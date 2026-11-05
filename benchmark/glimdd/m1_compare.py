#!/usr/bin/env python3
"""Compare two passes of m1_nodes.sh: the node fields of every run that
finished in both, run by run, and which runs finished where.

  m1_compare.py <dir-a> <dir-b> [--arms a,b,...] [--strict] [--quiet]

A run finished when its .status says OK (a trace: rc=0) and its JSON reads.
Values are compared as the text the runner printed, so "identical" means
byte-identical, not equal within a tolerance. The statistics fields fall in
four groups:
  node    final_nodes max_nodes final_width max_width final_qisq_size
          max_qisq_size t_count applied_gates n_qubits, and any field whose
          name has "level", "quasi" or "stored" in it (the per-level counts
          M1 adds); the gate
  config  what the run was asked to do (dd, canon, weights, tolerances, table
          and cache sizes, workers, ...); a difference means the two runs are
          not comparable, and fails the comparison like a node field
  result  norm and the measurement probabilities (amp_values too, if any)
  info    limdd_collections, final_cache_size, and any field of no group
simulation_time and seed (time-based unless -r is given) are not compared,
nor measurement_results, which a circuit that measures draws from that seed.
A field that only one side has is listed, not counted as a mismatch: later
milestones add fields. The per-gate traces (trace/<c>.csv) are compared on
gate_index gate t_count nodes width wgt_bits full_support, row by row, over
the rows both have, whether or not the run finished; they count as node
fields.

Every mismatch is printed. Exit 0 when no node, config or trace field
differs on any run both finished (with --strict, no result or info field
either) and at least one run was compared; 1 otherwise; 2 on a usage error.
"""
import argparse
import csv
import glob
import json
import os
import re
import sys

NODE = ["final_nodes", "max_nodes", "final_width", "max_width", "final_qisq_size", "max_qisq_size",
        "t_count", "applied_gates", "n_qubits"]
NODE_PATTERN = re.compile(r"level|quasi|stored")
CONFIG = ["benchmark", "dd", "canon", "bqd_family", "bqd_zero", "merging_rule", "rel_tol", "zero_tol",
          "tolerance", "wgt_norm_strat", "wgt_type", "wgt_inv_caching", "reorder", "workers", "shots",
          "min_node_tab_size", "max_node_tab_size", "min_wgt_tab_size", "max_wgt_tab_size",
          "min_cache_size", "max_cache_size"]
RESULT = ["norm", "first_qubit_measurement_prob", "normed_measurement_prob", "unnormed_measurement_prob"]
RESULT_TOP = ["amp_points", "amp_values"]
IGNORED = ["simulation_time", "seed"]
TRACE_COLS = ["gate_index", "gate", "t_count", "nodes", "width", "wgt_bits", "full_support"]


def group(field):
    if field in NODE or NODE_PATTERN.search(field):
        return "node"
    if field in CONFIG:
        return "config"
    if field in RESULT:
        return "result"
    return "info"


def read_json(path):
    """The JSON with every number kept as the text the runner printed."""
    try:
        with open(path) as f:
            return json.load(f, parse_float=str, parse_int=str, parse_constant=str)
    except (OSError, ValueError):
        return None


def runs(d):
    """{key: (arm, name, status, json path, csv path or None)} of one pass."""
    out = {}
    for st in glob.glob(os.path.join(d, "*.status")):
        f = open(st).read().split()
        if len(f) < 3:
            continue
        key = os.path.basename(st)[:-len(".status")]
        out[key] = (f[0], f[1], f[2], st[:-len(".status")] + ".json", None)
    for st in glob.glob(os.path.join(d, "trace", "*.status")):
        line = open(st).read()
        c = os.path.basename(st)[:-len(".status")]
        m = re.search(r"\brc=(\d+)", line)
        rc = m.group(1) if m else "?"
        status = ("OK" if rc == "0" else "TIMEOUT" if rc == "124" else
                  "SKIP" if "SKIP" in line.split() else f"ERR({rc})")
        base = st[:-len(".status")]
        out["trace/" + c] = ("trace", "clifford_T_circuit_" + c, status, base + ".json", base + ".csv")
    return out


def finished(r):
    if r is None or r[2] != "OK":
        return None
    d = read_json(r[3])
    if d is None or not isinstance(d.get("statistics"), dict):
        return None
    return d


def read_trace(path):
    try:
        with open(path, newline="") as f:
            rows = list(csv.DictReader(f))
            return rows
    except OSError:
        return None


def lock(d):
    try:
        return json.load(open(os.path.join(d, "m1_nodes.lock.json")))
    except (OSError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--arms", help="only these arms, comma-separated")
    ap.add_argument("--strict", action="store_true", help="result and info fields fail the comparison too")
    ap.add_argument("--quiet", action="store_true", help="no per-arm coverage table")
    args = ap.parse_args()
    for d in (args.a, args.b):
        if not os.path.isdir(d):
            print(f"m1_compare: no directory {d}", file=sys.stderr)
            sys.exit(2)
    arms = set(args.arms.split(",")) if args.arms else None
    A, B = runs(args.a), runs(args.b)
    keys = sorted(k for k in set(A) | set(B) if arms is None or (A.get(k) or B.get(k))[0] in arms)

    la, lb = lock(args.a), lock(args.b)
    for name, d, l in (("A", args.a, la), ("B", args.b, lb)):
        bins = " ".join(sorted({l["w1"]["sha256"][:12], l["w2"]["sha256"][:12]})) if l else "?"
        print(f"{name}: {d}  (runner sha256 {bins}, timeout {l['timeout'] if l else '?'} s)")
    if la and lb and (la["w1"]["sha256"], la["w2"]["sha256"]) == (lb["w1"]["sha256"], lb["w2"]["sha256"]):
        print("   the same runners on both sides: a check of determinism")

    cov = {}            # arm -> counters
    flips, mism, only_fields = [], [], {}
    compared, fails, soft = 0, 0, 0
    traces_cmp = 0
    for k in keys:
        ra, rb = A.get(k), B.get(k)
        arm = (ra or rb)[0]
        c = cov.setdefault(arm, dict(both=0, a_only=0, b_only=0, neither=0, not_run_b=0, not_run_a=0))
        if ra is None:
            c["not_run_a"] += 1
            continue
        if rb is None:
            c["not_run_b"] += 1
            continue
        da, db = finished(ra), finished(rb)
        if da is not None and db is not None:
            c["both"] += 1
        elif da is not None:
            c["a_only"] += 1
            flips.append(f"finished in A only  {k}: A {ra[2]}, B {rb[2]}")
        elif db is not None:
            c["b_only"] += 1
            flips.append(f"finished in B only  {k}: A {ra[2]}, B {rb[2]}")
        else:
            c["neither"] += 1
            if ra[2] != rb[2]:
                flips.append(f"finished in neither {k}: A {ra[2]}, B {rb[2]}")

        # the per-gate trace, over the rows both have, finished or not
        if ra[4] and rb[4]:
            ta, tb = read_trace(ra[4]), read_trace(rb[4])
            if ta is not None and tb is not None:
                traces_cmp += 1
                n = min(len(ta), len(tb))
                bad = [i for i in range(n) if any(ta[i].get(col) != tb[i].get(col) for col in TRACE_COLS)]
                if bad:
                    i = bad[0]
                    diff = ", ".join(f"{col} {ta[i].get(col)} / {tb[i].get(col)}" for col in TRACE_COLS
                                     if ta[i].get(col) != tb[i].get(col))
                    mism.append(("trace", k, f"{len(bad)} of {n} common rows differ, the first at row {i}: {diff}"))
                    fails += 1
                if len(ta) != len(tb) and da is not None and db is not None:
                    mism.append(("trace", k, f"rows: A {len(ta)}, B {len(tb)}, though both finished"))
                    fails += 1

        if da is None or db is None:
            continue
        compared += 1
        sa, sb = da["statistics"], db["statistics"]
        for f in sorted(set(sa) | set(sb)):
            if f in IGNORED:
                continue
            g = group(f)
            if f not in sa or f not in sb:
                only_fields.setdefault((f, "A" if f in sa else "B"), 0)
                only_fields[(f, "A" if f in sa else "B")] += 1
                continue
            if sa[f] != sb[f]:
                mism.append((g, k, f"{f}: A {sa[f]}, B {sb[f]}"))
                if g in ("node", "config") or args.strict:
                    fails += 1
                else:
                    soft += 1
        for f in RESULT_TOP:
            if f in da and f in db and da[f] != db[f]:
                mism.append(("result", k, f"{f} differs"))
                fails += args.strict
                soft += not args.strict

    if not args.quiet:
        print(f"\n{'arm':18s} {'both':>5s} {'A only':>7s} {'B only':>7s} {'neither':>8s} {'not run in A':>13s} {'not run in B':>13s}")
        for arm in sorted(cov):
            c = cov[arm]
            print(f"{arm:18s} {c['both']:5d} {c['a_only']:7d} {c['b_only']:7d} {c['neither']:8d} "
                  f"{c['not_run_a']:13d} {c['not_run_b']:13d}")
        print("('both', 'A only', 'B only': finished there; 'neither': run on both sides, finished on neither;"
              " 'not run': no .status on that side)")
    if flips:
        print("\nruns that did not end alike:")
        for line in flips:
            print("  " + line)
    if only_fields:
        print("\nfields one side has and the other not (not compared):")
        for (f, side), n in sorted(only_fields.items()):
            print(f"  {f}: only in {side}, on {n} runs")
    if mism:
        print("\nmismatches (group, run, field: A, B):")
        for g, k, what in mism:
            print(f"  {g:6s} {k}  {what}")

    tot = {x: sum(c[x] for c in cov.values()) for x in ("both", "a_only", "b_only", "neither", "not_run_a", "not_run_b")}
    print(f"\ncoverage: finished in both {tot['both']}, in A only {tot['a_only']}, in B only {tot['b_only']}, "
          f"in neither {tot['neither']}; not run in A {tot['not_run_a']}, not run in B {tot['not_run_b']}")
    print(f"compared {compared} runs and {traces_cmp} traces: {fails} failing mismatches, "
          f"{soft} other mismatches (result and info fields{', not counted' if not args.strict else ''})")
    if compared == 0 and traces_cmp == 0:
        print("FAIL: nothing to compare")
        sys.exit(1)
    print("PASS" if fails == 0 else "FAIL")
    sys.exit(0 if fails == 0 else 1)


if __name__ == "__main__":
    main()
