#!/usr/bin/env python3
"""Circuits and runner jobs of the M7 Clifford+T chain (owner fam-chain; design_m7.md 3.9).

  python3 -I -B gen_chain.py circuits OUTDIR [--seed 7300]
  python3 -I -B gen_chain.py jobs --runner RUNNER --corpus DIR [--corpus DIR ...] --logs LOGS
        --arms pauli,g02x,... --out JOBS.jsonl [--results RESULTS.jsonl] [--order file|n|cost:ARM]
        [--tables NODE,LIM,WGT] [--cap 120] [--require ARM [--dropped FILE]] [--max-n N] [--only CID,...]
        [--id-suffix S] [--note TEXT]

circuits: about 30 seeded random Clifford+T circuits (stdlib random, one Random per circuit, its
seed in OUTDIR/circuits.tsv), n = 4..16, in three gate sets:
  ct   the exact-DD artifact's distribution (benchmark/exactdd/gen_random_cliffT.py's README):
       three equiprobable classes T / one-qubit Clifford (h s sdg x y z) / two-qubit Clifford
       (cx cz swap), ordered operand pairs drawn uniformly;
  ctp  the same classes plus tdg, cs, csdg (two-qubit) and a fourth class (ccz), weights
       0.3 / 0.3 / 0.3 / 0.1: gates that are root labels only from K = 1 or K = 2 on (no ccx:
       the Pauli arm refuses it as "outside Clifford+T");
  tt   ct with 60 percent T (T-heavy).
Every gate is exact on qisq2 weights.

jobs: one m7_run.py "runner" job per (circuit, arm). Arms (the chain of C11.2, design 3.9):
  pauli  -d limdd (the fully reduced Pauli LIMDD at its default --canon=always), --amp-sample=32
  g02x g04x g08x g18x g28x  -d glimdd --group=K,Q,x for (0,2) (0,4) (0,8) (1,8) (2,8)
all with M6's differential flags -e qisq2 -s low -c -r 11 and explicit tables (--node-tab-size,
--lim-tab-size, --wgt-tab-size; the LIM size also sizes glimdd's body table). Amplitude points: the
first arm of the chain (before this one) whose record in --results finished gives them (--amp-at=
<its JSON>); an arm with no such predecessor samples 32 points itself (--amp-sample=32, seeded by
-r). So run the arms in chain order, one wave per arm, regenerating the jobs between waves.
--require ARM keeps only the circuits whose ARM record in --results finished, and --order
cost:ARM sorts them by ARM's peak nodes times the label width M = sum_{l=1}^{K+1} C(n, l) of the
job's group (the budget order for the slow arms; --order n sorts by qubits, then operations).
Job ids are <set>__<circuit stem>__<arm>; the runner's JSON lands at LOGS/<id>.json (m7_run.py).
"""
import argparse
import json
import math
import os
import random
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402

ARMS = {
    "pauli": None,
    "g02x": (0, 2, True), "g04x": (0, 4, True), "g08x": (0, 8, True),
    "g18x": (1, 8, True), "g28x": (2, 8, True),
}
CHAIN = ["pauli", "g02x", "g04x", "g08x", "g18x", "g28x"]
FLAGS = ["-e", "qisq2", "-s", "low", "-c", "-r", "11"]
N_POINTS = 32

ONE_QUBIT = ["h", "s", "sdg", "x", "y", "z"]
TWO_CT = ["cx", "cz", "swap"]
TWO_CTP = ["cx", "cz", "swap", "cs", "csdg"]
THREE_CTP = ["ccz"]


# --- random circuits ---------------------------------------------------------------------------

def random_circuit(n, gates, gateset, seed):
    """OPENQASM 2.0 text of a seeded random circuit; one Random per circuit."""
    rng = random.Random(seed)
    if gateset == "ct":
        classes, weights = ["t", "one", "two"], [1.0, 1.0, 1.0]
    elif gateset == "tt":
        classes, weights = ["t", "one", "two"], [0.6, 0.2, 0.2]
    elif gateset == "ctp":
        classes, weights = ["t", "one", "two", "three"], [0.3, 0.3, 0.3, 0.1]
    else:
        raise ValueError(gateset)
    body = []
    for _ in range(gates):
        kind = rng.choices(classes, weights=weights, k=1)[0]
        if kind == "two" and n < 2 or kind == "three" and n < 3:
            kind = "one"
        if kind == "t":
            name = rng.choice(["t", "tdg"]) if gateset == "ctp" else "t"
            q = rng.randrange(n)
            body.append("%s q[%d];" % (name, q))
        elif kind == "one":
            name = rng.choice(ONE_QUBIT)
            q = rng.randrange(n)
            body.append("%s q[%d];" % (name, q))
        elif kind == "two":
            name = rng.choice(TWO_CTP if gateset == "ctp" else TWO_CT)
            a, b = rng.sample(range(n), 2)
            body.append("%s q[%d],q[%d];" % (name, a, b))
        else:
            name = rng.choice(THREE_CTP)
            a, b, c = rng.sample(range(n), 3)
            body.append("%s q[%d],q[%d],q[%d];" % (name, a, b, c))
    head = ["OPENQASM 2.0;", 'include "qelib1.inc";', "qreg q[%d];" % n]
    return "\n".join(head + body) + "\n"


def random_specs(base_seed):
    """(stem, n, gates, gateset, seed): 28 = 7 n x {ct, ctp} x {shallow 5n, deep 25n}, plus 2 tt at n = 16."""
    specs = []
    idx = 0
    for n in (4, 6, 8, 10, 12, 14, 16):
        for gs in ("ct", "ctp"):
            for depth, mult in (("sh", 5), ("dp", 25)):
                idx += 1
                specs.append(("%s_n%02d_%s_g%d" % (gs, n, depth, mult * n), n, mult * n, gs, base_seed + idx))
    for depth, mult in (("sh", 5), ("dp", 25)):
        idx += 1
        specs.append(("tt_n16_%s_g%d" % (depth, mult * 16), 16, mult * 16, "tt", base_seed + idx))
    return specs


def cmd_circuits(a):
    os.makedirs(a.out, exist_ok=True)
    rows = ["stem\tn\tgates\tgateset\tseed"]
    for stem, n, g, gs, seed in random_specs(a.seed):
        with open(os.path.join(a.out, stem + ".qasm"), "w") as f:
            f.write(random_circuit(n, g, gs, seed))
        rows.append("%s\t%d\t%d\t%s\t%d" % (stem, n, g, gs, seed))
    with open(os.path.join(a.out, "circuits.tsv"), "w") as f:
        f.write("\n".join(rows) + "\n")
    print("gen_chain: %d circuits in %s" % (len(rows) - 1, a.out))
    return 0


# --- QASM reading (shared with predict_chain.py) -----------------------------------------------

def qasm_ops(path):
    """(n, [(gate name, [qubit, ...]), ...]) of a flat OPENQASM 2.0 file (one register)."""
    with open(path) as f:
        text = f.read()
    n = None
    ops = []
    for stmt in text.split(";"):
        s = stmt.strip()
        if not s or s.startswith(("OPENQASM", "include", "creg", "barrier", "//")):
            continue
        if s.startswith("qreg"):
            n = int(re.search(r"\[(\d+)\]", s).group(1))
            continue
        name = re.match(r"[A-Za-z_][A-Za-z0-9_]*", s).group(0)
        qs = [int(x) for x in re.findall(r"\[(\d+)\]", s[len(name):])]
        ops.append((name, qs))
    return n, ops


def corpus(dirs):
    """[(cid, set, stem, path)] of every .qasm under the corpus dirs (a dir of sub-sets or of files)."""
    out = []
    for d in dirs:
        d = os.path.abspath(d)
        subs = sorted(s for s in os.listdir(d) if os.path.isdir(os.path.join(d, s)))
        sets = [(s, os.path.join(d, s)) for s in subs] or [(os.path.basename(d), d)]
        for sname, sdir in sets:
            for f in sorted(os.listdir(sdir)):
                if f.endswith(".qasm"):
                    stem = f[:-5]
                    out.append(("%s__%s" % (sname, stem), sname, stem, os.path.join(sdir, f)))
    return out


# --- jobs ----------------------------------------------------------------------------------------

def finished_by_job(results):
    if not results or not os.path.exists(results):
        return {}
    return {r.get("job"): r for r in m7_lib.read_jsonl([results]) if r.get("status") == m7_lib.FINISHED}


def label_width(n, k):
    """M = sum_{l=1}^{k+1} C(n, l), the components of a label of G(k, q) on n qubits (design 3.1)."""
    return sum(math.comb(n, l) for l in range(1, k + 2))


def cmd_jobs(a):
    arms = a.arms.split(",")
    for arm in arms:
        if arm not in ARMS:
            raise SystemExit("unknown arm %r (arms: %s)" % (arm, ",".join(CHAIN)))
    node, lim, wgt = (int(x) for x in a.tables.split(","))
    done = finished_by_job(a.results)
    only = set(a.only.split(",")) if a.only else None
    jobs = []
    dropped = []
    todo = []
    for cid, sname, stem, path in corpus(a.corpus):
        if only is not None and cid not in only:
            continue
        n, ops = qasm_ops(path)
        if a.max_n and n > a.max_n:
            continue
        if a.require and ("%s__%s" % (cid, a.require)) not in done:
            dropped.append(cid)
            continue
        todo.append((cid, sname, stem, path, n, ops))
    if a.order == "n":
        todo.sort(key=lambda t: (t[4], len(t[5]), t[0]))
    elif a.order.startswith("cost:"):
        ref = a.order[5:]
        kmax = max((ARMS[x] or (0, 2, True))[0] for x in arms)

        def cost(t):
            r = done.get("%s__%s" % (t[0], ref))
            peak = ((r or {}).get("builds") or {}).get("circuit", {}).get("peak_nodes") if r else None
            return (float("inf") if peak is None else peak * label_width(t[4], kmax), t[4], t[0])
        todo.sort(key=cost)
    for cid, sname, stem, path, n, ops in todo:
        for arm in arms:
            jid = "%s__%s%s" % (cid, arm, a.id_suffix)
            argv = [os.path.abspath(a.runner), path]
            if ARMS[arm] is None:
                argv += ["-d", "limdd"]
            else:
                k, q, x = ARMS[arm]
                argv += ["-d", "glimdd", "--group=%d,%d%s" % (k, q, ",x" if x else "")]
            argv += FLAGS + ["--node-tab-size", str(node), "--lim-tab-size", str(lim), "--wgt-tab-size", str(wgt)]
            src = None
            for prev in CHAIN[:CHAIN.index(arm)]:
                pid = "%s__%s" % (cid, prev)
                pj = os.path.join(os.path.abspath(a.logs), pid + ".json")
                if pid in done and os.path.exists(pj):
                    src = (pid, pj)
                    break
            if src is None:
                argv.append("--amp-sample=%d" % N_POINTS)
                points = "sample"
            else:
                argv.append("--amp-at=" + src[1])
                points = src[0]
            jobs.append({"id": jid, "kind": "runner", "argv": argv, "cap_s": a.cap,
                         "meta": {"family": "chain", "owner": "fam-chain", "instance": path, "tag": arm,
                                  "params": {"cid": cid, "set": sname, "circuit": stem, "arm": arm, "ops": len(ops),
                                             "tables": [node, lim, wgt], "points": points, "note": a.note}}})
    with open(a.out, "w") as f:
        for j in jobs:
            f.write(json.dumps(j, sort_keys=True) + "\n")
    print("gen_chain: %d jobs (%s) -> %s%s" % (len(jobs), ",".join(arms), a.out,
                                              "; dropped by --require %s: %d circuits" % (a.require, len(dropped)) if a.require else ""))
    if dropped:
        print("gen_chain: dropped: " + " ".join(dropped))
        if a.dropped:
            for cid in dropped:
                for arm in arms:
                    m7_lib.append_jsonl(a.dropped, {"job": "%s__%s" % (cid, arm), "arm": arm, "cid": cid,
                                                    "reason": "require %s" % a.require})
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("circuits")
    c.add_argument("out")
    c.add_argument("--seed", type=int, default=7300)
    j = sub.add_parser("jobs")
    j.add_argument("--runner", required=True)
    j.add_argument("--corpus", action="append", required=True)
    j.add_argument("--logs", required=True)
    j.add_argument("--arms", required=True)
    j.add_argument("--out", required=True)
    j.add_argument("--results")
    j.add_argument("--order", default="file", help="file | n | cost:ARM")
    j.add_argument("--tables", default="23,25,23")
    j.add_argument("--cap", type=float, default=120.0)
    j.add_argument("--require")
    j.add_argument("--max-n", type=int, default=0)
    j.add_argument("--only")
    j.add_argument("--dropped", help="append the circuits --require drops here (JSONL)")
    j.add_argument("--id-suffix", default="", help="appended to the job ids: a retry of a job under other settings "
                   "(its record supersedes the earlier one of the same circuit and arm, being later in RESULTS)")
    j.add_argument("--note", default="", help="free text kept in the jobs' params (e.g. an environment setting)")
    a = ap.parse_args()
    return cmd_circuits(a) if a.cmd == "circuits" else cmd_jobs(a)


if __name__ == "__main__":
    sys.exit(main())
