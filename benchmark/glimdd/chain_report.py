#!/usr/bin/env python3
"""Tables of the M7 Clifford+T chain (owner fam-chain; design_m7.md 3.9) as Markdown.

  python3 -I -B chain_report.py RESULTS.jsonl [--dropped DROPPED.jsonl] [--verdicts VERDICTS.json] [--out FILE]

From the records (m7_run.py's runner records of gen_chain.py's jobs): per arm and set, how many
runs finished and why the others did not (and the jobs the budget rule did not start); the verdicts
of predict_chain.py per row and set (from m7_collect.py --json); per circuit the final, peak and
quasi counts along the chain; root-label versus recursive gates per arm; the circuits where (0,8,X)
or a larger group saves the most nodes; and, documented only (no prediction), least-squares fits
of log2(final nodes) and log2(quasi total) against n for the random circuits per gate set, depth and arm.
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402
import gen_chain  # noqa: E402

CHAIN = gen_chain.CHAIN
NAMES = {"pauli": "Pauli", "g02x": "(0,2,X)", "g04x": "(0,4,X)", "g08x": "(0,8,X)", "g18x": "(1,8,X)", "g28x": "(2,8,X)"}


def params(r):
    return (r.get("meta") or {}).get("params") or {}


def b(r):
    return (r.get("builds") or {}).get("circuit") or {}


def table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "|".join("---" for _ in head) + "|"]
    for row in rows:
        out.append("| " + " | ".join(str(x) for x in row) + " |")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("--dropped")
    ap.add_argument("--verdicts")
    ap.add_argument("--out")
    ap.add_argument("--top", type=int, default=12)
    a = ap.parse_args()
    recs = [r for r in m7_lib.read_jsonl([a.results]) if r.get("family") == "chain" or (r.get("meta") or {}).get("family") == "chain"]
    by = {}
    meta = {}
    for r in recs:
        p = params(r)
        by.setdefault(p["cid"], {})[p["arm"]] = r
        meta[p["cid"]] = (p["set"], p["circuit"], p.get("ops"))
    dropped = m7_lib.read_jsonl([a.dropped]) if a.dropped and os.path.exists(a.dropped) else []
    dropped = [d for d in dropped if d["job"] not in {r.get("job") for r in recs}]
    nq = {}
    for cid, arms in by.items():
        for r in arms.values():
            if r.get("n"):
                nq[cid] = r["n"]
        if cid not in nq:
            nq[cid] = gen_chain.qasm_ops(next(iter(arms.values()))["meta"]["instance"])[0]
    sets = sorted({m[0] for m in meta.values()})
    md = []

    # 1. runs per arm and set
    md.append("### Runs per arm and set\n")
    md.append("finished / runs, then the not-finished statuses; \"budget\" = jobs the budget rule did not start "
              "(not a record, not a miss).\n")
    rows = []
    for s in sets + ["all"]:
        for arm in CHAIN:
            rs = [x[arm] for cid, x in by.items() if arm in x and (s == "all" or meta[cid][0] == s)]
            ds = [d for d in dropped if d["arm"] == arm and (s == "all" or d["cid"].split("__")[0] == s)]
            if not rs and not ds:
                continue
            st = {}
            for r in rs:
                st[r.get("status")] = st.get(r.get("status"), 0) + 1
            fin = st.pop(m7_lib.FINISHED, 0)
            reasons = {}
            for d in ds:
                reasons[d["reason"]] = reasons.get(d["reason"], 0) + 1
            rows.append([s, NAMES[arm], "%d / %d" % (fin, len(rs)), ", ".join("%s %d" % kv for kv in sorted(st.items())) or "-",
                         ", ".join("%s %d" % kv for kv in sorted(reasons.items())) or "-"])
    md.append(table(["set", "arm", "finished / runs", "not finished", "budget (not run)"], rows))

    # 2. verdicts per row and set
    if a.verdicts and os.path.exists(a.verdicts):
        with open(a.verdicts) as f:
            vs = [v for v in json.load(f) if v["family"] == "chain"]
        md.append("\n### Verdicts per row and set (predict_chain.py)\n")
        rows = []
        for row in ("R1", "R2", "R3", "R4", "R5"):
            for s in sets + ["all"]:
                sel = [v for v in vs if v["row"] == row and (s == "all" or v["key"].split("__")[0] == s)]
                if not sel:
                    continue
                c = {}
                for v in sel:
                    c[v["status"]] = c.get(v["status"], 0) + 1
                rows.append([row, s, sel[0]["kind"] if row != "R4" else "relational", c.get(m7_lib.MET, 0), c.get(m7_lib.MISSED, 0),
                             c.get(m7_lib.NA, 0), c.get(m7_lib.NOT_FIN, 0)])
        md.append(table(["row", "set", "kind", "met", "missed", "n.a.", "not finished"], rows))

    # 3. per-circuit counts along the chain
    md.append("\n### Counts along the chain per circuit\n")
    md.append("final nodes / peak nodes (max_nodes) / quasi total; terminal excluded; \"-\" not run, T timeout, "
              "F table full, E error, C crash, B not run (budget).\n")
    code = {"timeout": "T", "table-full": "F", "error": "E", "crash": "C"}
    dset = {d["job"] for d in dropped}
    rows = []
    order = sorted(by, key=lambda c: (sets.index(meta[c][0]), nq[c], meta[c][2] or 0, c))
    for cid in order:
        row = [cid.split("__", 1)[1], nq[cid], meta[cid][2]]
        for arm in CHAIN:
            r = by[cid].get(arm)
            if r is None:
                row.append("B" if "%s__%s" % (cid, arm) in dset else "-")
            elif r.get("status") != m7_lib.FINISHED:
                row.append(code.get(r.get("status"), "?"))
            else:
                x = b(r)
                row.append("%s / %s / %s" % (x.get("final_nodes"), x.get("peak_nodes"), x.get("quasi_total")))
        rows.append(row)
    md.append(table(["circuit", "n", "ops"] + [NAMES[x] for x in CHAIN], rows))

    # 4. root-label vs recursive gates
    md.append("\n### Root-label versus recursive gates per arm (finished runs)\n")
    rows = []
    for s in sets + ["all"]:
        for arm in CHAIN[1:]:
            rs = [x[arm] for cid, x in by.items() if arm in x and x[arm].get("status") == m7_lib.FINISHED and (s == "all" or meta[cid][0] == s)]
            if not rs:
                continue
            root = sum(b(r).get("root_label_gates") or 0 for r in rs)
            rec = sum(b(r).get("recursive_gates") or 0 for r in rs)
            rows.append([s, NAMES[arm], len(rs), root, rec, "%.1f%%" % (100.0 * root / max(1, root + rec))])
    md.append(table(["set", "arm", "runs", "root-label gates", "recursive gates", "root share"], rows))

    # 5. savings
    md.append("\n### Largest savings of (0,8,X) and larger groups over (0,2,X) (= Pauli wherever both finished)\n")
    sav = []
    for cid in by:
        base = by[cid].get("g02x") or by[cid].get("pauli")
        if base is None or base.get("status") != m7_lib.FINISHED:
            continue
        for arm in ("g08x", "g18x", "g28x"):
            r = by[cid].get(arm)
            if r is None or r.get("status") != m7_lib.FINISHED:
                continue
            f0, f1 = b(base).get("final_nodes") or 0, b(r).get("final_nodes") or 0
            p0, p1 = b(base).get("peak_nodes") or 0, b(r).get("peak_nodes") or 0
            sav.append((f0 - f1, cid, arm, f0, f1, p0, p1))
    best = {}
    for t in sorted(sav, reverse=True):
        best.setdefault(t[1], t)
    rows = []
    for t in sorted(best.values(), reverse=True)[: a.top]:
        d, cid, arm, f0, f1, p0, p1 = t
        rows.append([cid.split("__", 1)[1], nq[cid], NAMES[arm], f0, f1, d, "%.2f" % (f0 / max(1, f1)), p0, p1])
    md.append(table(["circuit", "n", "best arm", "final (0,2,X)", "final best", "saved", "ratio", "peak (0,2,X)", "peak best"], rows))
    rows = []
    for arm in ("g04x", "g08x", "g18x", "g28x"):
        rs = [(by[c]["g02x"], by[c][arm]) for c in by if arm in by[c] and "g02x" in by[c] and
              by[c][arm].get("status") == m7_lib.FINISHED and by[c]["g02x"].get("status") == m7_lib.FINISHED]
        if not rs:
            continue
        fsum0 = sum(b(x).get("final_nodes") or 0 for x, _ in rs)
        fsum1 = sum(b(y).get("final_nodes") or 0 for _, y in rs)
        smaller = sum(1 for x, y in rs if (b(y).get("final_nodes") or 0) < (b(x).get("final_nodes") or 0))
        psmaller = sum(1 for x, y in rs if (b(y).get("peak_nodes") or 0) < (b(x).get("peak_nodes") or 0))
        rows.append([NAMES[arm], len(rs), smaller, psmaller, fsum0, fsum1, "%.3f" % (fsum1 / max(1, fsum0))])
    md.append("\nPer arm against (0,2,X), over the circuits both finished:\n")
    md.append(table(["arm", "circuits", "final smaller", "peak smaller", "sum final (0,2,X)", "sum final arm", "ratio"], rows))

    # 6. fits (documented only)
    rnd = [c for c in by if meta[c][0] == "random"]
    if rnd:
        md.append("\n### Random circuits: log2(count) = a + b n, least squares (documented, no prediction)\n")
        md.append("The last column fits log2(final) = a + b log2(n) instead (a power law).\n")
        rows = []
        groups = {}
        for c in rnd:
            stem = meta[c][1]
            gs, depth = stem.split("_")[0], stem.split("_")[2]
            groups.setdefault((gs, depth), []).append(c)
        for (gs, depth), cs in sorted(groups.items()):
            for arm in CHAIN:
                pts = [(nq[c], b(by[c][arm])) for c in cs if arm in by[c] and by[c][arm].get("status") == m7_lib.FINISHED]
                if len(pts) < 3:
                    continue
                xs = [p[0] for p in pts]
                ff = m7_lib.fit_exponential(xs, [p[1].get("final_nodes") or 0 for p in pts])
                fq = m7_lib.fit_exponential(xs, [p[1].get("quasi_total") or 0 for p in pts])
                fp = m7_lib.fit_exponential(xs, [p[1].get("peak_nodes") or 0 for p in pts])

                fpow = m7_lib.fit_power(xs, [p[1].get("final_nodes") or 0 for p in pts])

                def fmt(f):
                    return "-" if f is None else "%.3f (r2 %.2f)" % (f["b"], f["r2"])
                rows.append([gs, depth, NAMES[arm], "%d..%d" % (min(xs), max(xs)), len(pts), fmt(ff), fmt(fq), fmt(fp), fmt(fpow)])
        md.append(table(["gate set", "depth", "arm", "n range", "points", "b final", "b quasi", "b peak",
                         "power final (log-log)"], rows))
    text = "\n".join(md) + "\n"
    if a.out:
        with open(a.out, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
