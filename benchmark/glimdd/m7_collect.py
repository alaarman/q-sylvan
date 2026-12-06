#!/usr/bin/env python3
"""Collect M7 records and print per-row verdicts (design_m7.md 1.5).

  python3 -I m7_collect.py RESULTS.jsonl [...] [--family NAME] [--misses 20] [--json OUT]

Records are grouped by family; the family's owner (m7_lib.FAMILY_OWNER) names its prediction module (fam-diag:
predict_diag.py, fam-struct: predict_struct.py, fam-chain: predict_chain.py), whose FAMILIES maps
the family to a function of all its records returning verdicts (m7_lib.verdict). Printed: a table
of rows (runs, met, missed, n.a., not finished) per family, then the misses with their details.
--json writes every verdict. Exit 0 with no miss, 1 with a miss, 2 when a family has no module.
"""
import argparse
import importlib
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402

MODULES = {"fam-diag": "predict_diag", "fam-struct": "predict_struct", "fam-chain": "predict_chain"}


def owner_of(family, recs):
    """The family's owner by m7_lib.FAMILY_OWNER, else the first owner a record names."""
    if family in m7_lib.FAMILY_OWNER:
        return m7_lib.FAMILY_OWNER[family]
    for r in recs:
        o = r.get("owner") or (r.get("meta") or {}).get("owner")
        if o:
            return o
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="+")
    ap.add_argument("--family")
    ap.add_argument("--misses", type=int, default=20)
    ap.add_argument("--json")
    a = ap.parse_args()
    recs = m7_lib.read_jsonl(a.results)
    by_family = {}
    for r in recs:
        fam = r.get("family") or (r.get("meta") or {}).get("family")
        if a.family and fam != a.family:
            continue
        by_family.setdefault(fam, []).append(r)
    verdicts = []
    rc = 0
    for fam in sorted(by_family, key=str):
        rs = by_family[fam]
        owner = owner_of(fam, rs)
        mod = MODULES.get(owner)
        if mod is None:
            print("family %s: owner %r has no prediction module" % (fam, owner))
            rc = 2
            continue
        fn = importlib.import_module(mod).FAMILIES.get(fam)
        if fn is None:
            print("family %s: %s.py has no entry" % (fam, mod))
            rc = 2
            continue
        verdicts += fn(rs)
    rows = {}
    for v in verdicts:
        k = (v["family"], v["row"])
        t = rows.setdefault(k, {"source": v["source"], "kind": v["kind"], m7_lib.MET: 0, m7_lib.MISSED: 0, m7_lib.NA: 0, m7_lib.NOT_FIN: 0})
        t[v["status"]] += 1
    print("%-8s %-6s %-10s %6s %6s %6s %6s  %s" % ("family", "row", "kind", "met", "missed", "n.a.", "unfin", "source"))
    for (fam, row), t in sorted(rows.items()):
        print("%-8s %-6s %-10s %6d %6d %6d %6d  %s" % (fam, row, t["kind"], t[m7_lib.MET], t[m7_lib.MISSED], t[m7_lib.NA],
                                                   t[m7_lib.NOT_FIN], t["source"]))
    misses = [v for v in verdicts if v["status"] == m7_lib.MISSED]
    statuses = {}
    for r in recs:
        statuses[r.get("status")] = statuses.get(r.get("status"), 0) + 1
    print("records %d by status %s; verdicts %d; misses %d" % (len(recs), json.dumps(statuses, sort_keys=True), len(verdicts), len(misses)))
    for v in misses[: a.misses]:
        print("MISS %s %s: %s: %s" % (v["family"], v["row"], v["key"], v["detail"]))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(verdicts, f, indent=1, sort_keys=True)
    if misses and rc == 0:
        rc = 1
    return rc


if __name__ == "__main__":
    sys.exit(main())
