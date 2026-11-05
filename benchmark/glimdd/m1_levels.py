#!/usr/bin/env python3
"""Check the per-level counts M1 adds to the runner's JSON against the fields
that other walks compute, in every run of one or more m1_nodes.sh passes.

  m1_levels.py <out-dir> [<out-dir> ...]

For each finished LIMDD run (dd limdd or limdd-heur, a .status saying OK, or a
trace with rc=0), with n = n_qubits:
  final_level_stored  has n entries, sums to final_nodes (limdd_countnodes,
                      another walk) and, under --canon=always, has the
                      maximum final_width (limdd_width, a third walk);
  final_level_quasi   has n entries, each at least the stored count at its
                      level, and sums to final_nodes_quasi;
  quasi at level 0    is 1 for a nonzero state (the root edge's target), and
                      every level has a quasi node unless the state is 0.
Other arms must print [] and -1. A run without the fields (a binary from
before M1) is counted, not failed.

Exit 0 when every run checked passes and at least one was checked, 1
otherwise, 2 on a usage error.
"""
import glob
import json
import os
import sys


def load(path):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def finished(status_path):
    try:
        f = open(status_path).read().split()
    except OSError:
        return False
    return (len(f) >= 3 and f[2] == "OK") or "rc=0" in f


def check(path, s):
    """A list of what is wrong with the statistics s of the run at path."""
    bad = []
    stored, quasi, total = s.get("final_level_stored"), s.get("final_level_quasi"), s.get("final_nodes_quasi")
    if s.get("dd") not in ("limdd", "limdd-heur"):
        if stored != [] or quasi != [] or total != -1:
            bad.append(f"dd {s.get('dd')}: expected [], [] and -1, got {stored}, {quasi}, {total}")
        return bad
    n = s["n_qubits"]
    if len(stored) != n or len(quasi) != n:
        bad.append(f"{len(stored)} stored and {len(quasi)} quasi entries for {n} qubits")
        return bad
    if sum(stored) != s["final_nodes"]:
        bad.append(f"stored sums to {sum(stored)}, final_nodes is {s['final_nodes']}")
    if s.get("canon") == "always" and max(stored, default=0) != s["final_width"]:
        bad.append(f"stored peaks at {max(stored, default=0)}, final_width is {s['final_width']}")
    if sum(quasi) != total:
        bad.append(f"quasi sums to {sum(quasi)}, final_nodes_quasi is {total}")
    if any(q < t for q, t in zip(quasi, stored)):
        bad.append("a level has fewer quasi than stored nodes")
    zero = total == 0
    if not zero and (quasi[0] != 1 or min(quasi) < 1):
        bad.append(f"a nonzero state with quasi {quasi}")
    return bad


def main(argv):
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__, file=sys.stderr)
        return 2
    checked = without = failed = skipping = 0
    for d in argv:
        if not os.path.isdir(d):
            print(f"m1_levels: no directory {d}", file=sys.stderr)
            return 2
        statuses = glob.glob(os.path.join(d, "*.status")) + glob.glob(os.path.join(d, "trace", "*.status"))
        for st in sorted(statuses):
            if not finished(st):
                continue
            j = load(st[:-len(".status")] + ".json")
            if j is None or "statistics" not in j:
                continue
            s = j["statistics"]
            if "final_level_stored" not in s:
                without += 1
                continue
            checked += 1
            bad = check(st, s)
            if bad:
                failed += 1
                for b in bad:
                    print(f"{st[:-len('.status')]}: {b}")
            elif s.get("final_nodes_quasi", -1) > s.get("final_nodes", 0):
                skipping += 1
    print(f"m1_levels: {checked} runs checked, {failed} failed, {skipping} with a skipped level; "
          f"{without} without the fields")
    return 0 if checked > 0 and failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
