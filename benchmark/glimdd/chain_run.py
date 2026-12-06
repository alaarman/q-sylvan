#!/usr/bin/env python3
"""Run a wave of chain jobs one at a time under the M7 budget rule (owner fam-chain; design_m7.md
1.7 and 3.9), for the slow arms (1,8,X) and (2,8,X).

  python3 -I -B chain_run.py JOBS.jsonl RESULTS.jsonl --logs DIR [--stop-after 3] [--until EPOCH]
        [--dropped DROPPED.jsonl] [--grace 0]

Each job goes through m7_run.py on its own (--parallel 1), in the file's order (gen_chain.py's
--order cost:ARM puts the cheapest first). An arm stops after --stop-after consecutive records of it
that did not finish (timeout, table-full, error, crash): the later jobs are predicted to cost more.
No job starts after --until (seconds since the epoch). Every job not started is written to
--dropped as {"job", "arm", "cid", "reason": "streak" | "deadline" | "disk"}: "not run (budget)",
which is neither a record nor a miss. A job whose id RESULTS has already is skipped (resume).
"""
import argparse
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def last_record(results, jid):
    rec = None
    for r in m7_lib.read_jsonl([results]):
        if r.get("job") == jid:
            rec = r
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("jobs")
    ap.add_argument("results")
    ap.add_argument("--logs", required=True)
    ap.add_argument("--stop-after", type=int, default=3)
    ap.add_argument("--until", type=float, default=0.0)
    ap.add_argument("--dropped")
    ap.add_argument("--grace", type=float, default=0.0)
    a = ap.parse_args()
    jobs = m7_lib.read_jsonl([a.jobs])
    done = {r.get("job"): r for r in m7_lib.read_jsonl([a.results])} if os.path.exists(a.results) else {}
    streak = {}
    stopped = {}
    one = os.path.join(a.logs, "chain_run_one.jsonl")
    os.makedirs(a.logs, exist_ok=True)
    print("chain_run: %d jobs, start %s" % (len(jobs), time.strftime("%H:%M:%S")), flush=True)
    for j in jobs:
        params = (j.get("meta") or {}).get("params") or {}
        arm = params.get("arm", "?")
        reason = None
        if arm in stopped:
            reason = stopped[arm]
        elif a.until and time.time() > a.until:
            reason = "deadline"
        if reason is None and j["id"] in done:
            rec = done[j["id"]]
        elif reason is None:
            with open(one, "w") as f:
                f.write(json.dumps(j, sort_keys=True) + "\n")
            rc = subprocess.call([sys.executable, "-I", "-B", os.path.join(HERE, "m7_run.py"), one, a.results,
                                  "--logs", a.logs, "--parallel", "1", "--grace", str(a.grace)])
            if rc == 4:
                reason = "disk"
                stopped = {x: "disk" for x in ("pauli", "g02x", "g04x", "g08x", "g18x", "g28x")}
            rec = last_record(a.results, j["id"]) if reason is None else None
        else:
            rec = None
        if reason is not None:
            if a.dropped:
                m7_lib.append_jsonl(a.dropped, {"job": j["id"], "arm": arm, "cid": params.get("cid"), "reason": reason})
            print("chain_run: %s not run (%s)" % (j["id"], reason), flush=True)
            continue
        st = rec.get("status") if rec else "error"
        if st == m7_lib.FINISHED:
            streak[arm] = 0
        else:
            streak[arm] = streak.get(arm, 0) + 1
            if streak[arm] >= a.stop_after:
                stopped[arm] = "streak"
                print("chain_run: arm %s stops after %d not finished in a row (%s)" % (arm, streak[arm], j["id"]),
                      flush=True)
    print("chain_run: end %s, stopped %s" % (time.strftime("%H:%M:%S"), json.dumps(stopped, sort_keys=True)), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
