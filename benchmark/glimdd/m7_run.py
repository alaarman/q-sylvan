#!/usr/bin/env python3
"""Run a file of M7 jobs, at most --parallel at a time, each under a wall-time cap, and append one
record per job to a JSONL file (design_m7.md 1.3).

  python3 -I m7_run.py JOBS.jsonl RESULTS.jsonl --logs DIR [--parallel 2] [--min-free-gb 15] [--grace 30]

A job is one JSON line:
  {"id": "unique name", "kind": "driver" | "runner", "argv": [...], "cap_s": 120, "meta": {...}}
- driver: argv[0] is glimdd_m7. --deadline=cap_s is added unless the argv has one; the driver's one
  JSON line on stdout is the record.
- runner: argv[0] is run_qasm_on_qmdd. "-j FILE" is added and its JSON is turned into an m7/1 record
  (runner_record): the circuit is the build "circuit"; meta "family" (default "chain"), "owner"
  (default "fam-chain"), "params" and "tag" fill the record's fields.
Every record gains "job", "meta", "rc", "max_rss_kb" and "wall_outer_s". A job that leaves no record
gets one with status timeout (killed at cap_s + grace, or the driver's deadline), table-full (the
library's "is full" message) or error (any other exit), and the tail of its stderr; it is never a
miss. A driver line that says finished counts only if the process then exited normally: killed at
the cap it becomes timeout, ended by a signal crash, and any exit status but 0, 2 (--strict) or 3
(--expect-stored-total) error; the driver's own status is kept in "driver_status". Jobs whose id is in RESULTS already are skipped, so a rerun resumes (after a sleep, rerun the
jobs whose records are missing). No job starts while /Users (the archive's disk) has less than
--min-free-gb free; the script then stops with exit 4 and says so.
"""
import argparse
import json
import os
import shutil
import signal
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402


def free_gb(path):
    return shutil.disk_usage(path).free / 2 ** 30


def rss_kb(ru):
    return int(ru.ru_maxrss / 1024) if sys.platform == "darwin" else int(ru.ru_maxrss)


def tail(path, nbytes=600):
    try:
        with open(path, "rb") as f:
            f.seek(0, 2)
            size = f.tell()
            f.seek(max(0, size - nbytes))
            return f.read().decode("utf-8", "replace").strip()
    except OSError:
        return ""


def runner_record(stats, job):
    """The runner's "statistics" object as an m7/1 record."""
    meta = job.get("meta", {})
    argv = job["argv"]
    exact = any(a == "qisq2" and i > 0 and argv[i - 1] in ("-e", "--edge-weight-type") for i, a in enumerate(argv)) or \
        "--edge-weight-type=qisq2" in argv
    gk = stats.get("group_k", -1)
    group = {"k": gk, "q": stats.get("group_q"), "x": bool(stats.get("group_x"))} if gk is not None and gk >= 0 else None
    stored = stats.get("final_level_stored") or []
    quasi = stats.get("final_level_quasi") or []
    build = {
        "done": True, "stored": stored, "quasi": quasi, "stored_total": sum(stored),
        "quasi_total": stats.get("final_nodes_quasi"), "width": stats.get("final_width"),
        "gates": stats.get("applied_gates"), "root_label_gates": stats.get("root_label_gates"),
        "recursive_gates": stats.get("recursive_gates"), "peak_nodes": stats.get("max_nodes"),
        "peak_quasi": stats.get("max_nodes_quasi"), "collections": stats.get("limdd_collections"),
        "final_nodes": stats.get("final_nodes"), "wall_s": stats.get("simulation_time"),
    }
    cells = {"body": stats.get("glimdd_body_cells"), "lim": stats.get("glimdd_lim_cells"), "stab": stats.get("glimdd_stab_cells")}
    return {
        "schema": m7_lib.SCHEMA, "family": meta.get("family", "chain"),
        "owner": meta.get("owner") or m7_lib.FAMILY_OWNER.get(meta.get("family", "chain")),
        "tag": meta.get("tag", ""), "instance": meta.get("instance"), "seed": stats.get("seed"),
        "params": meta.get("params", {}), "n": stats.get("n_qubits"), "group": group,
        "weights": "qisq2" if exact else "complex",
        "merging": "exact" if exact else stats.get("merging_rule"),
        "tol": {"abs": stats.get("tolerance"), "rel": stats.get("rel_tol"), "zero": stats.get("zero_tol")},
        "l2": bool(stats.get("glimdd_l2")), "workers": stats.get("workers"), "status": m7_lib.FINISHED,
        "builds": {"circuit": build}, "checks": {}, "counters": stats.get("glimdd_counters") or {}, "cells": cells,
        "extra": {"runner": True, "dd": stats.get("dd"), "t_count": stats.get("t_count"), "norm": stats.get("norm"),
                  "canon": stats.get("canon")},
        "wall_s": stats.get("simulation_time"),
    }


class Running:
    def __init__(self, job, logs):
        self.job = job
        self.out = os.path.join(logs, job["id"] + ".out")
        self.err = os.path.join(logs, job["id"] + ".err")
        self.json = os.path.join(logs, job["id"] + ".json")
        argv = list(job["argv"])
        if job["kind"] == "driver":
            if not any(a.startswith("--deadline=") for a in argv):
                argv.append("--deadline=%g" % float(job["cap_s"]))
        elif job["kind"] == "runner":
            if os.path.exists(self.json):
                os.unlink(self.json)
            argv += ["-j", self.json]
        else:
            raise SystemExit("job %s: kind %r" % (job["id"], job["kind"]))
        self.argv = argv
        self.t0 = time.time()
        with open(self.out, "w") as o, open(self.err, "w") as e:
            self.p = subprocess.Popen(argv, stdout=o, stderr=e, stdin=subprocess.DEVNULL)
        self.killed = False


def finish(r, status, ru, results):
    job = r.job
    wall = time.time() - r.t0
    code = os.waitstatus_to_exitcode(status)
    r.p.returncode = code
    rec = None
    if job["kind"] == "driver":
        try:
            with open(r.out) as f:
                lines = [ln for ln in f if ln.startswith("{")]
            if lines:
                rec = json.loads(lines[-1])
        except (OSError, ValueError):
            rec = None
    elif code == 0 and os.path.exists(r.json):
        try:
            with open(r.json) as f:
                rec = runner_record(json.load(f)["statistics"], job)
        except (OSError, ValueError, KeyError):
            rec = None
    err = tail(r.err)
    if rec is None:
        if r.killed:
            st = "timeout"
        elif "is full" in err or "table full" in err:
            st = "table-full"
        elif code < 0:
            st = "crash"
        else:
            st = "error"
        meta = job.get("meta", {})
        rec = {"schema": m7_lib.SCHEMA, "family": meta.get("family"),
               "owner": meta.get("owner") or m7_lib.FAMILY_OWNER.get(meta.get("family")), "tag": meta.get("tag", ""),
               "instance": meta.get("instance"), "params": meta.get("params", {}), "group": meta.get("group"),
               "weights": meta.get("weights"), "merging": meta.get("merging"), "status": st, "builds": {}, "checks": {},
               "stderr_tail": err}
    else:
        if rec.get("status") == m7_lib.FINISHED and (r.killed or code not in (0, 2, 3)):
            # The line was written, then the process died or failed (in teardown, or killed at the cap).
            rec["driver_status"] = rec["status"]
            rec["status"] = "timeout" if r.killed else ("crash" if code < 0 else "error")
        if code not in (0, 2):
            rec["stderr_tail"] = err
    rec["job"] = job["id"]
    rec["meta"] = job.get("meta", {})
    rec["rc"] = code
    rec["max_rss_kb"] = rss_kb(ru)
    rec["wall_outer_s"] = round(wall, 3)
    rec["argv"] = r.argv
    m7_lib.append_jsonl(results, rec)
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("jobs")
    ap.add_argument("results")
    ap.add_argument("--logs", required=True)
    ap.add_argument("--parallel", type=int, default=2)
    ap.add_argument("--min-free-gb", type=float, default=15.0)
    ap.add_argument("--grace", type=float, default=30.0)
    ap.add_argument("--disk", default="/Users")
    a = ap.parse_args()
    if not 1 <= a.parallel <= 2:
        raise SystemExit("--parallel is 1 or 2 (the M7 resource rule)")
    os.makedirs(a.logs, exist_ok=True)
    jobs = m7_lib.read_jsonl([a.jobs])
    ids = [j["id"] for j in jobs]
    if len(set(ids)) != len(ids):
        raise SystemExit("duplicate job ids in %s" % a.jobs)
    done = set()
    if os.path.exists(a.results):
        done = {r.get("job") for r in m7_lib.read_jsonl([a.results])}
    todo = [j for j in jobs if j["id"] not in done]
    print("m7_run: %d jobs, %d done before, %d to run, parallel %d, start %s" % (
        len(jobs), len(jobs) - len(todo), len(todo), a.parallel, time.strftime("%H:%M:%S")), flush=True)
    running = []
    counts = {}
    stopped = False
    while todo or running:
        while todo and len(running) < a.parallel and not stopped:
            if free_gb(a.disk) < a.min_free_gb:
                print("m7_run: STOP: %.1f GB free on %s, below %.1f GB; %d jobs not started" % (
                    free_gb(a.disk), a.disk, a.min_free_gb, len(todo)), flush=True)
                stopped = True
                break
            running.append(Running(todo.pop(0), a.logs))
        for r in list(running):
            pid, status, ru = os.wait4(r.p.pid, os.WNOHANG)
            if pid == 0:
                if not r.killed and time.time() - r.t0 > float(r.job["cap_s"]) + a.grace:
                    r.p.send_signal(signal.SIGKILL)
                    r.killed = True
                continue
            rec = finish(r, status, ru, a.results)
            running.remove(r)
            counts[rec["status"]] = counts.get(rec["status"], 0) + 1
            print("m7_run: %s %s rc=%d %.1fs" % (rec["job"], rec["status"], rec["rc"], rec["wall_outer_s"]), flush=True)
        if stopped and not running:
            break
        time.sleep(0.05)
    print("m7_run: end %s, %s" % (time.strftime("%H:%M:%S"), json.dumps(counts, sort_keys=True)), flush=True)
    return 4 if stopped else 0


if __name__ == "__main__":
    sys.exit(main())
