#!/usr/bin/env python3
"""Regenerate jobs of an earlier experiment from its records, for a rerun on other binaries.

  python3 -I -B regen_jobs.py RESULTS.jsonl [...] --out JOBS.jsonl
        [--k0] [--pauli] [--arm ARM ...] [--family NAME ...]
        [--map OLD=NEW ...] [--forbid TEXT ...] [--glimdd-arg ARG ...] [--jobs JOBS.jsonl ...]
        [--runner-cap 120]

A record of m7_run.py holds the argv it ran, so the jobs come from the records, not from the job
files that made them: a job that was regenerated or rerun runs again as it ran last (the last record
of an id wins). Per record:
- kind: runner when the argv ends in "-j FILE" (m7_run.py's addition), else driver.
- argv: the record's, without m7_run.py's additions (the trailing "-j FILE" of a runner, the
  trailing --deadline of a driver), then every --map OLD=NEW applied as a substring replacement to
  every argument, in the order given (binaries, and the log directory of --amp-at points).
- cap_s: a driver's --deadline; a runner's from the first --jobs file that has its id, else
  --runner-cap.
- id and meta: the record's, unchanged.
Selection (a record passes if it matches any of the given filters; no filter passes all):
--k0 the glimdd jobs at K = 0 (--group=0,Q[,x]); --pauli the runner jobs of the Pauli LIMDD
(-d limdd); --arm the runner jobs whose meta.params.arm is ARM; --family on meta.family.
--glimdd-arg ARG is added to every selected runner job with -d glimdd at K = 0 and Q in {2, 4, 8}
(e.g. --glimdd-algebra=k0); a driver takes no such option and runs its library default.
--forbid TEXT fails (exit 1) if an argument of an output job still contains TEXT after the maps,
so that no job reads or writes where the old experiment lived. The output keeps the records'
order. Standard library only.
"""
import argparse
import json
import sys


def read_jsonl(paths):
    out = []
    for path in paths:
        with open(path) as f:
            for no, line in enumerate(f, 1):
                line = line.strip()
                if not line:
                    continue
                try:
                    out.append(json.loads(line))
                except ValueError as e:
                    raise SystemExit("%s:%d: not JSON (%s)" % (path, no, e))
    return out


def group_of(argv):
    """(k, q, x) of the last --group=K,Q[,x] argument, or None."""
    g = None
    for a in argv:
        if a.startswith("--group="):
            parts = a[len("--group="):].split(",")
            try:
                g = (int(parts[0]), int(parts[1]), len(parts) > 2 and parts[2] == "x")
            except (ValueError, IndexError):
                raise SystemExit("cannot read %r" % a)
    return g


def dd_of(argv):
    for i, a in enumerate(argv):
        if a == "-d" and i + 1 < len(argv):
            return argv[i + 1]
        if a.startswith("--dd="):
            return a[len("--dd="):]
    return None


def job_of(rec, caps, runner_cap):
    argv = list(rec["argv"])
    if len(argv) >= 2 and argv[-2] == "-j" and not any(a.startswith("--family=") for a in argv):
        kind = "runner"
        argv = argv[:-2]
        cap = caps.get(rec["job"], runner_cap)
    else:
        kind = "driver"
        cap = None
        while argv and argv[-1].startswith("--deadline="):
            cap = float(argv.pop()[len("--deadline="):])
        if cap is None:
            raise SystemExit("job %s: a driver record without --deadline" % rec["job"])
    return {"id": rec["job"], "kind": kind, "argv": argv, "cap_s": cap, "meta": rec.get("meta", {})}


def selected(job, a):
    if not (a.k0 or a.pauli or a.arm or a.family):
        return True
    g = group_of(job["argv"])
    if a.k0 and g is not None and g[0] == 0:
        return True
    if a.pauli and job["kind"] == "runner" and dd_of(job["argv"]) == "limdd":
        return True
    params = job["meta"].get("params") or {}
    if a.arm and job["kind"] == "runner" and params.get("arm") in a.arm:
        return True
    if a.family and job["meta"].get("family") in a.family:
        return True
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--k0", action="store_true")
    ap.add_argument("--pauli", action="store_true")
    ap.add_argument("--arm", action="append", default=[])
    ap.add_argument("--family", action="append", default=[])
    ap.add_argument("--map", action="append", default=[], metavar="OLD=NEW")
    ap.add_argument("--forbid", action="append", default=[])
    ap.add_argument("--glimdd-arg", action="append", default=[])
    ap.add_argument("--jobs", action="append", default=[], help="job files, for the runner jobs' cap_s")
    ap.add_argument("--runner-cap", type=float, default=120.0)
    a = ap.parse_args()
    maps = []
    for m in a.map:
        if "=" not in m:
            raise SystemExit("--map takes OLD=NEW, not %r" % m)
        old, new = m.split("=", 1)
        if not old:
            raise SystemExit("--map: empty OLD")
        maps.append((old, new))
    caps = {}
    for j in read_jsonl(a.jobs):
        caps.setdefault(j["id"], float(j["cap_s"]))
    last = {}
    for r in read_jsonl(a.results):
        if "job" in r and "argv" in r:
            last.pop(r["job"], None)
            last[r["job"]] = r
    out, added, bad = [], 0, []
    for r in last.values():
        job = job_of(r, caps, a.runner_cap)
        if not selected(job, a):
            continue
        argv = []
        for x in job["argv"]:
            for old, new in maps:
                x = x.replace(old, new)
            argv.append(x)
        g = group_of(argv)
        if a.glimdd_arg and job["kind"] == "runner" and dd_of(argv) == "glimdd" and g is not None \
                and g[0] == 0 and g[1] in (2, 4, 8):
            argv += a.glimdd_arg
            added += 1
        job["argv"] = argv
        for x in argv:
            for t in a.forbid:
                if t in x:
                    bad.append((job["id"], x))
        out.append(job)
    if bad:
        for jid, x in bad[:10]:
            print("job %s still names %r" % (jid, x), file=sys.stderr)
        raise SystemExit(1)
    with open(a.out, "w") as f:
        for job in out:
            f.write(json.dumps(job, sort_keys=True) + "\n")
    kinds = {}
    for job in out:
        kinds[job["kind"]] = kinds.get(job["kind"], 0) + 1
    print("regen_jobs: %d records, %d jobs written to %s (%s), %d with %s" % (
        len(last), len(out), a.out, json.dumps(kinds, sort_keys=True), added, " ".join(a.glimdd_arg) or "no glimdd arg"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
