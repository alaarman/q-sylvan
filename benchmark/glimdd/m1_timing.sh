#!/bin/bash
# Paired A/B timing of two builds, for the timing half of the no-regression
# gate of the glimdd milestones (plan M1: "times within noise"). Run it on a
# quiet machine only: nothing else running, no swapping, no compressor
# traffic. Under other load the times say nothing
# (benchmark/exactdd/amendment/REPRODUCE.md, "Timing").
#
#   m1_timing.sh <binary-dir-a> <binary-dir-b> <ref-pass> <out-dir> [budget-seconds]
#
# <binary-dir-a/b>  as for m1_nodes.sh: <dir>/run_qasm_on_qmdd, <dir>/qasm/
#                   run_qasm_on_qmdd, or <dir>/bin-w1/ and <dir>/bin-w2/. A is
#                   the reference (the baseline), B the build under test.
# <ref-pass>        an out-dir of m1_nodes.sh (the baseline's pass). Its runs
#                   that finished, in at least M1_MIN seconds, are the runs
#                   timed, each with the exact command of its .out: the same
#                   circuits, arms and flags (-w 1), with only the runner and
#                   the JSON path replaced. A run that used bin-w2 there uses
#                   the bin-w2 runner of A and B here. The reference pass must
#                   have run A's runners (checked by SHA-256): a pass made with
#                   one runner for both widths gives every run the role w1.
# <out-dir>         A/rep<k>/ and B/rep<k>/ hold the JSONs and the runners'
#                   output (.log; <run>.json/.log for a run's first attempt,
#                   <run>.attempt<n>.json/.log for attempt n), timing.csv one
#                   row per measurement, timing_summary.txt the summary,
#                   m1_timing.log one line per call and per wait, and
#                   m1_timing.setup.json the runners' SHA-256 and the reference
#                   pass (its path and the SHA-256 of its m1_nodes.lock.json):
#                   a call with other runners, repetitions, timeout or
#                   reference pass is refused; M1_FORCE=1 overrides, and
#                   timing.csv names the runner of every row (runner_sha256).
# [budget-seconds]  no pair of runs starts after this many seconds, or when
#                   its estimate would end beyond them (default 450); so a
#                   call takes at most about 9 minutes, plus at most M1_WAIT
#                   seconds of waiting, and can be repeated.
#
# Each run is timed M1_REPS times on both sides, one process at a time, A and
# B alternating with the order reversed each repetition (AB, BA, AB: A1 B1 B2
# A2 A3 B3), so a drift of the machine hits both alike; these six measurements
# are one attempt of the run. Measured: simulation_time from the JSON (the
# runner's own clock around the circuit, what the paper reports), the
# process's wall time, and its user and system CPU time and maximum RSS from
# wait4. Recorded around each measurement, by /bin/ps, /usr/sbin/sysctl and
# /usr/bin/vm_stat, called by absolute path: the load average at its start and
# end, the other simulators running (run_qasm_on_*), the memory pressure level
# (1 normal), the swap in use, and the swap-ins, swap-outs, pageouts,
# compressions and decompressions during it (vm_stat, 16 KB pages); and
# whether every node and config field of its JSON equals the reference pass's.
#
# A measurement is NOT QUIET when another simulator ran, the load average at
# its start or end exceeded M1_LOAD, the memory pressure level was above 1,
# pages were swapped out, the decompressions exceeded M1_DECOMP per second of
# its wall time, or a probe gave no reading (it could not run, failed, timed
# out after 10 s or printed nothing usable: no reading counts as not quiet).
# A run with a not-quiet measurement is not done: that attempt's rows stay in
# timing.csv (column machine says why) and never enter a median, and the run
# is measured again, all six measurements, after the runs not yet measured, up
# to M1_TRIES attempts. Before such a retry the call waits until the machine
# is quiet (load at most M1_LOAD - 1, room for the runner; no other
# simulator; pressure 1; no swap-outs and at most M1_DECOMP decompressions/s
# while it looks), looking after 5 s and then every 30 s, at most M1_WAIT
# seconds, and then measures whatever the machine is. A run whose M1_TRIES attempts were all not
# quiet is final as NOT QUIET, TRIES USED UP. A measurement that fails or
# times out is tried again alone in the next call, up to M1_TRIES times; then
# the run is final as failed. Quietness is judged from the recorded fields with
# the thresholds of the current call; the medians of a run come from its first
# complete quiet attempt, never from rows of two attempts. Resumable: a
# measurement with a row of rc 0, or with M1_TRIES rows, is not repeated in
# its attempt.
#
# The summary, over the runs done: the medians per side of simulation_time
# and of user CPU time, the ratio B/A of the medians per run, and per arm and
# overall the geometric mean, the 90th percentile and the maximum of both
# ratios, for runs whose median simulation_time on A is at least M1_MIN; the
# kernel share sys/(user+sys) per side as an audit column (not a criterion).
# Left out of the ratios, and listed: a run whose node or config fields differ
# from the reference pass, or between the sides or the repetitions (a
# correctness failure, not a timing one), a run that failed, and a run whose
# tries were used up while the machine was not quiet. Also listed: the runs
# measured again, and rows made by other runners than the out-dir's
# (M1_FORCE).
#
# Environment:
#   M1_REPS     repetitions per side (default 3)
#   M1_MIN      seconds of simulation_time in the reference pass below which
#               a run is not timed (default 0.5; the plan's gate ignores
#               shorter runs)
#   M1_MAX      ... above which it is not timed (default: no limit)
#   M1_ARMS     arms, comma-separated (default every arm of the reference pass
#               but the trace)
#   M1_ONLY     a Python regular expression; only runs whose name (circuit_arm)
#               it matches (re.search)
#   M1_TIMEOUT  per run, in seconds (default 300)
#   M1_LOAD     the 1-minute load average above which a measurement counts as
#               not quiet (default 2.0). It includes the measured runner,
#               about 1 in a pass (runs follow each other), and the desktop:
#               VS Code's renderer alone is about 0.8 on this machine
#   M1_DECOMP   decompressions per second of a measurement's wall time above
#               which it counts as not quiet (default 2000 pages/s, 31 MB/s;
#               see "The decompression floor" below)
#   M1_TRIES    attempts of a run whose machine was not quiet, and tries of a
#               measurement that fails or times out (default 2)
#   M1_WAIT     seconds a call waits at most for a quiet machine before a
#               retry (default 300; 0: no wait)
#   M1_NOTQUIET_MAX  the share of the runs measured that may end with their
#               tries used up while not quiet (default 0.05); above it the
#               pass exits 5
#   M1_FORCE=1  accept other runners or another reference pass than the
#               out-dir's first call, or a reference pass not made with A's
#               runners
#   M1_DRY=1    print the plan, run the checks a call runs (the out-dir's
#               setup, the machine probes), print the machine, and stop
#               without writing anything: exit 0, or 2 where a call would be
#               refused
#   M1_PS, M1_SYSCTL, M1_VMSTAT  for tests only: other probe binaries than
#               /bin/ps, /usr/sbin/sysctl and /usr/bin/vm_stat
# Exit codes:
#   0  the pass is complete: every run is done, none failed or differs, and
#      at most M1_NOTQUIET_MAX of the runs measured had their tries used up
#      while the machine was not quiet
#   2  refused: a usage error; no run, or no run of an arm of M1_ARMS,
#      selected; another call works on the out-dir; the out-dir holds other
#      runners, repetitions, timeout, reference pass or an older script's
#      timing.csv; or a machine probe fails at the start of the call (the
#      message names it)
#   3  measurements are left: call again
#   4  complete, but a run failed or differs in its node or config fields
#      (the summary lists it; calling again does not help)
#   5  complete, but more than M1_NOTQUIET_MAX of the runs measured had their
#      tries used up while the machine was not quiet (also when some run
#      failed or differs; the summary lists both): not a timing result
# So repeat while the exit is 3, not until it is 0. A call first waits for
# runners of a killed call that still write into the out-dir.
# Needs python3 (standard library only; 3.9 or later).
#
# Running the gate: on a quiet machine, into a new out-dir (one per pass; a
# call refuses an out-dir that holds other runners, repetitions, timeout or
# reference pass, or an older script's timing.csv), calling again while the
# exit is 3:
#
#   while :; do
#     benchmark/glimdd/m1_timing.sh <a> <b> <ref-pass> <new-out-dir>
#     rc=$?; [ $rc -eq 3 ] || break
#   done; echo "m1_timing: exit $rc"
#
# m1_gate_wait.sh, beside this script, takes the same arguments: it first
# runs this script's checks (M1_DRY=1), waits until the machine has been quiet
# for a few minutes, and then runs that loop, appending everything to
# <new-out-dir>.gate.log. Then read <new-out-dir>/timing_summary.txt: exit 0
# is a complete pass, 4 a complete one with a failed run or a field
# difference, 5 one the machine spoiled, 2 a refused call. For M1, A is
# m1/baseline, B the frozen runners under test and the reference pass
# m1/baseline/json-w1 (M1_REPORT.md, open items, has the exact command).
#
# The decompression floor (M1_DECOMP). On 5 Nov 2026 08:21-08:26, on this
# machine (M1 Pro 8P+2E, 32 GB, macOS 27) idle-ish (no simulator or build;
# VS Code and other Claude sessions; load 1.5-2.2, pressure level 1, 9.5 GB
# swap in use, 0 compressions, pageouts and swap-outs), vm_stat sampled every
# second for 329 s counted 31823 decompressions, mostly in two bursts
# (11971 and 10545 pages, each within 2 s); the rate over rolling
# windows of 1, 5, 10, 30 and 60 s had a median of 3, 5, 12, 20, 22 pages/s
# and a maximum of 10960, 2430, 1217, 443, 234 pages/s. 2000 pages/s trips
# none of the windows of 10 s or more and 0.9% (1 s) to 2.8% (5 s) of the
# shorter ones, which a retry absorbs; review 2's sample during a node pass
# of two simulators reached 2867 and 4552 pages/s over 10 s
# (m1/fix3/decomp_floor.txt).
#
# Written on 4 Nov 2026 and tested with stub runners; on 5 Nov smoke-tested
# with the real runners on a shared machine (its times discarded), which led
# to the machine record, the node and config check against the reference
# pass, the environment filter, the lock, the setup check and the retries.
# Then, after review 2 (m1/closeout/review2/REVIEW2_NOTES.md), the probes by
# absolute path and failing closed, the compressor counters and their floor,
# the attempts and retries of runs measured while the machine was not quiet,
# exit 5, the user CPU ratios, the reference pass in the setup and the runner
# per row (m1/fix3/). It has not yet timed the gate.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
exec python3 - "$HERE" "$@" <<'PY'
import csv, fcntl, hashlib, heapq, json, math, os, re, shlex, signal, subprocess, sys, threading, time

HERE, argv = sys.argv[1], sys.argv[2:]
USAGE = "usage: m1_timing.sh <binary-dir-a> <binary-dir-b> <ref-pass> <out-dir> [budget-seconds]"


def die(msg, code=2):
    print("m1_timing: " + msg, file=sys.stderr)
    sys.exit(code)


if len(argv) not in (4, 5) or argv[0] in ("-h", "--help"):
    die(USAGE)
DA, DB, REF, OUT = (os.path.abspath(a) for a in argv[:4])
try:
    BUDGET = float(argv[4]) if len(argv) > 4 else 450.0
    REPS = int(os.environ.get("M1_REPS", "3"))
    MIN = float(os.environ.get("M1_MIN", "0.5"))
    MAX = float(os.environ.get("M1_MAX", "inf"))
    TIMEOUT = float(os.environ.get("M1_TIMEOUT", "300"))
    LOAD = float(os.environ.get("M1_LOAD", "2.0"))
    DECOMP = float(os.environ.get("M1_DECOMP", "2000"))
    TRIES = int(os.environ.get("M1_TRIES", "2"))
    WAIT = float(os.environ.get("M1_WAIT", "300"))
    NQMAX = float(os.environ.get("M1_NOTQUIET_MAX", "0.05"))
except ValueError:
    die(USAGE)
if TRIES < 1 or REPS < 1:
    die("M1_TRIES and M1_REPS must be at least 1")
ARMS = [a for a in re.split(r"[\s,]+", os.environ.get("M1_ARMS", "")) if a] or None
ONLY = re.compile(os.environ["M1_ONLY"]) if os.environ.get("M1_ONLY") else None
DRY = os.environ.get("M1_DRY") == "1"
FORCE = os.environ.get("M1_FORCE") == "1"
# the machine probes, by absolute path: a PATH without /bin or /usr/sbin
# must not turn them into "nothing seen"; the variables are for tests only
PS = os.environ.get("M1_PS") or "/bin/ps"
SYSCTL = os.environ.get("M1_SYSCTL") or "/usr/sbin/sysctl"
VMSTAT = os.environ.get("M1_VMSTAT") or "/usr/bin/vm_stat"
# m1_compare.py's node and config fields: a timed run must compute what the
# reference pass computed
NODE = ["final_nodes", "max_nodes", "final_width", "max_width", "final_qisq_size", "max_qisq_size",
        "t_count", "applied_gates", "n_qubits"]
CONFIG = ["benchmark", "dd", "canon", "bqd_family", "bqd_zero", "merging_rule", "rel_tol", "zero_tol",
          "tolerance", "wgt_norm_strat", "wgt_type", "wgt_inv_caching", "reorder", "workers", "shots",
          "min_node_tab_size", "max_node_tab_size", "min_wgt_tab_size", "max_wgt_tab_size",
          "min_cache_size", "max_cache_size"]


def runner(d):
    for c in (d, os.path.join(d, "qasm")):
        b = os.path.join(c, "run_qasm_on_qmdd")
        if os.path.isfile(b) and os.access(b, os.X_OK):
            return b
    return None


def binaries(d):
    """{"w1": runner, "w2": runner} of a binary-dir, as in m1_nodes.sh."""
    if os.path.isfile(d) and os.access(d, os.X_OK):
        return {"w1": d, "w2": d}
    if runner(d):
        return {"w1": runner(d), "w2": runner(d)}
    b1, b2 = runner(os.path.join(d, "bin-w1")), runner(os.path.join(d, "bin-w2"))
    if b1 and b2:
        return {"w1": b1, "w2": b2}
    die(f"no run_qasm_on_qmdd in {d}, {d}/qasm or {d}/bin-w1 and bin-w2")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


BIN = {"A": binaries(DA), "B": binaries(DB)}
SHA = {s: {r: sha256(p) for r, p in BIN[s].items()} for s in "AB"}
try:
    reflock = json.load(open(os.path.join(REF, "m1_nodes.lock.json")))
except (OSError, ValueError):
    die(f"{REF} is not an out-dir of m1_nodes.sh (no m1_nodes.lock.json)")
# the reference pass as the setup knows it: where it is, and which runners made it
REFKEY = {"path": os.path.realpath(REF), "lock_sha256": sha256(os.path.join(REF, "m1_nodes.lock.json"))}
REFST = {}


def ref_runs():
    """The finished runs of the reference pass: (name, arm, seconds, role, argv)."""
    runs = []
    for st in sorted(os.listdir(REF)):
        if not st.endswith(".status"):
            continue
        f = open(os.path.join(REF, st)).read().split()
        if len(f) < 4 or f[2] != "OK":
            continue
        name, arm = st[:-len(".status")], f[0]
        if arm == "trace" or (ARMS and arm not in ARMS) or (ONLY and not ONLY.search(name)):
            continue
        try:
            t = float(f[3])
        except ValueError:
            continue
        if not MIN <= t <= MAX:
            continue
        cmd = None
        for line in open(os.path.join(REF, name + ".out")):
            if line.startswith("cmd: "):
                cmd = shlex.split(line[5:])
        if not cmd or "-j" not in cmd:
            die(f"no command in {REF}/{name}.out")
        role = "w2" if cmd[0] == reflock["w2"]["path"] and cmd[0] != reflock["w1"]["path"] else "w1"
        rsha = next((reflock[k]["sha256"] for k in ("w1", "w2") if reflock[k]["path"] == cmd[0]), None)
        if rsha != SHA["A"][role] and not FORCE:
            die(f"{name}: the reference pass ran {cmd[0]}, not A's {role} runner {BIN['A'][role]} "
                "(by SHA-256); M1_FORCE=1 overrides")
        try:
            REFST[name] = json.load(open(os.path.join(REF, name + ".json")))["statistics"]
        except (OSError, ValueError, KeyError):
            die(f"no statistics in {REF}/{name}.json")
        runs.append((name, arm, t, role, cmd))
    return runs


RUNS = sorted(ref_runs(), key=lambda r: (r[2], r[0]))
if not RUNS or ARMS and set(ARMS) - {r[1] for r in RUNS}:
    die(f"no run of {', '.join(sorted(set(ARMS or []) - {r[1] for r in RUNS})) or 'any arm'} selected from {REF} "
        f"(M1_MIN {MIN}, M1_MAX {MAX}, M1_ONLY {os.environ.get('M1_ONLY') or 'none'})")
CSV = os.path.join(OUT, "timing.csv")
COLS = ["run", "arm", "attempt", "rep", "side", "rc", "sim_s", "wall_s", "user_s", "sys_s", "maxrss_mb",
        "final_nodes", "max_nodes", "load1", "started", "load1_end", "others", "pressure", "swapins_d",
        "swapouts_d", "pageouts_d", "compressions_d", "decompressions_d", "swap_used_mb", "probe_fail",
        "machine", "runner_sha256", "node_diff"]
# the six measurements of an attempt, in the order they are taken: A1 B1 B2 A2 A3 B3
MEAS = [(rep, side) for rep in range(1, REPS + 1) for side in (("A", "B") if rep % 2 else ("B", "A"))]


def done_rows():
    rows = []
    if os.path.exists(CSV):
        with open(CSV, newline="") as f:
            rows = list(csv.DictReader(f))
    return rows


def ok(r):
    return r["rc"] == "0" and r["sim_s"] != ""


# ---------------------------------------------------------------------------------------------------------------
# the machine

VM = {"Swapins": "swapins", "Swapouts": "swapouts", "Pageouts": "pageouts", "Compressions": "compressions",
      "Decompressions": "decompressions"}


def probe(argv):
    """(output, '') of a probe, or (None, why) when it could not run, failed, timed out or printed nothing."""
    try:
        p = subprocess.run(argv, capture_output=True, text=True, timeout=10, stdin=subprocess.DEVNULL)
    except subprocess.TimeoutExpired:
        return None, "timed out after 10 s"
    except (OSError, subprocess.SubprocessError) as e:
        return None, f"could not run ({e.__class__.__name__})"
    if p.returncode != 0:
        err = (p.stderr.strip().splitlines() or [""])[0][:100]
        return None, f"exit {p.returncode}" + (f" ({err})" if err else "")
    if not p.stdout.strip():
        return None, "printed nothing"
    return p.stdout, ""


def machine():
    """The machine as the probes see it now: the 1-minute load, the number of
    processes and of other simulators, the memory pressure level (1 normal,
    2 warn, 4 critical), the swap in use and vm_stat's counters. A probe that
    gives no reading leaves its fields None and is named in fail."""
    m = dict(t=time.time(), load1=None, procs=None, others=None, pressure=None, swap_mb=None, fail=[])
    m.update((v, None) for v in VM.values())
    out, why = probe([PS, "-axo", "pid=,command="])
    if out is not None:
        procs = [l.split(None, 1) for l in out.splitlines() if l.strip()]
        # a listing without this very process is not a listing of the machine
        if not any(p[0] == str(os.getpid()) for p in procs):
            why = "its output does not list this process"
        else:
            m["procs"] = len(procs)
            m["others"] = sum(1 for p in procs if len(p) > 1 and
                              os.path.basename((p[1].split() or [""])[0]).startswith("run_qasm_on_"))
    if why:
        m["fail"].append(f"ps ({PS}): {why}")
    out, why = probe([SYSCTL, "vm.loadavg", "kern.memorystatus_vm_pressure_level", "vm.swapusage"])
    if why:
        m["fail"].append(f"sysctl ({SYSCTL}): {why}")
    else:
        v = dict(l.split(":", 1) for l in out.splitlines() if ":" in l)
        lm = re.match(r"\s*\{\s*([\d.]+)\s", v.get("vm.loadavg", ""))
        pl = v.get("kern.memorystatus_vm_pressure_level", "").strip()
        sw = re.search(r"used = ([\d.]+)M", v.get("vm.swapusage", ""))
        if lm:
            m["load1"] = float(lm.group(1))
        else:
            m["fail"].append(f"sysctl vm.loadavg ({SYSCTL}): no reading")
        if pl.isdigit():
            m["pressure"] = pl
        else:
            m["fail"].append(f"sysctl kern.memorystatus_vm_pressure_level ({SYSCTL}): no reading")
        if sw:
            m["swap_mb"] = sw.group(1)
        else:
            m["fail"].append(f"sysctl vm.swapusage ({SYSCTL}): no reading")
    out, why = probe([VMSTAT])
    if out is not None:
        vm = dict(re.findall(r'^"?([A-Za-z ]+)"?:\s+(\d+)\.', out, re.M))
        miss = [k for k in VM if k not in vm]
        if miss:
            why = "no " + ", ".join(miss) + " in its output"
        else:
            m.update((VM[k], int(vm[k])) for k in VM)
    if why:
        m["fail"].append(f"vm_stat ({VMSTAT}): {why}")
    return m


def describe(m):
    return (f"load {m['load1']} (sysctl vm.loadavg), {m['others']} other simulators among {m['procs']} processes "
            f"(ps), memory pressure level {m['pressure']}, swap used {m['swap_mb']} MB; vm_stat: swap-ins "
            f"{m['swapins']}, swap-outs {m['swapouts']}, pageouts {m['pageouts']}, compressions {m['compressions']}, "
            f"decompressions {m['decompressions']}")


def strays():
    """Runners still writing into OUT, left by a call that was killed (they
    run in a session of their own, so killing the driver leaves them)."""
    out, why = probe([PS, "-axo", "pid=,command="])
    if out is None:
        die(f"cannot look for runners of an earlier call: ps ({PS}): {why}")
    return [l.split()[0] for l in out.splitlines() if "run_qasm_on_" in l and OUT + "/" in l]


def num(r, k):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return None


def unquiet(r):
    """Why the machine was not quiet while row r was measured, or '', with the
    current thresholds. A field without a reading counts as not quiet."""
    why = []
    if r["probe_fail"]:
        why.append("probe failed: " + r["probe_fail"])
    if r["others"] == "":
        why.append("no reading of the other simulators")
    elif r["others"] != "0":
        why.append(f"{r['others']} other simulators")
    l0, l1 = num(r, "load1"), num(r, "load1_end")
    if l0 is None or l1 is None:
        why.append("no reading of the load")
    elif max(l0, l1) > LOAD:
        why.append(f"load {r['load1']}/{r['load1_end']}")
    if r["pressure"] == "":
        why.append("no reading of the memory pressure")
    elif r["pressure"] != "1":
        why.append("memory pressure " + r["pressure"])
    if r["swapouts_d"] == "":
        why.append("no reading of the swap-outs")
    elif r["swapouts_d"] != "0":
        why.append(f"{r['swapouts_d']} swap-outs")
    d, w = num(r, "decompressions_d"), num(r, "wall_s")
    if d is None or w is None:
        why.append("no reading of the decompressions")
    elif d > DECOMP * w:
        why.append(f"{d:.0f} decompressions in {w:.1f} s ({d / max(w, 1e-6):.0f}/s > M1_DECOMP {DECOMP:g})")
    return ", ".join(why)


def calm(a, b):
    """Why the machine is not quiet enough to start a retry, judged by two
    looks a and b: '' when it is."""
    if a["fail"] or b["fail"]:
        return "probe failed: " + "; ".join(sorted(set(a["fail"] + b["fail"])))
    why, dt = [], max(b["t"] - a["t"], 1e-3)
    if b["others"]:
        why.append(f"{b['others']} other simulators")
    if b["load1"] > LOAD - 1:
        why.append(f"load {b['load1']:.2f} > M1_LOAD - 1")
    if b["pressure"] != "1":
        why.append("memory pressure " + b["pressure"])
    if b["swapouts"] > a["swapouts"]:
        why.append(f"{b['swapouts'] - a['swapouts']} swap-outs")
    if (b["decompressions"] - a["decompressions"]) / dt > DECOMP:
        why.append(f"{(b['decompressions'] - a['decompressions']) / dt:.0f} decompressions/s")
    return ", ".join(why)


# ---------------------------------------------------------------------------------------------------------------
# the state of a run: its attempts

def attempts_of(rows, name):
    """{attempt: {(rep, side): [rows in the order made]}} of a run."""
    at = {}
    for r in rows:
        if r["run"] == name:
            at.setdefault(int(r["attempt"]), {}).setdefault((int(r["rep"]), r["side"]), []).append(r)
    return at


def attempt_state(meas):
    """The final row of each measurement of an attempt (its first row of rc 0,
    or its last when M1_TRIES failed), the measurements still pending, and the
    failed final rows."""
    final, pending, failed = {}, [], []
    for k in MEAS:
        rs = meas.get(k, [])
        good = [r for r in rs if ok(r)]
        if good:
            final[k] = good[0]
        elif len(rs) >= TRIES:
            final[k] = rs[-1]
            failed.append(rs[-1])
        else:
            pending.append(k)
    return final, pending, failed


def node_wrong(rs):
    return bool(any(r["node_diff"] for r in rs) or len({(r["final_nodes"], r["max_nodes"]) for r in rs}) > 1)


def run_status(rows, name):
    """dict(st=..., attempt=k, rows=final rows of attempt k, noisy=[(k, rows, why)], tried=complete attempts):
         quiet      done: attempt k is complete, correct and quiet (its rows give the medians)
         failed     done: a measurement of attempt k failed or timed out M1_TRIES times
         wrong      done: attempt k is complete and its node or config fields differ
         exhausted  done: M1_TRIES complete attempts, none quiet (k the last)
         todo       not done: attempt k is to be measured (begun, or not)"""
    at = attempts_of(rows, name)
    noisy, complete, open_k = [], 0, None
    for k in sorted(at):
        final, pending, failed = attempt_state(at[k])
        if pending:
            open_k = k if open_k is None else open_k
            continue
        complete += 1
        rs = [final[m] for m in MEAS]
        if failed:
            return dict(st="failed", attempt=k, rows=rs, noisy=noisy, tried=complete)
        if node_wrong(rs):
            return dict(st="wrong", attempt=k, rows=rs, noisy=noisy, tried=complete)
        why = [f"{r['side']}{r['rep']}: {unquiet(r)}" for r in rs if unquiet(r)]
        if not why:
            return dict(st="quiet", attempt=k, rows=rs, noisy=noisy, tried=complete)
        noisy.append((k, rs, why))
    if open_k is not None:
        return dict(st="todo", attempt=open_k, rows=[], noisy=noisy, tried=complete)
    if complete >= TRIES:
        return dict(st="exhausted", attempt=max(at), rows=noisy[-1][1], noisy=noisy, tried=complete)
    return dict(st="todo", attempt=complete + 1, rows=[], noisy=noisy, tried=complete)


def pending_of(rows, name, k):
    at = attempts_of(rows, name)
    return attempt_state(at.get(k, {}))[1]


# ---------------------------------------------------------------------------------------------------------------
# the checks of a call: the out-dir's setup, timing.csv's columns, the machine probes

setup = {s: {r: {"path": BIN[s][r], "sha256": SHA[s][r]} for r in ("w1", "w2")} for s in "AB"}
setup.update(ref=REF, ref_key=REFKEY, reps=REPS, timeout=TIMEOUT)
SETF = os.path.join(OUT, "m1_timing.setup.json")


def setup_refusal():
    """Why the out-dir does not take this call, or ''."""
    if os.path.exists(SETF):
        try:
            old = json.load(open(SETF))
            key = lambda u: ([u[s][r]["sha256"] for s in "AB" for r in ("w1", "w2")], u["reps"], u["timeout"],
                             u["ref_key"])
            differs = key(old) != key(setup)
        except (OSError, ValueError, KeyError, TypeError):
            differs = True
        if differs and not FORCE:
            return (f"{OUT} holds timings of other runners, repetitions, timeout or reference pass, or of an older "
                    f"m1_timing.sh ({SETF}); use a new out-dir, or M1_FORCE=1 to mix them")
    if os.path.exists(CSV) and open(CSV).readline().strip() != ",".join(COLS):
        return f"{CSV} has other columns (an older m1_timing.sh); use a new out-dir"
    return ""


def machine_check():
    """Every probe once: refuse the call if one gives no reading."""
    m = machine()
    if m["fail"]:
        die("refused: a machine probe gives no reading, so no measurement could tell a quiet machine from a busy "
            "one: " + "; ".join(m["fail"]))
    return m


if DRY:
    est = sum(2 * REPS * (t + 0.5) for _, _, t, _, _ in RUNS)
    for name, arm, t, role, _ in RUNS:
        print(f"{name:55s} {arm:16s} {role}  ref {t:8.2f} s")
    print(f"m1_timing: {len(RUNS)} runs x {REPS} repetitions x 2 sides, about {est / 3600:.1f} h at the "
          f"reference pass's speed")
    for s in "AB":
        print(f"  {s}: {BIN[s]['w1']}" + ("" if BIN[s]["w2"] == BIN[s]["w1"] else f", above 64 qubits {BIN[s]['w2']}"))
    why = setup_refusal()
    if why:
        die(why)
    m = machine_check()
    print("m1_timing: machine now: " + describe(m))
    print(f"m1_timing: {OUT} " + ("does not exist yet" if not os.path.exists(SETF) else "takes this call "
                                 + ("(M1_FORCE=1)" if FORCE else "(its setup matches)")))
    sys.exit(0)

m = machine_check()
os.makedirs(OUT, exist_ok=True)
# one call at a time per out-dir; the lock goes with the process
LOCKFD = open(os.path.join(OUT, "m1_timing.lock"), "w")
try:
    fcntl.flock(LOCKFD, fcntl.LOCK_EX | fcntl.LOCK_NB)
except OSError:
    die(f"another m1_timing.sh works on {OUT}")
why = setup_refusal()
if why:
    die(why)
if not os.path.exists(SETF):
    json.dump(setup, open(SETF, "w"), indent=1)
LOG = open(os.path.join(OUT, "m1_timing.log"), "a")


def log(msg):
    LOG.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")
    LOG.flush()


def say(msg):
    print("m1_timing: " + msg, flush=True)
    log(msg)


# the runner reads these; the first two silently defeat --merging=abs, and
# run_arm.sh and m1_nodes.sh drop them too
ENV = {k: v for k, v in os.environ.items()
       if k not in ("QSYLVAN_REL_TOL", "QSYLVAN_ZERO_TOL", "LIMDD_NO_WGT_GC", "LIMDD_GC_VERBOSE")}

t0 = time.time()
while strays():
    if time.time() - t0 > TIMEOUT + 30:
        die(f"runners of an earlier call still write into {OUT}: pids {' '.join(strays())}")
    time.sleep(1)
log(f"call: A {DA}, B {DB}, reference {REF}, {len(RUNS)} runs selected (M1_MIN {MIN}, M1_MAX {MAX}, "
    f"M1_ARMS {os.environ.get('M1_ARMS', '')}, M1_ONLY {os.environ.get('M1_ONLY', '')}), budget {BUDGET:.0f} s; "
    f"M1_LOAD {LOAD:g}, M1_DECOMP {DECOMP:g}, M1_TRIES {TRIES}, M1_WAIT {WAIT:g}, M1_NOTQUIET_MAX {NQMAX:g}")
say("machine at the start: " + describe(m))
if m["others"] or m["load1"] > LOAD or m["pressure"] != "1":
    msg = (f"WARNING: the machine is not quiet (load {m['load1']:.2f} > M1_LOAD {LOAD:g}, {m['others']} other "
           f"simulators, memory pressure {m['pressure']}); measurements taken now will be taken again")
    print("m1_timing: " + msg, file=sys.stderr)
    log(msg)

child = None


def stop(signum, frame):
    if child is not None:
        try:
            os.killpg(child.pid, signal.SIGKILL)
        except OSError:
            pass
    log(f"stopped by signal {signum}")
    sys.exit(130)


signal.signal(signal.SIGINT, stop)
signal.signal(signal.SIGTERM, stop)


def measure(name, arm, attempt, rep, side, role, cmd):
    global child
    d = os.path.join(OUT, side, f"rep{rep}")
    os.makedirs(d, exist_ok=True)
    base = os.path.join(d, name + ("" if attempt == 1 else f".attempt{attempt}"))
    js = base + ".json"
    argv = list(cmd)
    argv[0] = BIN[side][role]
    argv[argv.index("-j") + 1] = js
    if os.path.exists(js):
        os.unlink(js)
    m0 = machine()
    started = time.strftime("%Y-%m-%d %H:%M:%S")
    t0 = time.perf_counter()
    with open(base + ".log", "w") as out:
        child = subprocess.Popen(argv, stdin=subprocess.DEVNULL, stdout=out, stderr=subprocess.STDOUT,
                                 env=ENV, start_new_session=True)
    # wait4 blocks, so the driver takes no CPU while the run is timed; a
    # timer thread kills the run at the timeout (a daemon, so that a signal
    # ends the driver at once)
    fired = []
    timer = threading.Timer(TIMEOUT, lambda: (fired.append(1), os.killpg(child.pid, signal.SIGKILL)))
    timer.daemon = True
    timer.start()
    _, status, ru = os.wait4(child.pid, 0)
    timer.cancel()
    wall = time.perf_counter() - t0
    m1 = machine()
    rc = 124 if fired else os.waitstatus_to_exitcode(status)
    child.returncode = rc
    child = None
    st = {}
    try:
        st = json.load(open(js))["statistics"]
    except (OSError, ValueError, KeyError):
        pass
    ref, diff = REFST[name], []
    if st:
        diff = [f"{k}={ref.get(k)}/{st.get(k)}" for k in NODE + CONFIG
                if (k in ref) != (k in st) or k in ref and ref[k] != st[k]]
    rss = ru.ru_maxrss / (1 << 20 if sys.platform == "darwin" else 1 << 10)
    both = lambda k: None if m0[k] is None or m1[k] is None else (m0[k], m1[k])
    dlt = lambda k: "" if both(k) is None else m1[k] - m0[k]
    row = dict(run=name, arm=arm, attempt=attempt, rep=rep, side=side, rc=rc, sim_s=st.get("simulation_time", ""),
               wall_s=f"{wall:.4f}", user_s=f"{ru.ru_utime:.4f}", sys_s=f"{ru.ru_stime:.4f}",
               maxrss_mb=f"{rss:.1f}", final_nodes=st.get("final_nodes", ""), max_nodes=st.get("max_nodes", ""),
               load1="" if m0["load1"] is None else f"{m0['load1']:.2f}", started=started,
               load1_end="" if m1["load1"] is None else f"{m1['load1']:.2f}",
               others="" if both("others") is None else max(both("others")),
               pressure="" if both("pressure") is None else max(both("pressure"), key=int),
               swapins_d=dlt("swapins"), swapouts_d=dlt("swapouts"), pageouts_d=dlt("pageouts"),
               compressions_d=dlt("compressions"), decompressions_d=dlt("decompressions"),
               swap_used_mb=m1["swap_mb"] or "", probe_fail="; ".join(sorted(set(m0["fail"] + m1["fail"]))),
               machine="", runner_sha256=SHA[side][role], node_diff=" ".join(diff))
    row = {k: str(v) for k, v in row.items()}
    row["machine"] = ("NOT QUIET: " + unquiet(row)) if unquiet(row) else "quiet"
    new = not os.path.exists(CSV)
    with open(CSV, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        if new:
            w.writeheader()
        w.writerow(row)
    print(f"{side} rep{rep} {name:55s} rc={rc} sim={row['sim_s']} wall={wall:.2f} user={ru.ru_utime:.2f}"
          + (f" attempt {attempt}" if attempt > 1 else "")
          + (" NODES DIFFER " + row["node_diff"] if diff else "")
          + ("" if row["machine"] == "quiet" else " " + row["machine"]), flush=True)


def wait_quiet(name, attempt, limit):
    """Before a retry: wait until the machine is quiet, looking every 30 s
    (the first look after 5 s), at most `limit` seconds. True: go on, the
    machine being quiet or M1_WAIT spent in vain; False: the call's budget
    cut the wait short in vain, the retry is left to the next call."""
    if WAIT <= 0:
        return True
    t0 = time.time()
    a, step, why = machine(), 5.0, ""
    while True:
        time.sleep(max(0.0, min(step, limit - (time.time() - t0))))
        b = machine()
        why = calm(a, b)
        if not why or time.time() - t0 >= limit:
            break
        a, step = b, 30.0
    waited = time.time() - t0
    if not why:
        say(f"retry of {name} (attempt {attempt}) after {waited:.0f} s of waiting: the machine is quiet")
        return True
    if limit >= WAIT:
        say(f"retry of {name} (attempt {attempt}) after {waited:.0f} s of waiting (M1_WAIT): the machine is still "
            f"not quiet ({why}); measuring anyway")
        return True
    say(f"retry of {name} (attempt {attempt}): the machine is still not quiet after {waited:.0f} s, the rest of this "
        f"call's budget ({why}); left to the next call")
    return False


# ---------------------------------------------------------------------------------------------------------------
# the call: the runs not done, those begun first, then by attempt and reference time; a run measured while the
# machine was not quiet goes back in the queue, behind the runs not yet measured, and is waited for

rows = done_rows()
BYNAME = {r[0]: r for r in RUNS}
queue = []
for i, (name, arm, t, role, cmd) in enumerate(RUNS):
    s = run_status(rows, name)
    if s["st"] == "todo":
        begun = s["attempt"] in attempts_of(rows, name)
        heapq.heappush(queue, (0 if begun else s["attempt"], t, i, s["attempt"]))
t_start, pairs, tried, over = time.time(), 0, set(), False
while queue and not over:
    _, t, i, attempt = heapq.heappop(queue)
    name, arm, _, role, cmd = RUNS[i]
    rows = done_rows()
    s = run_status(rows, name)
    if s["st"] != "todo" or s["attempt"] != attempt:
        continue
    # a retry not yet begun waits for a quiet machine first: the full M1_WAIT
    # at the start of a call, otherwise what the budget leaves
    retry = attempt > 1 and attempt not in attempts_of(rows, name)
    for rep in range(1, REPS + 1):
        pend = pending_of(done_rows(), name, attempt)
        todo = [side for side in (("A", "B") if rep % 2 else ("B", "A"))
                if (rep, side) in pend and (name, attempt, rep, side) not in tried]
        if not todo:
            continue
        est = len(todo) * (1.5 * t + 1.0)
        if pairs and time.time() - t_start + est > BUDGET:
            over = True
            break
        if retry:
            retry = False
            if not wait_quiet(name, attempt, WAIT if not pairs else
                              min(WAIT, BUDGET - (time.time() - t_start) - est)):
                over = True
                break
        for side in todo:
            tried.add((name, attempt, rep, side))
            measure(name, arm, attempt, rep, side, role, cmd)
        pairs += 1
    s = run_status(done_rows(), name)
    if s["st"] == "todo" and s["attempt"] > attempt:
        say(f"{name}: attempt {attempt} was not quiet ({'; '.join(s['noisy'][-1][2])}); attempt {s['attempt']} "
            f"of {TRIES} after the runs not yet measured")
        heapq.heappush(queue, (s["attempt"], t, i, s["attempt"]))
    elif s["st"] == "exhausted":
        say(f"{name}: attempt {attempt} was not quiet ({'; '.join(s['noisy'][-1][2])}); its {TRIES} tries are "
            f"used up")


# ---------------------------------------------------------------------------------------------------------------
# the summary

def median(v):
    v = sorted(v)
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def pct(v, q):
    v = sorted(v)
    return v[min(len(v) - 1, int(math.ceil(q * len(v))) - 1)]


def gmean(v):
    return math.exp(sum(math.log(x) for x in v) / len(v))


def stats(v):
    return f"n {len(v):4d}  geomean {gmean(v):6.3f}  p90 {pct(v, 0.9):6.3f}  max {max(v):6.3f}  min {min(v):6.3f}"


def kshare(r):
    return float(r["sys_s"]) / max(1e-9, float(r["user_s"]) + float(r["sys_s"]))


rows = done_rows()
names = {r[0] for r in RUNS}
status = {name: run_status(rows, name) for name, *_ in RUNS}
left = 0
for name, *_ in RUNS:
    s = status[name]
    if s["st"] == "todo":
        left += len(pending_of(rows, name, s["attempt"]))
out = [f"m1_timing: A {DA}", f"           B {DB}", f"           reference pass {REF}",
       "           runners (SHA-256): " + ", ".join(f"{s} {r} {SHA[s][r][:12]}" for s in "AB" for r in ("w1", "w2")),
       f"{len(RUNS)} runs selected (reference time {MIN} to {MAX} s, M1_ARMS {os.environ.get('M1_ARMS') or 'all'}, "
       f"M1_ONLY {os.environ.get('M1_ONLY') or 'none'}), {REPS} repetitions per side, M1_TRIES {TRIES}; "
       f"{left} measurements left"]
ratios, cpu_ratios, wrong, failed, exhausted, again, all_r = {}, {}, [], [], [], [], []
table = []
for name, arm, t, role, _ in RUNS:
    s = status[name]
    rs = s["rows"]
    if s["noisy"] and s["st"] != "exhausted":
        again.append(f"{name}: " + " | ".join(f"attempt {k}: " + "; ".join(w) for k, _, w in s["noisy"])
                     + {"quiet": f"; attempt {s['attempt']} quiet", "todo": "; not done"}.get(s["st"], f"; {s['st']}"))
    if s["st"] == "failed":
        failed.append(f"{name}: attempt {s['attempt']}: "
                      + ", ".join(f"{r['side']}{r['rep']} rc={r['rc']}" for r in rs if not ok(r)))
        continue
    if s["st"] == "wrong":
        nd = sorted({r["node_diff"] for r in rs if r["node_diff"]})
        wrong.append(f"{name}: " + ", ".join(f"{r['side']}{r['rep']} {r['final_nodes']}/{r['max_nodes']}" for r in rs)
                     + ("; against the reference " + " | ".join(nd) if nd else ""))
        continue
    if s["st"] not in ("quiet", "exhausted"):
        continue
    ma = median([float(r["sim_s"]) for r in rs if r["side"] == "A"])
    mb = median([float(r["sim_s"]) for r in rs if r["side"] == "B"])
    ua = median([float(r["user_s"]) for r in rs if r["side"] == "A"])
    ub = median([float(r["user_s"]) for r in rs if r["side"] == "B"])
    if ma >= MIN and ma > 0 and mb > 0:
        all_r.append(mb / ma)
    if s["st"] == "exhausted":
        exhausted.append(f"{name}: " + " | ".join(f"attempt {k}: " + "; ".join(w) for k, _, w in s["noisy"]))
        continue
    ka = median([kshare(r) for r in rs if r["side"] == "A"])
    kb = median([kshare(r) for r in rs if r["side"] == "B"])
    table.append((mb / ma if ma > 0 else float("nan"), name, arm, ma, mb, ub / ua if ua > 0 else float("nan"),
                  ua, ub, ka, kb))
    if ma >= MIN and ua > 0:
        ratios.setdefault(arm, []).append(mb / ma)
        cpu_ratios.setdefault(arm, []).append(ub / ua)
measured = sum(1 for name in names if status[name]["tried"] > 0)
share = len(exhausted) / measured if measured else 0.0

out.append("\nratio B/A of the median simulation_time, runs with A >= %g s, measured on a quiet machine:" % MIN)
allr, allc = [], []
for arm in sorted(ratios):
    out.append(f"  {arm:18s} {stats(ratios[arm])}")
    allr += ratios[arm]
    allc += cpu_ratios[arm]
if allr:
    out.append(f"  {'all':18s} {stats(allr)}")
if exhausted and all_r:
    out.append(f"  {'incl. not quiet':18s} {stats(all_r)}")
out.append("\nratio B/A of the median user CPU time (the runner's rusage), the same runs:")
for arm in sorted(cpu_ratios):
    out.append(f"  {arm:18s} {stats(cpu_ratios[arm])}")
if allc:
    out.append(f"  {'all':18s} {stats(allc)}")
table.sort(reverse=True)
out.append("\nthe largest ratios (ratio, run, median simulation_time A s, B s; user CPU ratio, median user A s, B s; "
           "kernel share sys/(user+sys) A, B, audit only):")
for q, name, arm, ma, mb, c, ua, ub, ka, kb in table[:15]:
    out.append(f"  {q:6.3f}  {name:55s} {ma:9.3f} {mb:9.3f}   {c:6.3f} {ua:9.3f} {ub:9.3f}   {ka:5.3f} {kb:5.3f}")
if wrong:
    out.append("\nNODE OR CONFIG FIELDS DIFFER (a correctness failure; left out of the ratios):")
    out += ["  " + w for w in wrong]
if failed:
    out.append("\nruns that failed or timed out (left out of the ratios):")
    out += ["  " + w for w in failed]
if exhausted:
    out.append(f"\nNOT QUIET, TRIES USED UP: {len(exhausted)} of {measured} runs measured ({share:.1%}; "
               f"M1_NOTQUIET_MAX {NQMAX:g}), left out of the ratios (M1_LOAD {LOAD:g}, M1_DECOMP {DECOMP:g}):")
    out += ["  " + w for w in exhausted[:30]] + ([f"  ... {len(exhausted) - 30} more in timing.csv"]
                                                 if len(exhausted) > 30 else [])
if again:
    out.append(f"\nmeasured again, the machine not quiet in an earlier attempt ({len(again)} runs; those rows stay in "
               "timing.csv and count nowhere):")
    out += ["  " + w for w in again[:30]] + ([f"  ... {len(again) - 30} more in timing.csv"] if len(again) > 30 else [])
cur = [r for r in rows if r["run"] in names]
mix = sorted({(r["side"], r["runner_sha256"][:12]) for r in cur
              if r["runner_sha256"] not in (SHA[r["side"]]["w1"], SHA[r["side"]]["w2"])})
if mix:
    out.append("\nROWS FROM OTHER RUNNERS than this call's (M1_FORCE): "
               + ", ".join(f"{s} {h} ({sum(1 for r in cur if r['side'] == s and r['runner_sha256'][:12] == h)} rows)"
                           for s, h in mix))
if cur:
    l0 = [x for x in (num(r, "load1") for r in cur) if x is not None]
    l1 = [x for x in (num(r, "load1_end") for r in cur) if x is not None]
    ks = [kshare(r) for r in cur]
    dr = [num(r, "decompressions_d") / max(num(r, "wall_s"), 1e-6) for r in cur
          if num(r, "decompressions_d") is not None and num(r, "wall_s") is not None]
    nz = lambda k: sum(r[k] not in ("", "0") for r in cur)
    out.append(f"\nmachine over all {len(cur)} measurements (every attempt): not quiet "
               f"{sum(1 for r in cur if unquiet(r))}; load average at the start median "
               f"{median(l0) if l0 else float('nan'):.2f}, max {max(l0) if l0 else float('nan'):.2f}, at the end median "
               f"{median(l1) if l1 else float('nan'):.2f}, max {max(l1) if l1 else float('nan'):.2f}; with other "
               f"simulators {nz('others')}, memory pressure above normal "
               f"{sum(r['pressure'] not in ('', '1') for r in cur)}, "
               f"with swap-outs {nz('swapouts_d')}, with swap-ins {nz('swapins_d')}, with pageouts {nz('pageouts_d')}, "
               f"with compressions {nz('compressions_d')}; decompressions per second median "
               f"{median(dr) if dr else float('nan'):.0f}, max {max(dr) if dr else float('nan'):.0f}, above M1_DECOMP "
               f"{sum(x > DECOMP for x in dr)}; a probe failed {sum(1 for r in cur if r['probe_fail'])}; kernel share of "
               f"the runs' CPU time median {median(ks):.3f}, max {max(ks):.3f}")
code = 3 if left else 5 if share > NQMAX else 4 if wrong or failed else 0
text = "\n".join(out)
print(text)
open(os.path.join(OUT, "timing_summary.txt"), "w").write(text + "\n")
end = {0: "complete",
       4: f"complete, but {len(wrong)} runs differ in node or config fields and {len(failed)} failed (exit 4)",
       5: f"complete, but {len(exhausted)} of {measured} runs measured ({share:.1%}) had their tries used up while "
          f"the machine was not quiet, more than M1_NOTQUIET_MAX {NQMAX:g} (exit 5): not a timing result"
          + (f"; also {len(wrong)} runs differ and {len(failed)} failed" if wrong or failed else "")}.get(code, "")
if code == 0 and exhausted:
    end += f"; {len(exhausted)} runs had their tries used up while the machine was not quiet ({share:.1%})"
print("m1_timing: " + end if not left else f"m1_timing: {left} measurements left; call again")
log(end if not left else f"{left} measurements left")
sys.exit(code)
PY
