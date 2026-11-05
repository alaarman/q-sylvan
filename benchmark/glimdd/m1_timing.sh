#!/bin/bash
# Paired A/B timing of two builds, for the timing half of the no-regression
# gate of the glimdd milestones (plan M1: "times within noise"). Run it on a
# quiet machine only: nothing else running, no swapping. Under other load
# the times say nothing (benchmark/exactdd/amendment/REPRODUCE.md, "Timing").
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
#                   the bin-w2 runner of A and B here.
# <out-dir>         A/rep<k>/ and B/rep<k>/ hold the JSONs, timing.csv one row
#                   per run, timing_summary.txt the summary.
# [budget-seconds]  no pair of runs starts after this many seconds, or when
#                   its estimate would end beyond them (default 450); so a
#                   call takes at most about 9 minutes, and can be repeated.
#
# Each run is timed M1_REPS times on both sides, one process at a time, A and
# B alternating with the order reversed each repetition (AB, BA, AB), so a
# drift of the machine hits both alike. Measured: simulation_time from the
# JSON (the runner's own clock around the circuit, what the paper reports),
# the process's wall time, and its user and system CPU time and maximum RSS
# from wait4. Resumable: a run with a row in timing.csv is not repeated.
#
# The summary, over the runs with every repetition done on both sides: the
# medians per side, the ratio B/A of the medians per run, and per arm and
# overall the geometric mean, the 90th percentile and the maximum of that
# ratio, for runs whose median on A is at least M1_MIN; also any run whose
# node counts differ between the sides or the repetitions (a correctness
# failure, not a timing one).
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
#   M1_DRY=1    print the plan and stop
# Needs python3 (standard library only).
#
# Written on 4 Nov 2026 and so far run only with stub runners that write a
# fake JSON, to test the plan, the alternation, resuming, the budget and the
# summary; it has not yet timed a simulator.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
exec python3 - "$HERE" "$@" <<'PY'
import csv, json, math, os, re, shlex, signal, subprocess, sys, threading, time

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
except ValueError:
    die(USAGE)
ARMS = [a for a in re.split(r"[\s,]+", os.environ.get("M1_ARMS", "")) if a] or None
ONLY = re.compile(os.environ["M1_ONLY"]) if os.environ.get("M1_ONLY") else None
DRY = os.environ.get("M1_DRY") == "1"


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


BIN = {"A": binaries(DA), "B": binaries(DB)}
try:
    reflock = json.load(open(os.path.join(REF, "m1_nodes.lock.json")))
except (OSError, ValueError):
    die(f"{REF} is not an out-dir of m1_nodes.sh (no m1_nodes.lock.json)")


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
        runs.append((name, arm, t, role, cmd))
    return runs


RUNS = sorted(ref_runs(), key=lambda r: (r[2], r[0]))
CSV = os.path.join(OUT, "timing.csv")
COLS = ["run", "arm", "rep", "side", "rc", "sim_s", "wall_s", "user_s", "sys_s", "maxrss_mb",
        "final_nodes", "max_nodes", "load1", "started"]


def done_rows():
    rows = []
    if os.path.exists(CSV):
        with open(CSV, newline="") as f:
            rows = list(csv.DictReader(f))
    return rows


if DRY:
    est = sum(2 * REPS * (t + 0.5) for _, _, t, _, _ in RUNS)
    for name, arm, t, role, _ in RUNS:
        print(f"{name:55s} {arm:16s} {role}  ref {t:8.2f} s")
    print(f"m1_timing: {len(RUNS)} runs x {REPS} repetitions x 2 sides, about {est / 3600:.1f} h at the "
          f"reference pass's speed")
    for s in "AB":
        print(f"  {s}: {BIN[s]['w1']}" + ("" if BIN[s]["w2"] == BIN[s]["w1"] else f", above 64 qubits {BIN[s]['w2']}"))
    sys.exit(0)

os.makedirs(OUT, exist_ok=True)
done = {(r["run"], r["rep"], r["side"]) for r in done_rows()}
others = [l for l in subprocess.run(["ps", "-axo", "command="], capture_output=True, text=True).stdout.splitlines()
          if "run_qasm_on_qmdd" in l]
if others or os.getloadavg()[0] > 1.5:
    print(f"m1_timing: WARNING: the machine is not quiet (load {os.getloadavg()[0]:.1f}, "
          f"{len(others)} other runners); these times are not usable for the gate", file=sys.stderr)

child = None


def stop(signum, frame):
    if child is not None:
        try:
            os.killpg(child.pid, signal.SIGKILL)
        except OSError:
            pass
    sys.exit(130)


signal.signal(signal.SIGINT, stop)
signal.signal(signal.SIGTERM, stop)


def measure(name, arm, rep, side, role, cmd):
    global child
    d = os.path.join(OUT, side, f"rep{rep}")
    os.makedirs(d, exist_ok=True)
    js = os.path.join(d, name + ".json")
    argv = list(cmd)
    argv[0] = BIN[side][role]
    argv[argv.index("-j") + 1] = js
    if os.path.exists(js):
        os.unlink(js)
    load1 = os.getloadavg()[0]
    started = time.strftime("%Y-%m-%d %H:%M:%S")
    t0 = time.perf_counter()
    child = subprocess.Popen(argv, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                             stderr=subprocess.DEVNULL, start_new_session=True)
    # wait4 blocks, so the driver takes no CPU while the run is timed; a
    # timer thread kills the run at the timeout
    fired = []
    timer = threading.Timer(TIMEOUT, lambda: (fired.append(1), os.killpg(child.pid, signal.SIGKILL)))
    timer.start()
    _, status, ru = os.wait4(child.pid, 0)
    timer.cancel()
    wall = time.perf_counter() - t0
    rc = 124 if fired else os.waitstatus_to_exitcode(status)
    child.returncode = rc
    child = None
    st = {}
    try:
        st = json.load(open(js))["statistics"]
    except (OSError, ValueError, KeyError):
        pass
    rss = ru.ru_maxrss / (1 << 20 if sys.platform == "darwin" else 1 << 10)
    row = dict(run=name, arm=arm, rep=rep, side=side, rc=rc, sim_s=st.get("simulation_time", ""),
               wall_s=f"{wall:.4f}", user_s=f"{ru.ru_utime:.4f}", sys_s=f"{ru.ru_stime:.4f}",
               maxrss_mb=f"{rss:.1f}", final_nodes=st.get("final_nodes", ""), max_nodes=st.get("max_nodes", ""),
               load1=f"{load1:.2f}", started=started)
    new = not os.path.exists(CSV)
    with open(CSV, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        if new:
            w.writeheader()
        w.writerow(row)
    print(f"{side} rep{rep} {name:55s} rc={rc} sim={row['sim_s']} wall={wall:.2f} user={ru.ru_utime:.2f}", flush=True)


t_start, pairs = time.time(), 0
for name, arm, t, role, cmd in RUNS:
    for rep in range(1, REPS + 1):
        order = ("A", "B") if rep % 2 else ("B", "A")
        todo = [s for s in order if (name, str(rep), s) not in done]
        if not todo:
            continue
        est = len(todo) * (1.5 * t + 1.0)
        if pairs and time.time() - t_start + est > BUDGET:
            break
        for side in todo:
            measure(name, arm, rep, side, role, cmd)
        pairs += 1
    else:
        continue
    break


def median(v):
    v = sorted(v)
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def pct(v, q):
    v = sorted(v)
    return v[min(len(v) - 1, int(math.ceil(q * len(v))) - 1)]


rows = done_rows()
by = {}
for r in rows:
    by.setdefault(r["run"], []).append(r)
left = sum(1 for name, *_ in RUNS for rep in range(1, REPS + 1) for s in "AB"
           if not any(x["rep"] == str(rep) and x["side"] == s for x in by.get(name, [])))
out = [f"m1_timing: A {DA}", f"           B {DB}", f"           reference pass {REF}",
       f"{len(RUNS)} runs selected (reference time >= {MIN} s), {REPS} repetitions per side; {left} runs left"]
ratios, cpu_ratios, wrong, failed = {}, {}, [], []
table = []
for name, arm, t, role, _ in RUNS:
    rs = by.get(name, [])
    if len(rs) < 2 * REPS:
        continue
    if any(r["rc"] != "0" or r["sim_s"] == "" for r in rs):
        failed.append(f"{name}: " + ", ".join(f"{r['side']}{r['rep']} rc={r['rc']}" for r in rs if r["rc"] != "0"))
        continue
    if len({(r["final_nodes"], r["max_nodes"]) for r in rs}) > 1:
        wrong.append(f"{name}: " + ", ".join(f"{r['side']}{r['rep']} {r['final_nodes']}/{r['max_nodes']}" for r in rs))
    ma = median([float(r["sim_s"]) for r in rs if r["side"] == "A"])
    mb = median([float(r["sim_s"]) for r in rs if r["side"] == "B"])
    ua = median([float(r["user_s"]) for r in rs if r["side"] == "A"])
    ub = median([float(r["user_s"]) for r in rs if r["side"] == "B"])
    table.append((mb / ma if ma > 0 else float("nan"), name, arm, ma, mb, ub / ua if ua > 0 else float("nan")))
    if ma >= MIN:
        ratios.setdefault(arm, []).append(mb / ma)
        cpu_ratios.setdefault(arm, []).append(ub / ua)


def stats(v):
    g = math.exp(sum(math.log(x) for x in v) / len(v))
    return f"n {len(v):4d}  geomean {g:6.3f}  p90 {pct(v, 0.9):6.3f}  max {max(v):6.3f}  min {min(v):6.3f}"


out.append("\nratio B/A of the median simulation_time (user CPU in brackets), runs with A >= %g s:" % MIN)
allr, allc = [], []
for arm in sorted(ratios):
    out.append(f"  {arm:18s} {stats(ratios[arm])}   [cpu geomean "
               f"{math.exp(sum(math.log(x) for x in cpu_ratios[arm]) / len(cpu_ratios[arm])):6.3f}]")
    allr += ratios[arm]
    allc += cpu_ratios[arm]
if allr:
    out.append(f"  {'all':18s} {stats(allr)}   [cpu geomean {math.exp(sum(math.log(x) for x in allc) / len(allc)):6.3f}]")
table.sort(reverse=True)
out.append("\nthe largest ratios (ratio, run, median A s, median B s, cpu ratio):")
for q, name, arm, ma, mb, c in table[:15]:
    out.append(f"  {q:6.3f}  {name:55s} {ma:9.3f} {mb:9.3f}  {c:6.3f}")
if wrong:
    out.append("\nNODE COUNTS DIFFER (a correctness failure):")
    out += ["  " + w for w in wrong]
if failed:
    out.append("\nruns that failed or timed out:")
    out += ["  " + w for w in failed]
loads = [float(r["load1"]) for r in rows if r["load1"]]
if loads:
    out.append(f"\nload average at the start of the runs: median {median(loads):.2f}, max {max(loads):.2f}")
text = "\n".join(out)
print(text)
open(os.path.join(OUT, "timing_summary.txt"), "w").write(text + "\n")
print("m1_timing: complete" if not left else f"m1_timing: {left} runs left; call again")
sys.exit(3 if left else 0)
PY
