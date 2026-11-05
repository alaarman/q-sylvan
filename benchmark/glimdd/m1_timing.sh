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
#                   the bin-w2 runner of A and B here. The reference pass must
#                   have run A's runners (checked by SHA-256): a pass made with
#                   one runner for both widths gives every run the role w1.
# <out-dir>         A/rep<k>/ and B/rep<k>/ hold the JSONs and the runners'
#                   output (.log), timing.csv one row per measurement,
#                   timing_summary.txt the summary, m1_timing.log one line per
#                   call, m1_timing.setup.json the runners' SHA-256 (a call
#                   with other runners is refused; M1_FORCE=1 overrides).
# [budget-seconds]  no pair of runs starts after this many seconds, or when
#                   its estimate would end beyond them (default 450); so a
#                   call takes at most about 9 minutes, and can be repeated.
#
# Each run is timed M1_REPS times on both sides, one process at a time, A and
# B alternating with the order reversed each repetition (AB, BA, AB), so a
# drift of the machine hits both alike. Measured: simulation_time from the
# JSON (the runner's own clock around the circuit, what the paper reports),
# the process's wall time, and its user and system CPU time and maximum RSS
# from wait4. Recorded around each measurement: the load average at its start
# and end, the other simulators running (run_qasm_on_*), the memory pressure
# level and the swap-outs and swap-ins during it (macOS sysctl, vm_stat), and
# whether every node and config field of its JSON equals the reference
# pass's. Resumable: a measurement with a row of rc 0 in timing.csv, or with
# M1_TRIES rows, is not repeated.
#
# The summary, over the runs with every repetition done on both sides: the
# medians per side, the ratio B/A of the medians per run, and per arm and
# overall the geometric mean, the 90th percentile and the maximum of that
# ratio, for runs whose median on A is at least M1_MIN. Left out of the
# ratios, and listed: a run whose node or config fields differ from the
# reference pass, or between the sides or the repetitions (a correctness
# failure, not a timing one), and a run measured while the machine was not
# quiet (another simulator, load above M1_LOAD, memory pressure, swap-outs).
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
#               not quiet (default 2.0; one simulator gives about 1)
#   M1_TRIES    attempts of a measurement that fails or times out (default 2)
#   M1_FORCE=1  accept other runners than the out-dir's first call, or a
#               reference pass not made with A's runners
#   M1_DRY=1    print the plan and stop
# Exit 0 when every measurement is done and no run failed or differs in its
# node fields; 3 when measurements are left (call again); 4 when done but
# some run failed or differs (see the summary; calling again does not help);
# 2 on a usage error, also when no run, or no run of an arm of M1_ARMS, is
# selected, or when another call works on the out-dir. So repeat while the
# exit is 3, not until it is 0. A call first waits for runners of a killed
# call that still write into the out-dir.
# Needs python3 (standard library only).
#
# Running the gate: on a quiet machine, into a new out-dir (one per pass; a
# call refuses an out-dir that holds other runners, repetitions or timeout,
# or an older script's timing.csv), calling again while the exit is 3:
#
#   while :; do
#     benchmark/glimdd/m1_timing.sh <a> <b> <ref-pass> <new-out-dir>
#     rc=$?; [ $rc -eq 3 ] || break
#   done; echo "m1_timing: exit $rc"
#
# Then read <new-out-dir>/timing_summary.txt: exit 0 is a complete pass, 4 a
# complete one with a failed run or a field difference, 2 a refused call. The
# ratios count only the runs measured while the machine was quiet; MACHINE
# NOT QUIET lists the others. For M1, A is m1/baseline, B the frozen runners
# under test and the reference pass m1/baseline/json-w1 (M1_REPORT.md, open
# items, has the exact command).
#
# Written on 4 Nov 2026 and tested with stub runners; on 5 Nov smoke-tested
# with the real runners on a shared machine (its times discarded), which led
# to the machine record, the node and config check against the reference
# pass, the environment filter, the lock, the setup check and the retries
# above. It has not yet timed the gate.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
exec python3 - "$HERE" "$@" <<'PY'
import csv, fcntl, hashlib, json, math, os, re, shlex, signal, subprocess, sys, threading, time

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
    TRIES = int(os.environ.get("M1_TRIES", "2"))
except ValueError:
    die(USAGE)
ARMS = [a for a in re.split(r"[\s,]+", os.environ.get("M1_ARMS", "")) if a] or None
ONLY = re.compile(os.environ["M1_ONLY"]) if os.environ.get("M1_ONLY") else None
DRY = os.environ.get("M1_DRY") == "1"
FORCE = os.environ.get("M1_FORCE") == "1"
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
COLS = ["run", "arm", "rep", "side", "rc", "sim_s", "wall_s", "user_s", "sys_s", "maxrss_mb",
        "final_nodes", "max_nodes", "load1", "started", "load1_end", "others", "pressure",
        "swapins_d", "swapouts_d", "swap_used_mb", "node_diff"]


def done_rows():
    rows = []
    if os.path.exists(CSV):
        with open(CSV, newline="") as f:
            rows = list(csv.DictReader(f))
    return rows


def ok(r):
    return r["rc"] == "0" and r["sim_s"] != ""


def finished(rows):
    """The (run, rep, side) measured with rc 0, or tried M1_TRIES times."""
    n = {}
    for r in rows:
        k = (r["run"], r["rep"], r["side"])
        n[k] = n.get(k, 0) + 1
    return {(r["run"], r["rep"], r["side"]) for r in rows if ok(r)} | {k for k, c in n.items() if c >= TRIES}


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
# one call at a time per out-dir; the lock goes with the process
LOCKFD = open(os.path.join(OUT, "m1_timing.lock"), "w")
try:
    fcntl.flock(LOCKFD, fcntl.LOCK_EX | fcntl.LOCK_NB)
except OSError:
    die(f"another m1_timing.sh works on {OUT}")
setup = {s: {r: {"path": BIN[s][r], "sha256": SHA[s][r]} for r in ("w1", "w2")} for s in "AB"}
setup.update(ref=REF, reps=REPS, timeout=TIMEOUT)
SETF = os.path.join(OUT, "m1_timing.setup.json")
if os.path.exists(SETF):
    old = json.load(open(SETF))
    key = lambda u: ([u[s][r]["sha256"] for s in "AB" for r in ("w1", "w2")], u["reps"], u["timeout"])
    if key(old) != key(setup) and not FORCE:
        die(f"{OUT} holds timings of other runners, repetitions or timeout ({SETF}); "
            "use a new out-dir, or M1_FORCE=1 to mix them")
else:
    json.dump(setup, open(SETF, "w"), indent=1)
if os.path.exists(CSV) and open(CSV).readline().strip() != ",".join(COLS):
    die(f"{CSV} has other columns (an older m1_timing.sh); use a new out-dir")
LOG = open(os.path.join(OUT, "m1_timing.log"), "a")


def log(msg):
    LOG.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")
    LOG.flush()


# the runner reads these; the first two silently defeat --merging=abs, and
# run_arm.sh and m1_nodes.sh drop them too
ENV = {k: v for k, v in os.environ.items()
       if k not in ("QSYLVAN_REL_TOL", "QSYLVAN_ZERO_TOL", "LIMDD_NO_WGT_GC", "LIMDD_GC_VERBOSE")}


def run_out(argv):
    try:
        return subprocess.run(argv, capture_output=True, text=True, timeout=10).stdout
    except (OSError, subprocess.SubprocessError):
        return ""


def machine():
    """The 1-minute load, the other simulators, the memory pressure level
    (1 normal, 2 warn, 4 critical), the swap counters and the swap in use."""
    vm = dict(re.findall(r'^"?([A-Za-z ]+)"?:\s+(\d+)\.', run_out(["vm_stat"]), re.M))
    sw = re.search(r"used = ([\d.]+)M", run_out(["sysctl", "-n", "vm.swapusage"]))
    return dict(load1=os.getloadavg()[0],
                others=sum(1 for l in run_out(["ps", "-axo", "command="]).splitlines()
                           if os.path.basename((l.split() or [""])[0]).startswith("run_qasm_on_")),
                pressure=run_out(["sysctl", "-n", "kern.memorystatus_vm_pressure_level"]).strip(),
                swapins=int(vm.get("Swapins", 0)), swapouts=int(vm.get("Swapouts", 0)),
                swap_mb=sw.group(1) if sw else "")


def strays():
    """Runners still writing into OUT, left by a call that was killed (they
    run in a session of their own, so killing the driver leaves them)."""
    return [l.split()[0] for l in run_out(["ps", "-axo", "pid=,command="]).splitlines()
            if "run_qasm_on_" in l and OUT + "/" in l]


t0 = time.time()
while strays():
    if time.time() - t0 > TIMEOUT + 30:
        die(f"runners of an earlier call still write into {OUT}: pids {' '.join(strays())}")
    time.sleep(1)
done = finished(done_rows())
m = machine()
log(f"call: A {DA}, B {DB}, reference {REF}, {len(RUNS)} runs selected (M1_MIN {MIN}, M1_MAX {MAX}, "
    f"M1_ARMS {os.environ.get('M1_ARMS', '')}, M1_ONLY {os.environ.get('M1_ONLY', '')}), budget {BUDGET:.0f} s; "
    f"load {m['load1']:.2f}, {m['others']} other simulators, memory pressure {m['pressure']}, swap {m['swap_mb']} MB")
if m["others"] or m["load1"] > 1.5 or m["pressure"] not in ("", "1"):
    msg = (f"WARNING: the machine is not quiet (load {m['load1']:.1f}, {m['others']} other simulators, "
           f"memory pressure {m['pressure']}); these times are not usable for the gate")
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
    m0 = machine()
    started = time.strftime("%Y-%m-%d %H:%M:%S")
    t0 = time.perf_counter()
    with open(os.path.join(d, name + ".log"), "w") as out:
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
    row = dict(run=name, arm=arm, rep=rep, side=side, rc=rc, sim_s=st.get("simulation_time", ""),
               wall_s=f"{wall:.4f}", user_s=f"{ru.ru_utime:.4f}", sys_s=f"{ru.ru_stime:.4f}",
               maxrss_mb=f"{rss:.1f}", final_nodes=st.get("final_nodes", ""), max_nodes=st.get("max_nodes", ""),
               load1=f"{m0['load1']:.2f}", started=started, load1_end=f"{m1['load1']:.2f}",
               others=max(m0["others"], m1["others"]),
               pressure=max((p for p in (m0["pressure"], m1["pressure"]) if p.isdigit()), key=int, default=""),
               swapins_d=m1["swapins"] - m0["swapins"], swapouts_d=m1["swapouts"] - m0["swapouts"],
               swap_used_mb=m1["swap_mb"], node_diff=" ".join(diff))
    new = not os.path.exists(CSV)
    with open(CSV, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        if new:
            w.writeheader()
        w.writerow(row)
    print(f"{side} rep{rep} {name:55s} rc={rc} sim={row['sim_s']} wall={wall:.2f} user={ru.ru_utime:.2f}"
          + (" NODES DIFFER " + row["node_diff"] if diff else ""), flush=True)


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


def unquiet(r):
    """Why the machine was not quiet while row r was measured, or ''."""
    why = []
    if r["others"] not in ("", "0"):
        why.append(f"{r['others']} other simulators")
    if max(float(r["load1"] or 0), float(r["load1_end"] or 0)) > LOAD:
        why.append(f"load {r['load1']}/{r['load1_end']}")
    if r["pressure"] not in ("", "1"):
        why.append("memory pressure " + r["pressure"])
    if r["swapouts_d"] not in ("", "0"):
        why.append(f"{r['swapouts_d']} swap-outs")
    return ", ".join(why)


rows = done_rows()
fin = finished(rows)
best = {}
for r in rows:
    k = (r["run"], r["rep"], r["side"])
    if k not in best or not ok(best[k]):
        best[k] = r
by = {}
for r in best.values():
    by.setdefault(r["run"], []).append(r)
left = sum(1 for name, *_ in RUNS for rep in range(1, REPS + 1) for s in "AB" if (name, str(rep), s) not in fin)
out = [f"m1_timing: A {DA}", f"           B {DB}", f"           reference pass {REF}",
       "           runners (SHA-256): " + ", ".join(f"{s} {r} {SHA[s][r][:12]}" for s in "AB" for r in ("w1", "w2")),
       f"{len(RUNS)} runs selected (reference time {MIN} to {MAX} s, M1_ARMS {os.environ.get('M1_ARMS') or 'all'}, "
       f"M1_ONLY {os.environ.get('M1_ONLY') or 'none'}), {REPS} repetitions per side; {left} measurements left"]
ratios, cpu_ratios, wrong, failed, noisy, all_r = {}, {}, [], [], [], []
table = []
for name, arm, t, role, _ in RUNS:
    rs = by.get(name, [])
    if len(rs) < 2 * REPS:
        continue
    if any(not ok(r) for r in rs):
        failed.append(f"{name}: " + ", ".join(f"{r['side']}{r['rep']} rc={r['rc']}" for r in rs if not ok(r)))
        continue
    nd = sorted({r["node_diff"] for r in rs if r["node_diff"]})
    if len({(r["final_nodes"], r["max_nodes"]) for r in rs}) > 1 or nd:
        wrong.append(f"{name}: " + ", ".join(f"{r['side']}{r['rep']} {r['final_nodes']}/{r['max_nodes']}" for r in rs)
                     + ("; against the reference " + " | ".join(nd) if nd else ""))
        continue
    ma = median([float(r["sim_s"]) for r in rs if r["side"] == "A"])
    mb = median([float(r["sim_s"]) for r in rs if r["side"] == "B"])
    ua = median([float(r["user_s"]) for r in rs if r["side"] == "A"])
    ub = median([float(r["user_s"]) for r in rs if r["side"] == "B"])
    why = sorted({f"{r['side']}{r['rep']}: {unquiet(r)}" for r in rs if unquiet(r)})
    if ma >= MIN and ma > 0 and mb > 0:
        all_r.append(mb / ma)
    if why:
        noisy.append(f"{name}: " + "; ".join(why))
        continue
    table.append((mb / ma if ma > 0 else float("nan"), name, arm, ma, mb, ub / ua if ua > 0 else float("nan")))
    if ma >= MIN:
        ratios.setdefault(arm, []).append(mb / ma)
        cpu_ratios.setdefault(arm, []).append(ub / ua)


def stats(v):
    g = math.exp(sum(math.log(x) for x in v) / len(v))
    return f"n {len(v):4d}  geomean {g:6.3f}  p90 {pct(v, 0.9):6.3f}  max {max(v):6.3f}  min {min(v):6.3f}"


out.append("\nratio B/A of the median simulation_time (user CPU in brackets), runs with A >= %g s, "
           "measured on a quiet machine:" % MIN)
allr, allc = [], []
for arm in sorted(ratios):
    out.append(f"  {arm:18s} {stats(ratios[arm])}   [cpu geomean "
               f"{math.exp(sum(math.log(x) for x in cpu_ratios[arm]) / len(cpu_ratios[arm])):6.3f}]")
    allr += ratios[arm]
    allc += cpu_ratios[arm]
if allr:
    out.append(f"  {'all':18s} {stats(allr)}   [cpu geomean {math.exp(sum(math.log(x) for x in allc) / len(allc)):6.3f}]")
if noisy and all_r:
    out.append(f"  {'incl. not quiet':18s} {stats(all_r)}")
table.sort(reverse=True)
out.append("\nthe largest ratios (ratio, run, median A s, median B s, cpu ratio):")
for q, name, arm, ma, mb, c in table[:15]:
    out.append(f"  {q:6.3f}  {name:55s} {ma:9.3f} {mb:9.3f}  {c:6.3f}")
if wrong:
    out.append("\nNODE OR CONFIG FIELDS DIFFER (a correctness failure; left out of the ratios):")
    out += ["  " + w for w in wrong]
if failed:
    out.append("\nruns that failed or timed out (left out of the ratios):")
    out += ["  " + w for w in failed]
if noisy:
    out.append(f"\nMACHINE NOT QUIET during {len(noisy)} runs (left out of the ratios; M1_LOAD {LOAD}):")
    out += ["  " + w for w in noisy[:30]] + ([f"  ... {len(noisy) - 30} more in timing.csv"] if len(noisy) > 30 else [])
names = {r[0] for r in RUNS}
cur = [r for r in best.values() if r["run"] in names]
if cur:
    l0, l1 = [float(r["load1"]) for r in cur], [float(r["load1_end"]) for r in cur]
    ks = [float(r["sys_s"]) / max(1e-9, float(r["user_s"]) + float(r["sys_s"])) for r in cur]
    out.append(f"\nmachine over {len(cur)} measurements: load average at the start median {median(l0):.2f}, "
               f"max {max(l0):.2f}, at the end median {median(l1):.2f}, max {max(l1):.2f}; with other simulators "
               f"{sum(r['others'] not in ('', '0') for r in cur)}, memory pressure above normal "
               f"{sum(r['pressure'] not in ('', '1') for r in cur)}, with swap-outs "
               f"{sum(r['swapouts_d'] not in ('', '0') for r in cur)}, with swap-ins "
               f"{sum(r['swapins_d'] not in ('', '0') for r in cur)}; kernel share of the runs' CPU time median "
               f"{median(ks):.3f}, max {max(ks):.3f}")
text = "\n".join(out)
print(text)
open(os.path.join(OUT, "timing_summary.txt"), "w").write(text + "\n")
end = ("complete" if not wrong and not failed else
       f"complete, but {len(wrong)} runs differ in node or config fields and {len(failed)} failed (exit 4)")
if noisy:
    end += f"; {len(noisy)} runs were measured while the machine was not quiet and are left out of the ratios"
print("m1_timing: " + end if not left else f"m1_timing: {left} measurements left; call again")
log(end if not left else f"{left} measurements left")
sys.exit(3 if left else 4 if wrong or failed else 0)
PY
