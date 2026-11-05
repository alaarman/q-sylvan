#!/bin/bash
# Node counts of the exact-DD circuits, for the no-regression gate of the
# glimdd milestones (plan M1: "the exact-DD JSON node fields are
# byte-identical to the baseline"). m1_compare.py compares two passes.
#
#   m1_nodes.sh <binary-dir> <out-dir> [circuit-list] [budget-seconds]
#
# Runs run_qasm_on_qmdd on the circuits of the exact-DD figures, one JSON per
# run, in the configurations of the paper's LIMDD figures and of the BQD,
# which runs on the same binary and shares the LIMDD's tables:
#   limdd_qisq2, limdd_float, limdd_float_l2
#              Figures 6 and 7 (exact; float with low and with L2
#              normalisation, absolute tolerance), by
#              ../exactdd/amendment/run_arm.sh, unchanged
#   trace      the T-count figure: the per-gate trace of run_trace.sh (its
#              flags, with this script's timeout), on its ten circuits
#              clifford_T_circuit_{20_700,...,80_700}; the CSV is written gate
#              by gate, so even a run that times out leaves a prefix to compare
#   bqd_pauli, bqd_x, bqd_scalar
#              run_arm.sh's BQD arms (exact; run_arm.sh records SKIP above 63
#              qubits)
# Every run has one Lace worker (-w 1) and a timeout of 60 s; at most two run
# at once. Any other arm of run_arm.sh can be given in M1_ARMS.
#
# <binary-dir>      the runner: <dir>/run_qasm_on_qmdd, or a build tree with
#                   <dir>/qasm/run_qasm_on_qmdd, serves every run, and a LIMDD
#                   run on more qubits than its LIMDD_PAULI_WORDS allows is
#                   recorded as SKIP. With <dir>/bin-w1/ and <dir>/bin-w2/ the
#                   pass is the paper's: the LIMDD arms take bin-w2 above 64
#                   qubits.
# <out-dir>         one per binary-dir: <circ>_<arm>.{json,status,out} as
#                   run_arm.sh writes them, trace/<c>.{csv,json,out,status},
#                   m1_nodes.log, and m1_nodes.lock.json with the binaries'
#                   SHA-256 and the timeout; a call with other binaries or
#                   another timeout is refused (M1_FORCE=1 overrides).
# [circuit-list]    one QASM file per line, optionally followed by
#                   arm=STATUS/seconds, what an earlier run recorded; '#'
#                   starts a comment; a relative path is under $M1_ROOT.
#                   Default: m1_circuits.txt beside this script, the 182
#                   circuits with the paper's runs of 19 Oct 2026.
# [budget-seconds]  no run starts after this many seconds (default 480); the
#                   runs in flight end within the timeout, so a call takes at
#                   most about 9 minutes.
#
# Resumable: a run whose .status exists is done, whatever the status, and is
# not run again. run_arm.sh writes the .status after the JSON, so this covers
# "the JSON exists", and a run that timed out is not retried on every call.
# Delete a .status to repeat its run. Exit 0 when every planned run is done,
# 3 when runs are left (call again), 2 on a usage error.
#
# Order: first the runs expected to finish (by M1_REF, else by the list's
# annotations; within half the timeout, then within it), then those with no
# record (the BQD arms), then those expected to time out or to fill a table.
# Within each group by arm, in the order of M1_ARMS, and the fastest first.
#
# Environment:
#   M1_ROOT     data root of relative circuit paths (default:
#               ~/Documents/wip/q-sylvan-session-archive/2026-10-28/evdd_eq/combined/root,
#               the layout of benchmark/exactdd/amendment/README.md)
#   M1_ARMS     comma-separated (default limdd_qisq2,trace,limdd_float,
#               limdd_float_l2,bqd_pauli,bqd_x,bqd_scalar)
#   M1_REF      the out-dir of an earlier pass, the baseline's: a run that did
#               not finish there is not started (it cannot be compared), and
#               the others are ordered by its times
#   M1_SKIP_PREDICTED=1  leave out the runs the annotations expect not to
#               finish within the timeout
#   M1_TIMEOUT  per run, in seconds (default 60)
#   M1_JOBS     runs at once (default 2)
#   M1_DRY=1    print the plan and stop
# Needs python3 (standard library only), and GNU timeout and bc for run_arm.sh.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
exec python3 - "$HERE" "$@" <<'PY'
import hashlib, json, os, re, signal, subprocess, sys, tempfile, time

HERE, argv = sys.argv[1], sys.argv[2:]
USAGE = "usage: m1_nodes.sh <binary-dir> <out-dir> [circuit-list] [budget-seconds]"


def die(msg, code=2):
    print("m1_nodes: " + msg, file=sys.stderr)
    sys.exit(code)


if len(argv) < 2 or len(argv) > 4 or argv[0] in ("-h", "--help"):
    die(USAGE)
BINDIR, OUT = os.path.abspath(argv[0]), os.path.abspath(argv[1])
LIST = argv[2] if len(argv) > 2 and argv[2] else os.path.join(HERE, "m1_circuits.txt")
try:
    BUDGET = float(argv[3]) if len(argv) > 3 else 480.0
    TIMEOUT = int(os.environ.get("M1_TIMEOUT", "60"))
    JOBS = int(os.environ.get("M1_JOBS", "2"))
except ValueError:
    die(USAGE)
ROOT = os.environ.get("M1_ROOT") or os.path.expanduser(
    "~/Documents/wip/q-sylvan-session-archive/2026-10-28/evdd_eq/combined/root")
ARMS = [a for a in re.split(r"[\s,]+", os.environ.get(
    "M1_ARMS", "limdd_qisq2,trace,limdd_float,limdd_float_l2,bqd_pauli,bqd_x,bqd_scalar")) if a]
REF = os.path.abspath(os.environ["M1_REF"]) if os.environ.get("M1_REF") else None
SKIP_PREDICTED = os.environ.get("M1_SKIP_PREDICTED") == "1"
DRY = os.environ.get("M1_DRY") == "1"
RUN_ARM = os.path.normpath(os.path.join(HERE, "..", "exactdd", "amendment", "run_arm.sh"))
# the arms of run_arm.sh, and this script's trace
KNOWN = ("qisq2_low float_low float_l2 limdd_qisq2 limdd_float limdd_float_l2 limdd_float_rel "
         "limdd_float_l2_rel limdd_heur limdd_lazy limdd_qisq2_lazy bqd_scalar bqd_x bqd_pauli trace").split()
TRACES = ["20_700", "20_750", "30_700", "30_750", "40_700", "40_800", "50_700", "60_700", "70_700", "80_700"]
for a in ARMS:
    if a not in KNOWN:
        die(f"unknown arm {a} in M1_ARMS (known: {' '.join(KNOWN)})")
if not os.access(RUN_ARM, os.X_OK):
    die("no " + RUN_ARM)


def runner(d):
    for c in (d, os.path.join(d, "qasm")):
        b = os.path.join(c, "run_qasm_on_qmdd")
        if os.path.isfile(b) and os.access(b, os.X_OK):
            return b
    return None


if os.path.isfile(BINDIR) and os.access(BINDIR, os.X_OK):
    W1 = W2 = BINDIR
elif runner(BINDIR):
    W1 = W2 = runner(BINDIR)
elif runner(os.path.join(BINDIR, "bin-w1")) and runner(os.path.join(BINDIR, "bin-w2")):
    W1, W2 = runner(os.path.join(BINDIR, "bin-w1")), runner(os.path.join(BINDIR, "bin-w2"))
else:
    die(f"no run_qasm_on_qmdd in {BINDIR}, {BINDIR}/qasm or {BINDIR}/bin-w1 and bin-w2")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def qubit_limit(b):
    """The most qubits the LIMDD of runner b takes, 64 per Pauli word: it
    refuses an empty circuit on 1000 qubits and says so."""
    fd, q = tempfile.mkstemp(suffix=".qasm")
    with os.fdopen(fd, "w") as f:
        f.write('OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[1000];\n')
    try:
        r = subprocess.run([b, "--dd=limdd", "-w", "1", q], capture_output=True, text=True, timeout=120)
        m = re.search(r"at most (\d+) qubits|the limit is (\d+)", r.stdout + r.stderr)
    finally:
        os.unlink(q)
    return int(m.group(1) or m.group(2)) if m else 1000


def nqubits(path):
    return sum(int(n) for n in re.findall(r"qreg\s+[A-Za-z_0-9]+\s*\[\s*(\d+)\s*\]", open(path).read()))


class Circ:
    def __init__(self, path, ann, index):
        self.path, self.ann, self.index = path, ann, index
        self.base = os.path.basename(path)[:-len(".qasm")]
        self.nq = nqubits(path)
        m = re.fullmatch(r"clifford_T_circuit_(\d+_\d+)", self.base)
        self.trace = m.group(1) if m and m.group(1) in TRACES else None


circs = []
try:
    lines = open(LIST).read().splitlines()
except OSError as e:
    die(f"cannot read the circuit list {LIST}: {e}")
for line in lines:
    tok = line.split("#", 1)[0].split()
    if not tok:
        continue
    path = tok[0] if os.path.isabs(tok[0]) else os.path.join(ROOT, tok[0])
    if not path.endswith(".qasm") or not os.path.isfile(path):
        die(f"no circuit {path} (list {LIST}, M1_ROOT {ROOT})")
    ann = {}
    for t in tok[1:]:
        arm, _, v = t.partition("=")
        st, _, sec = v.partition("/")
        try:
            ann[arm] = (st, float(sec) if sec else None)
        except ValueError:
            die(f"bad annotation {t} in {LIST}")
    circs.append(Circ(path, ann, len(circs)))
seen = {}
for c in circs:
    if c.base in seen:
        die(f"two circuits named {c.base} ({seen[c.base]}, {c.path}); the files of a run are keyed by the name")
    seen[c.base] = c.path


def files(d, arm, c):
    """The .status of a run in out-dir d, and its JSON."""
    if arm == "trace":
        return os.path.join(d, "trace", c.trace + ".status"), os.path.join(d, "trace", c.trace + ".json")
    return os.path.join(d, f"{c.base}_{arm}.status"), os.path.join(d, f"{c.base}_{arm}.json")


def read_status(d, arm, c):
    """(status, seconds) of a run in out-dir d, or None while it has no
    .status. A trace's line is 'trace <c> rc=<rc> wall=...', the others are
    run_arm.sh's 'arm circuit status time final peak ...'."""
    st, js = files(d, arm, c)
    try:
        f = open(st).read().split()
    except OSError:
        return None
    if arm == "trace":
        rc = next((t[3:] for t in f if t.startswith("rc=")), "?")
        if rc == "124":
            return ("TIMEOUT", None)
        if rc != "0":
            return ("SKIP" if "SKIP" in f else f"ERR({rc})", None)
        try:
            return ("OK", float(json.load(open(js))["statistics"]["simulation_time"]))
        except (OSError, ValueError, KeyError):
            return ("NOJSON", None)
    s = f[2] if len(f) > 2 else "?"
    try:
        return (s, float(f[3]) if s == "OK" else None)
    except (IndexError, ValueError):
        return (s, None)


def limdd_arm(arm):
    return arm == "trace" or arm.startswith("limdd")


def expectation(arm, c):
    """(group, seconds) for the order, or None when M1_REF says the run did
    not finish there. Group 0: finished within half the timeout, 1: within
    it, 2: no record, 3: expected to time out or to fill a table."""
    if REF:
        r = read_status(REF, arm, c)
        if r is None:
            return (2, float(TIMEOUT))
        if r[0] != "OK":
            return None
        t = r[1] if r[1] is not None else float(TIMEOUT)
    else:
        a = c.ann.get(arm)
        if a is None:
            return (2, float(TIMEOUT))
        if a[0] != "OK" or a[1] is None:
            return (3, float(TIMEOUT))
        t = a[1]
    return (0 if t <= TIMEOUT / 2 else 1 if t <= TIMEOUT else 3, t)


plan, ref_skipped, pred_skipped = [], 0, 0
for ai, arm in enumerate(ARMS):
    for c in circs:
        if arm == "trace" and c.trace is None:
            continue
        e = expectation(arm, c)
        if e is None:
            ref_skipped += 1
            continue
        if SKIP_PREDICTED and e[0] == 3:
            pred_skipped += 1
            continue
        plan.append((e[0], ai, e[1], c.index, arm, c))
plan.sort(key=lambda j: j[:4])

if DRY:
    for g, _, t, _, arm, c in plan:
        print(f"{g} {arm:16s} {c.base:40s} {c.nq:4d} qubits  expect {t:7.2f} s")
    print(f"m1_nodes: {len(plan)} runs planned; {ref_skipped} not finished in M1_REF, "
          f"{pred_skipped} expected not to finish, left out; runners {W1} {W2}")
    sys.exit(0)

os.makedirs(OUT, exist_ok=True)
LOG = open(os.path.join(OUT, "m1_nodes.log"), "a")


def log(msg):
    LOG.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")
    LOG.flush()


# One call at a time per out-dir: the pid file names a live python3 that
# was given this out-dir, or it is stale.
PIDF = os.path.join(OUT, "m1_nodes.pid")
try:
    other = int(open(PIDF).read().split()[0])
    cmd = subprocess.run(["ps", "-p", str(other), "-o", "command="], capture_output=True, text=True).stdout
    if other != os.getpid() and "python" in cmd and os.path.basename(OUT) in cmd:
        die(f"another m1_nodes.sh (pid {other}) works on {OUT}; if it is gone, delete {PIDF}")
except (OSError, ValueError, IndexError):
    pass
open(PIDF, "w").write(f"{os.getpid()}\n")


def strays():
    """Runners still writing into OUT, left by a call that was killed."""
    r = subprocess.run(["ps", "-axo", "pid=,command="], capture_output=True, text=True)
    pids = []
    for line in r.stdout.splitlines():
        pid, _, cmd = line.strip().partition(" ")
        if "run_qasm_on_qmdd" in cmd and OUT + "/" in cmd and pid.isdigit() and int(pid) != os.getpid():
            pids.append(int(pid))
    return pids


running = {}


def stop(signum, frame):
    for p in running:
        try:
            os.killpg(p.pid, signal.SIGTERM)
        except OSError:
            pass
    for pid in strays():
        try:
            os.kill(pid, signal.SIGTERM)
        except OSError:
            pass
    log(f"stopped by signal {signum}; {len(running)} runs in flight killed, to be rerun")
    try:
        os.unlink(PIDF)
    except OSError:
        pass
    sys.exit(130)


signal.signal(signal.SIGINT, stop)
signal.signal(signal.SIGTERM, stop)

t0 = time.time()
while strays():
    if time.time() - t0 > TIMEOUT + 30:
        die(f"runners of an earlier call still write into {OUT}: pids {strays()}")
    time.sleep(1)

# The binaries and the timeout of the pass, fixed by its first call.
lock = {"w1": {"path": W1, "sha256": sha256(W1)}, "w2": {"path": W2, "sha256": sha256(W2)}, "timeout": TIMEOUT}
LOCKF = os.path.join(OUT, "m1_nodes.lock.json")
if os.path.exists(LOCKF):
    old = json.load(open(LOCKF))
    same = (old["w1"]["sha256"], old["w2"]["sha256"], old["timeout"]) == \
           (lock["w1"]["sha256"], lock["w2"]["sha256"], lock["timeout"])
    if not same and os.environ.get("M1_FORCE") != "1":
        os.unlink(PIDF)
        die(f"{OUT} holds a pass of other binaries or another timeout ({LOCKF}); "
            "use a new out-dir, or M1_FORCE=1 to mix them")
    lock = old
else:
    lock["w1"]["limit"] = qubit_limit(W1)
    lock["w2"]["limit"] = lock["w1"]["limit"] if W2 == W1 else qubit_limit(W2)
    lock["created"] = time.strftime("%Y-%m-%d %H:%M:%S")
    json.dump(lock, open(LOCKF, "w"), indent=1)
    log(f"new pass: runners {W1} {W2}, LIMDD qubit limits {lock['w1']['limit']} {lock['w2']['limit']}, timeout {TIMEOUT} s")

ENV = dict(os.environ, QSY_W1=W1, QSY_W2=W2)
for v in ("QSY_AMP_SAMPLE", "QSY_AMP_AT", "QSYLVAN_REL_TOL", "QSYLVAN_ZERO_TOL"):
    ENV.pop(v, None)

# run_trace.sh's command, with this script's timeout in place of its 1200 s
TRACE_SH = r'''
c=$1; f=$2; T=$3; B=$4; TO=$5
mkdir -p "$T"
s=$(date +%s)
timeout "$TO" "$B" -c -m --dd=limdd -e qisq2 -s low -w 1 --trace="$T/$c.csv" \
   --node-tab-size=25 --wgt-tab-size=24 -j "$T/$c.json" "$f" > "$T/$c.out" 2>&1; rc=$?
e=$(date +%s)
echo "cmd: $B -c -m --dd=limdd -e qisq2 -s low -w 1 --trace=$T/$c.csv --node-tab-size=25 --wgt-tab-size=24 -j $T/$c.json $f" >> "$T/$c.out"
echo "trace $c rc=$rc wall=$((e-s))s rows=$(wc -l < "$T/$c.csv" | tr -d ' ') build=$(basename "$(dirname "$(dirname "$B")")")" > "$T/$c.status"
'''


def start(arm, c):
    if arm == "trace":
        b = W2 if c.nq > 64 else W1
        cmd = ["bash", "-c", TRACE_SH, "trace", c.trace, c.path, os.path.join(OUT, "trace"), b, str(TIMEOUT)]
    else:
        cmd = [RUN_ARM, arm, c.path, OUT, str(TIMEOUT)]
    return subprocess.Popen(cmd, env=ENV, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                            stderr=subprocess.DEVNULL, start_new_session=True)


def too_wide(arm, c):
    if not limdd_arm(arm):
        return False
    return c.nq > lock["w2" if c.nq > 64 else "w1"]["limit"]


def skip_line(arm, c):
    st, _ = files(OUT, arm, c)
    os.makedirs(os.path.dirname(st), exist_ok=True)
    if arm == "trace":
        line = f"trace {c.trace} rc=1 SKIP {c.nq} qubits, more than this runner's LIMDD takes"
    else:
        line = "%-12s %-26s %-9s" % (arm, c.base, "SKIP")
    open(st, "w").write(line + "\n")
    log(line + f" ({c.nq} qubits, not run)")


queue = [(arm, c) for (_, _, _, _, arm, c) in plan if read_status(OUT, arm, c) is None]
started, t_start = 0, time.time()
deadline = t_start + BUDGET
log(f"call: {len(queue)} of {len(plan)} planned runs left, budget {BUDGET:.0f} s")
while queue or running:
    for p in [p for p in running if p.poll() is not None]:
        arm, c, ts = running.pop(p)
        r = read_status(OUT, arm, c)
        st, _ = files(OUT, arm, c)
        line = open(st).read().strip() if r else f"{arm} {c.base} no .status (rc {p.returncode})"
        print(line, flush=True)
        log(f"{line}  [wall {time.time() - ts:.1f} s]")
    while queue and len(running) < JOBS and time.time() < deadline:
        arm, c = queue.pop(0)
        if read_status(OUT, arm, c) is not None:
            continue
        if too_wide(arm, c):
            skip_line(arm, c)
            continue
        running[start(arm, c)] = (arm, c, time.time())
        started += 1
    if not running and (not queue or time.time() >= deadline):
        break
    time.sleep(0.2)

counts, left, left_s = {}, 0, 0.0
for g, _, t, _, arm, c in plan:
    r = read_status(OUT, arm, c)
    if r is None:
        left += 1
        left_s += min(t, TIMEOUT) + 1
    else:
        counts[r[0]] = counts.get(r[0], 0) + 1
done = ", ".join(f"{k} {v}" for k, v in sorted(counts.items()))
msg = (f"m1_nodes: {OUT}: {len(plan)} runs planned ({','.join(ARMS)}); done {sum(counts.values())} "
       f"({done or 'none'}); left {left}; this call started {started} in {time.time() - t_start:.0f} s")
if ref_skipped:
    msg += f"; {ref_skipped} left out, not finished in M1_REF"
if pred_skipped:
    msg += f"; {pred_skipped} left out, expected not to finish"
print(msg)
log(msg)
if left:
    print(f"m1_nodes: {left} runs left, at most about {left_s / JOBS / 60:.0f} min; call again")
else:
    print("m1_nodes: complete")
os.unlink(PIDF)
sys.exit(3 if left else 0)
PY
