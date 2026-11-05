#!/bin/bash
# Runs that collect, for the no-regression gate of the glimdd milestones: the
# node table, the label tables and the Pauli words' heap copies are swept and
# rehashed many times in each, under every label family, so that a mark that
# is missing on one path frees something live, and the run's node counts or
# result change (or, under ASan, it reads freed memory).
#
#   m1_collect.sh <binary-dir-a> <binary-dir-b> <out-dir>
#
# m1_nodes.sh runs the paper's configurations, whose tables are 2^25 nodes and
# more, and few of its runs collect: in the M1 verification only float LIMDD
# runs on 8 to 24 qubits did, none of the BQD (whose Pauli and X families make
# a new Pauli word for nearly every label product, so that their words turn
# over fastest) and none above 64 qubits (two Pauli words, where the words are
# copied to the heap and the sweep frees them). This runs those cases with
# tables small enough to collect many times (CONFIGS below: each collected at
# least once with the tag's runners on 5 Nov 2026, most of them many times),
# with the flags of run_arm.sh otherwise.
#
# <binary-dir-a/b>  each with bin-w1/run_qasm_on_qmdd (LIMDD_PAULI_WORDS=1)
#                   and bin-w2/run_qasm_on_qmdd (=2), as in m1_nodes.sh; A is
#                   the reference (the baseline), B the build under test.
# <out-dir>         w1/A, w1/B, w2/A, w2/B, one <circ>_<config>.{json,status,
#                   out} per run, in the layout of m1_nodes.sh, so that
#                   m1_compare.py compares w<k>/A with w<k>/B; this script
#                   runs it (--strict) and writes compare-w<k>.txt.
#
# Every configuration runs with bin-w2 (W=2), and those on at most 64 qubits
# with bin-w1 too (W=1, where no word is on the heap but every table is still
# swept); one run at a time, timeout M1_TIMEOUT seconds (default 120). A run
# that has a .status is not run again: delete it to repeat. Exit 0 when every
# run finished on both sides, collected at least once in A, and m1_compare.py
# found no difference; 1 otherwise; 2 on a usage error.
#
# Environment: M1_ROOT as in m1_nodes.sh; M1_TIMEOUT. Needs python3 (standard
# library only).
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
exec python3 - "$HERE" "$@" <<'PY'
import json, os, re, subprocess, sys, time

HERE, argv = sys.argv[1], sys.argv[2:]
USAGE = "usage: m1_collect.sh <binary-dir-a> <binary-dir-b> <out-dir>"
if len(argv) != 3 or argv[0] in ("-h", "--help"):
    print(USAGE, file=sys.stderr)
    sys.exit(2)
DA, DB, OUT = (os.path.abspath(a) for a in argv)
ROOT = os.environ.get("M1_ROOT") or os.path.expanduser(
    "~/Documents/wip/q-sylvan-session-archive/2026-10-28/evdd_eq/combined/root")
TIMEOUT = int(os.environ.get("M1_TIMEOUT", "120"))

# run_arm.sh's flags per arm, and its common ones less the table sizes
ARMS = {
    "limdd_qisq2":    "--dd=limdd -e qisq2 -s low",
    "limdd_float":    "--dd=limdd -e float -s low --merging=abs -t 1e-14",
    "limdd_float_l2": "--dd=limdd -e float -s l2 --merging=abs -t 1e-14",
    "bqd_pauli":      "--dd=bqd --bqd-family=pauli -e qisq2 -s low",
    "bqd_x":          "--dd=bqd --bqd-family=x -e qisq2 -s low",
}
COMMON = "-c -m -w 1 --wgt-tab-size=24"
LIMDD_ONLY = "--cache-size=20 --wgt-tab-fixed"

# (circuit, arm, log2 node table, log2 LIM table); in brackets the collections
# of the run with the tag's W=2 runner (5 Nov 2026), and the qubits above 64
CONFIGS = [
    ("pilot/qasm/grover_iter/grover_iter_n10_it25.qasm", "bqd_pauli", 12, 12),    # 50
    ("pilot/qasm/grover_iter/grover_iter_n10_it25.qasm", "bqd_x", 12, 12),        # 45
    ("pilot/qasm/qwalk/qwalk_m8_t32.qasm", "bqd_pauli", 12, 12),                  # 20
    ("pilot/qasm/qwalk/qwalk_m8_t32.qasm", "bqd_x", 12, 12),                      # 14
    ("ldd/qasm/clifford_T_circuit_60_700.qasm", "bqd_pauli", 12, 13),             # 2
    ("ldd/qasm/clifford_T_circuit_60_700.qasm", "bqd_x", 12, 12),                 # 4
    ("amend/qasm/hidden-shift_n12.qasm", "bqd_pauli", 12, 13),                    # 1
    ("amend/qasm/grover_n50_it1.qasm", "limdd_qisq2", 13, 14),                    # 28, 98 qubits
    ("amend/qasm/w-state_64_n70.qasm", "limdd_qisq2", 14, 15),                    # 10, 70 qubits
    ("amend/qasm/w-state_64_n70.qasm", "limdd_float", 14, 15),                    # 10
    ("amend/qasm/wclif_128_n128.qasm", "limdd_qisq2", 14, 15),                    # 2, 128 qubits
    ("ldd/qasm/clifford_T_circuit_80_700.qasm", "limdd_qisq2", 13, 14),           # 6, 80 qubits
    ("ldd/qasm/clifford_T_circuit_80_700.qasm", "limdd_float", 13, 15),           # 7
    ("ldd/qasm/clifford_T_circuit_80_700.qasm", "limdd_float_l2", 13, 15),        # 6
    ("ldd/qasm/clifford_T_circuit_70_700.qasm", "limdd_float_l2", 13, 15),        # 4, 70 qubits
]


def runner(d, w):
    for c in (os.path.join(d, f"bin-w{w}"), d):
        b = os.path.join(c, "run_qasm_on_qmdd")
        if os.path.isfile(b) and os.access(b, os.X_OK):
            return b
    print(f"m1_collect: no run_qasm_on_qmdd in {d}/bin-w{w} or {d}", file=sys.stderr)
    sys.exit(2)


def nqubits(path):
    return sum(int(n) for n in re.findall(r"qreg\s+[A-Za-z_0-9]+\s*\[\s*(\d+)\s*\]", open(path).read()))


def stat(js, key):
    try:
        return json.load(open(js))["statistics"].get(key, "")
    except (OSError, ValueError, KeyError):
        return ""


def run(binary, circ, arm, t, l, d, label):
    """One run in out-dir d, written as run_arm.sh writes it; its status."""
    base = os.path.basename(circ)[:-len(".qasm")]
    cfg = f"{arm}_t{t}_l{l}"
    st, js, lo = (os.path.join(d, f"{base}_{cfg}.{x}") for x in ("status", "json", "out"))
    if os.path.exists(st):
        return open(st).read().split()[2]
    os.makedirs(d, exist_ok=True)
    flags = ARMS[arm].split() + COMMON.split() + [f"--node-tab-size={t}", f"--lim-tab-size={l}"]
    if arm.startswith("limdd"):
        flags += LIMDD_ONLY.split()
    cmd = [binary] + flags + ["-j", js, os.path.join(ROOT, circ)]
    s = time.time()
    try:
        r = subprocess.run(cmd, capture_output=True, timeout=TIMEOUT)
        rc, out = r.returncode, (r.stdout + r.stderr).decode(errors="replace")
    except subprocess.TimeoutExpired as e:
        rc, out = 124, ((e.stdout or b"") + (e.stderr or b"")).decode(errors="replace")
    wall = time.time() - s
    with open(lo, "w") as f:
        f.write("\n".join(out.splitlines()[-40:]) + "\n")
        f.write(f"cmd: {' '.join(cmd)}\nrc={rc} wall={wall:.1f}s\n")
    if rc == 124:
        status = "TIMEOUT"
    elif re.search(r"table is full|table full", out, re.I):
        status = "TAB_FULL"
    elif rc != 0:
        status = f"ERR({rc})"
    elif not os.path.exists(js) or os.path.getsize(js) == 0:
        status = "NOJSON"
    else:
        status = "OK"
    line = "%-12s %-26s %-9s %10s %10s %10s %6s" % (cfg, base, status, stat(js, "simulation_time"),
                                                    stat(js, "final_nodes"), stat(js, "max_nodes"),
                                                    stat(js, "limdd_collections"))
    open(st, "w").write(line + "\n")
    print(f"{label}  {line}", flush=True)
    return status


bad = []
for w in (1, 2):
    ba, bb = runner(DA, w), runner(DB, w)
    da, db = os.path.join(OUT, f"w{w}", "A"), os.path.join(OUT, f"w{w}", "B")
    planned = 0
    for circ, arm, t, l in CONFIGS:
        path = os.path.join(ROOT, circ)
        if not os.path.isfile(path):
            print(f"m1_collect: no circuit {path} (M1_ROOT {ROOT})", file=sys.stderr)
            sys.exit(2)
        if w == 1 and nqubits(path) > 64:
            continue
        planned += 1
        base = os.path.basename(circ)[:-len(".qasm")]
        name = f"w{w} {base}_{arm}_t{t}_l{l}"
        sa, sb = run(ba, circ, arm, t, l, da, f"w{w} A"), run(bb, circ, arm, t, l, db, f"w{w} B")
        if sa != "OK" or sb != "OK":
            bad.append(f"{name}: A {sa}, B {sb}")
            continue
        c = stat(os.path.join(da, f"{base}_{arm}_t{t}_l{l}.json"), "limdd_collections")
        if not isinstance(c, int) or c < 1:
            bad.append(f"{name}: did not collect in A ({c}); the tables no longer force collections")
    if planned == 0:
        continue
    rep = os.path.join(OUT, f"compare-w{w}.txt")
    r = subprocess.run([sys.executable, os.path.join(HERE, "m1_compare.py"), da, db, "--strict"],
                       capture_output=True, text=True)
    open(rep, "w").write(r.stdout + r.stderr)
    tail = (r.stdout.strip().splitlines() or ["(no output)"])[-1]
    print(f"m1_collect: W={w}: m1_compare.py --strict exit {r.returncode}: {tail}", flush=True)
    if r.returncode != 0:
        bad.append(f"W={w}: m1_compare.py --strict exit {r.returncode} ({rep})")

for b in bad:
    print("m1_collect: " + b)
print("m1_collect: " + ("PASS" if not bad else f"FAIL ({len(bad)})"))
sys.exit(1 if bad else 0)
PY
