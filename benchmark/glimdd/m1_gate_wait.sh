#!/bin/bash
# Waits for a quiet machine, then runs the timing gate of the glimdd
# milestones (m1_timing.sh, beside this script) to its end. Meant to be
# started in the background and left alone.
#
#   m1_gate_wait.sh <binary-dir-a> <binary-dir-b> <ref-pass> <out-dir> [budget-seconds]
#
# The arguments are m1_timing.sh's, in its order. Everything this script and
# m1_timing.sh print is appended to <out-dir>.gate.log.
#  1. m1_timing.sh's own checks, with M1_DRY=1: the arguments, the reference
#     pass, the out-dir's setup if the out-dir exists (other runners,
#     repetitions, timeout or reference pass), and the machine probes. If it
#     refuses, so does this, at once (exit 2), without waiting.
#  2. Waits until M1_START_SAMPLES consecutive looks, M1_START_EVERY seconds
#     apart, find the machine quiet: the 1-minute load average below
#     M1_START_LOAD; no simulator (run_qasm_on_qmdd, run_qasm_on_mtbdd) and no
#     build or test (cmake, make, gmake, ninja, cc, c++, clang, clang++, gcc,
#     g++, ctest) running that is not this script's own descendant; memory
#     pressure level 1; and since the previous look no swap-outs and at most
#     M1_DECOMP decompressions per second (the memory part follows the rule
#     that scheduling a timing counts compressed memory). Gives up after
#     M1_START_MAXWAIT seconds: exit 6.
#  3. Runs the gate: calls m1_timing.sh with the same arguments again while
#     it exits 3, and exits with its last exit code: 0 complete, 4 complete
#     with a failed or differing run, 5 complete but spoiled by a busy
#     machine, 2 refused (see m1_timing.sh).
# The probes are /bin/ps, /usr/sbin/sysctl and /usr/bin/vm_stat by absolute
# path; one that gives no reading (fails, prints nothing usable) refuses:
# exit 2. A SIGTERM, SIGINT or SIGHUP is passed on to the running
# m1_timing.sh as SIGTERM, which kills its runner; then exit 130.
#
# Environment:
#   M1_START_LOAD     default 1.0. The gate's runner adds about 1 to what is
#                     there, and m1_timing.sh's M1_LOAD (2.0) holds both; VS
#                     Code's renderer alone is about 0.8 on this machine
#   M1_START_SAMPLES  default 6
#   M1_START_EVERY    default 30 (seconds; other values for tests)
#   M1_START_MAXWAIT  default 43200 (12 h)
#   M1_DECOMP         default 2000, m1_timing.sh's default
#   M1_PS, M1_SYSCTL, M1_VMSTAT  for tests only, as in m1_timing.sh
#   every other M1_* reaches m1_timing.sh (M1_DRY is dropped for the gate)
#
# For M1 (M1_REPORT.md, open item 2), from the worktree, in the background:
#   M=/Users/laarman/Documents/wip/q-sylvan-session-archive/2026-11-04/glimdd/m1
#   benchmark/glimdd/m1_gate_wait.sh $M/baseline $M/fix2 $M/baseline/json-w1 $M/fix2/timing-w1
# then read $M/fix2/timing-w1.gate.log and $M/fix2/timing-w1/timing_summary.txt.
#
# Written on 5 Nov 2026 (m1/fix3/) and tested with stub runners and stub
# probes (m1/fix3/timing-tests/).
set -u
unset M1_DRY
USAGE="usage: m1_gate_wait.sh <binary-dir-a> <binary-dir-b> <ref-pass> <out-dir> [budget-seconds]"
if [ $# -lt 4 ] || [ $# -gt 5 ]; then echo "$USAGE" >&2; exit 2; fi
HERE=$(cd "$(dirname "$0")" && pwd)
T=$HERE/m1_timing.sh
OUTDIR=${4%/}
case $OUTDIR in /*) ;; *) OUTDIR=$PWD/$OUTDIR ;; esac
LOG=$OUTDIR.gate.log
PS=${M1_PS:-/bin/ps}
SYSCTL=${M1_SYSCTL:-/usr/sbin/sysctl}
VMSTAT=${M1_VMSTAT:-/usr/bin/vm_stat}
START_LOAD=${M1_START_LOAD:-1.0}
SAMPLES=${M1_START_SAMPLES:-6}
EVERY=${M1_START_EVERY:-30}
MAXWAIT=${M1_START_MAXWAIT:-43200}
DECOMP=${M1_DECOMP:-2000}
for v in "$START_LOAD" "$EVERY" "$MAXWAIT" "$DECOMP"; do
  [[ $v =~ ^[0-9]+([.][0-9]*)?$ ]] || { echo "m1_gate_wait: not a number: $v" >&2; exit 2; }
done
[[ $SAMPLES =~ ^[1-9][0-9]*$ ]] || { echo "m1_gate_wait: M1_START_SAMPLES must be a positive integer" >&2; exit 2; }
touch "$LOG" 2>/dev/null || { echo "m1_gate_wait: cannot write $LOG" >&2; exit 2; }

say() { printf '%s m1_gate_wait: %s\n' "$(date '+%F %T')" "$*" >> "$LOG"; }

say "start (pid $$): $T $*; M1_START_LOAD $START_LOAD, M1_START_SAMPLES $SAMPLES, M1_START_EVERY $EVERY s, M1_START_MAXWAIT $MAXWAIT s, M1_DECOMP $DECOMP"

# 1. m1_timing.sh's own checks
M1_DRY=1 "$T" "$@" >> "$LOG" 2>&1
rc=$?
if [ $rc -ne 0 ]; then
  say "m1_timing.sh refuses this call (its dry run exits $rc, above): not waiting; exit 2"
  echo "m1_gate_wait: refused by m1_timing.sh (exit $rc); see $LOG" >&2
  exit 2
fi

# 2. the wait
# bracket expressions, not backslashes: awk -v would eat those
BUSYRE='^(run_qasm_on_qmdd|run_qasm_on_mtbdd|cmake|make|gmake|ninja|cc|c[+][+]|clang|clang[+][+]|gcc|g[+][+]|ctest)$'
look() {   # sets LOAD1 PRESS SWOUT DCMP BUSY NOW, or WHY and returns 1 when a probe gives no reading
  local out
  NOW=$(date +%s)
  if ! out=$("$SYSCTL" vm.loadavg kern.memorystatus_vm_pressure_level 2>/dev/null); then
    WHY="sysctl ($SYSCTL) failed"; return 1
  fi
  LOAD1=$(printf '%s\n' "$out" | awk '/^vm\.loadavg:/ { gsub(/[{}]/, ""); print $2 }')
  PRESS=$(printf '%s\n' "$out" | awk '/^kern\.memorystatus_vm_pressure_level:/ { print $2 }')
  [[ $LOAD1 =~ ^[0-9]+([.][0-9]*)?$ ]] || { WHY="sysctl vm.loadavg ($SYSCTL): no reading"; return 1; }
  [[ $PRESS =~ ^[0-9]+$ ]] || { WHY="sysctl kern.memorystatus_vm_pressure_level ($SYSCTL): no reading"; return 1; }
  if ! out=$("$VMSTAT" 2>/dev/null); then WHY="vm_stat ($VMSTAT) failed"; return 1; fi
  SWOUT=$(printf '%s\n' "$out" | awk -F: '/^Swapouts:/ { gsub(/[ .]/, "", $2); print $2 }')
  DCMP=$(printf '%s\n' "$out" | awk -F: '/^Decompressions:/ { gsub(/[ .]/, "", $2); print $2 }')
  [[ $SWOUT =~ ^[0-9]+$ && $DCMP =~ ^[0-9]+$ ]] || { WHY="vm_stat ($VMSTAT): no reading"; return 1; }
  if ! out=$("$PS" -axo pid=,ppid=,comm= 2>/dev/null); then WHY="ps ($PS) failed"; return 1; fi
  printf '%s\n' "$out" | awk -v me=$$ '$1 == me { f = 1 } END { exit !f }' \
    || { WHY="ps ($PS): its output does not list this process"; return 1; }
  # the simulators and builds running, but this script's own descendants
  BUSY=$(printf '%s\n' "$out" | awk -v me=$$ -v re="$BUSYRE" '
    { pid = $1; ppid = $2; $1 = ""; $2 = ""; sub(/^[ \t]+/, ""); n = split($0, a, "/")
      par[pid] = ppid; name[pid] = a[n] }
    END { s = ""
          for (p in name) {
            if (name[p] !~ re) continue
            q = p; mine = 0
            for (i = 0; i < 200 && q != "" && q + 0 > 1; i++) { if (q == me) { mine = 1; break }; q = par[q] }
            if (!mine) s = s (s == "" ? "" : " ") name[p] "(" p ")"
          }
          print s }')
  return 0
}

START=$(date +%s)
good=0; prev_t=""; prev_s=""; prev_d=""; last_why="-"; n=0
while :; do
  n=$((n + 1))
  look || { say "refused: a machine probe gives no reading: $WHY; exit 2"; echo "m1_gate_wait: $WHY (exit 2)" >&2; exit 2; }
  why=""
  awk -v l="$LOAD1" -v m="$START_LOAD" 'BEGIN { exit !(l < m) }' || why="load $LOAD1 >= M1_START_LOAD $START_LOAD"
  [ -n "$BUSY" ] && why="${why:+$why, }running: $BUSY"
  [ "$PRESS" = 1 ] || why="${why:+$why, }memory pressure level $PRESS"
  mem=""
  if [ -n "$prev_t" ]; then
    dt=$((NOW - prev_t)); [ $dt -lt 1 ] && dt=1
    [ "$SWOUT" -gt "$prev_s" ] && why="${why:+$why, }$((SWOUT - prev_s)) swap-outs"
    rate=$(( (DCMP - prev_d) / dt ))
    awk -v r="$rate" -v f="$DECOMP" 'BEGIN { exit !(r > f) }' && why="${why:+$why, }$rate decompressions/s > M1_DECOMP $DECOMP"
    mem=", $rate decompressions/s, $((SWOUT - prev_s)) swap-outs"
  fi
  prev_t=$NOW; prev_s=$SWOUT; prev_d=$DCMP
  if [ -z "$why" ]; then good=$((good + 1)); else good=0; fi
  # a line per look while it counts, else when the reason changes and every 20th look
  if [ -z "$why" ] || [ "$why" != "$last_why" ] || [ $((n % 20)) -eq 0 ]; then
    say "look $n: load $LOAD1, pressure level $PRESS$mem: ${why:-quiet} ($good of $SAMPLES quiet looks)"
  fi
  last_why=$why
  [ $good -ge "$SAMPLES" ] && break
  if [ $(( $(date +%s) - START )) -ge "${MAXWAIT%.*}" ]; then
    say "gave up: the machine was not quiet for $SAMPLES looks in a row within M1_START_MAXWAIT $MAXWAIT s; exit 6"
    echo "m1_gate_wait: gave up waiting for a quiet machine (exit 6); see $LOG" >&2
    exit 6
  fi
  sleep "$EVERY"
done

# 3. the gate: call again while the exit is 3
say "the machine has been quiet for $SAMPLES looks; starting the gate"
child=""
forward() {
  say "signal $1: passing SIGTERM on to m1_timing.sh${child:+ (pid $child)}"
  [ -n "$child" ] && kill -TERM "$child" 2>/dev/null && wait "$child" 2>/dev/null
  say "stopped; exit 130"
  exit 130
}
trap 'forward TERM' TERM
trap 'forward INT' INT
trap 'forward HUP' HUP
calls=0
while :; do
  calls=$((calls + 1))
  "$T" "$@" >> "$LOG" 2>&1 &
  child=$!
  wait "$child"
  rc=$?
  child=""
  say "call $calls of m1_timing.sh: exit $rc"
  [ $rc -eq 3 ] || break
done
say "the gate ended: exit $rc after $calls calls"
echo "m1_gate_wait: exit $rc; see $LOG"
exit $rc
