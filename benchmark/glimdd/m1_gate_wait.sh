#!/bin/bash
# Waits for a quiet machine, then runs the timing gate of the glimdd
# milestones (m1_timing.sh, beside this script) to its end. It runs
# unattended for hours, so start it detached from the terminal and from the
# session that starts it, and read its log:
#
#   nohup m1_gate_wait.sh <binary-dir-a> <binary-dir-b> <ref-pass> <out-dir> [budget-seconds] > /dev/null 2>&1 &
#
# Everything this script and m1_timing.sh print is appended to
# <out-dir>.gate.log; its last line says how the gate ended, with the exit
# code. The arguments are m1_timing.sh's, in its order.
#  0. It takes m1_timing.sh's machine lock (flock on
#     /tmp/m1_timing.machine.<uid>.lock: one timing at a time on a machine)
#     and holds it to its end; its calls of m1_timing.sh inherit it. If
#     another waiter or call holds it: exit 2 at once, naming the holder.
#  1. m1_timing.sh's own checks, with M1_DRY=1: the arguments, the reference
#     pass, the out-dir's setup if the out-dir exists (other runners,
#     repetitions, timeout, thresholds or reference pass), and the machine
#     probes. If it refuses, so does this, at once (exit 2), without waiting.
#  2. Waits until M1_START_SAMPLES consecutive looks, M1_START_EVERY seconds
#     apart, find the machine quiet: the 1-minute load average below
#     M1_START_LOAD; no simulator (run_qasm_on_*) and no build or test
#     (cmake, make, gmake, ninja, cc, c++, cc1*, clang, clang++, clang-<n>,
#     gcc, gcc-<n>, g++, g++-<n>, as, ld, ld64*, lld, ar, ranlib, libtool,
#     collect2, ctest) running that is not this script's own descendant;
#     memory pressure level 1; and since the previous look no swap-outs and
#     at most M1_DECOMP decompressions per second (the memory part follows
#     the rule that scheduling a timing counts compressed memory). The first
#     look only sets the base of the memory counts and does not count. A look
#     whose probe gives no reading counts as not quiet; after M1_START_FAILS
#     such looks in a row: exit 2. Gives up after M1_START_MAXWAIT seconds:
#     exit 6.
#  3. Runs the gate: calls m1_timing.sh with the same arguments again while
#     it exits 3. When a call exits 7 (a probe without a reading at its
#     start, for M1_PROBE_RETRY seconds), it waits as in 2 and calls again,
#     at most M1_GATE_RESUMES times. Then it exits with the last exit code:
#     0 complete, 4 complete with a failed or differing run, 5 spoiled by a
#     busy machine, 2 refused, 7 the probes still without a reading (see
#     m1_timing.sh).
# The probes are /bin/ps, /usr/sbin/sysctl and /usr/bin/vm_stat by absolute
# path, run with LC_ALL=C. A SIGTERM, SIGINT or SIGHUP at any stage is
# logged and passed on as SIGTERM to the running child (m1_timing.sh, which
# then kills its runner, or a sleep); then exit 130. Under nohup SIGHUP is
# ignored.
#
# Environment:
#   M1_START_LOAD     default 1.0. The gate's runner adds about 1 to what is
#                     there, and m1_timing.sh's M1_LOAD (2.0) holds both; VS
#                     Code's renderer alone is about 0.8 on this machine
#   M1_START_SAMPLES  default 6 (so 7 looks, the first one the base)
#   M1_START_EVERY    default 30 (seconds; other values for tests)
#   M1_START_MAXWAIT  default 43200 (12 h), for each wait
#   M1_START_FAILS    default 10
#   M1_GATE_RESUMES   default 5
#   M1_DECOMP         default 2000, m1_timing.sh's default
#   M1_PS, M1_SYSCTL, M1_VMSTAT, M1_MACHINE_LOCK  for tests only, as in
#                     m1_timing.sh
#   every other M1_* reaches m1_timing.sh (M1_DRY is dropped for the gate)
#
# For M1 (M1_REPORT.md, open item 2), from the worktree:
#   M=/Users/laarman/Documents/wip/q-sylvan-session-archive/2026-11-04/glimdd/m1
#   nohup benchmark/glimdd/m1_gate_wait.sh $M/baseline $M/fix2 $M/baseline/json-w1 $M/fix2/timing-w1 > /dev/null 2>&1 &
# then read $M/fix2/timing-w1.gate.log and $M/fix2/timing-w1/timing_summary.txt.
#
# Written on 5 Nov 2026 (m1/fix3/) and tested with stub runners and stub
# probes (m1/fix3/timing-tests/). Then, after the review of fix3
# (m1/fix3/review/REVIEW.md): the machine lock, the signals at every stage,
# the probes under LC_ALL=C, more build tools, the base look and a
# sub-second clock for the decompression rate, looks without a reading, and
# the resumption after exit 7 (m1/fix3/repair/).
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
MLOCK=${M1_MACHINE_LOCK:-/tmp/m1_timing.machine.$(id -u).lock}
START_LOAD=${M1_START_LOAD:-1.0}
SAMPLES=${M1_START_SAMPLES:-6}
EVERY=${M1_START_EVERY:-30}
MAXWAIT=${M1_START_MAXWAIT:-43200}
FAILS=${M1_START_FAILS:-10}
RESUMES=${M1_GATE_RESUMES:-5}
DECOMP=${M1_DECOMP:-2000}
for v in "$START_LOAD" "$EVERY" "$MAXWAIT" "$DECOMP"; do
  [[ $v =~ ^[0-9]+([.][0-9]*)?$ ]] || { echo "m1_gate_wait: not a number: $v" >&2; exit 2; }
done
[[ $SAMPLES =~ ^[1-9][0-9]*$ ]] || { echo "m1_gate_wait: M1_START_SAMPLES must be a positive integer" >&2; exit 2; }
[[ $FAILS =~ ^[1-9][0-9]*$ ]] || { echo "m1_gate_wait: M1_START_FAILS must be a positive integer" >&2; exit 2; }
[[ $RESUMES =~ ^[0-9]+$ ]] || { echo "m1_gate_wait: M1_GATE_RESUMES must be an integer" >&2; exit 2; }
touch "$LOG" 2>/dev/null || { echo "m1_gate_wait: cannot write $LOG" >&2; exit 2; }

say() { printf '%s m1_gate_wait: %s\n' "$(date '+%F %T')" "$*" >> "$LOG"; }
# the end: a line in the log and one on stderr, and the exit code
quit() { say "$2; exit $1"; echo "m1_gate_wait: $2 (exit $1); see $LOG" >&2; exit "$1"; }

# Signals, at every stage: logged, and passed on to the running child as SIGTERM. The child runs in the background
# and is waited for with the wait builtin, which a trapped signal interrupts at once (with a child in the foreground
# the trap would wait for its end); then stopped() ends with exit 130.
child=""; what=""; stop=""
on_signal() {
  stop=$1
  say "signal $1${child:+: passing SIGTERM on to $what (pid $child)}"
  if [ -n "$child" ]; then kill -TERM "$child" 2>/dev/null; fi
}
trap 'on_signal TERM' TERM
trap 'on_signal INT' INT
trap 'on_signal HUP' HUP
stopped() { if [ -n "$stop" ]; then quit 130 "stopped by signal $stop"; fi; }
# run_bg <what> <command...>: the command in the background, its output in the log; waits for its end, also after
# a signal, and sets RC. A sleep does not get the machine lock's file (fd 9), m1_timing.sh does.
run_bg() {
  RC=0
  stopped
  what=$1; shift
  if [ "$what" = sleep ]; then "$@" >> "$LOG" 2>&1 9>&- & else "$@" >> "$LOG" 2>&1 & fi
  child=$!
  # a signal between the fork and child=$! found no child to pass it on to
  if [ -n "$stop" ]; then kill -TERM "$child" 2>/dev/null; fi
  while :; do
    wait "$child"; RC=$?
    if [ -n "$stop" ] && [ $RC -ne 127 ] && kill -0 "$child" 2>/dev/null; then continue; fi
    break
  done
  child=""
  stopped
}

say "start (pid $$): $T $*; M1_START_LOAD $START_LOAD, M1_START_SAMPLES $SAMPLES, M1_START_EVERY $EVERY s, M1_START_MAXWAIT $MAXWAIT s, M1_START_FAILS $FAILS, M1_GATE_RESUMES $RESUMES, M1_DECOMP $DECOMP; machine lock $MLOCK"

# 0. the machine lock, on fd 9 for the rest of this script's life. macOS has no flock(1), so python3 locks the open
# file it inherits: a lock belongs to the open file, which this shell and its calls of m1_timing.sh share
( : >> "$MLOCK" ) 2>/dev/null || quit 2 "refused: cannot open the machine lock $MLOCK"
exec 9>>"$MLOCK"
python3 - "$$" "$OUTDIR" <<'PY'
import fcntl, os, sys, time
try:
    fcntl.flock(9, fcntl.LOCK_EX | fcntl.LOCK_NB)
except BlockingIOError:
    sys.exit(3)
os.ftruncate(9, 0)
os.write(9, ("m1_gate_wait.sh pid %s on %s since %s\n"
             % (sys.argv[1], sys.argv[2], time.strftime("%Y-%m-%d %H:%M:%S"))).encode())
PY
rc=$?
if [ $rc -eq 3 ]; then
  quit 2 "refused: another timing holds this machine: $(tr -s ' \n' '  ' < "$MLOCK" 2>/dev/null | cut -c1-300)(lock $MLOCK); one timing at a time on a machine"
elif [ $rc -ne 0 ]; then
  quit 2 "refused: cannot take the machine lock $MLOCK (python3 exit $rc)"
fi
export M1_MACHINE_LOCK_FD=9

# 1. m1_timing.sh's own checks
run_bg "the dry run of m1_timing.sh" env M1_DRY=1 "$T" "$@"
if [ $RC -ne 0 ]; then
  say "m1_timing.sh refuses this call (its dry run exits $RC, above): not waiting; exit 2"
  echo "m1_gate_wait: refused by m1_timing.sh (exit $RC); see $LOG" >&2
  exit 2
fi

# 2. the wait
# bracket expressions, not backslashes: awk -v would eat those
BUSYRE='^(run_qasm_on_.*|cmake|make|gmake|ninja|cc|c[+][+]|cc1.*|clang|clang[+][+]|clang-[0-9]+|gcc|gcc-[0-9]+|g[+][+]|g[+][+]-[0-9]+|as|ld|ld64.*|lld|ld[.]lld|ar|ranlib|libtool|collect2|ctest)$'
raw() { printf '%s' "$1" | tr -s ' \t\n' '   ' | cut -c1-100; }
now() { python3 -c 'import time; print("%.3f" % time.time())' 9>&-; }
look() {   # sets LOAD1 PRESS SWOUT DCMP BUSY NOW, or WHY and returns 1 when a probe gives no reading
  local out
  if ! out=$(LC_ALL=C "$SYSCTL" vm.loadavg kern.memorystatus_vm_pressure_level 2>/dev/null 9>&-); then
    WHY="sysctl ($SYSCTL) failed"; return 1
  fi
  LOAD1=$(printf '%s\n' "$out" | LC_ALL=C awk '/^vm\.loadavg:/ { gsub(/[{}]/, ""); print $2 }')
  PRESS=$(printf '%s\n' "$out" | LC_ALL=C awk '/^kern\.memorystatus_vm_pressure_level:/ { print $2 }')
  [[ $LOAD1 =~ ^[0-9]+([.][0-9]*)?$ ]] || { WHY="sysctl vm.loadavg ($SYSCTL): no reading in '$(raw "$out")'"; return 1; }
  [[ $PRESS =~ ^[0-9]+$ ]] || {
    WHY="sysctl kern.memorystatus_vm_pressure_level ($SYSCTL): no reading in '$(raw "$out")'"; return 1; }
  # the time of the vm_stat reading, to the millisecond, for the decompression rate
  NOW=$(now) && [[ $NOW =~ ^[0-9]+[.][0-9]+$ ]] || { WHY="the clock (python3) failed"; return 1; }
  if ! out=$(LC_ALL=C "$VMSTAT" 2>/dev/null 9>&-); then WHY="vm_stat ($VMSTAT) failed"; return 1; fi
  SWOUT=$(printf '%s\n' "$out" | LC_ALL=C awk -F: '/^Swapouts:/ { gsub(/[ .]/, "", $2); print $2 }')
  DCMP=$(printf '%s\n' "$out" | LC_ALL=C awk -F: '/^Decompressions:/ { gsub(/[ .]/, "", $2); print $2 }')
  [[ $SWOUT =~ ^[0-9]+$ && $DCMP =~ ^[0-9]+$ ]] || {
    WHY="vm_stat ($VMSTAT): no reading of Swapouts and Decompressions in '$(raw "$out")'"; return 1; }
  if ! out=$(LC_ALL=C "$PS" -axo pid=,ppid=,comm= 2>/dev/null 9>&-); then WHY="ps ($PS) failed"; return 1; fi
  printf '%s\n' "$out" | LC_ALL=C awk -v me=$$ '$1 == me { f = 1 } END { exit !f }' \
    || { WHY="ps ($PS): its output does not list this process"; return 1; }
  # the simulators and builds running, but this script's own descendants
  BUSY=$(printf '%s\n' "$out" | LC_ALL=C awk -v me=$$ -v re="$BUSYRE" '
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

wait_quiet() {   # returns after SAMPLES quiet looks in a row; exit 6 after MAXWAIT s, 2 after FAILS failed looks
  local start n=0 good=0 bad=0 prev_t="" prev_s="" prev_d="" last_why="-" why note mem rate
  start=$(date +%s)
  while :; do
    n=$((n + 1)); why=""; note=""; mem=""
    if look; then
      bad=0
      LC_ALL=C awk -v l="$LOAD1" -v m="$START_LOAD" 'BEGIN { exit !(l < m) }' || why="load $LOAD1 >= M1_START_LOAD $START_LOAD"
      [ -n "$BUSY" ] && why="${why:+$why, }running: $BUSY"
      [ "$PRESS" = 1 ] || why="${why:+$why, }memory pressure level $PRESS"
      if [ -z "$prev_t" ]; then
        note="the base of the memory counts, not counted"
      else
        rate=$(LC_ALL=C awk -v d1="$DCMP" -v d0="$prev_d" -v t1="$NOW" -v t0="$prev_t" \
          'BEGIN { dt = t1 - t0; if (dt < 0.001) dt = 0.001; printf "%.1f", (d1 - d0) / dt }')
        [ "$SWOUT" -gt "$prev_s" ] && why="${why:+$why, }$((SWOUT - prev_s)) swap-outs"
        LC_ALL=C awk -v r="$rate" -v f="$DECOMP" 'BEGIN { exit !(r + 0 > f + 0) }' \
          && why="${why:+$why, }$rate decompressions/s > M1_DECOMP $DECOMP"
        mem=", $rate decompressions/s, $((SWOUT - prev_s)) swap-outs"
      fi
      prev_t=$NOW; prev_s=$SWOUT; prev_d=$DCMP
      if [ -n "$why" ]; then good=0; elif [ -z "$note" ]; then good=$((good + 1)); fi
      # a line per look while it counts, else when the reason changes and every 20th look
      if [ -z "$why" ] || [ "$why" != "$last_why" ] || [ $((n % 20)) -eq 0 ]; then
        say "look $n: load $LOAD1, pressure level $PRESS$mem: ${why:-quiet}${note:+ ($note)} ($good of $SAMPLES quiet looks)"
      fi
    else
      # no reading is not quiet; the memory counts start again with the next look that has one
      bad=$((bad + 1)); good=0; prev_t=""
      why="no reading: $WHY"
      if [ "$why" != "$last_why" ] || [ $((n % 20)) -eq 0 ]; then
        say "look $n: $why ($bad of M1_START_FAILS $FAILS looks in a row without a reading)"
      fi
      [ $bad -ge "$FAILS" ] && quit 2 "refused: a machine probe gives no reading, in $FAILS looks in a row: $WHY"
    fi
    last_why=$why
    [ $good -ge "$SAMPLES" ] && return 0
    if [ $(( $(date +%s) - start )) -ge "${MAXWAIT%.*}" ]; then
      quit 6 "gave up: the machine was not quiet for $SAMPLES looks in a row within M1_START_MAXWAIT $MAXWAIT s"
    fi
    run_bg sleep sleep "$EVERY"
  done
}

wait_quiet

# 3. the gate: call again while the exit is 3; after an exit 7, wait again and go on
say "the machine has been quiet for $SAMPLES looks; starting the gate"
calls=0; resumes=0
while :; do
  calls=$((calls + 1))
  run_bg m1_timing.sh "$T" "$@"
  rc=$RC
  say "call $calls of m1_timing.sh: exit $rc"
  [ $rc -eq 3 ] && continue
  if [ $rc -eq 7 ] && [ $resumes -lt "$RESUMES" ]; then
    resumes=$((resumes + 1))
    say "a machine probe gave no reading at the start of call $calls (exit 7): waiting for a quiet machine again" \
        "(resumption $resumes of M1_GATE_RESUMES $RESUMES)"
    wait_quiet
    say "the machine has been quiet for $SAMPLES looks; starting the gate again"
    continue
  fi
  break
done
say "the gate ended: exit $rc after $calls calls"
echo "m1_gate_wait: exit $rc; see $LOG"
exit $rc
