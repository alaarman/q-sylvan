#!/bin/bash
# The pytest suites of qasm/test against given runners, as the CI runs them,
# without a build/ directory in the source tree.
#
#   m1_pytest.sh <binary-dir> <binary-dir-w2> [junit-xml]
#
# <binary-dir>     run_qasm_on_qmdd and run_qasm_on_mtbdd of the build under
#                  test: a directory that holds them, or a build tree (its
#                  qasm/). For the gate at W=1 a LIMDD_PAULI_WORDS=1 build, at
#                  W=2 a LIMDD_PAULI_WORDS=2 one.
# <binary-dir-w2>  run_qasm_on_qmdd of a LIMDD_PAULI_WORDS=2 build, the CI's
#                  build-w2, for test_sim_qasm_wide.py (qubits 64 and up).
# [junit-xml]      also write the results there
#
# The tests find their runners relative to the current directory:
# test_sim_qasm_qmdd.py and _mtbdd.py take ./build/qasm/run_qasm_on_qmdd and
# ./build/qasm/run_qasm_on_mtbdd with no override, the BQD, L2 and lazy tests
# $RUN_QASM_ON_QMDD or else ./build/qasm/run_qasm_on_qmdd, the wide test
# $RUN_QASM_ON_QMDD_WIDE or else ./build-w2/qasm/run_qasm_on_qmdd (skipped
# when it is missing), and every test its circuits in ./qasm/circuits. So this
# runs pytest in a temporary directory that links those names to the given
# runners and to this tree's qasm/circuits and qasm/test, with both variables
# unset. It writes no bytecode or pytest cache into the tree.
#
# Needs a python3 with numpy and pytest: $M1_PYTHON, else python3.11.
# On macOS arm64 the 11 tests of test_sim_qasm_mtbdd.py fail before and after
# M1: run_qasm_on_mtbdd exits at sylvan_mpc.c:85 ("64 bit int unsupported"),
# since long double has 8 bytes there, not 16.
set -u
[ $# -ge 2 ] || { echo "usage: $0 <binary-dir> <binary-dir-w2> [junit-xml]" >&2; exit 2; }
SRC=$(cd "$(dirname "$0")/../.." && pwd)
PY=${M1_PYTHON:-python3.11}
find_bin() {
  for d in "$1" "$1/qasm"; do
    [ -x "$d/$2" ] && [ -f "$d/$2" ] && { echo "$(cd "$d" && pwd)/$2"; return; }
  done
}
Q=$(find_bin "$1" run_qasm_on_qmdd); M=$(find_bin "$1" run_qasm_on_mtbdd); Q2=$(find_bin "$2" run_qasm_on_qmdd)
[ -n "$Q" ] || { echo "no run_qasm_on_qmdd in $1" >&2; exit 2; }
[ -n "$Q2" ] || { echo "no run_qasm_on_qmdd in $2" >&2; exit 2; }
"$PY" -c 'import numpy, pytest' 2>/dev/null || { echo "$PY lacks numpy or pytest (set M1_PYTHON)" >&2; exit 2; }
XML=""
[ $# -ge 3 ] && XML="--junitxml=$(cd "$(dirname "$3")" && pwd)/$(basename "$3")"
T=$(mktemp -d "${TMPDIR:-/tmp}/m1_pytest.XXXXXX")
trap 'rm -rf "$T"' EXIT
mkdir -p "$T/build/qasm" "$T/build-w2/qasm" "$T/qasm"
ln -s "$Q" "$T/build/qasm/run_qasm_on_qmdd"
[ -n "$M" ] && ln -s "$M" "$T/build/qasm/run_qasm_on_mtbdd"
ln -s "$Q2" "$T/build-w2/qasm/run_qasm_on_qmdd"
ln -s "$SRC/qasm/circuits" "$T/qasm/circuits"
ln -s "$SRC/qasm/test" "$T/qasm/test"
echo "m1_pytest: build/qasm -> $(dirname "$Q"), build-w2/qasm -> $(dirname "$Q2"), tests of $SRC/qasm/test"
cd "$T" && env -u RUN_QASM_ON_QMDD -u RUN_QASM_ON_QMDD_WIDE PYTHONDONTWRITEBYTECODE=1 \
  "$PY" -m pytest qasm/test -p no:cacheprovider -q -rfEs $XML
