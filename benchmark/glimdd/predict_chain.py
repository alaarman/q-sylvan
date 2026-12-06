#!/usr/bin/env python3
"""Predictions of the Clifford+T chain of M7 (owner fam-chain; design_m7.md 3.9): C11.2 (counts
monotone along Pauli = (0,2,X), (0,4,X), (0,8,X), (1,8,X), (2,8,X)) and C11.3 ((0,2,X) equal to the
Pauli LIMDD), through the QASM runner (m7_run.py's runner jobs; the Pauli arm's records have
group None and extra.dd "limdd").

The interface (m7_collect.py): FAMILIES maps a family name to a function of ALL that family's
records, returning m7_lib verdicts; relational rows group the records by meta or instance. A
record that did not finish gets m7_lib.not_finished, never a miss. A stub until fam-chain fills it in.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402


def chain(records):
    return [m7_lib.verdict("chain", "-", "no predictor yet (fam-chain)", "na", m7_lib.NA, m7_lib.run_key(r)) for r in records]


FAMILIES = {
    "chain": chain,
}
