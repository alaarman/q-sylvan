#!/usr/bin/env python3
"""Predictions of the structured families of M7 (owner fam-struct; design_m7.md 3.5 to 3.8): css
(Thm 11, Cor 12, C11.4), ds (p. 8), qft (Thm 13) and sum (Thm 25).

The interface (m7_collect.py): FAMILIES maps a family name to a function of ALL that family's
records, returning m7_lib verdicts (m7_lib.verdict; kinds exact, bound, relational, oracle, check,
growth, na). A record that did not finish gets m7_lib.not_finished, never a miss. Stubs until
fam-struct fills them in.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402


def _todo(name):
    def f(records):
        return [m7_lib.verdict(name, "-", "no predictor yet (fam-struct)", "na", m7_lib.NA, m7_lib.run_key(r)) for r in records]
    return f


FAMILIES = {
    "css": _todo("css"),
    "ds": _todo("ds"),
    "qft": _todo("qft"),
    "sum": _todo("sum"),
}
