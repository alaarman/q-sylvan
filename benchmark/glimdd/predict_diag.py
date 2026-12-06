#!/usr/bin/env python3
"""Predictions of the diagonal families of M7 (owner fam-diag; design_m7.md 3.1 to 3.4).

FAMILIES maps a family name to a function of ALL that family's records (so that relational rows
can group them) returning a list of m7_lib verdicts. Every prediction is computed from the paper,
the note or the design formula, and from the instance file, never from an observed count.

hyper (the infrastructure's pipeline proof). For an instance with hyperedge multiset E on n qubits
and phases w_p, let c_S be the multiplicities summed over the copies of a set S, mod p, and d the
largest |S| with c_S != 0 (0 if none). Counts leave the terminal out (limdd_quasi_counts).
  H0 check     the builds agree: amps = tower and circuit = 2^(-n/2) tower (or amps), by handle on
               exact weights (design 3.2, "pointer-equal edges").
  H1 exact     p | q and K >= d - 2: quasi(i) = 1 at every level, with or without X (Thm 4: the
               tower; a nonzero state has quasi >= 1).
  H2 exact     p | q and K >= d - 2, no X: stored(i) = 1 iff some S with |S| = K + 2, min S = i and
               c_S != 0, else 0; so no stored node at K >= d - 1 (design 3.2 *derivation*, the note's
               skip rule; th_predict of test_limdd_gen_theory.c).
     bound     the same with X: stored(i) at most that (cor:mono), "expected equal" (detail says).
  H3 oracle    no X, any K and q, n <= ORACLE_MAX_N: stored(i) and quasi(i) from the note's
               prop:counts, counting orbits of the residual phase polynomials (orbit_counts below);
               an independent check of the library, not a paper prediction.
  H4 growth    K < d - 2 or p not dividing q: no paper prediction (Theorem 6 is about the grid
               family); documented (n.a.) with the totals.
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402
from m7_lib import MET, MISSED, NA, verdict  # noqa: E402

ORACLE_MAX_N = 14

SRC_H0 = "design 3.2 (Thm 4/5 row: circuit and tower pointer-equal)"
SRC_H1 = "Thm 4 (tower); note prop:counts"
SRC_H2 = "design 3.2 *derivation* (note skip rule, th_predict)"
SRC_H2X = "cor:mono (G(K,q) in G(K,q,X)); design 3.2 'with X: at most, expected equal'"
SRC_H3 = "note prop:counts (orbits of residual phase polynomials), independent oracle"
SRC_H4 = "none (growth row: K < d-2 or p not dividing q)"


# --- Instances ------------------------------------------------------------------------------------

_cache = {}


def hyper_instance(path):
    """(n, p, coeffs) with coeffs {frozenset(qubits): c mod p, nonzero only}."""
    if path in _cache:
        return _cache[path]
    inst = m7_lib.read_instance(path)
    n = int(m7_lib.inst_first(inst, "n")[0])
    p = int(m7_lib.inst_first(inst, "p")[0])
    coeffs = {}
    for key, toks in inst:
        if key != "edge":
            continue
        m = int(toks[0])
        s = frozenset(int(t) for t in toks[1:])
        if len(s) != len(toks) - 1:
            raise SystemExit("%s: a qubit twice in an edge" % path)
        coeffs[s] = (coeffs.get(s, 0) + m) % p
    coeffs = {s: c for s, c in coeffs.items() if c}
    _cache[path] = (n, p, coeffs)
    return _cache[path]


def degree(coeffs):
    return max((len(s) for s in coeffs), default=0)


def tower_stored(n, coeffs, K):
    """H2: stored(i) = 1 iff some set of K + 2 qubits with least qubit i has a nonzero coefficient."""
    out = [0] * n
    for s in coeffs:
        if len(s) == K + 2:
            out[min(s)] = 1
    return out


def orbit_counts(n, p, q, K, coeffs):
    """H3, the note's prop:counts for the diagonal group G(K,q) on the state sum_y w_p^f(y) |y>.

    The residual at level i of the basis prefix y (qubits 0..i-1) has the phase polynomial whose
    coefficient on a set S of qubits >= i is c_S(y) = sum of c_{T u S} over T <= the ones of y. In
    Z_N, N = lcm(p, q), a label adds (N/q) L_S on sets of at most K + 1 qubits and any scalar, so two
    residuals are in one orbit iff their coefficients agree mod p on sets of K + 2 or more qubits and
    mod p/gcd(p, q) on the smaller nonempty sets; a residual is skippable iff those classes vanish on
    every set that holds qubit i. quasi(i) is the number of classes, stored(i) those not skippable.
    """
    g = math.gcd(p, q)
    low_mod = p // g
    stored, quasi = [0] * n, [0] * n
    items = [(tuple(sorted(s)), c) for s, c in coeffs.items()]
    for i in range(n):
        parts = []
        for s, c in items:
            top = tuple(v for v in s if v < i)
            bot = tuple(v for v in s if v >= i)
            if bot:
                parts.append((top, bot, c))
        free = sorted({v for top, _, _ in parts for v in top})
        index = {v: j for j, v in enumerate(free)}
        masks = [(sum(1 << index[v] for v in top), bot, c) for top, bot, c in parts]
        seen = set()
        for y in range(1 << len(free)):
            acc = {}
            for tm, bot, c in masks:
                if tm & y == tm:
                    acc[bot] = acc.get(bot, 0) + c
            inv = []
            for bot, v in acc.items():
                m = p if len(bot) >= K + 2 else low_mod
                if m > 1 and v % m:
                    inv.append((bot, v % m))
            seen.add(frozenset(inv))
        quasi[i] = len(seen)
        stored[i] = sum(1 for inv in seen if any(bot[0] == i for bot, _ in inv))
    return stored, quasi


# --- hyper ------------------------------------------------------------------------------------

def hyper(records):
    out = []
    oracle_cache = {}
    for rec in records:
        key = m7_lib.run_key(rec)
        if rec.get("status") != m7_lib.FINISHED:
            out.append(m7_lib.not_finished("hyper", "H1-H4", "-", rec))
            continue
        n, p, coeffs = hyper_instance(rec["instance"])
        if n != rec["n"]:
            out.append(verdict("hyper", "H0", SRC_H0, "check", MISSED, key, "n %d in the record, %d in the instance" % (rec["n"], n)))
            continue
        K, q, x = rec["group"]["k"], rec["group"]["q"], rec["group"]["x"]
        d = degree(coeffs)
        checks = rec.get("checks") or {}
        if checks:
            bad = [c for c, ok in checks.items() if not ok]
            out.append(verdict("hyper", "H0", SRC_H0, "check", MISSED if bad else MET, key,
                               ("failed: " + ",".join(bad)) if bad else ",".join(sorted(checks))))
        tower_ok = q % p == 0 and K >= d - 2
        for name, b in m7_lib.done_builds(rec):
            bkey = m7_lib.run_key(rec, name)
            if tower_ok:
                ok, det = m7_lib.levels_equal([1] * n, b["quasi"])
                out.append(verdict("hyper", "H1", SRC_H1, "exact", MET if ok else MISSED, bkey, "d=%d %s" % (d, det)))
                pred = tower_stored(n, coeffs, K)
                if not x:
                    ok, det = m7_lib.levels_equal(pred, b["stored"])
                    out.append(verdict("hyper", "H2", SRC_H2, "exact", MET if ok else MISSED, bkey, "d=%d %s" % (d, det)))
                else:
                    ok, det = m7_lib.levels_at_most(pred, b["stored"])
                    out.append(verdict("hyper", "H2x", SRC_H2X, "bound", MET if ok else MISSED, bkey, "d=%d %s" % (d, det)))
            else:
                out.append(verdict("hyper", "H4", SRC_H4, "growth", NA, bkey,
                                   "d=%d stored %d quasi %d width %d" % (d, b["stored_total"], b["quasi_total"], b["width"])))
            if not x:
                if n > ORACLE_MAX_N:
                    out.append(verdict("hyper", "H3", SRC_H3, "oracle", NA, bkey, "n > %d" % ORACLE_MAX_N))
                    continue
                ck = (rec["instance"], K, q)
                if ck not in oracle_cache:
                    oracle_cache[ck] = orbit_counts(n, p, q, K, coeffs)
                ps, pq = oracle_cache[ck]
                ok1, det1 = m7_lib.levels_equal(pq, b["quasi"])
                ok2, det2 = m7_lib.levels_equal(ps, b["stored"])
                out.append(verdict("hyper", "H3", SRC_H3, "oracle", MET if ok1 and ok2 else MISSED, bkey,
                                   "quasi %s; stored %s" % (det1, det2)))
    return out


# --- Stubs for fam-diag ---------------------------------------------------------------------------

def _todo(name):
    def f(records):
        return [verdict(name, "-", "no predictor yet (fam-diag)", "na", NA, m7_lib.run_key(r)) for r in records]
    return f


FAMILIES = {
    "hyper": hyper,
    "grid": _todo("grid"),
    "biased": _todo("biased"),
    "iqp": _todo("iqp"),
}
