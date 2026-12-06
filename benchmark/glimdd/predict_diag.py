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
  H2x exact    the same with X (design 3.2 said "at most, expected equal"; sharpened): on a tower row
               every level has one orbit with and without X (H1), the residuals are the same states,
               and by the note's lem:orbit a state is skippable iff its cofactors satisfy
               psi_1 = g psi_0 with g in D_{K-1}, the same criterion in both families; so the one
               orbit is skippable with X iff it is without X.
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
SRC_H2X = "note lem:orbit (skippable iff psi_1 = g psi_0, g in D_{K-1}, in both families) and H1: = H2 with X"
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
                    ok, det = m7_lib.levels_equal(pred, b["stored"])
                    out.append(verdict("hyper", "H2x", SRC_H2X, "exact", MET if ok else MISSED, bkey, "d=%d %s" % (d, det)))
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


# --- fam-diag's second pass: shared helpers ------------------------------------------------------------------
#
# Added by fam-diag for the full grids (design_m7.md 3.1 to 3.4); the functions and rows above are unchanged.
# Growth fits and the cut-gated oracle apply to fam-diag's own records only (tag "diag-..."), so that another
# agent's hyper records (fam-struct's qft) get exactly the rows H0 to H4.

ORACLE_COST = 3 * 10 ** 7   # orbit_counts's work, sum over levels of 2^(cut) x (terms below), at most this

SRC_FIT = "design 3.2 growth row: documented, least squares of log2 count vs n"


def oracle_cost(n, coeffs, limit=ORACLE_COST):
    """orbit_counts's work on this instance (stops counting above limit)."""
    total = 0
    items = [(min(s), max(s), s) for s in coeffs]
    for i in range(n):
        free, parts = set(), 0
        for lo, hi, s in items:
            if hi >= i:
                parts += 1
                if lo < i:
                    free.update(v for v in s if v < i)
        total += (1 << len(free)) * max(parts, 1)
        if total > limit:
            break
    return total


_oracle = {}


def oracle(path, K, q):
    """orbit_counts of the instance (no X), or None when it costs more than ORACLE_COST."""
    key = (path, K, q)
    if key not in _oracle:
        n, p, coeffs = hyper_instance(path)
        _oracle[key] = orbit_counts(n, p, q, K, coeffs) if oracle_cost(n, coeffs) <= ORACLE_COST else None
    return _oracle[key]


def instance_edges(path):
    """[(r, m mod p)] of the instance's edge lines, in file order (the circuit's gates)."""
    inst = m7_lib.read_instance(path)
    p = int(m7_lib.inst_first(inst, "p")[0])
    return [(len(t) - 1, int(t[0]) % p) for k, t in inst if k == "edge"]


def own(rec):
    return str(rec.get("tag", "")).startswith("diag-")


def first_build(rec, names=("tower", "amps", "circuit", "iqp", "circuit_rev")):
    builds = dict(m7_lib.done_builds(rec))
    for nm in names:
        if nm in builds:
            return nm, builds[nm]
    return None, None


def fit_rows(family, row, records, setting_of, x_of, names=("tower", "amps", "circuit", "iqp", "circuit_rev"), extra_of=None):
    """growth verdicts: per setting, log2(quasi_total), log2(stored_total + 1) and log2(width) against x_of(rec)."""
    pts = {}
    for rec in records:
        if rec.get("status") != m7_lib.FINISHED:
            continue
        st = setting_of(rec)
        if st is None:
            continue
        nm, b = first_build(rec, names)
        if b is None:
            continue
        pts.setdefault(st, []).append((x_of(rec), b, rec))
    out = []
    for st, ps in sorted(pts.items()):
        ps.sort(key=lambda t: t[0])
        xs = [t[0] for t in ps]
        fq = m7_lib.fit_exponential(xs, [t[1]["quasi_total"] for t in ps])
        fs = m7_lib.fit_exponential(xs, [t[1]["stored_total"] + 1 for t in ps])
        fw = m7_lib.fit_exponential(xs, [t[1]["width"] for t in ps])

        def f(v):
            return "b=%.3f (x%.3f per step) r2=%.3f" % (v["b"], v["base"], v["r2"]) if v else "no fit (< %d x values)" % m7_lib.FIT_MIN_X
        det = "x %s..%s (%d pts): log2 quasi_total %s; log2(stored_total+1) %s; log2 width %s; points %s" % (
            xs[0], xs[-1], len(xs), f(fq), f(fs), f(fw),
            " ".join("%s:%d/%d/%d%s" % (x, b["stored_total"], b["quasi_total"], b["width"], extra_of(r) if extra_of else "")
                     for x, b, r in ps))
        out.append(verdict(family, row, SRC_FIT, "growth", NA, st, det))
    return out


def inst_series(path):
    """The instance's name without its size: hyper_n8_k2_p2_s1.inst -> hyper_k2_p2_s1."""
    import re
    return re.sub(r"_n[0-9]+", "", os.path.basename(path or "-")).replace(".inst", "")


def _setting(rec, *fields):
    g = m7_lib.group_str(rec)
    return "%s [%s] %s/%s %s" % (rec.get("tag"), g, rec.get("weights"), rec.get("merging"), " ".join(fields))


# --- hyper: H0 to H4 above, plus the cut-gated oracle and the growth fits ----------------------------------------

SRC_H3C = SRC_H3 + "; n > %d with a small cut (oracle_cost)" % ORACLE_MAX_N


def hyper_full(records):
    out = hyper(records)
    mine = [r for r in records if own(r)]
    for rec in mine:
        if rec.get("status") != m7_lib.FINISHED or rec["group"]["x"] or rec["n"] <= ORACLE_MAX_N:
            continue
        K, q = rec["group"]["k"], rec["group"]["q"]
        orc = oracle(rec["instance"], K, q)
        for name, b in m7_lib.done_builds(rec):
            bkey = m7_lib.run_key(rec, name)
            if orc is None:
                out.append(verdict("hyper", "H3c", SRC_H3C, "oracle", NA, bkey, "cut too large"))
                continue
            ok1, det1 = m7_lib.levels_equal(orc[1], b["quasi"])
            ok2, det2 = m7_lib.levels_equal(orc[0], b["stored"])
            out.append(verdict("hyper", "H3c", SRC_H3C, "oracle", MET if ok1 and ok2 else MISSED, bkey, "quasi %s; stored %s" % (det1, det2)))

    def setting(rec):
        n, p, coeffs = hyper_instance(rec["instance"])
        K, q = rec["group"]["k"], rec["group"]["q"]
        if q % p == 0 and K >= degree(coeffs) - 2:
            return None
        return _setting(rec, inst_series(rec["instance"]))
    out += fit_rows("hyper", "H4fit", mine, setting, lambda r: r["n"])
    return out


# --- grid: Theorem 6 on the (k+1)-hyperisation of the n x n grid --------------------------------------------------

SRC_G1 = "Thm 4 (h >= k, p | q: tower)"
SRC_G2 = "design 3.2 *derivation* (H2's formula on the grid)"
SRC_G4 = "Thm 6 proof (p. 14): quasi(d) >= 2^|U'|, U' a (T', T'bar) induced matching computed from the instance"
SRC_G4X = "Thm 9 proof (biased, with X): quasi(d) >= 2^|U'|"
SRC_G4D = "*derivation* (fam-diag): Lemma 20 makes pi diagonal, then Thm 6's evaluation argument for h < k at any q"
SRC_G5 = "Thm 6 growth 2^Omega(n), documented: fits vs the grid side n; the bound 2^floor(n/12) is 1 for n < 12 (vacuous)"

_grid = {}


def grid_info(path):
    """{gn, gk, supers: [[qubits]], owner: {qubit: supernode}, d, U} for a grid instance (None for another)."""
    if path in _grid:
        return _grid[path]
    inst = m7_lib.read_instance(path)
    if m7_lib.inst_first(inst, "gridn") is None:
        _grid[path] = None
        return None
    gn = int(m7_lib.inst_first(inst, "gridn")[0])
    gk = int(m7_lib.inst_first(inst, "gridk")[0])
    sup = {}
    for k, t in inst:
        if k == "super":
            sup[int(t[0])] = [int(v) for v in t[1:]]
    supers = [sup[v] for v in range(gn * gn)]
    owner = {qb: v for v, qs in enumerate(supers) for qb in qs}
    n = len(owner)
    touched, d = set(), None
    for dd in range(1, n + 1):
        touched.add(owner[dd - 1])
        if 2 * len(touched) >= len(supers):
            d = dd
            break
    U = matching_size(gn, supers, d)
    _grid[path] = {"gn": gn, "gk": gk, "supers": supers, "owner": owner, "d": d, "U": U}
    return _grid[path]


def matching_size(gn, supers, d):
    """A large U' of the proof of Thm 6 at level d (its Remark: each member c in T' has a partner j in T'bar
    adjacent to it, and no partner is adjacent to another member): seeded greedy restarts, the best kept. Any
    such U' gives the lower bound 2^|U'| on the orbits of residuals at level d."""
    import random
    nv = gn * gn
    T = {v for v in range(nv) if any(qb < d for qb in supers[v])}
    adj = [set() for _ in range(nv)]
    for r in range(gn):
        for c in range(gn):
            v = r * gn + c
            if c + 1 < gn:
                adj[v].add(v + 1)
                adj[v + 1].add(v)
            if r + 1 < gn:
                adj[v].add(v + gn)
                adj[v + gn].add(v)
    best = 0
    rng = random.Random("matching/%d/%d" % (gn, d))
    cand = sorted(T)
    for attempt in range(200):
        order = list(cand)
        if attempt:
            rng.shuffle(order)
        U, partners = set(), set()
        for c in order:
            if any(c in adj[j] for j in partners):
                continue
            for j in sorted(adj[c]):
                if j in T or j in partners:
                    continue
                if adj[j] & U:
                    continue
                U.add(c)
                partners.add(j)
                break
        best = max(best, len(U))
    return best


def grid_like_rows(family, rec, out, biased_state):
    """The rows of one finished grid or biased-grid record (no relational rows)."""
    n, p, coeffs = hyper_instance(rec["instance"])
    K, q, x = rec["group"]["k"], rec["group"]["q"], rec["group"]["x"]
    d = degree(coeffs)
    gi = grid_info(rec["instance"])
    for name, b in m7_lib.done_builds(rec):
        bkey = m7_lib.run_key(rec, name)
        if gi is None:
            break
        lv = gi["d"]
        growth_nox = K < d - 2 or q % p != 0
        if biased_state:
            if not x and growth_nox:
                src, row = SRC_G4, "B3"
            elif x and ((K < d - 2 and q == p) or q % p != 0):
                src, row = SRC_G4X, "B3"
            elif x and K < d - 2:
                src, row = SRC_G4D, "B3d"
            else:
                src = None
        else:
            src, row = (SRC_G4, "G4") if (not x and growth_nox) else (None, None)
        if src is not None:
            bound = 2 ** gi["U"]
            got = b["quasi"][lv]
            out.append(verdict(family, row, src, "bound", MET if got >= bound else MISSED, bkey,
                               "level d=%d: quasi %d >= 2^|U'| = %d (|U'| = %d; stored(d) %d, width %d)" % (
                                   lv, got, bound, gi["U"], b["stored"][lv], b["width"])))


def grid(records):
    out = []
    for rec in records:
        key = m7_lib.run_key(rec)
        if rec.get("status") != m7_lib.FINISHED:
            out.append(m7_lib.not_finished("grid", "G1-G5", "-", rec))
            continue
        n, p, coeffs = hyper_instance(rec["instance"])
        K, q, x = rec["group"]["k"], rec["group"]["q"], rec["group"]["x"]
        d = degree(coeffs)
        checks = rec.get("checks") or {}
        if checks:
            bad = [c for c, ok in checks.items() if not ok]
            out.append(verdict("grid", "G0", SRC_H0, "check", MISSED if bad else MET, key,
                               ("failed: " + ",".join(bad)) if bad else ",".join(sorted(checks))))
        tower_ok = q % p == 0 and K >= d - 2
        orc = None if x else oracle(rec["instance"], K, q)
        for name, b in m7_lib.done_builds(rec):
            bkey = m7_lib.run_key(rec, name)
            if tower_ok:
                ok, det = m7_lib.levels_equal([1] * n, b["quasi"])
                out.append(verdict("grid", "G1", SRC_G1, "exact", MET if ok else MISSED, bkey, "d=%d %s" % (d, det)))
                pred = tower_stored(n, coeffs, K)
                if not x:
                    ok, det = m7_lib.levels_equal(pred, b["stored"])
                    out.append(verdict("grid", "G2", SRC_G2, "exact", MET if ok else MISSED, bkey, "d=%d %s" % (d, det)))
                else:
                    ok, det = m7_lib.levels_equal(pred, b["stored"])
                    out.append(verdict("grid", "G2x", SRC_H2X, "exact", MET if ok else MISSED, bkey, "d=%d %s" % (d, det)))
            if not x:
                if orc is None:
                    out.append(verdict("grid", "G3", SRC_H3, "oracle", NA, bkey, "cut too large"))
                else:
                    ok1, det1 = m7_lib.levels_equal(orc[1], b["quasi"])
                    ok2, det2 = m7_lib.levels_equal(orc[0], b["stored"])
                    out.append(verdict("grid", "G3", SRC_H3, "oracle", MET if ok1 and ok2 else MISSED, bkey,
                                       "quasi %s; stored %s" % (det1, det2)))
        grid_like_rows("grid", rec, out, False)

    def setting(rec):
        gi = grid_info(rec["instance"])
        n, p, coeffs = hyper_instance(rec["instance"])
        K, q = rec["group"]["k"], rec["group"]["q"]
        if gi is None or (q % p == 0 and K >= degree(coeffs) - 2):
            return None
        return _setting(rec, inst_series(rec["instance"]))

    def extra(rec):
        gi = grid_info(rec["instance"])
        nm, b = first_build(rec)
        return "[d=%d q(d)=%d |U'|=%d]" % (gi["d"], b["quasi"][gi["d"]], gi["U"])
    out += fit_rows("grid", "G5", [r for r in records if own(r)], setting, lambda r: grid_info(r["instance"])["gn"], extra_of=extra)
    return out


# --- biased: Lemma 19, Lemma 20, Theorem 9 -------------------------------------------------------------------------

SRC_B0 = "design 3.3 (tower, amps and the gates on the biased product state: one edge)"
SRC_B1 = "Lemma 19 (tower) and |r| = 2 (no level skippable, lem:skipcond); with X: cor:mono and lem:orbit (g unitary, |r| = 2)"
SRC_B2 = "note prop:counts: biased orbits = the unbiased ones (r^|y| is a scalar), none skippable (|r| != 1)"
SRC_B2X = "*derivation* Lemma 20 (X-equivalences of biased residuals are diagonal) + prop:counts: = the no-X oracle"
SRC_B4 = "Lemma 20: counts with X = counts without X, per level (relational)"


def biased(records):
    out = []
    rel = {}
    for rec in records:
        key = m7_lib.run_key(rec)
        if rec.get("status") != m7_lib.FINISHED:
            out.append(m7_lib.not_finished("biased", "B0-B5", "-", rec))
            continue
        n, p, coeffs = hyper_instance(rec["instance"])
        K, q, x = rec["group"]["k"], rec["group"]["q"], rec["group"]["x"]
        d = degree(coeffs)
        checks = rec.get("checks") or {}
        if checks:
            bad = [c for c, ok in checks.items() if not ok]
            out.append(verdict("biased", "B0", SRC_B0, "check", MISSED if bad else MET, key,
                               ("failed: " + ",".join(bad)) if bad else ",".join(sorted(checks))))
        tower_ok = q % p == 0 and K >= d - 2
        orc = oracle(rec["instance"], K, q)
        for name, b in m7_lib.done_builds(rec):
            bkey = m7_lib.run_key(rec, name)
            if tower_ok:
                ok1, det1 = m7_lib.levels_equal([1] * n, b["quasi"])
                ok2, det2 = m7_lib.levels_equal([1] * n, b["stored"])
                out.append(verdict("biased", "B1", SRC_B1, "exact", MET if ok1 and ok2 else MISSED, bkey,
                                   "d=%d quasi %s; stored %s" % (d, det1, det2)))
            if orc is None:
                out.append(verdict("biased", "B2x" if x else "B2", SRC_B2X if x else SRC_B2, "oracle", NA, bkey, "cut too large"))
            else:
                ok1, det1 = m7_lib.levels_equal(orc[1], b["quasi"])
                ok2, det2 = m7_lib.levels_equal(orc[1], b["stored"])
                out.append(verdict("biased", "B2x" if x else "B2", SRC_B2X if x else SRC_B2, "oracle", MET if ok1 and ok2 else MISSED,
                                   bkey, "quasi %s; stored %s" % (det1, det2)))
            rel.setdefault((rec["instance"], K, q, rec.get("weights"), rec.get("merging"), name), {})[x] = (b, rec)
        grid_like_rows("biased", rec, out, True)
    for (inst, K, q, w, mg, name), v in sorted(rel.items(), key=str):
        if False in v and True in v:
            b0, r0 = v[False]
            b1, r1 = v[True]
            ok = b0["stored"] == b1["stored"] and b0["quasi"] == b1["quasi"]
            out.append(verdict("biased", "B4", SRC_B4, "relational", MET if ok else MISSED, m7_lib.run_key(r1, name),
                               "x %s/%s vs no x %s/%s" % (m7_lib.levels_str(b1["stored"]), m7_lib.levels_str(b1["quasi"]),
                                                         m7_lib.levels_str(b0["stored"]), m7_lib.levels_str(b0["quasi"]))))

    def setting(rec):
        n, p, coeffs = hyper_instance(rec["instance"])
        K, q = rec["group"]["k"], rec["group"]["q"]
        if q % p == 0 and K >= degree(coeffs) - 2:
            return None
        return _setting(rec, inst_series(rec["instance"]))

    def xval(rec):
        gi = grid_info(rec["instance"])
        return gi["gn"] if gi is not None else rec["n"]
    out += fit_rows("biased", "B5", [r for r in records if own(r)], setting, xval)
    return out


# --- iqp: D|+>^n and the closing H layer (p. 7) --------------------------------------------------------------------

SRC_I0 = "p. 7 / design 3.4: iqp edge = tower, the circuit = 2^(-n/2) iqp, two gate orders one edge"
SRC_I1 = "p. 7 (D is a root label: no node) and GL: a phase gate of r <= K+1 qubits, p | q, is a root label"
SRC_I3 = SRC_H3
SRC_I4 = "p. 7 closing H layer: growth, documented"
SRC_I5 = "[40] stabiliser states are Pauli towers + cor:mono: H^n D H^n |0>, D of degree <= 2 over Z_2, quasi 1 in G(K,q,X), 2 | q"
DIAG_BUILDS = ("iqp", "tower", "amps", "circuit", "circuit_rev")


def iqp(records):
    out = []
    for rec in records:
        key = m7_lib.run_key(rec)
        if rec.get("status") != m7_lib.FINISHED:
            out.append(m7_lib.not_finished("iqp", "I0-I5", "-", rec))
            continue
        n, p, coeffs = hyper_instance(rec["instance"])
        K, q, x = rec["group"]["k"], rec["group"]["q"], rec["group"]["x"]
        d = degree(coeffs)
        edges = instance_edges(rec["instance"])
        maxr = max(r for r, m in edges)
        checks = rec.get("checks") or {}
        if checks:
            bad = [c for c, ok in checks.items() if not ok]
            out.append(verdict("iqp", "I0", SRC_I0, "check", MISSED if bad else MET, key,
                               ("failed: " + ",".join(bad)) if bad else ",".join(sorted(checks))))
        builds = dict(m7_lib.done_builds(rec))
        diag = [(nm, builds[nm]) for nm in DIAG_BUILDS if nm in builds]
        blist = (rec.get("params") or {}).get("builds")
        if diag:
            has_iqp = "iqp" in builds
            want_iqp = q % p == 0 and K >= maxr - 1 and (blist is None or "iqp" in blist.split(","))
            out.append(verdict("iqp", "I0", SRC_I0 + "; the iqp build exactly when p | q and every edge <= K+1 qubits", "check",
                               MET if has_iqp == want_iqp else MISSED, key, "iqp build %s, expected %s" % (has_iqp, want_iqp)))
        orc = None if x or not diag else oracle(rec["instance"], K, q)
        for name, b in diag:
            bkey = m7_lib.run_key(rec, name)
            if q % p == 0 and K >= d - 1:
                ok = b["terminal"] and b["stored"] == [0] * n and b["quasi"] == [1] * n
                det = "terminal %s stored %s quasi %s" % (b["terminal"], m7_lib.levels_str(b["stored"]), m7_lib.levels_str(b["quasi"]))
                if name.startswith("circuit"):
                    root = sum(1 for r, m in edges if m and r <= K + 1)
                    recu = n + sum(1 for r, m in edges if m and r > K + 1)
                    ok = ok and b["root_label_gates"] == root and b["recursive_gates"] == recu
                    det += "; root-label gates %d (want %d), recursive %d (want %d)" % (b["root_label_gates"], root, b["recursive_gates"], recu)
                out.append(verdict("iqp", "I1", SRC_I1, "exact", MET if ok else MISSED, bkey, "d=%d %s" % (d, det)))
            elif q % p == 0 and K == d - 2:
                ok, det = m7_lib.levels_equal([1] * n, b["quasi"])
                out.append(verdict("iqp", "I2", SRC_H1, "exact", MET if ok else MISSED, bkey, "quasi d=%d %s" % (d, det)))
                pred = tower_stored(n, coeffs, K)
                if not x:
                    ok, det = m7_lib.levels_equal(pred, b["stored"])
                    out.append(verdict("iqp", "I2", SRC_H2, "exact", MET if ok else MISSED, bkey, "stored d=%d %s" % (d, det)))
                else:
                    ok, det = m7_lib.levels_equal(pred, b["stored"])
                    out.append(verdict("iqp", "I2x", SRC_H2X, "exact", MET if ok else MISSED, bkey, "stored d=%d %s" % (d, det)))
            if not x:
                if orc is None:
                    out.append(verdict("iqp", "I3", SRC_I3, "oracle", NA, bkey, "cut too large"))
                else:
                    ok1, det1 = m7_lib.levels_equal(orc[1], b["quasi"])
                    ok2, det2 = m7_lib.levels_equal(orc[0], b["stored"])
                    out.append(verdict("iqp", "I3", SRC_I3, "oracle", MET if ok1 and ok2 else MISSED, bkey, "quasi %s; stored %s" % (det1, det2)))
        if "circuit_h" in builds:
            b = builds["circuit_h"]
            bkey = m7_lib.run_key(rec, "circuit_h")
            if d <= 2 and p == 2 and x and q % 2 == 0:
                ok, det = m7_lib.levels_equal([1] * n, b["quasi"])
                out.append(verdict("iqp", "I5", SRC_I5, "exact", MET if ok else MISSED, bkey, "stored %s; quasi %s" % (
                    m7_lib.levels_str(b["stored"]), det)))
            else:
                out.append(verdict("iqp", "I4", SRC_I4, "growth", NA, bkey, "stored %d quasi %d width %d peak %s" % (
                    b["stored_total"], b["quasi_total"], b["width"], b.get("peak_nodes"))))

    def setting(rec):
        if "circuit_h" not in dict(m7_lib.done_builds(rec)):
            return None
        return _setting(rec, inst_series(rec["instance"]))
    out += fit_rows("iqp", "I4fit", [r for r in records if own(r)], setting, lambda r: r["n"], names=("circuit_h",))
    return out


FAMILIES = {
    "hyper": hyper_full,
    "grid": grid,
    "biased": biased,
    "iqp": iqp,
}
