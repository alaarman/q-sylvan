#!/usr/bin/env python3
"""Predictions of the structured families of M7 (owner fam-struct; design_m7.md 3.5 to 3.8): css
(Thm 11, Cor 12, C11.4), ds (p. 8), qft (Thm 13) and sum (Thm 25).

The interface (m7_collect.py): FAMILIES maps a family name to a function of ALL that family's
records, returning m7_lib verdicts. A record that did not finish gets m7_lib.not_finished, never a
miss. Every prediction comes from the paper, the note or the design formula and the instance file,
never from an observed count. Counts leave the terminal out (limdd_quasi_counts): design 3.2's
"m+1" is m here.

css, the coset state of s + C, C an [m, k] code with generator rows G (gen_struct.py). Let
s_i = rank(G on the qubits < i) + rank(G on the qubits >= i) - k (the dimension of the trellis state
space at level i: the prefixes of s + C at level i fall into 2^(s_i) distinct residual cosets), and
u_i = [e_i in C]. A residual's two cofactors at qubit i are cosets of one subspace; by the note's
lem:orbit a level is skippable iff the cofactors differ by a diagonal LIM, which for 0/1 vectors
means they are equal, iff e_i is in C (the same for every residual of the level).
  C1 exact   with X: quasi(i) = 1 (the X-strings map every residual coset to every other; Thm 11's
             tower, [40, Thm 10]).
  C2 exact   with X: stored(i) = 1 - u_i, so stored total m - #{i : e_i in C} (design 3.2
             *derivation*, checked per level).
  C3 exact   without X: quasi(i) = 2^(s_i), stored(i) = 2^(s_i) (1 - u_i): the reduced OBDD's
             subfunctions and nodes (the note's cor:bool, C11.4).
  C3o check  the Sylvan OBDD's own counts (extra obdd_stored, obdd_quasi; read from the BDD) equal
             the formula: the formula and the BDD against each other.
  C3t check  for m <= 24 the formula against a brute-force enumeration of s + C (subfunctions per
             level from the coset's points), once per instance.
  C0 check   the builds agree (amps = bdd, circuit = 2^(-k/2) bdd), by handle on exact weights.
  C4 growth  without X: the OBDD total over random codes, fitted against m per order, over all m and
             over m >= C4_LARGE_M; the asymptotic rate is at most 2^(m/2) (s_i <= min(i, m - i), so
             the total is below 3 2^(m/2)), and a fit over small m reads above sqrt(2).

ds, D|S> for a stabiliser state S (a random Clifford circuit) and diagonal layers D of level w.
  D1 rel     in G(w-1, 2^w, X): every layer's stored(i) and quasi(i) = S's (D is a root label; the
             residuals of D S are D_y times S's, D_y in the group, so orbits and skippability map).
  D2 exact   S has quasi(i) = 1 in every group with X and 2 | q (a stabiliser state is a Pauli
             tower [40]; cor:mono); also every D S that is a stabiliser state (w <= 2).
  D3 check   in G(w-1, 2^w, X) every gate of D is a root label: root_label_gates = gates.
  D4 rel     in G(w-1, 2^w, X): the layers' counts agree with each other (independent of the
             number of level-w gates, the T-count at w = 3).
  D5 growth  the Pauli group with level >= 3 layers: documented (totals per layer).

qft, the QFT matrix as a state on 2N qubits, phase polynomial sum 2^(d+d') x_d x'_d' mod 2^N
(a 2-hypergraph 2^N-state; the instance is a hyper instance).
  Q0 check   the builds agree (amps = tower, circuit = 2^(-N) tower) and BD5's terms are the
             instance's on adjacent orders.
  Q1 exact   q = 2^N (or any K, q with 2^N | q): quasi(i) = 1 in every order (Thm 13 for adjacent
             orders; Thm 4 for all, since the polynomial has degree 2: the *derivation*).
  Q2 exact   q = 2^N: stored(i) = 1 iff qubit i couples nonzero mod 2^N to a later qubit of the other
             kind (design 3.2's general criterion = predict_diag.tower_stored at K = 0).
  Q3 exact   MSB-first adjacent: stored total 2N - 1; LSB-first adjacent: N (th5's closed form).
  Q4 oracle  2N <= 14, every group: predict_diag.orbit_counts (the note's prop:counts).
  Q5 growth  q = 2^m < 2^N: documented; totals fitted against N at fixed m.

sum, |sum^n> on n + 2 qubits (theta_j = e^(i pi 2^-j / q), q the session's) and its swap.
  S1 exact   sum: quasi = (1, 2, ..., 2, 1), stored = (1, ..., 1) (prop:thm25 (iv)).
  S2 exact   swapped and swap_amps: stored(n) = quasi(n) = 2^(n-1) (prop:thm25 (iii); Thm 25's >=).
  S4 exact   swapped and swap_amps, every level 0..n+1: quasi = (1, 1, 2, ..., 2^(n-1), 2^n) and stored
             the same but 2^n - 1 at level n+1 (totals 2^(n+1) and 2^(n+1) - 1, in every (k,q,X)).
             *derivation* from prop:thm25: level 0 has a zero cofactor; at a level i in 1..n the
             2^(i-1) residuals |+>^(n-i+1)|0> + c |rot_i..n>|1> are not skippable (their cofactors
             differ by theta_i, no q-th root of unity: lem:orbit) and pairwise inequivalent (a LIM
             between two of them relates their children pairwise, lem:split, down to level n,
             where distinct prefixes give distinct nu: (ii)); at level n+1 the 2^n residuals
             |0> + w_2q^mu |1> are pairwise inequivalent (the ratio, or its inverse with X, would
             have to be a q-th root of unity, so mu = mu' as |mu - mu'| < 1 and mu + mu' < 2) and
             only mu = 0 is skippable.
  S0 check   swapped = swap_amps.
  S3 growth  documented: totals after the swap, fitted against n (S4 gives them in closed form).
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402
from m7_lib import MET, MISSED, NA, verdict  # noqa: E402

ORACLE_MAX_N = 14
CSS_TT_MAX = 24
C4_LARGE_M = 20


def _checks(fam, row, src, rec, key, names=None):
    checks = rec.get("checks") or {}
    if names is not None:
        checks = {k: v for k, v in checks.items() if k in names}
    if not checks:
        return []
    bad = [c for c, ok in sorted(checks.items()) if not ok]
    return [verdict(fam, row, src, "check", MISSED if bad else MET, key, ("failed: " + ",".join(bad)) if bad else ",".join(sorted(checks)))]


def _canon(rec):
    """The merging class of a growth fit: the canonical arms (exact, hybrid) together, abs apart
    (the absolute rule leaves equivalent nodes unmerged at weight-table cell edges)."""
    return "abs" if rec.get("merging") == "abs" else "exact+hybrid"


def _fl(rec):
    return " [float %s]" % rec.get("merging") if rec.get("weights") == "complex" else ""


# --- css ------------------------------------------------------------------------------------------

_css_cache = {}


def _gf2_rank(rows):
    rows = [r for r in rows if r]
    rank = 0
    while rows:
        piv = rows.pop()
        rank += 1
        low = piv & -piv
        rows = [r ^ piv if r & low else r for r in rows]
        rows = [r for r in rows if r]
    return rank


def css_instance(path):
    """(m, gen masks, shift mask, s, units)."""
    if path in _css_cache:
        return _css_cache[path]
    inst = m7_lib.read_instance(path)
    m = int(m7_lib.inst_first(inst, "n")[0])

    def mask(t):
        return sum(1 << j for j, ch in enumerate(t) if ch == "1")
    g = [mask(t[0]) for k, t in inst if k == "gen"]
    shift = mask(m7_lib.inst_first(inst, "shift")[0])
    k = _gf2_rank(list(g))
    s = []
    for i in range(m):
        lo = (1 << i) - 1
        s.append(_gf2_rank([r & lo for r in g]) + _gf2_rank([r & ~lo for r in g]) - k)
    units = [_gf2_rank(list(g) + [1 << i]) == k for i in range(m)]
    _css_cache[path] = (m, g, shift, s, units)
    return _css_cache[path]


def css_bruteforce(m, g, shift):
    """(stored, quasi) of the reduced OBDD of the indicator of shift + span(g), by enumeration."""
    pts = {0}
    for r in g:
        pts |= {p ^ r for p in pts}
    pts = [p ^ shift for p in pts]
    stored, quasi = [], []
    for i in range(m):
        res = {}
        for p in pts:
            res.setdefault(p & ((1 << i) - 1), set()).add(p >> i)
        funcs = {frozenset(v) for v in res.values()}
        quasi.append(len(funcs))
        st = 0
        for f in funcs:
            c0 = frozenset(z >> 1 for z in f if not z & 1)
            c1 = frozenset(z >> 1 for z in f if z & 1)
            st += c0 != c1
        stored.append(st)
    return stored, quasi


SRC_C0 = "design 3.2 (direct build, H+CX circuit, BDD agree)"
SRC_C1 = "Thm 11 / [40, Thm 10]: tower with X"
SRC_C2 = "design 3.2 *derivation* (lem:orbit: skip iff e_i in C)"
SRC_C3 = "note cor:bool (C11.4): reduced OBDD counts"
SRC_C3O = "Sylvan OBDD walk vs the rank formula"
SRC_C3T = "brute-force enumeration vs the rank formula"
SRC_C4 = "Cor 12: OBDD size large for some codes (growth, documented)"


def css(records):
    out = []
    tt_done = set()
    growth = {}
    for rec in records:
        key = m7_lib.run_key(rec)
        if rec.get("status") != m7_lib.FINISHED:
            out.append(m7_lib.not_finished("css", "C0-C4", "-", rec))
            continue
        m, g, shift, s, units = css_instance(rec["instance"])
        x = rec["group"]["x"]
        out += _checks("css", "C0", SRC_C0, rec, key)
        q = [2 ** v for v in s]
        st = [0 if u else c for c, u in zip(q, units)]
        nunits = sum(units)
        ex = rec.get("extra") or {}
        if "obdd_stored" in ex:
            ok1, d1 = m7_lib.levels_equal(st, ex["obdd_stored"])
            ok2, d2 = m7_lib.levels_equal(q, ex["obdd_quasi"])
            out.append(verdict("css", "C3o", SRC_C3O, "check", MET if ok1 and ok2 else MISSED, key, "stored %s; quasi %s" % (d1, d2)))
        if m <= CSS_TT_MAX and rec["instance"] not in tt_done:
            tt_done.add(rec["instance"])
            bs, bq = css_bruteforce(m, g, shift)
            ok = bs == st and bq == q
            out.append(verdict("css", "C3t", SRC_C3T, "check", MET if ok else MISSED, os.path.basename(rec["instance"]),
                               "formula stored %s quasi %s; brute %s %s" % (m7_lib.levels_str(st), m7_lib.levels_str(q),
                                                                          m7_lib.levels_str(bs), m7_lib.levels_str(bq))))
        for name, b in m7_lib.done_builds(rec):
            bkey = m7_lib.run_key(rec, name)
            if x:
                ok, det = m7_lib.levels_equal([1] * m, b["quasi"])
                out.append(verdict("css", "C1", SRC_C1, "exact", MET if ok else MISSED, bkey, det))
                pred = [0 if u else 1 for u in units]
                ok, det = m7_lib.levels_equal(pred, b["stored"])
                out.append(verdict("css", "C2", SRC_C2, "exact", MET if ok else MISSED, bkey,
                                   "total %d = m %d - units %d; %s" % (b["stored_total"], m, nunits, det)))
            else:
                ok1, d1 = m7_lib.levels_equal(q, b["quasi"])
                ok2, d2 = m7_lib.levels_equal(st, b["stored"])
                out.append(verdict("css", "C3", SRC_C3, "exact", MET if ok1 and ok2 else MISSED, bkey,
                                   "stored %s; quasi %s" % (d2 if ok2 else d2, d1)))
                if name == "bdd" and (rec.get("params") or {}).get("part") != "c":   # _c repeats _d's bdd
                    gk = (rec["params"].get("order"), rec["group"]["k"], rec["group"]["q"])
                    growth.setdefault(gk, []).append((m, b["stored_total"], b["quasi_total"]))
    for (order, k, qq), pts in sorted(growth.items(), key=str):
        ms = [p[0] for p in pts]
        f1 = m7_lib.fit_exponential(ms, [p[1] for p in pts])
        f2 = m7_lib.fit_exponential(ms, [p[2] for p in pts])
        big = [p for p in pts if p[0] >= C4_LARGE_M]
        bms = [p[0] for p in big]
        g1 = m7_lib.fit_exponential(bms, [p[1] for p in big])
        g2 = m7_lib.fit_exponential(bms, [p[2] for p in big])
        out.append(verdict("css", "C4", SRC_C4, "growth", NA, "order %s [%d,%d] bdd" % (order, k, qq),
                           _fitstr(ms, f1, f2) + "; m >= %d: %s; ceiling 2^(m/2) (base 1.4142)" % (
                               C4_LARGE_M, _fitstr(bms, g1, g2) if bms else "no points")))
    return out


def _fitstr(xs, f1, f2):
    def one(f):
        if f is None:
            return "n/a"
        return "log2 = %.3f + %.4f x (base %.4f, r2 %.4f, %d pts)" % (f["a"], f["b"], f["base"], f["r2"], f["points"])
    return "x in [%s, %s]: stored %s; quasi %s" % (min(xs), max(xs), one(f1), one(f2))


# --- ds -------------------------------------------------------------------------------------------

SRC_D1 = "p. 8: D a root label, counts of D|S> = counts of |S>"
SRC_D2 = "stabiliser states are Pauli towers [40]; cor:mono"
SRC_D3 = "p. 8: level-w diagonal gates are C^{<=w-1}R_q LIMs"
SRC_D4 = "p. 8: independent of the T-count"
SRC_D5 = "none (Pauli, level >= 3 layer): documented"


def _ds_w(rec):
    inst = m7_lib.read_instance(rec["instance"])
    return int(m7_lib.inst_first(inst, "w")[0])


def ds(records):
    out = []
    growth = {}
    for rec in records:
        key = m7_lib.run_key(rec)
        if rec.get("status") != m7_lib.FINISHED:
            out.append(m7_lib.not_finished("ds", "D1-D5", "-", rec))
            continue
        w = _ds_w(rec)
        K, q, x = rec["group"]["k"], rec["group"]["q"], rec["group"]["x"]
        n = rec["n"]
        builds = dict(m7_lib.done_builds(rec))
        S = builds.get("S")
        layers = sorted(k for k in builds if k.startswith("D"))
        native = (K, q, x) == (w - 1, 2 ** w, True)
        if S is not None and x and q % 2 == 0:
            ok, det = m7_lib.levels_equal([1] * n, S["quasi"])
            out.append(verdict("ds", "D2", SRC_D2, "exact", MET if ok else MISSED, m7_lib.run_key(rec, "S"), det + _fl(rec)))
            if w <= 2:
                for L in layers:
                    ok, det = m7_lib.levels_equal([1] * n, builds[L]["quasi"])
                    out.append(verdict("ds", "D2", SRC_D2, "exact", MET if ok else MISSED, m7_lib.run_key(rec, L),
                                       "Clifford layer; " + det + _fl(rec)))
        if native and S is not None:
            for L in layers:
                b = builds[L]
                ok1 = list(b["stored"]) == list(S["stored"]) and list(b["quasi"]) == list(S["quasi"])
                out.append(verdict("ds", "D1", SRC_D1, "relational", MET if ok1 else MISSED, m7_lib.run_key(rec, L),
                                   "S stored %s quasi %s; %s stored %s quasi %s%s" % (
                                       m7_lib.levels_str(S["stored"]), m7_lib.levels_str(S["quasi"]), L,
                                       m7_lib.levels_str(b["stored"]), m7_lib.levels_str(b["quasi"]), _fl(rec))))
                ok3 = b["gates"] == b["root_label_gates"] and b["recursive_gates"] == 0
                out.append(verdict("ds", "D3", SRC_D3, "check", MET if ok3 else MISSED, m7_lib.run_key(rec, L),
                                   "gates %d root %d recursive %d" % (b["gates"], b["root_label_gates"], b["recursive_gates"])))
            if len(layers) >= 2:
                base = builds[layers[0]]
                ok4 = all(list(builds[L]["stored"]) == list(base["stored"]) and list(builds[L]["quasi"]) == list(base["quasi"])
                          for L in layers)
                out.append(verdict("ds", "D4", SRC_D4, "relational", MET if ok4 else MISSED, key,
                                   "%d layers, totals %s%s" % (len(layers), ",".join("%s:%d/%d" % (L, builds[L]["stored_total"],
                                                                                                    builds[L]["quasi_total"]) for L in layers), _fl(rec))))
        if not native and w >= 3:
            out.append(verdict("ds", "D5", SRC_D5, "growth", NA, key, "S %s; %s" % (
                "%d/%d" % (S["stored_total"], S["quasi_total"]) if S else "-",
                ",".join("%s:%d/%d" % (L, builds[L]["stored_total"], builds[L]["quasi_total"]) for L in layers))))
            for L in layers:
                growth.setdefault((w, L, _canon(rec)), []).append((n, builds[L]["stored_total"], builds[L]["quasi_total"]))
    for (w, L, mg), pts in sorted(growth.items(), key=str):
        pts = sorted(pts)
        xs = [p[0] for p in pts]
        f1 = m7_lib.fit_exponential(xs, [p[1] for p in pts])
        f2 = m7_lib.fit_exponential(xs, [p[2] for p in pts])
        f3 = m7_lib.fit_power(xs, [p[1] for p in pts])
        out.append(verdict("ds", "D5", SRC_D5, "growth", NA, "Pauli [0,2,x] w=%d layer %s %s" % (w, L, mg),
                           "x = n; " + _fitstr(xs, f1, f2) + "; power fit of stored: %s" % (
                               "exponent %.3f (r2 %.4f)" % (f3["b"], f3["r2"]) if f3 else "n/a")))
    return out


# --- qft ------------------------------------------------------------------------------------------

SRC_Q0 = "design 3.2 (amps, tower, Bell+QFT circuit, BD5 agree)"
SRC_Q1 = "Thm 13 (adjacent); Thm 4 for any order (*derivation*)"
SRC_Q2 = "design 3.2 general skip criterion (tower_stored, K = 0)"
SRC_Q3 = "design 3.2: MSB-first 2n, LSB-first n+1 (with the terminal)"
SRC_Q4 = "note prop:counts orbit oracle (predict_diag.orbit_counts)"
SRC_Q5 = "Thm 13 needs N = 2^n digits; fewer: growth, documented"


def _qft_order(path):
    inst = m7_lib.read_instance(path)
    return m7_lib.inst_first(inst, "order")[0]


def qft(records):
    import predict_diag as pdg  # read only (design_m7.md 2: the shared hyper interface)
    out = []
    oracle = {}
    growth = {}
    for rec in records:
        key = m7_lib.run_key(rec)
        if rec.get("status") != m7_lib.FINISHED:
            out.append(m7_lib.not_finished("qft", "Q0-Q5", "-", rec))
            continue
        n, p, coeffs = pdg.hyper_instance(rec["instance"])
        N = n // 2
        order = _qft_order(rec["instance"])
        K, q = rec["group"]["k"], rec["group"]["q"]
        out += _checks("qft", "Q0", SRC_Q0, rec, key)
        full = q % p == 0
        for name, b in m7_lib.done_builds(rec):
            bkey = m7_lib.run_key(rec, name)
            if full:
                ok, det = m7_lib.levels_equal([1] * n, b["quasi"])
                out.append(verdict("qft", "Q1", SRC_Q1, "exact", MET if ok else MISSED, bkey, "order %s; %s%s" % (order, det, _fl(rec))))
                pred = pdg.tower_stored(n, coeffs, K)
                ok, det = m7_lib.levels_equal(pred, b["stored"])
                out.append(verdict("qft", "Q2", SRC_Q2, "exact", MET if ok else MISSED, bkey, "order %s; %s%s" % (order, det, _fl(rec))))
                if order in ("msb", "lsb"):
                    want = 2 * N - 1 if order == "msb" else N
                    ok = b["stored_total"] == want
                    out.append(verdict("qft", "Q3", SRC_Q3, "exact", MET if ok else MISSED, bkey,
                                       "%s: want %d got %d%s" % (order, want, b["stored_total"], _fl(rec))))
            else:
                mm = int(round(math.log2(q))) if q > 1 else 0
                gk = (order, "m=%d" % mm if mm <= 3 else "m=N-1", name, _canon(rec))
                growth.setdefault(gk, []).append((N, b["stored_total"], b["quasi_total"]))
            if n <= ORACLE_MAX_N:
                ck = (rec["instance"], K, q)
                if ck not in oracle:
                    oracle[ck] = pdg.orbit_counts(n, p, q, K, coeffs)
                ps, pq = oracle[ck]
                ok1, d1 = m7_lib.levels_equal(pq, b["quasi"])
                ok2, d2 = m7_lib.levels_equal(ps, b["stored"])
                out.append(verdict("qft", "Q4", SRC_Q4, "oracle", MET if ok1 and ok2 else MISSED, bkey,
                                   "quasi %s; stored %s%s" % (d1, d2, _fl(rec))))
    for gk, pts in sorted(growth.items(), key=str):
        pts = sorted(set(pts))
        xs = [p[0] for p in pts]
        f1 = m7_lib.fit_exponential(xs, [p[1] for p in pts])
        f2 = m7_lib.fit_exponential(xs, [p[2] for p in pts])
        out.append(verdict("qft", "Q5", SRC_Q5, "growth", NA, "order %s %s %s %s" % gk,
                           "x = N; " + _fitstr(xs, f1, f2) + "; points " + " ".join("%d:%d/%d" % p for p in pts)))
    return out


# --- sum ------------------------------------------------------------------------------------------

SRC_S0 = "the swap equals the swapped state from amplitudes"
SRC_S1 = "Thm 25 (linear before); note prop:thm25 (iv)"
SRC_S2 = "Thm 25 (>= 2^(n-1)); note prop:thm25 (iii): = 2^(n-1)"
SRC_S3 = "growth after the swap, documented"
SRC_S4 = "*derivation* from note prop:thm25 with lem:split and lem:orbit at every level (brute force n <= 4)"


def _skey(rec, build=None):
    """run_key with n in front: sum has no instance file."""
    return "n=%s %s" % ((rec.get("params") or {}).get("n"), m7_lib.run_key(rec, build))


def sum_(records):
    out = []
    growth = {}
    for rec in records:
        key = _skey(rec)
        if rec.get("status") != m7_lib.FINISHED:
            v = m7_lib.not_finished("sum", "S0-S3", "-", rec)
            v["key"] = key
            out.append(v)
            continue
        n = int(rec["params"]["n"])
        out += _checks("sum", "S0", SRC_S0, rec, key)
        builds = dict(m7_lib.done_builds(rec))
        if "sum" in builds:
            b = builds["sum"]
            ok1, d1 = m7_lib.levels_equal([1] + [2] * n + [1], b["quasi"])
            ok2, d2 = m7_lib.levels_equal([1] * (n + 2), b["stored"])
            out.append(verdict("sum", "S1", SRC_S1, "exact", MET if ok1 and ok2 else MISSED, _skey(rec, "sum"),
                               "n %d quasi %s; stored %s%s" % (n, d1, d2, _fl(rec))))
        for name in ("swapped", "swap_amps"):
            if name not in builds:
                continue
            b = builds[name]
            want = 2 ** (n - 1)
            ok = b["stored"][n] == want and b["quasi"][n] == want
            out.append(verdict("sum", "S2", SRC_S2, "exact", MET if ok else MISSED, _skey(rec, name),
                               "n %d level %d: want %d got stored %d quasi %d%s" % (n, n, want, b["stored"][n], b["quasi"][n], _fl(rec))))
            pq = [1] + [2 ** (i - 1) for i in range(1, n + 1)] + [2 ** n]
            ps = pq[:-1] + [2 ** n - 1]
            ok1, d1 = m7_lib.levels_equal(pq, b["quasi"])
            ok2, d2 = m7_lib.levels_equal(ps, b["stored"])
            out.append(verdict("sum", "S4", SRC_S4, "exact", MET if ok1 and ok2 else MISSED, _skey(rec, name),
                               "n %d totals stored %d (want %d) quasi %d (want %d); quasi %s; stored %s%s" % (
                                   n, b["stored_total"], sum(ps), b["quasi_total"], sum(pq), d1, d2, _fl(rec))))
            if name == "swapped":
                g = rec["group"]
                growth.setdefault(("%d,%d%s" % (g["k"], g["q"], ",x" if g["x"] else ""), _canon(rec)), []).append(
                    (n, b["stored_total"], b["quasi_total"]))
    for gk, pts in sorted(growth.items(), key=str):
        pts = sorted(set(pts))
        xs = [p[0] for p in pts]
        f1 = m7_lib.fit_exponential(xs, [p[1] for p in pts])
        f2 = m7_lib.fit_exponential(xs, [p[2] for p in pts])
        out.append(verdict("sum", "S3", SRC_S3, "growth", NA, "[%s] %s swapped" % gk, "x = n; " + _fitstr(xs, f1, f2) +
                           "; closed form (S4): stored 2^(n+1) - 1, quasi 2^(n+1)"))
    return out


FAMILIES = {
    "css": css,
    "ds": ds,
    "qft": qft,
    "sum": sum_,
}
