#!/usr/bin/env python3
#
# Copyright 2026 System Verification Lab, LIACS, Leiden University
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""
verify_m3_fixtures.py: an independent check of limdd_gen_m3_fixtures.json, the JSON
twin that benchmark/glimdd/gen_m3_fixtures.py writes with --json (export_m3_fixtures.py
in the archive, which takes FRBuilderAlg's answers from glimdd_ref.py).  It imports
neither of them and calls no reduction algorithm: every claim is checked from the
definitions of the note glimdd-fully-reduced.tex, by enumerating the group.  Run by
hand after a regeneration, not by ctest.

Arithmetic is exact: amplitudes in Q(sqrt 2, i) times a power of omega_3, as pairs
of elements of Q(sqrt 2) (the exporter uses another basis and other formulas), and
group elements act through integer exponents f_d(y) mod q.  The only floats are the
arguments that def:order compares, on values that are exact.

  node    The denoted state from the table (def:skip-semantics).  The rows: shape of
          a Howell form (no zero row, increasing pivots, pivots divide q, reduced
          above pivots), never a pivot on the phase; span(rows) = L(v) by enumerating
          every w_q^c D(d) (def:limstab, lem:phases); the Howell property from the
          enumeration: for every column c, the elements vanishing before c = the span
          of the rows with pivot >= c.  R3, no equal edges and R5 of def:fr.  R4: the
          high label is the smallest member, by def:order, of the class Cl(w0, L, w1),
          that class taken from its definition by enumerating the node group (sec:stab).  The state is
          not skippable (sec:orbit), by enumerating the group.  Nodes of a level are
          pairwise inequivalent (thm:canon (c)).  flags: the rule of design 2.5, and
          KT_i implies T_i with T_i by def:tbits from the enumeration.
  state   The root edge denotes the amplitudes, exactly.  The root label is the least
          element of A Stab(lift_S t) (def:snf), enumerated.  stored and quasi by
          prop:counts: orbits of residuals by enumeration, skippable by enumeration,
          never reading the diagram.  dec: at each prefix, zero cofactors, equal
          cofactors (thm:canon (d)), skippable by enumeration, else a node.
  lift    The rows at the level, as for a node, against L(lift_S v) enumerated.
  edge    Input and output denote one state, exactly; the output is the least element
          of its coset (def:snf).
  r4      L* is the least element of the class of the input, the class by definition;
          skip iff t0 = t1 and L* = I.
  mk      The output edge denotes |0>low + |1>high, exactly; its label is the least
          element of its coset; dec from the handles (ME3) and from skippability.

Every record of every kind is checked by default; --frac takes a seeded sample per
kind and per cell, at least one record of each kind in each cell and at least --frac
of each kind overall.  --self-test corrupts records one field at a time and requires
the check of that cell to fail.  --dump writes the canonical text dump that
fixture-check/check_m3_header.c prints from the C header, for cmp.

  python3.11 -B -I benchmark/glimdd/verify_m3_fixtures.py [--json PATH] [--frac F] [--seed S] [--self-test N] [--dump PATH]
"""

import argparse
import copy
import itertools
import json
import math
import os
import random
import sys
import time
from fractions import Fraction as Fr

# one thread for numpy's linear algebra, unless the caller has chosen; these must be set before numpy is imported
os.environ.update({name: os.environ.get(name, "1") for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")})
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402 (after the thread limits)

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_JSON = os.path.join(HERE, "fixtures", "limdd_gen_m3_fixtures.json")
LEAF, ZEROE = -1, -2
ME_ZERO, ME_DEAD_LOW, ME_DEAD_HIGH, ME_EQUAL, ME_SKIP, ME_NODE = range(6)
CHUNK = 1 << 16
TAU = 2 * math.pi

# --- exact numbers: ((a, b), (c, d), t) = (a + b sqrt2 + i (c + d sqrt2)) w_3^t ------------------------------------------

Z2 = (Fr(0), Fr(0))
ZERO = (Z2, Z2, 0)
ONE = ((Fr(1), Fr(0)), Z2, 0)


def s_mul(u, v):
    return (u[0] * v[0] + 2 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def n_is_zero(x):
    return x[0] == Z2 and x[1] == Z2


def n_mul(x, y):
    if n_is_zero(x) or n_is_zero(y):
        return ZERO
    ac, bd = s_mul(x[0], y[0]), s_mul(x[1], y[1])
    ad, bc = s_mul(x[0], y[1]), s_mul(x[1], y[0])
    return ((ac[0] - bd[0], ac[1] - bd[1]), (ad[0] + bc[0], ad[1] + bc[1]), (x[2] + y[2]) % 3)


def n_inv(x):
    """1 / x: the conjugate over the norm, the norm's inverse by sqrt2 -> -sqrt2."""
    re, im = x[0], x[1]
    rr, ii = s_mul(re, re), s_mul(im, im)
    nn = (rr[0] + ii[0], rr[1] + ii[1])
    den = nn[0] * nn[0] - 2 * nn[1] * nn[1]
    ninv = (nn[0] / den, -nn[1] / den)
    return (s_mul(re, ninv), s_mul((-im[0], -im[1]), ninv), (-x[2]) % 3)


def n_abs2(x):
    """|x|^2 in Q(sqrt 2), exact; w_3^t has modulus 1."""
    rr, ii = s_mul(x[0], x[0]), s_mul(x[1], x[1])
    return (rr[0] + ii[0], rr[1] + ii[1])


def n_complex(x):
    s = math.sqrt(2.0)
    v = complex(float(x[0][0]) + float(x[0][1]) * s, float(x[1][0]) + float(x[1][1]) * s)
    if x[2] == 1:
        v *= complex(-0.5, math.sqrt(3.0) / 2)
    elif x[2] == 2:
        v *= complex(-0.5, -math.sqrt(3.0) / 2)
    return v


def from_row(r):
    a, b, c, d, den, t = r
    return ((Fr(a, den), Fr(b, den)), (Fr(c, den), Fr(d, den)), t % 3)


H = Fr(1, 2)
_W8 = [ONE, ((Fr(0), H), (Fr(0), H), 0), (Z2, (Fr(1), Fr(0)), 0), ((Fr(0), -H), (Fr(0), H), 0),
       ((Fr(-1), Fr(0)), Z2, 0), ((Fr(0), -H), (Fr(0), -H), 0), (Z2, (Fr(-1), Fr(0)), 0), ((Fr(0), H), (Fr(0), -H), 0)]


def omega(q, j):
    """w_q^j for q | 8 or q = 3."""
    if q == 3:
        return ((Fr(1), Fr(0)), Z2, j % 3)
    return _W8[(j % q) * (8 // q)]


def s_sign(u):
    """The exact sign of u[0] + u[1] sqrt 2: compare squares when the two parts pull apart."""
    a, b = u
    if a == 0 and b == 0:
        return 0
    if a >= 0 and b >= 0:
        return 1
    if a <= 0 and b <= 0:
        return -1
    if a > 0:
        return 1 if a * a > 2 * b * b else -1
    return 1 if 2 * b * b > a * a else -1


def least_arg(cands, q):
    """The candidate of least argument in [0, 2 pi) (def:order). With q | 8 all lie in Q(sqrt 2, i): a candidate of the
    coset of <w_q> has its argument in [0, 2 pi / q) iff, in exact signs, it lies in that sector, so no double is read.
    q = 3 compares doubles: its values are products of small ones, far from any boundary but the exact arg = 0."""
    if q == 3:
        def key(x):
            if x[2] == 0 and x[1] == Z2 and s_sign(x[0]) > 0:
                return 0.0
            z = n_complex(x)
            angle = math.atan2(z.imag, z.real) % TAU
            return angle if angle <= TAU - 1e-9 else 0.0
        return min(cands, key=key)
    if q == 1:
        return cands[0]

    def below_first_boundary(x):                     # im >= 0, re > 0 side: arg in [0, 2 pi / q)
        re, im = s_sign(x[0]), s_sign(x[1])
        if q == 2:                                   # [0, pi)
            return im > 0 or (im == 0 and re > 0)
        if q == 4:                                   # [0, pi / 2)
            return re > 0 and im >= 0
        # q = 8: [0, pi / 4): re > im >= 0
        d = s_sign((x[0][0] - x[1][0], x[0][1] - x[1][1]))
        return re > 0 and im >= 0 and d > 0
    hits = [c for c in cands if below_first_boundary(c)]
    assert len(set(hits)) == 1, "a coset of <w_q> meets the sector once"
    return hits[0]


# --- the group: order (15), f_d, enumeration ---------------------------------------------------------------------------

class Group:
    _known = {}

    @classmethod
    def of(cls, m, k, q):
        found = cls._known.get((m, k, q))
        if found is None:
            found = cls._known[(m, k, q)] = cls(m, k, q)
        return found

    def __init__(self, m, k, q):
        self.m, self.k, self.q, self.N = m, k, q, 1 << m
        self.sets = []
        for arity in range(min(k + 1, m), 0, -1):
            self.sets.extend(itertools.combinations(range(m), arity))
        self.M = len(self.sets)
        self.arity = [len(s) for s in self.sets]
        self.mask = [sum(1 << (m - 1 - qubit) for qubit in s) for s in self.sets]
        self.inc = np.array([[1 if (y & mk) == mk else 0 for mk in self.mask] for y in range(self.N)], dtype=np.int32).reshape(self.N, self.M)
        self.size = q ** self.M
        self.pw = np.array([q ** (self.M - 1 - j) for j in range(self.M)], dtype=np.int64)     # digit 0 most significant

    def digits(self):
        """All d in Z_q^M, in lexicographic order, digit 0 first (def:order), in chunks."""
        if self.M == 0:
            yield np.zeros((1, 0), dtype=np.int32)
            return
        for s in range(0, self.size, CHUNK):
            idx = np.arange(s, min(self.size, s + CHUNK), dtype=np.int64)
            D = np.zeros((len(idx), self.M), dtype=np.int32)
            for j in range(self.M):
                D[:, j] = (idx // self.pw[j]) % self.q
            yield D

    def fd(self, d, y):
        return int(sum(int(d[j]) for j in range(self.M) if (y & self.mask[j]) == self.mask[j]))


def apply_label(G, d, lam, vec):
    out = []
    for y, a in enumerate(vec):
        out.append(ZERO if n_is_zero(a) else n_mul(n_mul(lam, omega(G.q, G.fd(d, y) % G.q)), a))
    return out


def support(vec):
    return tuple(y for y, a in enumerate(vec) if not n_is_zero(a))


_STAB = {}


def stab_elements(G, supp):
    """L(v) of a state with this support, the rows [d..., c] of every w_q^c D(d) with w_q^c D(d) v = v: the condition at y
    is w_q^(c + f_d(y)) = 1, so f_d is constant on the support and c = -f_d (def:limstab, lem:phases). By enumeration."""
    key = (G.m, G.k, G.q, supp)
    if key in _STAB:
        return _STAB[key]
    S = G.inc[list(supp)]
    out = []
    for D in G.digits():
        f = (D @ S.T) % G.q
        ok = (f == f[:, :1]).all(axis=1)
        if ok.any():
            out.append(np.column_stack([D[ok], (-f[ok, 0]) % G.q]).astype(np.uint8))
    res = np.concatenate(out, axis=0)
    _STAB[key] = res
    return res


def encode(rows, q):
    """Rows as integers, column 0 most significant."""
    rows = np.asarray(rows, dtype=np.int64)
    c = np.zeros(rows.shape[0], dtype=np.int64)
    for j in range(rows.shape[1]):
        c = c * q + rows[:, j]
    return c


def span_codes(rows, q, ncols):
    """Sorted codes of the Z_q-span of the rows."""
    pw = np.array([q ** (ncols - 1 - j) for j in range(ncols)], dtype=np.int64)
    S = np.zeros(1, dtype=np.int64)                 # codes: adding two elements is done on their digits
    for row in rows:
        row = np.array(row, dtype=np.int64)
        g = q
        for v in row:
            g = math.gcd(g, int(v))
        order = q // g
        if order == 1:
            continue
        V = np.zeros((len(S), ncols), dtype=np.uint8)
        t = S.copy()
        for j in range(ncols - 1, -1, -1):
            V[:, j] = t % q
            t //= q
        parts = []
        for a in range(order):
            add = ((a * row) % q).astype(np.uint8)
            parts.append((((V + add) % q).astype(np.int64)) @ pw)
        S = np.unique(np.concatenate(parts))
    return S


_FORM = {}


def check_store(G, rows, supp, bad, what):
    """rows must be THE Howell form of L(v)."""
    q, M = G.q, G.M
    ncols = M + 1
    key = (G.m, G.k, G.q, supp, tuple(tuple(r) for r in rows))
    if key in _FORM:
        if _FORM[key]:
            bad.append("%s: %s" % (what, _FORM[key]))
        return
    msg = store_problem(G, rows, supp, q, M, ncols)
    _FORM[key] = msg
    if msg:
        bad.append("%s: %s" % (what, msg))


def store_problem(G, rows, supp, q, M, ncols):
    piv = []
    for r in rows:
        if len(r) != ncols or any(not 0 <= v < q for v in r):
            return "a row has the wrong shape"
        nz = [j for j, v in enumerate(r) if v]
        if not nz:
            return "a zero row"
        piv.append(nz[0])
    if any(b <= a for a, b in zip(piv, piv[1:])):
        return "pivots do not increase"
    for i, p in enumerate(piv):
        if p == M:
            return "a pivot on the phase"
        if q % rows[i][p]:
            return "a pivot does not divide q"
        for h in range(i):
            if not 0 <= rows[h][p] < rows[i][p]:
                return "not reduced above a pivot"
    L = stab_elements(G, supp)
    codes = np.sort(encode(L, q))
    if not np.array_equal(span_codes(rows, q, ncols), codes):
        return "span(rows) != L(v) by enumeration"
    for c in range(ncols):
        sub = np.sort(encode(L[(L[:, :c] == 0).all(axis=1)], q)) if c else codes
        low = [r for r, p in zip(rows, piv) if p >= c]
        if not np.array_equal(span_codes(low, q, ncols), sub):
            return "the Howell property fails at column %d" % c
    return None


_SKIP = {}


def skip_by_enum(G, v):
    """Def of sec:orbit: v = mu D(e) (|+> (x) w) for some LIM: ratio of the two halves = w_q^(f_e(1y) - f_e(0y)), all e."""
    key = (G.m, G.k, G.q, tuple(v))
    if key in _SKIP:
        return _SKIP[key]
    res = _skip_by_enum(G, v)
    _SKIP[key] = res
    return res


def root_exponent(q, x):
    """j with x = w_q^j, or None."""
    for j in range(q):
        if omega(q, j) == x:
            return j
    return None


def _skip_by_enum(G, v):
    half = G.N // 2
    q = G.q
    s0, s1 = support(v[:half]), support(v[half:])
    if s0 != s1 or not s0:
        return False
    E = []
    for y in s0:
        j = root_exponent(q, n_mul(v[half + y], n_inv(v[y])))
        if j is None:
            return False
        E.append(j)
    E = np.array(E, dtype=np.int32)
    lo = G.inc[list(s0)]
    hi = G.inc[[half + y for y in s0]]
    for D in G.digits():
        if ((((D @ (hi - lo).T) - E) % q) == 0).all(axis=1).any():
            return True
    return False


def same_orbit(G, a, b):
    """b = mu D(e) a for a LIM: by enumerating e."""
    sa, sb = support(a), support(b)
    if sa != sb or not sa:
        return False
    q = G.q
    y0 = sa[0]
    r0 = n_mul(b[y0], n_inv(a[y0]))
    r0i = n_inv(r0)
    E = []
    for y in sa:
        j = root_exponent(q, n_mul(n_mul(b[y], n_inv(a[y])), r0i))
        if j is None:
            return False
        E.append(j)
    E = np.array(E, dtype=np.int32)
    S = G.inc[list(sa)]
    for D in G.digits():
        f = D @ S.T
        if (((f - f[:, :1] - E) % q) == 0).all(axis=1).any():
            return True
    return False


def class_min(Gc, Gn, w0, w1, d1, lam1):
    """The smallest member of the class Cl(w0, lam1 D(d1), w1), taken from its definition (sec:stab): every LIM A = mu D(e) of the node group with
    A(|0>w0 + |1>L w1) = |0>w0 + |1>L'w1. On the low half mu w_q^(f_e(0y)) = 1 on supp w0. On the high half, on supp w1,
    lam' w_q^(f_d'(y)) = lam1 w_q^(P(y)), P = f_e(1y) + f_d1(y) + (the low half's c). Returns (digits, scalar)."""
    q = Gc.q
    half = Gc.N
    s0, s1 = support(w0), support(w1)
    assert s0 and s1
    low = Gn.inc[list(s0)]
    high = Gn.inc[[half + y for y in s1]]
    base = (Gc.inc[list(s1)] @ np.array(d1, dtype=np.int32).reshape(Gc.M)) if Gc.M else np.zeros(len(s1), dtype=np.int32)
    pw = np.array([q ** i for i in range(len(s1))], dtype=np.int64)
    keys = []
    for E in Gn.digits():
        f0 = (E @ low.T) % q
        ok = (f0 == f0[:, :1]).all(axis=1)
        if not ok.any():
            continue
        P = (E[ok] @ high.T + base - f0[ok, :1]) % q
        off = P[:, 0].astype(np.int64)
        code = ((P - P[:, :1]) % q).astype(np.int64) @ pw
        keys.append(np.unique(code * q + off))
    keys = np.unique(np.concatenate(keys))
    codes = np.unique(keys // q)
    S = Gc.inc[list(s1)]
    for D in Gc.digits():
        f = (D @ S.T) % q
        code = ((f - f[:, :1]) % q).astype(np.int64) @ pw
        hit = np.isin(code, codes)
        if hit.any():
            i = int(np.argmax(hit))
            offs = [int(k % q) for k in keys[keys // q == code[i]]]
            cands = [n_mul(lam1, omega(q, o - int(f[i, 0]))) for o in offs]
            assert len({n_abs2(c) for c in cands}) == 1, "scalars of one modulus (the group is unitary)"
            return [int(v) for v in D[i]], least_arg(cands, q)
    raise AssertionError("an empty class")


def coset_is_min(G, d, supp):
    """d is least among the group parts of D(d) L, L = L(v) with this support (def:snf, lem:normal (iii))."""
    L = stab_elements(G, supp)[:, :G.M].astype(np.int64)
    if G.M == 0:
        return True
    q = G.q
    t = encode((L + np.array(d, dtype=np.int64)) % q, q)
    m = int(t.min())
    return m == int(encode(np.array([d], dtype=np.int64), q)[0])


# --- one cell ---------------------------------------------------------------------------------------------------------

class Ctx:
    def __init__(self, J, ci, cell=None, nodes=None):
        self.J = J
        c = cell or J["cell"][ci]
        self.ci = ci
        self.c = c
        self.n, self.k, self.q = c["n"], c["k"], c["q"]
        self.W = J["_w"]
        self.nodes = nodes if nodes is not None else J["node"][c["node"]:c["node"] + c["nnode"]]
        self._v = {LEAF: [ONE]}

    def group_on(self, m):
        return Group.of(m, self.k, self.q)

    def level_of(self, t):
        return self.nodes[t]["var"] if t != LEAF else self.n

    def state(self, t):
        """def:skip-semantics, from the table alone."""
        if t in self._v:
            return self._v[t]
        r = self.nodes[t]
        m = self.n - r["var"]
        half = 1 << (m - 1)
        lo = [ZERO] * half if r["low"] == ZEROE else self.lifted(r["low"], r["var"] + 1)
        if r["high"] == ZEROE:
            hi = [ZERO] * half
        else:
            hi = apply_label(self.group_on(m - 1), r["high_d"], self.W[r["high_w"]], self.lifted(r["high"], r["var"] + 1))
        self._v[t] = lo + hi
        return self._v[t]

    def lifted(self, t, level):
        return list(self.state(t)) * (1 << (self.level_of(t) - level))

    def edge_amps(self, t, d, w, level):
        return apply_label(self.group_on(self.n - level), d, w, self.lifted(t, level))

    def tbit(self, t, i):
        return i > self.k or t == LEAF or bool((self.nodes[t]["flags"] >> i) & 1)


def check_node(C, t, bad):
    n, k, q = C.n, C.k, C.q
    r = C.nodes[t]
    var = r["var"]
    tag = "cell %d node %d" % (C.ci, t)
    m = n - var
    G = C.group_on(m)
    v = C.state(t)
    supp = support(v)
    if not supp:
        bad.append(tag + ": the zero state")
        return
    check_store(G, r["rows"], supp, bad, tag)
    low, high = r["low"], r["high"]
    # R3, equal edges, children below the node
    for u in (low, high):
        if u != ZEROE and C.level_of(u) <= var:
            bad.append(tag + ": a child at or above the node")
    if low == ZEROE and (high == ZEROE or r["high_w"] != 1 or any(r["high_d"])):
        bad.append(tag + ": R3 with a zero low edge")
    if high == ZEROE and (r["high_w"] != 0 or any(r["high_d"])):
        bad.append(tag + ": data on a zero high edge")
    if high != ZEROE and low != ZEROE and low == high and r["high_w"] == 1 and not any(r["high_d"]):
        bad.append(tag + ": two equal edges")
    if skip_by_enum(G, v):
        bad.append(tag + ": a stored node is skippable")
    # R4
    if low != ZEROE and high != ZEROE:
        Gc, lam = C.group_on(m - 1), C.W[r["high_w"]]
        dstar, best = class_min(Gc, G, C.lifted(low, var + 1), C.lifted(high, var + 1), r["high_d"], lam)
        if dstar != list(r["high_d"]) or best != lam:
            bad.append(tag + ": R4: the class minimum is %s, %s" % (dstar, n_complex(best)))
    # flags: the rule of design 2.5, and KT_i => T_i by def:tbits
    rho = 1 << (k + 1)
    if q == 1:
        want = (rho - 1) | rho
    elif low == ZEROE or high == ZEROE:
        want = rho
    else:
        want = rho
        for i in range(k + 1):
            if (C.tbit(low, i) and C.tbit(high, i + 1)) or (C.tbit(high, i) and C.tbit(low, i + 1)):
                want |= 1 << i
    if r["flags"] != want:
        bad.append(tag + ": flags %d, the rule gives %d" % (r["flags"], want))
    L = stab_elements(G, supp)
    for i in range(k + 1):
        if (r["flags"] >> i) & 1:
            ar = np.array(G.arity, dtype=np.int32).reshape(G.M)
            # L cap D_{k-i}: digits only on sets of at most k+1-i qubits
            big = (L[:, :G.M][:, ar > k + 1 - i] != 0).any(axis=1) if G.M else np.zeros(len(L), dtype=bool)
            if int((~big).sum()) != 1:
                bad.append(tag + ": KT_%d set, T_%d false" % (i, i))


def check_table(C, bad):
    """R5, and thm:canon (c): the nodes of one level are pairwise inequivalent."""
    seen = {}
    for t, r in enumerate(C.nodes):
        key = (r["var"], r["low"], r["high"], tuple(r["high_d"]), r["high_w"])
        if key in seen:
            bad.append("cell %d: nodes %d and %d have one key (R5)" % (C.ci, seen[key], t))
        seen[key] = t
    by = {}
    for t, r in enumerate(C.nodes):
        by.setdefault(r["var"], []).append(t)
    for var, ts in by.items():
        G = C.group_on(C.n - var)
        for a, b in itertools.combinations(ts, 2):
            if same_orbit(G, C.state(a), C.state(b)):
                bad.append("cell %d: nodes %d and %d are equivalent" % (C.ci, a, b))


def expected_dec(G, r):
    half = len(r) // 2
    r0, r1 = r[:half], r[half:]
    z0, z1 = not support(r0), not support(r1)
    if z0 and z1:
        return ME_ZERO
    if z0:
        return ME_DEAD_LOW
    if z1:
        return ME_DEAD_HIGH
    if r0 == r1:
        return ME_EQUAL
    return ME_SKIP if skip_by_enum(G, r) else ME_NODE


def check_state(C, r, si, bad):
    n, k, q = C.n, C.k, C.q
    tag = "cell %d state %d" % (C.ci, si)
    amps = [C.W[a] for a in r["amps"]]
    G = C.group_on(n)
    root = r["root"]
    if len(amps) != 1 << n:
        bad.append(tag + ": amplitudes")
        return
    y0 = next((y for y, a in enumerate(amps) if not n_is_zero(a)), -1)
    if root == ZEROE:
        if y0 >= 0 or any(r["root_d"]) or any(r["stored"]) or any(r["quasi"]):
            bad.append(tag + ": a zero root")
    else:
        if y0 < 0:
            bad.append(tag + ": a live root for the zero state")
            return
        lam = n_mul(amps[y0], omega(q, r["root_j"]))
        if C.edge_amps(root, r["root_d"], lam, 0) != amps:
            bad.append(tag + ": the root edge does not denote the amplitudes")
        if not coset_is_min(G, r["root_d"], support(C.lifted(root, 0))):
            bad.append(tag + ": the root label is not the coset minimum")
    # prop:counts, the diagram not read
    for i in range(n):
        Gi = C.group_on(n - i)
        Nr = 1 << (n - i)
        reps = []
        for y in range(1 << i):
            res = amps[y * Nr:(y + 1) * Nr]
            if not support(res):
                continue
            if not any(same_orbit(Gi, u, res) for u in reps):
                reps.append(res)
        if r["quasi"][i] != len(reps):
            bad.append(tag + ": quasi(%d) = %d, the orbits are %d" % (i, r["quasi"][i], len(reps)))
        ns = sum(1 for u in reps if not skip_by_enum(Gi, u))
        if r["stored"][i] != ns:
            bad.append(tag + ": stored(%d) = %d, non-skippable orbits %d" % (i, r["stored"][i], ns))
        for y in range(1 << i):
            want = expected_dec(Gi, amps[y * Nr:(y + 1) * Nr])
            if r["dec"][(1 << i) - 1 + y] != want:
                bad.append(tag + ": dec at level %d prefix %d is %d, by definition %d" % (i, y, r["dec"][(1 << i) - 1 + y], want))


def check_lift_record(C, r, li, bad):
    t, level = r["node"], r["level"]
    tag = "cell %d lift %d" % (C.ci, li)
    if not 0 <= level < C.level_of(t):
        bad.append(tag + ": level")
        return
    check_store(C.group_on(C.n - level), r["rows"], support(C.lifted(t, level)), bad, tag)


def check_edge(C, r, ei, bad):
    t, level, q = r["target"], r["level"], C.q
    tag = "cell %d edge %d" % (C.ci, ei)
    G = C.group_on(C.n - level)
    w = C.W[r["w"]]
    a = C.edge_amps(t, r["d"], w, level)
    b = C.edge_amps(t, r["min"], n_mul(w, omega(q, r["j"])), level)
    if a != b:
        bad.append(tag + ": input and output denote different states")
    if not coset_is_min(G, r["min"], support(C.lifted(t, level))):
        bad.append(tag + ": not the coset minimum")


def check_r4(C, r, ri, bad):
    var, t0, t1, q = r["var"], r["t0"], r["t1"], C.q
    tag = "cell %d r4 %d" % (C.ci, ri)
    lv = var + 1
    m = C.n - lv
    Gc, Gn = C.group_on(m), C.group_on(m + 1)
    w = C.W[r["w"]]
    dstar, best = class_min(Gc, Gn, C.lifted(t0, lv), C.lifted(t1, lv), r["b"], w)
    want = n_mul(w, omega(q, r["j"]))
    if dstar != list(r["star"]) or best != want:
        bad.append(tag + ": the class minimum is %s" % dstar)
    sk = t0 == t1 and not any(r["star"]) and want == ONE
    if bool(r["skip"]) != sk:
        bad.append(tag + ": skip")


def check_mk(C, r, mi, bad):
    var, q = r["var"], C.q
    tag = "cell %d mk %d" % (C.ci, mi)
    lv = var + 1
    half = 1 << (C.n - lv)
    lo = [ZERO] * half if r["low"] == ZEROE else C.edge_amps(r["low"], r["low_d"], C.W[r["low_w"]], lv)
    hi = [ZERO] * half if r["high"] == ZEROE else C.edge_amps(r["high"], r["high_d"], C.W[r["high_w"]], lv)
    s = lo + hi
    G = C.group_on(C.n - var)
    if r["root"] == ZEROE:
        if support(s):
            bad.append(tag + ": a zero root")
        return
    if C.edge_amps(r["root"], r["root_d"], C.W[r["root_w"]], var) != s:
        bad.append(tag + ": the output does not denote |0>low + |1>high")
    if not coset_is_min(G, r["root_d"], support(C.lifted(r["root"], var))):
        bad.append(tag + ": not the coset minimum")
    z0, z1 = r["low"] == ZEROE, r["high"] == ZEROE
    if z0 and z1:
        want = ME_ZERO
    elif z0:
        want = ME_DEAD_LOW
    elif z1:
        want = ME_DEAD_HIGH
    elif r["low"] == r["high"] and r["low_d"] == r["high_d"] and r["low_w"] == r["high_w"]:
        want = ME_EQUAL
    else:
        want = ME_SKIP if skip_by_enum(G, s) else ME_NODE
    if r["dec"] != want:
        bad.append(tag + ": dec %d, by definition %d" % (r["dec"], want))


KINDS = ("state", "node", "lift", "edge", "r4", "mk")


def check_cell(J, ci, sel=None, cell=None, recs=None):
    """Check the chosen records of a cell. recs overrides the record lists (the self-test); sel: kind -> indices in the cell.
    A record that makes a check crash has failed it."""
    c = cell or J["cell"][ci]
    get = lambda kind: (recs[kind] if recs and kind in recs else J[kind][c[kind]:c[kind] + c["n" + kind]])
    C = Ctx(J, ci, c, get("node"))
    bad = []
    done = {}
    for kind, fn in (("state", check_state), ("node", None), ("lift", check_lift_record), ("edge", check_edge), ("r4", check_r4), ("mk", check_mk)):
        rs = get(kind)
        idx = range(len(rs)) if sel is None else sel[kind]
        done[kind] = len(idx)
        for i in idx:
            try:
                if kind == "node":
                    check_node(C, i, bad)
                else:
                    fn(C, rs[i], i, bad)
            except Exception as ex:
                bad.append("cell %d %s %d: the check stopped: %s: %s" % (ci, kind, i, type(ex).__name__, ex))
    try:
        check_table(C, bad)
        check_reach(C, get("state"), get("mk"), bad)
    except Exception as ex:
        bad.append("cell %d: the table check stopped: %s: %s" % (ci, type(ex).__name__, ex))
    return bad, done


def check_reach(C, states, mks, bad):
    """Children before parents; every node reached from a state's or mk's root (the cell is one table with nothing else in it)."""
    seen = set()

    def walk(t):
        if t < 0 or t in seen:
            return
        seen.add(t)
        for u in (C.nodes[t]["low"], C.nodes[t]["high"]):
            if u >= t:
                bad.append("cell %d node %d: a child at %d, not before it" % (C.ci, t, u))
            else:
                walk(u)
    for r in states:
        walk(r["root"])
    for r in mks:
        walk(r["root"])
    if len(seen) != len(C.nodes):
        bad.append("cell %d: %d nodes, %d reached" % (C.ci, len(C.nodes), len(seen)))


def grid():
    """design_verification.md 2.1, as design_m3.md 11 reads it."""
    cells = {(n, k, q) for n in (1, 2, 3, 4) for k in range(n + 1) for q in (1, 2)}
    cells |= {(n, k, 4) for n in (1, 2, 3, 4) for k in (0, 1)}
    cells |= {(n, k, q) for n in (1, 2, 3) for k in (0, 1, 2) for q in (3, 8)}
    return cells


def check_global(J, bad):
    """The grid is covered; the ranges are consecutive; the weight table is in lowest terms."""
    have = [(c["n"], c["k"], c["q"]) for c in J["cell"]]
    if set(have) != grid() or len(have) != len(grid()):
        bad.append("the cells are not the gate's grid: %s" % sorted(set(have) ^ grid()))
    for kind in KINDS:
        at = 0
        for c in J["cell"]:
            if c[kind] != at:
                bad.append("%s ranges are not consecutive" % kind)
            at += c["n" + kind]
        if at != len(J[kind]):
            bad.append("%s ranges do not cover the records" % kind)
    for c in J["cell"]:
        if c["nstate"] == 0:
            bad.append("a cell without a state: %s" % c)
    if from_row(J["w"][0]) != ZERO or from_row(J["w"][1]) != ONE:
        bad.append("weight 0 and weight 1")
    for i, r in enumerate(J["w"]):
        g = r[4]
        for v in r[:4]:
            g = math.gcd(g, abs(v))
        if r[4] <= 0 or g != 1:
            bad.append("weight %d is not in lowest terms" % i)
    if len({tuple(r) for r in J["w"]}) != len(J["w"]):
        bad.append("a repeated weight")


# --- the dump shared with check_m3_header.c ---------------------------------------------------------------------------

def line(f, tag, *vals):
    parts = [tag]
    for v in vals:
        if isinstance(v, (list, tuple)):
            parts.append("[" + " ".join(str(a) for a in v) + "]")
        else:
            parts.append(str(v))
    f.write(" ".join(parts) + "\n")


def flat(rows):
    return [v for r in rows for v in r]


def dump(J, path):
    with open(path, "w") as f:
        for name in J["family"]:
            line(f, "family", name)
        for r in J["w"]:
            line(f, "w", *r)
        for c in J["cell"]:
            line(f, "cell", c["n"], c["k"], c["q"], c["state"], c["nstate"], c["node"], c["nnode"], c["lift"], c["nlift"],
                 c["edge"], c["nedge"], c["r4"], c["nr4"], c["mk"], c["nmk"])
        fam = {name: i for i, name in enumerate(J["family"])}
        for r in J["state"]:
            line(f, "state", fam[r["family"]], r["root_j"], r["root"], r["stored"], r["quasi"], r["amps"], r["root_d"], r["dec"])
        for r in J["node"]:
            line(f, "node", r["var"], r["flags"], len(r["rows"]), r["low"], r["high"], r["high_w"], r["high_d"], flat(r["rows"]))
        for r in J["lift"]:
            line(f, "lift", r["node"], r["level"], len(r["rows"]), flat(r["rows"]))
        for r in J["edge"]:
            line(f, "edge", r["target"], r["level"], r["j"], r["w"], r["d"], r["min"])
        for r in J["r4"]:
            line(f, "r4", r["var"], r["j"], r["skip"], r["exact"], r["t0"], r["t1"], r["w"], r["b"], r["star"])
        for r in J["mk"]:
            line(f, "mk", r["var"], r["dec"], r["low"], r["high"], r["root"], r["low_w"], r["high_w"], r["root_w"],
                 r["low_d"], r["high_d"], r["root_d"])


# --- self-test: every corruption must fail ------------------------------------------------------------------------------

def corruptions(J, c, recs, rng):
    """(description, mutated recs) for one cell: one field of one record at a time."""
    q = c["q"]
    out = []

    def clone():
        return {k: copy.deepcopy(v) for k, v in recs.items()}

    def pick(kind, pred=lambda r: True):
        idx = [i for i, r in enumerate(recs[kind]) if pred(r)]
        return rng.choice(idx) if idx else None

    def add(desc, kind, pred, fn):
        i = pick(kind, pred)
        if i is None:
            return
        R = clone()
        if fn(R[kind][i]) is not False:
            out.append(("%s #%d %s" % (kind, i, desc), R))

    def bump(lst, j):
        lst[j] = (lst[j] + 1) % q

    live = lambda r: r["root"] != ZEROE
    if q > 1:
        add("root digit +1", "state", lambda r: live(r) and r["root_d"], lambda r: bump(r["root_d"], rng.randrange(len(r["root_d"]))))
        add("root_j +1", "state", live, lambda r: r.__setitem__("root_j", (r["root_j"] + 1) % q))
        add("a store row entry +1", "node", lambda r: r["rows"], lambda r: bump(r["rows"][0], rng.randrange(len(r["rows"][0]))))
        add("a store row dropped", "node", lambda r: r["rows"], lambda r: r["rows"].pop())
        add("store rows reversed", "node", lambda r: len(r["rows"]) > 1, lambda r: r["rows"].reverse())
        add("a row added to another", "node", lambda r: len(r["rows"]) > 1,
            lambda r: r["rows"].__setitem__(0, [(a + b) % q for a, b in zip(r["rows"][0], r["rows"][1])]))
        add("a row added to a trivial store", "node", lambda r: not r["rows"], lambda r: r["rows"].append([1] + [0] * C_M(c, r["var"])))
        add("high digit +1", "node", lambda r: r["high"] != ZEROE and r["high_d"], lambda r: bump(r["high_d"], rng.randrange(len(r["high_d"]))))
        add("lift row entry +1", "lift", lambda r: r["rows"], lambda r: bump(r["rows"][0], rng.randrange(len(r["rows"][0]))))
        add("lift row dropped", "lift", lambda r: r["rows"], lambda r: r["rows"].pop())
        add("edge min digit +1", "edge", lambda r: r["min"], lambda r: bump(r["min"], rng.randrange(len(r["min"]))))
        add("edge j +1", "edge", lambda r: True, lambda r: r.__setitem__("j", (r["j"] + 1) % q))
        add("r4 star digit +1", "r4", lambda r: r["star"], lambda r: bump(r["star"], rng.randrange(len(r["star"]))))
        add("r4 j +1", "r4", lambda r: True, lambda r: r.__setitem__("j", (r["j"] + 1) % q))
        add("mk root digit +1", "mk", lambda r: r["root_d"], lambda r: bump(r["root_d"], rng.randrange(len(r["root_d"]))))
    add("stored(i) +1", "state", lambda r: True, lambda r: bump_any(r["stored"], rng))
    add("quasi(i) +1", "state", lambda r: True, lambda r: bump_any(r["quasi"], rng))
    add("a decision changed", "state", lambda r: True, lambda r: change_dec(r["dec"], rng))
    add("a decision SKIP read as NODE", "state", lambda r: ME_SKIP in r["dec"], lambda r: r["dec"].__setitem__(r["dec"].index(ME_SKIP), ME_NODE))
    add("a decision NODE read as SKIP", "state", lambda r: ME_NODE in r["dec"], lambda r: r["dec"].__setitem__(r["dec"].index(ME_NODE), ME_SKIP))
    add("two amplitudes swapped", "state", lambda r: len(set(r["amps"])) > 1, lambda r: swap_amps(r["amps"]))
    add("flags: a bit flipped", "node", lambda r: True, lambda r: r.__setitem__("flags", r["flags"] ^ (1 << rng.randrange(c["k"] + 2))))
    add("high scalar replaced", "node", lambda r: r["high"] != ZEROE, lambda r: r.__setitem__("high_w", other_w(J, r["high_w"], q)))
    add("edges swapped", "node", lambda r: r["low"] != r["high"] and r["low"] != ZEROE and r["high"] != ZEROE, swap_edges)
    add("r4 skip flipped", "r4", lambda r: True, lambda r: r.__setitem__("skip", 1 - r["skip"]))
    add("mk dec changed", "mk", lambda r: True, lambda r: r.__setitem__("dec", (r["dec"] + 1) % 6))
    add("mk root scalar replaced", "mk", lambda r: True, lambda r: r.__setitem__("root_w", other_w(J, r["root_w"], q)))
    return out


def C_M(c, var):
    return len([a for ar in range(min(c["k"] + 1, c["n"] - var), 0, -1) for a in itertools.combinations(range(c["n"] - var), ar)])


def bump_any(lst, rng):
    lst[rng.randrange(len(lst))] += 1


def change_dec(lst, rng):
    j = rng.randrange(len(lst))
    lst[j] = (lst[j] + 1 + rng.randrange(5)) % 6


def swap_amps(lst):
    for j in range(1, len(lst)):
        if lst[j] != lst[0]:
            lst[0], lst[j] = lst[j], lst[0]
            return


def swap_edges(r):
    r["low"], r["high"] = r["high"], r["low"]


def other_w(J, w, q):
    """A value other than w, nonzero, whatever the cell (q = 3 accepts all; q | 8 only t = 0)."""
    for i, row in enumerate(J["w"]):
        if i != w and i > 0 and (q == 3 or row[5] == 0):
            return i
    return w


def self_test(J, cells, rng, per_cell, log):
    total = caught = 0
    missed = []
    t0 = time.time()
    for ci in cells:
        c = J["cell"][ci]
        recs = {k: J[k][c[k]:c[k] + c["n" + k]] for k in KINDS}
        cs = corruptions(J, c, recs, rng)
        rng.shuffle(cs)
        for desc, R in cs[:per_cell]:
            total += 1
            _FORM.clear()
            bad, _ = check_cell(J, ci, None, c, R)
            if bad:
                caught += 1
            else:
                missed.append("cell %d (n=%d k=%d q=%d): %s" % (ci, c["n"], c["k"], c["q"], desc))
    log("self-test: %d corruptions on %d cells, %d caught, %d missed [%.0fs]" % (total, len(cells), caught, total - caught, time.time() - t0))
    for m in missed:
        log("  MISSED " + m)
    return not missed


# --- main --------------------------------------------------------------------------------------------------------------

def sample(J, frac, seed):
    """Per cell and kind: at least one record, and at least frac of the kind overall."""
    rng = random.Random(seed)
    sel = []
    for ci, c in enumerate(J["cell"]):
        s = {}
        for kind in KINDS:
            m = c["n" + kind]
            take = 0 if m == 0 else max(1, math.ceil(frac * m))
            s[kind] = sorted(rng.sample(range(m), take)) if frac < 1.0 else list(range(m))
        sel.append(s)
    return sel


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--json", default=DEFAULT_JSON)
    ap.add_argument("--frac", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=20261106)
    ap.add_argument("--self-test", type=int, default=0, help="corruptions per cell, on every cell of group size up to --self-test-max")
    ap.add_argument("--self-test-max", type=int, default=1 << 15)
    ap.add_argument("--dump", default="")
    ap.add_argument("--no-check", action="store_true", help="only the dump, or only the self-test")
    args = ap.parse_args()

    def log(s):
        print(s, flush=True)

    with open(args.json) as f:
        J = json.load(f)
    J["_w"] = [from_row(r) for r in J["w"]]
    if args.dump:
        dump(J, args.dump)
        log("dumped %s" % args.dump)
    ok = True
    log("fixtures %s: ref sha256 %s, seed %s" % (args.json, J["meta"]["ref_sha256"], J["meta"]["seed"]))
    gbad = []
    check_global(J, gbad)
    log("global: %s" % ("the 54 cells of the grid, consecutive ranges, weights in lowest terms" if not gbad else gbad))
    ok = ok and not gbad
    if not args.no_check:
        t00 = time.time()
        sel = sample(J, args.frac, args.seed)
        tot = {k: 0 for k in KINDS}
        nbad = 0
        for ci, c in enumerate(J["cell"]):
            t0 = time.time()
            bad, done = check_cell(J, ci, sel[ci])
            for k in KINDS:
                tot[k] += done[k]
            nbad += len(bad)
            hist = [0] * 6
            for r in J["state"][c["state"]:c["state"] + c["nstate"]]:
                for d in r["dec"]:
                    hist[d] += 1
            nonunit = sum(1 for r in J["node"][c["node"]:c["node"] + c["nnode"]] for row in r["rows"] if next(v for v in row if v) != 1)
            log("  cell %2d (n=%d k=%d q=%d): checked %s; dec %s, non-unit pivots %d; %d mismatches [%.1fs]" % (
                ci, c["n"], c["k"], c["q"], " ".join("%s %d/%d" % (k, done[k], c["n" + k]) for k in KINDS), hist, nonunit, len(bad), time.time() - t0))
            for b in bad[:12]:
                log("    " + b)
            Group._known.clear()
            _STAB.clear()
            _SKIP.clear()
        for k in KINDS:
            n = len(J[k])
            log("  %-6s %5d records: %5d checked by enumeration (%.1f%%)" % (k, n, tot[k], 100.0 * tot[k] / max(n, 1)))
            if tot[k] < 0.1 * n:
                ok = False
        ok = ok and nbad == 0
        log("mismatches %d [%.0fs]" % (nbad, time.time() - t00))
    if args.self_test:
        rng = random.Random(args.seed + 1)
        cells = [ci for ci, c in enumerate(J["cell"]) if c["q"] ** C_M(c, 0) <= args.self_test_max]
        ok = self_test(J, cells, rng, args.self_test, log) and ok
    log("VERIFY %s" % ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
