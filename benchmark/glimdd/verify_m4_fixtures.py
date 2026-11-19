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
verify_m4_fixtures.py: an independent check of limdd_gen_m4_fixtures.json, the JSON
twin that benchmark/glimdd/gen_m4_fixtures.py writes with --json (export_m4_fixtures.py
in the session archive) beside the C header test/limdd_gen_m4_fixtures.h.  It imports
neither that script nor glimdd_ref.py, and runs no reduction algorithm of the note
(no K' filtration, no R4X chain, no NodeStab, no Howell form): every claim is checked
from the definitions of glimdd-fully-reduced.tex by enumerating groups.

Arithmetic is exact: amplitudes in Q(sqrt 2, i) times a power of omega_3, as pairs of
elements of Q(sqrt 2); arguments are ordered by exact signs in Q(sqrt 2, sqrt 3).  A
group element is held as its action, a monomial map: an X-part x and a table e of
exponents, (g v)(y) = omega_2q^e(y) v(y ^ x).  Products and inverses compose maps;
the coordinates (x, p, d) are read off the table (p = e(0), and d by Moebius
inversion of (e - e(0)) / 2 over the sets of order (15)).  So neither lem:conj nor any
formula of the exporter is used for products.

  node   The denoted state from the table (def:skip-semantics).  The store, as stored,
         against Stab(v) enumerated per X-part (def:limstab, lem:LRtheta): every stored
         element fixes v; R is in RREF and spans R(v); the rows have the Howell shape,
         span L(v), and have the Howell property (checked against the enumeration); each
         fibre element is the least of its fibre (def:order).  R2 in the list's order,
         R3, R5, no two equal edges; not skippable (lem:orbit, D_{k-1} enumerated); R4:
         the high label is the least element of the class Cl(w0, L, w1) (sec:stab), from
         prop:class's double coset with its twisted part (signatures, below), and on small
         groups also from the class's definition, by enumerating the node group.  flags:
         the rule TBX of design_m4.md 2.7, and its soundness against the exact store
         (KT_i implies T_i, rho implies R(v) = {0}; def:tbits).
  state  The root edge denotes the amplitudes; its label is the least element of
         A Stab(lift t) (def:snf, lem:normal (iii)).  stored, quasi by prop:counts, the
         orbits of residuals and their skippability by enumeration, the diagram unread.
         dec: zero, dead, equal, skippable (lem:orbit), equivalent halves, else a node.
  lift   The store read at a level, as for a node, against the lifted state.
  edge   Input and output denote one state; the output is least in its coset.
  r4x    The untwisted minimum, Z_C, the twisted candidate and the order of the two,
         against the double cosets of prop:class (the untwisted class is the set reached by
         LIMs with x_l = 0); skip iff t0 = t1 and L* = I.
  kp     K, K', the parity, R0 (the X-parts of Stab(v) with a clear top bit), Z_C, the rounds of lem:kp-two and the cut
         characters of lem:kp-odd, from the definitions in prop:xzero, lem:kp-two and
         lem:kp-odd on the enumerated child stabilisers; R0 also against the enumerated
         node stabiliser where that is affordable.
  mk     Each outcome's root edge denotes |0>low + |1>high; its label is least in its coset;
         its node is R2/R3/R4 as its order says; dec from the inputs, skippability and the
         class minima (twisted strictly smaller: TWIST).
  ex     The worked examples (the "ex:" states) against the outcomes design_m4.md states for
         them (its 1.9, and XS4 of its 7.1 for both cases of issue 4), and the header's
         promise of one r4x and one kp record on each such root node.  Beside them the rows of
         1.9 that decide a flag word (TBX4's B, C, D, K and K4, and the rho_read row), which no
         record holds, as node lists written here: the flags rule and the integer test of
         cor:trivX (b) against the words and answers the design states, R(v) by enumeration.

Signatures.  A class D_{k-1} S0 b S1 (prop:class) is too large to list, but the X-part,
the top digits and the parity of the phase of a product are functions of the same data of
its factors (the top digits change only by signs, lem:conj (iii)), and D_{k-1} frees the
other digits and even phases.  So one product per triple of signatures gives the least
group part and the scalars over it.  On every node whose group has at most DIRECT_CLASS
elements this route is compared with the class enumerated from its definition.

Records whose enumeration would exceed the caps get the checks that need no enumeration
(fixing v, shapes, denotation) and are listed as partial.  By default every record is
checked; --frac F checks a seeded sample, at least F of every kind fully checked, with
every cell represented.  --self-test N corrupts N records of every kind one field at a
time and requires a failure.  --dump PATH writes the text dump that
fixture-check/check_m4_header.c prints from the C header.

  python3.11 -B -I benchmark/glimdd/verify_m4_fixtures.py --json PATH [--frac F] [--seed S] [--self-test N]
                                                         [--dump PATH [--dump-only]]
                                     [--literals-only]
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

os.environ.update({name: os.environ.get(name, "1") for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")})
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_JSON = os.path.join(HERE, "fixtures", "limdd_gen_m4_fixtures.json")
LEAF, ZEROE, NEWN = -1, -2, -3
ME_ZERO, ME_DEAD_LOW, ME_DEAD_HIGH, ME_EQUAL, ME_SKIP, ME_NODE, ME_SWAP, ME_SAME, ME_TWIST = range(9)
CHUNK = 1 << 15
DIRECT_MAX = 1 << 22        # digit vectors per X-part that one enumeration may visit
DIRECT_CLASS = 1 << 12      # node groups up to this size: the class also from its definition


class TooBig(Exception):
    pass


# --- exact numbers: ((a, b), (c, d), t) = (a + b sqrt2 + i (c + d sqrt2)) omega_3^t ---------------------------------

Z2 = (Fr(0), Fr(0))
ZERO = (Z2, Z2, 0)
ONE = ((Fr(1), Fr(0)), Z2, 0)
H = Fr(1, 2)


def s_mul(u, v):
    return (u[0] * v[0] + 2 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def s_add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def s_neg(u):
    return (-u[0], -u[1])


def s_scale(u, c):
    return (u[0] * c, u[1] * c)


def s_sign(u):
    """The exact sign of u[0] + u[1] sqrt 2."""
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


def n_is_zero(x):
    return x[0] == Z2 and x[1] == Z2


def n_mul(x, y):
    if n_is_zero(x) or n_is_zero(y):
        return ZERO
    ac, bd = s_mul(x[0], y[0]), s_mul(x[1], y[1])
    ad, bc = s_mul(x[0], y[1]), s_mul(x[1], y[0])
    return ((ac[0] - bd[0], ac[1] - bd[1]), (ad[0] + bc[0], ad[1] + bc[1]), (x[2] + y[2]) % 3)


def n_inv(x):
    re, im = x[0], x[1]
    rr, ii = s_mul(re, re), s_mul(im, im)
    nn = (rr[0] + ii[0], rr[1] + ii[1])
    den = nn[0] * nn[0] - 2 * nn[1] * nn[1]
    ninv = (nn[0] / den, -nn[1] / den)
    return (s_mul(re, ninv), s_mul((-im[0], -im[1]), ninv), (-x[2]) % 3)


def n_abs2(x):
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


_W8 = [ONE, ((Fr(0), H), (Fr(0), H), 0), (Z2, (Fr(1), Fr(0)), 0), ((Fr(0), -H), (Fr(0), H), 0),
       ((Fr(-1), Fr(0)), Z2, 0), ((Fr(0), -H), (Fr(0), -H), 0), (Z2, (Fr(-1), Fr(0)), 0), ((Fr(0), H), (Fr(0), -H), 0)]
W3 = ((Fr(1), Fr(0)), Z2, 1)
MINUS_I = _W8[6]


def omega(N, j):
    """omega_N^j, exact, for the N these weights can hold."""
    j %= N
    if N == 1:
        return ONE
    if 8 % N == 0:
        return _W8[j * (8 // N)]
    if N == 16:
        if j % 2:
            raise AssertionError("an odd power of omega_16")
        return _W8[j // 2]
    if N == 3:
        return ((Fr(1), Fr(0)), Z2, j)
    if N == 6:                                       # omega_6 = omega_2 omega_3^2 ... (-1) (omega_3)^2
        return n_mul(_W8[(4 * j) % 8], ((Fr(1), Fr(0)), Z2, (2 * j) % 3))
    if N == 12:                                      # omega_12 = -i omega_3
        return n_mul(_W8[(6 * j) % 8], ((Fr(1), Fr(0)), Z2, j % 3))
    raise AssertionError("no exact omega_%d" % N)


def root_index(z, N):
    for j in range(N):
        try:
            if omega(N, j) == z:
                return j
        except AssertionError:
            continue
    return None


# -- the real and imaginary parts in Q(sqrt2)(sqrt3): pairs (A, B) meaning A + B sqrt 3, A and B in Q(sqrt 2)

def t_parts(z):
    R, I = z[0], z[1]
    if z[2] == 0:
        return (R, Z2), (I, Z2)
    if z[2] == 1:                                    # omega_3 = -1/2 + (sqrt3 / 2) i
        return (s_scale(R, -H), s_scale(I, -H)), (s_scale(I, -H), s_scale(R, H))
    return (s_scale(R, -H), s_scale(I, H)), (s_scale(I, -H), s_scale(R, -H))


def t_mul(u, v):
    return (s_add(s_mul(u[0], v[0]), s_scale(s_mul(u[1], v[1]), 3)), s_add(s_mul(u[0], v[1]), s_mul(u[1], v[0])))


def t_sub(u, v):
    return (s_add(u[0], s_neg(v[0])), s_add(u[1], s_neg(v[1])))


def t_sign(u):
    """The sign of A + B sqrt 3."""
    A, B = u
    sa, sb = s_sign(A), s_sign(B)
    if sb == 0:
        return sa
    if sa == 0 or sa == sb:
        return sb
    d = s_sign(s_add(s_mul(A, A), s_neg(s_scale(s_mul(B, B), 3))))
    return sa if d > 0 else (sb if d < 0 else 0)


def arg_less(z1, z2):
    """arg z1 < arg z2, arguments in [0, 2 pi): upper half first, then the cross product."""
    (re1, im1), (re2, im2) = t_parts(z1), t_parts(z2)

    def half(re, im):
        si = t_sign(im)
        return 0 if si > 0 or (si == 0 and t_sign(re) > 0) else 1
    h1, h2 = half(re1, im1), half(re2, im2)
    if h1 != h2:
        return h1 < h2
    return t_sign(t_sub(t_mul(re1, im2), t_mul(im1, re2))) > 0


def least_arg(cands):
    best = cands[0]
    for c in cands[1:]:
        if arg_less(c, best):
            best = c
    return best


def label_less(a, b):
    """def:order on labels (x, d, lambda): x (top-most qubit first), the digits in order (15), |lambda|, arg lambda."""
    if a[0] != b[0]:
        return a[0] < b[0]
    if tuple(a[1]) != tuple(b[1]):
        return tuple(a[1]) < tuple(b[1])
    na, nb = n_abs2(a[2]), n_abs2(b[2])
    if na != nb:
        return s_sign(s_add(nb, s_neg(na))) > 0
    if a[2] == b[2]:
        return False
    return arg_less(a[2], b[2])


# --- groups: the sets of order (15), f_d, Moebius digits, enumeration ----------------------------------------------

class Group:
    _known = {}

    @classmethod
    def of(cls, m, k, q):
        found = cls._known.get((m, k, q))
        if found is None:
            found = cls(m, k, q)
            cls._known[(m, k, q)] = found
        return found

    def __init__(self, m, k, q):
        self.m, self.k, self.q, self.N, self.q2 = m, k, q, 1 << m, 2 * q
        self.sets = []
        top = min(k + 1, m)
        for arity in [top - j for j in range(top)]:
            self.sets.extend(itertools.combinations(range(m), arity))
        self.M = len(self.sets)
        self.T = sum(1 for s in self.sets if len(s) == k + 1)
        self.mask = [sum(1 << (m - 1 - qubit) for qubit in s) for s in self.sets]
        self.arity = [len(s) for s in self.sets]
        self.inc = np.array([[1 if (y & mk) == mk else 0 for mk in self.mask] for y in range(self.N)],
                            dtype=np.int64).reshape(self.N, self.M)
        self.idx = np.arange(1 << m).astype(np.int64)
        # Moebius over every subset c of the qubits: coef(c) = sum over b within c of (-1)^(|c|-|b|) f(b)
        self.mob = np.array([[(-1) ** (bin(c).count("1") - bin(b).count("1")) if (b & c) == b else 0
                              for b in range(self.N)] for c in range(self.N)], dtype=np.int64)
        self.setcol = [mk for mk in self.mask]                       # the subset c of each digit, as a basis index
        self.allowed = set(self.mask) | {0}
        self.size = q ** self.M
        self.pw = (q ** np.arange(self.M - 1, -1, -1)).astype(np.int64)

    def digits_chunks(self, M=None, which=None):
        """All digit vectors over the given set positions (all by default), lexicographic, digit 0 first."""
        pos = list(range(self.M)) if which is None else which
        n = len(pos)
        total = self.q ** n
        if total > DIRECT_MAX:
            raise TooBig("q^%d digit vectors" % n)
        pw = np.array([self.q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
        for s in range(0, total, CHUNK):
            ix = np.arange(s, min(total, s + CHUNK), dtype=np.int64)
            D = np.zeros((len(ix), self.M), dtype=np.int64)
            for j, p in enumerate(pos):
                D[:, p] = (ix // pw[j]) % self.q
            yield D

    def f_of(self, D):
        return (D @ self.inc.T) % self.q

    def coords(self, x, e):
        """(x, p, d) of the monomial map (x, e), or None if it is not in the group G(m, k, q, X)."""
        q, q2 = self.q, self.q2
        e = np.asarray(e, dtype=np.int64) % q2
        p = int(e[0])
        diff = (e - p) % q2
        if (diff % 2).any():
            return None
        f = diff // 2
        coef = (self.mob @ f) % q
        for c in range(self.N):
            if coef[c] and c not in self.allowed:
                return None
        return (int(x), p, tuple(int(coef[mk]) for mk in self.mask))

    def coords_many(self, x, E):
        """coords for a batch of tables of one X-part; rows not in the group are an error (they cannot occur)."""
        q, q2 = self.q, self.q2
        E = np.asarray(E, dtype=np.int64) % q2
        P = E[:, 0]
        diff = (E - P[:, None]) % q2
        assert not (diff % 2).any()
        F = diff // 2
        coef = (F @ self.mob.T) % q
        bad = [c for c in range(self.N) if c not in self.allowed]
        assert not bad or not coef[:, bad].any()
        Dg = coef[:, self.mask] if self.M else np.zeros((len(E), 0), dtype=np.int64)
        return P, Dg

    def table(self, p, d):
        d = np.asarray(d, dtype=np.int64).reshape(self.M)
        return (p + 2 * (self.inc @ d)) % self.q2


def el_mul(G, a, b):
    xa, ea = a
    xb, eb = b
    return (xa ^ xb, (np.asarray(ea, dtype=np.int64) + np.asarray(eb, dtype=np.int64)[G.idx ^ xa]) % G.q2)


def el_inv(G, a):
    x, e = a
    return (x, (-np.asarray(e, dtype=np.int64)[G.idx ^ x]) % G.q2)


def el_apply(G, a, v):
    x, e = a
    return [ZERO if n_is_zero(v[y ^ x]) else n_mul(omega(G.q2, int(e[y])), v[y ^ x]) for y in range(G.N)]


def lab_apply(G, x, d, lam, v):
    """lam D(d) X^x v."""
    e = G.table(0, d)
    return [ZERO if n_is_zero(v[y ^ x]) else n_mul(n_mul(lam, omega(G.q2, int(e[y]))), v[y ^ x]) for y in range(G.N)]


def support(v):
    return tuple(y for y, a in enumerate(v) if not n_is_zero(a))


def is_zero_vec(v):
    return all(n_is_zero(a) for a in v)


# --- relations: every LIM that maps a state a to a state b ----------------------------------------------------------

_REL = {}


def relate(G, a, b, stop_first=False):
    """[(x, r0, E)]: for each X-part with a solution, r0 = b(y0) / a(y0 ^ x) at y0 the first of supp b, and E the tables
    (one row per solution) of the maps y -> 2 (f_d(y) - f_d(y0)) mod 2q, so that the LIM is r0 omega_2q^E(y) on y."""
    key = (G.m, G.k, G.q, tuple(a), tuple(b), stop_first)
    if key in _REL:
        return _REL[key]
    sa, sb = set(support(a)), support(b)
    out = []
    if not sb or len(sa) != len(sb):
        _REL[key] = out
        return out
    y0 = sb[0]
    q = G.q
    for x in range(G.N):
        if any((y ^ x) not in sa for y in sb):
            continue
        r0 = n_mul(b[y0], n_inv(a[y0 ^ x]))
        r0i = n_inv(r0)
        J = []
        ok = True
        for y in sb:
            j = root_index(n_mul(n_mul(b[y], n_inv(a[y ^ x])), r0i), q)
            if j is None:
                ok = False
                break
            J.append(j)
        if not ok:
            continue
        J = np.array(J, dtype=np.int64)
        cols = list(sb)
        sols = []
        for D in G.digits_chunks():
            F = G.f_of(D)
            hit = (((F[:, cols] - F[:, [y0]] - J[None, :]) % q) == 0).all(axis=1)
            if hit.any():
                sols.append(((2 * ((F[hit] - F[hit][:, [y0]]) % q)) % G.q2).astype(np.uint8))
                if stop_first:
                    break
        if sols:
            out.append((x, r0, np.concatenate(sols, axis=0)))
            if stop_first:
                break
    _REL[key] = out
    return out


def mod_profile(v):
    """The sorted moduli squared over the largest one: a LIM keeps it (its group part only permutes the entries and
    multiplies them by roots of unity, its scalar scales all)."""
    sq = [n_abs2(a) for a in v if not n_is_zero(a)]
    if not sq:
        return ()
    ref = sq[0]
    out = []
    for z in sq:
        # z / ref in Q(sqrt 2), exact
        den = ref[0] * ref[0] - 2 * ref[1] * ref[1]
        out.append(s_mul(z, (ref[0] / den, -ref[1] / den)))
    return tuple(sorted(out))


def equivalent(G, a, b):
    if len(support(a)) != len(support(b)):
        return False
    pa, pb = mod_profile(a), mod_profile(b)
    if pa != pb:
        # profiles taken against different reference entries: compare against each entry of b
        sb = [n_abs2(x) for x in b if not n_is_zero(x)]
        ok = False
        for ref in sb:
            den = ref[0] * ref[0] - 2 * ref[1] * ref[1]
            if tuple(sorted(s_mul(z, (ref[0] / den, -ref[1] / den)) for z in sb)) == pa:
                ok = True
                break
        if not ok:
            return False
    return bool(relate(G, a, b, stop_first=True))


_STAB = {}


def stab(G, v):
    """Stab(v) (def:limstab) as {x: tables E of omega_2q exponents}, every scalar a power of omega_2q (lem:phases)."""
    key = (G.m, G.k, G.q, tuple(v))
    if key in _STAB:
        return _STAB[key]
    out = {}
    for x, r0, E in relate(G, v, v):
        p0 = root_index(r0, G.q2)
        assert p0 is not None, "lem:phases: a stabiliser scalar outside <omega_2q>"
        out[x] = ((E.astype(np.int64) + p0) % G.q2).astype(np.uint8)
    _STAB[key] = out
    return out


def stab_size(S):
    return sum(len(E) for E in S.values())


# --- skippability (lem:orbit) -----------------------------------------------------------------------------------------

_SKIP = {}


def skippable(G, v):
    """lem:orbit: v = |0>v0 + |1>v1 is skippable iff v0 != 0 and v1 = g v0 for some g in D_{k-1} (a power of omega_q
    times digits on sets of at most k qubits), by enumerating those digits."""
    key = (G.m, G.k, G.q, tuple(v))
    if key in _SKIP:
        return _SKIP[key]
    half = G.N // 2
    v0, v1 = v[:half], v[half:]
    s0, s1 = support(v0), support(v1)
    res = False
    if s0 and s0 == s1:
        Gc = Group.of(G.m - 1, G.k, G.q)
        J = []
        for y in s0:
            j = root_index(n_mul(v1[y], n_inv(v0[y])), G.q)
            if j is None:
                J = None
                break
            J.append(j)
        if J is not None:
            J = np.array(J, dtype=np.int64)
            low = [i for i, ar in enumerate(Gc.arity) if ar <= G.k]
            cols = list(s0)
            for D in Gc.digits_chunks(which=low):
                F = Gc.f_of(D)
                if ((((F[:, cols] - F[:, [cols[0]]]) - (J[None, :] - J[0])) % G.q) == 0).all(axis=1).any():
                    res = True
                    break
    _SKIP[key] = res
    return res


# --- GF(2) and modules --------------------------------------------------------------------------------------------------

def span2(basis):
    """Every XOR of a subset of the masks."""
    elems = [0]
    for b in basis:
        elems = elems + [e ^ b for e in elems]
    return set(elems)


def rref_problem(R, m):
    """R must be an RREF basis: nonzero masks below 2^m, pivots (highest bits) strictly descending, each pivot bit
    zero in every other vector."""
    piv = []
    for r in R:
        if not 0 < r < (1 << m):
            return "a basis vector out of range"
        piv.append(r.bit_length() - 1)
    if any(b >= a for a, b in zip(piv, piv[1:])):
        return "pivots do not descend"
    for i, r in enumerate(R):
        for j, p in enumerate(piv):
            if j != i and (r >> p) & 1:
                return "a pivot bit in another vector"
    return None


def encode(rows, q):
    rows = np.asarray(rows, dtype=np.int64)
    c = np.zeros(rows.shape[0], dtype=np.int64)
    for j in range(rows.shape[1]):
        c = c * q + rows[:, j]
    return c


def span_codes(rows, q, ncols, cap=1 << 22):
    pw = np.array([q ** (ncols - 1 - j) for j in range(ncols)], dtype=np.int64)
    S = np.zeros(1, dtype=np.int64)
    for row in rows:
        row = np.array(row, dtype=np.int64)
        g = q
        for v in row:
            g = math.gcd(g, int(v))
        order = q // g
        if order == 1:
            continue
        if len(S) * order > cap:
            raise TooBig("a span of more than %d elements" % cap)
        V = np.zeros((len(S), ncols), dtype=np.int64)
        t = S.copy()
        for j in range(ncols - 1, -1, -1):
            V[:, j] = t % q
            t //= q
        parts = []
        for a in range(order):
            parts.append(((V + (a * row) % q) % q) @ pw)
        S = np.unique(np.concatenate(parts))
    return S


def howell_problem(rows, q, ncols, L):
    """rows must be THE Howell form of the module L (rows, as an array): shape, span and the Howell property."""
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
        if p == ncols - 1:
            return "a pivot on the phase"
        if q % rows[i][p]:
            return "a pivot does not divide q"
        for h in range(i):
            if not 0 <= rows[h][p] < rows[i][p]:
                return "not reduced above a pivot"
    codes = np.unique(encode(L, q)) if len(L) else np.zeros(0, dtype=np.int64)
    if not np.array_equal(span_codes(rows, q, ncols), codes):
        return "span(rows) != L by enumeration"
    for c in range(ncols):
        sub = np.unique(encode(L[(L[:, :c] == 0).all(axis=1)], q)) if c else codes
        low = [r for r, p in zip(rows, piv) if p >= c]
        if not np.array_equal(span_codes(low, q, ncols), sub):
            return "the Howell property fails at column %d" % c
    return None


# --- a cell's states -------------------------------------------------------------------------------------------------

class Ctx:
    def __init__(self, J, ci, cell=None, nodes=None):
        c = cell or J["cell"][ci]
        self.J, self.ci, self.c = J, ci, c
        self.n, self.k, self.q = c["n"], c["k"], c["q"]
        self.W = J["_w"]
        if nodes is None:
            first = c["node"]
            nodes = J["node"][first:first + c["nnode"]]
        self.nodes = nodes
        self._v = {LEAF: [ONE]}

    def group_on(self, m):
        return Group.of(m, self.k, self.q)

    def level_of(self, t):
        return self.n if t == LEAF else self.nodes[t]["var"]

    def node_vec(self, var, lo, hi, hx, hd, hw):
        m = self.n - var
        half = 1 << (m - 1)
        lov = [ZERO] * half if lo == ZEROE else self.lifted(lo, var + 1)
        hiv = [ZERO] * half if hi == ZEROE else lab_apply(self.group_on(m - 1), hx, hd, hw, self.lifted(hi, var + 1))
        return lov + hiv

    def state(self, t):
        if t in self._v:
            return self._v[t]
        r = self.nodes[t]
        self._v[t] = self.node_vec(r["var"], r["low"], r["high"], r["high_x"], r["high_d"], self.W[r["high_w"]])
        return self._v[t]

    def lifted(self, t, level):
        return list(self.state(t)) * (1 << (self.level_of(t) - level))

    def edge_vec(self, t, x, d, w, level):
        return lab_apply(self.group_on(self.n - level), x, d, w, self.lifted(t, level))

    def word(self, t):
        """The flag word recorded for the node t; the leaf knows every T_i and rho (all bits set)."""
        return -1 if t == LEAF else self.nodes[t]["flags"]

    def knows_t(self, t, i):
        """T_i known for t; T_i with i > k always holds (def:tbits)."""
        return i > self.k or (self.word(t) >> i) & 1 == 1

    def knows_rho(self, t):
        return (self.word(t) >> (self.k + 1)) & 1 == 1


# --- stores against brute force ----------------------------------------------------------------------------------------

def store_elems(G, rec):
    """The stored rows and fibres as monomial maps."""
    out = []
    for row in rec["rows"]:
        out.append((0, G.table(2 * row[-1], row[:-1])))
    for x, p, d in rec["fib"]:
        out.append((x, G.table(p, d)))
    return out


def store_problem(G, v, rec, full=True):
    """None, or what is wrong with the store rec of Stab(v).  full=False: no enumeration of Stab(v)."""
    q, M = G.q, G.M
    if len(rec["fib"]) != len(rec["R"]):
        return "fibre count"
    for (x, p, d), r in zip(rec["fib"], rec["R"]):
        if x != r or not 0 <= p < G.q2 or len(d) != M or any(not 0 <= a < q for a in d):
            return "a fibre's shape"
    msg = rref_problem(rec["R"], G.m)
    if msg:
        return msg
    for el in store_elems(G, rec):
        if el_apply(G, el, v) != v:
            return "a stored element does not fix the state"
    if not full:
        return None
    S = stab(G, v)
    if set(S) != span2(rec["R"]):
        return "span(R) != R(v) by enumeration"
    L0 = S.get(0)
    if L0 is None:
        return "the identity is missing from Stab(v)"
    P, Dg = G.coords_many(0, L0)
    if (P % 2).any():
        return "an element of L(v) whose phase digit is odd (lem:phases)"
    Lrows = np.column_stack([Dg, (P // 2) % q]) if M else (P // 2 % q).reshape(-1, 1)
    msg = howell_problem([list(r) for r in rec["rows"]], q, M + 1, Lrows)
    if msg:
        return msg
    for x, p, d in rec["fib"]:
        Pf, Df = G.coords_many(x, S[x])
        keys = np.column_stack([Df, Pf]) if M else Pf.reshape(-1, 1)
        best = tuple(int(a) for a in keys[np.lexsort(keys.T[::-1])[0]])
        if best != tuple(d) + (p,):
            return "fibre over %d is not least: %s, the least is %s" % (x, tuple(d) + (p,), best)
    return None


# --- R4 classes ------------------------------------------------------------------------------------------------------

def sig_reps(G, S):
    """A representative for every signature (x, top digits, phase parity) that occurs in the group."""
    reps = {}
    for x, E in S.items():
        P, Dg = G.coords_many(x, E)
        tops = Dg[:, :G.T] if G.T else np.zeros((len(E), 0), dtype=np.int64)
        keys = np.column_stack([tops, P % 2])
        firsts = np.unique(keys, axis=0, return_index=True)[1]
        for i in sorted(firsts.tolist()):
            sg = (x, tuple(int(a) for a in tops[i]), int(P[i] % 2))
            reps.setdefault(sg, (x, E[i]))
    return reps


def double_coset_min(G, S0, S1, b, lam):
    """The least element of D_{k-1} S0 (lam b) S1 (prop:class) and |Z_C|: (x, digits, scalar), zc."""
    r0, r1 = sig_reps(G, S0), sig_reps(G, S1)
    found = {}
    for s0 in r0.values():
        sb = el_mul(G, s0, b)
        for s1 in r1.values():
            g = el_mul(G, sb, s1)
            c = G.coords(g[0], g[1])
            assert c is not None
            x, p, d = c
            found.setdefault((x, d[:G.T]), set()).add(p % 2)
    key = min(found)
    pars = found[key]
    x, top = key
    cands = [n_mul(lam, omega(G.q2, P)) for P in range(G.q2) if P % 2 in pars]
    return (x, list(top) + [0] * (G.M - G.T), least_arg(cands)), (2 * G.q if len(pars) == 2 else G.q)


def class_min_def(Gn, Gc, w0, w1, b, lam, untwisted_only=False):
    """The minimum, by def:order, of Cl(w0, lam b, w1), from its definition (sec:stab): every LIM A of the node group with
    (A v) low half = w0 gives the labels L' with L' w1 = (A v) high half; untwisted_only keeps x_l = 0."""
    v = w0 + el_apply(Gc, b, [n_mul(lam, a) for a in w1])
    half = Gc.N
    q = Gn.q
    s0 = support(w0)
    y0 = s0[0]
    topbit = 1 << Gc.m
    best = None
    seen = set()
    for xn in range(Gn.N):
        if untwisted_only and xn & topbit:
            continue
        if any(n_is_zero(v[y ^ xn]) != n_is_zero(w0[y]) for y in range(half)):
            continue
        rho0 = n_mul(w0[y0], n_inv(v[y0 ^ xn]))
        J = []
        for y in s0:
            j = root_index(n_mul(n_mul(w0[y], n_inv(v[y ^ xn])), n_inv(rho0)), q)
            if j is None:
                J = None
                break
            J.append(j)
        if J is None:
            continue
        J = np.array(J, dtype=np.int64)
        for D in Gn.digits_chunks():
            F = Gn.f_of(D)
            hit = (((F[:, list(s0)] - F[:, [y0]] - J[None, :]) % q) == 0).all(axis=1)
            if not hit.any():
                continue
            rel = np.unique((F[hit][:, half:] - F[hit][:, [y0]]) % q, axis=0)
            for row in rel:
                h = tuple(ZERO if n_is_zero(v[half + y ^ xn]) else
                          n_mul(n_mul(rho0, omega(q, int(row[y]))), v[(half + y) ^ xn]) for y in range(half))
                if h in seen:
                    continue
                seen.add(h)
                for x, r0, E in relate(Gc, w1, list(h)):
                    for erow in E:
                        c = Gc.coords(x, erow)
                        lab = (x, list(c[2]), n_mul(r0, omega(Gc.q2, c[1])))
                        if best is None or label_less(lab, best):
                            best = lab
    return best


def r4_min(C, var, t0, t1, x, d, lam):
    """(untwisted (label, zc), twisted label or None) of the class of lam D(d) X^x against t0, t1 read at var + 1."""
    lv = var + 1
    Gc = C.group_on(C.n - lv)
    w0, w1 = C.lifted(t0, lv), C.lifted(t1, lv)
    S0, S1 = stab(Gc, w0), stab(Gc, w1)
    b = (x, Gc.table(0, d))
    un = double_coset_min(Gc, S0, S1, b, lam)
    tw = None
    if w0 == w1:
        tw = double_coset_min(Gc, S0, S0, el_inv(Gc, b), n_inv(lam))
    return un, tw


# --- checks by kind ----------------------------------------------------------------------------------------------------

PARTIAL = {}       # kind -> {record tag: [why]}


def partial(kind, tag, why):
    PARTIAL.setdefault(kind, {}).setdefault(tag.split(" lt")[0].split(" gt")[0], []).append(why)


def square_has_top_digit(C, var, x, d):
    """Whether L1^2 has a nonzero digit on a set of k + 1 qubits, L1 = D(d) X^x the high label's group part read at
    var + 1: L1^2 is formed as a monomial map (el_mul) and its digits read back by Moebius inversion (coords), so no
    formula for the digits of a product enters.  The scalar is left out: design_m4.md 2.7's rule takes the integer half of
    cor:trivX (b) only (its open question 3)."""
    m = C.n - var - 1
    if m == 0:
        return False
    G = C.group_on(m)
    if G.T == 0:
        return False
    g = (int(x), G.table(0, d))
    sq = el_mul(G, g, g)
    co = G.coords(sq[0], sq[1])
    if co is None:
        raise AssertionError("cell %d: the square of a label at level %d is not in the group" % (C.ci, var + 1))
    return any(dig % C.q for dig, ar in zip(co[2], G.arity) if ar == C.k + 1)


def tbx_rule(C, r):
    """What design_m4.md's section 2.7 says the node record r's flags are, from its table and the note: for i = 0 .. k,
    bit i says T_i(v) holds; bit k + 1 says rho(v), that is R(v) = {0}.  A child's bits are its own record's word (the
    leaf: every T_i and rho).
      T_i (def:tbits, lem:trule): every one at q = 1, as D_k is then {I}; none for q >= 2 when an edge is zero
          (lem:tlift); otherwise T_i whenever one child knows T_i and the other T_{i+1} (T_{k+1} always holds).
      rho (prop:xzero, prop:xone, cor:trivX): a child's rho counts only through an edge that skips no level, as a lift
          is never rho-trivial (lem:tlift).  With a zero edge, the live child's (lem:dead: R(v) = R(w)); with two
          distinct targets, either child's (cor:trivX (a)); with one target t, Stab(t) = {I} by T_0 and rho of t,
          and then rho(v) where L1^2 is outside D_{k-1} by a top digit (cor:trivX (b), its integer half)."""
    k, q, var = C.k, C.q, r["var"]
    lo, hi = r["low"], r["high"]
    edges = [u for u in (lo, hi) if u != ZEROE]

    def passes_rho(u):
        return C.level_of(u) == var + 1 and C.knows_rho(u)

    def trule(i):
        return any(C.knows_t(a, i) and C.knows_t(b, i + 1) for a, b in ((lo, hi), (hi, lo)))

    if q == 1:
        known_t = list(range(k + 1))
    elif len(edges) == 2:
        known_t = list(filter(trule, range(k + 1)))
    else:
        known_t = []
    if not edges:
        known_rho = False
    elif len(edges) == 1:
        known_rho = passes_rho(edges[0])
    elif lo != hi:
        known_rho = passes_rho(lo) or passes_rho(hi)
    else:
        known_rho = C.knows_t(lo, 0) and passes_rho(lo) and square_has_top_digit(C, var, r["high_x"], r["high_d"])
    word = sum(1 << i for i in known_t)
    return word | ((1 << (k + 1)) if known_rho else 0)


def unsound_bits(C, G, S, word):
    """The bits of a flag word that the node's exact stabiliser S (enumerated, as stab gives it) contradicts, by
    def:tbits: KT_i set while L(v) has an element other than I with no digit on a set of more than k + 1 - i qubits,
    or rho set while R(v) != {0}."""
    out = []
    P, Dg = G.coords_many(0, S[0])
    for i in range(C.k + 1):
        if (word >> i) & 1:
            bigger = [j for j, ar in enumerate(G.arity) if ar > C.k + 1 - i]
            small = (Dg[:, bigger] == 0).all(axis=1) if bigger else np.ones(len(Dg), dtype=bool)
            if int(small.sum()) != 1:
                out.append("KT_%d set, T_%d false" % (i, i))
    if (word >> (C.k + 1)) & 1 and set(S) != {0}:
        out.append("rho set, R(v) != {0}")
    return out


def check_node(C, t, bad):
    n, k, q = C.n, C.k, C.q
    r = C.nodes[t]
    var = r["var"]
    tag = "cell %d node %d" % (C.ci, t)
    m = n - var
    G = C.group_on(m)
    v = C.state(t)
    if is_zero_vec(v):
        bad.append(tag + ": the zero state")
        return
    lo, hi = r["low"], r["high"]
    order = lambda u: -1 if u == LEAF else u
    if lo == ZEROE:
        bad.append(tag + ": a zero low edge with X (R3, ME2)")
    for u in (lo, hi):
        if u != ZEROE and (C.level_of(u) <= var or (u != LEAF and u >= t)):
            bad.append(tag + ": a child at or above the node, or not before it in the list")
    if hi == ZEROE and (r["high_w"] != 0 or r["high_x"] or any(r["high_d"])):
        bad.append(tag + ": data on a zero high edge")
    if hi != ZEROE and lo != ZEROE:
        if order(lo) > order(hi):
            bad.append(tag + ": R2: the low target follows the high one")
        if lo == hi and r["high_w"] == 1 and r["high_x"] == 0 and not any(r["high_d"]):
            bad.append(tag + ": two equal edges")
    if skippable(G, v):
        bad.append(tag + ": a stored node is skippable")
    # flags: the rule, and its soundness
    want = tbx_rule(C, r)
    if r["flags"] != want:
        bad.append(tag + ": flags %d, the rule gives %d" % (r["flags"], want))
    # the store
    full = True
    try:
        S = stab(G, v)
    except TooBig as e:
        full = False
        partial("node", tag, str(e))
    msg = store_problem(G, v, r, full)
    if msg:
        bad.append(tag + ": store: " + msg)
    if full:
        for msg in unsound_bits(C, G, S, r["flags"]):
            bad.append(tag + ": " + msg)
    # R4
    if lo != ZEROE and hi != ZEROE:
        Gc = C.group_on(m - 1)
        lam = C.W[r["high_w"]]
        try:
            (un, _), tw = r4_min(C, var, lo, hi, r["high_x"], r["high_d"], lam)
            best = un if tw is None or not label_less(tw[0], un) else tw[0]
            got = (r["high_x"], list(r["high_d"]), lam)
            if (best[0], list(best[1]), best[2]) != got:
                bad.append(tag + ": R4: the class minimum is %s, %s, %s" % (best[0], best[1], n_complex(best[2])))
            if G.size << G.m <= DIRECT_CLASS:
                dm = class_min_def(G, Gc, C.lifted(lo, var + 1), C.lifted(hi, var + 1), (r["high_x"], Gc.table(0, r["high_d"])), lam)
                STATS["class_def"] += 1
                if (dm[0], list(dm[1]), dm[2]) != (best[0], list(best[1]), best[2]):
                    bad.append(tag + ": the class from its definition and the double cosets differ")
        except TooBig as e:
            partial("node", tag, "R4: " + str(e))


def check_table(C, bad, states):
    """R5; the states reach every node of the list and no other; thm:canon (c): the nodes of one level are pairwise
    inequivalent."""
    reach = set()
    stack = [r["root"] for r in states if r["root"] >= 0]
    while stack:
        t = stack.pop()
        if t in reach:
            continue
        reach.add(t)
        for u in (C.nodes[t]["low"], C.nodes[t]["high"]):
            if u >= 0:
                stack.append(u)
    if reach != set(range(len(C.nodes))):
        bad.append("cell %d: the states reach %d of the %d nodes" % (C.ci, len(reach), len(C.nodes)))
    seen = {}
    for t, r in enumerate(C.nodes):
        key = (r["var"], r["low"], r["high"], r["high_x"], tuple(r["high_d"]), r["high_w"])
        if key in seen:
            bad.append("cell %d: nodes %d and %d have one key (R5)" % (C.ci, seen[key], t))
        seen[key] = t
    by = {}
    for t, r in enumerate(C.nodes):
        by.setdefault(r["var"], []).append(t)
    for var, ts in sorted(by.items()):
        G = C.group_on(C.n - var)
        for a, b in itertools.combinations(ts, 2):
            try:
                if equivalent(G, C.state(a), C.state(b)):
                    bad.append("cell %d: nodes %d and %d are equivalent" % (C.ci, a, b))
            except TooBig as e:
                partial("table", "cell %d nodes %d, %d" % (C.ci, a, b), str(e))


def snf_problem(G, x, d, w, u):
    """(lam D(d) X^x, u) must be least in its coset lam D(d) X^x Stab(u) (lem:normal (iii)): by enumeration."""
    S = stab(G, u)
    xa, ea = x, G.table(0, d)
    best = None
    for sx, E in S.items():
        prod = (ea[None, :] + E[:, G.idx ^ xa]) % G.q2
        P, Dg = G.coords_many(xa ^ sx, prod)
        if G.M:
            i = np.lexsort(Dg.T[::-1])[0]
            key = (xa ^ sx, tuple(int(a) for a in Dg[i]))
        else:
            key = (xa ^ sx, ())
        if best is None or key < best:
            best = key
    if best != (x, tuple(d)):
        return "not least in its coset: %s" % (best,)
    return None


def check_state(C, r, si, bad):
    n, k, q = C.n, C.k, C.q
    tag = "cell %d state %d" % (C.ci, si)
    amps = [C.W[a] for a in r["amps"]]
    G = C.group_on(n)
    root = r["root"]
    if len(amps) != 1 << n:
        bad.append(tag + ": amplitudes")
        return
    if root == ZEROE:
        if not is_zero_vec(amps) or any(r["stored"]) or any(r["quasi"]):
            bad.append(tag + ": a zero root")
    else:
        if C.edge_vec(root, r["root_x"], r["root_d"], C.W[r["root_w"]], 0) != amps:
            bad.append(tag + ": the root edge does not denote the amplitudes")
        try:
            msg = snf_problem(G, r["root_x"], r["root_d"], C.W[r["root_w"]], C.lifted(root, 0))
            if msg:
                bad.append(tag + ": root label " + msg)
        except TooBig as e:
            partial("state", tag, "root label: " + str(e))
    for i in range(n):
        Gi = C.group_on(n - i)
        Nr = 1 << (n - i)
        res_ = [amps[y * Nr:(y + 1) * Nr] for y in range(1 << i)]
        reps = []
        try:
            for u in res_:
                if is_zero_vec(u):
                    continue
                if not any(equivalent(Gi, w, u) for w in reps):
                    reps.append(u)
            if r["quasi"][i] != len(reps):
                bad.append(tag + ": quasi(%d) = %d, the orbits are %d" % (i, r["quasi"][i], len(reps)))
            ns = sum(1 for u in reps if not skippable(Gi, u))
            if r["stored"][i] != ns:
                bad.append(tag + ": stored(%d) = %d, non-skippable orbits %d" % (i, r["stored"][i], ns))
        except TooBig as e:
            partial("state", tag, "counts at level %d: %s" % (i, e))
        for y in range(1 << i):
            u = res_[y]
            half = Nr // 2
            u0, u1 = u[:half], u[half:]
            z0, z1 = is_zero_vec(u0), is_zero_vec(u1)
            try:
                if z0 and z1:
                    want = ME_ZERO
                elif z0:
                    want = ME_DEAD_LOW
                elif z1:
                    want = ME_DEAD_HIGH
                elif u0 == u1:
                    want = ME_EQUAL
                elif skippable(Gi, u):
                    want = ME_SKIP
                elif equivalent(C.group_on(n - i - 1), u0, u1):
                    want = ME_SAME
                else:
                    want = ME_NODE
            except TooBig as e:
                partial("state", tag, "dec: %s" % e)
                continue
            if r["dec"][(1 << i) - 1 + y] != want:
                bad.append(tag + ": dec at level %d prefix %d is %d, by definition %d" % (i, y, r["dec"][(1 << i) - 1 + y], want))


def check_lift(C, r, li, bad):
    t, level = r["node"], r["level"]
    tag = "cell %d lift %d" % (C.ci, li)
    if not 0 <= level < C.level_of(t):
        bad.append(tag + ": level")
        return
    G = C.group_on(C.n - level)
    u = C.lifted(t, level)
    full = True
    try:
        stab(G, u)
    except TooBig as e:
        full = False
        partial("lift", tag, str(e))
    msg = store_problem(G, u, r, full)
    if msg:
        bad.append(tag + ": " + msg)
    # each lifted level puts X_level in R (lem:tlift)
    span = span2(r["R"])
    for j in range(C.level_of(t) - level):
        if (1 << (G.m - 1 - j)) not in span:
            bad.append(tag + ": X on a lifted qubit is not in R")


def check_edge(C, r, ei, bad):
    t, level, q = r["target"], r["level"], C.q
    tag = "cell %d edge %d" % (C.ci, ei)
    G = C.group_on(C.n - level)
    w = C.W[r["w"]]
    a = C.edge_vec(t, r["x"], r["d"], w, level)
    b = C.edge_vec(t, r["min_x"], r["min"], n_mul(w, omega(G.q2, r["p"])), level)
    if a != b:
        bad.append(tag + ": input and output denote different states")
    try:
        msg = snf_problem(G, r["min_x"], r["min"], w, C.lifted(t, level))
        if msg:
            bad.append(tag + ": " + msg)
    except TooBig as e:
        partial("edge", tag, str(e))
    # lem:xzero: no X on a level the edge skips
    for j in range(C.level_of(t) - level):
        if (r["min_x"] >> (G.m - 1 - j)) & 1:
            bad.append(tag + ": an X-part on a skipped level")


def check_r4x(C, r, ri, bad):
    var, t0, t1, q = r["var"], r["t0"], r["t1"], C.q
    tag = "cell %d r4x %d" % (C.ci, ri)
    lam = C.W[r["w"]]
    Gc = C.group_on(C.n - var - 1)
    try:
        (un, zc), tw = r4_min(C, var, t0, t1, r["x"], r["d"], lam)
    except TooBig as e:
        partial("r4x", tag, str(e))
        return
    want = (r["star_x"], list(r["star"]), n_mul(lam, omega(Gc.q2, r["p"])))
    if (un[0], list(un[1]), un[2]) != want:
        bad.append(tag + ": the untwisted minimum is %s %s %s" % (un[0], un[1], n_complex(un[2])))
    if r["zc"] != zc:
        bad.append(tag + ": zc %d, the class gives %d" % (r["zc"], zc))
    skip = t0 == t1 and un[0] == 0 and not any(un[1]) and un[2] == ONE
    if bool(r["skip"]) != skip:
        bad.append(tag + ": skip")
    same = t0 == t1 and not skip
    if bool(r["same"]) != same:
        bad.append(tag + ": same")
    if same:
        twl = tw[0]
        wantw = (r["tw_x"], list(r["tw"]), n_mul(n_inv(lam), omega(Gc.q2, r["tw_p"])))
        if (twl[0], list(twl[1]), twl[2]) != wantw:
            bad.append(tag + ": the twisted minimum is %s %s %s" % (twl[0], twl[1], n_complex(twl[2])))
        if bool(r["twist"]) != label_less(twl, un):
            bad.append(tag + ": twist")
    elif r["tw_x"] or any(r["tw"]) or r["tw_p"] or r["twist"]:
        bad.append(tag + ": a twisted part without one target")
    # the class from its definition, untwisted part (x_l = 0), on small groups
    Gn = C.group_on(C.n - var)
    if Gn.size << Gn.m <= DIRECT_CLASS:
        dm = class_min_def(Gn, Gc, C.lifted(t0, var + 1), C.lifted(t1, var + 1), (r["x"], Gc.table(0, r["d"])), lam,
                           untwisted_only=True)
        STATS["class_def"] += 1
        if (dm[0], list(dm[1]), dm[2]) != (un[0], list(un[1]), un[2]):
            bad.append(tag + ": the untwisted class from its definition and the double coset differ")


def check_kp(C, r, ki, bad):
    var, t0, t1, q, k = r["var"], r["t0"], r["t1"], C.q, C.k
    tag = "cell %d kp %d" % (C.ci, ki)
    lv = var + 1
    Gc = C.group_on(C.n - lv)
    w0 = C.lifted(t0, lv)
    w1p = lab_apply(Gc, r["x"], r["d"], ONE, C.lifted(t1, lv))
    try:
        S0, S1 = stab(Gc, w0), stab(Gc, w1p)
    except TooBig as e:
        partial("kp", tag, str(e))
        return
    K = sorted(set(S0) & set(S1))
    for name in ("K", "Kp", "R0"):
        msg = rref_problem(r[name], Gc.m)
        if msg:
            bad.append(tag + ": %s: %s" % (name, msg))
    if span2(r["K"]) != set(K):
        bad.append(tag + ": K != R(S0) cap R(S1') by enumeration")
    T = Gc.T

    def top_set(S):
        if 0 not in S:
            return set()
        P, Dg = Gc.coords_many(0, S[0])
        return {tuple(int(a) for a in row[:T]) for row in Dg}
    B = {tuple(int(c) for c in (np.array(u) + np.array(w)) % q) for u in top_set(S0) for w in top_set(S1)}

    def delta(rr):
        s = (rr, S1[rr][0])
        u = (rr, S0[rr][0])
        g = el_mul(Gc, s, el_inv(Gc, u))
        return Gc.coords(g[0], g[1])
    D = {rr: delta(rr) for rr in K}
    Kp = {rr for rr in K if tuple(D[rr][2][:T]) in B}
    if span2(r["Kp"]) != Kp:
        bad.append(tag + ": K' != {r in K: pi_top(Delta(r)) in B} by enumeration")
    if len(r["parity"]) != len(r["Kp"]) or any(r["parity"][i] != D[rr][1] % 2 for i, rr in enumerate(r["Kp"]) if rr in D):
        bad.append(tag + ": parity")
    R0 = {rr for rr in Kp if D[rr][1] % 2 == 0}
    if span2(r["R0"]) != R0:
        bad.append(tag + ": R0 != the even part of K' by enumeration")
    zc = 2 * q if any(D[rr][1] % 2 for rr in Kp) else q
    if r["zc"] != zc:
        bad.append(tag + ": zc")
    # R0 against the node stabiliser, by its definition (x_l = 0), where affordable
    Gn = C.group_on(C.n - var)
    try:
        Sv = stab(Gn, w0 + w1p)
        top = 1 << Gc.m
        if {x for x in Sv if not x & top} != R0:
            bad.append(tag + ": R0 != R(v) cap {x_l = 0} of the enumerated node stabiliser")
        STATS["kp_node_enum"] += 1
    except TooBig:
        pass
    # lem:kp-two: K_{j+1} = {r in K_j : red_2(pi_top Delta(r)) in 2^(j+1) A_2 + B_2}
    alpha, o = 0, q
    while o % 2 == 0:
        o //= 2
        alpha += 1
    rounds = []
    if alpha and T and K != [0]:
        Q2 = 1 << alpha
        B2 = {tuple(a % Q2 for a in b) for b in B}
        Kj = set(K)
        for j in range(alpha):
            step = 1 << (j + 1)
            Nj = {tuple((step * a + b) % Q2 for a, b in zip(av, bv)) for av in itertools.product(range(Q2 // math.gcd(step, Q2) if step < Q2 else 1), repeat=T) for bv in B2}
            nxt = {rr for rr in Kj if tuple(a % Q2 for a in D[rr][2][:T]) in Nj}
            rounds.append([int(math.log2(len(Kj))), int(math.log2(len(nxt)))])
            Kj = nxt
    if r["rounds"] != rounds:
        bad.append(tag + ": rounds %s, by lem:kp-two %s" % (r["rounds"], rounds))
    # lem:kp-odd: characters chi_a on K, the cut blocks
    cut = 0
    if o > 1 and T and K != [0]:
        Bo = {tuple(a % o for a in b) for b in B}
        chars = {}
        for a in range(T):
            psi = tuple(bin(Gc.mask[a] & rr).count("1") % 2 for rr in K)
            chars.setdefault(psi, []).append(a)
        for psi, cols in sorted(chars.items()):
            if not any(psi):
                continue
            neg = [rr for rr, s in zip(K, psi) if s]
            vals = set()
            for rr in neg:
                vals.add(tuple(D[rr][2][a] % o if a in cols else 0 for a in range(T)) in Bo)
            assert len(vals) == 1, "lem:kp-odd (ii): not constant off the kernel"
            if not vals.pop():
                cut += 1
    if r["oddcut"] != cut:
        bad.append(tag + ": oddcut %d, by lem:kp-odd %d" % (r["oddcut"], cut))
    if bool(r["same"]) != (t0 == t1):
        bad.append(tag + ": same")


def check_mk(C, r, mi, bad):
    var, q, n, k = r["var"], C.q, C.n, C.k
    tag = "cell %d mk %d" % (C.ci, mi)
    lv = var + 1
    half = 1 << (n - lv)
    Gc = C.group_on(n - lv)
    G = C.group_on(n - var)
    lo = [ZERO] * half if r["low"] == ZEROE else C.edge_vec(r["low"], r["low_x"], r["low_d"], C.W[r["low_w"]], lv)
    hi = [ZERO] * half if r["high"] == ZEROE else C.edge_vec(r["high"], r["high_x"], r["high_d"], C.W[r["high_w"]], lv)
    s = lo + hi
    two = r["low"] not in (ZEROE, LEAF) and r["high"] not in (ZEROE, LEAF) and r["low"] != r["high"]
    for which in ("lt", "gt"):
        o = r[which]
        t2 = "%s %s" % (tag, which)
        if o["root"] == ZEROE:
            if not is_zero_vec(s) or o["dec"] != ME_ZERO:
                bad.append(t2 + ": a zero root")
            continue
        made = o["dec"] in (ME_DEAD_LOW, ME_DEAD_HIGH, ME_NODE, ME_SWAP, ME_SAME, ME_TWIST)
        if made:
            nv = C.node_vec(var, o["lo"], o["hi"], o["hi_x"], o["hi_d"], C.W[o["hi_w"]])
            if o["root"] not in (NEWN,):
                lr = C.nodes[o["root"]] if o["root"] >= 0 else None
                if lr is None or (lr["var"], lr["low"], lr["high"], lr["high_x"], list(lr["high_d"]), lr["high_w"]) != \
                        (var, o["lo"], o["hi"], o["hi_x"], list(o["hi_d"]), o["hi_w"]):
                    bad.append(t2 + ": the node made is not the list's node %d" % o["root"])
            rootvec = nv
        else:
            if o["root"] == NEWN:
                bad.append(t2 + ": a new node from a call that makes none")
                continue
            rootvec = C.lifted(o["root"], var)
        if lab_apply(G, o["root_x"], o["root_d"], C.W[o["root_w"]], rootvec) != s:
            bad.append(t2 + ": the root edge does not denote |0>low + |1>high")
        try:
            msg = snf_problem(G, o["root_x"], o["root_d"], C.W[o["root_w"]], rootvec)
            if msg:
                bad.append(t2 + ": root label " + msg)
        except TooBig as e:
            partial("mk", t2, "root label: " + str(e))
        # dec from the inputs
        z0, z1 = r["low"] == ZEROE, r["high"] == ZEROE
        try:
            if z0 and z1:
                want = {ME_ZERO}
            elif z0:
                want = {ME_DEAD_LOW}
            elif z1:
                want = {ME_DEAD_HIGH}
            elif (r["low"], r["low_x"], list(r["low_d"]), r["low_w"]) == (r["high"], r["high_x"], list(r["high_d"]), r["high_w"]):
                want = {ME_EQUAL}
            elif skippable(G, s):
                want = {ME_SKIP}
            elif equivalent(Gc, lo, hi):
                want = {ME_SAME, ME_TWIST}
            else:
                want = {ME_NODE, ME_SWAP}
        except TooBig as e:
            partial("mk", t2, "dec: " + str(e))
            continue
        if o["dec"] not in want:
            bad.append(t2 + ": dec %d, by definition %s" % (o["dec"], sorted(want)))
            continue
        if made:
            if o["dec"] in (ME_DEAD_LOW, ME_DEAD_HIGH):
                live = r["high"] if z0 else r["low"]
                if o["lo"] != live or o["hi"] != ZEROE:
                    bad.append(t2 + ": the dead node is not (I -> live, zero)")
                continue
            # R2 in this outcome's order: lt puts the low input's target first, gt the high one's (the leaf least always)
            first = r["low"] if which == "lt" else r["high"]
            if r["high"] == LEAF and r["low"] != LEAF:
                first = LEAF
            if r["low"] == LEAF:
                first = LEAF
            if o["dec"] in (ME_NODE, ME_SWAP):
                exp_lo = first
                exp_dec = ME_NODE if exp_lo == r["low"] else ME_SWAP
                if o["lo"] != exp_lo or o["dec"] != exp_dec:
                    bad.append(t2 + ": R2: low target %d, dec %d" % (o["lo"], o["dec"]))
            elif o["lo"] != o["hi"]:
                bad.append(t2 + ": one target, two children")
            # R4 on the node made, and TWIST from the input label's two candidates
            try:
                (un, _), tw = r4_min(C, var, o["lo"], o["hi"], o["hi_x"], o["hi_d"], C.W[o["hi_w"]])
                best = un if tw is None or not label_less(tw[0], un) else tw[0]
                if (best[0], list(best[1]), best[2]) != (o["hi_x"], list(o["hi_d"]), C.W[o["hi_w"]]):
                    bad.append(t2 + ": R4 of the node made")
                if o["dec"] in (ME_SAME, ME_TWIST):
                    # L1 = A^-1 B, as a map, with its scalar
                    A = (r["low_x"], Gc.table(0, r["low_d"]))
                    Bm = (r["high_x"], Gc.table(0, r["high_d"]))
                    L1 = el_mul(Gc, el_inv(Gc, A), Bm)
                    c = Gc.coords(L1[0], L1[1])
                    lam1 = n_mul(n_mul(C.W[r["high_w"]], n_inv(C.W[r["low_w"]])), omega(Gc.q2, c[1]))
                    (u1, _), w1 = r4_min(C, var, o["lo"], o["hi"], c[0], list(c[2]), lam1)
                    if (o["dec"] == ME_TWIST) != label_less(w1[0], u1):
                        bad.append(t2 + ": TWIST and SAME against the two candidates")
            except TooBig as e:
                partial("mk", t2, "R4: " + str(e))
    if not two and r["lt"] != r["gt"]:
        bad.append(tag + ": two outcomes where the order cannot matter")


def check_literals(J, bad):
    """The worked examples against the outcomes design_m4.md states for them (1.9, and XS4 of 7.1 for issue 4), and the
    header's promise that the root node of each "ex:" state with two live edges over children below the leaf has one
    r4x and one kp record on its own children and high label.  Returns the number of literal facts checked."""
    by = {}
    for r in J["state"]:
        if r["family"].startswith("ex:"):
            by.setdefault(r["family"], []).append(r)
    W1 = 1                                              # weight index of the value 1
    nchk = [0]

    def node_of(r):
        c = J["cell"][r["cell"]]
        return c, J["node"][c["node"] + r["root"]] if r["root"] >= 0 else None

    def recs_of(kind, c, nd, with_w):
        rs = J[kind][c[kind]:c[kind] + c["n" + kind]]
        return [x for x in rs if (x["var"], x["t0"], x["t1"], x["x"], list(x["d"])) ==
                (nd["var"], nd["low"], nd["high"], nd["high_x"], list(nd["high_d"])) and (not with_w or x["w"] == nd["high_w"])]

    def want(cond, msg):
        nchk[0] += 1
        if not cond:
            bad.append("literal: " + msg)
    # every root of a worked example with two live edges below the leaf has its r4x and kp record
    for fam, rs in sorted(by.items()):
        for r in rs:
            c, nd = node_of(r)
            if nd is None or nd["low"] == ZEROE or nd["high"] == ZEROE or nd["var"] >= c["n"] - 1:
                continue
            want(len(recs_of("kp", c, nd, False)) == 1 and len(recs_of("r4x", c, nd, True)) == 1,
                 "%s: the root node's kp and r4x records" % fam)

    def one(fam):
        rs = by.get(fam, [])
        want(len(rs) == 1, "%s: one state" % fam)
        return rs[0] if rs else None
    # issue 4 (a), exa:omega2q (a): one target for both labels; K' = {0, X_a}, parity 1, R0 = {0}, Z_C = <omega_4>
    a, ai = one("ex:omega2q_a"), one("ex:omega2q_a_i")
    if a and ai:
        want(a["root"] == ai["root"] and a["cell"] == ai["cell"], "exa:omega2q (a): one target")
        want(a["root_x"] == 0 and ai["root_x"] == 2, "exa:omega2q (a): roots I and X_1 (times a diagonal part)")
        c, nd = node_of(a)
        kp, r4 = recs_of("kp", c, nd, False), recs_of("r4x", c, nd, True)
        want(len(kp) == 1 and (kp[0]["Kp"], kp[0]["parity"], kp[0]["R0"], kp[0]["zc"]) == ([2], [1], [], 4),
             "issue 4 (a): K' = span{X_a}, parity [1], R0 = {0}, zc 4")
        want(len(r4) == 1 and r4[0]["zc"] == 4, "exa:omega2q (a): Z_C = <omega_4> in R4X")
    # issue 4 (b): K = span{X_aX_b}, K' = {0}, rounds (1, 1), (1, 0)
    b = one("ex:issue4b")
    if b:
        c, nd = node_of(b)
        kp = recs_of("kp", c, nd, False)
        want(len(kp) == 1 and (kp[0]["K"], kp[0]["Kp"], kp[0]["rounds"]) == ([3], [], [[1, 1], [1, 0]]),
             "issue 4 (b): K = span{X_aX_b}, K' = {0}, rounds (1,1), (1,0)")
    # exa:prop14-fails (c): the two states are equivalent, roots I and X_1 with one weight
    p, m = one("ex:prop14c_plus"), one("ex:prop14c_minus")
    if p and m:
        want(p["root"] == m["root"] and (p["root_x"], m["root_x"]) == (0, 1) and p["root_w"] == m["root_w"],
             "exa:prop14-fails (c): one target, roots I and X_1")
    # exa:prop14-fails (b): the child |0> + i|1> stores R = {X_1} with the fibre element w_4^3 Z X = Y (odd phase digit)
    pb = one("ex:prop14b")
    if pb:
        c, nd = node_of(pb)
        ch = J["node"][c["node"] + nd["low"]] if nd and nd["low"] >= 0 else None
        want(ch is not None and nd["low"] == nd["high"] and ch["R"] == [1] and ch["fib"] == [[1, 3, [1]]],
             "exa:prop14-fails (b): the child's store R = {X}, fibre (3, [1], X)")
    # exa:omega2q (c) at q = 2: high label omega_8 X, no element with x_l = 1
    oc = one("ex:omega2q_c")
    if oc:
        c, nd = node_of(oc)
        w8 = ((Fr(0), Fr(1, 2)), (Fr(0), Fr(1, 2)), 0)
        want(nd["high_x"] == 1 and nd["high_d"] == [0] and J["_w"][nd["high_w"]] == w8
             and not any(x >> 1 & 1 for x in nd["R"]), "exa:omega2q (c): high label omega_8 X, no x_l = 1")
    # issue 9: |00> + |11> at (1,2,X): the high label is X with scalar 1
    i9 = one("ex:issue9")
    if i9:
        c, nd = node_of(i9)
        want(nd["high_x"] == 1 and nd["high_w"] == W1 and not any(nd["high_d"]), "issue 9: high label X_1")
    # ME2 with X: one node for |1>|+> and |0>|+>, roots X_0 and I; store L = [R_0], R = {X_1}
    lo, hi = one("ex:me2_low"), one("ex:me2_high")
    if lo and hi:
        c, nd = node_of(lo)
        want(lo["root"] == hi["root"] and (lo["root_x"], hi["root_x"]) == (2, 0) and nd["high"] == ZEROE
             and nd["rows"] == [[1, 0, 0]] and nd["R"] == [1], "ME2 with X: one node, roots X_0 and I")
    # R2: the root's two children are distinct nodes in creation order
    r2 = one("ex:r2")
    if r2:
        c, nd = node_of(r2)
        want(0 <= nd["low"] < nd["high"], "R2: low target before high target")
    return nchk[0] + check_tbx_rows(bad)


# The rows of design_m4.md 1.9 that decide a flag word: TBX4's B, C, D (its integer test fires on B only), K and K4
# (the test passes, but the child is not known to have T_0) and the rho_read row (an edge to the leaf that skips a
# level).  A node is (var, low, high, x, d, w, word): the high edge's label in the records' form (x and d of the group
# read at var + 1, its top-most qubit the highest bit of x, the digits over the sets of order (15)), w an index into
# TBX_W, and the word the rule must give.  The top node is last; its word is the one 1.9 states, and so is t's in K and
# K4; the words of the nodes below are design 2.7's table applied by hand.
TBX_W = [ZERO, ONE, ((Fr(2), Fr(0)), Z2, 0)]
TBX_BCD = [(2, LEAF, ZEROE, 0, [], 0, 2),            # |0> on qubit 2: rho by its live edge (TBX2)
           (2, LEAF, LEAF, 0, [], 2, 1),             # |0> + 2|1>: KT_0, no rho (no top set at level 3)
           (1, 0, 1, 0, [0], 1, 3)]                  # w = (1, 0, 1, 2): KT_0 (TB3), rho through |0> (TBX3)
TBX_ROWS = [
    # name, (n, k, q), the nodes, the top's square test (None: not stated), R(v) of the top node, its amplitudes
    ("B", (3, 0, 4), TBX_BCD + [(0, 2, 2, 0, [1, 0], 1, 3)], True, {0},
     [1, 0, 1, 2, 1, 0, 1j, 2j]),
    ("C", (3, 0, 4), TBX_BCD + [(0, 2, 2, 2, [1, 0], 1, 1)], False, {0, 6},
     [1, 0, 1, 2, 1, 2, 1j, 0]),
    ("D", (3, 0, 4), TBX_BCD + [(0, 2, 2, 0, [2, 0], 1, 1)], False, {0, 4},
     [1, 0, 1, 2, 1, 0, -1, -2]),
    ("K", (5, 0, 4), [(4, LEAF, ZEROE, 0, [], 0, 2),          # |0> on qubit 4
                      (3, 0, ZEROE, 0, [0], 0, 2),            # |00> on qubits 3, 4
                      (2, 1, ZEROE, 0, [0, 0], 0, 2),         # |000> on qubits 2 to 4
                      (3, 0, 0, 1, [0], 1, 0),                # |00> + |11> on qubits 3, 4
                      (2, 3, 3, 1, [0, 0], 1, 0),             # the even-weight state on qubits 2 to 4
                      (1, 2, 4, 0, [0, 0, 0], 1, 2),          # t: rho only
                      (0, 5, 5, 0, [0, 1, 1, 1], 1, 0)], True, {0, 16},
     [1 if y in (0, 8, 11, 13, 14, 16, 24) else -1 if y in (27, 29, 30) else 0 for y in range(32)]),
    ("K4", (4, 0, 4), [(3, LEAF, ZEROE, 0, [], 0, 2),         # |0> on qubit 3
                       (2, 0, ZEROE, 0, [0], 0, 2),           # |00> on qubits 2, 3
                       (2, 0, 0, 1, [0], 1, 0),               # |00> + |11> on qubits 2, 3
                       (1, 1, 2, 1, [0, 0], 1, 2),            # t = |000> + |101> + |110>: rho only
                       (0, 3, 3, 4, [0, 1, 3], 1, 0)], True, {0, 12},
     [1, 0, 0, 0, 0, 1, 1, 0, 0, -1j, 1j, 0, 1, 0, 0, 0]),
    ("rho_read", (2, 0, 4), [(0, LEAF, LEAF, 0, [1], 1, 1)], None, {0, 3},
     [1, 1, 1, 1j]),
]


def check_tbx_rows(bad):
    """TBX_ROWS, which no fixture record holds (on the fixtures TBX4's test is evaluated on 10 nodes and fires on none,
    design_m4.md 2.7), so that the rule's every branch meets a word the design states: each row's top node denotes 1.9's
    amplitudes; tbx_rule gives every node its word; square_has_top_digit on the top label answers as 2.7 says where it
    says; R(v) of the top node, by enumeration, is 1.9's; and no word sets a bit the node's exact stabiliser contradicts.
    Returns the number of facts checked."""
    nchk = 0
    for name, (n, k, q), rows, square, R, amps in TBX_ROWS:
        nodes = [dict(var=v, low=lo, high=hi, high_x=x, high_d=d, high_w=w, flags=f) for v, lo, hi, x, d, w, f in rows]
        C = Ctx({"_w": TBX_W}, -1, {"n": n, "k": k, "q": q}, nodes)
        tag = "literal: TBX row %s, (%d,%d,%d,X)" % (name, n, k, q)
        top = len(nodes) - 1
        want = [((Fr(int(a.real)), Fr(0)), (Fr(int(a.imag)), Fr(0)), 0) if a else ZERO for a in map(complex, amps)]
        nchk += 1
        if C.state(top) != want:
            bad.append(tag + ": the top node does not denote the design's amplitudes")
            continue
        for t, r in enumerate(nodes):
            G = C.group_on(n - r["var"])
            S = stab(G, C.state(t))
            nchk += 2
            got = tbx_rule(C, r)
            if got != r["flags"]:
                bad.append(tag + ": node %d: the rule gives %d, the design %d" % (t, got, r["flags"]))
            for msg in unsound_bits(C, G, S, r["flags"]):
                bad.append(tag + ": node %d: the design's word is unsound: %s" % (t, msg))
            if t == top:
                nchk += 1
                if set(S) != R:
                    bad.append(tag + ": R(v) of the top node is %s, the design's %s" % (sorted(set(S)), sorted(R)))
        if square is not None:
            nchk += 1
            r = nodes[top]
            if square_has_top_digit(C, r["var"], r["high_x"], r["high_d"]) != square:
                bad.append(tag + ": the integer test of cor:trivX (b) on the top label does not answer %s" % square)
    return nchk


KINDS = ("state", "node", "lift", "edge", "r4x", "kp", "mk")
CHECK = {"state": check_state, "lift": check_lift, "edge": check_edge, "r4x": check_r4x, "kp": check_kp, "mk": check_mk}
STATS = {"class_def": 0, "kp_node_enum": 0}


def check_cell(J, ci, sel=None, cell=None, recs=None):
    c = cell or J["cell"][ci]
    get = lambda kind: (recs[kind] if recs and kind in recs else J[kind][c[kind]:c[kind] + c["n" + kind]])
    C = Ctx(J, ci, c, get("node"))
    bad = []
    done = {}
    for kind in KINDS:
        rs = get(kind)
        idx = range(len(rs)) if sel is None else sel[kind]
        done[kind] = len(idx)
        for i in idx:
            try:
                if kind == "node":
                    check_node(C, i, bad)
                else:
                    CHECK[kind](C, rs[i], i, bad)
            except TooBig as e:
                partial(kind, "cell %d %s %d" % (ci, kind, i), str(e))
            except Exception as e:                      # a record that crashes a check has failed it
                bad.append("cell %d %s %d: %s: %s" % (ci, kind, i, type(e).__name__, e))
    if sel is None or sel.get("table"):
        check_table(C, bad, get("state"))
    return bad, done


def load(path):
    with open(path) as f:
        J = json.load(f)
    J["_w"] = [from_row(r) for r in J["w"]]
    return J


def sample(J, frac, seed):
    """Per cell and kind, a seeded sample: at least one record where the cell has any, and at least frac overall."""
    rng = random.Random(seed)
    sel = {}
    for ci, c in enumerate(J["cell"]):
        sel[ci] = {"table": False}
        for kind in KINDS:
            n = c["n" + kind]
            want = min(n, max(1 if n else 0, int(math.ceil(frac * n))))
            sel[ci][kind] = sorted(rng.sample(range(n), want))
    return sel


def dump(J, path):
    """The canonical text dump of every record, as fixture-check/check_m4_header.c prints it from the header."""
    L = []
    for f in J["family"]:
        L.append("family %s" % f)
    for w in J["w"]:
        L.append("w %d %d %d %d %d %d" % tuple(w))
    for c in J["cell"]:
        L.append("cell " + " ".join(str(c[k]) for k in ("n", "k", "q", "state", "nstate", "node", "nnode", "lift", "nlift",
                                                         "edge", "nedge", "r4x", "nr4x", "kp", "nkp", "mk", "nmk")))
    A = lambda a: "[" + " ".join(str(int(v)) for v in a) + "]"

    def st(r):
        return "st %s R %s fib %s" % (A([v for row in r["rows"] for v in row]), A(r["R"]),
                                      A([v for x, p, d in r["fib"] for v in [x, p] + list(d)]))
    for r in J["state"]:
        L.append("state %d %d %s %d %d %s %s %s %s %s" % (r["cell"], J["family"].index(r["family"]), A(r["amps"]), r["root"],
                                                         r["root_x"], A(r["root_d"]), r["root_w"], A(r["stored"]), A(r["quasi"]), A(r["dec"])))
    for r in J["node"]:
        L.append("node %d %d %d %d %d %d %s %d %s" % (r["cell"], r["var"], r["flags"], r["low"], r["high"], r["high_x"],
                                                     A(r["high_d"]), r["high_w"], st(r)))
    for r in J["lift"]:
        L.append("lift %d %d %d %s" % (r["cell"], r["node"], r["level"], st(r)))
    for r in J["edge"]:
        L.append("edge %d %d %d %d %s %d %d %s %d" % (r["cell"], r["target"], r["level"], r["x"], A(r["d"]), r["w"], r["min_x"],
                                                     A(r["min"]), r["p"]))
    for r in J["r4x"]:
        L.append("r4x %d %d %d %d %d %s %d %d %s %d %d %d %d %d %s %d %d" % (
            r["cell"], r["var"], r["t0"], r["t1"], r["x"], A(r["d"]), r["w"], r["star_x"], A(r["star"]), r["p"], r["zc"], r["skip"],
            r["same"], r["tw_x"], A(r["tw"]), r["tw_p"], r["twist"]))
    for r in J["kp"]:
        L.append("kp %d %d %d %d %d %s %d %s %s %s %s %d %s %d" % (
            r["cell"], r["var"], r["t0"], r["t1"], r["x"], A(r["d"]), r["same"], A(r["K"]), A(r["Kp"]), A(r["parity"]), A(r["R0"]),
            r["zc"], A([v for p in r["rounds"] for v in p]), r["oddcut"]))

    def oc(o):
        return "%d %d %d %s %d %d %d %d %s %d" % (o["dec"], o["root"], o["root_x"], A(o["root_d"]), o["root_w"], o["lo"], o["hi"],
                                                 o["hi_x"], A(o["hi_d"]), o["hi_w"])
    for r in J["mk"]:
        L.append("mk %d %d %d %d %s %d %d %d %s %d | %s | %s" % (
            r["cell"], r["var"], r["low"], r["low_x"], A(r["low_d"]), r["low_w"], r["high"], r["high_x"], A(r["high_d"]), r["high_w"],
            oc(r["lt"]), oc(r["gt"])))
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")


def corrupt(r, kind, rng, J):
    """One field of the record changed, to a value the checks must reject."""
    r = copy.deepcopy(r)
    choices = {
        "state": ["root_w", "stored", "quasi", "dec", "root_d"],
        "node": ["flags", "high_w", "rows", "fib", "R"],
        "lift": ["rows", "fib", "R"],
        "edge": ["min", "p", "min_x"],
        "r4x": ["star", "p", "zc", "twist", "skip"],
        "kp": ["K", "Kp", "parity", "R0", "zc", "rounds", "oddcut"],
        "mk": ["lt_root_w", "gt_dec", "lt_hi_w"],
    }[kind]
    f = choices[rng.randrange(len(choices))]
    if f in ("root_w", "high_w", "w"):
        r[f] = (r[f] + 1) % len(J["w"]) or 2
    elif f in ("stored", "quasi"):
        r[f][rng.randrange(len(r[f]))] += 1
    elif f == "dec":
        i = rng.randrange(len(r[f]))
        r[f][i] = (r[f][i] + 1) % 8
    elif f in ("root_d", "min", "star"):
        if r[f]:
            i = rng.randrange(len(r[f]))
            r[f][i] += 1
        else:
            r["p" if f != "root_d" else "root_w"] = (r.get("p", r.get("root_w", 0)) + 1)
    elif f == "flags":
        # any bit of the word: KT_0 .. KT_k and rho
        r[f] ^= 1 << rng.randrange(J["cell"][r["cell"]]["k"] + 2)
    elif f == "rows":
        if r[f]:
            r[f] = r[f][:-1]
        else:
            r["fib"] = r["fib"] + [[0, 0, [0] * 0]] if False else r["fib"]
            r["R"] = r["R"] + [1] if not r["R"] else r["R"][:-1]
    elif f in ("fib",):
        if r[f]:
            x, p, d = r[f][0]
            r[f][0] = [x, (p + 1), d]
        else:
            r["R"] = [1]
    elif f in ("R", "K", "Kp", "R0"):
        r[f] = r[f][:-1] if r[f] else [1]
    elif f == "p":
        r[f] += 1
    elif f == "min_x":
        r[f] ^= 1
    elif f in ("zc",):
        r[f] = 1 if r[f] != 1 else 2
    elif f in ("twist", "skip"):
        r[f] ^= 1
    elif f == "parity":
        r[f] = [b ^ 1 for b in r[f]] if r[f] else [1]
    elif f == "rounds":
        r[f] = r[f] + [[1, 1]]
    elif f == "oddcut":
        r[f] += 1
    elif f == "lt_root_w":
        r["lt"] = dict(r["lt"], root_w=(r["lt"]["root_w"] + 1) % len(J["w"]) or 2)
    elif f == "lt_hi_w":
        r["lt"] = dict(r["lt"], dec=(r["lt"]["dec"] + 1) % 9)
    elif f == "gt_dec":
        r["gt"] = dict(r["gt"], dec=(r["gt"]["dec"] + 1) % 9)
    return r, f


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--json", default=DEFAULT_JSON)
    ap.add_argument("--frac", type=float, default=None)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--self-test", type=int, default=0)
    ap.add_argument("--dump", default=None)
    ap.add_argument("--dump-only", action="store_true", help="write the dump and check nothing")
    ap.add_argument("--cells", default="", help="comma-separated cell indices, for a pilot")
    ap.add_argument("--literals-only", action="store_true", help="check the worked examples only")
    args = ap.parse_args()
    t_start = time.time()
    J = load(args.json)
    print("verify_m4_fixtures.py: %s, %d cells, records %s" % (args.json, len(J["cell"]), {k: len(J[k]) for k in KINDS}), flush=True)
    if args.dump:
        dump(J, args.dump)
        print("dump written to %s" % args.dump)
        if args.dump_only:
            return
    sel = sample(J, args.frac, args.seed) if args.frac is not None else None
    cells = range(len(J["cell"])) if not args.cells else [int(c) for c in args.cells.split(",")]
    total_bad = []
    lit_bad = []
    try:
        nlit = check_literals(J, lit_bad)
    except Exception as e:                              # a worked example that crashes the check has failed it
        nlit = 0
        lit_bad.append("literal: %s: %s" % (type(e).__name__, e))
    print("worked examples against design_m4.md 1.9 and XS4: %d facts checked, %d wrong" % (nlit, len(lit_bad)), flush=True)
    for b in lit_bad:
        print("    " + b)
    total_bad += lit_bad
    if args.literals_only:
        sys.exit(1 if lit_bad else 0)
    checked = {k: 0 for k in KINDS}
    for ci in cells:
        t0 = time.time()
        for cache in (_REL, _STAB, _SKIP):
            cache.clear()
        bad, done = check_cell(J, ci, None if sel is None else sel[ci])
        for k in KINDS:
            checked[k] += done[k]
        c = J["cell"][ci]
        nkq = tuple(c[f] for f in ("n", "k", "q"))
        print("  cell %2d, (n, k, q) = (%d, %d, %d): checked %s, %d problems, %.1f s" % ((ci,) + nkq + (done, len(bad), time.time() - t0)), flush=True)
        for b in bad[:20]:
            print("    " + b)
        total_bad += bad
    npart = {k: len(v) for k, v in PARTIAL.items()}
    print("records checked by kind: %s; of these, records where some check was cut (an enumeration above the caps): %s"
          % (checked, npart))
    for kind in sorted(PARTIAL):
        for tag in sorted(PARTIAL[kind]):
            print("  partial %s: %s: %s" % (kind, tag, "; ".join(sorted(set(PARTIAL[kind][tag])))))
    frac_full = {k: (checked[k] - len(PARTIAL.get(k, {}))) / max(1, len(J[k])) for k in KINDS}
    print("fraction of each kind with every check run on the record: %s" % {k: round(v, 3) for k, v in frac_full.items()})
    STATS["frac_full"] = frac_full
    print("class from its definition compared with the double cosets on %d nodes and records; R0 against the enumerated node "
          "stabiliser on %d kp records" % (STATS["class_def"], STATS["kp_node_enum"]))
    if args.self_test:
        rng = random.Random(args.seed + 1000)
        caught = missed = skipped_partial = 0
        for kind in KINDS:
            cand = [(ci, i) for ci, c in enumerate(J["cell"]) for i in range(c["n" + kind]) if ci in set(cells)]
            rng.shuffle(cand)
            n_ok = 0
            for ci, i in cand:
                if n_ok >= args.self_test:
                    break
                c = J["cell"][ci]
                recs = {kk: list(J[kk][c[kk]:c[kk] + c["n" + kk]]) for kk in KINDS}
                selc = {kk: [] for kk in KINDS}
                selc[kind] = [i]
                selc["table"] = False
                # only records whose every check runs: a record with a cut check is listed as partial, not verified
                saved = copy.deepcopy(PARTIAL)
                PARTIAL.clear()
                check_cell(J, ci, selc, recs=recs)
                was_partial = bool(PARTIAL)
                PARTIAL.clear()
                PARTIAL.update(saved)
                if was_partial:
                    skipped_partial += 1
                    continue
                rc, f = corrupt(recs[kind][i], kind, rng, J)
                if rc == recs[kind][i]:
                    continue
                recs[kind][i] = rc
                saved = copy.deepcopy(PARTIAL)
                bad, _ = check_cell(J, ci, selc, recs=recs)
                PARTIAL.clear()
                PARTIAL.update(saved)
                n_ok += 1
                if bad:
                    caught += 1
                else:
                    missed += 1
                    print("  self-test: corrupting %s %s of cell %d record %d was not caught" % (kind, f, ci, i))
        print("self-test: %d corruptions caught, %d missed (records with a cut check passed over: %d)"
              % (caught, missed, skipped_partial))
        if missed:
            total_bad.append("self-test missed %d" % missed)
    print("problems: %d; %.1f s" % (len(total_bad), time.time() - t_start))
    if total_bad:
        sys.exit(1)


if __name__ == "__main__":
    main()
