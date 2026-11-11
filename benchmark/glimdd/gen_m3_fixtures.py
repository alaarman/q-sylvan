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
gen_m3_fixtures.py: fixtures for the M3 tests of the generalised LIMDD
(test_limdd_gen_stab, test_limdd_gen_canon), the diagonal family G(k,q) with
skipping. The answers are those of FRBuilderAlg in glimdd_ref.py (line 4159;
make_edge 4214), the Python script that accompanies the note
glimdd-fully-reduced.tex; they are written to a C header and a JSON twin:

    test/limdd_gen_m3_fixtures.h          C, data only, for #include in the ctests
    DIR/limdd_gen_m3_fixtures.json        the same records, for scripts (--json DIR)

    python3.11 -B -I benchmark/glimdd/gen_m3_fixtures.py [--ref PATH] [--seed S]
                                                         [--out-dir DIR] [--json DIR]

glimdd_ref.py is not in this repository; --ref names it (default: the m2 snapshot
in the session archive).  It imports nothing but numpy and that file, whose
SHA-256 it checks and records.  The same seed gives byte-identical files, which
still name export_m3_fixtures.py, this script's name in the archive: --seed
20261106 must reproduce the data part of the header in test/ byte for byte.
benchmark/glimdd/verify_m3_fixtures.py --json FILE checks the JSON twin
independently.  Its helpers are its own wording, and of that file it calls
FRBuilderAlg, lift_store through lstore (4177, 4121), coset_min (4139),
r4min_class (3830) and, as a cross-check where the group is small, FRBuilder
(2947).  Everything written is an exact integer: FRBuilderAlg computes scalars
in floats, so this script runs an exact shadow in Q(zeta_8) x <omega_3> beside
it and asserts agreement at every call.  The same seed gives byte-identical
files.  Two things do not come from the reference, and the verifier checks both from
the definitions: the flag words, by design_m3.md 2.5's rule, as the reference keeps
only exact bits; and j on the r4 records with exact = 1, by exact sign tests, as
its best_exponent (3793) reads doubles, which get those values wrong.

What it pins (design_m3.md 7.6 says how these enter the tree and which part
reads which kind): normal
forms of stabiliser stores, canonical root labels, skip decisions, per-level
stored and quasi counts, on inputs covering the 54 cells of the gate's grid
(design_verification.md 2.1).  What C can brute-force at test time is left out:
no exhaustive alphabets, no class or orbit listings.  So small cells get a few
records and the cells where the C oracle is expensive get most of them.

Checks made before anything is written:
  - every MakeEdge result denotes its residual exactly, in exact arithmetic, and
    its float scalar agrees with the exact one within 1e-9;
  - a node reached again from another residual has the same exact state;
  - every interior edge of a new node denotes the node's exact halves;
  - where |G(n,k,q)| <= BRUTE_MAX, the brute-force FRBuilder on the same states
    gives the same root edges and the same table (design 1.6, ref_alg_vs_brute).
"""

import argparse
import hashlib
import importlib.util
import itertools
import json
import math
import os
import sys
from fractions import Fraction as Fr

# one thread for numpy's linear algebra, unless the caller has chosen; these must be set before numpy is imported
os.environ.update({name: os.environ.get(name, "1") for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")})
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402 (after the thread limits)

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_REF = os.path.expanduser(
    "~/Documents/wip/q-sylvan-session-archive/2026-11-04/glimdd/m2/ref_snapshot/glimdd_ref.py")
DEFAULT_OUT_DIR = os.path.normpath(os.path.join(HERE, "..", "..", "test"))
SNAP_SHA256 = "3a272a263e9e4d943bc904018bb90bf90f360c13ea9c6c1afac0b7112db850c9"
BASENAME = "limdd_gen_m3_fixtures"
DEFAULT_SEED = 20261106
HEADER_LIMIT = 300000                   # bytes; the task's limit
BRUTE_MAX = 40000                       # the brute-force FRBuilder cross-check up to this group size
TOL = 1e-9

LEAF = -1
ZERO_EDGE = -2
# The MakeEdge step a call ends in, by the step ids of design_m3.md 1.2.
ME_ZERO, ME_DEAD_LOW, ME_DEAD_HIGH, ME_EQUAL, ME_SKIP, ME_NODE = range(6)
ME_NAMES = ("ZERO", "DEAD_LOW", "DEAD_HIGH", "EQUAL", "SKIP", "NODE")


def load_ref(path):
    with open(path, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    if sha != SNAP_SHA256:
        raise SystemExit("snapshot sha256 %s, expected %s" % (sha, SNAP_SHA256))
    spec = importlib.util.spec_from_file_location("glimdd_ref", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# exact scalars: x * omega_3^t with x in Q(zeta_8), a tuple (c0, c1, c2, c3, t)
# in the basis 1, z, z^2, z^3 with z = exp(2 pi i / 8), z^4 = -1.  omega_3 is not
# in Q(zeta_8), so a nonzero value has one such form.  Products and inverses
# stay in the form; sums only arise between values of one t (gates, t = 0).
# ---------------------------------------------------------------------------

F0 = Fr(0)
ZERO = (F0, F0, F0, F0, 0)
ONE = (Fr(1), F0, F0, F0, 0)
SQRT3_2 = math.sqrt(3.0) / 2.0
SQRT1_2 = math.sqrt(0.5)


def ex(c0=0, c1=0, c2=0, c3=0, t=0):
    return (Fr(c0), Fr(c1), Fr(c2), Fr(c3), t % 3)


def ex_is_zero(a):
    return a[0] == 0 and a[1] == 0 and a[2] == 0 and a[3] == 0


def ex_mul(a, b):
    if ex_is_zero(a) or ex_is_zero(b):
        return ZERO
    r = [F0, F0, F0, F0]
    for i in range(4):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(4):
            bj = b[j]
            if bj == 0:
                continue
            k = i + j
            if k >= 4:
                r[k - 4] -= ai * bj
            else:
                r[k] += ai * bj
    return (r[0], r[1], r[2], r[3], (a[4] + b[4]) % 3)


def ex_add(a, b):
    if ex_is_zero(a):
        return b
    if ex_is_zero(b):
        return a
    assert a[4] == b[4], "a sum across powers of omega_3"
    r = (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3], a[4])
    return ZERO if ex_is_zero(r) else r


def ex_neg(a):
    return ZERO if ex_is_zero(a) else (-a[0], -a[1], -a[2], -a[3], a[4])


def ex_galois(a, m):
    """z -> z^m on the x part, m odd."""
    r = [F0, F0, F0, F0]
    for i in range(4):
        e = (i * m) % 8
        if e >= 4:
            r[e - 4] -= a[i]
        else:
            r[e] += a[i]
    return (r[0], r[1], r[2], r[3], 0)


def ex_inv(a):
    assert not ex_is_zero(a)
    x = (a[0], a[1], a[2], a[3], 0)
    y = ex_mul(ex_mul(ex_galois(x, 3), ex_galois(x, 5)), ex_galois(x, 7))
    n = ex_mul(x, y)
    assert n[1] == 0 and n[2] == 0 and n[3] == 0 and n[0] != 0
    return (y[0] / n[0], y[1] / n[0], y[2] / n[0], y[3] / n[0], (-a[4]) % 3)


def ex_parts(a):
    """Rationals (ra, rb, rc, rd) with x = ra + rb sqrt2 + i (rc + rd sqrt2)."""
    return (a[0], (a[1] - a[3]) / 2, a[2], (a[1] + a[3]) / 2)


def ex_complex(a):
    ra, rb, rc, rd = ex_parts(a)
    s2 = math.sqrt(2.0)
    v = complex(float(ra) + float(rb) * s2, float(rc) + float(rd) * s2)
    if a[4] == 1:
        v *= complex(-0.5, SQRT3_2)
    elif a[4] == 2:
        v *= complex(-0.5, -SQRT3_2)
    return v


def ex_row(a):
    """(a, b, c, d, den, t): (a + b sqrt2 + i (c + d sqrt2)) / den * omega_3^t, den > 0, lowest terms."""
    ps = ex_parts(a)
    den = 1
    for p in ps:
        den = den * p.denominator // math.gcd(den, p.denominator)
    ints = [int(p * den) for p in ps]
    g = den
    for v in ints:
        g = math.gcd(g, abs(v))
    ints = [v // g for v in ints]
    den //= g
    assert all(abs(v) < (1 << 62) for v in ints) and den < (1 << 62), "a coefficient does not fit int64"
    return (ints[0], ints[1], ints[2], ints[3], den, 0 if ex_is_zero(a) else a[4])


def sign_s2(x, y):
    """The sign of x + y sqrt 2, x and y rational: exact."""
    if x == 0 and y == 0:
        return 0
    if x >= 0 and y >= 0:
        return 1
    if x <= 0 and y <= 0:
        return -1
    d = x * x - 2 * y * y
    return (1 if d > 0 else -1) if x > 0 else (1 if d < 0 else -1)


def ex_sector(a, q):
    """The j in Z_q with arg a in [j 2 pi / q, (j + 1) 2 pi / q), q | 8, by exact signs (lem:normal (i), rem:scalar-impl (3))."""
    assert a[4] == 0 and 8 % q == 0 and not ex_is_zero(a)
    ra, rb, rc, rd = ex_parts(a)
    re, im = sign_s2(ra, rb), sign_s2(rc, rd)
    rmi, rpi = sign_s2(ra - rc, rb - rd), sign_s2(ra + rc, rb + rd)
    if re > 0 and im >= 0:
        o = 0 if rmi > 0 else 1
    elif re <= 0 and im > 0:
        o = 2 if rpi > 0 else 3
    elif re < 0 and im <= 0:
        o = 4 if rmi < 0 else 5
    else:
        o = 6 if rpi < 0 else 7
    return o // (8 // q)


def z8(j):
    j %= 8
    c = [0, 0, 0, 0]
    c[j % 4] = -1 if j >= 4 else 1
    return ex(c[0], c[1], c[2], c[3])


I_ = z8(2)
SQ2 = ex(0, 1, 0, -1)                   # z - z^3 = sqrt 2
INV_SQ2 = ex(0, Fr(1, 2), 0, Fr(-1, 2))


def wq(q, j):
    """omega_q^j, exact; q divides 8 or q = 3."""
    if q == 1:
        return ONE
    if q == 3:
        return ex(1, 0, 0, 0, j % 3)
    return z8((8 // q) * (j % q))


# ---------------------------------------------------------------------------
# groups: the note's digit sets, order (15), masks over basis-index bits
# ---------------------------------------------------------------------------

_SETS = {}


def sets_of(m, k):
    key = (m, k)
    if key not in _SETS:
        sets = []
        for arity in range(min(k + 1, m), 0, -1):
            sets.extend(itertools.combinations(range(m), arity))
        masks = [sum(1 << (m - 1 - qubit) for qubit in s) for s in sets]
        T = sum(len(s) == k + 1 for s in sets)
        over = [[j for j, mk in enumerate(masks) if (y & mk) == mk] for y in range(1 << m)]
        _SETS[key] = (sets, masks, T, over)
    return _SETS[key]


def nsets(m, k):
    return len(sets_of(m, k)[0])


def fd(d, y, m, k):
    return sum(d[j] for j in sets_of(m, k)[3][y])


def apply_diag(d, lam, vec, m, k, q):
    """lam D(d) vec, exact."""
    out = []
    for y, a in enumerate(vec):
        if ex_is_zero(a):
            out.append(ZERO)
        else:
            out.append(ex_mul(ex_mul(lam, wq(q, fd(d, y, m, k) % q)), a))
    return out


def first_nonzero(vec):
    for y, a in enumerate(vec):
        if not ex_is_zero(a):
            return y
    return -1


def lifted_vec(v, r):
    return list(v) * (1 << r)


# ---------------------------------------------------------------------------
# the grid: design_verification.md 2.1, and how many records each cell gets
# ---------------------------------------------------------------------------

def grid():
    cells = [(n, k, q) for n in (1, 2, 3, 4) for k in range(0, n + 1) for q in (1, 2)]
    cells += [(n, k, 4) for n in (1, 2, 3, 4) for k in (0, 1)]
    cells += [(n, k, q) for n in (1, 2, 3) for k in (0, 1, 2) for q in (3, 8)]
    return sorted(cells)


def tier(n, k, q):
    """How much of the header a cell earns: by what the C oracle costs on it.
    0: q = 1, a trivial group, and test_limdd_gen_diff has the EVDD.  3: the
    group has at least 2^14 elements, where a C brute-force test takes single
    states (design R7, 7.2).  1, 2: in between."""
    if q == 1:
        return 0
    size = q ** nsets(n, k)
    if size >= 1 << 14:
        return 3
    if size >= 1 << 8:
        return 2
    return 1


QUOTA = {
    # tier: states by n, then r4, edge, lift, mk
    0: dict(state={1: 3, 2: 4, 3: 6, 4: 6}, r4=2, edge=1, lift=0, mk=2),
    1: dict(state={1: 5, 2: 8, 3: 10, 4: 12}, r4=6, edge=4, lift=3, mk=6),
    2: dict(state={2: 10, 3: 18, 4: 20}, r4=12, edge=8, lift=6, mk=8),
    3: dict(state={3: 42, 4: 34}, r4=30, edge=16, lift=12, mk=14),
}


# ---------------------------------------------------------------------------
# inputs: exact state families (design 7.3, counts_states' families in exact form)
# ---------------------------------------------------------------------------

def al12():
    return [ZERO, ONE, ex_neg(ONE), I_, ex_neg(I_), z8(1), z8(3), ex(2), ex(Fr(1, 2)), ex(1, 0, 1), SQ2, ex(3, 0, -4)]


def al6():
    return [ZERO, ONE, ex_neg(ONE), I_, z8(1), ex(2)]


def al3():
    return [ZERO, ONE, ex_neg(ONE)]


def al2():
    return [ZERO, ONE]


def alq3_6():
    return [ZERO, ONE, wq(3, 1), wq(3, 2), ex(2), I_]


def alq3_3():
    return [ZERO, ONE, wq(3, 1)]


def rand_amps(rng, N, alpha, zero_p=None):
    """N values from alpha; alpha[0] must be zero; zero_p overrides the chance of a zero."""
    out = []
    for _ in range(N):
        if zero_p is not None:
            if rng.random() < zero_p:
                out.append(ZERO)
            else:
                out.append(alpha[int(rng.integers(1, len(alpha)))])
        else:
            out.append(alpha[int(rng.integers(len(alpha)))])
    return out


def rand_nonzero(rng, N, alpha, zero_p=None):
    while True:
        v = rand_amps(rng, N, alpha, zero_p)
        if first_nonzero(v) >= 0:
            return v


def rand_digits(rng, q, M):
    return [int(v) for v in rng.integers(q, size=M)] if M else []


def lam_pool(q):
    """Scalars for labels: roots of unity of the cell, and moduli other than 1."""
    if q == 3:
        return [ONE, wq(3, 1), wq(3, 2), ex(2), ex_mul(ex(2), wq(3, 1)), ex(Fr(1, 2)), I_, z8(1), ex(1, 0, 1), ex(3, 0, -4)]
    roots = [wq(q, j) for j in range(q)]
    return roots + [ex(2), ex_mul(ex(2), wq(q, q - 1)), ex(Fr(1, 2)), I_, z8(1), ex(1, 0, 1), SQ2, ex(3, 0, -4)]


def rand_lam(rng, q):
    p = lam_pool(q)
    return p[int(rng.integers(len(p)))]


def hypergraph(n, edges, p):
    """omega_p^(sum of the mult over the edges within y), exact; p divides 8 or p = 3."""
    out = []
    for y in range(1 << n):
        e = 0
        for a, mult in edges:
            if all((y >> (n - 1 - i)) & 1 for i in a):
                e += mult
        out.append(wq(p, e % p))
    return out


def rand_edges(rng, n, p, maxsize=None, count=None):
    widest = min(maxsize or n, n)
    how_many = count if count else int(rng.integers(1, 5))

    def one_edge():
        width = int(rng.integers(1, widest + 1))
        support = tuple(sorted(map(int, rng.choice(n, size=width, replace=False))))
        multiplicity = int(rng.integers(1, p)) if p > 1 else 0
        return support, multiplicity

    return [one_edge() for _ in range(how_many)]


def gate_1q(v, n, i, f):
    """f(a0, a1) -> (b0, b1) on qubit i."""
    out = list(v)
    bit = 1 << (n - 1 - i)
    for y in range(1 << n):
        if not y & bit:
            out[y], out[y | bit] = f(v[y], v[y | bit])
    return out


def gate_h(a, b):
    return ex_mul(INV_SQ2, ex_add(a, b)), ex_mul(INV_SQ2, ex_add(a, ex_neg(b)))


def rand_circuit(rng, n, gates, depth):
    v = [ONE] + [ZERO] * ((1 << n) - 1)
    for _ in range(depth):
        name = gates[int(rng.integers(len(gates)))]
        if name == "H":
            v = gate_1q(v, n, int(rng.integers(n)), gate_h)
        elif name == "S":
            v = gate_1q(v, n, int(rng.integers(n)), lambda a, b: (a, ex_mul(I_, b)))
        elif name == "T":
            v = gate_1q(v, n, int(rng.integers(n)), lambda a, b: (a, ex_mul(z8(1), b)))
        elif n >= 2:
            i, j = (int(x) for x in rng.choice(n, size=2, replace=False))
            bi, bj = 1 << (n - 1 - i), 1 << (n - 1 - j)
            if name == "CZ":
                v = [ex_neg(a) if (y & bi) and (y & bj) else a for y, a in enumerate(v)]
            else:
                v = [v[y ^ bj] if y & bi else v[y] for y in range(1 << n)]
    return v


def kron(a, b):
    return [ex_mul(x, y) for x in a for y in b]


def literal_states(n, k, q):
    """The worked examples of design_m3.md 1.7 and the note's examples, on the cell they name."""
    m1, i2 = ex_neg(ONE), ex(0, 0, 2)
    t = ex(3)
    table = [
        ("ex:me1", 1, 0, 2, [ZERO, ZERO]),
        ("ex:me2_high", 2, 0, 2, [t, t, ZERO, ZERO]),
        ("ex:me2_low", 2, 0, 2, [ZERO, ZERO, t, t]),
        ("ex:me3", 2, 0, 2, [ONE, ONE, ONE, ONE]),
        ("ex:prop14a", 2, 0, 2, [ZERO, ONE, ZERO, m1]),               # exa:prop14-fails (a)
        ("ex:orbit0_q4", 2, 0, 4, [ZERO, ONE, ZERO, I_]),             # cor:orbit0
        ("ex:me7_q4", 2, 0, 4, [ZERO, ONE, ZERO, i2]),
        ("ex:mc3", 3, 0, 2, [ZERO, ZERO, ONE, ONE, ONE, ONE, m1, m1]),
        ("ex:mc4", 3, 1, 2, [ONE, ONE, ONE, ONE, ONE, ONE, m1, ONE]),
        ("ex:prop14d", 3, 1, 2, [ZERO, ONE, ONE, ONE, ZERO, ONE, ONE, ONE]),   # exa:prop14-fails (d)
        ("ex:entangled", 3, 1, 2, [ZERO, ONE, ONE, ONE, ZERO, ONE, ONE, m1]),  # exa:entangled, exa:prop14-fails (d')
        ("ex:cz", 2, 1, 2, [ONE, ZERO, ONE, ZERO]),                   # exa:cz
        ("ex:snf1_q2", 2, 1, 2, [ZERO, ONE, ZERO, ONE]),              # rem:snf1
        ("ex:snf1_q4", 2, 1, 4, [ZERO, ONE, ZERO, ONE]),              # rem:snf1
        ("ex:onechild_q2", 2, 1, 2, [ONE, ex(2), ONE, ZERO]),         # cor:onechild
        ("ex:onechild_q4", 2, 1, 4, [ONE, ex(2), ONE, ZERO]),         # cor:onechild
        ("ex:tb3", 3, 0, 2, [ONE, ONE, ZERO, ZERO, ONE, ZERO, ONE, ZERO]),     # design 2.5: KT_0 false, T_0 true
    ]
    return [(tag, amps) for tag, a, b, c, amps in table if (a, b, c) == (n, k, q)]


def candidates(rng, n, k, q, mult):
    """(family, amps) lists, in a fixed order.  Exact throughout."""
    N = 1 << n
    out = []
    Mn, Mc = nsets(n, k), nsets(n - 1, k)
    if q == 3:
        alpha_d, alpha_s = alq3_6(), alq3_3()
        ps = (3, 2, 4, 8)
    else:
        alpha_d, alpha_s = al6(), al3()
        ps = (2, 4, 8)

    def add(fam, v):
        if first_nonzero(v) >= 0:
            out.append((fam, v))

    # basis states: dead chains, the largest stores
    for y in sorted({0, N - 1} | {int(v) for v in rng.integers(N, size=2 * mult)}):
        v = [ZERO] * N
        v[y] = ONE
        add("basis", v)
    add("plus", [ONE] * N)
    if n >= 2:
        v = [ZERO] * N
        v[0] = v[N - 1] = ONE
        add("ghz", v)
        v = [ZERO] * N
        for i in range(n):
            v[1 << i] = ONE
        add("w", v)
    if n == 1:
        for _ in range(12 * mult):
            add("al12", rand_amps(rng, N, al12() if q != 3 else alq3_6()))
        return out
    if n <= 3:
        add("chirp", [wq(8, (u * u) * (8 // N)) if q != 3 else wq(3, u * u) for u in range(N)])
    for _ in range(3 * mult):
        add("dense", rand_amps(rng, N, alpha_d, zero_p=0.0))
        add("sparse", rand_nonzero(rng, N, alpha_d, zero_p=0.6))
        add("alpha", rand_nonzero(rng, N, alpha_d))
        add("sign", rand_nonzero(rng, N, alpha_s))
        add("bool", rand_nonzero(rng, N, al2(), zero_p=0.5))
        add("bool_sparse", rand_nonzero(rng, N, al2(), zero_p=0.75))
    for p in ps:
        for _ in range(2 * mult):
            add("hyper_p%d" % p, hypergraph(n, rand_edges(rng, n, p), p))
            w = [ex(1 << bin(y).count("1")) for y in range(N)]
            add("biased_p%d" % p, [ex_mul(a, b) for a, b in zip(w, hypergraph(n, rand_edges(rng, n, p), p))])
    # cosets of linear codes (cor:bool); even-weight subsets give non-unit pivots
    for _ in range(3 * mult):
        rank = int(rng.integers(1, n))
        basis, shift = rng.integers(2, size=(rank, n)), rng.integers(2, size=n)
        as_word = lambda bits: sum(int(b) << (n - 1 - i) for i, b in enumerate(bits))
        coset = {as_word(shift)}
        for row in basis:
            coset |= {w ^ as_word(row) for w in coset}
        add("css", [ONE if y in coset else ZERO for y in range(N)])
    for mask in range(1, N):
        for b in (0, 1):
            add("parity", [ONE if bin(y & mask).count("1") % 2 == b else ZERO for y in range(N)])
    for _ in range(2 * mult):
        v = [ONE]
        pool = [[ONE, ZERO], [ZERO, ONE], [ONE, ONE], [ONE, I_], [ONE, ex_neg(ONE)], [ONE, ex(2)], [ONE, z8(1)], [ex(2), ONE]]
        if q == 3:
            pool += [[ONE, wq(3, 1)], [ONE, wq(3, 2)]]
        for _ in range(n):
            v = kron(v, pool[int(rng.integers(len(pool)))])
        add("product", v)
    # lifts, images of lifts: skips with labels on skipped qubits (lem:orbit, rem:snf1)
    for _ in range(3 * mult):
        r = int(rng.integers(1, n))
        w = rand_nonzero(rng, 1 << (n - r), alpha_d, zero_p=float(rng.choice([0.0, 0.4, 0.6])))
        add("lift", lifted_vec(w, r))
        d = rand_digits(rng, q, Mn)
        lam = rand_lam(rng, q)
        add("hlift", apply_diag(d, lam, lifted_vec(w, r), n, k, q))
    # |0>w + |1> gt w: gt in D_{k-1} skips (lem:orbit); a top digit is the near miss
    Tc = sets_of(n - 1, k)[2]
    for _ in range(4 * mult):
        w = rand_nonzero(rng, N // 2, alpha_s, zero_p=float(rng.choice([0.0, 0.3, 0.6])))
        d = rand_digits(rng, q, Mc)
        for j in range(Tc):
            d[j] = 0
        c = int(rng.integers(q))
        hi = apply_diag(d, wq(q, c), w, n - 1, k, q)
        add("gt", w + hi)
        if Tc:
            e = list(d)
            e[int(rng.integers(Tc))] = int(rng.integers(1, q)) if q > 1 else 0
            add("gt_near", w + apply_diag(e, wq(q, c), w, n - 1, k, q))
    # two sparse children and a random label: the top digits meet the children's stores (MC3)
    for _ in range(6 * mult):
        w0 = rand_nonzero(rng, N // 2, al2(), zero_p=0.6)
        w1 = rand_nonzero(rng, N // 2, al2(), zero_p=0.6) if rng.random() < 0.7 else w0
        d = rand_digits(rng, q, Mc)
        add("pair", w0 + apply_diag(d, rand_lam(rng, q), w1, n - 1, k, q))
    gates_c = ["H", "S", "CZ", "CX", "H"]
    for _ in range(2 * mult):
        add("clifford", rand_circuit(rng, n, gates_c, 4 * n))
        add("clifford_t", rand_circuit(rng, n, gates_c + ["T"], 4 * n))
    return out


# ---------------------------------------------------------------------------
# a cell: one FRBuilderAlg with its unique table, and the exact shadow
# ---------------------------------------------------------------------------

class Cell:
    def __init__(self, R, n, k, q, exact=True):
        self.R, self.n, self.k, self.q, self.exact = R, n, k, q, exact
        self.Ba = R.FRBuilderAlg(n, k, q, False)
        self.v = {LEAF: [ONE]}          # exact node states; a node's vector has 2^(n - lvl(t)) amplitudes
        self.hi = {}                    # node -> (digits of the high label, exact scalar)
        self.flags = {}                 # node -> M3's flag bits, design 2.5
        self._rows = {}
        self.sn_changed = False         # did the last root reduction change the digits?
        orig = self.Ba.snf_alg

        def snf(Fn, g, lam, t, ell):
            out = orig(Fn, g, lam, t, ell)
            self.sn_changed = tuple(int(a) for a in out[1]) != tuple(int(a) for a in g[1])
            return out
        self.Ba.snf_alg = snf

    def lvl(self, t):
        return self.Ba.lvl(t)

    # -- the flag rule of design 2.5 (lem:trule, lem:tlift); FRBuilderAlg has only the exact bits
    def tbit(self, t, i):
        if i > self.k or t == LEAF:
            return True
        return bool((self.flags[t] >> i) & 1)

    def tflags(self, e0, e1):
        k = self.k
        rho = 1 << (k + 1)
        if self.q == 1:
            return (rho - 1) | rho
        if e0 is None or e1 is None:
            return rho
        t0, t1 = e0[1], e1[1]
        f = rho
        for i in range(k + 1):
            if (self.tbit(t0, i) and self.tbit(t1, i + 1)) or (self.tbit(t1, i) and self.tbit(t0, i + 1)):
                f |= 1 << i
        return f

    # -- MakeEdge, classified
    def make_edge(self, level, low, high):
        ev = self.Ba.events
        before = (ev["dead"], ev["equal_edges"], ev["skip"])
        e = self.Ba.make_edge(level, low, high)
        if low is None and high is None:
            code = ME_ZERO
        elif ev["dead"] != before[0]:
            code = ME_DEAD_LOW if low is None else ME_DEAD_HIGH
        elif ev["equal_edges"] != before[1]:
            code = ME_EQUAL
        elif ev["skip"] != before[2]:
            code = ME_SKIP
        else:
            code = ME_NODE
        if e is not None and e[1] != LEAF and e[1] not in self.flags:
            _, a, b = self.Ba.nodes[e[1]]
            self.flags[e[1]] = self.tflags(a, b)
        return e, code

    # -- the exact shadow
    def absorb(self, e, r, ell):
        """r is the exact state the edge e must denote, read at ell.  Returns (digits, exact root scalar)."""
        n, k, q = self.n, self.k, self.q
        m = n - ell
        (x, d, mu), t = e
        assert x == 0
        d = [int(v) % q for v in d]
        assert len(d) == nsets(m, k) and len(r) == 1 << m
        y0 = first_nonzero(r)
        assert y0 >= 0, "a live edge for the zero state"
        lam = ex_mul(r[y0], wq(q, (-fd(d, y0, m, k)) % q))
        assert abs(ex_complex(lam) - complex(mu)) <= TOL * max(1.0, abs(mu)), "root scalar %r against %r" % (ex_complex(lam), mu)
        u = apply_diag([(-v) % q for v in d], ex_inv(lam), r, m, k, q)
        lv = self.lvl(t)
        assert ell <= lv <= n
        block = 1 << (n - lv)
        v = u[:block]
        if t in self.v:
            assert v == self.v[t], "node %d reached with another state" % t
        else:
            self.new_node_exact(t, v)
        assert u == lifted_vec(v, lv - ell), "the edge does not denote its residual"
        return d, lam

    def new_node_exact(self, t, v):
        n, k, q = self.n, self.k, self.q
        ell, e0, e1 = self.Ba.nodes[t]
        m = n - ell
        half = 1 << (m - 1)
        assert len(v) == 1 << m
        if e0 is None:
            assert all(ex_is_zero(a) for a in v[:half])
        else:
            (x, d, mu), c0 = e0
            assert x == 0 and not any(d) and abs(mu - 1) < TOL
            assert v[:half] == lifted_vec(self.v[c0], self.lvl(c0) - ell - 1), "low edge of node %d" % t
        if e1 is None:
            assert all(ex_is_zero(a) for a in v[half:])
            self.hi[t] = (None, None)
        else:
            (x, d, mu), c1 = e1
            assert x == 0
            d = [int(a) % q for a in d]
            hv = v[half:]
            y1 = first_nonzero(hv)
            lam = ex_mul(hv[y1], wq(q, (-fd(d, y1, m - 1, k)) % q))
            assert abs(ex_complex(lam) - complex(mu)) <= TOL * max(1.0, abs(mu)), "high scalar of node %d" % t
            assert hv == apply_diag(d, lam, lifted_vec(self.v[c1], self.lvl(c1) - ell - 1), m - 1, k, q), "high edge of node %d" % t
            if e0 is None:
                assert lam == ONE and not any(d), "R3: a dead-low node's high label"
            self.hi[t] = (d, lam)
        self.v[t] = v

    def build(self, r, ell, y, dec, feats=None):
        """BD1 of the design, recursively: one MakeEdge per prefix, zero residuals included."""
        if ell == self.n:
            a = r[0]
            return None if ex_is_zero(a) else ((0, [], ex_complex(a)), LEAF)
        h = len(r) // 2
        e0 = self.build(r[:h], ell + 1, y << 1, dec, feats)
        e1 = self.build(r[h:], ell + 1, (y << 1) | 1, dec, feats)
        e, code = self.make_edge(ell, e0, e1)
        dec[(1 << ell) - 1 + y] = code
        if self.exact and e is not None:
            self.absorb(e, r, ell)
        if feats is not None:
            self.features(feats, ell, e0, e1, e, code)
        return e

    def rows_at(self, t, level):
        """The Howell rows of the store of t read at level, as FRBuilderAlg keeps it, not re-canonicalised."""
        key = (t, level)
        if key not in self._rows:
            F, st = self.Ba.lstore(t, level)
            assert all(len(row) == F.M + 1 for row in st.L)
            self._rows[key] = (F, st, [[int(a) for a in row] for row in st.L])
        return self._rows[key]

    # -- what a state exercises, for the selection (design 7.5's counters, and more)
    def features(self, feats, ell, e0, e1, e, code):
        R, q = self.R, self.q
        feats.add(("d", ell, code))
        if code in (ME_SKIP, ME_NODE):
            F = self.Ba.fam(self.n - ell - 1)
            T = F.T
            gA, lA = self.Ba.split(F, e0[0])
            gB, lB = self.Ba.split(F, e1[0])
            L1 = F.mul(F.inv(gA), gB)
            lam = lB / lA
            star = (0,) * F.M if code == ME_SKIP else tuple(int(a) for a in self.Ba.nodes[e[1]][2][0][1])
            if tuple(L1[1][:T]) != star[:T]:
                feats.add(("mc3", ell, code))
            if any(L1[1][T:]):
                feats.add(("mc4", ell, code))
            if q > 1 and R.arg02(lam) >= 2 * math.pi / q - 1e-9:
                feats.add(("mc5", ell, code))
            if code == ME_NODE and e0[1] == e1[1]:
                feats.add(("same", ell))
        if code in (ME_DEAD_LOW, ME_DEAD_HIGH, ME_NODE):
            t = e[1]
            rows = self.Ba.store[t].L
            Fn = self.Ba.fam(self.n - ell)
            feats.add(("rows", ell, min(len(rows), 6)))
            piv = [R.lead(row) for row in rows]
            if any(rows[i][p] != 1 for i, p in enumerate(piv)):
                feats.add(("npiv", ell))
            if any(p < Fn.T for p in piv):
                feats.add(("tpiv", ell))
            if not rows and not self.flags[t] & 1:
                feats.add(("ktmiss", ell))
        if code != ME_ZERO and self.sn_changed:
            feats.add(("sn", ell, code))


# ---------------------------------------------------------------------------
# selection: greedy over what a candidate exercises, then a round of the families
# ---------------------------------------------------------------------------

def select(cands, quota, must, rng):
    """cands: list of (key, feats, cost); must: indices that stay.  Returns sorted indices."""
    chosen = list(must)
    covered = set()
    for i in must:
        covered |= cands[i][1]
    left = [i for i in range(len(cands)) if i not in set(must)]
    while len(chosen) < quota and left:
        best, best_score = None, 0
        for i in left:
            s = len(cands[i][1] - covered)
            if s > best_score or (s == best_score and s > 0 and cands[i][2] < cands[best][2]):
                best, best_score = i, s
        if best is None:
            break
        chosen.append(best)
        covered |= cands[best][1]
        left.remove(best)
    if len(chosen) < quota and left:
        # the rest: one family at a time, the cheaper half of each in random order
        by = {}
        for i in left:
            by.setdefault(cands[i][0], []).append(i)
        for fam in by:
            order = [int(v) for v in rng.permutation(len(by[fam]))]
            by[fam] = [by[fam][j] for j in order]
            by[fam].sort(key=lambda i: cands[i][2])
        fams = sorted(by)
        while len(chosen) < quota and fams:
            for fam in list(fams):
                if len(chosen) >= quota:
                    break
                if by[fam]:
                    chosen.append(by[fam].pop(0))
                else:
                    fams.remove(fam)
    return sorted(chosen), covered


# ---------------------------------------------------------------------------
# one cell: states, then the records on unreduced inputs
# ---------------------------------------------------------------------------

def exact_edge(C, d, lam, t, level):
    m = C.n - level
    return apply_diag(d, lam, lifted_vec(C.v[t], C.lvl(t) - level), m, C.k, C.q)


def float_edge(d, lam, t):
    return ((0, list(d), ex_complex(lam)), t)


def node_pool(C, level):
    """Targets for edges read at level: nodes at or below it, and the leaf."""
    return [t for t in range(len(C.Ba.nodes)) if C.lvl(t) >= level] + [LEAF]


def pick_target(C, level, rng):
    pool = node_pool(C, level)
    rich = [t for t in pool if C.rows_at(t, level)[2]]
    if rich and rng.random() < 0.8:
        return rich[int(rng.integers(len(rich)))]
    return pool[int(rng.integers(len(pool)))]


def rows_combo(C, F, rows, q, rng):
    """A random combination of store rows: digits and phase."""
    M = F.M
    v = [0] * (M + 1)
    for row in rows:
        c = int(rng.integers(q))
        for j in range(M + 1):
            v[j] = (v[j] + c * row[j]) % q
    return v


def has_nonunit_pivot(rows):
    for row in rows:
        for v in row:
            if v:
                if v != 1:
                    return True
                break
    return False


def gen_mk(C, cell, rng, quota, recs, replay):
    """Unreduced labels through MakeEdge (design 1.1): ME2, ME3, ME6, ME8.  The candidates are classified on a
    scratch table, a replay of the same states with the same node numbers, so that the ones not chosen add no node."""
    if quota == 0 or not C.Ba.nodes:
        return
    R, n, k, q = C.R, C.n, C.k, C.q
    S = Cell(R, n, k, q, exact=False)
    for amps in replay:
        S.build(amps, 0, 0, [0] * ((1 << n) - 1))
    nfrozen = len(S.Ba.nodes)
    assert nfrozen == len(C.Ba.nodes)
    cands = []
    seen = set()
    for _ in range(40 * quota):
        var = int(rng.integers(n))
        lv = var + 1
        F = C.Ba.fam(n - lv)
        kind = int(rng.integers(6))
        t0 = pick_target(C, lv, rng)
        d0 = rand_digits(rng, q, F.M)
        lam0 = rand_lam(rng, q)
        if kind == 0:                                    # a zero edge, one side
            desc = (None, (d0, lam0, t0)) if rng.random() < 0.5 else ((d0, lam0, t0), None)
        elif kind == 1:                                  # equal edges
            desc = ((d0, lam0, t0), (d0, lam0, t0))
        elif kind == 2:                                  # skippable: the low label times a lower-digit factor and a row combination of t0's lifted store
            w = rows_combo(C, F, C.rows_at(t0, lv)[2], q, rng)
            d1 = [(a + b) % q for a, b in zip(d0, w[:-1])]
            for j in range(F.T, F.M):
                d1[j] = (d1[j] + int(rng.integers(q))) % q
            lam1 = ex_mul(ex_mul(lam0, wq(q, w[-1])), wq(q, int(rng.integers(q))))
            desc = ((d0, lam0, t0), (d1, lam1, t0))
        else:                                            # two edges, any labels
            t1 = pick_target(C, lv, rng) if rng.random() < 0.8 else t0
            desc = ((d0, lam0, t0), (rand_digits(rng, q, F.M), rand_lam(rng, q), t1))
        low, high = desc
        key = (var, None if low is None else (tuple(low[0]), low[1], low[2]),
               None if high is None else (tuple(high[0]), high[1], high[2]))
        if key in seen:
            continue
        seen.add(key)
        e0 = None if low is None else float_edge(low[0], low[1], low[2])
        e1 = None if high is None else float_edge(high[0], high[1], high[2])
        e, code = S.make_edge(var, e0, e1)
        feats = {("mk", var, code), ("mk_sn", var, code, S.sn_changed), ("mk_sn", code, S.sn_changed)}
        cost = 0 if e[1] == LEAF or e[1] < nfrozen else 10
        cands.append(("mk", feats, cost, var, desc))
    idx, _ = select([(c[0], c[1], c[2]) for c in cands], quota, [], rng)
    for i in idx:
        recs["mk"].append(mk_record(C, cell, cands[i][3], cands[i][4]))


def mk_record(C, cell, var, desc):
    n, k, q = C.n, C.k, C.q
    lv = var + 1
    low, high = desc
    e0 = None if low is None else float_edge(low[0], low[1], low[2])
    e1 = None if high is None else float_edge(high[0], high[1], high[2])
    half = 1 << (n - lv)
    r0 = [ZERO] * half if low is None else exact_edge(C, low[0], low[1], low[2], lv)
    r1 = [ZERO] * half if high is None else exact_edge(C, high[0], high[1], high[2], lv)
    r = r0 + r1
    e, code = C.make_edge(var, e0, e1)
    assert e is not None
    d, lam = C.absorb(e, r, var)
    return dict(cell=cell, var=var, dec=code,
                low=ZERO_EDGE if low is None else low[2], low_d=[0] * nsets(n - lv, k) if low is None else list(low[0]),
                low_w=ZERO if low is None else low[1],
                high=ZERO_EDGE if high is None else high[2], high_d=[0] * nsets(n - lv, k) if high is None else list(high[0]),
                high_w=ZERO if high is None else high[1],
                root=e[1], root_d=d, root_w=lam)


def gen_r4(C, cell, rng, quota, recs):
    """min_coset NODE (design 1.3) directly on arbitrary labels, by r4min_class (3830)."""
    if quota == 0:
        return
    R, n, k, q = C.R, C.n, C.k, C.q
    cands = []
    seen = set()
    for _ in range(60 * quota):
        var = int(rng.integers(n))
        lv = var + 1
        t0 = LEAF if lv == n else pick_target(C, lv, rng)
        t1 = t0 if (lv == n or rng.random() < 0.45) else pick_target(C, lv, rng)
        F, S0, r0 = C.rows_at(t0, lv)
        _, S1, r1 = C.rows_at(t1, lv)
        M, T = F.M, F.T
        kind = int(rng.integers(6))
        lam = rand_lam(rng, q)
        if kind == 0:
            d = rand_digits(rng, q, M)
        elif kind == 1:                                  # top digits only
            d = rand_digits(rng, q, T) + [0] * (M - T)
        elif kind == 2:                                  # lower digits only
            d = [0] * T + rand_digits(rng, q, M - T)
        elif kind == 3:                                  # in the class of I when t0 = t1 (lem:classI)
            w = rows_combo(C, F, r0, q, rng)
            d = [(a + int(rng.integers(q)) if j >= T else a) % q for j, a in enumerate(w[:-1])]
            lam = wq(q, int(rng.integers(q)))
        elif kind == 4:                                  # the near miss: the same with one top digit more
            w = rows_combo(C, F, r0, q, rng)
            d = [(a + int(rng.integers(q)) if j >= T else a) % q for j, a in enumerate(w[:-1])]
            if T:
                j = int(rng.integers(T))
                d[j] = (d[j] + int(rng.integers(1, max(q, 2)))) % q
            lam = wq(q, int(rng.integers(q)))
        else:                                            # top digits a combination of both stores' (MC3)
            a = rows_combo(C, F, r0, q, rng)
            b = rows_combo(C, F, r1, q, rng)
            d = [(x + y) % q for x, y in zip(a[:-1], b[:-1])]
        key = (var, t0, t1, tuple(d), lam)
        if key in seen:
            continue
        seen.add(key)
        res = R.r4min_class(F, S0, S1, (0, tuple(d), 0), ex_complex(lam))
        p, dstar, x = res.g
        assert x == 0 and not p & 1
        j = (p // 2) % q
        lamstar = ex_mul(lam, wq(q, j))
        assert abs(ex_complex(lamstar) - complex(res.scalar(F))) <= TOL * max(1.0, abs(res.scalar(F))), "r4 scalar"
        if q != 3:
            assert j == (-ex_sector(lam, q)) % q, "the reference's scalar against the exact sector"
        dstar = [int(v) for v in dstar]
        skip = t0 == t1 and not any(dstar) and lamstar == ONE
        feats = {("skip", var, skip), ("mc3", var, tuple(d[:T]) != tuple(dstar[:T])),
                 ("mc4", var, any(d[T:])), ("mc5", var, j != 0),
                 ("stores", var, bool(r0), bool(r1)), ("same", var, t0 == t1),
                 ("nz", var, bool(any(dstar))), ("lifted", var, C.lvl(t0) > lv, C.lvl(t1) > lv),
                 ("npiv", var, has_nonunit_pivot(r0) or has_nonunit_pivot(r1))}
        rec = dict(cell=cell, var=var, t0=t0, t1=t1, b=list(d), w=lam, star=dstar, j=j, skip=int(skip), exact=0)
        cands.append(("r4", feats, len(r0) + len(r1), rec))
    idx, _ = select([(c[0], c[1], c[2]) for c in cands], quota, [], rng)
    recs["r4"].extend(cands[i][3] for i in idx)


def gen_r4_sector(C, cell, recs):
    """MC5 on values whose double image has the wrong sign: w_q^i (1 +- i (1 - sqrt 2)^41), about 1e-16 off a sector boundary,
    coefficients about 1e15 (design 3.4, SCALAR_SECTOR).  No group part, so nothing but the sector decides, and the reference
    has no answer: best_exponent (3793) reads doubles.  So j comes from the exact signs of ex_sector, and the verifier
    recomputes it by its own exact key.  On leaf children, so a test needs no node."""
    q = C.q
    tiny = ONE
    base = ex(1, 0, 0, 0)
    step = ex_add(ONE, ex_neg(SQ2))
    for _ in range(41):
        tiny = ex_mul(tiny, step)
    for sgn in (1, -1):
        t = tiny if sgn > 0 else ex_neg(tiny)
        lam0 = ex_add(base, ex_mul(I_, t))
        for i in range(q):
            lam = ex_mul(lam0, wq(q, i))
            j = (-ex_sector(lam, q)) % q
            recs["r4"].append(dict(cell=cell, var=0, t0=LEAF, t1=LEAF, b=[], w=lam, star=[], j=j, skip=int(ex_mul(lam, wq(q, j)) == ONE), exact=1))


def gen_edge(C, cell, rng, quota, recs):
    """min_coset EDGE, SN3 of the design (def:snf), by coset_min (4139)."""
    if quota == 0:
        return
    R, n, k, q = C.R, C.n, C.k, C.q
    cands = []
    seen = set()
    for _ in range(40 * quota):
        level = int(rng.integers(n))
        t = pick_target(C, level, rng)
        F, st, rows = C.rows_at(t, level)
        kind = int(rng.integers(3))
        if kind == 0:
            d = rand_digits(rng, q, F.M)
        elif kind == 1:                                  # in the coset of I
            d = rows_combo(C, F, rows, q, rng)[:-1]
        else:                                            # one digit
            d = [0] * F.M
            if F.M:
                d[int(rng.integers(F.M))] = int(rng.integers(q))
        lam = rand_lam(rng, q)
        key = (level, t, tuple(d), lam)
        if key in seen:
            continue
        seen.add(key)
        p, dmin, x = R.coset_min(F, st, (0, tuple(d), 0))
        assert x == 0 and not p & 1
        j = (p // 2) % q
        dmin = [int(v) for v in dmin]
        gap = C.lvl(t) - level
        feats = {("gap", min(gap, 3), bool(rows)), ("chg", level, dmin != list(d)), ("j", level, j != 0),
                 ("leaf", t == LEAF), ("zero", not any(dmin)), ("npiv", level, has_nonunit_pivot(rows))}
        rec = dict(cell=cell, target=t, level=level, d=list(d), w=lam, min=dmin, j=j)
        cands.append(("edge", feats, len(rows), rec))
    idx, _ = select([(c[0], c[1], c[2]) for c in cands], quota, [], rng)
    recs["edge"].extend(cands[i][3] for i in idx)


def gen_lift(C, cell, rng, quota, recs):
    """Lifted stores, ST2 and ST3 of the design (lem:lift1, thm:lift), by lift_store (4121)."""
    if quota == 0:
        return
    n, k, q = C.n, C.k, C.q
    cands = []
    for t in range(len(C.Ba.nodes)):
        lv = C.lvl(t)
        own = C.rows_at(t, lv)[2]
        for level in range(lv):
            rows = C.rows_at(t, level)[2]
            feats = {("gap", lv - level, lv), ("grow", lv - level, len(rows) > len(own)), ("triv", not rows),
                     ("npiv", level, has_nonunit_pivot(rows))}
            cands.append(("lift", feats, len(rows) * (nsets(n - level, k) + 1),
                          dict(cell=cell, node=t, level=level, rows=rows)))
    if not cands:
        return
    idx, _ = select([(c[0], c[1], c[2]) for c in cands], quota, [], rng)
    recs["lift"].extend(cands[i][3] for i in idx)


STATS = {"brute_states": 0, "no_brute": [], "missed": 0, "candidates": 0}


def Bb_skipped(size):
    return size > BRUTE_MAX


def run_cell(R, cell, n, k, q, seed, log):
    rng = np.random.default_rng([seed, n, k, q])
    t_ = tier(n, k, q)
    Q = QUOTA[t_]
    mult = {1: 1, 2: 2, 3: 3, 4: 3}[n] * (2 if t_ == 3 else 1)
    # candidates, on a scratch table
    S = Cell(R, n, k, q, exact=False)
    lits = literal_states(n, k, q)
    pool = [(tag, amps) for tag, amps in lits]
    seen = {tuple(amps) for _, amps in pool}
    for fam, amps in candidates(rng, n, k, q, mult):
        key = tuple(amps)
        if key not in seen:
            seen.add(key)
            pool.append((fam, amps))
    cands = []
    for fam, amps in pool:
        feats = set()
        dec = [0] * ((1 << n) - 1)
        e = S.build(amps, 0, 0, dec, feats)
        if e is not None:
            (x, d, mu), t = e
            feats.add(("root_nz", min(sum(1 for a in d if int(a) % q), 3)))
            feats.add(("root_lvl", S.lvl(t)))
        cost = 0
        reached = set()

        def walk(u):
            if u != LEAF and u not in reached:
                reached.add(u)
                _, a, b = S.Ba.nodes[u]
                if a is not None:
                    walk(a[1])
                if b is not None:
                    walk(b[1])
        if e is not None:
            walk(e[1])
        for u in reached:
            cost += len(S.Ba.store[u].L) * (nsets(n - S.lvl(u), k) + 1) + 8
        cands.append((fam, feats, cost))
    must = list(range(len(lits)))
    idx, covered = select(cands, max(Q["state"][n], len(must)), must, rng)
    all_feats = set()
    for c in cands:
        all_feats |= c[1]
    R.Grp._cache.clear()
    R.XFam._cache.clear()
    del S
    # the real table, exact
    C = Cell(R, n, k, q, exact=True)
    size = q ** nsets(n, k)
    Bb = R.FRBuilder(n, k, q, False) if size <= BRUTE_MAX else None
    recs = {"state": [], "mk": [], "r4": [], "edge": [], "lift": []}
    nbrute = 0
    for i in idx:
        fam, amps = pool[i]
        dec = [0] * ((1 << n) - 1)
        e = C.build(amps, 0, 0, dec)
        if Bb is not None:
            phi = np.array([ex_complex(a) for a in amps], dtype=complex)
            eb = Bb.build(phi)
            assert R.ekey(eb) == R.ekey(e), "FRBuilderAlg against FRBuilder at %s" % ((n, k, q),)
            nbrute += 1
        if e is None:
            d, j, root, quasi, stored = [0] * nsets(n, k), 0, ZERO_EDGE, [0] * n, [0] * n
        else:
            d, lam = C.absorb(e, amps, 0)
            root = e[1]
            y0 = first_nonzero(amps)
            j = (-fd(d, y0, n, k)) % q
            assert lam == ex_mul(amps[y0], wq(q, j))
            quasi, stored = C.Ba.counts(e)
        recs["state"].append(dict(cell=cell, family=fam, amps=amps, root=root, root_d=d, root_j=j,
                                  stored=[int(v) for v in stored], quasi=[int(v) for v in quasi], dec=dec))
    if Bb is not None:
        assert len(Bb.nodes) == len(C.Ba.nodes), "tables differ in size"
        for a, b in zip(Bb.nodes, C.Ba.nodes):
            assert a[0] == b[0] and R.ekey(a[1]) == R.ekey(b[1]) and R.ekey(a[2]) == R.ekey(b[2]), "tables differ"
        del Bb
    # records on unreduced inputs
    gen_mk(C, cell, rng, Q["mk"], recs, [pool[i][1] for i in idx])
    gen_r4(C, cell, rng, Q["r4"], recs)
    if (n, k) == (1, 0) and q in (2, 4, 8):
        gen_r4_sector(C, cell, recs)
    gen_edge(C, cell, rng, Q["edge"], recs)
    gen_lift(C, cell, rng, Q["lift"], recs)
    nodes = []
    for t in range(len(C.Ba.nodes)):
        ell, e0, e1 = C.Ba.nodes[t]
        d1, lam1 = C.hi[t]
        rows = [[int(a) for a in row] for row in C.Ba.store[t].L]
        nodes.append(dict(cell=cell, var=ell, flags=C.flags[t],
                          low=ZERO_EDGE if e0 is None else e0[1],
                          high=ZERO_EDGE if e1 is None else e1[1],
                          high_d=[0] * nsets(n - ell - 1, k) if d1 is None else d1,
                          high_w=ZERO if lam1 is None else lam1,
                          rows=rows))
    recs["node"] = nodes
    miss = sorted(all_feats - covered, key=repr)
    STATS["brute_states"] += nbrute
    if Bb_skipped(size):
        STATS["no_brute"].append((n, k, q))
    STATS["missed"] += len(miss)
    STATS["candidates"] += len(pool)
    log("  cell %2d (n=%d k=%d q=%d) tier %d |G|=%d: %d candidates, %d states; features %d of %d%s; %d nodes, mk %d r4 %d edge %d lift %d; brute cross-check on %d states" % (
        cell, n, k, q, t_, size, len(pool), len(recs["state"]), len(all_feats & covered), len(all_feats),
        (" (quota reached, missed %d)" % len(miss)) if miss else "", len(nodes),
        len(recs["mk"]), len(recs["r4"]), len(recs["edge"]), len(recs["lift"]), nbrute))
    R.Grp._cache.clear()
    R.XFam._cache.clear()
    return recs


# ---------------------------------------------------------------------------
# output
# ---------------------------------------------------------------------------

LICENSE = """/*
 * Copyright 2026 System Verification Lab, LIACS, Leiden University
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */
"""

HEADER_DOC = """/**
 * Fixtures for the M3 tests of the generalised LIMDD, the diagonal family
 * G(k,q) = <C^{<=k}R_q> with skipping (arXiv 2609.35271): normal forms of
 * stabiliser stores, canonical root labels, MakeEdge decisions and per-level
 * node counts, as glimdd_ref.py computes them, the Python script that accompanies
 * our note glimdd-fully-reduced.tex. DO NOT EDIT BY HAND.
 *
@@PROVENANCE@@
 *
 * The fully reduced form is unique (thm:canon), so on exact weights every record
 * is THE answer, not one of many. Data only; a test includes this header and
 * walks the arrays. What C can brute-force at test time with limdd_gen_oracle.h
 * is not here: small cells have a few records, and most records sit on the cells
 * where the oracle affords single states.
 *
 * CONVENTIONS, as in limdd_gen_oracle.h, limdd_gen_m2_fixtures.h and the note.
 *
 * - THE TOP QUBIT HAS INDEX 0 AND IS THE MOST SIGNIFICANT BIT of a basis index:
 *   on m qubits qubit i is bit (m-1-i). The library's basis layout has qubit j at
 *   bit j; convert. Level l of a cell's diagram is qubit l; level n is the leaf.
 * - DIGITS: a label read at level l acts on m = n - l qubits and has one digit
 *   per set a of those qubits with 1 <= |a| <= min(k+1, m). They are numbered by
 *   order (15) of the paper: larger sets before smaller ones, and sets of one size
 *   as sorted tuples in increasing lexicographic order, as lgo_group_init
 *   numbers them: digit j sits on G->mask[j] of the group (m, k, q). lgm3_nsets
 *   is their number, written M(m) below. Digits are in [0, q). There is no X-part:
 *   this family has none.
 * - A LABEL is lambda D(d): (lambda D(d) v)(y) = lambda w_q^{f_d(y)} v(y), with
 *   f_d(y) the sum of the d_j whose set lies in y and w_q = exp(2 pi i / q).
 * - AN EDGE (A, t) read at l denotes A (|+>^(lvl t - l) (x) |t>), |+> = |0> + |1>
 *   unnormalised (def:skip-semantics). A node at var denotes
 *   |0>|low> + |1>|high>, its edges read at var + 1; the leaf denotes 1.
 * - TARGETS are indices into the cell's own node list, children before parents, or
 *   LGM3_LEAF, or LGM3_ZERO for a zero edge. The indices mean nothing beyond this
 *   list: only the structure is canonical (there is no R2 without X). A test maps
 *   a fixture node to a library node at first sight and checks that the map stays
 *   a bijection; or it builds the list bottom-up by hand, in order, before
 *   MakeEdge exists. A zero edge has no target here; the library pins it to the
 *   terminal, and the note's R1 to the other child: the counts see no difference.
 * - STORES are rows [d_0 .. d_{M-1}, c] over Z_q, digits in order (15) at the node's
 *   or the record's level, THE PHASE LAST: the row is w_q^c D(d), and it fixes the
 *   state. A store is the Howell form of L(v) (def:limstab; the form is defined in
 *   limdd_gen_m2_fixtures.h), rows as the reference stores them, unique for the
 *   module: the primal rows, whatever the storage. The trivial store has no rows.
 *
 * WEIGHTS. lgm3_w holds exact values, each
 *     (a + b sqrt2 + i (c + d sqrt2)) / den * w_3^t;
 * index 0 is the value 0, index 1 the value 1. t = 0 on every cell with q | 8, so
 * qisq2_lookup(a, den, b, den, c, den, d, den) gives the weight there, its denominators
 * cast to unsigned long. q = 3 runs on floats only, and q | 8 may too: a test then
 * compares scalars within a tolerance.
 *
 * CELLS. lgm3_cell has one record per (n, k, q) of the gate's grid
 * (design_verification.md 2.1): n <= 4 at q in {1, 2} with k <= n; n <= 4 at q = 4
 * with k <= 1; n <= 3 at q in {3, 8} with k <= 2. Each cell is ONE unique table: its
 * records of every kind are consecutive (first index and count in the cell) and
 * share its node list, so a test opens one session per cell. States and mk records
 * reach every node of the list, and no other node exists: a table count can check it.
 *
 * RECORDS. Digit, row and decision arrays live in the pool lgm3_u8 and a record holds
 * their offsets (equal arrays share one; an empty array has offset 0). Amplitude lists
 * are in lgm3_a, as indices into lgm3_w.
 *
 *   lgm3_state  family (index into lgm3_family); amps[2^n] -> root (a target),
 *               root_d[M(n)], root_j, stored[n], quasi[n], dec[2^n - 1].
 *               The root edge is (amps[y0] w_q^root_j D(root_d), root), y0 the first
 *               nonzero amplitude: the first nonzero amplitude of every node is 1.
 *               stored, quasi: prop:counts, level by level, as limdd_quasi_counts counts:
 *               stored without the terminal, quasi with it at the levels it is skipped
 *               over (design_m3.md 4, RD5); unused entries 0. dec: the step each
 *               MakeEdge call of the direct build ends in, one call per prefix, zero
 *               residuals included: dec[(1 << i) - 1 + y] for the prefix y of i bits,
 *               most significant bit first. LGM3_ME_ZERO is ME1, _DEAD_LOW and
 *               _DEAD_HIGH ME2, _EQUAL ME3 (low == high), _SKIP ME6, _NODE ME7: a call
 *               that ends in ME7 whether or not its node is new. The zero state: root
 *               LGM3_ZERO, zero digits, zero counts.
 *               Families "ex:..." are the worked examples of design_m3.md 1.7 and the
 *               note's: exa:prop14-fails, exa:entangled, exa:cz, rem:snf1, cor:orbit0,
 *               cor:onechild.
 *   lgm3_node   var, flags, nrows, low, high (targets), high_w, high_d[M(n-var-1)],
 *               rows[nrows * (M(n-var) + 1)]. A live low edge has label I. A zero low
 *               edge makes the high label I (R3). With a zero high edge high_w and
 *               high_d are 0. high_w, high_d are the R4 minimum, argument of the scalar
 *               in [0, 2 pi / q) (lem:normal (i)). rows is the node's store (prop:diag18,
 *               lem:dead). flags is the flag word of design_m3.md 2.5, by that section's
 *               rule (the reference keeps only exact bits): bit i is KT_i for i <= k,
 *               bit k+1 is rho = 1 (def:tbits, lem:trule, lem:tlift).
 *   lgm3_lift   node, level < var, rows[nrows * (M(n-level) + 1)]: the node's store read
 *               at level (ST3; lem:lift1, thm:lift).
 *   lgm3_edge   target, level <= lvl(target), d[M(n-level)], w -> min[M(n-level)], j:
 *               the skip normal form of (w D(d), target) read at level is
 *               (w w_q^j D(min), target) (SN3; def:snf, lem:normal (iii)).
 *   lgm3_r4     var, t0, t1 (targets read at var+1), b[M(n-var-1)], w -> star[M(n-var-1)],
 *               j, skip: L* = w w_q^j D(star) is the least element of the class of
 *               w D(b) (min_coset NODE; prop:class, lem:normal (i)); skip says t0 == t1
 *               and L* = I (ME6; lem:skipcond). No witness: it is not unique, and a test
 *               checks L* = f s0 b s1 on dense vectors. exact = 1 marks the scalars
 *               w_q^i (1 +- i (1 - sqrt 2)^41), of cells (1, 0, q), whose double image has
 *               the wrong sign (design_m3.md 3.4): on exact weights only, and their j
 *               comes from exact sign tests, as the reference reads doubles there.
 *   lgm3_mk     var, low, low_w, low_d[M(n-var-1)], high, high_w, high_d, labels not
 *               reduced -> dec, root, root_w, root_d[M(n-var)]: what MakeEdge returns on
 *               those edges (design_m3.md 1.1). A zero input edge has target LGM3_ZERO,
 *               weight index 0 and zero digits. dec reads handles: _EQUAL only if the two
 *               inputs are the same edge. The nodes it makes are in the cell's node list.
 *
 * USE, by the parts of design_m3.md 7.1 (7.6 is the list): lgm3_node and lgm3_lift feed SB1 to
 * SB4, on nodes built by hand from the list before MakeEdge exists, and SB4 compares lgm3_node's
 * flags bit for bit; lgm3_r4 feeds CA1 and CA2, its exact records CA9; lgm3_edge CA3; lgm3_mk CA4;
 * lgm3_state CA2, CA5, CA6 and CA7.
 *
 * The counts are LGM3_N_<KIND>; every array is checked against them with
 * _Static_assert. Note labels name what each kind pins; step ids (ME, MC, SN, ST) are
 * those of design_m3.md.
 */
"""

C_TYPES = """typedef struct { int64_t a, b, c, d, den; uint8_t t; } lgm3_w_t;
typedef struct { uint8_t n, k, q; uint16_t state, nstate, node, nnode, lift, nlift, edge, nedge, r4, nr4, mk, nmk; } lgm3_cell_t;
typedef struct { uint8_t family, root_j; int16_t root; uint8_t stored[4], quasi[4]; uint32_t amps, root_d, dec; } lgm3_state_t;
typedef struct { uint8_t var, flags, nrows; int16_t low, high; uint16_t high_w; uint32_t high_d, rows; } lgm3_node_t;
typedef struct { int16_t node; uint8_t level, nrows; uint32_t rows; } lgm3_lift_t;
typedef struct { int16_t target; uint8_t level, j; uint16_t w; uint32_t d, min; } lgm3_edge_t;
typedef struct { uint8_t var, j, skip, exact; int16_t t0, t1; uint16_t w; uint32_t b, star; } lgm3_r4_t;
typedef struct { uint8_t var, dec; int16_t low, high, root; uint16_t low_w, high_w, root_w; uint32_t low_d, high_d, root_d; } lgm3_mk_t;
"""

KINDS = ("state", "node", "lift", "edge", "r4", "mk")


class Pool:
    """A growing byte pool; an array that occurs already, anywhere, is shared."""

    def __init__(self):
        self.data = bytearray()

    def put(self, vals):
        vals = [int(v) for v in vals]
        if not vals:
            return 0
        assert all(0 <= v < 256 for v in vals)
        b = bytes(vals)
        i = self.data.find(b)
        if i >= 0:
            return i
        i = len(self.data)
        self.data.extend(b)
        return i


class U16Pool:
    def __init__(self):
        self.data = []
        self.seen = {}

    def put(self, vals):
        key = tuple(vals)
        if key not in self.seen:
            self.seen[key] = len(self.data)
            self.data.extend(vals)
        return self.seen[key]


def flat(rows):
    return [v for r in rows for v in r]


class Weights:
    def __init__(self):
        self.ix = {}
        self.rows = []
        self.index(ZERO)
        self.index(ONE)

    def index(self, a):
        row = ex_row(a)
        if row not in self.ix:
            self.ix[row] = len(self.rows)
            self.rows.append(row)
        return self.ix[row]


def fmt_lines(vals, per=40):
    return "".join("    " + ",".join(str(v) for v in vals[i:i + per]) + ",\n" for i in range(0, len(vals), per))


def c_records(O, pool, apool, W):
    """The C initialisers, kind by kind (field order as in C_TYPES)."""
    P = pool.put
    fam_ix = {f: i for i, f in enumerate(O["family"])}
    out = {}
    out["state"] = []
    for r in O["state"]:
        st = r["stored"] + [0] * (4 - len(r["stored"]))
        qu = r["quasi"] + [0] * (4 - len(r["quasi"]))
        out["state"].append("{%d,%d,%d,{%s},{%s},%d,%d,%d}" % (
            fam_ix[r["family"]], r["root_j"], r["root"], ",".join(map(str, st)), ",".join(map(str, qu)),
            apool.put(r["amps"]), P(r["root_d"]), P(r["dec"])))
    out["node"] = ["{%d,%d,%d,%d,%d,%d,%d,%d}" % (
        r["var"], r["flags"], len(r["rows"]), r["low"], r["high"], r["high_w"], P(r["high_d"]), P(flat(r["rows"])))
        for r in O["node"]]
    out["lift"] = ["{%d,%d,%d,%d}" % (r["node"], r["level"], len(r["rows"]), P(flat(r["rows"]))) for r in O["lift"]]
    out["edge"] = ["{%d,%d,%d,%d,%d,%d}" % (r["target"], r["level"], r["j"], r["w"], P(r["d"]), P(r["min"])) for r in O["edge"]]
    out["r4"] = ["{%d,%d,%d,%d,%d,%d,%d,%d,%d}" % (r["var"], r["j"], r["skip"], r["exact"], r["t0"], r["t1"], r["w"], P(r["b"]), P(r["star"])) for r in O["r4"]]
    out["mk"] = ["{%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d}" % (
        r["var"], r["dec"], r["low"], r["high"], r["root"], r["low_w"], r["high_w"], r["root_w"],
        P(r["low_d"]), P(r["high_d"]), P(r["root_d"])) for r in O["mk"]]
    return out


def write_header(path, O, prov, W):
    pool = Pool()
    apool = U16Pool()
    pool.put([0])                        # offset 0 is a zero, and the empty array
    recs = c_records(O, pool, apool, W)
    L = [LICENSE, "\n", HEADER_DOC.replace("@@PROVENANCE@@", "\n".join(" * " + s for s in prov)), "\n"]
    L.append("#ifndef LIMDD_GEN_M3_FIXTURES_H\n#define LIMDD_GEN_M3_FIXTURES_H\n\n#include <stdint.h>\n\n")
    L.append("#if defined(__GNUC__) || defined(__clang__)\n#define LGM3_UNUSED __attribute__((unused))\n"
             "#else\n#define LGM3_UNUSED\n#endif\n\n")
    L.append('#define LGM3_REF_SHA256 "%s"\n' % SNAP_SHA256)
    L.append("#define LGM3_SEED %d\n" % O["seed"])
    L.append("#define LGM3_LEAF (%d)\n#define LGM3_ZERO (%d)\n" % (LEAF, ZERO_EDGE))
    for i, nm in enumerate(ME_NAMES):
        L.append("#define LGM3_ME_%s %d\n" % (nm, i))
    L.append("#define LGM3_N_U8 %d\n#define LGM3_N_A %d\n#define LGM3_N_W %d\n#define LGM3_N_FAMILY %d\n#define LGM3_N_CELL %d\n"
             % (len(pool.data), len(apool.data), len(W.rows), len(O["family"]), len(O["cell"])))
    for kind in KINDS:
        L.append("#define LGM3_N_%s %d\n" % (kind.upper(), len(recs[kind])))
    L.append("\n" + C_TYPES + "\n")
    L.append("static const char *const lgm3_family[] LGM3_UNUSED = {\n")
    for i in range(0, len(O["family"]), 8):
        L.append("    " + ",".join('"%s"' % f for f in O["family"][i:i + 8]) + ",\n")
    L.append('};\n_Static_assert(sizeof lgm3_family / sizeof lgm3_family[0] == LGM3_N_FAMILY, "lgm3_family");\n\n')
    L.append("static const lgm3_w_t lgm3_w[] LGM3_UNUSED = {\n")
    L.append("".join("    {%d,%d,%d,%d,%d,%d},\n" % r for r in W.rows))
    L.append('};\n_Static_assert(sizeof lgm3_w / sizeof lgm3_w[0] == LGM3_N_W, "lgm3_w");\n\n')
    L.append("static const uint16_t lgm3_a[] LGM3_UNUSED = {\n")
    L.append(fmt_lines(apool.data))
    L.append('};\n_Static_assert(sizeof lgm3_a / sizeof lgm3_a[0] == LGM3_N_A, "lgm3_a");\n\n')
    L.append("static const uint8_t lgm3_u8[] LGM3_UNUSED = {\n")
    L.append(fmt_lines(list(pool.data), 50))
    L.append('};\n_Static_assert(sizeof lgm3_u8 == LGM3_N_U8, "lgm3_u8");\n\n')
    L.append("static const lgm3_cell_t lgm3_cell[] LGM3_UNUSED = {\n")
    for c in O["cell"]:
        L.append("    {%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d},\n" % (
            c["n"], c["k"], c["q"], c["state"], c["nstate"], c["node"], c["nnode"], c["lift"], c["nlift"],
            c["edge"], c["nedge"], c["r4"], c["nr4"], c["mk"], c["nmk"]))
    L.append('};\n_Static_assert(sizeof lgm3_cell / sizeof lgm3_cell[0] == LGM3_N_CELL, "lgm3_cell");\n\n')
    for kind in KINDS:
        L.append("static const lgm3_%s_t lgm3_%s[] LGM3_UNUSED = {\n" % (kind, kind))
        L.append("".join("    %s,\n" % s for s in recs[kind]))
        L.append('};\n_Static_assert(sizeof lgm3_%s / sizeof lgm3_%s[0] == LGM3_N_%s, "lgm3_%s");\n\n'
                 % (kind, kind, kind.upper(), kind))
    L.append("""/** The number of digit sets on m qubits: 1 <= |a| <= min(k+1, m). */
static inline int
lgm3_nsets(int m, int k)
{
    int total = 0, c = 1;
    for (int a = 1; a <= m && a <= k + 1; a++) {
        c = c * (m - a + 1) / a;
        total += c;
    }
    return total;
}

/** The record of (n, k, q), or NULL. */
static inline const lgm3_cell_t *
lgm3_cell_of(int n, int k, int q)
{
    for (int i = 0; i < LGM3_N_CELL; i++)
        if (lgm3_cell[i].n == n && lgm3_cell[i].k == k && lgm3_cell[i].q == q) return &lgm3_cell[i];
    return (const lgm3_cell_t *)0;
}

#endif
""")
    text = "".join(L)
    assert all(ord(ch) < 128 for ch in text), "non-ASCII in the header"
    with open(path, "w") as f:
        f.write(text)
    return len(text), len(pool.data), len(apool.data)


def write_json(path, O, meta):
    lines = ["{"]
    lines.append('"meta": %s,' % json.dumps(meta, sort_keys=True, separators=(",", ":")))
    lines.append('"family": %s,' % json.dumps(O["family"], separators=(",", ":")))
    lines.append('"w": %s,' % json.dumps(O["w"], separators=(",", ":")))
    lines.append('"cell": [')
    for j, c in enumerate(O["cell"]):
        lines.append(json.dumps(c, sort_keys=True, separators=(",", ":")) + ("," if j + 1 < len(O["cell"]) else ""))
    lines.append("],")
    for i, kind in enumerate(KINDS):
        lines.append('"%s": [' % kind)
        recs = O[kind]
        for j, r in enumerate(recs):
            lines.append(json.dumps(r, sort_keys=True, separators=(",", ":")) + ("," if j + 1 < len(recs) else ""))
        lines.append("]" + ("," if i + 1 < len(KINDS) else ""))
    lines.append("}")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ref", default=DEFAULT_REF, help="path to glimdd_ref.py; its sha256 must be the m2 snapshot's")
    ap.add_argument("--seed", type=int, default=DEFAULT_SEED)
    ap.add_argument("--out-dir", default=DEFAULT_OUT_DIR, help="directory of the C header")
    ap.add_argument("--json", metavar="DIR", default=None, help="also write the JSON twin, to this directory")
    ap.add_argument("--cells", default="", help="n:k:q,... a subset, for a pilot only: no limit checks")
    args = ap.parse_args()
    R = load_ref(os.path.abspath(args.ref))
    numpy_version = np.__version__
    python_version = sys.version.split()[0]

    def log(s):
        print(s, flush=True)

    cells = grid()
    if args.cells:
        cells = [tuple(int(a) for a in c.split(":")) for c in args.cells.split(",")]
    O = {"seed": args.seed, "cell": [], "family": [], "w": []}
    for kind in KINDS:
        O[kind] = []
    W = Weights()
    famset = {}
    log("gen_m3_fixtures.py, export_m3_fixtures.py in the archive: the seed is %d, the reference file's sha256 %s;"
        " running on numpy %s under python %s" % (args.seed, SNAP_SHA256, numpy_version, python_version))
    for ci, (n, k, q) in enumerate(cells):
        recs = run_cell(R, ci, n, k, q, args.seed, log)
        c = dict(n=n, k=k, q=q)
        for kind in KINDS:
            c[kind] = len(O[kind])
            c["n" + kind] = len(recs[kind])
            O[kind].extend(recs[kind])
        O["cell"].append(c)
        for r in recs["state"]:
            famset.setdefault(r["family"], None)
    O["family"] = sorted(famset)
    # exact values to table indices, in record order
    for kind in KINDS:
        for r in O[kind]:
            if kind == "state":
                r["amps"] = [W.index(a) for a in r["amps"]]
            elif kind == "node":
                r["high_w"] = W.index(r["high_w"])
            elif kind in ("edge", "r4"):
                r["w"] = W.index(r["w"])
            elif kind == "mk":
                r["low_w"] = W.index(r["low_w"])
                r["high_w"] = W.index(r["high_w"])
                r["root_w"] = W.index(r["root_w"])
    O["w"] = [list(r) for r in W.rows]
    for kind, fields in (("state", ("amps",)), ("node", ("high_w",)), ("edge", ("w",)), ("r4", ("w",)),
                         ("mk", ("low_w", "high_w", "root_w"))):
        for r in O[kind]:
            if O["cell"][r["cell"]]["q"] != 3:
                for f in fields:
                    vals = r[f] if isinstance(r[f], list) else [r[f]]
                    assert all(W.rows[v][5] == 0 for v in vals), "a power of omega_3 on a cell with q | 8"
    prov = ["Written by export_m3_fixtures.py --seed %d (m3 session archive, 2026-11-04/glimdd/m3)" % args.seed,
            "from glimdd_ref.py sha256 %s" % SNAP_SHA256,
            "(the snapshot ../m2/ref_snapshot/glimdd_ref.py of m0-97/glimdd_ref.py),",
            "numpy %s, python %s." % (numpy_version, python_version)]
    os.makedirs(args.out_dir, exist_ok=True)
    hpath = os.path.join(args.out_dir, BASENAME + ".h")
    nbytes, nu8, na = write_header(hpath, O, prov, W)
    meta = dict(seed=args.seed, ref_sha256=SNAP_SHA256, numpy=numpy_version, python=python_version,
                me_names=list(ME_NAMES), leaf=LEAF, zero=ZERO_EDGE)
    jpath = None
    if args.json is not None:
        os.makedirs(args.json, exist_ok=True)
        jpath = os.path.join(args.json, BASENAME + ".json")
        write_json(jpath, O, meta)
    counts = {kind: len(O[kind]) for kind in KINDS}
    log("records %s; weights %d; pools u8 %d a %d" % (counts, len(W.rows), nu8, na))
    log("cut, on purpose: %d candidate states were drawn and %d kept, by the quotas; %d features of candidates stayed uncovered, on small cells (each cell's line says); "
        "the brute-force FRBuilder ran on %d states, not on the cells %s (|G| > %d), where the only check besides FRBuilderAlg's own is verify_m3_fixtures.py's enumeration"
        % (STATS["candidates"], counts["state"], STATS["missed"], STATS["brute_states"], STATS["no_brute"], BRUTE_MAX))
    log("wrote %s (%d bytes)" % (hpath, nbytes))
    if jpath is not None:
        log("wrote %s (%d bytes)" % (jpath, os.path.getsize(jpath)))
    if not args.cells and nbytes > HEADER_LIMIT:
        raise SystemExit("the header is %d bytes, above the limit of %d" % (nbytes, HEADER_LIMIT))


if __name__ == "__main__":
    main()
