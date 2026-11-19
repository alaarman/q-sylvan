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
gen_m4_fixtures.py: fixtures for the M4 tests of the generalised LIMDD, on
the groups G(k,q,X) that also hold the bit flips (design_m4.md 7.9; export_m4_fixtures.py in the
session archive, renamed when step U0 put it in this tree).  The answers come from FRBuilderAlg
of glimdd_ref.py, final copy (sha256 bcf046b3...; the class at its line 4259,
make_edge 4314), which goes with the note glimdd-fully-reduced.tex; this script
writes them to a C header and a JSON twin:

    test/limdd_gen_m4_fixtures.h          C, data only, for #include in the ctests
    DIR/limdd_gen_m4_fixtures.json        the same records, for scripts (--json DIR)

    python3.11 -B -I benchmark/glimdd/gen_m4_fixtures.py [--ref PATH] [--seed S]
                                                         [--out-dir DIR] [--json DIR] [--cells n:k:q,...]

glimdd_ref.py is not in this repository; --ref names a copy of its final version
(default: the one in the session archive, m4/fixture-ref/, so that no __pycache__
lands next to the archived file).  It imports numpy and that file only, whose
SHA-256 it checks and records.  The same seed gives byte-identical files, which
still name export_m4_fixtures.py, this script's name in the archive: --seed
20261114 must reproduce test/limdd_gen_m4_fixtures.h byte for byte, and
benchmark/glimdd/verify_m4_fixtures.py --json FILE checks the JSON twin
independently.  Of that module it calls FRBuilderAlg (4259)
with its make_edge, lstore (4277, which lifts by lift_store 4221) and counts,
coset_min (4239), r4min_class (3930), stab_xzero (3848, which runs kprime
3703), the element arithmetic of XFam (3497), ekey (5480) and, as a
cross-check, the brute-force FRBuilder (3047); nothing else.  Every number
written is an exact integer.  FRBuilderAlg keeps its scalars as doubles, so the
script carries an exact shadow, values (a + b sqrt2 + i (c + d sqrt2)) / den
times a power of omega_3, and asserts at every step that the shadow and the
doubles agree, and that each scalar choice the reference makes in doubles is
the one exact arithmetic makes (design_m4.md 3.2 to 3.4).  The same seed gives
byte-identical files.

Two things are not taken from the reference, and the verifier checks both from
the note's definitions: the flag words (design_m4.md 2.7, TBX; the reference
keeps no flags), and the per-prefix step classes of the state records.

What the records pin, by design_m4.md 7.9 and the parts of its 7.1 that read
them: the stores NodeStab and ST4X give, as stored (lgm4_node); stores read at
higher levels (ST2X, ST3X: lgm4_lift); skip normal forms with fibres (SN3:
lgm4_edge); R4X minima with their scalars, Z_C and the twisted run (MX0 to MX9,
ME6.5: lgm4_r4x); K, K', the parity, R0 (the X-parts of Stab(v) whose top bit is
clear), Z_C and the counts of
the two parts of thm:kprime (NX3, NX4: lgm4_kp); MakeEdge on unreduced labels
under both R2 orders, so swaps, twisted wins, skips and root labels are pinned
whatever node order the library has (ME0 to ME8: lgm4_mk); per-level stored and
quasi counts and the step class of every MakeEdge call of a direct build
(lgm4_state).  R2 orders nodes by index in the library and by creation in the
reference (rem:order), so nothing in a state record depends on that order but
the root edge, which is stated against the cell's node list as built here.
The root node of each worked example (the "ex:" states) also gets one r4x and
one kp record on its own children and high label, in every cell, so that the
paper issues' instances (issue 4 (a) and (b) among them) are records of those
kinds even where the quotas give a cell none.

Checks made before anything is written:
  - every MakeEdge result denotes its residual exactly, and its double agrees
    with the exact value within 1e-9; a node met again has the same exact state;
  - every interior edge of a new node denotes the node's exact halves;
  - every R4X scalar lies in the first sector of its Z_C by exact sign tests
    when that group lies in Q(zeta_8), and twisted comparisons agree with exact
    comparisons; no power of omega_16 that Q(zeta_8) lacks is ever needed;
  - the brute-force FRBuilder (3047) on the same states gives the same table and
    the same root edges, where |G(n,k,q,X)| <= BRUTE_MAX.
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

# numpy on one thread, unless the caller chose otherwise; set before numpy loads
os.environ.update({name: os.environ.get(name, "1") for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")})
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402 (after the thread limits)

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_REF = os.path.expanduser(
    "~/Documents/wip/q-sylvan-session-archive/2026-11-04/glimdd/m4/fixture-ref/glimdd_ref.py")
DEFAULT_OUT_DIR = os.path.normpath(os.path.join(HERE, "..", "..", "test"))
REF_SHA256 = "bcf046b3e09d139b26153693cdd5e4f0989b8edbdfb70e49c80919449322b124"
BASENAME = "limdd_gen_m4_fixtures"
DEFAULT_SEED = 20261114
HEADER_LIMIT = 300000                   # bytes; the task's limit
BRUTE_MAX = 70000                       # brute-force FRBuilder cross-check up to this many group elements
TOL = 1e-9
NMAX = 6                                # the largest cell has 6 qubits

LEAF = -1
ZERO_EDGE = -2
NEW_NODE = -3
# The step a MakeEdge call ends in (design_m4.md 1.1).  NODE and SWAP: two distinct targets, without and with
# the R2 swap; SAME and TWIST: one target, after the twisted run, the untwisted candidate kept or the twisted one.
ME_ZERO, ME_DEAD_LOW, ME_DEAD_HIGH, ME_EQUAL, ME_SKIP, ME_NODE, ME_SWAP, ME_SAME, ME_TWIST = range(9)
ME_NAMES = ("ZERO", "DEAD_LOW", "DEAD_HIGH", "EQUAL", "SKIP", "NODE", "SWAP", "SAME", "TWIST")
# the class a state record keeps: what does not depend on the order of R2
STATE_CLASS = {ME_ZERO: ME_ZERO, ME_DEAD_LOW: ME_DEAD_LOW, ME_DEAD_HIGH: ME_DEAD_HIGH, ME_EQUAL: ME_EQUAL,
               ME_SKIP: ME_SKIP, ME_NODE: ME_NODE, ME_SWAP: ME_NODE, ME_SAME: ME_SAME, ME_TWIST: ME_SAME}


def load_ref(path):
    with open(path, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    if sha != REF_SHA256:
        raise SystemExit("glimdd_ref.py sha256 %s, expected %s" % (sha, REF_SHA256))
    spec = importlib.util.spec_from_file_location("glimdd_ref", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# exact scalars: x * omega_3^t with x in Q(zeta_8), a tuple (c0, c1, c2, c3, t)
# in the basis 1, z, z^2, z^3 with z = exp(2 pi i / 8), z^4 = -1.  omega_3 is not
# in Q(zeta_8), so a nonzero value has one such form.  Products and inverses
# stay in the form; sums only arise between values of one t.
# ---------------------------------------------------------------------------

F0 = Fr(0)
ZERO = (F0, F0, F0, F0, 0)
ONE = (Fr(1), F0, F0, F0, 0)
SQRT3_2 = math.sqrt(3.0) / 2.0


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


def ex_div(a, b):
    return ex_mul(a, ex_inv(b))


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


def ex_abs2(a):
    """|a|^2 as (u, v) with u + v sqrt2, exact (omega_3^t has modulus 1)."""
    x = (a[0], a[1], a[2], a[3], 0)
    n = ex_mul(x, ex_galois(x, 7))                   # a times its conjugate
    ra, rb, rc, rd = ex_parts(n)
    assert rc == 0 and rd == 0
    return (ra, rb)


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


def ex_octant(a):
    """The o in 0..7 with arg a in [o pi / 4, (o + 1) pi / 4), by exact signs; a in Q(zeta_8), nonzero."""
    assert a[4] == 0 and not ex_is_zero(a)
    ra, rb, rc, rd = ex_parts(a)
    re, im = sign_s2(ra, rb), sign_s2(rc, rd)
    rmi, rpi = sign_s2(ra - rc, rb - rd), sign_s2(ra + rc, rb + rd)
    if re > 0 and im >= 0:
        return 0 if rmi > 0 else 1
    if re <= 0 and im > 0:
        return 2 if rpi > 0 else 3
    if re < 0 and im <= 0:
        return 4 if rmi < 0 else 5
    return 6 if rpi < 0 else 7


def z8(j):
    j %= 8
    c = [0, 0, 0, 0]
    c[j % 4] = -1 if j >= 4 else 1
    return ex(c[0], c[1], c[2], c[3])


I_ = z8(2)
SQ2 = ex(0, 1, 0, -1)                   # z - z^3 = sqrt 2
INV_SQ2 = ex(0, Fr(1, 2), 0, Fr(-1, 2))
W3 = ex(1, 0, 0, 0, 1)


def wq(N, j):
    """omega_N^j, exact.  N | 8, or N in {3, 6, 12}; N = 16 for even j only (Q(zeta_8) has no odd power)."""
    j %= N
    if N == 1:
        return ONE
    if 8 % N == 0:
        return z8((8 // N) * j)
    if N == 16:
        assert j % 2 == 0, "an odd power of omega_16 (design_m4.md 3.3 rules it out on exact weights)"
        return z8(j // 2)
    if N == 3:
        return ex(1, 0, 0, 0, j)
    if N == 6:                           # omega_6 = -omega_3^2
        return ex_mul(z8(4 * j), ex(1, 0, 0, 0, 2 * j))
    if N == 12:                          # omega_12 = -i omega_3
        return ex_mul(z8(6 * j), ex(1, 0, 0, 0, j))
    raise AssertionError("no exact omega_%d" % N)


def is_exactly_one(a):
    return a == ONE


def q2_mul(u, v):
    """(r, s) * (r', s') in Q(sqrt 2), r + s sqrt 2."""
    return (u[0] * v[0] + 2 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def q2_sub(u, v):
    return (u[0] - v[0], u[1] - v[1])


def q2_sign(u):
    return sign_s2(u[0], u[1])


def sign_sqrt3(A, B):
    """The sign of A + B sqrt 3 for A, B in Q(sqrt 2), exact."""
    sa, sb = q2_sign(A), q2_sign(B)
    if sb == 0:
        return sa
    if sa == 0 or sa == sb:
        return sb
    d = q2_sign(q2_sub(q2_mul(A, A), q2_mul((3 * B[0], 3 * B[1]), B)))
    return sa if d > 0 else (sb if d < 0 else 0)


def ex_reim(x):
    """(Re, Im) of the Q(zeta_8) part, each in Q(sqrt 2)."""
    ra, rb, rc, rd = ex_parts(x)
    return (ra, rb), (rc, rd)


def ex_sector24(a):
    """The s in 0..23 with arg a in [s pi / 12, (s + 1) pi / 12), exact: the octant of the Q(zeta_8) part, the
    third of it by tan(pi / 12) = 2 - sqrt 3 and tan(pi / 6) = 1 / sqrt 3 (squares in Q(sqrt 2)), then the power
    of omega_3, which turns by 8 of these sectors."""
    assert not ex_is_zero(a)
    x = (a[0], a[1], a[2], a[3], 0)
    o = ex_octant(x)
    re, im = ex_reim(ex_mul(x, z8(-o)))              # arg in [0, pi / 4): re > 0, im >= 0
    lt12 = q2_sign(q2_sub(q2_mul(q2_sub((2 * re[0], 2 * re[1]), im), q2_sub((2 * re[0], 2 * re[1]), im)),
                          q2_mul((3 * re[0], 3 * re[1]), re))) > 0
    lt6 = q2_sign(q2_sub(q2_mul(re, re), q2_mul((3 * im[0], 3 * im[1]), im))) > 0
    s = 3 * o + (0 if lt12 else (1 if lt6 else 2))
    return (s + 8 * a[4]) % 24


def ex_arg_less(a, b):
    """arg a < arg b, both read in [0, 2 pi), exact."""
    sa, sb = ex_sector24(a), ex_sector24(b)
    if sa != sb:
        return sa < sb
    # one sector of width pi / 12: arg b > arg a iff Im(b conj(a)) > 0; b conj(a) = y omega_3^s
    y = ex_mul((b[0], b[1], b[2], b[3], 0), ex_galois((a[0], a[1], a[2], a[3], 0), 7))
    s = (b[4] - a[4]) % 3
    re, im = ex_reim(y)
    if s == 0:
        return q2_sign(im) > 0
    if s == 1:                                       # Im(y omega_3) = (sqrt3 Re y - Im y) / 2
        return sign_sqrt3((-im[0], -im[1]), re) > 0
    return sign_sqrt3((-im[0], -im[1]), (-re[0], -re[1])) > 0


def ex_label_less(xa, da, la, xb, db, lb):
    """def:order on two labels: the X-part, the digits, then (|lambda|, arg lambda), exactly."""
    if xa != xb:
        return xa < xb
    if tuple(da) != tuple(db):
        return tuple(da) < tuple(db)
    na, nb = ex_abs2(la), ex_abs2(lb)
    if na != nb:
        return sign_s2(nb[0] - na[0], nb[1] - na[1]) > 0
    if la == lb:
        return False
    return ex_arg_less(la, lb)


def in_first_sector(a, N):
    """arg a in [0, 2 pi / N), exact, for N dividing 24 (N = 16 cannot occur on these weights, design_m4.md 3.3)."""
    assert 24 % N == 0, "a sector of Z_C = <omega_%d>, which exact weights here cannot meet" % N
    return ex_sector24(a) < 24 // N


# ---------------------------------------------------------------------------
# groups: the note's digit sets, order (15), masks over basis-index bits;
# a label lambda D(d) X^x maps v to the state whose entry at y is lambda omega_q^(f_d(y)) times v at y ^ x
# ---------------------------------------------------------------------------

_SETS = {}


def sets_of(m, k):
    key = (m, k)
    if key not in _SETS:
        sets = []
        for arity in reversed(range(1, min(k + 1, m) + 1)):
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


def apply_label(x, d, lam, vec, m, k, q):
    """lam D(d) X^x vec, exact."""
    out = []
    for y in range(len(vec)):
        a = vec[y ^ x]
        out.append(ZERO if ex_is_zero(a) else ex_mul(ex_mul(lam, wq(q, fd(d, y, m, k) % q)), a))
    return out


def label_scalar(x, d, r, u, m, k, q):
    """The lambda with r = lambda D(d) X^x u, read at the first nonzero entry of r; None if r is zero."""
    y0 = first_nonzero(r)
    if y0 < 0:
        return None
    a = u[y0 ^ x]
    assert not ex_is_zero(a), "supports do not match"
    return ex_div(r[y0], ex_mul(wq(q, fd(d, y0, m, k) % q), a))


def first_nonzero(vec):
    for y, a in enumerate(vec):
        if not ex_is_zero(a):
            return y
    return -1


def lifted_vec(v, r):
    return list(v) * (1 << r)


def popcount(x):
    return int(x).bit_count()


# ---------------------------------------------------------------------------
# the grid: design_m4.md 7.3 (design_verification.md 2.1 with X), and the cells
# beyond the C oracle that 7.9 names; how many records each cell gets
# ---------------------------------------------------------------------------

def grid():
    cells = []
    for q, nmax, kmax in ((1, 4, 3), (2, 4, 3), (4, 4, 1), (3, 3, 2), (8, 3, 2), (6, 3, 1)):
        for n in range(1, nmax + 1):
            for k in range(0, min(n, kmax) + 1):
                cells.append((n, k, q))
    # beyond the C oracle (design_m4.md 7.9, design_verification.md 2.8): nodes over children of m = 5 qubits at
    # k = 0, and over children of m = 3 qubits at k = 2 with q = 8
    cells += [(6, 0, 2), (6, 0, 3), (6, 0, 4), (4, 2, 8)]
    return sorted(cells)


def group_size(n, k, q):
    return (q ** nsets(n, k)) << n


def tier(n, k, q):
    """How much of the header a cell earns, by what the C oracle (LGO_MAX_QUBITS 5, LGO_ENUM_MAX 2^26) costs on it.
    0: q = 1 or tiny groups, which C enumerates whole.  3: beyond the oracle.  1, 2: in between, 2 where C affords
    single states only."""
    size = group_size(n, k, q)
    if n > 5 or size > (1 << 26):
        return 3
    if q == 1 or size < (1 << 10):
        return 0
    if size >= (1 << 16):
        return 2
    return 1


QUOTA = {
    # tier: states by n, then r4x, edge, lift, kp, mk
    0: dict(state={1: 2, 2: 3, 3: 4, 4: 4}, r4x=1, edge=1, lift=0, kp=0, mk=1),
    1: dict(state={1: 3, 2: 6, 3: 8, 4: 8}, r4x=6, edge=3, lift=2, kp=4, mk=5),
    2: dict(state={2: 8, 3: 14, 4: 14}, r4x=20, edge=6, lift=5, kp=16, mk=10),
    3: dict(state={4: 20, 6: 12}, r4x=44, edge=12, lift=8, kp=44, mk=20),
}


# ---------------------------------------------------------------------------
# inputs: exact state families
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
    if not M:
        return []
    return list(map(int, rng.integers(q, size=M)))


def lam_pool(q):
    """Scalars for labels: roots of unity the cell's weights hold, and moduli other than 1."""
    if q in (3, 6):
        return [ONE, wq(3, 1), wq(3, 2), wq(6, 1), wq(12, 1), ex(2), ex_mul(ex(2), wq(3, 1)), ex(Fr(1, 2)), I_, z8(1),
                ex(1, 0, 1), ex(3, 0, -4)]
    roots = [wq(2 * q, j) for j in range(2 * q)] if 2 * q <= 8 else [wq(q, j) for j in range(q)]
    return roots + [ex(2), ex_mul(ex(2), wq(q, q - 1)), ex(Fr(1, 2)), I_, z8(1), ex(1, 0, 1), SQ2, ex(3, 0, -4)]


def rand_lam(rng, q):
    p = lam_pool(q)
    return p[int(rng.integers(len(p)))]


def hypergraph(n, edges, p):
    """omega_p^(sum of the mult over the edges within y), exact."""
    out = []
    for y in range(1 << n):
        e = 0
        for a, mult in edges:
            if all(y & (1 << (n - 1 - i)) for i in a):
                e += mult
        out.append(wq(p, e % p))
    return out


def rand_edges(rng, n, p, maxsize=None, count=None):
    widest = min(maxsize or n, n)
    how_many = count if count else int(rng.integers(1, 5))

    def one_edge():
        width = int(rng.integers(1, widest + 1))
        support = tuple(sorted(map(int, rng.choice(n, size=width, replace=False))))
        mult = 0
        if p > 1:
            mult = int(rng.integers(1, p))
        return support, mult

    return [one_edge() for _ in range(how_many)]


def gate_1q(v, n, i, f):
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
        elif name == "X":
            v = gate_1q(v, n, int(rng.integers(n)), lambda a, b: (b, a))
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


def span_bits(V):
    elems = [0]
    for b in V:
        elems = elems + [e ^ b for e in elems]
    return set(elems)


def literal_states(n, k, q):
    """The worked examples of design_m4.md 1.9 and the note's examples of the paper issues, on the cells they name,
    with exact amplitudes.  exa:omega2q (c) at q = 4 and 8 needs omega_16 and omega_32, which no exact weight here has:
    those rows are the C test's, on doubles."""
    m1 = ex_neg(ONE)
    c = ex(Fr(3, 2), 0, Fr(1, 2))                      # 1.5 + 0.5 i
    w8 = z8(1)
    table = [
        # lem:phases: one-qubit states whose stabiliser needs an odd power of omega_2q
        ("ex:phases_x", 1, 0, 1, [ONE, m1]),
        ("ex:phases_pauli", 1, 0, 2, [ONE, I_]),
        ("ex:phases_q4", 1, 0, 4, [ONE, w8]),
        # exa:prop14-fails (a): w0 = w1 = |1>, labels -I and Z, with X
        ("ex:prop14a", 2, 0, 2, [ZERO, ONE, ZERO, m1]),
        # exa:prop14-fails (b), Pauli: w = |0> + i|1>, high label c Z (the same state as -i c X w)
        ("ex:prop14b", 2, 0, 2, [ONE, I_, c, ex_mul(ex_neg(I_), c)]),
        # exa:prop14-fails (c), <X>: |0>|+> + c|1>|-> and |0>|+> - c|1>|->
        ("ex:prop14c_plus", 2, 0, 1, [ONE, ONE, c, ex_neg(c)]),
        ("ex:prop14c_minus", 2, 0, 1, [ONE, ONE, ex_neg(c), c]),
        # exa:prop14-fails (d), (d'), with X
        ("ex:prop14d", 3, 1, 2, [ZERO, ONE, ONE, ONE, ZERO, ONE, ONE, ONE]),
        ("ex:prop14d_prime", 3, 1, 2, [ZERO, ONE, ONE, ONE, ZERO, ONE, ONE, m1]),
        # exa:omega2q (a), issue 4 (a): children |+>|0> and (|0> + i|1>)|1>, labels I and i
        ("ex:omega2q_a", 3, 1, 2, [ONE, ZERO, ONE, ZERO, ZERO, ONE, ZERO, I_]),
        ("ex:omega2q_a_i", 3, 1, 2, [ONE, ZERO, ONE, ZERO, ZERO, I_, ZERO, m1]),
        # exa:omega2q (c) at q = 2: w = |0> + 2|1>, L1 = omega_8 X
        ("ex:omega2q_c", 2, 0, 2, [ONE, ex(2), ex_mul(ex(2), w8), w8]),
        # issue 4 (b): w0 = w1 = |00> + |11>, L1 = omega_8^5 (R_4^3)_b X_a X_b
        ("ex:issue4b", 3, 0, 4, [ONE, ZERO, ZERO, ONE, z8(5), ZERO, ZERO, z8(3)]),
        # issue 9: |00> + |11>, an X-part on a node of k + 1 qubits
        ("ex:issue9", 2, 1, 2, [ONE, ZERO, ZERO, ONE]),
        # ME2 with X: |1>|+> and |0>|+>, one node
        ("ex:me2_low", 2, 0, 2, [ZERO, ZERO, ONE, ONE]),
        ("ex:me2_high", 2, 0, 2, [ONE, ONE, ZERO, ZERO]),
        # R2: the children ordered by creation, a swap
        ("ex:r2", 3, 0, 2, [ONE, ex(2), ZERO, ONE, ex(3), I_, ONE, ZERO]),
        # cor:trivX (b): |0> + 2|1> under a label whose square has a top digit, and under one whose square has none
        ("ex:trivx_b", 2, 0, 4, [ONE, ex(2), I_, ex_mul(ex(2), ex_neg(ONE))]),
        ("ex:trivx_b_none", 2, 0, 4, [ONE, ex(2), ex(2), ONE]),
    ]
    return [(tag, amps) for tag, a, b, cq, amps in table if (a, b, cq) == (n, k, q)]


def coset_state(rng, n, q, V, alpha):
    """Equal amplitudes on y0 ^ span(V), then a diagonal phase from the cell's roots, and on a few entries a random
    nonzero factor: children that share X-symmetries (sec:kprime)."""
    N = 1 << n
    y0 = int(rng.integers(N))
    v = [ZERO] * N
    for s in sorted(span_bits(V)):
        v[y0 ^ s] = ONE
    p = q if q > 1 else 2
    ph = hypergraph(n, rand_edges(rng, n, p), p) if q > 1 else [ONE] * N
    v = [ex_mul(a, b) for a, b in zip(v, ph)]
    if rng.random() < 0.25:
        v = [ex_mul(a, alpha[int(rng.integers(1, len(alpha)))]) if not ex_is_zero(a) and rng.random() < 0.3 else a
             for a in v]
    return v


def rand_xlabel(rng, m, k, q):
    """(x, d, lambda): a random label with an X-part, read on m qubits."""
    x = int(rng.integers(1 << m)) if m else 0
    return x, rand_digits(rng, q, nsets(m, k)), rand_lam(rng, q)


def candidates(rng, n, k, q, mult):
    """(family, amps) lists, in a fixed order; exact throughout."""
    N = 1 << n
    out = []
    Mc = nsets(n - 1, k)
    if q in (3, 6):
        alpha_d, alpha_s = alq3_6(), alq3_3()
        ps = (3, 2, 4, 8) if q == 3 else (6, 3, 2, 4)
    else:
        alpha_d, alpha_s = al6(), al3()
        ps = (2, 4, 8)

    def add(fam, v):
        if first_nonzero(v) >= 0:
            out.append((fam, v))

    for y in sorted({0, N - 1} | {int(v) for v in rng.integers(N, size=mult)}):
        v = [ZERO] * N
        v[y] = ONE
        add("basis", v)
    add("plus", [ONE] * N)
    if n >= 2:
        for tail in (ONE, ex_neg(ONE), I_, wq(2 * q, 1) if 2 * q <= 8 or q in (3, 6) else z8(1)):
            v = [ZERO] * N
            v[0], v[N - 1] = ONE, tail
            add("ghz", v)
        v = [ZERO] * N
        for i in range(n):
            v[1 << i] = ONE
        add("w", v)
    if n == 1:
        for _ in range(10 * mult):
            add("al12", rand_amps(rng, N, al12() if q not in (3, 6) else alq3_6()))
        return out
    if n <= 3:
        add("chirp", [wq(8, (u * u) * (8 // N)) if q not in (3, 6) else wq(3, u * u) for u in range(N)])
    for _ in range(2 * mult):
        add("dense", rand_amps(rng, N, alpha_d, zero_p=0.0))
        add("sparse", rand_nonzero(rng, N, alpha_d, zero_p=0.6))
        add("sign", rand_nonzero(rng, N, alpha_s))
        add("bool", rand_nonzero(rng, N, al2(), zero_p=0.5))
    for p in ps:
        for _ in range(mult):
            add("hyper_p%d" % p, hypergraph(n, rand_edges(rng, n, p), p))
            w = [ex(1 << bin(y).count("1")) for y in range(N)]
            add("biased_p%d" % p, [ex_mul(a, b) for a, b in zip(w, hypergraph(n, rand_edges(rng, n, p), p))])
    # cosets of linear codes: R(v) nonzero (CSS states, design_m4.md 5)
    for _ in range(3 * mult):
        rank = int(rng.integers(1, n))
        V = []
        while len(V) < rank:
            V.append(int(rng.integers(1, N)))
        shift = int(rng.integers(N))
        span = span_bits(V)
        add("css", [ONE if (y ^ shift) in span else ZERO for y in range(N)])
    for _ in range(3 * mult):
        nv = int(rng.integers(1, n + 1))
        V = []
        while len(V) < nv:
            V.append(int(rng.integers(1, N)))
        add("coset", coset_state(rng, n, q, V, alpha_d))
    for _ in range(mult):
        v = [ONE]
        pool = [[ONE, ZERO], [ZERO, ONE], [ONE, ONE], [ONE, I_], [ONE, ex_neg(ONE)], [ONE, ex(2)], [ONE, z8(1)], [ex(2), ONE]]
        if q in (3, 6):
            pool += [[ONE, wq(3, 1)], [ONE, wq(3, 2)]]
        for _ in range(n):
            v = kron(v, pool[int(rng.integers(len(pool)))])
        add("product", v)
    # lifts and LIM images of lifts: skips with X-parts on skipped qubits (lem:xzero, lem:tlift)
    for _ in range(2 * mult):
        r = int(rng.integers(1, n))
        w = rand_nonzero(rng, 1 << (n - r), alpha_d, zero_p=float(rng.choice([0.0, 0.4, 0.6])))
        add("lift", lifted_vec(w, r))
        x, d, lam = rand_xlabel(rng, n, k, q)
        add("hlift", apply_label(x, d, lam, lifted_vec(w, r), n, k, q))
    # |0>w + |1> g w with g in D_{k-1} (skips), the near miss with a top digit, and X-images |0>w + |1> L w,
    # one child under a label with an X-part (the twisted run, ME6.5; prop:xone)
    Tc = sets_of(n - 1, k)[2]
    for _ in range(3 * mult):
        w = rand_nonzero(rng, N // 2, alpha_s, zero_p=float(rng.choice([0.0, 0.3, 0.6])))
        d = rand_digits(rng, q, Mc)
        for j in range(Tc):
            d[j] = 0
        cc = int(rng.integers(q))
        add("gt", w + apply_label(0, d, wq(q, cc), w, n - 1, k, q))
        if Tc:
            e = list(d)
            e[int(rng.integers(Tc))] = int(rng.integers(1, q)) if q > 1 else 0
            add("gt_near", w + apply_label(0, e, wq(q, cc), w, n - 1, k, q))
        x, d2, lam = rand_xlabel(rng, n - 1, k, q)
        if rng.random() < 0.5:
            lam = wq(2 * q, int(rng.integers(2 * q))) if (2 * q <= 8 or q in (3, 6)) else wq(q, int(rng.integers(q)))
        add("xsame", w + apply_label(x, d2, lam, w, n - 1, k, q))
    # two children sharing an X-symmetry, under a label with an X-part (K nonzero, thm:kprime)
    for _ in range(3 * mult):
        V = [1]
        if N > 2:
            nv = int(rng.integers(1, n))
            V = [int(rng.integers(1, N // 2)) for _ in range(nv)]
        w0 = coset_state(rng, n - 1, q, V, alpha_d)
        w1 = w0
        if rng.random() < 0.75:
            V1 = V
            if rng.random() >= 0.7:
                V1 = [int(rng.integers(1, N // 2))]
            w1 = coset_state(rng, n - 1, q, V1, alpha_d)
        x, d, lam = rand_xlabel(rng, n - 1, k, q)
        add("xpair", w0 + apply_label(x, d, lam, w1, n - 1, k, q))
    for _ in range(2 * mult):
        w0 = rand_nonzero(rng, N // 2, al2(), zero_p=0.6)
        w1 = rand_nonzero(rng, N // 2, al2(), zero_p=0.6) if rng.random() < 0.7 else w0
        x, d, lam = rand_xlabel(rng, n - 1, k, q)
        add("pair", w0 + apply_label(x, d, lam, w1, n - 1, k, q))
    gates_c = ["H", "S", "CZ", "CX", "H", "X"]
    for _ in range(mult):
        add("clifford", rand_circuit(rng, n, gates_c, 4 * n))
        if q not in (3, 6):
            add("clifford_t", rand_circuit(rng, n, gates_c + ["T"], 4 * n))
    return out


# ---------------------------------------------------------------------------
# a cell: one FRBuilderAlg with its unique table, and the exact shadow
# ---------------------------------------------------------------------------

R4LOG = []          # every call of r4min_class since the last clear: (lam, result)


def install_r4_log(R):
    """Record the calls of r4min_class the reference makes, by its module name (make_edge, node_stab and
    equal_candidates look it up at call time).  Nothing else changes."""
    if getattr(R, "_m4_logged", False):
        return
    orig = R.r4min_class

    def logged(F, S0, S1, L1hat, lam, move=True):
        res = orig(F, S0, S1, L1hat, lam, move)
        R4LOG.append((F, L1hat, complex(lam), res))
        return res
    R.r4min_class = logged
    R._m4_logged = True


class Flip(int):
    """A node index whose order against another Flip is reversed: the other R2 order for one MakeEdge call."""

    def __lt__(self, other):
        if isinstance(other, Flip):
            return int.__gt__(self, other)
        return int.__lt__(self, other)

    def __gt__(self, other):
        if isinstance(other, Flip):
            return int.__lt__(self, other)
        return int.__gt__(self, other)


COVER = {}         # kind -> Counter of the features of the records chosen


def cover(kind, cands, idx):
    c = COVER.setdefault(kind, {})
    for i in idx:
        for f in cands[i][1]:
            c[f] = c.get(f, 0) + 1


STATS = {"brute_states": 0, "no_brute": [], "missed": 0, "candidates": 0, "r4_calls": 0, "twist_cmp": 0,
         "sector_exact": 0}


class Cell:
    def __init__(self, R, n, k, q, exact=True):
        self.R, self.n, self.k, self.q, self.exact = R, n, k, q, exact
        self.Ba = R.FRBuilderAlg(n, k, q, True)
        self.v = {LEAF: [ONE]}          # exact node states; a node's vector has 2^(n - lvl(t)) amplitudes
        self.hi = {}                    # node -> (x, digits, exact scalar) of the high label, or None
        self.flags = {}                 # node -> flag word, design_m4.md 2.7
        self._st = {}
        self.sn_x = False               # did the last root reduction change the X-part?
        orig = self.Ba.snf_alg

        def snf(Fn, g, lam, t, ell):
            out = orig(Fn, g, lam, t, ell)
            self.sn_x = int(out[0]) != int(g[2])
            return out
        self.Ba.snf_alg = snf

    def lvl(self, t):
        return self.Ba.lvl(t)

    # -- TBX (design_m4.md 2.7): KT_i by lem:trule, rho by cor:trivX; FRBuilderAlg keeps no flags
    def tbit(self, t, i):
        if i > self.k or t == LEAF:
            return True
        return bool((self.flags[t] >> i) & 1)

    def rho_bit(self, t):
        return t == LEAF or bool((self.flags[t] >> (self.k + 1)) & 1)

    def rho_read(self, e, var):
        if e is None or self.lvl(e[1]) != var + 1:
            return False
        return self.rho_bit(e[1])

    def tflags(self, var, e0, e1):
        """The word of design_m4.md 2.7 for the node (var, e0, e1), each edge (label, target) or None if zero: bit i,
        i <= k, set where T_i is known, bit k + 1 where rho is known."""
        k, q = self.k, self.q
        live = [e for e in (e0, e1) if e is not None]
        # T_i: all of them where q is 1 (D_k is trivial); none past a zero edge (lem:tlift); else lem:trule's pairs
        word = 0
        if q == 1:
            word = (1 << (k + 1)) - 1
        elif len(live) == 2:
            a, b = e0[1], e1[1]
            for i in range(k + 1):
                if any(self.tbit(u, i) and self.tbit(w, i + 1) for u, w in ((a, b), (b, a))):
                    word |= 1 << i
        # rho: the live child's past a zero edge; with two targets either child's; with one, cor:trivX (b)'s integer test
        if len(live) == 1:
            known = self.rho_read(live[0], var)
        elif len(live) == 2 and e0[1] != e1[1]:
            known = self.rho_read(e0, var) or self.rho_read(e1, var)
        elif len(live) == 2:
            known = self.tbit(e0[1], 0) and self.rho_read(e0, var) and self.square_top(var, e1[0])
        else:
            known = False
        if known:
            word |= 1 << (k + 1)
        return word

    def square_top(self, var, label):
        """Whether the square of the label (x, d, scalar), read at level var + 1, has a digit on one of that level's top
        sets a: there it is (1 + chi_a(x)) d_a, which is nonzero iff chi_a(x) = +1 and 2 d_a is not 0 in Z_q."""
        (x, d, _) = label
        _, masks, T, _ = sets_of(self.n - var - 1, self.k)
        return any(popcount(mk & int(x)) % 2 == 0 and (2 * int(dj)) % self.q for mk, dj in zip(masks[:T], d))

    # -- MakeEdge, classified
    def make_edge(self, level, low, high):
        ev, alg = self.Ba.events, self.Ba.alg
        before = (ev["dead"], ev["equal_edges"], ev["skip"], ev["swap"], ev["twist_wins"], alg["twisted"])
        del R4LOG[:]
        e = self.Ba.make_edge(level, low, high)
        if all(z is None for z in (low, high)):
            code = ME_ZERO
        elif ev["dead"] != before[0]:
            code = ME_DEAD_LOW if low is None else ME_DEAD_HIGH
        elif ev["equal_edges"] != before[1]:
            code = ME_EQUAL
        elif ev["skip"] != before[2]:
            code = ME_SKIP
        elif ev["swap"] != before[3]:
            code = ME_SWAP
        elif alg["twisted"] != before[5]:
            code = ME_TWIST if ev["twist_wins"] != before[4] else ME_SAME
        else:
            code = ME_NODE
        self.check_r4_calls(level, low, high, code)
        if e is not None and e[1] != LEAF and int(e[1]) not in self.flags:
            _, a, b = self.Ba.nodes[e[1]]
            self.flags[int(e[1])] = self.tflags(level, a, b)
        return e, code

    def check_r4_calls(self, level, low, high, code):
        """The scalar choices of this call's R4X runs (MX7) and the twisted comparison (ME6.5), against exact
        arithmetic: the chosen scalar lies in the first sector of Z_C; candidates of one group part are compared
        with a margin in doubles here, and exactly where the inputs are exact (r4x and mk records)."""
        for F, L1hat, lam, res in R4LOG:
            STATS["r4_calls"] += 1
            mu = res.scalar(F)
            t = math.atan2(mu.imag, mu.real) % (2 * math.pi)
            w = 2 * math.pi / res.Z
            ok = (t < w - 1e-6 and (t > 1e-6 or abs(mu.imag) < 1e-12 * max(1.0, abs(mu)))) or t > 2 * math.pi - 1e-7
            assert ok, "an R4X scalar within 1e-6 of a sector boundary: %r, Z = %d" % (mu, res.Z)
        if code in (ME_SAME, ME_TWIST):
            # the last two runs of make_edge are the untwisted and the twisted one
            (Fu, _, _, ru), (Fw, _, _, rw) = R4LOG[0], R4LOG[1]
            ku, kw = ru.key(Fu), rw.key(Fw)
            if ku[:2] == kw[:2]:
                STATS["twist_cmp"] += 1
                assert abs(ku[2] - kw[2]) > 1e-6 or abs(ku[3] - kw[3]) > 1e-6 or ku == kw, \
                    "the twisted comparison is too close to decide in doubles"

    # -- the exact shadow
    def absorb(self, e, r, ell):
        """r is the exact state the edge e must denote, read at ell.  Returns (x, digits, exact scalar)."""
        n, k, q = self.n, self.k, self.q
        m = n - ell
        (x, d, mu), t = e
        x = int(x)
        d = [int(v) % q for v in d]
        assert len(d) == nsets(m, k) and len(r) == 1 << m and 0 <= x < (1 << m)
        y0 = first_nonzero(r)
        assert y0 >= 0, "a live edge for the zero state"
        lv = self.lvl(t)
        assert ell <= lv <= n
        if int(t) in self.v:
            u = lifted_vec(self.v[int(t)], lv - ell)
            lam = label_scalar(x, d, r, u, m, k, q)
        else:
            # the node is new: its state is the label's inverse applied to r, so read the scalar from mu and the
            # first entry of the node, which is 1 (every node with X has a live low edge, ME2)
            u0 = [ZERO] * len(r)
            for y in range(len(r)):
                a = r[y ^ x]
                u0[y] = ZERO if ex_is_zero(a) else ex_mul(wq(q, (-fd(d, y ^ x, m, k)) % q), a)
            z = first_nonzero(u0)
            lam = u0[z]                                   # the node's first amplitude is 1
            u = [ex_div(a, lam) for a in u0]
            block = 1 << (n - lv)
            v = u[:block]
            assert u == lifted_vec(v, lv - ell), "the edge does not denote a lifted state"
            self.new_node_exact(int(t), v)
        assert abs(ex_complex(lam) - complex(mu)) <= TOL * max(1.0, abs(mu)), "root scalar %r against %r" % (ex_complex(lam), mu)
        assert apply_label(x, d, lam, u, m, k, q) == r, "the edge does not denote its residual"
        return x, d, lam

    def new_node_exact(self, t, v):
        n, k, q = self.n, self.k, self.q
        ell, e0, e1 = self.Ba.nodes[t]
        m = n - ell
        half = 1 << (m - 1)
        assert len(v) == 1 << m
        assert e0 is not None, "a node with a zero low edge under X"
        (x, d, mu), c0 = e0
        c0 = int(c0)
        assert int(x) == 0, "an X-part on a low edge"
        assert all(int(a) == 0 for a in d) and abs(mu - 1) < TOL, "a low label other than I"
        assert v[:half] == lifted_vec(self.v[c0], self.lvl(c0) - ell - 1), "low edge of node %d" % t
        if e1 is None:
            assert all(ex_is_zero(a) for a in v[half:])
            self.hi[t] = None
        else:
            (x, d, mu), c1 = e1
            c1 = int(c1)
            x = int(x)
            d = [int(a) % q for a in d]
            u = lifted_vec(self.v[c1], self.lvl(c1) - ell - 1)
            lam = label_scalar(x, d, v[half:], u, m - 1, k, q)
            assert abs(ex_complex(lam) - complex(mu)) <= TOL * max(1.0, abs(mu)), "high scalar of node %d" % t
            assert v[half:] == apply_label(x, d, lam, u, m - 1, k, q), "high edge of node %d" % t
            self.hi[t] = (x, d, lam)
        assert first_nonzero(v) >= 0 and v[first_nonzero(v)] == ONE
        self.v[t] = v

    def build(self, r, ell, y, dec, feats=None):
        """BD1, recursively: one MakeEdge per prefix, zero residuals included."""
        if ell == self.n:
            a = r[0]
            return None if ex_is_zero(a) else ((0, [], ex_complex(a)), LEAF)
        h = len(r) // 2
        e0 = self.build(r[:h], ell + 1, y << 1, dec, feats)
        e1 = self.build(r[h:], ell + 1, (y << 1) | 1, dec, feats)
        e, code = self.make_edge(ell, e0, e1)
        if dec is not None:
            dec[(1 << ell) - 1 + y] = code
        if self.exact and e is not None:
            self.absorb(e, r, ell)
        if feats is not None:
            self.features(feats, ell, e0, e1, e, code)
        return e

    def store_at(self, t, level):
        """(family, store) of t read at level, as FRBuilderAlg keeps it (lift_store's output), not re-formed."""
        key = (int(t), level)
        if key not in self._st:
            self._st[key] = self.Ba.lstore(int(t) if t != LEAF else LEAF, level)
        return self._st[key]

    # -- what a state exercises, for the selection
    def features(self, feats, ell, e0, e1, e, code):
        feats.add(("d", ell, code))
        for F, L1hat, lam, res in R4LOG:
            info = res.info
            for key in ("half", "oddcoset", "em_keep", "em_fix", "em_drop", "odd"):
                if info.get(key):
                    feats.add(("r4", key))
            feats.add(("r4z", res.Z == 2 * self.q, info.get("Kdim", 0) > 0))
        if code in (ME_DEAD_LOW, ME_DEAD_HIGH, ME_NODE, ME_SWAP, ME_SAME, ME_TWIST):
            t = int(e[1])
            st = self.Ba.store[t]
            feats.add(("rows", ell, min(len(st.L), 4)))
            feats.add(("fib", ell, min(len(st.R), 3)))
            if any(th[0] % 2 for th in st.th):
                feats.add(("oddfib", ell))
            inf = self.Ba.info.get(t)
            if inf is not None:
                feats.add(("x1", inf["x1"]))
                feats.add(("zc", inf["ZC"] == 2 * self.q))
                feats.add(("kp", min(inf["dimK"], 2), min(inf["dimKp"], 2)))
            fl = self.flags.get(t, 0)
            feats.add(("flags", fl & 1, (fl >> (self.k + 1)) & 1))
        if code != ME_ZERO and self.sn_x:
            feats.add(("snx", ell, code))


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
# records on inputs that are not states
# ---------------------------------------------------------------------------

def store_rec(st):
    """A store as stored: the Howell rows of L, the RREF basis of R (masks, top qubit = most significant bit) and
    one least element per basis vector, (x, p, d) with p in Z_2q (lem:LRtheta)."""
    rows = [[int(a) for a in row] for row in st.L]
    R_ = [int(r) for r in st.R]
    fib = [[int(th[2]), int(th[0]), [int(a) for a in th[1]]] for th in st.th]
    assert all(f[0] == r for f, r in zip(fib, R_))
    return dict(rows=rows, R=R_, fib=fib)


def node_pool(C, level):
    """Targets for edges read at level: nodes at or below it, and the leaf."""
    return [t for t in range(len(C.Ba.nodes)) if C.lvl(t) >= level] + [LEAF]


def rich(C, t, level):
    _, st = C.store_at(t, level)
    return bool(st.L) or bool(st.R)


def pick_target(C, level, rng, want_r=False):
    pool = node_pool(C, level)
    if want_r:
        withr = [t for t in pool if t != LEAF and C.store_at(t, level)[1].R]
        if withr and rng.random() < 0.85:
            return withr[int(rng.integers(len(withr)))]
    rc = [t for t in pool if rich(C, t, level)]
    if rc and rng.random() < 0.8:
        return rc[int(rng.integers(len(rc)))]
    return pool[int(rng.integers(len(pool)))]


def store_elem_combo(C, F, st, rng):
    """A random element of the store's group: a product of fibre elements and L rows (any exponents)."""
    g = F.I
    for th in st.th:
        if rng.random() < 0.5:
            g = F.mul(g, th)
    for row in st.L:
        c = int(rng.integers(C.q))
        if c:
            g = F.mul(g, F.dpow(F.row_elem(row), c))
    return g


def exact_r4_scalar(lam, res, F, q):
    """The exact scalar of an R4X result: lam omega_2q^p, with the sector checked exactly."""
    p = int(res.g[0])
    mu = ex_mul(lam, wq(2 * q, p))
    assert abs(ex_complex(mu) - complex(res.scalar(F))) <= TOL * max(1.0, abs(res.scalar(F))), "r4 scalar"
    STATS["sector_exact"] += 1
    assert in_first_sector(mu, res.Z), "R4X scalar not in the first sector of Z_C (exact)"
    return p, mu


def pick_var(C, rng, top):
    """A node level; in the cells beyond the C oracle, level 0 (children of n - 1 qubits) half of the time."""
    if tier(C.n, C.k, C.q) == 3 and rng.random() < 0.5:
        return 0
    return int(rng.integers(top))


def literal_rows(C, roots):
    """(var, t0, t1, x, d, lam) of each node in roots: its own children and its high label, exact."""
    out = []
    for t in roots:
        ell, e0, e1 = C.Ba.nodes[t]
        hx, hd, hl = C.hi[t]
        out.append((ell, int(e0[1]), int(e1[1]), hx, list(hd), hl))
    return out


def gen_r4x(C, cell, rng, quota, recs, roots=()):
    """min_coset NODE with X (MX0 to MX9) on arbitrary labels, by r4min_class (3930); with one target also the
    twisted run on the inverse (ME6.5).  roots: nodes whose own children and high label give one record each,
    kept whatever the quota (the root nodes of the worked examples, design_m4.md 7.6)."""
    if quota == 0 and not roots:
        return
    R, n, k, q = C.R, C.n, C.k, C.q
    cands = []
    seen = set()
    must = []
    for var, t0, t1, x, d, lam in literal_rows(C, roots):
        key = (var, t0, t1, x, tuple(d), lam)
        if key not in seen:
            seen.add(key)
            cands.append(r4x_cand(C, cell, var, t0, t1, x, d, lam))
            must.append(len(cands) - 1)
    for _ in range(50 * quota):
        var = pick_var(C, rng, n)
        lv = var + 1
        t0 = LEAF if lv == n else pick_target(C, lv, rng, want_r=True)
        t1 = t0 if (lv == n or rng.random() < 0.5) else pick_target(C, lv, rng, want_r=True)
        F, S0 = C.store_at(t0, lv)
        _, S1 = C.store_at(t1, lv)
        M, T = F.M, F.T
        kind = int(rng.integers(7))
        lam = rand_lam(rng, q)
        x = int(rng.integers(1 << F.m)) if F.m else 0
        if kind == 0:
            d = rand_digits(rng, q, M)
        elif kind == 1:                                  # top digits and an X-part only
            d = rand_digits(rng, q, T) + [0] * (M - T)
        elif kind == 2:                                  # an element of S0 times one of S1 (the class of I when t0 = t1)
            g = F.mul(store_elem_combo(C, F, S0, rng), store_elem_combo(C, F, S1, rng))
            d, x = [int(a) for a in g[1]], int(g[2])
            for j in range(T, M):
                d[j] = (d[j] + int(rng.integers(q))) % q
            lam = ex_mul(wq(2 * q, int(g[0])), wq(q, int(rng.integers(q))))
        elif kind == 3:                                  # the same with one top digit more
            g = F.mul(store_elem_combo(C, F, S0, rng), store_elem_combo(C, F, S1, rng))
            d, x = [int(a) for a in g[1]], int(g[2])
            if T:
                j = int(rng.integers(T))
                d[j] = (d[j] + int(rng.integers(1, max(q, 2)))) % q
        elif kind == 4:                                  # an X-part in R(S0) + R(S1)
            g = F.mul(store_elem_combo(C, F, S0, rng), store_elem_combo(C, F, S1, rng))
            x = int(g[2])
            d = rand_digits(rng, q, M)
        else:
            d = rand_digits(rng, q, M)
        key = (var, t0, t1, x, tuple(d), lam)
        if key in seen:
            continue
        seen.add(key)
        cands.append(r4x_cand(C, cell, var, t0, t1, x, d, lam))
    idx, _ = select([(c[0], c[1], c[2]) for c in cands], quota + len(must), must, rng)
    cover("r4x", cands, idx)
    recs["r4x"].extend(cands[i][3] for i in idx)


def r4x_cand(C, cell, var, t0, t1, x, d, lam):
    """One r4x candidate: (kind, features, cost, record)."""
    R, q = C.R, C.q
    lv = var + 1
    F, S0 = C.store_at(t0, lv)
    _, S1 = C.store_at(t1, lv)
    M = F.M
    L1 = (0, tuple(d), x)
    res = R.r4min_class(F, S0, S1, L1, ex_complex(lam))
    p, mu = exact_r4_scalar(lam, res, F, q)
    star_x, star_d = int(res.g[2]), [int(a) for a in res.g[1]]
    skip = t0 == t1 and star_x == 0 and not any(star_d) and is_exactly_one(mu)
    rec = dict(cell=cell, var=var, t0=t0, t1=t1, x=x, d=list(d), w=lam, star_x=star_x, star=star_d, p=p,
               zc=int(res.Z), skip=int(skip), same=int(t0 == t1 and not skip), tw_x=0, tw=[0] * M, tw_p=0, twist=0)
    info = res.info
    feats = {("skip", var, skip), ("same", t0 == t1), ("zc", res.Z == 2 * q), ("K", min(info["Kdim"], 2)),
             ("xs", star_x != 0), ("lifted", C.lvl(t0) > lv, C.lvl(t1) > lv),
             ("stores", bool(S0.R), bool(S1.R))}
    for key2 in ("half", "oddcoset", "em_keep", "em_fix", "em_drop", "odd"):
        if info.get(key2):
            feats.add(("br", key2))
    if t0 == t1 and not skip:
        Li = F.inv(L1)
        linv = ex_inv(lam)
        rw = R.r4min_class(F, S0, S0, Li, ex_complex(linv))
        pw, muw = exact_r4_scalar(linv, rw, F, q)
        tw_x, tw_d = int(rw.g[2]), [int(a) for a in rw.g[1]]
        twist = ex_label_less(tw_x, tw_d, muw, star_x, star_d, mu)
        assert twist == (rw.key(F) < res.key(F)), "the twisted comparison: doubles and exact disagree"
        rec.update(tw_x=tw_x, tw=tw_d, tw_p=pw, twist=int(twist))
        feats.add(("twist", twist))
        for key2 in ("half", "oddcoset", "em_keep", "em_fix", "em_drop", "odd"):
            if rw.info.get(key2):
                feats.add(("brw", key2))
    return ("r4x", feats, len(S0.L) + len(S1.L) + len(S0.R) + len(S1.R), rec)


def gen_kp(C, cell, rng, quota, recs, roots=()):
    """K', the parity, R0 and Z_C (NX3, NX4; thm:kprime, cor:kp-stab), from stab_xzero (3848).  roots as in
    gen_r4x: one record each on the node's own children and high label, kept whatever the quota."""
    if quota == 0 and not roots:
        return
    R, n, k, q = C.R, C.n, C.k, C.q
    cands = []
    seen = set()
    vars_ = [v for v in range(n - 1)]
    if not vars_:
        return
    must = []
    for var, t0, t1, x, d, _ in literal_rows(C, roots):
        key = (var, t0, t1, x, tuple(d))
        if key not in seen:
            seen.add(key)
            cands.append(kp_cand(C, cell, var, t0, t1, x, d))
            must.append(len(cands) - 1)
    nodes_at = {}
    for t, (ell, e0, e1) in enumerate(C.Ba.nodes):
        nodes_at.setdefault(ell, []).append(t)
    for _ in range(40 * quota):
        var = pick_var(C, rng, n - 1)
        lv = var + 1
        kind = int(rng.integers(4))
        mine = [t for t in nodes_at.get(var, []) if C.Ba.nodes[t][2] is not None]
        if kind == 0 and mine:                           # a stored node's own children and high label
            t = mine[int(rng.integers(len(mine)))]
            (_, (_, t0), ((x, d, _), t1)) = C.Ba.nodes[t]
            t0, t1 = int(t0), int(t1)
            x, d = int(x), [int(a) for a in d]
        else:
            t0 = pick_target(C, lv, rng, want_r=True)
            t1 = t0 if rng.random() < 0.4 else pick_target(C, lv, rng, want_r=True)
            F, S0 = C.store_at(t0, lv)
            x = int(rng.integers(1 << F.m)) if F.m else 0
            d = rand_digits(rng, q, F.M)
            if kind == 2:                                 # an X-part in R(S0): w1' keeps part of the symmetry
                x = int(store_elem_combo(C, F, S0, rng)[2])
            elif kind == 3:
                d = rand_digits(rng, q, F.T) + [0] * (F.M - F.T)
        F, S0 = C.store_at(t0, lv)
        _, S1 = C.store_at(t1, lv)
        key = (var, t0, t1, x, tuple(d))
        if key in seen:
            continue
        seen.add(key)
        cands.append(kp_cand(C, cell, var, t0, t1, x, d))
    idx, _ = select([(c[0], c[1], c[2]) for c in cands], quota + len(must), must, rng)
    cover("kp", cands, idx)
    recs["kp"].extend(cands[i][3] for i in idx)


def kp_cand(C, cell, var, t0, t1, x, d):
    """One kp candidate: (kind, features, cost, record)."""
    R, q = C.R, C.q
    lv = var + 1
    F, S0 = C.store_at(t0, lv)
    _, S1 = C.store_at(t1, lv)
    out = R.stab_xzero(F, S0, st1=S1, E=(0, tuple(d), x))
    st = out["stats"]
    rounds = [list(map(int, r)) for r in st["rounds"]]
    rec = dict(cell=cell, var=var, t0=t0, t1=t1, x=x, d=list(d), same=int(t0 == t1),
               K=[int(r) for r in out["K"]], Kp=[int(r) for r in out["Kp"]], parity=[int(b) for b in out["parity"]],
               R0=[int(r) for r in out["R0"]], zc=int(out["ZC"]), rounds=rounds, oddcut=int(st["ncut"]))
    feats = {("K", min(len(rec["K"]), 3)), ("Kp", min(len(rec["Kp"]), 3), len(rec["Kp"]) < len(rec["K"])),
             ("par", any(rec["parity"])), ("zc", rec["zc"] == 2 * q), ("same", t0 == t1),
             ("cut2", any(a != b for a, b in rounds)), ("cuto", rec["oddcut"] > 0),
             ("lifted", C.lvl(t0) > lv or C.lvl(t1) > lv)}
    # the cheaper candidates go first when features run out: those with K != 0 are the ones to keep
    return ("kp", feats, (0 if rec["K"] else 100) + len(S0.L) + len(S1.L), rec)


def gen_edge(C, cell, rng, quota, recs):
    """min_coset EDGE with fibres, SN3 (def:snf, lem:normal (iii), lem:xzero), by coset_min (4239)."""
    if quota == 0:
        return
    R, n, k, q = C.R, C.n, C.k, C.q
    cands = []
    seen = set()
    for _ in range(40 * quota):
        level = int(rng.integers(n))
        t = pick_target(C, level, rng, want_r=True)
        F, st = C.store_at(t, level)
        kind = int(rng.integers(3))
        x = int(rng.integers(1 << F.m)) if F.m else 0
        if kind == 0:
            d = rand_digits(rng, q, F.M)
        elif kind == 1:                                  # in the coset of I
            g = store_elem_combo(C, F, st, rng)
            d, x = [int(a) for a in g[1]], int(g[2])
        else:                                            # one digit and an X-part
            d = [0] * F.M
            if F.M:
                d[int(rng.integers(F.M))] = int(rng.integers(q))
        lam = rand_lam(rng, q)
        key = (level, t, x, tuple(d), lam)
        if key in seen:
            continue
        seen.add(key)
        p, dmin, xmin = R.coset_min(F, st, (0, tuple(d), x))
        p, xmin, dmin = int(p), int(xmin), [int(a) for a in dmin]
        mu = ex_mul(lam, wq(2 * q, p))
        gap = C.lvl(t) - level
        feats = {("gap", min(gap, 3), bool(st.R)), ("chg", dmin != list(d)), ("xchg", xmin != x),
                 ("p", p % 2, p != 0), ("leaf", t == LEAF), ("zero", not any(dmin) and xmin == 0)}
        rec = dict(cell=cell, target=t, level=level, x=x, d=list(d), w=lam, min_x=xmin, min=dmin, p=p)
        cands.append(("edge", feats, len(st.L) + len(st.R), rec))
    idx, _ = select([(c[0], c[1], c[2]) for c in cands], quota, [], rng)
    recs["edge"].extend(cands[i][3] for i in idx)


def gen_lift(C, cell, rng, quota, recs):
    """Stores read above their node, ST2X and ST3X (lem:lift1, thm:lift, lem:tlift), by lstore (4277)."""
    if quota == 0:
        return
    cands = []
    for t in range(len(C.Ba.nodes)):
        lv = C.lvl(t)
        _, own = C.store_at(t, lv)
        for level in range(lv):
            _, st = C.store_at(t, level)
            feats = {("gap", lv - level, lv), ("triv", not own.L and not own.R), ("rows", min(len(st.L), 4)),
                     ("odd", any(th[0] % 2 for th in st.th))}
            cands.append(("lift", feats, len(st.L) * (nsets(C.n - level, C.k) + 1) + len(st.R) * 4,
                          dict(cell=cell, node=t, level=level, **store_rec(st))))
    if not cands:
        return
    idx, _ = select([(c[0], c[1], c[2]) for c in cands], quota, [], rng)
    recs["lift"].extend(cands[i][3] for i in idx)


def outcome(C, var, e, code, r, nlist):
    """One outcome of a MakeEdge call on the scratch table C: the step, the root edge, and the node made."""
    n, k, q = C.n, C.k, C.q
    m = n - var
    o = dict(dec=code, root=ZERO_EDGE, root_x=0, root_d=[0] * nsets(m, k), root_w=ZERO,
             lo=ZERO_EDGE, hi=ZERO_EDGE, hi_x=0, hi_d=[0] * nsets(m - 1, k), hi_w=ZERO)
    if e is None:
        return o
    x, d, lam = C.absorb(e, r, var)
    t = int(e[1])
    o.update(root=t if (t == LEAF or t < nlist) else NEW_NODE, root_x=x, root_d=d, root_w=lam)
    if code in (ME_DEAD_LOW, ME_DEAD_HIGH, ME_NODE, ME_SWAP, ME_SAME, ME_TWIST):
        ell, e0, e1 = C.Ba.nodes[t]
        assert ell == var
        o["lo"] = int(e0[1])
        if e1 is not None:
            hx, hd, hl = C.hi[t]
            o.update(hi=int(e1[1]), hi_x=hx, hi_d=hd, hi_w=hl)
    return o


def gen_mk(C, cell, rng, quota, recs, replay):
    """MakeEdge on unreduced labels with X-parts (design_m4.md 1.1), under both R2 orders: on scratch replays of the
    cell's states (the same node numbers), once as the reference orders nodes and once with the order of the two
    input targets reversed (Flip), so that neither adds a node to the cell's list."""
    if quota == 0 or not C.Ba.nodes:
        return
    R, n, k, q = C.R, C.n, C.k, C.q
    scratch = []
    for _ in range(2):
        S = Cell(R, n, k, q, exact=True)
        for amps in replay:
            S.build(amps, 0, 0, None)
        assert len(S.Ba.nodes) == len(C.Ba.nodes)
        scratch.append(S)
    nlist = len(C.Ba.nodes)
    cands = []
    seen = set()
    for _ in range(30 * quota):
        var = pick_var(C, rng, n)
        lv = var + 1
        F = C.Ba.fam(n - lv)
        kind = int(rng.choice(5, p=[0.12, 0.06, 0.17, 0.3, 0.35]))
        t0 = pick_target(C, lv, rng, want_r=True)
        x0, d0, lam0 = rand_xlabel(rng, F.m, k, q)
        if kind == 0:                                    # a zero edge, one side
            desc = (None, (x0, d0, lam0, t0)) if rng.random() < 0.6 else ((x0, d0, lam0, t0), None)
        elif kind == 1:                                  # equal edges
            desc = ((x0, d0, lam0, t0), (x0, d0, lam0, t0))
        elif kind == 2:                                  # skippable: the low label times a stabiliser element and D_{k-1}
            _, st = C.store_at(t0, lv)
            g = store_elem_combo(C, F, st, rng)
            A = (0, tuple(d0), x0)
            B = F.mul(A, g)
            d1 = [int(a) for a in B[1]]
            for j in range(F.T, F.M):
                d1[j] = (d1[j] + int(rng.integers(q))) % q
            lam1 = ex_mul(lam0, wq(2 * q, int(B[0])))
            if rng.random() < 0.5 and q > 1:
                lam1 = ex_mul(lam1, wq(q, int(rng.integers(q))))
            desc = ((x0, d0, lam0, t0), (int(B[2]), d1, lam1, t0))
        elif kind == 3:                                  # one target, any labels: the twisted run
            x1, d1, lam1 = rand_xlabel(rng, F.m, k, q)
            desc = ((x0, d0, lam0, t0), (x1, d1, lam1, t0))
        else:                                            # two targets, any labels: R2 decides
            t1 = pick_target(C, lv, rng, want_r=True)
            x1, d1, lam1 = rand_xlabel(rng, F.m, k, q)
            desc = ((x0, d0, lam0, t0), (x1, d1, lam1, t1))
        low, high = desc
        key = (var, None if low is None else (low[0], tuple(low[1]), low[2], low[3]),
               None if high is None else (high[0], tuple(high[1]), high[2], high[3]))
        if key in seen:
            continue
        seen.add(key)
        half = 1 << (n - lv)

        def edge_and_vec(S, ed, wrap):
            if ed is None:
                return None, [ZERO] * half
            xx, dd, ll, tt = ed
            u = lifted_vec(S.v[tt], S.lvl(tt) - lv)
            tgt = Flip(tt) if (wrap and tt != LEAF) else tt
            return ((xx, list(dd), ex_complex(ll)), tgt), apply_label(xx, dd, ll, u, F.m, k, q)

        two = (low is not None and high is not None and low[3] != high[3] and low[3] != LEAF and high[3] != LEAF)
        outs = []
        for si, S in enumerate(scratch):
            wrap = si == 1 and two
            if si == 1 and not two:
                outs.append(outs[0])
                continue
            e0, r0 = edge_and_vec(S, low, wrap)
            e1, r1 = edge_and_vec(S, high, wrap)
            e, code = S.make_edge(var, e0, e1)
            if code in (ME_SAME, ME_TWIST):
                (Fu, _, _, ru), (Fw, _, _, rw) = R4LOG[0], R4LOG[1]
                lamL = ex_div(high[2], low[2])
                pu, muu = exact_r4_scalar(lamL, ru, Fu, q)
                pw, muw = exact_r4_scalar(ex_inv(lamL), rw, Fw, q)
                tw = ex_label_less(int(rw.g[2]), [int(a) for a in rw.g[1]], muw, int(ru.g[2]), [int(a) for a in ru.g[1]], muu)
                assert tw == (code == ME_TWIST), "the twisted decision: doubles and exact disagree"
            outs.append(outcome(S, var, e, code, r0 + r1, nlist))
        # outs[0] is the reference's order (creation), outs[1] the other; lt: low target first, gt: high target first
        if two and low[3] > high[3]:
            lt, gt = outs[1], outs[0]
        else:
            lt, gt = outs[0], outs[1]
        if two:
            assert lt["dec"] == ME_NODE and gt["dec"] == ME_SWAP, "R2 under the two orders"
        elif low is not None and high is not None and high[3] == LEAF and low[3] != LEAF:
            lt = gt
        feats = {("mk", var, lt["dec"]), ("mk", var, gt["dec"]), ("new", lt["root"] == NEW_NODE),
                 ("rx", lt["root_x"] != 0, gt["root_x"] != 0)}
        rec = dict(cell=cell, var=var,
                   low=ZERO_EDGE if low is None else low[3], low_x=0 if low is None else low[0],
                   low_d=[0] * F.M if low is None else list(low[1]), low_w=ZERO if low is None else low[2],
                   high=ZERO_EDGE if high is None else high[3], high_x=0 if high is None else high[0],
                   high_d=[0] * F.M if high is None else list(high[1]), high_w=ZERO if high is None else high[2],
                   lt=lt, gt=gt)
        cands.append(("mk", feats, 10 if lt["root"] == NEW_NODE else 0, rec))
    idx, _ = select([(c[0], c[1], c[2]) for c in cands], quota, [], rng)
    cover("mk", cands, idx)
    recs["mk"].extend(cands[i][3] for i in idx)


def run_cell(R, cell, n, k, q, seed, log):
    rng = np.random.default_rng([seed, n, k, q])
    t_ = tier(n, k, q)
    Q = QUOTA[t_]
    mult = {1: 1, 2: 2, 3: 2, 4: 2, 6: 1}[n] * (2 if t_ == 3 and n < 6 else 1)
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
            feats.add(("root_x", int(x) != 0))
            feats.add(("root_lvl", S.lvl(t)))
        cost = 0
        reached = set()

        def walk(u):
            u = int(u)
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
            st = S.Ba.store[u]
            cost += len(st.L) * (nsets(n - S.lvl(u), k) + 1) + len(st.R) * (nsets(n - S.lvl(u), k) + 2) + 8
        cost += 2 << n
        cands.append((fam, feats, cost))
    must = list(range(len(lits)))
    idx, covered = select(cands, max(Q["state"][n], len(must)), must, rng)
    all_feats = set()
    for c in cands:
        all_feats |= c[1]
    R.Grp._cache.clear()
    R.XFam._cache.clear()
    del S
    C = Cell(R, n, k, q, exact=True)
    size = group_size(n, k, q)
    Bb = R.FRBuilder(n, k, q, True) if size <= BRUTE_MAX else None
    recs = {"state": [], "mk": [], "r4x": [], "edge": [], "lift": [], "kp": []}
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
            x, d, lam, root, quasi, stored = 0, [0] * nsets(n, k), ZERO, ZERO_EDGE, [0] * n, [0] * n
        else:
            x, d, lam = C.absorb(e, amps, 0)
            root = int(e[1])
            quasi, stored = C.Ba.counts(e)
        recs["state"].append(dict(cell=cell, family=fam, amps=amps, root=root, root_x=x, root_d=d, root_w=lam,
                                  stored=[int(v) for v in stored], quasi=[int(v) for v in quasi],
                                  dec=[STATE_CLASS[c] for c in dec]))
    had_brute = Bb is not None
    if Bb is not None:
        assert len(Bb.nodes) == len(C.Ba.nodes), "tables differ in size"
        for a, b in zip(Bb.nodes, C.Ba.nodes):
            assert a[0] == b[0] and R.ekey(a[1]) == R.ekey(b[1]) and R.ekey(a[2]) == R.ekey(b[2]), "tables differ"
        Bb = None
    # the worked examples (the first records, as idx is sorted and holds them all): each root that is a node with two
    # live edges over children below the leaf gets one r4x and one kp record on its own children and high label, so
    # that the paper issues' instances (design_m4.md 7.6, XS4) are records of those kinds in every cell, tier 0 too
    roots = []
    for r in recs["state"][:len(lits)]:
        t = r["root"]
        if t >= 0 and t not in roots:
            ell, e0, e1 = C.Ba.nodes[t]
            if ell < n - 1 and None not in (e0, e1):
                roots.append(t)
    gen_mk(C, cell, rng, Q["mk"], recs, [pool[i][1] for i in idx])
    gen_r4x(C, cell, rng, Q["r4x"], recs, roots)
    gen_kp(C, cell, rng, Q["kp"], recs, roots)
    gen_edge(C, cell, rng, Q["edge"], recs)
    gen_lift(C, cell, rng, Q["lift"], recs)
    nodes = []
    for t in range(len(C.Ba.nodes)):
        ell, e0, e1 = C.Ba.nodes[t]
        hi = C.hi[t]
        rec = dict(cell=cell, var=ell, flags=C.flags[t], low=int(e0[1]),
                   high=ZERO_EDGE if e1 is None else int(e1[1]),
                   high_x=0 if hi is None else hi[0],
                   high_d=[0] * nsets(n - ell - 1, k) if hi is None else hi[1],
                   high_w=ZERO if hi is None else hi[2])
        rec.update(store_rec(C.Ba.store[t]))
        nodes.append(rec)
    recs["node"] = nodes
    miss = sorted(all_feats - covered, key=repr)
    STATS["brute_states"] += nbrute
    if not had_brute:
        STATS["no_brute"].append((n, k, q))
    STATS["missed"] += len(miss)
    STATS["candidates"] += len(pool)
    log("  cell %2d: %d qubits, k %d, q %d, with X; tier %d, |G| %d: %d candidates, %d states; features %d of %d%s; %d nodes, "
        "mk %d r4x %d kp %d edge %d lift %d; brute FRBuilder on %d states" % (
            cell, n, k, q, t_, size, len(pool), len(recs["state"]), len(all_feats & covered), len(all_feats),
            (" (quota reached, missed %d)" % len(miss)) if miss else "", len(nodes), len(recs["mk"]),
            len(recs["r4x"]), len(recs["kp"]), len(recs["edge"]), len(recs["lift"]), nbrute))
    for t, (var, t0, t1, x, d, lam) in zip(roots, literal_rows(C, roots)):
        fams = "/".join(r["family"] for r in recs["state"][:len(lits)] if r["root"] == t)
        kp = [r for r in recs["kp"] if (r["var"], r["t0"], r["t1"], r["x"], r["d"]) == (var, t0, t1, x, d)]
        r4 = [r for r in recs["r4x"] if (r["var"], r["t0"], r["t1"], r["x"], r["d"], r["w"]) == (var, t0, t1, x, d, lam)]
        assert len(kp) == 1 and len(r4) == 1, "a worked example's records are missing"
        kp, r4 = kp[0], r4[0]
        log("    worked example %s: root node %d (var %d, low %d, high %d, high_x %d, high_d %s); kp: K %s K' %s parity %s "
            "R0 %s zc %d rounds %s oddcut %d; r4x: star_x %d star %s p %d zc %d skip %d same %d twist %d"
            % (fams, t, var, t0, t1, x, d, kp["K"], kp["Kp"], kp["parity"], kp["R0"], kp["zc"], kp["rounds"], kp["oddcut"],
               r4["star_x"], r4["star"], r4["p"], r4["zc"], r4["skip"], r4["same"], r4["twist"]))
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
 * Fixtures for the M4 tests of the generalised LIMDD on the groups G(k,q,X),
 * generated by X and the gates C^{<=k}R_q, with skipping (arXiv 2609.35271): the
 * stores that NodeStab, the zero-edge rule and the lift rule give, K' with its parity, R4X
 * minima with their scalars and the twisted run, skip normal forms with fibres,
 * MakeEdge outcomes under both R2 orders, and per-level node counts, as
 * glimdd_ref.py computes them (its final copy, which goes with our note
 * glimdd-fully-reduced.tex). DO NOT EDIT BY HAND.
 *
@@PROVENANCE@@
 *
 * Once the node order of R2 is fixed, the fully reduced form is unique (thm:canon,
 * rem:order), so on exact weights every record is THE answer for its inputs. Data
 * only; a test includes this header and walks the arrays. Most records sit where the
 * C oracle of limdd_gen_oracle.h affords single states or nothing: the cells beyond
 * LGO_MAX_QUBITS or LGO_ENUM_MAX (design_m4.md 7.9). Small cells have a few records.
 *
 * CONVENTIONS, as in limdd_gen_m3_fixtures.h, with X.
 *
 * - THE TOP QUBIT HAS INDEX 0 AND IS THE MOST SIGNIFICANT BIT, of a basis index and
 *   of an X-part alike: on m qubits qubit i is bit (m-1-i). So the integer order of
 *   X-parts is the order of def:order (top-most qubit first), and the pivot of a
 *   mask in an RREF basis is its highest set bit. The library keeps qubit j at bit j
 *   (glimdd_xmask_t): convert. Level l of a cell's diagram is qubit l; level n is
 *   the leaf.
 * - DIGITS as in limdd_gen_m3_fixtures.h: one per set a of the m = n - l qubits a
 *   label read at level l acts on, with 1 <= |a| <= min(k+1, m), in order (15)
 *   (larger sets first, sets of one size as sorted tuples in increasing
 *   lexicographic order); lgm4_nsets gives their number M(m). The first T(m) of
 *   them, lgm4_ntop, are the top sets, of arity k+1. Digits are in [0, q).
 * - A LABEL lambda D(d) X^x maps v to the state whose entry at y is
 *   lambda w_q^{f_d(y)} times v at y ^ x, with f_d(y) the sum of the d_j whose set
 *   lies in y and w_q = exp(2 pi i / q).
 * - AN ELEMENT (x, p, d) is the product of w_2q^p, D(d) and X^x, in this order, with
 *   p in [0, 2q). A stabiliser element with an X-part may need an odd power of w_2q
 *   (lem:phases; issue 1), so p is the power of w_2q itself, never halved.
 * - AN EDGE (A, t) read at l denotes A (|+>^(lvl t - l) (x) |t>), |+> = |0> + |1>
 *   unnormalised (def:skip-semantics). A node at var denotes |0>|low> + |1>|high>,
 *   its edges read at var + 1; the leaf denotes 1.
 * - TARGETS are indices into the cell's node list, children before parents, or
 *   LGM4_LEAF, or LGM4_ZERO for a zero edge. With X every node has a live low edge
 *   with label I (R3; a dead low branch moves high, ME2), and a node with a dead
 *   branch is (I -> t, zero). The list is the reference's unique table, where R2
 *   orders nodes by creation: the low target never follows the high one in the list
 *   (the leaf first). The library orders by node index (rem:order). So build the
 *   list by hand, in order, with limdd_makenode_flags, to have exactly these nodes;
 *   a table that MakeEdge builds reaches the same orbits (thm:canon (c)), but may
 *   orient a node the other way, with another high label and store.
 * - STORES (lem:LRtheta): nrows Howell rows [d_0 .. d_{M-1}, c] over Z_q of L(S), the
 *   phase last (the row is w_q^c D(d)), unique for the module; then t fibres, each
 *   (x, p, d[M]): x runs over the basis of R(S) in RREF, pivots from the top-most
 *   qubit down, and (x, p, d) is the least element (def:order) of the fibre of S over x,
 *   reduced modulo L(S) (issue 3). Compare as stored, never formed again
 *   (design_verification.md 2.8). The trivial store has no rows and no fibres.
 *
 * WEIGHTS. lgm4_w holds exact values, each
 *     (a + b sqrt2 + i (c + d sqrt2)) / den * w_3^t;
 * index 0 is the value 0, index 1 the value 1. t = 0 on every cell with q | 8, so
 * qisq2_lookup(a, den, b, den, c, den, d, den) gives the weight there, its denominators
 * cast to unsigned long. q in {3, 6} needs w_3 and runs on floats: a test then
 * compares scalars within a tolerance. No value needs an odd power of w_16
 * (design_m4.md 3.3: the generator asserts it).
 *
 * CELLS. lgm4_cell has one record per (n, k, q), all with X: the grid of
 * design_m4.md 7.3 as (n, k, q) with k <= n (n <= 4 at q in {1, 2} with k <= 3, n <= 4
 * at q = 4 with k <= 1, n <= 3 at q in {3, 8} with k <= 2, n <= 3 at q = 6 with k <= 1),
 * and four cells beyond the C oracle (design_m4.md 7.9): (6, 0, 2), (6, 0, 3), (6, 0, 4),
 * nodes over children of 5 qubits, and (4, 2, 8), nodes over children of 3 qubits.
 * Each cell is ONE unique table: its records of every kind are consecutive (first index
 * and count in the cell) and share its node list; the states reach every node of the
 * list and no other.
 *
 * RECORDS. Digit, row, mask and decision arrays live in the pool lgm4_u8 and a record
 * holds their offsets (equal arrays share one; an empty array has offset 0).
 * Amplitude lists are in lgm4_a, as indices into lgm4_w.
 *
 *   lgm4_state  family (index into lgm4_family); amps[2^n] -> root, root_x,
 *               root_d[M(n)], root_w; stored[n], quasi[n], dec[2^n - 1].
 *               (root_w D(root_d) X^root_x, root) is the skip normal form (def:snf) of
 *               the edge to the list's node root that denotes the amplitudes.
 *               stored, quasi: prop:counts, level by level, as limdd_quasi_counts counts
 *               (stored without the terminal, quasi with it where it is skipped over),
 *               unused entries 0. dec: the class of the step each MakeEdge call of the
 *               direct build ends in, one call per prefix, zero residuals included:
 *               dec[(1 << i) - 1 + y] for the prefix y of i bits, most significant bit
 *               first. LGM4_ME_ZERO (ME1), _DEAD_LOW and _DEAD_HIGH (ME2), _EQUAL (ME3),
 *               _SKIP (ME6), _NODE (two targets, whether R2 swaps them or not) and _SAME
 *               (one target: the twisted run of ME6.5, whichever candidate wins). The
 *               counts and dec depend on the residuals alone, not on the node order.
 *               Families "ex:..." are the worked examples of design_m4.md 1.9 and the
 *               note's: lem:phases, exa:prop14-fails, exa:omega2q, issues 4 and 9,
 *               cor:trivX.
 *   lgm4_node   var, flags, low, high (targets), high_x, high_d[M(n-var-1)], high_w, st:
 *               the node and its store (NodeStab, NX1 to NX7; ST4X for a dead node).
 *               high_* is the R4 minimum, over the class with its twisted coset when
 *               low == high; zero with a zero high edge. flags is the word of
 *               design_m4.md 2.7, by its rule TBX (the reference keeps no flags): bit i
 *               is KT_i for i <= k, bit k+1 is rho known (def:tbits, lem:trule,
 *               lem:tlift, cor:trivX). A child edge gives rho only if it skips no
 *               level (lem:tlift). It is a sound rule, not the exact bits.
 *   lgm4_lift   node, level < var, st: the node's store read at level (ST2X, ST3X;
 *               lem:lift1, thm:lift): each lifted level adds X_level to R.
 *   lgm4_edge   target, level, x, d[M(n-level)], w -> min_x, min[M(n-level)], p: the
 *               skip normal form of (w D(d) X^x, target) read at level is
 *               (w w_2q^p D(min) X^min_x, target) (SN3; def:snf, lem:normal (iii),
 *               lem:xzero).
 *   lgm4_r4x    var, t0, t1 (targets read at var + 1), x, d[M], w -> star_x, star[M],
 *               p, zc, skip; same, tw_x, tw[M], tw_p, twist. L* = w w_2q^p D(star)
 *               X^star_x is the least element of the untwisted class of b = w D(d) X^x,
 *               the product of D_{k-1}, S0, b and S1 with S0 and S1 the stabilisers of
 *               t0 and t1 read at var + 1 (prop:class, thm:r4x; MX0 to MX9 of
 *               min_coset NODE), and zc = |Z_C|, q or 2q (lem:scalars): the scalar is
 *               the one of least argument (lem:normal
 *               (i); issue 2). skip: t0 == t1 and L* = I (ME6). same: t0 == t1, not a
 *               skip; then w^-1 w_2q^tw_p D(tw) X^tw_x is the least element of the
 *               untwisted class of b^-1 against (S0, S0), the twisted candidate of
 *               ME6.5, and twist says it is strictly smaller than L* (lem:normal (ii)).
 *               Otherwise tw_x, tw, tw_p and twist are 0.
 *   lgm4_kp     var, t0, t1, x, d[M]: S0 and S1 the stores of t0 and t1 read at
 *               var + 1, L1 = D(d) X^x (a scalar of L1 cancels, lem:l27) -> K[nk],
 *               Kp[nkp], parity[nkp], R0[nr0], zc, rounds[nrounds][2], oddcut
 *               (prop:xzero, thm:kprime, cor:kp-stab; NX3, NX4). K = R(S0) cap R(S1'),
 *               S1' = Stab(L1 w1); Kp = K'. All three bases are masks in RREF. parity[i]
 *               is the parity of the phase digit of Delta(Kp[i]); R0 = R(v) cap {x_l = 0}
 *               = the kernel of the parity; zc = 2q iff the parity is not zero, else q.
 *               rounds[j] = (dim K_j, dim K_{j+1}) of lem:kp-two, j = 0 .. alpha-1 for
 *               q = 2^alpha o (o odd), listed only when alpha >= 1, T(m) > 0 and K != 0.
 *               oddcut: how many nonzero characters chi_a restricted to K (a a top set)
 *               are cut, that is, lie outside the kernel of f_o (lem:kp-odd (iii)),
 *               counted only when o > 1, T(m) > 0 and K != 0, else 0.
 *   lgm4_mk     var, low, low_x, low_d[M], low_w, high, high_x, high_d[M], high_w, labels
 *               not reduced -> lt, gt: what MakeEdge returns (design_m4.md 1.1) when the
 *               low input's target precedes the high input's in R2's order (lt) and when
 *               it follows (gt). Each outcome holds dec, root, root_x, root_d[M(n-var)],
 *               root_w and, when the call ends in a node, that node: (I -> lo,
 *               (hi_w D(hi_d) X^hi_x) -> hi). Here dec tells _NODE from _SWAP and _SAME from
 *               _TWIST (the twisted candidate won). root is a list index, LGM4_LEAF,
 *               LGM4_ZERO, or LGM4_NEW for the node this call makes when the list lacks
 *               it. With one target, a zero edge, or the leaf as a target, the two outcomes
 *               are the same (the leaf is least in either order). A zero input edge has
 *               target LGM4_ZERO, weight index 0 and zero digits.
 *
 * WORKED EXAMPLES. Take an "ex:..." state whose root is a node with two live edges
 * and children below the leaf. That node's own children and high label (var, low,
 * high, high_x, high_d, high_w) are the inputs of one lgm4_r4x record and (without
 * high_w) of one lgm4_kp record of its cell, whatever the cell's size. A test finds
 * them from lgm4_state.root and lgm4_node. So the paper issues' instances are
 * records of these kinds too (design_m4.md 7.6, XS4): the root of ex:omega2q_a
 * (issue 4 (a)) has K' = {0, X_a}, parity 1, R0 = {0} and zc = 4; the root of
 * ex:issue4b (issue 4 (b)) has K = {0, X_aX_b}, K' = {0}, rounds (1, 1), (1, 0).
 *
 * USE, by the parts of design_m4.md 7.1: lgm4_node and lgm4_lift feed XS3, XS5 and
 * (flags) XS7 on nodes built by hand from the list; lgm4_kp XS4 through
 * glimdd_kprime_test; lgm4_r4x XS6 through glimdd_min_coset_x; lgm4_edge XC3 through
 * glimdd_edge_canonical; lgm4_mk XC4 through glimdd_makeedge on a table built by hand,
 * taking lt or gt by the library's order of the two mapped targets; lgm4_state XC6,
 * XC7 and XD1 (counts and step classes, from glimdd_from_amps), its root edge on a
 * table built by hand.
 *
 * The counts are LGM4_N_<KIND>; every array is checked against them with
 * _Static_assert. Note labels name what each kind pins; step ids (ME, MX, NX, ST, SN,
 * TBX) are those of design_m4.md.
 */
"""

C_TYPES = """typedef struct { int64_t a, b, c, d, den; uint8_t t; } lgm4_w_t;
typedef struct { uint8_t n, k, q; uint16_t state, nstate, node, nnode, lift, nlift, edge, nedge, r4x, nr4x, kp, nkp, mk, nmk; } lgm4_cell_t;
typedef struct { uint8_t nrows, t; uint32_t rows, fib; } lgm4_store_t;
typedef struct { uint8_t family, root_x; int16_t root; uint16_t root_w; uint8_t stored[LGM4_NMAX], quasi[LGM4_NMAX]; uint32_t amps, root_d, dec; } lgm4_state_t;
typedef struct { uint8_t var, flags, high_x; int16_t low, high; uint16_t high_w; uint32_t high_d; lgm4_store_t st; } lgm4_node_t;
typedef struct { int16_t node; uint8_t level; lgm4_store_t st; } lgm4_lift_t;
typedef struct { int16_t target; uint8_t level, x, min_x, p; uint16_t w; uint32_t d, min; } lgm4_edge_t;
typedef struct { uint8_t var, x, star_x, p, zc, skip, same, tw_x, tw_p, twist; int16_t t0, t1; uint16_t w; uint32_t d, star, tw; } lgm4_r4x_t;
typedef struct { uint8_t var, x, same, nk, nkp, nr0, zc, nrounds, oddcut; int16_t t0, t1; uint32_t d, k, kp, parity, r0, rounds; } lgm4_kp_t;
typedef struct { uint8_t dec, root_x, hi_x; int16_t root, lo, hi; uint16_t root_w, hi_w; uint32_t root_d, hi_d; } lgm4_mko_t;
typedef struct { uint8_t var, low_x, high_x; int16_t low, high; uint16_t low_w, high_w; uint32_t low_d, high_d; lgm4_mko_t lt, gt; } lgm4_mk_t;
"""

KINDS = ("state", "node", "lift", "edge", "r4x", "kp", "mk")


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


def c_store(P, r):
    fib = []
    for x, p, d in r["fib"]:
        fib += [x, p] + list(d)
    return "{%d,%d,%d,%d}" % (len(r["rows"]), len(r["fib"]), P(flat(r["rows"])), P(fib))


def c_outcome(P, o):
    return "{%d,%d,%d,%d,%d,%d,%d,%d,%d,%d}" % (o["dec"], o["root_x"], o["hi_x"], o["root"], o["lo"], o["hi"],
                                                o["root_w"], o["hi_w"], P(o["root_d"]), P(o["hi_d"]))


def c_records(O, pool, apool):
    """The C initialisers, kind by kind (field order as in C_TYPES)."""
    P = pool.put
    fam_ix = {f: i for i, f in enumerate(O["family"])}
    out = {}
    out["state"] = []
    for r in O["state"]:
        st = r["stored"] + [0] * (NMAX - len(r["stored"]))
        qu = r["quasi"] + [0] * (NMAX - len(r["quasi"]))
        out["state"].append("{%d,%d,%d,%d,{%s},{%s},%d,%d,%d}" % (
            fam_ix[r["family"]], r["root_x"], r["root"], r["root_w"], ",".join(map(str, st)), ",".join(map(str, qu)),
            apool.put(r["amps"]), P(r["root_d"]), P(r["dec"])))
    out["node"] = ["{%d,%d,%d,%d,%d,%d,%d,%s}" % (
        r["var"], r["flags"], r["high_x"], r["low"], r["high"], r["high_w"], P(r["high_d"]), c_store(P, r))
        for r in O["node"]]
    out["lift"] = ["{%d,%d,%s}" % (r["node"], r["level"], c_store(P, r)) for r in O["lift"]]
    out["edge"] = ["{%d,%d,%d,%d,%d,%d,%d,%d}" % (r["target"], r["level"], r["x"], r["min_x"], r["p"], r["w"],
                                                  P(r["d"]), P(r["min"])) for r in O["edge"]]
    out["r4x"] = ["{%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d}" % (
        r["var"], r["x"], r["star_x"], r["p"], r["zc"], r["skip"], r["same"], r["tw_x"], r["tw_p"], r["twist"],
        r["t0"], r["t1"], r["w"], P(r["d"]), P(r["star"]), P(r["tw"])) for r in O["r4x"]]
    out["kp"] = ["{%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d}" % (
        r["var"], r["x"], r["same"], len(r["K"]), len(r["Kp"]), len(r["R0"]), r["zc"], len(r["rounds"]), r["oddcut"],
        r["t0"], r["t1"], P(r["d"]), P(r["K"]), P(r["Kp"]), P(r["parity"]), P(r["R0"]), P(flat(r["rounds"])))
        for r in O["kp"]]
    out["mk"] = ["{%d,%d,%d,%d,%d,%d,%d,%d,%d,%s,%s}" % (
        r["var"], r["low_x"], r["high_x"], r["low"], r["high"], r["low_w"], r["high_w"], P(r["low_d"]), P(r["high_d"]),
        c_outcome(P, r["lt"]), c_outcome(P, r["gt"])) for r in O["mk"]]
    return out


def write_header(path, O, prov, W):
    pool = Pool()
    apool = U16Pool()
    pool.put([0])                        # offset 0 is a zero, and the empty array
    recs = c_records(O, pool, apool)
    L = [LICENSE, "\n", HEADER_DOC.replace("@@PROVENANCE@@", "\n".join(" * " + s for s in prov)), "\n"]
    L.append("#ifndef LIMDD_GEN_M4_FIXTURES_H\n#define LIMDD_GEN_M4_FIXTURES_H\n\n#include <stdint.h>\n\n")
    L.append("#if defined(__GNUC__) || defined(__clang__)\n#define LGM4_UNUSED __attribute__((unused))\n"
             "#else\n#define LGM4_UNUSED\n#endif\n\n")
    L.append('#define LGM4_REF_SHA256 "%s"\n' % REF_SHA256)
    L.append("#define LGM4_SEED %d\n" % O["seed"])
    L.append("#define LGM4_NMAX %d\n" % NMAX)
    L.append("#define LGM4_LEAF (%d)\n#define LGM4_ZERO (%d)\n#define LGM4_NEW (%d)\n" % (LEAF, ZERO_EDGE, NEW_NODE))
    for i, nm in enumerate(ME_NAMES):
        L.append("#define LGM4_ME_%s %d\n" % (nm, i))
    L.append("#define LGM4_N_U8 %d\n#define LGM4_N_A %d\n#define LGM4_N_W %d\n#define LGM4_N_FAMILY %d\n#define LGM4_N_CELL %d\n"
             % (len(pool.data), len(apool.data), len(W.rows), len(O["family"]), len(O["cell"])))
    for kind in KINDS:
        L.append("#define LGM4_N_%s %d\n" % (kind.upper(), len(recs[kind])))
    L.append("\n" + C_TYPES + "\n")
    L.append("static const char *const lgm4_family[] LGM4_UNUSED = {\n")
    for i in range(0, len(O["family"]), 8):
        L.append("    " + ",".join('"%s"' % f for f in O["family"][i:i + 8]) + ",\n")
    L.append('};\n_Static_assert(sizeof lgm4_family / sizeof lgm4_family[0] == LGM4_N_FAMILY, "lgm4_family");\n\n')
    L.append("static const lgm4_w_t lgm4_w[] LGM4_UNUSED = {\n")
    L.append("".join("    {%d,%d,%d,%d,%d,%d},\n" % r for r in W.rows))
    L.append('};\n_Static_assert(sizeof lgm4_w / sizeof lgm4_w[0] == LGM4_N_W, "lgm4_w");\n\n')
    L.append("static const uint16_t lgm4_a[] LGM4_UNUSED = {\n")
    L.append(fmt_lines(apool.data))
    L.append('};\n_Static_assert(sizeof lgm4_a / sizeof lgm4_a[0] == LGM4_N_A, "lgm4_a");\n\n')
    L.append("static const uint8_t lgm4_u8[] LGM4_UNUSED = {\n")
    L.append(fmt_lines(list(pool.data), 50))
    L.append('};\n_Static_assert(sizeof lgm4_u8 == LGM4_N_U8, "lgm4_u8");\n\n')
    L.append("static const lgm4_cell_t lgm4_cell[] LGM4_UNUSED = {\n")
    for c in O["cell"]:
        fields = ("n", "k", "q") + tuple(f for kind in KINDS for f in (kind, "n" + kind))
        L.append("    {" + ",".join("%d" % c[f] for f in fields) + "},\n")
    L.append('};\n_Static_assert(sizeof lgm4_cell / sizeof lgm4_cell[0] == LGM4_N_CELL, "lgm4_cell");\n\n')
    for kind in KINDS:
        L.append("static const lgm4_%s_t lgm4_%s[] LGM4_UNUSED = {\n" % (kind, kind))
        L.append("".join("    %s,\n" % s for s in recs[kind]))
        L.append('};\n_Static_assert(sizeof lgm4_%s / sizeof lgm4_%s[0] == LGM4_N_%s, "lgm4_%s");\n\n'
                 % (kind, kind, kind.upper(), kind))
    L.append("""/** The number of digit sets on m qubits: 1 <= |a| <= min(k+1, m). */
static inline int
lgm4_nsets(int m, int k)
{
    int total = 0, c = 1;
    for (int a = 1; a <= m && a <= k + 1; a++) {
        c = c * (m - a + 1) / a;
        total += c;
    }
    return total;
}

/** The number of top sets on m qubits, those of arity k+1 (0 when m <= k). */
static inline int
lgm4_ntop(int m, int k)
{
    if (m < k + 1) return 0;
    int c = 1;
    for (int a = 1; a <= k + 1; a++) c = c * (m - a + 1) / a;
    return c;
}

/** The record of (n, k, q), or NULL. */
static inline const lgm4_cell_t *
lgm4_cell_of(int n, int k, int q)
{
    for (int i = 0; i < LGM4_N_CELL; i++)
        if (lgm4_cell[i].n == n && lgm4_cell[i].k == k && lgm4_cell[i].q == q) return &lgm4_cell[i];
    return (const lgm4_cell_t *)0;
}

#endif
""")
    text = "".join(L)
    assert all(ord(ch) < 128 for ch in text), "non-ASCII in the header"
    with open(path, "w") as f:
        f.write(text)
    data_part = text[text.index("#ifndef LIMDD_GEN_M4_FIXTURES_H"):]
    return len(text), len(pool.data), len(apool.data), hashlib.sha256(data_part.encode()).hexdigest(), len(data_part)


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
    ap.add_argument("--ref", default=DEFAULT_REF, help="path to the copy of glimdd_ref.py; its sha256 must be the final copy's")
    ap.add_argument("--seed", type=int, default=DEFAULT_SEED)
    ap.add_argument("--out-dir", default=DEFAULT_OUT_DIR, help="directory of the C header")
    ap.add_argument("--json", metavar="DIR", default=None, help="also write the JSON twin, to this directory")
    ap.add_argument("--cells", default="", help="n:k:q,... a subset, for a pilot only: no limit checks")
    args = ap.parse_args()
    R = load_ref(os.path.abspath(args.ref))
    install_r4_log(R)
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
    log("gen_m4_fixtures.py, export_m4_fixtures.py in the archive, on python %s with numpy %s: the reference file's"
        " sha256 is %s and the seed %d"
        % (python_version, numpy_version, REF_SHA256, args.seed))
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
                r["root_w"] = W.index(r["root_w"])
            elif kind == "node":
                r["high_w"] = W.index(r["high_w"])
            elif kind in ("edge", "r4x"):
                r["w"] = W.index(r["w"])
            elif kind == "mk":
                r["low_w"] = W.index(r["low_w"])
                r["high_w"] = W.index(r["high_w"])
                for o in (r["lt"], r["gt"]):
                    if not isinstance(o["root_w"], int):
                        o["root_w"] = W.index(o["root_w"])
                    if not isinstance(o["hi_w"], int):
                        o["hi_w"] = W.index(o["hi_w"])
    O["w"] = [list(r) for r in W.rows]
    assert len(W.rows) < 65536
    for r in O["mk"]:
        for o in (r["lt"], r["gt"]):
            assert isinstance(o["root_w"], int) and isinstance(o["hi_w"], int)
    for kind, fields in (("state", ("amps", "root_w")), ("node", ("high_w",)), ("edge", ("w",)), ("r4x", ("w",)),
                         ("mk", ("low_w", "high_w"))):
        for r in O[kind]:
            if O["cell"][r["cell"]]["q"] not in (3, 6):
                for f in fields:
                    vals = r[f] if isinstance(r[f], list) else [r[f]]
                    assert all(W.rows[v][5] == 0 for v in vals), "a power of omega_3 on a cell with q | 8"
    prov = ["Written by export_m4_fixtures.py --seed %d (m4 session archive, 2026-11-04/glimdd/m4)" % args.seed,
            "from glimdd_ref.py sha256 %s" % REF_SHA256,
            "(the final copy m0-97/glimdd_ref.py, imported from m4/fixture-ref/),",
            "numpy %s, python %s." % (numpy_version, python_version)]
    os.makedirs(args.out_dir, exist_ok=True)
    hpath = os.path.join(args.out_dir, BASENAME + ".h")
    nbytes, nu8, na, dsha, dlen = write_header(hpath, O, prov, W)
    meta = dict(seed=args.seed, ref_sha256=REF_SHA256, numpy=numpy_version, python=python_version,
                me_names=list(ME_NAMES), leaf=LEAF, zero=ZERO_EDGE, new=NEW_NODE, nmax=NMAX)
    jpath = None
    if args.json is not None:
        os.makedirs(args.json, exist_ok=True)
        jpath = os.path.join(args.json, BASENAME + ".json")
        write_json(jpath, O, meta)
    counts = {kind: len(O[kind]) for kind in KINDS}
    log("records %s; weights %d; pools u8 %d a %d" % (counts, len(W.rows), nu8, na))
    log("exact checks: %d R4X calls in builds with their scalar margins, %d twisted comparisons of one group part; "
        "record scalars in the first sector of Z_C by exact sign tests %d"
        % (STATS["r4_calls"], STATS["twist_cmp"], STATS["sector_exact"]))
    log("cut, on purpose: %d candidate states were drawn and %d kept, by the quotas; %d features of candidates stayed "
        "uncovered (each cell's line says); the brute-force FRBuilder ran on %d states, not on the cells %s "
        "(|G| > %d), where the checks besides FRBuilderAlg's own are the exact shadow and verify_m4_fixtures.py"
        % (STATS["candidates"], counts["state"], STATS["missed"], STATS["brute_states"], STATS["no_brute"], BRUTE_MAX))
    for kind in sorted(COVER):
        items = sorted(COVER[kind].items(), key=lambda kv: repr(kv[0]))
        log("coverage of the %s records (feature: records): %s" % (kind, "; ".join("%s: %d" % (repr(f), v) for f, v in items)))
    log("wrote %s (%d bytes; data part from #ifndef: %d bytes, sha256 %s)" % (hpath, nbytes, dlen, dsha))
    if jpath is not None:
        log("wrote %s (%d bytes)" % (jpath, os.path.getsize(jpath)))
    if not args.cells and nbytes > HEADER_LIMIT:
        raise SystemExit("the header is %d bytes, above the limit of %d" % (nbytes, HEADER_LIMIT))


if __name__ == "__main__":
    main()
