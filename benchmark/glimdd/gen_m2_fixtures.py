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
gen_m2_fixtures.py: fixtures for the M2 tests of the generalised LIMDD
(test_limdd_gen_module, test_limdd_gen_label): Howell forms over Z_N and the
label group law, as glimdd_ref.py computes them (the script that goes with the
note glimdd-fully-reduced.tex), written to a C header and a JSON twin:

    test/limdd_gen_m2_fixtures.h          C, data only, for #include in the ctests
    DIR/limdd_gen_m2_fixtures.json        the same records, for scripts (--json DIR)

    python3.11 -B -I benchmark/glimdd/gen_m2_fixtures.py [--ref PATH] [--seed S]
                                                         [--out-dir DIR] [--json DIR]

glimdd_ref.py is not in this repository; --ref names it (default: the m2 snapshot
in the session archive).  It imports nothing but numpy and that file, whose
SHA-256 it checks and records (another agent keeps editing the original).
Everything written is an exact integer; floats appear only in the cross checks.
The same seed gives byte-identical files, which still name export_m2_fixtures.py,
this script's name in the archive: --seed 20261105 must reproduce the header in
test/ byte for byte.  benchmark/glimdd/verify_m2_fixtures.py --json FILE checks
the JSON twin independently.

Conventions are the note's, as in M1's limdd_gen_oracle.h: the top qubit has
index 0 and is the most significant bit of a basis index and of an X-part; the
digit sets follow order (15) of the paper; an element is w_P^p D(d) X^x with
the phase ring P = 2q with X and P = q without (M1's stab records), stored flat
as [x, d_0 .. d_{M-1}, p].  The record layouts are in the header's leading
comment (HEADER_DOC below).

Every record is checked before it is written:
  Howell kinds   the form check (no zero rows, increasing pivot columns, pivots
                 divide N, entries above a pivot below it, the Howell property
                 by (N/p_i) h_i in span(h_{i+1..})), and certificates: every
                 generator reduces to 0, every row has a witness checked by
                 multiplication, |sum| |cap| = |A| |B|, |ker| |im| = N^s,
                 w A = b, coset minima congruent and below every pivot.
  label cosets   against the brute-force minimum (Def. 1.7, glimdd_ref.okey) of
                 the coset enumerated with float monomial matrices, where the
                 module has at most 4096 elements.
  group law      every product, inverse, conjugation, layer split and basis
                 application against glimdd_ref's float monomial matrices
                 (mono_mul, mono_inv, mono_apply, split_lim, decode1).
"""

import argparse
import hashlib
import importlib.util
import itertools
import json
import math
import os
import sys
import zlib

# numpy's BLAS on one thread, whichever library provides it, unless the caller says otherwise.
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    if _name not in os.environ:
        os.environ[_name] = "1"
sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_REF = os.path.expanduser(
    "~/Documents/wip/q-sylvan-session-archive/2026-11-04/glimdd/m2/ref_snapshot/glimdd_ref.py")
DEFAULT_OUT_DIR = os.path.normpath(os.path.join(HERE, "..", "..", "test"))
SNAP_SHA256 = "3a272a263e9e4d943bc904018bb90bf90f360c13ea9c6c1afac0b7112db850c9"
BASENAME = "limdd_gen_m2_fixtures"

NS = (1, 2, 3, 4, 6, 8, 9, 12, 16)      # 16 = Z_2q for q = 8; 4 and 8 for q = 2 and 4
WIDTHS = (1, 2, 3, 4, 5, 6)
MAXGENS = 8
ECAP = 1 << 15                          # most modules stay enumerable (verify_m2_fixtures.py)
QS = (1, 2, 3, 4, 6, 8)
GROUP_MS = (1, 2, 3, 4)
GROUP_KS = (0, 1, 2)
BRUTE_LCOSET = 4096                     # brute-force label cosets of modules up to this size


def load_ref(path):
    spec = importlib.util.spec_from_file_location("glimdd_ref", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# integers over Z_N (no howell): the form check and certificates
# ---------------------------------------------------------------------------

def lead(r):
    for j, v in enumerate(r):
        if v:
            return j
    return -1


def greedy(H, v, N):
    v = [int(a) % N for a in v]
    for r in H:
        c = lead(r)
        t = v[c] // r[c]
        if t:
            v = [(a - t * b) % N for a, b in zip(v, r)]
    return v


def form_ok(H, N, w):
    """H is a Howell form over Z_N^w (see the module docstring)."""
    if N == 1:
        return not H
    piv = []
    for r in H:
        if len(r) != w or any(type(v) is not int or not 0 <= v < N for v in r):
            return False
        c = lead(r)
        if c < 0 or N % r[c]:
            return False
        piv.append(c)
    if any(b <= a for a, b in zip(piv, piv[1:])):
        return False
    for i in range(len(H)):
        p = H[i][piv[i]]
        if any(not 0 <= H[j][piv[i]] < p for j in range(i)):
            return False
        if any(greedy(H[i + 1:], [(N // p) * v % N for v in H[i]], N)):
            return False
    return True


def matmul(c, A, N, w):
    return [sum(int(ci) * int(a[j]) for ci, a in zip(c, A)) % N for j in range(w)]


def hsize(H, N):
    s = 1
    for r in H:
        s *= N // r[lead(r)]
    return s


def gen_order(g, N):
    t = N
    for v in g:
        t = math.gcd(t, int(v) % N)
    return N // t


def prime_factors(N):
    out, n, p = [], N, 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def units(N):
    return [u for u in range(1, N) if math.gcd(u, N) == 1] or [0]


def certify_module(R, gens, H, N, w):
    """H is THE Howell form of span(gens): a Howell form that contains every
    generator and whose rows lie in the span (witnesses checked by
    multiplication); Howell forms are unique."""
    assert form_ok(H, N, w), ("not a Howell form", N, w, gens, H)
    assert all(not any(greedy(H, g, N)) for g in gens), ("generator outside", N, w, gens, H)
    if H:
        solve = R.hsolver(gens, N, w)
        for h in H:
            c = solve(h)
            assert c is not None and matmul(c, gens, N, w) == h, ("row outside", N, w, gens, H)
    assert R.hsize(H, N) == hsize(H, N)


# ---------------------------------------------------------------------------
# random modules
# ---------------------------------------------------------------------------

ROW_KINDS = ("rand", "zdiv", "sparse", "lead", "col0", "socle", "unit")


def rand_row(rng, N, w, kind):
    r = [int(v) for v in rng.integers(N, size=w)]
    if kind == "zdiv":
        ds = [d for d in range(2, N) if N % d == 0] or [1]
        d = ds[int(rng.integers(len(ds)))]
        r = [d * v % N for v in r]
    elif kind == "sparse":
        r = [v if rng.random() < 0.4 else 0 for v in r]
    elif kind == "lead":
        j = int(rng.integers(w))
        r = [0] * j + r[j:]
    elif kind == "col0":
        r[0] = r[0] * (N // max(1, math.gcd(N, 2))) % N
    elif kind == "socle":
        ps = prime_factors(N) or [1]
        p = ps[int(rng.integers(len(ps)))]
        r = [(N // p) * (v % p) % N for v in r]
    elif kind == "unit":
        u = units(N)
        r = [u[int(rng.integers(len(u)))] * v % N for v in r]
    return r


def rand_module(rng, N, w, capped=True, smin=0, smax=MAXGENS):
    """0..8 generators of mixed kinds (some dependent).  With capped, each
    independent row is cut down by prime factors of N until the product of the
    generator orders stays within ECAP, so the span can be enumerated."""
    s = int(rng.integers(smin, smax + 1))
    gens, bound = [], 1
    for _ in range(s):
        if gens and rng.random() < 0.25:
            cf = [int(c) for c in rng.integers(N, size=len(gens))]
            gens.append([sum(c * g[j] for c, g in zip(cf, gens)) % N for j in range(w)])
            continue
        r = rand_row(rng, N, w, ROW_KINDS[int(rng.integers(len(ROW_KINDS)))])
        if capped:
            ps = prime_factors(N)
            while bound * gen_order(r, N) > ECAP and any(r):
                r = [ps[int(rng.integers(len(ps)))] * v % N for v in r]
        bound *= gen_order(r, N)
        gens.append(r)
    return gens


def unimodular(rng, rows, N):
    G = [list(g) for g in rows]
    s = len(G)
    u = units(N)
    for _ in range(3 * s + 2):
        if s == 0:
            break
        op = int(rng.integers(3))
        i = int(rng.integers(s))
        if op == 0 and s > 1:
            j = int(rng.integers(s - 1))
            j += j >= i
            t = int(rng.integers(N))
            G[i] = [(a + t * b) % N for a, b in zip(G[i], G[j])]
        elif op == 1:
            c = u[int(rng.integers(len(u)))]
            G[i] = [c * a % N for a in G[i]]
        elif s > 1:
            j = int(rng.integers(s))
            G[i], G[j] = G[j], G[i]
    return G


def combos(rng, rows, N, w, n):
    out = []
    for _ in range(n):
        if not rows:
            out.append([0] * w)
            continue
        cf = [int(c) for c in rng.integers(N, size=len(rows))]
        out.append([sum(c * g[j] for c, g in zip(cf, rows)) % N for j in range(w)])
    return out


def shuffled(rng, rows):
    rows = [list(r) for r in rows]
    if rows:
        rows = [rows[i] for i in rng.permutation(len(rows))]
    return rows


def identity(w):
    return [[int(i == j) for j in range(w)] for i in range(w)]


# ---------------------------------------------------------------------------
# output
# ---------------------------------------------------------------------------

class Out:
    def __init__(self):
        self.rec = {k: [] for k in KINDS}

    def add(self, kind, **fields):
        self.rec[kind].append(fields)
        return len(self.rec[kind]) - 1


KINDS = ("sets", "module", "sumcap", "kernel", "solve", "coset", "lcoset",
         "mul", "conj", "split", "apply")


def red(rows, N):
    return [[int(v) % N for v in r] for r in rows]


# ---------------------------------------------------------------------------
# sections: Howell modules
# ---------------------------------------------------------------------------

EDGE_MODULES = [
    # (tag, N, w, gens); the expected forms are in test_howell_ref.py's EDGE
    ("nonfree_Z4", 4, 2, [[2, 1]]),
    ("nonfree_Z4_w3", 4, 3, [[2, 1, 0]]),
    ("zdiv_Z6_31", 6, 2, [[3, 1]]),
    ("zdiv_Z6_43", 6, 2, [[4, 3]]),
    ("unit_Z6_52", 6, 2, [[5, 2]]),
    ("zdiv_Z8_42", 8, 2, [[4, 2]]),
    ("zdiv_Z9_31", 9, 2, [[3, 1]]),
    ("crt_Z12_81", 12, 2, [[8, 1]]),
    ("chain_Z16_842", 16, 3, [[8, 4, 2]]),
    ("Z4_22", 4, 2, [[2, 2]]),
    ("unit_vs_zdiv_Z12", 12, 3, [[5, 2, 7], [4, 6, 8], [9, 3, 0]]),
    ("Z16_odd_even", 16, 4, [[3, 8, 0, 1], [2, 4, 6, 8], [0, 0, 12, 4]]),
    ("Z9_socle", 9, 3, [[3, 0, 6], [6, 3, 0], [0, 6, 3]]),
    ("N1_rows", 1, 4, [[0, 0, 0, 0], [0, 0, 0, 0]]),
    ("N1_empty", 1, 3, []),
    ("Z2_full_dep", 2, 3, [[1, 1, 0], [0, 1, 1], [1, 0, 1], [1, 1, 1]]),
]


def module_record(R, O, rng, tag, N, w, gens, alt=False):
    gens = red(gens, N)
    H = R.howell(gens, N, w)
    certify_module(R, gens, H, N, w)
    i = O.add("module", tag=tag, N=N, ncols=w, gens=gens, howell=H, size=hsize(H, N))
    return i, H


def sec_module(R, O, rng):
    O.mods = []          # (record index, N, w, gens, H) of the primary module records
    for tag, N, w, gens in EDGE_MODULES:
        i, H = module_record(R, O, rng, "edge:" + tag, N, w, gens)
        O.mods.append((i, N, w, red(gens, N), H))
    for N in NS:
        for w in WIDTHS:
            cases = [("zero_empty", []), ("zero_rows", [[0] * w]), ("full_identity", identity(w)),
                     ("full_unimodular", unimodular(rng, identity(w), N))]
            for _ in range(30):
                big = rng.random() < 0.15
                cases.append(("big" if big else "rand", rand_module(rng, N, w, capped=not big)))
            for tag, gens in cases:
                i, H = module_record(R, O, rng, tag, N, w, gens)
                O.mods.append((i, N, w, red(gens, N), H))
                if tag in ("rand", "big", "full_identity") and rng.random() < 0.4:
                    how = ("shuffled", "unimodular", "dependent", "form_scrambled")[int(rng.integers(4))]
                    g = red(gens, N)
                    if how == "shuffled":
                        g2 = shuffled(rng, g)
                    elif how == "unimodular":
                        g2 = unimodular(rng, g, N)
                    elif how == "dependent":        # at most 8 rows: combos only where there is room
                        extra = min(2, MAXGENS - len(g))
                        g2 = shuffled(rng, g + combos(rng, g, N, w, extra) if extra > 0 else unimodular(rng, g, N))
                    else:
                        g2 = shuffled(rng, unimodular(rng, H, N) + combos(rng, H, N, w, 1))
                    _, H2 = module_record(R, O, rng, "alt:%s:%s" % (tag, how), N, w, g2)
                    assert H2 == H, ("not canonical", N, w, g, g2, H, H2)


def zassenhaus(R, A, B, N, w):
    rows = [list(a) + list(a) for a in A] + [list(b) + [0] * w for b in B]
    if not rows:
        return []
    return [h[w:] for h in R.howell(rows, N, 2 * w) if not any(h[:w])]


def sumcap_record(R, O, tag, N, w, A, B):
    A, B = red(A, N), red(B, N)
    HA, HB = R.howell(A, N, w), R.howell(B, N, w)
    certify_module(R, A, HA, N, w)
    certify_module(R, B, HB, N, w)
    Hs = R.howell(A + B, N, w)
    certify_module(R, A + B, Hs, N, w)
    Hc = zassenhaus(R, A, B, N, w)
    assert form_ok(Hc, N, w) and R.howell(Hc, N, w) == Hc
    assert all(not any(greedy(HA, h, N)) and not any(greedy(HB, h, N)) for h in Hc)
    assert hsize(Hs, N) * hsize(Hc, N) == hsize(HA, N) * hsize(HB, N)
    O.add("sumcap", tag=tag, N=N, ncols=w, a=A, b=B, sum=Hs, sum_size=hsize(Hs, N),
          cap=Hc, cap_size=hsize(Hc, N))


def sec_sumcap(R, O, rng):
    sumcap_record(R, O, "edge:nonfree_Z4", 4, 2, [[2, 1]], [[0, 1]])
    sumcap_record(R, O, "edge:nonfree_Z4_self", 4, 2, [[2, 1]], [[2, 3]])
    sumcap_record(R, O, "edge:disjoint_Z6", 6, 2, [[3, 0]], [[2, 0]])
    sumcap_record(R, O, "edge:subset_Z8", 8, 3, [[4, 0, 2]], [[2, 0, 1], [0, 4, 0]])
    sumcap_record(R, O, "edge:zero_full_Z12", 12, 3, [], identity(3))
    sumcap_record(R, O, "edge:N1", 1, 2, [[0, 0]], [])
    sumcap_record(R, O, "edge:Z16_chain", 16, 2, [[8, 4]], [[4, 2], [0, 8]])
    sumcap_record(R, O, "edge:Z9_diag", 9, 2, [[3, 3]], [[3, 6]])
    for N in NS:
        for w in WIDTHS:
            for i in range(10):
                big = rng.random() < 0.15
                A = rand_module(rng, N, w, capped=not big, smax=5)
                if i == 0:      # B contains A
                    B = A + rand_module(rng, N, w, capped=True, smax=2)
                    tag = "superset"
                elif i == 1:    # B = A, other generators
                    B = unimodular(rng, A, N) + combos(rng, A, N, w, 1)
                    tag = "equal"
                else:
                    B = rand_module(rng, N, w, capped=not big, smax=5)
                    tag = "big" if big else "rand"
                sumcap_record(R, O, tag, N, w, A, B)


def kernel_record(R, O, rng, tag, N, w, A, nsolve=2):
    A = red(A, N)
    s = len(A)
    HA = R.howell(A, N, w)
    certify_module(R, A, HA, N, w)
    K = R.hkernel(A, N, w)
    assert form_ok(K, N, s) and R.howell(K, N, s) == K
    assert all(not any(matmul(k, A, N, w)) for k in K)
    assert hsize(K, N) * hsize(HA, N) == N ** s
    O.add("kernel", tag=tag, N=N, ncols=w, a=A, ker=K, ker_size=hsize(K, N))
    solve = R.hsolver(A, N, w)
    bs = []
    for j in range(nsolve):
        if j % 2 == 0:
            bs.append(("in", matmul([int(c) for c in rng.integers(N, size=s)], A, N, w)))
        else:
            bs.append(("any", [int(v) for v in rng.integers(N, size=w)]))
    for how, b in bs:
        solve_record(R, O, "%s:%s" % (tag, how), N, w, A, HA, K, solve, b)


def solve_record(R, O, tag, N, w, A, HA, K, solve, b):
    s = len(A)
    c = solve(b) if s else ([] if not any(b) else None)
    inspan = not any(greedy(HA, b, N))
    if c is None:
        assert not inspan
    else:
        assert inspan and matmul(c, A, N, w) == b if s else not any(b)
        negc = [(-v) % N for v in c]
        assert greedy(K, negc, N) == negc, "solve witness convention"
    O.add("solve", tag=tag, N=N, ncols=w, a=A, b=b, w=c)


def sec_kernel(R, O, rng):
    kernel_record(R, O, rng, "edge:zero_matrix_Z4", 4, 3, [[0, 0, 0]] * 3)
    kernel_record(R, O, rng, "edge:identity_Z6", 6, 3, identity(3))
    kernel_record(R, O, rng, "edge:nonfree_Z4", 4, 2, [[2, 1]])
    kernel_record(R, O, rng, "edge:Z4_2", 4, 1, [[2]])          # witness 3, not the lex-least 1
    kernel_record(R, O, rng, "edge:Z4_11", 4, 1, [[1], [1]])
    kernel_record(R, O, rng, "edge:N1", 1, 2, [[0, 0], [0, 0]])
    kernel_record(R, O, rng, "edge:Z12_crt", 12, 2, [[8, 1], [4, 2], [6, 6]])
    kernel_record(R, O, rng, "edge:Z16_wide", 16, 6, [[8, 4, 2, 1, 0, 3], [0, 8, 4, 2, 1, 0]], nsolve=4)
    solve_record(R, O, "edge:no_rows_zero", 6, 2, [], [], [], None, [0, 0])
    solve_record(R, O, "edge:no_rows_nonzero", 6, 2, [], [], [], None, [0, 3])
    # the witness convention on a single row: 2 c = 2 over Z_4 has c in {1, 3}
    solve_record(R, O, "edge:Z4_2c_eq_2", 4, 1, [[2]], [[2]], R.hkernel([[2]], 4, 1),
                 R.hsolver([[2]], 4, 1), [2])
    for N in NS:
        for w in WIDTHS:
            for _ in range(10):
                big = rng.random() < 0.15
                A = rand_module(rng, N, w, capped=not big, smin=1)
                kernel_record(R, O, rng, "big" if big else "rand", N, w, A)


def coset_record(R, O, tag, N, w, mod_index, H, x):
    x = [int(v) % N for v in x]
    m = R.hreduce(H, x, N)
    d = [(a - b) % N for a, b in zip(x, m)]
    if H:
        c = R.hsolver(H, N, w)(d)
        assert c is not None and matmul(c, H, N, w) == d
    else:
        assert not any(d)
    assert all(m[lead(h)] < h[lead(h)] for h in H)
    O.add("coset", tag=tag, N=N, ncols=w, module=mod_index, howell=H, x=x, min=m)


def sec_coset(R, O, rng):
    for i, N, w, gens, H in O.mods:
        for j in range(2):
            if j == 0 and gens and rng.random() < 0.5:     # a member: the minimum is 0
                x = combos(rng, gens, N, w, 1)[0]
                tag = "member"
            else:
                x = [int(v) for v in rng.integers(N, size=w)]
                tag = "any"
            coset_record(R, O, tag, N, w, i, H, x)


# ---------------------------------------------------------------------------
# sections: labels
# ---------------------------------------------------------------------------

def phase_ring(q, X):
    return 2 * q if X else q


def to_xfam(e, M, q, X):
    """[x, d.., p] with p in Z_P -> glimdd_ref.XFam's (p2, d, x) with p2 in Z_2q."""
    p = e[1 + M]
    return ((p if X else 2 * p) % (2 * q), tuple(int(v) for v in e[1:1 + M]), int(e[0]))


def from_xfam(t, q, X):
    p2, d, x = t
    if not X:
        assert p2 % 2 == 0, "odd phase without X"
        p2 //= 2
    return [int(x)] + [int(v) % q for v in d] + [int(p2) % phase_ring(q, X)]


def lim_of(R, G, e, P):
    M = G.M
    return G.lim(R.omega(P, e[1 + M]), list(e[1:1 + M]), e[0])


def elem_of(R, G, lim, P):
    t = G.decode1(lim)
    assert t is not None, "monomial outside C* G"
    x, d, mu = t
    p = R.root_index(mu, P)
    assert p is not None, "scalar outside <w_P>"
    return [int(x)] + [int(v) % G.q for v in d] + [int(p)]


def rand_elem(rng, F, X, edge=None):
    q, M, m = F.q, F.M, F.m
    P = phase_ring(q, X)
    if edge == "identity":
        return [0] * (M + 1) + [0]
    if edge == "xonly":
        return [((1 << m) - 1) if X else 0] + [0] * M + [int(rng.integers(P))]
    if edge == "maxdigits":
        return [((1 << m) - 1) if X else 0] + [q - 1] * M + [P - 1]
    x = int(rng.integers(1 << m)) if X else 0
    return [x] + [int(v) for v in rng.integers(q, size=M)] + [int(rng.integers(P))]


def sec_sets(R, O, rng):
    for m in range(0, 5):
        for k in GROUP_KS:
            F = R.XFam.get(m, k, 2, True)
            G = R.Grp.get(m, k, 2, True)
            assert list(G.sets) == list(F.sets) and [int(a) for a in G.amask] == list(F.mask)
            # order (15): larger sets first, and sets of one size as sorted tuples, in increasing order
            want = [a for ar in range(min(k + 1, m), 0, -1) for a in itertools.combinations(range(m), ar)]
            assert list(F.sets) == want
            index = [255] * (1 << m)
            for j, mk in enumerate(F.mask):
                index[mk] = j
            O.add("sets", m=m, k=k, M=F.M, ntop=F.T, mask=list(F.mask),
                  arity=[len(a) for a in F.sets], index=index)


def sec_mul(R, O, rng):
    for m in GROUP_MS:
        for k in GROUP_KS:
            for q in QS:
                for X in (False, True):
                    F = R.XFam.get(m, k, q, X)
                    G = R.Grp.get(m, k, q, X)
                    P = phase_ring(q, X)
                    pairs = [(rand_elem(rng, F, X), rand_elem(rng, F, X)) for _ in range(6)]
                    pairs.append((rand_elem(rng, F, X, "maxdigits"), rand_elem(rng, F, X, "xonly")))
                    if m == 2 and k == 0:
                        pairs.append((rand_elem(rng, F, X, "identity"), rand_elem(rng, F, X)))
                    for a, b in pairs:
                        ab = from_xfam(F.mul(to_xfam(a, F.M, q, X), to_xfam(b, F.M, q, X)), q, X)
                        ai = from_xfam(F.inv(to_xfam(a, F.M, q, X)), q, X)
                        assert ab == elem_of(R, G, R.mono_mul(lim_of(R, G, a, P), lim_of(R, G, b, P)), P)
                        assert ai == elem_of(R, G, R.mono_inv(lim_of(R, G, a, P)), P)
                        O.add("mul", m=m, k=k, q=q, X=int(X), P=P, a=a, b=b, ab=ab, ainv=ai)


def sec_conj(R, O, rng):
    for m in GROUP_MS:
        for k in GROUP_KS:
            for q in QS:
                F = R.XFam.get(m, k, q, True)
                G = R.Grp.get(m, k, q, True)
                rs = [int(rng.integers(1 << m)) for _ in range(5)] + [(1 << m) - 1]
                for i, r in enumerate(rs):
                    d = [int(v) for v in rng.integers(q, size=F.M)] if i < 5 else [q - 1] * F.M
                    psi, phi = F.psi_phi(d, r)
                    rset = [j for j in range(m) if (r >> (m - 1 - j)) & 1]
                    Psi, Phi = R.psi_phi(G, R.np.array(d, dtype=R.np.int64), rset)
                    assert [int(v) % q for v in Psi] == list(psi) and int(Phi) % q == phi
                    Xr = G.lim(1.0, None, r)
                    conj = R.mono_mul(R.mono_mul(Xr, G.lim(1.0, d, 0)), Xr)
                    assert elem_of(R, G, conj, q) == [0] + list(psi) + [phi]
                    O.add("conj", m=m, k=k, q=q, d=d, r=r, psi=list(psi), phi=phi)


def split_exact(F, Fc, e, q, X):
    """The layer split of the note's lem:split (Lemma 26, (16)-(17)) on integers:
    the flat element e of F, on m qubits, gives (xtop, A, gt), A and gt flat
    elements of Fc on the m - 1 qubits below the top one (renumbered from 0), for
    which g = ctl(gt) X_top^xtop (I (x) A). A keeps the scalar, x without its top
    bit, and the digits of the sets that avoid the top qubit; gt has no X-part,
    the digit of the top qubit's singleton as its phase, and the digit of each
    larger set holding the top qubit on that set less the top qubit. sec_split
    holds it against the reference's split on float monomials."""
    m, M = F.m, F.M
    x, p = e[0], e[1 + M]
    P = phase_ring(q, X)
    low = [0] * Fc.M        # A's digits
    ctl = [0] * Fc.M        # gt's digits
    single = 0              # gt's phase, in units of w_q
    for digit, qubits in zip(e[1:1 + M], F.sets):
        if not digit:
            continue
        below = tuple(j - 1 for j in qubits if j != 0)
        if qubits[0] != 0:          # a sorted tuple holds the top qubit only at its head
            low[Fc.setpos[below]] += digit
        elif below:
            ctl[Fc.setpos[below]] += digit
        else:
            single += digit
    xtop = x >> (m - 1) & 1
    A = [x & ((1 << (m - 1)) - 1)] + [v % q for v in low] + [p]
    gt = [0] + [v % q for v in ctl] + [(P // q) * single % P]
    return xtop, A, gt


def sec_split(R, O, rng):
    for m in GROUP_MS:
        for k in GROUP_KS:
            for q in QS:
                for X in (False, True):
                    F = R.XFam.get(m, k, q, X)
                    Fc = R.XFam.get(m - 1, k, q, X)
                    G = R.Grp.get(m, k, q, X)
                    Gc = R.Grp.get(m - 1, k, q, X)
                    P = phase_ring(q, X)
                    gs = [rand_elem(rng, F, X) for _ in range(5)] + [rand_elem(rng, F, X, "maxdigits")]
                    for g in gs:
                        xtop, A, gt = split_exact(F, Fc, g, q, X)
                        xt2, A2, gt2 = R.split_lim(G, lim_of(R, G, g, P))
                        assert xt2 == xtop and elem_of(R, Gc, A2, P) == A and elem_of(R, Gc, gt2, P) == gt
                        O.add("split", m=m, k=k, q=q, X=int(X), P=P, g=g, xtop=xtop, A=A, gt=gt)


def sec_apply(R, O, rng):
    np = R.np
    for m in GROUP_MS:
        for k in GROUP_KS:
            for q in QS:
                for X in (False, True):
                    F = R.XFam.get(m, k, q, X)
                    G = R.Grp.get(m, k, q, X)
                    P = phase_ring(q, X)
                    gs = [rand_elem(rng, F, X) for _ in range(5)] + [rand_elem(rng, F, X, "maxdigits")]
                    for g in gs:
                        y = int(rng.integers(1 << m))
                        x, d, p = g[0], g[1:1 + F.M], g[1 + F.M]
                        t = y ^ x
                        f = sum(dj for dj, mk in zip(d, F.mask) if (t & mk) == mk)
                        phase = (p + (P // q) * f) % P
                        e = np.zeros(1 << m, dtype=complex)
                        e[y] = 1.0
                        v = R.mono_apply(lim_of(R, G, g, P), e)
                        nz = np.nonzero(np.abs(v) > 1e-9)[0]
                        assert list(nz) == [t] and R.root_index(v[t], P) == phase
                        O.add("apply", m=m, k=k, q=q, X=int(X), P=P, g=g, y=y, target=t, phase=phase)


def label_span_rows(L, q, ncols, cap):
    """All rows of span(L) over Z_q (sums of t_i L_i), or None above cap."""
    S = {tuple([0] * ncols)}
    for r in L:
        o = gen_order(r, q)
        S2 = set()
        for s in S:
            for t in range(o):
                S2.add(tuple((a + t * b) % q for a, b in zip(s, r)))
                if len(S2) > cap:
                    return None
        S = S2
    return sorted(S)


def brute_label_min(R, G, P, Lrows_all, g, side):
    """Every element of the coset L g (side 'l') or g L (side 'r') as a float
    monomial matrix, decoded, and the first one that no other beats in the
    order of Def. 1.7 (by glimdd_ref.okey)."""
    q, M = G.q, G.M
    gl = lim_of(R, G, g, P)
    found = []
    for row in Lrows_all:
        l = G.lim(R.omega(q, row[M]), list(row[:M]), 0)
        t = G.decode1(R.mono_mul(l, gl) if side == "l" else R.mono_mul(gl, l))
        assert t is not None
        found.append((R.okey(*t), t))
    x, d, mu = min(found, key=lambda kt: kt[0])[1]
    p = R.root_index(mu, P)
    assert p is not None
    return [int(x)] + [int(v) % q for v in d] + [int(p)]


def lcoset_record(R, O, tag, m, k, q, X, Lrows, g, stats):
    F = R.XFam.get(m, k, q, X)
    G = R.Grp.get(m, k, q, X)
    P = phase_ring(q, X)
    Lrows = red(Lrows, q)
    st = R.StabStore(F, Lrows, [], [])
    L = st.L
    certify_module(R, Lrows, L, q, F.M + 1)
    gx = to_xfam(g, F.M, q, X)
    lmin = from_xfam(R.fibre_min(F, L, gx), q, X)
    rmin = from_xfam(R.coset_min(F, st, gx), q, X)
    # congruence and reduction certificates: the digits and the phase (p//2
    # with X, the parity kept) differ by a module element, below every pivot
    for side, mn in (("l", lmin), ("r", rmin)):
        H = L if side == "l" else R.howell([F.phi_row(row, g[0]) for row in L], q, F.M + 1)
        assert form_ok(H, q, F.M + 1)
        s = P // q
        assert mn[0] == g[0] and (mn[1 + F.M] - g[1 + F.M]) % s == 0
        vg = list(g[1:1 + F.M]) + [g[1 + F.M] // s]
        vm = list(mn[1:1 + F.M]) + [mn[1 + F.M] // s]
        dlt = [(a - b) % q for a, b in zip(vm, vg)]
        assert not any(greedy(H, dlt, q)) and greedy(H, vm, q) == vm
    span = label_span_rows(L, q, F.M + 1, BRUTE_LCOSET)
    if span is not None:
        assert lmin == brute_label_min(R, G, P, span, g, "l"), ("lmin", m, k, q, X, L, g, lmin)
        assert rmin == brute_label_min(R, G, P, span, g, "r"), ("rmin", m, k, q, X, L, g, rmin)
        stats["brute"] += 1
    stats["all"] += 1
    O.add("lcoset", tag=tag, m=m, k=k, q=q, X=int(X), P=P, L=L, g=g, lmin=lmin, rmin=rmin)


def sec_lcoset(R, O, rng):
    stats = {"all": 0, "brute": 0}
    kinds = ("basis", "plus", "rootphase", "product", "smallint", "sparse")
    for m in GROUP_MS:
        for k in GROUP_KS:
            for q in QS:
                for X in (False, True):
                    F = R.XFam.get(m, k, q, X)
                    G = R.Grp.get(m, k, q, X)
                    M = F.M
                    cases = []
                    # a stabiliser's diagonal part L(Stab(v)), where the group is small
                    if G.size <= 20000 and q > 1:
                        v, _ = R.rand_state(rng, m, q, kinds[int(rng.integers(len(kinds)))])
                        Lst = R.store_from_limset(F, G, R.stab_lim(G, v)).L
                        cases.append(("stab", Lst))
                    for _ in range(2):
                        nrow = int(rng.integers(1, 4))
                        cases.append(("rand", [rand_row(rng, q, M + 1, ROW_KINDS[int(rng.integers(len(ROW_KINDS)))])
                                               for _ in range(nrow)]))
                    if m <= 2 or rng.random() < 0.5:
                        # D_{k-1} with the phase: digits of arity <= k and the phase are free
                        free = [[int(j == i) for j in range(M + 1)] for i in range(M)
                                if len(F.sets[i]) <= k] + [[0] * M + [1]]
                        cases.append(("free", free))
                    if m == 1 or (m == 3 and k == 1):
                        cases.append(("zero", []))
                        cases.append(("phase_only", [[0] * M + [q // 2 if q % 2 == 0 else 1]]))
                        cases.append(("full", identity(M + 1)))
                    for tag, Lrows in cases:
                        lcoset_record(R, O, tag, m, k, q, X, Lrows, rand_elem(rng, F, X), stats)
    O.lcoset_stats = stats


SECTIONS = [
    ("sets", sec_sets),
    ("module", sec_module),
    ("sumcap", sec_sumcap),
    ("kernel", sec_kernel),
    ("coset", sec_coset),
    ("lcoset", sec_lcoset),
    ("mul", sec_mul),
    ("conj", sec_conj),
    ("split", sec_split),
    ("apply", sec_apply),
]


# ---------------------------------------------------------------------------
# writers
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
 * Fixtures for the M2 tests of the generalised LIMDD (test_limdd_gen_module,
 * test_limdd_gen_label): Howell forms over Z_N and the label group law of the
 * groups G(k,q), generated by C^{<=k}R_q, and G(k,q,X), generated by those and
 * X (arXiv 2609.35271), as glimdd_ref.py computes them, the script that goes
 * with the note glimdd-fully-reduced.tex. DO NOT EDIT BY HAND.
 *
@@PROVENANCE@@
 *
 * The library must reproduce every record byte for byte: a Howell form is
 * unique for its module, so the rows below are THE normal form, not one of
 * many. Data only; a test includes this header and walks the arrays.
 *
 * CONVENTIONS, as in limdd_gen_oracle.h, the note and glimdd_ref.py.
 *
 * - THE TOP QUBIT HAS INDEX 0 AND IS THE MOST SIGNIFICANT BIT of a basis
 *   index y and of an X-part x: on m qubits qubit i is bit (m-1-i).
 * - DIGIT SETS: the sets a of qubits with 1 <= |a| <= min(k+1, m), in order
 *   (15) of the paper: larger sets first, and sets of one size as sorted
 *   tuples in increasing order, so the sets holding the top qubit lead each
 *   size. Within one size the masks then decrease. lgf_sets gives, per (m, k),
 *   the mask (over basis-index bits) and arity of set j, and the inverse map
 *   from a mask to its index j (LGF_NOSET for the empty set and arities > k+1).
 *   M = number of sets, ntop = number of sets of arity k+1 (0 if k+1 > m).
 * - ELEMENTS: w_P^p D(d) X^x, where d in Z_q^M has one digit per set, in order
 *   (15), x is an m-bit X-part (0 without X) and the PHASE RING is P = 2q with
 *   X, P = q without X (M1's stab records; Lemma 1.2: stabiliser scalars lie
 *   in <w_2q> with X and <w_q> without). Stored flat as M + 2 entries
 *       x, d_0, .., d_{M-1}, p.
 *   D(d) X^x takes a vector v to the vector whose entry y is v(y XOR x)
 *   w_q^{f_d(y)}, where f_d(y) adds up the d_j of the sets mask_j inside y, and
 *   w_n = exp(2 pi i / n).
 *
 * HOWELL FORMS. A matrix over Z_N with ncols columns, rows stored row-major
 * with entries in [0, N). The Howell form of a module (a row span) is the
 * unique matrix with
 *   - no zero rows, rows sorted by strictly increasing pivot column (pivot =
 *     the first nonzero entry), so the entries before a pivot are 0;
 *   - every pivot p a divisor of N (unit normalisation: the pivot of a row is
 *     gcd(pivot, N) after scaling by a unit of Z_N);
 *   - every entry above a pivot p (same column, earlier rows) in [0, p);
 *   - the Howell property: whatever the column c, an element of the module
 *     that is 0 in every column before c is a combination of the rows whose
 *     pivot is at c or later (which is why a form holds the extra rows
 *     (N/p) * row, reduced, of the non-free part: over Z_4, span{(2,1)} has
 *     the form {(2,1), (0,2)}).
 * Over Z_1 every module is 0 and every form is empty. The size of a module is
 * the product of N/p over its pivots p. hreduce(H, x): row by row through H,
 * x -= (x_c div p) * row, for the row's pivot p in column c. Comparing entries
 * in [0, N) column by column in the given order, x ends as the smallest
 * vector of the coset x + module, which is 0 iff x is in the module.
 *
 * RECORDS. Every array of entries lives in the pool lgf_u8 (uint8_t); a
 * record holds offsets into it (an empty array has offset 0 and count 0).
 * A matrix of r rows over c columns is r * c entries, row-major.
 *
 *   lgf_sets    m k M ntop; mask[M], arity[M], index[2^m]
 *               (m 0..4, k 0..2)
 *   lgf_module  tag N ncols; gens[ngens rows] -> rows[nrows] (the Howell
 *               form), size = |module|. Tags "alt:..." are other generating
 *               sets (shuffled, unimodular row operations, dependent rows,
 *               the form scrambled) of the module of the record before them,
 *               with the same form; "edge:..." are literal cases.
 *   lgf_sumcap  tag N ncols; a[na rows], b[nb rows] -> sum[nsum] (Howell form
 *               of span a + span b), cap[ncap] (Howell form of span a cap
 *               span b; by Zassenhaus, take the Howell form of [[a, a], [b, 0]],
 *               keep its rows that are 0 on the left half, and cut each to its
 *               right half), with sum_size, cap_size.
 *   lgf_kernel  tag N ncols; a[s rows] -> ker[nker rows of s entries] (Howell
 *               form of {c in Z_N^s : c a = 0}), ker_size.
 *   lgf_solve   tag N ncols; a[s rows], b[ncols] -> found, w[s] with w a = b.
 *               w is glimdd_ref.hsolver's witness: with H the Howell form of
 *               [a | I_s], y = hreduce(H, [b | 0]), w = -y[ncols..] mod N.
 *               Equivalently -w is the least element of its coset modulo the
 *               kernel; it is NOT in general the least solution (2 c = 2 over
 *               Z_4 gives w = 3). A test can also accept any w with w a = b.
 *   lgf_coset   tag N ncols; module (index into lgf_module), rows[nrows] (its
 *               Howell form, shared with that record), x[ncols] -> min[ncols]
 *               = hreduce(rows, x).
 *   lgf_lcoset  tag m k q X P; rows[nrows] = a label module L: the Howell
 *               form over Z_q of a diagonal group {w_q^c D(d)}, a row being
 *               [d_0 .. d_{M-1}, c], DIGITS IN ORDER (15), THE PHASE LAST;
 *               g (element) -> lmin, rmin (elements): the minima of the cosets
 *               L g and g L, labels ordered as Def. 1.7 says (x first, then
 *               the digits in set order, then the phase p in [0, P)).
 *               x stays; with X the row reduced is [d.., p div 2] and p mod 2
 *               is kept (glimdd_ref.fibre_min). For g L, L is first conjugated
 *               by X^x: rows phi_x([d.., c]) = [Psi(d, x).., c + Phi(d, x)]
 *               in Howell form (glimdd_ref.coset_min with R(S) empty).
 *               Tags: stab (L of Stab(v) for a random state v), rand, free
 *               (D_{k-1} and the phase: digits of arity <= k), zero,
 *               phase_only, full.
 *   lgf_mul     m k q X P; a, b -> ab = a b, ainv = a^-1 (elements). With
 *               a = w_P^pa D(da) X^xa and b = w_P^pb D(db) X^xb (Lemma 0.1):
 *               ab   = w_P^(pa + pb + (P/q) Phi(db, xa)) D(da + Psi(db, xa))
 *                      X^(xa XOR xb),
 *               ainv = w_P^(-pa + (P/q) Phi(-da, xa)) D(Psi(-da, xa)) X^xa,
 *               with Psi, Phi as in lgf_conj (Psi(d, 0) = d, Phi(d, 0) = 0).
 *   lgf_conj    m k q; d[M], r (an X-part mask) -> psi[M], phi: conjugating
 *               D(d) by X^r gives w_q^phi D(psi), with psi_c = (-1)^{|c cap r|}
 *               sum_{c <= a <= c cup r} d_a, phi = sum_{0 != a <= r} d_a.
 *   lgf_split   m k q X P; g (on m qubits) -> xtop, A, gt (on m-1 qubits):
 *               the layer split at the top qubit (Lemma 26, (16)-(17)).
 *               A = w_P^p D(d'') X^x' with d'' the digits of the sets
 *               without qubit 0 (shifted down one qubit) and x' the lower
 *               m-1 bits of x; gt = w_q^c D(dt) (x = 0, phase (P/q) c) with
 *               c = the digit of the set {0} and dt_{a - {0}} = d_a for the
 *               sets a holding qubit 0 with |a| >= 2. Then
 *               g (|0> u + |1> v) = |0> A u + |1> gt A v   (xtop = 0),
 *                                 = |0> A v + |1> gt A u   (xtop = 1).
 *   lgf_apply   m k q X P; g, y -> target, phase:
 *               g |y> = w_P^phase |target>, target = y XOR x,
 *               phase = p + (P/q) f_d(target) mod P.
 *
 * lgf_sets_of(m, k) finds the table of (m, k). The counts are LGF_N_<KIND>;
 * every array is checked against them with _Static_assert.
 */
"""

C_TYPES = """typedef struct { uint8_t m, k, M, ntop; uint32_t mask, arity, index; } lgf_sets_t;
typedef struct { const char *tag; uint8_t N, ncols, ngens, nrows; uint32_t gens, rows; uint64_t size; } lgf_module_t;
typedef struct { const char *tag; uint8_t N, ncols, na, nb, nsum, ncap; uint32_t a, b, sum, cap;
                 uint64_t sum_size, cap_size; } lgf_sumcap_t;
typedef struct { const char *tag; uint8_t N, ncols, s, nker; uint32_t a, ker; uint64_t ker_size; } lgf_kernel_t;
typedef struct { const char *tag; uint8_t N, ncols, s, found; uint32_t a, b, w; } lgf_solve_t;
typedef struct { const char *tag; uint8_t N, ncols, nrows; uint32_t module, rows, x, min; } lgf_coset_t;
typedef struct { const char *tag; uint8_t m, k, q, X, P, nrows; uint32_t rows, g, lmin, rmin; } lgf_lcoset_t;
typedef struct { uint8_t m, k, q, X, P; uint32_t a, b, ab, ainv; } lgf_mul_t;
typedef struct { uint8_t m, k, q, r, phi; uint32_t d, psi; } lgf_conj_t;
typedef struct { uint8_t m, k, q, X, P, xtop; uint32_t g, A, gt; } lgf_split_t;
typedef struct { uint8_t m, k, q, X, P, y, target, phase; uint32_t g; } lgf_apply_t;
"""


class Pool:
    def __init__(self):
        self.data = []
        self.index = {}

    def put(self, vals):
        vals = tuple(int(v) for v in vals)
        if not vals:
            return 0
        assert all(0 <= v < 256 for v in vals)
        off = self.index.get(vals)
        if off is None:
            off = len(self.data)
            self.data.extend(vals)
            self.index[vals] = off
        return off


def flat(rows):
    return [v for r in rows for v in r]


def c_records(O, pool):
    """The C initialisers, kind by kind (field order as in C_TYPES)."""
    out = {}
    P = pool.put
    out["sets"] = ["{%d, %d, %d, %d, %d, %d, %d}" % (r["m"], r["k"], r["M"], r["ntop"], P(r["mask"]),
                                                     P(r["arity"]), P(r["index"])) for r in O.rec["sets"]]
    out["module"] = ['{"%s", %d, %d, %d, %d, %d, %d, %d}' % (
        r["tag"], r["N"], r["ncols"], len(r["gens"]), len(r["howell"]), P(flat(r["gens"])),
        P(flat(r["howell"])), r["size"]) for r in O.rec["module"]]
    out["sumcap"] = ['{"%s", %d, %d, %d, %d, %d, %d, %d, %d, %d, %d, %d, %d}' % (
        r["tag"], r["N"], r["ncols"], len(r["a"]), len(r["b"]), len(r["sum"]), len(r["cap"]),
        P(flat(r["a"])), P(flat(r["b"])), P(flat(r["sum"])), P(flat(r["cap"])),
        r["sum_size"], r["cap_size"]) for r in O.rec["sumcap"]]
    out["kernel"] = ['{"%s", %d, %d, %d, %d, %d, %d, %d}' % (
        r["tag"], r["N"], r["ncols"], len(r["a"]), len(r["ker"]), P(flat(r["a"])),
        P(flat(r["ker"])), r["ker_size"]) for r in O.rec["kernel"]]
    out["solve"] = ['{"%s", %d, %d, %d, %d, %d, %d, %d}' % (
        r["tag"], r["N"], r["ncols"], len(r["a"]), int(r["w"] is not None), P(flat(r["a"])),
        P(r["b"]), P(r["w"] or [])) for r in O.rec["solve"]]
    out["coset"] = ['{"%s", %d, %d, %d, %d, %d, %d, %d}' % (
        r["tag"], r["N"], r["ncols"], len(r["howell"]), r["module"], P(flat(r["howell"])),
        P(r["x"]), P(r["min"])) for r in O.rec["coset"]]
    out["lcoset"] = ['{"%s", %d, %d, %d, %d, %d, %d, %d, %d, %d, %d}' % (
        r["tag"], r["m"], r["k"], r["q"], r["X"], r["P"], len(r["L"]), P(flat(r["L"])), P(r["g"]),
        P(r["lmin"]), P(r["rmin"])) for r in O.rec["lcoset"]]
    out["mul"] = ["{%d, %d, %d, %d, %d, %d, %d, %d, %d}" % (
        r["m"], r["k"], r["q"], r["X"], r["P"], P(r["a"]), P(r["b"]), P(r["ab"]), P(r["ainv"]))
        for r in O.rec["mul"]]
    out["conj"] = ["{%d, %d, %d, %d, %d, %d, %d}" % (
        r["m"], r["k"], r["q"], r["r"], r["phi"], P(r["d"]), P(r["psi"])) for r in O.rec["conj"]]
    out["split"] = ["{%d, %d, %d, %d, %d, %d, %d, %d, %d}" % (
        r["m"], r["k"], r["q"], r["X"], r["P"], r["xtop"], P(r["g"]), P(r["A"]), P(r["gt"]))
        for r in O.rec["split"]]
    out["apply"] = ["{%d, %d, %d, %d, %d, %d, %d, %d, %d}" % (
        r["m"], r["k"], r["q"], r["X"], r["P"], r["y"], r["target"], r["phase"], P(r["g"]))
        for r in O.rec["apply"]]
    return out


def write_header(path, O, prov):
    pool = Pool()
    recs = c_records(O, pool)
    L = [LICENSE, "\n", HEADER_DOC.replace("@@PROVENANCE@@", "\n".join(" * " + s for s in prov)), "\n"]
    L.append("#ifndef LIMDD_GEN_M2_FIXTURES_H\n#define LIMDD_GEN_M2_FIXTURES_H\n\n#include <stdint.h>\n\n")
    L.append("#if defined(__GNUC__) || defined(__clang__)\n#define LGF_UNUSED __attribute__((unused))\n"
             "#else\n#define LGF_UNUSED\n#endif\n\n")
    L.append('#define LGF_REF_SHA256 "%s"\n' % prov_sha(prov))
    L.append("#define LGF_SEED %d\n" % O.seed)
    L.append("#define LGF_NOSET 255\n")
    L.append("#define LGF_N_U8 %d\n" % len(pool.data))
    for kind in KINDS:
        L.append("#define LGF_N_%s %d\n" % (kind.upper(), len(recs[kind])))
    L.append("\n" + C_TYPES + "\n")
    L.append("static const uint8_t lgf_u8[] LGF_UNUSED = {\n")
    for i in range(0, len(pool.data), 32):
        L.append("    " + ", ".join(str(v) for v in pool.data[i:i + 32]) + ",\n")
    L.append("};\n_Static_assert(sizeof lgf_u8 == LGF_N_U8, \"lgf_u8\");\n\n")
    for kind in KINDS:
        L.append("static const lgf_%s_t lgf_%s[] LGF_UNUSED = {\n" % (kind, kind))
        L.append("".join("    %s,\n" % s for s in recs[kind]))
        L.append("};\n_Static_assert(sizeof lgf_%s / sizeof lgf_%s[0] == LGF_N_%s, \"lgf_%s\");\n\n"
                 % (kind, kind, kind.upper(), kind))
    L.append("""/** The set table of (m, k), or NULL. */
static inline const lgf_sets_t *
lgf_sets_of(int m, int k)
{
    for (int i = 0; i < LGF_N_SETS; i++)
        if (lgf_sets[i].m == m && lgf_sets[i].k == k) return &lgf_sets[i];
    return (const lgf_sets_t *)0;
}

#endif
""")
    text = "".join(L)
    assert all(ord(ch) < 128 for ch in text), "non-ASCII in the header"
    with open(path, "w") as f:
        f.write(text)
    return len(pool.data)


def prov_sha(prov):
    for s in prov:
        if s.startswith("from glimdd_ref.py sha256 "):
            return s.split()[-1]
    raise AssertionError


def write_json(path, O, prov, meta):
    lines = ["{"]
    lines.append('"meta": %s,' % json.dumps(meta, sort_keys=True, separators=(",", ":")))
    for i, kind in enumerate(KINDS):
        lines.append('"%s": [' % kind)
        recs = O.rec[kind]
        for j, r in enumerate(recs):
            lines.append(json.dumps(r, sort_keys=True, separators=(",", ":")) + ("," if j + 1 < len(recs) else ""))
        lines.append("]" + ("," if i + 1 < len(KINDS) else ""))
    lines.append("}")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ref", default=DEFAULT_REF, help="path to glimdd_ref.py")
    ap.add_argument("--seed", type=int, default=20261105)
    ap.add_argument("--out-dir", default=DEFAULT_OUT_DIR, help="directory of the C header")
    ap.add_argument("--json", metavar="DIR", default=None, help="also write the JSON twin, to this directory")
    args = ap.parse_args()
    ref = os.path.abspath(args.ref)
    with open(ref, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    if sha != SNAP_SHA256:
        sys.exit("%s is not the snapshot: sha256 %s, expected %s" % (ref, sha, SNAP_SHA256))
    R = load_ref(ref)
    assert os.path.abspath(R.__file__) == ref
    O = Out()
    O.seed = args.seed
    for name, fn in SECTIONS:
        rng = R.np.random.default_rng([args.seed, zlib.crc32(name.encode())])
        before = {k: len(v) for k, v in O.rec.items()}
        fn(R, O, rng)
        added = {k: len(v) - before[k] for k, v in O.rec.items() if len(v) != before[k]}
        print("%-7s %s" % (name, added), file=sys.stderr)
    prov = ["Written by export_m2_fixtures.py --seed %d (m2 session archive, 2026-11-04/glimdd/m2)" % args.seed,
            "from glimdd_ref.py sha256 %s" % sha,
            "(the snapshot ref_snapshot/glimdd_ref.py of m0-97/glimdd_ref.py),",
            "numpy %s, python %s." % (R.np.__version__, sys.version.split()[0])]
    counts = {k: len(v) for k, v in O.rec.items()}
    os.makedirs(args.out_dir, exist_ok=True)
    hpath = os.path.join(args.out_dir, BASENAME + ".h")
    npool = write_header(hpath, O, prov)
    meta = {"generator": "export_m2_fixtures.py", "seed": args.seed, "ref_sha256": sha,
            "numpy": R.np.__version__, "python": sys.version.split()[0], "counts": counts,
            "lcoset_brute_checked": O.lcoset_stats["brute"],
            "element_layout": "[x, d_0..d_{M-1}, p], p in Z_P, P = 2q with X, q without",
            "phase_ring": "P = 2q with X, P = q without",
            "set_order": "order (15): larger sets first, one size as sorted tuples in increasing order; qubit 0 = MSB"}
    if args.json is not None:
        os.makedirs(args.json, exist_ok=True)
        jpath = os.path.join(args.json, BASENAME + ".json")
        write_json(jpath, O, prov, meta)
    print("records %s" % counts, file=sys.stderr)
    print("pool %d entries; label cosets brute-forced %d of %d" % (npool, O.lcoset_stats["brute"],
                                                                     O.lcoset_stats["all"]), file=sys.stderr)
    print("wrote %s (%d bytes)" % (hpath, os.path.getsize(hpath)), file=sys.stderr)
    if args.json is not None:
        print("wrote %s (%d bytes)" % (jpath, os.path.getsize(jpath)), file=sys.stderr)


if __name__ == "__main__":
    main()
