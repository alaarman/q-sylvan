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
verify_m2_fixtures.py: an independent check of fixtures/limdd_gen_m2_fixtures.json
(written by export_m2_fixtures.py from glimdd_ref.py).  It imports nothing from
glimdd_ref.py and never computes a Howell form: modules are enumerated, and the
group law is redone with exact monomial matrices.

  Howell kinds   a fixed-seed 10% sample of every kind (module, coset, sumcap,
                 kernel, solve, lcoset), each record checked by enumeration:
    module     the rows are a Howell form (shape: no zero rows, increasing
               pivots, pivots divide N, reduced above pivots); span(rows) ==
               span(gens); size == |span|; the Howell property: at each
               column c, the module's elements that are 0 before c ==
               span(the rows whose pivot is c or later).
    coset      min == the smallest vector of the coset x + span(rows), lanes
               compared first to last, and span(rows) == span(gens of the
               module record it names).
    sumcap     span(sum) == span(a) + span(b), span(cap) == span(a) cap span(b),
               both Howell forms, the sizes.
    kernel     span(ker) == {c in Z_N^s : c a = 0} (brute force over Z_N^s,
               or |span(ker)| = N^s / |span(a)| with every row in the kernel).
    solve      w a == b, or b outside span(a); the witness convention: -w is
               the least element of -w + kernel (kernel by brute force).
    lcoset     lmin and rmin == the least elements (x, digits in set order,
               phase) of L g and g L, the cosets enumerated with exact
               monomials.
  Records too large to enumerate (span above --cap) are counted, not checked,
  and the sample is topped up with further records until 10% of the kind has
  been checked by enumeration.
  group law      every sets, mul, conj, split and apply record (and the set
                 order (15), regenerated here), by exact monomial matrices:
                 g |z> = w_P^{E(z)} |z XOR x>, products by composition,
                 decoding by Moebius inversion.

  python3.11 -B -I verify_m2_fixtures.py [--json PATH] [--frac 0.1] [--cap N]
                                         [--dump PATH]
--dump writes the canonical text dump of every record that check_m2_header.c
prints from the C header, so the two files can be compared with cmp.
"""

import argparse
import itertools
import json
import math
import os
import sys
import time

# numpy's BLAS on one thread, whichever library provides it, unless the caller says otherwise.
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    if _name not in os.environ:
        os.environ[_name] = "1"

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_JSON = os.path.join(HERE, "fixtures", "limdd_gen_m2_fixtures.json")


# ---------------------------------------------------------------------------
# enumeration over Z_N^w (codes: column 0 most significant = lexicographic order)
# ---------------------------------------------------------------------------

def enc(V, N):
    V = np.asarray(V, dtype=np.int64)
    c = np.zeros(V.shape[0], dtype=np.int64)
    for j in range(V.shape[1]):
        c = c * N + V[:, j]
    return c


def dec(codes, N, w):
    V = np.zeros((len(codes), w), dtype=np.uint8)
    c = np.array(codes, dtype=np.int64)
    for j in range(w - 1, -1, -1):
        V[:, j] = c % N
        c = c // N
    return V


def gen_order(g, N):
    t = N
    for v in g:
        t = math.gcd(t, int(v) % N)
    return N // t


def span_codes(gens, N, w, cap):
    """Sorted codes of the Z_N-span of gens, or None above cap elements; the
    sums sum_i t_i g_i, 0 <= t_i < order(g_i), one generator at a time, in
    chunks so that memory stays near cap."""
    S = np.zeros(1, dtype=np.int64)
    for g in gens:
        g = [int(v) % N for v in g]
        o = gen_order(g, N)
        if o == 1:
            continue
        V = dec(S, N, w)
        mult = ((np.arange(o, dtype=np.int64)[:, None] * np.array(g, dtype=np.int64)[None, :]) % N).astype(np.uint8)
        parts, tot = [], 0
        step = max(1, (1 << 20) // o)
        for i in range(0, len(V), step):
            T = (V[i:i + step, None, :] + mult[None, :, :]) % N
            u = np.unique(enc(T.reshape(-1, w), N))
            parts.append(u)
            tot += len(u)
            if tot > 4 * cap:
                parts = [np.unique(np.concatenate(parts))]
                tot = len(parts[0])
                if tot > cap:
                    return None
        S = np.unique(np.concatenate(parts))
        if len(S) > cap:
            return None
    return S


def lexmin_coset(x, S, N, w):
    V = (dec(S, N, w).astype(np.int64) + np.array(x, dtype=np.int64)[None, :]) % N
    return [int(v) for v in dec(np.array([enc(V, N).min()]), N, w)[0]]


def matmul(c, A, N, w):
    return [sum(int(ci) * int(a[j]) for ci, a in zip(c, A)) % N for j in range(w)]


def lead(r):
    for j, v in enumerate(r):
        if v:
            return j
    return -1


def shape_ok(H, N, w):
    """The shape of a Howell form (the Howell property is checked by enumeration)."""
    if N == 1:
        return not H
    piv = []
    for r in H:
        if len(r) != w or any(not 0 <= v < N for v in r):
            return False
        c = lead(r)
        if c < 0 or N % r[c]:
            return False
        piv.append(c)
    if any(b <= a for a, b in zip(piv, piv[1:])):
        return False
    return all(0 <= H[j][piv[i]] < H[i][piv[i]] for i in range(len(H)) for j in range(i))


def howell_property(H, S, N, w, cap):
    V = dec(S, N, w)
    for c in range(w + 1):
        want = S[(V[:, :c] == 0).all(axis=1)]
        got = span_codes([h for h in H if lead(h) >= c], N, w, cap)
        if got is None or not np.array_equal(want, got):
            return False
    return True


def prod_size(H, N):
    s = 1
    for r in H:
        s *= N // r[lead(r)]
    return s


# ---------------------------------------------------------------------------
# exact monomials for the label group
# ---------------------------------------------------------------------------

def order15(m, k):
    """Order (15) on m qubits: every set of 1 to min(k+1, m) qubits, larger sets
    first and, within one size, the sorted tuples in increasing order; each set as
    a mask over basis-index bits (qubit 0 the most significant)."""
    masks = []
    for size in range(min(k + 1, m), 0, -1):
        for qubits in itertools.combinations(range(m), size):
            masks.append(sum(1 << (m - 1 - j) for j in qubits))
    return masks


def f_d(d, masks, y):
    return sum(dj for dj, mk in zip(d, masks) if (y & mk) == mk)


def mono(e, m, k, q, P):
    """[x, d.., p] -> (x, E) with g |z> = w_P^{E[z]} |z XOR x>."""
    masks = order15(m, k)
    M = len(masks)
    x, d, p = e[0], e[1:1 + M], e[1 + M]
    s = P // q
    return x, [(p + s * f_d(d, masks, z ^ x)) % P for z in range(1 << m)]


def mcompose(g, h, P):
    """(g h): h first."""
    xg, Eg = g
    xh, Eh = h
    return xg ^ xh, [(Eh[z] + Eg[z ^ xh]) % P for z in range(len(Eh))]


def minv(g, P):
    x, E = g
    return x, [(-E[z ^ x]) % P for z in range(len(E))]


def mdecode(g, m, k, q, P):
    """(x, E) -> [x, d.., p], or None unless g is w_P^p D(d) X^x for some d on
    the sets of arity <= k+1."""
    x, E = g
    s = P // q
    p = E[x]
    f = []
    for t in range(1 << m):
        v = (E[t ^ x] - p) % P
        if v % s:
            return None
        f.append((v // s) % q)
    d = {}
    for a in range(1, 1 << m):
        tot, b = 0, a
        while True:
            tot += f[b] * (-1 if (bin(a).count("1") - bin(b).count("1")) % 2 else 1)
            if b == 0:
                break
            b = (b - 1) & a
        d[a] = tot % q
    masks = order15(m, k)
    if any(d[a] for a in d if a not in masks):
        return None
    return [x] + [d[mk] for mk in masks] + [p]


def lkey(e):
    return tuple(e)          # x, then the digits in set order, then the phase


# ---------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------

class Tally:
    def __init__(self):
        self.n, self.bad, self.skip, self.first = {}, {}, {}, {}

    def check(self, key, ok, info):
        self.n[key] = self.n.get(key, 0) + 1
        if not ok:
            self.bad[key] = self.bad.get(key, 0) + 1
            self.first.setdefault(key, info)

    def skipped(self, key):
        self.skip[key] = self.skip.get(key, 0) + 1


def v_module(r, T, cap, mods):
    N, w, gens, H = r["N"], r["ncols"], r["gens"], r["howell"]
    S = span_codes(gens, N, w, cap)
    SH = span_codes(H, N, w, cap)
    if S is None or SH is None:
        return False
    ok = shape_ok(H, N, w) and np.array_equal(S, SH) and r["size"] == len(S) == prod_size(H, N)
    ok = ok and howell_property(H, S, N, w, cap)
    T.check("module", ok, r)
    return True


def v_coset(r, T, cap, mods):
    N, w, H = r["N"], r["ncols"], r["howell"]
    S = span_codes(H, N, w, cap)
    parent = mods[r["module"]]
    SP = span_codes(parent["gens"], N, w, cap)
    if S is None or SP is None:
        return False
    ok = shape_ok(H, N, w) and np.array_equal(S, SP) and parent["howell"] == H
    ok = ok and r["min"] == lexmin_coset(r["x"], S, N, w)
    T.check("coset", ok, r)
    return True


def v_sumcap(r, T, cap, mods):
    N, w, A, B = r["N"], r["ncols"], r["a"], r["b"]
    SA, SB, SS = span_codes(A, N, w, cap), span_codes(B, N, w, cap), span_codes(A + B, N, w, cap)
    Ssum, Scap = span_codes(r["sum"], N, w, cap), span_codes(r["cap"], N, w, cap)
    if any(x is None for x in (SA, SB, SS, Ssum, Scap)):
        return False
    ok = shape_ok(r["sum"], N, w) and shape_ok(r["cap"], N, w)
    ok = ok and np.array_equal(Ssum, SS) and np.array_equal(Scap, np.intersect1d(SA, SB))
    ok = ok and r["sum_size"] == len(SS) and r["cap_size"] == len(Scap)
    ok = ok and howell_property(r["sum"], SS, N, w, cap) and howell_property(r["cap"], Scap, N, w, cap)
    T.check("sumcap", ok, r)
    return True


def brute_kernel(A, N, w, cap):
    s = len(A)
    if N ** s > cap:
        return None
    C = dec(np.arange(N ** s, dtype=np.int64), N, s).astype(np.int64)
    prod = (C @ np.array(A, dtype=np.int64)) % N
    return np.unique(enc(C[(prod == 0).all(axis=1)], N))


def v_kernel(r, T, cap, mods):
    N, w, A, K = r["N"], r["ncols"], r["a"], r["ker"]
    s = len(A)
    SK = span_codes(K, N, s, cap)
    if SK is None:
        return False
    ok = shape_ok(K, N, s) and all(not any(matmul(k, A, N, w)) for k in K)
    ok = ok and r["ker_size"] == len(SK) == prod_size(K, N) and howell_property(K, SK, N, s, cap)
    B = brute_kernel(A, N, w, cap)
    if B is not None:
        ok = ok and np.array_equal(B, SK)
    else:
        SA = span_codes(A, N, w, cap)
        if SA is None:
            return False
        ok = ok and len(SK) * len(SA) == N ** s
    T.check("kernel", ok, r)
    return True


def v_solve(r, T, cap, mods):
    N, w, A, b, wit = r["N"], r["ncols"], r["a"], r["b"], r["w"]
    s = len(A)
    SA = span_codes(A, N, w, cap)
    if SA is None:
        return False
    inspan = bool(np.isin(enc(np.array([b]), N), SA)[0])
    if wit is None:
        ok = not inspan
    else:
        ok = inspan and len(wit) == s and matmul(wit, A, N, w) == [v % N for v in b]
        if s:
            K = brute_kernel(A, N, w, cap)
            if K is None:
                return False
            negw = [(-v) % N for v in wit]
            ok = ok and lexmin_coset(negw, K, N, s) == negw
    T.check("solve", ok, r)
    return True


def v_lcoset(r, T, cap, mods):
    m, k, q, X, P, L, g = r["m"], r["k"], r["q"], r["X"], r["P"], r["L"], r["g"]
    M = len(order15(m, k))
    if P != (2 * q if X else q) or len(g) != M + 2 or (not X and g[0] != 0):
        T.check("lcoset", False, r)
        return True
    SL = span_codes(L, q, M + 1, min(cap, 1 << 14))
    if SL is None:
        return False
    ok = shape_ok(L, q, M + 1) and howell_property(L, SL, q, M + 1, cap)
    gm = mono(g, m, k, q, P)
    s = P // q
    best = {"l": None, "r": None}
    for row in dec(SL, q, M + 1):
        l = [0] + [int(v) for v in row[:M]] + [(s * int(row[M])) % P]
        lm = mono(l, m, k, q, P)
        for side, prod in (("l", mcompose(lm, gm, P)), ("r", mcompose(gm, lm, P))):
            e = mdecode(prod, m, k, q, P)
            if e is None:
                ok = False
                continue
            if best[side] is None or lkey(e) < lkey(best[side]):
                best[side] = e
    ok = ok and best["l"] == r["lmin"] and best["r"] == r["rmin"]
    T.check("lcoset", ok, r)
    return True


VERIFIERS = {"module": v_module, "coset": v_coset, "sumcap": v_sumcap, "kernel": v_kernel,
             "solve": v_solve, "lcoset": v_lcoset}


def verify_group(data, T):
    sets = {(r["m"], r["k"]): r for r in data["sets"]}
    for (m, k), r in sorted(sets.items()):
        masks = order15(m, k)
        idx = [255] * (1 << m)
        for j, mk in enumerate(masks):
            idx[mk] = j
        ok = (r["mask"] == masks and r["M"] == len(masks) and r["index"] == idx
              and r["arity"] == [bin(mk).count("1") for mk in masks]
              and r["ntop"] == sum(1 for mk in masks if bin(mk).count("1") == k + 1))
        T.check("sets", ok, r)
    for r in data["mul"]:
        m, k, q, P = r["m"], r["k"], r["q"], r["P"]
        a, b = mono(r["a"], m, k, q, P), mono(r["b"], m, k, q, P)
        ok = P == (2 * q if r["X"] else q)
        ok = ok and mdecode(mcompose(a, b, P), m, k, q, P) == r["ab"]
        ok = ok and mdecode(minv(a, P), m, k, q, P) == r["ainv"]
        T.check("mul", ok, r)
    for r in data["conj"]:
        m, k, q = r["m"], r["k"], r["q"]
        M = len(order15(m, k))
        Xr = (r["r"], [0] * (1 << m))
        D = mono([0] + r["d"] + [0], m, k, q, q)
        c = mdecode(mcompose(mcompose(Xr, D, q), Xr, q), m, k, q, q)
        T.check("conj", c == [0] + r["psi"] + [r["phi"]] and len(r["d"]) == M, r)
    for r in data["split"]:
        m, k, q, P = r["m"], r["k"], r["q"], r["P"]
        gx, gE = mono(r["g"], m, k, q, P)
        Ax, AE = mono(r["A"], m - 1, k, q, P)
        tx, tE = mono(r["gt"], m - 1, k, q, P)
        h = 1 << (m - 1)
        ok = tx == 0 and gx == ((r["xtop"] << (m - 1)) | Ax)
        for b in (0, 1):
            for z in range(h):
                ph = AE[z] + (tE[z ^ Ax] if b ^ r["xtop"] else 0)
                ok = ok and gE[(b << (m - 1)) | z] == ph % P
        T.check("split", ok, r)
    for r in data["apply"]:
        m, k, q, P = r["m"], r["k"], r["q"], r["P"]
        x, E = mono(r["g"], m, k, q, P)
        T.check("apply", r["target"] == r["y"] ^ x and r["phase"] == E[r["y"]], r)


# ---------------------------------------------------------------------------
# canonical dump (the same text check_m2_header.c prints from the header)
# ---------------------------------------------------------------------------

def dump(data, path):
    def arr(v):
        return " :" + "".join(" %d" % x for x in v)

    def fl(rows):
        return [x for r in rows for x in r]
    L = []
    for r in data["sets"]:
        L.append("sets %d %d %d %d" % (r["m"], r["k"], r["M"], r["ntop"]) + arr(r["mask"]) + arr(r["arity"])
                 + arr(r["index"]))
    for r in data["module"]:
        L.append("module %s %d %d %d %d %d" % (r["tag"], r["N"], r["ncols"], len(r["gens"]), len(r["howell"]),
                                              r["size"]) + arr(fl(r["gens"])) + arr(fl(r["howell"])))
    for r in data["sumcap"]:
        L.append("sumcap %s %d %d %d %d %d %d %d %d" % (r["tag"], r["N"], r["ncols"], len(r["a"]), len(r["b"]),
                                                       len(r["sum"]), len(r["cap"]), r["sum_size"], r["cap_size"])
                 + arr(fl(r["a"])) + arr(fl(r["b"])) + arr(fl(r["sum"])) + arr(fl(r["cap"])))
    for r in data["kernel"]:
        L.append("kernel %s %d %d %d %d %d" % (r["tag"], r["N"], r["ncols"], len(r["a"]), len(r["ker"]),
                                              r["ker_size"]) + arr(fl(r["a"])) + arr(fl(r["ker"])))
    for r in data["solve"]:
        L.append("solve %s %d %d %d %d" % (r["tag"], r["N"], r["ncols"], len(r["a"]), int(r["w"] is not None))
                 + arr(fl(r["a"])) + arr(r["b"]) + arr(r["w"] or []))
    for r in data["coset"]:
        L.append("coset %s %d %d %d %d" % (r["tag"], r["N"], r["ncols"], len(r["howell"]), r["module"])
                 + arr(fl(r["howell"])) + arr(r["x"]) + arr(r["min"]))
    for r in data["lcoset"]:
        L.append("lcoset %s %d %d %d %d %d %d" % (r["tag"], r["m"], r["k"], r["q"], r["X"], r["P"], len(r["L"]))
                 + arr(fl(r["L"])) + arr(r["g"]) + arr(r["lmin"]) + arr(r["rmin"]))
    for r in data["mul"]:
        L.append("mul %d %d %d %d %d" % (r["m"], r["k"], r["q"], r["X"], r["P"]) + arr(r["a"]) + arr(r["b"])
                 + arr(r["ab"]) + arr(r["ainv"]))
    for r in data["conj"]:
        L.append("conj %d %d %d %d %d" % (r["m"], r["k"], r["q"], r["r"], r["phi"]) + arr(r["d"]) + arr(r["psi"]))
    for r in data["split"]:
        L.append("split %d %d %d %d %d %d" % (r["m"], r["k"], r["q"], r["X"], r["P"], r["xtop"]) + arr(r["g"])
                 + arr(r["A"]) + arr(r["gt"]))
    for r in data["apply"]:
        L.append("apply %d %d %d %d %d %d %d %d" % (r["m"], r["k"], r["q"], r["X"], r["P"], r["y"], r["target"],
                                                     r["phase"]) + arr(r["g"]))
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--json", default=DEFAULT_JSON)
    ap.add_argument("--frac", type=float, default=0.10)
    ap.add_argument("--cap", type=int, default=1 << 20, help="enumerate spans up to this size")
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--dump", default=None)
    args = ap.parse_args()
    t0 = time.time()
    with open(args.json) as f:
        data = json.load(f)
    print("fixtures %s: ref sha256 %s, seed %d" % (args.json, data["meta"]["ref_sha256"], data["meta"]["seed"]))
    if args.dump:
        dump(data, args.dump)
        print("dumped %s" % args.dump)
    T = Tally()
    rng = np.random.default_rng(args.seed)
    for kind, fn in VERIFIERS.items():
        recs = data[kind]
        want = math.ceil(args.frac * len(recs))
        order = [int(i) for i in rng.permutation(len(recs))]
        done = big = 0
        first_sample_big = 0
        for pos, i in enumerate(order):
            if done >= want:
                break
            if fn(recs[i], T, args.cap, data["module"]):
                done += 1
            else:
                big += 1
                if pos < want:
                    first_sample_big += 1
        print("  %-7s %5d records: %4d checked by enumeration (%.1f%%), %d mismatches; %d drawn too large to "
              "enumerate (%d of them in the first %d draws), replaced"
              % (kind, len(recs), done, 100.0 * done / max(1, len(recs)), T.bad.get(kind, 0), big,
                 first_sample_big, want))
    verify_group(data, T)
    for kind in ("sets", "mul", "conj", "split", "apply"):
        print("  %-7s %5d records: all checked by exact monomials, %d mismatches"
              % (kind, T.n.get(kind, 0), T.bad.get(kind, 0)))
    for k, info in sorted(T.first.items()):
        print("FIRST MISMATCH %s: %s" % (k, json.dumps(info)[:600]))
    ok = not T.bad
    print("VERIFY %s  [%.1fs]" % ("PASS" if ok else "FAIL", time.time() - t0))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
