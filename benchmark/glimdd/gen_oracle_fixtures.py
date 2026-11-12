#!/usr/bin/env python3
"""
gen_oracle_fixtures.py: fixtures for test/test_limdd_gen_oracle.c.

test/limdd_gen_oracle.h (C) and glimdd_ref.py (Python, the M0 brute-force
reference script of the note glimdd-fully-reduced.tex) are two brute forces
written independently: the C side multiplies exact monomial exponent tables
and enumerates the group with an odometer, the Python side multiplies float
matrices with numpy. This script runs glimdd_ref.py on small cases and writes
what it finds to test/limdd_gen_oracle_fixtures.txt; test_limdd_gen_oracle
recomputes every record with the C oracle and must agree.

glimdd_ref.py is not in this repository; --ref names it (default: the M0
snapshot in the session archive) and the output records its SHA-256. It needs
numpy, which on the development machine only python3.11 has:

    python3.11 benchmark/glimdd/gen_oracle_fixtures.py [--ref PATH] [--out PATH] [--seed S]

Conventions are glimdd_ref.py's and the note's: the top qubit is qubit 0 and
the most significant bit of a basis index and of an X-part; the sets of a
group are in the paper's order (15); a LIM is mu D(d) X^x.

Records, one per line ('#' starts a comment). A LIM is "x d_0 .. d_{M-1} re im",
its group part and its scalar; a vector of N entries is "re im" N times; X,
flags and bits are 0 or 1. Inputs are printed with %.17g, so the C side
starts from the same doubles; expected outputs with 10 digits, compared with a
tolerance (see fout). Digests are unsigned 64-bit, defined in lgo_set_digest.

  group  m k q X  M nD size order nfree  mask_0 .. mask_{M-1}
         order = |<G>| by closure, 0 if not computed; nfree = |D_{k-1}|, -1 if not
  mul    m k q X  a b  ab ainv
  apply  m k q X  a v  av
  stab   m k q X  v  count digest nlist  (x d_0 .. d_{M-1} p) * nlist
         p: the scalar's digit in Z_2q (with X) or Z_q (without), Lemma 1.2
  tbits  m k q X  v  T_0 .. T_{k+1}
  skip   m k q X  v  flag
  class  tag m k q X untwisted same  w0 w1 L1  count digest zc  min  nlist  LIM * nlist
         m is the children's qubit count; zc = |Z_C| with L1 as reference
  issue1 tag m k q X twisted samevec  w0 w1 La Lb  count min
  counts n k q X  s  quasi_0 .. quasi_{n-1}  stored_0 .. stored_{n-1}
  end    nrecords
"""

import argparse
import hashlib
import importlib.util
import os
import sys
import zlib

DEFAULT_REF = os.path.expanduser(
    "~/Documents/wip/q-sylvan-session-archive/2026-11-04/glimdd/m0/glimdd_ref.py")
HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.normpath(os.path.join(HERE, "..", "..", "test", "limdd_gen_oracle_fixtures.txt"))

M64 = (1 << 64) - 1
LIST_MAX = 24          # list a set when it has at most this many elements


def load_ref(path):
    spec = importlib.util.spec_from_file_location("glimdd_ref", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def mix64(z):
    z = (z + 0x9E3779B97F4A7C15) & M64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
    return z ^ (z >> 31)


def fin(x):
    return "%.17g" % float(x)


def fout(x):
    """Expected outputs. Rounding noise in numpy (about 1e-16, and not the
    same from run to run) must not reach the file, so that a regeneration
    reproduces it: values below 1e-11 are 0, the rest have 10 digits, far
    inside the C side's tolerances."""
    x = float(x)
    return "0" if abs(x) < 1e-11 else "%.10g" % x


def snap(z, scale):
    """A computed input, rounded before anything is computed from it. numpy's
    array arithmetic moves its last bit from run to run, so it is cut to 11
    significant digits, and parts below 1e-11 scale become 0. Both sides then
    read the same doubles; the change, about 1e-11, is far inside the
    tolerance 1e-9 that decides stabilisers, equivalence and skips."""
    def r(x):
        x = float(x)
        return 0.0 if abs(x) < 1e-11 * scale else float("%.11g" % x)
    z = complex(z)
    return complex(r(z.real), r(z.imag))


def snap_vec(np, v):
    scale = max(abs(complex(z)) for z in v)
    return np.array([snap(z, scale) for z in v], dtype=complex)


def snap_lim(G, lim):
    x, d, mu = G.decode1(lim)
    return G.lim(snap(mu, abs(mu)), d, x)


class Out:
    def __init__(self, R):
        self.R = R
        self.lines = []
        self.n = 0

    def comment(self, s=""):
        self.lines.append(("# " + s).rstrip())

    def rec(self, *fields):
        self.lines.append(" ".join(str(f) for f in fields))
        self.n += 1

    # -- formatting --------------------------------------------------------
    @staticmethod
    def vec(v, out=False):
        f = fout if out else fin
        return " ".join("%s %s" % (f(complex(z).real), f(complex(z).imag)) for z in v)

    @staticmethod
    def lim(x, d, mu, out=False):
        f = fout if out else fin
        mu = complex(mu)
        return " ".join([str(int(x))] + [str(int(t)) for t in d] + [f(mu.real), f(mu.imag)])

    def mono(self, G, lim, out=False):
        t = G.decode1(lim)
        assert t is not None, "label not in C* G"
        return self.lim(*t, out=out)

    @staticmethod
    def grp(G):
        return "%d %d %d %d" % (G.m, G.k, G.q, int(G.X))


def digest(R, G, S, phase):
    P = 2 * G.q if G.X else G.q
    h = 0
    for x, d, mu in S.elements():
        z = G.gk(x, d)
        if phase:
            p = R.root_index(mu, P)
            z = (z * P + (P if p is None else p)) & M64
        h = (h + mix64(z)) & M64
    return h


def sorted_elems(R, S):
    return sorted(S.elements(), key=lambda e: R.okey(*e))


# ---------------------------------------------------------------------------
# sections
# ---------------------------------------------------------------------------

def sec_groups(R, O, rng):
    O.comment("group: sets in order (15), sizes, |<G>| by glimdd_ref.closure, |D_{k-1}|")
    for m in (1, 2, 3, 4):
        for k in range(0, m + 1):
            for q in (1, 2, 3, 4, 8):
                for X in (False, True):
                    G = R.Grp.get(m, k, q, X)
                    if G.qpow is None:
                        continue
                    pred = q ** G.M * ((q * 2 ** m) if (X and q >= 2) else (2 ** m if X else 1))
                    order = 0
                    if pred <= 4096:
                        gens = [(0, [int(j == i) % q for j in range(G.M)], 1.0) for i in range(G.M)]
                        if X:
                            gens += [(G.bit(i), [0] * G.M, 1.0) for i in range(m)]
                        order = len(R.closure(G, gens))
                        assert order == pred, (m, k, q, X, order, pred)
                    nfree = -1
                    if G.nD * q <= (1 << 16):
                        nfree = len(R.free_factor(G))
                    O.rec("group", O.grp(G), G.M, G.nD, G.size, order, nfree,
                          " ".join(str(int(a)) for a in G.amask))


def rand_group(R, rng, ms, ks, qs):
    m = int(ms[rng.integers(len(ms))])
    k = int(ks[rng.integers(len(ks))])
    q = int(qs[rng.integers(len(qs))])
    X = bool(rng.integers(2))
    return R.Grp.get(m, min(k, m), q, X)


def sec_mul(R, O, rng):
    O.comment("mul: products and inverses of random LIMs, by float monomial matrices and decode")
    for i in range(48):
        if i < 6:
            G = R.Grp.get(5, int(rng.integers(0, 5)), int((2, 3, 4)[i % 3]), bool(i % 2))
        else:
            G = rand_group(R, rng, (1, 2, 3, 4), (0, 1, 2, 3), (1, 2, 3, 4, 6, 8, 9))
        a, b = R.rand_lim(rng, G), R.rand_lim(rng, G)
        O.rec("mul", O.grp(G), O.mono(G, a), O.mono(G, b),
              O.mono(G, R.mono_mul(a, b), out=True), O.mono(G, R.mono_inv(a), out=True))
    O.comment("apply: a LIM on a dense vector")
    for i in range(24):
        G = rand_group(R, rng, (1, 2, 3, 4), (0, 1, 2), (1, 2, 3, 4, 8))
        a = R.rand_lim(rng, G)
        v = snap_vec(R.np, R.rand_state(rng, G.m, G.q)[0])
        O.rec("apply", O.grp(G), O.mono(G, a), O.vec(v), O.vec(R.mono_apply(a, v), out=True))


def stab_record(R, O, G, v):
    S = R.stab_lim(G, v)
    P = 2 * G.q if G.X else G.q
    els = sorted_elems(R, S)
    items = []
    if len(els) <= LIST_MAX:
        for x, d, mu in els:
            p = R.root_index(mu, P)
            assert p is not None, "Lemma 1.2: a stabiliser scalar outside Phi_G"
            items.append("%d %s %d" % (x, " ".join(str(int(t)) for t in d), p))
    O.rec("stab", O.grp(G), O.vec(v), len(S), digest(R, G, S, True), len(items), " ".join(items))


def sec_stab(R, O, rng):
    O.comment("stab: Stab_LIM(v) (Def. 1.1); the Lemma 1.2 exhibits first")
    np = R.np
    stab_record(R, O, R.Grp.get(1, 0, 1, True), np.array([1, -1], complex))            # {I, -X}
    stab_record(R, O, R.Grp.get(1, 0, 2, True), np.array([1, 1j], complex))            # {I, -iZX}
    stab_record(R, O, R.Grp.get(1, 0, 4, True), np.array([1, R.omega(8)], complex))     # {I, w8^7 S X}
    stab_record(R, O, R.Grp.get(1, 0, 2, False), np.array([0, 1], complex))            # {I, -Z}
    stab_record(R, O, R.Grp.get(2, 1, 2, False), np.array([0, 1, 1, 1], complex))      # {I, -Z Z CZ}
    kinds = ("basis", "plus", "rootphase", "product", "smallint", "sparse", "biased", "eig")
    i = 0
    for m in (1, 2, 3):
        for k in (0, 1, 2):
            if k > m:
                continue
            for q in (1, 2, 3, 4, 8):
                for X in (False, True):
                    G = R.Grp.get(m, k, q, X)
                    if G.size > 20000:
                        continue
                    kind = kinds[i % len(kinds)]
                    i += 1
                    if kind == "eig":
                        v = R.eig_children(rng, G)[0]
                    else:
                        v, _ = R.rand_state(rng, m, q, kind)
                    stab_record(R, O, G, snap_vec(np, v))
    for k, q, X in ((0, 2, True), (0, 1, True), (1, 2, False), (0, 4, False)):
        G = R.Grp.get(4, k, q, X)
        v, _ = R.rand_state(rng, 4, q, ("product", "rootphase", "basis", "smallint")[i % 4])
        i += 1
        stab_record(R, O, G, snap_vec(np, v))


def sec_tbits(R, O, rng):
    O.comment("tbits: Def. 9.8 from Stab_LIM; first Lemma 9.2's node, children |0>+2|1> and |0>")
    np = R.np
    for q in (2, 4):
        Gc = R.Grp.get(1, 1, q, False)
        Gn = R.Grp.get(2, 1, q, False)
        v = R.node_vec(np.array([1, 2], complex), np.array([1, 0], complex), Gc.lim())
        O.rec("tbits", O.grp(Gn), O.vec(v), " ".join(str(int(b)) for b in R.tbits(Gn, v)))
    for m, k, q, X in ((1, 0, 2, True), (1, 1, 2, False), (1, 1, 4, True), (2, 0, 4, True),
                       (2, 1, 2, True), (2, 2, 2, False), (2, 1, 3, False), (1, 0, 8, False)):
        Gc = R.Grp.get(m, k, q, X)
        Gn = R.Grp.get(m + 1, k, q, X)
        for _ in range(2):
            v0, v1, L1, _, _ = R.make_instance(rng, Gc)
            v = snap_vec(R.np, R.node_vec(v0, v1, L1))
            O.rec("tbits", O.grp(Gn), O.vec(v), " ".join(str(int(b)) for b in R.tbits(Gn, v)))


def sec_skip(R, O, rng):
    O.comment("skip: brute-force skippability (some h gives h s two equal halves)")
    i = 0
    for mc in (0, 1, 2):
        for k in (0, 1, 2):
            if k > mc + 1:
                continue
            for q in (1, 2, 3, 4, 8):
                for X in (False, True):
                    Gn = R.Grp.get(mc + 1, k, q, X)
                    if Gn.size > 50000 or (mc == 2 and (i % 2)):
                        i += 1
                        continue
                    Gc = R.Grp.get(mc, k, q, X)
                    mode = i % 4
                    i += 1
                    w, _ = R.rand_state(rng, mc, q) if mc > 0 else (R.np.array([R.rand_amp(rng)]), None)
                    if mode == 0:
                        s = R.mono_apply(R.rand_lim(rng, Gn), R.lift(w))
                    elif mode == 1:
                        Sw = R.stab_lim(Gc, w).elements()
                        Fe = R.free_factor(Gc).elements()
                        f = Fe[rng.integers(len(Fe))]
                        t = Sw[rng.integers(len(Sw))]
                        s = R.node_vec(w, w, R.mono_mul(R.lim_of(Gc, f), R.lim_of(Gc, t)))
                    elif mode == 2:
                        s = R.node_vec(w, w, R.rand_lim(rng, Gc))
                    else:
                        s, _ = R.rand_state(rng, mc + 1, q)
                    s = snap_vec(R.np, s)
                    O.rec("skip", O.grp(Gn), O.vec(s), int(R.skippable(Gn, s)))


def class_record(R, O, tag, Gc, v0, v1, L1, untwisted, same):
    Gn = R.Grp.get(Gc.m + 1, Gc.k, Gc.q, Gc.X)
    T = R.true_class(Gn, Gc, v0, v1, L1, untwisted_only=untwisted)
    assert T.contains_lim(L1)
    zc = len(R.scalar_group(T, L1))
    els = sorted_elems(R, T)
    items = [O.lim(*e, out=True) for e in els] if len(els) <= LIST_MAX else []
    O.rec("class", tag, O.grp(Gc), int(untwisted), int(same), O.vec(v0), O.vec(v1), O.mono(Gc, L1),
          len(T), digest(R, Gc, T, False), zc, O.lim(*els[0], out=True), len(items), " ".join(items))


def sec_class(R, O, rng):
    O.comment("class: the brute-force R4 class (glimdd_ref.true_class), its minimum (Def. 1.7) and |Z_C|")
    np = R.np
    # Example 1.6(a) (exa:omega2q): G(1,2,X), the class is closed under w_4 = w_2q
    Gc = R.Grp.get(2, 1, 2, True)
    v0 = np.array([1.0, 0.0, 1.0, 0.0], dtype=complex)
    v1 = np.array([0.0, 1.0, 0.0, 1.0j])
    class_record(R, O, "omega2q_a", Gc, v0, v1, Gc.lim(1.0), False, False)
    # Example 1.6(c): L1 = w_4q X on a one-qubit w with stabiliser {I}: the two
    # cosets together are closed under w_2q, the untwisted one under w_q alone
    for q in (1, 2, 3, 4, 8):
        Gc = R.Grp.get(1, 0, q, True)
        w = np.array([1, 2], complex)
        L1 = Gc.lim(R.omega(4 * q), [0], 1)
        class_record(R, O, "omega2q_c", Gc, w, w, L1, False, True)
        class_record(R, O, "omega2q_c", Gc, w, w, L1, True, True)
    for m in (1, 2):
        for k in (0, 1, 2):
            if k > m:
                continue
            for q in (1, 2, 3, 4, 8):
                for X in (False, True):
                    Gc = R.Grp.get(m, k, q, X)
                    Gn = R.Grp.get(m + 1, k, q, X)
                    if Gn.size > 70000:
                        continue
                    for it in range(2 if m == 1 else 1):
                        if it % 2 == 1 or rng.random() < 0.3:
                            v0, v1 = R.eig_children(rng, Gc)
                            L1 = Gc.lim(1.0) if rng.random() < 0.5 else R.rand_lim(rng, Gc)
                            v0, v1, L1, same = R.canon_children(Gc, v0, v1, L1)
                        else:
                            v0, v1, L1, same, _ = R.make_instance(rng, Gc)
                        v0, L1 = snap_vec(np, v0), snap_lim(Gc, L1)
                        v1 = v0 if same else snap_vec(np, v1)
                        class_record(R, O, "rand", Gc, v0, v1, L1, False, same)
                        if X and same:
                            class_record(R, O, "rand", Gc, v0, v1, L1, True, same)


def sec_issue1(R, O, rng):
    O.comment("issue1: the rows of Example 1.4 (exa:prop14-fails): equal or equivalent nodes whose")
    O.comment("printed Prop. 14 classes are disjoint, while the brute-force class holds both labels")
    np = R.np
    c = 1.5 + 0.5j
    rows = []
    G = R.Grp.get(1, 0, 2, False)
    v = np.array([0, 1], complex)
    rows.append(("a", G, v, v, G.lim(-1.0), G.lim(1.0, [1]), False, True))
    G = R.Grp.get(1, 0, 2, True)
    v = np.array([1.0, 1.0j])
    rows.append(("b", G, v, v, G.lim(c, [1], 0), G.lim(-1j * c, [0], 1), True, True))
    G = R.Grp.get(1, 0, 1, True)
    rows.append(("c", G, np.array([1, 1], complex), np.array([1, -1], complex), G.lim(c), G.lim(-c), False, False))
    G = R.Grp.get(2, 1, 2, False)
    v = np.array([0j, 1, 1, 1])
    rows.append(("d", G, v, v, G.lim(1.0), G.lim(-1.0, [1, 1, 1]), False, True))
    rows.append(("d'", G, v, v, G.lim(1.0), G.lim(1.0, [1, 0, 0]), False, False))
    for tag, Gc, v0, v1, La, Lb, twisted, same_vec in rows:
        Gn = R.Grp.get(Gc.m + 1, Gc.k, Gc.q, Gc.X)
        S0, S1 = R.stab_lim(Gc, v0), R.stab_lim(Gc, v1)
        P0, P1 = R.stab_paper(Gc, S0), R.stab_paper(Gc, S1)
        Pa = R.prop14_class(Gc, P0, P1, La, twisted)
        Pb = R.prop14_class(Gc, P0, P1, Lb, twisted)
        Ta = R.true_class(Gn, Gc, v0, v1, La)
        Tb = R.true_class(Gn, Gc, v0, v1, Lb)
        Ca = R.prop14_class(Gc, S0, S1, La, twisted)
        va, vb = R.node_vec(v0, v1, La), R.node_vec(v0, v1, Lb)
        assert not Pa.intersects(Pb) and Ta == Tb and Ca == Ta
        assert Ta.contains_lim(La) and Ta.contains_lim(Lb)
        assert np.allclose(va, vb, atol=1e-12) == same_vec
        O.rec("issue1", tag, O.grp(Gc), int(twisted), int(same_vec), O.vec(v0), O.vec(v1),
              O.mono(Gc, La), O.mono(Gc, Lb), len(Ta), O.lim(*R.lset_min(Ta), out=True))


COUNT_GROUPS = {
    3: [(0, 1, False), (0, 2, True), (1, 2, False), (0, 4, True), (1, 2, True), (0, 8, False),
        (2, 2, True), (0, 3, True), (1, 4, False), (0, 1, True)],
    4: [(0, 2, True), (1, 2, False), (0, 4, True), (0, 1, False), (1, 2, True), (0, 3, False)],
}
COUNT_STATES = {
    3: ("basis0", "plus", "ghz", "W", "hyper_p2", "hyper_p3", "hyper_p4", "biased_p2", "css",
        "clifford+T", "D(2,8)|+>", "lift", "h*lift", "chirp", "sparse"),
    4: ("ghz", "W", "hyper_p2", "hyper_p4", "css", "clifford", "lift", "h*lift"),
}


def sec_counts(R, O, rng):
    O.comment("counts: quasi(i) and stored(i) of Prop. 11.1 by glimdd_ref.level_counts (brute force)")
    i = 0
    for n in (3, 4):
        states = R.counts_states(rng, n)
        seen = set()
        groups = COUNT_GROUPS[n]
        for name, s in states:
            if name not in COUNT_STATES[n] or name in seen:
                continue
            seen.add(name)
            for _ in range(2):
                k, q, X = groups[i % len(groups)]
                i += 1
                s = snap_vec(R.np, s)
                qu, st = R.level_counts((k, q, X), s, n)
                O.rec("counts", n, k, q, int(X), O.vec(s), " ".join(map(str, qu)), " ".join(map(str, st)))


SECTIONS = [
    ("groups", sec_groups),
    ("mul", sec_mul),
    ("stab", sec_stab),
    ("tbits", sec_tbits),
    ("skip", sec_skip),
    ("class", sec_class),
    ("issue1", sec_issue1),
    ("counts", sec_counts),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ref", default=DEFAULT_REF, help="path to glimdd_ref.py")
    ap.add_argument("--out", default=DEFAULT_OUT, help="fixture file to write")
    ap.add_argument("--seed", type=int, default=20261105)
    args = ap.parse_args()
    R = load_ref(args.ref)
    with open(args.ref, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    O = Out(R)
    O.comment("Fixtures for test/test_limdd_gen_oracle.c; do not edit by hand.")
    O.comment("Written by benchmark/glimdd/gen_oracle_fixtures.py --seed %d" % args.seed)
    O.comment("from glimdd_ref.py sha256 %s" % sha)
    O.comment("numpy %s, python %s" % (R.np.__version__, sys.version.split()[0]))
    O.comment("Formats: see the docstring of gen_oracle_fixtures.py.")
    for name, fn in SECTIONS:
        rng = R.np.random.default_rng([args.seed, zlib.crc32(name.encode())])
        before = O.n
        fn(R, O, rng)
        print("%-7s %4d records" % (name, O.n - before), file=sys.stderr)
    O.rec("end", O.n)
    with open(args.out, "w") as f:
        f.write("\n".join(O.lines) + "\n")
    print("wrote %d records to %s" % (O.n, args.out), file=sys.stderr)


if __name__ == "__main__":
    main()
