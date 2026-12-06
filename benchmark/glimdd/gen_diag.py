#!/usr/bin/env python3
"""Seeded instances and job files of the diagonal families of M7 (owner fam-diag; design_m7.md 3.1).
Stdlib only; run with python3 -I.

  gen_diag.py hyper --n N --k K --p P --seed S [--order random|identity] --out FILE
      A random k-hypergraph p-state (the paper's Definition 3): 1 to 2n hyperedges, the first of k
      vertices, the others of 1 to k, multiplicities 1 to p - 1, about one in seven repeating an
      earlier vertex set (E is a multiset); vertex v on qubit order[v], order a seeded random
      permutation (or the identity).
  gen_diag.py jobs-hyper --dir DIR --driver PATH [--grid proof]
      The instances of a grid into DIR/inst/ and its jobs into DIR/jobs.jsonl, for m7_run.py.
  gen_diag.py grid --n N --k K --p P --order rowmajor|random --seed S --out FILE
      The (K+1)-hyperisation of the N x N grid graph (the paper's |psi^N_{K+1,P}>, Theorem 6), as a hyper
      instance: (K+1) N^2 qubits, every hyperedge of K + 2 qubits with multiplicity 1, plus one line
      "super V Q..." per supernode V (its subnodes' qubits; predict_diag.py reads them for the proof's level
      d); row-major puts supernode r N + c's subnodes on consecutive qubits, random permutes all qubits.
  gen_diag.py iqp --n N --deg D --p P --seed S --out FILE
      A random IQP diagonal D (p. 7): 1 + N to 2N terms of 1 to D qubits, the first of D, multiplicities
      1 to P - 1 (the angles 2 pi M / P), about one in seven repeating an earlier set, in a random order.
  gen_diag.py jobs --family hyper|grid|biased|iqp|iqph|small --dir DIR --driver PATH --wave W [--results R]
      fam-diag's grids of design_m7.md 3.1 to 3.4 (DIR/inst/, DIR/jobs_<family>_w<W>.jsonl): wave W holds
      every setting's W-th n (ascending); a setting (everything but n) with a record that did not finish at
      a smaller n in R gets no job (the budget rule of design_m7.md 1.7). iqph is iqp's closing H layer;
      small is the end-to-end wave of all four families at small n (checked against glimdd_ref.py).

The instance format is the one fam_diag.c's hyper reads (lines n, p, edge M Q...); the lines family,
k, seed and order are for the reader and the predictor's notes.
"""
import argparse
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402


def hyper_edges(n, k, p, rng):
    """[(m, [vertices])] of a random k-hypergraph on vertices 0..n-1."""
    count = rng.randint(1, 2 * n)
    edges = []
    for c in range(count):
        if c > 0 and rng.random() < 1.0 / 7:
            vs = list(edges[rng.randrange(len(edges))][1])
        else:
            size = k if c == 0 else rng.randint(1, min(k, n))
            vs = rng.sample(range(n), size)
        m = rng.randint(1, p - 1) if p > 2 else 1
        edges.append((m, vs))
    return edges


def write_hyper(path, n, k, p, seed, order_kind):
    rng = random.Random("hyper/%d/%d/%d/%d" % (n, k, p, seed))
    edges = hyper_edges(n, k, p, rng)
    order = list(range(n))
    if order_kind == "random":
        rng.shuffle(order)
    recs = [("family", "hyper"), ("n", n), ("p", p), ("k", k), ("seed", seed), ("order",) + tuple(order)]
    for m, vs in edges:
        recs.append(("edge", m) + tuple(sorted(order[v] for v in vs)))
    m7_lib.write_instance(path, recs, ["m7 hyper instance: gen_diag.py hyper --n %d --k %d --p %d --seed %d --order %s"
                                       % (n, k, p, seed, order_kind)])


TABLES = ["--nodes=16", "--lim=16", "--body=16", "--stab=16", "--wgt=18", "--sylvan=16", "--cache=18"]


def jobs_hyper(a):
    """The infrastructure's proof grid (design_m7.md 4): small n, p = 2, exact weights at q in {1, 2, 4, 8}
    (1 is coprime to 2), and a float corner at q in {3, 6} under both merging rules."""
    inst_dir = os.path.join(a.dir, "inst")
    jobs = []

    def job(path, n, k, s, K, q, x, extra=(), merging=None, cap=120):
        g = "%d,%d%s" % (K, q, ",x" if x else "")
        jid = "hyper_n%d_k%d_s%d_g%s%s" % (n, k, s, g.replace(",", "_"), ("_" + merging) if merging else "")
        argv = [a.driver, "--family=hyper", "--group=" + g, "--instance=" + path, "--seed=%d" % s, "--param=k=%d" % k,
                "--param=p=2", "--tag=proof"] + TABLES + list(extra)
        if merging:
            argv.append("--merging=" + merging)
        meta = {"family": "hyper", "owner": "fam-diag", "instance": path, "params": {"k": k, "p": 2},
                "group": {"k": K, "q": q, "x": x}, "weights": "qisq2" if 8 % q == 0 else "complex",
                "merging": "exact" if 8 % q == 0 else (merging or "hybrid")}
        jobs.append({"id": jid, "kind": "driver", "argv": argv, "cap_s": cap, "meta": meta})

    for n in (4, 6, 8, 10, 12):
        for k in (2, 3, 4):
            for s in (0, 1):
                path = os.path.join(inst_dir, "hyper_n%d_k%d_p2_s%d.inst" % (n, k, s))
                write_hyper(path, n, k, 2, s, "random" if s == 0 or n > 4 else "identity")
                for K in range(max(0, k - 3), min(6, k) + 1):
                    for q in (1, 2, 4, 8):
                        for x in (False, True):
                            job(path, n, k, s, K, q, x)
    for n in (6, 8):
        path = os.path.join(inst_dir, "hyper_n%d_k3_p2_s0.inst" % n)
        for K in (1, 2):
            for q in (3, 6):
                for x in (False, True):
                    for merging in ("hybrid", "abs"):
                        job(path, n, 3, 0, K, q, x, merging=merging)
    os.makedirs(a.dir, exist_ok=True)
    with open(os.path.join(a.dir, "jobs.jsonl"), "w") as f:
        for j in jobs:
            f.write(json.dumps(j, sort_keys=True) + "\n")
    print("%d jobs, instances in %s" % (len(jobs), inst_dir))


# --- fam-diag's grids (design_m7.md 3.1 to 3.4) ------------------------------------------------------------------

def grid_hypergraph(gn, gk):
    """(supernodes, edges) of the (gk+1)-hyperisation of the gn x gn grid: supernode v = r gn + c has subnodes
    (v, 0..gk); every grid edge {v, w} gives {v_1..v_{gk+1}, w_i} and {v_i, w_1..w_{gk+1}} for each i."""
    h = gk + 1
    sup = [[(v, j) for j in range(h)] for v in range(gn * gn)]
    edges = []
    for r in range(gn):
        for c in range(gn):
            v = r * gn + c
            for w in ([v + 1] if c + 1 < gn else []) + ([v + gn] if r + 1 < gn else []):
                for i in range(h):
                    edges.append(sup[v] + [(w, i)])
                    edges.append([(v, i)] + sup[w])
    return sup, edges


def write_grid(path, gn, gk, p, order_kind, seed):
    if gk < 1:
        raise SystemExit("grid: k >= 1 (at k = 0 the hyperisation G^1 repeats every edge)")
    sup, edges = grid_hypergraph(gn, gk)
    nq = gn * gn * (gk + 1)
    qubit = {}
    for v, subs in enumerate(sup):
        for j, sv in enumerate(subs):
            qubit[sv] = v * (gk + 1) + j
    if order_kind == "random":
        perm = list(range(nq))
        random.Random("grid/%d/%d/%d" % (gn, gk, seed)).shuffle(perm)
        qubit = {sv: perm[x] for sv, x in qubit.items()}
    recs = [("family", "grid"), ("n", nq), ("p", p), ("gridn", gn), ("gridk", gk), ("seed", seed), ("orderkind", order_kind)]
    for v, subs in enumerate(sup):
        recs.append(("super", v) + tuple(qubit[sv] for sv in subs))
    for e in edges:
        recs.append(("edge", 1) + tuple(sorted(qubit[sv] for sv in e)))
    m7_lib.write_instance(path, recs, ["m7 grid instance: gen_diag.py grid --n %d --k %d --p %d --order %s --seed %d"
                                       % (gn, gk, p, order_kind, seed)])


def write_iqp(path, n, deg, p, seed):
    rng = random.Random("iqp/%d/%d/%d/%d" % (n, deg, p, seed))
    count = n + rng.randint(1, n)
    edges = []
    for c in range(count):
        if c > 0 and rng.random() < 1.0 / 7:
            vs = list(edges[rng.randrange(len(edges))][1])
        else:
            vs = rng.sample(range(n), deg if c == 0 else rng.randint(1, min(deg, n)))
        edges.append((rng.randint(1, p - 1), vs))
    order = list(range(n))
    rng.shuffle(order)
    recs = [("family", "iqp"), ("n", n), ("p", p), ("deg", deg), ("seed", seed), ("order",) + tuple(order)]
    for m, vs in edges:
        recs.append(("edge", m) + tuple(sorted(order[v] for v in vs)))
    m7_lib.write_instance(path, recs, ["m7 iqp instance: gen_diag.py iqp --n %d --deg %d --p %d --seed %d" % (n, deg, p, seed)])


T_SMALL = ["--nodes=16", "--lim=16", "--body=16", "--stab=16", "--wgt=18", "--sylvan=16", "--cache=18"]
T_MID = ["--nodes=18", "--lim=18", "--body=18", "--stab=16", "--wgt=18", "--sylvan=16", "--cache=18"]
T_BIG = ["--nodes=22", "--lim=22", "--body=22", "--stab=20", "--wgt=20", "--sylvan=16", "--cache=20"]
EXACT_PQ = [(2, 2), (2, 4), (2, 1), (4, 4), (4, 8), (4, 1), (8, 8), (8, 1)]
FLOAT_PQ = [(2, 3), (4, 3), (8, 16), (8, 3), (3, 3), (3, 6), (3, 2)]
GRID_N = {1: [2, 3, 4, 5, 6, 7, 8], 2: [2, 3, 4, 5, 6]}


def _gstr(K, q, x):
    return "%d,%d%s" % (K, q, ",x" if x else "")


class Grid:
    """Collects the settings of one family; each setting is (key, [(n, make_job)]) with n ascending."""

    def __init__(self, a, family):
        self.a, self.family = a, family
        self.inst_dir = os.path.join(a.dir, "inst")
        self.settings = []

    def inst(self, name, writer, *args):
        path = os.path.join(self.inst_dir, name)
        if not os.path.exists(path):
            writer(path, *args)
        return path

    def job(self, family, path, nq, K, q, x, tag, params, tables, cap, merging=None, extra=(), line=""):
        exact = merging is None and 8 % q == 0 and 8 % int(params["p"]) == 0
        g = _gstr(K, q, x)
        argv = [self.a.driver, "--family=" + family, "--group=" + g, "--instance=" + path, "--tag=" + tag]
        argv += ["--param=%s=%s" % (k, v) for k, v in sorted(params.items())]
        argv += list(tables) + list(extra)
        if not exact:
            argv += ["--weights=complex", "--merging=" + (merging or "hybrid")]
        jid = "%s__%s__%s__g%s%s" % (tag, family, os.path.basename(path)[:-5], g.replace(",", "_"), ("_" + merging) if merging else "")
        for e in extra:
            if e.startswith("--param=builds="):
                jid += "_" + e.split("=", 2)[2].replace(",", "+")
        meta = {"family": family, "owner": "fam-diag", "instance": path, "params": params, "tag": tag,
                "group": {"k": K, "q": q, "x": x}, "weights": "qisq2" if exact else "complex",
                "merging": "exact" if exact else (merging or "hybrid"), "line": line, "nq": nq}
        return {"id": jid, "kind": "driver", "argv": argv, "cap_s": cap, "meta": meta}

    def add(self, key, items):
        self.settings.append((key, sorted(items, key=lambda t: t[0])))


def _hyper_settings(G, family, tag, ks, pqs, seeds, floats=False):
    a = G.a
    for p, q in pqs:
        for k in ks:
            for K in range(max(0, k - 3), min(6, k) + 1):
                tower = q % p == 0 and K >= k - 2
                ns = [8, 16, 32, 64] if tower else [8, 12, 16, 20]
                if floats:
                    ns = [8, 12, 16]
                for x in (False, True):
                    for s in seeds:
                        for merging in (("hybrid", "abs") if floats else (None,)):
                            items = []
                            for n in ns:
                                order = "identity" if s == 0 else "random"
                                path = G.inst("hyper_n%d_k%d_p%d_s%d.inst" % (n, k, p, s), write_hyper, n, k, p, s, order)
                                params = {"k": k, "p": p}
                                if not tower:
                                    params["amps_max"] = 20 if k == 5 else 16
                                tables = T_SMALL if tower else T_BIG
                                extra = [] if tower else ["--count-every=4"]
                                # With X the circuit build (gate recursion) did not fit the wave budget on the grids
                                # of 6 Dec: above 16 qubits the tower rows keep the tower (and amps) only.
                                if x and tower and n > 16:
                                    extra = extra + ["--param=builds=tower,amps"]
                                line = "%s|k%d|p%d|s%d|%s|%s" % (family, k, p, s, _gstr(K, q, x), merging or "exact")
                                items.append((n, G.job(family, path, n, K, q, x, tag, params, tables, 120, merging, extra, line)))
                            G.add(line, items)


def _grid_settings(G, family, tag, gks, ps, orders, floats=False, cap=600):
    for gk in gks:
        for p in ps:
            for q in ((3,) if floats else (p, 2 * p, 1)):
                if not floats and 8 % (2 * p) != 0 and q == 2 * p:
                    continue
                for h in (gk - 1, gk):
                    tower = q % p == 0 and h >= gk
                    for x in (False, True):
                        for order, seed in orders:
                            for merging in (("hybrid", "abs") if floats else (None,)):
                                items = []
                                for gn in (GRID_N[gk][:3] if floats else GRID_N[gk]):
                                    path = G.inst("grid_n%d_k%d_p%d_%s%d.inst" % (gn, gk, p, order, seed), write_grid, gn, gk, p, order, seed)
                                    nq = gn * gn * (gk + 1)
                                    params = {"gridn": gn, "gridk": gk, "p": p}
                                    tables = T_MID if tower else T_BIG
                                    extra = [] if tower else ["--count-every=8"]
                                    # With X the circuit build (gate recursion) did not fit the wave budget at these
                                    # sizes in the runs of 6 Dec: from n = 4 (gk = 2) and n = 6 (gk = 1) the tower rows
                                    # keep the tower (and amps) only, and growth rows with X, which no theorem bounds for
                                    # an unbiased state, get a shorter cap.
                                    if x and tower and ((gk == 2 and gn >= 4) or (gk == 1 and gn >= 6)):
                                        extra = extra + ["--param=builds=tower,amps"]
                                    elif tower and nq > 124:
                                        # m7_core's m7_inv_sqrt2_pow stops at 2^(-124/2): the circuit's check
                                        # against the tower cannot be made at 128 qubits, so the tower only.
                                        extra = extra + ["--param=builds=tower,amps"]
                                    jcap = cap if (tower or not x or family == "biased") else min(cap, 180)
                                    line = "%s|gk%d|p%d|%s%d|%s|%s" % (family, gk, p, order, seed, _gstr(h, q, x), merging or "exact")
                                    items.append((gn, G.job(family, path, nq, h, q, x, tag, params, tables, jcap, merging, extra, line)))
                                G.add(line, items)


def _iqp_settings(G, tag, degs, pqs, seeds):
    for deg in degs:
        for p, q in pqs:
            for K in range(max(0, deg - 2), min(6, deg) + 1):
                for x in (False, True):
                    for s in seeds:
                        items = []
                        for n in (8, 16, 32, 64):
                            path = G.inst("iqp_n%d_d%d_p%d_s%d.inst" % (n, deg, p, s), write_iqp, n, deg, p, s)
                            line = "iqp|d%d|p%d|s%d|%s" % (deg, p, s, _gstr(K, q, x))
                            items.append((n, G.job("iqp", path, n, K, q, x, tag, {"deg": deg, "p": p}, T_SMALL, 120, None, [], line)))
                        G.add(line, items)


def _iqph_settings(G, tag):
    cases = []
    for deg in (2, 3):
        for p in (2, 4, 8):
            for x in (False, True):
                cases.append((deg, p, deg - 1, p, x))
    for K, q in ((0, 2), (1, 4)):   # (1, 2, x) is in the loop above
        cases.append((2, 2, K, q, True))
    for deg, p, K, q, x in cases:
        for s in (1, 2):
            items = []
            for n in (4, 6, 8, 10, 12, 14, 16):
                path = G.inst("iqp_n%d_d%d_p%d_s%d.inst" % (n, deg, p, s), write_iqp, n, deg, p, s)
                line = "iqph|d%d|p%d|s%d|%s" % (deg, p, s, _gstr(K, q, x))
                extra = ["--param=builds=circuit_h", "--param=h_max=62"]
                items.append((n, G.job("iqp", path, n, K, q, x, tag, {"deg": deg, "p": p}, T_BIG, 120, None, extra, line)))
            G.add(line, items)


def _small_settings(G):
    """n <= 6 (grid: n = 2) of every family, for the glimdd_ref.py cross-check (X included)."""
    for p, q in [(2, 2), (2, 4), (2, 1), (4, 4), (4, 8), (4, 1), (8, 8)]:
        for k in (2, 3, 4):
            for K in range(max(0, k - 3), min(6, k) + 1):
                for x in (False, True):
                    for fam in ("hyper", "biased"):
                        items = []
                        for n in (4, 6):
                            path = G.inst("hyper_n%d_k%d_p%d_s%d.inst" % (n, k, p, 1), write_hyper, n, k, p, 1, "random")
                            line = "small|%s|k%d|p%d|%s" % (fam, k, p, _gstr(K, q, x))
                            items.append((n, G.job(fam, path, n, K, q, x, "diag-small", {"k": k, "p": p}, T_SMALL, 120, None, [], line)))
                        G.add(line, items)
    for p, q in [(2, 2), (2, 4), (2, 1), (4, 4), (4, 1)]:
        for gk in (1, 2):
            for h in (gk - 1, gk):
                for x in (False, True):
                    for fam in ("grid", "biased"):
                        path = G.inst("grid_n2_k%d_p%d_random1.inst" % (gk, p), write_grid, 2, gk, p, "random", 1)
                        line = "small|%s|gk%d|p%d|%s" % (fam, gk, p, _gstr(h, q, x))
                        G.add(line, [(2, G.job(fam, path, 4 * (gk + 1), h, q, x, "diag-small", {"gridn": 2, "gridk": gk, "p": p}, T_SMALL, 120,
                                                None, [], line))])
    for deg in (2, 3, 4):
        for p, q in [(2, 2), (2, 4), (4, 4), (4, 8), (8, 8), (2, 1)]:
            for K in range(max(0, deg - 2), deg + 1):
                for x in (False, True):
                    items = []
                    for n in (4, 6):
                        path = G.inst("iqp_n%d_d%d_p%d_s%d.inst" % (n, deg, p, 1), write_iqp, n, deg, p, 1)
                        line = "small|iqp|d%d|p%d|%s" % (deg, p, _gstr(K, q, x))
                        extra = ["--param=builds=iqp,tower,amps,circuit,circuit_rev,circuit_h", "--param=h_max=8"]
                        items.append((n, G.job("iqp", path, n, K, q, x, "diag-small", {"deg": deg, "p": p}, T_SMALL, 120, None, extra, line)))
                    G.add(line, items)


def jobs(a):
    G = Grid(a, a.family)
    if a.family == "hyper":
        _hyper_settings(G, "hyper", "diag-hyper", (2, 3, 4, 5), EXACT_PQ, (0, 1, 2))
        _hyper_settings(G, "hyper", "diag-hyper-float", (2, 3, 4, 5), FLOAT_PQ, (1,), floats=True)
    elif a.family == "grid":
        _grid_settings(G, "grid", "diag-grid", (1, 2), (2, 4), (("rowmajor", 0), ("random", 1), ("random", 2)))
        _grid_settings(G, "grid", "diag-grid-float", (1, 2), (2, 4), (("rowmajor", 0),), floats=True)
    elif a.family == "biased":
        _hyper_settings(G, "biased", "diag-biased", (2, 3, 4), EXACT_PQ, (1, 2))
        _grid_settings(G, "biased", "diag-biased-grid", (1, 2), (2, 4), (("rowmajor", 0), ("random", 1)), cap=300)
    elif a.family == "iqp":
        _iqp_settings(G, "diag-iqp", (2, 3, 4), EXACT_PQ, (1, 2))
    elif a.family == "iqph":
        _iqph_settings(G, "diag-iqph")
    elif a.family == "small":
        _small_settings(G)
    stopped = set()
    if a.results and os.path.exists(a.results):
        for r in m7_lib.read_jsonl([a.results]):
            if r.get("status") != m7_lib.FINISHED:
                stopped.add((r.get("meta") or {}).get("line"))
    out, dropped = [], 0
    for key, items in G.settings:
        if a.wave < len(items):
            if key in stopped:
                dropped += 1
                continue
            out.append(items[a.wave][1])
    ids = [j["id"] for j in out]
    if len(set(ids)) != len(ids):
        raise SystemExit("duplicate job ids")
    path = os.path.join(a.dir, "jobs_%s_w%d.jsonl" % (a.family, a.wave))
    with open(path, "w") as f:
        for j in out:
            f.write(json.dumps(j, sort_keys=True) + "\n")
    print("%s wave %d: %d jobs, %d settings stopped before (not finished at a smaller n), %d settings; %s" % (
        a.family, a.wave, len(out), dropped, len(G.settings), path))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    h = sub.add_parser("hyper")
    h.add_argument("--n", type=int, required=True)
    h.add_argument("--k", type=int, required=True)
    h.add_argument("--p", type=int, required=True)
    h.add_argument("--seed", type=int, required=True)
    h.add_argument("--order", choices=("random", "identity"), default="random")
    h.add_argument("--out", required=True)
    j = sub.add_parser("jobs-hyper")
    j.add_argument("--dir", required=True)
    j.add_argument("--driver", required=True)
    j.add_argument("--grid", choices=("proof",), default="proof")
    g = sub.add_parser("grid")
    g.add_argument("--n", type=int, required=True)
    g.add_argument("--k", type=int, required=True)
    g.add_argument("--p", type=int, required=True)
    g.add_argument("--order", choices=("rowmajor", "random"), default="rowmajor")
    g.add_argument("--seed", type=int, default=0)
    g.add_argument("--out", required=True)
    i = sub.add_parser("iqp")
    i.add_argument("--n", type=int, required=True)
    i.add_argument("--deg", type=int, required=True)
    i.add_argument("--p", type=int, required=True)
    i.add_argument("--seed", type=int, required=True)
    i.add_argument("--out", required=True)
    w = sub.add_parser("jobs")
    w.add_argument("--family", required=True, choices=("hyper", "grid", "biased", "iqp", "iqph", "small"))
    w.add_argument("--dir", required=True)
    w.add_argument("--driver", required=True)
    w.add_argument("--wave", type=int, required=True)
    w.add_argument("--results")
    a = ap.parse_args()
    if a.cmd == "hyper":
        if not (1 <= a.k <= min(8, a.n) and a.p >= 2):
            raise SystemExit("hyper: 1 <= k <= min(8, n) and p >= 2")
        write_hyper(a.out, a.n, a.k, a.p, a.seed, a.order)
    elif a.cmd == "grid":
        write_grid(a.out, a.n, a.k, a.p, a.order, a.seed)
    elif a.cmd == "iqp":
        if not (1 <= a.deg <= min(4, a.n) and a.p >= 2):
            raise SystemExit("iqp: 1 <= deg <= min(4, n) and p >= 2")
        write_iqp(a.out, a.n, a.deg, a.p, a.seed)
    elif a.cmd == "jobs":
        jobs(a)
    else:
        jobs_hyper(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
