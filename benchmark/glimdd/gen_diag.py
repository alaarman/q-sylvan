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
    a = ap.parse_args()
    if a.cmd == "hyper":
        if not (1 <= a.k <= min(8, a.n) and a.p >= 2):
            raise SystemExit("hyper: 1 <= k <= min(8, n) and p >= 2")
        write_hyper(a.out, a.n, a.k, a.p, a.seed, a.order)
    else:
        jobs_hyper(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
