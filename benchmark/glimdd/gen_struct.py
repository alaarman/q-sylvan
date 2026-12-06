#!/usr/bin/env python3
"""Seeded instances and job files of the structured families of M7 (owner fam-struct;
design_m7.md 3.5 to 3.8). Stdlib only; run with python3 -I -B.

  gen_struct.py css --m M --seed S --order id|rand --out FILE
      A random [M, M/2] binary code with seed % 3 planted unit vectors and a random shift; the
      generator rows in reduced row echelon form, the parity checks, the shift (fam_struct.c's css).
      The two orders hold one code: rand permutes the coordinates of id's code.
  gen_struct.py ds --n N --w W --seed S --out FILE
      A random Clifford circuit of 4N gates (h, s, cx, cz; seeded by N and S only, so one S for every
      W), then diagonal layers of level W (fam_struct.c's ds).
  gen_struct.py qft --pairs N --order msb|lsb|radj|rnon --seed S --out FILE
      The QFT matrix's phase polynomial on 2N qubits in a variable order (fam_struct.c's qft; a
      superset of hyper's format, so predict_diag's hyper_instance reads it).
  gen_struct.py jobs --dir DIR --driver PATH --wave W [--results R ...]
      The jobs of wave W of the grid (design_m7.md 3.5 to 3.8) into DIR/jobs-W.jsonl, instances in
      DIR/inst/. A setting (everything but the size) that left a record that did not finish at a
      smaller size in the RESULTS files gets no larger job (design_m7.md 1.7, the budget rule).

Instance lines family, seed, order, units and layer are for the reader and the predictor.
"""
import argparse
import json
import math
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402

OWNER = "fam-struct"


def bits(mask, m):
    return "".join("1" if (mask >> j) & 1 else "0" for j in range(m))


# --- css ------------------------------------------------------------------------------------------

def gf2_rank(rows):
    rows = [r for r in rows if r]
    rank = 0
    while rows:
        piv = rows.pop()
        if piv == 0:
            continue
        rank += 1
        low = piv & -piv
        rows = [r ^ piv if r & low else r for r in rows]
        rows = [r for r in rows if r]
    return rank


def rref(rows, m):
    """Reduced row echelon form, pivot = the lowest set bit (qubit) of each row; (rows, pivots)."""
    rows = [r for r in rows]
    out, piv = [], []
    for j in range(m):
        b = 1 << j
        sel = next((i for i, r in enumerate(rows) if r & b), None)
        if sel is None:
            continue
        r = rows.pop(sel)
        rows = [x ^ r if x & b else x for x in rows]
        out = [x ^ r if x & b else x for x in out]
        out.append(r)
        piv.append(j)
    return out, piv


def css_code(m, seed):
    """(rows, units) of a random [m, m/2] code with seed % 3 planted unit vectors, full rank."""
    k = m // 2
    u = min(seed % 3, k)
    rng = random.Random("css/%d/%d" % (m, seed))
    while True:
        pos = rng.sample(range(m), u)
        rows = [1 << p for p in pos]
        while len(rows) < k:
            rows.append(rng.getrandbits(m))
        if gf2_rank(list(rows)) == k:
            return rows, pos, rng


def permute(mask, perm, m):
    out = 0
    for j in range(m):
        if (mask >> j) & 1:
            out |= 1 << perm[j]
    return out


def css_parts(m, seed, order):
    rows, pos, rng = css_code(m, seed)
    shift = rng.getrandbits(m)
    perm = list(range(m))
    prng = random.Random("css-order/%d/%d" % (m, seed))
    if order == "rand":
        prng.shuffle(perm)
    rows = [permute(r, perm, m) for r in rows]
    shift = permute(shift, perm, m)
    g, piv = rref(rows, m)
    checks = []
    for c in range(m):
        if c in piv:
            continue
        h = 1 << c
        for r, p in zip(g, piv):
            if (r >> c) & 1:
                h |= 1 << p
        checks.append(h)
    return g, piv, checks, shift, perm, [perm[p] for p in pos]


def write_css(path, m, seed, order):
    g, piv, checks, shift, perm, planted = css_parts(m, seed, order)
    recs = [("family", "css"), ("n", m), ("dim", len(g)), ("seed", seed), ("order", order) + tuple(perm),
            ("planted",) + tuple(sorted(planted))]
    recs += [("gen", bits(r, m)) for r in g]
    recs += [("check", bits(h, m)) for h in checks]
    recs.append(("shift", bits(shift, m)))
    m7_lib.write_instance(path, recs, ["m7 css instance: gen_struct.py css --m %d --seed %d --order %s" % (m, seed, order)])


def css_read(path):
    """(m, gen rows as masks, shift mask) of a css instance."""
    inst = m7_lib.read_instance(path)
    m = int(m7_lib.inst_first(inst, "n")[0])
    def mask(s):
        return sum(1 << j for j, ch in enumerate(s) if ch == "1")
    g = [mask(t[0]) for k, t in inst if k == "gen"]
    shift = mask(m7_lib.inst_first(inst, "shift")[0])
    return m, g, shift


def css_profile(m, g):
    """(s, units): s[i] = rank(G on qubits < i) + rank(G on qubits >= i) - dim, units[i] = e_i in C."""
    k = gf2_rank(list(g))
    s = []
    for i in range(m):
        lo = (1 << i) - 1
        s.append(gf2_rank([r & lo for r in g]) + gf2_rank([r & ~lo for r in g]) - k)
    units = [gf2_rank(list(g) + [1 << i]) == k for i in range(m)]
    return s, units


# --- ds -------------------------------------------------------------------------------------------

def ds_catalogue(w):
    """(j controls, l): C^j R_(2^l), level j + l <= w, at most 4 qubits."""
    return [(j, l) for j in range(0, 4) for l in range(1, w + 1) if j + l <= w]


def write_ds(path, n, w, seed):
    crng = random.Random("ds-cliff/%d/%d" % (n, seed))
    recs = [("family", "ds"), ("n", n), ("w", w), ("seed", seed)]
    for _ in range(4 * n):
        kind = crng.choice(("h", "s", "cx", "cz"))
        if kind in ("h", "s"):
            recs.append(("c", kind, crng.randrange(n)))
        else:
            a, b = crng.sample(range(n), 2)
            recs.append(("c", kind, a, b))
    drng = random.Random("ds-diag/%d/%d/%d" % (n, w, seed))
    cat = ds_catalogue(w)
    top = [g for g in cat if g[0] + g[1] == w]
    low = [g for g in cat if g[0] + g[1] < w]
    tcounts = sorted({1, max(1, n // 4), n, 2 * n})
    for L, t in enumerate(tcounts):
        gates = [drng.choice(top) for _ in range(t)] + ([drng.choice(low) for _ in range(n // 2)] if low else [])
        drng.shuffle(gates)
        tc = sum(1 for j, l in gates if j == 0 and l == 3)
        recs.append(("layer", L, t, "tgates", tc))
        for j, l in gates:
            qs = drng.sample(range(n), j + 1)
            mult = 2 * drng.randrange(2 ** (l - 1)) + 1
            recs.append(("d", L, 2 ** l, mult) + tuple(qs))
    m7_lib.write_instance(path, recs, ["m7 ds instance: gen_struct.py ds --n %d --w %d --seed %d" % (n, w, seed)])


# --- qft ------------------------------------------------------------------------------------------

def qft_order(N, order, seed):
    """(qx, qxp): the qubits of x_d and x'_d."""
    if order == "msb":
        qx = [2 * (N - 1 - d) for d in range(N)]
        return qx, [q + 1 for q in qx]
    if order == "lsb":
        qx = [2 * d for d in range(N)]
        return qx, [q + 1 for q in qx]
    rng = random.Random("qft/%d/%s/%d" % (N, order, seed))
    if order == "radj":
        slots = list(range(N))
        rng.shuffle(slots)
        qx = [2 * slots[d] for d in range(N)]
        return qx, [q + 1 for q in qx]
    perm = list(range(2 * N))
    rng.shuffle(perm)
    return perm[:N], perm[N:]


def write_qft(path, N, order, seed):
    qx, qxp = qft_order(N, order, seed)
    p = 2 ** N
    recs = [("family", "qft"), ("n", 2 * N), ("p", p), ("pairs", N), ("order", order), ("seed", seed)]
    recs += [("x", d, qx[d]) for d in range(N)]
    recs += [("xp", d, qxp[d]) for d in range(N)]
    for d in range(N):
        for e in range(N):
            mlt = (2 ** (d + e)) % p
            if mlt:
                recs.append(("edge", mlt, qx[d], qxp[e]))
    m7_lib.write_instance(path, recs, ["m7 qft instance: gen_struct.py qft --pairs %d --order %s --seed %d" % (N, order, seed)])


# --- jobs ---------------------------------------------------------------------------------------------

def tables(nodes, sylvan=16, wgt=18, labels=False):
    """Table sizes (log2 buckets). labels: a group with k >= 1 or X, whose gates fill the label
    tables (body, lim, stab), which wave w2 found full at 2^17 and 2^18; they hold no node."""
    nodes = max(14, min(nodes, 24))
    lim = max(16, min(nodes + 1, 24))
    stab = max(14, min(nodes, 20))
    if labels:
        lim = max(lim, 22)
        stab = max(stab, 21)
    return ["--nodes=%d" % nodes, "--lim=%d" % lim, "--body=%d" % lim, "--stab=%d" % stab,
            "--wgt=%d" % max(wgt, 16), "--sylvan=%d" % max(14, min(sylvan, 24)), "--cache=%d" % max(16, min(sylvan, 22))]


def gstr(k, q, x):
    return "%d,%d%s" % (k, q, ",x" if x else "")


def unseeded(setting):
    """A setting without its seed part (/s<digits>) and css's order (id, rand)."""
    return "/".join(p for p in setting.split("/") if not (p[:1] == "s" and p[1:].isdigit()) and p not in ("id", "rand"))


class Grid:
    """The jobs of a wave, with the budget rule (design_m7.md 1.7): a setting (everything but the
    size) gets no job at a size above one where it has records and none finished; and once any seed
    of a setting timed out at a size, no seed gets a job at that size or above (the per-seed rule
    alone would run every seed and order of css (2,8,x) at m = 24 into the cap). A job whose only
    record says table-full is retried once, under the id with suffix _r2 and the current table sizes;
    a job that finished, or failed otherwise, or failed twice, is not emitted again."""

    def __init__(self, a):
        self.a = a
        self.jobs = []
        self.inst = os.path.join(a.dir, "inst")
        self.size_ok = {}    # (setting, size) -> whether some record finished
        self.attempts = {}   # base job id -> statuses
        self.timeout_at = {}  # setting without its seed -> least size with a timeout
        for path in a.results or []:
            if not os.path.exists(path):
                continue
            for r in m7_lib.read_jsonl([path]):
                meta = r.get("meta") or {}
                st = meta.get("setting")
                jid = r.get("job") or ""
                base = jid[:-3] if jid.endswith("_r2") else jid
                self.attempts.setdefault(base, []).append(r.get("status"))
                if st is not None:
                    k = (st, meta.get("size", 0))
                    self.size_ok[k] = self.size_ok.get(k, False) or r.get("status") == m7_lib.FINISHED
                    if r.get("status") == "timeout":
                        u = unseeded(st)
                        self.timeout_at[u] = min(meta.get("size", 0), self.timeout_at.get(u, 10 ** 9))

    def finished(self, jid):
        return m7_lib.FINISHED in self.attempts.get(jid, [])

    def add(self, jid, family, setting, size, argv, cap, meta, env=None):
        if any(st == setting and sz < size and not ok for (st, sz), ok in self.size_ok.items()):
            return
        if self.timeout_at.get(unseeded(setting), 10 ** 9) <= size:
            return   # a timeout of another seed at this size or below: the budget drops the rest
        sts = self.attempts.get(jid, [])
        if m7_lib.FINISHED in sts:
            return
        if sts:
            if sts != ["table-full"]:
                return
            jid += "_r2"
        meta = dict(meta, family=family, owner=OWNER, setting=setting, size=size)
        pre = ["/usr/bin/env"] + ["%s=%s" % kv for kv in sorted(env.items())] if env else []
        if env:
            meta["env"] = env
        self.jobs.append({"id": jid, "kind": "driver", "argv": pre + [self.a.driver, "--family=" + family] + argv, "cap_s": cap, "meta": meta})


def float_rules(exact):
    return [None] if exact else ["hybrid", "abs"]


def job_common(group, weights, merging):
    out = ["--group=" + gstr(*group)]
    if weights:
        out.append("--weights=" + weights)
    if merging:
        out.append("--merging=" + merging)
        if merging == "abs":
            out.append("--tol=1e-14")
    return out


CSS_GROUPS = [(0, 1, True), (0, 2, True), (1, 4, True), (2, 8, True), (0, 2, False), (1, 4, False), (2, 8, False)]


def css_jobs(G, sizes):
    for m in sizes:
        for seed in range(5):
            for order in ("id", "rand"):
                path = os.path.join(G.inst, "css_m%d_s%d_%s.inst" % (m, seed, order))
                if not os.path.exists(path):
                    write_css(path, m, seed, order)
                _, g, _ = css_read(path)
                s, _ = css_profile(m, g)
                obdd = sum(2 ** x for x in s)
                for grp in CSS_GROUPS:
                    x = grp[2]
                    nodes = 16 if x else int(math.ceil(math.log2(4 * obdd + 16)))
                    syl = int(math.ceil(math.log2(16 * obdd + 64)))
                    jid = "css_m%d_s%d_%s_g%s" % (m, seed, order, gstr(*grp).replace(",", "_"))
                    if G.finished(jid):
                        continue   # waves w1, w2 ran the three builds in one job
                    # From wave w3 on: the direct builds (amps, bdd) and the circuit (with bdd, its reference) are
                    # separate jobs, so that a slow circuit neither hides nor prunes the direct counts. Without X the
                    # circuit's intermediate states (cosets of partial codes) can outgrow the final OBDD: at least
                    # 2^min(22, m) node buckets.
                    for part, builds in (("d", "amps,bdd"), ("c", "bdd,circuit")):
                        if part == "c" and m >= 40 and grp[0] >= 1:
                            continue   # the budget: (1,4,x) circuits came near the cap at m = 36; dropped at m = 40
                        setting = "css%s/%s/%s/s%d" % (part, order, gstr(*grp), seed)
                        argv = job_common(grp, None, None) + [
                            "--instance=" + path, "--seed=%d" % seed, "--param=m=%d" % m, "--param=order=" + order,
                            "--param=builds=" + builds, "--tag=grid", "--count-every=4"] + tables(
                                max(nodes, min(22, m)) if part == "c" and not x else nodes, syl, labels=x or grp[0] > 0)
                        G.add(jid + "_" + part, "css", setting, m, argv, 300, {"instance": path, "params": {"m": m, "order": order, "part": part},
                                                                                "group": {"k": grp[0], "q": grp[1], "x": x},
                                                                                "weights": "qisq2", "merging": "exact"})


def ds_jobs(G, sizes):
    for n in sizes:
        for w in (2, 3, 4):
            for seed in range(5):
                path = os.path.join(G.inst, "ds_n%d_w%d_s%d.inst" % (n, w, seed))
                if not os.path.exists(path):
                    write_ds(path, n, w, seed)
                for grp in ((w - 1, 2 ** w, True), (0, 2, True)):
                    exact = w <= 3
                    weights = None if exact else "complex"
                    for merging in float_rules(exact):
                        setting = "ds/w%d/%s/%s/s%d" % (w, gstr(*grp), merging or "exact", seed)
                        jid = "ds_n%d_w%d_s%d_g%s%s" % (n, w, seed, gstr(*grp).replace(",", "_"), ("_" + merging) if merging else "")
                        nodes = 18 if grp[1] > 2 or w <= 2 else 21
                        argv = job_common(grp, weights, merging) + ["--instance=" + path, "--seed=%d" % seed, "--param=w=%d" % w,
                                                                    "--tag=grid"] + tables(nodes, labels=True)
                        G.add(jid, "ds", setting, n, argv, 300, {"instance": path, "params": {"w": w},
                                                                  "group": {"k": grp[0], "q": grp[1], "x": True},
                                                                  "weights": "qisq2" if exact else "complex",
                                                                  "merging": merging or "exact"})


def ds_big_jobs(G, sizes):
    """Wave big: the ds runs of G(w-1, 2^w, X), w = 3, 4, that stopped on the library's scratch cap
    (GLIMDD_SCRATCH_MAX, 1 GiB by default) or the 300 s cap, again with a 3 GiB cap and 600 s."""
    for n in sizes:
        for w in (3, 4):
            for seed in range(5):
                path = os.path.join(G.inst, "ds_n%d_w%d_s%d.inst" % (n, w, seed))
                grp = (w - 1, 2 ** w, True)
                exact = w <= 3
                for merging in ([None] if exact else ["hybrid"]):   # the budget: the abs twin only on a miss
                    base = "ds_n%d_w%d_s%d_g%s%s" % (n, w, seed, gstr(*grp).replace(",", "_"), ("_" + merging) if merging else "")
                    if not os.path.exists(path) or G.finished(base) or G.finished(base + "_r2"):
                        continue
                    setting = "dsbig/w%d/%s/%s/s%d" % (w, gstr(*grp), merging or "exact", seed)
                    argv = job_common(grp, None if exact else "complex", merging) + [
                        "--instance=" + path, "--seed=%d" % seed, "--param=w=%d" % w, "--tag=big"] + tables(18, labels=True)
                    G.add(base + "_big", "ds", setting, n, argv, 600, {"instance": path, "params": {"w": w},
                                                                          "group": {"k": grp[0], "q": grp[1], "x": True},
                                                                          "weights": "qisq2" if exact else "complex",
                                                                          "merging": merging or "exact"},
                          env={"GLIMDD_SCRATCH_MAX": str(3 << 30)})


def qft_groups(N):
    gs = [(0, 2 ** N)]
    for m in sorted({1, 2, 3, N - 1}):
        if 0 < m < N and (0, 2 ** m) not in gs:
            gs.append((0, 2 ** m))
    return gs


def qft_jobs(G, sizes):
    for N in sizes:
        for order, seeds in (("msb", (0,)), ("lsb", (0,)), ("radj", (0, 1)), ("rnon", (0, 1))):
            for seed in seeds:
                path = os.path.join(G.inst, "qft_N%d_%s_s%d.inst" % (N, order, seed))
                if not os.path.exists(path):
                    write_qft(path, N, order, seed)
                for grp in qft_groups(N):
                    exact = N <= 3
                    weights = None if exact else "complex"
                    for merging in float_rules(exact):
                        kind = "full" if grp[1] == 2 ** N else ("m%d" % int(math.log2(grp[1])) if grp[1] <= 8 else "N-1")
                        setting = "qft/%s/s%d/%s/%s" % (order, seed, kind, merging or "exact")
                        jid = "qft_N%d_%s_s%d_g%s%s" % (N, order, seed, gstr(grp[0], grp[1], False).replace(",", "_"),
                                                        ("_" + merging) if merging else "")
                        nodes = 16 if grp[1] == 2 ** N and N <= 8 else 21
                        argv = job_common((grp[0], grp[1], False), weights, merging) + [
                            "--instance=" + path, "--seed=%d" % seed, "--param=N=%d" % N, "--param=order=" + order,
                            "--tag=grid"] + tables(nodes)
                        G.add(jid, "qft", setting, N, argv, 600, {"instance": path, "params": {"N": N, "order": order},
                                                                   "group": {"k": 0, "q": grp[1], "x": False},
                                                                   "weights": "qisq2" if exact else "complex",
                                                                   "merging": merging or "exact"})


SUM_GROUPS = [(0, 1, False), (0, 2, True), (1, 4, True), (2, 8, True), (3, 16, True), (0, 3, False)]


def sum_jobs(G, sizes):
    for n in sizes:
        for grp in SUM_GROUPS:
            for merging in ("hybrid", "abs"):
                setting = "sum/%s/%s" % (gstr(*grp), merging)
                jid = "sum_n%d_g%s_%s" % (n, gstr(*grp).replace(",", "_"), merging)
                nodes = max(16, n + 3)
                argv = job_common(grp, "complex", merging) + ["--param=n=%d" % n, "--tag=grid"] + tables(nodes, 16, max(18, n + 2),
                                                                                                   labels=grp[0] > 0 or grp[2])
                G.add(jid, "sum", setting, n, argv, 600, {"instance": None, "params": {"n": n},
                                                           "group": {"k": grp[0], "q": grp[1], "x": grp[2]},
                                                           "weights": "complex", "merging": merging})


# The waves (design_m7.md 1.7): ascending sizes, every family in each, cheapest first.
WAVES = {
    "w1": {"css": [4, 6, 8], "ds": [4, 8], "qft": [1, 2, 3], "sum": [1, 2, 3, 4, 5, 6]},
    "w2": {"css": [12, 16], "ds": [16], "qft": [4, 5, 6], "sum": [7, 8, 9, 10]},
    "w3": {"css": [20, 24], "ds": [32], "qft": [7, 8], "sum": [11, 12, 13, 14]},
    "w4": {"css": [28, 32], "ds": [64], "qft": [9, 10], "sum": [15, 16]},
    "w5": {"css": [36], "qft": [11, 12], "sum": [17, 18]},
    "w6": {"css": [40]},
    "big": {"dsbig": [32]},
}


def jobs(a):
    if a.wave not in WAVES:
        raise SystemExit("no wave %s (%s)" % (a.wave, ", ".join(sorted(WAVES))))
    G = Grid(a)
    w = WAVES[a.wave]
    fams = a.families.split(",") if a.families else ["sum", "qft", "ds", "css"]
    for fam in fams:
        if fam in w:
            {"css": css_jobs, "ds": ds_jobs, "qft": qft_jobs, "sum": sum_jobs, "dsbig": ds_big_jobs}[fam](G, w[fam])
    os.makedirs(a.dir, exist_ok=True)
    out = os.path.join(a.dir, "jobs-%s.jsonl" % a.wave)
    with open(out, "w") as f:
        for j in G.jobs:
            f.write(json.dumps(j, sort_keys=True) + "\n")
    print("%s: %d jobs (%s), settings with an unfinished size %d" % (out, len(G.jobs), ",".join(fams),
                                                                   len({st for (st, _), ok in G.size_ok.items() if not ok})))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("css")
    c.add_argument("--m", type=int, required=True)
    c.add_argument("--seed", type=int, required=True)
    c.add_argument("--order", choices=("id", "rand"), default="id")
    c.add_argument("--out", required=True)
    d = sub.add_parser("ds")
    d.add_argument("--n", type=int, required=True)
    d.add_argument("--w", type=int, required=True)
    d.add_argument("--seed", type=int, required=True)
    d.add_argument("--out", required=True)
    q = sub.add_parser("qft")
    q.add_argument("--pairs", type=int, required=True)
    q.add_argument("--order", choices=("msb", "lsb", "radj", "rnon"), required=True)
    q.add_argument("--seed", type=int, default=0)
    q.add_argument("--out", required=True)
    j = sub.add_parser("jobs")
    j.add_argument("--dir", required=True)
    j.add_argument("--driver", required=True)
    j.add_argument("--wave", required=True)
    j.add_argument("--families")
    j.add_argument("--results", nargs="*")
    a = ap.parse_args()
    if a.cmd == "css":
        if not 2 <= a.m <= 64:
            raise SystemExit("css: 2 <= m <= 64")
        write_css(a.out, a.m, a.seed, a.order)
    elif a.cmd == "ds":
        if not (2 <= a.n <= 255 and 1 <= a.w <= 4):
            raise SystemExit("ds: 2 <= n and 1 <= w <= 4")
        write_ds(a.out, a.n, a.w, a.seed)
    elif a.cmd == "qft":
        if not 1 <= a.pairs <= 16:
            raise SystemExit("qft: 1 <= pairs <= 16")
        write_qft(a.out, a.pairs, a.order, a.seed)
    else:
        jobs(a)
    return 0


if __name__ == "__main__":
    sys.exit(main())
