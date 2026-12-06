#!/usr/bin/env python3
"""Predictions of the Clifford+T chain of M7 (owner fam-chain; design_m7.md 3.9), through the QASM
runner (m7_run.py's runner jobs made by gen_chain.py; the Pauli arm's records have group None and
extra.dd "limdd"). Arms in chain order: pauli, g02x, g04x, g08x, g18x, g28x, that is the Pauli
LIMDD and G(K,Q,X) for (0,2) (0,4) (0,8) (1,8) (2,8): each LIM set contains the previous one
(note cor:mono: X in both, k <= k', q | q'), and the Pauli LIMDD's LIM set is (0,2,X)'s.

Rows (one verdict per circuit, or per circuit and arm pair):
  R1 relational exact (C11.3, note cor:known(a)): (0,2,X) = Pauli in final_nodes, stored(i) and
     quasi(i) per level, quasi total, and max_nodes (the peak over the canonical prefix states, each the
     same state in both arms).
  R2 relational bound (C11.2, note cor:mono): along the chain, every count is non-increasing:
     stored(i), quasi(i), final_nodes, quasi total, max_nodes and max_nodes_quasi (glimdd arms only;
     the Pauli arm prints -1). The runner counts after every operation (limdd_countnodes, terminal
     excluded), and every prefix state is the same state in every arm, so the peaks are monotone too.
     Compared: each finished arm with the next finished arm of the chain (a member that did not
     finish is bridged; the relation is transitive); the detail names the bridged arms.
  R3 relational exact: the norms agree across the finished arms (relative 1e-9: double sums over
     differently shaped diagrams) and are 1 (1e-9).
  R4 relational exact: each finished arm that read its 32 points from a finished sampling arm (the
     first finished arm of the chain samples, gen_chain.py) has the sampler's amplitudes there
     (|a - b| <= 1e-12 max(1, |a|)) and P(q0 = 0) (1e-9), read from each run's runner JSON (the -j
     file in the record's argv); n.a. when every sampled amplitude is 0 (vacuous).
  R5 exact (paper Table 1 and design_algorithms' root-label gates; the runner's dispatch): a gate is
     a root label iff it lies in G: x always (X is in every chain group), y and z iff 2 | Q, s/sdg
     iff 4 | Q, t/tdg iff 8 | Q, cz iff K >= 1 (and 2 | Q), cs/csdg iff K >= 1 and 4 | Q, ccz iff
     K >= 2; h, cx, cy, swap, ccx and the rest recurse. So root_label_gates = #ops in G and
     recursive_gates = #ops - that, counted from the QASM file. Pauli arm: n.a.
A record that did not finish gets a not-finished verdict (with its row's kind), never a miss; a
relation with fewer than two finished members has no verdict beyond the not-finished ones. A record
that says finished but lacks a count the rows compare (a null final, quasi or peak count, or level
lists not of length n) is treated as not finished too ("malformed"), so that no relation is met
vacuously; the Pauli arm's peak quasi count of -1 is its legitimate "not counted".
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import m7_lib  # noqa: E402
import gen_chain  # noqa: E402

FAM = "chain"
CHAIN = gen_chain.CHAIN
SRC_R1 = "C11.3 / note cor:known(a): (0,2,X) = Pauli LIMDD"
SRC_R2 = "C11.2 / note cor:mono: counts non-increasing along the chain"
SRC_R3 = "norm 1 and equal across arms"
SRC_R4 = "amplitudes at the same points and P(q0=0) equal across arms"
SRC_R5 = "Table 1: root label iff the gate lies in G (runner dispatch)"
AMP_TOL = 1e-12
P0_TOL = 1e-9
NORM_TOL = 1e-9
NORM_ONE_TOL = 1e-9


def arm_of(rec):
    m = rec.get("meta") or {}
    return (m.get("params") or {}).get("arm") or m.get("tag") or rec.get("tag")


def cid_of(rec):
    m = rec.get("meta") or {}
    return (m.get("params") or {}).get("cid") or rec.get("instance")


def not_finished(row, source, kind, rec):
    """m7_lib.not_finished with the row's kind, so m7_collect's table shows it."""
    bad = malformed(rec) if rec.get("status") == m7_lib.FINISHED else None
    det = "status %s" % rec.get("status") + (" but malformed: %s" % bad if bad else "")
    return m7_lib.verdict(FAM, row, source, kind, m7_lib.NOT_FIN, key(cid_of(rec), arm_of(rec)), det)


def malformed(rec):
    """Why a finished record cannot be compared (None if it can): a count the rows read is null, or a
    level list is not of length n. The Pauli arm's peak_quasi of -1 is allowed (cmp_fields skips it)."""
    b = build(rec)
    n = rec.get("n")
    bad = [f for f in ("final_nodes", "quasi_total", "peak_nodes", "peak_quasi") if b.get(f) is None]
    for f in ("stored", "quasi"):
        v = b.get(f)
        if not isinstance(v, list) or not isinstance(n, int) or len(v) != n:
            bad.append("%s length %s (n %s)" % (f, len(v) if isinstance(v, list) else None, n))
    return ", ".join(bad) if bad else None


def key(cid, arm):
    return "%s [%s]" % (cid, arm)


def build(rec):
    return (rec.get("builds") or {}).get("circuit") or {}


def counts(rec):
    b = build(rec)
    return {
        "final_nodes": b.get("final_nodes"), "stored": list(b.get("stored") or []), "quasi": list(b.get("quasi") or []),
        "quasi_total": b.get("quasi_total"), "max_nodes": b.get("peak_nodes"), "max_nodes_quasi": b.get("peak_quasi"),
    }


def runner_json(rec):
    argv = rec.get("argv") or []
    for i, a in enumerate(argv):
        if a == "-j" and i + 1 < len(argv):
            try:
                with open(argv[i + 1]) as f:
                    return json.load(f)
            except (OSError, ValueError):
                return None
    return None


def in_group(name, k, q, x):
    """Whether the gate lies in G(k, q[, X]) (True / False), or None for a gate whose membership
    depends on an angle (p, rz, cp, crz, u, ...): those rows are n.a."""
    if name == "x":
        return bool(x)
    if name == "y":
        return bool(x) and q % 2 == 0
    if name == "z":
        return q % 2 == 0
    if name in ("s", "sdg"):
        return q % 4 == 0
    if name in ("t", "tdg"):
        return q % 8 == 0
    if name == "cz":
        return k >= 1 and q % 2 == 0
    if name in ("cs", "csdg"):
        return k >= 1 and q % 4 == 0
    if name == "ccz":
        return k >= 2 and q % 2 == 0
    if name in ("h", "cx", "cy", "ch", "swap", "ccx", "cswap", "sx", "sxdg", "csx", "c3x", "c3sx", "rccx"):
        return False
    return None


_OPS = {}


def predicted_gates(path, k, q, x):
    """(root, recursive) from the QASM file, or None."""
    if path not in _OPS:
        _OPS[path] = gen_chain.qasm_ops(path)[1]
    root = 0
    for name, _ in _OPS[path]:
        m = in_group(name, k, q, x)
        if m is None:
            return None
        root += 1 if m else 0
    return root, len(_OPS[path]) - root


def cmp_fields(lo, hi, exact):
    """Compare the counts of a smaller group (lo) with a larger one (hi): equal (exact) or hi <= lo.
    Returns (ok, detail)."""
    bad = []
    for f in ("final_nodes", "quasi_total", "max_nodes", "max_nodes_quasi"):
        a, b = lo.get(f), hi.get(f)
        if a is None or b is None or a < 0 or b < 0:
            continue
        if (b != a) if exact else (b > a):
            bad.append("%s %s -> %s" % (f, a, b))
    for f in ("stored", "quasi"):
        a, b = lo[f], hi[f]
        if len(a) != len(b):
            bad.append("%s length %d vs %d" % (f, len(a), len(b)))
            continue
        lv = [i for i, (u, v) in enumerate(zip(a, b)) if ((v != u) if exact else (v > u))]
        if lv:
            bad.append("%s levels %s: %s -> %s" % (f, lv[:6], [a[i] for i in lv[:6]], [b[i] for i in lv[:6]]))
    if bad:
        return False, "; ".join(bad)
    eq = all(lo.get(f) == hi.get(f) for f in ("final_nodes", "stored", "quasi"))
    return True, "final %s -> %s, quasi %s -> %s, max %s -> %s%s" % (
        lo["final_nodes"], hi["final_nodes"], lo["quasi_total"], hi["quasi_total"], lo["max_nodes"], hi["max_nodes"],
        " (equal)" if eq else "")


def r4(cid, fin, fl):
    """The finished arms that read their points from a finished sampling arm, against it."""
    js = {a: runner_json(fin[a]) for a in fl}
    src = {a: ((fin[a].get("meta") or {}).get("params") or {}).get("points") for a in fl}
    samplers = [a for a in fl if src[a] == "sample" and js[a] is not None and "amp_values" in js[a]]
    if not samplers:
        return [m7_lib.verdict(FAM, "R4", SRC_R4, "na", m7_lib.NA, key(cid, ",".join(fl)), "no finished sampling arm")]
    out = []
    for r0 in samplers:
        jid = fin[r0].get("job")
        readers = [a for a in fl if src[a] == jid]
        if not readers:
            continue
        pts0 = js[r0].get("amp_points")
        v0 = [complex(*v) for v in js[r0]["amp_values"]]
        p0 = js[r0]["statistics"].get("first_qubit_measurement_prob")
        nz = sum(1 for x in v0 if abs(x) > 0)
        bad = []
        worst = 0.0
        pworst = 0.0
        for a in readers:
            ja = js[a]
            if ja is None or "amp_values" not in ja:
                bad.append("%s: no amplitudes in its JSON" % a)
                continue
            if ja.get("amp_points") != pts0:
                bad.append("%s: other points" % a)
                continue
            v = [complex(*x) for x in ja["amp_values"]]
            if len(v) != len(v0):
                bad.append("%s: %d values vs %d" % (a, len(v), len(v0)))
                continue
            d = max((abs(x - y) / max(1.0, abs(x)) for x, y in zip(v0, v)), default=0.0)
            worst = max(worst, d)
            if d > AMP_TOL:
                bad.append("%s: amplitude diff %.3g" % (a, d))
            p = ja["statistics"].get("first_qubit_measurement_prob")
            if p is None or p0 is None or abs(p - p0) > P0_TOL:
                bad.append("%s: P(q0=0) %s vs %s" % (a, p, p0))
            else:
                pworst = max(pworst, abs(p - p0))
        det = "%s's %d points (%d nonzero) vs %s: max diff %.3g, P(q0=0) diff %.3g%s" % (
            r0, len(v0), nz, ",".join(readers), worst, pworst, "; " + "; ".join(bad) if bad else "")
        if bad:
            out.append(m7_lib.verdict(FAM, "R4", SRC_R4, "relational", m7_lib.MISSED, key(cid, r0), det))
        elif nz == 0:
            out.append(m7_lib.verdict(FAM, "R4", SRC_R4, "na", m7_lib.NA, key(cid, r0), "vacuous: " + det))
        else:
            out.append(m7_lib.verdict(FAM, "R4", SRC_R4, "relational", m7_lib.MET, key(cid, r0), det))
    return out


def chain(records):
    out = []
    by_cid = {}
    for r in records:
        by_cid.setdefault(cid_of(r), {})[arm_of(r)] = r
    for cid in sorted(by_cid, key=str):
        arms = by_cid[cid]
        fin = {a: r for a, r in arms.items() if r.get("status") == m7_lib.FINISHED and malformed(r) is None}
        present = [a for a in CHAIN if a in arms]
        fl = [a for a in CHAIN if a in fin]
        # R1
        if "pauli" in arms and "g02x" in arms:
            if "pauli" in fin and "g02x" in fin:
                ok, det = cmp_fields(counts(fin["pauli"]), counts(fin["g02x"]), True)
                out.append(m7_lib.verdict(FAM, "R1", SRC_R1, "relational", m7_lib.MET if ok else m7_lib.MISSED,
                                          key(cid, "pauli=g02x"), det))
            else:
                nf = [a for a in ("pauli", "g02x") if a not in fin]
                out.append(m7_lib.verdict(FAM, "R1", SRC_R1, "relational", m7_lib.NOT_FIN, key(cid, "pauli=g02x"),
                                          "not finished (or malformed): %s" % ",".join(nf)))
        # R2: consecutive finished members of the chain
        for i in range(len(fl) - 1):
            lo, hi = fl[i], fl[i + 1]
            skipped = [a for a in present if CHAIN.index(lo) < CHAIN.index(a) < CHAIN.index(hi)]
            ok, det = cmp_fields(counts(fin[lo]), counts(fin[hi]), False)
            if skipped:
                det += " [bridged over %s]" % ",".join(skipped)
            out.append(m7_lib.verdict(FAM, "R2", SRC_R2, "relational", m7_lib.MET if ok else m7_lib.MISSED,
                                      key(cid, "%s>=%s" % (lo, hi)), det))
        for a in present:
            if a not in fin:
                out.append(not_finished("R2", SRC_R2, "relational", arms[a]))
        # R3: norms
        if fl:
            norms = {a: (fin[a].get("extra") or {}).get("norm") for a in fl}
            bad = [a for a, v in norms.items() if v is None or abs(v - 1.0) > NORM_ONE_TOL]
            ref = norms[fl[0]]
            bad += [a for a, v in norms.items() if v is not None and ref is not None and
                    abs(v - ref) > NORM_TOL * max(1.0, abs(ref))]
            if len(fl) >= 2 or bad:
                out.append(m7_lib.verdict(FAM, "R3", SRC_R3, "relational", m7_lib.MISSED if bad else m7_lib.MET,
                                          key(cid, ",".join(fl)), "norms %s%s" % (
                                              json.dumps({a: norms[a] for a in fl}),
                                              " bad %s" % sorted(set(bad)) if bad else "")))
        # R4: amplitudes and P(q0 = 0), each arm against the arm whose points it read
        if len(fl) >= 2:
            out += r4(cid, fin, fl)
        # R5: root-label vs recursive gates
        for a in present:
            if a == "pauli":
                continue
            r = arms[a]
            if a not in fin:
                out.append(not_finished("R5", SRC_R5, "exact", r))
                continue
            g = r.get("group") or {}
            pred = predicted_gates(r.get("instance"), g.get("k"), g.get("q"), g.get("x"))
            b = build(r)
            if pred is None:
                out.append(m7_lib.verdict(FAM, "R5", SRC_R5, "na", m7_lib.NA, key(cid, a), "angle gate in the circuit"))
                continue
            got = (b.get("root_label_gates"), b.get("recursive_gates"))
            ok = tuple(pred) == tuple(got)
            out.append(m7_lib.verdict(FAM, "R5", SRC_R5, "exact", m7_lib.MET if ok else m7_lib.MISSED, key(cid, a),
                                      "root/recursive want %d/%d got %s/%s" % (pred[0], pred[1], got[0], got[1])))
    return out


FAMILIES = {
    "chain": chain,
}
