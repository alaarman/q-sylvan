#!/usr/bin/env python3
"""Collect the runs of gate_m8.py: the precondition P0, the rules R1-R3, the metrics and the verdict.

  python3 -I -B gate_collect.py DIR [--json OUT] [--ds-verdicts FILE] [--rules r1=on,r2=off,...]
  python3 -I -B gate_collect.py --selftest

DIR is gate_m8.py's --root. The rules are those of DIR/rules.json unless --rules overrides some
(to read the same runs under another rule). Every comparison reads the runs' own JSON (the -j file
in m7_run.py's logs), since m7_run.py's records keep no amplitudes.

P0 (design 7.2). A mismatch is:
- k0 against Pauli (same points): final_nodes, max_nodes, final_level_stored, final_level_quasi,
  final_nodes_quasi, final_width, max_width or t_count differ; the norm differs by more than
  1e-12 max(1, |norm|), P(q0 = 0) by more than 1e-9, an amplitude a by more than 1e-12 max(1, |a|),
  or the points differ;
- k0 against sparse, same arguments: any JSON field but simulation_time and glimdd_algebra (and
  glimdd_algebra must read k0 and sparse);
- sparse against the reference runner: any JSON field but simulation_time;
- (0,8,X) against Pauli: more peak nodes (max_nodes) than Pauli, or (0,8,X)'s amplitudes at k0's
  points differ from k0's as above.
A run that did not finish is listed, never a mismatch. P0(b) also reports the finish fraction and
the non-trivial fraction (k0's peak above n nodes, i.e. some prefix state was no product of one node
per level).

Classification (P1, redo). An arm finishes a circuit at 1 worker if its run (the redo's, if there
is one) finished within the 1800 s cap and, under C with R1, agrees with its own arm's D run: norm
within 1e-9 relative, each of the 32 amplitudes within 1e-9 max|amp_D|. A table-full run did not
finish. R2 (early stop): over P1's paired times, both arms finished, Pauli >= 0.5 s, either
configuration has geomean >= 1.375, p90 >= 1.625 or max >= 2.5 (the thresholds plus 25%).

Metrics per configuration (C-1w, C-8w, D-1w, D-8w) over the circuits both arms finish correctly
with Pauli >= 0.5 s: geomean, p90 (nearest rank) and max of glimdd/Pauli time (simulation_time with
R4, process wall time without; the median of the timed repeats; at 1 worker P1's paired times when
P4 did not run), geomean of the max-RSS ratio, and the correct finishes per arm (R3: without the
circuits neither arm finished at 1 worker; R1b: C's count beside the verdict, not in it).
Replace only if geomean <= 1.10, p90 <= 1.30, max <= 2.0, RSS <= 1.25 and glimdd finishes no fewer
circuits, in all four configurations, P0 passed and R2 did not stop early; otherwise keep both.

The success test (7.5), phase s: (i) (0,8,X)'s peak nodes <= Pauli's on every T-heavy circuit both
finish (a violation is a bug); (ii) median time <= Pauli's on each T-heavy orig circuit with Pauli
>= 0.5 s, and the count within 1.10, other sets reported only; (iii) from --ds-verdicts (the
m7_collect.py --json of the D|S> family rerun): no D row missed.

Also printed: per timed phase the starts, how many were waived (started above the load limit after
gate_m8.py's --load-wait-max) and the highest 1-minute load at a start; a verdict from waived starts
is no quiet-host verdict. The caps (finish within the timed cap, the redo window) are read from
DIR/rules.json. Exit 0, or 1 when P0 has a mismatch. Standard library only.
"""
import argparse
import json
import math
import os
import statistics
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import m7_lib  # noqa: E402

RULES = ("r1", "r1b", "r2", "r3", "r4")
LIMITS = {"geomean": 1.10, "p90": 1.30, "max": 2.0, "rss": 1.25}
EARLY = {k: v * 1.25 for k, v in LIMITS.items() if k != "rss"}
COUNTS = ("final_nodes", "max_nodes", "final_level_stored", "final_level_quasi", "final_nodes_quasi",
          "final_width", "max_width", "t_count")
CAP_FINISH = 1800.0
REDO = (1600.0, 2000.0)
MIN_PAULI_S = 0.5


def jid(phase, cfg, workers, arm, cid, rep):
    return "%s__%s__w%d__%s__%s__r%d" % (phase, cfg, workers, arm, cid, rep)


def geomean(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs))


def p90(xs):
    s = sorted(xs)
    return s[min(len(s) - 1, int(math.ceil(0.9 * len(s))) - 1)]


def amps(d):
    return [complex(*v) for v in d.get("amp_values", [])]


def flatten(d, pre=""):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update(flatten(v, pre + k + "."))
        else:
            out[pre + k] = v
    return out


def json_diff(a, b, skip):
    fa, fb = flatten(a), flatten(b)
    return sorted(k for k in set(fa) | set(fb) if k.split(".")[-1] not in skip and fa.get(k, "<none>") != fb.get(k, "<none>"))


def agree_exact(a, b):
    """k0 against Pauli (or any two arms of one state at the same points): the list of what differs."""
    sa, sb = a["statistics"], b["statistics"]
    out = [k for k in COUNTS if sa.get(k) != sb.get(k)]
    if abs(sa["norm"] - sb["norm"]) > 1e-12 * max(1.0, abs(sa["norm"])):
        out.append("norm")
    if abs(sa["first_qubit_measurement_prob"] - sb["first_qubit_measurement_prob"]) > 1e-9:
        out.append("p0")
    out += amp_diff(a, b)
    return out


def amp_diff(a, b):
    if a.get("amp_points") != b.get("amp_points"):
        return ["amp_points"]
    if any(abs(x - y) > 1e-12 * max(1.0, abs(x)) for x, y in zip(amps(a), amps(b))):
        return ["amp_values"]
    return []


class Collect:
    def __init__(self, root, rules=None):
        self.root = root
        meta = {}
        p = os.path.join(root, "rules.json")
        if os.path.exists(p):
            with open(p) as f:
                meta = json.load(f)
        self.rules = dict(meta.get("rules") or {r: True for r in RULES})
        # the caps gate_m8.py ran with: finished means within the timed cap; a P1 run that ended in
        # (timed - (p1 - timed), p1] is redone (1600 and 2000 s at the defaults)
        caps = meta.get("caps") or {}
        self.cap_finish = float(caps.get("timed", CAP_FINISH))
        p1cap = float(caps.get("p1", REDO[1]))
        self.redo = (self.cap_finish - (p1cap - self.cap_finish), p1cap)
        if rules:
            self.rules.update(rules)
        self.res = {}
        for ph in ("p0a", "p0b", "p1", "redo", "p3", "p4", "s"):
            f = os.path.join(root, ph, "results.jsonl")
            self.res[ph] = {r["job"]: r for r in m7_lib.read_jsonl([f])} if os.path.exists(f) else {}
        self._json = {}

    # --- records and their JSON ----------------------------------------------------------------

    def rec(self, phase, j):
        return self.res[phase].get(j)

    def fin(self, phase, j):
        r = self.rec(phase, j)
        return r is not None and r.get("status") == m7_lib.FINISHED

    def data(self, phase, j):
        if (phase, j) not in self._json:
            r = self.rec(phase, j)
            path = None
            if r is not None and "-j" in r.get("argv", []):
                path = r["argv"][r["argv"].index("-j") + 1]
            d = None
            if path and os.path.exists(path):
                with open(path) as f:
                    d = json.load(f)
            self._json[(phase, j)] = d
        return self._json[(phase, j)]

    def secs(self, phase, j):
        r = self.rec(phase, j)
        if self.rules["r4"]:
            d = self.data(phase, j)
            return d["statistics"]["simulation_time"] if d else None
        return r.get("wall_outer_s")

    # --- P0 ------------------------------------------------------------------------------------

    def p0(self):
        out = {"mismatches": [], "unfinished": [], "pairs": {}}

        def cmp(kind, pa, ja, pb, jb, how):
            if not (self.fin(pa, ja) and self.fin(pb, jb)):
                miss = [x for p, x in ((pa, ja), (pb, jb)) if self.rec(p, x) is not None and not self.fin(p, x)]
                out["unfinished"] += [(kind, x, self.rec(p, x).get("status")) for p, x in ((pa, ja), (pb, jb))
                                      if x in miss]
                return None
            a, b = self.data(pa, ja), self.data(pb, jb)
            if a is None or b is None:
                out["mismatches"].append((kind, ja, jb, ["no JSON"]))
                return False
            d = how(a, b)
            out["pairs"][kind] = out["pairs"].get(kind, 0) + 1
            if d:
                out["mismatches"].append((kind, ja, jb, d))
            return not d

        def k0_sparse(a, b):
            d = json_diff(a, b, {"simulation_time", "glimdd_algebra"})
            if a["statistics"].get("glimdd_algebra") != "k0" or b["statistics"].get("glimdd_algebra") != "sparse":
                d.append("glimdd_algebra not k0/sparse")
            return d

        def g08x(a, b):
            """a = (0,8,X), b = Pauli."""
            d = []
            if a["statistics"]["max_nodes"] > b["statistics"]["max_nodes"]:
                d.append("peak %d > %d" % (a["statistics"]["max_nodes"], b["statistics"]["max_nodes"]))
            return d

        ra = self.res["p0a"]
        cids = sorted({r["meta"]["params"]["cid"] for r in ra.values()})
        for c in cids:
            j = lambda arm, tag="": "p0a__%s__%s%s" % (c, arm, tag)  # noqa: E731
            for tag in ("", "__retry"):
                p = j("pauli", tag) if j("pauli", tag) in ra else j("pauli")
                k = j("k0", tag) if j("k0", tag) in ra else j("k0")
                if tag and j("pauli", tag) not in ra and j("k0", tag) not in ra:
                    continue
                cmp("p0a k0/pauli" + tag, "p0a", k, "p0a", p, agree_exact)
                if j("sparse", tag) in ra:
                    cmp("p0a k0/sparse" + tag, "p0a", k, "p0a", j("sparse", tag), k0_sparse)
                if j("ref", tag) in ra:
                    cmp("p0a sparse/ref" + tag, "p0a", j("sparse", tag), "p0a", j("ref", tag),
                        lambda a, b: json_diff(a, b, {"simulation_time"}))
            if j("k0", "__small") in ra:
                if cmp("p0a k0/sparse small tables", "p0a", j("k0", "__small"), "p0a", j("sparse", "__small"), k0_sparse):
                    d = self.data("p0a", j("k0", "__small"))
                    if d["statistics"].get("limdd_collections", 0) >= 1:
                        out["pairs"]["p0a small tables with a collection"] = \
                            out["pairs"].get("p0a small tables with a collection", 0) + 1
            for tag in ("__gc", "__gc4", "__gc6"):
                if j("k0", tag) not in ra:
                    continue
                if cmp("p0a k0/sparse collecting tables", "p0a", j("k0", tag), "p0a", j("sparse", tag), k0_sparse):
                    d = self.data("p0a", j("k0", tag))
                    if d["statistics"].get("limdd_collections", 0) >= 1:
                        out["pairs"]["p0a collecting tables with a collection"] = \
                            out["pairs"].get("p0a collecting tables with a collection", 0) + 1
        rb = self.res["p0b"]
        seeds = sorted({r["meta"]["params"]["cid"] for r in rb.values()})
        fin4 = nontriv = 0
        for c in seeds:
            j = lambda arm, w=1: "p0b__%s__%s__w%d" % (c, arm, w)  # noqa: E731
            cmp("p0b k0/pauli w1", "p0b", j("k0"), "p0b", j("pauli"), agree_exact)
            cmp("p0b k0/sparse w1", "p0b", j("k0"), "p0b", j("sparse"), k0_sparse)
            cmp("p0b g08x peak", "p0b", j("g08x"), "p0b", j("pauli"), g08x)
            cmp("p0b g08x/k0 amplitudes", "p0b", j("g08x"), "p0b", j("k0"), amp_diff)
            if j("k0", 8) in rb:
                cmp("p0b k0/pauli w8", "p0b", j("k0", 8), "p0b", j("pauli", 8), agree_exact)
            if all(self.fin("p0b", j(a)) for a in ("k0", "pauli", "sparse", "g08x")):
                fin4 += 1
                d = self.data("p0b", j("k0"))
                if d["statistics"]["max_nodes"] > d["statistics"]["n_qubits"]:
                    nontriv += 1
        out["p0b"] = {"circuits": len(seeds), "all four arms finished": fin4, "non-trivial": nontriv}
        out["p0a_circuits"] = len(cids)
        # (0,8,X) peak over p0a is in s and the chain; P0(c) here is p0b's.
        out["pass"] = not out["mismatches"]
        return out

    # --- classification ------------------------------------------------------------------------

    def agrees_with_d(self, phase, j, arm, cid):
        """R1: a C run against its own arm's P1 D run at the same points."""
        dd = self.data("p1", jid("p1", "D", 1, arm, cid, 1))
        dc = self.data(phase, j)
        if dd is None or dc is None or dd.get("amp_points") != dc.get("amp_points"):
            return False
        nd, nc = dd["statistics"]["norm"], dc["statistics"]["norm"]
        if abs(nc - nd) > 1e-9 * abs(nd):
            return False
        ad, ac = amps(dd), amps(dc)
        top = max((abs(x) for x in ad), default=0.0)
        return len(ad) == len(ac) and all(abs(x - y) <= 1e-9 * top for x, y in zip(ad, ac))

    def correct(self, phase, j, cfg, arm, cid, cap=None):
        r = self.rec(phase, j)
        if r is None or r.get("status") != m7_lib.FINISHED:
            return False
        if cap is not None and r.get("wall_outer_s", 0) > cap:
            return False
        if cfg == "C" and self.rules["r1"]:
            return self.agrees_with_d(phase, j, arm, cid)
        return True

    def p1_cids(self):
        return sorted({r["meta"]["params"]["cid"] for r in self.res["p1"].values()})

    def needs_redo(self, cfg, arm, cid):
        r = self.rec("p1", jid("p1", cfg, 1, arm, cid, 1))
        return bool(self.rules["r4"] and r is not None and self.redo[0] < r.get("wall_outer_s", 0) <= self.redo[1])

    def finished_1w(self, cfg, cid):
        out = {}
        for arm in ("pauli", "glimdd"):
            jr = jid("redo", cfg, 1, arm, cid, 1)
            if jr in self.res["redo"]:
                out[arm] = self.correct("redo", jr, cfg, arm, cid)
            else:
                out[arm] = self.correct("p1", jid("p1", cfg, 1, arm, cid, 1), cfg, arm, cid, cap=self.cap_finish)
        return out

    def ratios(self, pairs):
        rs = [g / p for p, g in pairs if p is not None and g is not None and p >= MIN_PAULI_S and p > 0 and g > 0]
        if not rs:
            return None
        return {"pairs": len(rs), "geomean": geomean(rs), "p90": p90(rs), "max": max(rs)}

    def p1_ratios(self, cfg):
        pairs = []
        for cid in self.p1_cids():
            f = self.finished_1w(cfg, cid)
            if f["pauli"] and f["glimdd"]:
                pairs.append((self.secs("p1", jid("p1", cfg, 1, "pauli", cid, 1)),
                              self.secs("p1", jid("p1", cfg, 1, "glimdd", cid, 1))))
        return self.ratios(pairs)

    def early_stop_reason(self):
        why = []
        for cfg in ("D", "C"):
            m = self.p1_ratios(cfg)
            if m is None:
                continue
            for k, lim in EARLY.items():
                if m[k] >= lim:
                    why.append("%s %s %.2f >= %.3f" % (cfg, k, m[k], lim))
        return why

    def early_stop(self):
        return bool(self.rules["r2"] and self.early_stop_reason())

    # --- metrics -------------------------------------------------------------------------------

    def timed(self, cfg, workers, arm, cid):
        """(median time, median RSS kB, all repeats correct) of the timed runs, or None if there are none."""
        if workers == 1:
            runs = [("p4", jid("p4", cfg, 1, arm, cid, r)) for r in (1, 2, 3)]
            if not self.rules["r4"]:
                runs = [("p1", jid("p1", cfg, 1, arm, cid, 1))] + runs[1:]
            runs = [(p, j) for p, j in runs if j in self.res[p]]
            if not runs and self.rules["r4"]:
                runs = [("p1", jid("p1", cfg, 1, arm, cid, 1))] if jid("p1", cfg, 1, arm, cid, 1) in self.res["p1"] else []
        else:
            runs = [("p3", jid("p3", cfg, workers, arm, cid, r)) for r in (1, 2, 3)]
            runs = [(p, j) for p, j in runs if j in self.res[p]]
        if not runs:
            return None
        ok = all(self.correct(p, j, cfg, arm, cid, cap=self.cap_finish) for p, j in runs)
        ts = [self.secs(p, j) for p, j in runs]
        rss = [self.rec(p, j).get("max_rss_kb") for p, j in runs]
        if not ok or None in ts:
            return (None, None, False)
        return (statistics.median(ts), statistics.median([x for x in rss if x]), True)

    def metrics(self, cfg, workers):
        cids = self.p1_cids()
        pairs, rss, fins = [], [], {"pauli": 0, "glimdd": 0}
        counted = 0
        for cid in cids:
            f1 = self.finished_1w(cfg, cid)
            if self.rules["r3"] and not any(f1.values()):
                continue
            counted += 1
            t = {arm: self.timed(cfg, workers, arm, cid) for arm in ("pauli", "glimdd")}
            for arm in fins:
                if workers == 1:
                    fins[arm] += bool(f1[arm])
                else:
                    fins[arm] += bool(t[arm] and t[arm][2])
            if all(t[a] and t[a][2] for a in t):
                pairs.append((t["pauli"][0], t["glimdd"][0]))
                if t["pauli"][0] >= MIN_PAULI_S and t["pauli"][1] and t["glimdd"][1]:
                    rss.append(t["glimdd"][1] / t["pauli"][1])
        m = self.ratios(pairs) or {"pairs": 0}
        m["rss"] = geomean(rss) if rss else None
        m["finished"] = fins
        m["circuits"] = counted
        fails = []
        for k in ("geomean", "p90", "max", "rss"):
            if m.get(k) is None:
                fails.append("%s: no data" % k)
            elif m[k] > LIMITS[k]:
                fails.append("%s %.3f > %.2f" % (k, m[k], LIMITS[k]))
        count_inside = not (cfg == "C" and self.rules["r1b"])
        if fins["glimdd"] < fins["pauli"]:
            fails.append("finishes %d < %d%s" % (fins["glimdd"], fins["pauli"], "" if count_inside else " (reported only, R1b)"))
        m["fails"] = [x for x in fails if count_inside or not x.startswith("finishes")]
        m["notes"] = [x for x in fails if not count_inside and x.startswith("finishes")]
        m["times_from"] = ("P4 medians" if any(j.startswith("p4__%s__w1__" % cfg) for j in self.res["p4"])
                           else "P1 paired times") if workers == 1 else "P3 medians"
        return m

    def verdict(self, p0=None):
        if p0 is not None and not p0["pass"]:
            return "precondition failed: %d mismatches" % len(p0["mismatches"])
        if self.early_stop():
            return "keep both (R2 early stop: %s)" % "; ".join(self.early_stop_reason())
        bad = []
        for cfg in ("C", "D"):
            for w in (1, 8):
                m = self.metrics(cfg, w)
                if m["fails"]:
                    bad.append("%s-%dw: %s" % (cfg, w, ", ".join(m["fails"])))
        return "replace" if not bad else "keep both (%s)" % "; ".join(bad)

    # --- success test ----------------------------------------------------------------------------

    def success(self, ds_verdicts=None):
        rs = self.res["s"]
        cids = sorted({r["meta"]["params"]["cid"] for r in rs.values()})
        rows, peak_bad, judged, met, within = [], [], 0, 0, 0
        for cid in cids:
            par = next(r["meta"]["params"] for r in rs.values() if r["meta"]["params"]["cid"] == cid)
            t, peak = {}, {}
            for arm in ("pauli", "g08x"):
                js = [jid("s", "D", 1, arm, cid, r) for r in (1, 2, 3)]
                ok = [j for j in js if self.fin("s", j)]
                t[arm] = statistics.median([self.secs("s", j) for j in ok]) if ok and len(ok) == len(
                    [j for j in js if j in rs]) else None
                peak[arm] = max((self.data("s", j)["statistics"]["max_nodes"] for j in ok), default=None)
            row = {"cid": cid, "set": par["set"], "t_count": par["t"], "pauli_s": t["pauli"], "g08x_s": t["g08x"],
                   "peak_pauli": peak["pauli"], "peak_g08x": peak["g08x"]}
            if peak["pauli"] is not None and peak["g08x"] is not None and peak["g08x"] > peak["pauli"]:
                peak_bad.append(cid)
            if t["pauli"] and t["g08x"]:
                row["ratio"] = t["g08x"] / t["pauli"]
                if par["set"] == "orig" and t["pauli"] >= MIN_PAULI_S:
                    judged += 1
                    met += row["ratio"] <= 1.0
                    within += row["ratio"] <= 1.10
                    row["judged"] = True
            rows.append(row)
        out = {"rows": rows, "i_peak_violations": peak_bad, "ii_judged": judged, "ii_met": met, "ii_within_1.10": within}
        if ds_verdicts:
            with open(ds_verdicts) as f:
                vs = [v for v in json.load(f) if v["family"] == "ds"]
            out["iii_ds"] = {s: sum(1 for v in vs if v["status"] == s) for s in (m7_lib.MET, m7_lib.MISSED, m7_lib.NA,
                                                                                 m7_lib.NOT_FIN)}
            out["iii_met"] = out["iii_ds"][m7_lib.MISSED] == 0 and out["iii_ds"][m7_lib.MET] > 0
        return out


def fmt(m):
    if m.get("geomean") is None:
        return "pairs 0"
    return "pairs %d geomean %.2f p90 %.2f max %.2f rss %s" % (m["pairs"], m["geomean"], m["p90"], m["max"],
                                                              "-" if m.get("rss") is None else "%.3f" % m["rss"])


def report(root, rules, ds, out_json):
    col = Collect(root, rules)
    rep = {"rules": col.rules}
    print("rules: %s" % ", ".join("%s %s" % (k.upper(), "on" if v else "off") for k, v in sorted(col.rules.items())))
    starts = {}
    for ph in ("p1", "redo", "p3", "p4", "s"):
        f = os.path.join(root, ph, "starts.jsonl")
        if os.path.exists(f):
            st = m7_lib.read_jsonl([f])
            starts[ph] = {"starts": len(st), "waived": sum(1 for x in st if x.get("waived")),
                          "max_load1": max((x.get("load1", 0) for x in st), default=0)}
    if starts:
        rep["starts"] = starts
        print("starts (load waits): %s" % "; ".join("%s %d, %d waived, max load %.2f" % (
            ph, v["starts"], v["waived"], v["max_load1"]) for ph, v in starts.items()))
    p0 = None
    if col.res["p0a"] or col.res["p0b"]:
        p0 = col.p0()
        rep["p0"] = p0
        print("P0: %s; compared pairs %s" % ("pass" if p0["pass"] else "FAIL", json.dumps(p0["pairs"], sort_keys=True)))
        print("P0(a): %d circuits; P0(b): %s" % (p0["p0a_circuits"], json.dumps(p0["p0b"], sort_keys=True)))
        un = {}
        for kind, j, st in p0["unfinished"]:
            un.setdefault(kind, set()).add((j, st))
        for kind in sorted(un):
            print("  not finished (%s): %d runs: %s" % (kind, len(un[kind]), ", ".join(
                "%s %s" % (j.split("__")[1], s) for j, s in sorted(un[kind])[:12])))
        for mm in p0["mismatches"][:40]:
            print("  MISMATCH %s: %s vs %s: %s" % mm)
    if col.res["p1"]:
        rep["p1"] = {cfg: col.p1_ratios(cfg) for cfg in ("D", "C")}
        for cfg in ("D", "C"):
            fin = {"pauli": 0, "glimdd": 0}
            for cid in col.p1_cids():
                for a, v in col.finished_1w(cfg, cid).items():
                    fin[a] += v
            print("P1 %s: finished pauli %d glimdd %d of %d; ratios %s" % (
                cfg, fin["pauli"], fin["glimdd"], len(col.p1_cids()), fmt(rep["p1"][cfg] or {})))
        rep["early_stop"] = col.early_stop_reason()
        print("R2 early stop: %s" % ("; ".join(rep["early_stop"]) or "no") + ("" if col.rules["r2"] else " (R2 off)"))
        rep["metrics"] = {}
        for cfg in ("C", "D"):
            for w in (1, 8):
                m = col.metrics(cfg, w)
                rep["metrics"]["%s-%dw" % (cfg, w)] = m
                print("%s-%dw (%s): %s; finished %s of %d%s%s" % (
                    cfg, w, m["times_from"], fmt(m), json.dumps(m["finished"], sort_keys=True), m["circuits"],
                    "; FAILS " + ", ".join(m["fails"]) if m["fails"] else "",
                    "; " + ", ".join(m["notes"]) if m["notes"] else ""))
        rep["verdict"] = col.verdict(p0)
        print("VERDICT: %s" % rep["verdict"])
    if col.res["s"]:
        s = col.success(ds)
        rep["success"] = s
        for r in s["rows"]:
            print("  S %-45s t %4d pauli %s g08x %s ratio %s peak %s/%s%s" % (
                r["cid"], r["t_count"], r["pauli_s"], r["g08x_s"], "%.2f" % r["ratio"] if "ratio" in r else "-",
                r["peak_pauli"], r["peak_g08x"], " judged" if r.get("judged") else ""))
        print("S: (i) peak violations %s; (ii) %d of %d judged orig circuits at or below Pauli, %d within 1.10%s" % (
            s["i_peak_violations"] or "none", s["ii_met"], s["ii_judged"], s["ii_within_1.10"],
            "; (iii) D|S> %s: %s" % ("met" if s["iii_met"] else "NOT met", s["iii_ds"]) if "iii_ds" in s else ""))
    if out_json:
        with open(out_json, "w") as f:
            json.dump(rep, f, indent=1, sort_keys=True, default=list)
    return 1 if p0 is not None and not p0["pass"] else 0


# --- self-test ---------------------------------------------------------------------------------

def selftest():
    """Fabricated runs through every verdict path: replace; a metric over its limit; R1 disagreement
    and table-full as not finished; R3 dropping a circuit nobody finished; R2 on and off."""
    def make(root, rules, cases):
        os.makedirs(root, exist_ok=True)
        with open(os.path.join(root, "rules.json"), "w") as f:
            json.dump({"rules": rules}, f)
        for ph, j, st, secs, extra in cases:
            d = os.path.join(root, ph, "logs")
            os.makedirs(d, exist_ok=True)
            js = os.path.join(d, j + ".json")
            stats = {"simulation_time": secs, "norm": extra.get("norm", 1.0), "max_nodes": extra.get("peak", 10),
                     "n_qubits": 4}
            with open(js, "w") as f:
                json.dump({"amp_points": ["0000"], "amp_values": [extra.get("amp", [0.5, 0.0])], "statistics": stats}, f)
            p = j.split("__")
            rec = {"job": j, "status": st, "rc": 0 if st == "finished" else 1, "wall_outer_s": secs + 0.1,
                   "max_rss_kb": extra.get("rss", 1000), "argv": ["x", "-j", js],
                   "meta": {"params": {"cid": p[4], "config": p[1], "arm": p[3], "set": "orig", "t": 300}}}
            m7_lib.append_jsonl(os.path.join(root, ph, "results.jsonl"), rec)

    def runs(cfgs, cids, times, ph="p1", workers=1, reps=(1,), over=None):
        out = []
        for cfg in cfgs:
            for cid in cids:
                for arm in ("pauli", "glimdd"):
                    for r in reps:
                        key = (ph, cfg, cid, arm)
                        st, extra = (over or {}).get(key, ("finished", {}))
                        out.append((ph, jid(ph, cfg, workers, arm, cid, r), st, times[arm], extra))
        return out

    on = {r: True for r in RULES}
    cids = ["c1", "c2", "c3"]
    good = {"pauli": 1.0, "glimdd": 1.05}
    slow = {"pauli": 1.0, "glimdd": 3.0}
    checks = []
    with tempfile.TemporaryDirectory() as t:
        # 1. replace: every config within the limits
        r = os.path.join(t, "replace")
        make(r, on, runs("DC", cids, good) + runs("DC", cids, good, "p4", 1, (1, 2, 3)) +
             runs("DC", cids, good, "p3", 8, (1, 2, 3)))
        checks.append(("replace", Collect(r).verdict(), "replace"))
        # 2. R2 on: P1 slow -> early stop; R2 off: the metrics fail
        r = os.path.join(t, "slow")
        make(r, on, runs("DC", cids, slow) + runs("DC", cids, slow, "p3", 8, (1,)))
        checks.append(("R2 on", Collect(r).verdict()[:26], "keep both (R2 early stop: "))
        v = Collect(r, {"r2": False}).verdict()
        checks.append(("R2 off", v.startswith("keep both (C-1w: geomean 3.000"), True))
        # 3. R1: a C run whose norm disagrees with its D run is not finished; off, it is
        r = os.path.join(t, "r1")
        make(r, on, runs("DC", cids, good, over={("p1", "C", "c2", "glimdd"): ("finished", {"norm": 0.5})}))
        checks.append(("R1 on", Collect(r).finished_1w("C", "c2"), {"pauli": True, "glimdd": False}))
        checks.append(("R1 off", Collect(r, {"r1": False}).finished_1w("C", "c2"), {"pauli": True, "glimdd": True}))
        m = Collect(r).metrics("C", 1)
        checks.append(("R1b count beside", (m["fails"], m["notes"][:1]), ([], ["finishes 2 < 3 (reported only, R1b)"])))
        checks.append(("R1b off count inside", Collect(r, {"r1b": False}).metrics("C", 1)["fails"], ["finishes 2 < 3"]))
        # 4. table-full is not finished; R3 drops a circuit neither arm finished
        r = os.path.join(t, "r3")
        make(r, on, runs("DC", cids, good, over={("p1", "D", "c3", "pauli"): ("table-full", {}),
                                                 ("p1", "D", "c3", "glimdd"): ("timeout", {})}))
        checks.append(("table-full", Collect(r).finished_1w("D", "c3"), {"pauli": False, "glimdd": False}))
        checks.append(("R3 on", Collect(r).metrics("D", 1)["circuits"], 2))
        checks.append(("R3 off", Collect(r, {"r3": False}).metrics("D", 1)["circuits"], 3))
        # 5. a P1 run that ended in (1600, 2000] s wants a redo; R4 off: wall time is the measure
        r = os.path.join(t, "redo")
        make(r, on, runs("D", ["c1"], {"pauli": 1700.0, "glimdd": 10.0}))
        checks.append(("redo", (Collect(r).needs_redo("D", "pauli", "c1"), Collect(r).needs_redo("D", "glimdd", "c1")),
                       (True, False)))
        checks.append(("R4 off", Collect(r, {"r4": False}).secs("p1", jid("p1", "D", 1, "glimdd", "c1", 1)), 10.1))
    bad = [(n, got, want) for n, got, want in checks if got != want]
    for n, got, want in checks:
        print("selftest %-22s %s" % (n, "ok" if (n, got, want) not in bad else "FAILED: got %r, want %r" % (got, want)))
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", nargs="?")
    ap.add_argument("--json")
    ap.add_argument("--ds-verdicts")
    ap.add_argument("--rules", default="", help="override, e.g. r1=off,r2=on")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.root:
        ap.error("DIR is needed")
    rules = {}
    for kv in filter(None, a.rules.split(",")):
        k, v = kv.split("=")
        if k not in RULES or v not in ("on", "off"):
            ap.error("--rules takes r1, r1b, r2, r3, r4 = on or off")
        rules[k] = v == "on"
    return report(a.root, rules, a.ds_verdicts, a.json)


if __name__ == "__main__":
    sys.exit(main())
