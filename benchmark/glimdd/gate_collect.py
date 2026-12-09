#!/usr/bin/env python3
"""Collect the runs of gate_m8.py: the precondition P0, the rules R1-R3, the metrics and the verdict.

  python3 -I -B gate_collect.py DIR [--json OUT] [--ds-verdicts FILE] [--rules r1=on,r2=off,...]
        [--div-tol 1e-9]
  python3 -I -B gate_collect.py --selftest

DIR is gate_m8.py's --root. The rules are those of DIR/rules.json (without one: R1 off, R1b, R2,
R3 and R4 on, gate_m8.py's defaults) unless --rules overrides some (to read the same runs under
another rule). Every comparison reads the runs' own JSON (the -j file in m7_run.py's logs), since
m7_run.py's records keep no amplitudes.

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
is one) finished within the 1800 s cap and, under C with R1 on, agrees with its own arm's D run:
norm within 1e-9 relative, each of the 32 amplitudes within 1e-9 max|amp_D|. With R1 off (the
default) a C run's agreement never changes whether it finished; it is reported (C against D,
below). A table-full run did not finish. R2 (early stop): over P1's paired times, both arms
finished, Pauli >= 0.5 s, either configuration has geomean >= 1.375, p90 >= 1.625 or max >= 2.5
(the thresholds plus 25%).

C against D (float against exact), printed whenever there are C runs, whatever R1 says. Every C
run whose status is finished, in P1, redo, P3 and P4, is compared with its own arm's P1 D run at
1 worker (an exact state does not depend on the worker count), the run whose 32 points it read:
norm error |norm_C - norm_D| / |norm_D|, amplitude error max_i |a_C,i - a_D,i| / max_i |a_D,i|,
divergence the larger of the two. A run diverges significantly if its divergence exceeds
--div-tol (1e-9, R1's tolerance), and collapsed if norm_C <= 1e-6 norm_D. A null (non-finite)
norm or amplitude in the C run diverges, and so does an error that overflows. Points or amplitude
counts that differ from the D run's, or a JSON without a norm, are a reference mismatch. A C run
whose arm has no finished D run has no reference: it sampled its own points, so only its norm is
checked, against the exact norm 1 of a circuit of unitary gates, and a norm off 1 by more than
--div-tol is counted beside the diverging runs. The runner prints the norm with 6 significant
digits, so a norm error is 0 or at least 1e-6 (a norm within about 5e-7 below or 5e-6 above
norm_D reads as equal); the amplitudes carry 17. Per phase, workers and arm: the counts, a
histogram of the divergence by decade [lo, hi) (a divergence of exactly 1e-9 lies in
[1e-9,1e-6) but does not diverge at the default tolerance), every diverging run with its errors
(the 10 worst runs when fewer diverge), every run without a reference with its norm, and every
mismatch; --json holds the same. Each C metric block (and P1's C line) also says how many of the
circuit pairs behind its ratios have a diverging run, in either arm and in each, how many have a
run without a reference (and of those, with a norm off 1), and how many of the finishes it
counts diverge.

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
# R1 is reported, not applied, by default: a C run that diverges from D still counts as finished
DEFAULT_RULES = {"r1": False, "r1b": True, "r2": True, "r3": True, "r4": True}
DIV_TOL = 1e-9
COLLAPSE = 1e-6
DIV_BUCKETS = ((1e-12, "<1e-12"), (1e-9, "[1e-12,1e-9)"), (1e-6, "[1e-9,1e-6)"), (1e-3, "[1e-6,1e-3)"),
               (1.0, "[1e-3,1)"), (float("inf"), ">=1"))
C_PHASES = ("p1", "redo", "p3", "p4")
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


def finite(x):
    return isinstance(x, (int, float)) and math.isfinite(x)


def amps_or_none(d):
    """The amplitudes of a run's JSON; None in place of one the runner printed as null (not finite)."""
    return [complex(v[0], v[1]) if finite(v[0]) and finite(v[1]) else None for v in d.get("amp_values", [])]


def div_bucket(x):
    """The decade of a divergence (None: undefined; not finite: the top one)."""
    if x is None:
        return None
    return next((name for hi, name in DIV_BUCKETS if x < hi), DIV_BUCKETS[-1][1])


class Collect:
    def __init__(self, root, rules=None, div_tol=DIV_TOL):
        self.root = root
        self.div_tol = div_tol
        meta = {}
        p = os.path.join(root, "rules.json")
        if os.path.exists(p):
            with open(p) as f:
                meta = json.load(f)
        self.rules = dict(DEFAULT_RULES, **(meta.get("rules") or {}))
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
        self._div = {}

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

    @staticmethod
    def in_ratio(p, g):
        """Whether a (Pauli, glimdd) time pair enters the ratios."""
        return p is not None and g is not None and p >= MIN_PAULI_S and p > 0 and g > 0

    def ratios(self, pairs):
        rs = [g / p for p, g in pairs if self.in_ratio(p, g)]
        if not rs:
            return None
        return {"pairs": len(rs), "geomean": geomean(rs), "p90": p90(rs), "max": max(rs)}

    def p1_pairs(self, cfg):
        """(cid, Pauli time, glimdd time) of the circuits both arms finished at 1 worker, P1's times."""
        out = []
        for cid in self.p1_cids():
            f = self.finished_1w(cfg, cid)
            if f["pauli"] and f["glimdd"]:
                out.append((cid, self.secs("p1", jid("p1", cfg, 1, "pauli", cid, 1)),
                            self.secs("p1", jid("p1", cfg, 1, "glimdd", cid, 1))))
        return out

    def p1_ratios(self, cfg):
        return self.ratios([(p, g) for _, p, g in self.p1_pairs(cfg)])

    def p1_c_vs_d(self):
        """The C-against-D count over the pairs behind P1's C ratios (R2 reads them)."""
        cl = [(cid, {a: [("p1", jid("p1", "C", 1, a, cid, 1))] for a in ("pauli", "glimdd")})
              for cid, p, g in self.p1_pairs("C") if self.in_ratio(p, g)]
        return self.pair_divergence(cl, [], {})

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

    def timed_runs(self, cfg, workers, arm, cid):
        """The (phase, job) runs behind an arm's timed result."""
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
        return runs

    def finish_runs(self, cfg, arm, cid):
        """The (phase, job) run behind an arm's finish at 1 worker: the redo's, if there is one."""
        jr = jid("redo", cfg, 1, arm, cid, 1)
        return [("redo", jr)] if jr in self.res["redo"] else [("p1", jid("p1", cfg, 1, arm, cid, 1))]

    def timed(self, cfg, workers, arm, cid):
        """(median time, median RSS kB, all repeats correct) of the timed runs, or None if there are none."""
        runs = self.timed_runs(cfg, workers, arm, cid)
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
        ratio_runs, rss_cids, fin_runs = [], [], {"pauli": [], "glimdd": []}
        for cid in cids:
            f1 = self.finished_1w(cfg, cid)
            if self.rules["r3"] and not any(f1.values()):
                continue
            counted += 1
            t = {arm: self.timed(cfg, workers, arm, cid) for arm in ("pauli", "glimdd")}
            for arm in fins:
                if workers == 1:
                    fins[arm] += bool(f1[arm])
                    if f1[arm]:
                        fin_runs[arm].append(self.finish_runs(cfg, arm, cid))
                else:
                    fins[arm] += bool(t[arm] and t[arm][2])
                    if t[arm] and t[arm][2]:
                        fin_runs[arm].append(self.timed_runs(cfg, workers, arm, cid))
            if all(t[a] and t[a][2] for a in t):
                pairs.append((t["pauli"][0], t["glimdd"][0]))
                if self.in_ratio(t["pauli"][0], t["glimdd"][0]):
                    ratio_runs.append((cid, {a: self.timed_runs(cfg, workers, a, cid) for a in t}))
                if t["pauli"][0] >= MIN_PAULI_S and t["pauli"][1] and t["glimdd"][1]:
                    rss.append(t["glimdd"][1] / t["pauli"][1])
                    rss_cids.append(cid)
        m = self.ratios(pairs) or {"pairs": 0}
        m["rss"] = geomean(rss) if rss else None
        m["finished"] = fins
        m["circuits"] = counted
        if cfg == "C":
            # report only: how many of the pairs behind the ratios compare a state that diverged from D
            m["c_vs_d"] = self.pair_divergence(ratio_runs, rss_cids, fin_runs)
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

    # --- C against D (report only) ---------------------------------------------------------------

    def run_params(self, phase, j):
        """(config, workers, arm, cid) of a timed-phase job: its record's params, else its id."""
        p = j.split("__")
        par = ((self.rec(phase, j) or {}).get("meta") or {}).get("params") or {}
        return (par.get("config", p[1]), int(par.get("workers") or p[2][1:]), par.get("arm", p[3]),
                par.get("cid", "__".join(p[4:-1])))

    def c_vs_d(self, phase, j):
        """A finished C run against its own arm's P1 D run at 1 worker, whose points it read. ref is "ok",
        "none" (no finished D run: the C run sampled its own points; norm_err is |norm_C - 1| and norm_off_1
        says whether it exceeds the tolerance) or "mismatch" (see note)."""
        if (phase, j) in self._div:
            return self._div[(phase, j)]
        cfg, w, arm, cid = self.run_params(phase, j)
        tail = j.rsplit("__r", 1)[-1]
        row = {"phase": phase, "workers": w, "arm": arm, "cid": cid, "job": j, "rep": int(tail) if tail.isdigit() else 1,
               "ref": "none", "note": "",
               "norm_err": None, "amp_err": None, "div": None, "bucket": None, "diverges": False,
               "collapsed": False, "norm_off_1": False, "norm_c": None, "norm_d": None, "secs": None}
        self._div[(phase, j)] = row
        dc = self.data(phase, j)
        sc = (dc or {}).get("statistics") or {}
        row["norm_c"] = sc.get("norm")
        row["secs"] = sc.get("simulation_time")
        jd = jid("p1", "D", 1, arm, cid, 1)
        if not self.fin("p1", jd):
            # no reference: only the norm can be checked, against the exact norm 1
            if dc is None:
                row["note"] = "no JSON of the C run"
            elif "norm" not in sc:
                row["note"] = "no norm in the C JSON"
            elif not finite(row["norm_c"]):
                row["note"] = "C run not finite"
            else:
                row["norm_err"] = abs(row["norm_c"] - 1.0)
            row["norm_off_1"] = row["norm_err"] is None or row["norm_err"] > self.div_tol
            return row
        dd = self.data("p1", jd)
        row["ref"] = "mismatch"
        if dc is None or dd is None:
            row["note"] = "no JSON of the %s run" % ("C" if dc is None else "D")
            return row
        sd = dd.get("statistics") or {}
        if dc.get("amp_points") != dd.get("amp_points"):
            row["note"] = "points differ"
            return row
        ac, ad = amps_or_none(dc), amps_or_none(dd)
        nc, nd = row["norm_c"], sd.get("norm")
        row["norm_d"] = nd
        if len(ac) != len(ad) or not ad:
            row["note"] = "amplitude counts C %d D %d" % (len(ac), len(ad))
            return row
        missing = [x for x, s in (("C", sc), ("D", sd)) if "norm" not in s]
        if missing:
            row["note"] = "no norm in the %s JSON" % " and ".join(missing)
            return row
        if not finite(nd) or None in ad:
            row["note"] = "D run not finite"
            return row
        row["ref"] = "ok"
        if not finite(nc) or None in ac:
            # the runner prints a NaN or infinity as null
            row.update(note="C run not finite", diverges=True, bucket=">=1")
            return row
        notes = []
        if nd != 0:
            row["norm_err"] = abs(nc - nd) / abs(nd)
        else:
            notes.append("norm_D 0")
        top = max(abs(x) for x in ad)
        if top > 0:
            row["amp_err"] = max(abs(x - y) for x, y in zip(ac, ad)) / top
        else:
            notes.append("max|a_D| 0")
        row["collapsed"] = nc <= COLLAPSE * nd
        over = [k for k in ("norm_err", "amp_err") if row[k] is not None and not math.isfinite(row[k])]
        if over:
            # an error that overflows (a subnormal norm_D or max|a_D|) or is NaN: no number, but it diverges
            notes.append("%s not finite" % " and ".join(k.replace("_err", " error") for k in over))
            row.update({k: None for k in over})
            row.update(div=None, diverges=True, bucket=">=1")
        else:
            errs = [e for e in (row["norm_err"], row["amp_err"]) if e is not None]
            row["div"] = max(errs) if errs else None
            row["bucket"] = div_bucket(row["div"])
            row["diverges"] = row["div"] is not None and row["div"] > self.div_tol
            if row["div"] is None:
                notes.append("divergence undefined")
        row["note"] = ", ".join(notes)
        return row

    def diverging_run(self, runs):
        """Of an arm's runs behind a result: "div" if one diverges from D, else "off1" if one has no reference
        and a norm off 1, else "noref" if one has no usable reference (none or a mismatch), else "ok"."""
        rows = [self.c_vs_d(p, j) for p, j in runs if self.fin(p, j)]
        if any(r["diverges"] for r in rows):
            return "div"
        if any(r["ref"] == "none" and r["norm_off_1"] for r in rows):
            return "off1"
        return "noref" if any(r["ref"] != "ok" for r in rows) else "ok"

    def pair_divergence(self, ratio_runs, rss_cids, fin_runs):
        """ratio_runs: [(cid, {arm: runs})] of the pairs behind the ratios; rss_cids: those behind the RSS ratio;
        fin_runs: {arm: [runs]} behind the finishes counted."""
        out = {"tol": self.div_tol, "ratio_pairs": len(ratio_runs), "pairs_diverging": 0,
               "pairs_diverging_arm": {"pauli": 0, "glimdd": 0}, "pairs_without_reference": 0,
               "pairs_without_reference_norm_off": 0,
               "diverging_pairs": [], "rss_pairs": len(rss_cids), "rss_pairs_diverging": 0,
               "finishes": {a: len(v) for a, v in fin_runs.items()},
               "finishes_diverging": {a: 0 for a in fin_runs}, "finishes_without_reference": {a: 0 for a in fin_runs},
               "finishes_without_reference_norm_off": {a: 0 for a in fin_runs}}
        for cid, by_arm in ratio_runs:
            st = {a: self.diverging_run(runs) for a, runs in by_arm.items()}
            for a, s in st.items():
                out["pairs_diverging_arm"][a] += s == "div"
            if "div" in st.values():
                out["pairs_diverging"] += 1
                out["diverging_pairs"].append(cid)
                out["rss_pairs_diverging"] += cid in rss_cids
            elif "noref" in st.values() or "off1" in st.values():
                out["pairs_without_reference"] += 1
                out["pairs_without_reference_norm_off"] += "off1" in st.values()
        for a, lst in fin_runs.items():
            for runs in lst:
                s = self.diverging_run(runs)
                out["finishes_diverging"][a] += s == "div"
                out["finishes_without_reference"][a] += s in ("noref", "off1")
                out["finishes_without_reference_norm_off"][a] += s == "off1"
        return out

    def c_report(self):
        """Every finished C run against D, grouped by phase, workers and arm; None if there are no C runs."""
        groups, rows, nruns = {}, [], 0
        for ph in C_PHASES:
            for j in sorted(self.res[ph]):
                cfg, w, arm, cid = self.run_params(ph, j)
                if cfg != "C":
                    continue
                nruns += 1
                key = "%s w%d %s" % (ph, w, arm)
                g = groups.setdefault(key, {"runs": 0, "finished": 0, "with_reference": 0, "without_reference": 0,
                                            "no_reference_norm_off": 0, "reference_mismatch": 0, "diverging": 0,
                                            "collapsed": 0, "undefined": 0,
                                            "histogram": {name: 0 for _, name in DIV_BUCKETS}, "worst": [],
                                            "diverging_runs": [], "not_listed": 0, "not_listed_max_div": None,
                                            "no_reference": [], "mismatches": []})
                g["runs"] += 1
                if not self.fin(ph, j):
                    continue
                g["finished"] += 1
                r = self.c_vs_d(ph, j)
                rows.append(r)
                if r["ref"] == "none":
                    # no D to compare with, but the exact state of a circuit of unitary gates has norm 1
                    g["without_reference"] += 1
                    g["no_reference"].append({k: r[k] for k in ("cid", "rep", "norm_c", "norm_err", "norm_off_1",
                                                                "secs", "note")})
                    g["no_reference_norm_off"] += r["norm_off_1"]
                elif r["ref"] == "mismatch":
                    g["reference_mismatch"] += 1
                    g["mismatches"].append({"cid": cid, "rep": r["rep"], "note": r["note"]})
                else:
                    g["with_reference"] += 1
                    g["diverging"] += r["diverges"]
                    g["collapsed"] += r["collapsed"]
                    if r["bucket"] is None:
                        g["undefined"] += 1
                    else:
                        g["histogram"][r["bucket"]] += 1
        if not nruns:
            return None

        def badness(r):
            # a diverging run without a number (a null value in the C run, an error that overflows) first
            if r["div"] is None and r["diverges"]:
                return float("inf")
            return -1.0 if r["div"] is None else r["div"]

        keys = ("cid", "rep", "norm_err", "amp_err", "div", "diverges", "collapsed", "secs", "norm_c", "norm_d", "note")
        for key, g in groups.items():
            ok = sorted((r for r in rows if r["ref"] == "ok" and "%s w%d %s" % (r["phase"], r["workers"], r["arm"]) == key),
                        key=badness, reverse=True)
            g["worst"] = [{k: r[k] for k in keys} for r in ok[:10]]
            # every diverging run (they sort first), so the text lists the worst 10 or all diverging runs
            g["diverging_runs"] = [{k: r[k] for k in keys} for r in ok if r["diverges"]]
            listed = max(len(g["worst"]), len(g["diverging_runs"]))
            g["not_listed"] = len(ok) - listed
            g["not_listed_max_div"] = ok[listed]["div"] if listed < len(ok) else None
        ok = [r for r in rows if r["ref"] == "ok"]
        dv = [r["div"] for r in ok if r["diverges"] and r["div"] is not None]
        off = [r for r in rows if r["ref"] == "none" and r["norm_off_1"]]
        worst = max(ok, key=badness, default=None)
        total = {"runs": nruns, "finished": len(rows), "with_reference": len(ok),
                 "without_reference": sum(r["ref"] == "none" for r in rows),
                 "no_reference_norm_off": sum(g["no_reference_norm_off"] for g in groups.values()),
                 "no_reference_norm_off_max": max((r["norm_err"] for r in off if r["norm_err"] is not None), default=None),
                 "reference_mismatch": sum(r["ref"] == "mismatch" for r in rows),
                 "diverging": sum(r["diverges"] for r in ok), "collapsed": sum(r["collapsed"] for r in ok),
                 "diverging_min": min(dv, default=None), "diverging_max": max(dv, default=None),
                 "diverging_not_finite": sum(r["diverges"] and r["div"] is None for r in ok),
                 "undefined": sum(g["undefined"] for g in groups.values()),
                 "histogram": {name: sum(g["histogram"][name] for g in groups.values()) for _, name in DIV_BUCKETS},
                 "worst": worst and {k: worst[k] for k in ("phase", "workers", "arm", "cid", "div", "note")}}
        return {"tol": self.div_tol, "collapse": COLLAPSE, "total": total, "groups": groups}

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


def fmt_pairs(d):
    """The line under a C metric block: the pairs behind its ratios that compare a state diverging from D."""
    a = d["pairs_diverging_arm"]
    s = "C against D: %d of %d ratio pairs with a run diverging > %g (pauli %d, glimdd %d), %d with a run " \
        "without a usable reference (norm_C off 1: %d)" % (
            d["pairs_diverging"], d["ratio_pairs"], d["tol"], a["pauli"], a["glimdd"], d["pairs_without_reference"],
            d["pairs_without_reference_norm_off"])
    if "rss_pairs" in d and d["finishes"]:
        nr, off = d["finishes_without_reference"], d["finishes_without_reference_norm_off"]
        s += "; RSS pairs %d (%d diverging); finishes counted with a diverging run: pauli %d of %d, glimdd %d of %d" \
             " (without a usable reference: pauli %d, glimdd %d; norm_C off 1: pauli %d, glimdd %d)" % (
                 d["rss_pairs"], d["rss_pairs_diverging"], d["finishes_diverging"]["pauli"], d["finishes"]["pauli"],
                 d["finishes_diverging"]["glimdd"], d["finishes"]["glimdd"], nr["pauli"], nr["glimdd"], off["pauli"],
                 off["glimdd"])
    if d["diverging_pairs"]:
        more = len(d["diverging_pairs"]) - 8
        s += "; diverging: %s" % ", ".join(d["diverging_pairs"][:8]) + (" and %d more" % more if more > 0 else "")
    return s


def sci(x):
    return "-" if x is None else "%.2e" % x


def print_c_report(cr, rules):
    t = cr["total"]
    print("C against D (float against exact; report only%s): %d C runs, %d finished: %d with a reference, %d without, "
          "%d reference mismatches; %d of the %d with a reference diverge > %g%s, %d collapsed (norm_C <= %g norm_D); "
          "norm_C off 1 by more than %g: %d of the %d without a reference%s%s" % (
              ", R1 on: a diverging run is not finished" if rules["r1"] else ", R1 off: a diverging run still finished",
              t["runs"], t["finished"], t["with_reference"], t["without_reference"], t["reference_mismatch"],
              t["diverging"], t["with_reference"], cr["tol"],
              " (divergence %s to %s%s)" % (
                  sci(t["diverging_min"]), sci(t["diverging_max"]),
                  ", %d not finite" % t["diverging_not_finite"] if t["diverging_not_finite"] else "")
              if t["diverging_min"] is not None else
              " (%d not finite)" % t["diverging_not_finite"] if t["diverging_not_finite"] else "",
              t["collapsed"], cr["collapse"],
              cr["tol"], t["no_reference_norm_off"], t["without_reference"],
              " (by up to %s)" % sci(t["no_reference_norm_off_max"]) if t["no_reference_norm_off_max"] is not None else "",
              "; largest divergence %s (%s w%d %s %s%s)" % (
                  sci(t["worst"]["div"]), t["worst"]["phase"], t["worst"]["workers"], t["worst"]["arm"],
                  t["worst"]["cid"], ", " + t["worst"]["note"] if t["worst"]["note"] else "") if t["worst"] else ""))
    print("  divergence of the %d with a reference: %s%s" % (
        t["with_reference"], " ".join("%s %d" % (name, t["histogram"][name]) for _, name in DIV_BUCKETS),
        ", undefined %d" % t["undefined"] if t["undefined"] else ""))
    print("  (norm error = |norm_C - norm_D| / |norm_D|: 0 or at least 1e-6, as the runner prints the norm with 6 "
          "digits (a norm within about 5e-7 below or 5e-6 above norm_D reads as equal); amplitude error = max |a_C - "
          "a_D| / max |a_D| over the 32 points (17 digits); divergence = the larger, in decades [lo, hi); without a "
          "reference only the norm is checked, against 1)")
    for key in sorted(cr["groups"], key=lambda k: (C_PHASES.index(k.split()[0]), k)):
        g = cr["groups"][key]
        print("  %s: C runs %d, finished %d: with a reference %d, without %d%s, mismatches %d; diverging %d, collapsed "
              "%d%s; divergence %s" % (
                  key, g["runs"], g["finished"], g["with_reference"], g["without_reference"],
                  " (norm_C off 1: %d)" % g["no_reference_norm_off"] if g["without_reference"] else "",
                  g["reference_mismatch"],
                  g["diverging"], g["collapsed"], ", undefined %d" % g["undefined"] if g["undefined"] else "",
                  " ".join("%s %d" % (name, g["histogram"][name]) for _, name in DIV_BUCKETS)))
        # the 10 worst runs, or every diverging run when more diverge
        for w in g["worst"] + g["diverging_runs"][len(g["worst"]):]:
            flags = [x for x in (w["note"], "collapsed" if w["collapsed"] else "") if x]
            print("    %-46s r%d norm err %-9s amp err %-9s sim %-9s norm C %-11s D %s%s%s" % (
                w["cid"], w["rep"], sci(w["norm_err"]), sci(w["amp_err"]), "-" if w["secs"] is None else "%.2f" % w["secs"],
                "null" if w["norm_c"] is None else "%.5e" % w["norm_c"], "-" if w["norm_d"] is None else "%.5e" % w["norm_d"],
                " (%s)" % ", ".join(flags) if flags else "", "  DIVERGES" if w["diverges"] else ""))
        if g["not_listed"]:
            print("    ... and %d more, none diverging (divergence at most %s)" % (g["not_listed"],
                                                                                 sci(g["not_listed_max_div"])))
        for x in g["no_reference"]:
            print("    %-46s r%d without a reference: norm C %s, |norm_C - 1| %s%s%s" % (
                x["cid"], x["rep"], "null" if x["norm_c"] is None else "%.5e" % x["norm_c"], sci(x["norm_err"]),
                " (%s)" % x["note"] if x["note"] else "", "  NORM OFF 1" if x["norm_off_1"] else ""))
        for x in g["mismatches"]:
            print("    REFERENCE MISMATCH %s r%d: %s" % (x["cid"], x["rep"], x["note"]))


def report(root, rules, ds, out_json, div_tol=DIV_TOL):
    col = Collect(root, rules, div_tol)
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
            if cfg == "C":
                rep["p1_c_vs_d"] = col.p1_c_vs_d()
                print("  " + fmt_pairs(rep["p1_c_vs_d"]))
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
                if "c_vs_d" in m:
                    print("  " + fmt_pairs(m["c_vs_d"]))
        rep["verdict"] = col.verdict(p0)
        print("VERDICT: %s" % rep["verdict"])
    cr = col.c_report()
    if cr is not None:
        rep["c_vs_d"] = cr
        print_c_report(cr, col.rules)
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
    and table-full as not finished; R3 dropping a circuit nobody finished; R2 on and off; and the
    C-against-D report: R1 off keeps a diverging run finished and lists it, collapse and its
    threshold, no reference and its norm, a reference mismatch (points, a missing norm, a null D
    value), the 8-worker runs against the 1-worker D run, the redo, unfinished runs left out, the
    amplitude error over 32 points of different sizes, the default tolerance, an error that
    overflows, the pair counts under the metric blocks and P1's C line, every diverging run listed
    when more than 10 diverge, the headline and the JSON."""
    import contextlib
    import io

    def make(root, rules, cases):
        """rules None: no rules.json (the defaults). extra: norm (None: null), no_norm (no norm key), points,
        amp (one point) or amps (several), peak, rss, wall."""
        os.makedirs(root, exist_ok=True)
        if rules is not None:
            with open(os.path.join(root, "rules.json"), "w") as f:
                json.dump({"rules": rules}, f)
        for ph, j, st, secs, extra in cases:
            d = os.path.join(root, ph, "logs")
            os.makedirs(d, exist_ok=True)
            js = os.path.join(d, j + ".json")
            stats = {"simulation_time": secs, "norm": extra.get("norm", 1.0), "max_nodes": extra.get("peak", 10),
                     "n_qubits": 4}
            if extra.get("no_norm"):
                del stats["norm"]
            with open(js, "w") as f:
                json.dump({"amp_points": extra.get("points", ["0000"]),
                           "amp_values": extra.get("amps", [extra.get("amp", [0.5, 0.0])]), "statistics": stats}, f)
            p = j.split("__")
            rec = {"job": j, "status": st, "rc": 0 if st == "finished" else 1, "wall_outer_s": extra.get("wall", secs + 0.1),
                   "max_rss_kb": extra.get("rss", 1000), "argv": ["x", "-j", js],
                   "meta": {"params": {"cid": p[4], "config": p[1], "arm": p[3], "set": "orig", "t": 300,
                                       "workers": int(p[2][1:])}}}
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

    def quiet(f, *args):
        with contextlib.redirect_stdout(io.StringIO()):
            return f(*args)

    dflt = dict(DEFAULT_RULES)
    r1on = {"r1": True}
    cids = ["c1", "c2", "c3"]
    good = {"pauli": 1.0, "glimdd": 1.05}
    slow = {"pauli": 1.0, "glimdd": 3.0}
    checks = []
    with tempfile.TemporaryDirectory() as t:
        # 0. the defaults: R1 off, the others on (no rules.json; gate_m8.py writes the same)
        r = os.path.join(t, "defaults")
        make(r, None, runs("D", ["c1"], good))
        checks.append(("defaults", Collect(r).rules, {"r1": False, "r1b": True, "r2": True, "r3": True, "r4": True}))
        # 1. replace: every config within the limits, R1 off and on
        r = os.path.join(t, "replace")
        make(r, dflt, runs("DC", cids, good) + runs("DC", cids, good, "p4", 1, (1, 2, 3)) +
             runs("DC", cids, good, "p3", 8, (1, 2, 3)))
        checks.append(("replace", Collect(r).verdict(), "replace"))
        checks.append(("replace, R1 on", Collect(r, r1on).verdict(), "replace"))
        # 2. R2 on: P1 slow -> early stop; R2 off: the metrics fail
        r = os.path.join(t, "slow")
        make(r, dflt, runs("DC", cids, slow) + runs("DC", cids, slow, "p3", 8, (1,)))
        checks.append(("R2 on", Collect(r).verdict()[:26], "keep both (R2 early stop: "))
        v = Collect(r, {"r2": False}).verdict()
        checks.append(("R2 off", v.startswith("keep both (C-1w: geomean 3.000"), True))
        # 3. R1 on: a C run whose norm disagrees with its D run is not finished; off (the default), it is
        r = os.path.join(t, "r1")
        make(r, dflt, runs("DC", cids, good, over={("p1", "C", "c2", "glimdd"): ("finished", {"norm": 0.5})}))
        checks.append(("R1 on", Collect(r, r1on).finished_1w("C", "c2"), {"pauli": True, "glimdd": False}))
        checks.append(("R1 off", Collect(r, {"r1": False}).finished_1w("C", "c2"), {"pauli": True, "glimdd": True}))
        checks.append(("R1 off by default", Collect(r).finished_1w("C", "c2"), {"pauli": True, "glimdd": True}))
        m = Collect(r, r1on).metrics("C", 1)
        checks.append(("R1b count beside", (m["fails"], m["notes"][:1]), ([], ["finishes 2 < 3 (reported only, R1b)"])))
        checks.append(("R1b off count inside", Collect(r, {"r1": True, "r1b": False}).metrics("C", 1)["fails"],
                       ["finishes 2 < 3"]))
        # 4. table-full is not finished; R3 drops a circuit neither arm finished
        r = os.path.join(t, "r3")
        make(r, dflt, runs("DC", cids, good, over={("p1", "D", "c3", "pauli"): ("table-full", {}),
                                                   ("p1", "D", "c3", "glimdd"): ("timeout", {})}))
        checks.append(("table-full", Collect(r).finished_1w("D", "c3"), {"pauli": False, "glimdd": False}))
        checks.append(("R3 on", Collect(r).metrics("D", 1)["circuits"], 2))
        checks.append(("R3 off", Collect(r, {"r3": False}).metrics("D", 1)["circuits"], 3))
        # 5. a P1 run that ended in (1600, 2000] s wants a redo; R4 off: wall time is the measure
        r = os.path.join(t, "redo")
        make(r, dflt, runs("D", ["c1"], {"pauli": 1700.0, "glimdd": 10.0}))
        checks.append(("redo", (Collect(r).needs_redo("D", "pauli", "c1"), Collect(r).needs_redo("D", "glimdd", "c1")),
                       (True, False)))
        checks.append(("R4 off", Collect(r, {"r4": False}).secs("p1", jid("p1", "D", 1, "glimdd", "c1", 1)), 10.1))
        # 6. C against D. c1 agrees; c2 Pauli's amplitude is off by 1e-5 (amp error 2e-5); c3 glimdd collapsed
        # (norm 0); c4 Pauli has no D (timeout) and glimdd's points differ from its D run's; c5 Pauli's norm is off
        # by 1% but Pauli takes 0.2 s (no ratio pair); c6 glimdd is off by 2e-10 (amp error 4e-10, below 1e-9).
        # P3 (8 workers): c2 glimdd's second repeat is off by 1e-4, and P3's own D runs read that same value, so
        # only a comparison with the 1-worker P1 D run sees it.
        r = os.path.join(t, "cvd")
        sec = {"pauli": 1.0, "glimdd": 1.05}
        cs = []
        for cid in ("c1", "c2", "c3", "c4", "c5", "c6"):
            for cfg in "DC":
                for arm in ("pauli", "glimdd"):
                    st, ex = "finished", {}
                    s = 0.2 if cid == "c5" and arm == "pauli" else sec[arm]
                    if cfg == "C":
                        ex = {("c2", "pauli"): {"amp": [0.5 + 1e-5, 0.0]},
                              ("c3", "glimdd"): {"norm": 0.0, "amp": [0.0, 0.0]},
                              ("c4", "pauli"): {"points": ["0101"]},
                              ("c4", "glimdd"): {"points": ["0001"]},
                              ("c5", "pauli"): {"norm": 0.99},
                              ("c6", "glimdd"): {"amp": [0.5 + 2e-10, 0.0]}}.get((cid, arm), {})
                    elif (cid, arm) == ("c4", "pauli"):
                        st = "timeout"
                    cs.append(("p1", jid("p1", cfg, 1, arm, cid, 1), st, s, ex))
        for cid in ("c1", "c2"):
            for cfg in "DC":
                for arm in ("pauli", "glimdd"):
                    for rep in (1, 2, 3):
                        off = cid == "c2" and arm == "glimdd" and rep == 2
                        cs.append(("p3", jid("p3", cfg, 8, arm, cid, rep), "finished", sec[arm],
                                   {"amp": [0.5 + 1e-4, 0.0]} if off else {}))
        make(r, dflt, cs)
        col = Collect(r)
        row = col.c_vs_d("p1", jid("p1", "C", 1, "pauli", "c2", 1))
        checks.append(("R1 off: diverging run", (col.finished_1w("C", "c2"), row["ref"], row["norm_err"],
                                                 round(row["amp_err"] / 2e-5, 6), row["bucket"], row["diverges"]),
                       ({"pauli": True, "glimdd": True}, "ok", 0.0, 1.0, "[1e-6,1e-3)", True)))
        cr = col.c_report()
        g1p, g1g, g8g = (cr["groups"]["p1 w1 pauli"], cr["groups"]["p1 w1 glimdd"], cr["groups"]["p3 w8 glimdd"])
        checks.append(("listed with errors", [(w["cid"], round(w["div"], 9)) for w in g1p["worst"][:2]],
                       [("c5", 0.01), ("c2", 2e-5)]))
        checks.append(("collapsed", (col.finished_1w("C", "c3"), g1g["collapsed"], g1g["histogram"][">=1"],
                                     g1g["worst"][0]["cid"], g1g["worst"][0]["div"]),
                       ({"pauli": True, "glimdd": True}, 1, 1, "c3", 1.0)))
        checks.append(("no reference", (g1p["without_reference"], g1p["no_reference"][0]["cid"],
                                        g1p["no_reference_norm_off"]), (1, "c4", 0)))
        checks.append(("reference mismatch", (g1g["reference_mismatch"], g1g["mismatches"]),
                       (1, [{"cid": "c4", "rep": 1, "note": "points differ"}])))
        checks.append(("histogram", (g1p["histogram"], g1g["histogram"]["[1e-12,1e-9)"]),
                       ({"<1e-12": 3, "[1e-12,1e-9)": 0, "[1e-9,1e-6)": 0, "[1e-6,1e-3)": 1, "[1e-3,1)": 1, ">=1": 0},
                        1)))
        checks.append(("8 workers against P1 D", (g8g["finished"], g8g["diverging"], round(g8g["worst"][0]["div"], 9)),
                       (6, 1, 2e-4)))
        checks.append(("totals", (cr["total"]["finished"], cr["total"]["diverging"], cr["total"]["collapsed"]),
                       (24, 4, 1)))
        checks.append(("--div-tol 1e-3", Collect(r, None, 1e-3).c_report()["total"]["diverging"], 2))
        # R1 on: the old classification; the report is the same
        c1 = Collect(r, r1on)
        checks.append(("R1 on keeps the old", ([c1.finished_1w("C", c) for c in ("c2", "c3", "c4", "c6")],
                                               c1.c_report()["total"]["diverging"]),
                       ([{"pauli": False, "glimdd": True}, {"pauli": True, "glimdd": False},
                         {"pauli": False, "glimdd": False}, {"pauli": True, "glimdd": True}], 4)))
        agree = [(c1.agrees_with_d("p1", x["job"], x["arm"], x["cid"]), not x["diverges"])
                 for x in (col.c_vs_d("p1", j) for j in sorted(col.res["p1"]) if j.startswith("p1__C__"))
                 if x["ref"] == "ok"]
        checks.append(("R1 = within 1e-9", (len(agree), all(a == b for a, b in agree)), (10, True)))
        # the line under the metric blocks: C-1w ratio pairs c1 c2 c3 c4 c6 (c5: Pauli < 0.5 s), c2 diverges in
        # Pauli, c3 in glimdd, c4 has no usable reference; the finishes add c5's Pauli
        m = col.metrics("C", 1)["c_vs_d"]
        checks.append(("metric line, C-1w", (m["ratio_pairs"], m["pairs_diverging"], m["pairs_diverging_arm"],
                                             m["pairs_without_reference"], m["finishes_diverging"],
                                             m["finishes_without_reference"]),
                       (5, 2, {"pauli": 1, "glimdd": 1}, 1, {"pauli": 2, "glimdd": 1}, {"pauli": 1, "glimdd": 1})))
        m = col.metrics("C", 8)["c_vs_d"]
        checks.append(("metric line, C-8w", (m["ratio_pairs"], m["pairs_diverging"], m["pairs_diverging_arm"],
                                             m["diverging_pairs"]), (2, 1, {"pauli": 0, "glimdd": 1}, ["c2"])))
        checks.append(("metric line, P1 C", col.p1_c_vs_d()["pairs_diverging"], 2))
        checks.append(("metrics unchanged", {k: v for k, v in col.metrics("C", 1).items() if k != "c_vs_d"} ==
                       {k: v for k, v in Collect(r).metrics("C", 1).items() if k != "c_vs_d"}, True))
        out = os.path.join(t, "cvd.json")
        rc = quiet(report, r, {}, None, out)
        with open(out) as f:
            js = json.load(f, parse_constant=lambda c: 1 / 0)
        checks.append(("--json", (rc, js["c_vs_d"]["total"]["diverging"], js["metrics"]["C-1w"]["c_vs_d"]["pairs_diverging"],
                                  "c_vs_d" in js["metrics"]["D-1w"]), (0, 4, 2, False)))
        # 7. zero and non-finite references: D norm 0 and amplitudes 0 (undefined divergence); a C run with null
        # norm and amplitudes (the runner's NaN) diverges; neither crashes
        r = os.path.join(t, "edge")
        make(r, dflt, [("p1", jid("p1", "D", 1, "glimdd", "e1", 1), "finished", 1.0, {"norm": 0.0, "amp": [0.0, 0.0]}),
                       ("p1", jid("p1", "C", 1, "glimdd", "e1", 1), "finished", 1.0, {"norm": 0.0, "amp": [0.0, 0.0]}),
                       ("p1", jid("p1", "D", 1, "pauli", "e1", 1), "finished", 1.0, {}),
                       ("p1", jid("p1", "C", 1, "pauli", "e1", 1), "finished", 1.0, {"norm": None, "amp": [None, None]}),
                       ("p1", jid("p1", "D", 1, "pauli", "e2", 1), "timeout", 1.0, {}),
                       ("p1", jid("p1", "C", 1, "pauli", "e2", 1), "finished", 1.0, {"norm": 2e-6, "points": ["0110"]})])
        cr = Collect(r).c_report()
        g, p = cr["groups"]["p1 w1 glimdd"], cr["groups"]["p1 w1 pauli"]
        checks.append(("zero and null refs", (g["undefined"], g["worst"][0]["note"], p["diverging"], p["histogram"][">=1"],
                                              p["worst"][0]["note"]),
                       (1, "norm_D 0, max|a_D| 0, divergence undefined", 1, 1, "C run not finite")))
        checks.append(("no reference, norm off 1", (p["without_reference"], p["no_reference_norm_off"],
                                                    cr["total"]["no_reference_norm_off"],
                                                    Collect(r).finished_1w("C", "e2")["pauli"]), (1, 1, 1, True)))
        out = os.path.join(t, "edge.json")
        quiet(report, r, {}, None, out)
        with open(out) as f:
            checks.append(("--json, edge", json.load(f, parse_constant=lambda c: 1 / 0)["c_vs_d"]["total"]["diverging"], 1))
        # 8. more C against D, each case aimed at a slip the cases above would let through. m1: 32 points of
        # different sizes (max|a_D| 0.32 at point 9, 0.01 at point 0), glimdd off at point 17 only, by 6.4e-7
        # (amplitude error 2e-6); m2: Pauli off by 1e-7 (diverges at the default 1e-9, not at 1e-6); m3: Pauli's
        # P1 C run (1700 s) agrees, its redo diverges (1e-4); m4: glimdd's C run filled its table (its JSON would
        # diverge); m5: in P3 glimdd's third repeat filled its table; m6: Pauli has no D run (C norm 1); m7, m8:
        # Pauli's C norm 1e-3 (not collapsed) and 1e-6 (collapsed); m9: glimdd's D run has a null amplitude; m10:
        # Pauli diverges (1e-4) and glimdd has no D run; m11: Pauli has no D run and a C norm of 0.99999; m12:
        # glimdd's D run finished at 1900 s, beyond the cap, and is still the reference; m13: Pauli's D norm 2, C
        # norm 2.0004 (relative error 2e-4); m14: no norm in Pauli's D JSON nor in glimdd's C JSON; m15: Pauli's D
        # norm 1e-320, so the norm error overflows
        r = os.path.join(t, "more")
        pts = [format(i, "06b") for i in range(32)]
        a32 = [[0.01 * (1 + (7 * i) % 32), 0.0] for i in range(32)]
        a17 = [list(a) for a in a32]
        a17[17][0] += 6.4e-7
        cs = []

        def put(ph, cfg, arm, cid, st="finished", w=1, rep=1, secs=None, **ex):
            cs.append((ph, jid(ph, cfg, w, arm, cid, rep), st, sec[arm] if secs is None else secs, ex))

        d_over = {("m1", "pauli"): dict(points=pts, amps=a32), ("m1", "glimdd"): dict(points=pts, amps=a32),
                  ("m6", "pauli"): dict(st="timeout"), ("m9", "glimdd"): dict(amps=[[None, 0.5]]),
                  ("m10", "glimdd"): dict(st="timeout"), ("m11", "pauli"): dict(st="timeout"),
                  ("m12", "glimdd"): dict(secs=1900.0), ("m13", "pauli"): dict(norm=2.0),
                  ("m14", "pauli"): dict(no_norm=True), ("m15", "pauli"): dict(norm=1e-320)}
        c_over = {("m1", "pauli"): dict(points=pts, amps=a32), ("m1", "glimdd"): dict(points=pts, amps=a17),
                  ("m2", "pauli"): dict(amp=[0.5 + 5e-8, 0.0]), ("m3", "pauli"): dict(secs=1700.0),
                  ("m4", "glimdd"): dict(st="table-full", norm=0.3), ("m7", "pauli"): dict(norm=1e-3),
                  ("m8", "pauli"): dict(norm=1e-6), ("m10", "pauli"): dict(amp=[0.5 + 5e-5, 0.0]),
                  ("m11", "pauli"): dict(norm=0.99999), ("m13", "pauli"): dict(norm=2.0004),
                  ("m14", "glimdd"): dict(no_norm=True)}
        for cid in ["m%d" % i for i in range(1, 16)]:
            for arm in ("pauli", "glimdd"):
                put("p1", "D", arm, cid, **d_over.get((cid, arm), {}))
                put("p1", "C", arm, cid, **c_over.get((cid, arm), {}))
        put("redo", "C", "pauli", "m3", amp=[0.5 + 5e-5, 0.0])
        for rep in (1, 2, 3):
            put("p3", "C", "pauli", "m5", w=8, rep=rep)
            put("p3", "C", "glimdd", "m5", w=8, rep=rep, **(dict(st="table-full", norm=0.3) if rep == 3 else {}))
        make(r, dflt, cs)
        col = Collect(r)

        def row(arm, cid):
            return col.c_vs_d("p1", jid("p1", "C", 1, arm, cid, 1))

        x = row("glimdd", "m1")
        checks.append(("32 points, a later one", (x["ref"], round(x["amp_err"] / 2e-6, 6), x["norm_err"], x["bucket"]),
                       ("ok", 1.0, 0.0, "[1e-6,1e-3)")))
        x = row("pauli", "m2")
        checks.append(("default tolerance 1e-9", (x["diverges"], x["bucket"],
                                                  Collect(r, None, 1e-6).c_vs_d("p1", x["job"])["diverges"],
                                                  Collect(r, None, x["div"]).c_vs_d("p1", x["job"])["diverges"]),
                       (True, "[1e-9,1e-6)", False, False)))
        cr = col.c_report()
        gp, gg, gr = cr["groups"]["p1 w1 pauli"], cr["groups"]["p1 w1 glimdd"], cr["groups"].get("redo w1 pauli", {})
        fr = col.finish_runs("C", "pauli", "m3")
        checks.append(("redo against D", (gr.get("finished"), gr.get("diverging"), fr, col.diverging_run(fr)),
                       (1, 1, [("redo", jid("redo", "C", 1, "pauli", "m3", 1))], "div")))
        checks.append(("unfinished C runs", (gg["runs"], gg["finished"], gg["diverging"],
                                             col.diverging_run([("p1", jid("p1", "C", 1, "glimdd", "m4", 1))]),
                                             cr["groups"]["p3 w8 glimdd"]["finished"]), (15, 14, 1, "ok", 2)))
        m = col.metrics("C", 8)
        checks.append(("P3 repeat table-full", (m["finished"], m["c_vs_d"]["finishes"]),
                       ({"pauli": 1, "glimdd": 0}, {"pauli": 1, "glimdd": 0})))
        checks.append(("collapse threshold", (row("pauli", "m7")["collapsed"], row("pauli", "m7")["diverges"],
                                              row("pauli", "m8")["collapsed"]), (False, True, True)))
        checks.append(("null D amplitude", (row("glimdd", "m9")["ref"], row("glimdd", "m9")["note"]),
                       ("mismatch", "D run not finite")))
        # P1's C pairs: all but m4 (14); diverging m1 m2 m7 m8 m10 m13 m15; without a reference m6 m9 m11 (norm
        # off 1) m14, not m10 (it diverges); P1's D pairs are fewer (m6, m10, m11, m12 out)
        p = col.p1_c_vs_d()
        checks.append(("P1 line", (p["ratio_pairs"], col.p1_ratios("C")["pairs"], col.p1_ratios("D")["pairs"],
                                   p["pairs_diverging"], p["pairs_without_reference"],
                                   p["pairs_without_reference_norm_off"], p["rss_pairs"], p["rss_pairs_diverging"]),
                       (14, 14, 11, 7, 4, 1, 0, 0)))
        checks.append(("no reference, norm", (gp["without_reference"], gp["no_reference_norm_off"], {
            x["cid"]: (x["norm_off_1"], round(x["norm_err"] / 1e-5, 6)) for x in gp["no_reference"]}),
            (2, 1, {"m6": (False, 0.0), "m11": (True, 1.0)})))
        checks.append(("D beyond the cap", (row("glimdd", "m12")["ref"], col.finished_1w("D", "m12")["glimdd"]),
                       ("ok", False)))
        checks.append(("relative norm error", round(row("pauli", "m13")["norm_err"] / 2e-4, 6), 1.0))
        checks.append(("no norm in a JSON", [(row(a, "m14")["ref"], row(a, "m14")["note"]) for a in ("pauli", "glimdd")],
                       [("mismatch", "no norm in the D JSON"), ("mismatch", "no norm in the C JSON")]))
        x = row("pauli", "m15")
        checks.append(("error overflows", (x["ref"], x["div"], x["norm_err"], x["diverges"], x["bucket"], x["note"],
                                           gp["worst"][0]["cid"]),
                       ("ok", None, None, True, ">=1", "norm error not finite", "m15")))
        checks.append(("every diverging run", ([x["cid"] for x in gp["diverging_runs"]], gp["diverging"], gp["histogram"]),
                       (["m15", "m8", "m7", "m13", "m10", "m2"], 6,
                        {"<1e-12": 6, "[1e-12,1e-9)": 0, "[1e-9,1e-6)": 1, "[1e-6,1e-3)": 2, "[1e-3,1)": 2, ">=1": 1})))
        tt = cr["total"]
        checks.append(("totals, more", (tt["runs"], tt["finished"], tt["with_reference"], tt["without_reference"],
                                        tt["reference_mismatch"], tt["diverging"], tt["collapsed"],
                                        tt["no_reference_norm_off"], tt["diverging_not_finite"],
                                        round(tt["diverging_min"] / 1e-7, 6), round(tt["diverging_max"], 6),
                                        tt["histogram"]),
                       (37, 35, 29, 3, 3, 8, 1, 1, 1, 1.0, 0.999999,
                        {"<1e-12": 21, "[1e-12,1e-9)": 0, "[1e-9,1e-6)": 1, "[1e-6,1e-3)": 4, "[1e-3,1)": 2, ">=1": 1})))
        # C-1w: the ratio pairs are P1's (m3's P1 run agrees), the finishes the redo's for m3
        m = col.metrics("C", 1)["c_vs_d"]
        checks.append(("metric line, more", (m["pairs_diverging"], m["pairs_without_reference"],
                                             m["pairs_without_reference_norm_off"], m["rss_pairs"],
                                             m["rss_pairs_diverging"], m["finishes_diverging"],
                                             m["finishes_without_reference"], m["finishes_without_reference_norm_off"]),
                       (7, 4, 1, 14, 7, {"pauli": 7, "glimdd": 1}, {"pauli": 3, "glimdd": 3}, {"pauli": 1, "glimdd": 0})))
        buf = io.StringIO()
        out = os.path.join(t, "more.json")
        with contextlib.redirect_stdout(buf):
            rc = report(r, {}, None, out)
        with open(out) as f:
            js = json.load(f, parse_constant=lambda c: 1 / 0)
        checks.append(("headline and --json", (
            rc, js["c_vs_d"]["total"]["diverging"],
            "8 of the 29 with a reference diverge > 1e-09 (divergence 1.00e-07 to 1.00e+00, 1 not finite)" in buf.getvalue(),
            "norm_C off 1 by more than 1e-09: 1 of the 3 without a reference (by up to 1.00e-05)" in buf.getvalue()),
            (0, 8, True, True)))
        # a C run without a reference and without a norm in its JSON
        r = os.path.join(t, "nonorm")
        cs = []
        put("p1", "D", "pauli", "k1", st="timeout")
        put("p1", "C", "pauli", "k1", no_norm=True)
        make(r, dflt, cs)
        x = Collect(r).c_vs_d("p1", jid("p1", "C", 1, "pauli", "k1", 1))
        checks.append(("no reference, no norm", (x["ref"], x["note"], x["norm_off_1"]),
                       ("none", "no norm in the C JSON", True)))
        # 9. more than 10 runs of a group diverge: Pauli off by 1e-5 i on n01..n12; glimdd agrees on all 12. And
        # more than 10 glimdd runs without a reference (o01..o11) and with a reference mismatch (q01..q11)
        r = os.path.join(t, "many")
        cs = []
        for i in range(1, 13):
            for arm in ("pauli", "glimdd"):
                put("p1", "D", arm, "n%02d" % i)
                put("p1", "C", arm, "n%02d" % i, **({"amp": [0.5 + 5e-6 * i, 0.0]} if arm == "pauli" else {}))
        for i in range(1, 12):
            for arm in ("pauli", "glimdd"):
                put("p1", "D", arm, "o%02d" % i, **({"st": "timeout"} if arm == "glimdd" else {}))
                put("p1", "C", arm, "o%02d" % i)
                put("p1", "D", arm, "q%02d" % i)
                put("p1", "C", arm, "q%02d" % i, **({"points": ["1111"]} if arm == "glimdd" else {}))
        make(r, dflt, cs)
        buf = io.StringIO()
        out = os.path.join(t, "many.json")
        with contextlib.redirect_stdout(buf):
            report(r, {}, None, out)
        with open(out) as f:
            gm = json.load(f)["c_vs_d"]["groups"]
        txt = buf.getvalue().splitlines()
        checks.append(("more than 10 diverge", (
            len(gm["p1 w1 pauli"]["diverging_runs"]), len(gm["p1 w1 pauli"]["worst"]),
            gm["p1 w1 pauli"]["diverging_runs"][-1]["cid"], sum(x.startswith("    n") and x.endswith("DIVERGES") for x in txt),
            gm["p1 w1 glimdd"]["not_listed"], sum(x.startswith("    ... and 2 more, none diverging") for x in txt),
            sum(x.startswith("    o") and "without a reference" in x for x in txt),
            sum(x.startswith("    REFERENCE MISMATCH q") for x in txt)),
            (12, 10, "n01", 12, 2, 1, 11, 11)))
    bad = [(n, got, want) for n, got, want in checks if got != want]
    for n, got, want in checks:
        print("selftest %-24s %s" % (n, "ok" if (n, got, want) not in bad else "FAILED: got %r, want %r" % (got, want)))
    print("selftest: %d of %d checks ok" % (len(checks) - len(bad), len(checks)))
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", nargs="?")
    ap.add_argument("--json")
    ap.add_argument("--ds-verdicts")
    ap.add_argument("--rules", default="", help="override, e.g. r1=on,r2=off")
    ap.add_argument("--div-tol", type=float, default=DIV_TOL,
                    help="C against D: a divergence above this is significant (default %g, R1's tolerance; R1 itself "
                         "keeps %g)" % (DIV_TOL, DIV_TOL))
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.root:
        ap.error("DIR is needed")
    if not (a.div_tol >= 0 and math.isfinite(a.div_tol)):
        ap.error("--div-tol takes a finite number >= 0")
    rules = {}
    for kv in filter(None, a.rules.split(",")):
        k, _, v = kv.partition("=")
        if k not in RULES or v not in ("on", "off"):
            ap.error("--rules takes r1, r1b, r2, r3, r4 = on or off")
        rules[k] = v == "on"
    return report(a.root, rules, a.ds_verdicts, a.json, a.div_tol)


if __name__ == "__main__":
    sys.exit(main())
