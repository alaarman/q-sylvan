#!/usr/bin/env python3
"""The decision gate after M8: the Pauli LIMDD (-d limdd) against glimdd at (0,2,X) on its k0 algebra.

  python3 -I -B gate_m8.py --root DIR --runner BIN --corpus DIR [--corpus DIR ...] PHASE [PHASE ...]
        [--ref-runner BIN] [--r1] [--no-r1b] [--no-r2] [--no-r3] [--no-r4] [--circuits CID,...]
        [--load-p1 3.0] [--load-quiet 1.0] [--load-wait-max 1800] [--plan-only]
  python3 -I -B gate_m8.py --selftest

Phases, in the order of the protocol (run them in this order; each reads the results of the ones
before it from DIR):
  p0a   precondition (a), the exact-DD differential: every corpus circuit under -e qisq2 -s low -c
        -r 11, tables 23/25/23, 120 s. Pauli samples 32 points; k0 reads them (--amp-at); sparse and
        the reference runner (--ref-runner, optional: the runner before M8, sparse) run k0's argv
        where k0 finished. Then a 900 s retry of an arm that timed out where its partner finished
        (k0 first; Pauli, sparse and the reference only against a finished k0), and k0 and sparse
        again at --node-tab-size 15 on the 20 smallest circuits, so that they collect. Most of
        those overflow a table of 2^15, so k0 and sparse run once more on every circuit k0
        finished, at a node table of 2^(ceil(log2 peak) + 2), 4 to 8 times k0's peak nodes and at
        least 2^12, and where that fills in both arms at + 4 and then + 6 (--no-p0a-gc skips it).
  p0b   precondition (b): random Clifford+T circuits (gen_random_cliffT.py, the artifact model)
        for seeds 1..--p0b-count, n uniform in [4, 24], gate count in [n, 10n] for the first quarter,
        (10n, 20n] for the second, (20n, 30n] for the rest; tables 21/23/21, 60 s, 1 worker: k0
        samples 32 points, then Pauli and (0,8,X) read them and sparse runs k0's argv; the first
        --p0b-w8 seeds also at 8 workers (k0, then Pauli at its points), one process at a time.
  p1    classification at 1 worker, config D then C (a C run at its arm's D points): a circuit's two
        arms start together and run to --cap-p1 (R4); they decide finish, correctness and the early
        stop R2 only.
  redo  a P1 run that ended in (1600, 2000] s, again, solo, at the 1800 s cap (quiet window).
  p3    8 workers, one run at a time, on the circuits an arm finished at 1 worker (R3); once if R2
        stopped early, else 3 times.
  p4    without the early stop only: 3 solo timed runs per arm and config at 1 worker, where both
        arms finished.
  s     the (0,8,X) success test: the T-heavy circuits (at least 300 t gates, counted in the file)
        of the corpus, D at 1 worker, (0,8,X) on k0 against Pauli, 3 solo timed runs each; with R3,
        without the circuits whose Pauli run did not finish under D at 1 worker in P1.

Configurations: C = -e float -s low --merging=hybrid --rel-tol 1e-12 --zero-tol 0 -t 1e-14 -c (the
LIMDD's default rule, spelled out; run_exactdd.sh's absolute rule loses the norm of Pauli float runs
under low normalisation), D = -e qisq2 -s low --merging=abs -c (run_exactdd.sh's). Arms: pauli = -d limdd; glimdd = -d glimdd --group=0,2,x --glimdd-algebra=k0;
(0,8,X) = --group=0,8,x. Equal explicit tables in both arms: --node-tab-size 23 --lim-tab-size 25
--wgt-tab-size 23 (26 under C with R1b) --cache-size 20, -r 11. D runs sample 32 points each. A C
run reads the points of its own arm's P1 D run at 1 worker (--amp-at) whenever that run finished,
whatever R1 says, at 1 and at 8 workers alike (an exact state does not depend on the worker count),
so that gate_collect.py can compare the float state with the exact one.

Proposed rule changes. R1b, R2, R3 and R4 are on by default and off with their --no-* switch; R1
is off by default and on with --r1 (the rules in force are written to DIR/rules.json, which
gate_collect.py reads):
  R1   (--r1) under C a run counts as finished only if its norm and amplitudes agree with its own
       arm's D run, and an arm with no finished D run is not run under C. Off (the default): a C
       run counts as finished whether or not it agrees; an arm with no finished D run runs under C
       all the same, sampling its own 32 points (no reference); gate_collect.py reports how many C
       runs diverge from D and by how much.
  R1b  C's weight table is 2^26 in both arms, and C's finish count is reported beside the speed
       metrics, not inside them. Off: 2^23, and C's count is inside.
  R2   early stop: if P1's ratios exceed a threshold by more than 25% in either configuration, the
       verdict is keep both, P4 is skipped and P3 runs once. Off: P3 and P4 run in full.
  R3   a circuit that neither arm finishes in 1800 s at 1 worker leaves the 8-worker runs and the
       finish count, and a T-heavy circuit that Pauli does not finish under D leaves the success
       test. Off: every circuit runs at 8 workers and in the success test.
  R4   time is simulation_time; P1 pairs the arms and only classifies; the timed runs (P3, P4, S)
       are solo, the arms alternating (Pauli first on odd circuits). Off: the plan as written: P1 is
       the first of three solo timed runs at 1 worker with the 1800 s cap, P4 the other two, and time
       is the process's wall time.

Each phase writes DIR/PHASE/: jobs (m7_run.py's runner kind), results.jsonl (m7_run.py's records),
logs/ (each run's JSON, stdout and stderr) and starts.jsonl (the load at every start and how long
the script waited for it). Runs go through m7_run.py: a pair as one two-job file at --parallel 2,
a solo run as a one-job file, a batch at --parallel 2. A job already in results.jsonl is not run
again, so a phase resumes where it stopped (after a sleep, delete the records of the runs it cut).
The load wait gives up after --load-wait-max seconds, starts the run all the same and says so in
starts.jsonl ("waived"). --plan-only writes the next wave's jobs without running them.
--selftest plans p1, redo and p3 on a fabricated root and checks the C jobs' points and tables.
QSYLVAN_REL_TOL and QSYLVAN_ZERO_TOL are removed from the environment (they defeat --merging=abs).
Standard library only; run with python3 -I -B.
"""
import argparse
import json
import math
import os
import random
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gate_collect  # noqa: E402
import m7_lib  # noqa: E402

CONFIGS = {
    "D": ["-e", "qisq2", "-s", "low", "--merging=abs", "-c"],
    "C": ["-e", "float", "-s", "low", "--merging=hybrid", "--rel-tol", "1e-12", "--zero-tol", "0", "-t", "1e-14",
          "-c"],
}
ARMS = {
    "pauli": ["-d", "limdd"],
    "glimdd": ["-d", "glimdd", "--group=0,2,x", "--glimdd-algebra=k0"],
    "g08x": ["-d", "glimdd", "--group=0,8,x", "--glimdd-algebra=k0"],
}
P0_FLAGS = ["-e", "qisq2", "-s", "low", "-c", "-r", "11"]
RULES = gate_collect.RULES  # ("r1", "r1b", "r2", "r3", "r4")
PHASES = ("p0a", "p0b", "p1", "redo", "p3", "p4", "s")


def rules_from_args(a):
    """The rules in force: gate_collect.py's defaults (R1 off, R1b to R4 on) and the switches."""
    if a.r1 and a.no_r1:
        raise SystemExit("--r1 and --no-r1 exclude each other")
    rules = dict(gate_collect.DEFAULT_RULES)
    rules["r1"] = bool(a.r1)
    for r in RULES[1:]:
        if getattr(a, "no_" + r):
            rules[r] = False
    return rules


# --- corpus -------------------------------------------------------------------------------------

def read_circuit(path):
    """(n, gates, t gates) of a QASM file of the exact-DD sets (one statement per ';')."""
    n, g, t = None, 0, 0
    with open(path) as f:
        for st in f.read().split(";"):
            st = st.strip()
            if not st or st.startswith(("OPENQASM", "include", "creg", "//")):
                continue
            if st.startswith("qreg"):
                n = int(st.split("[")[1].split("]")[0])
                continue
            g += 1
            if st.split()[0] in ("t", "tdg"):
                t += 1
    if n is None:
        raise SystemExit("%s: no qreg" % path)
    return n, g, t


def corpus(dirs, only):
    """The circuits of [SET=]DIR arguments; SET defaults to the directory's name, or its parent's for .../qasm
    (the artifact's orig/qasm). The success test and gate_collect.py know the artifact set as "orig"."""
    out = []
    for d in dirs:
        base, sep, path = d.partition("=")
        if not sep:
            path = d
            base = os.path.basename(os.path.normpath(d))
            if base == "qasm":
                base = os.path.basename(os.path.dirname(os.path.normpath(d)))
        d = path
        for f in sorted(os.listdir(d)):
            if f.endswith(".qasm"):
                p = os.path.join(d, f)
                n, g, t = read_circuit(p)
                out.append({"cid": base + "__" + f[:-5], "set": base, "path": p, "n": n, "gates": g, "t": t})
    out.sort(key=lambda c: (c["n"], c["gates"], c["cid"]))
    if only:
        keep = set(only)
        out = [c for c in out if c["cid"] in keep]
        missing = keep - {c["cid"] for c in out}
        if missing:
            raise SystemExit("--circuits: not in the corpus: %s" % ", ".join(sorted(missing)))
    return out


# --- running ------------------------------------------------------------------------------------

class Gate:
    def __init__(self, a):
        self.a = a
        self.root = os.path.abspath(a.root)
        self.rules = rules_from_args(a)
        os.makedirs(self.root, exist_ok=True)
        path = os.path.join(self.root, "rules.json")
        if os.path.exists(path):
            with open(path) as f:
                old = json.load(f)
            if old.get("rules") != self.rules:
                raise SystemExit("%s holds the rules %s; this call asks %s (use another --root)" % (
                    path, json.dumps(old.get("rules")), json.dumps(self.rules)))
        with open(path, "w") as f:
            json.dump({"rules": self.rules, "runner": os.path.abspath(a.runner),
                       "ref_runner": a.ref_runner and os.path.abspath(a.ref_runner),
                       "corpus": [os.path.abspath(d) for d in a.corpus], "circuits": a.circuits,
                       "caps": {"p1": a.cap_p1, "timed": a.cap_timed, "p0a": a.p0a_cap, "p0a_retry": a.p0a_retry_cap,
                                "p0b": a.p0b_cap}}, f, indent=1, sort_keys=True)
        self.env = dict(os.environ)
        for v in ("QSYLVAN_REL_TOL", "QSYLVAN_ZERO_TOL"):
            self.env.pop(v, None)
        self.circuits = corpus(a.corpus, a.circuits.split(",") if a.circuits else None)

    def pdir(self, phase):
        d = os.path.join(self.root, phase)
        os.makedirs(os.path.join(d, "logs"), exist_ok=True)
        return d

    def results(self, phase):
        p = os.path.join(self.root, phase, "results.jsonl")
        return {r["job"]: r for r in m7_lib.read_jsonl([p])} if os.path.exists(p) else {}

    def json_of(self, phase, jid):
        return os.path.join(self.root, phase, "logs", jid + ".json")

    def wait_load(self, limit):
        """Wait until the 1-minute load is below limit (None: no wait); (load, waited s, waived)."""
        t0 = time.time()
        while limit is not None and os.getloadavg()[0] >= limit:
            if time.time() - t0 >= self.a.load_wait_max:
                return os.getloadavg()[0], round(time.time() - t0, 1), True
            time.sleep(self.a.load_poll)
        return os.getloadavg()[0], round(time.time() - t0, 1), False

    def run(self, phase, jobs, parallel, load=None, tag=""):
        """Run jobs through m7_run.py (all in one call, at most parallel at a time), skipping done ones."""
        d = self.pdir(phase)
        done = self.results(phase)
        todo = [j for j in jobs if j["id"] not in done]
        with open(os.path.join(d, "jobs.jsonl"), "a") as f:
            for j in todo:
                f.write(json.dumps(j, sort_keys=True) + "\n")
        if not todo or self.a.plan_only:
            return len(todo)
        ld, waited, waived = self.wait_load(load)
        up = subprocess.run(["uptime"], capture_output=True, text=True).stdout.strip()
        pending = os.path.join(d, "pending.jsonl")
        with open(pending, "w") as f:
            for j in todo:
                f.write(json.dumps(j, sort_keys=True) + "\n")
        t0 = time.time()
        rc = subprocess.call([sys.executable, "-I", "-B", os.path.join(HERE, "m7_run.py"), pending,
                              os.path.join(d, "results.jsonl"), "--logs", os.path.join(d, "logs"),
                              "--parallel", str(parallel), "--grace", str(self.a.grace)], env=self.env,
                             stdout=subprocess.DEVNULL if len(todo) <= 2 else None)
        m7_lib.append_jsonl(os.path.join(d, "starts.jsonl"), {
            "jobs": [j["id"] for j in todo], "tag": tag, "start": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t0)),
            "secs": round(time.time() - t0, 1), "load1": round(ld, 2), "waited_s": waited, "waived": waived,
            "uptime": up, "m7_run_rc": rc})
        if rc == 4:
            raise SystemExit("m7_run.py stopped: too little free disk")
        return len(todo)

    def job(self, phase, jid, argv, cap, params):
        p = dict(params, phase=phase)
        return {"id": jid, "kind": "runner", "argv": argv, "cap_s": float(cap),
                "meta": {"family": "gate", "owner": "gate", "tag": phase, "params": p}}

    # --- P0 ---------------------------------------------------------------------------------------

    def p0_argv(self, binary, path, arm, tables, extra):
        argv = [binary, path] + (ARMS[arm] if arm != "sparse" else ["-d", "glimdd", "--group=0,2,x",
                                                                     "--glimdd-algebra=sparse"])
        return argv + P0_FLAGS + ["--node-tab-size", str(tables[0]), "--lim-tab-size", str(tables[1]),
                                  "--wgt-tab-size", str(tables[2])] + extra

    def p0a(self):
        ph, cap, rcap = "p0a", self.a.p0a_cap, self.a.p0a_retry_cap
        T = (23, 25, 23)
        runner, ref = os.path.abspath(self.a.runner), self.a.ref_runner and os.path.abspath(self.a.ref_runner)

        def jid(c, arm, tag=""):
            return "p0a__%s__%s%s" % (c["cid"], arm, tag)

        def fin(res, j):
            return res.get(j, {}).get("status") == m7_lib.FINISHED

        def timeout(res, j):
            return res.get(j, {}).get("status") == "timeout"

        # wave 1: Pauli samples
        jobs = [self.job(ph, jid(c, "pauli"), self.p0_argv(runner, c["path"], "pauli", T, ["--amp-sample=32"]), cap,
                         dict(cid=c["cid"], arm="pauli", n=c["n"], cap=cap, wave=1)) for c in self.circuits]
        self.run(ph, jobs, 2, tag="p0a pauli")
        res = self.results(ph)

        def k0_extra(c, res):
            pj = jid(c, "pauli")
            if fin(res, pj):
                return ["--amp-at=" + self.json_of(ph, pj)], pj
            return ["--amp-sample=32"], None

        # wave 2: k0 at Pauli's points
        jobs = []
        for c in self.circuits:
            extra, src = k0_extra(c, res)
            jobs.append(self.job(ph, jid(c, "k0"), self.p0_argv(runner, c["path"], "glimdd", T, extra), cap,
                                 dict(cid=c["cid"], arm="k0", n=c["n"], cap=cap, points=src, wave=2)))
        self.run(ph, jobs, 2, tag="p0a k0")
        res = self.results(ph)

        def same_as_k0(c, k0id, cap_, extra_tag=""):
            k0 = self.job_by_id(ph, k0id)
            out = []
            args = k0["argv"][2:]
            sp = [x if x != "--glimdd-algebra=k0" else "--glimdd-algebra=sparse" for x in args]
            out.append(self.job(ph, jid(c, "sparse", extra_tag), [runner, c["path"]] + sp, cap_,
                                dict(cid=c["cid"], arm="sparse", n=c["n"], cap=cap_, like=k0id)))
            if ref:
                rf = [x for x in args if x != "--glimdd-algebra=k0"]
                out.append(self.job(ph, jid(c, "ref", extra_tag), [ref, c["path"]] + rf, cap_,
                                    dict(cid=c["cid"], arm="ref", n=c["n"], cap=cap_, like=k0id)))
            return out

        # wave 3: sparse (and the reference) where k0 finished
        jobs = []
        for c in self.circuits:
            if fin(res, jid(c, "k0")):
                jobs += same_as_k0(c, jid(c, "k0"), cap)
        self.run(ph, jobs, 2, tag="p0a sparse/ref")
        res = self.results(ph)
        # wave 4: retry at rcap where one arm timed out and the other finished
        jobs = []
        for c in self.circuits:
            p, k = jid(c, "pauli"), jid(c, "k0")
            if timeout(res, k) and fin(res, p):
                extra, src = k0_extra(c, res)
                jobs.append(self.job(ph, jid(c, "k0", "__retry"), self.p0_argv(runner, c["path"], "glimdd", T, extra),
                                     rcap, dict(cid=c["cid"], arm="k0", n=c["n"], cap=rcap, points=src, retry=True)))
            elif timeout(res, p) and fin(res, k):
                jobs.append(self.job(ph, jid(c, "pauli", "__retry"),
                                     self.p0_argv(runner, c["path"], "pauli", T, ["--amp-at=" + self.json_of(ph, k)]),
                                     rcap, dict(cid=c["cid"], arm="pauli", n=c["n"], cap=rcap, points=k, retry=True)))
        self.run(ph, jobs, 2, tag="p0a retry")
        res = self.results(ph)
        jobs = []
        for c in self.circuits:
            k = jid(c, "k0", "__retry")
            if fin(res, k):
                jobs += same_as_k0(c, k, rcap, "__retry")
        self.run(ph, jobs, 2, tag="p0a retry sparse/ref")
        res = self.results(ph)
        # wave 6: small node table on the 20 smallest circuits k0 finished
        small = [c for c in self.circuits if fin(res, jid(c, "k0"))][: self.a.p0a_small]
        jobs = []
        for c in small:
            k0 = self.job_by_id(ph, jid(c, "k0"))
            args = list(k0["argv"][2:])
            i = args.index("--node-tab-size")
            args[i + 1] = str(self.a.p0a_small_nodes)
            for arm, alg in (("k0", "k0"), ("sparse", "sparse")):
                a2 = [x if not x.startswith("--glimdd-algebra=") else "--glimdd-algebra=" + alg for x in args]
                jobs.append(self.job(ph, jid(c, arm, "__small"), [runner, c["path"]] + a2, cap,
                                     dict(cid=c["cid"], arm=arm, n=c["n"], cap=cap, small=True)))
        self.run(ph, jobs, 2, tag="p0a small tables")
        if self.a.no_p0a_gc:
            return
        # wave 7: every circuit k0 finished, at a node table of 4 to 8 times k0's peak, so that it collects; where
        # that table fills in both arms, again at 16 to 32 and then 64 to 128 times the peak
        for extra, tag, prev in ((2, "__gc", None), (4, "__gc4", "__gc"), (6, "__gc6", "__gc4")):
            res = self.results(ph)
            jobs = []
            for c in self.circuits:
                k = jid(c, "k0")
                if not fin(res, k):
                    continue
                if prev is not None and not all(res.get(jid(c, a, prev), {}).get("status") == "table-full"
                                                for a in ("k0", "sparse")):
                    continue
                with open(self.json_of(ph, k)) as f:
                    peak = json.load(f)["statistics"]["max_nodes"]
                size = max(12, math.ceil(math.log2(max(peak, 1))) + extra)
                if size >= T[0]:
                    continue
                args = list(self.job_by_id(ph, k)["argv"][2:])
                args[args.index("--node-tab-size") + 1] = str(size)
                for arm in ("k0", "sparse"):
                    a2 = [x if not x.startswith("--glimdd-algebra=") else "--glimdd-algebra=" + arm for x in args]
                    jobs.append(self.job(ph, jid(c, arm, tag), [runner, c["path"]] + a2, cap,
                                         dict(cid=c["cid"], arm=arm, n=c["n"], cap=cap, gc=True, nodes=size)))
            self.run(ph, jobs, 2, tag="p0a collecting tables %s" % tag)

    def job_by_id(self, phase, jid):
        p = os.path.join(self.root, phase, "jobs.jsonl")
        found = None
        for j in m7_lib.read_jsonl([p]):
            if j["id"] == jid:
                found = j
        if found is None:
            raise SystemExit("no job %s in %s" % (jid, p))
        return found

    def p0b_circuits(self):
        sys.path.insert(0, os.path.dirname(os.path.abspath(self.a.gen)))
        import gen_random_cliffT  # noqa: E402
        d = os.path.join(self.pdir("p0b"), "qasm")
        os.makedirs(d, exist_ok=True)
        cnt = self.a.p0b_count
        out = []
        for s in range(1, cnt + 1):
            rng = random.Random("p0b-%d" % s)
            n = rng.randint(4, 24)
            q = s / cnt
            if q <= 0.25:
                lo, hi = n, 10 * n
            elif q <= 0.5:
                lo, hi = 10 * n + 1, 20 * n
            else:
                lo, hi = 20 * n + 1, 30 * n
            g = rng.randint(lo, hi)
            path = os.path.join(d, "rand_s%04d_n%d_g%d.qasm" % (s, n, g))
            if not os.path.exists(path):
                txt, count, _ = gen_random_cliffT.generate(n, 1.0 / 3.0, s, "random", gates=g)
                assert count == g
                with open(path, "w") as f:
                    f.write(txt)
            out.append({"cid": "s%04d" % s, "seed": s, "path": path, "n": n, "gates": g})
        return out

    def p0b(self):
        ph, cap = "p0b", self.a.p0b_cap
        T = (21, 23, 21)
        runner = os.path.abspath(self.a.runner)
        circ = self.p0b_circuits()

        def jid(c, arm, w=1):
            return "p0b__%s__%s__w%d" % (c["cid"], arm, w)

        jobs = [self.job(ph, jid(c, "k0"), self.p0_argv(runner, c["path"], "glimdd", T, ["--amp-sample=32", "-w", "1"]),
                         cap, dict(cid=c["cid"], arm="k0", n=c["n"], gates=c["gates"], seed=c["seed"], workers=1))
                for c in circ]
        self.run(ph, jobs, 2, tag="p0b k0")
        res = self.results(ph)
        jobs = []
        for c in circ:
            k = jid(c, "k0")
            pts = ["--amp-at=" + self.json_of(ph, k)] if res.get(k, {}).get("status") == m7_lib.FINISHED \
                else ["--amp-sample=32"]
            base = dict(cid=c["cid"], n=c["n"], gates=c["gates"], seed=c["seed"], workers=1)
            jobs.append(self.job(ph, jid(c, "pauli"), self.p0_argv(runner, c["path"], "pauli", T, pts + ["-w", "1"]),
                                 cap, dict(base, arm="pauli")))
            jobs.append(self.job(ph, jid(c, "sparse"), self.p0_argv(runner, c["path"], "sparse", T,
                                                                     ["--amp-sample=32", "-w", "1"]),
                                 cap, dict(base, arm="sparse")))
            jobs.append(self.job(ph, jid(c, "g08x"), self.p0_argv(runner, c["path"], "g08x", T, pts + ["-w", "1"]),
                                 cap, dict(base, arm="g08x")))
        self.run(ph, jobs, 2, tag="p0b pauli/sparse/g08x")
        w8 = circ[: self.a.p0b_w8]
        jobs = [self.job(ph, jid(c, "k0", 8), self.p0_argv(runner, c["path"], "glimdd", T, ["--amp-sample=32", "-w", "8"]),
                         cap, dict(cid=c["cid"], arm="k0", n=c["n"], gates=c["gates"], seed=c["seed"], workers=8))
                for c in w8]
        self.run(ph, jobs, 1, tag="p0b k0 w8")
        res = self.results(ph)
        jobs = []
        for c in w8:
            k = jid(c, "k0", 8)
            pts = ["--amp-at=" + self.json_of(ph, k)] if res.get(k, {}).get("status") == m7_lib.FINISHED \
                else ["--amp-sample=32"]
            jobs.append(self.job(ph, jid(c, "pauli", 8), self.p0_argv(runner, c["path"], "pauli", T, pts + ["-w", "8"]),
                                 cap, dict(cid=c["cid"], arm="pauli", n=c["n"], gates=c["gates"], seed=c["seed"],
                                           workers=8)))
        self.run(ph, jobs, 1, tag="p0b pauli w8")

    # --- P1 to S ----------------------------------------------------------------------------------

    def argv(self, arm, cfg, c, workers, points):
        wgt = "26" if cfg == "C" and self.rules["r1b"] else "23"
        return [os.path.abspath(self.a.runner), c["path"]] + ARMS[arm] + CONFIGS[cfg] + [
            "--node-tab-size", "23", "--lim-tab-size", "25", "--wgt-tab-size", wgt, "--cache-size", "20",
            "-r", "11", "-w", str(workers)] + points

    def points(self, arm, cfg, c):
        """D samples its own points. C reads its own arm's P1 D run at 1 worker (for the 8-worker runs as
        well) whenever that run finished, whatever R1 says; without one it samples (no reference) with R1
        off, and is not run with R1 on (None)."""
        if cfg == "D":
            return ["--amp-sample=32"]
        jd = gate_collect.jid("p1", "D", 1, arm, c["cid"], 1)
        rec = self.results("p1").get(jd)
        if rec is not None and rec.get("status") == m7_lib.FINISHED:
            return ["--amp-at=" + self.json_of("p1", jd)]
        return None if self.rules["r1"] else ["--amp-sample=32"]

    def timed_job(self, phase, cfg, workers, arm, c, rep, cap):
        pts = self.points(arm, cfg, c)
        if pts is None:
            return None
        return self.job(phase, gate_collect.jid(phase, cfg, workers, arm, c["cid"], rep),
                        self.argv(arm, cfg, c, workers, pts), cap,
                        dict(cid=c["cid"], set=c["set"], n=c["n"], t=c["t"], config=cfg, workers=workers, arm=arm,
                             rep=rep))

    def order(self, i, rep, arms):
        """Pauli first on odd circuits (1-based), alternating with the repeat as well."""
        return list(arms) if (i + rep) % 2 == 0 else list(reversed(arms))

    def solo_reps(self, phase, cfg, workers, cl, reps, cap, arms=("pauli", "glimdd")):
        """Solo timed runs, repeat-major, arms alternating; cl: list of (index, circuit, arms to run)."""
        for rep in reps:
            for i, c, which in cl:
                for arm in self.order(i, rep, arms):
                    if arm not in which:
                        continue
                    j = self.timed_job(phase, cfg, workers, arm, c, rep, cap)
                    if j is not None:
                        self.run(phase, [j], 1, load=self.a.load_quiet, tag="%s %s w%d rep %d" % (phase, cfg, workers, rep))

    def summary(self):
        return gate_collect.Collect(self.root, self.rules)

    def p1(self):
        for cfg in ("D", "C"):
            if self.rules["r4"]:
                for c in self.circuits:
                    jobs = [j for j in (self.timed_job("p1", cfg, 1, arm, c, 1, self.a.cap_p1)
                                        for arm in ("pauli", "glimdd")) if j is not None]
                    if jobs:
                        self.run("p1", jobs, len(jobs), load=self.a.load_p1, tag="p1 %s pair" % cfg)
            else:
                self.solo_reps("p1", cfg, 1, [(i + 1, c, ("pauli", "glimdd")) for i, c in enumerate(self.circuits)],
                               [1], self.a.cap_timed)

    def redo(self):
        if not self.rules["r4"]:
            return
        col = self.summary()
        for cfg in ("D", "C"):
            for i, c in enumerate(self.circuits):
                for arm in ("pauli", "glimdd"):
                    if col.needs_redo(cfg, arm, c["cid"]):
                        j = self.timed_job("redo", cfg, 1, arm, c, 1, self.a.cap_timed)
                        if j is not None:
                            self.run("redo", [j], 1, load=self.a.load_quiet, tag="redo %s" % cfg)

    def p3(self):
        col = self.summary()
        reps = [1] if col.early_stop() else [1, 2, 3]
        for cfg in ("D", "C"):
            cl = []
            for i, c in enumerate(self.circuits):
                f = col.finished_1w(cfg, c["cid"])
                if self.rules["r3"] and not any(f.values()):
                    continue
                cl.append((i + 1, c, ("pauli", "glimdd")))
            self.solo_reps("p3", cfg, 8, cl, reps, self.a.cap_timed)

    def p4(self):
        col = self.summary()
        if col.early_stop():
            print("gate_m8: P4 skipped: the early stop (R2) holds: %s" % col.early_stop_reason(), flush=True)
            return
        reps = [1, 2, 3] if self.rules["r4"] else [2, 3]
        for cfg in ("D", "C"):
            cl = []
            for i, c in enumerate(self.circuits):
                f = col.finished_1w(cfg, c["cid"])
                if f["pauli"] and f["glimdd"]:
                    cl.append((i + 1, c, ("pauli", "glimdd")))
            self.solo_reps("p4", cfg, 1, cl, reps, self.a.cap_timed)

    def s(self):
        heavy = [c for c in self.circuits if c["t"] >= self.a.t_heavy and c["set"] in self.a.s_sets.split(",")]
        if self.rules["r3"] and self.results("p1"):
            # R3: a circuit Pauli did not finish under D at 1 worker can be judged on neither criterion
            col = self.summary()
            heavy = [c for c in heavy if col.finished_1w("D", c["cid"])["pauli"]]
        cl = [(i + 1, c, ("pauli", "g08x")) for i, c in enumerate(heavy)]
        self.solo_reps("s", "D", 1, cl, [1, 2, 3], self.a.cap_timed, arms=("pauli", "g08x"))


# --- self-test ----------------------------------------------------------------------------------

def selftest():
    """The C jobs' points on a fabricated root, planned with --plan-only: a C job reads its own arm's P1 D run at
    1 worker (--amp-at) iff that run finished, at 1 worker in p1 and redo and at 8 in p3; otherwise it samples
    (R1 off) or is not run (R1 on). Also the table sizes, the rule switches and a root's rules."""
    import contextlib
    import io
    import tempfile

    checks = []
    with tempfile.TemporaryDirectory() as t:
        corp = os.path.join(t, "orig")
        os.makedirs(corp)
        for k in (1, 2, 3):
            with open(os.path.join(corp, "g%d.qasm" % k), "w") as f:
                f.write('OPENQASM 2.0;\ninclude "qelib1.inc";\nqreg q[%d];\nh q[0];\nt q[0];\ncx q[0],q[1];\n' % (3 + k))
        cids = ["orig__g1", "orig__g2", "orig__g3"]
        # P1 D: g1 both finished; g2 Pauli filled its table, glimdd finished; g3 neither finished
        d_status = {("orig__g1", "pauli"): "finished", ("orig__g1", "glimdd"): "finished",
                    ("orig__g2", "pauli"): "table-full", ("orig__g2", "glimdd"): "finished",
                    ("orig__g3", "pauli"): "timeout", ("orig__g3", "glimdd"): "timeout"}

        def seed(root, cfg, status, wall=None):
            d = os.path.join(root, "p1", "logs")
            os.makedirs(d, exist_ok=True)
            for (cid, arm), st in sorted(status.items()):
                j = gate_collect.jid("p1", cfg, 1, arm, cid, 1)
                js = os.path.join(d, j + ".json")
                with open(js, "w") as f:
                    json.dump({"amp_points": ["0000"], "amp_values": [[0.5, 0.0]],
                               "statistics": {"simulation_time": 1.0, "norm": 1.0, "max_nodes": 10, "n_qubits": 4}}, f)
                m7_lib.append_jsonl(os.path.join(root, "p1", "results.jsonl"), {
                    "job": j, "status": st, "rc": 0 if st == m7_lib.FINISHED else 1,
                    "wall_outer_s": (wall or {}).get((cid, arm), 1.1), "max_rss_kb": 1000, "argv": ["x", "-j", js],
                    "meta": {"params": {"cid": cid, "config": cfg, "arm": arm, "set": "orig", "workers": 1}}})

        def gate(root, *extra):
            return Gate(parser().parse_args(["--root", root, "--runner", os.path.join(t, "runner"), "--corpus", corp,
                                             "--plan-only"] + list(extra) + ["p1"]))

        def jobs(root, phase):
            p = os.path.join(root, phase, "jobs.jsonl")
            return {j["id"]: j["argv"] for j in m7_lib.read_jsonl([p])} if os.path.exists(p) else {}

        def points(argv):
            return [x for x in argv if x.startswith("--amp-")]

        def own(root, arm, cid):
            return ["--amp-at=" + os.path.join(root, "p1", "logs", gate_collect.jid("p1", "D", 1, arm, cid, 1) + ".json")]

        def want(root, r1, sample=("--amp-sample=32",)):
            """The C jobs' points: own arm's D json iff that D run finished, else sampled (R1 off) or no job (R1 on)."""
            out = {}
            for (cid, arm), st in sorted(d_status.items()):
                if st == m7_lib.FINISHED:
                    out[(arm, cid)] = own(root, arm, cid)
                elif not r1:
                    out[(arm, cid)] = list(sample)
            return out

        def c_points(js, workers=1):
            """{(arm, cid): points} of the C jobs at workers (the ids are phase__cfg__wN__arm__cid__rK)."""
            return {(j.split("__")[3], "__".join(j.split("__")[4:-1])): points(a) for j, a in js.items()
                    if j.split("__")[1] == "C" and a[a.index("-w") + 1] == str(workers)}

        # 1. the rules: defaults, --r1, --no-r1, --no-r1b
        ap = parser()
        rules = [rules_from_args(ap.parse_args(x + ["--root", "r", "--runner", "b", "--corpus", "c", "p1"]))
                 for x in ([], ["--r1"], ["--no-r1"], ["--no-r1b"])]
        checks.append(("rules", [sorted(k for k, v in r.items() if v) for r in rules],
                       [["r1b", "r2", "r3", "r4"], ["r1", "r1b", "r2", "r3", "r4"], ["r1b", "r2", "r3", "r4"],
                        ["r2", "r3", "r4"]]))
        try:
            rules_from_args(ap.parse_args(["--r1", "--no-r1", "--root", "r", "--runner", "b", "--corpus", "c", "p1"]))
            refused = False
        except SystemExit:
            refused = True
        checks.append(("--r1 --no-r1 refused", refused, True))
        # 2. p1, R1 off (the default): every arm runs under C; the points are its own arm's D run's iff it finished
        r = os.path.join(t, "r1off")
        seed(r, "D", d_status)
        g = gate(r)
        g.p1()
        js = jobs(r, "p1")
        checks.append(("p1 C points, R1 off", c_points(js), want(r, False)))
        checks.append(("p1 no D job again", sorted(j for j in js if j.split("__")[1] == "D"), []))
        checks.append(("weight tables", sorted({(j.split("__")[1], a[a.index("--wgt-tab-size") + 1]) for j, a in js.items()}),
                       [("C", "26")]))
        try:
            gate(r, "--r1")
            refused = False
        except SystemExit:
            refused = True
        checks.append(("other rules on a root refused", refused, True))
        # 3. p1, R1 on: no C job where the arm's D run did not finish
        r1 = os.path.join(t, "r1on")
        seed(r1, "D", d_status)
        gate(r1, "--r1").p1()
        checks.append(("p1 C points, R1 on", c_points(jobs(r1, "p1")), want(r1, True)))
        # 4. R1 off, after P1's C runs (all finished; Pauli's g1 C run ended at 1700 s, so it is redone): the redo
        # at 1 worker and p3 at 8 workers read the same 1-worker P1 D runs
        seed(r, "C", {k: "finished" for k in d_status}, wall={("orig__g1", "pauli"): 1700.0})
        g = gate(r)
        with contextlib.redirect_stdout(io.StringIO()):
            g.redo()
            g.p3()
        checks.append(("redo C points", c_points(jobs(r, "redo")), {("pauli", "orig__g1"): own(r, "pauli", "orig__g1")}))
        p3 = jobs(r, "p3")
        checks.append(("p3 C points at 8 workers", c_points(p3, 8), want(r, False)))
        checks.append(("p3 D points at 8 workers", sorted({tuple(points(a)) for j, a in p3.items()
                                                            if j.split("__")[1] == "D"}), [("--amp-sample=32",)]))
        checks.append(("p3 C repeats", sorted({j.rsplit("__", 1)[1] for j in p3 if j.split("__")[1] == "C"}),
                       ["r1", "r2", "r3"]))
        checks.append(("p3 weight tables", sorted({(j.split("__")[1], a[a.index("--wgt-tab-size") + 1])
                                                   for j, a in p3.items()}), [("C", "26"), ("D", "23")]))
        # 5. --no-r1b: C's weight table 2^23
        r2 = os.path.join(t, "nor1b")
        seed(r2, "D", d_status)
        gate(r2, "--no-r1b").p1()
        checks.append(("--no-r1b weight table", sorted({a[a.index("--wgt-tab-size") + 1] for a in jobs(r2, "p1").values()}),
                       ["23"]))
        checks.append(("circuits", [c["cid"] for c in g.circuits], cids))
    bad = [(n, got, want_) for n, got, want_ in checks if got != want_]
    for n, got, want_ in checks:
        print("selftest %-30s %s" % (n, "ok" if (n, got, want_) not in bad else "FAILED: got %r, want %r" % (got, want_)))
    print("selftest: %d of %d checks ok" % (len(checks) - len(bad), len(checks)))
    return 1 if bad else 0


def parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("phases", nargs="+", choices=PHASES + ("all",))
    ap.add_argument("--root", required=True)
    ap.add_argument("--runner", required=True, help="the W = 2 Release runner the gate measures")
    ap.add_argument("--ref-runner", help="P0(a): the runner before M8 (sparse), JSON compared with sparse's")
    ap.add_argument("--corpus", action="append", required=True,
                    help="[SET=]DIR, a directory of QASM files (repeat); SET is its name, or its parent's for .../qasm")
    ap.add_argument("--circuits", default="", help="only these circuit ids (SET__STEM), for a dry run")
    ap.add_argument("--r1", action="store_true",
                    help="switch rule R1 on: a C run counts as finished only if it agrees with its own arm's D run, "
                         "and an arm with no finished D run is not run under C (off by default: reported only)")
    ap.add_argument("--no-r1", action="store_true", help="rule R1 off (the default)")
    for r in RULES[1:]:
        ap.add_argument("--no-" + r, action="store_true", help="switch rule %s off" % r.upper())
    ap.add_argument("--cap-p1", type=float, default=2000.0)
    ap.add_argument("--cap-timed", type=float, default=1800.0)
    ap.add_argument("--p0a-cap", type=float, default=120.0)
    ap.add_argument("--p0a-retry-cap", type=float, default=900.0)
    ap.add_argument("--p0a-small", type=int, default=20)
    ap.add_argument("--p0a-small-nodes", type=int, default=15)
    ap.add_argument("--no-p0a-gc", action="store_true", help="skip p0a's pass at a node table near each peak")
    ap.add_argument("--p0b-cap", type=float, default=60.0)
    ap.add_argument("--p0b-count", type=int, default=2000)
    ap.add_argument("--p0b-w8", type=int, default=200)
    ap.add_argument("--gen", default=os.path.join(HERE, "..", "exactdd", "gen_random_cliffT.py"))
    ap.add_argument("--t-heavy", type=int, default=300)
    ap.add_argument("--s-sets", default="orig,gen_extension", help="corpus sets of the success test")
    ap.add_argument("--load-p1", type=float, default=3.0)
    ap.add_argument("--load-quiet", type=float, default=1.0)
    ap.add_argument("--load-wait-max", type=float, default=1800.0)
    ap.add_argument("--load-poll", type=float, default=15.0)
    ap.add_argument("--grace", type=float, default=0.0)
    ap.add_argument("--plan-only", action="store_true")
    ap.add_argument("--selftest", action="store_true", help="plan C jobs on a fabricated root and check their points "
                                                            "(alone: gate_m8.py --selftest)")
    return ap


def main():
    if "--selftest" in sys.argv[1:]:
        if len(sys.argv) != 2:
            raise SystemExit("gate_m8.py: --selftest takes no other argument")
        return selftest()
    a = parser().parse_args()
    g = Gate(a)
    phases = PHASES if "all" in a.phases else a.phases
    for ph in phases:
        t0 = time.time()
        print("gate_m8: %s start %s, load %.2f" % (ph, time.strftime("%H:%M:%S"), os.getloadavg()[0]), flush=True)
        getattr(g, ph)()
        print("gate_m8: %s end %s (%.0f s)" % (ph, time.strftime("%H:%M:%S"), time.time() - t0), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
