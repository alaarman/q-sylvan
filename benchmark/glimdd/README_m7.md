# Experiments of the generalised LIMDD (milestone M7)

This directory holds the driver and the scripts that compare the node counts of the generalised
LIMDD (`-d glimdd`, the `qsylvan_glimdd_*` library) with the predictions of arXiv 2609.35271 and of
the fully reduced form's counting results, family by family. Node counts are the deliverable; the
run times in the records are not evidence of anything (the experiments ran on a shared, loaded
machine). `m7_results.md` lists the predictions that were met and the fitted growth rates.

## Build

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release            # the examples are on by default
cmake --build build --target glimdd_m7 run_qasm_on_qmdd
(cd build && ctest -R glimdd_m7_smoke)                     # Figure 5 of the paper, seconds
```

`glimdd_m7` is built with the examples (`SYLVAN_BUILD_EXAMPLES`), with `-Wall -Wextra -Werror`.
A build holds at most 64 qubits; the grid hyperisations (up to 128 qubits) and the Clifford+T
corpus (70 to 100 qubits) need `-DLIMDD_PAULI_WORDS=2`.

## The driver

One process is one run and writes one JSON line (schema `m7/1`) on stdout:

```sh
build/benchmark/glimdd/glimdd_m7 --list
build/benchmark/glimdd/glimdd_m7 --family=hyper --group=2,8 --instance=benchmark/glimdd/m7_fig5.inst
```

Options (the head of `m7_core.c` has the full list):

- `--family=NAME --group=K,Q[,x]`: the family (`hyper grid biased iqp css ds qft sum`) and the
  group G(K, Q) or G(K, Q, X).
- `--weights=qisq2|complex`: exact weights by default where Q divides 8.
- `--merging=hybrid|abs --tol --rel-tol --zero-tol`: the float merging rule (the default is
  hybrid, as the QASM runner's glimdd arm).
- Table sizes as log2 of buckets: `--nodes --lim --body --stab --wgt --sylvan --cache`.
- `--instance=FILE --param=KEY=VALUE --seed --tag`, `--deadline=SEC` (status timeout).
- `--strict` exits 2 when a check between two builds failed. `--expect-stored-total=N` exits 3
  unless every finished build stores N nodes, or when no build finished. `--strict` alone passes a
  run that made no check, so the smoke tests give both.

A record has, per build, the stored and quasi-reduced node counts per level (level i is qubit i,
the terminal is not counted), the totals, the width, the root label, the gates split into
root-label and recursive gates, the peak counts and collections; the checks between builds; the
library's counters and table cells.

## Running a grid

```sh
python3 -I -B m7_run.py JOBS.jsonl RESULTS.jsonl --logs LOGDIR [--parallel 2] [--grace 30]
python3 -I -B m7_collect.py RESULTS.jsonl [...] [--family NAME] [--json VERDICTS.json]
```

- A job is one JSON line `{"id", "kind": "driver" | "runner", "argv", "cap_s", "meta"}`.
  `m7_run.py` runs at most two at a time, each under its cap, resumes by job id, and stops when the
  disk has less than 15 GB free (exit 4). A run that times out, fills a table, fails or crashes
  gets a record with that status: it is "not finished", never a miss. A driver line that says
  finished counts only if the process then exited normally.
- `m7_collect.py` groups the records by family, calls the family's prediction module
  (`predict_diag.py`, `predict_struct.py`, `predict_chain.py`) and prints one row per prediction
  (met, missed, n.a., not finished). It exits 1 on a miss. Predictions are computed from the
  instance files and the formulas, never from an observed count.
- Run every script with `python3 -I -B` (standard library only). The dense-vector cross-checks of
  the counts at small sizes used a separate brute-force reference with numpy; it is not part of
  this directory.

## The families

Each generator writes seeded instance files and job files; a wave holds the next size of every
setting, and a setting that did not finish at a smaller size gets no larger job (pass the results
so far with `--results`).

| family | generator | instances and jobs |
|---|---|---|
| hyper, grid, biased, iqp | `gen_diag.py` | `gen_diag.py jobs --family hyper\|grid\|biased\|iqp\|iqph\|small --dir DIR --driver BIN --wave W --results R` (waves 0, 1, ... in ascending size; `iqph` is the closing H layer, `small` the small cross-checked wave). Single instances: `gen_diag.py hyper\|grid\|iqp ... --out FILE`. |
| css, ds, qft, sum | `gen_struct.py` | `gen_struct.py jobs --dir DIR --driver BIN --wave W --results R` (waves w1 to w6, and `big` for D\|S> at 32 qubits). Single instances: `gen_struct.py css\|ds\|qft ... --out FILE`. |
| chain | `gen_chain.py` | `gen_chain.py circuits OUTDIR` (30 seeded random Clifford+T circuits), then `gen_chain.py jobs --runner RUN --corpus DIR ... --arms ARM --out JOBS --results R --logs LOGS` once per arm in chain order (pauli, g02x, g04x, g08x, g18x, g28x), with `--require` and `--order cost:ARM` and `chain_run.py` for the slow arms; `chain_report.py` prints the tables. |

The chain's corpus is the exact-DD Clifford+T set of `benchmark/exactdd/README.md`: the 49 artifact
circuits (`orig/qasm/`, extracted from the git ref that README names) and the generated sets
`gen_extension/` (14) and `gen_truedepth/` (8), which `gen_random_cliffT.py` regenerates
byte-identically with the commands in that README; pass each directory with `--corpus`. Any
directory of QASM files in the same gate set works too.

The rows of each family are listed at the head of its `predict_*.py`:

- hyper (Thm 4/5): H0 the builds agree; H1 quasi 1 on tower rows; H2 and H2x the stored count of
  the skip rule, without and with X; H3 the orbit oracle; H4 growth.
- grid (Thm 6): G0 to G3 as hyper's; G4 the proof's bound at its level d; G5 growth.
- biased (Lemma 19/20, Thm 9): B0 to B4; B3 the bound with X; B5 growth.
- iqp (p. 7): I0 to I3, I5 the closing H layer on degree 2; I4 growth.
- css (Thm 11, Cor 12): C0 to C3 (tower with X, trellis counts without X); C4 growth.
- ds (p. 8): D1 to D4 in G(w-1, 2^w, X); D5 growth in the Pauli group.
- qft (Thm 13): Q0 to Q4; Q5 growth with fewer digits.
- sum (Thm 25): S0 to S2, S4 the per-level profile after the swap; S3 growth.
- chain (C11.2, C11.3): R1 (0,2,X) equals the Pauli LIMDD; R2 non-increasing along the chain;
  R3 norms; R4 amplitudes; R5 root-label gates.

## Resources

- Every job has a cap (120 to 600 s) and explicit table sizes. Two runs of the Clifford+T corpus
  at 2^23 / 2^25 tables can take about 8 GB together.
- In groups with X and K >= 1 the scratch requests grow with the label width
  M = sum_{l <= K+1} C(n, l). The library refuses a request above `GLIMDD_SCRATCH_MAX` (1 GiB by
  default; an environment variable): such a run is "not finished". In M7 this stopped G(2, Q, X)
  from about 48 qubits and G(K, Q, X) with K >= 3 from 16 to 32 qubits.
- On floats, keep phase angles well above 1e-9 rad and prefer the default hybrid merging rule; the
  absolute rule (`--merging=abs`) can leave equivalent nodes unmerged near the edges of the weight
  table's cells.

## The decision gate after M8

`gate_m8.py` runs the gate of the plan (replace the Pauli LIMDD's engine by glimdd at (0,2,X), or
keep both) and `gate_collect.py` reads its runs and prints the verdict. Both use `m7_run.py` for
every run, so a record, its log and its JSON look as in the grids above, and a phase resumes where
it stopped. Run them with `python3 -I -B`; every path is an argument.

```sh
# bash (zsh does not split $G into words)
G="--root GATE --runner build/qasm/run_qasm_on_qmdd --corpus orig/qasm --corpus gen_extension --corpus gen_truedepth"
python3 -I -B gate_m8.py $G --ref-runner OLD_RUNNER p0a p0b   # loaded host is fine
python3 -I -B gate_m8.py $G p1                                # loaded host, load < 3 at each start
python3 -I -B gate_m8.py $G redo p3 p4 s                      # quiet host, load < 1 at each start
python3 -I -B gate_collect.py GATE --json GATE/verdict.json [--ds-verdicts DS.json] [--div-tol 1e-9]
python3 -I -B gate_collect.py --selftest
python3 -I -B gate_m8.py --selftest
```

- **Runner and arms.** One W = 2 Release runner (`-DLIMDD_PAULI_WORDS=2`, the corpus goes up to
  100 qubits). Pauli is `-d limdd`; glimdd is `-d glimdd --group=0,2,x --glimdd-algebra=k0`, the
  algebra named so that a later change of the default cannot change what the gate measured.
- **Configurations.** C is `-e float -s low --merging=hybrid --rel-tol 1e-12 --zero-tol 0 -t 1e-14
  -c`, the LIMDD's default merging rule spelled out; D is `-e qisq2 -s low --merging=abs -c`, that of
  `benchmark/exactdd/run_exactdd.sh`. Each runs at 1 and 8 workers. C first used run_exactdd.sh's
  absolute rule (`--merging=abs -t 1e-14`). Under low normalisation that rule left cancellation
  residues unzeroed, and 12 of the Pauli LIMDD's 61 float finishes ended in wrong states (norm 0 to
  0.987). This happened at 1 and at 8 workers alike, and no sound setting reproduced it.
  Both arms get the same explicit tables: `--node-tab-size 23 --lim-tab-size 25 --wgt-tab-size 23`
  (26 under C, rule R1b) `--cache-size 20 -r 11`. glimdd sizes its table of label bodies as its LIM
  table.
- **Points.** A D run samples its own 32 amplitudes (`--amp-sample=32`). A C run reads the points of
  its own arm's `p1` D run at 1 worker (`--amp-at`) whenever that run finished, at 1 and at 8
  workers alike (an exact state does not depend on the worker count), so that its float state can
  be compared with the exact one. An arm with no finished D run samples its own points under C and
  has no reference (with R1 on it is not run under C). Sampling takes 32 times n projections after
  the simulation: `simulation_time` leaves them out, but the maximum RSS (and the wall time, with
  R4 off) counts them, so where one arm samples and the other reads points, the pair is not
  measured quite alike. `gate_m8.py --selftest` plans `p1`, `redo` and `p3` on a fabricated root
  and checks every C job's points.
- **Corpus.** The exact-DD Clifford+T sets (49 artifact circuits, 14 `gen_extension`, 8
  `gen_truedepth`), each as `--corpus [SET=]DIR`. The set is named after the directory, or after its
  parent for `.../qasm`; the success test judges the set `orig`, the artifact's. `--circuits
  SET__STEM,...` restricts the corpus (a dry run).
- **Phases**, in this order:
  - `p0a` (precondition): the exact-DD differential at `-e qisq2 -s low -c -r 11`, tables 23/25/23,
    120 s. Pauli samples 32 amplitudes and glimdd on k0 reads them (`--amp-at`). Where k0 finished,
    glimdd on sparse runs the same arguments, and so does `--ref-runner` (a runner from before the
    k0 algebra). An arm that timed out where its partner finished runs again for 900 s. k0 and
    sparse then run again at `--node-tab-size 15` on the 20 smallest circuits, so that they collect,
    and, since most of those overflow so small a table, once more on every circuit k0 finished at a
    node table of 4 to 8 times k0's peak, then 16 to 32 and 64 to 128 times where the smaller table
    fills in both arms (`--no-p0a-gc` skips that pass).
  - `p0b` (precondition): 2000 random circuits of the artifact's model (`gen_random_cliffT.py`;
    seed s gives n uniform in [4, 24] and a gate count in [n, 10n], (10n, 20n] or (20n, 30n] for the
    first quarter, the second quarter and the second half of the seeds), tables 21/23/21, 60 s,
    1 worker. k0 samples; Pauli
    and (0,8,X) read k0's points and sparse runs k0's arguments. The first 200 also at 8 workers.
  - `p1`: classification at 1 worker, D then C. A circuit's two arms start together, cap 2000 s.
    These runs decide finish, correctness and the early stop, not the speed.
  - `redo`: a `p1` run that ended in (1600, 2000] s runs again, alone, with the 1800 s cap.
  - `p3`: 8 workers, one run at a time, the circuits that an arm finished at 1 worker.
  - `p4`: three timed runs per arm and configuration at 1 worker, alone, where both arms finished.
  - `s`: the separate (0,8,X) success test. The circuits with at least 300 `t` gates (counted in the
    file), D at 1 worker, (0,8,X) on k0 against Pauli, three timed runs each.
  Timed runs (`p3`, `p4`, `s`) alternate the arms, Pauli first on odd circuits.
- **P0** passes with no mismatch. k0 against Pauli at the same points: node counts (final, peak,
  per level, quasi, width), norm and P(q0 = 0), and the amplitudes. k0 against sparse with the same
  arguments: every JSON field except `simulation_time` and `glimdd_algebra`. sparse against the
  reference runner: every field except `simulation_time`. (0,8,X): no more peak nodes than Pauli,
  and the same amplitudes as k0. A run that does not finish is listed, never a mismatch.
- **Metrics** per configuration (C and D, 1 and 8 workers), over the circuits that both arms finish
  correctly with Pauli at 0.5 s or more: the geometric mean, the 90th percentile (nearest rank) and
  the maximum of the glimdd/Pauli time (the median of the timed runs), the geometric mean of the
  max-RSS ratio, and the number of correct finishes per arm. **Replace** only if, in all four, the
  geometric mean is at most 1.10, the 90th percentile at most 1.30, the maximum at most 2.0, the
  RSS ratio at most 1.25 and glimdd finishes no fewer circuits; otherwise **keep both**.
- **The success test** reports (i) (0,8,X)'s peak nodes against Pauli's on every T-heavy circuit
  (more would be a bug), (ii) the median time against Pauli's on each T-heavy artifact circuit with
  Pauli at 0.5 s or more (the other sets and the count within 1.10 are reported only), and (iii)
  with `--ds-verdicts`, the D|S> rows of `m7_collect.py --json` from a rerun of the `ds` jobs.

### Rules and switches

Each proposed change to the plan's gate has its own switch. R1b, R2, R3 and R4 are on by default;
R1 is off by default (the agreement of a C run with D is reported, not applied) and `--r1` turns
it on. `gate_m8.py` writes the rules into `GATE/rules.json` and refuses another set on the same
root; `gate_collect.py --rules r1=on,r2=off,...` reads the same runs under other rules (a root
without `rules.json` reads as the defaults).

| switch | rule (on) | off |
|---|---|---|
| `--r1` (off by default) | A C run counts as finished only if its norm is within 1e-9 (relative) of its own arm's D run and its 32 amplitudes, at the D run's points, within 1e-9 times the largest D amplitude. An arm with no finished D run is not run under C. | The default. A C run counts as finished, for time, RSS and the finish count, whether or not it agrees with D; an arm with no finished D run runs under C all the same, at its own points. The agreement is reported (below). |
| `--no-r1b` | C's weight table is 2^26 in both arms; a full table means not finished, and C's finish count is reported beside the verdict. | 2^23, and C's finish count is part of the verdict. |
| `--no-r2` | Early stop: if the `p1` times exceed a limit by more than 25% in either configuration (geometric mean >= 1.375, 90th percentile >= 1.625 or maximum >= 2.5), the verdict is keep both, `p4` is skipped and `p3` runs once. | `p3` runs three times and `p4` runs. |
| `--no-r3` | A circuit that neither arm finishes in 1800 s at 1 worker leaves the 8-worker runs and the finish count, and a T-heavy circuit whose Pauli run does not finish under D at 1 worker leaves the success test (it can be judged on neither criterion). | Every circuit runs at 8 workers, counts, and runs in the success test. |
| `--no-r4` | Time is `simulation_time` (the process's wall time is beside it); `p1` pairs the arms and only classifies; timed runs are solo. | The plan as written: `p1` is the first of three solo timed runs at 1 worker with the 1800 s cap, `p4` the other two, and time is the process's wall time. |

### C against D

Whatever R1 says, `gate_collect.py` compares every C run that finished (in `p1`, `redo`, `p3`
and `p4`) with its own arm's `p1` D run at 1 worker, at the same 32 points, and prints a section
"C against D" (also under `c_vs_d` in `--json`):

- norm error |norm_C - norm_D| / |norm_D| and amplitude error max |a_C - a_D| / max |a_D| over the
  32 points; the divergence is the larger. A run diverges significantly if its divergence exceeds
  `--div-tol` (1e-9, R1's tolerance; R1 itself keeps 1e-9), and has collapsed if norm_C <= 1e-6
  norm_D (Pauli's float run on 20_900 ends at norm 0). The runner prints the norm with 6
  significant digits, so a norm error is 0 or at least 1e-6 (a norm within about 5e-7 below or
  5e-6 above norm_D reads as equal); the amplitudes carry 17 digits. A null (non-finite) value in
  the C run, or an error that overflows, counts as diverging; a D norm or amplitude scale of 0
  leaves that error undefined.
- the headline: how many of the runs with a reference diverge, the range of their divergence, how
  many collapsed, and how many of the runs without a reference (the arm had no finished D run)
  have a norm off 1 by more than `--div-tol`, and by how much. Without a reference only the norm
  can be checked, against the exact norm 1 of a circuit of unitary gates: the run sampled its own
  points, so its amplitudes cannot be checked afterwards.
- per phase, workers and arm: the C runs, those finished, with a reference, without one,
  reference mismatches (points or amplitude counts that differ from the D run's, or a JSON
  without a norm: a bug), the diverging and the collapsed runs, and a histogram of the divergence
  by decade (< 1e-12, [1e-12, 1e-9), [1e-9, 1e-6), [1e-6, 1e-3), [1e-3, 1), >= 1; a divergence of
  exactly 1e-9 lies in [1e-9, 1e-6) but does not diverge at the default tolerance). Then every
  diverging run, or the 10 worst runs when fewer diverge (circuit, repeat, norm and amplitude
  error, simulation time, both norms), every run without a reference with its norm, and every
  mismatch. `--json` holds the same, with every diverging run under `diverging_runs`.
- under each C metric block (and `p1`'s C line, which R2 reads): how many of the circuit pairs
  behind the ratios have a diverging run in either arm and in each, how many have a run without a
  usable reference (and of those, with a norm off 1), and how many of the finishes counted diverge
  or have no reference. The metrics and the verdict themselves do not change.

### Host and cost

- `p0a`, `p0b` and `p1` may run on a loaded host. `p1` waits for a 1-minute load below
  `--load-p1` (3.0) and the quiet phases for one below `--load-quiet` (1.0) before each start, up
  to `--load-wait-max` seconds; a run started after that wait is marked `waived` in the phase's
  `starts.jsonl`, which also holds the load and `uptime` at every start. Close other applications
  for the quiet phases; a sleep of the machine invalidates the runs it cut (delete their records,
  then run the phase again).
- `QSYLVAN_REL_TOL` and `QSYLVAN_ZERO_TOL` are removed from the runs' environment: they would
  silently defeat `--merging=abs`.
- Free disk: `m7_run.py` starts nothing below 15 GB free. A run at these tables reaches 1.1 to 3.5 GB
  of resident memory (C's 2^26 weight table about 0.5 GB of it); two run together in `p0` and `p1`.
- Expected cost, from runs on a shared laptop (indicative, run time only, without the load waits):
  `p0a` and `p0b` about 1.5 h on a loaded host. `p1` about 11.5 to 13 h: 7 h as with R1 on, 6 of
  them for the 11 circuits that neither arm finished in 120 s, which may run to the 2000 s cap
  under D (20_850 did not: glimdd finished it in 250 s), and up to 5.5 h more because, with R1 off,
  a circuit without a D result also runs under C (without a reference), where it is not expected
  to finish either (on 20_850 the C pair ended in 65 s: Pauli collapsed, glimdd filled its weight
  table). Config C cost 2 to 120 times D on the 10 circuits tried (about 22 times in sum at 30
  qubits and more): the absolute rule at 1e-14 leaves float nodes unmerged. On the 20-qubit
  circuits tried under C, Pauli's run collapsed to a wrong state (norm 0 on 20_900, 2e-6 on
  20_850) and glimdd's filled the 2^26 weight table. Some of Pauli's 8-worker C runs also ended in
  wrong states (4 of 12 tried, norm 2e-4 to 0.997): the same run on 30_750 agreed with D in four
  repeats one day and in none of three the next, so the outcome is not deterministic; its 1-worker
  C runs at 30 qubits and more, and every glimdd C run, agreed. The quiet phases: with the early
  stop about 1 h (3 h pessimistic), without it about 5 h (12 h pessimistic). With R1 off a
  collapsed run counts as finished, so its circuit also runs under C at 8 workers (R3), where the
  other arm may run to the 1800 s cap: up to about an hour more with the early stop; and each of
  the 11 circuits that one arm turns out to finish near the cap adds up to an hour or two more.
- Load waits come on top. A run raises the 1-minute load by its workers, which then decays with a
  one-minute time constant: after an 8-worker run the load needs one to two and a half minutes to fall
  below 1.0 even on an idle host, about 240 times in `p3`, and a 1-worker run of a minute or more
  about 20 s. Modelled with the times above on a quiet host, the waits add about 1 h to the quiet
  phases with the early stop (2.5 h pessimistic) and 2.5 h without it (8 h); `gate_collect.py`
  prints the waived starts per phase.

### Rerunning an earlier grid on new binaries

`regen_jobs.py` rebuilds the jobs of a grid from its records, so that `m7_run.py` can run them again
on other binaries into a new directory, with the same ids, arguments and caps:

```sh
python3 -I -B regen_jobs.py OLD/results.jsonl --out NEW/jobs_g02x.jsonl --arm g02x \
  --map OLD_BUILD/qasm/run_qasm_on_qmdd=NEW_BUILD/qasm/run_qasm_on_qmdd --map OLD/logs=NEW/logs \
  --forbid OLD_BUILD --glimdd-arg=--glimdd-algebra=k0 --jobs OLD/jobs_g02x.jsonl
python3 -I -B m7_run.py NEW/jobs_g02x.jsonl NEW/results.jsonl --logs NEW/logs --parallel 2 --grace 0
```

Selection is by `--k0` (glimdd at K = 0), `--pauli`, `--arm` and `--family`; `--map` rewrites every
argument (binaries, and the log directory that `--amp-at` reads), and `--forbid` stops if any
argument still names the old place. Run an arm whose points others read (the chain's Pauli arm)
first, in a call of its own.
