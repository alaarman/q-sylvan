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
