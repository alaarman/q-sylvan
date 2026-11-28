/*
 * Copyright 2026 System Verification Lab, LIACS, Leiden University
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

/**
 * Random circuits on the generalised LIMDD (milestone M5, design_m5.md 6.1, 6.4 to 6.6; step V8): after every gate the
 * per-level counts against the Pauli LIMDD at (0,2,X) and against the EVDD at q = 1, monotonicity between included
 * groups, the groups (k,1,X) against each other, and the same circuits at 1, 2 and 8 workers.
 *
 * THE CIRCUITS (design 6.4; lgo5_art_circuit of limdd_gen_oracle_m5.h). 200 seeds; seed s has n = 3 + (s mod 10)
 * qubits and 3n gates (10n with GLIMDD_TEST_SCALE=full, and in CI4 always: D331), drawn by the exact-DD artifact's sampling model: three classes
 * of equal weight (t; one of h, s, sdg, x, y, z; one of cx, cz, swap), qubits uniform and distinct, the two-qubit gates
 * on an ordered pair (control, target) whose control lies below the target about half the time. Every part starts each
 * circuit from |0^n> and keeps beside it the dense vector the same gates were applied to (lgo5_apply_cx, doubles in the
 * library's basis order, and in CI2 lgo5_apply_wgt, exact weights of the session's table). The counts are the note's
 * stored(i) and quasi(i) (prop:counts) by limdd_quasi_counts, the terminal left out; every part keeps them for the input
 * and after each gate, per circuit, gate and level, and compares them level by level.
 *   Before the parts, whatever GLIMDD_TEST_PARTS names, the run checks that the 200 circuits at its scale follow that model
 * (ci_circuits; claims-fix, D329), as a generator that drew from another model would leave the parts passing on circuits
 * that miss what they are there to reach; at the default scale both at 3n gates and at CI4's 10n. Seed s on 3 + (s mod 10)
 * qubits (written out here, not read from the generator) with its 3n (10n) gates, so 20 seeds of each n; every gate one of the model's ten, with the library's gate id the parts
 * call, its qubits in range and a two-qubit gate's distinct; the three classes, the gates within a class, the qubit of a
 * one-qubit gate and each qubit of a two-qubit gate uniform, and the control of cx and cz below its target as often as
 * above, each by chi^2 below its 1e-6 quantile (lgo5_chi2_limit, as OP5's sampler test); cx and cz each in both
 * orientations; the circuits of one n pairwise different, and circuit s the same when drawn again. Each part requires its
 * seeds of each n, and CI1 requires that design 2.5's path (the counter below) ran for a cx whose control lies below its
 * target, not only for a swap's middle cx.
 *   ci1  The Pauli differential (design 6.4; the note's cor:known (a)). Per n, two sessions in turn in this process (M1's
 *        one group a session, as M4's XD1): the Pauli LIMDD (limdd_nodes_init, the canonical form ALWAYS), from
 *        limdd_all_zero_state, each gate as qasm/run_qasm_on_qmdd.c applies it (limdd_gate, limdd_cgate_either for cx and
 *        cz, limdd_swap), on one Lace worker: its gate tasks hand labels and nodes to thieves through Lace, which
 *        ThreadSanitizer does not see, and M1's frozen code carries no marks of them (D326); then G(0,2,X), on
 *        GLIMDD_TEST_WORKERS, from glimdd_basis_state by glimdd_gate, glimdd_cgate_either and glimdd_swap with the same
 *        arguments. Both on qisq2 weights under low normalisation. At each circuit's end every amplitude of each
 *        side (limdd_eval) against the dense vector within 1e-9. Then the two count arrays, circuit by circuit, gate by
 *        gate and level by level; some level must be skipped on both sides.
 *   ci2  q = 1 against the EVDD (design 6.5; cor:known (b)): G(0,1) and G(1,1) on qisq2, CI1's circuits; after every gate
 *        the dense exact weights go through an EVDD built by evbdd_makenode (DI1's of test_limdd_gen_diff.c, which keeps a
 *        level iff its cofactors differ), and its per-level counts (lgw_counts of limdd_gen_oracle_m3.h) equal
 *        limdd_quasi_counts'. At each circuit's end every amplitude by weight index against the dense weights, a comparison
 *        of handles: the session asserts limdd_lim_generation() unchanged before each (design 6.3, D276; claims-fix, D330).
 *   ci3  Monotonicity (design 6.6; cor:mono): the 60 circuits of CI1's seeds at n = 3 to 8 (the first 10 of each n) in
 *        sessions in turn of eleven groups on qisq2, (0,2,X), (0,4,X), (0,8,X), (1,8,X), (2,8,X) and (0,2), (1,4), (1,4,X),
 *        (0,1), (0,1,X), (1,8); for every pair whose first group lies inside the second by cor:mono's condition (X in the
 *        first only if in the second, and q = 1, or k <= k' and q | q'), which takes in design 6.6's chain and its five
 *        other pairs, stored and quasi of the second at most the first's, for the input and after every gate, at every
 *        level; some pair must have fewer somewhere. Every amplitude at each circuit's end against the dense vector.
 *   ci4  <X> (cor:known (c)): G(k,1,X) for k = 0 to 3 on qisq2, CI1's first 50 seeds (all 200 at full scale), each circuit
 *        of 10n gates at every scale: the four count arrays equal after every gate; every amplitude at each circuit's end against
 *        the dense vector. At 3n gates the circuits make so few superpositions that no state at q = 1 has a store the canonical
 *        form reads, and faults of the groups with k >= 1 there (a store read as trivial, a coset minimum or R2's swap left out)
 *        give the same counts as G(0,1,X); at 10n gates the first 50 seeds show each of them (claims-fix, D331).
 *   ci5  Worker counts (design 6.1's CI5; no statement of the note): CI1's first 50 seeds (all 200 at full scale) in
 *        G(0,2,X) on qisq2, per n three sessions in turn at 1, 2 and 8 workers, the part's own counts whatever
 *        GLIMDD_TEST_WORKERS says. The 1-worker session keeps the counts after every gate and every amplitude at the end;
 *        the 2- and 8-worker sessions must give the same counts exactly and the same amplitudes within 1e-12, and the
 *        first difference stops the part with its seed, gate, level and worker count.
 *
 * WHAT IS COMPARED (design 6.3, rem:order). Only counts and amplitudes cross a session, and nothing else is compared:
 * no edge, label, root or store, within a session or across sessions. The counts of a canonical diagram are those of
 * the state's orbits (prop:counts), the same whatever order the library built it in, whatever R2's label order, and on
 * any number of workers; on qisq2 the amplitudes are exact values. So every comparison here is order-free, and every
 * line a part prints, but its span after "counts info:", is the same at every worker count. One comparison is by handle:
 * CI2 reads each amplitude as a weight index and compares it with the index of the dense weight, within its session, where
 * on qisq2 one value has one index as long as no collection remaps the weights; so the session asserts that no LIMDD
 * collection ran (limdd_lim_generation() unchanged, D276) before it compares. Sylvan's collections of CI2's EVDDs touch
 * neither the LIMDD tables nor the weight table.
 *
 * SESSIONS AND TABLES. A session runs one part's circuits of one n in one group, and collects none of its LIMDD tables:
 * they are sized (ci_sizes) for all of its circuits, at full scale too, and at each circuit's end every one of them and
 * the weight table must be at most a quarter full, a check of its own, so that a session that came near filling one fails
 * there by the table's name. CI2's EVDDs live in Sylvan's node table, whose own collection, started by evbdd_makenode on a
 * full table, protects only the edges of the call it starts in (DI1's header): that table has 2^20 buckets here, and
 * between two gates, with no EVDD edge held, the session runs sylvan_gc() when the EVDDs built since its last collection
 * could pass half of it (at most 2^n - 1 nodes a build), which no LIMDD table and no weight is touched by. The largest
 * fills a session met follow the operation cache and the workers' interleaving, and are printed after "counts info:".
 *
 * GLIMDD_TEST_WORKERS (1 to 8) is the Lace workers of every session of CI1 (but its Pauli side's) to CI4, GLIMDD_TEST_PARTS runs the parts it
 * names (ci1 to ci5; the check of the circuits runs whatever it names), GLIMDD_TEST_SCALE=full makes every circuit 10n gates and gives CI4 and CI5 all 200 seeds (design
 * 6's conventions). A part that fails does not stop the others: each part asked for runs to its verdict and the run
 * fails at the end; CI5 alone stops at its first difference, as design 6.1 says.
 */

#include <inttypes.h>
#include <math.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan.h>
#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_gates.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_limdd_canon.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_group.h"
#include "qsylvan_limdd_inspect.h"
#include "qsylvan_limdd_lim.h"
#include "qsylvan_limdd_node.h"
#include "qsylvan_limdd_ops.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_oracle_m3.h"
#include "limdd_gen_oracle_m5.h"
#include "limdd_gen_session.h"

/* --- What a part counts, and how it fails ------------------------------------------------------------ */

#define CI_SEEDS    200
#define CI_MAX_N    LGO5_ART_MAX_N
#define CI_MAX_ROWS (LGO5_ART_MAX_GATES + 1)   /* the input and the state after each gate */
#define CI_DIM      (UINT32_C(1) << CI_MAX_N)
#define CI_SHOWN    8                          /* failures named on stderr; the rest are counted */

typedef struct {
    const char *part;
    uint64_t checks, fails;
} ci_run_t;

/* A check: counted, and the first CI_SHOWN failures of a part named on stderr, each after "FAIL:" and the part's name. */
static bool __attribute__((format(printf, 3, 4)))
ci_check(ci_run_t *R, bool ok, const char *fmt, ...)
{
    R->checks++;
    if (ok) return true;
    if (R->fails < CI_SHOWN) {
        va_list ap;
        va_start(ap, fmt);
        fprintf(stderr, "test_limdd_gen_circ: FAIL: %s: ", R->part);
        vfprintf(stderr, fmt, ap);
        fprintf(stderr, "\n");
        va_end(ap);
    }
    R->fails++;
    return false;
}

/* The part's line: what it ran, then its checks and failures since its last line. */
static void
ci_line(ci_run_t *R, uint64_t *checks, uint64_t *fails, const char *line)
{
    printf("%s; %" PRIu64 " checks, %" PRIu64 " failed\n", line, R->checks - *checks, R->fails - *fails);
    *checks = R->checks;
    *fails = R->fails;
}

/* The part's last line: what it ran in all, then all its checks and failures. */
static void
ci_total_line(const ci_run_t *R, const char *line)
{
    printf("%s; %" PRIu64 " checks in the part, %" PRIu64 " failed\n", line, R->checks, R->fails);
}

/* GLIMDD_TEST_SCALE=full. */
static bool ci_full = false;

/* The gates of circuit s at the run's scale. */
static uint32_t
ci_len(uint32_t s)
{
    return lgo5_art_gates(lgo5_art_n(s), ci_full);
}

/* The gates of circuit s in a part: the run's scale, or 10n for a part that runs its circuits at full scale's length (CI4, D331). */
static uint32_t
ci_len_of(uint32_t s, bool full)
{
    return lgo5_art_gates(lgo5_art_n(s), full || ci_full);
}

/* --- The circuits against design 6.4's sampling model (claims-fix, D329) --------------------------------- */

/*
 * The model's ten gates (design 6.4, as benchmark/exactdd/README.md gives the artifact's): the class of each (0 the T gate,
 * 1 a one-qubit Clifford gate, 2 a two-qubit gate) and the library's gate id the parts call with, for cx and cz the id of
 * the gate on the target and for swap none.
 */
#define CI_MODEL 10

static const struct {
    const char *name;
    uint32_t cls, id;
} ci_model[CI_MODEL] = {
    { "t", 0, GATEID_T }, { "h", 1, GATEID_H }, { "s", 1, GATEID_S },   { "sdg", 1, GATEID_Sdag }, { "x", 1, GATEID_X },
    { "y", 1, GATEID_Y }, { "z", 1, GATEID_Z }, { "cx", 2, GATEID_X }, { "cz", 2, GATEID_Z },      { "swap", 2, 0 },
};

/* chi^2 of the counts obs[0 .. cells - 1] of total draws against equal chances, added to *x; its degrees of freedom to *df. */
static void
ci_chi2_flat(const uint64_t *obs, uint32_t cells, double *x, uint32_t *df)
{
    uint64_t total = 0;
    for (uint32_t c = 0; c < cells; c++) total += obs[c];
    if (total == 0 || cells < 2) return;
    const double e = (double)total / (double)cells;
    for (uint32_t c = 0; c < cells; c++) *x += ((double)obs[c] - e) * ((double)obs[c] - e) / e;
    *df += cells - 1;
}

/* Whether two circuits of len gates are the same gates on the same qubits. */
static bool
ci_same_circuit(const lgo5_astep_t *a, const lgo5_astep_t *b, uint32_t len)
{
    for (uint32_t i = 0; i < len; i++)
        if (strcmp(a[i].step.g.name, b[i].step.g.name) != 0 || a[i].step.qs[0] != b[i].step.qs[0] || a[i].step.qs[1] != b[i].step.qs[1]) return false;
    return true;
}

/* A chi^2 statistic against its 1e-6 quantile: a check, and its text for the line. */
static void
ci_chi2_check(ci_run_t *R, const char *what, double x, uint32_t df, char *out, size_t len)
{
    const double lim = lgo5_chi2_limit(df, 1e-6);
    (void)ci_check(R, x <= lim, "%s: chi^2 %.2f at df %u, above its 1e-6 quantile %.2f", what, x, df, lim);
    snprintf(out, len, "%s %.2f (df %u, limit %.2f)", what, x, df, lim);
}

/*
 * The 200 circuits of 3n gates (full: of 10n gates), against design 6.4's model, before any part runs (the file's header says
 * what is checked and why). Main thread, no session.
 */
static int
ci_circuits(bool full)
{
    ci_run_t R = { "circuits", 0, 0 };
    lgo5_astep_t *all = (lgo5_astep_t *)calloc((size_t)CI_SEEDS * LGO5_ART_MAX_GATES, sizeof(lgo5_astep_t));
    lgo5_astep_t *again = (lgo5_astep_t *)calloc(LGO5_ART_MAX_GATES, sizeof(lgo5_astep_t));
    test_assert(all != NULL && again != NULL);
    uint32_t nof[CI_SEEDS], len[CI_SEEDS];
    uint64_t seeds_n[CI_MAX_N + 1], by_gate[CI_MODEL], by_cls[3], one_q[CI_MAX_N + 1][CI_MAX_N], first_q[CI_MAX_N + 1][CI_MAX_N],
        second_q[CI_MAX_N + 1][CI_MAX_N], orient[2][2];
    memset(seeds_n, 0, sizeof(seeds_n));
    memset(by_gate, 0, sizeof(by_gate));
    memset(by_cls, 0, sizeof(by_cls));
    memset(one_q, 0, sizeof(one_q));
    memset(first_q, 0, sizeof(first_q));
    memset(second_q, 0, sizeof(second_q));
    memset(orient, 0, sizeof(orient)); /* [cx, cz][control above, below its target] */
    uint64_t gates = 0;
    for (uint32_t s = 0; s < CI_SEEDS; s++) {
        const uint32_t n = 3 + s % 10, want = (full ? 10 : 3) * n; /* design 6.4, written out */
        nof[s] = n;
        len[s] = 0;
        (void)ci_check(&R, lgo5_art_n(s) == n && ci_len_of(s, full) == want, "seed %u: %u qubits and %u gates, not 3 + (s mod 10) = %u and %u", s,
                       lgo5_art_n(s), ci_len_of(s, full), n, want);
        seeds_n[n]++;
        lgo5_astep_t *c = &all[(size_t)s * LGO5_ART_MAX_GATES];
        len[s] = lgo5_art_circuit(s, want, c);
        (void)ci_check(&R, len[s] == want, "seed %u: %u gates drawn, not %u", s, len[s], want);
        if (len[s] != want) continue;
        (void)ci_check(&R, lgo5_art_circuit(s, want, again) == want && ci_same_circuit(c, again, want), "seed %u: drawn again, another circuit", s);
        for (uint32_t i = 0; i < want; i++) {
            const lgo5_astep_t *a = &c[i];
            uint32_t g = 0;
            while (g < CI_MODEL && strcmp(a->step.g.name, ci_model[g].name) != 0) g++;
            if (!ci_check(&R, g < CI_MODEL, "seed %u, gate %u: %s is no gate of the model", s, i, a->step.g.name)) continue;
            const uint32_t nq = ci_model[g].cls == 2 ? 2 : 1;
            const bool swap = strcmp(ci_model[g].name, "swap") == 0;
            (void)ci_check(&R, a->gateid == ci_model[g].id && a->step.g.nq == nq && (a->step.g.kind == LGO5_SWAP) == swap,
                           "seed %u, gate %u (%s): the library's gate id %u or the catalogue row (%u qubits) is not the model's", s, i, a->step.g.name,
                           a->gateid, a->step.g.nq);
            const uint32_t q0 = a->step.qs[0], q1 = a->step.qs[1];
            if (!ci_check(&R, q0 < n && (nq == 1 || (q1 < n && q1 != q0)), "seed %u, gate %u (%s): qubits %u, %u of %u", s, i, a->step.g.name, q0, q1, n))
                continue;
            gates++;
            by_gate[g]++;
            by_cls[ci_model[g].cls]++;
            if (nq == 1) {
                one_q[n][q0]++;
                continue;
            }
            first_q[n][q0]++;
            second_q[n][q1]++;
            if (!swap) orient[g == 7 ? 0 : 1][q0 > q1]++;
        }
    }
    for (uint32_t n = 3; n <= CI_MAX_N; n++) (void)ci_check(&R, seeds_n[n] == CI_SEEDS / 10, "%" PRIu64 " seeds on %u qubits, not %u", seeds_n[n], n, CI_SEEDS / 10);
    /* the circuits of one n pairwise different */
    uint64_t pairs = 0, same = 0;
    for (uint32_t s = 0; s < CI_SEEDS; s++)
        for (uint32_t t = s + 1; t < CI_SEEDS; t++) {
            if (nof[s] != nof[t] || len[s] != len[t] || len[s] == 0) continue;
            pairs++;
            if (ci_same_circuit(&all[(size_t)s * LGO5_ART_MAX_GATES], &all[(size_t)t * LGO5_ART_MAX_GATES], len[s]) && same++ == 0)
                (void)ci_check(&R, false, "seeds %u and %u draw the same circuit", s, t);
        }
    (void)ci_check(&R, pairs > 0 && same == 0, "%" PRIu64 " of %" PRIu64 " pairs of circuits on as many qubits are the same", same, pairs);
    /* the frequencies */
    char tc[96], tg1[96], tg2[96], tq1[96], tqa[96], tqb[96], tor[96];
    double x = 0;
    uint32_t df = 0;
    ci_chi2_flat(by_cls, 3, &x, &df);
    ci_chi2_check(&R, "classes", x, df, tc, sizeof(tc));
    x = 0;
    df = 0;
    ci_chi2_flat(&by_gate[1], 6, &x, &df);
    ci_chi2_check(&R, "one-qubit Clifford gates", x, df, tg1, sizeof(tg1));
    x = 0;
    df = 0;
    ci_chi2_flat(&by_gate[7], 3, &x, &df);
    ci_chi2_check(&R, "two-qubit gates", x, df, tg2, sizeof(tg2));
    x = 0;
    df = 0;
    for (uint32_t n = 3; n <= CI_MAX_N; n++) ci_chi2_flat(one_q[n], n, &x, &df);
    ci_chi2_check(&R, "a one-qubit gate's qubit", x, df, tq1, sizeof(tq1));
    x = 0;
    df = 0;
    for (uint32_t n = 3; n <= CI_MAX_N; n++) ci_chi2_flat(first_q[n], n, &x, &df);
    ci_chi2_check(&R, "a two-qubit gate's first qubit", x, df, tqa, sizeof(tqa));
    x = 0;
    df = 0;
    for (uint32_t n = 3; n <= CI_MAX_N; n++) ci_chi2_flat(second_q[n], n, &x, &df);
    ci_chi2_check(&R, "its second", x, df, tqb, sizeof(tqb));
    const uint64_t ab[2] = { orient[0][0] + orient[1][0], orient[0][1] + orient[1][1] };
    x = 0;
    df = 0;
    ci_chi2_flat(ab, 2, &x, &df);
    ci_chi2_check(&R, "cx and cz with the control below", x, df, tor, sizeof(tor));
    (void)ci_check(&R, orient[0][0] > 0 && orient[0][1] > 0 && orient[1][0] > 0 && orient[1][1] > 0,
                   "cx with its control above, below its target %" PRIu64 ", %" PRIu64 " times, cz %" PRIu64 ", %" PRIu64, orient[0][0], orient[0][1], orient[1][0],
                   orient[1][1]);
    printf("circuits: design 6.4's sampling model on the parts' %u circuits, %u on each n from 3 to %u, %s gates each; %" PRIu64 " gates: t %" PRIu64
           ", one-qubit Clifford %" PRIu64 ", two-qubit %" PRIu64 " (cx with the control above, below its target %" PRIu64 ", %" PRIu64 ", cz %" PRIu64 ", %" PRIu64
           ", swap %" PRIu64 "); chi^2 of %s, %s, %s, %s, %s, %s, %s; %" PRIu64 " pairs of circuits on as many qubits all different, each circuit the same"
           " drawn again; %" PRIu64 " checks, %" PRIu64 " failed\n",
           CI_SEEDS, CI_SEEDS / 10, CI_MAX_N, full ? "10n" : "3n", gates, by_cls[0], by_cls[1], by_cls[2], orient[0][0], orient[0][1], orient[1][0],
           orient[1][1], by_gate[9], tc, tg1, tg2, tq1, tqa, tqb, tor, pairs, R.checks, R.fails);
    free(again);
    free(all);
    return R.fails != 0;
}

/* --- Counts kept per circuit, row and level ------------------------------------------------------------ */

/* stored and quasi of `circuits` circuits, CI_MAX_ROWS rows of CI_MAX_N levels each; row 0 the input. */
typedef struct {
    size_t circuits;
    size_t *st, *qu;
} ci_counts_t;

static void
ci_counts_init(ci_counts_t *C, size_t circuits)
{
    C->circuits = circuits;
    C->st = (size_t *)calloc(circuits * CI_MAX_ROWS * CI_MAX_N, sizeof(size_t));
    C->qu = (size_t *)calloc(circuits * CI_MAX_ROWS * CI_MAX_N, sizeof(size_t));
    LGO_REQUIRE(C->st != NULL && C->qu != NULL, "test_limdd_gen_circ: out of memory for counts");
}

static void
ci_counts_free(ci_counts_t *C)
{
    free(C->st);
    free(C->qu);
    C->st = C->qu = NULL;
}

static size_t
ci_ix(size_t c, uint32_t row, uint32_t level)
{
    return (c * CI_MAX_ROWS + row) * CI_MAX_N + level;
}

/* --- Fills ------------------------------------------------------------------------------------------ */

/* The largest fill of each table a session met, read at each circuit's end, and CI2's collections of Sylvan's table. */
typedef struct {
    size_t node, body, lim, stab, pauli, wgt, ev;
    uint64_t evgcs;
} ci_fill_t;

static size_t
ci_max(size_t a, size_t b)
{
    return a > b ? a : b;
}

/*
 * At a circuit's end, between operations: the tables' fills into F, each required at most a quarter of its table, so that
 * a session whose circuits came near filling one fails by its name here rather than stopping at a full table. Nothing is
 * collected in a session of LIMDDs (ci_sizes). On a worker.
 */
static void
ci_fills(ci_run_t *R, const lgs_session_t *S, bool pauli, ci_fill_t *F)
{
    size_t node = limdd_node_table_count(), body = 0, lim = 0, stab = 0, pw = 0;
    if (pauli) {
        lim = limdd_lim_table_count();
        pw = limdd_pauli_table_count();
    } else {
        glimdd_table_counts(&body, &lim, &stab);
    }
    const size_t wgt = (size_t)sylvan_edge_weights_count_entries();
    F->node = ci_max(F->node, node);
    F->body = ci_max(F->body, body);
    F->lim = ci_max(F->lim, lim);
    F->stab = ci_max(F->stab, stab);
    F->pauli = ci_max(F->pauli, pw);
    F->wgt = ci_max(F->wgt, wgt);
    (void)ci_check(R, 4 * node <= S->node_t && 4 * body <= S->body_t && 4 * lim <= S->lim_t && 4 * stab <= S->stab_t && 4 * pw <= S->body_t &&
                          4 * (uint64_t)wgt <= sylvan_get_edge_weight_table_size(),
                   "n=%u (%u,%u%s)%s: a table past a quarter full: nodes %zu, bodies %zu, LIMs %zu, stores %zu, Pauli words %zu, weights %zu", S->n,
                   S->k, S->q, S->x ? ",X" : "", pauli ? " Pauli" : "", node, body, lim, stab, pw, wgt);
}

/* The fills as printed after "counts info:" (no ';' in it: the span ends at the next one). */
static void
ci_fill_str(const ci_fill_t *F, bool pauli, bool ev, char *out, size_t len)
{
    if (pauli)
        snprintf(out, len, "largest fills nodes %zu, LIMs %zu, Pauli words %zu, weights %zu", F->node, F->lim, F->pauli, F->wgt);
    else if (ev)
        snprintf(out, len, "largest fills nodes %zu, bodies %zu, LIMs %zu, stores %zu, weights %zu, EVDD nodes %zu at Sylvan's %" PRIu64
                 " collections", F->node, F->body, F->lim, F->stab, F->wgt, F->ev, F->evgcs);
    else
        snprintf(out, len, "largest fills nodes %zu, bodies %zu, LIMs %zu, stores %zu, weights %zu", F->node, F->body, F->lim, F->stab, F->wgt);
}

/*
 * The four LIMDD tables of a session, which no session collects: 2^17 buckets each, room for all of its circuits at full
 * scale with every table at most a quarter full (D325 has the fills measured). The weight table and Sylvan's own tables
 * as the session header has them (2^16 weights), but Sylvan's in CI2.
 */
static void
ci_sizes(lgs_session_t *S)
{
    S->node_t = S->body_t = S->lim_t = S->stab_t = (size_t)1 << 17;
}

/* --- Applying a gate ----------------------------------------------------------------------------------- */

/* One gate of the circuit on e: the Pauli LIMDD's calls, as the QASM runner makes them, or M5's with the same arguments. */
static LIMDD
ci_apply(bool pauli, LIMDD e, const lgo5_astep_t *a, uint32_t n, bool *ok)
{
    const lgo5_gate_t *g = &a->step.g;
    const uint32_t *qs = a->step.qs;
    *ok = true;
    if (g->kind == LGO5_SWAP) return pauli ? limdd_swap(e, qs[0], qs[1], n) : glimdd_swap(e, qs[0], qs[1], n);
    if (g->nq == 2) return pauli ? limdd_cgate_either(e, a->gateid, qs[0], qs[1], n, ok) : glimdd_cgate_either(e, a->gateid, qs[0], qs[1], n, ok);
    return pauli ? limdd_gate(e, a->gateid, qs[0], n) : glimdd_gate(e, a->gateid, qs[0], n);
}

/* The amplitude of e, read at level 0, at the basis state y of the library's order (bit j for qubit j). On a worker. */
static EVBDD_WGT
ci_eval(LIMDD e, uint32_t n, uint64_t y)
{
    bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
    for (uint32_t j = 0; j < n; j++) bits[j] = (y >> j) & 1u;
    return limdd_eval(e, bits, n);
}

/* --- One session of circuits (CI1, CI3, CI4, CI5) ------------------------------------------------------- */

/* What a session runs and where its counts go: the circuits seeds[0 .. count - 1] of one n, as circuits c0 + i of C. */
typedef struct {
    ci_run_t *R;
    bool pauli;                 /* CI1's first side; else G(k,q[,X]) */
    const uint32_t *seeds;
    size_t count, c0;
    ci_counts_t *C;
    lgo_cx *amps;               /* CI5's 1-worker session: every amplitude at a circuit's end, CI_DIM per circuit */
    const ci_counts_t *want;    /* CI5's 2- and 8-worker sessions: the 1-worker session's counts */
    const lgo_cx *want_amps;    /* and its amplitudes */
    bool stop;                  /* CI5: a difference was found; the session ends there */
    ci_fill_t F;
    uint64_t gates, nodes;
    uint64_t below, swaps;      /* G(k,q[,X]): M5's counters below (design 2.5's path) and swap over the session's gates */
    bool full;                  /* the circuits at 10n gates whatever the run's scale (CI4, D331) */
    const char *side;
} ci_job_t;

static int
ci_session(const lgs_session_t *S)
{
    ci_job_t *J = (ci_job_t *)S->ctx;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    lgo_cx *v = (lgo_cx *)calloc(N, sizeof(lgo_cx));
    lgo5_astep_t *steps = (lgo5_astep_t *)calloc(LGO5_ART_MAX_GATES, sizeof(lgo5_astep_t));
    test_assert(v != NULL && steps != NULL);
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    bool zeros[64 * LIMDD_PAULI_WORDS] = { 0 };
    glimdd_gstats_t g0;
    memset(&g0, 0, sizeof(g0));
    if (!J->pauli) glimdd_gstats_read(&g0);
    for (size_t i = 0; i < J->count && !J->stop; i++) {
        const uint32_t s = J->seeds[i];
        const size_t c = J->c0 + i;
        test_assert(lgo5_art_n(s) == n);
        const uint32_t len = lgo5_art_circuit(s, ci_len_of(s, J->full), steps);
        e = J->pauli ? limdd_all_zero_state(n) : glimdd_basis_state(zeros);
        for (uint64_t y = 0; y < N; y++) v[y] = lgo_c(y == 0 ? 1 : 0, 0);
        for (uint32_t row = 0; row <= len && !J->stop; row++) {
            if (row > 0) {
                const lgo5_astep_t *a = &steps[row - 1];
                bool ok = false;
                e = ci_apply(J->pauli, e, a, n, &ok);
                (void)ci_check(J->R, ok, "%s n=%u seed %u gate %u (%s): the call refused the gate", J->side, n, s, row - 1, a->step.g.name);
                test_assert(lgo5_apply_cx(&a->step.g, a->step.qs, n, v));
                J->gates++;
            }
            size_t *st = J->C->st + ci_ix(c, row, 0), *qu = J->C->qu + ci_ix(c, row, 0);
            (void)limdd_quasi_counts(e, st, qu, n);
            for (uint32_t l = 0; l < n; l++) J->nodes += st[l];
            if (J->want == NULL) continue;
            const size_t *ws = J->want->st + ci_ix(c, row, 0), *wq = J->want->qu + ci_ix(c, row, 0);
            for (uint32_t l = 0; l < n && !J->stop; l++)
                if (!ci_check(J->R, st[l] == ws[l] && qu[l] == wq[l], "%u workers: seed %u, %s %u, level %u: stored %zu, quasi %zu; on 1 worker %zu, %zu",
                              S->workers, s, row == 0 ? "the input, row" : "after gate", row == 0 ? 0 : row - 1, l, st[l], qu[l], ws[l], wq[l]))
                    J->stop = true;
        }
        if (J->stop) break;
        /* Every amplitude at the end, against the dense vector; in CI5 against the 1-worker session's too. */
        uint64_t bad = 0, first = 0;
        for (uint64_t y = 0; y < N && !J->stop; y++) {
            const complex_t a = weight_as_complex(ci_eval(e, n, y));
            if ((fabs(a.r - v[y].re) > 1e-9 || fabs(a.i - v[y].im) > 1e-9) && bad++ == 0) first = y;
            if (J->amps != NULL) J->amps[c * CI_DIM + y] = lgo_c(a.r, a.i);
            if (J->want_amps == NULL) continue;
            const lgo_cx w = J->want_amps[c * CI_DIM + y];
            if (!ci_check(J->R, fabs(a.r - w.re) <= 1e-12 && fabs(a.i - w.im) <= 1e-12,
                          "%u workers: seed %u: the amplitude at %" PRIu64 " is %.17g%+.17gi, on 1 worker %.17g%+.17gi", S->workers, s, y, a.r, a.i,
                          w.re, w.im))
                J->stop = true;
        }
        (void)ci_check(J->R, bad == 0, "%s n=%u seed %u: %" PRIu64 " amplitudes off the dense vector by more than 1e-9, the first at %" PRIu64,
                       J->side, n, s, bad, first);
        e = limdd_zero_edge();
        ci_fills(J->R, S, J->pauli, &J->F);
    }
    if (!J->pauli) {
        glimdd_gstats_t g1;
        memset(&g1, 0, sizeof(g1));
        glimdd_gstats_read(&g1);
        J->below += g1.below - g0.below;
        J->swaps += g1.swap - g0.swap;
    }
    limdd_refs_popptr(1);
    free(steps);
    free(v);
    return 0;
}

/* The Pauli session's tables, fn and the tables' end, on a worker: lgs_session_task with the Pauli group, as XD1's. */
TASK_1(int, ci_pauli_task, const lgs_session_t *, S)
{
    handoff_take();
    limdd_nodes_init(S->n, S->node_t, S->body_t, S->lim_t, S->stab_t);
    limdd_set_canon_policy(LIMDD_CANON_ALWAYS, 0);
    test_assert(limdd_group_is_pauli() && !limdd_canon_is_lazy() && limdd_get_high_determinism());
    handoff_all();
    const int rc = S->fn(S);
    handoff_all();
    limdd_nodes_quit();
    handoff_all();
    handoff_give();
    return rc;
}

/* One Pauli session, from Lace's start to its stop, with lgs_session_run's hand-offs. From main. */
static int
ci_pauli_run(const lgs_session_t *S)
{
    lace_start(S->workers, 0);
    handoff_give();
    (void)RUN(lgs_sylvan_start_task, S);
    handoff_take();
    handoff_give();
    const int rc = RUN(ci_pauli_task, S);
    handoff_take();
    handoff_give();
    RUN(lgs_sylvan_stop_task);
    handoff_take();
    lace_stop();
    return rc;
}

/* A session of the circuits of J on n qubits in G(k,q[,X]) or, for J->pauli, the Pauli LIMDD; qisq2 weights. */
static int
ci_run_job(ci_job_t *J, uint32_t n, uint32_t k, uint32_t q, bool x, unsigned workers)
{
    lgs_session_t S = lgs_session_of(n, k, q, QISQ2_MAP, ci_session);
    S.x = x;
    S.workers = workers;
    ci_sizes(&S);
    S.ctx = J;
    return J->pauli ? ci_pauli_run(&S) : lgs_session_run(&S);
}

/* The seeds of n among the first `first` of the 200, in order; returns how many. */
static size_t
ci_seeds_of(uint32_t n, uint32_t first, uint32_t *out)
{
    size_t c = 0;
    for (uint32_t s = 0; s < first && s < CI_SEEDS; s++)
        if (lgo5_art_n(s) == n) out[c++] = s;
    return c;
}

/* Whether two count arrays agree for circuit c of seed s, at every row and level; the first difference named. full as ci_len_of's. */
static bool
ci_counts_eq(ci_run_t *R, const ci_counts_t *A, const ci_counts_t *B, size_t c, uint32_t s, bool full, const char *a, const char *b)
{
    const uint32_t n = lgo5_art_n(s), len = ci_len_of(s, full);
    for (uint32_t row = 0; row <= len; row++) {
        for (uint32_t l = 0; l < n; l++) {
            const size_t i = ci_ix(c, row, l);
            if (A->st[i] == B->st[i] && A->qu[i] == B->qu[i]) continue;
            return ci_check(R, false, "seed %u (n = %u), %s %u, level %u: stored, quasi %zu, %zu in %s and %zu, %zu in %s", s, n,
                            row == 0 ? "the input, row" : "after gate", row == 0 ? 0 : row - 1, l, A->st[i], A->qu[i], a, B->st[i], B->qu[i], b);
        }
    }
    return ci_check(R, true, "%s", "");
}

/* ======================================================================================================
 * CI1 (design 6.4): the Pauli differential at (0,2,X). The note's cor:known (a): G(0,2,X) has the Pauli LIMDD's LIM set,
 * so the two diagrams of a state have equal per-level counts (prop:counts), whatever their label orders (rem:order).
 * ====================================================================================================== */

static int
ci1(void)
{
    ci_run_t R = { "ci1", 0, 0 };
    uint64_t c0 = 0, f0 = 0, gates = 0, levels = 0, skipped = 0, nodes = 0, circuits = 0, below = 0, swaps = 0;
    for (uint32_t n = 3; n <= CI_MAX_N; n++) {
        uint32_t seeds[CI_SEEDS];
        const size_t ns = ci_seeds_of(n, CI_SEEDS, seeds);
        (void)ci_check(&R, ns == CI_SEEDS / 10, "n=%u: %zu of the 200 circuits, not %u", n, ns, CI_SEEDS / 10);
        ci_counts_t C[2];
        ci_job_t J[2];
        for (int side = 0; side < 2; side++) {
            ci_counts_init(&C[side], ns);
            memset(&J[side], 0, sizeof(J[side]));
            J[side].R = &R;
            J[side].pauli = side == 0;
            J[side].seeds = seeds;
            J[side].count = ns;
            J[side].C = &C[side];
            J[side].side = side == 0 ? "the Pauli LIMDD" : "G(0,2,X)";
            /* the Pauli LIMDD on one worker (D326), G(0,2,X) on GLIMDD_TEST_WORKERS */
            if (ci_run_job(&J[side], n, 0, 2, side == 1, side == 0 ? 1 : lgs_test_workers)) return 1;
        }
        uint64_t sk = 0, lv = 0;
        for (size_t c = 0; c < ns; c++) {
            (void)ci_counts_eq(&R, &C[0], &C[1], c, seeds[c], false, "the Pauli LIMDD", "G(0,2,X)");
            const uint32_t len = ci_len(seeds[c]);
            for (uint32_t row = 0; row <= len; row++) {
                for (uint32_t l = 0; l < n; l++) {
                    const size_t i = ci_ix(c, row, l);
                    sk += C[0].st[i] < C[0].qu[i] && C[1].st[i] < C[1].qu[i];
                }
            }
            lv += (uint64_t)(len + 1) * n;
        }
        (void)ci_check(&R, J[0].gates == J[1].gates, "n=%u: the two sides applied %" PRIu64 " and %" PRIu64 " gates", n, J[0].gates, J[1].gates);
        char fa[300], fb[300], line[1000];
        ci_fill_str(&J[0].F, true, false, fa, sizeof(fa));
        ci_fill_str(&J[1].F, false, false, fb, sizeof(fb));
        snprintf(line, sizeof(line),
                 "ci1 n=%u: %zu circuits, %" PRIu64 " gates on each side, the Pauli LIMDD and G(0,2,X) in two sessions on qisq2; stored and quasi"
                 " equal after every gate on %" PRIu64 " levels, %" PRIu64 " of them skipped on both, %" PRIu64 " nodes; every amplitude of both"
                 " against the dense vector; counts info: Pauli %s, G(0,2,X) %s",
                 n, ns, J[1].gates, lv, sk, J[1].nodes, fa, fb);
        ci_line(&R, &c0, &f0, line);
        circuits += ns;
        gates += J[1].gates;
        levels += lv;
        skipped += sk;
        nodes += J[1].nodes;
        below += J[1].below;
        swaps += J[1].swaps;
        for (int side = 0; side < 2; side++) ci_counts_free(&C[side]);
    }
    (void)ci_check(&R, skipped > 0, "no level was skipped on both sides: the skip was not met");
    /* claims-fix (D329): each swap takes design 2.5's path once, for its middle cx; the rest are cx gates whose control lies below their target */
    (void)ci_check(&R, below > swaps, "design 2.5's path ran %" PRIu64 " times in G(0,2,X) for %" PRIu64 " swaps: no cx with its control below its target reached it",
                   below, swaps);
    char line[500];
    snprintf(line, sizeof(line),
             "ci1: %" PRIu64 " circuits of 3 to %u qubits, %" PRIu64 " gates on each side; per-level counts equal on %" PRIu64 " levels, %" PRIu64
             " of them skipped on both, %" PRIu64 " nodes in G(0,2,X); there design 2.5's path ran %" PRIu64 " times, %" PRIu64 " of them for a cx whose control"
             " lies below its target and %" PRIu64 " for a swap's middle cx",
             circuits, CI_MAX_N, gates, levels, skipped, nodes, below, below - swaps, swaps);
    ci_total_line(&R, line);
    return R.fails != 0 || R.checks == 0;
}

/* ======================================================================================================
 * CI2 (design 6.5): q = 1 without X against the EVDD. The note's cor:known (b): G(k,1) is the trivial group for every k,
 * and its counts are those of the EVDD with the same skip rule (residuals up to a scalar; a level skipped iff the two
 * cofactors are equal).
 * ====================================================================================================== */

/* The EVDD of the weights w (the library's order: bit var of an index for qubit var) read at var, by evbdd_makenode. */
static EVBDD
ci_evbdd(const EVBDD_WGT *w, uint32_t n, uint32_t var, uint64_t prefix)
{
    if (var == n) return evbdd_bundle(EVBDD_TERMINAL, w[prefix]);
    const EVBDD lo = ci_evbdd(w, n, var + 1, prefix);
    const EVBDD hi = ci_evbdd(w, n, var + 1, prefix | (UINT64_C(1) << var));
    return evbdd_makenode(var, lo, hi);
}

/* Sylvan's node table in CI2's sessions, and the share of it the EVDDs built since its last collection may fill. */
#define CI2_SYLVAN   (UINT64_C(1) << 20)
#define CI2_EV_LIMIT (CI2_SYLVAN / 2)

typedef struct {
    ci_run_t *R;
    const uint32_t *seeds;
    size_t count;
    ci_fill_t F;
    uint64_t gates, states, ev_since, nodes, skipped;
    uint64_t guarded; /* index comparisons made after the generation check */
} ci2_job_t;

static int
ci2_session(const lgs_session_t *S)
{
    ci2_job_t *J = (ci2_job_t *)S->ctx;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    EVBDD_WGT *w = (EVBDD_WGT *)calloc(N, sizeof(EVBDD_WGT));
    lgo5_astep_t *steps = (lgo5_astep_t *)calloc(LGO5_ART_MAX_GATES, sizeof(lgo5_astep_t));
    test_assert(w != NULL && steps != NULL);
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    bool zeros[64 * LIMDD_PAULI_WORDS] = { 0 };
    /* the weight indices below are handles: valid while no LIMDD collection runs in the session (design 6.3, D276; claims-fix, D330) */
    const uint64_t gen0 = limdd_lim_generation();
    for (size_t i = 0; i < J->count; i++) {
        const uint32_t s = J->seeds[i];
        const uint32_t len = lgo5_art_circuit(s, ci_len(s), steps);
        e = glimdd_basis_state(zeros);
        for (uint64_t y = 0; y < N; y++) w[y] = y == 0 ? EVBDD_ONE : EVBDD_ZERO;
        for (uint32_t row = 0; row <= len; row++) {
            if (row > 0) {
                const lgo5_astep_t *a = &steps[row - 1];
                bool ok = false;
                e = ci_apply(false, e, a, n, &ok);
                (void)ci_check(J->R, ok, "(%u,1) n=%u seed %u gate %u (%s): the call refused the gate", S->k, n, s, row - 1, a->step.g.name);
                test_assert(lgo5_apply_wgt(&a->step.g, a->step.qs, n, w));
                J->gates++;
            }
            /* No EVDD edge is held here: Sylvan's table is collected before the build if the builds since could pass half of it. */
            if (J->ev_since + N > CI2_EV_LIMIT) {
                J->F.ev = ci_max(J->F.ev, llmsset_count_marked(nodes));
                handoff_all();
                sylvan_gc();
                handoff_all();
                J->F.evgcs++;
                J->ev_since = 0;
            }
            const EVBDD x = ci_evbdd(w, n, 0, 0);
            J->ev_since += N;
            size_t st[CI_MAX_N] = { 0 }, qu[CI_MAX_N] = { 0 }, est[CI_MAX_N] = { 0 }, equ[CI_MAX_N] = { 0 };
            (void)limdd_quasi_counts(e, st, qu, n);
            uint32_t nn = n;
            (void)lgw_counts(lgw_evbdd_key(x), n, lgw_evbdd_read, &nn, est, equ);
            uint32_t at = n;
            for (uint32_t l = 0; l < n; l++) {
                if (at == n && (st[l] != est[l] || qu[l] != equ[l])) at = l;
                J->nodes += st[l];
                J->skipped += st[l] < qu[l];
            }
            J->states++;
            if (!ci_check(J->R, at == n, "(%u,1) n=%u seed %u, %s %u, level %u: stored, quasi %zu, %zu; the EVDD's %zu, %zu", S->k, n, s,
                          row == 0 ? "the input, row" : "after gate", row == 0 ? 0 : row - 1, at == n ? 0 : at, st[at == n ? 0 : at],
                          qu[at == n ? 0 : at], est[at == n ? 0 : at], equ[at == n ? 0 : at]))
                break;
        }
        /* Every amplitude at the end, by its weight index: on qisq2 one value has one index, in a session with no collection. */
        (void)ci_check(J->R, limdd_lim_generation() == gen0, "(%u,1) n=%u seed %u: a LIMDD collection ran in the session (generation %" PRIu64 " to %" PRIu64
                       "), so weight indices are no longer the dense weights'", S->k, n, s, gen0, limdd_lim_generation());
        J->guarded++;
        uint64_t bad = 0, first = 0;
        for (uint64_t y = 0; y < N; y++)
            if (ci_eval(e, n, y) != w[y] && bad++ == 0) first = y;
        (void)ci_check(J->R, bad == 0, "(%u,1) n=%u seed %u: %" PRIu64 " amplitudes differ from the dense weights, the first at %" PRIu64, S->k, n, s,
                       bad, first);
        e = limdd_zero_edge();
        ci_fills(J->R, S, false, &J->F);
    }
    J->F.ev = ci_max(J->F.ev, llmsset_count_marked(nodes));
    limdd_refs_popptr(1);
    free(steps);
    free(w);
    return 0;
}

static int
ci2(void)
{
    ci_run_t R = { "ci2", 0, 0 };
    uint64_t c0 = 0, f0 = 0, states = 0, gates = 0, skipped = 0;
    for (uint32_t k = 0; k <= 1; k++) {
        for (uint32_t n = 3; n <= CI_MAX_N; n++) {
            uint32_t seeds[CI_SEEDS];
            ci2_job_t J;
            memset(&J, 0, sizeof(J));
            J.R = &R;
            J.seeds = seeds;
            J.count = ci_seeds_of(n, CI_SEEDS, seeds);
            (void)ci_check(&R, J.count == CI_SEEDS / 10, "(%u,1) n=%u: %zu of the 200 circuits, not %u", k, n, J.count, CI_SEEDS / 10);
            lgs_session_t S = lgs_session_of(n, k, 1, QISQ2_MAP, ci2_session);
            ci_sizes(&S);
            S.sylvan = (size_t)CI2_SYLVAN;
            S.cache = (size_t)1 << 18;
            S.ctx = &J;
            if (lgs_session_run(&S)) return 1;
            char f[400], line[1000];
            ci_fill_str(&J.F, false, true, f, sizeof(f));
            snprintf(line, sizeof(line),
                     "ci2 (%u,1) n=%u: %zu circuits, %" PRIu64 " gates; after every gate the dense weights built by evbdd_makenode, %" PRIu64
                     " states with the EVDD's per-level counts, %" PRIu64 " levels skipped, %" PRIu64 " nodes; every amplitude by weight"
                     " index, at %" PRIu64 " circuits' ends with no LIMDD collection in the session; counts info: %s",
                     k, n, J.count, J.gates, J.states, J.skipped, J.nodes, J.guarded, f);
            ci_line(&R, &c0, &f0, line);
            states += J.states;
            gates += J.gates;
            skipped += J.skipped;
        }
    }
    (void)ci_check(&R, skipped > 0, "no level was skipped: the EVDD's skip was not met");
    char line[300];
    snprintf(line, sizeof(line), "ci2: G(0,1) and G(1,1), %" PRIu64 " gates, %" PRIu64 " states with the EVDD's per-level counts, %" PRIu64
             " of their levels skipped", gates, states, skipped);
    ci_total_line(&R, line);
    return R.fails != 0 || R.checks == 0;
}

/* ======================================================================================================
 * CI3 (design 6.6): monotonicity. The note's cor:mono: where every LIM of G is one of G', on every state and level
 * stored_G'(i) <= stored_G(i) and quasi_G'(i) <= quasi_G(i).
 * ====================================================================================================== */

#define CI3_GROUPS 11
#define CI3_NMAX   8
#define CI3_PER_N  10

/* The groups: design 6.6's five with X first, then the smaller sides of its other pairs. */
#define CI3_WITH_X(k, q) { k, q, true }
#define CI3_NO_X(k, q)   { k, q, false }
static const struct {
    uint32_t k, q;
    bool x;
} ci3_groups[CI3_GROUPS] = {
    CI3_WITH_X(0, 2), CI3_WITH_X(0, 4), CI3_WITH_X(0, 8), CI3_WITH_X(1, 8), CI3_WITH_X(2, 8), CI3_NO_X(0, 2),
    CI3_NO_X(1, 4),   CI3_WITH_X(1, 4), CI3_NO_X(0, 1),   CI3_WITH_X(0, 1), CI3_NO_X(1, 8),
};
#undef CI3_WITH_X
#undef CI3_NO_X

/* cor:mono's condition for G(k,q[,X]) inside G(k',q'[,X']): X only if X', and q = 1, or k <= k' and q | q'. */
static bool
ci3_inside(uint32_t a, uint32_t b)
{
    if (ci3_groups[a].x && !ci3_groups[b].x) return false;
    return ci3_groups[a].q == 1 || (ci3_groups[a].k <= ci3_groups[b].k && ci3_groups[b].q % ci3_groups[a].q == 0);
}

/* The index of G(k,q[,X]) in ci3_groups, or CI3_GROUPS. */
static uint32_t
ci3_index(uint32_t k, uint32_t q, bool x)
{
    for (uint32_t g = 0; g < CI3_GROUPS; g++)
        if (ci3_groups[g].k == k && ci3_groups[g].q == q && ci3_groups[g].x == x) return g;
    return CI3_GROUPS;
}

static int
ci3(void)
{
    ci_run_t R = { "ci3", 0, 0 };
    uint64_t c0 = 0, f0 = 0;
    /* the 60 circuits: the first 10 of CI1's seeds of each n from 3 to 8, as circuits 10 (n - 3) + i */
    enum { NC = (CI3_NMAX - 2) * CI3_PER_N };
    uint32_t seeds[NC];
    for (uint32_t n = 3; n <= CI3_NMAX; n++) {
        uint32_t all[CI_SEEDS];
        test_assert(ci_seeds_of(n, CI_SEEDS, all) >= CI3_PER_N);
        memcpy(&seeds[(n - 3) * CI3_PER_N], all, CI3_PER_N * sizeof(uint32_t));
    }
    ci_counts_t C[CI3_GROUPS];
    uint64_t gates = 0;
    for (uint32_t g = 0; g < CI3_GROUPS; g++) {
        ci_counts_init(&C[g], NC);
        uint64_t gg = 0, nodes = 0;
        ci_fill_t F;
        memset(&F, 0, sizeof(F));
        char side[32];
        snprintf(side, sizeof(side), "G(%u,%u%s)", ci3_groups[g].k, ci3_groups[g].q, ci3_groups[g].x ? ",X" : "");
        for (uint32_t n = 3; n <= CI3_NMAX; n++) {
            ci_job_t J;
            memset(&J, 0, sizeof(J));
            J.R = &R;
            J.seeds = &seeds[(n - 3) * CI3_PER_N];
            J.count = CI3_PER_N;
            J.c0 = (n - 3) * CI3_PER_N;
            J.C = &C[g];
            J.side = side;
            if (ci_run_job(&J, n, ci3_groups[g].k, ci3_groups[g].q, ci3_groups[g].x, lgs_test_workers)) return 1;
            gg += J.gates;
            nodes += J.nodes;
            F.node = ci_max(F.node, J.F.node);
            F.body = ci_max(F.body, J.F.body);
            F.lim = ci_max(F.lim, J.F.lim);
            F.stab = ci_max(F.stab, J.F.stab);
            F.wgt = ci_max(F.wgt, J.F.wgt);
        }
        char f[300], line[700];
        ci_fill_str(&F, false, false, f, sizeof(f));
        snprintf(line, sizeof(line),
                 "ci3 (%u,%u%s): %u circuits, %" PRIu64 " gates on qisq2, %" PRIu64 " nodes over the input and the state after every gate; every"
                 " amplitude against the dense vector; counts info: %s",
                 ci3_groups[g].k, ci3_groups[g].q, ci3_groups[g].x ? ",X" : "", (unsigned)NC, gg, nodes, f);
        ci_line(&R, &c0, &f0, line);
        gates += gg;
    }
    /* design 6.6's chain and its five pairs, (k, q, X) of the smaller group and of the larger, must be included pairs */
    static const uint32_t listed[9][6] = {
        { 0, 2, 1, 0, 4, 1 }, { 0, 4, 1, 0, 8, 1 }, { 0, 8, 1, 1, 8, 1 }, { 1, 8, 1, 2, 8, 1 }, { 0, 2, 0, 0, 2, 1 },
        { 1, 4, 0, 1, 4, 1 }, { 0, 1, 0, 0, 2, 0 }, { 0, 1, 1, 0, 2, 1 }, { 1, 4, 0, 1, 8, 0 },
    };
    for (int p = 0; p < 9; p++) {
        const uint32_t a = ci3_index(listed[p][0], listed[p][1], listed[p][2] != 0), b = ci3_index(listed[p][3], listed[p][4], listed[p][5] != 0);
        (void)ci_check(&R, a < CI3_GROUPS && b < CI3_GROUPS && ci3_inside(a, b), "design 6.6's pair %d is not an included pair by cor:mono's condition", p);
    }
    uint64_t pairs = 0, compared = 0, fewer_pairs = 0, fewer = 0;
    for (uint32_t a = 0; a < CI3_GROUPS; a++) {
        for (uint32_t b = 0; b < CI3_GROUPS; b++) {
            if (a == b || !ci3_inside(a, b)) continue;
            pairs++;
            uint64_t less = 0, bad = 0;
            for (size_t c = 0; c < NC; c++) {
                const uint32_t s = seeds[c], n = lgo5_art_n(s), len = ci_len(s);
                for (uint32_t row = 0; row <= len; row++) {
                    for (uint32_t l = 0; l < n; l++) {
                        const size_t i = ci_ix(c, row, l);
                        compared++;
                        less += C[b].st[i] < C[a].st[i] || C[b].qu[i] < C[a].qu[i];
                        if (C[b].st[i] <= C[a].st[i] && C[b].qu[i] <= C[a].qu[i]) continue;
                        if (bad++ == 0)
                            (void)ci_check(&R, false,
                                           "(%u,%u%s) inside (%u,%u%s): seed %u (n = %u), %s %u, level %u: stored, quasi %zu, %zu in the larger group"
                                           " and %zu, %zu in the smaller",
                                           ci3_groups[a].k, ci3_groups[a].q, ci3_groups[a].x ? ",X" : "", ci3_groups[b].k, ci3_groups[b].q,
                                           ci3_groups[b].x ? ",X" : "", s, n, row == 0 ? "the input, row" : "after gate", row == 0 ? 0 : row - 1, l,
                                           C[b].st[i], C[b].qu[i], C[a].st[i], C[a].qu[i]);
                    }
                }
            }
            if (bad == 0) (void)ci_check(&R, true, "%s", "");
            fewer_pairs += less > 0;
            fewer += less;
        }
    }
    (void)ci_check(&R, fewer_pairs > 0, "no included pair has fewer counts anywhere in the larger group");
    char line[700];
    snprintf(line, sizeof(line),
             "ci3: %u circuits of 3 to %u qubits, %" PRIu64 " gates, in %u groups on qisq2; %" PRIu64 " included pairs by cor:mono's condition,"
             " design 6.6's nine among them; the larger group's stored and quasi at most the smaller's at %" PRIu64 " (pair, circuit, row,"
             " level) places, fewer at %" PRIu64 " of them in %" PRIu64 " pairs",
             (unsigned)NC, CI3_NMAX, gates, CI3_GROUPS, pairs, compared, fewer, fewer_pairs);
    ci_total_line(&R, line);
    for (uint32_t g = 0; g < CI3_GROUPS; g++) ci_counts_free(&C[g]);
    return R.fails != 0 || R.checks == 0;
}

/* ======================================================================================================
 * CI4 (design 6.1): <X>. The note's cor:known (c): G(k,1,X) = <X> for every k, so the four groups have one LIM set and
 * equal counts on every state (prop:counts).
 * ====================================================================================================== */

static int
ci4(void)
{
    ci_run_t R = { "ci4", 0, 0 };
    uint64_t c0 = 0, f0 = 0, gates = 0, levels = 0, circuits = 0;
    const uint32_t first = ci_full ? CI_SEEDS : 50;
    static const char *const name[4] = { "G(0,1,X)", "G(1,1,X)", "G(2,1,X)", "G(3,1,X)" };
    for (uint32_t n = 3; n <= CI_MAX_N; n++) {
        uint32_t seeds[CI_SEEDS];
        const size_t ns = ci_seeds_of(n, first, seeds);
        (void)ci_check(&R, ns == first / 10, "n=%u: %zu of the first %u circuits, not %u", n, ns, first, first / 10);
        if (ns == 0) continue;
        ci_counts_t C[4];
        uint64_t g0 = 0, lv = 0;
        ci_fill_t F;
        memset(&F, 0, sizeof(F));
        for (uint32_t k = 0; k < 4; k++) {
            ci_counts_init(&C[k], ns);
            ci_job_t J;
            memset(&J, 0, sizeof(J));
            J.R = &R;
            J.seeds = seeds;
            J.count = ns;
            J.C = &C[k];
            J.side = name[k];
            J.full = true;
            if (ci_run_job(&J, n, k, 1, true, lgs_test_workers)) return 1;
            if (k == 0) g0 = J.gates;
            (void)ci_check(&R, J.gates == g0, "n=%u: %s applied %" PRIu64 " gates, G(0,1,X) %" PRIu64, n, name[k], J.gates, g0);
            F.node = ci_max(F.node, J.F.node);
            F.body = ci_max(F.body, J.F.body);
            F.lim = ci_max(F.lim, J.F.lim);
            F.stab = ci_max(F.stab, J.F.stab);
            F.wgt = ci_max(F.wgt, J.F.wgt);
        }
        for (size_t c = 0; c < ns; c++) {
            for (uint32_t k = 1; k < 4; k++) (void)ci_counts_eq(&R, &C[0], &C[k], c, seeds[c], true, name[0], name[k]);
            lv += (uint64_t)(ci_len_of(seeds[c], true) + 1) * n;
        }
        char f[300], line[800];
        ci_fill_str(&F, false, false, f, sizeof(f));
        snprintf(line, sizeof(line),
                 "ci4 n=%u: %zu circuits of 10n gates, %" PRIu64 " gates in each of G(k,1,X) for k = 0 to 3 on qisq2; their stored and quasi equal after"
                 " every gate on %" PRIu64 " levels; every amplitude against the dense vector; counts info: %s",
                 n, ns, g0, lv, f);
        ci_line(&R, &c0, &f0, line);
        gates += g0;
        levels += lv;
        circuits += ns;
        for (uint32_t k = 0; k < 4; k++) ci_counts_free(&C[k]);
    }
    char line[300];
    snprintf(line, sizeof(line), "ci4: %" PRIu64 " circuits (CI1's first %u seeds at 10n gates), %" PRIu64 " gates in each group; counts equal on %" PRIu64 " levels",
             circuits, first, gates, levels);
    ci_total_line(&R, line);
    return R.fails != 0 || R.checks == 0;
}

/* ======================================================================================================
 * CI5 (design 6.1): worker counts, asserted in the process. No statement of the note: the counts of a canonical diagram and
 * its exact amplitudes do not depend on how many workers built it.
 * ====================================================================================================== */

static int
ci5(void)
{
    ci_run_t R = { "ci5", 0, 0 };
    uint64_t c0 = 0, f0 = 0, gates = 0, circuits = 0;
    const uint32_t first = ci_full ? CI_SEEDS : 50;
    static const unsigned workers[3] = { 1, 2, 8 };
    for (uint32_t n = 3; n <= CI_MAX_N; n++) {
        uint32_t seeds[CI_SEEDS];
        const size_t ns = ci_seeds_of(n, first, seeds);
        (void)ci_check(&R, ns == first / 10, "n=%u: %zu of the first %u circuits, not %u", n, ns, first, first / 10);
        if (ns == 0) continue;
        ci_counts_t C[3];
        memset(C, 0, sizeof(C));
        lgo_cx *amps = (lgo_cx *)calloc(ns * CI_DIM, sizeof(lgo_cx));
        test_assert(amps != NULL);
        uint64_t g[3] = { 0, 0, 0 };
        ci_fill_t F;
        memset(&F, 0, sizeof(F));
        bool stop = false;
        for (int w = 0; w < 3 && !stop; w++) {
            ci_counts_init(&C[w], ns);
            ci_job_t J;
            memset(&J, 0, sizeof(J));
            J.R = &R;
            J.seeds = seeds;
            J.count = ns;
            J.C = &C[w];
            J.amps = w == 0 ? amps : NULL;
            J.want = w == 0 ? NULL : &C[0];
            J.want_amps = w == 0 ? NULL : amps;
            J.side = "G(0,2,X)";
            if (ci_run_job(&J, n, 0, 2, true, workers[w])) return 1;
            g[w] = J.gates;
            F.node = ci_max(F.node, J.F.node);
            F.body = ci_max(F.body, J.F.body);
            F.lim = ci_max(F.lim, J.F.lim);
            F.stab = ci_max(F.stab, J.F.stab);
            F.wgt = ci_max(F.wgt, J.F.wgt);
            stop = J.stop;
        }
        if (!stop)
            (void)ci_check(&R, g[1] == g[0] && g[2] == g[0], "n=%u: %" PRIu64 ", %" PRIu64 " and %" PRIu64 " gates at 1, 2 and 8 workers", n, g[0], g[1],
                           g[2]);
        for (int w = 0; w < 3; w++)
            if (C[w].st != NULL) ci_counts_free(&C[w]);
        free(amps);
        if (stop) {
            printf("ci5 n=%u: stopped at its first difference between worker counts (named on stderr); %" PRIu64 " checks, %" PRIu64 " failed\n", n,
                   R.checks - c0, R.fails - f0);
            return 1;
        }
        char f[300], line[800];
        ci_fill_str(&F, false, false, f, sizeof(f));
        snprintf(line, sizeof(line),
                 "ci5 n=%u: %zu circuits, %" PRIu64 " gates, in G(0,2,X) on qisq2 at 1, 2 and 8 workers in turn; at 2 and 8 the counts after"
                 " every gate and every amplitude at the end equal the 1-worker session's; counts info: %s",
                 n, ns, g[0], f);
        ci_line(&R, &c0, &f0, line);
        gates += g[0];
        circuits += ns;
    }
    char line[300];
    snprintf(line, sizeof(line), "ci5: %" PRIu64 " circuits (CI1's first %u seeds), %" PRIu64 " gates, the same counts and amplitudes at 1, 2 and 8 workers",
             circuits, first, gates);
    ci_total_line(&R, line);
    return R.fails != 0 || R.checks == 0;
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_circ")) return 1;
    const char *f = getenv("GLIMDD_TEST_SCALE");
    ci_full = f != NULL && strcmp(f, "full") == 0;
    printf("test_limdd_gen_circ: parts CI1 to CI5 of design 6.1, step V8%s\n", ci_full ? ", at full scale" : "");
    int failed = 0;
    /* claims-fix (D329): whatever GLIMDD_TEST_PARTS names; at the default scale also CI4's circuits of 10n gates (D331) */
    if (ci_circuits(ci_full)) failed++;
    if (!ci_full && ci_circuits(true)) failed++;
    if (lgs_part("ci1") && ci1()) failed++;
    if (lgs_part("ci2") && ci2()) failed++;
    if (lgs_part("ci3") && ci3()) failed++;
    if (lgs_part("ci4") && ci4()) failed++;
    if (lgs_part("ci5") && ci5()) failed++;
    if (failed) printf("test_limdd_gen_circ: %d part(s) failed\n", failed);
    return failed != 0;
}
