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
 * The canonical form of the generalised LIMDD (arXiv 2609.35271) in the diagonal family G(k,q), with
 * skipping (qsylvan_glimdd_canon.h), and the reading of a diagram (qsylvan_glimdd_ops.h), against
 * brute force, dense vectors and the fixtures of benchmark/glimdd/gen_m3_fixtures.py
 * (limdd_gen_m3_fixtures.h).
 *
 * The parts of design_m3.md 7.1 are CA1 to CA14. They joined from step T3 to step T8 (design 8); this test
 * holds all fourteen, CA13's rows of the builders (T7) and CA12 (T8) among them: R4 at a
 * node and the root edge on nodes made by hand (T4), MakeEdge (design 1.1, 1.2) on states, on records of
 * the fixtures and on arbitrary labels, and BD1 (design 5); the reading of a diagram, RD1 to RD6, and L2
 * (design 4, T6):
 *   ca1         glimdd_min_coset_diag NODE at var 0, on children made by hand for every Boolean support of
 *               1 and 2 qubits, and of 3 where the store has a row with a non-unit pivot, at k up to 2, q from
 *               1 to 4 and q = 8, each child with itself and two others, random high labels: L* the least of
 *               the class by its definition (lgo_class_brute, as a work budget affords) and by prop:class
 *               (lgo_class_formula, where its products are affordable); Z_C = <w_q>, and L* the least of the
 *               class on its group part (lem:scalars (iii));
 *               the undo on dense vectors (prop:deposit); the skip iff the state is skippable. Every pair and
 *               every class with GLIMDD_TEST_SCALE=full. exa:prop14-fails (a), (d) and (d'): one L* for the
 *               two labels of a row, and MakeEdge's edges: one at (a) and (d), one target and two root labels
 *               at (d'). MC0's key: one label at two levels, and with two high stores.
 *   ca2         CA2's reading of lgm3_r4 (design 7.6), which is also CA1's row of the fixtures: every record
 *               on its cell's nodes made by hand, L* = w w_q^j D(star), the skip, and the undo, on dense
 *               vectors or, on exact weights with both children the leaf, exactly. Then CA2 through MakeEdge:
 *               the corpus of design 7.3 on the cells of cast_cells, every call of its direct build skipping
 *               its level iff the state of its prefix is skippable (lgo_skippable, and lgo_skippable_brute
 *               where the group is small); exa:entangled and S|+>w, literal.
 *   ca3         glimdd_edge_canonical: lgm3_edge's records; on Boolean targets made by hand, read at every
 *               level from their own to 0, the label the least of A Stab(lift t) by brute force, the state
 *               kept, a label without digits returned as it is (SN0); at k = 0 the digit on a skipped qubit
 *               the label's and every (R_q^d)_j its own normal form (lem:snf0); rem:snf1's example.
 *   ca4         lgm3_mk's records, each cell's node list made by hand first: MakeEdge on labels not reduced
 *               gives the record's root edge and step, denotes |0>|low> + |1>|high>, and makes no node beyond
 *               the list. Then a pool of targets with dead nodes, built by BD1, and MakeEdge at var 0 on
 *               arbitrary labels times their own, equal edges and zero edges, at n = 3 and at n >= 4 with
 *               k = 1: the state on dense vectors, the edge BD1 builds from the same amplitudes, by handle
 *               (thm:canon (d)), the root the least of its coset where the group is small; ME2, ME3, ME6 and
 *               ME8 all occur.
 *   ca5         the corpus, the lifts of the corpus of one qubit less, and each state times a random diagonal
 *               label: equal states equal edges, one target iff lgo_equiv (thm:canon (c)), h phi on phi's target
 *               with h^-1 times its root reducing to phi's edge, |+> (x) u on u's target (lem:liftequiv), no
 *               stored node skippable or with two equal edges (thm:canon (b)).
 *   ca6         the corpus: limdd_quasi_counts = lgo_level_counts (prop:counts), and limdd_level_counts its
 *               stored counts, level by level and in all (RD5).
 *   ca7         lgm3_state's records, each cell's node list made by hand first: the direct build's root edge,
 *               per-level counts and the step of every call the record's, BD1 the same edge, no node beyond
 *               the list; each record alone in a fresh node table holds the nodes it reaches (CA5). Then every
 *               vector of the alphabets of design 7.3 (AL12 at n = 1, AL6 at n = 2, {0, 1} at n = 3, and at
 *               q = 3 their two; {0, 1, -1} at n = 3 and {0, 1} at n = 4 at full scale) through the rows of
 *               CA2, CA5 and CA6, and (T6) glimdd_norm_squared and glimdd_prob_qubit_one of every qubit
 *               against the vector (RD3, RD4).
 *   ca8         RD1 to RD6 against dense vectors (T6): the corpus by BD1, the fixtures' nodes made by hand under
 *               random labels, and nodes made by hand with arbitrary labels in sessions with X and without, each
 *               edge read at its level: limdd_eval gives its vector (RD2), its squared norm and the probability
 *               of every qubit (RD3, RD4; not with X), and its cofactors along every path, a level skipped or a
 *               node, with X a flip, denote the halves (RD1, lem:split); limdd_fprintdot's text of a known edge
 *               (RD6). RD5 is CA6's row.
 *   ca10        L2 (T6, E1) on floats: the corpus and chains of nodes with a zero low edge through the rows of
 *               CA2, CA5 and CA6 under L2, with the counts of low normalisation, the root's scalar the norm,
 *               every node it reaches of norm 1, and RD1 to RD4; ME4b's annihilation, below the band of
 *               limdd_lim_float_tol() and under L2 only (ratios 1e-13, 1e13, 1e-11 dropped; 1e-7, 1e-10, and
 *               1e-11 without L2, kept); phase-only noise and images under a diagonal label reach the
 *               noise-free target.
 *   ca11        on the default grid (the fixtures' states and records, the corpus), every counter of
 *               glimdd_stats_t nonzero.
 *   ca12        the race (T8): sessions at 1, 2 and 8 workers, on the corpus at (5, 1, 4) exact and (5, 1, 3) on
 *               floats and on sparse states of 8 qubits at (8, 1, 2) exact: every worker a leaf of a TOGETHER task,
 *               all started before any builds (asserted), each building every state by BD1 from a place of
 *               its own in the list, then each reading
 *               RD1, RD3 and RD4 on the edges the next leaf built (D145); and in fresh sessions the leaves of a
 *               SPAWN tree of 8, whose overlap is printed. Equal edges in every leaf (on floats equal per-level
 *               counts), and the digests (on floats the counts) and the values read those of the 1-worker run.
 *   ca13        forked children: glimdd_edge_canonical (T4), glimdd_makeedge and BD1 (T5),
 *               glimdd_prob_qubit_one (T6), and glimdd_tower, glimdd_iqp_edge and glimdd_from_bdd (T7) refuse a
 *               session with X, on inputs that would otherwise return at once, and come back without it; a
 *               tower term of k + 3 qubits and an IQP term of k + 2 stop the run naming the term, while the
 *               terms one qubit smaller come back, and so does p = 3 at q = 2; BD1 stops on 63 and 64 qubits
 *               before any leaf, and reaches its
 *               first leaf on 62; q = 3 on exact weights stops at init; the node, body, LIM, stab and weight
 *               tables of 4096 buckets, filled through MakeEdge, stop the run with their messages; and the stab
 *               table filled by relevel's root cells alone, the stop at relevel's own lookup (Debug: by the
 *               counter at the child's exit).
 *   ca14        macOS only: after a warm-up, MakeEdge, BD1, SN, R4 in both modes, ST3, RD1, RD3 and RD4 (T6), and
 *               BD2 to BD5 (T7) again on its inputs write no word of the image's writable segments, and make no
 *               cell or node (design 6.2; D90, D130).
 * And CA9's rows:
 *   ca9         on floats, a session at each of q = 2, 3, 4, 8 and 16, as the model's boundary cases:
 *               values of moduli 0.3, 1, 2 and 3 on each sector's lower boundary and inside sectors,
 *               rotated by every w_q^j and moved by 0, +-1e-13 and +-3e-11 radians: the sector is j,
 *               the clean of w w_q^(-j) is the same value for every j and noise, exactly real on the
 *               boundary arg = 0, the least of its class by M2's glimdd_wgt_cmp, and p = -j mod q is
 *               M2's glimdd_wgt_best_exponent(w, 0, 2) / 2; at N = 2q the sector of w_2q^j is j.
 *               The band: 0.95 and 1.05 times the float tolerance below a boundary, in the sector
 *               above and below it, as glimdd_wgt_cmp counts the argument as on the boundary or not.
 *               The clean: residues within the band set to +0, a value within the band of 1 set to
 *               the index of 1 (from values that the table keeps apart from 1), values past the
 *               band and tiny values left as they are, idempotent.
 *               On exact weights, one session for each q in {1, 2, 4, 8}: values whose octant is known
 *               by construction, among them 1 +- i t, +-t + i and (1 +- t) + i with t = (1 - sqrt2)^41,
 *               whose double image has no correct sign, each times w_8^m: the sector at N = 1, 2, 4
 *               and 8 from the octant; MC5's exponent p = -sector mod q equal to M2's exact
 *               glimdd_wgt_best_exponent(w, 0, 2) / 2 (written apart from the octants, D60); one
 *               normal form per class, in sector 0; the clean the identity. lgm3_r4's 28 exact records
 *               (cells (1, 0, q)): their j is that p, and best_exponent's. In builds with asserts,
 *               forked children: N = 16 on exact weights and an N that does not divide 2q on floats
 *               stop at the assert. And on the absolute rule, which no other session runs, in a child
 *               forked before the process's first weight table, at q = 2, 3 and 8: the band capped at a
 *               quarter sector at tiny moduli, and the absolute floor of the band and of the clean.
 *               Through MakeEdge (step T5; also alone as part ca9t5): the noise test of design 3.5, each base
 *               state in a session of its own, its unit arm and its modulus-2 arm; q = 3 end to end; the corpus
 *               with Sylvan's operation cache at 2^20 and at 2^6 entries, the tiny one sized apart from Sylvan's
 *               node table, the same digests and counts; and, a smoke test, one state at weight tables of 2^14
 *               and 2^20.
 * The note's labels this test covers, by the table of design 7.2: prop:class, exa:prop14-fails,
 * lem:scalars (iii), lem:normal (i) (CA1); lem:normal (iii), def:snf, lem:snf0, rem:snf1 (CA3, CA4);
 * lem:orbit, cor:orbit0, exa:entangled, lem:skipcond, cor:stateprop, lem:classI, prop:deposit (CA2, CA4);
 * thm:canon, rem:makeedge (CA4, CA5); lem:liftequiv, cor:levels (CA5); prop:counts (CA6). CA9's rows check
 * the scalar part of lem:normal (i) as rem:scalar-impl (2) and (3) describe it. CA8 reads M2's lem:split
 * (and lem:conj through limdd_eval) in the cofactors, and CA10 the norm remark of def:skip-semantics.
 * rem:order (CA12): without X no decision reads a node index, so a build is the same at any worker count.
 *
 * The parts of step T0, the plumbing of what the steps after it count and compare (design 8, T0's
 * row). They stay, as the patch of design 7.4 that makes the counter blocks with a plain malloc must
 * fail one of them in Release:
 *   t0counters  at 1 and at 4 workers, two sessions in a row on the same Lace workers, twice, Lace
 *               started anew in between: before any count the counters read 0; after one TOGETHER
 *               task in which every worker counts, they read what was counted; after a session's
 *               quit no worker has a block left. And off Lace, the caller's own block is read and
 *               freed too.
 *   t0lines     at 4 workers, rounds of a session's quit and a first count on every worker, each
 *               worker holding one more plain block of a counter block's size than in the round
 *               before: every worker's block starts on a SYLVAN_SHARING_PAD boundary, and no two
 *               blocks share a line, nor does a block of the same size allocated after them. One
 *               round would prove nothing: a freed block comes straight back, and a plain block of
 *               160 bytes lands on a boundary by luck about one time in four; a round must move
 *               the allocator on, as M2's arena part varies its sizes (D23).
 *   t0floats    sessions on floats, on exact weights and on floats again, in one process: each
 *               float session has the hybrid rule of limdd_gen_session.h in force (design 0.5), and
 *               no inverse entries in the operation cache (design 3.6, lesson 1).
 *   t0digest    the structural digest of limdd_gen_session.h (design 6.5) on nodes made by hand, on
 *               both backends, in a session of one worker and one of 4, made in another order on
 *               other buckets: equal digests, and other digests for another digit, scalar or child,
 *               for a scalar that differs in its imaginary part alone, and for a node that differs
 *               in its var alone.
 *
 * GLIMDD_TEST_WORKERS (1 to 8) is the Lace workers of the parts that name no count (ca9 but for its
 * children, ca1, ca2, ca3, ca4's pool, ca5, ca6, ca7's alphabets, ca8, ca10, t0floats, t0digest's first session; the
 * readings of lgm3_state and lgm3_mk, which read each call's step from one worker's counters, and the
 * children of ca13 and ca14 run one; ca12 names its own counts), and GLIMDD_TEST_PARTS runs the parts it
 * names (design 7's conventions). ca9 comes first in main, as its child on the absolute rule must be forked
 * before the process makes a weight table (D118); the parts of steps T4 to T6 follow it, and ca12 after ca14.
 */

#include <inttypes.h>
#include <math.h>
#include <sched.h>
#include <signal.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>

#if defined(__APPLE__)
#include <dlfcn.h>
#include <mach-o/dyld.h>
#include <mach-o/loader.h>
#endif

#include <lace.h>
#include <sylvan.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_ops.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_limdd_inspect.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_m3_fixtures.h"
#include "limdd_gen_oracle_m3.h"
#include "limdd_gen_session.h"

#define T0_MAX_WORKERS 8

/* What the leaves of a part's TOGETHER task leave for it, each in its own slot, by worker. */
static uintptr_t t0_block[T0_MAX_WORKERS];
static _Atomic(uint32_t) t0_bad;
static lgs_mark_t t0_go, t0_done[T0_MAX_WORKERS];

/* The part's session again on the same workers: its quit, and a new init of the same spec. */
static void
t0_session_again(const lgs_session_t *S)
{
    handoff_all();
    limdd_nodes_quit();
    const limdd_group_spec_t spec = { .k = S->k, .q = S->q, .x = S->x };
    limdd_nodes_init_with(glimdd_group(spec), S->n, S->node_t, S->body_t, S->lim_t, S->stab_t);
    handoff_all();
}

/* The counters as glimdd_stats_read sums them, against makeedge and stab_dead and 0 elsewhere. */
static int
t0_stats_expect(uint64_t makeedge, uint64_t stab_dead, const char *when)
{
    glimdd_stats_t s, want;
    memset(&want, 0, sizeof(want));
    want.makeedge = makeedge;
    want.stab_dead = stab_dead;
    glimdd_stats_read(&s);
    int bad = 0;
#define T0_FIELD(f)                                                                                            \
    if (s.f != want.f) {                                                                                       \
        fprintf(stderr, "t0: %s: counter %s reads %" PRIu64 ", not %" PRIu64 "\n", when, #f, s.f, want.f);   \
        bad = 1;                                                                                               \
    }
    GLIMDD_STATS_FIELDS(T0_FIELD)
#undef T0_FIELD
    test_assert(bad == 0);
    return 0;
}

/* --- t0counters ----------------------------------------------------------------------------------- */

/* Every worker counts makeedge once and stab_dead twice, and the hook's count, which is no step, once. */
VOID_TASK_1(t0_count_task, int, unused)
{
    (void)unused;
    lgs_mark_take(&t0_go);
    const unsigned me = (unsigned)LACE_WORKER_ID;
    GLIMDD_COUNT(makeedge);
    GLIMDD_COUNT(stab_dead);
    GLIMDD_COUNT(stab_dead);
    glimdd_tls_block->gc_hook++;
    if (me < T0_MAX_WORKERS) t0_block[me] = (uintptr_t)glimdd_tls_block;
    if (me < T0_MAX_WORKERS) lgs_mark_give(&t0_done[me]);
}

/* After a session's quit, no worker has a block. */
VOID_TASK_1(t0_cleared_task, int, unused)
{
    (void)unused;
    if (glimdd_tls_block != NULL) atomic_fetch_add(&t0_bad, 1);
}

static int
t0_counters_session(const lgs_session_t *S)
{
    const unsigned w = lace_workers();
    test_assert(w == S->workers && w <= T0_MAX_WORKERS);
    for (int session = 0; session < 2; session++) {
        if (session == 1) {
            t0_session_again(S);
            atomic_store(&t0_bad, 0);
            TOGETHER(t0_cleared_task, 0);
            test_assert(atomic_load(&t0_bad) == 0);
        }
        if (t0_stats_expect(0, 0, session == 0 ? "a session, before any count" : "the next session, before any count")) return 1;
        memset(t0_block, 0, sizeof(t0_block));
        lgs_mark_give(&t0_go);
        TOGETHER(t0_count_task, 0);
        for (unsigned i = 0; i < w; i++) lgs_mark_take(&t0_done[i]);
        if (t0_stats_expect(w, 2 * (uint64_t)w, "after a count on every worker")) return 1;
        for (unsigned i = 0; i < w; i++) test_assert(t0_block[i] != 0);
        /* A read changes nothing. */
        if (t0_stats_expect(w, 2 * (uint64_t)w, "read again")) return 1;
    }
    return 0;
}

static int
t0_counters(void)
{
    static const unsigned workers[] = { 1, 4 };
    for (size_t i = 0; i < sizeof(workers) / sizeof(workers[0]); i++) {
        for (int again = 0; again < 2; again++) {
            lgs_session_t S = lgs_session_of(2, 1, 4, QISQ2_MAP, t0_counters_session);
            S.workers = workers[i];
            if (lgs_session_run(&S)) return 1;
        }
        printf("t0counters: %u worker(s): four sessions, two by two on the same workers, read counters of 0 before"
               " any count and what was counted after one\n", workers[i]);
    }

    /* Off Lace the caller has a block of its own, which the read adds and the quit frees. */
    if (t0_stats_expect(0, 0, "off Lace, before any count")) return 1;
    GLIMDD_COUNT(zero);
    test_assert(glimdd_tls_block != NULL);
    glimdd_stats_t s;
    glimdd_stats_read(&s);
    test_assert(s.zero == 1 && s.makeedge == 0);
    glimdd_canon_session_quit();
    test_assert(glimdd_tls_block == NULL);
    if (t0_stats_expect(0, 0, "off Lace, after the quit")) return 1;
    printf("t0counters: off Lace, the caller's own block read and freed\n");
    return 0;
}

/* --- t0lines -------------------------------------------------------------------------------------- */

#define T0_ROUNDS 8
#define T0_LINE_WORKERS 4

/* The plain blocks each worker holds in a round: those before its first count, and one after it. */
static void *t0_plain[T0_MAX_WORKERS][T0_ROUNDS + 1];

VOID_TASK_1(t0_lines_task, int, held)
{
    lgs_mark_take(&t0_go);
    const unsigned me = (unsigned)LACE_WORKER_ID;
    if (me >= T0_MAX_WORKERS) {
        atomic_fetch_add(&t0_bad, 1);
        return;
    }
    for (int i = 0; i < held; i++) t0_plain[me][i] = malloc(sizeof(glimdd_block_t));
    GLIMDD_COUNT(makeedge);
    t0_block[me] = (uintptr_t)glimdd_tls_block;
    t0_plain[me][held] = malloc(sizeof(glimdd_block_t));
    lgs_mark_give(&t0_done[me]);
}

VOID_TASK_1(t0_lines_free_task, int, held)
{
    lgs_mark_take(&t0_go);
    const unsigned me = (unsigned)LACE_WORKER_ID;
    if (me >= T0_MAX_WORKERS) return;
    for (int i = 0; i <= held; i++) {
        free(t0_plain[me][i]);
        t0_plain[me][i] = NULL;
    }
    lgs_mark_give(&t0_done[me]);
}

/* Whether the bytes [a, a + n) and [b, b + m) touch a common line. */
static bool
t0_share_line(uintptr_t a, size_t n, uintptr_t b, size_t m)
{
    const uintptr_t pad = SYLVAN_SHARING_PAD;
    return !((a + n - 1) / pad < b / pad || (b + m - 1) / pad < a / pad);
}

static int
t0_lines_check(unsigned w, int held, int round)
{
    const size_t size = sizeof(glimdd_block_t);
    for (unsigned a = 0; a < w; a++) {
        test_assert(t0_block[a] != 0);
        if (t0_block[a] % SYLVAN_SHARING_PAD != 0) {
            fprintf(stderr, "t0lines: round %d: worker %u's counter block at %#" PRIxPTR " is not on a line of %d bytes\n", round, a,
                    t0_block[a], (int)SYLVAN_SHARING_PAD);
            return 1;
        }
        for (unsigned b = 0; b < w; b++) {
            if (b != a && t0_share_line(t0_block[a], size, t0_block[b], size)) {
                fprintf(stderr, "t0lines: round %d: the counter blocks of workers %u and %u share a line\n", round, a, b);
                return 1;
            }
            for (int i = 0; i <= held; i++) {
                test_assert(t0_plain[b][i] != NULL);
                if (t0_share_line(t0_block[a], size, (uintptr_t)t0_plain[b][i], size)) {
                    fprintf(stderr, "t0lines: round %d: worker %u's counter block shares a line with a plain block of worker %u (%s)\n", round,
                            a, b, i == held ? "allocated after it" : "allocated before it");
                    return 1;
                }
            }
        }
    }
    return 0;
}

static int
t0_lines_session(const lgs_session_t *S)
{
    const unsigned w = lace_workers();
    test_assert(w == T0_LINE_WORKERS);
    atomic_store(&t0_bad, 0);
    for (int round = 0; round < T0_ROUNDS; round++) {
        if (round > 0) t0_session_again(S);
        memset(t0_block, 0, sizeof(t0_block));
        lgs_mark_give(&t0_go);
        TOGETHER(t0_lines_task, round);
        for (unsigned i = 0; i < w; i++) lgs_mark_take(&t0_done[i]);
        test_assert(atomic_load(&t0_bad) == 0);
        if (t0_lines_check(w, round, round)) return 1;
        lgs_mark_give(&t0_go);
        TOGETHER(t0_lines_free_task, round);
        for (unsigned i = 0; i < w; i++) lgs_mark_take(&t0_done[i]);
    }
    return 0;
}

static int
t0_lines(void)
{
    lgs_session_t S = lgs_session_of(2, 1, 4, QISQ2_MAP, t0_lines_session);
    S.workers = T0_LINE_WORKERS;
    if (lgs_session_run(&S)) return 1;
    printf("t0lines: %d workers, %d rounds of a quit and a first count, 0 to %d plain blocks held before it and one after:"
           " every counter block on a line of %d bytes, none sharing one\n",
           T0_LINE_WORKERS, T0_ROUNDS, T0_ROUNDS - 1, (int)SYLVAN_SHARING_PAD);
    return 0;
}

/* --- t0floats -------------------------------------------------------------------------------------- */

static int
t0_float_session(const lgs_session_t *S)
{
    if (S->backend == COMP_HASHMAP) {
        test_assert(sylvan_get_edge_weight_type() == WGT_COMPLEX_128);
        test_assert(sylvan_edge_weights_merge_is_relative());
        /* Relatively 1e-13 apart: one weight under the hybrid rule at 1e-12, two under the absolute one. */
        test_assert(complex_lookup(1e6, 0.0) == complex_lookup(1e6 * (1.0 + 1e-13), 0.0));
        /* Zero tolerance 0: a tiny value is a weight of its own, where the absolute rule makes it 0. */
        test_assert(complex_lookup(1e-200, 0.0) != EVBDD_ZERO);
        /*
         * No inverse entries in the operation cache on floats (design 3.6, lesson 1): a product cached
         * as a quotient would hand back a value that recomputing does not give, and results would follow
         * the weight table's size. Off on floats unless set; nothing of M3 sets it.
         */
        test_assert(!wgt_get_inverse_caching());
    } else {
        test_assert(sylvan_get_edge_weight_type() == WGT_QISQ2);
    }
    return 0;
}

static int
t0_floats(void)
{
    static const int backend[] = { COMP_HASHMAP, COMP_HASHMAP, QISQ2_MAP, COMP_HASHMAP };
    for (size_t i = 0; i < sizeof(backend) / sizeof(backend[0]); i++) {
        lgs_session_t S = lgs_session_of(2, 1, backend[i] == QISQ2_MAP ? 4 : 3, backend[i], t0_float_session);
        if (lgs_session_run(&S)) return 1;
    }
    printf("t0floats: sessions on floats, floats, exact weights and floats in one process, the hybrid rule in force in each"
           " float session\n");
    return 0;
}

/* --- t0digest --------------------------------------------------------------------------------------- */

/*
 * The structures t0digest makes, each the edge (label, node) of a few hand-made nodes. Each of the last
 * five differs from one before it in one thing alone: a digit, a real scalar or a child (from the node at
 * 0), the imaginary part of a scalar, or the var of a node with the same edges (from the node at 2).
 */
enum { D_T2, D_T1, D_T0, D_TZ, D_ZERO, D_ONE, D_DIGIT, D_SCALAR, D_CHILD, D_IMAG, D_VAR, D_COUNT };

static const char *const d_name[D_COUNT] = {
    "node at 2", "node at 1", "node at 0", "dead-low node at 1", "the zero edge", "the one edge", "another digit",
    "another scalar", "another child", "the node at 2 with -i for i", "the node at 2 made at var 1",
};

typedef struct {
    bool shuffle;                   /* make other nodes first, and these in another order */
    uint64_t digest[D_COUNT];
    LIMDD_TARG t0;                  /* where the node at 0 landed */
} t0_digest_run_t;

static EVBDD_WGT
t0_weight(long re, long im)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) return qisq2_lookup(re, 1, 0, 1, im, 1, 0, 1);
    return complex_lookup((double)re, (double)im);
}

/* The label w D(d) with nd digits on the sets given by their qubits (at most two each). */
static LIMDD_LIM
t0_label(uint32_t nd, const uint8_t (*qubits)[3], const glimdd_dig_t *dig, EVBDD_WGT w)
{
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    uint64_t key[4];
    for (uint32_t i = 0; i < nd; i++) {
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        a.r = qubits[i][0];
        a.a[0] = qubits[i][1];
        a.a[1] = qubits[i][2];
        key[i] = glimdd_set_skey(&a);
    }
    return glimdd_lim_make(&x, nd, key, dig, w);
}

static int
t0_digest_session(const lgs_session_t *S)
{
    t0_digest_run_t *R = (t0_digest_run_t *)S->ctx;
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    if (R->shuffle) {
        /* Other nodes first, so that the nodes below land on other buckets. */
        for (long j = 2; j < 66; j++) (void)limdd_makenode(2, one, limdd_bundle(glimdd_lim_scalar(t0_weight(j, 0)), LIMDD_TERMINAL));
    }
    static const uint8_t s2[1][3] = { { 1, 2, 0 } };                     /* {2} */
    static const uint8_t s12[2][3] = { { 2, 1, 2 }, { 1, 2, 0 } };       /* {1, 2} and {2} */
    static const uint8_t s0[1][3] = { { 1, 0, 0 } };                     /* {0} */
    static const glimdd_dig_t d1[1] = { 1 }, d13[2] = { 1, 3 }, d12[2] = { 1, 2 }, d2[1] = { 2 };
    const LIMDD_LIM L1 = t0_label(1, s2, d1, EVBDD_ONE);
    const LIMDD_LIM L2 = t0_label(2, s12, d13, EVBDD_MIN_ONE);
    const LIMDD_LIM L2d = t0_label(2, s12, d12, EVBDD_MIN_ONE);
    const LIMDD_LIM L2s = t0_label(2, s12, d13, EVBDD_ONE);
    const LIMDD_LIM Lr = t0_label(1, s0, d2, t0_weight(2, 0));
    const LIMDD_LIM Li = glimdd_lim_scalar(t0_weight(0, 1)), Lmi = glimdd_lim_scalar(t0_weight(0, -1));
    LIMDD_TARG t2, t1, tz, t0, tdigit, tscalar, tchild, timag, tvar;
    if (!R->shuffle) {
        t2 = limdd_makenode(2, one, limdd_bundle(Li, LIMDD_TERMINAL));
        t1 = limdd_makenode(1, limdd_bundle(LIMDD_LIM_IDENTITY, t2), limdd_bundle(L1, t2));
        tz = limdd_makenode(1, zero, limdd_bundle(LIMDD_LIM_IDENTITY, t2));
        t0 = limdd_makenode(0, limdd_bundle(LIMDD_LIM_IDENTITY, t1), limdd_bundle(L2, t1));
        tdigit = limdd_makenode(0, limdd_bundle(LIMDD_LIM_IDENTITY, t1), limdd_bundle(L2d, t1));
        tscalar = limdd_makenode(0, limdd_bundle(LIMDD_LIM_IDENTITY, t1), limdd_bundle(L2s, t1));
        tchild = limdd_makenode(0, limdd_bundle(LIMDD_LIM_IDENTITY, t1), limdd_bundle(L2, tz));
        timag = limdd_makenode(2, one, limdd_bundle(Lmi, LIMDD_TERMINAL));
        tvar = limdd_makenode(1, one, limdd_bundle(Li, LIMDD_TERMINAL));
    } else {
        tvar = limdd_makenode(1, one, limdd_bundle(Li, LIMDD_TERMINAL));
        timag = limdd_makenode(2, one, limdd_bundle(Lmi, LIMDD_TERMINAL));
        t2 = limdd_makenode(2, one, limdd_bundle(Li, LIMDD_TERMINAL));
        tz = limdd_makenode(1, zero, limdd_bundle(LIMDD_LIM_IDENTITY, t2));
        t1 = limdd_makenode(1, limdd_bundle(LIMDD_LIM_IDENTITY, t2), limdd_bundle(L1, t2));
        tchild = limdd_makenode(0, limdd_bundle(LIMDD_LIM_IDENTITY, t1), limdd_bundle(L2, tz));
        tscalar = limdd_makenode(0, limdd_bundle(LIMDD_LIM_IDENTITY, t1), limdd_bundle(L2s, t1));
        tdigit = limdd_makenode(0, limdd_bundle(LIMDD_LIM_IDENTITY, t1), limdd_bundle(L2d, t1));
        t0 = limdd_makenode(0, limdd_bundle(LIMDD_LIM_IDENTITY, t1), limdd_bundle(L2, t1));
    }
    /* The two that differ from the node at 2 in one thing: -i on its high edge for i, or its var. */
    test_assert(limdd_node_var(timag) == 2 && limdd_node_low(timag) == limdd_node_low(t2) && timag != t2);
    test_assert(limdd_node_var(tvar) == 1 && limdd_node_low(tvar) == limdd_node_low(t2) && limdd_node_high(tvar) == limdd_node_high(t2));
    R->t0 = t0;
    R->digest[D_T2] = lgs_digest(limdd_bundle(LIMDD_LIM_IDENTITY, t2));
    R->digest[D_T1] = lgs_digest(limdd_bundle(LIMDD_LIM_IDENTITY, t1));
    R->digest[D_T0] = lgs_digest(limdd_bundle(Lr, t0));
    R->digest[D_TZ] = lgs_digest(limdd_bundle(LIMDD_LIM_IDENTITY, tz));
    R->digest[D_ZERO] = lgs_digest(zero);
    R->digest[D_ONE] = lgs_digest(one);
    R->digest[D_DIGIT] = lgs_digest(limdd_bundle(Lr, tdigit));
    R->digest[D_SCALAR] = lgs_digest(limdd_bundle(Lr, tscalar));
    R->digest[D_CHILD] = lgs_digest(limdd_bundle(Lr, tchild));
    R->digest[D_IMAG] = lgs_digest(limdd_bundle(LIMDD_LIM_IDENTITY, timag));
    R->digest[D_VAR] = lgs_digest(limdd_bundle(LIMDD_LIM_IDENTITY, tvar));
    test_assert(R->digest[D_ZERO] == LGS_DIGEST_ZERO);
    return 0;
}

static int
t0_digest(void)
{
    static const int backend[] = { QISQ2_MAP, COMP_HASHMAP };
    for (size_t b = 0; b < sizeof(backend) / sizeof(backend[0]); b++) {
        t0_digest_run_t R[2];
        memset(R, 0, sizeof(R));
        for (int r = 0; r < 2; r++) {
            R[r].shuffle = r == 1;
            lgs_session_t S = lgs_session_of(3, 1, 4, backend[b], t0_digest_session);
            if (r == 1) S.workers = 4;
            S.ctx = &R[r];
            if (lgs_session_run(&S)) return 1;
        }
        test_assert(R[0].t0 != R[1].t0);
        for (int i = 0; i < D_COUNT; i++) {
            if (R[0].digest[i] != R[1].digest[i]) {
                fprintf(stderr, "t0digest: %s: digest %016" PRIx64 " in one session and %016" PRIx64 " in the other\n", d_name[i],
                        R[0].digest[i], R[1].digest[i]);
                return 1;
            }
            for (int j = 0; j < i; j++) {
                if (R[0].digest[i] == R[0].digest[j]) {
                    fprintf(stderr, "t0digest: %s and %s have one digest\n", d_name[i], d_name[j]);
                    return 1;
                }
            }
        }
        printf("t0digest: on %s, %d edges: equal digests in two sessions, made in other orders on other buckets"
               " (the root node at %" PRIu64 " and %" PRIu64 "), and %d distinct ones\n",
               backend[b] == QISQ2_MAP ? "exact weights" : "floats", D_COUNT, R[0].t0, R[1].t0, D_COUNT);
    }
    return 0;
}

/* --- ca9: the sector and the clean of a scalar (design 3.3 to 3.5; step T3) ----------------------- */

#define CA9_TAU 6.283185307179586476925286766559
#define CA9_SHOW 4                       /* failures printed per row; the rest are counted */

/* t = (1 - sqrt2)^41 = CA9_TA + CA9_TB sqrt2, about -2.0e-16: its double image is noise (design 3.4). */
#define CA9_TA 2470433131948081L
#define CA9_TB (-1746860020068409L)

/* One row of the part: its cases and failures, the first CA9_SHOW failures printed. */
typedef struct {
    const char *name;
    uint64_t cases, bad;
} ca9_row_t;

typedef struct {
    ca9_row_t fsector, fform, forder, fband, fclean, xsector, xexp, xform, xrec, xassert;
    ca9_row_t acap, afloor;              /* on the absolute rule, in a child of their own */
    uint32_t nrec;                       /* exact records of lgm3_r4 read */
} ca9_ctx_t;

static void ca9_fail(ca9_row_t *R, const char *fmt, ...) __attribute__((format(printf, 2, 3)));

static void
ca9_fail(ca9_row_t *R, const char *fmt, ...)
{
    if (R->bad++ >= CA9_SHOW) return;
    va_list ap;
    va_start(ap, fmt);
    fprintf(stderr, "ca9: %s: ", R->name);
    vfprintf(stderr, fmt, ap);
    fputc('\n', stderr);
    va_end(ap);
}

static EVBDD_WGT
ca9_polar(double r, double th)
{
    return complex_lookup(r * cos(th), r * sin(th));
}

/* MC5's exponent from the sector: the rotation by w_q^p, p = -sector mod q (design 1.3). */
static uint32_t
ca9_mc5_p(EVBDD_WGT w, uint32_t q)
{
    return (q - glimdd_wgt_sector(w, q) % q) % q;
}

/*
 * The model's boundary cases on floats at q: bases of moduli 1, 2, 0.3 on the boundary arg = 0, of
 * modulus 1 at arguments 0.1 and half a sector, and 3 e^{0.37 i}, each times w_q^j and moved by eps.
 */
static void
ca9_float_cases(ca9_ctx_t *C, uint32_t q)
{
    static const double eps[5] = { 0.0, 1e-13, -1e-13, 3e-11, -3e-11 };
    const double base[6][2] = { { 1.0, 0.0 }, { 2.0, 0.0 }, { 0.3, 0.0 }, { 1.0, 0.1 }, { 1.0, CA9_TAU / (2.0 * q) }, { 3.0, 0.37 } };
    for (int b = 0; b < 6; b++) {
        const double r = base[b][0], arg = base[b][1];
        const EVBDD_WGT bw = ca9_polar(r, arg);
        const complex_t bc = weight_as_complex(bw);
        for (uint32_t j = 0; j < q; j++) {
            for (int e = 0; e < 5; e++) {
                const EVBDD_WGT w = ca9_polar(r, arg + CA9_TAU * (double)j / (double)q + eps[e]);
                const uint32_t s = glimdd_wgt_sector(w, q);
                C->fsector.cases++;
                if (s != j) ca9_fail(&C->fsector, "q = %u, %g e^(%g i) w_q^%u moved by %g: sector %u, not %u", q, r, arg, j, eps[e], s, j);
                const uint32_t p = (q - s % q) % q;
                const EVBDD_WGT nf = glimdd_wgt_clean(wgt_mul(w, glimdd_phase(p)));
                const complex_t c = weight_as_complex(nf);
                C->fform.cases++;
                const double dist = hypot((double)c.r - (double)bc.r, (double)c.i - (double)bc.i);
                if (dist > 1e-9 * fmax(1.0, r))
                    ca9_fail(&C->fform, "q = %u, %g e^(%g i) w_q^%u moved by %g: normal form %.17g%+.17gi, %g from the base", q, r, arg, j,
                             eps[e], (double)c.r, (double)c.i, dist);
                else if (arg == 0.0 && (nf != bw || (double)c.i != 0.0 || signbit((double)c.i)))
                    ca9_fail(&C->fform, "q = %u, %g w_q^%u moved by %g: normal form %.17g%+.17gi, index %" PRIu64 ", not the real base's %" PRIu64,
                             q, r, j, eps[e], (double)c.r, (double)c.i, nf, bw);
                else if (glimdd_wgt_clean(nf) != nf)
                    ca9_fail(&C->fform, "q = %u, %g e^(%g i) w_q^%u moved by %g: the clean is not idempotent", q, r, arg, j, eps[e]);
                C->fsector.cases++;
                if (glimdd_wgt_sector(nf, q) != 0)
                    ca9_fail(&C->fsector, "q = %u, %g e^(%g i) w_q^%u moved by %g: the normal form is in sector %u", q, r, arg, j, eps[e],
                             glimdd_wgt_sector(nf, q));
                /* M2's order (design 3.3): the exponent of best_exponent, and nf below every other rotation. */
                C->forder.cases++;
                const uint32_t best = glimdd_wgt_best_exponent(w, 0, 2);
                if (best != 2 * p)
                    ca9_fail(&C->forder, "q = %u, %g e^(%g i) w_q^%u moved by %g: best_exponent %u, MC5's p %u", q, r, arg, j, eps[e], best, p);
                for (uint32_t i = 1; i < q; i++) {
                    C->forder.cases++;
                    if (glimdd_wgt_cmp(nf, wgt_mul(nf, glimdd_phase(i))) >= 0)
                        ca9_fail(&C->forder, "q = %u, %g e^(%g i) w_q^%u moved by %g: the normal form is not below its rotation by w_q^%u", q, r,
                                 arg, j, eps[e], i);
                }
            }
        }
    }
    /* At N = 2q, which divides 2q: the real bases and half a sector of 2q, times w_2q^j. */
    for (int b = 0; b < 4; b++) {
        const double r = b < 3 ? base[b][0] : 1.0, arg = b < 3 ? 0.0 : CA9_TAU / (4.0 * q);
        for (uint32_t j = 0; j < 2 * q; j++) {
            for (int e = 0; e < 5; e++) {
                const EVBDD_WGT w = ca9_polar(r, arg + CA9_TAU * (double)j / (2.0 * q) + eps[e]);
                const uint32_t s = glimdd_wgt_sector(w, 2 * q);
                C->fsector.cases++;
                if (s != j) ca9_fail(&C->fsector, "N = 2q = %u, %g e^(%g i) w_N^%u moved by %g: sector %u", 2 * q, r, arg, j, eps[e], s);
            }
        }
    }
    C->fsector.cases += 3;
    if (glimdd_wgt_sector(EVBDD_ZERO, q) != 0 || glimdd_wgt_sector(EVBDD_ZERO, 2 * q) != 0 || glimdd_wgt_sector(EVBDD_MIN_ONE, 1) != 0)
        ca9_fail(&C->fsector, "q = %u: the zero weight, or N = 1, is not in sector 0", q);
}

/*
 * The band (design 3.3): at 0.95 and 1.05 times the float tolerance below the boundary 2 pi j / q a
 * value is in sector j and in sector j - 1, as glimdd_wgt_cmp counts the same distance below 2 pi as
 * the argument 0 or not; just above the boundary it is in sector j either way.
 */
static void
ca9_float_band(ca9_ctx_t *C, uint32_t q)
{
    static const double mod[4] = { 0.3, 1.0, 2.0, 3.0 }, frac[2] = { 0.95, 1.05 };
    const double band = limdd_lim_float_tol();
    for (int m = 0; m < 4; m++) {
        for (uint32_t j = 0; j < q; j++) {
            for (int f = 0; f < 2; f++) {
                const double d = frac[f] * band;
                const bool inside = frac[f] < 1.0;
                const EVBDD_WGT below = ca9_polar(mod[m], CA9_TAU * (double)j / (double)q - d);
                const EVBDD_WGT above = ca9_polar(mod[m], CA9_TAU * (double)j / (double)q + d);
                const uint32_t want = inside ? j : (j + q - 1) % q, s = glimdd_wgt_sector(below, q), sa = glimdd_wgt_sector(above, q);
                const int cmp = glimdd_wgt_cmp(ca9_polar(mod[m], -d), complex_lookup(mod[m], 0.0));
                C->fband.cases += 3;
                if (s != want)
                    ca9_fail(&C->fband, "q = %u, modulus %g, %.2f of the band below the boundary w_q^%u: sector %u, not %u", q, mod[m], frac[f],
                             j, s, want);
                if ((cmp == 0) != inside)
                    ca9_fail(&C->fband, "modulus %g, %.2f of the band below arg 0: glimdd_wgt_cmp against the real value says %d", mod[m],
                             frac[f], cmp);
                if (sa != j)
                    ca9_fail(&C->fband, "q = %u, modulus %g, %.2f of the band above the boundary w_q^%u: sector %u, not %u", q, mod[m], frac[f],
                             j, sa, j);
                C->forder.cases += 2;
                const uint32_t b0 = glimdd_wgt_best_exponent(below, 0, 2), b1 = glimdd_wgt_best_exponent(above, 0, 2);
                if (b0 != 2 * ca9_mc5_p(below, q) || b1 != 2 * ca9_mc5_p(above, q))
                    ca9_fail(&C->forder, "q = %u, modulus %g, %.2f of the band around the boundary w_q^%u: best_exponent %u and %u, MC5's p %u and %u",
                             q, mod[m], frac[f], j, b0, b1, ca9_mc5_p(below, q), ca9_mc5_p(above, q));
            }
        }
    }
}

/* The clean's cases (design 3.5): what each becomes, the index of 1 (ONE), of (wre, wim) (TO), or itself (SAME). */
enum { CA9_ONE, CA9_TO, CA9_SAME };

typedef struct {
    double re, im;
    int want;
    double wre, wim;
    bool apart;                          /* the table keeps the value apart from what it becomes */
} ca9_clean_case_t;

static const ca9_clean_case_t ca9_clean_cases[] = {
    { 1.0 + 2e-11, 0.0, CA9_ONE, 1.0, 0.0, true },        /* within the band of 1, past the merge tolerance */
    { 1.0 - 3e-11, 0.0, CA9_ONE, 1.0, 0.0, true },
    { 1.0, 2e-11, CA9_ONE, 1.0, 0.0, true },              /* a residue, and then 1 */
    { 1.0 + 5e-11, 5e-11, CA9_ONE, 1.0, 0.0, true },      /* 7.1e-11 from 1 with its residue, 5e-11 without: step 2 reads step 1's result */
    { 1.0 + 1e-10, 0.0, CA9_SAME, 0.0, 0.0, true },       /* past the band */
    { 1.0, 1e-10, CA9_SAME, 0.0, 0.0, true },
    { 2.0, 6e-11, CA9_TO, 2.0, 0.0, true },               /* a residue of 3e-11 relative */
    { 0.3 * 3e-11, 0.3, CA9_TO, 0.0, 0.3, true },
    { -3.0, 1.5e-10, CA9_TO, -3.0, 0.0, true },
    { -2.0, 2e-10, CA9_SAME, 0.0, 0.0, true },            /* 1e-10 relative: past the band */
    { 1e-200, 0.0, CA9_SAME, 0.0, 0.0, true },            /* a tiny value is a value: no decision by size */
    { 1e-200, 3e-211, CA9_TO, 1e-200, 0.0, true },
    /*
     * -0. The table finds a value with -0 as the equal value with +0 (its hash takes a zero without its
     * sign, and its angle cells wrap at pi), so these only show that the index is the +0 value's; the
     * clean's own -0 clause, as lim_clean's, cannot show through an index on this table.
     */
    { -1.0, -0.0, CA9_TO, -1.0, 0.0, false },
    { -0.0, 2.0, CA9_TO, 0.0, 2.0, false },
    { 0.0, 1.0, CA9_SAME, 0.0, 0.0, true },
    { -1.0, 0.0, CA9_SAME, 0.0, 0.0, true },
};

static void
ca9_float_clean(ca9_ctx_t *C)
{
    const size_t n = sizeof(ca9_clean_cases) / sizeof(ca9_clean_cases[0]);
    const double ftol = limdd_lim_float_tol();
    for (size_t i = 0; i < n; i++) {
        const ca9_clean_case_t *k = &ca9_clean_cases[i];
        /* What it becomes, first, so that a value equal to it within tolerance is found as it. */
        const EVBDD_WGT to = k->want == CA9_ONE ? EVBDD_ONE : k->want == CA9_TO ? complex_lookup(k->wre, k->wim) : EVBDD_ZERO;
        const EVBDD_WGT w = complex_lookup(k->re, k->im);
        const EVBDD_WGT want = k->want == CA9_SAME ? w : to;
        const EVBDD_WGT r = glimdd_wgt_clean(w);
        C->fclean.cases++;
        if (k->apart && (k->want == CA9_SAME ? (k->re != 1.0 || k->im != 0.0) && w == EVBDD_ONE : w == to)) {
            ca9_fail(&C->fclean, "case %zu, %.17g%+.17gi: the table merges it with 1 or with what it should become, so the case shows nothing", i,
                     k->re, k->im);
            continue;
        }
        const complex_t c = weight_as_complex(r);
        if (r != want)
            ca9_fail(&C->fclean, "case %zu, %.17g%+.17gi: cleaned to %.17g%+.17gi (index %" PRIu64 "), not index %" PRIu64, i, k->re, k->im,
                     (double)c.r, (double)c.i, r, want);
        else if (glimdd_wgt_clean(r) != r)
            ca9_fail(&C->fclean, "case %zu, %.17g%+.17gi: the clean is not idempotent", i, k->re, k->im);
        else if (hypot((double)c.r - k->re, (double)c.i - k->im) > 2.0 * ftol * hypot(k->re, k->im))
            ca9_fail(&C->fclean, "case %zu, %.17g%+.17gi: the clean moved it by more than twice the band", i, k->re, k->im);
    }
    const EVBDD_WGT fixed[4] = { EVBDD_ZERO, EVBDD_ONE, EVBDD_MIN_ONE, complex_lookup(0.0, -1.0) };
    for (int i = 0; i < 4; i++) {
        C->fclean.cases++;
        if (glimdd_wgt_clean(fixed[i]) != fixed[i]) ca9_fail(&C->fclean, "the clean moves the weight %" PRIu64, fixed[i]);
    }
}

static int
ca9_float_session(const lgs_session_t *S)
{
    ca9_ctx_t *C = (ca9_ctx_t *)S->ctx;
    /* The session's rule, the hybrid one at 1e-12: a band of 64 times that, with no absolute floor (design 3.5). */
    test_assert(sylvan_get_edge_weight_type() == WGT_COMPLEX_128);
    test_assert(limdd_lim_float_tol_abs() == 0.0);
    test_assert(fabs(limdd_lim_float_tol() - 6.4e-11) <= 1e-20);
    ca9_float_cases(C, S->q);
    ca9_float_band(C, S->q);
    ca9_float_clean(C);
    return 0;
}

/* Exact values by their rationals, (a + b sqrt2) + i (c + d sqrt2), and the octant each lies in, known by construction. */
typedef struct {
    long a, ad, b, bd, c, cd, d, dd;
    uint32_t octant;
    const char *name;
} ca9_exact_t;

static const ca9_exact_t ca9_exact[] = {
    { 1, 1, 0, 1, 0, 1, 0, 1, 0, "1" },
    { 2, 1, 0, 1, 0, 1, 0, 1, 0, "2" },
    { 0, 1, 1, 6, 0, 1, 1, 6, 1, "w_8 / 3" },                                   /* arg pi/4 exactly */
    { 3, 1, 0, 1, 1, 1, 0, 1, 0, "3 + i" },
    { 1, 1, 1, 1, 1, 7, -1, 9, 7, "(1 + sqrt2) + i (1/7 - sqrt2/9)" },          /* im = -0.0143 */
    { 1, 1, 0, 1, CA9_TA, 1, CA9_TB, 1, 7, "1 + i t" },                         /* t < 0: just below 2 pi */
    { 1, 1, 0, 1, -CA9_TA, 1, -CA9_TB, 1, 0, "1 - i t" },                       /* just above 0 */
    { CA9_TA, 1, CA9_TB, 1, 1, 1, 0, 1, 2, "t + i" },                           /* just above pi/2 */
    { -CA9_TA, 1, -CA9_TB, 1, 1, 1, 0, 1, 1, "-t + i" },                        /* just below pi/2 */
    { 1 + CA9_TA, 1, CA9_TB, 1, 1, 1, 0, 1, 1, "(1 + t) + i" },                 /* just above pi/4 */
    { 1 - CA9_TA, 1, -CA9_TB, 1, 1, 1, 0, 1, 0, "(1 - t) + i" },                /* just below pi/4 */
};

static int
ca9_exact_session(const lgs_session_t *S)
{
    ca9_ctx_t *C = (ca9_ctx_t *)S->ctx;
    const uint32_t q = S->q;
    test_assert(sylvan_get_edge_weight_type() == WGT_QISQ2);
    test_assert(limdd_lim_float_tol() == 0.0);
    /* t by 41 products of 1 - sqrt2, and its sign: t (1 + sqrt2)^41 = (-1)^41, and (1 + sqrt2)^41 > 0. */
    const EVBDD_WGT f = qisq2_lookup(1, 1, -1, 1, 0, 1, 0, 1), g = qisq2_lookup(1, 1, 1, 1, 0, 1, 0, 1);
    EVBDD_WGT t = f, u = g;
    for (int i = 1; i < 41; i++) {
        t = wgt_mul(t, f);
        u = wgt_mul(u, g);
    }
    test_assert(t == qisq2_lookup(CA9_TA, 1, CA9_TB, 1, 0, 1, 0, 1));
    test_assert(wgt_mul(t, u) == qisq2_lookup(-1, 1, 0, 1, 0, 1, 0, 1));

    const EVBDD_WGT w8 = qisq2_lookup(0, 1, 1, 2, 0, 1, 1, 2);                 /* w_8 = (1 + i) sqrt2 / 2 */
    const size_t nb = sizeof(ca9_exact) / sizeof(ca9_exact[0]);
    for (size_t b = 0; b < nb; b++) {
        const ca9_exact_t *x = &ca9_exact[b];
        const EVBDD_WGT base = qisq2_lookup(x->a, (unsigned long)x->ad, x->b, (unsigned long)x->bd, x->c, (unsigned long)x->cd, x->d,
                                            (unsigned long)x->dd);
        EVBDD_WGT w = base;
        for (uint32_t m = 0; m < 8; m++, w = wgt_mul(w, w8)) {
            const uint32_t o = (x->octant + m) % 8;
            for (uint32_t N = 1; N <= 8; N *= 2) {
                C->xsector.cases++;
                const uint32_t s = glimdd_wgt_sector(w, N);
                if (s != o / (8 / N)) ca9_fail(&C->xsector, "q = %u, (%s) w_8^%u: sector %u at N = %u, not %u", q, x->name, m, s, N, o / (8 / N));
            }
            const uint32_t p = ca9_mc5_p(w, q), best = glimdd_wgt_best_exponent(w, 0, 2);
            C->xexp.cases++;
            if (best != 2 * p) ca9_fail(&C->xexp, "q = %u, (%s) w_8^%u: best_exponent %u, MC5's p %u", q, x->name, m, best, p);
            C->xsector.cases++;
            const EVBDD_WGT rot = wgt_mul(w, glimdd_phase(p));
            if (glimdd_wgt_sector(rot, q) != 0 || glimdd_wgt_sector(rot, 8) >= 8 / q)
                ca9_fail(&C->xsector, "q = %u, (%s) w_8^%u rotated by w_q^%u: octant %u, not below %u", q, x->name, m, p, glimdd_wgt_sector(rot, 8),
                         8 / q);
            C->xform.cases++;
            if (glimdd_wgt_clean(w) != w) ca9_fail(&C->xform, "q = %u, (%s) w_8^%u: the clean moves an exact weight", q, x->name, m);
        }
        /* One normal form per class (lem:normal (i)): base w_q^i, rotated by MC5's p, is one weight for every i. */
        EVBDD_WGT first = EVBDD_ZERO;
        for (uint32_t i = 0; i < q; i++) {
            const EVBDD_WGT v = wgt_mul(base, glimdd_phase(i));
            const EVBDD_WGT nf = wgt_mul(v, glimdd_phase(ca9_mc5_p(v, q)));
            if (i == 0) first = nf;
            C->xform.cases++;
            if (nf != first) ca9_fail(&C->xform, "q = %u, (%s) w_q^%u: normal form %" PRIu64 ", not %" PRIu64 " as at w_q^0", q, x->name, i, nf, first);
        }
    }
    for (uint32_t N = 1; N <= 8; N *= 2) {
        C->xsector.cases++;
        if (glimdd_wgt_sector(EVBDD_ZERO, N) != 0) ca9_fail(&C->xsector, "the zero weight is not in sector 0 at N = %u", N);
    }

    /* lgm3_r4's exact records of this q: their j is MC5's p (design 7.6), and best_exponent's. */
    for (uint32_t ci = 0; ci < LGM3_N_CELL; ci++) {
        const lgm3_cell_t *cell = &lgm3_cell[ci];
        if (cell->q != q) continue;
        for (uint32_t ri = cell->r4; ri < (uint32_t)cell->r4 + cell->nr4; ri++) {
            const lgm3_r4_t *rec = &lgm3_r4[ri];
            if (!rec->exact) continue;
            const lgm3_w_t *x = &lgm3_w[rec->w];
            test_assert(cell->n == 1 && cell->k == 0 && x->t == 0 && x->den > 0);
            const unsigned long den = (unsigned long)x->den;
            const EVBDD_WGT lam = qisq2_lookup((long)x->a, den, (long)x->b, den, (long)x->c, den, (long)x->d, den);
            const uint32_t p = ca9_mc5_p(lam, q), best = glimdd_wgt_best_exponent(lam, 0, 2);
            C->xrec.cases++;
            C->nrec++;
            if (p != rec->j) ca9_fail(&C->xrec, "cell (1, 0, %u), record %u: MC5's p %u, the record's j %u", q, ri, p, (unsigned)rec->j);
            C->xexp.cases++;
            if (best != 2 * (uint32_t)rec->j)
                ca9_fail(&C->xexp, "cell (1, 0, %u), record %u: best_exponent %u, the record's j %u", q, ri, best, (unsigned)rec->j);
            C->xrec.cases++;
            if (glimdd_wgt_sector(wgt_mul(lam, glimdd_phase(p)), q) != 0)
                ca9_fail(&C->xrec, "cell (1, 0, %u), record %u: the rotated scalar is not in sector 0", q, ri);
        }
    }
    return 0;
}

#ifndef NDEBUG
/* The children of the assert rows, as M2's arena children: an abort leaves by exit status 3. */
static void
ca9_on_abort(int sig)
{
    (void)sig;
    _exit(3);
}

static int
ca9_assert_session(const lgs_session_t *S)
{
    signal(SIGABRT, ca9_on_abort);
    if (S->backend == QISQ2_MAP) (void)glimdd_wgt_sector(qisq2_lookup(0, 1, 0, 1, 1, 1, 0, 1), 16);
    else (void)glimdd_wgt_sector(complex_lookup(0.0, 1.0), 3);
    return 0;
}

static void
ca9_assert_child(const void *arg)
{
    const int backend = *(const int *)arg;
    lgs_session_t S = lgs_session_of(1, 0, backend == QISQ2_MAP ? 8 : 2, backend, ca9_assert_session);
    S.workers = 1;
    _exit(lgs_session_run(&S) == 0 ? 0 : 2);
}
#endif

/*
 * CA9 on the absolute rule (design 3.3, 3.6). lgs_main_init gives the process the hybrid rule, under which
 * the float tolerance has no absolute floor and the band ftol / |w| never comes near a sector, so these rows
 * run in a child that takes Sylvan's absolute rule at its default tolerance 1e-14 instead, forked before
 * this process's first weight table, since the rule can be chosen only then (D49; M2's label test does the
 * same the other way round, D57). There ftol = ftol_abs = 64 x 1e-14, and:
 *   the cap: at a modulus where the band ftol_abs / |w| is 0.4 u, u = 2 pi / N, more than the cap u / 4 of
 *            3.3, an argument (j + d) u is in sector j for d in [-1/4, 3/4) and in the sector beside it
 *            outside: read at d = -0.30, -0.20, 0, 0.50, 0.70 and 0.80, where the band uncapped would put
 *            d = -0.30 in sector j and d = 0.70 in sector j + 1;
 *   the floor: at modulus 0.01 the band is ftol_abs / |w|, 100 times the relative one: 0.95 and 1.05 of it
 *            below a boundary are in the sector above and below it; and a residue of 3e-13 in either
 *            component, within ftol_abs, is set to 0 by the clean, one of 1e-12 left.
 * Sessions on floats at q = 2, 3 and 8, N = q and 2q; each value is checked to be the table's own, not
 * merged with another.
 */
static void
ca9_absolute_cap(ca9_ctx_t *C, uint32_t q, uint32_t N)
{
    static const double d[6] = { -0.30, -0.20, 0.0, 0.50, 0.70, 0.80 };
    static const int beside[6] = { -1, 0, 0, 0, 0, 1 };
    const double u = CA9_TAU / (double)N, r = limdd_lim_float_tol_abs() / (0.4 * u);
    for (uint32_t j = 0; j < N; j++) {
        for (int c = 0; c < 6; c++) {
            const double th = u * ((double)j + d[c]);
            const EVBDD_WGT w = ca9_polar(r, th);
            const complex_t z = weight_as_complex(w);
            const uint32_t want = (uint32_t)(((int)j + beside[c] + (int)N) % (int)N), s = glimdd_wgt_sector(w, N);
            C->acap.cases++;
            if (hypot((double)z.r - r * cos(th), (double)z.i - r * sin(th)) > 1e-9 * r)
                ca9_fail(&C->acap, "q = %u, N = %u: %g e^(%g i) was merged with another value", q, N, r, th);
            else if (s != want)
                ca9_fail(&C->acap, "q = %u, N = %u, modulus %g, argument (%u %+.2f) 2 pi / N: sector %u, not %u", q, N, r, j, d[c], s, want);
        }
    }
}

static void
ca9_absolute_floor(ca9_ctx_t *C, uint32_t q, uint32_t N)
{
    static const double frac[2] = { 0.95, 1.05 };
    const double r = 0.01, band = limdd_lim_float_tol_abs() / r, u = CA9_TAU / (double)N;
    for (uint32_t j = 0; j < N; j++) {
        for (int f = 0; f < 2; f++) {
            const double th = u * (double)j - frac[f] * band;
            const EVBDD_WGT w = ca9_polar(r, th);
            const complex_t z = weight_as_complex(w);
            const uint32_t want = f == 0 ? j : (j + N - 1) % N, s = glimdd_wgt_sector(w, N);
            C->afloor.cases++;
            if (hypot((double)z.r - r * cos(th), (double)z.i - r * sin(th)) > 1e-3 * r * band)
                ca9_fail(&C->afloor, "q = %u, N = %u: %g e^(%g i) was merged with another value", q, N, r, th);
            else if (s != want)
                ca9_fail(&C->afloor, "q = %u, N = %u, modulus %g, %.2f of the band below the boundary 2 pi %u / N: sector %u, not %u", q,
                         N, r, frac[f], j, s, want);
        }
    }
}

static void
ca9_absolute_clean(ca9_ctx_t *C)
{
    /* The value each becomes first, so that the clean finds it. */
    static const double v[4][4] = { { 0.01, 3e-13, 0.01, 0.0 }, { 3e-13, -0.01, 0.0, -0.01 }, { 0.01, 1e-12, 0.01, 1e-12 },
                                    { -1e-12, 0.01, -1e-12, 0.01 } };
    for (int i = 0; i < 4; i++) {
        const EVBDD_WGT to = complex_lookup(v[i][2], v[i][3]), w = complex_lookup(v[i][0], v[i][1]);
        C->afloor.cases++;
        if (i < 2 && w == to) {
            ca9_fail(&C->afloor, "the clean's case %d is merged with what it should become", i);
            continue;
        }
        const EVBDD_WGT c = glimdd_wgt_clean(w);
        if (c != to) ca9_fail(&C->afloor, "the clean's case %d, %g%+gi: index %" PRIu64 ", not %" PRIu64, i, v[i][0], v[i][1], c, to);
    }
}

static int
ca9_absolute_session(const lgs_session_t *S)
{
    ca9_ctx_t *C = (ca9_ctx_t *)S->ctx;
    /* The absolute rule at 1e-14: the tolerance of the canonical form, and its floor, are 64 times that. */
    test_assert(sylvan_get_edge_weight_type() == WGT_COMPLEX_128 && !sylvan_edge_weights_merge_is_relative());
    test_assert(fabs(limdd_lim_float_tol_abs() - 6.4e-13) <= 1e-25 && limdd_lim_float_tol() == limdd_lim_float_tol_abs());
    for (uint32_t N = S->q; N <= 2 * S->q; N += S->q) {
        ca9_absolute_cap(C, S->q, N);
        ca9_absolute_floor(C, S->q, N);
    }
    ca9_absolute_clean(C);
    return 0;
}

static int ca9_print(const ca9_row_t *R, const char *what);

static void
ca9_absolute_child(const void *arg)
{
    (void)arg;
    sylvan_edge_weights_set_hybrid_tolerance(-1.0, 0.0);
    ca9_ctx_t C;
    memset(&C, 0, sizeof(C));
    C.acap.name = "the cap of the band on the absolute rule";
    C.afloor.name = "the floor on the absolute rule";
    static const uint32_t q[3] = { 2, 3, 8 };
    for (int i = 0; i < 3; i++) {
        lgs_session_t S = lgs_session_of(1, 0, q[i], COMP_HASHMAP, ca9_absolute_session);
        S.workers = 1;
        S.ctx = &C;
        if (lgs_session_run(&S) != 0) _exit(2);
    }
    int bad = ca9_print(&C.acap, "a forked child at q = 2, 3 and 8, N = q and 2q: sector j on [(j - 1/4) 2 pi / N, (j + 3/4) 2 pi / N)");
    bad |= ca9_print(&C.afloor, "the band at modulus 0.01 is ftol_abs / |w|, in the sector and in the clean");
    fflush(stdout);
    _exit(bad ? 1 : 0);
}

static char ca9_child_said[4096];

/*
 * body(arg) in a forked child with its stderr piped here: it must exit with status, saying text; what names the
 * part and the case in the message. Parts ca9 and ca13 fork through it.
 */
static int
ca9_fork(void (*body)(const void *), const void *arg, int status, const char *text, const char *what)
{
    int fd[2];
    test_assert(pipe(fd) == 0);
    fflush(stdout);
    fflush(stderr);
    const pid_t pid = fork();
    test_assert(pid >= 0);
    if (pid == 0) {
        close(fd[0]);
        if (dup2(fd[1], 2) < 0) _exit(2);
        body(arg);
        _exit(0);
    }
    close(fd[1]);
    size_t len = 0;
    char rest[256];
    for (;;) {
        /* What does not fit is read and dropped, so that the child never blocks on a full pipe. */
        const size_t room = sizeof(ca9_child_said) - 1 - len;
        const ssize_t r = room > 0 ? read(fd[0], ca9_child_said + len, room) : read(fd[0], rest, sizeof(rest));
        if (r <= 0) break;
        if (room > 0) len += (size_t)r;
    }
    ca9_child_said[len] = '\0';
    close(fd[0]);
    int st = 0;
    test_assert(waitpid(pid, &st, 0) == pid);
    if (!WIFEXITED(st) || WEXITSTATUS(st) != status || strstr(ca9_child_said, text) == NULL) {
        fprintf(stderr, "%s: wanted exit status %d saying \"%s\"; wait status %d, it said:\n%s\n", what, status, text, st, ca9_child_said);
        return 1;
    }
    return 0;
}

static int
ca9_print(const ca9_row_t *R, const char *what)
{
    printf("ca9: %s: %" PRIu64 " cases, %" PRIu64 " failed; %s\n", R->name, R->cases, R->bad, what);
    return R->bad != 0;
}

static int
ca9(void)
{
    ca9_ctx_t C;
    memset(&C, 0, sizeof(C));
    C.fsector.name = "sector on floats";
    C.fform.name = "normal form on floats";
    C.forder.name = "M2's order on floats";
    C.fband.name = "the band";
    C.fclean.name = "the clean";
    C.xsector.name = "sector on exact weights";
    C.xexp.name = "MC5's exponent against best_exponent on exact weights";
    C.xform.name = "normal form on exact weights";
    C.xrec.name = "lgm3_r4's exact records";
    C.xassert.name = "asserts";

    /*
     * The rows on the absolute rule first, in a child forked while this process has made no weight table
     * yet (sylvan_edge_weights_free leaves wgt_storage set, so after a session the child could not choose
     * the rule): ca9 is the first part of main, and a part placed before it would stop here.
     */
    test_assert(wgt_storage == NULL);
    const int absolute_bad = ca9_fork(ca9_absolute_child, NULL, 0, "", "ca9: the rows on the absolute rule");

    static const uint32_t fq[] = { 2, 3, 4, 8, 16 }, xq[] = { 1, 2, 4, 8 };
    for (size_t i = 0; i < sizeof(fq) / sizeof(fq[0]); i++) {
        lgs_session_t S = lgs_session_of(1, 0, fq[i], COMP_HASHMAP, ca9_float_session);
        S.ctx = &C;
        if (lgs_session_run(&S)) return 1;
    }
    for (size_t i = 0; i < sizeof(xq) / sizeof(xq[0]); i++) {
        lgs_session_t S = lgs_session_of(1, 0, xq[i], QISQ2_MAP, ca9_exact_session);
        S.ctx = &C;
        if (lgs_session_run(&S)) return 1;
    }
#ifndef NDEBUG
    static const int backend[2] = { QISQ2_MAP, COMP_HASHMAP };
    C.xassert.cases = 2;
    if (ca9_fork(ca9_assert_child, &backend[0], 3, "8 % N == 0", "ca9: N = 16 on exact weights")) C.xassert.bad++;
    if (ca9_fork(ca9_assert_child, &backend[1], 3, "glimdd_session.q) % N == 0", "ca9: N = 3 on floats at q = 2")) C.xassert.bad++;
#endif

    int bad = 0;
    bad |= ca9_print(&C.fsector, "sessions at q = 2, 3, 4, 8 and 16, N = q and 2q, on and around the boundaries, and the normal forms in sector 0");
    bad |= ca9_print(&C.fform, "one normal form per class, within 1e-9 of the base, the base's own index and exactly real on arg = 0");
    bad |= ca9_print(&C.forder, "MC5's p = best_exponent(w, 0, 2) / 2, and the normal form below its other rotations by glimdd_wgt_cmp");
    bad |= ca9_print(&C.fband, "0.95 and 1.05 of the band below a boundary in the sector above and below it, as glimdd_wgt_cmp decides");
    bad |= ca9_print(&C.fclean, "residues to +0, the band of 1 to the index of 1, values past the band and tiny ones left");
    bad |= ca9_print(&C.xsector, "q in {1, 2, 4, 8}, octants known by construction, t = (1 - sqrt2)^41 among them, at N = 1, 2, 4, 8");
    bad |= ca9_print(&C.xexp, "MC5's p = M2's exact best_exponent(w, 0, 2) / 2 on every value and record");
    bad |= ca9_print(&C.xform, "one normal form per class, and the clean the identity");
    printf("ca9: %s: %" PRIu64 " cases on %u records, %" PRIu64 " failed; the record's j is MC5's p = -sector mod q\n", C.xrec.name, C.xrec.cases,
           C.nrec, C.xrec.bad);
    bad |= C.xrec.bad != 0;
    bad |= absolute_bad;
#ifndef NDEBUG
    bad |= ca9_print(&C.xassert, "forked children: N = 16 on exact weights and N = 3 on floats at q = 2 stop at the assert");
#else
    printf("ca9: asserts: not run, as this build has none (NDEBUG)\n");
#endif
    test_assert(C.nrec == 28);
    test_assert(bad == 0);
    return 0;
}

/* --- Step T4: R4 at a node and the root edge, what the parts share --------------------------------- */

#define CA_SHOW 4                        /* failures printed per row; the rest are counted */
#define CA_MAX_NODES 128                 /* the most nodes of one cell of the fixtures (85) */
#define CA_MAX_KIDS 256                  /* every support on at most 3 qubits */

/* One row of a part of step T4: its cases and failures, the first CA_SHOW failures printed. */
typedef struct {
    const char *part, *name;
    uint64_t cases, bad;
} ca_row_t;

static bool ca_fail(ca_row_t *R, const char *fmt, ...) __attribute__((format(printf, 2, 3)));

/* Counts a failure and prints the first CA_SHOW; true if it printed, so that the caller may add detail. */
static bool
ca_fail(ca_row_t *R, const char *fmt, ...)
{
    if (R->bad++ >= CA_SHOW) return false;
    va_list ap;
    va_start(ap, fmt);
    fprintf(stderr, "%s: %s: ", R->part, R->name);
    vfprintf(stderr, fmt, ap);
    fputc('\n', stderr);
    va_end(ap);
    return true;
}

/* Prints a row; 1 if it failed or ran no case, as a row that checks nothing must not pass. */
static int
ca_print(const ca_row_t *R, const char *what)
{
    printf("%s: %s: %" PRIu64 " cases, %" PRIu64 " failed; %s\n", R->part, R->name, R->cases, R->bad, what);
    return R->bad != 0 || R->cases == 0;
}

static uint64_t
ca_rng(uint64_t *s)
{
    uint64_t z = (*s += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

/* GLIMDD_TEST_SCALE=full: every pair of children and every brute-force class in CA1, more labels in CA3 (design 7). */
static bool
ca_full_scale(void)
{
    const char *s = getenv("GLIMDD_TEST_SCALE");
    return s != NULL && strcmp(s, "full") == 0;
}

/* The oracle's group of the qubits level .. n - 1 of a session: its qubit i is the session's qubit level + i. */
static void
ca_group(const lgs_session_t *S, uint32_t level, lgo_group_t *G)
{
    lgo_group_init(G, (int)(S->n - level), (int)S->k, (int)S->q, false);
}

/*
 * The library's columns at a level against the oracle's sets of G: both number the sets by order (15), so
 * column c holds the oracle's set c. The conversions below rely on it, and check it.
 */
static int
ca_columns(const lgs_session_t *S, uint32_t level, const lgo_group_t *G)
{
    const uint32_t M = glimdd_level_M(level);
    test_assert((int)M == G->M);
    for (uint32_t c = 0; c < M; c++) {
        glimdd_set_t a;
        glimdd_col_set(level, c, &a);
        uint32_t mask = 0;
        for (uint32_t i = 0; i < a.r; i++) {
            test_assert(a.a[i] >= level && a.a[i] < S->n);
            mask |= lgo_qubit_bit(G->m, (int)(a.a[i] - level));
        }
        test_assert(G->pos[mask] == (int)c);
    }
    return 0;
}

/* The value of the fixtures' weight wi: (a + b sqrt 2 + i (c + d sqrt 2)) / den, times w_3^t. */
static lgo_cx
ca_wvalue(uint16_t wi)
{
    const lgm3_w_t *w = &lgm3_w[wi];
    const double r2 = sqrt(2.0), den = (double)w->den;
    const lgo_cx z = lgo_c(((double)w->a + (double)w->b * r2) / den, ((double)w->c + (double)w->d * r2) / den);
    return lgo_cmul(z, lgo_omega(3, (long)w->t));
}

/* The fixtures' weight wi in the session's table: exact where q divides 8, where t is 0, else a float. */
static EVBDD_WGT
ca_weight(uint16_t wi)
{
    const lgm3_w_t *w = &lgm3_w[wi];
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        const unsigned long den = (unsigned long)w->den;
        return qisq2_lookup((long)w->a, den, (long)w->b, den, (long)w->c, den, (long)w->d, den);
    }
    const lgo_cx z = ca_wvalue(wi);
    return complex_lookup(z.re, z.im);
}

/* The label w D(d) read at level, digit j of d on the oracle's set j of G(n - level, k, q); zero digits left out. */
static LIMDD_LIM
ca_label(const lgs_session_t *S, uint32_t level, const uint8_t *d, EVBDD_WGT w)
{
    lgo_group_t G;
    ca_group(S, level, &G);
    const int m = G.m;
    uint64_t key[LGO_MAX_SETS];
    glimdd_dig_t dig[LGO_MAX_SETS];
    uint32_t nd = 0;
    for (int j = 0; j < G.M; j++) {
        if (d[j] == 0) continue;
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        for (int i = 0; i < m; i++)
            if ((G.mask[j] & lgo_qubit_bit(m, i)) != 0) a.a[a.r++] = (uint8_t)(level + (uint32_t)i);
        key[nd] = glimdd_set_skey(&a);
        dig[nd] = (glimdd_dig_t)d[j];
        nd++;
    }
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    return glimdd_lim_make(&x, nd, key, dig, w);
}

/* The oracle's form of the label l read at level: its digits by the oracle's sets, and its scalar's value. */
static int
ca_oracle(const lgs_session_t *S, LIMDD_LIM l, uint32_t level, lgo_lim_t *out)
{
    lgo_group_t G;
    ca_group(S, level, &G);
    if (ca_columns(S, level, &G)) return 1;
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    const glimdd_frame_t f = glimdd_scratch_open();
    EVBDD_WGT lam;
    const glimdd_xel_t e = xel_from_lim(l, level, &lam);
    const bool no_x = glimdd_xmask_is_zero(&e.x);
    for (uint32_t c = 0; c < glimdd_level_M(level); c++) d[c] = (uint8_t)e.d[c];
    glimdd_scratch_close(f);
    test_assert(no_x);
    const complex_t z = weight_as_complex(lam);
    *out = lgo_lim_make(&G, 0, d, lgo_c((double)z.r, (double)z.i));
    return 0;
}

/* The scalars of random labels: 1, -1, i, w_8, 2, 1/2, 1 + i, sqrt 2 and 3 - 4i, (a/ad + b/bd sqrt 2) + i (c/cd + d/dd sqrt 2). */
typedef struct {
    long a, ad, b, bd, c, cd, d, dd;
} ca_value_t;

static const ca_value_t ca_alphabet[] = {
    { 1, 1, 0, 1, 0, 1, 0, 1 }, { -1, 1, 0, 1, 0, 1, 0, 1 }, { 0, 1, 0, 1, 1, 1, 0, 1 }, { 0, 1, 1, 2, 0, 1, 1, 2 },
    { 2, 1, 0, 1, 0, 1, 0, 1 }, { 1, 2, 0, 1, 0, 1, 0, 1 }, { 1, 1, 0, 1, 1, 1, 0, 1 }, { 0, 1, 1, 1, 0, 1, 0, 1 },
    { 3, 1, 0, 1, -4, 1, 0, 1 },
};

#define CA_NALPHA (sizeof(ca_alphabet) / sizeof(ca_alphabet[0]))

/* A value of the alphabet in the session's table, exact on qisq2. */
static EVBDD_WGT
ca_value(const ca_value_t *v)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2)
        return qisq2_lookup(v->a, (unsigned long)v->ad, v->b, (unsigned long)v->bd, v->c, (unsigned long)v->cd, v->d, (unsigned long)v->dd);
    const double r2 = sqrt(2.0);
    return complex_lookup((double)v->a / (double)v->ad + (double)v->b / (double)v->bd * r2,
                          (double)v->c / (double)v->cd + (double)v->d / (double)v->dd * r2);
}

/* A random scalar: a value of the alphabet times a random w_q^r. */
static EVBDD_WGT
ca_scalar(const lgs_session_t *S, uint64_t *seed)
{
    const ca_value_t *v = &ca_alphabet[ca_rng(seed) % CA_NALPHA];
    const uint32_t r = (uint32_t)(ca_rng(seed) % S->q);
    return wgt_mul(ca_value(v), glimdd_phase(r));
}

/* A random label read at level: with digits, a random one in Z_q on every set, else none; a random scalar. */
static LIMDD_LIM
ca_random_label(const lgs_session_t *S, uint32_t level, uint64_t *seed, bool digits)
{
    lgo_group_t G;
    ca_group(S, level, &G);
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    for (int j = 0; digits && j < G.M; j++) d[j] = (uint8_t)(ca_rng(seed) % S->q);
    return ca_label(S, level, d, ca_scalar(S, seed));
}

/*
 * The edge read at level of the Boolean state whose truth table is f on the qubits level .. n - 1 (bit y of
 * f for the basis state y of the oracle's order, qubit level its most significant bit), made by hand: every
 * label I, a level skipped where both halves agree, as |+> there, and each node made with the flag word of
 * glimdd_tflags. Every edge of a Boolean state has the label I in its canonical form (the note's cor:bool),
 * and two Boolean states with different supports are inequivalent, so these are the canonical nodes.
 */
static LIMDD
ca_bool_edge(const lgs_session_t *S, uint32_t level, uint64_t f)
{
    if (f == 0) return limdd_zero_edge();
    if (level == S->n) return limdd_one_edge();
    const uint32_t half = UINT32_C(1) << (S->n - level - 1);
    const uint64_t mask = half >= 64 ? ~UINT64_C(0) : (UINT64_C(1) << half) - 1;
    const uint64_t f0 = f & mask, f1 = (f >> half) & mask;
    if (f0 == f1) return ca_bool_edge(S, level + 1, f0);
    const LIMDD lo = ca_bool_edge(S, level + 1, f0), hi = ca_bool_edge(S, level + 1, f1);
    const LIMDD_TARG t = limdd_makenode_flags(level, lo, hi, glimdd_tflags(level, lo, hi));
    return limdd_bundle(LIMDD_LIM_IDENTITY, t);
}

/* The dense vector, on m qubits, of the truth table f on its last qubits, |+> on those above them. */
static void
ca_bool_dense(uint64_t f, uint32_t mf, uint32_t m, lgo_cx *v)
{
    for (uint64_t y = 0; y < (UINT64_C(1) << m); y++) v[y] = lgo_c((double)((f >> (y & ((UINT64_C(1) << mf) - 1))) & 1), 0.0);
}

/* Whether the store h read at level has a row whose pivot entry is not 1, a divisor of q above 1. */
static bool
ca_nonunit_pivot(uint64_t h, uint32_t level)
{
    const uint32_t nc = glimdd_level_M(level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(nc, nc);
    glimdd_stab_load_primal(h, level, GLIMDD_CMAP_FULL, &L);
    bool non = false;
    for (uint32_t i = 0; i < L.nrows; i++) non |= glimdd_mat_row(&L, i)[L.piv[i]] != 1;
    glimdd_scratch_close(f);
    return non;
}

/* A cell of the fixtures with its nodes made by hand in list order, and the state of each, as test_limdd_gen_stab makes them. */
typedef struct {
    uint32_t n, k, q, nnode;
    const lgm3_node_t *rec;                 /* lgm3_node + the cell's first node */
    LIMDD_TARG t[CA_MAX_NODES];
    lgo_cx v[CA_MAX_NODES][LGO_MAX_DIM];    /* on the n - var qubits of the node, in the oracle's order */
} ca_cell_t;

/* The library's target of the fixtures' target r of the cell, and its level. */
static int
ca_cell_target(const ca_cell_t *C, int16_t r, LIMDD_TARG *t, uint32_t *level)
{
    if (r == LGM3_LEAF) {
        *t = LIMDD_TERMINAL;
        *level = C->n;
        return 0;
    }
    test_assert(r >= 0 && (uint32_t)r < C->nnode);
    *t = C->t[r];
    *level = C->rec[r].var;
    return 0;
}

/* What the edge (I, r) denotes read at level l: the state of r with |+> on the levels it skips. */
static void
ca_cell_lifted(const ca_cell_t *C, int16_t r, uint32_t l, lgo_cx *out)
{
    const lgo_cx leaf[1] = { { 1.0, 0.0 } };
    const lgo_cx *w = r == LGM3_LEAF ? leaf : C->v[r];
    const uint32_t lt = r == LGM3_LEAF ? C->n : C->rec[r].var;
    lgo_lift(w, (int)(C->n - lt), (int)(lt - l), out);
}

/* The cell's nodes, children before parents, each with the state its record denotes, computed on dense vectors. */
static int
ca_cell_build(ca_cell_t *C, const lgs_session_t *S, const lgm3_cell_t *cell)
{
    memset(C, 0, sizeof(*C));
    C->n = cell->n;
    C->k = cell->k;
    C->q = cell->q;
    C->nnode = cell->nnode;
    C->rec = &lgm3_node[cell->node];
    test_assert(C->nnode <= CA_MAX_NODES);
    const LIMDD zero = limdd_zero_edge();
    for (uint32_t i = 0; i < C->nnode; i++) {
        const lgm3_node_t *R = &C->rec[i];
        const uint32_t var = R->var, half = UINT32_C(1) << (C->n - var - 1);
        LIMDD low = zero, high = zero;
        LIMDD_TARG t;
        uint32_t level;
        if (R->low != LGM3_ZERO) {
            test_assert(R->low == LGM3_LEAF || (R->low >= 0 && (uint32_t)R->low < i));
            if (ca_cell_target(C, R->low, &t, &level)) return 1;
            test_assert(level > var);
            low = limdd_bundle(LIMDD_LIM_IDENTITY, t);
            ca_cell_lifted(C, R->low, var + 1, C->v[i]);
        }
        if (R->high != LGM3_ZERO) {
            test_assert(R->high == LGM3_LEAF || (R->high >= 0 && (uint32_t)R->high < i));
            if (ca_cell_target(C, R->high, &t, &level)) return 1;
            test_assert(level > var);
            const uint8_t *d = &lgm3_u8[R->high_d];
            high = limdd_bundle(ca_label(S, var + 1, d, ca_weight(R->high_w)), t);
            lgo_group_t G;
            ca_group(S, var + 1, &G);
            const lgo_lim_t A = lgo_lim_make(&G, 0, d, ca_wvalue(R->high_w));
            lgo_cx w[LGO_MAX_DIM];
            ca_cell_lifted(C, R->high, var + 1, w);
            lgo_apply(&G, &A, w, C->v[i] + half);
        }
        C->t[i] = limdd_makenode_flags(var, low, high, glimdd_tflags(var, low, high));
    }
    return 0;
}

/* --- ca1: R4 against the brute-force class (CA1; design 1.3) ------------------------------------- */

/*
 * The cells of CA1's class rows: (m, k, q) for children on m qubits below a node at var 0 of m + 1. Every
 * support at m <= 2; at m = 3 only those whose store has a row with a non-unit pivot, which exist at q = 4
 * and 8 only. The node group of each is small enough to enumerate; (2, 2, 8) and (3, 1, 4) are the largest.
 */
typedef struct {
    uint32_t m, k, q;
} ca1_cell_t;

static const ca1_cell_t ca1_cells[] = {
    { 1, 0, 1 }, { 1, 0, 2 }, { 1, 1, 2 }, { 1, 0, 3 }, { 1, 0, 4 }, { 1, 1, 4 }, { 1, 0, 8 }, { 1, 1, 8 },
    { 2, 1, 1 }, { 2, 0, 2 }, { 2, 1, 2 }, { 2, 2, 2 }, { 2, 0, 3 }, { 2, 1, 3 }, { 2, 2, 3 }, { 2, 0, 4 },
    { 2, 1, 4 }, { 2, 2, 4 }, { 2, 0, 8 }, { 2, 1, 8 }, { 2, 2, 8 }, { 3, 0, 4 }, { 3, 1, 4 }, { 3, 0, 8 },
};

#define CA1_NCELL (sizeof(ca1_cells) / sizeof(ca1_cells[0]))

typedef struct {
    ca_row_t brute, formula, scalars, undo, skip, prop14, cache;
    uint32_t ci;
    bool full;
    uint64_t calls, kids, nonunit_kids, reduce, skips, nonunit_mc3;
} ca1_ctx_t;

/* The first failures of a case, printed with the label, the result and the oracle's minimum. */
static void
ca1_show(const lgo_group_t *Gc, const lgo_lim_t *b, const lgo_lim_t *L, const lgo_lim_t *mn)
{
    fprintf(stderr, "   b = ");
    lgo_lim_fprint(stderr, Gc, b);
    fprintf(stderr, ", L* = ");
    lgo_lim_fprint(stderr, Gc, L);
    if (mn != NULL) {
        fprintf(stderr, ", the class's minimum ");
        lgo_lim_fprint(stderr, Gc, mn);
    }
    fprintf(stderr, "\n");
}

/*
 * One node: the children (I, t0) and (I, t1) read at level 1, truth tables f0 and f1, and a random high label
 * b. L* and U from glimdd_min_coset_diag NODE at var 0, then: U (|0>w0 + |1> L* w1) = |0>w0 + |1> b w1 on
 * dense vectors (prop:deposit); the skip, equal targets and L* = I exactly, iff the node's state is
 * skippable (lem:skipcond, lem:classI (c)); L* the minimum of D_{k-1} S_0 b S_1 by prop:class, where its
 * products are affordable; and with brute, L* the minimum of the class by its definition, whose scalars over
 * any group part are a coset of <w_q> (lem:scalars (iii)), and L* in the class with no element of its group part
 * below it, MC5's choice in that coset.
 */
static int
ca1_case(const lgs_session_t *S, ca1_ctx_t *C, const lgo_group_t *Gc, const lgo_group_t *Gn, LIMDD e0, uint64_t f0, LIMDD e1, uint64_t f1,
         uint64_t *seed, bool brute)
{
    const uint32_t m = S->n - 1, q = S->q;
    const LIMDD_TARG t0 = limdd_target(e0), t1 = limdd_target(e1);
    const uint64_t s0 = glimdd_stab_at(1, t0), s1 = glimdd_stab_at(1, t1);
    const LIMDD_LIM b = ca_random_label(S, 1, seed, true);
    LIMDD_LIM U = LIMDD_LIM_ZERO;
    const LIMDD_LIM L = glimdd_min_coset_diag(0, b, s0, s1, LIMDD_COSET_NODE, &U);
    C->calls++;
    lgo_lim_t bo, Lo, Uo;
    if (ca_oracle(S, b, 1, &bo) || ca_oracle(S, L, 1, &Lo) || ca_oracle(S, U, 0, &Uo)) return 1;
    /*
     * Whether the inputs reach MC3, a top digit of b (the first T sets, order (15)) and a store that is not
     * trivial, read from the inputs and not from the counters, which move on misses of a lossy cache only.
     */
    bool top = false;
    for (uint32_t j = 0; j < glimdd_level_T(1); j++) top |= bo.d[j] != 0;
    if (top && !(s0 == GLIMDD_STAB_TRIVIAL && s1 == GLIMDD_STAB_TRIVIAL)) {
        C->reduce++;
        if (ca_nonunit_pivot(s0, 1) || ca_nonunit_pivot(s1, 1)) C->nonunit_mc3++;
    }
    lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM], v[LGO_MAX_DIM], vs[LGO_MAX_DIM], out[LGO_MAX_DIM];
    ca_bool_dense(f0, m, m, w0);
    ca_bool_dense(f1, m, m, w1);
    lgo_node_vec(Gc, w0, w1, &bo, v);
    lgo_node_vec(Gc, w0, w1, &Lo, vs);
    lgo_apply(Gn, &Uo, vs, out);
    const double tol = 1e-9 * fmax(1.0, lgo_vnorm(v, Gn->N));
    C->undo.cases++;
    if (!lgo_vequal(out, v, Gn->N, tol) &&
        ca_fail(&C->undo, "(n, k, q) = (%u, %u, %u), supports %#" PRIx64 " and %#" PRIx64 ": U (|0>w0 + |1> L* w1) is not |0>w0 + |1> b w1",
                S->n, S->k, q, f0, f1))
        ca1_show(Gc, &bo, &Lo, NULL);
    const bool sk = t0 == t1 && L == LIMDD_LIM_IDENTITY;
    C->skips += sk;
    C->skip.cases++;
    if (sk != lgo_skippable(Gn, v) &&
        ca_fail(&C->skip, "(n, k, q) = (%u, %u, %u), supports %#" PRIx64 " and %#" PRIx64 ": the skip %s, the state %s skippable", S->n,
                S->k, q, f0, f1, sk ? "taken" : "not taken", sk ? "not" : ""))
        ca1_show(Gc, &bo, &Lo, NULL);

    lgo_set_t S0, S1;
    lgo_set_init(&S0, Gc);
    lgo_set_init(&S1, Gc);
    lgo_stab(Gc, w0, &S0);
    lgo_stab(Gc, w1, &S1);
    const uint64_t nf = lgo_diag_count(Gc, (int)S->k), n0 = lgo_set_size(&S0), n1 = lgo_set_size(&S1);
    const uint64_t most = (uint64_t)q * Gc->nD, mid = nf * n0 < most ? nf * n0 : most;
    if (nf * n0 + mid * n1 <= (UINT64_C(1) << 20)) {
        lgo_set_t F;
        lgo_set_init(&F, Gc);
        lgo_class_formula(Gc, &S0, &S1, &bo, false, &F);
        const lgo_lim_t mn = lgo_set_min(&F);
        C->formula.cases++;
        if (!lgo_lim_eq(Gc, &Lo, &mn) &&
            ca_fail(&C->formula, "(n, k, q) = (%u, %u, %u), supports %#" PRIx64 " and %#" PRIx64 ": L* is not the least of D_{k-1} S0 b S1",
                    S->n, S->k, q, f0, f1))
            ca1_show(Gc, &bo, &Lo, &mn);
        lgo_set_free(&F);
    }
    lgo_set_free(&S0);
    lgo_set_free(&S1);

    if (brute) {
        lgo_set_t Cl;
        lgo_set_init(&Cl, Gc);
        lgo_class_brute(Gc, w0, w1, &bo, true, &Cl);
        const lgo_lim_t mn = lgo_set_min(&Cl);
        C->brute.cases++;
        if (!lgo_lim_eq(Gc, &Lo, &mn) &&
            ca_fail(&C->brute, "(n, k, q) = (%u, %u, %u), supports %#" PRIx64 " and %#" PRIx64 ": L* is not the least of the brute-force class",
                    S->n, S->k, q, f0, f1))
            ca1_show(Gc, &bo, &Lo, &mn);
        /*
         * lem:scalars (iii) on MC5's own scalar: L* is in the class, Z_C, the scalars z with z C = C, is <w_q>, and
         * the class's elements on L*'s group part, L* times Z_C, have none below L* (def:order).
         */
        lgo_cx zs[4 * LGO_MAX_Q];
        const bool in = lgo_set_contains(&Cl, &Lo);
        const int z = lgo_set_scalar_group(&Cl, in ? &Lo : &mn, zs);
        bool least = in;
        for (int i = 0; i < z && least; i++) {
            lgo_lim_t g = Lo;
            g.mu = lgo_cmul(Lo.mu, zs[i]);
            least = lgo_cmp(Gc, &Lo, &g) <= 0;
        }
        C->scalars.cases++;
        if ((z != (int)q || !least) &&
            ca_fail(&C->scalars, "(n, k, q) = (%u, %u, %u), supports %#" PRIx64 " and %#" PRIx64 ": Z_C has %d elements, and L* %s", S->n,
                    S->k, q, f0, f1, z,
                    !in ? "is not in the class" : least ? "is the least on its group part" : "is not the least of the class on its group part"))
            ca1_show(Gc, &bo, &Lo, &mn);
        lgo_set_free(&Cl);
    }
    return 0;
}

static int
ca1_session(const lgs_session_t *S)
{
    ca1_ctx_t *C = (ca1_ctx_t *)S->ctx;
    const uint32_t m = S->n - 1;
    lgo_group_t Gc, Gn;
    ca_group(S, 1, &Gc);
    ca_group(S, 0, &Gn);
    if (ca_columns(S, 1, &Gc) || ca_columns(S, 0, &Gn)) return 1;

    LIMDD kid[CA_MAX_KIDS];
    uint64_t kf[CA_MAX_KIDS];
    uint32_t nk = 0;
    const uint64_t last = (UINT64_C(1) << (UINT32_C(1) << m)) - 1;
    for (uint64_t f = 1; f <= last; f++) {
        const LIMDD e = ca_bool_edge(S, 1, f);
        if (m == 3 && !ca_nonunit_pivot(glimdd_stab_at(1, limdd_target(e)), 1)) continue;
        test_assert(nk < CA_MAX_KIDS);
        kid[nk] = e;
        kf[nk] = f;
        nk++;
    }
    test_assert(nk > 0);
    C->kids += nk;
    if (m == 3) C->nonunit_kids += nk;

    /*
     * The pairs: at the default scale each child with itself and with two others, so that every child is on
     * both sides, its equal children included; at full scale every pair. The brute-force class on every case
     * at full scale, and at the default scale on as many as a work budget of 2^25 entries of node-group
     * vectors affords, spread over the cases.
     */
    const uint32_t labels = C->full || Gn.size <= 4096 ? 2 : 1;
    const uint32_t npair = C->full ? nk * nk : 3 * nk;
    const uint64_t ncase = (uint64_t)npair * labels, work = Gn.size * Gn.N;
    uint64_t nbrute = C->full ? ncase : (UINT64_C(1) << 25) / work;
    if (nbrute > ncase) nbrute = ncase;
    if (nbrute == 0) nbrute = 1;
    const uint64_t stride = (ncase + nbrute - 1) / nbrute;
    uint64_t ci = 0;
    for (uint32_t p = 0; p < npair; p++) {
        uint32_t i = p / 3, j = i;
        if (C->full) {
            i = p / nk;
            j = p % nk;
        } else if (p % 3 == 1) {
            j = (i + 1) % nk;
        } else if (p % 3 == 2) {
            j = (i + nk / 2) % nk;
        }
        for (uint32_t li = 0; li < labels; li++, ci++) {
            uint64_t seed = ((uint64_t)C->ci << 48) ^ ((uint64_t)i << 32) ^ ((uint64_t)j << 16) ^ li;
            if (ca1_case(S, C, &Gc, &Gn, kid[i], kf[i], kid[j], kf[j], &seed, ci % stride == 0)) return 1;
        }
    }
    return 0;
}

/*
 * exa:prop14-fails (a), (d) and (d'): the two labels of a row give one L* (and so one high edge), the
 * minimum of the brute-force class; their children are one node, and L* = I, the skip. (a) G(0, 2),
 * w0 = w1 = |1>, the labels -I and Z; (d) G(1, 2), w0 = w1 = |01> + |10> + |11>, the labels I and
 * -Z_a Z_b CZ_ab; (d') as (d), I and CZ_ab (a, b the child qubits, here 1 and 2).
 */
static int
ca1_prop14_session(const lgs_session_t *S)
{
    ca1_ctx_t *C = (ca1_ctx_t *)S->ctx;
    const uint32_t m = S->n - 1;
    lgo_group_t Gc;
    ca_group(S, 1, &Gc);
    const uint64_t f = S->k == 0 ? UINT64_C(0x2) : UINT64_C(0xe);
    const LIMDD e = ca_bool_edge(S, 1, f);
    const uint64_t s = glimdd_stab_at(1, limdd_target(e));
    test_assert(s != GLIMDD_STAB_TRIVIAL);
    lgo_cx w[LGO_MAX_DIM];
    ca_bool_dense(f, m, m, w);
    /* Digits in the oracle's order (15): at m = 2 the set {1, 2} first, then {1} and {2}. */
    static const uint8_t none[3] = { 0, 0, 0 }, z1[3] = { 1, 0, 0 }, zzcz[3] = { 1, 1, 1 }, cz[3] = { 1, 0, 0 };
    const LIMDD_LIM rows[3][2] = {
        { ca_label(S, 1, none, EVBDD_MIN_ONE), ca_label(S, 1, z1, EVBDD_ONE) },
        { ca_label(S, 1, none, EVBDD_ONE), ca_label(S, 1, zzcz, EVBDD_MIN_ONE) },
        { ca_label(S, 1, none, EVBDD_ONE), ca_label(S, 1, cz, EVBDD_ONE) },
    };
    const int first = S->k == 0 ? 0 : 1, end = S->k == 0 ? 1 : 3;
    static const char *const name[3] = { "(a)", "(d)", "(d')" };
    for (int r = first; r < end; r++) {
        LIMDD_LIM L[2], U[2];
        for (int i = 0; i < 2; i++) L[i] = glimdd_min_coset_diag(0, rows[r][i], s, s, LIMDD_COSET_NODE, &U[i]);
        lgo_lim_t bo, Lo;
        if (ca_oracle(S, rows[r][0], 1, &bo) || ca_oracle(S, L[0], 1, &Lo)) return 1;
        lgo_set_t Cl;
        lgo_set_init(&Cl, &Gc);
        lgo_class_brute(&Gc, w, w, &bo, true, &Cl);
        const lgo_lim_t mn = lgo_set_min(&Cl);
        lgo_set_free(&Cl);
        C->prop14.cases++;
        if (L[0] != L[1] || L[0] != LIMDD_LIM_IDENTITY || !lgo_lim_eq(&Gc, &Lo, &mn))
            ca_fail(&C->prop14, "exa:prop14-fails %s: L* %" PRIu64 " and %" PRIu64 ", I is %" PRIu64 ", or not the class's minimum", name[r],
                    L[0], L[1], (uint64_t)LIMDD_LIM_IDENTITY);
        /*
         * MakeEdge's returned edges (step T5, D121 (b)): at (a) and (d) the two labels are one state, so one edge;
         * at (d') I and CZ are two states of one class: one target, the child's, and two root labels, I and the
         * deposit R[0]^1 R[0,1]^1 R[0,2]^1 (order (15) at level 0 on three qubits: {0,1}, {0,2}, {1,2}, {0}, {1}, {2}).
         */
        LIMDD me[2];
        for (int i = 0; i < 2; i++) me[i] = glimdd_makeedge(0, e, limdd_bundle(rows[r][i], limdd_target(e)));
        C->prop14.cases++;
        if (r < 2 && me[0] != me[1]) ca_fail(&C->prop14, "exa:prop14-fails %s: MakeEdge gives two edges for one state", name[r]);
        static const uint8_t dep[6] = { 1, 1, 0, 1, 0, 0 };
        if (r == 2 && (limdd_target(me[0]) != limdd_target(e) || limdd_target(me[1]) != limdd_target(e) || limdd_label(me[0]) != LIMDD_LIM_IDENTITY ||
                       limdd_label(me[1]) != ca_label(S, 0, dep, EVBDD_ONE)))
            ca_fail(&C->prop14, "exa:prop14-fails (d'): MakeEdge's edges are not I and R[0]^1 R[0,1]^1 R[0,2]^1 on the child's node");
    }
    return 0;
}

/*
 * MC0's key (design 1.5). (a) The scalar i, a label of no digit read at levels 2 and 1, at var 1 and then at
 * var 0, with trivial stores: L* = I both times, and the undo R_4 on qubit var, a control on the node's
 * level, so a key without the level hands var 0 the undo of var 1. (b) One label with the store of |++> low
 * and two high stores, |0+> whose row R_1 reduces its top digit on {1} and |++> which reduces nothing: a key
 * without the high store hands the second call the first's L*. Each result against the brute-force class,
 * each undo on dense vectors. q = 4, k = 0, n = 3.
 */
static int
ca1_cache_session(const lgs_session_t *S)
{
    ca1_ctx_t *C = (ca1_ctx_t *)S->ctx;
    test_assert(S->n == 3 && S->k == 0 && S->q == 4 && S->backend == QISQ2_MAP);
    const LIMDD_LIM bi = glimdd_lim_scalar(qisq2_lookup(0, 1, 0, 1, 1, 1, 0, 1));
    for (uint32_t var = 2; var-- > 0;) {
        const uint32_t m = S->n - var - 1;
        lgo_group_t Gc, Gn;
        ca_group(S, var + 1, &Gc);
        ca_group(S, var, &Gn);
        LIMDD_LIM U;
        const LIMDD_LIM L = glimdd_min_coset_diag(var, bi, GLIMDD_STAB_TRIVIAL, GLIMDD_STAB_TRIVIAL, LIMDD_COSET_NODE, &U);
        lgo_lim_t bo, Lo, Uo;
        if (ca_oracle(S, bi, var + 1, &bo) || ca_oracle(S, L, var + 1, &Lo) || ca_oracle(S, U, var, &Uo)) return 1;
        lgo_cx w[LGO_MAX_DIM], v[LGO_MAX_DIM], vs[LGO_MAX_DIM], out[LGO_MAX_DIM];
        ca_bool_dense((UINT64_C(1) << (UINT32_C(1) << m)) - 1, m, m, w);
        lgo_node_vec(&Gc, w, w, &bo, v);
        lgo_node_vec(&Gc, w, w, &Lo, vs);
        lgo_apply(&Gn, &Uo, vs, out);
        C->cache.cases++;
        if (L != LIMDD_LIM_IDENTITY || !lgo_vequal(out, v, Gn.N, 1e-9 * lgo_vnorm(v, Gn.N)))
            ca_fail(&C->cache, "the scalar i at var %u with trivial stores: L* %" PRIu64 " (I is %" PRIu64 "), or the undo is wrong", var, L,
                    (uint64_t)LIMDD_LIM_IDENTITY);
    }

    lgo_group_t Gc, Gn;
    ca_group(S, 1, &Gc);
    ca_group(S, 0, &Gn);
    static const uint8_t d12[2] = { 1, 2 };
    const LIMDD_LIM b = ca_label(S, 1, d12, EVBDD_ONE);
    static const uint64_t fh[2] = { UINT64_C(0x3), UINT64_C(0xf) };     /* |0+> and |++> on qubits 1 and 2 */
    const uint64_t sl = glimdd_stab_at(1, limdd_target(ca_bool_edge(S, 1, UINT64_C(0xf))));
    test_assert(sl == GLIMDD_STAB_TRIVIAL);
    LIMDD_LIM Ls[2];
    for (int i = 0; i < 2; i++) {
        const uint64_t sr = glimdd_stab_at(1, limdd_target(ca_bool_edge(S, 1, fh[i])));
        test_assert((sr == GLIMDD_STAB_TRIVIAL) == (i == 1));
        LIMDD_LIM U;
        Ls[i] = glimdd_min_coset_diag(0, b, sl, sr, LIMDD_COSET_NODE, &U);
        lgo_lim_t bo, Lo;
        if (ca_oracle(S, b, 1, &bo) || ca_oracle(S, Ls[i], 1, &Lo)) return 1;
        lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM];
        ca_bool_dense(UINT64_C(0xf), 2, 2, w0);
        ca_bool_dense(fh[i], 2, 2, w1);
        lgo_set_t Cl;
        lgo_set_init(&Cl, &Gc);
        lgo_class_brute(&Gc, w0, w1, &bo, true, &Cl);
        const lgo_lim_t mn = lgo_set_min(&Cl);
        lgo_set_free(&Cl);
        C->cache.cases++;
        if (!lgo_lim_eq(&Gc, &Lo, &mn) &&
            ca_fail(&C->cache, "R_4[1] R_4[2]^2 with the high store of %s: L* is not the class's minimum", i == 0 ? "|0+>" : "|++>"))
            ca1_show(&Gc, &bo, &Lo, &mn);
    }
    C->cache.cases++;
    if (Ls[0] == Ls[1]) ca_fail(&C->cache, "the two high stores give one L*, %" PRIu64, Ls[0]);
    return 0;
}

static int
ca1(void)
{
    ca1_ctx_t C;
    memset(&C, 0, sizeof(C));
    C.full = ca_full_scale();
    C.brute.part = C.formula.part = C.scalars.part = C.undo.part = C.skip.part = C.prop14.part = C.cache.part = "ca1";
    C.brute.name = "L* against the brute-force class";
    C.formula.name = "L* against prop:class";
    C.scalars.name = "lem:scalars (iii)";
    C.undo.name = "the undo";
    C.skip.name = "the skip";
    C.prop14.name = "exa:prop14-fails";
    C.cache.name = "MC0's key";
    for (uint32_t i = 0; i < CA1_NCELL; i++) {
        const ca1_cell_t *c = &ca1_cells[i];
        C.ci = i;
        lgs_session_t S = lgs_session_of(c->m + 1, c->k, c->q, 8 % c->q == 0 ? QISQ2_MAP : COMP_HASHMAP, ca1_session);
        S.ctx = &C;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "ca1: cell (m, k, q) = (%u, %u, %u)\n", c->m, c->k, c->q);
            return 1;
        }
    }
    lgs_session_t S = lgs_session_of(2, 0, 2, QISQ2_MAP, ca1_prop14_session);
    S.ctx = &C;
    if (lgs_session_run(&S)) return 1;
    S = lgs_session_of(3, 1, 2, QISQ2_MAP, ca1_prop14_session);
    S.ctx = &C;
    if (lgs_session_run(&S)) return 1;
    S = lgs_session_of(3, 0, 4, QISQ2_MAP, ca1_cache_session);
    S.ctx = &C;
    if (lgs_session_run(&S)) return 1;

    printf("ca1: %u cells, %" PRIu64 " children made by hand (every support on 1 and 2 qubits, and %" PRIu64
           " supports on 3 whose store has a non-unit pivot), %" PRIu64 " calls of min_coset NODE at the %s scale: %" PRIu64
           " reach MC3, %" PRIu64 " of them with a store that has a non-unit pivot; %" PRIu64 " skips\n",
           (unsigned)CA1_NCELL, C.kids, C.nonunit_kids, C.calls, C.full ? "full" : "default", C.reduce, C.nonunit_mc3, C.skips);
    int bad = 0;
    bad |= ca_print(&C.brute, "L* the least of the class by its definition, lgo_class_brute");
    bad |= ca_print(&C.formula, "L* the least of D_{k-1} S0 b S1, lgo_class_formula, where its products are affordable");
    bad |= ca_print(&C.scalars, "Z_C = <w_q> on the brute-force classes, and L* in its class the least of L* Z_C");
    bad |= ca_print(&C.undo, "|0>w0 + |1> b w1 = U (|0>w0 + |1> L* w1) on dense vectors (prop:deposit)");
    bad |= ca_print(&C.skip, "equal targets and L* = I exactly iff the node's state is skippable (lgo_skippable)");
    bad |= ca_print(&C.prop14, "(a), (d) and (d'): the two labels of a row give one L*, I, the class's minimum; MakeEdge one edge at (a) and (d),"
                               " one target and the root labels I and R[0]^1 R[0,1]^1 R[0,2]^1 at (d')");
    bad |= ca_print(&C.cache, "one label at var 1 and 0, and with two high stores: each result its own");
    test_assert(C.brute.cases > 0 && C.formula.cases > 0 && C.reduce > 0 && C.nonunit_mc3 > 0 && C.skips > 0);
    test_assert(bad == 0);
    return 0;
}

/* --- ca2: R4 on the fixtures' records, lgm3_r4 (CA2's reading, and CA1's row of the fixtures) ---------- */

typedef struct {
    ca_row_t star, skip, undo;
    uint32_t ci;
    uint64_t records, exact, skips, exact_undo;
} ca2_ctx_t;

/*
 * Each record of lgm3_r4 on its cell, its nodes made by hand: glimdd_min_coset_diag NODE at the record's var,
 * with the stores of t0 and t1 read at var + 1, on the label w D(b): L* = w w_q^j D(star), by handle on exact
 * weights and by value on floats; the skip, t0 = t1 and L* = I, the record's; and U on dense vectors, as no
 * witness is pinned (design 7.6).
 */
static int
ca2_session(const lgs_session_t *S)
{
    ca2_ctx_t *X = (ca2_ctx_t *)S->ctx;
    const lgm3_cell_t *cell = &lgm3_cell[X->ci];
    ca_cell_t *C = (ca_cell_t *)malloc(sizeof(ca_cell_t));
    test_assert(C != NULL);
    if (ca_cell_build(C, S, cell)) return 1;
    const bool exact = S->backend == QISQ2_MAP;
    for (uint32_t ri = cell->r4; ri < (uint32_t)cell->r4 + cell->nr4; ri++) {
        const lgm3_r4_t *rec = &lgm3_r4[ri];
        const uint32_t var = rec->var, lv = var + 1;
        test_assert(var < S->n);
        LIMDD_TARG t0, t1;
        uint32_t l0, l1;
        if (ca_cell_target(C, rec->t0, &t0, &l0) || ca_cell_target(C, rec->t1, &t1, &l1)) return 1;
        test_assert(l0 >= lv && l1 >= lv);
        const uint64_t s0 = glimdd_stab_at(lv, t0), s1 = glimdd_stab_at(lv, t1);
        const LIMDD_LIM b = ca_label(S, lv, &lgm3_u8[rec->b], ca_weight(rec->w));
        LIMDD_LIM U = LIMDD_LIM_ZERO;
        const LIMDD_LIM L = glimdd_min_coset_diag(var, b, s0, s1, LIMDD_COSET_NODE, &U);
        const LIMDD_LIM want = ca_label(S, lv, &lgm3_u8[rec->star], wgt_mul(ca_weight(rec->w), glimdd_phase(rec->j)));
        X->records++;
        X->exact += rec->exact;
        lgo_lim_t bo, Lo, Wo, Uo;
        if (ca_oracle(S, b, lv, &bo) || ca_oracle(S, L, lv, &Lo) || ca_oracle(S, want, lv, &Wo) || ca_oracle(S, U, var, &Uo)) return 1;
        lgo_group_t Gc, Gn;
        ca_group(S, lv, &Gc);
        ca_group(S, var, &Gn);
        X->star.cases++;
        if ((exact ? L != want : !lgo_lim_eq(&Gc, &Lo, &Wo)) &&
            ca_fail(&X->star, "cell (%u, %u, %u), record %u at var %u: L* is not the record's w w_q^%u D(star)", S->n, S->k, S->q, ri, var,
                    (unsigned)rec->j))
            ca1_show(&Gc, &bo, &Lo, &Wo);
        const bool sk = t0 == t1 && L == LIMDD_LIM_IDENTITY;
        X->skips += sk;
        X->skip.cases++;
        if (sk != (rec->skip != 0))
            ca_fail(&X->skip, "cell (%u, %u, %u), record %u: the skip %s, the record's %u", S->n, S->k, S->q, ri, sk ? "taken" : "not taken",
                    (unsigned)rec->skip);
        /* Every exact record of design 3.4 gets the exact check below: its children are the leaf, on exact weights. */
        test_assert(!rec->exact || (exact && rec->t0 == LGM3_LEAF && rec->t1 == LGM3_LEAF));
        if (exact && rec->t0 == LGM3_LEAF && rec->t1 == LGM3_LEAF) {
            /*
             * Both children the leaf, on exact weights: U = ctl_var(gt) (I (x) A) by M2's split, and the
             * identity is A = I and gt L* = b, by handle. The records of design 3.4 are of this kind, and
             * their double images have no correct digit, so the dense check below cannot read them.
             */
            bool flip = true;
            LIMDD_LIM lo = LIMDD_LIM_ZERO, hi = LIMDD_LIM_ZERO;
            limdd_group->split(U, var, &flip, &lo, &hi);
            X->exact_undo++;
            X->undo.cases++;
            if (flip || lo != LIMDD_LIM_IDENTITY || limdd_group->mul(hi, L) != b)
                ca_fail(&X->undo, "cell (%u, %u, %u), record %u: U split at var %u is not ctl(gt) with gt L* = b", S->n, S->k, S->q, ri, var);
        }
        if (!rec->exact) {
            lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM], v[LGO_MAX_DIM], vs[LGO_MAX_DIM], out[LGO_MAX_DIM];
            ca_cell_lifted(C, rec->t0, lv, w0);
            ca_cell_lifted(C, rec->t1, lv, w1);
            lgo_node_vec(&Gc, w0, w1, &bo, v);
            lgo_node_vec(&Gc, w0, w1, &Lo, vs);
            lgo_apply(&Gn, &Uo, vs, out);
            X->undo.cases++;
            if (!lgo_vequal(out, v, Gn.N, 1e-9 * fmax(1.0, lgo_vnorm(v, Gn.N))))
                ca_fail(&X->undo, "cell (%u, %u, %u), record %u: U (|0>w0 + |1> L* w1) is not |0>w0 + |1> b w1", S->n, S->k, S->q, ri);
        }
    }
    free(C);
    return 0;
}

static int
ca2_r4(void)
{
    ca2_ctx_t X;
    memset(&X, 0, sizeof(X));
    X.star.part = X.skip.part = X.undo.part = "ca2";
    X.star.name = "L* of lgm3_r4";
    X.skip.name = "the skip of lgm3_r4";
    X.undo.name = "the undo on lgm3_r4";
    for (uint32_t ci = 0; ci < LGM3_N_CELL; ci++) {
        const lgm3_cell_t *cell = &lgm3_cell[ci];
        if (cell->nr4 == 0) continue;
        X.ci = ci;
        lgs_session_t S = lgs_session_of(cell->n, cell->k, cell->q, 8 % cell->q == 0 ? QISQ2_MAP : COMP_HASHMAP, ca2_session);
        S.ctx = &X;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "ca2: cell (n, k, q) = (%u, %u, %u)\n", cell->n, cell->k, cell->q);
            return 1;
        }
    }
    printf("ca2: lgm3_r4, %" PRIu64 " records on the fixtures' cells (%" PRIu64 " of them the exact ones of design 3.4), each on its"
           " cell's nodes made by hand; %" PRIu64 " skips\n",
           X.records, X.exact, X.skips);
    printf("ca2: the undo checked exactly, by M2's split and product, on the %" PRIu64 " records on exact weights whose children are"
           " both the leaf, and on dense vectors on the other records but design 3.4's\n",
           X.exact_undo);
    int bad = 0;
    bad |= ca_print(&X.star, "L* = w w_q^j D(star) by handle on exact weights, by value on floats (CA1's row of the fixtures)");
    bad |= ca_print(&X.skip, "t0 = t1 and L* = I exactly iff the record says skip");
    bad |= ca_print(&X.undo, "|0>w0 + |1> b w1 = U (|0>w0 + |1> L* w1), on dense vectors or exactly");
    test_assert(X.records == LGM3_N_R4 && X.exact == 28 && X.exact_undo >= 28);
    test_assert(bad == 0);
    return 0;
}

/* --- ca3: the root edge against the brute-force coset (CA3; design 1.4) ----------------------------- */

typedef struct {
    ca_row_t rec, coset, state, nodigit, snf0, snf1;
    uint32_t ci;
    bool full;
    uint64_t records, targets, reduced, skipped_levels;
} ca3_ctx_t;

/* The records of lgm3_edge on their cell: glimdd_edge_canonical of (w D(d), target) at level is (w w_q^j D(min), target). */
static int
ca3_records_session(const lgs_session_t *S)
{
    ca3_ctx_t *X = (ca3_ctx_t *)S->ctx;
    const lgm3_cell_t *cell = &lgm3_cell[X->ci];
    ca_cell_t *C = (ca_cell_t *)malloc(sizeof(ca_cell_t));
    test_assert(C != NULL);
    if (ca_cell_build(C, S, cell)) return 1;
    const bool exact = S->backend == QISQ2_MAP;
    for (uint32_t ri = cell->edge; ri < (uint32_t)cell->edge + cell->nedge; ri++) {
        const lgm3_edge_t *rec = &lgm3_edge[ri];
        LIMDD_TARG t;
        uint32_t lt;
        if (ca_cell_target(C, rec->target, &t, &lt)) return 1;
        const uint32_t level = rec->level;
        test_assert(level <= lt && level < S->n);
        const LIMDD_LIM A = ca_label(S, level, &lgm3_u8[rec->d], ca_weight(rec->w));
        const LIMDD e = glimdd_edge_canonical(level, limdd_bundle(A, t));
        const LIMDD_LIM want = ca_label(S, level, &lgm3_u8[rec->min], wgt_mul(ca_weight(rec->w), glimdd_phase(rec->j)));
        X->records++;
        lgo_lim_t Lo, Wo, Ao;
        test_assert(!limdd_edge_is_zero(e) && limdd_target(e) == t);
        if (ca_oracle(S, limdd_label(e), level, &Lo) || ca_oracle(S, want, level, &Wo) || ca_oracle(S, A, level, &Ao)) return 1;
        lgo_group_t G;
        ca_group(S, level, &G);
        X->rec.cases++;
        if ((exact ? limdd_label(e) != want : !lgo_lim_eq(&G, &Lo, &Wo)) &&
            ca_fail(&X->rec, "cell (%u, %u, %u), record %u at level %u: not the record's w w_q^%u D(min)", S->n, S->k, S->q, ri, level,
                    (unsigned)rec->j))
            ca1_show(&G, &Ao, &Lo, &Wo);
        lgo_cx lifted[LGO_MAX_DIM], a[LGO_MAX_DIM], l[LGO_MAX_DIM];
        ca_cell_lifted(C, rec->target, level, lifted);
        lgo_apply(&G, &Ao, lifted, a);
        lgo_apply(&G, &Lo, lifted, l);
        X->state.cases++;
        if (!lgo_vequal(a, l, G.N, 1e-9 * fmax(1.0, lgo_vnorm(a, G.N))))
            ca_fail(&X->state, "cell (%u, %u, %u), record %u: the root edge denotes another state", S->n, S->k, S->q, ri);
    }
    free(C);
    return 0;
}

/*
 * The cells of the brute-force rows: (n, k, q), targets the Boolean states on qubits 1 .. n - 1 made by hand,
 * read at every level from their own down to 0. At n = 4 every support at the cheap cells, and a sample of
 * them at (4, 1, 4), where the stabiliser at level 0 is a walk over 2^20 elements.
 */
typedef struct {
    uint32_t n, k, q;
} ca3_cell_t;

static const ca3_cell_t ca3_cells[] = {
    { 2, 0, 1 }, { 2, 0, 2 }, { 2, 1, 2 }, { 2, 0, 3 }, { 2, 0, 4 }, { 2, 1, 4 }, { 2, 0, 8 }, { 2, 1, 8 },
    { 3, 0, 2 }, { 3, 1, 2 }, { 3, 2, 2 }, { 3, 0, 3 }, { 3, 1, 3 }, { 3, 0, 4 }, { 3, 1, 4 }, { 3, 2, 4 },
    { 3, 0, 8 }, { 3, 1, 8 }, { 4, 0, 2 }, { 4, 1, 2 }, { 4, 0, 4 }, { 4, 1, 4 }, { 4, 0, 8 },
};

#define CA3_NCELL (sizeof(ca3_cells) / sizeof(ca3_cells[0]))

/*
 * One target t, the truth table f on qubits 1 .. n - 1, read at level: its stabiliser by brute force on the
 * lifted state, and for random labels A, glimdd_edge_canonical(level, (A, t)): the target kept, the label the
 * least of A Stab (def:snf, lem:normal (iii)), the state the same; a label without digits returned as it is
 * (SN0). At k = 0 (lem:snf0) the digit on each skipped qubit j is A's, and every (R_q^d)_j is its own normal form.
 */
static int
ca3_target(const lgs_session_t *S, ca3_ctx_t *X, LIMDD e1, uint64_t f, uint32_t level, uint64_t *seed, uint32_t labels)
{
    const LIMDD_TARG t = limdd_target(e1);
    const uint32_t m = S->n - level, lt = limdd_level(t);
    lgo_group_t G;
    ca_group(S, level, &G);
    if (ca_columns(S, level, &G)) return 1;
    lgo_cx v[LGO_MAX_DIM];
    ca_bool_dense(f, S->n - 1, m, v);
    lgo_set_t St;
    lgo_set_init(&St, &G);
    lgo_stab(&G, v, &St);
    X->reduced += glimdd_stab_at(level, t) != GLIMDD_STAB_TRIVIAL;
    for (uint32_t li = 0; li <= labels; li++) {
        /* The last label has no digit: SN0's case. */
        const bool digits = li < labels;
        const LIMDD_LIM A = ca_random_label(S, level, seed, digits);
        const LIMDD in = limdd_bundle(A, t), e = glimdd_edge_canonical(level, in);
        lgo_lim_t Ao, Lo;
        test_assert(!limdd_edge_is_zero(e) && limdd_target(e) == t);
        if (ca_oracle(S, A, level, &Ao) || ca_oracle(S, limdd_label(e), level, &Lo)) return 1;
        if (!digits) {
            X->nodigit.cases++;
            if (e != in) ca_fail(&X->nodigit, "(%u, %u, %u), support %#" PRIx64 " at level %u: a label without digits changed", S->n, S->k, S->q, f, level);
        }
        lgo_set_t cos;
        lgo_set_init(&cos, &G);
        lgo_coset(&Ao, &St, &cos);
        const lgo_lim_t mn = lgo_set_min(&cos);
        lgo_set_free(&cos);
        X->coset.cases++;
        if (!lgo_lim_eq(&G, &Lo, &mn) &&
            ca_fail(&X->coset, "(%u, %u, %u), support %#" PRIx64 " at level %u: the label is not the least of A Stab", S->n, S->k, S->q, f, level))
            ca1_show(&G, &Ao, &Lo, &mn);
        lgo_cx a[LGO_MAX_DIM], l[LGO_MAX_DIM];
        lgo_apply(&G, &Ao, v, a);
        lgo_apply(&G, &Lo, v, l);
        X->state.cases++;
        if (!lgo_vequal(a, l, G.N, 1e-9 * fmax(1.0, lgo_vnorm(a, G.N))))
            ca_fail(&X->state, "(%u, %u, %u), support %#" PRIx64 " at level %u: the edge denotes another state", S->n, S->k, S->q, f, level);
        if (S->k == 0) {
            for (uint32_t j = level; j < lt && j < S->n; j++) {
                const int c = G.pos[lgo_qubit_bit(G.m, (int)(j - level))];
                X->snf0.cases++;
                if (Lo.d[c] != Ao.d[c])
                    ca_fail(&X->snf0, "(%u, %u, %u), support %#" PRIx64 " at level %u: the digit on the skipped qubit %u is %u, A's %u", S->n, S->k,
                            S->q, f, level, j, (unsigned)Lo.d[c], (unsigned)Ao.d[c]);
            }
        }
    }
    if (S->k == 0) {
        for (uint32_t j = level; j < lt && j < S->n; j++) {
            X->skipped_levels++;
            for (uint32_t d = 0; d < S->q; d++) {
                uint8_t dd[LGO_MAX_SETS];
                memset(dd, 0, sizeof(dd));
                dd[G.pos[lgo_qubit_bit(G.m, (int)(j - level))]] = (uint8_t)d;
                const LIMDD in = limdd_bundle(ca_label(S, level, dd, EVBDD_ONE), t);
                X->snf0.cases++;
                if (glimdd_edge_canonical(level, in) != in)
                    ca_fail(&X->snf0, "(%u, %u, %u), support %#" PRIx64 " at level %u: (R_q^%u) on the skipped qubit %u is not its own normal form",
                            S->n, S->k, S->q, f, level, d, j);
            }
        }
    }
    lgo_set_free(&St);
    X->targets++;
    return 0;
}

static int
ca3_session(const lgs_session_t *S)
{
    ca3_ctx_t *X = (ca3_ctx_t *)S->ctx;
    const uint32_t mt = S->n - 1;
    const uint64_t last = (UINT64_C(1) << (UINT32_C(1) << mt)) - 1;
    /* At (4, 1, 4) a sample of the supports, each read at every level; elsewhere every support. */
    const bool sample = !X->full && S->n == 4 && S->k == 1 && S->q == 4;
    const uint32_t labels = X->full ? 6 : 2;
    for (uint64_t f = 1; f <= last; f++) {
        if (sample && f % 37 != 1) continue;
        const LIMDD e = ca_bool_edge(S, 1, f);
        const uint32_t lt = limdd_level(limdd_target(e));
        for (uint32_t level = 0; level <= lt && level < S->n; level++) {
            uint64_t seed = ((uint64_t)X->ci << 48) ^ (f << 8) ^ level;
            if (ca3_target(S, X, e, f, level, &seed, labels)) return 1;
        }
    }
    return 0;
}

/*
 * rem:snf1: with qubit 1 equal to 1 on the whole support of the target (|1> on qubit 1, n = 2, k = 1), the
 * row of w_q^-1 R_q on qubit 1, lifted, trades the digit on {0, 1} for the digit on {0}: the coset of I holds
 * (R_q^-c)_0 (CR_q^c)_01 for every c, the note's example (R_4^3)_0 (CR_4)_01 at c = 1, q = 4. Each is
 * brought to I by the root edge's reduction. At q = 2 and q = 4.
 */
static int
ca3_snf1_session(const lgs_session_t *S)
{
    ca3_ctx_t *X = (ca3_ctx_t *)S->ctx;
    test_assert(S->n == 2 && S->k == 1);
    const LIMDD e1 = ca_bool_edge(S, 1, UINT64_C(0x2));
    const LIMDD_TARG t = limdd_target(e1);
    test_assert(limdd_level(t) == 1);
    for (uint32_t c = 0; c < S->q; c++) {
        /* At level 0 on two qubits, order (15): {0, 1}, then {0} and {1}. */
        const uint8_t d[3] = { (uint8_t)c, (uint8_t)((S->q - c) % S->q), 0 };
        const LIMDD e = glimdd_edge_canonical(0, limdd_bundle(ca_label(S, 0, d, EVBDD_ONE), t));
        X->snf1.cases++;
        if (limdd_label(e) != LIMDD_LIM_IDENTITY || limdd_target(e) != t)
            ca_fail(&X->snf1, "q = %u: (R_q^-%u)_0 (CR_q^%u)_01 on |1> read at level 0 is not brought to I", S->q, c, c);
    }
    if (S->q == 4) {
        static const uint8_t lit[3] = { 1, 3, 0 };
        const LIMDD e = glimdd_edge_canonical(0, limdd_bundle(ca_label(S, 0, lit, EVBDD_ONE), t));
        X->snf1.cases++;
        if (limdd_label(e) != LIMDD_LIM_IDENTITY) ca_fail(&X->snf1, "the literal (R_4^3)_0 (CR_4)_01 is not brought to I");
    }
    return 0;
}

static int
ca3(void)
{
    ca3_ctx_t X;
    memset(&X, 0, sizeof(X));
    X.full = ca_full_scale();
    X.rec.part = X.coset.part = X.state.part = X.nodigit.part = X.snf0.part = X.snf1.part = "ca3";
    X.rec.name = "lgm3_edge";
    X.coset.name = "the least of A Stab";
    X.state.name = "the state";
    X.nodigit.name = "SN0";
    X.snf0.name = "lem:snf0";
    X.snf1.name = "rem:snf1";
    for (uint32_t ci = 0; ci < LGM3_N_CELL; ci++) {
        const lgm3_cell_t *cell = &lgm3_cell[ci];
        if (cell->nedge == 0) continue;
        X.ci = ci;
        lgs_session_t S = lgs_session_of(cell->n, cell->k, cell->q, 8 % cell->q == 0 ? QISQ2_MAP : COMP_HASHMAP, ca3_records_session);
        S.ctx = &X;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "ca3: cell (n, k, q) = (%u, %u, %u)\n", cell->n, cell->k, cell->q);
            return 1;
        }
    }
    for (uint32_t i = 0; i < CA3_NCELL; i++) {
        const ca3_cell_t *c = &ca3_cells[i];
        X.ci = i;
        lgs_session_t S = lgs_session_of(c->n, c->k, c->q, 8 % c->q == 0 ? QISQ2_MAP : COMP_HASHMAP, ca3_session);
        S.ctx = &X;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "ca3: cell (n, k, q) = (%u, %u, %u)\n", c->n, c->k, c->q);
            return 1;
        }
    }
    for (uint32_t q = 2; q <= 4; q += 2) {
        lgs_session_t S = lgs_session_of(2, 1, q, QISQ2_MAP, ca3_snf1_session);
        S.ctx = &X;
        if (lgs_session_run(&S)) return 1;
    }
    printf("ca3: lgm3_edge, %" PRIu64 " records; %" PRIu64 " (target, level) pairs of %u cells made by hand, %" PRIu64
           " of them with a nontrivial store, at the %s scale\n",
           X.records, X.targets, (unsigned)CA3_NCELL, X.reduced, X.full ? "full" : "default");
    int bad = 0;
    bad |= ca_print(&X.rec, "the root edge (w w_q^j D(min), target), by handle on exact weights, by value on floats");
    bad |= ca_print(&X.coset, "the label the least of A Stab(lift t), by lgo_stab and lgo_coset (def:snf, lem:normal (iii))");
    bad |= ca_print(&X.state, "the root edge denotes the state it was given");
    bad |= ca_print(&X.nodigit, "a label without digits returned as it is");
    printf("ca3: lem:snf0: %" PRIu64 " skipped levels at k = 0\n", X.skipped_levels);
    bad |= ca_print(&X.snf0, "at k = 0 the digit on a skipped qubit is the label's, and every (R_q^d)_j its own normal form");
    bad |= ca_print(&X.snf1, "(R_q^-c)_0 (CR_q^c)_01 on |1> brought to I for every c, at q = 2 and 4, and the note's literal");
    test_assert(X.records == LGM3_N_EDGE && X.reduced > 0 && X.skipped_levels > 0);
    test_assert(bad == 0);
    return 0;
}

/* --- Step T5: MakeEdge, what the parts share ---------------------------------------------------------- */

/* The steps a MakeEdge call ends in, numbered as the fixtures' LGM3_ME_*. */
static const char *const ca_step_name[6] = { "ME1 (zero)", "ME2 (dead low)", "ME2 (dead high)", "ME3 (equal)", "ME6 (skip)", "ME7 (node)" };

/* The calling worker's own counters (design 7.5): zeros before its first count. */
static glimdd_stats_t
ca_own(void)
{
    glimdd_stats_t s;
    if (glimdd_tls_block == NULL) memset(&s, 0, sizeof(s));
    else s = glimdd_tls_block->stats;
    return s;
}

/*
 * One MakeEdge, and the step it ends in (LGM3_ME_*), read from the calling worker's own counter block before
 * and after the call: makeedge counts once, and exactly one of zero, dead_low, dead_high, equal, skip and
 * node once (design 7.5). MakeEdge makes no Lace call, so the call is the calling worker's alone.
 */
static LIMDD
ca_makeedge(uint32_t var, LIMDD low, LIMDD high, int *step)
{
    const glimdd_stats_t a = ca_own();
    const LIMDD e = glimdd_makeedge(var, low, high);
    const glimdd_stats_t b = ca_own();
    const uint64_t d[6] = { b.zero - a.zero, b.dead_low - a.dead_low, b.dead_high - a.dead_high, b.equal - a.equal, b.skip - a.skip,
                            b.node - a.node };
    int st = -1;
    uint64_t moved = 0;
    for (int i = 0; i < 6; i++) {
        if (d[i] != 0) st = i;
        moved += d[i];
    }
    if (b.makeedge != a.makeedge + 1 || moved != 1) {
        fprintf(stderr, "ca_makeedge: one call counted makeedge %" PRIu64 " times and %" PRIu64 " steps, not once and one\n",
                b.makeedge - a.makeedge, moved);
        exit(1);
    }
    *step = st;
    return e;
}

/* An exact value of the oracle header, or its double, as a weight of the session's table: 0 within 1e-12 on floats, as BD1's callers do. */
static EVBDD_WGT
ca_q8_weight(bool exact, lgq8_t x, lgo_cx z)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        if (!exact) {
            fprintf(stderr, "ca_q8_weight: a value outside Q(zeta_8) asked for on exact weights\n");
            exit(1);
        }
        long num[4];
        unsigned long den[4];
        lgq8_qisq2(x, num, den);
        return qisq2_lookup(num[0], den[0], num[1], den[1], num[2], den[2], num[3], den[3]);
    }
    if (hypot(z.re, z.im) < 1e-12) return EVBDD_ZERO;
    return complex_lookup(z.re, z.im);
}

/*
 * The direct build of the fixtures, and of design 7.6: the edge read at `level` of the amplitudes w of the n
 * qubits (the oracle's order), restricted to the prefix y of `level` bits, by one MakeEdge per prefix, low half
 * first; the step of each call into dec[2^level - 1 + y] where dec is not NULL. A plain recursion on the calling
 * worker, so each step is read from its block (design 7.5).
 */
static LIMDD
ca_direct(const lgs_session_t *S, const EVBDD_WGT *w, uint32_t level, uint64_t y, uint8_t *dec)
{
    if (level == S->n) return w[y] == EVBDD_ZERO ? limdd_zero_edge() : limdd_bundle(glimdd_lim_scalar(w[y]), LIMDD_TERMINAL);
    const LIMDD lo = ca_direct(S, w, level + 1, 2 * y, dec), hi = ca_direct(S, w, level + 1, 2 * y + 1, dec);
    int step = -1;
    const LIMDD e = ca_makeedge(level, lo, hi, &step);
    if (dec != NULL) dec[(UINT64_C(1) << level) - 1 + y] = (uint8_t)step;
    return e;
}

/* BD1's callback on amplitudes kept as weights, in the oracle's order: bit j of y is qubit j, which lgs_rev turns round. */
typedef struct {
    const EVBDD_WGT *w;
    uint32_t n;
} ca_amps_t;

static EVBDD_WGT
ca_amp_fn(uint64_t y, void *ctx)
{
    const ca_amps_t *A = (const ca_amps_t *)ctx;
    return A->w[lgs_rev(y, A->n)];
}

/*
 * BD1 on amplitudes kept as weights. Design 5 has the callback look a weight up at the leaf, so that no index is
 * held across a collection that remaps the weights; no part of this test collects, so the indices stay valid.
 */
static LIMDD
ca_bd1(const lgs_session_t *S, const EVBDD_WGT *w)
{
    ca_amps_t A = { w, S->n };
    return glimdd_from_amps(ca_amp_fn, &A);
}

/* BD1's callback on a state of the corpus: the weight looked up at the leaf, from the exact value or the double. */
static EVBDD_WGT
ca_corpus_fn(uint64_t y, void *ctx)
{
    const lgc_state_t *s = (const lgc_state_t *)((const void *const *)ctx)[0];
    const uint32_t n = *(const uint32_t *)((const void *const *)ctx)[1];
    const uint64_t yo = lgs_rev(y, n);
    return ca_q8_weight(s->exact, s->a[yo], s->z[yo]);
}

static LIMDD
ca_bd1_corpus(const lgs_session_t *S, const lgc_state_t *s)
{
    const void *ctx[2] = { s, &S->n };
    return glimdd_from_amps(ca_corpus_fn, (void *)ctx);
}

/* The weights of a state of the corpus, in the oracle's order. */
static void
ca_corpus_weights(const lgs_session_t *S, const lgc_state_t *s, EVBDD_WGT *w)
{
    for (uint64_t y = 0; y < (UINT64_C(1) << S->n); y++) w[y] = ca_q8_weight(s->exact, s->a[y], s->z[y]);
}

/* Whether e denotes the dense vector v (the oracle's order), within 1e-9 of its norm. */
static bool
ca_denotes(const lgs_session_t *S, LIMDD e, const lgo_cx *v)
{
    lgo_cx got[LGO_MAX_DIM];
    lgs_dense(e, S->n, got);
    const uint32_t N = UINT32_C(1) << S->n;
    return lgo_vequal(got, v, N, 1e-9 * fmax(1.0, lgo_vnorm(v, N)));
}

/* The state of the node t at var on its n - var qubits, read through (I, t) with the qubits above var 0, in the oracle's order. */
static void
ca_node_state(const lgs_session_t *S, LIMDD_TARG t, lgo_cx *v)
{
    const uint32_t var = t == LIMDD_TERMINAL ? S->n : limdd_node_var(t), m = S->n - var;
    const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, t);
    for (uint64_t y = 0; y < (UINT64_C(1) << m); y++) v[y] = lgs_amp(e, S->n, y);
}

/* The distinct nodes an edge reaches, children first, into a list the caller keeps (a walk of one session). */
typedef struct {
    LIMDD_TARG *t;
    size_t n, cap;
} ca_nodes_t;

static bool
ca_nodes_has(const ca_nodes_t *L, LIMDD_TARG t)
{
    for (size_t i = 0; i < L->n; i++)
        if (L->t[i] == t) return true;
    return false;
}

static int
ca_nodes_walk(ca_nodes_t *L, LIMDD e)
{
    if (limdd_edge_is_zero(e)) return 0;
    const LIMDD_TARG t = limdd_target(e);
    if (t == LIMDD_TERMINAL || ca_nodes_has(L, t)) return 0;
    if (ca_nodes_walk(L, limdd_node_low(t)) || ca_nodes_walk(L, limdd_node_high(t))) return 1;
    if (L->n == L->cap) {
        L->cap = L->cap == 0 ? 64 : 2 * L->cap;
        L->t = (LIMDD_TARG *)realloc(L->t, L->cap * sizeof(LIMDD_TARG));
        test_assert(L->t != NULL);
    }
    L->t[L->n++] = t;
    return 0;
}

/* The sum of the steps of glimdd_stats_t over sessions, for CA11. */
static glimdd_stats_t ca11_sum;
static uint32_t ca11_sessions;

/* Adds the session's counters to CA11's sum: between operations, before the session's quit frees them. */
static void
ca11_add(void)
{
    glimdd_stats_t s;
    glimdd_stats_read(&s);
#define CA11_ADD(f) ca11_sum.f += s.f;
    GLIMDD_STATS_FIELDS(CA11_ADD)
#undef CA11_ADD
    ca11_sessions++;
}

/* --- Step T6: reading a diagram, what the parts share (design 4) ------------------------------------ */

/*
 * The amplitude of the edge e read at `level`, at the basis state y of its n - level qubits in the oracle's order
 * (qubit `level` the most significant bit of y). M1's limdd_eval (RD2) reads an edge at level 0; the qubits above
 * `level`, on which the label does not act, are 0 here, and it counts the levels 0 to level - 1 as skipped, which
 * under L2 puts (1 / sqrt 2)^level on every amplitude: that factor is taken off again.
 */
static lgo_cx
rd_amp(const lgs_session_t *S, LIMDD e, uint32_t level, uint64_t y)
{
    bool bits[64 * LIMDD_PAULI_WORDS];
    memset(bits, 0, sizeof(bits));
    const uint32_t m = S->n - level;
    for (uint32_t i = 0; i < m; i++) bits[level + i] = ((y >> (m - 1 - i)) & 1u) != 0;
    const complex_t c = weight_as_complex(limdd_eval(e, bits, S->n));
    const double up = limdd_l2_on ? pow(M_SQRT2, (double)level) : 1.0;
    return lgo_c((double)c.r * up, (double)c.i * up);
}

/* All 2^(n - level) amplitudes of e read at level, in the oracle's order. */
static void
rd_vec(const lgs_session_t *S, LIMDD e, uint32_t level, lgo_cx *v)
{
    for (uint64_t y = 0; y < (UINT64_C(1) << (S->n - level)); y++) v[y] = rd_amp(S, e, level, y);
}

/* The rows of RD1, RD3 and RD4 of a part, and what they met. */
typedef struct {
    ca_row_t cof, norm, prob;
    uint64_t cof_calls, cof_skipped, cof_node;
    double rtol;                        /* the tolerance, relative to the larger of 1 and the vector's norm */
} rd_rows_t;

static void
rd_names(rd_rows_t *R, const char *part, double rtol)
{
    R->cof.part = R->norm.part = R->prob.part = part;
    R->cof.name = "RD1, the cofactors";
    R->norm.name = "RD3, the squared norm";
    R->prob.name = "RD4, the probability of a qubit";
    R->rtol = rtol;
}

/* The squared norm of v, on the qubits from level on, or (j >= 0) its mass on the basis states whose qubit j reads 1. */
static double
rd_mass(const lgo_cx *v, uint32_t n, uint32_t level, int j)
{
    double s = 0.0;
    for (uint32_t y = 0; y < (UINT32_C(1) << (n - level)); y++)
        if (j < 0 || (y & (UINT32_C(1) << (n - 1 - (uint32_t)j))) != 0) s += lgo_cnorm2(v[y]);
    return s;
}

/*
 * RD3 and RD4 on the edge e read at level, which denotes v on the qubits from level on: glimdd_norm_squared and
 * glimdd_prob_qubit_one read e at level 0, where each level above `level` holds |0> + |1>, of squared norm 2 (1
 * under L2), and a qubit above `level` holds half of the mass. The probability only without X (design 0.4).
 */
static void
rd_norm_prob(const lgs_session_t *S, rd_rows_t *R, LIMDD e, uint32_t level, const lgo_cx *v, bool prob, const char *what)
{
    const uint32_t n = S->n;
    const double up = limdd_l2_on ? 1.0 : ldexp(1.0, (int)level), nn = up * rd_mass(v, n, level, -1);
    const double tol = R->rtol * fmax(1.0, nn);
    const double got = glimdd_norm_squared(e);
    R->norm.cases++;
    if (fabs(got - nn) > tol)
        ca_fail(&R->norm, "(%u, %u, %u) %s, read at level %u: glimdd_norm_squared %.17g, the vector's %.17g", n, S->k, S->q, what, level, got, nn);
    if (!prob) return;
    for (uint32_t j = 0; j < n; j++) {
        const double want = j < level ? 0.5 * nn : up * rd_mass(v, n, level, (int)j);
        const double p = glimdd_prob_qubit_one(e, j);
        R->prob.cases++;
        if (fabs(p - want) > tol)
            ca_fail(&R->prob, "(%u, %u, %u) %s, read at level %u, qubit %u: glimdd_prob_qubit_one %.17g, the vector's %.17g", n, S->k, S->q, what,
                    level, j, p, want);
    }
}

/*
 * RD1 along every path: the edge x read at level denotes v; its cofactors at level must denote the two halves of v,
 * read at level + 1 (the note's lem:split), and so on down to the last qubit, through every level an edge skips.
 * Each cofactor goes through RD3 and RD4 as well, read at level 0 over the levels it skips above it.
 */
static void
rd_walk(const lgs_session_t *S, rd_rows_t *R, LIMDD x, uint32_t level, const lgo_cx *v, bool prob, const char *what)
{
    if (level == S->n) return;
    const uint32_t Nh = UINT32_C(1) << (S->n - level - 1);
    LIMDD x0 = 0, x1 = 0;
    glimdd_cofactors(x, level, &x0, &x1);
    R->cof_calls++;
    if (!limdd_edge_is_zero(x)) {
        if (limdd_level(limdd_target(x)) > level) R->cof_skipped++;
        else R->cof_node++;
    }
    lgo_cx g0[LGO_MAX_DIM], g1[LGO_MAX_DIM];
    rd_vec(S, x0, level + 1, g0);
    rd_vec(S, x1, level + 1, g1);
    const double tol = R->rtol * fmax(1.0, lgo_vnorm(v, 2 * Nh));
    R->cof.cases++;
    if (!lgo_vequal(g0, v, Nh, tol) || !lgo_vequal(g1, v + Nh, Nh, tol))
        ca_fail(&R->cof, "(%u, %u, %u) %s: the cofactors at level %u do not denote the two halves of the edge's state", S->n, S->k, S->q, what, level);
    rd_norm_prob(S, R, x0, level + 1, v, prob, what);
    rd_norm_prob(S, R, x1, level + 1, v + Nh, prob, what);
    rd_walk(S, R, x0, level + 1, v, prob, what);
    rd_walk(S, R, x1, level + 1, v + Nh, prob, what);
}

/* RD2, RD3, RD4 and RD1 on the edge e read at level, which must denote v; amp is the part's row of RD2. */
static void
rd_check(const lgs_session_t *S, rd_rows_t *R, ca_row_t *amp, LIMDD e, uint32_t level, const lgo_cx *v, bool prob, const char *what)
{
    const uint32_t N = UINT32_C(1) << (S->n - level);
    lgo_cx g[LGO_MAX_DIM];
    rd_vec(S, e, level, g);
    amp->cases++;
    if (!lgo_vequal(g, v, N, R->rtol * fmax(1.0, lgo_vnorm(v, N))))
        ca_fail(amp, "(%u, %u, %u) %s, read at level %u: limdd_eval does not give the vector", S->n, S->k, S->q, what, level);
    rd_norm_prob(S, R, e, level, v, prob, what);
    rd_walk(S, R, e, level, v, prob, what);
}

static int
rd_print(const rd_rows_t *R, const char *cof, const char *norm, const char *prob)
{
    int bad = 0;
    if (cof != NULL) bad |= ca_print(&R->cof, cof);
    if (norm != NULL) bad |= ca_print(&R->norm, norm);
    if (prob != NULL) bad |= ca_print(&R->prob, prob);
    return bad;
}

/* --- ca7 and ca4: the fixtures' states and MakeEdge records (lgm3_state, lgm3_mk; design 7.6) --------- */

typedef struct {
    ca_row_t root, counts, dec, dense, bd1, table, mkroot, mkdec, mkstate, fresh;
    uint32_t ci;
    bool states, mk;                    /* which records the cells' sessions read: ca7's, ca4's */
    uint64_t nstates, nmk, calls, steps[6], mksteps[6];
} cafx_ctx_t;

/*
 * The library's edge of a fixture's target r with label l, in *e: the zero edge for LGM3_ZERO. 1 if r is no target of
 * the cell (neither LGM3_LEAF nor on its node list; ca_cell_target says so), *e then the zero edge; 0 otherwise.
 */
static int
cafx_edge(const ca_cell_t *C, int16_t r, LIMDD_LIM l, LIMDD *e)
{
    *e = limdd_zero_edge();
    if (r == LGM3_ZERO) return 0;
    LIMDD_TARG t;
    uint32_t level;
    if (ca_cell_target(C, r, &t, &level)) return 1;
    *e = limdd_bundle(l, t);
    return 0;
}

/*
 * Whether e is the fixture's edge (l, r) read at level, in *same: by handle on exact weights, by target and value on
 * floats. 1 if r is no target of the cell (cafx_edge), *same then false; 0 otherwise.
 */
static int
cafx_same(const lgs_session_t *S, const ca_cell_t *C, LIMDD e, int16_t r, LIMDD_LIM l, uint32_t level, bool *same)
{
    *same = false;
    LIMDD want;
    if (cafx_edge(C, r, l, &want)) return 1;
    if (r == LGM3_ZERO) {
        *same = limdd_edge_is_zero(e);
        return 0;
    }
    if (S->backend == QISQ2_MAP) {
        *same = e == want;
        return 0;
    }
    if (limdd_edge_is_zero(e) || limdd_target(e) != limdd_target(want)) return 0;
    lgo_lim_t a, b;
    lgo_group_t G;
    ca_group(S, level, &G);
    if (ca_oracle(S, limdd_label(e), level, &a) || ca_oracle(S, l, level, &b)) return 0;
    *same = lgo_lim_eq(&G, &a, &b);
    return 0;
}

/*
 * A cell of the fixtures in a session of its own, its node list made by hand first (ca_cell_build). Then every
 * lgm3_state record by the direct build, MakeEdge per prefix: the root edge the record's (amps[y0] w_q^root_j
 * D(root_d) on the root's node), the per-level counts limdd_quasi_counts gives the record's stored and quasi,
 * and the step of every call the record's dec; the dense vector the amplitudes'; BD1 on the same amplitudes the
 * same edge. And every lgm3_mk record: MakeEdge on its two edges, labels not reduced, gives its root and its step,
 * and denotes |0>|low> + |1>|high>. A MakeEdge whose node is not on the list makes a node the hand did not:
 * the table holds the cell's nodes and no other at the end.
 */
static int
cafx_session(const lgs_session_t *S)
{
    cafx_ctx_t *X = (cafx_ctx_t *)S->ctx;
    const lgm3_cell_t *cell = &lgm3_cell[X->ci];
    ca_cell_t *C = (ca_cell_t *)malloc(sizeof(ca_cell_t));
    test_assert(C != NULL);
    if (ca_cell_build(C, S, cell)) return 1;
    test_assert(limdd_node_table_count() == cell->nnode);
    const uint32_t n = S->n, N = UINT32_C(1) << n;
    lgo_group_t G0;
    ca_group(S, 0, &G0);
    for (uint32_t ri = cell->state; X->states && ri < (uint32_t)cell->state + cell->nstate; ri++) {
        const lgm3_state_t *rec = &lgm3_state[ri];
        EVBDD_WGT w[LGO_MAX_DIM];
        lgo_cx v[LGO_MAX_DIM];
        int64_t y0 = -1;
        for (uint32_t y = 0; y < N; y++) {
            const uint16_t wi = lgm3_a[rec->amps + y];
            w[y] = ca_weight(wi);
            v[y] = ca_wvalue(wi);
            if (y0 < 0 && wi != 0) y0 = y;
        }
        uint8_t dec[LGO_MAX_DIM];
        memset(dec, 0xff, sizeof(dec));
        const LIMDD e = ca_direct(S, w, 0, 0, dec);
        X->nstates++;
        X->calls += N - 1;
        /* The root edge. */
        const LIMDD_LIM want = y0 < 0 ? LIMDD_LIM_ZERO
                                      : ca_label(S, 0, &lgm3_u8[rec->root_d], wgt_mul(ca_weight(lgm3_a[rec->amps + (uint32_t)y0]), glimdd_phase(rec->root_j)));
        X->root.cases++;
        bool same;
        if (cafx_same(S, C, e, rec->root, want, 0, &same))
            ca_fail(&X->root, "cell (%u, %u, %u), state %u (%s): the record's root %d is not a target of the cell, which has %u nodes", n, S->k, S->q, ri,
                    lgm3_family[rec->family], rec->root, C->nnode);
        else if (!same)
            ca_fail(&X->root, "cell (%u, %u, %u), state %u (%s): the root edge is not the record's", n, S->k, S->q, ri, lgm3_family[rec->family]);
        /* The counts. */
        size_t stored[4] = { 0 }, quasi[4] = { 0 };
        (void)limdd_quasi_counts(e, stored, quasi, n);
        X->counts.cases++;
        for (uint32_t i = 0; i < n; i++) {
            if (stored[i] != rec->stored[i] || quasi[i] != rec->quasi[i]) {
                ca_fail(&X->counts, "cell (%u, %u, %u), state %u: level %u has %zu stored and %zu quasi, the record %u and %u", n, S->k, S->q, ri, i,
                        stored[i], quasi[i], (unsigned)rec->stored[i], (unsigned)rec->quasi[i]);
                break;
            }
        }
        /* The step of every call. */
        X->dec.cases++;
        for (uint32_t c = 0; c + 1 < N; c++) {
            const uint8_t r = lgm3_u8[rec->dec + c];
            if (dec[c] < 6) X->steps[dec[c]]++;
            if (dec[c] != r) {
                ca_fail(&X->dec, "cell (%u, %u, %u), state %u: call %u ends in %s, the record's in %s", n, S->k, S->q, ri, c,
                        dec[c] < 6 ? ca_step_name[dec[c]] : "no step", r < 6 ? ca_step_name[r] : "no step");
                break;
            }
        }
        X->dense.cases++;
        if (!ca_denotes(S, e, v)) ca_fail(&X->dense, "cell (%u, %u, %u), state %u: the edge denotes another vector", n, S->k, S->q, ri);
        X->bd1.cases++;
        if (ca_bd1(S, w) != e) ca_fail(&X->bd1, "cell (%u, %u, %u), state %u: BD1 builds another edge than the direct build", n, S->k, S->q, ri);
    }
    for (uint32_t ri = cell->mk; X->mk && ri < (uint32_t)cell->mk + cell->nmk; ri++) {
        const lgm3_mk_t *rec = &lgm3_mk[ri];
        const uint32_t var = rec->var, lv = var + 1;
        LIMDD low, high;
        const char *missing = NULL;
        int16_t miss = 0;
        if (cafx_edge(C, rec->low, rec->low == LGM3_ZERO ? LIMDD_LIM_ZERO : ca_label(S, lv, &lgm3_u8[rec->low_d], ca_weight(rec->low_w)), &low)) {
            missing = "low";
            miss = rec->low;
        } else if (cafx_edge(C, rec->high, rec->high == LGM3_ZERO ? LIMDD_LIM_ZERO : ca_label(S, lv, &lgm3_u8[rec->high_d], ca_weight(rec->high_w)),
                             &high)) {
            missing = "high";
            miss = rec->high;
        }
        if (missing != NULL) {
            /* the record is not read: no MakeEdge, and nmk falls short of LGM3_N_MK */
            X->mkroot.cases++;
            ca_fail(&X->mkroot, "cell (%u, %u, %u), record %u at var %u: its %s %d is not a target of the cell, which has %u nodes", n, S->k, S->q, ri,
                    var, missing, miss, C->nnode);
            continue;
        }
        int step = -1;
        const LIMDD e = ca_makeedge(var, low, high, &step);
        X->nmk++;
        X->mksteps[step]++;
        X->mkdec.cases++;
        if (step != rec->dec)
            ca_fail(&X->mkdec, "cell (%u, %u, %u), record %u at var %u: MakeEdge ends in %s, the record's in %s", n, S->k, S->q, ri, var, ca_step_name[step],
                    rec->dec < 6 ? ca_step_name[rec->dec] : "no step");
        const LIMDD_LIM want = rec->root == LGM3_ZERO ? LIMDD_LIM_ZERO : ca_label(S, var, &lgm3_u8[rec->root_d], ca_weight(rec->root_w));
        X->mkroot.cases++;
        bool same;
        if (cafx_same(S, C, e, rec->root, want, var, &same))
            ca_fail(&X->mkroot, "cell (%u, %u, %u), record %u at var %u: the record's root %d is not a target of the cell, which has %u nodes", n, S->k, S->q, ri,
                    var, rec->root, C->nnode);
        else if (!same)
            ca_fail(&X->mkroot, "cell (%u, %u, %u), record %u at var %u: the root edge is not the record's", n, S->k, S->q, ri, var);
        /* The state: |0>|low> + |1>|high> on the n - var qubits, each read at var + 1. */
        lgo_group_t Gc, Gv;
        ca_group(S, lv, &Gc);
        ca_group(S, var, &Gv);
        lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM], want_v[LGO_MAX_DIM], got[LGO_MAX_DIM];
        memset(w0, 0, sizeof(w0));
        memset(w1, 0, sizeof(w1));
        for (int side = 0; side < 2; side++) {
            const LIMDD in = side == 0 ? low : high;
            if (limdd_edge_is_zero(in)) continue;
            lgo_lim_t A;
            if (ca_oracle(S, limdd_label(in), lv, &A)) return 1;
            lgo_cx lifted[LGO_MAX_DIM];
            ca_cell_lifted(C, side == 0 ? rec->low : rec->high, lv, lifted);
            lgo_apply(&Gc, &A, lifted, side == 0 ? w0 : w1);
        }
        memcpy(want_v, w0, Gc.N * sizeof(lgo_cx));
        memcpy(want_v + Gc.N, w1, Gc.N * sizeof(lgo_cx));
        memset(got, 0, sizeof(got));
        if (!limdd_edge_is_zero(e)) {
            lgo_lim_t R;
            if (ca_oracle(S, limdd_label(e), var, &R)) return 1;
            lgo_cx lifted[LGO_MAX_DIM];
            const LIMDD_TARG t = limdd_target(e);
            ca_node_state(S, t, lifted);
            lgo_cx up[LGO_MAX_DIM];
            const uint32_t lt = t == LIMDD_TERMINAL ? n : limdd_node_var(t);
            lgo_lift(lifted, (int)(n - lt), (int)(lt - var), up);
            lgo_apply(&Gv, &R, up, got);
        }
        X->mkstate.cases++;
        if (!lgo_vequal(got, want_v, Gv.N, 1e-9 * fmax(1.0, lgo_vnorm(want_v, Gv.N))))
            ca_fail(&X->mkstate, "cell (%u, %u, %u), record %u at var %u: the edge does not denote |0>|low> + |1>|high>", n, S->k, S->q, ri, var);
    }
    X->table.cases++;
    if (limdd_node_table_count() != cell->nnode)
        ca_fail(&X->table, "cell (%u, %u, %u): %zu nodes in the table, the cell's list %u", n, S->k, S->q, limdd_node_table_count(),
                (unsigned)cell->nnode);
    ca11_add();
    free(C);
    return 0;
}

/*
 * CA5's fresh session (design 7.1): each state record of a cell built alone in a node table of its own, which then
 * holds the nodes the state reaches and nothing else, so that a node interned before the skip test shows: the
 * table's count is the sum of the record's stored counts. The node table is made anew by a quit and an init of the
 * same spec on the session's workers, as t0counters does.
 */
static int
cafx_fresh_session(const lgs_session_t *S)
{
    cafx_ctx_t *X = (cafx_ctx_t *)S->ctx;
    const lgm3_cell_t *cell = &lgm3_cell[X->ci];
    const uint32_t N = UINT32_C(1) << S->n;
    for (uint32_t ri = cell->state; ri < (uint32_t)cell->state + cell->nstate; ri++) {
        const lgm3_state_t *rec = &lgm3_state[ri];
        t0_session_again(S);
        EVBDD_WGT w[LGO_MAX_DIM];
        for (uint32_t y = 0; y < N; y++) w[y] = ca_weight(lgm3_a[rec->amps + y]);
        (void)ca_direct(S, w, 0, 0, NULL);
        size_t want = 0;
        for (uint32_t i = 0; i < S->n; i++) want += rec->stored[i];
        X->fresh.cases++;
        if (limdd_node_table_count() != want)
            ca_fail(&X->fresh, "cell (%u, %u, %u), state %u alone in a fresh table: %zu nodes, the state reaches %zu", S->n, S->k, S->q, ri,
                    limdd_node_table_count(), want);
    }
    return 0;
}

/* Every cell of the fixtures in a session of its own, reading the records X asks for; ca7's also in fresh tables. */
static int
cafx_cells(cafx_ctx_t *X)
{
    X->root.part = X->counts.part = X->dec.part = X->dense.part = X->bd1.part = X->table.part = X->fresh.part = X->states ? "ca7" : "ca4";
    X->mkroot.part = X->mkdec.part = X->mkstate.part = "ca4";
    X->root.name = "lgm3_state's root edges";
    X->counts.name = "lgm3_state's per-level counts";
    X->dec.name = "lgm3_state's steps";
    X->dense.name = "lgm3_state's vectors";
    X->bd1.name = "BD1 on lgm3_state";
    X->table.name = "the cells' node tables";
    X->fresh.name = "a state alone in a fresh table";
    X->mkroot.name = "lgm3_mk's root edges";
    X->mkdec.name = "lgm3_mk's steps";
    X->mkstate.name = "lgm3_mk's states";
    for (uint32_t ci = 0; ci < LGM3_N_CELL; ci++) {
        const lgm3_cell_t *cell = &lgm3_cell[ci];
        X->ci = ci;
        lgs_session_t S = lgs_session_of(cell->n, cell->k, cell->q, 8 % cell->q == 0 ? QISQ2_MAP : COMP_HASHMAP, cafx_session);
        S.workers = 1;
        S.ctx = X;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "%s: cell (n, k, q) = (%u, %u, %u)\n", X->table.part, cell->n, cell->k, cell->q);
            return 1;
        }
        if (!X->states) continue;
        S.fn = cafx_fresh_session;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "ca7: cell (n, k, q) = (%u, %u, %u), fresh tables\n", cell->n, cell->k, cell->q);
            return 1;
        }
    }
    return 0;
}

/* CA7's reading of lgm3_state, with what CA2 (the steps), CA5 (equal edges, the fresh table) and CA6 (the counts) read of it. */
static int
ca7_fixtures(void)
{
    cafx_ctx_t X;
    memset(&X, 0, sizeof(X));
    X.states = true;
    if (cafx_cells(&X)) return 1;
    printf("ca7: lgm3_state, %" PRIu64 " records on %d cells, each cell's nodes made by hand first: %" PRIu64 " MakeEdge calls of the direct"
           " build, ending in ME1 %" PRIu64 ", ME2 %" PRIu64 " and %" PRIu64 ", ME3 %" PRIu64 ", ME6 %" PRIu64 ", ME7 %" PRIu64 "\n",
           X.nstates, LGM3_N_CELL, X.calls, X.steps[0], X.steps[1], X.steps[2], X.steps[3], X.steps[4], X.steps[5]);
    int bad = 0;
    bad |= ca_print(&X.root, "the root edge (amps[y0] w_q^root_j D(root_d), root), by handle on exact weights, by value on floats (thm:canon)");
    bad |= ca_print(&X.counts, "limdd_quasi_counts = the record's stored and quasi, level by level (prop:counts, CA6)");
    bad |= ca_print(&X.dec, "every MakeEdge call of the direct build ends in the record's step (CA2's decisions)");
    bad |= ca_print(&X.dense, "the edge denotes the amplitudes");
    bad |= ca_print(&X.bd1, "BD1 on the same amplitudes gives the same edge (CA5: equal states, equal edges)");
    bad |= ca_print(&X.table, "after a cell's records the node table holds its node list and nothing else");
    bad |= ca_print(&X.fresh, "each state alone in a fresh node table: the table holds the nodes it reaches (CA5)");
    test_assert(X.nstates == LGM3_N_STATE);
    test_assert(bad == 0);
    return 0;
}

/* CA4's reading of lgm3_mk. */
static int
ca4_fixtures(void)
{
    cafx_ctx_t X;
    memset(&X, 0, sizeof(X));
    X.mk = true;
    if (cafx_cells(&X)) return 1;
    printf("ca4: lgm3_mk, %" PRIu64 " records, labels not reduced, each cell's nodes made by hand first: ending in ME1 %" PRIu64 ", ME2 %" PRIu64
           " and %" PRIu64 ", ME3 %" PRIu64 ", ME6 %" PRIu64 ", ME7 %" PRIu64 "\n",
           X.nmk, X.mksteps[0], X.mksteps[1], X.mksteps[2], X.mksteps[3], X.mksteps[4], X.mksteps[5]);
    int bad = 0;
    bad |= ca_print(&X.mkroot, "MakeEdge on labels not reduced gives the record's root edge, by handle on exact weights, by value on floats");
    bad |= ca_print(&X.mkdec, "and ends in the record's step");
    bad |= ca_print(&X.mkstate, "and denotes |0>|low> + |1>|high> on dense vectors");
    bad |= ca_print(&X.table, "after a cell's records the node table holds its node list and nothing else");
    test_assert(X.nmk == LGM3_N_MK);
    test_assert(bad == 0);
    return 0;
}

/* --- ca4: MakeEdge on arbitrary labels, against the direct build (CA4; thm:canon (d)) ------------------ */

typedef struct {
    ca_row_t state, direct, root, steps;
    uint32_t ncalls;                    /* the calls of the cell's session */
    uint64_t calls, coset_calls, steps_seen[6];
} ca4_ctx_t;

/* BD1's callback for a pool state of n - 1 qubits on the qubits 1 .. n - 1, its amplitudes kept as weights. */
static EVBDD_WGT
ca4_pool_fn(uint64_t y, void *ctx)
{
    const ca_amps_t *A = (const ca_amps_t *)ctx;
    return A->w[lgs_rev(y >> 1, A->n - 1)];
}

/* A random label read at level 1: digits in Z_q on two sets in five, a scalar of the alphabet, nonzero. */
static LIMDD_LIM
ca4_label(const lgs_session_t *S, uint64_t *seed)
{
    lgo_group_t G;
    ca_group(S, 1, &G);
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    for (int j = 0; j < G.M; j++) d[j] = ca_rng(seed) % 5 < 2 ? (uint8_t)(ca_rng(seed) % S->q) : 0;
    return ca_label(S, 1, d, ca_scalar(S, seed));
}

/* The vector of the edge e read at `level` on the n - level qubits below it: its label on its target's state, lifted. */
static int
ca4_vector(const lgs_session_t *S, LIMDD e, uint32_t level, lgo_cx *v)
{
    lgo_group_t G;
    ca_group(S, level, &G);
    memset(v, 0, G.N * sizeof(lgo_cx));
    if (limdd_edge_is_zero(e)) return 0;
    const LIMDD_TARG t = limdd_target(e);
    const uint32_t lt = t == LIMDD_TERMINAL ? S->n : limdd_node_var(t);
    lgo_cx tv[LGO_MAX_DIM], up[LGO_MAX_DIM];
    ca_node_state(S, t, tv);
    lgo_lift(tv, (int)(S->n - lt), (int)(lt - level), up);
    lgo_lim_t A;
    if (ca_oracle(S, limdd_label(e), level, &A)) return 1;
    lgo_apply(&G, &A, up, v);
    return 0;
}

/*
 * One cell: a pool of edges read at level 1, built by BD1 from random amplitudes over AL6, half of them sparse so
 * that their targets have stores, dead nodes among them; then MakeEdge at var 0 on two edges of the pool with
 * random labels times their own (not reduced), the same edge twice, or a zero edge. Each call: the edge denotes
 * |0>|low> + |1>|high> on dense vectors; it is, by handle, the edge BD1 builds from the same amplitudes, read from
 * the two inputs by limdd_eval (thm:canon (d)), so that an L* that leaves the state and the root's coset right but
 * is not the least is seen (me5a_lowonly, me5a_first_cell); where the group is small, its root label is the least
 * of its coset by brute force (def:snf). The steps ME2, ME3, ME6 and ME8 all occur, on labels not reduced.
 */
static int
ca4_session(const lgs_session_t *S)
{
    ca4_ctx_t *X = (ca4_ctx_t *)S->ctx;
    const uint32_t n = S->n, Nc = UINT32_C(1) << (n - 1), N = 2 * Nc;
    uint64_t seed = S->seed;
#define CA4_POOL 12
    LIMDD pool[CA4_POOL];
    for (int i = 0; i < CA4_POOL;) {
        EVBDD_WGT w[LGO_MAX_DIM];
        bool any = false;
        for (uint32_t y = 0; y < Nc; y++) {
            static const ca_value_t one = { 1, 1, 0, 1, 0, 1, 0, 1 }, minus = { -1, 1, 0, 1, 0, 1, 0, 1 }, im = { 0, 1, 0, 1, 1, 1, 0, 1 };
            if (i % 2 == 0) {
                w[y] = ca_value(&ca_alphabet[ca_rng(&seed) % CA_NALPHA]);
                if (ca_rng(&seed) % 6 == 0) w[y] = EVBDD_ZERO;
            } else {
                const uint64_t r = ca_rng(&seed) % 6;
                w[y] = r < 3 ? EVBDD_ZERO : ca_value(r == 3 ? &one : r == 4 ? &minus : &im);
            }
            any = any || w[y] != EVBDD_ZERO;
        }
        if (!any) continue;
        ca_amps_t A = { w, n };
        pool[i++] = RUN(glimdd_from_amps_task, 1, UINT64_C(0), ca4_pool_fn, &A);
    }
    lgo_group_t G0;
    ca_group(S, 0, &G0);
    const bool coset = G0.size <= (UINT64_C(1) << 14);
    for (uint32_t it = 0; it < X->ncalls; it++) {
        const LIMDD pa = pool[ca_rng(&seed) % CA4_POOL], pb = pool[ca_rng(&seed) % CA4_POOL];
        const LIMDD a = limdd_bundle(limdd_group->mul(ca4_label(S, &seed), limdd_label(pa)), limdd_target(pa));
        const uint64_t r = ca_rng(&seed) % 100;
        LIMDD low = a, high = r < 15 ? a : limdd_bundle(limdd_group->mul(ca4_label(S, &seed), limdd_label(pb)), limdd_target(pb));
        if (r >= 15 && r < 23) low = limdd_zero_edge();
        else if (r >= 23 && r < 31) high = limdd_zero_edge();
        int step = -1;
        const LIMDD got = ca_makeedge(0, low, high, &step);
        X->calls++;
        X->steps_seen[step]++;
        lgo_cx v0[LGO_MAX_DIM], v1[LGO_MAX_DIM], want[LGO_MAX_DIM], v[LGO_MAX_DIM];
        if (ca4_vector(S, low, 1, v0) || ca4_vector(S, high, 1, v1) || ca4_vector(S, got, 0, v)) return 1;
        memcpy(want, v0, Nc * sizeof(lgo_cx));
        memcpy(want + Nc, v1, Nc * sizeof(lgo_cx));
        X->state.cases++;
        if (!lgo_vequal(v, want, N, 1e-9 * fmax(1.0, lgo_vnorm(want, N))))
            ca_fail(&X->state, "(%u, %u, %u) call %u: the edge does not denote |0>|low> + |1>|high>", n, S->k, S->q, it);
        /* The direct build of the same amplitudes, read from the inputs by limdd_eval: bit j of a basis word is qubit j. */
        EVBDD_WGT direct[LGO_MAX_DIM];
        for (uint32_t y = 0; y < N; y++) {
            const uint64_t ylib = lgs_rev(y, n);
            bool bits[64 * LIMDD_PAULI_WORDS];
            for (uint32_t j = 0; j < n; j++) bits[j] = (ylib >> j) & 1u;
            const LIMDD in = (y & Nc) != 0 ? high : low;
            bits[0] = false;
            direct[y] = limdd_edge_is_zero(in) ? EVBDD_ZERO : limdd_eval(in, bits, n);
        }
        X->direct.cases++;
        if (ca_bd1(S, direct) != got) ca_fail(&X->direct, "(%u, %u, %u) call %u, %s: not the edge BD1 builds from the same amplitudes", n, S->k, S->q, it, ca_step_name[step]);
        if (coset && !limdd_edge_is_zero(got)) {
            const LIMDD_TARG t = limdd_target(got);
            const uint32_t lt = t == LIMDD_TERMINAL ? n : limdd_node_var(t);
            lgo_cx tv[LGO_MAX_DIM], up[LGO_MAX_DIM];
            ca_node_state(S, t, tv);
            lgo_lift(tv, (int)(n - lt), (int)lt, up);
            lgo_set_t St, cos;
            lgo_set_init(&St, &G0);
            lgo_set_init(&cos, &G0);
            lgo_stab(&G0, up, &St);
            lgo_lim_t R;
            if (ca_oracle(S, limdd_label(got), 0, &R)) return 1;
            lgo_coset(&R, &St, &cos);
            const lgo_lim_t mn = lgo_set_min(&cos);
            X->coset_calls++;
            X->root.cases++;
            if (!lgo_lim_eq(&G0, &R, &mn) && ca_fail(&X->root, "(%u, %u, %u) call %u: the root label is not the least of its coset", n, S->k, S->q, it))
                ca1_show(&G0, &R, &R, &mn);
            lgo_set_free(&St);
            lgo_set_free(&cos);
        }
    }
    ca11_add();
    return 0;
}

/* The cells of CA4's pool, all on exact weights: n = 3, and n >= 4 at k = 1 (design 7.1), with the calls of each. */
static const struct {
    uint32_t n, k, q, calls;
} ca4_cells[] = { { 3, 0, 2, 300 }, { 3, 1, 2, 300 }, { 3, 1, 4, 300 }, { 3, 0, 8, 300 }, { 4, 1, 2, 400 }, { 4, 1, 4, 400 }, { 5, 1, 2, 300 } };

static int
ca4(void)
{
    if (ca4_fixtures()) return 1;
    ca4_ctx_t X;
    memset(&X, 0, sizeof(X));
    X.state.part = X.direct.part = X.root.part = X.steps.part = "ca4";
    X.state.name = "the state";
    X.direct.name = "the direct build";
    X.root.name = "the root label";
    X.steps.name = "the steps";
    const bool full = ca_full_scale();
    for (size_t i = 0; i < sizeof(ca4_cells) / sizeof(ca4_cells[0]); i++) {
        lgs_session_t S = lgs_session_of(ca4_cells[i].n, ca4_cells[i].k, ca4_cells[i].q, QISQ2_MAP, ca4_session);
        S.ctx = &X;
        X.ncalls = full ? 4 * ca4_cells[i].calls : ca4_cells[i].calls;
        S.seed = UINT64_C(0xca4) * 1000 + i;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "ca4: cell (n, k, q) = (%u, %u, %u)\n", ca4_cells[i].n, ca4_cells[i].k, ca4_cells[i].q);
            return 1;
        }
    }
    printf("ca4: %" PRIu64 " MakeEdge calls on a pool of targets with dead nodes, labels not reduced, at the %s scale, ending in ME1 %" PRIu64
           ", ME2 %" PRIu64 " and %" PRIu64 ", ME3 %" PRIu64 ", ME6 %" PRIu64 ", ME7 %" PRIu64 "; %" PRIu64 " roots against the brute-force coset\n",
           X.calls, full ? "full" : "default", X.steps_seen[0], X.steps_seen[1], X.steps_seen[2], X.steps_seen[3], X.steps_seen[4],
           X.steps_seen[5], X.coset_calls);
    X.steps.cases = 4;
    if (X.steps_seen[1] + X.steps_seen[2] == 0 || X.steps_seen[3] == 0 || X.steps_seen[4] == 0 || X.steps_seen[5] == 0)
        ca_fail(&X.steps, "not every one of ME2, ME3, ME6 and ME8 occurred");
    int bad = 0;
    bad |= ca_print(&X.state, "the edge denotes |0>|low> + |1>|high> on dense vectors");
    bad |= ca_print(&X.direct, "it is, by handle, the edge BD1 builds from the same amplitudes (thm:canon (d))");
    bad |= ca_print(&X.root, "its root label is the least of its coset, where the group is small (def:snf)");
    bad |= ca_print(&X.steps, "ME2, ME3, ME6 and ME8 each occur on labels not reduced");
    test_assert(bad == 0);
    return 0;
}

/* --- ca2, ca5, ca6, ca7: states through MakeEdge against the oracle ------------------------------- */

/*
 * The rows of CA2, CA5, CA6 and CA7 on states given by their amplitudes, in one checker whose rows a part
 * switches on. Each state is built by the direct build (MakeEdge per prefix, each call's step read) and by BD1:
 *   dense      the edge denotes the amplitudes, and BD1 gives the same edge (equal states, equal edges);
 *   counts     limdd_quasi_counts = lgo_level_counts, level by level (prop:counts, CA6);
 *   skip       every call of the direct build skips its level (ME3 or ME6) iff the state of its prefix is
 *              skippable by lgo_skippable (lem:skipcond, lem:orbit, cor:stateprop), and by lgo_skippable_brute
 *              where its group is small (CA2); a skip by ME6 is L* = I exactly, so a skippable node whose L*
 *              missed I by an index would end in ME7 and fail here (lem:classI);
 *   stored     every node the edge reaches denotes a state that is not skippable, and none has two equal edges
 *              (thm:canon (b), CA5);
 *   orbit      over the states of a session, two have one root target iff lgo_equiv says they are equivalent
 *              (thm:canon (c), CA5), checked against one state per target, so that a pair is compared through
 *              the representatives; another support, or moduli that are not proportional, rule a pair out first,
 *              as a diagonal label keeps the support and scales every modulus by one |lambda|;
 *   rebuild    each state times a random diagonal label h, built again: the same target, and h^-1 times its
 *              root label, brought to its skip normal form on that target, is the state's own edge (CA5);
 *   lift       |+> (x) u for the states u on n - 1 qubits: its edge skips level 0 and lands on the target of
 *              u's edge read at level 1, and the lifts join the orbit row (lem:liftequiv, cor:levels; CA5);
 *   rd         (step T6) RD3 and RD4: glimdd_norm_squared and glimdd_prob_qubit_one of every qubit against the
 *              squared norm of the vector and its mass where the qubit reads 1 (CA7's rows of design 7.4).
 */
#define CAST_HASH (UINT32_C(1) << 16)       /* buckets of the orbit row's two chained tables */

typedef struct {
    ca_row_t dense, counts, skip, brute, stored, orbit, rebuild, lift;
    bool counts_on, skip_on, stored_on, orbit_on, rebuild_on, lift_on, rd_on;
    rd_rows_t rd;                       /* rd_on (step T6): RD3 and RD4 on each state, against its vector */
    uint64_t states, calls, skips, brute_calls, nodes, classes, equiv_calls, rebuilds, lifts;
    /*
     * The session's representatives for the orbit row, one per root target: vector, target and support, in two
     * chained tables, by target and by support (a diagonal label keeps the support, so equivalent states share it).
     */
    lgo_cx (*v)[LGO_MAX_DIM];
    LIMDD_TARG *t;
    uint32_t *support;
    int32_t *next_t, *next_s, *head_t, *head_s;
    uint32_t nv, cap;
} cast_ctx_t;

static bool
cast_zero(const lgo_cx *v, uint32_t N)
{
    return lgo_vnorm(v, N) <= 1e-12;
}

/* Whether |a| and |b| are proportional, entry by entry: a diagonal label scales every modulus by one |lambda|. */
static bool
cast_moduli(const lgo_cx *a, const lgo_cx *b, uint32_t N)
{
    const double na = lgo_vnorm(a, N), nb = lgo_vnorm(b, N);
    for (uint32_t y = 0; y < N; y++)
        if (fabs(lgo_cabs(a[y]) / na - lgo_cabs(b[y]) / nb) > 1e-9) return false;
    return true;
}

/* The support of v, as a mask of the basis states, and the bucket of a key. */
static uint32_t
cast_support(const lgo_cx *v, uint32_t N)
{
    const double tol = 1e-12 * lgo_vnorm(v, N);
    uint32_t m = 0;
    for (uint32_t y = 0; y < N; y++)
        if (lgo_cabs(v[y]) > tol) m |= UINT32_C(1) << y;
    return m;
}

static uint32_t
cast_bucket(uint64_t key)
{
    return (uint32_t)(lgs_mix(key) & (CAST_HASH - 1));
}

/* A new session: no representative. */
static void
cast_orbit_reset(cast_ctx_t *X)
{
    X->nv = 0;
    if (X->head_t == NULL) {
        X->head_t = (int32_t *)malloc(CAST_HASH * sizeof(int32_t));
        X->head_s = (int32_t *)malloc(CAST_HASH * sizeof(int32_t));
        if (X->head_t == NULL || X->head_s == NULL) {
            fprintf(stderr, "cast_orbit: out of memory\n");
            exit(1);
        }
    }
    memset(X->head_t, 0xff, CAST_HASH * sizeof(int32_t));
    memset(X->head_s, 0xff, CAST_HASH * sizeof(int32_t));
}

static void
cast_orbit_free(cast_ctx_t *X)
{
    free(X->v);
    free(X->t);
    free(X->support);
    free(X->next_t);
    free(X->next_s);
    free(X->head_t);
    free(X->head_s);
    X->v = NULL;
    X->t = NULL;
    X->support = NULL;
    X->next_t = X->next_s = X->head_t = X->head_s = NULL;
    X->nv = X->cap = 0;
}

/*
 * The orbit row: the state v with root target t. The representative of t, if t has one, must be equivalent to v
 * (so has v's support); a representative of another target with v's support and proportional moduli must not be.
 * As every state that joins a target is equivalent to its representative, that compares every pair.
 */
static void
cast_orbit(const lgs_session_t *S, cast_ctx_t *X, const lgo_group_t *G, const lgo_cx *v, LIMDD_TARG t, const char *what)
{
    const uint32_t N = G->N, sup = cast_support(v, N);
    bool joined = false;
    for (int32_t c = X->head_t[cast_bucket(t)]; c >= 0; c = X->next_t[c]) {
        if (X->t[c] != t) continue;
        joined = true;
        X->equiv_calls++;
        X->orbit.cases++;
        if (X->support[c] != sup || !cast_moduli(X->v[c], v, N) || !lgo_equiv(G, X->v[c], v, NULL))
            ca_fail(&X->orbit, "(%u, %u, %u) %s: the target of an earlier state, which is not equivalent to it", S->n, S->k, S->q, what);
    }
    for (int32_t c = X->head_s[cast_bucket(sup)]; c >= 0; c = X->next_s[c]) {
        if (X->support[c] != sup || X->t[c] == t || !cast_moduli(X->v[c], v, N)) continue;
        X->equiv_calls++;
        X->orbit.cases++;
        if (lgo_equiv(G, X->v[c], v, NULL))
            ca_fail(&X->orbit, "(%u, %u, %u) %s: equivalent to an earlier state, and another target", S->n, S->k, S->q, what);
    }
    if (joined) return;
    if (X->nv == X->cap) {
        X->cap = X->cap == 0 ? 64 : 2 * X->cap;
        X->v = (lgo_cx(*)[LGO_MAX_DIM])realloc(X->v, X->cap * sizeof(*X->v));
        X->t = (LIMDD_TARG *)realloc(X->t, X->cap * sizeof(LIMDD_TARG));
        X->support = (uint32_t *)realloc(X->support, X->cap * sizeof(uint32_t));
        X->next_t = (int32_t *)realloc(X->next_t, X->cap * sizeof(int32_t));
        X->next_s = (int32_t *)realloc(X->next_s, X->cap * sizeof(int32_t));
        if (X->v == NULL || X->t == NULL || X->support == NULL || X->next_t == NULL || X->next_s == NULL) {
            fprintf(stderr, "cast_orbit: out of memory\n");
            exit(1);
        }
    }
    const uint32_t c = X->nv++;
    memcpy(X->v[c], v, N * sizeof(lgo_cx));
    X->t[c] = t;
    X->support[c] = sup;
    X->next_t[c] = X->head_t[cast_bucket(t)];
    X->head_t[cast_bucket(t)] = (int32_t)c;
    X->next_s[c] = X->head_s[cast_bucket(sup)];
    X->head_s[cast_bucket(sup)] = (int32_t)c;
    X->classes++;
}

/* Whether lgo_skippable_brute's group (G modulo phase, every digit) is small enough to walk for each call. */
static bool
cast_brute_ok(const lgo_group_t *G)
{
    return G->enumerable && G->size <= 4096;
}

/* One state, its weights w and doubles v in the oracle's order, through the rows switched on; the edge to *out. */
static int
cast_state(const lgs_session_t *S, cast_ctx_t *X, const EVBDD_WGT *w, const lgo_cx *v, const char *what, LIMDD *out)
{
    const uint32_t n = S->n, N = UINT32_C(1) << n;
    uint8_t dec[LGO_MAX_DIM];
    memset(dec, 0xff, sizeof(dec));
    const LIMDD e = ca_direct(S, w, 0, 0, dec);
    *out = e;
    X->states++;
    X->dense.cases += 2;
    if (!ca_denotes(S, e, v)) ca_fail(&X->dense, "(%u, %u, %u) %s: the edge denotes another vector", n, S->k, S->q, what);
    if (ca_bd1(S, w) != e) ca_fail(&X->dense, "(%u, %u, %u) %s: BD1 builds another edge than the direct build", n, S->k, S->q, what);
    if (X->rd_on) rd_norm_prob(S, &X->rd, e, 0, v, true, what);
    if (X->counts_on && !cast_zero(v, N)) {
        int quasi_o[LGO_MAX_QUBITS], stored_o[LGO_MAX_QUBITS];
        lgo_level_counts((int)n, (int)S->k, (int)S->q, false, v, quasi_o, stored_o);
        size_t stored[LGO_MAX_QUBITS] = { 0 }, quasi[LGO_MAX_QUBITS] = { 0 };
        (void)limdd_quasi_counts(e, stored, quasi, n);
        X->counts.cases++;
        for (uint32_t i = 0; i < n; i++) {
            if (stored[i] != (size_t)stored_o[i] || quasi[i] != (size_t)quasi_o[i]) {
                ca_fail(&X->counts, "(%u, %u, %u) %s: level %u has %zu stored and %zu quasi, the oracle %d and %d", n, S->k, S->q, what, i, stored[i],
                        quasi[i], stored_o[i], quasi_o[i]);
                break;
            }
        }
        /* RD5's other count (design 4): limdd_level_counts, the nodes per level and in all, the terminal not counted. */
        size_t level[LGO_MAX_QUBITS] = { 0 }, total = 0;
        const size_t nodes = limdd_level_counts(e, level, n);
        X->counts.cases++;
        for (uint32_t i = 0; i < n; i++) total += (size_t)stored_o[i];
        for (uint32_t i = 0; i < n; i++) {
            if (level[i] != (size_t)stored_o[i]) {
                ca_fail(&X->counts, "(%u, %u, %u) %s: limdd_level_counts has %zu nodes at level %u, the oracle %d stored", n, S->k, S->q, what, level[i], i,
                        stored_o[i]);
                break;
            }
        }
        if (nodes != total) ca_fail(&X->counts, "(%u, %u, %u) %s: limdd_level_counts returns %zu nodes, the oracle %zu stored", n, S->k, S->q, what, nodes, total);
    }
    if (X->skip_on) {
        for (uint32_t i = 0; i < n; i++) {
            const uint32_t m = n - i, Nr = UINT32_C(1) << m;
            lgo_group_t G;
            lgo_group_init(&G, (int)m, (int)S->k, (int)S->q, false);
            for (uint32_t y = 0; y < (UINT32_C(1) << i); y++) {
                const uint8_t st = dec[(UINT32_C(1) << i) - 1 + y];
                const lgo_cx *s = v + (size_t)y * Nr;
                test_assert(st < 6);
                if (st == LGM3_ME_ZERO) {
                    test_assert(cast_zero(s, Nr));
                    continue;
                }
                const bool sk = st == LGM3_ME_EQUAL || st == LGM3_ME_SKIP, want = lgo_skippable(&G, s);
                X->calls++;
                X->skips += sk;
                X->skip.cases++;
                if (sk != want)
                    ca_fail(&X->skip, "(%u, %u, %u) %s: the call at level %u, prefix %u, ends in %s, and its state is %sskippable", n, S->k, S->q, what, i, y,
                            ca_step_name[st], want ? "" : "not ");
                if (cast_brute_ok(&G)) {
                    /* The call's decision against the definition as well; with the row above, lgo_skippable agrees with it. */
                    const bool brute = lgo_skippable_brute(&G, s);
                    X->brute_calls++;
                    X->brute.cases++;
                    if (sk != brute)
                        ca_fail(&X->brute, "(%u, %u, %u) %s: the call at level %u, prefix %u, ends in %s, and by lgo_skippable_brute its state is %sskippable"
                                " (lgo_skippable: %s)", n, S->k, S->q, what, i, y, ca_step_name[st], brute ? "" : "not ", want ? "skippable" : "not skippable");
                }
            }
        }
    }
    if (X->stored_on) {
        ca_nodes_t L;
        memset(&L, 0, sizeof(L));
        if (ca_nodes_walk(&L, e)) return 1;
        for (size_t i = 0; i < L.n; i++) {
            const LIMDD_TARG t = L.t[i];
            const uint32_t var = limdd_node_var(t);
            lgo_group_t G;
            lgo_group_init(&G, (int)(n - var), (int)S->k, (int)S->q, false);
            lgo_cx vt[LGO_MAX_DIM];
            ca_node_state(S, t, vt);
            X->nodes++;
            X->stored.cases++;
            if (lgo_skippable(&G, vt)) ca_fail(&X->stored, "(%u, %u, %u) %s: a node at var %u denotes a skippable state", n, S->k, S->q, what, var);
            if (limdd_node_low(t) == limdd_node_high(t)) ca_fail(&X->stored, "(%u, %u, %u) %s: a node at var %u has two equal edges", n, S->k, S->q, what, var);
        }
        free(L.t);
    }
    if (X->orbit_on && !limdd_edge_is_zero(e)) {
        lgo_group_t G;
        ca_group(S, 0, &G);
        cast_orbit(S, X, &G, v, limdd_target(e), what);
    }
    return 0;
}

/*
 * CA5's rebuild: the state times h = lambda D(d), lambda of the alphabet and d random digits on every set of
 * G(n, k, q), as weights through the session's own products: the same target, the vector h v, and h^-1 times the
 * new root label in its skip normal form on that target is the state's edge.
 */
static int
cast_rebuild(const lgs_session_t *S, cast_ctx_t *X, const EVBDD_WGT *w, const lgo_cx *v, LIMDD e, uint64_t *seed, const char *what)
{
    if (limdd_edge_is_zero(e)) return 0;
    const uint32_t n = S->n, N = UINT32_C(1) << n;
    lgo_group_t G;
    ca_group(S, 0, &G);
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    for (int j = 0; j < G.M; j++) d[j] = (uint8_t)(ca_rng(seed) % S->q);
    const EVBDD_WGT lambda = ca_value(&ca_alphabet[ca_rng(seed) % CA_NALPHA]);
    const complex_t lc = weight_as_complex(lambda);
    const lgo_lim_t ho = lgo_lim_make(&G, 0, d, lgo_c((double)lc.r, (double)lc.i));
    lgo_cx hv[LGO_MAX_DIM];
    lgo_apply(&G, &ho, v, hv);
    EVBDD_WGT hw[LGO_MAX_DIM];
    for (uint32_t y = 0; y < N; y++) hw[y] = wgt_mul(lambda, wgt_mul(glimdd_phase(lgo_fd(&G, d, y) % S->q), w[y]));
    const LIMDD e2 = ca_bd1(S, hw);
    X->rebuilds++;
    X->rebuild.cases += 3;
    if (limdd_edge_is_zero(e2) || limdd_target(e2) != limdd_target(e)) {
        ca_fail(&X->rebuild, "(%u, %u, %u) %s: h times the state lands on another target", n, S->k, S->q, what);
        return 0;
    }
    if (!ca_denotes(S, e2, hv)) ca_fail(&X->rebuild, "(%u, %u, %u) %s: the rebuild does not denote h times the state", n, S->k, S->q, what);
    const LIMDD_LIM H = ca_label(S, 0, d, lambda);
    const LIMDD_LIM back = limdd_group->mul(limdd_group->inverse(H), limdd_label(e2));
    if (glimdd_edge_canonical(0, limdd_bundle(back, limdd_target(e))) != e)
        ca_fail(&X->rebuild, "(%u, %u, %u) %s: h^-1 times the rebuild's root, in its skip normal form, is not the state's edge", n, S->k, S->q, what);
    return 0;
}

/* BD1's callback on a corpus state of n - 1 qubits on the qubits 1 .. n - 1: qubit 0, bit 0 of y, is left out. */
static EVBDD_WGT
cast_lift_fn(uint64_t y, void *ctx)
{
    const lgc_state_t *s = (const lgc_state_t *)((const void *const *)ctx)[0];
    const uint32_t n = *(const uint32_t *)((const void *const *)ctx)[1];
    const uint64_t yo = lgs_rev(y >> 1, n - 1);
    return ca_q8_weight(s->exact, s->a[yo], s->z[yo]);
}

/* CA5's lift row on a corpus state u of n - 1 qubits: |+> (x) u built at level 0, against u's edge read at level 1. */
static int
cast_lift(const lgs_session_t *S, cast_ctx_t *X, const lgc_state_t *u, const char *what)
{
    const uint32_t n = S->n, N = UINT32_C(1) << n;
    const void *ctx[2] = { u, &S->n };
    const LIMDD lifted = RUN(glimdd_from_amps_task, 0, UINT64_C(0), cast_lift_fn, (void *)ctx);
    const LIMDD at1 = RUN(glimdd_from_amps_task, 1, UINT64_C(0), cast_lift_fn, (void *)ctx);
    lgo_cx v[LGO_MAX_DIM];
    for (uint32_t y = 0; y < N; y++) v[y] = u->z[y & (N / 2 - 1)];
    X->lifts++;
    X->lift.cases += 2;
    if (limdd_edge_is_zero(lifted) || limdd_edge_is_zero(at1) || limdd_target(lifted) != limdd_target(at1) || limdd_level(limdd_target(lifted)) == 0) {
        ca_fail(&X->lift, "(%u, %u, %u) %s: |+> (x) u does not skip level 0 onto the target of u read at level 1", n, S->k, S->q, what);
        return 0;
    }
    if (!ca_denotes(S, lifted, v)) ca_fail(&X->lift, "(%u, %u, %u) %s: the lift denotes another vector", n, S->k, S->q, what);
    if (X->orbit_on) {
        lgo_group_t G;
        ca_group(S, 0, &G);
        cast_orbit(S, X, &G, v, limdd_target(lifted), what);
    }
    return 0;
}

/* The corpus of the session's n (and of n - 1 for the lifts), each state the session's backend can take, through the rows. */
static int
cast_corpus_session(const lgs_session_t *S)
{
    cast_ctx_t *X = (cast_ctx_t *)S->ctx;
    cast_orbit_reset(X);
    const bool exact = S->backend == QISQ2_MAP;
    lgc_state_t *C = (lgc_state_t *)calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
    test_assert(C != NULL);
    const size_t nc = lgc_corpus(S->n, S->seed, C);
    uint64_t seed = S->seed ^ UINT64_C(0x5ca1ab1e);
    for (size_t i = 0; i < nc; i++) {
        if (exact && !C[i].exact) continue;
        EVBDD_WGT w[LGO_MAX_DIM];
        ca_corpus_weights(S, &C[i], w);
        char what[64];
        snprintf(what, sizeof(what), "corpus state %zu (%s)", i, C[i].family);
        LIMDD e;
        if (cast_state(S, X, w, C[i].z, what, &e)) return 1;
        if (ca_bd1_corpus(S, &C[i]) != e) ca_fail(&X->dense, "(%u, %u, %u) %s: BD1 with lookups at the leaves builds another edge", S->n, S->k, S->q, what);
        if (X->rebuild_on && cast_rebuild(S, X, w, C[i].z, e, &seed, what)) return 1;
    }
    if (X->lift_on && S->n >= 3) {
        const size_t nl = lgc_corpus(S->n - 1, S->seed + 1, C);
        for (size_t i = 0; i < nl; i++) {
            if (exact && !C[i].exact) continue;
            char what[64];
            snprintf(what, sizeof(what), "lift of corpus state %zu (%s)", i, C[i].family);
            if (cast_lift(S, X, &C[i], what)) return 1;
        }
    }
    free(C);
    ca11_add();
    return 0;
}

/*
 * The cells the corpus runs on in CA2, CA5 and CA6: cells of the grid where the oracle's groups are small enough
 * for every state of the corpus; exact weights where q divides 8, floats at q = 3.
 */
typedef struct {
    uint32_t n, k, q;
} cast_cell_t;

static const cast_cell_t cast_cells[] = {
    { 2, 0, 2 }, { 2, 1, 2 }, { 2, 0, 4 }, { 2, 1, 8 }, { 2, 0, 3 }, { 3, 0, 1 }, { 3, 0, 2 }, { 3, 1, 2 }, { 3, 2, 2 },
    { 3, 0, 4 }, { 3, 1, 4 }, { 3, 0, 8 }, { 3, 1, 8 }, { 3, 0, 3 }, { 3, 1, 3 }, { 4, 0, 2 }, { 4, 1, 2 }, { 4, 0, 4 },
};

#define CAST_NCELL (sizeof(cast_cells) / sizeof(cast_cells[0]))

static void
cast_names(cast_ctx_t *X, const char *part)
{
    X->dense.part = X->counts.part = X->skip.part = X->brute.part = X->stored.part = X->orbit.part = X->rebuild.part = X->lift.part = part;
    X->dense.name = "the vector, and BD1";
    X->counts.name = "the per-level counts";
    X->skip.name = "the skip decisions";
    X->brute.name = "the skip decisions against lgo_skippable_brute";
    X->stored.name = "the stored nodes";
    X->orbit.name = "the orbit partition";
    X->rebuild.name = "the rebuild of h phi";
    X->lift.name = "the lifts";
    rd_names(&X->rd, part, 1e-9);
}

/* The corpus on every cell of cast_cells, in sessions on GLIMDD_TEST_WORKERS workers, through X's rows. */
static int
cast_corpus(cast_ctx_t *X, const char *part)
{
    cast_names(X, part);
    for (uint32_t i = 0; i < CAST_NCELL; i++) {
        const cast_cell_t *c = &cast_cells[i];
        lgs_session_t S = lgs_session_of(c->n, c->k, c->q, 8 % c->q == 0 ? QISQ2_MAP : COMP_HASHMAP, cast_corpus_session);
        S.ctx = X;
        S.seed = UINT64_C(20261111000) + i;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "%s: cell (n, k, q) = (%u, %u, %u)\n", part, c->n, c->k, c->q);
            return 1;
        }
    }
    cast_orbit_free(X);
    return 0;
}

/*
 * CA2's literals. exa:entangled: in G(1, 2), w = |01> + |10> + |11> on qubits 1 and 2, the node |0>w + |1> CZ w is
 * skippable though entangled: MakeEdge skips level 0, onto w's node, with the deposit ctl_0(Z_1 Z_2) Z_0, the root
 * label R[0]^1 R[0,1]^1 R[0,2]^1 (design 1.7). S|+>w (cor:orbit0): (|0> + i|1>) (x) w with w = |1> on qubit 1, at
 * k = 0, is skippable at q = 4, a skip onto w's node with R_4 on qubit 0, and not at q = 2, where i is no power of
 * w_q: there a node at level 0.
 */
static int
ca2_literal_session(const lgs_session_t *S)
{
    ca_row_t *R = (ca_row_t *)S->ctx;
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    R->cases++;
    int step = -1;
    if (S->k == 1) {
        /* w on qubits 1, 2: |01> + |10> + |11> = |0>|1> + |1>|+>. */
        const LIMDD_TARG z = limdd_makenode_flags(2, zero, one, glimdd_tflags(2, zero, one));
        const LIMDD w = ca_makeedge(1, limdd_bundle(LIMDD_LIM_IDENTITY, z), one, &step);
        test_assert(step == LGM3_ME_NODE && limdd_label(w) == LIMDD_LIM_IDENTITY);
        /* CZ_12 read at level 1, order (15) on qubits 1, 2: {1, 2}, {1}, {2}. */
        static const uint8_t cz[3] = { 1, 0, 0 };
        const LIMDD e = ca_makeedge(0, w, limdd_bundle(ca_label(S, 1, cz, EVBDD_ONE), limdd_target(w)), &step);
        /* At level 0 on three qubits: {0, 1}, {0, 2}, {1, 2}, {0}, {1}, {2}. */
        static const uint8_t dep[6] = { 1, 1, 0, 1, 0, 0 };
        const LIMDD_LIM want = ca_label(S, 0, dep, EVBDD_ONE);
        if (step != LGM3_ME_SKIP || limdd_target(e) != limdd_target(w) || limdd_label(e) != want)
            ca_fail(R, "exa:entangled: MakeEdge ends in %s, %s, with %s root label", step >= 0 ? ca_step_name[step] : "no step",
                    limdd_target(e) == limdd_target(w) ? "on w's node" : "not on w's node", limdd_label(e) == want ? "the deposit's" : "another");
        return 0;
    }
    const LIMDD_TARG t1 = limdd_makenode_flags(1, zero, one, glimdd_tflags(1, zero, one));
    const LIMDD high = limdd_bundle(glimdd_lim_scalar(qisq2_lookup(0, 1, 0, 1, 1, 1, 0, 1)), t1);
    const LIMDD e = ca_makeedge(0, limdd_bundle(LIMDD_LIM_IDENTITY, t1), high, &step);
    if (S->q == 4) {
        /* R_4 on qubit 0 read at level 0 on two qubits: {0}, {1}. */
        static const uint8_t r4[2] = { 1, 0 };
        if (step != LGM3_ME_SKIP || limdd_target(e) != t1 || limdd_label(e) != ca_label(S, 0, r4, EVBDD_ONE))
            ca_fail(R, "S|+>w at q = 4: MakeEdge ends in %s, not a skip onto w's node with the label R_4 on qubit 0",
                    step >= 0 ? ca_step_name[step] : "no step");
    } else if (step != LGM3_ME_NODE || limdd_level(limdd_target(e)) != 0) {
        ca_fail(R, "S|+>w at q = 2: MakeEdge ends in %s, not in a node at level 0", step >= 0 ? ca_step_name[step] : "no step");
    }
    return 0;
}

/*
 * CA2 whole (design 7.1): its reading of lgm3_r4 is ca2_r4's (step T4), and part ca2 runs both. Here: the skip decision of
 * every MakeEdge call of the corpus's direct builds against lgo_skippable and, where its group is small, against
 * lgo_skippable_brute; a skip by ME6 is L* = I exactly (lem:classI); U is checked on dense vectors through each
 * edge's vector (prop:deposit); and exa:entangled and S|+>w, literal.
 */
static int
ca2_makeedge(void)
{
    cast_ctx_t X;
    memset(&X, 0, sizeof(X));
    X.skip_on = true;
    if (cast_corpus(&X, "ca2")) return 1;
    ca_row_t lit = { "ca2", "the literals", 0, 0 };
    lgs_session_t S = lgs_session_of(3, 1, 2, QISQ2_MAP, ca2_literal_session);
    S.ctx = &lit;
    if (lgs_session_run(&S)) return 1;
    for (uint32_t q = 2; q <= 4; q += 2) {
        S = lgs_session_of(2, 0, q, QISQ2_MAP, ca2_literal_session);
        S.ctx = &lit;
        if (lgs_session_run(&S)) return 1;
    }
    printf("ca2: the corpus on %u cells, %" PRIu64 " states by the direct build and BD1, %" PRIu64 " MakeEdge calls on a nonzero state, %" PRIu64
           " of them skips; %" PRIu64 " also against lgo_skippable_brute\n",
           (unsigned)CAST_NCELL, X.states, X.calls, X.skips, X.brute_calls);
    int bad = 0;
    bad |= ca_print(&X.dense, "each edge denotes its state (U on dense vectors, prop:deposit), and BD1 gives the direct build's edge");
    bad |= ca_print(&X.skip, "a call skips its level (ME3 or ME6, the latter L* = I exactly) iff its state is skippable (lgo_skippable)");
    bad |= ca_print(&X.brute, "a call skips iff lgo_skippable_brute says its state is skippable, on those states");
    bad |= ca_print(&lit, "exa:entangled: a skip onto w's node, root R[0]^1 R[0,1]^1 R[0,2]^1; S|+>w skipped at q = 4, a node at q = 2");
    test_assert(X.skips > 0 && X.calls > X.skips && X.brute_calls > 0);
    test_assert(bad == 0);
    return 0;
}

/*
 * CA5: the corpus, the lifts of the corpus of one qubit less, and each state times a random diagonal label, in one
 * session per cell: equal states give equal edges (BD1 and the direct build), one target iff equivalent, the
 * rebuild of h phi, lem:liftequiv through the lifts, and no stored node skippable or with two equal edges. Its
 * fresh-table row is in ca7, on the fixtures' states.
 */
static int
ca5(void)
{
    cast_ctx_t X;
    memset(&X, 0, sizeof(X));
    X.stored_on = X.orbit_on = X.rebuild_on = X.lift_on = true;
    if (cast_corpus(&X, "ca5")) return 1;
    printf("ca5: the corpus on %u cells: %" PRIu64 " states, %" PRIu64 " lifts, %" PRIu64 " rebuilds of h phi; %" PRIu64 " targets in all,"
           " %" PRIu64 " pairs through lgo_equiv; %" PRIu64 " stored nodes\n",
           (unsigned)CAST_NCELL, X.states, X.lifts, X.rebuilds, X.classes, X.equiv_calls, X.nodes);
    int bad = 0;
    bad |= ca_print(&X.dense, "each edge denotes its state, and BD1 gives the direct build's edge (equal states, equal edges)");
    bad |= ca_print(&X.orbit, "two states have one root target iff lgo_equiv (thm:canon (c))");
    bad |= ca_print(&X.rebuild, "h phi lands on phi's target, and h^-1 times its root reduces to phi's edge");
    bad |= ca_print(&X.lift, "|+> (x) u skips level 0 onto u's target read at level 1 (lem:liftequiv)");
    bad |= ca_print(&X.stored, "no stored node skippable, none with two equal edges (thm:canon (b))");
    test_assert(X.rebuilds > 0 && X.lifts > 0 && X.nodes > 0 && X.equiv_calls > 0);
    test_assert(bad == 0);
    return 0;
}

/* CA6: limdd_quasi_counts = lgo_level_counts on the corpus; lgm3_state's counts are in ca7. */
static int
ca6(void)
{
    cast_ctx_t X;
    memset(&X, 0, sizeof(X));
    X.counts_on = true;
    if (cast_corpus(&X, "ca6")) return 1;
    printf("ca6: the corpus on %u cells, %" PRIu64 " states\n", (unsigned)CAST_NCELL, X.states);
    int bad = 0;
    bad |= ca_print(&X.dense, "each edge denotes its state, and BD1 gives the direct build's edge");
    bad |= ca_print(&X.counts, "stored and quasi of limdd_quasi_counts, and limdd_level_counts, = lgo_level_counts, level by level (prop:counts, RD5)");
    test_assert(bad == 0);
    return 0;
}

/* --- ca7: exhaustive alphabets (design 7.1, 7.3) ------------------------------------------------------ */

/*
 * Every nonzero vector of an alphabet on the cell's n qubits in one session, through every row of the checker:
 * AL12 at n = 1, AL6 at n = 2 and {0, 1} at n = 3 at the default scale; {0, 1, -1} at n = 3 and {0, 1} at n = 4 with
 * GLIMDD_TEST_SCALE=full. At q = 3, {0, 1, w_3, w_3^2, 2, i} at n = 1 and {0, 1, w_3} at n = 2 and 3. On Boolean
 * states the orbit row has nothing to compare, as their orbits are singletons (cor:bool).
 */
static int
ca7_session(const lgs_session_t *S)
{
    cast_ctx_t *X = (cast_ctx_t *)S->ctx;
    cast_orbit_reset(X);
    lgc_letter_t L[12];
    const int na = lgc_alphabet((int)S->seed, L);
    const uint32_t n = S->n, N = UINT32_C(1) << n;
    uint64_t total = 1;
    for (uint32_t y = 0; y < N; y++) total *= (uint64_t)na;
    EVBDD_WGT lw[12];
    for (int a = 0; a < na; a++) lw[a] = ca_q8_weight(L[a].exact, L[a].x, L[a].z);
    for (uint64_t code = 1; code < total; code++) {
        EVBDD_WGT w[LGO_MAX_DIM];
        lgo_cx v[LGO_MAX_DIM];
        uint64_t c = code;
        for (uint32_t y = 0; y < N; y++, c /= (uint64_t)na) {
            w[y] = lw[c % (uint64_t)na];
            v[y] = L[c % (uint64_t)na].z;
        }
        char what[64];
        snprintf(what, sizeof(what), "vector %" PRIu64 " of the alphabet", code);
        LIMDD e;
        if (cast_state(S, X, w, v, what, &e)) return 1;
    }
    ca11_add();
    return 0;
}

static int
ca7(void)
{
    cast_ctx_t X;
    memset(&X, 0, sizeof(X));
    X.counts_on = X.skip_on = X.stored_on = X.orbit_on = X.rd_on = true;
    cast_names(&X, "ca7");
    const bool full = ca_full_scale();
    uint64_t sessions = 0;
    for (uint32_t ci = 0; ci < LGM3_N_CELL; ci++) {
        const lgm3_cell_t *cell = &lgm3_cell[ci];
        const bool q3 = cell->q == 3;
        int which;
        if (cell->n == 1) which = q3 ? LGC_AL_Q3A : LGC_AL12;
        else if (cell->n == 2) which = q3 ? LGC_AL_Q3B : LGC_AL6;
        else if (cell->n == 3) which = q3 ? LGC_AL_Q3B : full ? LGC_AL3 : LGC_AL2;
        else if (full) which = LGC_AL2;
        else continue;
        lgs_session_t S = lgs_session_of(cell->n, cell->k, cell->q, 8 % cell->q == 0 ? QISQ2_MAP : COMP_HASHMAP, ca7_session);
        /* n = 4 Boolean makes 65534 nodes in one table (design 7.1, CA7). */
        if (cell->n == 4) S.node_t = (size_t)1 << 18;
        S.seed = (uint64_t)which;
        S.ctx = &X;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "ca7: cell (n, k, q) = (%u, %u, %u)\n", cell->n, cell->k, cell->q);
            return 1;
        }
        sessions++;
    }
    cast_orbit_free(&X);
    printf("ca7: exhaustive at the %s scale, %" PRIu64 " cells: %" PRIu64 " states, %" PRIu64 " MakeEdge calls on a nonzero state (%" PRIu64
           " skips), %" PRIu64 " stored nodes, %" PRIu64 " targets, %" PRIu64 " pairs through lgo_equiv\n",
           full ? "full" : "default", sessions, X.states, X.calls, X.skips, X.nodes, X.classes, X.equiv_calls);
    int bad = 0;
    bad |= ca_print(&X.dense, "each edge denotes its vector, and BD1 gives the direct build's edge");
    bad |= ca_print(&X.counts, "limdd_quasi_counts and limdd_level_counts = lgo_level_counts (CA6)");
    bad |= ca_print(&X.skip, "a call skips iff its state is skippable (CA2)");
    bad |= ca_print(&X.brute, "a call skips iff lgo_skippable_brute says its state is skippable");
    bad |= ca_print(&X.stored, "no stored node skippable or with two equal edges (CA5)");
    bad |= ca_print(&X.orbit, "one target iff equivalent (CA5)");
    bad |= rd_print(&X.rd, NULL, "glimdd_norm_squared = the vector's squared norm (RD3)",
                    "glimdd_prob_qubit_one of every qubit = the vector's mass where it reads 1 (RD4)");
    test_assert(bad == 0);
    return 0;
}

/* --- ca9's rows of step T5: floats through MakeEdge (design 3.5, 3.6) ----------------------------------- */

/*
 * The noise test of design 3.5, under low normalisation, each base state in a session of its own, so in a weight
 * table of its own: a noisy rebuild reaches the target of the noise-free state, and the same per-level counts. The
 * unit arm: amplitudes in <w_q> and 0, under relative noise up to 2e-11, which the snap to 1 of the clean decides.
 * The modulus-2 arm: amplitudes also 2 w_q^j, under noise of the phase alone, which the clean of residues decides.
 * Half the bases have every second amplitude the one before times a power of w_q, so that the last level skips.
 */
typedef struct {
    ca_row_t arm[2];
    uint64_t rebuilds[2];
    uint32_t base;                      /* the base of the session, the seed's */
    bool mod2;
} ca9n_ctx_t;

typedef struct {
    const lgo_cx *a;
    uint32_t n;
} ca9n_amps_t;

static EVBDD_WGT
ca9n_fn(uint64_t y, void *ctx)
{
    const ca9n_amps_t *A = (const ca9n_amps_t *)ctx;
    const lgo_cx a = A->a[lgs_rev(y, A->n)];
    return lgo_cabs(a) < 1e-12 ? EVBDD_ZERO : complex_lookup(a.re, a.im);
}

static double
ca9n_unit(uint64_t *seed)
{
    return (double)(ca_rng(seed) >> 11) / 9007199254740992.0;
}

static int
ca9n_session(const lgs_session_t *S)
{
    ca9n_ctx_t *X = (ca9n_ctx_t *)S->ctx;
    const uint32_t n = S->n, N = UINT32_C(1) << n, q = S->q;
    uint64_t seed = S->seed;
    lgo_cx al[40];
    int na = 0;
    for (uint32_t j = 0; j < q; j++) al[na++] = lgo_omega((long)q, (long)j);
    al[na++] = lgo_c(0.0, 0.0);
    if (X->mod2)
        for (uint32_t j = 0; j < q; j++) al[na++] = lgo_cscale(lgo_omega((long)q, (long)j), 2.0);
    lgo_cx base[LGO_MAX_DIM], noisy[LGO_MAX_DIM];
    for (uint32_t y = 0; y < N; y++) base[y] = al[ca_rng(&seed) % (uint64_t)na];
    const bool pairs = (ca_rng(&seed) & 1) != 0;
    const lgo_cx z = lgo_omega((long)q, (long)(ca_rng(&seed) % q));
    if (pairs)
        for (uint32_t y = 0; y < N; y += 2) base[y + 1] = lgo_cmul(z, base[y]);
    if (lgo_vnorm(base, N) == 0.0) {
        base[0] = lgo_c(1.0, 0.0);
        if (pairs) base[1] = z;
    }
    ca9n_amps_t A0 = { base, n };
    const LIMDD e0 = glimdd_from_amps(ca9n_fn, &A0);
    size_t s0[LGO_MAX_QUBITS] = { 0 }, q0[LGO_MAX_QUBITS] = { 0 };
    (void)limdd_quasi_counts(e0, s0, q0, n);
    const double m = 2e-11;
    for (int rep = 0; rep < 3; rep++) {
        for (uint32_t y = 0; y < N; y++) {
            const double er = (ca_rng(&seed) & 1 ? m : -m) * ca9n_unit(&seed), ei = (ca_rng(&seed) & 1 ? m : -m) * ca9n_unit(&seed);
            if (lgo_cabs(base[y]) == 0.0) noisy[y] = base[y];
            else if (X->mod2) noisy[y] = lgo_cmul(base[y], lgo_c(cos(ei), sin(ei)));
            else noisy[y] = lgo_cmul(base[y], lgo_c(1.0 + er, ei));
        }
        ca9n_amps_t A1 = { noisy, n };
        const LIMDD e1 = glimdd_from_amps(ca9n_fn, &A1);
        size_t s1[LGO_MAX_QUBITS] = { 0 }, q1[LGO_MAX_QUBITS] = { 0 };
        (void)limdd_quasi_counts(e1, s1, q1, n);
        const int arm = X->mod2 ? 1 : 0;
        X->rebuilds[arm]++;
        X->arm[arm].cases++;
        bool same = !limdd_edge_is_zero(e1) && limdd_target(e1) == limdd_target(e0);
        for (uint32_t i = 0; i < n; i++) same = same && s1[i] == s0[i] && q1[i] == q0[i];
        if (!same) ca_fail(&X->arm[arm], "(%u, %u, %u) base %u, rebuild %d: another target or other counts than the noise-free state", n, S->k, q, X->base, rep);
    }
    return 0;
}

/*
 * Caches tiny and large (design 1.5): the states of a cell built in a session with Sylvan's operation cache at
 * 2^20 entries and in one with 2^CA9_TINY_CACHE, sized apart from Sylvan's node table (limdd_gen_session.h's
 * cache), so small that an entry is evicted by the next one put: on exact weights equal digests (design 6.5), on
 * floats equal counts, as a result is a function of its key and a lossy cache only loses entries. The states:
 * the corpus, and random states over the q-th roots of unity and 0, half of them with a skippable top qubit,
 * whose MakeEdge calls meet one high label over one low child with other high children, and the same label and
 * stores at another level; a key that leaves such an input out meets another call's entry in the large cache,
 * and in the tiny one it is gone.
 */
#define CA9_TINY_CACHE 1
#define CA9C_RANDOM 64
#define CA9C_STATES (LGC_MAX_STATES + CA9C_RANDOM)

typedef struct {
    ca_row_t cache;
    uint64_t digest[CA9C_STATES];
    size_t counts[CA9C_STATES][LGO_MAX_QUBITS];
    bool second;
    uint64_t states;
} ca9c_ctx_t;

/* State i of a cell, its edge e, in the first run kept and in the second compared. */
static void
ca9c_state(const lgs_session_t *S, ca9c_ctx_t *X, size_t i, LIMDD e, const char *what)
{
    const bool exact = S->backend == QISQ2_MAP;
    size_t st[LGO_MAX_QUBITS] = { 0 }, qu[LGO_MAX_QUBITS] = { 0 };
    (void)limdd_quasi_counts(e, st, qu, S->n);
    const uint64_t dg = exact ? lgs_digest(e) : 0;
    if (!X->second) {
        X->digest[i] = dg;
        memcpy(X->counts[i], st, sizeof(st));
        return;
    }
    X->states++;
    X->cache.cases++;
    if (dg != X->digest[i] || memcmp(st, X->counts[i], sizeof(st)) != 0)
        ca_fail(&X->cache, "(%u, %u, %u) state %zu (%s): another %s with Sylvan's cache at 2^%d than at 2^20", S->n, S->k, S->q, i, what,
                exact ? "digest" : "count", CA9_TINY_CACHE);
}

static int
ca9c_session(const lgs_session_t *S)
{
    ca9c_ctx_t *X = (ca9c_ctx_t *)S->ctx;
    const bool exact = S->backend == QISQ2_MAP;
    lgc_state_t *C = (lgc_state_t *)calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
    test_assert(C != NULL);
    const size_t nc = lgc_corpus(S->n, S->seed, C);
    for (size_t i = 0; i < nc; i++) {
        if (exact && !C[i].exact) continue;
        ca9c_state(S, X, i, ca_bd1_corpus(S, &C[i]), C[i].family);
    }
    free(C);
    const uint32_t N = UINT32_C(1) << S->n, q = S->q;
    uint64_t seed = S->seed ^ UINT64_C(0xca9cca9cca9c);
    for (uint32_t r = 0; r < CA9C_RANDOM; r++) {
        EVBDD_WGT w[LGO_MAX_DIM];
        for (uint32_t y = 0; y < N; y++) {
            const uint32_t a = (uint32_t)(ca_rng(&seed) % (q + 1));
            w[y] = a == q ? EVBDD_ZERO : glimdd_phase(a);
        }
        if (r % 2 == 1) {
            /* Qubit 0 is the top bit of the oracle's order: the second half is w_q^z times the first. */
            const EVBDD_WGT z = glimdd_phase((uint32_t)(ca_rng(&seed) % q));
            for (uint32_t y = 0; y < N / 2; y++) w[N / 2 + y] = w[y] == EVBDD_ZERO ? EVBDD_ZERO : wgt_mul(z, w[y]);
        }
        ca9c_state(S, X, LGC_MAX_STATES + r, ca_bd1(S, w), r % 2 == 1 ? "random, skippable top qubit" : "random");
    }
    return 0;
}

/* The weight table's size, a smoke test (design 3.6): one state of floats at weight tables of 2^14 and 2^20. */
typedef struct {
    size_t counts[2][LGO_MAX_QUBITS];
    int run;
} ca9w_ctx_t;

static int
ca9w_session(const lgs_session_t *S)
{
    ca9w_ctx_t *X = (ca9w_ctx_t *)S->ctx;
    lgc_state_t *C = (lgc_state_t *)calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
    test_assert(C != NULL);
    const size_t nc = lgc_corpus(S->n, S->seed, C);
    size_t pick = 0;
    for (size_t i = 0; i < nc; i++)
        if (strcmp(C[i].family, "clifford+t") == 0) pick = i;
    const LIMDD e = ca_bd1_corpus(S, &C[pick]);
    size_t qu[LGO_MAX_QUBITS] = { 0 };
    (void)limdd_quasi_counts(e, X->counts[X->run], qu, S->n);
    free(C);
    return 0;
}

static int
ca9_makeedge(void)
{
    const bool full = ca_full_scale();
    /* The noise arms. */
    static const cast_cell_t ncells[] = { { 2, 0, 2 }, { 3, 0, 2 }, { 3, 0, 4 }, { 3, 1, 2 }, { 3, 0, 3 }, { 3, 1, 4 }, { 3, 0, 8 }, { 2, 0, 8 }, { 4, 0, 8 }, { 4, 1, 4 } };
    ca9n_ctx_t N;
    memset(&N, 0, sizeof(N));
    N.arm[0].part = N.arm[1].part = "ca9";
    N.arm[0].name = "the unit arm";
    N.arm[1].name = "the modulus-2 arm";
    const uint32_t bases = full ? 40 : 20;
    uint64_t sessions = 0;
    for (int arm = 0; arm < 2; arm++) {
        N.mod2 = arm == 1;
        for (size_t c = 0; c < sizeof(ncells) / sizeof(ncells[0]); c++) {
            for (uint32_t b = 0; b < bases; b++) {
                lgs_session_t S = lgs_session_of(ncells[c].n, ncells[c].k, ncells[c].q, COMP_HASHMAP, ca9n_session);
                S.ctx = &N;
                S.seed = UINT64_C(0x9e3779b9) * (1000 * (uint64_t)arm + 100 * c + b + 1);
                N.base = b;
                if (lgs_session_run(&S)) return 1;
                sessions++;
            }
        }
    }
    /* q = 3 end to end: the corpus at k = 1 and 2 through the checker's rows, on floats. */
    cast_ctx_t Q;
    memset(&Q, 0, sizeof(Q));
    Q.counts_on = Q.skip_on = Q.stored_on = Q.orbit_on = true;
    cast_names(&Q, "ca9");
    static const cast_cell_t q3cells[] = { { 3, 1, 3 }, { 3, 2, 3 } };
    for (size_t c = 0; c < 2; c++) {
        lgs_session_t S = lgs_session_of(q3cells[c].n, q3cells[c].k, 3, COMP_HASHMAP, cast_corpus_session);
        S.ctx = &Q;
        S.seed = UINT64_C(3000) + c;
        if (lgs_session_run(&S)) return 1;
    }
    cast_orbit_free(&Q);
    /* Caches tiny and large. */
    ca9c_ctx_t K;
    memset(&K, 0, sizeof(K));
    K.cache.part = "ca9";
    K.cache.name = "caches tiny and large";
    static const cast_cell_t ccells[] = { { 4, 1, 4 }, { 3, 1, 8 }, { 4, 1, 2 }, { 3, 1, 3 } };
    for (size_t c = 0; c < sizeof(ccells) / sizeof(ccells[0]); c++) {
        for (int run = 0; run < 2; run++) {
            lgs_session_t S = lgs_session_of(ccells[c].n, ccells[c].k, ccells[c].q, 8 % ccells[c].q == 0 ? QISQ2_MAP : COMP_HASHMAP, ca9c_session);
            S.ctx = &K;
            S.seed = UINT64_C(9000) + c;
            if (run == 0) S.sylvan = (size_t)1 << 20;
            else S.cache = (size_t)1 << CA9_TINY_CACHE;
            K.second = run == 1;
            if (lgs_session_run(&S)) return 1;
        }
    }
    /* The weight table's size, a smoke test. */
    ca9w_ctx_t W;
    memset(&W, 0, sizeof(W));
    for (int run = 0; run < 2; run++) {
        lgs_session_t S = lgs_session_of(4, 1, 4, COMP_HASHMAP, ca9w_session);
        S.ctx = &W;
        S.seed = UINT64_C(9900);
        S.wgt = S.wgt_max = (size_t)1 << (run == 0 ? 14 : 20);
        W.run = run;
        if (lgs_session_run(&S)) return 1;
    }
    const bool wsame = memcmp(W.counts[0], W.counts[1], sizeof(W.counts[0])) == 0;
    printf("ca9: the noise test at the %s scale, %" PRIu64 " sessions, a base each: %" PRIu64 " noisy rebuilds on the unit arm, %" PRIu64 " on the modulus-2 arm\n",
           full ? "full" : "default", sessions, N.rebuilds[0], N.rebuilds[1]);
    int bad = 0;
    bad |= ca_print(&N.arm[0], "relative noise up to 2e-11 on amplitudes in <w_q> and 0 reaches the noise-free target and counts (the snap to 1)");
    bad |= ca_print(&N.arm[1], "phase noise up to 2e-11 on amplitudes also 2 w_q^j reaches them (the clean of residues)");
    printf("ca9: q = 3 end to end, the corpus at (3, 1, 3) and (3, 2, 3), %" PRIu64 " states\n", Q.states);
    bad |= ca_print(&Q.dense, "q = 3: each edge denotes its state, and BD1 gives the direct build's edge");
    bad |= ca_print(&Q.counts, "q = 3: limdd_quasi_counts and limdd_level_counts = lgo_level_counts");
    bad |= ca_print(&Q.skip, "q = 3: a call skips iff its state is skippable");
    bad |= ca_print(&Q.stored, "q = 3: no stored node skippable");
    bad |= ca_print(&Q.orbit, "q = 3: one target iff equivalent");
    printf("ca9: caches: %" PRIu64 " states, of the corpus and random, at (4, 1, 4), (3, 1, 8), (4, 1, 2) and (3, 1, 3), Sylvan's operation"
           " cache at 2^20 entries and at 2^%d, apart from its node table\n",
           K.states, CA9_TINY_CACHE);
    bad |= ca_print(&K.cache, "equal digests on exact weights, equal counts on floats, with the large cache and the tiny one");
    printf("ca9: smoke, no gate item: a Clifford+T state at (4, 1, 4) on floats has %s per-level counts at weight tables of 2^14 and 2^20\n",
           wsame ? "the same" : "OTHER");
    test_assert(N.rebuilds[0] > 0 && N.rebuilds[1] > 0 && K.states > 0);
    test_assert(bad == 0);
    return 0;
}

/* --- ca8: reading a diagram against dense vectors (CA8; design 4, step T6) ------------------------------ */

/*
 * CA8 (design 7.1): RD1 to RD6 against dense vectors, at every level, the levels an edge skips included. RD2 is M1's
 * limdd_eval, which every row reads an edge through; RD5, limdd_quasi_counts and limdd_level_counts, is CA6's row
 * against lgo_level_counts (and CA7's on the alphabets). The rows:
 *   corpus     each state of the corpus of design 7.3, built by BD1, on the cells of ca8_cells: its edge denotes the
 *              state (RD2); glimdd_norm_squared and glimdd_prob_qubit_one of every qubit (RD3, RD4); the cofactors
 *              along every path, down to the last qubit, denote the halves (RD1), and each cofactor's norm and
 *              probabilities, read at level 0 over the levels it skips, are those of its half;
 *   fixtures   on every cell of the fixtures, its nodes made by hand (ca_cell_build): each node under a random
 *              label read at its own level and at level 0, so that the label has digits on sets that hold the level
 *              with other qubits, on a node and on a level skipped (the gt of lem:split, which k >= 1 makes nonzero);
 *              the same rows against the node's state lifted, under the label's oracle form;
 *   hand       nodes made by hand with arbitrary labels, a zero edge now and then, in a session with X (flags 0, as
 *              the canonical rules do not run there) and in one without: random labels read at every level from
 *              each node's up to 0, with X bits on the level read (a flip on a node exchanges its two edges) and on
 *              qubits the edge skips; the oracle with X (lgo_group_init(..., true)) gives the vectors; the
 *              probability only without X;
 *   dot        RD6: limdd_fprintdot of a known edge, a root label with digits on {0} and {0, 2} over a node at var 1,
 *              the whole text, the node named by its index as the dot names it.
 */
typedef struct {
    rd_rows_t rd;
    ca_row_t amp, dot;
    uint64_t states, fixture_edges, hand_edges, hand_nodes, flips_on_node, x_skipped;
    uint32_t ci;
} ca8_ctx_t;

/* The cells of the corpus rows: cast_cells, and two on floats where q divides 8. */
static const struct {
    uint32_t n, k, q;
    int backend;
} ca8_cells[] = {
    { 2, 0, 2, QISQ2_MAP }, { 2, 1, 2, QISQ2_MAP }, { 2, 0, 4, QISQ2_MAP }, { 2, 1, 8, QISQ2_MAP }, { 2, 0, 3, COMP_HASHMAP },
    { 3, 0, 1, QISQ2_MAP }, { 3, 0, 2, QISQ2_MAP }, { 3, 1, 2, QISQ2_MAP }, { 3, 2, 2, QISQ2_MAP }, { 3, 0, 4, QISQ2_MAP },
    { 3, 1, 4, QISQ2_MAP }, { 3, 0, 8, QISQ2_MAP }, { 3, 1, 8, QISQ2_MAP }, { 3, 0, 3, COMP_HASHMAP }, { 3, 1, 3, COMP_HASHMAP },
    { 4, 0, 2, QISQ2_MAP }, { 4, 1, 2, QISQ2_MAP }, { 4, 0, 4, QISQ2_MAP }, { 3, 1, 4, COMP_HASHMAP }, { 4, 1, 2, COMP_HASHMAP },
};

#define CA8_NCELL (sizeof(ca8_cells) / sizeof(ca8_cells[0]))

static int
ca8_corpus_session(const lgs_session_t *S)
{
    ca8_ctx_t *X = (ca8_ctx_t *)S->ctx;
    const bool exact = S->backend == QISQ2_MAP;
    lgc_state_t *C = (lgc_state_t *)calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
    test_assert(C != NULL);
    const size_t nc = lgc_corpus(S->n, S->seed, C);
    for (size_t i = 0; i < nc; i++) {
        if (exact && !C[i].exact) continue;
        char what[64];
        snprintf(what, sizeof(what), "corpus state %zu (%s)", i, C[i].family);
        const LIMDD e = ca_bd1_corpus(S, &C[i]);
        X->states++;
        rd_check(S, &X->rd, &X->amp, e, 0, C[i].z, true, what);
    }
    free(C);
    return 0;
}

/*
 * A random label read at level of G(k, q), with X bits if x: a random digit on each set in two, an X bit on each
 * qubit in two, a scalar of the alphabet times a power of w_q; *o its oracle form on G (the qubits level .. n - 1).
 */
static LIMDD_LIM
ca8_label(const lgs_session_t *S, uint32_t level, uint64_t *seed, bool x, const lgo_group_t *G, lgo_lim_t *o)
{
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    uint64_t key[LGO_MAX_SETS];
    glimdd_dig_t dig[LGO_MAX_SETS];
    uint32_t nd = 0;
    for (int j = 0; j < G->M; j++) {
        if ((ca_rng(seed) & 1) == 0) continue;
        d[j] = (uint8_t)(ca_rng(seed) % S->q);
        if (d[j] == 0) continue;
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        for (int i = 0; i < G->m; i++)
            if ((G->mask[j] & lgo_qubit_bit(G->m, i)) != 0) a.a[a.r++] = (uint8_t)(level + (uint32_t)i);
        key[nd] = glimdd_set_skey(&a);
        dig[nd] = (glimdd_dig_t)d[j];
        nd++;
    }
    glimdd_xmask_t xm;
    memset(&xm, 0, sizeof(xm));
    uint32_t xo = 0;
    for (int i = 0; x && i < G->m; i++) {
        if ((ca_rng(seed) & 1) == 0) continue;
        xo |= lgo_qubit_bit(G->m, i);
        glimdd_xmask_flip(&xm, level + (uint32_t)i);
    }
    const EVBDD_WGT w = ca_scalar(S, seed);
    const complex_t c = weight_as_complex(w);
    *o = lgo_lim_make(G, xo, d, lgo_c((double)c.r, (double)c.i));
    return glimdd_lim_make(&xm, nd, key, dig, w);
}

/* The fixtures' rows: each node of the cell under a random label read at its own level and at level 0. */
static int
ca8_fixture_session(const lgs_session_t *S)
{
    ca8_ctx_t *X = (ca8_ctx_t *)S->ctx;
    ca_cell_t *C = (ca_cell_t *)malloc(sizeof(ca_cell_t));
    test_assert(C != NULL);
    if (ca_cell_build(C, S, &lgm3_cell[X->ci])) return 1;
    uint64_t seed = S->seed;
    for (uint32_t i = 0; i < C->nnode; i++) {
        const uint32_t var = C->rec[i].var;
        for (int pass = 0; pass < 2; pass++) {
            const uint32_t l = pass == 0 ? var : 0;
            if (pass == 1 && var == 0) break;
            lgo_group_t G;
            ca_group(S, l, &G);
            lgo_lim_t Ao;
            const LIMDD_LIM A = ca8_label(S, l, &seed, false, &G, &Ao);
            lgo_cx up[LGO_MAX_DIM], v[LGO_MAX_DIM];
            lgo_lift(C->v[i], (int)(S->n - var), (int)(var - l), up);
            lgo_apply(&G, &Ao, up, v);
            char what[96];
            snprintf(what, sizeof(what), "fixture node %u (var %u) under a random label", i, var);
            X->fixture_edges++;
            rd_check(S, &X->rd, &X->amp, limdd_bundle(A, C->t[i]), l, v, true, what);
        }
    }
    free(C);
    return 0;
}

/* A node made by hand: its target, its var, and its state on the qubits from its var on (the oracle's order). */
typedef struct {
    LIMDD_TARG t;
    uint32_t var;
    lgo_cx v[LGO_MAX_DIM];
} ca8_node_t;

#define CA8_HAND_NODES 2                 /* nodes per var */
#define CA8_HAND_ROUNDS 6                /* diagrams per session */

/*
 * The hand-made rows: diagrams of CA8_HAND_NODES nodes per var, each node's edges on random targets below it, its
 * low edge (I, t) and its high edge under a random label (with X bits in a session with X), one zero edge in four
 * nodes; then every node and the terminal under a random label read at every level from its own up to 0.
 */
static int
ca8_hand_session(const lgs_session_t *S)
{
    ca8_ctx_t *X = (ca8_ctx_t *)S->ctx;
    const uint32_t n = S->n;
    uint64_t seed = S->seed;
    const LIMDD zero = limdd_zero_edge();
    for (int round = 0; round < CA8_HAND_ROUNDS; round++) {
        ca8_node_t *P = (ca8_node_t *)calloc(1 + CA8_HAND_NODES * LGO_MAX_QUBITS, sizeof(ca8_node_t));
        test_assert(P != NULL);
        P[0].t = LIMDD_TERMINAL;
        P[0].var = n;
        P[0].v[0] = lgo_c(1.0, 0.0);
        uint32_t np = 1;
        for (uint32_t var = n; var-- > 0;) {
            const uint32_t below = np, Nc = UINT32_C(1) << (n - var - 1);
            lgo_group_t Gc;
            lgo_group_init(&Gc, (int)(n - var - 1), (int)S->k, (int)S->q, S->x);
            for (int j = 0; j < CA8_HAND_NODES; j++) {
                ca8_node_t *N = &P[np];
                memset(N->v, 0, sizeof(N->v));
                N->var = var;
                const uint64_t r = ca_rng(&seed) % 8;
                LIMDD lo = zero, hi = zero;
                if (r != 0) {
                    const ca8_node_t *c = &P[ca_rng(&seed) % below];
                    lo = limdd_bundle(LIMDD_LIM_IDENTITY, c->t);
                    lgo_lift(c->v, (int)(n - c->var), (int)(c->var - var - 1), N->v);
                }
                if (r != 1) {
                    const ca8_node_t *c = &P[ca_rng(&seed) % below];
                    lgo_lim_t Ho;
                    const LIMDD_LIM H = ca8_label(S, var + 1, &seed, S->x, &Gc, &Ho);
                    hi = limdd_bundle(H, c->t);
                    lgo_cx up[LGO_MAX_DIM];
                    lgo_lift(c->v, (int)(n - c->var), (int)(c->var - var - 1), up);
                    lgo_apply(&Gc, &Ho, up, N->v + Nc);
                }
                if (lo == hi) continue;          /* two equal edges: no node */
                N->t = limdd_makenode_flags(var, lo, hi, S->x ? 0 : glimdd_tflags(var, lo, hi));
                X->hand_nodes++;
                np++;
            }
        }
        for (uint32_t i = 0; i < np; i++) {
            for (uint32_t l = 0; l <= P[i].var && l < n; l++) {
                lgo_group_t G;
                lgo_group_init(&G, (int)(n - l), (int)S->k, (int)S->q, S->x);
                lgo_lim_t Ao;
                const LIMDD_LIM A = ca8_label(S, l, &seed, S->x, &G, &Ao);
                lgo_cx up[LGO_MAX_DIM], v[LGO_MAX_DIM];
                lgo_lift(P[i].v, (int)(n - P[i].var), (int)(P[i].var - l), up);
                lgo_apply(&G, &Ao, up, v);
                if ((Ao.x & lgo_qubit_bit(G.m, 0)) != 0) {
                    if (P[i].var == l) X->flips_on_node++;
                    else X->x_skipped++;
                }
                char what[96];
                snprintf(what, sizeof(what), "%s, round %d, node %u (var %u)", S->x ? "with X" : "without X", round, i, P[i].var);
                X->hand_edges++;
                rd_check(S, &X->rd, &X->amp, limdd_bundle(A, P[i].t), l, v, !S->x, what);
            }
        }
        free(P);
    }
    return 0;
}

/* RD6: limdd_fprintdot of a known edge, the whole text; on floats, where a scalar prints with three decimals. */
static int
ca8_dot_session(const lgs_session_t *S)
{
    ca8_ctx_t *X = (ca8_ctx_t *)S->ctx;
    lgo_group_t G;
    ca_group(S, 0, &G);
    static const int q0[1] = { 0 }, q02[2] = { 0, 2 };
    const int s0 = lgo_set_index(&G, q0, 1), s02 = lgo_set_index(&G, q02, 2);
    test_assert(s0 >= 0 && s02 >= 0);
    uint8_t d[LGO_MAX_SETS], dh[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    memset(dh, 0, sizeof(dh));
    d[s0] = 3;
    d[s02] = 1;
    dh[0] = 2;                           /* at level 2 the one set is {2} */
    const LIMDD one = limdd_one_edge();
    const LIMDD hi = limdd_bundle(ca_label(S, 2, dh, complex_lookup(1.0, 0.0)), LIMDD_TERMINAL);
    const LIMDD_TARG t = limdd_makenode_flags(1, one, hi, glimdd_tflags(1, one, hi));
    const LIMDD e = limdd_bundle(ca_label(S, 0, d, complex_lookup(2.0, 0.0)), t);
    char *got = NULL;
    size_t len = 0;
    FILE *mem = open_memstream(&got, &len);
    test_assert(mem != NULL);
    limdd_fprintdot(mem, e, S->n);
    test_assert(fclose(mem) == 0);
    char want[1024];
    const unsigned long long ti = (unsigned long long)t;
    snprintf(want, sizeof(want),
             "digraph limdd {\n  rankdir=TB;\n  node [fontsize=10];\n  edge [fontsize=8];\n  root [shape=point];\n"
             "  root -> n%llu [label=\"2.000 * R4[0]^3 R4[0,2]^1\"];\n"
             "  n%llu [shape=circle, label=\"q1\"];\n"
             "  n%llu -> term [style=dashed, label=\"1.000 * I\"];\n"
             "  n%llu -> term [style=solid, label=\"1.000 * R4[2]^2\"];\n"
             "  term [shape=box, label=\"1\"];\n}\n",
             ti, ti, ti, ti);
    X->dot.cases++;
    if (strcmp(got, want) != 0 && ca_fail(&X->dot, "limdd_fprintdot printed another text"))
        fprintf(stderr, "ca8: it printed:\n%sca8: the test wants:\n%s", got, want);
    free(got);
    return 0;
}

static int
ca8(void)
{
    ca8_ctx_t X;
    memset(&X, 0, sizeof(X));
    rd_names(&X.rd, "ca8", 1e-9);
    X.amp.part = X.dot.part = "ca8";
    X.amp.name = "RD2, the amplitudes";
    X.dot.name = "RD6, the dot text";
    for (size_t i = 0; i < CA8_NCELL; i++) {
        lgs_session_t S = lgs_session_of(ca8_cells[i].n, ca8_cells[i].k, ca8_cells[i].q, ca8_cells[i].backend, ca8_corpus_session);
        S.ctx = &X;
        S.seed = UINT64_C(20261112000) + i;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "ca8: corpus cell (n, k, q) = (%u, %u, %u)\n", ca8_cells[i].n, ca8_cells[i].k, ca8_cells[i].q);
            return 1;
        }
    }
    const uint64_t corpus_calls = X.rd.cof_calls;
    for (uint32_t ci = 0; ci < LGM3_N_CELL; ci++) {
        const lgm3_cell_t *cell = &lgm3_cell[ci];
        X.ci = ci;
        lgs_session_t S = lgs_session_of(cell->n, cell->k, cell->q, 8 % cell->q == 0 ? QISQ2_MAP : COMP_HASHMAP, ca8_fixture_session);
        S.ctx = &X;
        S.seed = UINT64_C(0xca8) * 1000 + ci;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "ca8: fixture cell (n, k, q) = (%u, %u, %u)\n", cell->n, cell->k, cell->q);
            return 1;
        }
    }
    /* Nodes made by hand, with X and without, at (n, k, q) = (3, 1, 4), (4, 1, 2) and (3, 0, 2) on exact weights. */
    static const cast_cell_t hcells[] = { { 3, 1, 4 }, { 4, 1, 2 }, { 3, 0, 2 } };
    for (size_t c = 0; c < sizeof(hcells) / sizeof(hcells[0]); c++) {
        for (int x = 1; x >= 0; x--) {
            lgs_session_t S = lgs_session_of(hcells[c].n, hcells[c].k, hcells[c].q, QISQ2_MAP, ca8_hand_session);
            S.x = x == 1;
            S.ctx = &X;
            S.seed = UINT64_C(0x8a8d) * 100 + 10 * c + (uint64_t)x;
            if (lgs_session_run(&S)) {
                fprintf(stderr, "ca8: hand-made cell (n, k, q) = (%u, %u, %u)%s\n", hcells[c].n, hcells[c].k, hcells[c].q, x ? " with X" : "");
                return 1;
            }
        }
    }
    lgs_session_t D = lgs_session_of(3, 1, 4, COMP_HASHMAP, ca8_dot_session);
    D.ctx = &X;
    if (lgs_session_run(&D)) return 1;
    printf("ca8: %" PRIu64 " states of the corpus on %zu cells, %" PRIu64 " fixture nodes under random labels on %d cells, %" PRIu64
           " edges on %" PRIu64 " nodes made by hand (with X: %" PRIu64 " flips on a node, %" PRIu64 " X bits on a level skipped); %" PRIu64
           " cofactor calls (%" PRIu64 " of the corpus), %" PRIu64 " on a level skipped, %" PRIu64 " on a node\n",
           X.states, CA8_NCELL, X.fixture_edges, LGM3_N_CELL, X.hand_edges, X.hand_nodes, X.flips_on_node, X.x_skipped, X.rd.cof_calls,
           corpus_calls, X.rd.cof_skipped, X.rd.cof_node);
    int bad = 0;
    bad |= ca_print(&X.amp, "limdd_eval of each edge, read at its level, gives its vector (RD2)");
    bad |= rd_print(&X.rd, "the cofactors along every path, on a level skipped or a node, with X a flip, denote the two halves (RD1, lem:split)",
                    "glimdd_norm_squared of each edge and cofactor, read at level 0, = the vector's, 2 per level skipped above it (RD3)",
                    "glimdd_prob_qubit_one of every qubit, without X, = the vector's mass where it reads 1, half of it on a qubit above (RD4)");
    bad |= ca_print(&X.dot, "limdd_fprintdot prints the root label, the node and its two labels as wanted (RD6)");
    test_assert(X.flips_on_node > 0 && X.x_skipped > 0 && X.rd.cof_skipped > 0 && X.rd.cof_node > 0);
    test_assert(bad == 0);
    return 0;
}

/* --- ca10: L2 normalisation (CA10; E1, ME4b, ME9, design 4, step T6) -------------------------------------- */

/*
 * CA10 (design 7.1), on floats under L2, where every node denotes a state of norm 1 and the root's scalar carries the
 * norm (M1's limdd_set_l2, with E1's factor 1 for a node with a zero low edge). The rows:
 *   corpus     each state of the corpus of design 7.3, and three with chains of nodes whose low edge is zero
 *              (|1...1>, |01...1> and |1...1> + 3 |01...1>), on the cells of ca10_cells, in a session under L2 and in
 *              one under low normalisation: under L2 the checker's rows of CA2, CA5 and CA6 (the vector and BD1, the
 *              per-level counts against lgo_level_counts, the skip decisions, the stored nodes); the per-level counts
 *              those of low normalisation's session, state by state; the root's scalar of modulus the state's norm;
 *              every node the edge reaches of norm 1, by its vector read at its var and by glimdd_norm_squared; RD2,
 *              RD1, RD3 and RD4 as CA8 reads them;
 *   annih      ME4b on (n, k, q) = (2, 0, 2), one session per row, the edge by the direct build (the step of its call
 *              at level 0 read) and by BD1 (the same edge), on amplitudes above BD1's zero threshold of 1e-12: the
 *              ratio 1e-13 of the high branch (amplitudes 1e3 and 1e-10) is dropped, a dead high branch whose
 *              amplitudes read exactly 0, and the mirror ratio 1e13 drops the low branch; the ratio 1e-7 stays a
 *              node; the band itself, limdd_lim_float_tol() = 6.4e-11 against the merge tolerance 1e-12: the ratio
 *              1e-11 (1e3 and 1e-8) is dropped and 1e-10 (1e3 and 1e-7) stays; without L2 the ratio 1e-11 stays;
 *   noise      phase-only noise up to 2e-11, and images under a random diagonal label, reach the target of the
 *              noise-free state (design 3.5), each base state over {w_q^j} and 0 in a session of its own.
 */
#define CA10_EXTRA 3                     /* the chain states after the corpus */
#define CA10_STATES (LGC_MAX_STATES + CA10_EXTRA)

typedef struct {
    rd_rows_t rd;
    cast_ctx_t cast;
    ca_row_t amp, lowcounts, rootnorm, unit, annih, noise;
    size_t low[CA10_STATES][2][LGO_MAX_QUBITS];
    bool l2;
    uint64_t states, nodes, rebuilds, annih_rows;
} ca10_ctx_t;

static const cast_cell_t ca10_cells[] = { { 3, 0, 2 }, { 3, 1, 2 }, { 3, 0, 4 }, { 4, 0, 2 }, { 3, 0, 3 }, { 3, 0, 8 }, { 3, 0, 1 }, { 4, 1, 2 } };

#define CA10_NCELL (sizeof(ca10_cells) / sizeof(ca10_cells[0]))

/* The amplitudes, as doubles in the oracle's order, of state i of a cell: the corpus, then the chains. */
static void
ca10_state(uint32_t n, const lgc_state_t *C, size_t nc, size_t i, lgo_cx *v, const char **family)
{
    const uint32_t N = UINT32_C(1) << n;
    if (i < nc) {
        memcpy(v, C[i].z, N * sizeof(lgo_cx));
        *family = C[i].family;
        return;
    }
    const size_t c = i - nc;
    memset(v, 0, N * sizeof(lgo_cx));
    if (c != 1) v[N - 1] = lgo_c(1.0, 0.0);
    if (c != 0) v[N / 2 - 1] = lgo_c(c == 1 ? 1.0 : 3.0, 0.0);
    *family = "a chain of zero low edges";
}

/* A double as a weight of the float table, 0 below 1e-12 as BD1's callers do. */
static EVBDD_WGT
ca10_weight(lgo_cx z)
{
    return lgo_cabs(z) < 1e-12 ? EVBDD_ZERO : complex_lookup(z.re, z.im);
}

static int
ca10_corpus_session(const lgs_session_t *S)
{
    ca10_ctx_t *X = (ca10_ctx_t *)S->ctx;
    const uint32_t n = S->n, N = UINT32_C(1) << n;
    lgc_state_t *C = (lgc_state_t *)calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
    test_assert(C != NULL);
    const size_t nc = lgc_corpus(n, S->seed, C);
    test_assert(limdd_get_l2() == X->l2);
    for (size_t i = 0; i < nc + CA10_EXTRA; i++) {
        lgo_cx v[LGO_MAX_DIM];
        const char *family = NULL;
        ca10_state(n, C, nc, i, v, &family);
        EVBDD_WGT w[LGO_MAX_DIM];
        for (uint32_t y = 0; y < N; y++) w[y] = ca10_weight(v[y]);
        char what[64];
        snprintf(what, sizeof(what), "state %zu (%s)", i, family);
        size_t st[LGO_MAX_QUBITS] = { 0 }, qu[LGO_MAX_QUBITS] = { 0 };
        if (!X->l2) {
            /* Low normalisation: the counts, which the session under L2 then reads. */
            (void)limdd_quasi_counts(ca_bd1(S, w), st, qu, n);
            memcpy(X->low[i][0], st, sizeof(st));
            memcpy(X->low[i][1], qu, sizeof(qu));
            continue;
        }
        LIMDD e;
        if (cast_state(S, &X->cast, w, v, what, &e)) return 1;
        X->states++;
        (void)limdd_quasi_counts(e, st, qu, n);
        X->lowcounts.cases++;
        if (memcmp(st, X->low[i][0], sizeof(st)) != 0 || memcmp(qu, X->low[i][1], sizeof(qu)) != 0)
            ca_fail(&X->lowcounts, "(%u, %u, %u) %s: other per-level counts under L2 than under low normalisation", n, S->k, S->q, what);
        /* The root's scalar is the norm. */
        const double nv = lgo_vnorm(v, N);
        const complex_t r = weight_as_complex(limdd_group->weight(limdd_label(e)));
        const double rm = limdd_edge_is_zero(e) ? 0.0 : hypot((double)r.r, (double)r.i);
        X->rootnorm.cases++;
        if (fabs(rm - nv) > X->rd.rtol * fmax(1.0, nv))
            ca_fail(&X->rootnorm, "(%u, %u, %u) %s: the root's scalar has modulus %.17g, the state's norm is %.17g", n, S->k, S->q, what, rm, nv);
        /* Every node it reaches has norm 1: its own vector, read at its var, and glimdd_norm_squared of (I, t). */
        ca_nodes_t L;
        memset(&L, 0, sizeof(L));
        if (ca_nodes_walk(&L, e)) return 1;
        for (size_t j = 0; j < L.n; j++) {
            const LIMDD_TARG t = L.t[j];
            const uint32_t var = limdd_node_var(t);
            lgo_cx tv[LGO_MAX_DIM];
            rd_vec(S, limdd_bundle(LIMDD_LIM_IDENTITY, t), var, tv);
            const double dn = rd_mass(tv, n, var, -1), gn = glimdd_norm_squared(limdd_bundle(LIMDD_LIM_IDENTITY, t));
            X->nodes++;
            X->unit.cases++;
            if (fabs(dn - 1.0) > X->rd.rtol || fabs(gn - 1.0) > X->rd.rtol)
                ca_fail(&X->unit, "(%u, %u, %u) %s: a node at var %u has squared norm %.17g by its vector and %.17g by glimdd_norm_squared", n, S->k,
                        S->q, what, var, dn, gn);
        }
        free(L.t);
        rd_check(S, &X->rd, &X->amp, e, 0, v, true, what);
    }
    free(C);
    return 0;
}

/* One row of ME4b: its amplitudes on (2, 0, 2), the step of the call at level 0, and whether under L2. */
typedef struct {
    const char *what;
    double a[4];
    bool l2;
    int step;                           /* LGM3_ME_DEAD_HIGH, _DEAD_LOW or _NODE */
} ca10_annih_t;

static const ca10_annih_t ca10_annih_rows[] = {
    { "the ratio 1e-13 of the high branch (1e3, 1e-10) dropped", { 1e3, 1e3, 1e-10, -1e-10 }, true, LGM3_ME_DEAD_HIGH },
    { "the mirror ratio 1e13 drops the low branch", { 1e-10, -1e-10, 1e3, 1e3 }, true, LGM3_ME_DEAD_LOW },
    { "the ratio 1e-7 (1e3, 1e-4) stays", { 1e3, 1e3, 1e-4, -1e-4 }, true, LGM3_ME_NODE },
    { "the band: the ratio 1e-11 (1e3, 1e-8) dropped", { 1e3, 1e3, 1e-8, -1e-8 }, true, LGM3_ME_DEAD_HIGH },
    { "the band: the ratio 1e-10 (1e3, 1e-7) stays", { 1e3, 1e3, 1e-7, -1e-7 }, true, LGM3_ME_NODE },
    { "without L2 the ratio 1e-11 (1e3, 1e-8) stays", { 1e3, 1e3, 1e-8, -1e-8 }, false, LGM3_ME_NODE },
};

#define CA10_NANNIH (sizeof(ca10_annih_rows) / sizeof(ca10_annih_rows[0]))

static int
ca10_annih_session(const lgs_session_t *S)
{
    ca10_ctx_t *X = (ca10_ctx_t *)S->ctx;
    const ca10_annih_t *A = &ca10_annih_rows[S->seed];
    test_assert(limdd_get_l2() == A->l2);
    EVBDD_WGT w[4];
    for (uint32_t y = 0; y < 4; y++) w[y] = ca10_weight(lgo_c(A->a[y], 0.0));
    uint8_t dec[LGO_MAX_DIM];
    memset(dec, 0xff, sizeof(dec));
    const LIMDD e = ca_direct(S, w, 0, 0, dec);
    X->annih_rows++;
    X->annih.cases++;
    bool ok = ca_bd1(S, w) == e && dec[0] == A->step;
    for (uint32_t y = 0; y < 4; y++) {
        const lgo_cx g = lgs_amp(e, 2, y);
        const bool dropped = (A->step == LGM3_ME_DEAD_HIGH && y >= 2) || (A->step == LGM3_ME_DEAD_LOW && y < 2);
        if (dropped) ok = ok && g.re == 0.0 && g.im == 0.0;
        else ok = ok && fabs(g.re - A->a[y]) <= 1e-9 * fabs(A->a[y]) && fabs(g.im) <= 1e-9 * fabs(A->a[y]);
    }
    if (!ok)
        ca_fail(&X->annih, "%s: the call at level 0 ended in %s, wanted %s, or an amplitude reads otherwise, or BD1 built another edge", A->what,
                dec[0] < 6 ? ca_step_name[dec[0]] : "no step", ca_step_name[A->step]);
    return 0;
}

/* The noise row: one base state over {w_q^j} and 0, built free of noise, then twice under phase noise and twice as an image. */
static int
ca10_noise_session(const lgs_session_t *S)
{
    ca10_ctx_t *X = (ca10_ctx_t *)S->ctx;
    const uint32_t n = S->n, N = UINT32_C(1) << n, q = S->q;
    uint64_t seed = S->seed;
    lgo_cx base[LGO_MAX_DIM], v[LGO_MAX_DIM];
    for (uint32_t y = 0; y < N; y++) {
        const uint32_t a = (uint32_t)(ca_rng(&seed) % (q + 1));
        base[y] = a == q ? lgo_c(0.0, 0.0) : lgo_omega((long)q, (long)a);
    }
    if (lgo_vnorm(base, N) == 0.0) base[0] = lgo_c(1.0, 0.0);
    ca9n_amps_t A0 = { base, n };
    const LIMDD e0 = glimdd_from_amps(ca9n_fn, &A0);
    lgo_group_t G;
    ca_group(S, 0, &G);
    for (int rep = 0; rep < 2; rep++) {
        for (uint32_t y = 0; y < N; y++) {
            const double ei = (ca_rng(&seed) & 1 ? 2e-11 : -2e-11) * ca9n_unit(&seed);
            v[y] = lgo_cabs(base[y]) == 0.0 ? base[y] : lgo_cmul(base[y], lgo_c(cos(ei), sin(ei)));
        }
        ca9n_amps_t A1 = { v, n };
        const LIMDD e1 = glimdd_from_amps(ca9n_fn, &A1);
        /* An image under h = lambda D(d): lambda a power of w_q of modulus 1, 2, 1/2 or 5, a random digit on every set. */
        uint8_t d[LGO_MAX_SETS];
        memset(d, 0, sizeof(d));
        for (int j = 0; j < G.M; j++) d[j] = (uint8_t)(ca_rng(&seed) % q);
        static const double mod[4] = { 1.0, 2.0, 0.5, 5.0 };
        const lgo_cx lambda = lgo_cscale(lgo_omega((long)q, (long)(ca_rng(&seed) % q)), mod[ca_rng(&seed) % 4]);
        const lgo_lim_t h = lgo_lim_make(&G, 0, d, lambda);
        lgo_cx hv[LGO_MAX_DIM];
        lgo_apply(&G, &h, base, hv);
        ca9n_amps_t A2 = { hv, n };
        const LIMDD e2 = glimdd_from_amps(ca9n_fn, &A2);
        X->rebuilds += 2;
        X->noise.cases += 2;
        if (limdd_edge_is_zero(e1) || limdd_target(e1) != limdd_target(e0))
            ca_fail(&X->noise, "(%u, %u, %u) seed %" PRIu64 ", rebuild %d: phase noise reaches another target", n, S->k, q, S->seed, rep);
        if (limdd_edge_is_zero(e2) || limdd_target(e2) != limdd_target(e0))
            ca_fail(&X->noise, "(%u, %u, %u) seed %" PRIu64 ", rebuild %d: an image under a diagonal label reaches another target", n, S->k, q, S->seed,
                    rep);
    }
    return 0;
}

static int
ca10(void)
{
    ca10_ctx_t *X = (ca10_ctx_t *)calloc(1, sizeof(ca10_ctx_t));
    test_assert(X != NULL);
    rd_names(&X->rd, "ca10", 1e-8);
    X->cast.counts_on = X->cast.skip_on = X->cast.stored_on = true;
    cast_names(&X->cast, "ca10");
    X->amp.part = X->lowcounts.part = X->rootnorm.part = X->unit.part = X->annih.part = X->noise.part = "ca10";
    X->amp.name = "RD2 under L2, the amplitudes";
    X->lowcounts.name = "the counts as low normalisation";
    X->rootnorm.name = "the root's scalar";
    X->unit.name = "every node of norm 1";
    X->annih.name = "ME4b, confined annihilation";
    X->noise.name = "noise under L2";
    for (size_t i = 0; i < CA10_NCELL; i++) {
        for (int l2 = 0; l2 < 2; l2++) {
            lgs_session_t S = lgs_session_of(ca10_cells[i].n, ca10_cells[i].k, ca10_cells[i].q, COMP_HASHMAP, ca10_corpus_session);
            S.l2 = l2 == 1;
            X->l2 = S.l2;
            S.ctx = X;
            S.seed = UINT64_C(20261112100) + i;
            if (lgs_session_run(&S)) {
                fprintf(stderr, "ca10: cell (n, k, q) = (%u, %u, %u)%s\n", ca10_cells[i].n, ca10_cells[i].k, ca10_cells[i].q, S.l2 ? " under L2" : "");
                return 1;
            }
        }
    }
    for (size_t r = 0; r < CA10_NANNIH; r++) {
        lgs_session_t S = lgs_session_of(2, 0, 2, COMP_HASHMAP, ca10_annih_session);
        S.l2 = ca10_annih_rows[r].l2;
        S.ctx = X;
        S.seed = r;
        if (lgs_session_run(&S)) return 1;
    }
    static const cast_cell_t ncells[] = { { 3, 0, 2 }, { 3, 1, 2 }, { 3, 0, 4 } };
    uint64_t sessions = 0;
    for (size_t c = 0; c < sizeof(ncells) / sizeof(ncells[0]); c++) {
        for (uint32_t b = 0; b < 8; b++) {
            lgs_session_t S = lgs_session_of(ncells[c].n, ncells[c].k, ncells[c].q, COMP_HASHMAP, ca10_noise_session);
            S.l2 = true;
            S.ctx = X;
            S.seed = UINT64_C(0x10a10) * (100 * c + b + 1);
            if (lgs_session_run(&S)) return 1;
            sessions++;
        }
    }
    printf("ca10: under L2 on floats, %" PRIu64 " states (the corpus and the chains of zero low edges) on %zu cells, %" PRIu64 " nodes they reach, %" PRIu64
           " cofactor calls (%" PRIu64 " on a level skipped); %" PRIu64 " rows of ME4b; %" PRIu64 " rebuilds under noise in %" PRIu64 " sessions\n",
           X->states, CA10_NCELL, X->nodes, X->rd.cof_calls, X->rd.cof_skipped, X->annih_rows, X->rebuilds, sessions);
    int bad = 0;
    bad |= ca_print(&X->cast.dense, "under L2 each edge denotes its state, and BD1 gives the direct build's edge");
    bad |= ca_print(&X->cast.counts, "under L2 limdd_quasi_counts and limdd_level_counts = lgo_level_counts");
    bad |= ca_print(&X->lowcounts, "under L2 the per-level counts of low normalisation's session, state by state");
    bad |= ca_print(&X->cast.skip, "under L2 a call skips iff its state is skippable");
    bad |= ca_print(&X->cast.stored, "under L2 no stored node skippable or with two equal edges");
    bad |= ca_print(&X->rootnorm, "the root's scalar has the state's norm as its modulus");
    bad |= ca_print(&X->unit, "every node the edge reaches has norm 1, by its vector and by glimdd_norm_squared (E1)");
    bad |= ca_print(&X->amp, "limdd_eval of each edge gives its vector");
    bad |= rd_print(&X->rd, "under L2 the cofactors along every path denote the two halves (RD1)", "under L2 glimdd_norm_squared = the vector's (RD3)",
                    "under L2 glimdd_prob_qubit_one = the vector's mass where the qubit reads 1 (RD4)");
    bad |= ca_print(&X->annih, "ME4b drops a branch below the band of limdd_lim_float_tol() under L2 only, and keeps one above it");
    bad |= ca_print(&X->noise, "under L2 phase-only noise and images under a diagonal label reach the noise-free target");
    test_assert(X->nodes > 0 && X->rebuilds > 0 && X->annih_rows == CA10_NANNIH);
    test_assert(bad == 0);
    free(X);
    return 0;
}

/* --- ca11: step coverage (design 7.5) --------------------------------------------------------------------- */

/*
 * CA11: on the default grid, the fixtures' cells with their states and MakeEdge records and the corpus on the
 * cells of cast_cells, every counter of glimdd_stats_t is nonzero, summed over the sessions (each read before its
 * quit, between operations): every step of MakeEdge, R4, SN and the stores is reached by the gate's inputs, so a
 * step's cost check that reads 0 there is no check, and a step that never runs is seen.
 */
static int
ca11(void)
{
    memset(&ca11_sum, 0, sizeof(ca11_sum));
    ca11_sessions = 0;
    cafx_ctx_t F;
    memset(&F, 0, sizeof(F));
    F.states = F.mk = true;
    if (cafx_cells(&F)) return 1;
    cast_ctx_t X;
    memset(&X, 0, sizeof(X));
    if (cast_corpus(&X, "ca11")) return 1;
    int zero = 0;
    printf("ca11: %u sessions, the counters summed:", ca11_sessions);
#define CA11_PRINT(f)                                                                                                     \
    printf(" %s %" PRIu64, #f, ca11_sum.f);                                                                              \
    zero += ca11_sum.f == 0;
    GLIMDD_STATS_FIELDS(CA11_PRINT)
#undef CA11_PRINT
    printf("\n");
    if (zero != 0) {
        fprintf(stderr, "ca11: %d of the %d counters read 0 on the default grid\n", zero, (int)GLIMDD_STATS_COUNT);
        return 1;
    }
    printf("ca11: all %d counters of glimdd_stats_t nonzero on the default grid\n", (int)GLIMDD_STATS_COUNT);
    return 0;
}

/* --- ca14: no static written on the canonical form's path (design 6.2, 7.1; D90) ---------------------- */

/*
 * CA14 whole, its RD rows joined at step T6 (design 7.1): "no shared counter, no memo, no other mutable global"
 * (6.2), seen in the memory itself, as M2's part "statics" sees it for the stores (D90). Every writable segment of
 * the image that holds the library (here the test program, which links it, with Sylvan's, Lace's and this
 * program's statics) is copied after a warm-up, and the warm-up's operations repeat on its inputs, on the session's
 * one worker: MakeEdge on the corpus's direct builds, BD1 on the same amplitudes (M3's own tasks, whose marks under
 * ThreadSanitizer live in their frames), glimdd_edge_canonical on each root edge, R4 through glimdd_min_coset_diag in
 * both modes on each node's high label and on each root label, glimdd_stab_at at every level above each node, and
 * (step T6) RD1, RD3 and RD4: glimdd_cofactors along every path from the root, glimdd_norm_squared and
 * glimdd_prob_qubit_one of every qubit; and (step T7) the builders BD2 to BD5, M3's library code on the canonical
 * form's path as BD1 is (D130): a tower and an IQP edge of random terms, glimdd_from_bdd on the BDD of each
 * state's support, made with sylvan_makenode before the warm-up, and glimdd_qft_terms with the tower of its terms
 * where the session's q allows it. Every lookup is then a hit, so no cell or node is made (the tables' counts
 * stay), and no word of the segments may differ: a difference names its address and the symbol before it. Only on
 * macOS, where the test walks its image's segments (mach-o); elsewhere NOT RUN. The heap is not read: a block that a
 * static points to is no segment of the image, and a counter there is what the ThreadSanitizer runs at 8 workers see.
 */
#if defined(__APPLE__)
#define CA14_RANGES 16

typedef struct {
    const volatile uint64_t *at[CA14_RANGES];
    size_t words[CA14_RANGES];
    unsigned n;
    size_t total;
    intptr_t slide;
} ca14_image_t;

/* The writable segments of the image that holds fn. */
static int
ca14_find(const void *fn, ca14_image_t *W)
{
    memset(W, 0, sizeof(*W));
    Dl_info info;
    test_assert(dladdr(fn, &info) != 0 && info.dli_fbase != NULL);
    const struct mach_header_64 *mh = (const struct mach_header_64 *)info.dli_fbase;
    test_assert(mh->magic == MH_MAGIC_64);
    bool found = false;
    for (uint32_t i = 0; i < _dyld_image_count() && !found; i++) {
        if ((const void *)_dyld_get_image_header(i) == (const void *)mh) {
            W->slide = _dyld_get_image_vmaddr_slide(i);
            found = true;
        }
    }
    test_assert(found);
    const uint8_t *lc = (const uint8_t *)(mh + 1);
    for (uint32_t c = 0; c < mh->ncmds; c++) {
        const struct load_command *L = (const struct load_command *)(const void *)lc;
        if (L->cmd == LC_SEGMENT_64) {
            const struct segment_command_64 *sg = (const struct segment_command_64 *)(const void *)lc;
            if ((sg->initprot & VM_PROT_WRITE) != 0 && sg->vmsize >= 8) {
                test_assert(W->n < CA14_RANGES);
                W->at[W->n] = (const volatile uint64_t *)(uintptr_t)(sg->vmaddr + (uint64_t)W->slide);
                W->words[W->n] = (size_t)(sg->vmsize / 8);
                W->total += W->words[W->n];
                W->n++;
            }
        }
        lc += L->cmdsize;
    }
    test_assert(W->n > 0);
    return 0;
}

/* The copy and the comparison read every word as it is, sanitizers' redzones and other threads' data included. */
#if defined(__clang__)
#define CA14_RAW __attribute__((no_sanitize("address", "thread", "undefined")))
#else
#define CA14_RAW
#endif

static CA14_RAW void
ca14_copy(const ca14_image_t *W, uint64_t *to)
{
    size_t o = 0;
    for (unsigned r = 0; r < W->n; r++)
        for (size_t k = 0; k < W->words[r]; k++) to[o++] = W->at[r][k];
}

/* The first word that differs from the copy, or NULL. */
static CA14_RAW const volatile uint64_t *
ca14_changed(const ca14_image_t *W, const uint64_t *was, uint64_t *before, uint64_t *now)
{
    size_t o = 0;
    for (unsigned r = 0; r < W->n; r++) {
        for (size_t k = 0; k < W->words[r]; k++, o++) {
            const uint64_t v = W->at[r][k];
            if (v != was[o]) {
                *before = was[o];
                *now = v;
                return &W->at[r][k];
            }
        }
    }
    return NULL;
}

/* A double's bits, as a word of the operations' sum. */
static uint64_t
ca14_bits(double d)
{
    uint64_t u;
    memcpy(&u, &d, sizeof(u));
    return u;
}

/* RD1 along every path from the edge x read at level: a sum of the cofactors. */
static uint64_t
ca14_cofactors(const lgs_session_t *S, LIMDD x, uint32_t level)
{
    if (level == S->n) return 0;
    LIMDD x0 = 0, x1 = 0;
    glimdd_cofactors(x, level, &x0, &x1);
    return x0 + 3 * x1 + 5 * ca14_cofactors(S, x0, level + 1) + 7 * ca14_cofactors(S, x1, level + 1);
}

/* The operations, on the states' weights: returns a sum of what they return, equal in the warm-up and the burst. */
/* Step T7's inputs of the burst: terms of a tower and of an IQP edge, and the BDD of each state's support. */
typedef struct {
    glimdd_term_t tower[16], iqp[16];
    size_t ntower, niqp;
    BDD f[LGC_MAX_STATES];
} ca14_build_t;

/* The BDD of the support of the weights w on n qubits (the oracle's order), read at var, by sylvan_makenode. */
static BDD
ca14_support(const EVBDD_WGT *w, uint32_t n, uint32_t var, uint64_t off)
{
    if (var == n) return w[off] == EVBDD_ZERO ? sylvan_false : sylvan_true;
    const uint64_t half = UINT64_C(1) << (n - 1 - var);
    const BDD lo = ca14_support(w, n, var + 1, off), hi = ca14_support(w, n, var + 1, off + half);
    return sylvan_makenode(var, lo, hi);
}

/* Random terms of 1 to `most` qubits each, their qubits in increasing order. */
static size_t
ca14_terms(uint32_t n, uint32_t most, uint32_t q, uint64_t *seed, glimdd_term_t *t)
{
    const size_t nt = 1 + (size_t)(ca_rng(seed) % 15);
    for (size_t i = 0; i < nt; i++) {
        memset(&t[i], 0, sizeof(t[i]));
        const uint32_t size = 1 + (uint32_t)(ca_rng(seed) % (most < n ? most : n));
        for (uint32_t j = 0; j < n && t[i].r < size; j++)
            if (ca_rng(seed) % (n - j) < size - t[i].r) t[i].q[t[i].r++] = (uint8_t)j;
        t[i].m = 1 + (uint32_t)(ca_rng(seed) % q);
    }
    return nt;
}

/*
 * The operations of CA14's burst on the corpus's states, their results summed in *total. 1 if a walk over a state's nodes
 * fails (out of memory: ca_nodes_walk's test_assert says so), *total then 0; 0 otherwise.
 */
static int
ca14_ops(const lgs_session_t *S, EVBDD_WGT (*w)[LGO_MAX_DIM], size_t nw, const ca14_build_t *B, uint64_t *total)
{
    uint64_t sum = 0;
    *total = 0;
    /* Step T7's builders. */
    sum += 37 * glimdd_tower(B->tower, B->ntower, S->q, EVBDD_ONE) + 41 * glimdd_iqp_edge(B->iqp, B->niqp, S->q);
    /* BD5: the QFT's terms on 2 npairs qubits, the most significant bit first, and their tower where 2^npairs divides q. */
    const uint32_t pairs[2] = { 1, 0 }, npairs = S->n >= 4 && S->q % 4 == 0 ? 2 : 1;
    glimdd_term_t qft[4];
    const size_t nqft = glimdd_qft_terms(npairs, pairs + (2 - npairs), qft);
    for (size_t i = 0; i < nqft; i++) sum += 47 * ((uint64_t)qft[i].r + ((uint64_t)qft[i].q[0] << 8) + ((uint64_t)qft[i].q[1] << 16) + ((uint64_t)qft[i].m << 24));
    if (S->q % (UINT32_C(1) << npairs) == 0) sum += 53 * glimdd_tower(qft, nqft, UINT32_C(1) << npairs, EVBDD_ONE);
    for (size_t i = 0; i < nw; i++) {
        const LIMDD e = ca_direct(S, w[i], 0, 0, NULL);
        sum += e + 19 * ca_bd1(S, w[i]) + 43 * glimdd_from_bdd(B->f[i]);
        if (limdd_edge_is_zero(e)) continue;
        sum += 3 * glimdd_edge_canonical(0, e);
        const uint64_t h0 = glimdd_stab_at(0, limdd_target(e));
        sum += 5 * h0 + 7 * glimdd_min_coset_diag(0, limdd_label(e), GLIMDD_STAB_TRIVIAL, h0, LIMDD_COSET_EDGE, NULL);
        /* Step T6's RD1, RD3 and RD4. */
        sum += 23 * ca14_cofactors(S, e, 0) + 29 * ca14_bits(glimdd_norm_squared(e));
        for (uint32_t j = 0; j < S->n; j++) sum += 31 * ca14_bits(glimdd_prob_qubit_one(e, j));
        ca_nodes_t L;
        memset(&L, 0, sizeof(L));
        if (ca_nodes_walk(&L, e)) return 1;
        for (size_t j = 0; j < L.n; j++) {
            const LIMDD_TARG t = L.t[j];
            const uint32_t var = limdd_node_var(t);
            for (uint32_t l = 0; l <= var; l++) sum += 11 * glimdd_stab_at(l, t);
            const LIMDD lo = limdd_node_low(t), hi = limdd_node_high(t);
            if (limdd_edge_is_zero(lo) || limdd_edge_is_zero(hi)) continue;
            LIMDD_LIM U = LIMDD_LIM_ZERO;
            const LIMDD_LIM Ls = glimdd_min_coset_diag(var, limdd_label(hi), glimdd_stab_at(var + 1, limdd_target(lo)),
                                                       glimdd_stab_at(var + 1, limdd_target(hi)), LIMDD_COSET_NODE, &U);
            sum += 13 * Ls + 17 * U;
        }
        free(L.t);
    }
    *total = sum;
    return 0;
}

static int
ca14_session(const lgs_session_t *S)
{
    const bool exact = S->backend == QISQ2_MAP;
    lgc_state_t *C = (lgc_state_t *)calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
    EVBDD_WGT(*w)[LGO_MAX_DIM] = (EVBDD_WGT(*)[LGO_MAX_DIM])calloc(LGC_MAX_STATES, sizeof(*w));
    test_assert(C != NULL && w != NULL);
    const size_t nc = lgc_corpus(S->n, S->seed, C);
    size_t nw = 0;
    for (size_t i = 0; i < nc; i++)
        if (!exact || C[i].exact) ca_corpus_weights(S, &C[i], w[nw++]);
    ca14_build_t *B = (ca14_build_t *)calloc(1, sizeof(ca14_build_t));
    test_assert(B != NULL);
    uint64_t seed = S->seed;
    B->ntower = ca14_terms(S->n, S->k + 2, S->q, &seed, B->tower);
    B->niqp = ca14_terms(S->n, S->k + 1, S->q, &seed, B->iqp);
    for (size_t i = 0; i < nw; i++) B->f[i] = ca14_support(w[i], S->n, 0, 0);
    /* Once, as a warm-up. */
    uint64_t first, again;
    if (ca14_ops(S, w, nw, B, &first)) return 1;
    ca14_image_t W;
    if (ca14_find((const void *)glimdd_makeedge, &W)) return 1;
    uint64_t *was = (uint64_t *)calloc(W.total, sizeof(uint64_t));
    test_assert(was != NULL);
    size_t b0, l0, c0, b1, l1, c1;
    glimdd_table_counts(&b0, &l0, &c0);
    const size_t n0 = limdd_node_table_count();
    ca14_copy(&W, was);
    if (ca14_ops(S, w, nw, B, &again)) return 1;
    uint64_t before = 0, now = 0;
    const volatile uint64_t *at = ca14_changed(&W, was, &before, &now);
    glimdd_table_counts(&b1, &l1, &c1);
    const size_t n1 = limdd_node_table_count();
    if (at != NULL) {
        Dl_info info;
        const bool named = dladdr((const void *)(uintptr_t)at, &info) != 0 && info.dli_sname != NULL;
        fprintf(stderr, "ca14: MakeEdge, BD1 to BD5, R4, SN, ST3 and RD on their warm-up's inputs wrote static storage at %p, image address 0x%" PRIx64
                        " (%s%s), 0x%016" PRIx64 " where it held 0x%016" PRIx64 "\n",
                (const void *)(uintptr_t)at, (uint64_t)((uintptr_t)at - (uintptr_t)W.slide), named ? "after " : "", named ? info.dli_sname : "no symbol",
                now, before);
        return 1;
    }
    test_assert(again == first);
    if (b1 != b0 || l1 != l0 || c1 != c0 || n1 != n0) {
        fprintf(stderr, "ca14: the burst made cells or nodes: body %zu -> %zu, LIM %zu -> %zu, stab %zu -> %zu, nodes %zu -> %zu\n", b0, b1, l0, l1, c0,
                c1, n0, n1);
        return 1;
    }
    printf("ca14: (%u, %u, %u) on %s: %zu states of the corpus through MakeEdge, BD1, SN, R4 both modes, ST3, RD1, RD3 and RD4, and BD4 on"
           " their supports, a tower and an IQP edge of %zu and %zu terms, and the QFT's terms%s (BD5), again on one worker:"
           " every lookup a hit, and no word of the image's %zu writable ones changed\n",
           S->n, S->k, S->q, exact ? "exact weights" : "floats", nw, B->ntower, B->niqp, S->q % 2 == 0 ? " with their tower" : "", W.total);
    free(B);
    free(was);
    free(w);
    free(C);
    return 0;
}
#endif

static int
ca14(void)
{
#if defined(__APPLE__)
    static const cast_cell_t cells[] = { { 4, 1, 4 }, { 3, 1, 3 }, { 4, 0, 2 } };
    for (size_t i = 0; i < sizeof(cells) / sizeof(cells[0]); i++) {
        lgs_session_t S = lgs_session_of(cells[i].n, cells[i].k, cells[i].q, 8 % cells[i].q == 0 ? QISQ2_MAP : COMP_HASHMAP, ca14_session);
        S.workers = 1;
        S.bdd = true;
        S.seed = UINT64_C(14000) + i;
        if (lgs_session_run(&S)) return 1;
    }
#else
    printf("ca14: the image's writable segments NOT RUN on this system (macOS only)\n");
#endif
    return 0;
}

/* --- ca13: the refusal of SN (CA13's row of step T4; D112) ----------------------------------------- */

#if defined(__SANITIZE_ADDRESS__)
#define CA_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define CA_ASAN 1
#endif
#endif

#ifdef CA_ASAN
/*
 * A child that stops leaves its session behind, held through its threads; LeakSanitizer may not find those
 * threads in a forked child and call it a leak, so the child leaves before LeakSanitizer looks, whose own
 * atexit handler runs after this one: under ASan an exit() of a child reads as status 1.
 */
static void
ca_child_leave(void)
{
    _exit(1);
}
#endif

/* A child's edge: 0 the zero edge, 1 the edge (I, t), whose label has no digit (SN0's case), 2 the edge (Z_1, t); t is |1> on qubit 1. */
typedef struct {
    bool x;
    int edge;
} ca13_case_t;

static int
ca13_session(const lgs_session_t *S)
{
    const ca13_case_t *c = (const ca13_case_t *)S->ctx;
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    const LIMDD_TARG t = limdd_makenode_flags(1, zero, one, S->x ? 0 : glimdd_tflags(1, zero, one));
    static const uint8_t z1[2] = { 0, 1 };          /* at level 0 on two qubits, k = 0: {0}, then {1} */
    const LIMDD e = c->edge == 0 ? zero : limdd_bundle(c->edge == 1 ? LIMDD_LIM_IDENTITY : ca_label(S, 0, z1, EVBDD_ONE), t);
    const LIMDD r = glimdd_edge_canonical(0, e);
    /* With X and without (milestone M4, U6): the zero edge, the edge itself, and -I on t, as Z_1 |+>|1> = -|+>|1>. */
    if (c->edge == 0) test_assert(limdd_edge_is_zero(r));
    else if (c->edge == 1) test_assert(r == e);
    else test_assert(limdd_target(r) == t && limdd_label(r) == glimdd_lim_scalar(EVBDD_MIN_ONE));
    return 0;
}

static void
ca13_child(const void *arg)
{
#ifdef CA_ASAN
    if (atexit(ca_child_leave) != 0) _exit(2);
#endif
    ca13_case_t c = *(const ca13_case_t *)arg;
    lgs_session_t S = lgs_session_of(2, 0, 2, QISQ2_MAP, ca13_session);
    S.x = c.x;
    S.workers = 1;
    S.ctx = &c;
    if (lgs_session_run(&S) != 0) _exit(2);
}

/* CA13's children of step T5: which one runs, set before the fork, which copies it. */
enum {
    CA13_ME_ZERO,
    CA13_ME_PAIR,
    CA13_BD1,
    CA13_BD1_WIDE,
    CA13_Q3,
    CA13_FULL_NODE,
    CA13_FULL_BODY,
    CA13_FULL_LIM,
    CA13_FULL_STAB,
    CA13_FULL_WEIGHT,
    CA13_RELEVEL,
    CA13_PROB,                  /* step T6's: glimdd_prob_qubit_one */
    CA13_TOWER,                 /* step T7's: the builders, BD2 to BD4 */
    CA13_IQP,
    CA13_BDD,
    CA13_TOWER_BIG,
    CA13_IQP_BIG,
    CA13_TOWER_P,
    CA13_IQP_P
};

typedef struct {
    int kind;
    bool x;
    uint32_t n;                 /* CA13_BD1_WIDE: the session's qubits; CA13_PROB: 0 the zero edge, 1 the edge (I, leaf);
                                   CA13_TOWER_BIG and CA13_IQP_BIG: 0 a term one qubit too large, 1 one that fits */
} ca13t5_case_t;

/* How far a fill got, in memory shared with the parent, which reads it when the child has stopped. */
static volatile uint64_t *ca13_shared;

/* At the child's exit, in Debug, the stab lookups its thread made: glimdd_lookup stops the run on the thread that looked up. */
#ifndef NDEBUG
static void
ca13_at_exit(void)
{
    ca13_shared[3] = glimdd_stab_count_lookups();
    ca13_shared[4] = 1;
}
#endif

/* The amplitudes of a fill: random, from a seed, by kind. */
typedef struct {
    int kind;
    uint64_t seed;
    uint32_t n;
} ca13_fill_t;

static EVBDD_WGT
ca13_fill_fn(uint64_t y, void *ctx)
{
    const ca13_fill_t *F = (const ca13_fill_t *)ctx;
    uint64_t r = F->seed ^ (y * UINT64_C(0x9E3779B97F4A7C15));
    const uint64_t a = ca_rng(&r), b = ca_rng(&r);
    switch (F->kind) {
    case CA13_FULL_NODE:
        /* A random Boolean function: every label I. */
        return (a & 1) ? EVBDD_ONE : EVBDD_ZERO;
    case CA13_FULL_BODY: {
        /* D(d)|+> at k = 1, q = 8: w_8^f(y) for random digits on every set of at most two qubits, from the seed. */
        uint64_t s = F->seed;
        uint32_t f = 0;
        for (uint32_t i = 0; i < F->n; i++) {
            for (uint32_t j = i; j < F->n; j++) {
                const uint32_t d = (uint32_t)(ca_rng(&s) % 8);
                if (((y >> i) & 1) && ((y >> j) & 1)) f += d;
            }
        }
        return glimdd_phase(f % 8);
    }
    case CA13_FULL_LIM:
    case CA13_FULL_WEIGHT:
        /*
         * Random integers 1 to 1000: once these are in the table, the ratios MakeEdge takes of them are new weights,
         * and at q = 1 new labels, one or two at almost every node.
         */
        return qisq2_lookup((long)(1 + a % 1000), 1, 0, 1, 0, 1, 0, 1);
    default:
        /* CA13_FULL_STAB: sparse, with random phases: stores on the nodes, and top digits that read them. */
        return a % 4 != 0 ? EVBDD_ZERO : glimdd_phase((uint32_t)(b % 4));
    }
}

/* Basis states on the 7 bottom qubits of 62: 1 where those qubits read the pattern of the seed. */
static EVBDD_WGT
ca13_basis_fn(uint64_t y, void *ctx)
{
    const ca13_fill_t *F = (const ca13_fill_t *)ctx;
    return (y >> 55) == F->seed ? EVBDD_ONE : EVBDD_ZERO;
}

/*
 * BD1 on a session of more than 62 qubits (design 5, D124): its first leaf ends the child, so that a build that
 * does not stop shows there, at once, and not after 2^n leaves.
 */
static EVBDD_WGT
ca13_leaf_fn(uint64_t y, void *ctx)
{
    (void)ctx;
    fprintf(stderr, "ca13: BD1 reached a leaf, y = %" PRIu64 "\n", y);
    _exit(3);
}

static int
ca13t5_session(const lgs_session_t *S)
{
    const ca13t5_case_t *c = (const ca13t5_case_t *)S->ctx;
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    switch (c->kind) {
    case CA13_ME_ZERO:
        /* ME1 would return the zero edge at once: the refusal comes first. */
        test_assert(limdd_edge_is_zero(glimdd_makeedge(0, zero, zero)));
        break;
    case CA13_ME_PAIR:
        test_assert(glimdd_makeedge(0, one, one) == one);
        break;
    case CA13_BD1: {
        ca13_fill_t F = { CA13_FULL_STAB, 7, S->n };
        (void)glimdd_from_amps(ca13_fill_fn, &F);
        break;
    }
    case CA13_BD1_WIDE:
        (void)glimdd_from_amps(ca13_leaf_fn, NULL);
        fprintf(stderr, "ca13: BD1 came back on %u qubits\n", S->n);
        break;
    case CA13_PROB:
        /* The zero edge would give 0 at once; (I, leaf) read at 0 on 4 qubits is |+>^4, of squared norm 16, half of it where qubit 0 is 1. */
        test_assert(glimdd_prob_qubit_one(c->n == 0 ? zero : one, 0) == (c->n == 0 ? 0.0 : 8.0));
        break;
    case CA13_TOWER:
        /* No terms: |+>^4, every level a lift (ME3), the one edge. */
        test_assert(glimdd_tower(NULL, 0, 2, EVBDD_ONE) == one);
        break;
    case CA13_IQP:
        /* No terms: I on the leaf, which SN0 returns at once. */
        test_assert(glimdd_iqp_edge(NULL, 0, 2) == one);
        break;
    case CA13_BDD:
        /* The leaf true, which the build returns at once. */
        test_assert(glimdd_from_bdd(sylvan_true) == one);
        break;
    case CA13_TOWER_BIG:
    case CA13_IQP_BIG:
    case CA13_TOWER_P:
    case CA13_IQP_P: {
        /*
         * At k = 0 a tower takes terms of 2 qubits and an IQP label of 1: a term that fits first, and then (n = 0) one
         * qubit more, {0, 1, 2} or {0, 1}, which stops the run before anything is built; or p = 3 at q = 2.
         */
        const bool tower = c->kind == CA13_TOWER_BIG || c->kind == CA13_TOWER_P;
        const bool big = (c->kind == CA13_TOWER_BIG || c->kind == CA13_IQP_BIG) && c->n == 0;
        glimdd_term_t t[2];
        memset(t, 0, sizeof(t));
        t[0].r = tower ? 2 : 1;
        t[0].q[0] = 0;
        t[0].q[1] = 1;
        t[0].m = 1;
        t[1] = t[0];
        t[1].r = (uint8_t)(t[0].r + 1);
        t[1].q[t[0].r] = (uint8_t)t[0].r;
        const uint32_t p = c->kind == CA13_TOWER_P || c->kind == CA13_IQP_P ? 3 : 2;
        const LIMDD e = tower ? glimdd_tower(t, big ? 2 : 1, p, EVBDD_ONE) : glimdd_iqp_edge(t, big ? 2 : 1, p);
        test_assert(!big && p == 2 && !limdd_edge_is_zero(e));
        break;
    }
    case CA13_RELEVEL: {
        /* The stores first, 128 dead chains on the 7 bottom qubits; then only lifts, each a root cell: relevel's lookup meets the full table. */
        LIMDD_TARG t[128];
        for (uint64_t p = 0; p < 128; p++) {
            ca13_fill_t F = { 0, p, S->n };
            const LIMDD e = RUN(glimdd_from_amps_task, 55, UINT64_C(0), ca13_basis_fn, &F);
            t[p] = limdd_target(e);
            test_assert(limdd_level(t[p]) == 55);
            (void)glimdd_node_stab(t[p]);
        }
        size_t body, lim, stab;
        glimdd_table_counts(&body, &lim, &stab);
        ca13_shared[5] = stab;
        ca13_shared[1] = 1;
#ifndef NDEBUG
        if (atexit(ca13_at_exit) != 0) _exit(2);
#endif
        for (uint64_t p = 0; p < 128; p++) {
            for (uint32_t l = 55; l-- > 0;) {
#ifndef NDEBUG
                ca13_shared[2] = glimdd_stab_count_lookups();
#endif
                (void)glimdd_stab_at(l, t[p]);
                ca13_shared[0]++;
            }
        }
        fprintf(stderr, "the lifts went on to the end\n");
        break;
    }
    default: {
        /* A full table: states built by BD1 until a table of 4096 buckets stops the run. */
        ca13_fill_t F = { c->kind, 1, S->n };
        for (uint64_t i = 0; i < 100000; i++) {
            F.seed = UINT64_C(0x13) * 1000003 + i;
            (void)glimdd_from_amps(ca13_fill_fn, &F);
            ca13_shared[0] = i + 1;
        }
        fprintf(stderr, "the table did not fill\n");
        break;
    }
    }
    return 0;
}

static void
ca13t5_child(const void *arg)
{
#ifdef CA_ASAN
    if (atexit(ca_child_leave) != 0) _exit(2);
#endif
    const ca13t5_case_t *c = (const ca13t5_case_t *)arg;
    lgs_session_t S = lgs_session_of(4, 0, 2, QISQ2_MAP, ca13t5_session);
    switch (c->kind) {
    case CA13_BD1: S = lgs_session_of(6, 0, 4, QISQ2_MAP, ca13t5_session); break;
    case CA13_BD1_WIDE: S = lgs_session_of(c->n, 0, 2, QISQ2_MAP, ca13t5_session); break;
    case CA13_Q3: S = lgs_session_of(2, 0, 3, QISQ2_MAP, NULL); break;
    case CA13_FULL_NODE:
        S = lgs_session_of(12, 0, 2, QISQ2_MAP, ca13t5_session);
        S.node_t = 4096;
        break;
    case CA13_FULL_BODY:
        S = lgs_session_of(8, 1, 8, QISQ2_MAP, ca13t5_session);
        S.body_t = 4096;
        S.lim_t = S.node_t = (size_t)1 << 16;
        break;
    case CA13_FULL_LIM:
        S = lgs_session_of(8, 0, 1, QISQ2_MAP, ca13t5_session);
        S.lim_t = 4096;
        S.node_t = (size_t)1 << 16;
        break;
    case CA13_FULL_STAB:
        S = lgs_session_of(10, 0, 4, QISQ2_MAP, ca13t5_session);
        S.stab_t = 4096;
        S.lim_t = S.node_t = S.body_t = (size_t)1 << 16;
        break;
    case CA13_FULL_WEIGHT:
        S = lgs_session_of(8, 0, 1, QISQ2_MAP, ca13t5_session);
        S.wgt = S.wgt_max = 4096;
        S.lim_t = S.node_t = (size_t)1 << 16;
        break;
    case CA13_RELEVEL:
        S = lgs_session_of(62, 0, 8, QISQ2_MAP, ca13t5_session);
        S.stab_t = 4096;
        break;
    default: break;
    }
    S.x = c->x;
    S.workers = 1;
    S.ctx = (void *)c;
    if (lgs_session_run(&S) != 0) _exit(2);
}

/*
 * CA13 (design 0.4, 7.1; D112). Step T4's row, inverted by milestone M4's step U6 (design_m4.md 8.1), which lifts
 * the refusal: glimdd_edge_canonical, on the zero edge, a label without digits and one with a digit, comes back in
 * a session with X and without it, each child exiting 0 saying nothing. Step T5's rows, inverted at U6 likewise:
 * glimdd_makeedge (on two zero edges, which ME1 answers, and on two equal edges) and BD1 come back with X and
 * without it; BD1 on a session of 63 and of 64 qubits stops the run with its message before any
 * leaf, and on 62 it goes on to its first leaf, where the callback ends the child (design 5's "n at most 62", D124);
 * a session of q = 3 on exact weights stops at its init; and in children of one
 * worker, a table of 4096 buckets filled through MakeEdge stops the run with its message: the node table (M1's),
 * the body, LIM and stab tables (M2's "sylvan: glimdd <name> table is full", matched to there) and the weight table.
 * Last the stab table filled by root cells alone, so that the lookup that meets it is relevel's: at n = 62, k = 0,
 * q = 8, the stores of the 128 basis states on the 7 bottom qubits first, then only their lifts, level by level;
 * in Debug the child's stab lookups are read at its exit, from where the last lift began. Step T6's row, inverted
 * at M4's step U7, which lifts the refusal: glimdd_prob_qubit_one, on the zero edge (which it would answer at once)
 * and on (I, leaf), comes back with X and without it. Step T7's rows, inverted at U7 likewise: glimdd_tower and
 * glimdd_iqp_edge with no terms and glimdd_from_bdd on true, which each would answer at once; and at k = 0 a tower term of
 * three qubits and an IQP term of two stop the run with a message naming the term, before anything is built, where
 * the terms one qubit smaller come back (design 5: a tower takes hyperedges of at most k + 2 qubits, an IQP label
 * digits on sets of at most k + 1), and p = 3 at q = 2 stops both. All forked from main with Lace stopped.
 */
static int
ca13(void)
{
    static const char *const what[3] = { "the zero edge", "a label without digits", "a label with a digit" };
    uint32_t children = 0;
    for (int edge = 0; edge < 3; edge++) {
        char name[128];
        ca13_case_t c = { true, edge };
        snprintf(name, sizeof(name), "ca13: glimdd_edge_canonical on %s with X", what[edge]);
        if (ca9_fork(ca13_child, &c, 0, "", name)) return 1;
        if (ca9_child_said[0] != '\0') {
            fprintf(stderr, "%s: the child exited 0 but said:\n%s\n", name, ca9_child_said);
            return 1;
        }
        c.x = false;
        snprintf(name, sizeof(name), "ca13: glimdd_edge_canonical on %s without X", what[edge]);
        if (ca9_fork(ca13_child, &c, 0, "", name)) return 1;
        if (ca9_child_said[0] != '\0') {
            fprintf(stderr, "%s: the child exited 0 but said:\n%s\n", name, ca9_child_said);
            return 1;
        }
        children += 2;
    }
    printf("ca13: %u children: glimdd_edge_canonical, on the zero edge, a label without digits and one with a digit, comes back,"
           " exit 0 and silent, in a session with X (milestone M4, U6) and without it\n",
           children);

    ca13_shared = (volatile uint64_t *)mmap(NULL, 4096, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANON, -1, 0);
    test_assert(ca13_shared != (volatile uint64_t *)MAP_FAILED);
    /* The rows of step T5, refusals until milestone M4's step U6, which lifts them: with X and without, exit 0 and silent. */
    static const struct {
        int kind;
        const char *what;
    } refusal[3] = {
        { CA13_ME_ZERO, "glimdd_makeedge on two zero edges" },
        { CA13_ME_PAIR, "glimdd_makeedge on two equal edges" },
        { CA13_BD1, "glimdd_from_amps" },
    };
    for (int i = 0; i < 3; i++) {
        char name[128];
        ca13t5_case_t c = { refusal[i].kind, true, 0 };
        snprintf(name, sizeof(name), "ca13: %s with X", refusal[i].what);
        if (ca9_fork(ca13t5_child, &c, 0, "", name)) return 1;
        if (ca9_child_said[0] != '\0') {
            fprintf(stderr, "%s: the child exited 0 but said:\n%s\n", name, ca9_child_said);
            return 1;
        }
        c.x = false;
        snprintf(name, sizeof(name), "ca13: %s without X", refusal[i].what);
        if (ca9_fork(ca13t5_child, &c, 0, "", name)) return 1;
        if (ca9_child_said[0] != '\0') {
            fprintf(stderr, "%s: the child exited 0 but said:\n%s\n", name, ca9_child_said);
            return 1;
        }
    }
    /* BD1 past 62 qubits (design 5, D124): at 63 and 64 it stops the run before any leaf, at 62 it goes on to its first leaf. */
    for (uint32_t n = 62; n <= 64; n++) {
        char name[128], text[128];
        ca13t5_case_t c = { CA13_BD1_WIDE, false, n };
        snprintf(name, sizeof(name), "ca13: glimdd_from_amps on %u qubits", n);
        if (n == 62) snprintf(text, sizeof(text), "ca13: BD1 reached a leaf, y = 0");
        else snprintf(text, sizeof(text), "glimdd: glimdd_from_amps: %u qubits, more than the 62 a basis word holds", n);
        if (ca9_fork(ca13t5_child, &c, n == 62 ? 3 : 1, text, name)) return 1;
        if (n > 62 && strstr(ca9_child_said, "reached a leaf") != NULL) {
            fprintf(stderr, "%s: BD1 reached a leaf before it stopped:\n%s\n", name, ca9_child_said);
            return 1;
        }
    }
    ca13t5_case_t q3 = { CA13_Q3, false, 0 };
    if (ca9_fork(ca13t5_child, &q3, 1, "sylvan: glimdd on qisq2 weights takes a q that divides 8, not q = 3", "ca13: q = 3 on exact weights"))
        return 1;
    /* The five full tables. */
    static const struct {
        int kind;
        const char *what, *text;
    } full[5] = {
        { CA13_FULL_NODE, "the node table", "sylvan: LIMDD node table is full" },
        { CA13_FULL_BODY, "the body table", "sylvan: glimdd body table is full" },
        { CA13_FULL_LIM, "the LIM table", "sylvan: glimdd LIM table is full" },
        { CA13_FULL_STAB, "the stab table", "sylvan: glimdd stab table is full" },
        { CA13_FULL_WEIGHT, "the weight table", "Amplitude table full!" },
    };
    uint64_t states[5];
    for (int i = 0; i < 5; i++) {
        char name[128];
        ca13t5_case_t c = { full[i].kind, false, 0 };
        ca13_shared[0] = 0;
        snprintf(name, sizeof(name), "ca13: %s filled through MakeEdge", full[i].what);
        if (ca9_fork(ca13t5_child, &c, 1, full[i].text, name)) return 1;
        states[i] = ca13_shared[0];
    }
    /* The stab table filled by relevel's root cells. */
    for (int j = 0; j < 6; j++) ca13_shared[j] = 0;
    ca13t5_case_t rl = { CA13_RELEVEL, false, 0 };
    if (ca9_fork(ca13t5_child, &rl, 1, "sylvan: glimdd stab table is full", "ca13: the stab table filled by relevel")) return 1;
    test_assert(ca13_shared[1] == 1 && ca13_shared[0] > 0 && ca13_shared[0] < 128 * 55);
#ifndef NDEBUG
    if (ca13_shared[4] != 1 || ca13_shared[3] - ca13_shared[2] != 1) {
        fprintf(stderr, "ca13: the relevel fill stopped at stab lookup %" PRIu64 " of the last lift (exit handler %s), not its one relevel's\n",
                ca13_shared[3] - ca13_shared[2], ca13_shared[4] == 1 ? "ran" : "did not run");
        return 1;
    }
    const char *const at = ", at the one lookup of the last lift's relevel by the counter";
#else
    const char *const at = " (at which lookup, the counter says in Debug)";
#endif
    printf("ca13: 10 children of step T5: glimdd_makeedge (two zero edges, two equal edges) and glimdd_from_amps come back, exit 0 and"
           " silent, with X (milestone M4, U6) and without it; glimdd_from_amps stops on 63 and 64 qubits before any leaf and reaches its first"
           " leaf on 62; q = 3 on exact weights stops at init\n");
    /* Step T6's row, a refusal until milestone M4's step U7, which lifts it: glimdd_prob_qubit_one on the zero edge and on (I, leaf). */
    for (uint32_t edge = 0; edge < 2; edge++) {
        char name[128];
        ca13t5_case_t c = { CA13_PROB, true, edge };
        snprintf(name, sizeof(name), "ca13: glimdd_prob_qubit_one on %s with X", edge == 0 ? "the zero edge" : "(I, leaf)");
        if (ca9_fork(ca13t5_child, &c, 0, "", name)) return 1;
        if (ca9_child_said[0] != '\0') {
            fprintf(stderr, "%s: the child exited 0 but said:\n%s\n", name, ca9_child_said);
            return 1;
        }
        c.x = false;
        snprintf(name, sizeof(name), "ca13: glimdd_prob_qubit_one on %s without X", edge == 0 ? "the zero edge" : "(I, leaf)");
        if (ca9_fork(ca13t5_child, &c, 0, "", name)) return 1;
        if (ca9_child_said[0] != '\0') {
            fprintf(stderr, "%s: the child exited 0 but said:\n%s\n", name, ca9_child_said);
            return 1;
        }
    }
    printf("ca13: 4 children of step T6: glimdd_prob_qubit_one, on the zero edge and on (I, leaf), comes back, exit 0 and silent, with X"
           " (milestone M4, U7) and without it\n");
    /*
     * The rows of step T7, refusals until milestone M4's step U7, which lifts them: BD2 to BD4 on inputs they would answer at once
     * come back with X and without it; and the stops of BD2 and BD3 before they build: a term one qubit too large (and the term
     * below it, which fits, comes back), and p = 3 at q = 2.
     */
    static const struct {
        int kind;
        const char *what;
    } builder[3] = {
        { CA13_TOWER, "glimdd_tower with no terms" },
        { CA13_IQP, "glimdd_iqp_edge with no terms" },
        { CA13_BDD, "glimdd_from_bdd on true" },
    };
    uint32_t t7 = 0;
    for (int i = 0; i < 3; i++) {
        char name[128];
        ca13t5_case_t c = { builder[i].kind, true, 0 };
        snprintf(name, sizeof(name), "ca13: %s with X", builder[i].what);
        if (ca9_fork(ca13t5_child, &c, 0, "", name)) return 1;
        if (ca9_child_said[0] != '\0') {
            fprintf(stderr, "%s: the child exited 0 but said:\n%s\n", name, ca9_child_said);
            return 1;
        }
        c.x = false;
        snprintf(name, sizeof(name), "ca13: %s without X", builder[i].what);
        if (ca9_fork(ca13t5_child, &c, 0, "", name)) return 1;
        if (ca9_child_said[0] != '\0') {
            fprintf(stderr, "%s: the child exited 0 but said:\n%s\n", name, ca9_child_said);
            return 1;
        }
        t7 += 2;
    }
    static const struct {
        int kind;
        const char *what, *text;
    } stop[4] = {
        { CA13_TOWER_BIG, "glimdd_tower on a term of 3 qubits at k = 0",
          "glimdd: glimdd_tower: the term {0, 1, 2} with multiplicity 1 has 3 qubits, more than the 2 of a tower in G(0, 2)" },
        { CA13_IQP_BIG, "glimdd_iqp_edge on a term of 2 qubits at k = 0",
          "glimdd: glimdd_iqp_edge: the term {0, 1} with multiplicity 1 has 2 qubits, more than the 1 of a label at level 0 in G(0, 2)" },
        { CA13_TOWER_P, "glimdd_tower at p = 3, q = 2", "glimdd: glimdd_tower: p = 3 does not divide q = 2" },
        { CA13_IQP_P, "glimdd_iqp_edge at p = 3, q = 2", "glimdd: glimdd_iqp_edge: p = 3 does not divide q = 2" },
    };
    for (int i = 0; i < 4; i++) {
        ca13t5_case_t c = { stop[i].kind, false, 0 };
        if (ca9_fork(ca13t5_child, &c, 1, stop[i].text, stop[i].what)) return 1;
        t7++;
        if (stop[i].kind == CA13_TOWER_BIG || stop[i].kind == CA13_IQP_BIG) {
            char name[160];
            c.n = 1;
            snprintf(name, sizeof(name), "%s: the term one qubit smaller", stop[i].what);
            if (ca9_fork(ca13t5_child, &c, 0, "", name)) return 1;
            if (ca9_child_said[0] != '\0') {
                fprintf(stderr, "%s: the child exited 0 but said:\n%s\n", name, ca9_child_said);
                return 1;
            }
            t7++;
        }
    }
    printf("ca13: %u children of step T7: glimdd_tower and glimdd_iqp_edge with no terms and glimdd_from_bdd on true come back, exit 0"
           " and silent, with X (milestone M4, U7) and without it; a tower term of k + 3 qubits and an IQP"
           " term of k + 2 stop the run naming the term, and the terms one qubit smaller come back; p = 3 at q = 2 stops both\n",
           t7);
    printf("ca13: tables of 4096 buckets filled through MakeEdge, each stopped with its message: the node table after %" PRIu64 " states, the body"
           " table after %" PRIu64 ", the LIM table after %" PRIu64 ", the stab table after %" PRIu64 ", the weight table after %" PRIu64 "\n",
           states[0], states[1], states[2], states[3], states[4]);
    printf("ca13: the stab table filled by root cells alone: %" PRIu64 " stab cells of 128 stores, then %" PRIu64 " lifts, stopped at relevel's"
           " lookup%s\n",
           ca13_shared[5], ca13_shared[0], at);
    test_assert(munmap((void *)ca13_shared, 4096) == 0);
    ca13_shared = NULL;
    return 0;
}

/* --- ca12 (step T8) ------------------------------------------------------------------------------- */

/*
 * The race of design 7.1 (D89 (a), D99, D145): every worker builds the same states at once, as a leaf of a TOGETHER
 * task that waits, with no time bound, until every leaf has started, so that all of them overlap by construction;
 * then, after all have built, each leaf reads RD1, RD3 and RD4 on the edges the next leaf built. And again in a
 * fresh session as the leaves of a SPAWN tree, whose overlap is Lace's to choose and only printed. Within a run the
 * leaves' edges must be equal (on exact weights by handle, on floats by their per-level counts); across runs at 1, 2
 * and 8 workers the digests (exact) or the counts (floats), and the values read, must be the 1-worker run's. Every
 * session has the tables of limdd_gen_session.h, 2^14 buckets, 2048 x 8 (D92).
 */
#define CA12_MAX_STATES 40
#define CA12_LEAVES 8
#define CA12_MAX_N 8

typedef struct {
    const char *what;
    uint32_t n, k, q;
    int backend;
    bool sparse;
} ca12_cell_t;

static const ca12_cell_t ca12_cells[] = {
    { "the corpus", 5, 1, 4, QISQ2_MAP, false },
    { "sparse states", 8, 1, 2, QISQ2_MAP, true },
    { "the corpus", 5, 1, 3, COMP_HASHMAP, false },
};

/* A state as BD1's callback reads it: one of the corpus, or a sparse one on AL6, a letter drawn per basis state from a seed. */
typedef struct {
    const lgc_state_t *s;
    uint32_t n;
    uint64_t seed;
    const lgc_letter_t *al;
} ca12_src_t;

static EVBDD_WGT
ca12_amp_fn(uint64_t y, void *ctx)
{
    const ca12_src_t *c = (const ca12_src_t *)ctx;
    if (c->s != NULL) {
        const uint64_t yo = lgs_rev(y, c->n);
        return ca_q8_weight(c->s->exact, c->s->a[yo], c->s->z[yo]);
    }
    const uint64_t h = lgs_mix(c->seed ^ lgs_mix(y + 1));
    if (h % 8 != 0) return EVBDD_ZERO;
    const lgc_letter_t *l = &c->al[1 + (h >> 16) % 5];
    return ca_q8_weight(l->exact, l->x, l->z);
}

typedef struct {
    const ca12_cell_t *cell;
    ca12_src_t src[CA12_MAX_STATES];
    lgc_state_t *corpus;
    lgc_letter_t al[12];
    size_t ns;
    bool tree, have_ref;
    /* the 1-worker run's: each state's digest (exact) or counts (floats), and what RD1, RD3 and RD4 read on it */
    uint64_t ref[CA12_MAX_STATES], ref_cof[CA12_MAX_STATES];
    double ref_norm[CA12_MAX_STATES], ref_prob[CA12_MAX_STATES][CA12_MAX_N];
    uint32_t overlap;
} ca12_run_t;

/* What one leaf writes, its edges and its reads, on lines of its own, so that no two leaves write one line. */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    LIMDD e[CA12_MAX_STATES];
    uint64_t cof[CA12_MAX_STATES];
    double norm[CA12_MAX_STATES], prob[CA12_MAX_STATES][CA12_MAX_N];
} ca12_leaf_t;

/* The counts of leaves started, built and finished, and the most at work at once, on a line of their own. */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    _Atomic(uint32_t) started, built, finished, overlap;
} ca12_counts_t;

/* What the leaves share: the run, which they only read, the counts, and each leaf's results. */
static struct {
    const lgs_session_t *S;
    const ca12_run_t *R;
    ca12_counts_t c;
    ca12_leaf_t leaf[CA12_LEAVES];
} ca12_sh;

static lgs_mark_t ca12_go, ca12_built[CA12_LEAVES], ca12_done[CA12_LEAVES];

/* How many leaves are at work now, started and not finished, into the most seen; sequentially consistent, as the assert rests on it. */
static void
ca12_sample(void)
{
    const uint32_t running = atomic_load(&ca12_sh.c.started) - atomic_load(&ca12_sh.c.finished);
    uint32_t seen = atomic_load(&ca12_sh.c.overlap);
    while (running > seen && !atomic_compare_exchange_weak(&ca12_sh.c.overlap, &seen, running)) {
    }
}

/* A state of the run by BD1, its weights looked up at the leaves. */
static LIMDD
ca12_build(const ca12_run_t *R, size_t i)
{
    return glimdd_from_amps(ca12_amp_fn, (void *)&R->src[i]);
}

/* What a run compares of an edge: its digest on exact weights (design 6.5), its per-level counts on floats. */
static uint64_t
ca12_value(const lgs_session_t *S, LIMDD e)
{
    if (S->backend == QISQ2_MAP) return lgs_digest(e);
    size_t st[CA12_MAX_N], qu[CA12_MAX_N];
    (void)limdd_quasi_counts(e, st, qu, S->n);
    uint64_t h = UINT64_C(0x434f554e5453);
    for (uint32_t j = 0; j < S->n; j++) h = lgs_hash(lgs_hash(h, st[j]), qu[j]);
    return h;
}

/* RD1, RD3 and RD4 on e read at level 0: its cofactors at var 0, by what a run compares of them, its squared norm, each qubit's probability. */
static void
ca12_read(const lgs_session_t *S, LIMDD e, uint64_t *cof, double *norm, double *prob)
{
    LIMDD lo, hi;
    glimdd_cofactors(e, 0, &lo, &hi);
    *cof = lgs_hash(ca12_value(S, lo), ca12_value(S, hi));
    *norm = glimdd_norm_squared(e);
    for (uint32_t j = 0; j < S->n; j++) prob[j] = glimdd_prob_qubit_one(e, j);
}

/*
 * A leaf's builds, each state once, from a place of its own in the list and on around it: leaf l of the TOGETHER task
 * starts at state 5 l, of the tree at 5 l + 3, so that the 1-worker TOGETHER run, the reference, builds in the list's
 * order and every other run first meets the states in another order, as the model's ORDER check builds them (6.5).
 */
static void
ca12_builds(unsigned leaf)
{
    const size_t ns = ca12_sh.R->ns, start = (5 * (size_t)leaf + (ca12_sh.R->tree ? 3 : 0)) % ns;
    for (size_t j = 0; j < ns; j++) {
        const size_t i = (start + j) % ns;
        ca12_sh.leaf[leaf].e[i] = ca12_build(ca12_sh.R, i);
        if (j % 4 == 3) ca12_sample();
    }
}

/* A leaf of the TOGETHER task: all leaves started before any builds, all built before any reads. */
VOID_TASK_1(ca12_together_task, int, unused)
{
    (void)unused;
    lgs_mark_take(&ca12_go);
    const unsigned me = (unsigned)LACE_WORKER_ID, W = lace_workers();
    atomic_fetch_add(&ca12_sh.c.started, 1);
    while (atomic_load(&ca12_sh.c.started) < W) sched_yield();
    ca12_sample();
    ca12_builds(me);
    lgs_mark_give(&ca12_built[me]);
    atomic_fetch_add(&ca12_sh.c.built, 1);
    while (atomic_load(&ca12_sh.c.built) < W) sched_yield();
    /* D145: RD on the edges another worker built, after the builds, all leaves at once. */
    const unsigned other = (me + 1) % W;
    lgs_mark_take(&ca12_built[other]);
    ca12_leaf_t *const mine = &ca12_sh.leaf[me];
    for (size_t i = 0; i < ca12_sh.R->ns; i++) ca12_read(ca12_sh.S, ca12_sh.leaf[other].e[i], &mine->cof[i], &mine->norm[i], mine->prob[i]);
    atomic_fetch_add(&ca12_sh.c.finished, 1);
    lgs_mark_give(&ca12_done[me]);
}

/* The SPAWN tree: 2^height leaves, each building every state. */
TASK_2(int, ca12_tree, uint32_t, height, uint32_t, leaf)
{
    if (height == 0) {
        lgs_mark_take(&ca12_go);
        atomic_fetch_add(&ca12_sh.c.started, 1);
        ca12_sample();
        ca12_builds(leaf);
        atomic_fetch_add(&ca12_sh.c.finished, 1);
        lgs_mark_give(&ca12_done[leaf]);
        return 0;
    }
    SPAWN(ca12_tree, height - 1, 2 * leaf + 1);
    const int a = CALL(ca12_tree, height - 1, 2 * leaf);
    const int b = SYNC(ca12_tree);
    return a | b;
}

/* Whether two doubles a run reads agree: equal on exact weights, within 1e-9 relative on floats. */
static bool
ca12_close(const lgs_session_t *S, double a, double b)
{
    if (S->backend == QISQ2_MAP) return a == b;
    return fabs(a - b) <= 1e-9 * fmax(1.0, fabs(b));
}

static int
ca12_session(const lgs_session_t *S)
{
    LACE_VARS;
    ca12_run_t *R = (ca12_run_t *)S->ctx;
    const ca12_cell_t *cc = R->cell;
    const unsigned W = S->workers;
    test_assert(lace_workers() == W && S->n <= CA12_MAX_N);
    memset(ca12_sh.leaf, 0, sizeof(ca12_sh.leaf));
    ca12_sh.S = S;
    ca12_sh.R = R;
    atomic_store(&ca12_sh.c.started, 0);
    atomic_store(&ca12_sh.c.built, 0);
    atomic_store(&ca12_sh.c.finished, 0);
    atomic_store(&ca12_sh.c.overlap, 0);
    lgs_mark_give(&ca12_go);
    unsigned leaves;
    if (!R->tree) {
        TOGETHER(ca12_together_task, 0);
        leaves = W;
    } else {
        test_assert(CALL(ca12_tree, 3, 0) == 0);
        leaves = CA12_LEAVES;
    }
    for (unsigned l = 0; l < leaves; l++) lgs_mark_take(&ca12_done[l]);
    test_assert(atomic_load(&ca12_sh.c.finished) == leaves);
    R->overlap = atomic_load(&ca12_sh.c.overlap);
    /* The TOGETHER task's leaves all waited for each other: all were at work at once. */
    if (!R->tree && R->overlap != W) {
        fprintf(stderr, "ca12 %s (%u,%u,%u), %u worker(s): %u leaves at work at once in the TOGETHER task, not %u\n", cc->what, S->n, S->k, S->q, W,
                R->overlap, W);
        return 1;
    }
    for (size_t i = 0; i < R->ns; i++) {
        const uint64_t v = ca12_value(S, ca12_sh.leaf[0].e[i]);
        for (unsigned l = 1; l < leaves; l++) {
            const bool same = S->backend == QISQ2_MAP ? ca12_sh.leaf[l].e[i] == ca12_sh.leaf[0].e[i] : ca12_value(S, ca12_sh.leaf[l].e[i]) == v;
            if (!same) {
                fprintf(stderr, "ca12 %s (%u,%u,%u), %u worker(s), %s: state %zu: leaf %u built another %s than leaf 0\n", cc->what, S->n, S->k, S->q,
                        W, R->tree ? "the tree" : "the TOGETHER task", i, l, S->backend == QISQ2_MAP ? "edge" : "diagram, by its counts,");
                return 1;
            }
        }
        if (!R->have_ref) {
            R->ref[i] = v;
        } else if (v != R->ref[i]) {
            fprintf(stderr, "ca12 %s (%u,%u,%u), %u worker(s), %s: state %zu has another %s than in the 1-worker run\n", cc->what, S->n, S->k, S->q, W,
                    R->tree ? "the tree" : "the TOGETHER task", i, S->backend == QISQ2_MAP ? "digest" : "count");
            return 1;
        }
    }
    if (!R->tree) {
        for (size_t i = 0; i < R->ns; i++) {
            if (!R->have_ref) {
                R->ref_cof[i] = ca12_sh.leaf[0].cof[i];
                R->ref_norm[i] = ca12_sh.leaf[0].norm[i];
                memcpy(R->ref_prob[i], ca12_sh.leaf[0].prob[i], sizeof(R->ref_prob[i]));
            }
            for (unsigned l = 0; l < leaves; l++) {
                bool same = ca12_sh.leaf[l].cof[i] == R->ref_cof[i] && ca12_close(S, ca12_sh.leaf[l].norm[i], R->ref_norm[i]);
                for (uint32_t j = 0; j < S->n; j++) same = same && ca12_close(S, ca12_sh.leaf[l].prob[i][j], R->ref_prob[i][j]);
                if (!same) {
                    fprintf(stderr, "ca12 %s (%u,%u,%u), %u worker(s): leaf %u read RD1, RD3 or RD4 of state %zu, built by leaf %u, other than the "
                                    "1-worker run (norm %.17g, there %.17g)\n", cc->what, S->n, S->k, S->q, W, l, i, (l + 1) % leaves,
                            ca12_sh.leaf[l].norm[i], R->ref_norm[i]);
                    return 1;
                }
            }
        }
    }
    R->have_ref = true;
    return 0;
}

static int
ca12(void)
{
    static const unsigned workers[] = { 1, 2, 8 };
    for (size_t c = 0; c < sizeof(ca12_cells) / sizeof(ca12_cells[0]); c++) {
        const ca12_cell_t *cc = &ca12_cells[c];
        ca12_run_t *R = (ca12_run_t *)calloc(1, sizeof(ca12_run_t));
        test_assert(R != NULL);
        R->cell = cc;
        (void)lgc_alphabet(LGC_AL6, R->al);
        if (cc->sparse) {
            R->ns = 24;
            for (size_t i = 0; i < R->ns; i++) {
                R->src[i].n = cc->n;
                R->src[i].seed = UINT64_C(2026111400) + i;
                R->src[i].al = R->al;
            }
        } else {
            R->corpus = (lgc_state_t *)calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
            test_assert(R->corpus != NULL);
            const size_t nc = lgc_corpus(cc->n, UINT64_C(2026111390) + c, R->corpus);
            for (size_t i = 0; i < nc; i++) {
                if (cc->backend == QISQ2_MAP && !R->corpus[i].exact) continue;
                R->src[R->ns].s = &R->corpus[i];
                R->src[R->ns].n = cc->n;
                R->ns++;
            }
        }
        test_assert(R->ns <= CA12_MAX_STATES);
        for (size_t w = 0; w < 3; w++) {
            for (int tree = 0; tree < 2; tree++) {
                R->tree = tree != 0;
                lgs_session_t S = lgs_session_of(cc->n, cc->k, cc->q, cc->backend, ca12_session);
                S.workers = workers[w];
                S.ctx = R;
                if (lgs_session_run(&S)) {
                    fprintf(stderr, "ca12: %s (%u,%u,%u) %s at %u worker(s), %s, failed\n", cc->what, cc->n, cc->k, cc->q,
                            cc->backend == QISQ2_MAP ? "exact" : "floats", workers[w], tree ? "the SPAWN tree" : "the TOGETHER task");
                    return 1;
                }
                const bool exact = cc->backend == QISQ2_MAP;
                if (!tree) {
                    printf("ca12 %s (%u,%u,%u) %s, %u worker(s), a TOGETHER task: %u leaves at work at once (asserted), each built %zu states: %s; "
                           "then each read RD1, RD3 and RD4 on the edges another leaf built: %s\n",
                           cc->what, cc->n, cc->k, cc->q, exact ? "exact" : "floats", workers[w], R->overlap, R->ns,
                           exact ? "equal edges in every leaf, the digests of the 1-worker run" : "equal counts in every leaf and in the 1-worker run",
                           exact ? "the values of the 1-worker run" : "the counts of the 1-worker run and its values within 1e-9");
                } else {
                    printf("ca12 %s (%u,%u,%u) %s, %u worker(s), a SPAWN tree of %u leaves, each built %zu states: %s\n", cc->what, cc->n, cc->k,
                           cc->q, exact ? "exact" : "floats", workers[w], CA12_LEAVES, R->ns,
                           exact ? "equal edges in every leaf, the digests of the 1-worker run" : "equal counts in every leaf and in the 1-worker run");
                    printf("ca12 leaves at work at once in the SPAWN tree, %s (%u,%u,%u), %u worker(s): %u of %u (Lace's choice, printed, not "
                           "asserted)\n", cc->what, cc->n, cc->k, cc->q, workers[w], R->overlap, CA12_LEAVES);
                }
            }
        }
        free(R->corpus);
        free(R);
    }
    return 0;
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_canon")) return 1;
    printf("test_limdd_gen_canon: the parts of steps T3 to T8, CA1 to CA14, and step T0's parts\n");
    /* First: ca9 forks its rows on the absolute rule before this process makes a weight table (D118). */
    if (lgs_part("ca9") && ca9()) return 1;
    /* CA9's rows through MakeEdge, also alone as part ca9t5. */
    if ((lgs_part("ca9") || lgs_part("ca9t5")) && ca9_makeedge()) return 1;
    if (lgs_part("ca1") && ca1()) return 1;
    if (lgs_part("ca2") && (ca2_r4() || ca2_makeedge())) return 1;
    if (lgs_part("ca3") && ca3()) return 1;
    if (lgs_part("ca4") && ca4()) return 1;
    if (lgs_part("ca5") && ca5()) return 1;
    if (lgs_part("ca6") && ca6()) return 1;
    if (lgs_part("ca7") && (ca7_fixtures() || ca7())) return 1;
    if (lgs_part("ca8") && ca8()) return 1;
    if (lgs_part("ca10") && ca10()) return 1;
    if (lgs_part("ca11") && ca11()) return 1;
    if (lgs_part("ca13") && ca13()) return 1;
    if (lgs_part("ca14") && ca14()) return 1;
    if (lgs_part("ca12") && ca12()) return 1;
    if (lgs_part("t0counters") && t0_counters()) return 1;
    if (lgs_part("t0lines") && t0_lines()) return 1;
    if (lgs_part("t0floats") && t0_floats()) return 1;
    if (lgs_part("t0digest") && t0_digest()) return 1;
    return 0;
}
