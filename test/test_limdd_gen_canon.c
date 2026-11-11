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
 * The parts of design_m3.md 7.1 are CA1 to CA14. They join from step T3 to step T7 (design 8); as of
 * step T3 this test holds CA9's rows of the sector and the clean of a scalar (design 3.3 to 3.5):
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
 * The note's labels this test covers, by the table of design 7.2: none yet (CA9 has no row there; its
 * rows check the scalar part of lem:normal (i) as rem:scalar-impl (2) and (3) describe it).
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
 * children, t0floats, t0digest's first session), and GLIMDD_TEST_PARTS runs the parts it names (design
 * 7's conventions). ca9 comes first in main, as its child on the absolute rule must be forked before
 * the process makes a weight table.
 */

#include <inttypes.h>
#include <math.h>
#include <signal.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include <lace.h>
#include <sylvan.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_sets.h"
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

/* body(arg) in a forked child with its stderr piped here: it must exit with status, saying text. */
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
        fprintf(stderr, "ca9: %s: wanted exit status %d saying \"%s\"; wait status %d, it said:\n%s\n", what, status, text, st, ca9_child_said);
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
    const int absolute_bad = ca9_fork(ca9_absolute_child, NULL, 0, "", "the rows on the absolute rule");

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
    if (ca9_fork(ca9_assert_child, &backend[0], 3, "8 % N == 0", "N = 16 on exact weights")) C.xassert.bad++;
    if (ca9_fork(ca9_assert_child, &backend[1], 3, "glimdd_session.q) % N == 0", "N = 3 on floats at q = 2")) C.xassert.bad++;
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

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_canon")) return 1;
    printf("test_limdd_gen_canon: the parts of step T3, CA9's sector and clean rows, and step T0's parts\n");
    /* First: ca9 forks its rows on the absolute rule before this process makes a weight table. */
    if (lgs_part("ca9") && ca9()) return 1;
    if (lgs_part("t0counters") && t0_counters()) return 1;
    if (lgs_part("t0lines") && t0_lines()) return 1;
    if (lgs_part("t0floats") && t0_floats()) return 1;
    if (lgs_part("t0digest") && t0_digest()) return 1;
    return 0;
}
