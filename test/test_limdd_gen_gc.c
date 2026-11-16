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
 * Collections and concurrency of the generalised LIMDD in the diagonal family: what a collection
 * keeps and what it lets go, the stores after a purge, the remap of the weights, collections inside a
 * build, and stores computed on many workers at once, compared by the structural digest of
 * limdd_gen_session.h (design_m3.md 6.4, 6.5).
 *
 * The parts are design_m3.md 7.1's GC1 to GC6 (step T8). Each names its own worker counts (design 8.2
 * item 1), so GLIMDD_TEST_WORKERS changes nothing here; every session that runs more than one worker
 * has tables of at least 2048 x workers buckets (D92) and a weight table of 2^18 (design 7.1, GC3's
 * row). States come from the corpus of design 7.3 (limdd_gen_oracle_m3.h), built by BD1, whose
 * callback looks each amplitude up at the leaf, so that no weight index is held across a collection
 * (design 3.2), or (GC6) from Sylvan BDDs by BD4.
 *   gc1  at 1 and 8 workers, exact and float: half of the states protected, every store and lift
 *        read, one collection: the node table holds exactly the nodes the protected roots reach and the
 *        body, LIM and stab tables exactly the cells their labels and their nodes' stores reach; the
 *        roots keep their amplitudes, each node its handle and its store's handle and rows. Then the
 *        other half is built again, on the buckets the collection freed, and the kept nodes' lifted
 *        stores, made again, have their rows of before.
 *   gc2  at 1 and 8 workers, on both backends: every state built again after a collection that kept
 *        half of them: the same digests; the kept ones the same edges (the same targets on floats); at 1
 *        worker some node of a state that was swept made again on a bucket a node held before; every
 *        node's store and its lifts to every level above it with the rows of a fresh session's, and at
 *        n = 3 each store the stabiliser of the node's state by brute force (lgo_stab).
 *   gc3  at 1 worker, on both backends: a weight table of 2^14 that may grow to 2^15, filled past half
 *        with weights no label holds, so that the collection remaps it (it fails if LIMDD_NO_WGT_GC is
 *        set): the table doubled; some live label's weight has a new index; all 2q powers of the omega
 *        table keep their values and absences, and phase(j) its value; the protected states their
 *        amplitudes and (exact) digests; built again, the same edges (on floats the same targets with
 *        those amplitudes: only gc2 and gc4 read digests on floats, design 6.5).
 *   gc4  at 1, 2 and 8 workers, on both backends: collections every N-th hook call per worker inside
 *        glimdd_from_amps (design 6.3): the digests of a build without collections. At 1 worker, on a
 *        weight table that may grow, filled past half once the first half of the states is built, so
 *        that the collection inside the next state's build remaps it while the first half is protected:
 *        exactly one collection per N hook calls, the table doubled in that state's build, and the first
 *        half's labels with their weights' values, some at new indices; at more workers at least one
 *        collection. Main sets glimdd_build_gc_every nonzero before each session, whose init must set
 *        it to 0 (D117). An alarm ends a build that never ends (D152).
 *   gc5  at 1 and 8 workers: after a collection, from the handles and never from a scan, the raw cells of
 *        every store that glimdd_node_stab and glimdd_stab_at give on the nodes the roots reach, at
 *        every level above each node and at level 0: a root cell has its root bit (46), bits 40 to 45
 *        clear and its level in bits 55 to 62, its list nL cells long, each a tail below 2^40, ending at
 *        0; and those cells are all the stab table holds.
 *   gc6  at 1, 2 and 8 workers: a basis state and a CSS coset on 16 qubits at k = 0 and k = 1, exact,
 *        every store read, a collection with nothing protected, and the state made again: no node has a
 *        store yet (the purge zeroed the slots); then the stores asked for at once, first by one task
 *        per worker on the root, then, after another such collection, by one task per node, each
 *        glimdd_node_stab and glimdd_stab_at(0, t): every store and lift with a fresh session's rows and
 *        the 1-worker run's.
 * The note's labels this test covers, by the table of design 7.2: none of its own; it holds the rows of
 * design_verification 2.5 (race builds and deep recomputation, GC6) and 2.6 (the collection's list,
 * GC1 to GC6).
 *
 * GLIMDD_TEST_WORKERS (1 to 8) is read as by every gen test, and GLIMDD_TEST_PARTS runs the parts it
 * names (design 7's conventions).
 */

#include <inttypes.h>
#include <math.h>
#include <sched.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include <lace.h>
#include <sylvan.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_lim.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_oracle_m3.h"
#include "limdd_gen_session.h"

#define GCT_MAX_WORKERS 8

/* calloc that stops the test when memory runs out, for the helpers that return no status. */
static void *
gct_calloc(size_t n, size_t size)
{
    void *p = calloc(n == 0 ? 1 : n, size);
    if (p == NULL) {
        fprintf(stderr, "test_limdd_gen_gc: out of memory\n");
        exit(1);
    }
    return p;
}

/* --- Weights and states ------------------------------------------------------------------------------- */

/* A value of the oracle header as a weight of the session's table, looked up when asked: 0 below 1e-12 on floats. */
static EVBDD_WGT
gct_weight(bool exact, lgq8_t x, lgo_cx z)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        if (!exact) {
            fprintf(stderr, "gct_weight: a value outside Q(zeta_8) asked for on exact weights\n");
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

/* BD1's callback on a state of the corpus: the weight looked up at the leaf, as design 3.2 asks of a build that may collect. */
typedef struct {
    const lgc_state_t *s;
    uint32_t n;
} gct_src_t;

static EVBDD_WGT
gct_amp_fn(uint64_t y, void *ctx)
{
    const gct_src_t *c = (const gct_src_t *)ctx;
    const uint64_t yo = lgs_rev(y, c->n);
    return gct_weight(c->s->exact, c->s->a[yo], c->s->z[yo]);
}

static LIMDD
gct_build(const lgs_session_t *S, const lgc_state_t *s)
{
    gct_src_t c = { s, S->n };
    return glimdd_from_amps(gct_amp_fn, &c);
}

/* The states of the corpus a session takes: all on floats, the exact ones on exact weights. Freed by the caller. */
static lgc_state_t *
gct_corpus(const lgs_session_t *S, uint64_t seed, size_t *count)
{
    lgc_state_t *C = (lgc_state_t *)gct_calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
    const size_t nc = lgc_corpus(S->n, seed, C);
    size_t m = 0;
    for (size_t i = 0; i < nc; i++)
        if (S->backend != QISQ2_MAP || C[i].exact) C[m++] = C[i];
    *count = m;
    return C;
}

/* A weight no label holds, made to fill the table: a + b sqrt 2 on exact weights, a random value on floats. */
static void
gct_junk_weight(uint64_t *rng)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        const long a = (long)(lgc_below(rng, 2000000)) - 1000000, b = (long)(lgc_below(rng, 2000000)) + 1;
        (void)qisq2_lookup(a, 1, b, 1, 0, 1, 0, 1);
    } else {
        const double re = 0.25 + (double)(lgc_rng(rng) >> 11) * 0x1.0p-53, im = (double)(lgc_rng(rng) >> 11) * 0x1.0p-53;
        (void)complex_lookup(re, im);
    }
}

/* Fills the weight table until the collector's estimate is past half of it, so that the next collection remaps it. */
static uint64_t
gct_fill_weights(uint64_t seed)
{
    uint64_t rng = seed, fills = 0;
    const uint64_t size = sylvan_get_edge_weight_table_size();
    while (wgt_table_entries_estimate() <= size / 2) {
        gct_junk_weight(&rng);
        fills++;
        test_assert(fills < size);
    }
    return fills;
}

/* A session of a part: the worker count it names, and at more than one worker a weight table of 2^18 (design 7.1). */
static lgs_session_t
gct_session(uint32_t n, uint32_t k, uint32_t q, int backend, unsigned workers, int (*fn)(const lgs_session_t *), void *ctx)
{
    lgs_session_t S = lgs_session_of(n, k, q, backend, fn);
    S.workers = workers;
    if (workers > 1) S.wgt = S.wgt_max = (size_t)1 << 18;
    S.ctx = ctx;
    return S;
}

static const char *
gct_backend(int backend)
{
    return backend == QISQ2_MAP ? "exact" : "floats";
}

/* --- Nodes, rows and maps -------------------------------------------------------------------------- */

/* The nodes edges reach, children first, each once. */
typedef struct {
    LIMDD_TARG *t;
    size_t n, cap, size;
    uint8_t *seen;
} gct_nodes_t;

static void
gct_nodes_init(gct_nodes_t *L)
{
    memset(L, 0, sizeof(*L));
    L->size = limdd_node_table_size();
    L->seen = (uint8_t *)gct_calloc(L->size, 1);
}

static void
gct_nodes_free(gct_nodes_t *L)
{
    free(L->t);
    free(L->seen);
    memset(L, 0, sizeof(*L));
}

static void
gct_walk(gct_nodes_t *L, LIMDD e)
{
    if (limdd_edge_is_zero(e)) return;
    const LIMDD_TARG t = limdd_target(e);
    if (t == LIMDD_TERMINAL || L->seen[t]) return;
    L->seen[t] = 1;
    gct_walk(L, limdd_node_low(t));
    gct_walk(L, limdd_node_high(t));
    if (L->n == L->cap) {
        L->cap = L->cap == 0 ? 64 : 2 * L->cap;
        L->t = (LIMDD_TARG *)realloc(L->t, L->cap * sizeof(LIMDD_TARG));
        if (L->t == NULL) {
            fprintf(stderr, "test_limdd_gen_gc: out of memory\n");
            exit(1);
        }
    }
    L->t[L->n++] = t;
}

/* The digest of a node: of the edge (I, t). */
static uint64_t
gct_node_digest(LIMDD_TARG t)
{
    return lgs_digest(limdd_bundle(LIMDD_LIM_IDENTITY, t));
}

/* A hash of the rows of the store h read at level: L, of a dual handle too, every lane; handle 1 has none. */
static uint64_t
gct_rows(uint64_t h, uint32_t level)
{
    const uint32_t nc = glimdd_level_M(level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(nc, nc);
    glimdd_stab_load_primal(h, level, GLIMDD_CMAP_FULL, &L);
    uint64_t d = lgs_hash(lgs_hash(UINT64_C(0x524f5753), level), L.nrows);
    for (uint32_t r = 0; r < L.nrows; r++) {
        const glimdd_dig_t *row = glimdd_mat_row(&L, r);
        for (uint32_t c = 0; c < nc; c++) d = lgs_hash(d, row[c]);
    }
    glimdd_scratch_close(f);
    return d;
}

/* A map of 64-bit keys to 64-bit values, open addressing. */
typedef struct {
    uint64_t *k, *v;
    uint8_t *u;
    size_t cap, n;
} gct_map_t;

static void
gct_map_init(gct_map_t *m)
{
    m->cap = 256;
    m->n = 0;
    m->k = (uint64_t *)gct_calloc(m->cap, sizeof(uint64_t));
    m->v = (uint64_t *)gct_calloc(m->cap, sizeof(uint64_t));
    m->u = (uint8_t *)gct_calloc(m->cap, 1);
}

static void
gct_map_free(gct_map_t *m)
{
    free(m->k);
    free(m->v);
    free(m->u);
    memset(m, 0, sizeof(*m));
}

static size_t
gct_map_slot(const gct_map_t *m, uint64_t key)
{
    size_t i = (size_t)lgs_mix(key) & (m->cap - 1);
    while (m->u[i] && m->k[i] != key) i = (i + 1) & (m->cap - 1);
    return i;
}

static bool
gct_map_get(const gct_map_t *m, uint64_t key, uint64_t *val)
{
    const size_t i = gct_map_slot(m, key);
    if (!m->u[i]) return false;
    *val = m->v[i];
    return true;
}

/* Puts key -> val; false if key is there with another value. */
static bool
gct_map_put(gct_map_t *m, uint64_t key, uint64_t val)
{
    if (2 * (m->n + 1) > m->cap) {
        gct_map_t g = { NULL, NULL, NULL, 2 * m->cap, 0 };
        g.k = (uint64_t *)gct_calloc(g.cap, sizeof(uint64_t));
        g.v = (uint64_t *)gct_calloc(g.cap, sizeof(uint64_t));
        g.u = (uint8_t *)gct_calloc(g.cap, 1);
        for (size_t i = 0; i < m->cap; i++)
            if (m->u[i]) (void)gct_map_put(&g, m->k[i], m->v[i]);
        gct_map_free(m);
        *m = g;
    }
    const size_t i = gct_map_slot(m, key);
    if (m->u[i]) return m->v[i] == val;
    m->u[i] = 1;
    m->k[i] = key;
    m->v[i] = val;
    m->n++;
    return true;
}

/* The key of a node's lifted store at a level. */
static uint64_t
gct_lift_key(uint64_t node_digest, uint32_t level)
{
    return lgs_hash(lgs_hash(node_digest, UINT64_C(0x4c494654)), level);
}

/* --- What a collection must keep ------------------------------------------------------------------- */

typedef struct {
    size_t nodes, body, lim, stab;
} gct_counts_t;

/* What the tables hold, between operations: the node table, and the body, LIM and stab tables of M2. */
static void
gct_counts_now(gct_counts_t *c)
{
    handoff_all();
    c->nodes = limdd_node_table_count();
    glimdd_table_counts(&c->body, &c->lim, &c->stab);
}

typedef struct {
    gct_counts_t c;
    uint8_t *body, *lim, *stab;
} gct_reach_t;

static void
gct_reach_body(gct_reach_t *R, uint64_t c)
{
    while (c != 0 && !R->body[c]) {
        R->body[c] = 1;
        R->c.body++;
        uint64_t w0, w1;
        glimdd_body_cell(c, &w0, &w1);
        c = w1 & GLIMDD_INDEX_MASK;
    }
}

static void
gct_reach_label(gct_reach_t *R, LIMDD_LIM l)
{
    if (R->lim[l]) return;
    R->lim[l] = 1;
    R->c.lim++;
    gct_reach_body(R, glimdd_lim_body(l));
}

/* A store's cells: its root cell and its list, each list cell's row body too. */
static int
gct_reach_stab(gct_reach_t *R, uint64_t h)
{
    if (h <= GLIMDD_STAB_TRIVIAL || R->stab[h]) return 0;
    R->stab[h] = 1;
    R->c.stab++;
    uint64_t w0, w1;
    glimdd_stab_cell(h, &w0, &w1);
    test_assert((w1 & GLIMDD_INDEX_MASK) == 0);
    uint64_t i = w0 & GLIMDD_INDEX_MASK;
    for (uint64_t c = 0; c < (w0 >> 40); c++) {
        uint64_t a, b;
        glimdd_stab_cell(i, &a, &b);
        if (!R->stab[i]) {
            R->stab[i] = 1;
            R->c.stab++;
        }
        gct_reach_body(R, a & GLIMDD_INDEX_MASK);
        i = b;
    }
    test_assert(i == 0);
    return 0;
}

/*
 * What the collector must keep of roots[0 .. nroots): the nodes they reach; IDENTITY, ZERO, the labels of the roots
 * and of every edge of those nodes, a zero edge's being ZERO; their bodies; and the store in each node's slot, with
 * its rows' bodies (design 6.4, M2 4.3). Lifted stores are kept by nothing.
 */
static int
gct_reach(const LIMDD *roots, size_t nroots, gct_counts_t *out)
{
    gct_reach_t R;
    memset(&R, 0, sizeof(R));
    R.body = (uint8_t *)gct_calloc(llmsset_get_size(glimdd_session.body), 1);
    R.lim = (uint8_t *)gct_calloc(llmsset_get_size(glimdd_session.lim), 1);
    R.stab = (uint8_t *)gct_calloc(llmsset_get_size(glimdd_session.stab), 1);
    gct_reach_label(&R, LIMDD_LIM_IDENTITY);
    gct_reach_label(&R, LIMDD_LIM_ZERO);
    gct_nodes_t L;
    gct_nodes_init(&L);
    for (size_t i = 0; i < nroots; i++) {
        gct_reach_label(&R, limdd_label(roots[i]));
        gct_walk(&L, roots[i]);
    }
    for (size_t i = 0; i < L.n; i++) {
        const LIMDD_TARG t = L.t[i];
        gct_reach_label(&R, limdd_label(limdd_node_low(t)));
        gct_reach_label(&R, limdd_label(limdd_node_high(t)));
        if (gct_reach_stab(&R, limdd_node_stab_raw(t))) return 1;
    }
    R.c.nodes = L.n;
    *out = R.c;
    gct_nodes_free(&L);
    free(R.body);
    free(R.lim);
    free(R.stab);
    return 0;
}

/* A collection called by a part, with every worker's history handed to every other around it (D82 (c)). */
static void
gct_collect(void)
{
    LACE_VARS;
    handoff_all();
    CALL(limdd_gc);
    handoff_all();
}

/* --- Stores asked for on every worker at once ---------------------------------------------------------- */

enum { GCT_LIFT_NONE, GCT_LIFT_ALL, GCT_LIFT_ZERO };

/* The most levels a job lifts a node's store to, at lift ALL: the parts that lift to every level have n <= 5. */
#define GCT_MAX_LEVELS 8

/*
 * What a task writes for one node: its store, its lifts, and in a tree that it is done, on lines of its own, so that
 * no two workers write one line; the part copies the handles out after the task (gct_job_copy).
 */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    uint64_t node, lift[GCT_MAX_LEVELS];
    _Atomic(uint32_t) done;
} gct_res_t;

/*
 * What a TOGETHER task or a tree of tasks asks of the nodes t[0 .. n): glimdd_node_stab of each, and glimdd_stab_at of
 * each at every level above it (lift ALL) or at level 0 (lift ZERO), into res[i]; after the task the part copies them
 * into hnode[i] and into hlift[i * stride + level] (lift ALL) or hlift[i] (lift ZERO). In a TOGETHER task each worker
 * takes a block of the nodes of its own, or (on_root) every worker asks for the first node's store and its lift to
 * level 0 into root_h[worker].
 */
typedef struct {
    const LIMDD_TARG *t;
    size_t n;
    gct_res_t *res;
    uint64_t *hnode, *hlift;
    uint32_t stride;
    int lift;
    bool on_root, wait_all;
} gct_job_t;

typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    uint64_t node, lift0;
} gct_root_h_t;

/* What the tasks count, on a line of their own: those that found a scratch frame open, started, finished, and the most at work at once. */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    _Atomic(uint32_t) bad, started, finished, overlap;
} gct_tally_t;

static gct_job_t gct_job;
static gct_root_h_t gct_root_h[GCT_MAX_WORKERS];
static gct_tally_t gct_tally;
static lgs_mark_t gct_go, gct_done[GCT_MAX_WORKERS];

/* The job's results, one zeroed record per node, before the part hands the job to the tasks. */
static void
gct_job_alloc(void)
{
    gct_job.res = (gct_res_t *)sylvan_alloc_padded((gct_job.n == 0 ? 1 : gct_job.n) * sizeof(gct_res_t));
    if (gct_job.res == NULL) {
        fprintf(stderr, "test_limdd_gen_gc: out of memory\n");
        exit(1);
    }
}

/* After the task, and after the part has taken what the tasks gave: the results into hnode and hlift. */
static void
gct_job_copy(void)
{
    for (size_t i = 0; i < gct_job.n; i++) {
        const gct_res_t *r = &gct_job.res[i];
        gct_job.hnode[i] = r->node;
        if (gct_job.lift == GCT_LIFT_ALL) {
            const uint32_t var = limdd_node_var(gct_job.t[i]);
            for (uint32_t l = 0; l < var; l++) gct_job.hlift[i * gct_job.stride + l] = r->lift[l];
        } else if (gct_job.lift == GCT_LIFT_ZERO) {
            gct_job.hlift[i] = r->lift[0];
        }
    }
    sylvan_free_padded(gct_job.res);
    gct_job.res = NULL;
}

static void
gct_job_node(size_t i)
{
    const LIMDD_TARG t = gct_job.t[i];
    const uint32_t var = limdd_node_var(t);
    gct_res_t *const r = &gct_job.res[i];
    r->node = glimdd_node_stab(t);
    if (gct_job.lift == GCT_LIFT_ALL) {
        for (uint32_t l = 0; l < var; l++) r->lift[l] = glimdd_stab_at(l, t);
    } else if (gct_job.lift == GCT_LIFT_ZERO) {
        r->lift[0] = glimdd_stab_at(0, t);
    }
}

/* How many tasks are at work now, started and not finished, into the most seen; sequentially consistent. */
static void
gct_sample(void)
{
    const uint32_t running = atomic_load(&gct_tally.started) - atomic_load(&gct_tally.finished);
    uint32_t seen = atomic_load(&gct_tally.overlap);
    while (running > seen && !atomic_compare_exchange_weak(&gct_tally.overlap, &seen, running)) {
    }
}

VOID_TASK_1(gct_job_task, int, unused)
{
    (void)unused;
    lgs_mark_take(&gct_go);
    const unsigned me = (unsigned)LACE_WORKER_ID, W = lace_workers();
    if (glimdd_scratch_depth() != 0) atomic_fetch_add(&gct_tally.bad, 1);
    atomic_fetch_add(&gct_tally.started, 1);
    if (gct_job.wait_all) {
        while (atomic_load(&gct_tally.started) < W) sched_yield();
    }
    gct_sample();
    if (gct_job.on_root) {
        const LIMDD_TARG t = gct_job.t[0];
        gct_root_h[me].node = glimdd_node_stab(t);
        gct_root_h[me].lift0 = glimdd_stab_at(0, t);
    } else {
        const size_t lo = gct_job.n * me / W, hi = gct_job.n * (me + 1) / W;
        for (size_t i = lo; i < hi; i++) gct_job_node(i);
    }
    if (glimdd_scratch_depth() != 0) atomic_fetch_add(&gct_tally.bad, 1);
    atomic_fetch_add(&gct_tally.finished, 1);
    lgs_mark_give(&gct_done[me]);
}

/* The job on every worker at once; what each worker wrote is handed to the part after it. Writes the most at work at once. */
static int
gct_together(uint32_t *overlap)
{
    if (!gct_job.on_root) gct_job_alloc();
    atomic_store(&gct_tally.bad, 0);
    atomic_store(&gct_tally.started, 0);
    atomic_store(&gct_tally.finished, 0);
    atomic_store(&gct_tally.overlap, 0);
    lgs_mark_give(&gct_go);
    TOGETHER(gct_job_task, 0);
    for (unsigned w = 0; w < lace_workers(); w++) lgs_mark_take(&gct_done[w]);
    test_assert(atomic_load(&gct_tally.bad) == 0 && atomic_load(&gct_tally.finished) == lace_workers());
    if (overlap != NULL) *overlap = atomic_load(&gct_tally.overlap);
    if (!gct_job.on_root) gct_job_copy();
    return 0;
}

/* One task per node of t[lo .. hi), by SPAWN and SYNC; each leaf releases its results on its record's own word. */
TASK_2(int, gct_node_tree, size_t, lo, size_t, hi)
{
    if (hi - lo == 1) {
        lgs_mark_take(&gct_go);
        if (glimdd_scratch_depth() != 0) return 1;
        atomic_fetch_add(&gct_tally.started, 1);
        gct_sample();
        gct_job_node(lo);
        atomic_fetch_add(&gct_tally.finished, 1);
        atomic_store_explicit(&gct_job.res[lo].done, 1, memory_order_release);
        return 0;
    }
    const size_t mid = lo + (hi - lo) / 2;
    SPAWN(gct_node_tree, mid, hi);
    const int a = CALL(gct_node_tree, lo, mid);
    const int b = SYNC(gct_node_tree);
    return a | b;
}

static int
gct_tree(void)
{
    LACE_VARS;
    gct_job_alloc();
    atomic_store(&gct_tally.started, 0);
    atomic_store(&gct_tally.finished, 0);
    atomic_store(&gct_tally.overlap, 0);
    lgs_mark_give(&gct_go);
    test_assert(CALL(gct_node_tree, 0, gct_job.n) == 0);
    for (size_t i = 0; i < gct_job.n; i++) test_assert(atomic_load_explicit(&gct_job.res[i].done, memory_order_acquire) == 1);
    gct_job_copy();
    return 0;
}

/* Every node's store and its lifts to every level above it, on every worker at once; the handles into hnode, hlift. */
static int
gct_stores(const gct_nodes_t *L, uint32_t n, uint64_t *hnode, uint64_t *hlift)
{
    test_assert(n <= GCT_MAX_LEVELS);
    memset(&gct_job, 0, sizeof(gct_job));
    gct_job.t = L->t;
    gct_job.n = L->n;
    gct_job.hnode = hnode;
    gct_job.hlift = hlift;
    gct_job.stride = n;
    gct_job.lift = GCT_LIFT_ALL;
    return gct_together(NULL);
}

/* --- gc1 ------------------------------------------------------------------------------------------------ */

typedef struct {
    uint32_t n, k, q;
    int backend;
} gct_cell_t;

typedef struct {
    uint64_t seed;
    uint64_t sessions, states, kept, nodes, lifts;
    gct_counts_t first;
} gc1_run_t;

static int
gc1_session(const lgs_session_t *S)
{
    gc1_run_t *R = (gc1_run_t *)S->ctx;
    size_t ns;
    lgc_state_t *C = gct_corpus(S, R->seed, &ns);
    LIMDD *E = (LIMDD *)calloc(ns, sizeof(LIMDD)), *P = (LIMDD *)calloc(ns, sizeof(LIMDD));
    test_assert(E != NULL && P != NULL);
    for (size_t i = 0; i < ns; i++) E[i] = gct_build(S, &C[i]);

    /* Every store and every lift, of every state's nodes: cells the collection must keep or let go. */
    gct_nodes_t A;
    gct_nodes_init(&A);
    for (size_t i = 0; i < ns; i++) gct_walk(&A, E[i]);
    uint64_t *ha = (uint64_t *)calloc(A.n, sizeof(uint64_t)), *la = (uint64_t *)calloc(A.n * S->n + 1, sizeof(uint64_t));
    test_assert(ha != NULL && la != NULL);
    if (gct_stores(&A, S->n, ha, la)) return 1;

    /* Half protected; what they reach recorded: amplitudes, nodes, slots, rows, lifted rows. */
    size_t nk = 0;
    for (size_t i = 0; i < ns; i += 2) {
        P[nk] = E[i];
        limdd_protect(&P[nk]);
        nk++;
    }
    const uint64_t N = UINT64_C(1) << S->n;
    lgo_cx *amp = (lgo_cx *)calloc(nk * N, sizeof(lgo_cx));
    test_assert(amp != NULL);
    for (size_t j = 0; j < nk; j++) lgs_dense(P[j], S->n, amp + j * N);
    gct_nodes_t K;
    gct_nodes_init(&K);
    for (size_t j = 0; j < nk; j++) gct_walk(&K, P[j]);
    uint64_t *slot = (uint64_t *)calloc(K.n, sizeof(uint64_t)), *rows = (uint64_t *)calloc(K.n, sizeof(uint64_t));
    uint64_t *lrows = (uint64_t *)calloc(K.n * S->n + 1, sizeof(uint64_t));
    test_assert(slot != NULL && rows != NULL && lrows != NULL);
    for (size_t i = 0; i < K.n; i++) {
        const LIMDD_TARG t = K.t[i];
        const uint32_t var = limdd_node_var(t);
        slot[i] = limdd_node_stab_raw(t);
        test_assert(slot[i] == (glimdd_tbit(t, 0) ? 0 : glimdd_node_stab(t)));
        rows[i] = gct_rows(glimdd_node_stab(t), var);
        for (uint32_t l = 0; l < var; l++) lrows[i * S->n + l] = gct_rows(glimdd_stab_at(l, t), l);
    }
    gct_counts_t want, got;
    if (gct_reach(P, nk, &want)) return 1;
    gct_counts_now(&got);
    test_assert(got.nodes == A.n && got.nodes > want.nodes);

    gct_collect();

    gct_counts_now(&got);
    if (got.nodes != want.nodes || got.body != want.body || got.lim != want.lim || got.stab != want.stab) {
        fprintf(stderr, "gc1 (%u,%u,%u) %s, %u worker(s): after the collection the tables hold %zu nodes and %zu body, %zu LIM and %zu stab cells; "
                        "the protected roots reach %zu, %zu, %zu and %zu\n", S->n, S->k, S->q, gct_backend(S->backend), S->workers,
                got.nodes, got.body, got.lim, got.stab, want.nodes, want.body, want.lim, want.stab);
        return 1;
    }
    for (size_t j = 0; j < nk; j++) {
        lgo_cx now[LGO_MAX_DIM];
        lgs_dense(P[j], S->n, now);
        if (!lgs_dense_eq(now, amp + j * N, N, 0.0)) {
            fprintf(stderr, "gc1 (%u,%u,%u) %s, %u worker(s): protected root %zu changed its amplitudes\n", S->n, S->k, S->q, gct_backend(S->backend),
                    S->workers, j);
            return 1;
        }
    }
    for (size_t i = 0; i < K.n; i++) {
        const LIMDD_TARG t = K.t[i];
        if (limdd_node_stab_raw(t) != slot[i] || gct_rows(glimdd_node_stab(t), limdd_node_var(t)) != rows[i]) {
            fprintf(stderr, "gc1 (%u,%u,%u) %s, %u worker(s): kept node %zu (var %u) has slot %" PRIu64 ", had %" PRIu64 ", or other rows\n", S->n, S->k,
                    S->q, gct_backend(S->backend), S->workers, i, limdd_node_var(t), limdd_node_stab_raw(t), slot[i]);
            return 1;
        }
    }

    /* The other half again, on the buckets the collection freed; then the kept nodes' lifts, made again. */
    for (size_t i = 1; i < ns; i += 2) E[i] = gct_build(S, &C[i]);
    gct_nodes_t B;
    gct_nodes_init(&B);
    for (size_t i = 1; i < ns; i += 2) gct_walk(&B, E[i]);
    uint64_t *hb = (uint64_t *)calloc(B.n + 1, sizeof(uint64_t)), *lb = (uint64_t *)calloc(B.n * S->n + 1, sizeof(uint64_t));
    test_assert(hb != NULL && lb != NULL);
    if (gct_stores(&B, S->n, hb, lb)) return 1;
    uint64_t *hk = (uint64_t *)calloc(K.n + 1, sizeof(uint64_t)), *lk = (uint64_t *)calloc(K.n * S->n + 1, sizeof(uint64_t));
    test_assert(hk != NULL && lk != NULL);
    if (gct_stores(&K, S->n, hk, lk)) return 1;
    uint64_t lifts = 0;
    for (size_t i = 0; i < K.n; i++) {
        const LIMDD_TARG t = K.t[i];
        const uint32_t var = limdd_node_var(t);
        test_assert(limdd_node_stab_raw(t) == slot[i] && gct_rows(hk[i], var) == rows[i]);
        for (uint32_t l = 0; l < var; l++, lifts++) {
            if (gct_rows(lk[i * S->n + l], l) != lrows[i * S->n + l]) {
                fprintf(stderr, "gc1 (%u,%u,%u) %s, %u worker(s): kept node %zu (var %u) lifted to level %u has other rows than before the collection\n",
                        S->n, S->k, S->q, gct_backend(S->backend), S->workers, i, var, l);
                return 1;
            }
        }
    }
    for (size_t j = 0; j < nk; j++) {
        lgo_cx now[LGO_MAX_DIM];
        lgs_dense(P[j], S->n, now);
        test_assert(lgs_dense_eq(now, amp + j * N, N, 0.0));
        limdd_unprotect(&P[j]);
    }
    if (R->sessions == 0) R->first = want;
    R->sessions++;
    R->states += ns;
    R->kept += nk;
    R->nodes += K.n;
    R->lifts += lifts;
    gct_nodes_free(&A);
    gct_nodes_free(&K);
    gct_nodes_free(&B);
    free(ha);
    free(la);
    free(hb);
    free(lb);
    free(hk);
    free(lk);
    free(slot);
    free(rows);
    free(lrows);
    free(amp);
    free(E);
    free(P);
    free(C);
    return 0;
}

static const gct_cell_t gc1_cells[] = { { 4, 1, 4, QISQ2_MAP }, { 3, 0, 8, QISQ2_MAP }, { 4, 1, 3, COMP_HASHMAP } };

static int
gc1(void)
{
    static const unsigned workers[] = { 1, 8 };
    for (size_t c = 0; c < sizeof(gc1_cells) / sizeof(gc1_cells[0]); c++) {
        const gct_cell_t *cc = &gc1_cells[c];
        for (size_t w = 0; w < 2; w++) {
            gc1_run_t R;
            memset(&R, 0, sizeof(R));
            R.seed = UINT64_C(2026111301) + c;
            lgs_session_t S = gct_session(cc->n, cc->k, cc->q, cc->backend, workers[w], gc1_session, &R);
            if (lgs_session_run(&S)) {
                fprintf(stderr, "gc1: the session (%u,%u,%u) %s at %u worker(s) failed\n", cc->n, cc->k, cc->q, gct_backend(cc->backend), workers[w]);
                return 1;
            }
            printf("gc1 (%u,%u,%u) %s, %u worker(s): %" PRIu64 " states, %" PRIu64 " protected; after the collection the node table holds the %zu "
                   "nodes they reach and the body, LIM and stab tables the %zu, %zu and %zu cells; amplitudes, %" PRIu64 " nodes' slots and rows "
                   "kept; %" PRIu64 " lifted stores made again after the rest was built on the freed buckets, their rows as before\n",
                   cc->n, cc->k, cc->q, gct_backend(cc->backend), workers[w], R.states, R.kept, R.first.nodes, R.first.body, R.first.lim,
                   R.first.stab, R.nodes, R.lifts);
        }
    }
    return 0;
}

/* --- gc2 ------------------------------------------------------------------------------------------------ */

/*
 * What a fresh session (one worker, no collection) gives a cell: each state's digest, and by node digest the rows of
 * the node's store and of its lifts to every level above it.
 */
typedef struct {
    uint64_t seed;
    uint64_t *digest;
    size_t ns;
    gct_map_t rows;
    /* the run's */
    uint64_t found, reused, checked, lifts, oracle;
} gc2_run_t;

/* The rows of every node of states E[0 .. ns) and of its lifts, into or against the map; the count of nodes. */
static int
gc2_rows(const lgs_session_t *S, gc2_run_t *R, const LIMDD *E, size_t ns, bool fill, const char *what)
{
    gct_nodes_t L;
    gct_nodes_init(&L);
    for (size_t i = 0; i < ns; i++) gct_walk(&L, E[i]);
    uint64_t *h = (uint64_t *)calloc(L.n + 1, sizeof(uint64_t)), *l = (uint64_t *)calloc(L.n * S->n + 1, sizeof(uint64_t));
    test_assert(h != NULL && l != NULL);
    if (gct_stores(&L, S->n, h, l)) return 1;
    for (size_t i = 0; i < L.n; i++) {
        const LIMDD_TARG t = L.t[i];
        const uint32_t var = limdd_node_var(t);
        const uint64_t d = gct_node_digest(t);
        for (uint32_t lev = 0; lev <= var; lev++) {
            const uint64_t key = lev == var ? d : gct_lift_key(d, lev);
            const uint64_t r = gct_rows(lev == var ? h[i] : l[i * S->n + lev], lev);
            uint64_t want = 0;
            if (fill) {
                test_assert(gct_map_put(&R->rows, key, r));
            } else if (!gct_map_get(&R->rows, key, &want) || want != r) {
                fprintf(stderr, "gc2 (%u,%u,%u) %s, %u worker(s): %s: node %zu (var %u) %s at level %u has other rows than a fresh session's\n", S->n,
                        S->k, S->q, gct_backend(S->backend), S->workers, what, i, var, lev == var ? "its store" : "lifted", lev);
                return 1;
            } else {
                R->checked++;
                if (lev < var) R->lifts++;
            }
        }
    }
    gct_nodes_free(&L);
    free(h);
    free(l);
    return 0;
}

/* The oracle's columns of a level (design 7.6): the set of column c is the oracle's set col[c]. */
static int
gc2_columns(const lgs_session_t *S, uint32_t level, const lgo_group_t *G, int *col)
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
        col[c] = G->pos[mask];
        test_assert(col[c] >= 0);
    }
    return 0;
}

/*
 * The store h of the node t, against the stabiliser of the node's state by brute force (design_verification 2.6):
 * every row an element of Stab(v), with its phase, and |L| = |Stab(v)|, where |L| is the product of q / a over the
 * pivots a of the Howell form.
 */
static int
gc2_oracle(const lgs_session_t *S, LIMDD_TARG t, uint64_t h)
{
    const uint32_t var = limdd_node_var(t), m = S->n - var, q = S->q, M = glimdd_level_M(var), nc = M + 1;
    lgo_cx v[LGO_MAX_DIM];
    const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, t);
    for (uint64_t y = 0; y < (UINT64_C(1) << m); y++) v[y] = lgs_amp(e, S->n, y);
    lgo_group_t G;
    lgo_group_init(&G, (int)m, (int)S->k, (int)q, false);
    int col[LGO_MAX_SETS];
    if (gc2_columns(S, var, &G, col)) return 1;
    lgo_set_t B;
    lgo_set_init(&B, &G);
    lgo_stab(&G, v, &B);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(nc, nc);
    glimdd_stab_load_primal(h, var, GLIMDD_CMAP_FULL, &L);
    uint64_t size = 1;
    bool members = true;
    for (uint32_t r = 0; r < L.nrows; r++) {
        const glimdd_dig_t *row = glimdd_mat_row(&L, r);
        uint32_t p = 0;
        while (p < nc && row[p] == 0) p++;
        test_assert(p < nc && q % row[p] == 0);
        size *= q / row[p];
        uint8_t d[LGO_MAX_SETS];
        memset(d, 0, sizeof(d));
        for (uint32_t c = 0; c < M; c++) d[col[c]] = (uint8_t)row[c];
        const lgo_lim_t g = lgo_lim_make(&G, 0, d, lgo_omega((long)q, (long)row[M]));
        members = members && lgo_set_contains(&B, &g);
    }
    glimdd_scratch_close(f);
    const uint64_t nb = (uint64_t)lgo_set_size(&B);
    lgo_set_free(&B);
    if (!members || size != nb) {
        fprintf(stderr, "gc2 (%u,%u,%u) %s, %u worker(s): the store of a node at var %u: rows in Stab(v) %s, |L| = %" PRIu64 ", |Stab(v)| = %" PRIu64 "\n",
                S->n, S->k, S->q, gct_backend(S->backend), S->workers, var, members ? "yes" : "NO", size, nb);
        return 1;
    }
    return 0;
}

static int
gc2_fresh(const lgs_session_t *S)
{
    gc2_run_t *R = (gc2_run_t *)S->ctx;
    size_t ns;
    lgc_state_t *C = gct_corpus(S, R->seed, &ns);
    LIMDD *E = (LIMDD *)calloc(ns, sizeof(LIMDD));
    R->digest = (uint64_t *)calloc(ns, sizeof(uint64_t));
    test_assert(E != NULL && R->digest != NULL);
    R->ns = ns;
    for (size_t i = 0; i < ns; i++) {
        E[i] = gct_build(S, &C[i]);
        R->digest[i] = lgs_digest(E[i]);
    }
    const int rc = gc2_rows(S, R, E, ns, true, "fresh");
    free(E);
    free(C);
    return rc;
}

static int
gc2_session(const lgs_session_t *S)
{
    gc2_run_t *R = (gc2_run_t *)S->ctx;
    size_t ns;
    lgc_state_t *C = gct_corpus(S, R->seed, &ns);
    test_assert(ns == R->ns);
    LIMDD *E = (LIMDD *)calloc(ns, sizeof(LIMDD)), *P = (LIMDD *)calloc(ns, sizeof(LIMDD));
    test_assert(E != NULL && P != NULL);
    for (size_t i = 0; i < ns; i++) {
        E[i] = gct_build(S, &C[i]);
        test_assert(lgs_digest(E[i]) == R->digest[i]);
    }
    if (gc2_rows(S, R, E, ns, false, "before the collection")) return 1;
    size_t nk = 0;
    for (size_t i = 0; i < ns; i += 2) {
        P[nk] = E[i];
        limdd_protect(&P[nk]);
        nk++;
    }
    /* The buckets every node held before, and the nodes the kept states reach. */
    gct_nodes_t A, K;
    gct_nodes_init(&A);
    gct_nodes_init(&K);
    for (size_t i = 0; i < ns; i++) gct_walk(&A, E[i]);
    for (size_t j = 0; j < nk; j++) gct_walk(&K, P[j]);

    gct_collect();

    /* Everything built again: the same digests; the kept states the same edges; the swept ones on reused buckets. */
    gct_nodes_t B;
    gct_nodes_init(&B);
    for (size_t i = 0; i < ns; i++) {
        E[i] = gct_build(S, &C[i]);
        if (lgs_digest(E[i]) != R->digest[i]) {
            fprintf(stderr, "gc2 (%u,%u,%u) %s, %u worker(s): state %zu built again after the collection has another digest\n", S->n, S->k, S->q,
                    gct_backend(S->backend), S->workers, i);
            return 1;
        }
        if (i % 2 == 0) {
            const LIMDD p = P[i / 2];
            const bool same = S->backend == QISQ2_MAP ? E[i] == p : limdd_target(E[i]) == limdd_target(p);
            if (!same) {
                fprintf(stderr, "gc2 (%u,%u,%u) %s, %u worker(s): kept state %zu built again is not found again\n", S->n, S->k, S->q,
                        gct_backend(S->backend), S->workers, i);
                return 1;
            }
            R->found++;
        } else {
            gct_walk(&B, E[i]);
        }
    }
    uint64_t reused = 0;
    for (size_t i = 0; i < B.n; i++)
        if (!K.seen[B.t[i]] && A.seen[B.t[i]]) reused++;
    if (S->workers == 1) test_assert(reused > 0);
    R->reused += reused;
    if (gc2_rows(S, R, E, ns, false, "after the collection")) return 1;
    if (S->n <= 3) {
        gct_nodes_t L;
        gct_nodes_init(&L);
        for (size_t i = 0; i < ns; i++) gct_walk(&L, E[i]);
        for (size_t i = 0; i < L.n; i++) {
            if (gc2_oracle(S, L.t[i], glimdd_node_stab(L.t[i]))) return 1;
            R->oracle++;
        }
        gct_nodes_free(&L);
    }
    for (size_t j = 0; j < nk; j++) limdd_unprotect(&P[j]);
    gct_nodes_free(&A);
    gct_nodes_free(&K);
    gct_nodes_free(&B);
    free(E);
    free(P);
    free(C);
    return 0;
}

static const gct_cell_t gc2_cells[] = {
    { 3, 1, 4, QISQ2_MAP }, { 5, 1, 2, QISQ2_MAP }, { 4, 0, 8, QISQ2_MAP }, { 3, 1, 3, COMP_HASHMAP }, { 4, 1, 4, COMP_HASHMAP },
};

static int
gc2(void)
{
    static const unsigned workers[] = { 1, 8 };
    for (size_t c = 0; c < sizeof(gc2_cells) / sizeof(gc2_cells[0]); c++) {
        const gct_cell_t *cc = &gc2_cells[c];
        gc2_run_t R;
        memset(&R, 0, sizeof(R));
        R.seed = UINT64_C(2026111321) + c;
        gct_map_init(&R.rows);
        lgs_session_t F = gct_session(cc->n, cc->k, cc->q, cc->backend, 1, gc2_fresh, &R);
        if (lgs_session_run(&F)) return 1;
        const size_t entries = R.rows.n;
        for (size_t w = 0; w < 2; w++) {
            R.found = R.reused = R.checked = R.lifts = R.oracle = 0;
            lgs_session_t S = gct_session(cc->n, cc->k, cc->q, cc->backend, workers[w], gc2_session, &R);
            if (lgs_session_run(&S)) {
                fprintf(stderr, "gc2: the session (%u,%u,%u) %s at %u worker(s) failed\n", cc->n, cc->k, cc->q, gct_backend(cc->backend), workers[w]);
                return 1;
            }
            printf("gc2 (%u,%u,%u) %s, %u worker(s): %zu states built again after a collection that kept half of them: the same digests, the %" PRIu64
                   " kept ones found again%s; %" PRIu64 " stores and lifts (%" PRIu64 " lifts) before and after with a fresh session's rows (%zu "
                   "entries)%s",
                   cc->n, cc->k, cc->q, gct_backend(cc->backend), workers[w], R.ns, R.found,
                   workers[w] == 1 ? ", swept ones made again on buckets nodes held before" : "", R.checked, R.lifts, entries,
                   cc->n <= 3 ? ", every store the brute-force stabiliser" : "");
            if (workers[w] == 1) printf(" (%" PRIu64 " nodes on reused buckets)", R.reused);
            if (cc->n <= 3) printf(" (%" PRIu64 " stores)", R.oracle);
            printf("\n");
        }
        gct_map_free(&R.rows);
        free(R.digest);
    }
    return 0;
}

/* --- gc3 ------------------------------------------------------------------------------------------------ */

/* The labels that edges hold, at their roots and on every edge of the nodes they reach, each once, with the index and the value of its weight. */
typedef struct {
    size_t n;
    LIMDD_LIM *lab;
    EVBDD_WGT *widx;
    complex_t *wval;
} gct_labels_t;

static void
gct_labels_record(const LIMDD *P, size_t np, gct_labels_t *R)
{
    gct_nodes_t L;
    gct_nodes_init(&L);
    for (size_t i = 0; i < np; i++) gct_walk(&L, P[i]);
    uint8_t *seen = (uint8_t *)gct_calloc(llmsset_get_size(glimdd_session.lim), 1);
    const size_t cap = np + 2 * L.n;
    R->n = 0;
    R->lab = (LIMDD_LIM *)gct_calloc(cap, sizeof(LIMDD_LIM));
    R->widx = (EVBDD_WGT *)gct_calloc(cap, sizeof(EVBDD_WGT));
    R->wval = (complex_t *)gct_calloc(cap, sizeof(complex_t));
    for (size_t i = 0; i < cap; i++) {
        const LIMDD e = i < np ? P[i] : ((i - np) % 2 == 0 ? limdd_node_low(L.t[(i - np) / 2]) : limdd_node_high(L.t[(i - np) / 2]));
        if (limdd_edge_is_zero(e)) continue;
        const LIMDD_LIM l = limdd_label(e);
        if (seen[l]) continue;
        seen[l] = 1;
        R->lab[R->n] = l;
        R->widx[R->n] = glimdd_lim_weight(l);
        R->wval[R->n] = weight_as_complex(R->widx[R->n]);
        R->n++;
    }
    free(seen);
    gct_nodes_free(&L);
}

/* After a remap: false if a recorded label's weight has another value (bit for bit), else how many have a new index into *moved. */
static bool
gct_labels_kept(const gct_labels_t *R, uint64_t *moved)
{
    *moved = 0;
    for (size_t i = 0; i < R->n; i++) {
        const EVBDD_WGT w = glimdd_lim_weight(R->lab[i]);
        const complex_t c = weight_as_complex(w);
        if (c.r != R->wval[i].r || c.i != R->wval[i].i) {
            fprintf(stderr, "a live label's weight is %.17g%+.17gi after the remap, was %.17g%+.17gi\n", c.r, c.i, R->wval[i].r, R->wval[i].i);
            return false;
        }
        *moved += w != R->widx[i];
    }
    return true;
}

static void
gct_labels_free(gct_labels_t *R)
{
    free(R->lab);
    free(R->widx);
    free(R->wval);
    memset(R, 0, sizeof(*R));
}

typedef struct {
    uint64_t seed;
    uint64_t fills, size_before, size_after, labels, moved, omega_moved, present, states;
} gc3_run_t;

static int
gc3_session(const lgs_session_t *S)
{
    gc3_run_t *R = (gc3_run_t *)S->ctx;
    size_t ns;
    lgc_state_t *C = gct_corpus(S, R->seed, &ns);
    LIMDD *P = (LIMDD *)calloc(ns, sizeof(LIMDD));
    uint64_t *dig = (uint64_t *)calloc(ns, sizeof(uint64_t));
    const uint64_t N = UINT64_C(1) << S->n;
    lgo_cx *amp = (lgo_cx *)calloc(ns * N, sizeof(lgo_cx));
    test_assert(P != NULL && dig != NULL && amp != NULL);
    for (size_t i = 0; i < ns; i++) {
        P[i] = gct_build(S, &C[i]);
        limdd_protect(&P[i]);
        dig[i] = lgs_digest(P[i]);
        lgs_dense(P[i], S->n, amp + i * N);
    }
    /* Every label the protected states hold, with its weight's index and value. */
    gct_labels_t lw;
    gct_labels_record(P, ns, &lw);
    /* The omega table: all 2q powers, which are absent, and phase(j). */
    const uint32_t q = S->q, q2 = 2 * q;
    EVBDD_WGT om[64];
    complex_t omv[64], ph[32];
    bool absent[64];
    test_assert(q2 <= 64);
    for (uint32_t j = 0; j < q2; j++) {
        om[j] = glimdd_omega2q_entry(j);
        absent[j] = om[j] == EVBDD_ZERO;
        if (!absent[j]) omv[j] = weight_as_complex(om[j]);
    }
    for (uint32_t j = 0; j < q; j++) ph[j] = weight_as_complex(glimdd_phase(j));

    /* Past half full with weights no label holds; the table may grow. */
    R->size_before = sylvan_get_edge_weight_table_size();
    test_assert(R->size_before == S->wgt && S->wgt_max >= 2 * S->wgt);
    R->fills = gct_fill_weights(R->seed);
    const uint64_t gen = limdd_lim_generation();
    gct_collect();
    if (getenv("LIMDD_NO_WGT_GC") != NULL) {
        fprintf(stderr, "gc3: LIMDD_NO_WGT_GC is set, so the collector does not remap the weights, which gc3 must see\n");
        return 1;
    }
    test_assert(limdd_lim_generation() == gen + 1);
    R->size_after = sylvan_get_edge_weight_table_size();
    if (R->size_after != 2 * R->size_before) {
        fprintf(stderr, "gc3 (%u,%u,%u) %s: the weight table holds %" PRIu64 " weights after the collection, %" PRIu64 " before: no remap into a "
                        "table of twice the size\n", S->n, S->k, S->q, gct_backend(S->backend), R->size_after, R->size_before);
        return 1;
    }
    /* The omega table's values and absences, at whatever indices the new table gave them. */
    uint64_t omega_moved = 0, present = 0;
    for (uint32_t j = 0; j < q2; j++) {
        const EVBDD_WGT w = glimdd_omega2q_entry(j);
        if ((w == EVBDD_ZERO) != absent[j]) {
            fprintf(stderr, "gc3 (%u,%u,%u) %s: w_2q^%u was %s and is %s after the remap\n", S->n, S->k, S->q, gct_backend(S->backend), j,
                    absent[j] ? "absent" : "present", absent[j] ? "present" : "absent");
            return 1;
        }
        if (absent[j]) continue;
        present++;
        const complex_t c = weight_as_complex(w);
        if (c.r != omv[j].r || c.i != omv[j].i) {
            fprintf(stderr, "gc3 (%u,%u,%u) %s: w_2q^%u is %.17g%+.17gi after the remap, was %.17g%+.17gi\n", S->n, S->k, S->q,
                    gct_backend(S->backend), j, c.r, c.i, omv[j].r, omv[j].i);
            return 1;
        }
        omega_moved += w != om[j];
    }
    for (uint32_t j = 0; j < q; j++) {
        const complex_t c = weight_as_complex(glimdd_phase(j));
        if (c.r != ph[j].r || c.i != ph[j].i) {
            fprintf(stderr, "gc3 (%u,%u,%u) %s: phase(%u) is %.17g%+.17gi after the remap, was %.17g%+.17gi\n", S->n, S->k, S->q,
                    gct_backend(S->backend), j, c.r, c.i, ph[j].r, ph[j].i);
            return 1;
        }
    }
    /* The live labels' weights: the same values, some at new indices. */
    uint64_t moved = 0;
    if (!gct_labels_kept(&lw, &moved)) {
        fprintf(stderr, "gc3 (%u,%u,%u) %s: a live label's weight changed its value in the remap\n", S->n, S->k, S->q, gct_backend(S->backend));
        return 1;
    }
    if (moved == 0) {
        fprintf(stderr, "gc3 (%u,%u,%u) %s: no live weight of %zu has a new index after the remap\n", S->n, S->k, S->q, gct_backend(S->backend), lw.n);
        return 1;
    }
    /*
     * The states: amplitudes as before, and digests on exact weights; built again, the same edges (on floats the same
     * targets, with those amplitudes). Only GC2 and GC4 compare digests on floats (design 6.5): a rebuilt label's value can
     * differ within the merge tolerance, which the digest's grid can split.
     */
    const bool exact = S->backend == QISQ2_MAP;
    for (size_t i = 0; i < ns; i++) {
        lgo_cx now[LGO_MAX_DIM];
        lgs_dense(P[i], S->n, now);
        double most = 0;
        for (uint64_t y = 0; y < N; y++) most = fmax(most, fmax(fabs(now[y].re - amp[i * N + y].re), fabs(now[y].im - amp[i * N + y].im)));
        const bool dig_differs = exact && lgs_digest(P[i]) != dig[i];
        if (!lgs_dense_eq(now, amp + i * N, N, exact ? 0.0 : 1e-9) || dig_differs) {
            fprintf(stderr, "gc3 (%u,%u,%u) %s: protected state %zu has other amplitudes (by up to %.3g) or another digest (%s) after the remap\n",
                    S->n, S->k, S->q, gct_backend(S->backend), i, most, dig_differs ? "yes" : exact ? "no" : "not compared on floats");
            return 1;
        }
    }
    for (size_t i = 0; i < ns; i++) {
        const LIMDD e = gct_build(S, &C[i]);
        bool same;
        if (exact) {
            same = e == P[i] && lgs_digest(e) == dig[i];
        } else {
            lgo_cx now[LGO_MAX_DIM];
            lgs_dense(e, S->n, now);
            same = limdd_target(e) == limdd_target(P[i]) && lgs_dense_eq(now, amp + i * N, N, 1e-9);
        }
        if (!same) {
            fprintf(stderr, "gc3 (%u,%u,%u) %s: state %zu built again after the remap is not the protected edge\n", S->n, S->k, S->q,
                    gct_backend(S->backend), i);
            return 1;
        }
    }
    R->labels = lw.n;
    R->moved = moved;
    R->omega_moved = omega_moved;
    R->present = present;
    R->states = ns;
    for (size_t i = 0; i < ns; i++) limdd_unprotect(&P[i]);
    gct_labels_free(&lw);
    free(P);
    free(dig);
    free(amp);
    free(C);
    return 0;
}

static const gct_cell_t gc3_cells[] = { { 4, 1, 8, QISQ2_MAP }, { 4, 0, 4, QISQ2_MAP }, { 4, 1, 8, COMP_HASHMAP }, { 3, 1, 3, COMP_HASHMAP } };

static int
gc3(void)
{
    for (size_t c = 0; c < sizeof(gc3_cells) / sizeof(gc3_cells[0]); c++) {
        const gct_cell_t *cc = &gc3_cells[c];
        gc3_run_t R;
        memset(&R, 0, sizeof(R));
        R.seed = UINT64_C(2026111341) + c;
        lgs_session_t S = gct_session(cc->n, cc->k, cc->q, cc->backend, 1, gc3_session, &R);
        /* A weight table that may grow (D86): on a pinned one the remap gives every weight its index back. */
        S.wgt = (size_t)1 << 14;
        S.wgt_max = (size_t)1 << 15;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "gc3: the session (%u,%u,%u) %s failed\n", cc->n, cc->k, cc->q, gct_backend(cc->backend));
            return 1;
        }
        printf("gc3 (%u,%u,%u) %s, 1 worker: %" PRIu64 " states protected; %" PRIu64 " weights filled the table past half; the remap doubled it "
               "from %" PRIu64 " to %" PRIu64 "; new indices for %" PRIu64 " of %" PRIu64 " live labels' weights and %" PRIu64 " of %" PRIu64
               " omega powers present (%u absent), the values the same; %s\n",
               cc->n, cc->k, cc->q, gct_backend(cc->backend), R.states, R.fills, R.size_before, R.size_after, R.moved, R.labels, R.omega_moved,
               R.present, 2 * cc->q - (unsigned)R.present,
               cc->backend == QISQ2_MAP ? "amplitudes, digests and phase(j) kept, and the states built again the same edges"
                                        : "amplitudes within 1e-9 and phase(j) kept, and the states built again on the same targets with those "
                                          "amplitudes (no digest on floats, design 6.5)");
    }
    return 0;
}

/* --- gc4 ------------------------------------------------------------------------------------------------ */

/* What main sets glimdd_build_gc_every to before each gc4 session, and how many sessions found it 0 after their init (D117). */
#define GC4_SET_BEFORE 7
static uint32_t gc4_resets_seen;

/*
 * The most seconds gc4's build with collections may take (a whole TSan run of this test at 8 workers takes about 16 s): a
 * collection that lets go of a label BD1 still holds does not stop the run but leaves it decoding freed cells forever
 * (D152), and the alarm makes that a failure here instead of at ctest's time limit. A session with more workers than the
 * CPUs Lace counts has GC4_ALARM_OVER_S: each collection's TOGETHERs then wait at Lace's barrier, which spins, for workers
 * that have no CPU, and the build of (5,1,4) at 8 workers took 204 s under ASan on 2 CPUs (D156).
 */
#define GC4_ALARM_S 300
#define GC4_ALARM_OVER_S 900

typedef struct {
    uint64_t seed, every;
    uint64_t states, calls, collections, size_before, size_after, fills, labels, moved;
    size_t half;
    unsigned cpus;
} gc4_run_t;

static int
gc4_session(const lgs_session_t *S)
{
    gc4_run_t *R = (gc4_run_t *)S->ctx;
    /* D117: main set it to GC4_SET_BEFORE just before this session, whatever the last session's quit did; init must have set it to 0. */
    if (glimdd_build_gc_every != 0) {
        fprintf(stderr, "gc4: glimdd_build_gc_every is %" PRIu64 " after the session's init; main set it to %d before the session\n",
                (uint64_t)glimdd_build_gc_every, GC4_SET_BEFORE);
        return 1;
    }
    gc4_resets_seen++;
    size_t ns;
    lgc_state_t *C = gct_corpus(S, R->seed, &ns);
    uint64_t *dig = (uint64_t *)calloc(ns, sizeof(uint64_t));
    LIMDD *P = (LIMDD *)calloc(ns, sizeof(LIMDD));
    test_assert(dig != NULL && P != NULL);
    /* The build without collections. */
    for (size_t i = 0; i < ns; i++) dig[i] = lgs_digest(gct_build(S, &C[i]));
    R->size_before = sylvan_get_edge_weight_table_size();
    if (S->workers == 1) test_assert(R->size_before == S->wgt && S->wgt_max >= 2 * S->wgt);
    /*
     * The same states again, with a collection at every every-th hook call of each worker; each edge protected once
     * built. At 1 worker the weight table is filled past half once the first half of the states is built, so that the
     * next collection, inside the build of state half (BD1 calls the hook 2^n - 1 > every times a state), remaps it
     * while the first half is protected and BD1's refs hold that state's edges so far: the first half's labels must keep
     * their weights' values, some at new indices (design 6.4's mid-flight weights, 8.4 R2, on a table that may grow, D86).
     */
    const uint64_t gen = limdd_lim_generation();
    R->half = S->workers == 1 ? ns / 2 : ns;
    gct_labels_t lw;
    memset(&lw, 0, sizeof(lw));
    bool remap_in_half = false;
    glimdd_build_gc_every = R->every;
    alarm(S->workers > R->cpus ? GC4_ALARM_OVER_S : GC4_ALARM_S);
    for (size_t i = 0; i < ns; i++) {
        if (i == R->half) {
            gct_labels_record(P, R->half, &lw);
            R->fills = gct_fill_weights(R->seed);
            test_assert(sylvan_get_edge_weight_table_size() == R->size_before);
        }
        P[i] = gct_build(S, &C[i]);
        limdd_protect(&P[i]);
        if (i == R->half) remap_in_half = sylvan_get_edge_weight_table_size() == 2 * R->size_before;
    }
    alarm(0);
    R->collections = limdd_lim_generation() - gen;
    R->calls = ns * ((UINT64_C(1) << S->n) - 1);
    for (size_t i = 0; i < ns; i++) {
        if (lgs_digest(P[i]) != dig[i]) {
            fprintf(stderr, "gc4 (%u,%u,%u) %s, %u worker(s): state %zu built with a collection every %" PRIu64 " hook calls has another digest than "
                            "without\n", S->n, S->k, S->q, gct_backend(S->backend), S->workers, i, R->every);
            return 1;
        }
    }
    R->size_after = sylvan_get_edge_weight_table_size();
    if (S->workers == 1) {
        /* One collection per every-th call of the one worker's count, which starts at 0 in a session's first block. */
        if (R->collections != R->calls / R->every || R->size_after != 2 * R->size_before || !remap_in_half) {
            fprintf(stderr, "gc4 (%u,%u,%u) %s, 1 worker: %" PRIu64 " collections in %" PRIu64 " hook calls at every %" PRIu64 ", and the weight "
                            "table %" PRIu64 " after %" PRIu64 ", %s inside the build of state %zu\n", S->n, S->k, S->q, gct_backend(S->backend),
                    R->collections, R->calls, R->every, R->size_after, R->size_before, remap_in_half ? "doubled" : "not doubled", R->half);
            return 1;
        }
        /* The first half's labels, protected across the remap: every weight's value kept, some at a new index. */
        uint64_t moved = 0;
        if (!gct_labels_kept(&lw, &moved)) {
            fprintf(stderr, "gc4 (%u,%u,%u) %s, 1 worker: a label of the %zu states protected before the remap changed its weight's value\n", S->n, S->k,
                    S->q, gct_backend(S->backend), R->half);
            return 1;
        }
        if (moved == 0) {
            fprintf(stderr, "gc4 (%u,%u,%u) %s, 1 worker: no weight of the %zu live labels of the %zu states protected before the remap has a new "
                            "index after it\n", S->n, S->k, S->q, gct_backend(S->backend), lw.n, R->half);
            return 1;
        }
        R->labels = lw.n;
        R->moved = moved;
        gct_labels_free(&lw);
    } else if (R->collections == 0) {
        fprintf(stderr, "gc4 (%u,%u,%u) %s, %u worker(s): no collection in %" PRIu64 " hook calls at every %" PRIu64 "\n", S->n, S->k, S->q,
                gct_backend(S->backend), S->workers, R->calls, R->every);
        return 1;
    }
    for (size_t i = 0; i < ns; i++) limdd_unprotect(&P[i]);
    R->states = ns;
    free(dig);
    free(P);
    free(C);
    return 0;
}

static const gct_cell_t gc4_cells[] = { { 5, 1, 4, QISQ2_MAP }, { 4, 0, 2, QISQ2_MAP }, { 4, 1, 3, COMP_HASHMAP } };

static int
gc4(void)
{
    static const unsigned workers[] = { 1, 2, 8 };
    gc4_resets_seen = 0;
    uint32_t sessions = 0;
    const unsigned cpus = lace_get_pu_count();
    for (size_t c = 0; c < sizeof(gc4_cells) / sizeof(gc4_cells[0]); c++) {
        const gct_cell_t *cc = &gc4_cells[c];
        for (size_t w = 0; w < 3; w++) {
            gc4_run_t R;
            memset(&R, 0, sizeof(R));
            R.seed = UINT64_C(2026111361) + c;
            R.every = 7;
            R.cpus = cpus;
            lgs_session_t S = gct_session(cc->n, cc->k, cc->q, cc->backend, workers[w], gc4_session, &R);
            if (workers[w] == 1) {
                /* A weight table that may grow (D86), filled past half in the build, so that a collection inside it remaps. */
                S.wgt = (size_t)1 << 14;
                S.wgt_max = (size_t)1 << 15;
            }
            /* From main, between sessions, where no operation runs (design 6.2): the session's init must set it to 0 (D117). */
            glimdd_build_gc_every = GC4_SET_BEFORE;
            if (lgs_session_run(&S)) {
                fprintf(stderr, "gc4: the session (%u,%u,%u) %s at %u worker(s) failed\n", cc->n, cc->k, cc->q, gct_backend(cc->backend), workers[w]);
                return 1;
            }
            sessions++;
            printf("gc4 (%u,%u,%u) %s, %u worker(s): %" PRIu64 " states built with a collection at every %" PRIu64 "-th hook call of a worker, the "
                   "digests of the build without collections; ",
                   cc->n, cc->k, cc->q, gct_backend(cc->backend), workers[w], R.states, R.every);
            if (workers[w] == 1)
                printf("%" PRIu64 " collections in %" PRIu64 " hook calls, one of them the remap into a table of %" PRIu64 " (%" PRIu64
                       " weights filled the table past half), inside the build of state %zu with the %zu before it protected: new indices for %" PRIu64
                       " of their %" PRIu64 " live labels' weights, the values the same\n",
                       R.collections, R.calls, R.size_after, R.fills, R.half, R.half, R.moved, R.labels);
            else
                printf("collections made inside the build (Lace's schedule decides how many)\n");
        }
    }
    if (gc4_resets_seen != sessions) {
        fprintf(stderr, "gc4: init set glimdd_build_gc_every to 0 in %u of the %u sessions\n", gc4_resets_seen, sessions);
        return 1;
    }
    printf("gc4: D117: each of %u sessions found glimdd_build_gc_every 0 after its init, where main had set it to %d just before the session\n",
           gc4_resets_seen, GC4_SET_BEFORE);
    return 0;
}

/* --- gc5 ------------------------------------------------------------------------------------------------ */

typedef struct {
    uint64_t seed;
    uint64_t roots, level0, lists, cells, handles;
} gc5_run_t;

/* The raw cells of the store h asked for at level, from the handle; each cell into seen, counted in *cells. */
static int
gc5_cells(const lgs_session_t *S, uint64_t h, uint32_t level, uint8_t *seen, uint64_t *cells, gc5_run_t *R)
{
    const size_t size = llmsset_get_size(glimdd_session.stab);
    test_assert(h >= 2 && h < size);
    uint64_t w0, w1;
    glimdd_stab_cell(h, &w0, &w1);
    const bool root_bit = ((w1 >> 46) & 1) == 1, low_clear = ((w1 >> 40) & 0x3f) == 0;
    const uint32_t lev = (uint32_t)((w1 >> 55) & 0xff);
    if (!root_bit || !low_clear || lev != level || (w1 >> 63) != 0 || ((w1 >> 47) & 0xff) != 0 || (w1 & GLIMDD_INDEX_MASK) != 0) {
        fprintf(stderr, "gc5 (%u,%u,%u), %u worker(s): the root cell %" PRIu64 " asked for at level %u has word1 0x%016" PRIx64 ": root bit %d, bits 40 "
                        "to 45 %s, level %u\n", S->n, S->k, S->q, S->workers, h, level, w1, root_bit, low_clear ? "clear" : "SET", lev);
        return 1;
    }
    if (!seen[h]) {
        seen[h] = 1;
        (*cells)++;
    }
    R->roots++;
    if (level == 0) R->level0++;
    const uint64_t nl = w0 >> 40;
    uint64_t i = w0 & GLIMDD_INDEX_MASK;
    for (uint64_t c = 0; c < nl; c++) {
        if (i < 2 || i >= size) {
            fprintf(stderr, "gc5 (%u,%u,%u), %u worker(s): the store %" PRIu64 " has a list of %" PRIu64 " cells, the %" PRIu64 "-th at %" PRIu64 "\n",
                    S->n, S->k, S->q, S->workers, h, nl, c, i);
            return 1;
        }
        uint64_t a, b;
        glimdd_stab_cell(i, &a, &b);
        if (b >= UINT64_C(1) << 40) {
            fprintf(stderr, "gc5 (%u,%u,%u), %u worker(s): the list cell %" PRIu64 " of the store %" PRIu64 " has word1 0x%016" PRIx64 ", no tail\n",
                    S->n, S->k, S->q, S->workers, i, h, b);
            return 1;
        }
        if (!seen[i]) {
            seen[i] = 1;
            (*cells)++;
        }
        i = b;
    }
    if (i != 0) {
        fprintf(stderr, "gc5 (%u,%u,%u), %u worker(s): the list of the store %" PRIu64 " does not end at 0 after its %" PRIu64 " cells\n", S->n, S->k,
                S->q, S->workers, h, nl);
        return 1;
    }
    R->lists += nl;
    return 0;
}

static int
gc5_session(const lgs_session_t *S)
{
    gc5_run_t *R = (gc5_run_t *)S->ctx;
    size_t ns;
    lgc_state_t *C = gct_corpus(S, R->seed, &ns);
    LIMDD *E = (LIMDD *)calloc(ns, sizeof(LIMDD)), *P = (LIMDD *)calloc(ns, sizeof(LIMDD));
    test_assert(E != NULL && P != NULL);
    for (size_t i = 0; i < ns; i++) E[i] = gct_build(S, &C[i]);
    gct_nodes_t A;
    gct_nodes_init(&A);
    for (size_t i = 0; i < ns; i++) gct_walk(&A, E[i]);
    uint64_t *ha = (uint64_t *)calloc(A.n + 1, sizeof(uint64_t)), *la = (uint64_t *)calloc(A.n * S->n + 1, sizeof(uint64_t));
    test_assert(ha != NULL && la != NULL);
    if (gct_stores(&A, S->n, ha, la)) return 1;
    size_t nk = 0;
    for (size_t i = 0; i < ns; i += 2) {
        P[nk] = E[i];
        limdd_protect(&P[nk]);
        nk++;
    }
    gct_collect();

    /* From the handles: every node the roots reach, its store and its lifts to every level above it. */
    gct_nodes_t K;
    gct_nodes_init(&K);
    for (size_t j = 0; j < nk; j++) gct_walk(&K, P[j]);
    uint64_t *hk = (uint64_t *)calloc(K.n + 1, sizeof(uint64_t)), *lk = (uint64_t *)calloc(K.n * S->n + 1, sizeof(uint64_t));
    test_assert(hk != NULL && lk != NULL);
    if (gct_stores(&K, S->n, hk, lk)) return 1;
    uint8_t *seen = (uint8_t *)calloc(llmsset_get_size(glimdd_session.stab), 1);
    test_assert(seen != NULL);
    uint64_t cells = 0;
    for (size_t i = 0; i < K.n; i++) {
        const uint32_t var = limdd_node_var(K.t[i]);
        for (uint32_t l = 0; l <= var; l++) {
            const uint64_t h = l == var ? hk[i] : lk[i * S->n + l];
            if (h == GLIMDD_STAB_TRIVIAL) continue;
            R->handles++;
            if (gc5_cells(S, h, l, seen, &cells, R)) return 1;
        }
    }
    gct_counts_t got;
    gct_counts_now(&got);
    if (got.stab != cells) {
        fprintf(stderr, "gc5 (%u,%u,%u), %u worker(s): the stab table holds %zu cells, the handles reach %" PRIu64 "\n", S->n, S->k, S->q, S->workers,
                got.stab, cells);
        return 1;
    }
    R->cells += cells;
    for (size_t j = 0; j < nk; j++) limdd_unprotect(&P[j]);
    gct_nodes_free(&A);
    gct_nodes_free(&K);
    free(ha);
    free(la);
    free(hk);
    free(lk);
    free(seen);
    free(E);
    free(P);
    free(C);
    return 0;
}

static const gct_cell_t gc5_cell_list[] = { { 4, 1, 4, QISQ2_MAP }, { 4, 0, 2, QISQ2_MAP }, { 5, 1, 2, QISQ2_MAP }, { 3, 2, 2, QISQ2_MAP } };

static int
gc5(void)
{
    static const unsigned workers[] = { 1, 8 };
    for (size_t c = 0; c < sizeof(gc5_cell_list) / sizeof(gc5_cell_list[0]); c++) {
        const gct_cell_t *cc = &gc5_cell_list[c];
        for (size_t w = 0; w < 2; w++) {
            gc5_run_t R;
            memset(&R, 0, sizeof(R));
            R.seed = UINT64_C(2026111381) + c;
            lgs_session_t S = gct_session(cc->n, cc->k, cc->q, cc->backend, workers[w], gc5_session, &R);
            if (lgs_session_run(&S)) {
                fprintf(stderr, "gc5: the session (%u,%u,%u) at %u worker(s) failed\n", cc->n, cc->k, cc->q, workers[w]);
                return 1;
            }
            printf("gc5 (%u,%u,%u) %s, %u worker(s): after a collection, %" PRIu64 " stores and lifts read from their handles: %" PRIu64 " root cells (%"
                   PRIu64 " at level 0), each with its root bit, bits 40 to 45 clear and the level asked for, lists of %" PRIu64 " cells in all, each "
                   "a tail; the %" PRIu64 " cells all the stab table holds\n",
                   cc->n, cc->k, cc->q, gct_backend(cc->backend), workers[w], R.handles, R.roots, R.level0, R.lists, R.cells);
            if (R.level0 == 0) {
                fprintf(stderr, "gc5 (%u,%u,%u): no store at level 0 was read\n", cc->n, cc->k, cc->q);
                return 1;
            }
        }
    }
    return 0;
}

/* --- gc6 ------------------------------------------------------------------------------------------------ */

#define GC6_N 16

/* The two states: |0...0>, and the CSS coset of parity constraints on neighbouring qubits, both indicator functions. */
static bool
gc6_member(int which, uint64_t y)
{
    if (which == 0) return y == 0;
    /* y_0 + y_1 = 1, y_2 = 0, y_3 + y_4 + y_5 = 0, y_6 + y_7 = 0, y_8 = 1, y_9 + y_10 = 1, y_11 + y_12 + y_13 = 1, y_14 + y_15 = 0 */
    static const struct { uint32_t mask, rhs; } con[] = {
        { 0x0003, 1 }, { 0x0004, 0 }, { 0x0038, 0 }, { 0x00c0, 0 }, { 0x0100, 1 }, { 0x0600, 1 }, { 0x3800, 1 }, { 0xc000, 0 },
    };
    for (size_t i = 0; i < sizeof(con) / sizeof(con[0]); i++)
        if ((uint32_t)__builtin_popcountll(y & con[i].mask) % 2 != con[i].rhs) return false;
    return true;
}

/* Sylvan's BDD of the state's indicator, variable j for qubit j, by sylvan_makenode from the truth table. */
static BDD
gc6_bdd(int which, uint32_t var, uint64_t y)
{
    if (var == GC6_N) return gc6_member(which, y) ? sylvan_true : sylvan_false;
    const BDD lo = gc6_bdd(which, var + 1, y), hi = gc6_bdd(which, var + 1, y | (UINT64_C(1) << var));
    return sylvan_makenode(var, lo, hi);
}

static const char *const gc6_name[2] = { "|0...0>", "a CSS coset" };

typedef struct {
    int which;
    gct_map_t fresh, one;       /* by node digest: the rows of its store and of its lift to level 0 */
    uint64_t root_digest, nodes, checked;
    uint32_t overlap;
} gc6_run_t;

/* Every node's store and lift to level 0, from hnode and hlift, against the fresh session's and (fill_one) into or against the 1-worker run's. */
static int
gc6_check(const lgs_session_t *S, gc6_run_t *R, const gct_nodes_t *L, const uint64_t *hn, const uint64_t *hl, bool fill_one, const char *how)
{
    for (size_t i = 0; i < L->n; i++) {
        const LIMDD_TARG t = L->t[i];
        const uint32_t var = limdd_node_var(t);
        const uint64_t d = gct_node_digest(t);
        test_assert(hn[i] == glimdd_node_stab(t));
        for (int lift = 0; lift < 2; lift++) {
            const uint64_t key = lift ? gct_lift_key(d, 0) : d;
            const uint64_t r = gct_rows(lift ? hl[i] : hn[i], lift ? 0 : var);
            uint64_t want = 0;
            if (!gct_map_get(&R->fresh, key, &want) || want != r) {
                fprintf(stderr, "gc6 %s (%u,%u,%u), %u worker(s), %s: node %zu at var %u, %s, has other rows than a fresh session's\n", gc6_name[R->which],
                        S->n, S->k, S->q, S->workers, how, i, var, lift ? "lifted to level 0" : "its store");
                return 1;
            }
            if (fill_one) {
                test_assert(gct_map_put(&R->one, key, r));
            } else if (!gct_map_get(&R->one, key, &want) || want != r) {
                fprintf(stderr, "gc6 %s (%u,%u,%u), %u worker(s), %s: node %zu at var %u, %s, has other rows than the 1-worker run's\n",
                        gc6_name[R->which], S->n, S->k, S->q, S->workers, how, i, var, lift ? "lifted to level 0" : "its store");
                return 1;
            }
            R->checked++;
        }
    }
    return 0;
}

static int
gc6_fresh(const lgs_session_t *S)
{
    gc6_run_t *R = (gc6_run_t *)S->ctx;
    const BDD f = gc6_bdd(R->which, 0, 0);
    const LIMDD e = glimdd_from_bdd(f);
    R->root_digest = lgs_digest(e);
    gct_nodes_t L;
    gct_nodes_init(&L);
    gct_walk(&L, e);
    for (size_t i = 0; i < L.n; i++) {
        const LIMDD_TARG t = L.t[i];
        const uint64_t d = gct_node_digest(t);
        test_assert(gct_map_put(&R->fresh, d, gct_rows(glimdd_node_stab(t), limdd_node_var(t))));
        test_assert(gct_map_put(&R->fresh, gct_lift_key(d, 0), gct_rows(glimdd_stab_at(0, t), 0)));
    }
    R->nodes = L.n;
    gct_nodes_free(&L);
    return 0;
}

/* The state made again after a collection with nothing protected: the same digest, and no slot written yet. */
static int
gc6_again(const lgs_session_t *S, gc6_run_t *R, BDD f, gct_nodes_t *L, LIMDD *out)
{
    gct_collect();
    gct_counts_t c;
    gct_counts_now(&c);
    test_assert(c.nodes == 0 && c.stab == 0 && c.body == 0 && c.lim == 2);
    const LIMDD e = glimdd_from_bdd(f);
    test_assert(lgs_digest(e) == R->root_digest);
    gct_nodes_init(L);
    gct_walk(L, e);
    test_assert(L->n == R->nodes);
    for (size_t i = 0; i < L->n; i++) {
        if (limdd_node_stab_raw(L->t[i]) != 0) {
            fprintf(stderr, "gc6 %s (%u,%u,%u), %u worker(s): node %zu at var %u, made again after the purge, has slot %" PRIu64 "\n", gc6_name[R->which],
                    S->n, S->k, S->q, S->workers, i, limdd_node_var(L->t[i]), limdd_node_stab_raw(L->t[i]));
            return 1;
        }
    }
    *out = e;
    return 0;
}

static int
gc6_session(const lgs_session_t *S)
{
    gc6_run_t *R = (gc6_run_t *)S->ctx;
    const unsigned W = S->workers;
    const BDD f = gc6_bdd(R->which, 0, 0);
    /* Built, every store read, so that the slots hold handles the purge must zero. */
    LIMDD e = glimdd_from_bdd(f);
    gct_nodes_t L;
    gct_nodes_init(&L);
    gct_walk(&L, e);
    for (size_t i = 0; i < L.n; i++) (void)glimdd_node_stab(L.t[i]);
    gct_nodes_free(&L);

    /* Round A: one task per worker on the root, all started before any asks. */
    if (gc6_again(S, R, f, &L, &e)) return 1;
    test_assert(L.t[L.n - 1] == limdd_target(e));
    uint64_t *hn = (uint64_t *)calloc(L.n, sizeof(uint64_t)), *hl = (uint64_t *)calloc(L.n, sizeof(uint64_t));
    test_assert(hn != NULL && hl != NULL);
    const LIMDD_TARG root = limdd_target(e);
    memset(&gct_job, 0, sizeof(gct_job));
    gct_job.t = &root;
    gct_job.n = 1;
    gct_job.on_root = true;
    gct_job.wait_all = true;
    if (gct_together(&R->overlap)) return 1;
    test_assert(R->overlap == W);
    for (unsigned w = 1; w < W; w++) test_assert(gct_root_h[w].node == gct_root_h[0].node && gct_root_h[w].lift0 == gct_root_h[0].lift0);
    for (size_t i = 0; i < L.n; i++) {
        hn[i] = glimdd_node_stab(L.t[i]);
        hl[i] = glimdd_stab_at(0, L.t[i]);
    }
    test_assert(hn[L.n - 1] == gct_root_h[0].node && hl[L.n - 1] == gct_root_h[0].lift0);
    if (gc6_check(S, R, &L, hn, hl, W == 1, "one task per worker on the root")) return 1;
    gct_nodes_free(&L);

    /* Round B: after another such collection, one task per node. */
    if (gc6_again(S, R, f, &L, &e)) return 1;
    memset(&gct_job, 0, sizeof(gct_job));
    gct_job.t = L.t;
    gct_job.n = L.n;
    gct_job.hnode = hn;
    gct_job.hlift = hl;
    gct_job.lift = GCT_LIFT_ZERO;
    if (gct_tree()) return 1;
    if (gc6_check(S, R, &L, hn, hl, false, "one task per node")) return 1;
    gct_nodes_free(&L);
    free(hn);
    free(hl);
    return 0;
}

static int
gc6(void)
{
    static const unsigned workers[] = { 1, 2, 8 };
    static const uint32_t ks[2] = { 0, 1 }, qs[2] = { 2, 4 };
    for (int which = 0; which < 2; which++) {
        for (int c = 0; c < 2; c++) {
            gc6_run_t R;
            memset(&R, 0, sizeof(R));
            R.which = which;
            gct_map_init(&R.fresh);
            gct_map_init(&R.one);
            lgs_session_t F = gct_session(GC6_N, ks[c], qs[c], QISQ2_MAP, 1, gc6_fresh, &R);
            F.bdd = true;
            if (lgs_session_run(&F)) return 1;
            for (size_t w = 0; w < 3; w++) {
                R.checked = 0;
                lgs_session_t S = gct_session(GC6_N, ks[c], qs[c], QISQ2_MAP, workers[w], gc6_session, &R);
                S.bdd = true;
                if (lgs_session_run(&S)) {
                    fprintf(stderr, "gc6: %s (%u,%u,%u) at %u worker(s) failed\n", gc6_name[which], GC6_N, ks[c], qs[c], workers[w]);
                    return 1;
                }
                printf("gc6 %s (%u,%u,%u), %u worker(s): %" PRIu64 " nodes, made again after a collection with nothing protected, none with a store; "
                       "their stores asked for by one task per worker on the root (%u at once) and, after another, by one task per node: %" PRIu64
                       " stores and lifts to level 0, each with a fresh session's rows and the 1-worker run's\n",
                       gc6_name[which], GC6_N, ks[c], qs[c], workers[w], R.nodes, R.overlap, R.checked);
            }
            gct_map_free(&R.fresh);
            gct_map_free(&R.one);
        }
    }
    return 0;
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_gc")) return 1;
    printf("test_limdd_gen_gc: GC1 to GC6, each at the worker counts it names\n");
    if (lgs_part("gc1") && gc1()) return 1;
    if (lgs_part("gc2") && gc2()) return 1;
    if (lgs_part("gc3") && gc3()) return 1;
    if (lgs_part("gc4") && gc4()) return 1;
    if (lgs_part("gc5") && gc5()) return 1;
    if (lgs_part("gc6") && gc6()) return 1;
    return 0;
}
