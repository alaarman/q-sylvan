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
 * Collections and concurrency of the generalised LIMDD with X in its group, G(k,q,X): milestone
 * M3's race and collection parts on sessions with X, compared by counts, amplitudes and store keys,
 * and the fibre lists of the stores walked at a collection (design_m4.md 6, 7.1, 7.11).
 *
 * The parts are design 7.1's XC12 and XG1 to XG6 (step U8 of design 8). Each names its own worker counts,
 * those of M3's CA12 and GC1 to GC6, so GLIMDD_TEST_WORKERS changes nothing here; every session that runs
 * more than one worker has tables of at least 2048 x workers buckets (D92) and a weight table of 2^18
 * (M3's GC3 row). States come from M3's corpus (limdd_gen_oracle_m3.h), built by BD1, whose callback looks
 * each amplitude up at the leaf, so that no weight index is held across a collection, from sparse states
 * (XC12, as M3's CA12), or (XG6) from Sylvan BDDs by BD4.
 *
 * WHAT IS COMPARED (design 6, 7.11 rule 5). With X, R2 orients a node by the indices of its children, which
 * follow creation order only within one task on a fresh table with no collection; so another run, another
 * worker count, a parallel build, or a collection that lets a node go and a later build that makes it again
 * may orient a node the other way, with other labels, edges and stores as values. Across those, a part
 * compares what no orientation changes: the per-level stored and quasi counts (prop:counts), the amplitudes
 * (against the state's own source, which is stronger than against another run), and the store key of design
 * 6 of each node a state reaches, as a sorted multiset: the node's level, R(S)'s reduced echelon basis and
 * L(S)'s profile (for each Howell row its pivot column and the order of its pivot entry). Within one session
 * and with no collection between, equal states give equal edges (thm:canon (d)), compared by handle on exact
 * weights; across a collection, the nodes it keeps keep their index, children and orientation, so their
 * stores are compared as values (the rows, R and the fibre elements) and the kept states built again are the
 * same edges. No line printed here carries a value that R2's order decides at more than one worker.
 *   xc12  the race (M3's CA12 with X): at 1, 2 and 8 workers, on the corpus at (5,1,4) exact and (5,1,3) on
 *         floats and on sparse states at (8,1,2) exact, every worker builds the same states at once as a leaf
 *         of a TOGETHER task that waits, with no time bound, until every leaf has started (D99: all at work
 *         at once, asserted); then each leaf reads RD1, RD3 and RD4 on the edges the next leaf built (D145).
 *         Again as the eight leaves of a SPAWN tree, whose overlap is Lace's choice, printed. Within a run:
 *         equal edges in every leaf (by handle on exact weights, by counts on floats, as CA12). Every edge:
 *         its amplitudes, its squared norm and each qubit's probability those of the source. Across runs:
 *         each state's counts, the store keys of the nodes on its paths, its cofactors' counts and what RD3
 *         and RD4 read, the 1-worker run's.
 *   xg1   GC1 with X, at 1 and 8 workers, exact and float: half of the states protected, every store and
 *         lift read, one collection: the node table holds exactly the nodes the protected roots reach and
 *         the body, LIM and stab tables exactly the cells their labels and their nodes' stores reach, the
 *         fibre lists and the fibre elements' bodies (X cells and digits) among them; the roots keep their
 *         amplitudes, each kept node its slot and its store as a value. The other half built again on the
 *         buckets the collection freed, and the kept nodes' lifted stores, made again, as before.
 *   xg2   GC2 with X, at 1 and 8 workers, on both backends: every state built again after a collection that
 *         kept half of them: the counts, the amplitudes and the store keys of every node and lift of a fresh
 *         session's (1 worker, no collection), before the collection and after; the kept ones the same edges
 *         (the same targets on floats), their nodes' stores the same values; at 1 worker some node of a swept
 *         state made again on a bucket a node held before; at n = 3 every node's store the brute-force
 *         stabiliser of the node's own state by handle (limdd_gen_oracle_m4.h's lgo4_store).
 *   xg3   GC3 with X, at 1 worker, on both backends: a weight table of 2^14 that may grow to 2^15 (D86),
 *         filled past half with weights no label holds, so that the collection remaps it: the table doubled;
 *         some live label's weight has a new index; all 2q powers of the omega table keep their values and
 *         absences, and phase(j) its value; the protected states their amplitudes; built again, the same
 *         edges (on floats the same targets with those amplitudes). Over the part some live label's weight
 *         is an odd power of w_2q, as design 6's paragraph on weights asks of XG3.
 *   xg4   GC4 with X, at 1, 2 and 8 workers, on both backends: collections every 7th hook call of a worker
 *         inside glimdd_from_amps: the counts, amplitudes and store keys of the build without collections
 *         in the same session. At 1 worker on a weight table that may grow, filled past half after half of
 *         the states, so that a collection inside the next build remaps it: one collection per 7 hook calls,
 *         the table doubled in that build, the first half's labels with their weights' values, some at new
 *         indices; at more workers at least one collection. Main sets glimdd_build_gc_every nonzero before
 *         each session, whose init must set it to 0 (D117). An alarm ends a build that never ends (design 7's
 *         convention (c), D156 (a)): 900 s where the session has more workers than lace_get_pu_count(),
 *         else 300 s; each session's line names it.
 *   xg5   GC5 with X, at 1 and 8 workers: after a collection, from the handles and never from a scan, the raw
 *         cells of every store glimdd_node_stab and glimdd_stab_at give on the nodes the roots reach, at every
 *         level above each node and at level 0: a root cell has its root bit (46), bits 40 to 45 clear, its
 *         level in bits 55 to 62, no dual bit, and in bits 47 to 54 and 40 to 63 of its two words the t and nL
 *         that the same store had before the collection, read then from its data; its row list nL cells long
 *         and its fibre list t cells long, each cell a tail below 2^40, both ending at 0; a row's body
 *         has digit cells and no X cell, a fibre element's begins with an X cell; and those cells are all the
 *         stab table holds. Each session walks some fibre list.
 *   xg6   GC6 with X, at 1, 2 and 8 workers: a CSS coset on 16 qubits at (0,2,X) and (1,4,X), exact, whose
 *         last qubit is free, so that every node's store has a fibre (X on that qubit), asserted; every store
 *         read, a collection with nothing protected, after which the slot of every bucket a node held is 0 (the
 *         purge; read before the state is made again, as with X MakeEdge reads its children's stores, ME5, and
 *         so writes the slots of every node it makes), and the state made again by BD4 with a fresh session's
 *         counts and amplitudes. So that a store is made again after a purge, deep (design_verification 2.5):
 *         twice a collection that keeps only the coset's labels, on edges to the leaf, the purge read again, and
 *         the nodes made again by hand from those labels, children first, each with its var and flag word, with
 *         no store (slot 0, asserted); the stores asked for at once, first by one task per worker on the root,
 *         the same handle in every task, then by one task per node, each glimdd_node_stab and glimdd_stab_at(0,
 *         t): every slot written after the asks and NodeStab or ST4X run on every node (ST1 recursing to the
 *         leaves); each node's store key and that of its lift, by the node's var (one node a var, asserted), a
 *         fresh session's and the 1-worker run's.
 * The note's labels this test covers, by the table of design 7.2: none of its own; it holds the rows of
 * design_verification 2.5 and 2.6 with X (race builds, deep recomputation, the collection's list).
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
#include "qsylvan_glimdd_ops.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_glimdd_xstab.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_inspect.h"
#include "qsylvan_limdd_lim.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_oracle_m3.h"
#include "limdd_gen_oracle_m4.h"
#include "limdd_gen_session.h"

#define XGT_MAX_WORKERS 8

/* calloc that stops the test when memory runs out, for the helpers that return no status. */
static void *
xgt_calloc(size_t n, size_t size)
{
    void *p = calloc(n == 0 ? 1 : n, size);
    if (p == NULL) {
        fprintf(stderr, "test_limdd_gen_xgc: out of memory\n");
        exit(1);
    }
    return p;
}

static const char *
xgt_backend(int backend)
{
    return backend == QISQ2_MAP ? "exact" : "floats";
}

/* --- Weights and states ------------------------------------------------------------------------------- */

/* A value of the oracle header as a weight of the session's table, looked up when asked: 0 below 1e-12 on floats. */
static EVBDD_WGT
xgt_weight(bool exact, lgq8_t x, lgo_cx z)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        if (!exact) {
            fprintf(stderr, "xgt_weight: a value outside Q(zeta_8) asked for on exact weights\n");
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
 * A state as BD1's callback reads it: one of the corpus, or (s NULL) a sparse one on AL6, a letter drawn per basis state
 * from a seed (M3's CA12). BD1 hands the callback the library's basis word, qubit j at bit j.
 */
typedef struct {
    const lgc_state_t *s;
    uint32_t n;
    uint64_t seed;
    const lgc_letter_t *al;
} xgt_src_t;

/* The letter of a sparse state at the library's basis word y, or NULL where the state is 0. */
static const lgc_letter_t *
xgt_sparse_letter(const xgt_src_t *c, uint64_t y)
{
    const uint64_t h = lgs_mix(c->seed ^ lgs_mix(y + 1));
    if (h % 8 != 0) return NULL;
    return &c->al[1 + (h >> 16) % 5];
}

static EVBDD_WGT
xgt_amp_fn(uint64_t y, void *ctx)
{
    const xgt_src_t *c = (const xgt_src_t *)ctx;
    if (c->s != NULL) {
        const uint64_t yo = lgs_rev(y, c->n);
        return xgt_weight(c->s->exact, c->s->a[yo], c->s->z[yo]);
    }
    const lgc_letter_t *l = xgt_sparse_letter(c, y);
    return l == NULL ? EVBDD_ZERO : xgt_weight(l->exact, l->x, l->z);
}

/* The source's amplitude at the basis state yo of the oracle's order, which puts qubit 0 at the high end of the word. */
static lgo_cx
xgt_src_value(const xgt_src_t *c, uint64_t yo)
{
    if (c->s != NULL) return c->s->z[yo];
    const lgc_letter_t *l = xgt_sparse_letter(c, lgs_rev(yo, c->n));
    return l == NULL ? lgo_c(0.0, 0.0) : l->z;
}

static LIMDD
xgt_build(const xgt_src_t *c)
{
    return glimdd_from_amps(xgt_amp_fn, (void *)c);
}

/*
 * Whether e has the source's amplitudes, within 1e-9 times the larger of 1 and the largest modulus (exact weights are
 * read as doubles, and a product of them can round otherwise than the source's double). On a worker.
 */
static bool
xgt_amps_ok(LIMDD e, const xgt_src_t *c)
{
    const uint64_t N = UINT64_C(1) << c->n;
    double scale = 1.0;
    for (uint64_t y = 0; y < N; y++) {
        const lgo_cx b = xgt_src_value(c, y);
        scale = fmax(scale, hypot(b.re, b.im));
    }
    for (uint64_t y = 0; y < N; y++) {
        const lgo_cx a = lgs_amp(e, c->n, y), b = xgt_src_value(c, y);
        if (fabs(a.re - b.re) > 1e-9 * scale || fabs(a.im - b.im) > 1e-9 * scale) return false;
    }
    return true;
}

/* The states of the corpus a session takes: all on floats, the exact ones on exact weights. Freed by the caller. */
static lgc_state_t *
xgt_corpus(const lgs_session_t *S, uint64_t seed, size_t *count)
{
    lgc_state_t *C = (lgc_state_t *)xgt_calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
    const size_t nc = lgc_corpus(S->n, seed, C);
    size_t m = 0;
    for (size_t i = 0; i < nc; i++)
        if (S->backend != QISQ2_MAP || C[i].exact) C[m++] = C[i];
    *count = m;
    return C;
}

/* The sources of a corpus's states. Freed by the caller. */
static xgt_src_t *
xgt_sources(const lgc_state_t *C, size_t ns, uint32_t n)
{
    xgt_src_t *src = (xgt_src_t *)xgt_calloc(ns, sizeof(xgt_src_t));
    for (size_t i = 0; i < ns; i++) {
        src[i].s = &C[i];
        src[i].n = n;
    }
    return src;
}

/* A weight no label holds, made to fill the table: a + b sqrt 2 on exact weights, a random value on floats. */
static void
xgt_junk_weight(uint64_t *rng)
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
xgt_fill_weights(uint64_t seed)
{
    uint64_t rng = seed, fills = 0;
    const uint64_t size = sylvan_get_edge_weight_table_size();
    while (wgt_table_entries_estimate() <= size / 2) {
        xgt_junk_weight(&rng);
        fills++;
        test_assert(fills < size);
    }
    return fills;
}

/* A session of a part with X: the worker count it names, and at more than one worker a weight table of 2^18. */
static lgs_session_t
xgt_session(uint32_t n, uint32_t k, uint32_t q, int backend, unsigned workers, int (*fn)(const lgs_session_t *), void *ctx)
{
    lgs_session_t S = lgs_session_of(n, k, q, backend, fn);
    S.x = true;
    S.workers = workers;
    if (workers > 1) S.wgt = S.wgt_max = (size_t)1 << 18;
    S.ctx = ctx;
    return S;
}

/* --- Walks (design 7's convention (f): every walk returns a status, and every caller checks it) ------------------ */

/* The nodes edges reach, children first, each once. */
typedef struct {
    LIMDD_TARG *t;
    size_t n, cap, size;
    uint8_t *seen;
} xgt_nodes_t;

static int
xgt_nodes_init(xgt_nodes_t *L)
{
    memset(L, 0, sizeof(*L));
    L->size = limdd_node_table_size();
    L->seen = (uint8_t *)calloc(L->size, 1);
    if (L->seen == NULL) {
        fprintf(stderr, "xgt_nodes_init: out of memory\n");
        return 1;
    }
    return 0;
}

static void
xgt_nodes_free(xgt_nodes_t *L)
{
    free(L->t);
    free(L->seen);
    memset(L, 0, sizeof(*L));
}

/* Adds the nodes e reaches to L; 1 with a message if L cannot grow. */
static int
xgt_walk(xgt_nodes_t *L, LIMDD e)
{
    if (limdd_edge_is_zero(e)) return 0;
    const LIMDD_TARG t = limdd_target(e);
    if (t == LIMDD_TERMINAL || L->seen[t]) return 0;
    L->seen[t] = 1;
    if (xgt_walk(L, limdd_node_low(t)) || xgt_walk(L, limdd_node_high(t))) return 1;
    if (L->n == L->cap) {
        const size_t cap = L->cap == 0 ? 64 : 2 * L->cap;
        LIMDD_TARG *g = (LIMDD_TARG *)realloc(L->t, cap * sizeof(LIMDD_TARG));
        if (g == NULL) {
            fprintf(stderr, "xgt_walk: out of memory at %zu nodes\n", L->n);
            return 1;
        }
        L->t = g;
        L->cap = cap;
    }
    L->t[L->n++] = t;
    return 0;
}

/* --- Stores: as values within a session, by key across sessions, runs and collections ---------------------- */

/*
 * A hash of the store h read at level as a value: L's rows on every lane, R's masks, and each fibre element's phase,
 * X-part and digits. Compared within one session only, where no orientation can change (design 6).
 */
static uint64_t
xgt_store_value(uint64_t h, uint32_t level)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xdata_t S = glimdd_xdata_load(h, level);
    const uint32_t M = glimdd_level_M(level);
    uint64_t d = lgs_hash(lgs_hash(UINT64_C(0x56414c55), level), S.L.nrows);
    for (uint32_t r = 0; r < S.L.nrows; r++) {
        const glimdd_dig_t *row = glimdd_mat_row(&S.L, r);
        for (uint32_t c = 0; c < S.L.ncols; c++) d = lgs_hash(d, row[c]);
    }
    d = lgs_hash(d, S.t);
    for (uint32_t i = 0; i < S.t; i++) {
        for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++) d = lgs_hash(lgs_hash(d, S.R[i].w[w]), S.th[i].x.w[w]);
        d = lgs_hash(d, S.th[i].p);
        for (uint32_t c = 0; c < M; c++) d = lgs_hash(d, S.th[i].d[c]);
    }
    glimdd_scratch_close(f);
    return d;
}

/*
 * The store key of design 6 of the store h read at level: the level, R's reduced echelon basis, and L's profile, for
 * each Howell row its pivot column and the order q / gcd(pivot, q) of its pivot entry. A conjugation by a LIM, which is
 * what another orientation of a node does to its store, keeps all three. Hashed into one word.
 */
static uint64_t
xgt_store_key(uint64_t h, uint32_t level)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xdata_t S = glimdd_xdata_load(h, level);
    uint64_t k = lgs_hash(UINT64_C(0x4b455953), level);
    k = lgs_hash(k, S.t);
    for (uint32_t i = 0; i < S.t; i++)
        for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++) k = lgs_hash(k, S.R[i].w[w]);
    glimdd_mat_find_pivots(&S.L);
    k = lgs_hash(k, S.L.nrows);
    const uint32_t q = glimdd_session.q;
    for (uint32_t r = 0; r < S.L.nrows; r++) {
        const uint32_t c = S.L.piv[r];
        const uint32_t v = glimdd_mat_row(&S.L, r)[c];
        k = lgs_hash(lgs_hash(k, c), q / zn_gcd(v, q));
    }
    glimdd_scratch_close(f);
    return k;
}

static int
xgt_u64_cmp(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return x < y ? -1 : x > y ? 1 : 0;
}

/*
 * The store keys of the nodes e reaches, each node's store at its var and (lifts) its lift to every level above it, as a
 * sorted multiset hashed into *out, their number into *count. 1 with a message if the walk fails. On a worker.
 */
static int
xgt_state_keys(LIMDD e, bool lifts, uint64_t *out, uint64_t *count)
{
    *out = 0;
    *count = 0;
    xgt_nodes_t L;
    if (xgt_nodes_init(&L)) return 1;
    if (xgt_walk(&L, e)) {
        xgt_nodes_free(&L);
        return 1;
    }
    size_t cap = 1;
    for (size_t i = 0; i < L.n; i++) cap += lifts ? (size_t)limdd_node_var(L.t[i]) + 1 : 1;
    uint64_t *k = (uint64_t *)calloc(cap, sizeof(uint64_t));
    if (k == NULL) {
        fprintf(stderr, "xgt_state_keys: out of memory for %zu keys\n", cap);
        xgt_nodes_free(&L);
        return 1;
    }
    size_t m = 0;
    for (size_t i = 0; i < L.n; i++) {
        const LIMDD_TARG t = L.t[i];
        const uint32_t var = limdd_node_var(t);
        k[m++] = xgt_store_key(glimdd_node_stab(t), var);
        if (lifts)
            for (uint32_t l = 0; l < var; l++) k[m++] = xgt_store_key(glimdd_stab_at(l, t), l);
    }
    qsort(k, m, sizeof(uint64_t), xgt_u64_cmp);
    uint64_t h = lgs_hash(UINT64_C(0x4d534554), m);
    for (size_t i = 0; i < m; i++) h = lgs_hash(h, k[i]);
    *out = h;
    *count = m;
    free(k);
    xgt_nodes_free(&L);
    return 0;
}

/* The per-level stored and quasi counts of e on n qubits (prop:counts), hashed into one word. */
static uint64_t
xgt_counts(LIMDD e, uint32_t n)
{
    size_t st[64 * LIMDD_PAULI_WORDS] = { 0 }, qu[64 * LIMDD_PAULI_WORDS] = { 0 };
    test_assert(n <= 64 * LIMDD_PAULI_WORDS);
    (void)limdd_quasi_counts(e, st, qu, n);
    uint64_t h = UINT64_C(0x434f554e5453);
    for (uint32_t j = 0; j < n; j++) h = lgs_hash(lgs_hash(h, st[j]), qu[j]);
    return h;
}

/* --- What a collection must keep ------------------------------------------------------------------- */

typedef struct {
    size_t nodes, body, lim, stab;
} xgt_counts_t;

/* What the tables hold, between operations: the node table, and the body, LIM and stab tables of M2. */
static void
xgt_counts_now(xgt_counts_t *c)
{
    handoff_all();
    c->nodes = limdd_node_table_count();
    glimdd_table_counts(&c->body, &c->lim, &c->stab);
}

typedef struct {
    xgt_counts_t c;
    uint8_t *body, *lim, *stab;
    size_t stab_size;
} xgt_reach_t;

/* A body chain from cell c: X cells and digit cells alike, by their tails. */
static void
xgt_reach_body(xgt_reach_t *R, uint64_t c)
{
    while (c != 0 && !R->body[c]) {
        R->body[c] = 1;
        R->c.body++;
        uint64_t w0 = 0, w1 = 0;
        glimdd_body_cell(c, &w0, &w1);
        c = w1 & GLIMDD_INDEX_MASK;
    }
}

static void
xgt_reach_label(xgt_reach_t *R, LIMDD_LIM l)
{
    if (R->lim[l]) return;
    R->lim[l] = 1;
    R->c.lim++;
    xgt_reach_body(R, glimdd_lim_body(l));
}

/*
 * A store's cells: its root cell, its row list from word0 (nL cells), its fibre list from word1 (t cells), each list
 * cell's body too (a row's digits; a fibre element's X cells and digits). 1 with a message if a list is not as long as
 * the root cell says or does not end at 0.
 */
static int
xgt_reach_stab(xgt_reach_t *R, uint64_t h)
{
    if (h <= GLIMDD_STAB_TRIVIAL || R->stab[h]) return 0;
    R->stab[h] = 1;
    R->c.stab++;
    uint64_t w0 = 0, w1 = 0;
    glimdd_stab_cell(h, &w0, &w1);
    const uint64_t head[2] = { w0 & GLIMDD_INDEX_MASK, w1 & GLIMDD_INDEX_MASK }, len[2] = { w0 >> 40, (w1 >> 47) & 0xff };
    for (int list = 0; list < 2; list++) {
        uint64_t i = head[list];
        for (uint64_t c = 0; c < len[list]; c++) {
            if (i < 2 || i >= R->stab_size) {
                fprintf(stderr, "xgt_reach_stab: the %s list of the store %" PRIu64 " has %" PRIu64 " cells, the %" PRIu64 "-th at %" PRIu64 "\n",
                        list ? "fibre" : "row", h, len[list], c, i);
                return 1;
            }
            uint64_t a = 0, b = 0;
            glimdd_stab_cell(i, &a, &b);
            if (!R->stab[i]) {
                R->stab[i] = 1;
                R->c.stab++;
            }
            xgt_reach_body(R, a & GLIMDD_INDEX_MASK);
            i = b;
        }
        if (i != 0) {
            fprintf(stderr, "xgt_reach_stab: the %s list of the store %" PRIu64 " does not end at 0 after %" PRIu64 " cells\n", list ? "fibre" : "row",
                    h, len[list]);
            return 1;
        }
    }
    return 0;
}

/*
 * What the collector must keep of roots[0 .. nroots): the nodes they reach; IDENTITY, ZERO, the labels of the roots
 * and of every edge of those nodes, a zero edge's being ZERO; their bodies; and the store in each node's slot, with
 * both its lists and their bodies (design 6, M2 4.3). Lifted stores are kept by nothing. 1 with a message on failure.
 */
static int
xgt_reach(const LIMDD *roots, size_t nroots, xgt_counts_t *out)
{
    xgt_reach_t R;
    memset(&R, 0, sizeof(R));
    R.stab_size = llmsset_get_size(glimdd_session.stab);
    R.body = (uint8_t *)xgt_calloc(llmsset_get_size(glimdd_session.body), 1);
    R.lim = (uint8_t *)xgt_calloc(llmsset_get_size(glimdd_session.lim), 1);
    R.stab = (uint8_t *)xgt_calloc(R.stab_size, 1);
    xgt_reach_label(&R, LIMDD_LIM_IDENTITY);
    xgt_reach_label(&R, LIMDD_LIM_ZERO);
    xgt_nodes_t L;
    int rc = xgt_nodes_init(&L);
    for (size_t i = 0; rc == 0 && i < nroots; i++) {
        xgt_reach_label(&R, limdd_label(roots[i]));
        rc = xgt_walk(&L, roots[i]);
    }
    for (size_t i = 0; rc == 0 && i < L.n; i++) {
        const LIMDD_TARG t = L.t[i];
        xgt_reach_label(&R, limdd_label(limdd_node_low(t)));
        xgt_reach_label(&R, limdd_label(limdd_node_high(t)));
        rc = xgt_reach_stab(&R, limdd_node_stab_raw(t));
    }
    R.c.nodes = L.n;
    *out = R.c;
    xgt_nodes_free(&L);
    free(R.body);
    free(R.lim);
    free(R.stab);
    return rc;
}

/* A collection called by a part, with every worker's history handed to every other around it (D82 (c)). */
static void
xgt_collect(void)
{
    LACE_VARS;
    handoff_all();
    CALL(limdd_gc);
    handoff_all();
}

/* --- Stores asked for on every worker at once ---------------------------------------------------------- */

enum { XGT_LIFT_NONE, XGT_LIFT_ALL, XGT_LIFT_ZERO };

/* The most levels a job lifts a node's store to, at lift ALL: the parts that lift to every level have n <= 5. */
#define XGT_MAX_LEVELS 8

/*
 * What a task writes for one node: its store, its lifts, and in a tree that it is done, on lines of its own, so that
 * no two workers write one line; the part copies the handles out after the task (xgt_job_copy).
 */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    uint64_t node, lift[XGT_MAX_LEVELS];
    _Atomic(uint32_t) done;
} xgt_res_t;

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
    xgt_res_t *res;
    uint64_t *hnode, *hlift;
    uint32_t stride;
    int lift;
    bool on_root, wait_all;
} xgt_job_t;

typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    uint64_t node, lift0;
} xgt_root_h_t;

/* What the tasks count, on a line of their own: those that found a scratch frame open, started, finished, and the most at work at once. */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    _Atomic(uint32_t) bad, started, finished, overlap;
} xgt_tally_t;

static xgt_job_t xgt_job;
static xgt_root_h_t xgt_root_h[XGT_MAX_WORKERS];
static xgt_tally_t xgt_tally;
static lgs_mark_t xgt_go, xgt_done[XGT_MAX_WORKERS];

/* The job's results, one zeroed record per node, before the part hands the job to the tasks. */
static void
xgt_job_alloc(void)
{
    xgt_job.res = (xgt_res_t *)sylvan_alloc_padded((xgt_job.n == 0 ? 1 : xgt_job.n) * sizeof(xgt_res_t));
    if (xgt_job.res == NULL) {
        fprintf(stderr, "test_limdd_gen_xgc: out of memory\n");
        exit(1);
    }
}

/* After the task, and after the part has taken what the tasks gave: the results into hnode and hlift. */
static void
xgt_job_copy(void)
{
    for (size_t i = 0; i < xgt_job.n; i++) {
        const xgt_res_t *r = &xgt_job.res[i];
        xgt_job.hnode[i] = r->node;
        if (xgt_job.lift == XGT_LIFT_ALL) {
            const uint32_t var = limdd_node_var(xgt_job.t[i]);
            for (uint32_t l = 0; l < var; l++) xgt_job.hlift[i * xgt_job.stride + l] = r->lift[l];
        } else if (xgt_job.lift == XGT_LIFT_ZERO) {
            xgt_job.hlift[i] = r->lift[0];
        }
    }
    sylvan_free_padded(xgt_job.res);
    xgt_job.res = NULL;
}

static void
xgt_job_node(size_t i)
{
    const LIMDD_TARG t = xgt_job.t[i];
    const uint32_t var = limdd_node_var(t);
    xgt_res_t *const r = &xgt_job.res[i];
    r->node = glimdd_node_stab(t);
    if (xgt_job.lift == XGT_LIFT_ALL) {
        for (uint32_t l = 0; l < var; l++) r->lift[l] = glimdd_stab_at(l, t);
    } else if (xgt_job.lift == XGT_LIFT_ZERO) {
        r->lift[0] = glimdd_stab_at(0, t);
    }
}

/* How many tasks are at work now, started and not finished, into the most seen; sequentially consistent. */
static void
xgt_sample(void)
{
    const uint32_t running = atomic_load(&xgt_tally.started) - atomic_load(&xgt_tally.finished);
    uint32_t seen = atomic_load(&xgt_tally.overlap);
    while (running > seen && !atomic_compare_exchange_weak(&xgt_tally.overlap, &seen, running)) {
    }
}

VOID_TASK_1(xgt_job_task, int, unused)
{
    (void)unused;
    lgs_mark_take(&xgt_go);
    const unsigned me = (unsigned)LACE_WORKER_ID, W = lace_workers();
    if (glimdd_scratch_depth() != 0) atomic_fetch_add(&xgt_tally.bad, 1);
    atomic_fetch_add(&xgt_tally.started, 1);
    if (xgt_job.wait_all) {
        while (atomic_load(&xgt_tally.started) < W) sched_yield();
    }
    xgt_sample();
    if (xgt_job.on_root) {
        const LIMDD_TARG t = xgt_job.t[0];
        xgt_root_h[me].node = glimdd_node_stab(t);
        xgt_root_h[me].lift0 = glimdd_stab_at(0, t);
    } else {
        const size_t lo = xgt_job.n * me / W, hi = xgt_job.n * (me + 1) / W;
        for (size_t i = lo; i < hi; i++) xgt_job_node(i);
    }
    if (glimdd_scratch_depth() != 0) atomic_fetch_add(&xgt_tally.bad, 1);
    atomic_fetch_add(&xgt_tally.finished, 1);
    lgs_mark_give(&xgt_done[me]);
}

/* The job on every worker at once; what each worker wrote is handed to the part after it. Writes the most at work at once. */
static int
xgt_together(uint32_t *overlap)
{
    if (!xgt_job.on_root) xgt_job_alloc();
    atomic_store(&xgt_tally.bad, 0);
    atomic_store(&xgt_tally.started, 0);
    atomic_store(&xgt_tally.finished, 0);
    atomic_store(&xgt_tally.overlap, 0);
    lgs_mark_give(&xgt_go);
    TOGETHER(xgt_job_task, 0);
    for (unsigned w = 0; w < lace_workers(); w++) lgs_mark_take(&xgt_done[w]);
    test_assert(atomic_load(&xgt_tally.bad) == 0 && atomic_load(&xgt_tally.finished) == lace_workers());
    if (overlap != NULL) *overlap = atomic_load(&xgt_tally.overlap);
    if (!xgt_job.on_root) xgt_job_copy();
    return 0;
}

/* One task per node of t[lo .. hi), by SPAWN and SYNC; each leaf releases its results on its record's own word. */
TASK_2(int, xgt_node_tree, size_t, lo, size_t, hi)
{
    if (hi - lo == 1) {
        lgs_mark_take(&xgt_go);
        if (glimdd_scratch_depth() != 0) return 1;
        atomic_fetch_add(&xgt_tally.started, 1);
        xgt_sample();
        xgt_job_node(lo);
        atomic_fetch_add(&xgt_tally.finished, 1);
        atomic_store_explicit(&xgt_job.res[lo].done, 1, memory_order_release);
        return 0;
    }
    const size_t mid = lo + (hi - lo) / 2;
    SPAWN(xgt_node_tree, mid, hi);
    const int a = CALL(xgt_node_tree, lo, mid);
    const int b = SYNC(xgt_node_tree);
    return a | b;
}

static int
xgt_tree(void)
{
    LACE_VARS;
    xgt_job_alloc();
    atomic_store(&xgt_tally.started, 0);
    atomic_store(&xgt_tally.finished, 0);
    atomic_store(&xgt_tally.overlap, 0);
    lgs_mark_give(&xgt_go);
    test_assert(CALL(xgt_node_tree, 0, xgt_job.n) == 0);
    for (size_t i = 0; i < xgt_job.n; i++) test_assert(atomic_load_explicit(&xgt_job.res[i].done, memory_order_acquire) == 1);
    xgt_job_copy();
    return 0;
}

/* Every node's store and its lifts to every level above it, on every worker at once; the handles into hnode, hlift. */
static int
xgt_stores(const xgt_nodes_t *L, uint32_t n, uint64_t *hnode, uint64_t *hlift)
{
    test_assert(n <= XGT_MAX_LEVELS);
    memset(&xgt_job, 0, sizeof(xgt_job));
    xgt_job.t = L->t;
    xgt_job.n = L->n;
    xgt_job.hnode = hnode;
    xgt_job.hlift = hlift;
    xgt_job.stride = n;
    xgt_job.lift = XGT_LIFT_ALL;
    return xgt_together(NULL);
}

/*
 * Every node's store and lifts, on every worker at once, then read again on this worker: the same handles, as nothing
 * can change them within the session (thm:canon (d), and a store is a function of its node). 1 with a message if not.
 */
static int
xgt_stores_checked(const lgs_session_t *S, const char *part, const xgt_nodes_t *L)
{
    uint64_t *h = (uint64_t *)xgt_calloc(L->n + 1, sizeof(uint64_t)), *l = (uint64_t *)xgt_calloc(L->n * S->n + 1, sizeof(uint64_t));
    if (xgt_stores(L, S->n, h, l)) return 1;
    for (size_t i = 0; i < L->n; i++) {
        const LIMDD_TARG t = L->t[i];
        const uint32_t var = limdd_node_var(t);
        bool same = glimdd_node_stab(t) == h[i];
        for (uint32_t lev = 0; lev < var; lev++) same = same && glimdd_stab_at(lev, t) == l[i * S->n + lev];
        if (!same) {
            fprintf(stderr, "%s (%u,%u,%u,X) %s, %u worker(s): node %zu (var %u): a store or lift asked for on every worker at once has another "
                            "handle than on this worker after it\n", part, S->n, S->k, S->q, xgt_backend(S->backend), S->workers, i, var);
            return 1;
        }
    }
    free(h);
    free(l);
    return 0;
}

typedef struct {
    uint32_t n, k, q;
    int backend;
} xgt_cell_t;

/* --- xc12 ------------------------------------------------------------------------------------------------ */

/*
 * The race of design 7.1's XC12, M3's CA12 with X (D99, D145): every worker builds the same states at once, as a leaf of
 * a TOGETHER task that waits, with no time bound, until every leaf has started; then, after all have built, each leaf
 * reads RD1, RD3 and RD4 on the edges the next leaf built. And again in a fresh session as the leaves of a SPAWN tree.
 */
#define XC12_MAX_STATES 40
#define XC12_LEAVES 8
#define XC12_MAX_N 8

typedef struct {
    const char *what;
    uint32_t n, k, q;
    int backend;
    bool sparse;
} xc12_cell_t;

static const xc12_cell_t xc12_cells[] = {
    { "the corpus", 5, 1, 4, QISQ2_MAP, false },
    { "sparse states", 8, 1, 2, QISQ2_MAP, true },
    { "the corpus", 5, 1, 3, COMP_HASHMAP, false },
};

/* What a run compares across runs of a state: its counts, the store keys of its nodes, its cofactors' counts, RD3, RD4. */
typedef struct {
    uint64_t counts, keys, cof;
    double norm, prob[XC12_MAX_N];
} xc12_val_t;

typedef struct {
    const xc12_cell_t *cell;
    xgt_src_t src[XC12_MAX_STATES];
    lgc_state_t *corpus;
    lgc_letter_t al[12];
    size_t ns;
    bool tree, have_ref;
    xc12_val_t ref[XC12_MAX_STATES];          /* the 1-worker TOGETHER run's */
    double src_norm[XC12_MAX_STATES], src_prob[XC12_MAX_STATES][XC12_MAX_N];
    uint32_t overlap;
    uint64_t keys;
} xc12_run_t;

/* What one leaf writes, its edges and its reads, on lines of its own, so that no two leaves write one line. */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    LIMDD e[XC12_MAX_STATES];
    uint64_t cof[XC12_MAX_STATES];
    double norm[XC12_MAX_STATES], prob[XC12_MAX_STATES][XC12_MAX_N];
} xc12_leaf_t;

/* The counts of leaves started, built and finished, and the most at work at once, on a line of their own. */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    _Atomic(uint32_t) started, built, finished, overlap;
} xc12_counts_t;

/* What the leaves share: the run, which they only read, the counts, and each leaf's results. */
static struct {
    const lgs_session_t *S;
    const xc12_run_t *R;
    xc12_counts_t c;
    xc12_leaf_t leaf[XC12_LEAVES];
} xc12_sh;

static lgs_mark_t xc12_go, xc12_built[XC12_LEAVES], xc12_done[XC12_LEAVES];

/* How many leaves are at work now, started and not finished, into the most seen; sequentially consistent, as the assert rests on it. */
static void
xc12_sample(void)
{
    const uint32_t running = atomic_load(&xc12_sh.c.started) - atomic_load(&xc12_sh.c.finished);
    uint32_t seen = atomic_load(&xc12_sh.c.overlap);
    while (running > seen && !atomic_compare_exchange_weak(&xc12_sh.c.overlap, &seen, running)) {
    }
}

/* RD1, RD3 and RD4 on e read at level 0: its cofactors at var 0 by their counts, its squared norm, each qubit's probability. */
static void
xc12_read(const lgs_session_t *S, LIMDD e, uint64_t *cof, double *norm, double *prob)
{
    LIMDD lo = limdd_zero_edge(), hi = limdd_zero_edge();
    glimdd_cofactors(e, 0, &lo, &hi);
    *cof = lgs_hash(xgt_counts(lo, S->n), xgt_counts(hi, S->n));
    *norm = glimdd_norm_squared(e);
    for (uint32_t j = 0; j < S->n; j++) prob[j] = glimdd_prob_qubit_one(e, j);
}

/*
 * A leaf's builds, each state once, from a place of its own in the list and on around it: leaf l of the TOGETHER task
 * starts at state 5 l, of the tree at 5 l + 3, so that the 1-worker TOGETHER run builds in the list's order and every
 * other run first meets the states in another order.
 */
static void
xc12_builds(unsigned leaf)
{
    const size_t ns = xc12_sh.R->ns, start = (5 * (size_t)leaf + (xc12_sh.R->tree ? 3 : 0)) % ns;
    for (size_t j = 0; j < ns; j++) {
        const size_t i = (start + j) % ns;
        xc12_sh.leaf[leaf].e[i] = xgt_build(&xc12_sh.R->src[i]);
        if (j % 4 == 3) xc12_sample();
    }
}

/* A leaf of the TOGETHER task: all leaves started before any builds, all built before any reads. */
VOID_TASK_1(xc12_together_task, int, unused)
{
    (void)unused;
    lgs_mark_take(&xc12_go);
    const unsigned me = (unsigned)LACE_WORKER_ID, W = lace_workers();
    atomic_fetch_add(&xc12_sh.c.started, 1);
    while (atomic_load(&xc12_sh.c.started) < W) sched_yield();
    xc12_sample();
    xc12_builds(me);
    lgs_mark_give(&xc12_built[me]);
    atomic_fetch_add(&xc12_sh.c.built, 1);
    while (atomic_load(&xc12_sh.c.built) < W) sched_yield();
    /* D145: RD on the edges another worker built, after the builds, all leaves at once. */
    const unsigned other = (me + 1) % W;
    lgs_mark_take(&xc12_built[other]);
    xc12_leaf_t *const mine = &xc12_sh.leaf[me];
    for (size_t i = 0; i < xc12_sh.R->ns; i++) xc12_read(xc12_sh.S, xc12_sh.leaf[other].e[i], &mine->cof[i], &mine->norm[i], mine->prob[i]);
    atomic_fetch_add(&xc12_sh.c.finished, 1);
    lgs_mark_give(&xc12_done[me]);
}

/* The SPAWN tree: 2^height leaves, each building every state. */
TASK_2(int, xc12_tree, uint32_t, height, uint32_t, leaf)
{
    if (height == 0) {
        lgs_mark_take(&xc12_go);
        atomic_fetch_add(&xc12_sh.c.started, 1);
        xc12_sample();
        xc12_builds(leaf);
        atomic_fetch_add(&xc12_sh.c.finished, 1);
        lgs_mark_give(&xc12_done[leaf]);
        return 0;
    }
    SPAWN(xc12_tree, height - 1, 2 * leaf + 1);
    const int a = CALL(xc12_tree, height - 1, 2 * leaf);
    const int b = SYNC(xc12_tree);
    return a | b;
}

/* Whether a value read agrees with b within 1e-9 times the larger of 1 and scale. */
static bool
xc12_close(double a, double b, double scale)
{
    return fabs(a - b) <= 1e-9 * fmax(1.0, scale);
}

static int
xc12_session(const lgs_session_t *S)
{
    LACE_VARS;
    xc12_run_t *R = (xc12_run_t *)S->ctx;
    const xc12_cell_t *cc = R->cell;
    const unsigned W = S->workers;
    const bool exact = S->backend == QISQ2_MAP;
    test_assert(lace_workers() == W && S->n <= XC12_MAX_N && glimdd_session.x);
    memset(xc12_sh.leaf, 0, sizeof(xc12_sh.leaf));
    xc12_sh.S = S;
    xc12_sh.R = R;
    atomic_store(&xc12_sh.c.started, 0);
    atomic_store(&xc12_sh.c.built, 0);
    atomic_store(&xc12_sh.c.finished, 0);
    atomic_store(&xc12_sh.c.overlap, 0);
    lgs_mark_give(&xc12_go);
    unsigned leaves;
    if (!R->tree) {
        TOGETHER(xc12_together_task, 0);
        leaves = W;
    } else {
        test_assert(CALL(xc12_tree, 3, 0) == 0);
        leaves = XC12_LEAVES;
    }
    for (unsigned l = 0; l < leaves; l++) lgs_mark_take(&xc12_done[l]);
    test_assert(atomic_load(&xc12_sh.c.finished) == leaves);
    R->overlap = atomic_load(&xc12_sh.c.overlap);
    const char *how = R->tree ? "the tree" : "the TOGETHER task";
    /* The TOGETHER task's leaves all waited for each other: all were at work at once. */
    if (!R->tree && R->overlap != W) {
        fprintf(stderr, "xc12 %s (%u,%u,%u,X), %u worker(s): %u leaves at work at once in the TOGETHER task, not %u\n", cc->what, S->n, S->k, S->q,
                W, R->overlap, W);
        return 1;
    }
    R->keys = 0;
    for (size_t i = 0; i < R->ns; i++) {
        const LIMDD e0 = xc12_sh.leaf[0].e[i];
        const uint64_t c0 = xgt_counts(e0, S->n);
        /* Within the run: equal edges in every leaf (by their counts on floats, as CA12), each with the source's amplitudes. */
        for (unsigned l = 0; l < leaves; l++) {
            const LIMDD e = xc12_sh.leaf[l].e[i];
            const bool same = exact ? e == e0 : xgt_counts(e, S->n) == c0;
            if (!same) {
                fprintf(stderr, "xc12 %s (%u,%u,%u,X), %u worker(s), %s: state %zu: leaf %u built another %s than leaf 0\n", cc->what, S->n, S->k,
                        S->q, W, how, i, l, exact ? "edge" : "diagram, by its counts,");
                return 1;
            }
            if ((l == 0 || !exact) && !xgt_amps_ok(e, &R->src[i])) {
                fprintf(stderr, "xc12 %s (%u,%u,%u,X), %u worker(s), %s: state %zu built by leaf %u has other amplitudes than its source\n", cc->what,
                        S->n, S->k, S->q, W, how, i, l);
                return 1;
            }
        }
        /* Across runs: the counts and the store keys of the state's nodes, the 1-worker run's (design 6, 7.11 rule 5). */
        uint64_t keys = 0, nk = 0;
        if (xgt_state_keys(e0, false, &keys, &nk)) {
            fprintf(stderr, "xc12 %s (%u,%u,%u,X), %u worker(s), %s: state %zu: the walk over its nodes failed\n", cc->what, S->n, S->k, S->q, W, how, i);
            return 1;
        }
        R->keys += nk;
        if (!R->have_ref) {
            R->ref[i].counts = c0;
            R->ref[i].keys = keys;
        } else if (c0 != R->ref[i].counts || keys != R->ref[i].keys) {
            fprintf(stderr, "xc12 %s (%u,%u,%u,X), %u worker(s), %s: state %zu has other %s than in the 1-worker run\n", cc->what, S->n, S->k, S->q, W,
                    how, i, c0 != R->ref[i].counts ? "per-level counts" : "store keys of its nodes");
            return 1;
        }
    }
    if (!R->tree) {
        for (size_t i = 0; i < R->ns; i++) {
            if (!R->have_ref) {
                R->ref[i].cof = xc12_sh.leaf[0].cof[i];
                R->ref[i].norm = xc12_sh.leaf[0].norm[i];
                memcpy(R->ref[i].prob, xc12_sh.leaf[0].prob[i], sizeof(R->ref[i].prob));
            }
            const double s = R->src_norm[i];
            for (unsigned l = 0; l < leaves; l++) {
                const xc12_leaf_t *Lf = &xc12_sh.leaf[l];
                /* RD3 and RD4 against the source and against the 1-worker run; the cofactors' counts the 1-worker run's. */
                bool same = Lf->cof[i] == R->ref[i].cof && xc12_close(Lf->norm[i], s, s) && xc12_close(Lf->norm[i], R->ref[i].norm, s);
                for (uint32_t j = 0; j < S->n; j++)
                    same = same && xc12_close(Lf->prob[i][j], R->src_prob[i][j], s) && xc12_close(Lf->prob[i][j], R->ref[i].prob[j], s);
                if (!same) {
                    fprintf(stderr, "xc12 %s (%u,%u,%u,X), %u worker(s): leaf %u read RD1, RD3 or RD4 of state %zu, built by leaf %u, other than the "
                                    "source or the 1-worker run (norm %.17g, the source's %.17g)\n", cc->what, S->n, S->k, S->q, W, l, i,
                            (l + 1) % leaves, Lf->norm[i], s);
                    return 1;
                }
            }
        }
    }
    R->have_ref = true;
    return 0;
}

static int
xc12(void)
{
    static const unsigned workers[] = { 1, 2, 8 };
    for (size_t c = 0; c < sizeof(xc12_cells) / sizeof(xc12_cells[0]); c++) {
        const xc12_cell_t *cc = &xc12_cells[c];
        xc12_run_t *R = (xc12_run_t *)xgt_calloc(1, sizeof(xc12_run_t));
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
            R->corpus = (lgc_state_t *)xgt_calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
            const size_t nc = lgc_corpus(cc->n, UINT64_C(2026111390) + c, R->corpus);
            for (size_t i = 0; i < nc; i++) {
                if (cc->backend == QISQ2_MAP && !R->corpus[i].exact) continue;
                R->src[R->ns].s = &R->corpus[i];
                R->src[R->ns].n = cc->n;
                R->ns++;
            }
        }
        test_assert(R->ns <= XC12_MAX_STATES && cc->n <= XC12_MAX_N);
        /* RD3 and RD4 of each source: its squared norm, and each qubit's share of it (qubit j at bit n - 1 - j of the oracle's order). */
        for (size_t i = 0; i < R->ns; i++) {
            for (uint64_t y = 0; y < (UINT64_C(1) << cc->n); y++) {
                const lgo_cx z = xgt_src_value(&R->src[i], y);
                const double m = z.re * z.re + z.im * z.im;
                R->src_norm[i] += m;
                for (uint32_t j = 0; j < cc->n; j++)
                    if ((y >> (cc->n - 1 - j)) & 1u) R->src_prob[i][j] += m;
            }
        }
        for (size_t w = 0; w < 3; w++) {
            for (int tree = 0; tree < 2; tree++) {
                R->tree = tree != 0;
                lgs_session_t S = xgt_session(cc->n, cc->k, cc->q, cc->backend, workers[w], xc12_session, R);
                if (lgs_session_run(&S)) {
                    fprintf(stderr, "xc12: %s (%u,%u,%u,X) %s at %u worker(s), %s, failed\n", cc->what, cc->n, cc->k, cc->q, xgt_backend(cc->backend),
                            workers[w], tree ? "the SPAWN tree" : "the TOGETHER task");
                    return 1;
                }
                const bool exact = cc->backend == QISQ2_MAP;
                if (!tree) {
                    printf("xc12 %s (%u,%u,%u,X) %s, %u worker(s), a TOGETHER task: %u leaves at work at once (asserted), each built %zu states: %s, "
                           "each with its source's amplitudes; the counts and the %" PRIu64 " store keys of the nodes they reach those of the 1-worker "
                           "run; then each read RD1, RD3 and RD4 on the edges another leaf built: the source's norm and probabilities, the 1-worker "
                           "run's cofactor counts and values within 1e-9\n",
                           cc->what, cc->n, cc->k, cc->q, xgt_backend(cc->backend), workers[w], R->overlap, R->ns,
                           exact ? "equal edges in every leaf" : "equal counts in every leaf", R->keys);
                } else {
                    printf("xc12 %s (%u,%u,%u,X) %s, %u worker(s), a SPAWN tree of %u leaves, each built %zu states: %s, each with its source's "
                           "amplitudes; the counts and the %" PRIu64 " store keys those of the 1-worker run\n",
                           cc->what, cc->n, cc->k, cc->q, xgt_backend(cc->backend), workers[w], XC12_LEAVES, R->ns,
                           exact ? "equal edges in every leaf" : "equal counts in every leaf", R->keys);
                    printf("xc12 leaves at work at once in the SPAWN tree, %s (%u,%u,%u,X), %u worker(s): %u of %u (Lace's choice, printed, not "
                           "asserted)\n", cc->what, cc->n, cc->k, cc->q, workers[w], R->overlap, XC12_LEAVES);
                }
            }
        }
        free(R->corpus);
        free(R);
    }
    return 0;
}

/* --- xg1 ------------------------------------------------------------------------------------------------ */

typedef struct {
    uint64_t seed;
    uint64_t states, kept, nodes, lifts, fibred;
    xgt_counts_t want;
} xg1_run_t;

static int
xg1_session(const lgs_session_t *S)
{
    xg1_run_t *R = (xg1_run_t *)S->ctx;
    size_t ns;
    lgc_state_t *C = xgt_corpus(S, R->seed, &ns);
    xgt_src_t *src = xgt_sources(C, ns, S->n);
    LIMDD *E = (LIMDD *)xgt_calloc(ns, sizeof(LIMDD)), *P = (LIMDD *)xgt_calloc(ns, sizeof(LIMDD));
    for (size_t i = 0; i < ns; i++) E[i] = xgt_build(&src[i]);

    /* Every store and every lift, of every state's nodes: cells the collection must keep or let go. */
    xgt_nodes_t A;
    if (xgt_nodes_init(&A)) return 1;
    for (size_t i = 0; i < ns; i++)
        if (xgt_walk(&A, E[i])) return 1;
    if (xgt_stores_checked(S, "xg1", &A)) return 1;

    /* Half protected; what they reach recorded: amplitudes, nodes, slots, stores and lifted stores as values. */
    size_t nk = 0;
    for (size_t i = 0; i < ns; i += 2) {
        P[nk] = E[i];
        limdd_protect(&P[nk]);
        nk++;
    }
    const uint64_t N = UINT64_C(1) << S->n;
    lgo_cx *amp = (lgo_cx *)xgt_calloc(nk * N, sizeof(lgo_cx));
    for (size_t j = 0; j < nk; j++) lgs_dense(P[j], S->n, amp + j * N);
    xgt_nodes_t K;
    if (xgt_nodes_init(&K)) return 1;
    for (size_t j = 0; j < nk; j++)
        if (xgt_walk(&K, P[j])) return 1;
    uint64_t *slot = (uint64_t *)xgt_calloc(K.n, sizeof(uint64_t)), *val = (uint64_t *)xgt_calloc(K.n, sizeof(uint64_t));
    uint64_t *lval = (uint64_t *)xgt_calloc(K.n * S->n + 1, sizeof(uint64_t));
    uint64_t fibred = 0;
    for (size_t i = 0; i < K.n; i++) {
        const LIMDD_TARG t = K.t[i];
        const uint32_t var = limdd_node_var(t);
        slot[i] = limdd_node_stab_raw(t);
        /* With X the flags' answer is KT_0 and rho, bit 63 of the node (design 2.2): no slot is written for it. */
        test_assert(slot[i] == (limdd_node_stab_is_trivial(t) ? 0 : glimdd_node_stab(t)));
        val[i] = xgt_store_value(glimdd_node_stab(t), var);
        if (slot[i] > GLIMDD_STAB_TRIVIAL) {
            uint64_t w0 = 0, w1 = 0;
            glimdd_stab_cell(slot[i], &w0, &w1);
            fibred += ((w1 >> 47) & 0xff) != 0;
        }
        for (uint32_t l = 0; l < var; l++) lval[i * S->n + l] = xgt_store_value(glimdd_stab_at(l, t), l);
    }
    xgt_counts_t want, got;
    if (xgt_reach(P, nk, &want)) return 1;
    xgt_counts_now(&got);
    test_assert(got.nodes == A.n && got.nodes > want.nodes);

    xgt_collect();

    xgt_counts_now(&got);
    if (got.nodes != want.nodes || got.body != want.body || got.lim != want.lim || got.stab != want.stab) {
        fprintf(stderr, "xg1 (%u,%u,%u,X) %s, %u worker(s): after the collection the tables hold %zu nodes and %zu body, %zu LIM and %zu stab cells; "
                        "the protected roots reach %zu, %zu, %zu and %zu\n", S->n, S->k, S->q, xgt_backend(S->backend), S->workers,
                got.nodes, got.body, got.lim, got.stab, want.nodes, want.body, want.lim, want.stab);
        return 1;
    }
    for (size_t j = 0; j < nk; j++) {
        lgo_cx now[LGO_MAX_DIM];
        lgs_dense(P[j], S->n, now);
        if (!lgs_dense_eq(now, amp + j * N, N, 0.0)) {
            fprintf(stderr, "xg1 (%u,%u,%u,X) %s, %u worker(s): protected root %zu changed its amplitudes\n", S->n, S->k, S->q, xgt_backend(S->backend),
                    S->workers, j);
            return 1;
        }
    }
    for (size_t i = 0; i < K.n; i++) {
        const LIMDD_TARG t = K.t[i];
        if (limdd_node_stab_raw(t) != slot[i] || xgt_store_value(glimdd_node_stab(t), limdd_node_var(t)) != val[i]) {
            fprintf(stderr, "xg1 (%u,%u,%u,X) %s, %u worker(s): kept node %zu (var %u) has slot %" PRIu64 ", had %" PRIu64 ", or another store\n", S->n,
                    S->k, S->q, xgt_backend(S->backend), S->workers, i, limdd_node_var(t), limdd_node_stab_raw(t), slot[i]);
            return 1;
        }
    }

    /* The other half again, on the buckets the collection freed; then the kept nodes' lifts, made again. */
    for (size_t i = 1; i < ns; i += 2) E[i] = xgt_build(&src[i]);
    xgt_nodes_t B;
    if (xgt_nodes_init(&B)) return 1;
    for (size_t i = 1; i < ns; i += 2)
        if (xgt_walk(&B, E[i])) return 1;
    if (xgt_stores_checked(S, "xg1", &B)) return 1;
    uint64_t *hk = (uint64_t *)xgt_calloc(K.n + 1, sizeof(uint64_t)), *lk = (uint64_t *)xgt_calloc(K.n * S->n + 1, sizeof(uint64_t));
    if (xgt_stores(&K, S->n, hk, lk)) return 1;
    uint64_t lifts = 0;
    for (size_t i = 0; i < K.n; i++) {
        const LIMDD_TARG t = K.t[i];
        const uint32_t var = limdd_node_var(t);
        test_assert(limdd_node_stab_raw(t) == slot[i] && xgt_store_value(hk[i], var) == val[i]);
        for (uint32_t l = 0; l < var; l++, lifts++) {
            if (xgt_store_value(lk[i * S->n + l], l) != lval[i * S->n + l]) {
                fprintf(stderr, "xg1 (%u,%u,%u,X) %s, %u worker(s): kept node %zu (var %u) lifted to level %u has another store than before the "
                                "collection\n", S->n, S->k, S->q, xgt_backend(S->backend), S->workers, i, var, l);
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
    R->want = want;
    R->states = ns;
    R->kept = nk;
    R->nodes = K.n;
    R->lifts = lifts;
    R->fibred = fibred;
    xgt_nodes_free(&A);
    xgt_nodes_free(&K);
    xgt_nodes_free(&B);
    free(hk);
    free(lk);
    free(slot);
    free(val);
    free(lval);
    free(amp);
    free(E);
    free(P);
    free(src);
    free(C);
    return 0;
}

static const xgt_cell_t xg1_cells[] = { { 4, 1, 4, QISQ2_MAP }, { 3, 0, 8, QISQ2_MAP }, { 4, 1, 3, COMP_HASHMAP } };

static int
xg1(void)
{
    static const unsigned workers[] = { 1, 8 };
    uint64_t fibred = 0;
    for (size_t c = 0; c < sizeof(xg1_cells) / sizeof(xg1_cells[0]); c++) {
        const xgt_cell_t *cc = &xg1_cells[c];
        for (size_t w = 0; w < 2; w++) {
            xg1_run_t R;
            memset(&R, 0, sizeof(R));
            R.seed = UINT64_C(2026111301) + c;
            lgs_session_t S = xgt_session(cc->n, cc->k, cc->q, cc->backend, workers[w], xg1_session, &R);
            if (lgs_session_run(&S)) {
                fprintf(stderr, "xg1: the session (%u,%u,%u,X) %s at %u worker(s) failed\n", cc->n, cc->k, cc->q, xgt_backend(cc->backend), workers[w]);
                return 1;
            }
            fibred += R.fibred;
            /* The cells' counts are printed at 1 worker only: at more, R2's decisions follow the buckets, and with them the labels and fibres. */
            printf("xg1 (%u,%u,%u,X) %s, %u worker(s): %" PRIu64 " states, %" PRIu64 " protected; after the collection the node table holds the %zu "
                   "nodes they reach and the body, LIM and stab tables the cells they reach, fibre lists and their bodies included",
                   cc->n, cc->k, cc->q, xgt_backend(cc->backend), workers[w], R.states, R.kept, R.want.nodes);
            if (workers[w] == 1) printf(" (%zu, %zu and %zu; %" PRIu64 " kept stores with fibres)", R.want.body, R.want.lim, R.want.stab, R.fibred);
            printf("; amplitudes, %" PRIu64 " nodes' slots and stores as values kept; %" PRIu64 " lifted stores made again after the rest was built on "
                   "the freed buckets, as before\n", R.nodes, R.lifts);
        }
    }
    if (fibred == 0) {
        fprintf(stderr, "xg1: no kept store had a fibre list\n");
        return 1;
    }
    return 0;
}

/* --- xg2 ------------------------------------------------------------------------------------------------ */

/* What a fresh session (one worker, no collection) gives each state of a cell: its counts and the keys of its nodes' stores and lifts. */
typedef struct {
    uint64_t seed;
    size_t ns;
    uint64_t *counts, *keys;
    /* the run's */
    uint64_t found, reused, checked, oracle, kept_values;
} xg2_run_t;

/* Every state's counts, amplitudes and store keys (stores and lifts) against the fresh session's, or (fill) into them. */
static int
xg2_states(const lgs_session_t *S, xg2_run_t *R, const LIMDD *E, const xgt_src_t *src, bool fill, const char *what)
{
    for (size_t i = 0; i < R->ns; i++) {
        uint64_t keys = 0, nk = 0;
        if (xgt_state_keys(E[i], true, &keys, &nk)) {
            fprintf(stderr, "xg2 (%u,%u,%u,X) %s, %u worker(s), %s: state %zu: the walk over its nodes failed\n", S->n, S->k, S->q,
                    xgt_backend(S->backend), S->workers, what, i);
            return 1;
        }
        const uint64_t counts = xgt_counts(E[i], S->n);
        if (!xgt_amps_ok(E[i], &src[i])) {
            fprintf(stderr, "xg2 (%u,%u,%u,X) %s, %u worker(s), %s: state %zu has other amplitudes than its source\n", S->n, S->k, S->q,
                    xgt_backend(S->backend), S->workers, what, i);
            return 1;
        }
        if (fill) {
            R->counts[i] = counts;
            R->keys[i] = keys;
        } else if (counts != R->counts[i] || keys != R->keys[i]) {
            fprintf(stderr, "xg2 (%u,%u,%u,X) %s, %u worker(s), %s: state %zu has other %s than in a fresh session\n", S->n, S->k, S->q,
                    xgt_backend(S->backend), S->workers, what, i, counts != R->counts[i] ? "per-level counts" : "store keys of its nodes and lifts");
            return 1;
        }
        R->checked += nk;
    }
    return 0;
}

/* The state of the node t, 2^(n - var) amplitudes in the oracle's order. On a worker. */
static void
xgt_node_state(LIMDD_TARG t, uint32_t n, lgo_cx *v)
{
    const uint32_t m = n - limdd_node_var(t);
    const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, t);
    for (uint64_t y = 0; y < (UINT64_C(1) << m); y++) v[y] = lgs_amp(e, n, y);
}

/*
 * The store of the node t against the stabiliser of the node's own state by brute force, interned (lgo4_store): equal by
 * handle, as both are canonical (design 7.11 rule 6: the library's own node, whichever way R2 put it). *done is false
 * where the oracle header cannot list the node's group.
 */
static int
xg2_oracle(const lgs_session_t *S, LIMDD_TARG t, bool *done)
{
    *done = false;
    const uint32_t var = limdd_node_var(t), m = S->n - var;
    lgo_group_t G;
    lgo_group_init(&G, (int)m, (int)S->k, (int)S->q, true);
    if (!G.enumerable) return 0;
    lgo_cx v[LGO_MAX_DIM];
    xgt_node_state(t, S->n, v);
    uint64_t h = 0;
    if (lgo4_store(&G, var, v, &h)) return 1;
    if (h != glimdd_node_stab(t)) {
        fprintf(stderr, "xg2 (%u,%u,%u,X) %s, %u worker(s): the store of a node at var %u is not the brute-force stabiliser of its state\n", S->n,
                S->k, S->q, xgt_backend(S->backend), S->workers, var);
        return 1;
    }
    *done = true;
    return 0;
}

static int
xg2_fresh(const lgs_session_t *S)
{
    xg2_run_t *R = (xg2_run_t *)S->ctx;
    size_t ns;
    lgc_state_t *C = xgt_corpus(S, R->seed, &ns);
    xgt_src_t *src = xgt_sources(C, ns, S->n);
    LIMDD *E = (LIMDD *)xgt_calloc(ns, sizeof(LIMDD));
    R->ns = ns;
    R->counts = (uint64_t *)xgt_calloc(ns, sizeof(uint64_t));
    R->keys = (uint64_t *)xgt_calloc(ns, sizeof(uint64_t));
    for (size_t i = 0; i < ns; i++) E[i] = xgt_build(&src[i]);
    const int rc = xg2_states(S, R, E, src, true, "fresh");
    free(E);
    free(src);
    free(C);
    return rc;
}

static int
xg2_session(const lgs_session_t *S)
{
    xg2_run_t *R = (xg2_run_t *)S->ctx;
    size_t ns;
    lgc_state_t *C = xgt_corpus(S, R->seed, &ns);
    test_assert(ns == R->ns);
    xgt_src_t *src = xgt_sources(C, ns, S->n);
    LIMDD *E = (LIMDD *)xgt_calloc(ns, sizeof(LIMDD)), *P = (LIMDD *)xgt_calloc(ns, sizeof(LIMDD));
    for (size_t i = 0; i < ns; i++) E[i] = xgt_build(&src[i]);
    /* Every store and lift asked for on every worker at once, then each state against the fresh session's. */
    xgt_nodes_t A;
    if (xgt_nodes_init(&A)) return 1;
    for (size_t i = 0; i < ns; i++)
        if (xgt_walk(&A, E[i])) return 1;
    if (xgt_stores_checked(S, "xg2", &A)) return 1;
    if (xg2_states(S, R, E, src, false, "before the collection")) return 1;
    size_t nk = 0;
    for (size_t i = 0; i < ns; i += 2) {
        P[nk] = E[i];
        limdd_protect(&P[nk]);
        nk++;
    }
    /* The nodes the kept states reach, with their stores as values (within this session). */
    xgt_nodes_t K;
    if (xgt_nodes_init(&K)) return 1;
    for (size_t j = 0; j < nk; j++)
        if (xgt_walk(&K, P[j])) return 1;
    uint64_t *val = (uint64_t *)xgt_calloc(K.n, sizeof(uint64_t));
    for (size_t i = 0; i < K.n; i++) val[i] = xgt_store_value(glimdd_node_stab(K.t[i]), limdd_node_var(K.t[i]));

    xgt_collect();

    /* Everything built again: the kept states the same edges; the swept ones on reused buckets. */
    xgt_nodes_t B;
    if (xgt_nodes_init(&B)) return 1;
    for (size_t i = 0; i < ns; i++) {
        E[i] = xgt_build(&src[i]);
        if (i % 2 == 0) {
            const LIMDD p = P[i / 2];
            const bool same = S->backend == QISQ2_MAP ? E[i] == p : limdd_target(E[i]) == limdd_target(p);
            if (!same) {
                fprintf(stderr, "xg2 (%u,%u,%u,X) %s, %u worker(s): kept state %zu built again is not found again\n", S->n, S->k, S->q,
                        xgt_backend(S->backend), S->workers, i);
                return 1;
            }
            R->found++;
        } else if (xgt_walk(&B, E[i])) {
            return 1;
        }
    }
    uint64_t reused = 0;
    for (size_t i = 0; i < B.n; i++)
        if (!K.seen[B.t[i]] && A.seen[B.t[i]]) reused++;
    if (S->workers == 1) test_assert(reused > 0);
    R->reused += reused;
    /* The kept nodes' stores as values, as before the collection (design 6's last bullet). */
    for (size_t i = 0; i < K.n; i++) {
        if (xgt_store_value(glimdd_node_stab(K.t[i]), limdd_node_var(K.t[i])) != val[i]) {
            fprintf(stderr, "xg2 (%u,%u,%u,X) %s, %u worker(s): kept node %zu (var %u) has another store after the collection\n", S->n, S->k, S->q,
                    xgt_backend(S->backend), S->workers, i, limdd_node_var(K.t[i]));
            return 1;
        }
        R->kept_values++;
    }
    xgt_nodes_t L;
    if (xgt_nodes_init(&L)) return 1;
    for (size_t i = 0; i < ns; i++)
        if (xgt_walk(&L, E[i])) return 1;
    if (xgt_stores_checked(S, "xg2", &L)) return 1;
    if (xg2_states(S, R, E, src, false, "after the collection")) return 1;
    if (S->n <= 3) {
        for (size_t i = 0; i < L.n; i++) {
            bool done = false;
            if (xg2_oracle(S, L.t[i], &done)) return 1;
            R->oracle += done;
        }
    }
    for (size_t j = 0; j < nk; j++) limdd_unprotect(&P[j]);
    xgt_nodes_free(&A);
    xgt_nodes_free(&K);
    xgt_nodes_free(&B);
    xgt_nodes_free(&L);
    free(val);
    free(E);
    free(P);
    free(src);
    free(C);
    return 0;
}

static const xgt_cell_t xg2_cells[] = {
    { 3, 1, 4, QISQ2_MAP }, { 5, 1, 2, QISQ2_MAP }, { 4, 0, 8, QISQ2_MAP }, { 3, 1, 3, COMP_HASHMAP }, { 4, 1, 4, COMP_HASHMAP },
};

static int
xg2(void)
{
    static const unsigned workers[] = { 1, 8 };
    uint64_t oracle = 0;
    for (size_t c = 0; c < sizeof(xg2_cells) / sizeof(xg2_cells[0]); c++) {
        const xgt_cell_t *cc = &xg2_cells[c];
        xg2_run_t R;
        memset(&R, 0, sizeof(R));
        R.seed = UINT64_C(2026111321) + c;
        lgs_session_t F = xgt_session(cc->n, cc->k, cc->q, cc->backend, 1, xg2_fresh, &R);
        if (lgs_session_run(&F)) return 1;
        const uint64_t fresh = R.checked;
        for (size_t w = 0; w < 2; w++) {
            R.found = R.reused = R.checked = R.oracle = R.kept_values = 0;
            lgs_session_t S = xgt_session(cc->n, cc->k, cc->q, cc->backend, workers[w], xg2_session, &R);
            if (lgs_session_run(&S)) {
                fprintf(stderr, "xg2: the session (%u,%u,%u,X) %s at %u worker(s) failed\n", cc->n, cc->k, cc->q, xgt_backend(cc->backend), workers[w]);
                return 1;
            }
            oracle += R.oracle;
            printf("xg2 (%u,%u,%u,X) %s, %u worker(s): %zu states built again after a collection that kept half of them: the %" PRIu64 " kept ones "
                   "found again, their %" PRIu64 " nodes' stores the same values%s; before and after, every state's counts, its source's amplitudes and "
                   "the %" PRIu64 " store keys of its nodes and lifts those of a fresh session (%" PRIu64 ")",
                   cc->n, cc->k, cc->q, xgt_backend(cc->backend), workers[w], R.ns, R.found, R.kept_values,
                   workers[w] == 1 ? ", swept ones made again on buckets nodes held before" : "", R.checked / 2, fresh);
            if (workers[w] == 1) printf(" (%" PRIu64 " nodes on reused buckets)", R.reused);
            if (cc->n <= 3) printf("; %" PRIu64 " stores the brute-force stabiliser of their node's state, by handle", R.oracle);
            printf("\n");
        }
        free(R.counts);
        free(R.keys);
    }
    test_assert(oracle > 0);
    return 0;
}

/* --- xg3 ------------------------------------------------------------------------------------------------ */

/* The labels that edges hold, at their roots and on every edge of the nodes they reach, each once, with the index and the value of its weight. */
typedef struct {
    size_t n;
    LIMDD_LIM *lab;
    EVBDD_WGT *widx;
    complex_t *wval;
} xgt_labels_t;

static int
xgt_labels_record(const LIMDD *P, size_t np, xgt_labels_t *R)
{
    memset(R, 0, sizeof(*R));
    xgt_nodes_t L;
    if (xgt_nodes_init(&L)) return 1;
    for (size_t i = 0; i < np; i++)
        if (xgt_walk(&L, P[i])) return 1;
    uint8_t *seen = (uint8_t *)xgt_calloc(llmsset_get_size(glimdd_session.lim), 1);
    const size_t cap = np + 2 * L.n;
    R->lab = (LIMDD_LIM *)xgt_calloc(cap, sizeof(LIMDD_LIM));
    R->widx = (EVBDD_WGT *)xgt_calloc(cap, sizeof(EVBDD_WGT));
    R->wval = (complex_t *)xgt_calloc(cap, sizeof(complex_t));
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
    xgt_nodes_free(&L);
    return 0;
}

/* After a remap: false if a recorded label's weight has another value (bit for bit), else how many have a new index into *moved. */
static bool
xgt_labels_kept(const xgt_labels_t *R, uint64_t *moved)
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

/* How many recorded labels have a weight w_2q^p with p odd (design 6's paragraph on weights asks XG3 for such labels). */
static uint64_t
xgt_labels_odd(const xgt_labels_t *R)
{
    uint64_t odd = 0;
    for (size_t i = 0; i < R->n; i++) {
        uint32_t p = 0;
        if (glimdd_wgt_phase_digit(R->widx[i], 2 * glimdd_session.q, &p) && p % 2 == 1) odd++;
    }
    return odd;
}

static void
xgt_labels_free(xgt_labels_t *R)
{
    free(R->lab);
    free(R->widx);
    free(R->wval);
    memset(R, 0, sizeof(*R));
}

typedef struct {
    uint64_t seed;
    uint64_t fills, size_before, size_after, labels, moved, odd, omega_moved, present, states;
} xg3_run_t;

static int
xg3_session(const lgs_session_t *S)
{
    xg3_run_t *R = (xg3_run_t *)S->ctx;
    size_t ns;
    lgc_state_t *C = xgt_corpus(S, R->seed, &ns);
    xgt_src_t *src = xgt_sources(C, ns, S->n);
    LIMDD *P = (LIMDD *)xgt_calloc(ns, sizeof(LIMDD));
    const uint64_t N = UINT64_C(1) << S->n;
    lgo_cx *amp = (lgo_cx *)xgt_calloc(ns * N, sizeof(lgo_cx));
    for (size_t i = 0; i < ns; i++) {
        P[i] = xgt_build(&src[i]);
        limdd_protect(&P[i]);
        lgs_dense(P[i], S->n, amp + i * N);
    }
    /* Every label the protected states hold, with its weight's index and value. */
    xgt_labels_t lw;
    if (xgt_labels_record(P, ns, &lw)) return 1;
    R->odd = xgt_labels_odd(&lw);
    /* The omega table: all 2q powers, which are absent, and phase(j). */
    const uint32_t q = S->q, q2 = 2 * q;
    EVBDD_WGT om[64];
    complex_t omv[64], ph[32];
    bool absent[64];
    test_assert(q2 <= 64);
    for (uint32_t j = 0; j < q2; j++) {
        om[j] = glimdd_omega2q_entry(j);
        absent[j] = om[j] == EVBDD_ZERO;
        omv[j] = weight_as_complex(om[j]);
    }
    for (uint32_t j = 0; j < q; j++) ph[j] = weight_as_complex(glimdd_phase(j));

    /* Past half full with weights no label holds; the table may grow. */
    R->size_before = sylvan_get_edge_weight_table_size();
    test_assert(R->size_before == S->wgt && S->wgt_max >= 2 * S->wgt);
    R->fills = xgt_fill_weights(R->seed);
    const uint64_t gen = limdd_lim_generation();
    xgt_collect();
    if (getenv("LIMDD_NO_WGT_GC") != NULL) {
        fprintf(stderr, "xg3: LIMDD_NO_WGT_GC is set, so the collector does not remap the weights, which xg3 must see\n");
        return 1;
    }
    test_assert(limdd_lim_generation() == gen + 1);
    R->size_after = sylvan_get_edge_weight_table_size();
    if (R->size_after != 2 * R->size_before) {
        fprintf(stderr, "xg3 (%u,%u,%u,X) %s: the weight table holds %" PRIu64 " weights after the collection, %" PRIu64 " before: no remap into a "
                        "table of twice the size\n", S->n, S->k, S->q, xgt_backend(S->backend), R->size_after, R->size_before);
        return 1;
    }
    /* The omega table's values and absences, at whatever indices the new table gave them. */
    uint64_t omega_moved = 0, present = 0;
    for (uint32_t j = 0; j < q2; j++) {
        const EVBDD_WGT w = glimdd_omega2q_entry(j);
        if ((w == EVBDD_ZERO) != absent[j]) {
            fprintf(stderr, "xg3 (%u,%u,%u,X) %s: w_2q^%u was %s and is %s after the remap\n", S->n, S->k, S->q, xgt_backend(S->backend), j,
                    absent[j] ? "absent" : "present", absent[j] ? "present" : "absent");
            return 1;
        }
        if (absent[j]) continue;
        present++;
        const complex_t c = weight_as_complex(w);
        if (c.r != omv[j].r || c.i != omv[j].i) {
            fprintf(stderr, "xg3 (%u,%u,%u,X) %s: w_2q^%u is %.17g%+.17gi after the remap, was %.17g%+.17gi\n", S->n, S->k, S->q,
                    xgt_backend(S->backend), j, c.r, c.i, omv[j].r, omv[j].i);
            return 1;
        }
        omega_moved += w != om[j];
    }
    for (uint32_t j = 0; j < q; j++) {
        const complex_t c = weight_as_complex(glimdd_phase(j));
        if (c.r != ph[j].r || c.i != ph[j].i) {
            fprintf(stderr, "xg3 (%u,%u,%u,X) %s: phase(%u) is %.17g%+.17gi after the remap, was %.17g%+.17gi\n", S->n, S->k, S->q,
                    xgt_backend(S->backend), j, c.r, c.i, ph[j].r, ph[j].i);
            return 1;
        }
    }
    /* The live labels' weights: the same values, some at new indices. */
    uint64_t moved = 0;
    if (!xgt_labels_kept(&lw, &moved)) {
        fprintf(stderr, "xg3 (%u,%u,%u,X) %s: a live label's weight changed its value in the remap\n", S->n, S->k, S->q, xgt_backend(S->backend));
        return 1;
    }
    if (moved == 0) {
        fprintf(stderr, "xg3 (%u,%u,%u,X) %s: no live weight of %zu has a new index after the remap\n", S->n, S->k, S->q, xgt_backend(S->backend), lw.n);
        return 1;
    }
    /* The states: amplitudes as before (exactly on exact weights); built again, the same edges (on floats the same targets). */
    const bool exact = S->backend == QISQ2_MAP;
    for (size_t i = 0; i < ns; i++) {
        lgo_cx now[LGO_MAX_DIM];
        lgs_dense(P[i], S->n, now);
        if (!lgs_dense_eq(now, amp + i * N, N, exact ? 0.0 : 1e-9)) {
            fprintf(stderr, "xg3 (%u,%u,%u,X) %s: protected state %zu has other amplitudes after the remap\n", S->n, S->k, S->q, xgt_backend(S->backend),
                    i);
            return 1;
        }
    }
    for (size_t i = 0; i < ns; i++) {
        const LIMDD e = xgt_build(&src[i]);
        bool same;
        if (exact) {
            same = e == P[i];
        } else {
            lgo_cx now[LGO_MAX_DIM];
            lgs_dense(e, S->n, now);
            same = limdd_target(e) == limdd_target(P[i]) && lgs_dense_eq(now, amp + i * N, N, 1e-9);
        }
        if (!same) {
            fprintf(stderr, "xg3 (%u,%u,%u,X) %s: state %zu built again after the remap is not the protected edge\n", S->n, S->k, S->q,
                    xgt_backend(S->backend), i);
            return 1;
        }
    }
    R->labels = lw.n;
    R->moved = moved;
    R->omega_moved = omega_moved;
    R->present = present;
    R->states = ns;
    for (size_t i = 0; i < ns; i++) limdd_unprotect(&P[i]);
    xgt_labels_free(&lw);
    free(P);
    free(amp);
    free(src);
    free(C);
    return 0;
}

static const xgt_cell_t xg3_cells[] = { { 4, 1, 8, QISQ2_MAP }, { 4, 0, 4, QISQ2_MAP }, { 4, 1, 8, COMP_HASHMAP }, { 3, 1, 3, COMP_HASHMAP } };

static int
xg3(void)
{
    uint64_t odd = 0;
    for (size_t c = 0; c < sizeof(xg3_cells) / sizeof(xg3_cells[0]); c++) {
        const xgt_cell_t *cc = &xg3_cells[c];
        xg3_run_t R;
        memset(&R, 0, sizeof(R));
        R.seed = UINT64_C(2026111341) + c;
        lgs_session_t S = xgt_session(cc->n, cc->k, cc->q, cc->backend, 1, xg3_session, &R);
        /* A weight table that may grow (D86): on a pinned one the remap gives every weight its index back. */
        S.wgt = (size_t)1 << 14;
        S.wgt_max = (size_t)1 << 15;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xg3: the session (%u,%u,%u,X) %s failed\n", cc->n, cc->k, cc->q, xgt_backend(cc->backend));
            return 1;
        }
        odd += R.odd;
        printf("xg3 (%u,%u,%u,X) %s, 1 worker: %" PRIu64 " states protected; %" PRIu64 " weights filled the table past half; the remap doubled it "
               "from %" PRIu64 " to %" PRIu64 "; new indices for %" PRIu64 " of %" PRIu64 " live labels' weights (%" PRIu64 " of them odd powers of "
               "w_2q) and %" PRIu64 " of %" PRIu64 " omega powers present (%u absent), the values the same; amplitudes%s and phase(j) kept, and the "
               "states built again %s\n",
               cc->n, cc->k, cc->q, xgt_backend(cc->backend), R.states, R.fills, R.size_before, R.size_after, R.moved, R.labels, R.odd, R.omega_moved,
               R.present, 2 * cc->q - (unsigned)R.present, cc->backend == QISQ2_MAP ? "" : " within 1e-9",
               cc->backend == QISQ2_MAP ? "the same edges" : "on the same targets with those amplitudes");
    }
    if (odd == 0) {
        fprintf(stderr, "xg3: no live label's weight is an odd power of w_2q\n");
        return 1;
    }
    return 0;
}

/* --- xg4 ------------------------------------------------------------------------------------------------ */

/* What main sets glimdd_build_gc_every to before each xg4 session, and how many sessions found it 0 after their init (D117). */
#define XG4_SET_BEFORE 7
static uint32_t xg4_resets_seen;

/*
 * The most seconds xg4's build with collections may take: a collection that lets go of a label BD1 still holds does not
 * stop the run but leaves it decoding freed cells forever (D152), and the alarm makes that a failure here instead of at
 * ctest's time limit. Design 7's convention (c) (D156 (a)): a session with more workers than the CPUs Lace counts has
 * XG4_ALARM_OVER_S, as each collection's TOGETHERs then wait at Lace's barrier, which spins, for workers with no CPU.
 */
#define XG4_ALARM_S 300
#define XG4_ALARM_OVER_S 900

typedef struct {
    uint64_t seed, every;
    uint64_t states, calls, collections, size_before, size_after, fills, labels, moved, keys;
    size_t half;
    unsigned cpus, alarm_s;
} xg4_run_t;

static int
xg4_session(const lgs_session_t *S)
{
    xg4_run_t *R = (xg4_run_t *)S->ctx;
    /* D117: main set it to XG4_SET_BEFORE just before this session, whatever the last session's quit did; init must have set it to 0. */
    if (glimdd_build_gc_every != 0) {
        fprintf(stderr, "xg4: glimdd_build_gc_every is %" PRIu64 " after the session's init; main set it to %d before the session\n",
                (uint64_t)glimdd_build_gc_every, XG4_SET_BEFORE);
        return 1;
    }
    xg4_resets_seen++;
    size_t ns;
    lgc_state_t *C = xgt_corpus(S, R->seed, &ns);
    xgt_src_t *src = xgt_sources(C, ns, S->n);
    uint64_t *counts = (uint64_t *)xgt_calloc(ns, sizeof(uint64_t)), *keys = (uint64_t *)xgt_calloc(ns, sizeof(uint64_t));
    LIMDD *P = (LIMDD *)xgt_calloc(ns, sizeof(LIMDD));
    /* The build without collections: each state's counts and the store keys of its nodes. */
    for (size_t i = 0; i < ns; i++) {
        const LIMDD e = xgt_build(&src[i]);
        uint64_t nk = 0;
        counts[i] = xgt_counts(e, S->n);
        if (xgt_state_keys(e, false, &keys[i], &nk)) return 1;
    }
    R->size_before = sylvan_get_edge_weight_table_size();
    if (S->workers == 1) test_assert(R->size_before == S->wgt && S->wgt_max >= 2 * S->wgt);
    /*
     * The same states again, with a collection at every every-th hook call of each worker; each edge protected once
     * built. At 1 worker the weight table is filled past half once the first half of the states is built, so that the
     * next collection, inside the build of state half (BD1 calls the hook 2^n - 1 > every times a state), remaps it
     * while the first half is protected and BD1's refs hold that state's edges so far: the first half's labels must keep
     * their weights' values, some at new indices (design 6's weights, on a table that may grow, D86).
     */
    const uint64_t gen = limdd_lim_generation();
    R->half = S->workers == 1 ? ns / 2 : ns;
    xgt_labels_t lw;
    memset(&lw, 0, sizeof(lw));
    bool remap_in_half = false;
    glimdd_build_gc_every = R->every;
    R->alarm_s = S->workers > R->cpus ? XG4_ALARM_OVER_S : XG4_ALARM_S;
    alarm(R->alarm_s);
    for (size_t i = 0; i < ns; i++) {
        if (i == R->half) {
            if (xgt_labels_record(P, R->half, &lw)) return 1;
            R->fills = xgt_fill_weights(R->seed);
            test_assert(sylvan_get_edge_weight_table_size() == R->size_before);
        }
        P[i] = xgt_build(&src[i]);
        limdd_protect(&P[i]);
        if (i == R->half) remap_in_half = sylvan_get_edge_weight_table_size() == 2 * R->size_before;
    }
    alarm(0);
    R->collections = limdd_lim_generation() - gen;
    R->calls = ns * ((UINT64_C(1) << S->n) - 1);
    /* Counts, amplitudes and store keys of the build without collections (design 6, 7.11 rule 5: across collections). */
    for (size_t i = 0; i < ns; i++) {
        uint64_t k = 0, nk = 0;
        if (xgt_state_keys(P[i], false, &k, &nk)) return 1;
        R->keys += nk;
        const uint64_t c = xgt_counts(P[i], S->n);
        if (c != counts[i] || k != keys[i] || !xgt_amps_ok(P[i], &src[i])) {
            fprintf(stderr, "xg4 (%u,%u,%u,X) %s, %u worker(s): state %zu built with a collection every %" PRIu64 " hook calls has other %s than "
                            "without\n", S->n, S->k, S->q, xgt_backend(S->backend), S->workers, i, R->every,
                    c != counts[i] ? "counts" : k != keys[i] ? "store keys" : "amplitudes (against its source)");
            return 1;
        }
    }
    R->size_after = sylvan_get_edge_weight_table_size();
    if (S->workers == 1) {
        /* One collection per every-th call of the one worker's count, which starts at 0 in a session's first block. */
        if (R->collections != R->calls / R->every || R->size_after != 2 * R->size_before || !remap_in_half) {
            fprintf(stderr, "xg4 (%u,%u,%u,X) %s, 1 worker: %" PRIu64 " collections in %" PRIu64 " hook calls at every %" PRIu64 ", and the weight "
                            "table %" PRIu64 " after %" PRIu64 ", %s inside the build of state %zu\n", S->n, S->k, S->q, xgt_backend(S->backend),
                    R->collections, R->calls, R->every, R->size_after, R->size_before, remap_in_half ? "doubled" : "not doubled", R->half);
            return 1;
        }
        /* The first half's labels, protected across the remap: every weight's value kept, some at a new index. */
        uint64_t moved = 0;
        if (!xgt_labels_kept(&lw, &moved)) {
            fprintf(stderr, "xg4 (%u,%u,%u,X) %s, 1 worker: a label of the %zu states protected before the remap changed its weight's value\n", S->n,
                    S->k, S->q, xgt_backend(S->backend), R->half);
            return 1;
        }
        if (moved == 0) {
            fprintf(stderr, "xg4 (%u,%u,%u,X) %s, 1 worker: no weight of the %zu live labels of the %zu states protected before the remap has a new "
                            "index after it\n", S->n, S->k, S->q, xgt_backend(S->backend), lw.n, R->half);
            return 1;
        }
        R->labels = lw.n;
        R->moved = moved;
        xgt_labels_free(&lw);
    } else if (R->collections == 0) {
        fprintf(stderr, "xg4 (%u,%u,%u,X) %s, %u worker(s): no collection in %" PRIu64 " hook calls at every %" PRIu64 "\n", S->n, S->k, S->q,
                xgt_backend(S->backend), S->workers, R->calls, R->every);
        return 1;
    }
    for (size_t i = 0; i < ns; i++) limdd_unprotect(&P[i]);
    R->states = ns;
    free(counts);
    free(keys);
    free(P);
    free(src);
    free(C);
    return 0;
}

static const xgt_cell_t xg4_cells[] = { { 5, 1, 4, QISQ2_MAP }, { 4, 0, 2, QISQ2_MAP }, { 4, 1, 3, COMP_HASHMAP } };

static int
xg4(void)
{
    static const unsigned workers[] = { 1, 2, 8 };
    xg4_resets_seen = 0;
    uint32_t sessions = 0;
    const unsigned cpus = lace_get_pu_count();
    printf("xg4: lace_get_pu_count() gives %u, so a session of more workers than that arms an alarm of %d s, every other one of %d s (design 7's "
           "convention (c))\n", cpus, XG4_ALARM_OVER_S, XG4_ALARM_S);
    for (size_t c = 0; c < sizeof(xg4_cells) / sizeof(xg4_cells[0]); c++) {
        const xgt_cell_t *cc = &xg4_cells[c];
        for (size_t w = 0; w < 3; w++) {
            xg4_run_t R;
            memset(&R, 0, sizeof(R));
            R.seed = UINT64_C(2026111361) + c;
            R.every = 7;
            R.cpus = cpus;
            lgs_session_t S = xgt_session(cc->n, cc->k, cc->q, cc->backend, workers[w], xg4_session, &R);
            if (workers[w] == 1) {
                /* A weight table that may grow (D86), filled past half in the build, so that a collection inside it remaps. */
                S.wgt = (size_t)1 << 14;
                S.wgt_max = (size_t)1 << 15;
            }
            /* From main, between sessions, where no operation runs (M3's design 6.2): the session's init must set it to 0 (D117). */
            glimdd_build_gc_every = XG4_SET_BEFORE;
            if (lgs_session_run(&S)) {
                fprintf(stderr, "xg4: the session (%u,%u,%u,X) %s at %u worker(s) failed\n", cc->n, cc->k, cc->q, xgt_backend(cc->backend), workers[w]);
                return 1;
            }
            sessions++;
            printf("xg4 (%u,%u,%u,X) %s, %u worker(s), alarm %u s: %" PRIu64 " states built with a collection at every %" PRIu64 "-th hook call of a "
                   "worker: the counts, the source's amplitudes and the %" PRIu64 " store keys of the build without collections; ",
                   cc->n, cc->k, cc->q, xgt_backend(cc->backend), workers[w], R.alarm_s, R.states, R.every, R.keys);
            if (workers[w] == 1)
                printf("%" PRIu64 " collections in %" PRIu64 " hook calls, one of them the remap into a table of %" PRIu64 " (%" PRIu64
                       " weights filled the table past half), inside the build of state %zu with the %zu before it protected: new indices for %" PRIu64
                       " of their %" PRIu64 " live labels' weights, the values the same\n",
                       R.collections, R.calls, R.size_after, R.fills, R.half, R.half, R.moved, R.labels);
            else
                printf("collections made inside the build (Lace's schedule decides how many)\n");
        }
    }
    if (xg4_resets_seen != sessions) {
        fprintf(stderr, "xg4: init set glimdd_build_gc_every to 0 in %u of the %u sessions\n", xg4_resets_seen, sessions);
        return 1;
    }
    printf("xg4: D117: each of %u sessions found glimdd_build_gc_every 0 after its init, where main had set it to %d just before the session\n",
           xg4_resets_seen, XG4_SET_BEFORE);
    return 0;
}

/* --- xg5 ------------------------------------------------------------------------------------------------ */

typedef struct {
    uint64_t seed;
    uint64_t roots, level0, rows, fibres, fibred, cells, handles;
} xg5_run_t;

/*
 * Whether the body chain from c has the kind its list asks for: a row's (fibre false) digit cells and no X cell, at least
 * one; a fibre element's (fibre true) an X cell first. It ends at 0 within the cells a level can have. 1 with a message
 * if not.
 */
static int
xg5_body(const lgs_session_t *S, uint64_t c, bool fibre, uint64_t h)
{
    const uint64_t limit = LIMDD_PAULI_WORDS + glimdd_level_M(0) + 1, size = llmsset_get_size(glimdd_session.body);
    uint64_t n = 0;
    bool xfirst = false, xlater = false;
    for (uint64_t i = c; i != 0; n++) {
        if (i < 2 || i >= size || n == limit) {
            fprintf(stderr, "xg5 (%u,%u,%u,X), %u worker(s): a %s body of the store %" PRIu64 " has a cell at %" PRIu64 " after %" PRIu64 " cells\n",
                    S->n, S->k, S->q, S->workers, fibre ? "fibre" : "row", h, i, n);
            return 1;
        }
        uint64_t w0 = 0, w1 = 0;
        glimdd_body_cell(i, &w0, &w1);
        const bool xcell = (w1 >> 63) != 0;
        if (n == 0) xfirst = xcell;
        else if (xcell) xlater = true;
        i = w1 & GLIMDD_INDEX_MASK;
    }
    const bool ok = fibre ? n > 0 && xfirst : n > 0 && !xfirst && !xlater;
    if (!ok) {
        fprintf(stderr, "xg5 (%u,%u,%u,X), %u worker(s): a %s body of the store %" PRIu64 " has %" PRIu64 " cells, %s an X cell first\n", S->n, S->k,
                S->q, S->workers, fibre ? "fibre" : "row", h, n, xfirst ? "with" : "without");
        return 1;
    }
    return 0;
}

/*
 * The raw cells of the store h asked for at level, from the handle; each cell into seen, counted in *cells. want_t and
 * want_nl are the t and nL the same node's store at that level had before the collection, read from its data
 * (glimdd_xdata_load): the collection kept the node, so its store and its lifts, made again, are the same values.
 */
static int
xg5_cells(const lgs_session_t *S, uint64_t h, uint32_t level, uint32_t want_t, uint32_t want_nl, uint8_t *seen, uint64_t *cells, xg5_run_t *R)
{
    const size_t size = llmsset_get_size(glimdd_session.stab);
    test_assert(h >= 2 && h < size);
    uint64_t w0 = 0, w1 = 0;
    glimdd_stab_cell(h, &w0, &w1);
    const bool root_bit = ((w1 >> 46) & 1) == 1, low_clear = ((w1 >> 40) & 0x3f) == 0;
    const uint32_t lev = (uint32_t)((w1 >> 55) & 0xff), t = (uint32_t)((w1 >> 47) & 0xff);
    if (!root_bit || !low_clear || lev != level || (w1 >> 63) != 0 || t != want_t || (w0 >> 40) != want_nl) {
        fprintf(stderr, "xg5 (%u,%u,%u,X), %u worker(s): the root cell %" PRIu64 " asked for at level %u has word0 0x%016" PRIx64 " and word1 0x%016" PRIx64
                        ": root bit %d, bits 40 to 45 %s, level %u, t %u (before the collection %u), nL %" PRIu64 " (before the collection %u)\n", S->n,
                S->k, S->q, S->workers, h, level, w0, w1, root_bit, low_clear ? "clear" : "SET", lev, t, want_t, w0 >> 40, want_nl);
        return 1;
    }
    if (!seen[h]) {
        seen[h] = 1;
        (*cells)++;
    }
    R->roots++;
    if (level == 0) R->level0++;
    if (t > 0) R->fibred++;
    const uint64_t head[2] = { w0 & GLIMDD_INDEX_MASK, w1 & GLIMDD_INDEX_MASK }, len[2] = { w0 >> 40, t };
    for (int list = 0; list < 2; list++) {
        uint64_t i = head[list];
        for (uint64_t c = 0; c < len[list]; c++) {
            if (i < 2 || i >= size) {
                fprintf(stderr, "xg5 (%u,%u,%u,X), %u worker(s): the store %" PRIu64 " has a %s list of %" PRIu64 " cells, the %" PRIu64 "-th at %" PRIu64
                                "\n", S->n, S->k, S->q, S->workers, h, list ? "fibre" : "row", len[list], c, i);
                return 1;
            }
            uint64_t a = 0, b = 0;
            glimdd_stab_cell(i, &a, &b);
            if (b >= UINT64_C(1) << 40) {
                fprintf(stderr, "xg5 (%u,%u,%u,X), %u worker(s): the %s list cell %" PRIu64 " of the store %" PRIu64 " has word1 0x%016" PRIx64
                                ", no tail\n", S->n, S->k, S->q, S->workers, list ? "fibre" : "row", i, h, b);
                return 1;
            }
            if (xg5_body(S, a & GLIMDD_INDEX_MASK, list == 1, h)) return 1;
            if (!seen[i]) {
                seen[i] = 1;
                (*cells)++;
            }
            i = b;
        }
        if (i != 0) {
            fprintf(stderr, "xg5 (%u,%u,%u,X), %u worker(s): the %s list of the store %" PRIu64 " does not end at 0 after its %" PRIu64 " cells\n", S->n,
                    S->k, S->q, S->workers, list ? "fibre" : "row", h, len[list]);
            return 1;
        }
    }
    R->rows += len[0];
    R->fibres += len[1];
    return 0;
}

static int
xg5_session(const lgs_session_t *S)
{
    xg5_run_t *R = (xg5_run_t *)S->ctx;
    size_t ns;
    lgc_state_t *C = xgt_corpus(S, R->seed, &ns);
    xgt_src_t *src = xgt_sources(C, ns, S->n);
    LIMDD *E = (LIMDD *)xgt_calloc(ns, sizeof(LIMDD)), *P = (LIMDD *)xgt_calloc(ns, sizeof(LIMDD));
    for (size_t i = 0; i < ns; i++) E[i] = xgt_build(&src[i]);
    xgt_nodes_t A;
    if (xgt_nodes_init(&A)) return 1;
    for (size_t i = 0; i < ns; i++)
        if (xgt_walk(&A, E[i])) return 1;
    if (xgt_stores_checked(S, "xg5", &A)) return 1;
    size_t nk = 0;
    for (size_t i = 0; i < ns; i += 2) {
        P[nk] = E[i];
        limdd_protect(&P[nk]);
        nk++;
    }
    /*
     * Before the collection, every node the protected roots reach, and the t and nL of its store and of its lifts to every
     * level above it, from their data; UINT32_MAX where the store is the trivial group, which has no cell.
     */
    xgt_nodes_t K0;
    if (xgt_nodes_init(&K0)) return 1;
    for (size_t j = 0; j < nk; j++)
        if (xgt_walk(&K0, P[j])) return 1;
    const size_t stride = (size_t)S->n + 1;
    uint32_t *bt = (uint32_t *)xgt_calloc(K0.n * stride + 1, sizeof(uint32_t)), *bn = (uint32_t *)xgt_calloc(K0.n * stride + 1, sizeof(uint32_t));
    for (size_t i = 0; i < K0.n; i++) {
        const LIMDD_TARG t = K0.t[i];
        const uint32_t var = limdd_node_var(t);
        for (uint32_t l = 0; l <= var; l++) {
            const uint64_t h = l == var ? glimdd_node_stab(t) : glimdd_stab_at(l, t);
            bt[i * stride + l] = bn[i * stride + l] = UINT32_MAX;
            if (h == GLIMDD_STAB_TRIVIAL) continue;
            const glimdd_frame_t f = glimdd_scratch_open();
            const glimdd_xdata_t D = glimdd_xdata_load(h, l);
            bt[i * stride + l] = D.t;
            bn[i * stride + l] = D.L.nrows;
            glimdd_scratch_close(f);
        }
    }
    xgt_collect();

    /* From the handles: every node the roots reach, its store and its lifts to every level above it. */
    xgt_nodes_t K;
    if (xgt_nodes_init(&K)) return 1;
    for (size_t j = 0; j < nk; j++)
        if (xgt_walk(&K, P[j])) return 1;
    /* The collection kept these nodes in their buckets, so the walk meets them as before it, in the same order. */
    test_assert(K.n == K0.n);
    for (size_t i = 0; i < K.n; i++) test_assert(K.t[i] == K0.t[i]);
    uint64_t *hk = (uint64_t *)xgt_calloc(K.n + 1, sizeof(uint64_t)), *lk = (uint64_t *)xgt_calloc(K.n * S->n + 1, sizeof(uint64_t));
    if (xgt_stores(&K, S->n, hk, lk)) return 1;
    uint8_t *seen = (uint8_t *)xgt_calloc(llmsset_get_size(glimdd_session.stab), 1);
    uint64_t cells = 0;
    for (size_t i = 0; i < K.n; i++) {
        const uint32_t var = limdd_node_var(K.t[i]);
        for (uint32_t l = 0; l <= var; l++) {
            const uint64_t h = l == var ? hk[i] : lk[i * S->n + l];
            const uint32_t wt = bt[i * stride + l], wn = bn[i * stride + l];
            if ((h == GLIMDD_STAB_TRIVIAL) != (wt == UINT32_MAX)) {
                fprintf(stderr, "xg5 (%u,%u,%u,X), %u worker(s): node %zu (var %u) at level %u has %s after the collection and had %s before\n", S->n,
                        S->k, S->q, S->workers, i, var, l, h == GLIMDD_STAB_TRIVIAL ? "the trivial group" : "a store with cells",
                        h == GLIMDD_STAB_TRIVIAL ? "a store with cells" : "the trivial group");
                return 1;
            }
            if (h == GLIMDD_STAB_TRIVIAL) continue;
            R->handles++;
            if (xg5_cells(S, h, l, wt, wn, seen, &cells, R)) return 1;
        }
    }
    xgt_counts_t got;
    xgt_counts_now(&got);
    if (got.stab != cells) {
        fprintf(stderr, "xg5 (%u,%u,%u,X), %u worker(s): the stab table holds %zu cells, the handles reach %" PRIu64 "\n", S->n, S->k, S->q, S->workers,
                got.stab, cells);
        return 1;
    }
    R->cells += cells;
    for (size_t j = 0; j < nk; j++) limdd_unprotect(&P[j]);
    xgt_nodes_free(&A);
    xgt_nodes_free(&K0);
    xgt_nodes_free(&K);
    free(bt);
    free(bn);
    free(hk);
    free(lk);
    free(seen);
    free(E);
    free(P);
    free(src);
    free(C);
    return 0;
}

static const xgt_cell_t xg5_cell_list[] = { { 4, 1, 4, QISQ2_MAP }, { 4, 0, 2, QISQ2_MAP }, { 5, 1, 2, QISQ2_MAP }, { 3, 2, 2, QISQ2_MAP } };

static int
xg5(void)
{
    static const unsigned workers[] = { 1, 8 };
    for (size_t c = 0; c < sizeof(xg5_cell_list) / sizeof(xg5_cell_list[0]); c++) {
        const xgt_cell_t *cc = &xg5_cell_list[c];
        for (size_t w = 0; w < 2; w++) {
            xg5_run_t R;
            memset(&R, 0, sizeof(R));
            R.seed = UINT64_C(2026111381) + c;
            lgs_session_t S = xgt_session(cc->n, cc->k, cc->q, cc->backend, workers[w], xg5_session, &R);
            if (lgs_session_run(&S)) {
                fprintf(stderr, "xg5: the session (%u,%u,%u,X) at %u worker(s) failed\n", cc->n, cc->k, cc->q, workers[w]);
                return 1;
            }
            /* The table's cells, which stores share, are printed at 1 worker only: at more, R2's decisions follow the buckets. */
            printf("xg5 (%u,%u,%u,X) %s, %u worker(s): after a collection, %" PRIu64 " stores and lifts read from their handles: %" PRIu64 " root cells (%"
                   PRIu64 " at level 0, %" PRIu64 " with fibres), each with its root bit, bits 40 to 45 clear, no dual bit, the level asked for and the "
                   "t and nL its store had before the collection; row lists of %" PRIu64 " cells and fibre lists of %" PRIu64 " cells in all, "
                   "each a tail, each row's body digits only and each fibre element's an X cell first; the cells they reach all the stab table holds",
                   cc->n, cc->k, cc->q, xgt_backend(cc->backend), workers[w], R.handles, R.roots, R.level0, R.fibred, R.rows, R.fibres);
            if (workers[w] == 1) printf(" (%" PRIu64 ")", R.cells);
            printf("\n");
            if (R.level0 == 0 || R.fibres == 0) {
                fprintf(stderr, "xg5 (%u,%u,%u,X): %s\n", cc->n, cc->k, cc->q, R.level0 == 0 ? "no store at level 0 was read" : "no fibre list was walked");
                return 1;
            }
        }
    }
    return 0;
}

/* --- xg6 ------------------------------------------------------------------------------------------------ */

#define XG6_N 16
#define XG6_MEMBERS 256         /* 2^(16 - 8): eight independent constraints */
#define XG6_SAMPLES 256

/*
 * The CSS coset: y_0 + y_1 = 1, y_2 = 0, y_3 + y_4 + y_5 = 0, y_6 + y_7 = 0, y_8 = 1, y_9 + y_10 = 1, y_11 + y_12 + y_13 =
 * 1, y_14 = 0, and qubit 15 in none of them, so that X on it fixes the state of every node (design 7.1: every node with
 * fibres). Its indicator function.
 */
static bool
xg6_member(uint64_t y)
{
    static const struct { uint32_t mask, rhs; } con[] = {
        { 0x0003, 1 }, { 0x0004, 0 }, { 0x0038, 0 }, { 0x00c0, 0 }, { 0x0100, 1 }, { 0x0600, 1 }, { 0x3800, 1 }, { 0x4000, 0 },
    };
    for (size_t i = 0; i < sizeof(con) / sizeof(con[0]); i++)
        if ((uint32_t)__builtin_popcountll(y & con[i].mask) % 2 != con[i].rhs) return false;
    return true;
}

/* Sylvan's BDD of the indicator, variable j for qubit j, by sylvan_makenode from the truth table. */
static BDD
xg6_bdd(uint32_t var, uint64_t y)
{
    if (var == XG6_N) return xg6_member(y) ? sylvan_true : sylvan_false;
    const BDD lo = xg6_bdd(var + 1, y), hi = xg6_bdd(var + 1, y | (UINT64_C(1) << var));
    return sylvan_makenode(var, lo, hi);
}

typedef struct {
    uint64_t counts;
    uint64_t fresh_key[XG6_N], fresh_lift[XG6_N], one_key[XG6_N], one_lift[XG6_N];
    bool fresh_has[XG6_N];
    uint64_t nodes, checked, fibred, purged, unstored;
    uint32_t overlap;
} xg6_run_t;

/*
 * The edge's amplitudes on every member of the coset (1), and on as many basis states drawn from a seed (1 on members,
 * 0 else); y is the library's basis word, qubit j at bit j.
 */
static bool
xg6_amps_ok(LIMDD e)
{
    uint64_t rng = UINT64_C(2026111990), members = 0;
    for (uint64_t y = 0; y < (UINT64_C(1) << XG6_N); y++) {
        if (!xg6_member(y)) continue;
        members++;
        const lgo_cx a = lgs_amp(e, XG6_N, lgs_rev(y, XG6_N));
        if (fabs(a.re - 1.0) > 1e-9 || fabs(a.im) > 1e-9) return false;
    }
    for (uint32_t s = 0; s < XG6_SAMPLES; s++) {
        const uint64_t y = lgc_rng(&rng) & ((UINT64_C(1) << XG6_N) - 1);
        const lgo_cx a = lgs_amp(e, XG6_N, lgs_rev(y, XG6_N));
        const double want = xg6_member(y) ? 1.0 : 0.0;
        if (fabs(a.re - want) > 1e-9 || fabs(a.im) > 1e-9) return false;
    }
    return members == XG6_MEMBERS;
}

/*
 * Each node of L by its var, which holds one node (asserted): its store's key and that of its lift to level 0 (from hn and
 * hl), against the fresh session's, and (fill_one) into or against the 1-worker run's; every store with a fibre list.
 */
static int
xg6_check(const lgs_session_t *S, xg6_run_t *R, const xgt_nodes_t *L, const uint64_t *hn, const uint64_t *hl, bool fill_one, const char *how)
{
    bool var_seen[XG6_N] = { 0 };
    for (size_t i = 0; i < L->n; i++) {
        const LIMDD_TARG t = L->t[i];
        const uint32_t var = limdd_node_var(t);
        test_assert(var < XG6_N && !var_seen[var] && R->fresh_has[var]);
        var_seen[var] = true;
        test_assert(hn[i] == glimdd_node_stab(t));
        const uint64_t k = xgt_store_key(hn[i], var), kl = xgt_store_key(hl[i], 0);
        uint64_t w0 = 0, w1 = 0;
        if (hn[i] > GLIMDD_STAB_TRIVIAL) glimdd_stab_cell(hn[i], &w0, &w1);
        if (((w1 >> 47) & 0xff) == 0) {
            fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s), %s: the store of the node at var %u has no fibre\n", S->n, S->k, S->q, S->workers, how, var);
            return 1;
        }
        R->fibred++;
        if (k != R->fresh_key[var] || kl != R->fresh_lift[var]) {
            fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s), %s: the node at var %u has another store key %s than a fresh session's\n", S->n, S->k, S->q,
                    S->workers, how, var, k != R->fresh_key[var] ? "of its store" : "of its lift to level 0");
            return 1;
        }
        if (fill_one) {
            R->one_key[var] = k;
            R->one_lift[var] = kl;
        } else if (k != R->one_key[var] || kl != R->one_lift[var]) {
            fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s), %s: the node at var %u has another store key than in the 1-worker run\n", S->n, S->k, S->q,
                    S->workers, how, var);
            return 1;
        }
        R->checked += 2;
    }
    return 0;
}

static int
xg6_fresh(const lgs_session_t *S)
{
    xg6_run_t *R = (xg6_run_t *)S->ctx;
    const LIMDD e = glimdd_from_bdd(xg6_bdd(0, 0));
    if (!xg6_amps_ok(e)) {
        fprintf(stderr, "xg6 (%u,%u,%u,X): the fresh build of the coset has other amplitudes than its indicator\n", S->n, S->k, S->q);
        return 1;
    }
    R->counts = xgt_counts(e, S->n);
    xgt_nodes_t L;
    if (xgt_nodes_init(&L)) return 1;
    if (xgt_walk(&L, e)) return 1;
    for (size_t i = 0; i < L.n; i++) {
        const LIMDD_TARG t = L.t[i];
        const uint32_t var = limdd_node_var(t);
        test_assert(var < XG6_N && !R->fresh_has[var]);
        R->fresh_has[var] = true;
        R->fresh_key[var] = xgt_store_key(glimdd_node_stab(t), var);
        R->fresh_lift[var] = xgt_store_key(glimdd_stab_at(0, t), 0);
    }
    R->nodes = L.n;
    xgt_nodes_free(&L);
    return 0;
}

/*
 * A collection with nothing protected, and the state made again. The nodes of before (prev, freed here), each with its
 * store in its slot, have their slots zeroed by the purge: read on their buckets right after the collection, before the
 * state is made again, as with X MakeEdge reads the stores of its children (design 1.1's ME5), so the build itself writes
 * the slots of the nodes it makes (the root's too, as SN reads it). The state made again: the fresh session's counts and
 * amplitudes. As the build leaves no node without a store, the asks run on its nodes made again by hand (xg6_unstored).
 */
static int
xg6_again(const lgs_session_t *S, xg6_run_t *R, BDD f, xgt_nodes_t *prev, xgt_nodes_t *L, LIMDD *out)
{
    for (size_t i = 0; i < prev->n; i++) test_assert(limdd_node_stab_raw(prev->t[i]) > GLIMDD_STAB_TRIVIAL);
    xgt_collect();
    xgt_counts_t c;
    xgt_counts_now(&c);
    test_assert(c.nodes == 0 && c.stab == 0 && c.body == 0 && c.lim == 2);
    for (size_t i = 0; i < prev->n; i++) {
        if (limdd_node_stab_raw(prev->t[i]) != 0) {
            fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s): the bucket of node %zu (var %u) has slot %" PRIu64 " after the collection, which kept no "
                            "node\n", S->n, S->k, S->q, S->workers, i, limdd_node_var(prev->t[i]), limdd_node_stab_raw(prev->t[i]));
            return 1;
        }
        R->purged++;
    }
    xgt_nodes_free(prev);
    const LIMDD e = glimdd_from_bdd(f);
    if (xgt_counts(e, S->n) != R->counts || !xg6_amps_ok(e)) {
        fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s): the coset made again after the collection has other counts or amplitudes\n", S->n, S->k, S->q,
                S->workers);
        return 1;
    }
    if (xgt_nodes_init(L) || xgt_walk(L, e)) return 1;
    test_assert(L->n == R->nodes);
    *out = e;
    return 0;
}

/*
 * The coset's nodes as BD4 made them, in a form a collection cannot take: per node, children first, its var, its flag
 * word, the label of each edge and where the edge goes (an earlier node of the list, or -1 for the leaf, the zero edge's
 * included), and the root's label. Each label is kept across a collection on an edge of its own to the leaf (keep), which
 * the part protects: such an edge holds its label and no node.
 */
typedef struct {
    size_t n, nkeep;
    uint32_t var[XG6_N], flags[XG6_N];
    LIMDD_LIM lab[XG6_N][2], root;
    int32_t child[XG6_N][2];
    LIMDD keep[2 * XG6_N + 1];
} xg6_shape_t;

static int
xg6_shape(const lgs_session_t *S, xg6_shape_t *G, const xgt_nodes_t *L, LIMDD e)
{
    memset(G, 0, sizeof(*G));
    if (L->n > XG6_N || L->n == 0 || L->t[L->n - 1] != limdd_target(e)) {
        fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s): the coset made again has %zu nodes, its root not the last\n", S->n, S->k, S->q, S->workers, L->n);
        return 1;
    }
    G->n = L->n;
    G->root = limdd_label(e);
    G->keep[G->nkeep++] = limdd_bundle(G->root, LIMDD_TERMINAL);
    for (size_t i = 0; i < L->n; i++) {
        const LIMDD_TARG t = L->t[i];
        G->var[i] = limdd_node_var(t);
        G->flags[i] = limdd_node_flags(t);
        for (int side = 0; side < 2; side++) {
            const LIMDD c = side ? limdd_node_high(t) : limdd_node_low(t);
            G->lab[i][side] = limdd_label(c);
            G->keep[G->nkeep++] = limdd_bundle(limdd_label(c), LIMDD_TERMINAL);
            G->child[i][side] = -1;
            if (limdd_target(c) == LIMDD_TERMINAL) continue;
            for (size_t j = 0; j < i; j++)
                if (L->t[j] == limdd_target(c)) G->child[i][side] = (int32_t)j;
            if (G->child[i][side] < 0) {
                fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s): node %zu has a child that is not an earlier node of the list\n", S->n, S->k, S->q,
                        S->workers, i);
                return 1;
            }
        }
    }
    return 0;
}

/*
 * A collection that keeps only G's labels, on their edges to the leaf: the nodes of before (prev, freed here), each with a
 * store in its slot, are swept, and their buckets' slots zeroed by the purge (read right after it). Then G's nodes made
 * again by hand, children first, each by limdd_makenode_flags with its var, labels, children and flag word, so the same
 * nodes as BD4's, with no MakeEdge to read their stores: each lands on a fresh bucket and has no store yet (slot 0,
 * asserted, after the edge's amplitudes and counts are checked: the fresh session's). The nodes, children first, into L.
 */
static int
xg6_unstored(const lgs_session_t *S, xg6_run_t *R, const xg6_shape_t *G, xgt_nodes_t *prev, xgt_nodes_t *L, LIMDD *out)
{
    for (size_t i = 0; i < prev->n; i++) test_assert(limdd_node_stab_raw(prev->t[i]) > GLIMDD_STAB_TRIVIAL);
    xgt_collect();
    xgt_counts_t c;
    xgt_counts_now(&c);
    test_assert(c.nodes == 0 && c.stab == 0);
    for (size_t i = 0; i < prev->n; i++) {
        if (limdd_node_stab_raw(prev->t[i]) != 0) {
            fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s): the bucket of node %zu (var %u) has slot %" PRIu64 " after the collection, which kept "
                            "its labels and no node\n", S->n, S->k, S->q, S->workers, i, limdd_node_var(prev->t[i]), limdd_node_stab_raw(prev->t[i]));
            return 1;
        }
        R->purged++;
    }
    xgt_nodes_free(prev);
    LIMDD_TARG made[XG6_N] = { 0 };
    for (size_t i = 0; i < G->n; i++) {
        LIMDD edge[2] = { 0, 0 };
        for (int side = 0; side < 2; side++) {
            const int32_t ch = G->child[i][side];
            edge[side] = limdd_bundle(G->lab[i][side], ch < 0 ? LIMDD_TERMINAL : made[ch]);
        }
        int created = 0;
        made[i] = limdd_makenode_flags_ex(G->var[i], edge[0], edge[1], G->flags[i], &created);
        if (!created) {
            fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s): node %zu (var %u) made again by hand was in the table, which the collection had "
                            "emptied\n", S->n, S->k, S->q, S->workers, i, G->var[i]);
            return 1;
        }
    }
    const LIMDD e = limdd_bundle(G->root, made[G->n - 1]);
    if (xgt_counts(e, S->n) != R->counts || !xg6_amps_ok(e)) {
        fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s): the coset made again by hand has other counts or amplitudes\n", S->n, S->k, S->q, S->workers);
        return 1;
    }
    for (size_t i = 0; i < G->n; i++) {
        if (limdd_node_stab_raw(made[i]) != 0) {
            fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s): node %zu (var %u), made again by hand on a fresh bucket, has slot %" PRIu64 " before "
                            "any store was asked for\n", S->n, S->k, S->q, S->workers, i, G->var[i], limdd_node_stab_raw(made[i]));
            return 1;
        }
        R->unstored++;
    }
    if (xgt_nodes_init(L) || xgt_walk(L, e)) return 1;
    test_assert(L->n == G->n);
    *out = e;
    return 0;
}

/* The steps of ST1X that make a node's store, NodeStab or ST4X, summed over the workers. */
static uint64_t
xg6_made(void)
{
    glimdd_xstats_t s;
    glimdd_xstats_read(&s);
    return s.nodestab_x + s.dead_x;
}

/*
 * After the asks: every node's slot written (ST1 recursed from what was asked down to the leaves), and NodeStab or ST4X
 * run at least once a node since before (made0), as the collection cleared STABEXT, which caches ST4X's stores.
 */
static int
xg6_recomputed(const lgs_session_t *S, const xgt_nodes_t *L, uint64_t made0, const char *how)
{
    for (size_t i = 0; i < L->n; i++) {
        if (limdd_node_stab_raw(L->t[i]) <= GLIMDD_STAB_TRIVIAL) {
            fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s), %s: the node at var %u has slot %" PRIu64 " after the asks\n", S->n, S->k, S->q,
                    S->workers, how, limdd_node_var(L->t[i]), limdd_node_stab_raw(L->t[i]));
            return 1;
        }
    }
    const uint64_t made = xg6_made() - made0;
    if (made < L->n) {
        fprintf(stderr, "xg6 (%u,%u,%u,X), %u worker(s), %s: NodeStab and ST4X made %" PRIu64 " stores for the %zu nodes with none\n", S->n, S->k, S->q,
                S->workers, how, made, L->n);
        return 1;
    }
    return 0;
}

static int
xg6_session(const lgs_session_t *S)
{
    xg6_run_t *R = (xg6_run_t *)S->ctx;
    const unsigned W = S->workers;
    const BDD f = xg6_bdd(0, 0);
    /* Built, every store read, so that the slots hold handles the purge must zero. */
    LIMDD e = glimdd_from_bdd(f);
    xgt_nodes_t P, L;
    if (xgt_nodes_init(&P) || xgt_walk(&P, e)) return 1;
    for (size_t i = 0; i < P.n; i++) (void)glimdd_node_stab(P.t[i]);

    /* A collection with nothing protected, the purge read, and the coset made again by BD4, which writes every slot. */
    if (xg6_again(S, R, f, &P, &L, &e)) return 1;
    for (size_t i = 0; i < L.n; i++) (void)glimdd_node_stab(L.t[i]);
    xg6_shape_t *G = (xg6_shape_t *)xgt_calloc(1, sizeof(xg6_shape_t));
    if (xg6_shape(S, G, &L, e)) return 1;
    for (size_t i = 0; i < G->nkeep; i++) limdd_protect(&G->keep[i]);
    uint64_t *hn = (uint64_t *)xgt_calloc(L.n, sizeof(uint64_t)), *hl = (uint64_t *)xgt_calloc(L.n, sizeof(uint64_t));

    /* Round A: the nodes made again by hand with no store; one task per worker on the root, all started before any asks. */
    if (xg6_unstored(S, R, G, &L, &P, &e)) return 1;
    const LIMDD_TARG root = limdd_target(e);
    uint64_t made0 = xg6_made();
    memset(&xgt_job, 0, sizeof(xgt_job));
    xgt_job.t = &root;
    xgt_job.n = 1;
    xgt_job.on_root = true;
    xgt_job.wait_all = true;
    if (xgt_together(&R->overlap)) return 1;
    test_assert(R->overlap == W);
    for (unsigned w = 1; w < W; w++) test_assert(xgt_root_h[w].node == xgt_root_h[0].node && xgt_root_h[w].lift0 == xgt_root_h[0].lift0);
    if (xg6_recomputed(S, &P, made0, "one task per worker on the root")) return 1;
    for (size_t i = 0; i < P.n; i++) {
        hn[i] = glimdd_node_stab(P.t[i]);
        hl[i] = glimdd_stab_at(0, P.t[i]);
    }
    test_assert(P.t[P.n - 1] == root && hn[P.n - 1] == xgt_root_h[0].node && hl[P.n - 1] == xgt_root_h[0].lift0);
    if (xg6_check(S, R, &P, hn, hl, W == 1, "one task per worker on the root")) return 1;

    /* Round B: after another such collection, the nodes made again by hand once more; one task per node. */
    if (xg6_unstored(S, R, G, &P, &L, &e)) return 1;
    made0 = xg6_made();
    memset(&xgt_job, 0, sizeof(xgt_job));
    xgt_job.t = L.t;
    xgt_job.n = L.n;
    xgt_job.hnode = hn;
    xgt_job.hlift = hl;
    xgt_job.lift = XGT_LIFT_ZERO;
    if (xgt_tree()) return 1;
    if (xg6_recomputed(S, &L, made0, "one task per node")) return 1;
    if (xg6_check(S, R, &L, hn, hl, false, "one task per node")) return 1;
    for (size_t i = 0; i < G->nkeep; i++) limdd_unprotect(&G->keep[i]);
    xgt_nodes_free(&L);
    free(G);
    free(hn);
    free(hl);
    return 0;
}

static int
xg6(void)
{
    static const unsigned workers[] = { 1, 2, 8 };
    static const uint32_t ks[2] = { 0, 1 }, qs[2] = { 2, 4 };
    for (int c = 0; c < 2; c++) {
        xg6_run_t R;
        memset(&R, 0, sizeof(R));
        lgs_session_t F = xgt_session(XG6_N, ks[c], qs[c], QISQ2_MAP, 1, xg6_fresh, &R);
        F.bdd = true;
        if (lgs_session_run(&F)) return 1;
        for (size_t w = 0; w < 3; w++) {
            R.checked = R.fibred = R.purged = R.unstored = 0;
            lgs_session_t S = xgt_session(XG6_N, ks[c], qs[c], QISQ2_MAP, workers[w], xg6_session, &R);
            S.bdd = true;
            if (lgs_session_run(&S)) {
                fprintf(stderr, "xg6: the coset (%u,%u,%u,X) at %u worker(s) failed\n", XG6_N, ks[c], qs[c], workers[w]);
                return 1;
            }
            printf("xg6 a CSS coset (%u,%u,%u,X), %u worker(s): %" PRIu64 " nodes, one a var, each store read; a collection with nothing "
                   "protected, after it the slots of the buckets the nodes held zeroed by the purge, and the coset made again by BD4 with a fresh "
                   "session's counts and amplitudes; then twice a collection that kept only its labels, the purge read again (%" PRIu64 " slots "
                   "in the three), and the nodes made again by hand from those labels with their flag words, %" PRIu64 " nodes with no store: "
                   "asked for by one task per worker on the root (%u at once) and then by one task per node, ST1 made every node's store again "
                   "down to the leaves; %" PRIu64 " stores and lifts to level 0, each with a fresh session's store key and the 1-worker run's, %"
                   PRIu64 " stores with a fibre list, every one\n",
                   XG6_N, ks[c], qs[c], workers[w], R.nodes, R.purged, R.unstored, R.overlap, R.checked, R.fibred);
        }
    }
    return 0;
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_xgc")) return 1;
    printf("test_limdd_gen_xgc: XC12 and XG1 to XG6 of design 7.1 (step U8), each at the worker counts it names\n");
    if (lgs_part("xc12") && xc12()) return 1;
    if (lgs_part("xg1") && xg1()) return 1;
    if (lgs_part("xg2") && xg2()) return 1;
    if (lgs_part("xg3") && xg3()) return 1;
    if (lgs_part("xg4") && xg4()) return 1;
    if (lgs_part("xg5") && xg5()) return 1;
    if (lgs_part("xg6") && xg6()) return 1;
    return 0;
}
