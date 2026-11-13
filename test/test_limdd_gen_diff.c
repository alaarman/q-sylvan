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
 * The generalised LIMDD against another diagram of the same states: at q = 1, on exact weights, the
 * diagram of the diagonal family against the EVDD that Sylvan's evbdd_makenode builds, level by level
 * and edge by edge. Milestone M4 adds the Pauli LIMDD's differential here.
 *
 * The part is design_m3.md 7.1's DI1, as step T7 landed it (design 8):
 *   di1  In sessions of G(0, 1) on qisq2 weights under low normalisation, each state of the corpus of design
 *        7.3 that is exact (n = 2 to 5) and every nonzero vector of the exhaustive alphabets (AL12 at n = 1,
 *        AL6 at n = 2, {0, 1} at n = 3; with GLIMDD_TEST_SCALE=full also {0, 1, -1} at n = 3 and {0, 1} at
 *        n = 4) is built twice from one array of weights of the session's table: by glimdd_from_amps, and by
 *        a recursion through evbdd_makenode, the EVDD that keeps a level iff its cofactors differ. The per-level
 *        counts are equal (limdd_quasi_counts against the EVBDD's, limdd_gen_oracle_m3.h), and a walk of the two
 *        side by side meets the same structure: one zero edge where the other has one, a label without digits
 *        whose weight index is the EVBDD edge's, the leaf against the leaf, nodes of one variable, and one
 *        EVBDD node for each node and the other way round.
 * The note's labels this test covers, by the table of design 7.2: cor:known (b).
 *
 * Sylvan's node table is 2^20 buckets here, above what the EVBDDs of a session take, so that the EVBDD's own
 * collection, which evbdd_makenode starts on a full table and which protects only the edges of the call it
 * starts in, cannot fire while the recursion holds an edge (design 7.1). The weights stay where they are:
 * limdd_nodes_init_with turns the EVBDD's collection of weights off.
 *
 * GLIMDD_TEST_WORKERS (1 to 8) is the Lace workers of the part (BD1 runs on all of them, the EVBDD on one),
 * GLIMDD_TEST_PARTS runs the parts it names (design 7's conventions).
 */

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan.h>
#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_limdd_inspect.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_oracle_m3.h"
#include "limdd_gen_session.h"

#define DI_SHOW 4                        /* failures printed; the rest are counted */

static bool
di_full_scale(void)
{
    const char *s = getenv("GLIMDD_TEST_SCALE");
    return s != NULL && strcmp(s, "full") == 0;
}

/* --- One state, both ways ------------------------------------------------------------------------------ */

/* A map of node indices, both ways: open addressing, 0 the empty key. */
typedef struct {
    uint64_t *key, *val;
    size_t mask, fill;
} di_map_t;

static void
di_map_init(di_map_t *M, size_t size)
{
    M->key = (uint64_t *)calloc(size, sizeof(uint64_t));
    M->val = (uint64_t *)calloc(size, sizeof(uint64_t));
    LGO_REQUIRE(M->key != NULL && M->val != NULL, "di1: out of memory");
    M->mask = size - 1;
    M->fill = 0;
}

static void
di_map_free(di_map_t *M)
{
    free(M->key);
    free(M->val);
}

static size_t
di_map_slot(const di_map_t *M, uint64_t key)
{
    size_t i = (size_t)((key * UINT64_C(0x9E3779B97F4A7C15)) >> 13) & M->mask;
    while (M->key[i] != 0 && M->key[i] != key) i = (i + 1) & M->mask;
    return i;
}

/* The value of key, or 0; with put, key takes val if it had none. */
static uint64_t
di_map_get_put(di_map_t *M, uint64_t key, uint64_t val)
{
    if (2 * (M->fill + 1) > M->mask + 1) {
        di_map_t G;
        di_map_init(&G, 2 * (M->mask + 1));
        for (size_t i = 0; i <= M->mask; i++)
            if (M->key[i] != 0) (void)di_map_get_put(&G, M->key[i], M->val[i]);
        di_map_free(M);
        *M = G;
    }
    const size_t i = di_map_slot(M, key);
    if (M->key[i] == key) return M->val[i];
    if (val != 0) {
        M->key[i] = key;
        M->val[i] = val;
        M->fill++;
    }
    return 0;
}

typedef struct {
    di_map_t to_ev, to_li;
    const char *why;
} di_walk_t;

/*
 * The two diagrams side by side, from a LIMDD edge e and an EVBDD edge x read at one level: whether they have
 * the same structure, with one weight index on each pair of edges and the nodes in one bijection.
 */
static bool
di_walk(di_walk_t *W, LIMDD e, EVBDD x)
{
    const bool ez = limdd_edge_is_zero(e), xz = EVBDD_WEIGHT(x) == EVBDD_ZERO;
    if (ez || xz) {
        if (ez != xz) W->why = "a zero edge against a nonzero one";
        return ez == xz;
    }
    const LIMDD_LIM l = limdd_label(e);
    if (glimdd_lim_body(l) != 0) {
        W->why = "a label with digits at q = 1";
        return false;
    }
    if (glimdd_lim_weight(l) != EVBDD_WEIGHT(x)) {
        W->why = "two weight indices on one edge";
        return false;
    }
    const LIMDD_TARG t = limdd_target(e);
    const EVBDD_TARG u = EVBDD_TARGET(x);
    if ((t == LIMDD_TERMINAL) != (u == EVBDD_TERMINAL)) {
        W->why = "the leaf against a node";
        return false;
    }
    if (t == LIMDD_TERMINAL) return true;
    const evbddnode_t node = EVBDD_GETNODE(u);
    if (limdd_node_var(t) != evbddnode_getvar(node)) {
        W->why = "nodes of two variables";
        return false;
    }
    const uint64_t seen_u = di_map_get_put(&W->to_ev, t, u), seen_t = di_map_get_put(&W->to_li, u, t);
    if (seen_u != 0 || seen_t != 0) {
        if (seen_u != u || seen_t != t) W->why = "two nodes of one diagram against one of the other";
        return seen_u == u && seen_t == t;
    }
    EVBDD lo, hi;
    evbddnode_getchilderen(node, &lo, &hi);
    return di_walk(W, limdd_node_low(t), lo) && di_walk(W, limdd_node_high(t), hi);
}

/* The EVDD of the weights w (the oracle's order: qubit 0 the high bit of an index), read at var, by evbdd_makenode. */
static EVBDD
di_evbdd(const EVBDD_WGT *w, uint32_t n, uint32_t var, uint64_t off)
{
    if (var == n) return evbdd_bundle(EVBDD_TERMINAL, w[off]);
    const uint64_t half = UINT64_C(1) << (n - 1 - var);
    const EVBDD lo = di_evbdd(w, n, var + 1, off), hi = di_evbdd(w, n, var + 1, off + half);
    return evbdd_makenode(var, lo, hi);
}

/* BD1's callback on the same weights: bit j of y is qubit j, which lgs_rev turns round. */
typedef struct {
    const EVBDD_WGT *w;
    uint32_t n;
} di_amps_t;

static EVBDD_WGT
di_amp_fn(uint64_t y, void *ctx)
{
    const di_amps_t *A = (const di_amps_t *)ctx;
    return A->w[lgs_rev(y, A->n)];
}

static EVBDD_WGT
di_weight(lgq8_t v)
{
    long num[4];
    unsigned long den[4];
    lgq8_qisq2(v, num, den);
    return qisq2_lookup(num[0], den[0], num[1], den[1], num[2], den[2], num[3], den[3]);
}

/* What the part counts. */
typedef struct {
    uint64_t states, counts_bad, walk_bad, nodes;
} di_tally_t;

static di_tally_t di_tally;

/* One state, its weights in w: both builds, the counts and the walk. */
static void
di_state(const lgs_session_t *S, const EVBDD_WGT *w, const char *what)
{
    const uint32_t n = S->n;
    di_amps_t A = { w, n };
    const LIMDD e = glimdd_from_amps(di_amp_fn, &A);
    const EVBDD x = di_evbdd(w, n, 0, 0);
    di_tally.states++;
    size_t st[LGO_MAX_QUBITS], qu[LGO_MAX_QUBITS], est[LGO_MAX_QUBITS], equ[LGO_MAX_QUBITS];
    (void)limdd_quasi_counts(e, st, qu, n);
    uint32_t nn = n;
    (void)lgw_counts(lgw_evbdd_key(x), n, lgw_evbdd_read, &nn, est, equ);
    if (memcmp(st, est, n * sizeof(size_t)) != 0 || memcmp(qu, equ, n * sizeof(size_t)) != 0) {
        if (di_tally.counts_bad++ < DI_SHOW) {
            fprintf(stderr, "di1: %s on %u qubits: per-level counts (stored, quasi)", what, n);
            for (uint32_t i = 0; i < n; i++) fprintf(stderr, " %zu,%zu", st[i], qu[i]);
            fprintf(stderr, " against the EVBDD's");
            for (uint32_t i = 0; i < n; i++) fprintf(stderr, " %zu,%zu", est[i], equ[i]);
            fprintf(stderr, "\n");
        }
    }
    di_walk_t W;
    di_map_init(&W.to_ev, 64);
    di_map_init(&W.to_li, 64);
    W.why = NULL;
    if (!di_walk(&W, e, x)) {
        if (di_tally.walk_bad++ < DI_SHOW) fprintf(stderr, "di1: %s on %u qubits: %s\n", what, n, W.why == NULL ? "?" : W.why);
    } else {
        di_tally.nodes += W.to_ev.fill;
    }
    di_map_free(&W.to_ev);
    di_map_free(&W.to_li);
}

/* --- The inputs -------------------------------------------------------------------------------------------- */

/* The exact states of the corpus on S->n qubits. */
static int
di_corpus_session(const lgs_session_t *S)
{
    static lgc_state_t C[LGC_MAX_STATES];
    EVBDD_WGT w[LGO_MAX_DIM];
    const size_t nc = lgc_corpus(S->n, UINT64_C(0x646931) + S->n, C);
    for (size_t i = 0; i < nc; i++) {
        if (!C[i].exact) continue;
        for (uint64_t y = 0; y < (UINT64_C(1) << S->n); y++) w[y] = di_weight(C[i].a[y]);
        di_state(S, w, C[i].family);
    }
    return 0;
}

/* Every nonzero vector on S->n qubits over the alphabet *(int *)S->ctx, as base-|alphabet| counting runs. */
static int
di_alphabet_session(const lgs_session_t *S)
{
    const int which = *(const int *)S->ctx;
    lgc_letter_t L[12];
    const int nl = lgc_alphabet(which, L);
    EVBDD_WGT lw[12], w[LGO_MAX_DIM];
    for (int i = 0; i < nl; i++) {
        test_assert(L[i].exact);
        lw[i] = di_weight(L[i].x);
    }
    const uint32_t N = UINT32_C(1) << S->n;
    uint32_t digit[LGO_MAX_DIM];
    memset(digit, 0, sizeof(digit));
    for (;;) {
        /* The next vector: digits counted up, the first entry fastest. */
        uint32_t j = 0;
        while (j < N && ++digit[j] == (uint32_t)nl) digit[j++] = 0;
        if (j == N) break;
        for (uint32_t y = 0; y < N; y++) w[y] = lw[digit[y]];
        di_state(S, w, "a vector of the alphabet");
    }
    return 0;
}

/* A session of G(0, 1) on exact weights, Sylvan's table at 2^20. */
static lgs_session_t
di_session(uint32_t n, int (*fn)(const lgs_session_t *), void *ctx)
{
    lgs_session_t S = lgs_session_of(n, 0, 1, QISQ2_MAP, fn);
    S.sylvan = (size_t)1 << 20;
    S.cache = (size_t)1 << 18;
    S.node_t = (size_t)1 << (n >= 4 ? 17 : 16);
    S.ctx = ctx;
    return S;
}

static int
di1(void)
{
    memset(&di_tally, 0, sizeof(di_tally));
    for (uint32_t n = 2; n <= LGO_MAX_QUBITS; n++) {
        lgs_session_t S = di_session(n, di_corpus_session, NULL);
        if (lgs_session_run(&S)) return 1;
    }
    const uint64_t corpus = di_tally.states;
    static const struct {
        int alphabet;
        uint32_t n;
        bool full;
    } sets[5] = { { LGC_AL12, 1, false }, { LGC_AL6, 2, false }, { LGC_AL2, 3, false }, { LGC_AL3, 3, true }, { LGC_AL2, 4, true } };
    const bool full = di_full_scale();
    for (int i = 0; i < 5; i++) {
        if (sets[i].full && !full) continue;
        int which = sets[i].alphabet;
        lgs_session_t S = di_session(sets[i].n, di_alphabet_session, &which);
        if (lgs_session_run(&S)) return 1;
    }
    printf("di1: %" PRIu64 " states (%" PRIu64 " of the corpus, the rest of the alphabets%s), each built by glimdd_from_amps and by"
           " evbdd_makenode from one array of weights at q = 1: %" PRIu64 " with other per-level counts, %" PRIu64 " with another"
           " structure; %" PRIu64 " nodes matched one to one, with equal weight indices on every edge\n",
           di_tally.states, corpus, full ? ", full scale" : "", di_tally.counts_bad, di_tally.walk_bad, di_tally.nodes);
    if (!full) printf("di1: {0, 1, -1} at n = 3 and {0, 1} at n = 4: NOT RUN at the default scale (GLIMDD_TEST_SCALE=full)\n");
    return di_tally.states == 0 || di_tally.counts_bad != 0 || di_tally.walk_bad != 0;
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_diff")) return 1;
    printf("test_limdd_gen_diff: DI1 of step T7%s\n", di_full_scale() ? ", at full scale" : "");
    if (lgs_part("di1") && di1()) return 1;
    return 0;
}
