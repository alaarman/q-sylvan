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

/*
 * Direct builders of the generalised LIMDD, qsylvan_glimdd_build.h, as milestone M3 landed them
 * (design_m3.md 5): from amplitudes (BD1, step T5), the tower of a phase polynomial (BD2), the IQP
 * state before its last H layer (BD3), the Boolean state of a Sylvan BDD (BD4) and the terms of the
 * QFT's phase polynomial (BD5), all of step T7; and the test hook of step T8 (design 6.3). BD1 takes a
 * session with X since milestone M4's step U6 (design_m4.md 5), and BD2 to BD4 since its step U7: each
 * builds through MakeEdge or SN, so nothing else of them changes with X.
 *
 * Its one global, the word glimdd_build_gc_every names, is written by the session's init and by
 * test_limdd_gen_gc between operations only, and read-only while operations run, on a line of its
 * own (design 6.3). BD2 to BD5 are plain functions on the calling worker: no Lace call, no
 * safepoint, and at most one scratch frame of their own, closed before MakeEdge runs.
 */

#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_limdd_gc.h"

/* M3 makes cells only through M1's makenode and M2's interning routines (design 7.4). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

glimdd_build_gc_line_t glimdd_build_gc_line = { 0 };

/* --- From amplitudes: step T5 ------------------------------------------------------------------ */

/* The most qubits BD1 builds: a basis state is a word y, bit j for qubit j (design 5). */
#define BD1_MAX_QUBITS 62

#if defined(__SANITIZE_THREAD__)
#define BD1_TSAN 1
#elif defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define BD1_TSAN 1
#endif
#endif

#ifdef BD1_TSAN
/*
 * ThreadSanitizer builds only (design 5, 6.1). TSan sees none of Lace's hand-offs, so it would read BD1's
 * SPAWN and SYNC as races: a thief reads what the owner wrote before SPAWN (the callback's ctx, which the
 * caller filled), and the owner reads after SYNC what the thief made (the edge, its node, its label and its
 * store). Each spawn shows both directions to TSan on a word of its own: the word lives in the owner's frame,
 * and its address goes down to the spawned task as an extra argument, so that no two spawns share a word
 * while both are open. The owner releases on it before SPAWN, the spawned task acquires at its entry and
 * releases as it returns its edge, and the owner acquires after SYNC. One word for all would order every
 * task after every other, and hide real races. The low branch, CALLed by the owner itself, needs no mark.
 */
typedef struct {
    _Atomic(uint64_t) word;
} bd1_mark_t;

static inline void
bd1_give(bd1_mark_t *m)
{
    if (m != NULL) atomic_fetch_add_explicit(&m->word, 1, memory_order_release);
}

static inline void
bd1_take(bd1_mark_t *m)
{
    if (m != NULL) (void)atomic_load_explicit(&m->word, memory_order_acquire);
}
#endif

/*
 * BD1's recursion: the edge, read at level, of the amplitudes fn(y', ctx) of the basis states y' that agree
 * with y on the qubits above level. The high half is spawned, the low half called, each kept on the refs
 * while the other runs and while the hook may collect (design 6.3, 6.4); a leaf calls back, so that no weight
 * index is held across a safepoint (design 3.2). Under ThreadSanitizer it takes the mark of its spawn.
 */
#ifdef BD1_TSAN
TASK_5(LIMDD, bd1_build, uint32_t, level, uint64_t, y, glimdd_amp_fn_t, fn, void *, ctx, bd1_mark_t *, up)
#else
TASK_4(LIMDD, bd1_build, uint32_t, level, uint64_t, y, glimdd_amp_fn_t, fn, void *, ctx)
#endif
{
#ifdef BD1_TSAN
    bd1_take(up);
#endif
    assert(glimdd_scratch_depth() == 0);
    /* A safepoint: everything live is on the refs. */
    sylvan_gc_test();
    LIMDD e;
    if (level == limdd_level(LIMDD_TERMINAL)) {
        const EVBDD_WGT w = fn(y, ctx);
        e = w == EVBDD_ZERO ? limdd_zero_edge() : limdd_bundle(limdd_group->scalar(w), LIMDD_TERMINAL);
    } else {
        const uint64_t y1 = y | (UINT64_C(1) << level);
#ifdef BD1_TSAN
        bd1_mark_t mark;
        atomic_init(&mark.word, 0);
        bd1_give(&mark);
        limdd_refs_spawn(SPAWN(bd1_build, level + 1, y1, fn, ctx, &mark));
        const LIMDD lo = CALL(bd1_build, level + 1, y, fn, ctx, NULL);
        limdd_refs_push(lo);
        const LIMDD hi = limdd_refs_sync(SYNC(bd1_build));
        bd1_take(&mark);
#else
        limdd_refs_spawn(SPAWN(bd1_build, level + 1, y1, fn, ctx));
        const LIMDD lo = CALL(bd1_build, level + 1, y, fn, ctx);
        limdd_refs_push(lo);
        const LIMDD hi = limdd_refs_sync(SYNC(bd1_build));
#endif
        limdd_refs_push(hi);
        /* The test hook of design 6.3: a collection point, with lo and hi on the refs. */
        if (glimdd_build_gc_every != 0) CALL(glimdd_build_gc_hook);
        e = glimdd_makeedge(level, lo, hi);
        limdd_refs_pop(2);
    }
#ifdef BD1_TSAN
    bd1_give(up);
#endif
    return e;
}

TASK_IMPL_4(LIMDD, glimdd_from_amps_task, uint32_t, level, uint64_t, y, glimdd_amp_fn_t, fn, void *, ctx)
{
    /* With X too, since milestone M4's step U6 made MakeEdge right with X (design_m4.md 5, BD1). */
    const uint32_t n = limdd_level(LIMDD_TERMINAL);
    if (n > BD1_MAX_QUBITS) {
        fprintf(stderr, "glimdd: glimdd_from_amps: %u qubits, more than the %d a basis word holds\n", n, BD1_MAX_QUBITS);
        exit(1);
    }
    assert(level <= n && (y >> level) == 0);
#ifdef BD1_TSAN
    return CALL(bd1_build, level, y, fn, ctx, NULL);
#else
    return CALL(bd1_build, level, y, fn, ctx);
#endif
}

/* --- Towers, IQP, Boolean states, the QFT's terms: step T7 ---------------------------------------- */

/*
 * The terms of a phase polynomial, checked before anything is built. In Debug, each must be a set of the
 * session's qubits, 1 to 8 of them in increasing order (design 0.1's glimdd_term_t). In every build, p must be
 * a positive divisor of q, as a multiplicity m over Z_p becomes the digit m q / p over Z_q, and a term must have
 * at most `most` qubits, or its digit has no column to go to: then the run stops, naming the term.
 */
static void
terms_check(const char *what, const glimdd_term_t *terms, size_t nterms, uint32_t p, uint32_t most, const char *why)
{
    const uint32_t n = limdd_level(LIMDD_TERMINAL), q = glimdd_session.q;
    if (p == 0 || q % p != 0) {
        fprintf(stderr, "glimdd: %s: p = %u does not divide q = %u\n", what, p, q);
        exit(1);
    }
    (void)n;
    for (size_t i = 0; i < nterms; i++) {
        const glimdd_term_t *t = &terms[i];
        assert(t->r >= 1 && t->r <= 8);
        for (uint32_t j = 0; j < t->r; j++) assert(t->q[j] < n && (j == 0 || t->q[j - 1] < t->q[j]));
        if (t->r > most) {
            char set[64];
            int at = 0;
            for (uint32_t j = 0; j < t->r && at < (int)sizeof(set); j++)
                at += snprintf(set + at, sizeof(set) - (size_t)at, j == 0 ? "%u" : ", %u", (unsigned)t->q[j]);
            fprintf(stderr, "glimdd: %s: the term {%s} with multiplicity %" PRIu32 " has %u qubits, more than the %u %s in G(%u, %u)\n",
                    what, set, t->m, (unsigned)t->r, most, why, glimdd_session.k, q);
            exit(1);
        }
    }
}

/* The digit of a multiplicity m over Z_p, as a digit over Z_q (p divides q). */
static inline glimdd_dig_t
term_digit(uint32_t m, uint32_t p)
{
    const uint32_t q = glimdd_session.q;
    return (glimdd_dig_t)(((uint64_t)(m % p) * (q / p)) % q);
}

/* The set of the qubits q[from] .. q[r - 1] of a term, as the codec of qsylvan_glimdd_sets.h takes it. */
static inline glimdd_set_t
term_set(const glimdd_term_t *t, uint32_t from)
{
    glimdd_set_t a;
    memset(&a, 0, sizeof(a));
    a.r = (uint8_t)(t->r - from);
    for (uint32_t j = from; j < t->r; j++) a.a[j - from] = t->q[j];
    return a;
}

/*
 * The label l on the edge c, both read at one level: one target under the product of the two maps. A zero factor
 * or a product the table merges with 0 gives the zero edge, as a zero label on a live target would break M1's
 * encoding of the zero edge (its target the terminal).
 */
static inline LIMDD
lim_times_edge(LIMDD_LIM l, LIMDD c)
{
    if (limdd_edge_is_zero(c) || l == LIMDD_LIM_ZERO) return limdd_zero_edge();
    if (l == LIMDD_LIM_IDENTITY) return c;
    const LIMDD_LIM m = limdd_group->mul(l, limdd_label(c));
    return m == LIMDD_LIM_ZERO ? limdd_zero_edge() : limdd_bundle(m, limdd_target(c));
}

/*
 * BD2: the proof of the paper's Theorem 4 read as an algorithm, from the last qubit up. The state is
 * sum_y r^|y| w_p^f(y) |y>, f(y) the sum of the multiplicities of the hyperedges inside y. Split at qubit l, with
 * edge the state of the qubits below l (y_l plays no part there), the half y_l = 0 is edge, and the half y_l = 1
 * is edge times r w_q^c D(gt_l): every hyperedge whose top vertex, its least qubit, is l puts its multiplicity,
 * scaled to Z_q, on the rest of its qubits, a set of level l + 1, or into c if it is {l} alone. A rest needs a
 * column of level l + 1, a set of at most k + 1 qubits, so a hyperedge has at most k + 2 (the theorem's
 * hypothesis); a larger one stops the run before anything is built. Every node goes through MakeEdge, so the
 * edge is canonical whatever the skips do, and L2 is MakeEdge's own business (ME9). r = 2 is the biased state of
 * the paper's Definition 8.
 */
LIMDD
glimdd_tower(const glimdd_term_t *terms, size_t nterms, uint32_t p, EVBDD_WGT r)
{
    /* With X too, since milestone M4's step U7 (design_m4.md 5, BD2): the products and MakeEdge take X-parts. */
    const uint32_t n = limdd_level(LIMDD_TERMINAL), q = glimdd_session.q;
    terms_check("glimdd_tower", terms, nterms, p, glimdd_session.k + 2, "of a tower");
    LIMDD edge = limdd_one_edge();
    for (uint32_t l = n; l-- > 0;) {
        /* gt_l at level l + 1, in a frame closed again before MakeEdge, which opens frames of its own. */
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_xel_t g = xel_alloc(l + 1);
        uint32_t c = 0;
        for (size_t i = 0; i < nterms; i++) {
            const glimdd_term_t *t = &terms[i];
            if (t->q[0] != l) continue;
            const glimdd_dig_t d = term_digit(t->m, p);
            if (t->r == 1) {
                c = (c + d) % q;
            } else {
                const glimdd_set_t a = term_set(t, 1);
                const uint32_t col = glimdd_set_col(l + 1, &a);
                g.d[col] = (glimdd_dig_t)((g.d[col] + d) % q);
            }
        }
        /* w_q^c is w_2q^(2c): an even power, which the omega table holds on either backend. */
        g.p = 2 * c;
        const LIMDD_LIM gl = xel_to_lim(&g, r);
        glimdd_scratch_close(f);
        edge = glimdd_makeedge(l, edge, lim_times_edge(gl, edge));
    }
    return edge;
}

/*
 * BD3: the IQP state before its last H layer, D(d) applied to |+>^n with |+> = |0> + |1>: the label D(d) on the
 * terminal edge, read at level 0, every term a digit on its own set there, so of at most k + 1 qubits, and no
 * node. Its skip normal form is SN's (the root edge of def:snf). Under L2 a level an edge skips counts 1 / sqrt 2
 * (def:skip-semantics), so the edge then takes 2^(n/2), and denotes what the tower of the same terms does.
 */
LIMDD
glimdd_iqp_edge(const glimdd_term_t *terms, size_t nterms, uint32_t p)
{
    /* With X too, since milestone M4's step U7 (design_m4.md 5, BD3): SN reduces the label with X. */
    const uint32_t n = limdd_level(LIMDD_TERMINAL), q = glimdd_session.q;
    terms_check("glimdd_iqp_edge", terms, nterms, p, glimdd_session.k + 1, "of a label at level 0");
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t g = xel_alloc(0);
    for (size_t i = 0; i < nterms; i++) {
        const glimdd_set_t a = term_set(&terms[i], 0);
        const uint32_t col = glimdd_set_col(0, &a);
        g.d[col] = (glimdd_dig_t)((g.d[col] + term_digit(terms[i].m, p)) % q);
    }
    const LIMDD_LIM l = xel_to_lim(&g, EVBDD_ONE);
    glimdd_scratch_close(f);
    const LIMDD e = glimdd_edge_canonical(0, limdd_bundle(l, LIMDD_TERMINAL));
    return limdd_l2_on ? limdd_scale_real(e, pow(M_SQRT2, (double)n)) : e;
}

/*
 * BD4's memo: the edge of each BDD word met, read at the word's own level, in an open-addressed array of this
 * call. A word enters once, and a node of the BDD under at most two words (f and its complement), so 4 x the
 * BDD's nodes + 16 slots stay less than half full, and the memo has no full path. That count is right only while
 * no other worker marks f's nodes (glimdd_from_bdd's contract in qsylvan_glimdd_build.h): two counts at once see
 * each other's marks and count too few, and the probe below would then find no free slot. The empty slot is 0,
 * which is sylvan_false, and false never enters.
 */
typedef struct {
    BDD *key;
    LIMDD *val;
    size_t size;
} bdd_memo_t;

static inline size_t
bdd_memo_slot(const bdd_memo_t *M, BDD f)
{
    size_t i = (size_t)((f * UINT64_C(0x9E3779B97F4A7C15)) >> 7) % M->size;
    while (M->key[i] != 0 && M->key[i] != f) i = i + 1 == M->size ? 0 : i + 1;
    return i;
}

/* The level a BDD word is read at: its variable, or n for the leaf true. */
static inline uint32_t
bdd_level(BDD f, uint32_t n)
{
    return f == sylvan_true ? n : sylvan_var(f);
}

/*
 * The edge of the word f read at `level`, at or above f's own. A level the BDD skips is one its cofactors agree
 * on, and an edge that skips it denotes that already; under L2 such a level counts 1 / sqrt 2, which the edge
 * then takes back, so that it denotes f's values exactly, as low normalisation has it.
 */
static inline LIMDD
bdd_edge_at(LIMDD e, BDD f, uint32_t level, uint32_t n)
{
    /* false is the zero edge, which has no level. */
    if (f == sylvan_false) return e;
    const uint32_t lev = bdd_level(f, n);
    assert(lev >= level);
    if (!limdd_l2_on || lev == level) return e;
    return limdd_scale_real(e, pow(M_SQRT2, (double)(lev - level)));
}

static LIMDD
bdd_build(bdd_memo_t *M, BDD f, uint32_t n)
{
    if (f == sylvan_false) return limdd_zero_edge();
    if (f == sylvan_true) return limdd_one_edge();
    const size_t i = bdd_memo_slot(M, f);
    if (M->key[i] == f) return M->val[i];
    const uint32_t var = sylvan_var(f);
    assert(var < n && "a BDD variable is a qubit of the session");
    /* sylvan_low and sylvan_high carry f's complement bit to the children. */
    const BDD f0 = sylvan_low(f), f1 = sylvan_high(f);
    const LIMDD lo = bdd_edge_at(bdd_build(M, f0, n), f0, var + 1, n);
    const LIMDD hi = bdd_edge_at(bdd_build(M, f1, n), f1, var + 1, n);
    const LIMDD e = glimdd_makeedge(var, lo, hi);
    /* The recursion has filled other slots, maybe the one f found empty: f's slot is looked for again. */
    const size_t j = bdd_memo_slot(M, f);
    assert(M->key[j] == 0);
    M->key[j] = f;
    M->val[j] = e;
    return e;
}

/*
 * BD4: the state sum_y f(y) |y> of the Boolean function f, a Sylvan BDD whose variable j is qubit j, by a
 * recursion on its words: false is the zero edge, true the one edge, and a node at var is MakeEdge of its two
 * cofactors. Without X every label is I under low normalisation (the note's cor:bool); with X, which it takes
 * since milestone M4's step U7 (design_m4.md 5), cor:bool does not hold: MakeEdge may put X-parts on labels,
 * and a coset of a code, from the BDD of its parity checks, takes fewer nodes. On the calling worker alone, with
 * no safepoint: nothing it holds can be collected. sylvan_nodecount writes mark bits into f's nodes, so no other
 * worker may touch them while this runs (the header says what that rules out).
 */
LIMDD
glimdd_from_bdd(BDD f)
{
    const uint32_t n = limdd_level(LIMDD_TERMINAL);
    if (f == sylvan_false) return limdd_zero_edge();
    if (f == sylvan_true) return bdd_edge_at(limdd_one_edge(), f, 0, n);
    bdd_memo_t M;
    M.size = 4 * sylvan_nodecount(f) + 16;
    M.key = (BDD *)calloc(M.size, sizeof(BDD));
    M.val = (LIMDD *)malloc(M.size * sizeof(LIMDD));
    if (M.key == NULL || M.val == NULL) {
        fprintf(stderr, "glimdd: glimdd_from_bdd: out of memory for a memo of %zu slots\n", M.size);
        exit(1);
    }
    const LIMDD e = bdd_edge_at(bdd_build(&M, f, n), f, 0, n);
    free(M.key);
    free(M.val);
    return e;
}

/*
 * BD5: the phase polynomial of the QFT matrix sum_{x,y} w_N^(x y) |x>|y> on 2 npairs qubits, N = 2^npairs, for
 * glimdd_tower at p = q = N: qubit 2i holds the bit of x of weight 2^pairs[i], qubit 2i + 1 the bit of y of the
 * same weight, and x y is the sum over every pair of an x-bit a and a y-bit b of 2^(d_a + d_b) x_a y_b. So each
 * such pair is a term {a, b} of multiplicity 2^(d_a + d_b) mod N, and none where that is 0. pairs is a
 * permutation of 0 .. npairs - 1: npairs - 1 down to 0 for the most significant bit first, 0 up for the least
 * (the paper's Theorem 13 covers every order). out has room for npairs^2 terms.
 */
size_t
glimdd_qft_terms(uint32_t npairs, const uint32_t *pairs, glimdd_term_t *out)
{
    assert(npairs >= 1 && npairs <= 16 && "N = 2^npairs is a q of the session");
#ifndef NDEBUG
    for (uint32_t i = 0; i < npairs; i++) {
        assert(pairs[i] < npairs);
        for (uint32_t j = 0; j < i; j++) assert(pairs[j] != pairs[i]);
    }
#endif
    const uint64_t N = UINT64_C(1) << npairs;
    size_t count = 0;
    for (uint32_t i = 0; i < npairs; i++) {
        for (uint32_t j = 0; j < npairs; j++) {
            const uint64_t m = (UINT64_C(1) << (pairs[i] + pairs[j])) % N;
            if (m == 0) continue;
            /* x's bit at qubit 2i, y's at qubit 2j + 1, the lower qubit first. */
            const uint32_t a = 2 * i, b = 2 * j + 1;
            glimdd_term_t *t = &out[count++];
            memset(t, 0, sizeof(*t));
            t->r = 2;
            t->q[0] = (uint8_t)(a < b ? a : b);
            t->q[1] = (uint8_t)(a < b ? b : a);
            t->m = (uint32_t)m;
        }
    }
    return count;
}

/* --- The test hook: step T8 ------------------------------------------------------------------------ */

/*
 * A collection point for test_limdd_gen_gc (design 6.3), which BD1 calls with its two halves on the refs while
 * glimdd_build_gc_every is nonzero. Each worker counts its own calls in the gc_hook word of its counter block
 * (design 6.2), which no other worker writes and glimdd_stats_read leaves out, and collects at every
 * glimdd_build_gc_every-th of them. A collection from inside a task is a CALL of limdd_gc, which opens a frame
 * that every worker joins (qsylvan_limdd_gc.h); what is live on any worker is on its refs at that point.
 */
VOID_TASK_IMPL_0(glimdd_build_gc_hook)
{
    const uint64_t every = glimdd_build_gc_every;
    if (every == 0) return;
    glimdd_block_t *b = glimdd_tls_block != NULL ? glimdd_tls_block : glimdd_block_make();
    b->gc_hook++;
    if (b->gc_hook % every != 0) return;
    CALL(limdd_gc);
}
