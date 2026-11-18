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
 * The canonical form of the generalised LIMDD in the diagonal family, qsylvan_glimdd_canon.h, as
 * milestone M3 landed it: the refusal of the bit-flip family, the per-worker counters, the session's
 * start and end (step T0), the normal form of a scalar (T3), R4 at a node and the skip normal form of
 * a root edge (T4), and MakeEdge (T5), design_m3.md 1 and 3. Milestone M4 extends MakeEdge and the root edge to the
 * bit-flip family at its step U6 (design_m4.md 1.1, 1.5): in a session with X neither refuses any more, MakeEdge takes
 * the branches 1.1 marks (a dead low branch moves high, R2 orients the children before R4X, the twisted run), and
 * the root edge reduces by the fibres of the store. glimdd_refuse_x stays for what milestone M4 lands later.
 *
 * The only mutable state is the counter blocks, one per worker, behind a thread-local pointer.
 * What R4 and the root edge return for their arguments is kept in Sylvan's operation cache, under
 * CACHE_GLIMDD_MINCOSET. MakeEdge keeps nothing of its own.
 */

#include <assert.h>
#include <math.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_r4x.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_glimdd_xstab.h"
#include "sylvan_edge_weights.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

/* M3 makes cells only through M1's makenode and M2's interning routines (design 7.4). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* --- The bit-flip family --------------------------------------------------------------- */

void
glimdd_refuse_x(const char *what)
{
    fprintf(stderr, "glimdd: %s: the bit-flip family comes with milestone M4\n", what);
    exit(1);
}

/* --- Counters ---------------------------------------------------------------------------- */

SYLVAN_TLS glimdd_block_t *glimdd_tls_block = NULL;

SYLVAN_NOINLINE glimdd_block_t *
glimdd_block_make(void)
{
    assert(glimdd_tls_block == NULL);
    /* Zeroed, on a line of its own and padded to whole lines (sylvan_platform.h). */
    glimdd_block_t *b = (glimdd_block_t *)sylvan_alloc_padded(sizeof(glimdd_block_t));
    if (b == NULL) {
        fprintf(stderr, "sylvan: out of memory for a glimdd counter block\n");
        exit(1);
    }
    glimdd_tls_block = b;
    return b;
}

/*
 * The sum of a read, in the caller's frame, with the word that orders it: the caller releases the
 * word after zeroing the sum, and each worker acquires it before adding and releases it after,
 * which the caller acquires once the TOGETHER task is done. Lace orders all of this already; the
 * word shows it to ThreadSanitizer, which sees none of Lace's hand-offs, and keeps the sum off any
 * static.
 */
typedef struct {
    glimdd_stats_t    sum;
    _Atomic(uint64_t) word;
} stats_read_t;

static void
stats_add_own(stats_read_t *r)
{
    const glimdd_block_t *b = glimdd_tls_block;
    if (b == NULL) return;
#define GLIMDD_STATS_ADD(f) __atomic_fetch_add(&r->sum.f, b->stats.f, __ATOMIC_RELAXED);
    GLIMDD_STATS_FIELDS(GLIMDD_STATS_ADD)
#undef GLIMDD_STATS_ADD
}

VOID_TASK_1(glimdd_stats_read_task, stats_read_t *, r)
{
    (void)atomic_load_explicit(&r->word, memory_order_acquire);
    stats_add_own(r);
    atomic_fetch_add_explicit(&r->word, 1, memory_order_release);
}

void
glimdd_stats_read(glimdd_stats_t *out)
{
    stats_read_t r;
    memset(&r.sum, 0, sizeof(r.sum));
    atomic_store_explicit(&r.word, 0, memory_order_release);
    if (lace_is_running()) TOGETHER(glimdd_stats_read_task, &r);
    (void)atomic_load_explicit(&r.word, memory_order_acquire);
    /* The caller's own block, if it is no worker: a worker's was in the task. */
    if (!lace_is_worker()) stats_add_own(&r);
    *out = r.sum;
}

/* --- The session ------------------------------------------------------------------------- */

static void
block_free_own(void)
{
    glimdd_block_t *b = glimdd_tls_block;
    if (b == NULL) return;
    glimdd_tls_block = NULL;
    sylvan_free_padded(b);
}

/* The argument keeps TOGETHER's variadic part from being empty, a C23 extension that -Wpedantic reports. */
VOID_TASK_1(glimdd_block_free_task, int, unused)
{
    (void)unused;
    block_free_own();
}

void
glimdd_canon_session_init(void)
{
    glimdd_build_gc_every = 0;
}

void
glimdd_canon_session_quit(void)
{
    if (lace_is_running()) TOGETHER(glimdd_block_free_task, 0);
    block_free_own();
}

/* --- The scalar normal form: step T3 ----------------------------------------------------- */

/*
 * The scalar of a label is the last thing its normal form fixes (the note's def:order): among the
 * values lambda w_q^p with the same group part, the one of least argument in [0, 2 pi) (lem:normal
 * (i), rem:scalar-impl (2) and (3)). MC5 finds p from the sector of lambda, the j with arg lambda in
 * [2 pi j / q, 2 pi (j + 1) / q), as p = -j mod q, and cleans the product (design 3.3 to 3.5). These
 * two functions are all the float decisions of the scalar (design 3.5's list); neither calls the
 * order of M2's labels, which the tests use as an oracle.
 */

/* 2 pi, to more digits than a double holds. */
#define CANON_TAU 6.283185307179586476925286766559

/*
 * Exact weights (design 3.4). A value of the qisq2 table is (a + b sqrt2) + i (c + d sqrt2) with
 * rationals a, b, c, d. Its double image adds two doubles, so where a and b nearly cancel it keeps
 * no correct digit, and not even the right sign: the value is read where the table keeps it, which
 * nothing writes once it is stored, and every decision is the sign of a number u + v sqrt2 with
 * rational u, v. The rationals of this file are on the stack, made and cleared within one call; no
 * GMP number is allocated through the qisq2 weight code (design 3.4, R11).
 *
 * The sign of u + v sqrt2. If u and v do not have opposite signs, it is the sign of the one that is
 * not 0. If they do, the term of larger modulus wins, compared by the squares u^2 and 2 v^2: as sqrt2
 * is irrational, these are equal only at u = v = 0. s and t are the caller's room for the squares.
 */
static int
exact_sign(mpq_srcptr u, mpq_srcptr v, mpq_ptr s, mpq_ptr t)
{
    const int su = mpq_sgn(u), sv = mpq_sgn(v);
    if (sv == 0 || su == sv) return su;
    if (su == 0) return sv;
    mpq_mul(s, u, u);
    mpq_mul(t, v, v);
    mpq_add(t, t, t);
    return mpq_cmp(s, t) > 0 ? su : sv;
}

/*
 * The octant o of a nonzero exact weight z, arg z in [o pi/4, (o + 1) pi/4), by the signs of re z,
 * im z, re z - im z and re z + im z: the quarter of the plane from the first two, and which half of
 * it from the diagonal through that quarter (the table of design 3.4). A boundary belongs to the
 * octant that starts there. Every rational of this frame is cleared on the one way out.
 */
static uint32_t
exact_octant(EVBDD_WGT w)
{
    const qisq2_t *z = (const qisq2_t *)wgt_store_get(wgt_storage, w);
    mpq_t u, v, s, t;
    mpq_init(u);
    mpq_init(v);
    mpq_init(s);
    mpq_init(t);
    const int re = exact_sign(z->a, z->b, s, t), im = exact_sign(z->c, z->d, s, t);
    assert(re != 0 || im != 0);
    uint32_t o;
    if (re > 0 && im >= 0) {
        /* [0, pi/2): below the line re = im while re - im > 0 */
        mpq_sub(u, z->a, z->c);
        mpq_sub(v, z->b, z->d);
        o = exact_sign(u, v, s, t) > 0 ? 0 : 1;
    } else if (re <= 0 && im > 0) {
        /* [pi/2, pi): before the line re = -im while re + im > 0 */
        mpq_add(u, z->a, z->c);
        mpq_add(v, z->b, z->d);
        o = exact_sign(u, v, s, t) > 0 ? 2 : 3;
    } else if (re < 0 && im <= 0) {
        /* [pi, 3 pi/2): before the line re = im while re - im < 0 */
        mpq_sub(u, z->a, z->c);
        mpq_sub(v, z->b, z->d);
        o = exact_sign(u, v, s, t) < 0 ? 4 : 5;
    } else {
        /* [3 pi/2, 2 pi), re >= 0 > im: before the line re = -im while re + im < 0 */
        mpq_add(u, z->a, z->c);
        mpq_add(v, z->b, z->d);
        o = exact_sign(u, v, s, t) < 0 ? 6 : 7;
    }
    mpq_clear(u);
    mpq_clear(v);
    mpq_clear(s);
    mpq_clear(t);
    return o;
}

uint32_t
glimdd_wgt_sector(EVBDD_WGT w, uint32_t N)
{
    assert(N >= 1);
    /* One sector; and the zero weight, which has no argument (design 3.3 leaves it out; D114). */
    if (N == 1 || w == EVBDD_ZERO) return 0;
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        /* SC-EX. N divides 8: at N = 16 the quotient 8 / N would be 0, and w_16 is not in Q(zeta_8). */
        assert(8 % N == 0);
        return exact_octant(w) / (8 / N);
    }
    /*
     * SC-FL. The band tau below each boundary is the decision band of the float tolerance, relative
     * to |w|, as glimdd_wgt_cmp computes it for one modulus: an argument within tau below a boundary
     * counts as on it, so a value on a boundary up to noise falls in the sector above, and one within
     * tau below 2 pi in sector 0, where cmp counts its argument as 0. The rotated scalar then has its
     * argument in [-tau, 2 pi / N - tau). The cap of a quarter sector binds only under a coarse
     * absolute rule at a tiny modulus.
     */
    assert((2 * (uint64_t)glimdd_session.q) % N == 0);
    const complex_t c = weight_as_complex(w);
    const double re = (double)c.r, im = (double)c.i;
    const double r = hypot(re, im);
    const double tol = fmax(limdd_lim_float_tol() * r, limdd_lim_float_tol_abs());
    const double u = CANON_TAU / (double)N;
    const double tau = fmin(tol / r, u / 4.0);
    double th = atan2(im, re);
    if (th < 0.0) th += CANON_TAU;
    const uint32_t j = (uint32_t)floor((th + tau) / u);
    return j >= N ? 0 : j;
}

EVBDD_WGT
glimdd_wgt_clean(EVBDD_WGT w)
{
    /* Exact weights, or floats that the table merges at tolerance 0: nothing to clean. */
    const double ftol = limdd_lim_float_tol();
    if (ftol <= 0.0) return w;
    const complex_t c = weight_as_complex(w);
    double re = (double)c.r, im = (double)c.i;
    const double tol = fmax(ftol * hypot(re, im), limdd_lim_float_tol_abs());
    bool changed = false;
    /* SC-CL 1: a component within tol of 0 is +0, as lim_clean does for the Pauli labels; -0 too. */
    if (fabs(re) <= tol && (re != 0.0 || signbit(re))) {
        re = 0.0;
        changed = true;
    }
    if (fabs(im) <= tol && (im != 0.0 || signbit(im))) {
        im = 0.0;
        changed = true;
    }
    /*
     * SC-CL 2: a value within tol of 1, after step 1, is 1, so that the skip test, which reads the
     * label's index, is as tolerant as the rest (design 3.5).
     */
    if (hypot(re - 1.0, im) <= tol && (re != 1.0 || im != 0.0)) {
        re = 1.0;
        im = 0.0;
        changed = true;
    }
    /* SC-CL 3: a lookup only if a component moved. */
    return changed ? complex_lookup(re, im) : w;
}

/* --- R4 and the root edge: step T4 -------------------------------------------------------- */

/*
 * Without X the class of a node's high label b, for children w0 and w1 read at var + 1, is the set
 * D_{k-1} S_0 b S_1 of the note's prop:class, S_i = Stab(w_i) = L(w_i). Every factor is diagonal, so
 * in the rows of design 2.1, [digits ..., phase] over Z_q, the class is lambda times the coset of
 * d (the digits of b) modulo H = D_{k-1} + L(w0) + L(w1), lambda the scalar of b. D_{k-1} holds every
 * lower digit (sets of at most k qubits) and every phase, so the least element of the class
 * (def:order, lem:normal (i)) has the least top digits of d + pi_top(L(w0)) + pi_top(L(w1)), 0 on
 * every lower set, and of the scalars lambda w_q^p left, which lem:scalars (iii) says are all of the
 * fibre without X, the one of least argument. MC3 finds the top digits by one Howell reduction that
 * also returns the element of L(w0) + L(w1) it used, which MC7 needs for the undo (design 1.3).
 *
 * The root edge (A, t) read at level is in skip normal form if A is the least element of the coset
 * A Stab(lift t) (def:snf); by lem:normal (iii) the coset has one element per group part, so the
 * least group part decides it, and its scalar comes with it: one reduction modulo the store, by M2's
 * glimdd_coset_min (SN3, design 1.4).
 *
 * Both are cached under CACHE_GLIMDD_MINCOSET with the key (b, sl, sr, level << 1 | mode), sl = 1 for
 * the root edge (design 1.5): the level, as the undo holds a control on it and two handles can both
 * be 1 at two levels; the mode, as a direct call can name the key of the other mode. No entry is made
 * in the other direction: on floats such an entry made the results depend on the table (design 3.6).
 */

#ifdef GLIMDD_MARKS_TSAN
/* TSan builds only: the marks of M3's hand-offs by fences (qsylvan_glimdd_canon.h); no byte is written. */
const char glimdd_tsan_marks[GLIMDD_TSAN_MARKS] = { 0 };
#endif

/* The key word of CACHE_GLIMDD_MINCOSET that holds the level and the mode. */
static inline uint64_t
mincoset_key(uint32_t level, limdd_coset_mode_t mode)
{
    return (uint64_t)level << 1 | (uint64_t)mode;
}

/* n lanes of 0 in the innermost open frame, whose blocks hold no promise of zeroes. */
static glimdd_dig_t *
lanes_zero(uint32_t n)
{
    glimdd_dig_t *const z = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)n * sizeof(glimdd_dig_t));
    memset(z, 0, (size_t)n * sizeof(glimdd_dig_t));
    return z;
}

/* acc += t r over n lanes, all in [0, q). */
static void
lanes_add_times(const glimdd_zn_t *Z, glimdd_dig_t *acc, uint32_t t, const glimdd_dig_t *r, uint32_t n)
{
    for (uint32_t j = 0; j < n; j++) acc[j] = (glimdd_dig_t)zn_add(Z, acc[j], zn_mul(Z, t, r[j]));
}

/*
 * The rows of a Howell form whose pivot lies in the first T columns. The rows come by pivot, so they
 * are a prefix; a row after them has no top digit, and so cannot move the top digits (design 1.3).
 */
static uint32_t
rows_with_top(const glimdd_mat_t *R, uint32_t T)
{
    uint32_t n = 0;
    while (n < R->nrows && R->piv[n] < T) n++;
    return n;
}

/*
 * min_coset NODE, MC0 to MC8: the least element L* of the class of b, b acting on var + 1 .. n - 1, sl
 * and sr the stores of the low and the high child read at var + 1; in *undo the label U on var .. n - 1
 * with |0>|w0> + |1> b |w1> = U (|0>|w0> + |1> L* |w1>). For L* = f s0 b s1, f in D_{k-1} and s_i in
 * S_i, U = (I (x) s0^-1) ctl_var(f^-1) (the note's prop:deposit): the inverse of f, not f, which only
 * an f of order two would allow, and s1 does not enter U, as it fixes w1, though it enters f.
 */
static LIMDD_LIM
min_coset_node(uint32_t var, LIMDD_LIM b, uint64_t sl, uint64_t sr, LIMDD_LIM *undo)
{
    /* MC0 */
    uint64_t r1, r2;
    if (cache_get6(CACHE_GLIMDD_MINCOSET, b, sl, sr, mincoset_key(var, LIMDD_COSET_NODE), 0, &r1, &r2)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_MINCOSET, b, sl, sr, mincoset_key(var, LIMDD_COSET_NODE));
        *undo = (LIMDD_LIM)r2;
        return (LIMDD_LIM)r1;
    }
    GLIMDD_COUNT(r4_miss);
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t q = glimdd_session.q, lv = var + 1;
    const uint32_t M = glimdd_level_M(lv), T = glimdd_level_T(lv);
    const glimdd_frame_t f = glimdd_scratch_open();

    /* MC1: b as the digits d of its level and its scalar lam; a and bs the elements of L(w0) and L(w1) used. */
    EVBDD_WGT lam;
    const glimdd_xel_t e = xel_from_lim(b, lv, &lam);
    const glimdd_dig_t *const d = e.d;
    glimdd_dig_t *const a = lanes_zero(M + 1), *const bs = lanes_zero(M + 1);
    glimdd_xel_t star = xel_alloc(lv);
    memcpy(star.d, d, (size_t)T * sizeof(glimdd_dig_t));

    bool top = false;
    for (uint32_t j = 0; j < T && !top; j++) top = d[j] != 0;
    if (!top || (sl == GLIMDD_STAB_TRIVIAL && sr == GLIMDD_STAB_TRIVIAL)) {
        /* MC2: nothing to reduce, at T = 0 too; no store is read. */
        GLIMDD_COUNT(r4_fast);
    } else {
        /*
         * MC3: the rows of L(w0) and of L(w1) with a top digit, G their top digits, and S the Howell form
         * of [G | I_s]. Row operations keep the shape [sum c_i G_i | c], so reducing [d_top | 0] by S leaves
         * the least element of d_top + span(G) on the top lanes and -c on the tag lanes, which are then the
         * coefficients, sign included, of the combination that reaches it from d_top.
         */
        GLIMDD_COUNT(r4_reduce);
        glimdd_mat_t R0 = glimdd_mat_alloc(M + 1, M + 1), R1 = glimdd_mat_alloc(M + 1, M + 1);
        glimdd_stab_load_primal(sl, lv, GLIMDD_CMAP_FULL, &R0);
        if (sr != sl) glimdd_stab_load_primal(sr, lv, GLIMDD_CMAP_FULL, &R1);
        const uint32_t n0 = rows_with_top(&R0, T), n1 = rows_with_top(&R1, T), s = n0 + n1;
        if (s > 0) {
            glimdd_mat_t G = glimdd_mat_alloc(s, T);
            for (uint32_t i = 0; i < n0; i++)
                memcpy(glimdd_mat_row(&G, i), glimdd_mat_row(&R0, i), (size_t)T * sizeof(glimdd_dig_t));
            for (uint32_t i = 0; i < n1; i++)
                memcpy(glimdd_mat_row(&G, n0 + i), glimdd_mat_row(&R1, i), (size_t)T * sizeof(glimdd_dig_t));
            G.nrows = s;
            glimdd_mat_t S = glimdd_mat_alloc(T + s, T + s);
            glimdd_hsolver(Z, &G, s, &S);
            glimdd_dig_t *const y = lanes_zero(T + s);
            memcpy(y, d, (size_t)T * sizeof(glimdd_dig_t));
            glimdd_hreduce(Z, &S, y);
            memcpy(star.d, y, (size_t)T * sizeof(glimdd_dig_t));
            for (uint32_t i = 0; i < n0; i++)
                if (y[T + i] != 0) lanes_add_times(Z, a, y[T + i], glimdd_mat_row(&R0, i), M + 1);
            for (uint32_t i = 0; i < n1; i++)
                if (y[T + n0 + i] != 0) lanes_add_times(Z, bs, y[T + n0 + i], glimdd_mat_row(&R1, i), M + 1);
        }
    }
#ifndef NDEBUG
    for (uint32_t j = 0; j < T; j++) assert(zn_add(Z, d[j], zn_add(Z, a[j], bs[j])) == star.d[j]);
#endif

    /*
     * MC4: what the free factor f = w_q^(p - c) D(-low) cancels: the lower digits low of d + a + bs and
     * their phase c. gt, the row of f^-1, holds them for MC7: 0 on the top block, low, and c - p.
     */
    glimdd_dig_t *const gt = lanes_zero(M + 1);
    for (uint32_t j = T; j < M; j++) gt[j] = (glimdd_dig_t)zn_add(Z, d[j], zn_add(Z, a[j], bs[j]));
    const uint32_t c = zn_add(Z, a[M], bs[M]);

    /* MC5: the scalar of least argument among lam w_q^p, by its sector, cleaned (design 3.3 to 3.5). */
    const uint32_t p = (q - glimdd_wgt_sector(lam, q) % q) % q;
    const EVBDD_WGT lamstar = glimdd_wgt_clean(wgt_mul(lam, glimdd_phase(p)));

    /* MC6: L*, the top digits t* and nothing else. */
    const LIMDD_LIM Lstar = xel_to_lim(&star, lamstar);

    /* MC7: U = (I (x) s0^-1) ctl_var(f^-1), the row node_map(-a, gt) at var, with the scalar 1. */
    gt[M] = (glimdd_dig_t)zn_sub(Z, c, p);
    glimdd_dig_t *const u = lanes_zero(M + 1);
    for (uint32_t j = 0; j <= M; j++) u[j] = (glimdd_dig_t)zn_neg(Z, a[j]);
    glimdd_dig_t *const row = lanes_zero(glimdd_level_M(var) + 1);
    xel_node_row(Z, var, u, gt, row);
    glimdd_xel_t ue = xel_alloc(var);
    xel_row_elem(Z, row, &ue);
    const LIMDD_LIM U = xel_to_lim(&ue, EVBDD_ONE);
    glimdd_scratch_close(f);

    /* MC8 */
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_MINCOSET, b, sl, sr, mincoset_key(var, LIMDD_COSET_NODE));
    cache_put6(CACHE_GLIMDD_MINCOSET, b, sl, sr, mincoset_key(var, LIMDD_COSET_NODE), 0, Lstar, U);
    *undo = U;
    return Lstar;
}

/*
 * min_coset EDGE, SN3: the least element of b Stab, b acting on level .. n - 1 and h the store read at
 * level. Without X the store has no fibres, and M2's glimdd_coset_min reduces [d ..., 0] modulo L: the
 * digits come out least, and the phase lane c it leaves is the power of w_q that the scalar takes on
 * (it returns p = 2c). Handle 1 leaves b as it is. With X (design_m4.md 1.5) glimdd_coset_min first
 * brings the X-part to its least by the store's fibres, multiplying by them on the right, and the
 * phase it leaves may then be odd: xel_to_lim multiplies w_2q^p into the scalar.
 */
static LIMDD_LIM
min_coset_edge(uint32_t level, LIMDD_LIM b, uint64_t h)
{
    uint64_t r1, r2;
    if (cache_get6(CACHE_GLIMDD_MINCOSET, b, GLIMDD_STAB_TRIVIAL, h, mincoset_key(level, LIMDD_COSET_EDGE), 0, &r1, &r2)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_MINCOSET, b, GLIMDD_STAB_TRIVIAL, h, mincoset_key(level, LIMDD_COSET_EDGE));
        return (LIMDD_LIM)r1;
    }
    const glimdd_frame_t f = glimdd_scratch_open();
    EVBDD_WGT lam;
    glimdd_xel_t e = xel_from_lim(b, level, &lam);
    glimdd_coset_min(level, h, &e);
    const LIMDD_LIM L = xel_to_lim(&e, lam);
    glimdd_scratch_close(f);
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_MINCOSET, b, GLIMDD_STAB_TRIVIAL, h, mincoset_key(level, LIMDD_COSET_EDGE));
    cache_put6(CACHE_GLIMDD_MINCOSET, b, GLIMDD_STAB_TRIVIAL, h, mincoset_key(level, LIMDD_COSET_EDGE), 0, L, 0);
    return L;
}

LIMDD_LIM
glimdd_min_coset_diag(uint32_t var, LIMDD_LIM b, uint64_t sl, uint64_t sr, limdd_coset_mode_t mode, LIMDD_LIM *undo)
{
    /*
     * The entry of a spec without X. With X only EDGE comes here, from the root edge and from glimdd_min_coset_x,
     * the table's entry with X, which leaves its EDGE mode to this one (design_m4.md 0.2, 1.5).
     */
    assert(!glimdd_session.x || mode == LIMDD_COSET_EDGE);
    if (mode == LIMDD_COSET_EDGE) {
        /* sl is unused, and no undo is written (qsylvan_limdd_group.h: pass 1 and NULL). */
        (void)sl;
        assert(undo == NULL);
        return min_coset_edge(var, b, sr);
    }
    assert(mode == LIMDD_COSET_NODE && undo != NULL);
    return min_coset_node(var, b, sl, sr, undo);
}

LIMDD
glimdd_edge_canonical(uint32_t level, LIMDD e)
{
    /* With X too, since milestone M4 (design_m4.md 1.5): SN0 to SN3 as they stand. */
    if (limdd_edge_is_zero(e)) return limdd_zero_edge();
    const LIMDD_LIM l = limdd_label(e);
    /*
     * SN0: a label without digits has the group part 0, the least there is, and the coset has one
     * element on it (lem:normal (iii)): no store is computed or read for it. With X the body holds the
     * X-part too, so a body of 0 is a label with neither digits nor X-part.
     */
    if (glimdd_lim_body(l) == 0) {
        GLIMDD_COUNT(snf_nodigit);
        return e;
    }
    const LIMDD_TARG t = limdd_target(e);
    /*
     * SN1: the target's store read at level, the levels the edge skips included (ST3); 1 from KT_0, lem:tlift. With X
     * it is ST3X's: 1 from KT_0 and rho only at the node's own level, as a skipped level adds its X (lem:tlift).
     */
    const uint64_t h = glimdd_stab_at(level, t);
    if (h == GLIMDD_STAB_TRIVIAL) {
        /* SN2: the coset of the trivial group is the label alone. */
        GLIMDD_COUNT(snf_fast);
        return e;
    }
    /* SN3 */
    GLIMDD_COUNT(snf_full);
    return limdd_bundle(glimdd_min_coset_diag(level, l, GLIMDD_STAB_TRIVIAL, h, LIMDD_COSET_EDGE, NULL), t);
}

/* --- MakeEdge: step T5 --------------------------------------------------------------------- */

/*
 * The fully reduced edge of |0>|low> + |1>|high> (the note's def:fr), in the nine steps of design 1.2. Its
 * parts are R1 to R5 of def:fr in the order rem:makeedge gives them: the zero edges (R1), a dead branch, which
 * without X stays where it is, its label carried by the root (R3), the low label divided out (R3), the high
 * label brought to the least of its class (R4, min_coset NODE), the skip, then the node (R5) and the skip
 * normal form of the root edge (def:snf). The skip comes right after R4, on the one candidate there is, and
 * before anything is interned: by lem:skipcond the node is skippable iff its children are one node and its
 * class holds I, and by lem:classI R4 then returns I exactly, so equal targets and L* = I is the whole test.
 * By thm:canon the result is one edge per state, whatever labels came in.
 *
 * With X (milestone M4, design_m4.md 1.1) the steps are those of 1.1: ME1 to ME4b as here, a dead low branch moved
 * high in makeedge_dead, and ME5 to ME8 in makeedge_node_x: both stores always read, R2's orientation of the children
 * by node index before R4X (min_coset NODE with X), the skip on the untwisted candidate, and with one target the
 * twisted run (ME6.5), whose root and the swap's take one undo formula (1.3).
 */

/*
 * Whether the label l has a digit on a set of k + 1 qubits, a top digit (ME5a). From its summary when that
 * says no digit, or no digit below the top arity; otherwise by a walk over its digit cells, every one of them,
 * as a lower digit may come before a top one in skey order. Nothing is decoded. The walk reads digit cells
 * only, which holds as only a session without X calls it: with X there is no ME5a (design_m4.md 1.1), and a
 * label has X cells, so a walk there would start at glimdd_body_digit_head.
 */
static bool
glimdd_lim_has_top(LIMDD_LIM l)
{
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
    (void)top;
    assert(!has_x);
    if (nnz == 0) return false;
    if (!has_low) return true;
    const uint32_t arity = glimdd_session.k + 1;
    for (uint64_t i = glimdd_lim_body(l); i != 0;) {
        const glimdd_cell_t c = glimdd_cell_read(i);
        if (glimdd_skey_arity(glimdd_cell_key(c)) == arity) return true;
        i = glimdd_cell_tail(c);
    }
    return false;
}

/*
 * R1 and R3 with one zero edge, without X: the node keeps the zero edge on its own side, as a dead low branch
 * cannot move high without X, and the live edge's label goes to the root (the note's rem:makeedge (1)). So
 * |1>|w> has a node of its own, (0, I -> t), not the node of |0>|w>. Its store is lem:dead's, and it is never
 * skippable (lem:skipcond: a zero cofactor). The root edge in its skip normal form.
 *
 * With X (design_m4.md 1.1, ME2) |1>|w> = X_var |0>|w>, so a dead low branch moves high: the node is always
 * (I -> t, 0), the one node of the orbit of both states, which ST4X stores as |0>|w>, and a dead low branch puts
 * X_var on the root, X_var (I (x) B) for the live label B.
 */
static LIMDD
makeedge_dead(uint32_t var, LIMDD live, bool low_dead)
{
    const LIMDD Ie = limdd_bundle(LIMDD_LIM_IDENTITY, limdd_target(live)), z = limdd_zero_edge();
    if (glimdd_session.x) {
        const LIMDD_TARG tx = limdd_makenode_flags(var, Ie, z, glimdd_tflags(var, Ie, z));
        const LIMDD_LIM B = limdd_label(live);
        const LIMDD_LIM root = low_dead ? limdd_group->mul(limdd_group->flip_at(var), B) : B;
        return glimdd_edge_canonical(var, limdd_bundle(root, tx));
    }
    const LIMDD lo = low_dead ? z : Ie, hi = low_dead ? Ie : z;
    const LIMDD_TARG t = limdd_makenode_flags(var, lo, hi, glimdd_tflags(var, lo, hi));
    return glimdd_edge_canonical(var, limdd_bundle(limdd_label(live), t));
}

/*
 * ME5 to ME8 with X (design_m4.md 1.1), for the low edge (a, t0) and the high edge (b, t1), both live, and
 * bp = a^-1 b, which ME4 and ME4b have passed. ME5: both children's stores read at var + 1, always (no ME5a: R4X
 * reduces the X-part and the scalar by the stores even where bp has no top digit). R2 before R4: when t1 precedes
 * t0 in the node order, by index (rem:order; the leaf, 1, is the least), the input is written as
 * X_var (I (x) b) (|0>|w1> + |1> b^-1 a |w0>) (rem:makeedge (6)), so the two edges are swapped, b' is formed again
 * by ME4's rule, and X_var goes on the root; ME4b ran on the unswapped bp, so the swap changes no annihilation. Then
 * R4X on the untwisted class (glimdd_min_coset_x NODE), whose undo U gives the root a U. ME6, the skip, on that
 * candidate, before anything is interned (lem:classI). ME6.5 with one target: the twisted run on bp^-1 against
 * (s0, s0); its label wins only when strictly less in def:order (lem:normal (ii)), and its root is X_var (I (x) b)
 * Uw, the undo formula of the swap (1.3). ME7 and ME8 as without X.
 */
static LIMDD
makeedge_node_x(uint32_t var, LIMDD_LIM a, LIMDD_LIM b, LIMDD_TARG t0, LIMDD_TARG t1, LIMDD_LIM bp)
{
    const limdd_group_t *const G = limdd_group;
    /* ME5: the stores, read before the swap, with the targets they belong to. */
    uint64_t s0 = glimdd_stab_at(var + 1, t0), s1 = glimdd_stab_at(var + 1, t1);
    /* R2: by node index, t0 = t1 never swaps. */
    const bool swapped = t0 != t1 && t1 < t0;
    if (swapped) {
        const LIMDD_LIM la = a;
        const LIMDD_TARG lt = t0;
        const uint64_t ls = s0;
        a = b;
        t0 = t1;
        s0 = s1;
        b = la;
        t1 = lt;
        s1 = ls;
        /* b' again by ME4's rule; a and b are live, and the hybrid rule at zero tolerance 0 merges no product with 0. */
        const LIMDD_LIM ainv = G->inverse(a);
        bp = ainv == LIMDD_LIM_ZERO ? G->ldiv(a, b) : G->mul(ainv, b);
        assert(bp != LIMDD_LIM_ZERO);
        GLIMDD_XCOUNT(swap);
    }
    LIMDD_LIM U = LIMDD_LIM_ZERO;
    LIMDD_LIM Lstar = glimdd_min_coset_x(var, bp, s0, s1, LIMDD_COSET_NODE, &U);
    LIMDD_LIM root = G->mul(a, U);
    if (swapped) root = G->mul(G->flip_at(var), root);
    /* As without X: a zero root on a live target would break M1's encoding. */
    if (root == LIMDD_LIM_ZERO) return limdd_zero_edge();

    /* ME6, the skip, on the untwisted candidate (design_m4.md 1.4). */
    if (t0 == t1 && Lstar == LIMDD_LIM_IDENTITY) {
        GLIMDD_COUNT(skip);
        return glimdd_edge_canonical(var, limdd_bundle(root, t0));
    }

    /* ME6.5, the twisted run: one target, so no swap was made and b is the input's high label. */
    if (t0 == t1) {
        const LIMDD_LIM binv = G->inverse(bp);
        assert(binv != LIMDD_LIM_ZERO);
        LIMDD_LIM Uw = LIMDD_LIM_ZERO;
        const LIMDD_LIM Lw = glimdd_min_coset_x(var, binv, s0, s0, LIMDD_COSET_NODE, &Uw);
        GLIMDD_XCOUNT(twisted_run);
        if (G->cmp(Lw, Lstar) < 0) {
            Lstar = Lw;
            root = G->mul(G->flip_at(var), G->mul(b, Uw));
            GLIMDD_XCOUNT(twisted_wins);
            if (root == LIMDD_LIM_ZERO) return limdd_zero_edge();
        }
    }

    /* ME7 (R5): the node, its flags TBX's (glimdd_tflags routes there with X). */
    const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, t0), hi = limdd_bundle(Lstar, t1);
    const LIMDD_TARG t = limdd_makenode_flags(var, lo, hi, glimdd_tflags(var, lo, hi));
    GLIMDD_COUNT(node);

    /* ME8 */
    return glimdd_edge_canonical(var, limdd_bundle(root, t));
}

/* ME0 to ME8: the canonical edge without the L2 factor of ME9. */
static LIMDD
makeedge_canonical(uint32_t var, LIMDD low, LIMDD high)
{
    /* ME0: counted; with X too since milestone M4 (design_m4.md 1.1). */
    GLIMDD_COUNT(makeedge);
    assert(var < limdd_level(LIMDD_TERMINAL));
    assert(limdd_level(limdd_target(low)) > var && limdd_level(limdd_target(high)) > var);
    const limdd_group_t *const G = limdd_group;
    const bool lz = limdd_edge_is_zero(low), hz = limdd_edge_is_zero(high);

    /* ME1 (R1): the zero state. */
    if (lz && hz) {
        GLIMDD_COUNT(zero);
        return limdd_zero_edge();
    }
    /* ME2 (R1, R3): one dead branch. */
    if (lz) {
        GLIMDD_COUNT(dead_low);
        return makeedge_dead(var, high, true);
    }
    if (hz) {
        GLIMDD_COUNT(dead_high);
        return makeedge_dead(var, low, false);
    }
    /*
     * ME3: two equal edges, |+> (x) the state of low, which low denotes read at var (a lift: the skip rule of
     * def:fr). Its label may come unreduced, so the root edge is brought to its skip normal form at var.
     */
    if (low == high) {
        GLIMDD_COUNT(equal);
        return glimdd_edge_canonical(var, low);
    }

    /*
     * ME4 (R3): the low label divided out, b' = a^-1 b. Through the inverse and a product, as every quotient
     * of the canonical form is taken; one division only where the inverse has merged with 0, the one way then
     * to get it (on floats a single division rounds otherwise). A quotient merged with 0 is a dead high
     * branch.
     */
    const LIMDD_LIM a = limdd_label(low), b = limdd_label(high);
    const LIMDD_TARG t0 = limdd_target(low), t1 = limdd_target(high);
    const LIMDD_LIM ainv = G->inverse(a);
    const LIMDD_LIM bp = ainv == LIMDD_LIM_ZERO ? G->ldiv(a, b) : G->mul(ainv, b);
    if (bp == LIMDD_LIM_ZERO) {
        GLIMDD_COUNT(dead_high);
        return makeedge_dead(var, low, false);
    }
    /*
     * ME4b, under L2 only: both children have norm 1 there, so |b'| is the ratio of the branches' norms, and a
     * branch within the float tolerance of the other is what a cancellation leaves of a zero. Only the ratio is
     * read, never a weight alone, so a small root scalar stays as it is.
     */
    if (limdd_l2_on) {
        const double eps = limdd_lim_float_tol();
        const complex_t c = weight_as_complex(G->weight(bp));
        const double m = hypot((double)c.r, (double)c.i);
        if (m <= eps) {
            GLIMDD_COUNT(dead_high);
            return makeedge_dead(var, low, false);
        }
        if (m * eps >= 1.0) {
            GLIMDD_COUNT(dead_low);
            return makeedge_dead(var, high, true);
        }
    }

    /* With X, ME5 to ME8 are design_m4.md 1.1's (makeedge_node_x). */
    if (glimdd_session.x) return makeedge_node_x(var, a, b, t0, t1, bp);

    /*
     * ME5 (R4): the children's stores read at var + 1, lifted over what the edges skip (ST3; the label does
     * not enter them, prop:diag18). ME5a: without a top digit MC2 reads no store, so none is computed, and
     * every such label meets one cache entry, (b', 1, 1, var).
     */
    uint64_t s0 = GLIMDD_STAB_TRIVIAL, s1 = GLIMDD_STAB_TRIVIAL;
    if (glimdd_lim_has_top(bp)) {
        s0 = glimdd_stab_at(var + 1, t0);
        s1 = glimdd_stab_at(var + 1, t1);
    } else {
        GLIMDD_COUNT(me5_nostore);
    }
    LIMDD_LIM U = LIMDD_LIM_ZERO;
    const LIMDD_LIM Lstar = glimdd_min_coset_diag(var, bp, s0, s1, LIMDD_COSET_NODE, &U);
    /* |0>|low> + |1>|high> = a U (|0>|t0> + |1> L* |t1>) (prop:deposit), so the root label is a U. */
    const LIMDD_LIM root = G->mul(a, U);
    /*
     * a is not zero and U has modulus 1, so this needs a weight table that merges tiny values with 0, which the
     * hybrid rule at zero tolerance 0 does not; a zero label on a live target would break M1's encoding.
     */
    if (root == LIMDD_LIM_ZERO) return limdd_zero_edge();

    /* ME6, the skip: one target and L* = I exactly, an index comparison made tolerant by the clean of MC5. */
    if (t0 == t1 && Lstar == LIMDD_LIM_IDENTITY) {
        GLIMDD_COUNT(skip);
        return glimdd_edge_canonical(var, limdd_bundle(root, t0));
    }

    /* ME7 (R5): the node, its flags a function of (var, low, high) and the children's flags. */
    const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, t0), hi = limdd_bundle(Lstar, t1);
    const LIMDD_TARG t = limdd_makenode_flags(var, lo, hi, glimdd_tflags(var, lo, hi));
    GLIMDD_COUNT(node);

    /* ME8: the root edge in its skip normal form; the edges inside the node need none (def:snf). */
    return glimdd_edge_canonical(var, limdd_bundle(root, t));
}

LIMDD
glimdd_makeedge(uint32_t var, LIMDD low, LIMDD high)
{
    const LIMDD e = makeedge_canonical(var, low, high);
    /*
     * ME9, the L2 factor: under L2 a node denotes its state at norm 1, so the edge carries the norm divided
     * out, sqrt(1 + |b|^2) for a node made at var (M1's limdd_l2_node_factor), or sqrt 2 where the level is
     * skipped and the edge points below var. A positive real factor changes neither the node nor the group
     * part of the label, so the edge stays reduced.
     */
    if (!limdd_l2_on || limdd_edge_is_zero(e)) return e;
    const LIMDD_TARG t = limdd_target(e);
    const double f = limdd_level(t) > var ? M_SQRT2 : 1.0 / limdd_l2_node_factor(t);
    return limdd_scale_real(e, f);
}
