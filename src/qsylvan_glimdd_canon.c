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
 * The canonical form of the generalised LIMDD in the diagonal family, qsylvan_glimdd_canon.h. As
 * of step T3 of milestone M3: the refusal of the bit-flip family, the per-worker counters, the
 * session's start and end (T0), and the normal form of a scalar (T3); min_coset and the root edge
 * (T4) and MakeEdge (T5) stop the run until their step lands (design_m3.md 0.3).
 *
 * The only mutable state is the counter blocks, one per worker, behind a thread-local pointer.
 */

#include <assert.h>
#include <math.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_label.h"
#include "sylvan_edge_weights.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

/* M3 makes cells only through M1's makenode and M2's interning routines (design 7.4). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* A function whose step of milestone M3 has not landed stops the run here (design 0.3). */
static SYLVAN_NORETURN void
not_landed(const char *what, const char *step)
{
    fprintf(stderr, "glimdd: %s: %s of milestone M3 has not landed\n", what, step);
    exit(1);
}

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

LIMDD_LIM
glimdd_min_coset_diag(uint32_t var, LIMDD_LIM b, uint64_t sl, uint64_t sr, limdd_coset_mode_t mode, LIMDD_LIM *undo)
{
    (void)var;
    (void)b;
    (void)sl;
    (void)sr;
    (void)mode;
    (void)undo;
    not_landed("glimdd_min_coset_diag", "T4");
}

LIMDD
glimdd_edge_canonical(uint32_t level, LIMDD e)
{
    (void)level;
    (void)e;
    not_landed("glimdd_edge_canonical", "T4");
}

/* --- MakeEdge: step T5 --------------------------------------------------------------------- */

LIMDD
glimdd_makeedge(uint32_t var, LIMDD low, LIMDD high)
{
    (void)var;
    (void)low;
    (void)high;
    not_landed("glimdd_makeedge", "T5");
}
