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
 * Stabiliser stores with X in the group, qsylvan_glimdd_xstab.h, as of step U5 of milestone M4
 * (design_m4.md 8): M4's session block, the per-worker X counters and the session's start and end
 * (U0); a store's data in scratch with its load, intern, conjugation and fibre products, and the
 * lifted and dead stores ST2X and ST4X (U2); K', the parity and the part of a node's group without X
 * on its own qubit, NX3 to NX5, with the two test entries (U3); NodeStab with the element that flips
 * the node's own qubit (NX6, NX7), the trivial bits with rho (TBX) and the four entries of the group's
 * table with X (U5).
 *
 * The mutable state is the session block, written by the group's init alone, and the X counter
 * blocks, one per worker, behind a thread-local pointer. A store lives in M2's stab table, and what
 * ST2X and ST4X return for their arguments in Sylvan's operation cache under CACHE_GLIMDD_STABEXT,
 * with the keys milestone M3 gives its own lift and dead stores (design 1.7); NodeStab keeps nothing
 * of its own (a node's store is kept in M1's node_stab by milestone M3's glimdd_node_stab), and its two
 * runs of R4X are cached by R4X under CACHE_GLIMDD_MINCOSET. None of these functions makes a Lace call;
 * each opens at most one scratch frame of its own (design 6).
 */

#include <assert.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_gf2.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_r4x.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_glimdd_xstab.h"

/* M4 makes cells only through M1's makenode and M2's interning routines, as M3 (design_m3.md 7.4). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* --- The session block ------------------------------------------------------------------------ */

glimdd_xsession_t glimdd_xsession;

void
glimdd_x_session_init(void)
{
    /* q = 2^alpha o with o odd; q <= 2^16 (the group's init checks it), so both rings are in zn_init's range. */
    zn_two_adic(glimdd_session.q, &glimdd_xsession.alpha, &glimdd_xsession.o);
    zn_init(&glimdd_xsession.Z2, UINT32_C(1) << glimdd_xsession.alpha);
    zn_init(&glimdd_xsession.Zo, glimdd_xsession.o);
}

/* --- Counters --------------------------------------------------------------------------------- */

SYLVAN_TLS glimdd_xblock_t *glimdd_xtls_block = NULL;

SYLVAN_NOINLINE glimdd_xblock_t *
glimdd_xblock_make(void)
{
    assert(glimdd_xtls_block == NULL);
    /* Zeroed, on a line of its own and padded to whole lines (sylvan_platform.h). */
    glimdd_xblock_t *b = (glimdd_xblock_t *)sylvan_alloc_padded(sizeof(glimdd_xblock_t));
    if (b == NULL) {
        fprintf(stderr, "sylvan: out of memory for a glimdd X counter block\n");
        exit(1);
    }
    glimdd_xtls_block = b;
    return b;
}

/*
 * The sum of a read in the caller's frame, beside the word that orders it, as milestone M3's read
 * does (D109): the caller zeroes the sum and releases the word; each worker acquires the word, adds
 * its block with relaxed atomics and releases the word; the caller acquires it once the TOGETHER
 * task is done. Lace orders all of it already; the word is what ThreadSanitizer is shown, and no
 * static is written.
 */
typedef struct {
    glimdd_xstats_t   sum;
    _Atomic(uint64_t) word;
} xstats_read_t;

static void
xstats_add_own(xstats_read_t *r)
{
    const glimdd_xblock_t *b = glimdd_xtls_block;
    if (b == NULL) return;
#define GLIMDD_XSTATS_ADD(f) __atomic_fetch_add(&r->sum.f, b->stats.f, __ATOMIC_RELAXED);
    GLIMDD_XSTATS_FIELDS(GLIMDD_XSTATS_ADD)
#undef GLIMDD_XSTATS_ADD
}

VOID_TASK_1(glimdd_xstats_read_task, xstats_read_t *, r)
{
    (void)atomic_load_explicit(&r->word, memory_order_acquire);
    xstats_add_own(r);
    atomic_fetch_add_explicit(&r->word, 1, memory_order_release);
}

void
glimdd_xstats_read(glimdd_xstats_t *out)
{
    xstats_read_t r;
    memset(&r.sum, 0, sizeof(r.sum));
    atomic_store_explicit(&r.word, 0, memory_order_release);
    if (lace_is_running()) TOGETHER(glimdd_xstats_read_task, &r);
    (void)atomic_load_explicit(&r.word, memory_order_acquire);
    /* The caller's own block, if it is no worker: a worker's was in the task. */
    if (!lace_is_worker()) xstats_add_own(&r);
    *out = r.sum;
}

/* --- The session's end ------------------------------------------------------------------------ */

static void
xblock_free_own(void)
{
    glimdd_xblock_t *b = glimdd_xtls_block;
    if (b == NULL) return;
    glimdd_xtls_block = NULL;
    sylvan_free_padded(b);
}

/* The argument keeps TOGETHER's variadic part from being empty, a C23 extension that -Wpedantic reports. */
VOID_TASK_1(glimdd_xblock_free_task, int, unused)
{
    (void)unused;
    xblock_free_own();
}

void
glimdd_x_session_quit(void)
{
    if (lace_is_running()) TOGETHER(glimdd_xblock_free_task, 0);
    xblock_free_own();
}

/* --- Store data in scratch: step U2 ------------------------------------------------------------ */

/*
 * The data of the note's lem:LRtheta (design 2.1): L(S) as rows over Z_q on the full layout of the
 * level, the phase last; the reduced echelon basis of R(S), top-most pivot first; one element of S
 * over each basis vector. A handle holds them canonical: L in Howell form and each element the least
 * of its fibre, which M2's intern recomputes and asserts in a Debug build. Stores with X are always
 * primal (module.h), so a load never meets a dual.
 */

glimdd_xdata_t
glimdd_xdata_load(uint64_t h, uint32_t level)
{
    const uint32_t M1 = glimdd_level_M(level) + 1;
    /* No handle is dual where X is in the group or dual storage is off; a load reads no more cells than that. */
    assert(glimdd_session.x || !glimdd_session.dual_storage);
    glimdd_xdata_t S;
    S.level = level;
    /* A Howell form over M1 columns has at most M1 rows. */
    S.L = glimdd_mat_alloc(M1, M1);
    uint32_t t = 0;
    glimdd_xel_t *fib = NULL;
    glimdd_stab_load(h, level, GLIMDD_CMAP_FULL, &S.L, &t, &fib);
    S.t = t;
    S.th = fib;
    S.R = NULL;
    if (t > 0) {
        S.R = (glimdd_xmask_t *)glimdd_scratch_alloc((size_t)t * sizeof(glimdd_xmask_t));
        for (uint32_t i = 0; i < t; i++) S.R[i] = fib[i].x;
    }
    return S;
}

uint64_t
glimdd_xdata_intern(const glimdd_xdata_t *S)
{
#ifndef NDEBUG
    assert(S->L.ncols == glimdd_level_M(S->level) + 1);
    for (uint32_t i = 0; i < S->t; i++)
        assert(S->th[i].level == S->level && glimdd_xmask_cmp(&S->R[i], &S->th[i].x) == 0);
#endif
    /* The trivial group has no cell; nothing is written, so nothing is counted, as in milestone M3's ST7. */
    if (S->L.nrows == 0 && S->t == 0) return GLIMDD_STAB_TRIVIAL;
    /* Every store with X that is written comes through here: milestone M3's counter of written stores (design 2.4). */
    GLIMDD_COUNT(stab_store);
    return glimdd_stab_intern(S->level, GLIMDD_CMAP_FULL, &S->L, S->t, S->th);
}

/*
 * NX2, the note's lem:l27: conjugation by E carries the group that fixes w onto the group that fixes the
 * state E w. A diagonal element commutes with the digits of E, so conjugating a row of L by E is
 * conjugating it by X^x(E) alone, which xel_phi_row computes: the digits Psi(d, x), the phase
 * c + Phi(d, x) (lem:conj). Psi keeps each digit on its own set up to a sign and adds the others on
 * subsets of that set, which come later in order (15), so every row keeps its pivot column (design
 * 2.2's spot check D); the rows are kept as they come and not put in Howell form again. An X-part of E
 * cancels in E theta E^-1, so R stays as it is, and each fibre element becomes E theta E^-1, an element
 * over the same basis vector though not the least of its fibre in general.
 */
void
glimdd_xdata_conj(glimdd_xdata_t *S, const glimdd_xel_t *E)
{
    assert(E->level == S->level);
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    if (!glimdd_xmask_is_zero(&E->x)) {
        for (uint32_t i = 0; i < S->L.nrows; i++) {
            glimdd_dig_t *const row = glimdd_mat_row(&S->L, i);
            xel_phi_row(Z, S->level, row, &E->x, row);
        }
#ifndef NDEBUG
        /* Where piv[] names a row's pivot, as a load fills it, the conjugate's first nonzero lane is there still. */
        for (uint32_t i = 0; i < S->L.nrows; i++) {
            const glimdd_dig_t *const row = glimdd_mat_row(&S->L, i);
            uint32_t c = 0;
            while (c < S->L.ncols && zn_red(Z, row[c]) == 0) c++;
            assert(S->L.piv[i] == GLIMDD_NOPIV || S->L.piv[i] == c);
        }
#endif
    }
    if (S->t == 0) return;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t Einv = xel_alloc(S->level);
    xel_inv(Z, &Einv, E);
    for (uint32_t i = 0; i < S->t; i++) {
        xel_mul(Z, &S->th[i], E, &S->th[i]);
        xel_mul(Z, &S->th[i], &S->th[i], &Einv);
        assert(glimdd_xmask_cmp(&S->th[i].x, &S->R[i]) == 0);
    }
    glimdd_scratch_close(f);
}

/*
 * F2: an element of S over the X-part r, the product of the fibre elements over the coordinates of r
 * in the basis, in the basis's order (top-most pivot first). Any element of r's fibre would serve its
 * callers, which take it modulo L(S); this is the product design 2.2's F2 names, in a fixed order. An r
 * off the span of R(S) has no element: that is a caller's error, and it stops the run in every build.
 */
void
glimdd_xdata_rep(const glimdd_xdata_t *S, const glimdd_xmask_t *r, glimdd_xel_t *out)
{
    assert(out->level == S->level);
    glimdd_xmask_t c;
    memset(&c, 0, sizeof(c));
    if (!glimdd_gf2_coords(S->t, S->R, r, &c)) {
        fprintf(stderr, "sylvan: glimdd: a fibre product asked for an X-part outside R(S) at level %u\n", S->level);
        exit(1);
    }
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t acc = xel_alloc(S->level);
    for (uint32_t i = 0; i < S->t; i++)
        if (glimdd_xmask_has(&c, i)) xel_mul(Z, &acc, &acc, &S->th[i]);
    xel_copy(out, &acc);
    glimdd_scratch_close(f);
}

/* --- Lifts and dead stores: step U2 ------------------------------------------------------------ */

/*
 * The kinds of a key of CACHE_GLIMDD_STABEXT under the level, as milestone M3's stab.c numbers them
 * (its stabext_key and the enum before it, which stay static there): the key is level << 2 | kind.
 * Kind 1, the pair store of M3's ST5, is not used with X (design 1.7).
 */
enum { XSTAB_KIND_LIFT = 0, XSTAB_KIND_DEAD_LOW = 2, XSTAB_KIND_DEAD_HIGH = 3 };

static inline uint64_t
xstab_key(uint32_t level, uint32_t kind)
{
    return (uint64_t)level << 2 | kind;
}

/* n lanes of 0 in the innermost open frame, as M3's zero_lanes: a frame's blocks hold no promise of zeroes. */
static glimdd_dig_t *
xstab_zero_lanes(uint32_t n)
{
    glimdd_dig_t *const z = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)n * sizeof(glimdd_dig_t));
    memset(z, 0, (size_t)n * sizeof(glimdd_dig_t));
    return z;
}

/*
 * The fibres of a store read one level up, at level: R(S) and I (x) theta for each of its fibre elements
 * theta, into out's R and th from index `from` on. I (x) theta has theta's digits on the same sets and
 * none on a set with the new qubit, its X-part and its phase (xel_tensor).
 */
static void
xstab_tensor_fibres(const glimdd_xdata_t *C, uint32_t level, glimdd_xdata_t *out, uint32_t from)
{
    for (uint32_t i = 0; i < C->t; i++) {
        out->th[from + i] = xel_alloc(level);
        xel_tensor(&out->th[from + i], &C->th[i]);
        out->R[from + i] = C->R[i];
    }
}

/*
 * ST2X, the note's lem:lift1 and thm:lift with X: the store of |+> (x) w at level, for h the store of w
 * read at level + 1, the trivial group included. Its diagonal part is milestone M3's lift (stab.c's
 * lift_rows, followed here and not called): an element without X-part fixes |+> (x) w iff it acts on the
 * qubits below level by an element of L(w), and where the qubit `level` is 1 by one more that has no top
 * digit. So the rows are xel_node_row(r, 0) for every row r of h and xel_node_row(0, r) for the rows past
 * the top block; the first family lies on the sets without `level` and the phase, the second on the sets
 * with it, each keeps the column order, and the two merged by pivot are already the Howell form of their
 * sum (design 2.4, spot check C; a Debug intern recomputes it). With X, X_level fixes |+> too, so R(S)
 * gains the basis vector e_level, which leads at `level`, a qubit no X-part of w has: the basis
 * [e_level] ++ R(w) is reduced echelon as it stands, and its fibre elements X_level and I (x) theta are
 * each the least of their fibre with no reduction. So there is no relevel with X: the fibre list grows
 * at every lift, from the trivial group too (lem:tlift).
 */
uint64_t
glimdd_stab_lift1_x(uint64_t h, uint32_t level)
{
    const uint64_t key = xstab_key(level, XSTAB_KIND_LIFT);
    uint64_t res;
    if (cache_get3(CACHE_GLIMDD_STABEXT, h, 0, key, &res)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_STABEXT, h, 0, key, 0);
        return res;
    }
    GLIMDD_XCOUNT(lift_x);
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t Mc = glimdd_level_M(level + 1), Tc = glimdd_level_T(level + 1), Mp = glimdd_level_M(level);
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xdata_t C = glimdd_xdata_load(h, level + 1);
    uint32_t nC = 0;
    for (uint32_t i = 0; i < C.L.nrows; i++) nC += C.L.piv[i] >= Tc;

    /* The two families of rows, each in pivot order; then one merge by pivot, as lift_rows' loop. */
    const glimdd_dig_t *const zero = xstab_zero_lanes(Mc + 1);
    glimdd_mat_t A = glimdd_mat_alloc(C.L.nrows, Mp + 1);
    glimdd_mat_t B = glimdd_mat_alloc(nC, Mp + 1);
    for (uint32_t i = 0; i < C.L.nrows; i++) {
        const glimdd_dig_t *const r = glimdd_mat_row(&C.L, i);
        xel_node_row(Z, level, r, zero, glimdd_mat_row(&A, A.nrows++));
        if (C.L.piv[i] >= Tc) xel_node_row(Z, level, zero, r, glimdd_mat_row(&B, B.nrows++));
    }
    glimdd_mat_find_pivots(&A);
    glimdd_mat_find_pivots(&B);

    glimdd_xdata_t S;
    S.level = level;
    S.L = glimdd_mat_alloc(A.nrows + B.nrows, Mp + 1);
    for (uint32_t i = 0, j = 0; i < A.nrows || j < B.nrows; S.L.nrows++) {
        const bool from_a = j == B.nrows || (i < A.nrows && A.piv[i] < B.piv[j]);
        const glimdd_mat_t *const src = from_a ? &A : &B;
        const uint32_t r = from_a ? i++ : j++;
        memcpy(glimdd_mat_row(&S.L, S.L.nrows), glimdd_mat_row(src, r), (size_t)(Mp + 1) * sizeof(glimdd_dig_t));
        S.L.piv[S.L.nrows] = src->piv[r];
        assert(S.L.nrows == 0 || S.L.piv[S.L.nrows] > S.L.piv[S.L.nrows - 1]);
    }

    /* The fibres: X_level first, the element (0, 0, {level}), then I (x) theta for each fibre of h. */
    S.t = C.t + 1;
    S.R = (glimdd_xmask_t *)glimdd_scratch_alloc((size_t)S.t * sizeof(glimdd_xmask_t));
    S.th = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)S.t * sizeof(glimdd_xel_t));
    S.th[0] = xel_alloc(level);
    glimdd_xmask_flip(&S.th[0].x, level);
    S.R[0] = S.th[0].x;
    xstab_tensor_fibres(&C, level, &S, 1);

    res = glimdd_xdata_intern(&S);
    glimdd_scratch_close(f);
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_STABEXT, h, 0, key, 0);
    cache_put3(CACHE_GLIMDD_STABEXT, h, 0, key, res);
    return res;
}

/*
 * ST4X, the note's lem:dead with X: the store of |0>|w> (low_dead false) or |1>|w> (low_dead true) at var,
 * for s the store of w read at var + 1. L is milestone M3's ST4 (stab.c's glimdd_stab_dead, followed here):
 * an element without X-part fixes |0>|w> iff it acts below var by an element of L(w), and where qubit var
 * is 1 by anything more without a top digit, as that half of the state is 0; it fixes |1>|w> iff what it
 * does where qubit var is 1 is in L(w). So the rows are xel_node_row(r, 0) for the rows r of s and, for
 * each unit g of D_{k-1} at var + 1 (a column past the top block, or the phase), xel_node_row(0, g) for
 * |0>|w> and xel_node_row(-g, g) for |1>|w>; one Howell form over M_var + 1 columns. An element with the
 * X-part's bit var takes one half to the other and fixes neither state, so R(S) = R(w) (lem:dead), and
 * no fibre element I (x) theta needs a reduction: the digits that L adds on the sets with var are 0 in
 * it, and order (15) compares those first (design 2.3, prop:nodestab (1)); a Debug intern checks it.
 * With X MakeEdge makes the |0>|w> kind only (design 1.1's ME2); |1>|w> comes from the entry stab_of_node
 * and from nodes made by hand.
 */
uint64_t
glimdd_stab_dead_x(uint32_t var, uint64_t s, bool low_dead)
{
    const uint64_t key = xstab_key(var, low_dead ? XSTAB_KIND_DEAD_LOW : XSTAB_KIND_DEAD_HIGH);
    uint64_t res;
    if (cache_get3(CACHE_GLIMDD_STABEXT, s, 0, key, &res)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_STABEXT, s, 0, key, 0);
        return res;
    }
    GLIMDD_XCOUNT(dead_x);
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t Mc = glimdd_level_M(var + 1), Tc = glimdd_level_T(var + 1), Mp = glimdd_level_M(var);
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xdata_t C = glimdd_xdata_load(s, var + 1);

    glimdd_xdata_t S;
    S.level = var;
    const uint32_t nrows = C.L.nrows + (Mc + 1 - Tc);
    S.L = glimdd_mat_alloc(nrows + Mp + 1, Mp + 1);     /* room for glimdd_howell's completions (D8) */
    const glimdd_dig_t *const zero = xstab_zero_lanes(Mc + 1);
    for (uint32_t i = 0; i < C.L.nrows; i++)
        xel_node_row(Z, var, glimdd_mat_row(&C.L, i), zero, glimdd_mat_row(&S.L, S.L.nrows++));
    glimdd_dig_t *const u = xstab_zero_lanes(Mc + 1), *const g = xstab_zero_lanes(Mc + 1);
    const uint32_t one = zn_red(Z, 1), minus_one = zn_neg(Z, one);  /* both 0 over Z_1 */
    for (uint32_t j = Tc; j <= Mc; j++) {
        g[j] = (glimdd_dig_t)one;
        u[j] = (glimdd_dig_t)(low_dead ? minus_one : 0);
        xel_node_row(Z, var, u, g, glimdd_mat_row(&S.L, S.L.nrows++));
        g[j] = 0;
        u[j] = 0;
    }
    glimdd_howell(Z, &S.L);

    S.t = C.t;
    S.R = NULL;
    S.th = NULL;
    if (S.t > 0) {
        S.R = (glimdd_xmask_t *)glimdd_scratch_alloc((size_t)S.t * sizeof(glimdd_xmask_t));
        S.th = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)S.t * sizeof(glimdd_xel_t));
        xstab_tensor_fibres(&C, var, &S, 0);
    }

    res = glimdd_xdata_intern(&S);
    glimdd_scratch_close(f);
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_STABEXT, s, 0, key, 0);
    cache_put3(CACHE_GLIMDD_STABEXT, s, 0, key, res);
    return res;
}

/* --- K', and the node's stabilisers that leave its own qubit unflipped: step U3 ------------------------- */

/*
 * The note's sec:kprime for a node v = |0>|w0> + |1>|w1'> at var, w1' = L1 w1, with S0 = Stab(w0) and
 * S1' = Stab(w1') given as data read at lv = var + 1 (S1' made from the store of w1 by NX2). Notation as
 * there: the top sets are the sets of arity k + 1 below var, the first T columns of lv; B is the sum of the
 * top digits of L(S0) and of L(S1'); for r in K = R(S0) cap R(S1'), Delta(r) is s u^-1 for any u of S0 and
 * any s of S1' with X-part r (F2), defined up to L(S0) L(S1'). Only Delta's top digits, its phase's parity
 * and the X-parts enter, and each is the same for every choice above, so L may be any generators and each
 * th any element of its fibre: the contract of the _data entries (design 0.1). None of this makes a Lace
 * call or touches a table but through glimdd_xdata_rep.
 */

/* n masks, zeroed, in the innermost open frame (one at least, so that n = 0 needs no case). */
static glimdd_xmask_t *
xstab_masks(uint32_t n)
{
    const size_t bytes = (size_t)(n > 0 ? n : 1) * sizeof(glimdd_xmask_t);
    glimdd_xmask_t *const r = (glimdd_xmask_t *)glimdd_scratch_alloc(bytes);
    memset(r, 0, bytes);
    return r;
}

/* n identities at level, in the innermost open frame. */
static glimdd_xel_t *
xstab_elems(uint32_t n, uint32_t level)
{
    glimdd_xel_t *const e = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)(n > 0 ? n : 1) * sizeof(glimdd_xel_t));
    for (uint32_t i = 0; i < n; i++) e[i] = xel_alloc(level);
    return e;
}

/* D = s u^-1 at their level: for u in S0 and s in S1' over one X-part r, a diagonal element standing for Delta(r). */
static void
xstab_quot(const glimdd_xel_t *s, const glimdd_xel_t *u, glimdd_xel_t *D)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t ui = xel_alloc(u->level);
    xel_inv(Z, &ui, u);
    xel_mul(Z, D, s, &ui);
    glimdd_scratch_close(f);
    assert(glimdd_xmask_is_zero(&D->x));
}

/* Appends to A (T lanes, room enough) the first T lanes of every row of L, the rows' top digits. */
static void
xstab_top_rows(const glimdd_mat_t *L, uint32_t T, glimdd_mat_t *A)
{
    for (uint32_t i = 0; i < L->nrows; i++)
        memcpy(glimdd_mat_row(A, A->nrows++), glimdd_mat_row(L, i), (size_t)T * sizeof(glimdd_dig_t));
}

/* The reduced echelon form of the n vectors v, into out (room n); returns its dimension. */
static uint32_t
xstab_rref_of(uint32_t n, const glimdd_xmask_t *v, glimdd_xmask_t *out)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_gf2_t F = glimdd_gf2_alloc(n > 0 ? n : 1, false);
    for (uint32_t i = 0; i < n; i++) (void)glimdd_gf2_insert(&F, &v[i], NULL, NULL, NULL, NULL);
    glimdd_gf2_rref(&F);
    const uint32_t r = F.n;
    if (r > 0) memcpy(out, F.v, (size_t)r * sizeof(glimdd_xmask_t));
    glimdd_scratch_close(f);
    return r;
}

/*
 * NX3 (2), the note's lem:kp-two, when alpha >= 1, T > 0 and t > 0: over Z2 = Z_{2^alpha}, with N_j = 2^j A + B
 * reduced modulo 2^alpha, round j keeps of K_j the members c_1 b_1 + ... + c_t b_t (b the current basis) whose
 * sum of the c_i F_i lies in N_{j+1}, F_i the top digits of Delta(b_i) modulo 2^alpha. The c that do, modulo 2,
 * are the first t lanes of the kernel of the rows F_i stacked on generators of N_{j+1}, reduced modulo 2 (the
 * Howell property, thm:kprime's proof); their reduced echelon form gives the next basis, each vector with the
 * products of the u_i and of the s_i it sums, which are again elements of S0 and S1' over it. The rounds go into
 * out, a round that cuts counts kp_round_cut, and ker f_2 = K_alpha goes into K2 (room t) in reduced echelon
 * form; returns its dimension.
 */
static uint32_t
xstab_two_part(uint32_t lv, const glimdd_xdata_t *S0, const glimdd_xdata_t *S1, uint32_t t, const glimdd_xmask_t *Kb,
               const glimdd_xel_t *u, const glimdd_xel_t *s, glimdd_kprime_out_t *out, glimdd_xmask_t *K2)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z, *const Z2 = &glimdd_xsession.Z2;
    const uint32_t T = glimdd_level_T(lv), alpha = glimdd_xsession.alpha, nB = S0->L.nrows + S1->L.nrows;
    assert(alpha >= 1 && alpha <= 16 && T > 0 && t > 0);
    const glimdd_frame_t f = glimdd_scratch_open();
    /* The basis of K_j with its elements, in two buffers taken in turn. */
    glimdd_xmask_t *b[2] = { xstab_masks(t), xstab_masks(t) };
    glimdd_xel_t *bu[2] = { xstab_elems(t, lv), xstab_elems(t, lv) }, *bs[2] = { xstab_elems(t, lv), xstab_elems(t, lv) };
    for (uint32_t i = 0; i < t; i++) {
        b[0][i] = Kb[i];
        xel_copy(&bu[0][i], &u[i]);
        xel_copy(&bs[0][i], &s[i]);
    }
    glimdd_xel_t D = xel_alloc(lv);
    uint32_t cur = 0, tc = t;
    out->nrounds = alpha;
    for (uint32_t j = 0; j < alpha; j++) {
        out->rounds_in[j] = tc;
        out->rounds_out[j] = 0;
        if (tc == 0) continue;
        /* The rows F_i, then 2^(j+1) e_a for each top set a unless that is 0, then the top digits of L(S0) and L(S1'). */
        const uint32_t g = (UINT32_C(1) << (j + 1)) % Z2->N;
        glimdd_mat_t A = glimdd_mat_alloc(tc + T + nB, T);
        for (uint32_t i = 0; i < tc; i++) {
            xstab_quot(&bs[cur][i], &bu[cur][i], &D);
            memcpy(glimdd_mat_row(&A, A.nrows++), xel_ptop(&D), (size_t)T * sizeof(glimdd_dig_t));
        }
        for (uint32_t a = 0; g != 0 && a < T; a++) glimdd_mat_row(&A, A.nrows++)[a] = (glimdd_dig_t)g;
        xstab_top_rows(&S0->L, T, &A);
        xstab_top_rows(&S1->L, T, &A);
        glimdd_mat_reduce(Z2, &A);
        glimdd_mat_t Kr = glimdd_mat_alloc(A.nrows, A.nrows);
        glimdd_hkernel(Z2, &A, &Kr);
        /* The kernel's first tc lanes modulo 2, as masks of tc bits, in reduced echelon form. */
        glimdd_gf2_t C = glimdd_gf2_alloc(tc, false);
        for (uint32_t r = 0; r < Kr.nrows; r++) {
            const glimdd_dig_t *const row = glimdd_mat_row(&Kr, r);
            glimdd_xmask_t c;
            memset(&c, 0, sizeof(c));
            for (uint32_t i = 0; i < tc; i++)
                if (row[i] & 1) glimdd_xmask_flip(&c, i);
            if (!glimdd_xmask_is_zero(&c)) (void)glimdd_gf2_insert(&C, &c, NULL, NULL, NULL, NULL);
        }
        glimdd_gf2_rref(&C);
        const uint32_t nx = cur ^ 1;
        for (uint32_t r = 0; r < C.n; r++) {
            memset(&b[nx][r], 0, sizeof(glimdd_xmask_t));
            xel_set_identity(&bu[nx][r]);
            xel_set_identity(&bs[nx][r]);
            for (uint32_t i = 0; i < tc; i++) {
                if (!glimdd_xmask_has(&C.v[r], i)) continue;
                b[nx][r] = glimdd_xmask_xor(&b[nx][r], &b[cur][i]);
                xel_mul(Z, &bu[nx][r], &bu[nx][r], &bu[cur][i]);
                xel_mul(Z, &bs[nx][r], &bs[nx][r], &bs[cur][i]);
            }
        }
        out->rounds_out[j] = C.n;
        if (C.n < tc) GLIMDD_XCOUNT(kp_round_cut);
        tc = C.n;
        cur = nx;
    }
    const uint32_t n = xstab_rref_of(tc, b[cur], K2);
    assert(n == tc);
    glimdd_scratch_close(f);
    return n;
}

/* A top set's character on K: bit i of psi is chi_a(b_i) as a bit, for the column a. */
typedef struct {
    glimdd_xmask_t psi;
    uint32_t       a;
} xstab_char_t;

static int
xstab_char_cmp(const void *x, const void *y)
{
    const xstab_char_t *const p = (const xstab_char_t *)x, *const r = (const xstab_char_t *)y;
    for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++)
        if (p->psi.w[w] != r->psi.w[w]) return p->psi.w[w] < r->psi.w[w] ? -1 : 1;
    return p->a < r->a ? -1 : p->a > r->a;
}

/*
 * NX3 (3), the note's lem:kp-odd, when o > 1, T > 0 and t > 0, on K's basis b_1 .. b_t from (1): over Zo = Z_o,
 * the top sets fall into blocks by their character psi on K, (chi_a(b_i))_i. For each block of a nonzero psi,
 * one membership test in B_o, the Howell form over Z_o of the top digits of L(S0) and L(S1'), of f_i0's digits on
 * that block (the others 0), i0 the first basis vector psi takes to -1: if it fails, ker f_o lies in ker psi,
 * and the block is a cut (out->oddcut, kp_odd_cut). ker f_o is then the null space of the cuts, taken back to
 * X-parts and put in reduced echelon form into Ko (room t); returns its dimension.
 */
static uint32_t
xstab_odd_part(uint32_t lv, const glimdd_xdata_t *S0, const glimdd_xdata_t *S1, uint32_t t, const glimdd_xmask_t *Kb,
               const glimdd_xel_t *u, const glimdd_xel_t *s, glimdd_kprime_out_t *out, glimdd_xmask_t *Ko)
{
    const glimdd_zn_t *const Zo = &glimdd_xsession.Zo;
    const uint32_t T = glimdd_level_T(lv), nB = S0->L.nrows + S1->L.nrows;
    assert(glimdd_xsession.o > 1 && T > 0 && t > 0);
    const glimdd_frame_t f = glimdd_scratch_open();
    /* f_i: the top digits of Delta(b_i) modulo o. */
    glimdd_dig_t *const F = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)t * T * sizeof(glimdd_dig_t));
    glimdd_xel_t D = xel_alloc(lv);
    for (uint32_t i = 0; i < t; i++) {
        xstab_quot(&s[i], &u[i], &D);
        for (uint32_t a = 0; a < T; a++) F[(size_t)i * T + a] = (glimdd_dig_t)zn_red(Zo, D.d[a]);
    }
    glimdd_mat_t Bo = glimdd_mat_alloc(nB + T, T);
    xstab_top_rows(&S0->L, T, &Bo);
    xstab_top_rows(&S1->L, T, &Bo);
    glimdd_mat_reduce(Zo, &Bo);
    glimdd_howell(Zo, &Bo);
    /* The top sets sorted by their character, so that each block is a run. */
    xstab_char_t *const ch = (xstab_char_t *)glimdd_scratch_alloc((size_t)T * sizeof(xstab_char_t));
    for (uint32_t a = 0; a < T; a++) {
        memset(&ch[a].psi, 0, sizeof(glimdd_xmask_t));
        ch[a].a = a;
        for (uint32_t i = 0; i < t; i++)
            if (xel_chibit(lv, a, &Kb[i])) glimdd_xmask_flip(&ch[a].psi, i);
    }
    qsort(ch, T, sizeof(xstab_char_t), xstab_char_cmp);
    glimdd_xmask_t *const cut = xstab_masks(T);
    glimdd_dig_t *const x0 = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)T * sizeof(glimdd_dig_t));
    uint32_t ncut = 0;
    for (uint32_t a = 0; a < T;) {
        uint32_t e = a + 1;
        while (e < T && glimdd_xmask_cmp(&ch[e].psi, &ch[a].psi) == 0) e++;
        if (!glimdd_xmask_is_zero(&ch[a].psi)) {
            const uint32_t i0 = glimdd_xmask_lead(&ch[a].psi);
            memset(x0, 0, (size_t)T * sizeof(glimdd_dig_t));
            for (uint32_t c = a; c < e; c++) x0[ch[c].a] = F[(size_t)i0 * T + ch[c].a];
            if (!glimdd_hmember(Zo, &Bo, x0)) {
                cut[ncut++] = ch[a].psi;
                GLIMDD_XCOUNT(kp_odd_cut);
            }
        }
        a = e;
    }
    out->oddcut = ncut;
    uint32_t n = t;
    if (ncut == 0) {
        memcpy(Ko, Kb, (size_t)t * sizeof(glimdd_xmask_t));
    } else {
        glimdd_xmask_t *const cv = xstab_masks(t), *const xs = xstab_masks(t);
        const uint32_t nc = glimdd_gf2_nullspace(ncut, cut, t, cv);
        for (uint32_t r = 0; r < nc; r++)
            for (uint32_t i = 0; i < t; i++)
                if (glimdd_xmask_has(&cv[r], i)) xs[r] = glimdd_xmask_xor(&xs[r], &Kb[i]);
        n = xstab_rref_of(nc, xs, Ko);
        assert(n == nc);
    }
    glimdd_scratch_close(f);
    return n;
}

/*
 * NX3 and NX4, thm:kprime and cor:kp-stab (i), (ii), into out (zeroed first): K with its reduced echelon basis
 * (1); ker f_2 (2) and ker f_o (3) where they apply, each K otherwise; K' their intersection (4); and on K''s
 * basis the parity of the phase digit of Delta, whose being odd somewhere is Z_C = <w_2q>. nr0 is left to the
 * caller (xstab_r0).
 */
static void
xstab_kprime(uint32_t var, const glimdd_xdata_t *S0, const glimdd_xdata_t *S1, glimdd_kprime_out_t *out)
{
    const uint32_t lv = var + 1, T = glimdd_level_T(lv);
    assert(S0->level == lv && S1->level == lv);
    memset(out, 0, sizeof(*out));
    const glimdd_frame_t f = glimdd_scratch_open();

    /* (1) K by Zassenhaus over GF(2); over each basis vector an element of S0 and one of S1' (F2). */
    const uint32_t room = S0->t < S1->t ? S0->t : S1->t;
    glimdd_xmask_t *const Kb = xstab_masks(room);
    const uint32_t t = glimdd_gf2_intersect(S0->t, S0->R, S1->t, S1->R, Kb);
    glimdd_xel_t *const u = xstab_elems(t, lv), *const s = xstab_elems(t, lv);
    for (uint32_t i = 0; i < t; i++) {
        glimdd_xdata_rep(S0, &Kb[i], &u[i]);
        glimdd_xdata_rep(S1, &Kb[i], &s[i]);
    }
    out->t = t;
    if (t > 0) memcpy(out->K, Kb, (size_t)t * sizeof(glimdd_xmask_t));

    /* (2) and (3); either one left out leaves K in its place. */
    glimdd_xmask_t *const K2 = xstab_masks(t), *const Ko = xstab_masks(t);
    uint32_t t2 = t, to = t;
    if (t > 0) {
        memcpy(K2, Kb, (size_t)t * sizeof(glimdd_xmask_t));
        memcpy(Ko, Kb, (size_t)t * sizeof(glimdd_xmask_t));
    }
    if (glimdd_xsession.alpha >= 1 && T > 0 && t > 0) t2 = xstab_two_part(lv, S0, S1, t, Kb, u, s, out, K2);
    if (glimdd_xsession.o > 1 && T > 0 && t > 0) to = xstab_odd_part(lv, S0, S1, t, Kb, u, s, out, Ko);

    /* (4) K' = ker f_2 cap ker f_o, then cor:kp-stab (i), (ii) on its basis. */
    out->tp = glimdd_gf2_intersect(t2, K2, to, Ko, out->Kp);
    glimdd_xel_t a0 = xel_alloc(lv), a1 = xel_alloc(lv), D = xel_alloc(lv);
    for (uint32_t i = 0; i < out->tp; i++) {
        glimdd_xdata_rep(S0, &out->Kp[i], &a0);
        glimdd_xdata_rep(S1, &out->Kp[i], &a1);
        xstab_quot(&a1, &a0, &D);
        out->parity[i] = D.p & 1;
        out->zc2q = out->zc2q || out->parity[i] != 0;
    }
    glimdd_scratch_close(f);
}

/*
 * NX4: R(v) cap {x_var = 0}, the kernel of the parity on K', in reduced echelon form into R0 (room kp->tp):
 * with e the first basis vector of odd parity, the even ones as they are and r + e for each other odd one.
 * Returns its dimension.
 */
static uint32_t
xstab_r0(const glimdd_kprime_out_t *kp, glimdd_xmask_t *R0)
{
    uint32_t e = kp->tp;
    for (uint32_t i = 0; i < kp->tp && e == kp->tp; i++)
        if (kp->parity[i]) e = i;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xmask_t *const v = xstab_masks(kp->tp);
    uint32_t n = 0;
    for (uint32_t i = 0; i < kp->tp; i++) {
        if (i == e) continue;
        v[n++] = kp->parity[i] ? glimdd_xmask_xor(&kp->Kp[i], &kp->Kp[e]) : kp->Kp[i];
    }
    const uint32_t r = xstab_rref_of(n, v, R0);
    assert(r == n);
    glimdd_scratch_close(f);
    return r;
}

/*
 * NX5, cor:kp-stab (iii) and (iv): the data V at var, in the caller's frame, of the part of Stab(v) without X on
 * the node's qubit. (iii) L(v): of one Howell form of the rows (top(g) | g | 0) for the rows g of L(S0) and
 * (-top(g) | 0 | g) for those of L(S1'), the rows that are 0 on the first T lanes are the pairs (l0, l1) with
 * equal top digits; xel_node_row turns each into the row of the node with l0 below and l1 - l0 controlled by
 * var, and one more Howell form makes
 * L(v). (iv) over each of the nr0 basis vectors r of R0: u_r of S0 and s_r of S1' by F2 and D = s_r u_r^-1; one
 * solver over the top digits of L(S0)'s rows and the negated top digits of L(S1')'s finds l0, l1 with
 * top(l0) - top(l1) = top(D); then u = l0 u_r and gt = l1 D l0^-1, which lies in D_{k-1}, give the element
 * ctl_var(gt) (I (x) u) of Stab(v) over r, and glimdd_fibre_min modulo L(v) the least one. A solve cannot fail
 * for r in R0; if it does, the run stops with a message in every build. R is R0 itself.
 */
static void
xstab_xzero(uint32_t var, const glimdd_xdata_t *S0, const glimdd_xdata_t *S1, uint32_t nr0, const glimdd_xmask_t *R0,
            glimdd_xdata_t *V)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t lv = var + 1, T = glimdd_level_T(lv), nc = glimdd_level_M(lv) + 1, Mp = glimdd_level_M(var);
    const uint32_t n0 = S0->L.nrows, n1 = S1->L.nrows, ns = n0 + n1, w = T + 2 * nc;
    V->level = var;
    V->L = glimdd_mat_alloc(w + Mp + 1, Mp + 1);    /* at most w pairs, and glimdd_howell's completions */
    V->t = nr0;
    V->R = xstab_masks(nr0);
    if (nr0 > 0) memcpy(V->R, R0, (size_t)nr0 * sizeof(glimdd_xmask_t));
    V->th = xstab_elems(nr0, var);
    const glimdd_frame_t f = glimdd_scratch_open();

    /* (iii) */
    glimdd_mat_t H = glimdd_mat_alloc(ns + w, w);
    for (uint32_t i = 0; i < n0; i++) {
        const glimdd_dig_t *const g = glimdd_mat_row(&S0->L, i);
        glimdd_dig_t *const row = glimdd_mat_row(&H, H.nrows++);
        memcpy(row, g, (size_t)T * sizeof(glimdd_dig_t));
        memcpy(row + T, g, (size_t)nc * sizeof(glimdd_dig_t));
    }
    for (uint32_t j = 0; j < n1; j++) {
        const glimdd_dig_t *const g = glimdd_mat_row(&S1->L, j);
        glimdd_dig_t *const row = glimdd_mat_row(&H, H.nrows++);
        for (uint32_t a = 0; a < T; a++) row[a] = (glimdd_dig_t)zn_neg(Z, zn_red(Z, g[a]));
        memcpy(row + T + nc, g, (size_t)nc * sizeof(glimdd_dig_t));
    }
    glimdd_howell(Z, &H);
    glimdd_dig_t *const dl = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)nc * sizeof(glimdd_dig_t));
    for (uint32_t r = 0; r < H.nrows; r++) {
        if (H.piv[r] < T) continue;
        const glimdd_dig_t *const l0 = glimdd_mat_row(&H, r) + T, *const l1 = l0 + nc;
        for (uint32_t c = 0; c < nc; c++) dl[c] = (glimdd_dig_t)zn_sub(Z, l1[c], l0[c]);
        for (uint32_t a = 0; a < T; a++) assert(dl[a] == 0);
        xel_node_row(Z, var, l0, dl, glimdd_mat_row(&V->L, V->L.nrows++));
    }
    glimdd_howell(Z, &V->L);

    /* (iv) */
    if (nr0 > 0) {
        const bool solver = T > 0 && ns > 0;
        glimdd_mat_t Sv = glimdd_mat_alloc(1, 1);
        if (solver) {
            glimdd_mat_t G = glimdd_mat_alloc(ns, T);
            xstab_top_rows(&S0->L, T, &G);
            for (uint32_t j = 0; j < n1; j++) {
                glimdd_dig_t *const row = glimdd_mat_row(&G, G.nrows++);
                const glimdd_dig_t *const g = glimdd_mat_row(&S1->L, j);
                for (uint32_t a = 0; a < T; a++) row[a] = (glimdd_dig_t)zn_neg(Z, zn_red(Z, g[a]));
            }
            Sv = glimdd_mat_alloc(ns + T + ns, T + ns);
            glimdd_hsolver(Z, &G, ns, &Sv);
        }
        glimdd_dig_t *const wv = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)(ns + 1) * sizeof(glimdd_dig_t));
        glimdd_dig_t *const l0 = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)nc * sizeof(glimdd_dig_t));
        glimdd_dig_t *const l1 = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)nc * sizeof(glimdd_dig_t));
        glimdd_xel_t ur = xel_alloc(lv), sr = xel_alloc(lv), D = xel_alloc(lv), e0 = xel_alloc(lv), e1 = xel_alloc(lv);
        glimdd_xel_t e0i = xel_alloc(lv), uu = xel_alloc(lv), gt = xel_alloc(lv), ctl = xel_alloc(var), ten = xel_alloc(var);
        for (uint32_t k = 0; k < nr0; k++) {
            glimdd_xdata_rep(S0, &R0[k], &ur);
            glimdd_xdata_rep(S1, &R0[k], &sr);
            xstab_quot(&sr, &ur, &D);
            memset(l0, 0, (size_t)nc * sizeof(glimdd_dig_t));
            memset(l1, 0, (size_t)nc * sizeof(glimdd_dig_t));
            bool ok = true;
            if (solver) {
                memset(wv, 0, (size_t)(ns + 1) * sizeof(glimdd_dig_t));
                ok = glimdd_hsolve(Z, &Sv, ns, xel_ptop(&D), wv);
                for (uint32_t i = 0; ok && i < ns; i++) {
                    if (wv[i] == 0) continue;
                    const glimdd_dig_t *const g = i < n0 ? glimdd_mat_row(&S0->L, i) : glimdd_mat_row(&S1->L, i - n0);
                    glimdd_dig_t *const l = i < n0 ? l0 : l1;
                    for (uint32_t c = 0; c < nc; c++) l[c] = (glimdd_dig_t)zn_add(Z, l[c], zn_mul(Z, wv[i], zn_red(Z, g[c])));
                }
            } else {
                for (uint32_t a = 0; a < T; a++) ok = ok && D.d[a] == 0;
            }
            if (!ok) {
                fprintf(stderr, "sylvan: glimdd: no diagonal stabilisers cancel the top digits over a basis vector of R(v)"
                                " at level %u\n", var);
                exit(1);
            }
            xel_row_elem(Z, l0, &e0);
            xel_row_elem(Z, l1, &e1);
            xel_mul(Z, &uu, &e0, &ur);
            xel_inv(Z, &e0i, &e0);
            xel_mul(Z, &gt, &e1, &D);
            xel_mul(Z, &gt, &gt, &e0i);
            assert(xel_in_Dk1(&gt));
            xel_ctl(&ctl, &gt);
            xel_tensor(&ten, &uu);
            xel_mul(Z, &V->th[k], &ctl, &ten);
            glimdd_fibre_min(Z, &V->L, &V->th[k]);
            assert(glimdd_xmask_cmp(&V->th[k].x, &R0[k]) == 0);
        }
    }
    glimdd_scratch_close(f);
}

/* NX2: S becomes the data of Stab(L1 w) from those of Stab(w), conjugated by L1 with its scalar dropped (it cancels). */
static void
xstab_conj_label(glimdd_xdata_t *S, LIMDD_LIM L1)
{
    EVBDD_WGT lambda = EVBDD_ZERO;
    const glimdd_xel_t E = xel_from_lim(L1, S->level, &lambda);
    (void)lambda;
    glimdd_xdata_conj(S, &E);
}

/* A copy of S's data in the innermost open frame, rows, basis and elements alike. */
static glimdd_xdata_t
xstab_data_copy(const glimdd_xdata_t *S)
{
    glimdd_xdata_t C;
    C.level = S->level;
    C.L = glimdd_mat_alloc(S->L.nrows > 0 ? S->L.nrows : 1, S->L.ncols);
    for (uint32_t i = 0; i < S->L.nrows; i++) {
        memcpy(glimdd_mat_row(&C.L, i), glimdd_mat_row(&S->L, i), (size_t)S->L.ncols * sizeof(glimdd_dig_t));
        C.L.piv[i] = S->L.piv[i];
    }
    C.L.nrows = S->L.nrows;
    C.t = S->t;
    C.R = xstab_masks(S->t);
    C.th = xstab_elems(S->t, S->level);
    for (uint32_t i = 0; i < S->t; i++) {
        C.R[i] = S->R[i];
        xel_copy(&C.th[i], &S->th[i]);
    }
    return C;
}

/*
 * The test entries' common part, NX3 to NX5 on S0 and S1' at var: out gets K' and the rest (NX3, NX4) and nr0;
 * NX5's data are computed too, so that every test of K' runs the solves and the asserts of cor:kp-stab (iii),
 * (iv), and then dropped: NodeStab returns them in its store (glimdd_node_stab_x), which part XS5 compares.
 */
static void
xstab_kprime_run(uint32_t var, const glimdd_xdata_t *S0, const glimdd_xdata_t *S1, glimdd_kprime_out_t *out)
{
    xstab_kprime(var, S0, S1, out);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xmask_t *const R0 = xstab_masks(out->tp);
    out->nr0 = xstab_r0(out, R0);
    glimdd_xdata_t V;
    xstab_xzero(var, S0, S1, out->nr0, R0, &V);
    assert(V.t == out->nr0 && V.level == var);
    glimdd_scratch_close(f);
}

void
glimdd_kprime_test(uint32_t var, uint64_t s0, uint64_t s1, LIMDD_LIM L1, glimdd_kprime_out_t *out)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    /* NX1: the second store loaded on its own, even when the handles are equal, as NX2 changes it. */
    const glimdd_xdata_t S0 = glimdd_xdata_load(s0, var + 1);
    glimdd_xdata_t S1 = glimdd_xdata_load(s1, var + 1);
    xstab_conj_label(&S1, L1);
    xstab_kprime_run(var, &S0, &S1, out);
    glimdd_scratch_close(f);
}

void
glimdd_kprime_data_test(uint32_t var, const glimdd_xdata_t *S0, const glimdd_xdata_t *S1, LIMDD_LIM L1,
                        glimdd_kprime_out_t *out)
{
    assert(S0->level == var + 1 && S1->level == var + 1);
    const glimdd_frame_t f = glimdd_scratch_open();
    /* NX2 works in place, and the data are the caller's. */
    glimdd_xdata_t C = xstab_data_copy(S1);
    xstab_conj_label(&C, L1);
    xstab_kprime_run(var, S0, &C, out);
    glimdd_scratch_close(f);
}

/* --- NodeStab: step U5 ------------------------------------------------------------------------------ */

/*
 * The part of NX6 that needs a phase digit: w = w_2q^p for the label U's weight or for the high label's scalar. A
 * weight that is no such power cannot occur where the two runs of R4X agree (prop:xone); if it does, the run stops
 * with a message in every build rather than store an element with a wrong scalar.
 *
 * On floats the two runs agree to the band of glimdd_wgt_cmp, after merges of their own, so the scalar itself may lie
 * past the band of glimdd_wgt_phase_digit, by less than a band. Twice the band is taken there.
 */
static uint32_t
xstab_phase_digit(EVBDD_WGT w, uint32_t var, const char *what)
{
    const uint32_t P = 2 * glimdd_session.q;
    uint32_t p = 0;
    if (glimdd_wgt_phase_digit(w, P, &p)) return p;
    if (!glimdd_session.exact) {
        const complex_t c = weight_as_complex(w);
        const double tau = 6.283185307179586476925286766559, band = 2.0 * limdd_lim_float_tol();
        const double t = atan2((double)c.i, (double)c.r) * (double)P / tau, j = floor(t + 0.5);
        if (fabs(hypot((double)c.r, (double)c.i) - 1.0) <= band && fabs(t - j) <= band * fmax(1.0, (double)P / tau)) {
            const int64_t r = (int64_t)j % (int64_t)P;
            return (uint32_t)(r < 0 ? r + (int64_t)P : r);
        }
    }
    fprintf(stderr, "sylvan: glimdd: NodeStab at level %u: %s is no power of w_2q, though the two runs of R4X agree\n", var,
            what);
    exit(1);
}

/*
 * NX6, prop:xone and cor:r4x-xone, for v = |0>|w> + |1> L1 |w> at var, both edges to one target w: v has an element
 * whose X-part holds var iff the untwisted class of L1 and that of its inverse, both against (S0, S0), have one least
 * element. The undos of the two runs give it. With Lu = Lw the least element of both,
 *     v  = Uu (|0>|w> + |1> Lu |w>)   and   |0>|w> + |1> L1^-1 |w> = Uw (|0>|w> + |1> Lw |w>),
 * so v = Uu Uw^-1 (I (x) L1^-1) X_var v, as X_var (I (x) L1) takes |0>|w> + |1> L1^-1 |w> to v. With L1 = lambda E, E
 * its group part, the element is e = Uu Uw^-1 X_var (I (x) E^-1) times lambda^-1; its scalar lambda^-1 w_2q^e.p must
 * then be a power of w_2q, so g1.p = e.p - p(lambda). The undos are labels with a scalar w_2q^p of their own, which
 * the element takes as its phase digit. g1 is then reduced at the pivots of R0, in R0's order, by the fibre elements
 * over them, which leaves its X-part with no bit at a pivot of R0 (R0 is reduced echelon and has no bit at var), and
 * last taken to the least of its fibre modulo L(v). Returns false, g1 untouched, if the two least elements differ.
 */
static bool
xstab_xone(uint32_t var, LIMDD_LIM L1, LIMDD_LIM Lu, LIMDD_LIM Uu, LIMDD_LIM Lw, LIMDD_LIM Uw, const glimdd_xdata_t *V,
           glimdd_xel_t *g1)
{
    if (glimdd_lim_cmp(Lu, Lw) != 0) return false;
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t lv = var + 1, q2 = 2 * glimdd_session.q;
    const glimdd_frame_t f = glimdd_scratch_open();
    EVBDD_WGT wu = EVBDD_ZERO, ww = EVBDD_ZERO, lam = EVBDD_ZERO;
    glimdd_xel_t eu = xel_from_lim(Uu, var, &wu), ew = xel_from_lim(Uw, var, &ww);
    eu.p = xstab_phase_digit(wu, var, "the scalar of the first run's undo");
    ew.p = xstab_phase_digit(ww, var, "the scalar of the second run's undo");
    const glimdd_xel_t E = xel_from_lim(L1, lv, &lam);
    const uint32_t pl = xstab_phase_digit(lam, var, "the scalar of the high label");
    glimdd_xel_t t1 = xel_alloc(var), t2 = xel_alloc(var), Ei = xel_alloc(lv), xv = xel_alloc(var);
    xel_inv(Z, &t1, &ew);
    xel_mul(Z, g1, &eu, &t1);                       /* Uu Uw^-1 */
    glimdd_xmask_flip(&xv.x, var);
    xel_mul(Z, g1, g1, &xv);                        /* ... X_var */
    xel_inv(Z, &Ei, &E);
    xel_tensor(&t2, &Ei);
    xel_mul(Z, g1, g1, &t2);                        /* ... (I (x) E^-1) */
    g1->p = (g1->p + q2 - pl) % q2;
    assert(glimdd_xmask_lead(&g1->x) == var);
    for (uint32_t i = 0; i < V->t; i++)
        if (glimdd_xmask_has(&g1->x, glimdd_xmask_lead(&V->R[i]))) xel_mul(Z, g1, g1, &V->th[i]);
    glimdd_fibre_min(Z, &V->L, g1);
#ifndef NDEBUG
    assert(glimdd_xmask_lead(&g1->x) == var);
    for (uint32_t i = 0; i < V->t; i++) assert(!glimdd_xmask_has(&g1->x, glimdd_xmask_lead(&V->R[i])));
#endif
    glimdd_scratch_close(f);
    return true;
}

/*
 * NodeStab (design 2.2; the note's rem:nodestab, prop:nodestab), for a node at var with two live edges, s0 and s1 the
 * stores of its targets read at var + 1, L1 its high label and same whether both edges have one target (then s0 = s1).
 * NX6's two runs of R4X come first, each in a frame of its own, so that this function's frame opens after every call
 * that may open one of its own has returned; the runs hit the MINCOSET cache where MakeEdge made them on the same label.
 * Then NX1 to NX5 as the test entries run them, and NX6 and NX7 on their result: the data V of the part of Stab(v)
 * without X on qubit var, and, where it exists, the element g1 put first, as its X-part leads at var.
 */
uint64_t
glimdd_node_stab_x(uint32_t var, uint64_t s0, uint64_t s1, LIMDD_LIM L1, bool same)
{
    assert(glimdd_session.x && (!same || s0 == s1) && !limdd_lim_is_zero(L1));
    const uint32_t lv = var + 1;
    LIMDD_LIM Lu = LIMDD_LIM_ZERO, Lw = LIMDD_LIM_ZERO, Uu = LIMDD_LIM_IDENTITY, Uw = LIMDD_LIM_IDENTITY;
    if (same) {
        Lu = glimdd_min_coset_x(var, L1, s0, s0, LIMDD_COSET_NODE, &Uu);
        Lw = glimdd_min_coset_x(var, glimdd_lim_inverse(L1), s0, s0, LIMDD_COSET_NODE, &Uw);
    }
    const glimdd_frame_t f = glimdd_scratch_open();
    /* NX1: each store loaded on its own, also when the handles are equal, as NX2 changes the second. */
    const glimdd_xdata_t S0 = glimdd_xdata_load(s0, lv);
    glimdd_xdata_t S1 = glimdd_xdata_load(s1, lv);
    /* NX2 to NX5. The output of K' is some kilobytes, so it lives in this frame and not on the worker's stack. */
    xstab_conj_label(&S1, L1);
    glimdd_kprime_out_t *const kp = (glimdd_kprime_out_t *)glimdd_scratch_alloc(sizeof(glimdd_kprime_out_t));
    xstab_kprime(var, &S0, &S1, kp);
    glimdd_xmask_t *const R0 = xstab_masks(kp->tp);
    const uint32_t nr0 = xstab_r0(kp, R0);
    glimdd_xdata_t V;
    xstab_xzero(var, &S0, &S1, nr0, R0, &V);
    /* NX6 */
    glimdd_xel_t g1 = xel_alloc(var);
    const bool x1 = same && xstab_xone(var, L1, Lu, Uu, Lw, Uw, &V, &g1);
    glimdd_xdata_t S = V;
    if (x1) {
        S.t = V.t + 1;
        S.R = xstab_masks(S.t);
        S.th = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)S.t * sizeof(glimdd_xel_t));
        S.R[0] = g1.x;
        S.th[0] = g1;
        for (uint32_t i = 0; i < V.t; i++) {
            S.R[i + 1] = V.R[i];
            S.th[i + 1] = V.th[i];
        }
    }
    /* NX7: through glimdd_xdata_intern, which counts the store as written (D165). */
    const uint64_t res = glimdd_xdata_intern(&S);
    glimdd_scratch_close(f);
    GLIMDD_XCOUNT(nodestab_x);
    if (x1) GLIMDD_XCOUNT(nodestab_x1);
    return res;
}

/* --- Trivial bits with rho: step U5 ------------------------------------------------------------------ */

/*
 * rho of a target (design 2.7): bit k + 1 of a node's flag word, as M1's accessor gives it, and true for the leaf,
 * whose word may not be read. Not glimdd_tbit(t, k + 1), which answers true for every bit past k.
 */
static inline bool
xstab_rho(LIMDD_TARG t)
{
    if (t == LIMDD_TERMINAL) return true;
    return ((limdd_node_flags(t) >> (glimdd_session.k + 1)) & 1u) != 0;
}

/*
 * rho_read of a live edge out of a node at var (design 2.7): its target at level var + 1, so that the edge skips no
 * level, with rho. A lift over a skipped level holds X on that level (lem:tlift), so an edge that skips one never
 * gives rho, an edge to the leaf included: the leaf counts only at var = n - 1.
 */
static inline bool
xstab_rho_read(uint32_t var, LIMDD e)
{
    const LIMDD_TARG t = limdd_target(e);
    return limdd_level(t) == var + 1 && xstab_rho(t);
}

/*
 * TBX4's guard and integer test (design 2.7) on the high label L1 of a node at var whose two edges have one target.
 * The guard comes first and reads no more than one bucket: level var + 1 must have top sets, and the label's top
 * qubit (glimdd_lim_summary) must be var + 1 or below, so that the label lies inside that level, which the decode
 * needs. Then some top set a must have chi_a(x(L1)) = +1 and 2 d_a != 0 in Z_q: then L1^2 has a top digit, so it is
 * not in D_{k-1}. The decode runs in a frame of this function's own, closed before it returns, as TBX runs inside M1's
 * makenode, where no frame of milestone M4's need be open.
 */
static bool
xstab_tbx4_label(uint32_t var, LIMDD_LIM L1)
{
    const uint32_t lv = var + 1, T = glimdd_level_T(lv);
    if (T == 0) return false;
    uint32_t top = 0, nnz = 0;
    bool has_x = false, has_low = false;
    glimdd_lim_summary(L1, &top, &has_x, &has_low, &nnz);
    if (top < lv) return false;
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const glimdd_frame_t f = glimdd_scratch_open();
    EVBDD_WGT lam = EVBDD_ZERO;
    const glimdd_xel_t e = xel_from_lim(L1, lv, &lam);
    bool fire = false;
    for (uint32_t a = 0; a < T && !fire; a++) fire = xel_chibit(lv, a, &e.x) == 0 && zn_add(Z, e.d[a], e.d[a]) != 0;
    glimdd_scratch_close(f);
    return fire;
}

/*
 * TBX (design 2.7): the flag word of a node (var, low, high) with X. Its KT bits are milestone M3's rule (TB1 to TB3,
 * the note's lem:trule and lem:tlift), unchanged: all at q = 1, none for q >= 2 with a zero edge, else the rule on the
 * children's bits; and bit k + 1, rho known, comes from the note's cor:trivX:
 *   TBX2, one zero edge: rho_read of the live edge, as R(v) = R(w) there (lem:dead); two zero edges: not known.
 *   TBX3, two targets: rho_read of either edge (cor:trivX (a)).
 *   TBX4, one target t: KT_0(t) and rho_read of the edges, which together say Stab(t) = {I}, and the integer half of
 *   cor:trivX (b) on the high label, behind its guard.
 * A sound rule, not the exact bits: a clear bit means not known.
 */
uint32_t
glimdd_tflags_x(uint32_t var, LIMDD low, LIMDD high)
{
    const uint32_t k = glimdd_session.k;
    const uint32_t kt_all = (UINT32_C(1) << (k + 1)) - 1, rho = UINT32_C(1) << (k + 1);
    const bool q1 = glimdd_session.q == 1, zl = limdd_edge_is_zero(low), zh = limdd_edge_is_zero(high);
    /* TBX1: at q = 1 the group D_k holds I alone, so every KT_i holds; rho comes from the rules below. */
    uint32_t f = q1 ? kt_all : 0;
    if (zl && zh) return f;
    if (zl || zh) return f | (xstab_rho_read(var, zl ? high : low) ? rho : 0);
    const LIMDD_TARG t0 = limdd_target(low), t1 = limdd_target(high);
    for (uint32_t i = 0; !q1 && i <= k; i++)
        if ((glimdd_tbit(t0, i) && glimdd_tbit(t1, i + 1)) || (glimdd_tbit(t1, i) && glimdd_tbit(t0, i + 1))) f |= UINT32_C(1) << i;
    if (t0 != t1) return f | (xstab_rho_read(var, low) || xstab_rho_read(var, high) ? rho : 0);
    if (glimdd_tbit(t0, 0) && xstab_rho_read(var, low) && xstab_tbx4_label(var, limdd_label(high))) f |= rho;
    return f;
}

bool
glimdd_trivially_trivial_x(uint32_t var, LIMDD lo, LIMDD hi)
{
    /* KT_0 and rho, the one bit M1's makenode keeps for a group with X (qsylvan_limdd_group.h). */
    const uint32_t f = glimdd_tflags_x(var, lo, hi);
    return (f & 1u) != 0 && ((f >> (glimdd_session.k + 1)) & 1u) != 0;
}

/* --- The entries: step U5 ------------------------------------------------------------------------------ */

uint64_t
glimdd_stab_of_node_x(uint32_t var, LIMDD lo, LIMDD hi, uint64_t s0, uint64_t s1)
{
    /* KT_0 and rho of the node, as trivially_trivial gives them; else ST4X with a zero edge, or NodeStab. */
    if (glimdd_trivially_trivial_x(var, lo, hi)) return GLIMDD_STAB_TRIVIAL;
    const bool zl = limdd_edge_is_zero(lo), zh = limdd_edge_is_zero(hi);
    assert(!zl || !zh);
    if (zh) return glimdd_stab_dead_x(var, s0, false);
    if (zl) return glimdd_stab_dead_x(var, s1, true);
    return glimdd_node_stab_x(var, s0, s1, limdd_label(hi), limdd_target(lo) == limdd_target(hi));
}

uint64_t
glimdd_stab_extend_x(uint64_t s, uint32_t from, uint32_t to)
{
    assert(from <= to);
    /* ST2X one level at a time, from to - 1 down to from; the trivial group lifts too (lem:tlift). */
    for (uint32_t l = to; l > from;) s = glimdd_stab_lift1_x(s, --l);
    return s;
}
