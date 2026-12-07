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
 * R4X, qsylvan_glimdd_r4x.h, as step U4 of milestone M4 (design_m4.md 8) lands it: min_coset NODE with X in the
 * group (design 1.2, MX0 to MX9; the note's sec:r4x), its body on store data, and the chain of cor:r4x-kprime
 * without moves for the tests. The EDGE mode of the entry came with MakeEdge at step U6: it is milestone M3's SN3,
 * reached through glimdd_min_coset_diag (design 0.2, 1.5).
 *
 * The file keeps no state. What NODE finds for its arguments goes into Sylvan's operation cache under
 * CACHE_GLIMDD_MINCOSET, with the key milestone M3 uses for its own R4 at a node (design 1.7) and M3's marks of the
 * hand-off (qsylvan_glimdd_canon.h). No function here makes a Lace call, and each opens at most one scratch frame
 * of its own (design 6).
 *
 * THE CLASS. For a node at var with children w0, w1 read at lv = var + 1 and high label b = lambda bhat, the untwisted
 * class is C = D_{k-1} S0 b S1 (prop:class), S_i = Stab(w_i). R4X finds its least element by the note's order:
 * first the X-part (lem:r4x-orbit (i)), then the top digits, one top set at a time in order (15) (lem:r4x-chain,
 * lem:r4x-step), then the lower digits, which D_{k-1} sets to 0, and last the scalar (lem:r4x-scalar). It works on an
 * exact element g of C's group part with the witness g = f s0 bhat s1, f in D_{k-1}, s_i in S_i; lambda enters only
 * the last step. A pair (a, b) of S0 x S1 (times D_{k-1} on the left) with x(a) = x(b) moves g to a g b^-1, and the
 * witness along with it: s0 becomes a s0, s1 becomes s1 b^-1, and f becomes a f a^-1, which only matters once f is
 * not I. Such pairs are of two kinds: the translations, built from the rows of L(S0) and L(S1), which move the top
 * digits by a vector; and the lifts, one pair over each basis vector of the part of K = R(S0) cap R(S1) that the
 * top sets done so far leave, which act on a top digit by a sign and a shift. By lem:r4x-orbit (iii) the top digit
 * of the set at column j of a g b^-1 is chi_j(x(a)) g_j + a_j - chi_j(x*) b_j, x* the X-part of g; the code reads
 * the digits that way and checks it against the product in a Debug build.
 */

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_gf2.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_r4x.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "sylvan_edge_weights.h"

/* M4 makes cells only through M1's makenode and M2's interning routines, as M3 (design_m3.md 7.4). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/*
 * A move that lem:r4x-step promises is not there: the half step without a lift that gives it, or a shift without a
 * translation that reaches it. On store data that hold stabiliser groups this cannot happen; on data that do not, R4X
 * stops the run with a message in every build rather than move by an element it does not have.
 */
static SYLVAN_NORETURN void
r4x_broken(uint32_t lv, uint32_t j, const char *what)
{
    fprintf(stderr, "sylvan: glimdd: R4X at level %u, top set %u: %s; the data are no stabiliser groups\n", lv, j, what);
    exit(1);
}

/* The key word of CACHE_GLIMDD_MINCOSET that holds the level and the mode, as milestone M3's canon.c writes it. */
static inline uint64_t
r4x_key(uint32_t level, limdd_coset_mode_t mode)
{
    return (uint64_t)level << 1 | (uint64_t)mode;
}

/* --- The run ----------------------------------------------------------------------------------- */

/*
 * One run of R4X, or of the chain without moves (move false), at lv. Everything lives in the frame its caller
 * opened. A pool row has W = T + 2 (M + 1) lanes over Z_q: [v | A | B], the pair (A, B) of diagonal elements as rows
 * [d ..., c] and v the shift it gives the top digits, v = t(A) - chi(x*) t(B). Rows combine lane by lane.
 */
typedef struct {
    const glimdd_zn_t *Z;
    uint32_t lv, T, M, W, q;
    bool move;
    glimdd_xel_t f, s0, s1, g;      /* the witness, g = f s0 bhat s1 */
    bool fset;                      /* f is not I */
    uint32_t nl, cap;               /* the lifts (la[i], lb[i]), over the X-part la[i].x = lb[i].x */
    glimdd_xel_t *la, *lb;
    glimdd_xel_t *pa, *pb;          /* B+ of the current top set */
    glimdd_xel_t ma, mb;            /* the lift of rho_- */
    uint32_t np;                    /* pool rows */
    glimdd_dig_t *pool, *piv, *lanes;
    bool k0;                        /* the k0 algebra: the pool is read through idx, with each row's lead kept */
    uint32_t *idx;                  /* under k0, the pool's rows in order: slots of pool */
    uint32_t *lead;                 /* under k0, per slot: its first nonzero top column, T if none */
    uint32_t *kap;                  /* kappa on B+ */
    glimdd_xel_t ta, tb, t1, t2;    /* room for a move and for inverses */
    glimdd_xel_t d1, d2;            /* room for the Debug checks */
} r4x_run_t;

/* The first nonzero top column of a pool row from column a on, of T; T if there is none. */
static inline uint32_t
r4x_lead(const glimdd_dig_t *row, uint32_t a, uint32_t T)
{
    while (a < T && row[a] == 0) a++;
    return a;
}

/* n elements at lv, in the innermost open frame (one at least). */
static glimdd_xel_t *
r4x_elems(uint32_t n, uint32_t lv)
{
    const uint32_t c = n > 0 ? n : 1;
    glimdd_xel_t *const e = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)c * sizeof(glimdd_xel_t));
    for (uint32_t i = 0; i < c; i++) e[i] = xel_alloc(lv);
    return e;
}

/* The product of the elements th[i] for the bits i of c, in ascending order, into out. */
static void
r4x_prod_bits(const glimdd_zn_t *Z, const glimdd_xel_t *th, uint32_t n, const glimdd_xmask_t *c, glimdd_xel_t *out)
{
    xel_set_identity(out);
    for (uint32_t i = 0; i < n; i++)
        if (glimdd_xmask_has(c, i)) xel_mul(Z, out, out, &th[i]);
}

/* out = a h b^-1, with tmp as room; out is neither a nor b. */
static void
r4x_act(const glimdd_zn_t *Z, const glimdd_xel_t *a, const glimdd_xel_t *b, const glimdd_xel_t *h, glimdd_xel_t *out,
        glimdd_xel_t *tmp)
{
    xel_inv(Z, tmp, b);
    xel_mul(Z, out, a, h);
    xel_mul(Z, out, out, tmp);
}

/* chi_j(x) v in Z_q: v, or -v where the set at column j meets x in an odd number of qubits. */
static inline uint32_t
r4x_sign(const r4x_run_t *R, uint32_t j, const glimdd_xmask_t *x, uint32_t v)
{
    return xel_chibit(R->lv, j, x) ? zn_neg(R->Z, v) : v;
}

/* The top digit at column j of a g b^-1, for a pair (a, b) over one X-part: lem:r4x-orbit (iii). */
static uint32_t
r4x_coord(r4x_run_t *R, const glimdd_xel_t *a, const glimdd_xel_t *b, uint32_t j)
{
    const glimdd_zn_t *const Z = R->Z;
    assert(glimdd_xmask_cmp(&a->x, &b->x) == 0);
    const uint32_t v = zn_sub(Z, zn_add(Z, r4x_sign(R, j, &a->x, R->g.d[j]), a->d[j]), r4x_sign(R, j, &R->g.x, b->d[j]));
#ifndef NDEBUG
    r4x_act(Z, a, b, &R->g, &R->d1, &R->d2);
    assert(R->d1.d[j] == v && glimdd_xmask_cmp(&R->d1.x, &R->g.x) == 0);
#endif
    return v;
}

/*
 * Moves the point by the pair (a, b): the point is multiplied by a on the left and by the inverse of b on the right,
 * s0 by a on the left, s1 by the inverse of b on the right, and f, once it is not I, conjugated by a.
 */
static void
r4x_apply(r4x_run_t *R, const glimdd_xel_t *a, const glimdd_xel_t *b)
{
    const glimdd_zn_t *const Z = R->Z;
    assert(glimdd_xmask_cmp(&a->x, &b->x) == 0);
    xel_inv(Z, &R->t1, b);
    xel_mul(Z, &R->g, a, &R->g);
    xel_mul(Z, &R->g, &R->g, &R->t1);
    xel_mul(Z, &R->s0, a, &R->s0);
    xel_mul(Z, &R->s1, &R->s1, &R->t1);
    if (R->fset) {
        xel_inv(Z, &R->t2, a);
        xel_mul(Z, &R->f, a, &R->f);
        xel_mul(Z, &R->f, &R->f, &R->t2);
    }
}

/* (ta, tb) = the pair of c times the pivot row, its A and B parts: the translation c P of lem:r4x-step (iv). */
static void
r4x_piv_pair(r4x_run_t *R, uint32_t c)
{
    memcpy(R->lanes, R->piv, (size_t)R->W * sizeof(glimdd_dig_t));
    zn_scale(R->Z, R->lanes, c, R->W);
    xel_row_elem(R->Z, R->lanes + R->T, &R->ta);
    xel_row_elem(R->Z, R->lanes + R->T + R->M + 1, &R->tb);
}

/* MX5: the digits of arity at most k set to 0 by f' = D(-low) of D_{k-1}: g := f' g, f := f' f. */
static void
r4x_zero_lower(r4x_run_t *R)
{
    bool any = false;
    xel_set_identity(&R->ta);
    for (uint32_t c = R->T; c < R->M; c++) {
        R->ta.d[c] = (glimdd_dig_t)zn_neg(R->Z, R->g.d[c]);
        any = any || R->g.d[c] != 0;
    }
    if (!any) return;
    xel_mul(R->Z, &R->g, &R->ta, &R->g);
    xel_mul(R->Z, &R->f, &R->ta, &R->f);
    R->fset = true;
}

/*
 * MX2 and MX3 on the data, into R, in the caller's frame: the least X-part x* of the coset x(bhat) + R(S0) + R(S1),
 * by one echelon form whose rows remember which basis vectors of R(S0) (ca) and of R(S1) (cb) they sum (lem:r4x-orbit
 * (i)); a vector of R(S1) that reduces to 0 is a member of K, and the two products of the fibre elements its
 * provenance names are its lift (rem:r4x step (1)). Then s0, s1 from the provenance of the reduction of x(bhat),
 * g = s0 bhat s1, f = I; and the pool of translations from the rows of L(S0) and of L(S1), as given (any generators).
 */
static void
r4x_setup(r4x_run_t *R, uint32_t var, const glimdd_xel_t *bhat, const glimdd_xdata_t *S0, const glimdd_xdata_t *S1,
          bool move)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t lv = var + 1, T = glimdd_level_T(lv), M = glimdd_level_M(lv);
    assert(S0->level == lv && S1->level == lv && bhat->level == lv);
    assert(S0->L.ncols == M + 1 && S1->L.ncols == M + 1);
    memset(R, 0, sizeof(*R));
    R->Z = Z;
    R->lv = lv;
    R->T = T;
    R->M = M;
    R->W = T + 2 * (M + 1);
    R->q = glimdd_session.q;
    R->move = move;
    R->k0 = glimdd_sets_k0();
    R->f = xel_alloc(lv);
    R->s0 = xel_alloc(lv);
    R->s1 = xel_alloc(lv);
    R->g = xel_alloc(lv);
    R->ta = xel_alloc(lv);
    R->tb = xel_alloc(lv);
    R->t1 = xel_alloc(lv);
    R->t2 = xel_alloc(lv);
    R->d1 = xel_alloc(lv);
    R->d2 = xel_alloc(lv);

    /* MX2 */
    const uint32_t t0 = S0->t, t1 = S1->t;
    R->cap = t0 < t1 ? t0 : t1;
    R->la = r4x_elems(R->cap, lv);
    R->lb = r4x_elems(R->cap, lv);
    R->pa = r4x_elems(R->cap, lv);
    R->pb = r4x_elems(R->cap, lv);
    R->ma = xel_alloc(lv);
    R->mb = xel_alloc(lv);
    R->kap = (uint32_t *)glimdd_scratch_alloc((size_t)(R->cap > 0 ? R->cap : 1) * sizeof(uint32_t));
    glimdd_gf2_t E = glimdd_gf2_alloc(t0 + t1 > 0 ? t0 + t1 : 1, true);
    glimdd_xmask_t none, ca, cb, dca, dcb;
    memset(&none, 0, sizeof(none));
    for (uint32_t i = 0; i < t0; i++) {
        memset(&ca, 0, sizeof(ca));
        glimdd_xmask_flip(&ca, i);
        const bool indep = glimdd_gf2_insert(&E, &S0->R[i], &ca, &none, NULL, NULL);
        assert(indep);
        (void)indep;
    }
    for (uint32_t j = 0; j < t1; j++) {
        memset(&cb, 0, sizeof(cb));
        glimdd_xmask_flip(&cb, j);
        memset(&dca, 0, sizeof(dca));
        memset(&dcb, 0, sizeof(dcb));
        if (glimdd_gf2_insert(&E, &S1->R[j], &none, &cb, &dca, &dcb)) continue;
        assert(R->nl < R->cap);
        r4x_prod_bits(Z, S0->th, t0, &dca, &R->la[R->nl]);
        r4x_prod_bits(Z, S1->th, t1, &dcb, &R->lb[R->nl]);
        assert(glimdd_xmask_cmp(&R->la[R->nl].x, &R->lb[R->nl].x) == 0 && !glimdd_xmask_is_zero(&R->la[R->nl].x));
        R->nl++;
    }
    glimdd_xmask_t x = bhat->x;
    memset(&ca, 0, sizeof(ca));
    memset(&cb, 0, sizeof(cb));
    glimdd_gf2_reduce(&E, &x, &ca, &cb);
    r4x_prod_bits(Z, S0->th, t0, &ca, &R->s0);
    r4x_prod_bits(Z, S1->th, t1, &cb, &R->s1);
    xel_mul(Z, &R->g, &R->s0, bhat);
    xel_mul(Z, &R->g, &R->g, &R->s1);
    assert(glimdd_xmask_cmp(&R->g.x, &x) == 0);

    /* MX3: [t(l) | l | 0] for the rows l of L(S0), [-chi(x*) t(l) | 0 | l] for those of L(S1); rows that shift nothing left out. */
    const uint32_t W = R->W, nr = S0->L.nrows + S1->L.nrows;
    R->pool = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)(nr > 0 ? nr : 1) * W * sizeof(glimdd_dig_t));
    R->piv = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)W * sizeof(glimdd_dig_t));
    R->lanes = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)W * sizeof(glimdd_dig_t));
    if (R->k0) {
        R->idx = (uint32_t *)glimdd_scratch_alloc((size_t)(nr > 0 ? nr : 1) * sizeof(uint32_t));
        R->lead = (uint32_t *)glimdd_scratch_alloc((size_t)(nr > 0 ? nr : 1) * sizeof(uint32_t));
    }
    for (uint32_t s = 0; s < 2; s++) {
        const glimdd_mat_t *const L = s == 0 ? &S0->L : &S1->L;
        for (uint32_t i = 0; i < L->nrows; i++) {
            const glimdd_dig_t *const l = glimdd_mat_row(L, i);
            glimdd_dig_t *const row = R->pool + (size_t)R->np * W;
            memset(row, 0, (size_t)W * sizeof(glimdd_dig_t));
            bool shift = false;
            for (uint32_t a = 0; a < T; a++) {
                const uint32_t v = zn_red(Z, l[a]);
                row[a] = (glimdd_dig_t)(s == 0 ? v : r4x_sign(R, a, &R->g.x, zn_neg(Z, v)));
                shift = shift || row[a] != 0;
            }
            glimdd_dig_t *const part = row + T + (s == 0 ? 0 : M + 1);
            for (uint32_t c = 0; c <= M; c++) part[c] = (glimdd_dig_t)zn_red(Z, l[c]);
            if (shift && R->k0) {
                R->idx[R->np] = R->np;
                R->lead[R->np] = r4x_lead(row, 0, T);
            }
            if (shift) R->np++;
        }
    }
}

/*
 * Step (a)'s merges, over the pool rows in order: the first row that shifts the top set of column j is the pivot P,
 * and each later one merges with it, which clears its entry at j. Returns P, or NULL if no row shifts it.
 */
static glimdd_dig_t *
r4x_merge(r4x_run_t *R, uint32_t j)
{
    const glimdd_zn_t *const Z = R->Z;
    const uint32_t W = R->W;
    glimdd_dig_t *P = NULL;
    for (uint32_t r = 0; r < R->np; r++) {
        glimdd_dig_t *const row = R->pool + (size_t)r * W;
        if (row[j] == 0) continue;
        if (P == NULL) {
            P = row;
            continue;
        }
        const glimdd_merge_t m = zn_merge(Z, P[j], row[j]);
        zn_combine2(Z, P, row, m.s, m.t, m.u, m.v, W);
        assert(row[j] == 0);
    }
    return P;
}

/* Step (a)'s end: the pool keeps, in order, the rows that still shift a later top set. */
static void
r4x_keep(r4x_run_t *R, uint32_t j)
{
    const uint32_t W = R->W;
    uint32_t keep = 0;
    for (uint32_t r = 0; r < R->np; r++) {
        const glimdd_dig_t *const row = R->pool + (size_t)r * W;
        bool shift = false;
        for (uint32_t a = 0; a <= j; a++) assert(row[a] == 0);
        for (uint32_t a = j + 1; a < R->T && !shift; a++) shift = row[a] != 0;
        if (!shift) continue;
        if (keep != r) memmove(R->pool + (size_t)keep * W, row, (size_t)W * sizeof(glimdd_dig_t));
        keep++;
    }
    R->np = keep;
}

/*
 * r4x_merge under k0, on the same rows in the same order, so on the same lanes. On entry to the step of column j
 * every row is 0 on the columns before j, so its lead is j or more, and it is j exactly where the row shifts the top
 * set of column j. Those rows are the only ones the step changes: each one merged into P has its lead found again
 * here, from j + 1; P's comes in r4x_keep_k0, after its scaling.
 */
static glimdd_dig_t *
r4x_merge_k0(r4x_run_t *R, uint32_t j)
{
    const glimdd_zn_t *const Z = R->Z;
    const uint32_t W = R->W, T = R->T;
    glimdd_dig_t *P = NULL;
    for (uint32_t r = 0; r < R->np; r++) {
        const uint32_t slot = R->idx[r];
        assert(R->lead[slot] >= j);
        if (R->lead[slot] != j) continue;
        glimdd_dig_t *const row = R->pool + (size_t)slot * W;
        assert(row[j] != 0);
        if (P == NULL) {
            P = row;
            continue;
        }
        const glimdd_merge_t m = zn_merge(Z, P[j], row[j]);
        zn_combine2(Z, P, row, m.s, m.t, m.u, m.v, W);
        assert(row[j] == 0);
        R->lead[slot] = r4x_lead(row, j + 1, T);
    }
    return P;
}

/* r4x_keep under k0: P's lead found again, then the order list keeps the rows whose lead is a top column. */
static void
r4x_keep_k0(r4x_run_t *R, uint32_t j, const glimdd_dig_t *P)
{
    const uint32_t W = R->W, T = R->T;
    if (P != NULL) R->lead[(size_t)(P - R->pool) / W] = r4x_lead(P, j + 1, T);
    uint32_t keep = 0;
    for (uint32_t r = 0; r < R->np; r++) {
        const uint32_t slot = R->idx[r];
#ifndef NDEBUG
        const glimdd_dig_t *const row = R->pool + (size_t)slot * W;
        for (uint32_t a = 0; a <= j; a++) assert(row[a] == 0);
        assert(R->lead[slot] == r4x_lead(row, j + 1, T));
#endif
        if (R->lead[slot] == T) continue;
        R->idx[keep++] = slot;
    }
    R->np = keep;
}

/*
 * MX4 at the top set of column j (lem:r4x-step): (a) one gcd step over the pool rows that shift it, the pivot P with
 * h = gcd(P_j, q) (h = q with none), and back into the pool the rows the merges leave and (q / h) P; (b) the lifts
 * adapted to chi_j: the first one that chi_j takes to -1 is rho_-, every other such one becomes its product with
 * rho_-'s, which chi_j fixes and which joins B+ in its place; (c) tau on B+ and h' (moving runs only); (d) the move to
 * nu_j: rho_- if it gives the smaller value modulo h', a lift of B+ with tau outside hZ_q if one is still needed (the
 * half step), then a multiple of P; (e) kappa on B+ and rho_-, and the basis of its kernel; (f) each new lift
 * corrected by the multiple u of P with u_j = nu_j - (gamma g)_j, the lift first and the translation after it, so
 * that it fixes g_j exactly (rem:r4x-appf's point). Without moves nu_j is g_j as it stands.
 */
static void
r4x_top_set(r4x_run_t *R, uint32_t j)
{
    const glimdd_zn_t *const Z = R->Z;
    const uint32_t q = R->q, W = R->W;
    if (R->move) GLIMDD_XCOUNT(r4x_steps);

    /* (a) */
    glimdd_dig_t *const P = R->k0 ? r4x_merge_k0(R, j) : r4x_merge(R, j);
    uint32_t h = q;
    const bool pivot = P != NULL;
    if (pivot) {
        memcpy(R->piv, P, (size_t)W * sizeof(glimdd_dig_t));
        h = zn_gcd(R->piv[j], q);
        zn_scale(Z, P, (q / h) % q, W);
        assert(P[j] == 0);
    }
    if (R->k0)
        r4x_keep_k0(R, j, P);
    else
        r4x_keep(R, j);

    /* (b) */
    uint32_t np = 0;
    bool em = false;
    for (uint32_t i = 0; i < R->nl; i++) {
        if (!xel_chibit(R->lv, j, &R->la[i].x)) {
            xel_copy(&R->pa[np], &R->la[i]);
            xel_copy(&R->pb[np], &R->lb[i]);
            np++;
        } else if (!em) {
            xel_copy(&R->ma, &R->la[i]);
            xel_copy(&R->mb, &R->lb[i]);
            em = true;
        } else {
            xel_mul(Z, &R->pa[np], &R->la[i], &R->ma);
            xel_mul(Z, &R->pb[np], &R->lb[i], &R->mb);
            np++;
        }
    }

    /* (c), (d) */
    uint32_t nu = R->g.d[j];
    if (R->move) {
        uint32_t half = UINT32_MAX;
        for (uint32_t i = 0; i < np; i++) {
            const uint32_t tau = zn_sub(Z, r4x_coord(R, &R->pa[i], &R->pb[i], j), R->g.d[j]);
            assert(zn_add(Z, tau, tau) % h == 0);
            if (tau % h != 0 && half == UINT32_MAX) half = i;
        }
        const uint32_t hh = half != UINT32_MAX ? h / 2 : h;
        nu = R->g.d[j] % hh;
        if (em) {
            const uint32_t c2 = r4x_coord(R, &R->ma, &R->mb, j) % hh;
            if (c2 < nu) {
                r4x_apply(R, &R->ma, &R->mb);
                nu = c2;
                GLIMDD_XCOUNT(r4x_oddcoset);
            }
        }
        if (zn_sub(Z, nu, R->g.d[j]) % h != 0) {
            if (half == UINT32_MAX) r4x_broken(R->lv, j, "the half step has no lift");
            r4x_apply(R, &R->pa[half], &R->pb[half]);
            GLIMDD_XCOUNT(r4x_half);
        }
        const uint32_t dl = zn_sub(Z, nu, R->g.d[j]);
        if (dl != 0) {
            if (!pivot || dl % h != 0) r4x_broken(R->lv, j, "no translation reaches the least value");
            r4x_piv_pair(R, zn_solve_lin(R->piv[j], dl, q));
            r4x_apply(R, &R->ta, &R->tb);
        }
        assert(R->g.d[j] == nu);
    }

    /* (e) */
    uint32_t i0 = UINT32_MAX, nn = 0;
    for (uint32_t i = 0; i < np; i++) {
        R->kap[i] = zn_sub(Z, r4x_coord(R, &R->pa[i], &R->pb[i], j), nu);
        if (R->kap[i] % h == 0) {
            xel_copy(&R->la[nn], &R->pa[i]);
            xel_copy(&R->lb[nn], &R->pb[i]);
            nn++;
        } else if (i0 == UINT32_MAX) {
            i0 = i;
        } else {
            xel_mul(Z, &R->la[nn], &R->pa[i], &R->pa[i0]);
            xel_mul(Z, &R->lb[nn], &R->pb[i], &R->pb[i0]);
            nn++;
        }
    }
    if (em) {
        const uint32_t km = zn_sub(Z, r4x_coord(R, &R->ma, &R->mb, j), nu);
        if (km % h == 0) {
            xel_copy(&R->la[nn], &R->ma);
            xel_copy(&R->lb[nn], &R->mb);
            nn++;
            if (R->move) GLIMDD_XCOUNT(r4x_em_keep);
        } else if (i0 != UINT32_MAX && zn_sub(Z, km, R->kap[i0]) % h == 0) {
            xel_mul(Z, &R->la[nn], &R->ma, &R->pa[i0]);
            xel_mul(Z, &R->lb[nn], &R->mb, &R->pb[i0]);
            nn++;
            if (R->move) GLIMDD_XCOUNT(r4x_em_fix);
        } else if (R->move) {
            GLIMDD_XCOUNT(r4x_em_drop);
        }
    }
    assert(nn <= R->cap);
    R->nl = nn;

    /* (f) */
    for (uint32_t i = 0; i < R->nl; i++) {
        const uint32_t dv = zn_sub(Z, r4x_coord(R, &R->la[i], &R->lb[i], j), nu);
        if (dv == 0) continue;
        if (!pivot || dv % h != 0) r4x_broken(R->lv, j, "no translation corrects a lift");
        r4x_piv_pair(R, zn_solve_lin(R->piv[j], zn_neg(Z, dv), q));
        xel_mul(Z, &R->la[i], &R->ta, &R->la[i]);
        xel_mul(Z, &R->lb[i], &R->tb, &R->lb[i]);
        assert(r4x_coord(R, &R->la[i], &R->lb[i], j) == nu);
    }
}

/* --- The entries ------------------------------------------------------------------------------- */

LIMDD_LIM
glimdd_min_coset_x_data(uint32_t var, LIMDD_LIM b, const glimdd_xdata_t *S0, const glimdd_xdata_t *S1, LIMDD_LIM *undo,
                        bool *zc2q)
{
    assert(glimdd_session.x && undo != NULL);
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t lv = var + 1, q = glimdd_session.q, q2 = 2 * q;
    const glimdd_frame_t fr = glimdd_scratch_open();
    EVBDD_WGT lam = EVBDD_ZERO;
    const glimdd_xel_t bhat = xel_from_lim(b, lv, &lam);
    assert(lam != EVBDD_ZERO);
    r4x_run_t R;
    r4x_setup(&R, var, &bhat, S0, S1, true);

    /* MX4 */
    for (uint32_t j = 0; j < R.T; j++) r4x_top_set(&R, j);

    /* MX5 */
    r4x_zero_lower(&R);

    /*
     * MX6: Z_C = <w_2q> iff some end lift moves g by a scalar outside <w_q> (lem:r4x-scalar (iii)). Every end lift
     * keeps the X-part and the top digits of g; it changes the lower digits and multiplies by z, whose phase digit is
     * the difference of the two phases.
     */
    uint32_t odd = UINT32_MAX;
    for (uint32_t i = 0; i < R.nl; i++) {
        r4x_act(Z, &R.la[i], &R.lb[i], &R.g, &R.t2, &R.t1);
        assert(glimdd_xmask_cmp(&R.t2.x, &R.g.x) == 0 && memcmp(R.t2.d, R.g.d, (size_t)R.T * sizeof(glimdd_dig_t)) == 0);
        if (((R.t2.p ^ R.g.p) & 1) != 0 && odd == UINT32_MAX) odd = i;
    }
    if (odd != UINT32_MAX) GLIMDD_XCOUNT(r4x_zc2q);
    if (zc2q != NULL) *zc2q = odd != UINT32_MAX;

    /*
     * MX7: among lambda w_2q^P with P in g.p + step Z_2q (step 1 with the odd lift, 2 without), the one of least
     * argument, by the sector of lambda w_2q^(g.p) (milestone M3's rule; design 3.2). An odd P - g.p takes the odd lift
     * and MX5 again; what is left is even, a power of w_q, which g and f take on.
     */
    const EVBDD_WGT mu0 = wgt_mul(lam, glimdd_omega2q(R.g.p));
    uint32_t P = 0;
    if (odd != UINT32_MAX) {
        if (glimdd_session.exact && q == 8) {
            fprintf(stderr, "glimdd: an odd lift on exact weights at q = 8, which the note's rem:scalar-impl (3) rules out\n");
            exit(1);
        }
        P = (R.g.p + q2 - glimdd_wgt_sector(mu0, q2)) % q2;
    } else {
        P = (R.g.p + q2 - 2 * glimdd_wgt_sector(mu0, q)) % q2;
    }
    if (((P ^ R.g.p) & 1) != 0) {
        assert(odd != UINT32_MAX);
        r4x_apply(&R, &R.la[odd], &R.lb[odd]);
        GLIMDD_XCOUNT(r4x_oddlift);
        r4x_zero_lower(&R);
    }
    const uint32_t c2 = (P + q2 - R.g.p) % q2;
    assert(c2 % 2 == 0);
    if (c2 != 0) {
        R.g.p = (R.g.p + c2) % q2;
        R.f.p = (R.f.p + c2) % q2;
        R.fset = true;
    }
#ifndef NDEBUG
    /* The witness (thm:r4x): g = f s0 bhat s1, f in D_{k-1}, no lower digit, the phase P. */
    assert(R.g.p == P && xel_in_Dk1(&R.f));
    for (uint32_t c = R.T; c < R.M; c++) assert(R.g.d[c] == 0);
    xel_mul(Z, &R.d1, &R.f, &R.s0);
    xel_mul(Z, &R.d1, &R.d1, &bhat);
    xel_mul(Z, &R.d1, &R.d1, &R.s1);
    assert(xel_eq(&R.d1, &R.g));
#endif
    const EVBDD_WGT lamstar = glimdd_wgt_clean(wgt_mul(lam, glimdd_omega2q(P)));
    R.g.p = 0;
    const LIMDD_LIM Lstar = xel_to_lim(&R.g, lamstar);

    /* MX8: U = (I (x) s0^-1) ctl_var(f^-1) (prop:deposit), its scalar w_2q^(U.p) by xel_to_lim. */
    xel_inv(Z, &R.t1, &R.s0);
    xel_inv(Z, &R.t2, &R.f);
    glimdd_xel_t ten = xel_alloc(var), ctl = xel_alloc(var);
    xel_tensor(&ten, &R.t1);
    xel_ctl(&ctl, &R.t2);
    xel_mul(Z, &ten, &ten, &ctl);
    *undo = xel_to_lim(&ten, EVBDD_ONE);
    glimdd_scratch_close(fr);
    return Lstar;
}

LIMDD_LIM
glimdd_min_coset_x(uint32_t var, LIMDD_LIM b, uint64_t sl, uint64_t sr, limdd_coset_mode_t mode, LIMDD_LIM *undo)
{
    assert(glimdd_session.x);
    /* EDGE, SN3: milestone M3's min_coset_edge, whose glimdd_coset_min reduces by the fibres (design 1.5). */
    if (mode == LIMDD_COSET_EDGE) return glimdd_min_coset_diag(var, b, sl, sr, mode, undo);
    assert(mode == LIMDD_COSET_NODE && undo != NULL);
    const uint64_t key = r4x_key(var, LIMDD_COSET_NODE);
    /* MX0 */
    uint64_t r1 = 0, r2 = 0;
    if (cache_get6(CACHE_GLIMDD_MINCOSET, b, sl, sr, key, 0, &r1, &r2)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_MINCOSET, b, sl, sr, key);
        *undo = (LIMDD_LIM)r2;
        return (LIMDD_LIM)r1;
    }
    GLIMDD_XCOUNT(r4x_miss);
    /* MX1, then MX2 to MX8 on the data in this frame. */
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xdata_t S0 = glimdd_xdata_load(sl, var + 1);
    const glimdd_xdata_t S1 = sr == sl ? S0 : glimdd_xdata_load(sr, var + 1);
    LIMDD_LIM U = LIMDD_LIM_IDENTITY;
    const LIMDD_LIM Lstar = glimdd_min_coset_x_data(var, b, &S0, &S1, &U, NULL);
    glimdd_scratch_close(f);
    /* MX9 */
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_MINCOSET, b, sl, sr, key);
    cache_put6(CACHE_GLIMDD_MINCOSET, b, sl, sr, key, 0, Lstar, U);
    *undo = U;
    return Lstar;
}

/*
 * cor:r4x-kprime: MX2 to MX4 with nu_j the value g_j has (no move) end with a basis of K' and a lift over each
 * vector, which fixes the X-part and the top digits of g. The basis is put in reduced echelon form here, each
 * vector's lift the product of the lifts its provenance names, and the parity of a vector is that of the phase
 * digit of the scalar its lift multiplies g by (lem:r4x-scalar (iii)).
 */
void
glimdd_r4x_kprime_by_chain(uint32_t var, LIMDD_LIM b, uint64_t sl, uint64_t sr, uint32_t *t, glimdd_xmask_t *Kp,
                           uint32_t *parity)
{
    assert(glimdd_session.x);
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t lv = var + 1;
    const glimdd_frame_t fr = glimdd_scratch_open();
    const glimdd_xdata_t S0 = glimdd_xdata_load(sl, lv);
    const glimdd_xdata_t S1 = sr == sl ? S0 : glimdd_xdata_load(sr, lv);
    EVBDD_WGT lam = EVBDD_ZERO;
    const glimdd_xel_t bhat = xel_from_lim(b, lv, &lam);
    (void)lam;
    r4x_run_t R;
    r4x_setup(&R, var, &bhat, &S0, &S1, false);
    for (uint32_t j = 0; j < R.T; j++) r4x_top_set(&R, j);

    glimdd_gf2_t E = glimdd_gf2_alloc(R.nl > 0 ? R.nl : 1, true);
    glimdd_xmask_t none, ca;
    memset(&none, 0, sizeof(none));
    for (uint32_t i = 0; i < R.nl; i++) {
        memset(&ca, 0, sizeof(ca));
        glimdd_xmask_flip(&ca, i);
        const bool indep = glimdd_gf2_insert(&E, &R.la[i].x, &ca, &none, NULL, NULL);
        assert(indep);
        (void)indep;
    }
    glimdd_gf2_rref(&E);
    for (uint32_t r = 0; r < E.n; r++) {
        r4x_prod_bits(Z, R.la, R.nl, &E.ca[r], &R.ta);
        r4x_prod_bits(Z, R.lb, R.nl, &E.ca[r], &R.tb);
        assert(glimdd_xmask_cmp(&R.ta.x, &E.v[r]) == 0);
        r4x_act(Z, &R.ta, &R.tb, &R.g, &R.t2, &R.t1);
        assert(glimdd_xmask_cmp(&R.t2.x, &R.g.x) == 0 && memcmp(R.t2.d, R.g.d, (size_t)R.T * sizeof(glimdd_dig_t)) == 0);
        Kp[r] = E.v[r];
        parity[r] = (R.t2.p ^ R.g.p) & 1;
    }
    *t = E.n;
    glimdd_scratch_close(fr);
}
