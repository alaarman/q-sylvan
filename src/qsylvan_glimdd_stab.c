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
 * Stabilisers of the generalised LIMDD in the diagonal family, qsylvan_glimdd_stab.h: the trivial
 * bits (step T1 of milestone M3) and the stores (step T2), design_m3.md 2. The file keeps no state
 * of its own: a store lives in M2's stab table, a node's handle in M1's node_stab, what ST2, ST4 and
 * ST5 return for their arguments in Sylvan's operation cache under CACHE_GLIMDD_STABEXT, and the
 * steps are counted in the caller's block of qsylvan_glimdd_canon.h.
 */

#include <assert.h>
#include <stdatomic.h>
#include <string.h>

#include <sylvan_int.h>

#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_glimdd_xstab.h"

/* M3 makes cells only through M1's makenode and M2's interning routines (design 7.4). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* --- Trivial bits: step T1 ---------------------------------------------------------------- */

/*
 * The note's def:tbits: T_i(v) says that the only label of D_{k-i} that fixes v is I, the group
 * of the diagonal labels whose digits sit on sets of at most k+1-i qubits, phases included. A node
 * keeps known-true bits KT_i in M1's flag bits (design 2.5, Decision 3): KT_i set means T_i holds,
 * and KT_i clear means only that the rule below could not tell. Nothing reads a clear bit as "a
 * label other than I fixes the node".
 */

bool
glimdd_tbit(LIMDD_TARG t, uint32_t i)
{
    /* T_{k+1} holds of every state, and the leaf's stabiliser holds the scalar 1 alone. */
    if (i > limdd_group->spec.k || t == LIMDD_TERMINAL) return true;
    /* limdd_node_flags may not read the terminal, which the test above has taken. */
    return ((limdd_node_flags(t) >> i) & 1u) != 0;
}

uint32_t
glimdd_tflags(uint32_t var, LIMDD low, LIMDD high)
{
    /* With X milestone M4's rule TBX, which knows rho and so reads the level (design_m4.md 2.7). */
    if (glimdd_session.x) return glimdd_tflags_x(var, low, high);
    (void)var;      /* M1's entry passes it; the rule needs no level, as skipping changes no T_i */
    const uint32_t k = limdd_group->spec.k;
    const uint32_t kt_all = (UINT32_C(1) << (k + 1)) - 1;      /* KT_0 to KT_k */
    const uint32_t rho = UINT32_C(1) << (k + 1);               /* R(v) = {0}: every node without X */

    /* TB1: at q = 1 the group D_k holds I alone, so every T_i holds whatever the edges are. */
    if (limdd_group->spec.q == 1) return kt_all | rho;

    /*
     * TB2: with q >= 2 a node with a zero edge is fixed by R_q, or by w_q^-1 R_q, on its own qubit,
     * a label of arity 1 other than I (the note's lem:dead and lem:tlift): no T_i holds for i <= k.
     */
    if (limdd_edge_is_zero(low) || limdd_edge_is_zero(high)) return rho;

    /*
     * TB3, the note's lem:trule: T_i(v) follows from T_i of one child with T_{i+1} of the other.
     * The high label does not enter, as conjugating by it maps each D_j onto itself, and an edge
     * that skips levels needs nothing either, as a lift keeps every T_i (lem:tlift).
     */
    const LIMDD_TARG t0 = limdd_target(low), t1 = limdd_target(high);
    uint32_t f = rho;
    for (uint32_t i = 0; i <= k; i++) {
        if ((glimdd_tbit(t0, i) && glimdd_tbit(t1, i + 1)) || (glimdd_tbit(t1, i) && glimdd_tbit(t0, i + 1))) {
            f |= UINT32_C(1) << i;
        }
    }
    return f;
}

bool
glimdd_trivially_trivial_diag(uint32_t var, LIMDD lo, LIMDD hi)
{
    /* KT_0, which M1's makenode keeps in bit 63 of the node's low word. */
    return (glimdd_tflags(var, lo, hi) & 1u) != 0;
}

/* --- Stores: step T2 ------------------------------------------------------------------------ */

/*
 * Without X a node's stabiliser is its diagonal part, Stab(v) = L(v) (the note's def:limstab), and its
 * store is the Howell form of L(v) over Z_q on the columns of a level: a row [d ..., c] stands for
 * w_q^c D(d), the phase in the last lane (design 2.1). The phase lane is what keeps a scalar in the
 * group: |1> is fixed by w_q^-1 R_q, so its store has a row, where the elements with scalar 1 alone
 * would leave it trivial (the note's lem:phases and exa:prop14-fails).
 *
 * Every store is read through glimdd_stab_load_primal, which turns a dual handle into L, and written
 * through one glimdd_stab_intern (ST7), which keeps E = L^perp instead when the session's dual storage
 * is on and M2's rule says so (design 2.2). Handle 1 is the trivial group at every level. None of
 * these functions makes a Lace call, and each opens at most one frame of its own, after the calls
 * that recurse have returned (design 6.1).
 */

/* The kinds of a key of CACHE_GLIMDD_STABEXT, in its two low bits under the level (design 1.5). */
enum { STABEXT_LIFT = 0, STABEXT_PAIR = 1, STABEXT_DEAD_LOW = 2, STABEXT_DEAD_HIGH = 3 };

static inline uint64_t
stabext_key(uint32_t level, uint32_t kind)
{
    return (uint64_t)level << 2 | kind;
}

/*
 * node_map of design 2.3, M2's xel_node_row: rows u and g of level l + 1, g without a top digit, make the
 * row at level l of the element that applies u on the qubits below l and g as well where qubit l is 1.
 * So u keeps its sets and its phase, each digit of g moves to its set with l added, and the phase of g
 * becomes the digit on {l}. out has M_l + 1 lanes.
 */
static inline void
node_map(uint32_t l, const glimdd_dig_t *u, const glimdd_dig_t *g, glimdd_dig_t *out)
{
    xel_node_row(&glimdd_session.Z, l, u, g, out);
}

/* n lanes of 0 in the innermost open frame, whose blocks hold no promise of zeroes. */
static glimdd_dig_t *
zero_lanes(uint32_t n)
{
    glimdd_dig_t *const z = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)n * sizeof(glimdd_dig_t));
    memset(z, 0, (size_t)n * sizeof(glimdd_dig_t));
    return z;
}

/*
 * ST7: the handle of L, a Howell form on the full layout of `level` with piv[] filled. No rows give
 * handle 1, with nothing written and nothing counted; every store that is written comes through here
 * and a relevel does not, so stab_store counts the writes (design 7.5). One call of M2's intern, which
 * applies the rule of primal or dual itself.
 */
static uint64_t
stab_store(uint32_t level, const glimdd_mat_t *L)
{
    if (L->nrows == 0) return GLIMDD_STAB_TRIVIAL;
    GLIMDD_COUNT(stab_store);
    return glimdd_stab_intern(level, GLIMDD_CMAP_FULL, L, 0, NULL);
}

/*
 * ST2a: the same lists under a root cell of `level`, by one read of the root and one checked lookup
 * (M2's relevel). Only with dual storage off, so that no handle is dual, and only one level down, from
 * level + 1 to level, where M_l grows and a primal store stays primal: none of relevel's stops (a dual
 * handle, a level past n, a level where the rule says dual) can fire here.
 */
static uint64_t
lift_relevel(uint64_t h, uint32_t level)
{
    assert(!glimdd_session.dual_storage);
    GLIMDD_COUNT(stab_relevel);
    return glimdd_stab_relevel(h, level);
}

/*
 * ST2's rows, by the note's lem:lift1: an element fixes |+> (x) w iff it acts on the qubits below l by an
 * element of Stab(w) and, where qubit l is 1, by one more such element that has no top digit. R are the
 * rows of h read at level + 1, and C those of them with their pivot past the top block, which by the
 * Howell property generate the elements of Stab(w) without a top digit (the note's rem:liftsize). The
 * new rows are node_map(r, 0) for r in R and node_map(0, r) for r in C. The first family lies on the
 * sets without `level` and on the phase, the second on the sets with it, so their supports are
 * disjoint; node_map keeps the order of the columns of each, so each family is a Howell form, and the
 * two merged by pivot are the Howell form of their sum, with no elimination (design 2.3; a Debug build
 * recomputes the form inside intern, R9). With C empty and dual storage off, ST2a instead.
 */
static uint64_t
lift_rows(uint64_t h, uint32_t level)
{
    const uint32_t Mc = glimdd_level_M(level + 1), Tc = glimdd_level_T(level + 1), Mp = glimdd_level_M(level);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t R = glimdd_mat_alloc(Mc + 1, Mc + 1);
    glimdd_stab_load_primal(h, level + 1, GLIMDD_CMAP_FULL, &R);
    uint32_t nC = 0;
    for (uint32_t i = 0; i < R.nrows; i++) nC += R.piv[i] >= Tc;
    if (nC == 0 && !glimdd_session.dual_storage) {
        glimdd_scratch_close(f);
        return lift_relevel(h, level);
    }

    const glimdd_dig_t *const zero = zero_lanes(Mc + 1);
    glimdd_mat_t A = glimdd_mat_alloc(R.nrows, Mp + 1);     /* node_map(r, 0) for r in R */
    glimdd_mat_t B = glimdd_mat_alloc(nC, Mp + 1);          /* node_map(0, r) for r in C */
    for (uint32_t i = 0; i < R.nrows; i++) {
        const glimdd_dig_t *const r = glimdd_mat_row(&R, i);
        node_map(level, r, zero, glimdd_mat_row(&A, A.nrows++));
        if (R.piv[i] >= Tc) node_map(level, zero, r, glimdd_mat_row(&B, B.nrows++));
    }
    glimdd_mat_find_pivots(&A);
    glimdd_mat_find_pivots(&B);

    glimdd_mat_t L = glimdd_mat_alloc(A.nrows + B.nrows, Mp + 1);
    for (uint32_t i = 0, j = 0; i < A.nrows || j < B.nrows; L.nrows++) {
        const bool from_a = j == B.nrows || (i < A.nrows && A.piv[i] < B.piv[j]);
        const glimdd_mat_t *const src = from_a ? &A : &B;
        const uint32_t r = from_a ? i++ : j++;
        memcpy(glimdd_mat_row(&L, L.nrows), glimdd_mat_row(src, r), (size_t)(Mp + 1) * sizeof(glimdd_dig_t));
        L.piv[L.nrows] = src->piv[r];
        assert(L.nrows == 0 || L.piv[L.nrows] > L.piv[L.nrows - 1]);
    }
    const uint64_t res = stab_store(level, &L);
    glimdd_scratch_close(f);
    return res;
}

uint64_t
glimdd_stab_lift1(uint64_t h, uint32_t level)
{
    /* With X a lift adds X_level, the trivial group's too: milestone M4's ST2X, with its own marks (design 0.2). */
    if (glimdd_session.x) return glimdd_stab_lift1_x(h, level);
    /* The note's lem:tlift: a lift of the trivial group is trivial. */
    if (h == GLIMDD_STAB_TRIVIAL) return h;
    uint64_t res;
    if (cache_get3(CACHE_GLIMDD_STABEXT, h, 0, stabext_key(level, STABEXT_LIFT), &res)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_STABEXT, h, 0, stabext_key(level, STABEXT_LIFT), 0);
        return res;
    }
    GLIMDD_COUNT(stab_lift);
    /*
     * At k = 0 every digit column is in the top block, and the phase is never the pivot of a row of a
     * stabiliser (the note's lem:phases), so C is empty and nothing need be read (cor:lift0): with dual
     * storage off that is ST2a at once. With it on every lift takes ST2's rows, as intern alone can say
     * whether the store is kept as its dual at the new level.
     */
    if (glimdd_session.k == 0 && !glimdd_session.dual_storage) res = lift_relevel(h, level);
    else res = lift_rows(h, level);
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_STABEXT, h, 0, stabext_key(level, STABEXT_LIFT), 0);
    cache_put3(CACHE_GLIMDD_STABEXT, h, 0, stabext_key(level, STABEXT_LIFT), res);
    return res;
}

uint64_t
glimdd_stab_extend_diag(uint64_t s, uint32_t from, uint32_t to)
{
    assert(from <= to);
    /* The note's thm:lift, as lem:lift1 one level at a time, from to - 1 down to from. */
    for (uint32_t l = to; l > from && s != GLIMDD_STAB_TRIVIAL;) s = glimdd_stab_lift1(s, --l);
    return s;
}

/*
 * ST4, the note's lem:dead. An element fixes |0>|w> iff it acts below var by an element of Stab(w), and
 * where qubit var is 1 by anything more without a top digit, as that half of the state is 0: rows
 * node_map(r, 0) for the rows r of s and node_map(0, g) for each unit g of D_{k-1}. It fixes |1>|w> iff
 * what it does where qubit var is 1 is in Stab(w): rows node_map(r, 0) and node_map(-g, g). The units of
 * D_{k-1} at level var + 1 are the columns past its top block, and its phase. One Howell form over
 * M_var + 1 columns: for |0>|w> the rows are one already, as in ST2, which this does not rely on.
 */
uint64_t
glimdd_stab_dead(uint32_t var, uint64_t s, bool low_dead)
{
    /* With X the store keeps the fibres of s: milestone M4's ST4X, with its own marks (design 0.2). */
    if (glimdd_session.x) return glimdd_stab_dead_x(var, s, low_dead);
    const uint64_t key = stabext_key(var, low_dead ? STABEXT_DEAD_LOW : STABEXT_DEAD_HIGH);
    uint64_t res;
    if (cache_get3(CACHE_GLIMDD_STABEXT, s, 0, key, &res)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_STABEXT, s, 0, key, 0);
        return res;
    }
    GLIMDD_COUNT(stab_dead);
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t Mc = glimdd_level_M(var + 1), Tc = glimdd_level_T(var + 1), Mp = glimdd_level_M(var);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t R = glimdd_mat_alloc(Mc + 1, Mc + 1);
    glimdd_stab_load_primal(s, var + 1, GLIMDD_CMAP_FULL, &R);
    const uint32_t nrows = R.nrows + (Mc + 1 - Tc);
    glimdd_mat_t H = glimdd_mat_alloc(nrows + Mp + 1, Mp + 1);     /* room for glimdd_howell's completions (D8) */
    const glimdd_dig_t *const zero = zero_lanes(Mc + 1);
    for (uint32_t i = 0; i < R.nrows; i++)
        node_map(var, glimdd_mat_row(&R, i), zero, glimdd_mat_row(&H, H.nrows++));
    glimdd_dig_t *const u = zero_lanes(Mc + 1), *const g = zero_lanes(Mc + 1);
    const uint32_t one = zn_red(Z, 1), minus_one = zn_neg(Z, one);  /* both 0 over Z_1 */
    for (uint32_t j = Tc; j <= Mc; j++) {
        g[j] = (glimdd_dig_t)one;
        u[j] = (glimdd_dig_t)(low_dead ? minus_one : 0);
        node_map(var, u, g, glimdd_mat_row(&H, H.nrows++));
        g[j] = 0;
        u[j] = 0;
    }
    glimdd_howell(Z, &H);
    res = stab_store(var, &H);
    glimdd_scratch_close(f);
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_STABEXT, s, 0, key, 0);
    cache_put3(CACHE_GLIMDD_STABEXT, s, 0, key, res);
    return res;
}

/*
 * ST5, the note's prop:diag18: for v = |0>|w0> + |1> L_1 |w1>,
 *     L(v) = {node_map(l0, l1 - l0) : l_b in L(w_b), pi_top(l0) = pi_top(l1)},
 * and L_1 drops out, as the labels of the family commute. s0 and s1 are read at var + 1.
 */
uint64_t
glimdd_stab_pair(uint32_t var, uint64_t s0, uint64_t s1)
{
    /* ST5a: the pairs of one module with itself are its lift; equal handles are one module (prop:support). */
    if (s0 == s1) return glimdd_stab_lift1(s0, var);
    uint64_t res;
    if (cache_get3(CACHE_GLIMDD_STABEXT, s0, s1, stabext_key(var, STABEXT_PAIR), &res)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_STABEXT, s0, s1, stabext_key(var, STABEXT_PAIR), 0);
        return res;
    }
    GLIMDD_COUNT(stab_pair);
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t Mc = glimdd_level_M(var + 1), Tc = glimdd_level_T(var + 1), Mp = glimdd_level_M(var);
    const uint32_t nc = Mc + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t R0 = glimdd_mat_alloc(nc, nc), R1 = glimdd_mat_alloc(nc, nc);
    glimdd_stab_load_primal(s0, var + 1, GLIMDD_CMAP_FULL, &R0);
    glimdd_stab_load_primal(s1, var + 1, GLIMDD_CMAP_FULL, &R1);
    /* A form's rows come by pivot, so those with a top digit, pivot before Tc, are a prefix of each. */
    uint32_t n0 = 0, n1 = 0;
    while (n0 < R0.nrows && R0.piv[n0] < Tc) n0++;
    while (n1 < R1.nrows && R1.piv[n1] < Tc) n1++;

    /*
     * ST5c: the coefficients c of the rows with a top digit whose top digits cancel,
     * sum_i c_i pi_top(g_i) - sum_j c_j pi_top(h_j) = 0, g_i of s0 and h_j of s1. At T = 0 no row has one.
     */
    glimdd_mat_t K = glimdd_mat_alloc(n0 + n1, n0 + n1);
    if (n0 + n1 > 0) {
        glimdd_mat_t A = glimdd_mat_alloc(n0 + n1, Tc);
        for (uint32_t i = 0; i < n0; i++)
            memcpy(glimdd_mat_row(&A, i), glimdd_mat_row(&R0, i), (size_t)Tc * sizeof(glimdd_dig_t));
        for (uint32_t j = 0; j < n1; j++) {
            const glimdd_dig_t *const h = glimdd_mat_row(&R1, j);
            glimdd_dig_t *const a = glimdd_mat_row(&A, n0 + j);
            for (uint32_t c = 0; c < Tc; c++) a[c] = (glimdd_dig_t)zn_neg(Z, h[c]);
        }
        A.nrows = n0 + n1;
        glimdd_hkernel(Z, &A, &K);
    }

    const uint32_t nrows = (R0.nrows - n0) + (R1.nrows - n1) + K.nrows;
    glimdd_mat_t H = glimdd_mat_alloc(nrows + Mp + 1, Mp + 1);     /* room for glimdd_howell's completions (D8) */
    const glimdd_dig_t *const zero = zero_lanes(nc);
    glimdd_dig_t *const l0 = zero_lanes(nc), *const l1 = zero_lanes(nc);
    /* ST5b: a row without a top digit pairs with 0 by itself: (g, 0) for g of s0, (0, h) for h of s1. */
    for (uint32_t i = n0; i < R0.nrows; i++) {
        const glimdd_dig_t *const g = glimdd_mat_row(&R0, i);
        for (uint32_t c = 0; c < nc; c++) l1[c] = (glimdd_dig_t)zn_neg(Z, g[c]);
        node_map(var, g, l1, glimdd_mat_row(&H, H.nrows++));
    }
    for (uint32_t j = n1; j < R1.nrows; j++)
        node_map(var, zero, glimdd_mat_row(&R1, j), glimdd_mat_row(&H, H.nrows++));
    /* ST5c: l0 = sum c_i g_i and l1 = sum c_j h_j for each row c of the kernel; l1 - l0 has no top digit. */
    for (uint32_t r = 0; r < K.nrows; r++) {
        const glimdd_dig_t *const c = glimdd_mat_row(&K, r);
        memset(l0, 0, (size_t)nc * sizeof(glimdd_dig_t));
        memset(l1, 0, (size_t)nc * sizeof(glimdd_dig_t));
        for (uint32_t i = 0; i < n0; i++) {
            if (c[i] == 0) continue;
            const glimdd_dig_t *const g = glimdd_mat_row(&R0, i);
            for (uint32_t x = 0; x < nc; x++) l0[x] = (glimdd_dig_t)zn_add(Z, l0[x], zn_mul(Z, c[i], g[x]));
        }
        for (uint32_t j = 0; j < n1; j++) {
            if (c[n0 + j] == 0) continue;
            const glimdd_dig_t *const h = glimdd_mat_row(&R1, j);
            for (uint32_t x = 0; x < nc; x++) l1[x] = (glimdd_dig_t)zn_add(Z, l1[x], zn_mul(Z, c[n0 + j], h[x]));
        }
        for (uint32_t x = 0; x < nc; x++) l1[x] = (glimdd_dig_t)zn_sub(Z, l1[x], l0[x]);
        node_map(var, l0, l1, glimdd_mat_row(&H, H.nrows++));
    }
    /* ST5d: one Howell form over M_var + 1 columns. */
    glimdd_howell(Z, &H);
    res = stab_store(var, &H);
    glimdd_scratch_close(f);
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_STABEXT, s0, s1, stabext_key(var, STABEXT_PAIR), 0);
    cache_put3(CACHE_GLIMDD_STABEXT, s0, s1, stabext_key(var, STABEXT_PAIR), res);
    return res;
}

/* ST1's last step, shared with the entry stab_of_node: ST4 with a zero edge, else ST5; s0, s1 read at var + 1. */
static uint64_t
stab_dispatch(uint32_t var, LIMDD low, LIMDD high, uint64_t s0, uint64_t s1)
{
    assert(!limdd_edge_is_zero(low) || !limdd_edge_is_zero(high));
    if (limdd_edge_is_zero(low)) return glimdd_stab_dead(var, s1, true);
    if (limdd_edge_is_zero(high)) return glimdd_stab_dead(var, s0, false);
    return glimdd_stab_pair(var, s0, s1);
}

/* The store of the node t from its children's, read at var + 1: ST3 lifts over what an edge skips. */
static uint64_t
node_compute(LIMDD_TARG t)
{
    const uint32_t var = limdd_node_var(t);
    const LIMDD low = limdd_node_low(t), high = limdd_node_high(t);
    const uint64_t s0 = limdd_edge_is_zero(low) ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(low));
    const uint64_t s1 = limdd_edge_is_zero(high) ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(high));
    return stab_dispatch(var, low, high, s0, s1);
}

/* With X: whether the node's flags hold KT_0 and rho, which together say that its store is trivial (design_m4.md 2.2). */
static inline bool
node_kt0_rho_x(LIMDD_TARG t)
{
    const uint32_t f = limdd_node_flags(t);
    return (f & 1u) != 0 && ((f >> (glimdd_session.k + 1)) & 1u) != 0;
}

/*
 * The store of the node t with X from its children's, read at var + 1 (milestone M4's ST1X, design_m4.md 2.2): ST3X
 * for the children, then ST4X with a zero edge, else NodeStab with the high label and whether both edges have one
 * target. Not node_compute, whose ST5 ignores the label and lifts a store where both edges have one target.
 */
static uint64_t
node_compute_x(LIMDD_TARG t)
{
    const uint32_t var = limdd_node_var(t);
    const LIMDD low = limdd_node_low(t), high = limdd_node_high(t);
    const bool zl = limdd_edge_is_zero(low), zh = limdd_edge_is_zero(high);
    assert(!zl || !zh);
    const bool same = !zl && !zh && limdd_target(low) == limdd_target(high);
    const uint64_t s0 = zl ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(low));
    const uint64_t s1 = zh ? GLIMDD_STAB_TRIVIAL : same ? s0 : glimdd_stab_at(var + 1, limdd_target(high));
    if (zh) return glimdd_stab_dead_x(var, s0, false);
    if (zl) return glimdd_stab_dead_x(var, s1, true);
    return glimdd_node_stab_x(var, s0, s1, limdd_label(high), same);
}

uint64_t
glimdd_node_stab(LIMDD_TARG t)
{
    if (t == LIMDD_TERMINAL) return GLIMDD_STAB_TRIVIAL;
    if (glimdd_session.x) {
        if (node_kt0_rho_x(t)) {
            /* KT_0 and rho imply Stab = {I}; a Debug build computes the store on the X path to check the bits. */
            assert(node_compute_x(t) == GLIMDD_STAB_TRIVIAL);
            GLIMDD_XCOUNT(flag_trivial_x);
            return GLIMDD_STAB_TRIVIAL;
        }
    } else if (glimdd_tbit(t, 0)) {
        /* KT_0 implies T_0, a trivial store; a Debug build computes the store to check the bit. */
        assert(node_compute(t) == GLIMDD_STAB_TRIVIAL);
        return GLIMDD_STAB_TRIVIAL;
    }
    uint64_t h = limdd_node_stab_raw(t);
    if (h != 0) {
        /* Pairs with the release fence below: the cells of h are read after their writes. */
        atomic_thread_fence(memory_order_acquire);
        GLIMDD_MARK_TAKE(GLIMDD_MARK_NODE_STAB, t, 0, 0, 0);
        return h;
    }
    /* The children's stores first, before any frame is open: a recursion at most n deep. */
    h = glimdd_session.x ? node_compute_x(t) : node_compute(t);
    /*
     * A relaxed store: every worker that races here computes the same canonical handle. The fence
     * before it orders the cells of h, which this worker made or found, before the handle, for a
     * worker that reads the handle above and then reads the cells.
     */
    atomic_thread_fence(memory_order_release);
    GLIMDD_MARK_GIVE(GLIMDD_MARK_NODE_STAB, t, 0, 0, 0);
    limdd_node_set_stab_raw(t, h);
    return h;
}

uint64_t
glimdd_stab_at(uint32_t level, LIMDD_TARG t)
{
    if (glimdd_session.x) {
        /*
         * ST3X (design_m4.md 2.4): the flags answer only for a node read at its own level, as a lift holds X on each
         * level it adds (lem:tlift); the leaf's trivial group and every other store are lifted by ST2X, 1 included.
         */
        const uint32_t lev = limdd_level(t);
        assert(level <= lev);
        uint64_t h = GLIMDD_STAB_TRIVIAL;
        if (t != LIMDD_TERMINAL) {
            if (level == lev && node_kt0_rho_x(t)) {
                GLIMDD_XCOUNT(flag_trivial_x);
                return GLIMDD_STAB_TRIVIAL;
            }
            h = glimdd_node_stab(t);
        }
        return glimdd_stab_extend_x(h, level, lev);
    }
    /* The note's lem:tlift: the lifts of a node keep its T_0; the leaf's group is trivial too. */
    if (glimdd_tbit(t, 0)) return GLIMDD_STAB_TRIVIAL;
    const uint32_t lev = limdd_level(t);
    assert(level <= lev);
    return glimdd_stab_extend_diag(glimdd_node_stab(t), level, lev);
}

uint64_t
glimdd_stab_of_node_diag(uint32_t var, LIMDD lo, LIMDD hi, uint64_t s0, uint64_t s1)
{
    /* KT_0 of the node (var, lo, hi), as trivially_trivial gives it; else ST1's dispatch. */
    if (glimdd_trivially_trivial_diag(var, lo, hi)) return GLIMDD_STAB_TRIVIAL;
    return stab_dispatch(var, lo, hi, s0, s1);
}
