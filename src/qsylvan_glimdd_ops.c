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
 * Reading a diagram of the generalised LIMDD, qsylvan_glimdd_ops.h, as step T6 of milestone M3 landed it
 * (design_m3.md 4): the cofactors of an edge (RD1), its squared norm (RD3) and the probability that a qubit
 * reads 1 (RD4). With X in the group the cofactors and the norm are M3's as they stand, and the probability
 * also reads the label's bit flip at the qubit since milestone M4's step U7 (design_m4.md 4, RD4X), in lines
 * that run only in a session with X.
 * Plain functions: no Lace call, no scratch frame of their own, no state of their own. The norm
 * of a node and the probability mass of a qubit below it are kept in Sylvan's operation cache, under
 * CACHE_GLIMDD_NORMSQ, keyed on the node alone: L2 is fixed for a session, and a label changes no modulus but
 * its scalar's. Under ThreadSanitizer each put gives, and each hit takes, the mark of its key, as for M3's other
 * cache entries (canon.h). What a hit hands over is a double, through which nothing is read, so these marks
 * order nothing that ThreadSanitizer would report without them: they keep one rule for every entry of M3's.
 */

#include <assert.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_ops.h"
#include "sylvan_edge_weights.h"

/* M3 makes cells only through M1's makenode and M2's interning routines (design 7.4). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* --- RD1: the cofactors ---------------------------------------------------------------------- */

/*
 * The label l on the edge c: one target under the product of the two maps. A zero factor gives the zero
 * edge, and so does a product the weight table merges with 0, as a zero label on a live target would break
 * M1's encoding of the zero edge (its target the terminal). The identity changes nothing.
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
 * The note's lem:split: a label l on the qubits var .. n - 1 is ctl_var(gt) X_var^flip (I (x) A'), gt a
 * diagonal label of D_{k-1} on the qubits below var, and the group's split returns lo = A' and hi = gt A'.
 * Read on a node at var, whose state is |0>|c0> + |1>|c1>, the bit flip exchanges the two halves first, so
 * the cofactors are lo c_flip and hi c_(1 - flip). Read on an edge that skips var, the level holds |0> + |1>,
 * which the flip leaves as it is (lem:orbit), so they are lo and hi on the edge's own target. In the diagonal
 * family gt carries the digits of l on the sets that hold var with other qubits, and the phase on {var}, so
 * at k >= 1 the two halves differ even without X. Under L2 a node denotes its children times its factor, and a
 * skipped level (|0> + |1>) / sqrt 2: both halves take the same real factor.
 */
void
glimdd_cofactors(LIMDD e, uint32_t var, LIMDD *low, LIMDD *high)
{
    if (limdd_edge_is_zero(e)) {
        *low = *high = limdd_zero_edge();
        return;
    }
    const limdd_group_t *const G = limdd_group;
    assert(G->split != NULL && "the cofactors of glimdd read the session's split (a glimdd session)");
    const LIMDD_TARG t = limdd_target(e);
    const uint32_t lev = limdd_level(t);
    assert(var < limdd_level(LIMDD_TERMINAL) && "no cofactors below the last qubit");
    assert(lev >= var && "an edge may skip levels, never climb them");
    const LIMDD_LIM l = limdd_label(e);
#ifndef NDEBUG
    {
        /* The label acts on var .. n - 1: its least qubit is var or after it (255: the identity body). */
        uint32_t top, nnz;
        bool has_x, has_low;
        glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
        assert((top == 255 || top >= var) && "a label read at var acts on no qubit above var");
    }
#endif
    bool flip = false;
    LIMDD_LIM lo = LIMDD_LIM_ZERO, hi = LIMDD_LIM_ZERO;
    G->split(l, var, &flip, &lo, &hi);
    LIMDD x0, x1;
    double f;
    if (lev > var) {
        /* The level is skipped: lo and hi on the edge's own target, whatever the flip. */
        x0 = lo == LIMDD_LIM_ZERO ? limdd_zero_edge() : limdd_bundle(lo, t);
        x1 = hi == LIMDD_LIM_ZERO ? limdd_zero_edge() : limdd_bundle(hi, t);
        f = M_SQRT1_2;
    } else {
        /* A node at var: its two edges, exchanged by the flip, under lo and hi. */
        const LIMDD c0 = limdd_node_low(t), c1 = limdd_node_high(t);
        x0 = lim_times_edge(lo, flip ? c1 : c0);
        x1 = lim_times_edge(hi, flip ? c0 : c1);
        f = limdd_l2_on ? limdd_l2_node_factor(t) : 1.0;
    }
    if (limdd_l2_on) {
        x0 = limdd_scale_real(x0, f);
        x1 = limdd_scale_real(x1, f);
    }
    *low = x0;
    *high = x1;
}

/* --- RD3 and RD4: the norm and the probability of a qubit --------------------------------------- */

/*
 * A label is its scalar lambda times a unitary, D(d) X^x, so the squared norm of an edge read at var is
 * |lambda|^2 times that of its target, read with the levels the edge skips: each holds |0> + |1>, of squared
 * norm 2, or (|0> + |1>) / sqrt 2 under L2, of squared norm 1. A node's squared norm is its factor squared
 * (1 but under L2) times the sum of its two edges' squared norms, read at the level below it, and the
 * terminal's is 1. The value of a node is cached under the key (t, 0, 0); the probability mass of the qubit j
 * below or at the node under (t, j + 1, 0). |lambda|^2 is read through the double image of the weight: on exact
 * weights with large coefficients it is noise, which design 4 accepts for a unitary circuit's values.
 */

/* A double kept in a word of Sylvan's operation cache. */
typedef union {
    double d;
    uint64_t u;
} ops_word_t;

/* |lambda|^2, the squared modulus of the label's scalar. */
static inline double
ops_scalar_sq(LIMDD_LIM l)
{
    const complex_t w = weight_as_complex(limdd_group->weight(l));
    const double re = (double)w.r, im = (double)w.i;
    return re * re + im * im;
}

/* 2^(lev - var), the squared norm of the levels an edge read at var skips to reach lev; 1 under L2. */
static inline double
ops_skipped(uint32_t lev, uint32_t var)
{
    return limdd_l2_on ? 1.0 : ldexp(1.0, (int)(lev - var));
}

/* The square of the node's L2 factor, 1 but under L2. */
static inline double
ops_factor_sq(LIMDD_TARG t)
{
    if (!limdd_l2_on) return 1.0;
    const double f = limdd_l2_node_factor(t);
    return f * f;
}

static double node_norm_sq(LIMDD_TARG t);

/* The squared norm of the edge e read at var. */
static double
norm_sq(LIMDD e, uint32_t var)
{
    if (limdd_edge_is_zero(e)) return 0.0;
    const LIMDD_TARG t = limdd_target(e);
    const uint32_t lev = limdd_level(t);
    assert(lev >= var && "an edge may skip levels, never climb them");
    return ops_skipped(lev, var) * ops_scalar_sq(limdd_label(e)) * node_norm_sq(t);
}

/* The squared norm of the state node t denotes on the qubits from its level on. */
static double
node_norm_sq(LIMDD_TARG t)
{
    if (t == LIMDD_TERMINAL) return 1.0;
    ops_word_t c;
    if (cache_get3(CACHE_GLIMDD_NORMSQ, t, 0, 0, &c.u)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_NORMSQ, t, 0, 0, 0);
        return c.d;
    }
    const uint32_t lev = limdd_level(t);
    c.d = ops_factor_sq(t) * (norm_sq(limdd_node_low(t), lev + 1) + norm_sq(limdd_node_high(t), lev + 1));
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_NORMSQ, t, 0, 0, 0);
    cache_put3(CACHE_GLIMDD_NORMSQ, t, 0, 0, c.u);
    return c.d;
}

double
glimdd_norm_squared(LIMDD e)
{
    return norm_sq(e, 0);
}

static double node_prob_one(LIMDD_TARG t, uint32_t qubit);

/*
 * The mass on the basis states whose qubit reads 1 of e's state, e read at var. A diagonal label changes no
 * modulus, so only its scalar counts and the edge's halves are never formed: a qubit the edge skips holds half
 * of the edge's mass, as each half of |0> + |1> has the same modulus; otherwise the target decides, with the
 * same power of the skipped levels and |lambda|^2 as the norm. With X (milestone M4, design_m4.md 4, RD4X) the
 * label is lambda D(d) X^x: its bit flip at the qubit sends each basis state of the target's with that qubit 0
 * to one with it 1 and back, so the target's mass on the other half is what counts, its squared norm less its
 * own share, both with the node's factor squared. A flip on a qubit the edge skips leaves |0> + |1> as it is,
 * and one on another qubit moves mass only between basis states that agree on this one. The flip is the
 * edge's, never the node's: the cached values stay keyed on the node alone.
 */
static double
prob_one(LIMDD e, uint32_t var, uint32_t qubit)
{
    if (limdd_edge_is_zero(e)) return 0.0;
    const LIMDD_TARG t = limdd_target(e);
    const uint32_t lev = limdd_level(t);
    assert(lev >= var && "an edge may skip levels, never climb them");
    /* A skipped qubit, the terminal's case too (its level is n, past every qubit). */
    if (qubit < lev) return 0.5 * norm_sq(e, var);
    const LIMDD_LIM l = limdd_label(e);
    double p = node_prob_one(t, qubit);
    if (glimdd_session.x) {
        glimdd_xmask_t x;
        memset(&x, 0, sizeof(x));
        glimdd_lim_xmask(l, &x);
        if (glimdd_xmask_has(&x, qubit)) p = node_norm_sq(t) - p;
    }
    return ops_skipped(lev, var) * ops_scalar_sq(l) * p;
}

/*
 * The mass of node t's state, from its level on, on the basis states whose qubit reads 1, qubit at or after
 * the node's level: at the node's own qubit the high edge's squared norm, below it the masses of both edges,
 * each times the node's factor squared.
 */
static double
node_prob_one(LIMDD_TARG t, uint32_t qubit)
{
    assert(t != LIMDD_TERMINAL && limdd_level(t) <= qubit);
    ops_word_t c;
    if (cache_get3(CACHE_GLIMDD_NORMSQ, t, (uint64_t)qubit + 1, 0, &c.u)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_NORMSQ, t, (uint64_t)qubit + 1, 0, 0);
        return c.d;
    }
    const uint32_t lev = limdd_level(t);
    const LIMDD lo = limdd_node_low(t), hi = limdd_node_high(t);
    const double x = lev == qubit ? norm_sq(hi, lev + 1) : prob_one(lo, lev + 1, qubit) + prob_one(hi, lev + 1, qubit);
    c.d = ops_factor_sq(t) * x;
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_NORMSQ, t, (uint64_t)qubit + 1, 0, 0);
    cache_put3(CACHE_GLIMDD_NORMSQ, t, (uint64_t)qubit + 1, 0, c.u);
    return c.d;
}

double
glimdd_prob_qubit_one(LIMDD e, uint32_t qubit)
{
    /* With X too, since milestone M4's step U7: prob_one reads the label's bit flip at the qubit (design_m4.md 4, RD4X). */
    assert(qubit < limdd_level(LIMDD_TERMINAL) && "a qubit of the session");
    return prob_one(e, 0, qubit);
}
