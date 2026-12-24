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

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <sylvan_int.h>

#include "qsylvan_limdd_ops.h"
#include "qsylvan_limdd_profile.h"
#include "qsylvan_limdd_canon.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_gates.h"

LIMDD
limdd_scale(LIMDD e, EVBDD_WGT w)
{
    if (w == EVBDD_ZERO || limdd_edge_is_zero(e)) return limdd_zero_edge();
    if (w == EVBDD_ONE) return e;

    const LIMDD_LIM l = limdd_label(e);
    const EVBDD_WGT p = wgt_mul(limdd_lim_weight(l), w);
    if (p == EVBDD_ZERO) return limdd_zero_edge();     /* a float underflow; see lim_times_edge */
    return limdd_bundle(limdd_lim_make(limdd_lim_pauli(l), p), limdd_target(e));
}

/** `l` times the edge `e`, i.e. the same target under a composed map. */
static inline LIMDD
lim_times_edge(LIMDD_LIM l, LIMDD e)
{
    if (limdd_lim_is_identity(l)) return e;
    if (limdd_edge_is_zero(e) || limdd_lim_is_zero(l)) return limdd_zero_edge();
    /* On float weights a product of two small scalars can merge with zero,
     * and a zero label on a live target is not the zero edge: every test for
     * zero misses it, and the coset search asserts on it. */
    const LIMDD_LIM m = limdd_lim_mul(l, limdd_label(e));
    if (limdd_lim_is_zero(m)) return limdd_zero_edge();
    return limdd_bundle(m, limdd_target(e));
}

void
limdd_cofactors(LIMDD e, uint32_t var, LIMDD *low, LIMDD *high)
{
    if (limdd_edge_is_zero(e)) {
        *low = *high = limdd_zero_edge();
        return;
    }

    const LIMDD_TARG t = limdd_target(e);
    const uint32_t lev = limdd_level(t);
    assert(var < limdd_lims_nqubits() && "no cofactors below the last qubit");
    assert(lev >= var && "an edge may skip levels, never climb them");

    const LIMDD_LIM l = limdd_label(e);
    limdd_pauli_t p = limdd_lim_pauli(l);

    const limdd_pauli_op_t op = limdd_pauli_get(p, var);
    const bool px = (op & 2u) != 0;
    const bool pz = (op & 1u) != 0;

    /* What is left of the LIM once this qubit's Pauli is taken off it. It acts
     * on everything below and so multiplies into both branches. */
    limdd_pauli_set(&p, var, LIMDD_PAULI_I);
    const LIMDD_LIM rest = limdd_lim_make(p, limdd_lim_weight(l));

    /*
     * At a level the edge skips, both cofactors are the edge itself: the
     * level holds |0>+|1>, amplitude 1 on either branch. Feeding one edge
     * into both slots of the dispatch below then does exactly what this
     * level's Pauli does to |0>+|1> -- I and X give (V, V), Z gives (V, -V),
     * Y gives (-iV, iV) -- so the skipped case needs no code of its own.
     */
    const bool skip = lev > var;
    LIMDD x0 = skip ? limdd_bundle(rest, t) : lim_times_edge(rest, limdd_node_low(t));
    LIMDD x1 = skip ? x0                    : lim_times_edge(rest, limdd_node_high(t));
    if (limdd_l2_on) {
        /* A unit-norm node, or a skipped (|0>+|1>)/sqrt(2): both branches are
         * scaled alike, so the dispatch below is unaffected. */
        const double f = skip ? M_SQRT1_2 : limdd_l2_node_factor(t);
        x0 = limdd_scale_real(x0, f);
        x1 = skip ? x0 : limdd_scale_real(x1, f);
    }

    if (!px && !pz) {            /* I */
        *low = x0;
        *high = x1;
    } else if (!px && pz) {      /* Z: |1> picks up a minus */
        *low = x0;
        *high = limdd_scale(x1, EVBDD_MIN_ONE);
    } else if (px && !pz) {      /* X: the branches swap */
        *low = x1;
        *high = x0;
    } else {                     /* Y = iXZ: swap, and the two halves differ
                                  * by more than a sign -- -i below, +i above */
        *low = limdd_scale(x1, limdd_wgt_i_pow(3));
        *high = limdd_scale(x0, limdd_wgt_i_pow(1));
    }
}

/*
 * The controls of a gate as a list of qubits, not a mask. A 64-bit mask stops
 * at qubit 63, and a shift by 64 or more is undefined: on ARM and x86-64 it
 * wrapped around, so that on 70 or 80 qubits a gate kept the Pauli of the
 * wrong qubit and a control at qubit 66 controlled on qubit 2. A list holds at
 * most four distinct qubits, each plus one in 16 bits, in increasing order
 * from the low bits, so the first is the control nearest the root. The empty
 * list is 0.
 */
#define CTL_BITS 16
#define CTL_MASK ((UINT64_C(1) << CTL_BITS) - 1)
#define CTL_MAX  (64 / CTL_BITS)

static_assert(LIMDD_MAX_QUBITS <= CTL_MASK,
              "a control list keeps each qubit plus one in CTL_BITS bits");

static inline uint32_t ctl_first(uint64_t c) { return (uint32_t)(c & CTL_MASK) - 1; }
static inline uint64_t ctl_rest(uint64_t c)  { return c >> CTL_BITS; }
static inline uint64_t ctl_one(uint32_t q)   { return (uint64_t)q + 1; }

uint64_t
limdd_control_list(const uint32_t *qubits, uint32_t k)
{
    /* Insertion into q[], which stays sorted. A qubit named twice counts once,
     * as it did in a mask, so `ccz a,a,b` is a CZ and its diagram canonical. */
    uint32_t q[CTL_MAX];
    uint32_t m = 0;
    for (uint32_t i = 0; i < k; i++) {
        const uint32_t x = qubits[i];
        assert(x < LIMDD_MAX_QUBITS);
        uint32_t j = m;
        while (j > 0 && q[j - 1] > x) j--;
        if (j > 0 && q[j - 1] == x) continue;
        /* Not an assertion: q[] would overflow in a release build, and
         * limdd_cgate took any number of controls while they were a mask. */
        if (m == CTL_MAX) {
            fprintf(stderr, "sylvan: a LIMDD gate takes at most %d controls\n", CTL_MAX);
            exit(1);
        }
        for (uint32_t l = m; l > j; l--) q[l] = q[l - 1];
        q[j] = x;
        m++;
    }
    uint64_t c = 0;
    for (uint32_t i = m; i-- > 0; ) c = (c << CTL_BITS) | ctl_one(q[i]);
    return c;
}

/** A control mask, qubits below 64 only, as a list. */
static uint64_t
ctl_from_mask(uint64_t m)
{
    uint32_t q[64];
    uint32_t k = 0;
    for (; m != 0; m &= m - 1) q[k++] = (uint32_t)__builtin_ctzll(m);
    return limdd_control_list(q, k);
}

/*
 * A gate jumps over levels an edge skips by moving the label's entries there
 * out of the recursion: they act on qubits the gate does not touch, so they
 * commute with it and can wait outside, and leaving them in would hand
 * makeedge children whose labels act above their own level. lim_split_gate,
 * below, does this for every qubit the gate does not act on, and the scalar.
 */

/**
 * `e` with every part of its label a gate cannot tell apart moved out:
 * the scalar, and the Pauli entries on every qubit other than the target and
 * the `controls` (a control list, 0 for none). What stays on the edge is the
 * Pauli on those qubits with scalar one; `*outer` is the rest, and
 * outer . result is the gate applied to e.
 *
 * A gate on qubits Q commutes with a Pauli on qubits outside Q, and with a
 * scalar, so U(c P_Q P_rest |v>) = c P_rest U(P_Q |v>). The two parts act
 * on disjoint qubits, so splitting the word needs no phase. The cache then
 * sees one entry per node and Pauli on Q, at most 4^|Q|, where it saw one per
 * edge.
 *
 * The scalar comes out on exact weights, and on floats under the hybrid rule,
 * which merges relative to a weight's size. Under the absolute rule taking it
 * out and putting it back changes the order of the multiplications, so the
 * rounding, so which weights merge: the eager LIMDD of a 25-gate circuit then
 * differed from the deferred one rebuilt (test_limdd_ops, complex weights),
 * where the Paulis alone moved changed nothing.
 */
static inline LIMDD
lim_split_gate(LIMDD e, uint64_t controls, uint32_t target, LIMDD_LIM *outer)
{
    const LIMDD_LIM l = limdd_label(e);
    limdd_pauli_t rest = limdd_lim_pauli(l);
    limdd_pauli_t kept = limdd_pauli_identity();
    limdd_pauli_set(&kept, target, limdd_pauli_get(rest, target));
    limdd_pauli_set(&rest, target, LIMDD_PAULI_I);
    for (uint64_t c = controls; c != 0; c = ctl_rest(c)) {
        const size_t q = ctl_first(c);
        limdd_pauli_set(&kept, q, limdd_pauli_get(rest, q));
        limdd_pauli_set(&rest, q, LIMDD_PAULI_I);
    }
    const EVBDD_WGT w = limdd_lim_weight(l);
    const bool out_scalar = (sylvan_get_edge_weight_type() == WGT_QISQ2) || sylvan_edge_weights_merge_is_relative();
    if (limdd_pauli_is_identity(rest) && (w == EVBDD_ONE || !out_scalar)) {
        *outer = LIMDD_LIM_IDENTITY;
        return e;
    }
    *outer = limdd_lim_make(rest, out_scalar ? w : EVBDD_ONE);
    return limdd_bundle(limdd_lim_make(kept, out_scalar ? EVBDD_ONE : w), limdd_target(e));
}

/* --- addition ------------------------------------------------------------ */

TASK_IMPL_3(LIMDD, limdd_plus, LIMDD, a, LIMDD, b, uint32_t, var)
{
    /* Join a collection another worker has opened, or open one if a table is
     * nearly full. Here rather than between gates: a single gate can mint
     * millions of intermediates, and this is the only point inside one where
     * stopping is safe -- everything live is on the reference stacks. */
    sylvan_gc_test();
    if (limdd_edge_is_zero(a)) return b;
    if (limdd_edge_is_zero(b)) return a;

    const uint32_t nqubits = (uint32_t)limdd_lims_nqubits();
    if (var == nqubits) {
        /* Both are scalars on the terminal; no Pauli is left to act. */
        assert(limdd_target(a) == LIMDD_TERMINAL);
        assert(limdd_target(b) == LIMDD_TERMINAL);
        const EVBDD_WGT w = wgt_add(limdd_lim_weight(limdd_label(a)),
                                    limdd_lim_weight(limdd_label(b)));
        if (w == EVBDD_ZERO) return limdd_zero_edge();
        return limdd_bundle(limdd_lim_make(limdd_pauli_identity(), w),
                            LIMDD_TERMINAL);
    }

    /*
     * Addition commutes, so fix an order; then divide the first label out, so
     * that A|u> + B|v> and (cA)|u> + (cB)|v> share a cache entry instead of
     * occupying two.
     */
    if (a > b) { const LIMDD t = a; a = b; b = t; }

    const LIMDD_LIM A = limdd_label(a);
    const LIMDD na = limdd_bundle(LIMDD_LIM_IDENTITY, limdd_target(a));
    /* A^-1 B, through the inverse as the canonical form takes its quotients:
     * a single division rounds differently, and on floats that alone moved
     * results across the benchmark (more wrong runs, larger diagrams). Only
     * when the inverse of A is merged with 0 -- a label above 1/tolerance,
     * which would drop b from the sum -- is it taken in one division. */
    const LIMDD_LIM Ainv = limdd_lim_inverse(A);
    const LIMDD_LIM Bq = limdd_lim_is_zero(Ainv) ? limdd_lim_ldiv(A, limdd_label(b))
                                                 : limdd_lim_mul(Ainv, limdd_label(b));
    const LIMDD nb = limdd_lim_is_zero(Bq) ? limdd_zero_edge()
                                           : limdd_bundle(Bq, limdd_target(b));

    /*
     * cache_get3 ORs its second argument into the operation id, so a LIMDD
     * edge cannot go there: its LIM index occupies bits 32..63, which covers
     * where the id lives, and operations would collide in each other's entries. The
     * two edges therefore go in the key slots, which are compared at full
     * width, and `var` -- small -- rides in the id.
     *
     * `var` is part of the key because the operands do not determine it:
     * (I->terminal) + (I->terminal) is 2 at level n and 2 |+>^(n-k) at level
     * k. Addition is the one operation whose level is genuinely context.
     */
    LIMDD res;
    if (cache_get3(CACHE_LIMDD_PLUS, var, na, nb, &res)) {
        return lim_times_edge(A, res);
    }

    LIMDD a0, a1, b0, b1;
    limdd_cofactors(na, var, &a0, &a1);
    limdd_cofactors(nb, var, &b0, &b1);

    /* The four cofactors are live across the recursion, and so is the branch
     * result until makeedge has consumed it. A collection may run inside
     * either call, and only these stacks tell it so. */
    limdd_refs_push(a0); limdd_refs_push(a1);
    limdd_refs_push(b0); limdd_refs_push(b1);
    limdd_refs_spawn(SPAWN(limdd_plus, a1, b1, var + 1));
    const LIMDD lo = CALL(limdd_plus, a0, b0, var + 1);
    limdd_refs_push(lo);
    const LIMDD hi = limdd_refs_sync(SYNC(limdd_plus));
    limdd_refs_push(hi);

    res = limdd_makeedge(var, lo, hi);
    limdd_refs_pop(6);
    cache_put3(CACHE_LIMDD_PLUS, var, na, nb, res);

    return lim_times_edge(A, res);
}

/* --- the low-level operations ------------------------------------------- */

/*
 * The scalar of a label factors out of the product and of restriction and
 * projection, which are linear, so they are memoised on edges whose label
 * has scalar one and the scalars are multiplied back on: c e and e share an
 * entry. (The sum goes further and divides the whole first label out, Pauli
 * and all; the product cannot, since a Pauli's translation acts on each
 * factor separately.) A scaled edge need not be reduced, so the public
 * macros reduce the root once, on the way out, as limdd_plus does.
 */
static inline LIMDD
unit_scalar(LIMDD e, EVBDD_WGT *w)
{
    const LIMDD_LIM l = limdd_label(e);
    *w = limdd_lim_weight(l);
    if (*w == EVBDD_ONE) return e;
    return limdd_bundle(limdd_lim_make(limdd_lim_pauli(l), EVBDD_ONE), limdd_target(e));
}

TASK_IMPL_3(LIMDD, limdd_times, LIMDD, a, LIMDD, b, uint32_t, var)
{
    sylvan_gc_test();
    if (limdd_edge_is_zero(a) || limdd_edge_is_zero(b)) return limdd_zero_edge();

    const uint32_t nqubits = (uint32_t)limdd_lims_nqubits();
    if (var == nqubits) {
        assert(limdd_target(a) == LIMDD_TERMINAL && limdd_target(b) == LIMDD_TERMINAL);
        const EVBDD_WGT w = wgt_mul(limdd_lim_weight(limdd_label(a)),
                                    limdd_lim_weight(limdd_label(b)));
        if (w == EVBDD_ZERO) return limdd_zero_edge();
        return limdd_bundle(limdd_lim_make(limdd_pauli_identity(), w), LIMDD_TERMINAL);
    }

    /*
     * The product commutes, so one order. Unlike the sum, the labels cannot
     * be divided out: a Pauli's translation acts on each factor separately,
     * (P u)(Q v) is not a label times u v, so the memo is on the two edges
     * as they are, and on the level for the reason limdd_plus gives.
     */
    EVBDD_WGT wa, wb;
    a = unit_scalar(a, &wa);
    b = unit_scalar(b, &wb);
    const EVBDD_WGT w = wgt_mul(wa, wb);
    if (a > b) { const LIMDD t = a; a = b; b = t; }
    LIMDD res;
    if (cache_get3(CACHE_LIMDD_TIMES, var, a, b, &res)) return limdd_scale(res, w);

    LIMDD a0, a1, b0, b1;
    limdd_cofactors(a, var, &a0, &a1);
    limdd_cofactors(b, var, &b0, &b1);
    limdd_refs_push(a0); limdd_refs_push(a1);
    limdd_refs_push(b0); limdd_refs_push(b1);
    limdd_refs_spawn(SPAWN(limdd_times, a1, b1, var + 1));
    const LIMDD lo = CALL(limdd_times, a0, b0, var + 1);
    limdd_refs_push(lo);
    const LIMDD hi = limdd_refs_sync(SYNC(limdd_times));
    limdd_refs_push(hi);
    res = limdd_makeedge(var, lo, hi);
    limdd_refs_pop(6);
    cache_put3(CACHE_LIMDD_TIMES, var, a, b, res);
    return limdd_scale(res, w);
}

LIMDD
limdd_reduce_root(LIMDD e, uint32_t var)
{
    if (limdd_edge_is_zero(e) || !limdd_get_high_determinism() || limdd_canon_is_lazy()) return e;
    return limdd_edge_canonical(var, e);
}

LIMDD
limdd_negate(LIMDD e)
{
    return limdd_reduce_root(limdd_scale(e, EVBDD_MIN_ONE), 0);
}

/*
 * Restriction and projection take the cofactors at every level down to q,
 * since a label may act on x_q with a Z even where the edge skips q, and
 * rebuild above q with makeedge; at q the restriction puts the chosen
 * cofactor on both sides, and the projection puts zero on the other.
 */
static inline uint64_t
qb_key(uint32_t q, int b)
{
    return ((uint64_t)q << 1) | (uint64_t)(b & 1);
}

TASK_IMPL_4(LIMDD, limdd_restrict, LIMDD, e, uint32_t, q, int, b, uint32_t, var)
{
    sylvan_gc_test();
    if (limdd_edge_is_zero(e)) return e;
    assert(var <= q);
    EVBDD_WGT w;
    e = unit_scalar(e, &w);
    LIMDD res;
    if (cache_get3(CACHE_LIMDD_RESTRICT, var, e, qb_key(q, b), &res)) return limdd_scale(res, w);

    LIMDD e0, e1;
    limdd_cofactors(e, var, &e0, &e1);
    limdd_refs_push(e0); limdd_refs_push(e1);
    if (var == q) {
        /*
         * Reduced first: makeedge passes an edge with two equal children
         * through as it is, which is right for an edge out of makeedge and
         * not for a cofactor, whose label is the parent's pushed down with
         * no search for its class. Unreduced, the same state came back
         * under two labels, 11 times in 1080 (test_lowlevel_ops). Not done
         * in makeedge itself: on float weights reducing an edge that is
         * reduced already is not the identity, and it widened the LIMDD
         * of a 12-qubit Clifford+4T state past 2^t (test_limdd_structure).
         */
        const LIMDD g = limdd_reduce_root(b ? e1 : e0, var + 1);
        res = limdd_makeedge(var, g, g);
        limdd_refs_pop(2);
    } else {
        limdd_refs_spawn(SPAWN(limdd_restrict, e1, q, b, var + 1));
        const LIMDD lo = limdd_refs_push(CALL(limdd_restrict, e0, q, b, var + 1));
        const LIMDD hi = limdd_refs_push(limdd_refs_sync(SYNC(limdd_restrict)));
        res = limdd_makeedge(var, lo, hi);
        limdd_refs_pop(4);
    }
    cache_put3(CACHE_LIMDD_RESTRICT, var, e, qb_key(q, b), res);
    return limdd_scale(res, w);
}

TASK_IMPL_4(LIMDD, limdd_project, LIMDD, e, uint32_t, q, int, b, uint32_t, var)
{
    sylvan_gc_test();
    if (limdd_edge_is_zero(e)) return e;
    assert(var <= q);
    EVBDD_WGT w;
    e = unit_scalar(e, &w);
    LIMDD res;
    if (cache_get3(CACHE_LIMDD_PROJECT, var, e, qb_key(q, b), &res)) return limdd_scale(res, w);

    LIMDD e0, e1;
    limdd_cofactors(e, var, &e0, &e1);
    limdd_refs_push(e0); limdd_refs_push(e1);
    if (var == q) {
        res = b ? limdd_makeedge(var, limdd_zero_edge(), e1)
                : limdd_makeedge(var, e0, limdd_zero_edge());
        limdd_refs_pop(2);
    } else {
        limdd_refs_spawn(SPAWN(limdd_project, e1, q, b, var + 1));
        const LIMDD lo = limdd_refs_push(CALL(limdd_project, e0, q, b, var + 1));
        const LIMDD hi = limdd_refs_push(limdd_refs_sync(SYNC(limdd_project)));
        res = limdd_makeedge(var, lo, hi);
        limdd_refs_pop(4);
    }
    cache_put3(CACHE_LIMDD_PROJECT, var, e, qb_key(q, b), res);
    return limdd_scale(res, w);
}

LIMDD
limdd_local_matvec(LIMDD e, const EVBDD_WGT *M, const uint32_t *qubits, uint32_t k,
                   uint32_t nqubits)
{
    (void)nqubits;
    const uint32_t dim = 1u << k;
    LIMDD *vc = malloc(dim * sizeof(LIMDD));
    if (vc == NULL) { fprintf(stderr, "sylvan: out of memory in limdd_local_matvec\n"); exit(1); }

    /* every intermediate on the reference stack: each operation may join a
     * collection */
    for (uint32_t c = 0; c < dim; c++) {
        LIMDD r = e;
        for (uint32_t i = 0; i < k; i++)
            r = limdd_restrict(r, qubits[i], (int)((c >> (k - 1 - i)) & 1), 0);
        vc[c] = limdd_refs_push(r);
    }
    LIMDD out = limdd_refs_push(limdd_zero_edge());
    for (uint32_t r = 0; r < dim; r++) {
        LIMDD w = limdd_zero_edge();
        for (uint32_t c = 0; c < dim; c++) {
            const EVBDD_WGT m = M[(size_t)r * dim + c];
            if (m == EVBDD_ZERO) continue;
            limdd_refs_push(w);
            w = limdd_plus(w, limdd_scale(vc[c], m), 0);
            limdd_refs_pop(1);
        }
        for (uint32_t i = 0; i < k; i++) {
            limdd_refs_push(w);
            w = limdd_project(w, qubits[i], (int)((r >> (k - 1 - i)) & 1), 0);
            limdd_refs_pop(1);
        }
        limdd_refs_push(w);
        const LIMDD next = limdd_plus(out, w, 0);
        limdd_refs_pop(2);
        out = limdd_refs_push(next);
    }
    limdd_refs_pop(1 + (long)dim);
    free(vc);
    return out;
}

/* --- applying a gate ----------------------------------------------------- */

/**
 * The gate's four entries, as edge weights. Q-Sylvan keeps them in the same
 * table as amplitudes, which is what lets an exact backend stay exact: a gate
 * built from qisq2 literals composes with qisq2 amplitudes without rounding.
 */
static inline void
gate_entries(uint32_t gateid, EVBDD_WGT u[4])
{
    u[0] = gates[gateid][0];
    u[1] = gates[gateid][1];
    u[2] = gates[gateid][2];
    u[3] = gates[gateid][3];
}

TASK_IMPL_4(LIMDD, limdd_gate, LIMDD, e, uint32_t, gateid, uint32_t, target,
            uint32_t, nqubits)
{
    sylvan_gc_test();
    if (limdd_edge_is_zero(e)) return e;

    /*
     * The level to work at is the first one that matters: the target's own
     * node, or the gate's qubit if the edge skips it. Levels above that are
     * skipped and untouched by the gate, and the label's entries there are
     * hoisted out of the recursion (see below). This is also what keeps the
     * cache key sound without a level in it: `var` is a function of the edge
     * and the target, so equal keys mean equal work whatever level the caller
     * was at.
     */
    const uint32_t lev = limdd_level(limdd_target(e));
    const uint32_t var = lev < target ? lev : target;
    assert(var < nqubits);

    /*
     * The label is not divided out whole, as limdd_plus does: U(A|v>) is not
     * A(U|v>), since a gate and a Pauli on the same qubit do not commute (H
     * then X is not X then H). But the scalar and the Pauli on every other
     * qubit do commute with it, so those come out, and the cache is keyed on
     * the node and the Pauli at the target alone; lim_split_gate. This used
     * to hoist only the part above `var` and key on the rest of the edge.
     *
     * The gate and its target are small, so they ride in the operation id --
     * inside this op's own 2^40 block, which keeps it clear of its
     * neighbours. See the note in limdd_plus about why they cannot go in the
     * second argument.
     */
    assert(gateid < (1u << 20) && target < LIMDD_MAX_QUBITS);
    const uint64_t opid = CACHE_LIMDD_GATE | ((uint64_t)gateid << 20) | target;

    LIMDD_LIM outer;
    const LIMDD inner = lim_split_gate(e, 0, target, &outer);
    if (inner != e) return lim_times_edge(outer, CALL(limdd_gate, inner, gateid, target, nqubits));

    LIMDD res;
    if (cache_get3(opid, 0, e, 0, &res)) return res;

    LIMDD lo, hi;
    limdd_cofactors(e, var, &lo, &hi);

    if (var == target) {
        /*
         * At the target the two branches mix:
         *   new |0> component = u00*lo + u01*hi
         *   new |1> component = u10*lo + u11*hi
         */
        EVBDD_WGT u[4];
        gate_entries(gateid, u);

        const LIMDD a = limdd_scale(lo, u[0]);
        const LIMDD b = limdd_scale(hi, u[1]);
        const LIMDD c = limdd_scale(lo, u[2]);
        const LIMDD d = limdd_scale(hi, u[3]);

        limdd_refs_push(a); limdd_refs_push(b);
        limdd_refs_push(c); limdd_refs_push(d);
        limdd_refs_spawn(SPAWN(limdd_plus, c, d, var + 1));
        const LIMDD new_lo = CALL(limdd_plus, a, b, var + 1);
        limdd_refs_push(new_lo);
        const LIMDD new_hi = limdd_refs_sync(SYNC(limdd_plus));
        limdd_refs_push(new_hi);
        res = limdd_makeedge(var, new_lo, new_hi);
        limdd_refs_pop(6);
    } else {
        limdd_refs_push(lo); limdd_refs_push(hi);
        limdd_refs_spawn(SPAWN(limdd_gate, hi, gateid, target, nqubits));
        const LIMDD new_lo = CALL(limdd_gate, lo, gateid, target, nqubits);
        limdd_refs_push(new_lo);
        const LIMDD new_hi = limdd_refs_sync(SYNC(limdd_gate));
        limdd_refs_push(new_hi);
        res = limdd_makeedge(var, new_lo, new_hi);
        limdd_refs_pop(4);
    }

    cache_put3(opid, 0, e, 0, res);
    return res;
}

TASK_IMPL_5(LIMDD, limdd_cgate, LIMDD, e, uint32_t, gateid, uint64_t, control_mask,
            uint32_t, target, uint32_t, nqubits)
{
    return CALL(limdd_cgate_list, e, gateid, ctl_from_mask(control_mask), target, nqubits);
}

TASK_IMPL_5(LIMDD, limdd_cgate_list, LIMDD, e, uint32_t, gateid, uint64_t, controls,
            uint32_t, target, uint32_t, nqubits)
{
    sylvan_gc_test();
    if (controls == 0) return CALL(limdd_gate, e, gateid, target, nqubits);
    if (limdd_edge_is_zero(e)) return e;

    /*
     * Every control must sit above the target in the variable order. The
     * recursion fixes a control by descending into its |1> branch, so a
     * control BELOW the target is still unresolved when the target's two
     * branches have to be mixed -- and the mixing coefficient would then
     * depend on a qubit not yet examined. Q-Sylvan's QMDD has the same
     * restriction and falls back to building the gate as a matrix and doing a
     * matrix-vector product; LIMDD has no matrix representation yet.
     */
#ifndef NDEBUG
    for (uint64_t c = controls; c != 0; c = ctl_rest(c))
        assert(ctl_first(c) < target && "limdd_cgate needs every control above the target");
#endif

    /*
     * Work at the first level that matters: the target's node, or the
     * highest control if the edge skips it. A skipped control is a control
     * in superposition, and cofactoring it is exactly what entangles, so the
     * recursion has to stop there even though there is no node. As in
     * limdd_gate, `var` is a function of the key -- edge and controls -- so
     * the key needs no level of its own.
     */
    const uint32_t lev = limdd_level(limdd_target(e));
    const uint32_t top = ctl_first(controls);
    const uint32_t var = lev < top ? lev : top;
    assert(var < nqubits);

    /* As in limdd_gate, with the controls among the qubits the label keeps:
     * an X on a control changes which branch the gate acts on. */
    assert(gateid < (1u << 20) && target < LIMDD_MAX_QUBITS);
    const uint64_t opid = CACHE_LIMDD_CGATE | ((uint64_t)gateid << 20) | target;

    LIMDD_LIM outer;
    const LIMDD inner = lim_split_gate(e, controls, target, &outer);
    if (inner != e)
        return lim_times_edge(outer, CALL(limdd_cgate_list, inner, gateid, controls, target, nqubits));

    LIMDD res;
    if (cache_get3(opid, 0, e, controls, &res)) return res;

    LIMDD lo, hi;
    limdd_cofactors(e, var, &lo, &hi);

    if (var == top) {
        /* A control qubit: the |0> branch is untouched, and only the |1>
         * branch continues carrying the remaining controls. */
        limdd_refs_push(lo); limdd_refs_push(hi);
        const LIMDD new_hi = CALL(limdd_cgate_list, hi, gateid, ctl_rest(controls),
                                  target, nqubits);
        limdd_refs_push(new_hi);
        res = limdd_makeedge(var, lo, new_hi);
        limdd_refs_pop(3);
    } else {
        limdd_refs_push(lo); limdd_refs_push(hi);
        limdd_refs_spawn(SPAWN(limdd_cgate_list, hi, gateid, controls, target, nqubits));
        const LIMDD new_lo = CALL(limdd_cgate_list, lo, gateid, controls, target,
                                  nqubits);
        limdd_refs_push(new_lo);
        const LIMDD new_hi = limdd_refs_sync(SYNC(limdd_cgate_list));
        limdd_refs_push(new_hi);
        res = limdd_makeedge(var, new_lo, new_hi);
        limdd_refs_pop(4);
    }

    cache_put3(opid, 0, e, controls, res);
    return res;
}

/* --- controls on either side, and swap -------------------------------- */

/*
 * Both work on the whole state at the root, as sums of Pauli images. For a
 * Pauli word Q with Q^2 = I, e = (e + Qe)/2 + (e - Qe)/2 splits e into its
 * parts in the +1 and -1 eigenspaces of Q, and Q e is a label product, O(1).
 *
 *   controlled-U, control c, target t:   CU e = (e + Z_c e)/2 + U_t (e - Z_c e)/2
 *   swap of a and b:                    SWAP e = (e + Z_aZ_b e)/2 + X_aX_b (e - Z_aZ_b e)/2
 *
 * (the second since (I + ZZ)/2 + XX (I - ZZ)/2 = (I + XX + YY + ZZ)/2, as
 * XX ZZ = -YY). With U a Pauli the gate is three sums; otherwise U is one
 * gate applied to a single term. The reversed CNOT used to be four Hadamards
 * on the whole state around a forward one, and a swap three CNOTs, seven
 * gate calls: on random Clifford+T circuits these took most of the gate time
 * (swaps 60% and reversed CNOTs 12% on clifford_T_circuit_20_700), and the
 * Hadamards minted intermediates that filled the exact weight table.
 */

/** Q e for the Pauli word Q, at the root. */
static inline LIMDD
pauli_times(limdd_pauli_t q, LIMDD e)
{
    return lim_times_edge(limdd_lim_make(q, EVBDD_ONE), e);
}

/** (e + Q e) / 2 + V (e - Q e) / 2, V applied by `v_gate` to the second
 *  term: a Pauli word (`v_word`), or when v_gateid is not GATEID_I, that gate
 *  on qubit v_target. */
static LIMDD
pauli_split(LIMDD e, limdd_pauli_t q, limdd_pauli_t v_word, uint32_t v_gateid,
            uint32_t v_target, uint32_t nq)
{
    limdd_refs_push(e);
    const LIMDD qe   = limdd_refs_push(pauli_times(q, e));
    const LIMDD sum  = limdd_refs_push(limdd_plus(e, qe, 0));
    const LIMDD mqe  = limdd_refs_push(limdd_scale(qe, EVBDD_MIN_ONE));
    const LIMDD diff = limdd_refs_push(limdd_plus(e, mqe, 0));
    const LIMDD vd   = limdd_refs_push(v_gateid == GATEID_I ? pauli_times(v_word, diff)
                                                            : limdd_gate(diff, v_gateid, v_target, nq));
    const LIMDD r    = limdd_plus(sum, vd, 0);
    limdd_refs_pop(6);
    const EVBDD_WGT half = wgt_div(EVBDD_ONE, wgt_add(EVBDD_ONE, EVBDD_ONE));
    return limdd_reduce_root(limdd_scale(r, half), 0);
}

LIMDD
limdd_cgate_either(LIMDD e, uint32_t gateid, uint32_t control, uint32_t target,
                   uint32_t nqubits, bool *ok)
{
    *ok = true;
    if (control < target) return limdd_cgate_list(e, gateid, ctl_one(control),
                                                  target, nqubits);

    if (gateid == GATEID_Z) {
        /* CZ = diag(1,1,1,-1) is symmetric in its two qubits. */
        return limdd_cgate_list(e, GATEID_Z, ctl_one(target), control, nqubits);
    }

    /* The control below the target: a sum over Z_c's eigenspaces, above. */
    const limdd_pauli_t zc = limdd_pauli_single(control, LIMDD_PAULI_Z);
    if (gateid == GATEID_X)
        return pauli_split(e, zc, limdd_pauli_single(target, LIMDD_PAULI_X), GATEID_I, 0, nqubits);
    if (gateid == GATEID_Y)
        return pauli_split(e, zc, limdd_pauli_single(target, LIMDD_PAULI_Y), GATEID_I, 0, nqubits);
    return pauli_split(e, zc, limdd_pauli_identity(), gateid, target, nqubits);
}

LIMDD
limdd_swap(LIMDD e, uint32_t a, uint32_t b, uint32_t nqubits)
{
    if (a == b) return e;
    limdd_pauli_t zz = limdd_pauli_identity(), xx = limdd_pauli_identity();
    limdd_pauli_set(&zz, a, LIMDD_PAULI_Z); limdd_pauli_set(&zz, b, LIMDD_PAULI_Z);
    limdd_pauli_set(&xx, a, LIMDD_PAULI_X); limdd_pauli_set(&xx, b, LIMDD_PAULI_X);
    return pauli_split(e, zz, xx, GATEID_I, 0, nqubits);
}

/* --- states and probabilities -------------------------------------------- */

/* --- counting the live nodes --------------------------------------------- */

/*
 * The set of nodes a walk has met. It starts small and doubles at half full,
 * so its cost follows the diagram. Sized from the node table instead, it cost
 * a scan of the table's occupancy bitmap and a set four times the table's
 * occupancy on every call, which in the qasm runner with -c is every gate: on
 * a 20-qubit IQP circuit of 170 nodes at 2^25 buckets, 3.7 of 3.8 seconds.
 */
typedef struct {
    LIMDD_TARG *slot;
    size_t      cap;      /* power of two, at least twice `used` */
    size_t      used;
} seen_t;

static inline size_t
seen_slot(LIMDD_TARG t, size_t cap)
{
    return (size_t)((t * UINT64_C(0x9E3779B97F4A7C15)) & (cap - 1));
}

static bool
seen_init(seen_t *s)
{
    s->cap = 1024;
    s->used = 0;
    s->slot = calloc(s->cap, sizeof(LIMDD_TARG));
    return s->slot != NULL;
}

static void
seen_grow(seen_t *s)
{
    const size_t cap = s->cap << 1;
    LIMDD_TARG *slot = calloc(cap, sizeof(LIMDD_TARG));
    if (slot == NULL) { fprintf(stderr, "sylvan: out of memory counting LIMDD nodes\n"); exit(1); }
    for (size_t k = 0; k < s->cap; k++) {
        if (s->slot[k] == 0) continue;
        size_t i = seen_slot(s->slot[k], cap);
        while (slot[i] != 0) i = (i + 1) & (cap - 1);
        slot[i] = s->slot[k];
    }
    free(s->slot);
    s->slot = slot;
    s->cap = cap;
}

static bool
seen_add(seen_t *s, LIMDD_TARG t)
{
    if (2 * (s->used + 1) > s->cap) seen_grow(s);
    size_t i = seen_slot(t, s->cap);
    for (;;) {
        if (s->slot[i] == 0) { s->slot[i] = t; s->used++; return true; }
        if (s->slot[i] == t) return false;
        i = (i + 1) & (s->cap - 1);
    }
}

static void
count_rec(LIMDD e, seen_t *s)
{
    if (limdd_edge_is_zero(e)) return;
    const LIMDD_TARG t = limdd_target(e);
    if (t == LIMDD_TERMINAL) return;
    if (!seen_add(s, t)) return;
    count_rec(limdd_node_low(t), s);
    count_rec(limdd_node_high(t), s);
}

uint64_t
limdd_countnodes(LIMDD e)
{
    seen_t s;
    if (!seen_init(&s)) return 0;

    count_rec(e, &s);
    const uint64_t n = s.used;
    free(s.slot);
    return n;
}

/* --- what an inline LIM encoding would have to hold ----------------------- */

typedef struct {
    /* Indexed by qubit, so they must be sized by the qubit limit and not by
     * a literal 64. Kept as members rather than pointers so that the
     * memset(&st, 0, sizeof st) below still clears the counters. */
    uint64_t nodes[LIMDD_MAX_QUBITS];
    uint64_t support_sum[LIMDD_MAX_QUBITS];
    uint64_t support_max[LIMDD_MAX_QUBITS];
    uint64_t by_support[LIMDD_MAX_QUBITS + 1];
    uint64_t stab_uncomputed, stab_trivial;
    /* A group on n qubits has at most n generators, so n+1 buckets and a
     * slot for the overflow clamp. (2n is STAB_SCRATCH_ROWS, a bound on rows
     * handed to the reducer, which is a different quantity.) */
    uint64_t by_ngens[LIMDD_MAX_QUBITS + 2];
    uint64_t *handles; size_t nhandles, caphandles;
    LIMDD_LIM *lims;           /* distinct high LIMs seen */
    size_t    nlims, caplims;
    EVBDD_WGT *wgts;           /* distinct weights among live labels */
    size_t    nwgts, capwgts;
} lim_stats_t;

static void
lim_stats_rec(LIMDD e, seen_t *s, lim_stats_t *st, uint32_t nqubits)
{
    if (limdd_edge_is_zero(e)) return;
    const LIMDD_TARG t = limdd_target(e);
    if (t == LIMDD_TERMINAL) return;
    if (!seen_add(s, t)) return;

    const uint32_t var = limdd_node_var(t);
    const LIMDD high = limdd_node_high(t);
    st->nodes[var]++;

    {   /* the cached stabiliser group, read raw so nothing is computed here */
        const uint64_t g = limdd_node_stab_raw(t);
        if (g == 0) st->stab_uncomputed++;
        else if (limdd_stab_is_trivial(g)) st->stab_trivial++;
        else {
            const size_t k = limdd_stab_ngens(g);
            st->by_ngens[k <= LIMDD_MAX_QUBITS ? k : LIMDD_MAX_QUBITS + 1]++;
            bool fresh = true;
            for (size_t i = 0; i < st->nhandles; i++) if (st->handles[i] == g) { fresh = false; break; }
            if (fresh) {
                if (st->nhandles == st->caphandles) {
                    st->caphandles = st->caphandles ? st->caphandles * 2 : 1024;
                    st->handles = realloc(st->handles, st->caphandles * sizeof(uint64_t));
                }
                st->handles[st->nhandles++] = g;
            }
        }
    }

    if (!limdd_edge_is_zero(high)) {
        const LIMDD_LIM l = limdd_label(high);
        const limdd_pauli_t p = limdd_lim_pauli(l);
        const uint64_t sup = (uint64_t)limdd_pauli_weight(p);
        st->support_sum[var] += sup;
        if (sup > st->support_max[var]) st->support_max[var] = sup;

        bool fresh = true;
        for (size_t i = 0; i < st->nlims; i++) if (st->lims[i] == l) { fresh = false; break; }
        if (fresh) {
            if (st->nlims == st->caplims) {
                st->caplims = st->caplims ? st->caplims * 2 : 1024;
                st->lims = realloc(st->lims, st->caplims * sizeof(LIMDD_LIM));
            }
            st->lims[st->nlims++] = l;
            const EVBDD_WGT wv = limdd_lim_weight(l);
            bool wfresh = true;
            for (size_t i = 0; i < st->nwgts; i++)
                if (st->wgts[i] == wv) { wfresh = false; break; }
            if (wfresh) {
                if (st->nwgts == st->capwgts) {
                    st->capwgts = st->capwgts ? st->capwgts * 2 : 1024;
                    st->wgts = realloc(st->wgts, st->capwgts * sizeof(EVBDD_WGT));
                }
                st->wgts[st->nwgts++] = wv;
            }
            st->by_support[sup <= LIMDD_MAX_QUBITS ? sup : LIMDD_MAX_QUBITS]++;
        }
    }

    lim_stats_rec(limdd_node_low(t), s, st, nqubits);
    lim_stats_rec(high, s, st, nqubits);
}

void
limdd_report_lim_stats(FILE *out, LIMDD e, uint32_t nqubits)
{
    seen_t s;
    if (!seen_init(&s)) return;

    lim_stats_t st;
    memset(&st, 0, sizeof st);
    lim_stats_rec(e, &s, &st, nqubits);

    fprintf(out, "# level nodes mean_support max_support dense_bits_needed\n");
    uint64_t tot = 0, fit23 = 0;
    for (uint32_t v = 0; v < nqubits; v++) {
        if (st.nodes[v] == 0) continue;
        /* A high edge is read at v+1, so its Pauli is confined to v+1..n-1. */
        const uint32_t dense = 2u * (nqubits - v - 1);
        fprintf(out, "LIMSTAT %u %llu %.2f %llu %u\n", v,
                (unsigned long long)st.nodes[v],
                (double)st.support_sum[v] / (double)st.nodes[v],
                (unsigned long long)st.support_max[v], dense);
        tot += st.nodes[v];
        if (dense <= 23) fit23 += st.nodes[v];
    }
    fprintf(out, "LIMSTAT-TABLES pauli=%zu lim=%zu nodes=%zu stabcells=%zu\n",
            limdd_pauli_table_count(), limdd_lim_table_count(),
            limdd_node_table_count(), limdd_stab_table_count());
    fprintf(out, "LIMSTAT-TOTAL nodes=%llu fit_dense_23bit=%llu (%.1f%%) distinct_high_lims=%zu\n",
            (unsigned long long)tot, (unsigned long long)fit23,
            tot ? 100.0 * (double)fit23 / (double)tot : 0.0, st.nlims);
    fprintf(out, "LIMSTAT-WGT live_distinct=%zu interned_estimate=%llu\n",
            st.nwgts, (unsigned long long)wgt_table_entries_estimate());
    fprintf(out, "LIMSTAT-STAB uncomputed=%llu trivial=%llu nontrivial_distinct=%zu\n",
            (unsigned long long)st.stab_uncomputed, (unsigned long long)st.stab_trivial,
            st.nhandles);
    for (unsigned k = 0; k <= LIMDD_MAX_QUBITS + 1; k++) {
        if (st.by_ngens[k]) fprintf(out, "LIMGENS %u %llu\n", k, (unsigned long long)st.by_ngens[k]);
    }
    fprintf(out, "# distinct high LIMs by Pauli support\n");
    for (unsigned k = 0; k <= LIMDD_MAX_QUBITS; k++) {
        if (st.by_support[k]) fprintf(out, "LIMSUP %u %llu\n", k, (unsigned long long)st.by_support[k]);
    }

    limdd_prof_report(out);

    free(st.wgts);
    free(st.handles);
    free(st.lims);
    free(s.slot);
}

LIMDD
limdd_all_zero_state(uint32_t nqubits)
{
    LIMDD e = limdd_one_edge();
    for (int q = (int)nqubits - 1; q >= 0; q--) {
        e = limdd_makeedge((uint32_t)q, e, limdd_zero_edge());
    }
    return e;
}

/**
 * Sum of |amplitude|^2 over what `e` denotes.
 *
 * A LIM is a scalar times a Pauli, and a Pauli permutes the basis states up
 * to phases, so it keeps the norm: |c P v|^2 = |c|^2 |v|^2. The label is
 * therefore not pushed down: the walk is on nodes, memoised on the node alone,
 * and an edge only scales its node's norm. Memoised on the labelled edge
 * instead, as it was, the walk met every label product that reaches a node,
 * which on an IQP state of 40 qubits and 39 nodes took 27 s where the
 * simulation took 0.4 s, and more than 900 s at 50 qubits. The per-qubit
 * version below does push the label down, since an X on the qubit it
 * measures exchanges that qubit's branches, but only down to that qubit.
 */
static double node_norm_sq(LIMDD_TARG t, uint32_t nqubits);

static double
norm_sq(LIMDD e, uint32_t var, uint32_t nqubits)
{
    if (limdd_edge_is_zero(e)) return 0.0;

    /*
     * Every level the edge skips holds |0>+|1>, of squared norm 2, whatever
     * Pauli the label puts there -- all four send it to a vector of squared
     * norm 2. So the skipped levels contribute a power of two and nothing
     * else, and the walk resumes at the target's own level. Under L2 a
     * skipped level is (|0>+|1>)/sqrt(2), of squared norm 1.
     */
    const LIMDD_TARG t = limdd_target(e);
    const uint32_t lev = limdd_level(t);
    assert(lev >= var && lev <= nqubits);
    const double skipped = limdd_l2_on ? 1.0 : ldexp(1.0, (int)(lev - var));
    const complex_t w = weight_as_complex(limdd_lim_weight(limdd_label(e)));
    return skipped * (w.r * w.r + w.i * w.i) * node_norm_sq(t, nqubits);
}

/** The squared norm of what node `t` denotes, over the variables from its level down. */
static double
node_norm_sq(LIMDD_TARG t, uint32_t nqubits)
{
    if (t == LIMDD_TERMINAL) return 1.0;

    union { double d; uint64_t u; } conv;
    if (cache_get3(CACHE_LIMDD_NORMSQ, t, 0, 0, &conv.u)) return conv.d;

    const uint32_t lev = limdd_level(t);
    LIMDD lo, hi;
    limdd_cofactors(limdd_bundle(LIMDD_LIM_IDENTITY, t), lev, &lo, &hi);
    const double res = norm_sq(lo, lev + 1, nqubits) + norm_sq(hi, lev + 1, nqubits);
    conv.d = res;
    cache_put3(CACHE_LIMDD_NORMSQ, t, 0, 0, conv.u);
    return res;
}

double
limdd_norm_squared(LIMDD e, uint32_t nqubits)
{
    return norm_sq(e, 0, nqubits);
}

static double
prob_one(LIMDD e, uint32_t var, uint32_t qubit, uint32_t nqubits)
{
    if (limdd_edge_is_zero(e)) return 0.0;

    const LIMDD_TARG t = limdd_target(e);
    const uint32_t lev = limdd_level(t);
    assert(lev >= var);

    /*
     * A skipped qubit has exactly half its mass in |1>: each of I, X, Z and
     * Y sends (1, 1) to a pair of equal magnitude. This covers the terminal
     * too, whose level is nqubits > qubit; before levels could be skipped an
     * edge reaching the terminal had passed the qubit and contributed 0
     * here, which would now silently report a qubit in superposition as
     * certainly |0>.
     */
    if (qubit < lev) return 0.5 * norm_sq(e, var, nqubits);

    const double skipped = limdd_l2_on ? 1.0 : ldexp(1.0, (int)(lev - var));
    LIMDD lo, hi;
    limdd_cofactors(e, lev, &lo, &hi);

    if (lev == qubit) return skipped * norm_sq(hi, lev + 1, nqubits);
    return skipped * (prob_one(lo, lev + 1, qubit, nqubits)
                    + prob_one(hi, lev + 1, qubit, nqubits));
}

double
limdd_prob_qubit_one(LIMDD e, uint32_t qubit, uint32_t nqubits)
{
    return prob_one(e, 0, qubit, nqubits);
}
