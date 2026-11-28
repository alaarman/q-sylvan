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
 * Operations of the generalised LIMDD, qsylvan_glimdd_arith.h. Step V0 of milestone M5 (design_m5.md
 * 7) writes the file with every function as a stub that names the step replacing it (design 0.5) and
 * stops the run; no function of milestones M1 to M4 calls one of them. Step V2 replaces the stubs of
 * the scalar product and the basis states, step V3 the projection's, by the diagonal recursion of
 * qsylvan_glimdd_gates.h, step V4 those of the sum and of the restriction, the latter by the
 * recursion at a target of that header, and step V6 those of measurement and sampling, on M3's norm
 * and probability of a qubit (qsylvan_glimdd_ops.h); no stub is left. The file keeps no state.
 */

#include <assert.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <lace.h>
#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_gates.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_ops.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_limdd_gc.h"

/* M5 makes cells only through M1's makenode and M2's interning routines, as M3 (design 5.7). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* --- The sum: step V4 ------------------------------------------------------------------------ */

/*
 * The first lines of each of M5's tasks (design 5.1, 5.4), as gates.c's (D294): a safepoint, where the task joins a
 * collection that another worker has opened; the test hook while its word is set; and in Debug builds no scratch frame
 * open. The task's only live values there are its arguments, which its caller keeps on the refs.
 */
#define ARITH_TASK_ENTRY()                                                                         \
    do {                                                                                           \
        sylvan_gc_test();                                                                          \
        if (glimdd_gates_gc_line.every != 0) CALL(glimdd_gates_gc_hook);                           \
        assert(glimdd_scratch_depth() == 0);                                                       \
    } while (0)

/*
 * The label l applied to the state of the edge c, on c's target (D294, as gates.c's): the zero edge for a zero c, and
 * for a product that the weight table merges with 0, since a live target carries no zero label.
 */
static LIMDD
arith_times_edge(LIMDD_LIM l, LIMDD c)
{
    if (limdd_edge_is_zero(c)) return limdd_zero_edge();
    if (l == LIMDD_LIM_IDENTITY) return c;
    const LIMDD_LIM m = glimdd_lim_mul(l, limdd_label(c));
    return m == LIMDD_LIM_ZERO ? limdd_zero_edge() : limdd_bundle(m, limdd_target(c));
}

/* A result of glimdd_plus_task as it leaves the task: under ThreadSanitizer the done mark of its arguments first (D293). */
static inline LIMDD
pl_done(LIMDD a, LIMDD b, uint32_t var, LIMDD res)
{
    GLIMDD_MARK_GIVE(GLIMDD_MARK_PL_DONE, a, b, var, 0);
    (void)a;
    (void)b;
    (void)var;
    return res;
}

/*
 * The sum a + b of two edges read at var (design 3.1), level by level as the Pauli LIMDD's plus, with no skip normal
 * form of its own:
 *   PL0  a zero operand: the other one.
 *   PL1  var = n: both targets are the leaf, and the sum is the leaf edge of the sum of the two scalars, or the zero
 *        edge where that sum is 0 (a scalar 0 is no label of a live edge).
 *   PL2  the pair in one order (the smaller 64-bit edge first), so that a + b and b + a share an entry.
 *   PL3  the first label A divided out: a + b = A (na + nb) with na = (I, target(a)) and nb = (A^-1 B, target(b)), A^-1
 *        B through the inverse and a product, as MakeEdge forms its quotients, or by one division where the inverse
 *        merges with 0; a quotient that merges with 0 makes nb the zero edge. With X in the group A^-1 B is the exact
 *        product (lem:conj), not B A^-1. nb is a fresh label no other edge holds, so it is pushed on the refs.
 *   PL4  the cache, keyed on (var, na, nb), var in the id's word: an edge read at another level denotes another state.
 *        A hit pops nb and returns A times the result.
 *   PL5  the halves of na and nb at var (lem:split: a node, a flip or a level they skip alike), the two sums at var + 1,
 *        the high one spawned, and MakeEdge at var on them; A times that.
 * The sum contract (design 3.1; the note's cor:recurse-canon): for operands that are each the zero edge or an edge with
 * a nonzero label on a fully reduced target, whatever the label, the result is the zero edge exactly when the sum is 0,
 * and otherwise has a nonzero label and a fully reduced target (PL1's leaf, or A times MakeEdge's edge). On floats 0 is
 * the weight table's merged 0. Counts plus_miss for each entry it computes. Across each Lace call what is live is on the
 * refs: nb, the four cofactors and the low sum before the SYNC; A is the label of an argument, which the caller keeps.
 */
TASK_IMPL_3(LIMDD, glimdd_plus_task, LIMDD, a, LIMDD, b, uint32_t, var)
{
    GLIMDD_MARK_TAKE(GLIMDD_MARK_PL_SPAWN, a, b, var, 0);
    ARITH_TASK_ENTRY();
    /* PL0 */
    if (limdd_edge_is_zero(a)) return pl_done(a, b, var, b);
    if (limdd_edge_is_zero(b)) return pl_done(a, b, var, a);

    /* PL1 */
    if (var == glimdd_session.n) {
        assert(limdd_target(a) == LIMDD_TERMINAL && limdd_target(b) == LIMDD_TERMINAL);
        const EVBDD_WGT w = wgt_add(glimdd_lim_weight(limdd_label(a)), glimdd_lim_weight(limdd_label(b)));
        if (w == EVBDD_ZERO) return pl_done(a, b, var, limdd_zero_edge());
        return pl_done(a, b, var, limdd_bundle(glimdd_lim_scalar(w), LIMDD_TERMINAL));
    }

    /* PL2 */
    const LIMDD x = a < b ? a : b, y = a < b ? b : a;

    /* PL3 */
    const LIMDD_LIM A = limdd_label(x);
    const LIMDD na = limdd_bundle(LIMDD_LIM_IDENTITY, limdd_target(x));
    const LIMDD_LIM Ainv = glimdd_lim_inverse(A);
    const LIMDD_LIM Bq = Ainv == LIMDD_LIM_ZERO ? glimdd_lim_ldiv(A, limdd_label(y)) : glimdd_lim_mul(Ainv, limdd_label(y));
    const LIMDD nb = limdd_refs_push(Bq == LIMDD_LIM_ZERO ? limdd_zero_edge() : limdd_bundle(Bq, limdd_target(y)));

    /* PL4 */
    LIMDD res = limdd_zero_edge();
    if (cache_get3(CACHE_GLIMDD_PLUS, var, na, nb, &res)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_PLUS, var, na, nb, 0);
        limdd_refs_pop(1);
        return pl_done(a, b, var, arith_times_edge(A, res));
    }
    GLIMDD_GCOUNT(plus_miss);

    /* PL5 */
    LIMDD a0 = limdd_zero_edge(), a1 = limdd_zero_edge(), b0 = limdd_zero_edge(), b1 = limdd_zero_edge();
    glimdd_cofactors(na, var, &a0, &a1);
    glimdd_cofactors(nb, var, &b0, &b1);
    limdd_refs_push(a0);
    limdd_refs_push(a1);
    limdd_refs_push(b0);
    limdd_refs_push(b1);
    GLIMDD_MARK_GIVE(GLIMDD_MARK_PL_SPAWN, a1, b1, var + 1, 0);
    limdd_refs_spawn(SPAWN(glimdd_plus_task, a1, b1, var + 1));
    const LIMDD lo = limdd_refs_push(CALL(glimdd_plus_task, a0, b0, var + 1));
    const LIMDD hi = limdd_refs_push(limdd_refs_sync(SYNC(glimdd_plus_task)));
    GLIMDD_MARK_TAKE(GLIMDD_MARK_PL_DONE, a1, b1, var + 1, 0);
    res = glimdd_makeedge(var, lo, hi);
    limdd_refs_pop(7);
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_PLUS, var, na, nb, 0);
    cache_put3(CACHE_GLIMDD_PLUS, var, na, nb, res);
    return pl_done(a, b, var, arith_times_edge(A, res));
}

/* a + b read at level 0 (design 3.1): the sum, then skip normal form at level 0. a and b are kept by the caller. */
LIMDD
glimdd_plus(LIMDD a, LIMDD b)
{
    return glimdd_edge_canonical(0, RUN(glimdd_plus_task, a, b, 0));
}

/* --- The scalar product: step V2 ------------------------------------------------------------- */

/*
 * Design 3.2; the scalar case of the note's cor:gate-root (U = w I). The zero edge for a zero edge or
 * w = 0, else the label's scalar times w on the same target, and the zero edge if the weight table merges
 * that product with 0. No skip normal form: a coset of the target's lifted store has one element per
 * group part (lem:normal (iii)), w changes no group part, so the least element of w A Stab is w times
 * the least of A Stab, and e is in skip normal form already. On floats the product is rounded and
 * interned by the table's rule, as every product is. A plain function: no Lace call.
 */
LIMDD
glimdd_scale(LIMDD e, EVBDD_WGT w)
{
    if (limdd_edge_is_zero(e) || w == EVBDD_ZERO) return limdd_zero_edge();
    const LIMDD_LIM l = limdd_label(e);
    const LIMDD_LIM m = glimdd_lim_with_weight(l, wgt_mul(glimdd_lim_weight(l), w));
    return m == LIMDD_LIM_ZERO ? limdd_zero_edge() : limdd_bundle(m, limdd_target(e));
}

/* --- Projection and restriction: steps V3 and V4 --------------------------------------------- */

/*
 * Design 3.3; the note's paragraph Operations in sec:gates. P_b = diag(1 - b, b) on qubit, a diagonal map
 * that is not unitary, by DG with the projector's code: lem:recurse (iii)(d) with the weights (1, 0) or
 * (0, 1), a zero half made a dead branch by MakeEdge; then skip normal form at level 0. By cor:recurse-canon
 * (i) the result is the fully reduced edge of the projected state, the zero edge exactly when that state is 0.
 * DG's hoisting takes every digit and the X-part off the qubit out first, so the cache meets X_qubit^z per
 * node. Counts projects. A qubit outside the session, or b neither 0 nor 1, stops the run (D286). e is read at
 * level 0 and kept by the caller.
 */
LIMDD
glimdd_project(LIMDD e, uint32_t qubit, int b)
{
    if (qubit >= glimdd_session.n) {
        fprintf(stderr, "glimdd: a gate names qubit %u of a session of %u qubits\n", qubit, glimdd_session.n);
        exit(1);
    }
    if (b != 0 && b != 1) {
        fprintf(stderr, "glimdd: a projection on the value %d of a qubit, not 0 or 1\n", b);
        exit(1);
    }
    GLIMDD_GCOUNT(projects);
    const uint64_t A = glimdd_qlist(&qubit, 1);
    return glimdd_edge_canonical(0, RUN(glimdd_diag_task, e, A, glimdd_dcode_proj(b)));
}

/*
 * Design 3.3; the note's paragraph Operations in sec:gates. |+> (x) <b| on qubit: the half b of e put on both halves, a
 * map on the qubit that is neither unitary nor invertible, by the recursion at a target with the restriction's code,
 * whose rows are both (1 - b, b): lem:recurse (iii)(c), where the two new halves are plus(half b, 0), one edge, so that
 * MakeEdge returns its lift (its skip at var brings the label to skip normal form there); then skip normal form at
 * level 0, so that by cor:recurse-canon (i) the result is the fully reduced edge of the restricted state, the zero edge
 * exactly when the half is 0. SG keeps in the edge the digits whose sets hold the qubit, as for any gate that is not
 * diagonal. Counts restricts. A qubit outside the session, or b neither 0 nor 1, stops the run (D292). e is read at
 * level 0 and kept by the caller.
 */
LIMDD
glimdd_restrict(LIMDD e, uint32_t qubit, int b)
{
    if (qubit >= glimdd_session.n) {
        fprintf(stderr, "glimdd: a gate names qubit %u of a session of %u qubits\n", qubit, glimdd_session.n);
        exit(1);
    }
    if (b != 0 && b != 1) {
        fprintf(stderr, "glimdd: a restriction to the value %d of a qubit, not 0 or 1\n", b);
        exit(1);
    }
    GLIMDD_GCOUNT(restricts);
    return glimdd_edge_canonical(0, RUN(glimdd_gate_task, e, glimdd_ucode_restrict(b), qubit));
}

/* --- Measurement and sampling: step V6 ------------------------------------------------------- */

/* Whether a coin is a number in [0, 1); a NaN is not. */
static inline bool
arith_coin_ok(double c)
{
    return c >= 0.0 && c < 1.0;
}

/*
 * Design 3.4: the measurement of qubit with the coin. p1 is M3's probability mass of the basis states whose qubit reads
 * 1 over the state's squared norm (glimdd_prob_qubit_one over glimdd_norm_squared, with X too); the outcome is 0 if
 * coin < 1 - p1 and 1 otherwise, so that a coin uniform in [0, 1) gives 1 with probability p1; *prob is the outcome's
 * probability, p1 or 1 - p1. The result is glimdd_project's, the projection on the outcome, not normalised (open
 * question 10): on qisq2 weights 1 / sqrt(prob) is in general no number of Q(zeta_8), and on floats the caller may scale.
 * A qubit outside the session, a coin outside [0, 1) and a state of norm 0 stop the run before anything is counted or
 * written (D319). The norm and the mass are plain reads with no Lace call; the projection's recursion may collect, and
 * only doubles are held across it. e is read at level 0 and kept by the caller. Counts what glimdd_project counts.
 */
LIMDD
glimdd_measure(LIMDD e, uint32_t qubit, double coin, int *outcome, double *prob)
{
    if (qubit >= glimdd_session.n) {
        fprintf(stderr, "glimdd: a gate names qubit %u of a session of %u qubits\n", qubit, glimdd_session.n);
        exit(1);
    }
    if (!arith_coin_ok(coin)) {
        fprintf(stderr, "glimdd: a measurement's coin %g is not in [0, 1)\n", coin);
        exit(1);
    }
    const double norm = glimdd_norm_squared(e);
    if (!(norm > 0.0)) {
        fprintf(stderr, "glimdd: a measurement of a state of norm 0\n");
        exit(1);
    }
    const double p1 = glimdd_prob_qubit_one(e, qubit) / norm;
    const int b = coin < 1.0 - p1 ? 0 : 1;
    *outcome = b;
    *prob = b ? p1 : 1.0 - p1;
    return glimdd_project(e, qubit, b);
}

/*
 * One level of the sampling walk (design 3.4; the paper's App. C): the halves of e read at var by the note's lem:split
 * (glimdd_cofactors: a node's two edges under the label's split, exchanged where the label flips var, or both from e's own
 * target where e skips var), each read at var + 1, and their squared norms. glimdd_norm_squared reads an edge at level 0
 * and so counts 2 for each level from 0 to the edge's target; both halves get the same factor 2^(var + 1) for the levels
 * above them (1 under L2), which every ratio p0 / (p0 + p1) cancels. Only moduli enter, so no phase of a label matters.
 */
static void
arith_halves(LIMDD e, uint32_t var, LIMDD *lo, LIMDD *hi, double *p0, double *p1)
{
    glimdd_cofactors(e, var, lo, hi);
    *p0 = glimdd_norm_squared(*lo);
    *p1 = glimdd_norm_squared(*hi);
}

/*
 * Design 3.4: a sample of every qubit, from qubit 0 down. At level j the walk's edge e_j (e_0 = e) has halves of squared
 * norms p0 and p1 (arith_halves), the bit of qubit j is 0 if coins[j] (p0 + p1) < p0 and 1 otherwise, and e_(j+1) is
 * that half. A coin uniform in [0, 1) so draws bit b with probability p_b / (p0 + p1), the product of which over the
 * levels is |amplitude|^2 / norm^2 (glimdd_sample_prob). With coins in [0, 1) the walk never enters a half of norm 0.
 * A coin outside [0, 1) or a state of norm 0 stops the run before anything is counted or written (D319). A plain
 * function on a worker: no Lace call, so no collection between the halves it makes and reads; NORMSQ's cache serves the
 * targets' norms. Counts samples once a call.
 */
void
glimdd_sample(LIMDD e, const double *coins, bool *bits)
{
    const uint32_t n = glimdd_session.n;
    for (uint32_t j = 0; j < n; j++) {
        if (!arith_coin_ok(coins[j])) {
            fprintf(stderr, "glimdd: a sample's coin %g for qubit %u is not in [0, 1)\n", coins[j], j);
            exit(1);
        }
    }
    if (!(glimdd_norm_squared(e) > 0.0)) {
        fprintf(stderr, "glimdd: a sample of a state of norm 0\n");
        exit(1);
    }
    GLIMDD_GCOUNT(samples);
    LIMDD cur = e;
    for (uint32_t j = 0; j < n; j++) {
        LIMDD lo = limdd_zero_edge(), hi = limdd_zero_edge();
        double p0 = 0.0, p1 = 0.0;
        arith_halves(cur, j, &lo, &hi, &p0, &p1);
        const bool b = !(coins[j] * (p0 + p1) < p0);
        bits[j] = b;
        cur = b ? hi : lo;
    }
}

/*
 * Design 3.4: the probability with which glimdd_sample's walk draws bits, the product over the levels of
 * p_(bits[j]) / (p0 + p1) along the halves bits names (arith_halves), which is |amplitude of bits|^2 / norm^2. At the first
 * level where the half bits names has norm 0 the probability is 0, and the levels below it are not read (D319). A
 * state of norm 0 stops the run. A plain function on a worker, as glimdd_sample; counts nothing.
 */
double
glimdd_sample_prob(LIMDD e, const bool *bits)
{
    if (!(glimdd_norm_squared(e) > 0.0)) {
        fprintf(stderr, "glimdd: the probability of a sample of a state of norm 0\n");
        exit(1);
    }
    const uint32_t n = glimdd_session.n;
    double p = 1.0;
    LIMDD cur = e;
    for (uint32_t j = 0; j < n; j++) {
        LIMDD lo = limdd_zero_edge(), hi = limdd_zero_edge();
        double p0 = 0.0, p1 = 0.0;
        arith_halves(cur, j, &lo, &hi, &p0, &p1);
        const double pb = bits[j] ? p1 : p0;
        if (pb == 0.0) return 0.0;
        p *= pb / (p0 + p1);
        cur = bits[j] ? hi : lo;
    }
    return p;
}

/* --- Basis states: step V2 ------------------------------------------------------------------- */

/*
 * Design 3.5: |b> from the leaf up, e = (I, leaf) read at level n, then at each level j from n - 1 down
 * to 0 the edge of |0> e (b_j = 0) or |1> e (b_j = 1), by MakeEdge with the other half the zero edge.
 * MakeEdge returns the fully reduced edge read at j, which at level 0 is in skip normal form already;
 * with X a dead low half moves high with X_j on the label (MakeEdge's own rule). n MakeEdge calls, on
 * the calling worker; MakeEdge is a plain function, so no collection can come between them.
 */
LIMDD
glimdd_basis_state(const bool *bits)
{
    LIMDD e = limdd_one_edge();
    for (uint32_t j = glimdd_session.n; j-- > 0;) {
        const LIMDD z = limdd_zero_edge();
        e = bits[j] ? glimdd_makeedge(j, z, e) : glimdd_makeedge(j, e, z);
    }
    return e;
}
