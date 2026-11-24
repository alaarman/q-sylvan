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
 * the scalar product and the basis states. The file keeps no state.
 */

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <lace.h>
#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_label.h"

/* M5 makes cells only through M1's makenode and M2's interning routines, as M3 (design 5.7). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* A function of this file before its step: says so and stops the run. */
static SYLVAN_NORETURN void
arith_not_landed(const char *what, const char *step)
{
    fprintf(stderr, "glimdd: %s: %s of milestone M5 has not landed\n", what, step);
    exit(1);
}

/* --- The sum: step V4 ------------------------------------------------------------------------ */

TASK_IMPL_3(LIMDD, glimdd_plus_task, LIMDD, a, LIMDD, b, uint32_t, var)
{
    (void)a;
    (void)b;
    (void)var;
    arith_not_landed("glimdd_plus_task", "V4");
}

LIMDD
glimdd_plus(LIMDD a, LIMDD b)
{
    (void)a;
    (void)b;
    arith_not_landed("glimdd_plus", "V4");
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

LIMDD
glimdd_project(LIMDD e, uint32_t qubit, int b)
{
    (void)e;
    (void)qubit;
    (void)b;
    arith_not_landed("glimdd_project", "V3");
}

LIMDD
glimdd_restrict(LIMDD e, uint32_t qubit, int b)
{
    (void)e;
    (void)qubit;
    (void)b;
    arith_not_landed("glimdd_restrict", "V4");
}

/* --- Measurement and sampling: step V6 ------------------------------------------------------- */

LIMDD
glimdd_measure(LIMDD e, uint32_t qubit, double coin, int *outcome, double *prob)
{
    (void)e;
    (void)qubit;
    (void)coin;
    (void)outcome;
    (void)prob;
    arith_not_landed("glimdd_measure", "V6");
}

void
glimdd_sample(LIMDD e, const double *coins, bool *bits)
{
    (void)e;
    (void)coins;
    (void)bits;
    arith_not_landed("glimdd_sample", "V6");
}

double
glimdd_sample_prob(LIMDD e, const bool *bits)
{
    (void)e;
    (void)bits;
    arith_not_landed("glimdd_sample_prob", "V6");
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
