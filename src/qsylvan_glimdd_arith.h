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

/**
 * Operations on diagrams of the generalised LIMDD, milestone M5 (design_m5.md 0.1 and 3; the note's
 * paragraph Operations in sec:gates): the sum of two edges, the product with a scalar, the projection
 * and the restriction of a qubit, measurement and sampling, and basis states.
 *
 * Milestone M5 lands this file in steps (design 7): V0 every function as a stub that names its step
 * and stops the run; V2 the scalar product and basis states; V3 the projection; V4 the sum and the
 * restriction; V6 measurement and sampling. The counters these count in are those of
 * qsylvan_glimdd_gates.h.
 *
 * Unless a function says otherwise its edges are read at level 0, protected by the caller, and its
 * result is in skip normal form at level 0.
 */

#ifndef QSYLVAN_GLIMDD_ARITH_H
#define QSYLVAN_GLIMDD_ARITH_H

#include <stdbool.h>
#include <stdint.h>

#include <lace.h>

#include "qsylvan_limdd_group.h"
#include "sylvan_edge_weights.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * The sum a + b, both read at var (design 3.1; step V4); within the sum contract of 3.1, with no
 * skip normal form of its own. (No semicolon after a task's declaration.)
 */
TASK_DECL_3(LIMDD, glimdd_plus_task, LIMDD, LIMDD, uint32_t)

/** a + b, read at level 0, in skip normal form at level 0 (V4). */
LIMDD glimdd_plus(LIMDD a, LIMDD b);

/** e times the scalar w (design 3.2; step V2): the same target, no skip normal form needed; a plain function, on a worker. */
LIMDD glimdd_scale(LIMDD e, EVBDD_WGT w);

/** The projection P_b on qubit (design 3.3; step V3). */
LIMDD glimdd_project(LIMDD e, uint32_t qubit, int b);

/** |+> (x) <b| on qubit, the half b put on both halves (design 3.3; step V4). */
LIMDD glimdd_restrict(LIMDD e, uint32_t qubit, int b);

/**
 * A measurement of qubit with the coin in [0, 1) (design 3.4; step V6): writes the outcome and its
 * probability and returns the projection on it, not normalised.
 */
LIMDD glimdd_measure(LIMDD e, uint32_t qubit, double coin, int *outcome, double *prob);

/** A sample of every qubit, coins[j] in [0, 1) deciding qubit j, into bits (design 3.4; step V6). */
void glimdd_sample(LIMDD e, const double *coins, bool *bits);

/** The probability with which glimdd_sample's walk draws bits (design 3.4; step V6). */
double glimdd_sample_prob(LIMDD e, const bool *bits);

/** The basis state |bits> of the session's qubits, bits[j] the value of qubit j, read at level 0 (design 3.5; step V2). */
LIMDD glimdd_basis_state(const bool *bits);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_ARITH_H
