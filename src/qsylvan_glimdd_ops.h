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
 * Reading a diagram of the generalised LIMDD (design_m3.md 4): the cofactors of an edge, the
 * squared norm and the probability of a qubit. Amplitudes are M1's limdd_eval, and the per-level
 * counts M1's limdd_quasi_counts. Milestone M5 adds the gates here.
 *
 * Step T6 of milestone M3 lands these; until then each stops the run with a message that names
 * the step (design 0.3).
 */

#ifndef QSYLVAN_GLIMDD_OPS_H
#define QSYLVAN_GLIMDD_OPS_H

#include <stdint.h>

#include "qsylvan_limdd_group.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * The cofactors of e on qubit var, e read at var: *low and *high denote the halves of e's state
 * with qubit var 0 and 1, read at var + 1, with the L2 factors where L2 is on (RD1, the note's
 * lem:split). Also with X: reading is open to M4.
 */
void glimdd_cofactors(LIMDD e, uint32_t var, LIMDD *low, LIMDD *high);

/** The squared norm of the state of e read at level 0 (RD3). */
double glimdd_norm_squared(LIMDD e);

/** The probability that qubit is 1 in the state of e read at level 0, without X only (RD4). */
double glimdd_prob_qubit_one(LIMDD e, uint32_t qubit);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_OPS_H
