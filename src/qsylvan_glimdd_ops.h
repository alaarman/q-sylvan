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
 * Step T6 of milestone M3 landed these. Each is a plain function of a session of the generalised
 * LIMDD, callable from any worker: no Lace call, so no collection inside it. Under L2 every node
 * denotes its children scaled by M1's limdd_l2_node_factor and a skipped level (|0> + |1>) / sqrt 2,
 * as limdd_eval reads them.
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
 * lem:split). The zero edge gives two zero edges. Also with X, where the label's bit flip on var
 * exchanges a node's two edges (milestone M4 reads it on the nodes MakeEdge makes with X).
 */
void glimdd_cofactors(LIMDD e, uint32_t var, LIMDD *low, LIMDD *high);

/**
 * The squared norm of the state of e read at level 0 (RD3): |lambda|^2 of its label times the
 * target's squared norm and 2 per level the edge skips (1 under L2); the zero edge gives 0. Also
 * with X. A node's value is cached under CACHE_GLIMDD_NORMSQ.
 */
double glimdd_norm_squared(LIMDD e);

/**
 * The probability mass of the basis states whose qubit reads 1 in e's state, e read at level 0
 * (RD4): the probability itself when e's state has norm 1, so divide by glimdd_norm_squared
 * otherwise. Also with X (milestone M4, step U7), where a label's bit flip at the qubit
 * exchanges the target's mass on its two halves there.
 */
double glimdd_prob_qubit_one(LIMDD e, uint32_t qubit);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_OPS_H
