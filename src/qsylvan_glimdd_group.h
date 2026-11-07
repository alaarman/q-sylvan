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
 * The generalised LIMDD's table of the label group interface (qsylvan_limdd_group.h): a
 * session of the group G(k,q) or G(k,q,X), for a spec, runs on the tables of
 * qsylvan_glimdd_label.h.
 *
 *     limdd_nodes_init_with(glimdd_group(spec), n, nodes, body, lim, stab);
 *     ...
 *     limdd_nodes_quit();
 *
 * from a Lace worker, with the edge weight table made, as limdd_nodes_init_with asks. The
 * session's init stops the run with a message outside the limits:
 *
 *     n     at most min(LIMDD_MAX_QUBITS, 255)
 *     k     k + 1 <= 7, and fewer than 2^31 digit sets at level 0 (at n = 128, k <= 4)
 *     q     1 <= q <= 2^16
 *     sizes each table at least max(4096, 512 x the Lace workers) buckets; body and stab at
 *           most 2^40, and LIM at most 2^32
 *     weights complex always, and qisq2 only if q divides 8; on complex weights a tolerance
 *           that keeps the 2q powers of w_2q apart
 *
 * The collector's eight entries are M2's (design 4.3): the label and stabiliser walks mark the
 * three tables, the remap of weights keeps the omega table and the marked labels' weights, the
 * rehash rebuilds each table's hash array, and gc_wanted asks each table against the floor that
 * gc_floors left. The entries that later milestones write are a stub (trivially_trivial, which
 * answers "not known") or NULL until then; the file's table says which.
 *
 * The least sizes above are what a session needs to start, not what keeps a run going. gc_wanted
 * asks for a collection past three quarters of a table, and llmsset hands each worker a region of
 * 512 buckets at a time: a worker whose region is full, and which finds no region unclaimed, has
 * no bucket while other workers' regions still have room, and the run stops with "table is full".
 * That cannot come before three quarters if a quarter of the table is at least 512 buckets per
 * worker, so 2048 x the Lace workers or more; on a smaller table it can (D-entry of the S8 fix).
 */

#ifndef QSYLVAN_GLIMDD_GROUP_H
#define QSYLVAN_GLIMDD_GROUP_H

#include <stdint.h>

#include "qsylvan_limdd_group.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * The group of a spec: one static table, written here, once per session, before init (which
 * reads the spec from limdd_group), and read-only afterwards. Not during its session.
 */
const limdd_group_t *glimdd_group(limdd_group_spec_t spec);

/**
 * Which of glimdd_body_codecs[] the sessions to come use, by default the first. Between
 * sessions. A test's loop goes through this; so will the runner's option at M8.
 */
void glimdd_group_set_codec(uint32_t index);

/**
 * Test reader: the floors gc_wanted asks against, the buckets in use in the body, LIM and stab
 * tables when the last collection ended, 0 from the session's init until then. Written by
 * gc_floors and init only.
 */
void glimdd_gc_floor_values(uint64_t *body, uint64_t *lim, uint64_t *stab);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_GROUP_H
