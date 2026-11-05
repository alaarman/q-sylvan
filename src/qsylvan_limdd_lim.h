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
 * Interned LIMs: the labels on LIMDD edges.
 *
 * A Pauli-LIMDD labels each edge with a Linearly Invertible Map, which for the
 * Pauli group is a complex scalar times a tensor product of Pauli matrices.
 * Carrying that inline would make an edge far too wide -- the Pauli word alone
 * is two machine words -- so both halves are interned and an edge carries one
 * index, exactly as an EVBDD edge carries an index into the edge weight table.
 *
 * TWO TABLES
 *
 * Both are ordinary Sylvan llmsset instances, because at one word per
 * component (LIMDD_PAULI_WORDS) both keys are exactly the 16 bytes an llmsset
 * bucket holds:
 *
 *   Pauli table:  (x mask, z mask)          -> LIMDD_PAULI_REF
 *   LIM table:    (Pauli ref, EVBDD_WGT)    -> LIMDD_LIM
 *
 * so lookup is Sylvan's existing lock-free CAS insert, with no custom leaf
 * callbacks, no side allocation and nothing to free. Above one word a Pauli
 * key does not fit, and its bucket points at a copy on the heap that
 * llmsset's custom hooks make, compare and free: a collection frees the
 * copies of the words it sweeps (limdd_gc_sweep_lims), and limdd_lims_quit
 * the rest. The scalar half reuses Q-Sylvan's edge weight table, so LIMDD
 * amplitudes and EVBDD/QMDD amplitudes agree on when two weights are the
 * same.
 *
 * This is what keeps a LIMDD edge the same shape as an EVBDD edge: a single
 * 64-bit [label index | node index] pair.
 *
 * CANONICITY
 *
 * Two rules are enforced when a LIM is made, so that equal maps always get
 * equal indices:
 *
 *   - A LIM with scalar zero is the zero map whatever its Pauli word is, so
 *     every such LIM collapses to LIMDD_LIM_ZERO. Without this the same zero
 *     map would get as many indices as there are Pauli words, and node lookup
 *     would stop finding existing nodes. (paulilim documents that its MakeEdge
 *     leaves the Pauli word unspecified when the scalar is zero, so this case
 *     genuinely arises.)
 *   - The phase from multiplying Pauli words is folded into the scalar rather
 *     than stored, so there is one representation of each map, not four.
 *
 * CONCURRENCY
 *
 * limdd_lim_t values are plain 64-bit indices and limdd_pauli_t values are
 * plain pairs of words: they are computed in registers, passed by value, and
 * never point at anything. The only shared state is the two tables and the
 * edge weight table, all of which are lock-free. The only per-worker mutable
 * state is the count of heap copies above one word (limdd_pauli_heap_count),
 * one line per worker, so there is no line for two workers to contend over.
 *
 * Interning requires a Lace worker, because llmsset claims its buckets from a
 * per-worker region. Call these from inside a task.
 */

#ifndef QSYLVAN_LIMDD_LIM_H
#define QSYLVAN_LIMDD_LIM_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include "sylvan_edge_weights.h"
#include "qsylvan_limdd_pauli.h"

#ifdef __cplusplus
extern "C" {
#endif

/** An interned Pauli word. */
typedef uint64_t LIMDD_PAULI_REF;

/** An interned LIM: a scalar together with a Pauli word. */
typedef uint64_t LIMDD_LIM;

/**
 * Width of the LIM index where an edge carries it, and hence the largest
 * number of LIMs the table may hold. It lives here rather than with the edge
 * layout because it bounds this table: an index at or above LIMDD_LIM_MAX
 * cannot be put in an edge at all.
 */
#define LIMDD_LIM_BITS  32
#define LIMDD_LIM_MAX   ((uint64_t)1 << LIMDD_LIM_BITS)

/*
 * The two labels below are the SESSION's: indices into whichever LIM table
 * the session's label group made, which assigns them when it makes that table
 * (limdd_lims_init, for the Pauli group) and puts them back to 0 when it
 * destroys it. They are defined with the node table (qsylvan_limdd_node.c),
 * whose zero and one edges carry them, so that nodes, collection and the
 * operations read them without depending on which group made them. Written
 * only then, while no operation runs.
 */

/**
 * The identity map, 1 * II..I. This is by far the most common label, since
 * every low edge of a normalised node carries it.
 */
extern LIMDD_LIM LIMDD_LIM_IDENTITY;

/**
 * The zero map. Every LIM whose scalar is zero collapses to this one.
 */
extern LIMDD_LIM LIMDD_LIM_ZERO;

/**
 * Create the Pauli and LIM tables.
 *
 * `nqubits` is the width of the Pauli words that will be stored, used to check
 * the words handed in; it may not exceed LIMDD_MAX_QUBITS. The edge weight
 * table must already exist (sylvan_init_edge_weights), and the weights must be
 * complex, since a Pauli product can produce a factor of i.
 *
 * Must be called from a Lace worker.
 */
void limdd_lims_init(size_t nqubits, size_t pauli_tablesize, size_t lim_tablesize);

/**
 * Destroy both tables. The edge weight table is not touched.
 *
 * Lace must still be running (from a worker or from outside it): above one
 * word per component this frees the heap copies of the words with two Lace
 * tasks, llmsset_clear_data and llmsset_destroy_unmarked, which after
 * lace_stop would wait for ever. At one word it needs no Lace, but call it as
 * if it did.
 */
void limdd_lims_quit(void);

/** The qubit width passed to limdd_lims_init. */
size_t limdd_lims_nqubits(void);

/**
 * The tolerance of the canonical form's decisions on float scalars:
 * LIMDD_FLOAT_DECIDE_FACTOR times the one by which the weight table merges two
 * non-zero float weights (sylvan_edge_weights_merge_tolerance, read when the
 * tables were made), or 0 for exact weights.
 *
 * Every decision of the canonical form that reads a float scalar -- the sign
 * rule, the order on labels, setting a component to 0, and under L2 whether
 * one branch is negligible beside the other -- is taken to this tolerance,
 * relative to the scalar's modulus. Rounding leaves residues such as 1e-13
 * where the exact value is 0, and taken exactly, their sign would pick the
 * canonical node, so that one class gets two nodes. What the table merges,
 * the canonical form must not tell apart.
 *
 * Why a multiple: every merge moves a weight by up to the merging tolerance,
 * and a label is the product of several merged weights, so its residues reach
 * a few times that tolerance (-1 + 1.8e-10 i at a merging tolerance of 1e-10,
 * on grover_iter_n8_it12 under L2). Decided at the merging tolerance itself,
 * that label kept a level the exact diagram skips. 64 was the best of 1, 16
 * and 64 on twelve circuits (17 Oct 2026), and of 1 to 256 on that one.
 */
#define LIMDD_FLOAT_DECIDE_FACTOR 64.0
/* A cap, so that a coarse --rel-tol cannot have the canonical form set whole
 * labels to 0 or drop every L2 branch: decisions never move a label by more
 * than this, relative to its modulus. */
#define LIMDD_FLOAT_DECIDE_MAX 1e-6
double limdd_lim_float_tol(void);

/**
 * Under the absolute merging rule, the same tolerance as an absolute floor:
 * a component is taken as 0 when it is within limdd_lim_float_tol() of 0
 * relative to the modulus, or within this absolutely, whichever is larger.
 * 0 under the hybrid rule and for exact weights.
 */
double limdd_lim_float_tol_abs(void);

/**
 * Set the two tolerances above from the weight table's merging rule, which
 * must exist. limdd_lims_init calls it; a label group that makes its own
 * tables (qsylvan_limdd_group.h) calls it in its init, since its cmp compares
 * float scalars to limdd_lim_float_tol too. limdd_lims_quit zeroes them.
 */
void limdd_lim_float_tol_init(void);

/** Number of distinct Pauli words interned so far. Needs a running Lace. */
size_t limdd_pauli_table_count(void);

/**
 * The Pauli words held on the heap: above one word per component every word
 * the table interns is copied there (see the Pauli table above), at one none
 * is. Counted where the copies are made and freed, so after a collection it
 * equals limdd_pauli_table_count(), and after limdd_lims_quit it is 0; more
 * means a word the table no longer reaches was never freed. Between
 * operations only.
 */
size_t limdd_pauli_heap_count(void);

/** Capacity of the Pauli table, for deciding when to collect. */
size_t limdd_pauli_table_size(void);

/** Number of distinct LIMs interned so far. Needs a running Lace. */
size_t limdd_lim_table_count(void);

/** Capacity of the LIM table, for deciding when to collect. */
size_t limdd_lim_table_size(void);

/** Regions of the LIM and Pauli tables claimed since their last clear; see
 *  llmsset_count_regions. Between operations only. */
size_t limdd_lim_table_regions(void);
size_t limdd_pauli_table_regions(void);

/**
 * Intern `p`, returning its reference. Equal words always give equal
 * references. Aborts if the table is full.
 */
LIMDD_PAULI_REF limdd_pauli_intern(limdd_pauli_t p);

/** The Pauli word `ref` refers to. */
limdd_pauli_t limdd_pauli_deref(LIMDD_PAULI_REF ref);

/**
 * The LIM `w * p`. Equal maps always give equal LIMs; in particular any `p`
 * with `w == EVBDD_ZERO` gives LIMDD_LIM_ZERO.
 */
LIMDD_LIM limdd_lim_make(limdd_pauli_t p, EVBDD_WGT w);

/**
 * The LIM `w * I`, the one limdd_lim_make gives for the identity word, in one
 * table lookup: the identity word is not built and not looked up.
 */
LIMDD_LIM limdd_lim_scalar(EVBDD_WGT w);

/**
 * The generation of the LIM indices, which moves on at every collection and
 * every new pair of tables: a memo of LIMs kept outside the table holds for
 * one generation only, since a swept bucket is handed out again and a
 * collection may renumber the weights a LIM holds. The same for the labels of
 * any group (qsylvan_limdd_group.h): the collector and the session start move
 * it on, whatever the group.
 */
uint64_t limdd_lim_generation(void);

/**
 * Move the generation on. limdd_gc does before the group clears its tables,
 * and limdd_nodes_init_with before the group makes them; limdd_gc_clear_lims
 * and limdd_lims_init do too, for callers that use the Pauli tables without a
 * node table. Between operations only.
 */
void limdd_lim_next_generation(void);

/** The Pauli word of `lim`. For LIMDD_LIM_ZERO this is the identity. */
limdd_pauli_t limdd_lim_pauli(LIMDD_LIM lim);

/**
 * The reference of the Pauli word of `lim`, as limdd_pauli_intern returned it:
 * one read of the LIM's bucket, where limdd_lim_pauli also reads the word.
 */
LIMDD_PAULI_REF limdd_lim_pauli_ref(LIMDD_LIM lim);

/** The scalar of `lim`. */
EVBDD_WGT limdd_lim_weight(LIMDD_LIM lim);

/** True iff `lim` is the zero map. */
static inline bool
limdd_lim_is_zero(LIMDD_LIM lim)
{
    return lim == LIMDD_LIM_ZERO;
}

/** True iff `lim` is the identity map. */
static inline bool
limdd_lim_is_identity(LIMDD_LIM lim)
{
    return lim == LIMDD_LIM_IDENTITY;
}

/**
 * The composition `a * b`, as matrices, in that order.
 *
 * Pauli matrices do not commute, so this is not symmetric: limdd_lim_mul(a,b)
 * and limdd_lim_mul(b,a) can differ by a sign. The power of i that the Pauli
 * product produces is folded into the scalar here, so the result is already
 * canonical.
 */
LIMDD_LIM limdd_lim_mul(LIMDD_LIM a, LIMDD_LIM b);

/**
 * The inverse of `lim`, i.e. the LIM `m` with `lim * m` the identity map.
 *
 * A Pauli word is its own inverse, so only the scalar is inverted. Inverting
 * the zero map is not defined; that returns LIMDD_LIM_ZERO.
 */
LIMDD_LIM limdd_lim_inverse(LIMDD_LIM lim);

/**
 * a^-1 b (ldiv) and a b^-1 (rdiv), with one division of the scalars rather than
 * an inverse and a product: on float weights the inverse of a label above
 * 1/tolerance is merged with 0, which would make the quotient the zero map
 * whatever its size. The divisor must not be the zero map.
 */
LIMDD_LIM limdd_lim_ldiv(LIMDD_LIM a, LIMDD_LIM b);
LIMDD_LIM limdd_lim_rdiv(LIMDD_LIM a, LIMDD_LIM b);

/**
 * The edge weight i^k, for k in 0..3.
 *
 * Applying a Pauli word to a basis state produces such a factor, so callers
 * that evaluate a diagram need them; they are interned once at init.
 */
EVBDD_WGT limdd_wgt_i_pow(unsigned k);

/* --- garbage collection --------------------------------------------------- */

/**
 * Mark `lim` live, and with it the Pauli word it names.
 *
 * The two tables are collected together because nothing else refers to a Pauli
 * word: it is reachable only through the LIMs that use it.
 */
void limdd_gc_mark_lim(LIMDD_LIM lim);

/** Forget which buckets of both tables are occupied. */
void limdd_gc_clear_lims(void);

/**
 * Free the heap copies of the Pauli words that marking did not reach (above
 * one word per component; nothing to free at one). Once marking is done and
 * before the rehash: a swept bucket is handed out again, and its next
 * occupant overwrites the only pointer to the copy.
 */
void limdd_gc_sweep_lims(void);

/** Rebuild both hash arrays, and re-mark the reserved LIMs. */
void limdd_gc_rehash_lims(void);

/**
 * Move the edge weights of every live LIM into a fresh weight table, and
 * discard the old one. Returns the number kept.
 *
 * Nothing else reclaims them. The weight table is collected by copying, which
 * assigns new indices, and Q-Sylvan's own collector rewrites every EVBDD to
 * match -- a path a LIMDD never takes, so limdd_nodes_init switches it off and
 * the table then only grows. Measured, 95% to 99.8% of it is dead.
 *
 * Copying is safe here for a reason particular to llmsset: a bucket keeps its
 * index across a collection. A LIM is interned under (Pauli, weight), so a new
 * weight index changes the bucket's CONTENTS but not the index it sits at, and
 * every node referring to that LIM stays valid. Only the LIM table's hash has
 * to be rebuilt -- which limdd_gc_rehash_lims already does, so this must run
 * between marking and that rehash, and nowhere else.
 */
size_t limdd_gc_remap_weights(void);

/** Print `lim` as "(re,im) * IXYZ" to `out`, without a trailing newline. */
void limdd_lim_fprint(FILE *out, LIMDD_LIM lim);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_LIMDD_LIM_H
