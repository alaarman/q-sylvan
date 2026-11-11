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
 * The canonical form of the generalised LIMDD (arXiv 2609.35271) in the diagonal family G(k,q),
 * with skipping: the normal form of a scalar, the least element of a node's class (R4, the entry
 * min_coset of qsylvan_limdd_group.h), the skip normal form of a root edge, and MakeEdge, which
 * returns the fully reduced edge of |0>|low> + |1>|high> (the note's def:fr and thm:canon). And
 * what every step of milestone M3 shares: the refusal of the bit-flip family until M4, and the
 * per-worker counters of the steps.
 *
 * Milestone M3 lands this file in steps (design_m3.md 8): T0 the counters and the refusal, T3
 * the scalar normal form, T4 min_coset and the root edge, T5 MakeEdge. A function whose step
 * has not landed stops the run with a message that names the step (design 0.3).
 *
 * COUNTERS (design 7.5). Each worker counts the steps it runs in a block of its own, which it
 * makes at its first increment (GLIMDD_COUNT), behind one thread-local pointer: the block comes
 * from sylvan_alloc_padded, so it starts on a SYLVAN_SHARING_PAD boundary and no other block or
 * allocation shares its lines. Only its owner writes it. glimdd_stats_read sums every worker's
 * block between operations; the session's quit frees them all. The counters exist in every
 * build, so a cost check runs in Release too.
 */

#ifndef QSYLVAN_GLIMDD_CANON_H
#define QSYLVAN_GLIMDD_CANON_H

#include <stdbool.h>
#include <stdint.h>

#include <sylvan_platform.h>

#include "qsylvan_limdd_group.h"

#ifdef __cplusplus
extern "C" {
#endif

/* --- Counters (design 7.5) ---------------------------------------------------- */

/**
 * The counters, in the order of glimdd_stats_t, by the step ids of design_m3.md:
 *   makeedge      calls of MakeEdge (ME0);
 *   zero          both edges zero (ME1);
 *   dead_low      a node with a dead low branch, and dead_high one with a dead high branch (ME2,
 *                 also where ME4 or ME4b ends in it);
 *   equal         two equal edges, a lift (ME3);
 *   skip          a node that is skipped after R4 (ME6);
 *   node          a node made, or found again (ME7);
 *   me5_nostore   R4 called without reading the children's stores, the label having no top digit
 *                 (ME5a);
 *   r4_miss       min_coset NODE past the cache (MC0); r4_fast nothing to reduce (MC2); r4_reduce
 *                 the entry of the reduction of the top digits (MC3, counted before its test for
 *                 no rows);
 *   snf_nodigit   a root label without digits (SN0); snf_fast a trivial store (SN2); snf_full the
 *                 reduction modulo the store (SN3);
 *   stab_lift     a lift by one level (ST2), stab_relevel a lift that only relevels the store
 *                 (ST2a), stab_store a store written (ST7), stab_pair the store of a node with two
 *                 children (ST5), stab_dead the store of a node with a zero edge (ST4).
 */
#define GLIMDD_STATS_FIELDS(X)                                                                     \
    X(makeedge) X(zero) X(dead_low) X(dead_high) X(equal) X(skip) X(node) X(me5_nostore)          \
    X(r4_miss) X(r4_fast) X(r4_reduce) X(snf_nodigit) X(snf_fast) X(snf_full)                     \
    X(stab_lift) X(stab_relevel) X(stab_store) X(stab_pair) X(stab_dead)

#define GLIMDD_STATS_MEMBER(f) uint64_t f;
#define GLIMDD_STATS_ONE(f) +1

/** The step counts of design 7.5, summed over the workers by glimdd_stats_read. */
typedef struct {
    GLIMDD_STATS_FIELDS(GLIMDD_STATS_MEMBER)
} glimdd_stats_t;

/** How many counters glimdd_stats_t has. */
enum { GLIMDD_STATS_COUNT = 0 GLIMDD_STATS_FIELDS(GLIMDD_STATS_ONE) };

_Static_assert(GLIMDD_STATS_COUNT == 19 && sizeof(glimdd_stats_t) == GLIMDD_STATS_COUNT * sizeof(uint64_t),
               "the counters of design 7.5, one word each");

/**
 * One worker's block: its counters, and gc_hook, the count of glimdd_build_gc_hook's calls
 * (design 6.3), which is no step and which glimdd_stats_read leaves out.
 */
typedef struct {
    glimdd_stats_t stats;
    uint64_t       gc_hook;
} glimdd_block_t;

_Static_assert(sizeof(glimdd_block_t) == 160, "a block of 160 bytes, two lines of 128 once padded");

/**
 * The calling thread's block, NULL until its first increment and again after the session's quit.
 * Read anew at every increment: never held across SPAWN or SYNC.
 */
extern SYLVAN_TLS glimdd_block_t *glimdd_tls_block;

/** Makes the calling thread's block, zeroed and padded, and points glimdd_tls_block at it. */
glimdd_block_t *glimdd_block_make(void);

/** Counts one step on the calling thread's block, made at the first increment. */
#define GLIMDD_COUNT(field) ((glimdd_tls_block != NULL ? glimdd_tls_block : glimdd_block_make())->stats.field++)

/**
 * The counters of every worker, and of the caller if it is no worker, summed into *out: a
 * TOGETHER task in which each worker adds its own block, so it is called between operations,
 * with no worker counting. A thread with no block adds zeros.
 */
void glimdd_stats_read(glimdd_stats_t *out);

/* --- The bit-flip family (design 0.4) --------------------------------------------- */

/**
 * Prints "glimdd: <what>: the bit-flip family comes with milestone M4" and stops the run with
 * exit status 1. What M3 adds calls it on its first line in a session with X.
 */
SYLVAN_NORETURN void glimdd_refuse_x(const char *what);

/* --- The session ---------------------------------------------------------------------- */

/**
 * Called by the group's init, after M2's: sets glimdd_build_gc_every to 0 (design 6.3). It
 * interns nothing and allocates nothing.
 */
void glimdd_canon_session_init(void);

/**
 * Called by the group's quit, before M2's: frees every worker's counter block, and the caller's
 * if it is no worker, and clears their pointers, so that the next session counts from zero.
 */
void glimdd_canon_session_quit(void);

/* --- The scalar normal form (design 3.3 to 3.5; step T3) ------------------------------ */

/**
 * The sector of a nonzero weight: the j in [0, N) with arg w in [2 pi j / N, 2 pi (j + 1) / N),
 * so that w w_N^(-j) has the least argument in [0, 2 pi) of the values w w_N^i. N = 1 and the zero
 * weight, which has no argument, give 0. MC5 calls it with N = q and rotates by p = -j mod q.
 *
 * Complex weights (SC-FL), for N dividing 2q: an argument within tau below a boundary counts as on
 * it, tau = max(ftol |w|, ftol_abs) / |w| with the float tolerances of qsylvan_limdd_lim.h, the band
 * glimdd_wgt_cmp decides by, capped at a quarter sector; so a value on a boundary up to noise falls
 * in the sector above, and one within tau below 2 pi in sector 0. Exact weights (SC-EX), for N
 * dividing 8: the octant of w by the signs of re, im, re - im and re + im, worked out on the stored
 * rationals in place, never through a double image, and divided by 8 / N. A Debug build asserts
 * what N must divide. Reads the session's q; no Lace call, no weight made.
 */
uint32_t glimdd_wgt_sector(EVBDD_WGT w, uint32_t N);

/**
 * The clean of a scalar (SC-CL). On complex weights, with tol = max(ftol |w|, ftol_abs): a
 * component within tol of 0, -0 included, becomes +0; then a value within tol of 1 becomes 1; the
 * result is looked up only if a component moved, else w itself is returned. So a residue of noise
 * leaves no trace in the index, and the skip test, which compares indices, is as tolerant as the
 * sector. On exact weights, or floats merged at tolerance 0, w itself.
 */
EVBDD_WGT glimdd_wgt_clean(EVBDD_WGT w);

/* --- R4 and the root edge (design 1.3, 1.4; step T4) ------------------------------------- */

/**
 * The entry min_coset of qsylvan_limdd_group.h for a spec without X. NODE: the least element L*
 * of the class of the high label b of a node at var, sl and sr the stores of its children read at
 * var + 1 (MC0 to MC8), and in *undo the label U with |0>|w0> + |1> b |w1> =
 * U (|0>|w0> + |1> L* |w1>). EDGE: the least element of the coset of b modulo the store sr of its
 * target, read at var (SN3); sl is 1 and undo NULL.
 */
LIMDD_LIM glimdd_min_coset_diag(uint32_t var, LIMDD_LIM b, uint64_t sl, uint64_t sr, limdd_coset_mode_t mode,
                                LIMDD_LIM *undo);

/** The edge e, read at level, brought to its form of the note's def:snf, the least of its coset: SN0 to SN3. */
LIMDD glimdd_edge_canonical(uint32_t level, LIMDD e);

/* --- MakeEdge (design 1.1, 1.2; step T5) ------------------------------------------------ */

/**
 * The fully reduced edge read at var that denotes |0>|low> + |1>|high>, low and high read at
 * var + 1 with targets of this table and labels reduced or not (ME0 to ME9). A plain function:
 * no Lace call, so no collection inside it.
 */
LIMDD glimdd_makeedge(uint32_t var, LIMDD low, LIMDD high);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_CANON_H
