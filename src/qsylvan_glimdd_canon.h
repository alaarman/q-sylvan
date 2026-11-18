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
 * Milestone M3 landed this file in steps (design_m3.md 8): T0 the counters and the refusal, T3
 * the scalar normal form, T4 min_coset and the root edge, T5 MakeEdge. Milestone M4 takes MakeEdge
 * and the root edge to the groups with bit flips at its step U6 (design_m4.md 1.1, 1.5): they no
 * longer refuse a session with X, and what M4 lands later still does until its step lifts it.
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
 *                 (ME5a; without X only);
 *   r4_miss       min_coset NODE past the cache (MC0); r4_fast nothing to reduce (MC2); r4_reduce
 *                 the entry of the reduction of the top digits (MC3, counted before its test for
 *                 no rows); without X only: with X R4X counts in its own counters;
 *   snf_nodigit   a root label without digits (SN0); snf_fast a trivial store (SN2); snf_full the
 *                 reduction modulo the store (SN3);
 *   stab_lift     a lift by one level (ST2), stab_relevel a lift that only relevels the store
 *                 (ST2a), stab_store a store written (ST7), stab_pair the store of a node with two
 *                 children (ST5), stab_dead the store of a node with a zero edge (ST4).
 * With X (milestone M4) MakeEdge counts makeedge to node as here, and its own steps, the swap and
 * the twisted run, in the X counters of qsylvan_glimdd_xstab.h (swap, twisted_run, twisted_wins).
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

/* --- Hand-offs ThreadSanitizer cannot see (TSan builds only) ------------------------ */

/*
 * Two of M3's hand-offs between workers are ordered by fences, which ThreadSanitizer does not
 * model: an entry of Sylvan's operation cache, from the worker that puts it to a worker whose get
 * hits (the cache's own words race by design and are suppressed, D89 (b)), and a node's store,
 * from the worker that writes its handle into the node's slot to a worker that reads it there
 * (glimdd_node_stab's fences). The receiving worker then reads the label's bucket or the store's
 * cells, with no order after their writes in TSan's view. So in TSan builds the giving side
 * releases on a mark and the receiving side acquires on it, the mark chosen by a hash of the
 * cache's id and the entry's key words, or of GLIMDD_MARK_NODE_STAB and the node. There are 65536
 * marks, a byte each: two keys share one only when their hashes do, which adds an order TSan then
 * assumes but takes none away, where one word for all would order every receiver after every giver
 * and hide real races (6.1). Other builds compile nothing of it.
 */
#if defined(__SANITIZE_THREAD__)
#define GLIMDD_MARKS_TSAN 1
#elif defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define GLIMDD_MARKS_TSAN 1
#endif
#endif

/** The id that keys a node's store slot among the marks (no cache of Sylvan's has it). */
#define GLIMDD_MARK_NODE_STAB UINT64_MAX

#ifdef GLIMDD_MARKS_TSAN
#include <sanitizer/tsan_interface.h>

/** The number of marks, a power of two. */
#define GLIMDD_TSAN_MARKS 65536

/** TSan builds only: the marks' addresses, never written (defined in canon.c). */
extern const char glimdd_tsan_marks[GLIMDD_TSAN_MARKS];

/** The mark of a key: a cache's id (or GLIMDD_MARK_NODE_STAB) and four words, hashed. */
static inline void *
glimdd_tsan_mark(uint64_t id, uint64_t a, uint64_t b, uint64_t c, uint64_t d)
{
    uint64_t h = (id + UINT64_C(0x9E3779B97F4A7C15)) * UINT64_C(0xBF58476D1CE4E5B9);
    h = (h ^ a) * UINT64_C(0x94D049BB133111EB);
    h = (h ^ b) * UINT64_C(0xBF58476D1CE4E5B9);
    h = (h ^ c) * UINT64_C(0x94D049BB133111EB);
    h = (h ^ d) * UINT64_C(0xBF58476D1CE4E5B9);
    return (void *)&glimdd_tsan_marks[(h >> 32) & (GLIMDD_TSAN_MARKS - 1)];
}

/** Before the giving side's put or store: a release on its key's mark. */
#define GLIMDD_MARK_GIVE(id, a, b, c, d) __tsan_release(glimdd_tsan_mark((id), (a), (b), (c), (d)))
/** After the receiving side's hit or read: an acquire on its key's mark. */
#define GLIMDD_MARK_TAKE(id, a, b, c, d) __tsan_acquire(glimdd_tsan_mark((id), (a), (b), (c), (d)))
#else
#define GLIMDD_MARK_GIVE(id, a, b, c, d) ((void)0)
#define GLIMDD_MARK_TAKE(id, a, b, c, d) ((void)0)
#endif

/* --- The bit-flip family (design 0.4) --------------------------------------------- */

/**
 * Prints "glimdd: <what>: the bit-flip family comes with milestone M4" and stops the run with
 * exit status 1. What M3 adds called it on its first line in a session with X; since M4's step U6
 * MakeEdge, the root edge and BD1 no longer do, and the rest does until M4's step that lifts it.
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
 * The entry min_coset of qsylvan_limdd_group.h for a spec without X; with X only EDGE, which the
 * root edge and glimdd_min_coset_x, the entry with X, call (design_m4.md 1.5). NODE: the least element L*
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
 * var + 1 with targets of this table and labels reduced or not (ME0 to ME9; the note's def:fr,
 * thm:canon): one edge per state. With X (milestone M4, design_m4.md 1.1) a dead low branch moves
 * high with X_var on the root, R2 orients the children by node index before R4X, and with one
 * target the twisted run competes with the untwisted candidate. Under L2 the edge
 * carries the norm of the node's state, as limdd_makeedge's does. A plain function: no Lace call,
 * so no collection inside it, and it calls neither limdd_canon_count nor any lazy mode.
 */
LIMDD glimdd_makeedge(uint32_t var, LIMDD low, LIMDD high);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_CANON_H
