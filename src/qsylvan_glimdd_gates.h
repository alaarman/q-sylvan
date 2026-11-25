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
 * Gates of the generalised LIMDD (arXiv 2609.35271), milestone M5 (design_m5.md 0.1, 1, 2 and 5;
 * the note's sec:gates): the group's two gate entries, which tell whether a gate is a label of the
 * session's group (gate_label, the note's lem:member and cor:member) and take out of a label what
 * commutes with a gate (split_gate, lem:hoist); the codes that name a gate in a task's arguments and
 * cache keys; the update of a root label by a gate of the group (cor:gate-root); the recursions for
 * the other gates (lem:recurse, cor:recurse-canon); the public gate calls; M5's counters and its
 * test hook.
 *
 * Milestone M5 lands this file in steps (design 7): V0 the counters, the hook and the session's
 * start and end, with every other function a stub that names its step and stops the run; V1 the
 * entries, the codes and the angle snap; V2 the root label; V3 the diagonal recursion; V4 the
 * recursion at a target (with no control); V5 the controls and the public calls.
 *
 * COUNTERS (design 5.1, 6.8). Each worker counts in a block of its own, made at its first increment
 * (GLIMDD_GCOUNT) by sylvan_alloc_padded, so that it starts on a SYLVAN_SHARING_PAD boundary and
 * shares no line with another worker's block or any other allocation. Only its owner writes it, and
 * it is read anew at every increment, never held across SPAWN or SYNC. glimdd_gstats_read sums every
 * worker's block between operations; the session's quit frees them.
 *
 * THE TEST HOOK (design 5.4). While glimdd_gates_gc_line.every is nonzero, each of M5's tasks calls
 * glimdd_gates_gc_hook at its entry, where its only live values are its protected arguments; the hook
 * counts the call in the worker's block and collects at every every-th call of that worker. The word
 * is 0 from the session's init on, and only the tests set it otherwise, between operations:
 * test_limdd_gen_opsgc, and in test_limdd_gen_ops the part op0 for the word and the hook alone and the
 * part op13 for its gates with the hook at every task entry; it
 * has a line of its own.
 */

#ifndef QSYLVAN_GLIMDD_GATES_H
#define QSYLVAN_GLIMDD_GATES_H

#include <stdbool.h>
#include <stdint.h>

#include <lace.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_canon.h"
#include "qsylvan_limdd_group.h"
#include "sylvan_edge_weights.h"

#ifdef __cplusplus
extern "C" {
#endif

/* --- The group's two entries (design 0.3) ----------------------------------------------- */

/**
 * GL (design 1.1; step V1): the gate as a label of the session's group, or 0 if it is not one. Every
 * label it returns has scalar 1, but Y, whose form in the group is -i Z X. A phase's qubits may come
 * in any order; it stops the run (exit 1, with a message) on a qubit named twice, on no qubit or more
 * than 4, on a qubit outside the session and on m = 0.
 */
LIMDD_LIM glimdd_gate_label(const limdd_gate_desc_t *g);

/**
 * SG (design 2.2; step V1): l as outer times inner, outer commuting with every gate on the nq qubits
 * (every diagonal one if diagonal), and inner = outer^-1 l; returns outer and writes *inner. Counts
 * hoist when outer is not the identity.
 */
LIMDD_LIM glimdd_split_gate(LIMDD_LIM l, const uint32_t *qubits, uint32_t nq, bool diagonal, LIMDD_LIM *inner);

/* --- Gate codes (design 0.1, 5.3; step V1) ------------------------------------------------ */

/*
 * What a recursion's arguments and cache keys name a gate by, so that no weight index is held in
 * them. Bits 62 and 63 of a code are its kind, so that the two kinds of diagonal code that share the
 * cache id CACHE_GLIMDD_PHASE (a phase and a gate id) never meet; the payload lies in bits 0 to 47.
 */

/** A list of 1 to 4 distinct qubits, each plus one in 16 bits, ascending from the low bits; stops the run otherwise. */
uint64_t glimdd_qlist(const uint32_t *qubits, uint32_t nq);

/** The first qubit of a list. */
static inline uint32_t
glimdd_qlist_first(uint64_t l)
{
    return (uint32_t)(l & 0xffff) - 1;
}

/** The list without its first qubit. */
static inline uint64_t
glimdd_qlist_rest(uint64_t l)
{
    return l >> 16;
}

/** The kind of a code: bits 62 and 63. */
#define GLIMDD_CODE_KIND(c) ((uint32_t)((uint64_t)(c) >> 62))

/** Kind 0: the phase (R_m)^j, (m, j) reduced to (m', j') with j' < m' < 2^24; its weights (1, w_m^j). */
uint64_t glimdd_dcode_phase(uint32_t m, uint32_t j);
/** Kind 1: a diagonal gate id below 2^24; its weights gates[id][0] and gates[id][3]. */
uint64_t glimdd_dcode_gateid(uint32_t gateid);
/** Kind 2: the projector on bit b; its weights (1 - b, b). */
uint64_t glimdd_dcode_proj(int b);
/** The two weights of a diagonal code, looked up at their use and never held across a Lace call. */
void glimdd_dcode_weights(uint64_t code, EVBDD_WGT *w0, EVBDD_WGT *w1);
/** Kind 0: a gate id; its entries gates[id]. */
uint64_t glimdd_ucode_gateid(uint32_t gateid);
/** Kind 1: the restriction to bit b, whose two rows are each (1 - b, b): the half b put on both halves. */
uint64_t glimdd_ucode_restrict(int b);
/** The four entries of a code (u00, u01, u10, u11), looked up at their use. */
void glimdd_ucode_weights(uint64_t code, EVBDD_WGT u[4]);
/** Whether a gate id is a phase (R_m)^j (I, Z, S, Sdag, T, Tdag, Rk(k) and Rk_dag(k) for k <= 16), and which. */
bool glimdd_gateid_phase(uint32_t gateid, uint32_t *m, uint32_t *j);
/** The float snap of design 1.1: whether theta is 2 pi c / q up to its tolerance, and c in 0 .. q - 1. */
bool glimdd_angle_digit(double theta, uint32_t q, uint32_t *c);

/* --- RL (design 1.2; step V2) --------------------------------------------------------------- */

/**
 * The gate U, a label of the session's group, applied to e at the root (e read at level 0); the result in
 * skip normal form at level 0, on e's target (the note's cor:gate-root): no node is made. Counts gate_root.
 * U = 0, glimdd_gate_label's answer for a gate outside the group, stops the run.
 */
LIMDD glimdd_apply_label(LIMDD e, LIMDD_LIM U);

/* --- The recursions (design 2.3, 2.4; steps V3 to V5) --------------------------------------- */

/*
 * Each reads e at a level at or above every qubit the gate has left. (No semicolon after a task's
 * declaration: the macro ends in a function's, and -Wpedantic reports an extra one.)
 */
TASK_DECL_3(LIMDD, glimdd_diag_task, LIMDD, uint64_t, uint64_t)             /* e, qlist A, dcode (V3)            */
TASK_DECL_3(LIMDD, glimdd_gate_task, LIMDD, uint64_t, uint32_t)             /* e, ucode, target (V4)             */
TASK_DECL_4(LIMDD, glimdd_cgate_task, LIMDD, uint64_t, uint64_t, uint32_t)  /* e, ucode, controls above, target (V5) */

/*
 * ThreadSanitizer builds only (D284, D293): the ids under which a spawn of glimdd_plus_task (from plus itself and from
 * the recursion at a target, in the two files) and its result are handed over, on M3's hashed marks keyed by plus's
 * three arguments. No cache uses them.
 */
#define GLIMDD_MARK_PL_SPAWN (UINT64_MAX - 3)
#define GLIMDD_MARK_PL_DONE (UINT64_MAX - 4)

/* --- The public gate calls (design 2.8, 3.6; steps V3 and V5) ------------------------------- */

/*
 * e is read at level 0 and protected by the caller; each result is in skip normal form at level 0.
 * The signatures are those of the runner's table of gate operations; nqubits is the session's.
 */

/** The phase (R_m)^j, controlled by all of the nq qubits but one (it is symmetric in them), on those nq qubits (V3). */
LIMDD glimdd_phase_gate(LIMDD e, const uint32_t *qubits, uint32_t nq, uint32_t m, uint32_t j);
/** The gate id on target (V5). */
LIMDD glimdd_gate(LIMDD e, uint32_t gateid, uint32_t target, uint32_t nqubits);
/** The gate id on target, controlled by the nc controls, in any position (V5). */
LIMDD glimdd_cgate(LIMDD e, uint32_t gateid, const uint32_t *controls, uint32_t nc, uint32_t target, uint32_t nqubits);
/** One control, in either position; sets *ok (V5). */
LIMDD glimdd_cgate_either(LIMDD e, uint32_t gateid, uint32_t control, uint32_t target, uint32_t nqubits, bool *ok);
/** The swap of qubits a and b, as three controlled X (V5). */
LIMDD glimdd_swap(LIMDD e, uint32_t a, uint32_t b, uint32_t nqubits);

/* --- Counters (design 5.1, 6.8; step V0) --------------------------------------------------- */

/**
 * The counters, in the order of glimdd_gstats_t:
 *   gate_root   a gate applied as a root label (RL);
 *   hoist       a label split by SG with a nontrivial outer part;
 *   diag_miss   an entry of the diagonal recursion computed (a cache miss), gate_miss one of the
 *               recursion at a target, cgate_miss one of the recursion with controls above,
 *               plus_miss one of plus;
 *   below       a gate with a control below its target, applied by projections (design 2.5);
 *   swap        a swap (design 2.6);
 *   projects, restricts, samples   the calls of glimdd_project, glimdd_restrict and glimdd_sample.
 */
#define GLIMDD_GSTATS_FIELDS(X)                                                                     \
    X(gate_root) X(hoist) X(diag_miss) X(gate_miss) X(cgate_miss)                                 \
    X(plus_miss) X(below) X(swap) X(projects) X(restricts) X(samples)

/** The counts of design 6.8, summed over the workers by glimdd_gstats_read (canon.h's member macro). */
typedef struct {
    GLIMDD_GSTATS_FIELDS(GLIMDD_STATS_MEMBER)
} glimdd_gstats_t;

/** How many counters glimdd_gstats_t has. */
enum { GLIMDD_GSTATS_COUNT = 0 GLIMDD_GSTATS_FIELDS(GLIMDD_STATS_ONE) };

_Static_assert(GLIMDD_GSTATS_COUNT == 11 && sizeof(glimdd_gstats_t) == GLIMDD_GSTATS_COUNT * sizeof(uint64_t),
               "the counters of design 6.8, one word each");

/**
 * One worker's block: its counters, and gc_hook, the count of the test hook's calls on that worker
 * (design 5.4), which glimdd_gstats_read leaves out.
 */
typedef struct {
    glimdd_gstats_t stats;
    uint64_t        gc_hook;
} glimdd_gblock_t;

_Static_assert(sizeof(glimdd_gblock_t) == 96, "eleven counters and the hook's count, 96 bytes, padded to whole lines");

/**
 * The calling thread's block, NULL until its first increment and again after the session's quit.
 * Read anew at every increment: never held across SPAWN or SYNC.
 */
extern SYLVAN_TLS glimdd_gblock_t *glimdd_gtls_block;

/** Makes the calling thread's block, zeroed and padded, and points glimdd_gtls_block at it. */
glimdd_gblock_t *glimdd_gblock_make(void);

/** Counts one event on the calling thread's block, made at the first increment. */
#define GLIMDD_GCOUNT(f) ((glimdd_gtls_block != NULL ? glimdd_gtls_block : glimdd_gblock_make())->stats.f++)

/**
 * The counters of every worker, and of the caller if it is no worker, summed into *out: a TOGETHER
 * task in which each worker adds its own block, so it is called between operations, with no worker
 * counting. A thread with no block adds zeros.
 */
void glimdd_gstats_read(glimdd_gstats_t *out);

/* --- The session ------------------------------------------------------------------------------ */

/** Called by the group's init, after M4's call: sets the hook's word to 0. It allocates nothing and makes no cell. */
void glimdd_gates_session_init(void);

/**
 * Called by the group's quit, after M4's call: frees every worker's counter block, and the caller's
 * if it is no worker, and clears their pointers, so that the next session counts from zero.
 */
void glimdd_gates_session_quit(void);

/* --- The test hook (design 5.4) ---------------------------------------------------------------- */

/** The hook's word on a line of its own: 0 but in the tests (opsgc, ops's op0 and op13), which set it between operations. */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    uint64_t every;
} glimdd_gates_gc_line_t;

_Static_assert(_Alignof(glimdd_gates_gc_line_t) == SYLVAN_SHARING_PAD &&
                   sizeof(glimdd_gates_gc_line_t) % SYLVAN_SHARING_PAD == 0,
               "the hook's word shares no line");

extern glimdd_gates_gc_line_t glimdd_gates_gc_line;

/**
 * The hook: while glimdd_gates_gc_line.every is nonzero, counts the call in the worker's block
 * (gc_hook) and collects, CALL(limdd_gc), at every every-th call of that worker.
 */
VOID_TASK_DECL_0(glimdd_gates_gc_hook)

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_GATES_H
