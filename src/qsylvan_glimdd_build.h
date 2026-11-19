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
 * Direct builders of the generalised LIMDD (design_m3.md 5): a state from its amplitudes, the
 * towers of a phase polynomial (the paper's Theorem 4, read as an algorithm), IQP states before
 * their last H layer, Boolean states from a Sylvan BDD, and the terms of the QFT's phase
 * polynomial. Every node goes through MakeEdge, so what they build is canonical.
 *
 * Milestone M3 landed them in steps (design 8): T5 the build from amplitudes, T7 the others, T8 the
 * test hook.
 */

#ifndef QSYLVAN_GLIMDD_BUILD_H
#define QSYLVAN_GLIMDD_BUILD_H

#include <stddef.h>
#include <stdint.h>

#include <lace.h>
#include <sylvan.h>
#include <sylvan_platform.h>

#include "qsylvan_limdd_group.h"

#ifdef __cplusplus
extern "C" {
#endif

/** The amplitude of the basis state y, in which bit j is qubit j; ctx is the caller's. */
typedef EVBDD_WGT (*glimdd_amp_fn_t)(uint64_t y, void *ctx);

/**
 * A term of a phase polynomial: the r <= k + 2 qubits q[0] < ... < q[r - 1] of a hyperedge, and
 * its multiplicity m. Eight qubits hold k + 2 at M2's limit k = 6.
 */
typedef struct {
    uint8_t  r;
    uint8_t  q[8];
    uint32_t m;
} glimdd_term_t;

/**
 * BD1: the canonical edge, read at level, of the amplitudes fn(y, ctx) of the basis states whose
 * qubits above level are those of y; one task per subtree, every node through glimdd_makeedge, at
 * most 62 qubits (more stops the run). fn is called at the leaves, from any worker, and returns a
 * weight of the session's table, EVBDD_ZERO for 0; a weight is looked up there and not before, so
 * that no index is held across a collection. Takes a session with X too (milestone M4, step U6), as
 * MakeEdge does. Under ThreadSanitizer each
 * spawn marks its hand-offs both ways, so a ctx the caller filled before the call needs no mark of
 * its own. Called through glimdd_from_amps, a RUN of the task at level 0, as qsylvan_limdd_ops.h
 * exposes its operations. (No semicolon after a task's declaration: the macro ends in a function's,
 * and -Wpedantic reports an extra one.)
 */
TASK_DECL_4(LIMDD, glimdd_from_amps_task, uint32_t, uint64_t, glimdd_amp_fn_t, void *)
#define glimdd_from_amps(fn, ctx) RUN(glimdd_from_amps_task, 0, UINT64_C(0), fn, ctx)

/**
 * BD2: the tower of the state sum_y r^|y| w_p^f(y) |y>, f the phase polynomial of the nterms
 * terms, p dividing q (the paper's Theorem 4; r = 2 is its biased state), read at level 0. A term
 * of more than k + 2 qubits, or a p that does not divide q, stops the run with a message, exit 1,
 * before anything is built. Takes a session with X too (milestone M4, step U7). On the calling
 * worker, no Lace call.
 */
LIMDD glimdd_tower(const glimdd_term_t *terms, size_t nterms, uint32_t p, EVBDD_WGT r);

/**
 * BD3: the IQP state of the terms before its last H layer, D(d) |+>^n with |+> = |0> + |1>: one
 * label on the terminal edge, read at level 0, and no node. A term of more than k + 1 qubits, or a
 * p that does not divide q, stops the run as BD2's do. Takes a session with X too (milestone M4,
 * step U7), where the label's skip normal form reads the leaf's store with X.
 */
LIMDD glimdd_iqp_edge(const glimdd_term_t *terms, size_t nterms, uint32_t p);

/**
 * BD4: the Boolean state sum_y f(y) |y> of the Sylvan BDD f, its variable j qubit j, read at level
 * 0; without X every label I under low normalisation (the note's cor:bool). Takes a session with X
 * too (milestone M4, step U7), where cor:bool does not hold and labels may carry X-parts. On the
 * calling worker, no Lace call. It does more than read f's nodes: it sizes its memo by
 * sylvan_nodecount(f), which sets a mark bit in the first word of every node of f and clears it
 * again. So while it runs no other worker may touch those nodes at all: no other glimdd_from_bdd,
 * sylvan_nodecount or BDD operation on a BDD that shares a node with f, and no sylvan_makenode of
 * one of f's nodes, as Sylvan's table compares that word whole. A call that breaks this can count
 * too few nodes and then look for a free slot of a full memo for ever: it hangs, with no message.
 */
LIMDD glimdd_from_bdd(BDD f);

/**
 * BD5: writes the terms of the QFT's phase polynomial on 2 npairs qubits, for glimdd_tower at
 * p = q = 2^npairs, the pairs in the order pairs names (a permutation of 0 .. npairs - 1), into
 * out, which has room for npairs^2 terms, and returns how many.
 */
size_t glimdd_qft_terms(uint32_t npairs, const uint32_t *pairs, glimdd_term_t *out);

/**
 * The test hook of design 6.3: BD1 calls glimdd_build_gc_hook before each of its MakeEdge calls
 * while glimdd_build_gc_every is nonzero, and the hook collects (CALL(limdd_gc)) at every
 * glimdd_build_gc_every-th call a worker makes, each worker counting its own calls in its counter
 * block (qsylvan_glimdd_canon.h). The session's init sets it to 0, and only test_limdd_gen_gc sets
 * it otherwise, between operations. BD1 reads it on its path, so its word has a line of its own,
 * which nothing writes while operations run: glimdd_build_gc_every names that word, a uint64_t
 * lvalue.
 */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    uint64_t every;
} glimdd_build_gc_line_t;

_Static_assert(_Alignof(glimdd_build_gc_line_t) == SYLVAN_SHARING_PAD &&
                   sizeof(glimdd_build_gc_line_t) % SYLVAN_SHARING_PAD == 0,
               "the hook's word shares no line");

extern glimdd_build_gc_line_t glimdd_build_gc_line;
#define glimdd_build_gc_every (glimdd_build_gc_line.every)

VOID_TASK_DECL_0(glimdd_build_gc_hook)

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_BUILD_H
