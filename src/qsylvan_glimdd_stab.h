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
 * Stabilisers of the generalised LIMDD (arXiv 2609.35271) in the diagonal family G(k,q): the
 * trivial bits a node keeps in its flags, and the store of a node, the Howell form of its group
 * L(v) of labels that fix it, interned by qsylvan_glimdd_module.h (design_m3.md 2; the note's
 * def:limstab, def:tbits, lem:trule, lem:lift1, lem:dead, prop:diag18).
 *
 * Handles are those of qsylvan_glimdd_module.h: 1 is the trivial group, and a store is read at a
 * level, the level of the node or one above it, where it is the store of the node's state with
 * |+> on the levels between (the note's thm:lift).
 *
 * Milestone M3 landed this file in two steps (design 8): T1 the trivial bits, T2 the stores. With X
 * in the group (milestone M4, qsylvan_glimdd_xstab.h) glimdd_tflags, glimdd_node_stab, glimdd_stab_at,
 * glimdd_stab_lift1 and glimdd_stab_dead take M4's rules and stores (design_m4.md 0.2), and the
 * functions named _diag, glimdd_tbit and glimdd_stab_pair stay for a spec without X. None makes a Lace
 * call; each needs a Lace worker, as interning does, and counts its steps in the caller's counter
 * block (design 7.5), with X also in M4's.
 */

#ifndef QSYLVAN_GLIMDD_STAB_H
#define QSYLVAN_GLIMDD_STAB_H

#include <stdbool.h>
#include <stdint.h>

#include "qsylvan_limdd_group.h"

#ifdef __cplusplus
extern "C" {
#endif

/* --- Trivial bits (design 2.5; step T1) ----------------------------------------------------- */

/**
 * The flag word of a new node (var, low, high), from its edges and its children's flags (TB):
 * bit i, for i <= k, is a known-true bit KT_i, which implies the note's T_i and is false when not
 * known; bit k + 1 is rho, 1 in this family. The caller passes it to limdd_makenode_flags; it reads
 * at most the two children's flag words, and var not at all. For a spec without X: rho = 1 holds
 * only there. With X it is milestone M4's glimdd_tflags_x (design_m4.md 2.7), whose bit k + 1 is
 * rho known and which reads var and the high label too.
 */
uint32_t glimdd_tflags(uint32_t var, LIMDD low, LIMDD high);

/**
 * The known-true bit KT_i of the node t: true for i > k and at the terminal, else its flag (TB).
 * False means "not known", never "a label other than I fixes the node".
 */
bool glimdd_tbit(LIMDD_TARG t, uint32_t i);

/**
 * The entry trivially_trivial of qsylvan_limdd_group.h for a spec without X: KT_0 of the node, bit
 * 0 of glimdd_tflags, which M1's makenode keeps in bit 63 of the node's low word.
 */
bool glimdd_trivially_trivial_diag(uint32_t var, LIMDD lo, LIMDD hi);

/* --- Stores (design 2.1 to 2.4, 2.6, 2.7; step T2) ------------------------------------------ */

/**
 * The store of the node t at its own level (ST1): 1 for the terminal and where KT_0 is set, with X
 * where KT_0 and rho are set, which then leaves node_stab alone; otherwise computed once from the
 * children's stores read at var + 1 and kept in M1's node_stab, where a collection keeps it for a
 * live node (design 2.7). With X the store is M4's ST1X (ST4X or NodeStab, design_m4.md 2.2).
 */
uint64_t glimdd_node_stab(LIMDD_TARG t);

/**
 * The store h, read at level + 1, read at level: the lift by one level of the note's lem:lift1 (ST2).
 * Kept in the operation cache only, so not valid across a collection (design 2.6, 2.7).
 */
uint64_t glimdd_stab_lift1(uint64_t h, uint32_t level);

/**
 * The store of the node t read at level, at most its own: ST2 over the levels between (ST3). With X
 * M4's ST3X: ST2X over the levels between, the trivial group and the leaf's included, as each lifted
 * level adds X there (design_m4.md 2.4).
 */
uint64_t glimdd_stab_at(uint32_t level, LIMDD_TARG t);

/** The entry stab_extend of qsylvan_limdd_group.h: the store s read at to, lifted to from <= to. */
uint64_t glimdd_stab_extend_diag(uint64_t s, uint32_t from, uint32_t to);

/**
 * The store of a node at var with one zero edge, s the store of its live child read at var + 1:
 * |1>|w> if low_dead, else |0>|w> (the note's lem:dead; ST4).
 */
uint64_t glimdd_stab_dead(uint32_t var, uint64_t s, bool low_dead);

/**
 * The store of a node at var with two live children, s0 and s1 their stores read at var + 1 (the
 * note's prop:diag18; ST5). The high label does not enter.
 */
uint64_t glimdd_stab_pair(uint32_t var, uint64_t s0, uint64_t s1);

/**
 * The entry stab_of_node of qsylvan_limdd_group.h for a spec without X: 1 where the node's KT_0 is
 * set, else ST4 or ST5, as ST1 picks them.
 */
uint64_t glimdd_stab_of_node_diag(uint32_t var, LIMDD lo, LIMDD hi, uint64_t s0, uint64_t s1);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_STAB_H
