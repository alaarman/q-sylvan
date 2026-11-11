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
 * Interned stabiliser groups of the generalised LIMDD: the data of the note's lem:LRtheta in the
 * stab table of a session (qsylvan_glimdd_label.h).
 *
 * THE DATA
 *
 * A LIM-stabiliser S at level l is
 *   - L(S), its diagonal part, as the Howell form over Z_q of rows [d ..., c]: digits in order (15)
 *     on the columns of the level (qsylvan_glimdd_sets.h), the phase c last. With X, L has even
 *     phases, and a row is the element (2c, d, 0);
 *   - the RREF basis r_1, ..., r_t of R(S) = {x(s) : s in S} over GF(2), the leading bit of an X-part
 *     its top-most qubit, which is its lowest qubit index (glimdd_xmask_lead);
 *   - for each r_i the least element (p, d, r_i) of its fibre, p in Z_2q (glimdd_fibre_min).
 * These determine S and are determined by it, so two handles at one level are equal iff the groups
 * are. Normalising arbitrary data is milestone M4's: glimdd_stab_intern takes the data canonical,
 * which a Debug build recomputes and asserts.
 *
 * THE HANDLE
 *
 * The stab table holds two kinds of 16-byte cells.
 *
 *     list cell:  word0 = a row word (phase:24 | body index:40), word1 = the next cell, 0 at the end
 *     root cell:  word0 = nL << 40 | the head of the first list
 *                 word1 = (dual:1, level:8, t:8, root:1, 0:6) << 40 | the head of the fibre list
 *
 * The first list holds the Howell rows of L (or of E = L^perp when the dual bit is set), in pivot
 * order, each a body with no X cell and the phase c in Z_q; the fibre list holds the t fibre elements
 * in the RREF order of their X-parts, top-most pivot first, each a body with its X cells and the
 * phase p in Z_2q, unhalved. The root bit makes a root cell's word1 at least 2^46, while a list
 * cell's word1, a tail, is below 2^40, so no bucket is both. A handle is a root cell's index, at
 * least 2. Handle 1 is the trivial group {I} and has no cell; 0 is "not computed" and no handle.
 *
 * Primal or dual: without X, and with the session's dual storage on, E is stored instead of L iff
 * 2 len(L) > (M_l + 1) Omega(q), so iff it is strictly shorter, with len the composition length
 * (glimdd_hlength). With X, or with dual storage off, always L. The rule is a function of L, so
 * handles stay canonical.
 *
 * COLUMN MAPS
 *
 * Rows go in and come out on the columns of a column map: GLIMDD_CMAP_FULL, the level's full layout,
 * or an explicit list of the active sets in order (15), the phase after them. The Howell form over
 * columns that hold every row's support is the full form with its zero columns removed, so both give
 * the same handle. A dual (E) needs every column of its level and is computed on the full layout.
 *
 * MEMORY AND COST
 *
 * Matrices and elements live in the caller's scratch frames (qsylvan_glimdd_scratch.h); a matrix that
 * a routine fills is allocated by the caller beforehand (glimdd_mat_alloc), with cap at least its
 * ncols, the most rows of a form. Every lookup on the stab table is checked, as every lookup of
 * qsylvan_glimdd_label.h is: a full table stops the run, naming it. Interning costs a lookup per body
 * cell it conses, X cells included (on the body table), one per list cell and one for the root (on
 * the stab table). Without NDEBUG thread-local counters count the stab table's lookups and its cell
 * reads, apart from the collector's walk; with NDEBUG they do not exist. No routine makes a Lace
 * call; those that intern need a Lace worker.
 */

#ifndef QSYLVAN_GLIMDD_MODULE_H
#define QSYLVAN_GLIMDD_MODULE_H

#include <stdbool.h>
#include <stdint.h>

#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_sets.h"

#ifdef __cplusplus
extern "C" {
#endif

/* --- Column maps -------------------------------------------------------------- */

/**
 * The columns of rows at a level: n digit columns, the sets whose okeys are listed in strictly
 * ascending order (so order (15)), each inside the level's qubits and of at most k + 1 of them, and
 * the phase as column n.
 */
typedef struct {
    uint32_t        n;
    const uint64_t *okey;
} glimdd_cmap_t;

/** The level's full layout: M_l digit columns and the phase. Every column map argument takes it. */
#define GLIMDD_CMAP_FULL ((const glimdd_cmap_t *)NULL)

/** The columns of rows on the map at a level, the phase included. */
uint32_t glimdd_cmap_ncols(const glimdd_cmap_t *map, uint32_t level);

/** The column of the set with this skey on the map at a level; GLIMDD_NOPIV if the map has no such column. */
uint32_t glimdd_cmap_col(const glimdd_cmap_t *map, uint32_t level, uint64_t skey);

/** The skey of the set at digit column c of the map at a level. */
uint64_t glimdd_cmap_skey(const glimdd_cmap_t *map, uint32_t level, uint32_t c);

/** Sorts n okeys in place, ascending, and drops repeats; returns how many are left. For a map's list. */
uint32_t glimdd_cmap_sort(uint32_t n, uint64_t *okey);

/* --- Handles ------------------------------------------------------------------- */

/** The trivial group {I}: no cell, at every level. */
#define GLIMDD_STAB_TRIVIAL UINT64_C(1)

/** What glimdd_stab_level says of the trivial group, which has no level. */
#define GLIMDD_STAB_NOLEVEL UINT32_MAX

/**
 * The handle of the data (L, t fibres) at a level. L is a Howell form over Z_q on the map's columns,
 * with piv[] filled, and the fibres, at the level, are in the RREF order of their X-parts, each the
 * minimum of L f for its own f (glimdd_fibre_min modulo L); t is 0 in a group without X. A Debug build
 * recomputes all of it and asserts. No rows and no fibres give GLIMDD_STAB_TRIVIAL with no lookup.
 * Without X and with dual storage on, a long L is stored as its dual, as the file's comment says; the
 * dual is computed on the full layout, so a map holding a set with no column at the level stops the
 * run there with a message, in every build.
 */
uint64_t glimdd_stab_intern(uint32_t level, const glimdd_cmap_t *map, const glimdd_mat_t *L, uint32_t t,
                            const glimdd_xel_t *fib);

/**
 * The handle of L = E^perp at a level, for E a Howell form over Z_q on the level's full layout: the
 * rule of primal or dual is applied to len(L) = (M_l + 1) Omega(q) - len(E), so that this gives the
 * handle glimdd_stab_intern gives L. It stores E if the rule says so, and otherwise interns L, after
 * one glimdd_hdual.
 */
uint64_t glimdd_stab_intern_dual(uint32_t level, const glimdd_mat_t *E);

/**
 * The stored data of a handle at its level: the rows of its first list into L, on the map's columns,
 * with nrows and piv[] (E's rows for a dual handle, see glimdd_stab_is_dual), and its t fibres as an
 * array of elements in the innermost open frame, in *fib (NULL if none). L comes from the caller, of
 * glimdd_cmap_ncols columns and with cap at least the rows stored; the map must hold the support of
 * every row stored, and every fibre's digits and X bits must lie in Q_level, or the run stops with a
 * message, in every build. GLIMDD_STAB_TRIVIAL gives no rows and no fibres and reads no cell. A Debug
 * build asserts that h is a root cell at that level, and that a row's body has no X cell.
 */
void glimdd_stab_load(uint64_t h, uint32_t level, const glimdd_cmap_t *map, glimdd_mat_t *L, uint32_t *t,
                      glimdd_xel_t **fib);

/**
 * L of a handle, on the map's columns, as glimdd_stab_load does for a primal handle; a dual handle's
 * E is turned into L by one glimdd_hdual. L's cap must be at least its ncols. GLIMDD_STAB_TRIVIAL
 * gives no rows and reads no cell.
 */
void glimdd_stab_load_primal(uint64_t h, uint32_t level, const glimdd_cmap_t *map, glimdd_mat_t *L);

/** The rows of the first list (L's, or E's if dual), from the root cell alone; 0 for the trivial group. */
uint32_t glimdd_stab_nrows(uint64_t h);

/** The fibres t, from the root cell alone; 0 for the trivial group. */
uint32_t glimdd_stab_nfib(uint64_t h);

/** The level, from the root cell alone; GLIMDD_STAB_NOLEVEL for the trivial group. */
uint32_t glimdd_stab_level(uint64_t h);

/** Whether the first list holds E = L^perp, from the root cell alone; false for the trivial group. */
bool glimdd_stab_is_dual(uint64_t h);

/** The composition length of L(S), and the fibres in *t: |S| = |L(S)| 2^t. 0 and 0 for the trivial group. */
uint64_t glimdd_stab_length(uint64_t h, uint32_t *t);

/**
 * The same lists at another level: one root cell, one checked lookup, and no list cell looked up.
 * For a primal handle whose rows and fibres act inside Q_level. That is not checked here, as it would
 * read every cell; a load at that level stops the run if they do not. A dual handle, whose E depends on
 * its level's columns, or a level past the session's qubits stops the run with a message, in every
 * build. So does a level above the root's (a larger index) where the rule of primal or dual says dual:
 * with dual storage on and without X that is checked, which reads the rows once (the root and its
 * first list, and their bodies' cells); every other relevel reads the root cell alone, and none ever
 * stores E. GLIMDD_STAB_TRIVIAL gives itself, with no lookup.
 */
uint64_t glimdd_stab_relevel(uint64_t h, uint32_t level);

/* --- Least elements and membership ----------------------------------------------- */

/**
 * e becomes the least element of L e, in place, for H the Howell form over Z of L (Z = Z_q) on the full
 * layout of e's level: [d ..., floor(p / 2)] reduced modulo H, the parity of p kept, x left alone. As L
 * has even phases and the order compares the digits before the phase, that is the least.
 */
void glimdd_fibre_min(const glimdd_zn_t *Z, const glimdd_mat_t *H, glimdd_xel_t *e);

/**
 * e becomes the least element of e S, in place, for the handle h of S at e's level (the note's def:snf
 * and lem:normal (iii)): for each fibre in order, e times it on the right when x(e) has its pivot
 * qubit; then glimdd_fibre_min modulo the Howell form of phi_x(L(S)) for that x. The trivial group
 * leaves e as it is.
 */
void glimdd_coset_min(uint32_t level, uint64_t h, glimdd_xel_t *e);

/**
 * Whether e is in the group S of h, at e's level: x(e) reduced to 0 by right products with the
 * fibres, and then an even phase and the row [d ..., p / 2] in span(L(S)).
 */
bool glimdd_stab_contains(uint64_t h, const glimdd_xel_t *e);

/* --- Collection ---------------------------------------------------------------- */

/**
 * Mark a handle live, with its cells and their bodies: nothing for h <= 1; nothing more if its root
 * cell was marked already, as a marked root means its walk has begun. Otherwise each of the two lists,
 * cell by cell: the row's body first, then the cell, stopping at a cell marked already, from which its
 * marker walks on. On all marking workers at once, with llmsset_mark. Its reads are not counted.
 */
void glimdd_stab_mark(uint64_t h);

/* --- Test readers -------------------------------------------------------------- */

/** A stab cell's raw words: one read of an occupied bucket. */
void glimdd_stab_cell(uint64_t i, uint64_t *w0, uint64_t *w1);

#ifndef NDEBUG
/** Debug builds only: zero the calling thread's counters of stab lookups and stab cell reads. */
void glimdd_stab_count_reset(void);

/** Debug builds only: the stab table's lookups the calling thread made since the last reset, hits too. */
uint64_t glimdd_stab_count_lookups(void);

/** Debug builds only: the reads of a stab cell the calling thread made since the last reset. */
uint64_t glimdd_stab_count_reads(void);
#endif

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_MODULE_H
