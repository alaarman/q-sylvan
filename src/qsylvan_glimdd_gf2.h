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
 * Linear algebra over GF(2) on the X-parts of the generalised LIMDD (arXiv 2609.35271) with X in
 * the group, G(k,q,X): echelon forms that remember which inputs each row came from, the
 * reduced echelon form, coordinates over a basis, the intersection of two spans and the null space
 * of a list (design_m4.md 0.1; R4X's MX2 and NodeStab's NX3 use them).
 *
 * A row is an X-part, glimdd_xmask_t of qsylvan_glimdd_elem.h: qubit j is bit j % 64 of word j / 64.
 * The leading bit of a row is its lowest qubit, the top-most one (glimdd_xmask_lead), so "top-most
 * pivot first" is ascending lead. Every array lives in a scratch frame of the caller
 * (qsylvan_glimdd_scratch.h); no routine makes a Lace call or touches a table, and
 * glimdd_gf2_intersect and glimdd_gf2_nullspace open and close one frame of their own inside.
 *
 * In reduced echelon form the rows have strictly ascending leading bits and each leading bit is in
 * its own row alone; a space has exactly one such basis, which is how the stores keep R(S) (design
 * 2.1). Reducing a vector by an echelon form, top-most pivot first, leaves it 0 at every leading
 * bit, which makes it the least vector of its coset by glimdd_xmask_cmp (R4X's MX2, design 1.2).
 *
 * The capacities are the caller's: a form has no room for more rows than its cap, and no routine
 * can check it; ASan's scratch gap reports a row past the end. A form never holds more rows than
 * 64 x LIMDD_PAULI_WORDS, the bits of a row. Milestone M4 landed this file at step U1 (design 8).
 */

#ifndef QSYLVAN_GLIMDD_GF2_H
#define QSYLVAN_GLIMDD_GF2_H

#include <stdbool.h>
#include <stdint.h>

#include "qsylvan_glimdd_elem.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * An echelon form under construction: n rows in v, ascending lead (top-most pivot first). With
 * provenance, row i also carries ca[i] and cb[i], which inputs of the caller's two lists add up to it
 * (bit j of ca is input j of the first list); without it ca and cb are NULL.
 */
typedef struct {
    uint32_t        n;
    glimdd_xmask_t *v;
    glimdd_xmask_t *ca, *cb;
} glimdd_gf2_t;

/**
 * An empty form with room for cap rows (at most 64 x LIMDD_PAULI_WORDS are allocated, as no form
 * holds more), in the innermost open frame; ca and cb only with provenance.
 */
glimdd_gf2_t glimdd_gf2_alloc(uint32_t cap, bool provenance);

/**
 * Adds the row v with its provenance ca, cb (NULL for none) to an echelon form. Returns true if v
 * was independent of the rows, which then hold one more, v reduced, at its place by leading bit,
 * with its provenance reduced along; false if v reduced to zero, and then dep_ca and dep_cb (when
 * not NULL) receive the provenance of that zero combination, v's own ca and cb added to those of
 * the rows that cancelled it. On true they (when not NULL) receive 0. A form without provenance
 * takes NULL for all four.
 */
bool glimdd_gf2_insert(glimdd_gf2_t *B, const glimdd_xmask_t *v, const glimdd_xmask_t *ca, const glimdd_xmask_t *cb,
                       glimdd_xmask_t *dep_ca, glimdd_xmask_t *dep_cb);

/**
 * Reduces v by the rows, top-most pivot first, so that v is 0 at every leading bit, and adds the
 * provenance of each row it uses to ca and cb (each may be NULL; a form without provenance takes
 * NULL for both).
 */
void glimdd_gf2_reduce(const glimdd_gf2_t *B, glimdd_xmask_t *v, glimdd_xmask_t *ca, glimdd_xmask_t *cb);

/**
 * The reduced echelon form of an echelon form, in place, its provenance along: each leading bit
 * cleared from the other rows; the rows stay sorted by leading bit and keep their leading bits.
 */
void glimdd_gf2_rref(glimdd_gf2_t *B);

/**
 * The coordinates c of v over a basis of t rows in reduced echelon form (bit i of c for row i), and
 * true; false if v is outside their span, and then c is 0. t is at most 64 x LIMDD_PAULI_WORDS.
 */
bool glimdd_gf2_coords(uint32_t t, const glimdd_xmask_t *basis, const glimdd_xmask_t *v, glimdd_xmask_t *c);

/**
 * The intersection of the spans of U (nu rows) and V (nv rows), in reduced echelon form, into out:
 * Zassenhaus's method. Returns its dimension; out has room for min(nu, nv) rows. Any rows will do,
 * zero and dependent ones included.
 */
uint32_t glimdd_gf2_intersect(uint32_t nu, const glimdd_xmask_t *U, uint32_t nv, const glimdd_xmask_t *V,
                              glimdd_xmask_t *out);

/**
 * A basis of the vectors c of t bits (bit i its coordinate i) with an even number of common bits with
 * each of the nf masks f, so the kernel of the nf linear forms the masks give, into out in reduced
 * echelon form. Bits of f at t or above meet no such c and are ignored. Returns its dimension, t
 * less the rank of the forms; out has room for t rows, and t is at most 64 x LIMDD_PAULI_WORDS.
 */
uint32_t glimdd_gf2_nullspace(uint32_t nf, const glimdd_xmask_t *f, uint32_t t, glimdd_xmask_t *out);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_GF2_H
