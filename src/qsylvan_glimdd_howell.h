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
 * Submodules of Z_N^c as Howell forms, for the generalised LIMDD, over any
 * 1 <= N <= 65536 chosen at run time.
 *
 * THE FORM
 *
 * The Howell form of a module (a row span), in the caller's column order, is the
 * unique matrix with
 *   - no zero rows, and rows by strictly increasing pivot column (the pivot is
 *     the first nonzero entry);
 *   - every pivot a divisor of N (a pivot entry a is scaled by a unit to gcd(a, N));
 *   - every entry above a pivot p (same column, earlier rows) in [0, p);
 *   - the Howell property: whatever the column c, an element of the module that is 0
 *     in every column before c is a combination of the rows whose pivot is at c or
 *     later. That is why a form holds completion rows (N/p) row: over Z_4,
 *     span{(2,1)} has the form {(2,1), (0,2)}.
 * Over Z_1 every module is 0 and every form is empty. The form is unique per module
 * (Howell 1986; Storjohann's thesis, ch. 4), so it does not depend on the generators
 * or on the order of elimination, and two modules are equal iff their forms are.
 *
 * MATRICES AND MEMORY
 *
 * A matrix lives in a scratch frame (qsylvan_glimdd_scratch.h): open a frame and call
 * glimdd_mat_alloc. A routine takes its own temporaries from a frame it opens and
 * closes, so an <out> matrix must already exist in the caller's frame. No routine
 * makes a Lace call, and each is safe to run on any number of workers at once.
 *
 * An <out> matrix needs cap >= ncols, the most rows a form can have, and the ncols
 * the routine says. It may be one of the inputs, if that has the right shape.
 *
 * glimdd_howell works in place and appends a completion row per pivot at worst, so
 * it needs cap >= nrows + ncols. Lanes are read modulo N where a routine takes a
 * matrix or a vector, as the lanes of a matrix can hold more than an entry of Z_N;
 * a form's lanes are in [0, N). A form's piv[] says where its pivots are: a routine
 * given a form relies on it, so fill it with glimdd_mat_find_pivots if the rows came
 * from elsewhere.
 *
 * COST
 *
 * For r input rows and c columns, in operations in Z_N: glimdd_howell takes
 * O(c (r + c) c), plus O(c log N) for the units of its pivots and O(log N) per merge
 * of two rows, and (r + c) stride lanes of scratch. glimdd_hreduce takes O(rank c).
 */

#ifndef QSYLVAN_GLIMDD_HOWELL_H
#define QSYLVAN_GLIMDD_HOWELL_H

#include <stdbool.h>
#include <stdint.h>

#include "qsylvan_glimdd_zn.h"

#ifdef __cplusplus
extern "C" {
#endif

/** In piv[]: this row is no row of a form. */
#define GLIMDD_NOPIV UINT32_MAX

/** A dense matrix over Z_N, of rows of lanes. */
typedef struct {
    glimdd_dig_t *e;                /* row-major; row i at e + i * stride */
    uint32_t     *piv;              /* pivot column per row of a form, GLIMDD_NOPIV for none */
    uint32_t      nrows, ncols;
    uint32_t      stride;           /* ncols rounded up to 8 lanes (16 bytes), for SIMD later */
    uint32_t      cap;              /* rows allocated: the inputs plus ncols completions */
} glimdd_mat_t;

/** A matrix with no rows yet, in the innermost open frame: its lanes are 0, its piv[] GLIMDD_NOPIV. */
glimdd_mat_t glimdd_mat_alloc(uint32_t cap, uint32_t ncols);

/** Row i of A. */
static inline glimdd_dig_t *
glimdd_mat_row(const glimdd_mat_t *A, uint32_t i)
{
    return A->e + (size_t)i * A->stride;
}

/** Fills piv[] from the entries: the first nonzero lane of each row, GLIMDD_NOPIV for a zero row. */
void glimdd_mat_find_pivots(glimdd_mat_t *A);

/**
 * Entries modulo N' = Zto->N for N' dividing N, in place, for the CRT parts of a
 * module: what the rows were as a form says nothing about what they are now, so
 * piv[] becomes GLIMDD_NOPIV. Run glimdd_howell over Zto on the result.
 */
void glimdd_mat_reduce(const glimdd_zn_t *Zto, glimdd_mat_t *A);

/** The Howell form of the rows of A, in place: fills piv[], sets nrows and returns it. */
uint32_t glimdd_howell(const glimdd_zn_t *Z, glimdd_mat_t *A);

/**
 * Reduces x modulo span(H) in place: row by row, x -= floor(x_c / p) row, with p the
 * row's pivot entry and c its column. Comparing lanes as integers in [0, N), first lane
 * first, x ends as the smallest vector of its coset, which is 0 iff x is in span(H).
 * With the phase as the last column, the phase is minimised last. x has H->ncols lanes.
 */
void glimdd_hreduce(const glimdd_zn_t *Z, const glimdd_mat_t *H, glimdd_dig_t *x);

/** Whether x, of H->ncols lanes, is in span(H). */
bool glimdd_hmember(const glimdd_zn_t *Z, const glimdd_mat_t *H, const glimdd_dig_t *x);

/**
 * The composition length of span(H): the sum over the pivots p of Omega(N/p); log_p
 * of its size for N = p^e, the rank for prime N. Exact at any size.
 */
uint64_t glimdd_hlength(const glimdd_zn_t *Z, const glimdd_mat_t *H);

/** |span(H)|, the product over the pivots p of N/p; UINT64_MAX if it does not fit. */
uint64_t glimdd_hsize(const glimdd_zn_t *Z, const glimdd_mat_t *H);

/** The Howell form of span A + span B. Returns its rank. */
uint32_t glimdd_hsum(const glimdd_zn_t *Z, const glimdd_mat_t *A, const glimdd_mat_t *B, glimdd_mat_t *out);

/**
 * The Howell form of span A cap span B (Zassenhaus): take the Howell form of
 * [[A, A], [B, 0]], keep its rows that are 0 on the left half, and cut each to its
 * right half. Right over Z_N only because of the Howell property; an echelon form
 * would not do. Returns its rank.
 */
uint32_t glimdd_hcap(const glimdd_zn_t *Z, const glimdd_mat_t *A, const glimdd_mat_t *B, glimdd_mat_t *out);

/**
 * The Howell form of {c in Z_N^s : sum_i c_i A_i = 0}, for the s = A->nrows rows of A;
 * out->ncols = s. Without rows it is the empty form. Returns its rank.
 */
uint32_t glimdd_hkernel(const glimdd_zn_t *Z, const glimdd_mat_t *A, glimdd_mat_t *out);

/**
 * A solver for the first s rows of gens: the full Howell form of [gens | I_s], with
 * out->ncols = gens->ncols + s. Returns its rank.
 */
uint32_t glimdd_hsolver(const glimdd_zn_t *Z, const glimdd_mat_t *gens, uint32_t s, glimdd_mat_t *out);

/**
 * Whether b, of S->ncols - s lanes, is in the span of the generators of the solver S
 * (over s generators, the same s as for glimdd_hsolver), and if it is, a witness w of
 * s lanes with sum_i w_i gens_i = b. With y = hreduce(S, [b | 0]): no solution iff the
 * first lanes of y are not all 0, else w = -y[the last s lanes]. So -w is the least
 * element of its coset modulo the kernel, not the least solution: 2 c = 2 over Z_4
 * gives w = 3.
 */
bool glimdd_hsolve(const glimdd_zn_t *Z, const glimdd_mat_t *S, uint32_t s, const glimdd_dig_t *b,
                   glimdd_dig_t *w);

/**
 * The Howell form of the annihilator {e in Z_N^ncols : sum_i e_i l_i = 0 for all l in
 * span(H)}, the kernel of the transpose of H; for span(H) = 0, the whole space. Over
 * Z_N, a Frobenius ring, the dual of the dual is the module, and the two lengths add
 * up to ncols Omega(N). ncols = H->ncols = out->ncols, and every column of the level
 * must be there: a column on which H vanishes still counts. Returns its rank.
 */
uint32_t glimdd_hdual(const glimdd_zn_t *Z, const glimdd_mat_t *H, uint32_t ncols, glimdd_mat_t *out);

/**
 * The implementations of the routines above, which the tests loop over, skipping the
 * N an engine refuses. The routines above are the first entry's.
 */
typedef struct {
    const char *name;
    bool (*accepts)(const glimdd_zn_t *Z);
    uint32_t (*howell)(const glimdd_zn_t *Z, glimdd_mat_t *A);
    void (*hreduce)(const glimdd_zn_t *Z, const glimdd_mat_t *H, glimdd_dig_t *x);
    bool (*hmember)(const glimdd_zn_t *Z, const glimdd_mat_t *H, const glimdd_dig_t *x);
    uint32_t (*hsum)(const glimdd_zn_t *Z, const glimdd_mat_t *A, const glimdd_mat_t *B, glimdd_mat_t *out);
    uint32_t (*hcap)(const glimdd_zn_t *Z, const glimdd_mat_t *A, const glimdd_mat_t *B, glimdd_mat_t *out);
    uint32_t (*hkernel)(const glimdd_zn_t *Z, const glimdd_mat_t *A, glimdd_mat_t *out);
    uint32_t (*hsolver)(const glimdd_zn_t *Z, const glimdd_mat_t *gens, uint32_t s, glimdd_mat_t *out);
    bool (*hsolve)(const glimdd_zn_t *Z, const glimdd_mat_t *S, uint32_t s, const glimdd_dig_t *b,
                   glimdd_dig_t *w);
    uint32_t (*hdual)(const glimdd_zn_t *Z, const glimdd_mat_t *H, uint32_t ncols, glimdd_mat_t *out);
} glimdd_howell_engine_t;

extern const glimdd_howell_engine_t glimdd_howell_engines[];
extern const uint32_t glimdd_howell_nengines;

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_HOWELL_H
