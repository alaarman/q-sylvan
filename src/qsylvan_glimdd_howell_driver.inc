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

/*
 * The Howell driver of the generalised LIMDD: the routines that eliminate, written
 * once over a row type. Their inputs and outputs are dense glimdd_mat_t matrices and
 * they touch rows under elimination only through the primitives below, so a row type
 * made for some N (bit-sliced rows over Z_{2^m}, say) can include this file again.
 * Hence no include guard: qsylvan_glimdd_howell.c includes it with the uint16 row type,
 * whose rows are A's lanes, and test_limdd_gen_module.c with one whose rows are not.
 *
 * Before each #include, define
 *
 *   GLIMDD_DRV(name)   this instance's name for the routine <name>
 *   drv_ctx_t          the ring, the matrix under elimination, what the primitives need
 *   drv_row_t          a handle of one row
 *
 * and these primitives, static inline. A row vanishes before the column <from> it is
 * given, so a primitive can skip the lanes before it. Multipliers are in [0, N).
 *
 * All paths:
 *   row_open(C, Z, A)                   C for the rows of A, their lanes read modulo N, with
 *                                       room for A->cap rows, in the open frame if it needs
 *                                       memory; from here on A's lanes are the row type's
 *   row_close(C, A, n)                  A's first n rows become C's rows 0 .. n-1, in lanes in
 *                                       [0, N); what the lanes after them hold is unspecified.
 *                                       Not called where A is thrown away (hkernel's block)
 *   row_at(C, i)                        the row with index i, for i < A->cap
 *   row_temp(C)                         one more row, not in A, in the open frame
 *   row_export(C, r, from, x)           x[j - from] = r's entry j, for j >= from
 *   row_get(C, r, c)                    r's entry at column c
 *   row_lead(C, r, from)                r's first nonzero column from <from> on; ncols if none
 *   row_is_zero(C, r, from)             whether r vanishes from <from> on
 *   row_copy(C, dst, src)               dst = src
 *   row_axpy(C, dst, t, src, from)      dst -= t src
 *   row_scale(C, r, u, from)            r *= u, for a unit u
 * The chain path, for N = p^e:
 *   row_pick_chain(C, work, n, c, &v)   among the rows work[0..n) with a nonzero entry at c,
 *                                       the position in work of the first of least valuation,
 *                                       which goes to v; GLIMDD_NOPIV if there is no such row
 *   row_mul_pow(C, r, j, from)          r *= p^j
 * The xgcd path, for any other N:
 *   row_combine2(C, r1, r2, s, t, u, v, from)
 *                                       (r1, r2) <- (s r1 + t r2, u r1 + v r2), both from the
 *                                       old rows
 *   row_mul(C, r, a, from)              r *= a, for any a
 */

#include <assert.h>
#include <string.h>

#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_scratch.h"

static inline void
GLIMDD_DRV(drv_copy)(glimdd_dig_t *dst, const glimdd_dig_t *src, uint32_t n)
{
    memcpy(dst, src, (size_t)n * sizeof(glimdd_dig_t));
}

/*
 * The rows of the form T from row <first> on, from column <col> on, are a form themselves
 * (they vanish before <col>). Into out, which may be an input of the routine that made T.
 */
static uint32_t
GLIMDD_DRV(drv_take_form)(glimdd_mat_t *out, const glimdd_mat_t *T, uint32_t first, uint32_t col)
{
    const uint32_t n = T->nrows - first;
    assert(out->ncols == T->ncols - col && n <= out->cap);
    for (uint32_t i = 0; i < n; i++) {
        GLIMDD_DRV(drv_copy)(glimdd_mat_row(out, i), glimdd_mat_row(T, first + i) + col, out->ncols);
        assert(T->piv[first + i] >= col);
        out->piv[i] = T->piv[first + i] - col;
    }
    for (uint32_t i = n; i < out->cap; i++) out->piv[i] = GLIMDD_NOPIV;
    out->nrows = n;
    return n;
}

/*
 * One column of a chain ring. The pivot is a row of least valuation v at column c, so
 * p^v divides every entry of the column: scale the pivot so that its entry is p^v, and
 * clear the others with no gcd steps. Takes the pivot and the rows that became zero off
 * the work list. Returns the pivot's index, or GLIMDD_NOPIV if the column is empty.
 */
static uint32_t
GLIMDD_DRV(drv_chain_step)(const drv_ctx_t *C, const glimdd_zn_t *Z, uint32_t *work, uint32_t *nwork,
                           uint32_t c, uint32_t *v)
{
    const uint32_t at = row_pick_chain(C, work, *nwork, c, v);
    if (at == GLIMDD_NOPIV) return GLIMDD_NOPIV;

    const uint32_t ipiv = work[at];
    const drv_row_t piv = row_at(C, ipiv);
    const uint32_t g = zn_ppow(Z, *v);
    const uint32_t a = row_get(C, piv, c);
    if (a != g) row_scale(C, piv, zn_inv_mod(a / g, Z->N), c);

    uint32_t kept = 0;
    for (uint32_t i = 0; i < *nwork; i++) {
        if (i == at) continue;
        const drv_row_t r = row_at(C, work[i]);
        const uint32_t x = row_get(C, r, c);
        if (x != 0) {
            assert(x % g == 0);
            row_axpy(C, r, x / g, piv, c);
            if (row_is_zero(C, r, c + 1)) continue;
        }
        work[kept++] = work[i];
    }
    *nwork = kept;
    return ipiv;
}

/*
 * One column over any other N. The first row with a nonzero entry is the pivot, each
 * later one merges with it by one unimodular step (zn_merge), and at the end the pivot
 * is scaled by a unit to gcd(entry, N). Takes the pivot and the rows that became zero
 * off the work list. Returns the pivot's index, or GLIMDD_NOPIV if the column is empty.
 */
static uint32_t
GLIMDD_DRV(drv_xgcd_step)(const drv_ctx_t *C, const glimdd_zn_t *Z, uint32_t *work, uint32_t *nwork,
                          uint32_t c)
{
    uint32_t at = 0;
    while (at < *nwork && row_get(C, row_at(C, work[at]), c) == 0) at++;
    if (at == *nwork) return GLIMDD_NOPIV;

    const uint32_t ipiv = work[at];
    const drv_row_t piv = row_at(C, ipiv);
    uint32_t kept = at;
    for (uint32_t i = at + 1; i < *nwork; i++) {
        const drv_row_t r = row_at(C, work[i]);
        const uint32_t b = row_get(C, r, c);
        if (b != 0) {
            const glimdd_merge_t m = zn_merge(Z, row_get(C, piv, c), b);
            row_combine2(C, piv, r, m.s, m.t, m.u, m.v, c);
            assert(row_get(C, r, c) == 0);
            if (row_is_zero(C, r, c + 1)) continue;
        }
        work[kept++] = work[i];
    }
    *nwork = kept;

    const uint32_t u = zn_unit_normaliser(Z, row_get(C, piv, c));
    if (u != 1) row_scale(C, piv, u, c);
    return ipiv;
}

/*
 * The column loop over columns 0 .. stop-1 of the first nrows rows of the matrix. Its
 * rows at nrows and on take the completions, at most one per pivot, so nrows + stop rows
 * are needed. Returns the number of pivots, in increasing column order: pivcol[i] is the
 * column of pivot i, pivrow[i] its row; both have room for stop entries. What is left in
 * work[0..*nwork) are the nonzero pending rows: they vanish on the columns before stop,
 * and by the Howell property they generate the elements of the module that do. The list
 * needs room for nrows entries only, as a pivot leaves it before its completion joins.
 */
static uint32_t
GLIMDD_DRV(drv_columns)(const drv_ctx_t *C, const glimdd_zn_t *Z, uint32_t nrows, uint32_t stop,
                        uint32_t *work, uint32_t *nwork, uint32_t *pivrow, uint32_t *pivcol)
{
    const int chain = Z->p != 0;
    uint32_t n = 0, next = nrows, rank = 0;
    for (uint32_t i = 0; i < nrows; i++)
        if (!row_is_zero(C, row_at(C, i), 0)) work[n++] = i;

    for (uint32_t c = 0; c < stop && n > 0; c++) {
        uint32_t v = 0;
        const uint32_t ipiv = chain ? GLIMDD_DRV(drv_chain_step)(C, Z, work, &n, c, &v)
                                    : GLIMDD_DRV(drv_xgcd_step)(C, Z, work, &n, c);
        if (ipiv == GLIMDD_NOPIV) continue;

        const drv_row_t piv = row_at(C, ipiv);
        const uint32_t p = row_get(C, piv, c);
        assert(Z->N % p == 0 && row_lead(C, piv, 0) == c);
        /* At p = 1 the multiplier N/p is 0 in Z_N, and there is no completion. */
        if (p != 1) {
            const drv_row_t x = row_at(C, next);
            row_copy(C, x, piv);
            if (chain) row_mul_pow(C, x, Z->e - v, c);
            else row_mul(C, x, Z->N / p, c);
            assert(row_get(C, x, c) == 0);
            if (!row_is_zero(C, x, c + 1)) work[n++] = next++;
        }
        pivrow[rank] = ipiv;
        pivcol[rank] = c;
        rank++;
    }
    *nwork = n;
    return rank;
}

/*
 * The pivot rows first, in pivot order, then the entries above each pivot into [0, p).
 * A back-reduction step touches only columns from its pivot on, so a later step never
 * undoes an earlier one. Then the rows go back to A, which is a form.
 */
static void
GLIMDD_DRV(drv_finish)(const drv_ctx_t *C, glimdd_mat_t *A, uint32_t rank, const uint32_t *pivrow,
                       const uint32_t *pivcol)
{
    const drv_row_t tmp = row_temp(C);
    for (uint32_t i = 0; i < rank; i++) {
        /*
         * The step for a place k < i gave what was there the place of pivot k's row, so
         * that row's trail goes on from pivrow[k], up to a place not dealt with yet.
         */
        uint32_t j = pivrow[i];
        while (j < i) j = pivrow[j];
        if (j != i) {
            row_copy(C, tmp, row_at(C, i));
            row_copy(C, row_at(C, i), row_at(C, j));
            row_copy(C, row_at(C, j), tmp);
        }
    }

    for (uint32_t i = 1; i < rank; i++) {
        const uint32_t c = pivcol[i];
        const drv_row_t h = row_at(C, i);
        const uint32_t p = row_get(C, h, c);
        for (uint32_t j = 0; j < i; j++) {
            const drv_row_t r = row_at(C, j);
            const uint32_t t = row_get(C, r, c) / p;
            if (t != 0) row_axpy(C, r, t, h, c);
        }
    }

    row_close(C, A, rank);
    A->nrows = rank;
    for (uint32_t i = 0; i < rank; i++) A->piv[i] = pivcol[i];
    for (uint32_t i = rank; i < A->cap; i++) A->piv[i] = GLIMDD_NOPIV;
}

uint32_t
GLIMDD_DRV(howell)(const glimdd_zn_t *Z, glimdd_mat_t *A)
{
    assert(A->nrows <= A->cap && A->ncols <= A->cap - A->nrows);
    const glimdd_frame_t f = glimdd_scratch_open();
    uint32_t *work = (uint32_t *)glimdd_scratch_alloc((size_t)A->nrows * sizeof(uint32_t));
    uint32_t *pivrow = (uint32_t *)glimdd_scratch_alloc((size_t)A->ncols * sizeof(uint32_t));
    uint32_t *pivcol = (uint32_t *)glimdd_scratch_alloc((size_t)A->ncols * sizeof(uint32_t));

    drv_ctx_t C;
    row_open(&C, Z, A);
    uint32_t pending;
    const uint32_t rank = GLIMDD_DRV(drv_columns)(&C, Z, A->nrows, A->ncols, work, &pending, pivrow,
                                                  pivcol);
    assert(pending == 0);
    GLIMDD_DRV(drv_finish)(&C, A, rank, pivrow, pivcol);
    glimdd_scratch_close(f);
    return rank;
}

uint32_t
GLIMDD_DRV(hsum)(const glimdd_zn_t *Z, const glimdd_mat_t *A, const glimdd_mat_t *B, glimdd_mat_t *out)
{
    assert(A->ncols == B->ncols);
    const uint32_t c = A->ncols;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t T = glimdd_mat_alloc(A->nrows + B->nrows + c, c);
    for (uint32_t i = 0; i < A->nrows; i++)
        GLIMDD_DRV(drv_copy)(glimdd_mat_row(&T, i), glimdd_mat_row(A, i), c);
    for (uint32_t i = 0; i < B->nrows; i++)
        GLIMDD_DRV(drv_copy)(glimdd_mat_row(&T, A->nrows + i), glimdd_mat_row(B, i), c);
    T.nrows = A->nrows + B->nrows;
    GLIMDD_DRV(howell)(Z, &T);
    const uint32_t rank = GLIMDD_DRV(drv_take_form)(out, &T, 0, 0);
    glimdd_scratch_close(f);
    return rank;
}

uint32_t
GLIMDD_DRV(hcap)(const glimdd_zn_t *Z, const glimdd_mat_t *A, const glimdd_mat_t *B, glimdd_mat_t *out)
{
    assert(A->ncols == B->ncols);
    const uint32_t c = A->ncols;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t T = glimdd_mat_alloc(A->nrows + B->nrows + 2 * c, 2 * c);
    for (uint32_t i = 0; i < A->nrows; i++) {
        glimdd_dig_t *r = glimdd_mat_row(&T, i);
        GLIMDD_DRV(drv_copy)(r, glimdd_mat_row(A, i), c);
        GLIMDD_DRV(drv_copy)(r + c, glimdd_mat_row(A, i), c);
    }
    for (uint32_t i = 0; i < B->nrows; i++)
        GLIMDD_DRV(drv_copy)(glimdd_mat_row(&T, A->nrows + i), glimdd_mat_row(B, i), c);
    T.nrows = A->nrows + B->nrows;
    GLIMDD_DRV(howell)(Z, &T);

    /* The rows of a Howell form with pivot >= c are the form of the elements that vanish before c. */
    uint32_t first = 0;
    while (first < T.nrows && T.piv[first] < c) first++;
    const uint32_t rank = GLIMDD_DRV(drv_take_form)(out, &T, first, c);
    glimdd_scratch_close(f);
    return rank;
}

/*
 * The column loop over the first block of [A | I_s] only: the rows still pending vanish
 * on it, and their last s entries generate the kernel. Rows that leave as pivots are not
 * eliminated on the second block, which saves their back-reduction.
 */
uint32_t
GLIMDD_DRV(hkernel)(const glimdd_zn_t *Z, const glimdd_mat_t *A, glimdd_mat_t *out)
{
    const uint32_t s = A->nrows, c = A->ncols;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t B = glimdd_mat_alloc(s + c, c + s);
    for (uint32_t i = 0; i < s; i++) {
        glimdd_dig_t *r = glimdd_mat_row(&B, i);
        GLIMDD_DRV(drv_copy)(r, glimdd_mat_row(A, i), c);
        r[c + i] = 1;
    }
    B.nrows = s;

    uint32_t *work = (uint32_t *)glimdd_scratch_alloc((size_t)s * sizeof(uint32_t));
    uint32_t *pivrow = (uint32_t *)glimdd_scratch_alloc((size_t)c * sizeof(uint32_t));
    uint32_t *pivcol = (uint32_t *)glimdd_scratch_alloc((size_t)c * sizeof(uint32_t));
    drv_ctx_t C;
    row_open(&C, Z, &B);
    uint32_t pending;
    (void)GLIMDD_DRV(drv_columns)(&C, Z, s, c, work, &pending, pivrow, pivcol);

    glimdd_mat_t T = glimdd_mat_alloc(pending + s, s);
    for (uint32_t i = 0; i < pending; i++)
        row_export(&C, row_at(&C, work[i]), c, glimdd_mat_row(&T, i));
    T.nrows = pending;
    GLIMDD_DRV(howell)(Z, &T);
    const uint32_t rank = GLIMDD_DRV(drv_take_form)(out, &T, 0, 0);
    glimdd_scratch_close(f);
    return rank;
}

/* No early stop here, since the witness is read from the whole form. */
uint32_t
GLIMDD_DRV(hsolver)(const glimdd_zn_t *Z, const glimdd_mat_t *gens, uint32_t s, glimdd_mat_t *out)
{
    assert(s <= gens->nrows);
    const uint32_t c = gens->ncols;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t T = glimdd_mat_alloc(s + c + s, c + s);
    for (uint32_t i = 0; i < s; i++) {
        glimdd_dig_t *r = glimdd_mat_row(&T, i);
        GLIMDD_DRV(drv_copy)(r, glimdd_mat_row(gens, i), c);
        r[c + i] = 1;
    }
    T.nrows = s;
    GLIMDD_DRV(howell)(Z, &T);
    const uint32_t rank = GLIMDD_DRV(drv_take_form)(out, &T, 0, 0);
    glimdd_scratch_close(f);
    return rank;
}

/* The kernel of the transpose: its row i is column i of H. */
uint32_t
GLIMDD_DRV(hdual)(const glimdd_zn_t *Z, const glimdd_mat_t *H, uint32_t ncols, glimdd_mat_t *out)
{
    assert(H->ncols == ncols);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t T = glimdd_mat_alloc(ncols, H->nrows);
    for (uint32_t j = 0; j < H->nrows; j++) {
        const glimdd_dig_t *r = glimdd_mat_row(H, j);
        for (uint32_t i = 0; i < ncols; i++) glimdd_mat_row(&T, i)[j] = r[i];
    }
    T.nrows = ncols;
    const uint32_t rank = GLIMDD_DRV(hkernel)(Z, &T, out);
    glimdd_scratch_close(f);
    return rank;
}
