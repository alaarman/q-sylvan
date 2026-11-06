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
 * Howell forms over Z_N: the routines of qsylvan_glimdd_howell.h that do not eliminate,
 * and the driver, qsylvan_glimdd_howell_driver.inc, on rows of uint16 lanes. All state
 * is in the caller's scratch frames; the one table here is read-only.
 */

#include <assert.h>
#include <string.h>

#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_scratch.h"

/* --- Matrices ------------------------------------------------------------- */

glimdd_mat_t
glimdd_mat_alloc(uint32_t cap, uint32_t ncols)
{
    assert(ncols <= UINT32_MAX - 7);
    glimdd_mat_t A;
    A.nrows = 0;
    A.ncols = ncols;
    A.stride = (ncols + 7) & ~UINT32_C(7);
    A.cap = cap;
    const size_t bytes = (size_t)cap * A.stride * sizeof(glimdd_dig_t);
    A.e = (glimdd_dig_t *)glimdd_scratch_alloc(bytes);
    memset(A.e, 0, bytes);
    A.piv = (uint32_t *)glimdd_scratch_alloc((size_t)cap * sizeof(uint32_t));
    for (uint32_t i = 0; i < cap; i++) A.piv[i] = GLIMDD_NOPIV;
    return A;
}

void
glimdd_mat_find_pivots(glimdd_mat_t *A)
{
    for (uint32_t i = 0; i < A->nrows; i++) {
        const glimdd_dig_t *r = glimdd_mat_row(A, i);
        A->piv[i] = GLIMDD_NOPIV;
        for (uint32_t j = 0; j < A->ncols; j++) {
            if (r[j] != 0) {
                A->piv[i] = j;
                break;
            }
        }
    }
}

void
glimdd_mat_reduce(const glimdd_zn_t *Zto, glimdd_mat_t *A)
{
    for (uint32_t i = 0; i < A->nrows; i++) {
        zn_reduce_lanes(Zto, glimdd_mat_row(A, i), A->ncols);
        A->piv[i] = GLIMDD_NOPIV;
    }
}

static inline void
mat_copy_lanes(glimdd_dig_t *dst, const glimdd_dig_t *src, uint32_t n)
{
    memcpy(dst, src, (size_t)n * sizeof(glimdd_dig_t));
}

/* --- The uint16 row type --------------------------------------------------- */

typedef struct {
    const glimdd_zn_t *Z;
    glimdd_dig_t *e;
    uint32_t stride, ncols;
} drv_ctx_t;

typedef glimdd_dig_t *drv_row_t;

static inline void
row_open(drv_ctx_t *C, const glimdd_zn_t *Z, const glimdd_mat_t *A)
{
    C->Z = Z;
    C->e = A->e;
    C->stride = A->stride;
    C->ncols = A->ncols;
    for (uint32_t i = 0; i < A->nrows; i++) zn_reduce_lanes(Z, glimdd_mat_row(A, i), A->ncols);
}

/* The rows are A's lanes, so nothing goes back. */
static inline void
row_close(const drv_ctx_t *C, const glimdd_mat_t *A, uint32_t n)
{
    (void)C;
    (void)A;
    (void)n;
}

static inline drv_row_t
row_at(const drv_ctx_t *C, uint32_t i)
{
    return C->e + (size_t)i * C->stride;
}

static inline drv_row_t
row_temp(const drv_ctx_t *C)
{
    return (drv_row_t)glimdd_scratch_alloc((size_t)C->ncols * sizeof(glimdd_dig_t));
}

static inline void
row_export(const drv_ctx_t *C, drv_row_t r, uint32_t from, glimdd_dig_t *x)
{
    mat_copy_lanes(x, r + from, C->ncols - from);
}

static inline uint32_t
row_get(const drv_ctx_t *C, drv_row_t r, uint32_t c)
{
    (void)C;
    return r[c];
}

static inline uint32_t
row_lead(const drv_ctx_t *C, drv_row_t r, uint32_t from)
{
    uint32_t c = from;
    while (c < C->ncols && r[c] == 0) c++;
    return c;
}

static inline int
row_is_zero(const drv_ctx_t *C, drv_row_t r, uint32_t from)
{
    return row_lead(C, r, from) == C->ncols;
}

static inline void
row_copy(const drv_ctx_t *C, drv_row_t dst, drv_row_t src)
{
    mat_copy_lanes(dst, src, C->ncols);
}

static inline void
row_axpy(const drv_ctx_t *C, drv_row_t dst, uint32_t t, drv_row_t src, uint32_t from)
{
    zn_axpy(C->Z, dst + from, t, src + from, C->ncols - from);
}

static inline void
row_scale(const drv_ctx_t *C, drv_row_t r, uint32_t u, uint32_t from)
{
    zn_scale(C->Z, r + from, u, C->ncols - from);
}

static inline uint32_t
row_pick_chain(const drv_ctx_t *C, const uint32_t *work, uint32_t n, uint32_t c, uint32_t *v)
{
    uint32_t at = GLIMDD_NOPIV, least = UINT32_MAX;
    for (uint32_t i = 0; i < n && least != 0; i++) {
        const uint32_t x = row_at(C, work[i])[c];
        if (x == 0) continue;
        const uint32_t val = zn_val(C->Z, x);
        if (val < least) {
            at = i;
            least = val;
        }
    }
    *v = least;
    return at;
}

static inline void
row_mul_pow(const drv_ctx_t *C, drv_row_t r, uint32_t j, uint32_t from)
{
    zn_scale(C->Z, r + from, zn_ppow(C->Z, j), C->ncols - from);
}

static inline void
row_combine2(const drv_ctx_t *C, drv_row_t r1, drv_row_t r2, uint32_t s, uint32_t t, uint32_t u, uint32_t v,
             uint32_t from)
{
    zn_combine2(C->Z, r1 + from, r2 + from, s, t, u, v, C->ncols - from);
}

static inline void
row_mul(const drv_ctx_t *C, drv_row_t r, uint32_t a, uint32_t from)
{
    zn_scale(C->Z, r + from, a, C->ncols - from);
}

#define GLIMDD_DRV(name) glimdd_##name
#include "qsylvan_glimdd_howell_driver.inc"
#undef GLIMDD_DRV

/* --- Reduction and size, on dense forms ------------------------------------ */

void
glimdd_hreduce(const glimdd_zn_t *Z, const glimdd_mat_t *H, glimdd_dig_t *x)
{
    const uint32_t n = H->ncols;
    zn_reduce_lanes(Z, x, n);
    for (uint32_t i = 0; i < H->nrows; i++) {
        const uint32_t c = H->piv[i];
        assert(c < n);
        const glimdd_dig_t *r = glimdd_mat_row(H, i);
        const uint32_t t = x[c] / (uint32_t)r[c];
        if (t != 0) zn_axpy(Z, x + c, t, r + c, n - c);
    }
}

bool
glimdd_hmember(const glimdd_zn_t *Z, const glimdd_mat_t *H, const glimdd_dig_t *x)
{
    const uint32_t n = H->ncols;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *y = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)n * sizeof(glimdd_dig_t));
    mat_copy_lanes(y, x, n);
    glimdd_hreduce(Z, H, y);
    bool member = true;
    for (uint32_t j = 0; j < n && member; j++) member = y[j] == 0;
    glimdd_scratch_close(f);
    return member;
}

bool
glimdd_hsolve(const glimdd_zn_t *Z, const glimdd_mat_t *S, uint32_t s, const glimdd_dig_t *b,
              glimdd_dig_t *w)
{
    assert(s <= S->ncols);
    const uint32_t c = S->ncols - s;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *y = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)S->ncols * sizeof(glimdd_dig_t));
    mat_copy_lanes(y, b, c);
    memset(y + c, 0, (size_t)s * sizeof(glimdd_dig_t));
    glimdd_hreduce(Z, S, y);
    bool found = true;
    for (uint32_t j = 0; j < c && found; j++) found = y[j] == 0;
    if (found) {
        for (uint32_t i = 0; i < s; i++) w[i] = (glimdd_dig_t)zn_neg(Z, y[c + i]);
    }
    glimdd_scratch_close(f);
    return found;
}

uint64_t
glimdd_hlength(const glimdd_zn_t *Z, const glimdd_mat_t *H)
{
    uint64_t length = 0;
    for (uint32_t i = 0; i < H->nrows; i++) {
        const uint32_t p = glimdd_mat_row(H, i)[H->piv[i]];
        length += Z->p != 0 ? Z->e - zn_val(Z, p) : zn_omega(Z->N / p);
    }
    return length;
}

uint64_t
glimdd_hsize(const glimdd_zn_t *Z, const glimdd_mat_t *H)
{
    uint64_t size = 1;
    for (uint32_t i = 0; i < H->nrows; i++) {
        const uint64_t m = Z->N / glimdd_mat_row(H, i)[H->piv[i]];
        if (size > UINT64_MAX / m) return UINT64_MAX;
        size *= m;
    }
    return size;
}

/* --- The engines ----------------------------------------------------------- */

static bool
accepts_every_N(const glimdd_zn_t *Z)
{
    (void)Z;
    return true;
}

const glimdd_howell_engine_t glimdd_howell_engines[] = {
    {
        "uint16", accepts_every_N, glimdd_howell, glimdd_hreduce, glimdd_hmember, glimdd_hsum,
        glimdd_hcap, glimdd_hkernel, glimdd_hsolver, glimdd_hsolve, glimdd_hdual,
    },
};

const uint32_t glimdd_howell_nengines =
    (uint32_t)(sizeof(glimdd_howell_engines) / sizeof(glimdd_howell_engines[0]));
