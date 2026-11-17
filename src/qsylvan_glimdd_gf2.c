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
 * GF(2) on X-parts, qsylvan_glimdd_gf2.h (design_m4.md 0.1; step U1 of milestone M4).
 *
 * The bit order is M2's: qubit j is bit j % 64 of word j / 64, and the leading bit of a nonzero row is its lowest qubit,
 * glimdd_xmask_lead, the top-most one of the note's order on X-parts. A row has no bit below its leading bit. A form
 * keeps its rows nonzero, with distinct leading bits, sorted ascending: an echelon form, not a reduced one, until
 * glimdd_gf2_rref.
 *
 * Why reducing in ascending order works on an echelon form: XOR with a row changes no bit below that row's leading bit,
 * so a leading bit cleared at an earlier row is never set again, and the result is 0 at every leading bit. Among the
 * vectors of the coset v + span, that one is the least by glimdd_xmask_cmp: another one differs from it by a nonzero
 * combination of rows, whose lowest bit is the smallest leading bit of the rows it uses (only that row has it), and
 * there the reduced vector has 0 and the other has 1. R4X's MX2 takes the least X-part of a coset this way (design 1.2).
 *
 * The file keeps no state and makes no Lace call. Arrays live in the caller's scratch frames; glimdd_gf2_intersect and
 * glimdd_gf2_nullspace open one frame of their own for their working forms and close it before they return.
 */

#include <assert.h>
#include <stdint.h>
#include <string.h>

#include "qsylvan_glimdd_gf2.h"
#include "qsylvan_glimdd_scratch.h"

/* M4 makes cells only through M1's makenode and M2's interning routines, as M3 (design_m3.md 7.4). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* The bits of an X-part: no form holds more independent rows than this. */
#define GF2_BITS (64u * (uint32_t)LIMDD_PAULI_WORDS)

static inline void
xm_clear(glimdd_xmask_t *x)
{
    memset(x, 0, sizeof(*x));
}

/* dst XOR= src, word by word. */
static inline void
xm_add(glimdd_xmask_t *dst, const glimdd_xmask_t *src)
{
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) dst->w[i] ^= src->w[i];
}

/* The leading bit of a row of a form, which is never 0. */
static inline uint32_t
row_lead(const glimdd_xmask_t *x)
{
    const uint32_t l = glimdd_xmask_lead(x);
    assert(l != UINT32_MAX);
    return l;
}

#ifndef NDEBUG
/* Whether the n rows are nonzero with strictly ascending leading bits: an echelon form in this file's sense. */
static int
is_echelon(uint32_t n, const glimdd_xmask_t *v)
{
    uint32_t prev = 0;
    for (uint32_t i = 0; i < n; i++) {
        const uint32_t l = glimdd_xmask_lead(&v[i]);
        if (l == UINT32_MAX || (i > 0 && l <= prev)) return 0;
        prev = l;
    }
    return 1;
}
#endif

glimdd_gf2_t
glimdd_gf2_alloc(uint32_t cap, bool provenance)
{
    const size_t rows = cap < GF2_BITS ? cap : GF2_BITS;
    glimdd_gf2_t B;
    memset(&B, 0, sizeof(B));
    B.v = (glimdd_xmask_t *)glimdd_scratch_alloc(rows * sizeof(glimdd_xmask_t));
    if (provenance) {
        B.ca = (glimdd_xmask_t *)glimdd_scratch_alloc(rows * sizeof(glimdd_xmask_t));
        B.cb = (glimdd_xmask_t *)glimdd_scratch_alloc(rows * sizeof(glimdd_xmask_t));
    }
    return B;
}

/* v reduced by B's rows in ascending order of their leading bits; a and b, when not NULL, take B's provenance along. */
static void
reduce_rows(const glimdd_gf2_t *B, glimdd_xmask_t *v, glimdd_xmask_t *a, glimdd_xmask_t *b)
{
    for (uint32_t i = 0; i < B->n; i++) {
        if (!glimdd_xmask_has(v, row_lead(&B->v[i]))) continue;
        xm_add(v, &B->v[i]);
        if (a != NULL) xm_add(a, &B->ca[i]);
        if (b != NULL) xm_add(b, &B->cb[i]);
    }
}

bool
glimdd_gf2_insert(glimdd_gf2_t *B, const glimdd_xmask_t *v, const glimdd_xmask_t *ca, const glimdd_xmask_t *cb,
                  glimdd_xmask_t *dep_ca, glimdd_xmask_t *dep_cb)
{
    const bool prov = B->ca != NULL;
    assert(prov || (ca == NULL && cb == NULL && dep_ca == NULL && dep_cb == NULL));
    assert(is_echelon(B->n, B->v));
    glimdd_xmask_t x = *v, a, b;
    xm_clear(&a);
    xm_clear(&b);
    if (prov && ca != NULL) a = *ca;
    if (prov && cb != NULL) b = *cb;
    reduce_rows(B, &x, prov ? &a : NULL, prov ? &b : NULL);
    const bool independent = !glimdd_xmask_is_zero(&x);
    /* Dependent: x = 0 is the sum of the inputs that a and b name, v's own among them. */
    if (dep_ca != NULL) {
        if (independent || !prov) xm_clear(dep_ca);
        else *dep_ca = a;
    }
    if (dep_cb != NULL) {
        if (independent || !prov) xm_clear(dep_cb);
        else *dep_cb = b;
    }
    if (!independent) return false;

    /* x is 0 at every leading bit of the form, so its own is new: it goes right after the rows with smaller ones. A row
     * with a greater leading bit has no bit at x's, so the form stays an echelon form. */
    const uint32_t l = row_lead(&x);
    uint32_t pos = B->n;
    while (pos > 0 && row_lead(&B->v[pos - 1]) > l) pos--;
    const size_t move = (size_t)(B->n - pos) * sizeof(glimdd_xmask_t);
    memmove(&B->v[pos + 1], &B->v[pos], move);
    B->v[pos] = x;
    if (prov) {
        memmove(&B->ca[pos + 1], &B->ca[pos], move);
        memmove(&B->cb[pos + 1], &B->cb[pos], move);
        B->ca[pos] = a;
        B->cb[pos] = b;
    }
    B->n++;
    return true;
}

void
glimdd_gf2_reduce(const glimdd_gf2_t *B, glimdd_xmask_t *v, glimdd_xmask_t *ca, glimdd_xmask_t *cb)
{
    const bool prov = B->ca != NULL;
    assert(prov || (ca == NULL && cb == NULL));
    assert(is_echelon(B->n, B->v));
    reduce_rows(B, v, prov ? ca : NULL, prov ? cb : NULL);
}

void
glimdd_gf2_rref(glimdd_gf2_t *B)
{
    assert(is_echelon(B->n, B->v));
    const bool prov = B->ca != NULL;
    /* Each leading bit is cleared from the rows above its own; rows below it have greater leading bits and no bit there.
     * From the last row up, a row added to the ones above is already free of the leading bits below it, so no cleared
     * bit comes back. An addition keeps the leading bit of the row it changes (the added row has no bit that low), so
     * the rows stay sorted by leading bit. */
    for (uint32_t i = B->n; i-- > 0;) {
        const uint32_t l = row_lead(&B->v[i]);
        for (uint32_t j = 0; j < i; j++) {
            if (!glimdd_xmask_has(&B->v[j], l)) continue;
            xm_add(&B->v[j], &B->v[i]);
            if (prov) {
                xm_add(&B->ca[j], &B->ca[i]);
                xm_add(&B->cb[j], &B->cb[i]);
            }
        }
    }
}

bool
glimdd_gf2_coords(uint32_t t, const glimdd_xmask_t *basis, const glimdd_xmask_t *v, glimdd_xmask_t *c)
{
    assert(t <= GF2_BITS);
    assert(is_echelon(t, basis));
    glimdd_xmask_t w = *v, r;
    xm_clear(&r);
    for (uint32_t i = 0; i < t; i++) {
        if (!glimdd_xmask_has(&w, row_lead(&basis[i]))) continue;
        xm_add(&w, &basis[i]);
        glimdd_xmask_flip(&r, i);
    }
    const bool in_span = glimdd_xmask_is_zero(&w);
    if (!in_span) xm_clear(&r);
    *c = r;
    return in_span;
}

uint32_t
glimdd_gf2_intersect(uint32_t nu, const glimdd_xmask_t *U, uint32_t nv, const glimdd_xmask_t *V, glimdd_xmask_t *out)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    /* Zassenhaus: the pairs (u, u) for the rows u of U and (v, 0) for the rows v of V span a space whose members with
     * first half 0 are the pairs (0, w) with w in both spans (in characteristic 2, (u + v, u) has first half 0 iff
     * u = v). The first half is the row of a provenance form and the second its ca. Each insert that comes out
     * dependent leaves such a member in its dep_ca, and together these span the meet: a member of the space is a sum
     * of the form's rows and of them, and the rows' first halves are independent. */
    const uint64_t all = (uint64_t)nu + nv;
    glimdd_gf2_t Z = glimdd_gf2_alloc(all < GF2_BITS ? (uint32_t)all : GF2_BITS, true);
    glimdd_gf2_t M = glimdd_gf2_alloc(nu < nv ? nu : nv, false);
    glimdd_xmask_t none, w;
    xm_clear(&none);
    xm_clear(&w);
    for (uint32_t i = 0; i < nu; i++)
        if (!glimdd_gf2_insert(&Z, &U[i], &U[i], NULL, &w, NULL)) (void)glimdd_gf2_insert(&M, &w, NULL, NULL, NULL, NULL);
    for (uint32_t j = 0; j < nv; j++)
        if (!glimdd_gf2_insert(&Z, &V[j], &none, NULL, &w, NULL)) (void)glimdd_gf2_insert(&M, &w, NULL, NULL, NULL, NULL);
    glimdd_gf2_rref(&M);
    const uint32_t r = M.n;
    if (r > 0) memcpy(out, M.v, (size_t)r * sizeof(glimdd_xmask_t));
    glimdd_scratch_close(f);
    return r;
}

uint32_t
glimdd_gf2_nullspace(uint32_t nf, const glimdd_xmask_t *f, uint32_t t, glimdd_xmask_t *out)
{
    assert(t <= GF2_BITS);
    const glimdd_frame_t fr = glimdd_scratch_open();
    /* The forms on the first t bits, in reduced echelon form: the other bits meet no vector of t bits. */
    glimdd_xmask_t low;
    xm_clear(&low);
    for (uint32_t j = 0; j < t; j++) glimdd_xmask_flip(&low, j);
    glimdd_gf2_t F = glimdd_gf2_alloc(nf < t ? nf : t, false);
    for (uint32_t i = 0; i < nf; i++) {
        glimdd_xmask_t g = f[i];
        for (uint32_t k = 0; k < LIMDD_PAULI_WORDS; k++) g.w[k] &= low.w[k];
        (void)glimdd_gf2_insert(&F, &g, NULL, NULL, NULL, NULL);
    }
    glimdd_gf2_rref(&F);
    glimdd_xmask_t pivots;
    xm_clear(&pivots);
    for (uint32_t i = 0; i < F.n; i++) glimdd_xmask_flip(&pivots, row_lead(&F.v[i]));

    /* One vector per bit c that leads no form: c itself, and the leading bit of every form that has bit c. A form of
     * the reduced echelon form meets that vector at c and at its own leading bit, both or neither, so evenly. These
     * t - rank vectors are independent (each alone has its c), so they span the kernel; their lowest bits need not
     * differ, hence the echelon form and its reduction below. */
    glimdd_gf2_t N = glimdd_gf2_alloc(t - F.n, false);
    for (uint32_t c = 0; c < t; c++) {
        if (glimdd_xmask_has(&pivots, c)) continue;
        glimdd_xmask_t z;
        xm_clear(&z);
        glimdd_xmask_flip(&z, c);
        for (uint32_t i = 0; i < F.n; i++)
            if (glimdd_xmask_has(&F.v[i], c)) glimdd_xmask_flip(&z, row_lead(&F.v[i]));
        const bool added = glimdd_gf2_insert(&N, &z, NULL, NULL, NULL, NULL);
        assert(added);
        (void)added;
    }
    glimdd_gf2_rref(&N);
    const uint32_t r = N.n;
    if (r > 0) memcpy(out, N.v, (size_t)r * sizeof(glimdd_xmask_t));
    glimdd_scratch_close(fr);
    return r;
}
