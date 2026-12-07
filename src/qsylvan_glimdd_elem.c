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
 * Exact elements, as in qsylvan_glimdd_elem.h. All state is in the caller's frames; the
 * only thing read besides is the set codec's tables, and the conversions at the end go to
 * the session's tables.
 */

#include <assert.h>
#include <string.h>

#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_scratch.h"

#ifndef NDEBUG
/* Whether x lies inside Q_level. */
static bool
xmask_inside(const glimdd_xmask_t *x, uint32_t level)
{
    const uint32_t n = glimdd_sets_n();
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) {
        for (uint64_t bits = x->w[i]; bits != 0; bits &= bits - 1) {
            const uint32_t j = i * 64 + ctz_uint64(bits);
            if (j < level || j >= n) return false;
        }
    }
    return true;
}

/* Whether e keeps the ranges of its type: what every routine relies on. */
static bool
xel_ok(const glimdd_zn_t *Z, const glimdd_xel_t *e)
{
    if (e->level > glimdd_sets_n() || e->p >= 2 * Z->N || !xmask_inside(&e->x, e->level)) return false;
    const uint32_t M = glimdd_level_M(e->level);
    for (uint32_t j = 0; j < M; j++)
        if (e->d[j] >= Z->N) return false;
    return true;
}
#endif

/* --- The k0 algebra's paths ----------------------------------------------------- */

/*
 * The k0 branches of the routines below (qsylvan_glimdd_elem.h, THE K0 ALGEBRA): column j of
 * level l is the qubit l + j, so the bits of a mask from l on are the lanes' bits, taken 64 at
 * a time. Where N is a power of two (Z->mask), lanes are reduced, negated and added with the
 * mask: a block with no sign to take is a plain lane loop; a block of K0_WIDE lanes or more has
 * its signs spread into lanes on the stack first, so that no lane waits for another and the loop
 * vectorises, and is computed into a block on the stack and copied out. A shorter block, and any
 * other ring (zn_red, zn_neg and zn_add), goes lane by lane. A lane is written after the lanes it
 * is computed from are read, so an output may be an input as in the general paths. A sum of at
 * most n < 2^8 lanes below 2^16 stays below 2^24, so it is reduced once, at its end.
 */

/* The fewest lanes of a block that take the stack path: below it, its fixed cost outweighs the loop. */
#define K0_WIDE 16

/* Bits start to start + 63 of a mask of LIMDD_PAULI_WORDS words, 0 past its end. */
static inline uint64_t
k0_bits(const uint64_t *w, uint32_t start)
{
    const uint32_t i = start / 64, sh = start % 64;
    if (i >= LIMDD_PAULI_WORDS) return 0;
    uint64_t v = w[i] >> sh;
#if LIMDD_PAULI_WORDS > 1
    if (sh != 0 && i + 1 < LIMDD_PAULI_WORDS) v |= w[i + 1] << (64 - sh);
#endif
    return v;
}

/*
 * One pass over the M_level lanes: with s_j bit level + j of r, out_j = u_j + (+-)v_j, where v_j is
 * d_j modulo q and the sign is minus where s_j differs from neg; u NULL adds nothing, else its
 * lanes are in [0, q). Returns the sum of the v_j with s_j set, modulo q, negated if neg is set.
 * So neg = 0 gives Psi(d, r) and Phi(d, r), and neg = 1 gives Psi(-d, r) and Phi(-d, r).
 */
static uint32_t
k0_pass(const glimdd_zn_t *Z, uint32_t level, glimdd_dig_t *out, const glimdd_dig_t *u, const glimdd_dig_t *d,
        const glimdd_xmask_t *r, bool neg)
{
    const uint32_t M = glimdd_level_M(level), m = Z->mask;
    uint32_t phi = 0;
    for (uint32_t base = 0; base < M; base += 64) {
        uint64_t bits = k0_bits(r->w, level + base);
        const uint32_t count = M - base < 64 ? M - base : 64;
        const glimdd_dig_t *const dj = d + base;
        glimdd_dig_t *const oj = out + base;
        /* s all ones where lane j's qubit is in r, t where its sign is minus; (v ^ t) - t is -v or v. */
        const uint32_t flip = neg ? UINT32_MAX : 0;
        if (m != 0 && bits == 0 && !neg) {
            if (u != NULL) {
                const glimdd_dig_t *const uj = u + base;
                for (uint32_t j = 0; j < count; j++) oj[j] = (glimdd_dig_t)((uj[j] + dj[j]) & m);
            } else {
                for (uint32_t j = 0; j < count; j++) oj[j] = (glimdd_dig_t)(dj[j] & m);
            }
        } else if (m != 0 && count >= K0_WIDE) {
            uint32_t sign[64] = { 0 };
            glimdd_dig_t block[64] = { 0 };
            for (uint64_t b = bits; b != 0; b &= b - 1) sign[ctz_uint64(b)] = UINT32_MAX;
            if (u != NULL) {
                const glimdd_dig_t *const uj = u + base;
                for (uint32_t j = 0; j < count; j++) {
                    const uint32_t v = dj[j] & m, s = sign[j], t = s ^ flip;
                    phi += v & s;
                    block[j] = (glimdd_dig_t)((uj[j] + ((v ^ t) - t)) & m);
                }
            } else {
                for (uint32_t j = 0; j < count; j++) {
                    const uint32_t v = dj[j] & m, s = sign[j], t = s ^ flip;
                    phi += v & s;
                    block[j] = (glimdd_dig_t)(((v ^ t) - t) & m);
                }
            }
            memcpy(oj, block, (size_t)count * sizeof(glimdd_dig_t));
        } else if (m != 0) {
            for (uint32_t j = 0; j < count; j++, bits >>= 1) {
                const uint32_t s = 0u - (uint32_t)(bits & 1), t = s ^ flip, v = dj[j] & m;
                phi += v & s;
                oj[j] = (glimdd_dig_t)(((u != NULL ? u[base + j] : 0) + ((v ^ t) - t)) & m);
            }
        } else {
            for (uint32_t j = 0; j < count; j++, bits >>= 1) {
                const uint32_t s = 0u - (uint32_t)(bits & 1);
                const uint32_t v = zn_red(Z, dj[j]);
                phi += v & s;
                const uint32_t w = (s != 0) != neg ? zn_neg(Z, v) : v;
                oj[j] = (glimdd_dig_t)(u != NULL ? zn_add(Z, u[base + j], w) : w);
            }
        }
    }
    phi = zn_red(Z, phi);
    return neg ? zn_neg(Z, phi) : phi;
}

glimdd_xel_t
xel_alloc(uint32_t level)
{
    glimdd_xel_t e;
    e.level = level;
    e.d = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)glimdd_level_M(level) * sizeof(glimdd_dig_t));
    xel_set_identity(&e);
    return e;
}

void
xel_set_identity(glimdd_xel_t *e)
{
    e->p = 0;
    memset(&e->x, 0, sizeof(e->x));
    memset(e->d, 0, (size_t)glimdd_level_M(e->level) * sizeof(glimdd_dig_t));
}

void
xel_copy(glimdd_xel_t *dst, const glimdd_xel_t *src)
{
    assert(dst->level == src->level);
    dst->p = src->p;
    dst->x = src->x;
    if (dst->d != src->d) memcpy(dst->d, src->d, (size_t)glimdd_level_M(src->level) * sizeof(glimdd_dig_t));
}

bool
xel_eq(const glimdd_xel_t *a, const glimdd_xel_t *b)
{
    return a->level == b->level && a->p == b->p && glimdd_xmask_cmp(&a->x, &b->x) == 0 &&
           memcmp(a->d, b->d, (size_t)glimdd_level_M(a->level) * sizeof(glimdd_dig_t)) == 0;
}

uint32_t
xel_psi_phi(const glimdd_zn_t *Z, uint32_t level, const glimdd_dig_t *d, const glimdd_xmask_t *r,
            glimdd_dig_t *psi)
{
    assert(xmask_inside(r, level));
    if (glimdd_sets_k0()) return k0_pass(Z, level, psi, NULL, d, r, false);
    const uint32_t M = glimdd_level_M(level);
    if (d == psi) {
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_dig_t *in = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)M * sizeof(glimdd_dig_t));
        memcpy(in, d, (size_t)M * sizeof(glimdd_dig_t));
        const uint32_t phi = xel_psi_phi(Z, level, in, r, psi);
        glimdd_scratch_close(f);
        return phi;
    }

    memset(psi, 0, (size_t)M * sizeof(glimdd_dig_t));
    uint32_t phi = 0;
    for (uint32_t ja = 0; ja < M; ja++) {
        const uint32_t da = zn_red(Z, d[ja]);
        if (da == 0) continue;
        glimdd_set_t a;
        glimdd_col_set(level, ja, &a);

        /* The members of a inside r, as a mask over the positions in a. */
        uint32_t inter = 0;
        for (uint32_t i = 0; i < a.r; i++)
            if (glimdd_xmask_has(r, a.a[i])) inter |= UINT32_C(1) << i;
        if (inter == 0) {
            psi[ja] = (glimdd_dig_t)zn_add(Z, psi[ja], da);
            continue;
        }

        /* b runs over the subsets of inter; c = (a - r) u b stays sorted. */
        for (uint32_t b = inter;; b = (b - 1) & inter) {
            glimdd_set_t c;
            uint32_t arity = 0;
            for (uint32_t i = 0; i < a.r; i++)
                if (((inter >> i) & 1) == 0 || ((b >> i) & 1) != 0) c.a[arity++] = a.a[i];
            c.r = (uint8_t)arity;
            if (arity == 0) {
                phi = zn_add(Z, phi, da);
            } else {
                const uint32_t jc = glimdd_set_col(level, &c);
                psi[jc] = (glimdd_dig_t)((popcnt_uint64(b) & 1) != 0 ? zn_sub(Z, psi[jc], da) : zn_add(Z, psi[jc], da));
            }
            if (b == 0) break;
        }
    }
    return phi;
}

void
xel_mul(const glimdd_zn_t *Z, glimdd_xel_t *dst, const glimdd_xel_t *a, const glimdd_xel_t *b)
{
    assert(a->level == b->level && dst->level == a->level);
    assert(xel_ok(Z, a) && xel_ok(Z, b));
    const uint32_t M = glimdd_level_M(a->level);
    const glimdd_xmask_t x = glimdd_xmask_xor(&a->x, &b->x);
    uint32_t p = a->p + b->p;
    if (glimdd_sets_k0()) {
        /* With x_a = 0 too. dst->x is written last, so a->x stays as it was where dst is a. */
        p += 2 * k0_pass(Z, a->level, dst->d, a->d, b->d, &a->x, false);
    } else if (glimdd_xmask_is_zero(&a->x)) {
        for (uint32_t j = 0; j < M; j++) dst->d[j] = (glimdd_dig_t)zn_add(Z, a->d[j], b->d[j]);
    } else {
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_dig_t *psi = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)M * sizeof(glimdd_dig_t));
        p += 2 * xel_psi_phi(Z, a->level, b->d, &a->x, psi);
        for (uint32_t j = 0; j < M; j++) dst->d[j] = (glimdd_dig_t)zn_add(Z, a->d[j], psi[j]);
        glimdd_scratch_close(f);
    }
    dst->p = p % (2 * Z->N);
    dst->x = x;
}

void
xel_inv(const glimdd_zn_t *Z, glimdd_xel_t *dst, const glimdd_xel_t *a)
{
    assert(dst->level == a->level);
    assert(xel_ok(Z, a));
    const uint32_t M = glimdd_level_M(a->level);
    const glimdd_xmask_t x = a->x;
    uint32_t p = 2 * Z->N - a->p;
    if (glimdd_sets_k0()) {
        /* With x = 0 too: Psi(-d, x) and Phi(-d, x) in one pass. */
        p += 2 * k0_pass(Z, a->level, dst->d, NULL, a->d, &x, true);
    } else if (glimdd_xmask_is_zero(&x)) {
        for (uint32_t j = 0; j < M; j++) dst->d[j] = (glimdd_dig_t)zn_neg(Z, a->d[j]);
    } else {
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_dig_t *neg = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)M * sizeof(glimdd_dig_t));
        for (uint32_t j = 0; j < M; j++) neg[j] = (glimdd_dig_t)zn_neg(Z, a->d[j]);
        p += 2 * xel_psi_phi(Z, a->level, neg, &x, dst->d);
        glimdd_scratch_close(f);
    }
    dst->p = p % (2 * Z->N);
    dst->x = x;
}

void
xel_dpow(const glimdd_zn_t *Z, glimdd_xel_t *dst, const glimdd_xel_t *a, uint32_t n)
{
    assert(dst->level == a->level);
    assert(xel_ok(Z, a));
    assert(glimdd_xmask_is_zero(&a->x));
    const uint32_t M = glimdd_level_M(a->level);
    const uint32_t nq = n % Z->N;
    for (uint32_t j = 0; j < M; j++) dst->d[j] = (glimdd_dig_t)zn_mul(Z, nq, a->d[j]);
    dst->p = (uint32_t)((uint64_t)n * a->p % (2 * Z->N));
    memset(&dst->x, 0, sizeof(dst->x));
}

void
xel_prod(const glimdd_zn_t *Z, glimdd_xel_t *dst, const glimdd_xel_t *elems, uint32_t count)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t g = xel_alloc(dst->level);
    for (uint32_t i = 0; i < count; i++) xel_mul(Z, &g, &g, &elems[i]);
    xel_copy(dst, &g);
    glimdd_scratch_close(f);
}

void
xel_phi_row(const glimdd_zn_t *Z, uint32_t level, const glimdd_dig_t *row, const glimdd_xmask_t *x,
            glimdd_dig_t *out)
{
    const uint32_t M = glimdd_level_M(level);
    const uint32_t c = zn_red(Z, row[M]);
    const uint32_t phi = xel_psi_phi(Z, level, row, x, out);
    out[M] = (glimdd_dig_t)zn_add(Z, c, phi);
}

void
xel_row_elem(const glimdd_zn_t *Z, const glimdd_dig_t *row, glimdd_xel_t *dst)
{
    const uint32_t M = glimdd_level_M(dst->level);
    dst->p = 2 * zn_red(Z, row[M]);
    memset(&dst->x, 0, sizeof(dst->x));
    for (uint32_t j = 0; j < M; j++) dst->d[j] = (glimdd_dig_t)zn_red(Z, row[j]);
}

void
xel_elem_row(const glimdd_xel_t *e, glimdd_dig_t *row)
{
    assert(glimdd_xmask_is_zero(&e->x) && e->p % 2 == 0);
    const uint32_t M = glimdd_level_M(e->level);
    memcpy(row, e->d, (size_t)M * sizeof(glimdd_dig_t));
    row[M] = (glimdd_dig_t)(e->p / 2);
}

uint32_t
xel_chibit_sparse(uint32_t level, uint32_t col, const glimdd_xmask_t *r)
{
    glimdd_set_t a;
    glimdd_col_set_sparse(level, col, &a);
    uint32_t bit = 0;
    for (uint32_t i = 0; i < a.r; i++) bit ^= glimdd_xmask_has(r, a.a[i]) ? 1 : 0;
    return bit;
}

int
xel_chi(uint32_t level, uint32_t col, const glimdd_xmask_t *r)
{
    return xel_chibit(level, col, r) != 0 ? -1 : 1;
}

bool
xel_in_Dk1(const glimdd_xel_t *e)
{
    if (!glimdd_xmask_is_zero(&e->x) || e->p % 2 != 0) return false;
    const uint32_t T = glimdd_level_T(e->level);
    const glimdd_dig_t *top = xel_ptop(e);
    for (uint32_t j = 0; j < T; j++)
        if (top[j] != 0) return false;
    return true;
}

/* The start of block r of level <l> within the node's layout, past the sets holding l. */
static uint32_t
block_rest(uint32_t l, uint32_t r)
{
    return glimdd_level_off(l, r) + glimdd_binom(glimdd_sets_n() - l - 1, r - 1);
}

/* n lanes from src to dst, modulo q. */
static void
lanes_red(const glimdd_zn_t *Z, glimdd_dig_t *dst, const glimdd_dig_t *src, uint32_t n)
{
    for (uint32_t j = 0; j < n; j++) dst[j] = (glimdd_dig_t)zn_red(Z, src[j]);
}

void
xel_tensor(glimdd_xel_t *dst, const glimdd_xel_t *e)
{
    const uint32_t l = dst->level, k = glimdd_sets_k(), n = glimdd_sets_n();
    assert(e->level == l + 1 && l < n);
    assert(xmask_inside(&e->x, e->level));
    if (glimdd_sets_k0()) {
        /* The qubit l, then those of level l + 1. */
        dst->d[0] = 0;
        memcpy(dst->d + 1, e->d, (size_t)glimdd_level_M(l + 1) * sizeof(glimdd_dig_t));
    } else {
        memset(dst->d, 0, (size_t)glimdd_level_M(l) * sizeof(glimdd_dig_t));
        for (uint32_t r = 1; r <= k + 1; r++)
            memcpy(dst->d + block_rest(l, r), e->d + glimdd_level_off(l + 1, r),
                   (size_t)glimdd_binom(n - l - 1, r) * sizeof(glimdd_dig_t));
    }
    dst->p = e->p;
    dst->x = e->x;
}

void
xel_ctl(glimdd_xel_t *dst, const glimdd_xel_t *g)
{
    const uint32_t l = dst->level, k = glimdd_sets_k(), n = glimdd_sets_n();
    assert(g->level == l + 1 && l < n);
    assert(xel_in_Dk1(g));
    if (glimdd_sets_k0()) {
        /* g has no digit, as all are top digits: its phase on {l}, and nothing else. */
        dst->d[0] = (glimdd_dig_t)(g->p / 2);
        memset(dst->d + 1, 0, (size_t)glimdd_level_M(l + 1) * sizeof(glimdd_dig_t));
    } else {
        memset(dst->d, 0, (size_t)glimdd_level_M(l) * sizeof(glimdd_dig_t));
        for (uint32_t r = 2; r <= k + 1; r++)
            memcpy(dst->d + glimdd_level_off(l, r), g->d + glimdd_level_off(l + 1, r - 1),
                   (size_t)glimdd_binom(n - l - 1, r - 1) * sizeof(glimdd_dig_t));
        dst->d[glimdd_level_off(l, 1)] = (glimdd_dig_t)(g->p / 2);
    }
    dst->p = 0;
    memset(&dst->x, 0, sizeof(dst->x));
}

void
xel_node_row(const glimdd_zn_t *Z, uint32_t level, const glimdd_dig_t *u, const glimdd_dig_t *g,
             glimdd_dig_t *out)
{
    const uint32_t l = level, k = glimdd_sets_k(), n = glimdd_sets_n();
    assert(l < n);
#ifndef NDEBUG
    for (uint32_t j = 0; j < glimdd_level_T(l + 1); j++) assert(zn_red(Z, g[j]) == 0);
#endif
    const uint32_t Mc = glimdd_level_M(l + 1);
    if (glimdd_sets_k0()) {
        /* g's phase on {l}, u's digits after it, and u's phase last. */
        out[0] = (glimdd_dig_t)zn_red(Z, g[Mc]);
        lanes_red(Z, out + 1, u, Mc);
        out[Mc + 1] = (glimdd_dig_t)zn_red(Z, u[Mc]);
        return;
    }
    for (uint32_t r = 1; r <= k + 1; r++) {
        lanes_red(Z, out + block_rest(l, r), u + glimdd_level_off(l + 1, r), glimdd_binom(n - l - 1, r));
        if (r >= 2)
            lanes_red(Z, out + glimdd_level_off(l, r), g + glimdd_level_off(l + 1, r - 1), glimdd_binom(n - l - 1, r - 1));
    }
    out[glimdd_level_off(l, 1)] = (glimdd_dig_t)zn_red(Z, g[Mc]);
    out[glimdd_level_M(l)] = (glimdd_dig_t)zn_red(Z, u[Mc]);
}

void
xel_split(const glimdd_xel_t *g, uint32_t *xtop, glimdd_xel_t *A, glimdd_xel_t *gt)
{
    const uint32_t l = g->level, k = glimdd_sets_k(), n = glimdd_sets_n();
    assert(l < n && A->level == l + 1 && gt->level == l + 1);
    assert(xmask_inside(&g->x, l));
    memset(gt->d, 0, (size_t)glimdd_level_M(l + 1) * sizeof(glimdd_dig_t));
    if (glimdd_sets_k0()) {
        /* A has the digits past {l}; gt, with no digit, has the one on {l} as its phase. */
        memcpy(A->d, g->d + 1, (size_t)glimdd_level_M(l + 1) * sizeof(glimdd_dig_t));
        gt->p = 2 * (uint32_t)g->d[0];
    } else {
        for (uint32_t r = 1; r <= k + 1; r++) {
            memcpy(A->d + glimdd_level_off(l + 1, r), g->d + block_rest(l, r),
                   (size_t)glimdd_binom(n - l - 1, r) * sizeof(glimdd_dig_t));
            if (r >= 2)
                memcpy(gt->d + glimdd_level_off(l + 1, r - 1), g->d + glimdd_level_off(l, r),
                       (size_t)glimdd_binom(n - l - 1, r - 1) * sizeof(glimdd_dig_t));
        }
        gt->p = 2 * (uint32_t)g->d[glimdd_level_off(l, 1)];
    }
    memset(&gt->x, 0, sizeof(gt->x));

    const uint32_t top = glimdd_xmask_has(&g->x, l) ? 1 : 0;
    A->p = g->p;
    A->x = g->x;
    if (top != 0) glimdd_xmask_flip(&A->x, l);
    *xtop = top;
}

uint32_t
xel_apply_basis(const glimdd_zn_t *Z, const glimdd_xel_t *e, uint64_t *bits)
{
    assert(xel_ok(Z, e));
    const uint32_t M = glimdd_level_M(e->level);
    uint64_t sum = 0;
    if (glimdd_sets_k0()) {
        const glimdd_dig_t *d = e->d;
        for (uint32_t base = 0; base < M; base += 64) {
            uint64_t b = k0_bits(bits, e->level + base);
            const uint32_t end = M - base < 64 ? M : base + 64;
            for (uint32_t c = base; c < end; c++, b >>= 1) sum += d[c] & (0u - (uint32_t)(b & 1));
        }
        for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) bits[i] ^= e->x.w[i];
        return (uint32_t)(sum % Z->N);
    }
    for (uint32_t c = 0; c < M; c++) {
        if (e->d[c] == 0) continue;
        glimdd_set_t a;
        glimdd_col_set(e->level, c, &a);
        bool inside = true;
        for (uint32_t i = 0; i < a.r && inside; i++) inside = ((bits[a.a[i] / 64] >> (a.a[i] % 64)) & 1) != 0;
        if (inside) sum += e->d[c];
    }
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) bits[i] ^= e->x.w[i];
    return (uint32_t)(sum % Z->N);
}

/* --- Conversions --------------------------------------------------------------- */

/* The lanes and the mask of e from the chain at i, as it walks; e is the identity before. */
static void
xel_load_chain(glimdd_xel_t *e, uint64_t i)
{
    while (i != 0) {
        const glimdd_cell_t c = glimdd_cell_read(i);
        if (glimdd_cell_is_x(c)) {
            e->x.w[glimdd_cell_xword(c)] = glimdd_cell_mask(c);
        } else {
            glimdd_set_t a;
            glimdd_skey_set(glimdd_cell_key(c), &a);
            e->d[glimdd_set_col(e->level, &a)] = glimdd_cell_digit(c);
        }
        i = glimdd_cell_tail(c);
    }
    assert(xmask_inside(&e->x, e->level));
}

/* The nonzero lanes of e as digit entries, in the innermost open frame, in the order of the columns. */
static uint32_t
xel_entries(const glimdd_xel_t *e, uint64_t **key, glimdd_dig_t **dig)
{
    const uint32_t M = glimdd_level_M(e->level);
    uint32_t n = 0;
    for (uint32_t c = 0; c < M; c++) n += e->d[c] != 0;
    *key = (uint64_t *)glimdd_scratch_alloc((size_t)n * sizeof(uint64_t));
    *dig = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)n * sizeof(glimdd_dig_t));
    n = 0;
    for (uint32_t c = 0; c < M; c++) {
        if (e->d[c] == 0) continue;
        glimdd_set_t a;
        glimdd_col_set(e->level, c, &a);
        (*key)[n] = glimdd_set_skey(&a);
        (*dig)[n] = e->d[c];
        n++;
    }
    return n;
}

glimdd_xel_t
xel_from_lim(LIMDD_LIM l, uint32_t level, EVBDD_WGT *lambda)
{
#ifndef NDEBUG
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
    assert(top >= level);
#endif
    glimdd_xel_t e = xel_alloc(level);
    xel_load_chain(&e, glimdd_lim_body(l));
    *lambda = glimdd_lim_weight(l);
    return e;
}

LIMDD_LIM
xel_to_lim(const glimdd_xel_t *e, EVBDD_WGT lambda)
{
    if (lambda == EVBDD_ZERO) return LIMDD_LIM_ZERO;
    assert(e->p < 2 * (uint64_t)glimdd_session.q);
    const EVBDD_WGT w = e->p == 0 ? lambda : wgt_mul(lambda, glimdd_omega2q(e->p));
    const glimdd_frame_t f = glimdd_scratch_open();
    uint64_t *key;
    glimdd_dig_t *dig;
    const uint32_t n = xel_entries(e, &key, &dig);
    const LIMDD_LIM l = glimdd_lim_make(&e->x, n, key, dig, w);
    glimdd_scratch_close(f);
    return l;
}

glimdd_xel_t
xel_from_body(uint64_t word, glimdd_word_kind_t kind, uint32_t level)
{
    glimdd_xel_t e = xel_alloc(level);
    xel_load_chain(&e, glimdd_rowword_body(word));
    const uint32_t phase = glimdd_rowword_phase(word);
    switch (kind) {
    case GLIMDD_WORD_BODY:
        assert(phase == 0);
        break;
    case GLIMDD_WORD_ROW:
        assert(glimdd_xmask_is_zero(&e.x));
        e.p = 2 * phase;
        break;
    case GLIMDD_WORD_FIBRE:
        e.p = phase;
        break;
    }
    return e;
}

uint64_t
xel_to_body(const glimdd_xel_t *e, glimdd_word_kind_t kind)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    uint64_t *key;
    glimdd_dig_t *dig;
    const uint32_t n = xel_entries(e, &key, &dig);
    const uint64_t body = glimdd_body_make(&e->x, n, key, dig);
    glimdd_scratch_close(f);
    switch (kind) {
    case GLIMDD_WORD_ROW:
        assert(glimdd_xmask_is_zero(&e->x) && e->p % 2 == 0);
        return glimdd_rowword(e->p / 2, body);
    case GLIMDD_WORD_FIBRE:
        return glimdd_rowword(e->p, body);
    case GLIMDD_WORD_BODY:
    default:
        return body;
    }
}
