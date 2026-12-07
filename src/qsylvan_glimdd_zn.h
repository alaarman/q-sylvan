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
 * Arithmetic over Z_N for the Howell forms of the generalised LIMDD, for any
 * 1 <= N <= 65536 chosen at run time. Header-only, so that the row loops inline.
 *
 * An entry of Z_N is a uint16 lane holding a value in [0, N). Two lanes multiply
 * to at most (2^16 - 1)^2 < 2^32, the range zn_red takes. So every product is
 * reduced on its own before it is added or subtracted: a sum of two products
 * can reach 2 (N - 1)^2, about 2^33, which zn_red refuses. A multiplier that is
 * not a lane (a quotient, N / p, a coefficient of zn_xgcd) is first brought into
 * [0, N). Nothing here allocates or has state, and nothing is shared.
 *
 * The lane kernels (zn_reduce_lanes, zn_axpy, zn_scale, zn_combine2) branch once
 * per call. Where N is a power of two they run a plain loop under the mask, with
 * every product formed in uint32: two uint16 lanes would promote to int, and
 * 65535 * 65535 overflows an int. A uint32 sum that wraps is still right, as N
 * divides 2^32. Such a loop has no per-lane branch, and the compiler vectorises
 * it. Any other N takes Lemire's fastmod per product, the reduction of zn_red.
 * The values are those of the per-lane ops in every case. Two rows passed to one
 * kernel do not overlap (restrict; a Debug build checks it), and every lane and
 * multiplier given to zn_axpy, zn_scale and zn_combine2 lies in [0, N) (also
 * checked in Debug, before the loop).
 */

#ifndef QSYLVAN_GLIMDD_ZN_H
#define QSYLVAN_GLIMDD_ZN_H

#include <assert.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#ifdef __cplusplus
extern "C" {
#endif

/** An entry of Z_N, 1 <= N <= 65536. */
typedef uint16_t glimdd_dig_t;

/* The product of fastmod; GCC flags a bare __int128 under -Wpedantic. */
__extension__ typedef unsigned __int128 glimdd_u128_t;

/* The kernels' rows do not overlap; C++ has no restrict, and loses only the hint. */
#ifdef __cplusplus
#define GLIMDD_ZN_RESTRICT
#else
#define GLIMDD_ZN_RESTRICT restrict
#endif

/** The ring Z_N. N = 1 is no prime power here: it has p = 0, and no nonzero entry. */
typedef struct {
    uint32_t N;                     /* the modulus */
    uint32_t p, e;                  /* N = p^e if N is a prime power (a chain ring), else p = 0 */
    uint32_t mask;                  /* N - 1 if N is a power of two, else 0 */
    uint64_t rcp;                   /* UINT64_MAX / N + 1: reduces a value below 2^32 */
} glimdd_zn_t;

/**
 * Factors N by trial division. An N outside [1, 2^16] stops the run with a message, in every build
 * (design 0.3, D97): its entries would not fit a lane.
 */
static inline void
zn_init(glimdd_zn_t *Z, uint32_t N)
{
    if (N < 1 || N > (UINT32_C(1) << 16)) {
        fprintf(stderr, "sylvan: glimdd: Z_N with N = %u; a Howell modulus is 1 to 2^16\n", N);
        exit(1);
    }
    Z->N = N;
    Z->p = 0;
    Z->e = 0;
    Z->mask = (N & (N - 1)) == 0 ? N - 1 : 0;
    Z->rcp = UINT64_MAX / N + 1;    /* wraps to 0 at N = 1, and zn_red then gives 0 */
    if (N == 1) return;

    uint32_t q = 2;                 /* the least prime factor */
    while (q * q <= N && N % q != 0) q++;
    if (q * q > N) q = N;
    uint32_t rest = N, e = 0;
    while (rest % q == 0) {
        rest /= q;
        e++;
    }
    if (rest == 1) {
        Z->p = q;
        Z->e = e;
    }
}

/**
 * The same ring, as if N were no prime power: p = e = 0. Every routine then takes
 * its general path on a prime power too (the Howell driver's xgcd merges, the CRT
 * lift of zn_unit_normaliser), which the tests compare with the chain path.
 */
static inline void
zn_init_xgcd(glimdd_zn_t *Z, uint32_t N)
{
    zn_init(Z, N);
    Z->p = 0;
    Z->e = 0;
}

/**
 * v mod N, for v < 2^32 only: the mask, or Lemire's fastmod, exact for 32-bit v
 * and N. The argument is 64 bits wide so that the assert sees what the caller
 * formed: a negative int64 arrives with its high bits set, and a sum of 2^32 or
 * more is not first narrowed to a wrong 32-bit value.
 */
static inline uint32_t
zn_red(const glimdd_zn_t *Z, uint64_t v)
{
    assert(v >> 32 == 0);
    if (Z->mask != 0) return (uint32_t)v & Z->mask;
    const uint64_t low = Z->rcp * v;
    return (uint32_t)(((glimdd_u128_t)low * Z->N) >> 64);
}

/* zn_red's fastmod with the ring's fields in hand, for v < 2^32: the kernels' loop over any N. */
static inline uint32_t
zn_fastmod(uint64_t rcp, uint32_t N, uint64_t v)
{
    const uint64_t low = rcp * v;
    return (uint32_t)(((glimdd_u128_t)low * N) >> 64);
}

/** a b, for a, b in [0, N). */
static inline uint32_t
zn_mul(const glimdd_zn_t *Z, uint32_t a, uint32_t b)
{
    assert(a < Z->N && b < Z->N);
    return zn_red(Z, (uint64_t)a * b);
}

/** a + b, for a, b in [0, N). */
static inline uint32_t
zn_add(const glimdd_zn_t *Z, uint32_t a, uint32_t b)
{
    assert(a < Z->N && b < Z->N);
    const uint32_t s = a + b;
    return s >= Z->N ? s - Z->N : s;
}

/** a - b, for a, b in [0, N). */
static inline uint32_t
zn_sub(const glimdd_zn_t *Z, uint32_t a, uint32_t b)
{
    assert(a < Z->N && b < Z->N);
    return a >= b ? a - b : a + Z->N - b;
}

/** -a, for a in [0, N). */
static inline uint32_t
zn_neg(const glimdd_zn_t *Z, uint32_t a)
{
    assert(a < Z->N);
    return a == 0 ? 0 : Z->N - a;
}

#ifndef NDEBUG
/* The kernels' preconditions, for their Debug asserts: n lanes of r in [0, N); two runs of n lanes apart. */
static inline int
zn_lanes_ok(const glimdd_zn_t *Z, const glimdd_dig_t *r, size_t n)
{
    for (size_t j = 0; j < n; j++)
        if (r[j] >= Z->N) return 0;
    return 1;
}

static inline int
zn_lanes_apart(const glimdd_dig_t *a, const glimdd_dig_t *b, size_t n)
{
    const uintptr_t pa = (uintptr_t)a, pb = (uintptr_t)b, len = (uintptr_t)n * sizeof(glimdd_dig_t);
    return n == 0 || pa + len <= pb || pb + len <= pa;
}
#endif

/** Brings the n lanes of r into [0, N): a lane can hold more than an entry. */
static inline void
zn_reduce_lanes(const glimdd_zn_t *Z, glimdd_dig_t *r, size_t n)
{
    const uint32_t mask = Z->mask;
    if (mask != 0) {
        for (size_t j = 0; j < n; j++) r[j] = (glimdd_dig_t)(r[j] & mask);
        return;
    }
    const uint32_t N = Z->N;
    const uint64_t rcp = Z->rcp;
    for (size_t j = 0; j < n; j++) r[j] = (glimdd_dig_t)zn_fastmod(rcp, N, r[j]);
}

/** dst -= t src, over n lanes, for t in [0, N); dst and src do not overlap. */
static inline void
zn_axpy(const glimdd_zn_t *Z, glimdd_dig_t *GLIMDD_ZN_RESTRICT dst, uint32_t t,
        const glimdd_dig_t *GLIMDD_ZN_RESTRICT src, size_t n)
{
    assert(t < Z->N && zn_lanes_apart(dst, src, n));
    assert(zn_lanes_ok(Z, dst, n) && zn_lanes_ok(Z, src, n));
    const uint32_t mask = Z->mask;
    if (mask != 0) {
        for (size_t j = 0; j < n; j++) {
            const uint32_t d = dst[j], b = src[j];
            dst[j] = (glimdd_dig_t)((d - t * b) & mask);
        }
        return;
    }
    const uint32_t N = Z->N;
    const uint64_t rcp = Z->rcp;
    for (size_t j = 0; j < n; j++) {
        const uint32_t d = dst[j], p = zn_fastmod(rcp, N, (uint64_t)t * src[j]);
        dst[j] = (glimdd_dig_t)(d >= p ? d - p : d + N - p);
    }
}

/** r *= a, over n lanes, for a in [0, N). */
static inline void
zn_scale(const glimdd_zn_t *Z, glimdd_dig_t *r, uint32_t a, size_t n)
{
    assert(a < Z->N && zn_lanes_ok(Z, r, n));
    const uint32_t mask = Z->mask;
    if (mask != 0) {
        for (size_t j = 0; j < n; j++) {
            const uint32_t b = r[j];
            r[j] = (glimdd_dig_t)((a * b) & mask);
        }
        return;
    }
    const uint32_t N = Z->N;
    const uint64_t rcp = Z->rcp;
    for (size_t j = 0; j < n; j++) r[j] = (glimdd_dig_t)zn_fastmod(rcp, N, (uint64_t)a * r[j]);
}

/**
 * (x, y) <- (s x + t y, u x + v y) over n lanes, both from the old lanes, for
 * s, t, u, v in [0, N): the simultaneous step of a merge. x and y do not overlap.
 */
static inline void
zn_combine2(const glimdd_zn_t *Z, glimdd_dig_t *GLIMDD_ZN_RESTRICT x, glimdd_dig_t *GLIMDD_ZN_RESTRICT y,
            uint32_t s, uint32_t t, uint32_t u, uint32_t v, size_t n)
{
    assert(s < Z->N && t < Z->N && u < Z->N && v < Z->N && zn_lanes_apart(x, y, n));
    assert(zn_lanes_ok(Z, x, n) && zn_lanes_ok(Z, y, n));
    const uint32_t mask = Z->mask;
    if (mask != 0) {
        for (size_t j = 0; j < n; j++) {
            const uint32_t a = x[j], b = y[j];
            x[j] = (glimdd_dig_t)((s * a + t * b) & mask);
            y[j] = (glimdd_dig_t)((u * a + v * b) & mask);
        }
        return;
    }
    const uint32_t N = Z->N;
    const uint64_t rcp = Z->rcp;
    for (size_t j = 0; j < n; j++) {
        const uint32_t a = x[j], b = y[j];
        const uint32_t sa = zn_fastmod(rcp, N, (uint64_t)s * a), tb = zn_fastmod(rcp, N, (uint64_t)t * b);
        const uint32_t ua = zn_fastmod(rcp, N, (uint64_t)u * a), vb = zn_fastmod(rcp, N, (uint64_t)v * b);
        x[j] = (glimdd_dig_t)(sa + tb >= N ? sa + tb - N : sa + tb);
        y[j] = (glimdd_dig_t)(ua + vb >= N ? ua + vb - N : ua + vb);
    }
}

/** gcd(a, b); gcd(a, 0) = a. */
static inline uint32_t
zn_gcd(uint32_t a, uint32_t b)
{
    while (b != 0) {
        const uint32_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

/** g = gcd(a, b) = s a + t b, with |s| <= max(b, 1) and |t| <= max(a, 1). */
static inline uint32_t
zn_xgcd(uint32_t a, uint32_t b, int64_t *s, int64_t *t)
{
    int64_t s0 = 1, s1 = 0, t0 = 0, t1 = 1;
    while (b != 0) {
        const uint32_t q = a / b, r = a % b;
        const int64_t s2 = s0 - (int64_t)q * s1, t2 = t0 - (int64_t)q * t1;
        a = b;
        b = r;
        s0 = s1;
        s1 = s2;
        t0 = t1;
        t1 = t2;
    }
    *s = s0;
    *t = t0;
    return a;
}

/** The inverse of a modulo n, for a coprime to n, in [0, n); 0 at n = 1. */
static inline uint32_t
zn_inv_mod(uint32_t a, uint32_t n)
{
    int64_t s, t;
    const uint32_t g = zn_xgcd(a % n, n, &s, &t);
    assert(g == 1);
    (void)g;
    s %= (int64_t)n;
    return (uint32_t)(s < 0 ? s + (int64_t)n : s);
}

/** The multipliers of a merge's simultaneous step, each in [0, N). */
typedef struct {
    uint32_t s, t;                  /* the new pivot: s x + t y */
    uint32_t u, v;                  /* the new row: u x + v y */
} glimdd_merge_t;

/**
 * One merge of a pivot row with entry a and a row with entry b, 1 <= a, b < N,
 * with g = gcd(a, b) = s a + t b: (pivot, row) <- (s pivot + t row, (b/g) pivot
 * - (a/g) row). The matrix has determinant -1, so the step is unimodular; the
 * new pivot's entry is g and the new row's is 0. By the bounds of zn_xgcd, s and
 * t lie in (-N, N), so one conditional addition brings each into [0, N).
 */
static inline glimdd_merge_t
zn_merge(const glimdd_zn_t *Z, uint32_t a, uint32_t b)
{
    assert(a >= 1 && a < Z->N && b >= 1 && b < Z->N);
    const int64_t N = Z->N;
    int64_t s, t;
    const uint32_t g = zn_xgcd(a, b, &s, &t);
    assert(s > -N && s < N && t > -N && t < N);
    glimdd_merge_t m;
    m.s = (uint32_t)(s < 0 ? s + N : s);
    m.t = (uint32_t)(t < 0 ? t + N : t);
    m.u = b / g;
    m.v = zn_neg(Z, a / g);
    return m;
}

/** The p-adic valuation of a in a chain ring; e for a = 0. */
static inline uint32_t
zn_val(const glimdd_zn_t *Z, uint32_t a)
{
    assert(Z->p != 0 && a < Z->N);
    if (a == 0) return Z->e;
    uint32_t v = 0;
    while (a % Z->p == 0) {
        a /= Z->p;
        v++;
    }
    return v;
}

/** p^j in a chain ring, for j <= e. */
static inline uint32_t
zn_ppow(const glimdd_zn_t *Z, uint32_t j)
{
    assert(Z->p != 0 && j <= Z->e);
    uint32_t r = 1;
    while (j-- > 0) r *= Z->p;
    return r;
}

/**
 * Scales a to its gcd with N: returns a unit u of Z_N for which u * a and g = gcd(a, N)
 * agree modulo N, for a in [0, N); 1 when a is 0 or N is 1. For N = p^e, u inverts the
 * part of a that p does not divide. For other N, let m = N / g: c0 inverts a / g modulo m,
 * and the CRT turns c0 into the u that is still c0 modulo m and is 1 modulo h, the part of
 * N that shares no prime with m. Each prime of N is a prime of m or of h, and u is a unit
 * modulo both, so it is one modulo N. A few gcds, O(log N) each.
 */
static inline uint32_t
zn_unit_normaliser(const glimdd_zn_t *Z, uint32_t a)
{
    assert(a < Z->N);
    const uint32_t N = Z->N;
    if (N == 1 || a == 0) return 1;
    if (Z->p != 0) {
        while (a % Z->p == 0) a /= Z->p;
        return zn_inv_mod(a, N);
    }
    const uint32_t g = zn_gcd(a, N), Np = N / g;
    const uint32_t c0 = zn_inv_mod((a / g) % Np, Np);
    uint32_t h = N;
    for (uint32_t d = zn_gcd(h, Np); d != 1; d = zn_gcd(h, Np)) h /= d;
    if (h == 1) return c0 % N;
    /* c0 + Np k = 1 modulo h, for the k below; Np h is below 2^33. */
    const uint64_t k = (uint64_t)((1 + h - c0 % h) % h) * zn_inv_mod(Np % h, h) % h;
    return (uint32_t)(((uint64_t)c0 + (uint64_t)Np * k) % N);
}

/** Omega(n): the prime factors of n >= 1, with multiplicity. */
static inline uint32_t
zn_omega(uint32_t n)
{
    assert(n >= 1);
    uint32_t count = 0;
    for (uint32_t d = 2; d * d <= n; d++) {
        while (n % d == 0) {
            n /= d;
            count++;
        }
    }
    return n > 1 ? count + 1 : count;
}

/** q = 2^alpha o, with o odd, for q >= 1. */
static inline void
zn_two_adic(uint32_t q, uint32_t *alpha, uint32_t *o)
{
    assert(q >= 1);
    uint32_t a = 0;
    while (q % 2 == 0) {
        q /= 2;
        a++;
    }
    *alpha = a;
    *o = q;
}

/** A c with c a = b modulo n, which needs gcd(a, n) to divide b: the least one. */
static inline uint32_t
zn_solve_lin(uint32_t a, uint32_t b, uint32_t n)
{
    assert(n >= 1);
    a %= n;
    b %= n;
    const uint32_t g = zn_gcd(a, n);
    assert(b % g == 0);
    const uint32_t n2 = n / g;
    if (b == 0 || n2 == 1) return 0;
    return (uint32_t)((uint64_t)(b / g) * zn_inv_mod((a / g) % n2, n2) % n2);
}

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_ZN_H
