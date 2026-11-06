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
 * The set codec of qsylvan_glimdd_sets.h. The tables are static and of fixed size, so
 * nothing is allocated and nothing can leak. They are written by glimdd_sets_init and
 * glimdd_sets_quit only, between sessions, and only read otherwise, so that no worker
 * ever writes their cache lines. They take lines of their own, so that no mutable static
 * of another file shares one with them.
 */

#include <assert.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <sylvan_platform.h>

#include "qsylvan_glimdd_sets.h"
#include "qsylvan_limdd_pauli.h"

/* A key holds a qubit in 8 bits. */
#define SETS_MAX_QUBITS (LIMDD_MAX_QUBITS < 255 ? LIMDD_MAX_QUBITS : 255)

/* M_0 is below this, so that a column and the phase's column fit 32 bits. */
#define SETS_MAX_COLUMNS (UINT64_C(1) << 31)

typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    bool     ready;
    uint32_t n, k;
    uint32_t binom[GLIMDD_SET_MAX + 1][256];    /* binom[j][i] = C(i, j), a column in a row */
    uint32_t off[256][GLIMDD_SET_MAX + 1];      /* off[l][r] = off_l(r); off[l][0] = M_l */
} sets_tables_t;

_Static_assert(_Alignof(sets_tables_t) == SYLVAN_SHARING_PAD && sizeof(sets_tables_t) % SYLVAN_SHARING_PAD == 0,
               "the tables share no line");

static sets_tables_t sets;

void
glimdd_sets_init(uint32_t n, uint32_t k)
{
    if (n > SETS_MAX_QUBITS) {
        fprintf(stderr, "sylvan: glimdd takes at most %u qubits here, not %u\n", (unsigned)SETS_MAX_QUBITS, n);
        exit(1);
    }
    if (k >= GLIMDD_SET_MAX) {
        fprintf(stderr, "sylvan: glimdd takes k + 1 <= %d, not k = %u\n", GLIMDD_SET_MAX, k);
        exit(1);
    }

    /* The binomials C(n, j) for j <= k+1 and their sum, in 64 bits: C(255, 7) is below 2^44. */
    uint64_t row[GLIMDD_SET_MAX + 1] = { 1 };
    for (uint32_t i = 1; i <= n; i++)
        for (uint32_t j = k + 1; j >= 1; j--) row[j] += row[j - 1];
    uint64_t M0 = 0;
    for (uint32_t j = 1; j <= k + 1; j++) M0 += row[j];
    if (M0 >= SETS_MAX_COLUMNS) {
        fprintf(stderr, "sylvan: glimdd has %llu digit sets at n = %u, k = %u, and takes fewer than 2^31\n",
                (unsigned long long)M0, n, k);
        exit(1);
    }

    /* Every C(i, j) with j >= 1 is one term of some M_l <= M_0, and C(i, 0) = 1. */
    memset(&sets, 0, sizeof(sets));
    sets.n = n;
    sets.k = k;
    sets.binom[0][0] = 1;
    for (uint32_t i = 1; i <= n; i++) {
        sets.binom[0][i] = 1;
        for (uint32_t j = 1; j <= k + 1; j++) sets.binom[j][i] = sets.binom[j - 1][i - 1] + sets.binom[j][i - 1];
    }
    for (uint32_t l = 0; l <= n; l++) {
        /* off[l][k + 1] = 0 */
        for (uint32_t r = k + 1; r >= 1; r--) sets.off[l][r - 1] = sets.off[l][r] + sets.binom[r][n - l];
    }
    sets.ready = true;
}

void
glimdd_sets_quit(void)
{
    sets.ready = false;
}

uint32_t
glimdd_sets_n(void)
{
    assert(sets.ready);
    return sets.n;
}

uint32_t
glimdd_sets_k(void)
{
    assert(sets.ready);
    return sets.k;
}

uint32_t
glimdd_binom(uint32_t i, uint32_t j)
{
    assert(sets.ready && i <= sets.n && j <= sets.k + 1);
    return sets.binom[j][i];
}

uint32_t
glimdd_level_M(uint32_t level)
{
    assert(sets.ready && level <= sets.n);
    return sets.off[level][0];
}

uint32_t
glimdd_level_T(uint32_t level)
{
    assert(sets.ready && level <= sets.n);
    return sets.off[level][sets.k];     /* only block k+1 lies before block k */
}

uint32_t
glimdd_level_off(uint32_t level, uint32_t r)
{
    assert(sets.ready && level <= sets.n && r <= sets.k + 1);
    return sets.off[level][r];
}

#ifndef NDEBUG
/* A set inside Q_level of at most k+1 qubits. */
static bool
sets_valid(uint32_t level, const glimdd_set_t *a)
{
    if (a->r < 1 || a->r > sets.k + 1) return false;
    if (a->a[0] < level || a->a[a->r - 1] >= sets.n) return false;
    for (uint32_t i = 1; i < a->r; i++)
        if (a->a[i - 1] >= a->a[i]) return false;
    return true;
}
#endif

uint32_t
glimdd_set_col(uint32_t level, const glimdd_set_t *a)
{
    assert(sets.ready && level <= sets.n);
    assert(sets_valid(level, a));
    const uint32_t r = a->r;
    uint32_t rho = 0;
    for (uint32_t i = 0; i < r; i++) rho += sets.binom[r - i][sets.n - 1 - a->a[i]];
    /* off_l(r) + C(n-l, r) = off_l(r-1) */
    return sets.off[level][r - 1] - 1 - rho;
}

void
glimdd_col_set(uint32_t level, uint32_t c, glimdd_set_t *a)
{
    assert(sets.ready && level <= sets.n);
    assert(c < sets.off[level][0]);
    const uint32_t *off = sets.off[level];

    /* Block r holds c iff off[r] <= c < off[r-1]. An empty block holds nothing. */
    uint32_t r = sets.k + 1;
    while (c >= off[r - 1]) r--;
    a->r = (uint8_t)r;

    /* rho = the sum of C(b_i, r-i) over the reflected set b_0 > b_1 > ..., b_i = n-1-a_i.
     * Each b_i is the largest b with C(b, r-i) <= the rest of rho, and b >= r-i-1 has
     * C(b, r-i) = 0 at its lower end. It lies below the b_i before it, and b_0 in Q_l. */
    uint32_t rho = off[r - 1] - 1 - c;
    uint32_t hi = sets.n - level - 1;
    for (uint32_t i = 0; i < r; i++) {
        const uint32_t j = r - i;
        const uint32_t *binom = sets.binom[j];
        uint32_t lo = j - 1;
        while (lo < hi) {
            const uint32_t mid = lo + (hi - lo + 1) / 2;
            if (binom[mid] <= rho) lo = mid;
            else hi = mid - 1;
        }
        a->a[i] = (uint8_t)(sets.n - 1 - lo);
        rho -= binom[lo];
        hi = lo - 1;    /* at j = 1 it wraps, and is not read again */
    }
    assert(rho == 0);
    for (uint32_t i = r; i < GLIMDD_SET_MAX; i++) a->a[i] = 0;
}
