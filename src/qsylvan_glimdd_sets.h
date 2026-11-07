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
 * The set codec of the generalised LIMDD: the digit sets of a session, their two
 * keys, and their dense columns at a level.
 *
 * Qubit j is level j, and level 0 is the root. A digit sits on a set a of session
 * qubits with 1 <= |a| <= k+1. Qubits are named globally, so I (x) e is e itself and
 * a child's rows are rows of its parent unchanged. A label or an element at level l
 * acts on Q_l = {l, ..., n-1}.
 *
 * THE KEYS
 *
 * Neither key depends on the level. In fields of 8 bits, most significant first:
 *
 *     skey(a) = [a_1][8 - r][a_2] ... [a_7]    the storage key
 *     okey(a) = [8 - r][a_1][a_2] ... [a_7]    the order key
 *
 * with unused fields 0, so the one is the other with its top two bytes swapped.
 * Ascending okey is the paper's order (15): arity descending, lexicographic within
 * an arity, so the sets holding the top qubit come first in each arity block.
 * Ascending skey is qubit-major: by top qubit; within it arity descending, then
 * lexicographic. So the digits of a level's top qubit are a prefix of a digit list. On
 * the sets of one arity the two orders agree. Everything that stores in skey order goes
 * through glimdd_set_skey. Only digit sets have keys, so a key's kind 8 - r is always in
 * 1 to 7 and a skey is never 0: an X-part is no entry of a list, but X cells at the head
 * of a body (qsylvan_glimdd_label.h).
 *
 * THE COLUMNS OF A LEVEL
 *
 * The layout of a Howell row of a diagonal group at level l is [d_a in order (15)
 * ..., c], the phase c last. There are blocks for r = k+1 down to 1: block r has
 * C(n-l, r) columns and starts at off_l(r), the sum of C(n-l, r') over r' > r. That
 * makes M_l digit columns, and the phase is column M_l. The T_l = C(n-l, k+1) top
 * columns come first, so pi_top is a prefix. Within block r, with
 * rho(a) = sum_{i=1..r} C(n-1-a_i, r+1-i), which does not depend on l,
 *
 *     col_l(a) = off_l(r) + C(n-l, r) - 1 - rho(a).
 *
 * The sets inside Q_l are the tail of each block of level 0. So going from level l+1
 * to level l prepends to block r the C(n-l-1, r-1) sets holding l, and the node maps
 * of qsylvan_glimdd_elem.h are block copies.
 *
 * ONE CODEC PER SESSION
 *
 * glimdd_sets_init builds the tables of one (n, k), in one static block, which is
 * read-only afterwards, by every worker. Its calls need no Lace worker and no other
 * table, and a test may call it again between groups; the session's init owns the
 * call otherwise. It must not run while a routine of this file or of
 * qsylvan_glimdd_elem.h runs.
 */

#ifndef QSYLVAN_GLIMDD_SETS_H
#define QSYLVAN_GLIMDD_SETS_H

#include <assert.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/** The most qubits of a set: k + 1 <= 7. */
#define GLIMDD_SET_MAX 7

/**
 * A set of qubits a[0] < ... < a[r-1], with 1 <= r <= GLIMDD_SET_MAX. The routines
 * below read only the first r entries, and write 0 to the others.
 */
typedef struct {
    uint8_t r;
    uint8_t a[GLIMDD_SET_MAX];
} glimdd_set_t;

/** The storage key of a set. */
static inline uint64_t
glimdd_set_skey(const glimdd_set_t *a)
{
    assert(a->r >= 1 && a->r <= GLIMDD_SET_MAX);
    uint64_t key = ((uint64_t)a->a[0] << 56) | ((uint64_t)(8u - a->r) << 48);
    for (uint32_t i = 1; i < a->r; i++) key |= (uint64_t)a->a[i] << (48 - 8 * i);
    return key;
}

/** The order key of a set. */
static inline uint64_t
glimdd_set_okey(const glimdd_set_t *a)
{
    assert(a->r >= 1 && a->r <= GLIMDD_SET_MAX);
    uint64_t key = (uint64_t)(8u - a->r) << 56;
    for (uint32_t i = 0; i < a->r; i++) key |= (uint64_t)a->a[i] << (48 - 8 * i);
    return key;
}

/** The least qubit of the set with this skey. A digit list is by it first. */
static inline uint32_t
glimdd_skey_top(uint64_t skey)
{
    return (uint32_t)(skey >> 56);
}

/**
 * The kind field of a word read as a skey, unchecked: 8 - r for the key of a set of r
 * qubits, so in 1 to 7. For a check of a word that may be no key; the readers below assert it.
 */
static inline uint32_t
glimdd_skey_kind(uint64_t skey)
{
    return (uint32_t)(skey >> 48) & 0xff;
}

/** The arity of the set with this skey. */
static inline uint32_t
glimdd_skey_arity(uint64_t skey)
{
    const uint32_t kind = glimdd_skey_kind(skey);
    assert(kind >= 1 && kind <= GLIMDD_SET_MAX);
    return 8 - kind;
}

/* The top two bytes of a key swapped: either key of a set from the other. */
static inline uint64_t
glimdd_key_swap(uint64_t key)
{
    return (key & UINT64_C(0x0000ffffffffffff)) | ((key >> 8) & UINT64_C(0x00ff000000000000)) |
           ((key << 8) & UINT64_C(0xff00000000000000));
}

/** The okey of the set with this skey. */
static inline uint64_t
glimdd_skey_to_okey(uint64_t skey)
{
    assert(glimdd_skey_kind(skey) >= 1 && glimdd_skey_kind(skey) <= GLIMDD_SET_MAX);
    return glimdd_key_swap(skey);
}

/** The skey of the set with this okey. */
static inline uint64_t
glimdd_okey_to_skey(uint64_t okey)
{
    assert(okey >> 56 >= 1 && okey >> 56 <= GLIMDD_SET_MAX);
    return glimdd_key_swap(okey);
}

/** The set with this skey. */
static inline void
glimdd_skey_set(uint64_t skey, glimdd_set_t *a)
{
    const uint32_t kind = glimdd_skey_kind(skey);
    assert(kind >= 1 && kind <= GLIMDD_SET_MAX);
    const uint32_t r = 8 - kind;
    a->r = (uint8_t)r;
    a->a[0] = (uint8_t)(skey >> 56);
    for (uint32_t i = 1; i < GLIMDD_SET_MAX; i++)
        a->a[i] = i < r ? (uint8_t)(skey >> (48 - 8 * i)) : 0;
}

/** The set with this okey. */
static inline void
glimdd_okey_set(uint64_t okey, glimdd_set_t *a)
{
    glimdd_skey_set(glimdd_okey_to_skey(okey), a);
}

/**
 * Builds the tables of a session of n qubits with digits on sets of at most k+1 of
 * them. Stops the run with a message, exit(1), outside the limits: n at most
 * min(LIMDD_MAX_QUBITS, 255), since a key holds a qubit in 8 bits; k + 1 <= 7, since a
 * key holds the kind in 8 bits and a set at most 7 qubits; and the digit sets of level
 * 0 fewer than 2^31, so that a column and the phase's column fit 32 bits. At n = 64
 * that allows k <= 6, and at n = 128, k <= 4.
 */
void glimdd_sets_init(uint32_t n, uint32_t k);

/** The tables are no longer valid. No routine below may run until the next init. */
void glimdd_sets_quit(void);

/** The n of the tables. */
uint32_t glimdd_sets_n(void);

/** The k of the tables. */
uint32_t glimdd_sets_k(void);

/** The binomial C(i, j), for i <= n and j <= k+1: below 2^31, and 0 for j > i. */
uint32_t glimdd_binom(uint32_t i, uint32_t j);

/** M_l, the digit columns of level l <= n; the phase is column M_l. */
uint32_t glimdd_level_M(uint32_t level);

/** T_l, the top columns of level l <= n, which come first: the sets of k+1 qubits. */
uint32_t glimdd_level_T(uint32_t level);

/**
 * off_l(r), where block r of level l <= n starts, for 0 <= r <= k+1; block r ends where
 * block r-1 starts, and off_l(0) = M_l, where the phase is.
 */
uint32_t glimdd_level_off(uint32_t level, uint32_t r);

/** col_l(a), for a set inside Q_l of at most k+1 qubits. */
uint32_t glimdd_set_col(uint32_t level, const glimdd_set_t *a);

/** The set at column c < M_l of level l, by the greedy decomposition: O(r log n). */
void glimdd_col_set(uint32_t level, uint32_t c, glimdd_set_t *a);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_SETS_H
