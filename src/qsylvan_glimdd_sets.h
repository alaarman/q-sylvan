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
 * glimdd_sets_init builds the tables of one (n, k), in one block, which is
 * read-only afterwards, by every worker. Its calls need no Lace worker and no other
 * table, and a test may call it again between groups; the session's init owns the
 * call otherwise. It must not run while a routine of this file or of
 * qsylvan_glimdd_elem.h runs.
 *
 * THE ALGEBRA
 *
 * A session runs one algebra, which qsylvan_glimdd_group.h selects: sparse, the general
 * one, or k0, for k = 0 and q in {2, 4, 8} only, with or without X, under which a routine
 * may take a path of its own for digit sets of one qubit. Both give the same labels, bit
 * for bit. A routine that has such a path reads one flag at its entry, glimdd_sets_k0(),
 * which lives in the tables: set by glimdd_sets_k0_on after the session's init, and
 * cleared by every glimdd_sets_init and by glimdd_sets_quit, so tables built again at
 * another k never carry the flag of an earlier session.
 *
 * At k = 0 a level has one block, of the sets {a} with l <= a < n, so M_l = T_l = n - l and
 * col_l({a}) = a - l: column c of level l is the qubit l + c. Under k0, glimdd_set_col and
 * glimdd_col_set say just that, inline, and the general rank and unrank below run only under
 * sparse.
 */

#ifndef QSYLVAN_GLIMDD_SETS_H
#define QSYLVAN_GLIMDD_SETS_H

#include <assert.h>
#include <stdbool.h>
#include <stdint.h>

#include <sylvan_platform.h>

#ifdef __cplusplus
extern "C" {
#endif

/** The most qubits of a set: k + 1 <= 7. */
#define GLIMDD_SET_MAX 7

/**
 * The algebra of a session (THE ALGEBRA above). SPARSE is 0, so a session's memset and
 * a test without a session leave it sparse. AUTO is a request only, which the session's
 * init resolves (qsylvan_glimdd_group.h); a session runs SPARSE or K0.
 */
typedef enum {
    GLIMDD_ALGEBRA_SPARSE = 0,
    GLIMDD_ALGEBRA_K0,
    GLIMDD_ALGEBRA_AUTO,
} glimdd_algebra_t;

/**
 * The tables of glimdd_sets_init, in one block on lines of their own, so that no mutable
 * static of another file shares one with them. Written by glimdd_sets_init,
 * glimdd_sets_k0_on, glimdd_sets_k0_off and glimdd_sets_quit only, between sessions, and
 * only read otherwise, so that no worker ever writes their cache lines. Read them through
 * the routines below; the block is here for glimdd_sets_k0, which is inline.
 */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    bool     ready;
    bool     k0;                                /* the k0 algebra's paths are on */
    uint32_t n, k;
    uint32_t binom[GLIMDD_SET_MAX + 1][256];    /* binom[j][i] = C(i, j), a column in a row */
    uint32_t off[256][GLIMDD_SET_MAX + 1];      /* off[l][r] = off_l(r); off[l][0] = M_l */
} glimdd_sets_tables_t;

_Static_assert(_Alignof(glimdd_sets_tables_t) == SYLVAN_SHARING_PAD &&
               sizeof(glimdd_sets_tables_t) % SYLVAN_SHARING_PAD == 0, "the tables share no line");

extern glimdd_sets_tables_t glimdd_sets_tables;

/** Whether the routines take the k0 algebra's paths: only from glimdd_sets_k0_on to the next init or quit. */
static inline bool
glimdd_sets_k0(void)
{
    return glimdd_sets_tables.k0;
}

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

/** The tables are no longer valid, and the k0 flag is cleared. No routine below may run until the next init. */
void glimdd_sets_quit(void);

/**
 * Sets the k0 flag, after glimdd_sets_init and before any routine runs: by the session's init
 * when it resolves K0, or by glimdd_algebra_force. Stops the run with a message, exit(1), if the
 * tables are not built or k is not 0.
 */
void glimdd_sets_k0_on(void);

/** Clears the k0 flag, between sessions or before any routine of the session runs. */
void glimdd_sets_k0_off(void);

/*
 * The accessors that every routine calls per column or per element are inline. They only read
 * the tables, as glimdd_sets_k0 does.
 */

/** The n of the tables. */
static inline uint32_t
glimdd_sets_n(void)
{
    assert(glimdd_sets_tables.ready);
    return glimdd_sets_tables.n;
}

/** The k of the tables. */
static inline uint32_t
glimdd_sets_k(void)
{
    assert(glimdd_sets_tables.ready);
    return glimdd_sets_tables.k;
}

/** The binomial C(i, j), for i <= n and j <= k+1: below 2^31, and 0 for j > i. */
uint32_t glimdd_binom(uint32_t i, uint32_t j);

/** M_l, the digit columns of level l <= n; the phase is column M_l. */
static inline uint32_t
glimdd_level_M(uint32_t level)
{
    assert(glimdd_sets_tables.ready && level <= glimdd_sets_tables.n);
    return glimdd_sets_tables.off[level][0];
}

/** T_l, the top columns of level l <= n, which come first: the sets of k+1 qubits. */
static inline uint32_t
glimdd_level_T(uint32_t level)
{
    assert(glimdd_sets_tables.ready && level <= glimdd_sets_tables.n);
    return glimdd_sets_tables.off[level][glimdd_sets_tables.k];    /* only block k+1 lies before block k */
}

/**
 * off_l(r), where block r of level l <= n starts, for 0 <= r <= k+1; block r ends where
 * block r-1 starts, and off_l(0) = M_l, where the phase is.
 */
uint32_t glimdd_level_off(uint32_t level, uint32_t r);

/** glimdd_set_col's general path, the rank of (15): call glimdd_set_col. */
uint32_t glimdd_set_col_sparse(uint32_t level, const glimdd_set_t *a);

/** glimdd_col_set's general path, by the greedy decomposition: call glimdd_col_set. */
void glimdd_col_set_sparse(uint32_t level, uint32_t c, glimdd_set_t *a);

/** col_l(a), for a set inside Q_l of at most k+1 qubits; under k0, a_1 - l. */
static inline uint32_t
glimdd_set_col(uint32_t level, const glimdd_set_t *a)
{
    if (glimdd_sets_k0()) {
        assert(level <= glimdd_sets_tables.n && a->r == 1 && a->a[0] >= level && a->a[0] < glimdd_sets_tables.n);
        return a->a[0] - level;
    }
    return glimdd_set_col_sparse(level, a);
}

/**
 * The set at column c < M_l of level l: O(r log n) by the greedy decomposition, and under k0
 * the set {l + c}.
 */
static inline void
glimdd_col_set(uint32_t level, uint32_t c, glimdd_set_t *a)
{
    if (glimdd_sets_k0()) {
        assert(c < glimdd_level_M(level));
        const glimdd_set_t one = { 1, { (uint8_t)(level + c), 0, 0, 0, 0, 0, 0 } };
        *a = one;
        return;
    }
    glimdd_col_set_sparse(level, c, a);
}

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_SETS_H
