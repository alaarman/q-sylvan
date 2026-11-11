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
 * Interned labels of the generalised LIMDD, as in qsylvan_glimdd_label.h: the tables, the
 * body's cells, the LIM buckets, the omega table and the label algebra. Its state is
 * glimdd_session, written by init and quit only, and what each worker has in its scratch frames.
 */

#include <assert.h>
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_scratch.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

glimdd_session_t glimdd_session = { .body = NULL };

/*
 * The two reads of a table's words that do not go through glimdd_cell_read: a LIM bucket, which is no
 * cell, and a tail in the collector's walk, which is not counted; and the one write outside
 * llmsset_lookup, of a LIM bucket's weight by the collector's remap (design 4.3). Past them the
 * compiler holds the rule of label.h: no routine of this file reaches a table's words by
 * llmsset_index_to_ptr.
 */
static inline const uint64_t *
lim_bucket(LIMDD_LIM l)
{
    assert(l >= 2 && l < llmsset_get_size(glimdd_session.lim));
    return (const uint64_t *)llmsset_index_to_ptr(glimdd_session.lim, l);
}

static inline uint64_t
mark_tail(llmsset_t body, uint64_t i)
{
    const uint64_t *p = (const uint64_t *)llmsset_index_to_ptr(body, i);
    return p[1] & GLIMDD_INDEX_MASK;
}

/* Word1 of a marked LIM bucket, its weight, for gc_remap_weights alone: between marking and the rehash. */
static inline uint64_t *
lim_weight_word(uint64_t i)
{
    assert(i >= 2 && i < llmsset_get_size(glimdd_session.lim) && llmsset_is_marked(glimdd_session.lim, i));
    return (uint64_t *)llmsset_index_to_ptr(glimdd_session.lim, i) + 1;
}

#pragma GCC poison llmsset_index_to_ptr

/* The sparse codec is the only one that knows cells: see glimdd_body_codecs at the end. */
static uint64_t sparse_make(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig);
static uint64_t sparse_decode(uint64_t i, uint32_t cap, glimdd_sparse_t *D);
static void     sparse_xmask(uint64_t i, glimdd_xmask_t *x);
static uint32_t sparse_nnz(uint64_t i);
static void     sparse_mark(uint64_t i);

/* 2 pi, to all the bits a double holds. */
#define GLIMDD_TAU 6.283185307179586476925286766559

/* --- The checked lookup ---------------------------------------------------- */

#ifndef NDEBUG
SYLVAN_TLS uint64_t glimdd_tls_lookups, glimdd_tls_lim_lookups, glimdd_tls_reads;

void
glimdd_count_reset(void)
{
    glimdd_tls_lookups = 0;
    glimdd_tls_lim_lookups = 0;
    glimdd_tls_reads = 0;
}

uint64_t
glimdd_count_lookups(void)
{
    return glimdd_tls_lookups;
}

uint64_t
glimdd_count_lim_lookups(void)
{
    return glimdd_tls_lim_lookups;
}

uint64_t
glimdd_count_reads(void)
{
    return glimdd_tls_reads;
}
#endif

/*
 * The message of a full table, as lim.c's die, and the end of the run. It counts for itself, bucket by
 * bucket: llmsset_count_marked is a Lace task, and a lookup can be here with a scratch frame open (design 4.4).
 */
static void
table_is_full(llmsset_t table, const char *name)
{
    const size_t size = llmsset_get_size(table);
    size_t used = 0;
    for (size_t i = 0; i < size; i++) used += (size_t)llmsset_is_marked(table, i);
    fprintf(stderr, "sylvan: glimdd %s table is full (%llu of %llu buckets used)\n", name, (unsigned long long)used,
            (unsigned long long)size);
    exit(1);
}

uint64_t
glimdd_lookup(llmsset_t table, const char *name, uint64_t a, uint64_t b, int *created)
{
#ifndef NDEBUG
    if (table == glimdd_session.body) glimdd_tls_lookups++;
    else if (table == glimdd_session.lim) glimdd_tls_lim_lookups++;
#endif
    const uint64_t i = llmsset_lookup(table, a, b, created);
    if (i == 0) table_is_full(table, name);
    return i;
}

/* --- Decoded forms --------------------------------------------------------- */

glimdd_sparse_t
glimdd_sparse_alloc(uint32_t cap)
{
    glimdd_sparse_t D;
    memset(&D, 0, sizeof(D));
    D.key = (uint64_t *)glimdd_scratch_alloc((size_t)cap * sizeof(uint64_t));
    D.dig = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)cap * sizeof(glimdd_dig_t));
    D.cell = (uint64_t *)glimdd_scratch_alloc((size_t)cap * sizeof(uint64_t));
    return D;
}

static uint64_t
sparse_decode(uint64_t i, uint32_t cap, glimdd_sparse_t *D)
{
    D->n = 0;
    memset(&D->x, 0, sizeof(D->x));
    memset(D->xcell, 0, sizeof(D->xcell));
    memset(D->xtail, 0, sizeof(D->xtail));
    while (i != 0) {
        /* Past the first digit only digits follow, so a full array stops it without a read. */
        if (D->n == cap && cap != 0) return i;
        const glimdd_cell_t c = glimdd_cell_read(i);
        const uint64_t tail = glimdd_cell_tail(c);
        if (glimdd_cell_is_x(c)) {
            const uint32_t w = glimdd_cell_xword(c);
            D->x.w[w] = glimdd_cell_mask(c);
            D->xcell[w] = i;
            D->xtail[w] = tail;
        } else {
            if (cap == 0) return i;
            D->key[D->n] = glimdd_cell_key(c);
            D->dig[D->n] = glimdd_cell_digit(c);
            D->cell[D->n] = i;
            D->n++;
        }
        i = tail;
    }
    return 0;
}

uint64_t
glimdd_body_decode(uint64_t i, uint32_t cap, glimdd_sparse_t *D)
{
    return glimdd_session.codec->decode(i, cap, D);
}

static uint32_t
sparse_nnz(uint64_t i)
{
    uint32_t n = 0;
    while (i != 0) {
        const glimdd_cell_t c = glimdd_cell_read(i);
        if (!glimdd_cell_is_x(c)) n++;
        i = glimdd_cell_tail(c);
    }
    return n;
}

uint32_t
glimdd_body_nnz(uint64_t i)
{
    return glimdd_session.codec->nnz(i);
}

void
glimdd_body_decode_all(uint64_t i, glimdd_sparse_t *D)
{
    const uint32_t nnz = glimdd_body_nnz(i);
    *D = glimdd_sparse_alloc(nnz);
    (void)glimdd_body_decode(i, nnz, D);
}

/*
 * The X cells of a body: at most W reads, as it stops at the first digit cell, whose index it
 * returns, or after the cell of word W - 1, whose tail it returns unread. x may be NULL.
 */
static uint64_t
xcells_walk(uint64_t i, glimdd_xmask_t *x)
{
    while (i != 0) {
        const glimdd_cell_t c = glimdd_cell_read(i);
        if (!glimdd_cell_is_x(c)) return i;
        const uint32_t w = glimdd_cell_xword(c);
        if (x != NULL) x->w[w] = glimdd_cell_mask(c);
        i = glimdd_cell_tail(c);
        if (w == LIMDD_PAULI_WORDS - 1) return i;
    }
    return 0;
}

static void
sparse_xmask(uint64_t i, glimdd_xmask_t *x)
{
    memset(x, 0, sizeof(*x));
    (void)xcells_walk(i, x);
}

void
glimdd_body_xmask(uint64_t i, glimdd_xmask_t *x)
{
    glimdd_session.codec->xmask(i, x);
}

uint64_t
glimdd_body_digit_head(uint64_t i)
{
    return xcells_walk(i, NULL);
}

/* --- Building a body ------------------------------------------------------- */

#ifndef NDEBUG
/* A skey of a digit set of the session: 1 to k+1 qubits below n, ascending, unused fields 0. */
static bool
key_of_session(uint64_t key)
{
    const uint32_t kind = glimdd_skey_kind(key);
    if (kind < 1 || kind > GLIMDD_SET_MAX || glimdd_skey_arity(key) > glimdd_session.k + 1) return false;
    glimdd_set_t a;
    glimdd_skey_set(key, &a);
    for (uint32_t i = 1; i < a.r; i++)
        if (a.a[i - 1] >= a.a[i]) return false;
    return a.a[a.r - 1] < glimdd_session.n && glimdd_set_skey(&a) == key;
}

/* Digits as a body holds them, x as make takes it: what make and build ask of their caller. */
static bool
parts_of_session(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig)
{
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) {
        for (uint64_t bits = x->w[i]; bits != 0; bits &= bits - 1) {
            if (!glimdd_session.x || i * 64 + ctz_uint64(bits) >= glimdd_session.n) return false;
        }
    }
    for (uint32_t j = 0; j < n; j++) {
        if (!key_of_session(key[j]) || dig[j] == 0 || dig[j] >= glimdd_session.q) return false;
        if (j > 0 && key[j - 1] >= key[j]) return false;
    }
    return true;
}
#endif

uint64_t
glimdd_body_build(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig,
                  const glimdd_sparse_t *const *inputs, uint32_t ninputs)
{
    assert(parts_of_session(x, n, key, dig));
    llmsset_t const body = glimdd_session.body;
    int created;

    /* Stage 1, the digits. X cells play no part, so digit lists share across X-parts. */
    uint32_t s = 0;
    uint64_t t = 0;
    for (uint32_t i = 0; i < ninputs; i++) {
        const glimdd_sparse_t *I = inputs[i];
        const uint32_t most = n < I->n ? n : I->n;
        uint32_t c = 0;
        while (c < most && I->key[I->n - 1 - c] == key[n - 1 - c] && I->dig[I->n - 1 - c] == dig[n - 1 - c]) c++;
        if (c > s) {
            s = c;
            t = I->cell[I->n - c];
        }
    }
    for (uint32_t e = n - s; e-- > 0;)
        t = glimdd_lookup(body, "body", key[e], (uint64_t)dig[e] << GLIMDD_INDEX_BITS | t, &created);

    /* Stage 2, the X cells. Only saves a probe: canonicity does not rest on the reuse. */
    for (uint32_t w = LIMDD_PAULI_WORDS; w-- > 0;) {
        const uint64_t mask = x->w[w];
        if (mask == 0) continue;
        uint64_t reuse = 0;
        for (uint32_t i = 0; i < ninputs && reuse == 0; i++) {
            const glimdd_sparse_t *I = inputs[i];
            if (I->x.w[w] == mask && I->xtail[w] == t) reuse = I->xcell[w];
        }
        t = reuse != 0 ? reuse
                       : glimdd_lookup(body, "body", mask, (GLIMDD_XFLAG | w) << GLIMDD_INDEX_BITS | t, &created);
    }
    return t;
}

typedef struct {
    uint64_t key;
    uint64_t dig;
} digit_entry_t;

static int
digit_entry_cmp(const void *a, const void *b)
{
    const uint64_t ka = ((const digit_entry_t *)a)->key, kb = ((const digit_entry_t *)b)->key;
    return ka < kb ? -1 : ka > kb ? 1 : 0;
}

void
glimdd_digits_sort(uint32_t n, uint64_t *key, glimdd_dig_t *dig)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    digit_entry_t *e = (digit_entry_t *)glimdd_scratch_alloc((size_t)n * sizeof(digit_entry_t));
    for (uint32_t i = 0; i < n; i++) {
        e[i].key = key[i];
        e[i].dig = dig[i];
    }
    qsort(e, n, sizeof(digit_entry_t), digit_entry_cmp);
    for (uint32_t i = 0; i < n; i++) {
        key[i] = e[i].key;
        dig[i] = (glimdd_dig_t)e[i].dig;
    }
    glimdd_scratch_close(f);
}

static uint64_t
sparse_make(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig)
{
    bool sorted = true;
    for (uint32_t j = 1; j < n && sorted; j++) sorted = key[j - 1] < key[j];
    if (sorted) return glimdd_body_build(x, n, key, dig, NULL, 0);

    const glimdd_frame_t f = glimdd_scratch_open();
    uint64_t *k = (uint64_t *)glimdd_scratch_alloc((size_t)n * sizeof(uint64_t));
    glimdd_dig_t *d = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)n * sizeof(glimdd_dig_t));
    memcpy(k, key, (size_t)n * sizeof(uint64_t));
    memcpy(d, dig, (size_t)n * sizeof(glimdd_dig_t));
    glimdd_digits_sort(n, k, d);
    const uint64_t body = glimdd_body_build(x, n, k, d, NULL, 0);
    glimdd_scratch_close(f);
    return body;
}

uint64_t
glimdd_body_make(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig)
{
    return glimdd_session.codec->make(x, n, key, dig);
}

/* --- Labels ------------------------------------------------------------------ */

#define SUMMARY_IDENTITY (UINT32_C(255) << 16)

uint32_t
glimdd_summary_of(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key)
{
    uint32_t top = 255;
    bool has_x = false;
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS && !has_x; i++) {
        if (x->w[i] != 0) {
            top = i * 64 + ctz_uint64(x->w[i]);
            has_x = true;
        }
    }
    bool has_low = false;
    for (uint32_t j = 0; j < n; j++) {
        const uint32_t first = glimdd_skey_top(key[j]);
        if (first < top) top = first;
        has_low = has_low || glimdd_skey_arity(key[j]) <= glimdd_session.k;
    }
    return glimdd_summary_pack(top, has_x, has_low, n);
}

/* The LIM table's lookup of a word0 and a weight, and the check of 2.3. */
static LIMDD_LIM
lim_lookup(uint64_t word0, EVBDD_WGT w)
{
    int created;
    const uint64_t l = glimdd_lookup(glimdd_session.lim, "LIM", word0, w, &created);
    if (l >= LIMDD_LIM_MAX) {
        fprintf(stderr, "sylvan: glimdd label %llu is no label: the LIM table holds at most 2^32\n",
                (unsigned long long)l);
        exit(1);
    }
    return l;
}

LIMDD_LIM
glimdd_lim_intern(uint64_t body, uint32_t summary, EVBDD_WGT w)
{
    assert(body <= GLIMDD_INDEX_MASK && summary < (UINT32_C(1) << 24));
    if (w == EVBDD_ZERO) return LIMDD_LIM_ZERO;
    return lim_lookup(body | (uint64_t)summary << GLIMDD_INDEX_BITS, w);
}

LIMDD_LIM
glimdd_lim_make(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig, EVBDD_WGT w)
{
    if (w == EVBDD_ZERO) return LIMDD_LIM_ZERO;
    const uint64_t body = glimdd_body_make(x, n, key, dig);
    return glimdd_lim_intern(body, glimdd_summary_of(x, n, key), w);
}

EVBDD_WGT
glimdd_lim_weight(LIMDD_LIM l)
{
    return lim_bucket(l)[1];
}

LIMDD_LIM
glimdd_lim_with_weight(LIMDD_LIM l, EVBDD_WGT w)
{
    if (w == EVBDD_ZERO) return LIMDD_LIM_ZERO;
    return lim_lookup(lim_bucket(l)[0], w);
}

LIMDD_LIM
glimdd_lim_scalar(EVBDD_WGT w)
{
    return glimdd_lim_intern(0, SUMMARY_IDENTITY, w);
}

uint64_t
glimdd_lim_body(LIMDD_LIM l)
{
    return lim_bucket(l)[0] & GLIMDD_INDEX_MASK;
}

void
glimdd_lim_summary(LIMDD_LIM l, uint32_t *top, bool *has_x, bool *has_low, uint32_t *nnz)
{
    const uint32_t s = (uint32_t)(lim_bucket(l)[0] >> GLIMDD_INDEX_BITS);
    *top = s >> 16;
    *has_x = ((s >> 15) & 1) != 0;
    *has_low = ((s >> 14) & 1) != 0;
    *nnz = s & GLIMDD_NNZ_SAT;
}

void
glimdd_lim_decode(LIMDD_LIM l, glimdd_sparse_t *D)
{
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
    const uint64_t body = glimdd_lim_body(l);
    if (nnz == GLIMDD_NNZ_SAT) nnz = glimdd_body_nnz(body);
    *D = glimdd_sparse_alloc(nnz);
    (void)glimdd_body_decode(body, nnz, D);
}

void
glimdd_lim_xmask(LIMDD_LIM l, glimdd_xmask_t *x)
{
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
    if (has_x) {
        glimdd_body_xmask(glimdd_lim_body(l), x);
    } else {
        memset(x, 0, sizeof(*x));
    }
}

/* --- Scalars ------------------------------------------------------------------ */

/* w_8^e exactly, in the (a + b sqrt2) + i (c + d sqrt2) of qisq2_lookup. */
static EVBDD_WGT
exact_w8_pow(uint32_t e)
{
    switch (e) {
    case 0: return EVBDD_ONE;
    case 1: return qisq2_lookup(0, 1, 1, 2, 0, 1, 1, 2);
    case 2: return qisq2_lookup(0, 1, 0, 1, 1, 1, 0, 1);
    case 3: return qisq2_lookup(0, 1, -1, 2, 0, 1, 1, 2);
    case 4: return EVBDD_MIN_ONE;
    case 5: return qisq2_lookup(0, 1, -1, 2, 0, 1, -1, 2);
    case 6: return qisq2_lookup(0, 1, 0, 1, -1, 1, 0, 1);
    default: return qisq2_lookup(0, 1, 1, 2, 0, 1, -1, 2);
    }
}

/* w_2q^j on complex weights: exp(pi i j / q), the quarter turns exact. */
static EVBDD_WGT
complex_w2q_pow(uint32_t j, uint32_t q)
{
    if (2 * (uint64_t)j % q == 0) {
        switch ((uint32_t)(2 * (uint64_t)j / q)) {
        case 0: return EVBDD_ONE;
        case 1: return complex_lookup(0.0, 1.0);
        case 2: return EVBDD_MIN_ONE;
        default: return complex_lookup(0.0, -1.0);
        }
    }
    const fl_t theta = flt_acos((fl_t)-1.0) * (fl_t)j / (fl_t)q;
    return complex_lookup(flt_cos(theta), flt_sin(theta));
}

/*
 * On complex weights a coarse tolerance can merge powers of w_2q, or merge one with 0, and they
 * need not be neighbours, as the weight table merges what falls in one cell of its grid. Then
 * phase(j) is no longer a function of j mod q that a phase digit can be read back from, so the run
 * stops, as lim.c does when i merges with 1 or -1. Exact weights merge nothing.
 */
static void
omega_check_distinct(const EVBDD_WGT *omega, size_t count)
{
    /* Sorted as digit entries are, the weight as the key and its power as the digit. */
    const glimdd_frame_t f = glimdd_scratch_open();
    digit_entry_t *e = (digit_entry_t *)glimdd_scratch_alloc(count * sizeof(digit_entry_t));
    for (size_t j = 0; j < count; j++) {
        if (omega[j] == EVBDD_ZERO) {
            fprintf(stderr, "sylvan: glimdd cannot tell w_%zu^%zu from 0: the weight table's tolerance merges them\n", count, j);
            exit(1);
        }
        e[j].key = omega[j];
        e[j].dig = j;
    }
    qsort(e, count, sizeof(digit_entry_t), digit_entry_cmp);
    for (size_t i = 1; i < count; i++) {
        if (e[i].key == e[i - 1].key) {
            fprintf(stderr, "sylvan: glimdd cannot tell w_%zu^%llu from w_%zu^%llu: the weight table's tolerance merges them\n", count,
                    (unsigned long long)e[i - 1].dig, count, (unsigned long long)e[i].dig);
            exit(1);
        }
    }
    glimdd_scratch_close(f);
}

/* The table of 2.5. It is kept through a collection by gc_remap_weights, and only there. */
static void
omega_init(uint32_t q)
{
    const size_t count = 2 * (size_t)q;
    EVBDD_WGT *omega = (EVBDD_WGT *)sylvan_alloc_padded(count * sizeof(EVBDD_WGT));
    if (omega == NULL) {
        fprintf(stderr, "sylvan: glimdd has no memory for the %zu powers of w_2q\n", count);
        exit(1);
    }
    for (uint32_t j = 0; j < count; j++) {
        if (glimdd_session.exact) {
            /* q divides 8. At q = 8 the odd powers, of w_16, are not in Q(zeta_8). */
            const uint32_t over8 = 4 * j;
            omega[j] = over8 % q == 0 ? exact_w8_pow(over8 / q) : EVBDD_ZERO;
        } else {
            omega[j] = complex_w2q_pow(j, q);
        }
    }
    if (!glimdd_session.exact) omega_check_distinct(omega, count);
    glimdd_session.omega2q = omega;
}

EVBDD_WGT
glimdd_omega2q_entry(uint32_t j)
{
    assert(j < 2 * (uint64_t)glimdd_session.q);
    return glimdd_session.omega2q[j];
}

EVBDD_WGT
glimdd_omega2q(uint32_t j)
{
    const EVBDD_WGT w = glimdd_omega2q_entry(j);
    assert(w != EVBDD_ZERO);
    return w;
}

EVBDD_WGT
glimdd_phase(uint32_t j)
{
    assert(j < glimdd_session.q);
    return glimdd_session.omega2q[2 * (uint64_t)j];
}

bool
glimdd_wgt_phase_digit(EVBDD_WGT w, uint32_t P, uint32_t *p)
{
    const uint32_t q = glimdd_session.q;
    assert(P == q || P == 2 * (uint64_t)q);
    if (w == EVBDD_ZERO) return false;
    const uint32_t over = 2 * q / P;
    if (glimdd_session.exact) {
        /* q divides 8, so a few entries. An absent power is EVBDD_ZERO, which w is not. */
        for (uint32_t j = 0; j < P; j++) {
            if (glimdd_session.omega2q[j * over] == w) {
                *p = j;
                return true;
            }
        }
        return false;
    }
    const complex_t c = weight_as_complex(w);
    const double tol = limdd_lim_float_tol();
    if (fabs(hypot((double)c.r, (double)c.i) - 1.0) > tol) return false;
    const double t = atan2((double)c.i, (double)c.r) * (double)P / GLIMDD_TAU;
    const double j = floor(t + 0.5);
    /* The rounding of the argument is in radians, and a step of 2 pi / P can be much shorter. */
    if (fabs(t - j) > tol * fmax(1.0, (double)P / GLIMDD_TAU)) return false;
    const int64_t r = (int64_t)j % (int64_t)P;
    *p = (uint32_t)(r < 0 ? r + (int64_t)P : r);
    return true;
}

/*
 * Exact weights, the numbers (a + b sqrt2) + i (c + d sqrt2) with rational a, b, c, d. A double image of such a
 * number adds two doubles, so that where a and b have opposite signs it has lost its relative accuracy, and can
 * be nan past the doubles' range. The order of the note is therefore worked out on the numbers themselves. They
 * are read where the table keeps them, which is never written once stored; the rationals below live on no
 * table and are cleared on the way out.
 */
static inline const qisq2_t *
exact_value(EVBDD_WGT w)
{
    return (const qisq2_t *)wgt_store_get(wgt_storage, w);
}

/* The sign of u + v sqrt2. As sqrt2 is irrational u^2 = 2 v^2 only at u = v = 0, so that the squares decide opposite signs. */
static int
qsqrt2_sign(mpq_srcptr u, mpq_srcptr v)
{
    const int su = mpq_sgn(u), sv = mpq_sgn(v);
    if (su == 0 || sv == 0 || su == sv) return su != 0 ? su : sv;
    mpq_t uu, vv;
    mpq_init(uu);
    mpq_init(vv);
    mpq_mul(uu, u, u);
    mpq_mul(vv, v, v);
    mpq_add(vv, vv, vv);
    const int first_larger = mpq_cmp(uu, vv);
    mpq_clear(uu);
    mpq_clear(vv);
    return first_larger > 0 ? su : sv;
}

/* r += x y, or r -= x y; t is the caller's room. */
static inline void
q_addmul(mpq_ptr r, mpq_srcptr x, mpq_srcptr y, bool minus, mpq_ptr t)
{
    mpq_mul(t, x, y);
    if (minus) mpq_sub(r, r, t);
    else mpq_add(r, r, t);
}

/* u + v sqrt2 +=, or -=, |z|^2 = (a^2 + 2 b^2 + c^2 + 2 d^2) + 2 (a b + c d) sqrt2. */
static void
modulus2_addto(mpq_ptr u, mpq_ptr v, const qisq2_t *z, bool minus, mpq_ptr t)
{
    q_addmul(u, z->a, z->a, minus, t);
    q_addmul(u, z->b, z->b, minus, t);
    q_addmul(u, z->b, z->b, minus, t);
    q_addmul(u, z->c, z->c, minus, t);
    q_addmul(u, z->d, z->d, minus, t);
    q_addmul(u, z->d, z->d, minus, t);
    q_addmul(v, z->a, z->b, minus, t);
    q_addmul(v, z->a, z->b, minus, t);
    q_addmul(v, z->c, z->d, minus, t);
    q_addmul(v, z->c, z->d, minus, t);
}

/* The half of the circle arg z lies in, of a z that is not 0: 0 for [0, pi), 1 for [pi, 2 pi). */
static int
exact_half(const qisq2_t *z)
{
    const int im = qsqrt2_sign(z->c, z->d);
    if (im != 0) return im > 0 ? 0 : 1;
    return qsqrt2_sign(z->a, z->b) > 0 ? 0 : 1;
}

/* arg x against arg y in [0, 2 pi], of two numbers that are not 0: negative, 0 or positive. */
static int
exact_arg_cmp(const qisq2_t *x, const qisq2_t *y)
{
    const int hx = exact_half(x), hy = exact_half(y);
    if (hx != hy) return hx < hy ? -1 : 1;
    /*
     * In one half, arg x < arg y iff re x im y - im x re y > 0. That is u + v sqrt2, with
     *   u = ax cy + 2 bx dy - cx ay - 2 dx by,    v = ax dy + bx cy - cx by - dx ay.
     */
    mpq_t u, v, t;
    mpq_init(u);
    mpq_init(v);
    mpq_init(t);
    q_addmul(u, x->a, y->c, false, t);
    q_addmul(u, x->b, y->d, false, t);
    q_addmul(u, x->b, y->d, false, t);
    q_addmul(u, x->c, y->a, true, t);
    q_addmul(u, x->d, y->b, true, t);
    q_addmul(u, x->d, y->b, true, t);
    q_addmul(v, x->a, y->d, false, t);
    q_addmul(v, x->b, y->c, false, t);
    q_addmul(v, x->c, y->b, true, t);
    q_addmul(v, x->d, y->a, true, t);
    const int cross = qsqrt2_sign(u, v);
    mpq_clear(u);
    mpq_clear(v);
    mpq_clear(t);
    return -cross;
}

/* def:order on two different exact weights: by the modulus, then by the argument. Equal weights have equal indices. */
static int
exact_cmp(EVBDD_WGT a, EVBDD_WGT b)
{
    const qisq2_t *x = exact_value(a), *y = exact_value(b);
    mpq_t u, v, t;
    mpq_init(u);
    mpq_init(v);
    mpq_init(t);
    modulus2_addto(u, v, x, false, t);
    modulus2_addto(u, v, y, true, t);
    const int modulus = qsqrt2_sign(u, v);
    mpq_clear(u);
    mpq_clear(v);
    mpq_clear(t);
    return modulus != 0 ? modulus : exact_arg_cmp(x, y);
}

/* arg c in [0, 2 pi]; one within band of 2 pi counts as 0, and 2 pi itself stays with no band. */
static double
arg02(complex_t c, double band)
{
    double t = atan2((double)c.i, (double)c.r);
    if (t < 0.0) t += GLIMDD_TAU;
    return t > GLIMDD_TAU - band ? 0.0 : t;
}

int
glimdd_wgt_cmp(EVBDD_WGT a, EVBDD_WGT b)
{
    if (a == b) return 0;
    if (glimdd_session.exact) return exact_cmp(a, b);
    const complex_t ca = weight_as_complex(a), cb = weight_as_complex(b);
    const double ma = hypot((double)ca.r, (double)ca.i), mb = hypot((double)cb.r, (double)cb.i);
    const double larger = fmax(ma, mb);
    const double band = fmax(limdd_lim_float_tol() * larger, limdd_lim_float_tol_abs());
    if (fabs(ma - mb) > band) return ma < mb ? -1 : 1;
    /* The same band, as a distance along the circle of the larger modulus. */
    const double aband = larger > 0.0 ? band / larger : 0.0;
    const double aa = arg02(ca, aband), ab = arg02(cb, aband);
    if (fabs(aa - ab) > aband) return aa < ab ? -1 : 1;
    return 0;
}

uint32_t
glimdd_wgt_best_exponent(EVBDD_WGT lambda, uint32_t p0, uint32_t step)
{
    const uint32_t q2 = 2 * glimdd_session.q;
    assert(step >= 1 && step <= q2 && q2 % step == 0 && p0 < q2);
    const uint32_t count = q2 / step;
    if (glimdd_session.exact) {
        /*
         * Every candidate, as an image says nothing of where the least one lies, and q divides 8, so that they
         * are few. One modulus, so the arguments decide. They start at j0 - 1 of a zero argument, as below,
         * so that lambda = 0, where all tie, has the same answer on both kinds of weight.
         */
        uint32_t best = 0;
        EVBDD_WGT least = EVBDD_ZERO;
        for (uint32_t i = 0; i < count; i++) {
            const uint32_t e = (p0 + step * ((i + count - 1) % count)) % q2;
            const EVBDD_WGT mu = wgt_mul(lambda, glimdd_omega2q(e));
            if (i == 0 || (mu != least && exact_arg_cmp(exact_value(mu), exact_value(least)) < 0)) {
                best = e;
                least = mu;
            }
        }
        return best;
    }
    const double unit = GLIMDD_TAU * (double)step / (double)q2;
    /* One step up or down may be the one, as the floor is of an image. */
    const complex_t c = weight_as_complex(wgt_mul(lambda, glimdd_omega2q(p0)));
    const uint32_t m = (uint32_t)floor(arg02(c, 0.0) / unit) % count;
    const uint32_t j0 = (count - m) % count;
    const uint32_t cand[3] = { (j0 + count - 1) % count, j0, (j0 + 1) % count };
    uint32_t best = 0;
    EVBDD_WGT least = EVBDD_ZERO;
    for (uint32_t i = 0; i < 3; i++) {
        const uint32_t e = (p0 + step * cand[i]) % q2;
        const EVBDD_WGT mu = wgt_mul(lambda, glimdd_omega2q(e));
        if (i == 0 || glimdd_wgt_cmp(mu, least) < 0) {
            best = e;
            least = mu;
        }
    }
    return best;
}

/* --- The label algebra: digit lists in scratch -------------------------------- */

static uint64_t *
keys_alloc(size_t count)
{
    return (uint64_t *)glimdd_scratch_alloc(count * sizeof(uint64_t));
}

static glimdd_dig_t *
digs_alloc(size_t count)
{
    return (glimdd_dig_t *)glimdd_scratch_alloc(count * sizeof(glimdd_dig_t));
}

/* The room Psi of n digits can take: a set of r qubits feeds at most 2^r sets, and r <= k + 1. */
static size_t
psi_room(uint32_t n)
{
    return (size_t)n << (glimdd_session.k + 1);
}

/* a[i] + b[i] as two lists in increasing skey, equal keys added mod q, zero sums dropped. Returns how many. */
static uint32_t
merge_add(uint32_t na, const uint64_t *ka, const glimdd_dig_t *da, uint32_t nb, const uint64_t *kb, const glimdd_dig_t *db,
          uint64_t *key, glimdd_dig_t *dig)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    uint32_t i = 0, j = 0, n = 0;
    while (i < na || j < nb) {
        uint64_t k;
        uint32_t v;
        if (j == nb || (i < na && ka[i] < kb[j])) {
            k = ka[i];
            v = da[i++];
        } else if (i == na || kb[j] < ka[i]) {
            k = kb[j];
            v = db[j++];
        } else {
            k = ka[i];
            v = zn_add(Z, da[i++], db[j++]);
        }
        if (v != 0) {
            key[n] = k;
            dig[n] = (glimdd_dig_t)v;
            n++;
        }
    }
    return n;
}

/* The digits -d. */
static void
digits_negate(uint32_t n, const glimdd_dig_t *d, glimdd_dig_t *out)
{
    for (uint32_t i = 0; i < n; i++) out[i] = (glimdd_dig_t)zn_neg(&glimdd_session.Z, d[i]);
}

/*
 * Psi and Phi of the note's lem:conj (conjugating D(d) by X^r gives w_q^Phi D(Psi)), entry by entry. The
 * digit v on a set a is added, times (-1)^|b|, to the set (a minus r) plus b for every subset b of a and
 * r, and to Phi where that set is empty. The
 * result has room for psi_room(n) entries and comes out in increasing skey, equal keys added and zero
 * sums dropped. Returns how many, and Phi in *phi.
 */
static uint32_t
psi_phi(uint32_t n, const uint64_t *key, const glimdd_dig_t *dig, const glimdd_xmask_t *r, uint64_t *okey, glimdd_dig_t *odig,
        uint32_t *phi)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    uint32_t count = 0, f = 0;
    for (uint32_t e = 0; e < n; e++) {
        glimdd_set_t a;
        glimdd_skey_set(key[e], &a);
        uint32_t inter = 0;
        for (uint32_t i = 0; i < a.r; i++)
            if (glimdd_xmask_has(r, a.a[i])) inter |= UINT32_C(1) << i;
        const uint32_t v = dig[e];
        for (uint32_t b = inter;; b = (b - 1) & inter) {
            glimdd_set_t c;
            uint32_t arity = 0;
            for (uint32_t i = 0; i < a.r; i++)
                if (((inter >> i) & 1) == 0 || ((b >> i) & 1) != 0) c.a[arity++] = a.a[i];
            c.r = (uint8_t)arity;
            if (arity == 0) {
                f = zn_add(Z, f, v);
            } else {
                okey[count] = glimdd_set_skey(&c);
                odig[count] = (glimdd_dig_t)((popcnt_uint64(b) & 1) != 0 ? zn_neg(Z, v) : v);
                count++;
            }
            if (b == 0) break;
        }
    }
    glimdd_digits_sort(count, okey, odig);

    uint32_t out = 0;
    for (uint32_t i = 0; i < count;) {
        const uint64_t k = okey[i];
        uint32_t sum = odig[i++];
        while (i < count && okey[i] == k) sum = zn_add(Z, sum, odig[i++]);
        if (sum != 0) {
            okey[out] = k;
            odig[out] = (glimdd_dig_t)sum;
            out++;
        }
    }
    *phi = f;
    return out;
}

static inline EVBDD_WGT
times_phase(EVBDD_WGT w, uint32_t phi)
{
    return phi != 0 ? wgt_mul(w, glimdd_phase(phi)) : w;
}

/* The label w D(d) X^x of a routine that holds its digits in increasing skey: a build, then one LIM lookup. */
static LIMDD_LIM
label_of(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig, const glimdd_sparse_t *const *inputs,
         uint32_t ninputs, EVBDD_WGT w)
{
    if (w == EVBDD_ZERO) return LIMDD_LIM_ZERO;
    const uint64_t body = glimdd_body_build(x, n, key, dig, inputs, ninputs);
    return glimdd_lim_intern(body, glimdd_summary_of(x, n, key), w);
}

/* --- The label algebra: the group law, on decoded forms ------------------------- */

static LIMDD_LIM
sparse_mul(LIMDD_LIM a, LIMDD_LIM b)
{
    if (a == LIMDD_LIM_ZERO || b == LIMDD_LIM_ZERO) return LIMDD_LIM_ZERO;
    const EVBDD_WGT w = wgt_mul(glimdd_lim_weight(a), glimdd_lim_weight(b));
    /* An identity body: a scalar on the left has x = 0, so that nothing conjugates either way. */
    if (glimdd_lim_body(a) == 0) return glimdd_lim_with_weight(b, w);
    if (glimdd_lim_body(b) == 0) return glimdd_lim_with_weight(a, w);

    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_sparse_t Da, Db;
    glimdd_lim_decode(a, &Da);
    glimdd_lim_decode(b, &Db);

    uint32_t phi = 0, nb = Db.n;
    const uint64_t *kb = Db.key;
    const glimdd_dig_t *db = Db.dig;
    if (!glimdd_xmask_is_zero(&Da.x)) {
        uint64_t *pk = keys_alloc(psi_room(Db.n));
        glimdd_dig_t *pd = digs_alloc(psi_room(Db.n));
        nb = psi_phi(Db.n, Db.key, Db.dig, &Da.x, pk, pd, &phi);
        kb = pk;
        db = pd;
    }
    uint64_t *key = keys_alloc((size_t)Da.n + nb);
    glimdd_dig_t *dig = digs_alloc((size_t)Da.n + nb);
    const uint32_t n = merge_add(Da.n, Da.key, Da.dig, nb, kb, db, key, dig);

    const glimdd_xmask_t x = glimdd_xmask_xor(&Da.x, &Db.x);
    const glimdd_sparse_t *const inputs[2] = { &Da, &Db };
    const LIMDD_LIM r = label_of(&x, n, key, dig, inputs, 2, times_phase(w, phi));
    glimdd_scratch_close(f);
    return r;
}

static LIMDD_LIM
sparse_inv(LIMDD_LIM a)
{
    /* At once, before any division. */
    if (a == LIMDD_LIM_ZERO) return LIMDD_LIM_ZERO;
    const EVBDD_WGT w = wgt_div(EVBDD_ONE, glimdd_lim_weight(a));

    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_sparse_t D;
    glimdd_lim_decode(a, &D);
    glimdd_dig_t *neg = digs_alloc(D.n);
    digits_negate(D.n, D.dig, neg);

    uint32_t phi = 0, n = D.n;
    const uint64_t *key = D.key;
    const glimdd_dig_t *dig = neg;
    if (!glimdd_xmask_is_zero(&D.x)) {
        uint64_t *pk = keys_alloc(psi_room(D.n));
        glimdd_dig_t *pd = digs_alloc(psi_room(D.n));
        n = psi_phi(D.n, D.key, neg, &D.x, pk, pd, &phi);
        key = pk;
        dig = pd;
    }
    const glimdd_sparse_t *const inputs[1] = { &D };
    const LIMDD_LIM r = label_of(&D.x, n, key, dig, inputs, 1, times_phase(w, phi));
    glimdd_scratch_close(f);
    return r;
}

static LIMDD_LIM
sparse_ldiv(LIMDD_LIM a, LIMDD_LIM b)
{
    assert(a != LIMDD_LIM_ZERO);
    if (b == LIMDD_LIM_ZERO) return LIMDD_LIM_ZERO;
    /* One division, of the scalars as they are: 1 / la is never interned, for the float's sake. */
    const EVBDD_WGT w = wgt_div(glimdd_lim_weight(b), glimdd_lim_weight(a));

    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_sparse_t Da, Db;
    glimdd_lim_decode(a, &Da);
    glimdd_lim_decode(b, &Db);

    /* d_b - d_a. */
    glimdd_dig_t *neg = digs_alloc(Da.n);
    digits_negate(Da.n, Da.dig, neg);
    uint64_t *key = keys_alloc((size_t)Da.n + Db.n);
    glimdd_dig_t *dig = digs_alloc((size_t)Da.n + Db.n);
    uint32_t n = merge_add(Db.n, Db.key, Db.dig, Da.n, Da.key, neg, key, dig);

    uint32_t phi = 0;
    if (!glimdd_xmask_is_zero(&Da.x)) {
        uint64_t *pk = keys_alloc(psi_room(n));
        glimdd_dig_t *pd = digs_alloc(psi_room(n));
        n = psi_phi(n, key, dig, &Da.x, pk, pd, &phi);
        key = pk;
        dig = pd;
    }
    const glimdd_xmask_t x = glimdd_xmask_xor(&Da.x, &Db.x);
    const glimdd_sparse_t *const inputs[2] = { &Da, &Db };
    const LIMDD_LIM r = label_of(&x, n, key, dig, inputs, 2, times_phase(w, phi));
    glimdd_scratch_close(f);
    return r;
}

static LIMDD_LIM
sparse_rdiv(LIMDD_LIM a, LIMDD_LIM b)
{
    assert(b != LIMDD_LIM_ZERO);
    if (a == LIMDD_LIM_ZERO) return LIMDD_LIM_ZERO;
    const EVBDD_WGT w = wgt_div(glimdd_lim_weight(a), glimdd_lim_weight(b));

    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_sparse_t Da, Db;
    glimdd_lim_decode(a, &Da);
    glimdd_lim_decode(b, &Db);
    const glimdd_xmask_t x = glimdd_xmask_xor(&Da.x, &Db.x);

    /* Psi(-d_b, x), with x = xa ^ xb, onto d_a. */
    glimdd_dig_t *neg = digs_alloc(Db.n);
    digits_negate(Db.n, Db.dig, neg);
    uint32_t phi = 0, nb = Db.n;
    const uint64_t *kb = Db.key;
    const glimdd_dig_t *db = neg;
    if (!glimdd_xmask_is_zero(&x)) {
        uint64_t *pk = keys_alloc(psi_room(Db.n));
        glimdd_dig_t *pd = digs_alloc(psi_room(Db.n));
        nb = psi_phi(Db.n, Db.key, neg, &x, pk, pd, &phi);
        kb = pk;
        db = pd;
    }
    uint64_t *key = keys_alloc((size_t)Da.n + nb);
    glimdd_dig_t *dig = digs_alloc((size_t)Da.n + nb);
    const uint32_t n = merge_add(Da.n, Da.key, Da.dig, nb, kb, db, key, dig);

    const glimdd_sparse_t *const inputs[2] = { &Da, &Db };
    const LIMDD_LIM r = label_of(&x, n, key, dig, inputs, 2, times_phase(w, phi));
    glimdd_scratch_close(f);
    return r;
}

/* --- The label algebra: what walks the cells ----------------------------------- */

/* The next entry of arity r of the digit list at *i, reading the cells it passes; false past its end. */
static inline bool
next_of_arity(uint64_t *i, uint32_t r, uint64_t *key, glimdd_dig_t *dig)
{
    while (*i != 0) {
        const glimdd_cell_t c = glimdd_cell_read(*i);
        *i = glimdd_cell_tail(c);
        if (glimdd_skey_arity(glimdd_cell_key(c)) == r) {
            *key = glimdd_cell_key(c);
            *dig = glimdd_cell_digit(c);
            return true;
        }
    }
    return false;
}

static int
sparse_cmp(LIMDD_LIM a, LIMDD_LIM b)
{
    if (a == b) return 0;
    if (a == LIMDD_LIM_ZERO) return -1;
    if (b == LIMDD_LIM_ZERO) return 1;

    uint64_t ia = glimdd_lim_body(a), ib = glimdd_lim_body(b);
    if (ia != ib) {
        uint32_t top, nnz;
        bool xa, xb, low;
        glimdd_lim_summary(a, &top, &xa, &low, &nnz);
        glimdd_lim_summary(b, &top, &xb, &low, &nnz);

        /* The X-parts, from the X cells, before any digit. Only one has any: it is the larger, unread. */
        if (xa != xb) return xa ? 1 : -1;
        if (xa) {
            for (;;) {
                glimdd_cell_t ca = { 0, 0 }, cb = { 0, 0 };
                bool ax = false, bx = false;
                if (ia != 0) {
                    ca = glimdd_cell_read(ia);
                    ax = glimdd_cell_is_x(ca);
                }
                if (ib != 0) {
                    cb = glimdd_cell_read(ib);
                    bx = glimdd_cell_is_x(cb);
                }
                if (!ax && !bx) break;
                /* A word with a cell on one side decides for that side: its lowest bit is the lowest
                 * qubit in which they differ. */
                if (ax != bx) return ax ? 1 : -1;
                const uint32_t wa = glimdd_cell_xword(ca), wb = glimdd_cell_xword(cb);
                if (wa != wb) return wa < wb ? 1 : -1;
                const uint64_t ma = glimdd_cell_mask(ca), mb = glimdd_cell_mask(cb), diff = ma ^ mb;
                if (diff != 0) return (ma & diff & -diff) != 0 ? 1 : -1;
                ia = glimdd_cell_tail(ca);
                ib = glimdd_cell_tail(cb);
                if (wa == LIMDD_PAULI_WORDS - 1) break;
            }
        }

        /* Equal X-parts, so two digit heads, and two different ones, as equal heads would be one body. One
         * pass per arity, each of them lexicographic in both lists, up to the first difference: on two
         * canonical high labels the first pass has it. */
        for (uint32_t r = glimdd_session.k + 1; r >= 1; r--) {
            uint64_t pa = ia, pb = ib;
            for (;;) {
                uint64_t ka = 0, kb = 0;
                glimdd_dig_t da = 0, db = 0;
                const bool ha = next_of_arity(&pa, r, &ka, &da), hb = next_of_arity(&pb, r, &kb, &db);
                if (!ha && !hb) break;
                /* The smaller key's holder has a nonzero digit where the other has 0. */
                if (!hb || (ha && ka < kb)) return 1;
                if (!ha || kb < ka) return -1;
                if (da != db) return da < db ? -1 : 1;
            }
        }
    }
    return glimdd_wgt_cmp(glimdd_lim_weight(a), glimdd_lim_weight(b));
}

/* X cells of x on the tail t, from the highest nonzero word down: a lookup per nonzero word. */
static uint64_t
xcells_cons(const glimdd_xmask_t *x, uint64_t t)
{
    int created;
    for (uint32_t w = LIMDD_PAULI_WORDS; w-- > 0;) {
        if (x->w[w] != 0) t = glimdd_lookup(glimdd_session.body, "body", x->w[w], (GLIMDD_XFLAG | w) << GLIMDD_INDEX_BITS | t, &created);
    }
    return t;
}

/* The least qubit of x and of the first digit, whose top qubit is given: 255 for none. */
static inline uint32_t
top_of(const glimdd_xmask_t *x, uint32_t digit_top)
{
    const uint32_t lead = glimdd_xmask_lead(x);
    return lead < digit_top ? lead : digit_top;
}

/*
 * k >= 1, and P, the digits with top qubit var, not empty: the rest of the list after the first digit
 * cell, already read, is read here, once each. lo's digit list is the tail after P as it stands. hi's
 * is gt's digits merge-added into it, down to the deepest set of gt, on its own X cells.
 */
static void
split_with_prefix(uint32_t var, const glimdd_xmask_t *x, uint64_t head, glimdd_cell_t first, uint32_t nnz, EVBDD_WGT w, LIMDD_LIM *lo,
                  LIMDD_LIM *hi)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    /* A saturated nnz sizes nothing, and has the list walked first. */
    const uint32_t cap = nnz == GLIMDD_NNZ_SAT ? glimdd_body_nnz(head) : nnz;
    uint64_t *key = keys_alloc(cap);
    glimdd_dig_t *dig = digs_alloc(cap);
    uint64_t *cell = keys_alloc(cap);
    uint32_t n = 0;
    uint64_t i = head;
    glimdd_cell_t c = first;
    for (;;) {
        key[n] = glimdd_cell_key(c);
        dig[n] = glimdd_cell_digit(c);
        cell[n] = i;
        n++;
        i = glimdd_cell_tail(c);
        if (i == 0) break;
        c = glimdd_cell_read(i);
    }
    uint32_t np = 0;
    while (np < n && glimdd_skey_top(key[np]) == var) np++;

    /* {var} gives gt's phase, and {var} u b gives gt's digit on b. */
    uint32_t phase = 0, ng = 0;
    uint64_t *gk = keys_alloc(np);
    glimdd_dig_t *gd = digs_alloc(np);
    for (uint32_t e = 0; e < np; e++) {
        glimdd_set_t a;
        glimdd_skey_set(key[e], &a);
        if (a.r == 1) {
            phase = dig[e];
            continue;
        }
        glimdd_set_t b;
        memset(&b, 0, sizeof(b));
        b.r = (uint8_t)(a.r - 1);
        for (uint32_t j = 1; j < a.r; j++) b.a[j - 1] = a.a[j];
        gk[ng] = glimdd_set_skey(&b);
        gd[ng] = dig[e];
        ng++;
    }

    /* The tail as a decoded form with no X-part, so that build shares its digits and no X cell. */
    glimdd_sparse_t T;
    memset(&T, 0, sizeof(T));
    T.n = n - np;
    T.key = key + np;
    T.dig = dig + np;
    T.cell = cell + np;
    const glimdd_sparse_t *const inputs[1] = { &T };

    const uint64_t lo_body = glimdd_body_build(x, T.n, T.key, T.dig, inputs, 1);
    const uint32_t lo_summary = glimdd_summary_of(x, T.n, T.key);
    uint64_t hi_body = lo_body;
    uint32_t hi_summary = lo_summary;
    if (ng != 0) {
        glimdd_digits_sort(ng, gk, gd);
        uint64_t *hk = keys_alloc((size_t)ng + T.n);
        glimdd_dig_t *hd = digs_alloc((size_t)ng + T.n);
        const uint32_t hn = merge_add(ng, gk, gd, T.n, T.key, T.dig, hk, hd);
        hi_body = glimdd_body_build(x, hn, hk, hd, inputs, 1);
        hi_summary = glimdd_summary_of(x, hn, hk);
    }
    *lo = glimdd_lim_intern(lo_body, lo_summary, w);
    *hi = glimdd_lim_intern(hi_body, hi_summary, times_phase(w, phase));
    glimdd_scratch_close(f);
}

static void
sparse_split(LIMDD_LIM l, uint32_t var, bool *flip, LIMDD_LIM *lo, LIMDD_LIM *hi)
{
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
    assert(top >= var);

    /* No entry at var. */
    if (top > var) {
        *flip = false;
        *lo = *hi = l;
        return;
    }
    const EVBDD_WGT w = glimdd_lim_weight(l);
    const uint32_t v = var / 64;

    /* The X cells, and the first digit cell, each read once. Only the cell of word v, the head, can hold var. */
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    uint64_t i = glimdd_lim_body(l), vtail = 0;
    glimdd_cell_t first = { 0, 0 };
    while (i != 0) {
        first = glimdd_cell_read(i);
        if (!glimdd_cell_is_x(first)) break;
        const uint32_t word = glimdd_cell_xword(first);
        x.w[word] = glimdd_cell_mask(first);
        if (word == v) vtail = glimdd_cell_tail(first);
        i = glimdd_cell_tail(first);
    }
    const uint32_t first_top = i != 0 ? glimdd_skey_top(glimdd_cell_key(first)) : 255;

    *flip = glimdd_xmask_has(&x, var);
    if (*flip) glimdd_xmask_flip(&x, var);
    const bool x_left = !glimdd_xmask_is_zero(&x);

    if (first_top != var) {
        /* P is empty, so var is in the X-part and gt = I. The digit list and the words above v stay, and
         * has_low and nnz with them. Word v of x' keeps its tail: a lookup, or if it is 0 that tail is
         * the head, which is the word boundary too. */
        assert(*flip);
        int created;
        const uint64_t body = x.w[v] != 0
            ? glimdd_lookup(glimdd_session.body, "body", x.w[v], (GLIMDD_XFLAG | v) << GLIMDD_INDEX_BITS | vtail, &created)
            : vtail;
        *lo = *hi = glimdd_lim_intern(body, glimdd_summary_pack(top_of(&x, first_top), x_left, has_low, nnz), w);
        return;
    }
    if (glimdd_session.k == 0) {
        /* g~ is a scalar: lo and hi share a body, which needs the X cells of x' on the tail. No digit is
         * of arity <= k, and nnz <= n never saturates. */
        assert(nnz < GLIMDD_NNZ_SAT);
        const uint64_t after = glimdd_cell_tail(first);
        const uint32_t next_top = after != 0 ? glimdd_skey_top(glimdd_cell_key(glimdd_cell_read(after))) : 255;
        const uint64_t body = xcells_cons(&x, after);
        const uint32_t summary = glimdd_summary_pack(top_of(&x, next_top), x_left, false, nnz - 1);
        *lo = glimdd_lim_intern(body, summary, w);
        *hi = glimdd_lim_intern(body, summary, wgt_mul(w, glimdd_phase(glimdd_cell_digit(first))));
        return;
    }
    split_with_prefix(var, &x, i, first, nnz, w, lo, hi);
}

static LIMDD_LIM
sparse_ctl(uint32_t var, LIMDD_LIM g)
{
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(g, &top, &has_x, &has_low, &nnz);
    assert(top > var);
    if (has_x) return 0;
    uint32_t phase;
    if (!glimdd_wgt_phase_digit(glimdd_lim_weight(g), glimdd_session.q, &phase)) return 0;

    const uint64_t head = glimdd_lim_body(g);
    const glimdd_frame_t f = glimdd_scratch_open();
    const size_t room = (size_t)(nnz == GLIMDD_NNZ_SAT ? glimdd_body_nnz(head) : nnz) + 1;
    uint64_t *key = keys_alloc(room);
    glimdd_dig_t *dig = digs_alloc(room);
    uint32_t n = 0;
    for (uint64_t i = head; i != 0;) {
        const glimdd_cell_t c = glimdd_cell_read(i);
        glimdd_set_t a;
        glimdd_skey_set(glimdd_cell_key(c), &a);
        if (a.r == glimdd_session.k + 1) {
            glimdd_scratch_close(f);
            return 0;
        }
        /* {var} u b: var is below every qubit of b. */
        for (uint32_t j = a.r; j > 0; j--) a.a[j] = a.a[j - 1];
        a.a[0] = (uint8_t)var;
        a.r++;
        key[n] = glimdd_set_skey(&a);
        dig[n] = glimdd_cell_digit(c);
        n++;
        i = glimdd_cell_tail(c);
    }
    if (phase != 0) {
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        a.r = 1;
        a.a[0] = (uint8_t)var;
        key[n] = glimdd_set_skey(&a);
        dig[n] = (glimdd_dig_t)phase;
        n++;
    }
    glimdd_digits_sort(n, key, dig);
    glimdd_xmask_t none;
    memset(&none, 0, sizeof(none));
    const LIMDD_LIM r = label_of(&none, n, key, dig, NULL, 0, EVBDD_ONE);
    glimdd_scratch_close(f);
    return r;
}

static uint32_t
sparse_apply_basis(LIMDD_LIM l, uint32_t level, uint64_t *bits)
{
#ifndef NDEBUG
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
    assert(top >= level);
#else
    (void)level;
#endif
    /* The X cells come first in the chain, and the digits read the bits as they came in: the masks
     * are only collected on the way, and XORed in last. */
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    uint64_t j = 0;
    for (uint64_t i = glimdd_lim_body(l); i != 0;) {
        const glimdd_cell_t c = glimdd_cell_read(i);
        if (glimdd_cell_is_x(c)) {
            x.w[glimdd_cell_xword(c)] = glimdd_cell_mask(c);
        } else {
            glimdd_set_t a;
            glimdd_skey_set(glimdd_cell_key(c), &a);
            bool inside = true;
            for (uint32_t e = 0; e < a.r && inside; e++) inside = ((bits[a.a[e] / 64] >> (a.a[e] % 64)) & 1) != 0;
            if (inside) j += glimdd_cell_digit(c);
        }
        i = glimdd_cell_tail(c);
    }
    for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++) bits[w] ^= x.w[w];
    return (uint32_t)(j % glimdd_session.q);
}

static LIMDD_LIM
sparse_drop_low(LIMDD_LIM l)
{
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
    if (!has_low) return l;

    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_sparse_t D;
    glimdd_lim_decode(l, &D);
    uint64_t *key = keys_alloc(D.n);
    glimdd_dig_t *dig = digs_alloc(D.n);
    uint32_t n = 0;
    for (uint32_t e = 0; e < D.n; e++) {
        if (glimdd_skey_arity(D.key[e]) == glimdd_session.k + 1) {
            key[n] = D.key[e];
            dig[n] = D.dig[e];
            n++;
        }
    }
    const glimdd_sparse_t *const inputs[1] = { &D };
    const LIMDD_LIM r = label_of(&D.x, n, key, dig, inputs, 1, glimdd_lim_weight(l));
    glimdd_scratch_close(f);
    return r;
}

/* --- The label algebra: through the session's codec ------------------------------ */

LIMDD_LIM
glimdd_lim_mul(LIMDD_LIM a, LIMDD_LIM b)
{
    return glimdd_session.codec->mul(a, b);
}

LIMDD_LIM
glimdd_lim_inverse(LIMDD_LIM a)
{
    return glimdd_session.codec->inv(a);
}

LIMDD_LIM
glimdd_lim_ldiv(LIMDD_LIM a, LIMDD_LIM b)
{
    return glimdd_session.codec->ldiv(a, b);
}

LIMDD_LIM
glimdd_lim_rdiv(LIMDD_LIM a, LIMDD_LIM b)
{
    return glimdd_session.codec->rdiv(a, b);
}

int
glimdd_lim_cmp(LIMDD_LIM a, LIMDD_LIM b)
{
    return glimdd_session.codec->cmp(a, b);
}

void
glimdd_lim_split(LIMDD_LIM l, uint32_t var, bool *flip, LIMDD_LIM *lo, LIMDD_LIM *hi)
{
    glimdd_session.codec->split(l, var, flip, lo, hi);
}

LIMDD_LIM
glimdd_lim_ctl_at(uint32_t var, LIMDD_LIM g)
{
    return glimdd_session.codec->ctl(var, g);
}

uint32_t
glimdd_lim_apply_basis(LIMDD_LIM l, uint32_t level, uint64_t *bits)
{
    return glimdd_session.codec->apply_basis(l, level, bits);
}

LIMDD_LIM
glimdd_lim_drop_low(LIMDD_LIM l)
{
    return glimdd_session.codec->drop_low(l);
}

LIMDD_LIM
glimdd_lim_flip_at(uint32_t var)
{
    assert(glimdd_session.x && var < glimdd_session.n);
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    glimdd_xmask_flip(&x, var);
    return glimdd_lim_make(&x, 0, NULL, NULL, EVBDD_ONE);
}

bool
glimdd_lim_is_high_shape(LIMDD_LIM l)
{
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
    return !has_low;
}

/* wgt_fprint, without what it has at its ends: on qisq2 a tab and a newline, which a label must not hold. */
static void
scalar_fprint(FILE *out, EVBDD_WGT w)
{
    char *text = NULL;
    size_t len = 0;
    FILE *mem = open_memstream(&text, &len);
    if (mem == NULL) {
        fprintf(stderr, "sylvan: glimdd cannot print a weight: no memory for its text\n");
        exit(1);
    }
    wgt_fprint(mem, w);
    fclose(mem);
    size_t from = 0;
    while (from < len && isspace((unsigned char)text[from])) from++;
    while (len > from && isspace((unsigned char)text[len - 1])) len--;
    fwrite(text + from, 1, len - from, out);
    free(text);
}

typedef struct {
    glimdd_set_t set;
    uint32_t digit;
} printed_digit_t;

/* The sets read as words: {0} before {0,2} before {0,2,3} before {0,3} before {1}. */
static int
printed_digit_cmp(const void *pa, const void *pb)
{
    const glimdd_set_t *a = &((const printed_digit_t *)pa)->set, *b = &((const printed_digit_t *)pb)->set;
    for (uint32_t i = 0; i < a->r && i < b->r; i++)
        if (a->a[i] != b->a[i]) return a->a[i] < b->a[i] ? -1 : 1;
    return a->r < b->r ? -1 : a->r > b->r ? 1 : 0;
}

void
glimdd_lim_fprint(FILE *out, LIMDD_LIM l)
{
    scalar_fprint(out, glimdd_lim_weight(l));
    fprintf(out, " *");

    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_sparse_t D;
    glimdd_lim_decode(l, &D);
    bool any = false;
    for (uint32_t j = 0; j < glimdd_session.n; j++) {
        if (glimdd_xmask_has(&D.x, j)) {
            fprintf(out, "%s%u", any ? "," : " X[", j);
            any = true;
        }
    }
    if (any) fprintf(out, "]");

    printed_digit_t *e = (printed_digit_t *)glimdd_scratch_alloc((size_t)D.n * sizeof(printed_digit_t));
    for (uint32_t i = 0; i < D.n; i++) {
        glimdd_skey_set(D.key[i], &e[i].set);
        e[i].digit = D.dig[i];
    }
    qsort(e, D.n, sizeof(printed_digit_t), printed_digit_cmp);
    for (uint32_t i = 0; i < D.n; i++) {
        fprintf(out, " R%u[", glimdd_session.q);
        for (uint32_t j = 0; j < e[i].set.r; j++) fprintf(out, "%s%u", j > 0 ? "," : "", e[i].set.a[j]);
        fprintf(out, "]^%u", e[i].digit);
    }
    if (!any && D.n == 0) fprintf(out, " I");
    glimdd_scratch_close(f);
}

/* --- The session ---------------------------------------------------------- */

static llmsset_t
table_create(const char *name, size_t size)
{
    llmsset_t table = llmsset_create(size, size);
    if (table == NULL) {
        fprintf(stderr, "sylvan: could not create the glimdd %s table of %zu buckets\n", name, size);
        exit(1);
    }
    return table;
}

void
glimdd_label_init(uint32_t q, bool x, const struct glimdd_body_ops *codec, size_t body_tablesize, size_t lim_tablesize,
                  size_t stab_tablesize)
{
    memset(&glimdd_session, 0, sizeof(glimdd_session));
    glimdd_session.codec = codec;
    glimdd_session.n = glimdd_sets_n();
    glimdd_session.k = glimdd_sets_k();
    glimdd_session.q = q;
    glimdd_session.x = x;
    glimdd_session.exact = sylvan_get_edge_weight_type() == WGT_QISQ2;
    zn_init(&glimdd_session.Z, q);

    glimdd_session.body = table_create("body", body_tablesize);
    glimdd_session.lim = table_create("LIM", lim_tablesize);
    glimdd_session.stab = table_create("stab", stab_tablesize);

    omega_init(q);

    /* By hand, as lim.c does: every label on body 0 holds the identity body's summary, so that
     * a computed identity reaches these buckets, and every zero scalar reaches this one. */
    const uint64_t word0 = (uint64_t)SUMMARY_IDENTITY << GLIMDD_INDEX_BITS;
    LIMDD_LIM_IDENTITY = lim_lookup(word0, EVBDD_ONE);
    LIMDD_LIM_ZERO = lim_lookup(word0, EVBDD_ZERO);
}

void
glimdd_label_quit(void)
{
    glimdd_scratch_quit();
    if (glimdd_session.omega2q != NULL) sylvan_free_padded(glimdd_session.omega2q);
    if (glimdd_session.stab != NULL) llmsset_free(glimdd_session.stab);
    if (glimdd_session.lim != NULL) llmsset_free(glimdd_session.lim);
    if (glimdd_session.body != NULL) llmsset_free(glimdd_session.body);
    memset(&glimdd_session, 0, sizeof(glimdd_session));
    LIMDD_LIM_IDENTITY = 0;
    LIMDD_LIM_ZERO = 0;
}

void
glimdd_set_dual_storage(bool on)
{
    glimdd_session.dual_storage = on;
}

/* --- Collection ------------------------------------------------------------ */

static void
sparse_mark(uint64_t i)
{
    llmsset_t const body = glimdd_session.body;
    while (i != 0 && llmsset_mark(body, i) == 1) i = mark_tail(body, i);
}

void
glimdd_body_mark(uint64_t i)
{
    glimdd_session.codec->mark(i);
}

void
glimdd_lim_mark(LIMDD_LIM l)
{
    if (l == 0) return;
    if (llmsset_mark(glimdd_session.lim, l) == 0) return;   /* seen */
    glimdd_body_mark(glimdd_lim_body(l));
}

size_t
glimdd_label_remap_weights(void)
{
    /* The table's zero before the new table makes its own: what an absent power holds now. */
    const EVBDD_WGT old_zero = EVBDD_ZERO;
    wgt_table_gc_init_new(init_wgt_table_entries);

    /* The omega table lives in no LIM bucket: its present powers move, and an absent one stays absent. */
    EVBDD_WGT *const omega = glimdd_session.omega2q;
    const size_t count = 2 * (size_t)glimdd_session.q;
    for (size_t j = 0; j < count; j++) omega[j] = omega[j] == old_zero ? EVBDD_ZERO : wgt_table_gc_keep(omega[j]);

    /* The weight of every marked label, IDENTITY's and ZERO's among them; 0 and 1 are reserved. */
    size_t kept = 0;
    const size_t size = llmsset_get_size(glimdd_session.lim);
    for (size_t i = 2; i < size; i++) {
        if (!llmsset_is_marked(glimdd_session.lim, i)) continue;
        uint64_t *const w = lim_weight_word(i);
        *w = (uint64_t)wgt_table_gc_keep((EVBDD_WGT)*w);
        kept++;
    }
    wgt_table_gc_delete_old();

    /* As init checks them (D45): the new table must still tell the powers apart. */
    if (!glimdd_session.exact) omega_check_distinct(omega, count);
    return kept;
}

/* --- Test readers ------------------------------------------------------------ */

void
glimdd_body_cell(uint64_t i, uint64_t *w0, uint64_t *w1)
{
    const glimdd_cell_t c = glimdd_cell_read(i);
    *w0 = c.w0;
    *w1 = c.w1;
}

static size_t
table_count(llmsset_t table)
{
    return (size_t)llmsset_count_marked(table) - 2;
}

void
glimdd_table_counts(size_t *body, size_t *lim, size_t *stab)
{
    *body = table_count(glimdd_session.body);
    *lim = table_count(glimdd_session.lim);
    *stab = table_count(glimdd_session.stab);
}

/* --- The codec ------------------------------------------------------------- */

const glimdd_body_ops_t glimdd_body_codecs[GLIMDD_BODY_CODECS] = {
    {
        .name        = "sparse",
        .make        = sparse_make,
        .decode      = sparse_decode,
        .xmask       = sparse_xmask,
        .mul         = sparse_mul,
        .inv         = sparse_inv,
        .ldiv        = sparse_ldiv,
        .rdiv        = sparse_rdiv,
        .split       = sparse_split,
        .ctl         = sparse_ctl,
        .drop_low    = sparse_drop_low,
        .cmp         = sparse_cmp,
        .apply_basis = sparse_apply_basis,
        .mark        = sparse_mark,
        .nnz         = sparse_nnz,
    },
};
