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
 * body's cells, the LIM buckets and the omega table. Its state is glimdd_session, written by
 * init and quit only, and what each worker has in its scratch frames. The label algebra comes
 * with step S6 of milestone M2.
 */

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_scratch.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

glimdd_session_t glimdd_session = { .body = NULL };

/* The sparse codec is the only one that knows cells: see glimdd_body_codecs at the end. */
static uint64_t sparse_make(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig);
static uint64_t sparse_decode(uint64_t i, uint32_t cap, glimdd_sparse_t *D);
static void     sparse_xmask(uint64_t i, glimdd_xmask_t *x);
static uint32_t sparse_nnz(uint64_t i);
static void     sparse_mark(uint64_t i);

/* --- The checked lookup ---------------------------------------------------- */

#ifndef NDEBUG
SYLVAN_TLS uint64_t glimdd_tls_lookups, glimdd_tls_reads;

void
glimdd_count_reset(void)
{
    glimdd_tls_lookups = 0;
    glimdd_tls_reads = 0;
}

uint64_t
glimdd_count_lookups(void)
{
    return glimdd_tls_lookups;
}

uint64_t
glimdd_count_reads(void)
{
    return glimdd_tls_reads;
}
#endif

/* The message of a full table, as lim.c's die, and the end of the run. */
static void
table_is_full(llmsset_t table, const char *name)
{
    fprintf(stderr, "sylvan: glimdd %s table is full (%llu of %llu buckets used)\n", name,
            (unsigned long long)llmsset_count_marked(table), (unsigned long long)llmsset_get_size(table));
    exit(1);
}

uint64_t
glimdd_lookup(llmsset_t table, const char *name, uint64_t a, uint64_t b, int *created)
{
#ifndef NDEBUG
    if (table == glimdd_session.body) glimdd_tls_lookups++;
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

static inline const uint64_t *
lim_bucket(LIMDD_LIM l)
{
    assert(l >= 2 && l < llmsset_get_size(glimdd_session.lim));
    return (const uint64_t *)llmsset_index_to_ptr(glimdd_session.lim, l);
}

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
    while (i != 0 && llmsset_mark(body, i) == 1) {
        const uint64_t *p = (const uint64_t *)llmsset_index_to_ptr(body, i);
        i = p[1] & GLIMDD_INDEX_MASK;
    }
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
        /* mul, inv, ldiv, rdiv, split, ctl, drop_low, cmp and apply_basis: step S6 */
        .mark        = sparse_mark,
        .nnz         = sparse_nnz,
    },
};
