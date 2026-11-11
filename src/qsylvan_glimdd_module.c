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
 * Interned stabiliser groups of the generalised LIMDD, as in qsylvan_glimdd_module.h: column maps,
 * the stab table's two kinds of cell, interning and loading, the least elements and membership, and
 * the collector's walk. Its only state is Debug's counters; the tables are glimdd_session's.
 */

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_scratch.h"

/* A root cell's word1 above the fibre head: (dual:1, level:8, t:8, root:1, 0:6) << 40. */
#define ROOT_DUAL        (UINT64_C(1) << 63)
#define ROOT_LEVEL_SHIFT 55
#define ROOT_T_SHIFT     47
#define ROOT_BIT         (UINT64_C(1) << 46)
#define ROOT_FIELD       UINT64_C(0xff)
#define ROOT_ZEROS       (UINT64_C(0x3f) << GLIMDD_INDEX_BITS)

/* The most rows of the first list: nL has 24 bits in a root cell's word0. */
#define STAB_MAX_ROWS (UINT32_C(1) << 24)

/* A stab cell's two words, read once. */
typedef struct {
    uint64_t w0, w1;
} stab_cell_t;

/* --- What the Debug build counts ----------------------------------------------- */

#ifndef NDEBUG
SYLVAN_TLS uint64_t glimdd_tls_stab_lookups, glimdd_tls_stab_reads;

void
glimdd_stab_count_reset(void)
{
    glimdd_tls_stab_lookups = 0;
    glimdd_tls_stab_reads = 0;
}

uint64_t
glimdd_stab_count_lookups(void)
{
    return glimdd_tls_stab_lookups;
}

uint64_t
glimdd_stab_count_reads(void)
{
    return glimdd_tls_stab_reads;
}
#endif

/*
 * The three ways to the stab table's words: the one read of a cell, counted, of an occupied bucket;
 * the collector's read, which comes before the cell is marked and is not counted (design 4.3); and
 * the one lookup, checked as every lookup is (design 4.1) and counted. All three name the stab table
 * themselves and take no table, so that none of them reads a body cell. Past them the compiler holds
 * that no routine of this file reaches a table by another way; a body cell is read through
 * glimdd_cell_read alone (D33), which the module test's exact counts of body reads check.
 */
static inline stab_cell_t
stab_read(uint64_t i)
{
    const llmsset_t stab = glimdd_session.stab;
    assert(i >= 2 && i < llmsset_get_size(stab));
    assert(llmsset_is_marked(stab, i));
#ifndef NDEBUG
    glimdd_tls_stab_reads++;
#endif
    const uint64_t *p = (const uint64_t *)llmsset_index_to_ptr(stab, i);
    const stab_cell_t c = { p[0], p[1] };
    return c;
}

static inline stab_cell_t
stab_walk_read(uint64_t i)
{
    const uint64_t *p = (const uint64_t *)llmsset_index_to_ptr(glimdd_session.stab, i);
    const stab_cell_t c = { p[0], p[1] };
    return c;
}

static inline uint64_t
stab_cons(uint64_t w0, uint64_t w1)
{
#ifndef NDEBUG
    glimdd_tls_stab_lookups++;
#endif
    int created;
    return glimdd_lookup(glimdd_session.stab, "stab", w0, w1, &created);
}

#pragma GCC poison llmsset_index_to_ptr llmsset_lookup glimdd_lookup

/* --- Root cells ------------------------------------------------------------------ */

static inline uint64_t
root_word1(bool dual, uint32_t level, uint32_t t, uint64_t fhead)
{
    assert(level <= ROOT_FIELD && t <= ROOT_FIELD && fhead <= GLIMDD_INDEX_MASK);
    return (dual ? ROOT_DUAL : 0) | (uint64_t)level << ROOT_LEVEL_SHIFT | (uint64_t)t << ROOT_T_SHIFT | ROOT_BIT |
           fhead;
}

/* nL, the rows of the first list. */
static inline uint32_t
root_nrows(stab_cell_t r)
{
    return (uint32_t)(r.w0 >> GLIMDD_INDEX_BITS);
}

static inline uint64_t
root_lhead(stab_cell_t r)
{
    return r.w0 & GLIMDD_INDEX_MASK;
}

static inline uint64_t
root_fhead(stab_cell_t r)
{
    return r.w1 & GLIMDD_INDEX_MASK;
}

static inline uint32_t
root_level(stab_cell_t r)
{
    return (uint32_t)((r.w1 >> ROOT_LEVEL_SHIFT) & ROOT_FIELD);
}

/* t, the fibres. */
static inline uint32_t
root_t(stab_cell_t r)
{
    return (uint32_t)((r.w1 >> ROOT_T_SHIFT) & ROOT_FIELD);
}

static inline bool
root_dual(stab_cell_t r)
{
    return (r.w1 & ROOT_DUAL) != 0;
}

/* The root cell of a handle other than 0 and 1, read once; a Debug build asserts its kind (design 3.2). */
static inline stab_cell_t
root_read(uint64_t h)
{
    assert(h > GLIMDD_STAB_TRIVIAL);
    const stab_cell_t r = stab_read(h);
    assert((r.w1 & ROOT_BIT) != 0 && (r.w1 & ROOT_ZEROS) == 0);
    return r;
}

/* --- Column maps --------------------------------------------------------------- */

uint32_t
glimdd_cmap_ncols(const glimdd_cmap_t *map, uint32_t level)
{
    return (map == GLIMDD_CMAP_FULL ? glimdd_level_M(level) : map->n) + 1;
}

uint32_t
glimdd_cmap_col(const glimdd_cmap_t *map, uint32_t level, uint64_t skey)
{
    const uint32_t kind = glimdd_skey_kind(skey);
    if (kind < 1 || kind > GLIMDD_SET_MAX) return GLIMDD_NOPIV;
    if (map == GLIMDD_CMAP_FULL) {
        glimdd_set_t a;
        glimdd_skey_set(skey, &a);
        if (a.r > glimdd_sets_k() + 1 || a.a[0] < level || a.a[a.r - 1] >= glimdd_sets_n()) return GLIMDD_NOPIV;
        return glimdd_set_col(level, &a);
    }
    const uint64_t okey = glimdd_skey_to_okey(skey);
    uint32_t lo = 0, hi = map->n;
    while (lo < hi) {
        const uint32_t mid = lo + (hi - lo) / 2;
        if (map->okey[mid] < okey) lo = mid + 1;
        else hi = mid;
    }
    return lo < map->n && map->okey[lo] == okey ? lo : GLIMDD_NOPIV;
}

uint64_t
glimdd_cmap_skey(const glimdd_cmap_t *map, uint32_t level, uint32_t c)
{
    if (map == GLIMDD_CMAP_FULL) {
        assert(c < glimdd_level_M(level));
        glimdd_set_t a;
        glimdd_col_set(level, c, &a);
        return glimdd_set_skey(&a);
    }
    assert(c < map->n);
    return glimdd_okey_to_skey(map->okey[c]);
}

static int
okey_cmp(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return x < y ? -1 : x > y;
}

uint32_t
glimdd_cmap_sort(uint32_t n, uint64_t *okey)
{
    if (n == 0) return 0;
    qsort(okey, n, sizeof(uint64_t), okey_cmp);
    uint32_t m = 1;
    for (uint32_t i = 1; i < n; i++)
        if (okey[i] != okey[m - 1]) okey[m++] = okey[i];
    return m;
}

#ifndef NDEBUG
/* Whether a map is one: okeys strictly ascending, of sets of at most k + 1 session qubits inside Q_level. */
static bool
map_ok(const glimdd_cmap_t *map, uint32_t level)
{
    if (level > glimdd_sets_n()) return false;
    if (map == GLIMDD_CMAP_FULL) return true;
    for (uint32_t i = 0; i < map->n; i++) {
        if (i > 0 && map->okey[i] <= map->okey[i - 1]) return false;
        const uint32_t kind = (uint32_t)(map->okey[i] >> 56);
        if (kind < 1 || kind > GLIMDD_SET_MAX) return false;
        glimdd_set_t a;
        glimdd_okey_set(map->okey[i], &a);
        if (a.r > glimdd_sets_k() + 1 || a.a[0] < level || a.a[a.r - 1] >= glimdd_sets_n()) return false;
    }
    return true;
}
#endif

/* The stops of what a caller got wrong and Release cannot leave to an assert, as memory or a handle would suffer. */
static void
outside_map(uint32_t level)
{
    fprintf(stderr, "sylvan: glimdd: a stored row has a digit outside the column map at level %u\n", level);
    exit(1);
}

static void
too_small(uint32_t cap, uint32_t rows)
{
    fprintf(stderr, "sylvan: glimdd: a matrix of %u rows cannot take the %u rows of a stabiliser\n", cap, rows);
    exit(1);
}

static void
too_many_rows(uint32_t rows)
{
    fprintf(stderr, "sylvan: glimdd: a stabiliser of %u rows; a root cell holds fewer than 2^24\n", rows);
    exit(1);
}

static void
x_outside(uint32_t level)
{
    fprintf(stderr, "sylvan: glimdd: a stored row has an X bit outside the qubits of level %u\n", level);
    exit(1);
}

static void
relevel_dual(void)
{
    fprintf(stderr, "sylvan: glimdd: relevel of a dual stabiliser handle, whose E depends on the columns of its level\n");
    exit(1);
}

static void
level_past(uint32_t level)
{
    fprintf(stderr, "sylvan: glimdd: level %u in a session of %u qubits\n", level, glimdd_session.n);
    exit(1);
}

static void
relevel_to_dual(uint32_t level)
{
    fprintf(stderr, "sylvan: glimdd: relevel of a primal stabiliser handle to level %u, where dual storage keeps its group as E\n",
            level);
    exit(1);
}

static void
map_outside_level(uint32_t level)
{
    fprintf(stderr, "sylvan: glimdd: a column map at level %u holds a set that has no column at that level\n", level);
    exit(1);
}

/* --- Rows and row words ---------------------------------------------------------- */

/* The row word of a row on the map's columns: its digits as a body with no X cell (2.2), and its phase c. */
static uint64_t
row_word(uint32_t level, const glimdd_cmap_t *map, const glimdd_dig_t *row, uint32_t ncols)
{
    const uint32_t nd = ncols - 1;
    uint32_t n = 0;
    for (uint32_t j = 0; j < nd; j++) n += row[j] != 0;
    const glimdd_frame_t f = glimdd_scratch_open();
    uint64_t *key = (uint64_t *)glimdd_scratch_alloc((size_t)n * sizeof(uint64_t));
    glimdd_dig_t *dig = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)n * sizeof(glimdd_dig_t));
    n = 0;
    for (uint32_t j = 0; j < nd; j++) {
        if (row[j] == 0) continue;
        key[n] = glimdd_cmap_skey(map, level, j);
        dig[n] = row[j];
        n++;
    }
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    const uint64_t body = glimdd_body_make(&x, n, key, dig);
    glimdd_scratch_close(f);
    return glimdd_rowword(row[nd], body);
}

/*
 * The row of a row word on the map's columns, into row, which it clears first; returns its pivot
 * column. A read per digit cell, through the accessors of label.h.
 */
static uint32_t
word_row(uint32_t level, const glimdd_cmap_t *map, uint64_t word, glimdd_dig_t *row, uint32_t ncols)
{
    const uint32_t nd = ncols - 1;
    memset(row, 0, (size_t)ncols * sizeof(glimdd_dig_t));
    assert(glimdd_rowword_phase(word) < glimdd_session.q);
    row[nd] = (glimdd_dig_t)glimdd_rowword_phase(word);
    uint32_t piv = row[nd] != 0 ? nd : GLIMDD_NOPIV;
    for (uint64_t i = glimdd_rowword_body(word); i != 0;) {
        const glimdd_cell_t c = glimdd_cell_read(i);
        assert(!glimdd_cell_is_x(c));      /* an L or E row has no X cell (design 3.4) */
        const uint32_t col = glimdd_cmap_col(map, level, glimdd_cell_key(c));
        if (col >= nd) outside_map(level);
        row[col] = glimdd_cell_digit(c);
        if (piv == GLIMDD_NOPIV || col < piv) piv = col;
        i = glimdd_cell_tail(c);
    }
    return piv;
}

/* The rows of a root's first list into L, on the map's columns. */
static void
load_rows(stab_cell_t root, uint32_t level, const glimdd_cmap_t *map, glimdd_mat_t *L)
{
    const uint32_t nL = root_nrows(root);
    assert(L->ncols == glimdd_cmap_ncols(map, level));
    if (nL > L->cap) too_small(L->cap, nL);
    uint64_t i = root_lhead(root);
    for (uint32_t r = 0; r < nL; r++) {
        const stab_cell_t c = stab_read(i);
        assert(c.w1 <= GLIMDD_INDEX_MASK);  /* a list cell */
        L->piv[r] = word_row(level, map, c.w0, glimdd_mat_row(L, r), L->ncols);
        i = c.w1;
    }
    assert(i == 0);
    L->nrows = nL;
}

/* The qubits of Q_level that word w of an X-part holds, as a mask of that word. */
static inline uint64_t
word_qubits(uint32_t w, uint32_t level)
{
    const uint64_t lo = (uint64_t)w * 64, n = glimdd_session.n;
    const uint64_t a = level > lo ? level : lo, b = n < lo + 64 ? n : lo + 64;
    if (a >= b) return 0;
    const uint64_t below_b = b - lo == 64 ? UINT64_MAX : (UINT64_C(1) << (b - lo)) - 1;
    return below_b & ~((UINT64_C(1) << (a - lo)) - 1);
}

/*
 * The fibre of a row word at a level, in the innermost open frame: p unhalved (3.1), and the lanes and
 * the mask written as the walk goes, a read per cell through the accessors of label.h, as word_row
 * reads a row. A digit outside Q_level, or an X bit, stops the run (D70): a store relevelled past its
 * qubits (D71) would otherwise write a lane of another set, or past the block.
 */
static glimdd_xel_t
word_fibre(uint32_t level, uint64_t word)
{
    const uint32_t M = glimdd_level_M(level);
    glimdd_xel_t e = xel_alloc(level);
    assert(glimdd_rowword_phase(word) < 2 * glimdd_session.q);
    e.p = glimdd_rowword_phase(word);
    for (uint64_t i = glimdd_rowword_body(word); i != 0;) {
        const glimdd_cell_t c = glimdd_cell_read(i);
        if (glimdd_cell_is_x(c)) {
            const uint32_t w = glimdd_cell_xword(c);
            const uint64_t m = glimdd_cell_mask(c);
            if (w >= LIMDD_PAULI_WORDS || (m & ~word_qubits(w, level)) != 0) x_outside(level);
            e.x.w[w] = m;
        } else {
            const uint32_t col = glimdd_cmap_col(GLIMDD_CMAP_FULL, level, glimdd_cell_key(c));
            if (col >= M) outside_map(level);
            e.d[col] = glimdd_cell_digit(c);
        }
        i = glimdd_cell_tail(c);
    }
    return e;
}

/* A root's fibres as elements in the innermost open frame, NULL if it has none. */
static glimdd_xel_t *
load_fibres(stab_cell_t root, uint32_t level)
{
    const uint32_t t = root_t(root);
    if (t == 0) return NULL;
    glimdd_xel_t *F = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)t * sizeof(glimdd_xel_t));
    uint64_t i = root_fhead(root);
    for (uint32_t r = 0; r < t; r++) {
        const stab_cell_t c = stab_read(i);
        assert(c.w1 <= GLIMDD_INDEX_MASK);
        F[r] = word_fibre(level, c.w0);
        i = c.w1;
    }
    assert(i == 0);
    return F;
}

/*
 * The rows of A on the map's columns, on the level's full layout, in out (cap at least A's rows, M_l + 1 columns).
 * A map's set outside Q_level has no column there: that stops the run in every build (D70), as the write would
 * land past the row.
 */
static void
expand(uint32_t level, const glimdd_cmap_t *map, const glimdd_mat_t *A, glimdd_mat_t *out)
{
    const uint32_t M = glimdd_level_M(level), nd = A->ncols - 1;
    assert(out->ncols == M + 1 && out->cap >= A->nrows);
    for (uint32_t i = 0; i < A->nrows; i++) {
        const glimdd_dig_t *a = glimdd_mat_row(A, i);
        glimdd_dig_t *o = glimdd_mat_row(out, i);
        if (map == GLIMDD_CMAP_FULL) {
            memcpy(o, a, (size_t)(M + 1) * sizeof(glimdd_dig_t));
            continue;
        }
        memset(o, 0, (size_t)(M + 1) * sizeof(glimdd_dig_t));
        for (uint32_t j = 0; j < nd; j++) {
            if (a[j] == 0) continue;
            const uint32_t c = glimdd_cmap_col(GLIMDD_CMAP_FULL, level, glimdd_cmap_skey(map, level, j));
            if (c >= M) map_outside_level(level);
            o[c] = a[j];
        }
        o[M] = a[nd];
    }
    out->nrows = A->nrows;
    glimdd_mat_find_pivots(out);
}

/* The rows of P on the level's full layout, on the map's columns, in L: each must lie on the map. */
static void
project(uint32_t level, const glimdd_cmap_t *map, const glimdd_mat_t *P, glimdd_mat_t *L)
{
    const uint32_t M = glimdd_level_M(level), nd = L->ncols - 1;
    if (P->nrows > L->cap) too_small(L->cap, P->nrows);
    for (uint32_t i = 0; i < P->nrows; i++) {
        const glimdd_dig_t *p = glimdd_mat_row(P, i);
        glimdd_dig_t *l = glimdd_mat_row(L, i);
        memset(l, 0, (size_t)L->ncols * sizeof(glimdd_dig_t));
        for (uint32_t j = 0; j < M; j++) {
            if (p[j] == 0) continue;
            const uint32_t c = glimdd_cmap_col(map, level, glimdd_cmap_skey(GLIMDD_CMAP_FULL, level, j));
            if (c >= nd) outside_map(level);
            l[c] = p[j];
        }
        l[nd] = p[M];
    }
    L->nrows = P->nrows;
    glimdd_mat_find_pivots(L);
}

/* L of a dual root, on the map's columns: its E on the full layout, then one hdual (design 3.3). */
static void
primal_of_dual(stab_cell_t root, uint32_t level, const glimdd_cmap_t *map, glimdd_mat_t *L)
{
    const uint32_t M1 = glimdd_level_M(level) + 1;
    if (L->cap < L->ncols) too_small(L->cap, L->ncols);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t E = glimdd_mat_alloc(root_nrows(root), M1);
    load_rows(root, level, GLIMDD_CMAP_FULL, &E);
    if (map == GLIMDD_CMAP_FULL) {
        glimdd_hdual(&glimdd_session.Z, &E, M1, L);
    } else {
        glimdd_mat_t P = glimdd_mat_alloc(M1, M1);
        glimdd_hdual(&glimdd_session.Z, &E, M1, &P);
        project(level, map, &P, L);
    }
    glimdd_scratch_close(f);
}

/* A handle's L on the full layout and its fibres, in the innermost open frame: one read of its root. */
static void
load_store(uint64_t h, uint32_t level, glimdd_mat_t *L, uint32_t *t, glimdd_xel_t **fib)
{
    const stab_cell_t root = root_read(h);
    assert(root_level(root) == level);
    if (root_dual(root)) primal_of_dual(root, level, GLIMDD_CMAP_FULL, L);
    else load_rows(root, level, GLIMDD_CMAP_FULL, L);
    *fib = load_fibres(root, level);
    *t = root_t(root);
}

/* --- Interning ------------------------------------------------------------------ */

/* Whether the rule of design 3.3 stores E for an L of composition length lenL at a level. */
static bool
dual_wanted(uint32_t level, uint64_t lenL)
{
    if (glimdd_session.x || !glimdd_session.dual_storage) return false;
    return 2 * lenL > ((uint64_t)glimdd_level_M(level) + 1) * zn_omega(glimdd_session.q);
}

#ifndef NDEBUG
/* Whether L is its own Howell form, piv[] included. */
static bool
form_ok(const glimdd_mat_t *L)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t H = glimdd_mat_alloc(L->nrows + L->ncols, L->ncols);
    for (uint32_t i = 0; i < L->nrows; i++)
        memcpy(glimdd_mat_row(&H, i), glimdd_mat_row(L, i), (size_t)L->ncols * sizeof(glimdd_dig_t));
    H.nrows = L->nrows;
    glimdd_howell(&glimdd_session.Z, &H);
    bool ok = H.nrows == L->nrows;
    for (uint32_t i = 0; ok && i < L->nrows; i++)
        ok = L->piv[i] == H.piv[i] &&
             memcmp(glimdd_mat_row(&H, i), glimdd_mat_row(L, i), (size_t)L->ncols * sizeof(glimdd_dig_t)) == 0;
    glimdd_scratch_close(f);
    return ok;
}

/* What intern takes canonical, recomputed (design 3.4): L a Howell form; the fibres in RREF order, each least. */
static void
data_check(uint32_t level, const glimdd_cmap_t *map, const glimdd_mat_t *L, uint32_t t, const glimdd_xel_t *fib)
{
    assert(form_ok(L));
    if (t == 0) return;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t F = glimdd_mat_alloc(L->nrows, glimdd_level_M(level) + 1);
    expand(level, map, L, &F);
    glimdd_xel_t e = xel_alloc(level);
    for (uint32_t i = 0; i < t; i++) {
        assert(fib[i].level == level && !glimdd_xmask_is_zero(&fib[i].x));
        const uint32_t lead = glimdd_xmask_lead(&fib[i].x);
        assert(i == 0 || lead > glimdd_xmask_lead(&fib[i - 1].x));
        for (uint32_t j = 0; j < t; j++) assert(j == i || !glimdd_xmask_has(&fib[j].x, lead));
        xel_copy(&e, &fib[i]);
        glimdd_fibre_min(&glimdd_session.Z, &F, &e);
        assert(xel_eq(&e, &fib[i]));
    }
    glimdd_scratch_close(f);
}
#endif

/*
 * The root cell of the rows of R on the map's columns and of t fibres: the bodies, then each list
 * from the back, then the root, every lookup checked.
 */
static uint64_t
store(uint32_t level, const glimdd_cmap_t *map, const glimdd_mat_t *R, uint32_t t, const glimdd_xel_t *fib, bool dual)
{
    if (R->nrows >= STAB_MAX_ROWS) too_many_rows(R->nrows);
    const glimdd_frame_t f = glimdd_scratch_open();
    uint64_t *word = (uint64_t *)glimdd_scratch_alloc((size_t)R->nrows * sizeof(uint64_t));
    for (uint32_t i = 0; i < R->nrows; i++) word[i] = row_word(level, map, glimdd_mat_row(R, i), R->ncols);
    uint64_t lhead = 0;
    for (uint32_t i = R->nrows; i-- > 0;) lhead = stab_cons(word[i], lhead);
    uint64_t fhead = 0;
    for (uint32_t i = t; i-- > 0;) fhead = stab_cons(xel_to_body(&fib[i], GLIMDD_WORD_FIBRE), fhead);
    glimdd_scratch_close(f);
    return stab_cons((uint64_t)R->nrows << GLIMDD_INDEX_BITS | lhead, root_word1(dual, level, t, fhead));
}

uint64_t
glimdd_stab_intern(uint32_t level, const glimdd_cmap_t *map, const glimdd_mat_t *L, uint32_t t,
                   const glimdd_xel_t *fib)
{
    assert(map_ok(map, level));
    assert(L->ncols == glimdd_cmap_ncols(map, level));
    assert(t == 0 || glimdd_session.x);
    /* The trivial group has no cell (D67 (d)). */
    if (L->nrows == 0 && t == 0) return GLIMDD_STAB_TRIVIAL;
#ifndef NDEBUG
    data_check(level, map, L, t, fib);
#endif
    if (!dual_wanted(level, glimdd_hlength(&glimdd_session.Z, L))) return store(level, map, L, t, fib, false);

    /* E = L^perp needs every column of the level. */
    const uint32_t M1 = glimdd_level_M(level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t E = glimdd_mat_alloc(M1, M1);
    if (map == GLIMDD_CMAP_FULL) {
        glimdd_hdual(&glimdd_session.Z, L, M1, &E);
    } else {
        glimdd_mat_t F = glimdd_mat_alloc(L->nrows, M1);
        expand(level, map, L, &F);
        glimdd_hdual(&glimdd_session.Z, &F, M1, &E);
    }
    const uint64_t h = store(level, GLIMDD_CMAP_FULL, &E, 0, NULL, true);
    glimdd_scratch_close(f);
    return h;
}

uint64_t
glimdd_stab_intern_dual(uint32_t level, const glimdd_mat_t *E)
{
    const glimdd_zn_t *Z = &glimdd_session.Z;
    const uint32_t M1 = glimdd_level_M(level) + 1;
    assert(map_ok(GLIMDD_CMAP_FULL, level));
    assert(E->ncols == M1);
    const uint64_t full = (uint64_t)M1 * zn_omega(glimdd_session.q), lenE = glimdd_hlength(Z, E);
    assert(lenE <= full);
    if (dual_wanted(level, full - lenE)) {
#ifndef NDEBUG
        assert(form_ok(E));
#endif
        return store(level, GLIMDD_CMAP_FULL, E, 0, NULL, true);
    }
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(M1, M1);
    glimdd_hdual(Z, E, M1, &L);
    const uint64_t h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &L, 0, NULL);
    glimdd_scratch_close(f);
    return h;
}

/* --- Loading and reading ----------------------------------------------------------- */

void
glimdd_stab_load(uint64_t h, uint32_t level, const glimdd_cmap_t *map, glimdd_mat_t *L, uint32_t *t,
                 glimdd_xel_t **fib)
{
    assert(h != 0);
    assert(map_ok(map, level));
    assert(L->ncols == glimdd_cmap_ncols(map, level));
    L->nrows = 0;
    *t = 0;
    *fib = NULL;
    /* The trivial group: no cell, so no read and no assert (D67 (c)). */
    if (h == GLIMDD_STAB_TRIVIAL) return;
    const stab_cell_t root = root_read(h);
    assert(root_level(root) == level);
    load_rows(root, level, map, L);
    *fib = load_fibres(root, level);
    *t = root_t(root);
}

void
glimdd_stab_load_primal(uint64_t h, uint32_t level, const glimdd_cmap_t *map, glimdd_mat_t *L)
{
    assert(h != 0);
    assert(map_ok(map, level));
    assert(L->ncols == glimdd_cmap_ncols(map, level));
    L->nrows = 0;
    if (h == GLIMDD_STAB_TRIVIAL) return;
    const stab_cell_t root = root_read(h);
    assert(root_level(root) == level);
    if (root_dual(root)) primal_of_dual(root, level, map, L);
    else load_rows(root, level, map, L);
}

uint32_t
glimdd_stab_nrows(uint64_t h)
{
    assert(h != 0);
    return h == GLIMDD_STAB_TRIVIAL ? 0 : root_nrows(root_read(h));
}

uint32_t
glimdd_stab_nfib(uint64_t h)
{
    assert(h != 0);
    return h == GLIMDD_STAB_TRIVIAL ? 0 : root_t(root_read(h));
}

uint32_t
glimdd_stab_level(uint64_t h)
{
    assert(h != 0);
    return h == GLIMDD_STAB_TRIVIAL ? GLIMDD_STAB_NOLEVEL : root_level(root_read(h));
}

bool
glimdd_stab_is_dual(uint64_t h)
{
    assert(h != 0);
    return h == GLIMDD_STAB_TRIVIAL ? false : root_dual(root_read(h));
}

/* The composition length of a root's first list, its rows read at the root's level. */
static uint64_t
root_rows_length(stab_cell_t root)
{
    const uint32_t level = root_level(root), M1 = glimdd_level_M(level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t R = glimdd_mat_alloc(root_nrows(root), M1);
    load_rows(root, level, GLIMDD_CMAP_FULL, &R);
    const uint64_t length = glimdd_hlength(&glimdd_session.Z, &R);
    glimdd_scratch_close(f);
    return length;
}

uint64_t
glimdd_stab_length(uint64_t h, uint32_t *t)
{
    assert(h != 0);
    *t = 0;
    if (h == GLIMDD_STAB_TRIVIAL) return 0;
    const stab_cell_t root = root_read(h);
    const uint32_t M1 = glimdd_level_M(root_level(root)) + 1;
    uint64_t length = root_rows_length(root);
    if (root_dual(root)) length = (uint64_t)M1 * zn_omega(glimdd_session.q) - length;
    *t = root_t(root);
    return length;
}

/*
 * A level past n, or a dual handle, would make a handle that does not name the group: the level field has
 * 8 bits, and a dual's E means another group at another level. Both stop the run in every build (D70).
 * So does a primal handle taken up to a level where the rule of design 3.3 stores the group's E: up, M_l
 * shrinks, so with dual storage on and without X the rule can say dual there, and a primal root would be
 * a second handle of the group at that level (D95). Down, M_l grows and a primal store stays primal. Only
 * that case reads the rows, to take their length; every other relevel reads the root alone.
 */
uint64_t
glimdd_stab_relevel(uint64_t h, uint32_t level)
{
    assert(h != 0);
    if (level > glimdd_session.n) level_past(level);
    if (h == GLIMDD_STAB_TRIVIAL) return GLIMDD_STAB_TRIVIAL;
    const stab_cell_t root = root_read(h);
    if (root_dual(root)) relevel_dual();
    if (level > root_level(root) && !glimdd_session.x && glimdd_session.dual_storage &&
        dual_wanted(level, root_rows_length(root)))
        relevel_to_dual(level);
    const uint64_t w1 = (root.w1 & ~(ROOT_FIELD << ROOT_LEVEL_SHIFT)) | (uint64_t)level << ROOT_LEVEL_SHIFT;
    return stab_cons(root.w0, w1);
}

/* --- Least elements and membership ----------------------------------------------- */

void
glimdd_fibre_min(const glimdd_zn_t *Z, const glimdd_mat_t *H, glimdd_xel_t *e)
{
    const uint32_t M = glimdd_level_M(e->level);
    assert(H->ncols == M + 1);
    assert(e->p < 2 * Z->N);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *x = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)(M + 1) * sizeof(glimdd_dig_t));
    memcpy(x, e->d, (size_t)M * sizeof(glimdd_dig_t));
    x[M] = (glimdd_dig_t)(e->p / 2);
    glimdd_hreduce(Z, H, x);
    memcpy(e->d, x, (size_t)M * sizeof(glimdd_dig_t));
    e->p = 2 * (uint32_t)x[M] + (e->p & 1);
    glimdd_scratch_close(f);
}

void
glimdd_coset_min(uint32_t level, uint64_t h, glimdd_xel_t *e)
{
    assert(h != 0);
    assert(e->level == level);
    if (h == GLIMDD_STAB_TRIVIAL) return;
    const glimdd_zn_t *Z = &glimdd_session.Z;
    const uint32_t M1 = glimdd_level_M(level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(M1, M1);
    uint32_t t;
    glimdd_xel_t *fib;
    load_store(h, level, &L, &t, &fib);
    /* The least X-part of x(e) + R(S): each pivot of the RREF basis cleared, top-most first. */
    for (uint32_t i = 0; i < t; i++)
        if (glimdd_xmask_has(&e->x, glimdd_xmask_lead(&fib[i].x))) xel_mul(Z, e, e, &fib[i]);
    if (glimdd_xmask_is_zero(&e->x)) {
        glimdd_fibre_min(Z, &L, e);
    } else {
        /* Right products by L(S) keep x(e) and add phi_x of an L row to e's row: reduce by the form of phi_x(L(S)). */
        glimdd_mat_t H = glimdd_mat_alloc(L.nrows + M1, M1);
        for (uint32_t i = 0; i < L.nrows; i++)
            xel_phi_row(Z, level, glimdd_mat_row(&L, i), &e->x, glimdd_mat_row(&H, i));
        H.nrows = L.nrows;
        glimdd_howell(Z, &H);
        glimdd_fibre_min(Z, &H, e);
    }
    glimdd_scratch_close(f);
}

bool
glimdd_stab_contains(uint64_t h, const glimdd_xel_t *e)
{
    assert(h != 0);
    const uint32_t level = e->level, M = glimdd_level_M(level);
    if (h == GLIMDD_STAB_TRIVIAL) {
        bool one = e->p == 0 && glimdd_xmask_is_zero(&e->x);
        for (uint32_t j = 0; one && j < M; j++) one = e->d[j] == 0;
        return one;
    }
    const glimdd_zn_t *Z = &glimdd_session.Z;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(M + 1, M + 1);
    uint32_t t;
    glimdd_xel_t *fib;
    load_store(h, level, &L, &t, &fib);
    glimdd_xel_t r = xel_alloc(level);
    xel_copy(&r, e);
    for (uint32_t i = 0; i < t; i++)
        if (glimdd_xmask_has(&r.x, glimdd_xmask_lead(&fib[i].x))) xel_mul(Z, &r, &r, &fib[i]);
    bool in = glimdd_xmask_is_zero(&r.x) && r.p % 2 == 0;
    if (in) {
        glimdd_dig_t *x = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)(M + 1) * sizeof(glimdd_dig_t));
        memcpy(x, r.d, (size_t)M * sizeof(glimdd_dig_t));
        x[M] = (glimdd_dig_t)(r.p / 2);
        in = glimdd_hmember(Z, &L, x);
    }
    glimdd_scratch_close(f);
    return in;
}

/* --- Collection ------------------------------------------------------------------ */

/* A list from cell i: the row's body, then the cell, until a cell marked already (design 4.3). */
static void
mark_list(uint64_t i)
{
    while (i != 0) {
        const stab_cell_t c = stab_walk_read(i);
        glimdd_body_mark(glimdd_rowword_body(c.w0));
        if (llmsset_mark(glimdd_session.stab, i) == 0) return;
        i = c.w1 & GLIMDD_INDEX_MASK;
    }
}

void
glimdd_stab_mark(uint64_t h)
{
    if (h <= GLIMDD_STAB_TRIVIAL) return;
    /* A list walk never reaches a root cell (the root bit), so a marked root's own walk has begun. */
    if (llmsset_mark(glimdd_session.stab, h) == 0) return;
    const stab_cell_t root = stab_walk_read(h);
    mark_list(root_lhead(root));
    mark_list(root_fhead(root));
}

/* --- Test readers ------------------------------------------------------------------ */

void
glimdd_stab_cell(uint64_t i, uint64_t *w0, uint64_t *w1)
{
    const stab_cell_t c = stab_read(i);
    *w0 = c.w0;
    *w1 = c.w1;
}
