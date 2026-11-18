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
 * Stabilisers of the generalised LIMDD (arXiv 2609.35271) in the diagonal family G(k,q): the trivial
 * bits of a node and its store (qsylvan_glimdd_stab.h), against the oracles of limdd_gen_oracle.h,
 * dense vectors and the fixtures of benchmark/glimdd/gen_m3_fixtures.py (limdd_gen_m3_fixtures.h).
 *
 * The parts are design_m3.md 7.1's SB1 to SB8, of steps T1 (SB4, SB8's trivially_trivial), T2 (the
 * stores), T4 (SB6's R4 row, SB8's min_coset) and T5 (SB1 and SB5 on the corpus, SB6's Boolean and
 * lower-digit rows) and T7 (SB6's tower row), on nodes built by hand from the fixtures' node lists and on
 * the corpus of design 7.3 built by BD1, and CA13's rows on the refusals of ST1 and ST3 (T2). Each cell of
 * the fixtures (lgm3_cell) runs in a session
 * of its own, on exact weights where q divides 8 and on floats at q = 3, its nodes (lgm3_node) made in
 * list order with limdd_makenode_flags and the flag word of glimdd_tflags, each with the state its
 * record denotes, computed apart on dense vectors (the high label applied by the oracle).
 *   sb1  glimdd_node_stab on every node, KT_0 nodes too (where a Debug build computes the store to check
 *        the bit), the handle kept in node_stab but where KT_0 answers; the store's rows the record's,
 *        byte for byte; and against the node's state: a Howell form by the definition, each row fixing
 *        the state and an element of its stabiliser by brute force (lgo_stab), with its phase,
 *        |L| = |Stab(v)|, and the Howell form of the brute-force elements, interned, the same handle.
 *        exa:prop14-fails (a), (d) and (d') literal. And the corpus (step T5): every node its states reach,
 *        built by BD1 on the cells of sb_corpus_cells, against the same oracle on the node's state.
 *   sb2  each node lifted by one and two levels, glimdd_stab_at against the oracle on |+>^r (x) v as in
 *        sb1 and against stab_extend; at k = 0 the lift a new root cell over the node's list; the
 *        lgm3_lift records byte for byte; exa:cz literal, and rem:liftsize: |000> at k = 1 adds 3 rows a
 *        level. The lifts and the new root cells counted against the fixtures' records.
 *   sb3  glimdd_stab_dead, both halves, as returned: |0> (x) w and |1> (x) w for each node w and for the
 *        leaf lifted to each level, against the oracle as in sb1, with the lift of the same store at the
 *        same level beside them.
 *   sb4  KT_i and rho: the flag word equal to the record's, bit for bit; rho set; at q = 1 every KT_i
 *        set, as a clear bit would imply nothing; the node's state, read with limdd_eval, the record's;
 *        every KT_i that is set implies T_i, by lgo_tbits on that state; for q >= 2 a node with a zero
 *        edge has no T_i with i <= k; and lem:tlift: a lift by one level has the T_i of the state it
 *        lifts, by the oracle, and the node made by hand with two equal edges into the node has its flag
 *        word. Then cor:onechild's instance, literal, at q = 2 and q = 4.
 *   sb5  on every node, E by the recursion of prop:support (ST6) equal to glimdd_hdual of the store's
 *        rows and to E from the support of the node's state; and the arm with dual storage on: the stores
 *        and lift records through load_primal as the records have them, some kept as duals, whose stored
 *        rows are E, and the nodes' digests those of the arm with it off; every node read one level up
 *        against the oracle, dual handles with C empty among them, and no relevel in the arm (design
 *        2.3). Literal: |00> at k = 0 and the state of weight at most 1 on four qubits at k = 1, stored as
 *        duals, read one level up in both arms: a store written with the flag on, a relevel with it off,
 *        the same rows. The corpus (step T5): on every node it reaches, E by the recursion from the
 *        children's, lifted over what an edge skips, = glimdd_hdual of the store = E from the support; with
 *        dual storage on the same, and every node's rows and every state's digest those of the arm off.
 *   sb6  the counters of design 7.5 that the stores write: a lift at k = 0 with dual storage off relevels,
 *        writes no store and makes one root cell per level and no other cell (and in Debug one stab
 *        lookup and one stab read per level, 7.5's window), one at k = 1 with C empty also relevels; a
 *        chain of dead edges runs ST4 at each node and no ST5; ST5 that finds a trivial store writes and
 *        counts no store (D113); ST5a, two children with one store, is their lift, with no kernel. And R4's
 *        row (T4): a label without a top digit, over children with stores, counts r4_fast and no r4_reduce,
 *        and in Debug reads and looks up no stab cell in its window; one with a top digit runs MC3 once.
 *        The Boolean row (T5): Boolean states built by BD1 compute no store, by table counts and counters;
 *        the lower-digit row (T5): MakeEdge with b' = Z_1 at k = 1 over a target with a store counts
 *        me5_nostore once and reads no store for R4. The tower row (T7): towers of random hyperedges of up
 *        to k + 2 qubits, one of k + 2 among them, by glimdd_tower at (n, k, q) = (8, 1, 4), (8, 0, 8),
 *        (7, 2, 2) and (6, 1, 3): a state of full support, so every node has KT_0, no store is computed (no
 *        stab counter moves, no node's slot is written), R4 never reduces (r4_reduce stays), SN never
 *        reaches SN3, no stab cell is made, and in Debug no stab cell is read or looked up in the window.
 *   sb7  lem:edgestab: every node read at its level and at each level above, as many as the fixtures'
 *        records give; each row of the store fixes A lift_S t for random labels A.
 *   sb8  the entries of limdd_group on every node of every cell and on the lifts of sb4 made by hand:
 *        trivially_trivial is the direct call's answer, flag bit 0 and bit 63 of the node's low word
 *        (limdd_node_stab_is_trivial); without X, stab_of_node with s0 and s1 as ST1 reads them is
 *        glimdd_node_stab, and stab_extend to the node's level and each level above is glimdd_stab_at;
 *        min_coset NODE on a random label the direct call's L* and undo, EDGE on a random label with the
 *        node's store, 1 included, glimdd_edge_canonical's label, and one label under NODE and then EDGE
 *        with stores 1, each mode its own cache entry (T4). In a session with X, M2's stub: false on
 *        every node, bit 63 never set, and stab_of_node, stab_extend and min_coset NULL.
 *   ca13 forked children: glimdd_node_stab and glimdd_stab_at in a session with X exit 1 with the message
 *        of the bit-flip family, on the leaf too; without X the same calls come back.
 * The note's labels this test covers, by the table of design 7.2: lem:phases, exa:prop14-fails (SB1);
 * prop:diag18, prop:support (SB1, SB5); lem:lift1, thm:lift, cor:lift0, exa:cz, rem:liftsize (SB2);
 * lem:dead (SB3); def:tbits, lem:trule, lem:tlift, cor:onechild (SB4); lem:edgestab (SB7).
 *
 * GLIMDD_TEST_WORKERS (1 to 8) is the Lace workers of the parts that name no count, and
 * GLIMDD_TEST_PARTS runs the parts it names (design 7's conventions).
 */

#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include <sylvan.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_stab.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_m3_fixtures.h"
#include "limdd_gen_oracle_m3.h"
#include "limdd_gen_session.h"

/* The most nodes of one cell (85 in the fixtures), and the most flag bits read: k + 2 <= 8. */
#define SB_MAX_NODES 128
#define SB_MAX_BITS 8

/* --- A cell of the fixtures, built by hand ----------------------------------------------------- */

/* The value of the fixtures' weight wi: (a + b sqrt 2 + i (c + d sqrt 2)) / den, times w_3^t. */
static lgo_cx
sb_wvalue(uint16_t wi)
{
    const lgm3_w_t *w = &lgm3_w[wi];
    const double r2 = sqrt(2.0), den = (double)w->den;
    const lgo_cx z = lgo_c(((double)w->a + (double)w->b * r2) / den, ((double)w->c + (double)w->d * r2) / den);
    return lgo_cmul(z, lgo_omega(3, (long)w->t));
}

/* The fixtures' weight wi in the session's table: exact where q divides 8, where t is 0, else a float. */
static EVBDD_WGT
sb_weight(uint16_t wi)
{
    const lgm3_w_t *w = &lgm3_w[wi];
    if (sylvan_get_edge_weight_type() == WGT_QISQ2 && w->t == 0) {
        const unsigned long den = (unsigned long)w->den;
        return qisq2_lookup((long)w->a, den, (long)w->b, den, (long)w->c, den, (long)w->d, den);
    }
    const lgo_cx z = sb_wvalue(wi);
    return complex_lookup(z.re, z.im);
}

/*
 * The label w D(d) of a record, read at level l: digit j of d sits on the set G.mask[j] of the
 * oracle's group G(n - l, k, q), whose qubit i is the session's qubit l + i. glimdd_lim_make takes
 * digits in [1, q), so a zero digit is left out.
 */
static LIMDD_LIM
sb_label(const lgs_session_t *S, uint32_t l, const uint8_t *d, uint16_t wi)
{
    const int m = (int)(S->n - l);
    lgo_group_t G;
    lgo_group_init(&G, m, (int)S->k, (int)S->q, false);
    uint64_t key[LGO_MAX_SETS];
    glimdd_dig_t dig[LGO_MAX_SETS];
    uint32_t nd = 0;
    for (int j = 0; j < G.M; j++) {
        if (d[j] == 0) continue;
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        for (int i = 0; i < m; i++)
            if ((G.mask[j] & lgo_qubit_bit(m, i)) != 0) a.a[a.r++] = (uint8_t)(l + (uint32_t)i);
        key[nd] = glimdd_set_skey(&a);
        dig[nd] = (glimdd_dig_t)d[j];
        nd++;
    }
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    return glimdd_lim_make(&x, nd, key, dig, sb_weight(wi));
}

/* A cell's node list as built: the library's nodes, their edges and flags, and the states the records denote. */
typedef struct {
    uint32_t n, k, q, nnode;
    const lgm3_node_t *rec;                 /* lgm3_node + the cell's first node */
    LIMDD_TARG t[SB_MAX_NODES];
    LIMDD low[SB_MAX_NODES], high[SB_MAX_NODES];
    uint32_t flags[SB_MAX_NODES];
    lgo_cx v[SB_MAX_NODES][LGO_MAX_DIM];    /* on the n - var qubits of the node, in the oracle's order */
} sb_cell_t;

static sb_cell_t *
sb_cell_new(const lgm3_cell_t *c)
{
    sb_cell_t *C = (sb_cell_t *)calloc(1, sizeof(sb_cell_t));
    if (C == NULL) {
        fprintf(stderr, "test_limdd_gen_stab: out of memory\n");
        exit(1);
    }
    C->n = c->n;
    C->k = c->k;
    C->q = c->q;
    C->nnode = c->nnode;
    C->rec = &lgm3_node[c->node];
    return C;
}

/* The level of a record's target r, a child of record i: the leaf's is n. */
static int
sb_child(const sb_cell_t *C, uint32_t i, int16_t r, LIMDD_TARG *t, uint32_t *level)
{
    if (r == LGM3_LEAF) {
        *t = LIMDD_TERMINAL;
        *level = C->n;
        return 0;
    }
    /* The list holds children before parents. */
    test_assert(r >= 0 && (uint32_t)r < i);
    *t = C->t[r];
    *level = C->rec[r].var;
    return 0;
}

/* What the edge (I, r) denotes read at level l: the state of r with |+> on the levels it skips. */
static void
sb_lifted(const sb_cell_t *C, int16_t r, uint32_t l, lgo_cx *out)
{
    const lgo_cx leaf[1] = { { 1.0, 0.0 } };
    const lgo_cx *w = r == LGM3_LEAF ? leaf : C->v[r];
    const uint32_t lt = r == LGM3_LEAF ? C->n : C->rec[r].var;
    lgo_lift(w, (int)(C->n - lt), (int)(lt - l), out);
}

/*
 * The cell's nodes in list order, by limdd_makenode_flags: with the flags of glimdd_tflags, or with
 * none (the arm with X). With oracle set, also the state each record denotes, from the records alone:
 * |0>|low> + |1> A |high>, each child read at var + 1 and A the high label, applied by the oracle.
 */
static int
sb_build(sb_cell_t *C, const lgs_session_t *S, bool with_flags, bool oracle)
{
    const LIMDD zero = limdd_zero_edge();
    test_assert(C->nnode <= SB_MAX_NODES);
    for (uint32_t i = 0; i < C->nnode; i++) {
        const lgm3_node_t *R = &C->rec[i];
        const uint32_t var = R->var;
        test_assert(var < C->n);
        const uint32_t half = UINT32_C(1) << (C->n - var - 1);
        LIMDD low = zero, high = zero;
        lgo_cx *v = C->v[i];
        if (oracle) memset(v, 0, 2 * half * sizeof(lgo_cx));
        if (R->low != LGM3_ZERO) {
            LIMDD_TARG t;
            uint32_t level;
            if (sb_child(C, i, R->low, &t, &level)) return 1;
            test_assert(level > var);
            low = limdd_bundle(LIMDD_LIM_IDENTITY, t);
            if (oracle) sb_lifted(C, R->low, var + 1, v);
        }
        if (R->high != LGM3_ZERO) {
            LIMDD_TARG t;
            uint32_t level;
            if (sb_child(C, i, R->high, &t, &level)) return 1;
            test_assert(level > var);
            const uint8_t *d = &lgm3_u8[R->high_d];
            high = limdd_bundle(sb_label(S, var + 1, d, R->high_w), t);
            if (oracle) {
                lgo_group_t G;
                lgo_group_init(&G, (int)(C->n - var - 1), (int)C->k, (int)C->q, false);
                const lgo_lim_t A = lgo_lim_make(&G, 0, d, sb_wvalue(R->high_w));
                lgo_cx w[LGO_MAX_DIM];
                sb_lifted(C, R->high, var + 1, w);
                lgo_apply(&G, &A, w, v + half);
            }
        }
        C->low[i] = low;
        C->high[i] = high;
        C->flags[i] = with_flags ? glimdd_tflags(var, low, high) : 0;
        C->t[i] = limdd_makenode_flags(var, low, high, C->flags[i]);
    }
    return 0;
}

/*
 * The library's state of the edge (I, t), t at var, on its n - var qubits, against the dense vector
 * want: with the top var qubits 0, each skipped |+> contributes the amplitude 1.
 */
static int
sb_state_is(const lgs_session_t *S, LIMDD_TARG t, uint32_t var, const lgo_cx *want, const char *what, uint32_t i)
{
    const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, t);
    for (uint64_t y = 0; y < (UINT64_C(1) << (S->n - var)); y++) {
        const lgo_cx a = lgs_amp(e, S->n, y);
        if (!lgo_ceq(want[y], a, 1e-9)) {
            fprintf(stderr, "sb: (%u,%u,%u) record %u: %s: amplitude %" PRIu64 " is %.12g%+.12gi, the record's %.12g%+.12gi\n", S->n,
                    S->k, S->q, i, what, y, a.re, a.im, want[y].re, want[y].im);
            return 1;
        }
    }
    return 0;
}

/* T_0 to T_{k+1} of the nonzero state v on m qubits (def:tbits), by lgo_stab and lgo_tbits. */
static void
sb_oracle_tbits(uint32_t m, uint32_t k, uint32_t q, const lgo_cx *v, bool *bits)
{
    lgo_group_t G;
    lgo_group_init(&G, (int)m, (int)k, (int)q, false);
    lgo_set_t L;
    lgo_set_init(&L, &G);
    lgo_stab(&G, v, &L);
    lgo_tbits(&L, bits);
    lgo_set_free(&L);
}

/* A cell's session, exact weights where q divides 8 (qisq2 refuses another q), floats at q = 3. */
static lgs_session_t
sb_cell_session(const lgm3_cell_t *c, int (*fn)(const lgs_session_t *), void *ctx)
{
    lgs_session_t S = lgs_session_of(c->n, c->k, c->q, 8 % c->q == 0 ? QISQ2_MAP : COMP_HASHMAP, fn);
    S.ctx = ctx;
    return S;
}

/* --- Stores as rows, and their oracles (T2) ------------------------------------------------------ */

/* The most lanes of a row in this test: M_0 + 1 is 16 at n = 4, k = 3, and 22 at SB2's n = 6, k = 1. */
#define SB_MAX_LANES 32

/* A store as rows on the full layout of a level, [d ..., c] for w_q^c D(d), the phase last. */
typedef struct {
    uint32_t level, nrows, ncols;
    glimdd_dig_t e[SB_MAX_LANES][SB_MAX_LANES];
} sb_rows_t;

/* What the parts of T2 counted over their sessions. */
typedef struct {
    const lgm3_cell_t *cell;
    uint32_t ci;                            /* the cell's index in lgm3_cell */
    uint64_t nodes, kt0, computed_trivial, rows, records, oracle, elements, lifts, k0_roots, dead, edgestab;
    uint64_t e_nodes, e_support, dual_handles, dual_rows, digests, entries, extends;
    uint64_t dual_lifts, dual_lifts_c_empty, dual_lifts_c_empty_k1, stab_lift, stab_relevel;   /* sb5's arm with dual storage on */
} sb_run_t;

/* The rows of the store h read at level: L, also of a dual handle (glimdd_stab_load_primal). */
static int
sb_load(uint64_t h, uint32_t level, sb_rows_t *out)
{
    const uint32_t nc = glimdd_level_M(level) + 1;
    test_assert(nc <= SB_MAX_LANES);
    memset(out, 0, sizeof(*out));
    out->level = level;
    out->ncols = nc;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(nc, nc);
    glimdd_stab_load_primal(h, level, GLIMDD_CMAP_FULL, &L);
    out->nrows = L.nrows;
    for (uint32_t i = 0; i < L.nrows; i++) memcpy(out->e[i], glimdd_mat_row(&L, i), (size_t)nc * sizeof(glimdd_dig_t));
    glimdd_scratch_close(f);
    return 0;
}

/* Whether two stores' rows are equal, lane for lane. */
static bool
sb_rows_eq(const sb_rows_t *a, const sb_rows_t *b)
{
    if (a->ncols != b->ncols || a->nrows != b->nrows) return false;
    for (uint32_t i = 0; i < a->nrows; i++)
        if (memcmp(a->e[i], b->e[i], (size_t)a->ncols * sizeof(glimdd_dig_t)) != 0) return false;
    return true;
}

static void
sb_rows_print(const char *what, const sb_rows_t *L)
{
    fprintf(stderr, "   %s, %u rows at level %u:", what, L->nrows, L->level);
    for (uint32_t i = 0; i < L->nrows; i++) {
        fprintf(stderr, " [");
        for (uint32_t c = 0; c < L->ncols; c++) fprintf(stderr, c == 0 ? "%u" : ",%u", (unsigned)L->e[i][c]);
        fprintf(stderr, "]");
    }
    fprintf(stderr, "\n");
}

/*
 * The oracle's set of each digit column of a level: column c holds the set G->mask[col[c]] of
 * G(n - l, k, q), whose qubit i is the session's qubit l + i. Both number the sets by order (15), so
 * col is the identity, which the comparisons of rows with the fixtures' rely on and assert.
 */
static int
sb_columns(const lgs_session_t *S, uint32_t level, const lgo_group_t *G, int *col)
{
    const uint32_t M = glimdd_level_M(level);
    test_assert((int)M == G->M);
    for (uint32_t c = 0; c < M; c++) {
        glimdd_set_t a;
        glimdd_col_set(level, c, &a);
        uint32_t mask = 0;
        for (uint32_t i = 0; i < a.r; i++) {
            test_assert(a.a[i] >= level && a.a[i] < S->n);
            mask |= lgo_qubit_bit(G->m, (int)(a.a[i] - level));
        }
        col[c] = G->pos[mask];
        test_assert(col[c] >= 0 && G->arity[col[c]] == (int)a.r);
    }
    return 0;
}

/* The oracle's element w_q^c D(d) of a row [d ..., c]. */
static lgo_lim_t
sb_row_lim(const lgo_group_t *G, const int *col, const glimdd_dig_t *row, uint32_t M)
{
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    for (uint32_t c = 0; c < M; c++) d[col[c]] = (uint8_t)row[c];
    return lgo_lim_make(G, 0, d, lgo_omega((long)G->q, (long)row[M]));
}

/* The first nonzero lane of a row; ncols for none. */
static uint32_t
sb_pivot(const glimdd_dig_t *r, uint32_t ncols)
{
    uint32_t p = 0;
    while (p < ncols && r[p] == 0) p++;
    return p;
}

/*
 * Whether x reduces to 0 by the rows from `from` on, each taken once at its pivot, x[p] = t a and then
 * x -= t row: for the rows of a Howell form, a test of membership in their span. x is changed.
 */
static bool
sb_reduces(const sb_rows_t *L, uint32_t from, uint32_t q, uint32_t *x)
{
    for (uint32_t j = from; j < L->nrows; j++) {
        const uint32_t p = sb_pivot(L->e[j], L->ncols), a = L->e[j][p];
        if (x[p] % a != 0) return false;
        const uint32_t t = x[p] / a;
        for (uint32_t c = 0; c < L->ncols; c++) x[c] = (x[c] + q - (t * L->e[j][c]) % q) % q;
    }
    for (uint32_t c = 0; c < L->ncols; c++)
        if (x[c] != 0) return false;
    return true;
}

/*
 * L is a Howell form over Z_q, checked from the definition and not by the library's routine: lanes in
 * [0, q), no zero row, rows by strictly increasing pivot, each pivot entry a divisor of q, the entries
 * above a pivot below it, and for each row r with pivot entry a, (q / a) r in the span of the rows
 * after it (the Howell property). Writes |span L|, the product of q / a over the rows.
 */
static int
sb_howell_shape(const sb_rows_t *L, uint32_t q, uint64_t *size)
{
    uint32_t last = 0;
    *size = 1;
    for (uint32_t i = 0; i < L->nrows; i++) {
        for (uint32_t c = 0; c < L->ncols; c++) test_assert(L->e[i][c] < q);
        const uint32_t p = sb_pivot(L->e[i], L->ncols);
        test_assert(p < L->ncols);
        test_assert(i == 0 || p > last);
        const uint32_t a = L->e[i][p];
        test_assert(q % a == 0);
        for (uint32_t r = 0; r < i; r++) test_assert(L->e[r][p] < a);
        uint32_t x[SB_MAX_LANES];
        for (uint32_t c = 0; c < L->ncols; c++) x[c] = ((q / a) * L->e[i][c]) % q;
        test_assert(sb_reduces(L, i + 1, q, x));
        *size *= q / a;
        last = p;
    }
    return 0;
}

/*
 * The handle of the Howell form of the brute-force stabiliser B on a level's columns: its elements as
 * rows, the scalar w_q^c read as the phase c (lem:phases: without X it is a q-th root of unity), each
 * added when the form so far does not hold it, and the form interned as ST7 interns.
 */
static int
sb_intern_brute(const lgo_set_t *B, uint32_t level, const int *col, uint32_t q, uint64_t *h)
{
    const uint32_t M = glimdd_level_M(level), nc = M + 1;
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t H = glimdd_mat_alloc(2 * nc + 1, nc);
    glimdd_dig_t *const x = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)nc * sizeof(glimdd_dig_t));
    bool phases = true;
    for (size_t i = 0; i < B->n && phases; i++) {
        const int c = lgo_root_index(B->el[i].mu, (int)q);
        phases = c >= 0;
        for (uint32_t j = 0; j < M; j++) x[j] = (glimdd_dig_t)B->el[i].d[col[j]];
        x[M] = (glimdd_dig_t)(phases ? c : 0);
        if (!phases || glimdd_hmember(Z, &H, x)) continue;
        memcpy(glimdd_mat_row(&H, H.nrows), x, (size_t)nc * sizeof(glimdd_dig_t));
        H.nrows++;
        glimdd_howell(Z, &H);
    }
    if (phases) *h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &H, 0, NULL);
    glimdd_scratch_close(f);
    test_assert(phases);
    return 0;
}

/*
 * The store h at level, of the state v on the n - level qubits in the oracle's order, as SB1 asks of a
 * store: handle 1 iff no rows; a Howell form by its definition; every row fixes v on dense vectors;
 * every row is an element of Stab(v) by brute force, with its phase; |L| = |Stab(v)|; and the Howell
 * form of the brute-force elements, interned, is h.
 */
static int
sb_oracle(const lgs_session_t *S, uint32_t level, uint64_t h, const lgo_cx *v, const char *what, uint32_t idx, sb_run_t *R)
{
    const uint32_t m = S->n - level, q = S->q, M = glimdd_level_M(level);
    lgo_group_t G;
    lgo_group_init(&G, (int)m, (int)S->k, (int)q, false);
    int col[LGO_MAX_SETS];
    if (sb_columns(S, level, &G, col)) return 1;
    sb_rows_t L;
    if (sb_load(h, level, &L)) return 1;
    uint64_t size = 0;
    if ((h == GLIMDD_STAB_TRIVIAL) != (L.nrows == 0) || sb_howell_shape(&L, q, &size)) {
        fprintf(stderr, "sb: (%u,%u,%u) %s %u: handle %" PRIu64 " is no Howell form\n", S->n, S->k, q, what, idx, h);
        sb_rows_print("the store", &L);
        return 1;
    }
    const double tol = LGO_RTOL * fmax(1.0, lgo_vnorm(v, G.N));
    lgo_cx out[LGO_MAX_DIM];
    for (uint32_t r = 0; r < L.nrows; r++) {
        const lgo_lim_t g = sb_row_lim(&G, col, L.e[r], M);
        lgo_apply(&G, &g, v, out);
        if (!lgo_vequal(out, v, G.N, tol)) {
            fprintf(stderr, "sb: (%u,%u,%u) %s %u: row %u of the store at level %u does not fix the state\n", S->n, S->k, q, what,
                    idx, r, level);
            sb_rows_print("the store", &L);
            return 1;
        }
    }
    lgo_set_t B;
    lgo_set_init(&B, &G);
    lgo_stab(&G, v, &B);
    bool members = true;
    for (uint32_t r = 0; r < L.nrows && members; r++) {
        const lgo_lim_t g = sb_row_lim(&G, col, L.e[r], M);
        members = lgo_set_contains(&B, &g);
    }
    const uint64_t nb = (uint64_t)lgo_set_size(&B);
    uint64_t hb = 0;
    const int rc = sb_intern_brute(&B, level, col, q, &hb);
    lgo_set_free(&B);
    if (rc != 0 || !members || size != nb || hb != h) {
        fprintf(stderr, "sb: (%u,%u,%u) %s %u at level %u: rows in Stab(v) %s; |L| = %" PRIu64 ", |Stab(v)| = %" PRIu64
                        " by brute force; handle %" PRIu64 ", the brute-force form's %" PRIu64 "\n",
                S->n, S->k, q, what, idx, level, members ? "yes" : "NO", size, nb, h, hb);
        sb_rows_print("the store", &L);
        return 1;
    }
    R->oracle++;
    R->elements += nb;
    return 0;
}

/*
 * The store h at level against a fixture's rows (nrows rows of M + 1 lanes in lgm3_u8 from off, digit j
 * on the oracle's set j, the phase last), byte for byte.
 */
static int
sb_record_rows(const lgs_session_t *S, uint64_t h, uint32_t level, uint32_t nrows, uint32_t off, const char *what, uint32_t idx,
               sb_run_t *R)
{
    lgo_group_t G;
    lgo_group_init(&G, (int)(S->n - level), (int)S->k, (int)S->q, false);
    int col[LGO_MAX_SETS];
    if (sb_columns(S, level, &G, col)) return 1;
    const uint32_t M = glimdd_level_M(level);
    for (uint32_t c = 0; c < M; c++) test_assert(col[c] == (int)c);
    sb_rows_t L;
    if (sb_load(h, level, &L)) return 1;
    bool same = L.nrows == nrows;
    for (uint32_t r = 0; r < nrows && same; r++)
        for (uint32_t c = 0; c <= M && same; c++) same = L.e[r][c] == lgm3_u8[off + r * (M + 1) + c];
    if (!same) {
        fprintf(stderr, "sb: (%u,%u,%u) %s %u: the store at level %u is not the record's (%u rows)\n", S->n, S->k, S->q, what, idx, level,
                nrows);
        sb_rows_print("the library's", &L);
        fprintf(stderr, "   the record's:");
        for (uint32_t r = 0; r < nrows; r++) {
            fprintf(stderr, " [");
            for (uint32_t c = 0; c <= M; c++) fprintf(stderr, c == 0 ? "%u" : ",%u", (unsigned)lgm3_u8[off + r * (M + 1) + c]);
            fprintf(stderr, "]");
        }
        fprintf(stderr, "\n");
        return 1;
    }
    R->records++;
    R->rows += nrows;
    return 0;
}

/* |b> (x) w on m + 1 qubits, w on m, in the oracle's order: the new qubit is the top one. */
static void
sb_dead_state(const lgo_cx *w, uint32_t m, bool one, lgo_cx *out)
{
    const uint32_t N = UINT32_C(1) << m;
    memset(out, 0, 2 * (size_t)N * sizeof(lgo_cx));
    memcpy(out + (one ? N : 0), w, (size_t)N * sizeof(lgo_cx));
}

/*
 * What sb2 and sb7 must visit, counted from the fixtures' records alone, so that a loop that stops early
 * fails: each node lifted by one and by two levels where it has them; of those, the lifts at k = 0 of a
 * store with rows (a new root cell each); and each node read at its level and at each level above, with
 * two labels each.
 */
static void
sb_visits(uint64_t *lifts, uint64_t *k0_roots, uint64_t *edges)
{
    *lifts = *k0_roots = *edges = 0;
    for (uint32_t c = 0; c < LGM3_N_CELL; c++) {
        const lgm3_cell_t *cell = &lgm3_cell[c];
        for (uint32_t i = 0; i < cell->nnode; i++) {
            const lgm3_node_t *rec = &lgm3_node[cell->node + i];
            const uint64_t r = rec->var < 2 ? rec->var : 2;
            *lifts += r;
            if (cell->k == 0 && rec->nrows > 0) *k0_roots += r;
            *edges += 2 * ((uint64_t)rec->var + 1);
        }
    }
}

/* Each cell of the fixtures in a session of its own, fn on its nodes; with dual storage on in the arm that asks. */
static int
sb_cells(int (*fn)(const lgs_session_t *), sb_run_t *R, bool dual, const char *part)
{
    for (uint32_t c = 0; c < LGM3_N_CELL; c++) {
        R->cell = &lgm3_cell[c];
        R->ci = c;
        lgs_session_t S = sb_cell_session(R->cell, fn, R);
        S.dual = dual;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "%s: cell (n, k, q) = (%u, %u, %u)%s\n", part, R->cell->n, R->cell->k, R->cell->q,
                    dual ? ", dual storage on" : "");
            return 1;
        }
    }
    return 0;
}

/* --- The corpus (design 7.3; step T5) ------------------------------------------------------------- */

/*
 * The states of limdd_gen_oracle_m3.h's corpus, built by BD1, on the cells of sb_corpus_cells: SB1 and SB5 read the
 * stores of every node they reach (design 7.1, the corpus at T5). A session on exact weights takes the corpus's
 * exact states, one on floats (q = 3) every state.
 */
typedef struct {
    uint32_t n, k, q;
} sb_ccell_t;

static const sb_ccell_t sb_corpus_cells[] = {
    { 2, 0, 2 }, { 2, 1, 2 }, { 2, 1, 8 }, { 3, 0, 1 }, { 3, 0, 2 }, { 3, 1, 2 }, { 3, 2, 2 }, { 3, 0, 4 }, { 3, 1, 4 },
    { 3, 0, 8 }, { 3, 1, 8 }, { 3, 0, 3 }, { 3, 1, 3 }, { 3, 2, 3 }, { 4, 0, 2 }, { 4, 1, 2 }, { 4, 0, 4 },
};

#define SB_NCCELL (sizeof(sb_corpus_cells) / sizeof(sb_corpus_cells[0]))

/* A value of the corpus as a weight of the session's table: exact on qisq2, else its double, 0 within 1e-12. */
static EVBDD_WGT
sb_q8_weight(bool exact, lgq8_t x, lgo_cx z)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        if (!exact) {
            fprintf(stderr, "sb_q8_weight: a value outside Q(zeta_8) asked for on exact weights\n");
            exit(1);
        }
        long num[4];
        unsigned long den[4];
        lgq8_qisq2(x, num, den);
        return qisq2_lookup(num[0], den[0], num[1], den[1], num[2], den[2], num[3], den[3]);
    }
    if (hypot(z.re, z.im) < 1e-12) return EVBDD_ZERO;
    return complex_lookup(z.re, z.im);
}

/* BD1's callback on a state of the corpus: the weight looked up at the leaf; bit j of y is qubit j, which lgs_rev turns round. */
typedef struct {
    const lgc_state_t *s;
    uint32_t n;
} sb_corpus_ctx_t;

static EVBDD_WGT
sb_corpus_fn(uint64_t y, void *ctx)
{
    const sb_corpus_ctx_t *c = (const sb_corpus_ctx_t *)ctx;
    const uint64_t yo = lgs_rev(y, c->n);
    return sb_q8_weight(c->s->exact, c->s->a[yo], c->s->z[yo]);
}

/* The state's edge by BD1, which must denote its vector. */
static int
sb_corpus_edge(const lgs_session_t *S, const lgc_state_t *s, LIMDD *e)
{
    sb_corpus_ctx_t c = { s, S->n };
    *e = glimdd_from_amps(sb_corpus_fn, &c);
    const uint32_t N = UINT32_C(1) << S->n;
    for (uint64_t y = 0; y < N; y++) {
        const lgo_cx a = lgs_amp(*e, S->n, y);
        if (!lgo_ceq(a, s->z[y], 1e-9 * fmax(1.0, lgo_vnorm(s->z, N)))) {
            fprintf(stderr, "sb: (%u,%u,%u) corpus state (%s): amplitude %" PRIu64 " of the edge is %.12g%+.12gi, the state's %.12g%+.12gi\n", S->n,
                    S->k, S->q, s->family, y, a.re, a.im, s->z[y].re, s->z[y].im);
            return 1;
        }
    }
    return 0;
}

/* The distinct nodes an edge reaches, children first, appended to a list the session keeps. */
typedef struct {
    LIMDD_TARG *t;
    size_t n, cap;
} sb_nodes_t;

static bool
sb_nodes_has(const sb_nodes_t *L, LIMDD_TARG t)
{
    for (size_t i = 0; i < L->n; i++)
        if (L->t[i] == t) return true;
    return false;
}

static int
sb_nodes_walk(sb_nodes_t *L, LIMDD e)
{
    if (limdd_edge_is_zero(e)) return 0;
    const LIMDD_TARG t = limdd_target(e);
    if (t == LIMDD_TERMINAL || sb_nodes_has(L, t)) return 0;
    if (sb_nodes_walk(L, limdd_node_low(t)) || sb_nodes_walk(L, limdd_node_high(t))) return 1;
    if (L->n == L->cap) {
        L->cap = L->cap == 0 ? 64 : 2 * L->cap;
        L->t = (LIMDD_TARG *)realloc(L->t, L->cap * sizeof(LIMDD_TARG));
        test_assert(L->t != NULL);
    }
    L->t[L->n++] = t;
    return 0;
}

/* The state of the node t at var on its n - var qubits, read through (I, t) with the qubits above var 0. */
static void
sb_node_vec(const lgs_session_t *S, LIMDD_TARG t, lgo_cx *v)
{
    const uint32_t m = S->n - limdd_node_var(t);
    const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, t);
    for (uint64_t y = 0; y < (UINT64_C(1) << m); y++) v[y] = lgs_amp(e, S->n, y);
}

/* Every node the corpus of the session's cell reaches, built by BD1, children first; the states' edges too. */
static int
sb_corpus_nodes(const lgs_session_t *S, sb_nodes_t *L, LIMDD *roots, size_t *nroots)
{
    lgc_state_t *C = (lgc_state_t *)calloc(LGC_MAX_STATES, sizeof(lgc_state_t));
    test_assert(C != NULL);
    const size_t nc = lgc_corpus(S->n, S->seed, C);
    *nroots = 0;
    for (size_t i = 0; i < nc; i++) {
        if (S->backend == QISQ2_MAP && !C[i].exact) continue;
        LIMDD e;
        if (sb_corpus_edge(S, &C[i], &e) || sb_nodes_walk(L, e)) return 1;
        roots[(*nroots)++] = e;
    }
    free(C);
    return 0;
}

/* SB1 on the corpus: every node it reaches, glimdd_node_stab on each, and the oracle of sb_oracle on the node's state. */
static int
sb1_corpus_cell(const lgs_session_t *S)
{
    sb_run_t *R = (sb_run_t *)S->ctx;
    sb_nodes_t L;
    memset(&L, 0, sizeof(L));
    LIMDD roots[LGC_MAX_STATES];
    size_t nroots;
    if (sb_corpus_nodes(S, &L, roots, &nroots)) return 1;
    R->records += nroots;
    for (size_t i = 0; i < L.n; i++) {
        const LIMDD_TARG t = L.t[i];
        const uint32_t var = limdd_node_var(t);
        const bool kt0 = glimdd_tbit(t, 0);
        const uint64_t h = glimdd_node_stab(t);
        test_assert(!kt0 || h == GLIMDD_STAB_TRIVIAL);
        test_assert(limdd_node_stab_raw(t) == (kt0 ? 0 : h));
        lgo_cx v[LGO_MAX_DIM];
        sb_node_vec(S, t, v);
        if (sb_oracle(S, var, h, v, "sb1: corpus node", (uint32_t)i, R)) return 1;
        R->nodes++;
        if (kt0) R->kt0++;
        else if (h == GLIMDD_STAB_TRIVIAL) R->computed_trivial++;
    }
    free(L.t);
    return 0;
}

/* The cells of the corpus, each in a session of its own, fn on it; with dual storage on in the arm that asks. */
static int
sb_corpus_cells_run(int (*fn)(const lgs_session_t *), sb_run_t *R, bool dual, const char *part)
{
    for (uint32_t c = 0; c < SB_NCCELL; c++) {
        const sb_ccell_t *cc = &sb_corpus_cells[c];
        lgs_session_t S = lgs_session_of(cc->n, cc->k, cc->q, 8 % cc->q == 0 ? QISQ2_MAP : COMP_HASHMAP, fn);
        S.ctx = R;
        S.dual = dual;
        S.seed = UINT64_C(20261111500) + c;
        R->ci = c;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "%s: the corpus at (n, k, q) = (%u, %u, %u)%s\n", part, cc->n, cc->k, cc->q, dual ? ", dual storage on" : "");
            return 1;
        }
    }
    return 0;
}

/* --- sb1 ------------------------------------------------------------------------------------------ */

/*
 * Every node of every cell, built by hand: glimdd_node_stab on each, also where KT_0 holds (where a Debug
 * build computes the store to check the bit); the handle kept in node_stab but where KT_0 answers; its rows
 * the record's byte for byte; and the oracle of sb_oracle on the node's state.
 */
static int
sb1_cell(const lgs_session_t *S)
{
    sb_run_t *R = (sb_run_t *)S->ctx;
    sb_cell_t *C = sb_cell_new(R->cell);
    if (sb_build(C, S, true, true)) return 1;
    for (uint32_t i = 0; i < C->nnode; i++) {
        const lgm3_node_t *rec = &C->rec[i];
        const LIMDD_TARG t = C->t[i];
        const bool kt0 = glimdd_tbit(t, 0);
        const uint64_t h = glimdd_node_stab(t);
        test_assert(!kt0 || h == GLIMDD_STAB_TRIVIAL);
        test_assert(glimdd_node_stab(t) == h);
        /* KT_0 answers from the node itself, and such a node never writes node_stab (design 6.2). */
        test_assert(limdd_node_stab_raw(t) == (kt0 ? 0 : h));
        if (sb_record_rows(S, h, rec->var, rec->nrows, rec->rows, "sb1: node", i, R)) return 1;
        if (sb_oracle(S, rec->var, h, C->v[i], "sb1: node", i, R)) return 1;
        R->nodes++;
        if (kt0) R->kt0++;
        else if (h == GLIMDD_STAB_TRIVIAL) R->computed_trivial++;
    }
    free(C);
    return 0;
}

/*
 * exa:prop14-fails (a), (d) and (d'), literal: in G(0,2) the store of |1> is the row of -Z, [1, 1], where
 * the stabiliser of scalar 1 alone (the paper's) is trivial; in G(1,2) that of w = |01> + |10> + |11> is
 * the row of -Z_a Z_b CZ_ab, [1, 1, 1, 1] on the columns {0,1}, {0}, {1} and the phase; (d') has the
 * children of (d), so its store.
 */
static int
sb1_prop14_session(const lgs_session_t *S)
{
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    sb_rows_t L;
    if (S->n == 1) {
        const LIMDD_TARG t = limdd_makenode_flags(0, zero, one, glimdd_tflags(0, zero, one));
        if (sb_load(glimdd_node_stab(t), 0, &L)) return 1;
        test_assert(L.nrows == 1 && L.ncols == 2 && L.e[0][0] == 1 && L.e[0][1] == 1);
        /* By brute force: {I, -Z}, and {I} with scalar 1 alone. */
        lgo_group_t G;
        lgo_group_init(&G, 1, 0, 2, false);
        const lgo_cx v[2] = { { 0, 0 }, { 1, 0 } };
        lgo_set_t B, P;
        lgo_set_init(&B, &G);
        lgo_set_init(&P, &G);
        lgo_stab(&G, v, &B);
        lgo_stab_paper(&B, &P);
        const size_t nb = lgo_set_size(&B), np = lgo_set_size(&P);
        lgo_set_free(&B);
        lgo_set_free(&P);
        test_assert(nb == 2 && np == 1);
        return 0;
    }
    const LIMDD_TARG u1 = limdd_makenode_flags(1, zero, one, glimdd_tflags(1, zero, one));
    const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, u1);
    const LIMDD_TARG w = limdd_makenode_flags(0, lo, one, glimdd_tflags(0, lo, one));
    if (sb_load(glimdd_node_stab(w), 0, &L)) return 1;
    /* The columns of level 0 are {0,1}, {0}, {1} and the phase, and the one row is all ones. */
    test_assert(L.nrows == 1 && L.ncols == 4);
    glimdd_set_t a;
    glimdd_col_set(0, 0, &a);
    test_assert(a.r == 2 && a.a[0] == 0 && a.a[1] == 1);
    glimdd_col_set(0, 1, &a);
    test_assert(a.r == 1 && a.a[0] == 0);
    glimdd_col_set(0, 2, &a);
    test_assert(a.r == 1 && a.a[0] == 1);
    for (uint32_t c = 0; c < 4; c++) test_assert(L.e[0][c] == 1);
    return 0;
}

static int
sb1(void)
{
    sb_run_t R;
    memset(&R, 0, sizeof(R));
    if (sb_cells(sb1_cell, &R, false, "sb1")) return 1;
    test_assert(R.nodes == LGM3_N_NODE && R.records == LGM3_N_NODE && R.oracle == LGM3_N_NODE);
    printf("sb1: %" PRIu64 " nodes of %d cells built by hand, glimdd_node_stab on each: %" PRIu64 " answered by KT_0, %" PRIu64
           " computed trivial, the rest kept in node_stab; %" PRIu64 " rows equal to the records' byte for byte\n",
           R.nodes, LGM3_N_CELL, R.kt0, R.computed_trivial, R.rows);
    printf("sb1: on every node's state: a Howell form by its definition, each row fixing it and in Stab(v) with its phase,"
           " |L| = |Stab(v)| (%" PRIu64 " elements by brute force), and the brute-force form interned to the same handle\n",
           R.elements);
    lgs_session_t S = lgs_session_of(1, 0, 2, QISQ2_MAP, sb1_prop14_session);
    if (lgs_session_run(&S)) return 1;
    S = lgs_session_of(2, 1, 2, QISQ2_MAP, sb1_prop14_session);
    if (lgs_session_run(&S)) return 1;
    printf("sb1: exa:prop14-fails (a): the store of |1> in G(0,2) is -Z, [1, 1], not the trivial group of scalar 1;"
           " (d), (d'): that of |01> + |10> + |11> in G(1,2) is -Z_a Z_b CZ_ab, [1, 1, 1, 1]\n");
    sb_run_t C;
    memset(&C, 0, sizeof(C));
    if (sb_corpus_cells_run(sb1_corpus_cell, &C, false, "sb1")) return 1;
    test_assert(C.nodes > 0 && C.oracle == C.nodes);
    printf("sb1: the corpus (design 7.3) by BD1 on %u cells, %" PRIu64 " states: %" PRIu64 " nodes, glimdd_node_stab on each (%" PRIu64
           " answered by KT_0, %" PRIu64 " computed trivial), each store against the oracle on the node's state as above (%" PRIu64
           " elements by brute force)\n",
           (unsigned)SB_NCCELL, C.records, C.nodes, C.kt0, C.computed_trivial, C.elements);
    return 0;
}

/* --- sb2 ------------------------------------------------------------------------------------------ */

/* The level field of a root cell's word1 (src/qsylvan_glimdd_module.h). */
#define SB_ROOT_LEVEL(w1) (((w1) >> 55) & UINT64_C(0xff))
#define SB_ROOT_BIT       (UINT64_C(1) << 46)

/*
 * Each node lifted by one and by two levels, where it has them: glimdd_stab_at against the oracle on
 * |+>^r (x) v, and against the entry's extend; at k = 0 (with dual storage off) the lifted handle is a
 * new root cell over the same list, its level the only field changed (cor:lift0). Then the cell's
 * lgm3_lift records, byte for byte.
 */
static int
sb2_cell(const lgs_session_t *S)
{
    sb_run_t *R = (sb_run_t *)S->ctx;
    sb_cell_t *C = sb_cell_new(R->cell);
    if (sb_build(C, S, true, true)) return 1;
    for (uint32_t i = 0; i < C->nnode; i++) {
        const uint32_t var = C->rec[i].var, m = S->n - var;
        const LIMDD_TARG t = C->t[i];
        const uint64_t h = glimdd_node_stab(t);
        for (uint32_t r = 1; r <= 2 && r <= var; r++) {
            const uint32_t l = var - r;
            const uint64_t hl = glimdd_stab_at(l, t);
            test_assert(glimdd_stab_extend_diag(h, l, var) == hl);
            lgo_cx lv[LGO_MAX_DIM];
            lgo_lift(C->v[i], (int)m, (int)r, lv);
            if (sb_oracle(S, l, hl, lv, r == 1 ? "sb2: node lifted by 1" : "sb2: node lifted by 2", i, R)) return 1;
            R->lifts++;
            if (S->k == 0 && h != GLIMDD_STAB_TRIVIAL) {
                uint64_t w0, w1, x0, x1;
                glimdd_stab_cell(h, &w0, &w1);
                glimdd_stab_cell(hl, &x0, &x1);
                test_assert((w1 & SB_ROOT_BIT) != 0 && (x1 & SB_ROOT_BIT) != 0);
                test_assert(SB_ROOT_LEVEL(w1) == var && SB_ROOT_LEVEL(x1) == l);
                test_assert(x0 == w0 && (x1 & ~(UINT64_C(0xff) << 55)) == (w1 & ~(UINT64_C(0xff) << 55)));
                R->k0_roots++;
            }
        }
    }
    for (uint32_t j = 0; j < R->cell->nlift; j++) {
        const lgm3_lift_t *L = &lgm3_lift[R->cell->lift + j];
        test_assert(L->node >= 0 && (uint32_t)L->node < C->nnode && L->level < C->rec[L->node].var);
        const uint64_t hl = glimdd_stab_at(L->level, C->t[L->node]);
        if (sb_record_rows(S, hl, L->level, L->nrows, L->rows, "sb2: lift record", j, R)) return 1;
    }
    free(C);
    return 0;
}

/*
 * exa:cz, literal: in G(1,2), |+>|0> on qubits 0 and 1; the store of |0> at level 1 is Z_1, [1, 0], and
 * read at level 0 it is CZ_01 and Z_1. And rem:liftsize: in G(1,2) on 6 qubits, |000> on qubits 3 to 5
 * has the 6 rows of its free module at level 3, and each level it is lifted adds 3 rows, ctl_l(Z_i).
 */
static int
sb2_literal_session(const lgs_session_t *S)
{
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    if (S->n == 2) {
        const LIMDD_TARG t = limdd_makenode_flags(1, one, zero, glimdd_tflags(1, one, zero));
        sb_rows_t L, L0;
        if (sb_load(glimdd_node_stab(t), 1, &L)) return 1;
        test_assert(L.nrows == 1 && L.ncols == 2 && L.e[0][0] == 1 && L.e[0][1] == 0);
        if (sb_load(glimdd_stab_at(0, t), 0, &L0)) return 1;
        test_assert(L0.nrows == 2 && L0.ncols == 4);
        glimdd_set_t a, b;
        glimdd_col_set(0, 0, &a);
        glimdd_col_set(0, 2, &b);
        test_assert(a.r == 2 && a.a[0] == 0 && a.a[1] == 1 && b.r == 1 && b.a[0] == 1);
        const glimdd_dig_t cz[4] = { 1, 0, 0, 0 }, z1[4] = { 0, 0, 1, 0 };
        test_assert(memcmp(L0.e[0], cz, sizeof(cz)) == 0 && memcmp(L0.e[1], z1, sizeof(z1)) == 0);
        return 0;
    }
    test_assert(S->n == 6 && S->k == 1);
    LIMDD e = one;
    LIMDD_TARG t = LIMDD_TERMINAL;
    for (uint32_t var = 6; var-- > 3;) {
        t = limdd_makenode_flags(var, e, zero, glimdd_tflags(var, e, zero));
        e = limdd_bundle(LIMDD_LIM_IDENTITY, t);
    }
    for (uint32_t l = 3; l-- > 0;) {
        sb_rows_t L;
        if (sb_load(glimdd_stab_at(l + 1, t), l + 1, &L)) return 1;
        test_assert(L.nrows == 6 + 3 * (3 - (l + 1)));
        if (sb_load(glimdd_stab_at(l, t), l, &L)) return 1;
        test_assert(L.nrows == 6 + 3 * (3 - l));
        uint64_t size = 0;
        if (sb_howell_shape(&L, S->q, &size)) return 1;
    }
    return 0;
}

static int
sb2(void)
{
    sb_run_t R;
    memset(&R, 0, sizeof(R));
    if (sb_cells(sb2_cell, &R, false, "sb2")) return 1;
    uint64_t lifts = 0, k0_roots = 0, edges = 0;
    sb_visits(&lifts, &k0_roots, &edges);
    test_assert(R.records == LGM3_N_LIFT && R.lifts == lifts && R.k0_roots == k0_roots);
    printf("sb2: %" PRIu64 " lifts of the nodes by one and two levels: glimdd_stab_at = stab_extend of the node's store, and as"
           " sb1 against the oracle on |+>^r (x) v; %" PRIu64 " of them at k = 0 a new root cell over the node's list, only its level"
           " changed\n",
           R.lifts, R.k0_roots);
    printf("sb2: %" PRIu64 " lgm3_lift records, %" PRIu64 " rows, byte for byte\n", R.records, R.rows);
    lgs_session_t S = lgs_session_of(2, 1, 2, QISQ2_MAP, sb2_literal_session);
    if (lgs_session_run(&S)) return 1;
    S = lgs_session_of(6, 1, 2, QISQ2_MAP, sb2_literal_session);
    if (lgs_session_run(&S)) return 1;
    printf("sb2: exa:cz literal, the store of |0> lifted to CZ_01 and Z_1; rem:liftsize, |000> at k = 1 with 6 rows at its level"
           " and 3 more at each of the 3 levels above\n");
    return 0;
}

/* --- sb3 ------------------------------------------------------------------------------------------ */

/*
 * glimdd_stab_dead, both halves, as returned: for the leaf with |+> on the levels between (a trivial
 * store), at every level, and for every node w of the cell one level up, |0>|w> and |1>|w> against the
 * oracle. The lift of the same store at the same level comes in between, so that the kind of a cache key
 * is read: a lift, a dead low and a dead high store of one handle at one level are three stores.
 */
static int
sb3_cell(const lgs_session_t *S)
{
    sb_run_t *R = (sb_run_t *)S->ctx;
    sb_cell_t *C = sb_cell_new(R->cell);
    if (sb_build(C, S, true, true)) return 1;
    lgo_cx w[LGO_MAX_DIM], d[LGO_MAX_DIM];
    for (uint32_t l = 0; l < S->n; l++) {
        const uint32_t m = S->n - l - 1;
        for (uint32_t y = 0; y < (UINT32_C(1) << m); y++) w[y] = lgo_c(1.0, 0.0);
        const uint64_t s = glimdd_stab_at(l + 1, LIMDD_TERMINAL);
        test_assert(s == GLIMDD_STAB_TRIVIAL);
        for (int b = 0; b < 2; b++) {
            const uint64_t h = glimdd_stab_dead(l, s, b != 0);
            sb_dead_state(w, m, b != 0, d);
            if (sb_oracle(S, l, h, d, b ? "sb3: |1> (x) |+...+>" : "sb3: |0> (x) |+...+>", l, R)) return 1;
            R->dead++;
        }
    }
    for (uint32_t i = 0; i < C->nnode; i++) {
        const uint32_t var = C->rec[i].var, m = S->n - var;
        if (var == 0) continue;
        const LIMDD_TARG t = C->t[i];
        const uint64_t s = glimdd_node_stab(t);
        /* In turn the lift first, then |0>|w> and |1>|w>; or |1>|w>, |0>|w> and the lift last. */
        const bool lift_first = i % 2 == 0;
        uint64_t lift = lift_first ? glimdd_stab_lift1(s, var - 1) : 0;
        for (int b = 0; b < 2; b++) {
            const bool low_dead = lift_first ? b != 0 : b == 0;
            const uint64_t h = glimdd_stab_dead(var - 1, s, low_dead);
            sb_dead_state(C->v[i], m, low_dead, d);
            if (sb_oracle(S, var - 1, h, d, low_dead ? "sb3: |1> (x) node" : "sb3: |0> (x) node", i, R)) return 1;
            R->dead++;
        }
        if (!lift_first) lift = glimdd_stab_lift1(s, var - 1);
        test_assert(lift == glimdd_stab_at(var - 1, t));
    }
    free(C);
    return 0;
}

static int
sb3(void)
{
    sb_run_t R;
    memset(&R, 0, sizeof(R));
    if (sb_cells(sb3_cell, &R, false, "sb3"))
        return 1;
    printf("sb3: %" PRIu64 " stores of glimdd_stab_dead as returned, |0> (x) w and |1> (x) w for w the leaf lifted to each level"
           " and each node of the fixtures, each as sb1 against the oracle on its state; the lift of the same store at the same"
           " level beside them\n",
           R.dead);
    return 0;
}

/* --- sb4 ------------------------------------------------------------------------------------------ */

/* What sb4 counted over its sessions. */
typedef struct {
    const lgm3_cell_t *cell;
    uint64_t nodes, kt_set, kt_unknown, dead, lifts;
} sb4_run_t;

static int
sb4_cell(const lgs_session_t *S)
{
    sb4_run_t *R = (sb4_run_t *)S->ctx;
    sb_cell_t *C = sb_cell_new(R->cell);
    if (sb_build(C, S, true, true)) return 1;
    /* Every record is a node of its own: the labels and children the test made are the records'. */
    test_assert(limdd_node_table_count() == C->nnode);

    const uint32_t k = C->k, kt_all = (UINT32_C(1) << (k + 1)) - 1, rho = UINT32_C(1) << (k + 1);
    for (uint32_t i = 0; i < C->nnode; i++) {
        const lgm3_node_t *rec = &C->rec[i];
        const uint32_t var = rec->var, m = C->n - var, f = C->flags[i];
        const LIMDD_TARG t = C->t[i];

        /* The flag word: the record's bit for bit, as the node keeps it; rho set and nothing above it. */
        if (f != rec->flags) {
            fprintf(stderr, "sb4: (%u,%u,%u) record %u at var %u: flag word %#x, the record's %#x\n", C->n, C->k, C->q, i, var, f,
                    (unsigned)rec->flags);
            return 1;
        }
        test_assert(limdd_node_flags(t) == f);
        test_assert((f & ~kt_all) == rho);
        /* TB1: at q = 1 every bit is known, since a clear one would imply nothing. */
        if (C->q == 1) test_assert((f & kt_all) == kt_all);
        for (uint32_t b = 0; b <= k + 2; b++) test_assert(glimdd_tbit(t, b) == (b > k || ((f >> b) & 1u) != 0));
        for (uint32_t b = 0; b <= k + 2; b++) test_assert(glimdd_tbit(LIMDD_TERMINAL, b));

        /* The node denotes what its record does. */
        if (sb_state_is(S, t, var, C->v[i], "the node", i)) return 1;

        /* Known-true bits: KT_i implies T_i (def:tbits, lem:trule). A clear bit is not read. */
        bool T[SB_MAX_BITS];
        sb_oracle_tbits(m, k, C->q, C->v[i], T);
        test_assert(T[k + 1]);
        for (uint32_t b = 0; b <= k; b++) {
            if (((f >> b) & 1u) != 0) {
                if (!T[b]) {
                    fprintf(stderr, "sb4: (%u,%u,%u) record %u at var %u: KT_%u is set, and a label of D_%d other than I fixes the node\n",
                            C->n, C->k, C->q, i, var, b, (int)k - (int)b);
                    return 1;
                }
                R->kt_set++;
            } else if (T[b]) {
                R->kt_unknown++;
            }
        }
        /* lem:tlift: for q >= 2 a node with a zero edge has no T_i with i <= k, so TB2 knows all it can. */
        if (C->q >= 2 && (limdd_edge_is_zero(C->low[i]) || limdd_edge_is_zero(C->high[i]))) {
            for (uint32_t b = 0; b <= k; b++) test_assert(!T[b]);
            R->dead++;
        }
        R->nodes++;
    }

    /*
     * lem:tlift: a lift keeps every T_i. By the oracle on |+> (x) v, and in the code: the node made by
     * hand with both edges (I, t) one level up, which MakeEdge would skip, has t's flag word.
     */
    for (uint32_t i = 0; i < C->nnode; i++) {
        const uint32_t var = C->rec[i].var, m = C->n - var;
        if (var == 0) continue;
        bool T[SB_MAX_BITS], TL[SB_MAX_BITS];
        lgo_cx lv[LGO_MAX_DIM];
        sb_oracle_tbits(m, k, C->q, C->v[i], T);
        lgo_lift(C->v[i], (int)m, 1, lv);
        sb_oracle_tbits(m + 1, k, C->q, lv, TL);
        for (uint32_t b = 0; b <= k + 1; b++) test_assert(TL[b] == T[b]);
        const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, C->t[i]);
        const uint32_t fu = glimdd_tflags(var - 1, e, e);
        if (fu != C->flags[i]) {
            fprintf(stderr, "sb4: (%u,%u,%u) record %u at var %u: the lift's flag word %#x, the node's %#x\n", C->n, C->k, C->q, i, var,
                    fu, C->flags[i]);
            return 1;
        }
        const LIMDD_TARG u = limdd_makenode_flags(var - 1, e, e, fu);
        test_assert(limdd_node_flags(u) == fu);
        if (sb_state_is(S, u, var - 1, lv, "the lift", i)) return 1;
        R->lifts++;
    }
    free(C);
    return 0;
}

/*
 * cor:onechild, literal: in G(1,q), w0 = |0> + 2|1> and w1 = |0>, L_1 = I, the node
 * v = |0>|w0> + |1>|w1> = |00> + 2|01> + |10>. T_0(w0) holds, yet CZ fixes v at q = 2, and CS, CS^2
 * and CS^3 do at q = 4, as v has no amplitude on |11>. So one trivial child does not make a trivial
 * node at k >= 1, and the rule must leave KT_0(v) clear; it sets KT_1(v), from T_1 of w0 with T_2 of w1.
 */
static int
sb4_onechild_session(const lgs_session_t *S)
{
    test_assert(S->n == 2 && S->k == 1 && (S->q == 2 || S->q == 4));
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    const LIMDD two = limdd_bundle(glimdd_lim_scalar(qisq2_lookup(2, 1, 0, 1, 0, 1, 0, 1)), LIMDD_TERMINAL);
    const LIMDD_TARG w0 = limdd_makenode_flags(1, one, two, glimdd_tflags(1, one, two));
    const LIMDD_TARG w1 = limdd_makenode_flags(1, one, zero, glimdd_tflags(1, one, zero));
    const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, w0), hi = limdd_bundle(LIMDD_LIM_IDENTITY, w1);
    const LIMDD_TARG v = limdd_makenode_flags(0, lo, hi, glimdd_tflags(0, lo, hi));

    test_assert(glimdd_tbit(w0, 0) && glimdd_tbit(w0, 1));
    test_assert(!glimdd_tbit(w1, 0) && !glimdd_tbit(w1, 1));
    /* The one-bit rule, KT_0(w0) or KT_0(w1), would set it. */
    test_assert(!glimdd_tbit(v, 0) && glimdd_tbit(v, 1));
    test_assert(!limdd_node_stab_is_trivial(v) && !limdd_group->trivially_trivial(0, lo, hi));

    /* The oracle: the state, T_0(w0), and the controlled phases in L(v). */
    const lgo_cx want[4] = { { 1, 0 }, { 2, 0 }, { 1, 0 }, { 0, 0 } };
    if (sb_state_is(S, v, 0, want, "cor:onechild's node", 0)) return 1;
    const lgo_cx w0v[2] = { { 1, 0 }, { 2, 0 } };
    bool T0[SB_MAX_BITS], Tv[SB_MAX_BITS];
    sb_oracle_tbits(1, 1, S->q, w0v, T0);
    sb_oracle_tbits(2, 1, S->q, want, Tv);
    test_assert(T0[0] && !Tv[0] && Tv[1]);
    lgo_group_t G;
    lgo_group_init(&G, 2, 1, (int)S->q, false);
    lgo_set_t L;
    lgo_set_init(&L, &G);
    lgo_stab(&G, want, &L);
    const int both[2] = { 0, 1 };
    const int j = lgo_set_index(&G, both, 2);
    test_assert(j >= 0);
    for (uint32_t p = 1; p < S->q; p++) {
        uint8_t d[LGO_MAX_SETS];
        memset(d, 0, sizeof(d));
        d[j] = (uint8_t)p;
        const lgo_lim_t g = lgo_lim_make(&G, 0, d, lgo_c(1.0, 0.0));
        test_assert(lgo_set_contains(&L, &g));
    }
    lgo_set_free(&L);
    return 0;
}

static int
sb4(void)
{
    sb4_run_t R;
    memset(&R, 0, sizeof(R));
    uint32_t cells[3] = { 0, 0, 0 };    /* sessions on exact weights, on floats, at q = 1 */
    for (int c = 0; c < LGM3_N_CELL; c++) {
        R.cell = &lgm3_cell[c];
        lgs_session_t S = sb_cell_session(R.cell, sb4_cell, &R);
        if (lgs_session_run(&S)) {
            fprintf(stderr, "sb4: cell (n, k, q) = (%u, %u, %u)\n", R.cell->n, R.cell->k, R.cell->q);
            return 1;
        }
        cells[S.backend == QISQ2_MAP ? 0 : 1]++;
        if (R.cell->q == 1) cells[2]++;
    }
    test_assert(R.nodes == LGM3_N_NODE);
    printf("sb4: %d cells (%u on exact weights, %u on floats, %u at q = 1), %" PRIu64 " nodes built by hand: each flag word the"
           " record's bit for bit, rho set, every KT_i set at q = 1, each state the record's\n",
           LGM3_N_CELL, cells[0], cells[1], cells[2], R.nodes);
    printf("sb4: %" PRIu64 " known-true bits, each T_i by lgo_tbits; %" PRIu64 " T_i the rule leaves unknown; %" PRIu64
           " nodes with a zero edge at q >= 2, none with a T_i; %" PRIu64 " lifts by one level with the T_i of their states,"
           " and as nodes made by hand with the flag word of the node they lift\n",
           R.kt_set, R.kt_unknown, R.dead, R.lifts);
    for (uint32_t q = 2; q <= 4; q += 2) {
        lgs_session_t S = lgs_session_of(2, 1, q, QISQ2_MAP, sb4_onechild_session);
        if (lgs_session_run(&S)) return 1;
    }
    printf("sb4: cor:onechild at q = 2 and q = 4: KT_0 of |0>|w0> + |1>|w1> clear while KT_0(w0) is set, and CZ, or CS, CS^2"
           " and CS^3, in its stabiliser\n");
    return 0;
}

/* --- sb5 ------------------------------------------------------------------------------------------ */

static int sb5_corpus(void);

/* Copies the rows of a form in the innermost open frame to out, at a level. */
static void
sb_rows_of(const glimdd_mat_t *H, uint32_t level, sb_rows_t *out)
{
    memset(out, 0, sizeof(*out));
    out->level = level;
    out->ncols = H->ncols;
    out->nrows = H->nrows;
    for (uint32_t i = 0; i < H->nrows; i++) memcpy(out->e[i], glimdd_mat_row(H, i), (size_t)H->ncols * sizeof(glimdd_dig_t));
}

/*
 * ST6, the note's prop:support as a recursion, row by row: E(v) = A_0 E(w0) + A_1 E(w1) at var, a zero
 * edge's term left out, both read at var + 1. A_0 e = node_map(var, e, 0) keeps e on the sets without var
 * and its phase; A_1 e = node_map(var, e, e'), e' being e with its top block cleared, also puts e's
 * digit on b onto {var} u b and e's phase onto {var}. The high label drops out: a diagonal label does not
 * change the support. One Howell form.
 */
static int
sb_e_node(uint32_t var, const sb_rows_t *e0, const sb_rows_t *e1, sb_rows_t *out)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t Mc = glimdd_level_M(var + 1), Tc = glimdd_level_T(var + 1), nc = glimdd_level_M(var) + 1;
    test_assert(nc <= SB_MAX_LANES);
    test_assert(e0 == NULL || (e0->level == var + 1 && e0->ncols == Mc + 1));
    test_assert(e1 == NULL || (e1->level == var + 1 && e1->ncols == Mc + 1));
    const uint32_t n0 = e0 == NULL ? 0 : e0->nrows, n1 = e1 == NULL ? 0 : e1->nrows;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t H = glimdd_mat_alloc(n0 + n1 + nc, nc);
    glimdd_dig_t *const zero = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)(Mc + 1) * sizeof(glimdd_dig_t));
    glimdd_dig_t *const low = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)(Mc + 1) * sizeof(glimdd_dig_t));
    memset(zero, 0, (size_t)(Mc + 1) * sizeof(glimdd_dig_t));
    for (uint32_t i = 0; i < n0; i++) xel_node_row(Z, var, e0->e[i], zero, glimdd_mat_row(&H, H.nrows++));
    for (uint32_t i = 0; i < n1; i++) {
        memcpy(low, e1->e[i], (size_t)(Mc + 1) * sizeof(glimdd_dig_t));
        memset(low, 0, (size_t)Tc * sizeof(glimdd_dig_t));
        xel_node_row(Z, var, e1->e[i], low, glimdd_mat_row(&H, H.nrows++));
    }
    glimdd_howell(Z, &H);
    sb_rows_of(&H, var, out);
    glimdd_scratch_close(f);
    return 0;
}

/* E of the leaf, at level n: the span of e() = (1), one lane, the phase. */
static int
sb_e_leaf(uint32_t n, sb_rows_t *out)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t H = glimdd_mat_alloc(2, 1);
    glimdd_mat_row(&H, 0)[0] = 1;
    H.nrows = 1;
    glimdd_howell(&glimdd_session.Z, &H);
    sb_rows_of(&H, n, out);
    glimdd_scratch_close(f);
    return 0;
}

/* E(v) of prop:support from its definition: the span of e(y) = (1, (y^a)_a) over the support of v, v on the qubits of a level. */
static int
sb_e_support(const lgs_session_t *S, uint32_t level, const lgo_cx *v, sb_rows_t *out)
{
    const uint32_t m = S->n - level, M = glimdd_level_M(level), nc = M + 1, N = UINT32_C(1) << m;
    test_assert(nc <= SB_MAX_LANES);
    uint32_t mask[SB_MAX_LANES];
    for (uint32_t c = 0; c < M; c++) {
        glimdd_set_t a;
        glimdd_col_set(level, c, &a);
        mask[c] = 0;
        for (uint32_t i = 0; i < a.r; i++) mask[c] |= lgo_qubit_bit((int)m, (int)(a.a[i] - level));
    }
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t H = glimdd_mat_alloc(N + nc, nc);
    for (uint32_t y = 0; y < N; y++) {
        if (lgo_cnorm2(v[y]) == 0) continue;
        glimdd_dig_t *const r = glimdd_mat_row(&H, H.nrows++);
        for (uint32_t c = 0; c < M; c++) r[c] = (y & mask[c]) == mask[c];
        r[M] = 1;
    }
    glimdd_howell(&glimdd_session.Z, &H);
    sb_rows_of(&H, level, out);
    glimdd_scratch_close(f);
    return 0;
}

/* E = L^perp of a store's rows, by M2's glimdd_hdual on the level's full layout. */
static int
sb_dual(const sb_rows_t *L, sb_rows_t *out)
{
    const uint32_t nc = L->ncols;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t A = glimdd_mat_alloc(L->nrows, nc), D = glimdd_mat_alloc(nc, nc);
    for (uint32_t i = 0; i < L->nrows; i++) memcpy(glimdd_mat_row(&A, i), L->e[i], (size_t)nc * sizeof(glimdd_dig_t));
    A.nrows = L->nrows;
    glimdd_hdual(&glimdd_session.Z, &A, nc, &D);
    sb_rows_of(&D, L->level, out);
    glimdd_scratch_close(f);
    return 0;
}

/* The rows a handle stores, E's for a dual one (glimdd_stab_load), and whether it has fibres. */
static int
sb_load_raw(uint64_t h, uint32_t level, sb_rows_t *out)
{
    const uint32_t nc = glimdd_level_M(level) + 1;
    test_assert(nc <= SB_MAX_LANES);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t R = glimdd_mat_alloc(nc, nc);
    uint32_t t = 0;
    glimdd_xel_t *fib = NULL;
    glimdd_stab_load(h, level, GLIMDD_CMAP_FULL, &R, &t, &fib);
    sb_rows_of(&R, level, out);
    glimdd_scratch_close(f);
    test_assert(t == 0 && fib == NULL);
    return 0;
}

/* The digests of sb5's first arm, by node of the fixtures, against which the second arm's are compared. */
static uint64_t sb5_digest[LGM3_N_NODE];

/* E of a node's child, read at level: the child's E lifted by the levels its edge skips (E of |+> (x) w is A_0 E(w) + A_1 E(w)). */
static int
sb5_child_e(const sb_cell_t *C, const sb_rows_t *E, const sb_rows_t *leaf, int16_t r, uint32_t level, sb_rows_t *out)
{
    const sb_rows_t *src = r == LGM3_LEAF ? leaf : &E[r];
    *out = *src;
    for (uint32_t j = src->level; j-- > level;) {
        sb_rows_t up;
        if (sb_e_node(j, out, out, &up)) return 1;
        *out = up;
    }
    (void)C;
    return 0;
}

/*
 * SB5: on every node built by hand, E by the recursion against glimdd_hdual of the store's rows, and
 * against E from the support of the node's state. The arm with dual storage on: every store and every
 * lift record through load_primal as the records have them; a dual handle's stored rows E's own; the
 * nodes' digests those of the first arm.
 */
static int
sb5_cell(const lgs_session_t *S)
{
    sb_run_t *R = (sb_run_t *)S->ctx;
    sb_cell_t *C = sb_cell_new(R->cell);
    if (sb_build(C, S, true, true)) return 1;
    sb_rows_t *E = (sb_rows_t *)calloc(C->nnode, sizeof(sb_rows_t));
    sb_rows_t *leaf = (sb_rows_t *)calloc(1, sizeof(sb_rows_t));
    test_assert(E != NULL && leaf != NULL);
    if (sb_e_leaf(S->n, leaf)) return 1;
    for (uint32_t i = 0; i < C->nnode; i++) {
        const lgm3_node_t *rec = &C->rec[i];
        const uint32_t var = rec->var;
        sb_rows_t e0, e1, L, D, Es;
        if (rec->low != LGM3_ZERO && sb5_child_e(C, E, leaf, rec->low, var + 1, &e0)) return 1;
        if (rec->high != LGM3_ZERO && sb5_child_e(C, E, leaf, rec->high, var + 1, &e1)) return 1;
        if (sb_e_node(var, rec->low != LGM3_ZERO ? &e0 : NULL, rec->high != LGM3_ZERO ? &e1 : NULL, &E[i])) return 1;
        const uint64_t h = glimdd_node_stab(C->t[i]);
        if (sb_load(h, var, &L) || sb_dual(&L, &D) || sb_e_support(S, var, C->v[i], &Es)) return 1;
        if (!sb_rows_eq(&D, &E[i]) || !sb_rows_eq(&Es, &E[i])) {
            fprintf(stderr, "sb5: (%u,%u,%u) record %u at var %u: E by the recursion, by glimdd_hdual of the store and by the"
                            " support differ\n", S->n, S->k, S->q, i, var);
            sb_rows_print("the recursion's", &E[i]);
            sb_rows_print("hdual of the store", &D);
            sb_rows_print("the support's", &Es);
            return 1;
        }
        R->e_nodes++;
        if (S->dual) {
            if (sb_record_rows(S, h, var, rec->nrows, rec->rows, "sb5: node, dual storage on", i, R)) return 1;
            const bool dual = h != GLIMDD_STAB_TRIVIAL && glimdd_stab_is_dual(h);
            if (dual) {
                sb_rows_t raw;
                if (sb_load_raw(h, var, &raw)) return 1;
                test_assert(sb_rows_eq(&raw, &E[i]));
                R->dual_handles++;
                R->dual_rows += raw.nrows;
            }
            /*
             * The node read one level up. With dual storage on ST2 takes the rows of every lift, whatever C is
             * (design 2.3): relevel would stop the run on a dual handle (D74), and only intern can tell whether
             * the rule says dual at the new level (D95). C, the rows with their pivot past the top block of var,
             * is empty at every level at k = 0 (cor:lift0).
             */
            if (var > 0) {
                const uint64_t hl = glimdd_stab_at(var - 1, C->t[i]);
                lgo_cx lv[LGO_MAX_DIM];
                lgo_lift(C->v[i], (int)(S->n - var), 1, lv);
                if (sb_oracle(S, var - 1, hl, lv, "sb5: node lifted by 1, dual storage on", i, R)) return 1;
                uint32_t nc = 0;
                for (uint32_t r = 0; r < L.nrows; r++) nc += sb_pivot(L.e[r], L.ncols) >= glimdd_level_T(var);
                R->dual_lifts += dual;
                R->dual_lifts_c_empty += dual && nc == 0;
                R->dual_lifts_c_empty_k1 += dual && nc == 0 && S->k >= 1;
            }
        }
        const uint64_t dg = lgs_digest(limdd_bundle(LIMDD_LIM_IDENTITY, C->t[i]));
        if (!S->dual) sb5_digest[R->cell->node + i] = dg;
        else test_assert(sb5_digest[R->cell->node + i] == dg);
        R->digests++;
    }
    if (S->dual) {
        for (uint32_t j = 0; j < R->cell->nlift; j++) {
            const lgm3_lift_t *Lr = &lgm3_lift[R->cell->lift + j];
            const uint64_t hl = glimdd_stab_at(Lr->level, C->t[Lr->node]);
            if (sb_record_rows(S, hl, Lr->level, Lr->nrows, Lr->rows, "sb5: lift record, dual storage on", j, R)) return 1;
            if (hl != GLIMDD_STAB_TRIVIAL && glimdd_stab_is_dual(hl)) R->dual_handles++;
        }
    }
    /* The steps of the session, whose counters started at 0 (T0's t0counters): ST2a relevels only with the flag off. */
    glimdd_stats_t st;
    glimdd_stats_read(&st);
    R->stab_lift += st.stab_lift;
    R->stab_relevel += st.stab_relevel;
    free(E);
    free(leaf);
    free(C);
    return 0;
}

/* The rows sb5's literal lifts read with dual storage off, by k, against which the arm with it on compares. */
static sb_rows_t sb5_lit_node[2], sb5_lit_lift[2];

/*
 * Lifts of a dual handle whose C is empty, literal (design 2.3). Two nodes made by hand whose stores intern
 * keeps as their duals when the flag is on (M2's rule, design 2.2: 2 ell(L) > (M_l + 1) Omega(q)), each read
 * one level up: at k = 0, |00> on qubits 1 and 2 of 3, whose rows Z_1 and Z_2 give 2 x 2 > 3; at k = 1, the
 * state of weight at most 1 on qubits 1 to 4 of 5, |0000> + |1000> + |0100> + |0010> + |0001>, fixed by the
 * controlled Z of each pair and by no Z_i, whose six rows all have a top digit, and 2 x 6 > 11. With the
 * flag off the lift is a relevel (ST2a); with it on it takes the rows and writes them as a store, which is
 * primal again at level 0. The rows are the same in both arms, and the oracle's on |+> (x) v; at k = 0 they
 * are Z_1 and Z_2 on level 0's columns {0}, {1}, {2} and the phase.
 */
static int
sb5_literal_session(const lgs_session_t *S)
{
    test_assert(S->k <= 1 && S->q == 2 && S->n == (S->k == 0 ? 3u : 5u));
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    const uint32_t m = S->n - 1;
    lgo_cx v[LGO_MAX_DIM];
    memset(v, 0, sizeof(v));
    LIMDD_TARG t;
    if (S->k == 0) {
        const LIMDD_TARG t2 = limdd_makenode_flags(2, one, zero, glimdd_tflags(2, one, zero));
        const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, t2);
        t = limdd_makenode_flags(1, lo, zero, glimdd_tflags(1, lo, zero));
        v[0] = lgo_c(1.0, 0.0);
    } else {
        /* s_j = |0> s_(j+1) + |1> z_(j+1) and z_j = |0> z_(j+1) on qubits j to 4; s_4 is |0> + |1>, the leaf read at level 4. */
        const LIMDD_TARG z4 = limdd_makenode_flags(4, one, zero, glimdd_tflags(4, one, zero));
        LIMDD s = one, z = limdd_bundle(LIMDD_LIM_IDENTITY, z4);
        t = LIMDD_TERMINAL;
        for (uint32_t j = 4; j-- > 1;) {
            t = limdd_makenode_flags(j, s, z, glimdd_tflags(j, s, z));
            s = limdd_bundle(LIMDD_LIM_IDENTITY, t);
            const LIMDD_TARG zj = limdd_makenode_flags(j, z, zero, glimdd_tflags(j, z, zero));
            z = limdd_bundle(LIMDD_LIM_IDENTITY, zj);
        }
        v[0] = lgo_c(1.0, 0.0);
        for (uint32_t i = 0; i < m; i++) v[UINT32_C(1) << i] = lgo_c(1.0, 0.0);
    }
    if (sb_state_is(S, t, 1, v, "sb5: the literal node", S->k)) return 1;
    test_assert(!glimdd_tbit(t, 0));
    const uint64_t h = glimdd_node_stab(t);
    sb_rows_t L1, L0;
    if (sb_load(h, 1, &L1)) return 1;
    test_assert(L1.nrows == (S->k == 0 ? 2u : 6u));
    for (uint32_t r = 0; r < L1.nrows; r++) test_assert(sb_pivot(L1.e[r], L1.ncols) < glimdd_level_T(1));
    test_assert(glimdd_stab_is_dual(h) == S->dual);

    glimdd_stats_t a, b;
    glimdd_stats_read(&a);
    const uint64_t h0 = glimdd_stab_at(0, t);
    glimdd_stats_read(&b);
    if (b.stab_lift - a.stab_lift != 1 || b.stab_relevel - a.stab_relevel != (S->dual ? 0u : 1u)
        || b.stab_store - a.stab_store != (S->dual ? 1u : 0u)) {
        fprintf(stderr, "sb5: k = %u, dual storage %s: the lift of the literal node counted stab_lift %" PRIu64 ", stab_relevel %" PRIu64
                        ", stab_store %" PRIu64 "; wanted 1, %u, %u\n",
                S->k, S->dual ? "on" : "off", b.stab_lift - a.stab_lift, b.stab_relevel - a.stab_relevel, b.stab_store - a.stab_store,
                S->dual ? 0u : 1u, S->dual ? 1u : 0u);
        return 1;
    }
    test_assert(!glimdd_stab_is_dual(h0));
    if (sb_load(h0, 0, &L0)) return 1;
    lgo_cx lv[LGO_MAX_DIM];
    lgo_lift(v, (int)m, 1, lv);
    sb_run_t R;
    memset(&R, 0, sizeof(R));
    if (sb_oracle(S, 1, h, v, "sb5: the literal node", S->k, &R)) return 1;
    if (sb_oracle(S, 0, h0, lv, "sb5: the literal node lifted by 1", S->k, &R)) return 1;
    if (S->k == 0) {
        const glimdd_dig_t z1[4] = { 0, 1, 0, 0 }, z2[4] = { 0, 0, 1, 0 };
        test_assert(L0.nrows == 2 && L0.ncols == 4 && memcmp(L0.e[0], z1, sizeof(z1)) == 0 && memcmp(L0.e[1], z2, sizeof(z2)) == 0);
    }
    if (!S->dual) {
        sb5_lit_node[S->k] = L1;
        sb5_lit_lift[S->k] = L0;
    } else {
        test_assert(sb_rows_eq(&L1, &sb5_lit_node[S->k]) && sb_rows_eq(&L0, &sb5_lit_lift[S->k]));
    }
    return 0;
}

static int
sb5(void)
{
    sb_run_t R;
    memset(&R, 0, sizeof(R));
    if (sb_cells(sb5_cell, &R, false, "sb5")) return 1;
    test_assert(R.e_nodes == LGM3_N_NODE && R.dual_handles == 0);
    printf("sb5: %" PRIu64 " nodes built by hand: E by the recursion of prop:support (ST6) = glimdd_hdual of the store's rows ="
           " E from the support of the node's state\n",
           R.e_nodes);
    sb_run_t D;
    memset(&D, 0, sizeof(D));
    if (sb_cells(sb5_cell, &D, true, "sb5")) return 1;
    test_assert(D.e_nodes == LGM3_N_NODE && D.records == LGM3_N_NODE + LGM3_N_LIFT && D.digests == LGM3_N_NODE);
    /* The arm proves something only if intern kept some stores as their duals, and some of them were lifted with C empty. */
    test_assert(D.dual_handles > 0 && D.dual_lifts_c_empty > 0);
    /* With the flag on no lift relevels (design 2.3), though lifts ran. */
    test_assert(D.stab_lift > 0 && D.stab_relevel == 0);
    printf("sb5: with dual storage on: the same E checks; %" PRIu64 " stores and lifts through load_primal as the records have"
           " them, %" PRIu64 " handles kept as duals, whose %" PRIu64 " stored rows are E; the %" PRIu64 " nodes' digests those"
           " of the arm with it off\n",
           D.records, D.dual_handles, D.dual_rows, D.digests);
    /* A lift counts at a miss of the cache, whose slots follow the handles' buckets: that some ran is asserted, not how many. */
    printf("sb5: with dual storage on, every node read one level up against the oracle, %" PRIu64 " of them dual handles, %" PRIu64
           " with C empty (%" PRIu64 " at k = 1); lifts in the arm and no relevel\n",
           D.dual_lifts, D.dual_lifts_c_empty, D.dual_lifts_c_empty_k1);
    for (int arm = 0; arm < 2; arm++) {
        for (uint32_t k = 0; k <= 1; k++) {
            lgs_session_t S = lgs_session_of(k == 0 ? 3 : 5, k, 2, QISQ2_MAP, sb5_literal_session);
            S.dual = arm == 1;
            if (lgs_session_run(&S)) {
                fprintf(stderr, "sb5: the literal lift at k = %u, dual storage %s\n", k, arm ? "on" : "off");
                return 1;
            }
        }
    }
    printf("sb5: literal lifts of a dual handle with C empty, |00> at k = 0 and the state of weight at most 1 on four qubits at"
           " k = 1: one store written and no relevel with dual storage on, a relevel with it off, the same rows in both arms and"
           " the oracle's\n");
    return sb5_corpus();
}

/*
 * SB5 on the corpus (step T5). Each cell twice, with dual storage off and on: for every node the corpus reaches, E by
 * the recursion of ST6 from its children's E, memoised by node within the session, a child's E lifted over the
 * levels its edge skips, against glimdd_hdual of the store's rows and against E from the support of the node's
 * state; and across the arms, by the walk's order, which follows the structure, the states' digests and every node's
 * rows through load_primal equal.
 */
#define SB5C_MAX_NODES 1024

typedef struct {
    uint64_t root[SB_NCCELL][LGC_MAX_STATES];
    uint64_t rows[SB_NCCELL][SB5C_MAX_NODES];
    uint32_t nroots[SB_NCCELL], nnodes[SB_NCCELL];
} sb5c_t;

static sb5c_t *sb5c;

static uint64_t
sb5c_rows_hash(const sb_rows_t *L)
{
    uint64_t h = lgs_hash(L->level, L->nrows);
    for (uint32_t i = 0; i < L->nrows; i++)
        for (uint32_t c = 0; c < L->ncols; c++) h = lgs_hash(h, L->e[i][c]);
    return h;
}

static int
sb5_corpus_cell(const lgs_session_t *S)
{
    sb_run_t *R = (sb_run_t *)S->ctx;
    const uint32_t ci = R->ci;
    sb_nodes_t L;
    memset(&L, 0, sizeof(L));
    LIMDD roots[LGC_MAX_STATES];
    size_t nroots;
    if (sb_corpus_nodes(S, &L, roots, &nroots)) return 1;
    test_assert(L.n <= SB5C_MAX_NODES);
    sb_rows_t *E = (sb_rows_t *)calloc(L.n + 1, sizeof(sb_rows_t));
    test_assert(E != NULL);
    sb_rows_t *leaf = &E[L.n];
    if (sb_e_leaf(S->n, leaf)) return 1;
    for (size_t i = 0; i < L.n; i++) {
        const LIMDD_TARG t = L.t[i];
        const uint32_t var = limdd_node_var(t);
        sb_rows_t ec[2];
        bool live[2];
        for (int side = 0; side < 2; side++) {
            const LIMDD c = side == 0 ? limdd_node_low(t) : limdd_node_high(t);
            live[side] = !limdd_edge_is_zero(c);
            if (!live[side]) continue;
            const LIMDD_TARG u = limdd_target(c);
            size_t j = 0;
            while (u != LIMDD_TERMINAL && L.t[j] != u) j++;
            ec[side] = u == LIMDD_TERMINAL ? *leaf : E[j];
            for (uint32_t l = ec[side].level; l-- > var + 1;) {
                sb_rows_t up;
                if (sb_e_node(l, &ec[side], &ec[side], &up)) return 1;
                ec[side] = up;
            }
        }
        if (sb_e_node(var, live[0] ? &ec[0] : NULL, live[1] ? &ec[1] : NULL, &E[i])) return 1;
        const uint64_t h = glimdd_node_stab(t);
        sb_rows_t Lr, D, Es;
        lgo_cx v[LGO_MAX_DIM];
        sb_node_vec(S, t, v);
        if (sb_load(h, var, &Lr) || sb_dual(&Lr, &D) || sb_e_support(S, var, v, &Es)) return 1;
        if (!sb_rows_eq(&D, &E[i]) || !sb_rows_eq(&Es, &E[i])) {
            fprintf(stderr, "sb5: (%u,%u,%u) corpus node %zu at var %u%s: E by the recursion, by glimdd_hdual of the store and by the support differ\n",
                    S->n, S->k, S->q, i, var, S->dual ? ", dual storage on" : "");
            sb_rows_print("the recursion's", &E[i]);
            sb_rows_print("hdual of the store", &D);
            sb_rows_print("the support's", &Es);
            return 1;
        }
        R->e_nodes++;
        if (S->dual && h != GLIMDD_STAB_TRIVIAL && glimdd_stab_is_dual(h)) R->dual_handles++;
        const uint64_t rh = sb5c_rows_hash(&Lr);
        if (!S->dual) {
            sb5c->rows[ci][i] = rh;
        } else if (i >= sb5c->nnodes[ci] || sb5c->rows[ci][i] != rh) {
            fprintf(stderr, "sb5: (%u,%u,%u) corpus node %zu: its rows with dual storage on are not those with it off\n", S->n, S->k, S->q, i);
            return 1;
        }
    }
    for (size_t r = 0; r < nroots; r++) {
        const uint64_t dg = lgs_digest(roots[r]);
        if (!S->dual) sb5c->root[ci][r] = dg;
        else if (r >= sb5c->nroots[ci] || sb5c->root[ci][r] != dg) {
            fprintf(stderr, "sb5: (%u,%u,%u) corpus state %zu: its digest with dual storage on is not the one with it off\n", S->n, S->k, S->q, r);
            return 1;
        }
        R->digests++;
    }
    if (!S->dual) {
        sb5c->nnodes[ci] = (uint32_t)L.n;
        sb5c->nroots[ci] = (uint32_t)nroots;
    } else {
        test_assert(sb5c->nnodes[ci] == L.n && sb5c->nroots[ci] == nroots);
    }
    free(E);
    free(L.t);
    return 0;
}

static int
sb5_corpus(void)
{
    sb5c = (sb5c_t *)calloc(1, sizeof(sb5c_t));
    test_assert(sb5c != NULL);
    sb_run_t R, D;
    memset(&R, 0, sizeof(R));
    memset(&D, 0, sizeof(D));
    if (sb_corpus_cells_run(sb5_corpus_cell, &R, false, "sb5")) return 1;
    if (sb_corpus_cells_run(sb5_corpus_cell, &D, true, "sb5")) return 1;
    test_assert(R.e_nodes > 0 && D.e_nodes == R.e_nodes && D.digests == R.digests && R.dual_handles == 0 && D.dual_handles > 0);
    printf("sb5: the corpus by BD1 on %u cells: %" PRIu64 " nodes, E by the recursion of prop:support (ST6) = glimdd_hdual of the store's rows ="
           " E from the support of the node's state; with dual storage on the same, %" PRIu64 " handles kept as duals, and every node's rows"
           " and the %" PRIu64 " states' digests those of the arm with it off\n",
           (unsigned)SB_NCCELL, R.e_nodes, D.dual_handles, D.digests);
    free(sb5c);
    sb5c = NULL;
    return 0;
}

/* --- sb6 ------------------------------------------------------------------------------------------ */

/* The counters of design 7.5 that T2's steps write, after minus before. */
typedef struct {
    uint64_t lift, relevel, store, pair, dead;
} sb6_steps_t;

static sb6_steps_t
sb6_steps(const glimdd_stats_t *a, const glimdd_stats_t *b)
{
    sb6_steps_t d;
    d.lift = b->stab_lift - a->stab_lift;
    d.relevel = b->stab_relevel - a->stab_relevel;
    d.store = b->stab_store - a->stab_store;
    d.pair = b->stab_pair - a->stab_pair;
    d.dead = b->stab_dead - a->stab_dead;
    return d;
}

static int
sb6_expect(const sb6_steps_t *d, uint64_t lift, uint64_t relevel, uint64_t store, uint64_t pair, uint64_t dead, const char *when)
{
    if (d->lift != lift || d->relevel != relevel || d->store != store || d->pair != pair || d->dead != dead) {
        fprintf(stderr, "sb6: %s: stab_lift %" PRIu64 ", stab_relevel %" PRIu64 ", stab_store %" PRIu64 ", stab_pair %" PRIu64
                        ", stab_dead %" PRIu64 "; wanted %" PRIu64 ", %" PRIu64 ", %" PRIu64 ", %" PRIu64 ", %" PRIu64 "\n",
                when, d->lift, d->relevel, d->store, d->pair, d->dead, lift, relevel, store, pair, dead);
        return 1;
    }
    return 0;
}

/* A chain of nodes made by hand for the basis state of `bits` on the qubits first..n-1 (bit j for qubit first + j), |+> above. */
static LIMDD_TARG
sb6_chain(uint32_t first, uint32_t n, uint64_t bits, uint32_t skip)
{
    const LIMDD zero = limdd_zero_edge();
    LIMDD e = limdd_one_edge();
    LIMDD_TARG t = LIMDD_TERMINAL;
    for (uint32_t var = n; var-- > first;) {
        if (var == skip) continue;
        const bool one = ((bits >> (var - first)) & 1) != 0;
        const LIMDD lo = one ? zero : e, hi = one ? e : zero;
        t = limdd_makenode_flags(var, lo, hi, glimdd_tflags(var, lo, hi));
        e = limdd_bundle(LIMDD_LIM_IDENTITY, t);
    }
    return t;
}

/* What sb6 counted, for its lines. */
static uint64_t sb6_lifted_levels, sb6_dead_nodes;

/*
 * SB6's lift row at k = 0, with dual storage off, and its dead row. |0000> on qubits 4 to 7 of 8, a chain
 * of dead nodes: its store makes four stores of ST4 and no kernel. Then, the store made, the first read at
 * level 0 lifts it by four levels: one relevel each, no store written, and in the tables one root cell
 * per level and nothing else; in Debug, on this worker, exactly one stab lookup and one stab read per
 * level, as no row is loaded at k = 0 (design 7.5's window). A second read is the cache's.
 */
static int
sb6_k0_session(const lgs_session_t *S)
{
    test_assert(S->n == 8 && S->k == 0 && !S->dual);
    const LIMDD_TARG t = sb6_chain(4, 8, 0, UINT32_MAX);
    glimdd_stats_t s0, s1, s2, s3;
    glimdd_stats_read(&s0);
    const uint64_t h = glimdd_node_stab(t);
    glimdd_stats_read(&s1);
    sb6_steps_t d = sb6_steps(&s0, &s1);
    if (sb6_expect(&d, 0, 0, 4, 0, 4, "the store of a chain of four dead nodes")) return 1;
    sb_rows_t L, L0;
    if (sb_load(h, 4, &L)) return 1;
    test_assert(L.nrows == 4);
    size_t b1, l1, c1, b2, l2, c2;
    glimdd_table_counts(&b1, &l1, &c1);
#ifndef NDEBUG
    glimdd_stab_count_reset();
#endif
    const uint64_t h0 = glimdd_stab_at(0, t);
#ifndef NDEBUG
    const uint64_t lookups = glimdd_stab_count_lookups(), reads = glimdd_stab_count_reads();
    if (lookups != 4 || reads != 4) {
        fprintf(stderr, "sb6: the first read at level 0 of a store at level 4, k = 0: %" PRIu64 " stab lookups and %" PRIu64
                        " stab reads, not 4 and 4\n", lookups, reads);
        return 1;
    }
#endif
    glimdd_stats_read(&s2);
    glimdd_table_counts(&b2, &l2, &c2);
    d = sb6_steps(&s1, &s2);
    if (sb6_expect(&d, 4, 4, 0, 0, 0, "the first read at level 0, k = 0")) return 1;
    if (c2 != c1 + 4 || b2 != b1 || l2 != l1) {
        fprintf(stderr, "sb6: the lift by four levels at k = 0 made %zu stab, %zu body and %zu LIM cells, not 4, 0 and 0\n", c2 - c1,
                b2 - b1, l2 - l1);
        return 1;
    }
    if (sb_load(h0, 0, &L0)) return 1;
    test_assert(L0.nrows == L.nrows);
    test_assert(glimdd_stab_at(0, t) == h0);
    glimdd_stats_read(&s3);
    d = sb6_steps(&s2, &s3);
    if (sb6_expect(&d, 0, 0, 0, 0, 0, "a second read at level 0")) return 1;
    sb6_lifted_levels += 4;
    sb6_dead_nodes += 4;
    return 0;
}

/*
 * At k = 1 a lift whose C is empty relevels too, after it has read the rows: cor:onechild's node v on
 * qubits 1 and 2 of 3, whose store is CZ_12 alone, read at level 0 makes one root cell and writes no
 * store; in Debug nL + 2 = 3 stab reads (the root and its one list cell to load, the root again to
 * relevel) and one lookup.
 */
static int
sb6_k1_session(const lgs_session_t *S)
{
    test_assert(S->n == 3 && S->k == 1 && S->q == 2 && !S->dual);
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    const LIMDD two = limdd_bundle(glimdd_lim_scalar(qisq2_lookup(2, 1, 0, 1, 0, 1, 0, 1)), LIMDD_TERMINAL);
    const LIMDD_TARG w0 = limdd_makenode_flags(2, one, two, glimdd_tflags(2, one, two));
    const LIMDD_TARG w1 = limdd_makenode_flags(2, one, zero, glimdd_tflags(2, one, zero));
    const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, w0), hi = limdd_bundle(LIMDD_LIM_IDENTITY, w1);
    const LIMDD_TARG v = limdd_makenode_flags(1, lo, hi, glimdd_tflags(1, lo, hi));
    test_assert(!glimdd_tbit(v, 0) && glimdd_tbit(v, 1));
    const uint64_t h = glimdd_node_stab(v);
    sb_rows_t L;
    if (sb_load(h, 1, &L)) return 1;
    test_assert(L.nrows == 1 && L.e[0][0] == 1);
    glimdd_stats_t s1, s2;
    size_t b1, l1, c1, b2, l2, c2;
    glimdd_stats_read(&s1);
    glimdd_table_counts(&b1, &l1, &c1);
#ifndef NDEBUG
    glimdd_stab_count_reset();
#endif
    const uint64_t h0 = glimdd_stab_at(0, v);
#ifndef NDEBUG
    const uint64_t lookups = glimdd_stab_count_lookups(), reads = glimdd_stab_count_reads();
    if (lookups != 1 || reads != 3) {
        fprintf(stderr, "sb6: a lift with C empty at k = 1: %" PRIu64 " stab lookups and %" PRIu64 " stab reads, not 1 and 3\n", lookups,
                reads);
        return 1;
    }
#endif
    glimdd_stats_read(&s2);
    glimdd_table_counts(&b2, &l2, &c2);
    const sb6_steps_t d = sb6_steps(&s1, &s2);
    if (sb6_expect(&d, 1, 1, 0, 0, 0, "a lift with C empty at k = 1")) return 1;
    test_assert(c2 == c1 + 1 && b2 == b1 && l2 == l1);
    sb_rows_t L0;
    if (sb_load(h0, 0, &L0)) return 1;
    test_assert(L0.nrows == 1);
    sb6_lifted_levels += 1;
    return 0;
}

/*
 * SB6's dead row: a chain of dead edges runs no kernel. |1 0 1 + 0 1> on 6 qubits at k = 1, q = 4, its
 * edge from qubit 2 to qubit 4 skipping qubit 3: five stores of ST4, one lift of the store of qubit 4's
 * node to level 3 (its C is not empty, so a store written), and no ST5.
 */
static int
sb6_dead_session(const lgs_session_t *S)
{
    test_assert(S->n == 6 && S->k == 1 && !S->dual);
    const LIMDD_TARG t = sb6_chain(0, 6, UINT64_C(0x25), 3);
    glimdd_stats_t s0, s1;
    glimdd_stats_read(&s0);
    (void)glimdd_node_stab(t);
    glimdd_stats_read(&s1);
    const sb6_steps_t d = sb6_steps(&s0, &s1);
    if (sb6_expect(&d, 1, 0, 6, 0, 5, "the store of a chain of five dead nodes, one edge skipping a level")) return 1;
    sb6_dead_nodes += 5;
    return 0;
}

/*
 * Two windows on ST5, at k = 0 on 3 qubits. (a) ST5 finds a trivial store and writes nothing: design 2.5's
 * node v = |0>|w0> + |1>|w1> with w0 = |0>|+> and w1 = |+>|0>, both made by hand with the edge that skips,
 * so that KT_0(v) is clear while L(v) is trivial; its children's stores are ST4's, w1's lifted to level 1
 * by a relevel, and ST7 counts the two stores it writes and not the trivial one (D113). A second call reads
 * node_stab. (b) ST5a: u = |0>|c> + |1>|c>, c = |1> on qubit 2, its store made first: the pairs of one
 * store with itself are its lift, one relevel at k = 0, with no kernel and no store.
 */
static int
sb6_pair_session(const lgs_session_t *S)
{
    test_assert(S->n == 3 && S->k == 0 && S->q == 2 && !S->dual);
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    const LIMDD_TARG a = limdd_makenode_flags(1, one, zero, glimdd_tflags(1, one, zero));
    const LIMDD_TARG b = limdd_makenode_flags(2, one, zero, glimdd_tflags(2, one, zero));
    const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, a), hi = limdd_bundle(LIMDD_LIM_IDENTITY, b);
    const LIMDD_TARG v = limdd_makenode_flags(0, lo, hi, glimdd_tflags(0, lo, hi));
    const lgo_cx want[8] = { { 1, 0 }, { 1, 0 }, { 0, 0 }, { 0, 0 }, { 1, 0 }, { 0, 0 }, { 1, 0 }, { 0, 0 } };
    if (sb_state_is(S, v, 0, want, "sb6: |0>|0>|+> + |1>|+>|0>", 0)) return 1;
    test_assert(!glimdd_tbit(v, 0));
    glimdd_stats_t s0, s1, s2, s3, s4;
    glimdd_stats_read(&s0);
    test_assert(glimdd_node_stab(v) == GLIMDD_STAB_TRIVIAL);
    glimdd_stats_read(&s1);
    sb6_steps_t d = sb6_steps(&s0, &s1);
    if (sb6_expect(&d, 1, 1, 2, 1, 2, "a node whose store ST5 finds trivial")) return 1;
    test_assert(limdd_node_stab_raw(v) == GLIMDD_STAB_TRIVIAL);
    test_assert(glimdd_node_stab(v) == GLIMDD_STAB_TRIVIAL);
    glimdd_stats_read(&s2);
    d = sb6_steps(&s1, &s2);
    if (sb6_expect(&d, 0, 0, 0, 0, 0, "that node's store read again")) return 1;

    const LIMDD_TARG c = limdd_makenode_flags(2, zero, one, glimdd_tflags(2, zero, one));
    const uint64_t hc = glimdd_node_stab(c);
    test_assert(hc != GLIMDD_STAB_TRIVIAL);
    const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, c);
    const LIMDD_TARG u = limdd_makenode_flags(1, e, e, glimdd_tflags(1, e, e));
    test_assert(!glimdd_tbit(u, 0));
    glimdd_stats_read(&s3);
    const uint64_t hu = glimdd_node_stab(u);
    glimdd_stats_read(&s4);
    d = sb6_steps(&s3, &s4);
    if (sb6_expect(&d, 1, 1, 0, 0, 0, "a node whose two children have one store (ST5a)")) return 1;
    test_assert(hu == glimdd_stab_lift1(hc, 1));
    return 0;
}

/* The counters of design 7.5 that R4 writes (step T4), after minus before. */
typedef struct {
    uint64_t miss, fast, reduce;
} sb6_r4_steps_t;

static int
sb6_r4_expect(const glimdd_stats_t *a, const glimdd_stats_t *b, uint64_t miss, uint64_t fast, uint64_t reduce, const char *when)
{
    const sb6_r4_steps_t d = { b->r4_miss - a->r4_miss, b->r4_fast - a->r4_fast, b->r4_reduce - a->r4_reduce };
    if (d.miss != miss || d.fast != fast || d.reduce != reduce) {
        fprintf(stderr, "sb6: %s: r4_miss %" PRIu64 ", r4_fast %" PRIu64 ", r4_reduce %" PRIu64 "; wanted %" PRIu64 ", %" PRIu64 ", %" PRIu64 "\n",
                when, d.miss, d.fast, d.reduce, miss, fast, reduce);
        return 1;
    }
    return 0;
}

/* The label w D(d) with the one digit d on the set {a0}, or {a0, a1} for r = 2. */
static LIMDD_LIM
sb6_digit_label(uint32_t r, uint32_t a0, uint32_t a1, glimdd_dig_t d, EVBDD_WGT w)
{
    glimdd_set_t a;
    memset(&a, 0, sizeof(a));
    a.r = (uint8_t)r;
    a.a[0] = (uint8_t)a0;
    a.a[1] = (uint8_t)a1;
    const uint64_t key = glimdd_set_skey(&a);
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    return glimdd_lim_make(&x, 1, &key, &d, w);
}

/* What the R4 row counted, for its line. */
static uint64_t sb6_r4_fast_calls, sb6_r4_reduce_calls;

/*
 * SB6's R4 row (design 7.5; step T4): a high label without a top digit reads no store in R4 (MC2), whatever the
 * children's stores are. The children, |001> and |101> on qubits 1 to 3 of 4, are chains of dead nodes made by
 * hand, with stores of their own, which are made first, on nodes without KT_0 (D113). Then at k = 0 the scalar
 * 2i, and at k = 1 R_4^2 on qubit 2, a lower digit alone: one miss of the cache that counts r4_fast and no
 * r4_reduce, and in Debug, on this worker, no stab lookup and no stab read in the window of the call. The label
 * with a top digit over the same stores runs MC3 once, which reads both stores and looks nothing up. (No second
 * call is read for a hit: the operation cache is lossy, its slots follow the handles, and so the worker count.)
 */
static int
sb6_r4_session(const lgs_session_t *S)
{
    test_assert(S->n == 4 && S->q == 4 && S->k <= 1 && !S->dual);
    const LIMDD_TARG t0 = sb6_chain(1, 4, UINT64_C(0x4), UINT32_MAX), t1 = sb6_chain(1, 4, UINT64_C(0x5), UINT32_MAX);
    const uint64_t s0 = glimdd_stab_at(1, t0), s1 = glimdd_stab_at(1, t1);
    test_assert(s0 != GLIMDD_STAB_TRIVIAL && s1 != GLIMDD_STAB_TRIVIAL && s0 != s1);
    const EVBDD_WGT two_i = qisq2_lookup(0, 1, 0, 1, 2, 1, 0, 1);
    const LIMDD_LIM low = S->k == 0 ? glimdd_lim_scalar(two_i) : sb6_digit_label(1, 2, 0, 2, EVBDD_ONE);
    const LIMDD_LIM top = S->k == 0 ? sb6_digit_label(1, 1, 0, 1, two_i) : sb6_digit_label(2, 1, 2, 1, EVBDD_ONE);
    glimdd_stats_t s[3];
    LIMDD_LIM U;
    glimdd_stats_read(&s[0]);
#ifndef NDEBUG
    glimdd_stab_count_reset();
#endif
    (void)glimdd_min_coset_diag(0, low, s0, s1, LIMDD_COSET_NODE, &U);
#ifndef NDEBUG
    uint64_t lookups = glimdd_stab_count_lookups(), reads = glimdd_stab_count_reads();
    if (lookups != 0 || reads != 0) {
        fprintf(stderr, "sb6: R4 on a label without a top digit, k = %u: %" PRIu64 " stab lookups and %" PRIu64 " stab reads, not 0 and 0\n",
                S->k, lookups, reads);
        return 1;
    }
#endif
    glimdd_stats_read(&s[1]);
    if (sb6_r4_expect(&s[0], &s[1], 1, 1, 0, S->k == 0 ? "R4 on the scalar 2i, k = 0" : "R4 on a lower digit alone, k = 1")) return 1;
#ifndef NDEBUG
    glimdd_stab_count_reset();
#endif
    (void)glimdd_min_coset_diag(0, top, s0, s1, LIMDD_COSET_NODE, &U);
#ifndef NDEBUG
    lookups = glimdd_stab_count_lookups();
    reads = glimdd_stab_count_reads();
    if (lookups != 0 || reads < 2) {
        fprintf(stderr, "sb6: R4 on a label with a top digit, k = %u: %" PRIu64 " stab lookups and %" PRIu64 " stab reads, not 0 and two"
                        " roots at least\n", S->k, lookups, reads);
        return 1;
    }
#endif
    glimdd_stats_read(&s[2]);
    if (sb6_r4_expect(&s[1], &s[2], 1, 0, 1, "R4 on a label with a top digit")) return 1;
    sb6_r4_fast_calls++;
    sb6_r4_reduce_calls++;
    return 0;
}

/*
 * SB6's Boolean row (step T5, design 7.5): a Boolean state computes no store (cor:bool: every label is I, so ME5a and
 * SN0 read none). Random Boolean functions on 8 qubits, dense and sparse, built by BD1 in a session of their own: in
 * the window of the builds no stab cell is made (no root cell, no list cell), stab_store, stab_lift, stab_relevel,
 * stab_pair and stab_dead stay 0, and the early outs ran (me5_nostore and snf_nodigit move). No call of
 * glimdd_node_stab is in the window, on any node (D113).
 */
static EVBDD_WGT
sb6_bool_fn(uint64_t y, void *ctx)
{
    const uint64_t *seed = (const uint64_t *)ctx;
    uint64_t r = seed[0] ^ (y * UINT64_C(0x9E3779B97F4A7C15));
    const uint64_t a = lgc_rng(&r);
    return a % seed[1] == 0 ? EVBDD_ONE : EVBDD_ZERO;
}

static uint64_t sb6_bool_states;

static int
sb6_bool_session(const lgs_session_t *S)
{
    glimdd_stats_t s0, s1;
    size_t b0, l0, c0, b1, l1, c1;
    glimdd_stats_read(&s0);
    glimdd_table_counts(&b0, &l0, &c0);
    for (uint64_t i = 0; i < 24; i++) {
        const uint64_t seed[2] = { UINT64_C(0xb001) * 1000 + i, 1 + i % 4 };
        (void)glimdd_from_amps(sb6_bool_fn, (void *)seed);
        sb6_bool_states++;
    }
    glimdd_stats_read(&s1);
    glimdd_table_counts(&b1, &l1, &c1);
    const sb6_steps_t d = sb6_steps(&s0, &s1);
    if (sb6_expect(&d, 0, 0, 0, 0, 0, "Boolean states built by BD1")) return 1;
    if (c1 != c0) {
        fprintf(stderr, "sb6: Boolean states at (n, k, q) = (%u, %u, %u) made %zu stab cells, not 0\n", S->n, S->k, S->q, c1 - c0);
        return 1;
    }
    test_assert(s1.me5_nostore > s0.me5_nostore && s1.snf_nodigit > s0.snf_nodigit && s1.makeedge > s0.makeedge);
    return 0;
}

/*
 * SB6's lower-digit row (step T5, design 7.5): a label with lower digits only computes no store for ME5. At k = 1,
 * q = 4, the target t is |000> on qubits 1 to 3, a chain of dead nodes made by hand, whose store, which is not
 * trivial and has no KT_0, is made first (D113), and so is its lift to level 0, which the root edge's skip normal
 * form reads (SN1). Then one MakeEdge at var 0 with the edges (I, t) and (Z_1, t), so b' = Z_1, a digit on a set of
 * one qubit, below k + 1 = 2: me5_nostore + 1, R4's fast path (MC2) and no reduction, a skip (L* = I with the
 * lower digit zeroed), and no stab cell made. A store read for b' would be found, not made: the counter is what
 * tells (me5a_any_digit).
 */
static int
sb6_lower_session(const lgs_session_t *S)
{
    test_assert(S->n == 4 && S->k == 1 && S->q == 4 && !S->dual);
    const LIMDD_TARG t = sb6_chain(1, 4, 0, UINT32_MAX);
    test_assert(!glimdd_tbit(t, 0));
    const uint64_t h = glimdd_stab_at(1, t);
    test_assert(h != GLIMDD_STAB_TRIVIAL && glimdd_stab_at(0, t) != GLIMDD_STAB_TRIVIAL);
    const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, t), hi = limdd_bundle(sb6_digit_label(1, 1, 0, 2, EVBDD_ONE), t);
    glimdd_stats_t s0, s1;
    size_t b0, l0, c0, b1, l1, c1;
    glimdd_stats_read(&s0);
    glimdd_table_counts(&b0, &l0, &c0);
    const LIMDD e = glimdd_makeedge(0, lo, hi);
    glimdd_stats_read(&s1);
    glimdd_table_counts(&b1, &l1, &c1);
    if (s1.makeedge - s0.makeedge != 1 || s1.me5_nostore - s0.me5_nostore != 1 || s1.skip - s0.skip != 1 || s1.r4_reduce != s0.r4_reduce ||
        c1 != c0) {
        fprintf(stderr, "sb6: MakeEdge on b' = Z_1 at k = 1: makeedge %" PRIu64 ", me5_nostore %" PRIu64 ", skip %" PRIu64 ", r4_reduce %" PRIu64
                        ", stab cells %zu; wanted 1, 1, 1, 0, 0\n",
                s1.makeedge - s0.makeedge, s1.me5_nostore - s0.me5_nostore, s1.skip - s0.skip, s1.r4_reduce - s0.r4_reduce, c1 - c0);
        return 1;
    }
    test_assert(limdd_target(e) == t);
    return 0;
}

/*
 * SB6's tower row (step T7, design 7.5): a tower has full support, so ME5 finds KT_0 on both children of every
 * node and SN1 on every root (ST3 answers 1 from the flag, lem:tlift): no store is computed, R4 never reduces
 * (MC2), SN never runs SN3, and no stab cell is read or made. Random hyperedges of 1 to k + 2 qubits, and one of
 * k + 2 on the qubits 0 to k + 1, so that the tower has a node; the window is the glimdd_tower call, on this
 * worker, which makes no Lace call.
 */
static uint64_t sb6_tower_nodes, sb6_towers;

static int
sb6_tower_session(const lgs_session_t *S)
{
    const uint32_t n = S->n, k = S->k, q = S->q;
    uint64_t rng = UINT64_C(0x7377) * 1000 + n * 100 + k * 10 + q;
    for (int rep = 0; rep < 4; rep++) {
        glimdd_term_t t[64];
        size_t nt = 0;
        const uint32_t count = 1 + (uint32_t)lgc_below(&rng, 2 * n);
        for (uint32_t c = 0; c <= count && nt < 64; c++) {
            glimdd_term_t *u = &t[nt++];
            memset(u, 0, sizeof(*u));
            /* The first term: the qubits 0 to k + 1; the others random, sorted by the choice of qubits in order. */
            const uint32_t size = c == 0 ? k + 2 : 1 + (uint32_t)lgc_below(&rng, k + 2);
            for (uint32_t j = 0; j < n && u->r < size; j++)
                if (c == 0 || lgc_below(&rng, n - j) < size - u->r) u->q[u->r++] = (uint8_t)j;
            u->m = 1 + (uint32_t)lgc_below(&rng, q > 2 ? q - 1 : 1);
        }
        glimdd_stats_t s0, s1;
        size_t b0, l0, c0, b1, l1, c1;
        glimdd_stats_read(&s0);
        glimdd_table_counts(&b0, &l0, &c0);
#ifndef NDEBUG
        glimdd_stab_count_reset();
#endif
        const LIMDD e = glimdd_tower(t, nt, q, EVBDD_ONE);
#ifndef NDEBUG
        const uint64_t lookups = glimdd_stab_count_lookups(), reads = glimdd_stab_count_reads();
        if (lookups != 0 || reads != 0) {
            fprintf(stderr, "sb6: a tower at (n, k, q) = (%u, %u, %u): %" PRIu64 " stab lookups and %" PRIu64 " stab reads, not 0 and 0\n", n, k, q,
                    lookups, reads);
            return 1;
        }
#endif
        glimdd_stats_read(&s1);
        glimdd_table_counts(&b1, &l1, &c1);
        const sb6_steps_t d = sb6_steps(&s0, &s1);
        char when[96];
        snprintf(when, sizeof(when), "a tower at (n, k, q) = (%u, %u, %u)", n, k, q);
        if (sb6_expect(&d, 0, 0, 0, 0, 0, when)) return 1;
        if (s1.r4_reduce != s0.r4_reduce || s1.snf_full != s0.snf_full || c1 != c0 || s1.makeedge - s0.makeedge != n) {
            fprintf(stderr, "sb6: %s: r4_reduce %" PRIu64 ", snf_full %" PRIu64 ", stab cells %zu, makeedge %" PRIu64 "; wanted 0, 0, 0, %u\n", when,
                    s1.r4_reduce - s0.r4_reduce, s1.snf_full - s0.snf_full, c1 - c0, s1.makeedge - s0.makeedge, n);
            return 1;
        }
        /* Every node it reaches has KT_0, and its slot was not written. */
        sb_nodes_t L = { NULL, 0, 0 };
        if (sb_nodes_walk(&L, e)) return 1;
        for (size_t i = 0; i < L.n; i++) {
            if (!glimdd_tbit(L.t[i], 0) || limdd_node_stab_raw(L.t[i]) != 0) {
                fprintf(stderr, "sb6: %s: a node without KT_0, or with its store's slot written\n", when);
                free(L.t);
                return 1;
            }
        }
        test_assert(L.n > 0);
        sb6_tower_nodes += L.n;
        sb6_towers++;
        free(L.t);
    }
    return 0;
}

static int
sb6(void)
{
    sb6_lifted_levels = sb6_dead_nodes = 0;
    sb6_r4_fast_calls = sb6_r4_reduce_calls = 0;
    lgs_session_t S = lgs_session_of(8, 0, 2, QISQ2_MAP, sb6_k0_session);
    if (lgs_session_run(&S)) return 1;
    S = lgs_session_of(3, 1, 2, QISQ2_MAP, sb6_k1_session);
    if (lgs_session_run(&S)) return 1;
    S = lgs_session_of(6, 1, 4, QISQ2_MAP, sb6_dead_session);
    if (lgs_session_run(&S)) return 1;
    S = lgs_session_of(3, 0, 2, QISQ2_MAP, sb6_pair_session);
    if (lgs_session_run(&S)) return 1;
    for (uint32_t k = 0; k <= 1; k++) {
        S = lgs_session_of(4, k, 4, QISQ2_MAP, sb6_r4_session);
        if (lgs_session_run(&S)) return 1;
    }
    sb6_bool_states = 0;
    static const uint32_t bool_kq[3][2] = { { 1, 2 }, { 0, 4 }, { 2, 8 } };
    for (int i = 0; i < 3; i++) {
        S = lgs_session_of(8, bool_kq[i][0], bool_kq[i][1], QISQ2_MAP, sb6_bool_session);
        if (lgs_session_run(&S)) return 1;
    }
    S = lgs_session_of(4, 1, 4, QISQ2_MAP, sb6_lower_session);
    if (lgs_session_run(&S)) return 1;
    sb6_tower_nodes = sb6_towers = 0;
    static const uint32_t tower_nkq[4][3] = { { 8, 1, 4 }, { 8, 0, 8 }, { 7, 2, 2 }, { 6, 1, 3 } };
    for (int i = 0; i < 4; i++) {
        S = lgs_session_of(tower_nkq[i][0], tower_nkq[i][1], tower_nkq[i][2], tower_nkq[i][2] == 3 ? COMP_HASHMAP : QISQ2_MAP, sb6_tower_session);
        if (lgs_session_run(&S)) return 1;
    }
#ifndef NDEBUG
    const char *const window = "; in Debug, M2's counters of this worker: one stab lookup and one stab read per level at k = 0,"
                               " one lookup and nL + 2 reads at k = 1";
    const char *const r4window = "; in Debug no stab lookup and no stab read there, and the stores read by MC3";
#else
    const char *const window = "", *const r4window = "";
#endif
    printf("sb6: ST5 on |0>|0>|+> + |1>|+>|0>, whose store is trivial while KT_0 is clear: one kernel, the two stores of its"
           " children counted and not its own; ST5a on two equal children: their store's lift, no kernel and no store\n");
    printf("sb6: lifts of %" PRIu64 " levels with dual storage off, each a relevel: no store written, one root cell per level and"
           " no other cell%s; %" PRIu64 " dead nodes in two chains: ST4 each, and stab_pair 0\n",
           sb6_lifted_levels, window, sb6_dead_nodes);
    printf("sb6: R4 on %" PRIu64 " labels without a top digit, over two children with stores, at k = 0 and 1: r4_fast and no"
           " r4_reduce%s; on %" PRIu64 " with one, MC3 once\n",
           sb6_r4_fast_calls, r4window, sb6_r4_reduce_calls);
    printf("sb6: %" PRIu64 " Boolean states on 8 qubits by BD1 at (k, q) = (1, 2), (0, 4), (2, 8): no stab cell made, no store computed, the"
           " early outs of ME5a and SN0 taken; MakeEdge on b' = Z_1 at k = 1 over a target with a store: me5_nostore + 1, a skip, no"
           " reduction and no stab cell\n",
           sb6_bool_states);
    printf("sb6: %" PRIu64 " towers at (n, k, q) = (8, 1, 4), (8, 0, 8), (7, 2, 2), (6, 1, 3), %" PRIu64 " nodes, each with KT_0: no store computed,"
           " no reduction in R4, no SN3, no stab cell made%s\n",
           sb6_towers, sb6_tower_nodes, window[0] != '\0' ? "; in Debug none read or looked up" : "");
    return 0;
}

/* --- sb7 ------------------------------------------------------------------------------------------ */

static uint64_t
sb_rng(uint64_t *s)
{
    uint64_t z = (*s += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

/*
 * lem:edgestab: the stabiliser of the edge (A, t) read at level l is A Stab(lift_S t) A^-1, S the levels it
 * skips. Every node read at its own level and at each level above: each row of glimdd_stab_at fixes
 * A lift_S t for random labels A on those qubits, on dense vectors. The seeds come from the cell, the node
 * and the level, never from a handle. In the diagonal family A commutes with every row, so a row fixes
 * A lift_S t iff it fixes lift_S t, and the labels cannot fail where the lift does: what this part adds
 * to sb2, which reads one and two levels up, is every level above the node, up to level 0. The labels
 * stay, as with X (M4) they no longer commute.
 */
static int
sb7_cell(const lgs_session_t *S)
{
    sb_run_t *R = (sb_run_t *)S->ctx;
    sb_cell_t *C = sb_cell_new(R->cell);
    if (sb_build(C, S, true, true)) return 1;
    for (uint32_t i = 0; i < C->nnode; i++) {
        const uint32_t var = C->rec[i].var, m = S->n - var;
        for (uint32_t l = var + 1; l-- > 0;) {
            const uint32_t ml = S->n - l, M = glimdd_level_M(l);
            lgo_group_t G;
            lgo_group_init(&G, (int)ml, (int)S->k, (int)S->q, false);
            int col[LGO_MAX_SETS];
            if (sb_columns(S, l, &G, col)) return 1;
            sb_rows_t L;
            if (sb_load(glimdd_stab_at(l, C->t[i]), l, &L)) return 1;
            lgo_cx lv[LGO_MAX_DIM], av[LGO_MAX_DIM], out[LGO_MAX_DIM];
            lgo_lift(C->v[i], (int)m, (int)(var - l), lv);
            uint64_t seed = UINT64_C(0x5b7) ^ ((uint64_t)R->ci << 40) ^ ((uint64_t)i << 16) ^ l;
            for (int a = 0; a < 2; a++) {
                uint8_t d[LGO_MAX_SETS];
                memset(d, 0, sizeof(d));
                for (int j = 0; j < G.M; j++) d[j] = (uint8_t)(sb_rng(&seed) % S->q);
                const double re = 0.25 + (double)(sb_rng(&seed) % 1000) / 1000.0, im = (double)(sb_rng(&seed) % 1000) / 1000.0 - 0.5;
                const lgo_lim_t A = lgo_lim_make(&G, 0, d, lgo_c(re, im));
                lgo_apply(&G, &A, lv, av);
                const double tol = LGO_RTOL * fmax(1.0, lgo_vnorm(av, G.N));
                for (uint32_t r = 0; r < L.nrows; r++) {
                    const lgo_lim_t g = sb_row_lim(&G, col, L.e[r], M);
                    lgo_apply(&G, &g, av, out);
                    if (!lgo_vequal(out, av, G.N, tol)) {
                        fprintf(stderr, "sb7: (%u,%u,%u) record %u read at level %u: row %u does not fix A lift_S t\n", S->n, S->k, S->q, i,
                                l, r);
                        sb_rows_print("the store", &L);
                        return 1;
                    }
                }
                R->edgestab++;
            }
        }
    }
    free(C);
    return 0;
}

static int
sb7(void)
{
    sb_run_t R;
    memset(&R, 0, sizeof(R));
    if (sb_cells(sb7_cell, &R, false, "sb7")) return 1;
    uint64_t lifts = 0, k0_roots = 0, edges = 0;
    sb_visits(&lifts, &k0_roots, &edges);
    test_assert(R.edgestab == edges);
    printf("sb7: lem:edgestab on %" PRIu64 " edges (A, t), every node read at its level and each level above with two random labels"
           " A: each row of the lifted store fixes A lift_S t\n",
           R.edgestab);
    return 0;
}

/* --- sb8 ------------------------------------------------------------------------------------------ */

/* What sb8 counted over its sessions. */
typedef struct {
    const lgm3_cell_t *cell;
    uint64_t nodes, trivial, x_nodes, stores, extends, same_support, mincoset, edge_trivial;
} sb8_run_t;

/* trivially_trivial through the table, on one node made from (var, low, high) with the flags f. */
static int
sb8_node(const lgs_session_t *S, sb8_run_t *R, uint32_t var, LIMDD low, LIMDD high, uint32_t f, LIMDD_TARG t)
{
    const bool tt = limdd_group->trivially_trivial(var, low, high);
    if (S->x) {
        /* Milestone M4's entry: KT_0 and rho of TBX's word, which glimdd_tflags gives with X; bit 63 is the entry's. */
        const uint32_t w = glimdd_tflags(var, low, high);
        const bool kr = (w & 1u) != 0 && ((w >> (S->k + 1)) & 1u) != 0;
        test_assert(tt == kr && tt == limdd_node_stab_is_trivial(t) && limdd_node_flags(t) == 0);
        R->x_nodes++;
        return 0;
    }
    test_assert(tt == glimdd_trivially_trivial_diag(var, low, high));
    test_assert(tt == ((f & 1u) != 0) && tt == glimdd_tbit(t, 0));
    test_assert(tt == limdd_node_stab_is_trivial(t));
    R->nodes++;
    if (tt) R->trivial++;
    return 0;
}

/*
 * stab_of_node and stab_extend through the table, on a node t = (var, lo, hi) of a session without X:
 * stab_of_node with s0 and s1 as ST1 reads them is glimdd_node_stab(t), and so is the direct call; and
 * stab_extend of that store from var to var and to each level above is glimdd_stab_at there (ST3).
 */
static int
sb8_stores(sb8_run_t *R, uint32_t var, LIMDD lo, LIMDD hi, LIMDD_TARG t)
{
    const limdd_group_t *const g = limdd_group;
    const uint64_t s0 = limdd_edge_is_zero(lo) ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(lo));
    const uint64_t s1 = limdd_edge_is_zero(hi) ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(hi));
    const uint64_t h = glimdd_node_stab(t);
    test_assert(g->stab_of_node(var, lo, hi, s0, s1) == h);
    test_assert(glimdd_stab_of_node_diag(var, lo, hi, s0, s1) == h);
    for (uint32_t l = var + 1; l-- > 0;) {
        test_assert(g->stab_extend(h, l, var) == glimdd_stab_at(l, t));
        R->extends++;
    }
    R->stores++;
    return 0;
}

/* A random label read at level: a random digit in Z_q on every set, and a weight of the fixtures (one of t = 0 on exact weights). */
static LIMDD_LIM
sb8_random_label(const lgs_session_t *S, uint32_t level, uint64_t *seed)
{
    lgo_group_t G;
    lgo_group_init(&G, (int)(S->n - level), (int)S->k, (int)S->q, false);
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    for (int j = 0; j < G.M; j++) d[j] = (uint8_t)(sb_rng(seed) % S->q);
    uint16_t wi;
    do wi = (uint16_t)(1 + sb_rng(seed) % (LGM3_N_W - 1));
    while (sylvan_get_edge_weight_type() == WGT_QISQ2 && lgm3_w[wi].t != 0);
    return sb_label(S, level, d, wi);
}

/*
 * min_coset through the table on a node t = (var, lo, hi) of a session without X (step T4). NODE on a random
 * label read at var + 1, s0 and s1 as ST1 reads them: the direct call's L* and undo. EDGE on a random label
 * read at var, with the node's store at its level, 1 where it is trivial: glimdd_edge_canonical's label (SN3,
 * SN2). And one label read at var + 1, its scalar -1, first under NODE with both stores 1 and then under EDGE
 * with the store 1, whose keys differ in the mode alone (design 1.5): EDGE gives the label itself, the coset of
 * the trivial group, and NODE does not at q >= 2, as it moves the scalar -1 into sector 0. Seeds from the cell,
 * the node's place in its list and var, never from a handle.
 */
static int
sb8_mincoset(const lgs_session_t *S, sb8_run_t *R, uint32_t idx, uint32_t var, LIMDD lo, LIMDD hi, LIMDD_TARG t)
{
    const limdd_group_t *const g = limdd_group;
    const uint64_t s0 = limdd_edge_is_zero(lo) ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(lo));
    const uint64_t s1 = limdd_edge_is_zero(hi) ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(hi));
    uint64_t seed = (UINT64_C(0x5b8) << 48) ^ ((uint64_t)(R->cell - lgm3_cell) << 32) ^ ((uint64_t)idx << 8) ^ var;
    const LIMDD_LIM b = sb8_random_label(S, var + 1, &seed);
    LIMDD_LIM u1 = LIMDD_LIM_ZERO, u2 = LIMDD_LIM_ZERO;
    const LIMDD_LIM l1 = g->min_coset(var, b, s0, s1, LIMDD_COSET_NODE, &u1);
    const LIMDD_LIM l2 = glimdd_min_coset_diag(var, b, s0, s1, LIMDD_COSET_NODE, &u2);
    test_assert(l1 == l2 && u1 == u2);
    const uint64_t h = glimdd_node_stab(t);
    const LIMDD_LIM b2 = sb8_random_label(S, var, &seed);
    const LIMDD edge = limdd_bundle(g->min_coset(var, b2, GLIMDD_STAB_TRIVIAL, h, LIMDD_COSET_EDGE, NULL), t);
    test_assert(edge == glimdd_edge_canonical(var, limdd_bundle(b2, t)));
    R->edge_trivial += h == GLIMDD_STAB_TRIVIAL;
    const LIMDD_LIM b3 = glimdd_lim_with_weight(sb8_random_label(S, var + 1, &seed), EVBDD_MIN_ONE);
    LIMDD_LIM u3 = LIMDD_LIM_ZERO;
    const LIMDD_LIM l3 = g->min_coset(var, b3, GLIMDD_STAB_TRIVIAL, GLIMDD_STAB_TRIVIAL, LIMDD_COSET_NODE, &u3);
    const LIMDD_LIM l4 = g->min_coset(var, b3, GLIMDD_STAB_TRIVIAL, GLIMDD_STAB_TRIVIAL, LIMDD_COSET_EDGE, NULL);
    test_assert(l4 == b3);
    test_assert(S->q == 1 || l3 != b3);
    R->mincoset++;
    return 0;
}

static int
sb8_cell(const lgs_session_t *S)
{
    sb8_run_t *R = (sb8_run_t *)S->ctx;
    const limdd_group_t *const g = limdd_group;
    if (S->x) {
        /* Milestone M4's four entries with X, its trivially_trivial other than M3's rule. */
        test_assert(g->trivially_trivial != NULL && g->trivially_trivial != glimdd_trivially_trivial_diag);
        test_assert(g->stab_of_node != NULL && g->stab_extend != NULL && g->min_coset != NULL);
    } else {
        /* M3's rule, its two store entries and min_coset (step T4). */
        test_assert(g->trivially_trivial == glimdd_trivially_trivial_diag);
        test_assert(g->stab_of_node != NULL && g->stab_extend != NULL && g->min_coset != NULL);
    }
    sb_cell_t *C = sb_cell_new(R->cell);
    if (sb_build(C, S, !S->x, false)) return 1;
    for (uint32_t i = 0; i < C->nnode; i++) {
        if (sb8_node(S, R, C->rec[i].var, C->low[i], C->high[i], C->flags[i], C->t[i])) return 1;
        if (!S->x && sb8_stores(R, C->rec[i].var, C->low[i], C->high[i], C->t[i])) return 1;
        if (!S->x && sb8_mincoset(S, R, i, C->rec[i].var, C->low[i], C->high[i], C->t[i])) return 1;
    }
    /* And the lifts of sb4, made by hand. */
    for (uint32_t i = 0; i < C->nnode; i++) {
        const uint32_t var = C->rec[i].var;
        if (var == 0) continue;
        const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, C->t[i]);
        const uint32_t f = S->x ? 0 : glimdd_tflags(var - 1, e, e);
        const LIMDD_TARG u = limdd_makenode_flags(var - 1, e, e, f);
        if (sb8_node(S, R, var - 1, e, e, f, u)) return 1;
        if (S->x) continue;
        if (sb8_stores(R, var - 1, e, e, u)) return 1;
        /* ST5a: two equal children give the lift, the store of the node's target read one level up. */
        test_assert(glimdd_node_stab(u) == glimdd_stab_at(var - 1, C->t[i]));
        R->same_support++;
    }
    free(C);
    return 0;
}

static int
sb8(void)
{
    sb8_run_t R;
    memset(&R, 0, sizeof(R));
    for (int x = 0; x < 2; x++) {
        for (int c = 0; c < LGM3_N_CELL; c++) {
            R.cell = &lgm3_cell[c];
            lgs_session_t S = sb_cell_session(R.cell, sb8_cell, &R);
            S.x = x != 0;
            if (lgs_session_run(&S)) {
                fprintf(stderr, "sb8: cell (n, k, q) = (%u, %u, %u), X %s\n", R.cell->n, R.cell->k, R.cell->q, x ? "on" : "off");
                return 1;
            }
        }
    }
    printf("sb8: trivially_trivial through limdd_group on %" PRIu64 " nodes of %d cells without X, the fixtures' and their lifts:"
           " the direct call's answer, flag bit 0 and bit 63 of the node, true on %" PRIu64 "\n",
           R.nodes, LGM3_N_CELL, R.trivial);
    printf("sb8: stab_of_node through limdd_group on the same %" PRIu64 " nodes, s0 and s1 as ST1 reads them: glimdd_node_stab's"
           " handle, and the direct call's; stab_extend at the node's level and each level above, %" PRIu64 " reads, glimdd_stab_at's;"
           " %" PRIu64 " lifts made by hand with the store of their target read one level up\n",
           R.stores, R.extends, R.same_support);
    printf("sb8: min_coset through limdd_group on the %" PRIu64 " nodes of the cells: NODE on random labels the direct call's L* and"
           " undo, EDGE glimdd_edge_canonical's label (at h = 1 on %" PRIu64 "), and NODE then EDGE on one label at stores 1, each"
           " mode its own entry\n",
           R.mincoset, R.edge_trivial);
    printf("sb8: with X, M2's stub on %" PRIu64 " nodes of the same cells: false, bit 63 clear; stab_of_node, stab_extend and"
           " min_coset NULL\n",
           R.x_nodes);
    test_assert(R.mincoset > 0 && R.edge_trivial > 0 && R.edge_trivial < R.mincoset);
    return 0;
}

/* --- ca13: the refusals of ST1 and ST3 ------------------------------------------------------------ */

#if defined(__SANITIZE_ADDRESS__)
#define SB_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define SB_ASAN 1
#endif
#endif

#ifdef SB_ASAN
/*
 * A child that stops leaves its session behind, held through its threads; LeakSanitizer may not find
 * those threads in a forked child and call it a leak, so the child leaves before LeakSanitizer looks,
 * whose own atexit handler runs after this one: under ASan an exit() of a child reads as status 1.
 */
static void
sb_child_leave(void)
{
    _exit(1);
}
#endif

/* What the last child said on stderr. */
static char sb_child_said[4096];

/*
 * Runs body(arg) in a child, its stderr in a pipe: it must end with the exit status, saying text, or
 * with status 0 saying nothing. From main, with Lace stopped, so that the fork copies one thread.
 */
static int
sb_fork(void (*body)(const void *), const void *arg, int status, const char *text, const char *what)
{
    int fd[2];
    test_assert(pipe(fd) == 0);
    fflush(stdout);
    fflush(stderr);
    const pid_t pid = fork();
    test_assert(pid >= 0);
    if (pid == 0) {
        close(fd[0]);
        if (dup2(fd[1], 2) < 0) _exit(2);
#ifdef SB_ASAN
        if (atexit(sb_child_leave) != 0) _exit(2);
#endif
        body(arg);
        _exit(0);
    }
    close(fd[1]);
    size_t len = 0;
    for (;;) {
        const ssize_t r = read(fd[0], sb_child_said + len, sizeof(sb_child_said) - 1 - len);
        if (r <= 0) break;
        len += (size_t)r;
    }
    sb_child_said[len] = '\0';
    close(fd[0]);
    int st = 0;
    test_assert(waitpid(pid, &st, 0) == pid);
    const bool said = status == 0 ? len == 0 : strstr(sb_child_said, text) != NULL;
    if (!WIFEXITED(st) || WEXITSTATUS(st) != status || !said) {
        fprintf(stderr, "%s: wanted exit status %d saying \"%s\"; wait status %d, it said:\n%s\n", what, status, status == 0 ? "" : text,
                st, sb_child_said);
        return 1;
    }
    return 0;
}

/* A child's call: glimdd_node_stab or glimdd_stab_at, on the leaf or on a node |0> made by hand. */
typedef struct {
    bool x, node, at;
} ca13_case_t;

static int
ca13_session(const lgs_session_t *S)
{
    const ca13_case_t *c = (const ca13_case_t *)S->ctx;
    LIMDD_TARG t = LIMDD_TERMINAL;
    if (c->node) {
        const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
        t = limdd_makenode_flags(S->n - 1, one, zero, S->x ? 0 : glimdd_tflags(S->n - 1, one, zero));
    }
    const uint64_t h = c->at ? glimdd_stab_at(0, t) : glimdd_node_stab(t);
    /* The leaf's group, or the store of |0>; with X the leaf read at level 0 is <X_0, X_1>, as ST3X lifts its 1. */
    test_assert((h == GLIMDD_STAB_TRIVIAL) == (!c->node && !(S->x && c->at)));
    return 0;
}

static void
ca13_child(const void *arg)
{
    ca13_case_t c = *(const ca13_case_t *)arg;
    lgs_session_t S = lgs_session_of(2, 0, 2, QISQ2_MAP, ca13_session);
    S.x = c.x;
    S.workers = 1;
    S.ctx = &c;
    if (lgs_session_run(&S) != 0) _exit(2);
}

/*
 * CA13's rows of step T2 (design 0.4, 7.1), inverted by milestone M4 (design_m4.md 8.1), which lifts the
 * refusals of glimdd_node_stab and glimdd_stab_at: with X and without it the calls come back, on the leaf
 * and on a node, and the child exits 0 saying nothing; a refusal left in place fails here.
 */
static int
ca13(void)
{
    uint32_t children = 0;
    for (int at = 0; at < 2; at++) {
        for (int node = 0; node < 2; node++) {
            const char *const fn = at ? "glimdd_stab_at" : "glimdd_node_stab";
            char what[128];
            ca13_case_t c = { true, node != 0, at != 0 };
            snprintf(what, sizeof(what), "ca13: %s on %s with X", fn, node ? "a node" : "the leaf");
            if (sb_fork(ca13_child, &c, 0, "", what)) return 1;
            c.x = false;
            snprintf(what, sizeof(what), "ca13: %s on %s without X", fn, node ? "a node" : "the leaf");
            if (sb_fork(ca13_child, &c, 0, "", what)) return 1;
            children += 2;
        }
    }
    printf("ca13: %u children: glimdd_node_stab and glimdd_stab_at, on the leaf and on a node, come back, exit 0 and silent,"
           " in a session with X and without it\n",
           children);
    return 0;
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_stab")) return 1;
    printf("test_limdd_gen_stab: the parts of steps T1, T2, T4 and T5, SB1 to SB8 on nodes built by hand and on the corpus, and"
           " CA13's refusals of ST1 and ST3\n");
    if (lgs_part("sb1") && sb1()) return 1;
    if (lgs_part("sb2") && sb2()) return 1;
    if (lgs_part("sb3") && sb3()) return 1;
    if (lgs_part("sb4") && sb4()) return 1;
    if (lgs_part("sb5") && sb5()) return 1;
    if (lgs_part("sb6") && sb6()) return 1;
    if (lgs_part("sb7") && sb7()) return 1;
    if (lgs_part("sb8") && sb8()) return 1;
    if (lgs_part("ca13") && ca13()) return 1;
    return 0;
}
