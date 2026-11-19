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
 * Oracles of milestone M4, G(k,q,X) with X in the group, beyond limdd_gen_oracle.h and
 * limdd_gen_oracle_m3.h, whose code M4 leaves as it is (design_m4.md 0.1). Test code only. What they
 * compute comes from the definitions of the note (glimdd-fully-reduced.tex), by enumeration on dense
 * vectors, never from the library's canonical form; where a result must become a library handle, the
 * last step is the library's intern, whose Debug check recomputes the form it is given.
 *
 * Step U0 made this header; each later step adds what its parts need here (design 0.1 names them: the
 * class of a node by its children's two groups up to D_{k-1}, K, K' and the parity by enumeration, the split enumeration of lem:split,
 * an orbit counter over Pauli words, CSS coset states, and the streams of nodes the parts run on). As of
 * step U2 it holds the bridge from a brute-force stabiliser to a store, and back from an element:
 *
 * - THE STORE OF A GROUP (lgo4_store_set, lgo4_store). The note's lem:LRtheta describes a stabiliser S
 *   at a level by three things, which qsylvan_glimdd_module.h interns: L(S), its elements without
 *   X-part, each a row over Z_q of digits d and a phase c (the digits on the level's columns in order (15), and c with
 *   the scalar w_q^c = w_2q^(2c)); the reduced echelon basis of R(S), the X-parts of S, over GF(2), each X-part
 *   led by its top-most qubit; and for each basis vector the least element of S with
 *   that X-part, by the note's order (digits first, top block first, then the phase in Z_2q). Here all
 *   three come from the elements of S one by one: the rows are put in Howell form over Z_q, the basis
 *   is eliminated here bit by bit, and each fibre's least element is the least of its members by
 *   enumeration. A self-check follows: |L(S)| 2^t must equal |S|, every X-part's fibre must be
 *   found, and every scalar must be a power of w_2q, with an even power where the X-part is 0.
 * - CONVERSIONS. The oracle has qubit i of an m-qubit state at bit m - 1 - i of a basis index, and
 *   numbers its sets in its own way; the library has the global qubit j at bit j of an X-part, and a
 *   level's columns. lgo4_cols maps the library's columns of a level to the oracle's sets,
 *   lgo4_xmask an oracle X-part to a library mask, and lgo4_to_xel an oracle LIM of a stabiliser to the
 *   library's element (p, d, x); lgo4_from_xel (step U2) takes a library element back to the oracle's LIM,
 *   so that the oracle can apply it to a dense vector.
 * - STREAMS OF NODES (step U3; lgo4_node_make): a node's two children and high label, of kinds picked for what
 *   they put in the children's groups (cosets, GHZ states, eigenvectors of LIMs with X-parts, X-symmetric
 *   states, hypergraph-like phases, factors with odd powers of w_2q, skippable labels, unfolded and equal
 *   children).
 * - K' BY ENUMERATION (step U3; lgo4_kp_brute, lgo4_r0_node, lgo4_zc_class): K, K', the parity, R(v) with
 *   x_var = 0, Z_C, the 2-part's rounds and the odd part's cuts from the definitions over enumerated groups
 *   (prop:xzero and the lemmas of sec:kprime as statements, not as an algorithm); R(v) with x_var = 0 once
 *   more from the node's own group, and Z_C once more from the class of prop:class.
 * - THE STREAMS OF R4X (step U4; lgo4_r4x_node_make): U3's kinds and three more, X-symmetric states under a
 *   diagonal LIM, states with odd powers of w_2q as phases, and eigenvector pairs of one LIM, so that R4X meets
 *   the branches that U3's kinds leave aside.
 * - A NODE'S CLASS BY PAIRS (step U4; lgo4_class_pairs): the least element of the untwisted class of prop:class
 *   (the free factor D_{k-1} times the first child's group, the label and the second child's group), with the
 *   twisted coset where asked, and |Z_C|, from the products of one member of the first group and one of the
 *   second for each class of each group modulo D_{k-1}, which leaves far fewer products
 *   than the class has members. With lgo4_from_lim (step U4), which takes a library label to the oracle's LIM
 *   with its scalar, it is the third of the oracles R4X's part compares with, beside M1's TRUE class and
 *   formula class (limdd_gen_oracle.h).
 * - CSS COSET STATES (step U7; lgo4_css_state, lgo4_css_counts): the 0/1 vector of the solutions of parity
 *   constraints, and its per-level counts with X in the group as design 5 derives them, which is no lemma of the
 *   note: one orbit of residuals at every level, and a level skipped iff the unit vector of its qubit lies in the
 *   code. The orbit counter over Pauli words that design 0.1 names is limdd_gen_oracle.h's lgo_level_counts at
 *   (k,q) = (0,2) with X, whose group is the Pauli words times a scalar (the note's cor:known (a)).
 *
 * Every function that can fail returns 0, or 1 with a message on stderr naming what failed; each caller
 * checks it (design 7's conventions). Those that intern or convert need a session of the group with X open,
 * and a Lace worker, as the intern does; the streams and the enumerations of step U3 need neither. Every
 * function is static inline, so a test that calls part of the header builds with -Wall -Wextra -Werror.
 */

#ifndef LIMDD_GEN_ORACLE_M4_H
#define LIMDD_GEN_ORACLE_M4_H

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"

#include "limdd_gen_oracle.h"

/* --- Conversions ------------------------------------------------------------------------------- */

/**
 * col[c] = the oracle's set index of the library's column c at level, for G the group of the level's
 * qubits (G->m = n - level). 1 if a column has no set of G.
 */
static inline int
lgo4_cols(const lgo_group_t *G, uint32_t level, int *col)
{
    const uint32_t n = glimdd_sets_n(), M = glimdd_level_M(level);
    if (level > n || G->m != (int)(n - level) || (int)M != G->M) {
        fprintf(stderr, "lgo4_cols: level %u of %u qubits has %u columns; the oracle's group %d qubits and %d sets\n", level, n,
                M, G->m, G->M);
        return 1;
    }
    for (uint32_t c = 0; c < M; c++) {
        glimdd_set_t a;
        glimdd_col_set(level, c, &a);
        uint32_t mask = 0;
        for (uint32_t i = 0; i < a.r; i++) {
            if (a.a[i] < level || a.a[i] >= n) {
                fprintf(stderr, "lgo4_cols: column %u at level %u holds qubit %u\n", c, level, (unsigned)a.a[i]);
                return 1;
            }
            mask |= lgo_qubit_bit(G->m, (int)(a.a[i] - level));
        }
        col[c] = G->pos[mask];
        if (col[c] < 0 || G->arity[col[c]] != (int)a.r) {
            fprintf(stderr, "lgo4_cols: column %u at level %u is no set of the oracle's group\n", c, level);
            return 1;
        }
    }
    return 0;
}

/** The library's mask of the oracle's X-part x on the level's qubits: local qubit i is qubit level + i. */
static inline glimdd_xmask_t
lgo4_xmask(const lgo_group_t *G, uint32_t level, uint32_t x)
{
    glimdd_xmask_t r;
    memset(&r, 0, sizeof(r));
    for (int i = 0; i < G->m; i++)
        if (x & lgo_qubit_bit(G->m, i)) glimdd_xmask_flip(&r, level + (uint32_t)i);
    return r;
}

/**
 * e (an element at level, from xel_alloc) becomes the oracle's g = mu D(d) X^x, mu a power of w_2q:
 * p = that power, d[c] = g's digit on the set of column c, x by lgo4_xmask. 1 if mu is no such power.
 */
static inline int
lgo4_to_xel(const lgo_group_t *G, uint32_t level, const int *col, const lgo_lim_t *g, glimdd_xel_t *e)
{
    const int q2 = 2 * G->q;
    const int p = lgo_root_index(g->mu, q2);
    if (p < 0) {
        fprintf(stderr, "lgo4_to_xel: the scalar %.12g%+.12gi is no power of w_%d\n", g->mu.re, g->mu.im, q2);
        return 1;
    }
    e->p = (uint32_t)p;
    e->x = lgo4_xmask(G, level, g->x);
    for (int c = 0; c < G->M; c++) e->d[c] = (glimdd_dig_t)g->d[col[c]];
    return 0;
}

/**
 * The way back: *g becomes the oracle's LIM of the library's element e (from xel_alloc at level): its scalar
 * the power p of w_2q, the digit of column c on the oracle's set col[c], the X-part read on the level's qubits.
 * 1 if e lies at another level or has a qubit outside the level's.
 */
static inline int
lgo4_from_xel(const lgo_group_t *G, uint32_t level, const int *col, const glimdd_xel_t *e, lgo_lim_t *g)
{
    memset(g, 0, sizeof(*g));
    if (e->level != level) {
        fprintf(stderr, "lgo4_from_xel: an element at level %u read at level %u\n", e->level, level);
        return 1;
    }
    glimdd_xmask_t rest = e->x;
    for (int i = 0; i < G->m; i++) {
        if (!glimdd_xmask_has(&e->x, level + (uint32_t)i)) continue;
        g->x |= lgo_qubit_bit(G->m, i);
        glimdd_xmask_flip(&rest, level + (uint32_t)i);
    }
    if (!glimdd_xmask_is_zero(&rest)) {
        fprintf(stderr, "lgo4_from_xel: an X-part with a qubit outside the %d qubits of level %u\n", G->m, level);
        return 1;
    }
    for (int c = 0; c < G->M; c++) g->d[col[c]] = (uint8_t)e->d[c];
    g->mu = lgo_omega(2 * (long)G->q, (long)e->p);
    return 0;
}

/**
 * *g becomes the oracle's LIM of the library's label L read at level (step U4): its group part by lgo4_from_xel,
 * its scalar the label's weight as a complex number. 1 if the conversion fails.
 */
static inline int
lgo4_from_lim(const lgo_group_t *G, uint32_t level, const int *col, LIMDD_LIM L, lgo_lim_t *g)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    EVBDD_WGT lam = EVBDD_ZERO;
    const glimdd_xel_t e = xel_from_lim(L, level, &lam);
    const int rc = lgo4_from_xel(G, level, col, &e, g);
    glimdd_scratch_close(f);
    if (rc != 0) return 1;
    const complex_t c = weight_as_complex(lam);
    g->mu = lgo_cmul(g->mu, lgo_c((double)c.r, (double)c.i));
    return 0;
}

/* --- The store of a group ------------------------------------------------------------------------ */

/* Whether (pa, da) is less than (pb, db) by the note's order within one X-part: digits, then phase. */
static inline bool
lgo4_less(uint32_t M, uint32_t pa, const glimdd_dig_t *da, uint32_t pb, const glimdd_dig_t *db)
{
    for (uint32_t c = 0; c < M; c++)
        if (da[c] != db[c]) return da[c] < db[c];
    return pa < pb;
}

/**
 * *h = the handle at level of the group B (a set on G, the group of the level's qubits with X, which
 * must be a stabiliser group of the family: every scalar a power of w_2q), interned from its data
 * computed here (the header's comment). 1 with a message if B is no such group or the data fail
 * their self-check.
 */
static inline int
lgo4_store_set(const lgo_group_t *G, uint32_t level, const lgo_set_t *B, uint64_t *h)
{
    *h = 0;
    const uint32_t q = glimdd_session.q, M = glimdd_level_M(level), nc = M + 1;
    if (!glimdd_session.x || !G->X || G->q != (int)q || B->G != G) {
        fprintf(stderr, "lgo4_store_set: the session (q = %u, X %d) and the oracle's group (q = %d, X %d) differ\n", q,
                (int)glimdd_session.x, G->q, (int)G->X);
        return 1;
    }
    int col[LGO_MAX_SETS];
    if (lgo4_cols(G, level, col)) return 1;

    const glimdd_frame_t f = glimdd_scratch_open();
    int bad = 0;

    /* L(S): the elements without X-part, as rows; the form takes a row it does not hold yet. */
    glimdd_mat_t H = glimdd_mat_alloc(2 * nc + 1, nc);
    glimdd_dig_t *const row = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)nc * sizeof(glimdd_dig_t));
    uint64_t ndiag = 0;
    /* R(S): its reduced echelon basis, kept reduced at every insertion. */
    glimdd_xmask_t R[LIMDD_MAX_QUBITS];
    uint32_t t = 0;
    memset(R, 0, sizeof(R));
    for (size_t i = 0; i < B->n && !bad; i++) {
        const lgo_lim_t *g = &B->el[i];
        const int p = lgo_root_index(g->mu, 2 * (int)q);
        if (p < 0) {
            fprintf(stderr, "lgo4_store_set: element %zu has a scalar %.12g%+.12gi, no power of w_%u\n", i, g->mu.re, g->mu.im,
                    2 * q);
            bad = 1;
            break;
        }
        if (g->x == 0) {
            if (p % 2 != 0) {
                fprintf(stderr, "lgo4_store_set: element %zu has no X-part and the odd phase %d\n", i, p);
                bad = 1;
                break;
            }
            ndiag++;
            for (uint32_t c = 0; c < M; c++) row[c] = (glimdd_dig_t)g->d[col[c]];
            row[M] = (glimdd_dig_t)(p / 2);
            if (glimdd_hmember(&glimdd_session.Z, &H, row)) continue;
            memcpy(glimdd_mat_row(&H, H.nrows), row, (size_t)nc * sizeof(glimdd_dig_t));
            H.nrows++;
            glimdd_howell(&glimdd_session.Z, &H);
            continue;
        }
        glimdd_xmask_t v = lgo4_xmask(G, level, g->x);
        for (uint32_t j = 0; j < t; j++)
            if (glimdd_xmask_has(&v, glimdd_xmask_lead(&R[j]))) v = glimdd_xmask_xor(&v, &R[j]);
        if (glimdd_xmask_is_zero(&v)) continue;
        const uint32_t lead = glimdd_xmask_lead(&v);
        for (uint32_t j = 0; j < t; j++)
            if (glimdd_xmask_has(&R[j], lead)) R[j] = glimdd_xmask_xor(&R[j], &v);
        if (t >= LIMDD_MAX_QUBITS) {
            fprintf(stderr, "lgo4_store_set: more than %d independent X-parts\n", LIMDD_MAX_QUBITS);
            bad = 1;
            break;
        }
        R[t++] = v;
    }
    /* Top-most pivot first: ascending lead, by insertion. */
    for (uint32_t a = 1; a < t; a++)
        for (uint32_t b = a; b > 0 && glimdd_xmask_lead(&R[b]) < glimdd_xmask_lead(&R[b - 1]); b--) {
            const glimdd_xmask_t s = R[b];
            R[b] = R[b - 1];
            R[b - 1] = s;
        }

    /* Each fibre's least element, by enumeration of S. */
    glimdd_xel_t *const fib = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)(t > 0 ? t : 1) * sizeof(glimdd_xel_t));
    for (uint32_t j = 0; j < t && !bad; j++) {
        fib[j] = xel_alloc(level);
        bool found = false;
        glimdd_xel_t e = xel_alloc(level);
        for (size_t i = 0; i < B->n && !bad; i++) {
            if (B->el[i].x == 0) continue;
            const glimdd_xmask_t x = lgo4_xmask(G, level, B->el[i].x);
            if (glimdd_xmask_cmp(&x, &R[j]) != 0) continue;
            if (lgo4_to_xel(G, level, col, &B->el[i], &e)) {
                bad = 1;
                break;
            }
            if (!found || lgo4_less(M, e.p, e.d, fib[j].p, fib[j].d)) xel_copy(&fib[j], &e);
            found = true;
        }
        if (!found && !bad) {
            fprintf(stderr, "lgo4_store_set: no element of the group has the X-part of basis vector %u\n", j);
            bad = 1;
        }
    }

    /* The self-check: |L(S)| 2^t = |S|, with |L(S)| from the form's pivots and by count. */
    uint64_t lsize = 1;
    for (uint32_t r = 0; r < H.nrows && !bad; r++) {
        const glimdd_dig_t a = glimdd_mat_row(&H, r)[H.piv[r]];
        lsize *= (uint64_t)(q / (a == 0 ? q : a));
    }
    if (!bad && (lsize != ndiag || t >= 63 || (ndiag << t) != (uint64_t)B->n)) {
        fprintf(stderr, "lgo4_store_set: |L| = %" PRIu64 " by the form and %" PRIu64 " by count, t = %u, |S| = %zu\n", lsize,
                ndiag, t, B->n);
        bad = 1;
    }
    if (!bad) {
        for (uint32_t j = 0; j < t; j++) fib[j].x = R[j];
        *h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &H, t, fib);
    }
    glimdd_scratch_close(f);
    return bad;
}

/** *h = the handle at level of Stab(v), v a nonzero state on the level's qubits in the oracle's order. */
static inline int
lgo4_store(const lgo_group_t *G, uint32_t level, const lgo_cx *v, uint64_t *h)
{
    *h = 0;
    if (!G->enumerable) {
        fprintf(stderr, "lgo4_store: the group of %d qubits at q = %d, k = %d is too large to enumerate\n", G->m, G->q, G->k);
        return 1;
    }
    lgo_set_t B;
    lgo_set_init(&B, G);
    lgo_stab(G, v, &B);
    const int rc = lgo4_store_set(G, level, &B, h);
    lgo_set_free(&B);
    return rc;
}

/* --- Streams of nodes (step U3) ----------------------------------------------------------------- */

/*
 * A node's inputs for K' and NodeStab: two children w0, w1 on the m >= 1 qubits of a group Gc and a high label L1;
 * the node has w0 as its half where its own qubit is 0, and L1 applied to w1 where it is 1. The kinds are chosen for
 * what they put in the children's groups, from the note's sections on K', R4X and NodeStab: X-parts shared by both
 * children or by one, top digits that the label moves, fibres that need an odd power of w_2q, and labels that
 * already lie in the class of the identity. Nothing asks the children to be canonical or inequivalent: K' needs no
 * such premise.
 */

/** The streams' numbers: splitmix64 on the state *s. */
static inline uint64_t
lgo4_rand(uint64_t *s)
{
    uint64_t z = (*s += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

/** A number below n, 0 for n = 0. */
static inline uint32_t
lgo4_below(uint64_t *s, uint32_t n)
{
    return n == 0 ? 0 : (uint32_t)(lgo4_rand(s) % n);
}

/** The kinds of node a stream makes. */
enum {
    LGO4_COSET,     /* children uniform up to i^(linear) on cosets of spans of X-parts: X-parts in both groups */
    LGO4_GHZ,       /* |0..0> + c |1..1>, c a root of unity, under random digits: one X-part, many diagonal phases */
    LGO4_EIGEN,     /* eigenvectors of a LIM with an X-part: its multiple by a power of w_2q stabilises them */
    LGO4_XSYM,      /* s + c X^a s with c = +1 or -1 */
    LGO4_HYPER,     /* the digits' phases w_q^f(y) on all y or on a coset: hypergraph-like states */
    LGO4_Z2Q,       /* top factors |0> + w_2q^j |1>, j even in w0 and odd in w1, over shared or other rest states */
    LGO4_SKIP,      /* equal children, the label an element of D_{k-1} times a stabiliser of the first: in I's class */
    LGO4_UNFOLD,    /* the second child a drawn LIM applied to the first, kept out of the label */
    LGO4_SAME,      /* w1 = w0 under a random label */
    LGO4_NKINDS
};

static const char *const lgo4_kind_name[LGO4_NKINDS] = {
    "coset", "ghz", "eigen", "x-sym", "hyper", "w_2q", "skip", "unfold", "same",
};

/** A node's inputs, in the oracle's order on Gc's qubits; L1 has scalar 1 (a scalar of the label cancels in K'). */
typedef struct {
    lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM];
    lgo_lim_t L1;
    int kind;
} lgo4_node_t;

/* An entry of modulus below 1e-9 becomes an exact 0, so that supports are read exactly. */
static inline void
lgo4_snap(lgo_cx *v, uint32_t N)
{
    for (uint32_t y = 0; y < N; y++)
        if (lgo_cabs(v[y]) < 1e-9) v[y] = lgo_c(0.0, 0.0);
}

/* A random state with entries in {0, 1, -1, i, -i, 2}, not 0. */
static inline void
lgo4_small_state(const lgo_group_t *G, uint64_t *s, lgo_cx *v)
{
    static const double re[6] = { 0, 1, -1, 0, 0, 2 }, im[6] = { 0, 0, 0, 1, -1, 0 };
    for (uint32_t y = 0; y < G->N; y++) {
        const uint32_t c = lgo4_below(s, 6);
        v[y] = lgo_c(re[c], im[c]);
    }
    v[lgo4_below(s, G->N)] = lgo_c(1.0, 0.0);
}

/* A LIM of G with its X-part (any, 0 included) and its digits drawn, scalar 1. */
static inline lgo_lim_t
lgo4_rand_lim(const lgo_group_t *G, uint64_t *s)
{
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    for (int j = 0; j < G->M; j++) d[j] = (uint8_t)lgo4_below(s, (uint32_t)G->q);
    const uint32_t x = G->X ? lgo4_below(s, G->N) : 0;
    return lgo_lim_make(G, x, d, lgo_c(1.0, 0.0));
}

/* A coset of the span of nb random X-parts, shifted, with the phase i^(c . y) at each member y. */
static inline void
lgo4_coset_state(const lgo_group_t *G, uint64_t *s, lgo_cx *v)
{
    memset(v, 0, G->N * sizeof(*v));
    const uint32_t nb = 1 + lgo4_below(s, (uint32_t)G->m), shift = lgo4_below(s, G->N);
    uint32_t span[LGO_MAX_QUBITS], c[LGO_MAX_QUBITS];
    for (uint32_t j = 0; j < nb; j++) span[j] = lgo4_below(s, G->N);
    for (int i = 0; i < G->m; i++) c[i] = lgo4_below(s, 4);
    for (uint32_t sub = 0; sub < (UINT32_C(1) << nb); sub++) {
        uint32_t y = shift;
        for (uint32_t j = 0; j < nb; j++)
            if (sub & (UINT32_C(1) << j)) y ^= span[j];
        uint32_t e = 0;
        for (int i = 0; i < G->m; i++)
            if (y & lgo_qubit_bit(G->m, i)) e += c[i];
        v[y] = lgo_omega(4, (long)(e % 4));
    }
}

/* w_q^f(y) with f the sum of random digits on the sets of G, on all y or on a coset of a random span. */
static inline void
lgo4_hyper_state(const lgo_group_t *G, uint64_t *s, lgo_cx *v)
{
    const lgo_lim_t D = lgo4_rand_lim(G, s);
    const bool coset = lgo4_below(s, 3) == 0;
    lgo_cx u[LGO_MAX_DIM];
    if (coset) {
        lgo4_coset_state(G, s, u);
        for (uint32_t y = 0; y < G->N; y++) u[y] = lgo_c(lgo_cabs(u[y]), 0.0);
    } else {
        for (uint32_t y = 0; y < G->N; y++) u[y] = lgo_c(1.0, 0.0);
    }
    for (uint32_t y = 0; y < G->N; y++) v[y] = lgo_cmul(u[y], G->wq[lgo_fd(G, D.d, y)]);
}

/*
 * An eigenvector of a random LIM h with a nonzero X-part and scalar 1. h^(2q) = I (h^2 is diagonal with entries
 * in <w_q>), so the sum over j < 2q of w_2q^(-e j) h^j applied to a vector lies in the eigenspace of w_2q^e, and
 * w_2q^-e h stabilises it; the first e that leaves a random vector nonzero is taken.
 */
static inline void
lgo4_eigen_state(const lgo_group_t *G, uint64_t *s, lgo_cx *v)
{
    lgo_lim_t h = lgo4_rand_lim(G, s);
    if (h.x == 0) h.x = 1 + lgo4_below(s, G->N - 1);
    lgo_mono_t mh;
    lgo_to_mono(G, &h, &mh);
    lgo_cx seed[LGO_MAX_DIM], hj[LGO_MAX_DIM];
    lgo4_small_state(G, s, seed);
    const int P = 2 * G->q;
    for (int e = 0; e < P; e++) {
        memcpy(hj, seed, G->N * sizeof(*hj));
        for (uint32_t y = 0; y < G->N; y++) v[y] = lgo_c(0.0, 0.0);
        for (int j = 0; j < P; j++) {
            const lgo_cx z = lgo_omega(P, -(long)e * j);
            for (uint32_t y = 0; y < G->N; y++) v[y] = lgo_cadd(v[y], lgo_cmul(z, hj[y]));
            lgo_mono_apply(G, &mh, hj, hj);
        }
        lgo4_snap(v, G->N);
        if (lgo_vnorm(v, G->N) > 1e-6) return;
    }
    /* Every eigenspace met the seed in 0, which a nonzero seed cannot do; keep a nonzero state all the same. */
    memcpy(v, seed, G->N * sizeof(*v));
}

/* A state on the m - 1 qubits below the top one of G, a coset or a small state; 1 for m = 1. */
static inline void
lgo4_rest_state(const lgo_group_t *G, uint64_t *s, lgo_cx *rest)
{
    if (G->m <= 1) {
        rest[0] = lgo_c(1.0, 0.0);
        return;
    }
    lgo_group_t Gr;
    lgo_group_init(&Gr, G->m - 1, G->k, G->q, G->X);
    if (lgo4_below(s, 2)) lgo4_coset_state(&Gr, s, rest);
    else lgo4_small_state(&Gr, s, rest);
}

/* (|0> + w_2q^j |1>) on the top qubit of G, times rest on the others. */
static inline void
lgo4_top_factor(const lgo_group_t *G, uint32_t j, const lgo_cx *rest, lgo_cx *v)
{
    const uint32_t half = G->N / 2;
    const lgo_cx a1 = lgo_omega(2 * G->q, (long)j);
    for (uint32_t y = 0; y < half; y++) {
        v[y] = rest[y];
        v[half + y] = lgo_cmul(a1, rest[y]);
    }
}

/* One child of the kind (LGO4_SKIP, LGO4_UNFOLD and LGO4_SAME draw their first child from the other kinds). */
static inline void
lgo4_child(const lgo_group_t *G, int kind, uint64_t *s, lgo_cx *v)
{
    const uint32_t N = G->N;
    switch (kind) {
    case LGO4_COSET: lgo4_coset_state(G, s, v); break;
    case LGO4_GHZ: {
        const lgo_cx c[5] = { lgo_c(1.0, 0.0), lgo_c(-1.0, 0.0), lgo_c(0.0, 1.0), lgo_omega(2 * G->q, 1), lgo_omega(G->q, 1) };
        memset(v, 0, N * sizeof(*v));
        v[0] = lgo_c(1.0, 0.0);
        v[N - 1] = c[lgo4_below(s, 5)];
        if (N == 2 && lgo_cabs(lgo_csub(v[1], v[0])) < 1e-12) v[1] = lgo_c(-1.0, 0.0);
        lgo_lim_t D = lgo4_rand_lim(G, s);
        D.x = 0;
        lgo_apply(G, &D, v, v);
        break;
    }
    case LGO4_EIGEN: lgo4_eigen_state(G, s, v); break;
    case LGO4_XSYM: {
        lgo_cx u[LGO_MAX_DIM];
        lgo4_small_state(G, s, u);
        const uint32_t a = 1 + lgo4_below(s, N - 1);
        const double c = lgo4_below(s, 2) ? -1.0 : 1.0;
        for (uint32_t y = 0; y < N; y++) v[y] = lgo_cadd(u[y], lgo_cscale(u[y ^ a], c));
        if (lgo_vnorm(v, N) < 1e-9)
            for (uint32_t y = 0; y < N; y++) v[y] = lgo_cadd(u[y], lgo_cscale(u[y ^ a], -c));
        break;
    }
    case LGO4_HYPER: lgo4_hyper_state(G, s, v); break;
    case LGO4_Z2Q: {
        lgo_cx rest[LGO_MAX_DIM];
        lgo4_rest_state(G, s, rest);
        lgo4_top_factor(G, 2 * lgo4_below(s, (uint32_t)G->q) + 1, rest, v);
        break;
    }
    default: lgo4_small_state(G, s, v); break;
    }
    lgo4_snap(v, N);
    if (lgo_vnorm(v, N) < 1e-9) v[lgo4_below(s, N)] = lgo_c(1.0, 0.0);
}

/*
 * The node number `it` of a stream on Gc (m >= 1 qubits, X in the group, enumerable for LGO4_SKIP): its kind is
 * it modulo LGO4_NKINDS. For the kinds of one family both children come from it (the second the first in a fifth
 * of the draws); the label is random, the identity, or diagonal. 0, or 1 with a message.
 */
static inline int
lgo4_node_make(const lgo_group_t *Gc, uint32_t it, uint64_t *s, lgo4_node_t *nd)
{
    memset(nd, 0, sizeof(*nd));
    if (Gc->m < 1 || !Gc->X) {
        fprintf(stderr, "lgo4_node_make: a node needs children of one qubit or more and X in the group\n");
        return 1;
    }
    const uint32_t N = Gc->N;
    nd->kind = (int)(it % LGO4_NKINDS);
    const int first = nd->kind >= LGO4_SKIP ? (int)lgo4_below(s, LGO4_SKIP) : nd->kind;
    lgo4_child(Gc, first, s, nd->w0);
    switch (nd->kind) {
    case LGO4_SKIP: {
        /* L1 = f s: f of D_{k-1}, digits on the sets of at most k qubits and a power of w_q; s of Stab(w0). */
        if (!Gc->enumerable) {
            fprintf(stderr, "lgo4_node_make: a skippable node needs Stab(w0), and the group is too large\n");
            return 1;
        }
        lgo_set_t S;
        lgo_set_init(&S, Gc);
        lgo_stab(Gc, nd->w0, &S);
        const lgo_lim_t g = S.el[lgo4_below(s, (uint32_t)S.n)];
        lgo_set_free(&S);
        uint8_t d[LGO_MAX_SETS];
        memset(d, 0, sizeof(d));
        for (int j = 0; j < Gc->M; j++)
            if (Gc->arity[j] <= Gc->k) d[j] = (uint8_t)lgo4_below(s, (uint32_t)Gc->q);
        const lgo_lim_t f = lgo_lim_make(Gc, 0, d, Gc->wq[lgo4_below(s, (uint32_t)Gc->q)]);
        nd->L1 = lgo_mul(Gc, &f, &g);
        nd->L1.mu = lgo_c(1.0, 0.0);
        memcpy(nd->w1, nd->w0, N * sizeof(lgo_cx));
        return 0;
    }
    case LGO4_UNFOLD: {
        const lgo_lim_t h = lgo4_rand_lim(Gc, s);
        lgo_apply(Gc, &h, nd->w0, nd->w1);
        break;
    }
    case LGO4_SAME: memcpy(nd->w1, nd->w0, N * sizeof(lgo_cx)); break;
    case LGO4_Z2Q: {
        /* The top factors differ by an odd power of w_2q; the rest the same state in half of the draws. */
        lgo_cx rest[LGO_MAX_DIM], rest1[LGO_MAX_DIM];
        lgo4_rest_state(Gc, s, rest);
        if (lgo4_below(s, 2)) memcpy(rest1, rest, (N / 2 > 0 ? N / 2 : 1) * sizeof(lgo_cx));
        else lgo4_rest_state(Gc, s, rest1);
        lgo4_top_factor(Gc, 2 * lgo4_below(s, (uint32_t)Gc->q), rest, nd->w0);
        lgo4_top_factor(Gc, 2 * lgo4_below(s, (uint32_t)Gc->q) + 1, rest1, nd->w1);
        lgo4_snap(nd->w0, N);
        lgo4_snap(nd->w1, N);
        break;
    }
    default: {
        /* w1 = w0, or another of the kind, or one of another family. */
        const uint32_t pick = lgo4_below(s, 10);
        if (pick < 2) memcpy(nd->w1, nd->w0, N * sizeof(lgo_cx));
        else lgo4_child(Gc, pick < 7 ? nd->kind : (int)lgo4_below(s, LGO4_SKIP), s, nd->w1);
        break;
    }
    }
    const uint32_t pick = lgo4_below(s, 20);
    nd->L1 = pick < 3 ? lgo_lim_identity() : lgo4_rand_lim(Gc, s);
    if (pick >= 3 && pick < 6) nd->L1.x = 0;
    return 0;
}

/*
 * The streams of step U4 for R4X (lgo4_r4x_node_make): U3's kinds, and three more whose children make MX4 take its
 * rarer branches. Shared X-parts alone give lifts whose top digits are those of plain products; R4X's half step
 * and its correction of rho_- need lifts whose top digits sit off the lattice the translations reach, and
 * translations that reach only a part of Z_q. So: X-symmetric states multiplied by a diagonal LIM of the group,
 * which leaves their X-parts and gives each fibre element digits on every set (lem:l27); states with phases that
 * are odd powers of w_2q on the sets of up to k + 1 qubits and signs on sets of k + 2, which restrict the diagonal
 * stabilisers to a sublattice; and two eigenvectors of one LIM with an X-part, whose eigenvalues differ by a power
 * of w_2q.
 */
enum { LGO4_XSYMD = LGO4_NKINDS, LGO4_HALFPH, LGO4_EIGPAIR, LGO4_NKINDS_R4X };

static const char *const lgo4_kind_name_r4x[LGO4_NKINDS_R4X] = {
    "coset", "ghz", "eigen", "x-sym", "hyper", "w_2q", "skip", "unfold", "same", "x-sym D", "half phase", "eigen pair",
};

/* A diagonal LIM of G with every digit drawn, scalar 1. */
static inline lgo_lim_t
lgo4_rand_diag(const lgo_group_t *G, uint64_t *s)
{
    lgo_lim_t D = lgo4_rand_lim(G, s);
    D.x = 0;
    return D;
}

/*
 * (I + c_1 X^x1) ... (I + c_nx X^xnx) u, for a small state u and signs c_i = +1 or -1, then a diagonal D of G applied:
 * D X^xi D^-1 times a scalar fixes the result. 1 if it vanishes.
 */
static inline int
lgo4_xsym_d(const lgo_group_t *G, uint64_t *s, uint32_t nx, const uint32_t *xs, lgo_cx *v)
{
    lgo_cx u[LGO_MAX_DIM], t[LGO_MAX_DIM];
    lgo4_small_state(G, s, u);
    for (uint32_t i = 0; i < nx; i++) {
        const double c = lgo4_below(s, 2) ? -1.0 : 1.0;
        for (uint32_t y = 0; y < G->N; y++) t[y] = lgo_cadd(u[y], lgo_cscale(u[y ^ xs[i]], c));
        memcpy(u, t, G->N * sizeof(*u));
    }
    lgo4_snap(u, G->N);
    if (lgo_vnorm(u, G->N) < 1e-9) return 1;
    const lgo_lim_t D = lgo4_rand_diag(G, s);
    lgo_apply(G, &D, u, v);
    return 0;
}

/*
 * |+>^m with the phase w_2q^e_a on the basis states that hold the set a, e_a drawn in Z_2q, for some sets of up to
 * k + 1 qubits, and the sign -1 for some sets of k + 2; in a third of the draws one qubit fixed to a value, in a
 * third one qubit's |1> half doubled.
 */
static inline void
lgo4_halfph_state(const lgo_group_t *G, uint64_t *s, lgo_cx *v)
{
    for (uint32_t y = 0; y < G->N; y++) v[y] = lgo_c(1.0, 0.0);
    const int top = G->k + 2 < G->m ? G->k + 2 : G->m;
    for (uint32_t a = 1; a < G->N; a++) {
        int ar = 0;
        for (uint32_t r = a; r != 0; r &= r - 1) ar++;
        if (ar > top || lgo4_below(s, 10) >= 6) continue;
        const lgo_cx z = ar <= G->k + 1 ? lgo_omega(2 * (long)G->q, (long)lgo4_below(s, 2 * (uint32_t)G->q)) : lgo_c(-1.0, 0.0);
        for (uint32_t y = 0; y < G->N; y++)
            if ((y & a) == a) v[y] = lgo_cmul(v[y], z);
    }
    const uint32_t qb = lgo_qubit_bit(G->m, (int)lgo4_below(s, (uint32_t)G->m)), pick = lgo4_below(s, 3);
    if (G->m >= 2 && pick == 0) {
        const uint32_t keep = lgo4_below(s, 2) ? qb : 0;
        for (uint32_t y = 0; y < G->N; y++)
            if ((y & qb) != keep) v[y] = lgo_c(0.0, 0.0);
    } else if (pick == 1) {
        for (uint32_t y = 0; y < G->N; y++)
            if (y & qb) v[y] = lgo_cscale(v[y], 2.0);
    }
}

/*
 * An eigenvector of h (a LIM with an X-part and scalar 1) for the eigenvalue w_2q^e with the least e from e0 on (cyclic)
 * that leaves the projection of a small state nonzero: the sum over j < 2q of w_2q^(-e j) h^j applied to it.
 */
static inline void
lgo4_eigvec(const lgo_group_t *G, const lgo_lim_t *h, uint32_t e0, uint64_t *s, lgo_cx *v)
{
    lgo_mono_t mh;
    lgo_to_mono(G, h, &mh);
    lgo_cx seed[LGO_MAX_DIM], hj[LGO_MAX_DIM];
    lgo4_small_state(G, s, seed);
    const int P = 2 * G->q;
    for (int i = 0; i < P; i++) {
        const long e = ((long)e0 + i) % P;
        memcpy(hj, seed, G->N * sizeof(*hj));
        for (uint32_t y = 0; y < G->N; y++) v[y] = lgo_c(0.0, 0.0);
        for (int j = 0; j < P; j++) {
            const lgo_cx z = lgo_omega(P, -e * j);
            for (uint32_t y = 0; y < G->N; y++) v[y] = lgo_cadd(v[y], lgo_cmul(z, hj[y]));
            lgo_mono_apply(G, &mh, hj, hj);
        }
        lgo4_snap(v, G->N);
        if (lgo_vnorm(v, G->N) > 1e-6) return;
    }
    memcpy(v, seed, G->N * sizeof(*v));
}

/*
 * The node number it of step U4's stream on Gc (m >= 1 qubits, X in the group): its kind is it modulo
 * LGO4_NKINDS_R4X; U3's kinds come from lgo4_node_make, the three above from here. The label is drawn as there, with
 * scalar 1 (the caller gives it a scalar). 0, or 1 with a message.
 */
static inline int
lgo4_r4x_node_make(const lgo_group_t *Gc, uint32_t it, uint64_t *s, lgo4_node_t *nd)
{
    const uint32_t kind = it % LGO4_NKINDS_R4X;
    if (kind < LGO4_NKINDS) {
        const int rc = lgo4_node_make(Gc, kind + LGO4_NKINDS * (it / LGO4_NKINDS_R4X), s, nd);
        return rc;
    }
    memset(nd, 0, sizeof(*nd));
    if (Gc->m < 1 || !Gc->X) {
        fprintf(stderr, "lgo4_r4x_node_make: a node needs children of one qubit or more and X in the group\n");
        return 1;
    }
    const uint32_t N = Gc->N;
    nd->kind = (int)kind;
    if (kind == LGO4_XSYMD) {
        /* One or two X-parts for w0; for w1 the same, the first alone, the first and another, or their sums. */
        uint32_t xs[2] = { 1 + lgo4_below(s, N - 1), 1 + lgo4_below(s, N - 1) }, x1[2] = { 0, 0 }, n1 = 1;
        const uint32_t nx = N > 2 ? 1 + lgo4_below(s, 2) : 1;
        switch (lgo4_below(s, 4)) {
        case 0: x1[0] = xs[0]; x1[1] = xs[1]; n1 = nx; break;
        case 1: x1[0] = xs[0]; break;
        case 2: x1[0] = xs[0]; x1[1] = 1 + lgo4_below(s, N - 1); n1 = 2; break;
        default: x1[0] = nx == 2 && (xs[0] ^ xs[1]) != 0 ? xs[0] ^ xs[1] : xs[0]; break;
        }
        for (int tries = 0; tries < 8; tries++)
            if (lgo4_xsym_d(Gc, s, nx, xs, nd->w0) == 0) break;
        if (lgo4_below(s, 4) == 0) {
            memcpy(nd->w1, nd->w0, N * sizeof(lgo_cx));
        } else {
            for (int tries = 0; tries < 8; tries++)
                if (lgo4_xsym_d(Gc, s, n1, x1, nd->w1) == 0) break;
        }
    } else if (kind == LGO4_HALFPH) {
        lgo4_halfph_state(Gc, s, nd->w0);
        if (lgo4_below(s, 3) == 0) memcpy(nd->w1, nd->w0, N * sizeof(lgo_cx));
        else lgo4_halfph_state(Gc, s, nd->w1);
    } else {
        lgo_lim_t h = lgo4_rand_lim(Gc, s);
        if (h.x == 0) h.x = 1 + lgo4_below(s, N - 1);
        const uint32_t P = 2 * (uint32_t)Gc->q;
        lgo4_eigvec(Gc, &h, lgo4_below(s, P), s, nd->w0);
        lgo4_eigvec(Gc, &h, lgo4_below(s, P), s, nd->w1);
    }
    for (int c = 0; c < 2; c++) {
        lgo_cx *w = c == 0 ? nd->w0 : nd->w1;
        lgo4_snap(w, N);
        if (lgo_vnorm(w, N) < 1e-9) w[lgo4_below(s, N)] = lgo_c(1.0, 0.0);
    }
    const uint32_t pick = lgo4_below(s, 20);
    nd->L1 = pick < 3 ? lgo_lim_identity() : lgo4_rand_lim(Gc, s);
    if (pick >= 3 && pick < 6) nd->L1.x = 0;
    return 0;
}

/* --- K', its parity and the rounds by enumeration (step U3) ----------------------------------------- */

/*
 * The note's prop:xzero, lem:kp-crt, lem:kp-two and lem:kp-odd read as definitions over enumerated groups: S0, the
 * stabilisers of w0, and S1, those of L1 applied to w1, on Gc (m <= 5 qubits, so at most 32 X-parts). K is the set
 * of X-parts both groups have; for r in K, Delta(r) is s u^-1 with u the first element of S0 and s the first of S1
 * over r; B is the set of sums of a top-digit vector of an element of S0 without X-part and one of S1, closed by
 * enumeration (the top sets those of k + 1 qubits). Then K' = {r in K : top(Delta(r)) in B}, the parity of r its
 * phase digit modulo 2 in Z_2q, R0 the even members of K', Z_C = <w_2q> iff some member of K' is odd; for q =
 * 2^alpha o, K_j = {r in K : top(Delta(r)) - b is 0 modulo 2^j for some b in B}, rounds (dim K_j, dim K_{j+1}) for j
 * < alpha when alpha >= 1, there are top sets and K has more than 0; and with o > 1 the characters chi_a on K of the
 * top sets a, each nonzero one cut if for an r it takes to -1 the digits of top(Delta(r)) on the sets with that
 * character (and 0 elsewhere) differ modulo o from every b in B. On the way it asserts what the lemmas say holds (K
 * and K' subgroups, the parity additive on K', each K_j a subgroup inside the one before, a character's test the
 * same for every r it takes to -1 and passed by every r it fixes, K' the meet of K_alpha and of the kernel modulo
 * o): a failure there is the oracle's or the note's, and comes back as 1 with a message. Nothing here uses a basis,
 * a Howell form or the library.
 */
typedef struct {
    uint32_t N;                                     /* 2^m X-parts, indexed as the oracle's masks */
    bool inK[LGO_MAX_DIM], inKp[LGO_MAX_DIM], odd[LGO_MAX_DIM], inR0[LGO_MAX_DIM];
    uint32_t nK, nKp, nR0;                          /* sizes, powers of 2 */
    bool zc2q;
    uint32_t nrounds, rounds_in[16], rounds_out[16], oddcut;
    uint64_t nB;                                    /* |B| */
} lgo4_kp_t;

/* The number of bits set in x. */
static inline int
lgo4_popcount(uint32_t x)
{
    int c = 0;
    for (; x != 0; x &= x - 1) c++;
    return c;
}

/* log2 of a power of two, or -1. */
static inline int
lgo4_log2(uint64_t n)
{
    if (n == 0 || (n & (n - 1)) != 0) return -1;
    int r = 0;
    while (n > 1) {
        n >>= 1;
        r++;
    }
    return r;
}

/* Whether some b of B (B[key] for the keys of top-digit vectors over Z_q) has every digit of z - b divisible by d. */
static inline bool
lgo4_in_B_mod(const bool *B, uint64_t nkeys, int q, int T, const int *z, int d)
{
    for (uint64_t key = 0; key < nkeys; key++) {
        if (!B[key]) continue;
        uint64_t r = key;
        bool all = true;
        for (int i = 0; i < T && all; i++) {
            const int b = (int)(r % (uint64_t)q);
            r /= (uint64_t)q;
            all = ((z[i] - b) % q + q) % q % d == 0;
        }
        if (all) return true;
    }
    return false;
}

static inline int
lgo4_kp_brute(const lgo_group_t *G, const lgo_set_t *S0, const lgo_set_t *S1, lgo4_kp_t *out)
{
    memset(out, 0, sizeof(*out));
    const int q = G->q, m = G->m;
    const uint32_t N = G->N;
    out->N = N;
    if (!G->X || m > LGO_MAX_QUBITS || S0->G != G || S1->G != G) {
        fprintf(stderr, "lgo4_kp_brute: the groups are not on one group with X\n");
        return 1;
    }
    int top[LGO_MAX_SETS], T = 0;
    for (int j = 0; j < G->M; j++)
        if (G->arity[j] == G->k + 1) top[T++] = j;
    uint64_t nkeys = 1;
    for (int i = 0; i < T; i++) {
        nkeys *= (uint64_t)q;
        if (nkeys > (UINT64_C(1) << 22)) {
            fprintf(stderr, "lgo4_kp_brute: %d top sets at q = %d are too many to enumerate\n", T, q);
            return 1;
        }
    }
    /* The first element of each group over each X-part. */
    size_t u[LGO_MAX_DIM], s[LGO_MAX_DIM];
    for (uint32_t x = 0; x < N; x++) u[x] = s[x] = SIZE_MAX;
    for (size_t i = S0->n; i-- > 0;) u[S0->el[i].x] = i;
    for (size_t i = S1->n; i-- > 0;) s[S1->el[i].x] = i;
    /* B: the top-digit vectors of the diagonal parts, and their sums. */
    bool *L0 = (bool *)calloc(nkeys, sizeof(bool)), *L1 = (bool *)calloc(nkeys, sizeof(bool));
    bool *B = (bool *)calloc(nkeys, sizeof(bool));
    if (L0 == NULL || L1 == NULL || B == NULL) {
        free(L0);
        free(L1);
        free(B);
        fprintf(stderr, "lgo4_kp_brute: out of memory\n");
        return 1;
    }
    for (int g = 0; g < 2; g++) {
        const lgo_set_t *S = g ? S1 : S0;
        bool *L = g ? L1 : L0;
        for (size_t i = 0; i < S->n; i++) {
            if (S->el[i].x != 0) continue;
            uint64_t key = 0;
            for (int t = T; t-- > 0;) key = key * (uint64_t)q + S->el[i].d[top[t]];
            L[key] = true;
        }
    }
    for (uint64_t a = 0; a < nkeys; a++) {
        if (!L0[a]) continue;
        for (uint64_t b = 0; b < nkeys; b++) {
            if (!L1[b]) continue;
            uint64_t ra = a, rb = b, key = 0, pw = 1;
            for (int t = 0; t < T; t++) {
                key += pw * ((ra % (uint64_t)q + rb % (uint64_t)q) % (uint64_t)q);
                ra /= (uint64_t)q;
                rb /= (uint64_t)q;
                pw *= (uint64_t)q;
            }
            out->nB += !B[key];
            B[key] = true;
        }
    }
    free(L0);
    free(L1);

    /* K, Delta's top digits and parity on it, K' and R0. */
    int z[LGO_MAX_DIM][LGO_MAX_SETS];
    memset(z, 0, sizeof(z));
    int bad = 0;
    for (uint32_t x = 0; x < N && !bad; x++) {
        if (u[x] == SIZE_MAX || s[x] == SIZE_MAX) continue;
        out->inK[x] = true;
        out->nK++;
        const lgo_lim_t ui = lgo_inv(G, &S0->el[u[x]]);
        const lgo_lim_t D = lgo_mul(G, &S1->el[s[x]], &ui);
        const int p = lgo_root_index(D.mu, 2 * q);
        if (D.x != 0 || p < 0) {
            fprintf(stderr, "lgo4_kp_brute: Delta of X-part %u has an X-part or a scalar outside <w_%d>\n", x, 2 * q);
            bad = 1;
            break;
        }
        for (int t = 0; t < T; t++) z[x][t] = D.d[top[t]];
        out->odd[x] = (p & 1) != 0;
        out->inKp[x] = lgo4_in_B_mod(B, nkeys, q, T, z[x], q);
        out->nKp += out->inKp[x];
        out->inR0[x] = out->inKp[x] && !out->odd[x];
        out->nR0 += out->inR0[x];
        out->zc2q = out->zc2q || (out->inKp[x] && out->odd[x]);
    }
    for (uint32_t x = 0; x < N && !bad; x++)
        for (uint32_t y = 0; y < N && !bad; y++) {
            if (out->inK[x] && out->inK[y] && !out->inK[x ^ y]) bad = 1;
            if (out->inKp[x] && out->inKp[y] && (!out->inKp[x ^ y] || out->odd[x ^ y] != (out->odd[x] != out->odd[y]))) bad = 2;
        }
    if (bad == 1) fprintf(stderr, "lgo4_kp_brute: K is no subgroup\n");
    if (bad == 2) fprintf(stderr, "lgo4_kp_brute: K' is no subgroup, or the parity is not additive on it\n");

    /* lem:kp-two: K_0 = K down to K_alpha, each a subgroup of the one before. */
    int alpha = 0, o = q;
    while (o % 2 == 0) {
        o /= 2;
        alpha++;
    }
    bool kj[17][LGO_MAX_DIM];
    memset(kj, 0, sizeof(kj));
    uint32_t nj[17];
    memset(nj, 0, sizeof(nj));
    for (int j = 0; j <= alpha && !bad; j++)
        for (uint32_t x = 0; x < N; x++) {
            kj[j][x] = out->inK[x] && lgo4_in_B_mod(B, nkeys, q, T, z[x], 1 << j);
            nj[j] += kj[j][x];
            if (kj[j][x] && j > 0 && !kj[j - 1][x]) bad = 3;
        }
    for (int j = 0; j <= alpha && !bad; j++)
        if (lgo4_log2(nj[j]) < 0) bad = 3;
    if (bad == 3) fprintf(stderr, "lgo4_kp_brute: some K_j is no subgroup inside K_{j-1}\n");
    if (!bad && alpha >= 1 && T > 0 && out->nK > 1) {
        out->nrounds = (uint32_t)alpha;
        for (int j = 0; j < alpha; j++) {
            out->rounds_in[j] = (uint32_t)lgo4_log2(nj[j]);
            out->rounds_out[j] = (uint32_t)lgo4_log2(nj[j + 1]);
        }
    }

    /* lem:kp-odd: the characters of the top sets on K, and the test of each block modulo o. */
    bool kero[LGO_MAX_DIM];
    for (uint32_t x = 0; x < N; x++) kero[x] = out->inK[x] && (o == 1 || lgo4_in_B_mod(B, nkeys, q, T, z[x], o));
    if (!bad && o > 1 && T > 0 && out->nK > 1) {
        uint64_t chi[LGO_MAX_SETS] = { 0 }, seen[LGO_MAX_SETS] = { 0 };
        int nseen = 0;
        bool incut[LGO_MAX_DIM];
        memset(incut, 0, sizeof(incut));
        for (int t = 0; t < T; t++) {
            chi[t] = 0;
            for (uint32_t x = 0; x < N; x++)
                if (out->inK[x] && (lgo4_popcount(x & G->mask[top[t]]) & 1)) chi[t] |= UINT64_C(1) << x;
        }
        for (int t = 0; t < T && !bad; t++) {
            bool again = chi[t] == 0;
            for (int i = 0; i < nseen && !again; i++) again = seen[i] == chi[t];
            if (again) continue;
            seen[nseen++] = chi[t];
            int verdict = -1;
            for (uint32_t x = 0; x < N && !bad; x++) {
                if (!out->inK[x]) continue;
                int zb[LGO_MAX_SETS];
                for (int i = 0; i < T; i++) zb[i] = chi[i] == chi[t] ? z[x][i] : 0;
                const bool in = lgo4_in_B_mod(B, nkeys, q, T, zb, o);
                if (!(chi[t] >> x & 1)) {
                    if (!in) bad = 4;
                } else if (verdict < 0) {
                    verdict = in;
                } else if (verdict != (int)in) {
                    bad = 4;
                }
            }
            if (!bad && verdict == 0) {
                out->oddcut++;
                for (uint32_t x = 0; x < N; x++)
                    if (chi[t] >> x & 1) incut[x] = true;
            }
        }
        if (bad == 4) fprintf(stderr, "lgo4_kp_brute: a character's block test is not as lem:kp-odd (ii) says\n");
        for (uint32_t x = 0; x < N && !bad; x++)
            if (out->inK[x] && kero[x] != !incut[x]) bad = 5;
        if (bad == 5) fprintf(stderr, "lgo4_kp_brute: the kernel modulo o is not the meet of the uncut characters' kernels\n");
    }
    /* lem:kp-crt: K' is the meet of K_alpha and of the kernel modulo o. */
    for (uint32_t x = 0; x < N && !bad; x++)
        if (out->inK[x] && out->inKp[x] != (kj[alpha][x] && kero[x])) bad = 6;
    if (bad == 6) fprintf(stderr, "lgo4_kp_brute: K' is not the meet of the 2-part's and the odd part's kernels\n");
    if (!bad && (lgo4_log2(out->nK) < 0 || lgo4_log2(out->nKp) < 0 || lgo4_log2(out->nR0) < 0)) {
        fprintf(stderr, "lgo4_kp_brute: |K|, |K'| or |R0| is no power of 2\n");
        bad = 7;
    }
    free(B);
    return bad != 0;
}

/*
 * inR0[x] for the X-parts x of the children (Gn has one qubit more, the node's, on top): whether Stab(v), by
 * enumeration of Gn, has an element with X-part x below and none on the node's qubit. The node's own group,
 * apart from K' altogether.
 */
static inline int
lgo4_r0_node(const lgo_group_t *Gn, const lgo_cx *v, bool *inR0)
{
    if (!Gn->enumerable || Gn->m < 1) {
        fprintf(stderr, "lgo4_r0_node: the node's group is too large or has no qubit\n");
        return 1;
    }
    const uint32_t Nc = Gn->N / 2, topbit = lgo_qubit_bit(Gn->m, 0);
    memset(inR0, 0, Nc * sizeof(*inR0));
    lgo_set_t S;
    lgo_set_init(&S, Gn);
    lgo_stab(Gn, v, &S);
    for (size_t i = 0; i < S.n; i++)
        if (!(S.el[i].x & topbit)) inR0[S.el[i].x] = true;
    lgo_set_free(&S);
    return 0;
}

/*
 * *nz = |Z_C| for the untwisted class of prop:class (M1's lgo_class_formula, over the children's own groups S0
 * and S1, those of w0 and of w1, and the label), from the scalars by which that class is closed: q or 2q
 * (lem:scalars). Apart from K' altogether.
 */
static inline int
lgo4_zc_class(const lgo_group_t *Gc, const lgo_set_t *S0, const lgo_set_t *S1, const lgo_lim_t *L1, int *nz)
{
    lgo_set_t C;
    lgo_set_init(&C, Gc);
    lgo_class_formula(Gc, S0, S1, L1, false, &C);
    *nz = lgo_set_scalar_group(&C, L1, NULL);
    lgo_set_free(&C);
    if (*nz != Gc->q && *nz != 2 * Gc->q) {
        fprintf(stderr, "lgo4_zc_class: Z_C has %d elements, neither q = %d nor 2q\n", *nz, Gc->q);
        return 1;
    }
    return 0;
}

/* --- A node's class by pairs (step U4) ----------------------------------------------------------- */

/*
 * The oracle's top sets of G, those of k + 1 qubits, into top[]; returns their number T. A group part's top digits
 * are its digits there, in the oracle's order of the sets, which is order (15).
 */
static inline int
lgo4_top_sets(const lgo_group_t *G, int *top)
{
    int T = 0;
    for (int j = 0; j < G->M; j++)
        if (G->arity[j] == G->k + 1) top[T++] = j;
    return T;
}

/*
 * One member of S for each class of S modulo D_{k-1}, into a new array *out of *n members (the caller frees it): two
 * members are in one class iff they have the same X-part, the same top digits and phase digits (powers of w_2q) of
 * one parity, as then the one times the other's inverse is diagonal with no top digit and a power of w_q as its
 * scalar. 1 with a message if a scalar is no power of w_2q.
 */
static inline int
lgo4_reps(const lgo_group_t *G, const lgo_set_t *S, const int *top, int T, lgo_lim_t **out, size_t *n)
{
    *out = NULL;
    *n = 0;
    lgo_lim_t *r = (lgo_lim_t *)malloc((S->n > 0 ? S->n : 1) * sizeof(lgo_lim_t));
    if (r == NULL) {
        fprintf(stderr, "lgo4_reps: out of memory\n");
        return 1;
    }
    lgo_index_t seen;
    lgo_index_init(&seen);
    int bad = 0;
    for (size_t i = 0; i < S->n && !bad; i++) {
        const lgo_lim_t *g = &S->el[i];
        const int p = lgo_root_index(g->mu, 2 * G->q);
        if (p < 0) {
            fprintf(stderr, "lgo4_reps: member %zu has a scalar %.12g%+.12gi, no power of w_%d\n", i, g->mu.re, g->mu.im, 2 * G->q);
            bad = 1;
            break;
        }
        uint64_t key = g->x;
        for (int t = 0; t < T; t++) key = key * (uint64_t)G->q + g->d[top[t]];
        key = key * 2 + (uint64_t)(p & 1);
        if (lgo_index_find(&seen, key) != LGO_NONE) continue;
        lgo_index_put(&seen, key, (uint32_t)*n);
        r[(*n)++] = *g;
    }
    lgo_index_free(&seen);
    if (bad) {
        free(r);
        *n = 0;
        return 1;
    }
    *out = r;
    return 0;
}

/* Whether the scalar a precedes b in the note's order on scalars: the modulus, then the argument in [0, 2 pi). */
static inline bool
lgo4_scalar_less(lgo_cx a, lgo_cx b)
{
    const double ma = lgo_cabs(a), mb = lgo_cabs(b);
    if (fabs(ma - mb) > LGO_MTOL * fmax(1.0, fmax(ma, mb))) return ma < mb;
    const double aa = lgo_arg02(a), ab = lgo_arg02(b);
    return fabs(aa - ab) > LGO_MTOL && aa < ab;
}

/*
 * The least element *min of the untwisted class of prop:class of the label L1 between the groups S0 and S1 (the free
 * factor D_{k-1} on the left), and with twisted of its union with the class of the inverse of L1 between S0 and S0,
 * all on Gc, from the products a L b for a standing for a class of S0 modulo D_{k-1} and b for one of S1 (of S0 in
 * the twisted part). Each product gives the X-part and top digits of one coset of D_{k-1} in the class, which may set every
 * lower digit to 0 and multiply the scalar by any power of w_q (lem:r4x-orbit (iv)); the least group part is the
 * least X-part and then the least top digits, with the lower digits 0. Over it the class's scalars are the scalars
 * of the products that reach it, times the powers of w_q: *nz of them, a coset of Z_C (lem:normal (i)), so for the
 * untwisted class |Z_C|, which must be q or 2q (lem:scalars (i)); *min takes the least of them. *pairs counts the
 * products. 0, or 1 with a message.
 */
static inline int
lgo4_class_pairs(const lgo_group_t *Gc, const lgo_set_t *S0, const lgo_set_t *S1, const lgo_lim_t *L1, bool twisted,
                 lgo_lim_t *min, int *nz, uint64_t *pairs)
{
    memset(min, 0, sizeof(*min));
    *nz = 0;
    *pairs = 0;
    int top[LGO_MAX_SETS];
    const int T = lgo4_top_sets(Gc, top), q = Gc->q;
    lgo_lim_t *r0 = NULL, *r1 = NULL;
    size_t n0 = 0, n1 = 0;
    if (lgo4_reps(Gc, S0, top, T, &r0, &n0)) return 1;
    if (lgo4_reps(Gc, S1, top, T, &r1, &n1)) {
        free(r0);
        return 1;
    }
    bool have = false;
    uint32_t bx = 0;
    uint8_t bt[LGO_MAX_SETS];
    memset(bt, 0, sizeof(bt));
    lgo_cx mus[4 * LGO_MAX_Q];
    int nmu = 0, bad = 0;
    for (int part = 0; part < (twisted ? 2 : 1) && !bad; part++) {
        const lgo_lim_t L = part == 0 ? *L1 : lgo_inv(Gc, L1);
        const lgo_lim_t *B = part == 0 ? r1 : r0;
        const size_t nB = part == 0 ? n1 : n0;
        for (size_t i = 0; i < n0 && !bad; i++) {
            const lgo_lim_t aL = lgo_mul(Gc, &r0[i], &L);
            for (size_t j = 0; j < nB && !bad; j++) {
                const lgo_lim_t g = lgo_mul(Gc, &aL, &B[j]);
                (*pairs)++;
                int c = 0;
                if (have && g.x != bx) c = g.x < bx ? -1 : 1;
                for (int t = 0; have && c == 0 && t < T; t++)
                    if (g.d[top[t]] != bt[top[t]]) c = g.d[top[t]] < bt[top[t]] ? -1 : 1;
                if (have && c > 0) continue;
                if (!have || c < 0) {
                    have = true;
                    bx = g.x;
                    memset(bt, 0, sizeof(bt));
                    for (int t = 0; t < T; t++) bt[top[t]] = g.d[top[t]];
                    nmu = 0;
                }
                /* The scalars over the group part: this product's times every power of w_q, each kept once. */
                bool known = false;
                for (int u = 0; u < nmu && !known; u++) known = lgo_ceq(mus[u], g.mu, 1e-6);
                for (int e = 0; !known && e < q && !bad; e++) {
                    const lgo_cx z = lgo_cmul(g.mu, Gc->wq[e]);
                    bool dup = false;
                    for (int u = 0; u < nmu && !dup; u++) dup = lgo_ceq(mus[u], z, 1e-6);
                    if (dup) continue;
                    if (nmu == (int)(sizeof(mus) / sizeof(mus[0]))) {
                        fprintf(stderr, "lgo4_class_pairs: more than %zu scalars over one group part\n", sizeof(mus) / sizeof(mus[0]));
                        bad = 1;
                        break;
                    }
                    mus[nmu++] = z;
                }
            }
        }
    }
    free(r0);
    free(r1);
    if (bad) return 1;
    if (!have) {
        fprintf(stderr, "lgo4_class_pairs: an empty class\n");
        return 1;
    }
    min->x = bx;
    memcpy(min->d, bt, sizeof(bt));
    min->mu = mus[0];
    for (int u = 1; u < nmu; u++)
        if (lgo4_scalar_less(mus[u], min->mu)) min->mu = mus[u];
    *nz = nmu;
    if (!twisted && nmu != q && nmu != 2 * q) {
        fprintf(stderr, "lgo4_class_pairs: %d scalars over the least group part, neither q = %d nor 2q\n", nmu, q);
        return 1;
    }
    return 0;
}

/* --- CSS coset states (step U7) ---------------------------------------------------------------------- */

#define LGO4_CSS_MAX_N 20

/*
 * Whether the basis index y (the oracle's order: qubit i at bit n - 1 - i) meets the r parity constraints: the
 * qubits of mask[j] sum to b[j] modulo 2 for each j (b NULL: to 0, the code C of the constraints).
 */
static inline bool
lgo4_css_meets(uint32_t r, const uint32_t *mask, const uint8_t *b, uint32_t y)
{
    for (uint32_t j = 0; j < r; j++)
        if ((uint32_t)(__builtin_popcount(y & mask[j]) & 1) != (b == NULL ? 0u : (uint32_t)(b[j] & 1))) return false;
    return true;
}

/*
 * The coset state of the constraints on n <= LGO4_CSS_MAX_N qubits, as a truth table: tt[y] = 1 iff y meets them,
 * for the 2^n indices y in the oracle's order. *size becomes the number of solutions, 0 if there is none.
 */
static inline int
lgo4_css_state(uint32_t n, uint32_t r, const uint32_t *mask, const uint8_t *b, uint8_t *tt, uint64_t *size)
{
    *size = 0;
    if (n == 0 || n > LGO4_CSS_MAX_N) {
        fprintf(stderr, "lgo4_css_state: %u qubits\n", n);
        return 1;
    }
    for (uint32_t y = 0; y < (UINT32_C(1) << n); y++) {
        tt[y] = lgo4_css_meets(r, mask, b, y) ? 1 : 0;
        *size += tt[y];
    }
    return 0;
}

/*
 * Design 5's per-level counts of a nonempty coset state of the constraints with X in the group, any k and q, by
 * derivation (it is not a lemma of the note). At level i the residuals that are not zero are the solutions with one
 * prefix fixed, each a translate of one coset of the code of the qubits from i on, so one X-part maps any of them to
 * any other: quasi(i) = 1. A residual is skippable iff its half where qubit i is 1 is a diagonal image of the half
 * where it is 0 (the note's lem:orbit); on 0/1 vectors with equal supports only the identity does it, so iff the two
 * halves are equal, iff flipping qubit i keeps the coset, iff the unit vector e_i of qubit i lies in the code C:
 * stored(i) is 0 where e_i lies in C and 1 elsewhere, e_i's membership read by C's definition.
 */
static inline void
lgo4_css_counts(uint32_t n, uint32_t r, const uint32_t *mask, size_t *stored, size_t *quasi)
{
    for (uint32_t i = 0; i < n; i++) {
        quasi[i] = 1;
        stored[i] = lgo4_css_meets(r, mask, NULL, UINT32_C(1) << (n - 1 - i)) ? 0 : 1;
    }
}

#endif // LIMDD_GEN_ORACLE_M4_H
