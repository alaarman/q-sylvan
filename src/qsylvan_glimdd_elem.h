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
 * Exact elements of the label group of the generalised LIMDD: dense arithmetic in
 * G(k,q) and G(k,q,X) over the columns of a level (qsylvan_glimdd_sets.h), apart from
 * the interned labels. The stabiliser routines of later milestones form many
 * intermediate products per call, and interning each would flood the label table.
 *
 * THE ELEMENT
 *
 * An element at level l is (p, d, x), the matrix w_2q^p D(d) X^x on Q_l, where w_n =
 * exp(2 pi i / n):
 *
 * D(d) X^x takes a vector v to the vector whose entry y is v(y XOR x) w_q^{f_d(y)}, with f_d(y)
 * the sum of the d_a over the sets a inside y.
 *
 * Its phase digit p is always in Z_2q, with or without X: the scalars of a stabiliser
 * of the family with X need w_2q. A diagonal stabiliser element has p even, and stands
 * for a row over Z_q: [d ..., c], with c = p/2 in the last lane.
 *
 * Its digits d are in Z_q, one per column of its level, top block first, and x is a
 * mask of qubits inside Q_l. Every routine keeps these ranges and relies on them,
 * which a Debug build asserts. Lanes that come as a row or as a digit vector, on the
 * other hand, are read modulo q, as in the Howell routines.
 *
 * X-PARTS
 *
 * Qubit j is bit j % 64 of word j / 64 of an X-part: the layout of a basis state for
 * apply_basis, so that bits ^= x needs no conversion. Since level 0 is the root,
 * "top-most qubit first" means lowest qubit index first.
 *
 * MEMORY
 *
 * An element's digits live in a scratch frame (qsylvan_glimdd_scratch.h) of the caller,
 * from xel_alloc, and a routine that gives an element writes into one that already
 * exists at the right level. It may be one of the inputs, unless a routine says
 * otherwise. Temporaries come from a frame the routine opens and closes, on any thread.
 * No routine makes a Lace call, and all are safe to run on any number of workers at
 * once, as they only read the session's tables.
 *
 * The session's tables are glimdd_sets_init's. A ring Z_q is given to the routines
 * that compute in it, as to the Howell routines.
 *
 * COST
 *
 * O(M_l) per product, plus O(sum over the nonzero digits on sets a of r 2^{|a cap x|})
 * for Psi, with r for the arity. Dense on purpose: this follows the theory note line by
 * line and feeds Howell rows directly. At k >= 1 it is validation scale: M_l = 990 at
 * 44 qubits with k = 1.
 *
 * THE K0 ALGEBRA
 *
 * Under k0 (qsylvan_glimdd_sets.h, THE ALGEBRA) column c of level l is the qubit l + c, so
 * Psi(d, r) is d with the digits on the qubits of r negated, and Phi(d, r) the sum of those
 * digits. Psi, Phi, the products, the node maps and the bra action are then one pass over
 * the lanes, with no column map and no frame of their own; the lanes, phases and masks they
 * give are the general paths', bit for bit.
 *
 * THE CONVERSIONS
 *
 * At the end of this file, the only routines here that need more than the set codec's
 * tables: xel_from_lim, xel_to_lim, xel_from_body and xel_to_body read and write the body
 * and LIM tables of a session (qsylvan_glimdd_label.h). Those that write need a Lace worker,
 * as every lookup does.
 */

#ifndef QSYLVAN_GLIMDD_ELEM_H
#define QSYLVAN_GLIMDD_ELEM_H

#include <assert.h>
#include <stdbool.h>
#include <stdint.h>

#include <sylvan_platform.h>    /* ctz_uint64 */

#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_zn.h"
#include "qsylvan_limdd_lim.h"
#include "qsylvan_limdd_pauli.h"
#include "sylvan_edge_weights.h"

#ifdef __cplusplus
extern "C" {
#endif

/* --- X-parts ------------------------------------------------------------- */

/** A set of qubits as a mask. */
typedef struct {
    uint64_t w[LIMDD_PAULI_WORDS];
} glimdd_xmask_t;

/** Whether x has qubit j. */
static inline bool
glimdd_xmask_has(const glimdd_xmask_t *x, uint32_t j)
{
    return (x->w[j / 64] >> (j % 64)) & 1;
}

/** Flip qubit j of x. */
static inline void
glimdd_xmask_flip(glimdd_xmask_t *x, uint32_t j)
{
    x->w[j / 64] ^= UINT64_C(1) << (j % 64);
}

/** Whether x has no qubit. */
static inline bool
glimdd_xmask_is_zero(const glimdd_xmask_t *x)
{
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++)
        if (x->w[i] != 0) return false;
    return true;
}

/** a XOR b. */
static inline glimdd_xmask_t
glimdd_xmask_xor(const glimdd_xmask_t *a, const glimdd_xmask_t *b)
{
    glimdd_xmask_t x;
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) x.w[i] = a->w[i] ^ b->w[i];
    return x;
}

/** The leading bit of a row over GF(2): the lowest qubit of x, UINT32_MAX for no qubit. */
static inline uint32_t
glimdd_xmask_lead(const glimdd_xmask_t *x)
{
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++)
        if (x->w[i] != 0) return i * 64 + ctz_uint64(x->w[i]);
    return UINT32_MAX;
}

/**
 * The note's order on X-parts, top-most qubit first: -1, 0 or 1 as a is less than, equal
 * to or greater than b. At the lowest qubit where they differ, the one holding it is the
 * greater.
 */
static inline int
glimdd_xmask_cmp(const glimdd_xmask_t *a, const glimdd_xmask_t *b)
{
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) {
        const uint64_t diff = a->w[i] ^ b->w[i];
        if (diff != 0) return (a->w[i] >> ctz_uint64(diff)) & 1 ? 1 : -1;
    }
    return 0;
}

/* --- Elements ------------------------------------------------------------ */

/** The element w_2q^p D(d) X^x at a level. */
typedef struct {
    uint32_t       p;               /* phase digit in Z_2q */
    uint32_t       level;           /* digits on the sets of Q_level, in its dense layout */
    glimdd_xmask_t x;
    glimdd_dig_t  *d;               /* M_level digits in Z_q, top block first */
} glimdd_xel_t;

/** The identity at a level, in the innermost open frame. */
glimdd_xel_t xel_alloc(uint32_t level);

/** e becomes the identity of its level. */
void xel_set_identity(glimdd_xel_t *e);

/** dst becomes src, at the same level. */
void xel_copy(glimdd_xel_t *dst, const glimdd_xel_t *src);

/** Whether a equals b; both are at one level. */
bool xel_eq(const glimdd_xel_t *a, const glimdd_xel_t *b);

/**
 * Psi and Phi of the note's lem:conj, by which conjugation with X^r takes D(d) to
 * w_q^Phi D(Psi), over the nonzero digits of the M_level lanes d, unranking their columns. Fills the M_level lanes of psi,
 * which may be d, and returns Phi. The digit on a set a is added, times (-1)^|b|, to the
 * digit of the set (a minus r) plus b, for every subset b of a and r; where that set is
 * empty it goes to Phi instead. r is inside Q_level.
 */
uint32_t xel_psi_phi(const glimdd_zn_t *Z, uint32_t level, const glimdd_dig_t *d, const glimdd_xmask_t *r,
                     glimdd_dig_t *psi);

/** dst = a b = (p_a + p_b + 2 Phi(d_b, x_a), d_a + Psi(d_b, x_a), x_a XOR x_b). */
void xel_mul(const glimdd_zn_t *Z, glimdd_xel_t *dst, const glimdd_xel_t *a, const glimdd_xel_t *b);

/** dst = a^-1, the element (-p + 2 Phi(-d, x), Psi(-d, x), x): X^x D(-d) times the scalar w_2q^-p. */
void xel_inv(const glimdd_zn_t *Z, glimdd_xel_t *dst, const glimdd_xel_t *a);

/** dst = a^n, a diagonal: its powers repeat with period 2q, so n = 2q - 1 inverts it. */
void xel_dpow(const glimdd_zn_t *Z, glimdd_xel_t *dst, const glimdd_xel_t *a, uint32_t n);

/** dst = the product of count elements in order, the identity for none. */
void xel_prod(const glimdd_zn_t *Z, glimdd_xel_t *dst, const glimdd_xel_t *elems, uint32_t count);

/**
 * phi_x on a row [d ..., c] of M_level + 1 lanes: the row of w_q^c D(d) conjugated by X^x,
 * which is [Psi(d, x) ..., c + Phi(d, x)]. out may be row.
 */
void xel_phi_row(const glimdd_zn_t *Z, uint32_t level, const glimdd_dig_t *row, const glimdd_xmask_t *x,
                 glimdd_dig_t *out);

/** pi_top: the first glimdd_level_T(e->level) digits of e, a view and no copy. */
static inline const glimdd_dig_t *
xel_ptop(const glimdd_xel_t *e)
{
    return e->d;
}

/** dst, at its own level, becomes the diagonal element of the row [d ..., c] of M + 1 lanes: p = 2c, x = 0. */
void xel_row_elem(const glimdd_zn_t *Z, const glimdd_dig_t *row, glimdd_xel_t *dst);

/** row, of M + 1 lanes, becomes [d ..., c] for a diagonal e with x = 0 and an even p = 2c. */
void xel_elem_row(const glimdd_xel_t *e, glimdd_dig_t *row);

/** xel_chibit's general path, which unranks the column: call xel_chibit. */
uint32_t xel_chibit_sparse(uint32_t level, uint32_t col, const glimdd_xmask_t *r);

/**
 * The sign chi_a(r) = (-1)^|a cap r| of the set a at column col of a level, as a bit: 0 for +1, 1 for -1.
 * Under k0, bit level + col of r. Inline, as R4X and K' ask it per column and per row.
 */
static inline uint32_t
xel_chibit(uint32_t level, uint32_t col, const glimdd_xmask_t *r)
{
    if (glimdd_sets_k0()) {
        assert(col < glimdd_level_M(level));
        return glimdd_xmask_has(r, level + col) ? 1 : 0;
    }
    return xel_chibit_sparse(level, col, r);
}

/** chi_a(r) = (-1)^|a cap r|, for the set a at column col of a level. */
int xel_chi(uint32_t level, uint32_t col, const glimdd_xmask_t *r);

/** Whether e is in D_{k-1}: diagonal, p even, no top digit. */
bool xel_in_Dk1(const glimdd_xel_t *e);

/*
 * The node maps, from level l+1 to level l < n, and back. They move blocks of columns:
 * block r of level l is the C(n-l-1, r-1) sets holding l, then block r of level l+1.
 */

/** dst at level l = I (x) e, for e at level l + 1. */
void xel_tensor(glimdd_xel_t *dst, const glimdd_xel_t *e);

/**
 * dst at level l = ctl_l(g), for g in D_{k-1} at level l + 1: each digit of g, on a set b,
 * lands on {l} u b, and g's phase becomes the digit of {l}.
 */
void xel_ctl(glimdd_xel_t *dst, const glimdd_xel_t *g);

/**
 * out becomes the row, at level l, of the product of ctl_l(g) and I (x) u, for rows u and g at
 * level l + 1 (u = [d ..., c], g = [e ..., c'], g with no top digit). The digits of u keep their
 * sets, none of which holds l, and c stays the phase; each digit of g goes to its set with l
 * added, and c' becomes the digit of {l}. out has M_l + 1 lanes and is neither input.
 */
void xel_node_row(const glimdd_zn_t *Z, uint32_t level, const glimdd_dig_t *u, const glimdd_dig_t *g,
                  glimdd_dig_t *out);

/**
 * The layer split of the note's lem:split, of g at level l < n: g = ctl_l(gt) X_l^xtop (I (x) A),
 * so for states u and w on Q_{l+1}:
 *     g (|0> u + |1> w) = |0> A u + |1> gt A w    with xtop = 0,
 *                       = |0> A w + |1> gt A u    with xtop = 1.
 * A and gt are at level l + 1. A has g's scalar, and gt = w_q^c D(dt) has c from the digit
 * on {l} and dt_b from the digit on {l} u b.
 */
void xel_split(const glimdd_xel_t *g, uint32_t *xtop, glimdd_xel_t *A, glimdd_xel_t *gt);

/**
 * The bra action on a basis state: <b| D(d) X^x = w_q^{f_d(b)} <b XOR x|, and the scalar
 * w_2q^p stays with the caller. bits is a basis state of LIMDD_PAULI_WORDS words with qubit j
 * at bit j % 64 of word j / 64, as for a label's apply_basis: it becomes b XOR x, and the
 * bits outside Q_level are neither read nor changed. Returns f_d(b) mod q, summed in 64 bits.
 */
uint32_t xel_apply_basis(const glimdd_zn_t *Z, const glimdd_xel_t *e, uint64_t *bits);

/* --- Conversions, in a session ---------------------------------------------- */

/**
 * The element of a label at a level it acts inside: its digits and x, in the innermost open frame,
 * with p = 0 and the scalar in *lambda. A read per cell of its body.
 */
glimdd_xel_t xel_from_lim(LIMDD_LIM l, uint32_t level, EVBDD_WGT *lambda);

/**
 * The label lambda w_2q^p D(d) X^x; LIMDD_LIM_ZERO if lambda is EVBDD_ZERO, with no cell touched.
 * p must be even where the omega table lacks the odd powers (qisq2 at q = 8), which a Debug build
 * asserts. x must be 0 in a group without X.
 */
LIMDD_LIM xel_to_lim(const glimdd_xel_t *e, EVBDD_WGT lambda);

/** What xel_to_body keeps of an element's phase, and how xel_from_body reads a word. */
typedef enum {
    GLIMDD_WORD_BODY,       /* the body index alone: no phase word, and p comes back 0 */
    GLIMDD_WORD_ROW,        /* a row, x = 0 and p even: the row word c << 40 | body, c = p / 2 in Z_q */
    GLIMDD_WORD_FIBRE,      /* a fibre: the row word p << 40 | body, p in Z_2q and unhalved */
} glimdd_word_kind_t;

/**
 * The element of a word of that kind, in the innermost open frame, at a level its digits and X
 * cells lie inside. It writes the lanes as it walks: a read per cell, and no decoded form. A row's
 * body has no X cell, which a Debug build asserts.
 */
glimdd_xel_t xel_from_body(uint64_t word, glimdd_word_kind_t kind, uint32_t level);

/**
 * The body of (x, d), as a word of that kind: every lookup checked, a lookup per digit and per
 * nonzero word of x. A row's x = 0 and its even p are asserted in a Debug build.
 */
uint64_t xel_to_body(const glimdd_xel_t *e, glimdd_word_kind_t kind);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_ELEM_H
