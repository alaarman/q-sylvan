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
 * Interned labels of the generalised LIMDD (the group G(k,q) or G(k,q,X) of
 * qsylvan_limdd_group.h): the body table, the LIM table, and the scalars.
 *
 * THE BODY
 *
 * The group part (x, d) of a label, of a stabiliser row or of a fibre element is a chain
 * of 16-byte cells in the body table: at most one X cell per nonzero word of x, then the
 * digit list, one nonzero digit per cell. In both kinds word1 is field:24 | tail:40, with
 * tail the next cell's index, 0 at the end of the chain.
 *
 *     X cell:      word0 = word i of the X mask as it stands
 *                  word1 = (0x800000 | i) << 40 | tail
 *     digit cell:  word0 = the set's skey (qsylvan_glimdd_sets.h)
 *                  word1 = digit << 40 | tail, with the digit in [1, q)
 *
 * WHAT WILL SURPRISE YOU
 *
 *   - X cells come first, by strictly ascending word index, nonzero masks only. A lower word
 *     is nearer the head: a label on Q_l has no X cell of a word below l / 64, so that a
 *     split changes the head.
 *   - Word0 of an X cell is a raw mask, any nonzero 64-bit value. No code may read it as a
 *     key or an index. Its top byte is no qubit, and it can equal a skey: the mask of qubits
 *     48, 49 and 50 is 7 << 48, which is skey({0}), and the two cells differ only in word1.
 *     So a reader tests bit 63 of word1, the X flag, first: it is set in an X cell and never
 *     in a digit cell, as digits are below q <= 2^16. Only the accessors below read a cell,
 *     and they assert its kind in a Debug build.
 *   - The digit list is qubit-major and not in the paper's order (15): ascending skey, so by
 *     top qubit, within it arity descending, then lexicographic. Split, ctl and lifts are
 *     prefix operations on it, which order (15) gives only at k = 0. Comparison still
 *     follows the note's def:order, and cmp is the only routine that minds.
 *
 * Equal group parts have equal head indices, and index 0, the empty chain, is the identity
 * body. Digit lists do not depend on the X-part: equal digits have equal digit heads under
 * any X-parts, and that head is the body of the diagonal element with those digits.
 *
 * THE LIM TABLE
 *
 * A label is a bucket: word0 = body index | summary << 40, word1 = the scalar as an
 * EVBDD_WGT. Its handle, the bucket's index, is never 0 and below 2^32. The summary is a
 * function of the body and of k, so labels stay canonical, and answers without reading a
 * cell: top (8 bits), the least qubit the label acts on, 255 for the identity body; has_x
 * (1), it has an X cell; has_low (1), it has a digit of arity <= k; nnz (14), its digit
 * cells, saturated at GLIMDD_NNZ_SAT, with X cells and X bits not counted. Every route to a
 * label must give the same bits, or one body gets two buckets, and every label whose scalar
 * is EVBDD_ZERO is LIMDD_LIM_ZERO. Rows and fibres have no bucket and no summary, so code
 * that reads them tests the kind.
 *
 * CHECKED LOOKUPS
 *
 * llmsset_lookup returns 0 when it cannot claim a bucket, and in all three tables 0 already
 * means something: the empty body, the end of a list, "not computed", no label. So every
 * lookup on them goes through glimdd_lookup, which stops the run naming the table.
 *
 * WHAT THE DEBUG BUILD COUNTS
 *
 * Without NDEBUG thread-local counters count every lookup on the body table and on the LIM
 * table (in glimdd_lookup) and every read of a body cell (in glimdd_cell_read), so that a test
 * can check the costs of the design's table "Cells per operation". No routine dereferences a
 * body cell but through glimdd_cell_read, except the collector's walk, which only reads
 * tails and is not counted; in label.c the compiler holds that. With NDEBUG the counters do
 * not exist.
 *
 * CONCURRENCY
 *
 * Everything in glimdd_session is written by the session's init and quit, and the omega
 * table's entries and the LIM buckets' weights only inside a collection, by its remap of the
 * weights, so all of it is read-only while operations run. Interning is llmsset_lookup, a CAS,
 * and needs a Lace worker. Decoded forms live in the caller's scratch frame
 * (qsylvan_glimdd_scratch.h).
 */

#ifndef QSYLVAN_GLIMDD_LABEL_H
#define QSYLVAN_GLIMDD_LABEL_H

#include <assert.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include <sylvan_int.h>

#include "sylvan_edge_weights.h"
#include "qsylvan_glimdd_elem.h"
#include "qsylvan_limdd_lim.h"

#ifdef __cplusplus
extern "C" {
#endif

/** The bits of a tail index, in word1 of a cell, and of a body index in a row word. */
#define GLIMDD_INDEX_BITS 40
#define GLIMDD_INDEX_MASK ((UINT64_C(1) << GLIMDD_INDEX_BITS) - 1)

/** Bit 23 of a cell's field: an X cell. Its low bits are the word index. */
#define GLIMDD_XFLAG UINT64_C(0x800000)

/** Where nnz saturates in a summary. */
#define GLIMDD_NNZ_SAT ((UINT32_C(1) << 14) - 1)

/* --- The session ---------------------------------------------------------- */

struct glimdd_body_ops;

/**
 * What a session's routines read, written by its init and quit and read-only otherwise, on
 * lines of its own. The omega table's entries are rewritten only inside a collection, and alg
 * also by a test's glimdd_algebra_force (qsylvan_glimdd_group.h), between operations.
 */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    llmsset_t body, lim, stab;
    const struct glimdd_body_ops *codec;
    EVBDD_WGT *omega2q;     /* w_2q^j for j < 2q; EVBDD_ZERO means absent */
    glimdd_zn_t Z;          /* Z_q */
    uint32_t n, k, q;
    glimdd_algebra_t alg;   /* what init resolved, SPARSE or K0; the routines read glimdd_sets_k0() */
    bool x;                 /* the bit flips are in the group */
    bool exact;             /* qisq2 weights */
    bool dual_storage;      /* design 3.3; off by default in M2 */
} glimdd_session_t;

_Static_assert(_Alignof(glimdd_session_t) == SYLVAN_SHARING_PAD && sizeof(glimdd_session_t) % SYLVAN_SHARING_PAD == 0,
               "the session shares no line");

extern glimdd_session_t glimdd_session;

/**
 * The tables and the omega table of a session of glimdd_sets_n() qubits, with the codec tables
 * built, and IDENTITY and ZERO. The sizes are in range (glimdd_group's init checks them), and so
 * are q and the weight type. On complex weights it stops the run with a message if the weight
 * table's tolerance merges two of the 2q powers of w_2q, or one of them with 0. From a Lace worker.
 */
void glimdd_label_init(uint32_t q, bool x, const struct glimdd_body_ops *codec, size_t body_tablesize,
                       size_t lim_tablesize, size_t stab_tablesize);

/** Frees all of it and zeroes IDENTITY and ZERO. From a Lace worker. */
void glimdd_label_quit(void);

/** Switch the session's dual storage (design 3.3), before any stabiliser is interned. */
void glimdd_set_dual_storage(bool on);

/**
 * The checked lookup, of every table. On a full table prints "sylvan: glimdd <name> table is
 * full (<used> of <size> buckets used)" and stops the run with exit status 1. Otherwise
 * returns an index >= 2, as buckets 0 and 1 are reserved, and sets *created to whether the
 * lookup made a cell.
 */
uint64_t glimdd_lookup(llmsset_t table, const char *name, uint64_t a, uint64_t b, int *created);

/* --- Reading a cell ------------------------------------------------------- */

/** A body cell's two words, read once. */
typedef struct {
    uint64_t w0, w1;
} glimdd_cell_t;

#ifndef NDEBUG
extern SYLVAN_TLS uint64_t glimdd_tls_lookups, glimdd_tls_lim_lookups, glimdd_tls_reads;

/** Debug builds only: zero the calling thread's counters of body and LIM lookups and of cell reads. */
void glimdd_count_reset(void);

/** Debug builds only: the body lookups the calling thread made since the last reset, hits too. */
uint64_t glimdd_count_lookups(void);

/** Debug builds only: the LIM lookups the calling thread made since the last reset, hits too. */
uint64_t glimdd_count_lim_lookups(void);

/** Debug builds only: the reads of a body cell the calling thread made since the last reset. */
uint64_t glimdd_count_reads(void);
#endif

/** The one read of a body cell, of an occupied bucket; one call is one read. */
static inline glimdd_cell_t
glimdd_cell_read(uint64_t i)
{
    assert(i >= 2 && i < llmsset_get_size(glimdd_session.body));
    assert(llmsset_is_marked(glimdd_session.body, i));
#ifndef NDEBUG
    glimdd_tls_reads++;
#endif
    const uint64_t *p = (const uint64_t *)llmsset_index_to_ptr(glimdd_session.body, i);
    const glimdd_cell_t c = { p[0], p[1] };
    return c;
}

/** Whether a cell is an X cell. Test this before any other reading of its word0. */
static inline bool
glimdd_cell_is_x(glimdd_cell_t c)
{
    return (c.w1 >> 63) != 0;
}

/** The next cell's index, in both kinds; 0 ends the chain. */
static inline uint64_t
glimdd_cell_tail(glimdd_cell_t c)
{
    return c.w1 & GLIMDD_INDEX_MASK;
}

/** Which word of the mask an X cell holds. */
static inline uint32_t
glimdd_cell_xword(glimdd_cell_t c)
{
    assert(glimdd_cell_is_x(c));
    return (uint32_t)(c.w1 >> GLIMDD_INDEX_BITS) & (uint32_t)(GLIMDD_XFLAG - 1);
}

/** The word of the mask an X cell holds. */
static inline uint64_t
glimdd_cell_mask(glimdd_cell_t c)
{
    assert(glimdd_cell_is_x(c));
    return c.w0;
}

/** A digit cell's skey. */
static inline uint64_t
glimdd_cell_key(glimdd_cell_t c)
{
    assert(!glimdd_cell_is_x(c));
    return c.w0;
}

/** A digit cell's digit, in [1, q). */
static inline glimdd_dig_t
glimdd_cell_digit(glimdd_cell_t c)
{
    assert(!glimdd_cell_is_x(c));
    return (glimdd_dig_t)(c.w1 >> GLIMDD_INDEX_BITS);
}

/* --- Decoded forms --------------------------------------------------------- */

/**
 * A body in scratch: the digit entries in skey order with the cell index of each, cell[i]
 * naming the suffix from entry i, so cell[0], or 0 if n = 0, is the digit head; and the X-part
 * as a mask, with the index and the tail of each X cell, 0 for a zero word. A codec without
 * cells fills only n, x, key and dig.
 */
typedef struct {
    uint32_t       n;
    glimdd_xmask_t x;
    uint64_t       xcell[LIMDD_PAULI_WORDS], xtail[LIMDD_PAULI_WORDS];
    uint64_t      *key;
    glimdd_dig_t  *dig;
    uint64_t      *cell;
} glimdd_sparse_t;

/** Room for cap digit entries in the innermost open frame: 18 bytes each. It holds no entries yet. */
glimdd_sparse_t glimdd_sparse_alloc(uint32_t cap);

/**
 * Walks from body index i, of a label, a row or a fibre, testing each cell's kind, and fills *D
 * with at most cap digit entries, in the arrays D has. Returns 0 if the chain ended, and otherwise
 * the cell of the first digit entry it had no room for. A cell read per X cell and per entry;
 * and with cap = 0 and digits present, the read that finds them.
 */
uint64_t glimdd_body_decode(uint64_t i, uint32_t cap, glimdd_sparse_t *D);

/** The digit cells of a body, by walking it: a read per cell. */
uint32_t glimdd_body_nnz(uint64_t i);

/**
 * A row's or a fibre's body whole, in the innermost open frame: it has no summary, so the
 * chain is walked to size the arrays and then again, and the reads double.
 */
void glimdd_body_decode_all(uint64_t i, glimdd_sparse_t *D);

/**
 * A label's body whole, in the innermost open frame, sized by its summary with no read. A
 * saturated nnz sizes nothing, so such a label is walked first, and the reads double.
 */
void glimdd_lim_decode(LIMDD_LIM l, glimdd_sparse_t *D);

/**
 * The X-part alone, of a body index of a label, a row or a fibre. It stops at the first digit
 * cell or after the cell of word W - 1: at most W cell reads.
 */
void glimdd_body_xmask(uint64_t i, glimdd_xmask_t *x);

/** A label's X-part: no read if its summary says has_x = 0, otherwise glimdd_body_xmask. */
void glimdd_lim_xmask(LIMDD_LIM l, glimdd_xmask_t *x);

/** The digit head alone: where the digit list starts, 0 if it has none. Reads as glimdd_body_xmask. */
uint64_t glimdd_body_digit_head(uint64_t i);

/* --- Building a body ------------------------------------------------------- */

/** Sort n digit entries by skey, in place, in a frame of its own. */
void glimdd_digits_sort(uint32_t n, uint64_t *key, glimdd_dig_t *dig);

/**
 * The body of (x, d), from the back, with key and dig in strictly increasing skey, digits in
 * [1, q), and every lookup checked. The inputs are whole decoded forms, whose cells it may reuse:
 *   1. the digits: the longest suffix of the result's digit list that equals a suffix of an
 *      input's starts the chain, and the other n - s entries take a lookup each;
 *   2. the X cells, from the highest nonzero word down: if an input has the same mask in word
 *      i and its X cell has the tail so far, that cell is the new tail, with no lookup, and
 *      otherwise a lookup.
 * Hash-consing gives the same index either way, so canonicity does not rest on the inputs. The
 * count: (n - s) + the nonzero words of x at or below h, where h is the least, over the inputs
 * with the same digit list, of the highest word in which x differs from that input (none if x
 * equals it, and then no X lookup); with no such input, every nonzero word. No cell is read.
 */
uint64_t glimdd_body_build(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig,
                           const glimdd_sparse_t *const *inputs, uint32_t ninputs);

/**
 * The body of (x, d), for digits in any order. They must be in [1, q) on distinct sets of the
 * session, and x inside the session and 0 in a group without X, which a Debug build asserts;
 * make neither reduces nor drops digits. A lookup per digit and per nonzero word of x, and no
 * read. The digit list comes first and the X cells last, from the highest nonzero word down.
 */
uint64_t glimdd_body_make(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig);

/* --- Summaries and labels -------------------------------------------------- */

/** The four fields of a summary as its 24 bits. */
static inline uint32_t
glimdd_summary_pack(uint32_t top, bool has_x, bool has_low, uint32_t nnz)
{
    assert(top <= 255);
    return top << 16 | (uint32_t)has_x << 15 | (uint32_t)has_low << 14 | (nnz < GLIMDD_NNZ_SAT ? nnz : GLIMDD_NNZ_SAT);
}

/** The summary of (x, d), for digits in any order. */
uint32_t glimdd_summary_of(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key);

/** The label w (body), of the given summary; LIMDD_LIM_ZERO if w is EVBDD_ZERO. One LIM lookup, checked. */
LIMDD_LIM glimdd_lim_intern(uint64_t body, uint32_t summary, EVBDD_WGT w);

/** The label w D(d) X^x, as glimdd_body_make; LIMDD_LIM_ZERO if w is EVBDD_ZERO, with no cell touched. */
LIMDD_LIM glimdd_lim_make(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig,
                          EVBDD_WGT w);

/** The scalar of a label. */
EVBDD_WGT glimdd_lim_weight(LIMDD_LIM l);

/** The label's group part with the scalar w; LIMDD_LIM_ZERO if w is EVBDD_ZERO. One LIM lookup. */
LIMDD_LIM glimdd_lim_with_weight(LIMDD_LIM l, EVBDD_WGT w);

/** The label w I. One LIM lookup. */
LIMDD_LIM glimdd_lim_scalar(EVBDD_WGT w);

/* --- Scalars --------------------------------------------------------------- */

/** w_2q^j for j < 2q. On qisq2 at q = 8 the odd powers are absent, which a Debug build asserts. */
EVBDD_WGT glimdd_omega2q(uint32_t j);

/** The table's entry for j < 2q, as it stands: EVBDD_ZERO where a power is absent. */
EVBDD_WGT glimdd_omega2q_entry(uint32_t j);

/** w_q^j for j < q. */
EVBDD_WGT glimdd_phase(uint32_t j);

/**
 * The p with w = w_P^p, for P = q or P = 2q; false if w is no such power. On exact weights by
 * index with the omega table, as equal values have equal indices there. On complex weights
 * | |w| - 1 | and the distance of arg(w) to the nearest multiple of 2 pi / P are both within
 * limdd_lim_float_tol: that distance in units of 2 pi / P, or in radians once such a unit
 * is shorter than a radian, as the rounding of an argument is in radians and at large P
 * exceeds the band in those short units.
 */
bool glimdd_wgt_phase_digit(EVBDD_WGT w, uint32_t P, uint32_t *p);

/**
 * Of the exponents e = p0 + j step modulo 2q, for a step dividing 2q and p0 < 2q, the one that
 * gives lambda w_2q^e the smallest argument in [0, 2 pi). On complex weights three candidates
 * around -floor(arg / unit), compared by glimdd_wgt_cmp, the first of them on a tie. On exact
 * weights all of the at most 8, each a wgt_mul, by their exact arguments. On qisq2 at q = 8 p0 and
 * step must be even, which a Debug build asserts.
 */
uint32_t glimdd_wgt_best_exponent(EVBDD_WGT lambda, uint32_t p0, uint32_t step);

/**
 * The note's order on scalars: by |w|, then by arg w in [0, 2 pi); negative, 0 or positive as a
 * precedes, equals or follows b. Equal weights give 0. On complex weights, on the double images, a
 * comparison decides only outside the band of limdd_lim_float_tol relative to the larger modulus,
 * floored at limdd_lim_float_tol_abs, and an argument within the band of 2 pi counts as 0: a
 * deterministic function of the values, not transitive within a band. On exact weights it is
 * def:order itself, in Q(sqrt2), with no double image and no band: 0 only for equal weights.
 */
int glimdd_wgt_cmp(EVBDD_WGT a, EVBDD_WGT b);

/* --- The label algebra ------------------------------------------------------- */

/*
 * What each routine costs in body cells is the design's table "Cells per operation", for a label
 * whose nnz is not saturated; a saturated one is walked first, and its reads double. A lookup is
 * one glimdd_lookup, hit or miss. "Build" is the count of glimdd_body_build. All compute in one
 * scratch frame, of their own, and make no Lace call.
 */

/**
 * a b, as matrices in that order, the zero map if either is:
 *     (la D_a X^xa)(lb D_b X^xb) = la lb w_q^Phi(d_b, xa) D(d_a + Psi(d_b, xa)) X^(xa ^ xb).
 * A zero factor or an identity body touches no cell. Otherwise reads c(xa) + c(xb) + nnz_a +
 * nnz_b, the lookups of a build with both as inputs.
 */
LIMDD_LIM glimdd_lim_mul(LIMDD_LIM a, LIMDD_LIM b);

/** a^-1, LIMDD_LIM_ZERO for the zero map. Reads c(x) + nnz, the lookups of a build with a as input. */
LIMDD_LIM glimdd_lim_inverse(LIMDD_LIM a);

/**
 * a^-1 b, with one division of the scalars and without interning 1 / la. a is not the zero map,
 * which a Debug build asserts; a zero b gives ZERO with no cell touched. Costs as glimdd_lim_mul.
 */
LIMDD_LIM glimdd_lim_ldiv(LIMDD_LIM a, LIMDD_LIM b);

/** a b^-1, as glimdd_lim_ldiv: b is not the zero map, and a zero a gives ZERO with no cell touched. */
LIMDD_LIM glimdd_lim_rdiv(LIMDD_LIM a, LIMDD_LIM b);

/**
 * The note's def:order: the X-parts, top-most qubit first; the digits in order (15); the scalars by
 * glimdd_wgt_cmp, with ZERO least. Negative, 0 or positive as a precedes, equals or follows b. It walks
 * the cells and decodes nothing: no lookup, no read if the bodies are equal or only one has an
 * X-part, at most 2 W reads for the X-parts, and at most (k + 1)(nnz_a + nnz_b) for the digits, one
 * pass per arity up to the first difference.
 */
int glimdd_lim_cmp(LIMDD_LIM a, LIMDD_LIM b);

/**
 * The note's lem:split of l, a label on Q_var, which a Debug build asserts: l = ctl_var(gt) X_var^flip
 * (I (x) A'), with *lo = A' and *hi = gt A'. Without an entry at var, flip = 0 and lo = hi = l, with no
 * read and no lookup of either kind. At k = 0, or with no digit whose top qubit is var, it walks the
 * cells it needs and decodes nothing:
 *   no such digit: at most c(x) + 1 reads, and a lookup if word var / 64 of x' is not 0;
 *   k = 0, with one: c(x) + 2 reads at most, and c' lookups, c' the nonzero words of x';
 *   k >= 1, with some: c(x) + nnz reads, and c' lookups, and if gt has digits a build for hi on the
 *   tail, with c' more.
 * LIM lookups: one if hi = lo, otherwise two.
 */
void glimdd_lim_split(LIMDD_LIM l, uint32_t var, bool *flip, LIMDD_LIM *lo, LIMDD_LIM *hi);

/** X_var with scalar 1, in a group with X, which a Debug build asserts: one body lookup, one LIM lookup. */
LIMDD_LIM glimdd_lim_flip_at(uint32_t var);

/**
 * ctl_var(g) with scalar 1, for a label g on qubits past var, which a Debug build asserts, when g is in
 * D_{k-1}: no X-part, no digit of arity k + 1, a scalar w_q^c. Otherwise 0, which is no label. It
 * reads nothing if g has an X-part or no such scalar. Otherwise reads g's digits, stopping at one of
 * arity k + 1, and then a lookup per digit and one if c is not 0.
 */
LIMDD_LIM glimdd_lim_ctl_at(uint32_t var, LIMDD_LIM g);

/**
 * The bra action of l = lambda D(d) X^x, a label on Q_level, which a Debug build asserts, on a basis state
 * of LIMDD_PAULI_WORDS words: <b| l = lambda w_q^j <b ^ x|. bits becomes b ^ x. Returns j mod q, summed in
 * 64 bits over the digits of b as it came in. It walks the cells, c(x) + nnz reads, and no lookup.
 */
uint32_t glimdd_lim_apply_basis(LIMDD_LIM l, uint32_t level, uint64_t *bits);

/**
 * The label, for example "w * X[0,3] R8[0]^3 R8[0,2]^5", or "w * I" on the identity body, with the
 * scalar as wgt_fprint has it but for white space at its ends, the X qubits ascending and the digits by
 * their sets read as words. No newline.
 */
void glimdd_lim_fprint(FILE *out, LIMDD_LIM l);

/** Whether l has only a scalar, X cells and digits of arity k + 1, the shape of a canonical high label. From the summary. */
bool glimdd_lim_is_high_shape(LIMDD_LIM l);

/**
 * l without its digits of arity <= k. Returns l if it has none, with no cell touched. Otherwise reads
 * c(x) + nnz, the lookups of a build with l as input.
 */
LIMDD_LIM glimdd_lim_drop_low(LIMDD_LIM l);

/* --- Row words ------------------------------------------------------------- */

/** A row word: phase:24 | body index:40. */
static inline uint64_t
glimdd_rowword(uint32_t phase, uint64_t body)
{
    assert(phase < (UINT32_C(1) << 24) && body <= GLIMDD_INDEX_MASK);
    return (uint64_t)phase << GLIMDD_INDEX_BITS | body;
}

static inline uint32_t
glimdd_rowword_phase(uint64_t word)
{
    return (uint32_t)(word >> GLIMDD_INDEX_BITS);
}

static inline uint64_t
glimdd_rowword_body(uint64_t word)
{
    return word & GLIMDD_INDEX_MASK;
}

/* --- The codec ------------------------------------------------------------- */

/**
 * A representation of bodies, chosen at init from glimdd_body_codecs[]. The entries are whole
 * operations: "build with inputs" is the sparse codec's own and sits behind them, and a codec
 * without cells fills only n, x, key and dig of the decoded form, so that the design's cell costs
 * are those of `sparse`. M2's only instance is `sparse`. flip_at goes through make and has no
 * entry of its own, as do fprint, through decode, and is_high_shape, from the summary.
 */
typedef struct glimdd_body_ops {
    const char *name;
    uint64_t  (*make)(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig);
    uint64_t  (*decode)(uint64_t i, uint32_t cap, glimdd_sparse_t *D);
    void      (*xmask)(uint64_t i, glimdd_xmask_t *x);
    LIMDD_LIM (*mul)(LIMDD_LIM a, LIMDD_LIM b);
    LIMDD_LIM (*inv)(LIMDD_LIM a);
    LIMDD_LIM (*ldiv)(LIMDD_LIM a, LIMDD_LIM b);
    LIMDD_LIM (*rdiv)(LIMDD_LIM a, LIMDD_LIM b);
    void      (*split)(LIMDD_LIM l, uint32_t var, bool *flip, LIMDD_LIM *lo, LIMDD_LIM *hi);
    LIMDD_LIM (*ctl)(uint32_t var, LIMDD_LIM g);
    LIMDD_LIM (*drop_low)(LIMDD_LIM l);
    int       (*cmp)(LIMDD_LIM a, LIMDD_LIM b);
    uint32_t  (*apply_basis)(LIMDD_LIM l, uint32_t level, uint64_t *bits);
    void      (*mark)(uint64_t i);
    uint32_t  (*nnz)(uint64_t i);
} glimdd_body_ops_t;

/** The number of codecs. Tests loop over them. */
#define GLIMDD_BODY_CODECS 1

extern const glimdd_body_ops_t glimdd_body_codecs[GLIMDD_BODY_CODECS];

/* --- Collection ------------------------------------------------------------ */

/** Mark a label and its body live; 0 marks nothing. On all marking workers at once, with llmsset_mark. */
void glimdd_lim_mark(LIMDD_LIM l);

/**
 * Mark a body live: while its index is not 0 and its cell was not marked yet, the tail. A cell
 * found marked was marked by a worker that walks on from it. It reads only tails, the low 40
 * bits of word1 in both kinds of cell, and is not counted as reads.
 */
void glimdd_body_mark(uint64_t i);

/**
 * The collector's gc_remap_weights (design 4.3), between marking and the rehash, on one worker:
 * a new weight table (wgt_table_gc_init_new), into which go the present powers of the omega table
 * (an absent one stays EVBDD_ZERO) and the weight of every marked LIM bucket, then the old one is
 * freed. On complex weights it then stops the run, as init does, if the new table merged two powers.
 * Returns the labels kept. A LIM bucket's word1 is written here and nowhere else after its lookup.
 */
size_t glimdd_label_remap_weights(void);

/* --- Test readers -------------------------------------------------------------- */

/** A body cell's raw words: one cell read, through glimdd_cell_read. */
void glimdd_body_cell(uint64_t i, uint64_t *w0, uint64_t *w1);

/** A label's body index. */
uint64_t glimdd_lim_body(LIMDD_LIM l);

/** A label's summary, field by field. */
void glimdd_lim_summary(LIMDD_LIM l, uint32_t *top, bool *has_x, bool *has_low, uint32_t *nnz);

/**
 * What the three tables hold: llmsset_count_marked less the 2 reserved buckets it counts. To
 * read with no worker inserting.
 */
void glimdd_table_counts(size_t *body, size_t *lim, size_t *stab);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_GLIMDD_LABEL_H
