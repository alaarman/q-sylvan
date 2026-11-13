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
 * The theorems of the paper (arXiv 2609.35271) on the generalised LIMDD in the diagonal family,
 * through the direct builders (qsylvan_glimdd_build.h): towers of phase polynomials, IQP states,
 * biased states, the QFT, Boolean states from Sylvan's BDDs, and the monotonicity of the counts.
 *
 * The parts are design_m3.md 7.1's TH1 to TH7, as step T7 landed them (design 8). Counts are the note's
 * stored(i) and quasi(i) of sec:counts, by limdd_quasi_counts, without the terminal (design 9, question 7).
 *   th1  The paper's Theorem 4: random hyperedges on n = 3 to 10 qubits, p = 2, 3, 4 or 8, q = p or 2p,
 *        K in {h - 1, h - 2} for hyperedges of at most h qubits, the qubits in random order: glimdd_tower
 *        and glimdd_from_amps give one edge (by handle on exact weights; one target, one group part and the
 *        scalar within 1e-9 on floats), the edge denotes the hypergraph state, quasi(i) = 1 at every level,
 *        and stored(i) = 1 iff qubit i is the least of a hyperedge of K + 2 qubits whose summed multiplicity
 *        is nonzero mod p; with no hyperedge above K + 1 qubits the terminal edge. The paper's Figure 5, in
 *        its order and in the opposite one: one stored node at K = 2 (q = 8 and 16), none at K = 3. A
 *        hyperedge of 8 qubits at n = 8, k = 6, M2's limit. At W = 2, towers on 66 (k <= 1, q in {2, 8}),
 *        100 (k = 1) and 128 (k = 0) qubits with hyperedges across qubits 63 and 64: the same rule, and the
 *        amplitudes of random basis states.
 *   th2  The paper's Theorem 5: towers made by hand with unit scalars, random digits on every level's sets,
 *        read by limdd_eval: each denotes the hypergraph state of its labels' hyperedges, and the tower of
 *        those hyperedges denotes it too.
 *   th3  IQP states before their H layer: glimdd_iqp_edge equals the tower of the same terms, by handle, when
 *        no term has more than K + 1 qubits, with no node; the product of the terms' gate labels, in their
 *        order and in the opposite one, is the IQP edge's label, by handle. Under L2, on floats, the two
 *        edges have one target and one group part and the scalars agree, and the IQP edge denotes D(d)|+>^n.
 *   th4  Biased states (the paper's Definition 8 and Lemma 19), r = 2: stored(i) = quasi(i) = 1 at every
 *        level, and the state.
 *   th5  The QFT's matrix (the paper's Theorem 13) on 2 npairs qubits at k = 0, q = 2^npairs, by
 *        glimdd_qft_terms and glimdd_tower, npairs 1 to 5, the most significant bit first, the least first,
 *        and random orders: quasi(i) = 1, stored(i) iff qubit i couples nonzero mod 2^npairs to a lower one,
 *        stored totals 2 npairs - 1 (MSB first) and npairs (LSB first); npairs 1 to 4 also from amplitudes as
 *        one edge, and the state. With fewer digits, from amplitudes at q = 2^m, m < npairs, on floats:
 *        stored totals 6, 12, 8, 14 at (npairs, m) = (3, 2), (3, 1), (4, 3), (4, 2) MSB first, and 4, 8, 5,
 *        9 LSB first (and 5, 3 and 7, 4 at m = npairs).
 *   th6  Boolean functions (the note's cor:bool): random functions on 2 to 16 qubits and CSS cosets given by
 *        parity constraints, as Sylvan BDDs: glimdd_from_bdd's per-level counts are the plain OBDD's, by a
 *        walk over the BDD's words with the complement bit kept (limdd_gen_oracle_m3.h), every label I, and
 *        on up to 10 qubits the state; under L2 on floats the state and the counts too. And the constant
 *        function true, which glimdd_from_bdd answers before any node, on 1, 2, 5 and 10 qubits with and
 *        without L2: its counts, its label I without L2, and its state, every amplitude 1 under L2 too.
 *   th7  The note's cor:mono on the corpus of design 7.3 at n = 3 and 4, on floats: for G(k, q) inside
 *        G(k', q') (q = 1, or k <= k' and q | q'), the counts of G(k', q') are at most those of G(k, q) at
 *        every level, over the groups of k = 0, 1 or 2 and q = 2, 3, 4 or 8, and G(0, 1).
 * The note's labels this test covers, by the table of design 7.2: cor:mono (th7), cor:bool (th6); and
 * def:skip-semantics in th3's and th6's L2 rows.
 *
 * GLIMDD_TEST_WORKERS (1 to 8) is the Lace workers of every part (the towers, IQP edges and BDDs are built on
 * one of them, BD1 on all), GLIMDD_TEST_PARTS runs the parts it names, and GLIMDD_TEST_SCALE=full takes more
 * cases (design 7's conventions). No case is drawn from a handle (D81).
 */

#include <inttypes.h>
#include <math.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_limdd_inspect.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_oracle_m3.h"
#include "limdd_gen_session.h"

#define TH_MAX_N     128                 /* qubits of a tower at W = 2 */
#define TH_MAX_TERMS 512
#define TH_SHOW      4                   /* failures printed per row; the rest are counted */

/* --- What the parts share ------------------------------------------------------------------------------ */

/* A row of checks: how many ran and how many failed. Written by one session at a time, read from main. */
typedef struct {
    const char *name;
    uint64_t cases, bad;
} th_row_t;

static void th_fail(th_row_t *R, const char *fmt, ...) __attribute__((format(printf, 2, 3)));

static void
th_fail(th_row_t *R, const char *fmt, ...)
{
    if (R->bad++ < TH_SHOW) {
        va_list ap;
        va_start(ap, fmt);
        fprintf(stderr, "%s: ", R->name);
        vfprintf(stderr, fmt, ap);
        fprintf(stderr, "\n");
        va_end(ap);
    }
}

/* Prints a row; 1 if it failed or ran nothing. */
static int
th_print(const th_row_t *R, const char *part)
{
    printf("%s: %s: %" PRIu64 " checks, %" PRIu64 " failed\n", part, R->name, R->cases, R->bad);
    return R->bad != 0 || R->cases == 0;
}

static bool
th_full_scale(void)
{
    const char *s = getenv("GLIMDD_TEST_SCALE");
    return s != NULL && strcmp(s, "full") == 0;
}

/* Exact weights where q divides 8, floats otherwise (design 7.3). */
static int
th_backend(uint32_t q)
{
    return 8 % q == 0 ? QISQ2_MAP : COMP_HASHMAP;
}

static bool
th_exact(void)
{
    return sylvan_get_edge_weight_type() == WGT_QISQ2;
}

/* A phase polynomial: its terms, and p; the amplitude of y is 2^(rexp |y|) w_p^f(y). */
typedef struct {
    glimdd_term_t t[TH_MAX_TERMS];
    size_t nt;
    uint32_t p, rexp;
} th_poly_t;

/* f(y) mod p for the basis state bits (bit j for qubit j). */
static uint32_t
th_f(const th_poly_t *P, const bool *bits)
{
    uint64_t f = 0;
    for (size_t i = 0; i < P->nt; i++) {
        bool in = true;
        for (uint32_t j = 0; j < P->t[i].r && in; j++) in = bits[P->t[i].q[j]];
        if (in) f += P->t[i].m;
    }
    return (uint32_t)(f % P->p);
}

static uint32_t
th_pop(const bool *bits, uint32_t n)
{
    uint32_t pop = 0;
    for (uint32_t j = 0; j < n; j++) pop += bits[j];
    return pop;
}

/* The amplitude of bits, as a value and as a weight of the session's table. */
static lgo_cx
th_value(const th_poly_t *P, const bool *bits, uint32_t n)
{
    return lgo_cscale(lgo_omega((long)P->p, (long)th_f(P, bits)), ldexp(1.0, (int)(P->rexp * th_pop(bits, n))));
}

static EVBDD_WGT
th_q8_weight(lgq8_t v)
{
    long num[4];
    unsigned long den[4];
    lgq8_qisq2(v, num, den);
    return qisq2_lookup(num[0], den[0], num[1], den[1], num[2], den[2], num[3], den[3]);
}

static EVBDD_WGT
th_weight(const th_poly_t *P, const bool *bits, uint32_t n)
{
    if (th_exact()) {
        const uint32_t pop = th_pop(bits, n);
        LGO_REQUIRE(8 % P->p == 0 && P->rexp * pop < 30, "th_weight: p = %u on exact weights", P->p);
        return th_q8_weight(lgq8_mul(lgq8_int((int64_t)1 << (P->rexp * pop)), lgq8_w((long)(th_f(P, bits) * (8 / P->p)))));
    }
    const lgo_cx z = th_value(P, bits, n);
    return complex_lookup(z.re, z.im);
}

/* BD1's callback: the polynomial's amplitude of y, bit j for qubit j; ctx the th_amps_t, read only. */
typedef struct {
    const th_poly_t *P;
    uint32_t n;
} th_amps_t;

static EVBDD_WGT
th_amp_fn(uint64_t y, void *ctx)
{
    const th_amps_t *A = (const th_amps_t *)ctx;
    bool bits[64];
    for (uint32_t j = 0; j < A->n; j++) bits[j] = (y >> j) & 1;
    return th_weight(A->P, bits, A->n);
}

/* The amplitude e gives the basis state bits, read at level 0. */
static lgo_cx
th_eval(LIMDD e, const bool *bits, uint32_t n)
{
    const complex_t c = weight_as_complex(limdd_eval(e, bits, n));
    return lgo_c(c.r, c.i);
}

/* Whether e denotes want at bits, within 1e-9 of the larger of 1 and |want|. */
static bool
th_amp_ok(LIMDD e, const bool *bits, uint32_t n, lgo_cx want)
{
    const lgo_cx got = th_eval(e, bits, n);
    return hypot(got.re - want.re, got.im - want.im) <= 1e-9 * fmax(1.0, hypot(want.re, want.im));
}

/* Whether e denotes the polynomial's state: every basis state up to 12 qubits, else `samples` random ones. */
static bool
th_state_ok(LIMDD e, const th_poly_t *P, uint32_t n, uint64_t *rng, uint32_t samples, uint64_t *bad_y)
{
    bool bits[TH_MAX_N];
    const bool all = n <= 12;
    const uint64_t count = all ? (UINT64_C(1) << n) : samples;
    for (uint64_t s = 0; s < count; s++) {
        for (uint32_t j = 0; j < n; j++) bits[j] = all ? ((s >> j) & 1) : (s == 0 ? true : (lgc_rng(rng) & 1) != 0);
        if (!th_amp_ok(e, bits, n, th_value(P, bits, n))) {
            *bad_y = s;
            return false;
        }
    }
    return true;
}

/* Two edges are one: by handle on exact weights; on floats one target, one group part, scalars within 1e-9. */
static bool
th_same_edge(LIMDD a, LIMDD b)
{
    if (a == b) return true;
    if (th_exact() || limdd_edge_is_zero(a) || limdd_edge_is_zero(b)) return false;
    if (limdd_target(a) != limdd_target(b)) return false;
    const LIMDD_LIM la = limdd_label(a), lb = limdd_label(b);
    if (glimdd_lim_body(la) != glimdd_lim_body(lb)) return false;
    const complex_t x = weight_as_complex(glimdd_lim_weight(la)), y = weight_as_complex(glimdd_lim_weight(lb));
    return hypot(x.r - y.r, x.i - y.i) <= 1e-9 * fmax(1.0, hypot(x.r, x.i));
}

/* The per-level counts of e on n qubits. */
static void
th_counts(LIMDD e, uint32_t n, size_t *stored, size_t *quasi)
{
    (void)limdd_quasi_counts(e, stored, quasi, n);
}

/* Random terms as the model's: 1 to 2n + 1 of them, each 1 to min(h, n) distinct qubits, multiplicity 1 to p - 1. */
static void
th_random_terms(uint64_t *rng, uint32_t n, uint32_t h, th_poly_t *P)
{
    const uint32_t count = 1 + (uint32_t)lgc_below(rng, 2 * n + 1);
    P->nt = 0;
    for (uint32_t c = 0; c < count; c++) {
        glimdd_term_t *t = &P->t[P->nt++];
        memset(t, 0, sizeof(*t));
        const uint32_t size = 1 + (uint32_t)lgc_below(rng, h < n ? h : n);
        while (t->r < size) {
            const uint8_t v = (uint8_t)lgc_below(rng, n);
            bool have = false;
            for (uint32_t j = 0; j < t->r; j++) have = have || t->q[j] == v;
            if (!have) t->q[t->r++] = v;
        }
        t->m = 1 + (uint32_t)lgc_below(rng, P->p > 2 ? P->p - 1 : 1);
    }
}

/* Each term's qubits in increasing order, as glimdd_term_t has them. */
static void
th_sort_terms(th_poly_t *P)
{
    for (size_t i = 0; i < P->nt; i++) {
        glimdd_term_t *t = &P->t[i];
        for (uint32_t a = 1; a < t->r; a++)
            for (uint32_t b = a; b > 0 && t->q[b - 1] > t->q[b]; b--) {
                const uint8_t s = t->q[b];
                t->q[b] = t->q[b - 1];
                t->q[b - 1] = s;
            }
    }
}

/* The qubits of every term under a random permutation of the n qubits (Theorem 4 holds in every order). */
static void
th_permute(uint64_t *rng, uint32_t n, th_poly_t *P)
{
    uint8_t perm[TH_MAX_N];
    for (uint32_t i = 0; i < n; i++) perm[i] = (uint8_t)i;
    for (uint32_t i = n; i-- > 1;) {
        const uint32_t j = (uint32_t)lgc_below(rng, i + 1);
        const uint8_t s = perm[i];
        perm[i] = perm[j];
        perm[j] = s;
    }
    for (size_t i = 0; i < P->nt; i++)
        for (uint32_t j = 0; j < P->t[i].r; j++) P->t[i].q[j] = perm[P->t[i].q[j]];
    th_sort_terms(P);
}

static bool
th_same_set(const glimdd_term_t *a, const glimdd_term_t *b)
{
    return a->r == b->r && memcmp(a->q, b->q, a->r) == 0;
}

/*
 * Theorem 4's rule: stored(i) = 1 iff qubit i is the least of a hyperedge of `size` qubits whose multiplicities,
 * summed over the terms on that set, are nonzero mod p; 0 elsewhere.
 */
static void
th_predict(const th_poly_t *P, uint32_t n, uint32_t size, size_t *pred)
{
    memset(pred, 0, n * sizeof(size_t));
    for (size_t i = 0; i < P->nt; i++) {
        if (P->t[i].r != size) continue;
        uint64_t m = 0;
        for (size_t j = 0; j < P->nt; j++)
            if (th_same_set(&P->t[i], &P->t[j])) m += P->t[j].m;
        if (m % P->p != 0) pred[P->t[i].q[0]] = 1;
    }
}

/* The most qubits of a term. */
static uint32_t
th_degree(const th_poly_t *P)
{
    uint32_t d = 0;
    for (size_t i = 0; i < P->nt; i++)
        if (P->t[i].r > d) d = P->t[i].r;
    return d;
}

static bool
th_levels_eq(const size_t *a, const size_t *b, uint32_t n)
{
    return memcmp(a, b, n * sizeof(size_t)) == 0;
}

static bool
th_all_one(const size_t *a, uint32_t n)
{
    for (uint32_t i = 0; i < n; i++)
        if (a[i] != 1) return false;
    return true;
}

static size_t
th_total(const size_t *a, uint32_t n)
{
    size_t t = 0;
    for (uint32_t i = 0; i < n; i++) t += a[i];
    return t;
}

/* --- th1: Theorem 4 --------------------------------------------------------------------------------------- */

typedef struct {
    th_poly_t P;
    uint64_t seed;
} th_case_t;

static th_row_t th1_amps = { "tower = from_amps, one edge", 0, 0 };
static th_row_t th1_state = { "the tower denotes the hypergraph state", 0, 0 };
static th_row_t th1_quasi = { "quasi(i) = 1 at every level", 0, 0 };
static th_row_t th1_stored = { "stored(i) = 1 iff i is the least of a hyperedge of K + 2 qubits, nonzero mod p", 0, 0 };
static th_row_t th1_leaf = { "no hyperedge above K + 1 qubits: the terminal edge", 0, 0 };
static th_row_t th1_fig5 = { "the paper's Figure 5, both orders: the state, quasi 1, stored total 1 at K = 2 and 0 at K = 3", 0, 0 };
static th_row_t th1_k6 = { "a hyperedge of 8 qubits at n = 8, k = 6: the state, quasi 1, one stored node at level 0", 0, 0 };
#if LIMDD_PAULI_WORDS >= 2
static th_row_t th1_wide = { "towers above 64 qubits (W = 2): the rule, quasi 1, random amplitudes", 0, 0 };
#endif

/* What a tower must satisfy, whatever its case: the state, quasi = 1, and the rule at K. */
static void
th1_check(const lgs_session_t *S, LIMDD e, const th_poly_t *P, uint64_t *rng, th_row_t *state, th_row_t *quasi, th_row_t *stored,
          const char *what)
{
    const uint32_t n = S->n;
    size_t st[TH_MAX_N], qu[TH_MAX_N], pred[TH_MAX_N];
    uint64_t y = 0;
    state->cases++;
    if (!th_state_ok(e, P, n, rng, 64, &y))
        th_fail(state, "%s: n = %u, k = %u, q = %u, p = %u: wrong amplitude at sample %" PRIu64, what, n, S->k, S->q, P->p, y);
    th_counts(e, n, st, qu);
    quasi->cases++;
    if (!th_all_one(qu, n)) th_fail(quasi, "%s: n = %u, k = %u, q = %u: quasi(i) is not 1 everywhere", what, n, S->k, S->q);
    th_predict(P, n, S->k + 2, pred);
    stored->cases++;
    if (!th_levels_eq(st, pred, n)) {
        char got[TH_MAX_N + 1], want[TH_MAX_N + 1];
        for (uint32_t i = 0; i < n; i++) {
            got[i] = (char)('0' + (st[i] > 9 ? 9 : st[i]));
            want[i] = (char)('0' + pred[i]);
        }
        got[n] = want[n] = '\0';
        th_fail(stored, "%s: n = %u, k = %u, q = %u, p = %u: stored %s, wanted %s", what, n, S->k, S->q, P->p, got, want);
    }
}

static int
th1_session(const lgs_session_t *S)
{
    const th_case_t *C = (const th_case_t *)S->ctx;
    uint64_t rng = C->seed;
    const LIMDD e = glimdd_tower(C->P.t, C->P.nt, C->P.p, EVBDD_ONE);
    th1_check(S, e, &C->P, &rng, &th1_state, &th1_quasi, &th1_stored, "th1");
    if (S->n <= 10) {
        th_amps_t A = { &C->P, S->n };
        const LIMDD e2 = glimdd_from_amps(th_amp_fn, &A);
        th1_amps.cases++;
        if (!th_same_edge(e, e2)) th_fail(&th1_amps, "n = %u, k = %u, q = %u, p = %u, %zu terms: two edges", S->n, S->k, S->q, C->P.p, C->P.nt);
    }
    if (th_degree(&C->P) <= S->k + 1) {
        th1_leaf.cases++;
        if (limdd_target(e) != LIMDD_TERMINAL) th_fail(&th1_leaf, "n = %u, k = %u: a node below a tower of degree %u", S->n, S->k, th_degree(&C->P));
    }
    return 0;
}

/* The paper's Figure 5: hyperedges (1, 2), (3, 5)^2, (1, 2, 4)^2, (2, 3, 4, 5) of 5 vertices, p = 8. */
static int
th1_fig5_session(const lgs_session_t *S)
{
    const th_case_t *C = (const th_case_t *)S->ctx;
    uint64_t rng = C->seed;
    const LIMDD e = glimdd_tower(C->P.t, C->P.nt, C->P.p, EVBDD_ONE);
    th1_check(S, e, &C->P, &rng, &th1_fig5, &th1_fig5, &th1_fig5, "figure 5");
    size_t st[TH_MAX_N], qu[TH_MAX_N];
    th_counts(e, S->n, st, qu);
    th1_fig5.cases++;
    if (th_total(st, S->n) != (S->k == 2 ? 1u : 0u)) th_fail(&th1_fig5, "K = %u, q = %u: stored total %zu", S->k, S->q, th_total(st, S->n));
    return 0;
}

static int
th1_k6_session(const lgs_session_t *S)
{
    const th_case_t *C = (const th_case_t *)S->ctx;
    uint64_t rng = C->seed;
    const LIMDD e = glimdd_tower(C->P.t, C->P.nt, C->P.p, EVBDD_ONE);
    th1_check(S, e, &C->P, &rng, &th1_k6, &th1_k6, &th1_k6, "k = 6");
    return 0;
}

#if LIMDD_PAULI_WORDS >= 2
/*
 * Towers above 64 qubits: random hyperedges of at most k + 2 qubits, and those of {63, 64}, {62, 63, 64}, {0, 64}
 * and {0, 63, 127} that the session holds, across the boundary of the words of a basis state.
 */
static int
th1_wide_session(const lgs_session_t *S)
{
    th_case_t *C = (th_case_t *)S->ctx;
    uint64_t rng = C->seed;
    const uint32_t n = S->n;
    C->P.p = S->q;
    C->P.rexp = 0;
    th_random_terms(&rng, n, S->k + 2, &C->P);
    static const uint8_t cross[4][3] = { { 63, 64, 0 }, { 62, 63, 64 }, { 0, 64, 0 }, { 0, 63, 127 } };
    static const uint8_t size[4] = { 2, 3, 2, 3 };
    for (int c = 0; c < 4; c++) {
        if (size[c] > S->k + 2 || cross[c][size[c] - 1] >= n) continue;
        glimdd_term_t *t = &C->P.t[C->P.nt++];
        memset(t, 0, sizeof(*t));
        t->r = size[c];
        memcpy(t->q, cross[c], size[c]);
        t->m = 1;
    }
    th_sort_terms(&C->P);
    const LIMDD e = glimdd_tower(C->P.t, C->P.nt, C->P.p, EVBDD_ONE);
    th1_check(S, e, &C->P, &rng, &th1_wide, &th1_wide, &th1_wide, "wide");
    return 0;
}
#endif

static int
th1(void)
{
    const bool full = th_full_scale();
    static th_case_t C;
    uint64_t rng = UINT64_C(0x74683120);
    const uint32_t cases = full ? 800 : 200;
    static const uint32_t ps[4] = { 2, 3, 4, 8 };
    for (uint32_t it = 0; it < cases; it++) {
        const uint32_t n = 3 + (uint32_t)lgc_below(&rng, 8);
        const uint32_t p = ps[lgc_below(&rng, 4)], q = p * (1 + (uint32_t)lgc_below(&rng, 2));
        const uint32_t h = 2 + (uint32_t)lgc_below(&rng, 3);
        const uint32_t K = h - 1 - (uint32_t)lgc_below(&rng, 2);
        memset(&C, 0, sizeof(C));
        C.P.p = p;
        C.seed = lgc_rng(&rng);
        th_random_terms(&rng, n, h, &C.P);
        th_permute(&rng, n, &C.P);
        lgs_session_t S = lgs_session_of(n, K, q, th_backend(q), th1_session);
        S.ctx = &C;
        if (lgs_session_run(&S)) return 1;
    }
    /* Figure 5: vertex i at level 5 - i, as the figure draws it, and at level i - 1. */
    static const uint8_t fig[4][4] = { { 1, 2 }, { 3, 5 }, { 1, 2, 4 }, { 2, 3, 4, 5 } };
    static const uint8_t fsize[4] = { 2, 2, 3, 4 }, fmult[4] = { 1, 2, 2, 1 };
    static const uint32_t fKq[3][2] = { { 2, 8 }, { 3, 8 }, { 2, 16 } };
    for (int order = 0; order < 2; order++) {
        for (int kq = 0; kq < 3; kq++) {
            memset(&C, 0, sizeof(C));
            C.P.p = 8;
            C.P.nt = 4;
            C.seed = 5;
            for (int i = 0; i < 4; i++) {
                C.P.t[i].r = fsize[i];
                C.P.t[i].m = fmult[i];
                for (int j = 0; j < fsize[i]; j++) C.P.t[i].q[j] = (uint8_t)(order == 0 ? 5 - fig[i][j] : fig[i][j] - 1);
            }
            th_sort_terms(&C.P);
            lgs_session_t S = lgs_session_of(5, fKq[kq][0], fKq[kq][1], th_backend(fKq[kq][1]), th1_fig5_session);
            S.ctx = &C;
            if (lgs_session_run(&S)) return 1;
        }
    }
    /* One hyperedge on all 8 qubits at k = 6, q = 2. */
    memset(&C, 0, sizeof(C));
    C.P.p = 2;
    C.P.nt = 1;
    C.P.t[0].r = 8;
    C.P.t[0].m = 1;
    for (uint8_t j = 0; j < 8; j++) C.P.t[0].q[j] = j;
    C.seed = 6;
    lgs_session_t S = lgs_session_of(8, 6, 2, QISQ2_MAP, th1_k6_session);
    S.ctx = &C;
    if (lgs_session_run(&S)) return 1;
#if LIMDD_PAULI_WORDS >= 2
    static const uint32_t wide[7][3] = { { 66, 0, 2 }, { 66, 0, 8 }, { 66, 1, 2 }, { 66, 1, 8 }, { 100, 1, 2 }, { 128, 0, 2 }, { 128, 0, 8 } };
    for (int w = 0; w < 7; w++) {
        for (int rep = 0; rep < 2; rep++) {
            memset(&C, 0, sizeof(C));
            C.seed = UINT64_C(0x77696465) + (uint64_t)(10 * w + rep);
            S = lgs_session_of(wide[w][0], wide[w][1], wide[w][2], QISQ2_MAP, th1_wide_session);
            S.ctx = &C;
            if (lgs_session_run(&S)) return 1;
        }
    }
#endif
    int rc = th_print(&th1_amps, "th1") | th_print(&th1_state, "th1") | th_print(&th1_quasi, "th1") | th_print(&th1_stored, "th1");
    rc |= th_print(&th1_leaf, "th1") | th_print(&th1_fig5, "th1") | th_print(&th1_k6, "th1");
#if LIMDD_PAULI_WORDS >= 2
    rc |= th_print(&th1_wide, "th1");
#else
    printf("th1: towers above 64 qubits: NOT RUN at W = 1, where a session holds at most 64 qubits\n");
#endif
    return rc;
}

/* --- th2: Theorem 5, towers made by hand ---------------------------------------------------------------- */

static th_row_t th2_read = { "a tower made by hand with unit scalars denotes the hypergraph state of its labels", 0, 0 };
static th_row_t th2_canon = { "the tower of those hyperedges denotes it too", 0, 0 };

static int
th2_session(const lgs_session_t *S)
{
    th_case_t *C = (th_case_t *)S->ctx;
    uint64_t rng = C->seed;
    const uint32_t n = S->n, q = S->q;
    C->P.p = q;
    C->P.rexp = 0;
    C->P.nt = 0;
    LIMDD_TARG t = LIMDD_TERMINAL;
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    for (uint32_t l = n; l-- > 0;) {
        /* Random digits on the sets of level l + 1: the label of the high edge, and the hyperedges {l} u a. */
        const uint32_t M = glimdd_level_M(l + 1);
        uint64_t key[TH_MAX_TERMS];
        glimdd_dig_t dig[TH_MAX_TERMS];
        uint32_t nd = 0;
        for (uint32_t c = 0; c < M && C->P.nt < TH_MAX_TERMS; c++) {
            if (lgc_below(&rng, 100) >= 35) continue;
            const uint32_t d = (uint32_t)lgc_below(&rng, q);
            if (d == 0) continue;
            glimdd_set_t a;
            glimdd_col_set(l + 1, c, &a);
            key[nd] = glimdd_set_skey(&a);
            dig[nd++] = (glimdd_dig_t)d;
            glimdd_term_t *tm = &C->P.t[C->P.nt++];
            memset(tm, 0, sizeof(*tm));
            tm->r = (uint8_t)(a.r + 1);
            tm->q[0] = (uint8_t)l;
            memcpy(tm->q + 1, a.a, a.r);
            tm->m = d;
        }
        const LIMDD_LIM lab = nd == 0 ? LIMDD_LIM_IDENTITY : glimdd_lim_make(&x, nd, key, dig, EVBDD_ONE);
        const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, t), hi = limdd_bundle(lab, t);
        t = limdd_makenode_flags(l, lo, hi, glimdd_tflags(l, lo, hi));
    }
    const LIMDD hand = limdd_bundle(LIMDD_LIM_IDENTITY, t);
    uint64_t y = 0;
    th2_read.cases++;
    if (!th_state_ok(hand, &C->P, n, &rng, 0, &y)) th_fail(&th2_read, "n = %u, k = %u, q = %u: wrong amplitude at %" PRIu64, n, S->k, q, y);
    const LIMDD e = glimdd_tower(C->P.t, C->P.nt, q, EVBDD_ONE);
    th2_canon.cases++;
    if (!th_state_ok(e, &C->P, n, &rng, 0, &y)) th_fail(&th2_canon, "n = %u, k = %u, q = %u: wrong amplitude at %" PRIu64, n, S->k, q, y);
    return 0;
}

static int
th2(void)
{
    static th_case_t C;
    uint64_t rng = UINT64_C(0x74683220);
    const uint32_t cases = th_full_scale() ? 480 : 120;
    static const uint32_t qs[3] = { 2, 3, 4 };
    for (uint32_t it = 0; it < cases; it++) {
        const uint32_t n = 2 + (uint32_t)lgc_below(&rng, 6), K = (uint32_t)lgc_below(&rng, 3), q = qs[lgc_below(&rng, 3)];
        memset(&C, 0, sizeof(C));
        C.seed = lgc_rng(&rng);
        lgs_session_t S = lgs_session_of(n, K, q, th_backend(q), th2_session);
        S.ctx = &C;
        if (lgs_session_run(&S)) return 1;
    }
    return th_print(&th2_read, "th2") | th_print(&th2_canon, "th2");
}

/* --- th3: IQP ------------------------------------------------------------------------------------------- */

static th_row_t th3_tower = { "glimdd_iqp_edge = glimdd_tower, by handle, with no node", 0, 0 };
static th_row_t th3_gates = { "the gate labels' product in either order = the IQP edge's label, by handle", 0, 0 };
static th_row_t th3_l2 = { "under L2: the IQP edge denotes D(d)|+>^n and agrees with the tower", 0, 0 };

/* The label of one term at level 0: its digit on its set, scalar 1; I where the digit is 0 mod q. */
static LIMDD_LIM
th3_gate(const glimdd_term_t *t, uint32_t p, uint32_t q)
{
    const glimdd_dig_t d = (glimdd_dig_t)(((uint64_t)(t->m % p) * (q / p)) % q);
    if (d == 0) return LIMDD_LIM_IDENTITY;
    glimdd_set_t a;
    memset(&a, 0, sizeof(a));
    a.r = t->r;
    memcpy(a.a, t->q, t->r);
    const uint64_t key = glimdd_set_skey(&a);
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    return glimdd_lim_make(&x, 1, &key, &d, EVBDD_ONE);
}

static int
th3_session(const lgs_session_t *S)
{
    const th_case_t *C = (const th_case_t *)S->ctx;
    uint64_t rng = C->seed;
    const uint32_t n = S->n, p = C->P.p;
    const LIMDD iqp = glimdd_iqp_edge(C->P.t, C->P.nt, p);
    const LIMDD tower = glimdd_tower(C->P.t, C->P.nt, p, EVBDD_ONE);
    if (S->l2) {
        uint64_t y = 0;
        th3_l2.cases++;
        if (!th_same_edge(iqp, tower)) th_fail(&th3_l2, "n = %u, k = %u, q = %u: the IQP edge and the tower differ under L2", n, S->k, S->q);
        else if (!th_state_ok(iqp, &C->P, n, &rng, 0, &y))
            th_fail(&th3_l2, "n = %u, k = %u, q = %u: wrong amplitude under L2 at %" PRIu64, n, S->k, S->q, y);
        return 0;
    }
    th3_tower.cases++;
    if (iqp != tower || limdd_target(iqp) != LIMDD_TERMINAL)
        th_fail(&th3_tower, "n = %u, k = %u, q = %u, p = %u, %zu terms: %s", n, S->k, S->q, p, C->P.nt,
                iqp != tower ? "two edges" : "a node below the IQP edge");
    LIMDD_LIM fwd = LIMDD_LIM_IDENTITY, bwd = LIMDD_LIM_IDENTITY;
    for (size_t i = 0; i < C->P.nt; i++) {
        fwd = limdd_group->mul(fwd, th3_gate(&C->P.t[i], p, S->q));
        bwd = limdd_group->mul(bwd, th3_gate(&C->P.t[C->P.nt - 1 - i], p, S->q));
    }
    th3_gates.cases++;
    if (fwd != bwd || fwd != limdd_label(iqp))
        th_fail(&th3_gates, "n = %u, k = %u, q = %u: %s", n, S->k, S->q, fwd != bwd ? "two orders, two labels" : "not the IQP edge's label");
    return 0;
}

static int
th3(void)
{
    static th_case_t C;
    uint64_t rng = UINT64_C(0x74683320);
    const uint32_t cases = th_full_scale() ? 480 : 120;
    static const uint32_t ps[4] = { 2, 3, 4, 8 };
    for (uint32_t it = 0; it < cases + cases / 4; it++) {
        const bool l2 = it >= cases;
        const uint32_t n = 2 + (uint32_t)lgc_below(&rng, 7), K = (uint32_t)lgc_below(&rng, 3);
        const uint32_t p = ps[lgc_below(&rng, 4)], q = p * (1 + (uint32_t)lgc_below(&rng, 2));
        memset(&C, 0, sizeof(C));
        C.P.p = p;
        C.seed = lgc_rng(&rng);
        th_random_terms(&rng, n, K + 1, &C.P);
        th_permute(&rng, n, &C.P);
        lgs_session_t S = lgs_session_of(n, K, q, l2 ? COMP_HASHMAP : th_backend(q), th3_session);
        S.l2 = l2;
        S.ctx = &C;
        if (lgs_session_run(&S)) return 1;
    }
    return th_print(&th3_tower, "th3") | th_print(&th3_gates, "th3") | th_print(&th3_l2, "th3");
}

/* --- th4: biased states ---------------------------------------------------------------------------------- */

static th_row_t th4_counts = { "r = 2: stored(i) = quasi(i) = 1 at every level", 0, 0 };
static th_row_t th4_state = { "r = 2: the state", 0, 0 };

static int
th4_session(const lgs_session_t *S)
{
    const th_case_t *C = (const th_case_t *)S->ctx;
    uint64_t rng = C->seed;
    const EVBDD_WGT two = th_exact() ? qisq2_lookup(2, 1, 0, 1, 0, 1, 0, 1) : complex_lookup(2.0, 0.0);
    const LIMDD e = glimdd_tower(C->P.t, C->P.nt, C->P.p, two);
    size_t st[TH_MAX_N], qu[TH_MAX_N];
    th_counts(e, S->n, st, qu);
    th4_counts.cases++;
    if (!th_all_one(st, S->n) || !th_all_one(qu, S->n)) th_fail(&th4_counts, "n = %u, k = %u, q = %u: a level without exactly one node", S->n, S->k, S->q);
    uint64_t y = 0;
    th4_state.cases++;
    if (!th_state_ok(e, &C->P, S->n, &rng, 0, &y)) th_fail(&th4_state, "n = %u, k = %u, q = %u: wrong amplitude at %" PRIu64, S->n, S->k, S->q, y);
    return 0;
}

static int
th4(void)
{
    static th_case_t C;
    uint64_t rng = UINT64_C(0x74683420);
    const uint32_t cases = th_full_scale() ? 320 : 80;
    static const uint32_t ps[3] = { 2, 4, 3 };
    for (uint32_t it = 0; it < cases; it++) {
        const uint32_t n = 2 + (uint32_t)lgc_below(&rng, 6), p = ps[lgc_below(&rng, 3)], h = 2 + (uint32_t)lgc_below(&rng, 2);
        memset(&C, 0, sizeof(C));
        C.P.p = p;
        C.P.rexp = 1;
        C.seed = lgc_rng(&rng);
        th_random_terms(&rng, n, h, &C.P);
        th_sort_terms(&C.P);
        lgs_session_t S = lgs_session_of(n, h - 2, p, th_backend(p), th4_session);
        S.ctx = &C;
        if (lgs_session_run(&S)) return 1;
    }
    return th_print(&th4_counts, "th4") | th_print(&th4_state, "th4");
}

/* --- th5: the QFT ---------------------------------------------------------------------------------------- */

static th_row_t th5_quasi = { "QFT towers: quasi(i) = 1", 0, 0 };
static th_row_t th5_rule = { "QFT towers: stored(i) iff qubit i couples nonzero mod 2^npairs to a lower one", 0, 0 };
static th_row_t th5_total = { "QFT towers: stored totals 2 npairs - 1 (MSB first) and npairs (LSB first)", 0, 0 };
static th_row_t th5_amps = { "QFT, npairs <= 4: the tower = from_amps, one edge, and the state", 0, 0 };
static th_row_t th5_fewer = { "QFT from amplitudes at q = 2^m: the stored totals of design 7.1", 0, 0 };

typedef struct {
    uint32_t npairs, m, pairs[8];
    int order;                  /* 0 MSB first, 1 LSB first, 2 random */
    size_t want_total;          /* the fewer-digits row's, or 0 */
    size_t got_total, got_quasi;
} th5_case_t;

/* The exponent (x y) mod 2^npairs of the QFT's amplitude at the basis state bits, x on the even qubits and y on the odd ones. */
static uint32_t
th5_xy(const th5_case_t *C, const bool *bits)
{
    uint64_t vx = 0, vy = 0;
    for (uint32_t i = 0; i < C->npairs; i++) {
        vx += (uint64_t)bits[2 * i] << C->pairs[i];
        vy += (uint64_t)bits[2 * i + 1] << C->pairs[i];
    }
    return (uint32_t)((vx * vy) % (UINT64_C(1) << C->npairs));
}

static EVBDD_WGT
th5_amp_fn(uint64_t y, void *ctx)
{
    const th5_case_t *C = (const th5_case_t *)ctx;
    bool bits[16];
    for (uint32_t j = 0; j < 2 * C->npairs; j++) bits[j] = (y >> j) & 1;
    const uint32_t N = UINT32_C(1) << C->npairs, f = th5_xy(C, bits);
    if (th_exact()) return th_q8_weight(lgq8_w((long)(f * (8 / N))));
    const lgo_cx z = lgo_omega((long)N, (long)f);
    return complex_lookup(z.re, z.im);
}

static int
th5_session(const lgs_session_t *S)
{
    th5_case_t *C = (th5_case_t *)S->ctx;
    const uint32_t n = S->n, N = UINT32_C(1) << C->npairs;
    size_t st[TH_MAX_N], qu[TH_MAX_N];
    if (C->want_total != 0) {
        /* Fewer digits: from amplitudes in a group of q = 2^m. */
        const LIMDD e = glimdd_from_amps(th5_amp_fn, C);
        th_counts(e, n, st, qu);
        C->got_total = th_total(st, n);
        C->got_quasi = 0;
        for (uint32_t i = 0; i < n; i++)
            if (qu[i] > C->got_quasi) C->got_quasi = qu[i];
        th5_fewer.cases++;
        if (C->got_total != C->want_total)
            th_fail(&th5_fewer, "(npairs, m) = (%u, %u), %s first: stored total %zu, wanted %zu", C->npairs, C->m, C->order == 0 ? "MSB" : "LSB",
                    C->got_total, C->want_total);
        return 0;
    }
    glimdd_term_t terms[64];
    const size_t nt = glimdd_qft_terms(C->npairs, C->pairs, terms);
    test_assert(nt <= (size_t)C->npairs * C->npairs);
    const LIMDD e = glimdd_tower(terms, nt, N, EVBDD_ONE);
    th_counts(e, n, st, qu);
    th5_quasi.cases++;
    if (!th_all_one(qu, n)) th_fail(&th5_quasi, "npairs = %u, order %d: quasi(i) is not 1 everywhere", C->npairs, C->order);
    size_t pred[TH_MAX_N];
    memset(pred, 0, sizeof(pred));
    for (size_t i = 0; i < nt; i++) pred[terms[i].q[0]] = 1;
    th5_rule.cases++;
    if (!th_levels_eq(st, pred, n)) th_fail(&th5_rule, "npairs = %u, order %d: stored(i) breaks the rule", C->npairs, C->order);
    if (C->order < 2) {
        th5_total.cases++;
        const size_t want = C->order == 0 ? 2 * C->npairs - 1 : C->npairs;
        if (th_total(st, n) != want)
            th_fail(&th5_total, "npairs = %u, %s first: stored total %zu, wanted %zu", C->npairs, C->order == 0 ? "MSB" : "LSB", th_total(st, n), want);
    }
    if (C->npairs <= 4) {
        const LIMDD e2 = glimdd_from_amps(th5_amp_fn, C);
        bool bits[16], ok = th_same_edge(e, e2);
        for (uint64_t y = 0; ok && y < (UINT64_C(1) << n); y++) {
            for (uint32_t j = 0; j < n; j++) bits[j] = (y >> j) & 1;
            ok = th_amp_ok(e, bits, n, lgo_omega((long)N, (long)th5_xy(C, bits)));
        }
        th5_amps.cases++;
        if (!ok) th_fail(&th5_amps, "npairs = %u, order %d: %s", C->npairs, C->order, th_same_edge(e, e2) ? "a wrong amplitude" : "two edges");
    }
    return 0;
}

static int
th5(void)
{
    static th5_case_t C;
    uint64_t rng = UINT64_C(0x74683520);
    for (uint32_t np = 1; np <= 5; np++) {
        const uint32_t N = UINT32_C(1) << np;
        for (int order = 0; order < 3; order++) {
            for (int rep = 0; rep < (order == 2 ? 3 : 1); rep++) {
                memset(&C, 0, sizeof(C));
                C.npairs = np;
                C.m = np;
                C.order = order;
                for (uint32_t i = 0; i < np; i++) C.pairs[i] = order == 0 ? np - 1 - i : i;
                if (order == 2)
                    for (uint32_t i = np; i-- > 1;) {
                        const uint32_t j = (uint32_t)lgc_below(&rng, i + 1), s = C.pairs[i];
                        C.pairs[i] = C.pairs[j];
                        C.pairs[j] = s;
                    }
                lgs_session_t S = lgs_session_of(2 * np, 0, N, th_backend(N), th5_session);
                S.ctx = &C;
                if (lgs_session_run(&S)) return 1;
            }
        }
    }
    /* Fewer digits (design 7.1, from the model's log): (npairs, m), then the stored totals MSB first and LSB first. */
    static const uint32_t fewer[6][4] = { { 3, 3, 5, 3 }, { 3, 2, 6, 4 }, { 3, 1, 12, 8 }, { 4, 4, 7, 4 }, { 4, 3, 8, 5 }, { 4, 2, 14, 9 } };
    char line[1024];
    int at = 0;
    for (int f = 0; f < 6; f++) {
        for (int order = 0; order < 2; order++) {
            memset(&C, 0, sizeof(C));
            C.npairs = fewer[f][0];
            C.m = fewer[f][1];
            C.order = order;
            for (uint32_t i = 0; i < C.npairs; i++) C.pairs[i] = order == 0 ? C.npairs - 1 - i : i;
            C.want_total = fewer[f][2 + order];
            lgs_session_t S = lgs_session_of(2 * C.npairs, 0, UINT32_C(1) << C.m, COMP_HASHMAP, th5_session);
            S.ctx = &C;
            if (lgs_session_run(&S)) return 1;
            at += snprintf(line + at, sizeof(line) - (size_t)at, "%s(%u, %u) %s %zu, max quasi %zu", at == 0 ? "" : "; ", C.npairs, C.m,
                           order == 0 ? "MSB" : "LSB", C.got_total, C.got_quasi);
        }
    }
    printf("th5: from amplitudes at q = 2^m, k = 0, on floats, stored totals: %s\n", line);
    return th_print(&th5_quasi, "th5") | th_print(&th5_rule, "th5") | th_print(&th5_total, "th5") | th_print(&th5_amps, "th5") |
           th_print(&th5_fewer, "th5");
}

/* --- th6: Boolean functions -------------------------------------------------------------------------------- */

static th_row_t th6_counts = { "glimdd_from_bdd's counts = the plain OBDD's", 0, 0 };
static th_row_t th6_labels = { "every label I", 0, 0 };
static th_row_t th6_state = { "the state, up to 10 qubits", 0, 0 };
static th_row_t th6_l2 = { "under L2 on floats: the counts and the state", 0, 0 };
static th_row_t th6_true = { "the constant true, with and without L2: the counts, the label I without L2, the state", 0, 0 };

#define TH6_MAX_N 16

typedef struct {
    uint8_t tt[1u << TH6_MAX_N];      /* the truth table, the oracle's order: qubit 0 the high bit of the index */
    uint32_t n;
    int kind;                          /* 0 a random function, 1 a CSS coset, 2 the constant true */
} th6_case_t;

static const char *const th6_kind[3] = { "a random function", "a CSS coset", "the constant true" };

/* Sylvan's BDD of the truth table, variable j for qubit j, by sylvan_makenode: a plain recursion on this worker. */
static BDD
th6_bdd(const th6_case_t *C, uint32_t var, uint64_t off)
{
    if (var == C->n) return C->tt[off] ? sylvan_true : sylvan_false;
    const uint64_t half = UINT64_C(1) << (C->n - 1 - var);
    const BDD lo = th6_bdd(C, var + 1, off), hi = th6_bdd(C, var + 1, off + half);
    return sylvan_makenode(var, lo, hi);
}

/* Whether every label e reaches is I, zero edges aside; each node once. */
static bool
th6_labels_id(LIMDD e, lgw_map_t *seen)
{
    if (limdd_edge_is_zero(e)) return true;
    if (limdd_label(e) != LIMDD_LIM_IDENTITY) return false;
    const LIMDD_TARG t = limdd_target(e);
    if (t == LIMDD_TERMINAL || !lgw_put(seen, t, 0, 0)) return true;
    return th6_labels_id(limdd_node_low(t), seen) && th6_labels_id(limdd_node_high(t), seen);
}

static int
th6_session(const lgs_session_t *S)
{
    const th6_case_t *C = (const th6_case_t *)S->ctx;
    const uint32_t n = S->n;
    const BDD f = th6_bdd(C, 0, 0);
    const LIMDD e = glimdd_from_bdd(f);
    size_t st[TH6_MAX_N], qu[TH6_MAX_N], ost[TH6_MAX_N], oqu[TH6_MAX_N];
    th_counts(e, n, st, qu);
    uint32_t nn = n;
    (void)lgw_counts(f, n, lgw_bdd_read, &nn, ost, oqu);
    /* The constant true has a row of its own, as no random draw gives it. */
    th_row_t *const counts = C->kind == 2 ? &th6_true : S->l2 ? &th6_l2 : &th6_counts;
    counts->cases++;
    if (!th_levels_eq(st, ost, n) || !th_levels_eq(qu, oqu, n))
        th_fail(counts, "n = %u, k = %u, q = %u, %s: the counts differ from the OBDD's", n, S->k, S->q, th6_kind[C->kind]);
    if (!S->l2) {
        lgw_map_t seen;
        lgw_alloc(&seen, 64);
        th_row_t *const labels = C->kind == 2 ? &th6_true : &th6_labels;
        labels->cases++;
        if (!th6_labels_id(e, &seen)) th_fail(labels, "n = %u, k = %u, q = %u, %s: a label other than I", n, S->k, S->q, th6_kind[C->kind]);
        lgw_free(&seen);
    }
    if (n <= 10) {
        bool bits[TH6_MAX_N], ok = true;
        uint64_t y = 0;
        for (; ok && y < (UINT64_C(1) << n); y++) {
            for (uint32_t j = 0; j < n; j++) bits[j] = (y >> (n - 1 - j)) & 1;
            ok = th_amp_ok(e, bits, n, lgo_c(C->tt[y] ? 1.0 : 0.0, 0.0));
        }
        th_row_t *const state = C->kind == 2 ? &th6_true : S->l2 ? &th6_l2 : &th6_state;
        state->cases++;
        if (!ok) th_fail(state, "n = %u, k = %u, q = %u, %s%s: wrong amplitude at %" PRIu64, n, S->k, S->q, th6_kind[C->kind], S->l2 ? " under L2" : "", y - 1);
    }
    return 0;
}

/* A random function of density 1/20, 1/4 or 1/2, or the indicator of a CSS coset: r parity constraints sum_{i in S_j} y_i = b_j. */
static bool
th6_draw(th6_case_t *C, uint64_t *rng)
{
    const uint32_t n = C->n, N = UINT32_C(1) << n;
    bool any = false;
    if (C->kind == 0) {
        static const uint32_t dens[3] = { 20, 4, 2 };
        const uint32_t d = dens[lgc_below(rng, 3)];
        for (uint32_t y = 0; y < N; y++) {
            C->tt[y] = lgc_below(rng, d) == 0;
            any = any || C->tt[y];
        }
        return any;
    }
    const uint32_t r = 1 + (uint32_t)lgc_below(rng, n - 1);
    uint32_t mask[TH6_MAX_N], b[TH6_MAX_N];
    for (uint32_t j = 0; j < r; j++) {
        mask[j] = 1 + (uint32_t)lgc_below(rng, N - 1);
        b[j] = (uint32_t)lgc_below(rng, 2);
    }
    for (uint32_t y = 0; y < N; y++) {
        bool in = true;
        for (uint32_t j = 0; j < r && in; j++) in = (uint32_t)__builtin_popcount(y & mask[j]) % 2 == b[j];
        C->tt[y] = in;
        any = any || in;
    }
    return any;
}

static int
th6(void)
{
    static th6_case_t C;
    uint64_t rng = UINT64_C(0x74683620);
    const uint32_t cases = th_full_scale() ? 400 : 100;
    static const uint32_t qs[4] = { 2, 3, 4, 8 };
    for (uint32_t it = 0; it < cases + cases / 5; it++) {
        const bool l2 = it >= cases;
        memset(&C, 0, sizeof(C));
        C.n = 2 + (uint32_t)lgc_below(&rng, l2 ? 9 : TH6_MAX_N - 1);
        C.kind = (int)(it % 2);
        if (!th6_draw(&C, &rng)) continue;
        const uint32_t k = (uint32_t)lgc_below(&rng, 3), q = qs[lgc_below(&rng, 4)];
        lgs_session_t S = lgs_session_of(C.n, k, q, l2 ? COMP_HASHMAP : th_backend(q), th6_session);
        S.bdd = true;
        S.l2 = l2;
        S.sylvan = (size_t)1 << 18;
        S.cache = (size_t)1 << 16;
        if (C.n >= 14) S.node_t = (size_t)1 << 16;
        S.ctx = &C;
        if (lgs_session_run(&S)) return 1;
    }
    /*
     * The constant true, after the draws, so that none of theirs moves: glimdd_from_bdd answers it before any node,
     * and under L2 puts 2^(n/2) on the edge, as the edge skips all n levels (D138 (b)).
     */
    static const struct {
        uint32_t n, k, q;
    } true_cells[4] = { { 1, 0, 2 }, { 2, 1, 4 }, { 5, 0, 3 }, { 10, 1, 8 } };
    for (uint32_t i = 0; i < 8; i++) {
        const bool l2 = i >= 4;
        memset(&C, 0, sizeof(C));
        C.n = true_cells[i % 4].n;
        C.kind = 2;
        memset(C.tt, 1, (size_t)1 << C.n);
        const uint32_t k = true_cells[i % 4].k, q = true_cells[i % 4].q;
        lgs_session_t S = lgs_session_of(C.n, k, q, l2 ? COMP_HASHMAP : th_backend(q), th6_session);
        S.bdd = true;
        S.l2 = l2;
        S.ctx = &C;
        if (lgs_session_run(&S)) return 1;
    }
    return th_print(&th6_counts, "th6") | th_print(&th6_labels, "th6") | th_print(&th6_state, "th6") | th_print(&th6_l2, "th6") |
           th_print(&th6_true, "th6");
}

/* --- th7: monotone in the group ---------------------------------------------------------------------------- */

#define TH7_GROUPS 13

static const uint32_t th7_kq[TH7_GROUPS][2] = { { 0, 1 }, { 0, 2 }, { 1, 2 }, { 2, 2 }, { 0, 4 }, { 1, 4 }, { 2, 4 },
                                                { 0, 8 }, { 1, 8 }, { 2, 8 }, { 0, 3 }, { 1, 3 }, { 2, 3 } };

typedef struct {
    lgc_state_t s[LGC_MAX_STATES];
    size_t ns;
    size_t stored[TH7_GROUPS][LGC_MAX_STATES][LGO_MAX_QUBITS];
    size_t quasi[TH7_GROUPS][LGC_MAX_STATES][LGO_MAX_QUBITS];
    int g;
} th7_ctx_t;

static EVBDD_WGT
th7_fn(uint64_t y, void *ctx)
{
    const void *const *c = (const void *const *)ctx;
    const lgc_state_t *s = (const lgc_state_t *)c[0];
    const uint32_t n = *(const uint32_t *)c[1];
    const lgo_cx z = s->z[lgs_rev(y, n)];
    return hypot(z.re, z.im) < 1e-12 ? EVBDD_ZERO : complex_lookup(z.re, z.im);
}

static int
th7_session(const lgs_session_t *S)
{
    th7_ctx_t *X = (th7_ctx_t *)S->ctx;
    for (size_t i = 0; i < X->ns; i++) {
        const void *ctx[2] = { &X->s[i], &S->n };
        const LIMDD e = glimdd_from_amps(th7_fn, (void *)ctx);
        th_counts(e, S->n, X->stored[X->g][i], X->quasi[X->g][i]);
    }
    return 0;
}

static th_row_t th7_mono = { "the counts of G(k', q') at most those of G(k, q) inside it, at every level", 0, 0 };

static int
th7(void)
{
    static th7_ctx_t X;
    for (uint32_t n = 3; n <= 4; n++) {
        X.ns = lgc_corpus(n, UINT64_C(0x74683720) + n, X.s);
        for (int g = 0; g < TH7_GROUPS; g++) {
            X.g = g;
            lgs_session_t S = lgs_session_of(n, th7_kq[g][0], th7_kq[g][1], COMP_HASHMAP, th7_session);
            S.ctx = &X;
            if (lgs_session_run(&S)) return 1;
        }
        for (int a = 0; a < TH7_GROUPS; a++) {
            for (int b = 0; b < TH7_GROUPS; b++) {
                const uint32_t ka = th7_kq[a][0], qa = th7_kq[a][1], kb = th7_kq[b][0], qb = th7_kq[b][1];
                if (a == b || !(qa == 1 || (ka <= kb && qb % qa == 0))) continue;
                for (size_t i = 0; i < X.ns; i++) {
                    th7_mono.cases++;
                    for (uint32_t l = 0; l < n; l++) {
                        if (X.stored[b][i][l] > X.stored[a][i][l] || X.quasi[b][i][l] > X.quasi[a][i][l]) {
                            th_fail(&th7_mono, "n = %u, %s (state %zu), level %u: G(%u, %u) has %zu stored and %zu quasi, G(%u, %u) %zu and %zu", n,
                                    X.s[i].family, i, l, kb, qb, X.stored[b][i][l], X.quasi[b][i][l], ka, qa, X.stored[a][i][l], X.quasi[a][i][l]);
                            break;
                        }
                    }
                }
            }
        }
    }
    return th_print(&th7_mono, "th7");
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_theory")) return 1;
    printf("test_limdd_gen_theory: TH1 to TH7 of step T7%s\n", th_full_scale() ? ", at full scale" : "");
    if (lgs_part("th1") && th1()) return 1;
    if (lgs_part("th2") && th2()) return 1;
    if (lgs_part("th3") && th3()) return 1;
    if (lgs_part("th4") && th4()) return 1;
    if (lgs_part("th5") && th5()) return 1;
    if (lgs_part("th6") && th6()) return 1;
    if (lgs_part("th7") && th7()) return 1;
    return 0;
}
