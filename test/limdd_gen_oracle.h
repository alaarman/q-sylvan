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
 * Brute-force oracle for the generalised LIMDD tests (test_limdd_gen_*).
 *
 * Dense states on at most LGO_MAX_QUBITS qubits, and the label groups
 * G(k,q) = <C^{<=k}R_q> and G(k,q,X) = <C^{<=k}R_q, X> of arXiv 2609.35271,
 * written for the theory note glimdd-fully-reduced.tex ("the note") and
 * ported from its reference script glimdd_ref.py. Nothing here comes from the
 * library: an oracle that shared the library's algebra would agree with it
 * when both are wrong. test_limdd_gen_oracle checks this header against
 * fixtures that glimdd_ref.py wrote (benchmark/glimdd/gen_oracle_fixtures.py).
 *
 * CONVENTIONS, as in the note (section 0) and glimdd_ref.py.
 *
 * - QUBIT 0 IS THE TOP QUBIT AND THE MOST SIGNIFICANT BIT. On m qubits the
 *   basis index is y = sum_i y_i 2^(m-1-i), and qubit i is bit (m-1-i) of y
 *   and of an X-part. Level 0 is the root, qubit j is level j, the leaf is
 *   level n, and a node at level l splits on qubit l: its state is
 *   |0>(x)v_0 + |1>(x)v_1 with v_0 = v[0 .. N/2) and v_1 = v[N/2 .. N).
 *   The Pauli LIMDD tests use the OPPOSITE order (bit k is qubit k; see
 *   eval_at in test_limdd_canon.c): there qubit i of n is bit i, here bit
 *   (n-1-i).
 * - A digit sits on a set a of qubits with 1 <= |a| <= min(k+1, m). The sets
 *   are in the paper's order (15): decreasing arity, lexicographic within an
 *   arity, so the sets holding the top qubit come first. G->mask[j] is set j
 *   as a mask over basis-index bits, so "a is a subset of y" is
 *   (y & mask) == mask, and f_d(y) = sum of the d_j whose set is in y.
 * - A LIM is lambda D(d) X^x in standard form (paper (12)): the matrix that
 *   maps v to (lambda D(d) X^x v)(y) = lambda w_q^{f_d(y)} v(y XOR x), with
 *   w_q = exp(2 pi i / q). Its group part is (x, d) and its scalar lambda.
 *   Without X, x is 0.
 * - Def. 1.1: Stab(v) = {A a LIM : A v = v}, scalar included. By Lemma 1.2
 *   its scalars lie in Phi_G = <w_q> without X and <w_2q> with X; nothing
 *   here assumes it (stabilisers are found by proportionality), but
 *   lgo_root_index reads a scalar as a phase digit in Z_q or Z_2q.
 * - Def. 1.7: LIMs are ordered by x (as an integer, so bit by bit in level
 *   order, top level first), then by the digits in set order (each in
 *   0..q-1), then by |lambda| and last by arg lambda in [0, 2 pi).
 *
 * WHAT IS HERE.
 * - Groups: lgo_group_init; elements of G modulo phase are numbered by the
 *   key x * q^M + sum_j d_j q^j, as glimdd_ref.py's gk, and enumerated with
 *   lgo_diter_*, which never materialises the group.
 * - Elements: products, inverses and the action on a dense vector are done
 *   on monomial matrices diag(lambda w_q^e) X^x and decoded back to standard
 *   form by Moebius inversion of e, so no group law (Lemma 1) is assumed.
 * - Finite sets of LIMs (lgo_set_t): products, cosets, the minimum of Def. 1.7.
 * - lgo_stab: Def. 1.1 by brute force. lgo_stab_paper: the paper's p.4
 *   stabiliser, for the issue-1 counterexamples.
 * - lgo_class_brute: the R4 class Cl(w0, L1, w1) of Section 1, by brute
 *   force over the node group; lgo_class_formula: Prop. 1.3 (prop:class),
 *   D_{k-1} S_0 L_1 S_1 plus the twisted coset.
 * - lgo_equiv, lgo_skippable_brute (the definition), lgo_skippable (Lemma 3.1,
 *   lem:orbit, much cheaper), lgo_tbits (Def. 9.8).
 * - lgo_level_counts: stored(i) and quasi(i), the per-level node counts of
 *   the fully reduced and of the quasi-reduced diagram (Prop. 11.1).
 * - lgo_paper_group_order: the order of the matrix group <G> by closure.
 *
 * COST. Everything enumerates G modulo phase, which has q^M 2^(m[X]) elements
 * (M the number of sets): fine for at most 4 qubits with q <= 2 at any k, q = 4
 * with k <= 1 (a single state at 4 qubits), and q in {3, 8} with k <= 2 on at
 * most 3 qubits. lgo_class_brute enumerates the node group, one qubit more
 * than the children. Every function that enumerates refuses groups above
 * LGO_ENUM_MAX elements. Floating point throughout, with the tolerances of
 * glimdd_ref.py: LGO_RTOL for vector identities, LGO_MTOL for scalars.
 *
 * Every function is static inline, so a test that includes this header and
 * calls only part of it still builds with -Wall -Wextra -Werror. A set keeps a
 * pointer to its group, which must outlive it.
 */

#ifndef LIMDD_GEN_ORACLE_H
#define LIMDD_GEN_ORACLE_H

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define LGO_MAX_QUBITS 5
#define LGO_MAX_DIM    (1u << LGO_MAX_QUBITS)
#define LGO_MAX_SETS   ((1u << LGO_MAX_QUBITS) - 1u)
#define LGO_MAX_Q      64
#define LGO_ENUM_MAX   (UINT64_C(1) << 26)
#define LGO_RTOL       1e-9
#define LGO_MTOL       1e-7
#define LGO_TAU        6.283185307179586476925286766559
#define LGO_NONE       UINT32_MAX

/* Misuse of the oracle is a bug in the test, not a failed check: stop. */
#define LGO_REQUIRE(cond, ...)                                              \
    do {                                                                    \
        if (!(cond)) {                                                      \
            fprintf(stderr, "limdd_gen_oracle.h:%d: ", __LINE__);           \
            fprintf(stderr, __VA_ARGS__);                                   \
            fprintf(stderr, "\n");                                          \
            abort();                                                        \
        }                                                                   \
    } while (0)

/* --- complex numbers ------------------------------------------------------ */

/* Not <complex.h>: its macro I would take the name of the identity. */
typedef struct { double re, im; } lgo_cx;

static inline lgo_cx
lgo_c(double re, double im)
{
    lgo_cx r;
    r.re = re;
    r.im = im;
    return r;
}

static inline lgo_cx lgo_cadd(lgo_cx a, lgo_cx b) { return lgo_c(a.re + b.re, a.im + b.im); }
static inline lgo_cx lgo_csub(lgo_cx a, lgo_cx b) { return lgo_c(a.re - b.re, a.im - b.im); }
static inline lgo_cx lgo_cconj(lgo_cx a) { return lgo_c(a.re, -a.im); }
static inline lgo_cx lgo_cscale(lgo_cx a, double s) { return lgo_c(a.re * s, a.im * s); }
static inline double lgo_cnorm2(lgo_cx a) { return a.re * a.re + a.im * a.im; }
static inline double lgo_cabs(lgo_cx a) { return hypot(a.re, a.im); }

static inline lgo_cx
lgo_cmul(lgo_cx a, lgo_cx b)
{
    return lgo_c(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}

static inline lgo_cx
lgo_cdiv(lgo_cx a, lgo_cx b)
{
    const double n = lgo_cnorm2(b);
    return lgo_c((a.re * b.re + a.im * b.im) / n, (a.im * b.re - a.re * b.im) / n);
}

static inline lgo_cx lgo_cinv(lgo_cx a) { return lgo_cdiv(lgo_c(1.0, 0.0), a); }

/** |a - b| <= tol * max(1, |a|): glimdd_ref.py's test for one scalar. */
static inline bool
lgo_ceq(lgo_cx a, lgo_cx b, double tol)
{
    return lgo_cabs(lgo_csub(a, b)) <= tol * fmax(1.0, lgo_cabs(a));
}

/** w_N^j = exp(2 pi i j / N), exact where it is one of 1, i, -1, -i. */
static inline lgo_cx
lgo_omega(long N, long j)
{
    j %= N;
    if (j < 0) j += N;
    if ((4 * j) % N == 0) {
        static const double re[4] = { 1, 0, -1, 0 }, im[4] = { 0, 1, 0, -1 };
        const long t = (4 * j) / N;
        return lgo_c(re[t], im[t]);
    }
    const double t = LGO_TAU * (double)j / (double)N;
    return lgo_c(cos(t), sin(t));
}

/** arg a in [0, 2 pi); an argument within 1e-7 of 2 pi counts as 0. */
static inline double
lgo_arg02(lgo_cx a)
{
    double t = atan2(a.im, a.re);
    if (t < 0) t += LGO_TAU;
    if (t > LGO_TAU - 1e-7) t = 0;
    return t;
}

/** The j in 0..N-1 with mu = w_N^j, or -1 if mu is no N-th root of unity. */
static inline int
lgo_root_index(lgo_cx mu, int N)
{
    if (fabs(lgo_cabs(mu) - 1.0) > LGO_MTOL) return -1;
    const double t = atan2(mu.im, mu.re) * (double)N / LGO_TAU;
    const double j = floor(t + 0.5);
    if (fabs(t - j) > LGO_MTOL) return -1;
    return (int)((((long)j % N) + N) % N);
}

/* --- groups --------------------------------------------------------------- */

typedef struct {
    int m;                          /* qubits */
    int k;                          /* digits on sets of up to k+1 qubits */
    int q;                          /* R_q = diag(1, w_q) */
    bool X;                         /* the bit flips are in the group */
    int M;                          /* number of sets, so of digits */
    uint32_t N;                     /* 2^m */
    uint32_t mask[LGO_MAX_SETS];    /* set j over basis-index bits, order (15) */
    int arity[LGO_MAX_SETS];
    int pos[LGO_MAX_DIM];           /* the set index of a mask, -1 if none */
    uint64_t qpow[LGO_MAX_SETS];    /* q^j, when keyable */
    uint64_t nD;                    /* q^M, the D(d) */
    uint64_t size;                  /* nD * (X ? N : 1): G modulo phase */
    bool keyable;                   /* size < 2^62, so keys are unique */
    bool enumerable;                /* size <= LGO_ENUM_MAX */
    lgo_cx wq[LGO_MAX_Q];           /* w_q^j */
} lgo_group_t;

/** The bit of qubit i in a basis index on m qubits. */
static inline uint32_t
lgo_qubit_bit(int m, int i)
{
    return 1u << (m - 1 - i);
}

static inline void
lgo_group_init(lgo_group_t *G, int m, int k, int q, bool X)
{
    LGO_REQUIRE(m >= 0 && m <= LGO_MAX_QUBITS, "m = %d out of range", m);
    LGO_REQUIRE(k >= 0, "k = %d", k);
    LGO_REQUIRE(q >= 1 && q <= LGO_MAX_Q, "q = %d out of range", q);
    memset(G, 0, sizeof *G);
    G->m = m;
    G->k = k;
    G->q = q;
    G->X = X;
    G->N = 1u << m;
    for (uint32_t y = 0; y < LGO_MAX_DIM; y++) G->pos[y] = -1;

    /* Order (15): arity min(k+1, m) down to 1, combinations in lex order. */
    const int top = (k + 1 < m) ? k + 1 : m;
    int M = 0;
    for (int ar = top; ar >= 1; ar--) {
        int c[LGO_MAX_QUBITS];
        for (int i = 0; i < ar; i++) c[i] = i;
        for (;;) {
            uint32_t mk = 0;
            for (int i = 0; i < ar; i++) mk |= lgo_qubit_bit(m, c[i]);
            G->mask[M] = mk;
            G->arity[M] = ar;
            G->pos[mk] = M;
            M++;
            int i = ar - 1;
            while (i >= 0 && c[i] == m - ar + i) i--;
            if (i < 0) break;
            c[i]++;
            for (int j = i + 1; j < ar; j++) c[j] = c[j - 1] + 1;
        }
    }
    G->M = M;

    const uint64_t lim = UINT64_C(1) << 62;
    uint64_t nD = 1;
    bool fits = true;
    for (int j = 0; j < M; j++) {
        G->qpow[j] = fits ? nD : 0;
        if (fits && nD > lim / (uint64_t)q) fits = false;
        if (fits) nD *= (uint64_t)q;
    }
    const uint64_t xs = X ? G->N : 1;
    G->keyable = fits && nD <= lim / xs;
    G->nD = fits ? nD : UINT64_MAX;
    G->size = G->keyable ? nD * xs : UINT64_MAX;
    G->enumerable = G->keyable && G->size <= LGO_ENUM_MAX;
    for (int j = 0; j < q; j++) G->wq[j] = lgo_omega(q, j);
}

/** The number of X-parts: N with X, 1 (only x = 0) without. */
static inline uint32_t
lgo_num_x(const lgo_group_t *G)
{
    return G->X ? G->N : 1u;
}

/** |Phi_G|: 2q with X, q without (the note's Phi_G; Lemma 1.2). */
static inline int
lgo_phi_order(const lgo_group_t *G)
{
    return G->X ? 2 * G->q : G->q;
}

/** The set index of the qubits a[0..na-1] (any order), -1 if it is no set of G. */
static inline int
lgo_set_index(const lgo_group_t *G, const int *a, int na)
{
    uint32_t mk = 0;
    for (int i = 0; i < na; i++) {
        LGO_REQUIRE(a[i] >= 0 && a[i] < G->m, "qubit %d of %d", a[i], G->m);
        mk |= lgo_qubit_bit(G->m, a[i]);
    }
    return mk ? G->pos[mk] : -1;
}

/* --- LIMs ----------------------------------------------------------------- */

typedef struct {
    uint32_t x;                     /* X-part, over basis-index bits */
    uint8_t d[LGO_MAX_SETS];        /* digits in Z_q, in set order; d[j >= M] unused */
    lgo_cx mu;                      /* the scalar lambda */
} lgo_lim_t;

static inline lgo_lim_t
lgo_lim_make(const lgo_group_t *G, uint32_t x, const uint8_t *d, lgo_cx mu)
{
    lgo_lim_t g;
    memset(&g, 0, sizeof g);
    LGO_REQUIRE(x < G->N && (G->X || x == 0), "x = %u not in the group", x);
    g.x = x;
    for (int j = 0; j < G->M; j++) {
        LGO_REQUIRE(d == NULL || d[j] < G->q, "digit %d out of Z_%d", d ? d[j] : 0, G->q);
        g.d[j] = d ? d[j] : 0;
    }
    g.mu = mu;
    return g;
}

/** lambda I. */
static inline lgo_lim_t
lgo_lim_scalar(lgo_cx mu)
{
    lgo_lim_t g;
    memset(&g, 0, sizeof g);
    g.mu = mu;
    return g;
}

static inline lgo_lim_t lgo_lim_identity(void) { return lgo_lim_scalar(lgo_c(1.0, 0.0)); }

/** The key of g's group part: x q^M + sum_j d_j q^j (glimdd_ref.py's gk). */
static inline uint64_t
lgo_key(const lgo_group_t *G, const lgo_lim_t *g)
{
    LGO_REQUIRE(G->keyable, "group too large for keys");
    uint64_t key = (uint64_t)g->x * G->nD;
    for (int j = 0; j < G->M; j++) key += (uint64_t)g->d[j] * G->qpow[j];
    return key;
}

static inline lgo_lim_t
lgo_from_key(const lgo_group_t *G, uint64_t key, lgo_cx mu)
{
    LGO_REQUIRE(G->keyable && key < G->size, "key out of range");
    lgo_lim_t g;
    memset(&g, 0, sizeof g);
    g.x = (uint32_t)(key / G->nD);
    uint64_t r = key % G->nD;
    for (int j = 0; j < G->M; j++) {
        g.d[j] = (uint8_t)(r % (uint64_t)G->q);
        r /= (uint64_t)G->q;
    }
    g.mu = mu;
    return g;
}

/** Same group part, and scalars within LGO_MTOL. */
static inline bool
lgo_lim_eq(const lgo_group_t *G, const lgo_lim_t *a, const lgo_lim_t *b)
{
    if (a->x != b->x) return false;
    for (int j = 0; j < G->M; j++) if (a->d[j] != b->d[j]) return false;
    return lgo_ceq(a->mu, b->mu, LGO_MTOL);
}

/** Def. 1.7 (def:order); returns -1, 0 or 1. Scalars are compared with LGO_MTOL. */
static inline int
lgo_cmp(const lgo_group_t *G, const lgo_lim_t *a, const lgo_lim_t *b)
{
    if (a->x != b->x) return a->x < b->x ? -1 : 1;
    for (int j = 0; j < G->M; j++)
        if (a->d[j] != b->d[j]) return a->d[j] < b->d[j] ? -1 : 1;
    const double ma = lgo_cabs(a->mu), mb = lgo_cabs(b->mu);
    if (fabs(ma - mb) > LGO_MTOL * fmax(1.0, fmax(ma, mb))) return ma < mb ? -1 : 1;
    const double aa = lgo_arg02(a->mu), ab = lgo_arg02(b->mu);
    if (fabs(aa - ab) > LGO_MTOL) return aa < ab ? -1 : 1;
    return 0;
}

/**
 * Lemma 1.8(i) (lem:normal): mu = lambda0 w_P^p with P = |Phi_G| and
 * arg lambda0 in [0, 2 pi / P). R4 minimises p as the last coordinate.
 */
static inline void
lgo_scalar_split(const lgo_group_t *G, lgo_cx mu, lgo_cx *lambda0, int *p)
{
    const int P = lgo_phi_order(G);
    int j = (int)floor(lgo_arg02(mu) * (double)P / LGO_TAU + 1e-7);
    if (j >= P) j -= P;
    if (j < 0) j = 0;
    *p = j;
    *lambda0 = lgo_cmul(mu, lgo_omega(P, -j));
}

static inline void
lgo_lim_fprint(FILE *f, const lgo_group_t *G, const lgo_lim_t *g)
{
    fprintf(f, "(%.12g%+.12gi)*", g->mu.re, g->mu.im);
    bool any = false;
    for (int j = 0; j < G->M; j++) {
        if (!g->d[j]) continue;
        fprintf(f, "%sR%d[", any ? " " : "", G->q);
        bool first = true;
        for (int i = 0; i < G->m; i++)
            if (G->mask[j] & lgo_qubit_bit(G->m, i)) {
                fprintf(f, "%s%d", first ? "" : ",", i);
                first = false;
            }
        fprintf(f, "]^%d", g->d[j]);
        any = true;
    }
    for (int i = 0; i < G->m; i++)
        if (g->x & lgo_qubit_bit(G->m, i)) {
            fprintf(f, "%sX[%d]", any ? " " : "", i);
            any = true;
        }
    if (!any) fprintf(f, "I");
}

/* --- monomial matrices ---------------------------------------------------- */

/*
 * diag(w) X^x with w(y) = mu w_q^e[y]. The exponents are exact, so a product
 * of LIMs is exact up to its scalar, and decoding is integer arithmetic.
 */
typedef struct {
    uint32_t x;
    lgo_cx mu;
    uint8_t e[LGO_MAX_DIM];
} lgo_mono_t;

/** f_d(y) mod q. */
static inline unsigned
lgo_fd(const lgo_group_t *G, const uint8_t *d, uint32_t y)
{
    unsigned f = 0;
    for (int j = 0; j < G->M; j++)
        if ((y & G->mask[j]) == G->mask[j]) f += d[j];
    return f % (unsigned)G->q;
}

static inline void
lgo_to_mono(const lgo_group_t *G, const lgo_lim_t *g, lgo_mono_t *o)
{
    memset(o, 0, sizeof *o);
    o->x = g->x;
    o->mu = g->mu;
    for (uint32_t y = 0; y < G->N; y++) o->e[y] = (uint8_t)lgo_fd(G, g->d, y);
}

/**
 * The standard form of o: read the phases, Moebius-invert them into digits.
 * False if o is not in C* G (a digit on a set larger than k+1, or an X-part
 * in a group without X).
 */
static inline bool
lgo_from_mono(const lgo_group_t *G, const lgo_mono_t *o, lgo_lim_t *g)
{
    const int q = G->q;
    int E[LGO_MAX_DIM];
    for (uint32_t y = 0; y < G->N; y++) E[y] = ((int)o->e[y] - (int)o->e[0] + q) % q;
    for (int i = 0; i < G->m; i++) {
        const uint32_t bit = 1u << i;
        for (uint32_t a = 0; a < G->N; a++)
            if (a & bit) E[a] = (E[a] - E[a ^ bit] + q) % q;
    }
    for (uint32_t a = 1; a < G->N; a++)
        if (E[a] != 0 && G->pos[a] < 0) return false;
    if (!G->X && o->x != 0) return false;
    memset(g, 0, sizeof *g);
    g->x = o->x;
    for (int j = 0; j < G->M; j++) g->d[j] = (uint8_t)E[G->mask[j]];
    g->mu = lgo_cmul(o->mu, G->wq[o->e[0]]);
    return true;
}

/** (diag(wa) X^xa)(diag(wb) X^xb) = diag(wa(y) wb(y ^ xa)) X^(xa ^ xb). */
static inline void
lgo_mono_mul(const lgo_group_t *G, const lgo_mono_t *a, const lgo_mono_t *b, lgo_mono_t *o)
{
    lgo_mono_t r;
    memset(&r, 0, sizeof r);
    r.x = a->x ^ b->x;
    r.mu = lgo_cmul(a->mu, b->mu);
    for (uint32_t y = 0; y < G->N; y++)
        r.e[y] = (uint8_t)((a->e[y] + b->e[y ^ a->x]) % G->q);
    *o = r;
}

/** (diag(w) X^x)^-1 = diag(1 / w(y ^ x)) X^x. */
static inline void
lgo_mono_inv(const lgo_group_t *G, const lgo_mono_t *a, lgo_mono_t *o)
{
    lgo_mono_t r;
    memset(&r, 0, sizeof r);
    r.x = a->x;
    r.mu = lgo_cinv(a->mu);
    for (uint32_t y = 0; y < G->N; y++)
        r.e[y] = (uint8_t)((G->q - a->e[y ^ a->x]) % G->q);
    *o = r;
}

/** out = a v; out may be v. */
static inline void
lgo_mono_apply(const lgo_group_t *G, const lgo_mono_t *a, const lgo_cx *v, lgo_cx *out)
{
    lgo_cx t[LGO_MAX_DIM];
    for (uint32_t y = 0; y < G->N; y++)
        t[y] = lgo_cmul(lgo_cmul(a->mu, G->wq[a->e[y]]), v[y ^ a->x]);
    memcpy(out, t, G->N * sizeof *out);
}

static inline lgo_lim_t
lgo_mul(const lgo_group_t *G, const lgo_lim_t *a, const lgo_lim_t *b)
{
    lgo_mono_t ma, mb;
    lgo_lim_t r;
    lgo_to_mono(G, a, &ma);
    lgo_to_mono(G, b, &mb);
    lgo_mono_mul(G, &ma, &mb, &ma);
    LGO_REQUIRE(lgo_from_mono(G, &ma, &r), "a product left C* G");
    return r;
}

static inline lgo_lim_t
lgo_inv(const lgo_group_t *G, const lgo_lim_t *a)
{
    lgo_mono_t ma;
    lgo_lim_t r;
    lgo_to_mono(G, a, &ma);
    lgo_mono_inv(G, &ma, &ma);
    LGO_REQUIRE(lgo_from_mono(G, &ma, &r), "an inverse left C* G");
    return r;
}

/** out = g v; out may be v. */
static inline void
lgo_apply(const lgo_group_t *G, const lgo_lim_t *g, const lgo_cx *v, lgo_cx *out)
{
    lgo_mono_t mg;
    lgo_to_mono(G, g, &mg);
    lgo_mono_apply(G, &mg, v, out);
}

/* --- enumerating D(d) ----------------------------------------------------- */

/*
 * The digits d in odometer order, digit 0 fastest, so dkey = sum_j d_j q^j
 * counts up by one per step. Digits on sets of more than maxar qubits stay 0.
 * f[y] = f_d(y) mod q is kept up to date: in an odometer every digit that
 * moves (q-1 -> 0 included) changes f by +1 mod q on its supersets.
 *
 *     lgo_diter_t it;
 *     lgo_diter_start(&it, maxar);
 *     do { ... it.d, it.f, it.dkey ... } while (lgo_diter_next(G, &it));
 */
typedef struct {
    uint8_t d[LGO_MAX_SETS];
    uint8_t f[LGO_MAX_DIM];
    uint64_t dkey;
    int maxar;
} lgo_diter_t;

/** q times the number of d with digits only on sets of at most maxar qubits, saturated. */
static inline uint64_t
lgo_diag_count(const lgo_group_t *G, int maxar)
{
    uint64_t n = (uint64_t)G->q;
    for (int j = 0; j < G->M; j++)
        if (G->arity[j] <= maxar) n = (n > LGO_ENUM_MAX) ? n : n * (uint64_t)G->q;
    return n;
}

static inline void
lgo_diter_start(lgo_diter_t *it, int maxar)
{
    memset(it, 0, sizeof *it);
    it->maxar = maxar;
}

static inline bool
lgo_diter_next(const lgo_group_t *G, lgo_diter_t *it)
{
    const unsigned q = (unsigned)G->q;
    for (int j = 0; j < G->M; j++) {
        if (G->arity[j] > it->maxar) continue;
        const uint32_t mk = G->mask[j];
        for (uint32_t y = mk; y < G->N; y = (y + 1) | mk)
            it->f[y] = (uint8_t)((it->f[y] + 1u) % q);
        if (it->d[j] + 1u < q) {
            it->d[j]++;
            it->dkey += G->qpow[j];
            return true;
        }
        it->d[j] = 0;
        it->dkey -= (uint64_t)(q - 1u) * G->qpow[j];
    }
    return false;
}

/* --- sets of LIMs --------------------------------------------------------- */

static inline uint64_t
lgo_mix64(uint64_t z)
{
    z += UINT64_C(0x9E3779B97F4A7C15);
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

/* Open addressing from a 64-bit key to a 32-bit value. */
typedef struct {
    uint64_t *key;
    uint32_t *val;
    size_t nslots, used;
} lgo_index_t;

static inline void
lgo_index_init(lgo_index_t *x)
{
    x->nslots = 64;
    x->used = 0;
    x->key = (uint64_t *)malloc(x->nslots * sizeof *x->key);
    x->val = (uint32_t *)malloc(x->nslots * sizeof *x->val);
    LGO_REQUIRE(x->key && x->val, "out of memory");
    for (size_t i = 0; i < x->nslots; i++) x->val[i] = LGO_NONE;
}

static inline void
lgo_index_free(lgo_index_t *x)
{
    free(x->key);
    free(x->val);
    x->key = NULL;
    x->val = NULL;
    x->nslots = x->used = 0;
}

static inline size_t
lgo_index_slot(const lgo_index_t *x, uint64_t key)
{
    size_t i = (size_t)lgo_mix64(key) & (x->nslots - 1);
    while (x->val[i] != LGO_NONE && x->key[i] != key) i = (i + 1) & (x->nslots - 1);
    return i;
}

static inline uint32_t
lgo_index_find(const lgo_index_t *x, uint64_t key)
{
    return x->val[lgo_index_slot(x, key)];
}

static inline void
lgo_index_put(lgo_index_t *x, uint64_t key, uint32_t val)
{
    if (2 * (x->used + 1) > x->nslots) {
        lgo_index_t y;
        y.nslots = 2 * x->nslots;
        y.used = 0;
        y.key = (uint64_t *)malloc(y.nslots * sizeof *y.key);
        y.val = (uint32_t *)malloc(y.nslots * sizeof *y.val);
        LGO_REQUIRE(y.key && y.val, "out of memory");
        for (size_t i = 0; i < y.nslots; i++) y.val[i] = LGO_NONE;
        for (size_t i = 0; i < x->nslots; i++)
            if (x->val[i] != LGO_NONE) {
                const size_t s = lgo_index_slot(&y, x->key[i]);
                y.key[s] = x->key[i];
                y.val[s] = x->val[i];
                y.used++;
            }
        lgo_index_free(x);
        *x = y;
    }
    const size_t s = lgo_index_slot(x, key);
    if (x->val[s] == LGO_NONE) x->used++;
    x->key[s] = key;
    x->val[s] = val;
}

/*
 * A finite set of LIMs on one group: distinct group parts are told apart
 * exactly by their keys, the scalars under one key up to LGO_MTOL.
 */
typedef struct {
    const lgo_group_t *G;
    lgo_lim_t *el;                  /* the elements, in insertion order */
    uint64_t *key;
    uint32_t *next;                 /* the next element with the same key */
    size_t n, cap;
    lgo_index_t idx;                /* key -> first element */
} lgo_set_t;

static inline void
lgo_set_init(lgo_set_t *S, const lgo_group_t *G)
{
    LGO_REQUIRE(G->keyable, "group too large for a set");
    S->G = G;
    S->n = 0;
    S->cap = 16;
    S->el = (lgo_lim_t *)malloc(S->cap * sizeof *S->el);
    S->key = (uint64_t *)malloc(S->cap * sizeof *S->key);
    S->next = (uint32_t *)malloc(S->cap * sizeof *S->next);
    LGO_REQUIRE(S->el && S->key && S->next, "out of memory");
    lgo_index_init(&S->idx);
}

static inline void
lgo_set_free(lgo_set_t *S)
{
    free(S->el);
    free(S->key);
    free(S->next);
    lgo_index_free(&S->idx);
    S->el = NULL;
    S->key = NULL;
    S->next = NULL;
    S->n = S->cap = 0;
}

static inline void
lgo_set_clear(lgo_set_t *S)
{
    const lgo_group_t *G = S->G;
    lgo_set_free(S);
    lgo_set_init(S, G);
}

static inline size_t lgo_set_size(const lgo_set_t *S) { return S->n; }

static inline bool
lgo_set_contains(const lgo_set_t *S, const lgo_lim_t *g)
{
    const uint64_t key = lgo_key(S->G, g);
    for (uint32_t i = lgo_index_find(&S->idx, key); i != LGO_NONE; i = S->next[i])
        if (lgo_ceq(S->el[i].mu, g->mu, LGO_MTOL)) return true;
    return false;
}

/** Adds g; false if it was there already. */
static inline bool
lgo_set_add(lgo_set_t *S, const lgo_lim_t *g_in)
{
    const lgo_lim_t g = *g_in;      /* g_in may point into S->el, which moves */
    const uint64_t key = lgo_key(S->G, &g);
    const uint32_t head = lgo_index_find(&S->idx, key);
    for (uint32_t i = head; i != LGO_NONE; i = S->next[i])
        if (lgo_ceq(S->el[i].mu, g.mu, LGO_MTOL)) return false;
    if (S->n == S->cap) {
        S->cap *= 2;
        S->el = (lgo_lim_t *)realloc(S->el, S->cap * sizeof *S->el);
        S->key = (uint64_t *)realloc(S->key, S->cap * sizeof *S->key);
        S->next = (uint32_t *)realloc(S->next, S->cap * sizeof *S->next);
        LGO_REQUIRE(S->el && S->key && S->next, "out of memory");
    }
    LGO_REQUIRE(S->n < LGO_NONE, "set too large");
    lgo_lim_t *e = &S->el[S->n];
    memset(e, 0, sizeof *e);
    e->x = g.x;
    for (int j = 0; j < S->G->M; j++) e->d[j] = g.d[j];
    e->mu = g.mu;
    S->key[S->n] = key;
    S->next[S->n] = head;
    lgo_index_put(&S->idx, key, (uint32_t)S->n);
    S->n++;
    return true;
}

static inline void
lgo_set_add_all(lgo_set_t *S, const lgo_set_t *T)
{
    for (size_t i = 0; i < T->n; i++) lgo_set_add(S, &T->el[i]);
}

static inline bool
lgo_set_equal(const lgo_set_t *A, const lgo_set_t *B)
{
    if (A->n != B->n) return false;
    for (size_t i = 0; i < A->n; i++)
        if (!lgo_set_contains(B, &A->el[i])) return false;
    return true;
}

static inline bool
lgo_set_intersects(const lgo_set_t *A, const lgo_set_t *B)
{
    for (size_t i = 0; i < A->n; i++)
        if (lgo_set_contains(B, &A->el[i])) return true;
    return false;
}

/** Adds every a b, a in A and b in B, to out (which is neither A nor B). */
static inline void
lgo_set_mul(const lgo_set_t *A, const lgo_set_t *B, lgo_set_t *out)
{
    const lgo_group_t *G = out->G;
    LGO_REQUIRE(A != out && B != out, "lgo_set_mul cannot work in place");
    lgo_mono_t *mb = (lgo_mono_t *)malloc((B->n ? B->n : 1) * sizeof *mb);
    LGO_REQUIRE(mb, "out of memory");
    for (size_t j = 0; j < B->n; j++) lgo_to_mono(G, &B->el[j], &mb[j]);
    for (size_t i = 0; i < A->n; i++) {
        lgo_mono_t ma, p;
        lgo_lim_t g;
        lgo_to_mono(G, &A->el[i], &ma);
        for (size_t j = 0; j < B->n; j++) {
            lgo_mono_mul(G, &ma, &mb[j], &p);
            LGO_REQUIRE(lgo_from_mono(G, &p, &g), "a product left C* G");
            lgo_set_add(out, &g);
        }
    }
    free(mb);
}

/** Adds A S = {A s : s in S} to out. */
static inline void
lgo_coset(const lgo_lim_t *A, const lgo_set_t *S, lgo_set_t *out)
{
    lgo_set_t one;
    lgo_set_init(&one, out->G);
    lgo_set_add(&one, A);
    lgo_set_mul(&one, S, out);
    lgo_set_free(&one);
}

/** The least element under Def. 1.7. */
static inline lgo_lim_t
lgo_set_min(const lgo_set_t *S)
{
    LGO_REQUIRE(S->n > 0, "the minimum of an empty set");
    size_t best = 0;
    for (size_t i = 1; i < S->n; i++)
        if (lgo_cmp(S->G, &S->el[i], &S->el[best]) < 0) best = i;
    return S->el[best];
}

/**
 * Z_C = {z : z C = C} (Lemma 1.5, lem:scalars), found among the z = mu / mu_ref
 * for the scalars mu that C holds on the group part of ref, an element of C.
 * Returns |Z_C|; the z go to zs (room for 4 * LGO_MAX_Q) if not NULL.
 */
static inline int
lgo_set_scalar_group(const lgo_set_t *C, const lgo_lim_t *ref, lgo_cx *zs)
{
    LGO_REQUIRE(lgo_set_contains(C, ref), "the reference is not in the set");
    int nz = 0;
    for (uint32_t i = lgo_index_find(&C->idx, lgo_key(C->G, ref)); i != LGO_NONE; i = C->next[i]) {
        const lgo_cx z = lgo_cdiv(C->el[i].mu, ref->mu);
        bool closed = true;
        for (size_t j = 0; j < C->n && closed; j++) {
            lgo_lim_t g = C->el[j];
            g.mu = lgo_cmul(g.mu, z);
            closed = lgo_set_contains(C, &g);
        }
        if (closed) {
            if (zs) zs[nz] = z;
            nz++;
        }
    }
    return nz;
}

/**
 * The sum over the elements of mix64(key), or, with phase, of
 * mix64(key * P + p), p the digit of the scalar in Phi_G (P = |Phi_G|; P if
 * it is none). Independent of the order, so the fixtures can carry it for
 * sets too large to list.
 */
static inline uint64_t
lgo_set_digest(const lgo_set_t *S, bool phase)
{
    const int P = lgo_phi_order(S->G);
    uint64_t h = 0;
    for (size_t i = 0; i < S->n; i++) {
        uint64_t z = S->key[i];
        if (phase) {
            const int p = lgo_root_index(S->el[i].mu, P);
            z = z * (uint64_t)P + (uint64_t)(p < 0 ? P : p);
        }
        h += lgo_mix64(z);
    }
    return h;
}

/* --- dense vectors -------------------------------------------------------- */

static inline double
lgo_vnorm(const lgo_cx *v, uint32_t N)
{
    double s = 0;
    for (uint32_t y = 0; y < N; y++) s += lgo_cnorm2(v[y]);
    return sqrt(s);
}

/** The index of the largest |v[y]|, the first on ties. */
static inline uint32_t
lgo_vpivot(const lgo_cx *v, uint32_t N)
{
    uint32_t p = 0;
    for (uint32_t y = 1; y < N; y++)
        if (lgo_cnorm2(v[y]) > lgo_cnorm2(v[p])) p = y;
    return p;
}

/** |a - b| <= tol. */
static inline bool
lgo_vequal(const lgo_cx *a, const lgo_cx *b, uint32_t N, double tol)
{
    double s = 0;
    for (uint32_t y = 0; y < N; y++) s += lgo_cnorm2(lgo_csub(a[y], b[y]));
    return sqrt(s) <= tol;
}

/**
 * u = lambda v with |u - lambda v| <= tol? lambda is read at the pivot piv of
 * v (lgo_vpivot), so v must be nonzero there.
 */
static inline bool
lgo_vpropto(const lgo_cx *u, const lgo_cx *v, uint32_t N, uint32_t piv, double tol, lgo_cx *lambda)
{
    if (lgo_cnorm2(v[piv]) == 0) return false;
    const lgo_cx lam = lgo_cdiv(u[piv], v[piv]);
    double r2 = 0;
    for (uint32_t y = 0; y < N; y++) {
        r2 += lgo_cnorm2(lgo_csub(u[y], lgo_cmul(lam, v[y])));
        if (r2 > tol * tol) return false;
    }
    *lambda = lam;
    return true;
}

/**
 * For the element (x, f) of G modulo phase: g a = lambda b, lambda != 0, up to
 * tol? (b nonzero with pivot piv.)
 */
static inline bool
lgo_gprop(const lgo_group_t *G, uint32_t x, const uint8_t *f, const lgo_cx *a,
          const lgo_cx *b, uint32_t piv, double tol, lgo_cx *lambda)
{
    const lgo_cx gp = lgo_cmul(G->wq[f[piv]], a[piv ^ x]);
    if (lgo_cnorm2(gp) == 0) return false;
    const lgo_cx lam = lgo_cdiv(gp, b[piv]);
    double r2 = 0;
    for (uint32_t y = 0; y < G->N; y++) {
        const lgo_cx ga = lgo_cmul(G->wq[f[y]], a[y ^ x]);
        r2 += lgo_cnorm2(lgo_csub(ga, lgo_cmul(lam, b[y])));
        if (r2 > tol * tol) return false;
    }
    *lambda = lam;
    return true;
}

/** |+>^(x)r (x) w for w on m qubits, unnormalised: r new top qubits. */
static inline void
lgo_lift(const lgo_cx *w, int m, int r, lgo_cx *out)
{
    LGO_REQUIRE(m >= 0 && r >= 0 && m + r <= LGO_MAX_QUBITS, "lift of %d by %d", m, r);
    const uint32_t Nw = 1u << m;
    for (uint32_t y = (Nw << r); y-- > 0; ) out[y] = w[y & (Nw - 1)];
}

/** |0>(x)w0 + |1>(x)L1 w1 for children on Gc's qubits; out has 2 Nc entries. */
static inline void
lgo_node_vec(const lgo_group_t *Gc, const lgo_cx *w0, const lgo_cx *w1, const lgo_lim_t *L1, lgo_cx *out)
{
    lgo_cx t[LGO_MAX_DIM];
    lgo_apply(Gc, L1, w1, t);
    memcpy(out, w0, Gc->N * sizeof *out);
    memcpy(out + Gc->N, t, Gc->N * sizeof *out);
}

/* --- stabilisers ---------------------------------------------------------- */

/**
 * Adds Stab(v) of Def. 1.1 (def:limstab) to S: every mu g with g in G modulo
 * phase and mu g v = v, found by testing g v for proportionality. If
 * g v = lambda v the stabiliser is (1 / lambda) g.
 */
static inline void
lgo_stab(const lgo_group_t *G, const lgo_cx *v, lgo_set_t *S)
{
    LGO_REQUIRE(G->enumerable && S->G == G, "lgo_stab: group too large or set on another group");
    const double nv = lgo_vnorm(v, G->N);
    LGO_REQUIRE(nv > 0, "lgo_stab of the zero vector");
    const uint32_t piv = lgo_vpivot(v, G->N);
    for (uint32_t x = 0; x < lgo_num_x(G); x++) {
        lgo_diter_t it;
        lgo_diter_start(&it, LGO_MAX_QUBITS);
        do {
            lgo_cx lam;
            if (lgo_gprop(G, x, it.f, v, v, piv, LGO_RTOL * nv, &lam)) {
                const lgo_lim_t g = lgo_lim_make(G, x, it.d, lgo_cinv(lam));
                lgo_set_add(S, &g);
            }
        } while (lgo_diter_next(G, &it));
    }
}

/**
 * Adds the paper's stabiliser (p.4), S restricted to <G>: scalar 1, or, with
 * X and q >= 2, a scalar in <w_q>. Only for the issue-1 counterexamples.
 */
static inline void
lgo_stab_paper(const lgo_set_t *S, lgo_set_t *out)
{
    const lgo_group_t *G = S->G;
    for (size_t i = 0; i < S->n; i++) {
        const lgo_cx mu = S->el[i].mu;
        const bool ok = (G->X && G->q >= 2) ? lgo_root_index(mu, G->q) >= 0
                                            : lgo_ceq(mu, lgo_c(1.0, 0.0), LGO_MTOL);
        if (ok) lgo_set_add(out, &S->el[i]);
    }
}

/**
 * Def. 9.8 (def:tbits) from S = Stab(v): bits[i] = [no element of L(v) but I
 * has all its digits on sets of at most k+1-i qubits], i = 0..k+1.
 */
static inline void
lgo_tbits(const lgo_set_t *S, bool *bits)
{
    const lgo_group_t *G = S->G;
    int least = 1 << 30;            /* no nontrivial element: infinite arity */
    for (size_t i = 0; i < S->n; i++) {
        if (S->el[i].x != 0) continue;
        int ar = 0;
        for (int j = 0; j < G->M; j++)
            if (S->el[i].d[j] && G->arity[j] > ar) ar = G->arity[j];
        if (ar > 0 && ar < least) least = ar;
    }
    for (int i = 0; i <= G->k + 1; i++) bits[i] = least > G->k + 1 - i;
}

/* --- orbits ---------------------------------------------------------------- */

/** A LIM h with h a = b (to *h if not NULL), or false if a and b are not equivalent. */
static inline bool
lgo_equiv(const lgo_group_t *G, const lgo_cx *a, const lgo_cx *b, lgo_lim_t *h)
{
    LGO_REQUIRE(G->enumerable, "lgo_equiv: group too large");
    const double na = lgo_vnorm(a, G->N), nb = lgo_vnorm(b, G->N);
    if (na == 0 || nb == 0) return false;
    const uint32_t piv = lgo_vpivot(b, G->N);
    for (uint32_t x = 0; x < lgo_num_x(G); x++) {
        lgo_diter_t it;
        lgo_diter_start(&it, LGO_MAX_QUBITS);
        do {
            lgo_cx lam;
            if (lgo_gprop(G, x, it.f, a, b, piv, LGO_RTOL * na, &lam)) {
                if (h) *h = lgo_lim_make(G, x, it.d, lgo_cinv(lam));
                return true;
            }
        } while (lgo_diter_next(G, &it));
    }
    return false;
}

/**
 * Is s, on G's m >= 1 qubits, skippable: equivalent to |+>(x)w for some w?
 * By the definition: some h in G modulo phase gives h s two equal halves.
 */
static inline bool
lgo_skippable_brute(const lgo_group_t *G, const lgo_cx *s)
{
    LGO_REQUIRE(G->m >= 1 && G->enumerable, "lgo_skippable_brute: no level, or group too large");
    const double tol = LGO_RTOL * lgo_vnorm(s, G->N);
    const uint32_t half = G->N / 2;
    if (tol == 0) return false;
    for (uint32_t x = 0; x < lgo_num_x(G); x++) {
        lgo_diter_t it;
        lgo_diter_start(&it, LGO_MAX_QUBITS);
        do {
            bool equal = true;
            for (uint32_t y = 0; y < half && equal; y++) {
                const lgo_cx lo = lgo_cmul(G->wq[it.f[y]], s[y ^ x]);
                const lgo_cx hi = lgo_cmul(G->wq[it.f[y + half]], s[(y + half) ^ x]);
                equal = lgo_cabs(lgo_csub(lo, hi)) <= tol;
            }
            if (equal) return true;
        } while (lgo_diter_next(G, &it));
    }
    return false;
}

/**
 * The same by Lemma 3.1 (lem:orbit): s is skippable iff s_0 != 0 and
 * s_1 = gt s_0 for some gt = w_q^c D(d) in D_{k-1} on the m-1 lower qubits.
 * Enumerates only D_{k-1}, so it also works where G is too large.
 */
static inline bool
lgo_skippable(const lgo_group_t *G, const lgo_cx *s)
{
    LGO_REQUIRE(G->m >= 1, "lgo_skippable: no level to skip");
    lgo_group_t Gc;
    lgo_group_init(&Gc, G->m - 1, G->k, G->q, G->X);
    LGO_REQUIRE(lgo_diag_count(&Gc, G->k) <= LGO_ENUM_MAX, "lgo_skippable: D_{k-1} too large");
    const uint32_t half = Gc.N;
    const double tol = LGO_RTOL * lgo_vnorm(s, G->N);
    if (lgo_vnorm(s, half) <= tol) return false;
    for (int c = 0; c < G->q; c++) {
        lgo_diter_t it;
        lgo_diter_start(&it, G->k);
        do {
            bool equal = true;
            for (uint32_t y = 0; y < half && equal; y++) {
                const lgo_cx g = G->wq[(c + it.f[y]) % G->q];
                equal = lgo_cabs(lgo_csub(s[half + y], lgo_cmul(g, s[y]))) <= tol;
            }
            if (equal) return true;
        } while (lgo_diter_next(&Gc, &it));
    }
    return false;
}

/* --- R4 classes ----------------------------------------------------------- */

/**
 * Adds the diagonal LIMs w_q^c D(d), c in Z_q, with every digit on a set of
 * at most maxar qubits. The note's D_j is lgo_diag_upto(G, j+1, .); the free
 * factor of R4, D_{k-1}, is lgo_free_factor.
 */
static inline void
lgo_diag_upto(const lgo_group_t *G, int maxar, lgo_set_t *out)
{
    LGO_REQUIRE(lgo_diag_count(G, maxar) <= LGO_ENUM_MAX, "lgo_diag_upto: too many elements");
    for (int c = 0; c < G->q; c++) {
        lgo_diter_t it;
        lgo_diter_start(&it, maxar);
        do {
            const lgo_lim_t g = lgo_lim_make(G, 0, it.d, G->wq[c]);
            lgo_set_add(out, &g);
        } while (lgo_diter_next(G, &it));
    }
}

static inline void lgo_free_factor(const lgo_group_t *G, lgo_set_t *out) { lgo_diag_upto(G, G->k, out); }

/*
 * Distinct vectors, told apart by their entries rounded to 1e-8, as
 * glimdd_ref.py's np.unique does. Two vectors that round apart although they
 * are equal only cost a repeat.
 */
typedef struct {
    lgo_cx *v;
    size_t n, cap, dim;
    lgo_index_t idx;
    uint32_t *next;
} lgo_vset_t;

static inline uint64_t
lgo_vround_hash(const lgo_cx *v, size_t dim)
{
    uint64_t h = 0;
    for (size_t y = 0; y < dim; y++) {
        h = lgo_mix64(h ^ (uint64_t)llround(v[y].re * 1e8));
        h = lgo_mix64(h ^ (uint64_t)llround(v[y].im * 1e8));
    }
    return h;
}

static inline bool
lgo_vround_eq(const lgo_cx *a, const lgo_cx *b, size_t dim)
{
    for (size_t y = 0; y < dim; y++)
        if (llround(a[y].re * 1e8) != llround(b[y].re * 1e8)
            || llround(a[y].im * 1e8) != llround(b[y].im * 1e8)) return false;
    return true;
}

static inline void
lgo_vset_add(lgo_vset_t *V, const lgo_cx *v)
{
    const uint64_t h = lgo_vround_hash(v, V->dim);
    const uint32_t head = lgo_index_find(&V->idx, h);
    for (uint32_t i = head; i != LGO_NONE; i = V->next[i])
        if (lgo_vround_eq(V->v + i * V->dim, v, V->dim)) return;
    if (V->n == V->cap) {
        V->cap = V->cap ? 2 * V->cap : 64;
        V->v = (lgo_cx *)realloc(V->v, V->cap * V->dim * sizeof *V->v);
        V->next = (uint32_t *)realloc(V->next, V->cap * sizeof *V->next);
        LGO_REQUIRE(V->v && V->next, "out of memory");
    }
    memcpy(V->v + V->n * V->dim, v, V->dim * sizeof *v);
    V->next[V->n] = head;
    lgo_index_put(&V->idx, h, (uint32_t)V->n);
    V->n++;
}

/**
 * Adds the R4 class Cl(w0, L1, w1) of Section 1 to out, by brute force: every
 * L' = mu' g' with |0>w0 + |1>L' w1 equivalent to v := |0>w0 + |1>L1 w1.
 * Gc acts on the m children's qubits. For every h in the node group G_{m+1}
 * modulo phase whose h v has low cofactor kappa w0, kappa != 0, the target
 * T = (high cofactor) / kappa is collected; then every mu' g' with
 * mu' g' w1 = T is a member, and every member arises so. untwisted_only keeps
 * the h without an X on the top qubit: the untwisted class of Prop. 1.3.
 * Needs no hypothesis on w0 and w1.
 */
static inline void
lgo_class_brute(const lgo_group_t *Gc, const lgo_cx *w0, const lgo_cx *w1,
                const lgo_lim_t *L1, bool untwisted_only, lgo_set_t *out)
{
    lgo_group_t Gn;
    LGO_REQUIRE(Gc->m < LGO_MAX_QUBITS, "lgo_class_brute: no room for the node qubit");
    lgo_group_init(&Gn, Gc->m + 1, Gc->k, Gc->q, Gc->X);
    LGO_REQUIRE(Gn.enumerable && Gc->enumerable && out->G == Gc, "lgo_class_brute: group too large");
    const uint32_t Nc = Gc->N, top = Gc->N;
    const double n0 = lgo_vnorm(w0, Nc), n1 = lgo_vnorm(w1, Nc);
    LGO_REQUIRE(n0 > 0 && n1 > 0, "lgo_class_brute: a zero child");
    lgo_cx v[LGO_MAX_DIM], hv[LGO_MAX_DIM], T[LGO_MAX_DIM];
    lgo_node_vec(Gc, w0, w1, L1, v);
    const uint32_t piv0 = lgo_vpivot(w0, Nc);

    lgo_vset_t targets;
    memset(&targets, 0, sizeof targets);
    targets.dim = Nc;
    lgo_index_init(&targets.idx);
    for (uint32_t x = 0; x < lgo_num_x(&Gn); x++) {
        if (untwisted_only && (x & top)) continue;
        lgo_diter_t it;
        lgo_diter_start(&it, LGO_MAX_QUBITS);
        do {
            for (uint32_t y = 0; y < Gn.N; y++) hv[y] = lgo_cmul(Gn.wq[it.f[y]], v[y ^ x]);
            lgo_cx kappa;
            if (!lgo_vpropto(hv, w0, Nc, piv0, LGO_RTOL * lgo_vnorm(hv, Nc), &kappa)) continue;
            if (lgo_cabs(kappa) <= 1e-12) continue;
            for (uint32_t y = 0; y < Nc; y++) T[y] = lgo_cdiv(hv[Nc + y], kappa);
            lgo_vset_add(&targets, T);
        } while (lgo_diter_next(&Gn, &it));
    }

    /* g' w1 for every g' in Gc modulo phase. */
    const size_t nx = lgo_num_x(Gc);
    const size_t norb = (size_t)Gc->size;
    lgo_cx *orb = (lgo_cx *)malloc(norb * Nc * sizeof *orb);
    LGO_REQUIRE(orb, "out of memory");
    for (uint32_t x = 0; x < nx; x++) {
        lgo_diter_t it;
        lgo_diter_start(&it, LGO_MAX_QUBITS);
        do {
            lgo_cx *o = orb + ((size_t)x * Gc->nD + it.dkey) * Nc;
            for (uint32_t y = 0; y < Nc; y++) o[y] = lgo_cmul(Gc->wq[it.f[y]], w1[y ^ x]);
        } while (lgo_diter_next(Gc, &it));
    }
    for (size_t t = 0; t < targets.n; t++) {
        const lgo_cx *tv = targets.v + t * Nc;
        const uint32_t pt = lgo_vpivot(tv, Nc);
        for (size_t key = 0; key < norb; key++) {
            lgo_cx lam;
            /* g' w1 = lam T, so the member is (1 / lam) g'. */
            if (!lgo_vpropto(orb + key * Nc, tv, Nc, pt, LGO_RTOL * n1, &lam)) continue;
            if (lgo_cnorm2(lam) == 0) continue;
            const lgo_lim_t g = lgo_from_key(Gc, (uint64_t)key, lgo_cinv(lam));
            lgo_set_add(out, &g);
        }
    }
    free(orb);
    free(targets.v);
    free(targets.next);
    lgo_index_free(&targets.idx);
}

/**
 * Adds Prop. 1.3 (prop:class): D_{k-1} S0 L1 S1, and with twisted (X in G and
 * w0 = w1) also D_{k-1} S0 L1^-1 S1. S0, S1 are the children's stabilisers,
 * all on Gc. With the paper's stabilisers (lgo_stab_paper) this is the
 * printed Proposition 14.
 */
static inline void
lgo_class_formula(const lgo_group_t *Gc, const lgo_set_t *S0, const lgo_set_t *S1,
                  const lgo_lim_t *L1, bool twisted, lgo_set_t *out)
{
    lgo_set_t F, FS0, A;
    lgo_set_init(&F, Gc);
    lgo_set_init(&FS0, Gc);
    lgo_free_factor(Gc, &F);
    lgo_set_mul(&F, S0, &FS0);
    for (int t = 0; t < (twisted ? 2 : 1); t++) {
        const lgo_lim_t L = t ? lgo_inv(Gc, L1) : *L1;
        lgo_set_t one;
        lgo_set_init(&one, Gc);
        lgo_set_add(&one, &L);
        lgo_set_init(&A, Gc);
        lgo_set_mul(&FS0, &one, &A);
        lgo_set_mul(&A, S1, out);
        lgo_set_free(&A);
        lgo_set_free(&one);
    }
    lgo_set_free(&FS0);
    lgo_set_free(&F);
}

/* --- per-level counts ----------------------------------------------------- */

/**
 * Prop. 11.1 (prop:counts) for the state s on n qubits and the group family
 * (k, q, X): quasi[i] is the number of G-orbits of the nonzero residuals at
 * level i (the s_y = (<y| (x) I) s for the i-bit prefixes y), the width of the
 * quasi-reduced diagram; stored[i] the number of those orbits that are not
 * skippable, the nodes at level i of the fully reduced diagram; i = 0..n-1.
 * Skippability by lgo_skippable (Lemma 3.1).
 */
static inline void
lgo_level_counts(int n, int k, int q, bool X, const lgo_cx *s, int *quasi, int *stored)
{
    LGO_REQUIRE(n >= 1 && n <= LGO_MAX_QUBITS, "lgo_level_counts on %d qubits", n);
    for (int i = 0; i < n; i++) {
        lgo_group_t G;
        lgo_group_init(&G, n - i, k, q, X);
        const uint32_t Nr = 1u << (n - i);
        const lgo_cx *reps[LGO_MAX_DIM];
        int nr = 0;
        for (uint32_t y = 0; y < (1u << i); y++) {
            const lgo_cx *r = s + (size_t)y * Nr;
            if (lgo_vnorm(r, Nr) <= 1e-12) continue;
            bool seen = false;
            for (int t = 0; t < nr && !seen; t++) seen = lgo_equiv(&G, reps[t], r, NULL);
            if (!seen) reps[nr++] = r;
        }
        quasi[i] = nr;
        stored[i] = 0;
        for (int t = 0; t < nr; t++) stored[i] += !lgo_skippable(&G, reps[t]);
    }
}

/* --- the paper's group ---------------------------------------------------- */

/**
 * |<G>|, the order of the matrix group generated by the gates
 * (C^{|a|-1}R_q)_a and, with X, the X_j: closure from I under right
 * multiplication by the generators. Its elements have scalars in <w_q>,
 * snapped to the nearest root at every step. Standard forms predict q^M
 * without X, q^(M+1) 2^m with X and q >= 2, 2^m with X and q = 1.
 */
static inline uint64_t
lgo_paper_group_order(const lgo_group_t *G)
{
    lgo_mono_t gen[LGO_MAX_SETS + LGO_MAX_QUBITS];
    int ng = 0;
    for (int j = 0; j < G->M; j++) {
        lgo_lim_t g = lgo_lim_identity();
        g.d[j] = 1 % G->q;
        lgo_to_mono(G, &g, &gen[ng++]);
    }
    for (int i = 0; G->X && i < G->m; i++) {
        lgo_lim_t g = lgo_lim_identity();
        g.x = lgo_qubit_bit(G->m, i);
        lgo_to_mono(G, &g, &gen[ng++]);
    }
    lgo_set_t S;
    lgo_set_init(&S, G);
    const lgo_lim_t id = lgo_lim_identity();
    lgo_set_add(&S, &id);
    for (size_t i = 0; i < S.n; i++) {
        LGO_REQUIRE(S.n <= LGO_ENUM_MAX, "lgo_paper_group_order: group too large");
        lgo_mono_t a;
        lgo_to_mono(G, &S.el[i], &a);
        for (int t = 0; t < ng; t++) {
            lgo_mono_t p;
            lgo_lim_t g;
            lgo_mono_mul(G, &a, &gen[t], &p);
            LGO_REQUIRE(lgo_from_mono(G, &p, &g), "a product of generators left C* G");
            const int c = lgo_root_index(g.mu, G->q);
            LGO_REQUIRE(c >= 0, "a scalar of <G> outside <w_q>");
            g.mu = G->wq[c];
            lgo_set_add(&S, &g);
        }
    }
    const uint64_t order = S.n;
    lgo_set_free(&S);
    return order;
}

#endif
