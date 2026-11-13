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
 * Oracles of milestone M3 beyond limdd_gen_oracle.h, whose code M3 leaves as it is (design_m3.md 0.1,
 * 8.1): dense gates for the states of the corpus (7.3), the node counts of a plain OBDD, and walks of
 * an EVBDD for the differential at q = 1. Test code only, independent of the library's canonical form:
 * what they compute comes from the definitions, on dense vectors and on the BDD's own words.
 *
 * Step T0 made this header; the steps whose parts need an oracle add it here. As of step T7 it holds
 * the corpus of design 7.3, and the per-level counts of the plain OBDD and of the EVBDD:
 *
 * - EXACT VALUES. lgq8_t is an element of Q(zeta_8), (c0 + c1 w + c2 w^2 + c3 w^3) / 2^e with w = w_8 =
 *   exp(i pi / 4) and integers c: a value of the corpus that lies in Q(zeta_8), which Q-Sylvan's exact
 *   weights (qisq2) hold, is kept so, and converted to a double (lgq8_cx) for the oracle and to the
 *   rationals of qisq2_lookup (lgq8_qisq2) for the library. The arithmetic is exact while the integers
 *   fit their words, which the corpus's few qubits and gates keep them far below.
 * - THE CORPUS (lgc_corpus): the families the model's grid draws on that exist without the gates of
 *   milestone M5, on n >= 2 qubits, in the qubit order of limdd_gen_oracle.h (the top qubit is the high
 *   bit of a basis index): the basis state |0..0>, |+..+>, GHZ, W, hypergraph states, two for each of
 *   p = 2, 3, 4 and 8, biased ones at r = 2 (p = 2 and 4), CSS cosets (two), Clifford and Clifford+T
 *   states from random circuits of dense gates (three each, H unnormalised), D(d)|+> at (k, q) = (2, 8)
 *   (two), products (two), lifts |+> (x) w (two), h times a lift for a diagonal h of G(1, 4) (two), the
 *   chirp w_N^(y^2) with N = 2^n, and sparse (two) and dense (one) states on the alphabet AL6. A state
 *   whose amplitudes leave Q(zeta_8) (p = 3, and the chirp past 3 qubits, where N does not divide 8) is
 *   marked inexact and carries its doubles alone: a session on floats takes every state, one on exact
 *   weights the exact ones.
 * - THE ALPHABETS of design 7.3 for the exhaustive rows (CA7): AL12 at n = 1, AL6 at n = 2, {0, 1, -1}
 *   at n = 3, {0, 1} at n = 4, and at q = 3, {0, 1, w_3, w_3^2, 2, i} and {0, 1, w_3}.
 * - COUNTS OF OTHER DIAGRAMS (lgw_counts, step T7): stored(i) and quasi(i) of the note's sec:counts on a
 *   diagram read through a callback, from the definitions; the plain OBDD of a Sylvan BDD, a word with its
 *   complement bit being one function (TH6, cor:bool), and the EVBDD (DI1, cor:known (b)) in a file that
 *   includes sylvan_evbdd_int.h.
 */

#ifndef LIMDD_GEN_ORACLE_M3_H
#define LIMDD_GEN_ORACLE_M3_H

#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include <sylvan.h>

#include "limdd_gen_oracle.h"

/* --- Exact values of Q(zeta_8) ----------------------------------------------------------------- */

/** (c[0] + c[1] w + c[2] w^2 + c[3] w^3) / 2^e, w = w_8; e as small as the c allow, so 0 has e = 0. */
typedef struct {
    int64_t c[4];
    int32_t e;
} lgq8_t;

/* While every c is even and e > 0, halve. */
static inline lgq8_t
lgq8_norm(lgq8_t a)
{
    if (a.c[0] == 0 && a.c[1] == 0 && a.c[2] == 0 && a.c[3] == 0) {
        a.e = 0;
        return a;
    }
    while (a.e > 0 && ((a.c[0] | a.c[1] | a.c[2] | a.c[3]) & 1) == 0) {
        for (int i = 0; i < 4; i++) a.c[i] /= 2;
        a.e--;
    }
    return a;
}

/** The integer v. */
static inline lgq8_t
lgq8_int(int64_t v)
{
    lgq8_t a = { { v, 0, 0, 0 }, 0 };
    return a;
}

/** w^j, j taken mod 8: w^4 = -1. */
static inline lgq8_t
lgq8_w(long j)
{
    const long r = ((j % 8) + 8) % 8;
    lgq8_t a = { { 0, 0, 0, 0 }, 0 };
    a.c[r % 4] = r < 4 ? 1 : -1;
    return a;
}

/** v / 2^e for an integer v. */
static inline lgq8_t
lgq8_frac(int64_t v, int32_t e)
{
    lgq8_t a = { { v, 0, 0, 0 }, e };
    return lgq8_norm(a);
}

static inline bool
lgq8_is_zero(lgq8_t a)
{
    return a.c[0] == 0 && a.c[1] == 0 && a.c[2] == 0 && a.c[3] == 0;
}

static inline lgq8_t
lgq8_add(lgq8_t a, lgq8_t b)
{
    while (a.e < b.e) {
        for (int i = 0; i < 4; i++) a.c[i] *= 2;
        a.e++;
    }
    while (b.e < a.e) {
        for (int i = 0; i < 4; i++) b.c[i] *= 2;
        b.e++;
    }
    for (int i = 0; i < 4; i++) a.c[i] += b.c[i];
    return lgq8_norm(a);
}

static inline lgq8_t
lgq8_neg(lgq8_t a)
{
    for (int i = 0; i < 4; i++) a.c[i] = -a.c[i];
    return a;
}

static inline lgq8_t
lgq8_mul(lgq8_t a, lgq8_t b)
{
    lgq8_t r = { { 0, 0, 0, 0 }, a.e + b.e };
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            const int64_t p = a.c[i] * b.c[j];
            if (i + j < 4) r.c[i + j] += p;
            else r.c[i + j - 4] -= p;
        }
    }
    return lgq8_norm(r);
}

/** The value as a double: re = c0 + (c1 - c3) / sqrt2, im = c2 + (c1 + c3) / sqrt2, over 2^e. */
static inline lgo_cx
lgq8_cx(lgq8_t a)
{
    const double h = sqrt(0.5), s = ldexp(1.0, -a.e);
    return lgo_c(((double)a.c[0] + (double)(a.c[1] - a.c[3]) * h) * s, ((double)a.c[2] + (double)(a.c[1] + a.c[3]) * h) * s);
}

/**
 * The value as qisq2_lookup takes it, (a + b sqrt2) + i (c + d sqrt2) with the rationals num[i] / den[i]:
 * a = c0 / 2^e, b = (c1 - c3) / 2^(e+1), c = c2 / 2^e, d = (c1 + c3) / 2^(e+1).
 */
static inline void
lgq8_qisq2(lgq8_t a, long num[4], unsigned long den[4])
{
    const unsigned long d0 = 1ul << a.e, d1 = 1ul << (a.e + 1);
    num[0] = (long)a.c[0];
    den[0] = d0;
    num[1] = (long)(a.c[1] - a.c[3]);
    den[1] = d1;
    num[2] = (long)a.c[2];
    den[2] = d0;
    num[3] = (long)(a.c[1] + a.c[3]);
    den[3] = d1;
}

/* --- The alphabets of design 7.3 ---------------------------------------------------------------- */

/** One letter: exact, or (q = 3) a double only. */
typedef struct {
    bool exact;
    lgq8_t x;
    lgo_cx z;
} lgc_letter_t;

static inline lgc_letter_t
lgc_exact(lgq8_t x)
{
    lgc_letter_t l = { true, x, lgq8_cx(x) };
    return l;
}

static inline lgc_letter_t
lgc_float(lgo_cx z)
{
    lgc_letter_t l = { false, lgq8_int(0), z };
    return l;
}

/** The alphabets, by name: AL12, AL6, {0, 1, -1}, {0, 1}, and the two of q = 3. */
enum { LGC_AL12, LGC_AL6, LGC_AL3, LGC_AL2, LGC_AL_Q3A, LGC_AL_Q3B, LGC_NALPHA };

/** Writes the letters of the alphabet `which`, 0 first, to out (room for 12) and returns how many. */
static inline int
lgc_alphabet(int which, lgc_letter_t *out)
{
    const lgq8_t sqrt2 = lgq8_add(lgq8_w(1), lgq8_neg(lgq8_w(3)));    /* w - w^3 */
    const lgq8_t one_i = lgq8_add(lgq8_int(1), lgq8_w(2));
    const lgq8_t three_m4i = lgq8_add(lgq8_int(3), lgq8_mul(lgq8_int(-4), lgq8_w(2)));
    int n = 0;
    out[n++] = lgc_exact(lgq8_int(0));
    out[n++] = lgc_exact(lgq8_int(1));
    switch (which) {
    case LGC_AL12:
        out[n++] = lgc_exact(lgq8_int(-1));
        out[n++] = lgc_exact(lgq8_w(2));
        out[n++] = lgc_exact(lgq8_w(6));
        out[n++] = lgc_exact(lgq8_w(1));
        out[n++] = lgc_exact(lgq8_w(3));
        out[n++] = lgc_exact(lgq8_int(2));
        out[n++] = lgc_exact(lgq8_frac(1, 1));
        out[n++] = lgc_exact(one_i);
        out[n++] = lgc_exact(sqrt2);
        out[n++] = lgc_exact(three_m4i);
        break;
    case LGC_AL6:
        out[n++] = lgc_exact(lgq8_int(-1));
        out[n++] = lgc_exact(lgq8_w(2));
        out[n++] = lgc_exact(lgq8_w(1));
        out[n++] = lgc_exact(lgq8_int(2));
        break;
    case LGC_AL3:
        out[n++] = lgc_exact(lgq8_int(-1));
        break;
    case LGC_AL2:
        break;
    case LGC_AL_Q3A:
        out[n++] = lgc_float(lgo_omega(3, 1));
        out[n++] = lgc_float(lgo_omega(3, 2));
        out[n++] = lgc_exact(lgq8_int(2));
        out[n++] = lgc_exact(lgq8_w(2));
        break;
    default:
        out[n++] = lgc_float(lgo_omega(3, 1));
        break;
    }
    return n;
}

/* --- The corpus of design 7.3 -------------------------------------------------------------------- */

#define LGC_MAX_STATES 40

/** One state of the corpus on n qubits, in the oracle's order: exact amplitudes if `exact`, doubles always. */
typedef struct {
    const char *family;
    bool exact;
    lgq8_t a[LGO_MAX_DIM];
    lgo_cx z[LGO_MAX_DIM];
} lgc_state_t;

static inline uint64_t
lgc_rng(uint64_t *s)
{
    uint64_t z = (*s += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

static inline uint64_t
lgc_below(uint64_t *s, uint64_t n)
{
    return lgc_rng(s) % n;
}

/* The bit of qubit i in a basis index on n qubits, the top qubit the high bit. */
static inline uint32_t
lgc_bit(uint32_t n, uint32_t i)
{
    return 1u << (n - 1 - i);
}

/* A new exact state of the family, every amplitude 0. */
static inline lgc_state_t *
lgc_new(lgc_state_t *out, size_t *count, const char *family)
{
    LGO_REQUIRE(*count < LGC_MAX_STATES, "lgc_corpus: more than %d states", LGC_MAX_STATES);
    lgc_state_t *s = &out[(*count)++];
    memset(s, 0, sizeof(*s));
    s->family = family;
    s->exact = true;
    return s;
}

/*
 * A random phase polynomial on n qubits over Z_p: each nonempty set of at most `arity` qubits a hyperedge
 * with probability 1/3 and a random multiplicity in [1, p), or (`all`) every such set with a random digit
 * in [0, p), as D(d) for random d. f(y) is the sum of the multiplicities of the hyperedges inside y.
 */
static inline void
lgc_phases(uint32_t n, uint32_t p, uint32_t arity, bool all, uint64_t *rng, uint32_t *f)
{
    const uint32_t N = 1u << n;
    memset(f, 0, N * sizeof(uint32_t));
    for (uint32_t e = 1; e < N; e++) {
        if ((uint32_t)__builtin_popcount(e) > arity) continue;
        uint32_t m;
        if (all) {
            m = (uint32_t)lgc_below(rng, p);
        } else {
            if (lgc_below(rng, 3) != 0) continue;
            m = 1 + (uint32_t)lgc_below(rng, p - 1);
        }
        for (uint32_t y = 0; y < N; y++)
            if ((y & e) == e) f[y] = (f[y] + m) % p;
    }
}

/* scale w_p^f into amplitude y: exact for p dividing 8, else a double, which makes the state inexact. */
static inline void
lgc_set_phase(lgc_state_t *s, uint32_t y, uint32_t p, uint32_t f, lgq8_t scale)
{
    if (8 % p == 0) {
        s->a[y] = lgq8_mul(scale, lgq8_w((long)(f * (8 / p))));
    } else {
        s->exact = false;
        s->z[y] = lgo_cmul(lgq8_cx(scale), lgo_omega((long)p, (long)f));
    }
}

/* A random nonzero letter of AL6. */
static inline lgq8_t
lgc_al6(uint64_t *rng)
{
    lgc_letter_t L[12];
    const int n = lgc_alphabet(LGC_AL6, L);
    return L[1 + lgc_below(rng, (uint64_t)n - 1)].x;
}

/* A random nonzero vector on n qubits over AL6: each amplitude nonzero with probability 1 / sparse. */
static inline void
lgc_random(uint32_t n, uint64_t *rng, uint32_t sparse, lgq8_t *a)
{
    const uint32_t N = 1u << n;
    bool any = false;
    for (uint32_t y = 0; y < N; y++) {
        a[y] = lgc_below(rng, sparse) == 0 ? lgc_al6(rng) : lgq8_int(0);
        any = any || !lgq8_is_zero(a[y]);
    }
    if (!any) a[lgc_below(rng, N)] = lgq8_int(1);
}

/* Dense gates on exact amplitudes: H unnormalised, a phase w^j where qubit i is 1 (S at j = 2, T at j = 1), CZ, CX. */
static inline void
lgc_gate_h(lgq8_t *a, uint32_t n, uint32_t i)
{
    const uint32_t b = lgc_bit(n, i);
    for (uint32_t y = 0; y < (1u << n); y++) {
        if ((y & b) != 0) continue;
        const lgq8_t u = a[y], v = a[y | b];
        a[y] = lgq8_add(u, v);
        a[y | b] = lgq8_add(u, lgq8_neg(v));
    }
}

static inline void
lgc_gate_phase(lgq8_t *a, uint32_t n, uint32_t i, long j)
{
    const uint32_t b = lgc_bit(n, i);
    for (uint32_t y = 0; y < (1u << n); y++)
        if ((y & b) != 0) a[y] = lgq8_mul(a[y], lgq8_w(j));
}

static inline void
lgc_gate_cz(lgq8_t *a, uint32_t n, uint32_t i, uint32_t j)
{
    const uint32_t b = lgc_bit(n, i) | lgc_bit(n, j);
    for (uint32_t y = 0; y < (1u << n); y++)
        if ((y & b) == b) a[y] = lgq8_neg(a[y]);
}

/* CX with control i and target j. */
static inline void
lgc_gate_cx(lgq8_t *a, uint32_t n, uint32_t i, uint32_t j)
{
    const uint32_t c = lgc_bit(n, i), t = lgc_bit(n, j);
    for (uint32_t y = 0; y < (1u << n); y++) {
        if ((y & c) == 0 || (y & t) != 0) continue;
        const lgq8_t u = a[y];
        a[y] = a[y | t];
        a[y | t] = u;
    }
}

/* A random circuit of 4n gates on |0..0>, each H, S, CZ, CX or H (so H is twice as likely), or T with t_gates. */
static inline void
lgc_circuit(lgc_state_t *s, uint32_t n, bool t_gates, uint64_t *rng)
{
    s->a[0] = lgq8_int(1);
    const uint32_t kinds = t_gates ? 6 : 5;
    for (uint32_t g = 0; g < 4 * n;) {
        const uint32_t kind = (uint32_t)lgc_below(rng, kinds), i = (uint32_t)lgc_below(rng, n);
        const uint32_t j = (uint32_t)lgc_below(rng, n);
        if ((kind == 2 || kind == 3) && j == i) continue;
        switch (kind) {
        case 0:
        case 4: lgc_gate_h(s->a, n, i); break;
        case 1: lgc_gate_phase(s->a, n, i, 2); break;
        case 2: lgc_gate_cz(s->a, n, i, j); break;
        case 3: lgc_gate_cx(s->a, n, i, j); break;
        default: lgc_gate_phase(s->a, n, i, 1); break;
        }
        g++;
    }
}

/*
 * The corpus on n qubits, 2 <= n <= LGO_MAX_QUBITS, drawn from `seed`: writes its states to out (room for
 * LGC_MAX_STATES) and returns how many. The same seed gives the same states.
 */
static inline size_t
lgc_corpus(uint32_t n, uint64_t seed, lgc_state_t *out)
{
    LGO_REQUIRE(n >= 2 && n <= LGO_MAX_QUBITS, "lgc_corpus on %u qubits", n);
    uint64_t rng = seed;
    const uint32_t N = 1u << n;
    size_t count = 0;
    lgc_state_t *s;
    uint32_t f[LGO_MAX_DIM];

    s = lgc_new(out, &count, "basis");
    s->a[0] = lgq8_int(1);
    s = lgc_new(out, &count, "plus");
    for (uint32_t y = 0; y < N; y++) s->a[y] = lgq8_int(1);
    s = lgc_new(out, &count, "ghz");
    s->a[0] = s->a[N - 1] = lgq8_int(1);
    s = lgc_new(out, &count, "w");
    for (uint32_t i = 0; i < n; i++) s->a[lgc_bit(n, i)] = lgq8_int(1);

    static const uint32_t hp[4] = { 2, 3, 4, 8 };
    for (int h = 0; h < 8; h++) {
        s = lgc_new(out, &count, "hypergraph");
        lgc_phases(n, hp[h / 2], n, false, &rng, f);
        for (uint32_t y = 0; y < N; y++) lgc_set_phase(s, y, hp[h / 2], f[y], lgq8_int(1));
    }
    for (int h = 0; h < 2; h++) {
        /* 2^|y| w_p^f(y), at p = 2 and 4. */
        const uint32_t p = 2 + 2 * (uint32_t)h;
        s = lgc_new(out, &count, "biased");
        lgc_phases(n, p, n, false, &rng, f);
        for (uint32_t y = 0; y < N; y++) lgc_set_phase(s, y, p, f[y], lgq8_int((int64_t)1 << __builtin_popcount(y)));
    }
    for (int r = 0; r < 2; r++) {
        /* The span of `dim` random words, shifted by a random one: a CSS coset by its parity constraints. */
        s = lgc_new(out, &count, "css");
        const uint32_t dim = 1 + (uint32_t)lgc_below(&rng, n - 1);
        uint32_t gen[LGO_MAX_QUBITS];
        for (uint32_t g = 0; g < dim; g++) gen[g] = (uint32_t)lgc_below(&rng, N);
        const uint32_t off = (uint32_t)lgc_below(&rng, N);
        for (uint32_t c = 0; c < (1u << dim); c++) {
            uint32_t v = off;
            for (uint32_t g = 0; g < dim; g++)
                if ((c >> g) & 1) v ^= gen[g];
            s->a[v] = lgq8_int(1);
        }
    }
    for (int r = 0; r < 6; r++) {
        s = lgc_new(out, &count, r < 3 ? "clifford" : "clifford+t");
        lgc_circuit(s, n, r >= 3, &rng);
    }
    for (int r = 0; r < 2; r++) {
        /* D(d)|+> at k = 2, q = 8: a digit on every set of at most three qubits. */
        s = lgc_new(out, &count, "d|+>");
        lgc_phases(n, 8, 3, true, &rng, f);
        for (uint32_t y = 0; y < N; y++) lgc_set_phase(s, y, 8, f[y], lgq8_int(1));
    }
    for (int r = 0; r < 2; r++) {
        s = lgc_new(out, &count, "product");
        for (uint32_t y = 0; y < N; y++) s->a[y] = lgq8_int(1);
        for (uint32_t i = 0; i < n; i++) {
            lgq8_t q0 = lgq8_int(0), q1 = lgq8_int(0);
            while (lgq8_is_zero(q0) && lgq8_is_zero(q1)) {
                q0 = lgc_below(&rng, 4) == 0 ? lgq8_int(0) : lgc_al6(&rng);
                q1 = lgc_below(&rng, 4) == 0 ? lgq8_int(0) : lgc_al6(&rng);
            }
            for (uint32_t y = 0; y < N; y++) s->a[y] = lgq8_mul(s->a[y], (y & lgc_bit(n, i)) ? q1 : q0);
        }
    }
    for (int r = 0; r < 4; r++) {
        /* |+> (x) w, and from r = 2 on h times it, h = lambda D(d) of G(1, 4): a digit on each set of at most two qubits. */
        s = lgc_new(out, &count, r < 2 ? "lift" : "h*lift");
        lgq8_t w[LGO_MAX_DIM];
        lgc_random(n - 1, &rng, 1 + (uint32_t)(r % 2) * 2, w);
        for (uint32_t y = 0; y < N; y++) s->a[y] = w[y & (N / 2 - 1)];
        if (r >= 2) {
            lgc_phases(n, 4, 2, true, &rng, f);
            const lgq8_t lambda = lgc_al6(&rng);
            for (uint32_t y = 0; y < N; y++) s->a[y] = lgq8_mul(lgq8_mul(lambda, lgq8_w(2 * (long)f[y])), s->a[y]);
        }
    }
    s = lgc_new(out, &count, "chirp");
    for (uint32_t y = 0; y < N; y++) {
        if (8 % N == 0) {
            s->a[y] = lgq8_w((long)((y * y) % N) * (long)(8 / N));
        } else {
            s->exact = false;
            s->z[y] = lgo_omega((long)N, (long)((y * y) % N));
        }
    }
    for (int r = 0; r < 3; r++) {
        s = lgc_new(out, &count, r < 2 ? "sparse" : "dense");
        lgc_random(n, &rng, r < 2 ? 4 : 1, s->a);
    }
    /* The doubles of the exact states. */
    for (size_t i = 0; i < count; i++)
        if (out[i].exact)
            for (uint32_t y = 0; y < N; y++) out[i].z[y] = lgq8_cx(out[i].a[y]);
    return count;
}

/* --- Per-level counts of the plain OBDD and of the EVBDD (step T7: TH6, DI1) ---------------------------- */

/*
 * A diagram as lgw_counts reads it: each edge is a key, 0 for an edge to nothing (a zero edge, the BDD's false),
 * and one key per target. The reader gives a key's level, n for the leaf, and for a node the keys of its two
 * child edges. The counts are those of the note's sec:counts: stored(i) the nodes at level i, and quasi(i) the
 * distinct targets of the edges read at level i, which is each node at its own level, and each target once at
 * every level between the highest one an edge reaches it from and its own. A target's highest level is 0 for the
 * root's and one below its highest parent otherwise, so it needs no order of the walk: the counts come from the
 * definitions, not from limdd_quasi_counts.
 */
typedef uint32_t (*lgw_read_fn)(uint64_t key, void *ctx, uint64_t *lo, uint64_t *hi);

typedef struct {
    uint64_t *key;
    uint32_t *lev, *top;
    size_t mask, fill;
} lgw_map_t;

static inline size_t
lgw_find(const lgw_map_t *M, uint64_t key)
{
    size_t i = (size_t)((key * UINT64_C(0x9E3779B97F4A7C15)) >> 11) & M->mask;
    while (M->key[i] != 0 && M->key[i] != key) i = (i + 1) & M->mask;
    return i;
}

static inline void
lgw_alloc(lgw_map_t *M, size_t size)
{
    M->key = (uint64_t *)calloc(size, sizeof(uint64_t));
    M->lev = (uint32_t *)calloc(size, sizeof(uint32_t));
    M->top = (uint32_t *)calloc(size, sizeof(uint32_t));
    LGO_REQUIRE(M->key != NULL && M->lev != NULL && M->top != NULL, "lgw_counts: out of memory");
    M->mask = size - 1;
    M->fill = 0;
}

static inline void
lgw_free(lgw_map_t *M)
{
    free(M->key);
    free(M->lev);
    free(M->top);
}

/* Puts key with its level and top if it is new; whether it was. */
static inline bool
lgw_put(lgw_map_t *M, uint64_t key, uint32_t lev, uint32_t top)
{
    if (2 * (M->fill + 1) > M->mask + 1) {
        lgw_map_t G;
        lgw_alloc(&G, 2 * (M->mask + 1));
        for (size_t i = 0; i <= M->mask; i++)
            if (M->key[i] != 0) {
                const size_t j = lgw_find(&G, M->key[i]);
                G.key[j] = M->key[i];
                G.lev[j] = M->lev[i];
                G.top[j] = M->top[i];
                G.fill++;
            }
        lgw_free(M);
        *M = G;
    }
    const size_t i = lgw_find(M, key);
    if (M->key[i] == key) return false;
    M->key[i] = key;
    M->lev[i] = lev;
    M->top[i] = top;
    M->fill++;
    return true;
}

/*
 * The counts of the diagram of root on n qubits, read at level 0, into stored and quasi (n entries each); returns
 * the targets met, the leaf included.
 */
static inline size_t
lgw_counts(uint64_t root, uint32_t n, lgw_read_fn rd, void *ctx, size_t *stored, size_t *quasi)
{
    memset(stored, 0, n * sizeof(size_t));
    memset(quasi, 0, n * sizeof(size_t));
    if (root == 0) return 0;
    lgw_map_t M;
    lgw_alloc(&M, 64);
    /* Every target, with its level, by a walk with a stack of its own; then each target's highest level. */
    size_t cap = 64, sp = 0;
    uint64_t *stack = (uint64_t *)malloc(cap * sizeof(uint64_t));
    LGO_REQUIRE(stack != NULL, "lgw_counts: out of memory");
    uint64_t lo = 0, hi = 0;
    (void)lgw_put(&M, root, rd(root, ctx, &lo, &hi), 0);
    stack[sp++] = root;
    while (sp > 0) {
        const uint64_t key = stack[--sp];
        const uint32_t lev = rd(key, ctx, &lo, &hi);
        if (lev >= n) continue;
        const uint64_t kids[2] = { lo, hi };
        for (int c = 0; c < 2; c++) {
            if (kids[c] == 0) continue;
            uint64_t l2, h2;
            const uint32_t kl = rd(kids[c], ctx, &l2, &h2);
            LGO_REQUIRE(kl > lev && kl <= n, "lgw_counts: a child at level %u under a node at %u", kl, lev);
            if (lgw_put(&M, kids[c], kl, lev + 1)) {
                if (sp == cap) {
                    cap *= 2;
                    stack = (uint64_t *)realloc(stack, cap * sizeof(uint64_t));
                    LGO_REQUIRE(stack != NULL, "lgw_counts: out of memory");
                }
                stack[sp++] = kids[c];
            } else {
                const size_t i = lgw_find(&M, kids[c]);
                if (lev + 1 < M.top[i]) M.top[i] = lev + 1;
            }
        }
    }
    free(stack);
    for (size_t i = 0; i <= M.mask; i++) {
        if (M.key[i] == 0) continue;
        if (M.lev[i] < n) {
            stored[M.lev[i]]++;
            quasi[M.lev[i]]++;
        }
        for (uint32_t l = M.top[i]; l < M.lev[i] && l < n; l++) quasi[l]++;
    }
    const size_t met = M.fill;
    lgw_free(&M);
    return met;
}

/*
 * The plain OBDD of a Sylvan BDD, as the note's cor:bool counts it: a word is a function, its complement bit kept,
 * so f and not f are two targets where Sylvan's complement edges share one node; false is the edge to nothing and
 * true the leaf. ctx is the uint32_t n.
 */
static inline uint32_t
lgw_bdd_read(uint64_t key, void *ctx, uint64_t *lo, uint64_t *hi)
{
    if (key == sylvan_true) return *(const uint32_t *)ctx;
    *lo = sylvan_low(key);
    *hi = sylvan_high(key);
    return sylvan_var(key);
}

#ifdef SYLVAN_EVBDD_INT_H
/*
 * The EVBDD, for a file that has included sylvan_evbdd_int.h: an edge's key is its target, or 0 if its weight is
 * zero, and the leaf is EVBDD_TERMINAL. ctx is the uint32_t n.
 */
static inline uint64_t
lgw_evbdd_key(EVBDD e)
{
    return EVBDD_WEIGHT(e) == EVBDD_ZERO ? 0 : EVBDD_TARGET(e);
}

static inline uint32_t
lgw_evbdd_read(uint64_t key, void *ctx, uint64_t *lo, uint64_t *hi)
{
    if (key == EVBDD_TERMINAL) return *(const uint32_t *)ctx;
    const evbddnode_t node = EVBDD_GETNODE(key);
    EVBDD l, h;
    evbddnode_getchilderen(node, &l, &h);
    *lo = lgw_evbdd_key(l);
    *hi = lgw_evbdd_key(h);
    return evbddnode_getvar(node);
}
#endif

#endif // LIMDD_GEN_ORACLE_M3_H
