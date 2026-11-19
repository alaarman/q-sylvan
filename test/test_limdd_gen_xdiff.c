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
 * The generalised LIMDD with X in its group, G(k,q,X), against other diagrams of the same states and against counts
 * known in advance: at (k,q) = (0,2) with X against the Pauli LIMDD, the group <X> at q = 1, monotonicity along
 * group inclusion, CSS coset states and biased towers by the builders, and milestone M3's Boolean corpus.
 *
 * The parts are design_m4.md 7.1's XD1 to XD5, which step U7 lands (design 8). Counts are the note's stored(i) and
 * quasi(i) of sec:counts, by limdd_quasi_counts, the terminal left out.
 *   xd1  The Pauli differential (design 7.4; the note's cor:known (a)). For each n from 2 to 12 (16 with
 *        GLIMDD_TEST_SCALE=full) two sessions run in turn in this process, each from nothing (Lace, Sylvan, the weight
 *        table) on exact weights (qisq2) under low normalisation: the Pauli LIMDD (limdd_nodes_init, the canonical
 *        form ALWAYS), which builds each state by a recursion of limdd_makeedge from leaves w I on the terminal, and
 *        G(0,2,X), which builds it by glimdd_from_amps. The states: milestone M3's corpus where it is exact (n <= 5);
 *        at every n cosets of random codes (plain, with Z and with S phases), GHZ states with phases, stabiliser
 *        states of random Clifford circuits by dense gates, Clifford+T states, random sparse and dense states, and
 *        pairs |0> r + |1> h r for random Pauli LIMs h, whose halves are one orbit (paper issue 1 shows there: with
 *        the paper's stabilisers such halves can stay two nodes). On each side every amplitude is read by limdd_eval
 *        and compared, by weight index, with the input's value in that session's table. The per-level stored and
 *        quasi counts of the two sides must be equal, state by state and level by level; at n <= 5 they must equal
 *        the orbit counts by enumeration of the Pauli words (lgo_level_counts at (0,2) with X); quasi(1) of each pair
 *        must be 1 on both sides. Only integers cross the sessions: no weight index, edge or label.
 *   xd2  <X> (the note's cor:known (c)): G(k,1,X) for k = 0 to 3, each k a session, on M3's corpus at n = 2 to 5
 *        (exact weights for its exact states, floats for the rest), xd1's states rich in X (its generator: cosets,
 *        GHZ, Clifford, Clifford+T, random and pair states) at n = 6 to 8, every vector of AL6 at n = 2 and of
 *        {0, 1, -1} at n = 3, and at n = 3 the regression of exa:prop14-fails (c), |0> u + |1> X_2 u for
 *        u = |0>|+> + c|1>|->: the per-level counts are one array per state for the four k, equal at n <= 5 to
 *        lgo_level_counts of (0,1) with X; quasi(1) of the regression 1; every amplitude right.
 *   xd3  The note's cor:mono with X (design 7.5): M3's corpus at n = 2, 3 and 4, on floats, in 17 groups, G(k,q) at
 *        (k,q) = (0,1), (0,2), (1,2), (0,4), (1,4), (0,8) and (0,3), and G(k,q,X) at (0,1), (1,1), (0,2), (1,2), (2,2),
 *        (0,4), (1,4), (0,8), (0,3) and (0,6): for every pair of them with the first inside the second (X in the first
 *        only if in the second, and q = 1 or k <= k' and q | q') the counts of the second are at most those of the
 *        first, at every level; design 7.5's chains are among the pairs. Some pair must have fewer.
 *   xd4  Design 5's predictions with X, from the builders: CSS cosets of random parity constraints on 2 to 16 qubits
 *        by glimdd_from_bdd (BD4): one target at every level read (quasi 1), and a node at level i unless the unit
 *        vector e_i of qubit i lies in the code C (lgo4_css_counts); the biased tower (|0> + 2|1>)^(x)n by glimdd_tower
 *        (BD2), one node at every level; in G(k,q,X) at the (k,q) of design 5's derivation, (0,1), (0,2), (1,2) and
 *        (0,4), on exact weights; each state's amplitudes up to 10 qubits, and at
 *        n <= 5 lgo_level_counts where the group is small enough to enumerate, which some case must meet.
 *   xd5  M3's TH6 corpus with X (the note's cor:mono from G(k,q) to G(k,q,X), as cor:bool gives the OBDD's counts
 *        without X): the same draws as M3's theory test, random functions on 2 to 16 qubits and CSS cosets of parity
 *        constraints, and a fifth as many again under L2 on floats, then the constant true, each as a Sylvan BDD
 *        built by glimdd_from_bdd in G(k,q,X) for its (k,q): the per-level counts at most the plain OBDD's (the walk
 *        over the BDD's words of limdd_gen_oracle_m3.h), each coset's counts design 5's, the state up to 10 qubits,
 *        and at n <= 5 lgo_level_counts where the group is small enough, which some state must meet. Some state must
 *        have fewer nodes than its OBDD.
 *
 * THE SKIP OF XD1 (design 7.4). Neither side has a setting for it. The Pauli LIMDD's makeedge leaves its level out
 * when both children have one target and the least label of the coset it searches is the identity (canon_key in
 * src/qsylvan_limdd_canon.c), under the canonical form ALWAYS that xd1 sets, which keeps high determinism on;
 * G(0,2,X)'s MakeEdge does so at its step ME6 (design 1.1). Both decide the note's skippable residual, so on both
 * sides stored(i) counts the orbits of residuals that are not skippable and quasi(i) every orbit (prop:counts). The
 * two sides' arrays are asserted equal, which puts every skipped level (stored(i) < quasi(i)) of a state at the same
 * level on both sides, and xd1 asserts that such levels occur.
 *
 * R2'S NODE ORDER (design 7.11). Every comparison here is of counts (prop:counts) and amplitudes, which no node
 * order changes: brute force reads states, not the library's nodes (rule 6), and the Pauli side is compared by its
 * counts alone (design 7.4), as its labels are Hermitian Pauli words, which differ from the standard form's by
 * i^#Y (the note's rem:scalar-impl (2)). No part compares an edge, a label, a root or a store, within a session or
 * across sessions.
 *
 * The note's labels, by design 7.2: cor:known (a) (xd1), cor:known (c) (xd2), cor:mono with X (xd3, xd5); and
 * exa:prop14-fails (c) (xd2) and prop:counts with X throughout. The regressions of design 7.6 that step U7 holds are
 * issue 5's rows of test_limdd_gen_xcanon's xc10; beside them xd2 holds issue 1's instance (c) in counts, and xd1's
 * pairs issue 1 at (0,2,X). Row (b)'s two labels name one vector, which a build from amplitudes gives one edge, so
 * xd1 holds no literal row of it (xc1 (b) does).
 *
 * GLIMDD_TEST_WORKERS (1 to 8) is the Lace workers of every session (glimdd_from_amps runs on all of them; the Pauli
 * recursion, the towers and the BDDs on one), GLIMDD_TEST_PARTS runs the parts it names, GLIMDD_TEST_SEED moves the
 * seeds of xd1 to xd4 (xd5 keeps M3's draws), GLIMDD_TEST_SCALE=full widens xd1, xd4 and xd5 (design 7's
 * conventions). A part that fails does not stop the run: every part asked for runs to its verdict, and the run
 * fails at the end. No case is drawn from a handle (D81).
 */

#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_limdd_canon.h"
#include "qsylvan_limdd_group.h"
#include "qsylvan_limdd_inspect.h"
#include "qsylvan_limdd_lim.h"
#include "qsylvan_limdd_node.h"
#include "qsylvan_limdd_pauli.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_oracle_m3.h"
#include "limdd_gen_oracle_m4.h"
#include "limdd_gen_session.h"

#define XD_MAX_N 16

/* --- What a part counts, and how it fails ------------------------------------------------------------ */

/* The failures a part names on stderr before it only counts them. */
#define XD_SHOWN 12

typedef struct {
    const char *part;
    uint64_t rng;
    uint64_t checks, fails;
    char where[200];
} xd_run_t;

static uint64_t
xd_rand(xd_run_t *X)
{
    return lgc_rng(&X->rng);
}

static uint32_t
xd_below(xd_run_t *X, uint32_t n)
{
    return n == 0 ? 0 : (uint32_t)(xd_rand(X) % n);
}

static bool
xd_check(xd_run_t *X, bool ok, const char *what)
{
    X->checks++;
    if (ok) return true;
    if (X->fails < XD_SHOWN) fprintf(stderr, "%s: %s: %s\n", X->part, X->where, what);
    X->fails++;
    return false;
}

/* The part's line: what it ran, and its checks and failures since its last line. */
static void
xd_line(xd_run_t *X, uint64_t *checks, uint64_t *fails, const char *line)
{
    printf("%s; %" PRIu64 " checks, %" PRIu64 " failed\n", line, X->checks - *checks, X->fails - *fails);
    *checks = X->checks;
    *fails = X->fails;
}

/* A precondition of the test's own code, where no status can be returned: stops the run with a message. */
static void
xd_require(bool ok, const char *what)
{
    if (ok) return;
    fprintf(stderr, "test_limdd_gen_xdiff: %s\n", what);
    exit(1);
}

/* GLIMDD_TEST_SEED, mixed into the seeds of xd1 to xd4, and GLIMDD_TEST_SCALE=full. */
static uint64_t xd_seed_env = 0;
static bool xd_full = false;

static int
xd_env(void)
{
    const char *s = getenv("GLIMDD_TEST_SEED");
    if (s != NULL) {
        char *end = NULL;
        xd_seed_env = strtoull(s, &end, 0);
        if (*s == '\0' || *end != '\0') {
            fprintf(stderr, "GLIMDD_TEST_SEED takes a number, not %s\n", s);
            return 1;
        }
    }
    const char *f = getenv("GLIMDD_TEST_SCALE");
    xd_full = f != NULL && strcmp(f, "full") == 0;
    return 0;
}

static void
xd_run_init(xd_run_t *X, const char *part, uint64_t seed, bool moved)
{
    memset(X, 0, sizeof(*X));
    X->part = part;
    X->rng = seed ^ (moved ? xd_seed_env * UINT64_C(0xD1B54A32D192ED03) : 0);
}

/* The smallest power of two at least v, between lo and hi. */
static size_t
xd_pow2(uint64_t v, size_t lo, size_t hi)
{
    size_t p = lo;
    while (p < v && p < hi) p *= 2;
    return p;
}

/* --- States ---------------------------------------------------------------------------------------- */

/* A state on n qubits in the oracle's order (qubit 0 the high bit of an index): exact amplitudes if `exact`, doubles
 * always. */
typedef struct {
    const char *family;
    bool exact;
    lgq8_t *a;
    lgo_cx *z;
} xd_state_t;

typedef struct {
    uint32_t n;
    size_t ns, cap;
    xd_state_t *s;
} xd_corpus_t;

static void
xd_corpus_init(xd_corpus_t *C, uint32_t n)
{
    memset(C, 0, sizeof(*C));
    C->n = n;
}

static void
xd_corpus_free(xd_corpus_t *C)
{
    for (size_t i = 0; i < C->ns; i++) {
        free(C->s[i].a);
        free(C->s[i].z);
    }
    free(C->s);
    memset(C, 0, sizeof(*C));
}

/* A new exact state of the family, every amplitude 0. */
static xd_state_t *
xd_add(xd_corpus_t *C, const char *family)
{
    if (C->ns == C->cap) {
        C->cap = C->cap == 0 ? 32 : 2 * C->cap;
        C->s = (xd_state_t *)realloc(C->s, C->cap * sizeof(xd_state_t));
        xd_require(C->s != NULL, "out of memory for a corpus");
    }
    xd_state_t *s = &C->s[C->ns++];
    const size_t N = (size_t)1 << C->n;
    s->family = family;
    s->exact = true;
    s->a = (lgq8_t *)calloc(N, sizeof(lgq8_t));
    s->z = (lgo_cx *)calloc(N, sizeof(lgo_cx));
    xd_require(s->a != NULL && s->z != NULL, "out of memory for a state");
    return s;
}

/* The doubles of the exact states. */
static void
xd_corpus_doubles(xd_corpus_t *C)
{
    const size_t N = (size_t)1 << C->n;
    for (size_t i = 0; i < C->ns; i++)
        if (C->s[i].exact)
            for (size_t y = 0; y < N; y++) C->s[i].z[y] = lgq8_cx(C->s[i].a[y]);
}

/* M3's corpus on n <= 5 qubits (limdd_gen_oracle_m3.h): its exact states, or all of them. */
static void
xd_corpus_m3(xd_corpus_t *C, uint64_t seed, bool exact_only)
{
    static lgc_state_t L[LGC_MAX_STATES];
    const size_t nl = lgc_corpus(C->n, seed, L);
    const size_t N = (size_t)1 << C->n;
    for (size_t i = 0; i < nl; i++) {
        if (exact_only && !L[i].exact) continue;
        xd_state_t *s = xd_add(C, L[i].family);
        s->exact = L[i].exact;
        memcpy(s->a, L[i].a, N * sizeof(lgq8_t));
        memcpy(s->z, L[i].z, N * sizeof(lgo_cx));
    }
}

/* c = (3 + i) / 2, the scalar of the note's exa:prop14-fails. */
static lgq8_t
xd_c(void)
{
    lgq8_t c = { { 3, 0, 1, 0 }, 1 };
    return lgq8_norm(c);
}

/* A random Clifford circuit (with T gates if asked) of 4n gates on |0..0>, by limdd_gen_oracle_m3.h's dense gates. */
static void
xd_circuit(lgq8_t *a, uint32_t n, bool t_gates, xd_run_t *X)
{
    a[0] = lgq8_int(1);
    uint32_t done = 0;
    while (done < 4 * n) {
        const uint32_t kind = xd_below(X, t_gates ? 6 : 5), i = xd_below(X, n), j = xd_below(X, n);
        if ((kind == 2 || kind == 3) && i == j) continue;
        if (kind == 0 || kind == 4) lgc_gate_h(a, n, i);
        else if (kind == 1) lgc_gate_phase(a, n, i, 2);
        else if (kind == 2) lgc_gate_cz(a, n, i, j);
        else if (kind == 3) lgc_gate_cx(a, n, i, j);
        else lgc_gate_phase(a, n, i, 1);
        done++;
    }
}

/* The state mu Z^z X^x r on m qubits into out: out[y] = mu (-1)^|z & y| r[y ^ x]. */
static void
xd_pauli_apply(const lgq8_t *r, uint32_t m, uint32_t x, uint32_t z, lgq8_t mu, lgq8_t *out)
{
    for (uint32_t y = 0; y < (UINT32_C(1) << m); y++) {
        const lgq8_t v = lgq8_mul(mu, r[y ^ x]);
        out[y] = (__builtin_popcount(z & y) & 1) ? lgq8_neg(v) : v;
    }
}

/* |0> r + |1> rr on n qubits from two states on n - 1. */
static void
xd_join(lgq8_t *a, uint32_t n, const lgq8_t *r, const lgq8_t *rr)
{
    const uint32_t half = UINT32_C(1) << (n - 1);
    for (uint32_t y = 0; y < half; y++) {
        a[y] = r[y];
        a[half + y] = rr[y];
    }
}

/*
 * States rich in X on n >= 2 qubits, for every n: cosets of a random code (plain, with a Z phase (-1)^(z.y) and with an
 * S phase i^|s & y|), GHZ states with a power of w_8 and flipped GHZ states with i, three Clifford and three
 * Clifford+T states, a sparse and a dense random state over AL6, and, with pairs, three pairs |0> r + |1> mu Z^z X^x r.
 */
static void
xd_corpus_x(xd_corpus_t *C, xd_run_t *X, bool pairs)
{
    const uint32_t n = C->n, N = UINT32_C(1) << n;
    for (int f = 0; f < 3; f++) {
        xd_state_t *s = xd_add(C, f == 0 ? "coset" : f == 1 ? "coset with Z" : "coset with S");
        const uint32_t dim = n == 1 ? 1 : 1 + xd_below(X, n - 1);
        uint32_t gen[XD_MAX_N] = { 0 };
        for (uint32_t g = 0; g < dim; g++) gen[g] = xd_below(X, N);
        const uint32_t off = xd_below(X, N), ph = xd_below(X, N);
        for (uint32_t c = 0; c < (UINT32_C(1) << dim); c++) {
            uint32_t v = off;
            for (uint32_t g = 0; g < dim; g++)
                if ((c >> g) & 1) v ^= gen[g];
            const long cnt = (long)__builtin_popcount(v & ph);
            s->a[v] = f == 0 ? lgq8_int(1) : f == 1 ? lgq8_w(4 * (cnt & 1)) : lgq8_w(2 * cnt);
        }
    }
    xd_state_t *s = xd_add(C, "ghz with a phase");
    s->a[0] = lgq8_int(1);
    s->a[N - 1] = lgq8_w((long)xd_below(X, 8));
    s = xd_add(C, "flipped ghz with i");
    const uint32_t x = xd_below(X, N);
    s->a[x] = lgq8_int(1);
    s->a[x ^ (N - 1)] = lgq8_w(2);
    for (int r = 0; r < 6; r++) {
        s = xd_add(C, r < 3 ? "clifford" : "clifford+t");
        xd_circuit(s->a, n, r >= 3, X);
    }
    for (int r = 0; r < 2; r++) {
        s = xd_add(C, r == 0 ? "random sparse" : "random dense");
        lgc_random(n, &X->rng, r == 0 ? 4 : 1, s->a);
    }
    if (!pairs) return;
    const uint32_t half = N / 2;
    lgq8_t *r = (lgq8_t *)calloc(half, sizeof(lgq8_t)), *hr = (lgq8_t *)calloc(half, sizeof(lgq8_t));
    xd_require(r != NULL && hr != NULL, "out of memory for a pair");
    const lgq8_t mus[6] = { lgq8_int(1), lgq8_int(-1), lgq8_w(2), lgq8_w(6), xd_c(), lgq8_add(lgq8_int(1), lgq8_w(2)) };
    for (int p = 0; p < 3; p++) {
        memset(r, 0, half * sizeof(lgq8_t));
        if (p < 2) xd_circuit(r, n - 1, p == 1, X);
        else lgc_random(n - 1, &X->rng, 2, r);
        const uint32_t px = xd_below(X, half), pz = xd_below(X, half);
        xd_pauli_apply(r, n - 1, px, pz, mus[xd_below(X, 6)], hr);
        s = xd_add(C, "pair");
        xd_join(s->a, n, r, hr);
    }
    free(r);
    free(hr);
}

/*
 * The regression of exa:prop14-fails (c) on 3 qubits: u = |0>|+> + c|1>|-> (the node of row (c) in <X>, the label cI),
 * and |0> u + |1> X_2 u. X_2 u = |0>|+> - c|1>|-> is the node under the label -cI, equivalent to u only through -X in
 * Stab(|->), whose scalar is no power of w_1.
 */
static void
xd_regression_c(xd_corpus_t *C)
{
    xd_state_t *s = xd_add(C, "exa:prop14-fails (c)");
    const lgq8_t c = xd_c();
    const lgq8_t u[4] = { lgq8_int(1), lgq8_int(1), c, lgq8_neg(c) };
    const lgq8_t xu[4] = { lgq8_int(1), lgq8_int(1), lgq8_neg(c), c };
    xd_join(s->a, 3, u, xu);
}

/* --- Weights and reads ------------------------------------------------------------------------------- */

/* The session's weight of an exact value. */
static EVBDD_WGT
xd_q8_weight(lgq8_t v)
{
    if (lgq8_is_zero(v)) return EVBDD_ZERO;
    long num[4] = { 0 };
    unsigned long den[4] = { 1, 1, 1, 1 };
    lgq8_qisq2(v, num, den);
    return qisq2_lookup(num[0], den[0], num[1], den[1], num[2], den[2], num[3], den[3]);
}

/* The session's weight of a double, 0 below 1e-12. */
static EVBDD_WGT
xd_cx_weight(lgo_cx z)
{
    return hypot(z.re, z.im) < 1e-12 ? EVBDD_ZERO : complex_lookup(z.re, z.im);
}

/* The weights of a state in the library's order (bit j of an index qubit j), exactly on qisq2. */
static void
xd_weights(const xd_state_t *s, uint32_t n, EVBDD_WGT *w)
{
    const bool exact = sylvan_get_edge_weight_type() == WGT_QISQ2;
    xd_require(!exact || s->exact, "an inexact state in a session of exact weights");
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        const uint64_t o = lgs_rev(y, n);
        w[y] = exact ? xd_q8_weight(s->a[o]) : xd_cx_weight(s->z[o]);
    }
}

/* BD1's callback: the weights by the library's index, read only. */
static EVBDD_WGT
xd_amp_fn(uint64_t y, void *ctx)
{
    return ((const EVBDD_WGT *)ctx)[y];
}

/*
 * Whether e reads every weight of w (the library's order) at level 0: by index on exact weights, within 1e-9 of the
 * larger of 1 and the value on floats. *bad becomes the first index that does not.
 */
static bool
xd_reads(LIMDD e, uint32_t n, const EVBDD_WGT *w, uint64_t *bad)
{
    const bool exact = sylvan_get_edge_weight_type() == WGT_QISQ2;
    bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        for (uint32_t j = 0; j < n; j++) bits[j] = (y >> j) & 1u;
        const EVBDD_WGT got = limdd_eval(e, bits, n);
        bool ok = got == w[y];
        if (!exact && !ok) {
            const complex_t a = weight_as_complex(got), b = weight_as_complex(w[y]);
            ok = hypot(a.r - b.r, a.i - b.i) <= 1e-9 * fmax(1.0, hypot(b.r, b.i));
        }
        if (!ok) {
            *bad = y;
            return false;
        }
    }
    return true;
}

/* Whether e reads the 0/1 truth table tt (the oracle's order) times scale^|y|, within 1e-9, on up to 20 qubits. */
static bool
xd_reads_tt(LIMDD e, uint32_t n, const uint8_t *tt, double scale, uint64_t *bad)
{
    bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        for (uint32_t j = 0; j < n; j++) bits[j] = (y >> j) & 1u;
        const double want = tt == NULL ? pow(scale, (double)__builtin_popcountll(y)) : (double)tt[lgs_rev(y, n)];
        const complex_t c = weight_as_complex(limdd_eval(e, bits, n));
        if (hypot(c.r - want, c.i) > 1e-9 * fmax(1.0, want)) {
            *bad = y;
            return false;
        }
    }
    return true;
}

static bool
xd_levels_eq(const size_t *a, const size_t *b, uint32_t n)
{
    return memcmp(a, b, n * sizeof(size_t)) == 0;
}

static bool
xd_levels_eq_int(const size_t *a, const int *b, uint32_t n)
{
    for (uint32_t i = 0; i < n; i++)
        if (a[i] != (size_t)b[i]) return false;
    return true;
}

static size_t
xd_total(const size_t *a, uint32_t n)
{
    size_t t = 0;
    for (uint32_t i = 0; i < n; i++) t += a[i];
    return t;
}

/* Whether lgo_level_counts can enumerate G(k,q) (with X if x) on n qubits within 2^16 elements up to a phase. */
static bool
xd_brute_ok(uint32_t n, uint32_t k, uint32_t q, bool x)
{
    if (n == 0 || n > LGO_MAX_QUBITS) return false;
    lgo_group_t G;
    lgo_group_init(&G, (int)n, (int)k, (int)q, x);
    return G.keyable && G.size <= (UINT64_C(1) << 16) && lgo_diag_count(&G, (int)k) <= LGO_ENUM_MAX;
}

/* --- xd1: the Pauli differential at (0,2,X) ---------------------------------------------------------- */

/* The Pauli LIMDD of the weights w (the library's order) read at level, by limdd_makeedge from leaves w I. */
static LIMDD
xd_pauli_build(const EVBDD_WGT *w, uint32_t n, uint32_t level, uint64_t prefix)
{
    if (level == n) {
        if (w[prefix] == EVBDD_ZERO) return limdd_zero_edge();
        return limdd_bundle(limdd_lim_make(limdd_pauli_identity(), w[prefix]), LIMDD_TERMINAL);
    }
    const LIMDD lo = xd_pauli_build(w, n, level + 1, prefix);
    const LIMDD hi = xd_pauli_build(w, n, level + 1, prefix | (UINT64_C(1) << level));
    return limdd_makeedge(level, lo, hi);
}

/* The Pauli session's tables, fn and the tables' end, on a worker: lgs_session_task with the Pauli group. */
TASK_1(int, xd_pauli_task, const lgs_session_t *, S)
{
    handoff_take();
    limdd_nodes_init(S->n, S->node_t, S->body_t, S->lim_t, S->stab_t);
    limdd_set_canon_policy(LIMDD_CANON_ALWAYS, 0);
    test_assert(limdd_group_is_pauli() && !limdd_canon_is_lazy() && limdd_get_high_determinism());
    handoff_all();
    const int rc = S->fn(S);
    handoff_all();
    limdd_nodes_quit();
    handoff_all();
    handoff_give();
    return rc;
}

/* One Pauli session, from Lace's start to its stop, with lgs_session_run's hand-offs. From main. */
static int
xd_pauli_run(const lgs_session_t *S)
{
    lace_start(S->workers, 0);
    handoff_give();
    (void)RUN(lgs_sylvan_start_task, S);
    handoff_take();
    handoff_give();
    const int rc = RUN(xd_pauli_task, S);
    handoff_take();
    handoff_give();
    RUN(lgs_sylvan_stop_task);
    handoff_take();
    lace_stop();
    return rc;
}

/* What a session of xd1 or xd2 builds and where its counts go: [state][level], n per state. */
typedef struct {
    xd_run_t *X;
    const xd_corpus_t *C;
    size_t first, count;
    bool pauli;                 /* xd1's Pauli side: limdd_makeedge; else glimdd_from_amps */
    bool exact;                 /* the session's states are the exact ones (else the others) */
    size_t *st, *qu;
    const char *side;
} xd_build_t;

static int
xd_build_session(const lgs_session_t *S)
{
    xd_build_t *B = (xd_build_t *)S->ctx;
    const uint32_t n = S->n;
    EVBDD_WGT *w = (EVBDD_WGT *)malloc(sizeof(EVBDD_WGT) << n);
    xd_require(w != NULL, "out of memory for weights");
    for (size_t i = B->first; i < B->first + B->count; i++) {
        const xd_state_t *s = &B->C->s[i];
        if (s->exact != B->exact) continue;
        xd_weights(s, n, w);
        const LIMDD e = B->pauli ? xd_pauli_build(w, n, 0, 0) : glimdd_from_amps(xd_amp_fn, w);
        (void)limdd_quasi_counts(e, B->st + i * n, B->qu + i * n, n);
        uint64_t bad = 0;
        if (B->pauli)
            snprintf(B->X->where, sizeof(B->X->where), "n = %u, state %zu (%s), %s", n, i, s->family, B->side);
        else
            snprintf(B->X->where, sizeof(B->X->where), "n = %u, k = %u, q = %u%s, state %zu (%s), %s", n, S->k, S->q, S->x ? ", X" : "", i,
                     s->family, B->side);
        if (!xd_check(B->X, xd_reads(e, n, w, &bad), "an amplitude read wrong")) fprintf(stderr, "   at the library's index %" PRIu64 "\n", bad);
    }
    free(w);
    return 0;
}

/* Tables for count states of n qubits each in one session: room for twice their 2^n leaves' worth of nodes. */
static void
xd_sizes(lgs_session_t *S, uint32_t n, size_t count)
{
    const uint64_t want = (uint64_t)count << (n + 1);
    S->node_t = S->body_t = S->lim_t = S->stab_t = xd_pow2(want, (size_t)1 << 14, (size_t)1 << 20);
    S->wgt = S->wgt_max = xd_pow2(2 * want, (size_t)1 << 16, (size_t)1 << 20);
}

static int
xd1(void)
{
    xd_run_t X;
    xd_run_init(&X, "xd1", UINT64_C(0x7864310000), true);
    uint64_t c0 = 0, f0 = 0;
    const uint32_t nmax = xd_full ? 16 : 12;
    uint64_t states = 0, m3states = 0, levels = 0, skipped = 0, nodes = 0, brute = 0, pairs = 0;
    for (uint32_t n = 2; n <= nmax; n++) {
        xd_corpus_t C;
        xd_corpus_init(&C, n);
        if (n <= LGO_MAX_QUBITS) xd_corpus_m3(&C, UINT64_C(0x786431) + n, true);
        const size_t nm3 = C.ns;
        xd_corpus_x(&C, &X, true);
        xd_corpus_doubles(&C);
        const size_t ns = C.ns;
        size_t *st[2], *qu[2];
        for (int side = 0; side < 2; side++) {
            st[side] = (size_t *)calloc(ns * n, sizeof(size_t));
            qu[side] = (size_t *)calloc(ns * n, sizeof(size_t));
            xd_require(st[side] != NULL && qu[side] != NULL, "out of memory for counts");
        }
        /* Sessions of at most 2^16 leaves' worth of states, so that n = 16 runs a state a session. */
        const size_t chunk = n >= 16 ? 1 : ((size_t)1 << (16 - n));
        for (size_t first = 0; first < ns; first += chunk) {
            const size_t count = ns - first < chunk ? ns - first : chunk;
            for (int side = 0; side < 2; side++) {
                xd_build_t B = { &X, &C, first, count, side == 0, true, st[side], qu[side], side == 0 ? "the Pauli LIMDD" : "G(0,2,X)" };
                lgs_session_t S = lgs_session_of(n, 0, 2, QISQ2_MAP, xd_build_session);
                S.x = side == 1;
                xd_sizes(&S, n, count);
                S.ctx = &B;
                if ((side == 0 ? xd_pauli_run(&S) : lgs_session_run(&S)) != 0) return 1;
            }
        }
        for (size_t i = 0; i < ns; i++) {
            const xd_state_t *s = &C.s[i];
            const size_t *a = st[0] + i * n, *b = st[1] + i * n, *qa = qu[0] + i * n, *qb = qu[1] + i * n;
            snprintf(X.where, sizeof(X.where), "n = %u, state %zu (%s)", n, i, s->family);
            if (!xd_check(&X, xd_levels_eq(a, b, n) && xd_levels_eq(qa, qb, n), "the per-level counts differ from the Pauli LIMDD's")) {
                fprintf(stderr, "   stored, quasi by level: Pauli");
                for (uint32_t l = 0; l < n; l++) fprintf(stderr, " %zu,%zu", a[l], qa[l]);
                fprintf(stderr, "; G(0,2,X)");
                for (uint32_t l = 0; l < n; l++) fprintf(stderr, " %zu,%zu", b[l], qb[l]);
                fprintf(stderr, "\n");
            }
            if (n <= LGO_MAX_QUBITS) {
                int bq[LGO_MAX_QUBITS] = { 0 }, bs[LGO_MAX_QUBITS] = { 0 };
                lgo_level_counts((int)n, 0, 2, true, s->z, bq, bs);
                (void)xd_check(&X, xd_levels_eq_int(b, bs, n) && xd_levels_eq_int(qb, bq, n), "the counts differ from the Pauli words' orbits (lgo_level_counts)");
                brute++;
            }
            if (strcmp(s->family, "pair") == 0) {
                (void)xd_check(&X, qa[1] == 1 && qb[1] == 1, "the two halves are one orbit, but quasi(1) is not 1 on both sides");
                pairs++;
            }
            /* A level skipped on one side only fails the equality of the arrays above; here the skips are counted. */
            for (uint32_t l = 0; l < n; l++) skipped += a[l] < qa[l] && b[l] < qb[l];
            nodes += xd_total(b, n);
            levels += n;
        }
        states += ns;
        m3states += nm3;
        for (int side = 0; side < 2; side++) {
            free(st[side]);
            free(qu[side]);
        }
        xd_corpus_free(&C);
    }
    snprintf(X.where, sizeof(X.where), "over the part");
    (void)xd_check(&X, skipped > 0, "no level was skipped: the skip was not met");
    (void)xd_check(&X, pairs > 0, "no pair was built");
    char line[600];
    snprintf(line, sizeof(line),
             "xd1: %" PRIu64 " states on 2 to %u qubits (%" PRIu64 " of M3's corpus), each built by the Pauli LIMDD and by G(0,2,X) in two sessions"
             " a size, every amplitude read on both sides; per-level stored and quasi counts equal on %" PRIu64 " levels, %" PRIu64
             " of them skipped on both, %" PRIu64 " nodes; %" PRIu64 " states against lgo_level_counts at (0,2,X), quasi(1) = 1 on %" PRIu64
             " pairs",
             states, nmax, m3states, levels, skipped, nodes, brute, pairs);
    xd_line(&X, &c0, &f0, line);
    return X.fails != 0 || X.checks == 0;
}

/* --- xd2: <X>, (k,1,X) for k = 0 to 3 --------------------------------------------------------------- */

/* Every vector of the alphabet on n qubits, the zero vector left out, into a corpus. */
static void
xd_corpus_alphabet(xd_corpus_t *C, int which)
{
    lgc_letter_t L[12];
    const int nl = lgc_alphabet(which, L);
    const uint32_t N = UINT32_C(1) << C->n;
    uint32_t digit[1u << 4] = { 0 };
    xd_require(N <= 16, "an alphabet on more than 4 qubits");
    for (;;) {
        uint32_t j = 0;
        while (j < N && ++digit[j] == (uint32_t)nl) digit[j++] = 0;
        if (j == N) break;
        xd_state_t *s = xd_add(C, "a vector of an alphabet");
        for (uint32_t y = 0; y < N; y++) {
            xd_require(L[digit[y]].exact, "an inexact letter");
            s->a[y] = L[digit[y]].x;
        }
    }
}

static int
xd2(void)
{
    xd_run_t X;
    xd_run_init(&X, "xd2", UINT64_C(0x7864320000), true);
    uint64_t c0 = 0, f0 = 0;
    uint64_t states = 0, brute = 0, inexact = 0, kinds = 0;
    /* The inputs: M3's corpus (n = 2 to 5) with the regression at n = 3, xd1's states at n = 6 to 8, the alphabets. */
    for (int set = 0; set < 9; set++) {
        xd_corpus_t C;
        const uint32_t n = set < 4 ? 2 + (uint32_t)set : set < 7 ? 2 + (uint32_t)set : (uint32_t)set - 5;
        xd_corpus_init(&C, n);
        if (set < 4) {
            xd_corpus_m3(&C, UINT64_C(0x786432) + n, false);
            if (n == 3) xd_regression_c(&C);
        } else if (set < 7) {
            xd_corpus_x(&C, &X, true);
        } else {
            xd_corpus_alphabet(&C, set == 7 ? LGC_AL6 : LGC_AL3);
        }
        xd_corpus_doubles(&C);
        const size_t ns = C.ns;
        size_t *st[4], *qu[4];
        for (uint32_t k = 0; k < 4; k++) {
            st[k] = (size_t *)calloc(ns * n, sizeof(size_t));
            qu[k] = (size_t *)calloc(ns * n, sizeof(size_t));
            xd_require(st[k] != NULL && qu[k] != NULL, "out of memory for counts");
            for (int ex = 1; ex >= 0; ex--) {
                bool any = false;
                for (size_t i = 0; i < ns && !any; i++) any = C.s[i].exact == (ex == 1);
                if (!any) continue;
                xd_build_t B = { &X, &C, 0, ns, false, ex == 1, st[k], qu[k], ex == 1 ? "exact" : "floats" };
                lgs_session_t S = lgs_session_of(n, k, 1, ex == 1 ? QISQ2_MAP : COMP_HASHMAP, xd_build_session);
                S.x = true;
                xd_sizes(&S, n, ns);
                S.ctx = &B;
                if (lgs_session_run(&S) != 0) return 1;
            }
        }
        for (size_t i = 0; i < ns; i++) {
            const xd_state_t *s = &C.s[i];
            snprintf(X.where, sizeof(X.where), "n = %u, state %zu (%s)", n, i, s->family);
            for (uint32_t k = 1; k < 4; k++)
                (void)xd_check(&X, xd_levels_eq(st[k] + i * n, st[0] + i * n, n) && xd_levels_eq(qu[k] + i * n, qu[0] + i * n, n),
                               "G(k,1,X) gives other counts than G(0,1,X)");
            if (n <= LGO_MAX_QUBITS) {
                int bq[LGO_MAX_QUBITS] = { 0 }, bs[LGO_MAX_QUBITS] = { 0 };
                lgo_level_counts((int)n, 0, 1, true, s->z, bq, bs);
                (void)xd_check(&X, xd_levels_eq_int(st[0] + i * n, bs, n) && xd_levels_eq_int(qu[0] + i * n, bq, n),
                               "the counts differ from the orbits of <X> (lgo_level_counts at (0,1,X))");
                brute++;
            }
            if (strcmp(s->family, "exa:prop14-fails (c)") == 0)
                for (uint32_t k = 0; k < 4; k++) (void)xd_check(&X, qu[k][i * n + 1] == 1, "the two halves are one orbit, but quasi(1) is not 1");
            inexact += !s->exact;
        }
        states += ns;
        kinds += 4 * ns;
        for (uint32_t k = 0; k < 4; k++) {
            free(st[k]);
            free(qu[k]);
        }
        xd_corpus_free(&C);
    }
    char line[400];
    snprintf(line, sizeof(line),
             "xd2: %" PRIu64 " states (%" PRIu64 " on floats) on 2 to 8 qubits, each in G(k,1,X) for k = 0 to 3 (%" PRIu64
             " builds): one count array per state; %" PRIu64 " against lgo_level_counts at (0,1,X), the regression of exa:prop14-fails (c) among them",
             states, inexact, kinds, brute);
    xd_line(&X, &c0, &f0, line);
    return X.fails != 0 || X.checks == 0;
}

/* --- xd3: monotone in the group ------------------------------------------------------------------------ */

#define XD3_GROUPS 17

/* The groups: k, q, and 1 where X is in the group. */
static const struct {
    uint32_t k, q, x;
} xd3_groups[XD3_GROUPS] = {
    { 0, 1, 0 }, { 0, 2, 0 }, { 1, 2, 0 }, { 0, 4, 0 }, { 1, 4, 0 }, { 0, 8, 0 }, { 0, 3, 0 }, { 0, 1, 1 }, { 1, 1, 1 },
    { 0, 2, 1 }, { 1, 2, 1 }, { 2, 2, 1 }, { 0, 4, 1 }, { 1, 4, 1 }, { 0, 8, 1 }, { 0, 3, 1 }, { 0, 6, 1 },
};

/* Whether group a lies inside group b (the note's cor:mono): X in a only if in b, and q = 1, or k <= k' and q | q'. */
static bool
xd3_inside(int a, int b)
{
    if (xd3_groups[a].x && !xd3_groups[b].x) return false;
    if (xd3_groups[a].q == 1) return true;
    return xd3_groups[a].k <= xd3_groups[b].k && xd3_groups[b].q % xd3_groups[a].q == 0;
}

static int
xd3(void)
{
    xd_run_t X;
    xd_run_init(&X, "xd3", UINT64_C(0x7864330000), true);
    uint64_t c0 = 0, f0 = 0;
    uint64_t states = 0, pairs = 0, strict = 0, strict_x = 0;
    for (uint32_t n = 2; n <= 4; n++) {
        xd_corpus_t C;
        xd_corpus_init(&C, n);
        xd_corpus_m3(&C, UINT64_C(0x786433) + n + 16 * (xd_seed_env & 0xff), false);
        /* All on floats: q = 3 and 6 need them, and only counts cross the groups. */
        for (size_t i = 0; i < C.ns; i++) C.s[i].exact = false;
        const size_t ns = C.ns;
        size_t *st = (size_t *)calloc(XD3_GROUPS * ns * n, sizeof(size_t)), *qu = (size_t *)calloc(XD3_GROUPS * ns * n, sizeof(size_t));
        xd_require(st != NULL && qu != NULL, "out of memory for counts");
        for (int g = 0; g < XD3_GROUPS; g++) {
            xd_build_t B = { &X, &C, 0, ns, false, false, st + (size_t)g * ns * n, qu + (size_t)g * ns * n, "floats" };
            lgs_session_t S = lgs_session_of(n, xd3_groups[g].k, xd3_groups[g].q, COMP_HASHMAP, xd_build_session);
            S.x = xd3_groups[g].x != 0;
            S.ctx = &B;
            if (lgs_session_run(&S) != 0) return 1;
        }
        for (int a = 0; a < XD3_GROUPS; a++) {
            for (int b = 0; b < XD3_GROUPS; b++) {
                if (a == b || !xd3_inside(a, b)) continue;
                for (size_t i = 0; i < ns; i++) {
                    const size_t *sa = st + ((size_t)a * ns + i) * n, *sb = st + ((size_t)b * ns + i) * n;
                    const size_t *qa = qu + ((size_t)a * ns + i) * n, *qb = qu + ((size_t)b * ns + i) * n;
                    bool ok = true, less = false;
                    for (uint32_t l = 0; l < n; l++) {
                        ok = ok && sb[l] <= sa[l] && qb[l] <= qa[l];
                        less = less || sb[l] < sa[l] || qb[l] < qa[l];
                    }
                    snprintf(X.where, sizeof(X.where), "n = %u, state %zu (%s): G(%u,%u%s) inside G(%u,%u%s)", n, i, C.s[i].family, xd3_groups[a].k,
                             xd3_groups[a].q, xd3_groups[a].x ? ",X" : "", xd3_groups[b].k, xd3_groups[b].q, xd3_groups[b].x ? ",X" : "");
                    (void)xd_check(&X, ok, "the larger group has more nodes at some level");
                    pairs++;
                    strict += ok && less;
                    strict_x += ok && less && !xd3_groups[a].x && xd3_groups[b].x;
                }
            }
        }
        states += ns;
        free(st);
        free(qu);
        xd_corpus_free(&C);
    }
    snprintf(X.where, sizeof(X.where), "over the part");
    (void)xd_check(&X, strict > 0 && strict_x > 0, "no pair of groups told the counts apart");
    char line[400];
    snprintf(line, sizeof(line),
             "xd3: %" PRIu64 " states of M3's corpus on 2 to 4 qubits in %d groups on floats: %" PRIu64 " (state, included pair) at most at every level,"
             " %" PRIu64 " of them fewer somewhere, %" PRIu64 " of those from G(k,q) to a group with X",
             states, XD3_GROUPS, pairs, strict, strict_x);
    xd_line(&X, &c0, &f0, line);
    return X.fails != 0 || X.checks == 0;
}

/* --- xd4 and xd5: from the builders ------------------------------------------------------------------- */

/* Sylvan's BDD of the truth table tt (the oracle's order), variable j for qubit j, by sylvan_makenode on this worker. */
static BDD
xd_bdd(const uint8_t *tt, uint32_t n, uint32_t var, uint64_t off)
{
    if (var == n) return tt[off] ? sylvan_true : sylvan_false;
    const uint64_t half = UINT64_C(1) << (n - 1 - var);
    const BDD lo = xd_bdd(tt, n, var + 1, off), hi = xd_bdd(tt, n, var + 1, off + half);
    return sylvan_makenode(var, lo, hi);
}

/* The doubles of a truth table, for lgo_level_counts. */
static void
xd_tt_doubles(const uint8_t *tt, uint32_t n, lgo_cx *z)
{
    for (uint32_t y = 0; y < (UINT32_C(1) << n); y++) z[y] = lgo_c(tt[y] ? 1.0 : 0.0, 0.0);
}

/* What a session of xd4 or xd5 builds: a Boolean state, as constraints or as a truth table. */
typedef struct {
    xd_run_t *X;
    uint8_t tt[1u << XD_MAX_N];
    int kind;                         /* 0 a random function, 1 a coset of constraints, 2 the constant true */
    uint32_t r, mask[XD_MAX_N];
    uint8_t b[XD_MAX_N];
    bool tower;                       /* xd4: the biased tower too */
    bool obdd;                        /* xd5: against the plain OBDD */
    uint64_t brute, fewer, cosets, towers;
} xd_bool_t;

static const char *const xd_bool_kind[3] = { "a random function", "a CSS coset", "the constant true" };

static int
xd_bool_session(const lgs_session_t *S)
{
    xd_bool_t *D = (xd_bool_t *)S->ctx;
    xd_run_t *X = D->X;
    const uint32_t n = S->n;
    const BDD f = xd_bdd(D->tt, n, 0, 0);
    const LIMDD e = glimdd_from_bdd(f);
    size_t st[XD_MAX_N] = { 0 }, qu[XD_MAX_N] = { 0 };
    (void)limdd_quasi_counts(e, st, qu, n);
    snprintf(X->where, sizeof(X->where), "n = %u, k = %u, q = %u, X%s, %s", n, S->k, S->q, S->l2 ? ", L2" : "", xd_bool_kind[D->kind]);
    if (D->obdd) {
        size_t ost[XD_MAX_N] = { 0 }, oqu[XD_MAX_N] = { 0 };
        uint32_t nn = n;
        (void)lgw_counts(f, n, lgw_bdd_read, &nn, ost, oqu);
        bool ok = true;
        for (uint32_t l = 0; l < n; l++) ok = ok && st[l] <= ost[l] && qu[l] <= oqu[l];
        if (!xd_check(X, ok, "more nodes than the plain OBDD at some level")) {
            fprintf(stderr, "   stored, quasi by level:");
            for (uint32_t l = 0; l < n; l++) fprintf(stderr, " %zu,%zu (OBDD %zu,%zu)", st[l], qu[l], ost[l], oqu[l]);
            fprintf(stderr, "\n");
        }
        D->fewer += ok && xd_total(st, n) + xd_total(qu, n) < xd_total(ost, n) + xd_total(oqu, n);
    }
    if (D->kind == 1) {
        size_t pst[XD_MAX_N] = { 0 }, pqu[XD_MAX_N] = { 0 };
        lgo4_css_counts(n, D->r, D->mask, pst, pqu);
        (void)xd_check(X, xd_levels_eq(st, pst, n) && xd_levels_eq(qu, pqu, n), "a coset's counts are not design 5's (quasi 1; stored 0 exactly where e_i lies in the code)");
        D->cosets++;
    }
    uint64_t bad = 0;
    if (n <= 10 && !xd_check(X, xd_reads_tt(e, n, D->tt, 1.0, &bad), "the state read wrong")) fprintf(stderr, "   at the library's index %" PRIu64 "\n", bad);
    lgo_cx z[LGO_MAX_DIM] = { { 0, 0 } };
    const bool brute = xd_brute_ok(n, S->k, S->q, true);
    if (brute) {
        int bq[LGO_MAX_QUBITS] = { 0 }, bs[LGO_MAX_QUBITS] = { 0 };
        xd_tt_doubles(D->tt, n, z);
        lgo_level_counts((int)n, (int)S->k, (int)S->q, true, z, bq, bs);
        (void)xd_check(X, xd_levels_eq_int(st, bs, n) && xd_levels_eq_int(qu, bq, n), "the counts differ from lgo_level_counts");
        D->brute++;
    }
    if (D->tower) {
        const EVBDD_WGT two = sylvan_get_edge_weight_type() == WGT_QISQ2 ? qisq2_lookup(2, 1, 0, 1, 0, 1, 0, 1) : complex_lookup(2.0, 0.0);
        const LIMDD t = glimdd_tower(NULL, 0, S->q, two);
        size_t tst[XD_MAX_N] = { 0 }, tqu[XD_MAX_N] = { 0 };
        (void)limdd_quasi_counts(t, tst, tqu, n);
        snprintf(X->where, sizeof(X->where), "n = %u, k = %u, q = %u, X, the biased tower", n, S->k, S->q);
        bool one = true;
        for (uint32_t l = 0; l < n; l++) one = one && tst[l] == 1 && tqu[l] == 1;
        (void)xd_check(X, one, "the biased tower has not one node at every level (design 5)");
        if (n <= 10 && !xd_check(X, xd_reads_tt(t, n, NULL, 2.0, &bad), "the tower read wrong")) fprintf(stderr, "   at the library's index %" PRIu64 "\n", bad);
        if (brute) {
            int bq[LGO_MAX_QUBITS] = { 0 }, bs[LGO_MAX_QUBITS] = { 0 };
            for (uint32_t y = 0; y < (UINT32_C(1) << n); y++) z[y] = lgo_c(pow(2.0, (double)__builtin_popcount(y)), 0.0);
            lgo_level_counts((int)n, (int)S->k, (int)S->q, true, z, bq, bs);
            (void)xd_check(X, xd_levels_eq_int(tst, bs, n) && xd_levels_eq_int(tqu, bq, n), "the tower's counts differ from lgo_level_counts");
            D->brute++;
        }
        D->towers++;
    }
    return 0;
}

/* Draws a Boolean state as M3's theory test does (th6_draw, the same draws in the same order); false if it is zero. */
static bool
xd_bool_draw(xd_bool_t *D, uint32_t n, uint64_t *rng)
{
    const uint32_t N = UINT32_C(1) << n;
    bool any = false;
    if (D->kind == 0) {
        static const uint32_t dens[3] = { 20, 4, 2 };
        const uint32_t d = dens[lgc_below(rng, 3)];
        for (uint32_t y = 0; y < N; y++) {
            D->tt[y] = lgc_below(rng, d) == 0;
            any = any || D->tt[y];
        }
        return any;
    }
    D->r = 1 + (uint32_t)lgc_below(rng, n - 1);
    for (uint32_t j = 0; j < D->r; j++) {
        D->mask[j] = 1 + (uint32_t)lgc_below(rng, N - 1);
        D->b[j] = (uint8_t)lgc_below(rng, 2);
    }
    uint64_t size = 0;
    xd_require(lgo4_css_state(n, D->r, D->mask, D->b, D->tt, &size) == 0, "a coset state");
    return size > 0;
}

/*
 * A session of G(k,q,X) for a Boolean state: Sylvan's BDDs, room for them (M3's TH6) and for the stores with X. With
 * X every node's store is read, and on a 0/1 residual of 4 to 8 qubits at k = 2 the diagonal part L(v) has tens of
 * Howell rows, each a body: a random function on 14 qubits at (2,8,X) holds about 3 x 10^5 bodies (measured), so the
 * body table has 2^20 buckets from 9 qubits on, the others 2^17.
 */
static lgs_session_t
xd_bool_session_of(uint32_t n, uint32_t k, uint32_t q, int backend, xd_bool_t *D)
{
    lgs_session_t S = lgs_session_of(n, k, q, backend, xd_bool_session);
    S.x = true;
    S.bdd = true;
    S.sylvan = (size_t)1 << 18;
    S.cache = (size_t)1 << 16;
    if (n >= 9) {
        S.node_t = S.lim_t = S.stab_t = (size_t)1 << 17;
        S.body_t = (size_t)1 << 20;
    }
    S.ctx = D;
    return S;
}

static int
xd4(void)
{
    xd_run_t X;
    xd_run_init(&X, "xd4", UINT64_C(0x7864340000), true);
    uint64_t c0 = 0, f0 = 0;
    static xd_bool_t D;
    static const uint32_t cells[4][2] = { { 0, 1 }, { 0, 2 }, { 1, 2 }, { 0, 4 } };
    const uint32_t cases = xd_full ? 192 : 48;
    uint64_t brute = 0, cosets = 0, towers = 0;
    for (uint32_t it = 0; it < cases; it++) {
        memset(&D, 0, sizeof(D));
        D.X = &X;
        D.kind = 1;
        D.tower = true;
        const uint32_t n = 2 + xd_below(&X, XD_MAX_N - 1), c = it % 4;
        while (!xd_bool_draw(&D, n, &X.rng)) {
        }
        lgs_session_t S = xd_bool_session_of(n, cells[c][0], cells[c][1], QISQ2_MAP, &D);
        if (lgs_session_run(&S) != 0) return 1;
        brute += D.brute;
        cosets += D.cosets;
        towers += D.towers;
    }
    /* A case is enumerated where n <= 5 (n <= 4 at (1,2)), about a quarter of the draws: a seed meets none with
     * probability about 1e-6 (7 of the 48 cases at the default seed). */
    snprintf(X.where, sizeof(X.where), "over the part");
    (void)xd_check(&X, brute > 0, "no case was compared with lgo_level_counts");
    char line[400];
    snprintf(line, sizeof(line),
             "xd4: %" PRIu64 " CSS cosets by glimdd_from_bdd and %" PRIu64 " biased towers by glimdd_tower on 2 to %u qubits in G(k,q,X) at (k,q) ="
             " (0,1), (0,2), (1,2) and (0,4): design 5's counts, the states up to 10 qubits; %" PRIu64 " against lgo_level_counts",
             cosets, towers, XD_MAX_N, brute);
    xd_line(&X, &c0, &f0, line);
    return X.fails != 0 || X.checks == 0;
}

static int
xd5(void)
{
    xd_run_t X;
    xd_run_init(&X, "xd5", 0, false);
    uint64_t c0 = 0, f0 = 0;
    static xd_bool_t D;
    /* M3's TH6: its seed and its draws, the second fifth under L2 on floats. */
    uint64_t rng = UINT64_C(0x74683620);
    const uint32_t cases = xd_full ? 400 : 100;
    static const uint32_t qs[4] = { 2, 3, 4, 8 };
    uint64_t built = 0, l2 = 0, brute = 0, fewer = 0, cosets = 0;
    for (uint32_t it = 0; it < cases + cases / 5; it++) {
        const bool under_l2 = it >= cases;
        memset(&D, 0, sizeof(D));
        D.X = &X;
        D.obdd = true;
        const uint32_t n = 2 + (uint32_t)lgc_below(&rng, under_l2 ? 9 : XD_MAX_N - 1);
        D.kind = (int)(it % 2);
        if (!xd_bool_draw(&D, n, &rng)) continue;
        const uint32_t k = (uint32_t)lgc_below(&rng, 3), q = qs[lgc_below(&rng, 4)];
        lgs_session_t S = xd_bool_session_of(n, k, q, under_l2 || 8 % q != 0 ? COMP_HASHMAP : QISQ2_MAP, &D);
        S.l2 = under_l2;
        if (lgs_session_run(&S) != 0) return 1;
        built++;
        l2 += under_l2;
        brute += D.brute;
        fewer += D.fewer;
        cosets += D.cosets;
    }
    /* The constant true, as M3's TH6 has it after the draws, with and without L2. */
    static const uint32_t true_cells[4][3] = { { 1, 0, 2 }, { 2, 1, 4 }, { 5, 0, 3 }, { 10, 1, 8 } };
    for (uint32_t i = 0; i < 8; i++) {
        const bool under_l2 = i >= 4;
        memset(&D, 0, sizeof(D));
        D.X = &X;
        D.obdd = true;
        D.kind = 2;
        const uint32_t n = true_cells[i % 4][0], k = true_cells[i % 4][1], q = true_cells[i % 4][2];
        memset(D.tt, 1, (size_t)1 << n);
        lgs_session_t S = xd_bool_session_of(n, k, q, under_l2 || 8 % q != 0 ? COMP_HASHMAP : QISQ2_MAP, &D);
        S.l2 = under_l2;
        if (lgs_session_run(&S) != 0) return 1;
        built++;
        l2 += under_l2;
        brute += D.brute;
    }
    snprintf(X.where, sizeof(X.where), "over the part");
    (void)xd_check(&X, fewer > 0, "no Boolean state had fewer nodes with X than its OBDD");
    (void)xd_check(&X, brute > 0, "no state was compared with lgo_level_counts");
    char line[400];
    snprintf(line, sizeof(line),
             "xd5: %" PRIu64 " Boolean states of M3's TH6 (%" PRIu64 " under L2, %" PRIu64 " CSS cosets, the constant true) by glimdd_from_bdd with X:"
             " counts at most the OBDD's, %" PRIu64 " with fewer; the cosets' counts design 5's; %" PRIu64 " against lgo_level_counts",
             built, l2, cosets, fewer, brute);
    xd_line(&X, &c0, &f0, line);
    return X.fails != 0 || X.checks == 0;
}

/* --- main ---------------------------------------------------------------------------------------------- */

static uint32_t
xd_failed(const char *part)
{
    fprintf(stderr, "test_limdd_gen_xdiff: %s failed\n", part);
    return 1;
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_xdiff")) return 1;
    if (xd_env()) return 1;
    printf("test_limdd_gen_xdiff: parts xd1 to xd5 of design 7.1, step U7%s\n", xd_full ? ", at full scale" : "");
    uint32_t failed = 0;
    if (lgs_part("xd1") && xd1()) failed += xd_failed("xd1");
    if (lgs_part("xd2") && xd2()) failed += xd_failed("xd2");
    if (lgs_part("xd3") && xd3()) failed += xd_failed("xd3");
    if (lgs_part("xd4") && xd4()) failed += xd_failed("xd4");
    if (lgs_part("xd5") && xd5()) failed += xd_failed("xd5");
    if (failed != 0) {
        fprintf(stderr, "test_limdd_gen_xdiff: %u of the parts asked for failed\n", failed);
        return 1;
    }
    return 0;
}
