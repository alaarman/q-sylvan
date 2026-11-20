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
 * The canonical form of the generalised LIMDD (arXiv 2609.35271) with X in its group, G(k,q,X):
 * MakeEdge with X, R4X through it, the root edge with fibres and the reading of a diagram, against
 * brute force, dense vectors and the fixtures of benchmark/glimdd/gen_m4_fixtures.py
 * (limdd_gen_m4_fixtures.h).
 *
 * The parts are design_m4.md 7.1's XC1 to XC14; step U6 lands those of MakeEdge with X, step U7 those of reading and
 * the other builders (design 8):
 *   xc1   (a) nodes MakeEdge makes at the top of random children built by MakeEdge, under random labels with
 *         X-parts, in both orders and with one target: the node's high label is the least of the brute-force class
 *         of its own children with its high label, the twisted coset with it (lgo_class_brute); (b) the paper
 *         issues' regressions of design 1.9 and 7.6, built by hand below the top call: exa:prop14-fails (b) and (c),
 *         exa:omega2q (a) and (c) (exact at q = 2; floats at q = 4 and q = 8; in (c) the second state over the same
 *         child, L1 = w_4q^3 X, reaches the first state's target by the twisted run), issue 9, and ME2's dead low branch.
 *   xc2   on xc1's stream: a call skips iff its state is skippable (lgo_skippable); the edge denotes the input
 *         (prop:deposit, on dense vectors); with one target the twisted route rebuilt by hand, X_var (I (x) B) on
 *         MakeEdge of (I, B^-1 A), gives the same edge (lem:noswap, rem:makeedge (6)).
 *   xc3   glimdd_edge_canonical: lgm4_edge's records on each cell's list built by hand; (b) on library nodes read at
 *         every affordable level from their own up, and on their children read at their own level and at each level
 *         above it up to the node's (lifted reads, an edge that skips levels), under random labels: the label the
 *         least of h Stab(lift t) by brute force, and no X on a level the edge skips (lem:xzero).
 *   xc4   (a) MakeEdge on unreduced labels with X-parts over pools with dead edges, both orders of the children:
 *         the state on dense vectors, and on exact weights the edge of the direct build of the same amplitudes
 *         by handle (thm:canon (d)); (b) lgm4_mk's records by design 7.11 rule 2, in builds (A) and (B); (c) the word
 *         ME7 gives a node: TBX4's rows B, C, D, K and K4 of design 1.9 built by hand below the top call, which is
 *         MakeEdge on one target, each node its row's word, TBX's word of its own edges and the node a list built
 *         by hand with that word makes.
 *   xc5   pools: equal states equal edges (BD1 and the direct build), one target iff lgo_equiv, the rebuild of
 *         h phi under a random LIM h with an X-part on phi's target with h A reduced; every node reached not
 *         skippable, no two equal edges, no zero low edge, its low target not after its high one (R2).
 * Every node the library makes and a part meets (xc4 (a), (b), xc5, xc6 (b), xc7) carries TBX's word of its own two
 * edges, bit 63 KT_0 and rho of it: the premise of design 7.11 rule 1 that a list built by hand with the records' words
 * and MakeEdge share one table.
 *   xc6   (a) per-level counts = lgo_level_counts on the grid of design 7.3; (b) lgm4_state's records by rule 3, in
 *         builds (A) and (B).
 *   xc7   the oracles of xc1 to xc6 on every vector of the alphabets: n = 1 on AL12, n = 2 on {0, 1, -1, i}, n = 3
 *         on {0, 1, -1}; n = 4 on {0, 1} at full scale.
 *   xc8   floats: the noise arms of milestone M3 (unit, modulus 2) on cells with X, a base state a session.
 *   xc9   L2 with X on floats: the counts of low normalisation, every node of norm 1, the root's |scalar| the
 *         norm, no node with a zero low edge.
 *   xc10  (U7) RD1 to RD4 against dense vectors, the levels an edge skips included: the pools by MakeEdge, their
 *         roots under random LIMs with X-parts, as given and by SN, every node under random labels with X-parts at its
 *         own level and above; towers (BD2), IQP edges (BD3) and BD4 with X, each the direct build of its amplitudes;
 *         the pools under L2 on floats. The flips met on a node, on a skipped level and in RD4's answer must occur.
 *   xc11  every counter of design 7.8 nonzero on the default grid.
 *   xc13  (U7) macOS only: after a warm-up and a cleared operation cache, MakeEdge, R4X, NodeStab, ST3X with ST2X,
 *         SN, RD and BD1 to BD4 on sessions with X write no word of the image's writable segments (D90).
 *   xc14  forked children: glimdd_edge_canonical, glimdd_makeedge and BD1 (U6), glimdd_prob_qubit_one, glimdd_tower,
 *         glimdd_iqp_edge and glimdd_from_bdd (U7) in sessions with X come back, exit 0 and silent (the inversion of
 *         milestone M3's refusals); the stab table filled by lifts alone (of basis states; and of products of |0> and
 *         |+>, each lift's fibre list walked) and by NodeStab's stores, the body table by fibre bodies, one worker and
 *         4096 buckets each: exit 1 with M2's message.
 * XC12 is a later step's (U8).
 *
 * R2'S NODE ORDER (design 7.11). R2 orients a node with two node children by their indices, which follow creation
 * order only within one task on a fresh table, so no part compares a label, an edge, a root or a store that the
 * order decides with a value fixed in advance or from another run. Brute force reads the library's own nodes and
 * labels, whatever their orientation (rule 6: xc1 (a), xc2, xc3 (b), xc5, xc6 (a), xc7, xc10). Literal rows are built by hand
 * below the top call (rule 4: xc1 (b), xc4 (c)); where the top call has two node targets (exa:omega2q (a)) only what no
 * orientation changes is asserted, and the roots for the decision the row reads: each the least of its coset under
 * the store of the node made, by brute force, whichever way R2 put the node, and design 1.9's literal roots where the
 * node's low child is the one design 1.9 has low. The fixtures' lists are built by hand
 * with the records' words, in one task of a fresh session on 1 Lace worker (rule 1: xc3 (a), xc4 (b), xc6 (b)): build
 * (A) in list order, build (B) deepest var first and within a var in reverse list order; lgm4_mk's outcome is taken
 * by the library's own decision (rule 2) and lgm4_state's root edge by handle if the build met list nodes only,
 * else by the store key of design 6 (rule 3). Equal states give equal edges only within one session (xc4 (a), xc5,
 * xc7), and across sessions only counts, amplitudes and store keys are compared (xc8, rule 5). xc10 counts the flips its
 * reads meet, which follow the labels R2's order decides, on a line of its own; xc13 compares a session with itself.
 *
 * The note's labels, by design 7.2: lem:phases with X and exa:prop14-fails (b), (c) (xc1); prop:class's twisted
 * coset, lem:normal (ii), lem:scalars with X and exa:omega2q (xc1); lem:xzero, lem:noswap, def:snf with X (xc2,
 * xc3); rem:makeedge (1), (6), rem:order, lem:sametarget (xc4, xc5); thm:canon and prop:counts with X (xc5 to xc7);
 * issue 5 (App. C), the amplitude with X, and lem:split with X (xc10).
 *
 * A fixture record that names a target off its cell's list fails by name and is not read further, so the part's
 * count of records read falls short of the fixtures' and its count assert fails too (design 7's convention (b)).
 *
 * GLIMDD_TEST_WORKERS (1 to 8) is the Lace workers of the sessions of xc1 (a), xc2, xc3 (b), xc4 (a), xc5, xc6 (a), xc7,
 * xc8, xc9, xc10 and xc11, whose work runs on one worker; the sessions that read the fixtures (xc3 (a), xc4 (b), xc6 (b)),
 * the literal rows (xc1 (b), xc4 (c)), xc13's sessions and xc14's children run on one. GLIMDD_TEST_PARTS runs the parts it names;
 * GLIMDD_TEST_SEED moves the seeds and GLIMDD_TEST_SCALE=full widens xc7 (design 7's conventions). A part that fails
 * does not stop the run: every part asked for runs to its own verdict (xc3, for one, runs the stream and the fixtures),
 * and the run fails at the end.
 */

#include <inttypes.h>
#include <math.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#if defined(__APPLE__)
#include <dlfcn.h>
#include <mach-o/dyld.h>
#include <mach-o/loader.h>
#endif

#include <lace.h>
#include <sylvan.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_gf2.h"
#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_ops.h"
#include "qsylvan_glimdd_r4x.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_glimdd_xstab.h"
#include "qsylvan_limdd_inspect.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_m4_fixtures.h"
#include "limdd_gen_oracle_m4.h"
#include "limdd_gen_session.h"

/* --- What a part counts, and how it fails ------------------------------------------------------------ */

/* The failures a part names on stderr before it only counts them. */
#define XC_SHOWN 20

typedef struct {
    const char *part;
    uint64_t rng;
    uint64_t checks, fails;
    char where[240];
} xc_run_t;

static uint64_t
xc_rand(xc_run_t *X)
{
    uint64_t z = (X->rng += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

static uint32_t
xc_below(xc_run_t *X, uint32_t n)
{
    return n == 0 ? 0 : (uint32_t)(xc_rand(X) % n);
}

static bool
xc_check(xc_run_t *X, bool ok, const char *what)
{
    X->checks++;
    if (ok) return true;
    if (X->fails < XC_SHOWN) fprintf(stderr, "%s: %s: %s\n", X->part, X->where, what);
    X->fails++;
    return false;
}

/* The part's line: what it ran, its checks and failures since the last line. */
static void
xc_line(xc_run_t *X, uint64_t *checks, uint64_t *fails, const char *line)
{
    printf("%s; %" PRIu64 " checks, %" PRIu64 " failed\n", line, X->checks - *checks, X->fails - *fails);
    *checks = X->checks;
    *fails = X->fails;
}

/* A precondition of the test's own code, where no status can be returned: stops the run with a message. */
static void
xc_require(bool ok, const char *what)
{
    if (ok) return;
    fprintf(stderr, "test_limdd_gen_xcanon: %s\n", what);
    exit(1);
}

/* GLIMDD_TEST_SEED, mixed into every part's seed, and GLIMDD_TEST_SCALE=full. */
static uint64_t xc_seed_env = 0;
static bool xc_full = false;

static int
xc_env(void)
{
    const char *s = getenv("GLIMDD_TEST_SEED");
    if (s != NULL) {
        char *end = NULL;
        xc_seed_env = strtoull(s, &end, 0);
        if (*s == '\0' || *end != '\0') {
            fprintf(stderr, "GLIMDD_TEST_SEED takes a number, not %s\n", s);
            return 1;
        }
    }
    const char *f = getenv("GLIMDD_TEST_SCALE");
    xc_full = f != NULL && strcmp(f, "full") == 0;
    return 0;
}

static void
xc_run_init(xc_run_t *X, const char *part, uint64_t seed)
{
    memset(X, 0, sizeof(*X));
    X->part = part;
    X->rng = seed ^ (xc_seed_env * UINT64_C(0xD1B54A32D192ED03));
}

/* --- The grid of design 7.3 ------------------------------------------------------------------------------ */

typedef struct {
    uint32_t n, k, q;
} xc_cell_t;

static const xc_cell_t xc_cells[] = {
    { 4, 0, 1 }, { 4, 1, 1 }, { 4, 2, 1 }, { 4, 3, 1 }, { 4, 0, 2 }, { 4, 1, 2 }, { 4, 2, 2 }, { 4, 3, 2 }, { 4, 0, 4 },
    { 4, 1, 4 }, { 3, 0, 3 }, { 3, 1, 3 }, { 3, 2, 3 }, { 3, 0, 8 }, { 3, 1, 8 }, { 3, 2, 8 }, { 3, 0, 6 }, { 3, 1, 6 },
};
#define XC_NCELL ((uint32_t)(sizeof(xc_cells) / sizeof(xc_cells[0])))

/* Exact weights where q divides 8, floats otherwise (design 0.6). */
static int
xc_backend(uint32_t q)
{
    return 8 % q == 0 ? QISQ2_MAP : COMP_HASHMAP;
}

/* How many elements, up to a phase, the group with X on m qubits has for k and q; saturated. */
static uint64_t
xc_gsize(uint32_t m, uint32_t k, uint32_t q)
{
    if (m == 0) return 1;
    if (m > LGO_MAX_QUBITS) return UINT64_MAX;
    lgo_group_t G;
    lgo_group_init(&G, (int)m, (int)k, (int)q, true);
    return G.keyable ? G.size : UINT64_MAX;
}

/* --- Amplitudes ------------------------------------------------------------------------------------------- */

/* An amplitude (a + b sqrt2 + i (c + d sqrt2)) / den, in Q(zeta_8): exact on qisq2, a float elsewhere. */
typedef struct {
    int8_t a, b, c, d;
    uint8_t den;
} xc_amp_t;

/* AL12: 0, 1, -1, i, -i, 2, w_8, w_8^3, 1 + i, 1/2, 2i, 3 - i. */
static const xc_amp_t xc_al12[12] = {
    { 0, 0, 0, 0, 1 }, { 1, 0, 0, 0, 1 }, { -1, 0, 0, 0, 1 }, { 0, 0, 1, 0, 1 }, { 0, 0, -1, 0, 1 }, { 2, 0, 0, 0, 1 },
    { 0, 1, 0, 1, 2 }, { 0, -1, 0, 1, 2 }, { 1, 0, 1, 0, 1 }, { 1, 0, 0, 0, 2 }, { 0, 0, 2, 0, 1 }, { 3, 0, -1, 0, 1 },
};

/* The powers of w_8, exactly. */
static const xc_amp_t xc_w8[8] = {
    { 1, 0, 0, 0, 1 }, { 0, 1, 0, 1, 2 }, { 0, 0, 1, 0, 1 }, { 0, -1, 0, 1, 2 },
    { -1, 0, 0, 0, 1 }, { 0, -1, 0, -1, 2 }, { 0, 0, -1, 0, 1 }, { 0, 1, 0, -1, 2 },
};

static lgo_cx
xc_amp_value(xc_amp_t z)
{
    const double r2 = sqrt(2.0), den = (double)z.den;
    return lgo_c(((double)z.a + (double)z.b * r2) / den, ((double)z.c + (double)z.d * r2) / den);
}

static bool
xc_amp_is_zero(xc_amp_t z)
{
    return z.a == 0 && z.b == 0 && z.c == 0 && z.d == 0;
}

/* The session's weight of z: exact on qisq2. */
static EVBDD_WGT
xc_amp_weight(xc_amp_t z)
{
    if (xc_amp_is_zero(z)) return EVBDD_ZERO;
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        const unsigned long den = z.den;
        return qisq2_lookup(z.a, den, z.b, den, z.c, den, z.d, den);
    }
    const lgo_cx v = xc_amp_value(z);
    return complex_lookup(v.re, v.im);
}

/* The weight of c w_N^j: exact on qisq2 where N divides 8, a float otherwise. */
static EVBDD_WGT
xc_root_weight(xc_amp_t c, uint32_t N, uint32_t j)
{
    j %= N;
    if (sylvan_get_edge_weight_type() == WGT_QISQ2 && 8 % N == 0) return wgt_mul(xc_amp_weight(c), xc_amp_weight(xc_w8[j * (8 / N)]));
    const lgo_cx z = lgo_cmul(xc_amp_value(c), lgo_omega((long)N, (long)j));
    return complex_lookup(z.re, z.im);
}

/* --- Labels, and the oracle's view of them ------------------------------------------------------------------ */

/*
 * A label read at level: the scalar lam, the digit d[c] on the library's column c of the level (any may be 0) and the
 * flips of the library mask x (bit j qubit j). Only the nonzero digits go into the label.
 */
static LIMDD_LIM
xc_label(uint32_t level, const glimdd_xmask_t *x, const glimdd_dig_t *d, EVBDD_WGT lam)
{
    const uint32_t M = glimdd_level_M(level);
    uint64_t key[LGO_MAX_SETS * 4] = { 0 };
    glimdd_dig_t dig[LGO_MAX_SETS * 4] = { 0 };
    uint32_t nd = 0;
    for (uint32_t c = 0; c < M; c++) {
        if (d == NULL || d[c] == 0) continue;
        glimdd_set_t a;
        glimdd_col_set(level, c, &a);
        key[nd] = glimdd_set_skey(&a);
        dig[nd] = d[c];
        nd++;
    }
    glimdd_xmask_t none;
    memset(&none, 0, sizeof(none));
    return glimdd_lim_make(x == NULL ? &none : x, nd, key, dig, lam);
}

/*
 * A label on the qubits of a literal row, read at level: its X-part a mask of qubits (bit j qubit j), and digits on
 * sets given as masks of qubits (bit j qubit j), each set of at most k + 1 qubits at or below level.
 */
typedef struct {
    uint32_t set;
    uint8_t dig;
} xc_sdig_t;

static LIMDD_LIM
xc_label_sets(uint32_t xbits, uint32_t nd, const xc_sdig_t *sd, EVBDD_WGT lam)
{
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    for (uint32_t j = 0; j < 32; j++)
        if ((xbits >> j) & 1u) glimdd_xmask_flip(&x, j);
    uint64_t key[8] = { 0 };
    glimdd_dig_t dig[8] = { 0 };
    xc_require(nd <= 8, "xc_label_sets: more than 8 digits");
    for (uint32_t i = 0; i < nd; i++) {
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        for (uint32_t j = 0; j < 32; j++)
            if ((sd[i].set >> j) & 1u) a.a[a.r++] = (uint8_t)j;
        key[i] = glimdd_set_skey(&a);
        dig[i] = sd[i].dig;
    }
    return glimdd_lim_make(&x, nd, key, dig, lam);
}

/* A random label at level: an X-part on the level's qubits, digits on its columns, a scalar of the alphabet's units. */
static LIMDD_LIM
xc_rand_label(xc_run_t *X, uint32_t level, bool with_x)
{
    const uint32_t n = glimdd_sets_n(), M = glimdd_level_M(level), q = glimdd_session.q;
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    if (with_x)
        for (uint32_t j = level; j < n; j++)
            if (xc_rand(X) & 1) glimdd_xmask_flip(&x, j);
    glimdd_dig_t d[LGO_MAX_SETS * 4] = { 0 };
    for (uint32_t c = 0; c < M && c < LGO_MAX_SETS * 4; c++) d[c] = (glimdd_dig_t)xc_below(X, q);
    static const uint8_t units[6] = { 1, 2, 3, 4, 5, 6 };
    xc_amp_t s = xc_al12[units[xc_below(X, 6)]];
    if (xc_below(X, 4) == 0) s = xc_al12[11];
    return xc_label(level, &x, d, xc_amp_weight(s));
}

/* The oracle's group of the qubits at and below level, and the oracle's set of each library column there. */
typedef struct {
    lgo_group_t G;
    int col[LGO_MAX_SETS];
} xc_og_t;

static int
xc_og(uint32_t level, xc_og_t *O)
{
    const uint32_t n = glimdd_sets_n();
    lgo_group_init(&O->G, (int)(n - level), (int)glimdd_session.k, (int)glimdd_session.q, true);
    return lgo4_cols(&O->G, level, O->col);
}

/* The state of the edge e read at level, 2^(n - level) amplitudes in the oracle's order. On a worker. */
static void
xc_state(LIMDD e, uint32_t level, lgo_cx *out)
{
    const uint32_t n = glimdd_sets_n(), N = UINT32_C(1) << (n - level);
    for (uint32_t y = 0; y < N; y++) out[y] = lgs_amp(e, n, y);
}

/* Whether two vectors agree, relative to the larger norm. */
static bool
xc_veq(const lgo_cx *a, const lgo_cx *b, uint32_t N)
{
    const double s = fmax(1.0, fmax(lgo_vnorm(a, N), lgo_vnorm(b, N)));
    return lgo_vequal(a, b, N, 1e-9 * s);
}

/* l (x) c for a label l and an edge c, both read at one level: the zero edge where either is zero. */
static LIMDD
xc_times(LIMDD_LIM l, LIMDD c)
{
    if (limdd_edge_is_zero(c) || l == LIMDD_LIM_ZERO) return limdd_zero_edge();
    const LIMDD_LIM m = limdd_group->mul(l, limdd_label(c));
    return m == LIMDD_LIM_ZERO ? limdd_zero_edge() : limdd_bundle(m, limdd_target(c));
}

/* Whether two edges are one: by handle on exact weights, by target and label up to the float band on floats. */
static bool
xc_same_edge(LIMDD a, LIMDD b)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) return a == b;
    if (limdd_edge_is_zero(a) || limdd_edge_is_zero(b)) return limdd_edge_is_zero(a) && limdd_edge_is_zero(b);
    return limdd_target(a) == limdd_target(b) && limdd_group->cmp(limdd_label(a), limdd_label(b)) == 0;
}

/* Whether the label l, read at level, has a bit flip on one of the qubits level .. upto - 1 (lem:xzero). */
static bool
xc_x_on(LIMDD_LIM l, uint32_t level, uint32_t upto)
{
    glimdd_xmask_t x;
    glimdd_lim_xmask(l, &x);
    for (uint32_t j = level; j < upto; j++)
        if (glimdd_xmask_has(&x, j)) return true;
    return false;
}

/* --- One MakeEdge, and the class it ends in ---------------------------------------------------------------- */

/* The classes, numbered as LGM4_ME_*: two targets with or without the swap, one target with or without the twisted win. */
static const char *const xc_class_name[9] = { "ME1 (zero)",   "ME2 (dead low)", "ME2 (dead high)", "ME3 (equal)", "ME6 (skip)",
                                              "ME7 (node)",   "ME7 (node, R2's swap)", "ME7 (one target)",
                                              "ME7 (one target, the twisted win)" };

/* The calling worker's own counter blocks: zeros before its first count. */
static glimdd_stats_t
xc_own(void)
{
    glimdd_stats_t s;
    if (glimdd_tls_block == NULL) memset(&s, 0, sizeof(s));
    else s = glimdd_tls_block->stats;
    return s;
}

static glimdd_xstats_t
xc_xown(void)
{
    glimdd_xstats_t s;
    if (glimdd_xtls_block == NULL) memset(&s, 0, sizeof(s));
    else s = glimdd_xtls_block->stats;
    return s;
}

/*
 * One MakeEdge and its class, read from the calling worker's own counter blocks before and after the call
 * (design 7.11 rule 2): makeedge once and exactly one of milestone M3's zero, dead_low, dead_high, equal, skip and
 * node; with node, twisted_run tells one target from two, twisted_wins the twisted win, swap R2's swap. MakeEdge
 * makes no Lace call, so the call is the calling worker's alone. A count that is not one step stops the run.
 */
static LIMDD
xc_makeedge(uint32_t var, LIMDD low, LIMDD high, int *cls)
{
    const glimdd_stats_t a = xc_own();
    const glimdd_xstats_t xa = xc_xown();
    const LIMDD e = glimdd_makeedge(var, low, high);
    const glimdd_stats_t b = xc_own();
    const glimdd_xstats_t xb = xc_xown();
    const uint64_t d[6] = { b.zero - a.zero, b.dead_low - a.dead_low, b.dead_high - a.dead_high, b.equal - a.equal, b.skip - a.skip,
                            b.node - a.node };
    const uint64_t sw = xb.swap - xa.swap, tr = xb.twisted_run - xa.twisted_run, tw = xb.twisted_wins - xa.twisted_wins;
    int st = -1;
    uint64_t moved = 0;
    for (int i = 0; i < 6; i++) {
        if (d[i] != 0) st = i;
        moved += d[i];
    }
    if (b.makeedge != a.makeedge + 1 || moved != 1 || sw > 1 || tr > 1 || tw > tr || (sw != 0 && tr != 0) ||
        (st != LGM4_ME_NODE && (tr != 0 || tw != 0)) || (sw != 0 && st != LGM4_ME_NODE) ||
        b.me5_nostore != a.me5_nostore || b.r4_miss != a.r4_miss) {
        fprintf(stderr, "xc_makeedge: one call counted makeedge %" PRIu64 " times, %" PRIu64 " steps, swap %" PRIu64 ", twisted_run %" PRIu64
                        ", twisted_wins %" PRIu64 ", me5_nostore %" PRIu64 " and r4_miss %" PRIu64 "\n",
                b.makeedge - a.makeedge, moved, sw, tr, tw, b.me5_nostore - a.me5_nostore, b.r4_miss - a.r4_miss);
        exit(1);
    }
    if (st == LGM4_ME_NODE) st = tr != 0 ? (tw != 0 ? LGM4_ME_TWIST : LGM4_ME_SAME) : (sw != 0 ? LGM4_ME_SWAP : LGM4_ME_NODE);
    *cls = st;
    return e;
}

/* The class of lgm4_state's dec: the swap folded into NODE, the twisted win into SAME. */
static int
xc_fold(int cls)
{
    return cls == LGM4_ME_SWAP ? LGM4_ME_NODE : cls == LGM4_ME_TWIST ? LGM4_ME_SAME : cls;
}

/*
 * Whether the node t carries the word ME7 must give it (design 1.1, 2.7): TBX's word of its own two edges, which
 * glimdd_tflags returns with X, and bit 63 KT_0 and rho of that word. Order-free: it reads the node's own edges as
 * stored, whichever way R2 put them, and TBX reads its two children alike.
 */
static bool
xc_word_is_tbx(LIMDD_TARG t)
{
    if (t == LIMDD_TERMINAL) return true;
    const uint32_t w = glimdd_tflags(limdd_node_var(t), limdd_node_low(t), limdd_node_high(t));
    const bool tt = (w & 1u) != 0 && ((w >> (glimdd_session.k + 1)) & 1u) != 0;
    return limdd_node_flags(t) == w && limdd_node_stab_is_trivial(t) == tt;
}

/*
 * The direct build: the edge read at level of the amplitudes w of the qubits level .. n - 1 (the oracle's order, the
 * prefix y of the bits above them), one MakeEdge per prefix, low half first; the class of each call into
 * cls[(2^(level - from)) - 1 + y] where cls is not NULL, from the level the build started at. On the calling worker.
 */
static LIMDD
xc_direct(const EVBDD_WGT *w, uint32_t from, uint32_t level, uint64_t y, uint8_t *cls)
{
    const uint32_t n = glimdd_sets_n();
    if (level == n) return w[y] == EVBDD_ZERO ? limdd_zero_edge() : limdd_bundle(glimdd_lim_scalar(w[y]), LIMDD_TERMINAL);
    const LIMDD lo = xc_direct(w, from, level + 1, 2 * y, cls), hi = xc_direct(w, from, level + 1, 2 * y + 1, cls);
    int c = -1;
    const LIMDD e = xc_makeedge(level, lo, hi, &c);
    if (cls != NULL) cls[(UINT64_C(1) << (level - from)) - 1 + y] = (uint8_t)c;
    return e;
}

/* BD1 on weights in the oracle's order: its callback turns the library's basis word round. */
typedef struct {
    const EVBDD_WGT *w;
    uint32_t n;
} xc_amps_t;

static EVBDD_WGT
xc_amp_fn(uint64_t y, void *ctx)
{
    const xc_amps_t *A = (const xc_amps_t *)ctx;
    return A->w[lgs_rev(y, A->n)];
}

/* BD1 from a worker: RUN of the task runs it there. */
static LIMDD
xc_bd1(const EVBDD_WGT *w)
{
    xc_amps_t A = { w, glimdd_sets_n() };
    return glimdd_from_amps(xc_amp_fn, &A);
}

/* --- Walks over the nodes a state reaches (design 7's convention (f): every walk returns a status) ----------------- */

#define XC_WALK_MAX 4096

typedef struct {
    uint32_t n;
    LIMDD_TARG t[XC_WALK_MAX];
} xc_walk_t;

static int
xc_walk_node(xc_walk_t *W, LIMDD_TARG t)
{
    if (t == LIMDD_TERMINAL) return 0;
    for (uint32_t i = 0; i < W->n; i++)
        if (W->t[i] == t) return 0;
    if (W->n == XC_WALK_MAX) {
        fprintf(stderr, "xc_walk: more than %d nodes\n", XC_WALK_MAX);
        return 1;
    }
    W->t[W->n++] = t;
    const LIMDD lo = limdd_node_low(t), hi = limdd_node_high(t);
    if (!limdd_edge_is_zero(lo) && xc_walk_node(W, limdd_target(lo))) return 1;
    if (!limdd_edge_is_zero(hi) && xc_walk_node(W, limdd_target(hi))) return 1;
    return 0;
}

/* The nodes e reaches, into W (emptied first). 1 if there are too many. */
static int
xc_walk(LIMDD e, xc_walk_t *W)
{
    W->n = 0;
    if (limdd_edge_is_zero(e)) return 0;
    return xc_walk_node(W, limdd_target(e));
}

/* --- The store key of design 6 ----------------------------------------------------------------------------- */

/*
 * The key of the store h read at level: the level, R's reduced echelon basis, and L's profile, for each Howell row
 * its pivot column and the order q / gcd(pivot, q) of its pivot entry. A conjugation of the store by a LIM, which is
 * what another orientation of a node does to it, keeps all three (design 6). Hashed into one word.
 */
static uint64_t
xc_store_key(uint64_t h, uint32_t level)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xdata_t S = glimdd_xdata_load(h, level);
    uint64_t k = lgs_hash(UINT64_C(0x53544b59), level);
    k = lgs_hash(k, S.t);
    for (uint32_t i = 0; i < S.t; i++)
        for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++) k = lgs_hash(k, S.R[i].w[w]);
    glimdd_mat_find_pivots(&S.L);
    k = lgs_hash(k, S.L.nrows);
    const uint32_t q = glimdd_session.q;
    for (uint32_t r = 0; r < S.L.nrows; r++) {
        const uint32_t c = S.L.piv[r];
        const uint32_t v = glimdd_mat_row(&S.L, r)[c];
        k = lgs_hash(lgs_hash(k, c), q / zn_gcd(v, q));
    }
    glimdd_scratch_close(f);
    return k;
}

/* The keys of the stores of the nodes W holds, sorted. */
static int
xc_key_cmp(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return x < y ? -1 : x > y ? 1 : 0;
}

static void
xc_walk_keys(const xc_walk_t *W, uint64_t *keys)
{
    for (uint32_t i = 0; i < W->n; i++) keys[i] = xc_store_key(glimdd_node_stab(W->t[i]), limdd_node_var(W->t[i]));
    qsort(keys, W->n, sizeof(uint64_t), xc_key_cmp);
}

/* --- The fixtures: weights, labels, stores, and each cell's list built by hand (design 7.11 rule 1) ----------------- */

#define XC_FIX_MAX_NODES 128            /* the most nodes of one fixture cell (100) */

/* The fixtures' weight wi as a complex number. */
static lgo_cx
xc_fix_wvalue(uint16_t wi)
{
    const lgm4_w_t *w = &lgm4_w[wi];
    const double r2 = sqrt(2.0), den = (double)w->den;
    const lgo_cx z = lgo_c(((double)w->a + (double)w->b * r2) / den, ((double)w->c + (double)w->d * r2) / den);
    return lgo_cmul(z, lgo_omega(3, (long)w->t));
}

/* The fixtures' weight wi in the session's table: exact on qisq2, where t is 0, else a float. */
static EVBDD_WGT
xc_fix_weight(uint16_t wi)
{
    const lgm4_w_t *w = &lgm4_w[wi];
    if (wi == 0) return EVBDD_ZERO;
    if (sylvan_get_edge_weight_type() == WGT_QISQ2 && w->t == 0) {
        const unsigned long den = (unsigned long)w->den;
        return qisq2_lookup((long)w->a, den, (long)w->b, den, (long)w->c, den, (long)w->d, den);
    }
    const lgo_cx z = xc_fix_wvalue(wi);
    return complex_lookup(z.re, z.im);
}

/* The fixtures' sets at level, in their order (15), local qubit i the session's level + i. Returns M. */
static uint32_t
xc_fix_sets(uint32_t n, uint32_t k, uint32_t level, glimdd_set_t *set)
{
    const uint32_t m = n - level, top = k + 1 < m ? k + 1 : m;
    uint32_t M = 0;
    for (uint32_t ar = top; ar >= 1; ar--) {
        uint32_t c[GLIMDD_SET_MAX];
        for (uint32_t i = 0; i < ar; i++) c[i] = i;
        for (;;) {
            memset(&set[M], 0, sizeof(set[M]));
            set[M].r = (uint8_t)ar;
            for (uint32_t i = 0; i < ar; i++) set[M].a[i] = (uint8_t)(level + c[i]);
            M++;
            uint32_t i = ar;
            while (i > 0 && c[i - 1] == m - ar + i - 1) i--;
            if (i == 0) break;
            c[i - 1]++;
            for (uint32_t j = i; j < ar; j++) c[j] = c[j - 1] + 1;
        }
    }
    return M;
}

/* The library's mask of a fixture X-part on the m qubits below level: local qubit i at bit m - 1 - i. */
static glimdd_xmask_t
xc_fix_mask(uint32_t level, uint32_t m, uint32_t x)
{
    glimdd_xmask_t r;
    memset(&r, 0, sizeof(r));
    for (uint32_t i = 0; i < m; i++)
        if (x & (UINT32_C(1) << (m - 1 - i))) glimdd_xmask_flip(&r, level + i);
    return r;
}

/* The fixtures' label wi D(d) X^x read at level (d at offset doff of lgm4_u8, in the fixtures' set order). */
static LIMDD_LIM
xc_fix_label(uint32_t n, uint32_t k, uint32_t level, uint32_t x, uint32_t doff, uint16_t wi)
{
    glimdd_set_t set[LGO_MAX_SETS * 4];
    const uint32_t M = xc_fix_sets(n, k, level, set);
    uint64_t key[LGO_MAX_SETS * 4] = { 0 };
    glimdd_dig_t dig[LGO_MAX_SETS * 4] = { 0 };
    uint32_t nd = 0;
    for (uint32_t j = 0; j < M; j++) {
        const uint8_t d = lgm4_u8[doff + j];
        if (d == 0) continue;
        key[nd] = glimdd_set_skey(&set[j]);
        dig[nd] = (glimdd_dig_t)d;
        nd++;
    }
    const glimdd_xmask_t xm = xc_fix_mask(level, n - level, x);
    return glimdd_lim_make(&xm, nd, key, dig, xc_fix_weight(wi));
}

/* *h = the handle of a fixture store read at level, interned as stored. 1 on a record that has no layout here. */
static int
xc_fix_store(const lgm4_store_t *st, uint32_t n, uint32_t k, uint32_t level, uint64_t *h)
{
    *h = 0;
    glimdd_set_t set[LGO_MAX_SETS * 4];
    const uint32_t m = n - level, M = glimdd_level_M(level);
    if (xc_fix_sets(n, k, level, set) != M || M != (uint32_t)lgm4_nsets((int)m, (int)k) || st->nrows > M + 1) {
        fprintf(stderr, "xc_fix_store: a store of %u rows at level %u of %u qubits has no layout of %u columns\n", st->nrows, level, n, M);
        return 1;
    }
    uint32_t col[LGO_MAX_SETS * 4];
    for (uint32_t j = 0; j < M; j++) col[j] = glimdd_set_col(level, &set[j]);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(M + 1, M + 1);
    for (uint32_t r = 0; r < st->nrows; r++) {
        const uint8_t *b = &lgm4_u8[st->rows + r * (M + 1)];
        glimdd_dig_t *row = glimdd_mat_row(&L, r);
        for (uint32_t j = 0; j < M; j++) row[col[j]] = b[j];
        row[M] = b[M];
    }
    L.nrows = st->nrows;
    glimdd_mat_find_pivots(&L);
    glimdd_xel_t *th = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)(st->t + 1) * sizeof(glimdd_xel_t));
    for (uint32_t i = 0; i < st->t; i++) {
        const uint8_t *b = &lgm4_u8[st->fib + i * (M + 2)];
        th[i] = xel_alloc(level);
        th[i].x = xc_fix_mask(level, m, b[0]);
        th[i].p = b[1];
        for (uint32_t j = 0; j < M; j++) th[i].d[col[j]] = b[2 + j];
    }
    *h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &L, st->t, th);
    glimdd_scratch_close(f);
    return 0;
}

/*
 * A cell's list built by hand (design 7.11 rule 1), each node by limdd_makenode_flags with its record's children, high
 * label and word, in one task of a fresh session: build (A) in list order, build (B) deepest var first and within a
 * var in reverse list order (every child has a larger var than its parent, so both are children first). A record that
 * cannot be built is named, counted in bad and left out (built false), and every record that names it fails in turn.
 */
typedef struct {
    const char *part;
    uint32_t n, k, q, nnode, bad;
    bool bottom_up;                         /* build (B) */
    const lgm4_node_t *rec;
    LIMDD_TARG t[XC_FIX_MAX_NODES];
    bool built[XC_FIX_MAX_NODES];
} xc_fix_list_t;

/* A record's target r on the list: 1, naming the record and which target, if it is none. */
static int
xc_fix_target(const xc_fix_list_t *C, const char *rec, uint32_t i, int16_t r, const char *which, LIMDD_TARG *t, uint32_t *level, bool *zero)
{
    *t = LIMDD_TERMINAL;
    *level = C->n;
    *zero = false;
    if (r == LGM4_ZERO) {
        *zero = true;
        return 0;
    }
    if (r == LGM4_LEAF) return 0;
    if (r < 0 || (uint32_t)r >= C->nnode || !C->built[r]) {
        fprintf(stderr, "%s: cell (%u,%u,%u,X), %s record %u: the %s target %d is neither the leaf, nor zero, nor a node of the"
                " list that was built\n", C->part, C->n, C->k, C->q, rec, i, which, (int)r);
        return 1;
    }
    *t = C->t[r];
    *level = C->rec[r].var;
    return 0;
}

/* One node record of the list. */
static void
xc_fix_build_one(xc_fix_list_t *C, uint32_t i)
{
    const LIMDD zero = limdd_zero_edge();
    const lgm4_node_t *R = &C->rec[i];
    const uint32_t var = R->var;
    C->built[i] = false;
    if (var >= C->n || (R->low >= 0 && (uint32_t)R->low >= i) || (R->high >= 0 && (uint32_t)R->high >= i)) {
        fprintf(stderr, "%s: cell (%u,%u,%u,X), node record %u: var %u, or a child not before it in the list\n", C->part, C->n, C->k, C->q, i, var);
        C->bad++;
        return;
    }
    LIMDD_TARG tl = LIMDD_TERMINAL, th = LIMDD_TERMINAL;
    uint32_t ll = C->n, lh = C->n;
    bool zl = false, zh = false;
    if (xc_fix_target(C, "node", i, R->low, "low", &tl, &ll, &zl) || xc_fix_target(C, "node", i, R->high, "high", &th, &lh, &zh)) {
        C->bad++;
        return;
    }
    if ((!zl && ll <= var) || (!zh && lh <= var) || (zl && zh)) {
        fprintf(stderr, "%s: cell (%u,%u,%u,X), node record %u: a child at or above var %u, or two zero edges\n", C->part, C->n, C->k, C->q, i, var);
        C->bad++;
        return;
    }
    const LIMDD low = zl ? zero : limdd_bundle(LIMDD_LIM_IDENTITY, tl);
    const LIMDD high = zh ? zero : limdd_bundle(xc_fix_label(C->n, C->k, var + 1, R->high_x, R->high_d, R->high_w), th);
    C->t[i] = limdd_makenode_flags(var, low, high, (uint32_t)R->flags);
    C->built[i] = true;
}

static void
xc_fix_build(xc_fix_list_t *C)
{
    C->bad = 0;
    for (uint32_t i = 0; i < C->nnode; i++) C->built[i] = false;
    if (!C->bottom_up) {
        for (uint32_t i = 0; i < C->nnode; i++) xc_fix_build_one(C, i);
        return;
    }
    for (uint32_t v = C->n; v-- > 0;)
        for (uint32_t i = C->nnode; i-- > 0;)
            if (C->rec[i].var == v) xc_fix_build_one(C, i);
    for (uint32_t i = 0; i < C->nnode; i++)
        if (C->rec[i].var >= C->n) xc_fix_build_one(C, i);
}

/* The library's edge of a record's target r with label l (the zero edge for LGM4_ZERO). 1 if r is no target of the list. */
static int
xc_fix_edge(const xc_fix_list_t *C, const char *rec, uint32_t i, int16_t r, const char *which, LIMDD_LIM l, LIMDD *e)
{
    *e = limdd_zero_edge();
    LIMDD_TARG t = LIMDD_TERMINAL;
    uint32_t level = 0;
    bool zero = false;
    if (xc_fix_target(C, rec, i, r, which, &t, &level, &zero)) return 1;
    if (!zero) *e = limdd_bundle(l, t);
    return 0;
}

/* Whether t is a node of the list. */
static bool
xc_fix_on_list(const xc_fix_list_t *C, LIMDD_TARG t)
{
    for (uint32_t i = 0; i < C->nnode; i++)
        if (C->built[i] && C->t[i] == t) return true;
    return false;
}

/* The fixtures' cell list of node records as the part's list. */
static void
xc_fix_list_of(xc_fix_list_t *C, const char *part, const lgm4_cell_t *cell, bool bottom_up)
{
    C->part = part;
    C->n = cell->n;
    C->k = cell->k;
    C->q = cell->q;
    C->nnode = cell->nnode;
    C->rec = &lgm4_node[cell->node];
    C->bottom_up = bottom_up;
    xc_require(C->nnode <= XC_FIX_MAX_NODES, "xc_fix_list_of: a cell of more nodes than XC_FIX_MAX_NODES");
}

/* --- xc3 (a), xc4 (b), xc6 (b): the fixtures' records on each cell's list (design 7.11 rules 1 to 3) --------------- */

typedef struct {
    xc_run_t *X3, *X4, *X6;
    bool want3, want4, want6;           /* the parts asked for: a session reads only their records */
    uint32_t ci;
    bool bottom_up;                     /* build (B) */
    uint64_t edges;                     /* lgm4_edge records read (build (A)) */
    uint64_t states[2], calls[2], cls[9], off_list[2], by_handle[2], by_key[2];
    uint64_t mk[2], mk_gt[2], mk_flip, mkcls[9], mk_new[2];
    uint64_t words4, words6;            /* new nodes of xc4 (b), nodes met in xc6 (b): words compared with TBX's */
    uint8_t mk_dec[LGM4_N_MK];          /* the decision build (A) read: 0 lt, 1 gt, 2 one outcome, XC_MK_UNREAD none */
} xc_fix_ctx_t;

/* mk_dec of a record build (A) did not read (it failed there by name): never counted as another outcome in (B). */
#define XC_MK_UNREAD 3

/* The record's nodes reached from list node r, into idx (no repeats). */
static void
xc_fix_reach(const xc_fix_list_t *C, int16_t r, uint32_t *idx, uint32_t *n)
{
    if (r < 0 || (uint32_t)r >= C->nnode) return;
    for (uint32_t i = 0; i < *n; i++)
        if (idx[i] == (uint32_t)r) return;
    idx[(*n)++] = (uint32_t)r;
    xc_fix_reach(C, C->rec[r].low, idx, n);
    xc_fix_reach(C, C->rec[r].high, idx, n);
}

/* The store key of list node r, from its record's store interned as stored. 1 on a record with no layout. */
static int
xc_fix_key(const xc_fix_list_t *C, uint32_t r, uint64_t *key)
{
    uint64_t h = 0;
    if (xc_fix_store(&C->rec[r].st, C->n, C->k, C->rec[r].var, &h)) return 1;
    *key = xc_store_key(h, C->rec[r].var);
    return 0;
}

/*
 * xc6 (b), and xc3 (a) in build (A): a cell's list built by hand on 1 worker, then every lgm4_edge record (build (A)
 * only) through glimdd_edge_canonical, and every lgm4_state record by rule 3: the direct build, MakeEdge per prefix,
 * its per-level counts and the class of every call the record's, its amplitudes, BD1 the same edge; if the build met
 * list nodes only, its root edge by handle (on floats by target and value), and if not, its root target's store key;
 * as a multiset, the store keys of all it met; each node it met with TBX's word of its edges. Build (A) also asserts
 * that no state left the list and that the table then holds the list and nothing else (milestone M3's cafx_session).
 */
static int
xc6_fix_session(const lgs_session_t *S)
{
    xc_fix_ctx_t *ctx = (xc_fix_ctx_t *)S->ctx;
    const int b = ctx->bottom_up ? 1 : 0;
    xc_run_t *X = ctx->X6, *X3 = ctx->X3;
    const lgm4_cell_t *cell = &lgm4_cell[ctx->ci];
    xc_fix_list_t *C = (xc_fix_list_t *)malloc(sizeof(xc_fix_list_t));
    xc_walk_t *W = (xc_walk_t *)malloc(sizeof(xc_walk_t));
    test_assert(C != NULL && W != NULL);
    xc_fix_list_of(C, X->part, cell, ctx->bottom_up);
    xc_fix_build(C);
    const uint32_t n = cell->n, k = cell->k, N = UINT32_C(1) << n;
    snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) build (%c)", n, k, cell->q, b ? 'B' : 'A');
    xc_check(X, C->bad == 0, "node records of the list could not be built (named above)");
    if (!ctx->bottom_up) {
        xc_check(X, limdd_node_table_count() == cell->nnode, "the table does not hold the list alone after building it");
        /* xc3 (a): the root edges' records, SN on the list. */
        for (uint32_t ri = cell->edge; ctx->want3 && ri < (uint32_t)cell->edge + cell->nedge; ri++) {
            const lgm4_edge_t *R = &lgm4_edge[ri];
            snprintf(X3->where, sizeof(X3->where), "(%u,%u,%u,X) lgm4_edge record %u", n, k, cell->q, ri);
            LIMDD in = limdd_zero_edge();
            if (R->level >= n || xc_fix_edge(C, "edge", ri, R->target, "target", xc_fix_label(n, k, R->level, R->x, R->d, R->w), &in) ||
                limdd_edge_is_zero(in)) {
                xc_check(X3, false, "the record's target is off the list, or zero, or its level is past n: not read");
                continue;
            }
            const LIMDD_TARG t = limdd_target(in);
            if ((t == LIMDD_TERMINAL ? n : limdd_node_var(t)) < R->level) {
                xc_check(X3, false, "the record's target lies above its level: not read");
                continue;
            }
            const LIMDD got = glimdd_edge_canonical(R->level, in);
            const LIMDD_LIM wl = xc_fix_label(n, k, R->level, R->min_x, R->min, R->w);
            const LIMDD want = limdd_bundle(limdd_group->mul(glimdd_lim_scalar(glimdd_omega2q(R->p)), wl), t);
            ctx->edges++;
            xc_check(X3, xc_same_edge(got, want), "glimdd_edge_canonical's edge is not the record's skip normal form");
            xc_check(X3, !xc_x_on(limdd_label(got), R->level, t == LIMDD_TERMINAL ? n : limdd_node_var(t)),
                     "the edge has a bit flip on a level it skips (lem:xzero)");
        }
    }
    uint64_t *kl = (uint64_t *)malloc(XC_WALK_MAX * sizeof(uint64_t)), *kr = (uint64_t *)malloc(XC_FIX_MAX_NODES * sizeof(uint64_t));
    test_assert(kl != NULL && kr != NULL);
    for (uint32_t ri = cell->state; ctx->want6 && ri < (uint32_t)cell->state + cell->nstate; ri++) {
        const lgm4_state_t *R = &lgm4_state[ri];
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) build (%c), lgm4_state record %u (%s)", n, k, cell->q, b ? 'B' : 'A', ri,
                 lgm4_family[R->family]);
        EVBDD_WGT w[64];
        lgo_cx v[64], got[64];
        for (uint32_t y = 0; y < N; y++) {
            w[y] = xc_fix_weight(lgm4_a[R->amps + y]);
            v[y] = xc_fix_wvalue(lgm4_a[R->amps + y]);
        }
        uint8_t cls[64];
        memset(cls, 0xff, sizeof(cls));
        const LIMDD e = xc_direct(w, 0, 0, 0, cls);
        LIMDD want = limdd_zero_edge();
        if (R->root != LGM4_ZERO &&
            xc_fix_edge(C, "state", ri, R->root, "root", xc_fix_label(n, k, 0, R->root_x, R->root_d, R->root_w), &want)) {
            xc_check(X, false, "the record's root is off the list: not read further");
            continue;
        }
        ctx->states[b]++;
        ctx->calls[b] += N - 1;
        size_t stored[LGM4_NMAX] = { 0 }, quasi[LGM4_NMAX] = { 0 };
        (void)limdd_quasi_counts(e, stored, quasi, n);
        bool counts = true;
        for (uint32_t i = 0; i < n; i++) counts = counts && stored[i] == R->stored[i] && quasi[i] == R->quasi[i];
        xc_check(X, counts, "limdd_quasi_counts is not the record's stored and quasi (prop:counts)");
        bool dec = true;
        for (uint32_t c = 0; c + 1 < N; c++) {
            const int cl = cls[c] < 9 ? xc_fold(cls[c]) : -1;
            if (cls[c] < 9) ctx->cls[cls[c]]++;
            dec = dec && cl == (int)lgm4_u8[R->dec + c];
        }
        xc_check(X, dec, "a call of the direct build ends in another class than the record's");
        xc_state(e, 0, got);
        xc_check(X, xc_veq(got, v, N), "the edge does not denote the record's amplitudes");
        xc_check(X, xc_same_edge(xc_bd1(w), e), "BD1 on the same amplitudes gives another edge than the direct build");
        if (xc_walk(e, W)) {
            xc_check(X, false, "the walk over the nodes the edge reaches failed");
            continue;
        }
        bool on = true, words = true;
        for (uint32_t i = 0; i < W->n; i++) {
            on = on && xc_fix_on_list(C, W->t[i]);
            words = words && xc_word_is_tbx(W->t[i]);
        }
        ctx->words6 += W->n;
        xc_check(X, words, "a node the build met does not carry TBX's word of its own edges (ME7)");
        if (!on) ctx->off_list[b]++;
        if (on) {
            ctx->by_handle[b]++;
            xc_check(X, xc_same_edge(e, want), "the build stayed on the list, and its root edge is not the record's");
        } else {
            ctx->by_key[b]++;
            uint64_t kw = 0;
            bool ok = !limdd_edge_is_zero(e) && limdd_target(e) != LIMDD_TERMINAL && R->root >= 0 &&
                      !xc_fix_key(C, (uint32_t)R->root, &kw);
            xc_check(X, ok && xc_store_key(glimdd_node_stab(limdd_target(e)), limdd_node_var(limdd_target(e))) == kw,
                     "the build left the list, and the store key of its root's target is not the record's root's");
        }
        /* As multisets: the store keys of the nodes the build met against those of the record's. */
        uint32_t idx[XC_FIX_MAX_NODES], nr = 0;
        xc_fix_reach(C, R->root, idx, &nr);
        bool kok = nr == W->n;
        for (uint32_t i = 0; kok && i < nr; i++) kok = !xc_fix_key(C, idx[i], &kr[i]);
        if (kok) {
            qsort(kr, nr, sizeof(uint64_t), xc_key_cmp);
            xc_walk_keys(W, kl);
            kok = memcmp(kl, kr, (size_t)nr * sizeof(uint64_t)) == 0;
        }
        xc_check(X, kok, "the store keys of the nodes the build reached are not those of the record's nodes");
    }
    if (!ctx->bottom_up && ctx->want6) {
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) build (A), after the cell's states", n, k, cell->q);
        xc_check(X, limdd_node_table_count() == cell->nnode, "the table holds more than the cell's list (a state left it)");
    }
    free(kl);
    free(kr);
    free(W);
    free(C);
    return 0;
}

/*
 * xc4 (b): every lgm4_mk record by rule 2, on the cell's list built by hand on 1 worker: MakeEdge on the record's two
 * edges, its labels not reduced; with two distinct list nodes as inputs, the record's gt outcome is read when the
 * library's index of the high one is the smaller (as LIMDD_TARG values), its lt outcome when not, and with one input
 * node both outcomes are one; then its class (the swap and the twisted win each a class), the root edge (a list
 * node, the leaf, zero, or for LGM4_NEW a node off the list), the two edges of the node it ends in, a new node's word;
 * and the state |0>|low> + |1>|high> on dense vectors.
 */
static int
xc4_fix_session(const lgs_session_t *S)
{
    xc_fix_ctx_t *ctx = (xc_fix_ctx_t *)S->ctx;
    const int b = ctx->bottom_up ? 1 : 0;
    xc_run_t *X = ctx->X4;
    const lgm4_cell_t *cell = &lgm4_cell[ctx->ci];
    xc_fix_list_t *C = (xc_fix_list_t *)malloc(sizeof(xc_fix_list_t));
    test_assert(C != NULL);
    xc_fix_list_of(C, X->part, cell, ctx->bottom_up);
    xc_fix_build(C);
    const uint32_t n = cell->n, k = cell->k;
    snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) build (%c)", n, k, cell->q, b ? 'B' : 'A');
    xc_check(X, C->bad == 0, "node records of the list could not be built (named above)");
    for (uint32_t ri = cell->mk; ri < (uint32_t)cell->mk + cell->nmk; ri++) {
        const lgm4_mk_t *R = &lgm4_mk[ri];
        const uint32_t var = R->var, lv = var + 1;
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) build (%c), lgm4_mk record %u at var %u", n, k, cell->q, b ? 'B' : 'A', ri, var);
        LIMDD low = limdd_zero_edge(), high = limdd_zero_edge();
        if (var >= n || xc_fix_edge(C, "mk", ri, R->low, "low", xc_fix_label(n, k, lv, R->low_x, R->low_d, R->low_w), &low) ||
            xc_fix_edge(C, "mk", ri, R->high, "high", xc_fix_label(n, k, lv, R->high_x, R->high_d, R->high_w), &high)) {
            xc_check(X, false, "an input target is off the list: not read");
            continue;
        }
        /* Rule 2: the library's own decision. */
        int decision = 2;
        if (R->low >= 0 && R->high >= 0 && R->low != R->high) decision = C->t[R->high] < C->t[R->low] ? 1 : 0;
        const lgm4_mko_t *O = decision == 1 ? &R->gt : &R->lt;
        if (!ctx->bottom_up) ctx->mk_dec[ri] = (uint8_t)decision;
        else if (decision != 2 && ctx->mk_dec[ri] < 2 && ctx->mk_dec[ri] != (uint8_t)decision) ctx->mk_flip++;
        if (decision == 1) ctx->mk_gt[b]++;
        int cls = -1;
        const LIMDD e = xc_makeedge(var, low, high, &cls);
        ctx->mk[b]++;
        ctx->mkcls[cls]++;
        if (!xc_check(X, cls == (int)O->dec, "MakeEdge ends in another class than the record's outcome (swap and twisted win told apart)"))
            fprintf(stderr, "xc4 (b): the call ended in %s, the record's outcome in %s\n", xc_class_name[cls], O->dec < 9 ? xc_class_name[O->dec] : "no class");
        /* The root edge. */
        const LIMDD_LIM rl = xc_fix_label(n, k, var, O->root_x, O->root_d, O->root_w);
        if (O->root == LGM4_NEW) {
            ctx->mk_new[b]++;
            const bool node = !limdd_edge_is_zero(e) && limdd_target(e) != LIMDD_TERMINAL && !xc_fix_on_list(C, limdd_target(e));
            if (!xc_check(X, node, "the record's root is a new node, and the edge's target is not a node off the list")) continue;
            const LIMDD_TARG t = limdd_target(e);
            LIMDD lo = limdd_zero_edge(), hi = limdd_zero_edge();
            if (xc_fix_edge(C, "mk", ri, O->lo, "new node's low", LIMDD_LIM_IDENTITY, &lo) ||
                xc_fix_edge(C, "mk", ri, O->hi, "new node's high", xc_fix_label(n, k, lv, O->hi_x, O->hi_d, O->hi_w), &hi)) {
                xc_check(X, false, "the new node's children are off the list");
                continue;
            }
            xc_check(X, limdd_node_var(t) == var && xc_same_edge(limdd_node_low(t), lo) && xc_same_edge(limdd_node_high(t), hi),
                     "the new node is not the record's (var, I -> lo, hi label -> hi)");
            ctx->words4++;
            xc_check(X, xc_word_is_tbx(t), "the new node does not carry TBX's word of its own edges (ME7)");
            xc_check(X, xc_same_edge(e, limdd_bundle(rl, t)), "the root label on the new node is not the record's");
        } else {
            LIMDD want = limdd_zero_edge();
            if (xc_fix_edge(C, "mk", ri, O->root, "root", rl, &want)) {
                xc_check(X, false, "the record's root is off the list");
                continue;
            }
            xc_check(X, xc_same_edge(e, want), "the root edge is not the record's outcome");
            if (O->root >= 0 && (cls == LGM4_ME_NODE || cls == LGM4_ME_SWAP || cls == LGM4_ME_SAME || cls == LGM4_ME_TWIST)) {
                LIMDD lo = limdd_zero_edge(), hi = limdd_zero_edge();
                const LIMDD_TARG t = C->t[O->root];
                if (xc_fix_edge(C, "mk", ri, O->lo, "node's low", LIMDD_LIM_IDENTITY, &lo) ||
                    xc_fix_edge(C, "mk", ri, O->hi, "node's high", xc_fix_label(n, k, lv, O->hi_x, O->hi_d, O->hi_w), &hi))
                    xc_check(X, false, "the outcome's node names children off the list");
                else
                    xc_check(X, xc_same_edge(limdd_node_low(t), lo) && xc_same_edge(limdd_node_high(t), hi),
                             "the outcome's node is not the list's node of the record");
            }
        }
        /* The state, on dense vectors, where it is small. */
        if (n - var <= LGO_MAX_QUBITS) {
            const uint32_t Nc = UINT32_C(1) << (n - lv);
            lgo_cx in[64], got[64];
            xc_state(low, lv, in);
            xc_state(high, lv, in + Nc);
            xc_state(e, var, got);
            xc_check(X, xc_veq(got, in, 2 * Nc), "the edge does not denote |0>|low> + |1>|high>");
        }
    }
    free(C);
    return 0;
}

/* xc3 (a), xc4 (b), xc6 (b): every cell in four sessions on 1 worker, builds (A) and (B) of the states and of the mk records. */
static int
xc_fix_cells(xc_fix_ctx_t *ctx)
{
    for (uint32_t ci = 0; ci < LGM4_N_CELL; ci++) {
        const lgm4_cell_t *cell = &lgm4_cell[ci];
        ctx->ci = ci;
        for (int mk = 0; mk < 2; mk++) {
            if ((mk == 1 && !ctx->want4) || (mk == 0 && !ctx->want3 && !ctx->want6)) continue;
            for (int bu = 0; bu < 2; bu++) {
                if (mk == 0 && bu == 1 && !ctx->want6) continue;
                lgs_session_t S = lgs_session_of(cell->n, cell->k, cell->q, xc_backend(cell->q), mk ? xc4_fix_session : xc6_fix_session);
                S.x = true;
                S.workers = 1;
                S.ctx = ctx;
                ctx->bottom_up = bu == 1;
                if (lgs_session_run(&S)) {
                    fprintf(stderr, "xc_fix_cells: cell (%u,%u,%u,X)\n", cell->n, cell->k, cell->q);
                    return 1;
                }
            }
        }
    }
    return 0;
}

/* --- xc1 (a), xc2, xc3 (b), xc4 (a): MakeEdge on a stream of random nodes, against brute force (rule 6) ------------- */

/* The largest group modulo phase the brute force enumerates for one node or store. */
#define XC_BUDGET (UINT64_C(1) << 15)

/* The state of the edge e read at level, as weights of the session's table (exact on qisq2), in the oracle's order. */
static void
xc_state_w(LIMDD e, uint32_t level, EVBDD_WGT *out)
{
    const uint32_t n = glimdd_sets_n(), N = UINT32_C(1) << (n - level);
    for (uint32_t y = 0; y < N; y++) {
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        const uint64_t ylib = lgs_rev(y, n);
        for (uint32_t j = 0; j < n; j++) bits[j] = (ylib >> j) & 1u;
        out[y] = limdd_eval(e, bits, n);
    }
}

/* A random amplitude vector of N entries over AL12, not all zero; zeros with probability about zp / 8. */
static void
xc_rand_amps(xc_run_t *X, uint32_t N, uint32_t zp, xc_amp_t *a)
{
    bool any = false;
    for (uint32_t y = 0; y < N; y++) {
        a[y] = xc_below(X, 8) < zp ? xc_al12[0] : xc_al12[1 + xc_below(X, 11)];
        any = any || !xc_amp_is_zero(a[y]);
    }
    if (!any) a[xc_below(X, N)] = xc_al12[1];
}

/* The edge of the amplitudes a at level, by the direct build (MakeEdge per prefix). */
static LIMDD
xc_build_amps(const xc_amp_t *a, uint32_t level)
{
    const uint32_t N = UINT32_C(1) << (glimdd_sets_n() - level);
    EVBDD_WGT w[64];
    for (uint32_t y = 0; y < N; y++) w[y] = xc_amp_weight(a[y]);
    return xc_direct(w, level, level, 0, NULL);
}

/* A random element of D_{k-1} at level as a label: digits on the level's columns of at most k qubits, scalar w_q^c. */
static LIMDD_LIM
xc_rand_dk1(xc_run_t *X, uint32_t level)
{
    const uint32_t M = glimdd_level_M(level), T = glimdd_level_T(level), q = glimdd_session.q;
    glimdd_dig_t d[LGO_MAX_SETS * 4] = { 0 };
    for (uint32_t c = T; c < M && c < LGO_MAX_SETS * 4; c++) d[c] = (glimdd_dig_t)xc_below(X, q);
    return xc_label(level, NULL, d, glimdd_phase(xc_below(X, q)));
}

/* The var a node of the cell is made at: the top-most one whose group of n - var qubits the brute force affords. */
static uint32_t
xc_node_var(uint32_t n, uint32_t k, uint32_t q)
{
    for (uint32_t v = 0; v + 2 <= n; v++)
        if (xc_gsize(n - v, k, q) <= XC_BUDGET) return v;
    return n - 2;
}

typedef struct {
    xc_run_t *X1, *X2, *X3, *X4;
    uint32_t cell;
    uint64_t calls, cls[9], nodes, classes, skippable, notskip, noswap, sn, sn_lift, direct, r4x, r4x_class, words;
} xc_stream_ctx_t;

/*
 * xc3 (b): SN of (h, t) at every level from t's own up that the brute force affords, h random; sn_lift counts the
 * levels above t's own (the edge skips the levels from there to t's var, and SN reads t's store lifted, SN1 to SN3).
 */
static void
xc_sn_brute(xc_stream_ctx_t *ctx, LIMDD_TARG t)
{
    xc_run_t *X = ctx->X3;
    const uint32_t n = glimdd_sets_n(), u = t == LIMDD_TERMINAL ? n : limdd_node_var(t), k = glimdd_session.k, q = glimdd_session.q;
    lgo_cx w[64], lifted[64];
    xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, t), u, w);
    for (uint32_t l = u + 1; l-- > 0;) {
        if (xc_gsize(n - l, k, q) > XC_BUDGET || n - l == 0) continue;
        if (l < u) ctx->sn_lift++;
        xc_og_t O;
        if (xc_og(l, &O)) {
            xc_check(X, false, "the oracle's columns of a level could not be made");
            return;
        }
        const LIMDD_LIM h = xc_rand_label(X, l, true);
        const LIMDD got = glimdd_edge_canonical(l, limdd_bundle(h, t));
        ctx->sn++;
        if (!xc_check(X, !limdd_edge_is_zero(got) && limdd_target(got) == t, "SN moved the edge to another target")) continue;
        xc_check(X, !xc_x_on(limdd_label(got), l, u), "SN's label has a bit flip on a level the edge skips (lem:xzero)");
        lgo_lift(w, (int)(n - u), (int)(u - l), lifted);
        lgo_lim_t ho, go;
        if (lgo4_from_lim(&O.G, l, O.col, h, &ho) || lgo4_from_lim(&O.G, l, O.col, limdd_label(got), &go)) {
            xc_check(X, false, "a label could not be read by the oracle");
            continue;
        }
        lgo_set_t St, Co;
        lgo_set_init(&St, &O.G);
        lgo_set_init(&Co, &O.G);
        lgo_stab(&O.G, lifted, &St);
        lgo_coset(&ho, &St, &Co);
        const lgo_lim_t mn = lgo_set_min(&Co);
        xc_check(X, lgo_cmp(&O.G, &mn, &go) == 0, "SN's label is not the least of h Stab(lift t) by brute force (def:snf)");
        lgo_set_free(&St);
        lgo_set_free(&Co);
    }
}

/* One call of the stream and its checks: xc1 (a)'s class, xc2's skip and deposit and lem:noswap, xc4 (a)'s direct build. */
static void
xc_stream_call(xc_stream_ctx_t *ctx, const xc_og_t *Oc, const xc_og_t *On, uint32_t v, LIMDD lo, LIMDD hi)
{
    xc_run_t *X1 = ctx->X1, *X2 = ctx->X2, *X3 = ctx->X3, *X4 = ctx->X4;
    const uint32_t n = glimdd_sets_n(), lv = v + 1, Nc = UINT32_C(1) << (n - lv);
    lgo_cx in[64], got[64];
    xc_state(lo, lv, in);
    xc_state(hi, lv, in + Nc);
    int cls = -1;
    const LIMDD e = xc_makeedge(v, lo, hi, &cls);
    ctx->calls++;
    ctx->cls[cls]++;
    xc_state(e, v, got);
    xc_check(X2, xc_veq(got, in, 2 * Nc), "the edge does not denote |0>|low> + |1>|high> (prop:deposit)");
    if (cls == LGM4_ME_ZERO) return;
    const LIMDD_TARG t = limdd_target(e);
    const uint32_t lt = t == LIMDD_TERMINAL ? n : limdd_node_var(t);
    xc_check(X3, !xc_x_on(limdd_label(e), v, lt), "the root label has a bit flip on a level the edge skips (lem:xzero)");
    /* xc2: a skip iff the state is skippable (lem:skipcond, lem:orbit). */
    const bool sk = lgo_skippable(&On->G, in);
    if (sk) ctx->skippable++;
    else ctx->notskip++;
    const bool skipped = cls == LGM4_ME_SKIP || cls == LGM4_ME_EQUAL;
    xc_check(X2, sk == skipped, sk ? "a skippable state ends in a node" : "a state that is not skippable is skipped");
    xc_check(X2, skipped == (lt > v), "the class and the edge's target level disagree");
    /* xc4 (a): the direct build of the same amplitudes, by handle on exact weights (thm:canon (d)). */
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        EVBDD_WGT w[64];
        xc_state_w(e, v, w);
        ctx->direct++;
        xc_check(X4, xc_direct(w, v, v, 0, NULL) == e, "the direct build of the same amplitudes gives another edge");
    }
    if (lt != v) return;
    /* xc4 (a): the node made carries TBX's word of its own edges (ME7). */
    ctx->words++;
    xc_check(X4, xc_word_is_tbx(t), "the node MakeEdge made does not carry TBX's word of its own edges (ME7)");
    /* xc1 (a) on the node made: R2, no zero low edge, and its high label the least of its class by brute force. */
    const LIMDD nl = limdd_node_low(t), nh = limdd_node_high(t);
    if (!xc_check(X1, !limdd_edge_is_zero(nl) && limdd_label(nl) == LIMDD_LIM_IDENTITY, "the node has a zero low edge or a low label other than I"))
        return;
    if (limdd_edge_is_zero(nh)) return;
    xc_check(X1, limdd_target(nl) <= limdd_target(nh), "the node's low target follows its high one in the node order (R2)");
    xc_check(X1, nl != nh, "the node has two equal edges");
    lgo_cx w0[32], w1[32];
    xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, limdd_target(nl)), lv, w0);
    xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, limdd_target(nh)), lv, w1);
    lgo_lim_t Lo;
    if (lgo4_from_lim(&Oc->G, lv, Oc->col, limdd_label(nh), &Lo)) {
        xc_check(X1, false, "the high label could not be read by the oracle");
        return;
    }
    lgo_set_t Cl;
    lgo_set_init(&Cl, &Oc->G);
    lgo_class_brute(&Oc->G, w0, w1, &Lo, false, &Cl);
    const lgo_lim_t mn = lgo_set_min(&Cl);
    ctx->classes++;
    xc_check(X1, lgo_cmp(&Oc->G, &mn, &Lo) == 0, "the high label is not the least of the brute-force class with its twisted coset");
    lgo_set_free(&Cl);
    /* xc2: lem:noswap, the twisted route by hand, with one target. */
    if ((cls == LGM4_ME_SAME || cls == LGM4_ME_TWIST) && !limdd_edge_is_zero(lo) && !limdd_edge_is_zero(hi) &&
        limdd_target(lo) == limdd_target(hi)) {
        const limdd_group_t *G = limdd_group;
        const LIMDD_LIM A = limdd_label(lo), B = limdd_label(hi);
        const LIMDD e2 = glimdd_makeedge(v, limdd_bundle(LIMDD_LIM_IDENTITY, limdd_target(lo)), limdd_bundle(G->mul(G->inverse(B), A), limdd_target(lo)));
        const LIMDD_LIM r = G->mul(G->flip_at(v), G->mul(B, limdd_label(e2)));
        const LIMDD e3 = glimdd_edge_canonical(v, limdd_bundle(r, limdd_target(e2)));
        ctx->noswap++;
        xc_check(X2, xc_same_edge(e3, e), "the twisted route X_var (I (x) B) MakeEdge(I, B^-1 A) gives another edge (lem:noswap)");
    }
    ctx->nodes++;
    xc_sn_brute(ctx, t);
    /* xc3 (b) on lifted reads: the node's var is the top-most the brute force affords, so its children's targets are
       read at their own level and at each level above it up to that var, where the edge skips levels. */
    xc_sn_brute(ctx, limdd_target(nl));
    if (limdd_target(nh) != limdd_target(nl)) xc_sn_brute(ctx, limdd_target(nh));
}

#define XC_STREAM_NODES 24

static int
xc_stream_session(const lgs_session_t *S)
{
    xc_stream_ctx_t *ctx = (xc_stream_ctx_t *)S->ctx;
    xc_run_t *X1 = ctx->X1;
    const uint32_t n = S->n, k = S->k, q = S->q, v = xc_node_var(n, k, q), lv = v + 1, m = n - lv;
    snprintf(X1->where, sizeof(X1->where), "(%u,%u,%u,X) nodes at var %u", n, k, q, v);
    xc_og_t Oc, On;
    if (xc_og(lv, &Oc) || xc_og(v, &On)) return 1;
    for (uint32_t it = 0; it < XC_STREAM_NODES; it++) {
        const uint32_t kind = it % 6;
        snprintf(ctx->X1->where, sizeof(ctx->X1->where), "(%u,%u,%u,X) node %u at var %u, kind %u", n, k, q, it, v, kind);
        snprintf(ctx->X2->where, sizeof(ctx->X2->where), "%s", ctx->X1->where);
        snprintf(ctx->X3->where, sizeof(ctx->X3->where), "%s", ctx->X1->where);
        snprintf(ctx->X4->where, sizeof(ctx->X4->where), "%s", ctx->X1->where);
        xc_amp_t a0[32], a1[32];
        xc_rand_amps(X1, UINT32_C(1) << m, 3, a0);
        xc_rand_amps(X1, UINT32_C(1) << m, 3, a1);
        const LIMDD e0 = xc_build_amps(a0, lv);
        LIMDD e1 = limdd_zero_edge();
        switch (kind) {
        case 0: e1 = xc_build_amps(a1, lv); break;               /* two random children */
        case 1: e1 = e0; break;                                  /* one child, under two labels: the twisted run */
        case 2: e1 = xc_times(xc_rand_label(X1, lv, true), e0); break;   /* an image of the first child */
        case 3: e1 = limdd_zero_edge(); break;                   /* a dead branch */
        case 4: e1 = e0; break;                                  /* one child, a skippable state below */
        default: e1 = xc_build_amps(a1, lv); break;
        }
        const LIMDD_LIM A = xc_rand_label(X1, lv, true);
        const LIMDD_LIM B = kind == 4 ? limdd_group->mul(A, xc_rand_dk1(X1, lv)) : xc_rand_label(X1, lv, true);
        const LIMDD lo = xc_times(A, e0), hi = xc_times(B, e1);
        xc_stream_call(ctx, &Oc, &On, v, lo, hi);
        xc_stream_call(ctx, &Oc, &On, v, hi, lo);
    }
    return 0;
}

/*
 * xc4 (a) on R4X's own streams (lgo4_r4x_node_make, the nodes XS6 runs R4X on directly): children by the direct build at
 * level 1 and the stream's high label, MakeEdge at var 0 in both orders of the children; each edge its state on dense
 * vectors, so that a wrong undo or a wrong correction of a lift (the R4X branches MakeEdge's other inputs seldom reach)
 * shows as a wrong root. On floats, as the streams' phases leave Q(zeta_8) at q = 8 (D179).
 */
static int
xc4_r4x_session(const lgs_session_t *S)
{
    xc_stream_ctx_t *ctx = (xc_stream_ctx_t *)S->ctx;
    xc_run_t *X = ctx->X4;
    const uint32_t n = S->n, lv = 1, m = n - 1, Nc = UINT32_C(1) << m;
    lgo_group_t Gc;
    lgo_group_init(&Gc, (int)m, (int)S->k, (int)S->q, true);
    xc_og_t Oc;
    if (xc_og(lv, &Oc)) return 1;
    uint64_t seed = S->seed;
    for (uint32_t it = 0; it < 36; it++) {
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) R4X's stream, node %u", n, S->k, S->q, it);
        lgo4_node_t nd;
        memset(&nd, 0, sizeof(nd));
        if (lgo4_r4x_node_make(&Gc, it, &seed, &nd)) return 1;
        EVBDD_WGT w0[32], w1[32];
        for (uint32_t y = 0; y < Nc; y++) {
            w0[y] = lgo_cabs(nd.w0[y]) < 1e-12 ? EVBDD_ZERO : complex_lookup(nd.w0[y].re, nd.w0[y].im);
            w1[y] = lgo_cabs(nd.w1[y]) < 1e-12 ? EVBDD_ZERO : complex_lookup(nd.w1[y].re, nd.w1[y].im);
        }
        const LIMDD e0 = xc_direct(w0, lv, lv, 0, NULL), e1 = xc_direct(w1, lv, lv, 0, NULL);
        glimdd_dig_t d[LGO_MAX_SETS] = { 0 };
        for (int c = 0; c < Gc.M; c++) d[c] = (glimdd_dig_t)nd.L1.d[Oc.col[c]];
        const glimdd_xmask_t x = lgo4_xmask(&Gc, lv, nd.L1.x);
        const LIMDD_LIM L1 = xc_label(lv, &x, d, complex_lookup(nd.L1.mu.re, nd.L1.mu.im));
        const LIMDD hi = xc_times(L1, e1);
        for (int order = 0; order < 2; order++) {
            const LIMDD a = order ? hi : e0, b = order ? e0 : hi;
            lgo_cx in[64], got[64];
            xc_state(a, lv, in);
            xc_state(b, lv, in + Nc);
            const LIMDD e = glimdd_makeedge(0, a, b);
            xc_state(e, 0, got);
            ctx->r4x++;
            xc_check(X, xc_veq(got, in, 2 * Nc), "the edge does not denote |0>|low> + |1>|high> on R4X's stream");
            /* A node at var 0: its high label the least of its class by pairs (lgo4_class_pairs, XS6's oracle), on its own children. */
            if (limdd_edge_is_zero(e) || limdd_target(e) == LIMDD_TERMINAL || limdd_node_var(limdd_target(e)) != 0) continue;
            ctx->words++;
            xc_check(X, xc_word_is_tbx(limdd_target(e)), "the node MakeEdge made on R4X's stream does not carry TBX's word of its edges (ME7)");
            const LIMDD nl = limdd_node_low(limdd_target(e)), nh = limdd_node_high(limdd_target(e));
            if (limdd_edge_is_zero(nh)) continue;
            lgo_cx c0[32], c1[32];
            xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, limdd_target(nl)), lv, c0);
            xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, limdd_target(nh)), lv, c1);
            lgo_lim_t Lo, mn;
            if (lgo4_from_lim(&Gc, lv, Oc.col, limdd_label(nh), &Lo)) {
                xc_check(X, false, "the high label could not be read by the oracle");
                continue;
            }
            lgo_set_t S0, S1;
            lgo_set_init(&S0, &Gc);
            lgo_set_init(&S1, &Gc);
            lgo_stab(&Gc, c0, &S0);
            lgo_stab(&Gc, c1, &S1);
            int nz = 0;
            uint64_t pairs = 0;
            const bool one = limdd_target(nl) == limdd_target(nh);
            if (lgo4_class_pairs(&Gc, &S0, &S1, &Lo, one, &mn, &nz, &pairs)) {
                xc_check(X, false, "the class by pairs could not be made");
            } else {
                ctx->r4x_class++;
                xc_check(X, lgo_cmp(&Gc, &mn, &Lo) == 0, "the node's high label on R4X's stream is not the least of its class by pairs");
            }
            lgo_set_free(&S0);
            lgo_set_free(&S1);
        }
    }
    return 0;
}

static int
xc_stream(void)
{
    xc_run_t X1, X2, X3, X4;
    xc_run_init(&X1, "xc1", 0x58433161);
    xc_run_init(&X2, "xc2", 0);
    xc_run_init(&X3, "xc3", 0);
    xc_run_init(&X4, "xc4", 0);
    xc_stream_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.X1 = &X1;
    ctx.X2 = &X2;
    ctx.X3 = &X3;
    ctx.X4 = &X4;
    for (uint32_t c = 0; c < XC_NCELL; c++) {
        ctx.cell = c;
        lgs_session_t S = lgs_session_of(xc_cells[c].n, xc_cells[c].k, xc_cells[c].q, xc_backend(xc_cells[c].q), xc_stream_session);
        S.x = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xc_stream: cell (%u,%u,%u,X)\n", xc_cells[c].n, xc_cells[c].k, xc_cells[c].q);
            return 1;
        }
    }
    static const xc_cell_t rc[] = { { 3, 0, 4 }, { 3, 1, 4 }, { 4, 1, 2 }, { 3, 0, 6 }, { 3, 1, 3 }, { 3, 0, 8 }, { 3, 1, 8 }, { 4, 0, 4 } };
    for (size_t i = 0; i < sizeof(rc) / sizeof(rc[0]); i++) {
        lgs_session_t S = lgs_session_of(rc[i].n, rc[i].k, rc[i].q, COMP_HASHMAP, xc4_r4x_session);
        S.x = true;
        S.ctx = &ctx;
        S.seed = UINT64_C(0x5843347234) + i + 37 * xc_seed_env;
        if (lgs_session_run(&S)) return 1;
    }
    uint64_t c = 0, f = 0;
    char line[700];
    snprintf(line, sizeof(line), "xc1 (a): %" PRIu64 " MakeEdge calls on %u cells (both orders of the children; one child under two labels;"
             " images; dead branches): %" PRIu64 " nodes at the top, each high label the least of the brute-force class of its own"
             " children (lgo_class_brute, %" PRIu64 " classes), R2 and a live low edge I at each",
             ctx.calls, XC_NCELL, ctx.nodes, ctx.classes);
    xc_line(&X1, &c, &f, line);
    c = f = 0;
    snprintf(line, sizeof(line), "xc2: the same calls ended in ME2 %" PRIu64 " and %" PRIu64 ", ME3 %" PRIu64 ", ME6 %" PRIu64 ", node %" PRIu64
             ", swap %" PRIu64 ", one target %" PRIu64 ", twisted win %" PRIu64 ": a skip iff skippable (%" PRIu64 " skippable, %" PRIu64
             " not), every edge its state, the twisted route by hand the same edge on %" PRIu64,
             ctx.cls[1], ctx.cls[2], ctx.cls[3], ctx.cls[4], ctx.cls[5], ctx.cls[6], ctx.cls[7], ctx.cls[8], ctx.skippable, ctx.notskip, ctx.noswap);
    xc_line(&X2, &c, &f, line);
    c = f = 0;
    snprintf(line, sizeof(line), "xc3 (b): SN at every affordable level from the node's own up and from its children's own up, %" PRIu64
             " edges under random labels, %" PRIu64 " of them read above their target's level (lifted): the label the least of"
             " h Stab(lift t) by brute force; no bit flip on a skipped level of any edge returned (lem:xzero)", ctx.sn, ctx.sn_lift);
    xc_line(&X3, &c, &f, line);
    c = f = 0;
    snprintf(line, sizeof(line), "xc4 (a): the stream's labels unreduced with X-parts over pools with dead edges, both orders: every edge its"
             " state; on exact weights %" PRIu64 " edges equal by handle to the direct build of their amplitudes (thm:canon (d)); %" PRIu64
             " calls on R4X's streams through MakeEdge, both orders, each edge its state and on %" PRIu64 " nodes the high label the least of"
             " its class by pairs (lgo4_class_pairs); %" PRIu64 " nodes made with TBX's word of their own edges (ME7)",
             ctx.direct, ctx.r4x, ctx.r4x_class, ctx.words);
    xc_line(&X4, &c, &f, line);
    test_assert(ctx.cls[6] > 0 && ctx.cls[7] > 0 && ctx.cls[8] > 0 && ctx.cls[4] > 0 && ctx.cls[1] > 0 && ctx.noswap > 0 && ctx.sn > 0);
    test_assert(ctx.sn_lift > 0 && ctx.words > 0);
    test_assert(X1.fails + X2.fails + X3.fails + X4.fails == 0);
    return 0;
}

/* --- xc1 (b): the paper issues' regressions, built by hand below the top call (design 1.9, 7.6; rule 4) ---------------- */

typedef struct {
    xc_run_t *X;
    uint32_t row;
    uint32_t q;                         /* exa:omega2q (c)'s q */
    uint64_t rows, swapped, kept;
} xc1b_ctx_t;

/* An amplitude as a weight, for the literal rows' scalars. */
static EVBDD_WGT
xc_w(int8_t a, int8_t c, uint8_t den)
{
    const xc_amp_t z = { a, 0, c, 0, den };
    return xc_amp_weight(z);
}

/* Whether the node t is (var, I -> lo, (hl, hi)) with the word w. */
static bool
xc_node_is(LIMDD_TARG t, uint32_t var, LIMDD lo, LIMDD hi, uint32_t w)
{
    return t != LIMDD_TERMINAL && limdd_node_var(t) == var && limdd_node_low(t) == lo && limdd_node_high(t) == hi &&
           (limdd_node_flags(t) & ((UINT32_C(1) << (glimdd_session.k + 2)) - 1)) == w;
}

/* glimdd_node_stab of t against the brute-force store of its state. */
static bool
xc_store_brute(LIMDD_TARG t)
{
    const uint32_t n = glimdd_sets_n(), var = limdd_node_var(t);
    lgo_group_t G;
    lgo_group_init(&G, (int)(n - var), (int)glimdd_session.k, (int)glimdd_session.q, true);
    lgo_cx v[32];
    xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, t), var, v);
    uint64_t h = 0;
    if (lgo4_store(&G, var, v, &h)) return false;
    return glimdd_node_stab(t) == h;
}

/*
 * Whether the label of e, a live edge read at level 0, is the least of its coset under the stabiliser of its target's
 * state lifted to level 0, by brute force (def:snf): on the node the library made, whichever way R2 put it (rule 6).
 */
static bool
xc_root_least(LIMDD e)
{
    if (limdd_edge_is_zero(e)) return false;
    const uint32_t n = glimdd_sets_n();
    const LIMDD_TARG t = limdd_target(e);
    const uint32_t u = t == LIMDD_TERMINAL ? n : limdd_node_var(t);
    xc_og_t O;
    lgo_lim_t g;
    memset(&O, 0, sizeof(O));
    memset(&g, 0, sizeof(g));
    if (xc_og(0, &O) || lgo4_from_lim(&O.G, 0, O.col, limdd_label(e), &g)) return false;
    lgo_cx w[64], lifted[64];
    xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, t), u, w);
    lgo_lift(w, (int)(n - u), (int)u, lifted);
    lgo_set_t St, Co;
    lgo_set_init(&St, &O.G);
    lgo_set_init(&Co, &O.G);
    lgo_stab(&O.G, lifted, &St);
    lgo_coset(&g, &St, &Co);
    const lgo_lim_t mn = lgo_set_min(&Co);
    const bool ok = lgo_cmp(&O.G, &mn, &g) == 0;
    lgo_set_free(&St);
    lgo_set_free(&Co);
    return ok;
}

static int
xc1b_session(const lgs_session_t *S)
{
    xc1b_ctx_t *ctx = (xc1b_ctx_t *)S->ctx;
    xc_run_t *X = ctx->X;
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    const limdd_group_t *G = limdd_group;
    int c1 = -1, c2 = -1;
    ctx->rows++;
    switch (ctx->row) {
    case 0: {
        /* exa:prop14-fails (b), (0,2,X): |0>w + |1> c Z w and |0>w + |1> (-i c X) w, w = |0> + i|1>, c = 3/2 + i/2: one state. */
        snprintf(X->where, sizeof(X->where), "exa:prop14-fails (b) at (0,2,X)");
        const LIMDD hn0 = limdd_bundle(glimdd_lim_scalar(xc_w(0, 1, 1)), LIMDD_TERMINAL);
        xc_check(X, glimdd_tflags(1, one, hn0) == 0x1, "the child's word is not KT_0 alone");
        const LIMDD_TARG n0 = limdd_makenode_flags(1, one, hn0, 0x1);
        const xc_sdig_t z1 = { 0x2, 1 }, z01[2] = { { 0x1, 1 }, { 0x2, 1 } };
        const LIMDD e1 = xc_makeedge(0, limdd_bundle(LIMDD_LIM_IDENTITY, n0), limdd_bundle(xc_label_sets(0, 1, &z1, xc_w(3, 1, 2)), n0), &c1);
        const LIMDD e2 = xc_makeedge(0, limdd_bundle(LIMDD_LIM_IDENTITY, n0), limdd_bundle(xc_label_sets(0x2, 0, NULL, xc_w(1, -3, 2)), n0), &c2);
        xc_check(X, e1 == e2, "the two labels of one state give two edges (issue 1)");
        xc_check(X, c1 == LGM4_ME_SAME || c1 == LGM4_ME_TWIST, "the call does not end in a node over one target");
        const LIMDD_TARG t = limdd_edge_is_zero(e1) ? LIMDD_TERMINAL : limdd_target(e1);
        const LIMDD hl = limdd_bundle(xc_label_sets(0, 1, &z1, xc_w(-3, 1, 5)), n0);
        xc_check(X, xc_node_is(t, 0, limdd_bundle(LIMDD_LIM_IDENTITY, n0), hl, 0x1), "the node is not 1.9's (I -> n0, (-3/5 + i/5) Z_1 -> n0), KT_0");
        xc_check(X, !limdd_edge_is_zero(e1) && limdd_label(e1) == xc_label_sets(0x1, 2, z01, xc_w(-3, -1, 2)),
                 "the root label is not 1.9's (-3/2 - i/2) X_0 Z_0 Z_1");
        const glimdd_frame_t f = glimdd_scratch_open();
        const glimdd_xdata_t D = glimdd_xdata_load(glimdd_node_stab(n0), 1);
        xc_check(X, D.L.nrows == 0 && D.t == 1 && D.th[0].p == 3, "the child's store is not L = {}, R = {X_1}, a fibre of phase 3 (Y_1)");
        glimdd_scratch_close(f);
        xc_check(X, xc_store_brute(n0) && xc_store_brute(t), "a store is not the brute-force one");
        break;
    }
    case 1: {
        /* exa:prop14-fails (c), <X> = (0,1,X): |0>|+> + c|1>|-> and |0>|+> - c|1>|->: one target, roots I and X_1. */
        snprintf(X->where, sizeof(X->where), "exa:prop14-fails (c) at (0,1,X)");
        const LIMDD_TARG n0 = limdd_makenode_flags(1, one, limdd_bundle(glimdd_lim_scalar(xc_w(-1, 0, 1)), LIMDD_TERMINAL), 0x1);
        const LIMDD e1 = xc_makeedge(0, one, limdd_bundle(glimdd_lim_scalar(xc_w(3, 1, 2)), n0), &c1);
        const LIMDD e2 = xc_makeedge(0, one, limdd_bundle(glimdd_lim_scalar(xc_w(-3, -1, 2)), n0), &c2);
        const bool live = !limdd_edge_is_zero(e1) && !limdd_edge_is_zero(e2);
        xc_check(X, live && limdd_target(e1) == limdd_target(e2), "the two states of one orbit reach two targets (issue 1)");
        xc_check(X, live && limdd_label(e1) == LIMDD_LIM_IDENTITY && limdd_label(e2) == G->flip_at(1), "the roots are not I and X_1");
        xc_check(X, live && xc_node_is(limdd_target(e1), 0, one, limdd_bundle(glimdd_lim_scalar(xc_w(3, 1, 2)), n0), 0x1),
                 "the node is not 1.9's (I -> leaf, c -> n0), KT_0");
        xc_check(X, live && glimdd_node_stab(limdd_target(e1)) == GLIMDD_STAB_TRIVIAL, "the node's store is not trivial");
        break;
    }
    case 2: {
        /*
         * exa:omega2q (a) at k = 1, q = 2: the state with children |+>|0> low and (|0> + i|1>)|1> high, and the same with the
         * factor i on its high half: one target; Z_C = <w_4>
         * by glimdd_min_coset_x_data's zc2q on the node's own children and high label; the roots for the decision read:
         * for either decision each root the least of its coset under the node's store by brute force, with each edge its
         * state, and where the node's low child is n0 (design 1.9's orientation) its literal roots too. On 1 worker in a
         * fresh session n0, made first, has the lower index, so the other branch is not met; its check is the same.
         */
        snprintf(X->where, sizeof(X->where), "exa:omega2q (a) at (1,2,X)");
        const LIMDD_TARG n0 = limdd_makenode_flags(2, one, zero, 0x4);
        const LIMDD_TARG n1 = limdd_makenode_flags(1, limdd_bundle(LIMDD_LIM_IDENTITY, n0), limdd_bundle(glimdd_lim_scalar(xc_w(0, 1, 1)), n0), 0x0);
        const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, n0);
        const LIMDD h1 = limdd_bundle(xc_label_sets(0x4, 0, NULL, xc_w(1, 0, 1)), n1), h2 = limdd_bundle(xc_label_sets(0x4, 0, NULL, xc_w(0, 1, 1)), n1);
        const LIMDD e1 = xc_makeedge(0, lo, h1, &c1);
        const LIMDD e2 = xc_makeedge(0, lo, h2, &c2);
        const bool live = !limdd_edge_is_zero(e1) && !limdd_edge_is_zero(e2);
        if (!xc_check(X, live && limdd_target(e1) == limdd_target(e2), "the two states reach two targets (issue 2)")) break;
        lgo_cx in1[8], in2[8], got1[8], got2[8];
        xc_state(lo, 1, in1);
        xc_state(h1, 1, in1 + 4);
        xc_state(lo, 1, in2);
        xc_state(h2, 1, in2 + 4);
        xc_state(e1, 0, got1);
        xc_state(e2, 0, got2);
        xc_check(X, xc_veq(got1, in1, 8) && xc_veq(got2, in2, 8), "an edge does not denote its state");
        xc_check(X, xc_root_least(e1) && xc_root_least(e2), "a root is not the least of its coset under the node's store by brute force (def:snf)");
        const LIMDD_TARG t = limdd_target(e1);
        const LIMDD nl = limdd_node_low(t), nh = limdd_node_high(t);
        const glimdd_frame_t f = glimdd_scratch_open();
        const glimdd_xdata_t S0 = glimdd_xdata_load(glimdd_stab_at(1, limdd_target(nl)), 1);
        const glimdd_xdata_t S1 = glimdd_xdata_load(glimdd_stab_at(1, limdd_target(nh)), 1);
        LIMDD_LIM U = LIMDD_LIM_IDENTITY;
        bool zc = false;
        const LIMDD_LIM L = glimdd_min_coset_x_data(0, limdd_label(nh), &S0, &S1, &U, &zc);
        glimdd_scratch_close(f);
        xc_check(X, zc, "Z_C of the node's class is not <w_4> (zc2q)");
        xc_check(X, L == limdd_label(nh), "R4X on the node's own children and high label does not return that label");
        if (limdd_target(nl) == n0) {
            ctx->kept++;
            const xc_sdig_t d12 = { 0x6, 1 };
            xc_check(X, limdd_label(e1) == LIMDD_LIM_IDENTITY && limdd_label(e2) == xc_label_sets(0x2, 1, &d12, xc_w(1, 0, 1)),
                     "with n0 low, the roots are not I and X_1 R[12]^1");
        } else {
            ctx->swapped++;
        }
        break;
    }
    case 3: {
        /*
         * exa:omega2q (c) at k = 0 with X: the child |0> + 2|1>, the edge (2 X_1, n0) over n0 = |0> + |1>/2, and the high
         * label w_4q X_1: the untwisted candidate w_4q X_1 wins. Then the second state over the same child, L1 = w_4q^3 X_1
         * (D255, D257): its untwisted candidate w_4q^3 X_1 loses to the twisted one, w_4q^-3 X_1 = w_4q X_1 modulo <w_q>, so
         * the twisted run takes it to the first state's target, the union issue 2 is about. One target, no R2 decision.
         */
        const uint32_t q = glimdd_session.q;
        snprintf(X->where, sizeof(X->where), "exa:omega2q (c) at (0,%u,X)", q);
        const LIMDD_TARG n0 = limdd_makenode_flags(1, one, limdd_bundle(glimdd_lim_scalar(xc_w(1, 0, 2)), LIMDD_TERMINAL), 0x1);
        const xc_amp_t two = { 2, 0, 0, 0, 1 }, unit = { 1, 0, 0, 0, 1 };
        const LIMDD_LIM a = xc_label_sets(0x2, 0, NULL, xc_w(2, 0, 1));
        const LIMDD_LIM b = glimdd_lim_scalar(xc_root_weight(two, 4 * q, 1));
        const LIMDD e = xc_makeedge(0, limdd_bundle(a, n0), limdd_bundle(b, n0), &c1);
        xc_check(X, c1 == LGM4_ME_SAME, "the call does not end in a node over one target with the untwisted candidate kept");
        const LIMDD hl = limdd_bundle(xc_label_sets(0x2, 0, NULL, xc_root_weight(unit, 4 * q, 1)), n0);
        const bool live = !limdd_edge_is_zero(e);
        xc_check(X, live && xc_node_is(limdd_target(e), 0, limdd_bundle(LIMDD_LIM_IDENTITY, n0), hl, 0x1),
                 "the node is not 1.9's (I -> n0, w_4q X_1 -> n0), KT_0");
        xc_check(X, live && limdd_label(e) == a, "the root is not 2 X_1");
        xc_check(X, live && glimdd_node_stab(limdd_target(e)) == GLIMDD_STAB_TRIVIAL, "the node's store is not trivial");
        const LIMDD lo2 = limdd_bundle(a, n0), hi2 = limdd_bundle(glimdd_lim_scalar(xc_root_weight(two, 4 * q, 3)), n0);
        const LIMDD e2 = xc_makeedge(0, lo2, hi2, &c2);
        const bool live2 = !limdd_edge_is_zero(e2);
        xc_check(X, live && live2 && limdd_target(e2) == limdd_target(e),
                 "the second state, L1 = w_4q^3 X_1, reaches another target than the first (issue 2's union)");
        xc_check(X, c2 == LGM4_ME_TWIST, "the second state's call does not end with the twisted candidate taken");
        lgo_cx in2[4], got2[4];
        xc_state(lo2, 1, in2);
        xc_state(hi2, 1, in2 + 2);
        xc_state(e2, 0, got2);
        xc_check(X, xc_veq(got2, in2, 4), "the second state's edge does not denote its state");
        xc_check(X, live2 && xc_root_least(e2), "the second state's root is not the least of its coset under the node's store (def:snf)");
        break;
    }
    case 4: {
        /* issue 9, (1,2,X): |00> + |11>: the high label X_1 with scalar 1. */
        snprintf(X->where, sizeof(X->where), "issue 9 at (1,2,X)");
        const LIMDD_TARG n0 = limdd_makenode_flags(1, one, zero, 0x4);
        const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, n0), hi = limdd_bundle(G->flip_at(1), n0);
        const LIMDD e = xc_makeedge(0, lo, hi, &c1);
        xc_check(X, c1 == LGM4_ME_SAME, "the call does not end in a node over one target");
        xc_check(X, !limdd_edge_is_zero(e) && limdd_label(e) == LIMDD_LIM_IDENTITY && xc_node_is(limdd_target(e), 0, lo, hi, 0x0),
                 "the edge is not (I, (I -> n0, X_1 -> n0)) with word 0");
        break;
    }
    default: {
        /* ME2 with X, (0,2,X): |1>|+> and |0>|+>: one node (I -> leaf, 0), roots X_0 and I. */
        snprintf(X->where, sizeof(X->where), "ME2's dead low branch at (0,2,X)");
        const LIMDD e1 = xc_makeedge(0, zero, one, &c1), e2 = xc_makeedge(0, one, zero, &c2);
        xc_check(X, c1 == LGM4_ME_DEAD_LOW && c2 == LGM4_ME_DEAD_HIGH, "the calls do not end in ME2");
        const bool live = !limdd_edge_is_zero(e1) && !limdd_edge_is_zero(e2);
        xc_check(X, live && limdd_target(e1) == limdd_target(e2), "the two states of one orbit reach two nodes");
        xc_check(X, live && limdd_label(e1) == G->flip_at(0) && limdd_label(e2) == LIMDD_LIM_IDENTITY, "the roots are not X_0 and I");
        xc_check(X, live && limdd_node_low(limdd_target(e1)) == one && limdd_edge_is_zero(limdd_node_high(limdd_target(e1))),
                 "the node is not (I -> leaf, 0)");
        xc_check(X, live && xc_store_brute(limdd_target(e1)), "the node's store is not the brute-force store of |0>|+>");
        break;
    }
    }
    return 0;
}

static int
xc1b(void)
{
    xc_run_t X;
    xc_run_init(&X, "xc1", 0);
    xc1b_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.X = &X;
    static const struct {
        uint32_t row, n, k, q;
        bool exact;
    } rows[] = { { 0, 2, 0, 2, true }, { 1, 2, 0, 1, true }, { 2, 3, 1, 2, true }, { 3, 2, 0, 2, true }, { 3, 2, 0, 4, false },
                 { 3, 2, 0, 8, false }, { 4, 2, 1, 2, true }, { 5, 2, 0, 2, true } };
    for (uint32_t i = 0; i < sizeof(rows) / sizeof(rows[0]); i++) {
        ctx.row = rows[i].row;
        lgs_session_t S = lgs_session_of(rows[i].n, rows[i].k, rows[i].q, rows[i].exact ? QISQ2_MAP : COMP_HASHMAP, xc1b_session);
        S.x = true;
        S.workers = 1;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) return 1;
    }
    uint64_t c = 0, f = 0;
    char line[600];
    snprintf(line, sizeof(line), "xc1 (b): the regressions of design 1.9 and 7.6, %" PRIu64 " rows built by hand below the top call:"
             " exa:prop14-fails (b) one edge, (c) one target with roots I and X_1 (issue 1); exa:omega2q (a) one target and Z_C = <w_4>,"
             " each root the least of its coset by brute force; (c) the untwisted w_4q X_1 at q = 2 exact, 4 and 8 on floats, and"
             " w_4q^3 X_1 over the same child to the same target by the twisted run (issue 2);"
             " issue 9; ME2's dead low branch",
             ctx.rows);
    xc_line(&X, &c, &f, line);
    test_assert(ctx.kept + ctx.swapped == 1);
    test_assert(X.fails == 0);
    return 0;
}

/* --- xc4 (c): the word ME7 gives a node, on TBX4's literal rows through MakeEdge (design 1.9, 2.7; rule 4) ---------- */

/* A node of a literal row, k = 0: its children (earlier nodes of the row, the leaf or zero) and its high label. */
#define XC4C_LEAF (-1)
#define XC4C_ZERO (-2)

typedef struct {
    int8_t lo, hi;              /* earlier nodes of the row, XC4C_LEAF or XC4C_ZERO */
    uint8_t var;
    uint8_t x;                  /* the high label's X-part, bit j qubit j */
    uint8_t d[5];               /* its digit on qubit j alone */
    uint8_t num, den;           /* its scalar num / den */
    uint8_t word;               /* the node's word: as made below the top call; at the top the word ME7 must give */
} xc4c_node_t;

typedef struct {
    const char *name;
    uint32_t n, nnode;          /* the last node is the top call: MakeEdge(0, (I, w), (L1, w)) with w the node before it */
    xc4c_node_t node[8];
} xc4c_row_t;

/* Rows B, C and D below the top call: |0> and |0> + 1/2 |1> at var 2, then w = |0>|0> + |1>(|0> + 2|1>) at var 1. */
#define XC4C_BCD                                                                                                  \
    { XC4C_LEAF, XC4C_ZERO, 2, 0, { 0 }, 1, 1, 0x2 }, { XC4C_LEAF, XC4C_LEAF, 2, 0, { 0 }, 1, 2, 0x1 },           \
    { 0, 1, 1, 0x4, { 0 }, 2, 1, 0x3 }

static const xc4c_row_t xc4c_rows[] = {
    { "row B, L1 = R_4[1]", 3, 4, { XC4C_BCD, { 2, 2, 0, 0x0, { 0, 1 }, 1, 1, 0x3 } } },
    { "row C, L1 = R_4[1] X_1", 3, 4, { XC4C_BCD, { 2, 2, 0, 0x2, { 0, 1 }, 1, 1, 0x1 } } },
    { "row D, L1 = Z_1", 3, 4, { XC4C_BCD, { 2, 2, 0, 0x0, { 0, 2 }, 1, 1, 0x1 } } },
    { "row K, L1 = R_4[2] R_4[3] R_4[4]", 5, 7,
      { { XC4C_LEAF, XC4C_ZERO, 4, 0, { 0 }, 1, 1, 0x2 }, { 0, XC4C_ZERO, 3, 0, { 0 }, 1, 1, 0x2 },
        { 1, XC4C_ZERO, 2, 0, { 0 }, 1, 1, 0x2 }, { 0, 0, 3, 0x10, { 0 }, 1, 1, 0x0 }, { 3, 3, 2, 0x10, { 0 }, 1, 1, 0x0 },
        { 2, 4, 1, 0, { 0 }, 1, 1, 0x2 }, { 5, 5, 0, 0, { 0, 0, 1, 1, 1 }, 1, 1, 0x0 } } },
    { "row K4, L1 = R_4[2] R_4[3]^3 X_1", 4, 5,
      { { XC4C_LEAF, XC4C_ZERO, 3, 0, { 0 }, 1, 1, 0x2 }, { 0, XC4C_ZERO, 2, 0, { 0 }, 1, 1, 0x2 },
        { 0, 0, 2, 0x8, { 0 }, 1, 1, 0x0 }, { 1, 2, 1, 0x8, { 0 }, 1, 1, 0x2 }, { 3, 3, 0, 0x2, { 0, 0, 1, 3 }, 1, 1, 0x0 } } },
};
#define XC4C_NROWS ((uint32_t)(sizeof(xc4c_rows) / sizeof(xc4c_rows[0])))

typedef struct {
    xc_run_t *X;
    uint32_t row;
    uint64_t rows, nodes, fired;
} xc4c_ctx_t;

/* The high label of a literal node at var + 1, its digits on single qubits (k = 0), its scalar exact. */
static LIMDD_LIM
xc4c_label(const xc4c_node_t *N)
{
    xc_sdig_t sd[5];
    memset(sd, 0, sizeof(sd));
    uint32_t nd = 0;
    for (uint32_t j = 0; j < 5; j++)
        if (N->d[j] != 0) {
            sd[nd].set = UINT32_C(1) << j;
            sd[nd].dig = N->d[j];
            nd++;
        }
    return xc_label_sets(N->x, nd, sd, xc_w((int8_t)N->num, 0, N->den));
}

/*
 * One row in a session of its own on 1 worker: the nodes below the top call made by hand with their words (rule 4),
 * then MakeEdge(0, (I, w), (L1, w)), one target, so R2 decides nothing there: the edge (I, t) with t the row's node
 * (0, I -> w, L1 -> w) and the row's word, which is TBX's word of t's own edges; bit 63 KT_0 and rho of it; a node made
 * by hand with TBX's word on the same edges is t, and the table gains no node; t's store the brute-force store of its
 * state; the edge its state.
 */
static int
xc4c_session(const lgs_session_t *S)
{
    xc4c_ctx_t *ctx = (xc4c_ctx_t *)S->ctx;
    xc_run_t *X = ctx->X;
    const xc4c_row_t *R = &xc4c_rows[ctx->row];
    test_assert(glimdd_session.x && S->n == R->n && R->nnode >= 2 && R->nnode <= 8);
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    LIMDD_TARG t[8] = { 0 };
    snprintf(X->where, sizeof(X->where), "xc4 (c), %s at (%u,0,4,X)", R->name, R->n);
    for (uint32_t i = 0; i + 1 < R->nnode; i++) {
        const xc4c_node_t *N = &R->node[i];
        test_assert(N->lo < (int)i && N->hi < (int)i && N->lo != XC4C_ZERO);
        const LIMDD lo = N->lo == XC4C_LEAF ? one : limdd_bundle(LIMDD_LIM_IDENTITY, t[N->lo]);
        const LIMDD hi = N->hi == XC4C_ZERO ? zero : limdd_bundle(xc4c_label(N), N->hi == XC4C_LEAF ? LIMDD_TERMINAL : t[N->hi]);
        t[i] = limdd_makenode_flags(N->var, lo, hi, N->word);
        ctx->nodes++;
    }
    const xc4c_node_t *T = &R->node[R->nnode - 1];
    test_assert(T->var == 0 && T->lo == (int)R->nnode - 2 && T->hi == T->lo);
    const LIMDD lo = limdd_bundle(LIMDD_LIM_IDENTITY, t[T->lo]), hi = limdd_bundle(xc4c_label(T), t[T->lo]);
    int cls = -1;
    const LIMDD e = xc_makeedge(0, lo, hi, &cls);
    ctx->rows++;
    xc_check(X, cls == LGM4_ME_SAME, "MakeEdge does not end in a node over one target with the untwisted candidate kept");
    const bool node = !limdd_edge_is_zero(e) && limdd_target(e) != LIMDD_TERMINAL;
    if (!xc_check(X, node && limdd_label(e) == LIMDD_LIM_IDENTITY && xc_node_is(limdd_target(e), 0, lo, hi, T->word),
                  "the edge is not (I, (0, I -> w, L1 -> w)) with the row's word (ME7)"))
        return 0;
    const LIMDD_TARG u = limdd_target(e);
    if (T->word == 0x3) ctx->fired++;
    xc_check(X, xc_word_is_tbx(u), "the node does not carry TBX's word of its own edges, or bit 63 is not KT_0 and rho of it (ME7)");
    const size_t before = limdd_node_table_count();
    const LIMDD_TARG u2 = limdd_makenode_flags(0, lo, hi, glimdd_tflags(0, lo, hi));
    xc_check(X, u2 == u && limdd_node_table_count() == before, "a node made by hand with TBX's word on the same edges is another node");
    xc_check(X, xc_store_brute(u), "the node's store is not the brute-force store of its state");
    const uint32_t Nc = UINT32_C(1) << (R->n - 1);
    lgo_cx in[32], got[32];
    xc_state(lo, 1, in);
    xc_state(hi, 1, in + Nc);
    xc_state(e, 0, got);
    xc_check(X, xc_veq(got, in, 2 * Nc), "the edge does not denote |0>|w> + |1>|L1 w>");
    return 0;
}

static int
xc4c(void)
{
    xc_run_t X;
    xc_run_init(&X, "xc4", 0);
    xc4c_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.X = &X;
    for (uint32_t r = 0; r < XC4C_NROWS; r++) {
        ctx.row = r;
        lgs_session_t S = lgs_session_of(xc4c_rows[r].n, 0, 4, QISQ2_MAP, xc4c_session);
        S.x = true;
        S.workers = 1;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xc4 (c): %s failed\n", xc4c_rows[r].name);
            return 1;
        }
    }
    uint64_t c = 0, f = 0;
    char line[600];
    snprintf(line, sizeof(line), "xc4 (c): ME7's word on %" PRIu64 " literal rows of design 1.9 (TBX4's B, C, D, K, K4), %" PRIu64 " nodes built by"
             " hand below the top call, which is MakeEdge on one target: the node the row's (KT_0 and rho on %" PRIu64 " row, B, where TBX4"
             " fires), TBX's word of its edges, the node a list built by hand with that word makes, its store the brute force's",
             ctx.rows, ctx.nodes, ctx.fired);
    xc_line(&X, &c, &f, line);
    test_assert(ctx.rows == XC4C_NROWS && ctx.fired == 1);
    test_assert(X.fails == 0);
    return 0;
}

/* --- xc5 and xc6 (a): pools of states (design 7.1) ---------------------------------------------------------------- */

#define XC_POOL 24

typedef struct {
    xc_run_t *X5, *X6;
    bool counts;                        /* xc6 (a): the cell's full n, per-level counts; else xc5 */
    uint64_t states, pairs, equiv, inequiv, prefiltered, rebuilds, nodes, counted;
} xc_pool_ctx_t;

/* An orbit invariant of v: its moduli sorted, relative to the largest, rounded; a LIM permutes and scales them alike. */
static uint64_t
xc_invariant(const lgo_cx *v, uint32_t N)
{
    double m[64], mx = 0.0;
    for (uint32_t y = 0; y < N; y++) {
        m[y] = lgo_cnorm2(v[y]);
        mx = fmax(mx, m[y]);
    }
    for (uint32_t i = 1; i < N; i++)
        for (uint32_t j = i; j > 0 && m[j - 1] > m[j]; j--) {
            const double t = m[j];
            m[j] = m[j - 1];
            m[j - 1] = t;
        }
    uint64_t h = 0x494e56;
    for (uint32_t y = 0; y < N; y++) h = lgs_hash(h, (uint64_t)llround(1e6 * m[y] / mx));
    return h;
}

/* A state of the pool: random over AL12, or of a family the canonical form treats apart. */
static void
xc_pool_state(xc_run_t *X, uint32_t n, uint32_t i, xc_amp_t *a)
{
    const uint32_t N = UINT32_C(1) << n;
    for (uint32_t y = 0; y < N; y++) a[y] = xc_al12[0];
    switch (i % 8) {
    case 0: a[0] = xc_al12[1]; a[N - 1] = xc_al12[1 + xc_below(X, 11)]; break;          /* GHZ-like */
    case 1: a[xc_below(X, N)] = xc_al12[1 + xc_below(X, 11)]; break;                     /* a basis state */
    case 2:                                                                               /* a coset of a parity */
        for (uint32_t y = 0; y < N; y++)
            if ((__builtin_popcount(y & (N - 1 - (i / 8))) & 1u) == 0) a[y] = xc_al12[1];
        break;
    case 3:                                                                               /* phases on every basis state */
        for (uint32_t y = 0; y < N; y++) a[y] = xc_w8[xc_below(X, 8)];
        break;
    default: xc_rand_amps(X, N, 2 + i % 4, a); break;
    }
}

static int
xc_pool_session(const lgs_session_t *S)
{
    xc_pool_ctx_t *ctx = (xc_pool_ctx_t *)S->ctx;
    xc_run_t *X = ctx->counts ? ctx->X6 : ctx->X5;
    const uint32_t n = S->n, k = S->k, q = S->q, N = UINT32_C(1) << n;
    lgo_group_t Gn;
    lgo_group_init(&Gn, (int)n, (int)k, (int)q, true);
    LIMDD e[XC_POOL];
    lgo_cx v[XC_POOL][32];
    uint64_t inv[XC_POOL];
    xc_walk_t *W = (xc_walk_t *)malloc(sizeof(xc_walk_t));
    test_assert(W != NULL);
    for (uint32_t i = 0; i < XC_POOL; i++) {
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) pool state %u", n, k, q, i);
        xc_amp_t a[32];
        xc_pool_state(X, n, i, a);
        EVBDD_WGT w[32];
        for (uint32_t y = 0; y < N; y++) {
            w[y] = xc_amp_weight(a[y]);
            v[i][y] = xc_amp_value(a[y]);
        }
        e[i] = xc_direct(w, 0, 0, 0, NULL);
        inv[i] = xc_invariant(v[i], N);
        ctx->states++;
        lgo_cx got[32];
        xc_state(e[i], 0, got);
        xc_check(X, xc_veq(got, v[i], N), "the edge does not denote its state");
        xc_check(X, xc_same_edge(xc_bd1(w), e[i]), "BD1 gives another edge than the direct build of the same state");
        if (ctx->counts) {
            int quasi[LGO_MAX_QUBITS] = { 0 }, stored[LGO_MAX_QUBITS] = { 0 };
            lgo_level_counts((int)n, (int)k, (int)q, true, v[i], quasi, stored);
            size_t ls[LGO_MAX_QUBITS] = { 0 }, lq[LGO_MAX_QUBITS] = { 0 };
            (void)limdd_quasi_counts(e[i], ls, lq, n);
            bool same = true;
            for (uint32_t l = 0; l < n; l++) same = same && ls[l] == (size_t)stored[l] && lq[l] == (size_t)quasi[l];
            ctx->counted++;
            xc_check(X, same, "limdd_quasi_counts is not lgo_level_counts (prop:counts)");
        }
    }
    if (!ctx->counts) {
        /* One target iff equivalent (thm:canon (c)), over every pair, the invariant first. */
        for (uint32_t i = 0; i < XC_POOL; i++)
            for (uint32_t j = i + 1; j < XC_POOL; j++) {
                snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) pool states %u and %u", n, k, q, i, j);
                const bool same = limdd_target(e[i]) == limdd_target(e[j]);
                ctx->pairs++;
                bool eq = false;
                if (inv[i] != inv[j]) ctx->prefiltered++;
                else eq = lgo_equiv(&Gn, v[i], v[j], NULL);
                if (eq) ctx->equiv++;
                else ctx->inequiv++;
                xc_check(X, same == eq, same ? "one target for two states that are not equivalent" : "two targets for equivalent states");
            }
        /* The rebuild of h phi on phi's target, with h A reduced. */
        for (uint32_t i = 0; i < XC_POOL; i += 3) {
            snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) pool state %u under a random LIM", n, k, q, i);
            const LIMDD_LIM h = xc_rand_label(X, 0, true);
            const LIMDD he = xc_times(h, e[i]);
            EVBDD_WGT w[32];
            xc_state_w(he, 0, w);
            const LIMDD r = xc_direct(w, 0, 0, 0, NULL);
            ctx->rebuilds++;
            xc_check(X, !limdd_edge_is_zero(r) && limdd_target(r) == limdd_target(e[i]), "h phi reaches another target than phi");
            xc_check(X, xc_same_edge(r, glimdd_edge_canonical(0, he)), "h phi's edge is not h A reduced on phi's target");
        }
        /* Every node reached: not skippable, no two equal edges, a live low edge I, R2. */
        for (uint32_t i = 0; i < XC_POOL; i++) {
            if (xc_walk(e[i], W)) {
                xc_check(X, false, "a walk failed");
                continue;
            }
            for (uint32_t j = 0; j < W->n; j++) {
                const LIMDD_TARG t = W->t[j];
                const uint32_t u = limdd_node_var(t);
                snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) pool state %u, the node at var %u", n, k, q, i, u);
                lgo_group_t Gu;
                lgo_group_init(&Gu, (int)(n - u), (int)k, (int)q, true);
                lgo_cx w[32];
                xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, t), u, w);
                const LIMDD lo = limdd_node_low(t), hi = limdd_node_high(t);
                ctx->nodes++;
                xc_check(X, !lgo_skippable(&Gu, w), "a stored node is skippable (thm:canon (b))");
                xc_check(X, lo != hi, "a node has two equal edges");
                xc_check(X, !limdd_edge_is_zero(lo) && limdd_label(lo) == LIMDD_LIM_IDENTITY, "a node has a zero low edge or a low label other than I");
                xc_check(X, limdd_edge_is_zero(hi) || limdd_target(lo) <= limdd_target(hi), "a node's low target follows its high one (R2)");
                xc_check(X, xc_word_is_tbx(t), "a node does not carry TBX's word of its own edges (ME7)");
            }
        }
    }
    free(W);
    return 0;
}

static int
xc_pools(bool want5, bool want6)
{
    xc_run_t X5, X6;
    xc_run_init(&X5, "xc5", 0x58433561);
    xc_run_init(&X6, "xc6", 0x58433661);
    xc_pool_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.X5 = &X5;
    ctx.X6 = &X6;
    uint64_t s5 = 0, s6 = 0;
    for (int pass = 0; pass < 2; pass++) {
        if ((pass == 0 && !want5) || (pass == 1 && !want6)) continue;
        ctx.counts = pass == 1;
        for (uint32_t c = 0; c < XC_NCELL; c++) {
            uint32_t n = xc_cells[c].n;
            const uint32_t k = xc_cells[c].k, q = xc_cells[c].q;
            if (!ctx.counts)
                while (n > 2 && xc_gsize(n, k, q) > XC_BUDGET) n--;
            lgs_session_t S = lgs_session_of(n, k, q, xc_backend(q), xc_pool_session);
            S.x = true;
            S.ctx = &ctx;
            if (lgs_session_run(&S)) {
                fprintf(stderr, "xc_pools: cell (%u,%u,%u,X)\n", n, k, q);
                return 1;
            }
        }
        if (pass == 0) s5 = ctx.states;
        else s6 = ctx.states - s5;
    }
    uint64_t c = 0, f = 0;
    char line[600];
    if (want5) {
        snprintf(line, sizeof(line), "xc5: pools of %d states on %u cells (n the largest whose group the brute force affords), %" PRIu64 " states:"
                 " equal states equal edges (BD1, the direct build); one target iff lgo_equiv on %" PRIu64 " pairs (%" PRIu64 " equivalent, %" PRIu64
                 " not, %" PRIu64 " told apart by an invariant first); %" PRIu64 " rebuilds of h phi; %" PRIu64 " nodes reached, none skippable,"
                 " none with two equal edges or a zero low edge, R2 and TBX's word of its edges at each",
                 XC_POOL, XC_NCELL, s5, ctx.pairs, ctx.equiv, ctx.inequiv, ctx.prefiltered, ctx.rebuilds, ctx.nodes);
        xc_line(&X5, &c, &f, line);
        test_assert(ctx.equiv > 0 && ctx.rebuilds > 0);
    }
    if (want6) {
        c = f = 0;
        snprintf(line, sizeof(line), "xc6 (a): the grid of design 7.3, %u cells, %" PRIu64 " states: limdd_quasi_counts = lgo_level_counts, level by"
                 " level (prop:counts), each state its edge, BD1 the direct build's", XC_NCELL, s6);
        xc_line(&X6, &c, &f, line);
        test_assert(ctx.counted == s6);
    }
    test_assert(X5.fails + X6.fails == 0);
    return 0;
}

/* --- xc7: the oracles of xc1 to xc6 on every vector of the alphabets (design 7.1, 7.3) ----------------------------- */

/* The largest group modulo phase whose enumeration xc7 makes for every vector (the root's coset, the equivalence). */
#define XC7_BUDGET (UINT64_C(1) << 12)
/* The most lgo_equiv calls between two targets' first vectors one session makes. */
#define XC7_PAIRS 20000

typedef struct {
    xc_run_t *X;
    uint32_t na;                        /* the alphabet: its size, its values */
    const xc_amp_t *al;
    uint64_t vectors, calls, cls[9], nodes, cosets, equiv, apart, apart_skipped, targets, past;
} xc7_ctx_t;

/*
 * Open tables keyed by a node index (0 is no node): the nodes met in a session, and the root targets with the place of
 * their first vector. cap a power of two; at most half full, past that a key is not put (xc7 counts it, never silently).
 */
typedef struct {
    LIMDD_TARG *key;
    uint32_t *val;
    uint32_t cap, n;
} xc7_map_t;

static int
xc7_map_init(xc7_map_t *m, uint32_t cap)
{
    m->key = (LIMDD_TARG *)calloc(cap, sizeof(LIMDD_TARG));
    m->val = (uint32_t *)calloc(cap, sizeof(uint32_t));
    m->cap = cap;
    m->n = 0;
    return m->key == NULL || m->val == NULL;
}

static void
xc7_map_free(xc7_map_t *m)
{
    free(m->key);
    free(m->val);
}

/* The slot of t: the one that holds it, or the empty one where it would go. */
static uint32_t
xc7_map_slot(const xc7_map_t *m, LIMDD_TARG t)
{
    uint32_t i = (uint32_t)lgs_mix(t) & (m->cap - 1);
    while (m->key[i] != 0 && m->key[i] != t) i = (i + 1) & (m->cap - 1);
    return i;
}

static int
xc7_session(const lgs_session_t *S)
{
    xc7_ctx_t *ctx = (xc7_ctx_t *)S->ctx;
    xc_run_t *X = ctx->X;
    const uint32_t n = S->n, k = S->k, q = S->q, N = UINT32_C(1) << n;
    const bool brute = xc_gsize(n, k, q) <= XC7_BUDGET;
    lgo_group_t Gl[LGO_MAX_QUBITS + 1];
    for (uint32_t l = 0; l < n; l++) lgo_group_init(&Gl[l], (int)(n - l), (int)k, (int)q, true);
    xc_og_t O0;
    if (xc_og(0, &O0)) return 1;
    /* Room for the root targets and the nodes met: at n = 4 (full scale) far more than at n <= 3. */
    const uint32_t tmax = n == 4 ? UINT32_C(1) << 17 : UINT32_C(1) << 14;
    xc7_map_t tm, sm;
    memset(&tm, 0, sizeof(tm));
    memset(&sm, 0, sizeof(sm));
    lgo_cx(*tv)[16] = (lgo_cx(*)[16])calloc(tmax, sizeof(*tv));
    uint64_t *tinv = (uint64_t *)calloc(tmax, sizeof(uint64_t));
    xc_walk_t *W = (xc_walk_t *)malloc(sizeof(xc_walk_t));
    test_assert(xc7_map_init(&tm, 2 * tmax) == 0 && xc7_map_init(&sm, n == 4 ? UINT32_C(1) << 21 : UINT32_C(1) << 15) == 0);
    test_assert(tv != NULL && tinv != NULL && W != NULL && N <= 16);
    uint32_t nt = 0;
    uint64_t total = 1;
    for (uint32_t y = 0; y < N; y++) total *= ctx->na;
    for (uint64_t code = 1; code < total; code++) {
        uint64_t r = code;
        xc_amp_t a[16];
        EVBDD_WGT w[16];
        lgo_cx v[16];
        bool any = false;
        for (uint32_t y = 0; y < N; y++) {
            a[y] = ctx->al[r % ctx->na];
            r /= ctx->na;
            w[y] = xc_amp_weight(a[y]);
            v[y] = xc_amp_value(a[y]);
            any = any || !xc_amp_is_zero(a[y]);
        }
        if (!any) continue;
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) vector %" PRIu64, n, k, q, code);
        uint8_t cls[16];
        memset(cls, 0xff, sizeof(cls));
        const LIMDD e = xc_direct(w, 0, 0, 0, cls);
        ctx->vectors++;
        lgo_cx got[16];
        xc_state(e, 0, got);
        xc_check(X, xc_veq(got, v, N), "the edge does not denote its vector");
        xc_check(X, xc_same_edge(xc_bd1(w), e), "BD1 gives another edge than the direct build");
        int quasi[LGO_MAX_QUBITS] = { 0 }, stored[LGO_MAX_QUBITS] = { 0 };
        lgo_level_counts((int)n, (int)k, (int)q, true, v, quasi, stored);
        size_t ls[LGO_MAX_QUBITS] = { 0 }, lq[LGO_MAX_QUBITS] = { 0 };
        (void)limdd_quasi_counts(e, ls, lq, n);
        bool same = true;
        for (uint32_t l = 0; l < n; l++) same = same && ls[l] == (size_t)stored[l] && lq[l] == (size_t)quasi[l];
        xc_check(X, same, "limdd_quasi_counts is not lgo_level_counts (prop:counts)");
        /* Every call: zero iff its residual is, a skip iff it is skippable. */
        for (uint32_t l = 0; l < n; l++) {
            const uint32_t R = UINT32_C(1) << (n - l);
            for (uint32_t y = 0; y < (UINT32_C(1) << l); y++) {
                const uint8_t c = cls[(UINT32_C(1) << l) - 1 + y];
                ctx->calls++;
                if (c < 9) ctx->cls[c]++;
                const lgo_cx *res = v + (size_t)y * R;
                const bool z = lgo_vnorm(res, R) == 0.0;
                if (z) {
                    xc_check(X, c == LGM4_ME_ZERO, "a zero residual does not end in ME1");
                    continue;
                }
                const bool sk = lgo_skippable(&Gl[l], res);
                xc_check(X, sk == (c == LGM4_ME_SKIP || c == LGM4_ME_EQUAL), "a call skips iff its residual is skippable, and does not");
            }
        }
        if (limdd_edge_is_zero(e)) continue;
        const LIMDD_TARG t = limdd_target(e);
        const uint32_t lt = t == LIMDD_TERMINAL ? n : limdd_node_var(t);
        xc_check(X, !xc_x_on(limdd_label(e), 0, lt), "the root label has a bit flip on a level the edge skips (lem:xzero)");
        /* The nodes reached, each once in the session. */
        if (xc_walk(e, W)) {
            xc_check(X, false, "a walk failed");
            continue;
        }
        for (uint32_t j = 0; j < W->n; j++) {
            const uint32_t slot = xc7_map_slot(&sm, W->t[j]);
            if (sm.key[slot] == W->t[j]) continue;
            if (2 * (sm.n + 1) > sm.cap) {
                ctx->past++;
                continue;
            }
            sm.key[slot] = W->t[j];
            sm.n++;
            const LIMDD_TARG u = W->t[j];
            const uint32_t uv = limdd_node_var(u);
            lgo_cx s[16];
            xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, u), uv, s);
            const LIMDD lo = limdd_node_low(u), hi = limdd_node_high(u);
            ctx->nodes++;
            xc_check(X, !lgo_skippable(&Gl[uv], s), "a stored node is skippable");
            xc_check(X, lo != hi && !limdd_edge_is_zero(lo) && limdd_label(lo) == LIMDD_LIM_IDENTITY, "a node with two equal edges, or a zero or labelled low edge");
            xc_check(X, limdd_edge_is_zero(hi) || limdd_target(lo) <= limdd_target(hi), "a node's low target follows its high one (R2)");
            xc_check(X, xc_word_is_tbx(u), "a node does not carry TBX's word of its own edges (ME7)");
        }
        if (!brute) continue;
        /* The root label the least of its coset (xc3), and one target iff equivalent (xc5). */
        lgo_lim_t g;
        if (lgo4_from_lim(&O0.G, 0, O0.col, limdd_label(e), &g)) {
            xc_check(X, false, "the root label could not be read by the oracle");
            continue;
        }
        lgo_cx lifted[16], st[16];
        xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, t), lt, st);
        lgo_lift(st, (int)(n - lt), (int)lt, lifted);
        lgo_set_t Sb, Co;
        lgo_set_init(&Sb, &O0.G);
        lgo_set_init(&Co, &O0.G);
        lgo_stab(&O0.G, lifted, &Sb);
        lgo_coset(&g, &Sb, &Co);
        const lgo_lim_t mn = lgo_set_min(&Co);
        ctx->cosets++;
        xc_check(X, lgo_cmp(&O0.G, &mn, &g) == 0, "the root label is not the least of its coset (def:snf)");
        lgo_set_free(&Sb);
        lgo_set_free(&Co);
        const uint32_t ts = xc7_map_slot(&tm, t);
        if (tm.key[ts] == t) {
            ctx->equiv++;
            xc_check(X, lgo_equiv(&O0.G, tv[tm.val[ts]], v, NULL), "two vectors of one target are not equivalent");
        } else if (nt == tmax) {
            ctx->past++;
        } else {
            tm.key[ts] = t;
            tm.val[ts] = nt;
            tm.n++;
            memcpy(tv[nt], v, N * sizeof(lgo_cx));
            /* The per-level counts, which brute force checked above, are an invariant of the orbit too (prop:counts). */
            uint64_t iv = xc_invariant(v, N);
            for (uint32_t l = 0; l < n; l++) iv = lgs_hash(lgs_hash(iv, (uint64_t)quasi[l]), (uint64_t)stored[l]);
            tinv[nt] = iv;
            nt++;
        }
    }
    /* Two targets: their first vectors not equivalent, where the invariant does not tell them apart already. */
    uint64_t budget = XC7_PAIRS;
    for (uint32_t i = 0; brute && i < nt; i++)
        for (uint32_t j = i + 1; j < nt; j++) {
            if (tinv[i] != tinv[j]) continue;
            if (budget == 0) {
                ctx->apart_skipped++;
                continue;
            }
            budget--;
            ctx->apart++;
            snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) the first vectors of two targets", n, k, q);
            xc_check(X, !lgo_equiv(&O0.G, tv[i], tv[j], NULL), "two targets for equivalent vectors");
        }
    ctx->targets += nt;
    xc7_map_free(&tm);
    xc7_map_free(&sm);
    free(tv);
    free(tinv);
    free(W);
    return 0;
}

static int
xc7(void)
{
    xc_run_t X;
    xc_run_init(&X, "xc7", 0);
    xc7_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.X = &X;
    static const xc_amp_t al2[4] = { { 0, 0, 0, 0, 1 }, { 1, 0, 0, 0, 1 }, { -1, 0, 0, 0, 1 }, { 0, 0, 1, 0, 1 } };
    static const xc_amp_t al3[3] = { { 0, 0, 0, 0, 1 }, { 1, 0, 0, 0, 1 }, { -1, 0, 0, 0, 1 } };
    static const xc_amp_t al4[2] = { { 0, 0, 0, 0, 1 }, { 1, 0, 0, 0, 1 } };
    uint64_t sessions = 0;
    for (uint32_t n = 1; n <= (xc_full ? 4u : 3u); n++) {
        for (uint32_t c = 0; c < XC_NCELL; c++) {
            const uint32_t k = xc_cells[c].k, q = xc_cells[c].q;
            if (n > xc_cells[c].n) continue;
            ctx.al = n == 1 ? xc_al12 : n == 2 ? al2 : n == 3 ? al3 : al4;
            ctx.na = n == 1 ? 12 : n == 2 ? 4 : n == 3 ? 3 : 2;
            lgs_session_t S = lgs_session_of(n, k, q, xc_backend(q), xc7_session);
            S.x = true;
            S.ctx = &ctx;
            /* n = 4 (full scale): 2^16 vectors in one session hold far more nodes and stores than 2^14 buckets. */
            if (n == 4) S.node_t = S.body_t = S.lim_t = S.stab_t = (size_t)1 << 20;
            if (lgs_session_run(&S)) {
                fprintf(stderr, "xc7: (%u,%u,%u,X)\n", n, k, q);
                return 1;
            }
            sessions++;
        }
    }
    uint64_t c = 0, f = 0;
    char line[700];
    snprintf(line, sizeof(line), "xc7: every vector of AL12 for n = 1, {0, 1, -1, i} for n = 2, {0, 1, -1} for n = 3%s on the cells of design 7.3,"
             " %" PRIu64 " sessions, %" PRIu64 " vectors, %" PRIu64 " calls (ME1 %" PRIu64 ", ME2 %" PRIu64 " and %" PRIu64 ", ME3 %" PRIu64 ", ME6 %" PRIu64
             ", node %" PRIu64 ", swap %" PRIu64 ", one target %" PRIu64 ", twisted win %" PRIu64 "): edge, BD1, counts, skips, %" PRIu64
             " nodes (each with TBX's word of its edges); where the group has at most 2^12 elements the root least of its coset on %" PRIu64 ", one target iff equivalent on %" PRIu64
             " vectors and %" PRIu64 " pairs of targets (%" PRIu64 " pairs past the budget; %" PRIu64 " nodes or targets past the tables' room)",
             xc_full ? ", {0, 1} for n = 4" : "", sessions, ctx.vectors, ctx.calls, ctx.cls[0], ctx.cls[1], ctx.cls[2], ctx.cls[3], ctx.cls[4], ctx.cls[5],
             ctx.cls[6], ctx.cls[7], ctx.cls[8], ctx.nodes, ctx.cosets, ctx.equiv, ctx.apart, ctx.apart_skipped, ctx.past);
    xc_line(&X, &c, &f, line);
    test_assert(X.fails == 0 && (xc_full || ctx.past == 0));
    return 0;
}

/* --- xc8: floats, the noise arms of milestone M3 with X, and the sector at N = 2q (design 3.4, 7.1) ------------------- */

typedef struct {
    xc_run_t *X;
    uint64_t rebuilds[2], sectors;
    bool mod2;
} xc8_ctx_t;

typedef struct {
    const lgo_cx *a;
    uint32_t n;
} xc8_amps_t;

static EVBDD_WGT
xc8_fn(uint64_t y, void *ctx)
{
    const xc8_amps_t *A = (const xc8_amps_t *)ctx;
    const lgo_cx a = A->a[lgs_rev(y, A->n)];
    return lgo_cabs(a) < 1e-12 ? EVBDD_ZERO : complex_lookup(a.re, a.im);
}

static double
xc8_unit(xc_run_t *X)
{
    return (double)(xc_rand(X) >> 11) / 9007199254740992.0;
}

/*
 * One base state in a session of its own (so in a weight table of its own), built free of noise, then three times under
 * noise: the unit arm, amplitudes in <w_q> and 0 under relative noise up to 2e-11, which the snap to 1 of the clean decides;
 * the modulus-2 arm, amplitudes also 2 w_q^j, under noise of the phase alone. Each rebuild reaches the noise-free target
 * with the same per-level counts. Half the bases have every second amplitude the one before times a power of w_q.
 */
static int
xc8_noise_session(const lgs_session_t *S)
{
    xc8_ctx_t *ctx = (xc8_ctx_t *)S->ctx;
    xc_run_t *X = ctx->X;
    const uint32_t n = S->n, N = UINT32_C(1) << n, q = S->q;
    lgo_cx al[40];
    uint32_t na = 0;
    for (uint32_t j = 0; j < q; j++) al[na++] = lgo_omega((long)q, (long)j);
    al[na++] = lgo_c(0.0, 0.0);
    if (ctx->mod2)
        for (uint32_t j = 0; j < q; j++) al[na++] = lgo_cscale(lgo_omega((long)q, (long)j), 2.0);
    lgo_cx base[32], noisy[32];
    for (uint32_t y = 0; y < N; y++) base[y] = al[xc_below(X, na)];
    const bool pairs = (xc_rand(X) & 1) != 0;
    const lgo_cx z = lgo_omega((long)q, (long)xc_below(X, q));
    if (pairs)
        for (uint32_t y = 0; y < N; y += 2) base[y + 1] = lgo_cmul(z, base[y]);
    if (lgo_vnorm(base, N) == 0.0) {
        base[0] = lgo_c(1.0, 0.0);
        if (pairs) base[1] = z;
    }
    xc8_amps_t A0 = { base, n };
    const LIMDD e0 = glimdd_from_amps(xc8_fn, &A0);
    size_t s0[LGO_MAX_QUBITS] = { 0 }, q0[LGO_MAX_QUBITS] = { 0 };
    (void)limdd_quasi_counts(e0, s0, q0, n);
    const double m = 2e-11;
    for (int rep = 0; rep < 3; rep++) {
        for (uint32_t y = 0; y < N; y++) {
            const double er = (xc_rand(X) & 1 ? m : -m) * xc8_unit(X), ei = (xc_rand(X) & 1 ? m : -m) * xc8_unit(X);
            if (lgo_cabs(base[y]) == 0.0) noisy[y] = base[y];
            else if (ctx->mod2) noisy[y] = lgo_cmul(base[y], lgo_c(cos(ei), sin(ei)));
            else noisy[y] = lgo_cmul(base[y], lgo_c(1.0 + er, ei));
        }
        xc8_amps_t A1 = { noisy, n };
        const LIMDD e1 = glimdd_from_amps(xc8_fn, &A1);
        size_t s1[LGO_MAX_QUBITS] = { 0 }, q1[LGO_MAX_QUBITS] = { 0 };
        (void)limdd_quasi_counts(e1, s1, q1, n);
        ctx->rebuilds[ctx->mod2 ? 1 : 0]++;
        bool same = !limdd_edge_is_zero(e1) && limdd_target(e1) == limdd_target(e0);
        for (uint32_t i = 0; i < n; i++) same = same && s1[i] == s0[i] && q1[i] == q0[i];
        xc_check(X, same, "a noisy rebuild reaches another target or other counts than the noise-free state");
    }
    return 0;
}

/*
 * The sector at N = 2q on floats (MX7 calls it there with the odd lift): values of moduli 0.3, 1 and 2 at the angle
 * 2 pi j / N, moved by 0, by half the float band below (on the boundary, so sector j), by a quarter sector above (j), and
 * by four bands below (j - 1).
 */
static int
xc8_sector_session(const lgs_session_t *S)
{
    xc8_ctx_t *ctx = (xc8_ctx_t *)S->ctx;
    xc_run_t *X = ctx->X;
    const uint32_t N = 2 * S->q;
    const double tau = limdd_lim_float_tol(), u = LGO_TAU / (double)N;
    static const double mods[3] = { 0.3, 1.0, 2.0 };
    for (uint32_t j = 0; j < N; j++)
        for (uint32_t mi = 0; mi < 3; mi++) {
            const double d[4] = { 0.0, -0.5 * tau, 0.25 * u, -4.0 * tau };
            const uint32_t want[4] = { j, j, j, (j + N - 1) % N };
            for (uint32_t i = 0; i < 4; i++) {
                const double a = LGO_TAU * (double)j / (double)N + d[i];
                const EVBDD_WGT w = complex_lookup(mods[mi] * cos(a), mods[mi] * sin(a));
                snprintf(X->where, sizeof(X->where), "q = %u, N = %u, j = %u, modulus %g, offset %d", S->q, N, j, mods[mi], (int)i);
                ctx->sectors++;
                xc_check(X, glimdd_wgt_sector(w, N) == want[i], "glimdd_wgt_sector at N = 2q is not the sector the angle lies in");
            }
        }
    return 0;
}

static int
xc8(void)
{
    xc_run_t X;
    xc_run_init(&X, "xc8", 0x58433861);
    xc8_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.X = &X;
    static const xc_cell_t ncells[] = { { 2, 0, 2 }, { 3, 0, 2 }, { 3, 0, 4 }, { 3, 1, 2 }, { 3, 0, 3 }, { 3, 1, 4 }, { 3, 0, 8 }, { 2, 0, 8 },
                                        { 4, 0, 8 }, { 4, 1, 4 } };
    const uint32_t bases = xc_full ? 40 : 20;
    uint64_t sessions = 0;
    for (int arm = 0; arm < 2; arm++) {
        ctx.mod2 = arm == 1;
        for (size_t c = 0; c < sizeof(ncells) / sizeof(ncells[0]); c++)
            for (uint32_t b = 0; b < bases; b++) {
                snprintf(X.where, sizeof(X.where), "(%u,%u,%u,X) on floats, %s arm, base %u", ncells[c].n, ncells[c].k, ncells[c].q, arm ? "the modulus-2" : "the unit", b);
                lgs_session_t S = lgs_session_of(ncells[c].n, ncells[c].k, ncells[c].q, COMP_HASHMAP, xc8_noise_session);
                S.x = true;
                S.ctx = &ctx;
                if (lgs_session_run(&S)) return 1;
                sessions++;
            }
    }
    static const uint32_t sq[4] = { 2, 3, 4, 8 };
    for (uint32_t i = 0; i < 4; i++) {
        lgs_session_t S = lgs_session_of(1, 0, sq[i], COMP_HASHMAP, xc8_sector_session);
        S.x = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) return 1;
    }
    uint64_t c = 0, f = 0;
    char line[600];
    snprintf(line, sizeof(line), "xc8: the noise test of milestone M3 with X on floats, %" PRIu64 " sessions, a base each: %" PRIu64 " noisy rebuilds on"
             " the unit arm and %" PRIu64 " on the modulus-2 arm reach the noise-free target and counts; the sector at N = 2q at q = 2, 3, 4, 8"
             " around its boundaries, %" PRIu64 " values",
             sessions, ctx.rebuilds[0], ctx.rebuilds[1], ctx.sectors);
    xc_line(&X, &c, &f, line);
    test_assert(X.fails == 0);
    return 0;
}

/* --- xc9: L2 with X on floats (design 4, 7.1) ---------------------------------------------------------------------- */

typedef struct {
    xc_run_t *X;
    uint64_t states, nodes;
} xc9_ctx_t;

static int
xc9_session(const lgs_session_t *S)
{
    xc9_ctx_t *ctx = (xc9_ctx_t *)S->ctx;
    xc_run_t *X = ctx->X;
    const uint32_t n = S->n, k = S->k, q = S->q, N = UINT32_C(1) << n;
    test_assert(limdd_get_l2());
    xc_walk_t *W = (xc_walk_t *)malloc(sizeof(xc_walk_t));
    test_assert(W != NULL);
    for (uint32_t i = 0; i < XC_POOL; i++) {
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) under L2, state %u", n, k, q, i);
        xc_amp_t a[32];
        xc_pool_state(X, n, i, a);
        EVBDD_WGT w[32];
        lgo_cx v[32], got[32];
        for (uint32_t y = 0; y < N; y++) {
            w[y] = xc_amp_weight(a[y]);
            v[y] = xc_amp_value(a[y]);
        }
        const LIMDD e = xc_bd1(w);
        ctx->states++;
        xc_state(e, 0, got);
        xc_check(X, xc_veq(got, v, N), "the edge does not denote its state under L2");
        int quasi[LGO_MAX_QUBITS] = { 0 }, stored[LGO_MAX_QUBITS] = { 0 };
        lgo_level_counts((int)n, (int)k, (int)q, true, v, quasi, stored);
        size_t ls[LGO_MAX_QUBITS] = { 0 }, lq[LGO_MAX_QUBITS] = { 0 };
        (void)limdd_quasi_counts(e, ls, lq, n);
        bool same = true;
        for (uint32_t l = 0; l < n; l++) same = same && ls[l] == (size_t)stored[l] && lq[l] == (size_t)quasi[l];
        xc_check(X, same, "the per-level counts under L2 are not those of the orbits (low normalisation's)");
        const complex_t r = weight_as_complex(limdd_group->weight(limdd_label(e)));
        xc_check(X, fabs(hypot((double)r.r, (double)r.i) - lgo_vnorm(v, N)) <= 1e-9 * fmax(1.0, lgo_vnorm(v, N)), "the root's |scalar| is not the state's norm");
        if (xc_walk(e, W)) {
            xc_check(X, false, "a walk failed");
            continue;
        }
        for (uint32_t j = 0; j < W->n; j++) {
            const LIMDD_TARG t = W->t[j];
            const uint32_t u = limdd_node_var(t);
            lgo_cx s[32];
            xc_state(limdd_bundle(LIMDD_LIM_IDENTITY, t), u, s);
            /* limdd_eval reads (I, t) at level 0 under L2 with (1 / sqrt 2)^u on every amplitude (milestone M3's rd_amp). */
            const double nn = lgo_vnorm(s, UINT32_C(1) << (n - u)) * pow(M_SQRT2, (double)u);
            ctx->nodes++;
            xc_check(X, fabs(nn * nn - 1.0) <= 1e-9, "a node does not have norm 1 under L2");
            xc_check(X, !limdd_edge_is_zero(limdd_node_low(t)), "a node has a zero low edge");
        }
    }
    free(W);
    return 0;
}

static int
xc9(void)
{
    xc_run_t X;
    xc_run_init(&X, "xc9", 0x58433961);
    xc9_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.X = &X;
    static const xc_cell_t cells[] = { { 3, 0, 2 }, { 3, 1, 2 }, { 3, 0, 4 }, { 4, 0, 2 }, { 3, 0, 3 }, { 3, 0, 8 }, { 3, 0, 1 }, { 4, 1, 2 } };
    for (size_t c = 0; c < sizeof(cells) / sizeof(cells[0]); c++) {
        lgs_session_t S = lgs_session_of(cells[c].n, cells[c].k, cells[c].q, COMP_HASHMAP, xc9_session);
        S.x = true;
        S.l2 = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) return 1;
    }
    uint64_t c = 0, f = 0;
    char line[500];
    snprintf(line, sizeof(line), "xc9: L2 with X on floats, %zu cells, %" PRIu64 " states by BD1: each its state, the counts of the orbits, the"
             " root's |scalar| the norm; %" PRIu64 " nodes reached, each of norm 1 with a live low edge",
             sizeof(cells) / sizeof(cells[0]), ctx.states, ctx.nodes);
    xc_line(&X, &c, &f, line);
    test_assert(X.fails == 0);
    return 0;
}

/* --- xc10: reading with X against dense vectors (design 4, 7.1; step U7) -------------------------------------------- */

/*
 * XC10 (design 7.1): RD1 to RD4 on the nodes MakeEdge makes with X, the levels an edge skips included, against dense
 * vectors. RD2 is M1's limdd_eval, RD1 glimdd_cofactors, RD3 glimdd_norm_squared, and RD4 glimdd_prob_qubit_one, which
 * reads the label's bit flip at the qubit since step U7 (RD4X). The rows, in sessions with X:
 *   (a) on every cell of design 7.3, xc5's pools by the direct build, BD1 equal to it: the root edge against the
 *       input; the root under a random LIM h with an X-part, as given and reduced by SN, against h applied to the input
 *       by the oracle; every node reached under a random label with an X-part, read at the node's own level and at each
 *       level above it, against the label applied by the oracle to the node's state lifted there;
 *   (b) the builders BD2 to BD4, which take X since step U7, on the same cells: towers of random terms with r = 1 and
 *       r = 2, an IQP edge of random terms, and BD4 on the BDD of each pool state's support, each against its amplitudes
 *       written out from the terms or the support, and equal to the direct build of those amplitudes in the session
 *       (thm:canon (d); by handle on exact weights);
 *   (c) under L2 on floats, xc9's cells: the rows of (a) by BD1, where a level an edge skips is (|0> + |1>) / sqrt 2.
 * Each edge read at level l: limdd_eval gives its vector (RD2); glimdd_norm_squared and glimdd_prob_qubit_one of every
 * qubit read it at level 0, each level above l holding |0> + |1> (RD3, RD4); its cofactors along every path down to the
 * last qubit give the two halves of its vector, and each of them is read by RD3 and RD4 again (RD1, lem:split). The
 * flips met are counted: on a node a cofactor reads, so that its two edges are exchanged; on a level an edge skips;
 * and in RD4's reads where a flip of the edge's own label at a qubit it does not skip moves the answer (the mass there
 * is not half the norm). Each must occur. Order-free (design 7.11 rule 6): every vector comes from the library's own
 * nodes and labels, whatever their orientation, within the session; the counts of flips follow the labels R2's order
 * decides, so they are printed on a line of their own, which the cross-worker compare of the gate masks.
 */

#define XC10_STATES 12

typedef struct {
    xc_run_t *X;
    uint64_t states, roots, nodes, edges, towers, iqps, bdds, l2;
    uint64_t cof_calls, prob_reads;
    uint64_t cof_node, cof_skip, flip_node, flip_skip, prob_flip, prob_moved;
} xc10_ctx_t;

/* The vector of the edge e read at level, the qubits above it 0: under L2, limdd_eval reads each level above as a skip of
   1 / sqrt 2, which is taken off again (milestone M3's rd_amp). */
static void
xc10_vec(LIMDD e, uint32_t level, lgo_cx *out)
{
    const uint32_t n = glimdd_sets_n(), N = UINT32_C(1) << (n - level);
    const double up = limdd_get_l2() ? pow(M_SQRT2, (double)level) : 1.0;
    for (uint32_t y = 0; y < N; y++) out[y] = lgo_cscale(lgs_amp(e, n, y), up);
}

/* The squared norm of v on the qubits level .. n - 1 (j < 0), or its mass where qubit j, at or below level, reads 1. */
static double
xc10_mass(const lgo_cx *v, uint32_t n, uint32_t level, int j)
{
    double s = 0.0;
    for (uint32_t y = 0; y < (UINT32_C(1) << (n - level)); y++)
        if (j < 0 || ((y >> (n - 1 - (uint32_t)j)) & 1u) != 0) s += lgo_cnorm2(v[y]);
    return s;
}

/* The bit flips of the label of a live edge e. */
static glimdd_xmask_t
xc10_flips(LIMDD e)
{
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    if (!limdd_edge_is_zero(e)) glimdd_lim_xmask(limdd_label(e), &x);
    return x;
}

/*
 * RD3 and RD4 on e read at level, which denotes v: read at level 0, each level above holds |0> + |1>, of squared norm 2
 * (1 under L2), and a qubit above `level` half of the mass.
 */
static void
xc10_norm_prob(xc10_ctx_t *ctx, LIMDD e, uint32_t level, const lgo_cx *v)
{
    xc_run_t *X = ctx->X;
    const uint32_t n = glimdd_sets_n();
    const double up = limdd_get_l2() ? 1.0 : ldexp(1.0, (int)level), nn = up * xc10_mass(v, n, level, -1);
    const double tol = 1e-9 * fmax(1.0, nn);
    xc_check(X, fabs(glimdd_norm_squared(e) - nn) <= tol, "glimdd_norm_squared is not the vector's squared norm (RD3)");
    const glimdd_xmask_t x = xc10_flips(e);
    const uint32_t lev = limdd_edge_is_zero(e) ? n : limdd_level(limdd_target(e));
    for (uint32_t j = 0; j < n; j++) {
        const double want = j < level ? 0.5 * nn : up * xc10_mass(v, n, level, (int)j);
        ctx->prob_reads++;
        if (j >= lev && glimdd_xmask_has(&x, j)) {
            ctx->prob_flip++;
            if (fabs(2.0 * want - nn) > tol) ctx->prob_moved++;
        }
        if (!xc_check(X, fabs(glimdd_prob_qubit_one(e, j) - want) <= tol,
                      "glimdd_prob_qubit_one is not the vector's mass where the qubit reads 1 (RD4)") &&
            X->fails <= XC_SHOWN)
            fprintf(stderr, "xc10: read at level %u, qubit %u: glimdd_prob_qubit_one %.17g, the vector's %.17g\n", level, j,
                    glimdd_prob_qubit_one(e, j), want);
    }
}

/* RD1 along every path from the edge x read at level, which denotes v, down to the last qubit; RD3, RD4 on each half. */
static void
xc10_walk(xc10_ctx_t *ctx, LIMDD x, uint32_t level, const lgo_cx *v)
{
    const uint32_t n = glimdd_sets_n();
    if (level == n) return;
    const uint32_t Nh = UINT32_C(1) << (n - level - 1);
    LIMDD x0 = limdd_zero_edge(), x1 = limdd_zero_edge();
    glimdd_cofactors(x, level, &x0, &x1);
    ctx->cof_calls++;
    if (!limdd_edge_is_zero(x)) {
        const glimdd_xmask_t m = xc10_flips(x);
        const bool flip = glimdd_xmask_has(&m, level);
        if (limdd_level(limdd_target(x)) > level) {
            ctx->cof_skip++;
            ctx->flip_skip += flip;
        } else {
            ctx->cof_node++;
            ctx->flip_node += flip;
        }
    }
    lgo_cx g0[32], g1[32];
    xc10_vec(x0, level + 1, g0);
    xc10_vec(x1, level + 1, g1);
    xc_check(ctx->X, xc_veq(g0, v, Nh) && xc_veq(g1, v + Nh, Nh), "the cofactors do not denote the two halves (RD1, lem:split)");
    xc10_norm_prob(ctx, x0, level + 1, v);
    xc10_norm_prob(ctx, x1, level + 1, v + Nh);
    xc10_walk(ctx, x0, level + 1, v);
    xc10_walk(ctx, x1, level + 1, v + Nh);
}

/* RD2, RD3, RD4 and RD1 on the edge e read at level, which must denote v. */
static void
xc10_read(xc10_ctx_t *ctx, LIMDD e, uint32_t level, const lgo_cx *v)
{
    const uint32_t n = glimdd_sets_n(), N = UINT32_C(1) << (n - level);
    lgo_cx g[32];
    xc10_vec(e, level, g);
    ctx->edges++;
    xc_check(ctx->X, xc_veq(g, v, N), "limdd_eval does not give the edge's vector (RD2)");
    xc10_norm_prob(ctx, e, level, v);
    xc10_walk(ctx, e, level, v);
}

/*
 * out = L w', L a label read at level, w' the state w of a node at var (the leaf at n: w = 1) lifted to level, each level
 * between holding |0> + |1>, over sqrt 2 under L2; L by the oracle. 1 if the oracle cannot take L.
 */
static int
xc10_apply(LIMDD_LIM L, uint32_t level, const lgo_cx *w, uint32_t var, lgo_cx *out)
{
    const uint32_t n = glimdd_sets_n(), N = UINT32_C(1) << (n - level);
    xc_og_t O;
    lgo_lim_t g;
    memset(&O, 0, sizeof(O));
    memset(&g, 0, sizeof(g));
    if (xc_og(level, &O) || lgo4_from_lim(&O.G, level, O.col, L, &g)) return 1;
    lgo_cx up[32];
    lgo_lift(w, (int)(n - var), (int)(var - level), up);
    const double s = limdd_get_l2() ? pow(M_SQRT1_2, (double)(var - level)) : 1.0;
    for (uint32_t y = 0; y < N; y++) up[y] = lgo_cscale(up[y], s);
    lgo_apply(&O.G, &g, up, out);
    return 0;
}

/* Row (a) on the edge e of the input v: the root, the root under h as given and reduced, every node under labels. */
static void
xc10_state(xc10_ctx_t *ctx, LIMDD e, const lgo_cx *v, xc_walk_t *W)
{
    xc_run_t *X = ctx->X;
    xc10_read(ctx, e, 0, v);
    if (limdd_edge_is_zero(e)) return;
    const LIMDD_LIM h = xc_rand_label(X, 0, true);
    lgo_cx hv[32];
    if (!xc_check(X, xc10_apply(h, 0, v, 0, hv) == 0, "the oracle does not take a label")) return;
    const LIMDD he = xc_times(h, e);
    xc10_read(ctx, he, 0, hv);
    xc10_read(ctx, glimdd_edge_canonical(0, he), 0, hv);
    ctx->roots++;
    if (xc_walk(e, W)) {
        xc_check(X, false, "a walk failed");
        return;
    }
    for (uint32_t j = 0; j < W->n; j++) {
        const LIMDD_TARG t = W->t[j];
        const uint32_t u = limdd_node_var(t);
        lgo_cx w[32];
        xc10_vec(limdd_bundle(LIMDD_LIM_IDENTITY, t), u, w);
        ctx->nodes++;
        for (uint32_t l = 0; l <= u; l++) {
            const LIMDD_LIM L = xc_rand_label(X, l, true);
            lgo_cx want[32];
            if (!xc_check(X, xc10_apply(L, l, w, u, want) == 0, "the oracle does not take a label")) continue;
            xc10_read(ctx, limdd_bundle(L, t), l, want);
        }
    }
}

/* Random terms of 1 to `most` qubits each on n qubits, in increasing order, multiplicities 1 to q (milestone M3's ca14). */
static size_t
xc10_terms(xc_run_t *X, uint32_t n, uint32_t most, uint32_t q, glimdd_term_t *t)
{
    const size_t nt = 1 + xc_below(X, 6);
    for (size_t i = 0; i < nt; i++) {
        memset(&t[i], 0, sizeof(t[i]));
        const uint32_t size = 1 + xc_below(X, most < n ? most : n);
        for (uint32_t j = 0; j < n && t[i].r < size; j++)
            if (xc_below(X, n - j) < size - t[i].r) t[i].q[t[i].r++] = (uint8_t)j;
        t[i].m = 1 + xc_below(X, q);
    }
    return nt;
}

/* The BDD of the support of w on the qubits var .. n - 1 (the oracle's order, the prefix at off), by sylvan_makenode. */
static BDD
xc_support(const EVBDD_WGT *w, uint32_t n, uint32_t var, uint64_t off)
{
    if (var == n) return w[off] == EVBDD_ZERO ? sylvan_false : sylvan_true;
    const uint64_t half = UINT64_C(1) << (n - 1 - var);
    const BDD lo = xc_support(w, n, var + 1, off), hi = xc_support(w, n, var + 1, off + half);
    return sylvan_makenode(var, lo, hi);
}

/*
 * Row (b): the amplitudes r^|y| w_q^f(y) of a tower (r = 1 or 2) or w_q^f(y) of an IQP edge, f(y) the sum of the
 * multiplicities of the terms inside y, written out from the terms, as weights and as the oracle's vector; then the
 * builder's edge against them and the direct build.
 */
static void
xc10_terms_row(xc10_ctx_t *ctx, int kind, uint32_t r)
{
    xc_run_t *X = ctx->X;
    const uint32_t n = glimdd_sets_n(), k = glimdd_session.k, q = glimdd_session.q, N = UINT32_C(1) << n;
    glimdd_term_t t[8];
    memset(t, 0, sizeof(t));
    const size_t nt = xc10_terms(X, n, kind == 0 ? k + 2 : k + 1, q, t);
    EVBDD_WGT w[32];
    lgo_cx v[32];
    for (uint32_t y = 0; y < N; y++) {
        uint32_t f = 0;
        for (size_t i = 0; i < nt; i++) {
            bool in = true;
            for (uint32_t j = 0; j < t[i].r; j++) in = in && ((y >> (n - 1 - t[i].q[j])) & 1u) != 0;
            if (in) f = (f + t[i].m) % q;
        }
        const int8_t a = (int8_t)(kind == 0 ? 1u << (r == 2 ? (uint32_t)__builtin_popcount(y) : 0u) : 1u);
        const xc_amp_t c = { a, 0, 0, 0, 1 };
        w[y] = xc_root_weight(c, q, f);
        v[y] = lgo_cmul(xc_amp_value(c), lgo_omega((long)q, (long)f));
    }
    const LIMDD e = kind == 0 ? glimdd_tower(t, nt, q, xc_amp_weight(xc_al12[r == 2 ? 5 : 1])) : glimdd_iqp_edge(t, nt, q);
    if (kind == 0) ctx->towers++;
    else ctx->iqps++;
    xc_check(X, xc_same_edge(e, xc_direct(w, 0, 0, 0, NULL)), kind == 0 ? "BD2's tower is not the direct build of its amplitudes"
                                                                          : "BD3's edge is not the direct build of its amplitudes");
    xc10_read(ctx, e, 0, v);
}

static int
xc10_session(const lgs_session_t *S)
{
    xc10_ctx_t *ctx = (xc10_ctx_t *)S->ctx;
    xc_run_t *X = ctx->X;
    const uint32_t n = S->n, k = S->k, q = S->q, N = UINT32_C(1) << n;
    xc_walk_t *W = (xc_walk_t *)malloc(sizeof(xc_walk_t));
    test_assert(W != NULL);
    for (uint32_t i = 0; i < XC10_STATES; i++) {
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X)%s state %u", n, k, q, S->l2 ? " under L2" : "", i);
        xc_amp_t a[32];
        xc_pool_state(X, n, i, a);
        EVBDD_WGT w[32];
        lgo_cx v[32];
        for (uint32_t y = 0; y < N; y++) {
            w[y] = xc_amp_weight(a[y]);
            v[y] = xc_amp_value(a[y]);
        }
        LIMDD e = limdd_zero_edge();
        if (S->l2) {
            e = xc_bd1(w);
            ctx->l2++;
        } else {
            e = xc_direct(w, 0, 0, 0, NULL);
            xc_check(X, xc_same_edge(xc_bd1(w), e), "BD1 gives another edge than the direct build of the same state");
            ctx->states++;
        }
        xc10_state(ctx, e, v, W);
        if (S->l2) continue;
        /* BD4 on the state's support: the indicator of the support, exactly. */
        EVBDD_WGT wb[32];
        lgo_cx vb[32];
        for (uint32_t y = 0; y < N; y++) {
            wb[y] = w[y] == EVBDD_ZERO ? EVBDD_ZERO : EVBDD_ONE;
            vb[y] = lgo_c(w[y] == EVBDD_ZERO ? 0.0 : 1.0, 0.0);
        }
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) BD4 on the support of state %u", n, k, q, i);
        const LIMDD eb = glimdd_from_bdd(xc_support(w, n, 0, 0));
        ctx->bdds++;
        xc_check(X, xc_same_edge(eb, xc_direct(wb, 0, 0, 0, NULL)), "BD4's edge is not the direct build of the support");
        xc10_read(ctx, eb, 0, vb);
    }
    if (!S->l2) {
        for (uint32_t r = 1; r <= 2; r++) {
            snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) BD2, a tower with r = %u", n, k, q, r);
            xc10_terms_row(ctx, 0, r);
        }
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) BD3, an IQP edge", n, k, q);
        xc10_terms_row(ctx, 1, 1);
    }
    free(W);
    return 0;
}

static int
xc10(void)
{
    xc_run_t X;
    xc_run_init(&X, "xc10", 0x58433130);
    xc10_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.X = &X;
    for (uint32_t c = 0; c < XC_NCELL; c++) {
        lgs_session_t S = lgs_session_of(xc_cells[c].n, xc_cells[c].k, xc_cells[c].q, xc_backend(xc_cells[c].q), xc10_session);
        S.x = true;
        S.bdd = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xc10: cell (%u,%u,%u,X)\n", xc_cells[c].n, xc_cells[c].k, xc_cells[c].q);
            return 1;
        }
    }
    static const xc_cell_t l2[] = { { 3, 0, 2 }, { 3, 1, 2 }, { 3, 0, 4 }, { 4, 0, 2 }, { 3, 0, 3 }, { 3, 0, 8 }, { 3, 0, 1 }, { 4, 1, 2 } };
    for (size_t c = 0; c < sizeof(l2) / sizeof(l2[0]); c++) {
        lgs_session_t S = lgs_session_of(l2[c].n, l2[c].k, l2[c].q, COMP_HASHMAP, xc10_session);
        S.x = true;
        S.l2 = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xc10: cell (%u,%u,%u,X) under L2\n", l2[c].n, l2[c].k, l2[c].q);
            return 1;
        }
    }
    uint64_t c = 0, f = 0;
    char line[700];
    printf("xc10: the flips the reads met, which follow the labels R2's order decides: cofactors on a node %" PRIu64 " (%" PRIu64
           " of them a flip), on a skipped level %" PRIu64 " (%" PRIu64 " of them a flip); RD4 reads on a flip of the edge's label at a"
           " qubit it does not skip %" PRIu64 ", %" PRIu64 " of them moving the answer\n",
           ctx.cof_node, ctx.flip_node, ctx.cof_skip, ctx.flip_skip, ctx.prob_flip, ctx.prob_moved);
    snprintf(line, sizeof(line), "xc10: RD1 to RD4 with X against dense vectors: (a) %" PRIu64 " states on %u cells by the direct build and BD1;"
             " (b) %" PRIu64 " towers (BD2), %" PRIu64 " IQP edges (BD3) and %" PRIu64 " BD4 builds, each the direct build of its amplitudes;"
             " (c) %" PRIu64 " states under L2 on %zu cells; of (a) and (c), %" PRIu64 " roots under a random LIM as given and by SN and %" PRIu64
             " nodes under random labels at their own level and each level above; %" PRIu64 " edges read: each its vector (RD2), squared norm"
             " (RD3) and every qubit's mass (RD4, %" PRIu64 " reads), and its cofactors along every path (RD1, %" PRIu64 " calls)",
             ctx.states, XC_NCELL, ctx.towers, ctx.iqps, ctx.bdds, ctx.l2, sizeof(l2) / sizeof(l2[0]), ctx.roots, ctx.nodes, ctx.edges,
             ctx.prob_reads, ctx.cof_calls);
    xc_line(&X, &c, &f, line);
    test_assert(ctx.flip_node > 0 && ctx.flip_skip > 0 && ctx.prob_moved > 0 && ctx.l2 > 0 && ctx.bdds > 0);
    test_assert(X.fails == 0);
    return 0;
}

/* --- xc11: every counter of design 7.8 on the default grid -------------------------------------------------------- */

typedef struct {
    glimdd_xstats_t sum;
    uint64_t states, nodes;
} xc11_ctx_t;

static void
xc11_add(xc11_ctx_t *ctx)
{
    glimdd_xstats_t s;
    glimdd_xstats_read(&s);
#define XC11_ADD(f) ctx->sum.f += s.f;
    GLIMDD_XSTATS_FIELDS(XC11_ADD)
#undef XC11_ADD
}

/* Every lgm4_state record of a fixture cell by BD1, and the store of every node it reaches; then the counters. */
static int
xc11_fix_session(const lgs_session_t *S)
{
    xc11_ctx_t *ctx = (xc11_ctx_t *)S->ctx;
    const lgm4_cell_t *cell = &lgm4_cell[S->seed];
    const uint32_t N = UINT32_C(1) << cell->n;
    xc_walk_t *W = (xc_walk_t *)malloc(sizeof(xc_walk_t));
    test_assert(W != NULL);
    for (uint32_t ri = cell->state; ri < (uint32_t)cell->state + cell->nstate; ri++) {
        EVBDD_WGT w[64];
        for (uint32_t y = 0; y < N; y++) w[y] = xc_fix_weight(lgm4_a[lgm4_state[ri].amps + y]);
        const LIMDD e = xc_bd1(w);
        ctx->states++;
        test_assert(xc_walk(e, W) == 0);
        for (uint32_t j = 0; j < W->n; j++) {
            (void)glimdd_node_stab(W->t[j]);
            if (limdd_node_var(W->t[j]) > 0) (void)glimdd_stab_at(limdd_node_var(W->t[j]) - 1, W->t[j]);
            ctx->nodes++;
        }
    }
    free(W);
    xc11_add(ctx);
    return 0;
}

/* The streams of R4X's part (lgo4_r4x_node_make) through MakeEdge, children built by the direct build; then the counters. */
static int
xc11_r4x_session(const lgs_session_t *S)
{
    xc11_ctx_t *ctx = (xc11_ctx_t *)S->ctx;
    const uint32_t n = S->n, lv = 1, m = n - 1;
    lgo_group_t Gc;
    lgo_group_init(&Gc, (int)m, (int)S->k, (int)S->q, true);
    xc_og_t Oc;
    if (xc_og(lv, &Oc)) return 1;
    uint64_t seed = S->seed;
    for (uint32_t it = 0; it < 36; it++) {
        lgo4_node_t nd;
        memset(&nd, 0, sizeof(nd));
        if (lgo4_r4x_node_make(&Gc, it, &seed, &nd)) return 1;
        const uint32_t Nc = UINT32_C(1) << m;
        EVBDD_WGT w0[32], w1[32];
        for (uint32_t y = 0; y < Nc; y++) {
            w0[y] = lgo_cabs(nd.w0[y]) < 1e-12 ? EVBDD_ZERO : complex_lookup(nd.w0[y].re, nd.w0[y].im);
            w1[y] = lgo_cabs(nd.w1[y]) < 1e-12 ? EVBDD_ZERO : complex_lookup(nd.w1[y].re, nd.w1[y].im);
        }
        const LIMDD e0 = xc_direct(w0, lv, lv, 0, NULL), e1 = xc_direct(w1, lv, lv, 0, NULL);
        glimdd_dig_t d[LGO_MAX_SETS] = { 0 };
        for (int c = 0; c < Gc.M; c++) d[c] = (glimdd_dig_t)nd.L1.d[Oc.col[c]];
        const glimdd_xmask_t x = lgo4_xmask(&Gc, lv, nd.L1.x);
        const LIMDD_LIM L1 = xc_label(lv, &x, d, complex_lookup(nd.L1.mu.re, nd.L1.mu.im));
        (void)glimdd_makeedge(0, e0, xc_times(L1, e1));
        ctx->nodes++;
    }
    xc11_add(ctx);
    return 0;
}

static int
xc11(void)
{
    xc11_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    for (uint32_t ci = 0; ci < LGM4_N_CELL; ci++) {
        const lgm4_cell_t *cell = &lgm4_cell[ci];
        lgs_session_t S = lgs_session_of(cell->n, cell->k, cell->q, xc_backend(cell->q), xc11_fix_session);
        S.x = true;
        S.ctx = &ctx;
        S.seed = ci;
        if (lgs_session_run(&S)) return 1;
    }
    static const xc_cell_t rc[] = { { 3, 0, 4 }, { 3, 1, 4 }, { 4, 1, 2 }, { 3, 0, 6 }, { 3, 1, 3 }, { 3, 0, 8 } };
    for (size_t c = 0; c < sizeof(rc) / sizeof(rc[0]); c++) {
        lgs_session_t S = lgs_session_of(rc[c].n, rc[c].k, rc[c].q, COMP_HASHMAP, xc11_r4x_session);
        S.x = true;
        S.ctx = &ctx;
        S.seed = UINT64_C(0x5843313172) + c + 31 * xc_seed_env;
        if (lgs_session_run(&S)) return 1;
    }
    printf("xc11: the counters' sums over the part's sessions (%" PRIu64 " fixture states by BD1, every node's store read, and %" PRIu64 " nodes):",
           ctx.states, ctx.nodes);
#define XC11_PRINT(f) printf(" %s %" PRIu64, #f, ctx.sum.f);
    GLIMDD_XSTATS_FIELDS(XC11_PRINT)
#undef XC11_PRINT
    printf("\n");
    int zero = 0;
#define XC11_ZERO(f)                                                                                                    \
    if (ctx.sum.f == 0) {                                                                                               \
        fprintf(stderr, "xc11: the counter %s did not move on the default grid\n", #f);                                \
        zero++;                                                                                                         \
    }
    GLIMDD_XSTATS_FIELDS(XC11_ZERO)
#undef XC11_ZERO
    printf("xc11: every counter of design 7.8 nonzero on the default grid: %s\n", zero == 0 ? "all 19" : "NOT ALL");
    test_assert(zero == 0);
    return 0;
}

/* --- xc13: no static written on the paths of milestone M4 (design 6, 7.1; D90; step U7) --------------------------------- */

/*
 * XC13 (design 7.1, 6: "no lock, no shared counter, no other mutable global"), as milestone M3's CA14 sees it in the
 * memory itself (D90), on sessions with X. Every writable segment of the image that holds the library (the test
 * program, which links it, with Sylvan's, Lace's and this program's statics) is copied after a warm-up and after the
 * operation cache is cleared, and the warm-up's operations repeat on its inputs on the session's one worker: MakeEdge on
 * the pool states' direct builds, BD1 on the same amplitudes, SN on each root and on the root under a random LIM with an
 * X-part, R4X through glimdd_min_coset_x on each node's high label (NODE) and on each root label (EDGE), NodeStab
 * (glimdd_node_stab_x) on each node with two live edges and ST4X on one with a zero edge, ST3X at every level from each
 * node's own up (glimdd_stab_at, which lifts by ST2X), RD1, RD3 and RD4 on each root, and BD2 to BD4. As the cache was
 * cleared, every cached step runs its body again (R4X past MINCOSET, the lifts past STABEXT, the norms past NORMSQ),
 * while every lookup of a table is a hit, so no cell or node is made (the tables' counts stay). No word of the segments
 * may differ: a difference names its address and the symbol before it. Only on macOS, where the test walks its image's
 * segments (mach-o); elsewhere NOT RUN. The heap is not read: the X counters' blocks and the scratch arenas live there,
 * per worker, and are what the ThreadSanitizer runs at 8 workers see.
 */
#if defined(__APPLE__)
#define XC13_RANGES 16
#define XC13_STATES 8

typedef struct {
    const volatile uint64_t *at[XC13_RANGES];
    size_t words[XC13_RANGES];
    unsigned n;
    size_t total;
    intptr_t slide;
} xc13_image_t;

/* The writable segments of the image that holds fn. */
static int
xc13_find(const void *fn, xc13_image_t *I)
{
    memset(I, 0, sizeof(*I));
    Dl_info info;
    test_assert(dladdr(fn, &info) != 0 && info.dli_fbase != NULL);
    const struct mach_header_64 *mh = (const struct mach_header_64 *)info.dli_fbase;
    test_assert(mh->magic == MH_MAGIC_64);
    bool found = false;
    for (uint32_t i = 0; i < _dyld_image_count() && !found; i++) {
        if ((const void *)_dyld_get_image_header(i) == (const void *)mh) {
            I->slide = _dyld_get_image_vmaddr_slide(i);
            found = true;
        }
    }
    test_assert(found);
    const uint8_t *lc = (const uint8_t *)(mh + 1);
    for (uint32_t c = 0; c < mh->ncmds; c++) {
        const struct load_command *L = (const struct load_command *)(const void *)lc;
        if (L->cmd == LC_SEGMENT_64) {
            const struct segment_command_64 *sg = (const struct segment_command_64 *)(const void *)lc;
            if ((sg->initprot & VM_PROT_WRITE) != 0 && sg->vmsize >= 8) {
                test_assert(I->n < XC13_RANGES);
                I->at[I->n] = (const volatile uint64_t *)(uintptr_t)(sg->vmaddr + (uint64_t)I->slide);
                I->words[I->n] = (size_t)(sg->vmsize / 8);
                I->total += I->words[I->n];
                I->n++;
            }
        }
        lc += L->cmdsize;
    }
    test_assert(I->n > 0);
    return 0;
}

/* The copy and the comparison read every word as it is, sanitizers' redzones and other threads' data included. */
#if defined(__clang__)
#define XC13_RAW __attribute__((no_sanitize("address", "thread", "undefined")))
#else
#define XC13_RAW
#endif

static XC13_RAW void
xc13_copy(const xc13_image_t *I, uint64_t *to)
{
    size_t o = 0;
    for (unsigned r = 0; r < I->n; r++)
        for (size_t k = 0; k < I->words[r]; k++) to[o++] = I->at[r][k];
}

/* The first word that differs from the copy, or NULL. */
static XC13_RAW const volatile uint64_t *
xc13_changed(const xc13_image_t *I, const uint64_t *was, uint64_t *before, uint64_t *now)
{
    size_t o = 0;
    for (unsigned r = 0; r < I->n; r++) {
        for (size_t k = 0; k < I->words[r]; k++, o++) {
            const uint64_t v = I->at[r][k];
            if (v != was[o]) {
                *before = was[o];
                *now = v;
                return &I->at[r][k];
            }
        }
    }
    return NULL;
}

/* A double's bits, as a word of the operations' sum. */
static uint64_t
xc13_bits(double d)
{
    uint64_t u;
    memcpy(&u, &d, sizeof(u));
    return u;
}

/* RD1 along every path from the edge x read at level: a sum of the cofactors. */
static uint64_t
xc13_cofactors(LIMDD x, uint32_t level)
{
    if (level == glimdd_sets_n()) return 0;
    LIMDD x0 = limdd_zero_edge(), x1 = limdd_zero_edge();
    glimdd_cofactors(x, level, &x0, &x1);
    return x0 + 3 * x1 + 5 * xc13_cofactors(x0, level + 1) + 7 * xc13_cofactors(x1, level + 1);
}

/* The inputs of the warm-up and the burst. */
typedef struct {
    uint32_t ns;
    EVBDD_WGT w[XC13_STATES][32];
    LIMDD_LIM h[XC13_STATES];
    BDD f[XC13_STATES];
    glimdd_term_t tower[8], iqp[8];
    size_t ntower, niqp;
    xc_walk_t W;
} xc13_in_t;

/* The operations, their results summed in *total: equal in the warm-up and the burst. 1 if a walk fails. */
static int
xc13_ops(xc13_in_t *I, uint64_t *total)
{
    const uint32_t n = glimdd_sets_n(), q = glimdd_session.q;
    uint64_t sum = 37 * glimdd_tower(I->tower, I->ntower, q, EVBDD_ONE) + 41 * glimdd_iqp_edge(I->iqp, I->niqp, q);
    *total = 0;
    for (uint32_t i = 0; i < I->ns; i++) {
        const LIMDD e = xc_direct(I->w[i], 0, 0, 0, NULL);
        sum += e + 19 * xc_bd1(I->w[i]) + 43 * glimdd_from_bdd(I->f[i]);
        if (limdd_edge_is_zero(e)) continue;
        const LIMDD he = xc_times(I->h[i], e);
        sum += 3 * glimdd_edge_canonical(0, e) + 5 * glimdd_edge_canonical(0, he);
        sum += 23 * xc13_cofactors(e, 0) + 29 * xc13_bits(glimdd_norm_squared(e));
        for (uint32_t j = 0; j < n; j++) sum += 31 * xc13_bits(glimdd_prob_qubit_one(e, j)) + 47 * xc13_bits(glimdd_prob_qubit_one(he, j));
        const uint64_t h0 = glimdd_stab_at(0, limdd_target(e));
        sum += 53 * glimdd_min_coset_x(0, limdd_label(e), GLIMDD_STAB_TRIVIAL, h0, LIMDD_COSET_EDGE, NULL);
        if (xc_walk(e, &I->W)) return 1;
        for (uint32_t j = 0; j < I->W.n; j++) {
            const LIMDD_TARG t = I->W.t[j];
            const uint32_t var = limdd_node_var(t);
            for (uint32_t l = 0; l <= var; l++) sum += 11 * glimdd_stab_at(l, t);
            const LIMDD lo = limdd_node_low(t), hi = limdd_node_high(t);
            if (limdd_edge_is_zero(lo) || limdd_edge_is_zero(hi)) {
                const bool low_dead = limdd_edge_is_zero(lo);
                sum += 59 * glimdd_stab_dead_x(var, glimdd_stab_at(var + 1, limdd_target(low_dead ? hi : lo)), low_dead);
                continue;
            }
            const LIMDD_TARG tl = limdd_target(lo), th = limdd_target(hi);
            const uint64_t s0 = glimdd_stab_at(var + 1, tl), s1 = tl == th ? s0 : glimdd_stab_at(var + 1, th);
            LIMDD_LIM U = LIMDD_LIM_ZERO;
            sum += 13 * glimdd_min_coset_x(var, limdd_label(hi), s0, s1, LIMDD_COSET_NODE, &U) + 17 * U;
            sum += 61 * glimdd_node_stab_x(var, s0, s1, limdd_label(hi), tl == th);
        }
    }
    *total = sum;
    return 0;
}

static int
xc13_session(const lgs_session_t *S)
{
    xc_run_t X;
    xc_run_init(&X, "xc13", S->seed);
    const uint32_t n = S->n, N = UINT32_C(1) << n;
    xc13_in_t *I = (xc13_in_t *)calloc(1, sizeof(xc13_in_t));
    test_assert(I != NULL);
    I->ns = XC13_STATES;
    for (uint32_t i = 0; i < I->ns; i++) {
        xc_amp_t a[32];
        xc_pool_state(&X, n, i, a);
        for (uint32_t y = 0; y < N; y++) I->w[i][y] = xc_amp_weight(a[y]);
        I->h[i] = xc_rand_label(&X, 0, true);
        I->f[i] = xc_support(I->w[i], n, 0, 0);
    }
    I->ntower = xc10_terms(&X, n, S->k + 2, S->q, I->tower);
    I->niqp = xc10_terms(&X, n, S->k + 1, S->q, I->iqp);
    /* Once, as a warm-up; then the cache cleared, so that the burst runs every cached step's body again. */
    uint64_t first = 0, again = 0;
    if (xc13_ops(I, &first)) return 1;
    sylvan_clear_cache();
    xc13_image_t M;
    if (xc13_find((const void *)glimdd_makeedge, &M)) return 1;
    uint64_t *was = (uint64_t *)calloc(M.total, sizeof(uint64_t));
    test_assert(was != NULL);
    size_t b0 = 0, l0 = 0, c0 = 0, b1 = 0, l1 = 0, c1 = 0;
    glimdd_table_counts(&b0, &l0, &c0);
    const size_t n0 = limdd_node_table_count();
    const glimdd_xstats_t xa = xc_xown();
    xc13_copy(&M, was);
    if (xc13_ops(I, &again)) return 1;
    uint64_t before = 0, now = 0;
    const volatile uint64_t *at = xc13_changed(&M, was, &before, &now);
    const glimdd_xstats_t xb = xc_xown();
    glimdd_table_counts(&b1, &l1, &c1);
    const size_t n1 = limdd_node_table_count();
    if (at != NULL) {
        Dl_info info;
        const bool named = dladdr((const void *)(uintptr_t)at, &info) != 0 && info.dli_sname != NULL;
        fprintf(stderr, "xc13: MakeEdge, R4X, NodeStab, ST3X, SN, RD and BD1 to BD4 with X on their warm-up's inputs wrote static storage at %p,"
                        " image address 0x%" PRIx64 " (%s%s), 0x%016" PRIx64 " where it held 0x%016" PRIx64 "\n",
                (const void *)(uintptr_t)at, (uint64_t)((uintptr_t)at - (uintptr_t)M.slide), named ? "after " : "", named ? info.dli_sname : "no symbol",
                now, before);
        return 1;
    }
    test_assert(again == first);
    if (b1 != b0 || l1 != l0 || c1 != c0 || n1 != n0) {
        fprintf(stderr, "xc13: the burst made cells or nodes: body %zu -> %zu, LIM %zu -> %zu, stab %zu -> %zu, nodes %zu -> %zu\n", b0, b1, l0, l1, c0,
                c1, n0, n1);
        return 1;
    }
    /* The burst ran the bodies: R4X past its cache, NodeStab, and the lifts past theirs (each counted on a miss only). */
    if (xb.r4x_miss == xa.r4x_miss || xb.nodestab_x == xa.nodestab_x || xb.lift_x == xa.lift_x) {
        fprintf(stderr, "xc13: the burst did not run R4X's, NodeStab's and ST2X's bodies: r4x_miss +%" PRIu64 ", nodestab_x +%" PRIu64 ", lift_x +%" PRIu64 "\n",
                xb.r4x_miss - xa.r4x_miss, xb.nodestab_x - xa.nodestab_x, xb.lift_x - xa.lift_x);
        return 1;
    }
    printf("xc13: (%u,%u,%u,X) on %s: %u pool states through MakeEdge, BD1, SN, R4X (NODE and EDGE), NodeStab, ST4X, ST3X with ST2X's lifts, RD1,"
           " RD3 and RD4, and BD4 on their supports, a tower and an IQP edge of %zu and %zu terms, again on one worker after the cache was"
           " cleared: R4X's, NodeStab's and ST2X's bodies ran, every lookup of a table a hit, and no word of the image's %zu writable ones changed\n",
           S->n, S->k, S->q, S->backend == QISQ2_MAP ? "exact weights" : "floats", I->ns, I->ntower, I->niqp, M.total);
    free(was);
    free(I);
    return 0;
}
#endif

static int
xc13(void)
{
#if defined(__APPLE__)
    static const xc_cell_t cells[] = { { 3, 1, 4 }, { 3, 1, 3 }, { 4, 0, 2 }, { 3, 0, 8 } };
    for (size_t i = 0; i < sizeof(cells) / sizeof(cells[0]); i++) {
        lgs_session_t S = lgs_session_of(cells[i].n, cells[i].k, cells[i].q, xc_backend(cells[i].q), xc13_session);
        S.x = true;
        S.workers = 1;
        S.bdd = true;
        S.seed = UINT64_C(0x58433133) + i;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xc13: cell (%u,%u,%u,X)\n", cells[i].n, cells[i].k, cells[i].q);
            return 1;
        }
    }
#else
    printf("xc13: the image's writable segments NOT RUN on this system (macOS only)\n");
#endif
    return 0;
}

/* --- xc14: forked children, the refusals of milestone M3 lifted, and full tables (design 7.1) ------------------------ */

#if defined(__SANITIZE_ADDRESS__)
#define XC_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define XC_ASAN 1
#endif
#endif

#ifdef XC_ASAN
/* A child that stops the run leaves its session behind, which LeakSanitizer may report: it ends here first. */
static void
xc14_child_leave(void)
{
    _exit(1);
}
#endif

static char xc14_said[8192];

/*
 * body(arg) in a forked child with its stderr in a pipe, from main with Lace stopped (D112): the child must exit with
 * status and, for 0, say nothing; for another status, say text somewhere.
 */
static int
xc14_fork(void (*body)(const void *), const void *arg, int status, const char *text, const char *what)
{
    int fd[2] = { -1, -1 };
    test_assert(pipe(fd) == 0);
    fflush(stdout);
    fflush(stderr);
    const pid_t pid = fork();
    test_assert(pid >= 0);
    if (pid == 0) {
        close(fd[0]);
        if (dup2(fd[1], 2) < 0) _exit(2);
#ifdef XC_ASAN
        if (atexit(xc14_child_leave) != 0) _exit(2);
#endif
        body(arg);
        _exit(0);
    }
    close(fd[1]);
    size_t len = 0;
    for (;;) {
        const ssize_t r = read(fd[0], xc14_said + len, sizeof(xc14_said) - 1 - len);
        if (r <= 0) break;
        len += (size_t)r;
    }
    xc14_said[len] = '\0';
    close(fd[0]);
    int st = 0;
    test_assert(waitpid(pid, &st, 0) == pid);
    const bool ok = WIFEXITED(st) && WEXITSTATUS(st) == status && (status == 0 ? len == 0 : strstr(xc14_said, text) != NULL);
    if (!ok) {
        fprintf(stderr, "xc14: %s: wanted exit status %d saying \"%s\"; wait status %d, it said:\n%s\n", what, status, text, st, xc14_said);
        return 1;
    }
    return 0;
}

enum {
    XC14_SN = 0,
    XC14_ME_ZERO,
    XC14_ME_PAIR,
    XC14_ME_NODE,
    XC14_BD1,
    XC14_FULL_LIFT,
    XC14_FULL_STORE,
    XC14_FULL_BODY,
    XC14_PROB,                  /* step U7's rows: RD4, BD2, BD3, BD4 */
    XC14_TOWER,
    XC14_IQP,
    XC14_BDD,
    XC14_FULL_FIBRE             /* the stab table filled through fibre lists, every lift walked (D254, D257) */
};

typedef struct {
    int kind;
    uint32_t edge;              /* XC14_SN: 0 the zero edge, 1 (I, t), 2 (Z_1, t); XC14_PROB: 0 the zero edge, 1 (I, leaf) */
} xc14_case_t;

/* The amplitudes of a fill: sparse, with random phases of w_q, from a seed. */
typedef struct {
    uint64_t seed;
    uint32_t q;
} xc14_fill_t;

static EVBDD_WGT
xc14_fill_fn(uint64_t y, void *ctx)
{
    const xc14_fill_t *F = (const xc14_fill_t *)ctx;
    uint64_t r = F->seed ^ (y * UINT64_C(0x9E3779B97F4A7C15));
    r = lgs_mix(r);
    return r % 3 != 0 ? EVBDD_ZERO : glimdd_phase((uint32_t)((r >> 8) % F->q));
}

/*
 * The walk of a store h that a lift made at level (design 6's two kinds of cell, qsylvan_glimdd_module.h): a root cell at
 * that level with at least one fibre (a lift with X adds X at its level), whose fibre list holds its t cells, each a
 * list cell with a body, and ends at 0. 0 if so; 1 with *why saying what is wrong. It reads cells and changes nothing.
 */
static int
xc14_fibre_walk(uint64_t h, uint32_t level, const char **why)
{
    *why = "";
    const uint64_t size = llmsset_get_size(glimdd_session.stab);
    if (h < 2 || h >= size) {
        *why = "the handle is no bucket of the stab table";
        return 1;
    }
    uint64_t w0 = 0, w1 = 0;
    glimdd_stab_cell(h, &w0, &w1);
    const uint64_t t = (w1 >> 47) & 0xff;
    if (((w1 >> 46) & 1) != 1 || ((w1 >> 55) & 0xff) != level || t == 0) {
        *why = "the handle is no root cell at the level with a fibre";
        return 1;
    }
    uint64_t i = w1 & GLIMDD_INDEX_MASK;
    for (uint64_t c = 0; c < t; c++) {
        if (i < 2 || i >= size) {
            *why = "the fibre list ends before its t cells";
            return 1;
        }
        uint64_t a = 0, b = 0;
        glimdd_stab_cell(i, &a, &b);
        if (b >= (UINT64_C(1) << 40) || (a & GLIMDD_INDEX_MASK) == 0) {
            *why = "a cell of the fibre list is no list cell with a body";
            return 1;
        }
        i = b;
    }
    if (i != 0) {
        *why = "the fibre list does not end at 0 after its t cells";
        return 1;
    }
    return 0;
}

static int
xc14_session(const lgs_session_t *S)
{
    const xc14_case_t *c = (const xc14_case_t *)S->ctx;
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    switch (c->kind) {
    case XC14_SN: {
        /* As milestone M3's ca13_session, with X: the zero edge, (I, t) by SN0, and -I on t for (Z_1, t), t = |1> on qubit 1. */
        const LIMDD_TARG t = limdd_makenode_flags(1, zero, one, glimdd_tflags(1, zero, one));
        const xc_sdig_t z1 = { 0x2, 1 };
        const LIMDD e = c->edge == 0 ? zero : limdd_bundle(c->edge == 1 ? LIMDD_LIM_IDENTITY : xc_label_sets(0, 1, &z1, EVBDD_ONE), t);
        const LIMDD r = glimdd_edge_canonical(0, e);
        if (c->edge == 0) test_assert(limdd_edge_is_zero(r));
        else if (c->edge == 1) test_assert(r == e);
        else test_assert(limdd_target(r) == t && limdd_label(r) == glimdd_lim_scalar(EVBDD_MIN_ONE));
        break;
    }
    case XC14_ME_ZERO: test_assert(limdd_edge_is_zero(glimdd_makeedge(0, zero, zero))); break;
    case XC14_ME_PAIR: test_assert(glimdd_makeedge(0, one, one) == one); break;
    case XC14_PROB:
        /* As milestone M3's ca13, with X: the zero edge gives 0; (I, leaf) read at 0 on 2 qubits is |+>|+>, of squared norm 4, half of
           it where either qubit reads 1. */
        for (uint32_t j = 0; j < 2; j++) test_assert(glimdd_prob_qubit_one(c->edge == 0 ? zero : one, j) == (c->edge == 0 ? 0.0 : 2.0));
        break;
    case XC14_TOWER: test_assert(glimdd_tower(NULL, 0, 2, EVBDD_ONE) == one); break;         /* |+>|+>: every level a lift */
    case XC14_IQP: test_assert(glimdd_iqp_edge(NULL, 0, 2) == one); break;                   /* I on the leaf */
    case XC14_BDD: test_assert(glimdd_from_bdd(sylvan_true) == one); break;                   /* the leaf true */
    case XC14_ME_NODE: {
        /* |0>|1> + |1>|0> on two qubits: (X_1, (I -> |0>, X_1 -> |0>)) or a skip, whichever; the state is the test. */
        const LIMDD_TARG t = limdd_makenode_flags(1, one, zero, glimdd_tflags(1, one, zero));
        const LIMDD e = glimdd_makeedge(0, limdd_bundle(limdd_group->flip_at(1), t), limdd_bundle(LIMDD_LIM_IDENTITY, t));
        lgo_cx v[4];
        xc_state(e, 0, v);
        test_assert(lgo_cabs(v[0]) < 1e-12 && lgo_cabs(lgo_csub(v[1], lgo_c(1.0, 0.0))) < 1e-12 && lgo_cabs(lgo_csub(v[2], lgo_c(1.0, 0.0))) < 1e-12 &&
                    lgo_cabs(v[3]) < 1e-12);
        break;
    }
    case XC14_BD1: {
        xc14_fill_t F = { 7, S->q };
        EVBDD_WGT w[64];
        for (uint64_t y = 0; y < 64; y++) w[y] = xc14_fill_fn(y, &F);
        const LIMDD e = glimdd_from_amps(xc14_fill_fn, &F);
        EVBDD_WGT g[64];
        xc_state_w(e, 0, g);
        for (uint64_t y = 0; y < 64; y++) test_assert(g[lgs_rev(y, 6)] == w[y]);
        break;
    }
    case XC14_FULL_LIFT: {
        /* The stores of the 128 basis states of the 7 bottom qubits, then only their lifts, level by level. */
        const uint32_t n = S->n, b = n - 7;
        uint64_t h[128] = { 0 };
        for (uint32_t s = 0; s < 128; s++) {
            LIMDD e = one;
            for (uint32_t l = n; l-- > b;) {
                const bool bit = ((s >> (n - 1 - l)) & 1u) != 0;
                const LIMDD lo = bit ? zero : e, hi = bit ? e : zero;
                e = limdd_bundle(LIMDD_LIM_IDENTITY, limdd_makenode_flags(l, lo, hi, glimdd_tflags(l, lo, hi)));
            }
            h[s] = glimdd_node_stab(limdd_target(e));
        }
        size_t bc = 0, lc = 0, sc = 0;
        glimdd_table_counts(&bc, &lc, &sc);
        fprintf(stderr, "xc14: lifts begin after %zu stab cells\n", sc);
        for (uint32_t l = b; l-- > 0;)
            for (uint32_t s = 0; s < 128; s++) h[s] = glimdd_stab_extend_x(h[s], l, l + 1);
        break;
    }
    case XC14_FULL_FIBRE: {
        /*
         * 4 stores first (|0> on qubit l, l = 0 .. 3, each a node over the leaf), then those of the 128 products of |0> and
         * |+> on the 7 bottom qubits (|+> where s has a bit), each with a fibre list of its own, so that every lift makes a
         * fibre head and then a root cell; then only their lifts, level by level, each walked, until the table is full.
         * Without the walk a fibre list's lookup at the full table left unchecked goes unseen (D254).
         */
        const uint32_t n = S->n, b = n - 7;
        for (uint32_t l = 0; l < 4; l++) (void)glimdd_node_stab(limdd_makenode_flags(l, one, zero, glimdd_tflags(l, one, zero)));
        uint64_t h[128] = { 0 };
        for (uint32_t s = 0; s < 128; s++) {
            LIMDD e = one;
            for (uint32_t l = n; l-- > b;) {
                const LIMDD hi = ((s >> (n - 1 - l)) & 1u) != 0 ? e : zero;
                e = limdd_bundle(LIMDD_LIM_IDENTITY, limdd_makenode_flags(l, e, hi, glimdd_tflags(l, e, hi)));
            }
            h[s] = glimdd_node_stab(limdd_target(e));
        }
        size_t bc = 0, lc = 0, sc = 0;
        glimdd_table_counts(&bc, &lc, &sc);
        fprintf(stderr, "xc14: lifts begin after %zu stab cells\n", sc);
        for (uint32_t l = b; l-- > 0;)
            for (uint32_t s = 0; s < 128; s++) {
                h[s] = glimdd_stab_extend_x(h[s], l, l + 1);
                const char *why = "";
                if (xc14_fibre_walk(h[s], l, &why) != 0) {
                    fprintf(stderr, "xc14: the lift of product %u to level %u gave the store %" PRIu64 ": %s\n", s, l, h[s], why);
                    return 1;
                }
            }
        break;
    }
    default: {
        /* States built by BD1 and the stores of every node they reach, until the table named fills. */
        xc14_fill_t F = { 1, S->q };
        xc_walk_t *W = (xc_walk_t *)malloc(sizeof(xc_walk_t));
        test_assert(W != NULL);
        for (F.seed = 1; F.seed < 4000; F.seed++) {
            const LIMDD e = glimdd_from_amps(xc14_fill_fn, &F);
            if (xc_walk(e, W) != 0) continue;
            for (uint32_t j = 0; j < W->n; j++) (void)glimdd_node_stab(W->t[j]);
        }
        free(W);
        break;
    }
    }
    return 0;
}

static void
xc14_child(const void *arg)
{
    xc14_case_t c = *(const xc14_case_t *)arg;
    lgs_session_t S = lgs_session_of(2, 0, 2, QISQ2_MAP, xc14_session);
    switch (c.kind) {
    case XC14_BD1: S = lgs_session_of(6, 0, 4, QISQ2_MAP, xc14_session); break;
    case XC14_FULL_LIFT:
    case XC14_FULL_FIBRE:
        S = lgs_session_of(62, 0, 8, QISQ2_MAP, xc14_session);
        S.stab_t = 4096;
        break;
    case XC14_FULL_STORE:
        S = lgs_session_of(12, 1, 4, QISQ2_MAP, xc14_session);
        S.stab_t = 4096;
        S.body_t = S.lim_t = (size_t)1 << 18;
        break;
    case XC14_FULL_BODY:
        S = lgs_session_of(12, 1, 8, QISQ2_MAP, xc14_session);
        S.body_t = 4096;
        break;
    default: break;
    }
    S.x = true;
    S.workers = 1;
    S.ctx = &c;
    if (lgs_session_run(&S) != 0) _exit(2);
}

static int
xc14(void)
{
    uint32_t children = 0;
    static const char *const sn[3] = { "the zero edge", "a label without digits", "a label with a digit" };
    for (uint32_t e = 0; e < 3; e++) {
        const xc14_case_t c = { XC14_SN, e };
        char what[128];
        snprintf(what, sizeof(what), "glimdd_edge_canonical on %s with X", sn[e]);
        if (xc14_fork(xc14_child, &c, 0, "", what)) return 1;
        children++;
    }
    static const struct {
        int kind;
        const char *what;
    } me[4] = { { XC14_ME_ZERO, "glimdd_makeedge on two zero edges with X" }, { XC14_ME_PAIR, "glimdd_makeedge on two equal edges with X" },
                { XC14_ME_NODE, "glimdd_makeedge on |0>|1> and |1>|0> with X" }, { XC14_BD1, "glimdd_from_amps with X" } };
    for (uint32_t i = 0; i < 4; i++) {
        const xc14_case_t c = { me[i].kind, 0 };
        if (xc14_fork(xc14_child, &c, 0, "", me[i].what)) return 1;
        children++;
    }
    printf("xc14: %u children with X: glimdd_edge_canonical (on the zero edge, a label without digits, one with a digit), glimdd_makeedge (on"
           " two zero edges, two equal edges, a node) and BD1 come back, exit 0 and silent (the inversion of milestone M3's refusals)\n",
           children);
    /* Step U7's rows: RD4 and BD2 to BD4 on inputs each would answer at once, so that a refusal left first shows. */
    static const struct {
        int kind;
        uint32_t edge;
        const char *what;
    } u7[5] = { { XC14_PROB, 0, "glimdd_prob_qubit_one on the zero edge with X" }, { XC14_PROB, 1, "glimdd_prob_qubit_one on (I, leaf) with X" },
                { XC14_TOWER, 0, "glimdd_tower with no terms with X" }, { XC14_IQP, 0, "glimdd_iqp_edge with no terms with X" },
                { XC14_BDD, 0, "glimdd_from_bdd on true with X" } };
    for (uint32_t i = 0; i < 5; i++) {
        const xc14_case_t c = { u7[i].kind, u7[i].edge };
        if (xc14_fork(xc14_child, &c, 0, "", u7[i].what)) return 1;
    }
    printf("xc14: 5 children with X of step U7: glimdd_prob_qubit_one (on the zero edge and on (I, leaf)), glimdd_tower and glimdd_iqp_edge"
           " with no terms and glimdd_from_bdd on true come back, exit 0 and silent (the inversion of milestone M3's refusals)\n");
    static const struct {
        int kind;
        const char *what, *text;
    } full[4] = { { XC14_FULL_LIFT, "the stab table filled by lifts alone", "sylvan: glimdd stab table is full" },
                  { XC14_FULL_FIBRE, "the stab table filled by lifts of products of |0> and |+>, each lift's fibre list walked",
                    "sylvan: glimdd stab table is full" },
                  { XC14_FULL_STORE, "the stab table filled by NodeStab's stores", "sylvan: glimdd stab table is full" },
                  { XC14_FULL_BODY, "the body table filled through BD1 and NodeStab's fibres", "sylvan: glimdd body table is full" } };
    for (uint32_t i = 0; i < 4; i++) {
        const xc14_case_t c = { full[i].kind, 0 };
        if (xc14_fork(xc14_child, &c, 1, full[i].text, full[i].what)) return 1;
        if ((full[i].kind == XC14_FULL_LIFT || full[i].kind == XC14_FULL_FIBRE) && strstr(xc14_said, "xc14: lifts begin") == NULL) {
            fprintf(stderr, "xc14: %s: the table filled before the lifts began:\n%s\n", full[i].what, xc14_said);
            return 1;
        }
    }
    printf("xc14: 4 children of one worker and tables of 4096 buckets with X, each stopped with M2's message: the stab table by lifts alone"
           " (ST2X, after the stores of 128 basis states; and after 4 stores and those of 128 products of |0> and |+>, each lift's fibre"
           " list walked), by NodeStab's stores, and the body table through BD1 and NodeStab\n");
    return 0;
}

/* The three readings of the fixtures, one pass over the cells; each part prints its own lines. */
static int
xc_fixtures(bool want3, bool want4, bool want6)
{
    xc_run_t X3, X4, X6;
    xc_run_init(&X3, "xc3", 0x58433361);
    xc_run_init(&X4, "xc4", 0x58433462);
    xc_run_init(&X6, "xc6", 0x58433662);
    xc_fix_ctx_t *ctx = (xc_fix_ctx_t *)calloc(1, sizeof(xc_fix_ctx_t));
    test_assert(ctx != NULL);
    ctx->X3 = &X3;
    ctx->X4 = &X4;
    ctx->X6 = &X6;
    ctx->want3 = want3;
    ctx->want4 = want4;
    ctx->want6 = want6;
    memset(ctx->mk_dec, XC_MK_UNREAD, sizeof(ctx->mk_dec));
    if (xc_fix_cells(ctx)) return 1;
    uint64_t c = 0, f = 0;
    char line[600];
    if (want3) {
        snprintf(line, sizeof(line), "xc3 (a): lgm4_edge, %" PRIu64 " records of %d on the %d cells' lists built by hand in list order (rule 1):"
                 " glimdd_edge_canonical the record's skip normal form, by handle on exact weights, and no bit flip on a level an edge skips",
                 ctx->edges, LGM4_N_EDGE, LGM4_N_CELL);
        xc_line(&X3, &c, &f, line);
        test_assert(ctx->edges == LGM4_N_EDGE);
    }
    if (want4) {
        c = f = 0;
        printf("xc4 (b): rule 1's builds: lgm4_mk on 1 worker, %" PRIu64 " records in build (A) and %" PRIu64 " in build (B); the library's decision"
               " gt on %" PRIu64 " and %" PRIu64 ", %" PRIu64 " records taking another outcome in (B) than in (A); a new node on %" PRIu64 " and %" PRIu64 "\n",
               ctx->mk[0], ctx->mk[1], ctx->mk_gt[0], ctx->mk_gt[1], ctx->mk_flip, ctx->mk_new[0], ctx->mk_new[1]);
        snprintf(line, sizeof(line), "xc4 (b): lgm4_mk by rule 2: classes ME1 %" PRIu64 ", ME2 %" PRIu64 " and %" PRIu64 ", ME3 %" PRIu64 ", ME6 %" PRIu64
                 ", node %" PRIu64 ", swap %" PRIu64 ", one target %" PRIu64 ", twisted win %" PRIu64 " (both builds); each the record's outcome, its root edge,"
                 " node and state; each new node (%" PRIu64 ") with TBX's word of its edges (ME7)",
                 ctx->mkcls[0], ctx->mkcls[1], ctx->mkcls[2], ctx->mkcls[3], ctx->mkcls[4], ctx->mkcls[5], ctx->mkcls[6], ctx->mkcls[7], ctx->mkcls[8],
                 ctx->words4);
        xc_line(&X4, &c, &f, line);
        test_assert(ctx->mk[0] == LGM4_N_MK && ctx->mk[1] == LGM4_N_MK);
        if (ctx->mk_flip == 0) {
            fprintf(stderr, "xc4 (b): no lgm4_mk record took another outcome in build (B) than in build (A) (design 7.11 rule 1)\n");
            test_assert(false);
        }
    }
    if (want6) {
        c = f = 0;
        printf("xc6 (b): rule 1's builds: lgm4_state on 1 worker, %" PRIu64 " records in build (A), %" PRIu64 " in build (B); off the list %" PRIu64
               " and %" PRIu64 ", the root by handle on %" PRIu64 " and %" PRIu64 ", by store key on %" PRIu64 " and %" PRIu64 "\n",
               ctx->states[0], ctx->states[1], ctx->off_list[0], ctx->off_list[1], ctx->by_handle[0], ctx->by_handle[1], ctx->by_key[0], ctx->by_key[1]);
        snprintf(line, sizeof(line), "xc6 (b): lgm4_state by rule 3: %" PRIu64 " MakeEdge calls of the direct build, classes ME1 %" PRIu64 ", ME2 %" PRIu64
                 " and %" PRIu64 ", ME3 %" PRIu64 ", ME6 %" PRIu64 ", node %" PRIu64 " (swap %" PRIu64 "), one target %" PRIu64 " (twisted win %" PRIu64
                 "); counts, classes, amplitudes, BD1 and the root as the record's, and as a multiset the store keys of the nodes met;"
                 " %" PRIu64 " nodes met with TBX's word of their edges (ME7)",
                 ctx->calls[0] + ctx->calls[1], ctx->cls[0], ctx->cls[1], ctx->cls[2], ctx->cls[3], ctx->cls[4], ctx->cls[5] + ctx->cls[6], ctx->cls[6],
                 ctx->cls[7] + ctx->cls[8], ctx->cls[8], ctx->words6);
        xc_line(&X6, &c, &f, line);
        test_assert(ctx->states[0] == LGM4_N_STATE && ctx->states[1] == LGM4_N_STATE && ctx->off_list[0] == 0);
        if (ctx->off_list[1] == 0) {
            fprintf(stderr, "xc6 (b): no lgm4_state record left the list in build (B) (design 7.11 rule 1)\n");
            test_assert(false);
        }
    }
    const uint64_t bad = (want3 ? X3.fails : 0) + (want4 ? X4.fails : 0) + (want6 ? X6.fails : 0);
    free(ctx);
    test_assert(bad == 0);
    return 0;
}

/* A part that failed: named on stderr; the run goes on to the next part and fails at the end. */
static uint32_t
xc_failed(const char *parts)
{
    fprintf(stderr, "test_limdd_gen_xcanon: %s failed\n", parts);
    return 1;
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_xcanon")) return 1;
    if (xc_env()) return 1;
    printf("test_limdd_gen_xcanon: parts xc1 to xc11, xc13 and xc14 of design 7.1, steps U6 and U7\n");
    uint32_t failed = 0;
    if (lgs_part("xc1") && xc1b()) failed += xc_failed("xc1 (b)");
    if ((lgs_part("xc1") || lgs_part("xc2") || lgs_part("xc3") || lgs_part("xc4")) && xc_stream())
        failed += xc_failed("the stream of xc1 (a), xc2, xc3 (b) and xc4 (a)");
    if (lgs_part("xc4") && xc4c()) failed += xc_failed("xc4 (c)");
    if ((lgs_part("xc5") || lgs_part("xc6")) && xc_pools(lgs_part("xc5"), lgs_part("xc6"))) failed += xc_failed("the pools of xc5 and xc6 (a)");
    if (lgs_part("xc7") && xc7()) failed += xc_failed("xc7");
    if (lgs_part("xc8") && xc8()) failed += xc_failed("xc8");
    if (lgs_part("xc9") && xc9()) failed += xc_failed("xc9");
    if (lgs_part("xc10") && xc10()) failed += xc_failed("xc10");
    if (lgs_part("xc11") && xc11()) failed += xc_failed("xc11");
    if (lgs_part("xc13") && xc13()) failed += xc_failed("xc13");
    if (lgs_part("xc14") && xc14()) failed += xc_failed("xc14");
    const bool f3 = lgs_part("xc3"), f4 = lgs_part("xc4"), f6 = lgs_part("xc6");
    if ((f3 || f4 || f6) && xc_fixtures(f3, f4, f6)) failed += xc_failed("the fixtures' xc3 (a), xc4 (b) and xc6 (b)");
    if (failed != 0) {
        fprintf(stderr, "test_limdd_gen_xcanon: %u of the parts asked for failed\n", failed);
        return 1;
    }
    return 0;
}
