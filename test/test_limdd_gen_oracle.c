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
 * Tests for limdd_gen_oracle.h, the brute-force oracle of the generalised
 * LIMDD tests.
 *
 * The later tests will believe the oracle over the library, so the oracle has
 * to be right, and the library cannot say whether it is. It is checked
 * instead against a second brute force written independently: glimdd_ref.py,
 * the script that checks the note glimdd-fully-reduced.tex by brute force and
 * multiplies float matrices with numpy where the oracle multiplies exact
 * exponent tables and enumerates with an odometer. Its results are stored in
 * limdd_gen_oracle_fixtures.txt (written by
 * benchmark/glimdd/gen_oracle_fixtures.py; the file is this test's argument),
 * and every record is recomputed here:
 *
 *   group   the sets in order (15), group sizes, |<G>| by closure, |D_{k-1}|
 *   mul     products and inverses; apply: the action on a dense vector
 *   stab    Stab(v) with its scalars (Def. 1.1), the Lemma 1.2 exhibits first
 *   tbits   the trivial bits of Def. 9.8
 *   skip    skippability, both by the definition and by Lemma 3.1
 *   class   the R4 class by brute force, its least element (Def. 1.7) and
 *           |Z_C| (Lemma 1.5, Example 1.6), and the product form of
 *           Prop. 1.3 on the same node
 *   issue1  the rows of Example 1.4: the printed Prop. 14, with the paper's
 *           scalar-free stabilisers, puts equal or equivalent nodes in
 *           disjoint classes, while the true class holds both labels
 *   counts  stored(i) and quasi(i) of Prop. 11.1
 *
 * The second half needs no fixtures. It checks the oracle's arithmetic
 * against facts the oracle does not use: the conjugation formula of Lemma
 * lem:conj, associativity, inverses, the action as a homomorphism, the
 * uniqueness of standard forms over whole groups (with the odometer's
 * incremental phases), the scalar normal form of Lemma 1.8, and its two
 * skippability tests and two class constructions against each other.
 */

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "limdd_gen_oracle.h"
#include "test_assert.h"

/* --- reading the fixtures ------------------------------------------------- */

static FILE *fx;
static int fx_line = 1;             /* the line being read */

/** The next token, '#' comments skipped; false at the end of the file. */
static bool
fx_tok(char *buf, size_t cap)
{
    int c;
    for (;;) {
        c = fgetc(fx);
        if (c == EOF) return false;
        if (c == '#') {
            while ((c = fgetc(fx)) != EOF && c != '\n') {}
            if (c == EOF) return false;
        }
        if (c == '\n') { fx_line++; continue; }
        if (c == ' ' || c == '\t' || c == '\r') continue;
        break;
    }
    size_t n = 0;
    while (c != EOF && c != ' ' && c != '\t' && c != '\r' && c != '\n') {
        if (n + 1 < cap) buf[n++] = (char)c;
        c = fgetc(fx);
    }
    if (c == '\n') ungetc(c, fx);
    buf[n] = 0;
    return true;
}

static bool
rd_long(long *v)
{
    char b[64], *e;
    if (!fx_tok(b, sizeof b)) return false;
    *v = strtol(b, &e, 10);
    return e != b && *e == 0;
}

static bool
rd_int(int *v)
{
    long l;
    if (!rd_long(&l) || l < -1000000000L || l > 1000000000L) return false;
    *v = (int)l;
    return true;
}

static bool
rd_u64(uint64_t *v)
{
    char b[64], *e;
    if (!fx_tok(b, sizeof b)) return false;
    *v = (uint64_t)strtoull(b, &e, 10);
    return e != b && *e == 0;
}

static bool
rd_dbl(double *v)
{
    char b[64], *e;
    if (!fx_tok(b, sizeof b)) return false;
    *v = strtod(b, &e);
    return e != b && *e == 0;
}

static bool
rd_flag(bool *v)
{
    int i;
    if (!rd_int(&i) || (i != 0 && i != 1)) return false;
    *v = i != 0;
    return true;
}

/** "m k q X", checked before lgo_group_init, which would abort. */
static bool
rd_group(lgo_group_t *G)
{
    int m, k, q;
    bool X;
    if (!rd_int(&m) || !rd_int(&k) || !rd_int(&q) || !rd_flag(&X)) return false;
    if (m < 0 || m > LGO_MAX_QUBITS || k < 0 || q < 1 || q > LGO_MAX_Q) return false;
    lgo_group_init(G, m, k, q, X);
    return true;
}

static bool
rd_vec(lgo_cx *v, uint32_t N)
{
    for (uint32_t y = 0; y < N; y++)
        if (!rd_dbl(&v[y].re) || !rd_dbl(&v[y].im)) return false;
    return true;
}

/** "x d_0 .. d_{M-1} re im". */
static bool
rd_lim(const lgo_group_t *G, lgo_lim_t *g)
{
    long x;
    memset(g, 0, sizeof *g);
    if (!rd_long(&x) || x < 0 || (uint32_t)x >= G->N || (!G->X && x != 0)) return false;
    g->x = (uint32_t)x;
    for (int j = 0; j < G->M; j++) {
        int t;
        if (!rd_int(&t) || t < 0 || t >= G->q) return false;
        g->d[j] = (uint8_t)t;
    }
    return rd_dbl(&g->mu.re) && rd_dbl(&g->mu.im);
}

/* --- the records ---------------------------------------------------------- */

static int
rec_group(void)
{
    lgo_group_t G;
    int M;
    uint64_t nD, size;
    long order, nfree;
    test_assert(rd_group(&G));
    test_assert(rd_int(&M) && rd_u64(&nD) && rd_u64(&size) && rd_long(&order) && rd_long(&nfree));
    test_assert(M == G.M && nD == G.nD && size == G.size);
    for (int j = 0; j < M; j++) {
        long mk;
        test_assert(rd_long(&mk));
        test_assert(mk == (long)G.mask[j]);
    }
    if (order > 0) test_assert(lgo_paper_group_order(&G) == (uint64_t)order);
    if (nfree >= 0) {
        lgo_set_t F;
        lgo_set_init(&F, &G);
        lgo_free_factor(&G, &F);
        const size_t n = lgo_set_size(&F);
        lgo_set_free(&F);
        test_assert(n == (size_t)nfree);
    }
    return 0;
}

static int
rec_mul(void)
{
    lgo_group_t G;
    lgo_lim_t a, b, ab, ainv;
    test_assert(rd_group(&G));
    test_assert(rd_lim(&G, &a) && rd_lim(&G, &b) && rd_lim(&G, &ab) && rd_lim(&G, &ainv));
    const lgo_lim_t p = lgo_mul(&G, &a, &b);
    const lgo_lim_t i = lgo_inv(&G, &a);
    test_assert(lgo_lim_eq(&G, &p, &ab));
    test_assert(lgo_lim_eq(&G, &i, &ainv));
    return 0;
}

static int
rec_apply(void)
{
    lgo_group_t G;
    lgo_lim_t a;
    lgo_cx v[LGO_MAX_DIM], av[LGO_MAX_DIM], got[LGO_MAX_DIM];
    test_assert(rd_group(&G));
    test_assert(rd_lim(&G, &a) && rd_vec(v, G.N) && rd_vec(av, G.N));
    lgo_apply(&G, &a, v, got);
    test_assert(lgo_vequal(got, av, G.N, 1e-9 * fmax(1.0, lgo_vnorm(av, G.N))));
    return 0;
}

static int
rec_stab(void)
{
    lgo_group_t G;
    lgo_cx v[LGO_MAX_DIM];
    long count, nlist;
    uint64_t dg;
    test_assert(rd_group(&G));
    test_assert(rd_vec(v, G.N) && rd_long(&count) && rd_u64(&dg) && rd_long(&nlist));
    test_assert(nlist == 0 || nlist == count);
    lgo_set_t S;
    lgo_set_init(&S, &G);
    lgo_stab(&G, v, &S);
    const int P = lgo_phi_order(&G);
    int bad = 0;
    for (long i = 0; i < nlist; i++) {
        long x;
        int p;
        uint8_t d[LGO_MAX_SETS];
        test_assert(rd_long(&x) && x >= 0 && (uint32_t)x < G.N);
        for (int j = 0; j < G.M; j++) {
            int t;
            test_assert(rd_int(&t) && t >= 0 && t < G.q);
            d[j] = (uint8_t)t;
        }
        test_assert(rd_int(&p) && p >= 0 && p < P);
        const lgo_lim_t g = lgo_lim_make(&G, (uint32_t)x, d, lgo_omega(P, p));
        bad += !lgo_set_contains(&S, &g);
    }
    /* Lemma 1.2: every scalar in Phi_G, and in <w_q> on the diagonal part. */
    for (size_t i = 0; i < S.n; i++) {
        bad += lgo_root_index(S.el[i].mu, P) < 0;
        if (S.el[i].x == 0) bad += lgo_root_index(S.el[i].mu, G.q) < 0;
    }
    const size_t n = lgo_set_size(&S);
    const uint64_t got = lgo_set_digest(&S, true);
    lgo_set_free(&S);
    test_assert(bad == 0);
    test_assert(n == (size_t)count);
    test_assert(got == dg);
    return 0;
}

static int
rec_tbits(void)
{
    lgo_group_t G;
    lgo_cx v[LGO_MAX_DIM];
    bool want[LGO_MAX_QUBITS + 2], got[LGO_MAX_QUBITS + 2];
    test_assert(rd_group(&G) && G.k <= LGO_MAX_QUBITS);
    test_assert(rd_vec(v, G.N));
    for (int i = 0; i <= G.k + 1; i++) test_assert(rd_flag(&want[i]));
    lgo_set_t S;
    lgo_set_init(&S, &G);
    lgo_stab(&G, v, &S);
    lgo_tbits(&S, got);
    lgo_set_free(&S);
    for (int i = 0; i <= G.k + 1; i++) test_assert(got[i] == want[i]);
    return 0;
}

static int
rec_skip(void)
{
    lgo_group_t G;
    lgo_cx s[LGO_MAX_DIM];
    bool want;
    test_assert(rd_group(&G) && G.m >= 1);
    test_assert(rd_vec(s, G.N) && rd_flag(&want));
    test_assert(lgo_skippable(&G, s) == want);
    test_assert(lgo_skippable_brute(&G, s) == want);
    return 0;
}

static int
rec_class(void)
{
    char tag[64];
    lgo_group_t Gc;
    bool untwisted, same;
    lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM];
    lgo_lim_t L1, mn;
    long count, zc, nlist;
    uint64_t dg;
    test_assert(fx_tok(tag, sizeof tag));
    test_assert(rd_group(&Gc) && Gc.m < LGO_MAX_QUBITS);
    test_assert(rd_flag(&untwisted) && rd_flag(&same));
    test_assert(rd_vec(w0, Gc.N) && rd_vec(w1, Gc.N) && rd_lim(&Gc, &L1));
    test_assert(rd_long(&count) && rd_u64(&dg) && rd_long(&zc) && rd_lim(&Gc, &mn) && rd_long(&nlist));
    test_assert(nlist == 0 || nlist == count);

    lgo_set_t T;
    lgo_set_init(&T, &Gc);
    lgo_class_brute(&Gc, w0, w1, &L1, untwisted, &T);
    int bad = 0;
    for (long i = 0; i < nlist; i++) {
        lgo_lim_t g;
        test_assert(rd_lim(&Gc, &g));
        bad += !lgo_set_contains(&T, &g);
    }
    test_assert(bad == 0);
    test_assert(lgo_set_size(&T) == (size_t)count);
    test_assert(lgo_set_digest(&T, false) == dg);
    const lgo_lim_t got = lgo_set_min(&T);
    test_assert(lgo_lim_eq(&Gc, &got, &mn));
    test_assert(lgo_set_scalar_group(&T, &L1, NULL) == (int)zc);

    /* Prop. 1.3 on the same node: the children are equal or inequivalent. */
    lgo_set_t S0, S1, C;
    lgo_set_init(&S0, &Gc);
    lgo_set_init(&S1, &Gc);
    lgo_set_init(&C, &Gc);
    lgo_stab(&Gc, w0, &S0);
    lgo_stab(&Gc, w1, &S1);
    lgo_class_formula(&Gc, &S0, &S1, &L1, Gc.X && same && !untwisted, &C);
    const bool eq = lgo_set_equal(&C, &T);
    lgo_set_free(&C);
    lgo_set_free(&S1);
    lgo_set_free(&S0);
    lgo_set_free(&T);
    test_assert(eq);
    return 0;
}

static int
rec_issue1(void)
{
    char tag[64];
    lgo_group_t Gc;
    bool twisted, same_vec;
    lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM], va[LGO_MAX_DIM], vb[LGO_MAX_DIM];
    lgo_lim_t La, Lb, mn;
    long count;
    test_assert(fx_tok(tag, sizeof tag));
    test_assert(rd_group(&Gc) && Gc.m < LGO_MAX_QUBITS);
    test_assert(rd_flag(&twisted) && rd_flag(&same_vec));
    test_assert(rd_vec(w0, Gc.N) && rd_vec(w1, Gc.N) && rd_lim(&Gc, &La) && rd_lim(&Gc, &Lb));
    test_assert(rd_long(&count) && rd_lim(&Gc, &mn));

    lgo_set_t S0, S1, P0, P1, Pa, Pb, Ta, Tb, Ca;
    lgo_set_t *all[] = { &S0, &S1, &P0, &P1, &Pa, &Pb, &Ta, &Tb, &Ca };
    for (size_t i = 0; i < sizeof all / sizeof *all; i++) lgo_set_init(all[i], &Gc);
    lgo_stab(&Gc, w0, &S0);
    lgo_stab(&Gc, w1, &S1);
    lgo_stab_paper(&S0, &P0);
    lgo_stab_paper(&S1, &P1);
    lgo_class_formula(&Gc, &P0, &P1, &La, twisted, &Pa);
    lgo_class_formula(&Gc, &P0, &P1, &Lb, twisted, &Pb);
    lgo_class_brute(&Gc, w0, w1, &La, false, &Ta);
    lgo_class_brute(&Gc, w0, w1, &Lb, false, &Tb);
    lgo_class_formula(&Gc, &S0, &S1, &La, twisted, &Ca);
    const bool disjoint = !lgo_set_intersects(&Pa, &Pb);
    const bool same_class = lgo_set_equal(&Ta, &Tb);
    const bool both = lgo_set_contains(&Ta, &La) && lgo_set_contains(&Ta, &Lb);
    const bool corrected = lgo_set_equal(&Ca, &Ta);
    const size_t n = lgo_set_size(&Ta);
    const lgo_lim_t got = lgo_set_min(&Ta);
    for (size_t i = 0; i < sizeof all / sizeof *all; i++) lgo_set_free(all[i]);
    lgo_node_vec(&Gc, w0, w1, &La, va);
    lgo_node_vec(&Gc, w0, w1, &Lb, vb);

    test_assert(disjoint);              /* the printed classes */
    test_assert(same_class && both);    /* the true class */
    test_assert(corrected);             /* Prop. 1.3 */
    test_assert(lgo_vequal(va, vb, 2 * Gc.N, 1e-12) == same_vec);
    test_assert(n == (size_t)count);
    test_assert(lgo_lim_eq(&Gc, &got, &mn));
    return 0;
}

static int
rec_counts(void)
{
    int n, k, q;
    bool X;
    lgo_cx s[LGO_MAX_DIM];
    int quasi[LGO_MAX_QUBITS], stored[LGO_MAX_QUBITS];
    test_assert(rd_int(&n) && rd_int(&k) && rd_int(&q) && rd_flag(&X));
    test_assert(n >= 1 && n <= LGO_MAX_QUBITS && k >= 0 && q >= 1 && q <= LGO_MAX_Q);
    test_assert(rd_vec(s, 1u << n));
    lgo_level_counts(n, k, q, X, s, quasi, stored);
    for (int i = 0; i < n; i++) {
        int want;
        test_assert(rd_int(&want));
        test_assert(quasi[i] == want);
    }
    for (int i = 0; i < n; i++) {
        int want;
        test_assert(rd_int(&want));
        test_assert(stored[i] == want);
    }
    return 0;
}

static const struct {
    const char *name;
    int (*fn)(void);
} records[] = {
    { "group",  rec_group  },
    { "mul",    rec_mul    },
    { "apply",  rec_apply  },
    { "stab",   rec_stab   },
    { "tbits",  rec_tbits  },
    { "skip",   rec_skip   },
    { "class",  rec_class  },
    { "issue1", rec_issue1 },
    { "counts", rec_counts },
};
#define NKINDS (sizeof records / sizeof *records)

static int
test_fixtures(const char *path)
{
    fx = fopen(path, "r");
    if (fx == NULL) {
        fprintf(stderr, "cannot open the fixtures %s\n", path);
        return 1;
    }
    size_t seen[NKINDS] = { 0 };
    size_t total = 0;
    long end = -1;
    char kw[64];
    while (fx_tok(kw, sizeof kw)) {
        const int line = fx_line;
        if (strcmp(kw, "end") == 0) {
            test_assert(rd_long(&end));
            break;
        }
        size_t r = 0;
        while (r < NKINDS && strcmp(kw, records[r].name) != 0) r++;
        if (r == NKINDS) {
            fprintf(stderr, "%s:%d: unknown record '%s'\n", path, line, kw);
            return 1;
        }
        if (records[r].fn()) {
            fprintf(stderr, "%s:%d: the oracle disagrees with this '%s' record\n", path, line, kw);
            return 1;
        }
        seen[r]++;
        total++;
    }
    fclose(fx);
    if (end != (long)total) {
        fprintf(stderr, "%s: %zu records read, the end record says %ld (truncated?)\n", path, total, end);
        return 1;
    }
    for (size_t r = 0; r < NKINDS; r++) {
        if (seen[r] == 0) {
            fprintf(stderr, "%s: no '%s' records\n", path, records[r].name);
            return 1;
        }
        printf("fixtures %-7s %4zu records agree with glimdd_ref.py\n", records[r].name, seen[r]);
    }
    return 0;
}

/* --- checks without fixtures ---------------------------------------------- */

static uint64_t rng_state = UINT64_C(0x2545F4914F6CDD1D);
static uint64_t
rnd(void)
{
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return rng_state;
}

static double rnd_unit(void) { return (double)(rnd() >> 11) / 9007199254740992.0; }

static lgo_cx
rnd_scalar(void)
{
    switch (rnd() % 6) {
    case 0: return lgo_c(1, 0);
    case 1: return lgo_c(-1, 0);
    case 2: return lgo_c(0, 1);
    case 3: return lgo_omega(8, (long)(rnd() % 8));
    case 4: return lgo_c(2, 0);
    default: return lgo_c(2 * rnd_unit() - 1, 2 * rnd_unit() - 1);
    }
}

static lgo_lim_t
rnd_lim(const lgo_group_t *G)
{
    lgo_lim_t g = lgo_lim_scalar(rnd_scalar());
    g.x = G->X ? (uint32_t)(rnd() % G->N) : 0;
    for (int j = 0; j < G->M; j++) g.d[j] = (uint8_t)(rnd() % (uint64_t)G->q);
    return g;
}

/** A nonzero state on m qubits: a basis state, |+..+>, a product, sparse or dense. */
static void
rnd_state(int m, lgo_cx *v)
{
    const uint32_t N = 1u << m;
    const uint64_t kind = rnd() % 5;
    for (uint32_t y = 0; y < N; y++) v[y] = lgo_c(0, 0);
    if (kind == 0) {
        v[rnd() % N] = lgo_c(1, 0);
    } else if (kind == 1) {
        for (uint32_t y = 0; y < N; y++) v[y] = lgo_c(1, 0);
    } else if (kind == 2) {
        v[0] = lgo_c(1, 0);
        for (int i = 0; i < m; i++) {
            const lgo_cx a = rnd() % 4 ? lgo_c(1, 0) : lgo_c(0, 0);
            const lgo_cx b = (rnd() % 4 || a.re == 0) ? rnd_scalar() : lgo_c(0, 0);
            for (uint32_t y = (1u << i); y-- > 0; ) {
                v[2 * y + 1] = lgo_cmul(v[y], b);
                v[2 * y] = lgo_cmul(v[y], a);
            }
        }
    } else {
        for (uint32_t y = 0; y < N; y++)
            if (kind == 4 || rnd() % 2) v[y] = rnd_scalar();
    }
    if (lgo_vnorm(v, N) == 0) v[0] = lgo_c(1, 0);
}

static void
rnd_group(lgo_group_t *G, int mmin, int mmax, int kmax, int qmax)
{
    const int m = mmin + (int)(rnd() % (uint64_t)(mmax - mmin + 1));
    const int k = (int)(rnd() % (uint64_t)(kmax + 1));
    const int q = 1 + (int)(rnd() % (uint64_t)qmax);
    lgo_group_init(G, m, k, q, rnd() % 2);
}

/**
 * Lemma lem:conj, which the oracle does not use: conjugating D(d) by X^r
 * gives w_q^Phi D(Psi), with Psi(d,r)_c = (-1)^{|c & r|} times the sum of the
 * d_a over the sets a with c <= a <= c | r, and Phi(d,r) = sum of d_a, a <= r.
 */
static int
test_conjugation(void)
{
    for (int t = 0; t < 2000; t++) {
        lgo_group_t G;
        rnd_group(&G, 1, LGO_MAX_QUBITS, LGO_MAX_QUBITS, 9);
        lgo_group_init(&G, G.m, G.k, G.q, true);
        const uint32_t r = (uint32_t)(rnd() % G.N);
        lgo_lim_t D = rnd_lim(&G), Xr = lgo_lim_identity();
        D.x = 0;
        D.mu = lgo_c(1, 0);
        Xr.x = r;
        const lgo_lim_t XD = lgo_mul(&G, &Xr, &D);
        const lgo_lim_t got = lgo_mul(&G, &XD, &Xr);
        long phi = 0;
        lgo_lim_t want = lgo_lim_identity();
        for (int a = 0; a < G.M; a++)
            if ((G.mask[a] & ~r) == 0) phi += D.d[a];
        for (int c = 0; c < G.M; c++) {
            long s = 0;
            const uint32_t mc = G.mask[c];
            for (int a = 0; a < G.M; a++)
                if ((G.mask[a] & mc) == mc && (G.mask[a] & ~(mc | r)) == 0) s += D.d[a];
            if (__builtin_popcount(mc & r) % 2) s = -s;
            want.d[c] = (uint8_t)(((s % G.q) + G.q) % G.q);
        }
        want.mu = lgo_omega(G.q, phi);
        test_assert(lgo_lim_eq(&G, &got, &want));
    }
    return 0;
}

/** The group laws, the action, keys and decoding, on random elements. */
static int
test_arithmetic(void)
{
    for (int t = 0; t < 3000; t++) {
        lgo_group_t G;
        rnd_group(&G, 0, LGO_MAX_QUBITS, LGO_MAX_QUBITS, 9);
        const lgo_lim_t a = rnd_lim(&G), b = rnd_lim(&G), c = rnd_lim(&G);
        const lgo_lim_t ab = lgo_mul(&G, &a, &b), bc = lgo_mul(&G, &b, &c);
        const lgo_lim_t l = lgo_mul(&G, &ab, &c), r = lgo_mul(&G, &a, &bc);
        test_assert(lgo_lim_eq(&G, &l, &r));
        const lgo_lim_t ai = lgo_inv(&G, &a), id = lgo_lim_identity();
        const lgo_lim_t p1 = lgo_mul(&G, &a, &ai), p2 = lgo_mul(&G, &ai, &a);
        test_assert(lgo_lim_eq(&G, &p1, &id) && lgo_lim_eq(&G, &p2, &id));

        lgo_cx v[LGO_MAX_DIM], u1[LGO_MAX_DIM], u2[LGO_MAX_DIM];
        rnd_state(G.m, v);
        lgo_apply(&G, &ab, v, u1);
        lgo_apply(&G, &b, v, u2);
        lgo_apply(&G, &a, u2, u2);
        test_assert(lgo_vequal(u1, u2, G.N, 1e-9 * fmax(1.0, lgo_vnorm(u1, G.N))));

        lgo_mono_t mo;
        lgo_lim_t back;
        lgo_to_mono(&G, &a, &mo);
        test_assert(lgo_from_mono(&G, &mo, &back) && lgo_lim_eq(&G, &back, &a));
        if (G.keyable) {
            const lgo_lim_t k = lgo_from_key(&G, lgo_key(&G, &a), a.mu);
            test_assert(lgo_lim_eq(&G, &k, &a));
        }

        /* Lemma 1.8: mu = lambda0 w_P^p with 0 <= arg lambda0 < 2 pi / P. */
        lgo_cx l0;
        int p;
        lgo_scalar_split(&G, a.mu, &l0, &p);
        const int P = lgo_phi_order(&G);
        test_assert(p >= 0 && p < P);
        test_assert(lgo_ceq(lgo_cmul(l0, lgo_omega(P, p)), a.mu, 1e-12));
        test_assert(lgo_arg02(l0) < LGO_TAU / P + 1e-9);
    }
    return 0;
}

/**
 * Every element of small groups, from the odometer: its phases are f_d, its
 * key counts up, and decoding its monomial gives it back, so different group
 * parts are different matrices modulo scalars (standard forms are unique).
 */
static int
test_enumeration(void)
{
    size_t total = 0;
    for (int m = 0; m <= 4; m++)
        for (int k = 0; k <= m; k++)
            for (int q = 1; q <= 4; q++)
                for (int X = 0; X <= 1; X++) {
                    lgo_group_t G;
                    lgo_group_init(&G, m, k, q, X);
                    if (G.size > 70000) continue;
                    uint64_t key = 0;
                    for (uint32_t x = 0; x < lgo_num_x(&G); x++) {
                        lgo_diter_t it;
                        lgo_diter_start(&it, LGO_MAX_QUBITS);
                        do {
                            const lgo_lim_t g = lgo_lim_make(&G, x, it.d, lgo_c(1, 0));
                            test_assert(lgo_key(&G, &g) == key);
                            test_assert(it.dkey == key % G.nD);
                            for (uint32_t y = 0; y < G.N; y++) test_assert(it.f[y] == lgo_fd(&G, it.d, y));
                            lgo_mono_t mo;
                            lgo_lim_t back;
                            lgo_to_mono(&G, &g, &mo);
                            mo.mu = lgo_omega(G.q, (long)(key % (uint64_t)G.q));
                            test_assert(lgo_from_mono(&G, &mo, &back));
                            test_assert(back.x == g.x && memcmp(back.d, g.d, sizeof g.d) == 0);
                            key++;
                        } while (lgo_diter_next(&G, &it));
                    }
                    test_assert(key == G.size);
                    total += (size_t)key;
                }
    printf("(%zu group elements enumerated)\n", total);
    return 0;
}

/** lgo_skippable (Lemma 3.1) against lgo_skippable_brute, on lifts and others. */
static int
test_skippable(void)
{
    int yes = 0;
    for (int t = 0; t < 400; t++) {
        lgo_group_t G, Gc;
        rnd_group(&G, 1, 3, 2, 4);
        if (G.size > 20000) continue;
        lgo_group_init(&Gc, G.m - 1, G.k, G.q, G.X);
        lgo_cx w[LGO_MAX_DIM], s[LGO_MAX_DIM];
        rnd_state(Gc.m, w);
        const uint64_t mode = rnd() % 3;
        if (mode == 0) {
            const lgo_lim_t h = rnd_lim(&G);
            lgo_lift(w, Gc.m, 1, s);
            lgo_apply(&G, &h, s, s);
        } else if (mode == 1) {
            const lgo_lim_t L = rnd_lim(&Gc);
            lgo_node_vec(&Gc, w, w, &L, s);
        } else {
            rnd_state(G.m, s);
        }
        const bool fast = lgo_skippable(&G, s);
        test_assert(fast == lgo_skippable_brute(&G, s));
        if (mode == 0) test_assert(fast);
        yes += fast;
    }
    printf("(%d skippable states)\n", yes);
    return 0;
}

/** lgo_class_brute against lgo_class_formula, children equal or inequivalent. */
static int
test_classes(void)
{
    static const int cfg[][4] = {
        { 1, 0, 2, 1 }, { 1, 1, 2, 1 }, { 1, 0, 4, 1 }, { 1, 0, 3, 1 }, { 1, 0, 1, 1 },
        { 2, 0, 2, 1 }, { 2, 1, 2, 0 }, { 2, 0, 4, 0 }, { 1, 1, 4, 0 }, { 2, 1, 2, 1 },
    };
    for (size_t c = 0; c < sizeof cfg / sizeof *cfg; c++)
        for (int t = 0; t < 6; t++) {
            lgo_group_t Gc;
            lgo_group_init(&Gc, cfg[c][0], cfg[c][1], cfg[c][2], cfg[c][3]);
            lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM];
            lgo_lim_t L1 = rnd_lim(&Gc), h;
            rnd_state(Gc.m, w0);
            if (t % 2) {
                memcpy(w1, w0, sizeof w0);
            } else {
                rnd_state(Gc.m, w1);
                if (lgo_equiv(&Gc, w0, w1, &h)) {      /* L1 w1 = (L1 h) w0 */
                    L1 = lgo_mul(&Gc, &L1, &h);
                    memcpy(w1, w0, sizeof w0);
                }
            }
            const bool same = lgo_vequal(w0, w1, Gc.N, 0);
            lgo_set_t S0, S1, T, C;
            lgo_set_init(&S0, &Gc);
            lgo_set_init(&S1, &Gc);
            lgo_set_init(&T, &Gc);
            lgo_set_init(&C, &Gc);
            lgo_stab(&Gc, w0, &S0);
            lgo_stab(&Gc, w1, &S1);
            lgo_class_brute(&Gc, w0, w1, &L1, false, &T);
            lgo_class_formula(&Gc, &S0, &S1, &L1, Gc.X && same, &C);
            const bool eq = lgo_set_equal(&T, &C), has = lgo_set_contains(&T, &L1);
            lgo_set_free(&C);
            lgo_set_free(&T);
            lgo_set_free(&S1);
            lgo_set_free(&S0);
            test_assert(eq && has);
        }
    return 0;
}

int
main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "usage: %s limdd_gen_oracle_fixtures.txt\n", argv[0]);
        return 1;
    }
    if (test_fixtures(argv[1])) return 1;
    if (test_conjugation()) return 1;
    printf("conjugation by X^r (lem:conj):            ok\n");
    if (test_arithmetic()) return 1;
    printf("group laws, action, keys, scalar split:   ok\n");
    if (test_enumeration()) return 1;
    printf("enumeration and unique standard forms:     ok\n");
    if (test_skippable()) return 1;
    printf("skippable by Lemma 3.1 = by definition:   ok\n");
    if (test_classes()) return 1;
    printf("R4 class by brute force = Prop. 1.3:       ok\n");
    return 0;
}
