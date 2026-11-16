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
 * What the tests of milestone M3 share (design_m3.md 0.5, 6.5 and 7): how a test opens a session of
 * the generalised LIMDD, the marks that show ThreadSanitizer the hand-offs it cannot see, the
 * conventions of section 7, dense vectors of a diagram, the qubit order of the oracle header, and
 * the structural digest of an edge. One header for one test program: it defines Lace tasks and the
 * test's hand-off word.
 *
 * ONCE, at the top of main, before any session:
 *
 *     if (lgs_main_init("test_limdd_gen_stab")) return 1;
 *
 * stdout becomes line-buffered, so that a log shows how far a run got (D83 (e)); the float weights'
 * merging rule is set, the hybrid rule at relative tolerance 1e-12 and zero tolerance 0, which must
 * come before any weight table and can be chosen once per process (0.5; D49); GLIMDD_TEST_WORKERS
 * (1 to 8, by default 1; D80) is read, the Lace workers of every part that names no count of its own,
 * and GLIMDD_TEST_PARTS, a comma-separated list of the parts to run (D72 (g)); both are printed.
 *
 * A SESSION, from main or from a part that runs off Lace:
 *
 *     lgs_session_t S = lgs_session_of(n, k, q, QISQ2_MAP, fn);    (or COMP_HASHMAP for floats)
 *     S.workers = 8;                                                (and any other field)
 *     if (lgs_session_run(&S)) return 1;
 *
 * starts Lace and Sylvan, makes the tables of the group G(k,q) (with X if S.x), runs fn(&S) on a Lace
 * worker, and takes it all down again. Sylvan's start and stop run in Lace tasks, so that Sylvan's
 * own RUN of a TOGETHER task happens on a worker; around every RUN from main the test hands off
 * with handoff_give and handoff_take; after the session's init, before its quit and around each
 * collection a part makes, handoff_all hands every worker's history to every other (D82 (c)):
 *
 *     handoff_all(); CALL(limdd_gc); handoff_all();
 *
 * The tables are 2^14 buckets each by default, a power of two (D38) and at least 2048 x 8, so that a
 * session of up to 8 workers that is not meant to fill a table does not stop at low use (D92).
 *
 * A PART'S OWN LEAVES (a TOGETHER task, a SPAWN tree) take a mark that the part gave after making
 * their inputs, and give a mark of their own at their end, which the part takes after them, as M2's
 * tests do (lgs_mark_t).
 *
 * The marks assert nothing that Lace does not order already: they are what ThreadSanitizer is shown
 * of it. Only handoff_all is a TOGETHER task, and only under ThreadSanitizer.
 */

#ifndef LIMDD_GEN_SESSION_H
#define LIMDD_GEN_SESSION_H

#include <inttypes.h>
#include <math.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan.h>
#include <sylvan_platform.h>

#include "qsylvan.h"
#include "qsylvan_glimdd_group.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_limdd_group.h"
#include "sylvan_edge_weights.h"

#include "limdd_gen_oracle.h"
#include "test_assert.h"

#if defined(__SANITIZE_THREAD__)
#define LGS_TSAN 1
#elif defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define LGS_TSAN 1
#endif
#endif

/* --- Hand-off marks (D82 (c)) ------------------------------------------------------------ */

/* The word of every mark from main to a worker and back. */
static _Atomic(uint64_t) lgs_handoff_word;

/* Before a hand-off: what this thread wrote is released. */
static inline void
handoff_give(void)
{
    atomic_fetch_add_explicit(&lgs_handoff_word, 1, memory_order_release);
}

/* After a hand-off: what the giver released is acquired. */
static inline void
handoff_take(void)
{
    (void)atomic_load_explicit(&lgs_handoff_word, memory_order_acquire);
}

#ifdef LGS_TSAN
/* The argument keeps TOGETHER's variadic part from being empty. */
VOID_TASK_1(lgs_handoff_all_task, int, unused)
{
    (void)unused;
    handoff_give();
    lace_barrier();
    handoff_take();
}
#endif

/*
 * Every worker's history to every other, as ThreadSanitizer sees it; from a Lace task. Nothing in
 * other builds, where a TOGETHER task at 8 workers on a loaded machine would only cost time.
 */
static inline void
handoff_all(void)
{
#ifdef LGS_TSAN
    TOGETHER(lgs_handoff_all_task, 0);
#endif
}

/* A mark of a part's own leaves: a word on a line of its own. */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    _Atomic(uint64_t) word;
} lgs_mark_t;

static inline void
lgs_mark_give(lgs_mark_t *m)
{
    atomic_fetch_add_explicit(&m->word, 1, memory_order_release);
}

static inline void
lgs_mark_take(lgs_mark_t *m)
{
    (void)atomic_load_explicit(&m->word, memory_order_acquire);
}

/* --- The conventions of section 7 ----------------------------------------------------------- */

/* GLIMDD_TEST_WORKERS and GLIMDD_TEST_PARTS, as lgs_main_init read them. */
static unsigned lgs_test_workers = 1;
static const char *lgs_test_parts = NULL;

/* Whether the part of this name runs: all of them, or those GLIMDD_TEST_PARTS names. */
static inline bool
lgs_part(const char *name)
{
    if (lgs_test_parts == NULL) return true;
    const size_t n = strlen(name);
    for (const char *s = lgs_test_parts; (s = strstr(s, name)) != NULL; s += n)
        if ((s == lgs_test_parts || s[-1] == ',') && (s[n] == ',' || s[n] == '\0')) return true;
    return false;
}

/* Once, first in main: see the header's comment. 1 if GLIMDD_TEST_WORKERS is out of range. */
static inline int
lgs_main_init(const char *test)
{
    setvbuf(stdout, NULL, _IOLBF, 0);
    /* The rule must precede every weight table, and Sylvan takes it once per process: here, once. */
    sylvan_edge_weights_set_hybrid_tolerance(1e-12, 0.0);
    lgs_test_parts = getenv("GLIMDD_TEST_PARTS");
    const char *w = getenv("GLIMDD_TEST_WORKERS");
    if (w != NULL) {
        char *end = NULL;
        const unsigned long v = strtoul(w, &end, 10);
        if (*w < '0' || *w > '9' || *end != '\0' || v < 1 || v > 8) {
            fprintf(stderr, "GLIMDD_TEST_WORKERS takes 1 to 8 workers, not %s\n", w);
            return 1;
        }
        lgs_test_workers = (unsigned)v;
    }
    printf("%s: sessions on %u Lace worker(s) where a part names no count; parts %s\n", test, lgs_test_workers,
           lgs_test_parts == NULL ? "all" : lgs_test_parts);
    return 0;
}

/* --- Sessions (design 0.5) -------------------------------------------------------------------- */

typedef struct lgs_session lgs_session_t;

struct lgs_session {
    uint32_t n, k, q;
    bool x;                     /* the bit flips are in the group (M4); M3's own functions refuse them */
    int backend;                /* QISQ2_MAP, exact weights, or COMP_HASHMAP, floats */
    bool l2;                    /* L2 normalisation, floats only */
    bool dual;                  /* dual storage of the stores (design 2.2), set before the first one */
    bool bdd;                   /* Sylvan's BDDs too: the theory test */
    unsigned workers;           /* Lace's */
    size_t node_t, body_t, lim_t, stab_t;   /* buckets of the four tables */
    size_t wgt, wgt_max;        /* the weight table and what it may grow to (D86) */
    size_t sylvan;              /* Sylvan's node table, and its operation cache unless cache is set */
    size_t cache;               /* Sylvan's operation cache apart from its node table, a power of two; 0: as sylvan */
    int (*fn)(const lgs_session_t *);
    void *ctx;                  /* fn's */
    uint64_t seed;
};

/* A session of G(k,q) on n qubits with the defaults of the header's comment. */
static inline lgs_session_t
lgs_session_of(uint32_t n, uint32_t k, uint32_t q, int backend, int (*fn)(const lgs_session_t *))
{
    lgs_session_t S;
    memset(&S, 0, sizeof(S));
    S.n = n;
    S.k = k;
    S.q = q;
    S.backend = backend;
    S.workers = lgs_test_workers;
    S.node_t = S.body_t = S.lim_t = S.stab_t = (size_t)1 << 14;
    S.wgt = S.wgt_max = (size_t)1 << 16;
    S.sylvan = (size_t)1 << 16;
    S.fn = fn;
    return S;
}

/* Sylvan's start, on a worker. */
TASK_1(int, lgs_sylvan_start_task, const lgs_session_t *, S)
{
    handoff_take();
    const size_t cache = S->cache != 0 ? S->cache : S->sylvan;
    sylvan_set_sizes(S->sylvan, S->sylvan, cache, cache);
    sylvan_init_package();
    if (S->bdd) sylvan_init_bdd();
    qsylvan_init_simulator(S->wgt, S->wgt_max < S->wgt ? S->wgt : S->wgt_max, -1, S->backend, NORM_LOW);
    handoff_all();
    handoff_give();
    return 0;
}

/* Sylvan's stop, on a worker. */
VOID_TASK_0(lgs_sylvan_stop_task)
{
    handoff_take();
    handoff_all();
    sylvan_quit();
    handoff_give();
}

/* The session's tables, fn, and the tables' end, on a worker. */
TASK_1(int, lgs_session_task, const lgs_session_t *, S)
{
    handoff_take();
    const limdd_group_spec_t spec = { .k = S->k, .q = S->q, .x = S->x };
    limdd_nodes_init_with(glimdd_group(spec), S->n, S->node_t, S->body_t, S->lim_t, S->stab_t);
    test_assert(strcmp(limdd_group->name, "glimdd") == 0);
    limdd_set_l2(S->l2);
    if (S->dual) glimdd_set_dual_storage(true);
    handoff_all();
    const int rc = S->fn == NULL ? 0 : S->fn(S);
    test_assert(glimdd_scratch_depth() == 0);
    handoff_all();
    limdd_set_l2(false);
    limdd_nodes_quit();
    handoff_all();
    handoff_give();
    return rc;
}

/* One session, from Lace's start to its stop; S->fn runs inside it. From main, or off Lace. */
static inline int
lgs_session_run(const lgs_session_t *S)
{
    lace_start(S->workers, 0);
    handoff_give();
    (void)RUN(lgs_sylvan_start_task, S);
    handoff_take();
    handoff_give();
    const int rc = RUN(lgs_session_task, S);
    handoff_take();
    handoff_give();
    RUN(lgs_sylvan_stop_task);
    handoff_take();
    lace_stop();
    return rc;
}

/* --- Dense vectors and the qubit order -------------------------------------------------------- */

/*
 * The library's basis layout has qubit j at bit j; limdd_gen_oracle.h and the fixtures have qubit 0
 * as the most significant bit. Reversing the n low bits converts either way.
 */
static inline uint64_t
lgs_rev(uint64_t y, uint32_t n)
{
    uint64_t r = 0;
    for (uint32_t j = 0; j < n; j++) r |= ((y >> j) & 1u) << (n - 1 - j);
    return r;
}

/*
 * The amplitude of e, read at level 0, at the basis state y of the oracle's order. On a worker. limdd_eval reads
 * bits[j] for j < n only; the rest is zero all the same, as GCC 13 and 15 at -O2 and -O3 take the const pointer to
 * read it all.
 */
static inline lgo_cx
lgs_amp(LIMDD e, uint32_t n, uint64_t y)
{
    bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
    const uint64_t ylib = lgs_rev(y, n);
    for (uint32_t j = 0; j < n; j++) bits[j] = (ylib >> j) & 1u;
    const complex_t c = weight_as_complex(limdd_eval(e, bits, n));
    return lgo_c(c.r, c.i);
}

/* All 2^n amplitudes of e, n <= 30, in the oracle's order. On a worker. */
static inline void
lgs_dense(LIMDD e, uint32_t n, lgo_cx *out)
{
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) out[y] = lgs_amp(e, n, y);
}

/* Whether two dense vectors agree within tol in every entry. */
static inline bool
lgs_dense_eq(const lgo_cx *a, const lgo_cx *b, uint64_t len, double tol)
{
    for (uint64_t y = 0; y < len; y++)
        if (fabs(a[y].re - b[y].re) > tol || fabs(a[y].im - b[y].im) > tol) return false;
    return true;
}

/* --- The structural digest (design 6.5) --------------------------------------------------------- */

/*
 * A hash of an edge that reads no index: over each node's var, its zero edges, its children's
 * digests, and each label's digits (skey and digit, in skey order), X-part and scalar. On exact weights
 * the scalar enters as weight_as_complex with re and im rounded to 30 bits of mantissa, so an equal
 * value has an equal image; on floats, where a rebuilt value can differ within the merge tolerance,
 * each is rounded to an absolute grid of 2^-30 instead. Equal across runs, worker counts and
 * collections; on floats only for inputs whose values lie off the grid's cell edges.
 */
#define LGS_DIGEST_ZERO UINT64_C(0x5a45524f5a45524f)
#define LGS_DIGEST_LEAF UINT64_C(0x4c4541464c454146)
#define LGS_DIGEST_NODE UINT64_C(0x4e4f44454e4f4445)
#define LGS_DIGEST_EDGE UINT64_C(0x4544474545444745)
#define LGS_DIGEST_LIM  UINT64_C(0x4c494d204c494d20)

static inline uint64_t
lgs_mix(uint64_t z)
{
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

static inline uint64_t
lgs_hash(uint64_t h, uint64_t v)
{
    return lgs_mix(h ^ lgs_mix(v + UINT64_C(0x9E3779B97F4A7C15)));
}

/* A real number as the digest reads it. */
static inline uint64_t
lgs_digest_real(double x, bool exact)
{
    if (!exact) return (uint64_t)llround(ldexp(x, 30));
    int e = 0;
    const double m = frexp(x, &e);
    long long mm = llround(ldexp(m, 30));
    if (mm == (1LL << 30) || mm == -(1LL << 30)) {
        mm /= 2;
        e++;
    }
    if (mm == 0) e = 0;
    return (uint64_t)mm ^ ((uint64_t)(uint32_t)e << 40);
}

static inline uint64_t
lgs_digest_label(LIMDD_LIM l)
{
    const bool exact = sylvan_get_edge_weight_type() == WGT_QISQ2;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_sparse_t D;
    glimdd_lim_decode(l, &D);
    uint64_t h = lgs_hash(LGS_DIGEST_LIM, D.n);
    for (uint32_t i = 0; i < D.n; i++) h = lgs_hash(lgs_hash(h, D.key[i]), D.dig[i]);
    for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++) h = lgs_hash(h, D.x.w[w]);
    glimdd_scratch_close(f);
    const complex_t c = weight_as_complex(glimdd_lim_weight(l));
    return lgs_hash(lgs_hash(h, lgs_digest_real(c.r, exact)), lgs_digest_real(c.i, exact));
}

/* The digest of each node met, by its index: an index is a key of one walk, and enters no digest. */
typedef struct {
    LIMDD_TARG *t;
    uint64_t *d;
    size_t cap, used;
} lgs_memo_t;

static inline uint64_t *
lgs_memo_find(lgs_memo_t *m, LIMDD_TARG t)
{
    size_t i = (size_t)lgs_mix(t) & (m->cap - 1);
    while (m->t[i] != 0 && m->t[i] != t) i = (i + 1) & (m->cap - 1);
    return m->t[i] == t ? &m->d[i] : NULL;
}

static inline void
lgs_memo_put(lgs_memo_t *m, LIMDD_TARG t, uint64_t d)
{
    if (2 * (m->used + 1) > m->cap) {
        lgs_memo_t g = { NULL, NULL, 2 * m->cap, 0 };
        g.t = (LIMDD_TARG *)calloc(g.cap, sizeof(LIMDD_TARG));
        g.d = (uint64_t *)calloc(g.cap, sizeof(uint64_t));
        if (g.t == NULL || g.d == NULL) {
            fprintf(stderr, "lgs_digest: out of memory\n");
            exit(1);
        }
        for (size_t i = 0; i < m->cap; i++)
            if (m->t[i] != 0) lgs_memo_put(&g, m->t[i], m->d[i]);
        free(m->t);
        free(m->d);
        *m = g;
    }
    size_t i = (size_t)lgs_mix(t) & (m->cap - 1);
    while (m->t[i] != 0) i = (i + 1) & (m->cap - 1);
    m->t[i] = t;
    m->d[i] = d;
    m->used++;
}

static inline uint64_t lgs_digest_edge(LIMDD e, lgs_memo_t *m);

static inline uint64_t
lgs_digest_node(LIMDD_TARG t, lgs_memo_t *m)
{
    if (t == LIMDD_TERMINAL) return LGS_DIGEST_LEAF;
    const uint64_t *known = lgs_memo_find(m, t);
    if (known != NULL) return *known;
    uint64_t h = lgs_hash(LGS_DIGEST_NODE, limdd_node_var(t));
    h = lgs_hash(h, lgs_digest_edge(limdd_node_low(t), m));
    h = lgs_hash(h, lgs_digest_edge(limdd_node_high(t), m));
    lgs_memo_put(m, t, h);
    return h;
}

static inline uint64_t
lgs_digest_edge(LIMDD e, lgs_memo_t *m)
{
    if (limdd_edge_is_zero(e)) return LGS_DIGEST_ZERO;
    const uint64_t h = lgs_hash(LGS_DIGEST_EDGE, lgs_digest_label(limdd_label(e)));
    return lgs_hash(h, lgs_digest_node(limdd_target(e), m));
}

/* The digest of e. On a worker, between collections. */
static inline uint64_t
lgs_digest(LIMDD e)
{
    lgs_memo_t m = { NULL, NULL, 64, 0 };
    m.t = (LIMDD_TARG *)calloc(m.cap, sizeof(LIMDD_TARG));
    m.d = (uint64_t *)calloc(m.cap, sizeof(uint64_t));
    if (m.t == NULL || m.d == NULL) {
        fprintf(stderr, "lgs_digest: out of memory\n");
        exit(1);
    }
    const uint64_t h = lgs_digest_edge(e, &m);
    free(m.t);
    free(m.d);
    return h;
}

#endif // LIMDD_GEN_SESSION_H
