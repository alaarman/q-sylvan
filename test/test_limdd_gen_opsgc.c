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
 * Collections and concurrency inside the gates and operations of the generalised LIMDD (milestone
 * M5, design_m5.md 5 and 6.1): collections forced at the tasks' entries by the test hook
 * (glimdd_gates_gc_line), compared with runs without them by counts, amplitudes and store keys; 8
 * workers against 1; the table-full paths; and a weight remap inside an operation.
 *
 * The parts are design 6.1's GG1 to GG7, step V9 (design 7), as the fix of its reviews amended them (D344 to D350, D353).
 * They hold the concurrency and collection rules of design 5 (5.1, 5.2, 5.4, 5.7) and the risk R1 of design 7.4.
 * By design 6.1's rule (a part asserts a statement of the note's sec:gates when one of its rows fails if the
 * statement's conclusion fails for what the row runs), GG1 and GG6 assert lem:recurse, cor:recurse-canon (i) and (ii)
 * and, on their member gates, cor:gate-root; GG2, GG3 and GG7 assert lem:recurse; GG4 and GG5 assert none (D350).
 *   gg1  collections inside operations: random circuits of OP4's kind, each gate through the public
 *        calls with the hook at every task entry (every = 1) or at every third or seventh, at 1 and 2
 *        workers, and at 8 workers on two circuits of their own and on four circuits at once, one a
 *        worker (D345, D353); after every gate the result's per-level counts, amplitudes and the store keys
 *        of the nodes it reaches against a session that ran the same circuit with no collection, and its
 *        amplitudes against the dense reference.
 *   gg2  the protected states after the collections: their amplitudes, and the refs stacks' depths.
 *   gg3  8 workers against 1, with no collection: OP3's gates on the corpus at n = 5, a state's rows on
 *        every worker at once (D346).
 *   gg4  the ThreadSanitizer run of this test at 8 workers (design 7.2 item 4): no row of its own.
 *   gg5  the table-full paths of design 5.7, one forked row per table.
 *   gg6  a collection between two gates in the middle of a circuit, against a session without it.
 *   gg7  every task's call of the hook (D347), and a weight remap inside an operation, at every task entry
 *        of the gate in turn, on DG's and on CG's weights (D348).
 * Each part's header below says what it runs.
 *
 * WHAT IS COMPARED (design 6.3, R7; M4's design 6 and 7.11 rule 5; D274, D276). A collection can free a node
 * and a later step can make the same state again at another index; with X, R2 orients a node by its
 * children's indices, so its labels and edges as values may then differ. Across a collection, a session or a
 * worker count the parts compare only what no orientation changes: the per-level stored and quasi counts
 * (prop:counts), the amplitudes, and the store key of each node a state reaches (its level, R's reduced
 * echelon basis and L's Howell profile, as M4's test_limdd_gen_xgc reads it), as a sorted multiset. No edge,
 * label or weight index is held across a collection: the dense references and records are doubles, and the two vectors
 * of weight indices the parts build from (a corpus state's, and design 4.5's (ii) of a result's own amplitudes) are used
 * at once, limdd_lim_generation() asserted unchanged across the build (R5). Comparisons by handle
 * are made within one session with no collection between, limdd_lim_generation() asserted unchanged (D276):
 * design 4.5's (iii), skip normal form at level 0 leaving each result as it is; and gg7's indices of the gate
 * table's entries its gate reads before and after its gate, which the remap must move (D348). On floats
 * two canonical diagrams of states that differ by rounding can differ in their counts (design 4.5), so
 * there the counts and store keys are compared and a difference counted, not asserted, and the amplitudes
 * are asserted (D337). Every count that follows the workers' interleaving or the lossy cache (collections,
 * hook calls) is printed after "counts info:" (D287) and the float differences after "float info:"
 * (D267, D339); the parts that name their own worker counts (gg1, gg2, gg3, gg5, gg7) print the same lines
 * at every GLIMDD_TEST_WORKERS, and their comparisons across worker counts are asserted in the process.
 *
 * Every run of this test starts 8 workers of its own (gg1's and gg3's 8-worker sessions), whatever
 * GLIMDD_TEST_WORKERS says. Where 8 workers run at once (gg1's eight circuits, gg3's rows), each worker's state and
 * results lie on lines of their own, and the hand-offs to and from the leaves are shown by marks (lgs_mark_t). GLIMDD_TEST_WORKERS (1 to 8) sets gg6's workers; GLIMDD_TEST_PARTS runs the parts it
 * names (design 6's conventions).
 */

#include <inttypes.h>
#include <math.h>
#include <signal.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdio.h>
#include <sched.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "qsylvan_gates.h"
#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_gates.h"
#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_glimdd_xstab.h"
#include "qsylvan_glimdd_zn.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_inspect.h"
#include "qsylvan_limdd_lim.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_oracle_m5.h"
#include "limdd_gen_session.h"

#if defined(__SANITIZE_ADDRESS__)
#define TEST_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define TEST_ASAN 1
#endif
#endif

/* The seed of every draw; each part derives its own from it. */
#define GG_SEED UINT64_C(20261128)

/* The most qubits of a state whose records a part keeps (gg1, gg2, gg3, gg6), and so the largest dense vector there. */
#define GG_MAX_N 5
#define GG_DIM (UINT32_C(1) << GG_MAX_N)

/* The most gates of a circuit a part runs (gg1's generic circuits at 8n gates, D344). */
#define GG_CIRC_MAX 64

/* --- Counted checks ------------------------------------------------------------------------------ */

/* A part's checks and failures; a part prints both and fails if any check did. The first failures are printed. */
static uint64_t gg_checks, gg_failed;

#define GG_CHECK(cond, ...)                                                                            \
    do {                                                                                               \
        gg_checks++;                                                                                   \
        if (!(cond)) {                                                                                 \
            if (gg_failed < 20) {                                                                      \
                fprintf(stderr, "test_limdd_gen_opsgc: FAIL: ");                                       \
                fprintf(stderr, __VA_ARGS__);                                                          \
                fputc('\n', stderr);                                                                   \
            }                                                                                          \
            gg_failed++;                                                                               \
        }                                                                                              \
    } while (0)

static void
gg_count_reset(void)
{
    gg_checks = 0;
    gg_failed = 0;
}

/* --- Alarms (M4's design 7, convention (c); D156 (a)) ---------------------------------------------- */

/*
 * The most seconds a session with collections inside its operations may take: an edge a task fails to keep across a
 * collection can leave a later step reading freed cells for ever, and the alarm makes that a failure of the run rather
 * than of ctest's time limit. 900 s where the session has more workers than lace_get_pu_count() (each collection's
 * TOGETHER then waits at Lace's barrier for workers with no CPU), else 300 s. It bounds a hang and times nothing.
 */
#define GG_ALARM_S 300
#define GG_ALARM_OVER_S 900

static unsigned
gg_alarm_for(unsigned workers)
{
    return workers > lace_get_pu_count() ? GG_ALARM_OVER_S : GG_ALARM_S;
}

/* --- Forked children, for the rows that stop the run ------------------------------------------------- */

#ifdef TEST_ASAN
/*
 * A child that stops leaves what it holds; it leaves before LeakSanitizer's own exit handler can call that a leak.
 * So under ASan every exit() of a child reads as status 1, whatever status it named (as M2's module test and the ops
 * test have it): there the status tells an exit() from a return of the body (status 0) or a signal, and the message
 * half of a row is what names the stop. The builds without ASan see the real status.
 */
static void
child_leave(void)
{
    _exit(1);
}
#endif

static char child_said[8192];

/*
 * body(arg) in a forked child with its stderr captured: it must exit with status 1 and say text after it said after
 * (if after is not NULL). Off Lace only, as a fork copies one thread; a body that needs a session starts one of its
 * own in the child. The child's stderr is left in child_said, its wait status in *status.
 */
static bool
child_stops(void (*body)(const void *), const void *arg, const char *after, const char *text, const char *what, int *status)
{
    int fd[2];
    test_assert(pipe(fd) == 0);
    fflush(stdout);
    fflush(stderr);
    const pid_t pid = fork();
    test_assert(pid >= 0);
    if (pid == 0) {
        close(fd[0]);
        if (dup2(fd[1], 2) < 0) _exit(2);
#ifdef TEST_ASAN
        if (atexit(child_leave) != 0) _exit(2);
#endif
        body(arg);
        _exit(0);
    }
    close(fd[1]);
    size_t len = 0;
    for (;;) {
        const ssize_t r = read(fd[0], child_said + len, sizeof(child_said) - 1 - len);
        if (r <= 0) break;
        len += (size_t)r;
    }
    child_said[len] = '\0';
    close(fd[0]);
    int st = 0;
    test_assert(waitpid(pid, &st, 0) == pid);
    *status = st;
    const char *a = after == NULL ? child_said : strstr(child_said, after);
    const char *t = a == NULL ? NULL : strstr(a, text);
    const bool ok = WIFEXITED(st) && WEXITSTATUS(st) == 1 && t != NULL;
    GG_CHECK(ok, "%s: wanted exit status 1 saying \"%s\"%s%s%s; wait status %d (%s %d), it said: %s", what, text, after ? " after \"" : "",
             after ? after : "", after ? "\"" : "", st, WIFSIGNALED(st) ? "signal" : "exit", WIFSIGNALED(st) ? WTERMSIG(st) : WEXITSTATUS(st),
             child_said);
    return ok;
}

/* --- Groups and sessions ---------------------------------------------------------------------------- */

typedef struct {
    uint32_t k, q;
    bool x;
} gg_group_t;

#define GG_GX(k, q) { k, q, true }
#define GG_GD(k, q) { k, q, false }

/* Design 6.2's grid. */
static const gg_group_t gg_grid[] = {
    GG_GX(0, 2), GG_GX(0, 4), GG_GX(0, 8), GG_GD(1, 4), GG_GX(1, 4), GG_GX(1, 8), GG_GD(0, 1), GG_GX(0, 1), GG_GD(0, 2), GG_GX(2, 2),
};

#define GG_GRID (sizeof(gg_grid) / sizeof(gg_grid[0]))

static const char *
gg_backend_name(int backend)
{
    return backend == QISQ2_MAP ? "qisq2" : "complex";
}

/* The weights of a session as text: qisq2, complex, or complex with L2 normalisation. */
static const char *
gg_weights_name(int backend, bool l2)
{
    return backend == QISQ2_MAP ? "qisq2" : l2 ? "complex with L2" : "complex";
}

static void
gg_group_str(gg_group_t g, char *buf, size_t size)
{
    snprintf(buf, size, "(%u,%u%s)", g.k, g.q, g.x ? ",X" : "");
}

/*
 * A session of G(k, q[, X]) on n qubits: the backend (with L2 normalisation if l2, floats only), its workers, its four
 * tables of 2^logt buckets each (at least 2048 x workers, D92) and the weight table at the session header's default; fn
 * runs on a worker with ctx.
 */
static int
gg_session(uint32_t n, gg_group_t g, int backend, bool l2, unsigned workers, uint32_t logt, int (*fn)(const lgs_session_t *), void *ctx)
{
    lgs_session_t S = lgs_session_of(n, g.k, g.q, backend, fn);
    S.x = g.x;
    test_assert(!l2 || backend == COMP_HASHMAP);
    S.l2 = l2;
    S.workers = workers;
    S.ctx = ctx;
    S.node_t = S.body_t = S.lim_t = S.stab_t = (size_t)1 << logt;
    test_assert(S.node_t >= 2048 * (size_t)workers);
    S.seed = GG_SEED ^ ((uint64_t)g.k << 40 | (uint64_t)g.q << 8 | (uint64_t)g.x << 4 | (uint64_t)(backend == QISQ2_MAP));
    return lgs_session_run(&S);
}

/* --- The gates, through the public calls (design 2.8, 3.6), as the ops test's OP3 and OP4 apply them -------------- */

/* The gate id by which the dispatch names the phase (R_m)^j (Z, S, Sdag, T, Tdag, Rk(k) and Rk_dag(k) up to k = 16), or UINT32_MAX. */
static uint32_t
gg_phase_id(uint32_t m, uint32_t j)
{
    if (m == 2 && j == 1) return GATEID_Z;
    if (m == 4 && j == 1) return GATEID_S;
    if (m == 4 && j == 3) return GATEID_Sdag;
    if (m == 8 && j == 1) return GATEID_T;
    if (m == 8 && j == 7) return GATEID_Tdag;
    for (uint32_t k = 0; k <= 16; k++) {
        if (m != (UINT32_C(1) << k)) continue;
        if (j == 1) return GATEID_Rk((int)k);
        if (j == m - 1) return GATEID_Rk_dag((int)k);
    }
    return UINT32_MAX;
}

/*
 * The gate id of a one-qubit map of the catalogue: a gate of the table, or rx, ry and u by their constructors, which
 * write the dynamic gate's entries and clear the operation cache (design 5.3); read just before the call.
 */
static uint32_t
gg_cu_gateid(const lgo5_gate_t *g)
{
    switch (g->ufrom) {
    case LGO5_U_RX: return GATEID_Rx(g->angle[0]);
    case LGO5_U_RY: return GATEID_Ry(g->angle[0]);
    case LGO5_U_U3: return GATEID_U(g->angle[0], g->angle[1], g->angle[2]);
    case LGO5_U_ID: break;
    }
    return g->gateid;
}

/*
 * A gate of the catalogue on the placement qs of e (the controls first, the target last) by the public calls: a phase
 * by the gate id that names it (glimdd_gate, or glimdd_cgate with every qubit but the last a control), else by
 * glimdd_phase_gate; rz by its scalar w_2m^-j (glimdd_scale, the weight looked up just before by the phase code's rule)
 * and then its phase; crz by its two phases, (2m, -j) on the control and (m, j) on both, the first result on the refs
 * while the second runs; a one-qubit map by its id, with its controls; swap by glimdd_swap. e is kept by the caller.
 * *calls gets how many library calls the row makes (design 4.5's g).
 */
static LIMDD
gg_gate(const lgs_session_t *S, LIMDD e, const lgo5_gate_t *g, const uint32_t *qs, uint32_t *calls)
{
    const uint32_t n = S->n, nc = g->nq - 1, t = qs[g->nq - 1];
    *calls = 1;
    switch (g->kind) {
    case LGO5_PHASE: {
        const uint32_t id = gg_phase_id(g->m, g->j);
        if (id == UINT32_MAX) return glimdd_phase_gate(e, qs, g->nq, g->m, g->j);
        return nc == 0 ? glimdd_gate(e, id, t, n) : glimdd_cgate(e, id, qs, nc, t, n);
    }
    case LGO5_RZ: {
        const uint32_t m2 = 2 * g->m;
        EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO;
        glimdd_dcode_weights(glimdd_dcode_phase(m2, (m2 - g->j % m2) % m2), &w0, &w1);
        const LIMDD r = limdd_refs_push(glimdd_scale(e, w1));
        const LIMDD s = glimdd_phase_gate(r, qs, 1, g->m, g->j);
        limdd_refs_pop(1);
        *calls = 2;
        return s;
    }
    case LGO5_CRZ: {
        const uint32_t m2 = 2 * g->m, jc = (m2 - g->j % m2) % m2;
        const LIMDD r = limdd_refs_push(glimdd_phase_gate(e, qs, 1, m2, jc));
        const LIMDD s = glimdd_phase_gate(r, qs, 2, g->m, g->j);
        limdd_refs_pop(1);
        *calls = 2;
        return s;
    }
    case LGO5_CU: {
        const uint32_t id = gg_cu_gateid(g);
        return nc == 0 ? glimdd_gate(e, id, t, n) : glimdd_cgate(e, id, qs, nc, t, n);
    }
    case LGO5_SWAP:
        *calls = 3;
        return glimdd_swap(e, qs[0], qs[1], n);
    }
    test_assert(false);
    return e;
}

/* A placement as text, for a failure's message. */
static void
gg_placement_str(const uint32_t *qs, uint32_t nq, char *buf, size_t size)
{
    size_t len = (size_t)snprintf(buf, size, "(");
    for (uint32_t i = 0; i < nq && len < size; i++) len += (size_t)snprintf(buf + len, size - len, "%s%u", i ? "," : "", qs[i]);
    if (len < size) snprintf(buf + len, size - len, ")");
}

/* Design 4.5's tolerance after g library calls on n qubits: 1e-9 (g + 1) n times the larger of 1 and the reference's largest modulus. */
static double
gg_tau(uint64_t g, uint32_t n, const lgo_cx *v, uint64_t N)
{
    double inf = 1.0;
    for (uint64_t y = 0; y < N; y++) inf = fmax(inf, lgo_cabs(v[y]));
    return 1e-9 * (double)(g + 1) * (double)n * inf;
}

/* --- What a part records of a state, and compares across sessions ----------------------------------------- */

/* The 2^n amplitudes of e, read at level 0, as doubles in the library's order (bit j of an index is qubit j). On a worker. */
static void
gg_amps(LIMDD e, uint32_t n, lgo_cx *out)
{
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        for (uint32_t j = 0; j < n; j++) bits[j] = (y >> j) & 1;
        const complex_t c = weight_as_complex(limdd_eval(e, bits, n));
        out[y] = lgo_c((double)c.r, (double)c.i);
    }
}

/* The nodes an edge reaches, children first, each once (M4's convention (f): every walk returns a status). */
typedef struct {
    LIMDD_TARG *t;
    size_t n, cap, size;
    uint8_t *seen;
} gg_nodes_t;

static int
gg_nodes_init(gg_nodes_t *L)
{
    memset(L, 0, sizeof(*L));
    L->size = limdd_node_table_size();
    L->seen = (uint8_t *)calloc(L->size, 1);
    if (L->seen == NULL) {
        fprintf(stderr, "gg_nodes_init: out of memory\n");
        return 1;
    }
    return 0;
}

static void
gg_nodes_free(gg_nodes_t *L)
{
    free(L->t);
    free(L->seen);
    memset(L, 0, sizeof(*L));
}

/* Adds the nodes e reaches to L; 1 with a message if L cannot grow. */
static int
gg_walk(gg_nodes_t *L, LIMDD e)
{
    if (limdd_edge_is_zero(e)) return 0;
    const LIMDD_TARG t = limdd_target(e);
    if (t == LIMDD_TERMINAL || L->seen[t]) return 0;
    L->seen[t] = 1;
    if (gg_walk(L, limdd_node_low(t)) || gg_walk(L, limdd_node_high(t))) return 1;
    if (L->n == L->cap) {
        const size_t cap = L->cap == 0 ? 64 : 2 * L->cap;
        LIMDD_TARG *g = (LIMDD_TARG *)realloc(L->t, cap * sizeof(LIMDD_TARG));
        if (g == NULL) {
            fprintf(stderr, "gg_walk: out of memory at %zu nodes\n", L->n);
            return 1;
        }
        L->t = g;
        L->cap = cap;
    }
    L->t[L->n++] = t;
    return 0;
}

/*
 * The store key of the store h read at level: the level, R's reduced echelon basis and L's Howell profile (each row's
 * pivot column and the order q / gcd(pivot, q) of its pivot entry), hashed into one word. A conjugation by a LIM, which
 * is what another orientation of a node does to its store, keeps all three (M4's design 6). Without X, R is empty.
 */
static uint64_t
gg_store_key(uint64_t h, uint32_t level)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xdata_t S = glimdd_xdata_load(h, level);
    uint64_t k = lgs_hash(UINT64_C(0x4b455953), level);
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

static int
gg_u64_cmp(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return x < y ? -1 : x > y ? 1 : 0;
}

/* The store keys of the nodes e reaches (each node's store at its var), as a sorted multiset hashed into *out, their number into *count. */
static int
gg_state_keys(LIMDD e, uint64_t *out, uint64_t *count)
{
    *out = 0;
    *count = 0;
    gg_nodes_t L;
    if (gg_nodes_init(&L)) return 1;
    if (gg_walk(&L, e)) {
        gg_nodes_free(&L);
        return 1;
    }
    uint64_t *k = (uint64_t *)calloc(L.n + 1, sizeof(uint64_t));
    if (k == NULL) {
        fprintf(stderr, "gg_state_keys: out of memory for %zu keys\n", L.n);
        gg_nodes_free(&L);
        return 1;
    }
    for (size_t i = 0; i < L.n; i++) k[i] = gg_store_key(glimdd_node_stab(L.t[i]), limdd_node_var(L.t[i]));
    qsort(k, L.n, sizeof(uint64_t), gg_u64_cmp);
    uint64_t h = lgs_hash(UINT64_C(0x4d534554), L.n);
    for (size_t i = 0; i < L.n; i++) h = lgs_hash(h, k[i]);
    *out = h;
    *count = L.n;
    free(k);
    gg_nodes_free(&L);
    return 0;
}

/* What a part keeps of a state: its per-level counts, its store keys and its amplitudes. */
typedef struct {
    size_t st[GG_MAX_N], qu[GG_MAX_N];
    uint64_t key, nkeys;
    lgo_cx amp[GG_DIM];
} gg_rec_t;

/* The record of e on n <= GG_MAX_N qubits; 1 if its walk failed. On a worker, between operations. */
static int
gg_rec_make(LIMDD e, uint32_t n, gg_rec_t *r)
{
    test_assert(n <= GG_MAX_N);
    memset(r, 0, sizeof(*r));
    (void)limdd_quasi_counts(e, r->st, r->qu, n);
    if (gg_state_keys(e, &r->key, &r->nkeys)) return 1;
    gg_amps(e, n, r->amp);
    return 0;
}

/* What differs between two records' counts and store keys (NULL if nothing). */
static const char *
gg_rec_diff_shape(const gg_rec_t *a, const gg_rec_t *b, uint32_t n)
{
    for (uint32_t j = 0; j < n; j++)
        if (a->st[j] != b->st[j] || a->qu[j] != b->qu[j]) return "per-level counts";
    if (a->key != b->key || a->nkeys != b->nkeys) return "store keys";
    return NULL;
}

/* Two records' per-level counts as text, stored/quasi per level, for a failure's message. */
static void
gg_rec_counts_str(const gg_rec_t *a, const gg_rec_t *b, uint32_t n, char *buf, size_t size)
{
    size_t len = 0;
    for (int w = 0; w < 2; w++) {
        const gg_rec_t *r = w == 0 ? a : b;
        len += (size_t)snprintf(buf + len, len < size ? size - len : 0, "%s", w == 0 ? "[" : " against [");
        for (uint32_t j = 0; j < n; j++)
            len += (size_t)snprintf(buf + len, len < size ? size - len : 0, "%s%zu/%zu", j ? " " : "", r->st[j], r->qu[j]);
        len += (size_t)snprintf(buf + len, len < size ? size - len : 0, "]");
    }
}

/* The largest distance between a record's amplitudes and a dense vector. */
static double
gg_amp_dist(const lgo_cx *a, const lgo_cx *v, uint64_t N)
{
    double worst = 0;
    for (uint64_t y = 0; y < N; y++) worst = fmax(worst, lgo_cabs(lgo_csub(a[y], v[y])));
    return worst;
}

/* glimdd_from_amps's callback on a vector of the session's weights, in the library's order. */
static EVBDD_WGT
gg_amp_wgt(uint64_t y, void *ctx)
{
    return ((const EVBDD_WGT *)ctx)[y];
}

/*
 * Design 4.5's float oracle (ii) on a result e on n <= GG_MAX_N qubits with its record r: glimdd_from_amps of e's own
 * amplitudes (read by limdd_eval as weights of the session, and used at once: no collection between, asserted by the
 * caller) adds no node and has e's per-level counts. On exact weights the same holds and is cheaper to see, so it runs
 * on both. Returns whether it holds; *nodes gets the nodes the build added.
 */
static bool
gg_own_build_ok(LIMDD e, uint32_t n, const gg_rec_t *r, size_t *nodes)
{
    EVBDD_WGT w[GG_DIM];
    memset(w, 0, sizeof(w));
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        for (uint32_t j = 0; j < n; j++) bits[j] = (y >> j) & 1;
        w[y] = limdd_eval(e, bits, n);
    }
    const size_t before = limdd_node_table_count();
    const LIMDD b = glimdd_from_amps(gg_amp_wgt, w);
    *nodes = limdd_node_table_count() - before;
    size_t st[GG_MAX_N] = { 0 }, qu[GG_MAX_N] = { 0 };
    (void)limdd_quasi_counts(b, st, qu, n);
    bool same = *nodes == 0;
    for (uint32_t j = 0; j < n; j++) same = same && st[j] == r->st[j] && qu[j] == r->qu[j];
    return same;
}

/*
 * The checks of a result within its session, with no collection between it and them: design 4.5's float oracle (ii)
 * (the build of its own amplitudes adds no node and has its counts) and (iii) (skip normal form at level 0 leaves it as
 * it is); on exact weights both hold too and are as cheap, so they run on both backends.
 */
static void
gg_result_checks(LIMDD e, uint32_t n, const gg_rec_t *rec, const char *what)
{
    size_t added = 0;
    const uint64_t gb = limdd_lim_generation();
    const bool own = gg_own_build_ok(e, n, rec, &added);
    GG_CHECK(own, "%s: the build of the result's own amplitudes added %zu nodes or has other counts (design 4.5's (ii))", what, added);
    GG_CHECK(glimdd_edge_canonical(0, e) == e, "%s: skip normal form at level 0 moves the result (design 4.5's (iii))", what);
    GG_CHECK(limdd_lim_generation() == gb, "%s: a collection ran in the result's checks", what);
}

/*
 * A record b against the record a of the same state in another session, run or worker count (design 6.3): on exact
 * weights the per-level counts, the store keys and the amplitudes within tol are asserted. On floats the amplitudes
 * within tol (design 4.5's rule) are asserted, and the counts and store keys compared and a difference counted, not
 * asserted (D337: two canonical float diagrams of states that differ by rounding can differ in their counts, as design
 * 4.5 found against the dense build). Returns 1 for a counted float difference. what and ctx name the row.
 */
static int
gg_rec_compare(const gg_rec_t *a, const gg_rec_t *b, uint32_t n, bool exact, double tol, const char *against, const char *what, const char *ctx)
{
    const uint64_t N = UINT64_C(1) << n;
    const double d = gg_amp_dist(b->amp, a->amp, N);
    GG_CHECK(d <= tol, "%s, %s: an amplitude lies %.3g from %s's (tolerance %.3g)", what, ctx, d, against, tol);
    const char *diff = gg_rec_diff_shape(a, b, n);
    char cs[160];
    cs[0] = '\0';
    if (diff != NULL) gg_rec_counts_str(b, a, n, cs, sizeof(cs));
    /* One check a call whatever the outcome, so that the checks counted follow the rows only (D339). */
    GG_CHECK(!exact || diff == NULL, "%s, %s: %s unlike %s's (counts %s, amplitudes within %.3g)", what, ctx, diff == NULL ? "" : diff, against, cs, d);
    return !exact && diff != NULL ? 1 : 0;
}

/* --- The hook (design 5.4) ----------------------------------------------------------------------------- */

/*
 * The hook's word, written between operations only, and each write handed to every worker (handoff_all; D82 (c),
 * D271): set before a gate, cleared after it.
 */
static void
gg_hook_on(uint64_t every)
{
    glimdd_gates_gc_line.every = every;
    handoff_all();
}

static void
gg_hook_off(void)
{
    handoff_all();
    glimdd_gates_gc_line.every = 0;
    handoff_all();
}

/* The hook's calls summed over the workers' blocks (each block's gc_hook, which glimdd_gstats_read leaves out). */
static _Atomic(uint64_t) gg_hook_sum;

VOID_TASK_1(gg_hook_read_task, int, unused)
{
    (void)unused;
    const glimdd_gblock_t *b = glimdd_gtls_block;
    if (b != NULL) atomic_fetch_add(&gg_hook_sum, b->gc_hook);
}

/* Read in a TOGETHER task between operations, as M3's t0counters reads its block's gc_hook. */
static uint64_t
gg_hook_calls(void)
{
    atomic_store(&gg_hook_sum, 0);
    handoff_all();
    TOGETHER(gg_hook_read_task, 0);
    handoff_all();
    return atomic_load(&gg_hook_sum);
}

/* --- Circuits ------------------------------------------------------------------------------------------- */

/* What a circuit holds that the collection parts need to meet (D314): a swap, and controlled maps with a control below and above. */
typedef struct {
    uint32_t swaps, below, above;
} gg_reach_t;

static gg_reach_t
gg_circuit_reach(const lgo5_cstep_t *steps, uint32_t len)
{
    gg_reach_t r = { 0, 0, 0 };
    for (uint32_t i = 0; i < len; i++) {
        const lgo5_gate_t *g = &steps[i].g;
        if (g->kind == LGO5_SWAP) r.swaps++;
        if (g->kind != LGO5_CU || g->nq < 2) continue;
        const uint32_t t = steps[i].qs[g->nq - 1];
        bool below = false;
        for (uint32_t k = 0; k + 1 < g->nq; k++) below = below || steps[i].qs[k] > t;
        if (below) r.below++;
        else r.above++;
    }
    return r;
}

/*
 * Whether a gate leaves the gate table as it is: every gate but the rotations whose constructors (GATEID_Rx, GATEID_Ry,
 * GATEID_U) write the dynamic gate's entries and clear the operation cache (design 5.3), which no worker may do while
 * another is inside an operation.
 */
static bool
gg_gate_fixed(const lgo5_gate_t *g)
{
    return g->kind != LGO5_CU || g->ufrom == LGO5_U_ID;
}

/*
 * A circuit of OP4's kind (lgo5_circuit: the Clifford+T set, or with generic design 6.1's generic set) on n qubits, len
 * gates long (len <= GG_CIRC_MAX), from the first seed in a sequence that starts at base whose circuit holds a swap and
 * controlled maps with a control below their target and with every control above it; *seed gets that seed. A circuit of
 * 4n gates is lgo5_circuit's of that seed; a longer one goes on with lgo5_circuit's circuits of seeds derived from it
 * (D344). With fixed, the gates that write the dynamic gate's entries are left out (gg_gate_fixed). Returns len.
 */
static uint32_t
gg_circuit(bool generic, bool fixed, uint32_t n, uint64_t base, uint32_t len, lgo5_cstep_t *steps, uint64_t *seed)
{
    test_assert(len <= GG_CIRC_MAX);
    lgo5_cstep_t draw[LGO5_CIRC_MAX];
    for (uint64_t t = 0; t < 1000; t++) {
        const uint64_t s = lgs_mix(base + t);
        uint32_t got = 0;
        for (uint64_t k = 0; got < len && k < 64; k++) {
            const uint32_t l = lgo5_circuit(generic, n, k == 0 ? s : lgs_mix(s ^ k), draw);
            for (uint32_t i = 0; i < l && got < len; i++)
                if (!fixed || gg_gate_fixed(&draw[i].g)) steps[got++] = draw[i];
        }
        if (got < len) continue;
        const gg_reach_t r = gg_circuit_reach(steps, len);
        if (r.swaps > 0 && r.below > 0 && r.above > 0) {
            *seed = s;
            return len;
        }
    }
    test_assert(false);
    return 0;
}

/* ======================================================================================================
 * GG1 (step V9; design 6.1, 5.2, 5.4, R1; D314, D344, D345, D350, D353): collections inside operations. Asserts lem:recurse (the
 * dense comparison after every recursive gate), cor:recurse-canon (i) and (ii) (design 4.5's (ii) and (iii) on every
 * result, controls below the target among the gates) and, on its member gates, cor:gate-root, by design 6.1's rule (D350).
 *   In every group of design 6.2's grid four circuits of OP4's kind (gg1_arms, D344): on n = 3 qubits 12 gates of the
 *   Clifford+T set on qisq2 and on n = 5 qubits 40 gates of the generic set on complex weights (design 6.1's two, the second
 *   at 8n gates), on n = 5 qubits 20 gates of the Clifford+T set on qisq2, and on n = 4 qubits 32 gates of the generic set
 *   on complex weights with L2 normalisation; each circuit drawn from the first seed whose circuit holds a swap and
 *   controlled maps with a control below and above their target (gg_circuit), so that design 2.5's path and the swaps run
 *   under the hook (D314). Each from |0^n> by glimdd_basis_state, every gate through the public calls (gg_gate), the state
 *   on the refs. A session on 1 worker with no collection records after every gate the result's per-level counts, store
 *   keys and amplitudes (gg_rec_t); then sessions at 1 and at 2 workers, with glimdd_gates_gc_line.every = 1, 3 and 7 set
 *   before each gate and cleared after it, so that the hook collects at every every-th task entry of a worker inside the
 *   gate: after every gate the result against the session without collections (gg_rec_compare: on qisq2 the same counts
 *   and store keys and the amplitudes within 1e-12; on floats the amplitudes within design 4.5's tolerance, the counts and
 *   store keys compared and counted, D337), and its amplitudes against the dense reference the same gates were applied to
 *   (doubles); design 4.5's (ii) and (iii) on it within its session; the refs stacks' depths unchanged by the gate. The
 *   generic circuits at 8n gates are what meets a sum's quotient (design 3.1's PL3) left off the refs: a collection inside
 *   the sum frees it, and a later label made in its bucket meets the stale cache entry (D349). At 8 workers, a circuit of
 *   16 gates on n = 4 in (0,2,X) (the Clifford+T set, qisq2) and one in (1,4) (the generic set, complex), every = 7, the
 *   hook left off for the rest of the circuit once the session has made 40 collections (design 6.10). Every hook session
 *   makes at least one collection (asserted); each at every = 1 reaches the swap, design 2.5's path and the controlled
 *   recursion (their counters nonzero, asserted), and over each backend and worker count plus ran a sum and a label was
 *   hoisted under the hook (asserted). The collections are the change of limdd_lim_generation() across each gate (design
 *   6.1: it moves once per collection); the hook's calls are the workers' gc_hook counts, read in a TOGETHER task between
 *   gates; both follow the interleaving and are printed after "counts info:". Every hook session arms an alarm
 *   (gg_alarm_for).
 *   Then circuits at once on 8 workers (D345, D353): those two 8-worker kinds, four circuits of 8 gates each (the generic
 *   set without the rotations that write the dynamic gate's entries, gg_gate_fixed), on four of the 8 workers: gate i of
 *   every circuit in one TOGETHER task whose eight leaves wait for each other before the gates and after them (gg1t_leaf;
 *   a waiting leaf joins every collection and sleeps between looks, so that it holds none up and steals nothing), so that
 *   every collection a hook opens inside one worker's gate finds the other circuits' workers inside theirs; the word set
 *   before the task and cleared after it, so that it is written with no operation in flight (D271), every = 11, and left
 *   off after the round in which the session reached 4 collections (an 8-worker collection under four circuits at work
 *   costs about 10 s on the 2-CPU replica, D353); the same checks after every round, each circuit against its own session
 *   without collections. Asserted: the eight leaves began together in every round, collections in the session, a round in
 *   which a collection moved the generation inside the gates of two or more circuits, and hook calls on two or more
 *   workers; how many is printed after "counts info:".
 * ====================================================================================================== */

#define GG1_EVERY 3
static const uint64_t gg1_every[GG1_EVERY] = { 1, 3, 7 };
#define GG1_CAP8 40

/* GG1's circuits at 1 and 2 workers in each group (D344): the weights, L2, the gate set, the qubits and the gates. */
typedef struct {
    int backend;
    bool l2, generic;
    uint32_t n, len;
} gg1_arm_t;

static const gg1_arm_t gg1_arms[] = {
    { QISQ2_MAP, false, false, 3, 12 },
    { COMP_HASHMAP, false, true, 5, 40 },
    { QISQ2_MAP, false, false, 5, 20 },
    { COMP_HASHMAP, true, true, 4, 32 },
};

#define GG1_ARMS (sizeof(gg1_arms) / sizeof(gg1_arms[0]))

typedef struct {
    gg_group_t g;
    int backend;
    bool l2, generic;
    uint32_t n, len;
    uint64_t seed;
    lgo5_cstep_t steps[GG_CIRC_MAX];
    gg_rec_t ref[GG_CIRC_MAX];
    /* the session's mode */
    bool reference;
    uint64_t every, cap;
    /* what a session made */
    uint64_t collections, hooks, gates_in, capped_at, keys, float_shape;
    glimdd_gstats_t st;
    unsigned alarm_s;
} gg1_run_t;

static int
gg1_session(const lgs_session_t *S)
{
    gg1_run_t *R = (gg1_run_t *)S->ctx;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    char gs[24];
    gg_group_str(R->g, gs, sizeof(gs));
    lgo_cx v[GG_DIM];
    memset(v, 0, sizeof(v));
    v[0] = lgo_c(1, 0);
    bool zeros[64 * LIMDD_PAULI_WORDS] = { 0 };
    LIMDD e = glimdd_basis_state(zeros);
    limdd_refs_pushptr(&e);
    R->collections = R->hooks = R->gates_in = R->keys = R->float_shape = 0;
    R->capped_at = UINT64_MAX;
    const uint64_t gen0 = limdd_lim_generation();
    R->alarm_s = R->reference ? 0 : gg_alarm_for(S->workers);
    if (!R->reference) alarm(R->alarm_s);
    uint64_t calls = 0, hooks_before = gg_hook_calls();
    bool hook = !R->reference;
    for (uint32_t i = 0; i < R->len; i++) {
        const lgo5_gate_t *g = &R->steps[i].g;
        char at[24], what[192];
        gg_placement_str(R->steps[i].qs, g->nq, at, sizeof(at));
        snprintf(what, sizeof(what), "gg1 %s %s n=%u %u worker(s) %s: gate %u, %s on %s", gs, gg_weights_name(S->backend, S->l2), n, S->workers,
                 R->reference ? "without collections" : "with the hook", i, g->name, at);
        size_t d0[3], d1[3];
        limdd_refs_depths(d0);
        const uint64_t g0 = limdd_lim_generation();
        if (hook) gg_hook_on(R->every);
        uint32_t c = 0;
        const LIMDD r = gg_gate(S, e, g, R->steps[i].qs, &c);
        if (hook) gg_hook_off();
        limdd_refs_depths(d1);
        GG_CHECK(d0[0] == d1[0] && d0[1] == d1[1] && d0[2] == d1[2], "%s: the refs stacks' depths moved", what);
        const uint64_t moved = limdd_lim_generation() - g0;
        e = r;
        calls += c;
        R->collections += moved;
        R->gates_in += moved > 0;
        const uint64_t h = gg_hook_calls();
        R->hooks += h - hooks_before;
        hooks_before = h;
        test_assert(lgo5_apply_cx(g, R->steps[i].qs, n, v));
        gg_rec_t rec;
        GG_CHECK(gg_rec_make(e, n, &rec) == 0, "%s: a walk of the result failed", what);
        R->keys += rec.nkeys;
        gg_result_checks(e, n, &rec, what);
        const double tau = exact ? 1e-12 : gg_tau(calls, n, v, N);
        const double dist = gg_amp_dist(rec.amp, v, N);
        GG_CHECK(dist <= tau, "%s: an amplitude lies %.3g from the dense reference (tolerance %.3g)", what, dist, tau);
        if (R->reference) {
            R->ref[i] = rec;
        } else {
            char ctx[96];
            snprintf(ctx, sizeof(ctx), "every %" PRIu64 ", %" PRIu64 " collections in the gate", R->every, moved);
            R->float_shape += gg_rec_compare(&R->ref[i], &rec, n, exact, tau, "the session without collections", what, ctx);
        }
        if (hook && R->cap != 0 && R->collections >= R->cap) {
            hook = false;
            R->capped_at = i;
        }
    }
    if (!R->reference) alarm(0);
    if (R->reference)
        GG_CHECK(limdd_lim_generation() == gen0, "gg1 %s %s n=%u: the session without collections made one", gs, gg_weights_name(S->backend, S->l2), n);
    else
        GG_CHECK(R->collections > 0, "gg1 %s %s n=%u %u worker(s), every %" PRIu64 ": no collection inside any gate", gs, gg_weights_name(S->backend, S->l2), n,
                 S->workers, R->every);
    glimdd_gstats_read(&R->st);
    limdd_refs_popptr(1);
    return 0;
}

/* The plus misses and the hoists of the hook sessions, by backend (complex, qisq2) and worker count (1, 2, 8): both must run under the hook. */
static uint64_t gg1_plus_misses[2][3], gg1_hoists[2][3];

/* A circuit's session without collections (1 worker): its records in R. */
static int
gg1_reference(gg1_run_t *R)
{
    R->reference = true;
    R->every = 0;
    R->cap = 0;
    return gg_session(R->n, R->g, R->backend, R->l2, 1, 16, gg1_session, R);
}

/* One circuit: its session without collections, then each (workers, every) of its own; the results in R, a line printed. */
static int
gg1_circuit(gg1_run_t *R, const unsigned *workers, uint32_t nworkers, const uint64_t *every, uint32_t nevery, uint64_t cap, uint32_t logt)
{
    char gs[24];
    gg_group_str(R->g, gs, sizeof(gs));
    if (gg1_reference(R)) return 1;
    const uint64_t keys0 = R->keys;
    char info[512];
    size_t len = 0;
    info[0] = '\0';
    uint32_t sessions = 0;
    uint64_t shape = 0;
    for (uint32_t w = 0; w < nworkers; w++) {
        for (uint32_t k = 0; k < nevery; k++) {
            R->reference = false;
            R->every = every[k];
            R->cap = cap;
            if (gg_session(R->n, R->g, R->backend, R->l2, workers[w], logt, gg1_session, R)) return 1;
            sessions++;
            shape += R->float_shape;
            if (every[k] == 1)
                GG_CHECK(R->st.swap > 0 && R->st.below > 0 && R->st.cgate_miss > 0,
                         "gg1 %s %s n=%u %u worker(s), every 1: the swap, design 2.5's path or the controlled recursion not reached under the hook"
                         " (swap %" PRIu64 ", below %" PRIu64 ", cgate_miss %" PRIu64 ")",
                         gs, gg_weights_name(R->backend, R->l2), R->n, workers[w], R->st.swap, R->st.below, R->st.cgate_miss);
            gg1_plus_misses[R->backend == QISQ2_MAP][workers[w] == 1 ? 0 : workers[w] == 2 ? 1 : 2] += R->st.plus_miss;
            gg1_hoists[R->backend == QISQ2_MAP][workers[w] == 1 ? 0 : workers[w] == 2 ? 1 : 2] += R->st.hoist;
            len += (size_t)snprintf(info + len, len < sizeof(info) ? sizeof(info) - len : 0,
                                    "%s%uw every %" PRIu64 " %" PRIu64 " collections in %" PRIu64 " gates and %" PRIu64 " hook calls%s", len ? ", " : "",
                                    workers[w], every[k], R->collections, R->gates_in, R->hooks, R->capped_at != UINT64_MAX ? " (capped)" : "");
        }
    }
    printf("gg1 %s %s n=%u, %s circuit of %u gates (seed 0x%016" PRIx64 "): %u sessions with the hook at %u worker count(s), each gate's result"
           " against the session without collections by the per-level counts, the %" PRIu64 " store keys of the nodes reached and the amplitudes, and"
           " against the dense reference; counts info: %s; float info: %" PRIu64 " results with other counts or store keys than without collections;"
           " %" PRIu64 " checks, %" PRIu64 " failed\n",
           gs, gg_weights_name(R->backend, R->l2), R->n, R->generic ? "generic" : "Clifford+T", R->len, R->seed, sessions, nworkers, keys0, info, shape,
           gg_checks, gg_failed);
    return 0;
}

/* --- GG1's circuits at once on 8 workers (D345, D353) --------------------------------------------------------- */

#define GG1T_W 8        /* the session's workers, every one a leaf of each round's TOGETHER task */
#define GG1T_C 4        /* the leaves that run a circuit; the other leaves wait for them (D353) */
#define GG1T_N 4
#define GG1T_LEN 8      /* the circuits' gates, and so the rounds */
#define GG1T_EVERY 11
#define GG1T_CAP 4      /* the hook left off after the round in which the session reached this many collections */

/* A leaf's circuit: its state, protected for the session; what the leaf saw of its gate. On a line of its own. */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    LIMDD e;
    uint32_t calls, worker;
    uint64_t gen_in, gen_out;
    bool depths_ok;
} gg1t_slot_t;

static gg1t_slot_t gg1t_slot[GG1T_C];

/* What the leaves of a round read: written by the part between rounds and handed to them by gg1t_go. */
static struct {
    const lgs_session_t *S;
    const gg1_run_t *c;
    uint32_t i;
} gg1t_round;

/* The leaves of a round that have begun, and the circuits that are done, on a line of their own. */
static struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    _Atomic(uint32_t) started, done;
} gg1t_count;

static lgs_mark_t gg1t_go, gg1t_done[GG1T_W];

/*
 * Until the counter reaches want: a leaf that waits joins every collection another leaf opens (its frame) and sleeps between
 * looks, so that it neither holds up a collection nor steals from the leaves at work (D353).
 */
#define GG_LEAF_WAIT(counter, want)                                                                \
    do {                                                                                           \
        while (atomic_load(&(counter)) < (want)) {                                                 \
            YIELD_NEWFRAME();                                                                      \
            usleep(50);                                                                            \
        }                                                                                          \
    } while (0)

/* One leaf: once every leaf has begun, gate i of the circuit of this worker on its state, if it has one; then the wait for the others. */
VOID_TASK_1(gg1t_leaf, int, unused)
{
    (void)unused;
    lgs_mark_take(&gg1t_go);
    const uint32_t me = (uint32_t)LACE_WORKER_ID; /* below GG1T_W: the session asserts lace_workers() == GG1T_W */
    atomic_fetch_add(&gg1t_count.started, 1);
    while (atomic_load(&gg1t_count.started) < GG1T_W) sched_yield();
    if (me < GG1T_C) {
        gg1t_slot_t *sl = &gg1t_slot[me];
        const lgo5_cstep_t *st = &gg1t_round.c[me].steps[gg1t_round.i];
        size_t d0[3], d1[3];
        limdd_refs_depths(d0);
        sl->gen_in = limdd_lim_generation();
        uint32_t c = 0;
        sl->e = gg_gate(gg1t_round.S, sl->e, &st->g, st->qs, &c);
        sl->gen_out = limdd_lim_generation();
        limdd_refs_depths(d1);
        sl->depths_ok = d0[0] == d1[0] && d0[1] == d1[1] && d0[2] == d1[2];
        sl->calls += c;
        sl->worker = me;
        atomic_fetch_add(&gg1t_count.done, 1);
    }
    GG_LEAF_WAIT(gg1t_count.done, GG1T_C);
    lgs_mark_give(&gg1t_done[me]);
}

/* Each worker's hook calls in its block, read in a TOGETHER task between operations. */
static _Atomic(uint64_t) gg_hook_of[GG1T_W];

VOID_TASK_1(gg_hook_of_task, int, unused)
{
    (void)unused;
    const uint32_t me = (uint32_t)LACE_WORKER_ID;
    const glimdd_gblock_t *b = glimdd_gtls_block;
    if (me < GG1T_W) atomic_store(&gg_hook_of[me], b != NULL ? b->gc_hook : 0);
}

/* How many workers have made a hook call in the session. */
static uint32_t
gg_hook_workers(void)
{
    for (uint32_t w = 0; w < GG1T_W; w++) atomic_store(&gg_hook_of[w], 0);
    handoff_all();
    TOGETHER(gg_hook_of_task, 0);
    handoff_all();
    uint32_t k = 0;
    for (uint32_t w = 0; w < GG1T_W; w++) k += atomic_load(&gg_hook_of[w]) != 0;
    return k;
}

typedef struct {
    gg1_run_t *c;          /* the circuits, with their records of the sessions without collections */
    uint64_t collections, capped_at, shared, float_shape, leaves_started;
    uint32_t hook_workers;
} gg1t_run_t;

static int
gg1t_session(const lgs_session_t *S)
{
    gg1t_run_t *T = (gg1t_run_t *)S->ctx;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    test_assert(lace_workers() == GG1T_W && n <= GG_MAX_N);
    char gs[24];
    gg_group_str(T->c[0].g, gs, sizeof(gs));
    static lgo_cx v[GG1T_C][GG_DIM];
    memset(v, 0, sizeof(v));
    bool zeros[64 * LIMDD_PAULI_WORDS] = { 0 };
    for (uint32_t w = 0; w < GG1T_C; w++) {
        v[w][0] = lgo_c(1, 0);
        gg1t_slot[w].e = glimdd_basis_state(zeros);
        gg1t_slot[w].calls = 0;
        limdd_protect(&gg1t_slot[w].e);
    }
    for (uint32_t w = 0; w < GG1T_C; w++) gg1t_slot[w].worker = UINT32_MAX;
    T->collections = T->shared = T->float_shape = T->leaves_started = 0;
    T->capped_at = UINT64_MAX;
    alarm(gg_alarm_for(S->workers));
    bool hook = true;
    const uint32_t len = T->c[0].len;
    for (uint32_t i = 0; i < len; i++) {
        const uint64_t g0 = limdd_lim_generation();
        if (hook) gg_hook_on(GG1T_EVERY);
        gg1t_round.S = S;
        gg1t_round.c = T->c;
        gg1t_round.i = i;
        atomic_store(&gg1t_count.started, 0);
        atomic_store(&gg1t_count.done, 0);
        lgs_mark_give(&gg1t_go);
        TOGETHER(gg1t_leaf, 0);
        for (uint32_t w = 0; w < GG1T_W; w++) lgs_mark_take(&gg1t_done[w]);
        if (hook) gg_hook_off();
        const uint64_t moved = limdd_lim_generation() - g0;
        T->collections += moved;
        T->leaves_started += atomic_load(&gg1t_count.started) == GG1T_W;
        uint32_t inside = 0;
        for (uint32_t w = 0; w < GG1T_C; w++) inside += gg1t_slot[w].gen_out != gg1t_slot[w].gen_in;
        T->shared += inside >= 2;
        for (uint32_t w = 0; w < GG1T_C; w++) {
            const gg1_run_t *R = &T->c[w];
            const lgo5_gate_t *g = &R->steps[i].g;
            char at[24], what[200];
            gg_placement_str(R->steps[i].qs, g->nq, at, sizeof(at));
            snprintf(what, sizeof(what), "gg1 %s %s n=%u circuits at once on 8 workers, circuit %u: gate %u, %s on %s", gs, gg_weights_name(S->backend, S->l2),
                     n, w, i, g->name, at);
            GG_CHECK(gg1t_slot[w].worker == w && gg1t_slot[w].depths_ok, "%s: the refs stacks' depths moved, or the leaf did not run", what);
            test_assert(lgo5_apply_cx(g, R->steps[i].qs, n, v[w]));
            gg_rec_t rec;
            GG_CHECK(gg_rec_make(gg1t_slot[w].e, n, &rec) == 0, "%s: a walk of the result failed", what);
            gg_result_checks(gg1t_slot[w].e, n, &rec, what);
            const double tau = exact ? 1e-12 : gg_tau(gg1t_slot[w].calls, n, v[w], N);
            const double dist = gg_amp_dist(rec.amp, v[w], N);
            GG_CHECK(dist <= tau, "%s: an amplitude lies %.3g from the dense reference (tolerance %.3g)", what, dist, tau);
            char ctx[96];
            snprintf(ctx, sizeof(ctx), "every %u, %" PRIu64 " collections in the round", GG1T_EVERY, moved);
            T->float_shape += gg_rec_compare(&R->ref[i], &rec, n, exact, tau, "its session without collections", what, ctx);
            gg1t_slot[w].worker = UINT32_MAX;
        }
        if (hook && T->collections >= GG1T_CAP) {
            hook = false;
            T->capped_at = i;
        }
    }
    alarm(0);
    T->hook_workers = gg_hook_workers();
    GG_CHECK(T->leaves_started == len, "gg1 %s %s circuits at once on 8 workers: in %" PRIu64 " of %u rounds the eight leaves began together", gs,
             gg_weights_name(S->backend, S->l2), T->leaves_started, len);
    GG_CHECK(T->collections > 0 && T->shared > 0 && T->hook_workers >= 2,
             "gg1 %s %s circuits at once on 8 workers: %" PRIu64 " collections, %" PRIu64 " rounds with a collection inside two or more leaves' gates, hook"
             " calls on %u workers",
             gs, gg_weights_name(S->backend, S->l2), T->collections, T->shared, T->hook_workers);
    glimdd_gstats_t st;
    glimdd_gstats_read(&st);
    gg1_plus_misses[S->backend == QISQ2_MAP][2] += st.plus_miss;
    gg1_hoists[S->backend == QISQ2_MAP][2] += st.hoist;
    for (uint32_t w = 0; w < GG1T_C; w++) limdd_unprotect(&gg1t_slot[w].e);
    return 0;
}

/* GG1's circuits at once in group g on backend: GG1T_C circuits, their sessions without collections, then the 8-worker session. */
static int
gg1_together(gg_group_t g, int backend, bool generic, uint32_t c)
{
    gg1_run_t *C = (gg1_run_t *)calloc(GG1T_C, sizeof(gg1_run_t));
    test_assert(C != NULL);
    for (uint32_t w = 0; w < GG1T_C; w++) {
        gg1_run_t *R = &C[w];
        R->g = g;
        R->backend = backend;
        R->generic = generic;
        R->n = GG1T_N;
        const uint64_t base = GG_SEED ^ ((uint64_t)g.k << 48 | (uint64_t)g.q << 24 | (uint64_t)g.x << 20 | (uint64_t)c << 16 | (uint64_t)w << 12 | 0x673);
        R->len = gg_circuit(generic, true, GG1T_N, base, GG1T_LEN, R->steps, &R->seed);
        if (gg1_reference(R)) return 1;
    }
    gg1t_run_t T;
    memset(&T, 0, sizeof(T));
    T.c = C;
    if (gg_session(GG1T_N, g, backend, false, GG1T_W, 15, gg1t_session, &T)) return 1;
    char gs[24];
    gg_group_str(g, gs, sizeof(gs));
    printf("gg1 %s %s n=%u, circuits at once on 8 workers: %u %s circuits of %u gates, gate i of each in one TOGETHER task whose eight leaves begin"
           " together, %u of them running a circuit and the others waiting for them; every = %u (the hook collects at every every-th task entry of"
           " a worker) until the session has made %u collections; each result against its circuit's session without collections and the dense"
           " reference; counts info: %" PRIu64 " collections, the hook off after round %" PRIu64 ", %" PRIu64
           " rounds with a collection inside two or more leaves' gates, hook calls on %u workers; float info: %" PRIu64
           " results with other counts or store keys; %" PRIu64 " checks, %" PRIu64 " failed\n",
           gs, gg_backend_name(backend), GG1T_N, GG1T_C, generic ? "generic" : "Clifford+T", C[0].len, GG1T_C, GG1T_EVERY, GG1T_CAP, T.collections,
           T.capped_at == UINT64_MAX ? (uint64_t)C[0].len : T.capped_at, T.shared, T.hook_workers, T.float_shape, gg_checks, gg_failed);
    free(C);
    return 0;
}
static int
gg1(void)
{
    gg_count_reset();
    memset(gg1_plus_misses, 0, sizeof(gg1_plus_misses));
    memset(gg1_hoists, 0, sizeof(gg1_hoists));
    static const unsigned w12[2] = { 1, 2 };
    gg1_run_t *R = (gg1_run_t *)calloc(1, sizeof(gg1_run_t));
    test_assert(R != NULL);
    uint32_t circuits = 0;
    for (size_t i = 0; i < GG_GRID; i++) {
        for (uint32_t c = 0; c < GG1_ARMS; c++) {
            const gg1_arm_t *a = &gg1_arms[c];
            memset(R, 0, sizeof(*R));
            R->g = gg_grid[i];
            R->generic = a->generic;
            R->n = a->n;
            R->backend = a->backend;
            R->l2 = a->l2;
            const uint64_t base = GG_SEED ^ ((uint64_t)R->g.k << 48 | (uint64_t)R->g.q << 24 | (uint64_t)R->g.x << 20 | (uint64_t)c << 16 | 0x6731);
            R->len = gg_circuit(R->generic, false, R->n, base, a->len, R->steps, &R->seed);
            if (gg1_circuit(R, w12, 2, gg1_every, GG1_EVERY, 0, 14)) return 1;
            circuits++;
        }
    }
    /* At 8 workers (design 6.1, 6.10): one circuit at n = 4 of 16 gates in (0,2,X) and one in (1,4), every = 7, capped at 40 collections. */
    static const unsigned w8[1] = { 8 };
    static const uint64_t e7[1] = { 7 };
    static const gg_group_t g8[2] = { GG_GX(0, 2), GG_GD(1, 4) };
    for (int c = 0; c < 2; c++) {
        memset(R, 0, sizeof(*R));
        R->g = g8[c];
        R->generic = c == 1;
        R->n = 4;
        R->backend = c == 0 ? QISQ2_MAP : COMP_HASHMAP;
        const uint64_t base = GG_SEED ^ ((uint64_t)R->g.k << 48 | (uint64_t)R->g.q << 24 | (uint64_t)R->g.x << 20 | (uint64_t)c << 16 | 0x6738);
        R->len = gg_circuit(R->generic, false, R->n, base, 4 * R->n, R->steps, &R->seed);
        if (gg1_circuit(R, w8, 1, e7, 1, GG1_CAP8, 14)) return 1;
        circuits++;
    }
    free(R);
    /* And the same two kinds, circuits at once on 8 workers (D345, D353). */
    for (int c = 0; c < 2; c++) {
        if (gg1_together(g8[c], c == 0 ? QISQ2_MAP : COMP_HASHMAP, c == 1, (uint32_t)c)) return 1;
        circuits += GG1T_C;
    }
    for (int b = 0; b < 2; b++)
        for (int w = 0; w < 3; w++)
            GG_CHECK(gg1_plus_misses[b][w] > 0 && gg1_hoists[b][w] > 0, "gg1: %s, %s worker(s): plus never ran a sum, or no label was hoisted, under the hook",
                     b ? "qisq2" : "complex", w == 0 ? "1" : w == 1 ? "2" : "8");
    printf("gg1: %u circuits, each with collections inside its gates and compared gate by gate with a run without them; lace_get_pu_count() gives %u, so"
           " the 8-worker sessions arm an alarm of %u s and the others one of %u s; %" PRIu64 " checks, %" PRIu64 " failed\n",
           circuits, lace_get_pu_count(), gg_alarm_for(8), gg_alarm_for(2), gg_checks, gg_failed);
    return gg_failed != 0;
}

/* ======================================================================================================
 * GG2 (step V9; design 6.1, 5.2; D350): the protected states after the collections. Asserts lem:recurse (the dense
 * comparison after every recursive gate) by design 6.1's rule (D350).
 *   In (0,2,X) on qisq2 (a Clifford+T circuit) and in (1,4) on complex weights (a generic one), each circuit of 16 gates
 *   on n = 4 drawn as GG1's, at 1 and at 2 workers, with the hook at every task entry and at every second one: a witness
 *   state (the corpus's first Clifford+T state, design 6.2) built at the session's start and held by limdd_protect, and
 *   each gate's input on the refs while the gate runs. After every gate (D342: a collection inside a gate is seen when
 *   it returns), the input's and the witness's amplitudes those recorded before it (as doubles, within 1e-12 of them),
 *   the refs stacks' depths those before the gate, and the result's amplitudes against the dense reference. Every
 *   session collects inside some gate (asserted); how many gates collected, and the collections, is printed after
 *   "counts info:".
 * ====================================================================================================== */

typedef struct {
    gg_group_t g;
    int backend;
    bool generic;
    uint32_t len;
    uint64_t seed, every;
    lgo5_cstep_t steps[LGO5_CIRC_MAX];
    uint64_t collections, gates_in, checked;
} gg2_run_t;

/*
 * State s of design 6.2's corpus on n <= GG_MAX_N qubits as weights of the session (exact on qisq2), built by BD1, its
 * doubles into v. On a worker, between operations.
 */
static LIMDD
gg_corpus_state(lgo5_state_t s, uint32_t n, uint32_t q, uint64_t seed, lgo_cx *v, bool *ok)
{
    EVBDD_WGT w[GG_DIM];
    memset(w, 0, sizeof(w));
    lgo5_state_cx(s, n, q, seed, v);
    *ok = lgo5_state_wgt(s, n, q, seed, w);
    if (!*ok) return limdd_zero_edge();
    /* The vector holds weight indices of the session, used at once: no collection may run before the build has read them (R5). */
    const uint64_t gen = limdd_lim_generation();
    const LIMDD e = glimdd_from_amps(gg_amp_wgt, w);
    test_assert(limdd_lim_generation() == gen);
    return e;
}

static int
gg2_session(const lgs_session_t *S)
{
    gg2_run_t *R = (gg2_run_t *)S->ctx;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    char gs[24];
    gg_group_str(R->g, gs, sizeof(gs));
    lgo_cx wv[GG_DIM], wv0[GG_DIM], v[GG_DIM], ev[GG_DIM], now[GG_DIM];
    memset(wv, 0, sizeof(wv));
    memset(v, 0, sizeof(v));
    bool ok = false;
    LIMDD W = gg_corpus_state(LGO5_ST_CLIFT1, n, S->q, lgs_mix(R->seed ^ 0x77), wv0, &ok);
    test_assert(ok);
    limdd_protect(&W);
    gg_amps(W, n, wv);
    GG_CHECK(gg_amp_dist(wv, wv0, N) <= 1e-9, "gg2 %s %s: the witness's amplitudes are not its source's", gs, gg_backend_name(S->backend));
    v[0] = lgo_c(1, 0);
    bool zeros[64 * LIMDD_PAULI_WORDS] = { 0 };
    LIMDD e = glimdd_basis_state(zeros);
    limdd_refs_pushptr(&e);
    R->collections = R->gates_in = R->checked = 0;
    alarm(gg_alarm_for(S->workers));
    uint64_t calls = 0;
    for (uint32_t i = 0; i < R->len; i++) {
        const lgo5_gate_t *g = &R->steps[i].g;
        char at[24], what[192];
        gg_placement_str(R->steps[i].qs, g->nq, at, sizeof(at));
        snprintf(what, sizeof(what), "gg2 %s %s n=%u %u worker(s) every %" PRIu64 ": gate %u, %s on %s", gs, gg_backend_name(S->backend), n, S->workers,
                 R->every, i, g->name, at);
        gg_amps(e, n, ev);
        size_t d0[3], d1[3];
        limdd_refs_depths(d0);
        const uint64_t g0 = limdd_lim_generation();
        gg_hook_on(R->every);
        uint32_t c = 0;
        const LIMDD r = limdd_refs_push(gg_gate(S, e, g, R->steps[i].qs, &c));
        gg_hook_off();
        const uint64_t moved = limdd_lim_generation() - g0;
        limdd_refs_pop(1);
        limdd_refs_depths(d1);
        GG_CHECK(d0[0] == d1[0] && d0[1] == d1[1] && d0[2] == d1[2], "%s: the refs stacks' depths moved (%zu %zu %zu to %zu %zu %zu)", what, d0[0], d0[1],
                 d0[2], d1[0], d1[1], d1[2]);
        /* Read back after every gate, whether or not a collection ran in it, so that the checks counted follow the rows only (D339). */
        R->collections += moved;
        R->gates_in += moved > 0;
        R->checked += moved > 0 ? 2 : 0;
        gg_amps(e, n, now);
        GG_CHECK(gg_amp_dist(now, ev, N) <= 1e-12, "%s: the gate's input, on the refs, lost its amplitudes in %" PRIu64 " collections", what, moved);
        gg_amps(W, n, now);
        GG_CHECK(gg_amp_dist(now, wv, N) <= 1e-12, "%s: the protected witness lost its amplitudes in %" PRIu64 " collections", what, moved);
        e = r;
        calls += c;
        test_assert(lgo5_apply_cx(g, R->steps[i].qs, n, v));
        gg_amps(e, n, now);
        const double tau = exact ? 1e-12 : gg_tau(calls, n, v, N);
        const double dist = gg_amp_dist(now, v, N);
        GG_CHECK(dist <= tau, "%s: an amplitude lies %.3g from the dense reference (tolerance %.3g)", what, dist, tau);
    }
    alarm(0);
    GG_CHECK(R->gates_in > 0, "gg2 %s %s %u worker(s) every %" PRIu64 ": no collection inside any gate", gs, gg_backend_name(S->backend), S->workers, R->every);
    limdd_refs_popptr(1);
    limdd_unprotect(&W);
    return 0;
}

static int
gg2(void)
{
    gg_count_reset();
    static const gg_group_t groups[2] = { GG_GX(0, 2), GG_GD(1, 4) };
    static const unsigned workers[2] = { 1, 2 };
    static const uint64_t every[2] = { 1, 2 };
    gg2_run_t *R = (gg2_run_t *)calloc(1, sizeof(gg2_run_t));
    test_assert(R != NULL);
    for (int c = 0; c < 2; c++) {
        memset(R, 0, sizeof(*R));
        R->g = groups[c];
        R->generic = c == 1;
        R->backend = c == 0 ? QISQ2_MAP : COMP_HASHMAP;
        const uint64_t base = GG_SEED ^ ((uint64_t)R->g.k << 48 | (uint64_t)R->g.q << 24 | (uint64_t)R->g.x << 20 | (uint64_t)c << 16 | 0x6732);
        R->len = gg_circuit(R->generic, false, 4, base, 16, R->steps, &R->seed);
        char gs[24], info[256];
        gg_group_str(R->g, gs, sizeof(gs));
        size_t len = 0;
        info[0] = '\0';
        uint64_t checked = 0;
        for (int w = 0; w < 2; w++) {
            for (int k = 0; k < 2; k++) {
                R->every = every[k];
                if (gg_session(4, R->g, R->backend, false, workers[w], 14, gg2_session, R)) return 1;
                checked += R->checked;
                len += (size_t)snprintf(info + len, len < sizeof(info) ? sizeof(info) - len : 0, "%s%uw every %" PRIu64 " %" PRIu64 " collections in %" PRIu64 " gates",
                                        len ? ", " : "", workers[w], every[k], R->collections, R->gates_in);
            }
        }
        printf("gg2 %s %s n=4, %s circuit of %u gates: 4 sessions with the hook, the gate's input on the refs and a witness held by limdd_protect,"
               " both read back after every gate, and the refs stacks' depths after every gate; counts info: %s, %" PRIu64
               " states read back after a gate that collected; %" PRIu64 " checks, %" PRIu64 " failed\n",
               gs, gg_backend_name(R->backend), R->generic ? "generic" : "Clifford+T", R->len, info, checked, gg_checks, gg_failed);
    }
    free(R);
    return gg_failed != 0;
}

/* ======================================================================================================
 * GG3 (step V9; design 6.1, 6.3; D346, D350, D353): 8 workers against 1, with no collection. Asserts lem:recurse (the dense
 * comparison after every recursive gate) by design 6.1's rule (D350).
 *   OP3's gates (every row of the catalogue, lgo5_gate) at n = 5 in (0,2,X), (1,4) and (2,2,X): on qisq2 the exact rows on
 *   the corpus's states that are exact there, on complex weights every row on every state of the corpus (design 6.2),
 *   each gate on its ordered placements of distinct qubits, sampled to 20 per gate where there are more (the same
 *   sample in both sessions), through the public calls. The rows of a state run in the leaves of one TOGETHER task (D346):
 *   each worker a block of them, once every leaf has begun, so that the workers apply their gates at once and meet each
 *   other's cache entries; a leaf done with its block waits for the others without stealing (D353); the rows of the
 *   rotations whose constructors write the dynamic gate's entries (gg_gate_fixed) run after the task, on the calling
 *   worker. A session on 1 worker records every result (its per-level counts, the
 *   store keys of its nodes, its amplitudes); a session on 8 workers makes the same rows and asserts each result equal to
 *   the 1-worker one (on floats its amplitudes within design 4.5's tolerance, and its counts and store keys compared and
 *   a difference counted, D337), and every result against the dense reference; and that its rows ran on all 8 workers,
 *   with the leaves of every task at work at once. Neither session collects (asserted: limdd_lim_generation()
 *   unchanged), so within a session no edge needs protection between the rows.
 * ====================================================================================================== */

#define GG3_N 5
#define GG3_SAMPLE 20
#define GG3_W 8

/* One row of a state: a gate of the catalogue on a placement, and what was made of it (D346). On lines of its own. */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    uint32_t gi, qs[4];
    uint32_t calls, worker;
    int walk;
    gg_rec_t rec;
} gg3_row_t;

/* What the leaves of a state's task read: written by the part before the task and handed to them by gg3t_go. */
static struct {
    const lgs_session_t *S;
    LIMDD e;
    gg3_row_t *rows;
    uint32_t nrows;
} gg3t_round;

/* The leaves of a task that have begun, on a line of its own. */
static struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    _Atomic(uint32_t) started, done;
} gg3t_count;

static lgs_mark_t gg3t_go, gg3t_done[GG3_W];

/* One row's gate and its record, by the worker that runs it. */
static void
gg3_row_run(gg3_row_t *row, uint32_t me)
{
    const lgo5_gate_t *g = lgo5_gate(row->gi);
    uint32_t c = 0;
    const LIMDD r = gg_gate(gg3t_round.S, gg3t_round.e, g, row->qs, &c);
    row->walk = gg_rec_make(r, gg3t_round.S->n, &row->rec);
    row->calls = c;
    row->worker = me;
}

/* One leaf: the fixed rows of its block, once every leaf has begun; then the wait for the other leaves (D353). */
VOID_TASK_1(gg3t_leaf, int, unused)
{
    (void)unused;
    lgs_mark_take(&gg3t_go);
    const uint32_t me = (uint32_t)LACE_WORKER_ID, W = lace_workers(); /* W <= GG3_W: the session asserts it */
    atomic_fetch_add(&gg3t_count.started, 1);
    while (atomic_load(&gg3t_count.started) < W) sched_yield();
    const uint32_t lo = gg3t_round.nrows * me / W, hi = gg3t_round.nrows * (me + 1) / W;
    for (uint32_t r = lo; r < hi; r++)
        if (gg_gate_fixed(lgo5_gate(gg3t_round.rows[r].gi))) gg3_row_run(&gg3t_round.rows[r], me);
    atomic_fetch_add(&gg3t_count.done, 1);
    GG_LEAF_WAIT(gg3t_count.done, W);
    lgs_mark_give(&gg3t_done[me]);
}

typedef struct {
    gg_group_t g;
    int backend;
    bool record;
    gg_rec_t *recs;
    size_t nrec, cap;
    uint64_t rows, sampled, float_shape, states, tasks, together;
    uint32_t workers_mask;
} gg3_run_t;

/* The ordered placements of nq distinct qubits of n, into P (nq qubits each); returns how many. */
static uint32_t
gg3_placements(uint32_t n, uint32_t nq, uint32_t P[][4])
{
    uint32_t m = 0, qs[4] = { 0, 0, 0, 0 };
    const uint32_t total = nq == 1 ? n : nq == 2 ? n * n : nq == 3 ? n * n * n : n * n * n * n;
    for (uint32_t c = 0; c < total; c++) {
        uint32_t x = c;
        bool distinct = true;
        for (uint32_t i = 0; i < nq; i++) {
            qs[i] = x % n;
            x /= n;
            for (uint32_t k = 0; k < i; k++) distinct = distinct && qs[k] != qs[i];
        }
        if (!distinct) continue;
        for (uint32_t i = 0; i < 4; i++) P[m][i] = i < nq ? qs[i] : 0;
        m++;
    }
    return m;
}

/* The rows of one state, in order: every gate of the catalogue (the exact ones on qisq2) on its sample of placements. */
static uint32_t
gg3_rows_of(gg3_run_t *R, uint32_t n, bool exact, gg3_row_t *rows)
{
    static uint32_t P[120][4];
    uint32_t nrows = 0;
    for (uint32_t gi = 0; gi < LGO5_GATES; gi++) {
        const lgo5_gate_t *g = lgo5_gate(gi);
        if (exact && !g->exact) continue;
        const uint32_t np = gg3_placements(n, g->nq, P);
        /* The sample: every placement where there are at most 20, else 20 by a draw seeded by the gate (the same in both sessions). */
        uint32_t pick[120];
        uint32_t npick = 0;
        for (uint32_t p = 0; p < np; p++) pick[npick++] = p;
        if (npick > GG3_SAMPLE) {
            lgo5_rng_t rng = lgo5_rng(GG_SEED ^ ((uint64_t)gi << 8 | 0x33));
            for (uint32_t k = 0; k < GG3_SAMPLE; k++) {
                const uint32_t j = k + lgo5_below(&rng, npick - k);
                const uint32_t t = pick[k];
                pick[k] = pick[j];
                pick[j] = t;
            }
            R->sampled += npick - GG3_SAMPLE;
            npick = GG3_SAMPLE;
        }
        for (uint32_t k = 0; k < npick; k++) {
            gg3_row_t *row = &rows[nrows++];
            memset(row, 0, sizeof(*row));
            row->gi = gi;
            for (uint32_t i = 0; i < 4; i++) row->qs[i] = P[pick[k]][i];
        }
    }
    return nrows;
}

#define GG3_ROWS_MAX (LGO5_GATES * GG3_SAMPLE)

static int
gg3_session(const lgs_session_t *S)
{
    gg3_run_t *R = (gg3_run_t *)S->ctx;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    const uint32_t W = lace_workers();
    test_assert(W <= GG3_W);
    char gs[24];
    gg_group_str(R->g, gs, sizeof(gs));
    gg3_row_t *rows = (gg3_row_t *)aligned_alloc(SYLVAN_SHARING_PAD, GG3_ROWS_MAX * sizeof(gg3_row_t));
    test_assert(rows != NULL);
    lgo_cx v0[GG_DIM], v[GG_DIM];
    size_t i = 0;
    R->rows = R->sampled = R->float_shape = R->states = R->tasks = R->together = 0;
    R->workers_mask = 0;
    const uint32_t me = (uint32_t)lace_get_worker()->worker;
    const uint64_t gen0 = limdd_lim_generation();
    for (uint32_t s = 0; s < LGO5_STATES; s++) {
        bool ok = false;
        const uint64_t seed = lgs_mix(GG_SEED ^ ((uint64_t)R->g.k << 48 | (uint64_t)R->g.q << 24 | (uint64_t)R->g.x << 20 | 0x6733 << 4 | s));
        LIMDD e = gg_corpus_state((lgo5_state_t)s, n, S->q, seed, v0, &ok);
        if (!ok) continue;
        R->states++;
        limdd_refs_pushptr(&e);
        const uint32_t nrows = gg3_rows_of(R, n, exact, rows);
        /* The fixed rows in the leaves of one task, at once; then the others on this worker. */
        gg3t_round.S = S;
        gg3t_round.e = e;
        gg3t_round.rows = rows;
        gg3t_round.nrows = nrows;
        atomic_store(&gg3t_count.started, 0);
        atomic_store(&gg3t_count.done, 0);
        lgs_mark_give(&gg3t_go);
        TOGETHER(gg3t_leaf, 0);
        for (uint32_t w = 0; w < W; w++) lgs_mark_take(&gg3t_done[w]);
        R->tasks++;
        R->together += atomic_load(&gg3t_count.started) == W;
        for (uint32_t r = 0; r < nrows; r++)
            if (!gg_gate_fixed(lgo5_gate(rows[r].gi))) gg3_row_run(&rows[r], me);
        for (uint32_t r = 0; r < nrows; r++) {
            const gg3_row_t *row = &rows[r];
            const lgo5_gate_t *g = lgo5_gate(row->gi);
            char at[24], what[192];
            gg_placement_str(row->qs, g->nq, at, sizeof(at));
            snprintf(what, sizeof(what), "gg3 %s %s n=%u %u worker(s): %s, %s on %s", gs, gg_backend_name(S->backend), n, S->workers,
                     lgo5_state_name((lgo5_state_t)s), g->name, at);
            if (gg_gate_fixed(g)) R->workers_mask |= UINT32_C(1) << row->worker;
            memcpy(v, v0, sizeof(v));
            test_assert(lgo5_apply_cx(g, row->qs, n, v));
            GG_CHECK(row->walk == 0, "%s: a walk of the result failed", what);
            const double tau = exact ? 1e-12 : gg_tau(row->calls, n, v, N);
            const double dist = gg_amp_dist(row->rec.amp, v, N);
            GG_CHECK(dist <= tau, "%s: an amplitude lies %.3g from the dense reference (tolerance %.3g)", what, dist, tau);
            if (R->record) {
                if (R->nrec == R->cap) {
                    R->cap = R->cap == 0 ? 4096 : 2 * R->cap;
                    R->recs = (gg_rec_t *)realloc(R->recs, R->cap * sizeof(gg_rec_t));
                    test_assert(R->recs != NULL);
                }
                R->recs[R->nrec++] = row->rec;
            } else {
                GG_CHECK(i < R->nrec, "%s: more rows than the 1-worker session made", what);
                if (i < R->nrec) R->float_shape += gg_rec_compare(&R->recs[i], &row->rec, n, exact, tau, "the 1-worker session", what, "8 against 1 worker");
            }
            i++;
            R->rows++;
        }
        limdd_refs_popptr(1);
    }
    free(rows);
    if (!R->record) {
        GG_CHECK(i == R->nrec, "gg3 %s %s: %zu rows at 8 workers, %zu at 1", gs, gg_backend_name(S->backend), i, R->nrec);
        uint32_t k = 0;
        for (uint32_t w = 0; w < GG3_W; w++) k += (R->workers_mask >> w) & 1;
        GG_CHECK(W == GG3_W && k == GG3_W && R->together == R->tasks,
                 "gg3 %s %s: the rows ran on %u of %u workers, in %" PRIu64 " of %" PRIu64 " tasks with every leaf at work at once", gs,
                 gg_backend_name(S->backend), k, GG3_W, R->together, R->tasks);
    }
    GG_CHECK(limdd_lim_generation() == gen0, "gg3 %s %s %u worker(s): a collection ran in the session", gs, gg_backend_name(S->backend), S->workers);
    return 0;
}

static int
gg3(void)
{
    gg_count_reset();
    static const gg_group_t groups[3] = { GG_GX(0, 2), GG_GD(1, 4), GG_GX(2, 2) };
    gg3_run_t R;
    for (int i = 0; i < 3; i++) {
        for (int b = 0; b < 2; b++) {
            memset(&R, 0, sizeof(R));
            R.g = groups[i];
            R.backend = b == 0 ? QISQ2_MAP : COMP_HASHMAP;
            R.record = true;
            if (gg_session(GG3_N, R.g, R.backend, false, 1, 18, gg3_session, &R)) return 1;
            const uint64_t rows1 = R.rows;
            R.record = false;
            if (gg_session(GG3_N, R.g, R.backend, false, GG3_W, 18, gg3_session, &R)) return 1;
            uint32_t k = 0;
            for (uint32_t w = 0; w < GG3_W; w++) k += (R.workers_mask >> w) & 1;
            char gs[24];
            gg_group_str(R.g, gs, sizeof(gs));
            printf("gg3 %s %s n=%u: %" PRIu64 " states, %" PRIu64 " rows of OP3's gates on their placements (%" PRIu64 " placements left out by the"
                   " sample of %u a gate) at 1 worker and %" PRIu64 " at 8, a state's rows in the leaves of one TOGETHER task (%u workers ran rows,"
                   " every leaf at work at once in %" PRIu64 " of %" PRIu64 " tasks), each result at 8 workers against the one at 1 by counts, store"
                   " keys and amplitudes, and against the dense reference, no collection in either session; float info: %" PRIu64
                   " results with other counts or store keys; %" PRIu64 " checks, %" PRIu64 " failed\n",
                   gs, gg_backend_name(R.backend), GG3_N, R.states, rows1, R.sampled, GG3_SAMPLE, R.rows, k, R.together, R.tasks, R.float_shape, gg_checks,
                   gg_failed);
            free(R.recs);
        }
    }
    return gg_failed != 0;
}

/* ======================================================================================================
 * GG4 (step V9; design 6.1, 7.2 item 4). Asserts no statement of the note. GG4 is the ThreadSanitizer run of this whole
 * test at 8 workers (GLIMDD_TEST_WORKERS = 8 under TSan, M2's one suppression, 0 reports), whose 8-worker sessions are
 * GG1's (its circuits at once among them, D345, D353), GG3's (whose leaves run their rows at once, D346) and, at that count,
 * GG6's; beside it the reading check of the hand-off marks of every M5 cache put and hit (design 5.5). It has no row of
 * its own here: the part prints which build this is.
 * ====================================================================================================== */

static int
gg4(void)
{
#ifdef LGS_TSAN
    printf("gg4: this is a ThreadSanitizer build: its run of this test at 8 workers is design 6.1's GG4 (design 7.2 item 4)\n");
#else
    printf("gg4: not a ThreadSanitizer build: design 6.1's GG4 is this test's run at 8 workers in one (design 7.2 item 4)\n");
#endif
    return 0;
}

/* ======================================================================================================
 * GG5 (step V9; design 6.1, 5.7). Asserts no statement of the note: the table-full paths, one forked row per table.
 *   Each row a child of its own (child_stops: off Lace, a session of its own on 1 worker in the child) whose table is
 *   4096 buckets (the weight table 4096 entries) and every other table 2^20; the child says that its operations begin
 *   and then applies random gates through the public calls (an M5 operation each) to a state from |0^n> until a lookup
 *   fails: it must exit with status 1 and the guard's message, said after the operations began, naming its table. The
 *   rows: the node table (makenode's guard, src/qsylvan_limdd_node.c), the LIM, body and stab tables (glimdd_lookup's,
 *   src/qsylvan_glimdd_label.c, shared: the message names the table), the weight table on complex weights
 *   (src/sylvan_edge_weights_complex.c's guard) and on qisq2 (src/sylvan_edge_weights_qisq2.c: M5's arithmetic interns
 *   its results by intern_reduced, whose guard this row reaches; the other qisq2 guard is the lookup's, which no M5
 *   operation reaches, D340). Where the message carries the used count (the glimdd tables), the row prints it. A child
 *   that applies GG5_GATES gates without filling its table returns with status 0, and an alarm ends one that hangs:
 *   either fails its row.
 * ====================================================================================================== */

#define GG5_GATES 20000
#define GG5_ALARM_S 600

typedef struct {
    const char *table;     /* what the row fills */
    gg_group_t g;
    int backend;
    uint32_t n;
    bool generic;          /* gates of design 6.1's generic set (complex), else Clifford+T */
    const char *text;      /* the guard's message */
} gg5_row_t;

static const gg5_row_t gg5_rows[] = {
    { "node", GG_GD(0, 1), QISQ2_MAP, 14, false, "sylvan: LIMDD node table is full" },
    { "LIM", GG_GD(0, 1), COMP_HASHMAP, 12, true, "sylvan: glimdd LIM table is full" },
    { "body", GG_GX(2, 2), QISQ2_MAP, 12, false, "sylvan: glimdd body table is full" },
    { "stab", GG_GX(1, 4), QISQ2_MAP, 12, false, "sylvan: glimdd stab table is full" },
    { "weight", GG_GD(0, 1), COMP_HASHMAP, 12, true, "Amplitude table full!" },
    { "weight", GG_GD(0, 1), QISQ2_MAP, 12, false, "Amplitude table full!" },
};

#define GG5_ROWS (sizeof(gg5_rows) / sizeof(gg5_rows[0]))
#define GG5_BEGIN "gg5: the operations begin"

/* A random gate for GG5's children on n qubits (up to 16): a name of the set, and distinct qubits. */
static const lgo5_gate_t *
gg5_draw(bool generic, uint32_t n, lgo5_rng_t *rng, uint32_t *qs, lgo5_gate_t *buf)
{
    static const char *const cliff[] = { "h", "t", "cx", "cz", "s", "swap", "ccx", "ccz" };
    static const char *const gen[] = { "h", "rx", "ry", "u", "cx", "cu", "t", "p(3,1)", "ccx" };
    const char *const *names = generic ? gen : cliff;
    const uint32_t nn = generic ? (uint32_t)(sizeof(gen) / sizeof(gen[0])) : (uint32_t)(sizeof(cliff) / sizeof(cliff[0]));
    *buf = *lgo5_gate_named(names[lgo5_below(rng, nn)]);
    for (uint32_t i = 0; i < buf->nq; i++) {
        bool fresh;
        do {
            qs[i] = lgo5_below(rng, n);
            fresh = true;
            for (uint32_t k = 0; k < i; k++) fresh = fresh && qs[k] != qs[i];
        } while (!fresh);
    }
    if (buf->kind == LGO5_CU && buf->ufrom != LGO5_U_ID)
        for (int k = 0; k < 3; k++) buf->angle[k] = (2.0 * lgo5_uniform(rng) - 1.0) * M_PI;
    return buf;
}

static int
gg5_session(const lgs_session_t *S)
{
    const gg5_row_t *row = (const gg5_row_t *)S->ctx;
    lgo5_rng_t rng = lgo5_rng(GG_SEED ^ 0x6735);
    bool zeros[64 * LIMDD_PAULI_WORDS] = { 0 };
    LIMDD e = glimdd_basis_state(zeros);
    limdd_refs_pushptr(&e);
    fprintf(stderr, "%s: the %s table, %u qubits\n", GG5_BEGIN, row->table, S->n);
    for (uint32_t i = 0; i < GG5_GATES; i++) {
        uint32_t qs[4] = { 0, 0, 0, 0 };
        lgo5_gate_t buf;
        const lgo5_gate_t *g = gg5_draw(row->generic, S->n, &rng, qs, &buf);
        uint32_t c = 0;
        e = gg_gate(S, e, g, qs, &c);
    }
    fprintf(stderr, "gg5: %u gates and the %s table not full\n", GG5_GATES, row->table);
    limdd_refs_popptr(1);
    return 0;
}

static void
gg5_child(const void *arg)
{
    const gg5_row_t *row = (const gg5_row_t *)arg;
    lgs_session_t S = lgs_session_of(row->n, row->g.k, row->g.q, row->backend, gg5_session);
    S.x = row->g.x;
    S.workers = 1;
    S.ctx = (void *)row;
    const size_t big = (size_t)1 << 20, small = 4096;
    const bool w = strcmp(row->table, "weight") == 0;
    S.node_t = strcmp(row->table, "node") == 0 ? small : big;
    S.lim_t = strcmp(row->table, "LIM") == 0 ? small : big;
    S.body_t = strcmp(row->table, "body") == 0 ? small : big;
    S.stab_t = strcmp(row->table, "stab") == 0 ? small : big;
    S.wgt = S.wgt_max = w ? small : big;
    alarm(GG5_ALARM_S);
    (void)lgs_session_run(&S);
}

static int
gg5(void)
{
    gg_count_reset();
    for (size_t i = 0; i < GG5_ROWS; i++) {
        const gg5_row_t *row = &gg5_rows[i];
        char gs[24], what[160], used[96];
        gg_group_str(row->g, gs, sizeof(gs));
        snprintf(what, sizeof(what), "gg5: the %s table full in %s on %s at n = %u", row->table, gs, gg_backend_name(row->backend), row->n);
        int st = 0;
        const bool ok = child_stops(gg5_child, row, GG5_BEGIN, row->text, what, &st);
        used[0] = '\0';
        const char *m = strstr(child_said, "buckets used)");
        const char *p = strstr(child_said, "table is full (");
        if (ok && p != NULL && m != NULL) {
            unsigned long long u = 0, z = 0;
            if (sscanf(p, "table is full (%llu of %llu buckets used)", &u, &z) == 2) snprintf(used, sizeof(used), "%llu of %llu buckets used", u, z);
        }
        printf("gg5 %s table, %s %s n=%u, %s gates: the child exits with status 1 saying \"%s\" after its operations began; %s; %" PRIu64 " checks, %" PRIu64
               " failed\n",
               row->table, gs, gg_backend_name(row->backend), row->n, row->generic ? "generic" : "Clifford+T", row->text,
               used[0] ? used : "the message carries no count", gg_checks, gg_failed);
    }
    return gg_failed != 0;
}

/* ======================================================================================================
 * GG6 (step V9; design 6.1; D344, D350): a collection between operations in the middle of a circuit. Asserts lem:recurse,
 * cor:recurse-canon (i) and (ii) and, on its member gates, cor:gate-root, as GG1 does and by the same checks (D350).
 *   GG1's circuits at 1 and 2 workers (every group of design 6.2's grid, gg1_arms' four, D344), on GLIMDD_TEST_WORKERS
 *   workers: a session runs the circuit with no collection and records every result; another runs it with one collection
 *   between gate len/2 - 1 and gate len/2 (the state on the refs; handoff_all, RUN(limdd_gc), handoff_all:
 *   limdd_gen_session.h's collection of a part, by RUN from the worker the session's fn runs on), asserted to move
 *   limdd_lim_generation() by one, and no other; the state's amplitudes the same after it, and the next gate's result and
 *   every later one against the session without it (counts, store keys, amplitudes; on floats D337's rule).
 * ====================================================================================================== */

typedef struct {
    gg1_run_t c;         /* the circuit, and the records of the session without the collection */
    bool with;
    uint64_t moved, float_shape;
} gg6_run_t;

static int
gg6_session(const lgs_session_t *S)
{
    gg6_run_t *R = (gg6_run_t *)S->ctx;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    char gs[24];
    gg_group_str(R->c.g, gs, sizeof(gs));
    lgo_cx v[GG_DIM], before[GG_DIM], after[GG_DIM];
    memset(v, 0, sizeof(v));
    v[0] = lgo_c(1, 0);
    bool zeros[64 * LIMDD_PAULI_WORDS] = { 0 };
    LIMDD e = glimdd_basis_state(zeros);
    limdd_refs_pushptr(&e);
    const uint64_t gen0 = limdd_lim_generation();
    R->moved = R->float_shape = 0;
    uint64_t calls = 0;
    const uint32_t mid = R->c.len / 2;
    for (uint32_t i = 0; i < R->c.len; i++) {
        const lgo5_gate_t *g = &R->c.steps[i].g;
        char at[24], what[192];
        gg_placement_str(R->c.steps[i].qs, g->nq, at, sizeof(at));
        snprintf(what, sizeof(what), "gg6 %s %s n=%u %u worker(s) %s: gate %u, %s on %s", gs, gg_weights_name(S->backend, S->l2), n, S->workers,
                 R->with ? "with the collection" : "without it", i, g->name, at);
        if (R->with && i == mid) {
            gg_amps(e, n, before);
            const uint64_t g0 = limdd_lim_generation();
            handoff_all();
            RUN(limdd_gc);
            handoff_all();
            R->moved = limdd_lim_generation() - g0;
            gg_amps(e, n, after);
            GG_CHECK(R->moved == 1, "%s: the collection before it moved the generation by %" PRIu64, what, R->moved);
            GG_CHECK(gg_amp_dist(after, before, N) <= 1e-12, "%s: the state on the refs lost its amplitudes in the collection before it", what);
        }
        uint32_t c = 0;
        const LIMDD r = gg_gate(S, e, g, R->c.steps[i].qs, &c);
        e = r;
        calls += c;
        test_assert(lgo5_apply_cx(g, R->c.steps[i].qs, n, v));
        gg_rec_t rec;
        GG_CHECK(gg_rec_make(e, n, &rec) == 0, "%s: a walk of the result failed", what);
        gg_result_checks(e, n, &rec, what);
        const double tau = exact ? 1e-12 : gg_tau(calls, n, v, N);
        const double dist = gg_amp_dist(rec.amp, v, N);
        GG_CHECK(dist <= tau, "%s: an amplitude lies %.3g from the dense reference (tolerance %.3g)", what, dist, tau);
        if (!R->with) R->c.ref[i] = rec;
        else if (i >= mid) R->float_shape += gg_rec_compare(&R->c.ref[i], &rec, n, exact, tau, "the session without the collection", what, "after it");
    }
    GG_CHECK(limdd_lim_generation() - gen0 == (R->with ? 1 : 0), "gg6 %s %s: %" PRIu64 " collections in the session, not %d", gs, gg_weights_name(S->backend, S->l2),
             limdd_lim_generation() - gen0, R->with ? 1 : 0);
    limdd_refs_popptr(1);
    return 0;
}

static int
gg6(void)
{
    gg_count_reset();
    gg6_run_t *R = (gg6_run_t *)calloc(1, sizeof(gg6_run_t));
    test_assert(R != NULL);
    for (size_t i = 0; i < GG_GRID; i++) {
        for (uint32_t c = 0; c < GG1_ARMS; c++) {
            const gg1_arm_t *a = &gg1_arms[c];
            memset(R, 0, sizeof(*R));
            R->c.g = gg_grid[i];
            R->c.generic = a->generic;
            R->c.n = a->n;
            R->c.backend = a->backend;
            R->c.l2 = a->l2;
            const uint64_t base = GG_SEED ^ ((uint64_t)R->c.g.k << 48 | (uint64_t)R->c.g.q << 24 | (uint64_t)R->c.g.x << 20 | (uint64_t)c << 16 | 0x6731);
            R->c.len = gg_circuit(R->c.generic, false, R->c.n, base, a->len, R->c.steps, &R->c.seed);
            const unsigned w = lgs_test_workers;
            const uint32_t logt = w <= 4 ? 14 : 15;
            R->with = false;
            if (gg_session(R->c.n, R->c.g, R->c.backend, R->c.l2, w, logt, gg6_session, R)) return 1;
            R->with = true;
            if (gg_session(R->c.n, R->c.g, R->c.backend, R->c.l2, w, logt, gg6_session, R)) return 1;
            char gs[24];
            gg_group_str(R->c.g, gs, sizeof(gs));
            printf("gg6 %s %s n=%u, %s circuit of %u gates: one collection between gates %u and %u, then each result against the session without it"
                   " by counts, store keys and amplitudes; counts info: %" PRIu64 " collection(s); float info: %" PRIu64
                   " results with other counts or store keys; %" PRIu64 " checks, %" PRIu64 " failed\n",
                   gs, gg_weights_name(R->c.backend, R->c.l2), R->c.n, R->c.generic ? "generic" : "Clifford+T", R->c.len, R->c.len / 2 - 1, R->c.len / 2, R->moved,
                   R->float_shape, gg_checks, gg_failed);
        }
    }
    free(R);
    return gg_failed != 0;
}

/* ======================================================================================================
 * GG7 (step V9; design 6.1, 5.2 item 3, 5.4; D347, D348, D350): a weight remap inside an operation, as M3's gc3 and gc4
 * force one (test/test_limdd_gen_gc.c: gct_junk_weight, gct_fill_weights), and the hook at every task's entry. Asserts
 * lem:recurse (the amplitudes of its recursive gates' results against the double reference) by design 6.1's rule (D350).
 *   The hook rows first (D347; design 5.4: every M5 task calls the hook at its entry). On 1 and 2 workers, in (0,2,X) and
 *   (2,2,X) on qisq2 and in (1,4) on complex weights at n = 4, on the corpus's states (design 6.2; the exact ones on
 *   qisq2), with every = 2^63 (the hook counts every call and never collects): a sum glimdd_plus(e, f) of two of them, H on
 *   the first and on the last qubit, the restriction of the last qubit to 1, H on the last qubit controlled by the first,
 *   and the projections of the first qubit. Each such operation makes one task from its public call, and every task it
 *   enters is an entry of that one or a child of one: plus computes an entry from two sums of the next level; CG and the
 *   controlled CG whose first control is qubit 0 compute an entry from two (its two sums at the target, or its two halves
 *   above it) and one (its 1-half, the control's) children; DG on the first qubit computes from none; and a hoisting step
 *   calls its task once on the inner edge (hoist). Hits and the leaf make none. So, over the workers, the hook's calls in
 *   the operation must be 1 + hoist + 2 plus_miss + 2 gate_miss + cgate_miss for these operations (the counters' changes
 *   across it), with no other counter moved; a task that does not call the hook makes it fewer. Each kind's misses are
 *   required nonzero over the rows.
 *   Then the remap rows. On 1 worker, in (0,8,X) at n = 3, the weight table at 2^14 entries that may grow to 2^15, so that
 *   a remap doubles it and gives each weight whose hash has its new bit set a new index. Its rows: ct on (0, 2) on qisq2 and
 *   on complex (its w1 the gate table's T entry, design 4.1) and cp(3,1) on (0, 2) on complex (w1 = w_3, looked up at its
 *   use, design 4.2), which reach DG's weights, and ch on (0, 2) on qisq2 and on complex (CG's u, the gate table's H
 *   entries, design 2.4; D348), on the state whose amplitudes are 1 to 8 by index (every one nonzero, exact on qisq2),
 *   built by BD1 and held by limdd_protect, its amplitudes read into doubles and the gate applied to them there (no weight
 *   index crosses the collection, R5). A dry run with every = 2^63 gives the gate's E task entries (the calling worker's
 *   gc_hook); then for every j from 1 to E a session of its own: the input, the table filled past half with weights no
 *   label holds (gg_fill_weights), every = j, the gate, every = 0. Each row asserts a collection inside the gate (the
 *   generation moved), the table doubled (2^15 after 2^14), the amplitudes within 1e-9 of the double reference, and that
 *   the remap gave a new index to a gate table entry the row's gate reads (T's for ct, one of H's for ch): a doubling keeps
 *   an index whose hash's new bit is 0, so this holds by these entries' hashes at these sizes, and the check makes a change
 *   that keeps them in place, and leaves the row blind to a held copy of them, fail the row (D348). Only the first
 *   collection after the fill remaps, so the sweep puts the remap at every task entry of the gate in turn. The part stops
 *   with status 1 if LIMDD_NO_WGT_GC is set (the collector then never remaps), as gc3 does. E against the design's probe
 *   (fix2/logs/f2_remap_*.log): 7 on qisq2, 4 on complex, for ct; the probe had no ch row.
 * ====================================================================================================== */

/* --- The hook rows (D347) ------------------------------------------------------------------------------- */

enum { GG7H_PLUS, GG7H_GATE, GG7H_RESTRICT, GG7H_CGATE, GG7H_PROJECT, GG7H_KINDS };

static const char *const gg7h_names[GG7H_KINDS] = { "plus", "h", "restrict", "ch", "project" };

typedef struct {
    uint64_t rows[GG7H_KINDS], misses[GG7H_KINDS], entries;
} gg7h_run_t;

/* The counters and the hook's calls over the workers, between operations. */
typedef struct {
    glimdd_gstats_t st;
    uint64_t hooks;
} gg7h_tally_t;

static void
gg7h_tally(gg7h_tally_t *t)
{
    glimdd_gstats_read(&t->st);
    t->hooks = gg_hook_calls();
}

/* One hook row: the operation op on e (and f for the sum), its hook calls against its tasks' entries. */
static void
gg7h_row(const lgs_session_t *S, gg7h_run_t *H, int op, LIMDD e, LIMDD f, uint32_t arg, const char *what)
{
    const uint32_t n = S->n;
    gg7h_tally_t a, b;
    gg7h_tally(&a);
    const uint64_t g0 = limdd_lim_generation();
    gg_hook_on(UINT64_C(1) << 63);
    LIMDD r = limdd_zero_edge();
    switch (op) {
    case GG7H_PLUS: r = glimdd_plus(e, f); break;
    case GG7H_GATE: r = glimdd_gate(e, GATEID_H, arg, n); break;
    case GG7H_RESTRICT: r = glimdd_restrict(e, arg, 1); break;
    case GG7H_CGATE: {
        const uint32_t ctl = 0;
        r = glimdd_cgate(e, GATEID_H, &ctl, 1, arg, n);
        break;
    }
    default: r = glimdd_project(e, 0, (int)arg); break;
    }
    gg_hook_off();
    (void)r;
    gg7h_tally(&b);
#define GG7H_D(f) (b.st.f - a.st.f)
    const uint64_t E = b.hooks - a.hooks;
    const uint64_t want = 1 + GG7H_D(hoist) + 2 * GG7H_D(plus_miss) + 2 * GG7H_D(gate_miss) + GG7H_D(cgate_miss);
    const uint64_t miss = op == GG7H_PLUS ? GG7H_D(plus_miss) : op == GG7H_CGATE ? GG7H_D(cgate_miss) : op == GG7H_PROJECT ? GG7H_D(diag_miss) : GG7H_D(gate_miss);
    const bool others = op == GG7H_PLUS ? GG7H_D(gate_miss) + GG7H_D(cgate_miss) + GG7H_D(diag_miss) + GG7H_D(hoist) == 0
                        : op == GG7H_PROJECT ? GG7H_D(plus_miss) + GG7H_D(gate_miss) + GG7H_D(cgate_miss) == 0 && GG7H_D(diag_miss) <= 1
                        : op == GG7H_CGATE ? GG7H_D(diag_miss) == 0
                                           : GG7H_D(diag_miss) + GG7H_D(cgate_miss) == 0;
    GG_CHECK(E == want && others,
             "%s: %" PRIu64 " hook calls in the operation, its tasks' entries %" PRIu64 " (hoist %" PRIu64 ", plus_miss %" PRIu64 ", gate_miss %" PRIu64
             ", cgate_miss %" PRIu64 ", diag_miss %" PRIu64 ")",
             what, E, want, GG7H_D(hoist), GG7H_D(plus_miss), GG7H_D(gate_miss), GG7H_D(cgate_miss), GG7H_D(diag_miss));
#undef GG7H_D
    GG_CHECK(limdd_lim_generation() == g0, "%s: a collection ran in the operation", what);
    H->rows[op]++;
    H->misses[op] += miss;
    H->entries += E;
}

static int
gg7h_session(const lgs_session_t *S)
{
    gg7h_run_t *H = (gg7h_run_t *)S->ctx;
    const uint32_t n = S->n;
    char gs[24];
    gg_group_str((gg_group_t){ S->k, S->q, S->x }, gs, sizeof(gs));
    LIMDD st[LGO5_STATES];
    uint32_t ns = 0;
    for (uint32_t s = 0; s < LGO5_STATES; s++) {
        bool ok = false;
        lgo_cx v[GG_DIM];
        st[ns] = gg_corpus_state((lgo5_state_t)s, n, S->q, lgs_mix(GG_SEED ^ 0x6777 ^ s), v, &ok);
        if (!ok) continue;
        limdd_refs_pushptr(&st[ns]);
        ns++;
    }
    test_assert(ns >= 2);
    for (uint32_t s = 0; s < ns; s++) {
        char what[160];
        const LIMDD e = st[s], f = st[(s + 1) % ns];
#define GG7H_WHAT(k, a) snprintf(what, sizeof(what), "gg7 hook rows %s %s n=%u %u worker(s), state %u: %s %u", gs, gg_backend_name(S->backend), n, S->workers, s, gg7h_names[k], a)
        GG7H_WHAT(GG7H_PLUS, s);
        gg7h_row(S, H, GG7H_PLUS, e, f, 0, what);
        GG7H_WHAT(GG7H_GATE, 0u);
        gg7h_row(S, H, GG7H_GATE, e, f, 0, what);
        GG7H_WHAT(GG7H_GATE, n - 1);
        gg7h_row(S, H, GG7H_GATE, e, f, n - 1, what);
        GG7H_WHAT(GG7H_RESTRICT, n - 1);
        gg7h_row(S, H, GG7H_RESTRICT, e, f, n - 1, what);
        GG7H_WHAT(GG7H_CGATE, n - 1);
        gg7h_row(S, H, GG7H_CGATE, e, f, n - 1, what);
        for (uint32_t b = 0; b < 2; b++) {
            GG7H_WHAT(GG7H_PROJECT, b);
            gg7h_row(S, H, GG7H_PROJECT, e, f, b, what);
        }
#undef GG7H_WHAT
    }
    limdd_refs_popptr(ns);
    return 0;
}

static int
gg7_hook_rows(void)
{
    static const struct {
        gg_group_t g;
        int backend;
    } sess[3] = { { GG_GX(0, 2), QISQ2_MAP }, { GG_GD(1, 4), COMP_HASHMAP }, { GG_GX(2, 2), QISQ2_MAP } };
    static const unsigned workers[2] = { 1, 2 };
    gg7h_run_t H;
    memset(&H, 0, sizeof(H));
    for (int i = 0; i < 3; i++)
        for (int w = 0; w < 2; w++)
            if (gg_session(4, sess[i].g, sess[i].backend, false, workers[w], 14, gg7h_session, &H)) return 1;
    for (int k = 0; k < GG7H_KINDS; k++)
        GG_CHECK(H.rows[k] > 0 && H.misses[k] > 0, "gg7 hook rows: %s computed no entry in its %" PRIu64 " rows", gg7h_names[k], H.rows[k]);
    printf("gg7 hook rows in (0,2,X) and (2,2,X) on qisq2 and (1,4) on complex, n=4, at 1 and 2 workers: every = 2^63, each operation's hook calls"
           " against its tasks' entries (1 + hoist + 2 plus_miss + 2 gate_miss + cgate_miss): plus %" PRIu64 " rows, h %" PRIu64 ", restrict %" PRIu64
           ", ch %" PRIu64 ", project %" PRIu64 "; counts info: their misses %" PRIu64 ", %" PRIu64 ", %" PRIu64 ", %" PRIu64 ", %" PRIu64 " and %" PRIu64
           " hook calls; %" PRIu64 " checks, %" PRIu64 " failed\n",
           H.rows[GG7H_PLUS], H.rows[GG7H_GATE], H.rows[GG7H_RESTRICT], H.rows[GG7H_CGATE], H.rows[GG7H_PROJECT], H.misses[GG7H_PLUS], H.misses[GG7H_GATE],
           H.misses[GG7H_RESTRICT], H.misses[GG7H_CGATE], H.misses[GG7H_PROJECT], H.entries, gg_checks, gg_failed);
    return 0;
}

/* --- The remap rows ------------------------------------------------------------------------------------- */

typedef struct {
    const char *gate;
    int backend;
    uint32_t probe_e;      /* the design's probe's E; 0 for a row it had not */
    bool dry;
    uint64_t every;
    /* what a session made */
    uint64_t entries, collections, fills;
    uint64_t size_before, size_after;
    uint32_t watched, moved;   /* the gate table entries the row's gate reads, and how many the remap gave a new index */
    double dist;
} gg7_row_t;

/* The amplitude y + 1 at index y, as a weight of the session (an integer: exact on qisq2). */
static EVBDD_WGT
gg7_amp(uint64_t y, void *ctx)
{
    (void)ctx;
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) return qisq2_lookup((long)(y + 1), 1, 0, 1, 0, 1, 0, 1);
    return complex_lookup((double)(y + 1), 0.0);
}

/* A weight no label holds, made to fill the table (gc3's way): a + b sqrt 2 on exact weights, a random value on floats. */
static void
gg7_junk_weight(lgo5_rng_t *rng)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        const long a = (long)lgo5_below(rng, 2000000) - 1000000, b = (long)lgo5_below(rng, 2000000) + 1;
        (void)qisq2_lookup(a, 1, b, 1, 0, 1, 0, 1);
    } else {
        (void)complex_lookup(0.25 + lgo5_uniform(rng), lgo5_uniform(rng));
    }
}

/* Fills the weight table until the collector's estimate is past half of it, so that the next collection remaps it. */
static uint64_t
gg7_fill_weights(uint64_t seed)
{
    lgo5_rng_t rng = lgo5_rng(seed);
    uint64_t fills = 0;
    const uint64_t size = sylvan_get_edge_weight_table_size();
    while (wgt_table_entries_estimate() <= size / 2) {
        gg7_junk_weight(&rng);
        fills++;
        test_assert(fills < size);
    }
    return fills;
}

/* The gate table entries a row's gate reads, whose index the remap must move: T's w1 for ct, H's two values for ch, none for cp(3,1). */
static uint32_t
gg7_watched(const char *gate, EVBDD_WGT *w)
{
    if (strcmp(gate, "ct") == 0) {
        w[0] = (EVBDD_WGT)gates[GATEID_T][3];
        return 1;
    }
    if (strcmp(gate, "ch") == 0) {
        w[0] = (EVBDD_WGT)gates[GATEID_H][0];
        w[1] = (EVBDD_WGT)gates[GATEID_H][3];
        return 2;
    }
    return 0;
}

static int
gg7_session(const lgs_session_t *S)
{
    gg7_row_t *R = (gg7_row_t *)S->ctx;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const lgo5_gate_t *g = lgo5_gate_named(R->gate);
    test_assert(g != NULL && g->nq == 2);
    static const uint32_t qs[2] = { 0, 2 };
    LIMDD e = glimdd_from_amps(gg7_amp, NULL);
    limdd_protect(&e);
    lgo_cx v[GG_DIM], now[GG_DIM];
    memset(v, 0, sizeof(v));
    gg_amps(e, n, v);
    for (uint64_t y = 0; y < N; y++) test_assert(fabs(v[y].re - (double)(y + 1)) < 1e-12 && v[y].im == 0);
    test_assert(lgo5_apply_cx(g, qs, n, v));
    R->size_before = sylvan_get_edge_weight_table_size();
    R->fills = gg7_fill_weights(GG_SEED ^ 0x6737 ^ R->every);
    test_assert(sylvan_get_edge_weight_table_size() == R->size_before);
    EVBDD_WGT before[2] = { 0, 0 }, after[2] = { 0, 0 };
    R->watched = gg7_watched(R->gate, before);
    const uint64_t g0 = limdd_lim_generation(), h0 = gg_hook_calls();
    alarm(gg_alarm_for(S->workers));
    gg_hook_on(R->every);
    uint32_t c = 0;
    LIMDD r = gg_gate(S, e, g, qs, &c);
    gg_hook_off();
    alarm(0);
    limdd_refs_pushptr(&r);
    R->collections = limdd_lim_generation() - g0;
    R->entries = gg_hook_calls() - h0;
    R->size_after = sylvan_get_edge_weight_table_size();
    (void)gg7_watched(R->gate, after);
    R->moved = 0;
    for (uint32_t k = 0; k < R->watched; k++) R->moved += after[k] != before[k];
    gg_amps(r, n, now);
    R->dist = gg_amp_dist(now, v, N);
    limdd_refs_popptr(1);
    limdd_unprotect(&e);
    return 0;
}

static int
gg7(void)
{
    gg_count_reset();
    if (getenv("LIMDD_NO_WGT_GC") != NULL) {
        fprintf(stderr, "gg7: LIMDD_NO_WGT_GC is set, so the collector does not remap the weights, which gg7 must see\n");
        return 1;
    }
    if (gg7_hook_rows()) return 1;
    static const struct {
        const char *gate;
        int backend;
        uint32_t probe_e;
    } rows[5] = { { "ct", QISQ2_MAP, 7 }, { "ct", COMP_HASHMAP, 4 }, { "cp(3,1)", COMP_HASHMAP, 4 }, { "ch", QISQ2_MAP, 0 }, { "ch", COMP_HASHMAP, 0 } };
    static const gg_group_t g = GG_GX(0, 8);
    for (int i = 0; i < 5; i++) {
        gg7_row_t R;
        memset(&R, 0, sizeof(R));
        R.gate = rows[i].gate;
        R.backend = rows[i].backend;
        R.dry = true;
        R.every = UINT64_C(1) << 63;
        lgs_session_t S = lgs_session_of(3, g.k, g.q, R.backend, gg7_session);
        S.x = g.x;
        S.workers = 1;
        S.ctx = &R;
        S.wgt = (size_t)1 << 14;
        S.wgt_max = (size_t)1 << 15;
        if (lgs_session_run(&S)) return 1;
        const uint64_t E = R.entries;
        GG_CHECK(R.collections == 0 && E > 0, "gg7 %s on %s: the dry run made %" PRIu64 " collections in %" PRIu64 " task entries", R.gate,
                 gg_backend_name(R.backend), R.collections, E);
        GG_CHECK(R.dist <= 1e-9, "gg7 %s on %s: the dry run's amplitudes lie %.3g from the double reference", R.gate, gg_backend_name(R.backend), R.dist);
        uint64_t remapped = 0, worst_collections = 0, moved = 0;
        for (uint64_t j = 1; j <= E; j++) {
            R.dry = false;
            R.every = j;
            if (lgs_session_run(&S)) return 1;
            /* One worker, whose block is fresh in the session: a collection at every j-th task entry of the gate, the first (the remap) at entry j. */
            GG_CHECK(R.collections > 0 && R.entries >= j && R.collections == R.entries / j,
                     "gg7 %s on %s, every = %" PRIu64 ": %" PRIu64 " collections inside the gate in its %" PRIu64 " task entries", R.gate,
                     gg_backend_name(R.backend), j, R.collections, R.entries);
            GG_CHECK(R.size_before == (UINT64_C(1) << 14) && R.size_after == (UINT64_C(1) << 15),
                     "gg7 %s on %s, every = %" PRIu64 ": the weight table %" PRIu64 " after %" PRIu64 ", not doubled", R.gate, gg_backend_name(R.backend), j,
                     R.size_after, R.size_before);
            GG_CHECK(R.watched == 0 || R.moved > 0,
                     "gg7 %s on %s, every = %" PRIu64 ": the remap gave none of the %u gate table entries the gate reads a new index", R.gate,
                     gg_backend_name(R.backend), j, R.watched);
            GG_CHECK(R.dist <= 1e-9, "gg7 %s on %s, every = %" PRIu64 " (the remap at task entry %" PRIu64 "): the amplitudes lie %.3g from the double reference",
                     R.gate, gg_backend_name(R.backend), j, j, R.dist);
            remapped += R.size_after == 2 * R.size_before;
            moved += R.moved;
            worst_collections = R.collections > worst_collections ? R.collections : worst_collections;
        }
        char probe[48];
        if (rows[i].probe_e != 0) snprintf(probe, sizeof(probe), "the design's probe: %u", rows[i].probe_e);
        else snprintf(probe, sizeof(probe), "not in the design's probe");
        printf("gg7 %s on (0,2) on %s, (0,8,X) n=3: the dry run gives E = %" PRIu64 " task entries (%s); %" PRIu64 " rows, every = 1 to E,"
               " each with the table filled past half, a collection inside the gate, the table doubled to 2^15 and %s, the"
               " amplitudes within 1e-9 of the double reference (%" PRIu64 " rows remapped, %" PRIu64 " entries moved); counts info: at most %" PRIu64
               " collections in a row; %" PRIu64 " checks, %" PRIu64 " failed\n",
               R.gate, gg_backend_name(R.backend), E, probe, E,
               R.watched == 0 ? "its w1 looked up at its use" : "a gate table entry the gate reads given a new index", remapped, moved, worst_collections,
               gg_checks, gg_failed);
    }
    return gg_failed != 0;
}

/* The part of this name, if GLIMDD_TEST_PARTS names it, after a line that says it begins (so that a stop by a signal names its part). */
static int
gg_run(const char *name, int (*fn)(void))
{
    if (!lgs_part(name)) return 0;
    printf("%s: begins\n", name);
    return fn();
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_opsgc")) return 1;
    if (gg_run("gg7", gg7)) return 1;
    if (gg_run("gg5", gg5)) return 1;
    if (gg_run("gg1", gg1)) return 1;
    if (gg_run("gg2", gg2)) return 1;
    if (gg_run("gg6", gg6)) return 1;
    if (gg_run("gg3", gg3)) return 1;
    if (gg_run("gg4", gg4)) return 1;
    printf("test_limdd_gen_opsgc: parts GG1 to GG7 of design 6.1, step V9\n");
    return 0;
}
