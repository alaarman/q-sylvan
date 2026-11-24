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
 * The gates and operations of the generalised LIMDD (qsylvan_glimdd_gates.h, _arith.h; milestone M5,
 * design_m5.md 6.1): membership and hoisting, root labels, the recursions, plus, scale, project,
 * restrict, measurement and sampling, on every backend, against dense vectors and the canonical builds
 * of the results (limdd_gen_oracle_m5.h, 6.3).
 *
 * The parts are design 6.1's OP0 to OP13; they join at steps V1 to V7 (design 7), and each part's
 * header names the statements of the note's sec:gates it asserts (6.1's map). Steps V1 and V2 have:
 *   op0   the group's table and M5's counter blocks (no statement of the note);
 *   op1   GL against the decoder of each gate's matrix, the snap, the phases of the gate ids, the codes,
 *         and SG against dense matrices (lem:member, cor:member, lem:hoist, exa:components);
 *   op2   (V2) every gate of the catalogue that is a label of the group, as a root label, on every
 *         placement and corpus state, and the scalar case (cor:gate-root, and rem:gate-cost's "the
 *         reduction is needed");
 *   op5   (V2) its scale rows (cor:gate-root's scalar case) and its basis-state rows;
 *   op10  design 1.3's rows, a session each: the Y row (V1; cor:member (iii)), and at V2 the T row's and
 *         the CCZ row's root halves (cor:member (i), cor:gate-root; the T row also rem:gate-cost) and
 *         the X-after-CZ row (exa:x-root).
 * Every row of op2, op5 and op10 runs on qisq2 where q divides 8 (the gates flagged exact), on complex
 * weights and on complex weights with L2 at n <= 4, its result through the canonicity oracle of its
 * backend (design 6.3, OP8; ops_oracle).
 *
 * Until the dispatch lands (V5) a test reaches a gate through the step's own entries (design 7, "Before
 * the dispatch"): at V2 by glimdd_gate_label on each of the gate's descriptors and glimdd_apply_label on
 * each label (ops_apply), the scalar of rz first by glimdd_scale.
 *
 * Comparisons (design 6.3): edges and labels are compared by handle only within one session, with no
 * collection in it (no part collects but op0's hook rows, which compare nothing across them; every session
 * of op1, op2, op5 and op10 asserts limdd_lim_generation() unchanged across its rows), and a label on floats
 * only by its group part's handle and its scalar's value (ops_lim_same); on qisq2 a result is compared by
 * edge with glimdd_from_amps of its dense vector; on floats, with
 * and without L2, by amplitudes against the double reference (design 4.5's rule) and by counts, besides
 * the result's own amplitudes rebuilt in its session and skip normal form at level 0. Everything else is
 * dense matrices of doubles, read from labels within their session, and counts. Nothing is compared
 * across sessions or worker counts but what the parts print, which is counts; the float oracle's
 * informational numbers (the largest drift ratio, the rows whose counts differ from the dense build's,
 * the own builds that gave the result's edge) follow the weight table's merging and are printed apart,
 * after "float info:".
 *
 * GLIMDD_TEST_WORKERS (1 to 8), GLIMDD_TEST_PARTS (op0, op1, op2, op5, op10) and GLIMDD_TEST_SCALE=full
 * (op2 and op5 up to n = 8) as design 6's conventions say.
 */

#include <inttypes.h>
#include <math.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "qsylvan_gates.h"
#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_gates.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_inspect.h"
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

/* The seed of every draw; each session starts its own generator from it and the session's group. */
#define OPS_SEED UINT64_C(20261123)

/* --- Counted checks ------------------------------------------------------------------------------ */

/* A part's checks and failures; a part prints both and fails if any check did. The first failures are printed. */
static uint64_t ops_checks, ops_failed;

#define OPS_CHECK(cond, ...)                                                                           \
    do {                                                                                               \
        ops_checks++;                                                                                  \
        if (!(cond)) {                                                                                 \
            if (ops_failed < 20) {                                                                     \
                fprintf(stderr, "test_limdd_gen_ops: FAIL: ");                                         \
                fprintf(stderr, __VA_ARGS__);                                                          \
                fputc('\n', stderr);                                                                   \
            }                                                                                          \
            ops_failed++;                                                                              \
        }                                                                                              \
    } while (0)

static void
ops_count_reset(void)
{
    ops_checks = 0;
    ops_failed = 0;
}

/* --- Forked children, for the rows that stop the run ------------------------------------------------- */

#ifdef TEST_ASAN
/*
 * A child that stops leaves what it holds; it leaves before LeakSanitizer's own exit handler can call that a leak.
 * So under ASan every exit() of a child reads as status 1, whatever status it named, as in M2's module test: there
 * the status tells only an exit() from a return of the body (status 0) or a signal, and the message half of a row
 * is what names the stop. The builds without ASan see the real status.
 */
static void
child_leave(void)
{
    _exit(1);
}
#endif

static char child_said[4096];

/*
 * body(arg) in a forked child with its stderr captured: it must exit with status 1 and say text. Off Lace
 * only, as a fork copies one thread; a body that needs a session starts one of its own in the child
 * (ops_child_session).
 */
static int
child_stops(void (*body)(const void *), const void *arg, const char *text, const char *what)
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
    const bool ok = WIFEXITED(st) && WEXITSTATUS(st) == 1 && strstr(child_said, text) != NULL;
    OPS_CHECK(ok, "%s: wanted exit status 1 saying \"%s\"; wait status %d, it said: %s", what, text, st, child_said);
    return 0;
}

/* --- Labels read back as dense matrices ----------------------------------------------------------- */

/* The sessions of these parts have at most 8 qubits, so an X-part and a digit's set are masks of one word. */
#define OPS_MAX_N 8
#define OPS_MAX_DIGITS 255

/* A label as the test reads it: lambda D(d) X^x, each digit on a set given as a mask of qubits (bit j: qubit j). */
typedef struct {
    uint64_t x;
    uint32_t nd;
    uint64_t set[OPS_MAX_DIGITS];
    uint32_t dig[OPS_MAX_DIGITS];
    lgo_cx mu;
} ops_lim_t;

/* Reads l with glimdd_lim_decode, in a frame of its own; 1 if it has a qubit outside the first OPS_MAX_N. */
static int
ops_lim_read(LIMDD_LIM l, ops_lim_t *r)
{
    memset(r, 0, sizeof(*r));
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_sparse_t D;
    glimdd_lim_decode(l, &D);
    test_assert(D.n <= OPS_MAX_DIGITS);
    for (uint32_t w = 1; w < LIMDD_PAULI_WORDS; w++) test_assert(D.x.w[w] == 0);
    test_assert((D.x.w[0] >> OPS_MAX_N) == 0);
    r->x = D.x.w[0];
    r->nd = D.n;
    for (uint32_t e = 0; e < D.n; e++) {
        glimdd_set_t s;
        glimdd_skey_set(D.key[e], &s);
        uint64_t mask = 0;
        for (uint32_t i = 0; i < s.r; i++) {
            test_assert(s.a[i] < OPS_MAX_N);
            mask |= UINT64_C(1) << s.a[i];
        }
        r->set[e] = mask;
        r->dig[e] = D.dig[e];
    }
    test_assert(glimdd_scratch_depth() == f.depth + 1);
    glimdd_scratch_close(f);
    const complex_t c = weight_as_complex(glimdd_lim_weight(l));
    r->mu = lgo_c((double)c.r, (double)c.i);
    return 0;
}

/* The diagonal entry of row y of a read label: lambda w_q^(the digits whose sets lie in y). */
static lgo_cx
ops_lim_diag(const ops_lim_t *r, uint64_t y, uint32_t q)
{
    uint64_t e = 0;
    for (uint32_t i = 0; i < r->nd; i++)
        if ((y & r->set[i]) == r->set[i]) e += r->dig[i];
    return lgo_cmul(r->mu, lgo_omega((long)q, (long)(e % q)));
}

/*
 * Whether the read label acts on the qubits qs[0 .. nq - 1] only and is the matrix M (lgo5_matrix's layout:
 * bit i of an index for qs[i]) times mu, within tol: row r has its one entry in column r ^ x.
 */
static bool
ops_lim_is_matrix(const ops_lim_t *r, uint32_t q, const uint32_t *qs, uint32_t nq, const lgo_cx *M, lgo_cx mu, double tol)
{
    uint64_t on = 0;
    for (uint32_t i = 0; i < nq; i++) on |= UINT64_C(1) << qs[i];
    if ((r->x & ~on) != 0) return false;
    for (uint32_t i = 0; i < r->nd; i++)
        if ((r->set[i] & ~on) != 0) return false;
    const uint32_t dim = UINT32_C(1) << nq;
    uint32_t xl = 0;
    for (uint32_t i = 0; i < nq; i++)
        if ((r->x >> qs[i]) & 1) xl |= UINT32_C(1) << i;
    for (uint32_t row = 0; row < dim; row++) {
        const lgo_cx d = lgo_cmul(mu, ops_lim_diag(r, lgo5_spread(0, row, qs, nq), q));
        for (uint32_t c = 0; c < dim; c++) {
            const lgo_cx want = c == (row ^ xl) ? d : lgo_c(0, 0);
            if (lgo_cabs(lgo_csub(want, M[(size_t)row * dim + c])) > tol) return false;
        }
    }
    return true;
}

/*
 * Whether two weights of a session are the same scalar (design 6.3): by index on exact weights, which the table
 * holds once each; on floats by value, within 1e-12 of b's modulus or of 1, as a float scalar is a rounded
 * number whose index follows the table's merging.
 */
static bool
ops_wgt_same(bool exact, EVBDD_WGT a, EVBDD_WGT b)
{
    if (exact || a == b) return a == b;
    const complex_t x = weight_as_complex(a), y = weight_as_complex(b);
    const double dr = (double)x.r - (double)y.r, di = (double)x.i - (double)y.i;
    return sqrt(dr * dr + di * di) <= 1e-12 * fmax(1.0, sqrt((double)y.r * (double)y.r + (double)y.i * (double)y.i));
}

/*
 * Whether two labels of a session are the same LIM (design 6.3): by handle on exact weights; on floats the group
 * parts by handle (an X-part and digits are integers, interned once each) and the scalars by ops_wgt_same. The
 * zero map only equals itself.
 */
static bool
ops_lim_same(bool exact, LIMDD_LIM a, LIMDD_LIM b)
{
    if (exact || a == b) return a == b;
    if (a == LIMDD_LIM_ZERO || b == LIMDD_LIM_ZERO) return false;
    return glimdd_lim_body(a) == glimdd_lim_body(b) && ops_wgt_same(false, glimdd_lim_weight(a), glimdd_lim_weight(b));
}

/* --- Sessions --------------------------------------------------------------------------------------- */

/* A group of the parts, and the backend it runs on. */
typedef struct {
    uint32_t k, q;
    bool x;
} ops_group_t;

/* OP1's groups: design 6.2's grid and the five of design 1.1's check; OPS_GX(k, q) is G(k, q, X), OPS_GD(k, q) is G(k, q). */
#define OPS_GX(k, q) { k, q, true }
#define OPS_GD(k, q) { k, q, false }
static const ops_group_t op1_groups[] = {
    OPS_GX(0, 2), OPS_GX(0, 4),  OPS_GX(0, 8),  OPS_GD(1, 4), OPS_GX(1, 4), OPS_GX(1, 8), OPS_GD(0, 1), OPS_GX(0, 1),
    OPS_GD(0, 2), OPS_GX(2, 2),  OPS_GX(0, 3),  OPS_GD(0, 6), OPS_GD(1, 16), OPS_GX(3, 2), OPS_GX(0, 16),
};

#define OP1_GROUPS (sizeof(op1_groups) / sizeof(op1_groups[0]))

static const char *
ops_backend_name(int backend)
{
    return backend == QISQ2_MAP ? "qisq2" : "complex";
}

/* One session of G(k, q[, X]) on n qubits and the backend, running fn on a worker with ctx. */
static int
ops_session(uint32_t n, ops_group_t g, int backend, int (*fn)(const lgs_session_t *), void *ctx)
{
    lgs_session_t S = lgs_session_of(n, g.k, g.q, backend, fn);
    S.x = g.x;
    S.ctx = ctx;
    S.seed = OPS_SEED ^ ((uint64_t)g.k << 40 | (uint64_t)g.q << 8 | (uint64_t)g.x << 4 | (uint64_t)(backend == QISQ2_MAP));
    return lgs_session_run(&S);
}

/* A stop that needs a session: in a forked child, a session of its own (on 1 worker) whose fn makes the call that stops. */
typedef struct {
    uint32_t n;
    ops_group_t g;
    int backend;
    int (*fn)(const lgs_session_t *);
} ops_child_t;

static void
ops_child_session(const void *arg)
{
    const ops_child_t *c = (const ops_child_t *)arg;
    lgs_session_t S = lgs_session_of(c->n, c->g.k, c->g.q, c->backend, c->fn);
    S.x = c->g.x;
    S.workers = 1;
    (void)lgs_session_run(&S);
}

/* ======================================================================================================
 * OP0 (step V1; design 6.1, 5.1, D258). Asserts no statement of the note.
 *   table     in both families, the group's gate_label and split_gate are M5's functions and cofactors NULL.
 *   counters  at 1 and 4 workers, twice with Lace started anew, two sessions in a row on the same workers:
 *             M5's counters read 0 before any count, and after every worker has counted hoist once through
 *             glimdd_split_gate they read that, the rest 0; a read changes nothing; after a session's quit no
 *             worker has a block. Each worker first frees a chunk of the block's size and alignment that it
 *             filled with nonzero bytes, so that an allocator which hands that chunk back unzeroed shows a
 *             block that is not zeroed (macOS zeroes a freed chunk, so there it cannot). Off Lace the caller's
 *             own block is read and freed by the quit.
 *   hook      (labels-fix) in the same sessions, the test hook of design 5.4 and its word: the word, set to 5
 *             before every Lace start and before every session's quit, is 0 after each session's init; then
 *             in a session of its own on the same workers, the hook at every = 0 makes no block, and at every
 *             = 3 seven calls on the calling worker count 7 in its block's gc_hook and collect twice (the
 *             generation of the labels moves by 2), M5's counters still 0. The part sets the word back to 0.
 *   lines     at 4 workers, rounds of a quit and a first count on every worker, round r holding r plain
 *             blocks of the block's size before the count and one after: every block on a line of
 *             SYLVAN_SHARING_PAD bytes and sharing none with another worker's block or a plain block (fails
 *             if glimdd_gblock_make takes its block from malloc, design 6.7).
 * ====================================================================================================== */

#define OP0_MAX_WORKERS 8
#define OP0_ROUNDS 8
#define OP0_LINE_WORKERS 4

static uintptr_t op0_block[OP0_MAX_WORKERS];
static _Atomic(uint32_t) op0_bad;
static lgs_mark_t op0_go, op0_done[OP0_MAX_WORKERS];
static void *op0_plain[OP0_MAX_WORKERS][OP0_ROUNDS + 1];

/* The label every worker splits, X on qubit 2 against a gate on qubit 0: outer is that flip, so hoist counts. */
static LIMDD_LIM op0_label;

static int
op0_table_session(const lgs_session_t *S)
{
    const limdd_group_t *const g = limdd_group;
    OPS_CHECK(g->gate_label == glimdd_gate_label, "op0: gate_label is not glimdd_gate_label (X %d)", (int)S->x);
    OPS_CHECK(g->split_gate == glimdd_split_gate, "op0: split_gate is not glimdd_split_gate (X %d)", (int)S->x);
    OPS_CHECK(g->cofactors == NULL, "op0: cofactors is set (X %d)", (int)S->x);
    OPS_CHECK(limdd_group_pauli.gate_label == NULL && limdd_group_pauli.split_gate == NULL, "op0: the Pauli group's entries are set");
    return 0;
}

/* The part's session again on the same workers: its quit, and a new init of the same spec. */
static void
op0_session_again(const lgs_session_t *S)
{
    handoff_all();
    limdd_nodes_quit();
    const limdd_group_spec_t spec = { .k = S->k, .q = S->q, .x = S->x };
    limdd_nodes_init_with(glimdd_group(spec), S->n, S->node_t, S->body_t, S->lim_t, S->stab_t);
    handoff_all();
}

/* M5's counters as glimdd_gstats_read sums them, against hoist and 0 elsewhere. */
static void
op0_expect(uint64_t hoist, const char *when)
{
    glimdd_gstats_t s, want;
    memset(&s, 0, sizeof(s));
    memset(&want, 0, sizeof(want));
    want.hoist = hoist;
    glimdd_gstats_read(&s);
#define OP0_FIELD(f) OPS_CHECK(s.f == want.f, "op0: %s: counter %s reads %" PRIu64 ", not %" PRIu64, when, #f, s.f, want.f);
    GLIMDD_GSTATS_FIELDS(OP0_FIELD)
#undef OP0_FIELD
}

/* Each worker splits op0_label once: hoist counts once on it, in a block made at that count if it had none. */
VOID_TASK_1(op0_count_task, int, held)
{
    lgs_mark_take(&op0_go);
    const unsigned me = (unsigned)LACE_WORKER_ID;
    if (me >= OP0_MAX_WORKERS) {
        atomic_fetch_add(&op0_bad, 1);
        return;
    }
    for (int i = 0; i < held; i++) op0_plain[me][i] = malloc(sizeof(glimdd_gblock_t));
    if (held < 0) {
        /* A dirty chunk of the block's padded size and alignment, freed just before the block is made. */
        const size_t padded = (sizeof(glimdd_gblock_t) + SYLVAN_SHARING_PAD - 1) / SYLVAN_SHARING_PAD * SYLVAN_SHARING_PAD;
        void *dirty = aligned_alloc(SYLVAN_SHARING_PAD, padded);
        if (dirty == NULL) atomic_fetch_add(&op0_bad, 1);
        else memset(dirty, 0xa5, padded);
        free(dirty);
    }
    const uint32_t gate_qubit = 0;
    LIMDD_LIM inner = 0;
    const LIMDD_LIM outer = glimdd_split_gate(op0_label, &gate_qubit, 1, false, &inner);
    if (outer != op0_label || inner != LIMDD_LIM_IDENTITY) atomic_fetch_add(&op0_bad, 1);
    op0_block[me] = (uintptr_t)glimdd_gtls_block;
    if (held >= 0) op0_plain[me][held] = malloc(sizeof(glimdd_gblock_t));
    lgs_mark_give(&op0_done[me]);
}

VOID_TASK_1(op0_free_task, int, held)
{
    lgs_mark_take(&op0_go);
    const unsigned me = (unsigned)LACE_WORKER_ID;
    if (me >= OP0_MAX_WORKERS) return;
    for (int i = 0; i <= held; i++) {
        free(op0_plain[me][i]);
        op0_plain[me][i] = NULL;
    }
    lgs_mark_give(&op0_done[me]);
}

/* After a session's quit no worker has a block. */
VOID_TASK_1(op0_cleared_task, int, unused)
{
    (void)unused;
    if (glimdd_gtls_block != NULL) atomic_fetch_add(&op0_bad, 1);
}

/* The label of the part, made anew in every session (a session's labels end with it). */
static void
op0_make_label(void)
{
    op0_label = glimdd_lim_flip_at(2);
    handoff_all();
}

/* The hook's word after a session's init: 0 (design 5.4), whatever it was before. */
static void
op0_word_zero(const char *when)
{
    const uint64_t every = glimdd_gates_gc_line.every;
    OPS_CHECK(every == 0, "op0: %s: the hook's word reads %" PRIu64 ", not 0", when, every);
}

/*
 * One call of the hook on the calling worker, between operations (RUN from a worker runs the task there, at once);
 * a collection inside it is handed off as a part's.
 */
static void
op0_hook_call(void)
{
    handoff_all();
    RUN(glimdd_gates_gc_hook);
    handoff_all();
}

/*
 * The hook in a session of its own on the same workers: at every = 0 it returns before anything, and at every = 3
 * the calling worker's calls count in its block and collect at the third and the sixth. Nothing is held across the
 * collections: the session's labels are made anew after them.
 */
static void
op0_hook_rows(const lgs_session_t *S)
{
    glimdd_gates_gc_line.every = 5;
    op0_session_again(S);
    op0_word_zero("the hook's session, after its init");
    op0_hook_call();
    OPS_CHECK(glimdd_gtls_block == NULL, "op0: the hook made a block with its word 0");
    const uint64_t g0 = limdd_lim_generation();
    glimdd_gates_gc_line.every = 3;
    for (int i = 0; i < 7; i++) op0_hook_call();
    glimdd_gates_gc_line.every = 0;
    const uint64_t g1 = limdd_lim_generation();
    const uint64_t calls = glimdd_gtls_block != NULL ? glimdd_gtls_block->gc_hook : 0;
    OPS_CHECK(calls == 7, "op0: 7 calls of the hook at every = 3 counted %" PRIu64 " in the block", calls);
    OPS_CHECK(g1 - g0 == 2, "op0: 7 calls of the hook at every = 3 made %" PRIu64 " collections, not 2", g1 - g0);
    op0_expect(0, "after the hook's calls");
}

static int
op0_counters_session(const lgs_session_t *S)
{
    const unsigned w = lace_workers();
    test_assert(w == S->workers && w <= OP0_MAX_WORKERS);
    for (int session = 0; session < 2; session++) {
        if (session == 1) {
            glimdd_gates_gc_line.every = 5;
            op0_session_again(S);
            atomic_store(&op0_bad, 0);
            TOGETHER(op0_cleared_task, 0);
            OPS_CHECK(atomic_load(&op0_bad) == 0, "op0: a worker keeps its M5 block after the quit");
        }
        op0_word_zero(session == 0 ? "a session after Lace's start" : "the next session on the same workers");
        op0_expect(0, session == 0 ? "a session, before any count" : "the next session, before any count");
        op0_make_label();
        memset(op0_block, 0, sizeof(op0_block));
        atomic_store(&op0_bad, 0);
        lgs_mark_give(&op0_go);
        TOGETHER(op0_count_task, -1);
        for (unsigned i = 0; i < w; i++) lgs_mark_take(&op0_done[i]);
        OPS_CHECK(atomic_load(&op0_bad) == 0, "op0: a worker's split of X_2 against qubit 0 is not (X_2, I)");
        op0_expect(w, "after a count on every worker");
        for (unsigned i = 0; i < w; i++) OPS_CHECK(op0_block[i] != 0, "op0: worker %u has no block after its count", i);
        op0_expect(w, "read again");
    }
    op0_hook_rows(S);
    return 0;
}

/* Whether the bytes [a, a + n) and [b, b + m) touch a common line. */
static bool
op0_share_line(uintptr_t a, size_t n, uintptr_t b, size_t m)
{
    const uintptr_t pad = SYLVAN_SHARING_PAD;
    return !((a + n - 1) / pad < b / pad || (b + m - 1) / pad < a / pad);
}

static int
op0_lines_check(unsigned w, int held, int round)
{
    const size_t size = sizeof(glimdd_gblock_t);
    for (unsigned a = 0; a < w; a++) {
        test_assert(op0_block[a] != 0);
        OPS_CHECK(op0_block[a] % SYLVAN_SHARING_PAD == 0, "op0: round %d: worker %u's block at %#" PRIxPTR " is not on a line of %d bytes",
                  round, a, op0_block[a], (int)SYLVAN_SHARING_PAD);
        for (unsigned b = 0; b < w; b++) {
            if (b != a)
                OPS_CHECK(!op0_share_line(op0_block[a], size, op0_block[b], size), "op0: round %d: the blocks of workers %u and %u share a line",
                          round, a, b);
            for (int i = 0; i <= held; i++) {
                test_assert(op0_plain[b][i] != NULL);
                OPS_CHECK(!op0_share_line(op0_block[a], size, (uintptr_t)op0_plain[b][i], size),
                          "op0: round %d: worker %u's block shares a line with a plain block of worker %u (%s)", round, a, b,
                          i == held ? "made after it" : "made before it");
            }
        }
    }
    return 0;
}

static int
op0_lines_session(const lgs_session_t *S)
{
    const unsigned w = lace_workers();
    test_assert(w == OP0_LINE_WORKERS);
    for (int round = 0; round < OP0_ROUNDS; round++) {
        if (round > 0) op0_session_again(S);
        op0_make_label();
        memset(op0_block, 0, sizeof(op0_block));
        atomic_store(&op0_bad, 0);
        lgs_mark_give(&op0_go);
        TOGETHER(op0_count_task, round);
        for (unsigned i = 0; i < w; i++) lgs_mark_take(&op0_done[i]);
        OPS_CHECK(atomic_load(&op0_bad) == 0, "op0: round %d: a worker's split is not (X_2, I)", round);
        if (op0_lines_check(w, round, round)) return 1;
        lgs_mark_give(&op0_go);
        TOGETHER(op0_free_task, round);
        for (unsigned i = 0; i < w; i++) lgs_mark_take(&op0_done[i]);
    }
    return 0;
}

static int
op0(void)
{
    /* The table, in both families. */
    ops_count_reset();
    for (int x = 0; x < 2; x++) {
        const ops_group_t g = { 1, 4, x != 0 };
        if (ops_session(3, g, QISQ2_MAP, op0_table_session, NULL)) return 1;
    }
    printf("op0: the group's table in (1,4) and (1,4,X): gate_label and split_gate M5's, cofactors NULL; %" PRIu64 " checks, %" PRIu64 " failed\n",
           ops_checks, ops_failed);
    if (ops_failed) return 1;

    /* The counters. */
    ops_count_reset();
    static const unsigned workers[] = { 1, 4 };
    for (size_t i = 0; i < sizeof(workers) / sizeof(workers[0]); i++) {
        for (int again = 0; again < 2; again++) {
            lgs_session_t S = lgs_session_of(3, 1, 4, QISQ2_MAP, op0_counters_session);
            S.x = true;
            S.workers = workers[i];
            /* Off Lace, no session open: the init of the session at Lace's start must set it back to 0. */
            glimdd_gates_gc_line.every = 5;
            if (lgs_session_run(&S)) return 1;
        }
    }
    OPS_CHECK(glimdd_gates_gc_line.every == 0, "op0: the hook's word is not 0 after the part's sessions");
    op0_expect(0, "off Lace, before any count");
    GLIMDD_GCOUNT(gate_root);
    OPS_CHECK(glimdd_gtls_block != NULL, "op0: off Lace, a count makes no block");
    glimdd_gstats_t s;
    memset(&s, 0, sizeof(s));
    glimdd_gstats_read(&s);
    OPS_CHECK(s.gate_root == 1 && s.hoist == 0, "op0: off Lace, the caller's block is not read");
    glimdd_gates_session_quit();
    OPS_CHECK(glimdd_gtls_block == NULL, "op0: off Lace, the quit leaves the caller's block");
    op0_expect(0, "off Lace, after the quit");
    printf("op0: counters at 1 and 4 workers: four sessions each, two by two on the same workers, read 0 before any count and"
           " what glimdd_split_gate counted after one; off Lace the caller's block read and freed; the hook's word 0 after every"
           " init, the hook at every = 0 making no block and at every = 3 counting 7 calls with 2 collections; %" PRIu64 " checks, %" PRIu64
           " failed\n",
           ops_checks, ops_failed);
    if (ops_failed) return 1;

    /* The lines. */
    ops_count_reset();
    lgs_session_t S = lgs_session_of(3, 1, 4, QISQ2_MAP, op0_lines_session);
    S.x = true;
    S.workers = OP0_LINE_WORKERS;
    if (lgs_session_run(&S)) return 1;
    printf("op0: lines: %d workers, %d rounds of a quit and a first count, 0 to %d plain blocks held before it and one after: every"
           " block on a line of %d bytes, none sharing one; %" PRIu64 " checks, %" PRIu64 " failed\n",
           OP0_LINE_WORKERS, OP0_ROUNDS, OP0_ROUNDS - 1, (int)SYLVAN_SHARING_PAD, ops_checks, ops_failed);
    return ops_failed ? 1 : 0;
}

/* ======================================================================================================
 * OP1 (step V1; design 6.1, 1.1, 2.2). Asserts the note's lem:member, cor:member, lem:hoist and
 * exa:components.
 *   catalogue  every gate of limdd_gen_oracle_m5.h's catalogue on every ordered placement at n = 4, in every
 *              group of OP1 on qisq2 (q dividing 8) and on complex: GL, through the descriptors the gate has
 *              (a phase; X; Y; rz as its phase and its scalar; crz as its two phases; none for a gate given
 *              by entries), gives a label iff lgo5_decode accepts the gate's matrix (lem:member), and every
 *              label it gives is that matrix, on the gate's qubits only, with scalar 1 but Y's -i (cor:member).
 *   crz        crz(2 pi j / m) for m = 1, 2, 3, 4, 6, 8 and 16 and j = 0 to 2m - 1, its control above and below its
 *              target: both phases labels iff the decoder accepts the 4 x 4 matrix, and their product that
 *              matrix (cor:member (ii), with k = 0 at theta in 2 pi Z).
 *   SG         200 random labels per session against every qubit set of 1 to 3 of the 4 qubits, as a diagonal
 *              gate and as another: outer inner = l by handle and as dense matrices; outer commutes, as dense
 *              matrices, with a random diagonal on the set, or with H on its last qubit, a random 2 x 2 matrix
 *              there and a random matrix on the whole set; inner is formula (ii)'s (its X-part x cap P; no
 *              digit for a diagonal gate, else every digit meeting P; its scalar lambda / lambda_e); outer
 *              keeps what (ii) says; splitting inner gives (I, inner); hoist counts each nontrivial outer
 *              (lem:hoist).
 *   T          T = R_8 (by glimdd_gateid_phase) is a label of G(0, q), q = 1 to 16, exactly at q = 8 and 16,
 *              as the decoder of the gate table's T says (cor:member (i), the note's issue 6).
 *   ids        glimdd_gateid_phase on every gate id: the phases I, Z, S, Sdag, T, Tdag, Rk(k) and Rk_dag(k)
 *              for k <= 16 with their (m, j), each the gate table's diag(1, w_m^j), and no other id.
 *   snap       glimdd_angle_digit's 88 rows of design 1.1 (the perturbation in x = theta q / 2 pi).
 *   codes      the gate codes of design 0.1: kinds, a phase code reduced, no two inputs of different
 *              meaning with one code (the model's MEMBER CODES), qubit lists, and the weights of each code:
 *              on qisq2 in (0,8,X), on complex in (0,8,X) and at the odd q = 3 and 1, where design 4.2's
 *              phase of order 4 is read apart from the omega table (D264 (a); labels-fix).
 *   components the note's exa:components, its group being (1,2,X).
 *   stops      GL's and glimdd_qlist's stops on a qubit named twice and on more than 4 qubits; and (labels-fix)
 *              every other check of a gate's arguments (D262) and design 4.1's stop on qisq2, each in a child.
 * ====================================================================================================== */

#define OP1_N 4
#define OP1_LABELS 200

/* What a session of OP1 counts, for its line. */
typedef struct {
    uint64_t rows, members, nodesc;
    uint64_t crz_rows, crz_members, crz_k0_2pi;
    uint64_t splits, hoists;
} op1_tally_t;

/* The tolerance of a dense comparison: the matrices are made of a few products of unit-modulus doubles. */
#define OP1_TOL 1e-9

/* Every ordered placement of nq distinct qubits of n, by index: the next one, false after the last. */
static bool
op1_next_placement(uint32_t *qs, uint32_t nq, uint32_t n)
{
    for (;;) {
        int i = (int)nq - 1;
        while (i >= 0 && qs[i] == n - 1) i--;
        if (i < 0) return false;
        qs[i]++;
        for (uint32_t j = (uint32_t)i + 1; j < nq; j++) qs[j] = 0;
        bool distinct = true;
        for (uint32_t a = 0; a < nq && distinct; a++)
            for (uint32_t b = a + 1; b < nq; b++)
                if (qs[a] == qs[b]) distinct = false;
        if (distinct) return true;
    }
}

static int
op1_first_placement(uint32_t *qs, uint32_t nq, uint32_t n)
{
    for (uint32_t i = 0; i < nq; i++) qs[i] = 0;
    bool distinct = nq <= 1;
    if (!distinct) distinct = op1_next_placement(qs, nq, n);
    test_assert(distinct);
    return 0;
}

static LIMDD_LIM
op1_phase_label(const uint32_t *qs, uint32_t nq, uint32_t m, uint32_t j)
{
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = LIMDD_GATE_PHASE;
    d.nq = nq;
    for (uint32_t i = 0; i < nq; i++) d.qubits[i] = qs[i];
    d.m = m;
    d.j = j;
    return glimdd_gate_label(&d);
}

/* A placement as text, for a failure's message. */
static void
op1_placement_str(const uint32_t *qs, uint32_t nq, char *buf, size_t size)
{
    size_t len = (size_t)snprintf(buf, size, "(");
    for (uint32_t i = 0; i < nq && len < size; i++) len += (size_t)snprintf(buf + len, size - len, "%s%u", i ? "," : "", qs[i]);
    if (len < size) snprintf(buf + len, size - len, ")");
}

/*
 * The label of a phase in G as the test makes it: the one digit j' q / m' of the reduced (m', j') on the set of the
 * qubits, ascending as a set's key has them, scalar 1; the identity for j = 0 mod m. A placement's qubits in any order.
 */
static LIMDD_LIM
op1_own_phase_label(const uint32_t *qs, uint32_t nq, uint32_t m, uint32_t j, uint32_t q)
{
    uint32_t a[4] = { 0, 0, 0, 0 };
    for (uint32_t i = 0; i < nq; i++) a[i] = qs[i];
    for (uint32_t i = 1; i < nq; i++)
        for (uint32_t k = i; k > 0 && a[k - 1] > a[k]; k--) {
            const uint32_t t = a[k];
            a[k] = a[k - 1];
            a[k - 1] = t;
        }
    uint32_t r = j % m, g = m, b = r;
    while (b != 0) {
        const uint32_t t = g % b;
        g = b;
        b = t;
    }
    if (r == 0) return LIMDD_LIM_IDENTITY;
    glimdd_set_t s;
    memset(&s, 0, sizeof(s));
    s.r = (uint8_t)nq;
    for (uint32_t i = 0; i < nq; i++) s.a[i] = (uint8_t)a[i];
    const uint64_t key = glimdd_set_skey(&s);
    const glimdd_dig_t d = (glimdd_dig_t)((r / g) * (q / (m / g)));
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    return glimdd_lim_make(&x, 1, &key, &d, EVBDD_ONE);
}

/* Whether the gate's matrix M on the placement qs is a LIM of the session's group, by the decoder. */
static bool
op1_decoder(const lgs_session_t *S, const lgo_cx *M, uint32_t nq, const uint32_t *qs)
{
    lgo_cx O[256];
    memset(O, 0, sizeof(O));
    lgo5_to_oracle_order(M, nq, qs, O);
    lgo_group_t G;
    lgo_group_init(&G, (int)nq, (int)S->k, (int)S->q, S->x);
    lgo_lim_t g;
    memset(&g, 0, sizeof(g));
    return lgo5_decode(&G, O, &g);
}

/* One catalogue gate on one placement. */
static int
op1_catalogue_row(const lgs_session_t *S, const lgo5_gate_t *gate, const uint32_t *qs, op1_tally_t *t)
{
    const uint32_t nq = gate->nq, q = S->q;
    lgo_cx M[256];
    memset(M, 0, sizeof(M));
    lgo5_matrix(gate, M);
    const bool dec = op1_decoder(S, M, nq, qs);
    t->rows++;

    /* GL through the gate's descriptors; the label's matrix as the test reads it. */
    bool desc = true, member = false;
    ops_lim_t r;
    memset(&r, 0, sizeof(r));
    lgo_cx mu = lgo_c(1, 0);
    switch (gate->kind) {
    case LGO5_PHASE:
    case LGO5_RZ: {
        const LIMDD_LIM L = op1_phase_label(qs, nq, gate->m, gate->j);
        member = L != 0;
        if (member && ops_lim_read(L, &r)) return 1;
        if (member)
            OPS_CHECK(ops_lim_same(S->backend == QISQ2_MAP, L, op1_own_phase_label(qs, nq, gate->m, gate->j, q)),
                      "op1: %s: GL's label is not the test's own D(d) (its group part by handle)", gate->name);
        /* rz = e^{-i theta / 2} p(theta): the scalar is applied apart (design 1.1). */
        if (gate->kind == LGO5_RZ) mu = lgo_omega(2 * (long)gate->m, -(long)gate->j);
        break;
    }
    case LGO5_CRZ: {
        const uint32_t m = gate->m, j = gate->j;
        const LIMDD_LIM Lc = op1_phase_label(qs, 1, 2 * m, (2 * m - j % (2 * m)) % (2 * m));
        const LIMDD_LIM Lp = op1_phase_label(qs, 2, m, j);
        member = Lc != 0 && Lp != 0;
        if (member) {
            const LIMDD_LIM L = glimdd_lim_mul(Lc, Lp);
            if (ops_lim_read(L, &r)) return 1;
        }
        break;
    }
    case LGO5_CU:
        if (nq == 1 && gate->ufrom == LGO5_U_ID && (gate->gateid == GATEID_X || gate->gateid == GATEID_Y)) {
            limdd_gate_desc_t d;
            memset(&d, 0, sizeof(d));
            d.kind = gate->gateid == GATEID_X ? LIMDD_GATE_X : LIMDD_GATE_Y;
            d.nq = 1;
            d.qubits[0] = qs[0];
            const LIMDD_LIM L = glimdd_gate_label(&d);
            member = L != 0;
            if (member && ops_lim_read(L, &r)) return 1;
        } else {
            desc = false;
        }
        break;
    case LGO5_SWAP:
        desc = false;
        break;
    }
    if (!desc) t->nodesc++;
    if (member) t->members++;
    char at[32];
    op1_placement_str(qs, nq, at, sizeof(at));
    OPS_CHECK(member == dec, "op1: (%u,%u,%s) %s on %s: GL says %s, the decoder %s", S->k, q, S->x ? "X" : "-", gate->name, at,
              member ? "a label" : "none", dec ? "a LIM" : "none");
    if (member) {
        const bool same = ops_lim_is_matrix(&r, q, qs, nq, M, mu, OP1_TOL);
        OPS_CHECK(same, "op1: (%u,%u,%s) %s on %s: the label is not the gate's matrix", S->k, q, S->x ? "X" : "-", gate->name, at);
    }
    return 0;
}

/* crz(2 pi j / m) with control c and target t: its two phases against the decoder of its matrix. */
static int
op1_crz_row(const lgs_session_t *S, uint32_t m, uint32_t j, uint32_t c, uint32_t tq, op1_tally_t *t)
{
    lgo5_gate_t g;
    memset(&g, 0, sizeof(g));
    g.name = "crz";
    g.kind = LGO5_CRZ;
    g.nq = 2;
    g.m = m;
    g.j = j;
    lgo_cx M[16];
    memset(M, 0, sizeof(M));
    lgo5_matrix(&g, M);
    const uint32_t qs[2] = { c, tq };
    const bool dec = op1_decoder(S, M, 2, qs);
    const LIMDD_LIM Lc = op1_phase_label(qs, 1, 2 * m, (2 * m - j) % (2 * m));
    const LIMDD_LIM Lp = op1_phase_label(qs, 2, m, j);
    const bool member = Lc != 0 && Lp != 0;
    t->crz_rows++;
    if (member) t->crz_members++;
    /* The rows a rule with k >= 1 always would miss: k = 0 and theta in 2 pi Z, so j = 0 mod m, in G. */
    if (member && S->k == 0 && j % m == 0) t->crz_k0_2pi++;
    OPS_CHECK(member == dec, "op1: (%u,%u,%s) crz(2 pi %u/%u) on (%u,%u): GL's two phases say %s, the decoder %s", S->k, S->q, S->x ? "X" : "-",
              j, m, c, tq, member ? "labels" : "not both", dec ? "a LIM" : "none");
    if (member) {
        ops_lim_t r;
        if (ops_lim_read(glimdd_lim_mul(Lc, Lp), &r)) return 1;
        OPS_CHECK(ops_lim_is_matrix(&r, S->q, qs, 2, M, lgo_c(1, 0), OP1_TOL), "op1: crz(2 pi %u/%u): the product of its labels is not its matrix", j,
                  m);
    }
    return 0;
}

/* --- OP1's SG rows ---- */

/* Every set of OP1_N qubits with 1 to k + 1 qubits, as masks. */
static uint32_t
op1_sets(uint32_t k, uint64_t *sets)
{
    uint32_t n = 0;
    for (uint64_t s = 1; s < (UINT64_C(1) << OP1_N); s++) {
        const uint32_t r = (uint32_t)__builtin_popcountll(s);
        if (r <= k + 1) sets[n++] = s;
    }
    return n;
}

/* A random label of the session: digits on random sets, an X-part with X, and a random scalar; now and then none of them. */
static LIMDD_LIM
op1_random_label(const lgs_session_t *S, lgo5_rng_t *rng, uint32_t i)
{
    uint64_t sets[16];
    const uint32_t ns = op1_sets(S->k, sets);
    uint64_t key[16];
    glimdd_dig_t dig[16];
    uint32_t nd = 0;
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    const uint32_t shape = i % 10;
    if (shape >= 2 && S->q > 1) {
        for (uint32_t e = 0; e < ns; e++) {
            if (lgo5_below(rng, 2) == 0) continue;
            glimdd_set_t s;
            memset(&s, 0, sizeof(s));
            for (uint32_t b = 0; b < OP1_N; b++)
                if ((sets[e] >> b) & 1) s.a[s.r++] = (uint8_t)b;
            key[nd] = glimdd_set_skey(&s);
            dig[nd] = (glimdd_dig_t)(1 + lgo5_below(rng, S->q - 1));
            nd++;
        }
    }
    if (shape >= 2 && S->x) x.w[0] = lgo5_below(rng, 1u << OP1_N);
    EVBDD_WGT w = EVBDD_ONE;
    if (shape != 0) {
        if (S->backend == QISQ2_MAP) {
            w = lgo5_omega8_wgt(lgo5_below(rng, 8));
            if (lgo5_below(rng, 2)) w = wgt_mul(w, wgt_add(EVBDD_ONE, EVBDD_ONE));
        } else {
            const double rho = 0.5 + 1.5 * lgo5_uniform(rng), phi = 6.283185307179586 * lgo5_uniform(rng);
            w = complex_lookup(rho * cos(phi), rho * sin(phi));
        }
    }
    return glimdd_lim_make(&x, nd, key, dig, w);
}

/* A random complex matrix of dim x dim, entries in the unit square. */
static void
op1_random_matrix(lgo5_rng_t *rng, uint32_t dim, lgo_cx *U)
{
    for (uint32_t i = 0; i < dim * dim; i++) U[i] = lgo_c(2 * lgo5_uniform(rng) - 1, 2 * lgo5_uniform(rng) - 1);
}

/* Entry (r, c) of U on the qubits ps[0 .. np - 1] (bit i of U's index for ps[i]) as a matrix on all OP1_N qubits. */
static lgo_cx
op1_embed(const lgo_cx *U, const uint32_t *ps, uint32_t np, uint64_t r, uint64_t c)
{
    uint64_t on = 0;
    uint32_t lr = 0, lc = 0;
    for (uint32_t i = 0; i < np; i++) {
        on |= UINT64_C(1) << ps[i];
        lr |= (uint32_t)((r >> ps[i]) & 1) << i;
        lc |= (uint32_t)((c >> ps[i]) & 1) << i;
    }
    if ((r & ~on) != (c & ~on)) return lgo_c(0, 0);
    return U[(size_t)lr * (UINT32_C(1) << np) + lc];
}

/* Whether the read label o commutes with U on ps, as matrices on OP1_N qubits. */
static bool
op1_commutes(const ops_lim_t *o, uint32_t q, const lgo_cx *U, const uint32_t *ps, uint32_t np)
{
    const uint64_t N = UINT64_C(1) << OP1_N;
    for (uint64_t r = 0; r < N; r++) {
        for (uint64_t c = 0; c < N; c++) {
            /* (o U)[r][c] = o[r][r ^ x] U[r ^ x][c] and (U o)[r][c] = U[r][c ^ x] o[c ^ x][c]. */
            const lgo_cx ou = lgo_cmul(ops_lim_diag(o, r, q), op1_embed(U, ps, np, r ^ o->x, c));
            const lgo_cx uo = lgo_cmul(op1_embed(U, ps, np, r, c ^ o->x), ops_lim_diag(o, c ^ o->x, q));
            if (lgo_cabs(lgo_csub(ou, uo)) > OP1_TOL * fmax(1.0, lgo_cabs(ou))) return false;
        }
    }
    return true;
}

/* Whether a b = l as monomial matrices on OP1_N qubits: (a b)[y][y ^ xa ^ xb] = a(y) b(y ^ xa). */
static bool
op1_product_is(const ops_lim_t *a, const ops_lim_t *b, const ops_lim_t *l, uint32_t q)
{
    if ((a->x ^ b->x) != l->x) return false;
    for (uint64_t y = 0; y < (UINT64_C(1) << OP1_N); y++) {
        const lgo_cx ab = lgo_cmul(ops_lim_diag(a, y, q), ops_lim_diag(b, y ^ a->x, q));
        const lgo_cx want = ops_lim_diag(l, y, q);
        if (lgo_cabs(lgo_csub(ab, want)) > OP1_TOL * fmax(1.0, lgo_cabs(want))) return false;
    }
    return true;
}

/* Whether the read label has the digit d on the set s. */
static bool
op1_has_digit(const ops_lim_t *r, uint64_t s, uint32_t d)
{
    for (uint32_t i = 0; i < r->nd; i++)
        if (r->set[i] == s) return r->dig[i] == d;
    return false;
}

/* One split of l against the qubit set P (a mask), as a diagonal gate or as another. */
static int
op1_split_row(const lgs_session_t *S, lgo5_rng_t *rng, LIMDD_LIM l, uint64_t P, bool diagonal, op1_tally_t *t)
{
    uint32_t ps[OP1_N] = { 0, 0, 0, 0 };
    uint32_t np = 0;
    for (uint32_t b = 0; b < OP1_N; b++)
        if ((P >> b) & 1) ps[np++] = b;
    /* The gate's qubits in a drawn order: SG takes them as a set. */
    if (np > 1 && lgo5_below(rng, 2)) {
        const uint32_t s = ps[0];
        ps[0] = ps[np - 1];
        ps[np - 1] = s;
    }
    LIMDD_LIM inner = 0;
    const LIMDD_LIM outer = glimdd_split_gate(l, ps, np, diagonal, &inner);
    t->splits++;
    if (outer != LIMDD_LIM_IDENTITY) t->hoists++;
    const char *kind = diagonal ? "diagonal" : "other";
    const bool exact = S->backend == QISQ2_MAP;

    /* By handle on qisq2; on floats the group part by handle and the scalar by value (ops_lim_same, design 6.3). */
    OPS_CHECK(ops_lim_same(exact, glimdd_lim_mul(outer, inner), l), "op1: SG (%s, P %#" PRIx64 "): outer inner is not l", kind, P);
    ops_lim_t rl, ro, ri;
    if (ops_lim_read(l, &rl) || ops_lim_read(outer, &ro) || ops_lim_read(inner, &ri)) return 1;
    OPS_CHECK(op1_product_is(&ro, &ri, &rl, S->q), "op1: SG (%s, P %#" PRIx64 "): outer inner is not l as matrices", kind, P);

    /* (i) outer commutes with the gates on P. */
    uint32_t sorted[OP1_N] = { 0, 0, 0, 0 };
    uint32_t ns = 0;
    for (uint32_t b = 0; b < OP1_N; b++)
        if ((P >> b) & 1) sorted[ns++] = b;
    const uint32_t dim = UINT32_C(1) << np;
    lgo_cx U[64];
    memset(U, 0, sizeof(U));
    if (diagonal) {
        for (uint32_t s = 0; s < dim; s++) U[(size_t)s * dim + s] = lgo_omega(1000003, (long)lgo5_below(rng, 1000003));
        OPS_CHECK(op1_commutes(&ro, S->q, U, sorted, ns), "op1: SG (diagonal, P %#" PRIx64 "): outer times a diagonal on P depends on the order", P);
    } else {
        const double h = 1.0 / sqrt(2.0);
        const lgo_cx H[4] = { lgo_c(h, 0), lgo_c(h, 0), lgo_c(h, 0), lgo_c(-h, 0) };
        const uint32_t last = sorted[ns - 1];
        OPS_CHECK(op1_commutes(&ro, S->q, H, &last, 1), "op1: SG (other, P %#" PRIx64 "): outer times H on qubit %u depends on the order", P, last);
        lgo_cx u[4];
        op1_random_matrix(rng, 2, u);
        OPS_CHECK(op1_commutes(&ro, S->q, u, &last, 1), "op1: SG (other, P %#" PRIx64 "): outer times a 2 x 2 matrix on qubit %u depends on the order",
                  P, last);
        op1_random_matrix(rng, dim, U);
        OPS_CHECK(op1_commutes(&ro, S->q, U, sorted, ns), "op1: SG (other, P %#" PRIx64 "): outer times a matrix on P depends on the order", P);
    }

    /* (ii) inner's form, and what outer keeps. */
    OPS_CHECK(ri.x == (rl.x & P), "op1: SG (%s, P %#" PRIx64 "): inner's X-part is not x cap P", kind, P);
    OPS_CHECK(ro.x == (rl.x & ~P), "op1: SG (%s, P %#" PRIx64 "): outer's X-part is not x minus P", kind, P);
    if (diagonal) {
        OPS_CHECK(ri.nd == 0, "op1: SG (diagonal, P %#" PRIx64 "): inner has %u digits", P, ri.nd);
        uint32_t missing = 0;
        for (uint32_t i = 0; i < rl.nd; i++) missing += !op1_has_digit(&ro, rl.set[i], rl.dig[i]);
        OPS_CHECK(missing == 0 && ro.nd == rl.nd, "op1: SG (diagonal, P %#" PRIx64 "): outer does not keep l's %u digits", P, rl.nd);
    } else {
        for (uint32_t i = 0; i < ri.nd; i++)
            OPS_CHECK((ri.set[i] & P) != 0, "op1: SG (other, P %#" PRIx64 "): a digit of inner on %#" PRIx64 " misses P", P, ri.set[i]);
        uint32_t missing = 0;
        for (uint32_t i = 0; i < rl.nd; i++)
            if ((rl.set[i] & P) == 0) missing += !op1_has_digit(&ro, rl.set[i], rl.dig[i]);
        for (uint32_t i = 0; i < ro.nd; i++) missing += (ro.set[i] & P) != 0;
        OPS_CHECK(missing == 0, "op1: SG (other, P %#" PRIx64 "): outer's digits are not l's on the sets that miss P", P);
    }
    const EVBDD_WGT lw = glimdd_lim_weight(l);
    OPS_CHECK(ops_wgt_same(exact, glimdd_lim_weight(inner), exact ? EVBDD_ONE : lw), "op1: SG (%s, P %#" PRIx64 "): inner's scalar is not lambda / lambda_e",
              kind, P);
    OPS_CHECK(ops_wgt_same(exact, glimdd_lim_weight(outer), exact ? lw : EVBDD_ONE), "op1: SG (%s, P %#" PRIx64 "): outer's scalar is not lambda_e", kind,
              P);

    /* (iii) splitting inner again takes nothing out: the same handle, as SG then returns its argument itself. */
    LIMDD_LIM inner2 = 0;
    const LIMDD_LIM outer2 = glimdd_split_gate(inner, ps, np, diagonal, &inner2);
    t->splits++;
    if (outer2 != LIMDD_LIM_IDENTITY) t->hoists++;
    OPS_CHECK(outer2 == LIMDD_LIM_IDENTITY && inner2 == inner, "op1: SG (%s, P %#" PRIx64 "): splitting inner again is not (I, inner)", kind, P);
    return 0;
}

static int
op1_session(const lgs_session_t *S)
{
    op1_tally_t *const t = (op1_tally_t *)S->ctx;
    memset(t, 0, sizeof(*t));
    const size_t gen0 = (size_t)limdd_lim_generation();
    glimdd_gstats_t s0;
    memset(&s0, 0, sizeof(s0));
    glimdd_gstats_read(&s0);

    /* The catalogue. */
    for (uint32_t i = 0; i < LGO5_GATES; i++) {
        const lgo5_gate_t *gate = lgo5_gate(i);
        uint32_t qs[4] = { 0, 0, 0, 0 };
        if (op1_first_placement(qs, gate->nq, S->n)) return 1;
        do {
            if (op1_catalogue_row(S, gate, qs, t)) return 1;
        } while (op1_next_placement(qs, gate->nq, S->n));
    }

    /* crz, its control above and below its target. */
    static const uint32_t ms[] = { 16, 8, 6, 4, 3, 2, 1 };
    for (size_t a = 0; a < sizeof(ms) / sizeof(ms[0]); a++)
        for (uint32_t j = 0; j < 2 * ms[a]; j++) {
            if (op1_crz_row(S, ms[a], j, 0, 1, t)) return 1;
            if (op1_crz_row(S, ms[a], j, 3, 1, t)) return 1;
        }

    /* SG. */
    lgo5_rng_t rng = lgo5_rng(S->seed);
    uint64_t sets[16];
    uint32_t nsets = 0;
    for (uint64_t P = 1; P < (UINT64_C(1) << OP1_N); P++)
        if (__builtin_popcountll(P) <= 3) sets[nsets++] = P;
    for (uint32_t i = 0; i < OP1_LABELS; i++) {
        const LIMDD_LIM l = op1_random_label(S, &rng, i);
        for (uint32_t p = 0; p < nsets; p++)
            for (int diagonal = 0; diagonal < 2; diagonal++)
                if (op1_split_row(S, &rng, l, sets[p], diagonal != 0, t)) return 1;
    }

    /* hoist counted every nontrivial outer, and nothing else counted. */
    glimdd_gstats_t s1;
    memset(&s1, 0, sizeof(s1));
    glimdd_gstats_read(&s1);
    OPS_CHECK(s1.hoist - s0.hoist == t->hoists, "op1: hoist counted %" PRIu64 ", the outer parts that are not I %" PRIu64, s1.hoist - s0.hoist,
              t->hoists);
#define OP1_OTHER(f) OPS_CHECK(s1.f == s0.f || strcmp(#f, "hoist") == 0, "op1: counter %s moved", #f);
    GLIMDD_GSTATS_FIELDS(OP1_OTHER)
#undef OP1_OTHER
    OPS_CHECK((size_t)limdd_lim_generation() == gen0, "op1: a collection ran inside the session");
    return 0;
}

/* T in G(0, q): by its gate id, against the decoder of the gate table's T on this backend. */
/* The sessions below make labels and read weights only, with no collection in them (design 6.3): each asserts it. */
static void
ops_no_collection(uint64_t gen0, const char *what)
{
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the session", what);
}

static int
op1_t_session(const lgs_session_t *S)
{
    const uint64_t gen0 = limdd_lim_generation();
    uint32_t m = 0, j = 0;
    OPS_CHECK(glimdd_gateid_phase(GATEID_T, &m, &j), "op1: T is no phase");
    const uint32_t qs[1] = { 0 };
    const LIMDD_LIM L = op1_phase_label(qs, 1, m, j);
    lgo_cx M[4];
    for (int i = 0; i < 4; i++) {
        const complex_t c = weight_as_complex((EVBDD_WGT)gates[GATEID_T][i]);
        M[i] = lgo_c((double)c.r, (double)c.i);
    }
    const bool dec = op1_decoder(S, M, 1, qs);
    const bool want = S->q == 8 || S->q == 16;
    int *const in = (int *)S->ctx;
    *in = L != 0;
    OPS_CHECK((L != 0) == want && dec == want, "op1: T in G(0,%u) on %s: GL %s, the decoder %s, wanted %s", S->q, ops_backend_name(S->backend),
              L != 0 ? "yes" : "no", dec ? "yes" : "no", want ? "yes" : "no");
    ops_no_collection(gen0, "op1: T");
    return 0;
}

/* The gate ids and their phases, on complex weights, where the gate table holds every R_k. */
static int
op1_ids_session(const lgs_session_t *S)
{
    uint64_t *const nphase = (uint64_t *)S->ctx;
    *nphase = 0;
    const uint64_t gen0 = limdd_lim_generation();
    const uint32_t last = (uint32_t)num_static_gates + 64;
    for (uint32_t id = 0; id < last; id++) {
        uint32_t wm = 0, wj = 0;
        bool want = true;
        switch (id) {
        case GATEID_I: wm = 1; wj = 0; break;
        case GATEID_Z: wm = 2; wj = 1; break;
        case GATEID_S: wm = 4; wj = 1; break;
        case GATEID_Sdag: wm = 4; wj = 3; break;
        case GATEID_T: wm = 8; wj = 1; break;
        case GATEID_Tdag: wm = 8; wj = 7; break;
        default:
            if (id >= GATEID_Rk(0) && id <= GATEID_Rk(16)) {
                wm = UINT32_C(1) << (id - GATEID_Rk(0));
                wj = 1;
            } else if (id >= GATEID_Rk_dag(0) && id <= GATEID_Rk_dag(16)) {
                wm = UINT32_C(1) << (id - GATEID_Rk_dag(0));
                wj = wm - 1;
            } else {
                want = false;
            }
        }
        uint32_t m = 0, j = 0;
        const bool is = glimdd_gateid_phase(id, &m, &j);
        OPS_CHECK(is == want && (!want || (m == wm && j == wj)), "op1: gate id %u: glimdd_gateid_phase says %s (%u, %u), wanted %s (%u, %u)", id,
                  is ? "a phase" : "none", m, j, want ? "a phase" : "none", wm, wj);
        if (!is || id >= (uint32_t)num_static_gates) continue;
        (*nphase)++;
        /* The gate table's entries of the id: diag(1, w_m^j). */
        const lgo_cx w = lgo_omega((long)m, (long)j);
        const complex_t u00 = weight_as_complex((EVBDD_WGT)gates[id][0]), u11 = weight_as_complex((EVBDD_WGT)gates[id][3]);
        OPS_CHECK(gates[id][1] == EVBDD_ZERO && gates[id][2] == EVBDD_ZERO && fabs((double)u00.r - 1) < 1e-12 && fabs((double)u00.i) < 1e-12 &&
                      fabs((double)u11.r - w.re) < 1e-12 && fabs((double)u11.i - w.im) < 1e-12,
                  "op1: gate id %u is not the gate table's diag(1, w_%u^%u)", id, m, j);
    }
    ops_no_collection(gen0, "op1: ids");
    return 0;
}

/* The snap's rows of design 1.1, perturbed in x = theta q / 2 pi. */
static void
op1_snap(uint64_t *rows)
{
    static const uint32_t qs[] = { 2, 3, 8, 65536 };
    *rows = 0;
    for (size_t a = 0; a < sizeof(qs) / sizeof(qs[0]); a++) {
        const uint32_t q = qs[a];
        const uint32_t cs[4] = { 0, 1, q / 2, q - 1 };
        for (int neg = 0; neg < 2; neg++) {
            for (int i = 0; i < 4; i++) {
                const uint32_t c = cs[i];
                bool seen = false;
                for (int b = 0; b < i; b++) seen = seen || cs[b] == c;
                if (seen || (neg && c == 0)) continue;
                const double base = neg ? -(double)c : (double)c, scale = fmax(1.0, (double)c);
                const uint32_t want = neg ? (q - c) % q : c;
                for (int sign = -1; sign <= 1; sign += 2) {
                    for (int far = 0; far < 2; far++) {
                        const double xv = base + sign * (far ? 1e-9 : 1e-13) * scale;
                        const double theta = 6.283185307179586 * xv / (double)q;
                        uint32_t got = UINT32_MAX;
                        const bool ok = glimdd_angle_digit(theta, q, &got);
                        (*rows)++;
                        OPS_CHECK(far ? !ok : (ok && got == want), "op1: snap q = %u, x = %.17g: %s %u, wanted %s %u", q, xv, ok ? "true" : "false",
                                  got, far ? "false" : "true", want);
                    }
                }
            }
        }
    }
}

/* --- The codes ---- */

static int
op1_u64_cmp(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return x < y ? -1 : x > y;
}

static uint32_t
op1_gcd(uint32_t a, uint32_t b)
{
    while (b != 0) {
        const uint32_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

/* The number of distinct values of a sorted array. */
static uint64_t
op1_distinct(const uint64_t *v, size_t n)
{
    uint64_t d = 0;
    for (size_t i = 0; i < n; i++) d += i == 0 || v[i] != v[i - 1];
    return d;
}

/* The codes' kinds and payloads, independent of a session. */
static int
op1_codes(uint64_t *ndcodes, uint64_t *nucodes)
{
    /* Every (m, j) with m <= 256 and j < 2m, every gate id below num_static_gates and both projectors. */
    const size_t cap = 2 * 257 * 257 + 1024;
    uint64_t *d = (uint64_t *)calloc(cap, sizeof(uint64_t));
    uint64_t *ref = (uint64_t *)calloc(cap, sizeof(uint64_t));
    test_assert(d != NULL && ref != NULL);
    size_t n = 0;
    for (uint32_t m = 1; m <= 256; m++) {
        for (uint32_t j = 0; j < 2 * m; j++) {
            const uint64_t c = glimdd_dcode_phase(m, j);
            const uint32_t r = j % m, g = op1_gcd(r, m);
            OPS_CHECK(GLIMDD_CODE_KIND(c) == 0 && c < (UINT64_C(1) << 48), "op1: the phase code of (%u, %u) is of kind %u", m, j, GLIMDD_CODE_KIND(c));
            OPS_CHECK(c == glimdd_dcode_phase(m / g, r / g), "op1: the phase code of (%u, %u) is not the reduced one's", m, j);
            d[n] = c;
            /* The test's own reading of a phase: the reduced pair, which names w_m^j. */
            ref[n] = (uint64_t)(m / g) << 32 | (r / g);
            n++;
        }
    }
    OPS_CHECK(glimdd_dcode_phase(16, 2) == glimdd_dcode_phase(8, 1) && glimdd_dcode_phase(5, 0) == glimdd_dcode_phase(1, 0),
              "op1: (16, 2) and (8, 1), or (5, 0) and (1, 0), have two phase codes");
    const size_t nphase = n;
    for (uint32_t id = 0; id < (uint32_t)num_static_gates; id++) {
        const uint64_t c = glimdd_dcode_gateid(id);
        OPS_CHECK(GLIMDD_CODE_KIND(c) == 1 && (c & ((UINT64_C(1) << 48) - 1)) == id, "op1: the diagonal code of gate id %u", id);
        ref[n] = UINT64_C(1) << 62 | id;
        d[n++] = c;
    }
    for (int b = 0; b < 2; b++) {
        const uint64_t c = glimdd_dcode_proj(b);
        OPS_CHECK(GLIMDD_CODE_KIND(c) == 2, "op1: the projector code of %d is of kind %u", b, GLIMDD_CODE_KIND(c));
        ref[n] = UINT64_C(2) << 62 | (uint64_t)b;
        d[n++] = c;
    }
    /* No clash: as many codes as meanings, over the three kinds together. */
    qsort(ref, nphase, sizeof(uint64_t), op1_u64_cmp);
    const uint64_t meanings = op1_distinct(ref, nphase) + (n - nphase);
    qsort(d, n, sizeof(uint64_t), op1_u64_cmp);
    *ndcodes = op1_distinct(d, n);
    OPS_CHECK(*ndcodes == meanings, "op1: %" PRIu64 " diagonal codes for %" PRIu64 " meanings", *ndcodes, meanings);

    size_t u = 0;
    for (uint32_t id = 0; id < (uint32_t)num_static_gates; id++) {
        const uint64_t c = glimdd_ucode_gateid(id);
        OPS_CHECK(GLIMDD_CODE_KIND(c) == 0, "op1: the gate code of id %u is of kind %u", id, GLIMDD_CODE_KIND(c));
        d[u++] = c;
    }
    for (int b = 0; b < 2; b++) {
        const uint64_t c = glimdd_ucode_restrict(b);
        OPS_CHECK(GLIMDD_CODE_KIND(c) == 1, "op1: the restriction code of %d is of kind %u", b, GLIMDD_CODE_KIND(c));
        d[u++] = c;
    }
    qsort(d, u, sizeof(uint64_t), op1_u64_cmp);
    *nucodes = op1_distinct(d, u);
    OPS_CHECK(*nucodes == u, "op1: %" PRIu64 " gate codes for %zu meanings", *nucodes, u);
    free(d);
    free(ref);

    /* Qubit lists: every set of 1 to 4 of 8 qubits, in two orders, unpacked ascending. */
    for (uint32_t s = 1; s < 256; s++) {
        const uint32_t r = (uint32_t)__builtin_popcount(s);
        if (r > 4) continue;
        uint32_t qs[4] = { 0, 0, 0, 0 }, k = 0;
        for (uint32_t b = 8; b-- > 0;)
            if ((s >> b) & 1) qs[k++] = b;
        for (int order = 0; order < 2; order++) {
            if (order == 1 && r > 1) {
                const uint32_t t = qs[0];
                qs[0] = qs[r - 1];
                qs[r - 1] = t;
            }
            uint64_t l = glimdd_qlist(qs, r);
            uint32_t got = 0, prev = 0, cnt = 0;
            bool ascending = true;
            while (l != 0) {
                const uint32_t a = glimdd_qlist_first(l);
                if (cnt > 0 && a <= prev) ascending = false;
                prev = a;
                if (a < 8) got |= UINT32_C(1) << a;
                cnt++;
                l = glimdd_qlist_rest(l);
            }
            OPS_CHECK(got == s && cnt == r && ascending, "op1: the qubit list of %#x unpacks to %#x (%u qubits)", s, got, cnt);
        }
    }
    return 0;
}

/*
 * The weights of the codes, in a session: exact ones by value on qisq2, within 1e-12 on complex. ctx: two counts,
 * the codes read and, on floats, those whose reduced order is 4 where 4 does not divide 2q (odd q), the quarter
 * turns that design 4.2's rule reads apart from the omega table (D264 (a)).
 */
static int
op1_codes_session(const lgs_session_t *S)
{
    const uint64_t gen0 = limdd_lim_generation();
    const bool exact = S->backend == QISQ2_MAP;
    uint64_t *const rows = (uint64_t *)S->ctx;
    rows[0] = rows[1] = 0;
    for (uint32_t m = 1; m <= 64; m++) {
        for (uint32_t j = 0; j < m; j++) {
            const uint32_t g = op1_gcd(j, m);
            if (exact && 8 % (m / g) != 0) continue;
            EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO;
            glimdd_dcode_weights(glimdd_dcode_phase(m, j), &w0, &w1);
            rows[0]++;
            if (!exact && m / g == 4 && (2 * S->q) % 4 != 0) rows[1]++;
            if (exact) {
                bool ok = true;
                const EVBDD_WGT want = lgo5_omega_wgt(m, (int64_t)j, &ok);
                OPS_CHECK(ok && w0 == EVBDD_ONE && w1 == want, "op1: the weights of the phase code of (%u, %u) on qisq2", m, j);
            } else {
                const complex_t a = weight_as_complex(w0), b = weight_as_complex(w1);
                const lgo_cx want = lgo_omega((long)m, (long)j);
                OPS_CHECK(fabs((double)a.r - 1) < 1e-12 && fabs((double)a.i) < 1e-12 && fabs((double)b.r - want.re) < 1e-12 &&
                              fabs((double)b.i - want.im) < 1e-12,
                          "op1: the weights of the phase code of (%u, %u) on complex", m, j);
            }
        }
    }
    static const uint32_t ids[] = { GATEID_I, GATEID_X, GATEID_Z, GATEID_H, GATEID_S, GATEID_Tdag, GATEID_sqrtX };
    for (size_t i = 0; i < sizeof(ids) / sizeof(ids[0]); i++) {
        EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO, u[4] = { EVBDD_ZERO, EVBDD_ZERO, EVBDD_ZERO, EVBDD_ZERO };
        glimdd_dcode_weights(glimdd_dcode_gateid(ids[i]), &w0, &w1);
        glimdd_ucode_weights(glimdd_ucode_gateid(ids[i]), u);
        rows[0]++;
        OPS_CHECK(w0 == gates[ids[i]][0] && w1 == gates[ids[i]][3] && u[0] == gates[ids[i]][0] && u[1] == gates[ids[i]][1] &&
                      u[2] == gates[ids[i]][2] && u[3] == gates[ids[i]][3],
                  "op1: the weights of the codes of gate id %u", ids[i]);
    }
    for (int b = 0; b < 2; b++) {
        EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO, u[4] = { EVBDD_ZERO, EVBDD_ZERO, EVBDD_ZERO, EVBDD_ZERO };
        glimdd_dcode_weights(glimdd_dcode_proj(b), &w0, &w1);
        glimdd_ucode_weights(glimdd_ucode_restrict(b), u);
        const EVBDD_WGT on = EVBDD_ONE, off = EVBDD_ZERO;
        rows[0]++;
        OPS_CHECK(w0 == (b ? off : on) && w1 == (b ? on : off), "op1: the weights of the projector code of %d", b);
        OPS_CHECK(u[0] == (b ? off : on) && u[1] == (b ? on : off) && u[2] == (b ? off : on) && u[3] == (b ? on : off),
                  "op1: the weights of the restriction code of %d", b);
    }
    ops_no_collection(gen0, "op1: codes");
    return 0;
}

/* The note's exa:components, its group being (1,2,X): the label CZ_01 X_0 split for H on qubit 1. */
static int
op1_components_session(const lgs_session_t *S)
{
    const uint64_t gen0 = limdd_lim_generation();
    glimdd_set_t s01, s1;
    memset(&s01, 0, sizeof(s01));
    memset(&s1, 0, sizeof(s1));
    s01.r = 2;
    s01.a[0] = 0;
    s01.a[1] = 1;
    s1.r = 1;
    s1.a[0] = 1;
    const uint64_t k01 = glimdd_set_skey(&s01), k1 = glimdd_set_skey(&s1);
    glimdd_xmask_t x0, none;
    memset(&x0, 0, sizeof(x0));
    memset(&none, 0, sizeof(none));
    glimdd_xmask_flip(&x0, 0);
    const glimdd_dig_t one = 1;
    const LIMDD_LIM cz = glimdd_lim_make(&none, 1, &k01, &one, EVBDD_ONE);
    const LIMDD_LIM l = glimdd_lim_make(&x0, 1, &k01, &one, EVBDD_ONE);
    const uint64_t keys[2] = { k01, k1 };
    const glimdd_dig_t digs[2] = { 1, 1 };
    const LIMDD_LIM z1cz = glimdd_lim_make(&none, 2, keys, digs, EVBDD_ONE);
    const uint32_t P = 1;
    LIMDD_LIM inner = 0;
    const LIMDD_LIM outer = glimdd_split_gate(l, &P, 1, false, &inner);
    OPS_CHECK(outer == glimdd_lim_flip_at(0), "op1: exa:components: outer is not X_0");
    OPS_CHECK(inner == z1cz, "op1: exa:components: inner is not Z_1 CZ_01");
    /* What l has on {1} alone, its digits whose sets hold 1 and its flips there, is CZ_01, which outer does not lift back to l. */
    OPS_CHECK(glimdd_lim_mul(outer, cz) != l, "op1: exa:components: X_0 CZ_01 is l");
    /* H_1 l = outer H_1 inner, as dense matrices on the session's qubits. */
    ops_lim_t rl, ro, ri;
    if (ops_lim_read(l, &rl) || ops_lim_read(outer, &ro) || ops_lim_read(inner, &ri)) return 1;
    const double h = 1.0 / sqrt(2.0);
    const lgo_cx H[4] = { lgo_c(h, 0), lgo_c(h, 0), lgo_c(h, 0), lgo_c(-h, 0) };
    bool same = true;
    const uint64_t N = UINT64_C(1) << S->n;
    for (uint64_t r = 0; r < N; r++) {
        for (uint64_t c = 0; c < N; c++) {
            /* H_1 l: H_1[r][t] l[t][c] with l[t][t ^ x] nonzero; outer H_1 inner: outer[r][r ^ xo] H_1[r ^ xo][t] inner[t][c]. */
            lgo_cx a = lgo_c(0, 0), b = lgo_c(0, 0);
            for (uint64_t t = 0; t < N; t++) {
                if ((t ^ rl.x) == c) a = lgo_cadd(a, lgo_cmul(op1_embed(H, &P, 1, r, t), ops_lim_diag(&rl, t, S->q)));
                if ((t ^ ri.x) == c)
                    b = lgo_cadd(b, lgo_cmul(lgo_cmul(ops_lim_diag(&ro, r, S->q), op1_embed(H, &P, 1, r ^ ro.x, t)), ops_lim_diag(&ri, t, S->q)));
            }
            if (lgo_cabs(lgo_csub(a, b)) > OP1_TOL) same = false;
        }
    }
    OPS_CHECK(same, "op1: exa:components: H_1 l is not outer H_1 inner");
    ops_no_collection(gen0, "op1: exa:components");
    return 0;
}

/* The stops of design 1.1, in forked children. */
static void
op1_stop_twice(const void *arg)
{
    (void)arg;
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = LIMDD_GATE_PHASE;
    d.nq = 3;
    d.qubits[0] = 2;
    d.qubits[1] = 0;
    d.qubits[2] = 2;
    d.m = 2;
    d.j = 1;
    (void)glimdd_gate_label(&d);
}

static void
op1_stop_five(const void *arg)
{
    (void)arg;
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = LIMDD_GATE_PHASE;
    d.nq = 5;
    d.m = 2;
    d.j = 1;
    (void)glimdd_gate_label(&d);
}

static void
op1_stop_qlist_five(const void *arg)
{
    (void)arg;
    const uint32_t qs[5] = { 1, 3, 0, 2, 4 };
    (void)glimdd_qlist(qs, 5);
}

static void
op1_stop_qlist_twice(const void *arg)
{
    (void)arg;
    const uint32_t qs[3] = { 3, 1, 3 };
    (void)glimdd_qlist(qs, 3);
}

/*
 * The other stops (D262; labels-fix): each check of a gate's arguments, a call that meets it. Off Lace those that
 * read no session; in a session of their own (ops_child_session) the range of a qubit, which GL and SG read off
 * the session, and design 4.1's stop on qisq2.
 */
enum {
    OP1_STOP_GL_NONE,      /* GL, a phase on no qubit */
    OP1_STOP_QLIST_NONE,   /* glimdd_qlist of no qubit */
    OP1_STOP_M0,           /* a phase code with m = 0 */
    OP1_STOP_ORDER,        /* a phase code whose reduced order is 2^24 */
    OP1_STOP_DGATEID,      /* a diagonal code of gate id 2^24 */
    OP1_STOP_UGATEID,      /* a gate code of gate id 2^24 */
    OP1_STOP_QLIST_BIG,    /* glimdd_qlist of qubit 0xffff */
    OP1_STOP_DKIND3,       /* the weights of a diagonal code of kind 3 */
    OP1_STOP_UKIND2,       /* the weights of a gate code of kind 2 */
    OP1_STOP_UKIND3,       /* the weights of a gate code of kind 3 */
    OP1_STOP_NO_KIND,      /* GL on a descriptor of no kind */
    OP1_STOPS_OFF_LACE
};

static void
op1_stop_off_lace(const void *arg)
{
    const int which = *(const int *)arg;
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO, u[4] = { EVBDD_ZERO, EVBDD_ZERO, EVBDD_ZERO, EVBDD_ZERO };
    const uint32_t big = 0xffff;
    switch (which) {
    case OP1_STOP_GL_NONE:
        d.kind = LIMDD_GATE_PHASE;
        d.m = 2;
        d.j = 1;
        (void)glimdd_gate_label(&d);
        break;
    case OP1_STOP_QLIST_NONE: (void)glimdd_qlist(&big, 0); break;
    case OP1_STOP_M0: (void)glimdd_dcode_phase(0, 1); break;
    case OP1_STOP_ORDER: (void)glimdd_dcode_phase(UINT32_C(1) << 24, 1); break;
    case OP1_STOP_DGATEID: (void)glimdd_dcode_gateid(UINT32_C(1) << 24); break;
    case OP1_STOP_UGATEID: (void)glimdd_ucode_gateid(UINT32_C(1) << 24); break;
    case OP1_STOP_QLIST_BIG: (void)glimdd_qlist(&big, 1); break;
    case OP1_STOP_DKIND3: glimdd_dcode_weights(UINT64_C(3) << 62, &w0, &w1); break;
    case OP1_STOP_UKIND2: glimdd_ucode_weights(UINT64_C(2) << 62, u); break;
    case OP1_STOP_UKIND3: glimdd_ucode_weights(UINT64_C(3) << 62, u); break;
    default:
        d.kind = (limdd_gate_kind_t)7;
        d.nq = 1;
        (void)glimdd_gate_label(&d);
        break;
    }
}

static const char *const op1_stop_text[OP1_STOPS_OFF_LACE] = {
    "glimdd: a gate on no qubit",
    "glimdd: a gate on no qubit",
    "glimdd: a phase (R_m)^j needs m >= 1",
    "glimdd: a phase whose reduced order 16777216 is not below 2^24",
    "glimdd: gate id 16777216 is not below 2^24",
    "glimdd: gate id 16777216 is not below 2^24",
    "glimdd: qubit 65535 does not fit a qubit list",
    "glimdd: no diagonal code has kind 3",
    "glimdd: no gate code has kind 2",
    "glimdd: no gate code has kind 3",
    "glimdd: a gate descriptor of no kind (7)",
};

static const char *const op1_stop_what[OP1_STOPS_OFF_LACE] = {
    "op1: GL on a phase of no qubit",
    "op1: glimdd_qlist of no qubit",
    "op1: the phase code of (0, 1)",
    "op1: the phase code of (2^24, 1)",
    "op1: the diagonal code of gate id 2^24",
    "op1: the gate code of gate id 2^24",
    "op1: glimdd_qlist of qubit 0xffff",
    "op1: the weights of a diagonal code of kind 3",
    "op1: the weights of a gate code of kind 2",
    "op1: the weights of a gate code of kind 3",
    "op1: GL on a descriptor of kind 7",
};

/* In a session of 2 qubits: X on qubit 2 (GL). */
static int
op1_stop_x_range(const lgs_session_t *S)
{
    (void)S;
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = LIMDD_GATE_X;
    d.nq = 1;
    d.qubits[0] = 2;
    (void)glimdd_gate_label(&d);
    return 0;
}

/* In a session of 2 qubits: CZ on qubits (5, 0) (GL, after the sort). */
static int
op1_stop_phase_range(const lgs_session_t *S)
{
    (void)S;
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = LIMDD_GATE_PHASE;
    d.nq = 2;
    d.qubits[0] = 5;
    d.qubits[1] = 0;
    d.m = 2;
    d.j = 1;
    (void)glimdd_gate_label(&d);
    return 0;
}

/* In a session of (0,2,X) on 2 qubits: SG of X_0, which SG0 does not return as it is, for a gate on qubit 3. */
static int
op1_stop_split_range(const lgs_session_t *S)
{
    (void)S;
    const uint32_t P = 3;
    LIMDD_LIM inner = 0;
    (void)glimdd_split_gate(glimdd_lim_flip_at(0), &P, 1, false, &inner);
    return 0;
}

/* In a session on qisq2: the weights of the phase (R_3)^1, and of (R_16)^1, which Q(zeta_8) does not hold (design 4.1). */
static int
op1_stop_inexact3(const lgs_session_t *S)
{
    (void)S;
    EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO;
    glimdd_dcode_weights(glimdd_dcode_phase(3, 1), &w0, &w1);
    return 0;
}

static int
op1_stop_inexact16(const lgs_session_t *S)
{
    (void)S;
    EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO;
    glimdd_dcode_weights(glimdd_dcode_phase(16, 3), &w0, &w1);
    return 0;
}

/* The stops of D262 and design 4.1, each in a child; how many rows. */
static int
op1_other_stops(uint64_t *nrows)
{
    *nrows = 0;
    for (int which = 0; which < OP1_STOPS_OFF_LACE; which++) {
        if (child_stops(op1_stop_off_lace, &which, op1_stop_text[which], op1_stop_what[which])) return 1;
        (*nrows)++;
    }
    static const struct {
        ops_child_t c;
        const char *text, *what;
    } in_session[] = {
        { { 2, OPS_GX(0, 2), QISQ2_MAP, op1_stop_x_range }, "glimdd: a gate names qubit 2 of a session of 2 qubits", "op1: GL of X on qubit 2 of 2" },
        { { 2, OPS_GD(1, 4), COMP_HASHMAP, op1_stop_phase_range }, "glimdd: a gate names qubit 5 of a session of 2 qubits",
          "op1: GL of CZ on qubits (5, 0) of 2" },
        { { 2, OPS_GX(0, 2), COMP_HASHMAP, op1_stop_split_range }, "glimdd: a gate names qubit 3 of a session of 2 qubits",
          "op1: SG of X_0 for a gate on qubit 3 of 2" },
        { { 1, OPS_GX(0, 8), QISQ2_MAP, op1_stop_inexact3 }, "glimdd: w_m^j is not exact on qisq2 weights (m' must divide 8; here m' = 3)",
          "op1: the weights of (R_3)^1 on qisq2" },
        { { 1, OPS_GD(0, 2), QISQ2_MAP, op1_stop_inexact16 }, "glimdd: w_m^j is not exact on qisq2 weights (m' must divide 8; here m' = 16)",
          "op1: the weights of (R_16)^3 on qisq2" },
    };
    for (size_t i = 0; i < sizeof(in_session) / sizeof(in_session[0]); i++) {
        if (child_stops(ops_child_session, &in_session[i].c, in_session[i].text, in_session[i].what)) return 1;
        (*nrows)++;
    }
    return 0;
}

static int
op1(void)
{
    /* Every row of the part runs, and the part fails at its end if one of its lines has a failure. */
    int bad = 0;

    /* Off Lace first: the stops (forked) and the snap. */
    ops_count_reset();
    if (child_stops(op1_stop_twice, NULL, "glimdd: a gate names qubit 2 twice", "op1: GL on qubits (2, 0, 2)")) return 1;
    if (child_stops(op1_stop_five, NULL, "glimdd: a gate on more than 4 qubits", "op1: GL on 5 qubits")) return 1;
    if (child_stops(op1_stop_qlist_five, NULL, "glimdd: a gate on more than 4 qubits", "op1: glimdd_qlist of 5 qubits")) return 1;
    if (child_stops(op1_stop_qlist_twice, NULL, "glimdd: a gate names qubit 3 twice", "op1: glimdd_qlist of (3, 1, 3)")) return 1;
    printf("op1: stops: GL and glimdd_qlist on a qubit named twice and on 5 qubits, each in a child, exit 1 with design 1.1's message; %" PRIu64
           " checks, %" PRIu64 " failed\n",
           ops_checks, ops_failed);
    bad += ops_failed != 0;

    ops_count_reset();
    uint64_t other_stops = 0;
    if (op1_other_stops(&other_stops)) return 1;
    printf("op1: stops of D262 and design 4.1: %" PRIu64 " rows, each in a child (a session of its own where the call reads one): no qubit,"
           " m = 0, the codes' ranges and kinds, a descriptor of no kind, a qubit outside the session in GL and SG, w_m^j not exact on"
           " qisq2; exit 1 with the message; %" PRIu64 " checks, %" PRIu64 " failed\n",
           other_stops, ops_checks, ops_failed);
    bad += ops_failed != 0;

    ops_count_reset();
    uint64_t snap_rows = 0;
    op1_snap(&snap_rows);
    OPS_CHECK(snap_rows == 88, "op1: snap: %" PRIu64 " rows, not design 1.1's 88", snap_rows);
    printf("op1: snap: %" PRIu64 " rows of glimdd_angle_digit at q in {2, 3, 8, 2^16}, x perturbed by 1e-13 (true) and 1e-9 (false) relative,"
           " negative angles included; %" PRIu64 " checks, %" PRIu64 " failed\n",
           snap_rows, ops_checks, ops_failed);
    bad += ops_failed != 0;

    ops_count_reset();
    uint64_t ndcodes = 0, nucodes = 0;
    if (op1_codes(&ndcodes, &nucodes)) return 1;
    /* The weights on qisq2 in (0,8,X), and on complex there and at the odd q = 3 and 1, where m' = 4 does not divide 2q. */
    static const struct {
        ops_group_t g;
        int backend;
    } wsess[] = { { OPS_GX(0, 8), QISQ2_MAP }, { OPS_GX(0, 8), COMP_HASHMAP }, { OPS_GX(0, 3), COMP_HASHMAP }, { OPS_GD(0, 1), COMP_HASHMAP } };
    uint64_t wrows[4][2];
    memset(wrows, 0, sizeof(wrows));
    for (size_t b = 0; b < sizeof(wsess) / sizeof(wsess[0]); b++)
        if (ops_session(2, wsess[b].g, wsess[b].backend, op1_codes_session, wrows[b])) return 1;
    OPS_CHECK(wrows[2][1] > 0 && wrows[3][1] > 0, "op1: codes: no quarter turn read at q = 3 or q = 1");
    printf("op1: codes: %" PRIu64 " distinct diagonal codes (every (m, j) with m <= 256, the gate ids, both projectors) and %" PRIu64
           " gate codes, one per meaning; qubit lists of 1 to 4 of 8 qubits; the weights of %" PRIu64 " codes on qisq2 in (0,8,X), and on"
           " complex %" PRIu64 " in (0,8,X), %" PRIu64 " in (0,3,X) and %" PRIu64 " in (0,1), %" PRIu64 " and %" PRIu64
           " of the last two quarter turns; %" PRIu64 " checks, %" PRIu64 " failed\n",
           ndcodes, nucodes, wrows[0][0], wrows[1][0], wrows[2][0], wrows[3][0], wrows[2][1], wrows[3][1], ops_checks, ops_failed);
    bad += ops_failed != 0;

    ops_count_reset();
    uint64_t nphase = 0;
    {
        const ops_group_t g = { 0, 8, false };
        if (ops_session(1, g, COMP_HASHMAP, op1_ids_session, &nphase)) return 1;
    }
    printf("op1: ids: glimdd_gateid_phase on gate ids 0 to %u: %" PRIu64 " phases, each the gate table's diag(1, w_m^j), no other; %" PRIu64
           " checks, %" PRIu64 " failed\n",
           (uint32_t)num_static_gates + 63, nphase, ops_checks, ops_failed);
    bad += ops_failed != 0;

    ops_count_reset();
    char in_g[64] = { 0 };
    size_t len = 0;
    for (uint32_t q = 1; q <= 16; q++) {
        for (int b = 0; b < 2; b++) {
            if (b == 0 && 8 % q != 0) continue;
            const ops_group_t g = { 0, q, false };
            int in = 0;
            if (ops_session(1, g, b == 0 ? QISQ2_MAP : COMP_HASHMAP, op1_t_session, &in)) return 1;
            if (in && b == 1) len += (size_t)snprintf(in_g + len, sizeof(in_g) - len, "%s%u", len ? ", " : "", q);
        }
    }
    printf("op1: T = R_8 a label of G(0, q) for q = 1 to 16 at q = %s only (cor:member (i)), on complex and, where q divides 8, on qisq2; %" PRIu64
           " checks, %" PRIu64 " failed\n",
           in_g, ops_checks, ops_failed);
    bad += ops_failed != 0;

    ops_count_reset();
    {
        const ops_group_t g = { 1, 2, true };
        if (ops_session(2, g, QISQ2_MAP, op1_components_session, NULL)) return 1;
    }
    printf("op1: exa:components, group (1,2,X): outer X_0, inner Z_1 CZ_01 by handle, X_0 CZ_01 not l, H_1 l = outer H_1 inner; %" PRIu64
           " checks, %" PRIu64 " failed\n",
           ops_checks, ops_failed);
    bad += ops_failed != 0;

    for (size_t i = 0; i < OP1_GROUPS; i++) {
        for (int b = 0; b < 2; b++) {
            const ops_group_t g = op1_groups[i];
            if (b == 0 && 8 % g.q != 0) continue;
            const int backend = b == 0 ? QISQ2_MAP : COMP_HASHMAP;
            ops_count_reset();
            op1_tally_t t;
            memset(&t, 0, sizeof(t));
            if (ops_session(OP1_N, g, backend, op1_session, &t)) return 1;
            printf("op1 (%u,%u%s) %s: catalogue %" PRIu64 " rows, %" PRIu64 " labels, %" PRIu64 " with no descriptor; crz %" PRIu64 " rows, %" PRIu64
                   " labels, %" PRIu64 " of them at k = 0 with theta in 2 pi Z; SG %" PRIu64 " splits, %" PRIu64 " hoisted; %" PRIu64 " checks, %" PRIu64
                   " failed\n",
                   g.k, g.q, g.x ? ",X" : "", ops_backend_name(backend), t.rows, t.members, t.nodesc, t.crz_rows, t.crz_members, t.crz_k0_2pi,
                   t.splits, t.hoists, ops_checks, ops_failed);
            bad += ops_failed != 0;
        }
    }
    return bad != 0;
}

/* ======================================================================================================
 * Helpers of steps V2 on: the arms of OP8, dense vectors, the canonicity oracle (design 6.3, 4.5) and the
 * test's stand-in for the dispatch (design 7, "Before the dispatch").
 * ====================================================================================================== */

/* GLIMDD_TEST_SCALE=full: the larger sizes of design 6.2 and 6.10. */
static bool
ops_full_scale(void)
{
    const char *s = getenv("GLIMDD_TEST_SCALE");
    return s != NULL && strcmp(s, "full") == 0;
}

/* Design 6.2's grid. */
static const ops_group_t ops_grid[] = {
    OPS_GX(0, 2), OPS_GX(0, 4), OPS_GX(0, 8), OPS_GD(1, 4), OPS_GX(1, 4), OPS_GX(1, 8), OPS_GD(0, 1), OPS_GX(0, 1), OPS_GD(0, 2), OPS_GX(2, 2),
};

#define OPS_GRID (sizeof(ops_grid) / sizeof(ops_grid[0]))

/* OP8's three arms: exact weights, floats, and floats under L2. */
enum { OPS_ARM_QISQ2, OPS_ARM_COMPLEX, OPS_ARM_L2, OPS_ARMS };

static const char *const ops_arm_names[OPS_ARMS] = { "qisq2", "complex", "complex+L2" };

/* Whether an arm runs for a group at n qubits: qisq2 where q divides 8, L2 at n <= 4 (design 6.1's OP8, 6.10). */
static bool
ops_arm_runs(int arm, ops_group_t g, uint32_t n)
{
    if (arm == OPS_ARM_QISQ2) return 8 % g.q == 0;
    if (arm == OPS_ARM_L2) return n <= 4;
    return true;
}

static const char *
ops_arm_of(const lgs_session_t *S)
{
    return ops_arm_names[S->backend == QISQ2_MAP ? OPS_ARM_QISQ2 : S->l2 ? OPS_ARM_L2 : OPS_ARM_COMPLEX];
}

/*
 * A session of the arm, on n qubits: tables of 2^16 buckets up to n = 5 and of 2^19 above (full scale), as a
 * part's rows make labels, stores and nodes with no collection between them (at n = 8 a session of (1,8,X) filled
 * a body table of 2^16 buckets).
 */
static int
ops_arm_session(uint32_t n, ops_group_t g, int arm, int (*fn)(const lgs_session_t *), void *ctx)
{
    lgs_session_t S = lgs_session_of(n, g.k, g.q, arm == OPS_ARM_QISQ2 ? QISQ2_MAP : COMP_HASHMAP, fn);
    S.x = g.x;
    S.l2 = arm == OPS_ARM_L2;
    S.ctx = ctx;
    S.node_t = S.body_t = S.lim_t = S.stab_t = (size_t)1 << (n <= 5 ? 16 : 19);
    S.seed = OPS_SEED ^ ((uint64_t)g.k << 40 | (uint64_t)g.q << 8 | (uint64_t)g.x << 4 | (uint64_t)arm) ^ ((uint64_t)n << 48);
    return lgs_session_run(&S);
}

/* The seed of a corpus state, the same on every arm, so that the arms run one corpus (but the sparse state on qisq2). */
static uint64_t
ops_state_seed(const lgs_session_t *S, uint32_t st)
{
    return lgs_mix(OPS_SEED ^ ((uint64_t)S->k << 48 | (uint64_t)S->q << 24 | (uint64_t)S->x << 20 | (uint64_t)S->n << 8 | st));
}

/* The largest basis of a session of these parts, 2^OPS_MAX_N amplitudes. */
#define OPS_DIM (UINT32_C(1) << OPS_MAX_N)

/* A session's dense vectors: a state's reference and a result's, as doubles and as weights of the session. */
typedef struct {
    lgo_cx v0[OPS_DIM], v1[OPS_DIM];
    EVBDD_WGT w0[OPS_DIM], w1[OPS_DIM];
} ops_bufs_t;

/* glimdd_from_amps's callbacks: a vector of weights, and one of doubles looked up at the leaf. */
static EVBDD_WGT
ops_amp_wgt(uint64_t y, void *ctx)
{
    return ((const EVBDD_WGT *)ctx)[y];
}

static EVBDD_WGT
ops_amp_cx(uint64_t y, void *ctx)
{
    const lgo_cx a = ((const lgo_cx *)ctx)[y];
    return a.re == 0 && a.im == 0 ? EVBDD_ZERO : complex_lookup(a.re, a.im);
}

/* The 2^n amplitudes of e, read at level 0, as weights of the session, in the library's order. */
static void
ops_amps(LIMDD e, uint32_t n, EVBDD_WGT *out)
{
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        for (uint32_t j = 0; j < n; j++) bits[j] = (y >> j) & 1;
        out[y] = limdd_eval(e, bits, n);
    }
}

/* The per-level stored and quasi counts of e, into arrays of OPS_MAX_N zeroed whole first. */
static void
ops_counts(LIMDD e, uint32_t n, size_t *stored, size_t *quasi)
{
    memset(stored, 0, OPS_MAX_N * sizeof(size_t));
    memset(quasi, 0, OPS_MAX_N * sizeof(size_t));
    (void)limdd_quasi_counts(e, stored, quasi, n);
}

static bool
ops_counts_eq(const size_t *s0, const size_t *q0, const size_t *s1, const size_t *q1)
{
    return memcmp(s0, s1, OPS_MAX_N * sizeof(size_t)) == 0 && memcmp(q0, q1, OPS_MAX_N * sizeof(size_t)) == 0;
}

/* Counts as text, "quasi (a,b,..) stored (c,d,..)", for a part's line. */
static void
ops_counts_str(const size_t *stored, const size_t *quasi, uint32_t n, char *buf, size_t size)
{
    size_t len = (size_t)snprintf(buf, size, "quasi (");
    for (uint32_t i = 0; i < n && len < size; i++) len += (size_t)snprintf(buf + len, size - len, "%s%zu", i ? "," : "", quasi[i]);
    if (len < size) len += (size_t)snprintf(buf + len, size - len, ") stored (");
    for (uint32_t i = 0; i < n && len < size; i++) len += (size_t)snprintf(buf + len, size - len, "%s%zu", i ? "," : "", stored[i]);
    if (len < size) snprintf(buf + len, size - len, ")");
}

/* M3's makeedge and M5's gate_root, each summed over the workers (TOGETHER tasks, between operations). */
static void
ops_counters(uint64_t *makeedge, uint64_t *gate_root)
{
    glimdd_stats_t s;
    memset(&s, 0, sizeof(s));
    glimdd_stats_read(&s);
    glimdd_gstats_t g;
    memset(&g, 0, sizeof(g));
    glimdd_gstats_read(&g);
    *makeedge = s.makeedge;
    *gate_root = g.gate_root;
}

/* What the canonicity oracle counts in a part, for its line. */
typedef struct {
    uint64_t rows;        /* results through the oracle */
    uint64_t own_same;    /* floats: the build of the result's own amplitudes gave the result's edge */
    uint64_t dense_other; /* floats: the build of the dense reference has other per-level counts */
    double ratio;         /* the largest drift ratio of design 4.5 */
} ops_oracle_t;

/*
 * The canonicity oracle of design 6.3 (OP8's helper, step V2), in r's session with no collection since r was
 * made: r is the result of g operations on a state whose dense reference is v (2^n doubles) and, on qisq2, w
 * (the same as exact weights of the session), both in the library's order.
 *   every arm  the amplitudes of r within tau(g, n) max(1, |v|_inf) of v, tau = 1e-9 (g + 1) n (design 4.5);
 *              the largest ratio of a difference to that bound is kept for the part's line;
 *   qisq2      r is, as a 64-bit edge, the edge glimdd_from_amps builds of w, and that build adds no node (r's
 *              nodes are every node the state needs, thm:canon (c));
 *   floats     (with L2 or not) the build of r's own amplitudes (limdd_eval's weights) adds no node and has r's
 *              per-level stored and quasi counts, and skip normal form at level 0 leaves r as it is (review-final
 *              N6); whether that build gave r's edge, and whether the build of v has r's counts, are counted,
 *              not asserted (review-impl E2: on floats edges are compared only in OPF, V7).
 * Order-free: the edge comparison is within one session (thm:canon (d), rem:order); counts and amplitudes
 * are read off the edges.
 */
static void
ops_oracle(const lgs_session_t *S, LIMDD r, uint32_t g, lgo_cx *v, EVBDD_WGT *w, ops_oracle_t *o, const char *what)
{
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    EVBDD_WGT amp[OPS_DIM];
    memset(amp, 0, sizeof(amp));
    ops_amps(r, n, amp);
    double vinf = 0, worst = 0;
    for (uint64_t y = 0; y < N; y++) vinf = fmax(vinf, lgo_cabs(v[y]));
    const double bound = 1e-9 * (double)(g + 1) * (double)n * fmax(1.0, vinf);
    for (uint64_t y = 0; y < N; y++) {
        const complex_t c = weight_as_complex(amp[y]);
        worst = fmax(worst, lgo_cabs(lgo_csub(lgo_c((double)c.r, (double)c.i), v[y])) / bound);
    }
    o->rows++;
    if (worst > o->ratio) o->ratio = worst;
    OPS_CHECK(worst <= 1.0, "%s: an amplitude lies %.3g times design 4.5's bound from the dense result", what, worst);

    size_t st0[OPS_MAX_N], qu0[OPS_MAX_N], st1[OPS_MAX_N], qu1[OPS_MAX_N];
    ops_counts(r, n, st0, qu0);
    const size_t nodes = limdd_node_table_count();
    if (S->backend == QISQ2_MAP) {
        const LIMDD b = glimdd_from_amps(ops_amp_wgt, w);
        const size_t added = limdd_node_table_count() - nodes;
        OPS_CHECK(b == r, "%s: not the edge glimdd_from_amps builds of the dense result", what);
        OPS_CHECK(added == 0, "%s: glimdd_from_amps of the dense vector made %zu new nodes", what, added);
        return;
    }
    const LIMDD b = glimdd_from_amps(ops_amp_wgt, amp);
    const size_t added = limdd_node_table_count() - nodes;
    OPS_CHECK(added == 0, "%s: glimdd_from_amps of the result's own amplitudes made %zu new nodes", what, added);
    ops_counts(b, n, st1, qu1);
    OPS_CHECK(ops_counts_eq(st0, qu0, st1, qu1), "%s: the build of the result's own amplitudes has other per-level counts", what);
    if (b == r) o->own_same++;
    OPS_CHECK(glimdd_edge_canonical(0, r) == r, "%s: skip normal form at level 0 moves the result", what);
    const LIMDD d = glimdd_from_amps(ops_amp_cx, v);
    ops_counts(d, n, st1, qu1);
    if (!ops_counts_eq(st0, qu0, st1, qu1)) o->dense_other++;
}

/* The float oracle's informational numbers, after "float info:" (they follow the weight table's merging). */
static void
ops_oracle_info(const ops_oracle_t *o, char *buf, size_t size)
{
    snprintf(buf, size, "float info: largest drift ratio %.2e, %" PRIu64 " own builds the result's edge, %" PRIu64
                        " results with counts unlike the dense build's",
             o->ratio, o->own_same, o->dense_other);
}

/* The phases the dispatch names by gate id (design 1.1, 2.8): their (m, j) is read back through glimdd_gateid_phase. */
static uint32_t
ops_phase_id(uint32_t m, uint32_t j)
{
    if (m == 2 && j == 1) return GATEID_Z;
    if (m == 4 && j == 1) return GATEID_S;
    if (m == 4 && j == 3) return GATEID_Sdag;
    if (m == 8 && j == 1) return GATEID_T;
    if (m == 8 && j == 7) return GATEID_Tdag;
    return UINT32_MAX;
}

/*
 * The test's stand-in for the dispatch until it lands (design 7, "Before the dispatch"), for a gate that is a
 * label of the group: ops_labels finds its labels by glimdd_gate_label on each of its descriptors (design 1.1,
 * 2.8): a phase on its qubits, its (m, j) read back through glimdd_gateid_phase where the dispatch names it by
 * a gate id (z, s, sdg, t, tdg and their controlled forms); rz by its phase, its scalar w_2m^-j apart; crz by
 * its two phases, (2m, -j) on the control and (m, j) on both; x and y by their kinds; no gate given by its
 * entries. Returns how many labels, 0 if a descriptor is none (the gate is outside G: its recursion is a later
 * step's). ops_apply then applies them to e: rz's scalar first by glimdd_scale, looked up just before by the
 * phase code's rule (design 4.1, 4.2), then each label by glimdd_apply_label. Plain functions: no collection
 * between them, and e needs no protection inside.
 */
static uint32_t
ops_labels(const lgo5_gate_t *g, const uint32_t *qs, LIMDD_LIM L[2])
{
    L[0] = L[1] = 0;
    switch (g->kind) {
    case LGO5_PHASE: {
        uint32_t m = g->m, j = g->j;
        const uint32_t id = ops_phase_id(m, j);
        if (id != UINT32_MAX) {
            const bool is = glimdd_gateid_phase(id, &m, &j);
            OPS_CHECK(is, "gate id %u is no phase to glimdd_gateid_phase", id);
            if (!is) return 0;
        }
        L[0] = op1_phase_label(qs, g->nq, m, j);
        return L[0] != 0;
    }
    case LGO5_RZ:
        L[0] = op1_phase_label(qs, 1, g->m, g->j);
        return L[0] != 0;
    case LGO5_CRZ: {
        const uint32_t m2 = 2 * g->m;
        L[0] = op1_phase_label(qs, 1, m2, (m2 - g->j % m2) % m2);
        L[1] = op1_phase_label(qs, 2, g->m, g->j);
        return L[0] != 0 && L[1] != 0 ? 2 : 0;
    }
    case LGO5_CU:
        if (g->nq == 1 && g->ufrom == LGO5_U_ID && (g->gateid == GATEID_X || g->gateid == GATEID_Y)) {
            limdd_gate_desc_t d;
            memset(&d, 0, sizeof(d));
            d.kind = g->gateid == GATEID_X ? LIMDD_GATE_X : LIMDD_GATE_Y;
            d.nq = 1;
            d.qubits[0] = qs[0];
            L[0] = glimdd_gate_label(&d);
            return L[0] != 0;
        }
        return 0;
    case LGO5_SWAP:
        return 0;
    }
    return 0;
}

static LIMDD
ops_apply(LIMDD e, const lgo5_gate_t *g, const LIMDD_LIM *L, uint32_t nl)
{
    if (g->kind == LGO5_RZ) {
        const uint32_t m2 = 2 * g->m;
        EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO;
        glimdd_dcode_weights(glimdd_dcode_phase(m2, (m2 - g->j % m2) % m2), &w0, &w1);
        e = glimdd_scale(e, w1);
    }
    for (uint32_t i = 0; i < nl; i++) e = glimdd_apply_label(e, L[i]);
    return e;
}

/* A state of the corpus in its session: its dense reference into B->v0 (and B->w0 on qisq2), and its build. */
static bool
ops_state(const lgs_session_t *S, lgo5_state_t st, ops_bufs_t *B, LIMDD *e)
{
    const uint64_t seed = ops_state_seed(S, (uint32_t)st);
    if (S->backend == QISQ2_MAP && !lgo5_state_wgt(st, S->n, S->q, seed, B->w0)) return false;
    lgo5_state_cx(st, S->n, S->q, seed, B->v0);
    *e = S->backend == QISQ2_MAP ? glimdd_from_amps(ops_amp_wgt, B->w0) : glimdd_from_amps(ops_amp_cx, B->v0);
    return true;
}

/* The scalars of the scale rows, as weights of the session and as doubles; e^{0.3 i} on floats only. */
enum { OPS_LAM_ONE, OPS_LAM_TWO, OPS_LAM_MINUS_ONE, OPS_LAM_HALF_I, OPS_LAM_W8_3, OPS_LAM_E03I, OPS_LAM_ZERO };

static bool
ops_scalar(const lgs_session_t *S, int which, EVBDD_WGT *w, lgo_cx *c, const char **name)
{
    const bool exact = S->backend == QISQ2_MAP;
    switch (which) {
    case OPS_LAM_ONE: *w = EVBDD_ONE; *c = lgo_c(1, 0); *name = "1"; return true;
    case OPS_LAM_TWO: *w = exact ? qisq2_lookup(2, 1, 0, 1, 0, 1, 0, 1) : complex_lookup(2.0, 0.0); *c = lgo_c(2, 0); *name = "2"; return true;
    case OPS_LAM_MINUS_ONE: *w = EVBDD_MIN_ONE; *c = lgo_c(-1, 0); *name = "-1"; return true;
    case OPS_LAM_HALF_I: *w = exact ? qisq2_lookup(0, 1, 0, 1, 1, 2, 0, 1) : complex_lookup(0.0, 0.5); *c = lgo_c(0, 0.5); *name = "i/2"; return true;
    case OPS_LAM_W8_3: *w = lgo5_omega8_wgt(3); *c = lgo_omega(8, 3); *name = "w_8^3"; return true;
    case OPS_LAM_E03I:
        if (exact) return false;
        *w = complex_lookup(cos(0.3), sin(0.3));
        *c = lgo_c(cos(0.3), sin(0.3));
        *name = "e^{0.3 i}";
        return true;
    case OPS_LAM_ZERO: *w = EVBDD_ZERO; *c = lgo_c(0, 0); *name = "0"; return true;
    }
    return false;
}

/*
 * Design 6.3's oracle needs the rows' results in their session, and design 1.2's count rows need M3's makeedge and M5's
 * gate_root around each root label. Their sums over the workers are TOGETHER tasks, which at 8 workers cost about a
 * millisecond each; so a part applies a batch of rows first (a state's), checks each row on what its own worker counted
 * (the root-label path, the scalar product and the basis states make no Lace call, so every count of a row lands on the
 * worker that ran it), checks the workers' sums once over the batch (so that a count on any other worker shows too),
 * and only then puts each held result through the dense comparison and the oracle, whose builds call MakeEdge on any
 * worker. The results are held on the worker's refs stack until the batch ends.
 */
typedef struct {
    LIMDD r;
    const lgo5_gate_t *gate; /* a gate row; NULL for a scale or basis row */
    uint32_t qs[4];
    uint32_t nl;             /* root labels applied */
    int lam;                 /* a scale row's scalar */
    uint64_t basis;          /* a basis row's state */
    uint32_t g;              /* operations since the state's build, for design 4.5's rule */
} ops_held_t;

typedef struct {
    ops_held_t *v;
    size_t n, cap;
    uint64_t me0, gr0, gen0; /* the workers' sums and the generation at the batch's start */
    uint64_t me_want, gr_want;
} ops_batch_t;

/* What the calling worker's own blocks counted: M3's makeedge and M5's gate_root, 0 before a block exists. */
static void
ops_own(uint64_t *makeedge, uint64_t *gate_root)
{
    *makeedge = glimdd_tls_block != NULL ? glimdd_tls_block->stats.makeedge : 0;
    *gate_root = glimdd_gtls_block != NULL ? glimdd_gtls_block->stats.gate_root : 0;
}

static void
ops_batch_open(ops_batch_t *b)
{
    memset(b, 0, sizeof(*b));
    b->gen0 = limdd_lim_generation();
    ops_counters(&b->me0, &b->gr0);
}

/* Holds a row's result: pushed on the refs stack, kept for the oracle. */
static int
ops_batch_hold(ops_batch_t *b, const ops_held_t *h)
{
    if (b->n == b->cap) {
        b->cap = b->cap ? 2 * b->cap : 64;
        ops_held_t *v = (ops_held_t *)realloc(b->v, b->cap * sizeof(ops_held_t));
        test_assert(v != NULL);
        b->v = v;
    }
    b->v[b->n++] = *h;
    (void)limdd_refs_push(h->r);
    return 0;
}

/* The workers' sums over the batch: makeedge and gate_root moved by what its rows expected, and no collection. */
static void
ops_batch_sums(const ops_batch_t *b, const char *what)
{
    uint64_t me1 = 0, gr1 = 0;
    ops_counters(&me1, &gr1);
    OPS_CHECK(me1 - b->me0 == b->me_want && gr1 - b->gr0 == b->gr_want,
              "%s: over the batch the workers counted %" PRIu64 " MakeEdge calls and %" PRIu64 " root labels, its rows %" PRIu64 " and %" PRIu64, what,
              me1 - b->me0, gr1 - b->gr0, b->me_want, b->gr_want);
    OPS_CHECK(limdd_lim_generation() == b->gen0, "%s: a collection ran inside the batch", what);
}

static void
ops_batch_end(ops_batch_t *b, const char *what)
{
    OPS_CHECK(limdd_lim_generation() == b->gen0, "%s: a collection ran inside the batch's oracle", what);
    limdd_refs_pop((long)b->n);
    free(b->v);
    memset(b, 0, sizeof(*b));
}

/* A row's name, for its failures. */
static void
ops_held_name(const lgs_session_t *S, const char *part, const char *sname, const ops_held_t *h, char *buf, size_t size)
{
    EVBDD_WGT w = EVBDD_ZERO;
    lgo_cx c = lgo_c(0, 0);
    const char *lname = "?";
    int len = snprintf(buf, size, "%s (%u,%u%s) %s n=%u: ", part, S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n);
    if (len < 0 || (size_t)len >= size) return;
    if (h->gate != NULL) {
        char at[32];
        op1_placement_str(h->qs, h->gate->nq, at, sizeof(at));
        snprintf(buf + len, size - (size_t)len, "%s on %s of %s", h->gate->name, at, sname);
    } else if (h->lam >= 0) {
        (void)ops_scalar(S, h->lam, &w, &c, &lname);
        snprintf(buf + len, size - (size_t)len, "%s times %s", sname, lname);
    } else {
        snprintf(buf + len, size - (size_t)len, "the basis state %#" PRIx64, h->basis);
    }
}

/*
 * The dense reference of a held row into B->v1 (and B->w1 on qisq2), from the state's B->v0 (B->w0): the gate applied
 * densely (limdd_gen_oracle_m5.h), lambda times the state, or the basis vector.
 */
static int
ops_held_reference(const lgs_session_t *S, const ops_held_t *h, ops_bufs_t *B)
{
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    if (h->gate != NULL) {
        memcpy(B->v1, B->v0, (size_t)N * sizeof(lgo_cx));
        test_assert(lgo5_apply_cx(h->gate, h->qs, n, B->v1));
        if (exact) {
            memcpy(B->w1, B->w0, (size_t)N * sizeof(EVBDD_WGT));
            test_assert(lgo5_apply_wgt(h->gate, h->qs, n, B->w1));
        }
    } else if (h->lam >= 0) {
        EVBDD_WGT lam = EVBDD_ZERO;
        lgo_cx lc = lgo_c(0, 0);
        const char *lname = "";
        test_assert(ops_scalar(S, h->lam, &lam, &lc, &lname));
        for (uint64_t y = 0; y < N; y++) B->v1[y] = lgo_cmul(lc, B->v0[y]);
        if (exact)
            for (uint64_t y = 0; y < N; y++) B->w1[y] = B->w0[y] == EVBDD_ZERO || lam == EVBDD_ZERO ? EVBDD_ZERO : wgt_mul(B->w0[y], lam);
    } else {
        for (uint64_t y = 0; y < N; y++) {
            B->v1[y] = lgo_c(y == h->basis ? 1 : 0, 0);
            B->w1[y] = y == h->basis ? EVBDD_ONE : EVBDD_ZERO;
        }
    }
    return 0;
}

/* The batch's results through the dense comparison and the oracle, then the batch's end. */
static int
ops_batch_oracle(const lgs_session_t *S, ops_batch_t *b, ops_bufs_t *B, ops_oracle_t *o, const char *part, const char *sname)
{
    char what[192];
    for (size_t i = 0; i < b->n; i++) {
        ops_held_name(S, part, sname, &b->v[i], what, sizeof(what));
        if (ops_held_reference(S, &b->v[i], B)) return 1;
        ops_oracle(S, b->v[i].r, b->v[i].g, B->v1, B->w1, o, what);
    }
    snprintf(what, sizeof(what), "%s (%u,%u%s) %s n=%u: %s", part, S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, sname);
    ops_batch_end(b, what);
    return 0;
}

/*
 * A scale row (the scalar case of the note's cor:gate-root; design 3.2), its result held in the batch: lambda e, e a
 * state's edge after g0 operations, or the zero edge. lambda = 0 or a zero e gives the zero edge; otherwise (lambda A,
 * t): e's target and group part, the scalar lambda times A's, the per-level counts kept. Either way no MakeEdge call, no
 * node and no root label on the row's worker. The oracle comes with the batch's.
 */
static int
ops_scale_row(const lgs_session_t *S, LIMDD e, ops_batch_t *b, uint32_t g0, int which, uint64_t *rows, const char *part, const char *sname)
{
    EVBDD_WGT lam = EVBDD_ZERO;
    lgo_cx lc = lgo_c(0, 0);
    const char *lname = "";
    if (!ops_scalar(S, which, &lam, &lc, &lname)) return 0;
    const uint32_t n = S->n;
    ops_held_t h;
    memset(&h, 0, sizeof(h));
    h.lam = which;
    h.g = g0 + 1;
    char what[192];
    ops_held_name(S, part, sname, &h, what, sizeof(what));
    size_t st0[OPS_MAX_N], qu0[OPS_MAX_N], st1[OPS_MAX_N], qu1[OPS_MAX_N];
    ops_counts(e, n, st0, qu0);
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0;
    ops_own(&me0, &gr0);
    const size_t nodes0 = limdd_node_table_count();
    h.r = glimdd_scale(e, lam);
    const size_t nodes1 = limdd_node_table_count();
    ops_own(&me1, &gr1);
    (*rows)++;
    OPS_CHECK(me1 == me0 && nodes1 == nodes0 && gr1 == gr0, "%s: %" PRIu64 " MakeEdge calls, %zu nodes made, gate_root counted %" PRIu64, what,
              me1 - me0, nodes1 - nodes0, gr1 - gr0);
    if (lam == EVBDD_ZERO || limdd_edge_is_zero(e)) {
        OPS_CHECK(h.r == limdd_zero_edge(), "%s: not the zero edge", what);
    } else {
        const LIMDD_LIM A = limdd_label(e), R = limdd_label(h.r);
        OPS_CHECK(limdd_target(h.r) == limdd_target(e) && glimdd_lim_body(R) == glimdd_lim_body(A), "%s: not on e's target and group part", what);
        const complex_t a = weight_as_complex(glimdd_lim_weight(A)), c = weight_as_complex(glimdd_lim_weight(R));
        const lgo_cx want = lgo_cmul(lc, lgo_c((double)a.r, (double)a.i));
        OPS_CHECK(lgo_cabs(lgo_csub(lgo_c((double)c.r, (double)c.i), want)) <= 1e-12 * fmax(1.0, lgo_cabs(want)), "%s: the scalar is not lambda times A's",
                  what);
        ops_counts(h.r, n, st1, qu1);
        OPS_CHECK(ops_counts_eq(st0, qu0, st1, qu1), "%s: the per-level counts changed", what);
    }
    return ops_batch_hold(b, &h);
}

/* ======================================================================================================
 * OP2 (step V2; design 6.1, 1.2). Asserts the note's cor:gate-root, and rem:gate-cost's "the reduction is
 * needed" (a root label left out of skip normal form fails the oracle: by edge on qisq2, by skip normal form at
 * level 0 on floats; 6.7's no_snf_root).
 *   gates   in every group of design 6.2's grid, n = 1 to 5 (8 at full scale), every corpus state, each arm:
 *           every catalogue gate whose descriptors are all labels of the group (ops_labels), on every
 *           ordered placement, applied as root labels (ops_apply): M3's makeedge counter, the node table's
 *           count, the target and the per-level stored and quasi counts unchanged, gate_root up by the labels
 *           applied (on the row's worker, and summed over the workers for the state's batch), the dense
 *           comparison and the canonicity oracle (ops_oracle); and each such gate on the zero edge, which stays
 *           the zero edge with nothing counted; and (labels-fix) the zero map applied as a root label to the
 *           zero edge and to every state, the zero edge with nothing counted (D265 (a), (b)).
 *   scalar  every state times 2 and w_8^3, and on floats e^{0.3 i}: (lambda A, t), the scalar case
 *           (ops_scale_row).
 *   stop    glimdd_apply_label on the label 0, which glimdd_gate_label returns for a gate outside the group, stops
 *           the run with its message (in a forked child).
 * The gates of the catalogue outside the group are left to the recursions (V3 to V5); OP1 asserts that GL
 * tells them apart.
 * ====================================================================================================== */

/* What a part of rows counts over its sessions of one (group, arm). */
typedef struct {
    ops_oracle_t o;
    uint64_t sessions, states, rows, labels, zero_rows, zmap_rows, scale_rows, basis_rows;
    bool member[LGO5_GATES];
} ops_tally_t;

/*
 * RL by the zero map, LIMDD_LIM_ZERO, on e (D265 (a), (b); labels-fix): the product U A is the zero map, so the zero
 * edge, with no root label counted, no MakeEdge call and no node, on the zero edge (RL0) and on every state (RL1).
 * The workers' sums of the batch see the same, as the row adds nothing to what the batch expects.
 */
static void
op2_zero_map_row(const lgs_session_t *S, ops_tally_t *t, LIMDD e, const char *sname)
{
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0;
    ops_own(&me0, &gr0);
    const size_t nodes0 = limdd_node_table_count();
    const LIMDD r = glimdd_apply_label(e, LIMDD_LIM_ZERO);
    const size_t nodes1 = limdd_node_table_count();
    ops_own(&me1, &gr1);
    t->zmap_rows++;
    OPS_CHECK(r == limdd_zero_edge() && me1 == me0 && gr1 == gr0 && nodes1 == nodes0,
              "op2 (%u,%u%s) %s n=%u: the zero map on %s: not the zero edge with nothing counted (%" PRIu64 " root labels, %" PRIu64
              " MakeEdge calls, %zu nodes)",
              S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, sname, gr1 - gr0, me1 - me0, nodes1 - nodes0);
}

/* One gate row of OP2: the gate's labels L on the placement qs of e, whose counts are st0, qu0; its result held in b. */
static int
op2_gate_row(const lgs_session_t *S, ops_tally_t *t, LIMDD e, const size_t *st0, const size_t *qu0, ops_batch_t *b, const lgo5_gate_t *gate,
             const uint32_t *qs, const LIMDD_LIM *L, uint32_t nl, const char *sname)
{
    const uint32_t n = S->n;
    ops_held_t h;
    memset(&h, 0, sizeof(h));
    h.gate = gate;
    for (uint32_t i = 0; i < gate->nq; i++) h.qs[i] = qs[i];
    h.nl = nl;
    h.lam = -1;
    h.g = nl + (gate->kind == LGO5_RZ);
    char what[192];
    ops_held_name(S, "op2", sname, &h, what, sizeof(what));
    size_t st1[OPS_MAX_N], qu1[OPS_MAX_N];
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0;
    ops_own(&me0, &gr0);
    const size_t nodes0 = limdd_node_table_count();
    h.r = ops_apply(e, gate, L, nl);
    const size_t nodes1 = limdd_node_table_count();
    ops_own(&me1, &gr1);
    t->rows++;
    t->labels += nl;
    b->gr_want += nl;
    OPS_CHECK(me1 == me0, "%s: %" PRIu64 " MakeEdge calls", what, me1 - me0);
    OPS_CHECK(nodes1 == nodes0, "%s: %zu nodes made", what, nodes1 - nodes0);
    OPS_CHECK(gr1 - gr0 == nl, "%s: gate_root counted %" PRIu64 " for %u root labels", what, gr1 - gr0, nl);
    OPS_CHECK(limdd_target(h.r) == limdd_target(e), "%s: the target changed", what);
    ops_counts(h.r, n, st1, qu1);
    OPS_CHECK(ops_counts_eq(st0, qu0, st1, qu1), "%s: the per-level counts changed", what);
    return ops_batch_hold(b, &h);
}

/* Every member gate on the zero edge, at its first placement: the zero edge, and nothing counted. */
static int
op2_zero_rows(const lgs_session_t *S, ops_tally_t *t)
{
    ops_batch_t b;
    ops_batch_open(&b);
    for (uint32_t i = 0; i < LGO5_GATES; i++) {
        const lgo5_gate_t *gate = lgo5_gate(i);
        if (gate->nq > S->n || (S->backend == QISQ2_MAP && !gate->exact)) continue;
        uint32_t qs[4] = { 0, 0, 0, 0 };
        if (op1_first_placement(qs, gate->nq, S->n)) return 1;
        LIMDD_LIM L[2] = { 0, 0 };
        const uint32_t nl = ops_labels(gate, qs, L);
        if (nl == 0) continue;
        uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0;
        ops_own(&me0, &gr0);
        const LIMDD r = ops_apply(limdd_zero_edge(), gate, L, nl);
        ops_own(&me1, &gr1);
        t->zero_rows++;
        OPS_CHECK(r == limdd_zero_edge() && me1 == me0 && gr1 == gr0, "op2 (%u,%u%s) %s n=%u: %s on the zero edge: not the zero edge with nothing counted",
                  S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, gate->name);
    }
    op2_zero_map_row(S, t, limdd_zero_edge(), "the zero edge");
    char what[96];
    snprintf(what, sizeof(what), "op2 (%u,%u%s) %s n=%u: the zero edge", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n);
    ops_batch_sums(&b, what);
    ops_batch_end(&b, what);
    return 0;
}

static int
op2_session(const lgs_session_t *S)
{
    ops_tally_t *const t = (ops_tally_t *)S->ctx;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    t->sessions++;
    int rc = op2_zero_rows(S, t);
    for (int st = 0; st < LGO5_STATES && rc == 0; st++) {
        if (!ops_state(S, (lgo5_state_t)st, B, &e)) continue;
        t->states++;
        const char *sname = lgo5_state_name((lgo5_state_t)st);
        size_t st0[OPS_MAX_N], qu0[OPS_MAX_N];
        ops_counts(e, S->n, st0, qu0);
        ops_batch_t b;
        ops_batch_open(&b);
        for (uint32_t i = 0; i < LGO5_GATES && rc == 0; i++) {
            const lgo5_gate_t *gate = lgo5_gate(i);
            if (gate->nq > S->n || (S->backend == QISQ2_MAP && !gate->exact)) continue;
            uint32_t qs[4] = { 0, 0, 0, 0 };
            if (op1_first_placement(qs, gate->nq, S->n)) {
                rc = 1;
                break;
            }
            do {
                LIMDD_LIM L[2] = { 0, 0 };
                const uint32_t nl = ops_labels(gate, qs, L);
                if (nl == 0) continue;
                t->member[i] = true;
                rc = op2_gate_row(S, t, e, st0, qu0, &b, gate, qs, L, nl, sname);
            } while (rc == 0 && op1_next_placement(qs, gate->nq, S->n));
        }
        static const int lams[] = { OPS_LAM_TWO, OPS_LAM_W8_3, OPS_LAM_E03I };
        for (size_t a = 0; a < sizeof(lams) / sizeof(lams[0]) && rc == 0; a++) rc = ops_scale_row(S, e, &b, 0, lams[a], &t->scale_rows, "op2", sname);
        if (rc == 0) op2_zero_map_row(S, t, e, sname);
        if (rc == 0) {
            char what[96];
            snprintf(what, sizeof(what), "op2 (%u,%u%s) %s n=%u: %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, sname);
            ops_batch_sums(&b, what);
            rc = ops_batch_oracle(S, &b, B, &t->o, "op2", sname);
        }
    }
    limdd_refs_popptr(1);
    free(B);
    return rc;
}

/* Runs fn over n = 1 to 5 (8 at full scale) in every group of the grid on each arm, a line per (group, arm). */
static int
ops_grid_part(const char *part, int (*fn)(const lgs_session_t *), int (*line)(const char *, ops_group_t, int, const ops_tally_t *))
{
    const uint32_t nmax = ops_full_scale() ? OPS_MAX_N : 5;
    int bad = 0;
    for (size_t i = 0; i < OPS_GRID; i++) {
        for (int arm = 0; arm < OPS_ARMS; arm++) {
            ops_count_reset();
            ops_tally_t t;
            memset(&t, 0, sizeof(t));
            for (uint32_t n = 1; n <= nmax; n++) {
                if (!ops_arm_runs(arm, ops_grid[i], n)) continue;
                if (ops_arm_session(n, ops_grid[i], arm, fn, &t)) return 1;
            }
            if (t.sessions == 0) continue;
            bad += line(part, ops_grid[i], arm, &t);
        }
    }
    return bad != 0;
}

static int
op2_line(const char *part, ops_group_t g, int arm, const ops_tally_t *t)
{
    uint32_t members = 0;
    for (uint32_t i = 0; i < LGO5_GATES; i++) members += t->member[i];
    char info[192] = "exact oracle";
    if (arm != OPS_ARM_QISQ2) ops_oracle_info(&t->o, info, sizeof(info));
    printf("%s (%u,%u%s) %s: %" PRIu64 " sessions, %" PRIu64 " states; %" PRIu64 " rows of %u gates of the catalogue that are labels here, %" PRIu64
           " root labels, %" PRIu64 " on the zero edge, %" PRIu64 " by the zero map; %" PRIu64 " scalar rows; %" PRIu64 " results through the oracle; %s; %" PRIu64
           " checks, %" PRIu64 " failed\n",
           part, g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->sessions, t->states, t->rows, members, t->labels, t->zero_rows, t->zmap_rows, t->scale_rows,
           t->o.rows, info, ops_checks, ops_failed);
    return ops_failed != 0;
}

/* RL on the label 0, glimdd_gate_label's answer for a gate outside the group, which names no gate: it stops the run. */
static void
op2_stop_label0(const void *arg)
{
    (void)arg;
    (void)glimdd_apply_label(0, 0);
}

static int
op2(void)
{
    /* Off Lace first: the stop, in a forked child. */
    ops_count_reset();
    if (child_stops(op2_stop_label0, NULL, "glimdd: glimdd_apply_label on label 0, which names no gate of the group",
                    "op2: glimdd_apply_label on label 0"))
        return 1;
    printf("op2: stop: glimdd_apply_label on the label 0 (no gate) in a child, exit 1 with its message; %" PRIu64 " checks, %" PRIu64 " failed\n",
           ops_checks, ops_failed);
    const int bad = ops_failed != 0;
    return ops_grid_part("op2", op2_session, op2_line) || bad;
}

/* ======================================================================================================
 * OP5 (steps V2, V3, V4 and V6; design 6.1, 3). At V2 its scale and basis-state rows. The scale rows assert
 * the note's cor:gate-root, its scalar case (the paragraph Operations of sec:gates); the basis-state rows
 * design 3.5 (no statement of the note).
 *   scale   in every group of design 6.2's grid, n = 1 to 5 (8 at full scale), each arm: every corpus state
 *           times 1, -1, i/2 and 0, and the zero edge times 2 (ops_scale_row).
 *   basis   every basis state |b> by glimdd_basis_state: n MakeEdge calls on the row's worker (n per state
 *           summed over the workers for the batch), the dense comparison and the canonicity oracle.
 * ====================================================================================================== */

static int
op5_basis_row(const lgs_session_t *S, ops_tally_t *t, uint64_t basis, ops_batch_t *b)
{
    const uint32_t n = S->n;
    ops_held_t h;
    memset(&h, 0, sizeof(h));
    h.lam = -1;
    h.basis = basis;
    h.g = 1;
    char what[128];
    ops_held_name(S, "op5", "", &h, what, sizeof(what));
    bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
    for (uint32_t j = 0; j < n; j++) bits[j] = (basis >> j) & 1;
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0;
    ops_own(&me0, &gr0);
    h.r = glimdd_basis_state(bits);
    ops_own(&me1, &gr1);
    t->basis_rows++;
    b->me_want += n;
    OPS_CHECK(me1 - me0 == n && gr1 == gr0, "%s: %" PRIu64 " MakeEdge calls, not n, or gate_root counted", what, me1 - me0);
    return ops_batch_hold(b, &h);
}

static int
op5_session(const lgs_session_t *S)
{
    ops_tally_t *const t = (ops_tally_t *)S->ctx;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    t->sessions++;
    int rc = 0;
    static const int lams[] = { OPS_LAM_ONE, OPS_LAM_MINUS_ONE, OPS_LAM_HALF_I, OPS_LAM_ZERO };
    char what[96];
    for (int st = 0; st < LGO5_STATES && rc == 0; st++) {
        if (!ops_state(S, (lgo5_state_t)st, B, &e)) continue;
        t->states++;
        const char *sname = lgo5_state_name((lgo5_state_t)st);
        ops_batch_t b;
        ops_batch_open(&b);
        for (size_t a = 0; a < sizeof(lams) / sizeof(lams[0]) && rc == 0; a++) rc = ops_scale_row(S, e, &b, 0, lams[a], &t->scale_rows, "op5", sname);
        if (rc != 0) break;
        snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, sname);
        ops_batch_sums(&b, what);
        rc = ops_batch_oracle(S, &b, B, &t->o, "op5", sname);
    }
    /* The zero edge times 2, and the basis states, against zero vectors and basis vectors. */
    for (uint64_t y = 0; y < (UINT64_C(1) << S->n); y++) {
        B->v0[y] = lgo_c(0, 0);
        B->w0[y] = EVBDD_ZERO;
    }
    e = limdd_zero_edge();
    if (rc == 0) {
        ops_batch_t b;
        ops_batch_open(&b);
        rc = ops_scale_row(S, e, &b, 0, OPS_LAM_TWO, &t->scale_rows, "op5", "the zero edge");
        for (uint64_t basis = 0; basis < (UINT64_C(1) << S->n) && rc == 0; basis++) rc = op5_basis_row(S, t, basis, &b);
        if (rc == 0) {
            snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the zero edge and the basis states", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n);
            ops_batch_sums(&b, what);
            rc = ops_batch_oracle(S, &b, B, &t->o, "op5", "the zero edge");
        }
    }
    limdd_refs_popptr(1);
    free(B);
    return rc;
}

static int
op5_line(const char *part, ops_group_t g, int arm, const ops_tally_t *t)
{
    char info[192] = "exact oracle";
    if (arm != OPS_ARM_QISQ2) ops_oracle_info(&t->o, info, sizeof(info));
    printf("%s (%u,%u%s) %s: %" PRIu64 " sessions, %" PRIu64 " states; %" PRIu64 " scale rows (times 1, -1, i/2 and 0, and the zero edge times 2), %" PRIu64
           " basis states; %" PRIu64 " results through the oracle; %s; %" PRIu64 " checks, %" PRIu64 " failed\n",
           part, g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->sessions, t->states, t->scale_rows, t->basis_rows, t->o.rows, info, ops_checks,
           ops_failed);
    return ops_failed != 0;
}

static int
op5(void)
{
    return ops_grid_part("op5", op5_session, op5_line);
}

/* ======================================================================================================
 * OP10 (steps V1 to V5; design 6.1, 1.3): the literal rows, each in a session of its own. At V1 the Y row,
 * which asserts the note's cor:member (iii): Y is -i Z X in (0,2,X), the scalar -i included, and no label
 * of (0,3,X), (0,2) or (0,1,X).
 * ====================================================================================================== */

static int
op10_y_session(const lgs_session_t *S)
{
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = LIMDD_GATE_Y;
    d.nq = 1;
    d.qubits[0] = 1;
    const uint64_t gen0 = limdd_lim_generation();
    const LIMDD_LIM L = glimdd_gate_label(&d);
    const bool want = S->x && S->q % 2 == 0;
    OPS_CHECK((L != 0) == want, "op10: Y in (%u,%u%s): %s, wanted %s", S->k, S->q, S->x ? ",X" : "", L != 0 ? "a label" : "none",
              want ? "a label" : "none");
    ops_no_collection(gen0, "op10: Y");
    if (L == 0 || !want) return 0;
    /* -i Z_1 X_1: the flip on 1, the digit q/2 on {1}, the scalar -i, by handle. */
    glimdd_set_t s;
    memset(&s, 0, sizeof(s));
    s.r = 1;
    s.a[0] = 1;
    const uint64_t key = glimdd_set_skey(&s);
    const glimdd_dig_t dig = (glimdd_dig_t)(S->q / 2);
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    glimdd_xmask_flip(&x, 1);
    const bool exact = S->backend == QISQ2_MAP;
    const EVBDD_WGT minus_i = exact ? qisq2_lookup(0, 1, 0, 1, -1, 1, 0, 1) : complex_lookup(0.0, -1.0);
    OPS_CHECK(ops_lim_same(exact, L, glimdd_lim_make(&x, 1, &key, &dig, minus_i)), "op10: Y in (%u,%u,X) is not -i Z X", S->k, S->q);
    /* And it is Y = [[0, -i], [i, 0]] on qubit 1. */
    ops_lim_t r;
    if (ops_lim_read(L, &r)) return 1;
    const lgo_cx Y[4] = { lgo_c(0, 0), lgo_c(0, -1), lgo_c(0, 1), lgo_c(0, 0) };
    const uint32_t qs[1] = { 1 };
    OPS_CHECK(ops_lim_is_matrix(&r, S->q, qs, 1, Y, lgo_c(1, 0), OP1_TOL), "op10: Y's label in (%u,%u,X) is not Y's matrix", S->k, S->q);
    ops_no_collection(gen0, "op10: Y");
    return 0;
}

/*
 * OP10's rows of step V2, a session each on every arm (qisq2, complex, complex with L2):
 *   T     (design 1.3's first row; cor:member (i), and in its root half cor:gate-root and rem:gate-cost) T,
 *         by its gate id, on qubit 1 of the pinned Clifford state H_0, H_1, CZ_01, S_1, H_2, CX_12 (in that
 *         order) on |000>: a root label in (0,8,X) and (0,8), with no MakeEdge call (rem:gate-cost's "no node
 *         changes", read off M3's counter) and no node, on the same target, its counts unchanged; no label in
 *         (0,4,X) and (0,2), whose recursive half is step V3's.
 *   XCZ   (exa:x-root) X_0 on CZ |++> in (1,4,X), (1,8,X) and (2,2,X): the input is the leaf edge whose label is
 *         CZ = D(d), d on {0,1} = q/2, and the result the leaf edge whose label is Z_1 CZ, the digits q/2 on
 *         {0,1} and on {1}, the scalar the input's (6.7's x_appc_k0, which changes the digit on {0} alone, as
 *         p.31 does for a group without X, gets it wrong at k >= 1).
 *   CCZ   (cor:member (i), and in its root half cor:gate-root) CCZ on |+++>: in (2,2,X) a root label, the leaf
 *         edge with the digit 1 on {0,1,2}, no node, counts quasi (1,1,1) stored (0,0,0) before and after; no
 *         label in (1,2,X), whose recursive half is step V3's.
 * Each with the checks of an OP2 row and the canonicity oracle.
 */
enum { OP10_T, OP10_XCZ, OP10_CCZ };

typedef struct {
    int row;
    ops_group_t g;
    bool root;      /* a root label in this group; else GL says none */
} op10_case_t;

typedef struct {
    const op10_case_t *c;
    ops_oracle_t *o;
    uint64_t *roots, *nones;
    char *counts;   /* the counts before and after, of the first root session, for the part's line */
} op10_ctx_t;

/* The input state of a row, into B->v0 (and B->w0 on qisq2). */
static void
op10_input(const lgs_session_t *S, int row, ops_bufs_t *B)
{
    const bool exact = S->backend == QISQ2_MAP;
    const uint64_t N = UINT64_C(1) << S->n;
    for (uint64_t y = 0; y < N; y++) {
        B->v0[y] = lgo_c(row == OP10_T ? 0 : 1, 0);
        B->w0[y] = row == OP10_T ? EVBDD_ZERO : EVBDD_ONE;
    }
    if (row == OP10_XCZ) {
        B->v0[3] = lgo_c(-1, 0);
        B->w0[3] = EVBDD_MIN_ONE;
    }
    if (row != OP10_T) return;
    B->v0[0] = lgo_c(1, 0);
    B->w0[0] = EVBDD_ONE;
    static const struct {
        const char *name;
        uint32_t qs[2];
    } steps[6] = { { "h", { 0, 0 } }, { "h", { 1, 0 } }, { "cz", { 0, 1 } }, { "s", { 1, 0 } }, { "h", { 2, 0 } }, { "cx", { 1, 2 } } };
    for (int i = 0; i < 6; i++) {
        const lgo5_gate_t *g = lgo5_gate_named(steps[i].name);
        (void)lgo5_apply_cx(g, steps[i].qs, 3, B->v0);
        if (exact) (void)lgo5_apply_wgt(g, steps[i].qs, 3, B->w0);
    }
}

/* A label of no X-part, scalar w, with the digit d on each of the nd sets given as qubit masks. */
static LIMDD_LIM
op10_label(uint32_t nd, const uint32_t *masks, uint32_t d, EVBDD_WGT w)
{
    uint64_t key[4];
    glimdd_dig_t dig[4];
    for (uint32_t i = 0; i < nd; i++) {
        glimdd_set_t s;
        memset(&s, 0, sizeof(s));
        for (uint32_t b = 0; b < 8; b++)
            if ((masks[i] >> b) & 1) s.a[s.r++] = (uint8_t)b;
        key[i] = glimdd_set_skey(&s);
        dig[i] = (glimdd_dig_t)d;
    }
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    return glimdd_lim_make(&x, nd, key, dig, w);
}

static int
op10_root_session(const lgs_session_t *S)
{
    const op10_ctx_t *C = (const op10_ctx_t *)S->ctx;
    const int row = C->c->row;
    static const char *const rows[] = { "T", "X after CZ", "CCZ" };
    char what[128];
    snprintf(what, sizeof(what), "op10 %s row (%u,%u%s) %s", rows[row], S->k, S->q, S->x ? ",X" : "", ops_arm_of(S));
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    op10_input(S, row, B);
    LIMDD e = S->backend == QISQ2_MAP ? glimdd_from_amps(ops_amp_wgt, B->w0) : glimdd_from_amps(ops_amp_cx, B->v0);
    LIMDD r = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    limdd_refs_pushptr(&r);

    const lgo5_gate_t *gate = lgo5_gate_named(row == OP10_T ? "t" : row == OP10_XCZ ? "x" : "ccz");
    static const uint32_t qs_t[1] = { 1 }, qs_x[1] = { 0 }, qs_ccz[3] = { 0, 1, 2 };
    const uint32_t *qs = row == OP10_T ? qs_t : row == OP10_XCZ ? qs_x : qs_ccz;
    LIMDD_LIM L[2] = { 0, 0 };
    const uint32_t nl = ops_labels(gate, qs, L);
    OPS_CHECK((nl != 0) == C->c->root, "%s: GL says %s, wanted %s", what, nl ? "a label" : "none", C->c->root ? "a label" : "none");
    if (nl == 0 || !C->c->root) {
        (*C->nones)++;
        limdd_refs_popptr(2);
        free(B);
        return 0;
    }

    /* The input's literal form: the leaf edge with CZ, or with no digit. Labels by ops_lim_same (design 6.3). */
    const bool exact = S->backend == QISQ2_MAP;
    const EVBDD_WGT w_in = glimdd_lim_weight(limdd_label(e));
    const uint32_t m01 = 3, m1 = 2, m012 = 7;
    if (row == OP10_XCZ)
        OPS_CHECK(limdd_target(e) == LIMDD_TERMINAL && ops_lim_same(exact, limdd_label(e), op10_label(1, &m01, S->q / 2, w_in)),
                  "%s: CZ |++> is not the leaf edge with CZ", what);
    if (row == OP10_CCZ) OPS_CHECK(limdd_target(e) == LIMDD_TERMINAL && glimdd_lim_body(limdd_label(e)) == 0, "%s: |+++> is not the leaf edge", what);

    const uint64_t gen0 = limdd_lim_generation();
    size_t st0[OPS_MAX_N], qu0[OPS_MAX_N], st1[OPS_MAX_N], qu1[OPS_MAX_N];
    ops_counts(e, S->n, st0, qu0);
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0;
    ops_counters(&me0, &gr0);
    const size_t nodes0 = limdd_node_table_count();
    r = ops_apply(e, gate, L, nl);
    const size_t nodes1 = limdd_node_table_count();
    ops_counters(&me1, &gr1);
    (*C->roots)++;
    OPS_CHECK(me1 == me0 && nodes1 == nodes0, "%s: %" PRIu64 " MakeEdge calls and %zu nodes for a root label", what, me1 - me0, nodes1 - nodes0);
    OPS_CHECK(gr1 - gr0 == nl, "%s: gate_root counted %" PRIu64, what, gr1 - gr0);
    OPS_CHECK(limdd_target(r) == limdd_target(e), "%s: the target changed", what);
    ops_counts(r, S->n, st1, qu1);
    OPS_CHECK(ops_counts_eq(st0, qu0, st1, qu1), "%s: the per-level counts changed", what);
    if (row == OP10_XCZ) {
        const uint32_t masks[2] = { m01, m1 };
        OPS_CHECK(ops_lim_same(exact, limdd_label(r), op10_label(2, masks, S->q / 2, w_in)), "%s: the label is not Z_1 CZ (exa:x-root)", what);
    }
    if (row == OP10_CCZ) {
        OPS_CHECK(ops_lim_same(exact, limdd_label(r), op10_label(1, &m012, 1, w_in)), "%s: the label is not CCZ", what);
        bool lit = true;
        for (uint32_t i = 0; i < S->n; i++) lit = lit && qu1[i] == 1 && st1[i] == 0;
        OPS_CHECK(lit, "%s: counts are not quasi (1,1,1) stored (0,0,0)", what);
    }
    if (C->counts[0] == '\0') {
        char a[96], b[96];
        ops_counts_str(st0, qu0, S->n, a, sizeof(a));
        ops_counts_str(st1, qu1, S->n, b, sizeof(b));
        snprintf(C->counts, 200, "%s -> %s", a, b);
    }
    const uint64_t N = UINT64_C(1) << S->n;
    memcpy(B->v1, B->v0, (size_t)N * sizeof(lgo_cx));
    test_assert(lgo5_apply_cx(gate, qs, S->n, B->v1));
    if (S->backend == QISQ2_MAP) {
        memcpy(B->w1, B->w0, (size_t)N * sizeof(EVBDD_WGT));
        test_assert(lgo5_apply_wgt(gate, qs, S->n, B->w1));
    }
    ops_oracle(S, r, nl, B->v1, B->w1, C->o, what);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the row", what);
    limdd_refs_popptr(2);
    free(B);
    return 0;
}

/* The cases of one row on every arm; its line. */
static int
op10_row(int row, const op10_case_t *cases, size_t ncases, const char *text)
{
    ops_count_reset();
    ops_oracle_t o;
    memset(&o, 0, sizeof(o));
    uint64_t roots = 0, nones = 0, sessions = 0;
    char counts[200] = "";
    for (size_t i = 0; i < ncases; i++) {
        test_assert(cases[i].row == row);
        const uint32_t n = row == OP10_XCZ ? 2 : 3;
        for (int arm = 0; arm < OPS_ARMS; arm++) {
            if (!ops_arm_runs(arm, cases[i].g, n)) continue;
            op10_ctx_t C = { &cases[i], &o, &roots, &nones, counts };
            if (ops_arm_session(n, cases[i].g, arm, op10_root_session, &C)) return 1;
            sessions++;
        }
    }
    char info[192];
    ops_oracle_info(&o, info, sizeof(info));
    printf("op10: %s; %" PRIu64 " sessions on qisq2, complex and complex+L2: %" PRIu64 " root labels, %" PRIu64 " none; counts %s; %s; %" PRIu64
           " checks, %" PRIu64 " failed\n",
           text, sessions, roots, nones, counts, info, ops_checks, ops_failed);
    return ops_failed != 0;
}

static int
op10(void)
{
    int bad = 0;
    static const ops_group_t groups[] = { { 0, 2, true }, { 0, 3, true }, { 0, 2, false }, { 0, 1, true } };
    ops_count_reset();
    uint32_t rows = 0;
    for (size_t i = 0; i < sizeof(groups) / sizeof(groups[0]); i++) {
        for (int b = 0; b < 2; b++) {
            if (b == 0 && 8 % groups[i].q != 0) continue;
            if (ops_session(2, groups[i], b == 0 ? QISQ2_MAP : COMP_HASHMAP, op10_y_session, NULL)) return 1;
            rows++;
        }
    }
    printf("op10: Y row: -i Z X in (0,2,X), none in (0,3,X), (0,2) and (0,1,X), %u sessions on qisq2 and complex; %" PRIu64 " checks, %" PRIu64
           " failed\n",
           rows, ops_checks, ops_failed);
    bad += ops_failed != 0;

    static const op10_case_t t_cases[] = {
        { OP10_T, OPS_GX(0, 8), true }, { OP10_T, OPS_GD(0, 8), true }, { OP10_T, OPS_GX(0, 4), false }, { OP10_T, OPS_GD(0, 2), false },
    };
    bad += op10_row(OP10_T, t_cases, sizeof(t_cases) / sizeof(t_cases[0]),
                    "T row's root half (cor:member (i), cor:gate-root, rem:gate-cost): T on qubit 1 of the pinned Clifford state, a root label in"
                    " (0,8,X) and (0,8) with no MakeEdge call, no node and the same target; no label in (0,4,X) and (0,2) (their recursion is V3's)");
    static const op10_case_t x_cases[] = {
        { OP10_XCZ, OPS_GX(1, 4), true }, { OP10_XCZ, OPS_GX(1, 8), true }, { OP10_XCZ, OPS_GX(2, 2), true },
    };
    bad += op10_row(OP10_XCZ, x_cases, sizeof(x_cases) / sizeof(x_cases[0]),
                    "X-after-CZ row (exa:x-root): X_0 on CZ |++> in (1,4,X), (1,8,X) and (2,2,X), the leaf edge's label CZ to Z_1 CZ (digits q/2 on {0,1}"
                    " and {1})");
    static const op10_case_t c_cases[] = {
        { OP10_CCZ, OPS_GX(2, 2), true }, { OP10_CCZ, OPS_GX(1, 2), false },
    };
    bad += op10_row(OP10_CCZ, c_cases, sizeof(c_cases) / sizeof(c_cases[0]),
                    "CCZ row's root half (cor:member (i), cor:gate-root): CCZ |+++> a root label in (2,2,X), no node, quasi (1,1,1) stored (0,0,0); no"
                    " label in (1,2,X) (its recursion is V3's)");
    return bad != 0;
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_ops")) return 1;
    if (lgs_part("op1") && op1()) return 1;
    if (lgs_part("op0") && op0()) return 1;
    if (lgs_part("op2") && op2()) return 1;
    if (lgs_part("op5") && op5()) return 1;
    if (lgs_part("op10") && op10()) return 1;
    printf("test_limdd_gen_ops: parts OP0, OP1, OP2, OP5 (its scale and basis-state rows) and OP10 (its Y row, the root halves of its T and CCZ"
           " rows, its X-after-CZ row) of design 6.1, steps V1 and V2\n");
    return 0;
}
