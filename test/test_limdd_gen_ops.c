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
 * header names the statements of the note's sec:gates it asserts (6.1's map). Steps V1 to V7 have:
 *   op0   the group's table and M5's counter blocks (no statement of the note);
 *   op1   GL against the decoder of each gate's matrix, the snap, the phases of the gate ids, the codes,
 *         and SG against dense matrices (lem:member, cor:member, lem:hoist, exa:components);
 *   op2   (V2) every gate of the catalogue that is a label of the group, as a root label, on every
 *         placement and corpus state, and the scalar case (cor:gate-root, and rem:gate-cost's "the
 *         reduction is needed");
 *   op3   (V3) the diagonal gates of the catalogue on every placement, (V4) the one-qubit gates that are not
 *         diagonal on every qubit, (V5) the controlled gates and swap on every ordered placement, every row through
 *         the dispatch, and (the fix of workflow 2, D308) the gate table's projector ids by their gate ids, with and
 *         without controls (lem:recurse, cor:recurse-canon (i) and, with a control below the target, (ii));
 *   op4   (V5) random circuits checked after every gate (cor:recurse-canon, lem:recurse, cor:gate-root);
 *   op6   (V7) growth: prop:growth's bounds at every level of the runs of op3 and op4 that recursed on a phase or on x without
 *         X (op3_row and op4_session hand their counts to op6_check, D322), and of its own runs on design 2.7's pinned X-orbit
 *         witnesses; exa:growth's literal rows and lem:l23's T|+> row (lem:l23, prop:growth, exa:growth);
 *   op7   (V7) Theorem 25: |sum^n> on floats, its counts, and stored(n) = quasi(n) = 2^(n-1) after the swap (prop:thm25);
 *   op5   (V2) its scale rows (cor:gate-root's scalar case) and its basis-state rows; (V3) its project
 *         rows and (V4) its restrict rows (lem:recurse, cor:recurse-canon (i)); (V4) its plus rows and its plus
 *         contract rows (the sum contract that cor:recurse-canon requires of every sum); (V6) its measure rows, whose
 *         results are projections (lem:recurse, cor:recurse-canon (i)), and its rows of sampling, of the walk's
 *         probability, of the chi^2 test, of the coin rule's boundaries and of the norm and probability after gates
 *         (design 3.4; no statement of the note);
 *   opf   (V7) OP8's float rows where edges are compared (design 4.5): q in {1, 2}, amplitudes in {0, 1, -1, i, -i}, the gates
 *         x, y, z, s, sdg, cz, cx, cy, swap, ccz and ccx, no L2, behind the part's own guard (no statement beyond op3's);
 *   op8   (V7) OP8's summary lines: per float part the largest drift ratio of design 4.5 and the results whose counts differ
 *         from the dense build's, after "float info:" (no statement of the note);
 *   op9   (V5) swap as three controlled X, glimdd_cgate_either and the dispatch's stops, and (D309) the swap of a qubit
 *         with itself on relabelled inputs (lem:recurse, cor:recurse-canon (i) and (ii), D313);
 *   op10  design 1.3's rows, a session each: the Y row (V1; cor:member (iii)), and at V2 the T row's and
 *         the CCZ row's root halves (cor:member (i), cor:gate-root; the T row also rem:gate-cost) and
 *         the X-after-CZ row (exa:x-root); at V3 the T and CCZ rows whole through glimdd_phase_gate, the
 *         rz row and the hoisting row; at V4 the var row (exa:var-top); at V5 the crz row (cor:member (ii),
 *         cor:gate-root), and every row through the dispatch;
 *   op11  (V3 to V5) the refs stacks' depths kept by every operation (no statement of the note);
 *   op12  (V5) coverage: every counter of M5 reached, (V6) samples too (no statement of the note);
 *   op13  (V5, builds with two words only) gates on qubits at and above 64 (lem:recurse, by amplitudes).
 * Every row of op2, op3, op5 and op10 runs on qisq2 where q divides 8 (the gates flagged exact), on complex
 * weights and on complex weights with L2 at n <= 4, its result through the canonicity oracle of its
 * backend (design 6.3, OP8; ops_oracle).
 *
 * Until the dispatch lands (V5) a test reaches a gate through the step's own entries (design 7, "Before
 * the dispatch"): at V2 by glimdd_gate_label on each of the gate's descriptors and glimdd_apply_label on
 * each label (ops_apply), the scalar of rz first by glimdd_scale; at V3 a diagonal gate by
 * glimdd_phase_gate on each of its phases, and rz by its gate id by DG on the gate-id code through
 * glimdd_edge_canonical(0, RUN(glimdd_diag_task, ...)) (ops_diag_apply); at V4 a one-qubit gate that is not
 * diagonal by glimdd_edge_canonical(0, RUN(glimdd_gate_task, e, glimdd_ucode_gateid(id), t)) (ops_cg_apply).
 * From V5 every row reaches its gate through the public calls (ops_v5_gate: glimdd_gate, glimdd_cgate,
 * glimdd_swap, glimdd_phase_gate where no gate id names a phase and for crz's two phases; D298), and the
 * earlier entries stay as the direct calls that one row per path keeps beside the dispatch (ops_v5_direct; D301).
 *
 * Comparisons (design 6.3): edges and labels are compared by handle only within one session, with no
 * collection in it (no part collects but op0's hook rows and op13's hook pass, which compare nothing but
 * amplitudes across them; every session of op1 to op7, opf, op9 and op10 asserts limdd_lim_generation()
 * unchanged across its rows), and a label on floats
 * only by its group part's handle and its scalar's value (ops_lim_same); on qisq2 a result is compared by
 * edge with glimdd_from_amps of its dense vector; on floats, with
 * and without L2, by amplitudes against the double reference (design 4.5's rule) and by counts, besides
 * the result's own amplitudes rebuilt in its session and skip normal form at level 0; and (V7) in opf alone, on the rows
 * where design 4.5 lets it, a float result by edge with glimdd_from_amps of its dense vector, after the part's own guard
 * has found 4.5's conditions met. Everything else is
 * dense matrices of doubles, read from labels within their session, and counts. Nothing is compared
 * across sessions or worker counts but what the parts print, which is counts; the float oracle's
 * informational numbers (the largest drift ratio, the rows whose counts differ from the dense build's,
 * the own builds that gave the result's edge) follow the weight table's merging and are printed apart,
 * after "float info:", and the counts that follow the lossy operation cache and the workers' interleaving
 * (M5's misses and hoists, the MakeEdge calls of a recursion) after "counts info:", as do, with X, the counts
 * that follow the state of a node drawn at random (R2's per-session order, rem:order; op5's contract rows and
 * op9's relabelled inputs, D309, D310); op10's canonical counts are printed after "canonical:" (D312). (V7) op6 prints its
 * findings on the float arms (the bounds that failed there, the growth seen) after "float info:", as their counts follow the
 * merging too, and op8 the summary of every float part's drift ratios; op6's findings on qisq2 are canonical counts, compared.
 *
 * GLIMDD_TEST_WORKERS (1 to 8), GLIMDD_TEST_PARTS (op0, op1, op2, op3, op4, op6, op7, op5, opf, op9, op10, op11, op12, op13,
 * op8, run in this order; op6 reads the runs of op3 and op4 where they ran) and GLIMDD_TEST_SCALE=full (op2, op3 and op5 up to
 * n = 8, op7 up to n = 8) as design 6's conventions say.
 */

#include <inttypes.h>
#include <math.h>
#include <stdarg.h>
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
#include "qsylvan_glimdd_ops.h"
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
    /* The scalar comes out on exact weights and on floats under the hybrid rule, the rule of every session of this test. */
    test_assert(exact || sylvan_edge_weights_merge_is_relative());
    OPS_CHECK(glimdd_lim_weight(inner) == EVBDD_ONE, "op1: SG (%s, P %#" PRIx64 "): inner's scalar is not lambda / lambda_e",
              kind, P);
    OPS_CHECK(glimdd_lim_weight(outer) == lw, "op1: SG (%s, P %#" PRIx64 "): outer's scalar is not lambda_e", kind,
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
 * A session of the arm, on n qubits: tables of 2^16 buckets up to n = 4, of 2^18 at n = 5 (D305: V5's rows of OP3 filled
 * a body table of 2^16 buckets there) and of 2^21 above (full scale; D269's 2^19, which V5's rows filled, D306), as a part's
 * rows make labels, stores and nodes with no collection between them (at n = 8 a session of (1,8,X) filled a body table of
 * 2^16 buckets); and above n = 5 a
 * weight table of 2^20 entries (D297: the one-qubit rows of rx, ry and u on floats filled the default 2^16 there).
 */
static int
ops_arm_session(uint32_t n, ops_group_t g, int arm, int (*fn)(const lgs_session_t *), void *ctx)
{
    lgs_session_t S = lgs_session_of(n, g.k, g.q, arm == OPS_ARM_QISQ2 ? QISQ2_MAP : COMP_HASHMAP, fn);
    S.x = g.x;
    S.l2 = arm == OPS_ARM_L2;
    S.ctx = ctx;
    S.node_t = S.body_t = S.lim_t = S.stab_t = (size_t)1 << (n <= 4 ? 16 : n == 5 ? 18 : 21); /* D305: 2^18 at n = 5; D306: 2^21 above */
    if (n > 5) S.wgt = S.wgt_max = (size_t)1 << 20;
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
 * V7 (OP8's summary lines, design 4.5 and 6.1's OP8; D322 (d)): per part, the results of its float arms that went through a drift
 * check, the largest drift ratio of design 4.5 among them, and how many had counts unlike the dense build's. main names the part
 * it runs (ops_run), ops_oracle and OP7's own check note into its row, and op8 prints the rows last. Written by the session's
 * thread only, between and inside the parts' sessions; read by op8 off Lace.
 */
#define OPS_SUMMARY_PARTS 16

typedef struct {
    const char *name;
    uint64_t rows, dense_other;
    double ratio;
} ops_summary_t;

static ops_summary_t ops_summary[OPS_SUMMARY_PARTS];
static int ops_nsummary, ops_part_now = -1;

static void
ops_summary_note(double ratio, bool dense_other)
{
    if (ops_part_now < 0) return;
    ops_summary_t *s = &ops_summary[ops_part_now];
    s->rows++;
    s->dense_other += dense_other;
    if (ratio > s->ratio) s->ratio = ratio;
}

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
    const bool other = !ops_counts_eq(st0, qu0, st1, qu1);
    if (other) o->dense_other++;
    ops_summary_note(worst, other); /* V7 (D322 (d)): OP8's summary */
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
 * Helpers of step V3: the refs stacks' depths around an operation (OP11), and V3's stand-in for the dispatch
 * (design 7, "Before the dispatch") for the diagonal gates of the catalogue.
 * ====================================================================================================== */

/* The calling worker's three refs stacks' depths: values, pointers, tasks (qsylvan_limdd_gc.h). */
static void
ops_depths(size_t d[3])
{
    d[0] = d[1] = d[2] = 0;
    limdd_refs_depths(d);
}

/* OP11's tally: the operations whose depths were read around them on the calling worker, and how many moved them. */
static uint64_t ops_depth_ops, ops_depth_moved;

/* The calling worker's depths now against d0, read before an operation. */
static void
ops_depths_same(const size_t d0[3], const char *what)
{
    size_t d1[3];
    ops_depths(d1);
    const bool same = d0[0] == d1[0] && d0[1] == d1[1] && d0[2] == d1[2];
    ops_depth_ops++;
    ops_depth_moved += !same;
    OPS_CHECK(same, "%s: the refs stacks' depths moved from (%zu, %zu, %zu) to (%zu, %zu, %zu)", what, d0[0], d0[1], d0[2], d1[0], d1[1], d1[2]);
}

/*
 * Every worker's depths, by worker id, in a block of the file's own (not the caller's frame, which later calls reuse)
 * through atomics; under ThreadSanitizer, which sees none of Lace's hand-offs, the caller gives the go mark before the
 * TOGETHER task and takes the done mark after it, and each worker takes the go mark first and gives the done mark last
 * (lgs_mark_t, as OP0's tasks do).
 */
#define OPS_DEPTH_WORKERS 8

static struct {
    _Atomic(size_t) d[OPS_DEPTH_WORKERS][3];
    _Atomic(uint32_t) seen;
} ops_all_depths_block;

static lgs_mark_t ops_depths_go, ops_depths_done;

VOID_TASK_1(ops_all_depths_task, int, unused)
{
    (void)unused;
    lgs_mark_take(&ops_depths_go);
    const unsigned me = (unsigned)LACE_WORKER_ID;
    if (me < OPS_DEPTH_WORKERS) {
        size_t d[3];
        ops_depths(d);
        for (int i = 0; i < 3; i++) atomic_store_explicit(&ops_all_depths_block.d[me][i], d[i], memory_order_relaxed);
        atomic_fetch_add_explicit(&ops_all_depths_block.seen, 1, memory_order_relaxed);
    }
    lgs_mark_give(&ops_depths_done);
}

/* Every worker's depths, between operations (a TOGETHER task), into out[worker][stack]; how many workers wrote. */
static uint32_t
ops_all_depths(size_t out[OPS_DEPTH_WORKERS][3])
{
    for (int w = 0; w < OPS_DEPTH_WORKERS; w++)
        for (int i = 0; i < 3; i++) atomic_store_explicit(&ops_all_depths_block.d[w][i], 0, memory_order_relaxed);
    atomic_store_explicit(&ops_all_depths_block.seen, 0, memory_order_relaxed);
    lgs_mark_give(&ops_depths_go);
    TOGETHER(ops_all_depths_task, 0);
    lgs_mark_take(&ops_depths_done);
    for (int w = 0; w < OPS_DEPTH_WORKERS; w++)
        for (int i = 0; i < 3; i++) out[w][i] = atomic_load_explicit(&ops_all_depths_block.d[w][i], memory_order_relaxed);
    return atomic_load_explicit(&ops_all_depths_block.seen, memory_order_relaxed);
}

/* Whether a gate of the catalogue is one of the diagonal ones that step V3 applies (phases, rz and crz). */
static bool
ops_is_diag(const lgo5_gate_t *g)
{
    return g->kind == LGO5_PHASE || g->kind == LGO5_RZ || g->kind == LGO5_CRZ;
}

/* How many phases V3's stand-in applies for a diagonal gate: crz is two, every other one. */
static uint32_t
ops_diag_phases(const lgo5_gate_t *g)
{
    return g->kind == LGO5_CRZ ? 2 : 1;
}

/*
 * Step V3's stand-in for the dispatch (design 7, "Before the dispatch"; design 2.8's rows), for a diagonal gate
 * of the catalogue on the placement qs of e, which the caller keeps:
 *   phase  glimdd_phase_gate on its qubits, its (m, j) read back through glimdd_gateid_phase where the
 *          dispatch will name it by a gate id (z, s, sdg, t, tdg and their controlled forms);
 *   rz     its scalar w_2m^-j first, looked up just before by the phase code's rule (glimdd_dcode_weights) and
 *          applied by glimdd_scale, then glimdd_phase_gate of (m, j); or, with byid (floats only), DG on the
 *          gate-id code of GATEID_Rz at its angle, whose entries carry the scalar, so no scale comes first,
 *          through glimdd_edge_canonical(0, RUN(glimdd_diag_task, ...));
 *   crz    its two phases, (2m, -j) on the control and (m, j) on both, each by glimdd_phase_gate.
 * Each intermediate edge is held on the refs while the next call runs. *roots gets how many of the phases are
 * labels of the group, by GL before the call (each then goes to the root); *ops how many library calls the row
 * made, design 4.5's g.
 */
static LIMDD
ops_diag_apply(LIMDD e, const lgo5_gate_t *g, const uint32_t *qs, bool byid, uint32_t *roots, uint32_t *ops)
{
    *roots = 0;
    *ops = 0;
    LIMDD r = e;
    limdd_refs_pushptr(&r);
    switch (g->kind) {
    case LGO5_PHASE: {
        uint32_t m = g->m, j = g->j;
        const uint32_t id = ops_phase_id(m, j);
        if (id != UINT32_MAX) {
            const bool is = glimdd_gateid_phase(id, &m, &j);
            OPS_CHECK(is, "gate id %u is no phase to glimdd_gateid_phase", id);
        }
        *roots += op1_phase_label(qs, g->nq, m, j) != 0;
        r = glimdd_phase_gate(r, qs, g->nq, m, j);
        *ops = 1;
        break;
    }
    case LGO5_RZ:
        if (byid) {
            const uint32_t id = GATEID_Rz(2.0 * M_PI * (double)g->j / (double)g->m);
            const uint64_t A = glimdd_qlist(qs, 1);
            r = glimdd_edge_canonical(0, RUN(glimdd_diag_task, r, A, glimdd_dcode_gateid(id)));
            *ops = 1;
        } else {
            const uint32_t m2 = 2 * g->m;
            EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO;
            glimdd_dcode_weights(glimdd_dcode_phase(m2, (m2 - g->j % m2) % m2), &w0, &w1);
            r = glimdd_scale(r, w1);
            *roots += op1_phase_label(qs, 1, g->m, g->j) != 0;
            r = glimdd_phase_gate(r, qs, 1, g->m, g->j);
            *ops = 2;
        }
        break;
    case LGO5_CRZ: {
        const uint32_t m2 = 2 * g->m, jc = (m2 - g->j % m2) % m2;
        *roots += op1_phase_label(qs, 1, m2, jc) != 0;
        r = glimdd_phase_gate(r, qs, 1, m2, jc);
        *roots += op1_phase_label(qs, 2, g->m, g->j) != 0;
        r = glimdd_phase_gate(r, qs, 2, g->m, g->j);
        *ops = 2;
        break;
    }
    case LGO5_CU:
    case LGO5_SWAP:
        OPS_CHECK(false, "%s is no diagonal gate of the catalogue", g->name);
        break;
    }
    limdd_refs_popptr(1);
    return r;
}

/* ======================================================================================================
 * Helpers of step V4: its stand-in for the dispatch (design 7, "Before the dispatch") for the one-qubit gates of the
 * catalogue that are not diagonal, and the amplitudes of an edge read at a level (OP5's contract rows).
 * ====================================================================================================== */

/* Whether a gate of the catalogue is a one-qubit gate that is not diagonal (x, y, h, sx, rx, ry, u): step V4's rows. */
static bool
ops_is_cu1(const lgo5_gate_t *g)
{
    return g->kind == LGO5_CU && g->nq == 1;
}

/*
 * The gate id of a one-qubit row of the catalogue, read just before its use: the table's id, or for rx, ry and u the
 * library's constructor, which clears the operation cache and rewrites the dynamic gate's entries (floats only, as their
 * flags say), so that no entry made under another angle is met (design 5.3).
 */
static uint32_t
ops_cu_gateid(const lgo5_gate_t *g)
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
 * Step V4's stand-in for the dispatch (design 7, "Before the dispatch"): a one-qubit gate of the catalogue that is not
 * diagonal on qubit tq of e, which the caller keeps, by the recursion at a target with no control,
 * glimdd_edge_canonical(0, RUN(glimdd_gate_task, e, glimdd_ucode_gateid(id), tq)). Members of the group (x with X, y with
 * X and q even) go this way too, where V5's dispatch will send them to the root; OP3's rows compare the two.
 */
static LIMDD
ops_cg_apply(LIMDD e, const lgo5_gate_t *g, uint32_t tq)
{
    const uint32_t id = ops_cu_gateid(g);
    return glimdd_edge_canonical(0, RUN(glimdd_gate_task, e, glimdd_ucode_gateid(id), tq));
}

/*
 * The amplitudes of e read at level lev, as weights of the session, into out (2^n entries): at the indices whose bits
 * below lev are 0, in the order of glimdd_from_amps_task's build at lev with the prefix 0, and 0 elsewhere. limdd_eval
 * reads an edge at level 0, as the lift of the state it denotes at lev, so every edge read at lev gets the same factor
 * there (1, and under L2 2^(-lev/2)), and sums and comparisons of such amplitudes hold.
 */
static void
ops_amps_at(LIMDD e, uint32_t lev, uint32_t n, EVBDD_WGT *out)
{
    const uint64_t N = UINT64_C(1) << n, low = (UINT64_C(1) << lev) - 1;
    for (uint64_t y = 0; y < N; y++) {
        out[y] = EVBDD_ZERO;
        if ((y & low) != 0) continue;
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        for (uint32_t j = 0; j < n; j++) bits[j] = (y >> j) & 1;
        out[y] = limdd_eval(e, bits, n);
    }
}

/* ======================================================================================================
 * Helpers of step V5: every gate of the catalogue through the public calls (design 2.8, 3.6; D298), what such a row
 * counts on the worker that runs it, and the direct calls of the steps before the dispatch that one row per path keeps
 * (design 7, "Before the dispatch"; D301).
 * ====================================================================================================== */

/* The gate id by which the dispatch names the phase (R_m)^j (glimdd_gateid_phase's: Z, S, Sdag, T, Tdag, Rk(k) and Rk_dag(k) up to k = 16), or UINT32_MAX. */
static uint32_t
ops_v5_phase_id(uint32_t m, uint32_t j)
{
    const uint32_t id = ops_phase_id(m, j);
    if (id != UINT32_MAX) return id;
    for (uint32_t k = 0; k <= 16; k++) {
        if (m != (UINT32_C(1) << k)) continue;
        if (j == 1) return GATEID_Rk((int)k);
        if (j == m - 1) return GATEID_Rk_dag((int)k);
    }
    return UINT32_MAX;
}

/* A gate of the catalogue's angle 2 pi j / m, for the library's constructors. */
static double
ops_v5_angle(const lgo5_gate_t *g)
{
    return 2.0 * M_PI * (double)g->j / (double)g->m;
}

/*
 * crz at the angle 2 pi j / m on (qs[0], qs[1]) as design 2.8 has it (D300): the phase (2m, -j) on the control, then (m, j) on
 * both, each by glimdd_phase_gate (GL, or DG by its phase code); the first result is held on the refs while the second runs.
 */
static LIMDD
ops_v5_crz(LIMDD e, uint32_t m, uint32_t j, const uint32_t *qs)
{
    const uint32_t m2 = 2 * m, jc = (m2 - j % m2) % m2;
    const LIMDD r = limdd_refs_push(glimdd_phase_gate(e, qs, 1, m2, jc));
    const LIMDD s = glimdd_phase_gate(r, qs, 2, m, j);
    limdd_refs_pop(1);
    return s;
}

/*
 * A gate of the catalogue on the placement qs of e (the controls first, the target last) through the public calls, as
 * design 2.8 and 3.6 give them (D298):
 *   phase  by the gate id that names it, if one does: glimdd_gate, or glimdd_cgate with every qubit but the last as a
 *          control (the dispatch hands a phase id to glimdd_phase_gate on all of them); otherwise glimdd_phase_gate; and
 *          with byid (floats) by GATEID_Phase at its angle in the same way, a diagonal id with u00 = 1, which the
 *          dispatch sends to DG on its gate-id code, symmetric in the qubits;
 *   rz     its scalar w_2m^-j first by glimdd_scale (looked up just before, by the phase code's rule), then
 *          glimdd_phase_gate, the runner's way with a phase (design 2.8, 3.6); with byid by glimdd_gate of GATEID_Rz,
 *          whose entries carry the scalar, so no scale comes first;
 *   crz    ops_v5_crz; with byid by glimdd_cgate of GATEID_Rz on (control, target), the dispatch's general way;
 *   cu     glimdd_gate or glimdd_cgate of its id (rx, ry and u by their constructors, read just before);
 *   swap   glimdd_swap.
 * e is kept by the caller, and an intermediate edge on the refs. *calls gets design 4.5's g for the row.
 */
static LIMDD
ops_v5_gate(const lgs_session_t *S, LIMDD e, const lgo5_gate_t *g, const uint32_t *qs, bool byid, uint32_t *calls)
{
    const uint32_t n = S->n, nc = g->nq - 1, t = qs[g->nq - 1];
    *calls = 1;
    switch (g->kind) {
    case LGO5_PHASE: {
        const uint32_t id = byid ? GATEID_Phase(ops_v5_angle(g)) : ops_v5_phase_id(g->m, g->j);
        if (id == UINT32_MAX) return glimdd_phase_gate(e, qs, g->nq, g->m, g->j);
        return nc == 0 ? glimdd_gate(e, id, t, n) : glimdd_cgate(e, id, qs, nc, t, n);
    }
    case LGO5_RZ: {
        if (byid) return glimdd_gate(e, GATEID_Rz(ops_v5_angle(g)), t, n);
        const uint32_t m2 = 2 * g->m;
        EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO;
        glimdd_dcode_weights(glimdd_dcode_phase(m2, (m2 - g->j % m2) % m2), &w0, &w1);
        const LIMDD r = limdd_refs_push(glimdd_scale(e, w1));
        const LIMDD s = glimdd_phase_gate(r, qs, 1, g->m, g->j);
        limdd_refs_pop(1);
        *calls = 2;
        return s;
    }
    case LGO5_CRZ:
        if (byid) return glimdd_cgate(e, GATEID_Rz(ops_v5_angle(g)), qs, 1, t, n);
        *calls = 2;
        return ops_v5_crz(e, g->m, g->j, qs);
    case LGO5_CU: {
        const uint32_t id = ops_cu_gateid(g);
        return nc == 0 ? glimdd_gate(e, id, t, n) : glimdd_cgate(e, id, qs, nc, t, n);
    }
    case LGO5_SWAP:
        *calls = 3;
        return glimdd_swap(e, qs[0], qs[1], n);
    }
    test_assert(false);
    return e;
}

/* Whether a row of the catalogue takes a byid row on floats: rz and crz, and a phase that no gate id names (D298). */
static bool
ops_v5_has_byid(const lgo5_gate_t *g)
{
    return g->kind == LGO5_RZ || g->kind == LGO5_CRZ || (g->kind == LGO5_PHASE && ops_v5_phase_id(g->m, g->j) == UINT32_MAX);
}

/* What a row through ops_v5_gate counts on the worker that runs it: root labels (gate_root), design 2.5's paths (below), swaps. */
typedef struct {
    uint32_t roots, below, swaps;
} ops_v5_expect_t;

/* The label of X or Y on qubit a, as the dispatch asks GL for it, or 0. */
static LIMDD_LIM
ops_v5_xy_label(uint32_t gateid, uint32_t a)
{
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = gateid == GATEID_X ? LIMDD_GATE_X : LIMDD_GATE_Y;
    d.nq = 1;
    d.qubits[0] = a;
    return glimdd_gate_label(&d);
}

/* Whether a one-qubit row of the catalogue is x or y, which the dispatch first asks GL about. */
static bool
ops_v5_is_xy(const lgo5_gate_t *g)
{
    return g->kind == LGO5_CU && g->ufrom == LGO5_U_ID && (g->gateid == GATEID_X || g->gateid == GATEID_Y);
}

/*
 * What a row of gate g on qs through ops_v5_gate counts on its worker, by design 2.8's and 2.5's classification, for a
 * state whose dense reference is v (2^n doubles, the library's order; its zeros are exact, as the state was built from
 * it and projections only multiply by 0 and 1):
 *   a phase, rz by its phase, crz by its phases: one root label per phase that is a label of the group;
 *   x, y with no control: one where GL says it is a label;
 *   a controlled gate with a control below its target (crz by its gate id too): one call of design 2.5's path, and a root
 *          label where it has no control above, is x or y, GL says that is a label, and P1 of the controls below leaves
 *          some amplitude of v (the last term is otherwise the zero edge, which RL leaves uncounted);
 *   swap: one swap and one call of design 2.5's path (its middle CX), and a root label where X is a label and the first
 *          CX leaves an amplitude with the larger qubit set, which is where v has one whose two qubits differ.
 */
static void
ops_v5_expect(const lgs_session_t *S, const lgo5_gate_t *g, const uint32_t *qs, bool byid, const lgo_cx *v, ops_v5_expect_t *x)
{
    memset(x, 0, sizeof(*x));
    const uint32_t n = S->n, nc = g->nq - 1, t = qs[g->nq - 1];
    const uint64_t N = UINT64_C(1) << n;
    switch (g->kind) {
    case LGO5_PHASE: {
        if (byid) return;
        uint32_t m = g->m, j = g->j;
        const uint32_t id = ops_v5_phase_id(m, j);
        if (id != UINT32_MAX && !glimdd_gateid_phase(id, &m, &j)) OPS_CHECK(false, "gate id %u is no phase to glimdd_gateid_phase", id);
        x->roots = op1_phase_label(qs, g->nq, m, j) != 0;
        return;
    }
    case LGO5_RZ:
        if (!byid) x->roots = op1_phase_label(qs, 1, g->m, g->j) != 0;
        return;
    case LGO5_CRZ: {
        if (byid) {
            x->below = qs[0] > qs[1];
            return;
        }
        const uint32_t m2 = 2 * g->m, jc = (m2 - g->j % m2) % m2;
        x->roots = (op1_phase_label(qs, 1, m2, jc) != 0) + (op1_phase_label(qs, 2, g->m, g->j) != 0);
        return;
    }
    case LGO5_CU: {
        const bool xy = ops_v5_is_xy(g);
        if (nc == 0) {
            x->roots = xy && ops_v5_xy_label(g->gateid, t) != 0;
            return;
        }
        uint64_t bmask = 0;
        bool above = false;
        for (uint32_t i = 0; i < nc; i++) {
            if (qs[i] > t) bmask |= UINT64_C(1) << qs[i];
            else above = true;
        }
        if (bmask == 0) return;
        x->below = 1;
        bool p1 = false;
        for (uint64_t y = 0; y < N && !p1; y++) p1 = (y & bmask) == bmask && (v[y].re != 0 || v[y].im != 0);
        x->roots = !above && xy && p1 && ops_v5_xy_label(g->gateid, t) != 0;
        return;
    }
    case LGO5_SWAP: {
        const uint32_t lo = qs[0] < qs[1] ? qs[0] : qs[1], hi = qs[0] < qs[1] ? qs[1] : qs[0];
        x->swaps = 1;
        x->below = 1;
        bool differ = false;
        for (uint64_t y = 0; y < N && !differ; y++) differ = (((y >> lo) ^ (y >> hi)) & 1) != 0 && (v[y].re != 0 || v[y].im != 0);
        x->roots = differ && ops_v5_xy_label(GATEID_X, lo) != 0;
        return;
    }
    }
}

/* M5's counters of the calling worker's own block: gate_root, below, swap (0 before a block exists). */
static void
ops_v5_own(uint64_t c[3])
{
    const glimdd_gblock_t *b = glimdd_gtls_block;
    c[0] = b != NULL ? b->stats.gate_root : 0;
    c[1] = b != NULL ? b->stats.below : 0;
    c[2] = b != NULL ? b->stats.swap : 0;
}

/* Whether two results of one state in one session agree as design 6.3 lets them be compared: by edge on qisq2, by per-level counts on floats. */
static bool
ops_v5_same(const lgs_session_t *S, LIMDD a, LIMDD b)
{
    if (S->backend == QISQ2_MAP) return a == b;
    size_t s0[OPS_MAX_N], q0[OPS_MAX_N], s1[OPS_MAX_N], q1[OPS_MAX_N];
    ops_counts(a, S->n, s0, q0);
    ops_counts(b, S->n, s1, q1);
    return ops_counts_eq(s0, q0, s1, q1);
}

/*
 * D301: the direct call of the path gate g on qs takes, beside r, the dispatch's result for e, which the caller holds on
 * the refs: x and y that are labels by GL and glimdd_apply_label (ops_labels, ops_apply) and by the recursion at a target
 * (ops_cg_apply); the other one-qubit gates by the recursion at a target; a phase, rz and crz by V3's entries
 * (ops_diag_apply: glimdd_phase_gate, and rz by its gate id by DG on the gate-id code), but a phase by GATEID_Phase and
 * crz by GATEID_Rz, which no earlier step has; a controlled gate whose controls all lie above its target by
 * glimdd_edge_canonical(0, RUN(glimdd_cgate_task, ...)); swap and a controlled gate with a control below by none. Each must
 * be r on qisq2 and have r's per-level counts on floats (ops_v5_same). Returns how many direct calls it made; *roots gets
 * the root labels they counted on the calling worker, for the caller's sums over the workers.
 */
static uint32_t
ops_v5_direct(const lgs_session_t *S, LIMDD e, LIMDD r, const lgo5_gate_t *g, const uint32_t *qs, bool byid, uint64_t *roots, const char *what)
{
    uint64_t c0[3], c1[3];
    ops_v5_own(c0);
    uint32_t made = 0;
    const uint32_t nc = g->nq - 1, t = qs[g->nq - 1];
    switch (g->kind) {
    case LGO5_PHASE:
    case LGO5_RZ:
    case LGO5_CRZ: {
        if (byid && g->kind != LGO5_RZ) break;
        uint32_t rt = 0, ops = 0;
        const LIMDD d = ops_diag_apply(e, g, qs, byid, &rt, &ops);
        OPS_CHECK(ops_v5_same(S, d, r), "%s: the dispatch and V3's direct call differ", what);
        made++;
        break;
    }
    case LGO5_CU: {
        if (nc == 0) {
            const LIMDD d = ops_cg_apply(e, g, t);
            OPS_CHECK(ops_v5_same(S, d, r), "%s: the dispatch and the recursion at a target differ", what);
            made++;
            LIMDD_LIM L[2] = { 0, 0 };
            if (ops_v5_is_xy(g) && ops_labels(g, qs, L) == 1) {
                const LIMDD d2 = ops_apply(e, g, L, 1);
                OPS_CHECK(ops_v5_same(S, d2, r), "%s: the dispatch and the root-label path differ", what);
                made++;
            }
            break;
        }
        bool above = true;
        for (uint32_t i = 0; i < nc; i++) above = above && qs[i] < t;
        if (!above) break;
        const uint32_t id = ops_cu_gateid(g);
        const LIMDD d = glimdd_edge_canonical(0, RUN(glimdd_cgate_task, e, glimdd_ucode_gateid(id), glimdd_qlist(qs, nc), t));
        OPS_CHECK(ops_v5_same(S, d, r), "%s: the dispatch and the recursion with its controls above differ", what);
        made++;
        break;
    }
    case LGO5_SWAP:
        break;
    }
    ops_v5_own(c1);
    *roots += c1[0] - c0[0];
    return made;
}

/* ======================================================================================================
 * OP2 (step V2; design 6.1, 1.2). Asserts the note's cor:gate-root, and rem:gate-cost's "the reduction is
 * needed" (a root label left out of skip normal form fails the oracle: by edge on qisq2, by skip normal form at
 * level 0 on floats; 6.7's no_snf_root).
 *   gates   in every group of design 6.2's grid, n = 1 to 5 (8 at full scale), every corpus state, each arm:
 *           every catalogue gate whose descriptors are all labels of the group (ops_labels), on every
 *           ordered placement, applied as root labels (ops_apply; from step V5 through the dispatch, ops_v5_gate, and at
 *           each gate's first placement by ops_apply too, the same edge on qisq2 and counts on floats): M3's makeedge counter, the node table's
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
    uint64_t proj_rows, proj_zero, proj_diag_miss; /* V3: OP5's project rows, those whose result is 0, DG's misses in them */
    /* V4: OP5's restrict rows (those whose result is 0, CG's misses in them) and plus rows (their dense zeros, on floats
     * the dense zeros that gave the zero edge, plus's misses) */
    uint64_t restr_rows, restr_zero, restr_gate_miss, plus_rows, plus_zero, plus_fzero_edge, plus_miss;
    /* V4: OP5's plus contract rows (design 3.1, 13.7): pairs, cancelling ones, relabelled inputs and those relabelled to
     * another label, pairs read below the root, pairs whose label acts on a qubit above both targets, direct calls on cofactors,
     * zero sums of two nonzero edges; on floats the dense zeros, those that gave the zero edge, and the targets that the
     * build of their own amplitudes gave back */
    uint64_t ct_pairs, ct_cancel, ct_relabel, ct_relabel_other, ct_below, ct_above, ct_calls, ct_zero2, ct_fzero, ct_fzero_edge, ct_ftarget_same,
        ct_targets;
    /* V5: OP2's rows that also made the direct root-label path's call (D301) */
    uint64_t direct;
    /* recursion-fix (D311): OP5's plus rows of two nonzero distinct edges, and those whose second order missed its entry on the
     * calling worker */
    uint64_t plus_pairs2, plus_unshared;
    /* V6 (D318 (c)): OP5's measure rows (those on a qubit the root edge skips), boundary rows of the coin rule, probability
     * rows (those whose walk meets a skipped level), samples against the walk on the dense reference (those through a skipped
     * level, and the decisions too near a coin's boundary to compare), chi^2 rows with the largest chi^2 over its limit, and
     * the rows of the norm and probability after gates, their gates and the largest ratio to their bound */
    uint64_t meas_rows, meas_skip, bd_rows, sp_rows, sp_skip, smp_rows, smp_skip, smp_ties, chi_rows, ag_rows, ag_gates;
    double chi_ratio, ag_ratio;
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
    /* V5: through the dispatch (D298); a member gate makes no Lace call there, so every count lands on this worker. */
    uint32_t calls = 0;
    h.r = ops_v5_gate(S, e, gate, qs, false, &calls);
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
    /* V5 (D301): at the gate's first placement the direct root-label path too, the same edge on qisq2, the same counts on floats. */
    uint32_t q1[4] = { 0, 0, 0, 0 };
    if (op1_first_placement(q1, gate->nq, n)) return 1;
    if (memcmp(q1, qs, gate->nq * sizeof(uint32_t)) == 0) {
        const LIMDD d = ops_apply(e, gate, L, nl);
        b->gr_want += nl;
        t->direct++;
        OPS_CHECK(ops_v5_same(S, d, h.r), "%s: the dispatch and the root-label path differ", what);
    }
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
        uint32_t calls = 0;
        const LIMDD r = ops_v5_gate(S, limdd_zero_edge(), gate, qs, false, &calls);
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
    printf("%s (%u,%u%s) %s: %" PRIu64 " sessions, %" PRIu64 " states; %" PRIu64 " rows of %u gates of the catalogue that are labels here, through the"
           " dispatch, %" PRIu64 " root labels, %" PRIu64 " rows also by the direct root-label path, %" PRIu64 " on the zero edge, %" PRIu64
           " by the zero map; %" PRIu64 " scalar rows; %" PRIu64 " results through the oracle; %s; %" PRIu64 " checks, %" PRIu64 " failed\n",
           part, g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->sessions, t->states, t->rows, members, t->labels, t->direct, t->zero_rows, t->zmap_rows,
           t->scale_rows, t->o.rows, info, ops_checks, ops_failed);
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
 * OP6's checker (step V7; design 6.1's OP6, 2.7; D322 (c)): the note's prop:growth on one run of a gate, from the per-level
 * counts before and after it. OP3's rows and OP4's circuits hand it the runs they already make, and OP6's own sessions the
 * runs on design 2.7's pinned witnesses; it records what it finds per (source, group, arm), and op6 asserts or prints it.
 * ====================================================================================================== */

/* The sources of OP6's runs. */
enum { OP6_OP3, OP6_OP4, OP6_WIT, OP6_SOURCES };

static const char *const op6_source_names[OP6_SOURCES] = { "op3's runs", "op4's runs", "the pinned witnesses" };

/* What OP6 finds on the runs of one (source, group, arm). */
typedef struct {
    uint64_t runs, xruns, pairs, checks, bad;
    uint64_t below_c;          /* (run, level) pairs where c*_i < c_i */
    uint64_t lower, off_gate;  /* pairs where each flip-conjugate is U_B or its inverse up to a LIM; pairs off the gate's qubits */
    uint64_t phase_x, cmax_eq; /* phase runs in a group with X, and those whose largest c_i is 2^|A| */
    uint64_t paper;            /* pairs above the paper's bound: 1 for X, 3 with X, 2 without (open question 12) */
    size_t gin[LGO5_GATES], gout[LGO5_GATES]; /* per catalogue gate, the level counts of its largest growth quasi_out / quasi_in */
    char first[480];           /* the first bound that failed, with its gate, level and counts */
} op6_acc_t;

static op6_acc_t op6_acc[OP6_SOURCES][OPS_GRID][OPS_ARMS];

/* The index of a session's group in design 6.2's grid, or -1. */
static int
ops_grid_index(const lgs_session_t *S)
{
    for (size_t i = 0; i < OPS_GRID; i++)
        if (ops_grid[i].k == S->k && ops_grid[i].q == S->q && ops_grid[i].x == S->x) return (int)i;
    return -1;
}

static int
ops_arm_index(const lgs_session_t *S)
{
    return S->backend == QISQ2_MAP ? OPS_ARM_QISQ2 : S->l2 ? OPS_ARM_L2 : OPS_ARM_COMPLEX;
}

/*
 * c*_i (lgo5_growth_cstar) remembered per (group, reduced phase, |B|, above), as design 2.7 computes it once per (group, gate,
 * |B|, above): an open-addressed table of the session's thread, cleared never (its entries are pure functions of the key).
 */
#define OP6_MEMO 4096

typedef struct {
    uint64_t key; /* 0: empty */
    uint32_t cstar;
    bool lower;
} op6_memo_t;

static op6_memo_t op6_memo[OP6_MEMO];

static uint32_t
op6_cstar(uint32_t k, uint32_t q, bool X, uint32_t m, uint32_t j, uint32_t nb, bool above, bool *lower)
{
    uint32_t r = j % m, g = m, b = r;
    while (b != 0) {
        const uint32_t t = g % b;
        g = b;
        b = t;
    }
    const uint32_t mr = r == 0 ? 1 : m / g, jr = r == 0 ? 0 : r / g;
    test_assert(k < 256 && q < 256 && mr < (UINT32_C(1) << 19) && nb <= 4); /* jr < mr: the two fields of the key do not meet */
    const uint64_t key = UINT64_C(1) << 63 | (uint64_t)k << 52 | (uint64_t)q << 44 | (uint64_t)X << 43 | (uint64_t)nb << 40 | (uint64_t)above << 39 |
                         (uint64_t)mr << 19 | jr;
    for (uint64_t h = lgs_mix(key) % OP6_MEMO, probes = 0; probes < OP6_MEMO; h = (h + 1) % OP6_MEMO, probes++) {
        op6_memo_t *e = &op6_memo[h];
        if (e->key == key) {
            *lower = e->lower;
            return e->cstar;
        }
        if (e->key == 0) {
            e->cstar = lgo5_growth_cstar(k, q, X, mr, jr, nb, above, &e->lower);
            e->key = key;
            *lower = e->lower;
            return e->cstar;
        }
    }
    test_assert(false);
    return 0;
}

/* Whether a gate of the catalogue is x on one qubit, OP6's X_a. */
static bool
op6_is_x(const lgo5_gate_t *g)
{
    return g->nq == 1 && ops_v5_is_xy(g) && g->gateid == GATEID_X;
}

/*
 * Whether OP6 reads a row: the gate recursed (no root label, by ops_v5_expect's classification, roots) and is a phase of the
 * catalogue taken by its phase (byid false: on floats a phase by GATEID_Phase takes DG on a gate-id code, D322 (c)) or x in a
 * group without X. crz (two phases in one row), rz (a phase times a scalar) and the other gates are not prop:growth's.
 */
static bool
op6_reads(const lgs_session_t *S, const lgo5_gate_t *g, bool byid, uint32_t roots)
{
    if (roots != 0 || byid) return false;
    return g->kind == LGO5_PHASE || (op6_is_x(g) && !S->x);
}

/* The index of a catalogue row by its name (OP4's circuits hold copies of the rows), or LGO5_GATES. */
static uint32_t
op6_gate_index(const lgo5_gate_t *g)
{
    for (uint32_t i = 0; i < LGO5_GATES; i++)
        if (strcmp(lgo5_gate(i)->name, g->name) == 0) return i;
    return LGO5_GATES;
}

/* A bound of OP6 at one run: counted, and the first that fails kept with its run's name, level and counts. */
#define OP6_BOUND(a, cond, ...)                                                                                  \
    do {                                                                                                         \
        (a)->checks++;                                                                                           \
        if (!(cond)) {                                                                                           \
            if ((a)->bad++ == 0) {                                                                               \
                const int len_ = snprintf((a)->first, sizeof((a)->first), "%s: ", what);                         \
                if (len_ >= 0 && (size_t)len_ < sizeof((a)->first))                                               \
                    snprintf((a)->first + len_, sizeof((a)->first) - (size_t)len_, __VA_ARGS__);                 \
            }                                                                                                    \
        }                                                                                                        \
    } while (0)

/*
 * The note's prop:growth on one run of a gate in S's session: a multiply controlled phase on the qubits qs (w_m^j where all of
 * them read 1), or x on qs[0] in a group without X; from the per-level counts of the input (st0, qu0) and of the result (st1,
 * qu1), OPS_MAX_N entries each for the levels 0 to n - 1, into a. At each level i, with B those of the gate's qubits numbered i or more (nb of
 * them) and above telling whether one lies above i: (i) c*_i <= c_i, and the quasi count of the result at i at most c*_i times
 * the input's, and at most 2^|A| times it (the constant over all levels); where each flip-conjugate is U_B or its inverse up to
 * a LIM, c*_i <= 2 + above (the note's text after prop:growth); (ii) at a level that is none of the gate's qubits the stored
 * count of the result at most c*_i times the input's, and for x neither count moving at any level; (iii) with c the largest
 * c_i, c <= 2^|A|, and the result's stored total at most c (|A| + 1) times the input's plus c |A|. Also counted: the levels with
 * c*_i < c_i, the pairs above the paper's bound, and per gate the largest ratio of the result's quasi count to the input's at a
 * level. For x, V_i has one member, so c*_i = c_i = 1.
 */
static void
op6_check(const lgs_session_t *S, op6_acc_t *a, const lgo5_gate_t *gate, const uint32_t *qs, const size_t *st0, const size_t *qu0, const size_t *st1,
          const size_t *qu1, const char *what)
{
    const uint32_t n = S->n, nA = gate->nq, cap = UINT32_C(1) << gate->nq, gi = op6_gate_index(gate);
    const bool xgate = op6_is_x(gate);
    a->runs++;
    a->xruns += xgate;
    uint32_t cmax = 0;
    size_t si = 0, so = 0;
    for (uint32_t i = 0; i < n; i++) {
        uint32_t nb = 0;
        bool above = false, at = false;
        for (uint32_t t = 0; t < nA; t++) {
            if (qs[t] >= i) nb++;
            else above = true;
            if (qs[t] == i) at = true;
        }
        const uint32_t c = lgo5_growth_c(xgate, S->x, nb, above);
        bool lower = false;
        const uint32_t cs = xgate ? 1 : op6_cstar(S->k, S->q, S->x, gate->m, gate->j, nb, above, &lower);
        if (c > cmax) cmax = c;
        si += st0[i];
        so += st1[i];
        a->pairs++;
        a->below_c += cs < c;
        OP6_BOUND(a, cs <= c, "level %u: c*_%u = %u above c_%u = %u", i, i, cs, i, c);
        OP6_BOUND(a, qu1[i] <= (size_t)cs * qu0[i], "(i) at level %u: quasi %zu -> %zu, above c*_%u = %u times (c_%u = %u)", i, qu0[i], qu1[i], i, cs,
                  i, c);
        OP6_BOUND(a, qu1[i] <= (size_t)cap * qu0[i], "level %u: quasi %zu -> %zu, above 2^|A| = %u times", i, qu0[i], qu1[i], cap);
        if (lower && nb > 0) {
            a->lower++;
            OP6_BOUND(a, cs <= 2 + (above ? 1u : 0u), "level %u: each flip-conjugate U_B or its inverse up to a LIM, and c*_%u = %u above 2 + above", i, i, cs);
        }
        if (!xgate && !at) {
            a->off_gate++;
            OP6_BOUND(a, st1[i] <= (size_t)cs * st0[i], "(ii) at level %u, outside the gate: stored %zu -> %zu, above c*_%u = %u times", i, st0[i], st1[i], i,
                      cs);
        }
        if (xgate) OP6_BOUND(a, qu1[i] == qu0[i] && st1[i] == st0[i], "(ii) at level %u: x moved the counts, quasi %zu -> %zu and stored %zu -> %zu", i, qu0[i],
                             qu1[i], st0[i], st1[i]);
        const size_t paper = xgate ? 1 : S->x ? 3 : 2;
        a->paper += qu1[i] > paper * qu0[i];
        if (gi < LGO5_GATES && qu0[i] > 0 && (a->gin[gi] == 0 || qu1[i] * a->gin[gi] > a->gout[gi] * qu0[i])) {
            a->gin[gi] = qu0[i];
            a->gout[gi] = qu1[i];
        }
    }
    OP6_BOUND(a, cmax <= cap, "(iii): the largest c_i is %u, above 2^|A| = %u", cmax, cap);
    OP6_BOUND(a, so <= (size_t)cmax * (nA + 1) * si + (size_t)cmax * nA, "(iii): the stored total %zu -> %zu, above c (|A| + 1) %zu + c |A| with c = %u", si, so,
              si, cmax);
    if (S->x && !xgate) {
        a->phase_x++;
        a->cmax_eq += cmax == cap;
    }
}

/* op6_check on a run of OP3 or OP4 (src): the result r's counts are read here, the input's are given; a run of a session outside the grid is not OP6's. */
static void
op6_note(const lgs_session_t *S, int src, const lgo5_gate_t *gate, const uint32_t *qs, const size_t *st0, const size_t *qu0, LIMDD r, const char *what)
{
    const int gi = ops_grid_index(S);
    if (gi < 0) return;
    size_t st1[OPS_MAX_N], qu1[OPS_MAX_N];
    ops_counts(r, S->n, st1, qu1);
    op6_check(S, &op6_acc[src][gi][ops_arm_index(S)], gate, qs, st0, qu0, st1, qu1, what);
}

/* ======================================================================================================
 * OP3 (steps V3 to V5; design 6.1, 2.3). Step V3 lands its diagonal rows. They assert the note's lem:recurse
 * (the dense comparison after every recursion) and cor:recurse-canon (i) (the canonicity oracle after every
 * gate).
 *   diag   in every group of design 6.2's grid, n = 1 to 5 (6 to 8 at full scale, with the placements of a gate
 *          sampled to 60 there and their count printed), every corpus state, each arm: every diagonal gate of
 *          the catalogue (the phases, rz and crz; on qisq2 those flagged exact) through V3's stand-in for the
 *          dispatch (ops_diag_apply) on every placement: every set of qubits for a phase, which is symmetric
 *          in them (given ascending and descending by turns), every ordered pair for crz, and on floats rz also
 *          by its gate id. Each row: the refs stacks' depths kept (OP11); gate_root up by the phases that are
 *          labels of the group, on the row's worker (the root-label path makes no Lace call) and summed over
 *          the workers for the state's batch; where every phase of the row is a label, no MakeEdge call, no
 *          node and the target kept (6.7's member_recurses); then the dense comparison and the canonicity
 *          oracle (ops_oracle). A row recursed when one of its phases is no label; each (group, arm) has such
 *          rows, and its sessions count diag_miss (both required nonzero).
 *   zero   each diagonal gate at its first placement on the zero edge: the zero edge, nothing counted (op3_zero_rows).
 *   stop   (D286) glimdd_phase_gate of p(3,1) on qisq2, in a forked child with a session of its own: DG5 stops
 *          the run with design 4.1's message; and (V6, D320) GL's stops met through glimdd_phase_gate, each so: a phase
 *          on no qubit, on five, on a qubit twice, on a qubit outside the session (a label of the group) and with m = 0,
 *          and the phase code's on the reduced order 2^24 (op3_stop_pg_fn). Design 1.1's checks (no statement of the note).
 * Step V4 adds the one-qubit rows, which assert lem:recurse (its case (iii)(c), the dense comparison) and
 * cor:recurse-canon (i) (the oracle), with plus making CG6's sums:
 *   1q     in the same sessions, every one-qubit gate of the catalogue that is not diagonal (x, y, h, sx, and on
 *          floats rx, ry, u) on every qubit as its target, by V4's stand-in (ops_cg_apply: CG on no control, then
 *          skip normal form at level 0): the refs depths kept, no root label counted on the row's worker, and for x
 *          and y where they are labels of the group the root-label path too (the same edge on qisq2, the same counts
 *          on floats); then the dense comparison and the oracle. Each (group, arm) has such rows and a nonzero
 *          gate_miss; and each such gate on the zero edge gives the zero edge, with no entry of DG, CG or plus.
 * Step V5 runs every row through the dispatch (ops_v5_gate) and adds the controlled gates that are not diagonal and swap,
 * which assert lem:recurse (the dense comparison) and cor:recurse-canon (i) and, with a control below the target, (ii)
 * (the oracle):
 *   ctl    in the same sessions, cx, cy, ch, cu, ccx and swap (cu on floats) on every ordered placement, so their controls
 *          lie above and below the target; crz, and the phases that no gate id names, also by a gate id on floats
 *          (GATEID_Rz controlled, the dispatch's general way; GATEID_Phase, DG on its gate-id code). Each row: the refs
 *          depths kept; on the row's worker the root labels, design 2.5's paths and the swaps that design 2.8's and
 *          2.5's classification gives (ops_v5_expect); a row of root labels only makes no MakeEdge call and no node;
 *          then the dense comparison and the oracle. At each gate's first placement in a state the direct call of its
 *          path too, the same edge on qisq2 and counts on floats (D301). Each (group, arm) has controlled rows, swap
 *          rows, rows by design 2.5's path, direct rows and a nonzero cgate_miss; and each gate on the zero edge at its
 *          first placement and that placement reversed gives the zero edge with no entry of DG, CG or plus.
 * Step V7 (D322 (c)) hands op6 the counts of every row that recursed on a phase of the catalogue (by its phase, not by
 * GATEID_Phase) or on x in a group without X, before and after (op6_note); the row's own checks are as they were.
 * The fix of workflow 2 (D308) adds rows of the gate table's two projector ids, which the catalogue lacks and which take the
 * dispatch's DG on a gate-id code on every backend (proj0 with its controls too, as u00 = 1), so that a dispatch leaving out
 * its last skip normal form there fails the oracle (6.7's no_snf_root); they assert lem:recurse and cor:recurse-canon (i)
 * and, for proj1 with a control below its target, (ii):
 *   proj   in the same sessions, after each state's rows, GATEID_proj0 and GATEID_proj1 by glimdd_gate on every qubit, by
 *          glimdd_cgate with one control on every ordered pair, and with two and three controls on the first placement and
 *          that placement reversed (op3_proj_rows): the refs depths kept, no root label, design 2.5's path where the
 *          dispatch takes it, the dense comparison and the oracle, and at the first qubit the result glimdd_project's too.
 *          Each (group, arm) has such rows, rows with controls and rows compared with glimdd_project.
 * ====================================================================================================== */

/* The most placements of a gate OP3 lists: every ordered triple of 8 qubits (V5's ccx; 336), pair, or set of up to 4 of them. */
#define OP3_MAX_PLACEMENTS 512
/* At full scale, the placements of a gate at n >= 6 are sampled to this many (design 6.1's OP3). */
#define OP3_SAMPLE 60

/* What OP3 counts over a (group, arm). */
typedef struct {
    ops_oracle_t o;
    uint64_t sessions, states, rows, root_rows, recursed, byid, roots, sampled, zero_rows;
    uint64_t diag_miss, hoist; /* summed over the workers; they follow the lossy cache and the interleaving */
    /* V4: the one-qubit rows at a target, those of a gate that is a label of the group (compared with the root-label
     * path), their rows on the zero edge, and CG's misses (summed over the workers) */
    uint64_t cu_rows, cu_members, cu_zero_rows, gate_miss;
    /* V5: the rows of the controlled gates and of swap, those that took design 2.5's path (a control below the target),
     * the rows that also made a direct call (D301) and those calls, and CG's misses with controls (summed over the workers) */
    uint64_t ctl_rows, swap_rows, below_rows, direct_rows, direct_calls, cgate_miss;
    /* recursion-fix (D308): the rows of the projector ids, those with controls, those by design 2.5's path, and those also
     * compared with glimdd_project */
    uint64_t proj_rows, proj_ctl_rows, proj_below, proj_direct;
} op3_tally_t;

/* A row held for the oracle after the state's batch. */
typedef struct {
    LIMDD r;
    const lgo5_gate_t *gate;
    uint32_t qs[4];
    uint32_t g;
    bool byid;
} op3_held_t;

/*
 * The placements of a gate at n qubits, into P: for a phase every set of its nq qubits, ascending for the even
 * ones and descending for the odd ones in the list; otherwise every ordered tuple of distinct qubits. At n >= 6
 * (full scale) they are sampled to OP3_SAMPLE by an even stride. Returns how many; *all gets how many there were.
 */
static uint32_t
op3_placements(const lgo5_gate_t *g, uint32_t n, uint32_t P[OP3_MAX_PLACEMENTS][4], uint32_t *all)
{
    uint32_t qs[4] = { 0, 0, 0, 0 }, cnt = 0;
    test_assert(op1_first_placement(qs, g->nq, n) == 0);
    do {
        bool ascending = true;
        for (uint32_t i = 1; i < g->nq; i++) ascending = ascending && qs[i - 1] < qs[i];
        if (g->kind == LGO5_PHASE && !ascending) continue;
        test_assert(cnt < OP3_MAX_PLACEMENTS);
        for (uint32_t i = 0; i < 4; i++) P[cnt][i] = i < g->nq ? qs[g->kind == LGO5_PHASE && (cnt & 1) ? g->nq - 1 - i : i] : 0;
        cnt++;
    } while (op1_next_placement(qs, g->nq, n));
    *all = cnt;
    if (n < 6 || cnt <= OP3_SAMPLE) return cnt;
    uint32_t kept = 0;
    for (uint32_t i = 0; i < cnt; i++) {
        if ((uint64_t)(i + 1) * OP3_SAMPLE / cnt == (uint64_t)i * OP3_SAMPLE / cnt) continue;
        for (uint32_t k = 0; k < 4; k++) P[kept][k] = P[i][k];
        kept++;
    }
    return kept;
}

/* A row's name, for its failures. */
static void
op3_name(const lgs_session_t *S, const char *sname, const lgo5_gate_t *gate, const uint32_t *qs, bool byid, char *buf, size_t size)
{
    char at[32];
    op1_placement_str(qs, gate->nq, at, sizeof(at));
    snprintf(buf, size, "op3 (%u,%u%s) %s n=%u: %s%s on %s of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, gate->name,
             byid ? " by its gate id" : "", at, sname);
}

/*
 * One row of OP3 (V3's diagonal rows; from V5 every gate of the catalogue, through the dispatch, ops_v5_gate): the gate
 * on qs of e, whose counts are st0, qu0 and dense reference v; its result held for the oracle. The refs stacks' depths
 * kept (OP11); on the row's worker the root labels, design 2.5's paths and the swaps that ops_v5_expect gives (the
 * root-label path, 2.5's sums and glimdd_swap count on the calling worker, as plain functions or tasks RUN there); a row
 * of root labels only makes no MakeEdge call and no node and keeps the target and the counts (6.7's member_recurses).
 * At first (the gate's first placement in the state) the direct calls of D301 too, held below the result.
 */
static int
op3_row(const lgs_session_t *S, op3_tally_t *t, LIMDD e, const size_t *st0, const size_t *qu0, const lgo5_gate_t *gate, const uint32_t *qs,
        bool byid, const char *sname, op3_held_t **held, size_t *nheld, size_t *cap, uint64_t *roots_want, const lgo_cx *v, bool first)
{
    char what[192];
    op3_name(S, sname, gate, qs, byid, what, sizeof(what));
    ops_v5_expect_t x;
    ops_v5_expect(S, gate, qs, byid, v, &x);
    size_t d0[3];
    ops_depths(d0);
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0, c0[3], c1[3];
    ops_own(&me0, &gr0);
    ops_v5_own(c0);
    const size_t nodes0 = limdd_node_table_count();
    uint32_t g = 0;
    const LIMDD r = ops_v5_gate(S, e, gate, qs, byid, &g);
    const size_t nodes1 = limdd_node_table_count();
    ops_own(&me1, &gr1);
    ops_v5_own(c1);
    ops_depths_same(d0, what);
    /* V7 (D322 (c)): OP6 reads the rows that recursed on a phase of the catalogue, or on x in a group without X */
    if (op6_reads(S, gate, byid, x.roots)) op6_note(S, OP6_OP3, gate, qs, st0, qu0, r, what);
    bool root_only = false;
    if (ops_is_diag(gate)) {
        t->rows++;
        t->byid += byid;
        t->roots += x.roots;
        root_only = !byid && x.roots == ops_diag_phases(gate);
        if (root_only) t->root_rows++;
        else t->recursed++;
    } else if (ops_is_cu1(gate)) {
        t->cu_rows++;
        t->cu_members += x.roots;
        root_only = x.roots == 1;
    } else if (gate->kind == LGO5_SWAP) {
        t->swap_rows++;
    } else {
        t->ctl_rows++;
    }
    t->below_rows += x.below;
    *roots_want += x.roots;
    OPS_CHECK(gr1 - gr0 == x.roots, "%s: gate_root counted %" PRIu64 " on the row's worker, the dispatch's root labels here %u", what, gr1 - gr0, x.roots);
    OPS_CHECK(c1[1] - c0[1] == x.below && c1[2] - c0[2] == x.swaps,
              "%s: below counted %" PRIu64 " and swap %" PRIu64 " on the row's worker, wanted %u and %u", what, c1[1] - c0[1], c1[2] - c0[2], x.below,
              x.swaps);
    if (root_only) {
        OPS_CHECK(me1 == me0 && nodes1 == nodes0, "%s: %" PRIu64 " MakeEdge calls and %zu nodes for root labels only", what, me1 - me0, nodes1 - nodes0);
        OPS_CHECK(limdd_target(r) == limdd_target(e), "%s: a root label changed the target", what);
        size_t st1[OPS_MAX_N], qu1[OPS_MAX_N];
        ops_counts(r, S->n, st1, qu1);
        OPS_CHECK(ops_counts_eq(st0, qu0, st1, qu1), "%s: root labels changed the per-level counts", what);
    }
    if (*nheld == *cap) {
        *cap = *cap ? 2 * *cap : 256;
        op3_held_t *hv = (op3_held_t *)realloc(*held, *cap * sizeof(op3_held_t));
        test_assert(hv != NULL);
        *held = hv;
    }
    op3_held_t *h = &(*held)[(*nheld)++];
    memset(h, 0, sizeof(*h));
    h->r = r;
    h->gate = gate;
    for (uint32_t i = 0; i < gate->nq; i++) h->qs[i] = qs[i];
    h->g = g;
    h->byid = byid;
    (void)limdd_refs_push(r);
    if (first) {
        const uint32_t made = ops_v5_direct(S, e, r, gate, qs, byid, roots_want, what);
        t->direct_rows += made != 0;
        t->direct_calls += made;
    }
    return 0;
}

/* One row of OP3's one-qubit gates (step V4; from V5 through the dispatch, op3_row): the gate on qubit tq of e. */
static int
op3_cu_row(const lgs_session_t *S, op3_tally_t *t, LIMDD e, const size_t *st0, const size_t *qu0, const lgo5_gate_t *gate, uint32_t tq,
           const char *sname, op3_held_t **held, size_t *nheld, size_t *cap, uint64_t *roots_want, const lgo_cx *v, bool first)
{
    return op3_row(S, t, e, st0, qu0, gate, &tq, false, sname, held, nheld, cap, roots_want, v, first);
}

/*
 * Every gate of the catalogue on every placement of one state (V3 the diagonal ones, V4 the one-qubit ones, V5 the
 * controlled ones and swap; through the dispatch from V5), the workers' sums, then the oracle on the held results.
 */
static int
op3_state(const lgs_session_t *S, op3_tally_t *t, LIMDD e, ops_bufs_t *B, const char *sname)
{
    const bool exact = S->backend == QISQ2_MAP;
    size_t st0[OPS_MAX_N], qu0[OPS_MAX_N];
    ops_counts(e, S->n, st0, qu0);
    const uint64_t gen0 = limdd_lim_generation();
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0, roots_want = 0;
    ops_counters(&me0, &gr0);
    glimdd_gstats_t s0, s1;
    memset(&s0, 0, sizeof(s0));
    memset(&s1, 0, sizeof(s1));
    glimdd_gstats_read(&s0);
    op3_held_t *held = NULL;
    size_t nheld = 0, cap = 0;
    uint32_t P[OP3_MAX_PLACEMENTS][4];
    memset(P, 0, sizeof(P));
    for (uint32_t i = 0; i < LGO5_GATES; i++) {
        const lgo5_gate_t *gate = lgo5_gate(i);
        if (!ops_is_diag(gate) || gate->nq > S->n || (exact && !gate->exact)) continue;
        uint32_t all = 0;
        const uint32_t np = op3_placements(gate, S->n, P, &all);
        t->sampled += all - np;
        for (uint32_t p = 0; p < np; p++) {
            if (op3_row(S, t, e, st0, qu0, gate, P[p], false, sname, &held, &nheld, &cap, &roots_want, B->v0, p == 0)) return 1;
            /* V5: by a gate id too, on floats, for rz (V3's), crz and a phase that no gate id names */
            if (!exact && ops_v5_has_byid(gate) && op3_row(S, t, e, st0, qu0, gate, P[p], true, sname, &held, &nheld, &cap, &roots_want, B->v0, p == 0))
                return 1;
        }
    }
    /* V4: the one-qubit gates that are not diagonal, on every qubit as their target. */
    for (uint32_t i = 0; i < LGO5_GATES; i++) {
        const lgo5_gate_t *gate = lgo5_gate(i);
        if (!ops_is_cu1(gate) || (exact && !gate->exact)) continue;
        for (uint32_t tq = 0; tq < S->n; tq++)
            if (op3_cu_row(S, t, e, st0, qu0, gate, tq, sname, &held, &nheld, &cap, &roots_want, B->v0, tq == 0)) return 1;
    }
    /* V5: the controlled gates that are not diagonal and swap, on every ordered placement: controls above and below. */
    for (uint32_t i = 0; i < LGO5_GATES; i++) {
        const lgo5_gate_t *gate = lgo5_gate(i);
        if (ops_is_diag(gate) || ops_is_cu1(gate) || gate->nq > S->n || (exact && !gate->exact)) continue;
        uint32_t all = 0;
        const uint32_t np = op3_placements(gate, S->n, P, &all);
        t->sampled += all - np;
        for (uint32_t p = 0; p < np; p++)
            if (op3_row(S, t, e, st0, qu0, gate, P[p], false, sname, &held, &nheld, &cap, &roots_want, B->v0, p == 0)) return 1;
    }
    char what[160];
    snprintf(what, sizeof(what), "op3 (%u,%u%s) %s n=%u: %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, sname);
    ops_counters(&me1, &gr1);
    glimdd_gstats_read(&s1);
    t->cgate_miss += s1.cgate_miss - s0.cgate_miss;
    OPS_CHECK(gr1 - gr0 == roots_want, "%s: over the state's rows the workers counted %" PRIu64 " root labels, its rows %" PRIu64, what, gr1 - gr0,
              roots_want);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the rows", what);
    for (size_t i = 0; i < nheld; i++) {
        const op3_held_t *h = &held[i];
        char name[192];
        op3_name(S, sname, h->gate, h->qs, h->byid, name, sizeof(name));
        ops_held_t ref;
        memset(&ref, 0, sizeof(ref));
        ref.gate = h->gate;
        for (uint32_t k = 0; k < 4; k++) ref.qs[k] = h->qs[k];
        ref.lam = -1;
        if (ops_held_reference(S, &ref, B)) return 1;
        ops_oracle(S, h->r, h->g, B->v1, B->w1, &t->o, name);
    }
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the oracle", what);
    limdd_refs_pop((long)nheld);
    free(held);
    return 0;
}

/*
 * Every gate of the catalogue on the zero edge, at its first placement and, with two or more qubits, that placement
 * reversed (so that a control lies below the target), through the dispatch (from V5; by a gate id too on floats where
 * the gate has such a row): the zero edge, with no MakeEdge call and no root label on the row's worker, below and swap as
 * the dispatch's paths count them (D299 (c)), the refs depths kept, and over the rows no entry of DG, CG, CG with
 * controls or plus computed on any worker (each returns the zero edge before it counts; cor:gate-root's "the zero edge
 * stays zero").
 */
static int
op3_zero_rows(const lgs_session_t *S, op3_tally_t *t)
{
    const bool exact = S->backend == QISQ2_MAP;
    glimdd_gstats_t g0, g1;
    memset(&g0, 0, sizeof(g0));
    memset(&g1, 0, sizeof(g1));
    glimdd_gstats_read(&g0);
    lgo_cx zero[OPS_DIM];
    memset(zero, 0, sizeof(zero));
    for (uint32_t i = 0; i < LGO5_GATES; i++) {
        const lgo5_gate_t *gate = lgo5_gate(i);
        if (gate->nq > S->n || (exact && !gate->exact)) continue;
        uint32_t qs[2][4];
        memset(qs, 0, sizeof(qs));
        test_assert(op1_first_placement(qs[0], gate->nq, S->n) == 0);
        for (uint32_t k = 0; k < gate->nq; k++) qs[1][k] = qs[0][gate->nq - 1 - k];
        for (int p = 0; p < (gate->nq > 1 ? 2 : 1); p++) {
            for (int byid = 0; byid < (!exact && ops_v5_has_byid(gate) ? 2 : 1); byid++) {
                char what[192];
                op3_name(S, "the zero edge", gate, qs[p], byid != 0, what, sizeof(what));
                ops_v5_expect_t x;
                ops_v5_expect(S, gate, qs[p], byid != 0, zero, &x);
                size_t d0[3];
                ops_depths(d0);
                uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0, c0[3], c1[3];
                ops_own(&me0, &gr0);
                ops_v5_own(c0);
                uint32_t g = 0;
                const LIMDD r = ops_v5_gate(S, limdd_zero_edge(), gate, qs[p], byid != 0, &g);
                ops_own(&me1, &gr1);
                ops_v5_own(c1);
                ops_depths_same(d0, what);
                if (ops_is_cu1(gate)) t->cu_zero_rows++;
                else t->zero_rows++;
                OPS_CHECK(r == limdd_zero_edge() && me1 == me0 && gr1 == gr0, "%s: not the zero edge with nothing counted (%" PRIu64 " MakeEdge calls, %" PRIu64
                          " root labels)", what, me1 - me0, gr1 - gr0);
                OPS_CHECK(c1[1] - c0[1] == x.below && c1[2] - c0[2] == x.swaps, "%s: below counted %" PRIu64 " and swap %" PRIu64 ", wanted %u and %u", what,
                          c1[1] - c0[1], c1[2] - c0[2], x.below, x.swaps);
            }
        }
    }
    glimdd_gstats_read(&g1);
    OPS_CHECK(g1.diag_miss == g0.diag_miss && g1.gate_miss == g0.gate_miss && g1.cgate_miss == g0.cgate_miss && g1.plus_miss == g0.plus_miss,
              "op3 (%u,%u%s) %s n=%u: the zero edge's rows counted %" PRIu64 " entries of DG, %" PRIu64 " of CG, %" PRIu64 " of CG with controls and %" PRIu64
              " of plus", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, g1.diag_miss - g0.diag_miss, g1.gate_miss - g0.gate_miss,
              g1.cgate_miss - g0.cgate_miss, g1.plus_miss - g0.plus_miss);
    return 0;
}

/*
 * One row of the projector ids (D308): GATEID_proj0 (b = 0) or GATEID_proj1 (b = 1) on qs of e (the controls first, the
 * target last), through glimdd_gate or glimdd_cgate. Its matrix on its own qubits is diagonal: 1 but where every control reads
 * 1, there u00 = 1 - b where the target reads 0 and u11 = b where it reads 1; the dense reference is that matrix on the state's
 * B->v0 (B->w0, exact weights, on qisq2). On the row's worker no root label, no swap, and design 2.5's path counted where the
 * dispatch takes it: proj1 with a control below its target (u00 = 0 sends a controlled proj1 the general way), never proj0
 * (u00 = 1: DG on its gate-id code, symmetric in its qubits). Then the refs depths kept, the dense comparison and the
 * canonicity oracle (g = 1); with direct, the result against glimdd_project(e, target, b) too (ops_v5_same).
 */
static int
op3_proj_row(const lgs_session_t *S, op3_tally_t *t, LIMDD e, ops_bufs_t *B, int b, const uint32_t *qs, uint32_t nq, bool direct, const char *sname)
{
    const uint32_t n = S->n, nc = nq - 1, tq = qs[nc], id = b == 0 ? GATEID_proj0 : GATEID_proj1;
    const uint64_t N = UINT64_C(1) << n;
    char at[32], what[192];
    op1_placement_str(qs, nq, at, sizeof(at));
    snprintf(what, sizeof(what), "op3 (%u,%u%s) %s n=%u: proj%d by its gate id on %s of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, b, at, sname);
    uint32_t below = 0;
    for (uint32_t i = 0; i < nc; i++) below |= b == 1 && qs[i] > tq;
    size_t d0[3];
    ops_depths(d0);
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0, c0[3], c1[3];
    ops_own(&me0, &gr0);
    ops_v5_own(c0);
    const LIMDD r0 = nc == 0 ? glimdd_gate(e, id, tq, n) : glimdd_cgate(e, id, qs, nc, tq, n);
    ops_own(&me1, &gr1);
    ops_v5_own(c1);
    ops_depths_same(d0, what);
    /* Pushed right after the depths are read; no Lace call comes between. */
    const LIMDD r = limdd_refs_push(r0);
    t->proj_rows++;
    t->proj_ctl_rows += nc > 0;
    t->proj_below += below;
    OPS_CHECK(gr1 == gr0 && c1[1] - c0[1] == below && c1[2] == c0[2],
              "%s: on the row's worker gate_root %" PRIu64 ", below %" PRIu64 " and swap %" PRIu64 "; wanted 0, %u and 0", what, gr1 - gr0, c1[1] - c0[1],
              c1[2] - c0[2], below);
    const uint32_t dim = UINT32_C(1) << nq, cm = (UINT32_C(1) << nc) - 1;
    lgo_cx M[256];
    EVBDD_WGT W[256];
    for (uint32_t x = 0; x < dim * dim; x++) {
        M[x] = lgo_c(0, 0);
        W[x] = EVBDD_ZERO;
    }
    for (uint32_t y = 0; y < dim; y++) {
        const bool one = (y & cm) != cm || (int)((y >> nc) & 1) == b;
        M[(size_t)y * dim + y] = lgo_c(one ? 1 : 0, 0);
        W[(size_t)y * dim + y] = one ? EVBDD_ONE : EVBDD_ZERO;
    }
    memcpy(B->v1, B->v0, (size_t)N * sizeof(lgo_cx));
    test_assert(lgo5_apply_matrix_cx(M, nq, qs, n, B->v1));
    if (S->backend == QISQ2_MAP) {
        memcpy(B->w1, B->w0, (size_t)N * sizeof(EVBDD_WGT));
        test_assert(lgo5_apply_matrix_wgt(W, nq, qs, n, B->w1));
    }
    ops_oracle(S, r, 1, B->v1, B->w1, &t->o, what);
    if (direct) {
        OPS_CHECK(ops_v5_same(S, glimdd_project(e, tq, b), r), "%s: the dispatch and glimdd_project differ", what);
        t->proj_direct++;
    }
    limdd_refs_pop(1);
    return 0;
}

/*
 * The projector ids' rows of one state (D308): each id by glimdd_gate on every qubit, by glimdd_cgate with one control on every
 * ordered pair of qubits, and with two and three controls on the first placement and that placement reversed (its controls
 * then below its target); at the first qubit with no control the comparison with glimdd_project too. Within one session with
 * no collection (asserted), so the oracle's edges compare by handle on qisq2.
 */
static int
op3_proj_rows(const lgs_session_t *S, op3_tally_t *t, LIMDD e, ops_bufs_t *B, const char *sname)
{
    const uint32_t n = S->n;
    const uint64_t gen0 = limdd_lim_generation();
    for (int b = 0; b < 2; b++) {
        for (uint32_t nq = 1; nq <= 4 && nq <= n; nq++) {
            uint32_t qs[4] = { 0, 0, 0, 0 };
            test_assert(op1_first_placement(qs, nq, n) == 0);
            if (nq <= 2) {
                bool first = true;
                do {
                    if (op3_proj_row(S, t, e, B, b, qs, nq, first && nq == 1, sname)) return 1;
                    first = false;
                } while (op1_next_placement(qs, nq, n));
                continue;
            }
            uint32_t rev[4] = { 0, 0, 0, 0 };
            for (uint32_t i = 0; i < nq; i++) rev[i] = qs[nq - 1 - i];
            if (op3_proj_row(S, t, e, B, b, qs, nq, false, sname) || op3_proj_row(S, t, e, B, b, rev, nq, false, sname)) return 1;
        }
    }
    OPS_CHECK(limdd_lim_generation() == gen0, "op3 (%u,%u%s) %s n=%u: %s: a collection ran inside the projector ids' rows", S->k, S->q, S->x ? ",X" : "",
              ops_arm_of(S), n, sname);
    return 0;
}

static int
op3_session(const lgs_session_t *S)
{
    op3_tally_t *const t = (op3_tally_t *)S->ctx;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    t->sessions++;
    glimdd_gstats_t g0, g1;
    memset(&g0, 0, sizeof(g0));
    memset(&g1, 0, sizeof(g1));
    glimdd_gstats_read(&g0);
    int rc = op3_zero_rows(S, t);
    for (int st = 0; st < LGO5_STATES && rc == 0; st++) {
        if (!ops_state(S, (lgo5_state_t)st, B, &e)) continue;
        t->states++;
        rc = op3_state(S, t, e, B, lgo5_state_name((lgo5_state_t)st));
        /* recursion-fix (D308): the projector ids, through the dispatch; B->v0 (B->w0) is still the state's reference */
        if (rc == 0) rc = op3_proj_rows(S, t, e, B, lgo5_state_name((lgo5_state_t)st));
    }
    glimdd_gstats_read(&g1);
    t->diag_miss += g1.diag_miss - g0.diag_miss;
    t->hoist += g1.hoist - g0.hoist;
    t->gate_miss += g1.gate_miss - g0.gate_miss;
    limdd_refs_popptr(1);
    free(B);
    return rc;
}

static int
op3_line(ops_group_t g, int arm, const op3_tally_t *t)
{
    char info[192] = "exact oracle";
    if (arm != OPS_ARM_QISQ2) ops_oracle_info(&t->o, info, sizeof(info));
    OPS_CHECK(t->recursed > 0 && t->diag_miss > 0, "op3 (%u,%u%s) %s: %" PRIu64 " recursive rows, diag_miss %" PRIu64 ": the recursion was not reached",
              g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->recursed, t->diag_miss);
    OPS_CHECK(t->cu_rows > 0 && t->gate_miss > 0, "op3 (%u,%u%s) %s: %" PRIu64 " one-qubit rows, gate_miss %" PRIu64 ": the recursion at a target was not reached",
              g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->cu_rows, t->gate_miss);
    /* V5: the recursion with controls above, design 2.5's path, swap and the direct calls reached in every (group, arm) */
    OPS_CHECK(t->ctl_rows > 0 && t->cgate_miss > 0 && t->below_rows > 0 && t->swap_rows > 0 && t->direct_rows > 0,
              "op3 (%u,%u%s) %s: %" PRIu64 " controlled rows, cgate_miss %" PRIu64 ", %" PRIu64 " rows by design 2.5, %" PRIu64 " swap rows, %" PRIu64
              " direct rows: a path of the dispatch was not reached",
              g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->ctl_rows, t->cgate_miss, t->below_rows, t->swap_rows, t->direct_rows);
    /* recursion-fix (D308): the projector ids reached in every (group, arm), with controls and against glimdd_project */
    OPS_CHECK(t->proj_rows > 0 && t->proj_ctl_rows > 0 && t->proj_direct > 0,
              "op3 (%u,%u%s) %s: %" PRIu64 " rows of the projector ids, %" PRIu64 " with controls, %" PRIu64 " against glimdd_project: the dispatch's DG on a"
              " gate-id code was not reached",
              g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->proj_rows, t->proj_ctl_rows, t->proj_direct);
    printf("op3 (%u,%u%s) %s: %" PRIu64 " sessions, %" PRIu64 " states, every gate through the dispatch; %" PRIu64 " rows of the diagonal gates (%" PRIu64
           " of them by a gate id, %" PRIu64 " placements left out by sampling): %" PRIu64 " recursed, %" PRIu64 " root labels only (%" PRIu64 " root labels); %" PRIu64
           " on the zero edge; %" PRIu64 " rows of the one-qubit gates at their target (%" PRIu64 " of them labels here, by the root label), %" PRIu64
           " on the zero edge; %" PRIu64 " rows of the controlled gates and %" PRIu64 " of swap, %" PRIu64 " rows by design 2.5's path; %" PRIu64
           " rows also by %" PRIu64 " direct calls; %" PRIu64 " rows of the projector ids by their gate ids (%" PRIu64 " with controls, %" PRIu64
           " by design 2.5's path, %" PRIu64 " also by glimdd_project); %" PRIu64 " results through the oracle; counts info: diag_miss %" PRIu64 ", hoist %" PRIu64
           ", gate_miss %" PRIu64 ", cgate_miss %" PRIu64 "; %s; %" PRIu64 " checks, %" PRIu64 " failed\n",
           g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->sessions, t->states, t->rows, t->byid, t->sampled, t->recursed, t->root_rows, t->roots,
           t->zero_rows, t->cu_rows, t->cu_members, t->cu_zero_rows, t->ctl_rows, t->swap_rows, t->below_rows, t->direct_rows, t->direct_calls, t->proj_rows,
           t->proj_ctl_rows, t->proj_below, t->proj_direct, t->o.rows, t->diag_miss, t->hoist, t->gate_miss, t->cgate_miss, info, ops_checks, ops_failed);
    return ops_failed != 0;
}

/* A phase that is not exact on qisq2 weights, p(3,1), through glimdd_phase_gate on |0> + |1> in (0,2,X): DG5 stops the run. */
static int
op3_stop_inexact_fn(const lgs_session_t *S)
{
    (void)S;
    EVBDD_WGT plus[2] = { EVBDD_ONE, EVBDD_ONE };
    LIMDD e = glimdd_from_amps(ops_amp_wgt, plus);
    limdd_refs_pushptr(&e);
    const uint32_t q0 = 0;
    (void)glimdd_phase_gate(e, &q0, 1, 3, 1);
    limdd_refs_popptr(1);
    return 0;
}

/*
 * V6 (D320): GL's stops met through glimdd_phase_gate (design 1.1, D262), and the phase code's after GL refuses, each in a forked
 * child with a session of its own on |+>|+> (n = 2, (0,2,X), qisq2): a phase on no qubit, on five, on qubit 1 twice, Z on qubit 2
 * of 2 (a label of the group, so that GL's own check stops it), m = 0, and the reduced order 2^24.
 */
static int op3_stop_arg;

static int
op3_stop_pg_fn(const lgs_session_t *S)
{
    (void)S;
    EVBDD_WGT plus[4] = { EVBDD_ONE, EVBDD_ONE, EVBDD_ONE, EVBDD_ONE };
    LIMDD e = glimdd_from_amps(ops_amp_wgt, plus);
    limdd_refs_pushptr(&e);
    static const uint32_t five[5] = { 0, 1, 0, 1, 0 }, twice[2] = { 1, 1 }, out[1] = { 2 };
    switch (op3_stop_arg) {
    case 0: (void)glimdd_phase_gate(e, five, 0, 2, 1); break;
    case 1: (void)glimdd_phase_gate(e, five, 5, 2, 1); break;
    case 2: (void)glimdd_phase_gate(e, twice, 2, 2, 1); break;
    case 3: (void)glimdd_phase_gate(e, out, 1, 2, 1); break;
    case 4: (void)glimdd_phase_gate(e, five, 1, 0, 1); break;
    default: (void)glimdd_phase_gate(e, five, 1, UINT32_C(1) << 24, 1); break;
    }
    limdd_refs_popptr(1);
    return 0;
}

static int
op3(void)
{
    ops_count_reset();
    const ops_child_t c = { 1, OPS_GX(0, 2), QISQ2_MAP, op3_stop_inexact_fn };
    if (child_stops(ops_child_session, &c, "glimdd: w_m^j is not exact on qisq2 weights (m' must divide 8; here m' = 3)",
                    "op3: glimdd_phase_gate of p(3,1) on qisq2"))
        return 1;
    /* V6 (D320): GL's stops through glimdd_phase_gate. */
    static const struct {
        const char *text, *what;
    } pg_stops[6] = {
        { "glimdd: a gate on no qubit (0 qubits named)", "op3: glimdd_phase_gate on no qubit" },
        { "glimdd: a gate on more than 4 qubits (5 named)", "op3: glimdd_phase_gate on five qubits" },
        { "glimdd: a gate names qubit 1 twice", "op3: glimdd_phase_gate on qubit 1 twice" },
        { "glimdd: a gate names qubit 2 of a session of 2 qubits", "op3: glimdd_phase_gate of Z on qubit 2 of 2" },
        { "glimdd: a phase (R_m)^j needs m >= 1, not m = 0", "op3: glimdd_phase_gate with m = 0" },
        { "glimdd: a phase whose reduced order 16777216 is not below 2^24", "op3: glimdd_phase_gate of the order 2^24" },
    };
    const ops_child_t cp = { 2, OPS_GX(0, 2), QISQ2_MAP, op3_stop_pg_fn };
    for (int i = 0; i < 6; i++) {
        op3_stop_arg = i;
        if (child_stops(ops_child_session, &cp, pg_stops[i].text, pg_stops[i].what)) return 1;
    }
    printf("op3: stops: glimdd_phase_gate of p(3,1) on qisq2, and (D320) glimdd_phase_gate on no qubit, on five, on a qubit twice, on a qubit outside the session,"
           " with m = 0 and of the reduced order 2^24, each in a child, exit 1 with its message; %" PRIu64 " checks, %" PRIu64 " failed\n",
           ops_checks, ops_failed);
    int bad = ops_failed != 0;
    const uint32_t nmax = ops_full_scale() ? OPS_MAX_N : 5;
    for (size_t i = 0; i < OPS_GRID; i++) {
        for (int arm = 0; arm < OPS_ARMS; arm++) {
            ops_count_reset();
            op3_tally_t t;
            memset(&t, 0, sizeof(t));
            for (uint32_t n = 1; n <= nmax; n++) {
                if (!ops_arm_runs(arm, ops_grid[i], n)) continue;
                if (ops_arm_session(n, ops_grid[i], arm, op3_session, &t)) return 1;
            }
            if (t.sessions == 0) continue;
            bad += op3_line(ops_grid[i], arm, &t);
        }
    }
    return bad != 0;
}

/* ======================================================================================================
 * OP4 (step V5; design 6.1): random circuits checked after every gate. Asserts the note's cor:recurse-canon (the
 * canonicity oracle after every gate of a sequence), and lem:recurse and cor:gate-root (the dense comparison and the
 * oracle after its recursive and its member gates).
 *   In every group of design 6.2's grid, 40 circuits (lgo5_circuit), circuit s on n = 2 + (s mod 5) qubits with 4n gates,
 *   from the Clifford+T set for even s and from design 6.1's generic set for odd s, the same circuits on every arm; each
 *   from |0^n> by glimdd_basis_state, every gate through the dispatch (ops_v5_gate), and after every gate the refs
 *   stacks' depths kept, the dense comparison and the canonicity oracle (ops_oracle, design 4.5's g the library calls
 *   since the circuit's start) against the dense vector the same gates were applied to (doubles, and on qisq2 exact
 *   weights). Arms (OP8): qisq2 runs the Clifford+T circuits (the generic set's angles are not exact there), complex all,
 *   complex with L2 those at n <= 4. A session per (group, arm, n) runs that n's circuits, with no collection in it
 *   (asserted per circuit). Step V7 (D322 (c)): before each gate that will recurse on a phase or on x in a group without X, the
 *   state's counts are read, and with the result's handed to op6 (op6_note); the gate's own checks are as they were.
 * ====================================================================================================== */

#define OP4_CIRCUITS 40

typedef struct {
    ops_oracle_t o;
    uint64_t sessions, circuits, generic, gates, roots;
} op4_tally_t;

static int
op4_session(const lgs_session_t *S)
{
    op4_tally_t *const t = (op4_tally_t *)S->ctx;
    const bool exact = S->backend == QISQ2_MAP;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    lgo5_cstep_t steps[LGO5_CIRC_MAX];
    memset(steps, 0, sizeof(steps));
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    t->sessions++;
    for (uint32_t s = 0; s < OP4_CIRCUITS; s++) {
        const bool generic = s % 2 == 1;
        if (2 + s % 5 != n || (generic && exact)) continue;
        t->circuits++;
        t->generic += generic;
        const uint64_t seed = lgs_mix(OPS_SEED ^ ((uint64_t)S->k << 48 | (uint64_t)S->q << 24 | (uint64_t)S->x << 20 | UINT64_C(0x4c) << 8 | s));
        const uint32_t len = lgo5_circuit(generic, n, seed, steps);
        bool zeros[64 * LIMDD_PAULI_WORDS] = { 0 };
        e = glimdd_basis_state(zeros);
        for (uint64_t y = 0; y < N; y++) {
            B->v0[y] = lgo_c(y == 0 ? 1 : 0, 0);
            B->w0[y] = y == 0 ? EVBDD_ONE : EVBDD_ZERO;
        }
        const uint64_t gen0 = limdd_lim_generation();
        uint32_t g = 0;
        for (uint32_t i = 0; i < len; i++) {
            const lgo5_gate_t *gate = &steps[i].g;
            char at[32], what[192];
            op1_placement_str(steps[i].qs, gate->nq, at, sizeof(at));
            snprintf(what, sizeof(what), "op4 (%u,%u%s) %s n=%u: circuit %u, gate %u, %s on %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, s, i, gate->name, at);
            size_t d0[3];
            ops_depths(d0);
            /* V7 (D322 (c)): before a gate that OP6 reads (one that will recurse on a phase, or on x without X), the state's counts */
            bool grow = false;
            size_t gst0[OPS_MAX_N] = { 0 }, gqu0[OPS_MAX_N] = { 0 };
            if (gate->kind == LGO5_PHASE || op6_is_x(gate)) {
                ops_v5_expect_t x;
                ops_v5_expect(S, gate, steps[i].qs, false, B->v0, &x);
                grow = op6_reads(S, gate, false, x.roots);
                if (grow) ops_counts(e, n, gst0, gqu0);
            }
            uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0;
            ops_own(&me0, &gr0);
            uint32_t calls = 0;
            const LIMDD r = ops_v5_gate(S, e, gate, steps[i].qs, false, &calls);
            ops_own(&me1, &gr1);
            ops_depths_same(d0, what);
            if (grow) op6_note(S, OP6_OP4, gate, steps[i].qs, gst0, gqu0, r, what);
            e = r;
            g += calls;
            t->gates++;
            t->roots += gr1 - gr0;
            test_assert(lgo5_apply_cx(gate, steps[i].qs, n, B->v0));
            if (exact) test_assert(lgo5_apply_wgt(gate, steps[i].qs, n, B->w0));
            ops_oracle(S, e, g, B->v0, B->w0, &t->o, what);
        }
        OPS_CHECK(limdd_lim_generation() == gen0, "op4 (%u,%u%s) %s n=%u: circuit %u: a collection ran inside it", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, s);
    }
    limdd_refs_popptr(1);
    free(B);
    return 0;
}

static int
op4(void)
{
    int bad = 0;
    for (size_t i = 0; i < OPS_GRID; i++) {
        for (int arm = 0; arm < OPS_ARMS; arm++) {
            ops_count_reset();
            op4_tally_t t;
            memset(&t, 0, sizeof(t));
            for (uint32_t n = 2; n <= 6; n++) {
                if (!ops_arm_runs(arm, ops_grid[i], n)) continue;
                if (ops_arm_session(n, ops_grid[i], arm, op4_session, &t)) return 1;
            }
            if (t.sessions == 0) continue;
            char info[192] = "exact oracle";
            if (arm != OPS_ARM_QISQ2) ops_oracle_info(&t.o, info, sizeof(info));
            OPS_CHECK(t.gates > 0, "op4 (%u,%u%s) %s: no gate checked", ops_grid[i].k, ops_grid[i].q, ops_grid[i].x ? ",X" : "", ops_arm_names[arm]);
            /* recursion-fix (D312): the root labels follow the dispatch's classification of each gate on a canonical state, on the
             * calling worker, so they are compared */
            printf("op4 (%u,%u%s) %s: %" PRIu64 " sessions, %" PRIu64 " circuits (%" PRIu64 " of the generic set), %" PRIu64
                   " gates through the dispatch, each checked after it; %" PRIu64 " results through the oracle; %" PRIu64
                   " root labels on the calling worker; %s; %" PRIu64 " checks, %" PRIu64 " failed\n",
                   ops_grid[i].k, ops_grid[i].q, ops_grid[i].x ? ",X" : "", ops_arm_names[arm], t.sessions, t.circuits, t.generic, t.gates, t.o.rows, t.roots, info,
                   ops_checks, ops_failed);
            bad += ops_failed != 0;
        }
    }
    return bad != 0;
}

/* ======================================================================================================
 * OP5 (steps V2, V3, V4 and V6; design 6.1, 3). At V2 its scale and basis-state rows. The scale rows assert
 * the note's cor:gate-root, its scalar case (the paragraph Operations of sec:gates); the basis-state rows
 * design 3.5 (no statement of the note).
 *   scale   in every group of design 6.2's grid, n = 1 to 5 (8 at full scale), each arm: every corpus state
 *           times 1, -1, i/2 and 0, and the zero edge times 2 (ops_scale_row).
 *   basis   every basis state |b> by glimdd_basis_state: n MakeEdge calls on the row's worker (n per state
 *           summed over the workers for the batch), the dense comparison and the canonicity oracle.
 * Step V3 adds its project rows, which assert the note's lem:recurse (its case (iii)(d), the dense comparison)
 * and cor:recurse-canon (i) (the canonicity oracle), by the paragraph Operations of sec:gates (design 3.3):
 *   project  every corpus state and the zero edge, every qubit, both bits, by glimdd_project
 *            (op5_project_rows); and the two stops of D286 (a qubit outside the session, a bit that is neither 0
 *            nor 1), each in a forked child with a session of its own.
 * Step V4 adds its restrict rows, which assert lem:recurse (its case (iii)(c)) and cor:recurse-canon (i), by the paragraph
 * Operations; its plus rows, which assert design 3.1 (no statement of the note); and its plus contract rows, which assert
 * the sum contract that cor:recurse-canon (i) and (ii) require of every sum (design 3.1, 13.7):
 *   restrict  every corpus state and the zero edge, every qubit, both bits, by glimdd_restrict (op5_restrict_rows); and
 *             D292's two stops, each in a forked child.
 *   plus      every ordered pair of the session's corpus states, the second times 1, -1 and i/2, summed in both orders by
 *             glimdd_plus (op5_plus_rows).
 *   contract  at n = 2 to 4, 24 pairs of edges with random labels on the corpus builds' nodes and the leaf, read at a
 *             random level, half of them cancelling, some relabelled within their target's stabiliser, summed by
 *             glimdd_plus_task with no final skip normal form and by its direct calls on cofactors down one path
 *             (op5_contract_rows, op5_contract_check). The part requires, over the groups of each arm, pairs whose label
 *             acts on a qubit above both targets, inputs relabelled to another label, pairs read below the root, and on
 *             qisq2 zero sums of two nonzero edges.
 * Step V6 adds its measure rows, which assert lem:recurse (case (iii)(d)) and cor:recurse-canon (i) through their results,
 * the projections on the outcomes (the paragraph Operations); its rows of sampling, of the walk's probability, of the chi^2
 * test, of the coin rule's boundaries and of the norm and probability after gates assert design 3.4 and M3's reads (no
 * statement of the note); D319's stops and the chi^2 thresholds:
 *   measure   every corpus state, every qubit, a coin in the middle of each likely outcome's interval: the outcome, its
 *             probability against dense, the post-state's norm, the result through the oracle (op5_measure_rows).
 *   prob      every corpus state, every basis state y: glimdd_sample_prob against |a_y|^2 / norm^2 within 1e-12
 *             (op5_sample_prob_rows).
 *   sample    every corpus state, 64 walks with seeded coins, each the bits the test's own walk on the dense reference
 *             draws (op5_sample_rows, op5_replica); at n = 4, 4096 walks of each of three states, chi^2 below the 1e-6
 *             quantile (df 15 and 7; op5_chi2_rows); walks through skipped levels counted and required.
 *   boundary  every basis state with the coins 0 and just below 1 (sample and measure), |+>^n and GHZ with 0.5, 0 and
 *             just below 1 (op5_boundary_basis_rows, op5_tie_rows): the bits and outcomes design 3.4's strict < gives.
 *   gates     every corpus state through five gates of the dispatch, M3's norm and probability of every qubit after each
 *             against dense, the gate's result through the oracle (op5_after_gate_rows).
 *   stops     D319's, each in a forked child.
 * ====================================================================================================== */

/*
 * OP5's project rows (step V3; design 3.3): e, a corpus state or the zero edge with its dense reference in B->v0
 * (B->w0 on qisq2), projected on every qubit to both bits by glimdd_project, one row at a time: the refs stacks'
 * depths kept (OP11); projects up by one on the row's worker (glimdd_project counts before its recursion); the
 * result the zero edge exactly when the dense projection is 0; the dense comparison and the canonicity oracle.
 * Over the rows the workers' sum of projects moves by their number and no collection runs.
 */
static int
op5_project_rows(const lgs_session_t *S, ops_tally_t *t, LIMDD e, ops_bufs_t *B, const char *sname)
{
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    const uint64_t gen0 = limdd_lim_generation();
    glimdd_gstats_t s0, s1;
    memset(&s0, 0, sizeof(s0));
    memset(&s1, 0, sizeof(s1));
    glimdd_gstats_read(&s0);
    uint64_t rows = 0;
    for (uint32_t a = 0; a < n; a++) {
        for (int b = 0; b < 2; b++) {
            char what[160];
            snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: P_%d on qubit %u of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, b, a, sname);
            size_t d0[3];
            ops_depths(d0);
            const uint64_t p0 = glimdd_gtls_block != NULL ? glimdd_gtls_block->stats.projects : 0;
            const LIMDD r = glimdd_project(e, a, b);
            const uint64_t p1 = glimdd_gtls_block != NULL ? glimdd_gtls_block->stats.projects : 0;
            ops_depths_same(d0, what);
            (void)limdd_refs_push(r);
            rows++;
            t->proj_rows++;
            OPS_CHECK(p1 - p0 == 1, "%s: projects counted %" PRIu64 " on the row's worker", what, p1 - p0);
            bool zero = true;
            for (uint64_t y = 0; y < N; y++) {
                const bool keep = (int)((y >> a) & 1) == b;
                B->v1[y] = keep ? B->v0[y] : lgo_c(0, 0);
                B->w1[y] = keep && exact ? B->w0[y] : EVBDD_ZERO;
                zero = zero && B->v1[y].re == 0 && B->v1[y].im == 0;
            }
            t->proj_zero += zero;
            OPS_CHECK(limdd_edge_is_zero(r) == zero, "%s: the result is %sthe zero edge, the dense projection %s0", what, limdd_edge_is_zero(r) ? "" : "not ",
                      zero ? "" : "not ");
            ops_oracle(S, r, 1, B->v1, B->w1, &t->o, what);
            limdd_refs_pop(1);
        }
    }
    glimdd_gstats_read(&s1);
    t->proj_diag_miss += s1.diag_miss - s0.diag_miss;
    char what[160];
    snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the projections of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, sname);
    OPS_CHECK(s1.projects - s0.projects == rows, "%s: the workers counted %" PRIu64 " projections for %" PRIu64 " rows", what, s1.projects - s0.projects, rows);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the rows", what);
    return 0;
}

/*
 * OP5's restrict rows (step V4; design 3.3): e, a corpus state or the zero edge with its dense reference in B->v0 (B->w0 on
 * qisq2), restricted on every qubit a to both bits b by glimdd_restrict, |+>_a (x) <b|_a e, one row at a time: the refs
 * stacks' depths kept (OP11); restricts up by one on the row's worker (glimdd_restrict counts before its recursion); the
 * result the zero edge exactly when the half b is 0; the dense comparison (the half b of e on both values of a) and the
 * canonicity oracle. Over the rows the workers' sum of restricts moves by their number and no collection runs.
 */
static int
op5_restrict_rows(const lgs_session_t *S, ops_tally_t *t, LIMDD e, ops_bufs_t *B, const char *sname)
{
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    const uint64_t gen0 = limdd_lim_generation();
    glimdd_gstats_t s0, s1;
    memset(&s0, 0, sizeof(s0));
    memset(&s1, 0, sizeof(s1));
    glimdd_gstats_read(&s0);
    uint64_t rows = 0;
    for (uint32_t a = 0; a < n; a++) {
        for (int b = 0; b < 2; b++) {
            char what[160];
            snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the restriction to %d of qubit %u of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, b, a,
                     sname);
            size_t d0[3];
            ops_depths(d0);
            const uint64_t c0 = glimdd_gtls_block != NULL ? glimdd_gtls_block->stats.restricts : 0;
            const LIMDD r = glimdd_restrict(e, a, b);
            const uint64_t c1 = glimdd_gtls_block != NULL ? glimdd_gtls_block->stats.restricts : 0;
            ops_depths_same(d0, what);
            (void)limdd_refs_push(r);
            rows++;
            t->restr_rows++;
            OPS_CHECK(c1 - c0 == 1, "%s: restricts counted %" PRIu64 " on the row's worker", what, c1 - c0);
            bool zero = true;
            const uint64_t bit = UINT64_C(1) << a;
            for (uint64_t y = 0; y < N; y++) {
                const uint64_t src = b ? (y | bit) : (y & ~bit);
                B->v1[y] = B->v0[src];
                B->w1[y] = exact ? B->w0[src] : EVBDD_ZERO;
                zero = zero && B->v1[y].re == 0 && B->v1[y].im == 0;
            }
            t->restr_zero += zero;
            OPS_CHECK(limdd_edge_is_zero(r) == zero, "%s: the result is %sthe zero edge, the dense restriction %s0", what, limdd_edge_is_zero(r) ? "" : "not ",
                      zero ? "" : "not ");
            ops_oracle(S, r, 1, B->v1, B->w1, &t->o, what);
            limdd_refs_pop(1);
        }
    }
    glimdd_gstats_read(&s1);
    t->restr_gate_miss += s1.gate_miss - s0.gate_miss;
    char what[160];
    snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the restrictions of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, sname);
    OPS_CHECK(s1.restricts - s0.restricts == rows, "%s: the workers counted %" PRIu64 " restrictions for %" PRIu64 " rows", what, s1.restricts - s0.restricts,
              rows);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the rows", what);
    return 0;
}

/*
 * OP5's plus rows (step V4; design 3.1, 6.1): for every ordered pair (s, s') of the session's corpus states and lambda in
 * {1, -1, i/2}, glimdd_plus(e_s, lambda e_s') and glimdd_plus(lambda e_s', e_s), the refs stacks' depths kept by each
 * (OP11): the two are the same edge on qisq2 (PL2 orders the pair, so the second meets the first's entry) and have the
 * same per-level counts on floats; the result is the zero edge exactly when the dense sum is 0 (s = s', lambda = -1) on
 * qisq2, while on floats, where a cancellation may leave a value that the weight table does not merge with 0 (design 4.5),
 * the dense zeros that gave the zero edge are counted after "float info:"; then the dense comparison of v_s + lambda v_s'
 * and the canonicity oracle (design 4.5's g = 2: the scale and the sum). plus_miss over the rows, summed over the workers,
 * after "counts info:". The states' edges are all held on the refs, their dense vectors beside them; no collection runs.
 * recursion-fix (D311): for a pair of two nonzero distinct edges the second order's top-level task, which runs on the calling
 * worker, meets the first order's entry unless a put in between overwrote it (the cache is lossy); the pairs whose second
 * order missed there are counted, and op5_line allows at most one in ten of them per (group, arm).
 */
typedef struct {
    lgo_cx v[LGO5_STATES][OPS_DIM];
    EVBDD_WGT w[LGO5_STATES][OPS_DIM];
} op5_states_t;

static int
op5_plus_rows(const lgs_session_t *S, ops_tally_t *t, ops_bufs_t *B)
{
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    op5_states_t *V = (op5_states_t *)calloc(1, sizeof(op5_states_t));
    test_assert(V != NULL);
    LIMDD es[LGO5_STATES];
    bool have[LGO5_STATES];
    for (int st = 0; st < LGO5_STATES; st++) {
        es[st] = limdd_zero_edge();
        limdd_refs_pushptr(&es[st]);
    }
    for (int st = 0; st < LGO5_STATES; st++) {
        have[st] = ops_state(S, (lgo5_state_t)st, B, &es[st]);
        if (!have[st]) continue;
        memcpy(V->v[st], B->v0, (size_t)N * sizeof(lgo_cx));
        memcpy(V->w[st], B->w0, (size_t)N * sizeof(EVBDD_WGT));
    }
    const uint64_t gen0 = limdd_lim_generation();
    glimdd_gstats_t s0, s1;
    memset(&s0, 0, sizeof(s0));
    memset(&s1, 0, sizeof(s1));
    glimdd_gstats_read(&s0);
    static const int lams[] = { OPS_LAM_ONE, OPS_LAM_MINUS_ONE, OPS_LAM_HALF_I };
    for (int i = 0; i < LGO5_STATES; i++) {
        for (int j = 0; j < LGO5_STATES; j++) {
            if (!have[i] || !have[j]) continue;
            for (size_t l = 0; l < sizeof(lams) / sizeof(lams[0]); l++) {
                EVBDD_WGT lw = EVBDD_ZERO;
                lgo_cx lc = lgo_c(0, 0);
                const char *lname = "";
                test_assert(ops_scalar(S, lams[l], &lw, &lc, &lname));
                char what[192];
                snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: %s plus %s times %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n,
                         lgo5_state_name((lgo5_state_t)i), lname, lgo5_state_name((lgo5_state_t)j));
                const LIMDD sb = limdd_refs_push(glimdd_scale(es[j], lw));
                /* Each result is pushed right after the depths are read; no Lace call comes between. */
                size_t d0[3];
                ops_depths(d0);
                const LIMDD r = glimdd_plus(es[i], sb);
                ops_depths_same(d0, what);
                (void)limdd_refs_push(r);
                ops_depths(d0);
                /* recursion-fix (D311): the second order's top-level task runs here and, by PL2, meets the first's entry */
                const glimdd_gblock_t *gb = glimdd_gtls_block;
                const uint64_t pm0 = gb != NULL ? gb->stats.plus_miss : 0;
                const LIMDD r2 = glimdd_plus(sb, es[i]);
                gb = glimdd_gtls_block;
                const uint64_t pm1 = gb != NULL ? gb->stats.plus_miss : 0;
                ops_depths_same(d0, what);
                (void)limdd_refs_push(r2);
                t->plus_rows++;
                if (!limdd_edge_is_zero(es[i]) && !limdd_edge_is_zero(sb) && es[i] != sb) {
                    t->plus_pairs2++;
                    t->plus_unshared += pm1 != pm0;
                }
                bool zero = true;
                for (uint64_t y = 0; y < N; y++) {
                    B->v1[y] = lgo_cadd(V->v[i][y], lgo_cmul(lc, V->v[j][y]));
                    EVBDD_WGT s = EVBDD_ZERO;
                    if (exact) {
                        const EVBDD_WGT a = V->w[i][y], b = V->w[j][y] == EVBDD_ZERO ? EVBDD_ZERO : wgt_mul(V->w[j][y], lw);
                        s = a == EVBDD_ZERO ? b : b == EVBDD_ZERO ? a : wgt_add(a, b);
                        zero = zero && s == EVBDD_ZERO;
                    } else {
                        zero = zero && B->v1[y].re == 0 && B->v1[y].im == 0;
                    }
                    B->w1[y] = s;
                }
                t->plus_zero += zero;
                if (exact) {
                    OPS_CHECK(limdd_edge_is_zero(r) == zero, "%s: the result is %sthe zero edge, the dense sum %s0", what, limdd_edge_is_zero(r) ? "" : "not ",
                              zero ? "" : "not ");
                    OPS_CHECK(r2 == r, "%s: the sum in the other order is another edge", what);
                } else {
                    if (zero) t->plus_fzero_edge += limdd_edge_is_zero(r);
                    size_t st1[OPS_MAX_N], qu1[OPS_MAX_N], st2[OPS_MAX_N], qu2[OPS_MAX_N];
                    ops_counts(r, n, st1, qu1);
                    ops_counts(r2, n, st2, qu2);
                    OPS_CHECK(ops_counts_eq(st1, qu1, st2, qu2), "%s: the sum in the other order has other per-level counts", what);
                }
                ops_oracle(S, r, 2, B->v1, B->w1, &t->o, what);
                limdd_refs_pop(3);
            }
        }
    }
    glimdd_gstats_read(&s1);
    t->plus_miss += s1.plus_miss - s0.plus_miss;
    char what[128];
    snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the plus rows", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the rows", what);
    limdd_refs_popptr(LGO5_STATES);
    free(V);
    return 0;
}

/*
 * OP5's plus contract rows (step V4; design 3.1's sum contract, amend-fix 13.7, as the model's OPS contract rows), in the
 * sessions at n = 2 to 4. The targets are the leaf and every node of the corpus states' builds. 24 pairs of edges (L_a, t_a),
 * (L_b, t_b) read at a random level ell not below either target, the labels random LIMs on the qubits ell .. n - 1
 * (op5_random_label_at), so that they often act on levels above both targets; every second pair a cancelling one, (L, t)
 * and -(L s, t), and in the others the second edge relabelled with probability 1/2; (L s, t) is (U^-1 B, t) with B the label
 * of glimdd_edge_canonical(ell, (U L, t)), U a LIM drawn at random, since skip normal form at ell returns U L s for some s in the
 * stabiliser of t lifted to ell (def:snf): the same state, often another label. Each pair is summed by RUN(glimdd_plus_task,
 * a, b, ell), with no skip normal form, and by direct calls of glimdd_plus_task on the pair's cofactors (glimdd_cofactors)
 * following one path, drawn at random, to the leaf's level; each result is checked against the contract (op5_contract_check). The
 * top-level sum in skip normal form at ell is the edge glimdd_from_amps_task builds of the dense sum at ell on qisq2, which
 * adds no node; on floats the build of its own amplitudes adds no node. Order-free: within one session, no collection.
 * recursion-fix (D310): the pool is sorted by level before the draws, so that what is drawn, but for which node of a level,
 * follows the canonical per-level counts; what follows the drawn nodes' states is printed after "counts info:" (op5_line).
 */
typedef struct {
    EVBDD_WGT a[OPS_DIM], b[OPS_DIM], r[OPS_DIM], t[OPS_DIM], s[OPS_DIM];
} op5_ct_bufs_t;

/* A random label of the session acting on the qubits ell .. n - 1 only (n <= 4): digits on random sets of 1 to k + 1 of
 * them, an X-part on them with X, and a random nonzero scalar (powers of w_8, now and then doubled, on qisq2); now and
 * then neither digits nor X-part, or the scalar 1. */
static LIMDD_LIM
op5_random_label_at(const lgs_session_t *S, lgo5_rng_t *rng, uint32_t ell)
{
    const uint32_t m = S->n - ell, shape = lgo5_below(rng, 8);
    uint64_t key[16];
    glimdd_dig_t dig[16];
    uint32_t nd = 0;
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    if (shape != 0 && S->q > 1) {
        for (uint32_t s = 1; s < (UINT32_C(1) << m); s++) {
            if ((uint32_t)__builtin_popcount(s) > S->k + 1 || lgo5_below(rng, 2) == 0) continue;
            glimdd_set_t st;
            memset(&st, 0, sizeof(st));
            for (uint32_t i = 0; i < m; i++)
                if ((s >> i) & 1) st.a[st.r++] = (uint8_t)(ell + i);
            test_assert(nd < 16);
            key[nd] = glimdd_set_skey(&st);
            dig[nd] = (glimdd_dig_t)(1 + lgo5_below(rng, S->q - 1));
            nd++;
        }
    }
    if (shape != 0 && S->x) x.w[0] = (uint64_t)lgo5_below(rng, UINT32_C(1) << m) << ell;
    EVBDD_WGT w = EVBDD_ONE;
    if (shape != 1) {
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

/*
 * The sum contract of design 3.1 for r = a + b, the three read at lev (the note's cor:recurse-canon (i) and (ii) need it of
 * every sum): r is the zero edge exactly when the dense sum is 0 (on floats, where a cancellation may leave a value that the
 * table does not merge with 0, design 4.5, the dense zeros and those that gave the zero edge are counted); otherwise its label
 * has a nonzero weight and reads back (glimdd_lim_decode) as a LIM on the qubits lev .. n - 1, and its target is the leaf or
 * a node that RUN(glimdd_from_amps_task) of the amplitudes of (I, t) at t's level gives back (by handle on qisq2; counted on
 * floats) without adding a node; and r's amplitudes are the dense sum's (exactly on qisq2, by design 4.5's rule on floats).
 */
static void
op5_contract_check(const lgs_session_t *S, ops_tally_t *t, op5_ct_bufs_t *C, LIMDD a, LIMDD b, LIMDD r, uint32_t lev, const char *what)
{
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n, low = (UINT64_C(1) << lev) - 1;
    const bool exact = S->backend == QISQ2_MAP;
    ops_amps_at(a, lev, n, C->a);
    ops_amps_at(b, lev, n, C->b);
    ops_amps_at(r, lev, n, C->r);
    bool zero = true;
    uint64_t wrong = 0;
    double vinf = 0, worst = 0;
    for (uint64_t y = 0; y < N; y++) {
        if ((y & low) != 0) continue;
        if (exact) {
            const EVBDD_WGT s = C->a[y] == EVBDD_ZERO ? C->b[y] : C->b[y] == EVBDD_ZERO ? C->a[y] : wgt_add(C->a[y], C->b[y]);
            zero = zero && s == EVBDD_ZERO;
            wrong += C->r[y] != s;
            continue;
        }
        /* On floats a dense 0 is a sum within 1e-12 of its operands' moduli (or of 1). */
        const complex_t ca = weight_as_complex(C->a[y]), cb = weight_as_complex(C->b[y]);
        const double ma = hypot((double)ca.r, (double)ca.i), mb = hypot((double)cb.r, (double)cb.i);
        const lgo_cx s = lgo_cadd(lgo_c((double)ca.r, (double)ca.i), lgo_c((double)cb.r, (double)cb.i));
        zero = zero && lgo_cabs(s) <= 1e-12 * fmax(1.0, fmax(ma, mb));
        vinf = fmax(vinf, lgo_cabs(s));
    }
    if (!exact) {
        /* Design 4.5's rule with g = 1: |r - (a + b)| <= 1e-9 (g + 1) n max(1, |a + b|_inf). */
        const double bound = 1e-9 * 2.0 * (double)n * fmax(1.0, vinf);
        for (uint64_t y = 0; y < N; y++) {
            if ((y & low) != 0) continue;
            const complex_t ca = weight_as_complex(C->a[y]), cb = weight_as_complex(C->b[y]), cr = weight_as_complex(C->r[y]);
            const lgo_cx s = lgo_cadd(lgo_c((double)ca.r, (double)ca.i), lgo_c((double)cb.r, (double)cb.i));
            worst = fmax(worst, lgo_cabs(lgo_csub(lgo_c((double)cr.r, (double)cr.i), s)) / bound);
        }
    }
    const bool rz = limdd_edge_is_zero(r);
    if (exact) {
        OPS_CHECK(rz == zero, "%s: the sum is %sthe zero edge, the dense sum %s0", what, rz ? "" : "not ", zero ? "" : "not ");
        OPS_CHECK(wrong == 0, "%s: %" PRIu64 " amplitudes are not the dense sum's", what, wrong);
    } else {
        OPS_CHECK(zero || !rz, "%s: the zero edge for a dense sum that is not 0", what);
        OPS_CHECK(worst <= 1.0, "%s: an amplitude lies %.3g times design 4.5's bound from the dense sum", what, worst);
        if (zero) {
            t->ct_fzero++;
            t->ct_fzero_edge += rz;
        }
    }
    if (zero && rz && !limdd_edge_is_zero(a) && !limdd_edge_is_zero(b)) t->ct_zero2++;
    /*
     * recursion-fix (D310 (b)): the same checks on every call, so that their number follows the draws only; a check that does
     * not apply (to the zero edge's label, or to the leaf as a target) is counted as passed.
     */
    bool live = true, on_q = true, reduced = true, same_target = true;
    size_t added = 0;
    const LIMDD_TARG tr = limdd_target(r);
    if (!rz) {
        const LIMDD_LIM L = limdd_label(r);
        live = L != LIMDD_LIM_ZERO && glimdd_lim_weight(L) != EVBDD_ZERO;
        ops_lim_t rd;
        if (live && ops_lim_read(L, &rd) == 0) {
            on_q = (rd.x & low) == 0;
            for (uint32_t i = 0; i < rd.nd; i++) on_q = on_q && (rd.set[i] & low) == 0 && rd.set[i] != 0;
        }
        if (tr != LIMDD_TERMINAL) {
            const uint32_t tl = limdd_level(tr);
            ops_amps_at(limdd_bundle(LIMDD_LIM_IDENTITY, tr), tl, n, C->t);
            const size_t nodes0 = limdd_node_table_count();
            const LIMDD f = RUN(glimdd_from_amps_task, tl, UINT64_C(0), ops_amp_wgt, C->t);
            added = limdd_node_table_count() - nodes0;
            reduced = added == 0;
            t->ct_targets++;
            if (exact) same_target = limdd_target(f) == tr;
            else t->ct_ftarget_same += limdd_target(f) == tr;
        }
    }
    OPS_CHECK(live, "%s: a zero label on a live target", what);
    OPS_CHECK(on_q, "%s: the label does not read back as a LIM on the qubits %u .. %u", what, lev, n - 1);
    OPS_CHECK(reduced, "%s: rebuilding its target from that target's own amplitudes made %zu new nodes: the target is not fully reduced", what, added);
    if (exact) OPS_CHECK(same_target, "%s: rebuilding its target from that target's own amplitudes gave another target", what);
}

/* Every node a build reaches, into pool (no repeats), from target tr down. */
static int
op5_collect_targets(LIMDD_TARG tr, LIMDD_TARG *pool, uint32_t *np, uint32_t cap)
{
    if (tr == LIMDD_TERMINAL) return 0;
    for (uint32_t i = 0; i < *np; i++)
        if (pool[i] == tr) return 0;
    test_assert(*np < cap);
    pool[(*np)++] = tr;
    if (op5_collect_targets(limdd_target(limdd_node_low(tr)), pool, np, cap)) return 1;
    return op5_collect_targets(limdd_target(limdd_node_high(tr)), pool, np, cap);
}

#define OP5_CT_PAIRS 24
#define OP5_CT_POOL 256

/* Targets by level, the leaf (level n) last (D310 (a)). */
static int
op5_level_cmp(const void *a, const void *b)
{
    const uint32_t la = limdd_level(*(const LIMDD_TARG *)a), lb = limdd_level(*(const LIMDD_TARG *)b);
    return la < lb ? -1 : la > lb ? 1 : 0;
}

static int
op5_contract_rows(const lgs_session_t *S, ops_tally_t *t, ops_bufs_t *B)
{
    const uint32_t n = S->n;
    if (n < 2 || n > 4) return 0;
    const bool exact = S->backend == QISQ2_MAP;
    op5_ct_bufs_t *C = (op5_ct_bufs_t *)calloc(1, sizeof(op5_ct_bufs_t));
    test_assert(C != NULL);
    LIMDD es[LGO5_STATES], a = limdd_zero_edge(), b = limdd_zero_edge(), xa = limdd_zero_edge(), xb = limdd_zero_edge();
    for (int st = 0; st < LGO5_STATES; st++) {
        es[st] = limdd_zero_edge();
        limdd_refs_pushptr(&es[st]);
    }
    limdd_refs_pushptr(&a);
    limdd_refs_pushptr(&b);
    limdd_refs_pushptr(&xa);
    limdd_refs_pushptr(&xb);
    LIMDD_TARG pool[OP5_CT_POOL];
    uint32_t np = 1;
    pool[0] = LIMDD_TERMINAL;
    for (int st = 0; st < LGO5_STATES; st++)
        if (ops_state(S, (lgo5_state_t)st, B, &es[st]) && !limdd_edge_is_zero(es[st]) && op5_collect_targets(limdd_target(es[st]), pool, &np, OP5_CT_POOL))
            return 1;
    /*
     * recursion-fix (D310 (a)): the pool by level. The walk above meets a node's edges in the order R2's per-session label order
     * gives them with X (rem:order), so the pool's order is no property of the states; its per-level counts are (prop:counts),
     * so after this sort the level of every draw, and with it every later draw, is the same in every run.
     */
    qsort(pool, np, sizeof(pool[0]), op5_level_cmp);
    const uint64_t gen0 = limdd_lim_generation();
    lgo5_rng_t rng = lgo5_rng(S->seed ^ UINT64_C(0x636f6e7472616374));
    for (uint32_t p = 0; p < OP5_CT_PAIRS; p++) {
        const bool cancel = (p & 1) == 0;
        const LIMDD_TARG ta = pool[lgo5_below(&rng, np)], tb = cancel ? ta : pool[lgo5_below(&rng, np)];
        const uint32_t la = limdd_level(ta), lb = limdd_level(tb), lmin = la < lb ? la : lb;
        const uint32_t ell = lgo5_below(&rng, (lmin < n ? lmin : n - 1) + 1);
        const LIMDD_LIM La = op5_random_label_at(S, &rng, ell);
        LIMDD_LIM Lb = cancel ? La : op5_random_label_at(S, &rng, ell);
        a = limdd_bundle(La, ta);
        b = limdd_bundle(Lb, tb);
        const bool relabel = cancel || lgo5_below(&rng, 2) != 0;
        if (relabel) {
            const LIMDD_LIM U = op5_random_label_at(S, &rng, ell);
            const LIMDD sn = glimdd_edge_canonical(ell, limdd_bundle(glimdd_lim_mul(U, Lb), tb));
            const LIMDD_LIM Ls = glimdd_lim_ldiv(U, limdd_label(sn));
            t->ct_relabel++;
            t->ct_relabel_other += !ops_lim_same(exact, Ls, Lb);
            Lb = Ls;
            b = limdd_bundle(Lb, tb);
        }
        if (cancel) {
            b = glimdd_scale(b, EVBDD_MIN_ONE);
            t->ct_cancel++;
        }
        t->ct_pairs++;
        t->ct_below += ell > 0;
        uint32_t topa = 255, topb = 255, nnz = 0;
        bool hx = false, hl = false;
        glimdd_lim_summary(La, &topa, &hx, &hl, &nnz);
        glimdd_lim_summary(Lb, &topb, &hx, &hl, &nnz);
        t->ct_above += topa < lmin || topb < lmin;
        char what[192];
        snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: contract pair %u (%s, read at %u, targets at %u and %u)", S->k, S->q, S->x ? ",X" : "",
                 ops_arm_of(S), n, p, cancel ? "cancelling" : relabel ? "relabelled" : "independent", ell, la, lb);
        size_t d0[3];
        ops_depths(d0);
        const LIMDD r = limdd_refs_push(RUN(glimdd_plus_task, a, b, ell));
        op5_contract_check(S, t, C, a, b, r, ell, what);
        /* The top-level sum in skip normal form at ell. */
        const LIMDD rs = limdd_refs_push(glimdd_edge_canonical(ell, r));
        const uint64_t N = UINT64_C(1) << n, low = (UINT64_C(1) << ell) - 1;
        if (exact) {
            ops_amps_at(a, ell, n, C->a);
            ops_amps_at(b, ell, n, C->b);
            for (uint64_t y = 0; y < N; y++)
                C->s[y] = (y & low) != 0 ? EVBDD_ZERO : C->a[y] == EVBDD_ZERO ? C->b[y] : C->b[y] == EVBDD_ZERO ? C->a[y] : wgt_add(C->a[y], C->b[y]);
        } else {
            ops_amps_at(rs, ell, n, C->s);
        }
        const size_t nodes0 = limdd_node_table_count();
        const LIMDD f = RUN(glimdd_from_amps_task, ell, UINT64_C(0), ops_amp_wgt, C->s);
        const size_t added = limdd_node_table_count() - nodes0;
        OPS_CHECK(added == 0, "%s: rebuilding the %s at %u made %zu new nodes", what, exact ? "dense sum" : "sum's own amplitudes", ell, added);
        if (exact) OPS_CHECK(f == rs, "%s: the sum in skip normal form at %u is not the edge glimdd_from_amps_task builds of the dense sum", what, ell);
        limdd_refs_pop(2);
        /* The direct calls on the pair's cofactors, following one path, drawn at random, to the leaf's level. */
        xa = a;
        xb = b;
        for (uint32_t v = ell; v < n; v++) {
            LIMDD a0 = limdd_zero_edge(), a1 = limdd_zero_edge(), b0 = limdd_zero_edge(), b1 = limdd_zero_edge();
            glimdd_cofactors(xa, v, &a0, &a1);
            glimdd_cofactors(xb, v, &b0, &b1);
            const bool hi = lgo5_below(&rng, 2) != 0;
            xa = hi ? a1 : a0;
            xb = hi ? b1 : b0;
            char wc[224];
            snprintf(wc, sizeof(wc), "%s, its direct call at %u", what, v + 1);
            const LIMDD rr = limdd_refs_push(RUN(glimdd_plus_task, xa, xb, v + 1));
            t->ct_calls++;
            op5_contract_check(S, t, C, xa, xb, rr, v + 1, wc);
            limdd_refs_pop(1);
        }
        ops_depths_same(d0, what);
    }
    OPS_CHECK(limdd_lim_generation() == gen0, "op5 (%u,%u%s) %s n=%u: a collection ran inside the contract rows", S->k, S->q, S->x ? ",X" : "",
              ops_arm_of(S), n);
    limdd_refs_popptr(LGO5_STATES + 4);
    free(C);
    return 0;
}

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

/* ======================================================================================================
 * OP5's rows of step V6 (design 3.4, 6.1): measurement, sampling and the walk's probability, D319, D321.
 * ====================================================================================================== */

/* The coin just below 1: the largest double under 1. */
#define OP5_COIN_TOP 0x1.fffffffffffffp-1

/* The squared moduli P[y] = |v_y|^2 of a dense vector of 2^n doubles, and their sum. */
static double
op5_dense_probs(const lgo_cx *v, uint32_t n, double *P)
{
    double sum = 0;
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        P[y] = v[y].re * v[y].re + v[y].im * v[y].im;
        sum += P[y];
    }
    return sum;
}

/* What the calling worker's own block counted of projects and samples, 0 before a block exists. */
static void
op5_own_ps(uint64_t *projects, uint64_t *samples)
{
    const glimdd_gblock_t *gb = glimdd_gtls_block;
    *projects = gb != NULL ? gb->stats.projects : 0;
    *samples = gb != NULL ? gb->stats.samples : 0;
}

/* The workers' sums of projects and samples since s0 (a TOGETHER read, between operations) against what the rows expect. */
static void
op5_ps_sums(const glimdd_gstats_t *s0, uint64_t projects, uint64_t samples, uint64_t gen0, const char *what)
{
    glimdd_gstats_t s1;
    memset(&s1, 0, sizeof(s1));
    glimdd_gstats_read(&s1);
    OPS_CHECK(s1.projects - s0->projects == projects && s1.samples - s0->samples == samples,
              "%s: the workers counted %" PRIu64 " projections and %" PRIu64 " samples, the rows %" PRIu64 " and %" PRIu64, what,
              s1.projects - s0->projects, s1.samples - s0->samples, projects, samples);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the rows", what);
}

/*
 * The test's own reading of design 3.4's rule on a dense vector's squared moduli P: at level j the masses m0 and m1 of
 * the basis states that agree with the bits so far and read 0 and 1 on qubit j, and the bit 0 iff coins[j] (m0 + m1) <
 * m0. Compared with the library's bits lib level by level: 0 if they agree, else the first level that differs plus 1.
 * A decision whose coin lies within 1e-9 (m0 + m1) of m0 is one the library's rounding may take either way (its norms
 * are not the dense masses bit for bit): it is counted in *ties and the library's bit is followed there. A prefix of
 * mass 0 differs at once (the library walked into a half of norm 0).
 */
static uint32_t
op5_replica(const double *P, uint32_t n, const double *coins, const bool *lib, uint64_t *ties)
{
    uint64_t pre = 0;
    for (uint32_t j = 0; j < n; j++) {
        const uint64_t mask = (UINT64_C(1) << j) - 1;
        double m0 = 0, m1 = 0;
        for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
            if ((y & mask) != pre) continue;
            if ((y >> j) & 1) m1 += P[y];
            else m0 += P[y];
        }
        if (!(m0 + m1 > 0)) return j + 1;
        const double x = coins[j] * (m0 + m1);
        bool b = lib[j];
        if (fabs(x - m0) <= 1e-9 * (m0 + m1)) (*ties)++;
        else b = !(x < m0);
        if (b != lib[j]) return j + 1;
        pre |= (uint64_t)b << j;
    }
    return 0;
}

/* Whether the library's walk along bits meets a level that its edge there skips (lem:split's skipped case). */
static bool
op5_walk_skips(LIMDD e, uint32_t n, const bool *bits)
{
    LIMDD cur = e;
    for (uint32_t j = 0; j < n; j++) {
        if (limdd_edge_is_zero(cur)) return false;
        if (limdd_level(limdd_target(cur)) > j) return true;
        LIMDD lo = limdd_zero_edge(), hi = limdd_zero_edge();
        glimdd_cofactors(cur, j, &lo, &hi);
        cur = bits[j] ? hi : lo;
    }
    return false;
}

/*
 * OP5's measure rows (step V6; design 3.4, 6.1): e, a corpus state with its dense reference in B->v0 (B->w0 on qisq2), is
 * measured on every qubit a by glimdd_measure with, for each outcome of dense probability above 1e-6, the coin in the middle
 * of that outcome's interval of the dense p1 ([0, 1 - p1) for 0, [1 - p1, 1) for 1): the outcome the coin names; its
 * probability against the dense one (1e-12 on qisq2, design 4.5's tau with g = 0 on floats); on the row's worker projects up by
 * one and samples by none, and the refs stacks' depths kept; the result, the projection on the outcome and not normalised
 * (open question 10), not the zero edge, through the dense comparison and the canonicity oracle (g = 1), and its squared norm
 * against the dense projection's and against prob times e's. The rows on a qubit that e's root edge skips are counted.
 * Returns the number of measurements made.
 */
static uint64_t
op5_measure_rows(const lgs_session_t *S, ops_tally_t *t, LIMDD e, ops_bufs_t *B, const char *sname)
{
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    double P[OPS_DIM];
    memset(P, 0, sizeof(P));
    const double mass = op5_dense_probs(B->v0, n, P);
    if (!(mass > 0)) return 0;
    const double tol = exact ? 1e-12 : 1e-9 * (double)n;
    const double norm_e = glimdd_norm_squared(e);
    uint64_t made = 0;
    for (uint32_t a = 0; a < n; a++) {
        double m1 = 0;
        for (uint64_t y = 0; y < N; y++)
            if ((y >> a) & 1) m1 += P[y];
        const double p1 = m1 / mass;
        for (int o = 0; o < 2; o++) {
            const double po = o ? p1 : 1.0 - p1;
            if (!(po > 1e-6)) continue;
            const double coin = o ? (1.0 - p1) + p1 / 2.0 : (1.0 - p1) / 2.0;
            char what[192];
            snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the measurement of qubit %u of %s with the coin %.6f", S->k, S->q, S->x ? ",X" : "",
                     ops_arm_of(S), n, a, sname, coin);
            size_t d0[3];
            ops_depths(d0);
            uint64_t pj0 = 0, sm0 = 0, pj1 = 0, sm1 = 0;
            op5_own_ps(&pj0, &sm0);
            int outcome = -1;
            double prob = -1;
            const LIMDD r = glimdd_measure(e, a, coin, &outcome, &prob);
            op5_own_ps(&pj1, &sm1);
            ops_depths_same(d0, what);
            (void)limdd_refs_push(r);
            made++;
            t->meas_rows++;
            t->meas_skip += limdd_level(limdd_target(e)) > a;
            OPS_CHECK(outcome == o, "%s: outcome %d, where the coin names %d", what, outcome, o);
            OPS_CHECK(fabs(prob - po) <= tol, "%s: the probability %.17g, the dense one %.17g", what, prob, po);
            OPS_CHECK(pj1 - pj0 == 1 && sm1 == sm0, "%s: on the row's worker projects counted %" PRIu64 " and samples %" PRIu64, what, pj1 - pj0, sm1 - sm0);
            double pm = 0;
            for (uint64_t y = 0; y < N; y++) {
                const bool keep = (int)((y >> a) & 1) == o;
                B->v1[y] = keep ? B->v0[y] : lgo_c(0, 0);
                B->w1[y] = keep && exact ? B->w0[y] : EVBDD_ZERO;
                if (keep) pm += P[y];
            }
            OPS_CHECK(!limdd_edge_is_zero(r), "%s: the zero edge for an outcome of probability %.3g", what, po);
            const double nr = glimdd_norm_squared(r);
            OPS_CHECK(fabs(nr - pm) <= tol * fmax(1.0, pm), "%s: the post-state's squared norm %.17g, the dense projection's %.17g", what, nr, pm);
            OPS_CHECK(fabs(nr - prob * norm_e) <= tol * fmax(1.0, nr), "%s: the post-state's squared norm %.17g is not prob times the state's, %.17g", what, nr,
                      prob * norm_e);
            ops_oracle(S, r, 1, B->v1, B->w1, &t->o, what);
            limdd_refs_pop(1);
        }
    }
    return made;
}

/*
 * OP5's probability rows (step V6; design 3.4, 6.1): glimdd_sample_prob(e, y) for every basis state y against |a_y|^2 / the sum
 * of |a|^2, a the amplitudes of e itself (limdd_eval), within 1e-12 on every arm; on qisq2 those amplitudes are the exact
 * dense reference B->w0 (asserted), so there the comparison is with the dense vector. samples counted by none on the row's
 * worker. The rows whose walk meets a level its edge skips are counted.
 */
static int
op5_sample_prob_rows(const lgs_session_t *S, ops_tally_t *t, LIMDD e, ops_bufs_t *B, const char *sname)
{
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    char what[192];
    snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the sample probabilities of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, sname);
    EVBDD_WGT amp[OPS_DIM];
    memset(amp, 0, sizeof(amp));
    ops_amps(e, n, amp);
    double P[OPS_DIM];
    memset(P, 0, sizeof(P));
    double sum = 0;
    uint64_t other = 0;
    for (uint64_t y = 0; y < N; y++) {
        const complex_t c = weight_as_complex(amp[y]);
        P[y] = (double)c.r * (double)c.r + (double)c.i * (double)c.i;
        sum += P[y];
        if (exact) other += amp[y] != B->w0[y];
    }
    if (exact) OPS_CHECK(other == 0, "%s: %" PRIu64 " amplitudes are not the dense reference's", what, other);
    if (!(sum > 0)) return 0;
    uint64_t pj0 = 0, sm0 = 0, pj1 = 0, sm1 = 0;
    op5_own_ps(&pj0, &sm0);
    for (uint64_t y = 0; y < N; y++) {
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        for (uint32_t j = 0; j < n; j++) bits[j] = (y >> j) & 1;
        const double p = glimdd_sample_prob(e, bits);
        t->sp_rows++;
        t->sp_skip += op5_walk_skips(e, n, bits);
        OPS_CHECK(fabs(p - P[y] / sum) <= 1e-12, "%s: at the basis state %#" PRIx64 " the walk's probability %.17g, |amplitude|^2 / norm^2 %.17g", what, y, p,
                  P[y] / sum);
    }
    op5_own_ps(&pj1, &sm1);
    OPS_CHECK(pj1 == pj0 && sm1 == sm0, "%s: glimdd_sample_prob counted %" PRIu64 " projections and %" PRIu64 " samples on the row's worker", what, pj1 - pj0,
              sm1 - sm0);
    return 0;
}

/*
 * OP5's sample rows (step V6; design 3.4, 6.1): ns walks of glimdd_sample on e with the coins drawn by rng (splitmix64), each
 * against the test's reading of the walk on the dense reference's squared moduli P (op5_replica): the same bits but where a
 * coin lies within 1e-9 of its boundary (counted); samples up by one on the row's worker per call; the walks that meet a
 * skipped level counted, into *skips too. With counts not NULL the outcomes are tallied there (the chi^2 rows).
 */
static void
op5_sample_rows(const lgs_session_t *S, ops_tally_t *t, LIMDD e, const double *P, lgo5_rng_t *rng, uint32_t ns, uint32_t *counts, uint64_t *skips,
                const char *what)
{
    const uint32_t n = S->n;
    uint64_t pj0 = 0, sm0 = 0, pj1 = 0, sm1 = 0, wrong = 0;
    op5_own_ps(&pj0, &sm0);
    for (uint32_t s = 0; s < ns; s++) {
        double coins[64 * LIMDD_PAULI_WORDS];
        memset(coins, 0, sizeof(coins));
        for (uint32_t j = 0; j < n; j++) coins[j] = lgo5_uniform(rng);
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        glimdd_sample(e, coins, bits);
        t->smp_rows++;
        const uint32_t at = op5_replica(P, n, coins, bits, &t->smp_ties);
        if (at != 0 && wrong++ == 0) OPS_CHECK(false, "%s: sample %u differs at qubit %u from the bit design 3.4's rule draws on the dense reference", what, s, at - 1);
        const bool sk = op5_walk_skips(e, n, bits);
        t->smp_skip += sk;
        *skips += sk;
        if (counts != NULL) {
            uint64_t y = 0;
            for (uint32_t j = 0; j < n; j++) y |= (uint64_t)bits[j] << j;
            counts[y]++;
        }
    }
    op5_own_ps(&pj1, &sm1);
    OPS_CHECK(wrong == 0, "%s: %" PRIu64 " of %u samples differ from the walk on the dense reference", what, wrong, ns);
    OPS_CHECK(sm1 - sm0 == ns && pj1 == pj0, "%s: on the row's worker samples counted %" PRIu64 " for %u calls, projects %" PRIu64, what, sm1 - sm0, ns, pj1 - pj0);
}

/* The rows of the coin rule's boundaries on the session's |+>^n and GHZ, from op5_v6_state_rows. */
static uint64_t op5_tie_rows(const lgs_session_t *S, ops_tally_t *t, LIMDD e, ops_bufs_t *B, lgo5_state_t st, const char *sname, uint64_t *nsamples);

/*
 * OP5's rows of the norm and the probability after gates (step V6; design 6.1, "norm and probability (M3's) after gates"): from
 * e, a corpus state, h on qubit 0, cx from qubit 0 to qubit n - 1, t on qubit n - 1, cx from n - 1 to 0 (its control below its
 * target) and y on qubit 0, each through the dispatch (ops_v5_gate; the two cx at n >= 2), the dense vector beside them; after
 * each gate M3's glimdd_norm_squared and glimdd_prob_qubit_one of every qubit against the dense vector's (within 1e-12 of
 * max(1, the dense value) on qisq2, design 4.5's tau(g, n) on floats, the largest ratio to that bound kept), and the gate's
 * result through the canonicity oracle. Every intermediate edge is held on the refs; no collection runs over the rows (the
 * oracle compares by handle on qisq2, D276).
 */
typedef struct {
    lgo_cx v[OPS_DIM];
    EVBDD_WGT w[OPS_DIM];
} op5_ag_bufs_t;

static int
op5_after_gate_rows(const lgs_session_t *S, ops_tally_t *t, LIMDD e, ops_bufs_t *B, const char *sname)
{
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    op5_ag_bufs_t *D = (op5_ag_bufs_t *)calloc(1, sizeof(op5_ag_bufs_t));
    test_assert(D != NULL);
    memcpy(D->v, B->v0, (size_t)N * sizeof(lgo_cx));
    memcpy(D->w, B->w0, (size_t)N * sizeof(EVBDD_WGT));
    static const struct {
        const char *name;
        int a, b; /* qubits: 0 the first, 1 the last */
    } steps[5] = { { "h", 0, 0 }, { "cx", 0, 1 }, { "t", 1, 1 }, { "cx", 1, 0 }, { "y", 0, 0 } };
    LIMDD cur = e;
    long held = 0;
    uint32_t g = 0;
    const uint64_t gen0 = limdd_lim_generation();
    for (int i = 0; i < 5; i++) {
        const lgo5_gate_t *gate = lgo5_gate_named(steps[i].name);
        test_assert(gate != NULL);
        if (gate->nq > n || (exact && !gate->exact)) continue;
        uint32_t qs[4] = { 0, 0, 0, 0 };
        qs[0] = steps[i].a ? n - 1 : 0;
        qs[1] = steps[i].b ? n - 1 : 0;
        char at[32], what[192];
        op1_placement_str(qs, gate->nq, at, sizeof(at));
        snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: %s, then %s on %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, sname, gate->name, at);
        uint32_t calls = 0;
        cur = limdd_refs_push(ops_v5_gate(S, cur, gate, qs, false, &calls));
        held++;
        g += calls;
        test_assert(lgo5_apply_cx(gate, qs, n, D->v));
        if (exact) test_assert(lgo5_apply_wgt(gate, qs, n, D->w));
        t->ag_gates++;
        const double bound = exact ? 1e-12 : 1e-9 * (double)(g + 1) * (double)n;
        double dn = 0, dm[OPS_MAX_N];
        memset(dm, 0, sizeof(dm));
        for (uint64_t y = 0; y < N; y++) {
            const double p = D->v[y].re * D->v[y].re + D->v[y].im * D->v[y].im;
            dn += p;
            for (uint32_t a = 0; a < n; a++)
                if ((y >> a) & 1) dm[a] += p;
        }
        const double nr = glimdd_norm_squared(cur);
        double worst = fabs(nr - dn) / (bound * fmax(1.0, dn));
        OPS_CHECK(worst <= 1.0, "%s: the squared norm %.17g, the dense one %.17g", what, nr, dn);
        for (uint32_t a = 0; a < n; a++) {
            const double pa = glimdd_prob_qubit_one(cur, a);
            const double ra = fabs(pa - dm[a]) / (bound * fmax(1.0, dm[a]));
            worst = fmax(worst, ra);
            OPS_CHECK(ra <= 1.0, "%s: the mass of qubit %u reading 1 is %.17g, the dense one %.17g", what, a, pa, dm[a]);
        }
        t->ag_rows++;
        t->ag_ratio = fmax(t->ag_ratio, worst);
        memcpy(B->v1, D->v, (size_t)N * sizeof(lgo_cx));
        memcpy(B->w1, D->w, (size_t)N * sizeof(EVBDD_WGT));
        ops_oracle(S, cur, g, B->v1, B->w1, &t->o, what);
    }
    OPS_CHECK(limdd_lim_generation() == gen0, "op5 (%u,%u%s) %s n=%u: a collection ran inside the rows after gates of %s", S->k, S->q, S->x ? ",X" : "",
              ops_arm_of(S), n, sname);
    limdd_refs_pop(held);
    free(D);
    return 0;
}

/* How many walks OP5's sample rows draw on each corpus state. */
#define OP5_SAMPLES 64

/*
 * OP5's rows of step V6 on a corpus state e (its dense reference in B->v0, B->w0): the measure rows, the probability rows, the
 * sample rows (OP5_SAMPLES walks), the boundary rows of |+>^n and GHZ, and the norm and probability after gates; over them the
 * workers' sums of projects and samples move by exactly the rows' calls, and no collection runs.
 */
static int
op5_v6_state_rows(const lgs_session_t *S, ops_tally_t *t, LIMDD e, ops_bufs_t *B, lgo5_state_t st, const char *sname)
{
    const uint32_t n = S->n;
    char what[192];
    snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the measurements and samples of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, sname);
    const uint64_t gen0 = limdd_lim_generation();
    glimdd_gstats_t s0;
    memset(&s0, 0, sizeof(s0));
    glimdd_gstats_read(&s0);
    double P[OPS_DIM];
    memset(P, 0, sizeof(P));
    (void)op5_dense_probs(B->v0, n, P);
    const uint64_t measures = op5_measure_rows(S, t, e, B, sname);
    if (op5_sample_prob_rows(S, t, e, B, sname)) return 1;
    lgo5_rng_t rng = lgo5_rng(S->seed ^ ops_state_seed(S, (uint32_t)st) ^ UINT64_C(0x73616d706c657336));
    uint64_t skips = 0, tie_samples = 0;
    op5_sample_rows(S, t, e, P, &rng, OP5_SAMPLES, NULL, &skips, what);
    const uint64_t tie_measures = op5_tie_rows(S, t, e, B, st, sname, &tie_samples);
    op5_ps_sums(&s0, measures + tie_measures, OP5_SAMPLES + tie_samples, gen0, what);
    return op5_after_gate_rows(S, t, e, B, sname);
}

/*
 * OP5's boundary rows of design 3.4's coin rule on |+>^n and GHZ (step V6), whose halves have equal norms, p0 = p1 exactly, at
 * every level of |+>^n (it skips them all) and at level 0 of GHZ: glimdd_measure with the coin 0.5 gives 1 with probability
 * exactly 0.5 on every qubit of |+>^n and on qubit 0 of GHZ, the result through the oracle; glimdd_sample with every coin 0.5
 * draws all ones on both (below level 0 GHZ's halves have p0 = 0 or p1 = 0), with every coin 0 all zeros, and with every coin
 * just below 1 all ones. A coin compared by <= for < fails the coin 0.5. Returns the measurements made; *nsamples gets the
 * samples.
 */
static uint64_t
op5_tie_rows(const lgs_session_t *S, ops_tally_t *t, LIMDD e, ops_bufs_t *B, lgo5_state_t st, const char *sname, uint64_t *nsamples)
{
    if (st != LGO5_ST_PLUS && st != LGO5_ST_GHZ) return 0;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    uint64_t made = 0;
    const uint32_t qubits = st == LGO5_ST_PLUS ? n : 1;
    for (uint32_t a = 0; a < qubits; a++) {
        char what[192];
        snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the measurement of qubit %u of %s with the coin 0.5 (p0 = p1)", S->k, S->q, S->x ? ",X" : "",
                 ops_arm_of(S), n, a, sname);
        int outcome = -1;
        double prob = -1;
        const LIMDD r = limdd_refs_push(glimdd_measure(e, a, 0.5, &outcome, &prob));
        made++;
        t->bd_rows++;
        OPS_CHECK(outcome == 1 && prob == 0.5, "%s: outcome %d with the probability %.17g, not 1 with 0.5", what, outcome, prob);
        for (uint64_t y = 0; y < N; y++) {
            const bool keep = ((y >> a) & 1) == 1;
            B->v1[y] = keep ? B->v0[y] : lgo_c(0, 0);
            B->w1[y] = keep && exact ? B->w0[y] : EVBDD_ZERO;
        }
        ops_oracle(S, r, 1, B->v1, B->w1, &t->o, what);
        limdd_refs_pop(1);
    }
    static const double cs[3] = { 0.5, 0.0, OP5_COIN_TOP };
    for (int c = 0; c < 3; c++) {
        double coins[64 * LIMDD_PAULI_WORDS];
        memset(coins, 0, sizeof(coins));
        for (uint32_t j = 0; j < n; j++) coins[j] = cs[c];
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        glimdd_sample(e, coins, bits);
        (*nsamples)++;
        t->bd_rows++;
        const bool want = c != 1;
        uint32_t bad = 0;
        for (uint32_t j = 0; j < n; j++) bad += bits[j] != want;
        OPS_CHECK(bad == 0, "op5 (%u,%u%s) %s n=%u: a sample of %s with every coin %.17g has %u bits other than %d", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n,
                  sname, cs[c], bad, (int)want);
    }
    return made;
}

/*
 * OP5's boundary rows of design 3.4's coin rule on every basis state |b> of the session (step V6), built by glimdd_basis_state:
 * glimdd_sample with every coin 0 and with every coin just below 1 draws b (at a level with p0 = 0 a coin of 0 must give 1, and
 * at one with p1 = 0 a coin just below 1 must give 0), and glimdd_measure of every qubit a with the coin 0 and the coin just
 * below 1 gives b_a with probability exactly 1 (where p1 = 1 a coin of 0 must give 1); the result is |b> itself, by handle on
 * qisq2 (one session, no collection) and through the oracle on floats. Over the rows the workers' sums of projects and samples
 * move by the rows' calls.
 */
static int
op5_boundary_basis_rows(const lgs_session_t *S, ops_tally_t *t, ops_bufs_t *B)
{
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    const bool exact = S->backend == QISQ2_MAP;
    char what[192];
    snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the coin rule's boundaries on the basis states", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n);
    const uint64_t gen0 = limdd_lim_generation();
    glimdd_gstats_t s0;
    memset(&s0, 0, sizeof(s0));
    glimdd_gstats_read(&s0);
    uint64_t measures = 0, samples = 0;
    static const double cs[2] = { 0.0, OP5_COIN_TOP };
    for (uint64_t basis = 0; basis < N; basis++) {
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        for (uint32_t j = 0; j < n; j++) bits[j] = (basis >> j) & 1;
        const LIMDD e = limdd_refs_push(glimdd_basis_state(bits));
        for (uint64_t y = 0; y < N; y++) {
            B->v1[y] = lgo_c(y == basis ? 1 : 0, 0);
            B->w1[y] = y == basis ? EVBDD_ONE : EVBDD_ZERO;
        }
        for (int c = 0; c < 2; c++) {
            double coins[64 * LIMDD_PAULI_WORDS];
            memset(coins, 0, sizeof(coins));
            for (uint32_t j = 0; j < n; j++) coins[j] = cs[c];
            bool out[64 * LIMDD_PAULI_WORDS] = { 0 };
            glimdd_sample(e, coins, out);
            samples++;
            t->bd_rows++;
            uint64_t got = 0;
            for (uint32_t j = 0; j < n; j++) got |= (uint64_t)out[j] << j;
            OPS_CHECK(got == basis, "%s: a sample of the basis state %#" PRIx64 " with every coin %.17g drew %#" PRIx64, what, basis, cs[c], got);
            for (uint32_t a = 0; a < n; a++) {
                char wr[320];
                snprintf(wr, sizeof(wr), "%s: the measurement of qubit %u of %#" PRIx64 " with the coin %.17g", what, a, basis, cs[c]);
                int outcome = -1;
                double prob = -1;
                const LIMDD r = limdd_refs_push(glimdd_measure(e, a, cs[c], &outcome, &prob));
                measures++;
                t->bd_rows++;
                OPS_CHECK(outcome == (int)bits[a] && prob == 1.0, "%s: outcome %d with the probability %.17g, not %d with 1", wr, outcome, prob, (int)bits[a]);
                if (exact) OPS_CHECK(r == e, "%s: the projection of a basis state on its own value is another edge", wr);
                else ops_oracle(S, r, 1, B->v1, B->w1, &t->o, wr);
                limdd_refs_pop(1);
            }
        }
        limdd_refs_pop(1);
    }
    op5_ps_sums(&s0, measures, samples, gen0, what);
    return 0;
}

/*
 * OP5's chi^2 rows (step V6; design 6.1): at n = 4, three states built from their amplitudes by glimdd_from_amps (exact on
 * qisq2), each sampled OP5_CHI2_SAMPLES times by op5_sample_rows with coins from a seeded splitmix64: ramp, a_y = (y + 1)
 * w_8^y, every outcome possible (df 15); half, a_y = (y + 1) w_8^(3y) where qubit 1 reads 0 and 0 where it reads 1, 8 outcomes
 * (df 7), so that the walk meets a half of norm 0 at qubit 1; flat2, a_y = 1 + y with qubit 2 cleared in y, whose amplitudes
 * do not depend on qubit 2, so that every walk skips level 2 (df 15). Over the outcomes of nonzero dense probability p_y,
 * chi^2 = sum (c_y - N p_y)^2 / (N p_y), N the samples, must lie below the 1e-6 quantile lgo5_chi2_limit(df, 1e-6), df one less
 * than those outcomes; an outcome of probability 0 is never drawn. The largest ratio of chi^2 to its limit is kept. This is
 * design 6.1's test of the distribution, and at 4096 samples it sees only a gross bias (claims-fix: a sampler that favours one
 * value of qubit 0 by 20% passes about three rows in five, by 10% every row); what holds the walk to design 3.4's rule decision by
 * decision is op5_replica, which every sample here also goes through (D321 (b)).
 */
#define OP5_CHI2_SAMPLES 4096
#define OP5_CHI2_N 4

static int
op5_chi2_rows(const lgs_session_t *S, ops_tally_t *t, ops_bufs_t *B)
{
    if (S->n != OP5_CHI2_N) return 0;
    const uint64_t N = UINT64_C(1) << OP5_CHI2_N;
    const bool exact = S->backend == QISQ2_MAP;
    static const char *const names[3] = { "ramp", "half", "flat2" };
    static const uint32_t outcomes[3] = { 16, 8, 16 };
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    const uint64_t gen0 = limdd_lim_generation();
    glimdd_gstats_t s0;
    memset(&s0, 0, sizeof(s0));
    glimdd_gstats_read(&s0);
    for (int k = 0; k < 3; k++) {
        for (uint64_t y = 0; y < N; y++) {
            const bool nz = k != 1 || ((y >> 1) & 1) == 0;
            const long mag = k == 2 ? 1 + (long)(y & ~UINT64_C(4)) : (long)y + 1;
            const uint32_t ph = k == 0 ? (uint32_t)(y % 8) : k == 1 ? (uint32_t)((3 * y) % 8) : 0;
            B->v0[y] = nz ? lgo_cmul(lgo_c((double)mag, 0), lgo_omega(8, (long)ph)) : lgo_c(0, 0);
            B->w0[y] = nz && exact ? wgt_mul(qisq2_lookup(mag, 1, 0, 1, 0, 1, 0, 1), lgo5_omega8_wgt(ph)) : EVBDD_ZERO;
        }
        e = exact ? glimdd_from_amps(ops_amp_wgt, B->w0) : glimdd_from_amps(ops_amp_cx, B->v0);
        char what[160];
        snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the chi^2 rows of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, names[k]);
        double P[OPS_DIM];
        memset(P, 0, sizeof(P));
        const double mass = op5_dense_probs(B->v0, OP5_CHI2_N, P);
        uint32_t counts[16];
        memset(counts, 0, sizeof(counts));
        lgo5_rng_t rng = lgo5_rng(S->seed ^ UINT64_C(0x63686932726f7773) ^ (uint64_t)k);
        uint64_t skips = 0;
        op5_sample_rows(S, t, e, P, &rng, OP5_CHI2_SAMPLES, counts, &skips, what);
        uint32_t nz = 0, zero_drawn = 0;
        double chi = 0;
        for (uint64_t y = 0; y < N; y++) {
            const double p = P[y] / mass;
            if (p > 0) {
                const double want = (double)OP5_CHI2_SAMPLES * p;
                chi += ((double)counts[y] - want) * ((double)counts[y] - want) / want;
                nz++;
            } else {
                zero_drawn += counts[y];
            }
        }
        test_assert(nz == outcomes[k]);
        const double lim = lgo5_chi2_limit(nz - 1, 1e-6);
        OPS_CHECK(zero_drawn == 0, "%s: %u samples drew an outcome of probability 0", what, zero_drawn);
        OPS_CHECK(chi < lim, "%s: chi^2 %.3f over %u outcomes is above the 1e-6 quantile %.3f of %u degrees of freedom", what, chi, nz, lim, nz - 1);
        if (k == 2) OPS_CHECK(skips == OP5_CHI2_SAMPLES, "%s: %" PRIu64 " of %u walks skipped level 2", what, skips, OP5_CHI2_SAMPLES);
        t->chi_rows++;
        t->chi_ratio = fmax(t->chi_ratio, chi / lim);
    }
    char what[128];
    snprintf(what, sizeof(what), "op5 (%u,%u%s) %s n=%u: the chi^2 rows", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n);
    op5_ps_sums(&s0, 0, 3 * OP5_CHI2_SAMPLES, gen0, what);
    limdd_refs_popptr(1);
    return 0;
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
        if (rc == 0) rc = op5_project_rows(S, t, e, B, sname);
        if (rc == 0) rc = op5_restrict_rows(S, t, e, B, sname);
        /* V6: the measure, probability, sample, boundary and after-gate rows of the state */
        if (rc == 0) rc = op5_v6_state_rows(S, t, e, B, (lgo5_state_t)st, sname);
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
    /* V3: the zero edge projected, against the zero vector (the basis rows left B->v0 and B->w0 as zeroed above); V4: and
     * restricted. */
    if (rc == 0) rc = op5_project_rows(S, t, limdd_zero_edge(), B, "the zero edge");
    if (rc == 0) rc = op5_restrict_rows(S, t, limdd_zero_edge(), B, "the zero edge");
    /* V6: the coin rule's boundaries on the basis states, and at n = 4 the chi^2 rows (they write B->v0 and B->w0) */
    if (rc == 0) rc = op5_boundary_basis_rows(S, t, B);
    if (rc == 0) rc = op5_chi2_rows(S, t, B);
    /* V4: the plus rows on every pair of the corpus states, and the plus contract rows (n = 2 to 4). */
    if (rc == 0) rc = op5_plus_rows(S, t, B);
    if (rc == 0) rc = op5_contract_rows(S, t, B);
    limdd_refs_popptr(1);
    free(B);
    return rc;
}

/* V4: the contract rows' counts summed over the groups of each arm, which must each be nonzero (op5's last line). */
static uint64_t op5_ct_total[OPS_ARMS][5];

static int
op5_line(const char *part, ops_group_t g, int arm, const ops_tally_t *t)
{
    char info[192] = "exact oracle";
    if (arm != OPS_ARM_QISQ2) ops_oracle_info(&t->o, info, sizeof(info));
    OPS_CHECK(t->proj_diag_miss > 0, "%s (%u,%u%s) %s: the project rows made no entry of the diagonal recursion", part, g.k, g.q, g.x ? ",X" : "",
              ops_arm_names[arm]);
    OPS_CHECK(t->restr_gate_miss > 0 && t->plus_miss > 0, "%s (%u,%u%s) %s: gate_miss %" PRIu64 " in the restrict rows, plus_miss %" PRIu64
              " in the plus rows: the recursion at a target or plus was not reached", part, g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm],
              t->restr_gate_miss, t->plus_miss);
    OPS_CHECK(t->ct_pairs > 0 && t->ct_calls > 0 && t->ct_targets > 0, "%s (%u,%u%s) %s: the contract rows ran %" PRIu64 " pairs, %" PRIu64
              " direct calls and read %" PRIu64 " targets", part, g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->ct_pairs, t->ct_calls, t->ct_targets);
    /* recursion-fix (D311): PL2's sharing, the second order of a pair of two nonzero distinct edges meeting the first's entry */
    OPS_CHECK(t->plus_pairs2 > 0 && t->plus_unshared * 10 <= t->plus_pairs2,
              "%s (%u,%u%s) %s: the second order of a sum missed its entry on the calling worker on %" PRIu64 " of %" PRIu64 " pairs: PL2 does not share it",
              part, g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->plus_unshared, t->plus_pairs2);
    /* V6: every (group, arm) measured, sampled and read the walk's probability, each also through a skipped level, ran the
     * three chi^2 states (every arm has a session at n = 4), its boundary rows and its rows after gates */
    OPS_CHECK(t->meas_rows > 0 && t->meas_skip > 0 && t->bd_rows > 0 && t->sp_rows > 0 && t->sp_skip > 0 && t->smp_rows > 0 && t->smp_skip > 0 &&
                  t->chi_rows == 3 && t->ag_rows > 0,
              "%s (%u,%u%s) %s: V6's rows: %" PRIu64 " measurements (%" PRIu64 " on a skipped qubit), %" PRIu64 " boundary rows, %" PRIu64
              " probabilities (%" PRIu64 " through a skipped level), %" PRIu64 " samples (%" PRIu64 " through a skipped level), %" PRIu64
              " chi^2 states, %" PRIu64 " rows after gates",
              part, g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->meas_rows, t->meas_skip, t->bd_rows, t->sp_rows, t->sp_skip, t->smp_rows, t->smp_skip,
              t->chi_rows, t->ag_rows);
    op5_ct_total[arm][0] += t->ct_zero2;
    op5_ct_total[arm][1] += t->ct_above;
    op5_ct_total[arm][2] += t->ct_relabel_other;
    op5_ct_total[arm][3] += t->ct_below;
    op5_ct_total[arm][4] += t->ct_pairs;
    /*
     * On floats the cancellations follow the weight table's merging, so their counts go after "float info:". recursion-fix (D310
     * (c)): what follows which node of a level a pair drew (its state follows R2's per-session label order with X, rem:order)
     * goes after "counts info:": the inputs relabelled to another label, the pairs whose label acts on a qubit over both of
     * their targets, the targets read back and, on qisq2, the zero sums of two nonzero edges; the pairs, the relabelled ones,
     * those read below the root and the direct calls follow the per-level counts only and stay compared.
     */
    char ct[320];
    if (arm == OPS_ARM_QISQ2)
        snprintf(ct, sizeof(ct), "counts info: %" PRIu64 " relabelled to another label, %" PRIu64 " whose label acts on a qubit above both targets, %" PRIu64
                 " targets read back, %" PRIu64 " zero sums of two nonzero edges", t->ct_relabel_other, t->ct_above, t->ct_targets, t->ct_zero2);
    else
        snprintf(ct, sizeof(ct), "counts info: %" PRIu64 " relabelled to another label, %" PRIu64 " whose label acts on a qubit above both targets, %" PRIu64
                 " targets read back; float info: %" PRIu64 " zero sums of two nonzero edges, %" PRIu64 " of %" PRIu64 " dense zeros the zero edge, %" PRIu64 " of %" PRIu64
                 " targets rebuilt as themselves", t->ct_relabel_other, t->ct_above, t->ct_targets, t->ct_zero2, t->ct_fzero_edge, t->ct_fzero, t->ct_ftarget_same,
                 t->ct_targets);
    char pz[96] = "";
    if (arm != OPS_ARM_QISQ2) snprintf(pz, sizeof(pz), "; float info: %" PRIu64 " of them the zero edge", t->plus_fzero_edge);
    /*
     * V6: its rows' counts follow the canonical diagrams and the seeded coins; the ratios (chi^2 over its limit, the drift of the
     * norms after gates) and the decisions too near a coin's boundary are read off doubles that follow the labels' scalars (and on
     * floats the weight table's merging), so they go after "float info:" on every arm.
     */
    char v6[512];
    snprintf(v6, sizeof(v6), "%" PRIu64 " measurements (%" PRIu64 " on a qubit the root skips), %" PRIu64 " rows of the coin rule's boundaries, %" PRIu64
             " sample probabilities (%" PRIu64 " through a skipped level), %" PRIu64 " samples against the walk on the dense reference (%" PRIu64
             " through a skipped level), %" PRIu64 " chi^2 states at n = 4, %" PRIu64 " norm and probability rows after gates; float info: largest chi^2 over its"
             " limit %.3f, %" PRIu64 " decisions near a coin's boundary, largest ratio after gates %.2e",
             t->meas_rows, t->meas_skip, t->bd_rows, t->sp_rows, t->sp_skip, t->smp_rows, t->smp_skip, t->chi_rows, t->ag_rows, t->chi_ratio, t->smp_ties,
             t->ag_ratio);
    printf("%s (%u,%u%s) %s: %" PRIu64 " sessions, %" PRIu64 " states; %" PRIu64 " scale rows (times 1, -1, i/2 and 0, and the zero edge times 2), %" PRIu64
           " basis states, %" PRIu64 " projections (%" PRIu64 " of them 0; counts info: diag_miss %" PRIu64 "); %" PRIu64 " restrictions (%" PRIu64
           " of them 0; counts info: gate_miss %" PRIu64 "); %" PRIu64 " sums of pairs of states in both orders (%" PRIu64 " of them 0%s; counts info: plus_miss %" PRIu64
           ", the second order missed on %" PRIu64 " of %" PRIu64 " pairs of two nonzero edges); contract rows: %" PRIu64 " pairs (%" PRIu64 " cancelling, %" PRIu64
           " relabelled, %" PRIu64 " read below the root), %" PRIu64 " direct calls on cofactors; %s; %s; %" PRIu64 " results through the oracle; %s; %" PRIu64
           " checks, %" PRIu64 " failed\n",
           part, g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], t->sessions, t->states, t->scale_rows, t->basis_rows, t->proj_rows, t->proj_zero,
           t->proj_diag_miss, t->restr_rows, t->restr_zero, t->restr_gate_miss, t->plus_rows, t->plus_zero, pz, t->plus_miss, t->plus_unshared, t->plus_pairs2,
           t->ct_pairs, t->ct_cancel, t->ct_relabel, t->ct_below, t->ct_calls, ct, v6, t->o.rows, info, ops_checks, ops_failed);
    return ops_failed != 0;
}

/*
 * D286's stops of glimdd_project, each in a forked child with a session of its own on |0> + |1> (n = 1, (0,2,X), qisq2); V4 adds
 * D292's of glimdd_restrict, and V6 D319's of glimdd_measure, glimdd_sample and glimdd_sample_prob (the last three on the zero
 * edge for a state of norm 0).
 */
static int op5_stop_arg;

static int
op5_stop_fn(const lgs_session_t *S)
{
    (void)S;
    EVBDD_WGT plus[2] = { EVBDD_ONE, EVBDD_ONE };
    LIMDD e = glimdd_from_amps(ops_amp_wgt, plus);
    limdd_refs_pushptr(&e);
    int outcome = 0;
    double prob = 0;
    double coins[64 * LIMDD_PAULI_WORDS];
    memset(coins, 0, sizeof(coins));
    bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
    switch (op5_stop_arg) {
    case 0: (void)glimdd_project(e, 1, 0); break;
    case 1: (void)glimdd_project(e, 0, 2); break;
    case 2: (void)glimdd_restrict(e, 1, 0); break;
    case 3: (void)glimdd_restrict(e, 0, 2); break;
    case 4: (void)glimdd_measure(e, 1, 0.5, &outcome, &prob); break;
    case 5: (void)glimdd_measure(e, 0, 1.0, &outcome, &prob); break;
    case 6: (void)glimdd_measure(e, 0, -0.5, &outcome, &prob); break;
    case 7: (void)glimdd_measure(limdd_zero_edge(), 0, 0.5, &outcome, &prob); break;
    case 8: coins[0] = 1.0; glimdd_sample(e, coins, bits); break;
    case 9: coins[0] = -0.5; glimdd_sample(e, coins, bits); break;
    case 10: coins[0] = 0.5; glimdd_sample(limdd_zero_edge(), coins, bits); break;
    default: (void)glimdd_sample_prob(limdd_zero_edge(), bits); break;
    }
    limdd_refs_popptr(1);
    return 0;
}

static int
op5(void)
{
    ops_count_reset();
    const ops_child_t c = { 1, OPS_GX(0, 2), QISQ2_MAP, op5_stop_fn };
    op5_stop_arg = 0;
    if (child_stops(ops_child_session, &c, "glimdd: a gate names qubit 1 of a session of 1 qubits", "op5: glimdd_project on qubit 1 of 1")) return 1;
    op5_stop_arg = 1;
    if (child_stops(ops_child_session, &c, "glimdd: a projection on the value 2 of a qubit, not 0 or 1", "op5: glimdd_project to the value 2")) return 1;
    /* V4: D292's stops of glimdd_restrict. */
    op5_stop_arg = 2;
    if (child_stops(ops_child_session, &c, "glimdd: a gate names qubit 1 of a session of 1 qubits", "op5: glimdd_restrict on qubit 1 of 1")) return 1;
    op5_stop_arg = 3;
    if (child_stops(ops_child_session, &c, "glimdd: a restriction to the value 2 of a qubit, not 0 or 1", "op5: glimdd_restrict to the value 2")) return 1;
    /* V6: D319's stops of glimdd_measure, glimdd_sample and glimdd_sample_prob. */
    static const struct {
        const char *text, *what;
    } v6_stops[8] = {
        { "glimdd: a gate names qubit 1 of a session of 1 qubits", "op5: glimdd_measure of qubit 1 of 1" },
        { "glimdd: a measurement's coin 1 is not in [0, 1)", "op5: glimdd_measure with the coin 1" },
        { "glimdd: a measurement's coin -0.5 is not in [0, 1)", "op5: glimdd_measure with the coin -0.5" },
        { "glimdd: a measurement of a state of norm 0", "op5: glimdd_measure of the zero edge" },
        { "glimdd: a sample's coin 1 for qubit 0 is not in [0, 1)", "op5: glimdd_sample with the coin 1" },
        { "glimdd: a sample's coin -0.5 for qubit 0 is not in [0, 1)", "op5: glimdd_sample with the coin -0.5" },
        { "glimdd: a sample of a state of norm 0", "op5: glimdd_sample of the zero edge" },
        { "glimdd: the probability of a sample of a state of norm 0", "op5: glimdd_sample_prob of the zero edge" },
    };
    for (int i = 0; i < 8; i++) {
        op5_stop_arg = 4 + i;
        if (child_stops(ops_child_session, &c, v6_stops[i].text, v6_stops[i].what)) return 1;
    }
    printf("op5: stops: glimdd_project and glimdd_restrict on a qubit outside the session and to the value 2, glimdd_measure on a qubit outside the session,"
           " with the coins 1 and -0.5 and of the zero edge, glimdd_sample with the coins 1 and -0.5 and of the zero edge, glimdd_sample_prob of the zero edge,"
           " each in a child, exit 1 with its message; %" PRIu64 " checks, %" PRIu64 " failed\n",
           ops_checks, ops_failed);
    int bad = ops_failed != 0;
    /* V6: the chi^2 thresholds of the oracle header against design 6.1's two values. */
    ops_count_reset();
    const double l7 = lgo5_chi2_limit(7, 1e-6), l15 = lgo5_chi2_limit(15, 1e-6);
    OPS_CHECK(fabs(l7 - 40.52) < 0.005 && fabs(l15 - 56.49) < 0.005, "op5: the chi^2 limits at 1e-6 are %.4f (df 7) and %.4f (df 15), not 40.52 and 56.49", l7,
              l15);
    OPS_CHECK(fabs(lgo5_chi2_tail(2, 2.0 * log(1e6)) - 1e-6) < 1e-15, "op5: the chi^2 tail of df 2 at 2 ln 10^6 is %.6g, not 1e-6",
              lgo5_chi2_tail(2, 2.0 * log(1e6)));
    printf("op5: the chi^2 thresholds of the 1e-6 quantile, df 7 %.2f and df 15 %.2f (design 6.1's 40.52 and 56.49); %" PRIu64 " checks, %" PRIu64 " failed\n", l7,
           l15, ops_checks, ops_failed);
    bad += ops_failed != 0;
    memset(op5_ct_total, 0, sizeof(op5_ct_total));
    bad += ops_grid_part("op5", op5_session, op5_line);
    /* V4: over the groups of each arm, the contract rows met what design 6.1's OP5 asks them to meet. */
    ops_count_reset();
    for (int arm = 0; arm < OPS_ARMS; arm++) {
        const uint64_t *c5 = op5_ct_total[arm];
        OPS_CHECK(c5[1] > 0 && c5[2] > 0 && c5[3] > 0 && (arm != OPS_ARM_QISQ2 || c5[0] > 0),
                  "op5 %s: over the groups the contract rows had %" PRIu64 " zero sums of two nonzero edges, %" PRIu64 " pairs whose label acts on a qubit above both"
                  " targets, %" PRIu64 " inputs relabelled to another label and %" PRIu64 " pairs read below the root",
                  ops_arm_names[arm], c5[0], c5[1], c5[2], c5[3]);
    }
    /* recursion-fix (D310 (c)): the counts that follow the drawn nodes' states after "counts info:", as in op5_line. */
    printf("op5: contract rows over the groups, per arm (qisq2, complex, complex+L2): %" PRIu64 ", %" PRIu64 ", %" PRIu64 " pairs; read below the root %" PRIu64
           ", %" PRIu64 ", %" PRIu64 "; counts info: whose label acts on a qubit above both targets %" PRIu64 ", %" PRIu64 ", %" PRIu64 ", relabelled to another label %" PRIu64
           ", %" PRIu64 ", %" PRIu64 ", zero sums of two nonzero edges %" PRIu64 " (and on floats %" PRIu64 ", %" PRIu64 "); %" PRIu64 " checks, %" PRIu64 " failed\n",
           op5_ct_total[0][4], op5_ct_total[1][4], op5_ct_total[2][4], op5_ct_total[0][3], op5_ct_total[1][3], op5_ct_total[2][3], op5_ct_total[0][1],
           op5_ct_total[1][1], op5_ct_total[2][1], op5_ct_total[0][2], op5_ct_total[1][2], op5_ct_total[2][2], op5_ct_total[0][0], op5_ct_total[1][0],
           op5_ct_total[2][0], ops_checks, ops_failed);
    bad += ops_failed != 0;
    return bad != 0;
}

/* ======================================================================================================
 * OP6 (step V7; design 6.1, 2.7). Asserts the note's lem:l23, prop:growth and exa:growth.
 *   runs     at every level of every run of OP3 and OP4 that recursed on a phase of the catalogue or on x in a group without
 *            X (op6_note from op3_row and op4_session, D322 (c)), and of OP6's own runs on design 2.7's pinned X-orbit
 *            witnesses (n = 2 to 5, nb = 1 to 3 below n, in each group of design 6.2's grid, on qisq2: every exact phase of the catalogue
 *            outside the group on every set of its qubits, and x on every qubit where the group has no X, through the dispatch
 *            and the canonicity oracle; op6_wit_session), the bounds of op6_check: prop:growth (i) with c*_i and c_i, (ii)
 *            outside the gate's qubits and x's counts, (iii) and c <= 2^|A|, and c*_i <= 2 + above where each flip-conjugate is
 *            U_B or its inverse up to a LIM, a case required met on every line with a phase run, as it always is at the level of
 *            the phase's last qubit (claims-fix, D332). Asserted on qisq2; on the float arms of OP3 and OP4 a correct result can keep a node the exact
 *            state lacks (design 4.5), so there they are checked and what fails is printed after "float info:" (D323). Printed
 *            per (source, group, arm): the runs and (run, level) pairs, the pairs where c*_i < c_i, the largest growth per gate,
 *            and the pairs above the paper's bound (1 for X, 3 with X, 2 without; open question 12: printed, not asserted).
 *   literal  on qisq2, exa:growth's rows on the pinned witnesses (op6_lit_session): CT on (2, 3) at n = 4, nb = 2, quasi(2) 1 -> 4
 *            in (0,2,X), (0,4,X), (1,4,X) and (0,1,X), 1 -> 2 in (0,8,X); C^2R_8 on (0, 3, 4) at n = 5, nb = 2, quasi(3) 1 -> 5;
 *            C^2R_8 on (3, 4, 5) at n = 6, nb = 3, quasi(3) 1 -> 8; C^3R_8 on (0, 4, 5, 6) at n = 7, nb = 3, quasi(4) 1 -> 9, these
 *            three in (0,2,X), (0,4,X) and (1,4,X); the quasi totals in (0,2,X), the leaf not counted, 5 -> 13, 6 -> 17, 10 -> 37
 *            and 11 -> 42; each row through op6_check and the oracle. c*_2 = 2 for CT in (0,8,X) and 1 for CZ in (0,2,X) on the
 *            qubits (2, 3), c_2 = 4 for both, each flip-conjugate U_B or its inverse up to a LIM in both; for CT in (0,2,X) c*_2 = 4,
 *            where that case does not hold (D332). And lem:l23's row, T on |+> in (0,4): quasi(0) 1 -> 1 and stored(0) 0 -> 1, where
 *            a bound of the result's stored count by the input's would not hold at the gate's own level.
 * ====================================================================================================== */

/* What OP6's own sessions count. */
typedef struct {
    ops_oracle_t o;
    uint64_t sessions, witnesses, runs, members, orbit_rows;
} op6_wit_t;

/* A name for one of OP6's own runs. */
static void
op6_name(const lgs_session_t *S, const char *gname, const uint32_t *qs, uint32_t nq, uint32_t nb, char *buf, size_t size)
{
    char at[32];
    op1_placement_str(qs, nq, at, sizeof(at));
    snprintf(buf, size, "op6 (%u,%u%s) %s n=%u: %s on %s of the pinned witness with nb = %u", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, gname, at, nb);
}

/* One run on a witness e (held by the caller) with its dense reference in B->v0 and B->w0: the gate through the dispatch, op6_check, the oracle. */
static int
op6_run(const lgs_session_t *S, op6_acc_t *a, ops_oracle_t *o, LIMDD e, const size_t *st0, const size_t *qu0, const lgo5_gate_t *gate, const uint32_t *qs,
        ops_bufs_t *B, const char *what, size_t *st1, size_t *qu1)
{
    const uint32_t n = S->n;
    uint32_t calls = 0;
    const LIMDD r = limdd_refs_push(ops_v5_gate(S, e, gate, qs, false, &calls));
    ops_counts(r, n, st1, qu1);
    op6_check(S, a, gate, qs, st0, qu0, st1, qu1, what);
    memcpy(B->v1, B->v0, sizeof(B->v1));
    memcpy(B->w1, B->w0, sizeof(B->w1));
    test_assert(lgo5_apply_cx(gate, qs, n, B->v1));
    test_assert(lgo5_apply_wgt(gate, qs, n, B->w1));
    ops_oracle(S, r, calls, B->v1, B->w1, o, what);
    limdd_refs_pop(1);
    return 0;
}

/* OP6's runs on the pinned witnesses of one (group, n), on qisq2. */
static int
op6_wit_session(const lgs_session_t *S)
{
    op6_wit_t *const T = (op6_wit_t *)S->ctx;
    const int gi = ops_grid_index(S);
    test_assert(gi >= 0 && S->backend == QISQ2_MAP);
    op6_acc_t *a = &op6_acc[OP6_WIT][gi][OPS_ARM_QISQ2];
    const uint32_t n = S->n;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    T->sessions++;
    uint32_t P[OP3_MAX_PLACEMENTS][4];
    memset(P, 0, sizeof(P));
    const uint64_t gen0 = limdd_lim_generation();
    for (uint32_t nb = 1; nb <= 3 && nb < n; nb++) {
        lgo5_witness_cx(n, nb, B->v0);
        lgo5_witness_wgt(n, nb, B->w0);
        e = glimdd_from_amps(ops_amp_wgt, B->w0);
        T->witnesses++;
        size_t st0[OPS_MAX_N], qu0[OPS_MAX_N], st1[OPS_MAX_N], qu1[OPS_MAX_N];
        ops_counts(e, n, st0, qu0);
        /* with X every residual at level n - nb is a flip of v (exa:growth): one orbit */
        if (S->x) {
            T->orbit_rows++;
            OPS_CHECK(qu0[n - nb] == 1, "op6 (%u,%u,X) qisq2 n=%u: the pinned witness with nb = %u has quasi(%u) = %zu, not 1", S->k, S->q, n, nb, n - nb,
                      qu0[n - nb]);
        }
        for (uint32_t i = 0; i < LGO5_GATES; i++) {
            const lgo5_gate_t *gate = lgo5_gate(i);
            if (!gate->exact || gate->nq > n || !(gate->kind == LGO5_PHASE || op6_is_x(gate))) continue;
            uint32_t all = 0;
            const uint32_t np = op3_placements(gate, n, P, &all);
            test_assert(np == all);
            for (uint32_t p = 0; p < np; p++) {
                ops_v5_expect_t x;
                ops_v5_expect(S, gate, P[p], false, B->v0, &x);
                if (!op6_reads(S, gate, false, x.roots)) {
                    T->members++;
                    continue;
                }
                char what[192];
                op6_name(S, gate->name, P[p], gate->nq, nb, what, sizeof(what));
                if (op6_run(S, a, &T->o, e, st0, qu0, gate, P[p], B, what, st1, qu1)) return 1;
                T->runs++;
            }
        }
    }
    OPS_CHECK(limdd_lim_generation() == gen0, "op6 (%u,%u%s) qisq2 n=%u: a collection ran inside the witnesses' runs", S->k, S->q, S->x ? ",X" : "", n);
    limdd_refs_popptr(1);
    free(B);
    return 0;
}

/* One literal row of exa:growth: a phase on qs of the pinned witness (n, nb), the level read, what quasi there becomes, and in (0,2,X) the quasi totals. */
typedef struct {
    const char *name;
    uint32_t n, nb, nq, qs[4], level;
    size_t tin, tout;
} op6_lit_t;

static const op6_lit_t op6_lits[4] = {
    { "ct", 4, 2, 2, { 2, 3, 0, 0 }, 2, 5, 13 },
    { "ccp(8,1)", 5, 2, 3, { 0, 3, 4, 0 }, 3, 6, 17 },
    { "ccp(8,1)", 6, 3, 3, { 3, 4, 5, 0 }, 3, 10, 37 },
    { "cccp(8,1)", 7, 3, 4, { 0, 4, 5, 6 }, 4, 11, 42 },
};

/* C^3 R_8, which the catalogue lacks: the phase w_8 where all four of its qubits read 1. */
static const lgo5_gate_t op6_cccp = { "cccp(8,1)", LGO5_PHASE, 4, 8, 1, LGO5_U_ID, 0, { 0, 0, 0 }, true };

typedef struct {
    const op6_lit_t *row;
    op6_acc_t acc;
    ops_oracle_t o;
    size_t st0[OPS_MAX_N], qu0[OPS_MAX_N], st1[OPS_MAX_N], qu1[OPS_MAX_N];
} op6_lit_ctx_t;

static int
op6_lit_session(const lgs_session_t *S)
{
    op6_lit_ctx_t *const C = (op6_lit_ctx_t *)S->ctx;
    const op6_lit_t *L = C->row;
    const lgo5_gate_t *gate = strcmp(L->name, op6_cccp.name) == 0 ? &op6_cccp : lgo5_gate_named(L->name);
    test_assert(gate != NULL && gate->nq == L->nq);
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    lgo5_witness_cx(L->n, L->nb, B->v0);
    lgo5_witness_wgt(L->n, L->nb, B->w0);
    LIMDD e = glimdd_from_amps(ops_amp_wgt, B->w0);
    limdd_refs_pushptr(&e);
    const uint64_t gen0 = limdd_lim_generation();
    ops_counts(e, S->n, C->st0, C->qu0);
    ops_v5_expect_t x;
    ops_v5_expect(S, gate, L->qs, false, B->v0, &x);
    OPS_CHECK(x.roots == 0, "op6 (%u,%u%s): exa:growth's %s on its qubits is a label of the group", S->k, S->q, S->x ? ",X" : "", L->name);
    char what[192];
    op6_name(S, gate->name, L->qs, gate->nq, L->nb, what, sizeof(what));
    if (op6_run(S, &C->acc, &C->o, e, C->st0, C->qu0, gate, L->qs, B, what, C->st1, C->qu1)) return 1;
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran", what);
    limdd_refs_popptr(1);
    free(B);
    return 0;
}

/* lem:l23's row: T on |+> in G(0,4), the counts before and after, and op6_check on it. */
typedef struct {
    size_t st0[OPS_MAX_N], qu0[OPS_MAX_N], st1[OPS_MAX_N], qu1[OPS_MAX_N];
    ops_oracle_t o;
    op6_acc_t acc;
} op6_l23_t;

static int
op6_l23_session(const lgs_session_t *S)
{
    op6_l23_t *const C = (op6_l23_t *)S->ctx;
    EVBDD_WGT plus[2] = { EVBDD_ONE, EVBDD_ONE };
    LIMDD e = glimdd_from_amps(ops_amp_wgt, plus);
    limdd_refs_pushptr(&e);
    const uint64_t gen0 = limdd_lim_generation();
    ops_counts(e, 1, C->st0, C->qu0);
    const lgo5_gate_t *t = lgo5_gate_named("t");
    const uint32_t q0 = 0;
    uint32_t calls = 0;
    const LIMDD r = limdd_refs_push(ops_v5_gate(S, e, t, &q0, false, &calls));
    ops_counts(r, 1, C->st1, C->qu1);
    op6_check(S, &C->acc, t, &q0, C->st0, C->qu0, C->st1, C->qu1, "op6 (0,4) qisq2 n=1: T on |+> (lem:l23)");
    lgo_cx v[OPS_DIM];
    EVBDD_WGT w[OPS_DIM];
    memset(v, 0, sizeof(v));
    memset(w, 0, sizeof(w));
    v[0] = v[1] = lgo_c(1, 0);
    w[0] = w[1] = EVBDD_ONE;
    test_assert(lgo5_apply_cx(t, &q0, 1, v) && lgo5_apply_wgt(t, &q0, 1, w));
    ops_oracle(S, r, calls, v, w, &C->o, "op6 (0,4) qisq2 n=1: T on |+> (lem:l23)");
    OPS_CHECK(limdd_lim_generation() == gen0, "op6 (0,4) qisq2 n=1: a collection ran");
    limdd_refs_pop(1);
    limdd_refs_popptr(1);
    return 0;
}

/* OP6's line for one (source, group, arm). */
static void
op6_line(int src, size_t gi, int arm, const op6_acc_t *a)
{
    const ops_group_t g = ops_grid[gi];
    char growth[640];
    size_t len = 0;
    growth[0] = '\0';
    for (uint32_t i = 0; i < LGO5_GATES && len < sizeof(growth); i++)
        if (a->gin[i] > 0) len += (size_t)snprintf(growth + len, sizeof(growth) - len, "%s%s %zu -> %zu", len ? ", " : "", lgo5_gate(i)->name, a->gin[i], a->gout[i]);
    char head[1024];
    snprintf(head, sizeof(head), "op6 (%u,%u%s) %s: %s: %" PRIu64 " recursive runs (%" PRIu64 " of x), %" PRIu64 " (run, level) pairs, c*_i < c_i at %" PRIu64
                                 ", c*_i <= 2 + above at the %" PRIu64 " where each flip-conjugate is U_B or its inverse up to a LIM, (ii) at the %" PRIu64
                                 " outside the gate's qubits, the largest c_i = 2^|A| on %" PRIu64 " of %" PRIu64 " phase runs with X",
             g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], op6_source_names[src], a->runs, a->xruns, a->pairs, a->below_c, a->lower, a->off_gate, a->cmax_eq,
             a->phase_x);
    /* claims-fix (D332): the check c*_i <= 2 + above is made wherever the line has a phase run, as at the level of a phase's last qubit B
     * is that qubit alone and U_B times its one conjugate is a scalar, so each conjugate is U_B^-1 up to a LIM there; on every arm, as
     * it reads the oracle header's classes only */
    OPS_CHECK(a->runs == a->xruns || a->lower > 0, "op6 (%u,%u%s) %s, %s: %" PRIu64 " phase runs and no level where each flip-conjugate is U_B or its inverse up to a LIM",
              g.k, g.q, g.x ? ",X" : "", ops_arm_names[arm], op6_source_names[src], a->runs - a->xruns);
    if (arm == OPS_ARM_QISQ2) {
        OPS_CHECK(a->bad == 0, "op6 (%u,%u%s) qisq2, %s: %" PRIu64 " of prop:growth's bounds failed; the first: %s", g.k, g.q, g.x ? ",X" : "", op6_source_names[src],
                  a->bad, a->first);
        printf("%s; %" PRIu64 " bounds of prop:growth checked, every one held; the paper's bound exceeded at %" PRIu64 " pairs; the largest growth per gate: %s; %" PRIu64
               " checks, %" PRIu64 " failed\n",
               head, a->checks, a->paper, len ? growth : "none", ops_checks, ops_failed);
        return;
    }
    /* floats: a correct result can keep a node the exact state lacks (design 4.5), so nothing here is asserted (D323) */
    char first[480];
    snprintf(first, sizeof(first), "%s", a->bad ? a->first : "none");
    for (char *c = first; *c; c++)
        if (*c == ';') *c = ',';
    printf("%s; float info: %" PRIu64 " bounds of prop:growth checked and %" PRIu64 " failed (the first: %s), the paper's bound exceeded at %" PRIu64
           " pairs, the largest growth per gate: %s; %" PRIu64 " checks, %" PRIu64 " failed\n",
           head, a->checks, a->bad, first, a->paper, len ? growth : "none", ops_checks, ops_failed);
}

static int
op6(void)
{
    int bad = 0;
    /* OP6's own runs: the pinned witnesses, every group of the grid, on qisq2 (q divides 8 in every one) */
    ops_count_reset();
    op6_wit_t T;
    memset(&T, 0, sizeof(T));
    for (size_t i = 0; i < OPS_GRID; i++)
        for (uint32_t n = 2; n <= 5; n++) {
            lgs_session_t S = lgs_session_of(n, ops_grid[i].k, ops_grid[i].q, QISQ2_MAP, op6_wit_session);
            S.x = ops_grid[i].x;
            S.ctx = &T;
            S.node_t = S.body_t = S.lim_t = S.stab_t = (size_t)1 << 16;
            S.seed = OPS_SEED ^ UINT64_C(0x6) << 56 ^ (uint64_t)i << 8 ^ n;
            if (lgs_session_run(&S)) return 1;
        }
    OPS_CHECK(T.runs > 0 && T.orbit_rows > 0, "op6: the pinned witnesses: %" PRIu64 " runs and %" PRIu64 " orbit rows", T.runs, T.orbit_rows);
    printf("op6: the pinned witnesses of design 2.7 (v_b = b + 1, flipped by the top qubits' value modulo 2^nb), n = 2 to 5, nb = 1 to 3 below n, in each group of the grid, on qisq2: %" PRIu64
           " sessions, %" PRIu64 " witnesses (%" PRIu64 " of them in a group with X, quasi 1 at level n - nb), %" PRIu64 " recursive runs of the exact phases and of x,"
           " %" PRIu64 " placements left out as labels of the group, %" PRIu64 " results through the oracle; %" PRIu64 " checks, %" PRIu64 " failed\n",
           T.sessions, T.witnesses, T.orbit_rows, T.runs, T.members, T.o.rows, ops_checks, ops_failed);
    bad += ops_failed != 0;

    /* The bounds on every source and (group, arm) */
    const bool ran[OP6_SOURCES] = { lgs_part("op3"), lgs_part("op4"), true };
    for (int src = 0; src < OP6_SOURCES; src++) {
        uint64_t runs = 0;
        for (size_t i = 0; i < OPS_GRID; i++)
            for (int arm = 0; arm < OPS_ARMS; arm++) {
                const op6_acc_t *a = &op6_acc[src][i][arm];
                runs += a->runs;
                if (a->runs == 0) continue;
                ops_count_reset();
                op6_line(src, i, arm, a);
                bad += ops_failed != 0;
            }
        ops_count_reset();
        if (ran[src]) OPS_CHECK(runs > 0, "op6: %s: no run read (the part ran)", op6_source_names[src]);
        if (ops_failed) {
            printf("op6: %s: %" PRIu64 " runs; %" PRIu64 " checks, %" PRIu64 " failed\n", op6_source_names[src], runs, ops_checks, ops_failed);
            bad++;
        }
    }

    /* exa:growth's literal rows on qisq2, and the two values of c*_2 */
    ops_count_reset();
    static const ops_group_t g3[5] = { OPS_GX(0, 2), OPS_GX(0, 4), OPS_GX(1, 4), OPS_GX(0, 1), OPS_GX(0, 8) };
    char rows[1200];
    size_t len = 0;
    rows[0] = '\0';
    uint64_t lit_checks = 0;
    for (int r = 0; r < 4; r++) {
        const op6_lit_t *L = &op6_lits[r];
        for (int gi = 0; gi < (r == 0 ? 5 : 3); gi++) {
            const ops_group_t g = g3[gi];
            const size_t want = r == 0 ? (gi == 4 ? 2 : 4) : r == 1 ? 5 : r == 2 ? 8 : 9;
            op6_lit_ctx_t *C = (op6_lit_ctx_t *)calloc(1, sizeof(op6_lit_ctx_t));
            test_assert(C != NULL);
            C->row = L;
            lgs_session_t S = lgs_session_of(L->n, g.k, g.q, QISQ2_MAP, op6_lit_session);
            S.x = g.x;
            S.ctx = C;
            S.node_t = S.body_t = S.lim_t = S.stab_t = (size_t)1 << 16;
            if (lgs_session_run(&S)) return 1;
            const uint32_t lv = L->level;
            OPS_CHECK(C->qu0[lv] == 1 && C->qu1[lv] == want, "op6 (%u,%u,X) qisq2 n=%u: exa:growth's %s on its qubits: quasi(%u) %zu -> %zu, not 1 -> %zu", g.k, g.q,
                      L->n, L->name, lv, C->qu0[lv], C->qu1[lv], want);
            OPS_CHECK(C->acc.bad == 0, "op6 (%u,%u,X) qisq2 n=%u: exa:growth's %s: %s", g.k, g.q, L->n, L->name, C->acc.first);
            lit_checks += C->acc.checks;
            size_t tin = 0, tout = 0;
            for (uint32_t l = 0; l < L->n; l++) {
                tin += C->qu0[l];
                tout += C->qu1[l];
            }
            if (gi == 0)
                OPS_CHECK(tin == L->tin && tout == L->tout, "op6 (0,2,X) qisq2 n=%u: exa:growth's %s: the quasi totals %zu -> %zu, not %zu -> %zu", L->n, L->name, tin,
                          tout, L->tin, L->tout);
            if (len < sizeof(rows))
                len += (size_t)snprintf(rows + len, sizeof(rows) - len, "%s%s at n=%u in (%u,%u,X): quasi(%u) %zu -> %zu", len ? ", " : "", L->name, L->n, g.k, g.q, lv,
                                        C->qu0[lv], C->qu1[lv]);
            if (gi == 0 && len < sizeof(rows)) len += (size_t)snprintf(rows + len, sizeof(rows) - len, " (totals %zu -> %zu)", tin, tout);
            free(C);
        }
    }
    bool lw_ct = false, lw_cz = false, lw_ct2 = true;
    const uint32_t cs_ct = op6_cstar(0, 8, true, 8, 1, 2, false, &lw_ct), cs_cz = op6_cstar(0, 2, true, 2, 1, 2, false, &lw_cz);
    const uint32_t c2 = lgo5_growth_c(false, true, 2, false);
    OPS_CHECK(cs_ct == 2 && cs_cz == 1 && c2 == 4, "op6: c*_2 is %u for CT in (0,8,X) and %u for CZ in (0,2,X), each placed on (2, 3) of 4 qubits, c_2 is %u: not 2, 1 and 4", cs_ct, cs_cz, c2);
    /* claims-fix (D332): the case of the note's text after prop:growth, both ways. For CT in (0,8,X) and CZ in (0,2,X) each flip-conjugate
     * of U_B is U_B or U_B^-1 times a LIM; for CT in (0,2,X), exa:growth's 1 -> 4, c*_2 = 4 lies above 2 + above, so the case cannot hold */
    const uint32_t cs_ct2 = op6_cstar(0, 2, true, 8, 1, 2, false, &lw_ct2);
    OPS_CHECK(lw_ct && lw_cz && cs_ct2 == 4 && !lw_ct2,
              "op6: on (2, 3) of 4 qubits the case of each flip-conjugate U_B or its inverse up to a LIM is %s for CT in (0,8,X) and %s for CZ in (0,2,X) (both"
              " wanted), and %s for CT in (0,2,X) with c*_2 = %u (wanted not, with 4)",
              lw_ct ? "met" : "not met", lw_cz ? "met" : "not met", lw_ct2 ? "met" : "not met", cs_ct2);
    /* lem:l23's row */
    op6_l23_t *C = (op6_l23_t *)calloc(1, sizeof(op6_l23_t));
    test_assert(C != NULL);
    lgs_session_t S = lgs_session_of(1, 0, 4, QISQ2_MAP, op6_l23_session);
    S.ctx = C;
    if (lgs_session_run(&S)) return 1;
    OPS_CHECK(C->qu0[0] == 1 && C->qu1[0] == 1 && C->st0[0] == 0 && C->st1[0] == 1, "op6 (0,4) qisq2 n=1: T on |+>: quasi(0) %zu -> %zu and stored(0) %zu -> %zu, not 1 -> 1 and 0 -> 1",
              C->qu0[0], C->qu1[0], C->st0[0], C->st1[0]);
    bool l23_lower = false;
    const uint32_t cs0 = op6_cstar(0, 4, false, 8, 1, 1, false, &l23_lower);
    OPS_CHECK(C->st1[0] > (size_t)cs0 * C->st0[0], "op6 (0,4) qisq2 n=1: T on |+>: the bound on stored counts holds at the gate's level (stored %zu -> %zu, c*_0 = %u)",
              C->st0[0], C->st1[0], cs0);
    OPS_CHECK(C->acc.bad == 0, "op6 (0,4) qisq2 n=1: T on |+>: %s", C->acc.first);
    lit_checks += C->acc.checks;
    printf("op6: exa:growth's rows on the pinned witnesses, qisq2: %s; c*_2 is %u for CT in (0,8,X) and %u for CZ in (0,2,X), each placed on (2, 3) of 4 qubits, against c_2 = %u,"
           " each flip-conjugate of U_B being U_B or its inverse up to a LIM in both, and for CT in (0,2,X) c*_2 = %u, where it is not; %" PRIu64
           " bounds of prop:growth on the rows, every one held; lem:l23's row, T on |+> in (0,4): quasi(0) %zu -> %zu, stored(0) %zu -> %zu, above c*_0 = %u times; %" PRIu64
           " checks, %" PRIu64 " failed\n",
           rows, cs_ct, cs_cz, c2, cs_ct2, lit_checks, C->qu0[0], C->qu1[0], C->st0[0], C->st1[0], cs0, ops_checks, ops_failed);
    free(C);
    bad += ops_failed != 0;
    return bad != 0;
}

/* ======================================================================================================
 * OP7 (step V7; design 6.1, 2.7). Asserts the note's prop:thm25.
 *   In every group of design 6.2's grid, on complex weights, n = 2 to 6 (8 at full scale): |sum^n> on n + 2 qubits by
 *   glimdd_from_amps (lgo5_sum_cx, checked first against the note's definition built factor by factor, and at n = 1, q = 1 one
 *   amplitude by value, theta_1 = i; claims-fix, D333), its amplitudes against the dense vector (design 4.5's rule, g = 0) and its per-level counts
 *   those of (iv), quasi (1, 2, ..., 2, 1) and stored (1, ..., 1) on the levels 0 to n + 1; then glimdd_swap(e, 0, n + 1, n + 2),
 *   the paper's SWAP of its qubits 1 and n + 2, and of (iii) both halves: stored(n) >= 2^(n-1), which an over-merge fails, and
 *   quasi(n) <= 2^(n-1), which an over-split fails (stored <= quasi always), so both equal 2^(n-1); the result's amplitudes
 *   against the dense swap (g = 3, the swap's three controlled X), and skip normal form at level 0 leaving it as it is. Counts and
 *   amplitudes only (design 6.3: no float edge is compared here); no collection in a session (asserted).
 * ====================================================================================================== */

/* At full scale the swap's states have n + 2 = 10 qubits, above OPS_MAX_N: OP7 keeps its own vectors and count arrays. */
#define OP7_MAX_LEVELS 16

typedef struct {
    uint64_t sessions, results;
    double ratio;
    char counts[256]; /* stored(n) after the swap, per n */
} op7_tally_t;

/* Design 4.5's largest drift ratio of e's 2^nq amplitudes (read at level 0) against v after g library calls. */
static double
op7_drift(LIMDD e, const lgo_cx *v, uint32_t nq, uint32_t g)
{
    const uint64_t N = UINT64_C(1) << nq;
    double vinf = 0, worst = 0;
    for (uint64_t y = 0; y < N; y++) vinf = fmax(vinf, lgo_cabs(v[y]));
    const double bound = 1e-9 * (double)(g + 1) * (double)nq * fmax(1.0, vinf);
    for (uint64_t y = 0; y < N; y++) {
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        for (uint32_t j = 0; j < nq; j++) bits[j] = (y >> j) & 1;
        const complex_t c = weight_as_complex(limdd_eval(e, bits, nq));
        worst = fmax(worst, lgo_cabs(lgo_csub(lgo_c((double)c.r, (double)c.i), v[y])) / bound);
    }
    return worst;
}

static int
op7_session(const lgs_session_t *S)
{
    op7_tally_t *const T = (op7_tally_t *)S->ctx;
    const uint32_t nq = S->n, n = nq - 2;
    const uint64_t N = UINT64_C(1) << nq;
    lgo_cx *v = (lgo_cx *)calloc(N, sizeof(lgo_cx)), *u = (lgo_cx *)calloc(N, sizeof(lgo_cx));
    test_assert(v != NULL && u != NULL);
    T->sessions++;
    char what[96];
    snprintf(what, sizeof(what), "op7 (%u,%u%s) complex n=%u", S->k, S->q, S->x ? ",X" : "", n);
    lgo5_sum_cx(n, S->q, v);
    /* claims-fix (D333): the vector against the note's definition, built a second way: zero where the last qubit reads 1; else,
     * where qubit 0 reads 0, the product of the plus states' factors (each 1), and where it reads 1 the product over the qubits l
     * of 1 .. n of their factors in rot^n, 1 or theta_l = e^{i pi 2^-l / q} as qubit l reads 0 or 1, multiplied one by one */
    double sum_off = 0;
    for (uint64_t y = 0; y < N; y++) {
        lgo_cx a = lgo_c(0, 0);
        if (((y >> (n + 1)) & 1) == 0) {
            a = lgo_c(1, 0);
            for (uint32_t l = 1; l <= n && (y & 1); l++) {
                if (((y >> l) & 1) == 0) continue;
                const double th = M_PI * ldexp(1.0, -(int)l) / (double)S->q;
                a = lgo_cmul(a, lgo_c(cos(th), sin(th)));
            }
        }
        sum_off = fmax(sum_off, lgo_cabs(lgo_csub(a, v[y])));
    }
    OPS_CHECK(sum_off <= 1e-12, "%s: the dense |sum^n> lies %.3g from the note's, built factor by factor", what, sum_off);
    LIMDD e = glimdd_from_amps(ops_amp_cx, v);
    limdd_refs_pushptr(&e);
    const uint64_t gen0 = limdd_lim_generation();
    size_t st[OP7_MAX_LEVELS], qu[OP7_MAX_LEVELS];
    memset(st, 0, sizeof(st));
    memset(qu, 0, sizeof(qu));
    (void)limdd_quasi_counts(e, st, qu, nq);
    bool iv = true;
    for (uint32_t l = 0; l < nq; l++) iv = iv && st[l] == 1 && qu[l] == (l == 0 || l == nq - 1 ? 1u : 2u);
    char cs[OP7_MAX_LEVELS * 8 + 32];
    size_t len = (size_t)snprintf(cs, sizeof(cs), "quasi (");
    for (uint32_t l = 0; l < nq && len < sizeof(cs); l++) len += (size_t)snprintf(cs + len, sizeof(cs) - len, "%s%zu", l ? "," : "", qu[l]);
    if (len < sizeof(cs)) len += (size_t)snprintf(cs + len, sizeof(cs) - len, ") stored (");
    for (uint32_t l = 0; l < nq && len < sizeof(cs); l++) len += (size_t)snprintf(cs + len, sizeof(cs) - len, "%s%zu", l ? "," : "", st[l]);
    if (len < sizeof(cs)) snprintf(cs + len, sizeof(cs) - len, ")");
    OPS_CHECK(iv, "%s: |sum^n> has %s, not prop:thm25 (iv)'s quasi (1,2,...,2,1) and stored (1,...,1)", what, cs);
    double d = op7_drift(e, v, nq, 0);
    T->results++;
    ops_summary_note(d, false);
    if (d > T->ratio) T->ratio = d;
    OPS_CHECK(d <= 1.0, "%s: an amplitude of |sum^n> lies %.3g times design 4.5's bound from the dense vector", what, d);
    memcpy(u, v, (size_t)N * sizeof(lgo_cx));
    const uint32_t sw[2] = { 0, n + 1 };
    test_assert(lgo5_apply_cx(lgo5_gate_named("swap"), sw, nq, u));
    const LIMDD r = limdd_refs_push(glimdd_swap(e, 0, n + 1, nq));
    memset(st, 0, sizeof(st));
    memset(qu, 0, sizeof(qu));
    (void)limdd_quasi_counts(r, st, qu, nq);
    const size_t P = (size_t)1 << (n - 1);
    OPS_CHECK(st[n] >= P, "%s: after the swap stored(%u) = %zu, below 2^(n-1) = %zu (an over-merge)", what, n, st[n], P);
    OPS_CHECK(qu[n] <= P, "%s: after the swap quasi(%u) = %zu, above 2^(n-1) = %zu (an over-split)", what, n, qu[n], P);
    OPS_CHECK(st[n] == P && qu[n] == P, "%s: after the swap stored(%u) = %zu and quasi(%u) = %zu, not both 2^(n-1) = %zu", what, n, st[n], n, qu[n], P);
    d = op7_drift(r, u, nq, 3);
    T->results++;
    ops_summary_note(d, false);
    if (d > T->ratio) T->ratio = d;
    OPS_CHECK(d <= 1.0, "%s: an amplitude after the swap lies %.3g times design 4.5's bound from the dense swap", what, d);
    OPS_CHECK(glimdd_edge_canonical(0, r) == r, "%s: skip normal form at level 0 moves the swap's result", what);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran", what);
    const size_t clen = strlen(T->counts);
    if (clen < sizeof(T->counts)) snprintf(T->counts + clen, sizeof(T->counts) - clen, "%s%zu", clen ? ", " : "", st[n]);
    limdd_refs_pop(1);
    limdd_refs_popptr(1);
    free(v);
    free(u);
    return 0;
}

static int
op7(void)
{
    int bad = 0;
    const uint32_t nmax = ops_full_scale() ? 8 : 6;
    /* claims-fix (D333): one amplitude of the note's |sum^1> by value: at q = 1, qubits 0 and 1 reading 1 give theta_1 = e^{i pi / 2} = i */
    {
        lgo_cx v1[8];
        memset(v1, 0, sizeof(v1));
        lgo5_sum_cx(1, 1, v1);
        ops_count_reset();
        OPS_CHECK(fabs(v1[3].re) <= 1e-15 && fabs(v1[3].im - 1) <= 1e-15 && v1[1].re == 1 && v1[1].im == 0 && v1[2].re == 1 && v1[4].re == 0,
                  "op7: |sum^1> at q = 1 reads %.17g%+.17gi where qubits 0 and 1 are 1, not theta_1 = i", v1[3].re, v1[3].im);
        bad += ops_failed != 0;
    }
    for (size_t i = 0; i < OPS_GRID; i++) {
        ops_count_reset();
        op7_tally_t T;
        memset(&T, 0, sizeof(T));
        for (uint32_t n = 2; n <= nmax; n++) {
            lgs_session_t S = lgs_session_of(n + 2, ops_grid[i].k, ops_grid[i].q, COMP_HASHMAP, op7_session);
            S.x = ops_grid[i].x;
            S.ctx = &T;
            S.node_t = S.body_t = S.lim_t = S.stab_t = (size_t)1 << 16;
            if (lgs_session_run(&S)) return 1;
        }
        printf("op7 (%u,%u%s) complex: |sum^n> for n = 2 to %u, %" PRIu64 " sessions, each input with prop:thm25 (iv)'s counts, and after glimdd_swap of the qubits 0 and"
               " n + 1 stored(n) = quasi(n) = 2^(n-1): %s; %" PRIu64 " results against the dense vectors; float info: largest drift ratio %.2e; %" PRIu64 " checks, %" PRIu64
               " failed\n",
               ops_grid[i].k, ops_grid[i].q, ops_grid[i].x ? ",X" : "", nmax, T.sessions, T.counts, T.results, T.ratio, ops_checks, ops_failed);
        bad += ops_failed != 0;
    }
    return bad != 0;
}

/* ======================================================================================================
 * OPF (step V7; design 4.5's "When edges may still be compared on floats", 6.1's OP8): the float rows where edges are compared.
 * Asserts no statement of the note beside what OP3 asserts (the gates' results are lem:recurse's and cor:recurse-canon's).
 *   In the groups of the grid with q in {1, 2} ((0,2,X), (0,1), (0,1,X), (0,2), (2,2,X)), on complex weights without L2 (the
 *   sessions' low normalisation), n = 1 to 4: inputs whose amplitudes all lie in {0, 1, -1, i, -i} (|0^n>, a basis state, |+>^n,
 *   GHZ, the hypergraph state, whose phases are +-1 there, and three states drawn from those five values), and on them the gates
 *   x, y, z, s, sdg, cz, cx, cy, swap, ccz and ccx of the catalogue on every placement through the dispatch; and at n >= 2 four
 *   random circuits of 4n of those gates from a drawn input, checked after every gate. Each result: its edge equals, by value, the
 *   edge glimdd_from_amps builds of the dense result in the same session (no collection between, D276), that build adds no node,
 *   and the float oracle besides (ops_oracle). Design 4.5's argument: every value a step forms lies in {0, 1, -1, i, -i}, which
 *   binary floating point holds exactly, so the session computes what an exact one does. A row is compared only after the part's
 *   own guard (opf_guard) has found those conditions met (complex weights, no L2, q in {1, 2}, every amplitude of the input and of
 *   the dense result and every entry of the gate's matrix in {0, 1, -1, i, -i}); a row it refuses fails the part.
 * ====================================================================================================== */

static const char *const opf_gate_names[11] = { "x", "y", "z", "s", "sdg", "cz", "cx", "cy", "swap", "ccz", "ccx" };
static const ops_group_t opf_groups[5] = { OPS_GX(0, 2), OPS_GD(0, 1), OPS_GX(0, 1), OPS_GD(0, 2), OPS_GX(2, 2) };

#define OPF_INPUTS 8
#define OPF_CIRCUITS 4

typedef struct {
    ops_oracle_t o;
    uint64_t sessions, inputs, rows, circuits, gates, refused;
} opf_tally_t;

/* Whether a is one of 0, 1, -1, i, -i exactly. */
static bool
opf_unit(lgo_cx a)
{
    return (a.re == 0 && a.im == 0) || (fabs(a.re) == 1 && a.im == 0) || (a.re == 0 && fabs(a.im) == 1);
}

/*
 * OPF's guard: design 4.5's conditions for comparing a float result by its edge, read off the session and the row itself (not off
 * OPF's lists): complex weights, no L2, q in {1, 2}, every entry of the gate's matrix and every amplitude of the input in and of the
 * dense result out (2^n each) in {0, 1, -1, i, -i}. False, with the reason in why, if one fails.
 */
static bool
opf_guard(const lgs_session_t *S, const lgo5_gate_t *g, const lgo_cx *in, const lgo_cx *out, char *why, size_t size)
{
    if (S->backend != COMP_HASHMAP) return snprintf(why, size, "not complex weights") < 0;
    if (S->l2) return snprintf(why, size, "under L2") < 0;
    if (S->q != 1 && S->q != 2) return snprintf(why, size, "q = %u", S->q) < 0;
    lgo_cx M[256];
    lgo5_matrix(g, M);
    for (uint32_t i = 0; i < lgo5_dim(g) * lgo5_dim(g); i++)
        if (!opf_unit(M[i])) return snprintf(why, size, "an entry %g%+gi of the gate's matrix", M[i].re, M[i].im) < 0;
    for (uint64_t y = 0; y < (UINT64_C(1) << S->n); y++) {
        if (!opf_unit(in[y])) return snprintf(why, size, "an input amplitude %g%+gi", in[y].re, in[y].im) < 0;
        if (!opf_unit(out[y])) return snprintf(why, size, "an amplitude %g%+gi of the dense result", out[y].re, out[y].im) < 0;
    }
    return true;
}

/* A dense vector with every zero as +0, so that its build looks up the values the session holds. */
static void
opf_plus_zero(lgo_cx *v, uint32_t n)
{
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        if (v[y].re == 0) v[y].re = 0;
        if (v[y].im == 0) v[y].im = 0;
    }
}

/* OPF's input i of the session into v (2^n doubles, the library's order): five states of the corpus, then three drawn from {0, 1, -1, i, -i}. */
static const char *
opf_input(const lgs_session_t *S, int i, lgo_cx *v)
{
    static const lgo5_state_t corpus[5] = { LGO5_ST_ZERO, LGO5_ST_BASIS, LGO5_ST_PLUS, LGO5_ST_GHZ, LGO5_ST_HYPER };
    static const char *const drawn[3] = { "drawn 1", "drawn 2", "drawn 3" };
    const uint64_t N = UINT64_C(1) << S->n;
    if (i < 5) {
        lgo5_state_cx(corpus[i], S->n, S->q, ops_state_seed(S, (uint32_t)corpus[i]), v);
        opf_plus_zero(v, S->n);
        return lgo5_state_name(corpus[i]);
    }
    static const lgo_cx vals[5] = { { 0, 0 }, { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } };
    lgo5_rng_t rng = lgo5_rng(ops_state_seed(S, 16 + (uint32_t)i));
    bool any = false;
    for (uint64_t y = 0; y < N; y++) {
        v[y] = vals[lgo5_below(&rng, 5)];
        any = any || v[y].re != 0 || v[y].im != 0;
    }
    if (!any) v[0] = vals[1];
    return drawn[i - 5];
}

/* One OPF row: gate on qs of e (held by the caller), whose dense reference is in (2^n doubles); the dense result into out. */
static int
opf_row(const lgs_session_t *S, opf_tally_t *T, LIMDD e, const lgo5_gate_t *gate, const uint32_t *qs, const lgo_cx *in, lgo_cx *out, uint32_t g, LIMDD *res,
        const char *what)
{
    const uint32_t n = S->n;
    memcpy(out, in, (size_t)(UINT64_C(1) << n) * sizeof(lgo_cx));
    test_assert(lgo5_apply_cx(gate, qs, n, out));
    opf_plus_zero(out, n);
    uint32_t calls = 0;
    const LIMDD r = limdd_refs_push(ops_v5_gate(S, e, gate, qs, false, &calls));
    *res = r;
    char why[160];
    if (!opf_guard(S, gate, in, out, why, sizeof(why))) {
        T->refused++;
        OPS_CHECK(false, "%s: refused by OPF's guard, as outside design 4.5's conditions for comparing a float edge: %s", what, why);
        limdd_refs_pop(1);
        return 0;
    }
    const size_t nodes = limdd_node_table_count();
    const LIMDD b = glimdd_from_amps(ops_amp_cx, out);
    const size_t added = limdd_node_table_count() - nodes;
    OPS_CHECK(b == r, "%s: the result's edge is not, by value, the edge glimdd_from_amps builds of the dense result", what);
    OPS_CHECK(added == 0, "%s: glimdd_from_amps of the dense result made %zu new nodes", what, added);
    EVBDD_WGT w[OPS_DIM];
    memset(w, 0, sizeof(w));
    ops_oracle(S, r, g + calls, out, w, &T->o, what);
    limdd_refs_pop(1);
    return 0;
}

static int
opf_session(const lgs_session_t *S)
{
    opf_tally_t *const T = (opf_tally_t *)S->ctx;
    const uint32_t n = S->n;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    T->sessions++;
    const uint64_t gen0 = limdd_lim_generation();
    uint32_t P[OP3_MAX_PLACEMENTS][4];
    memset(P, 0, sizeof(P));
    for (int i = 0; i < OPF_INPUTS; i++) {
        const char *sname = opf_input(S, i, B->v0);
        e = glimdd_from_amps(ops_amp_cx, B->v0);
        T->inputs++;
        for (uint32_t gi = 0; gi < 11; gi++) {
            const lgo5_gate_t *gate = lgo5_gate_named(opf_gate_names[gi]);
            test_assert(gate != NULL);
            if (gate->nq > n) continue;
            uint32_t all = 0;
            const uint32_t np = op3_placements(gate, n, P, &all);
            for (uint32_t p = 0; p < np; p++) {
                char at[32], what[192];
                op1_placement_str(P[p], gate->nq, at, sizeof(at));
                snprintf(what, sizeof(what), "opf (%u,%u%s) complex n=%u: %s on %s of %s", S->k, S->q, S->x ? ",X" : "", n, gate->name, at, sname);
                LIMDD r = limdd_zero_edge();
                if (opf_row(S, T, e, gate, P[p], B->v0, B->v1, 0, &r, what)) return 1;
                T->rows++;
            }
        }
    }
    /* circuits of those gates from a drawn input, checked after every gate */
    for (uint32_t c = 0; c < (n >= 2 ? OPF_CIRCUITS : 0); c++) {
        (void)opf_input(S, 5 + (int)(c % 3), B->v0);
        e = glimdd_from_amps(ops_amp_cx, B->v0);
        T->circuits++;
        lgo5_rng_t rng = lgo5_rng(ops_state_seed(S, 32 + c));
        uint32_t g = 0;
        for (uint32_t s = 0; s < 4 * n; s++) {
            const lgo5_gate_t *gate;
            do gate = lgo5_gate_named(opf_gate_names[lgo5_below(&rng, 11)]);
            while (gate->nq > n);
            uint32_t qs[4] = { 0, 0, 0, 0 };
            for (uint32_t k = 0; k < gate->nq; k++) {
                bool fresh;
                do {
                    qs[k] = lgo5_below(&rng, n);
                    fresh = true;
                    for (uint32_t l = 0; l < k; l++) fresh = fresh && qs[l] != qs[k];
                } while (!fresh);
            }
            char at[32], what[192];
            op1_placement_str(qs, gate->nq, at, sizeof(at));
            snprintf(what, sizeof(what), "opf (%u,%u%s) complex n=%u: circuit %u, gate %u, %s on %s", S->k, S->q, S->x ? ",X" : "", n, c, s, gate->name, at);
            LIMDD r = limdd_zero_edge();
            if (opf_row(S, T, e, gate, qs, B->v0, B->v1, g, &r, what)) return 1;
            g += gate->kind == LGO5_SWAP ? 3 : 1;
            e = r;
            memcpy(B->v0, B->v1, sizeof(B->v0));
            T->gates++;
        }
    }
    OPS_CHECK(limdd_lim_generation() == gen0, "opf (%u,%u%s) complex n=%u: a collection ran", S->k, S->q, S->x ? ",X" : "", n);
    limdd_refs_popptr(1);
    free(B);
    return 0;
}

static int
opf(void)
{
    int bad = 0;
    for (size_t i = 0; i < sizeof(opf_groups) / sizeof(opf_groups[0]); i++) {
        ops_count_reset();
        opf_tally_t T;
        memset(&T, 0, sizeof(T));
        for (uint32_t n = 1; n <= 4; n++)
            if (ops_arm_session(n, opf_groups[i], OPS_ARM_COMPLEX, opf_session, &T)) return 1;
        char info[192];
        ops_oracle_info(&T.o, info, sizeof(info));
        printf("opf (%u,%u%s) complex: n = 1 to 4, %" PRIu64 " sessions, %" PRIu64 " inputs with amplitudes in {0, 1, -1, i, -i}: %" PRIu64
               " rows of its eleven gates on every placement and %" PRIu64 " circuits of %" PRIu64 " of them, each result's edge"
               " equal to the build of its dense result and through the float oracle (%" PRIu64 " results), %" PRIu64 " refused by the guard; %s; %" PRIu64 " checks, %" PRIu64
               " failed\n",
               opf_groups[i].k, opf_groups[i].q, opf_groups[i].x ? ",X" : "", T.sessions, T.inputs, T.rows, T.circuits, T.gates, T.o.rows, T.refused, info, ops_checks,
               ops_failed);
        bad += ops_failed != 0;
    }
    return bad != 0;
}

/* ======================================================================================================
 * OP8's summary lines (step V7; design 4.5, 6.1's OP8; D322 (d)): per part that ran rows on the float arms, how many of its float
 * results went through a drift check, the largest drift ratio of design 4.5 among them, and how many had per-level counts unlike the
 * dense build's (open question 17: printed, not asserted). Both numbers follow the weight table's merging and move with the worker
 * count (D277), so they are printed after "float info:". Design 4.5 and R2: a largest ratio above 0.1 makes the step re-derive tau.
 * ====================================================================================================== */

static int
op8(void)
{
    ops_count_reset();
    double worst = 0;
    const char *at = "none";
    for (int i = 0; i < ops_nsummary; i++) {
        const ops_summary_t *s = &ops_summary[i];
        if (s->rows == 0) continue;
        printf("op8: %s: %" PRIu64 " results of its float arms through design 4.5's rule; float info: largest drift ratio %.2e, %" PRIu64
               " with counts unlike the dense build's; %" PRIu64 " checks, %" PRIu64 " failed\n",
               s->name, s->rows, s->ratio, s->dense_other, ops_checks, ops_failed);
        if (s->ratio > worst) {
            worst = s->ratio;
            at = s->name;
        }
    }
    printf("op8: the largest drift ratio of every float part: float info: %.2e (%s), design 4.5 re-derives tau above 0.1; %" PRIu64 " checks, %" PRIu64 " failed\n", worst, at,
           ops_checks, ops_failed);
    return 0;
}

/* ======================================================================================================
 * OP9 (step V5; design 6.1, 2.6, 3.6, 6.8): swap as three controlled X, glimdd_cgate_either, and the dispatch's stops.
 * Asserts the note's lem:recurse (the dense comparison of the swaps' and of glimdd_cgate_either's results, made by design
 * 2.4's recursion and 2.5's path) and cor:recurse-canon (i) and (ii) (the canonicity oracle on them: swap's middle CX and
 * glimdd_cgate_either with its control below its target take 2.5's path), beside the owners OP3 and OP4 (D313).
 *   swap    in every group of design 6.2's grid, n = 2 to 4, each arm, every corpus state: glimdd_swap on every ordered
 *           pair of distinct qubits, with on the row's worker one swap, one call of design 2.5's path (the middle CX, whose
 *           control lies below its target) and the root labels of ops_v5_expect, the refs depths kept, the dense comparison
 *           and the canonicity oracle (design 4.5's g = 3); and glimdd_swap(e, a, a), e itself with nothing counted
 *           (D299 (c)). Over each (group, arm) the swaps computed entries of CG with controls (the two outer CX, design 2.4).
 *   same    (D309) per state four relabelled inputs e' = (U^-1 B, t) of e = (L, t), B the label of skip normal form at level 0
 *           of (U L, t) for a random LIM U (the same state as e, its label L s for some s of the stabiliser, op5's contract
 *           rows' way), and glimdd_swap(e', a, a) on every qubit: skip normal form at level 0 of e', which is e's target
 *           and label (by handle on qisq2, by group part and scalar on floats, D274), nothing counted. The inputs not in that
 *           form are counted, after "counts info:" (with X the labels follow R2's order), and required over the groups of
 *           each arm.
 *   either  glimdd_cgate_either of X, Z and H on every ordered pair (control, target), its control above and below the
 *           target: *ok set (from false) and the result glimdd_cgate's (by edge on qisq2, by counts on floats), then the
 *           dense comparison and the oracle.
 *   stops   each in a forked child with a session of its own (D299 (a)): a gate on 5 qubits (design 6.1), nqubits other
 *           than the session's, a gate id past the gate table, a control that is the target, a target outside the
 *           session, a swap of a qubit outside it, and on qisq2 a gate id whose entries are all 0 there (R_17).
 * ====================================================================================================== */

typedef struct {
    ops_oracle_t o;
    uint64_t sessions, states, swaps, same, roots, either, cgate_miss;
    /* recursion-fix (D309): the swaps of a qubit with itself on relabelled inputs, and the inputs not in skip normal form */
    uint64_t relab_rows, relab, relab_moved;
} op9_tally_t;

/* recursion-fix (D309): the relabelled inputs and those not in skip normal form, summed over the groups of each arm. */
static uint64_t op9_relab_total[OPS_ARMS][2];

/* The dense reference of gate g on qs of the state in B->v0 (B->w0 on qisq2) into B->v1 (B->w1). */
static int
op9_reference(const lgs_session_t *S, const lgo5_gate_t *g, const uint32_t *qs, ops_bufs_t *B)
{
    const uint64_t N = UINT64_C(1) << S->n;
    memcpy(B->v1, B->v0, (size_t)N * sizeof(lgo_cx));
    test_assert(lgo5_apply_cx(g, qs, S->n, B->v1));
    if (S->backend == QISQ2_MAP) {
        memcpy(B->w1, B->w0, (size_t)N * sizeof(EVBDD_WGT));
        test_assert(lgo5_apply_wgt(g, qs, S->n, B->w1));
    }
    return 0;
}

static int
op9_session(const lgs_session_t *S)
{
    op9_tally_t *const t = (op9_tally_t *)S->ctx;
    const uint32_t n = S->n;
    const bool exact = S->backend == QISQ2_MAP;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    LIMDD e = limdd_zero_edge(), r = limdd_zero_edge(), ep = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    limdd_refs_pushptr(&r);
    limdd_refs_pushptr(&ep);
    t->sessions++;
    glimdd_gstats_t g0, g1;
    memset(&g0, 0, sizeof(g0));
    memset(&g1, 0, sizeof(g1));
    glimdd_gstats_read(&g0);
    const lgo5_gate_t *sw = lgo5_gate_named("swap");
    static const char *const either_names[3] = { "cx", "cz", "ch" };
    static const uint32_t either_ids[3] = { GATEID_X, GATEID_Z, GATEID_H };
    for (int st = 0; st < LGO5_STATES; st++) {
        if (!ops_state(S, (lgo5_state_t)st, B, &e)) continue;
        t->states++;
        const char *sname = lgo5_state_name((lgo5_state_t)st);
        const uint64_t gen0 = limdd_lim_generation();
        for (uint32_t a = 0; a < n; a++) {
            for (uint32_t b = 0; b < n; b++) {
                char what[192];
                snprintf(what, sizeof(what), "op9 (%u,%u%s) %s n=%u: swap(%u,%u) of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, a, b, sname);
                const uint32_t qs[2] = { a, b };
                size_t d0[3];
                ops_depths(d0);
                uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0, c0[3], c1[3];
                ops_own(&me0, &gr0);
                ops_v5_own(c0);
                r = glimdd_swap(e, a, b, n);
                ops_own(&me1, &gr1);
                ops_v5_own(c1);
                ops_depths_same(d0, what);
                if (a == b) {
                    t->same++;
                    OPS_CHECK(r == e && me1 == me0 && gr1 == gr0 && c1[1] == c0[1] && c1[2] == c0[2], "%s: not e itself with nothing counted", what);
                    continue;
                }
                ops_v5_expect_t x;
                ops_v5_expect(S, sw, qs, false, B->v0, &x);
                t->swaps++;
                t->roots += x.roots;
                OPS_CHECK(c1[2] - c0[2] == 1 && c1[1] - c0[1] == 1 && gr1 - gr0 == x.roots,
                          "%s: on the row's worker swap %" PRIu64 ", below %" PRIu64 ", gate_root %" PRIu64 "; wanted 1, 1 and %u (three controlled X, the middle one"
                          " with its control below)",
                          what, c1[2] - c0[2], c1[1] - c0[1], gr1 - gr0, x.roots);
                if (op9_reference(S, sw, qs, B)) return 1;
                ops_oracle(S, r, 3, B->v1, B->w1, &t->o, what);
            }
        }
        for (int k = 0; k < 3; k++) {
            const lgo5_gate_t *g = lgo5_gate_named(either_names[k]);
            for (uint32_t c = 0; c < n; c++) {
                for (uint32_t tq = 0; tq < n; tq++) {
                    if (c == tq) continue;
                    char what[192];
                    snprintf(what, sizeof(what), "op9 (%u,%u%s) %s n=%u: glimdd_cgate_either of %s on (%u,%u) of %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n,
                             either_names[k], c, tq, sname);
                    size_t d0[3];
                    ops_depths(d0);
                    bool ok = false;
                    r = glimdd_cgate_either(e, either_ids[k], c, tq, n, &ok);
                    const LIMDD d = glimdd_cgate(e, either_ids[k], &c, 1, tq, n);
                    ops_depths_same(d0, what);
                    t->either++;
                    OPS_CHECK(ok, "%s: *ok not set", what);
                    OPS_CHECK(ops_v5_same(S, r, d), "%s: not glimdd_cgate's result", what);
                    const uint32_t qs[2] = { c, tq };
                    if (op9_reference(S, g, qs, B)) return 1;
                    ops_oracle(S, r, 1, B->v1, B->w1, &t->o, what);
                }
            }
        }
        /* recursion-fix (D309): glimdd_swap(e', a, a) on relabelled inputs e' of e. */
        lgo5_rng_t rng = lgo5_rng(S->seed ^ UINT64_C(0x7377617061) ^ ((uint64_t)st << 40));
        for (int k = 0; k < 4 && !limdd_edge_is_zero(e); k++) {
            const LIMDD_LIM U = op5_random_label_at(S, &rng, 0);
            const LIMDD sn = glimdd_edge_canonical(0, limdd_bundle(glimdd_lim_mul(U, limdd_label(e)), limdd_target(e)));
            ep = limdd_bundle(glimdd_lim_ldiv(U, limdd_label(sn)), limdd_target(e));
            const LIMDD want = glimdd_edge_canonical(0, ep);
            t->relab++;
            t->relab_moved += want != ep;
            for (uint32_t a = 0; a < n; a++) {
                char what[192];
                snprintf(what, sizeof(what), "op9 (%u,%u%s) %s n=%u: swap(%u,%u) of %s relabelled (%d)", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, a, a, sname, k);
                size_t d0[3];
                ops_depths(d0);
                uint64_t c0[3], c1[3];
                ops_v5_own(c0);
                r = glimdd_swap(ep, a, a, n);
                ops_v5_own(c1);
                ops_depths_same(d0, what);
                t->relab_rows++;
                OPS_CHECK(r == want && c1[0] == c0[0] && c1[1] == c0[1] && c1[2] == c0[2],
                          "%s: not the input in skip normal form at level 0 with nothing counted (the input %s that form)", what, want == ep ? "in" : "not in");
                OPS_CHECK(limdd_target(r) == limdd_target(e) && ops_lim_same(exact, limdd_label(r), limdd_label(e)), "%s: not the state's own edge", what);
            }
        }
        OPS_CHECK(limdd_lim_generation() == gen0, "op9 (%u,%u%s) %s n=%u: %s: a collection ran inside the rows", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), n, sname);
    }
    glimdd_gstats_read(&g1);
    t->cgate_miss += g1.cgate_miss - g0.cgate_miss;
    limdd_refs_popptr(3);
    free(B);
    return 0;
}

/* Which of OP9's stops the child's session makes (D299 (a)). */
static int op9_stop_arg;

static int
op9_stop_fn(const lgs_session_t *S)
{
    EVBDD_WGT amp[1u << 5];
    for (uint32_t y = 0; y < (1u << S->n); y++) amp[y] = EVBDD_ONE;
    LIMDD e = glimdd_from_amps(ops_amp_wgt, amp);
    limdd_refs_pushptr(&e);
    static const uint32_t four[4] = { 0, 1, 2, 3 };
    const uint32_t one = 1, zero = 0;
    bool ok = false;
    switch (op9_stop_arg) {
    case 0: (void)glimdd_cgate(e, GATEID_X, four, 4, 4, S->n); break;
    case 1: (void)glimdd_gate(e, GATEID_H, 0, S->n + 1); break;
    case 2: (void)glimdd_gate(e, (uint32_t)num_static_gates, 0, S->n); break;
    case 3: (void)glimdd_cgate(e, GATEID_X, &one, 1, 1, S->n); break;
    case 4: (void)glimdd_gate(e, GATEID_H, S->n, S->n); break;
    case 5: (void)glimdd_swap(e, 0, S->n, S->n); break;
    case 6: (void)glimdd_gate(e, GATEID_Rk(17), 0, S->n); break;
    default: (void)glimdd_cgate_either(e, GATEID_Z, zero, zero, S->n, &ok); break;
    }
    limdd_refs_popptr(1);
    return 0;
}

static int
op9(void)
{
    ops_count_reset();
    static const struct {
        uint32_t n;
        const char *text, *what;
    } stops[8] = {
        { 5, "glimdd: a gate on more than 4 qubits (5 named)", "op9: glimdd_cgate on 4 controls and a target" },
        { 2, "glimdd: a gate call names 3 qubits, and the session has 2", "op9: glimdd_gate with nqubits 3 in a session of 2" },
        { 2, "glimdd: gate id 528 is not a row of the gate table", "op9: glimdd_gate of gate id 528" },
        { 2, "glimdd: a gate names qubit 1 twice", "op9: glimdd_cgate with its control the target" },
        { 2, "glimdd: a gate names qubit 2 of a session of 2 qubits", "op9: glimdd_gate on qubit 2 of 2" },
        { 2, "glimdd: a gate names qubit 2 of a session of 2 qubits", "op9: glimdd_swap of qubit 2 of 2" },
        { 2, "glimdd: gate 33 has no entries on qisq2 weights", "op9: glimdd_gate of R_17 on qisq2" },
        { 2, "glimdd: a gate names qubit 0 twice", "op9: glimdd_cgate_either with its control the target" },
    };
    for (int i = 0; i < 8; i++) {
        const ops_child_t c = { stops[i].n, OPS_GX(0, 2), QISQ2_MAP, op9_stop_fn };
        op9_stop_arg = i;
        if (child_stops(ops_child_session, &c, stops[i].text, stops[i].what)) return 1;
    }
    printf("op9: stops: a gate on 5 qubits, nqubits not the session's, a gate id past the table, a control that is the target (by glimdd_cgate and by"
           " glimdd_cgate_either), a target and a swapped qubit outside the session, R_17 on qisq2, each in a child, exit 1 with its message; %" PRIu64
           " checks, %" PRIu64 " failed\n",
           ops_checks, ops_failed);
    int bad = ops_failed != 0;
    memset(op9_relab_total, 0, sizeof(op9_relab_total));
    for (size_t i = 0; i < OPS_GRID; i++) {
        for (int arm = 0; arm < OPS_ARMS; arm++) {
            ops_count_reset();
            op9_tally_t t;
            memset(&t, 0, sizeof(t));
            for (uint32_t n = 2; n <= 4; n++) {
                if (!ops_arm_runs(arm, ops_grid[i], n)) continue;
                if (ops_arm_session(n, ops_grid[i], arm, op9_session, &t)) return 1;
            }
            if (t.sessions == 0) continue;
            OPS_CHECK(t.swaps > 0 && t.cgate_miss > 0, "op9 (%u,%u%s) %s: %" PRIu64 " swaps, cgate_miss %" PRIu64 ": the controlled X above were not reached",
                      ops_grid[i].k, ops_grid[i].q, ops_grid[i].x ? ",X" : "", ops_arm_names[arm], t.swaps, t.cgate_miss);
            op9_relab_total[arm][0] += t.relab;
            op9_relab_total[arm][1] += t.relab_moved;
            char info[192] = "exact oracle";
            if (arm != OPS_ARM_QISQ2) ops_oracle_info(&t.o, info, sizeof(info));
            printf("op9 (%u,%u%s) %s: %" PRIu64 " sessions, %" PRIu64 " states; %" PRIu64 " swaps as three controlled X (%" PRIu64 " root labels in the middle one), %" PRIu64
                   " of a qubit with itself; %" PRIu64 " rows of glimdd_cgate_either; %" PRIu64 " swaps of a qubit with itself on %" PRIu64
                   " relabelled inputs; %" PRIu64 " results through the oracle; counts info: cgate_miss %" PRIu64 ", %" PRIu64 " relabelled inputs not in skip normal form"
                   "; %s; %" PRIu64 " checks, %" PRIu64 " failed\n",
                   ops_grid[i].k, ops_grid[i].q, ops_grid[i].x ? ",X" : "", ops_arm_names[arm], t.sessions, t.states, t.swaps, t.roots, t.same, t.either, t.relab_rows,
                   t.relab, t.o.rows, t.cgate_miss, t.relab_moved, info, ops_checks, ops_failed);
            bad += ops_failed != 0;
        }
    }
    /* recursion-fix (D309): over the groups of each arm, some relabelled input was not in skip normal form, so the swaps of a
     * qubit with itself were asked to normalise it. */
    ops_count_reset();
    for (int arm = 0; arm < OPS_ARMS; arm++)
        OPS_CHECK(op9_relab_total[arm][1] > 0, "op9 %s: none of the %" PRIu64 " relabelled inputs was out of skip normal form", ops_arm_names[arm],
                  op9_relab_total[arm][0]);
    printf("op9: relabelled inputs over the groups, per arm (qisq2, complex, complex+L2): %" PRIu64 ", %" PRIu64 ", %" PRIu64 "; counts info: not in skip normal"
           " form %" PRIu64 ", %" PRIu64 ", %" PRIu64 "; %" PRIu64 " checks, %" PRIu64 " failed\n",
           op9_relab_total[0][0], op9_relab_total[1][0], op9_relab_total[2][0], op9_relab_total[0][1], op9_relab_total[1][1], op9_relab_total[2][1], ops_checks,
           ops_failed);
    bad += ops_failed != 0;
    return bad != 0;
}

/* ======================================================================================================
 * OP10 (steps V1 to V5; design 6.1, 1.3): the literal rows, each in a session of its own. At V1 the Y row,
 * which asserts the note's cor:member (iii): Y is -i Z X in (0,2,X), the scalar -i included, and no label
 * of (0,3,X), (0,2) or (0,1,X). V2's rows and V3's (op10_v3) are described before their code below: V3's are
 * the T and CCZ rows whole through glimdd_phase_gate (cor:member (i), cor:gate-root, rem:gate-cost), the rz
 * row and the hoisting row (no statement of the note); V4's is the var row (exa:var-top), run with V3's; V5's
 * the crz row (cor:member (ii), cor:gate-root). From V5 every row applies its gate through the dispatch (T, rz and
 * H by glimdd_gate, CCZ by glimdd_cgate, V2's rows by ops_v5_gate, crz by its two phases), and the T, CCZ, rz,
 * var and V2's rows also by their earlier entries, the same edge on qisq2 and counts on floats (D301).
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
    uint32_t calls = 0;
    r = ops_v5_gate(S, e, gate, qs, false, &calls); /* V5: through the dispatch (D298) */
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
    /* V5 (D301): V2's root-label path gives the dispatch's edge on qisq2 and its counts on floats. */
    OPS_CHECK(ops_v5_same(S, ops_apply(e, gate, L, nl), r), "%s: the dispatch and the root-label path differ", what);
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

/*
 * OP10's rows of step V3, a session each (so that the operation cache is empty at its start), on every arm a row
 * runs on (qisq2 where q divides 8, complex, complex with L2):
 *   T      (cor:member (i); in its root half cor:gate-root and rem:gate-cost) T by its gate id, through
 *          glimdd_phase_gate, on qubit 1 of the pinned Clifford state: in (0,8,X) and (0,8) a root label, with
 *          no MakeEdge call on any worker, no node, the target and the per-level counts kept, and the edge V2's
 *          root-label path gives (by handle on qisq2; on floats the target and the label by ops_lim_same); in
 *          (0,4,X) and (0,2) the recursion: gate_root unchanged, diag_miss and the MakeEdge calls at least 1, the
 *          MakeEdge calls and the nodes added printed (design 1.3's model: 2 and 2 in both).
 *   CCZ    (cor:member (i); in its root half cor:gate-root) CCZ on |+++> through glimdd_phase_gate: in (2,2,X) a
 *          root label as above; in (1,2,X) the recursion, with one node, at level 0: stored (1,0,0).
 *   rz     (design 2.8, and 1.3's row; no statement of the note) rz(2 pi 3/16) on qubit 1 of the pinned Clifford state
 *          by its gate id, GATEID_Rz, as DG on its gate-id code with the dynamic gate's own entries and no scale
 *          first, in (0,4,X), (1,4) and (0,8,X), on floats only (GATEID_Rz refuses qisq2): gate_root unchanged,
 *          diag_miss at least 1.
 *   hoist  (design 6.8's cost row of the hoisting, on lem:hoist's inner labels; no statement of the note) T on
 *          qubit 1 in (0,4,X) of 16 edges (D_i A, t): (A, t) a Clifford+T state of 9 gates at n = 3, D_i =
 *          lambda_i D(d_i) X^(x_i) with random digits on {0} and {2}, a random X-part on qubits 0 and 2, and
 *          lambda_i = w_8^(p_i) on qisq2, 1 on floats. SG takes all of D_i out, so the cache meets one inner
 *          edge per X-part on qubit 1: diag_miss at least 1 in the first call and at most 8 in the other 15
 *          together (design 6.8; the model: 2, then 0; with nothing hoisted 29, with no cache hit 2 a call).
 * Every row keeps the calling worker's refs stacks' depths, and its result goes through the dense comparison and
 * the canonicity oracle. Counts that follow the lossy cache or the workers' interleaving (MakeEdge calls, misses)
 * are printed after "counts info:"; the nodes a recursive half adds, which are canonical, after "canonical:" (D312).
 */
enum { OP10V3_T, OP10V3_CCZ, OP10V3_RZ, OP10V3_HOIST, OP10V3_VAR, OP10V3_CRZ };

typedef struct {
    int row;
    ops_group_t g;
    bool root; /* a root label in this group; else the recursion */
} op10v3_case_t;

typedef struct {
    const op10v3_case_t *c;
    ops_oracle_t *o;
    uint64_t *roots, *recs;
    char *info;  /* what a recursive half printed, appended */
    char *canon; /* recursion-fix (D312): what it printed that is canonical, appended */
} op10v3_ctx_t;

#define OP10V3_INFO 600

static void
op10v3_info(const op10v3_ctx_t *C, const char *fmt, ...) __attribute__((format(printf, 2, 3)));

/* Appends to the row's counts info. */
static void
op10v3_info(const op10v3_ctx_t *C, const char *fmt, ...)
{
    const size_t len = strlen(C->info);
    if (len + 1 >= OP10V3_INFO) return;
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(C->info + len, OP10V3_INFO - len, fmt, ap);
    va_end(ap);
}

static void
op10v3_canon(const op10v3_ctx_t *C, const char *fmt, ...) __attribute__((format(printf, 2, 3)));

/* Appends to the row's canonical counts (recursion-fix, D312): the nodes a recursive half adds and a result's counts, which
 * must be equal across runs and worker counts, printed before "counts info:". */
static void
op10v3_canon(const op10v3_ctx_t *C, const char *fmt, ...)
{
    const size_t len = strlen(C->canon);
    if (len + 1 >= OP10V3_INFO) return;
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(C->canon + len, OP10V3_INFO - len, fmt, ap);
    va_end(ap);
}

/* T, CCZ and rz rows. */
static int
op10v3_session(const lgs_session_t *S)
{
    const op10v3_ctx_t *C = (const op10v3_ctx_t *)S->ctx;
    const int row = C->c->row;
    static const char *const names[] = { "T", "CCZ", "rz" };
    char what[128];
    snprintf(what, sizeof(what), "op10 %s row (%u,%u%s) %s", names[row], S->k, S->q, S->x ? ",X" : "", ops_arm_of(S));
    const bool exact = S->backend == QISQ2_MAP;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    op10_input(S, row == OP10V3_CCZ ? OP10_CCZ : OP10_T, B);
    LIMDD e = exact ? glimdd_from_amps(ops_amp_wgt, B->w0) : glimdd_from_amps(ops_amp_cx, B->v0);
    LIMDD r = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    limdd_refs_pushptr(&r);

    static const uint32_t qs_one[1] = { 1 }, qs_ccz[3] = { 0, 1, 2 };
    const lgo5_gate_t *gate = lgo5_gate_named(row == OP10V3_T ? "t" : row == OP10V3_CCZ ? "ccz" : "rz(16,3)");
    const uint32_t *qs = row == OP10V3_CCZ ? qs_ccz : qs_one;
    uint32_t m = 0, j = 0;
    if (row != OP10V3_RZ) test_assert(glimdd_gateid_phase(row == OP10V3_T ? GATEID_T : GATEID_Z, &m, &j));
    const uint32_t rz_id = row == OP10V3_RZ ? GATEID_Rz(2.0 * M_PI * 3.0 / 16.0) : 0;

    const uint64_t gen0 = limdd_lim_generation();
    size_t st0[OPS_MAX_N], qu0[OPS_MAX_N], st1[OPS_MAX_N], qu1[OPS_MAX_N];
    ops_counts(e, S->n, st0, qu0);
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0;
    ops_counters(&me0, &gr0);
    glimdd_gstats_t g0, g1;
    memset(&g0, 0, sizeof(g0));
    memset(&g1, 0, sizeof(g1));
    glimdd_gstats_read(&g0);
    size_t d0[3];
    ops_depths(d0);
    const size_t nodes0 = limdd_node_table_count();
    /* V5: through the dispatch, T and rz by glimdd_gate, CCZ by glimdd_cgate with two controls (D298). */
    if (row == OP10V3_RZ) r = glimdd_gate(e, rz_id, 1, S->n);
    else if (row == OP10V3_T) r = glimdd_gate(e, GATEID_T, 1, S->n);
    else r = glimdd_cgate(e, GATEID_Z, qs, 2, 2, S->n);
    const size_t nodes1 = limdd_node_table_count();
    ops_depths_same(d0, what);
    glimdd_gstats_read(&g1);
    ops_counters(&me1, &gr1);
    ops_counts(r, S->n, st1, qu1);

    if (C->c->root) {
        (*C->roots)++;
        OPS_CHECK(me1 == me0 && nodes1 == nodes0, "%s: %" PRIu64 " MakeEdge calls and %zu nodes for a root label", what, me1 - me0, nodes1 - nodes0);
        OPS_CHECK(gr1 - gr0 == 1 && g1.diag_miss == g0.diag_miss, "%s: gate_root counted %" PRIu64 ", diag_miss %" PRIu64, what, gr1 - gr0,
                  g1.diag_miss - g0.diag_miss);
        OPS_CHECK(limdd_target(r) == limdd_target(e) && ops_counts_eq(st0, qu0, st1, qu1), "%s: the target or the per-level counts changed", what);
        /* The edge of V2's path, glimdd_apply_label on GL's label. */
        limdd_gate_desc_t d;
        memset(&d, 0, sizeof(d));
        d.kind = LIMDD_GATE_PHASE;
        d.nq = gate->nq;
        for (uint32_t i = 0; i < gate->nq; i++) d.qubits[i] = qs[i];
        d.m = m;
        d.j = j;
        const LIMDD_LIM L = glimdd_gate_label(&d);
        OPS_CHECK(L != 0, "%s: GL says no label", what);
        if (L != 0) {
            const LIMDD rl = glimdd_apply_label(e, L);
            OPS_CHECK(exact ? rl == r : limdd_target(rl) == limdd_target(r) && ops_lim_same(false, limdd_label(rl), limdd_label(r)),
                      "%s: not the edge of the root-label path", what);
        }
    } else {
        (*C->recs)++;
        OPS_CHECK(gr1 == gr0, "%s: gate_root counted %" PRIu64 " for a gate outside the group", what, gr1 - gr0);
        OPS_CHECK(g1.diag_miss > g0.diag_miss && me1 > me0, "%s: diag_miss %" PRIu64 " and %" PRIu64 " MakeEdge calls: the recursion did not run", what,
                  g1.diag_miss - g0.diag_miss, me1 - me0);
        op10v3_info(C, "%s(%u,%u%s) %s %" PRIu64 " MakeEdge calls", C->info[0] ? ", " : "", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), me1 - me0);
        op10v3_canon(C, "%s(%u,%u%s) %s %zu nodes added", C->canon[0] ? ", " : "", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), nodes1 - nodes0);
        if (row == OP10V3_CCZ) {
            bool one = st1[0] == 1;
            for (uint32_t i = 1; i < S->n; i++) one = one && st1[i] == 0;
            OPS_CHECK(one, "%s: not one node, at level 0", what);
        }
    }
    /* V5 (D301): V3's entry, glimdd_phase_gate or DG on the gate-id code, gives the dispatch's edge on qisq2 and its counts on floats. */
    {
        const LIMDD d = row == OP10V3_RZ ? glimdd_edge_canonical(0, RUN(glimdd_diag_task, e, glimdd_qlist(qs, 1), glimdd_dcode_gateid(rz_id)))
                                         : glimdd_phase_gate(e, qs, gate->nq, m, j);
        OPS_CHECK(ops_v5_same(S, d, r), "%s: the dispatch and V3's entry differ", what);
    }
    const uint64_t N = UINT64_C(1) << S->n;
    memcpy(B->v1, B->v0, (size_t)N * sizeof(lgo_cx));
    test_assert(lgo5_apply_cx(gate, qs, S->n, B->v1));
    if (exact) {
        memcpy(B->w1, B->w0, (size_t)N * sizeof(EVBDD_WGT));
        test_assert(lgo5_apply_wgt(gate, qs, S->n, B->w1));
    }
    ops_oracle(S, r, 1, B->v1, B->w1, C->o, what);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the row", what);
    limdd_refs_popptr(2);
    free(B);
    return 0;
}

/* The hoisting row. */
static int
op10v3_hoist_session(const lgs_session_t *S)
{
    const op10v3_ctx_t *C = (const op10v3_ctx_t *)S->ctx;
    char what[128];
    snprintf(what, sizeof(what), "op10 hoisting row (%u,%u%s) %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S));
    const bool exact = S->backend == QISQ2_MAP;
    const uint32_t n = S->n;
    const uint64_t N = UINT64_C(1) << n;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    LIMDD e = limdd_zero_edge(), ei = limdd_zero_edge(), r = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    limdd_refs_pushptr(&ei);
    limdd_refs_pushptr(&r);
    test_assert(ops_state(S, LGO5_ST_CLIFT1, B, &e));
    const LIMDD_LIM A = limdd_label(e);
    const LIMDD_TARG t = limdd_target(e);
    const lgo5_gate_t *tg = lgo5_gate_named("t");
    const uint32_t q1 = 1;
    uint32_t m = 0, j = 0;
    test_assert(glimdd_gateid_phase(GATEID_T, &m, &j));
    lgo5_rng_t rng = lgo5_rng(S->seed ^ UINT64_C(0x686f697374));
    uint64_t miss[16];
    const uint64_t gen0 = limdd_lim_generation();
    for (int i = 0; i < 16; i++) {
        /* D_i: digits on {0} and {2} (0 meaning none), a flip on each of qubits 0 and 2 or not, the scalar. */
        uint64_t key[2];
        glimdd_dig_t dig[2];
        uint32_t nd = 0;
        for (uint32_t a = 0; a < 2; a++) {
            const uint32_t v = lgo5_below(&rng, S->q);
            if (v == 0) continue;
            glimdd_set_t s;
            memset(&s, 0, sizeof(s));
            s.r = 1;
            s.a[0] = (uint8_t)(2 * a);
            key[nd] = glimdd_set_skey(&s);
            dig[nd] = (glimdd_dig_t)v;
            nd++;
        }
        glimdd_xmask_t x;
        memset(&x, 0, sizeof(x));
        if (lgo5_below(&rng, 2)) glimdd_xmask_flip(&x, 0);
        if (lgo5_below(&rng, 2)) glimdd_xmask_flip(&x, 2);
        const uint32_t p = lgo5_below(&rng, 8);
        const LIMDD_LIM D = glimdd_lim_make(&x, nd, key, dig, exact ? lgo5_omega8_wgt(p) : EVBDD_ONE);
        const LIMDD_LIM DA = glimdd_lim_mul(D, A);
        test_assert(DA != LIMDD_LIM_ZERO);
        ei = limdd_bundle(DA, t);
        /* The input's amplitudes are its dense reference; T on qubit 1 of them is the result's. */
        ops_amps(ei, n, B->w0);
        for (uint64_t y = 0; y < N; y++) {
            const complex_t c = weight_as_complex(B->w0[y]);
            B->v0[y] = lgo_c((double)c.r, (double)c.i);
        }
        memcpy(B->v1, B->v0, (size_t)N * sizeof(lgo_cx));
        test_assert(lgo5_apply_cx(tg, &q1, n, B->v1));
        if (exact) {
            memcpy(B->w1, B->w0, (size_t)N * sizeof(EVBDD_WGT));
            test_assert(lgo5_apply_wgt(tg, &q1, n, B->w1));
        }
        glimdd_gstats_t g0, g1;
        memset(&g0, 0, sizeof(g0));
        memset(&g1, 0, sizeof(g1));
        size_t d0[3];
        ops_depths(d0);
        glimdd_gstats_read(&g0);
        r = glimdd_gate(ei, GATEID_T, q1, S->n);
        glimdd_gstats_read(&g1);
        ops_depths_same(d0, what);
        miss[i] = g1.diag_miss - g0.diag_miss;
        ops_oracle(S, r, 1, B->v1, B->w1, C->o, what);
    }
    uint64_t later = 0;
    for (int i = 1; i < 16; i++) later += miss[i];
    OPS_CHECK(miss[0] >= 1 && later <= 8, "%s: diag_miss %" PRIu64 " in the first call and %" PRIu64 " in the other 15 (wanted >= 1 and <= 8)", what,
              miss[0], later);
    op10v3_info(C, "%s(%u,%u%s) %s misses %" PRIu64 " then %" PRIu64, C->info[0] ? ", " : "", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), miss[0], later);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the row", what);
    (*C->recs)++;
    limdd_refs_popptr(3);
    free(B);
    return 0;
}

/*
 * OP10's var row (step V4; the note's exa:var-top; design 1.3's row of CZ_02 then H, and 2.3's DG2, whose rule CG2 shares), a
 * session on each arm of (1,4,X): CZ on qubits 0 and 2 of |+++> is the leaf edge whose label is the digit 2 = q/2 on {0, 2}
 * (asserted), then H on qubit 2 by V4's stand-in (ops_cg_apply). SG takes nothing out of that label (the digit's set holds
 * qubit 2 and the scalar is 1), so inner keeps the digit and var = 0, above the gate's qubit. The result, sqrt 2 (|0>|+>|0> +
 * |1>|+>|1>), has a node at level 0 (stored(0) = 1, asserted), which a var read below qubit 0 gets wrong (6.7's
 * var_no_inner_top: in Debug the cofactors' level assert, in Release a wrong state). No root label counted, gate_miss at least
 * 1, the refs depths kept, then the dense comparison and the canonicity oracle; the misses and MakeEdge calls after "counts info:",
 * the result's per-level counts, which are canonical, after "canonical:" (D312).
 */
static int
op10_var_session(const lgs_session_t *S)
{
    const op10v3_ctx_t *C = (const op10v3_ctx_t *)S->ctx;
    char what[128];
    snprintf(what, sizeof(what), "op10 var row (%u,%u%s) %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S));
    const bool exact = S->backend == QISQ2_MAP;
    const uint64_t N = UINT64_C(1) << S->n;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    for (uint64_t y = 0; y < N; y++) {
        const bool minus = (y & 1) != 0 && ((y >> 2) & 1) != 0;
        B->v0[y] = lgo_c(minus ? -1 : 1, 0);
        B->w0[y] = minus ? EVBDD_MIN_ONE : EVBDD_ONE;
    }
    LIMDD e = exact ? glimdd_from_amps(ops_amp_wgt, B->w0) : glimdd_from_amps(ops_amp_cx, B->v0);
    LIMDD r = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    limdd_refs_pushptr(&r);
    const uint32_t m02 = 5;
    OPS_CHECK(limdd_target(e) == LIMDD_TERMINAL && ops_lim_same(exact, limdd_label(e), op10_label(1, &m02, S->q / 2, glimdd_lim_weight(limdd_label(e)))),
              "%s: CZ_02 |+++> is not the leaf edge with the digit q/2 on {0, 2}", what);
    const lgo5_gate_t *h = lgo5_gate_named("h");
    const uint32_t q2 = 2;
    const uint64_t gen0 = limdd_lim_generation();
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0;
    ops_counters(&me0, &gr0);
    glimdd_gstats_t g0, g1;
    memset(&g0, 0, sizeof(g0));
    memset(&g1, 0, sizeof(g1));
    glimdd_gstats_read(&g0);
    size_t d0[3];
    ops_depths(d0);
    r = glimdd_gate(e, GATEID_H, q2, S->n);
    ops_depths_same(d0, what);
    glimdd_gstats_read(&g1);
    ops_counters(&me1, &gr1);
    (*C->recs)++;
    OPS_CHECK(gr1 == gr0, "%s: gate_root counted %" PRIu64 " for a gate outside the group", what, gr1 - gr0);
    OPS_CHECK(g1.gate_miss > g0.gate_miss, "%s: gate_miss %" PRIu64 ": the recursion did not run", what, g1.gate_miss - g0.gate_miss);
    size_t st1[OPS_MAX_N], qu1[OPS_MAX_N];
    ops_counts(r, S->n, st1, qu1);
    OPS_CHECK(st1[0] == 1, "%s: no node at level 0 (stored(0) = %zu): var was not 0", what, st1[0]);
    /* V5 (D301): V4's entry, the recursion at a target, gives the dispatch's edge on qisq2 and its counts on floats. */
    OPS_CHECK(ops_v5_same(S, ops_cg_apply(e, h, q2), r), "%s: the dispatch and V4's entry differ", what);
    char cs[96];
    ops_counts_str(st1, qu1, S->n, cs, sizeof(cs));
    op10v3_info(C, "%s(%u,%u%s) %s gate_miss %" PRIu64 ", %" PRIu64 " MakeEdge calls", C->info[0] ? ", " : "", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S),
                g1.gate_miss - g0.gate_miss, me1 - me0);
    op10v3_canon(C, "%s(%u,%u%s) %s result %s", C->canon[0] ? ", " : "", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), cs);
    memcpy(B->v1, B->v0, (size_t)N * sizeof(lgo_cx));
    test_assert(lgo5_apply_cx(h, &q2, S->n, B->v1));
    if (exact) {
        memcpy(B->w1, B->w0, (size_t)N * sizeof(EVBDD_WGT));
        test_assert(lgo5_apply_wgt(h, &q2, S->n, B->w1));
    }
    ops_oracle(S, r, 1, B->v1, B->w1, C->o, what);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the row", what);
    limdd_refs_popptr(2);
    free(B);
    return 0;
}

/*
 * OP10's crz row (step V5; the note's cor:member (ii) and cor:gate-root; design 1.3's row, amended), a session on each arm:
 * crz through the dispatch, its two phases by glimdd_phase_gate (ops_v5_crz, D300), on qubits (0, 1) of the pinned Clifford
 * state (the T row's): crz(2 pi) in (0,2,X) and (0,2), whose phases are Z on the control and the identity, and crz(4 pi)
 * in (0,1) (the case's q = 1), both phases the identity. Two root labels at k = 0, so MakeEdge is called on no worker,
 * no node is made, and the target and the per-level counts are kept; then the dense comparison and the canonicity oracle.
 * 6.7's crz_k0_recurses (crz a label only at k >= 1, design 1.1's row before the amendment, taken for crz as a whole)
 * makes both phases recurse and fails it.
 */
static int
op10_crz_session(const lgs_session_t *S)
{
    const op10v3_ctx_t *C = (const op10v3_ctx_t *)S->ctx;
    const uint32_t j = S->q == 1 ? 2 : 1;
    char what[128];
    snprintf(what, sizeof(what), "op10 crz row (%u,%u%s) %s: crz(%u pi)", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), 2 * j);
    const bool exact = S->backend == QISQ2_MAP;
    const uint64_t N = UINT64_C(1) << S->n;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    op10_input(S, OP10_T, B);
    LIMDD e = exact ? glimdd_from_amps(ops_amp_wgt, B->w0) : glimdd_from_amps(ops_amp_cx, B->v0);
    LIMDD r = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    limdd_refs_pushptr(&r);
    lgo5_gate_t crz;
    memset(&crz, 0, sizeof(crz));
    crz.name = "crz";
    crz.kind = LGO5_CRZ;
    crz.nq = 2;
    crz.m = 1;
    crz.j = j;
    crz.exact = true;
    static const uint32_t qs[2] = { 0, 1 };
    const uint64_t gen0 = limdd_lim_generation();
    size_t st0[OPS_MAX_N], qu0[OPS_MAX_N], st1[OPS_MAX_N], qu1[OPS_MAX_N];
    ops_counts(e, S->n, st0, qu0);
    uint64_t me0 = 0, gr0 = 0, me1 = 0, gr1 = 0;
    ops_counters(&me0, &gr0);
    size_t d0[3];
    ops_depths(d0);
    const size_t nodes0 = limdd_node_table_count();
    uint32_t calls = 0;
    r = ops_v5_gate(S, e, &crz, qs, false, &calls);
    const size_t nodes1 = limdd_node_table_count();
    ops_depths_same(d0, what);
    ops_counters(&me1, &gr1);
    ops_counts(r, S->n, st1, qu1);
    (*C->roots)++;
    OPS_CHECK(gr1 - gr0 == 2 && me1 == me0 && nodes1 == nodes0, "%s: %" PRIu64 " root labels, %" PRIu64 " MakeEdge calls, %zu nodes; wanted 2, 0 and 0", what,
              gr1 - gr0, me1 - me0, nodes1 - nodes0);
    OPS_CHECK(limdd_target(r) == limdd_target(e) && ops_counts_eq(st0, qu0, st1, qu1), "%s: the target or the per-level counts changed", what);
    memcpy(B->v1, B->v0, (size_t)N * sizeof(lgo_cx));
    test_assert(lgo5_apply_cx(&crz, qs, S->n, B->v1));
    if (exact) {
        memcpy(B->w1, B->w0, (size_t)N * sizeof(EVBDD_WGT));
        test_assert(lgo5_apply_wgt(&crz, qs, S->n, B->w1));
    }
    ops_oracle(S, r, calls, B->v1, B->w1, C->o, what);
    OPS_CHECK(limdd_lim_generation() == gen0, "%s: a collection ran inside the row", what);
    limdd_refs_popptr(2);
    free(B);
    return 0;
}

/* The cases of one of V3's rows on every arm it runs on; its line. */
static int
op10v3_row(const op10v3_case_t *cases, size_t ncases, const char *text)
{
    ops_count_reset();
    ops_oracle_t o;
    memset(&o, 0, sizeof(o));
    uint64_t roots = 0, recs = 0, sessions = 0;
    char info[OP10V3_INFO] = "", canon[OP10V3_INFO] = "";
    for (size_t i = 0; i < ncases; i++) {
        const int row = cases[i].row;
        const uint32_t n = 3;
        for (int arm = 0; arm < OPS_ARMS; arm++) {
            if (!ops_arm_runs(arm, cases[i].g, n) || (row == OP10V3_RZ && arm == OPS_ARM_QISQ2)) continue;
            op10v3_ctx_t C = { &cases[i], &o, &roots, &recs, info, canon };
            if (ops_arm_session(n, cases[i].g, arm,
                                row == OP10V3_HOIST ? op10v3_hoist_session
                                : row == OP10V3_VAR ? op10_var_session
                                : row == OP10V3_CRZ ? op10_crz_session
                                                    : op10v3_session,
                                &C))
                return 1;
            sessions++;
        }
    }
    char finfo[192];
    ops_oracle_info(&o, finfo, sizeof(finfo));
    printf("op10: %s; %" PRIu64 " sessions: %" PRIu64 " root labels, %" PRIu64 " recursive; canonical: %s; counts info: %s; %s; %" PRIu64 " checks, %" PRIu64
           " failed\n",
           text, sessions, roots, recs, canon[0] ? canon : "none", info[0] ? info : "none", finfo, ops_checks, ops_failed);
    return ops_failed != 0;
}

/* Step V3's rows of OP10. */
static int
op10_v3(void)
{
    int bad = 0;
    static const op10v3_case_t t_cases[] = {
        { OP10V3_T, OPS_GX(0, 8), true }, { OP10V3_T, OPS_GD(0, 8), true }, { OP10V3_T, OPS_GX(0, 4), false }, { OP10V3_T, OPS_GD(0, 2), false },
    };
    bad += op10v3_row(t_cases, sizeof(t_cases) / sizeof(t_cases[0]),
                      "T row through glimdd_phase_gate (cor:member (i), cor:gate-root, rem:gate-cost): a root label in (0,8,X) and (0,8), with"
                      " neither a node made nor a call of MakeEdge, its target kept and V2's edge; the recursion in (0,4,X) and (0,2), gate_root unchanged");
    static const op10v3_case_t c_cases[] = {
        { OP10V3_CCZ, OPS_GX(2, 2), true },
        { OP10V3_CCZ, OPS_GX(1, 2), false },
    };
    bad += op10v3_row(c_cases, sizeof(c_cases) / sizeof(c_cases[0]),
                      "CCZ row through glimdd_phase_gate (cor:member (i), cor:gate-root): a root label in (2,2,X); in (1,2,X) the recursion, one node"
                      " at level 0");
    static const op10v3_case_t r_cases[] = {
        { OP10V3_RZ, OPS_GX(0, 4), false },
        { OP10V3_RZ, OPS_GD(1, 4), false },
        { OP10V3_RZ, OPS_GX(0, 8), false },
    };
    bad += op10v3_row(r_cases, sizeof(r_cases) / sizeof(r_cases[0]),
                      "rz row: GATEID_Rz at the angle 2 pi 3/16 as DG on its gate-id code, no scale first, on the pinned Clifford state's qubit 1, in (0,4,X),"
                      " (1,4) and (0,8,X) on floats");
    static const op10v3_case_t h_cases[] = { { OP10V3_HOIST, OPS_GX(0, 4), false } };
    bad += op10v3_row(h_cases, 1,
                      "hoisting row: in (0,4,X), T applied to qubit 1 of 16 edges (D_i A, t), D_i on qubits 0 and 2: diag_miss >= 1 in the first call, <= 8 in"
                      " the other 15");
    /* V4's row. */
    static const op10v3_case_t v_cases[] = { { OP10V3_VAR, OPS_GX(1, 4), false } };
    bad += op10v3_row(v_cases, 1,
                      "var row (exa:var-top): CZ_02 |+++> in (1,4,X), the leaf edge with the digit 2 on {0, 2}, then H on qubit 2 by the recursion at a target:"
                      " var = 0, a node at level 0");
    /* V5's row. */
    static const op10v3_case_t z_cases[] = { { OP10V3_CRZ, OPS_GX(0, 2), true }, { OP10V3_CRZ, OPS_GD(0, 2), true }, { OP10V3_CRZ, OPS_GD(0, 1), true } };
    bad += op10v3_row(z_cases, sizeof(z_cases) / sizeof(z_cases[0]),
                      "crz row (cor:member (ii), cor:gate-root): crz(2 pi) in (0,2,X) and (0,2), crz(4 pi) in (0,1), on qubits (0, 1) of the pinned Clifford state"
                      " through the dispatch: two root labels at k = 0, MakeEdge called nowhere, no node made, the target kept");
    return bad != 0;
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
    bad += op10_v3();
    return bad != 0;
}

/* ======================================================================================================
 * OP11 (steps V3 to V5; design 6.1): the refs stacks' depths are unchanged by every operation (limdd_refs_depths
 * of qsylvan_limdd_gc.h). Asserts no statement of the note. At V3: in every group of design 6.2's grid, n = 1 to
 * 4, each arm, every corpus state, every diagonal gate of the catalogue at its first placement and with that
 * placement's qubits reversed, through V3's stand-in for the dispatch (on floats rz by its gate id too), and
 * glimdd_project on every qubit to both bits; and at V4 the one-qubit gates that are not diagonal on the first and the
 * last qubit by V4's stand-in, glimdd_restrict on every qubit to both bits, and glimdd_plus of the state with itself and
 * with its negative in both orders (the third a hit of the second's entry, PL4): the calling worker's depths are the same
 * after each operation as before it, and every worker's depths (read in a TOGETHER task, through atomics) are the same
 * after the state's operations as before them, so that a push left on a worker that ran a stolen half shows too. At V5
 * also every gate of the catalogue through the dispatch at its first placement and that placement reversed (by a gate id
 * too on floats where the gate has such a row), glimdd_swap in both orders and glimdd_cgate_either with its control above
 * and below the target. The rows of op3, op4, op5, op9, op10 and op13 read the calling worker's depths around each of
 * their operations as well.
 * ====================================================================================================== */

typedef struct {
    uint64_t sessions, states, ops, workers_read;
} op11_tally_t;

static int
op11_session(const lgs_session_t *S)
{
    op11_tally_t *const t = (op11_tally_t *)S->ctx;
    const bool exact = S->backend == QISQ2_MAP;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    t->sessions++;
    const unsigned workers = lace_workers();
    for (int st = 0; st < LGO5_STATES; st++) {
        if (!ops_state(S, (lgo5_state_t)st, B, &e)) continue;
        t->states++;
        char what[160];
        snprintf(what, sizeof(what), "op11 (%u,%u%s) %s n=%u: %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), S->n, lgo5_state_name((lgo5_state_t)st));
        size_t a0[OPS_DEPTH_WORKERS][3], a1[OPS_DEPTH_WORKERS][3];
        memset(a0, 0, sizeof(a0));
        memset(a1, 0, sizeof(a1));
        const uint32_t w0 = ops_all_depths(a0);
        for (uint32_t i = 0; i < LGO5_GATES; i++) {
            const lgo5_gate_t *gate = lgo5_gate(i);
            if (!ops_is_diag(gate) || gate->nq > S->n || (exact && !gate->exact)) continue;
            uint32_t qs[2][4];
            memset(qs, 0, sizeof(qs));
            test_assert(op1_first_placement(qs[0], gate->nq, S->n) == 0);
            for (uint32_t k = 0; k < gate->nq; k++) qs[1][k] = qs[0][gate->nq - 1 - k];
            for (int p = 0; p < (gate->nq > 1 ? 2 : 1); p++) {
                for (int byid = 0; byid < (gate->kind == LGO5_RZ && !exact ? 2 : 1); byid++) {
                    size_t d0[3];
                    ops_depths(d0);
                    uint32_t roots = 0, g = 0;
                    (void)ops_diag_apply(e, gate, qs[p], byid != 0, &roots, &g);
                    ops_depths_same(d0, what);
                    t->ops++;
                }
            }
        }
        for (uint32_t a = 0; a < S->n; a++) {
            for (int b = 0; b < 2; b++) {
                size_t d0[3];
                ops_depths(d0);
                (void)glimdd_project(e, a, b);
                ops_depths_same(d0, what);
                t->ops++;
            }
        }
        /* V4: the one-qubit gates that are not diagonal on the first and the last qubit, the restrictions, and plus. */
        for (uint32_t i = 0; i < LGO5_GATES; i++) {
            const lgo5_gate_t *gate = lgo5_gate(i);
            if (!ops_is_cu1(gate) || (exact && !gate->exact)) continue;
            for (uint32_t tq = 0; tq < S->n; tq += (S->n > 1 ? S->n - 1 : 1)) {
                size_t d0[3];
                ops_depths(d0);
                (void)ops_cg_apply(e, gate, tq);
                ops_depths_same(d0, what);
                t->ops++;
            }
        }
        for (uint32_t a = 0; a < S->n; a++) {
            for (int b = 0; b < 2; b++) {
                size_t d0[3];
                ops_depths(d0);
                (void)glimdd_restrict(e, a, b);
                ops_depths_same(d0, what);
                t->ops++;
            }
        }
        {
            const LIMDD m = limdd_refs_push(glimdd_scale(e, EVBDD_MIN_ONE));
            const LIMDD pair[3][2] = { { e, e }, { e, m }, { m, e } };
            for (int k = 0; k < 3; k++) {
                size_t d0[3];
                ops_depths(d0);
                (void)glimdd_plus(pair[k][0], pair[k][1]);
                ops_depths_same(d0, what);
                t->ops++;
            }
            limdd_refs_pop(1);
        }
        /* V5: every gate of the catalogue through the dispatch at its first placement and that placement reversed (by a
         * gate id too on floats where the gate has such a row), glimdd_swap in both orders and glimdd_cgate_either with its
         * control above and below the target. */
        for (uint32_t i = 0; i < LGO5_GATES; i++) {
            const lgo5_gate_t *gate = lgo5_gate(i);
            if (gate->nq > S->n || (exact && !gate->exact)) continue;
            uint32_t qs[2][4];
            memset(qs, 0, sizeof(qs));
            test_assert(op1_first_placement(qs[0], gate->nq, S->n) == 0);
            for (uint32_t k = 0; k < gate->nq; k++) qs[1][k] = qs[0][gate->nq - 1 - k];
            for (int p = 0; p < (gate->nq > 1 ? 2 : 1); p++) {
                for (int byid = 0; byid < (!exact && ops_v5_has_byid(gate) ? 2 : 1); byid++) {
                    size_t d0[3];
                    ops_depths(d0);
                    uint32_t calls = 0;
                    (void)ops_v5_gate(S, e, gate, qs[p], byid != 0, &calls);
                    ops_depths_same(d0, what);
                    t->ops++;
                }
            }
        }
        if (S->n > 1) {
            const uint32_t last = S->n - 1, zero = 0;
            for (int k = 0; k < 4; k++) {
                size_t d0[3];
                ops_depths(d0);
                bool ok = false;
                if (k == 0) (void)glimdd_swap(e, 0, last, S->n);
                else if (k == 1) (void)glimdd_swap(e, last, 0, S->n);
                else if (k == 2) (void)glimdd_cgate_either(e, GATEID_X, zero, last, S->n, &ok);
                else (void)glimdd_cgate_either(e, GATEID_X, last, zero, S->n, &ok);
                ops_depths_same(d0, what);
                t->ops++;
            }
        }
        const uint32_t w1 = ops_all_depths(a1);
        t->workers_read += w1;
        OPS_CHECK(w0 == workers && w1 == workers, "%s: %u and %u of %u workers read their depths", what, w0, w1, workers);
        OPS_CHECK(memcmp(a0, a1, sizeof(a0)) == 0, "%s: a worker's refs stacks' depths moved over the state's operations", what);
    }
    limdd_refs_popptr(1);
    free(B);
    return 0;
}

static int
op11(void)
{
    int bad = 0;
    /* The rows of the parts run before this one (op3, op5's project rows, op10's V3 rows) read the depths too. */
    ops_count_reset();
    const uint64_t before = ops_depth_ops, moved = ops_depth_moved;
    OPS_CHECK(moved == 0, "op11: %" PRIu64 " operations of the parts before it moved the calling worker's refs depths", moved);
    printf("op11: the parts run before it read the calling worker's refs depths around %" PRIu64 " operations, %" PRIu64 " of which moved them; %" PRIu64
           " checks, %" PRIu64 " failed\n",
           before, moved, ops_checks, ops_failed);
    bad += ops_failed != 0;
    for (size_t i = 0; i < OPS_GRID; i++) {
        for (int arm = 0; arm < OPS_ARMS; arm++) {
            ops_count_reset();
            op11_tally_t t;
            memset(&t, 0, sizeof(t));
            for (uint32_t n = 1; n <= 4; n++) {
                if (!ops_arm_runs(arm, ops_grid[i], n)) continue;
                if (ops_arm_session(n, ops_grid[i], arm, op11_session, &t)) return 1;
            }
            if (t.sessions == 0) continue;
            printf("op11 (%u,%u%s) %s: %" PRIu64 " sessions, %" PRIu64 " states; %" PRIu64 " operations with the calling worker's refs depths kept, every"
                   " worker's depths kept over each state's operations; %" PRIu64 " checks, %" PRIu64 " failed\n",
                   ops_grid[i].k, ops_grid[i].q, ops_grid[i].x ? ",X" : "", ops_arm_names[arm], t.sessions, t.states, t.ops, ops_checks, ops_failed);
            bad += ops_failed != 0;
        }
    }
    return bad != 0;
}

/* ======================================================================================================
 * OP12 (step V5, extended at V6; design 6.1, 6.8; review-final U1; D303): coverage, the reach of every path. Asserts no
 * statement of the note. As M3's CA11 for its counters, on rows of its own: in every group of design 6.2's grid at n = 4,
 * each arm, every corpus state, the kinds of rows OP2 to OP5 have at V5, each once: every gate of the catalogue through
 * the dispatch at its first placement and that placement reversed (by a gate id too on floats where the gate has such a
 * row), glimdd_project and glimdd_restrict on the first and the last qubit to both bits, and glimdd_plus of the state and
 * the state before it; and (V6) a sample of the state by glimdd_sample with every coin 0.5, its probability by
 * glimdd_sample_prob and a measurement of qubit 0 by glimdd_measure with the coin 0.5. M5's counters are read before each
 * session's quit and summed, apart for the groups with X (the X-family) and those without (the diagonal family). Every
 * counter of glimdd_gstats_t must be nonzero over both families (samples, which only glimdd_sample counts, since V6), and
 * hoist, diag_miss, gate_miss, cgate_miss and below in each; a counter that reads 0 fails the part by its name. The sums
 * follow the lossy cache and the interleaving: printed after "counts info:".
 * ====================================================================================================== */

/* The sums of M5's counters over OP12's sessions: [0] the diagonal family, [1] the X-family. */
static glimdd_gstats_t op12_sum[2];

static int
op12_session(const lgs_session_t *S)
{
    const bool exact = S->backend == QISQ2_MAP;
    ops_bufs_t *B = (ops_bufs_t *)calloc(1, sizeof(ops_bufs_t));
    test_assert(B != NULL);
    LIMDD e = limdd_zero_edge(), prev = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    limdd_refs_pushptr(&prev);
    for (int st = 0; st < LGO5_STATES; st++) {
        if (!ops_state(S, (lgo5_state_t)st, B, &e)) continue;
        for (uint32_t i = 0; i < LGO5_GATES; i++) {
            const lgo5_gate_t *gate = lgo5_gate(i);
            if (gate->nq > S->n || (exact && !gate->exact)) continue;
            uint32_t qs[2][4];
            memset(qs, 0, sizeof(qs));
            test_assert(op1_first_placement(qs[0], gate->nq, S->n) == 0);
            for (uint32_t k = 0; k < gate->nq; k++) qs[1][k] = qs[0][gate->nq - 1 - k];
            for (int p = 0; p < (gate->nq > 1 ? 2 : 1); p++) {
                for (int byid = 0; byid < (!exact && ops_v5_has_byid(gate) ? 2 : 1); byid++) {
                    uint32_t calls = 0;
                    (void)ops_v5_gate(S, e, gate, qs[p], byid != 0, &calls);
                }
            }
        }
        const uint32_t ends[2] = { 0, S->n - 1 };
        for (int a = 0; a < 2; a++) {
            for (int b = 0; b < 2; b++) {
                (void)glimdd_project(e, ends[a], b);
                (void)glimdd_restrict(e, ends[a], b);
            }
        }
        (void)glimdd_plus(e, prev);
        /* V6: a sample, its probability and a measurement */
        double coins[64 * LIMDD_PAULI_WORDS];
        memset(coins, 0, sizeof(coins));
        for (uint32_t j = 0; j < S->n; j++) coins[j] = 0.5;
        bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
        glimdd_sample(e, coins, bits);
        (void)glimdd_sample_prob(e, bits);
        int outcome = 0;
        double prob = 0;
        (void)glimdd_measure(e, 0, 0.5, &outcome, &prob);
        prev = e;
    }
    glimdd_gstats_t g;
    memset(&g, 0, sizeof(g));
    glimdd_gstats_read(&g);
#define OP12_ADD(f) op12_sum[S->x ? 1 : 0].f += g.f;
    GLIMDD_GSTATS_FIELDS(OP12_ADD)
#undef OP12_ADD
    limdd_refs_popptr(2);
    free(B);
    return 0;
}

static int
op12(void)
{
    ops_count_reset();
    memset(op12_sum, 0, sizeof(op12_sum));
    uint32_t sessions = 0;
    for (size_t i = 0; i < OPS_GRID; i++) {
        for (int arm = 0; arm < OPS_ARMS; arm++) {
            if (!ops_arm_runs(arm, ops_grid[i], 4)) continue;
            if (ops_arm_session(4, ops_grid[i], arm, op12_session, NULL)) return 1;
            sessions++;
        }
    }
    static const char *const fam[2] = { "diagonal family", "X-family" };
    char sums[2][512];
    for (int f = 0; f < 2; f++) {
        size_t len = 0;
        sums[f][0] = '\0';
#define OP12_STR(fl) len += (size_t)snprintf(sums[f] + len, len < sizeof(sums[f]) ? sizeof(sums[f]) - len : 0, "%s%s %" PRIu64, len ? ", " : "", #fl, op12_sum[f].fl);
        GLIMDD_GSTATS_FIELDS(OP12_STR)
#undef OP12_STR
    }
    /* Every counter over both families (V6: samples too); hoist, diag_miss, gate_miss, cgate_miss and below in each. */
#define OP12_ALL(fl) OPS_CHECK(op12_sum[0].fl + op12_sum[1].fl > 0, "op12: the counter %s reads 0 over every family: its path was reached by no row", #fl);
    GLIMDD_GSTATS_FIELDS(OP12_ALL)
#undef OP12_ALL
    for (int f = 0; f < 2; f++) {
        OPS_CHECK(op12_sum[f].hoist > 0, "op12: the counter hoist reads 0 in the %s", fam[f]);
        OPS_CHECK(op12_sum[f].diag_miss > 0, "op12: the counter diag_miss reads 0 in the %s", fam[f]);
        OPS_CHECK(op12_sum[f].gate_miss > 0, "op12: the counter gate_miss reads 0 in the %s", fam[f]);
        OPS_CHECK(op12_sum[f].cgate_miss > 0, "op12: the counter cgate_miss reads 0 in the %s", fam[f]);
        OPS_CHECK(op12_sum[f].below > 0, "op12: the counter below reads 0 in the %s", fam[f]);
    }
    printf("op12: %u sessions at n = 4 (every group of the grid, each arm): every counter of glimdd_gstats_t nonzero over both families, and"
           " hoist, diag_miss, gate_miss, cgate_miss and below in each; counts info: diagonal family (%s), X-family (%s); %" PRIu64 " checks, %" PRIu64 " failed\n",
           sessions, sums[0], sums[1], ops_checks, ops_failed);
    return ops_failed != 0;
}

/* ======================================================================================================
 * OP13 (step V5; design 6.1; D304): gates on qubits at and above 64, where an X-part's second word and the larger entries
 * of a qubit list are used: builds with LIMDD_PAULI_WORDS = 2 only. Asserts the note's lem:recurse, by the amplitudes of its
 * recursive gates' results (no canonicity oracle, so no other statement).
 *   On |0^128> by glimdd_basis_state in (0,1), (0,2,X), (0,4,X) and (0,8,X), on qisq2 and on complex weights, the ten
 *   gates h(100), h(70), x(127), t(100), cz(70,100), cx(100 -> 3) (its control below its target), ch(70 -> 127), y(70),
 *   swap(3,127) and C^2(R_8)(3,70,127), in that order, each through the dispatch; after each, the 16 amplitudes over
 *   the qubits 3, 70, 100 and 127 (the others 0) against the dense 4-qubit reference, and two amplitudes with qubit 65
 *   set, which must be 0. Then the same in a session of its own with the test hook at every task entry (every = 1, set
 *   between the gates and back to 0 after each), the state on the refs; there only amplitudes are compared, and the pass
 *   must have collected (the generation moved); how often is printed after "counts info:".
 * ====================================================================================================== */

#if LIMDD_PAULI_WORDS == 2
/* The four qubits OP13's gates act on, as the dense reference's qubits 0 to 3. */
static const uint32_t op13_qubit[4] = { 3, 70, 100, 127 };

static const struct {
    const char *name;
    uint32_t nq, qs[3];
} op13_steps[10] = {
    { "h", 1, { 100, 0, 0 } },   { "h", 1, { 70, 0, 0 } },     { "x", 1, { 127, 0, 0 } },  { "t", 1, { 100, 0, 0 } },  { "cz", 2, { 70, 100, 0 } },
    { "cx", 2, { 100, 3, 0 } },  { "ch", 2, { 70, 127, 0 } },  { "y", 1, { 70, 0, 0 } },   { "swap", 2, { 3, 127, 0 } }, { "ccp(8,1)", 3, { 3, 70, 127 } },
};

typedef struct {
    bool hook;
    uint64_t gates, collections;
} op13_ctx_t;

/* The amplitude of e at the basis state with the four qubits set as the bits of y, and qubit 65 if extra; on qisq2 too as a double. */
static lgo_cx
op13_amp(LIMDD e, uint32_t y, bool extra)
{
    bool bits[64 * LIMDD_PAULI_WORDS] = { 0 };
    for (int k = 0; k < 4; k++) bits[op13_qubit[k]] = (y >> k) & 1;
    if (extra) bits[65] = true;
    const complex_t c = weight_as_complex(limdd_eval(e, bits, 128));
    return lgo_c((double)c.r, (double)c.i);
}

static int
op13_session(const lgs_session_t *S)
{
    op13_ctx_t *const C = (op13_ctx_t *)S->ctx;
    bool zeros[64 * LIMDD_PAULI_WORDS] = { 0 };
    LIMDD e = glimdd_basis_state(zeros);
    limdd_refs_pushptr(&e);
    lgo_cx v[16];
    for (int y = 0; y < 16; y++) v[y] = lgo_c(y == 0 ? 1 : 0, 0);
    const uint64_t gen0 = limdd_lim_generation();
    for (int i = 0; i < 10; i++) {
        const lgo5_gate_t *g = lgo5_gate_named(op13_steps[i].name);
        test_assert(g != NULL && g->nq == op13_steps[i].nq);
        uint32_t local[3] = { 0, 0, 0 };
        for (uint32_t k = 0; k < g->nq; k++)
            for (uint32_t a = 0; a < 4; a++)
                if (op13_qubit[a] == op13_steps[i].qs[k]) local[k] = a;
        char at[32], what[160];
        op1_placement_str(op13_steps[i].qs, g->nq, at, sizeof(at));
        snprintf(what, sizeof(what), "op13 (%u,%u%s) %s n=128%s: %s on %s", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S), C->hook ? " with the hook" : "", g->name, at);
        size_t d0[3];
        ops_depths(d0);
        uint32_t calls = 0;
        /* The word is written between operations only, and each write handed to every worker (handoff_all; D82 (c), D271). */
        if (C->hook) {
            glimdd_gates_gc_line.every = 1;
            handoff_all();
        }
        const LIMDD r = ops_v5_gate(S, e, g, op13_steps[i].qs, false, &calls);
        if (C->hook) {
            handoff_all();
            glimdd_gates_gc_line.every = 0;
            handoff_all();
        }
        ops_depths_same(d0, what);
        e = r;
        C->gates++;
        test_assert(lgo5_apply_cx(g, local, 4, v));
        double worst = 0;
        for (uint32_t y = 0; y < 16; y++) worst = fmax(worst, lgo_cabs(lgo_csub(op13_amp(e, y, false), v[y])));
        const double extra = fmax(lgo_cabs(op13_amp(e, 0, true)), lgo_cabs(op13_amp(e, 15, true)));
        OPS_CHECK(worst <= 1e-9 && extra == 0, "%s: an amplitude lies %.3g from the dense reference, or one with qubit 65 set is %.3g", what, worst, extra);
    }
    const uint64_t moved = limdd_lim_generation() - gen0;
    C->collections += moved;
    if (C->hook) OPS_CHECK(moved > 0, "op13 (%u,%u%s) %s with the hook: no collection ran", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S));
    else OPS_CHECK(moved == 0, "op13 (%u,%u%s) %s: a collection ran", S->k, S->q, S->x ? ",X" : "", ops_arm_of(S));
    limdd_refs_popptr(1);
    return 0;
}
#endif

static int
op13(void)
{
#if LIMDD_PAULI_WORDS == 2
    static const ops_group_t groups[4] = { OPS_GD(0, 1), OPS_GX(0, 2), OPS_GX(0, 4), OPS_GX(0, 8) };
    int bad = 0;
    for (int hook = 0; hook < 2; hook++) {
        ops_count_reset();
        op13_ctx_t C;
        memset(&C, 0, sizeof(C));
        C.hook = hook != 0;
        uint32_t sessions = 0;
        for (int i = 0; i < 4; i++) {
            for (int b = 0; b < 2; b++) {
                if (ops_session(128, groups[i], b == 0 ? QISQ2_MAP : COMP_HASHMAP, op13_session, &C)) return 1;
                sessions++;
            }
        }
        printf("op13: n = 128 in (0,1), (0,2,X), (0,4,X) and (0,8,X), on qisq2 and complex, %s: %u sessions, %" PRIu64 " gates on the qubits 3, 70, 100 and 127"
               " through the dispatch, each checked on 16 amplitudes and two with qubit 65 set; counts info: %" PRIu64 " collections; %" PRIu64 " checks, %" PRIu64
               " failed\n",
               hook ? "the test hook at every task entry" : "no collection", sessions, C.gates, C.collections, ops_checks, ops_failed);
        bad += ops_failed != 0;
    }
    return bad != 0;
#else
    printf("op13: not run here: this build has one word of 64 qubits (LIMDD_PAULI_WORDS = 1), and design 6.1's OP13 is for builds with two\n");
    return 0;
#endif
}

/* V7 (D322 (b), (d)): the part of this name, if GLIMDD_TEST_PARTS names it, with its name noted for OP8's summary while it runs. */
static int
ops_run(const char *name, int (*fn)(void))
{
    if (!lgs_part(name)) return 0;
    test_assert(ops_nsummary < OPS_SUMMARY_PARTS);
    ops_part_now = ops_nsummary++;
    ops_summary[ops_part_now].name = name;
    const int rc = fn();
    ops_part_now = -1;
    return rc;
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_ops")) return 1;
    if (ops_run("op1", op1)) return 1;
    if (ops_run("op0", op0)) return 1;
    if (ops_run("op2", op2)) return 1;
    if (ops_run("op3", op3)) return 1;
    if (ops_run("op4", op4)) return 1;
    if (ops_run("op6", op6)) return 1;
    if (ops_run("op7", op7)) return 1;
    if (ops_run("op5", op5)) return 1;
    if (ops_run("opf", opf)) return 1;
    if (ops_run("op9", op9)) return 1;
    if (ops_run("op10", op10)) return 1;
    if (ops_run("op11", op11)) return 1;
    if (ops_run("op12", op12)) return 1;
    if (ops_run("op13", op13)) return 1;
    if (ops_run("op8", op8)) return 1;
    printf("test_limdd_gen_ops: parts OP0 to OP13 (OP13 in W = 2 builds) and OPF of design 6.1, steps V1 to V7\n");
    return 0;
}
