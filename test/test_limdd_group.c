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
 * The label group interface (qsylvan_limdd_group.h), through its slow path.
 *
 * The shared layer -- makenode, limdd_eval, the L2 factor, scale_real, the
 * collector and limdd_fprintdot -- calls the Pauli group's functions directly
 * when the session's group is limdd_group_pauli, and the group's table
 * otherwise. A session run under a copy of that table, at another address,
 * therefore takes every slow path with the same functions behind it, and must
 * compute exactly what a Pauli session computes. Each of its SHARED entries
 * counts its calls here, so a path that bypassed the table, or a table entry
 * that no path reaches, shows.
 *
 * Every session starts from nothing (Lace, Sylvan, the weight table), so that
 * on one worker two sessions doing the same thing hand out the same indices:
 * the root edge, every amplitude's weight index and the dot text must then
 * agree to the bit, under exact weights, under complex ones and under L2
 * normalisation, with collections and a weight-table remap along the way. On
 * four workers the indices depend on the schedule, and the counts and values
 * must agree. The first session also sets the canonical form's policy, whose
 * per-worker work counter the four-worker sessions must then remake, and
 * every session must find that counter zeroed at its start and count its own
 * work into it. Last, under ADAPTIVE, every session must start from the
 * interval the policy set, not from the one a rebuild of an earlier session
 * tuned (limdd_canon_new_session).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include <lace.h>
#include <sylvan.h>

#include "qsylvan.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_group.h"
#include "qsylvan_limdd_inspect.h"
#include "qsylvan_limdd_ops.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"
#include "test_assert.h"

#define NQ      8
#define NB      (1u << NQ)
#define NGATES  400

/* --- the shadow group: the Pauli group's functions, counted --------------- */

enum {
    H_INIT, H_QUIT, H_GC_CLEAR, H_GC_MARK_LIM, H_GC_MARK_STAB, H_GC_SWEEP,
    H_GC_REMAP, H_GC_REHASH, H_GC_WANTED, H_GC_FLOORS, H_WEIGHT, H_WITH_WEIGHT,
    H_PHASE, H_FPRINT, H_APPLY_BASIS, H_TRIVIAL, NHOOKS
};
static const char *hook_name[NHOOKS] = {
    "init", "quit", "gc_clear", "gc_mark_lim", "gc_mark_stab", "gc_sweep",
    "gc_remap_weights", "gc_rehash", "gc_wanted", "gc_floors", "weight", "with_weight",
    "phase", "fprint", "apply_basis", "trivially_trivial"
};
static _Atomic(uint64_t) calls[NHOOKS];

#define P limdd_group_pauli
static void s_init(size_t n, size_t b, size_t l, size_t s)
{ calls[H_INIT]++; P.init(n, b, l, s); }
static void s_quit(void)                 { calls[H_QUIT]++; P.quit(); }
static void s_gc_clear(void)             { calls[H_GC_CLEAR]++; P.gc_clear(); }
static void s_gc_mark_lim(LIMDD_LIM l)   { calls[H_GC_MARK_LIM]++; P.gc_mark_lim(l); }
static void s_gc_mark_stab(uint64_t s)   { calls[H_GC_MARK_STAB]++; P.gc_mark_stab(s); }
static void s_gc_sweep(void)             { calls[H_GC_SWEEP]++; P.gc_sweep(); }
static size_t s_gc_remap(void)           { calls[H_GC_REMAP]++; return P.gc_remap_weights(); }
static void s_gc_rehash(void)            { calls[H_GC_REHASH]++; P.gc_rehash(); }
static bool s_gc_wanted(void)            { calls[H_GC_WANTED]++; return P.gc_wanted(); }
static void s_gc_floors(void)            { calls[H_GC_FLOORS]++; P.gc_floors(); }
static EVBDD_WGT s_weight(LIMDD_LIM l)   { calls[H_WEIGHT]++; return P.weight(l); }
static LIMDD_LIM s_with_weight(LIMDD_LIM l, EVBDD_WGT w)
{ calls[H_WITH_WEIGHT]++; return P.with_weight(l, w); }
static EVBDD_WGT s_phase(uint32_t j)     { calls[H_PHASE]++; return P.phase(j); }
static void s_fprint(FILE *f, LIMDD_LIM l) { calls[H_FPRINT]++; P.fprint(f, l); }
static uint32_t s_apply_basis(LIMDD_LIM l, uint32_t level, uint64_t *bits)
{ calls[H_APPLY_BASIS]++; return P.apply_basis(l, level, bits); }
static bool s_trivial(uint32_t var, LIMDD lo, LIMDD hi)
{ calls[H_TRIVIAL]++; return P.trivially_trivial(var, lo, hi); }
#undef P

static limdd_group_t shadow;

static void
make_shadow(void)
{
    shadow = limdd_group_pauli;
    shadow.name              = "pauli-shadow";
    shadow.init              = s_init;
    shadow.quit              = s_quit;
    shadow.gc_clear          = s_gc_clear;
    shadow.gc_mark_lim       = s_gc_mark_lim;
    shadow.gc_mark_stab      = s_gc_mark_stab;
    shadow.gc_sweep          = s_gc_sweep;
    shadow.gc_remap_weights  = s_gc_remap;
    shadow.gc_rehash         = s_gc_rehash;
    shadow.gc_wanted         = s_gc_wanted;
    shadow.gc_floors         = s_gc_floors;
    shadow.weight            = s_weight;
    shadow.with_weight       = s_with_weight;
    shadow.phase             = s_phase;
    shadow.fprint            = s_fprint;
    shadow.apply_basis       = s_apply_basis;
    shadow.trivially_trivial = s_trivial;
}

/* --- one session ---------------------------------------------------------- */

typedef struct {
    LIMDD     root;
    size_t    nodes, total_quasi;
    size_t    stored[NQ], quasi[NQ];
    size_t    lims, words, cells, nodes_in_table;
    EVBDD_WGT amp[NB];
    complex_t val[NB];
    uint64_t  collections, dot_hash;
    size_t    dot_len;
} outcome_t;

static const limdd_group_t *session_group;
static bool session_l2;
static outcome_t *session_out;

static uint64_t rng;
static uint64_t
rnd(void)
{
    rng ^= rng << 13;
    rng ^= rng >> 7;
    rng ^= rng << 17;
    return rng;
}

/* FNV-1a over what limdd_fprintdot writes, which draws every label. */
static int
dot_fingerprint(LIMDD e, uint64_t *hash, size_t *len)
{
    FILE *f = tmpfile();
    test_assert(f != NULL);
    limdd_fprintdot(f, e, NQ);
    rewind(f);
    uint64_t h = UINT64_C(1469598103934665603);
    size_t n = 0;
    for (int c; (c = fgetc(f)) != EOF; n++) h = (h ^ (uint64_t)(unsigned char)c) * UINT64_C(1099511628211);
    fclose(f);
    *hash = h;
    *len = n;
    return 0;
}

/* The canonical form's work counter, summed over the lines of the workers
 * Lace runs. */
static uint64_t
canon_work(void)
{
    uint64_t work = 0;
    for (unsigned w = 0; w < (unsigned)lace_workers(); w++) work += limdd_canon_counters[w].n;
    return work;
}

TASK_0(int, session)
{
    outcome_t *out = session_out;
    memset(out, 0, sizeof(*out));

    /* The canonical form's policy, set once, in the first session, which runs
     * on one worker: its work counter is then made for one worker, and the
     * four-worker sessions after Lace restarts must make it again
     * (limdd_canon_new_session), or their workers count past its end, which
     * the sums below read and an ASan build reports. ALWAYS is the default,
     * so every session computes what it computes without it. */
    static bool policy_set = false;
    if (!policy_set) {
        limdd_set_canon_policy(LIMDD_CANON_ALWAYS, 0);
        policy_set = true;
    }

    /* Small tables, which the circuit fills between collections; the weight
     * table is run_session's, and so is why the L2 session has more LIMs. */
    limdd_nodes_init_with(session_group, NQ, 1LL << 14, 1LL << 14,
                          session_l2 ? 1LL << 17 : 1LL << 15, 1LL << 14);
    limdd_set_l2(session_l2);
    test_assert(limdd_group == session_group);
    test_assert(limdd_group_is_pauli() == (session_group == &limdd_group_pauli));

    /* The session counts from zero: its start zeroed what the sessions before
     * it counted (limdd_canon_new_session), on as many workers as they ran or
     * on more, so that the sum after its gates is its own work alone. */
    test_assert(limdd_canon_counters != NULL);
    test_assert(canon_work() == 0);

    LIMDD e = limdd_all_zero_state(NQ);
    limdd_protect(&e);
    rng = UINT64_C(0x2545F4914F6CDD1D);
    static const uint32_t one[] = { GATEID_H, GATEID_S, GATEID_T, GATEID_X, GATEID_Y,
                                    GATEID_Z, GATEID_Tdag, GATEID_Sdag, GATEID_H, GATEID_T };
    for (int g = 0; g < NGATES; g++) {
        const unsigned dice = (unsigned)(rnd() % 13);
        if (dice < 10) {
            e = limdd_gate(e, one[dice], (uint32_t)(rnd() % NQ), NQ);
        } else {
            const uint32_t c = (uint32_t)(rnd() % NQ);
            uint32_t t = (uint32_t)(rnd() % (NQ - 1));
            if (t >= c) t++;
            bool ok = false;
            e = limdd_cgate_either(e, dice == 10 ? GATEID_Z : GATEID_X, c, t, NQ, &ok);
            test_assert(ok);
        }
        if (limdd_gc_wanted() || g % 40 == 39) {
            CALL(limdd_gc);
            out->collections++;
        }
    }

    /* Every makeedge of this session was counted, on the line of the worker
     * that ran it. */
    test_assert(canon_work() > 0);

    out->root  = e;
    out->nodes = limdd_countnodes(e);
    out->total_quasi = limdd_quasi_counts(e, out->stored, out->quasi, NQ);
    out->lims  = limdd_lim_table_count();
    out->words = limdd_pauli_table_count();
    out->cells = limdd_stab_table_count();
    out->nodes_in_table = limdd_node_table_count();
    bool bits[NQ];
    for (unsigned y = 0; y < NB; y++) {
        for (unsigned k = 0; k < NQ; k++) bits[k] = (y >> k) & 1u;
        out->amp[y] = limdd_eval(e, bits, NQ);
        out->val[y] = weight_as_complex(out->amp[y]);
    }
    if (dot_fingerprint(e, &out->dot_hash, &out->dot_len)) return 1;

    limdd_unprotect(&e);
    limdd_set_l2(false);
    limdd_nodes_quit();
    test_assert(limdd_group == &limdd_group_pauli);
    return 0;
}

static int
run_session(const limdd_group_t *group, int workers, int backend, bool l2, outcome_t *out)
{
    session_group = group;
    session_l2 = l2;
    session_out = out;
    lace_start(workers, 0);
    sylvan_set_sizes(1LL << 16, 1LL << 16, 1LL << 16, 1LL << 16);
    sylvan_init_package();
    /* Through the simulator's initialiser, for the gate table. On one worker a
     * weight table small enough that collections remap it. On more, each
     * worker counts its weights in batches, so the count the collector reads
     * runs behind, and the table can fill before it is asked; these sessions
     * get room, and the remap is the one-worker sessions' to show.
     *
     * A whole gate must fit in what the collector leaves free: it is asked
     * between gates only, keeps a quarter of the weight table free less the
     * about 1,000 weights its count can run behind (limdd_gc_table_wants),
     * and looks at the LIM table every 16th time. Under L2 one gate of this
     * circuit (gate 359) mints 6,400 to 6,700 weights and about 7,100 LIMs,
     * on every platform measured, against the 3,097 a 2^14 weight table
     * guarantees.
     * Whether it fitted then depended on where the earlier collections fell,
     * so on the float rounding (FMA contraction, libm's hypot): it did with
     * Apple's clang and libm, and not with -ffp-contract=off or on Linux. The
     * L2 session therefore gets 2^16 weights (15,385 guaranteed) and 2^17
     * LIMs, and still remaps its weights. The exact and complex sessions mint
     * at most 2,624 and 1,938 weights in one gate. */
    const long long wgt = workers == 1 ? (l2 ? 1LL << 16 : 1LL << 14) : 1LL << 18;
    qsylvan_init_simulator(wgt, wgt, -1, backend, NORM_LOW);
    const int res = RUN(session);
    sylvan_quit();
    lace_stop();
    return res;
}

static bool
same_values(const outcome_t *a, const outcome_t *b)
{
    for (unsigned y = 0; y < NB; y++)
        if (a->val[y].r != b->val[y].r || a->val[y].i != b->val[y].i) return false;
    return true;
}

/* Counts and values; on more than one worker a collection can come a gate
 * earlier or later, since the weight table's count is per worker until it
 * is flushed, but the diagram is the same. */
static int
same_counts(const outcome_t *a, const outcome_t *b, int workers, const char *what)
{
    if (a->nodes != b->nodes || a->total_quasi != b->total_quasi ||
        memcmp(a->stored, b->stored, sizeof(a->stored)) != 0 ||
        memcmp(a->quasi, b->quasi, sizeof(a->quasi)) != 0 ||
        (workers == 1 && a->collections != b->collections)) {
        fprintf(stderr, "%s: %zu nodes, %zu quasi, %llu collections under the Pauli group; "
                        "%zu, %zu, %llu under its copy\n", what,
                a->nodes, a->total_quasi, (unsigned long long)a->collections,
                b->nodes, b->total_quasi, (unsigned long long)b->collections);
        return 1;
    }
    if (!same_values(a, b)) {
        fprintf(stderr, "%s: the amplitudes differ\n", what);
        return 1;
    }
    return 0;
}

static int
compare(int workers, int backend, bool l2, const char *what)
{
    static outcome_t a, b;
    for (int h = 0; h < NHOOKS; h++) calls[h] = 0;
    if (run_session(&limdd_group_pauli, workers, backend, l2, &a)) return 1;
    for (int h = 0; h < NHOOKS; h++) {
        if (calls[h] != 0) {
            fprintf(stderr, "%s: the Pauli session called the copy's %s\n", what, hook_name[h]);
            return 1;
        }
    }
    if (run_session(&shadow, workers, backend, l2, &b)) return 1;
    if (same_counts(&a, &b, workers, what)) return 1;

    if (workers == 1) {
        /* One schedule: the same indices, bucket for bucket. */
        if (a.root != b.root || a.lims != b.lims || a.words != b.words || a.cells != b.cells ||
            a.nodes_in_table != b.nodes_in_table || memcmp(a.amp, b.amp, sizeof(a.amp)) != 0 ||
            a.dot_hash != b.dot_hash || a.dot_len != b.dot_len) {
            fprintf(stderr, "%s: one worker, yet the copy's session differs: root %llx / %llx, "
                            "LIMs %zu / %zu, dot %zu / %zu bytes\n", what,
                    (unsigned long long)a.root, (unsigned long long)b.root, a.lims, b.lims,
                    a.dot_len, b.dot_len);
            return 1;
        }
    }

    printf("%s: %zu nodes, %zu quasi, %llu collections; calls through the table:",
           what, a.nodes, a.total_quasi, (unsigned long long)a.collections);
    for (int h = 0; h < NHOOKS; h++)
        printf("%s %s %llu", h % 6 == 0 ? "\n   " : ",", hook_name[h], (unsigned long long)calls[h]);
    printf("\n");
    return 0;
}

/* Each SHARED entry was called through the table in some session. */
static uint64_t total[NHOOKS];

static void
add_calls(void)
{
    for (int h = 0; h < NHOOKS; h++) total[h] += calls[h];
}

/* --- limdd_group_check ---------------------------------------------------- */

/* Run before Lace starts, so the fork copies a single thread. */
static int
check_refuses(void (*breakit)(limdd_group_t *), const char *what)
{
    fflush(stdout);
    fflush(stderr);
    const pid_t pid = fork();
    test_assert(pid >= 0);
    if (pid == 0) {
        if (freopen("/dev/null", "w", stderr) == NULL) _exit(2);   /* its complaint is expected */
        limdd_group_t g = limdd_group_pauli;
        g.name = "broken";
        breakit(&g);
        limdd_group_check(&g);
        _exit(0);
    }
    int status = 0;
    test_assert(waitpid(pid, &status, 0) == pid);
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 1) {
        fprintf(stderr, "limdd_group_check accepted a group with %s\n", what);
        return 1;
    }
    return 0;
}

static void no_sweep(limdd_group_t *g)   { g->gc_sweep = NULL; }
static void no_trivial(limdd_group_t *g) { g->trivially_trivial = NULL; }
static void no_phase(limdd_group_t *g)   { g->phase_order = 0; }

/* --- the ADAPTIVE interval at a session start ----------------------------- */

#define INTERVAL 1000

/* The interval limdd_canon_due() compares the work with, read through it: the
 * least work on line 0 of the counter, the other lines zero, for which a
 * rebuild is due (0 if none is due up to 2^24). The counts are put back. */
static uint64_t
due_interval(void)
{
    const unsigned n = (unsigned)lace_workers();
    uint64_t saved[64];
    if (n == 0 || n > 64) return 0;
    for (unsigned w = 0; w < n; w++) {
        saved[w] = limdd_canon_counters[w].n;
        limdd_canon_counters[w].n = 0;
    }
    uint64_t lo = 0, hi = UINT64_C(1) << 24;
    limdd_canon_counters[0].n = hi;
    const bool due = limdd_canon_due();
    while (due && hi - lo > 1) {
        const uint64_t mid = lo + (hi - lo) / 2;
        limdd_canon_counters[0].n = mid;
        if (limdd_canon_due()) hi = mid; else lo = mid;
    }
    for (unsigned w = 0; w < n; w++) limdd_canon_counters[w].n = saved[w];
    return due ? hi : 0;
}

/* The policy set before the first session, as run_simulation sets it; each
 * session's rebuild retunes the interval (driven here as limdd_canonize
 * brackets one: 100 nodes to 10 halves it, 10 to 10 doubles it), and the
 * next session must start from the policy's again. */
TASK_0(int, interval_sessions)
{
    limdd_set_canon_policy(LIMDD_CANON_ADAPTIVE, INTERVAL);
    test_assert(due_interval() == INTERVAL);

    limdd_nodes_init(NQ, 1LL << 14, 1LL << 14, 1LL << 15, 1LL << 14);
    test_assert(due_interval() == INTERVAL);
    limdd_canon_rebuild_begin(100);
    limdd_canon_rebuild_end(10);
    test_assert(due_interval() == INTERVAL / 2);
    limdd_nodes_quit();

    limdd_nodes_init(NQ, 1LL << 14, 1LL << 14, 1LL << 15, 1LL << 14);
    test_assert(due_interval() == INTERVAL);
    limdd_canon_rebuild_begin(10);
    limdd_canon_rebuild_end(10);
    test_assert(due_interval() == 2 * INTERVAL);
    limdd_nodes_quit();

    limdd_nodes_init(NQ, 1LL << 14, 1LL << 14, 1LL << 15, 1LL << 14);
    test_assert(due_interval() == INTERVAL);
    limdd_nodes_quit();
    return 0;
}

static int
check_interval_restore(void)
{
    lace_start(1, 0);
    sylvan_set_sizes(1LL << 16, 1LL << 16, 1LL << 16, 1LL << 16);
    sylvan_init_package();
    qsylvan_init_simulator(1LL << 14, 1LL << 14, -1, QISQ2_MAP, NORM_LOW);
    const int res = RUN(interval_sessions);
    sylvan_quit();
    lace_stop();
    return res;
}

int
main(void)
{
    /* The Pauli group as the table describes it. */
    test_assert(limdd_group == &limdd_group_pauli && limdd_group_is_pauli());
    test_assert(limdd_group_pauli.spec.k == 0 && limdd_group_pauli.spec.q == 2 &&
                limdd_group_pauli.spec.x);
    test_assert(limdd_group_pauli.phase_order == 4);
    limdd_group_check(&limdd_group_pauli);

    if (check_refuses(no_sweep, "no gc_sweep")) return 1;
    if (check_refuses(no_trivial, "no trivially_trivial")) return 1;
    if (check_refuses(no_phase, "phase order 0")) return 1;
    printf("limdd_group_check refuses a group with a missing entry: ok\n");

    make_shadow();

    if (compare(1, QISQ2_MAP, false, "exact weights, one worker")) return 1;
    add_calls();
    if (compare(1, COMP_HASHMAP, false, "complex weights, one worker")) return 1;
    add_calls();
    if (compare(1, COMP_HASHMAP, true, "complex weights and L2, one worker")) return 1;
    add_calls();
    if (compare(4, QISQ2_MAP, false, "exact weights, four workers")) return 1;
    add_calls();

    for (int h = 0; h < NHOOKS; h++) {
        if (total[h] == 0) {
            fprintf(stderr, "the copy's %s was never called: a path bypasses the table\n",
                    hook_name[h]);
            return 1;
        }
    }
    printf("a copy of the Pauli group computes what the Pauli group does: ok\n");

    /* After the sessions above, which run under ALWAYS. */
    if (check_interval_restore()) return 1;
    printf("every session starts from the ADAPTIVE interval the policy set: ok\n");
    return 0;
}
