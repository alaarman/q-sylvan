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

/*
 * The generalised LIMDD as a label group, qsylvan_glimdd_group.h: the session's limits, its
 * start and end, the collector's entries, and the table of it all.
 */

#include <inttypes.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_gates.h"
#include "qsylvan_glimdd_group.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_r4x.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_glimdd_xstab.h"
#include "qsylvan_limdd_gc.h"

/*
 * The group's table, written between sessions and read by every call through limdd_group,
 * and the codec and the algebra that the next session takes: lines of their own, so that no
 * mutable static of another file shares one with them.
 */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    limdd_group_t    group;
    uint32_t         codec;
    glimdd_algebra_t algebra;
} group_block_t;

_Static_assert(_Alignof(group_block_t) == SYLVAN_SHARING_PAD && sizeof(group_block_t) % SYLVAN_SHARING_PAD == 0,
               "the group's table shares no line");

/* AUTO is not 0, so it is written out. */
static group_block_t block = { .algebra = GLIMDD_ALGEBRA_AUTO };

/*
 * What the last collection left in the three tables, for gc_wanted, as group_pauli.c keeps
 * them. Written only by gc_floors and init, so a collection writes this line and no
 * operation does.
 */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    _Atomic(uint64_t) body, lim, stab;
} floors_t;

_Static_assert(_Alignof(floors_t) == SYLVAN_SHARING_PAD && sizeof(floors_t) % SYLVAN_SHARING_PAD == 0,
               "the floors share no line");

static floors_t floors;

/* --- The session ---------------------------------------------------------- */

/*
 * The least size holds with mmap, the default. With -DSYLVAN_USE_MMAP=OFF sylvan_table.c reads a block of
 * size / 4096 bytes as 64-bit words, which overflows it in any llmsset table below 2^15 buckets, of any
 * user, so that this limit is not what stands between such a build and that.
 */
static void
check_table_size(const char *name, size_t size, uint64_t most)
{
    const uint64_t by_workers = 512 * (uint64_t)lace_workers();
    const uint64_t least = by_workers > 4096 ? by_workers : 4096;
    if (size < least) {
        fprintf(stderr, "sylvan: a glimdd %s table of %zu buckets is below the least size, %" PRIu64 " (4096, and 512 per worker)\n",
                name, size, least);
        exit(1);
    }
    if (size > most) {
        fprintf(stderr, "sylvan: a glimdd %s table of %zu buckets is above the largest size, %" PRIu64 "\n", name, size, most);
        exit(1);
    }
}

/* Where the k0 algebra applies: k = 0 and q in {2, 4, 8}, with or without X. */
static bool
k0_applies(limdd_group_spec_t spec)
{
    return spec.k == 0 && (spec.q == 2 || spec.q == 4 || spec.q == 8);
}

/* The algebra a session of this spec runs, of the one requested, which init has checked: AUTO is K0 wherever it applies. */
static glimdd_algebra_t
resolve_algebra(glimdd_algebra_t requested, limdd_group_spec_t spec)
{
    if (requested == GLIMDD_ALGEBRA_AUTO) return k0_applies(spec) ? GLIMDD_ALGEBRA_K0 : GLIMDD_ALGEBRA_SPARSE;
    return requested;
}

static void
glimdd_init(size_t nqubits, size_t body_tablesize, size_t lim_tablesize, size_t stab_tablesize)
{
    /* limdd_nodes_init_with has installed the group, and limdd_group_check has seen q >= 1. */
    const limdd_group_spec_t spec = limdd_group->spec;

    if (spec.q > (UINT32_C(1) << 16)) {
        fprintf(stderr, "sylvan: glimdd takes q <= 2^16, not q = %u\n", spec.q);
        exit(1);
    }
    const edge_weight_type_t type = sylvan_get_edge_weight_type();
    if (type == WGT_QISQ2) {
        if (8 % spec.q != 0) {
            fprintf(stderr, "sylvan: glimdd on qisq2 weights takes a q that divides 8, not q = %u: "
                            "the powers of w_q are not exact there\n", spec.q);
            exit(1);
        }
    } else if (type != WGT_COMPLEX_128) {
        fprintf(stderr, "sylvan: glimdd takes complex or qisq2 weights\n");
        exit(1);
    }
    check_table_size("body", body_tablesize, UINT64_C(1) << 40);
    check_table_size("LIM", lim_tablesize, LIMDD_LIM_MAX);
    check_table_size("stab", stab_tablesize, UINT64_C(1) << 40);
    if (block.algebra == GLIMDD_ALGEBRA_K0 && !k0_applies(spec)) {
        fprintf(stderr, "sylvan: glimdd's k0 algebra takes k = 0 and q = 2, 4 or 8, not k = %u, q = %u\n",
                spec.k, spec.q);
        exit(1);
    }

    /* The limits on n, k and M_0 are the codec's; a too large n must not wrap on its way there. */
    glimdd_sets_init(nqubits > UINT32_MAX ? UINT32_MAX : (uint32_t)nqubits, spec.k);

    glimdd_label_init(spec.q, spec.x, &glimdd_body_codecs[block.codec], body_tablesize, lim_tablesize, stab_tablesize);
    limdd_lim_float_tol_init();

    /* After both inits: glimdd_sets_init cleared the flag, and glimdd_label_init's memset left SPARSE. */
    glimdd_session.alg = resolve_algebra(block.algebra, spec);
    if (glimdd_session.alg == GLIMDD_ALGEBRA_K0) glimdd_sets_k0_on();

    atomic_store(&floors.body, 0);
    atomic_store(&floors.lim, 0);
    atomic_store(&floors.stab, 0);
    glimdd_set_dual_storage(false);

    /* Milestone M3's part: no cell and no allocation, as the tables must hold IDENTITY and ZERO only. */
    glimdd_canon_session_init();
    /* Milestone M4's part, after it: its session block, for X in the group; no cell, no allocation. */
    glimdd_x_session_init();
    /* Milestone M5's part, after M4's: the gates' test hook off; no cell, no allocation. */
    glimdd_gates_session_init();
}

static void
glimdd_quit(void)
{
    /* Milestone M3's part first: every worker's counter block. */
    glimdd_canon_session_quit();
    /* Then milestone M4's: every worker's X counter block. */
    glimdd_x_session_quit();
    /* Then milestone M5's: every worker's gate counter block. */
    glimdd_gates_session_quit();
    glimdd_label_quit();
    glimdd_sets_quit();
}

/* --- Collection, in M1's order (design 4.3) ---------------------------------- */

#if defined(__SANITIZE_THREAD__)
#define GLIMDD_TSAN 1
#elif defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define GLIMDD_TSAN 1
#endif
#endif

#ifdef GLIMDD_TSAN
/*
 * ThreadSanitizer builds only. TSan sees none of Lace's hand-offs: lace.c is built without it, and Lace's
 * inline parts synchronise by fences, which it does not model. Inside a collection the workers that steal the
 * marking and the rehash read what other workers wrote before (cells, buckets) and what the collector's own
 * worker wrote in the phase before (the remap's weights in LIM buckets, read by the parallel rehash), which
 * Lace orders but no test can mark. So gc_clear and gc_rehash first hand every worker's history to every
 * other: a TOGETHER task in which each worker releases, waits at Lace's barrier, and acquires.
 */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    _Atomic(uint64_t) word;
} tsan_phase_t;

static tsan_phase_t tsan_phase;

/* The argument keeps TOGETHER's variadic part from being empty, a C23 extension that -Wpedantic reports. */
VOID_TASK_1(tsan_phase_task, int, unused)
{
    (void)unused;
    atomic_fetch_add_explicit(&tsan_phase.word, 1, memory_order_release);
    lace_barrier();
    (void)atomic_load_explicit(&tsan_phase.word, memory_order_acquire);
}
#endif

/* Under ThreadSanitizer, every worker's history to every other at a phase of the collection; else nothing. */
static void
tsan_phase_boundary(void)
{
#ifdef GLIMDD_TSAN
    TOGETHER(tsan_phase_task, 0);
#endif
}

static void
glimdd_gc_clear(void)
{
    tsan_phase_boundary();
    /* M2 keeps no labels or handles in globals, so nothing is marked here. */
    llmsset_clear_data(glimdd_session.body);
    llmsset_clear_data(glimdd_session.lim);
    llmsset_clear_data(glimdd_session.stab);
}

static void
glimdd_gc_sweep(void)
{
    /* Nothing lives on the heap: there are no custom hooks and no heap keys. */
}

/* gc_mark_lim is glimdd_lim_mark, gc_mark_stab glimdd_stab_mark and gc_remap_weights glimdd_label_remap_weights. */

static void
rehash_table(llmsset_t table, const char *name)
{
    llmsset_clear_hashes(table);
    if (llmsset_rehash(table) != 0) {
        fprintf(stderr, "sylvan: glimdd %s table could not be rehashed\n", name);
        exit(1);
    }
}

/* After the marks and the weights' remap: each table's hash array over its marked buckets. */
static void
glimdd_gc_rehash(void)
{
    tsan_phase_boundary();
    rehash_table(glimdd_session.body, "body");
    rehash_table(glimdd_session.lim, "LIM");
    rehash_table(glimdd_session.stab, "stab");
}

/* A table's buckets in use, less the 2 that llmsset reserves: a walk of its bitmap, a Lace task. */
static size_t
table_used(llmsset_t table)
{
    const size_t marked = (size_t)llmsset_count_marked(table);
    return marked < 2 ? 0 : marked - 2;
}

static size_t
body_used(void)
{
    return table_used(glimdd_session.body);
}

static size_t
lim_used(void)
{
    return table_used(glimdd_session.lim);
}

static size_t
stab_used(void)
{
    return table_used(glimdd_session.stab);
}

/* Last in a collection: what it left in each table. */
static void
glimdd_gc_floors(void)
{
    atomic_store_explicit(&floors.body, body_used(), memory_order_relaxed);
    atomic_store_explicit(&floors.lim, lim_used(), memory_order_relaxed);
    atomic_store_explicit(&floors.stab, stab_used(), memory_order_relaxed);
}

/*
 * One table, as group_pauli.c asks each of its own: nearly full, and a quarter of what the last
 * collection freed used up again; its occupancy a bound from the regions claimed since then while
 * that bound says under three quarters, else the count.
 */
static bool
table_wants(llmsset_t table, const _Atomic(uint64_t) *floor, size_t (*used)(void))
{
    const uint64_t f = atomic_load_explicit(floor, memory_order_relaxed);
    const uint64_t size = llmsset_get_size(table);
    return limdd_gc_table_wants(limdd_gc_occupancy(f, llmsset_count_regions(table), size, used), size, f);
}

/* Between operations, by every 16th limdd_gc_wanted. */
static bool
glimdd_gc_wanted(void)
{
    return table_wants(glimdd_session.body, &floors.body, body_used) ||
           table_wants(glimdd_session.lim, &floors.lim, lim_used) ||
           table_wants(glimdd_session.stab, &floors.stab, stab_used);
}

void
glimdd_gc_floor_values(uint64_t *body, uint64_t *lim, uint64_t *stab)
{
    *body = atomic_load_explicit(&floors.body, memory_order_relaxed);
    *lim = atomic_load_explicit(&floors.lim, memory_order_relaxed);
    *stab = atomic_load_explicit(&floors.stab, memory_order_relaxed);
}

/* --- The table ---------------------------------------------------------------- */

const limdd_group_t *
glimdd_group(limdd_group_spec_t spec)
{
    limdd_group_t *const g = &block.group;
    assert(limdd_group != g);
    memset(g, 0, sizeof(*g));
    g->name              = "glimdd";
    g->spec              = spec;

    g->init              = glimdd_init;
    g->quit              = glimdd_quit;

    g->gc_clear          = glimdd_gc_clear;
    g->gc_mark_lim       = glimdd_lim_mark;
    g->gc_mark_stab      = glimdd_stab_mark;
    g->gc_sweep          = glimdd_gc_sweep;
    g->gc_remap_weights  = glimdd_label_remap_weights;
    g->gc_rehash         = glimdd_gc_rehash;
    g->gc_wanted         = glimdd_gc_wanted;
    g->gc_floors         = glimdd_gc_floors;

    g->weight            = glimdd_lim_weight;
    g->with_weight       = glimdd_lim_with_weight;
    g->scalar            = glimdd_lim_scalar;
    g->phase_order       = spec.q;
    g->phase             = glimdd_phase;

    g->mul               = glimdd_lim_mul;
    g->inverse           = glimdd_lim_inverse;
    g->ldiv              = glimdd_lim_ldiv;
    g->rdiv              = glimdd_lim_rdiv;
    g->cmp               = glimdd_lim_cmp;
    g->fprint            = glimdd_lim_fprint;

    g->split             = glimdd_lim_split;
    g->flip_at           = spec.x ? glimdd_lim_flip_at : NULL;
    g->ctl_at            = glimdd_lim_ctl_at;
    g->apply_basis       = glimdd_lim_apply_basis;

    /*
     * Milestone M3's rule, stores and R4 without X (qsylvan_glimdd_stab.h, qsylvan_glimdd_canon.h); with X
     * milestone M4's TBX, NodeStab, ST2X and R4X (qsylvan_glimdd_xstab.h, qsylvan_glimdd_r4x.h).
     */
    g->trivially_trivial = spec.x ? glimdd_trivially_trivial_x : glimdd_trivially_trivial_diag;
    g->stab_of_node      = spec.x ? glimdd_stab_of_node_x : glimdd_stab_of_node_diag;
    g->stab_extend       = spec.x ? glimdd_stab_extend_x : glimdd_stab_extend_diag;
    g->min_coset         = spec.x ? glimdd_min_coset_x : glimdd_min_coset_diag;

    g->gate_label        = glimdd_gate_label;
    g->split_gate        = glimdd_split_gate;
    return g;
}

void
glimdd_group_set_codec(uint32_t index)
{
    if (index >= GLIMDD_BODY_CODECS) {
        fprintf(stderr, "sylvan: glimdd has %d body codecs, and no codec %u\n", GLIMDD_BODY_CODECS, index);
        exit(1);
    }
    block.codec = index;
}

void
glimdd_set_algebra(glimdd_algebra_t a)
{
    if (a != GLIMDD_ALGEBRA_SPARSE && a != GLIMDD_ALGEBRA_K0 && a != GLIMDD_ALGEBRA_AUTO) {
        fprintf(stderr, "sylvan: glimdd has no algebra %d\n", (int)a);
        exit(1);
    }
    block.algebra = a;
}

const char *
glimdd_algebra_name(glimdd_algebra_t a)
{
    switch (a) {
    case GLIMDD_ALGEBRA_SPARSE: return "sparse";
    case GLIMDD_ALGEBRA_K0:     return "k0";
    case GLIMDD_ALGEBRA_AUTO:   return "auto";
    }
    return "?";
}

void
glimdd_algebra_force(glimdd_algebra_t a)
{
    if (a == GLIMDD_ALGEBRA_K0) {
        glimdd_sets_k0_on();
    } else if (a == GLIMDD_ALGEBRA_SPARSE) {
        glimdd_sets_k0_off();
    } else {
        fprintf(stderr, "sylvan: glimdd_algebra_force takes sparse or k0, not %d\n", (int)a);
        exit(1);
    }
    glimdd_session.alg = a;
}
