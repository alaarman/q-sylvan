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

#include "qsylvan_glimdd_group.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_sets.h"

/*
 * The group's table, written between sessions and read by every call through limdd_group,
 * and the codec that the next session takes: lines of their own, so that no mutable static
 * of another file shares one with them.
 */
typedef struct SYLVAN_ALIGN(SYLVAN_SHARING_PAD) {
    limdd_group_t group;
    uint32_t      codec;
} group_block_t;

_Static_assert(_Alignof(group_block_t) == SYLVAN_SHARING_PAD && sizeof(group_block_t) % SYLVAN_SHARING_PAD == 0,
               "the group's table shares no line");

static group_block_t block;

/*
 * What the last collection left in the three tables, for gc_wanted, as group_pauli.c keeps
 * them. Written only by gc_floors (step S8) and init, so a collection writes this line and
 * no operation does.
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

    /* The limits on n, k and M_0 are the codec's; a too large n must not wrap on its way there. */
    glimdd_sets_init(nqubits > UINT32_MAX ? UINT32_MAX : (uint32_t)nqubits, spec.k);

    glimdd_label_init(spec.q, spec.x, &glimdd_body_codecs[block.codec], body_tablesize, lim_tablesize, stab_tablesize);
    limdd_lim_float_tol_init();

    atomic_store(&floors.body, 0);
    atomic_store(&floors.lim, 0);
    atomic_store(&floors.stab, 0);
    glimdd_set_dual_storage(false);
}

static void
glimdd_quit(void)
{
    glimdd_label_quit();
    glimdd_sets_quit();
}

/* --- Collection, in M1's order (design 4.3) ---------------------------------- */

static void
glimdd_gc_clear(void)
{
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

/* --- Entries that later steps write ------------------------------------------- */

static void
stub_stop(const char *entry, const char *step)
{
    fprintf(stderr, "sylvan: glimdd has no %s until step %s of milestone M2\n", entry, step);
    exit(1);
}

static void
stub_fprint(FILE *out, LIMDD_LIM l)
{
    (void)out;
    (void)l;
    stub_stop("fprint", "S6");
}

static uint32_t
stub_apply_basis(LIMDD_LIM l, uint32_t level, uint64_t *bits)
{
    (void)l;
    (void)level;
    (void)bits;
    stub_stop("apply_basis", "S6");
    return 0;
}

static void
stub_gc_mark_stab(uint64_t s)
{
    (void)s;
    stub_stop("gc_mark_stab", "S8");
}

static size_t
stub_gc_remap_weights(void)
{
    stub_stop("gc_remap_weights", "S8");
    return 0;
}

static void
stub_gc_rehash(void)
{
    stub_stop("gc_rehash", "S8");
}

static void
stub_gc_floors(void)
{
    stub_stop("gc_floors", "S8");
}

static bool
stub_gc_wanted(void)
{
    return false;
}

/* "Not known", which the contract allows. Milestone M3 replaces it. */
static bool
stub_trivially_trivial(uint32_t var, LIMDD lo, LIMDD hi)
{
    (void)var;
    (void)lo;
    (void)hi;
    return false;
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
    g->gc_mark_stab      = stub_gc_mark_stab;           /* step S8 */
    g->gc_sweep          = glimdd_gc_sweep;
    g->gc_remap_weights  = stub_gc_remap_weights;       /* step S8 */
    g->gc_rehash         = stub_gc_rehash;              /* step S8 */
    g->gc_wanted         = stub_gc_wanted;              /* step S8 */
    g->gc_floors         = stub_gc_floors;              /* step S8 */

    g->weight            = glimdd_lim_weight;
    g->with_weight       = glimdd_lim_with_weight;
    g->scalar            = glimdd_lim_scalar;
    g->phase_order       = spec.q;
    g->phase             = glimdd_phase;

    /* mul, inverse, ldiv, rdiv, cmp, split, flip_at and ctl_at: step S6. */
    g->fprint            = stub_fprint;                 /* step S6 */
    g->apply_basis       = stub_apply_basis;            /* step S6 */

    g->trivially_trivial = stub_trivially_trivial;      /* milestone M3 */

    /* stab_of_node, stab_extend, min_coset (M3, M4), gate_label, split_gate, cofactors (M5). */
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
