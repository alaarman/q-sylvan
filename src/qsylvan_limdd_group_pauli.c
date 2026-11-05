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
 * The Pauli group as a label group (qsylvan_limdd_group.h): the tables of
 * qsylvan_limdd_lim.h and qsylvan_limdd_stab.h behind the shared layer's
 * entries, with the collection trigger for those tables. The shared layer
 * calls these functions directly while the Pauli group is the session's, so
 * the table here is what a session running a copy of it reads instead
 * (test_limdd_group), and the reference for a second group.
 */

#include <stdio.h>
#include <stdlib.h>

#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_group.h"

/*
 * What the last collection left in the three tables, as limdd_gc_wanted keeps
 * for the nodes and weights (qsylvan_limdd_gc.c). Reset by the group's init,
 * since a floor above a smaller new table would stop collection for good.
 */
static _Atomic(uint64_t) floor_lim   = 0;
static _Atomic(uint64_t) floor_pauli = 0;
static _Atomic(uint64_t) floor_stab  = 0;

static void
pauli_init(size_t nqubits, size_t body_tablesize, size_t lim_tablesize,
           size_t stab_tablesize)
{
    floor_lim   = 0;
    floor_pauli = 0;
    floor_stab  = 0;
    limdd_lims_init(nqubits, body_tablesize, lim_tablesize);
    limdd_stab_init(stab_tablesize);
}

static void
pauli_quit(void)
{
    limdd_stab_quit();
    limdd_lims_quit();
}

static void
pauli_gc_clear(void)
{
    limdd_gc_clear_stabs();
    limdd_gc_clear_lims();
}

static void
pauli_gc_rehash(void)
{
    limdd_gc_rehash_lims();
    limdd_gc_rehash_stabs();
}

static void
pauli_gc_floors(void)
{
    floor_lim   = limdd_lim_table_count();
    floor_pauli = limdd_pauli_table_count();
    floor_stab  = limdd_stab_table_count();
}

static bool
pauli_gc_wanted(void)
{
    const uint64_t lims = limdd_gc_occupancy(floor_lim, limdd_lim_table_regions(),
                                             limdd_lim_table_size(), limdd_lim_table_count);
    if (limdd_gc_table_wants(lims, limdd_lim_table_size(), floor_lim)) return true;

    /*
     * The Pauli words too. A LIMDD and the BQD's scalar family intern few of
     * them, but in the BQD's Pauli family every label product can make a new
     * word, at about a third of the rate of new LIMs and far above that of
     * new nodes, and a Pauli table that fills unasked stops the run with the
     * other tables nearly empty. Every word the table holds is the word of a
     * LIM, since only limdd_lim_make interns one, so the table can be three
     * quarters full only when there are as many LIMs, and until then its
     * count, another walk of a bitmap, is not taken.
     */
    const uint64_t pauli_size = limdd_pauli_table_size();
    if (lims > pauli_size - (pauli_size >> 2) &&
        limdd_gc_table_wants(limdd_gc_occupancy(floor_pauli, limdd_pauli_table_regions(),
                                                pauli_size, limdd_pauli_table_count),
                             pauli_size, floor_pauli))
        return true;

    return limdd_gc_table_wants(limdd_gc_occupancy(floor_stab, limdd_stab_table_regions(),
                                                   limdd_stab_table_size(), limdd_stab_table_count),
                                limdd_stab_table_size(), floor_stab);
}

/* The word stays, so it stays interned: the lookup finds it. */
static LIMDD_LIM
pauli_with_weight(LIMDD_LIM l, EVBDD_WGT w)
{
    return limdd_lim_make(limdd_lim_pauli(l), w);
}

static EVBDD_WGT
pauli_phase(uint32_t j)
{
    return limdd_wgt_i_pow(j);
}

const limdd_group_t limdd_group_pauli = {
    .name              = "pauli",
    .spec              = { .k = 0, .q = 2, .x = true },

    .init              = pauli_init,
    .quit              = pauli_quit,

    .gc_clear          = pauli_gc_clear,
    .gc_mark_lim       = limdd_gc_mark_lim,
    .gc_mark_stab      = limdd_gc_mark_stab,
    .gc_sweep          = limdd_gc_sweep_lims,
    .gc_remap_weights  = limdd_gc_remap_weights,
    .gc_rehash         = pauli_gc_rehash,
    .gc_wanted         = pauli_gc_wanted,
    .gc_floors         = pauli_gc_floors,

    .weight            = limdd_lim_weight,
    .with_weight       = pauli_with_weight,
    .scalar            = limdd_lim_scalar,
    /* Hermitian words: Y = iXZ puts a factor i on a basis state, so the
     * phases of apply_basis are powers of i, not of w_2 = -1. */
    .phase_order       = 4,
    .phase             = pauli_phase,

    .mul               = limdd_lim_mul,
    .inverse           = limdd_lim_inverse,
    .ldiv              = limdd_lim_ldiv,
    .rdiv              = limdd_lim_rdiv,
    .cmp               = NULL,          /* lim_cmp, inside canon.c */
    .fprint            = limdd_lim_fprint,

    .split             = NULL,          /* limdd_cofactors, in ops.c */
    .flip_at           = NULL,
    .ctl_at            = NULL,
    .apply_basis       = limdd_pauli_group_apply_basis,

    .trivially_trivial = limdd_pauli_group_trivially_trivial,
    .stab_of_node      = limdd_stab_of_node,
    .stab_extend       = limdd_stab_extend_skipped,

    .min_coset         = NULL,          /* limdd_stab_min_coset and canon_root */
    .gate_label        = NULL,
    .split_gate        = NULL,          /* lim_split_gate, in ops.c */
    .cofactors         = NULL,
};

void
limdd_group_check(const limdd_group_t *group)
{
    if (group == NULL) {
        fprintf(stderr, "sylvan: no LIMDD label group\n");
        exit(1);
    }
    const char *missing = NULL;
    if      (group->init == NULL)              missing = "init";
    else if (group->quit == NULL)              missing = "quit";
    else if (group->gc_clear == NULL)          missing = "gc_clear";
    else if (group->gc_mark_lim == NULL)       missing = "gc_mark_lim";
    else if (group->gc_mark_stab == NULL)      missing = "gc_mark_stab";
    else if (group->gc_sweep == NULL)          missing = "gc_sweep";
    else if (group->gc_remap_weights == NULL)  missing = "gc_remap_weights";
    else if (group->gc_rehash == NULL)         missing = "gc_rehash";
    else if (group->gc_wanted == NULL)         missing = "gc_wanted";
    else if (group->gc_floors == NULL)         missing = "gc_floors";
    else if (group->weight == NULL)            missing = "weight";
    else if (group->with_weight == NULL)       missing = "with_weight";
    else if (group->phase == NULL)             missing = "phase";
    else if (group->fprint == NULL)            missing = "fprint";
    else if (group->apply_basis == NULL)       missing = "apply_basis";
    else if (group->trivially_trivial == NULL) missing = "trivially_trivial";
    if (missing != NULL) {
        fprintf(stderr, "sylvan: the LIMDD label group %s has no %s\n",
                group->name ? group->name : "(unnamed)", missing);
        exit(1);
    }
    if (group->spec.q < 1 || group->phase_order < 1) {
        fprintf(stderr, "sylvan: the LIMDD label group %s has q = %u and phase order %u; "
                        "both must be at least 1\n",
                group->name ? group->name : "(unnamed)", group->spec.q, group->phase_order);
        exit(1);
    }
}
