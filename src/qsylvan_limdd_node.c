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

#include <assert.h>
#include <math.h>
#include <stdatomic.h>
#include <stdlib.h>

#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_limdd_node.h"
#include "qsylvan_limdd_class.h"
#include "qsylvan_limdd_group.h"
#include "qsylvan_limdd_stab.h"
#include "sylvan_edge_weights_complex.h"

/*
 * Written once by limdd_nodes_init and read-only afterwards, so there is no
 * line here for two workers to bounce between caches.
 */
static llmsset_t limdd_nodes   = NULL;
static size_t    limdd_nqubits = 0;

/* One slot per node bucket; see limdd_node_stab_raw in the header. */
static _Atomic(uint64_t) *node_stab = NULL;

/*
 * The session's label group (qsylvan_limdd_group.h), installed with the node
 * table and written only with it. The Pauli group between sessions, so that a
 * test which makes the LIM tables without a node table reads Pauli labels.
 */
const limdd_group_t *limdd_group = &limdd_group_pauli;

/*
 * For the Pauli group's functions below, which the fast paths call and
 * limdd_group_pauli holds a copy of: with two callers the compiler stops
 * inlining them into makenode, where they were inlined before there were
 * groups.
 */
#if defined(__GNUC__) || defined(__clang__)
#define PAULI_FAST_PATH static inline __attribute__((always_inline))
#else
#define PAULI_FAST_PATH static inline
#endif

/*
 * The session's identity and zero labels (qsylvan_limdd_lim.h): the label
 * group's init assigns them when it makes its LIM table (limdd_lims_init for
 * the Pauli group), which limdd_nodes_init_with calls first, and its quit
 * zeroes them. Defined here with the edges that carry them.
 */
LIMDD_LIM LIMDD_LIM_IDENTITY = 0;
LIMDD_LIM LIMDD_LIM_ZERO     = 0;

static LIMDD zero_edge = 0;
static LIMDD one_edge  = 0;

/* Set at configuration time, before anything is built, and only read after;
 * see limdd_set_l2. */
bool limdd_l2_on = false;

void
limdd_set_l2(bool on)
{
    if (on && sylvan_get_edge_weight_type() != WGT_COMPLEX_128) {
        fprintf(stderr, "limdd: L2 normalisation needs complex edge weights; "
                        "the exact backend cannot take the square root\n");
        exit(1);
    }
    limdd_l2_on = on;
}

bool
limdd_get_l2(void)
{
    return limdd_l2_on;
}

/* limdd_l2_node_factor, with the high label's scalar read from the Pauli
 * group directly when `pauli` is (a constant at every call: the Pauli walk of
 * limdd_eval inlines what it inlined before there were groups). */
PAULI_FAST_PATH double
l2_node_factor(LIMDD_TARG p, bool pauli)
{
    const LIMDD_LIM h = limdd_label(limdd_node_high(p));
    if (limdd_lim_is_zero(h)) return 1.0;
    if (!pauli && limdd_edge_is_zero(limdd_node_low(p))) return 1.0;   /* a zero low edge: one branch, of norm 1 */
    const complex_t b = weight_as_complex(pauli ? limdd_lim_weight(h) : limdd_group->weight(h));
    /* hypot twice rather than sqrt(1 + re^2 + im^2): no squares to overflow
     * for a huge |b|, and for a tiny one the factor rounds to exactly 1,
     * which limdd_scale_real then skips. */
    return 1.0 / hypot(1.0, hypot((double)b.r, (double)b.i));
}

double
limdd_l2_node_factor(LIMDD_TARG p)
{
    if (limdd_group_is_pauli()) return l2_node_factor(p, true);
    return l2_node_factor(p, false);
}

/** `w` times the real `f`, interned; only the product enters the table. */
static EVBDD_WGT
wgt_times_real(EVBDD_WGT w, double f)
{
    if (f == 1.0 || w == EVBDD_ZERO) return w;
    const complex_t c = weight_as_complex(w);
    return complex_lookup(c.r * f, c.i * f);
}

LIMDD
limdd_scale_real(LIMDD e, double f)
{
    if (f == 1.0 || limdd_edge_is_zero(e)) return e;
    const LIMDD_LIM l = limdd_label(e);
    const EVBDD_WGT w = wgt_times_real(limdd_group_weight(l), f);
    if (w == EVBDD_ZERO) return zero_edge;      /* a float underflow merged with zero */
    return limdd_bundle(limdd_group_with_weight(l, w), limdd_target(e));
}

/*
 * Field masks, for the layout in the header (NODES). The variable field,
 * bits 47..62 of the low word, sits where EVBDD has its own, but the two
 * layouts do not agree. Bits 32..45 of the low word are the flags of the
 * diagram that reads the node, which the LIMDD leaves at zero and the BQD's
 * rule SM sets (bit 45 for its tag S, bit 44 for full; qsylvan_bqd_sm.h),
 * and bit 45 is EVBDD's wgt_val flag. The high word is a LIM and a target,
 * all 64 bits, and EVBDD keeps its mark in bit 63 of it. A walker that read
 * LIMDD buckets as EVBDD nodes would misread both; none does, since only
 * this file reads them, and collection marks in llmsset's own bitmap, not in
 * the bucket.
 *
 * Bit 63 of the low word is set iff this node's stabiliser group is provably
 * trivial by the cheap test of the session's group: stab_trivially_trivial()
 * below for the Pauli group.
 */
static const uint64_t limdd_stab_triv_mask = UINT64_C(0x8000000000000000);
static const uint64_t limdd_var_mask      = UINT64_C(0x7fff800000000000); // bits 47..62
static const uint64_t limdd_low_zero_mask = UINT64_C(0x0000400000000000); // bit 46
static const uint64_t limdd_flags_mask    = UINT64_C(0x00003fff00000000); // bits 32..45
static const uint64_t limdd_lim_mask      = UINT64_C(0xffffffff00000000); // bits 32..63
static const uint64_t limdd_targ_mask     = UINT64_C(0x00000000ffffffff); // bits 0..31

#define LIMDD_VAR_SHIFT 47
#define LIMDD_FLAGS_SHIFT 32

/** A node as it sits in the table: exactly one 16-byte llmsset bucket. */
typedef struct __attribute__((packed)) limddnode {
    uint64_t low, high;
} *limddnode_t;

static inline limddnode_t
limdd_getnode(LIMDD_TARG p)
{
    assert(limdd_nodes != NULL);
    assert(p != LIMDD_TERMINAL);
    return (limddnode_t) llmsset_index_to_ptr(limdd_nodes, p);
}

bool
limdd_node_stab_is_trivial(LIMDD_TARG p)
{
    if (p == LIMDD_TERMINAL) return true;   /* the empty product fixes nothing */
    return (limdd_getnode(p)->low & limdd_stab_triv_mask) != 0;
}

/**
 * Is this node's stabiliser group trivial, by a test that costs nothing? The
 * Pauli group's trivially_trivial (qsylvan_limdd_group.h).
 *
 * Reading limdd_stab_of_node: with neither branch dead, the only generators
 * are the diagonal part -- the elements of s0 whose word lies in s1's span --
 * and one anti-diagonal representative, which exists only when the two child
 * edges point at the same node. If EITHER child group is trivial the diagonal
 * part is empty: with s0 trivial there is nothing to draw from, and with s1
 * trivial its span is {0}, which admits only the identity word, and no
 * stabiliser group holds a non-identity element with the identity word. So
 * the group is exactly trivial when neither branch is dead, the targets
 * differ, and one child contributes nothing.
 *
 * A child contributes nothing when its own group is trivial AND its edge
 * skips no level: a skipped level adds an X_j generator (see
 * limdd_stab_extend_skipped), which would survive the intersection.
 *
 * The same holds when the targets are equal and that one child's group is
 * trivial, except that the anti-diagonal representative can now exist: it
 * does exactly when the high scalar squares to +-1.
 *
 * Conservative in one direction only -- when both children have non-trivial
 * groups this answers false and the caller computes properly -- and it is a
 * pure function of the node's contents, so every caller that builds the same
 * node derives the same bit and hash consing is unaffected.
 */
PAULI_FAST_PATH bool
stab_trivially_trivial(uint32_t var, LIMDD low, LIMDD high)
{
    if (limdd_lim_is_zero(limdd_label(low)) ||
        limdd_lim_is_zero(limdd_label(high))) return false;   /* a dead branch adds Z */

    const LIMDD_TARG lt = limdd_target(low), ht = limdd_target(high);
    if (lt == ht) {
        /*
         * One child twice. With its group trivial (the terminal's is) and no
         * level skipped, the diagonal part is empty as above, and the
         * anti-diagonal representative exists exactly when the high scalar
         * squares to +-1: limdd_stab_of_node makes that very test, on the same
         * interned weights. Without this case no node could ever get the bit,
         * since every node at the bottom level has the terminal twice (or a
         * dead branch), and the rule below only passes the bit upwards.
         */
        if (!limdd_node_stab_is_trivial(lt) || limdd_level(lt) != var + 1) return false;
        const EVBDD_WGT beta = limdd_lim_weight(limdd_label(high));
        const EVBDD_WGT beta_sq = wgt_mul(beta, beta);
        return beta_sq != EVBDD_ONE && beta_sq != EVBDD_MIN_ONE;
    }

    return (limdd_node_stab_is_trivial(lt) && limdd_level(lt) == var + 1)
        || (limdd_node_stab_is_trivial(ht) && limdd_level(ht) == var + 1);
}

/* For limdd_group_pauli; makenode calls the function above itself. */
bool
limdd_pauli_group_trivially_trivial(uint32_t var, LIMDD low, LIMDD high)
{
    return stab_trivially_trivial(var, low, high);
}

/** The session group's trivially_trivial, the Pauli group's inline. */
static inline bool
group_trivially_trivial(uint32_t var, LIMDD low, LIMDD high)
{
    if (limdd_group_is_pauli()) return stab_trivially_trivial(var, low, high);
    return limdd_group->trivially_trivial(var, low, high);
}

uint64_t
limdd_node_stab_raw(LIMDD_TARG p)
{
    assert(node_stab != NULL);
    return atomic_load_explicit(&node_stab[p], memory_order_relaxed);
}

void
limdd_node_set_stab_raw(LIMDD_TARG p, uint64_t v)
{
    assert(node_stab != NULL);
    atomic_store_explicit(&node_stab[p], v, memory_order_relaxed);
}

static _Atomic(uint64_t) *node_class = NULL;

void
limdd_node_class_alloc(void)
{
    if (node_class != NULL) return;
    node_class = calloc(limdd_nodes->max_size, sizeof(_Atomic(uint64_t)));
    if (node_class == NULL) {
        fprintf(stderr, "sylvan: could not allocate the LIMDD class array\n");
        exit(1);
    }
}

void
limdd_nodes_attach_class(void)
{
    if (!limdd_class_requested() || limdd_nodes == NULL) return;
    limdd_class_init(limdd_nodes->max_size);
    limdd_node_class_alloc();
}

uint64_t
limdd_node_class_raw(LIMDD_TARG p)
{
    assert(node_class != NULL);
    return atomic_load_explicit(&node_class[p], memory_order_relaxed);
}

void
limdd_node_set_class_raw(LIMDD_TARG p, uint64_t v)
{
    assert(node_class != NULL);
    atomic_store_explicit(&node_class[p], v, memory_order_relaxed);
}

LIMDD
limdd_zero_edge(void)
{
    return zero_edge;
}

LIMDD
limdd_one_edge(void)
{
    return one_edge;
}

uint32_t
limdd_node_var(LIMDD_TARG p)
{
    return (uint32_t)((limdd_getnode(p)->low & limdd_var_mask) >> LIMDD_VAR_SHIFT);
}

uint32_t
limdd_level(LIMDD_TARG p)
{
    return p == LIMDD_TERMINAL ? (uint32_t)limdd_nqubits : limdd_node_var(p);
}

uint32_t
limdd_node_flags(LIMDD_TARG p)
{
    return (uint32_t)((limdd_getnode(p)->low & limdd_flags_mask) >> LIMDD_FLAGS_SHIFT);
}

LIMDD
limdd_node_low(LIMDD_TARG p)
{
    const limddnode_t n = limdd_getnode(p);
    /*
     * The low label is never stored: normalisation leaves it either the
     * identity or zero, and one bit says which. Rebuilding the edge here is
     * what lets the rest of the code treat both children uniformly.
     */
    const LIMDD_LIM lim = (n->low & limdd_low_zero_mask) ? LIMDD_LIM_ZERO
                                                         : LIMDD_LIM_IDENTITY;
    return limdd_bundle(lim, n->low & limdd_targ_mask);
}

LIMDD
limdd_node_high(LIMDD_TARG p)
{
    const limddnode_t n = limdd_getnode(p);
    return limdd_bundle((n->high & limdd_lim_mask) >> LIMDD_TARG_BITS,
                        n->high & limdd_targ_mask);
}

LIMDD_TARG
limdd_makenode(uint32_t var, LIMDD low, LIMDD high)
{
    int created;
    return limdd_makenode_ex(var, low, high, &created);
}

LIMDD_TARG
limdd_makenode_ex(uint32_t var, LIMDD low, LIMDD high, int *created)
{
    return limdd_makenode_flags_ex(var, low, high, 0, created);
}

LIMDD_TARG
limdd_makenode_flags(uint32_t var, LIMDD low, LIMDD high, uint32_t flags)
{
    int created;
    return limdd_makenode_flags_ex(var, low, high, flags, &created);
}

LIMDD_TARG
limdd_makenode_flags_ex(uint32_t var, LIMDD low, LIMDD high, uint32_t flags, int *created)
{
    assert(limdd_nodes != NULL);
    assert(var < limdd_nqubits);
    assert(flags < (UINT32_C(1) << LIMDD_NODE_FLAG_BITS));

    const LIMDD_LIM low_lim  = limdd_label(low);
    const LIMDD_LIM high_lim = limdd_label(high);

    /*
     * The low edge carries no label of its own. A caller that has not factored
     * it out to the parent would silently lose it here, so this is an error
     * rather than something to normalise away: only the caller knows what to
     * multiply the parent edge by.
     */
    assert(low_lim == LIMDD_LIM_IDENTITY || low_lim == LIMDD_LIM_ZERO);
    assert(high_lim < LIMDD_LIM_MAX && "LIM table exceeds the edge's LIM field");

    /*
     * A zero edge denotes the zero vector whatever it points at, so the target
     * is pinned to the terminal. Without this the same node could be written
     * as many ways as there are nodes to dangle a dead branch off, and lookup
     * would stop finding nodes that already exist.
     */
    LIMDD_TARG low_targ  = limdd_lim_is_zero(low_lim)  ? LIMDD_TERMINAL : limdd_target(low);
    LIMDD_TARG high_targ = limdd_lim_is_zero(high_lim) ? LIMDD_TERMINAL : limdd_target(high);

    assert(low_targ <= LIMDD_TARG_MAX && high_targ <= LIMDD_TARG_MAX);

    /* A child may skip levels but must lie strictly below this node. */
    assert(limdd_lim_is_zero(low_lim)  || var < limdd_level(low_targ));
    assert(limdd_lim_is_zero(high_lim) || var < limdd_level(high_targ));

    /*
     * No `if (low == high) return low` here, and there never will be: see the
     * header. Skipping a level is limdd_makeedge's decision, made once the low
     * label is factored out and the high label is canonical, and it is the
     * parent edge that carries the skipped level's Pauli. makenode stores what
     * it is handed.
     */

    struct limddnode n;
    n.low  = ((uint64_t)var << LIMDD_VAR_SHIFT)
           | (limdd_lim_is_zero(low_lim) ? limdd_low_zero_mask : 0)
           | (group_trivially_trivial(var, low, high) ? limdd_stab_triv_mask : 0)
           | (((uint64_t)flags << LIMDD_FLAGS_SHIFT) & limdd_flags_mask)
           | low_targ;
    n.high = ((uint64_t)high_lim << LIMDD_TARG_BITS) | high_targ;

    const uint64_t res = llmsset_lookup(limdd_nodes, n.low, n.high, created);
    if (res == 0) {
        fprintf(stderr, "sylvan: LIMDD node table is full\n");
        exit(1);
    }
    return res;
}

size_t
limdd_node_table_size(void)
{
    return limdd_nodes == NULL ? 0 : llmsset_get_size(limdd_nodes);
}

size_t
limdd_node_table_regions(void)
{
    return limdd_nodes == NULL ? 0 : llmsset_count_regions(limdd_nodes);
}

size_t
limdd_node_table_count(void)
{
    if (limdd_nodes == NULL) return 0;
    /* buckets 0 and 1 are reserved at creation; 1 is the terminal */
    const size_t occupied = (size_t)llmsset_count_marked(limdd_nodes);
    return occupied < 2 ? 0 : occupied - 2;
}

/**
 * Amplitude of basis state `b` under edge `e`, where `e` lives at `level` and
 * bit k % 64 of word k / 64 of `b` is qubit k: the walk of the Pauli group,
 * as it was before there were groups. eval_edge_group below is the walk of
 * any other; limdd_eval chooses one.
 *
 * Applying the edge's LIM `w * P` to the vector v that its target denotes:
 * P maps the basis state |c> to a phase times |c XOR x>, so the only c that
 * contributes to <b| is c = b XOR x. Per qubit the phase is 1 for I and X,
 * (-1)^c_k for Z, and i*(-1)^c_k for Y, giving
 *
 *     amp(e, b) = w * i^(#Y) * (-1)^popcount(z & c) * amp(target, c)
 *
 * and the two phase factors combine into the single power of i below.
 */
static EVBDD_WGT
eval_edge(LIMDD e, const uint64_t b[LIMDD_PAULI_WORDS], uint32_t level)
{
    if (limdd_edge_is_zero(e)) return EVBDD_ZERO;

    const LIMDD_LIM lim = limdd_label(e);
    const limdd_pauli_t p = limdd_lim_pauli(lim);

    /*
     * An edge at `level` spans qubits level..n-1, so its LIM may not act on
     * anything above it. A violation means a label was attached at the wrong
     * depth, which would otherwise show up only as a wrong amplitude much
     * later.
     */
    assert(!limdd_pauli_acts_below(p, level));

    /* i per Y, and -1 == i^2 per Z or Y meeting a set bit. This also advances
     * `b` to the basis state that actually reaches the target. */
    uint64_t c[LIMDD_PAULI_WORDS];
    for (unsigned i = 0; i < LIMDD_PAULI_WORDS; i++) c[i] = b[i];
    const unsigned k = limdd_pauli_apply_basis(p, c);

    EVBDD_WGT w = limdd_lim_weight(lim);
    if (k != 0) w = wgt_mul(w, limdd_wgt_i_pow(k));

    const LIMDD_TARG t = limdd_target(e);
    const uint32_t lev = limdd_level(t);
    assert(lev >= level && "an edge may skip levels, never climb them");
    if (limdd_l2_on) {
        /* 1/sqrt(2) per skipped level, and the node's own factor, which
         * scales both its children alike */
        double f = (t == LIMDD_TERMINAL) ? 1.0 : l2_node_factor(t, true);
        for (uint32_t j = level; j < lev; j++) f *= M_SQRT1_2;
        w = wgt_times_real(w, f);
    }
    if (t == LIMDD_TERMINAL) return w;

    /*
     * Levels level..lev-1 are skipped. Each holds |0>+|1>, whose amplitude is
     * 1 on either branch, so beyond the phase already folded into k above --
     * (-1)^c_j for a Z there, -i(-1)^c_j for a Y, nothing for I or X -- they
     * contribute nothing (1/sqrt(2) each under L2, folded in above), and the
     * walk resumes at the target's own level.
     */
    const LIMDD child = (c[LIMDD_PAULI_LANE(lev)] & LIMDD_PAULI_BIT(lev))
                      ? limdd_node_high(t) : limdd_node_low(t);
    const EVBDD_WGT sub = eval_edge(child, c, lev + 1);
    if (sub == EVBDD_ZERO) return EVBDD_ZERO;

    return wgt_mul(w, sub);
}

/**
 * The Pauli group's apply_basis, for limdd_group_pauli: the power of i that
 * the Pauli word of `lim` puts on the basis state `bits`, which it advances to
 * bits XOR x, as eval_edge applies it.
 */
uint32_t
limdd_pauli_group_apply_basis(LIMDD_LIM lim, uint32_t level, uint64_t *bits)
{
    const limdd_pauli_t p = limdd_lim_pauli(lim);
    assert(!limdd_pauli_acts_below(p, level));
    (void)level;
    return limdd_pauli_apply_basis(p, bits);
}

/**
 * eval_edge for any group, through the session group's table: what the label
 * does to a basis state is its apply_basis and phase (qsylvan_limdd_group.h),
 * which move the state to b XOR x, the only basis state of the target's vector
 * that reaches <b|, and multiply by the scalar and a root of unity; the
 * skipped levels and L2 are as in eval_edge. A walk of its own, not a branch
 * in eval_edge, so that the Pauli walk keeps its code: its basis state, handed
 * to an opaque apply_basis here, would have to live in memory there too.
 */
static SYLVAN_NOINLINE EVBDD_WGT
eval_edge_group(LIMDD e, const uint64_t b[LIMDD_PAULI_WORDS], uint32_t level)
{
    if (limdd_edge_is_zero(e)) return EVBDD_ZERO;

    const LIMDD_LIM lim = limdd_label(e);
    uint64_t c[LIMDD_PAULI_WORDS];
    for (unsigned i = 0; i < LIMDD_PAULI_WORDS; i++) c[i] = b[i];
    /* any exponent, reduced here: phase takes j < phase_order only */
    const uint32_t j = limdd_group->apply_basis(lim, level, c) % limdd_group->phase_order;
    EVBDD_WGT w = limdd_group->weight(lim);
    if (j != 0) w = wgt_mul(w, limdd_group->phase(j));

    const LIMDD_TARG t = limdd_target(e);
    const uint32_t lev = limdd_level(t);
    assert(lev >= level && "an edge may skip levels, never climb them");
    if (limdd_l2_on) {
        double f = (t == LIMDD_TERMINAL) ? 1.0 : l2_node_factor(t, false);
        for (uint32_t i = level; i < lev; i++) f *= M_SQRT1_2;
        w = wgt_times_real(w, f);
    }
    if (t == LIMDD_TERMINAL) return w;

    const LIMDD child = (c[LIMDD_PAULI_LANE(lev)] & LIMDD_PAULI_BIT(lev))
                      ? limdd_node_high(t) : limdd_node_low(t);
    const EVBDD_WGT sub = eval_edge_group(child, c, lev + 1);
    if (sub == EVBDD_ZERO) return EVBDD_ZERO;

    return wgt_mul(w, sub);
}

/* limdd_eval under any group but the Pauli one. Apart, with a basis state of
 * its own: while limdd_eval handed one array to both walks, the compiler no
 * longer passed eval_edge its word in a register, as it did before there were
 * groups. */
static SYLVAN_NOINLINE EVBDD_WGT
eval_group(LIMDD e, const bool *bits, size_t nqubits)
{
    uint64_t b[LIMDD_PAULI_WORDS] = { 0 };
    for (size_t k = 0; k < nqubits; k++) {
        if (bits[k]) b[LIMDD_PAULI_LANE(k)] |= LIMDD_PAULI_BIT(k);
    }
    return eval_edge_group(e, b, 0);
}

EVBDD_WGT
limdd_eval(LIMDD e, const bool *bits, size_t nqubits)
{
    assert(nqubits == limdd_nqubits);

    /* The group is the session's, so one choice holds for the whole walk. */
    if (!limdd_group_is_pauli()) return eval_group(e, bits, nqubits);

    uint64_t b[LIMDD_PAULI_WORDS] = { 0 };
    for (size_t k = 0; k < nqubits; k++) {
        if (bits[k]) b[LIMDD_PAULI_LANE(k)] |= LIMDD_PAULI_BIT(k);
    }
    return eval_edge(e, b, 0);
}

int
limdd_gc_mark_node(LIMDD_TARG p)
{
    assert(limdd_nodes != NULL);
    if (p == LIMDD_TERMINAL) return 0;   /* reserved, never swept */
    return llmsset_mark(limdd_nodes, p);
}

void
limdd_gc_clear_nodes(void)
{
    llmsset_clear_data(limdd_nodes);
}

bool
limdd_gc_node_is_marked(LIMDD_TARG p)
{
    return llmsset_is_marked(limdd_nodes, p) != 0;
}

void
limdd_gc_rehash_nodes(void)
{
    llmsset_clear_hashes(limdd_nodes);
    if (llmsset_rehash(limdd_nodes) != 0) {
        fprintf(stderr, "sylvan: LIMDD nodes could not all be rehashed\n");
        exit(1);
    }
}

void
limdd_gc_purge_stab_cache(void)
{
    for (uint64_t b = 2; b < limdd_nodes->table_size; b++) {
        const uint64_t word = limdd_nodes->bitmap2[b / 64];
        const uint64_t mask = UINT64_C(0x8000000000000000) >> (b & 63);
        if (word & mask) continue;
        atomic_store_explicit(&node_stab[b], 0, memory_order_relaxed);
        /* A node that lost its class to another is never handed out, so it
         * is never marked and its alias goes with it. */
        if (node_class != NULL) atomic_store_explicit(&node_class[b], 0, memory_order_relaxed);
    }
}

void
limdd_nodes_init(size_t nqubits, size_t node_tablesize,
                 size_t pauli_tablesize, size_t lim_tablesize,
                 size_t stab_tablesize)
{
    limdd_nodes_init_with(&limdd_group_pauli, nqubits, node_tablesize,
                          pauli_tablesize, lim_tablesize, stab_tablesize);
}

void
limdd_nodes_init_with(const limdd_group_t *group, size_t nqubits,
                      size_t node_tablesize, size_t body_tablesize,
                      size_t lim_tablesize, size_t stab_tablesize)
{
    limdd_group_check(group);

    /* First: the group's init assigns the identity and zero labels, and
     * refuses more than LIMDD_MAX_QUBITS qubits, and everything below reads
     * labels through it. Its new tables hand out the indices of the last
     * session's again, so a memo of labels is out of date, whatever the
     * group (limdd_lim_generation). */
    limdd_group = group;
    limdd_lim_next_generation();
    group->init(nqubits, body_tablesize, lim_tablesize, stab_tablesize);

    limdd_nqubits = nqubits;
    limdd_nodes = llmsset_create(node_tablesize, node_tablesize);
    if (limdd_nodes == NULL) {
        fprintf(stderr, "sylvan: could not create the LIMDD node table\n");
        exit(1);
    }

    node_stab = calloc(node_tablesize, sizeof(_Atomic(uint64_t)));
    if (node_stab == NULL) {
        fprintf(stderr, "sylvan: could not allocate the LIMDD stabiliser cache\n");
        exit(1);
    }

    /*
     * The edge weight table is collected by copying: survivors move to a new
     * table and every EVBDD is rewritten with their new indices. A LIMDD
     * cannot be rewritten that way -- a LIM is interned under (Pauli, weight),
     * so new weight indices mean new LIM indices, new node contents and new
     * node indices, i.e. the whole forest. Left on, an EVBDD operation
     * anywhere in the program would silently invalidate every live LIMDD.
     * See qsylvan_limdd_gc.h.
     */
    evbdd_set_auto_gc_wgt_table(false);

    /* The lazy canonical form's class table, if it was asked for. */
    limdd_nodes_attach_class();

    /* One reference stack per worker, so operations can be interrupted by a
     * collection without losing what they are holding. Declared here rather
     * than included: qsylvan_limdd_gc.h reaches this header through canon.h,
     * so including it back would be circular. */
    {
        extern void limdd_refs_init(void);
        limdd_refs_init();
    }

    /* The operation cache may hold an earlier session's entries, keyed on the
     * indices these new tables hand out again (qsylvan_limdd_gc.c). */
    {
        extern void limdd_gc_new_session(void);
        limdd_gc_new_session();
    }

    /* The canonical form's work counter has a line per worker, and Lace may
     * run another number of them than when the policy was set
     * (qsylvan_limdd_canon.h; declared here for the reason above). */
    {
        extern void limdd_canon_new_session(void);
        limdd_canon_new_session();
    }

    zero_edge = limdd_bundle(LIMDD_LIM_ZERO, LIMDD_TERMINAL);
    one_edge  = limdd_bundle(LIMDD_LIM_IDENTITY, LIMDD_TERMINAL);
}

void
limdd_nodes_quit(void)
{
    {
        extern void limdd_refs_quit(void);     /* declared here for the reason above */
        limdd_refs_quit();
    }
    if (limdd_nodes != NULL) {
        llmsset_free(limdd_nodes);
        limdd_nodes = NULL;
    }
    free(node_stab);
    node_stab = NULL;
    free(node_class);
    node_class = NULL;
    limdd_class_quit();
    limdd_nqubits = 0;
    zero_edge = 0;
    one_edge = 0;
    limdd_group->quit();
    limdd_group = &limdd_group_pauli;
}
