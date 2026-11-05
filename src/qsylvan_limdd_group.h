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
 * The label group of a LIMDD session.
 *
 * A LIMDD labels its edges with LIMs, lambda g for g in a group G of
 * matrices. The Pauli LIMDD has G the Pauli group; the generalised LIMDDs of
 * arXiv 2609.35271 take G(k,q) = <C^{<=k} R_q>, the diagonal family, or
 * G(k,q,X) = <C^{<=k} R_q, X>, with the bit flips, of which the Pauli group
 * is (0,2,X). The theory note glimdd-fully-reduced.tex ("the note") works out
 * their fully reduced form; the lemma names below are its labels.
 *
 * The node table, the collector and the inspection walks are shared by every
 * group (qsylvan_limdd_node.c, _gc.c, _inspect.c), and what they need to
 * know about a label they ask the session's group through this table of
 * functions. Everything else -- the canonical form, the operations, the
 * gates -- is the group's own: the Pauli LIMDD's is canon.c and ops.c, which
 * call the Pauli functions directly, and a generic group's skeleton calls the
 * entries below.
 *
 * ONE GROUP PER SESSION
 *
 * limdd_nodes_init_with installs a group for the life of its tables, and
 * limdd_nodes_quit puts the Pauli group back. limdd_nodes_init installs the
 * Pauli group, so the LIMDD and the BQD, which shares its tables and writes
 * Pauli words into them directly (qsylvan_bqd.c), compute what they computed
 * before there was a choice. Within a session:
 *
 *   - A LABEL is an opaque LIMDD_LIM, an index into the group's LIM table:
 *     below LIMDD_LIM_MAX, so that an edge can carry it, and never 0.
 *     LIMDD_LIM_IDENTITY and LIMDD_LIM_ZERO are the group's identity and zero
 *     map, which its init assigns, and equal maps have equal handles.
 *   - A STABILISER is an opaque uint64_t, canonical: two handles are equal iff
 *     the groups are (in the bit-flip family that is the data of note
 *     lem:LRtheta, L in Howell form, the RREF basis of R, and each theta(r_i)
 *     reduced modulo L; the paper's p.33 form is not canonical). 1 is the
 *     trivial group {I}, as LIMDD_STAB_TRIVIAL, and 0 is never a handle: the
 *     node table's stabiliser cache uses it for "not computed".
 *   - Every element is diagonal or anti-diagonal on each qubit, a monomial
 *     matrix lambda D(d) X^x (the note's standard form). That is what makes
 *     the layer split (note lem:split) exist and an amplitude one product
 *     (apply_basis), and it is why <H> is not such a group.
 *   - Labels are ordered as note def:order: by X-part, top level first, then
 *     by the digits in the paper's order (15), and the scalar last; cmp below.
 *
 * THE PAULI FAST PATH
 *
 * The shared layer calls an entry through limdd_group only when the session's
 * group is not the Pauli one: on its hot paths (makenode, the L2 factor,
 * scale_real, the marking walk) it first compares limdd_group with
 * &limdd_group_pauli, a branch on a global that is written once per session
 * and so is always predicted, and then calls the Pauli function directly, as
 * it did before there were groups; limdd_eval compares once, at the root, and
 * then walks the diagram with the Pauli walk of before or with a separate
 * walk through the table. limdd_group_pauli holds the same functions, so a
 * session whose group is a copy of it computes the same diagrams through the
 * table instead (test_limdd_group).
 *
 * CONCURRENCY
 *
 * limdd_group is written by limdd_nodes_init_with and limdd_nodes_quit, while
 * no operation runs, and only read otherwise; a group's tables are its own
 * business, and the entries are called from Lace workers.
 */

#ifndef QSYLVAN_LIMDD_GROUP_H
#define QSYLVAN_LIMDD_GROUP_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include <sylvan_platform.h>

#include "sylvan_edge_weights.h"
#include "qsylvan_limdd_lim.h"
#include "qsylvan_limdd_node.h"
#include "qsylvan_limdd_stab.h"

#ifdef __cplusplus
extern "C" {
#endif

/** The group G(k,q) or, with x, G(k,q,X). The Pauli group is (0, 2, true). */
typedef struct {
    uint32_t k;     /* digits on sets of 1 .. k+1 qubits: C^{<=k} R_q */
    uint32_t q;     /* R_q = diag(1, w_q), w_q = exp(2 pi i / q); q >= 1 */
    bool     x;     /* the bit flips X are in the group */
} limdd_group_spec_t;

/** What min_coset minimises over (note prop:class and def:snf). */
typedef enum {
    /* R4 at a node: the least element of the untwisted class
     * D_{k-1} . sl . b . sr, its scalar in the normal form of note lem:normal */
    LIMDD_COSET_NODE,
    /* a root edge: the least element of b . sr, the skip normal form of note
     * def:snf; no free factor, so the scalar is not free either */
    LIMDD_COSET_EDGE,
} limdd_coset_mode_t;

/** A gate that may be a label of the group (gate_label). */
typedef enum {
    LIMDD_GATE_X,       /* X on qubits[0]; nq == 1 */
    LIMDD_GATE_Y,       /* Y = i X Z on qubits[0]; nq == 1 */
    LIMDD_GATE_PHASE,   /* C^{nq-1}((R_m)^j): controls qubits[0..nq-2], target qubits[nq-1] */
} limdd_gate_kind_t;

typedef struct {
    limdd_gate_kind_t kind;
    uint32_t nq;            /* 1 .. 4 qubits, distinct */
    uint32_t qubits[4];
    uint32_t m, j;          /* PHASE: (R_m)^j = diag(1, w_m^j) */
} limdd_gate_desc_t;

/**
 * A label group: its tables, its labels and stabilisers, and what the shared
 * layer asks of them.
 *
 * Entries marked SHARED are called by the node table, the collector or the
 * inspection walks and must be set. The others are the interface of the
 * group's own skeleton (a generic canonical form and its operations): a group
 * whose skeleton calls its functions directly, as the Pauli group's does, may
 * leave them NULL, and limdd_group_pauli says which it does.
 */
typedef struct limdd_group {
    const char         *name;
    limdd_group_spec_t  spec;

    /* --- the session ---------------------------------------------------- */

    /**
     * SHARED. Create the group's tables for labels on `nqubits` qubits (at
     * most LIMDD_MAX_QUBITS), and assign LIMDD_LIM_IDENTITY and
     * LIMDD_LIM_ZERO. `body_tablesize` is the table of the labels' group parts
     * (the Pauli words, for Pauli), `lim_tablesize` the LIM table and
     * `stab_tablesize` the stabiliser cells. Reset what gc_floors records.
     * A group whose scalars may be floats sets limdd_lim_float_tol, which cmp
     * reads, with limdd_lim_float_tol_init (limdd_lims_init does for Pauli).
     * The edge weight table exists already, and limdd_nodes_init_with has
     * moved the label generation on (limdd_lim_generation; the Pauli group's
     * init moves it again, see gc_clear); from a Lace worker, before the node
     * table is made.
     */
    void (*init)(size_t nqubits, size_t body_tablesize, size_t lim_tablesize,
                 size_t stab_tablesize);
    /** SHARED. Destroy the tables, free what they hold, and zero
     *  LIMDD_LIM_IDENTITY and LIMDD_LIM_ZERO. From a Lace worker. */
    void (*quit)(void);

    /* --- collection, in the order limdd_gc runs them (qsylvan_limdd_gc.h) */

    /**
     * SHARED. Forget which buckets of the group's tables are occupied. The
     * collector has moved the label generation on just before
     * (limdd_lim_generation), so a memo of labels kept outside the tables and
     * checked against it, as the BQD's is, holds for one collection without
     * the group moving it. A group may move it as well, and the Pauli group's
     * hooks do, for callers that use its tables without a node table: its
     * gc_clear (limdd_gc_clear_lims) and its init (limdd_lims_init). So in a
     * Pauli or BQD session the generation moves twice at every collection
     * and twice at every session start, and a reader may test it only for a
     * change, as the BQD's memo does (bqd_lim_word: !=), never count its
     * moves or compare two generations by order. The collector then marks
     * LIMDD_LIM_IDENTITY and LIMDD_LIM_ZERO; a group that keeps other labels
     * or stabilisers in globals marks them here, after clearing, since no
     * edge reaches them.
     */
    void (*gc_clear)(void);
    /** SHARED. Mark a label live, and what it refers to. 0 marks nothing.
     *  Called by every marking worker at once, so with llmsset_mark. */
    void (*gc_mark_lim)(LIMDD_LIM l);
    /** SHARED. Mark a stabiliser handle (not 0) live, with its cells and the
     *  labels in them. Called as gc_mark_lim. */
    void (*gc_mark_stab)(uint64_t s);
    /** SHARED. After the last mark and before gc_rehash: free what the
     *  unmarked buckets keep outside their table, such as heap keys
     *  (llmsset_destroy_unmarked), before the buckets are handed out again. */
    void (*gc_sweep)(void);
    /**
     * SHARED. Move the weight of every marked label, and every weight the
     * group keeps in globals (the powers phase returns), into a fresh weight
     * table: wgt_table_gc_init_new, wgt_table_gc_keep, wgt_table_gc_delete_old.
     * Between marking and gc_rehash, the only window in which a LIM bucket may
     * be rewritten (limdd_gc_remap_weights). Returns the labels kept.
     */
    size_t (*gc_remap_weights)(void);
    /** SHARED. Rebuild the hash arrays of the group's tables over the marked
     *  buckets. */
    void (*gc_rehash)(void);
    /** SHARED. Whether one of the group's tables is full enough to collect,
     *  by limdd_gc_table_wants and limdd_gc_occupancy against what gc_floors
     *  recorded. Asked between operations, by every 16th limdd_gc_wanted. */
    bool (*gc_wanted)(void);
    /** SHARED. Record what the collection left in the group's tables, for
     *  gc_wanted. Last in a collection. */
    void (*gc_floors)(void);

    /* --- the scalar part ------------------------------------------------ */

    /** SHARED. The scalar lambda of the label lambda g, as an edge weight. */
    EVBDD_WGT (*weight)(LIMDD_LIM l);
    /** SHARED. The label w g for the label l = lambda g: the same group part
     *  with the scalar replaced; LIMDD_LIM_ZERO when w is EVBDD_ZERO. */
    LIMDD_LIM (*with_weight)(LIMDD_LIM l, EVBDD_WGT w);
    /** The label w I. */
    LIMDD_LIM (*scalar)(EVBDD_WGT w);
    /** SHARED. The exponents apply_basis returns are taken modulo this:
     *  limdd_eval reduces them before it calls phase. */
    uint32_t phase_order;
    /** SHARED. w^j for j < phase_order, w a primitive phase_order-th root of
     *  unity, as an interned weight: i^j for Pauli. Called with j < phase_order
     *  only. */
    EVBDD_WGT (*phase)(uint32_t j);

    /* --- the label algebra ---------------------------------------------- */

    /** a b, as matrices in that order. Zero if either is. */
    LIMDD_LIM (*mul)(LIMDD_LIM a, LIMDD_LIM b);
    /** a^-1; LIMDD_LIM_ZERO for the zero map. */
    LIMDD_LIM (*inverse)(LIMDD_LIM a);
    /** a^-1 b and a b^-1, with one division of the scalars (limdd_lim_ldiv);
     *  the divisor is not the zero map. */
    LIMDD_LIM (*ldiv)(LIMDD_LIM a, LIMDD_LIM b);
    LIMDD_LIM (*rdiv)(LIMDD_LIM a, LIMDD_LIM b);
    /** The order of note def:order, top level first: negative, 0 or positive
     *  as a precedes, equals or follows b. Float scalars are compared to
     *  limdd_lim_float_tol, as the Pauli canonical form's lim_cmp does. */
    int       (*cmp)(LIMDD_LIM a, LIMDD_LIM b);
    /** SHARED. The label, without a newline; limdd_fprintdot draws it. */
    void      (*fprint)(FILE *out, LIMDD_LIM l);

    /* --- the layer split (note lem:split) -------------------------------- */

    /**
     * Factor l, a label on qubits var..n-1, as ctl_var(gt) X_var^flip (I (x) A')
     * with gt in D_{k-1} and A' on var+1..n-1, the scalar in A'. Writes
     * *flip, *lo = A' and *hi = gt A'. The cofactors of an edge (l, t), t a
     * node at var with child edges c0 and c1, are lo c_flip and hi c_(1-flip);
     * at a level the edge skips they are lo (I,t) and hi (I,t).
     */
    void      (*split)(LIMDD_LIM l, uint32_t var, bool *flip, LIMDD_LIM *lo, LIMDD_LIM *hi);
    /** X_var, scalar 1. NULL in a group without X. */
    LIMDD_LIM (*flip_at)(uint32_t var);
    /** ctl_var(g) when g, a label on var+1..n-1, lies in D_{k-1} (scalar a
     *  power of w_q included); else 0, which is no label. */
    LIMDD_LIM (*ctl_at)(uint32_t var, LIMDD_LIM g);
    /**
     * SHARED. For l = lambda D(d) X^x acting on qubits level..n-1 only (it is
     * an error otherwise), and a basis state b over all n qubits, bit k % 64 of
     * bits[k / 64] being qubit k (LIMDD_PAULI_WORDS words): replace b by b XOR
     * x and return a j with <b| l = weight(l) phase(j mod phase_order)
     * <b XOR x|; any j, such as an unreduced digit sum, since the caller
     * reduces it. limdd_eval reads a diagram with this, so a group's sessions
     * take at most LIMDD_MAX_QUBITS = 64 LIMDD_PAULI_WORDS qubits, whatever
     * the group: a family on more needs a build with more words, or a wider
     * basis state in limdd_eval's walk.
     */
    uint32_t  (*apply_basis)(LIMDD_LIM l, uint32_t level, uint64_t *bits);

    /* --- stabilisers (note section 9) ------------------------------------ */

    /**
     * SHARED. Whether the stabiliser of the node (var, lo, hi) is {I} by a
     * test that reads only the node's own edges and its children's stored
     * bits (limdd_node_stab_is_trivial, and the flags). makenode stores the
     * answer in the node, so it must be a function of (var, lo, hi) alone,
     * which every worker interning the node computes alike; false means "not
     * known", never "not trivial". In note def:tbits terms the answer is
     * T_0, and with X the conjunction of T_0 and rho, and that one bit is all
     * the node keeps (bit 63 of its low word); with X a false bit leaves T_0
     * unknown when rho is false. A group that needs more -- T_0 on its own,
     * T_1 .. T_k, rho -- keeps all of them in the node's flags (bits 32..45,
     * k + 2 of them), through limdd_makenode_flags, which in its sessions are
     * its own: the BQD, the other user of the flags, runs under the Pauli
     * group. Note lem:trule needs T_0 of one child with T_1 of the other, and
     * cor:trivX(a) T_0 and rho of different children, so that they must come
     * from the flags; lem:tlift and cor:trivX give the other rules, and
     * cor:onechild why one trivial child is not enough at k >= 1.
     */
    bool      (*trivially_trivial)(uint32_t var, LIMDD lo, LIMDD hi);
    /**
     * Stab of the node (var, lo, hi), from s0 and s1, the stabilisers of the
     * two child targets as read at level var+1 (stab_extend over the levels
     * an edge skips); the high label enters, the low one is I or zero (note
     * prop:diag18, prop:xzero, prop:xone and lem:dead). Assumes canonical
     * children: equal targets or inequivalent ones (note thm:canon (c)).
     */
    uint64_t  (*stab_of_node)(uint32_t var, LIMDD lo, LIMDD hi, uint64_t s0, uint64_t s1);
    /** Stab(|+>_from (x) .. (x) |+>_(to-1) (x) w) from s = Stab(w), w on
     *  to..n-1: the lifted stabiliser of note thm:lift. from == to gives s. */
    uint64_t  (*stab_extend)(uint64_t s, uint32_t from, uint32_t to);

    /* --- R4 and the root edge -------------------------------------------- */

    /**
     * The least element, in the order of cmp, of the set `mode` names, for a
     * node at level var whose high label is b (on var+1..n-1), sl and sr the
     * stabilisers of its low and high child as read at var+1; for a root edge
     * at level var, b on var..n-1 and sr the stabiliser of its target as read
     * at var, sl unused (pass 1).
     *
     * NODE writes *undo, a label U on var..n-1 with
     * |0>|w0> + |1> b |w1> = U (|0>|w0> + |1> L* |w1>), L* the result: if
     * L* = f s b t with f in D_{k-1}, s in sl and t in sr, then
     * U = (I (x) s^-1) ctl_var(f^-1). The twisted coset of note prop:class,
     * and the swap of R2, are the caller's: it calls this again with b^-1,
     * and with sl and sr exchanged (note rem:makeedge (6)). EDGE writes no
     * undo (pass NULL): b and the result denote one state.
     */
    LIMDD_LIM (*min_coset)(uint32_t var, LIMDD_LIM b, uint64_t sl, uint64_t sr,
                           limdd_coset_mode_t mode, LIMDD_LIM *undo);

    /* --- gates ---------------------------------------------------------- */

    /** The gate as a label (scalar 1) if it is in the group, else 0. */
    LIMDD_LIM (*gate_label)(const limdd_gate_desc_t *g);
    /**
     * Factor l as outer inner, with outer commuting with every gate on
     * qubits[0..nq-1] (of a diagonal one if `diagonal`): the components on
     * other qubits, every diagonal component for a diagonal gate, and the
     * scalar on exact weights. Returns outer and writes *inner, so that
     * U l |v> = outer U inner |v>, and the gate's cache sees inner only.
     */
    LIMDD_LIM (*split_gate)(LIMDD_LIM l, const uint32_t *qubits, uint32_t nq, bool diagonal,
                            LIMDD_LIM *inner);

    /* --- optional fused paths -------------------------------------------- */

    /** The cofactors of e at var, L2 scaling included, as split and two
     *  products would give them. NULL: the skeleton composes those. */
    void      (*cofactors)(LIMDD e, uint32_t var, LIMDD *lo, LIMDD *hi);
} limdd_group_t;

/**
 * The Pauli group, (0, 2, X) with Hermitian words (qsylvan_limdd_pauli.h): the
 * group of the Pauli LIMDD and of the BQD, over the tables of
 * qsylvan_limdd_lim.h and qsylvan_limdd_stab.h. Its canonical form and
 * operations call those directly (canon.c, ops.c), so it leaves cmp, split,
 * flip_at, ctl_at, min_coset, gate_label, split_gate and cofactors NULL.
 */
extern const limdd_group_t limdd_group_pauli;

/** The session's group: written by limdd_nodes_init_with and limdd_nodes_quit,
 *  read-only while operations run; the Pauli group between sessions. */
extern const limdd_group_t *limdd_group;

/**
 * The session runs the Pauli group, whose functions the shared layer then
 * calls directly: the guard of every fast path, as the condition of its `if`
 * or `?:`. A macro rather than an inline function, so that the hint reaches
 * the branch: clang lowers __builtin_expect in each function before inlining,
 * and drops it when it is a return value rather than a branch condition,
 * which would lay the slow path out as the fall-through.
 */
#define limdd_group_is_pauli() SYLVAN_LIKELY(limdd_group == &limdd_group_pauli)

/**
 * Exits, naming what is wrong, unless the group's SHARED entries are set, its
 * q is at least 1 and its phase_order at least 1. limdd_nodes_init_with checks
 * the group it installs.
 */
void limdd_group_check(const limdd_group_t *group);

/* --- the session group's entries, with the Pauli group's called directly -- */

static inline EVBDD_WGT
limdd_group_weight(LIMDD_LIM l)
{
    return limdd_group_is_pauli() ? limdd_lim_weight(l) : limdd_group->weight(l);
}

static inline LIMDD_LIM
limdd_group_with_weight(LIMDD_LIM l, EVBDD_WGT w)
{
    return limdd_group_is_pauli() ? limdd_lim_make(limdd_lim_pauli(l), w)
                                  : limdd_group->with_weight(l, w);
}

static inline void
limdd_group_gc_mark_lim(LIMDD_LIM l)
{
    if (limdd_group_is_pauli()) limdd_gc_mark_lim(l);
    else limdd_group->gc_mark_lim(l);
}

static inline void
limdd_group_gc_mark_stab(uint64_t s)
{
    if (limdd_group_is_pauli()) limdd_gc_mark_stab(s);
    else limdd_group->gc_mark_stab(s);
}

static inline void
limdd_group_fprint(FILE *out, LIMDD_LIM l)
{
    if (limdd_group_is_pauli()) limdd_lim_fprint(out, l);
    else limdd_group->fprint(out, l);
}

/* --- the Pauli group's entries that live with the shared layer ------------
 *
 * The shared layer's fast paths call these as static functions of its own,
 * so that they inline as they did before there were groups; limdd_group_pauli
 * holds these exported copies.
 */

/** The Pauli group's trivially_trivial (qsylvan_limdd_node.c). */
bool limdd_pauli_group_trivially_trivial(uint32_t var, LIMDD lo, LIMDD hi);

/** The Pauli group's apply_basis (qsylvan_limdd_node.c): i^k per word. */
uint32_t limdd_pauli_group_apply_basis(LIMDD_LIM l, uint32_t level, uint64_t *bits);

#ifdef __cplusplus
}
#endif

#endif // QSYLVAN_LIMDD_GROUP_H
