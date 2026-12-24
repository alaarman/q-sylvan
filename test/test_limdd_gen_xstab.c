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
 * The stores of the generalised LIMDD (arXiv 2609.35271) with X in its group, G(k,q,X): GF(2) on
 * X-parts, the store data and their conjugation, the lift and dead stores, K', R4X, NodeStab and the
 * trivial bits (qsylvan_glimdd_gf2.h, _xstab.h, _r4x.h), against limdd_gen_oracle_m4.h, dense vectors
 * and the fixtures of benchmark/glimdd/gen_m4_fixtures.py (limdd_gen_m4_fixtures.h).
 *
 * The parts are design_m4.md 7.1's XS0 to XS10; they joined from step U0 to step U5, and XS9's SN0 and swap rows at
 * step U6 (design 8): XS0, the
 * plumbing that the later steps count and read with, XS1, GF(2) on X-parts, XS2 and XS3, the stores' data and
 * their lifted and dead stores, XS4, K', XS5, NodeStab, XS6, R4X, XS7, the trivial bits with rho, XS8, the four
 * entries of the group's table, XS9, what the flags spare, and XS10, the refusals of milestone M3 lifted:
 *   xs0  (a) at 1 and at 4 workers, two sessions in a row of the group with X on the same Lace workers,
 *        twice, Lace started anew in between: before any count the X counters read 0; after one TOGETHER
 *        task in which every worker counts, they read what was counted, and milestone M3's counters
 *        still read 0; after a session's quit no worker has an X counter block left. Off Lace, the
 *        caller's own block is read and freed too.
 *        (b) at 4 workers, rounds of a session's quit and a first count on every worker, each worker
 *        holding one more plain block of an X counter block's size than in the round before: every
 *        worker's block starts on a SYLVAN_SHARING_PAD boundary, and no two blocks share a line, nor
 *        does a block share one with a plain block allocated before or after it. One round would prove
 *        nothing, as a freed block comes straight back; the rounds move the allocator on (D23).
 *        (c) at each of the seven moduli 1, 2, 3, 4, 6, 8 and 12, a session with X (exact weights where q divides 8, floats
 *        otherwise): M4's session block holds q = 2^alpha o with o odd, and Z2 = Z_{2^alpha} and
 *        Zo = Z_o, each against its own ring made afresh; the block sits on lines of its own.
 *   xs1  GF(2) of qsylvan_glimdd_gf2.h on rows of every width from 1 bit to 64 x LIMDD_PAULI_WORDS (so
 *        at W = 2 rows whose bits and leading bits lie on both sides of bit 64), against oracles written
 *        here from the definitions: a span is enumerated as the sums of all subsets of its rows (at most
 *        2^10); its reduced echelon basis is, for each lowest bit p of a nonzero member (ascending), the
 *        one member with lowest bit p and no other such bit; a coset's least member is found by the note's
 *        order on X-parts (at the lowest qubit where two differ, the one holding it is greater).
 *        (a) echelon forms with and without provenance, two input lists with zero, repeated and dependent
 *        rows: each insert's answer against membership in the span so far; a dependent row's provenance
 *        sums its inputs to 0 and names the row itself, an independent one's is 0; every row equal to the
 *        sum of the inputs its provenance names; the rows span the inputs, leading bits strictly
 *        ascending; a reduction gives the least member of the coset and its provenance the difference;
 *        the reduced echelon form equals the basis by definition, its provenance still right.
 *        (b) forms of rank up to 64 x LIMDD_PAULI_WORDS, too large to enumerate: rows mixed from a reduced
 *        echelon basis made by construction (distinct leading bits, the other bits only at non-leading
 *        places above them), so the form's reduced echelon form must be that basis; the coordinates of a
 *        known sum of its rows, and a vector off its span.
 *        (c) coordinates over enumerated bases against the subset whose sum the vector is, and false
 *        with 0 off the span.
 *        (d) the intersection of two spans with planted common rows against the enumerated meet.
 *        (e) the null space of up to six forms against the enumerated kernel at t = 0 to 12 bits, forms
 *        with bits at t and above among them; above 12 bits, against its definition: every vector of t
 *        bits with even parities, t less the rank of the forms of them (the rank from the enumerated
 *        span), in reduced echelon form; with no forms, the unit vectors. And at t = 0 to 12, six more forms
 *        than bits, each with a bit of its own at or above t (high in the last word), so that the forms
 *        have rank above t until their bits at t and above are dropped: the kernel of their first t bits,
 *        written out here. The output is the same whether the call drops those bits or not, but a form
 *        kept whole would hold more rows than its room, which the scratch arena's gaps report in the
 *        ASan+UBSan trees (gf2.h's promise that such bits are ignored, held for memory too).
 *        Each of (d) and (e) also finds the rows past the output's room untouched and the caller's
 *        scratch depth as it was. The cases come from GLIMDD_TEST_SEED (a number; a fixed default).
 *        Of the note's statements XS1 checks none directly (design 7.2 has no row for it): R4X and K'
 *        rest on it (design 1.2's MX2, 2.2's NX3).
 *   xs2  the note's lem:l27 (design 7.2's row), on the 18 cells of design 7.3's grid with X: states w on the
 *        qubits below each level, of families with bit flips, diagonal phases or both among their
 *        stabilisers and of random ones, each also made by hand as nodes (limdd_makenode_flags, flags 0)
 *        whose state the library reads as the oracle does; the store of w interned from the brute-force
 *        group (lgo4_store of limdd_gen_oracle_m4.h).
 *        (a) glimdd_xdata_load of the store and glimdd_xdata_intern of that: the handle again, R the
 *        fibres' X-parts in reduced echelon form, every row and fibre element in the store and fixing w on
 *        the dense vector; glimdd_xdata_rep over every member of R's span against the product of the fibre
 *        elements in R's order, with that X-part, in the store and fixing w; the same on data scrambled
 *        within the _data entries' contract (each fibre element multiplied, on a side drawn at random, by a
 *        diagonal stabiliser drawn from L(S)), where the order of the factors matters on some products.
 *        (b) glimdd_xdata_conj by random E, with no X-part and with one, and once more by a second E on the
 *        conjugated data: R and every row's pivot column kept, and as a group the brute-force Stab(E w):
 *        every row and fibre element in that store and fixing E w on the dense vector, and the data put in
 *        canonical form here (Howell form, M2's glimdd_fibre_min) that store's handle.
 *   xs3  the note's lem:lift1, thm:lift, cor:lift0 and lem:dead with X, and of lem:tlift what a store shows (with X
 *        a lift's store holds X_level, so rho fails on it, the trivial group lifted too; the trivial bits are XS7's
 *        at step U5) (design 7.2's rows), on the same cells:
 *        children w (states as in xs2, and the leaf) as hand-made nodes with their stores from the brute
 *        force, and their parents made by hand with flags 0: (I -> w, I -> w), (I -> w, 0), (0, I -> w) and
 *        one level higher (I -> u, I -> u) over the first; each parent's state through the library against
 *        the oracle's.
 *        (a) ST2X by one and two levels (glimdd_stab_lift1_x, the trivial group included) against the
 *        brute-force store of the parent's state, as returned (never formed again); rem:liftsize with X: the
 *        fibres X_level and then I (x) theta of the child's exactly, the child's rows plus one per row past
 *        the top block, at k = 0 the child's very row list.
 *        (b) ST4X for |0>w and |1>w the same way, with the child's R and fibres I (x) theta exactly; the
 *        three stores of one child in turning orders, so that a cache key's kind is read; glimdd_stab_lift1
 *        and glimdd_stab_dead with X equal to the X functions, each asked first in turn, as the two share
 *        the cache; lift_x and dead_x counted once by a call that computes and not by one that hits;
 *        milestone M3's lift, relevel, pair and dead counters unmoved, its store counter moved.
 *        (c) the fixtures' lgm4_lift records: each cell's lgm4_node list built by hand in list order with
 *        the records' words (design 7.11 rule 1), the library's state of each node against the record's by
 *        the oracle, and ST2X from the node record's store, level by level down to the record's level,
 *        through the route and directly, equal by handle to the lift record's store, as stored; where the
 *        oracle holds the states, the node's and the lifted store also against the brute force.
 *        The groups enumerated stay within a budget at the default scale (the largest levels of (4,1,4)
 *        and (3,2,8) are left out); GLIMDD_TEST_SCALE=full takes every enumerable group. The cases come from
 *        GLIMDD_TEST_SEED.
 *   xs4  the note's prop:xzero, lem:kp-crt, lem:kp-two, lem:kp-odd, thm:kprime and cor:kp-stab (i), (ii), with
 *        lem:l27 through NX2 (design 7.2's rows), by glimdd_kprime_test and glimdd_kprime_data_test, whose
 *        outputs are K, K' and the parity on its basis, R(v) with x_var = 0 formed from them, Z_C, the 2-part's
 *        rounds and the odd part's cuts.
 *        (a) the node streams of limdd_gen_oracle_m4.h (lgo4_node_make), on children of 1 to 3 qubits, k <= 2,
 *        q from 1 to 24 (12 and 24 so that both parts of the CRT split run), and at W = 2 on children whose
 *        qubits lie on both sides of qubit 64: each node's children's stores from the enumeration of their
 *        groups, K' in three input modes that must agree in every field (S1 with L1; S1' as its own store with
 *        L1 = I; every third node, scrambled data of both children within the _data entries' contract, which
 *        the call must leave as they were), against lgo4_kp_brute (the lemmas read as definitions over
 *        enumerated groups), R(v) with x_var = 0 also against the node's own group and Z_C against the class
 *        of prop:class where they are affordable; the X counters kp_round_cut and kp_odd_cut moved by the
 *        cuts the outputs show.
 *        (b) the fixtures' lgm4_kp records, each on its cell's list built by hand with the records' words, the
 *        children's stores the node records' as stored, lifted by ST2X to var + 1: every field as stored,
 *        every third record again on scrambled data, and against lgo4_kp_brute where the oracle holds the
 *        states. The rows that take the children's stores from NodeStab (glimdd_stab_at on the list's nodes)
 *        wait for step U5.
 *        (c) issue 4's two instances (design 7.6), literal, by hand on stores from the enumeration, against
 *        lgo4_kp_brute, and the fixtures' records of the same nodes (the roots of ex:omega2q_a, ex:issue4b); and
 *        three rows whose K' basis starts with a vector of even parity and has an odd one after it, at (0,1,X),
 *        (1,2,X) and (0,3,X), which neither the streams nor the fixtures hold: K, K', the parity, R0 and Z_C =
 *        <w_2q> literal, and against scrambled data, lgo4_kp_brute and the class of prop:class.
 *        In (a), (b) and (c) the chain without moves (cor:r4x-kprime, glimdd_r4x_kprime_by_chain, step U4) gives the
 *        same K' in reduced echelon form and the same parity on each of its vectors. NX5's L(v) and fibre minima,
 *        which every call computes and drops, are XS5's, in NodeStab's stores. Step U5 adds to (b): the children's
 *        stores also from NodeStab and ST3X, glimdd_stab_at at var + 1 on the list's nodes, equal by handle to the
 *        node records' stores lifted.
 *   xs5  the note's rem:nodestab, prop:nodestab, thm:m4, lem:LRtheta (issue 3), lem:phases and exa:prop14-fails with X
 *        (issue 1), prop:xone and cor:r4x-xone (design 7.2's rows), by glimdd_node_stab_x and glimdd_node_stab.
 *        (a) R4X's streams on XS4's configurations (floats at q = 8 as in XS6): each node's children's stores from the
 *        enumeration and its label with a scalar drawn; NodeStab with one target where w0 = w1, and again with two (NX1
 *        to NX5 alone), nodestab_x and nodestab_x1 moved on this worker's block; the store as returned: R reduced
 *        echelon, the element with X on var first exactly where counted, every row and fibre element fixing v on the
 *        dense vector, the rest NX1 to NX5's; against the brute-force stores of Stab(v) and of its elements without X on
 *        var, by handle, and the exact bits of the store against M1's, where the node's group is affordable; else the
 *        split check (|L(v)| as the pairs of L(S0) and L(S1') with equal top digits, R(v) with x_var = 0 by the
 *        enumeration of K'); with one target, the element with X on var exactly where the two classes of L1 and of its
 *        inverse against (S0, S0) have one least element by pairs (prop:xone). Two equivalent children given as two
 *        targets are outside NodeStab's contract; there NX1 to NX5's store is compared.
 *        (b) the fixtures' 863 lgm4_node records on each cell's list built by hand with the records' words:
 *        glimdd_node_stab and glimdd_stab_at at the node's level equal by handle to the record's store, as stored, and
 *        the brute-force store where the oracle holds the state; every fibre phase even on exact cells at q = 8.
 *   xs6  the note's lem:r4x-orbit, lem:r4x-chain, lem:r4x-step, lem:r4x-scalar, rem:r4x, thm:r4x, rem:r4x-appf (the
 *        next top set's domain as lem:r4x-step (iii) and (iv) give it: one gcd step for the translations, the kernel
 *        of kappa with its lifts corrected), cor:r4x-xone, prop:deposit, prop:class, lem:normal (ii), lem:scalars and
 *        def:order with X (design 7.2's rows), by
 *        glimdd_min_coset_x (NODE) on store handles and glimdd_min_coset_x_data on store data.
 *        (a) the streams of limdd_gen_oracle_m4.h (lgo4_r4x_node_make: XS4's kinds and three more for R4X's rarer
 *        branches) on XS4's configurations, floats at q = 8 as the streams' states carry odd powers of w_16 there
 *        (design 0.6); each node's children's stores from the enumeration, its label with a scalar drawn, the
 *        twisted run on the inverse label against (s0, s0) where w0 = w1: the label against the least element of the
 *        class by pairs of members of the two groups up to D_{k-1} (lgo4_class_pairs, every node), of M1's formula
 *        class and of M1's TRUE class where affordable, the untwisted run against the untwisted class (unfolded
 *        children w1 = h w0 included) and the better of the two runs against the whole class; each run's undo on
 *        dense vectors and its witness L* = f s0 b s1 (f in D_{k-1}, s0 and s1 fixing w0 and w1) read back from the
 *        undo; Z_C through the body on the stores loaded in the test's frame (whose label and undo must be NODE's)
 *        against the classes' scalar groups; the twisted flag; skippable by the node's group iff the untwisted label
 *        is I; cor:r4x-xone's criterion against the two classes' minima and the node's group; every third node again
 *        on data scrambled within the _data entries' contract, with rows to spare (xs4_scramble) and with none
 *        (xs6_scramble_min), the same labels and Z_C, each run's own undo and witness right, the data unchanged;
 *        on the default seed each of the counters r4x_oddcoset, r4x_half, r4x_em_keep, r4x_em_fix, r4x_em_drop and
 *        r4x_oddlift moved (branch coverage; no sum is printed).
 *        (b) the fixtures' 411 lgm4_r4x records, on each cell's list built by hand with the records' words (design
 *        7.11 rule 1), the children's stores the node records' as stored, lifted by ST2X: the least label (by handle
 *        on exact weights; group part by handle and scalar within 1e-9 on floats), Z_C, the skip, and where the
 *        record has one target the twisted candidate and the twisted flag; against the class by pairs, with the
 *        undo and witness, where the oracle holds the states.
 *        (c) literal rows on stores from the enumeration, no node made: MX4 (b)'s B+ (design 1.9); the paper issues'
 *        regressions that R4X reaches (design 7.6): issue 1 by exa:prop14-fails (b) and (c), issue 2 by exa:omega2q
 *        (a) and (c) at q = 2 on exact weights and at q = 4 and 8 on floats; a row where a pivot's multiple is
 *        needed (lem:r4x-step (iv)); and the fixtures' records of the roots of ex:omega2q_a and ex:omega2q_c.
 *   xs7  the note's def:tbits (rho), lem:trule with X, lem:tlift (rho), cor:trivX (a) and (b) (design 7.2's rows), TBX by
 *        glimdd_tflags.
 *        (a) on every node of (b) and (c): each KT_i set holds T_i, and rho known holds R(v) = {}, by the bits the node's
 *        exact store says (computed on the X path with no flag test, so that a wrong flag cannot vouch for itself),
 *        against the brute force where the oracle holds the state; at q = 1 every KT_i set.
 *        (b) each cell's lgm4_node list built by hand with TBX's words: each word equal to the record's flags exactly,
 *        bit 63 KT_0 and rho of it, glimdd_node_stab equal by handle to the record's store; the nodes where TBX4's
 *        chi/2d test is reached counted by q.
 *        (c) design 1.9's literal rows built by hand below the top call (design 7.11 rule 4), the top call
 *        limdd_makenode_flags with TBX's word: B, C and D at (3,0,4,X), K at (5,0,4,X), K4 at (4,0,4,X), rho_read at
 *        (2,0,4,X): every word, the top node's amplitudes, and its store the row's and the brute force's; TBX4's guard
 *        on two nodes whose labels lie outside their level (M2's module test's pattern, and one where only the label's
 *        top qubit stops the decode), in a Debug build with no decode's assert.
 *   xs8  design 0.3's four entries with X through limdd_group against the direct calls (trivially_trivial and bit 63,
 *        stab_of_node, stab_extend at every level, min_coset NODE on a drawn label), on the fixtures' lists built with
 *        TBX's words; min_coset's EDGE mode is step U6's.
 *   xs9  design 7.8's flag row: glimdd_stab_at of a node with KT_0 and rho at its own level computes no store
 *        (nodestab_x and the three tables' counts unmoved, flag_trivial_x moved by one) and is the trivial group; one
 *        level up it is not (lem:tlift). And its lift row (step U8): a lift by ST2X at k = 0 makes one root cell, one
 *        list cell and one body cell, level by level from the leaf's trivial group in a fresh session, and at most
 *        those, the rows shared, on the stores of the k = 0 fixture lists' nodes.
 *   xs10 the refusals of milestone M3's ST1 and ST3 lifted (design 7.1's XS10): in forked children, glimdd_node_stab and
 *        glimdd_stab_at with X come back, silent, with the stores of design fix/logs/probe_ca13.log.
 *   xs11 on floats at (0,2,X), a high scalar between one and two bands from 1: NodeStab, which used to stop the run
 *        there, gives the store of |+00>.
 * XS0 and XS1 make no node. XS2 and XS3 compare the library's stores with brute-force stores of states the
 * test picks (design 7.11 rule 6) and with the fixtures' records on lists built by hand with their words
 * (rule 1), where every node has the list's orientation; no comparison here reads a label, an edge or a
 * store that R2's node order decides. XS4 likewise: its stores come from the enumeration of states it picks
 * (rule 6) or from the records as stored on lists built by hand (rule 1), its labels are made here, and no
 * part of it calls MakeEdge or reads a node the library oriented; K' and the rest are functions of those
 * stores and labels. So does XS6: R4X's label, undo and Z_C are functions of the two stores and the label, all
 * made here or read from records on lists built by hand, and its literal rows make no node (rule 4). XS5 likewise:
 * NodeStab's store is a function of the two stores, the label and whether the targets are one, made here from the
 * enumeration (rule 6), and in (b) the records' nodes on lists built by hand in list order with their words (rule 1).
 * XS7 to XS9 build each list by hand in list order in one task of a fresh session with TBX's words, which equal the
 * records' (design 7.1's XS7 row), so every node has the list's orientation and its records' stores hold as stored;
 * XS7's literal rows are built by hand below the top call (rule 4), whose two edges have one target, so no R2 decision
 * is left; XS10 makes one node of one live edge. XS11 calls MakeEdge on two edges with one
 * target too. No other part calls MakeEdge but XS9's swap row (U6), whose two children are
 * made by hand in a fresh session on 1 worker, the first made with the lower index (asserted, rule 1), so the swap it
 * reads is that order's; it compares counters only, and its SN0 row reads the lists' nodes as built.
 * A fixture record that names a target off its cell's list, or a node record that cannot be built, fails by name
 * and is not read further, the records that name such a node in turn, and the part goes on to the next record;
 * its count of records read then falls short of the fixtures' and its count assert fails too (design 7's
 * convention (b)).
 *
 * GLIMDD_TEST_WORKERS (1 to 8) is the Lace workers of XS0 (c) and of the sessions of XS1 to XS9 and XS11, whose work
 * runs on one worker; XS0 (a) and (b) name their own counts, and XS10's children run one worker. GLIMDD_TEST_PARTS runs the parts it names
 * (design 7's conventions).
 */

#include <inttypes.h>
#include <math.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include <lace.h>
#include <sylvan.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_gf2.h"
#include "qsylvan_glimdd_ops.h"
#include "qsylvan_glimdd_r4x.h"
#include "qsylvan_glimdd_stab.h"
#include "qsylvan_glimdd_xstab.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_m4_fixtures.h"
#include "limdd_gen_oracle_m4.h"
#include "limdd_gen_session.h"

#define XS0_MAX_WORKERS 8

/* What the leaves of a TOGETHER task leave for the part, each in its own slot, by worker. */
static uintptr_t xs0_block[XS0_MAX_WORKERS];
static _Atomic(uint32_t) xs0_bad;
static lgs_mark_t xs0_go, xs0_done[XS0_MAX_WORKERS];

/* The part's session again on the same workers: its quit, and a new init of the same spec. */
static void
xs0_session_again(const lgs_session_t *S)
{
    handoff_all();
    limdd_nodes_quit();
    const limdd_group_spec_t spec = { .k = S->k, .q = S->q, .x = S->x };
    limdd_nodes_init_with(glimdd_group(spec), S->n, S->node_t, S->body_t, S->lim_t, S->stab_t);
    handoff_all();
}

/* The X counters as glimdd_xstats_read sums them, against r4x_miss and dead_x and 0 elsewhere; M3's all 0. */
static int
xs0_expect(uint64_t r4x_miss, uint64_t dead_x, const char *when)
{
    glimdd_xstats_t s, want;
    memset(&s, 0, sizeof(s));
    memset(&want, 0, sizeof(want));
    want.r4x_miss = r4x_miss;
    want.dead_x = dead_x;
    glimdd_xstats_read(&s);
    int bad = 0;
#define XS0_FIELD(f)                                                                                           \
    if (s.f != want.f) {                                                                                       \
        fprintf(stderr, "xs0: %s: X counter %s reads %" PRIu64 ", not %" PRIu64 "\n", when, #f, s.f, want.f); \
        bad = 1;                                                                                               \
    }
    GLIMDD_XSTATS_FIELDS(XS0_FIELD)
#undef XS0_FIELD
    glimdd_stats_t m3;
    memset(&m3, 0, sizeof(m3));
    glimdd_stats_read(&m3);
#define XS0_M3FIELD(f)                                                                                         \
    if (m3.f != 0) {                                                                                           \
        fprintf(stderr, "xs0: %s: M3's counter %s reads %" PRIu64 ", not 0\n", when, #f, m3.f);                \
        bad = 1;                                                                                               \
    }
    GLIMDD_STATS_FIELDS(XS0_M3FIELD)
#undef XS0_M3FIELD
    test_assert(bad == 0);
    return 0;
}

/* --- (a) counters of 0 in two sessions in a row ------------------------------------------------- */

/* Every worker counts r4x_miss once and dead_x twice. */
VOID_TASK_1(xs0_count_task, int, unused)
{
    (void)unused;
    lgs_mark_take(&xs0_go);
    const unsigned me = (unsigned)LACE_WORKER_ID;
    GLIMDD_XCOUNT(r4x_miss);
    GLIMDD_XCOUNT(dead_x);
    GLIMDD_XCOUNT(dead_x);
    if (me < XS0_MAX_WORKERS) xs0_block[me] = (uintptr_t)glimdd_xtls_block;
    if (me < XS0_MAX_WORKERS) lgs_mark_give(&xs0_done[me]);
}

/* After a session's quit, no worker has an X counter block. */
VOID_TASK_1(xs0_cleared_task, int, unused)
{
    (void)unused;
    if (glimdd_xtls_block != NULL) atomic_fetch_add(&xs0_bad, 1);
}

static int
xs0_counters_session(const lgs_session_t *S)
{
    const unsigned w = lace_workers();
    test_assert(w == S->workers && w <= XS0_MAX_WORKERS);
    test_assert(glimdd_session.x);
    for (int session = 0; session < 2; session++) {
        if (session == 1) {
            xs0_session_again(S);
            atomic_store(&xs0_bad, 0);
            TOGETHER(xs0_cleared_task, 0);
            test_assert(atomic_load(&xs0_bad) == 0);
        }
        if (xs0_expect(0, 0, session == 0 ? "a session, before any count" : "the next session, before any count")) return 1;
        memset(xs0_block, 0, sizeof(xs0_block));
        lgs_mark_give(&xs0_go);
        TOGETHER(xs0_count_task, 0);
        for (unsigned i = 0; i < w; i++) lgs_mark_take(&xs0_done[i]);
        if (xs0_expect(w, 2 * (uint64_t)w, "after a count on every worker")) return 1;
        for (unsigned i = 0; i < w; i++) test_assert(xs0_block[i] != 0);
        /* A read changes nothing. */
        if (xs0_expect(w, 2 * (uint64_t)w, "read again")) return 1;
    }
    return 0;
}

static int
xs0_counters(void)
{
    static const unsigned workers[] = { 1, 4 };
    for (size_t i = 0; i < sizeof(workers) / sizeof(workers[0]); i++) {
        for (int again = 0; again < 2; again++) {
            lgs_session_t S = lgs_session_of(2, 1, 4, QISQ2_MAP, xs0_counters_session);
            S.x = true;
            S.workers = workers[i];
            if (lgs_session_run(&S)) return 1;
        }
        printf("xs0 (a): %u worker(s): four sessions with X, two by two on the same workers, read X counters of 0 before"
               " any count and what was counted after one; M3's counters 0 throughout\n",
               workers[i]);
    }

    /* Off Lace the caller has a block of its own, which the read adds and the quit frees. */
    if (xs0_expect(0, 0, "off Lace, before any count")) return 1;
    GLIMDD_XCOUNT(swap);
    test_assert(glimdd_xtls_block != NULL);
    glimdd_xstats_t s;
    memset(&s, 0, sizeof(s));
    glimdd_xstats_read(&s);
    test_assert(s.swap == 1 && s.r4x_miss == 0);
    glimdd_x_session_quit();
    test_assert(glimdd_xtls_block == NULL);
    if (xs0_expect(0, 0, "off Lace, after the quit")) return 1;
    printf("xs0 (a): off Lace, the caller's own X counter block read and freed\n");
    return 0;
}

/* --- (b) the blocks against the lines ---------------------------------------------------------- */

#define XS0_ROUNDS 8
#define XS0_LINE_WORKERS 4

/* The plain blocks each worker holds in a round: those before its first count, and one after it. */
static void *xs0_plain[XS0_MAX_WORKERS][XS0_ROUNDS + 1];

VOID_TASK_1(xs0_lines_task, int, held)
{
    lgs_mark_take(&xs0_go);
    const unsigned me = (unsigned)LACE_WORKER_ID;
    if (me >= XS0_MAX_WORKERS) {
        atomic_fetch_add(&xs0_bad, 1);
        return;
    }
    for (int i = 0; i < held; i++) xs0_plain[me][i] = malloc(sizeof(glimdd_xblock_t));
    GLIMDD_XCOUNT(lift_x);
    xs0_block[me] = (uintptr_t)glimdd_xtls_block;
    xs0_plain[me][held] = malloc(sizeof(glimdd_xblock_t));
    lgs_mark_give(&xs0_done[me]);
}

VOID_TASK_1(xs0_lines_free_task, int, held)
{
    lgs_mark_take(&xs0_go);
    const unsigned me = (unsigned)LACE_WORKER_ID;
    if (me >= XS0_MAX_WORKERS) return;
    for (int i = 0; i <= held; i++) {
        free(xs0_plain[me][i]);
        xs0_plain[me][i] = NULL;
    }
    lgs_mark_give(&xs0_done[me]);
}

/* Whether the bytes [a, a + n) and [b, b + m) touch a common line. */
static bool
xs0_share_line(uintptr_t a, size_t n, uintptr_t b, size_t m)
{
    const uintptr_t pad = SYLVAN_SHARING_PAD;
    return !((a + n - 1) / pad < b / pad || (b + m - 1) / pad < a / pad);
}

static int
xs0_lines_check(unsigned w, int held, int round)
{
    const size_t size = sizeof(glimdd_xblock_t);
    for (unsigned a = 0; a < w; a++) {
        test_assert(xs0_block[a] != 0);
        if (xs0_block[a] % SYLVAN_SHARING_PAD != 0) {
            fprintf(stderr, "xs0 (b): round %d: worker %u's X counter block at %#" PRIxPTR " is not on a line of %d bytes\n", round,
                    a, xs0_block[a], (int)SYLVAN_SHARING_PAD);
            return 1;
        }
        for (unsigned b = 0; b < w; b++) {
            if (b != a && xs0_share_line(xs0_block[a], size, xs0_block[b], size)) {
                fprintf(stderr, "xs0 (b): round %d: the X counter blocks of workers %u and %u share a line\n", round, a, b);
                return 1;
            }
            for (int i = 0; i <= held; i++) {
                test_assert(xs0_plain[b][i] != NULL);
                if (xs0_share_line(xs0_block[a], size, (uintptr_t)xs0_plain[b][i], size)) {
                    fprintf(stderr, "xs0 (b): round %d: worker %u's X counter block shares a line with a plain block of worker %u (%s)\n",
                            round, a, b, i == held ? "allocated after it" : "allocated before it");
                    return 1;
                }
            }
        }
    }
    return 0;
}

static int
xs0_lines_session(const lgs_session_t *S)
{
    const unsigned w = lace_workers();
    test_assert(w == XS0_LINE_WORKERS);
    atomic_store(&xs0_bad, 0);
    for (int round = 0; round < XS0_ROUNDS; round++) {
        if (round > 0) xs0_session_again(S);
        memset(xs0_block, 0, sizeof(xs0_block));
        lgs_mark_give(&xs0_go);
        TOGETHER(xs0_lines_task, round);
        for (unsigned i = 0; i < w; i++) lgs_mark_take(&xs0_done[i]);
        test_assert(atomic_load(&xs0_bad) == 0);
        if (xs0_lines_check(w, round, round)) return 1;
        lgs_mark_give(&xs0_go);
        TOGETHER(xs0_lines_free_task, round);
        for (unsigned i = 0; i < w; i++) lgs_mark_take(&xs0_done[i]);
    }
    return 0;
}

static int
xs0_lines(void)
{
    lgs_session_t S = lgs_session_of(2, 1, 4, QISQ2_MAP, xs0_lines_session);
    S.x = true;
    S.workers = XS0_LINE_WORKERS;
    if (lgs_session_run(&S)) return 1;
    printf("xs0 (b): %d workers, %d rounds of a quit and a first count, 0 to %d plain blocks held before it and one after:"
           " every X counter block on a line of %d bytes, none sharing one\n",
           XS0_LINE_WORKERS, XS0_ROUNDS, XS0_ROUNDS - 1, (int)SYLVAN_SHARING_PAD);
    return 0;
}

/* --- (c) the session block ----------------------------------------------------------------------- */

/* Whether two rings are the same, field by field. */
static bool
xs0_zn_equal(const glimdd_zn_t *a, const glimdd_zn_t *b)
{
    return a->N == b->N && a->p == b->p && a->e == b->e && a->mask == b->mask && a->rcp == b->rcp;
}

static int
xs0_sblock_session(const lgs_session_t *S)
{
    test_assert(glimdd_session.x && glimdd_session.q == S->q);
    const glimdd_xsession_t *B = &glimdd_xsession;
    test_assert((uintptr_t)B % SYLVAN_SHARING_PAD == 0);
    /* q = 2^alpha o with o odd, from the session's q, here by halving. */
    uint32_t alpha = 0, o = S->q;
    while (o % 2 == 0) {
        o /= 2;
        alpha++;
    }
    if (B->alpha != alpha || B->o != o) {
        fprintf(stderr, "xs0 (c): q = %u: the block holds alpha = %u, o = %u, not %u and %u\n", S->q, B->alpha, B->o, alpha, o);
        return 1;
    }
    glimdd_zn_t Z2, Zo;
    memset(&Z2, 0, sizeof(Z2));
    memset(&Zo, 0, sizeof(Zo));
    zn_init(&Z2, UINT32_C(1) << alpha);
    zn_init(&Zo, o);
    test_assert(B->Z2.N == (UINT32_C(1) << alpha) && B->Zo.N == o);
    test_assert(xs0_zn_equal(&B->Z2, &Z2) && xs0_zn_equal(&B->Zo, &Zo));
    /* Z_{2^alpha} is a chain ring over 2 for alpha >= 1, and Z_1 is no prime power; Z_o likewise over o's prime. */
    test_assert(alpha == 0 ? B->Z2.p == 0 : (B->Z2.p == 2 && B->Z2.e == alpha));
    test_assert(B->Z2.mask == (UINT32_C(1) << alpha) - 1);
    test_assert(o == 1 ? B->Zo.p == 0 : B->Zo.p % 2 == 1);
    return 0;
}

static int
xs0_sblock(void)
{
    static const uint32_t qs[] = { 1, 2, 3, 4, 6, 8, 12 };
    for (size_t i = 0; i < sizeof(qs) / sizeof(qs[0]); i++) {
        const int backend = 8 % qs[i] == 0 ? QISQ2_MAP : COMP_HASHMAP;
        lgs_session_t S = lgs_session_of(2, 1, qs[i], backend, xs0_sblock_session);
        S.x = true;
        if (lgs_session_run(&S)) return 1;
    }
    printf("xs0 (c): seven sessions with X, at q = 1, 2, 3, 4, 6, 8 and 12, on exact weights where q divides 8 and on floats"
           " otherwise: the session block holds alpha, o and the rings Z_{2^alpha} and Z_o, on lines of its own\n");
    return 0;
}

static int
xs0(void)
{
    if (xs0_counters()) return 1;
    if (xs0_lines()) return 1;
    if (xs0_sblock()) return 1;
    return 0;
}

/* --- XS1: GF(2) against enumeration ------------------------------------------------------------- */

#define XS1_BITS (64u * (uint32_t)LIMDD_PAULI_WORDS)
#define XS1_IN 10                       /* rows of an enumerated span: 2^10 sums at most */
#define XS1_ENUM (UINT32_C(1) << 12)    /* room of an enumeration: a span's 2^10 sums, a kernel's 2^12 vectors */
#define XS1_NT 12                       /* the null space is enumerated up to t = 12 bits */
#define XS1_GUARD 2                     /* rows past an output's room, which a call must leave as they were */
#define XS1_CASES 4u                    /* cases per width in (a), (c) and (d) */
#define XS1_SHOWN 12                    /* failures described on stderr */

static uint64_t xs1_seed = UINT64_C(0x5853310131);

typedef struct {
    uint64_t rng;
    uint64_t checks, fails;
    glimdd_xmask_t *e1, *e2, *e3;       /* enumerations, XS1_ENUM rows each */
} xs1_t;

/* The cases' generator (splitmix64), from GLIMDD_TEST_SEED or the default. */
static uint64_t
xs1_rand(xs1_t *X)
{
    uint64_t z = (X->rng += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

static uint32_t
xs1_below(xs1_t *X, uint32_t n)
{
    return n == 0 ? 0 : (uint32_t)(xs1_rand(X) % n);
}

static void
xs1_check(xs1_t *X, bool ok, const char *part, const char *what, uint32_t m, uint32_t c)
{
    X->checks++;
    if (ok) return;
    if (X->fails < XS1_SHOWN) fprintf(stderr, "xs1 (%s): %s (rows of %u bits, case %u)\n", part, what, m, c);
    X->fails++;
}

/* The oracle's own bit operations: bit j of a row is bit j % 64 of word j / 64, qubit j, the top-most at j = 0. */
static bool
xs1_bit(const glimdd_xmask_t *x, uint32_t j)
{
    return (x->w[j / 64] >> (j % 64)) & 1;
}

static void
xs1_set(glimdd_xmask_t *x, uint32_t j)
{
    x->w[j / 64] |= UINT64_C(1) << (j % 64);
}

static void
xs1_add(glimdd_xmask_t *dst, const glimdd_xmask_t *src)
{
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) dst->w[i] ^= src->w[i];
}

static bool
xs1_is0(const glimdd_xmask_t *x)
{
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++)
        if (x->w[i] != 0) return false;
    return true;
}

static bool
xs1_eq(const glimdd_xmask_t *a, const glimdd_xmask_t *b)
{
    return memcmp(a, b, sizeof(*a)) == 0;
}

/* The lowest bit of x, by a scan; XS1_BITS if x has none. */
static uint32_t
xs1_low(const glimdd_xmask_t *x)
{
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) {
        if (x->w[i] == 0) continue;
        uint32_t b = 0;
        while (!((x->w[i] >> b) & 1)) b++;
        return 64 * i + b;
    }
    return XS1_BITS;
}

/* The parity of the bits that x and y share. */
static uint32_t
xs1_parity(const glimdd_xmask_t *x, const glimdd_xmask_t *y)
{
    uint32_t p = 0;
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++)
        for (uint64_t v = x->w[i] & y->w[i]; v != 0; v &= v - 1) p ^= 1;
    return p;
}

/* The note's order on X-parts, top-most qubit first: at the lowest bit where a and b differ, the one holding it is the greater. */
static int
xs1_order(const glimdd_xmask_t *a, const glimdd_xmask_t *b)
{
    glimdd_xmask_t d = *a;
    xs1_add(&d, b);
    const uint32_t j = xs1_low(&d);
    if (j == XS1_BITS) return 0;
    return xs1_bit(a, j) ? 1 : -1;
}

/* Some total order, to sort and search enumerations: the words as numbers, the last word first. */
static int
xs1_qcmp(const void *pa, const void *pb)
{
    const glimdd_xmask_t *a = (const glimdd_xmask_t *)pa, *b = (const glimdd_xmask_t *)pb;
    for (uint32_t i = LIMDD_PAULI_WORDS; i-- > 0;)
        if (a->w[i] != b->w[i]) return a->w[i] < b->w[i] ? -1 : 1;
    return 0;
}

/* n rows sorted, repeats dropped; the number left. */
static uint32_t
xs1_sort(glimdd_xmask_t *v, uint32_t n)
{
    if (n == 0) return 0;
    qsort(v, n, sizeof(*v), xs1_qcmp);
    uint32_t k = 1;
    for (uint32_t i = 1; i < n; i++)
        if (!xs1_eq(&v[i], &v[k - 1])) v[k++] = v[i];
    return k;
}

static bool
xs1_member(const glimdd_xmask_t *x, const glimdd_xmask_t *set, uint32_t n)
{
    return n > 0 && bsearch(x, set, n, sizeof(*x), xs1_qcmp) != NULL;
}

/* The span of n rows (n <= XS1_IN): the sums of all their subsets, sorted and without repeats, into out; its size. */
static uint32_t
xs1_span(uint32_t n, const glimdd_xmask_t *rows, glimdd_xmask_t *out)
{
    glimdd_xmask_t sum;
    memset(&sum, 0, sizeof(sum));
    out[0] = sum;
    for (uint32_t s = 1; s < (UINT32_C(1) << n); s++) {
        /* subset s of the Gray order differs from the one before in row b alone */
        uint32_t b = 0;
        while (!((s >> b) & 1)) b++;
        xs1_add(&sum, &rows[b]);
        out[s] = sum;
    }
    return xs1_sort(out, UINT32_C(1) << n);
}

/* The rank of a space of n members, n a power of two. */
static uint32_t
xs1_rank(uint32_t n)
{
    uint32_t r = 0;
    while ((UINT32_C(1) << r) < n) r++;
    return r;
}

/*
 * The reduced echelon basis of a space from the definition: the leading bits are the lowest bits of the nonzero
 * members; for each of them, ascending, the one member whose only leading bit it is. s: the n members. The basis goes to
 * out; returns its size, or UINT32_MAX if a leading bit has not exactly one such member (s is no space).
 */
static uint32_t
xs1_rref_def(uint32_t n, const glimdd_xmask_t *s, glimdd_xmask_t *out)
{
    glimdd_xmask_t leads;
    memset(&leads, 0, sizeof(leads));
    for (uint32_t i = 0; i < n; i++)
        if (!xs1_is0(&s[i])) xs1_set(&leads, xs1_low(&s[i]));
    uint32_t r = 0;
    for (uint32_t p = 0; p < XS1_BITS; p++) {
        if (!xs1_bit(&leads, p)) continue;
        glimdd_xmask_t only;
        memset(&only, 0, sizeof(only));
        xs1_set(&only, p);
        uint32_t found = 0, at = 0;
        for (uint32_t i = 0; i < n; i++) {
            glimdd_xmask_t g = s[i];
            for (uint32_t k = 0; k < LIMDD_PAULI_WORDS; k++) g.w[k] &= leads.w[k];
            if (xs1_eq(&g, &only)) {
                found++;
                at = i;
            }
        }
        if (found != 1) return UINT32_MAX;
        out[r++] = s[at];
    }
    return r;
}

/* Whether n rows are nonzero with strictly ascending lowest bits. */
static bool
xs1_is_echelon(uint32_t n, const glimdd_xmask_t *v)
{
    for (uint32_t i = 0; i < n; i++) {
        const uint32_t l = xs1_low(&v[i]);
        if (l == XS1_BITS || (i > 0 && l <= xs1_low(&v[i - 1]))) return false;
    }
    return true;
}

/* Whether n rows are a reduced echelon form: an echelon form whose every lowest bit is in no other row. */
static bool
xs1_is_rref(uint32_t n, const glimdd_xmask_t *v)
{
    if (!xs1_is_echelon(n, v)) return false;
    for (uint32_t i = 0; i < n; i++)
        for (uint32_t j = 0; j < n; j++)
            if (j != i && xs1_bit(&v[j], xs1_low(&v[i]))) return false;
    return true;
}

/* The sum of the rows of a that ca names (bit i: a[i]) and of the rows of b that cb names; false if a bit names no row. */
static bool
xs1_comb(uint32_t na, const glimdd_xmask_t *a, const glimdd_xmask_t *ca, uint32_t nb, const glimdd_xmask_t *b,
         const glimdd_xmask_t *cb, glimdd_xmask_t *sum)
{
    memset(sum, 0, sizeof(*sum));
    for (uint32_t j = 0; j < XS1_BITS; j++) {
        if (xs1_bit(ca, j)) {
            if (j >= na) return false;
            xs1_add(sum, &a[j]);
        }
        if (xs1_bit(cb, j)) {
            if (j >= nb) return false;
            xs1_add(sum, &b[j]);
        }
    }
    return true;
}

/*
 * A random row of m bits in one of five shapes: dense; one to three bits; dense on the 16 bits around bit 64 where m > 64
 * (else the top 16); dense above a random bit; one bit.
 */
static void
xs1_row(xs1_t *X, uint32_t m, glimdd_xmask_t *x)
{
    memset(x, 0, sizeof(*x));
    const uint32_t shape = xs1_below(X, 5);
    if (shape == 1 || shape == 4) {
        const uint32_t nb = shape == 4 ? 1 : 1 + xs1_below(X, 3);
        for (uint32_t i = 0; i < nb; i++) xs1_set(x, xs1_below(X, m));
        return;
    }
    uint32_t lo = 0, hi = m;
    if (shape == 2) {
        lo = m > 64 ? 56 : (m > 16 ? m - 16 : 0);
        hi = m > 64 ? (m < 72 ? m : 72) : m;
    } else if (shape == 3) {
        lo = xs1_below(X, m);
    }
    for (uint32_t j = lo; j < hi; j++)
        if (xs1_rand(X) & 1) xs1_set(x, j);
}

/* n rows of m bits: fresh rows mostly, now and then a zero row, a repeat or a sum of earlier rows. */
static void
xs1_inputs(xs1_t *X, uint32_t m, uint32_t n, glimdd_xmask_t *in)
{
    for (uint32_t i = 0; i < n; i++) {
        const uint32_t kind = i == 0 ? xs1_below(X, 4) : xs1_below(X, 6);
        memset(&in[i], 0, sizeof(in[i]));
        if (kind <= 2) {
            xs1_row(X, m, &in[i]);
        } else if (kind == 4) {
            in[i] = in[xs1_below(X, i)];
        } else if (kind == 5) {
            for (uint32_t j = 0; j < i; j++)
                if (xs1_rand(X) & 1) xs1_add(&in[i], &in[j]);
        }
        /* kind 3: the zero row */
    }
}

/* Each row of the form is the sum of the inputs its provenance names (sa of a, sb of b given so far). */
static void
xs1_rows_named(xs1_t *X, const glimdd_gf2_t *F, uint32_t sa, const glimdd_xmask_t *a, uint32_t sb, const glimdd_xmask_t *b,
               const char *part, uint32_t m, uint32_t c)
{
    for (uint32_t r = 0; r < F->n; r++) {
        glimdd_xmask_t sum;
        memset(&sum, 0, sizeof(sum));
        const bool named = xs1_comb(sa, a, &F->ca[r], sb, b, &F->cb[r], &sum);
        xs1_check(X, named && xs1_eq(&sum, &F->v[r]), part, "a row is not the sum of the inputs its provenance names", m, c);
    }
}

typedef struct {
    uint64_t forms, straddle, inserts, dependent, reductions, large_rows, coords, meets, nontrivial, kernels, wide;
} xs1_counts_t;

/* Whether a row has bits on both sides of bit 64, or two rows of a form have their lowest bits on both sides. */
static bool
xs1_straddles(uint32_t n, const glimdd_xmask_t *v)
{
    bool below = false, above = false;
    for (uint32_t i = 0; i < n; i++) {
        if (xs1_is0(&v[i])) continue;
        const uint32_t l = xs1_low(&v[i]);
        bool high = false;
        for (uint32_t j = 64; j < XS1_BITS; j++) high = high || xs1_bit(&v[i], j);
        if (l < 64 && high) return true;
        below = below || l < 64;
        above = above || l >= 64;
    }
    return below && above;
}

/* (a) Echelon forms with and without provenance on n <= XS1_IN rows of m bits, case c. */
static void
xs1_forms(xs1_t *X, uint32_t m, uint32_t c, xs1_counts_t *K)
{
    const uint32_t n = 1 + xs1_below(X, XS1_IN), na = xs1_below(X, n + 1), nb = n - na;
    glimdd_xmask_t in[XS1_IN], zero;
    memset(in, 0, sizeof(in));
    memset(&zero, 0, sizeof(zero));
    xs1_inputs(X, m, n, in);
    const glimdd_xmask_t *A = in, *B = in + na;
    const glimdd_frame_t fr = glimdd_scratch_open();
    glimdd_gf2_t F = glimdd_gf2_alloc(n, true), G = glimdd_gf2_alloc(n, false);
    K->forms++;
    if (xs1_straddles(n, in)) K->straddle++;
    for (uint32_t i = 0; i < n; i++) {
        const bool in_a = i < na;
        const uint32_t idx = in_a ? i : i - na, sa = in_a ? i + 1 : na, sb = in_a ? 0 : i + 1 - na;
        glimdd_xmask_t own, dca, dcb;
        memset(&own, 0, sizeof(own));
        xs1_set(&own, idx);
        memset(&dca, 0xa5, sizeof(dca));
        memset(&dcb, 0xa5, sizeof(dcb));
        /* the other list's provenance: none, or an explicit 0 */
        const glimdd_xmask_t *other = (xs1_rand(X) & 1) ? &zero : NULL;
        const uint32_t ns = xs1_span(i, in, X->e1);
        const bool want = !xs1_member(&in[i], X->e1, ns);
        const bool got = glimdd_gf2_insert(&F, &in[i], in_a ? &own : other, in_a ? other : &own, &dca, &dcb);
        const bool got_plain = glimdd_gf2_insert(&G, &in[i], NULL, NULL, NULL, NULL);
        K->inserts++;
        if (!want) K->dependent++;
        xs1_check(X, got == want, "a", "an insert's answer is not membership in the span so far", m, c);
        xs1_check(X, got_plain == want, "a", "an insert without provenance: its answer is not membership in the span so far", m, c);
        if (got) {
            xs1_check(X, xs1_is0(&dca) && xs1_is0(&dcb), "a", "an independent row's dep_ca and dep_cb are not 0", m, c);
        } else {
            glimdd_xmask_t sum;
            memset(&sum, 0, sizeof(sum));
            const bool named = xs1_comb(sa, A, &dca, sb, B, &dcb, &sum);
            xs1_check(X, named && xs1_is0(&sum), "a", "a dependent row's provenance does not sum its inputs to 0", m, c);
            xs1_check(X, xs1_bit(in_a ? &dca : &dcb, idx), "a", "a dependent row's provenance does not name the row itself", m, c);
        }
        const uint32_t ns1 = xs1_span(i + 1, in, X->e2);
        const bool sized = F.n == xs1_rank(ns1);
        xs1_check(X, sized, "a", "the form's rows are not as many as the rank of the rows given", m, c);
        if (!sized) break;
        const uint32_t nf = xs1_span(F.n, F.v, X->e3);
        xs1_check(X, xs1_is_echelon(F.n, F.v), "a", "the form's leading bits are not strictly ascending", m, c);
        xs1_check(X, nf == ns1 && memcmp(X->e2, X->e3, (size_t)ns1 * sizeof(glimdd_xmask_t)) == 0, "a",
                  "the form does not span the rows given", m, c);
        xs1_check(X, G.n == F.n && memcmp(G.v, F.v, (size_t)F.n * sizeof(glimdd_xmask_t)) == 0, "a",
                  "the forms with and without provenance differ", m, c);
        xs1_rows_named(X, &F, sa, A, sb, B, "a", m, c);
    }

    /* Reductions: the least member of the coset, and the provenance of what was taken off, both sides or one. */
    const uint32_t ns = xs1_span(n, in, X->e1);
    for (uint32_t k = 0; k < 6 && F.n == xs1_rank(ns); k++) {
        glimdd_xmask_t x;
        memset(&x, 0, sizeof(x));
        if (k % 3 == 2) x = X->e1[xs1_below(X, ns)];
        else xs1_row(X, m, &x);
        glimdd_xmask_t least = x;
        for (uint32_t s = 0; s < ns; s++) {
            glimdd_xmask_t y = x;
            xs1_add(&y, &X->e1[s]);
            if (xs1_order(&y, &least) < 0) least = y;
        }
        glimdd_xmask_t v = x, v1 = x, v2 = x, v3 = x, ca, cb, ca1, cb2, sum, diff = x;
        memset(&ca, 0, sizeof(ca));
        memset(&cb, 0, sizeof(cb));
        memset(&ca1, 0, sizeof(ca1));
        memset(&cb2, 0, sizeof(cb2));
        memset(&sum, 0, sizeof(sum));
        glimdd_gf2_reduce(&F, &v, &ca, &cb);
        glimdd_gf2_reduce(&F, &v1, &ca1, NULL);
        glimdd_gf2_reduce(&F, &v2, NULL, &cb2);
        glimdd_gf2_reduce(&G, &v3, NULL, NULL);
        K->reductions++;
        xs1_check(X, xs1_eq(&v, &least), "a", "a reduction is not the least member of its coset", m, c);
        xs1_check(X, xs1_eq(&v1, &v) && xs1_eq(&v2, &v) && xs1_eq(&v3, &v), "a",
                  "a reduction with one provenance or none differs from one with both", m, c);
        xs1_check(X, xs1_eq(&ca1, &ca) && xs1_eq(&cb2, &cb), "a", "a reduction's provenance on one side differs from both sides'",
                  m, c);
        xs1_add(&diff, &v);
        const bool named = xs1_comb(na, A, &ca, nb, B, &cb, &sum);
        xs1_check(X, named && xs1_eq(&sum, &diff), "a", "a reduction's provenance does not sum to what it took off", m, c);
    }

    /* The reduced echelon form against the basis by definition. */
    glimdd_xmask_t want[XS1_IN];
    memset(want, 0, sizeof(want));
    const uint32_t r = xs1_rref_def(ns, X->e1, want);
    xs1_check(X, r != UINT32_MAX, "a", "the oracle: an enumerated span is no space", m, c);
    if (r != UINT32_MAX && F.n == r) {
        glimdd_gf2_rref(&F);
        glimdd_gf2_rref(&G);
        xs1_check(X, F.n == r && memcmp(F.v, want, (size_t)r * sizeof(glimdd_xmask_t)) == 0, "a",
                  "the reduced echelon form is not the basis by definition", m, c);
        xs1_check(X, G.n == r && memcmp(G.v, want, (size_t)r * sizeof(glimdd_xmask_t)) == 0, "a",
                  "the reduced echelon form without provenance is not the basis by definition", m, c);
        xs1_rows_named(X, &F, na, A, nb, B, "a", m, c);
    }
    glimdd_scratch_close(fr);
}

/*
 * (b) A form of rank t, up to the width: a reduced echelon basis made by construction (t distinct leading bits, each row
 * its leading bit and random bits above it that lead no row), rows mixed from it (row i the basis row pi(i) plus random
 * ones of later places of pi) and now and then a dependent row; the form's reduced echelon form must be that basis.
 */
static void
xs1_large(xs1_t *X, uint32_t t, uint32_t c, xs1_counts_t *K)
{
    const size_t room = 2 * (size_t)XS1_BITS + 16;
    glimdd_xmask_t *basis = (glimdd_xmask_t *)calloc(room, sizeof(glimdd_xmask_t));
    glimdd_xmask_t *rows = (glimdd_xmask_t *)calloc(room, sizeof(glimdd_xmask_t));
    uint32_t *pi = (uint32_t *)calloc(XS1_BITS + 1, sizeof(uint32_t));
    bool *dep = (bool *)calloc(room, sizeof(bool));
    xs1_check(X, basis != NULL && rows != NULL && pi != NULL && dep != NULL, "b", "out of memory", XS1_BITS, c);
    if (basis == NULL || rows == NULL || pi == NULL || dep == NULL) {
        free(basis);
        free(rows);
        free(pi);
        free(dep);
        return;
    }
    glimdd_xmask_t leads;
    memset(&leads, 0, sizeof(leads));
    for (uint32_t chosen = 0; chosen < t;) {
        const uint32_t p = xs1_below(X, XS1_BITS);
        if (xs1_bit(&leads, p)) continue;
        xs1_set(&leads, p);
        chosen++;
    }
    for (uint32_t p = 0, i = 0; p < XS1_BITS; p++) {
        if (!xs1_bit(&leads, p)) continue;
        xs1_set(&basis[i], p);
        for (uint32_t q = p + 1; q < XS1_BITS; q++)
            if (!xs1_bit(&leads, q) && (xs1_rand(X) & 1)) xs1_set(&basis[i], q);
        i++;
    }
    xs1_check(X, xs1_is_rref(t, basis), "b", "the oracle: the basis made is not in reduced echelon form", t, c);
    for (uint32_t i = 0; i < t; i++) pi[i] = i;
    for (uint32_t i = t; i > 1; i--) {
        const uint32_t j = xs1_below(X, i), s = pi[i - 1];
        pi[i - 1] = pi[j];
        pi[j] = s;
    }
    uint32_t n = 0, extra = 0;
    for (uint32_t i = 0; i < t; i++) {
        rows[n] = basis[pi[i]];
        for (uint32_t j = i + 1; j < t; j++)
            if (xs1_rand(X) & 1) xs1_add(&rows[n], &basis[pi[j]]);
        dep[n++] = false;
        if (extra < 8 && xs1_below(X, 8) == 0) {
            /* a dependent row: a sum of rows so far (none, one or several) */
            memset(&rows[n], 0, sizeof(rows[n]));
            for (uint32_t j = 0; j < n; j++)
                if (xs1_below(X, 3) == 0) xs1_add(&rows[n], &rows[j]);
            dep[n++] = true;
            extra++;
        }
    }
    const uint32_t na = n / 2, nb = n - na;
    const glimdd_xmask_t *A = rows, *B = rows + na;
    const glimdd_frame_t fr = glimdd_scratch_open();
    glimdd_gf2_t F = glimdd_gf2_alloc(n, true);
    for (uint32_t i = 0; i < n; i++) {
        const bool in_a = i < na;
        const uint32_t idx = in_a ? i : i - na, sa = in_a ? i + 1 : na, sb = in_a ? 0 : i + 1 - na;
        glimdd_xmask_t own, dca, dcb;
        memset(&own, 0, sizeof(own));
        xs1_set(&own, idx);
        memset(&dca, 0xa5, sizeof(dca));
        memset(&dcb, 0xa5, sizeof(dcb));
        const bool got = glimdd_gf2_insert(&F, &rows[i], in_a ? &own : NULL, in_a ? NULL : &own, &dca, &dcb);
        K->large_rows++;
        xs1_check(X, got == !dep[i], "b", "an insert's answer is not the row's independence by construction", t, c);
        if (!got && dep[i]) {
            glimdd_xmask_t sum;
            memset(&sum, 0, sizeof(sum));
            const bool named = xs1_comb(sa, A, &dca, sb, B, &dcb, &sum);
            xs1_check(X, named && xs1_is0(&sum) && xs1_bit(in_a ? &dca : &dcb, idx), "b",
                      "a dependent row's provenance does not sum to 0 or does not name the row", t, c);
        }
    }
    xs1_check(X, F.n == t && xs1_is_echelon(F.n, F.v), "b", "the form is not an echelon form of rank t", t, c);
    xs1_rows_named(X, &F, na, A, nb, B, "b", t, c);
    glimdd_gf2_rref(&F);
    xs1_check(X, F.n == t && memcmp(F.v, basis, (size_t)t * sizeof(glimdd_xmask_t)) == 0, "b",
              "the reduced echelon form is not the basis it was mixed from", t, c);
    xs1_rows_named(X, &F, na, A, nb, B, "b", t, c);

    /* Coordinates over the basis made: of a known sum of its rows, and of a vector off its span. */
    for (uint32_t k = 0; k < 6; k++) {
        glimdd_xmask_t c0, v, got;
        memset(&c0, 0, sizeof(c0));
        memset(&v, 0, sizeof(v));
        memset(&got, 0xa5, sizeof(got));
        for (uint32_t i = 0; i < t; i++)
            if (xs1_rand(X) & 1) {
                xs1_set(&c0, i);
                xs1_add(&v, &basis[i]);
            }
        K->coords++;
        const bool in = glimdd_gf2_coords(t, basis, &v, &got);
        xs1_check(X, in && xs1_eq(&got, &c0), "b", "the coordinates of a known sum of the basis are wrong", t, c);
        if (t < XS1_BITS) {
            /* plus a bit that leads no row: no member of the span has its lowest bit there */
            uint32_t q = xs1_below(X, XS1_BITS);
            while (xs1_bit(&leads, q)) q = (q + 1) % XS1_BITS;
            glimdd_xmask_t off = v, none;
            memset(&none, 0, sizeof(none));
            memset(&got, 0xa5, sizeof(got));
            off.w[q / 64] ^= UINT64_C(1) << (q % 64);
            K->coords++;
            const bool out = glimdd_gf2_coords(t, basis, &off, &got);
            xs1_check(X, !out && xs1_eq(&got, &none), "b", "a vector off the span has coordinates, or c is not 0", t, c);
        }
    }
    glimdd_scratch_close(fr);
    free(basis);
    free(rows);
    free(pi);
    free(dep);
}

/* (c) Coordinates over an enumerated basis, case c. */
static void
xs1_coords(xs1_t *X, uint32_t m, uint32_t c, xs1_counts_t *K)
{
    const uint32_t n = xs1_below(X, XS1_IN + 1);
    glimdd_xmask_t in[XS1_IN], basis[XS1_IN];
    memset(in, 0, sizeof(in));
    memset(basis, 0, sizeof(basis));
    xs1_inputs(X, m, n, in);
    const uint32_t ns = xs1_span(n, in, X->e1), t = xs1_rref_def(ns, X->e1, basis);
    xs1_check(X, t != UINT32_MAX, "c", "the oracle: an enumerated span is no space", m, c);
    if (t == UINT32_MAX) return;
    for (uint32_t k = 0; k < 6; k++) {
        glimdd_xmask_t v, got;
        memset(&v, 0, sizeof(v));
        memset(&got, 0xa5, sizeof(got));
        if (k % 2 == 0) v = X->e1[xs1_below(X, ns)];
        else xs1_row(X, m, &v);
        const bool in_span = xs1_member(&v, X->e1, ns);
        /* the coordinates by definition: the subset of the basis whose sum is v */
        uint32_t found = 0, which = 0;
        for (uint32_t s = 0; s < (UINT32_C(1) << t); s++) {
            glimdd_xmask_t sum;
            memset(&sum, 0, sizeof(sum));
            for (uint32_t i = 0; i < t; i++)
                if ((s >> i) & 1) xs1_add(&sum, &basis[i]);
            if (xs1_eq(&sum, &v)) {
                found++;
                which = s;
            }
        }
        glimdd_xmask_t want;
        memset(&want, 0, sizeof(want));
        want.w[0] = which;
        K->coords++;
        const bool got_in = glimdd_gf2_coords(t, basis, &v, &got);
        xs1_check(X, found == (in_span ? 1u : 0u), "c", "the oracle: membership and the subset sums disagree", m, c);
        xs1_check(X, got_in == in_span, "c", "the answer of coordinates is not membership", m, c);
        xs1_check(X, xs1_eq(&got, &want), "c", "the coordinates are not the subset whose sum is v (0 off the span)", m, c);
    }
}

/* (d) The intersection of two spans with planted common rows, case c. */
static void
xs1_meet(xs1_t *X, uint32_t m, uint32_t c, xs1_counts_t *K)
{
    glimdd_xmask_t pool[3], U[7], V[7], want[7], out[7 + XS1_GUARD], guard;
    memset(pool, 0, sizeof(pool));
    memset(U, 0, sizeof(U));
    memset(V, 0, sizeof(V));
    memset(want, 0, sizeof(want));
    memset(out, 0xa5, sizeof(out));
    memset(&guard, 0xa5, sizeof(guard));
    const uint32_t np = xs1_below(X, 4), nu = xs1_below(X, 8), nv = xs1_below(X, 8);
    for (uint32_t i = 0; i < np; i++) xs1_row(X, m, &pool[i]);
    for (uint32_t l = 0; l < 2; l++) {
        glimdd_xmask_t *L = l == 0 ? U : V;
        const uint32_t nl = l == 0 ? nu : nv;
        for (uint32_t i = 0; i < nl; i++) {
            /* a common row, a sum of common rows, a fresh row, or a repeat or the zero row */
            const uint32_t kind = xs1_below(X, 6);
            memset(&L[i], 0, sizeof(L[i]));
            if (kind <= 1 && np > 0) {
                L[i] = pool[xs1_below(X, np)];
            } else if (kind == 2) {
                for (uint32_t j = 0; j < np; j++)
                    if (xs1_rand(X) & 1) xs1_add(&L[i], &pool[j]);
            } else if (kind == 5 && i > 0 && (xs1_rand(X) & 1)) {
                L[i] = L[xs1_below(X, i)];
            } else if (kind != 5) {
                xs1_row(X, m, &L[i]);
            }
        }
    }
    const uint32_t su = xs1_span(nu, U, X->e1), sv = xs1_span(nv, V, X->e2);
    uint32_t sm = 0;
    for (uint32_t i = 0, j = 0; i < su && j < sv;) {
        const int o = xs1_qcmp(&X->e1[i], &X->e2[j]);
        if (o == 0) {
            X->e3[sm++] = X->e1[i];
            i++;
            j++;
        } else if (o < 0) {
            i++;
        } else {
            j++;
        }
    }
    const uint32_t r = xs1_rref_def(sm, X->e3, want), room = nu < nv ? nu : nv;
    xs1_check(X, r != UINT32_MAX && r <= room, "d", "the oracle: the enumerated meet is no space, or too large", m, c);
    if (r == UINT32_MAX || r > room) return;
    const size_t depth = glimdd_scratch_depth();
    K->meets++;
    const uint32_t got = glimdd_gf2_intersect(nu, U, nv, V, out);
    if (r > 0) K->nontrivial++;
    xs1_check(X, got == r && memcmp(out, want, (size_t)r * sizeof(glimdd_xmask_t)) == 0, "d",
              "the intersection is not the reduced echelon basis of the enumerated meet", m, c);
    bool kept = true;
    for (uint32_t i = room; i < room + XS1_GUARD; i++) kept = kept && xs1_eq(&out[i], &guard);
    xs1_check(X, kept, "d", "the intersection wrote past min(nu, nv) rows", m, c);
    xs1_check(X, glimdd_scratch_depth() == depth, "d", "the intersection left a frame open", m, c);
}

/* (e) The null space of up to six forms of all bits at t <= XS1_NT, against the enumerated kernel. */
static void
xs1_null_small(xs1_t *X, uint32_t t, uint32_t c, xs1_counts_t *K)
{
    glimdd_xmask_t f[6], want[XS1_NT], out[XS1_NT + XS1_GUARD], guard;
    memset(f, 0, sizeof(f));
    memset(want, 0, sizeof(want));
    memset(out, 0xa5, sizeof(out));
    memset(&guard, 0xa5, sizeof(guard));
    const uint32_t nf = xs1_below(X, 7);
    for (uint32_t i = 0; i < nf; i++) xs1_row(X, (xs1_rand(X) & 1) && t > 0 ? t : XS1_BITS, &f[i]);
    uint32_t nk = 0;
    for (uint32_t s = 0; s < (UINT32_C(1) << t); s++) {
        glimdd_xmask_t x;
        memset(&x, 0, sizeof(x));
        x.w[0] = s;
        bool even = true;
        for (uint32_t i = 0; i < nf; i++) even = even && xs1_parity(&x, &f[i]) == 0;
        if (even) X->e1[nk++] = x;
    }
    nk = xs1_sort(X->e1, nk);
    const uint32_t r = xs1_rref_def(nk, X->e1, want);
    xs1_check(X, r != UINT32_MAX, "e", "the oracle: the enumerated kernel is no space", t, c);
    if (r == UINT32_MAX) return;
    const size_t depth = glimdd_scratch_depth();
    K->kernels++;
    const uint32_t got = glimdd_gf2_nullspace(nf, f, t, out);
    xs1_check(X, got == r && memcmp(out, want, (size_t)r * sizeof(glimdd_xmask_t)) == 0, "e",
              "the null space is not the reduced echelon basis of the enumerated kernel", t, c);
    bool kept = true;
    for (uint32_t i = t; i < t + XS1_GUARD; i++) kept = kept && xs1_eq(&out[i], &guard);
    xs1_check(X, kept, "e", "the null space wrote past t rows", t, c);
    xs1_check(X, glimdd_scratch_depth() == depth, "e", "the null space left a frame open", t, c);
}

/*
 * (e) At t <= XS1_NT, t + 6 forms, form j with bit XS1_BITS - 1 - j of its own; below t the even forms j also have
 * bit j, and bit j + 1 where j + 1 < t. Whole, the forms have rank t + 6, more than the t rows the call may hold; on
 * their first t bits each pair (j, j + 1) asks c_j = c_{j + 1} and a lone last even bit asks it 0, so the kernel's
 * reduced echelon basis is e_j + e_{j + 1} for each even j with j + 1 < t, written out here.
 */
static void
xs1_null_wide(xs1_t *X, uint32_t t, xs1_counts_t *K)
{
    glimdd_xmask_t f[XS1_NT + 6], want[XS1_NT], out[XS1_NT + XS1_GUARD], guard;
    memset(f, 0, sizeof(f));
    memset(want, 0, sizeof(want));
    memset(out, 0xa5, sizeof(out));
    memset(&guard, 0xa5, sizeof(guard));
    const uint32_t nf = t + 6;
    uint32_t r = 0;
    for (uint32_t j = 0; j < nf; j++) {
        xs1_set(&f[j], XS1_BITS - 1 - j);
        if (j >= t || j % 2 != 0) continue;
        xs1_set(&f[j], j);
        if (j + 1 >= t) continue;
        xs1_set(&f[j], j + 1);
        xs1_set(&want[r], j);
        xs1_set(&want[r], j + 1);
        r++;
    }
    const size_t depth = glimdd_scratch_depth();
    K->kernels++;
    K->wide++;
    const uint32_t got = glimdd_gf2_nullspace(nf, f, t, out);
    xs1_check(X, got == r && memcmp(out, want, (size_t)r * sizeof(glimdd_xmask_t)) == 0, "e",
              "with more forms than bits, each with a bit at or above t, the null space is not the kernel of their first t bits",
              t, 0);
    bool kept = true;
    for (uint32_t i = t; i < t + XS1_GUARD; i++) kept = kept && xs1_eq(&out[i], &guard);
    xs1_check(X, kept, "e", "the null space wrote past t rows", t, 0);
    xs1_check(X, glimdd_scratch_depth() == depth, "e", "the null space left a frame open", t, 0);
}

/* (e) Above XS1_NT bits: the null space of up to eight forms against its definition; with no forms, the unit vectors. */
static void
xs1_null_large(xs1_t *X, uint32_t t, uint32_t c, xs1_counts_t *K)
{
    glimdd_xmask_t f[8], low[8], guard;
    memset(f, 0, sizeof(f));
    memset(low, 0, sizeof(low));
    memset(&guard, 0xa5, sizeof(guard));
    glimdd_xmask_t *out = (glimdd_xmask_t *)malloc(((size_t)t + XS1_GUARD) * sizeof(glimdd_xmask_t));
    xs1_check(X, out != NULL, "e", "out of memory", t, c);
    if (out == NULL) return;
    memset(out, 0xa5, ((size_t)t + XS1_GUARD) * sizeof(glimdd_xmask_t));
    const uint32_t nf = c == 0 ? 0 : xs1_below(X, 9);
    for (uint32_t i = 0; i < nf; i++) {
        xs1_row(X, (xs1_rand(X) & 1) ? t : XS1_BITS, &f[i]);
        for (uint32_t j = 0; j < t; j++)
            if (xs1_bit(&f[i], j)) xs1_set(&low[i], j);
    }
    const uint32_t rank = xs1_rank(xs1_span(nf, low, X->e1));
    const size_t depth = glimdd_scratch_depth();
    K->kernels++;
    const uint32_t got = glimdd_gf2_nullspace(nf, f, t, out);
    xs1_check(X, got == t - rank, "e", "the null space's dimension is not t less the rank of the forms", t, c);
    if (got <= t) {
        xs1_check(X, xs1_is_rref(got, out), "e", "the null space is not in reduced echelon form", t, c);
        bool within = true, even = true;
        for (uint32_t i = 0; i < got; i++) {
            within = within && xs1_low(&out[i]) < t;
            for (uint32_t j = t; j < XS1_BITS; j++) within = within && !xs1_bit(&out[i], j);
            for (uint32_t k = 0; k < nf; k++) even = even && xs1_parity(&out[i], &f[k]) == 0;
        }
        xs1_check(X, within, "e", "a null space vector has a bit at t or above", t, c);
        xs1_check(X, even, "e", "a null space vector has an odd parity with a form", t, c);
        if (nf == 0) {
            bool unit = got == t;
            for (uint32_t i = 0; unit && i < t; i++) {
                glimdd_xmask_t e;
                memset(&e, 0, sizeof(e));
                xs1_set(&e, i);
                unit = xs1_eq(&out[i], &e);
            }
            xs1_check(X, unit, "e", "with no forms the null space is not the unit vectors", t, c);
        }
    }
    bool kept = true;
    for (uint32_t i = t; i < t + XS1_GUARD; i++) kept = kept && xs1_eq(&out[i], &guard);
    xs1_check(X, kept, "e", "the null space wrote past t rows", t, c);
    xs1_check(X, glimdd_scratch_depth() == depth, "e", "the null space left a frame open", t, c);
    free(out);
}

/* The parts' lines: the checks and failures since the last line. */
static void
xs1_line(const xs1_t *X, uint64_t *checks, uint64_t *fails, const char *line)
{
    printf("%s; %" PRIu64 " checks, %" PRIu64 " failed\n", line, X->checks - *checks, X->fails - *fails);
    *checks = X->checks;
    *fails = X->fails;
}

static int
xs1_session(const lgs_session_t *S)
{
    (void)S;
    xs1_t X;
    memset(&X, 0, sizeof(X));
    X.rng = xs1_seed;
    X.e1 = (glimdd_xmask_t *)malloc(XS1_ENUM * sizeof(glimdd_xmask_t));
    X.e2 = (glimdd_xmask_t *)malloc(XS1_ENUM * sizeof(glimdd_xmask_t));
    X.e3 = (glimdd_xmask_t *)malloc(XS1_ENUM * sizeof(glimdd_xmask_t));
    if (X.e1 == NULL || X.e2 == NULL || X.e3 == NULL) {
        fprintf(stderr, "xs1: out of memory\n");
        free(X.e1);
        free(X.e2);
        free(X.e3);
        return 1;
    }
    const size_t depth = glimdd_scratch_depth();
    xs1_counts_t K;
    memset(&K, 0, sizeof(K));
    uint64_t checks = 0, fails = 0;
    char line[512];

    for (uint32_t m = 1; m <= XS1_BITS; m++)
        for (uint32_t c = 0; c < XS1_CASES; c++) xs1_forms(&X, m, c, &K);
    /* A form with room for no row takes the zero row, which needs none. */
    {
        const glimdd_frame_t fr = glimdd_scratch_open();
        glimdd_gf2_t E = glimdd_gf2_alloc(0, false);
        glimdd_xmask_t z;
        memset(&z, 0, sizeof(z));
        xs1_check(&X, !glimdd_gf2_insert(&E, &z, NULL, NULL, NULL, NULL) && E.n == 0, "a", "a form of no room took the zero row",
                  1, 0);
        glimdd_scratch_close(fr);
    }
    /* What the cases must reach: dependent rows, and at two words rows across the word boundary. */
    xs1_check(&X, K.dependent > 0 && (XS1_BITS <= 64 || K.straddle > 0), "a", "the cases reach no dependent row, or none across bit 64",
              XS1_BITS, 0);
    snprintf(line, sizeof(line),
             "xs1 (a): seed %" PRIu64 ", rows of 1 to %u bits, %u cases a width: %" PRIu64 " forms with provenance and as many"
             " without (%" PRIu64 " with rows or leading bits on both sides of bit 64), %" PRIu64 " inserts (%" PRIu64
             " dependent), %" PRIu64 " reductions, against enumerated spans and cosets",
             xs1_seed, XS1_BITS, XS1_CASES, K.forms, K.straddle, K.inserts, K.dependent, K.reductions);
    xs1_line(&X, &checks, &fails, line);

    static const uint32_t ranks[] = { 0, 1, 2, 13, 31, 32, 33, 63, 64, 65, 100, 127, 128 };
    uint32_t nranks = 0;
    for (size_t i = 0; i < sizeof(ranks) / sizeof(ranks[0]); i++) {
        if (ranks[i] > XS1_BITS) continue;
        nranks++;
        for (uint32_t c = 0; c < 3; c++) xs1_large(&X, ranks[i], c, &K);
    }
    snprintf(line, sizeof(line),
             "xs1 (b): %u ranks from 0 to %u, 3 forms each: %" PRIu64 " rows inserted, the reduced echelon form equal to the"
             " basis made, coordinates over it",
             nranks, XS1_BITS, K.large_rows);
    xs1_line(&X, &checks, &fails, line);

    const uint64_t c0 = K.coords;
    for (uint32_t m = 1; m <= XS1_BITS; m++)
        for (uint32_t c = 0; c < XS1_CASES; c++) xs1_coords(&X, m, c, &K);
    snprintf(line, sizeof(line),
             "xs1 (c): rows of 1 to %u bits, %u cases a width: %" PRIu64 " coordinates over enumerated bases, in and off the span",
             XS1_BITS, XS1_CASES, K.coords - c0);
    xs1_line(&X, &checks, &fails, line);

    for (uint32_t m = 1; m <= XS1_BITS; m++)
        for (uint32_t c = 0; c < XS1_CASES; c++) xs1_meet(&X, m, c, &K);
    xs1_check(&X, K.nontrivial > 0 && K.nontrivial < K.meets, "d", "the cases reach no nonzero meet, or no zero one", XS1_BITS, 0);
    snprintf(line, sizeof(line),
             "xs1 (d): rows of 1 to %u bits, %u cases a width: %" PRIu64 " intersections (%" PRIu64 " nonzero) against the"
             " enumerated meet",
             XS1_BITS, XS1_CASES, K.meets, K.nontrivial);
    xs1_line(&X, &checks, &fails, line);

    const uint32_t tsmall = XS1_NT < XS1_BITS ? XS1_NT : XS1_BITS;
    for (uint32_t t = 0; t <= tsmall; t++)
        for (uint32_t c = 0; c < 8; c++) xs1_null_small(&X, t, c, &K);
    for (uint32_t t = tsmall + 1; t <= XS1_BITS; t++)
        for (uint32_t c = 0; c < 2; c++) xs1_null_large(&X, t, c, &K);
    for (uint32_t t = 0; t <= tsmall; t++) xs1_null_wide(&X, t, &K);
    snprintf(line, sizeof(line),
             "xs1 (e): %" PRIu64 " null spaces, t from 0 to %u: against the enumerated kernel up to %u bits, against the"
             " definition above, the unit vectors with no forms; %" PRIu64 " of them with six more forms than bits, each"
             " with a bit of its own at or above t, against the kernel written out",
             K.kernels, XS1_BITS, tsmall, K.wide);
    xs1_line(&X, &checks, &fails, line);

    free(X.e1);
    free(X.e2);
    free(X.e3);
    test_assert(glimdd_scratch_depth() == depth);
    test_assert(X.fails == 0);
    return 0;
}

static int
xs1(void)
{
    const char *s = getenv("GLIMDD_TEST_SEED");
    if (s != NULL) {
        char *end = NULL;
        xs1_seed = strtoull(s, &end, 0);
        if (*s == '\0' || *end != '\0') {
            fprintf(stderr, "GLIMDD_TEST_SEED takes a number, not %s\n", s);
            return 1;
        }
    }
    /* GF(2) reads no session state; the session gives the work a Lace worker, whose arena its quit frees. */
    lgs_session_t S = lgs_session_of(2, 0, 2, QISQ2_MAP, xs1_session);
    S.x = true;
    if (lgs_session_run(&S)) return 1;
    return 0;
}

/* --- XS2 and XS3: store data, conjugation, lifts and dead stores ---------------------------------- */

#define XS_SHOWN 12                     /* failures described on stderr, per part */
#define XS_FAMILIES 16                  /* the state families of xs_state */
#define XS_KEYS 4096                    /* STABEXT keys a session of XS3 remembers */
#define XS_FIX_MAX_NODES 128            /* the most nodes of one fixture cell (100) */

/* The cells of design 7.3's grid with X: (n, k, q), the states on the qubits below each level. */
typedef struct {
    uint32_t n, k, q;
} xs_cell_t;

static const xs_cell_t xs_cells[] = {
    { 4, 0, 1 }, { 4, 1, 1 }, { 4, 2, 1 }, { 4, 3, 1 }, { 4, 0, 2 }, { 4, 1, 2 }, { 4, 2, 2 }, { 4, 3, 2 }, { 4, 0, 4 },
    { 4, 1, 4 }, { 3, 0, 3 }, { 3, 1, 3 }, { 3, 2, 3 }, { 3, 0, 8 }, { 3, 1, 8 }, { 3, 2, 8 }, { 3, 0, 6 }, { 3, 1, 6 },
};
#define XS_NCELL (sizeof(xs_cells) / sizeof(xs_cells[0]))

/* GLIMDD_TEST_SEED as XS2 and XS3 read it, and the largest group (modulo phase) a brute-force store enumerates. */
static uint64_t xs23_seed = UINT64_C(0x5853320233);
static uint64_t xs_budget = UINT64_C(1) << 21;

/* What a part counts, and how it fails: each check that fails is named with where it was made. */
typedef struct {
    const char *part;
    uint64_t rng;
    uint64_t checks, fails;
    char where[200];
} xs_run_t;

static uint64_t
xs_rand(xs_run_t *X)
{
    uint64_t z = (X->rng += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

static uint32_t
xs_below(xs_run_t *X, uint32_t n)
{
    return n == 0 ? 0 : (uint32_t)(xs_rand(X) % n);
}

static bool
xs_check(xs_run_t *X, bool ok, const char *what)
{
    X->checks++;
    if (ok) return true;
    if (X->fails < XS_SHOWN) fprintf(stderr, "%s: %s: %s\n", X->part, X->where, what);
    X->fails++;
    return false;
}

/* The same place on each of a part's runs. */
static void
xs_where(xs_run_t *const *runs, uint32_t nruns, const char *where)
{
    for (uint32_t i = 0; i < nruns; i++) snprintf(runs[i]->where, sizeof(runs[i]->where), "%s", where);
}

/* The part's line: what it ran, its checks and failures since the last line. */
static void
xs_line(xs_run_t *X, uint64_t *checks, uint64_t *fails, const char *line)
{
    printf("%s; %" PRIu64 " checks, %" PRIu64 " failed\n", line, X->checks - *checks, X->fails - *fails);
    *checks = X->checks;
    *fails = X->fails;
}

/* GLIMDD_TEST_SEED and GLIMDD_TEST_SCALE=full (every enumerable group). 1 on a bad value. */
static int
xs23_env(void)
{
    const char *s = getenv("GLIMDD_TEST_SEED");
    if (s != NULL) {
        char *end = NULL;
        xs23_seed = strtoull(s, &end, 0) ^ UINT64_C(0x5853320233);
        if (*s == '\0' || *end != '\0') {
            fprintf(stderr, "GLIMDD_TEST_SEED takes a number, not %s\n", s);
            return 1;
        }
    }
    const char *f = getenv("GLIMDD_TEST_SCALE");
    if (f != NULL && strcmp(f, "full") == 0) xs_budget = LGO_ENUM_MAX;
    return 0;
}

/* Whether the brute force may enumerate G: enumerable, and within the scale's budget. */
static bool
xs_affordable(const lgo_group_t *G)
{
    return G->enumerable && G->size <= xs_budget;
}

/* --- States, and hand-made nodes of them ------------------------------------------------------------ */

/* An amplitude a + b i with small integers a, b: exact on qisq2, and a float the table holds exactly. */
typedef struct {
    int8_t re, im;
} xs_amp_t;

static const char *const xs_family[XS_FAMILIES] = {
    "basis 0",   "basis",     "plus",      "ghz",       "ghz i",     "quadratic", "coset",     "product",
    "x-sym",     "x-anti",    "x-twist",   "sparse",    "dense",     "dead high", "two terms", "quadratic'",
};

/* i^e for e mod 4. */
static xs_amp_t
xs_ipow(uint32_t e)
{
    static const int8_t re[4] = { 1, 0, -1, 0 }, im[4] = { 0, 1, 0, -1 };
    const xs_amp_t a = { re[e % 4], im[e % 4] };
    return a;
}

static xs_amp_t
xs_amul(xs_amp_t a, xs_amp_t b)
{
    const xs_amp_t r = { (int8_t)(a.re * b.re - a.im * b.im), (int8_t)(a.re * b.im + a.im * b.re) };
    return r;
}

static bool
xs_is_zero(const xs_amp_t *v, uint32_t N)
{
    for (uint32_t y = 0; y < N; y++)
        if (v[y].re != 0 || v[y].im != 0) return false;
    return true;
}

/* The bit of qubit i (the top-most is 0) in a basis index of m qubits, as the oracle numbers them. */
static uint32_t
xs_qbit(uint32_t m, uint32_t i)
{
    return UINT32_C(1) << (m - 1 - i);
}

/* A random amplitude of {0, 1, -1, i, -i}, 0 with odds `zero` in 8. */
static xs_amp_t
xs_rand_unit(xs_run_t *X, uint32_t zero)
{
    if (xs_below(X, 8) < zero) {
        const xs_amp_t z = { 0, 0 };
        return z;
    }
    return xs_ipow(xs_below(X, 4));
}

/*
 * State s of the families, on m qubits (2^m amplitudes, the top-most qubit in the highest bit): states with
 * bit flips, diagonal phases and both among their stabilisers, and states with few or none. Nonzero.
 */
static void
xs_state(xs_run_t *X, uint32_t m, uint32_t s, xs_amp_t *v)
{
    const uint32_t N = UINT32_C(1) << m, half = N / 2;
    memset(v, 0, (size_t)N * sizeof(xs_amp_t));
    const xs_amp_t one = { 1, 0 };
    if (m == 0) {
        v[0] = one;
        return;
    }
    uint32_t c[LGO_MAX_QUBITS], c2[LGO_MAX_QUBITS][LGO_MAX_QUBITS];
    for (uint32_t i = 0; i < m; i++) {
        c[i] = xs_below(X, 4);
        for (uint32_t j = 0; j < m; j++) c2[i][j] = xs_below(X, 4);
    }
    switch (s) {
    case 0: v[0] = one; break;
    case 1: v[xs_below(X, N)] = one; break;
    case 2:
        for (uint32_t y = 0; y < N; y++) v[y] = one;
        break;
    case 3:
    case 4:
        v[0] = one;
        v[N - 1] = s == 3 ? one : xs_ipow(1);
        break;
    case 5:
    case 15:
        /* i^f(y), f quadratic in the bits of y. */
        for (uint32_t y = 0; y < N; y++) {
            uint32_t e = 0;
            for (uint32_t i = 0; i < m; i++) {
                if (!(y & xs_qbit(m, i))) continue;
                e += c[i];
                for (uint32_t j = i + 1; j < m; j++)
                    if (y & xs_qbit(m, j)) e += c2[i][j];
            }
            v[y] = xs_ipow(e);
        }
        break;
    case 6: {
        /* A coset of a random subspace, with linear phases i^f on it. */
        uint32_t basis[LGO_MAX_QUBITS], r = xs_below(X, m + 1), shift = xs_below(X, N);
        for (uint32_t j = 0; j < r; j++) basis[j] = xs_below(X, N);
        for (uint32_t sub = 0; sub < (UINT32_C(1) << r); sub++) {
            uint32_t y = shift;
            for (uint32_t j = 0; j < r; j++)
                if (sub & (UINT32_C(1) << j)) y ^= basis[j];
            uint32_t e = 0;
            for (uint32_t i = 0; i < m; i++)
                if (y & xs_qbit(m, i)) e += c[i];
            v[y] = xs_ipow(e);
        }
        break;
    }
    case 7: {
        /* A product of |0>, |1>, |0> + |1>, |0> - |1>, |0> + i|1> and |0> + 2|1>. */
        static const int8_t q0[6][2] = { { 1, 0 }, { 0, 0 }, { 1, 0 }, { 1, 0 }, { 1, 0 }, { 1, 0 } };
        static const int8_t q1[6][2] = { { 0, 0 }, { 1, 0 }, { 1, 0 }, { -1, 0 }, { 0, 1 }, { 2, 0 } };
        uint32_t kind[LGO_MAX_QUBITS];
        for (uint32_t i = 0; i < m; i++) kind[i] = xs_below(X, 6);
        for (uint32_t y = 0; y < N; y++) {
            xs_amp_t a = one;
            for (uint32_t i = 0; i < m; i++) {
                const int8_t *f = (y & xs_qbit(m, i)) ? q1[kind[i]] : q0[kind[i]];
                const xs_amp_t b = { f[0], f[1] };
                a = xs_amul(a, b);
            }
            v[y] = a;
        }
        break;
    }
    case 8:
    case 9:
    case 10:
    case 13: {
        /* |0> w + c |1> w', w' = w (x-sym), -w (x-anti), i X^a w (x-twist), or 0 (dead high). */
        const uint32_t a = xs_below(X, half);
        for (uint32_t y = 0; y < half; y++) v[y] = xs_rand_unit(X, 3);
        v[0] = one;
        for (uint32_t y = 0; y < half; y++) {
            if (s == 8) v[half + y] = v[y];
            if (s == 9) v[half + y] = xs_amul(v[y], xs_ipow(2));
            if (s == 10) v[half + y] = xs_amul(v[y ^ a], xs_ipow(1));
        }
        break;
    }
    case 11:
        for (uint32_t y = 0; y < N; y++) v[y] = xs_rand_unit(X, 5);
        break;
    case 12:
        for (uint32_t y = 0; y < N; y++) {
            v[y] = xs_rand_unit(X, 0);
            if (xs_below(X, 5) == 0) v[y].re = 2, v[y].im = 0;
        }
        break;
    case 14:
        v[xs_below(X, N)] = one;
        v[xs_below(X, N)] = xs_ipow(xs_below(X, 4));
        break;
    default: break;
    }
    if (xs_is_zero(v, N)) v[xs_below(X, N)] = one;
}

static void
xs_dense(const xs_amp_t *v, uint32_t N, lgo_cx *out)
{
    for (uint32_t y = 0; y < N; y++) out[y] = lgo_c((double)v[y].re, (double)v[y].im);
}

/* The session's weight of a + b i: exact on qisq2. */
static EVBDD_WGT
xs_wgt(int re, int im)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) return qisq2_lookup(re, 1, 0, 1, im, 1, 0, 1);
    return complex_lookup((double)re, (double)im);
}

/*
 * A hand-made node of v (2^m amplitudes at level, the oracle's order): *t, with v = (*a) state(*t); the
 * leaf for m = 0. Each node by limdd_makenode_flags with flags 0 ("not known", design 8), its low label
 * I or a zero edge where v's top half is 0, and the ratio of the halves' scalars on its high edge.
 */
static int
xs_build(uint32_t level, uint32_t m, const xs_amp_t *v, EVBDD_WGT *a, LIMDD_TARG *t)
{
    *a = EVBDD_ZERO;
    *t = LIMDD_TERMINAL;
    if (m == 0) {
        *a = xs_wgt(v[0].re, v[0].im);
        return 0;
    }
    const uint32_t half = UINT32_C(1) << (m - 1);
    const bool z0 = xs_is_zero(v, half), z1 = xs_is_zero(v + half, half);
    test_assert(!z0 || !z1);
    EVBDD_WGT a0 = EVBDD_ZERO, a1 = EVBDD_ZERO;
    LIMDD_TARG t0 = LIMDD_TERMINAL, t1 = LIMDD_TERMINAL;
    if (!z0 && xs_build(level + 1, m - 1, v, &a0, &t0)) return 1;
    if (!z1 && xs_build(level + 1, m - 1, v + half, &a1, &t1)) return 1;
    LIMDD low = limdd_zero_edge(), high = limdd_zero_edge();
    if (!z0) {
        low = limdd_bundle(LIMDD_LIM_IDENTITY, t0);
        if (!z1) high = limdd_bundle(glimdd_lim_scalar(wgt_div(a1, a0)), t1);
        *a = a0;
    } else {
        high = limdd_bundle(LIMDD_LIM_IDENTITY, t1);
        *a = a1;
    }
    *t = limdd_makenode_flags(level, low, high, 0);
    return 0;
}

/* Whether the library's state of (I, t), t at var (the leaf at n), is want, up to tol, in the oracle's order. On a worker. */
static bool
xs_lib_is(uint32_t n, LIMDD_TARG t, uint32_t var, const lgo_cx *want)
{
    const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, t);
    const uint32_t N = UINT32_C(1) << (n - var);
    lgo_cx got[LGO_MAX_DIM];
    for (uint32_t y = 0; y < N; y++) got[y] = lgs_amp(e, n, y);
    return lgo_vequal(got, want, N, 1e-9 * fmax(1.0, lgo_vnorm(want, N)));
}

/* v scaled so that its first nonzero amplitude is 1: the state of the node xs_build makes of v. */
static int
xs_unit_first(const lgo_cx *v, uint32_t N, lgo_cx *out)
{
    uint32_t y0 = 0;
    while (y0 < N && lgo_cnorm2(v[y0]) == 0) y0++;
    test_assert(y0 < N);
    const lgo_cx a = v[y0];
    for (uint32_t y = 0; y < N; y++) out[y] = lgo_cdiv(v[y], a);
    return 0;
}

/* The levels' groups of a session: G[l] on the n - l qubits below level l, with its columns. */
typedef struct {
    lgo_group_t G[LGO_MAX_QUBITS + 1];
    int col[LGO_MAX_QUBITS + 1][LGO_MAX_SETS];
} xs_groups_t;

static int
xs_groups(const lgs_session_t *S, xs_groups_t *Gs)
{
    test_assert(S->n <= LGO_MAX_QUBITS);
    for (uint32_t l = 0; l < S->n; l++) {
        lgo_group_init(&Gs->G[l], (int)(S->n - l), (int)S->k, (int)S->q, true);
        if (lgo4_cols(&Gs->G[l], l, Gs->col[l])) return 1;
    }
    return 0;
}

/* --- XS2 ------------------------------------------------------------------------------------------ */

typedef struct {
    uint64_t states, trivial, fibres, reps, scrambled, order_matters, conj, conj_x, conj_spread, conj_twice;
} xs2_count_t;

typedef struct {
    xs_run_t *Xa, *Xb;      /* (a) the data, (b) conjugation */
    xs2_count_t *K;
} xs2_ctx_t;

/* Whether the element e at level, taken to the oracle, fixes the dense vector w of G's qubits. */
static bool
xs_fixes(const lgo_group_t *G, uint32_t level, const int *col, const glimdd_xel_t *e, const lgo_cx *w)
{
    lgo_lim_t g;
    if (lgo4_from_xel(G, level, col, e, &g)) return false;
    lgo_cx gw[LGO_MAX_DIM];
    lgo_apply(G, &g, w, gw);
    return lgo_vequal(gw, w, G->N, 1e-9 * fmax(1.0, lgo_vnorm(w, G->N)));
}

/*
 * The handle of data within glimdd_xdata_t's contract, put in canonical form here: L's rows in Howell
 * form, each fibre element reduced modulo it (M2's glimdd_fibre_min), R as it is. For the group the data
 * generate, as the test reads it; the library itself never forms conjugated data again.
 */
static uint64_t
xs2_normal_intern(const glimdd_xdata_t *D)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t M1 = glimdd_level_M(D->level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xdata_t N;
    N.level = D->level;
    N.L = glimdd_mat_alloc(D->L.nrows + M1, M1);
    for (uint32_t i = 0; i < D->L.nrows; i++)
        memcpy(glimdd_mat_row(&N.L, i), glimdd_mat_row(&D->L, i), (size_t)M1 * sizeof(glimdd_dig_t));
    N.L.nrows = D->L.nrows;
    glimdd_howell(Z, &N.L);
    N.t = D->t;
    N.R = D->R;
    N.th = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)(D->t + 1) * sizeof(glimdd_xel_t));
    for (uint32_t i = 0; i < D->t; i++) {
        N.th[i] = xel_alloc(D->level);
        xel_copy(&N.th[i], &D->th[i]);
        glimdd_fibre_min(Z, &N.L, &N.th[i]);
    }
    const uint64_t h = glimdd_xdata_intern(&N);
    glimdd_scratch_close(f);
    return h;
}

/* A random element at level: p in Z_2q, digits on every column, the X-part 0 or a random nonzero one. */
static void
xs2_rand_elem(xs_run_t *X, uint32_t n, uint32_t q, bool with_x, glimdd_xel_t *E)
{
    const uint32_t l = E->level, M = glimdd_level_M(l);
    E->p = xs_below(X, 2 * q);
    for (uint32_t c = 0; c < M; c++) E->d[c] = (glimdd_dig_t)xs_below(X, q);
    memset(&E->x, 0, sizeof(E->x));
    if (!with_x) return;
    while (glimdd_xmask_is_zero(&E->x))
        for (uint32_t j = l; j < n; j++)
            if (xs_below(X, 2)) glimdd_xmask_flip(&E->x, j);
}

/*
 * Data D (loaded from h, or conjugated) against the brute-force store hw of the dense state w: the data
 * generate Stab(w), as a group. Every row and fibre element is in hw and fixes w on the dense vector,
 * R is the stored basis, and the data put in canonical form are hw itself.
 */
static void
xs2_same_group(xs_run_t *X, const lgo_group_t *G, const int *col, const glimdd_xdata_t *D, uint64_t hw, const lgo_cx *w,
               const char *what)
{
    char msg[160];
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t e = xel_alloc(D->level);
    bool rows_in = true, rows_fix = true, fib_in = true, fib_fix = true;
    for (uint32_t i = 0; i < D->L.nrows; i++) {
        xel_row_elem(&glimdd_session.Z, glimdd_mat_row(&D->L, i), &e);
        rows_in = rows_in && glimdd_stab_contains(hw, &e);
        rows_fix = rows_fix && xs_fixes(G, D->level, col, &e, w);
    }
    for (uint32_t i = 0; i < D->t; i++) {
        fib_in = fib_in && glimdd_stab_contains(hw, &D->th[i]);
        fib_fix = fib_fix && xs_fixes(G, D->level, col, &D->th[i], w);
    }
    glimdd_scratch_close(f);
    snprintf(msg, sizeof(msg), "%s: a row of L is not in the brute-force store", what);
    xs_check(X, rows_in, msg);
    snprintf(msg, sizeof(msg), "%s: a row of L does not fix the state", what);
    xs_check(X, rows_fix, msg);
    snprintf(msg, sizeof(msg), "%s: a fibre element is not in the brute-force store", what);
    xs_check(X, fib_in, msg);
    snprintf(msg, sizeof(msg), "%s: a fibre element does not fix the state", what);
    xs_check(X, fib_fix, msg);
    snprintf(msg, sizeof(msg), "%s: the data in canonical form are not the brute-force store", what);
    xs_check(X, xs2_normal_intern(D) == hw, msg);
}

/* One state w at level l: the load and intern round trip, the fibre products, and conjugations. */
static int
xs2_state(xs_run_t *X, xs_run_t *Xb, xs2_count_t *K, const lgs_session_t *S, const xs_groups_t *Gs, uint32_t l, const lgo_cx *w)
{
    const lgo_group_t *G = &Gs->G[l];
    const int *col = Gs->col[l];
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t m = S->n - l, M = glimdd_level_M(l);
    uint64_t h = 0;
    if (lgo4_store(G, l, w, &h)) {
        xs_check(X, false, "lgo4_store failed");
        return 0;
    }
    K->states++;
    K->trivial += h == GLIMDD_STAB_TRIVIAL;
    const glimdd_frame_t f = glimdd_scratch_open();

    /* (a) The data of h, and h again from them. */
    const glimdd_xdata_t D = glimdd_xdata_load(h, l);
    K->fibres += D.t;
    xs_check(X, D.level == l && D.L.ncols == M + 1 && D.L.cap >= M + 1, "a load's level or matrix shape");
    xs_check(X, D.t == glimdd_stab_nfib(h) && D.L.nrows == glimdd_stab_nrows(h), "a load's counts of rows and fibres");
    xs_check(X, D.t > 0 || (D.R == NULL && D.th == NULL), "a load of no fibres with arrays");
    bool rref = true;
    for (uint32_t i = 0; i < D.t; i++) {
        rref = rref && D.th[i].level == l && glimdd_xmask_cmp(&D.R[i], &D.th[i].x) == 0 && !glimdd_xmask_is_zero(&D.R[i]);
        rref = rref && (i == 0 || glimdd_xmask_lead(&D.R[i]) > glimdd_xmask_lead(&D.R[i - 1]));
        for (uint32_t j = 0; j < D.t; j++) rref = rref && (j == i || !glimdd_xmask_has(&D.R[j], glimdd_xmask_lead(&D.R[i])));
    }
    xs_check(X, rref, "a load's R is not the X-parts of its fibres in reduced echelon form");
    for (uint32_t i = 0; i < D.L.nrows; i++) {
        uint32_t c = 0;
        while (c <= M && glimdd_mat_row(&D.L, i)[c] == 0) c++;
        xs_check(X, c == D.L.piv[i], "a load's piv[] is not each row's first nonzero lane");
    }
    xs_check(X, glimdd_xdata_intern(&D) == h, "the intern of a load is not its handle");
    xs2_same_group(X, G, col, &D, h, w, "the load");

    /* (a) The fibre products over every member of R's span, against their definition. */
    glimdd_xel_t out = xel_alloc(l), want = xel_alloc(l);
    for (uint32_t sub = 0; sub < (UINT32_C(1) << D.t); sub++) {
        glimdd_xmask_t r;
        memset(&r, 0, sizeof(r));
        xel_set_identity(&want);
        for (uint32_t i = 0; i < D.t; i++) {
            if (!(sub & (UINT32_C(1) << i))) continue;
            r = glimdd_xmask_xor(&r, &D.R[i]);
            xel_mul(Z, &want, &want, &D.th[i]);
        }
        xel_set_identity(&out);
        glimdd_xdata_rep(&D, &r, &out);
        xs_check(X, xel_eq(&out, &want), "a fibre product is not the product of the fibre elements in R's order");
        xs_check(X, glimdd_xmask_cmp(&out.x, &r) == 0, "a fibre product has another X-part");
        xs_check(X, glimdd_stab_contains(h, &out) && xs_fixes(G, l, col, &out, w), "a fibre product is no stabiliser");
        if (sub != 0 && (sub & (sub - 1)) == 0) {
            uint32_t i = 0;
            while (!(sub & (UINT32_C(1) << i))) i++;
            xs_check(X, xel_eq(&out, &D.th[i]), "the fibre product of a basis vector is not its fibre element");
        }
        K->reps++;
    }

    /*
     * (a) Again on data within the _data entries' contract that are not canonical: each fibre element multiplied
     * by a diagonal stabiliser drawn from L(S), on a side drawn too, which keeps it in its fibre; four such
     * scramblings. There the order of the factors of a product can matter, as the elements need not commute off
     * the state's support.
     */
    for (uint32_t round = 0; D.t >= 2 && D.L.nrows > 0 && round < 4; round++) {
        glimdd_xdata_t P = glimdd_xdata_load(h, l);
        glimdd_dig_t *acc = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)(M + 1) * sizeof(glimdd_dig_t));
        glimdd_xel_t le = xel_alloc(l), desc = xel_alloc(l);
        for (uint32_t i = 0; i < P.t; i++) {
            memset(acc, 0, (size_t)(M + 1) * sizeof(glimdd_dig_t));
            for (uint32_t r = 0; r < P.L.nrows; r++) {
                const uint32_t c = xs_below(X, S->q);
                const glimdd_dig_t *row = glimdd_mat_row(&P.L, r);
                for (uint32_t j = 0; j <= M; j++) acc[j] = (glimdd_dig_t)zn_add(Z, acc[j], zn_mul(Z, c, row[j]));
            }
            xel_row_elem(Z, acc, &le);
            if (xs_below(X, 2)) xel_mul(Z, &P.th[i], &le, &P.th[i]);
            else xel_mul(Z, &P.th[i], &P.th[i], &le);
        }
        for (uint32_t sub = 1; sub < (UINT32_C(1) << P.t); sub++) {
            glimdd_xmask_t r;
            memset(&r, 0, sizeof(r));
            xel_set_identity(&want);
            xel_set_identity(&desc);
            for (uint32_t i = 0; i < P.t; i++) {
                if (!(sub & (UINT32_C(1) << i))) continue;
                r = glimdd_xmask_xor(&r, &P.R[i]);
                xel_mul(Z, &want, &want, &P.th[i]);
            }
            for (uint32_t i = P.t; i-- > 0;)
                if (sub & (UINT32_C(1) << i)) xel_mul(Z, &desc, &desc, &P.th[i]);
            xel_set_identity(&out);
            glimdd_xdata_rep(&P, &r, &out);
            xs_check(X, xel_eq(&out, &want), "on scrambled data a fibre product is not the product in R's order");
            xs_check(X, glimdd_xmask_cmp(&out.x, &r) == 0 && glimdd_stab_contains(h, &out),
                     "on scrambled data a fibre product is no stabiliser over r");
            K->scrambled++;
            K->order_matters += !xel_eq(&want, &desc);
        }
    }

    /* (b) Conjugations: E without and with an X-part, then a second E on conjugated data. */
    for (uint32_t e = 0; e < 3; e++) {
        const glimdd_frame_t fe = glimdd_scratch_open();
        glimdd_xel_t E = xel_alloc(l);
        xs2_rand_elem(Xb, S->n, S->q, e > 0 && m > 0, &E);
        lgo_lim_t Eo;
        if (lgo4_from_xel(G, l, col, &E, &Eo)) {
            glimdd_scratch_close(fe);
            xs_check(Xb, false, "lgo4_from_xel failed");
            continue;
        }
        lgo_cx Ew[LGO_MAX_DIM];
        lgo_apply(G, &Eo, w, Ew);
        uint64_t hE = 0;
        if (lgo4_store(G, l, Ew, &hE)) {
            glimdd_scratch_close(fe);
            xs_check(Xb, false, "lgo4_store of E w failed");
            continue;
        }
        glimdd_xdata_t C = glimdd_xdata_load(h, l);
        glimdd_xdata_conj(&C, &E);
        bool same = C.level == l && C.t == D.t && C.L.nrows == D.L.nrows;
        for (uint32_t i = 0; same && i < C.t; i++)
            same = glimdd_xmask_cmp(&C.R[i], &D.R[i]) == 0 && glimdd_xmask_cmp(&C.th[i].x, &D.R[i]) == 0;
        xs_check(Xb, same, "a conjugate's R, counts or fibres' X-parts are not the store's");
        bool piv = true;
        uint64_t spread = 0;
        for (uint32_t i = 0; same && i < C.L.nrows; i++) {
            const glimdd_dig_t *a = glimdd_mat_row(&C.L, i), *b = glimdd_mat_row(&D.L, i);
            uint32_t c = 0;
            while (c <= M && a[c] == 0) c++;
            piv = piv && c == D.L.piv[i] && C.L.piv[i] == D.L.piv[i];
            for (uint32_t j = 0; j <= M; j++) spread += j != D.L.piv[i] && a[j] != b[j];
        }
        xs_check(Xb, piv, "a conjugate's row moved its pivot");
        xs2_same_group(Xb, G, col, &C, hE, Ew, "E S E^-1");
        K->conj++;
        K->conj_x += !glimdd_xmask_is_zero(&E.x);
        K->conj_spread += S->k >= 1 && spread > 0;
        if (e == 2) {
            /* Data that are no longer canonical, conjugated again. */
            glimdd_xel_t E2 = xel_alloc(l);
            xs2_rand_elem(Xb, S->n, S->q, m > 0, &E2);
            lgo_lim_t E2o;
            uint64_t hE2 = 0;
            lgo_cx E2Ew[LGO_MAX_DIM];
            if (lgo4_from_xel(G, l, col, &E2, &E2o)) {
                xs_check(Xb, false, "lgo4_from_xel failed");
            } else {
                lgo_apply(G, &E2o, Ew, E2Ew);
                if (lgo4_store(G, l, E2Ew, &hE2)) {
                    xs_check(Xb, false, "lgo4_store of E2 E w failed");
                } else {
                    glimdd_xdata_conj(&C, &E2);
                    xs2_same_group(Xb, G, col, &C, hE2, E2Ew, "E2 E S E^-1 E2^-1");
                    K->conj_twice++;
                }
            }
        }
        glimdd_scratch_close(fe);
    }
    glimdd_scratch_close(f);
    return 0;
}

static int
xs2_session(const lgs_session_t *S)
{
    xs2_ctx_t *ctx = (xs2_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xa;
    xs_run_t *const runs[2] = { ctx->Xa, ctx->Xb };
    test_assert(glimdd_session.x);
    xs_groups_t *Gs = (xs_groups_t *)calloc(1, sizeof(xs_groups_t));
    test_assert(Gs != NULL);
    if (xs_groups(S, Gs)) {
        free(Gs);
        return 1;
    }
    const size_t depth = glimdd_scratch_depth();
    for (uint32_t l = 0; l < S->n; l++) {
        const lgo_group_t *G = &Gs->G[l];
        if (!xs_affordable(G)) continue;
        const uint32_t m = S->n - l, N = UINT32_C(1) << m;
        /* Fewer states where the group is large. */
        const uint32_t nstates = G->size > (UINT64_C(1) << 17) ? 4 : XS_FAMILIES;
        for (uint32_t s = 0; s < nstates; s++) {
            const uint32_t fam = nstates == XS_FAMILIES ? s : (s * 5 + 2) % XS_FAMILIES;
            xs_amp_t v[LGO_MAX_DIM];
            xs_state(X, m, fam, v);
            lgo_cx w[LGO_MAX_DIM];
            xs_dense(v, N, w);
            /* The state as a hand-made node: the library reads it as the oracle does. */
            EVBDD_WGT a = EVBDD_ZERO;
            LIMDD_TARG t = LIMDD_TERMINAL;
            lgo_cx unit[LGO_MAX_DIM];
            if (xs_build(l, m, v, &a, &t) || xs_unit_first(w, N, unit)) {
                free(Gs);
                return 1;
            }
            char where[200];
            snprintf(where, sizeof(where), "(%u,%u,%u,X) level %u, state %u (%s)", S->n, S->k, S->q, l, s, xs_family[fam]);
            xs_where(runs, 2, where);
            xs_check(X, xs_lib_is(S->n, t, l, unit), "the hand-made node is not the state");
            if (xs2_state(X, ctx->Xb, ctx->K, S, Gs, l, w)) {
                free(Gs);
                return 1;
            }
        }
    }
    test_assert(glimdd_scratch_depth() == depth);
    free(Gs);
    return 0;
}

static int
xs2(void)
{
    if (xs23_env()) return 1;
    xs_run_t X, Xb;
    memset(&X, 0, sizeof(X));
    memset(&Xb, 0, sizeof(Xb));
    X.part = "xs2 (a)";
    Xb.part = "xs2 (b)";
    X.rng = xs23_seed ^ UINT64_C(0x2222);
    Xb.rng = xs23_seed ^ UINT64_C(0x2b2b);
    xs2_count_t K;
    memset(&K, 0, sizeof(K));
    xs2_ctx_t ctx = { &X, &Xb, &K };
    uint64_t checks = 0, fails = 0, checks_b = 0, fails_b = 0;
    for (size_t c = 0; c < XS_NCELL; c++) {
        const xs_cell_t *cell = &xs_cells[c];
        lgs_session_t S = lgs_session_of(cell->n, cell->k, cell->q, 8 % cell->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs2_session);
        S.x = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs2: cell (%u,%u,%u,X) failed\n", cell->n, cell->k, cell->q);
            return 1;
        }
    }
    char line[512];
    snprintf(line, sizeof(line),
             "xs2 (a): seed %" PRIu64 ", %zu cells with X, %" PRIu64 " states as hand-made nodes (%" PRIu64
             " with a trivial store, %" PRIu64 " fibres in all): each store loaded and interned again, its data generating"
             " the brute-force Stab(w); %" PRIu64 " fibre products over R's span against their definition, and %" PRIu64
             " on scrambled data (%" PRIu64 " where the order of the factors matters)",
             xs23_seed, XS_NCELL, K.states, K.trivial, K.fibres, K.reps, K.scrambled, K.order_matters);
    xs_line(&X, &checks, &fails, line);
    snprintf(line, sizeof(line),
             "xs2 (b): lem:l27, %" PRIu64 " conjugations E S E^-1 (%" PRIu64 " with an X-part in E, %" PRIu64
             " at k >= 1 moving a digit off its pivot or the phase), %" PRIu64 " again on conjugated data: as a group, the"
             " brute-force Stab(E w)",
             K.conj, K.conj_x, K.conj_spread, K.conj_twice);
    xs_line(&Xb, &checks_b, &fails_b, line);
    test_assert(K.trivial > 0 && K.trivial < K.states && K.order_matters > 0);
    test_assert(K.conj_x > 0 && K.conj_spread > 0 && K.conj_twice > 0);
    test_assert(X.fails == 0 && Xb.fails == 0);
    return 0;
}

/* --- XS3 ------------------------------------------------------------------------------------------ */

typedef struct {
    uint64_t children, leaf, trivial, lifts, lifts2, lift_rows_added, dead, k0_same_rows;
    uint64_t fresh, repeats, hits[2], routed_first, calls;
    uint64_t fix_records, fix_cells, fix_brute, fix_nodes_brute, fix_lifted_levels;
} xs3_count_t;

typedef struct {
    xs_run_t *Xa, *Xb, *Xc;         /* (a) lifts, (b) dead stores and the routes' counts, (c) the fixtures */
    xs3_count_t *K;
    uint32_t cell;                  /* xs3 (c): the fixture cell */
    uint32_t nkeys, overflow;
    uint64_t key[XS_KEYS][2];       /* STABEXT keys met: the handle, and level << 2 | kind */
} xs3_ctx_t;

/* Whether this session has met the key (h, level, kind) before; remembers it. */
static bool
xs3_seen(xs3_ctx_t *ctx, uint64_t h, uint32_t level, uint32_t kind)
{
    const uint64_t k2 = (uint64_t)level << 2 | kind;
    for (uint32_t i = 0; i < ctx->nkeys; i++)
        if (ctx->key[i][0] == h && ctx->key[i][1] == k2) return true;
    if (ctx->nkeys == XS_KEYS) {
        /* Taken as met, which checks less; the session asserts it never happens. */
        ctx->overflow++;
        return true;
    }
    ctx->key[ctx->nkeys][0] = h;
    ctx->key[ctx->nkeys][1] = k2;
    ctx->nkeys++;
    return false;
}

/* This worker's count of lifts (kind 0) or dead stores (kind 2, 3) with X, from its own block. */
static uint64_t
xs3_own(uint32_t kind)
{
    const glimdd_xblock_t *b = glimdd_xtls_block;
    if (b == NULL) return 0;
    return kind == 0 ? b->stats.lift_x : b->stats.dead_x;
}

/* The store of s by ST2X (kind 0) or ST4X (kind 2: |1>|w>, 3: |0>|w>) at level: directly, or through stab.c's route. */
static uint64_t
xs3_one(uint64_t s, uint32_t level, uint32_t kind, bool routed)
{
    if (kind == 0) return routed ? glimdd_stab_lift1(s, level) : glimdd_stab_lift1_x(s, level);
    return routed ? glimdd_stab_dead(level, s, kind == 2) : glimdd_stab_dead_x(level, s, kind == 2);
}

/*
 * One store of s at level, asked twice: through stab.c's route and directly, in the order routed_first says.
 * The two share the operation cache, so the first call alone computes; a route that went elsewhere shows when
 * it comes first (its own store is then cached for the second), and the direct call shows itself when it does.
 * The first call of a key the session has not met counts exactly one step on this worker's block, any other at
 * most one (the cache may have lost the entry). Returns the first call's handle.
 */
static uint64_t
xs3_call(xs3_ctx_t *ctx, uint64_t s, uint32_t level, uint32_t kind, bool routed_first)
{
    xs_run_t *X = kind == 0 ? ctx->Xa : ctx->Xb;
    const bool seen = xs3_seen(ctx, s, level, kind);
    const uint64_t before = xs3_own(kind);
    const uint64_t h = xs3_one(s, level, kind, routed_first);
    const uint64_t d = xs3_own(kind) - before;
    if (seen) {
        xs_check(X, d <= 1, "a repeated call counted more than one step");
        ctx->K->repeats++;
        ctx->K->hits[kind != 0] += d == 0;
    } else {
        xs_check(X, d == 1, "a first call did not count exactly one step");
        ctx->K->fresh++;
    }
    const uint64_t before2 = xs3_own(kind);
    const uint64_t r = xs3_one(s, level, kind, !routed_first);
    xs_check(X, r == h, kind == 0 ? "glimdd_stab_lift1 with X is not ST2X" : "glimdd_stab_dead with X is not ST4X");
    xs_check(X, xs3_own(kind) - before2 <= 1, "the second call counted more than one step");
    ctx->K->repeats++;
    ctx->K->hits[kind != 0] += xs3_own(kind) == before2;
    ctx->K->routed_first += routed_first;
    ctx->K->calls++;
    return h;
}

/*
 * rem:liftsize with X: hl, the lift of hc (read at level + 1) to level, has hc's fibres behind X_level, each
 * I (x) theta exactly, and hc's rows plus one for each row past the top block; at k = 0 the very rows of hc.
 */
static void
xs3_liftsize(xs3_ctx_t *ctx, uint64_t hc, uint64_t hl, uint32_t level)
{
    xs_run_t *X = ctx->Xa;
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xdata_t C = glimdd_xdata_load(hc, level + 1), Lf = glimdd_xdata_load(hl, level);
    const uint32_t Tc = glimdd_level_T(level + 1), M = glimdd_level_M(level);
    uint32_t past = 0;
    for (uint32_t i = 0; i < C.L.nrows; i++) past += C.L.piv[i] >= Tc;
    xs_check(X, Lf.L.nrows == C.L.nrows + past, "a lift's rows are not the child's plus one per row past the top block");
    ctx->K->lift_rows_added += past;
    bool fib = Lf.t == C.t + 1;
    if (fib) {
        glimdd_xmask_t el;
        memset(&el, 0, sizeof(el));
        glimdd_xmask_flip(&el, level);
        fib = Lf.th[0].p == 0 && glimdd_xmask_cmp(&Lf.th[0].x, &el) == 0 && glimdd_xmask_cmp(&Lf.R[0], &el) == 0;
        for (uint32_t c = 0; fib && c < M; c++) fib = Lf.th[0].d[c] == 0;
        glimdd_xel_t e = xel_alloc(level);
        for (uint32_t i = 0; fib && i < C.t; i++) {
            xel_tensor(&e, &C.th[i]);
            fib = xel_eq(&Lf.th[i + 1], &e) && glimdd_xmask_cmp(&Lf.R[i + 1], &C.R[i]) == 0;
        }
    }
    xs_check(X, fib, "a lift's fibres are not X_level and then I (x) theta of the child's");
    if (glimdd_session.k == 0) {
        if (hc == GLIMDD_STAB_TRIVIAL) {
            xs_check(X, Lf.L.nrows == 0, "at k = 0 the lift of the trivial group has rows");
        } else {
            uint64_t w0 = 0, w1 = 0, x0 = 0, x1 = 0;
            glimdd_stab_cell(hc, &w0, &w1);
            glimdd_stab_cell(hl, &x0, &x1);
            xs_check(X, x0 == w0, "at k = 0 a lift's row list is not the child's");
            ctx->K->k0_same_rows++;
        }
    }
    glimdd_scratch_close(f);
}

/* lem:dead with X: hd, a dead store of hc, has hc's R and the fibres I (x) theta exactly. */
static void
xs3_dead_fibres(xs3_ctx_t *ctx, uint64_t hc, uint64_t hd, uint32_t level)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xdata_t C = glimdd_xdata_load(hc, level + 1), D = glimdd_xdata_load(hd, level);
    bool ok = D.t == C.t;
    glimdd_xel_t e = xel_alloc(level);
    for (uint32_t i = 0; ok && i < C.t; i++) {
        xel_tensor(&e, &C.th[i]);
        ok = xel_eq(&D.th[i], &e) && glimdd_xmask_cmp(&D.R[i], &C.R[i]) == 0;
    }
    xs_check(ctx->Xb, ok, "a dead store's R and fibres are not the child's, I (x) theta");
    glimdd_scratch_close(f);
}

/*
 * One child state w on the m qubits below level l + 1, a hand-made node, with its store s from the brute
 * force; its parents at level l made by hand: u = (I -> w, I -> w), d0 = (I -> w, 0), d1 = (0, I -> w), and
 * u2 = (I -> u, I -> u) at l - 1. Each parent's state through the library against the oracle's, and its
 * store by ST2X or ST4X against the brute-force store of that state, as returned. idx orders the calls.
 */
static int
xs3_child(xs3_ctx_t *ctx, const lgs_session_t *S, const xs_groups_t *Gs, uint32_t l, const xs_amp_t *v, uint32_t idx)
{
    xs_run_t *X = ctx->Xa, *Xb = ctx->Xb;
    xs3_count_t *K = ctx->K;
    const uint32_t m = S->n - l - 1, N = UINT32_C(1) << m;
    lgo_cx w[LGO_MAX_DIM], unit[LGO_MAX_DIM];
    xs_dense(v, N, w);
    EVBDD_WGT a = EVBDD_ZERO;
    LIMDD_TARG tw = LIMDD_TERMINAL;
    if (xs_unit_first(w, N, unit) || xs_build(l + 1, m, v, &a, &tw)) return 1;
    uint64_t s = GLIMDD_STAB_TRIVIAL;
    if (m > 0) {
        xs_check(X, xs_lib_is(S->n, tw, l + 1, unit), "the hand-made child is not the state");
        if (lgo4_store(&Gs->G[l + 1], l + 1, unit, &s)) {
            xs_check(X, false, "lgo4_store of the child failed");
            return 0;
        }
    }
    K->children++;
    K->leaf += m == 0;
    K->trivial += s == GLIMDD_STAB_TRIVIAL;

    /* The parents, their states through the library, and the brute-force stores of those states. */
    const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, tw), zero = limdd_zero_edge();
    const LIMDD_TARG u = limdd_makenode_flags(l, e, e, 0), d0 = limdd_makenode_flags(l, e, zero, 0),
                     d1 = limdd_makenode_flags(l, zero, e, 0);
    lgo_cx pu[LGO_MAX_DIM], p0[LGO_MAX_DIM], p1[LGO_MAX_DIM];
    lgo_lift(unit, (int)m, 1, pu);
    for (uint32_t y = 0; y < N; y++) {
        p0[y] = unit[y];
        p0[N + y] = lgo_c(0, 0);
        p1[y] = lgo_c(0, 0);
        p1[N + y] = unit[y];
    }
    xs_check(X, xs_lib_is(S->n, u, l, pu), "the hand-made node (I -> w, I -> w) is not |+> w");
    xs_check(Xb, xs_lib_is(S->n, d0, l, p0), "the hand-made node (I -> w, 0) is not |0> w");
    xs_check(Xb, xs_lib_is(S->n, d1, l, p1), "the hand-made node (0, I -> w) is not |1> w");
    const lgo_group_t *Gp = &Gs->G[l];
    uint64_t bu = 0, b0 = 0, b1 = 0;
    if (lgo4_store(Gp, l, pu, &bu) || lgo4_store(Gp, l, p0, &b0) || lgo4_store(Gp, l, p1, &b1)) {
        xs_check(X, false, "lgo4_store of a parent failed");
        return 0;
    }

    /*
     * The three stores of s at l, in an order that turns with idx, so that the kinds of the keys are told apart;
     * stab.c's route asked first for every other child, the X function first for the others.
     */
    const bool routed = (idx / 2) % 2 == 0;
    uint64_t hu = 0, h0 = 0, h1 = 0;
    if (idx % 2 == 0) {
        hu = xs3_call(ctx, s, l, 0, routed);
        h0 = xs3_call(ctx, s, l, 3, routed);
        h1 = xs3_call(ctx, s, l, 2, routed);
    } else {
        h1 = xs3_call(ctx, s, l, 2, routed);
        h0 = xs3_call(ctx, s, l, 3, routed);
        hu = xs3_call(ctx, s, l, 0, routed);
    }
    xs_check(X, hu == bu, "ST2X is not the brute-force store of |+> w");
    xs_check(Xb, h0 == b0, "ST4X is not the brute-force store of |0> w");
    xs_check(Xb, h1 == b1, "ST4X is not the brute-force store of |1> w");
    xs3_liftsize(ctx, s, hu, l);
    xs3_dead_fibres(ctx, s, h0, l);
    xs3_dead_fibres(ctx, s, h1, l);
    K->lifts++;
    K->dead += 2;

    /* Two levels up, where the brute force affords it: ST2X of the lift. */
    if (l >= 1 && xs_affordable(&Gs->G[l - 1])) {
        const LIMDD eu = limdd_bundle(LIMDD_LIM_IDENTITY, u);
        const LIMDD_TARG u2 = limdd_makenode_flags(l - 1, eu, eu, 0);
        lgo_cx pu2[LGO_MAX_DIM];
        lgo_lift(unit, (int)m, 2, pu2);
        xs_check(X, xs_lib_is(S->n, u2, l - 1, pu2), "the hand-made node (I -> u, I -> u) is not |+>|+> w");
        uint64_t bu2 = 0;
        if (lgo4_store(&Gs->G[l - 1], l - 1, pu2, &bu2)) {
            xs_check(X, false, "lgo4_store two levels up failed");
            return 0;
        }
        const uint64_t hu2 = xs3_call(ctx, hu, l - 1, 0, idx % 2 == 0);
        xs_check(X, hu2 == bu2, "ST2X twice is not the brute-force store of |+>|+> w");
        xs3_liftsize(ctx, hu, hu2, l - 1);
        K->lifts2++;
    }
    return 0;
}

static int
xs3_session(const lgs_session_t *S)
{
    xs3_ctx_t *ctx = (xs3_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xb;
    xs_run_t *const runs[2] = { ctx->Xa, ctx->Xb };
    test_assert(glimdd_session.x);
    ctx->nkeys = 0;
    ctx->overflow = 0;
    xs_groups_t *Gs = (xs_groups_t *)calloc(1, sizeof(xs_groups_t));
    test_assert(Gs != NULL);
    if (xs_groups(S, Gs)) {
        free(Gs);
        return 1;
    }
    const size_t depth = glimdd_scratch_depth();
    for (uint32_t l = 0; l < S->n; l++) {
        /* The child below l + 1, its parents at l. */
        if (!xs_affordable(&Gs->G[l])) continue;
        const uint32_t m = S->n - l - 1;
        const uint64_t big = Gs->G[l].size > (UINT64_C(1) << 17) ? 1 : 0;
        const uint32_t nstates = m == 0 ? 1 : big ? 4 : XS_FAMILIES;
        for (uint32_t s = 0; s < nstates; s++) {
            const uint32_t fam = nstates == XS_FAMILIES ? s : (s * 5 + 2) % XS_FAMILIES;
            xs_amp_t v[LGO_MAX_DIM];
            xs_state(X, m, fam, v);
            char where[200];
            snprintf(where, sizeof(where), "(%u,%u,%u,X) parent level %u, child state %u (%s)", S->n, S->k, S->q, l, s,
                     m == 0 ? "the leaf" : xs_family[fam]);
            xs_where(runs, 2, where);
            if (xs3_child(ctx, S, Gs, l, v, s + l)) {
                free(Gs);
                return 1;
            }
        }
    }
    test_assert(glimdd_scratch_depth() == depth && ctx->overflow == 0);
    free(Gs);
    /* The X counters moved, and milestone M3's lift, relevel, pair and dead counters did not: the routes go to M4. */
    glimdd_xstats_t xs;
    glimdd_stats_t m3;
    memset(&xs, 0, sizeof(xs));
    memset(&m3, 0, sizeof(m3));
    glimdd_xstats_read(&xs);
    glimdd_stats_read(&m3);
    snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) the session's counters", S->n, S->k, S->q);
    xs_check(X, xs.lift_x > 0 && xs.dead_x > 0, "no lift or dead store with X was counted");
    xs_check(X, m3.stab_lift == 0 && m3.stab_relevel == 0 && m3.stab_pair == 0 && m3.stab_dead == 0,
             "milestone M3's lift, relevel, pair or dead counter moved with X");
    xs_check(X, m3.stab_store > 0, "no store with X counted as written");
    return 0;
}

/* --- XS3 (c): the fixtures' lift records ------------------------------------------------------------ */

/* The value of the fixtures' weight wi: (a + b sqrt 2 + i (c + d sqrt 2)) / den, times w_3^t. */
static lgo_cx
xs_fix_wvalue(uint16_t wi)
{
    const lgm4_w_t *w = &lgm4_w[wi];
    const double r2 = sqrt(2.0), den = (double)w->den;
    const lgo_cx z = lgo_c(((double)w->a + (double)w->b * r2) / den, ((double)w->c + (double)w->d * r2) / den);
    return lgo_cmul(z, lgo_omega(3, (long)w->t));
}

/* The fixtures' weight wi in the session's table: exact on qisq2, where t is 0, else a float. */
static EVBDD_WGT
xs_fix_weight(uint16_t wi)
{
    const lgm4_w_t *w = &lgm4_w[wi];
    if (sylvan_get_edge_weight_type() == WGT_QISQ2 && w->t == 0) {
        const unsigned long den = (unsigned long)w->den;
        return qisq2_lookup((long)w->a, den, (long)w->b, den, (long)w->c, den, (long)w->d, den);
    }
    const lgo_cx z = xs_fix_wvalue(wi);
    return complex_lookup(z.re, z.im);
}

/*
 * The sets of the fixtures at level, in their order (15): arity min(k + 1, m) down to 1, each arity's sets of
 * the m local qubits in lexicographic order, local qubit i the session's level + i. set[j] for digit j. Returns M.
 */
static uint32_t
xs_fix_sets(uint32_t n, uint32_t k, uint32_t level, glimdd_set_t *set)
{
    const uint32_t m = n - level, top = k + 1 < m ? k + 1 : m;
    uint32_t M = 0;
    for (uint32_t ar = top; ar >= 1; ar--) {
        uint32_t c[GLIMDD_SET_MAX];
        for (uint32_t i = 0; i < ar; i++) c[i] = i;
        for (;;) {
            memset(&set[M], 0, sizeof(set[M]));
            set[M].r = (uint8_t)ar;
            for (uint32_t i = 0; i < ar; i++) set[M].a[i] = (uint8_t)(level + c[i]);
            M++;
            uint32_t i = ar;
            while (i > 0 && c[i - 1] == m - ar + i - 1) i--;
            if (i == 0) break;
            c[i - 1]++;
            for (uint32_t j = i; j < ar; j++) c[j] = c[j - 1] + 1;
        }
    }
    return M;
}

/* The library's mask of a fixture X-part on the m qubits below level: local qubit i at bit m - 1 - i. */
static glimdd_xmask_t
xs_fix_mask(uint32_t level, uint32_t m, uint32_t x)
{
    glimdd_xmask_t r;
    memset(&r, 0, sizeof(r));
    for (uint32_t i = 0; i < m; i++)
        if (x & xs_qbit(m, i)) glimdd_xmask_flip(&r, level + i);
    return r;
}

/* *h = the handle of a fixture store read at level, interned as stored (its rows and fibres converted). 1 on a bad record. */
static int
xs_fix_store(const lgm4_store_t *st, uint32_t n, uint32_t k, uint32_t level, uint64_t *h)
{
    *h = 0;
    glimdd_set_t set[LGO_MAX_SETS * 4];
    const uint32_t m = n - level, M = glimdd_level_M(level);
    if (xs_fix_sets(n, k, level, set) != M || M != (uint32_t)lgm4_nsets((int)m, (int)k) || st->nrows > M + 1) {
        fprintf(stderr, "xs_fix_store: a store of %u rows at level %u of %u qubits has no layout of %u columns\n", st->nrows, level,
                n, M);
        return 1;
    }
    uint32_t col[LGO_MAX_SETS * 4];
    for (uint32_t j = 0; j < M; j++) col[j] = glimdd_set_col(level, &set[j]);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(M + 1, M + 1);
    for (uint32_t r = 0; r < st->nrows; r++) {
        const uint8_t *b = &lgm4_u8[st->rows + r * (M + 1)];
        glimdd_dig_t *row = glimdd_mat_row(&L, r);
        for (uint32_t j = 0; j < M; j++) row[col[j]] = b[j];
        row[M] = b[M];
    }
    L.nrows = st->nrows;
    glimdd_mat_find_pivots(&L);
    glimdd_xel_t *th = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)(st->t + 1) * sizeof(glimdd_xel_t));
    for (uint32_t i = 0; i < st->t; i++) {
        const uint8_t *b = &lgm4_u8[st->fib + i * (M + 2)];
        th[i] = xel_alloc(level);
        th[i].x = xs_fix_mask(level, m, b[0]);
        th[i].p = b[1];
        for (uint32_t j = 0; j < M; j++) th[i].d[col[j]] = b[2 + j];
    }
    *h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &L, st->t, th);
    glimdd_scratch_close(f);
    return 0;
}

/*
 * A built list of a fixture cell: its nodes and, where the oracle holds them, the states the records denote. A node
 * record that cannot be built is named and left out (built false), and every record that names it fails by name in
 * turn (design 7's convention (b)), so the part's record count falls short; bad counts the records left out.
 */
typedef struct {
    const char *part;               /* the part whose messages name the list */
    uint32_t n, k, q, nnode, bad;
    bool tbx;                       /* each node with the word glimdd_tflags gives it (XS7 to XS9), not the record's */
    const lgm4_node_t *rec;
    LIMDD_TARG t[XS_FIX_MAX_NODES];
    uint32_t word[XS_FIX_MAX_NODES];
    bool built[XS_FIX_MAX_NODES];
    bool has_v[XS_FIX_MAX_NODES];
    lgo_cx v[XS_FIX_MAX_NODES][LGO_MAX_DIM];
} xs_fix_list_t;

/* A record's target r, of node record i (low or high), on the list: 1, naming the record, if it is none. */
static int
xs_fix_target(const xs_fix_list_t *C, uint32_t i, int16_t r, const char *which, LIMDD_TARG *t, uint32_t *level, bool *zero)
{
    *t = LIMDD_TERMINAL;
    *level = C->n;
    *zero = false;
    if (r == LGM4_ZERO) {
        *zero = true;
        return 0;
    }
    if (r == LGM4_LEAF) return 0;
    if (r < 0 || (uint32_t)r >= i || !C->built[r]) {
        fprintf(stderr, "%s: cell (%u,%u,%u,X), node record %u: the %s target %d is neither the leaf, nor zero, nor an earlier"
                " node of the list that was built\n", C->part, C->n, C->k, C->q, i, which, (int)r);
        return 1;
    }
    *t = C->t[r];
    *level = C->rec[r].var;
    return 0;
}

/*
 * The cell's list built by hand in list order, children first, each node by limdd_makenode_flags with its
 * record's word (design 7.11 rule 1), or with TBX's where C->tbx is set (design 7.1 XS7), and the state of each record from the records alone where it has at
 * most LGO_MAX_QUBITS qubits: |0> low + |1> A high, each child with |+> on the levels its edge skips. A record
 * that cannot be built is named on stderr, counted in C->bad and left out; the caller fails the cell on it.
 */
static void
xs_fix_build(xs_fix_list_t *C)
{
    const LIMDD zero = limdd_zero_edge();
    C->bad = 0;
    for (uint32_t i = 0; i < C->nnode; i++) {
        const lgm4_node_t *R = &C->rec[i];
        const uint32_t var = R->var, mc = C->n - var - 1;
        C->built[i] = false;
        C->has_v[i] = false;
        if (var >= C->n) {
            fprintf(stderr, "%s: cell (%u,%u,%u,X), node record %u: var %u\n", C->part, C->n, C->k, C->q, i, var);
            C->bad++;
            continue;
        }
        LIMDD_TARG tl = LIMDD_TERMINAL, th = LIMDD_TERMINAL;
        uint32_t ll = C->n, lh = C->n;
        bool zl = false, zh = false;
        if (xs_fix_target(C, i, R->low, "low", &tl, &ll, &zl) || xs_fix_target(C, i, R->high, "high", &th, &lh, &zh)) {
            C->bad++;
            continue;
        }
        if ((!zl && ll <= var) || (!zh && lh <= var) || (zl && zh)) {
            fprintf(stderr, "%s: cell (%u,%u,%u,X), node record %u: a child at or above var %u, or two zero edges\n", C->part, C->n,
                    C->k, C->q, i, var);
            C->bad++;
            continue;
        }
        LIMDD low = zl ? zero : limdd_bundle(LIMDD_LIM_IDENTITY, tl), high = zero;
        glimdd_set_t set[LGO_MAX_SETS * 4];
        const uint32_t Mc = xs_fix_sets(C->n, C->k, var + 1, set);
        const uint8_t *d = &lgm4_u8[R->high_d];
        if (!zh) {
            uint64_t key[LGO_MAX_SETS * 4];
            glimdd_dig_t dig[LGO_MAX_SETS * 4];
            uint32_t nd = 0;
            for (uint32_t j = 0; j < Mc; j++) {
                if (d[j] == 0) continue;
                key[nd] = glimdd_set_skey(&set[j]);
                dig[nd] = (glimdd_dig_t)d[j];
                nd++;
            }
            const glimdd_xmask_t x = xs_fix_mask(var + 1, mc, R->high_x);
            high = limdd_bundle(glimdd_lim_make(&x, nd, key, dig, xs_fix_weight(R->high_w)), th);
        }
        C->word[i] = C->tbx ? glimdd_tflags(var, low, high) : (uint32_t)R->flags;
        C->t[i] = limdd_makenode_flags(var, low, high, C->word[i]);
        C->built[i] = true;
        /* The record's state, by the oracle, where it fits. */
        const bool lv = zl || R->low == LGM4_LEAF || C->has_v[R->low];
        const bool hv = zh || R->high == LGM4_LEAF || C->has_v[R->high];
        if (C->n - var > LGO_MAX_QUBITS || !lv || !hv) continue;
        const uint32_t Nc = UINT32_C(1) << mc;
        lgo_cx *v = C->v[i];
        const lgo_cx leaf[1] = { { 1.0, 0.0 } };
        memset(v, 0, 2 * Nc * sizeof(lgo_cx));
        if (!zl) {
            const lgo_cx *w = R->low == LGM4_LEAF ? leaf : C->v[R->low];
            lgo_lift(w, (int)(C->n - ll), (int)(ll - var - 1), v);
        }
        if (!zh) {
            lgo_group_t Gc;
            lgo_group_init(&Gc, (int)mc, (int)C->k, (int)C->q, true);
            uint8_t dd[LGO_MAX_SETS];
            memset(dd, 0, sizeof(dd));
            for (uint32_t j = 0; j < Mc; j++) dd[j] = d[j];
            const lgo_lim_t A = lgo_lim_make(&Gc, R->high_x, dd, xs_fix_wvalue(R->high_w));
            const lgo_cx *w = R->high == LGM4_LEAF ? leaf : C->v[R->high];
            lgo_cx lw[LGO_MAX_DIM];
            lgo_lift(w, (int)(C->n - lh), (int)(lh - var - 1), lw);
            lgo_apply(&Gc, &A, lw, v + Nc);
        }
        C->has_v[i] = true;
    }
}

/* Build a cell's list, and fail the part by name, under where, if a node record of it could not be built. */
static void
xs_fix_build_checked(xs_run_t *X, xs_fix_list_t *C)
{
    xs_fix_build(C);
    snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) the cell's list of %u node records", C->n, C->k, C->q, C->nnode);
    char msg[160];
    snprintf(msg, sizeof(msg), "%u node records could not be built (each named above); the records that name them fail too",
             C->bad);
    xs_check(X, C->bad == 0, msg);
}

static int
xs3_fix_session(const lgs_session_t *S)
{
    xs3_ctx_t *ctx = (xs3_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xc;
    xs3_count_t *K = ctx->K;
    const lgm4_cell_t *c = &lgm4_cell[ctx->cell];
    test_assert(glimdd_session.x && c->nnode <= XS_FIX_MAX_NODES);
    xs_fix_list_t *C = (xs_fix_list_t *)calloc(1, sizeof(xs_fix_list_t));
    test_assert(C != NULL);
    C->part = "xs3 (c)";
    C->n = c->n;
    C->k = c->k;
    C->q = c->q;
    C->nnode = c->nnode;
    C->rec = &lgm4_node[c->node];
    xs_fix_build_checked(X, C);
    /* The list built: each record's state, where the oracle holds it, is the library's. */
    for (uint32_t i = 0; i < C->nnode; i++) {
        if (!C->has_v[i]) continue;
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) fixture node record %u", c->n, c->k, c->q, i);
        xs_check(X, xs_lib_is(c->n, C->t[i], C->rec[i].var, C->v[i]), "the list's node is not the record's state");
    }
    const size_t depth = glimdd_scratch_depth();
    for (uint32_t j = 0; j < c->nlift; j++) {
        const lgm4_lift_t *Lr = &lgm4_lift[c->lift + j];
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) lgm4_lift record %u (node %d, level %u)", c->n, c->k, c->q, j,
                 (int)Lr->node, (unsigned)Lr->level);
        /* A record whose node is not on the list fails by name and is not read further (design 7's convention (b)). */
        if (Lr->node < 0 || (uint32_t)Lr->node >= C->nnode || !C->built[Lr->node] || Lr->level >= C->rec[Lr->node].var) {
            fprintf(stderr, "xs3 (c): cell (%u,%u,%u,X), lgm4_lift record %u: node %d at level %u is not a built node of the list,"
                    " or not below the level\n", c->n, c->k, c->q, j, (int)Lr->node, (unsigned)Lr->level);
            xs_check(X, false, "the record's node is not a built node of the list, or the record's level is not above it");
            continue;
        }
        const lgm4_node_t *R = &C->rec[Lr->node];
        uint64_t hn = 0, hr = 0;
        if (xs_fix_store(&R->st, c->n, c->k, R->var, &hn) || xs_fix_store(&Lr->st, c->n, c->k, Lr->level, &hr)) {
            xs_check(X, false, "a fixture store could not be read");
            continue;
        }
        /* ST2X one level at a time from the node's store, through stab.c's route and directly. */
        uint64_t h = hn;
        bool route = true;
        for (uint32_t l = R->var; l-- > Lr->level;) {
            const uint64_t a = glimdd_stab_lift1(h, l), b = glimdd_stab_lift1_x(h, l);
            route = route && a == b;
            h = b;
            K->fix_lifted_levels++;
        }
        xs_check(X, route, "glimdd_stab_lift1 with X is not ST2X");
        xs_check(X, h == hr, "ST2X from the node record's store is not the lift record's store");
        K->fix_records++;
        /* And the brute force, where it holds the states. */
        if (!C->has_v[Lr->node]) continue;
        const uint32_t m = c->n - R->var, mL = c->n - Lr->level;
        if (mL > LGO_MAX_QUBITS) continue;
        lgo_group_t Gn, GL;
        lgo_group_init(&Gn, (int)m, (int)c->k, (int)c->q, true);
        lgo_group_init(&GL, (int)mL, (int)c->k, (int)c->q, true);
        if (xs_affordable(&Gn)) {
            uint64_t bn = 0;
            if (lgo4_store(&Gn, R->var, C->v[Lr->node], &bn)) xs_check(X, false, "lgo4_store of the node failed");
            else xs_check(X, bn == hn, "the node record's store is not the brute-force store of its state");
            K->fix_nodes_brute++;
        }
        if (xs_affordable(&GL)) {
            lgo_cx lv[LGO_MAX_DIM];
            lgo_lift(C->v[Lr->node], (int)m, (int)(R->var - Lr->level), lv);
            uint64_t bl = 0;
            if (lgo4_store(&GL, Lr->level, lv, &bl)) xs_check(X, false, "lgo4_store of the lifted state failed");
            else xs_check(X, bl == hr, "the lift record's store is not the brute-force store of the lifted state");
            K->fix_brute++;
        }
    }
    test_assert(glimdd_scratch_depth() == depth);
    free(C);
    return 0;
}

static int
xs3(void)
{
    if (xs23_env()) return 1;
    xs_run_t X, Xb, Xc;
    memset(&X, 0, sizeof(X));
    memset(&Xb, 0, sizeof(Xb));
    memset(&Xc, 0, sizeof(Xc));
    X.part = "xs3 (a)";
    Xb.part = "xs3 (b)";
    Xc.part = "xs3 (c)";
    X.rng = xs23_seed ^ UINT64_C(0x3333);
    xs3_count_t K;
    memset(&K, 0, sizeof(K));
    xs3_ctx_t *ctx = (xs3_ctx_t *)calloc(1, sizeof(xs3_ctx_t));
    test_assert(ctx != NULL);
    ctx->Xa = &X;
    ctx->Xb = &Xb;
    ctx->Xc = &Xc;
    ctx->K = &K;
    uint64_t checks = 0, fails = 0, checks_b = 0, fails_b = 0, checks_c = 0, fails_c = 0;
    for (size_t c = 0; c < XS_NCELL; c++) {
        const xs_cell_t *cell = &xs_cells[c];
        lgs_session_t S = lgs_session_of(cell->n, cell->k, cell->q, 8 % cell->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs3_session);
        S.x = true;
        S.ctx = ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs3: cell (%u,%u,%u,X) failed\n", cell->n, cell->k, cell->q);
            free(ctx);
            return 1;
        }
    }
    char line[640];
    snprintf(line, sizeof(line),
             "xs3 (a): seed %" PRIu64 ", %zu cells with X, %" PRIu64 " children as hand-made nodes (%" PRIu64 " the leaf, %" PRIu64
             " with a trivial store), each with its parents made by hand: %" PRIu64 " lifts by one level and %" PRIu64
             " by two (ST2X) against the brute-force stores of |+> w and |+>|+> w, as returned; rem:liftsize: X_level and"
             " I (x) theta, %" PRIu64 " rows added past the top block, %" PRIu64 " row lists the child's at k = 0",
             xs23_seed, XS_NCELL, K.children, K.leaf, K.trivial, K.lifts, K.lifts2, K.lift_rows_added, K.k0_same_rows);
    xs_line(&X, &checks, &fails, line);
    snprintf(line, sizeof(line),
             "xs3 (b): %" PRIu64 " dead stores (ST4X, |0> w and |1> w) against the brute-force stores, as returned, with the"
             " child's R and fibres I (x) theta; glimdd_stab_lift1 and glimdd_stab_dead with X equal to ST2X and ST4X; %" PRIu64
             " first calls each counted once, %" PRIu64 " repeated at most once; milestone M3's lift and dead counters unmoved",
             K.dead, K.fresh, K.repeats);
    xs_line(&Xb, &checks_b, &fails_b, line);
    test_assert(K.leaf > 0 && K.trivial > K.leaf && K.lifts2 > 0 && K.lift_rows_added > 0 && K.k0_same_rows > 0);
    /* The cache may lose an entry, so no single repeat must hit; but over the part each kind's repeats hit, counting nothing. */
    test_assert(K.hits[0] > 0 && K.hits[1] > 0 && K.routed_first > 0 && K.routed_first < K.calls);

    uint32_t cells = 0;
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        if (lgm4_cell[c].nlift == 0) continue;
        cells++;
        ctx->cell = c;
        const lgm4_cell_t *cl = &lgm4_cell[c];
        lgs_session_t S = lgs_session_of(cl->n, cl->k, cl->q, 8 % cl->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs3_fix_session);
        S.x = true;
        S.ctx = ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs3 (c): fixture cell (%u,%u,%u,X) failed\n", cl->n, cl->k, cl->q);
            free(ctx);
            return 1;
        }
    }
    snprintf(line, sizeof(line),
             "xs3 (c): %" PRIu64 " lgm4_lift records of %u cells, each on its cell's list built by hand with the records' words:"
             " ST2X over %" PRIu64 " levels from the node record's store equal to the record's store, as stored; %" PRIu64
             " lifted and %" PRIu64 " node stores also against the brute force",
             K.fix_records, cells, K.fix_lifted_levels, K.fix_brute, K.fix_nodes_brute);
    xs_line(&Xc, &checks_c, &fails_c, line);
    test_assert(K.fix_records == LGM4_N_LIFT && K.fix_brute > 0);
    free(ctx);
    test_assert(X.fails == 0 && Xb.fails == 0 && Xc.fails == 0);
    return 0;
}

/* --- XS4: K', its parity and R(v) with x_var = 0 --------------------------------------------------- */

#define XS4_NODES 27                    /* nodes per configuration of the streams: three of each kind */
#define XS4_NODES_LARGE 9               /* where a child's group has more than 2^17 elements */
#define XS4_LARGE (UINT64_C(1) << 17)
#define XS4_CLASS_MAX (UINT64_C(1) << 15)  /* |D_{k-1}| |S0| |S1| up to which Z_C is read from the class too */

/* A configuration of the streams: children on m qubits under (k, q) with X, in a session of n qubits, var = n - m - 1. */
typedef struct {
    uint32_t m, k, q, n;
} xs4_cfg_t;

typedef struct {
    uint64_t nodes, kinds[LGO4_NKINDS], cfgs, straddle, kbig, kpcut, zc2q, round_cut, odd_cut, r0_node, zc_class, scrambled;
    uint64_t cut_then_round;            /* a round that cuts, with a later round on what is left */
    uint64_t chain, fix_chain, lit_chain; /* calls of the chain without moves (cor:r4x-kprime) compared */
    uint64_t fix_records, fix_cells, fix_brute, fix_scrambled, fix_lifted, fix_kbig, fix_kpcut, fix_zc2q, fix_round_cut;
    uint64_t fix_odd_cut, fix_stab_at;
} xs4_count_t;

typedef struct {
    xs_run_t *Xa, *Xb, *Xc;             /* (a) the streams, (b) the fixtures, (c) the literal rows */
    xs4_count_t *K;
    xs4_cfg_t cfg;
    uint32_t cell, literal;
    uint64_t rng;
    glimdd_kprime_out_t o[3];           /* the three input modes' outputs, off the workers' stacks */
} xs4_ctx_t;

/* The oracle's X-part of a library mask on the m qubits from level lv on; UINT32_MAX if it has a qubit elsewhere. */
static uint32_t
xs4_omask(uint32_t lv, uint32_t m, const glimdd_xmask_t *r)
{
    glimdd_xmask_t rest = *r;
    uint32_t x = 0;
    for (uint32_t i = 0; i < m; i++) {
        if (!glimdd_xmask_has(r, lv + i)) continue;
        x |= xs_qbit(m, i);
        glimdd_xmask_flip(&rest, lv + i);
    }
    return glimdd_xmask_is_zero(&rest) ? x : UINT32_MAX;
}

/* in[x] = whether the oracle's X-part x lies in the span of the n masks B (at lv, m qubits); false if a mask strays or n > m. */
static bool
xs4_span(uint32_t lv, uint32_t m, uint32_t n, const glimdd_xmask_t *B, bool *in)
{
    const uint32_t N = UINT32_C(1) << m;
    memset(in, 0, (size_t)N * sizeof(bool));
    if (n > m) return false;
    uint32_t ox[LGO_MAX_QUBITS] = { 0 };
    for (uint32_t i = 0; i < n; i++) {
        ox[i] = xs4_omask(lv, m, &B[i]);
        if (ox[i] == UINT32_MAX) return false;
    }
    for (uint32_t sub = 0; sub < (UINT32_C(1) << n); sub++) {
        uint32_t x = 0;
        for (uint32_t i = 0; i < n; i++)
            if (sub & (UINT32_C(1) << i)) x ^= ox[i];
        in[x] = true;
    }
    return true;
}

/* Whether the n masks are a reduced echelon basis: nonzero, leading bits strictly ascending, each in its own row alone. */
static bool
xs4_is_rref(uint32_t n, const glimdd_xmask_t *B)
{
    for (uint32_t i = 0; i < n; i++) {
        if (glimdd_xmask_is_zero(&B[i])) return false;
        if (i > 0 && glimdd_xmask_lead(&B[i]) <= glimdd_xmask_lead(&B[i - 1])) return false;
        for (uint32_t j = 0; j < n; j++)
            if (j != i && glimdd_xmask_has(&B[j], glimdd_xmask_lead(&B[i]))) return false;
    }
    return true;
}

/* Whether two outputs of K' are equal in every field the header defines. */
static bool
xs4_out_eq(const glimdd_kprime_out_t *a, const glimdd_kprime_out_t *b)
{
    if (a->t != b->t || a->tp != b->tp || a->nr0 != b->nr0 || a->nrounds != b->nrounds || a->oddcut != b->oddcut
        || a->zc2q != b->zc2q || a->t > LIMDD_MAX_QUBITS || a->tp > LIMDD_MAX_QUBITS || a->nrounds > 16)
        return false;
    for (uint32_t i = 0; i < a->t; i++)
        if (glimdd_xmask_cmp(&a->K[i], &b->K[i]) != 0) return false;
    for (uint32_t i = 0; i < a->tp; i++)
        if (glimdd_xmask_cmp(&a->Kp[i], &b->Kp[i]) != 0 || a->parity[i] != b->parity[i]) return false;
    for (uint32_t j = 0; j < a->nrounds; j++)
        if (a->rounds_in[j] != b->rounds_in[j] || a->rounds_out[j] != b->rounds_out[j]) return false;
    return true;
}

/* The rounds of an output that cut the basis. */
static uint64_t
xs4_round_cuts(const glimdd_kprime_out_t *o)
{
    uint64_t c = 0;
    for (uint32_t j = 0; j < o->nrounds && j < 16; j++) c += o->rounds_out[j] < o->rounds_in[j];
    return c;
}

/* This worker's kp_round_cut and kp_odd_cut, from its own block. */
static void
xs4_own(uint64_t *rc, uint64_t *oc)
{
    const glimdd_xblock_t *b = glimdd_xtls_block;
    *rc = b == NULL ? 0 : b->stats.kp_round_cut;
    *oc = b == NULL ? 0 : b->stats.kp_odd_cut;
}

/*
 * R(v) with x_var = 0 formed from an output as the header says: the vectors of even parity, and each other odd
 * one plus the first odd one; in reduced echelon form into R0 (room o->tp). Returns its dimension.
 */
static uint32_t
xs4_r0(const glimdd_kprime_out_t *o, glimdd_xmask_t *R0)
{
    uint32_t e = o->tp;
    for (uint32_t i = 0; i < o->tp && e == o->tp; i++)
        if (o->parity[i]) e = i;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_gf2_t F = glimdd_gf2_alloc(o->tp > 0 ? o->tp : 1, false);
    for (uint32_t i = 0; i < o->tp; i++) {
        if (i == e) continue;
        const glimdd_xmask_t v = o->parity[i] ? glimdd_xmask_xor(&o->Kp[i], &o->Kp[e]) : o->Kp[i];
        (void)glimdd_gf2_insert(&F, &v, NULL, NULL, NULL, NULL);
    }
    glimdd_gf2_rref(&F);
    const uint32_t n = F.n;
    if (n > 0) memcpy(R0, F.v, (size_t)n * sizeof(glimdd_xmask_t));
    glimdd_scratch_close(f);
    return n;
}

/* An output against the enumeration's: the spans of K, K' and R0, their bases reduced echelon, the parity, Z_C, the rounds and the cuts. */
static void
xs4_vs_brute(xs_run_t *X, uint32_t lv, uint32_t m, const glimdd_kprime_out_t *o, const lgo4_kp_t *b, const char *what)
{
    char msg[200];
    const uint32_t N = UINT32_C(1) << m;
    bool in[LGO_MAX_DIM] = { false }, ok = true;
    ok = xs4_is_rref(o->t, o->K) && xs4_span(lv, m, o->t, o->K, in);
    for (uint32_t x = 0; ok && x < N; x++) ok = in[x] == b->inK[x];
    snprintf(msg, sizeof(msg), "%s: K is not R(S0) cap R(S1'), or not in reduced echelon form", what);
    xs_check(X, ok, msg);
    ok = xs4_is_rref(o->tp, o->Kp) && xs4_span(lv, m, o->tp, o->Kp, in);
    for (uint32_t x = 0; ok && x < N; x++) ok = in[x] == b->inKp[x];
    snprintf(msg, sizeof(msg), "%s: K' is not the set prop:xzero (iii) defines, or not in reduced echelon form", what);
    xs_check(X, ok, msg);
    ok = true;
    for (uint32_t i = 0; ok && i < o->tp; i++) {
        const uint32_t x = xs4_omask(lv, m, &o->Kp[i]);
        ok = x < N && (o->parity[i] != 0) == b->odd[x];
    }
    snprintf(msg, sizeof(msg), "%s: a parity on K''s basis is not that of the phase digit of Delta", what);
    xs_check(X, ok, msg);
    glimdd_xmask_t R0[LGO_MAX_QUBITS + 1];
    memset(R0, 0, sizeof(R0));
    const uint32_t nr0 = o->tp <= m ? xs4_r0(o, R0) : UINT32_MAX;
    ok = nr0 == o->nr0 && xs4_span(lv, m, nr0, R0, in);
    for (uint32_t x = 0; ok && x < N; x++) ok = in[x] == b->inR0[x];
    snprintf(msg, sizeof(msg), "%s: R(v) cap {x_var = 0} is not the even part of K', or nr0 is not its dimension", what);
    xs_check(X, ok, msg);
    snprintf(msg, sizeof(msg), "%s: Z_C = <w_2q> is not decided as by the enumeration", what);
    xs_check(X, o->zc2q == b->zc2q, msg);
    ok = o->nrounds == b->nrounds;
    for (uint32_t j = 0; ok && j < o->nrounds; j++) ok = o->rounds_in[j] == b->rounds_in[j] && o->rounds_out[j] == b->rounds_out[j];
    snprintf(msg, sizeof(msg), "%s: the 2-part's rounds are not dim K_j and dim K_{j+1} of lem:kp-two", what);
    xs_check(X, ok, msg);
    snprintf(msg, sizeof(msg), "%s: the odd part's cuts are not the characters lem:kp-odd cuts", what);
    xs_check(X, o->oddcut == b->oddcut, msg);
}

/*
 * The chain without moves (cor:r4x-kprime, glimdd_r4x_kprime_by_chain) on the same inputs as an output o of K': the
 * same K' in reduced echelon form, the same parity on each of its vectors, so the same Z_C (some parity odd).
 */
static void
xs4_chain(xs_run_t *X, uint32_t var, LIMDD_LIM L1, uint64_t h0, uint64_t h1, const glimdd_kprime_out_t *o, uint64_t *count,
          const char *what)
{
    char msg[200];
    uint32_t t = UINT32_MAX;
    glimdd_xmask_t Kp[LIMDD_MAX_QUBITS];
    uint32_t par[LIMDD_MAX_QUBITS] = { 0 };
    memset(Kp, 0, sizeof(Kp));
    glimdd_r4x_kprime_by_chain(var, L1, h0, h1, &t, Kp, par);
    bool ok = t == o->tp && t <= LIMDD_MAX_QUBITS;
    for (uint32_t i = 0; ok && i < t; i++) ok = glimdd_xmask_cmp(&Kp[i], &o->Kp[i]) == 0 && par[i] == o->parity[i];
    snprintf(msg, sizeof(msg), "%s: the chain without moves gives another K' or parity than thm:kprime", what);
    xs_check(X, ok, msg);
    (*count)++;
}

/* *out = the library's label at lv of the oracle's L on Gc, with scalar 1. 1 on a failed conversion. */
static int
xs4_label(const lgo_group_t *Gc, uint32_t lv, const int *col, const lgo_lim_t *L, LIMDD_LIM *out)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t e = xel_alloc(lv);
    lgo_lim_t g = *L;
    g.mu = lgo_c(1.0, 0.0);
    const int rc = lgo4_to_xel(Gc, lv, col, &g, &e);
    if (rc == 0) *out = xel_to_lim(&e, xs_wgt(1, 0));
    glimdd_scratch_close(f);
    return rc;
}

/* Whether the n lanes of a row are all 0. */
static bool
xs4_row_zero(const glimdd_dig_t *r, uint32_t n)
{
    for (uint32_t c = 0; c < n; c++)
        if (r[c] != 0) return false;
    return true;
}

/*
 * Data within the _data entries' contract that are not canonical (design 7.1 XS4): L a redundant generating set of
 * L(S), its rows and nrows + 2 random combinations of them, zero rows left out, in a random order and with no
 * pivots named; R as stored; each fibre element multiplied by a diagonal stabiliser from L(S), on either side.
 */
static void
xs4_scramble(xs_run_t *X, glimdd_xdata_t *D)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t nc = D->L.ncols, n = D->L.nrows, q = glimdd_session.q;
    glimdd_mat_t L = glimdd_mat_alloc(2 * n + 3, nc);
    glimdd_dig_t *const acc = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)nc * sizeof(glimdd_dig_t));
    for (uint32_t r = 0; r < 2 * n + 2; r++) {
        if (r < n) {
            memcpy(acc, glimdd_mat_row(&D->L, r), (size_t)nc * sizeof(glimdd_dig_t));
        } else {
            memset(acc, 0, (size_t)nc * sizeof(glimdd_dig_t));
            for (uint32_t i = 0; i < n; i++) {
                const uint32_t c = xs_below(X, q);
                const glimdd_dig_t *const g = glimdd_mat_row(&D->L, i);
                for (uint32_t j = 0; j < nc; j++) acc[j] = (glimdd_dig_t)zn_add(Z, acc[j], zn_mul(Z, c, g[j]));
            }
        }
        if (!xs4_row_zero(acc, nc)) memcpy(glimdd_mat_row(&L, L.nrows++), acc, (size_t)nc * sizeof(glimdd_dig_t));
    }
    for (uint32_t r = L.nrows; r > 1; r--) {
        const uint32_t j = xs_below(X, r);
        memcpy(acc, glimdd_mat_row(&L, r - 1), (size_t)nc * sizeof(glimdd_dig_t));
        memcpy(glimdd_mat_row(&L, r - 1), glimdd_mat_row(&L, j), (size_t)nc * sizeof(glimdd_dig_t));
        memcpy(glimdd_mat_row(&L, j), acc, (size_t)nc * sizeof(glimdd_dig_t));
    }
    glimdd_xel_t le = xel_alloc(D->level);
    for (uint32_t t = 0; t < D->t; t++) {
        memset(acc, 0, (size_t)nc * sizeof(glimdd_dig_t));
        for (uint32_t i = 0; i < n; i++) {
            const uint32_t c = xs_below(X, q);
            const glimdd_dig_t *const g = glimdd_mat_row(&D->L, i);
            for (uint32_t j = 0; j < nc; j++) acc[j] = (glimdd_dig_t)zn_add(Z, acc[j], zn_mul(Z, c, g[j]));
        }
        xel_row_elem(Z, acc, &le);
        if (xs_below(X, 2)) xel_mul(Z, &D->th[t], &le, &D->th[t]);
        else xel_mul(Z, &D->th[t], &D->th[t], &le);
    }
    D->L = L;
}

/*
 * The third input mode: the data of h0 and h1 at var + 1, each scrambled within the contract, through
 * glimdd_kprime_data_test, into *o; the caller's data must come back as they went in.
 */
static void
xs4_mode3(xs_run_t *X, uint32_t var, uint64_t h0, uint64_t h1, LIMDD_LIM L1, glimdd_kprime_out_t *o)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xdata_t D0 = glimdd_xdata_load(h0, var + 1), D1 = glimdd_xdata_load(h1, var + 1);
    xs4_scramble(X, &D0);
    xs4_scramble(X, &D1);
    /* A copy of what the call is given, to compare after it. */
    const glimdd_xdata_t *const in[2] = { &D0, &D1 };
    glimdd_dig_t *rows[2] = { NULL, NULL };
    glimdd_xel_t *th[2] = { NULL, NULL };
    for (uint32_t s = 0; s < 2; s++) {
        const glimdd_xdata_t *const D = in[s];
        rows[s] = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)(D->L.nrows + 1) * D->L.ncols * sizeof(glimdd_dig_t));
        for (uint32_t r = 0; r < D->L.nrows; r++)
            memcpy(rows[s] + (size_t)r * D->L.ncols, glimdd_mat_row(&D->L, r), (size_t)D->L.ncols * sizeof(glimdd_dig_t));
        th[s] = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)(D->t + 1) * sizeof(glimdd_xel_t));
        for (uint32_t i = 0; i < D->t; i++) {
            th[s][i] = xel_alloc(D->level);
            xel_copy(&th[s][i], &D->th[i]);
        }
    }
    const uint32_t nrows[2] = { D0.L.nrows, D1.L.nrows };
    glimdd_kprime_data_test(var, &D0, &D1, L1, o);
    bool same = D0.L.nrows == nrows[0] && D1.L.nrows == nrows[1];
    for (uint32_t s = 0; same && s < 2; s++) {
        const glimdd_xdata_t *const D = in[s];
        for (uint32_t r = 0; same && r < D->L.nrows; r++)
            same = memcmp(rows[s] + (size_t)r * D->L.ncols, glimdd_mat_row(&D->L, r), (size_t)D->L.ncols * sizeof(glimdd_dig_t)) == 0;
        for (uint32_t i = 0; same && i < D->t; i++) same = xel_eq(&th[s][i], &D->th[i]);
    }
    xs_check(X, same, "glimdd_kprime_data_test changed the data it was given");
    glimdd_scratch_close(f);
}

/*
 * One node of a stream at var = n - m - 1: its children's groups by enumeration and their stores (lgo4_store_set);
 * K' in three input modes (S1 with L1; S1' interned from its own enumeration with L1 = I; every third node,
 * scrambled data of both children), which must agree in every field; the first against lgo4_kp_brute, R(v) with
 * x_var = 0 against the node's own group where it is affordable, and Z_C against the class of prop:class where
 * that is; the counters kp_round_cut and kp_odd_cut on this worker's block moved by the cuts the outputs show.
 */
static int
xs4_node(xs4_ctx_t *ctx, const lgs_session_t *S, const lgo_group_t *Gc, const lgo_group_t *Gn, const int *col, uint32_t it)
{
    xs_run_t *X = ctx->Xa;
    xs4_count_t *K = ctx->K;
    const uint32_t m = (uint32_t)Gc->m, var = S->n - m - 1, lv = var + 1, N = Gc->N;
    lgo4_node_t *nd = (lgo4_node_t *)calloc(1, sizeof(lgo4_node_t));
    test_assert(nd != NULL);
    if (lgo4_node_make(Gc, it, &ctx->rng, nd)) {
        xs_check(X, false, "lgo4_node_make failed");
        free(nd);
        return 0;
    }
    K->nodes++;
    K->kinds[nd->kind]++;
    lgo_cx w1p[LGO_MAX_DIM];
    lgo_apply(Gc, &nd->L1, nd->w1, w1p);
    lgo_set_t S0, S1, S1p;
    lgo_set_init(&S0, Gc);
    lgo_set_init(&S1, Gc);
    lgo_set_init(&S1p, Gc);
    lgo_stab(Gc, nd->w0, &S0);
    lgo_stab(Gc, nd->w1, &S1);
    lgo_stab(Gc, w1p, &S1p);
    uint64_t h0 = 0, h1 = 0, h1p = 0;
    lgo4_kp_t bk;
    memset(&bk, 0, sizeof(bk));
    LIMDD_LIM L1 = LIMDD_LIM_IDENTITY;
    const int bad = lgo4_store_set(Gc, lv, &S0, &h0) || lgo4_store_set(Gc, lv, &S1, &h1) || lgo4_store_set(Gc, lv, &S1p, &h1p)
                    || lgo4_kp_brute(Gc, &S0, &S1p, &bk) || xs4_label(Gc, lv, col, &nd->L1, &L1);
    if (bad) {
        xs_check(X, false, "the enumeration, a store or the label failed");
    } else {
        glimdd_kprime_out_t *const o = ctx->o;
        uint64_t rc0 = 0, oc0 = 0, rc1 = 0, oc1 = 0;
        xs4_own(&rc0, &oc0);
        glimdd_kprime_test(var, h0, h1, L1, &o[0]);
        glimdd_kprime_test(var, h0, h1p, LIMDD_LIM_IDENTITY, &o[1]);
        const bool scr = it % 3 == 0;
        if (scr) xs4_mode3(X, var, h0, h1, L1, &o[2]);
        xs4_own(&rc1, &oc1);
        const uint32_t modes = scr ? 3 : 2;
        uint64_t want_rc = 0, want_oc = 0;
        for (uint32_t i = 0; i < modes; i++) {
            want_rc += xs4_round_cuts(&o[i]);
            want_oc += o[i].oddcut;
        }
        xs_check(X, rc1 - rc0 == want_rc && oc1 - oc0 == want_oc, "kp_round_cut or kp_odd_cut did not move by the cuts the outputs show");
        xs_check(X, xs4_out_eq(&o[0], &o[1]), "S1' given as its own store with L1 = I gives another output than S1 with L1");
        xs4_chain(X, var, L1, h0, h1, &o[0], &K->chain, "S1 with L1");
        xs4_chain(X, var, LIMDD_LIM_IDENTITY, h0, h1p, &o[0], &K->chain, "S1' with I");
        if (scr) {
            xs_check(X, xs4_out_eq(&o[0], &o[2]), "scrambled data give another output than the stores");
            K->scrambled++;
        }
        xs4_vs_brute(X, lv, m, &o[0], &bk, "against the enumeration");
        if (xs_affordable(Gn)) {
            lgo_cx v[LGO_MAX_DIM];
            bool r0n[LGO_MAX_DIM] = { false };
            lgo_node_vec(Gc, nd->w0, nd->w1, &nd->L1, v);
            if (lgo4_r0_node(Gn, v, r0n)) {
                xs_check(X, false, "lgo4_r0_node failed");
            } else {
                bool ok = true;
                for (uint32_t x = 0; x < N; x++) ok = ok && r0n[x] == bk.inR0[x];
                xs_check(X, ok, "R(v) cap {x_var = 0} of the node's own group is not the even part of K'");
                K->r0_node++;
            }
        }
        if (lgo_diag_count(Gc, Gc->k) * (uint64_t)S0.n * (uint64_t)S1.n <= XS4_CLASS_MAX) {
            int nz = 0;
            if (lgo4_zc_class(Gc, &S0, &S1, &nd->L1, &nz)) xs_check(X, false, "lgo4_zc_class failed");
            else xs_check(X, (nz == 2 * Gc->q) == o[0].zc2q, "Z_C of the untwisted class is not decided as K''s parity says");
            K->zc_class++;
        }
        K->kbig += o[0].t > 0;
        K->kpcut += o[0].tp < o[0].t;
        K->zc2q += o[0].zc2q;
        K->round_cut += xs4_round_cuts(&o[0]) > 0;
        K->odd_cut += o[0].oddcut > 0;
        bool later = false;
        for (uint32_t j = 0; j + 1 < o[0].nrounds && j + 1 < 16; j++)
            later = later || (o[0].rounds_out[j] < o[0].rounds_in[j] && o[0].rounds_out[j] > 0);
        K->cut_then_round += later;
    }
    lgo_set_free(&S0);
    lgo_set_free(&S1);
    lgo_set_free(&S1p);
    free(nd);
    return 0;
}

static int
xs4_session(const lgs_session_t *S)
{
    xs4_ctx_t *ctx = (xs4_ctx_t *)S->ctx;
    const xs4_cfg_t *cf = &ctx->cfg;
    test_assert(glimdd_session.x && S->n == cf->n && cf->m >= 1 && cf->m + 1 <= cf->n);
    const uint32_t lv = cf->n - cf->m;
    lgo_group_t Gc, Gn;
    lgo_group_init(&Gc, (int)cf->m, (int)cf->k, (int)cf->q, true);
    lgo_group_init(&Gn, (int)cf->m + 1, (int)cf->k, (int)cf->q, true);
    int col[LGO_MAX_SETS];
    if (lgo4_cols(&Gc, lv, col)) return 1;
    const size_t depth = glimdd_scratch_depth();
    const uint32_t nodes = Gc.size > XS4_LARGE ? XS4_NODES_LARGE : XS4_NODES;
    for (uint32_t it = 0; it < nodes; it++) {
        snprintf(ctx->Xa->where, sizeof(ctx->Xa->where), "children (%u,%u,%u,X) at level %u of %u qubits, node %u (%s)", cf->m,
                 cf->k, cf->q, lv, cf->n, it, lgo4_kind_name[it % LGO4_NKINDS]);
        if (xs4_node(ctx, S, &Gc, &Gn, col, it)) return 1;
    }
    test_assert(glimdd_scratch_depth() == depth);
    return 0;
}

/* --- XS4 (b): the fixtures' lgm4_kp records --- */

/*
 * The store at lv of a record's target r (t0 or t1; the record of kind rkind), on the cell's list: the leaf's trivial group at level n, or
 * the node record's store interned as stored at its var, lifted by ST2X level by level to lv (U5's NodeStab would
 * give the node's own store; until then the record's is taken). Its state at lv into v, *has, where the list holds
 * the node's state and lv leaves at most LGO_MAX_QUBITS qubits. 1, naming the record, if r is none of these.
 */
static int
xs4_fix_child(const xs_fix_list_t *C, const char *rkind, uint32_t j, int16_t r, const char *which, uint32_t lv, uint64_t *h,
              lgo_cx *v, bool *has, uint64_t *lifted)
{
    *h = 0;
    *has = false;
    uint32_t level = C->n;
    const lgo_cx *w = NULL;
    const lgo_cx leaf[1] = { { 1.0, 0.0 } };
    if (r == LGM4_LEAF) {
        *h = GLIMDD_STAB_TRIVIAL;
        w = leaf;
    } else if (r >= 0 && (uint32_t)r < C->nnode && C->built[r] && C->rec[r].var >= lv) {
        level = C->rec[r].var;
        if (xs_fix_store(&C->rec[r].st, C->n, C->k, level, h)) return 1;
        if (C->has_v[r]) w = C->v[r];
    } else {
        fprintf(stderr, "%s: cell (%u,%u,%u,X), %s record %u: the %s target %d is neither the leaf nor a built node of the list"
                " at or below level %u\n", C->part, C->n, C->k, C->q, rkind, j, which, (int)r, lv);
        return 1;
    }
    for (uint32_t l = level; l-- > lv;) {
        *h = glimdd_stab_lift1_x(*h, l);
        (*lifted)++;
    }
    if (w != NULL && C->n - lv <= LGO_MAX_QUBITS) {
        lgo_lift(w, (int)(C->n - level), (int)(level - lv), v);
        *has = true;
    }
    return 0;
}

/* The label D(d) X^x at lv of a fixture record (its digits in the fixtures' set order at lv), scalar 1. */
static LIMDD_LIM
xs4_fix_label(uint32_t n, uint32_t k, uint32_t lv, uint32_t x, const uint8_t *d)
{
    glimdd_set_t set[LGO_MAX_SETS * 4];
    const uint32_t M = xs_fix_sets(n, k, lv, set);
    uint64_t key[LGO_MAX_SETS * 4];
    glimdd_dig_t dig[LGO_MAX_SETS * 4];
    uint32_t nd = 0;
    for (uint32_t j = 0; j < M; j++) {
        if (d[j] == 0) continue;
        key[nd] = glimdd_set_skey(&set[j]);
        dig[nd] = (glimdd_dig_t)d[j];
        nd++;
    }
    const glimdd_xmask_t mx = xs_fix_mask(lv, n - lv, x);
    return glimdd_lim_make(&mx, nd, key, dig, xs_wgt(1, 0));
}

/* The fixtures' masks at u8 offset off (count n, on m qubits from lv), as library masks. */
static void
xs4_fix_masks(uint32_t off, uint32_t n, uint32_t lv, uint32_t m, glimdd_xmask_t *out)
{
    for (uint32_t i = 0; i < n; i++) out[i] = xs_fix_mask(lv, m, lgm4_u8[off + i]);
}

/* An output against its kp record, exactly as stored: K, K', the parity, R0, Z_C, the rounds and the cuts. */
static void
xs4_vs_record(xs_run_t *X, uint32_t q, uint32_t lv, uint32_t m, const lgm4_kp_t *R, const glimdd_kprime_out_t *o)
{
    glimdd_xmask_t A[LGO_MAX_QUBITS + 1], R0[LGO_MAX_QUBITS + 1];
    memset(A, 0, sizeof(A));
    memset(R0, 0, sizeof(R0));
    const bool fits = R->nk <= m && R->nkp <= m && R->nr0 <= m && R->nrounds <= 16 && m <= LGO_MAX_QUBITS;
    xs_check(X, fits, "the record's bases are larger than its children have qubits");
    if (!fits) return;
    bool ok = o->t == R->nk;
    xs4_fix_masks(R->k, R->nk, lv, m, A);
    xs_check(X, xs4_is_rref(R->nk, A), "the record's K, converted, is not reduced echelon in the library's order");
    for (uint32_t i = 0; ok && i < R->nk; i++) ok = glimdd_xmask_cmp(&A[i], &o->K[i]) == 0;
    xs_check(X, ok, "K is not the record's");
    ok = o->tp == R->nkp;
    xs4_fix_masks(R->kp, R->nkp, lv, m, A);
    xs_check(X, xs4_is_rref(R->nkp, A), "the record's K', converted, is not reduced echelon in the library's order");
    for (uint32_t i = 0; ok && i < R->nkp; i++)
        ok = glimdd_xmask_cmp(&A[i], &o->Kp[i]) == 0 && o->parity[i] == lgm4_u8[R->parity + i];
    xs_check(X, ok, "K' or its parity is not the record's");
    const uint32_t nr0 = o->tp <= m ? xs4_r0(o, R0) : UINT32_MAX;
    ok = nr0 == R->nr0 && o->nr0 == R->nr0;
    xs4_fix_masks(R->r0, R->nr0, lv, m, A);
    for (uint32_t i = 0; ok && i < R->nr0; i++) ok = glimdd_xmask_cmp(&A[i], &R0[i]) == 0;
    xs_check(X, ok, "R(v) cap {x_var = 0}, formed from K' and its parity, is not the record's R0");
    xs_check(X, R->zc == (o->zc2q ? 2 * q : q), "Z_C is not the record's");
    ok = o->nrounds == R->nrounds;
    for (uint32_t j = 0; ok && j < R->nrounds; j++)
        ok = o->rounds_in[j] == lgm4_u8[R->rounds + 2 * j] && o->rounds_out[j] == lgm4_u8[R->rounds + 2 * j + 1];
    xs_check(X, ok, "the 2-part's rounds are not the record's");
    xs_check(X, o->oddcut == R->oddcut, "the odd part's cuts are not the record's");
}

static int
xs4_fix_session(const lgs_session_t *S)
{
    xs4_ctx_t *ctx = (xs4_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xb;
    xs4_count_t *K = ctx->K;
    const lgm4_cell_t *c = &lgm4_cell[ctx->cell];
    test_assert(glimdd_session.x && c->nnode <= XS_FIX_MAX_NODES);
    xs_fix_list_t *C = (xs_fix_list_t *)calloc(1, sizeof(xs_fix_list_t));
    test_assert(C != NULL);
    C->part = "xs4 (b)";
    C->n = c->n;
    C->k = c->k;
    C->q = c->q;
    C->nnode = c->nnode;
    C->rec = &lgm4_node[c->node];
    xs_fix_build_checked(X, C);
    const size_t depth = glimdd_scratch_depth();
    glimdd_kprime_out_t *const o = ctx->o;
    for (uint32_t j = 0; j < c->nkp; j++) {
        const lgm4_kp_t *R = &lgm4_kp[c->kp + j];
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) lgm4_kp record %u (var %u, t0 %d, t1 %d)", c->n, c->k, c->q, j,
                 (unsigned)R->var, (int)R->t0, (int)R->t1);
        if (R->var >= c->n) {
            fprintf(stderr, "xs4 (b): cell (%u,%u,%u,X), lgm4_kp record %u: var %u\n", c->n, c->k, c->q, j, (unsigned)R->var);
            xs_check(X, false, "the record's var is no level of the cell");
            continue;
        }
        const uint32_t var = R->var, lv = var + 1, m = c->n - lv;
        uint64_t h0 = 0, h1 = 0;
        lgo_cx v0[LGO_MAX_DIM], v1[LGO_MAX_DIM];
        memset(v0, 0, sizeof(v0));
        memset(v1, 0, sizeof(v1));
        bool has0 = false, has1 = false;
        if (xs4_fix_child(C, "lgm4_kp", j, R->t0, "t0", lv, &h0, v0, &has0, &K->fix_lifted)
            || xs4_fix_child(C, "lgm4_kp", j, R->t1, "t1", lv, &h1, v1, &has1, &K->fix_lifted)) {
            xs_check(X, false, "a child of the record could not be read");
            continue;
        }
        /* Step U5's rows: the same stores from NodeStab and ST3X on the list's nodes, glimdd_stab_at at var + 1. */
        const uint64_t a0 = glimdd_stab_at(lv, R->t0 == LGM4_LEAF ? LIMDD_TERMINAL : C->t[R->t0]);
        const uint64_t a1 = glimdd_stab_at(lv, R->t1 == LGM4_LEAF ? LIMDD_TERMINAL : C->t[R->t1]);
        xs_check(X, a0 == h0 && a1 == h1, "glimdd_stab_at on the list's nodes is not the node records' stores lifted");
        K->fix_stab_at++;
        const LIMDD_LIM L1 = xs4_fix_label(c->n, c->k, lv, R->x, &lgm4_u8[R->d]);
        glimdd_kprime_test(var, h0, h1, L1, &o[0]);
        xs4_vs_record(X, c->q, lv, m, R, &o[0]);
        xs4_chain(X, var, L1, h0, h1, &o[0], &K->fix_chain, "the record's node");
        K->fix_records++;
        K->fix_kbig += o[0].t > 0;
        K->fix_kpcut += o[0].tp < o[0].t;
        K->fix_zc2q += o[0].zc2q;
        K->fix_round_cut += xs4_round_cuts(&o[0]) > 0;
        K->fix_odd_cut += o[0].oddcut > 0;
        if (j % 3 == 0) {
            xs4_mode3(X, var, h0, h1, L1, &o[2]);
            xs_check(X, xs4_out_eq(&o[0], &o[2]), "scrambled data give another output than the record's stores");
            K->fix_scrambled++;
        }
        /* The enumeration, where the list holds both children's states and their group is affordable. */
        if (!has0 || !has1) continue;
        lgo_group_t Gc;
        lgo_group_init(&Gc, (int)m, (int)c->k, (int)c->q, true);
        if (!xs_affordable(&Gc)) continue;
        uint8_t dd[LGO_MAX_SETS];
        memset(dd, 0, sizeof(dd));
        for (int s = 0; s < Gc.M; s++) dd[s] = lgm4_u8[R->d + (uint32_t)s];
        const lgo_lim_t L1o = lgo_lim_make(&Gc, R->x, dd, lgo_c(1.0, 0.0));
        lgo_cx w1p[LGO_MAX_DIM];
        lgo_apply(&Gc, &L1o, v1, w1p);
        lgo_set_t S0, S1p;
        lgo_set_init(&S0, &Gc);
        lgo_set_init(&S1p, &Gc);
        lgo_stab(&Gc, v0, &S0);
        lgo_stab(&Gc, w1p, &S1p);
        lgo4_kp_t bk;
        memset(&bk, 0, sizeof(bk));
        if (lgo4_kp_brute(&Gc, &S0, &S1p, &bk)) xs_check(X, false, "lgo4_kp_brute failed");
        else xs4_vs_brute(X, lv, m, &o[0], &bk, "the record's node against the enumeration");
        lgo_set_free(&S0);
        lgo_set_free(&S1p);
        K->fix_brute++;
    }
    test_assert(glimdd_scratch_depth() == depth);
    free(C);
    return 0;
}

/* --- XS4 (c): issue 4's two instances, literal --- */

/*
 * Issue 4 (a), the note's exa:omega2q (a), k = 1 and q = 2 with X: the low child |+>|0> and the high child
 * (|0> + i|1>)|1> on qubits 1 and 2, under the label X_2, for a node at 0: K' = span{X_1} with parity 1, so
 * R(v) cap {x_0 = 0} = {0} and Z_C = <w_4>. Issue 4 (b), k = 0 and q = 4 with X: both children |00> + |11>,
 * under the label w_8^5 R_4[2]^3 X_1 X_2: K = span{X_1 X_2}, whose Delta has the top digits
 * (2, 0), each reached by B = span{(1, 3)} and the pair not: K' = {0}, rounds (1, 1) and (1, 0). The stores come
 * from the enumeration of the states, the labels are made here: no node is made, so no R2 decision is read.
 * Each also against lgo4_kp_brute; and the fixtures' kp records of the same nodes (the roots of ex:omega2q_a and
 * of ex:issue4b) hold the same values.
 */
static int
xs4_literal_session(const lgs_session_t *S)
{
    xs4_ctx_t *ctx = (xs4_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xc;
    const bool a = ctx->literal == 0;
    test_assert(glimdd_session.x && S->n == 3);
    lgo_group_t Gc;
    lgo_group_init(&Gc, 2, (int)S->k, (int)S->q, true);
    int col[LGO_MAX_SETS];
    if (lgo4_cols(&Gc, 1, col)) return 1;
    lgo_cx w0[4] = { { 1, 0 }, { 0, 0 }, { 1, 0 }, { 0, 0 } }, w1[4] = { { 0, 0 }, { 1, 0 }, { 0, 0 }, { 0, 1 } };
    if (!a) {
        const lgo_cx bell[4] = { { 1, 0 }, { 0, 0 }, { 0, 0 }, { 1, 0 } };
        memcpy(w0, bell, sizeof(w0));
        memcpy(w1, bell, sizeof(w1));
    }
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    const int qb[1] = { 1 };
    if (!a) d[lgo_set_index(&Gc, qb, 1)] = 3;
    const lgo_lim_t L1o = lgo_lim_make(&Gc, a ? 1u : 3u, d, lgo_c(1.0, 0.0));
    uint64_t h0 = 0, h1 = 0;
    LIMDD_LIM L1 = LIMDD_LIM_IDENTITY;
    if (lgo4_store(&Gc, 1, w0, &h0) || lgo4_store(&Gc, 1, w1, &h1) || xs4_label(&Gc, 1, col, &L1o, &L1)) {
        xs_check(X, false, "the stores or the label of the row could not be made");
        return 0;
    }
    if (!a) {
        /* The scalar w_8^5 = -(1 + i) / sqrt 2 on the label: it cancels. */
        const glimdd_frame_t f = glimdd_scratch_open();
        EVBDD_WGT lam = EVBDD_ZERO;
        const glimdd_xel_t e = xel_from_lim(L1, 1, &lam);
        L1 = xel_to_lim(&e, qisq2_lookup(0, 1, -1, 2, 0, 1, -1, 2));
        glimdd_scratch_close(f);
    }
    glimdd_kprime_out_t *const o = ctx->o;
    glimdd_kprime_test(0, h0, h1, L1, &o[0]);
    xs4_chain(X, 0, L1, h0, h1, &o[0], &ctx->K->lit_chain, a ? "issue 4 (a)" : "issue 4 (b)");
    glimdd_xmask_t x1, x12;
    memset(&x1, 0, sizeof(x1));
    glimdd_xmask_flip(&x1, 1);
    x12 = x1;
    glimdd_xmask_flip(&x12, 2);
    if (a) {
        xs_check(X, o[0].tp == 1 && glimdd_xmask_cmp(&o[0].Kp[0], &x1) == 0, "issue 4 (a): K' is not span{X_1}");
        xs_check(X, o[0].tp == 1 && o[0].parity[0] == 1, "issue 4 (a): the parity on K' is not [1]");
        xs_check(X, o[0].nr0 == 0, "issue 4 (a): R(v) cap {x_0 = 0} is not {0}");
        xs_check(X, o[0].zc2q, "issue 4 (a): Z_C is not <w_4>");
    } else {
        xs_check(X, o[0].t == 1 && glimdd_xmask_cmp(&o[0].K[0], &x12) == 0, "issue 4 (b): K is not span{X_1 X_2}");
        xs_check(X, o[0].tp == 0 && o[0].nr0 == 0, "issue 4 (b): K' is not {0}");
        xs_check(X, o[0].nrounds == 2 && o[0].rounds_in[0] == 1 && o[0].rounds_out[0] == 1 && o[0].rounds_in[1] == 1
                        && o[0].rounds_out[1] == 0, "issue 4 (b): the rounds are not (1, 1) and (1, 0)");
    }
    /* The enumeration agrees. */
    lgo_cx w1p[4];
    lgo_apply(&Gc, &L1o, w1, w1p);
    lgo_set_t S0, S1p;
    lgo_set_init(&S0, &Gc);
    lgo_set_init(&S1p, &Gc);
    lgo_stab(&Gc, w0, &S0);
    lgo_stab(&Gc, w1p, &S1p);
    lgo4_kp_t bk;
    memset(&bk, 0, sizeof(bk));
    if (lgo4_kp_brute(&Gc, &S0, &S1p, &bk)) xs_check(X, false, "lgo4_kp_brute failed on the literal row");
    else xs4_vs_brute(X, 1, 2, &o[0], &bk, a ? "issue 4 (a) against the enumeration" : "issue 4 (b) against the enumeration");
    lgo_set_free(&S0);
    lgo_set_free(&S1p);
    return 0;
}

/*
 * --- XS4 (c): K' with an even first basis vector and an odd later one ---
 *
 * Z_C = <w_2q> iff the parity is not 0 on K' (cor:kp-stab (ii)), so it must be read off every basis vector, not
 * the first: the streams and the fixtures have no node whose K' basis starts even and goes on odd (the review of
 * steps U0 to U4), and these rows do. A node at 0 over children on qubits 1 to m: w0 is |+> on every qubit, w1 the
 * same but on qubit j, which holds a state that X, times a diagonal, sends to w_2q^e times itself for an odd e:
 * |-> at q = 1 and at q = 3 (-1 is w_2q^q with q odd), |0> + i|1> at q = 2 (fixed by w_4^3 Z X, whose digit has
 * arity 1 <= k = 1, so no top set sees it); L1 = I. Over X_i the quotient Delta is I for i != j and has that odd
 * phase for i = j, so K = K' = all X-parts on qubits 1 to m, the parity on its basis is 1 at j alone, R(v) cap
 * {x_0 = 0} has dimension m - 1, and Z_C = <w_2q>. The stores come from the enumeration, L1 is I, no node is made:
 * nothing R2 decides is read.
 */
typedef struct {
    uint32_t k, q, m, j;        /* the children on m qubits, the odd one local qubit j (0 the top-most), j > 0 */
    const char *name;
} xs4_par_row_t;

static const xs4_par_row_t xs4_par_rows[] = {
    { 0, 1, 2, 1, "(0,1,X): |+>|+> and |+>|->" },
    { 1, 2, 2, 1, "(1,2,X): |+>|+> and |+>(|0> + i|1>)" },
    { 0, 3, 3, 1, "(0,3,X): |+>|+>|+> and |+>|->|+>" },
};
#define XS4_NPAR ((uint32_t)(sizeof(xs4_par_rows) / sizeof(xs4_par_rows[0])))

static int
xs4_parity_session(const lgs_session_t *S)
{
    xs4_ctx_t *ctx = (xs4_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xc;
    test_assert(ctx->literal < XS4_NPAR);
    const xs4_par_row_t *P = &xs4_par_rows[ctx->literal];
    test_assert(glimdd_session.x && S->n == P->m + 1 && S->k == P->k && S->q == P->q && P->j > 0 && P->j < P->m);
    const uint32_t m = P->m, N = UINT32_C(1) << m, bj = xs_qbit(m, P->j);
    lgo_group_t Gc;
    lgo_group_init(&Gc, (int)m, (int)P->k, (int)P->q, true);
    lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM];
    memset(w0, 0, sizeof(w0));
    memset(w1, 0, sizeof(w1));
    for (uint32_t s = 0; s < N; s++) {
        w0[s] = lgo_c(1.0, 0.0);
        w1[s] = (s & bj) == 0 ? lgo_c(1.0, 0.0) : (P->q == 2 ? lgo_c(0.0, 1.0) : lgo_c(-1.0, 0.0));
    }
    uint64_t h0 = 0, h1 = 0;
    if (lgo4_store(&Gc, 1, w0, &h0) || lgo4_store(&Gc, 1, w1, &h1)) {
        xs_check(X, false, "the stores of the row could not be made");
        return 0;
    }
    glimdd_kprime_out_t *const o = ctx->o;
    glimdd_kprime_test(0, h0, h1, LIMDD_LIM_IDENTITY, &o[0]);
    bool ok = o[0].t == m && o[0].tp == m && o[0].nr0 == m - 1;
    for (uint32_t i = 0; ok && i < m; i++) {
        glimdd_xmask_t e;
        memset(&e, 0, sizeof(e));
        glimdd_xmask_flip(&e, 1 + i);
        ok = glimdd_xmask_cmp(&o[0].K[i], &e) == 0 && glimdd_xmask_cmp(&o[0].Kp[i], &e) == 0
             && o[0].parity[i] == (i == P->j ? 1u : 0u);
    }
    xs_check(X, ok, "K = K' is not span{X_1, ..., X_m} with the parity 1 at the odd qubit alone and R0 of dimension m - 1");
    xs_check(X, o[0].zc2q, "Z_C is not <w_2q>, though a basis vector of K' after the first has odd parity");
    /* Scrambled data, the chain without moves, the enumeration and the class of prop:class agree. */
    xs4_mode3(X, 0, h0, h1, LIMDD_LIM_IDENTITY, &o[2]);
    xs_check(X, xs4_out_eq(&o[0], &o[2]), "scrambled data give another output than the stores");
    xs4_chain(X, 0, LIMDD_LIM_IDENTITY, h0, h1, &o[0], &ctx->K->lit_chain, P->name);
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    const lgo_lim_t L1o = lgo_lim_make(&Gc, 0, d, lgo_c(1.0, 0.0));
    lgo_set_t S0, S1;
    lgo_set_init(&S0, &Gc);
    lgo_set_init(&S1, &Gc);
    lgo_stab(&Gc, w0, &S0);
    lgo_stab(&Gc, w1, &S1);
    lgo4_kp_t bk;
    memset(&bk, 0, sizeof(bk));
    if (lgo4_kp_brute(&Gc, &S0, &S1, &bk)) xs_check(X, false, "lgo4_kp_brute failed on the row");
    else xs4_vs_brute(X, 1, m, &o[0], &bk, "the row against the enumeration");
    const bool small = lgo_diag_count(&Gc, Gc.k) * (uint64_t)S0.n * (uint64_t)S1.n <= XS4_CLASS_MAX;
    int nz = 0;
    if (!small) xs_check(X, false, "the row's class is too large to enumerate");
    else if (lgo4_zc_class(&Gc, &S0, &S1, &L1o, &nz)) xs_check(X, false, "lgo4_zc_class failed on the row");
    else xs_check(X, nz == 2 * Gc.q, "Z_C of the row's class is not <w_2q>");
    lgo_set_free(&S0);
    lgo_set_free(&S1);
    return 0;
}

/*
 * The kp record of the root of the first state of the family "ex:..." in the fixtures, matched by its node record's
 * var, children and high label; NULL, naming the family, if there is none.
 */
static const lgm4_kp_t *
xs4_fix_root_kp(const char *family, const lgm4_cell_t **cell)
{
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        const lgm4_cell_t *cl = &lgm4_cell[c];
        for (uint32_t s = 0; s < cl->nstate; s++) {
            const lgm4_state_t *st = &lgm4_state[cl->state + s];
            if (strcmp(lgm4_family[st->family], family) != 0 || st->root < 0 || (uint32_t)st->root >= cl->nnode) continue;
            const lgm4_node_t *nr = &lgm4_node[cl->node + (uint32_t)st->root];
            const uint32_t M = (uint32_t)lgm4_nsets((int)(cl->n - nr->var - 1), (int)cl->k);
            for (uint32_t j = 0; j < cl->nkp; j++) {
                const lgm4_kp_t *R = &lgm4_kp[cl->kp + j];
                if (R->var != nr->var || R->t0 != nr->low || R->t1 != nr->high || R->x != nr->high_x) continue;
                if (memcmp(&lgm4_u8[R->d], &lgm4_u8[nr->high_d], M) != 0) continue;
                *cell = cl;
                return R;
            }
        }
    }
    fprintf(stderr, "xs4 (c): no lgm4_kp record for the root of the family %s\n", family);
    return NULL;
}

static int
xs4(void)
{
    if (xs23_env()) return 1;
    xs_run_t X, Xb, Xc;
    memset(&X, 0, sizeof(X));
    memset(&Xb, 0, sizeof(Xb));
    memset(&Xc, 0, sizeof(Xc));
    X.part = "xs4 (a)";
    Xb.part = "xs4 (b)";
    Xc.part = "xs4 (c)";
    X.rng = xs23_seed ^ UINT64_C(0x4444);
    Xb.rng = xs23_seed ^ UINT64_C(0x4b4b);
    Xc.rng = xs23_seed ^ UINT64_C(0x4c4c);
    xs4_count_t K;
    memset(&K, 0, sizeof(K));
    xs4_ctx_t *ctx = (xs4_ctx_t *)calloc(1, sizeof(xs4_ctx_t));
    test_assert(ctx != NULL);
    ctx->Xa = &X;
    ctx->Xb = &Xb;
    ctx->Xc = &Xc;
    ctx->K = &K;
    ctx->rng = xs23_seed ^ UINT64_C(0x4e4f444553);
    uint64_t checks = 0, fails = 0, checks_b = 0, fails_b = 0, checks_c = 0, fails_c = 0;

    /* (a) The streams: children of 1 to 3 qubits, k <= 2, q from 1 to 24 (12 and 24: the CRT split with both parts). */
    static const uint32_t qs[] = { 1, 2, 3, 4, 6, 8, 12, 24 };
    xs4_cfg_t cfgs[96];
    memset(cfgs, 0, sizeof(cfgs));
    uint32_t ncfg = 0;
    for (size_t iq = 0; iq < sizeof(qs) / sizeof(qs[0]); iq++)
        for (uint32_t m = 1; m <= 3; m++)
            for (uint32_t k = 0; k <= 2 && k <= m; k++) {
                lgo_group_t Gc;
                lgo_group_init(&Gc, (int)m, (int)k, (int)qs[iq], true);
                if (!xs_affordable(&Gc) || (qs[iq] > 8 && Gc.size > XS4_LARGE)) continue;
                const xs4_cfg_t cf = { m, k, qs[iq], m + 1 };
                cfgs[ncfg++] = cf;
            }
    /* At W = 2, children whose qubits lie on both sides of qubit 64. */
    if (LIMDD_PAULI_WORDS >= 2) {
        const xs4_cfg_t far[] = { { 3, 0, 2, 66 }, { 3, 1, 4, 66 }, { 2, 1, 6, 65 }, { 3, 0, 12, 66 } };
        for (size_t i = 0; i < sizeof(far) / sizeof(far[0]); i++) cfgs[ncfg++] = far[i];
    }
    test_assert(ncfg <= sizeof(cfgs) / sizeof(cfgs[0]));
    for (uint32_t i = 0; i < ncfg; i++) {
        ctx->cfg = cfgs[i];
        lgs_session_t S = lgs_session_of(cfgs[i].n, cfgs[i].k, cfgs[i].q, 8 % cfgs[i].q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs4_session);
        S.x = true;
        S.ctx = ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs4 (a): children (%u,%u,%u,X) in %u qubits failed\n", cfgs[i].m, cfgs[i].k, cfgs[i].q, cfgs[i].n);
            free(ctx);
            return 1;
        }
        K.cfgs++;
        K.straddle += cfgs[i].n > cfgs[i].m + 1;
    }
    char line[1024];
    snprintf(line, sizeof(line),
             "xs4 (a): seed %" PRIu64 ", %" PRIu64 " configurations of children with X (%" PRIu64 " of them across qubit 64),"
             " %" PRIu64 " nodes of the streams (coset %" PRIu64 ", ghz %" PRIu64 ", eigen %" PRIu64 ", x-sym %" PRIu64
             ", hyper %" PRIu64 ", w_2q %" PRIu64 ", skip %" PRIu64 ", unfold %" PRIu64 ", same %" PRIu64 "): K' with L1, with"
             " S1' and I, and on scrambled data (%" PRIu64 ") alike, and against the enumeration (K > 0 on %" PRIu64 ", K' < K on"
             " %" PRIu64 ", Z_C = <w_2q> on %" PRIu64 ", a round cut on %" PRIu64 " (%" PRIu64 " with a later round on what it left),"
             " an odd cut on %" PRIu64 "); R0 against the node's own group on %" PRIu64 ", Z_C against the class on %" PRIu64
             "; the chain without moves (cor:r4x-kprime) the same K' and parity on %" PRIu64,
             xs23_seed, K.cfgs, K.straddle, K.nodes, K.kinds[LGO4_COSET], K.kinds[LGO4_GHZ], K.kinds[LGO4_EIGEN], K.kinds[LGO4_XSYM],
             K.kinds[LGO4_HYPER], K.kinds[LGO4_Z2Q], K.kinds[LGO4_SKIP], K.kinds[LGO4_UNFOLD], K.kinds[LGO4_SAME], K.scrambled,
             K.kbig, K.kpcut, K.zc2q, K.round_cut, K.cut_then_round, K.odd_cut, K.r0_node, K.zc_class, K.chain);
    xs_line(&X, &checks, &fails, line);
    test_assert(K.kbig > 0 && K.kpcut > 0 && K.zc2q > 0 && K.round_cut > 0 && K.cut_then_round > 0 && K.odd_cut > 0);
    test_assert(K.r0_node > 0 && K.zc_class > 0 && K.scrambled > 0 && (LIMDD_PAULI_WORDS < 2 || K.straddle > 0));
    test_assert(K.chain == 2 * K.nodes);

    /* (b) The fixtures' lgm4_kp records, cell by cell. */
    uint32_t cells = 0;
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        if (lgm4_cell[c].nkp == 0) continue;
        cells++;
        ctx->cell = c;
        const lgm4_cell_t *cl = &lgm4_cell[c];
        lgs_session_t S = lgs_session_of(cl->n, cl->k, cl->q, 8 % cl->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs4_fix_session);
        S.x = true;
        S.ctx = ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs4 (b): fixture cell (%u,%u,%u,X) failed\n", cl->n, cl->k, cl->q);
            free(ctx);
            return 1;
        }
    }
    snprintf(line, sizeof(line),
             "xs4 (b): %" PRIu64 " lgm4_kp records of %u cells, each on its cell's list built by hand with the records' words,"
             " the children's stores the node records' as stored, lifted by ST2X over %" PRIu64 " levels: K, K', the parity,"
             " R0, Z_C, the rounds and the cuts as stored (K > 0 on %" PRIu64 ", K' < K on %" PRIu64 ", Z_C = <w_2q> on %" PRIu64
             ", a round cut on %" PRIu64 ", an odd cut on %" PRIu64 "); %" PRIu64 " again on scrambled data, %" PRIu64
             " against the enumeration, %" PRIu64 " against the chain without moves; the children's stores from NodeStab"
             " (glimdd_stab_at on the list's nodes) the node records' lifted on %" PRIu64,
             K.fix_records, cells, K.fix_lifted, K.fix_kbig, K.fix_kpcut, K.fix_zc2q, K.fix_round_cut, K.fix_odd_cut,
             K.fix_scrambled, K.fix_brute, K.fix_chain, K.fix_stab_at);
    xs_line(&Xb, &checks_b, &fails_b, line);
    test_assert(K.fix_records == LGM4_N_KP && K.fix_brute > 0 && K.fix_round_cut > 0 && K.fix_odd_cut > 0 && K.fix_zc2q > 0);
    test_assert(K.fix_chain == K.fix_records && K.fix_stab_at == K.fix_records);

    /* (c) Issue 4's instances, literal, and the fixtures' records of the same nodes. */
    for (uint32_t r = 0; r < 2; r++) {
        ctx->literal = r;
        lgs_session_t S = lgs_session_of(3, r == 0 ? 1 : 0, r == 0 ? 2 : 4, QISQ2_MAP, xs4_literal_session);
        S.x = true;
        S.ctx = ctx;
        snprintf(Xc.where, sizeof(Xc.where), "issue 4 (%c)", r == 0 ? 'a' : 'b');
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs4 (c): issue 4 (%c) failed\n", r == 0 ? 'a' : 'b');
            free(ctx);
            return 1;
        }
    }
    /* (c) K' whose first basis vector is even and a later one odd. */
    for (uint32_t r = 0; r < XS4_NPAR; r++) {
        const xs4_par_row_t *P = &xs4_par_rows[r];
        ctx->literal = r;
        lgs_session_t S = lgs_session_of(P->m + 1, P->k, P->q, 8 % P->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs4_parity_session);
        S.x = true;
        S.ctx = ctx;
        snprintf(Xc.where, sizeof(Xc.where), "the parity row %s", P->name);
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs4 (c): the parity row %s failed\n", P->name);
            free(ctx);
            return 1;
        }
    }
    const lgm4_cell_t *ca = NULL, *cb = NULL;
    const lgm4_kp_t *Ra = xs4_fix_root_kp("ex:omega2q_a", &ca), *Rb = xs4_fix_root_kp("ex:issue4b", &cb);
    snprintf(Xc.where, sizeof(Xc.where), "the fixtures' records of issue 4");
    xs_check(&Xc, Ra != NULL && ca != NULL && Ra->nkp == 1 && lgm4_u8[Ra->kp] == 2 && lgm4_u8[Ra->parity] == 1 && Ra->nr0 == 0
                      && Ra->zc == 2 * ca->q, "the record of ex:omega2q_a's root is not issue 4 (a)");
    xs_check(&Xc, Rb != NULL && cb != NULL && Rb->nk == 1 && lgm4_u8[Rb->k] == 3 && Rb->nkp == 0 && Rb->nrounds == 2
                      && lgm4_u8[Rb->rounds] == 1 && lgm4_u8[Rb->rounds + 1] == 1 && lgm4_u8[Rb->rounds + 2] == 1
                      && lgm4_u8[Rb->rounds + 3] == 0, "the record of ex:issue4b's root is not issue 4 (b)");
    snprintf(line, sizeof(line),
             "xs4 (c): issue 4's two instances literal, by hand on stores from the enumeration: (a) K' = span{X_1}, parity [1],"
             " R(v) cap {x_0 = 0} = {0}, Z_C = <w_4>; (b) K = span{X_1 X_2}, K' = {0}, rounds (1, 1), (1, 0); each against"
             " the enumeration and the chain without moves, and the fixtures' records of ex:omega2q_a's and ex:issue4b's roots the"
             " same; and K' with an even first basis vector and an odd later one, literal on stores from the enumeration with"
             " L1 = I, (0,1,X) |+>|+> and |+>|->, (1,2,X) |+>|+> and |+>(|0> + i|1>), parity [0, 1], (0,3,X) |+>|+>|+> and"
             " |+>|->|+>, parity [0, 1, 0], each with Z_C = <w_2q> and against scrambled data, the chain without moves, the"
             " enumeration and the class");
    xs_line(&Xc, &checks_c, &fails_c, line);
    test_assert(K.lit_chain == 2 + XS4_NPAR);
    printf("xs4: L(v) and the fibre minima of NX5, which every call computes and drops, are compared in NodeStab's stores by XS5\n");
    free(ctx);
    test_assert(X.fails == 0 && Xb.fails == 0 && Xc.fails == 0);
    return 0;
}

/* --- XS6: R4X ------------------------------------------------------------------------------------- */

#define XS6_NODES 36                        /* nodes per configuration of the streams: three of each kind */
#define XS6_NODES_LARGE 12                  /* where a child's group has more than XS4_LARGE elements */
#define XS6_TRUE_MAX (UINT64_C(1) << 16)    /* the node's group modulo phase up to which the TRUE class is enumerated */
#define XS6_SCALARS 9                       /* the scalars a node's label takes: 8 exact on qisq2, a ninth on floats */

/* The six branch counters of design 7.1's XS6 row, in this order. */
enum { XS6_ODDCOSET, XS6_HALF, XS6_EM_KEEP, XS6_EM_FIX, XS6_EM_DROP, XS6_ODDLIFT, XS6_NBR };
static const char *const xs6_br_name[XS6_NBR] = { "r4x_oddcoset", "r4x_half", "r4x_em_keep", "r4x_em_fix", "r4x_em_drop",
                                                  "r4x_oddlift" };

typedef struct {
    uint64_t nodes, kinds[LGO4_NKINDS_R4X], cfgs, straddle, same, twist, skip, skip_brute, unfold, zc2q, label1;
    uint64_t true_cls, formula_cls, pairs_cls, pairs, witness, scrambled, xone, xone_eq, xone_stab;
    uint64_t br[XS6_NBR];
    uint64_t fix_records, fix_skip, fix_same, fix_twist, fix_zc2q, fix_brute, fix_lifted;
    uint64_t lit;
} xs6_count_t;

typedef struct {
    xs_run_t *Xa, *Xb, *Xc;             /* (a) the streams, (b) the fixtures, (c) the literal rows */
    xs6_count_t *K;
    xs4_cfg_t cfg;
    uint32_t cell, literal;
    uint64_t rng;
} xs6_ctx_t;

/* This worker's six branch counters, from its own block (no TOGETHER inside a session's task). */
static void
xs6_own(uint64_t *v)
{
    const glimdd_xblock_t *b = glimdd_xtls_block;
    v[XS6_ODDCOSET] = b == NULL ? 0 : b->stats.r4x_oddcoset;
    v[XS6_HALF] = b == NULL ? 0 : b->stats.r4x_half;
    v[XS6_EM_KEEP] = b == NULL ? 0 : b->stats.r4x_em_keep;
    v[XS6_EM_FIX] = b == NULL ? 0 : b->stats.r4x_em_fix;
    v[XS6_EM_DROP] = b == NULL ? 0 : b->stats.r4x_em_drop;
    v[XS6_ODDLIFT] = b == NULL ? 0 : b->stats.r4x_oddlift;
}

/*
 * Scalar number c of a node's label in the session's weights, and its value in *z: 1, -1, i, -i, 2, 1 + i, 2 - i and
 * w_8, exact on qisq2, and on floats a ninth, 3/2 e^(0.3 i), whose argument lies on no boundary of a sector.
 */
static EVBDD_WGT
xs6_scalar(uint32_t c, lgo_cx *z)
{
    static const int re[7] = { 1, -1, 0, 0, 2, 1, 2 }, im[7] = { 0, 0, 1, -1, 0, 1, -1 };
    if (c < 7) {
        *z = lgo_c((double)re[c], (double)im[c]);
        return xs_wgt(re[c], im[c]);
    }
    if (c == 7) {
        *z = lgo_omega(8, 1);
        if (sylvan_get_edge_weight_type() == WGT_QISQ2) return qisq2_lookup(0, 1, 1, 2, 0, 1, 1, 2);
        return complex_lookup(z->re, z->im);
    }
    *z = lgo_c(1.5 * cos(0.3), 1.5 * sin(0.3));
    return complex_lookup(z->re, z->im);
}

/* *out = the library's label at lv of the oracle's group part of L on Gc, with the scalar w. 1 on a failed conversion. */
static int
xs6_label(const lgo_group_t *Gc, uint32_t lv, const int *col, const lgo_lim_t *L, EVBDD_WGT w, LIMDD_LIM *out)
{
    LIMDD_LIM one = LIMDD_LIM_IDENTITY;
    if (xs4_label(Gc, lv, col, L, &one)) return 1;
    *out = glimdd_lim_with_weight(one, w);
    return 0;
}

/* Whether the oracle's g fixes the dense vector w of Gc's qubits. */
static bool
xs6_fixes(const lgo_group_t *Gc, const lgo_lim_t *g, const lgo_cx *w)
{
    lgo_cx gw[LGO_MAX_DIM];
    lgo_apply(Gc, g, w, gw);
    return lgo_vequal(gw, w, Gc->N, 1e-9 * fmax(1.0, lgo_vnorm(w, Gc->N)));
}

/*
 * One run's undo and witness (design 7.1 XS6; thm:r4x, prop:deposit), for a node at var with children w0, w1 on Gc and
 * the label bo (the oracle's, with its scalar) that the run reduced to Ls with the undo U: on dense vectors
 * |0>w0 + |1> b w1 = U (|0>w0 + |1> Ls w1); and from U = ctl_var(gt) (I (x) A), M2's split of lem:split, the witness
 * s0 = A^-1 fixes w0, f = s0 gt^-1 s0^-1 lies in D_{k-1} (no X-part, no top digit, a power of w_q), and
 * s1 = (f s0 b)^-1 Ls fixes w1, so that Ls = f s0 b s1 with each factor where the theorem puts it.
 */
static void
xs6_witness(xs_run_t *X, const lgo_group_t *Gc, const lgo_group_t *Gn, uint32_t var, const int *col, const int *coln,
            const lgo_cx *w0, const lgo_cx *w1, const lgo_lim_t *bo, LIMDD_LIM Ls, LIMDD_LIM U, const char *what)
{
    char msg[200];
    const uint32_t lv = var + 1, N = Gc->N;
    lgo_lim_t Lo = lgo_lim_identity(), Uo = lgo_lim_identity();
    if (lgo4_from_lim(Gc, lv, col, Ls, &Lo) || lgo4_from_lim(Gn, var, coln, U, &Uo)) {
        snprintf(msg, sizeof(msg), "%s: the label or the undo has no oracle form", what);
        xs_check(X, false, msg);
        return;
    }
    lgo_cx vin[LGO_MAX_DIM], mid[LGO_MAX_DIM], out[LGO_MAX_DIM];
    lgo_node_vec(Gc, w0, w1, bo, vin);
    lgo_node_vec(Gc, w0, w1, &Lo, mid);
    lgo_apply(Gn, &Uo, mid, out);
    snprintf(msg, sizeof(msg), "%s: the undo does not take the node with the least label back to the node", what);
    xs_check(X, lgo_vequal(out, vin, 2 * N, 1e-9 * fmax(1.0, lgo_vnorm(vin, 2 * N))), msg);
    bool flip = true;
    LIMDD_LIM lo = LIMDD_LIM_IDENTITY, hi = LIMDD_LIM_IDENTITY;
    glimdd_lim_split(U, var, &flip, &lo, &hi);
    lgo_lim_t loo = lgo_lim_identity(), hio = lgo_lim_identity();
    if (flip || lgo4_from_lim(Gc, lv, col, lo, &loo) || lgo4_from_lim(Gc, lv, col, hi, &hio)) {
        snprintf(msg, sizeof(msg), "%s: the undo flips the node's qubit, or its split has no oracle form", what);
        xs_check(X, false, msg);
        return;
    }
    const lgo_lim_t s0 = lgo_inv(Gc, &loo), gt = lgo_mul(Gc, &hio, &s0), s0i = lgo_inv(Gc, &s0), gti = lgo_inv(Gc, &gt);
    const lgo_lim_t f1 = lgo_mul(Gc, &s0, &gti), f = lgo_mul(Gc, &f1, &s0i);
    snprintf(msg, sizeof(msg), "%s: the witness's s0 does not fix w0", what);
    xs_check(X, xs6_fixes(Gc, &s0, w0), msg);
    bool dk1 = f.x == 0 && lgo_root_index(f.mu, Gc->q) >= 0;
    for (int j = 0; dk1 && j < Gc->M; j++) dk1 = Gc->arity[j] <= Gc->k || f.d[j] == 0;
    snprintf(msg, sizeof(msg), "%s: the witness's f is not in D_{k-1}", what);
    xs_check(X, dk1, msg);
    const lgo_lim_t a1 = lgo_mul(Gc, &f, &s0), a2 = lgo_mul(Gc, &a1, bo), a2i = lgo_inv(Gc, &a2), s1 = lgo_mul(Gc, &a2i, &Lo);
    snprintf(msg, sizeof(msg), "%s: the witness's s1 = (f s0 b)^-1 L* does not fix w1", what);
    xs_check(X, xs6_fixes(Gc, &s1, w1), msg);
}

/* Whether the library's label L at lv is the oracle's g, by the note's order up to the oracle's tolerance. */
static bool
xs6_is(const lgo_group_t *Gc, uint32_t lv, const int *col, LIMDD_LIM L, const lgo_lim_t *g)
{
    lgo_lim_t Lo = lgo_lim_identity();
    return lgo4_from_lim(Gc, lv, col, L, &Lo) == 0 && lgo_cmp(Gc, &Lo, g) == 0;
}

/* Whether two dense vectors on N entries are equal, entry by entry, to 1e-12. */
static bool
xs6_vsame(const lgo_cx *a, const lgo_cx *b, uint32_t N)
{
    for (uint32_t y = 0; y < N; y++)
        if (lgo_cabs(lgo_csub(a[y], b[y])) > 1e-12) return false;
    return true;
}

/*
 * Data within the _data entries' contract with no row to spare (design 7.1 XS6's scrambled mode, the second kind): of L's
 * Howell rows, in a random order, each one that the others generate over Z_q is left out, so that the rows that a
 * Howell form adds for the multiples of a row (its completions) are gone; the rest are mixed by random steps that add a
 * multiple of one row to another, which keep the module, and shuffled, with no pivots named. Each fibre element is
 * multiplied by a diagonal stabiliser from L(S) on either side, as xs4_scramble does. R4X must then find for itself the
 * translations that a pivot's multiple leaves at the later top sets (lem:r4x-step (iv)).
 */
static void
xs6_scramble_min(xs_run_t *X, glimdd_xdata_t *D)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const uint32_t nc = D->L.ncols, q = glimdd_session.q;
    uint32_t n = D->L.nrows;
    glimdd_mat_t L = glimdd_mat_alloc(n + 1, nc);
    for (uint32_t r = 0; r < n; r++) memcpy(glimdd_mat_row(&L, r), glimdd_mat_row(&D->L, r), (size_t)nc * sizeof(glimdd_dig_t));
    glimdd_dig_t *const acc = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)nc * sizeof(glimdd_dig_t));
    for (uint32_t r = n; r > 1; r--) {
        const uint32_t j = xs_below(X, r);
        memcpy(acc, glimdd_mat_row(&L, r - 1), (size_t)nc * sizeof(glimdd_dig_t));
        memcpy(glimdd_mat_row(&L, r - 1), glimdd_mat_row(&L, j), (size_t)nc * sizeof(glimdd_dig_t));
        memcpy(glimdd_mat_row(&L, j), acc, (size_t)nc * sizeof(glimdd_dig_t));
    }
    /* Leave out each row the others generate, one at a time. */
    for (uint32_t i = 0; i < n;) {
        glimdd_mat_t H = glimdd_mat_alloc(n + nc, nc);
        for (uint32_t r = 0; r < n; r++)
            if (r != i) memcpy(glimdd_mat_row(&H, H.nrows++), glimdd_mat_row(&L, r), (size_t)nc * sizeof(glimdd_dig_t));
        glimdd_howell(Z, &H);
        if (!glimdd_hmember(Z, &H, glimdd_mat_row(&L, i))) {
            i++;
            continue;
        }
        for (uint32_t r = i + 1; r < n; r++) memcpy(glimdd_mat_row(&L, r - 1), glimdd_mat_row(&L, r), (size_t)nc * sizeof(glimdd_dig_t));
        n--;
    }
    /* Mix: row i += c row k, a few times. */
    for (uint32_t step = 0; n >= 2 && step < 2 * n; step++) {
        const uint32_t i = xs_below(X, n), k = (i + 1 + xs_below(X, n - 1)) % n, c = xs_below(X, q);
        glimdd_dig_t *const ri = glimdd_mat_row(&L, i);
        const glimdd_dig_t *const rk = glimdd_mat_row(&L, k);
        for (uint32_t j = 0; j < nc; j++) ri[j] = (glimdd_dig_t)zn_add(Z, ri[j], zn_mul(Z, c, rk[j]));
    }
    L.nrows = n;
    glimdd_xel_t le = xel_alloc(D->level);
    for (uint32_t t = 0; t < D->t; t++) {
        memset(acc, 0, (size_t)nc * sizeof(glimdd_dig_t));
        for (uint32_t i = 0; i < D->L.nrows; i++) {
            const uint32_t c = xs_below(X, q);
            const glimdd_dig_t *const g = glimdd_mat_row(&D->L, i);
            for (uint32_t j = 0; j < nc; j++) acc[j] = (glimdd_dig_t)zn_add(Z, acc[j], zn_mul(Z, c, g[j]));
        }
        xel_row_elem(Z, acc, &le);
        if (xs_below(X, 2)) xel_mul(Z, &D->th[t], &le, &D->th[t]);
        else xel_mul(Z, &D->th[t], &D->th[t], &le);
    }
    D->L = L;
}

/*
 * The scrambled mode (design 7.1 XS6): the stores of h0 and h1 at lv loaded, scrambled within the _data entries'
 * contract (xs4_scramble, rows to spare, or xs6_scramble_min, none; with same, one scrambled copy for both), through
 * glimdd_min_coset_x_data: the label of the untwisted run L and, where same, of the twisted run Lw, the same Z_C, each
 * run's own undo and witness right, and the data as they were given.
 */
static void
xs6_scrambled(xs_run_t *X, const lgo_group_t *Gc, const lgo_group_t *Gn, uint32_t var, const int *col, const int *coln,
              const lgo_cx *w0, const lgo_cx *w1, const lgo_lim_t *bo, LIMDD_LIM b, uint64_t h0, uint64_t h1, bool same,
              LIMDD_LIM L, LIMDD_LIM Lw, bool zc, bool minimal)
{
    const uint32_t lv = var + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xdata_t D0 = glimdd_xdata_load(h0, lv), D1 = glimdd_xdata_load(h1, lv);
    if (minimal) {
        xs6_scramble_min(X, &D0);
        if (!same) xs6_scramble_min(X, &D1);
    } else {
        xs4_scramble(X, &D0);
        if (!same) xs4_scramble(X, &D1);
    }
    const glimdd_xdata_t *const S1 = same ? &D0 : &D1;
    const glimdd_xdata_t *const in[2] = { &D0, S1 };
    glimdd_dig_t *rows[2] = { NULL, NULL };
    glimdd_xel_t *th[2] = { NULL, NULL };
    uint32_t nrows[2] = { 0, 0 };
    for (uint32_t s = 0; s < 2; s++) {
        const glimdd_xdata_t *const D = in[s];
        nrows[s] = D->L.nrows;
        rows[s] = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)(D->L.nrows + 1) * D->L.ncols * sizeof(glimdd_dig_t));
        for (uint32_t r = 0; r < D->L.nrows; r++)
            memcpy(rows[s] + (size_t)r * D->L.ncols, glimdd_mat_row(&D->L, r), (size_t)D->L.ncols * sizeof(glimdd_dig_t));
        th[s] = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)(D->t + 1) * sizeof(glimdd_xel_t));
        for (uint32_t i = 0; i < D->t; i++) {
            th[s][i] = xel_alloc(D->level);
            xel_copy(&th[s][i], &D->th[i]);
        }
    }
    LIMDD_LIM Us = LIMDD_LIM_IDENTITY;
    bool zs = !zc;
    const LIMDD_LIM Ls = glimdd_min_coset_x_data(var, b, &D0, S1, &Us, &zs);
    xs_check(X, Ls == L, "scrambled data give another least label than the stores");
    xs_check(X, zs == zc, "scrambled data give another Z_C than the stores");
    xs6_witness(X, Gc, Gn, var, col, coln, w0, w1, bo, Ls, Us, "scrambled data, the untwisted run");
    if (same) {
        LIMDD_LIM Uws = LIMDD_LIM_IDENTITY;
        const LIMDD_LIM bi = glimdd_lim_inverse(b);
        const LIMDD_LIM Lws = glimdd_min_coset_x_data(var, bi, &D0, &D0, &Uws, NULL);
        xs_check(X, Lws == Lw, "scrambled data give another twisted candidate than the stores");
        const lgo_lim_t bio = lgo_inv(Gc, bo);
        xs6_witness(X, Gc, Gn, var, col, coln, w0, w0, &bio, Lws, Uws, "scrambled data, the twisted run");
    }
    bool kept = D0.L.nrows == nrows[0] && S1->L.nrows == nrows[1];
    for (uint32_t s = 0; kept && s < 2; s++) {
        const glimdd_xdata_t *const D = in[s];
        for (uint32_t r = 0; kept && r < D->L.nrows; r++)
            kept = memcmp(rows[s] + (size_t)r * D->L.ncols, glimdd_mat_row(&D->L, r), (size_t)D->L.ncols * sizeof(glimdd_dig_t)) == 0;
        for (uint32_t i = 0; kept && i < D->t; i++) kept = xel_eq(&th[s][i], &D->th[i]);
    }
    xs_check(X, kept, "glimdd_min_coset_x_data changed the data it was given");
    glimdd_scratch_close(f);
}

/*
 * One node of a stream at var = n - m - 1 (design 7.1 XS6): its children's groups by enumeration and their stores, the
 * label with a scalar drawn (1 on the kind of skippable labels), and R4X through the entry NODE on the handles, with
 * the twisted run on b^-1 against (s0, s0) where w0 = w1. Checked: each run's undo and witness; the body on the
 * stores loaded here, its label and undo those of NODE, its Z_C; the label against the class by pairs (always), the
 * formula class and the TRUE class where affordable, the untwisted run against the untwisted class and, where w0 = w1,
 * the better of the two against the whole class; Z_C against the scalar group of the untwisted class; the twisted
 * flag; skippable (the node's group, lem:skippable) iff the untwisted label is I; cor:r4x-xone's criterion against
 * the two classes' minima and against the node's own group; every third node on scrambled data.
 */
static int
xs6_node(xs6_ctx_t *ctx, const lgs_session_t *S, const lgo_group_t *Gc, const lgo_group_t *Gn, const int *col, const int *coln,
         uint32_t it)
{
    xs_run_t *X = ctx->Xa;
    xs6_count_t *K = ctx->K;
    const uint32_t m = (uint32_t)Gc->m, var = S->n - m - 1, lv = var + 1, N = Gc->N, q = (uint32_t)Gc->q;
    lgo4_node_t *nd = (lgo4_node_t *)calloc(1, sizeof(lgo4_node_t));
    test_assert(nd != NULL);
    if (lgo4_r4x_node_make(Gc, it, &ctx->rng, nd)) {
        xs_check(X, false, "lgo4_r4x_node_make failed");
        free(nd);
        return 0;
    }
    K->nodes++;
    K->kinds[nd->kind]++;
    K->unfold += nd->kind == LGO4_UNFOLD;
    const bool same = xs6_vsame(nd->w0, nd->w1, N);
    const bool exact = sylvan_get_edge_weight_type() == WGT_QISQ2;
    const uint32_t sc = nd->kind == LGO4_SKIP ? 0 : xs_below(X, exact ? XS6_SCALARS - 1 : XS6_SCALARS);
    lgo_cx z = lgo_c(1.0, 0.0);
    const EVBDD_WGT lam = xs6_scalar(sc, &z);
    lgo_lim_t bo = nd->L1;
    bo.mu = z;
    lgo_set_t S0, S1;
    lgo_set_init(&S0, Gc);
    lgo_set_init(&S1, Gc);
    lgo_stab(Gc, nd->w0, &S0);
    lgo_stab(Gc, nd->w1, &S1);
    uint64_t h0 = 0, h1 = 0;
    LIMDD_LIM b = LIMDD_LIM_IDENTITY;
    if (lgo4_store_set(Gc, lv, &S0, &h0) || lgo4_store_set(Gc, lv, &S1, &h1) || xs6_label(Gc, lv, col, &nd->L1, lam, &b)) {
        xs_check(X, false, "the enumeration, a store or the label failed");
        lgo_set_free(&S0);
        lgo_set_free(&S1);
        free(nd);
        return 0;
    }
    xs_check(X, !same || h0 == h1, "equal children have two stores");

    /* The runs, as MakeEdge makes them (design 1.1's ME5 and ME6.5). */
    LIMDD_LIM U = LIMDD_LIM_IDENTITY, Uw = LIMDD_LIM_IDENTITY, Lw = LIMDD_LIM_IDENTITY;
    const LIMDD_LIM L = glimdd_min_coset_x(var, b, h0, h1, LIMDD_COSET_NODE, &U);
    const LIMDD_LIM bi = glimdd_lim_inverse(b);
    const lgo_lim_t bio = lgo_inv(Gc, &bo);
    bool tw = false;
    if (same) {
        Lw = glimdd_min_coset_x(var, bi, h0, h0, LIMDD_COSET_NODE, &Uw);
        tw = glimdd_lim_cmp(Lw, L) < 0;
        K->same++;
        K->twist += tw;
    }
    const LIMDD_LIM Lfull = tw ? Lw : L;
    K->label1 += L == LIMDD_LIM_IDENTITY;
    xs6_witness(X, Gc, Gn, var, col, coln, nd->w0, nd->w1, &bo, L, U, "the untwisted run");
    if (same) xs6_witness(X, Gc, Gn, var, col, coln, nd->w0, nd->w0, &bio, Lw, Uw, "the twisted run");
    K->witness += same ? 2 : 1;

    /* The body on the stores loaded in a frame of the test's: the same label and undo, and Z_C (MX6). */
    bool zc = false;
    {
        const glimdd_frame_t f = glimdd_scratch_open();
        const glimdd_xdata_t C0 = glimdd_xdata_load(h0, lv), C1 = glimdd_xdata_load(h1, lv);
        LIMDD_LIM Uc = LIMDD_LIM_IDENTITY;
        const LIMDD_LIM Lc = glimdd_min_coset_x_data(var, b, &C0, &C1, &Uc, &zc);
        xs_check(X, Lc == L && Uc == U, "the body on the loaded stores gives another label or undo than NODE");
        glimdd_scratch_close(f);
    }
    K->zc2q += zc;

    /* The class by pairs (lgo4_class_pairs): the untwisted label, Z_C, and where same the whole class. */
    lgo_lim_t pm = lgo_lim_identity(), pmf = lgo_lim_identity(), pmi = lgo_lim_identity();
    int pnz = 0, pnzf = 0, pnzi = 0;
    uint64_t np = 0, npf = 0, npi = 0;
    if (lgo4_class_pairs(Gc, &S0, &S1, &bo, false, &pm, &pnz, &np)) {
        xs_check(X, false, "lgo4_class_pairs failed on the untwisted class");
    } else {
        K->pairs_cls++;
        K->pairs += np;
        xs_check(X, xs6_is(Gc, lv, col, L, &pm), "the untwisted run's label is not the least of the untwisted class by pairs");
        xs_check(X, zc == (pnz == 2 * (int)q), "Z_C is not that of the untwisted class by pairs");
        if (same) {
            if (lgo4_class_pairs(Gc, &S0, &S0, &bo, true, &pmf, &pnzf, &npf)
                || lgo4_class_pairs(Gc, &S0, &S0, &bio, false, &pmi, &pnzi, &npi)) {
                xs_check(X, false, "lgo4_class_pairs failed on the whole class or the twisted coset");
            } else {
                K->pairs += npf + npi;
                xs_check(X, xs6_is(Gc, lv, col, Lfull, &pmf), "the better candidate is not the least of the whole class by pairs");
                xs_check(X, tw == (lgo_cmp(Gc, &pmf, &pm) < 0), "the twisted flag is not that of the class by pairs");
                xs_check(X, xs6_is(Gc, lv, col, Lw, &pmi), "the twisted run's label is not the least of D_{k-1} S0 b^-1 S0 by pairs");
                /* cor:r4x-xone: the two runs return one label iff the two classes have one least element. */
                const bool eq = glimdd_lim_cmp(Lw, L) == 0;
                xs_check(X, eq == (lgo_cmp(Gc, &pm, &pmi) == 0), "cor:r4x-xone's criterion disagrees with the two classes' minima");
                K->xone++;
                K->xone_eq += eq;
            }
        }
    }

    /* The class of prop:class, M1's formula, where affordable. */
    if (lgo_diag_count(Gc, Gc->k) * (uint64_t)S0.n * (uint64_t)S1.n <= XS4_CLASS_MAX) {
        lgo_set_t C;
        lgo_set_init(&C, Gc);
        lgo_class_formula(Gc, &S0, &S1, &bo, false, &C);
        const lgo_lim_t mu = lgo_set_min(&C);
        xs_check(X, xs6_is(Gc, lv, col, L, &mu), "the untwisted run's label is not the least of the formula class");
        lgo_set_free(&C);
        if (same) {
            lgo_set_init(&C, Gc);
            lgo_class_formula(Gc, &S0, &S0, &bo, true, &C);
            const lgo_lim_t mf = lgo_set_min(&C);
            xs_check(X, xs6_is(Gc, lv, col, Lfull, &mf), "the better candidate is not the least of the whole formula class");
            lgo_set_free(&C);
        }
        K->formula_cls++;
    }

    /* The TRUE class over the node's group, where affordable; Z_C, skippable and cor:r4x-xone against that group. */
    if (xs_affordable(Gn) && Gn->size <= XS6_TRUE_MAX) {
        lgo_set_t C;
        lgo_set_init(&C, Gc);
        lgo_class_brute(Gc, nd->w0, nd->w1, &bo, true, &C);
        const lgo_lim_t mu = lgo_set_min(&C);
        xs_check(X, xs6_is(Gc, lv, col, L, &mu), "the untwisted run's label is not the least of the untwisted TRUE class");
        const int nz = lgo_set_scalar_group(&C, &mu, NULL);
        xs_check(X, zc == (nz == 2 * (int)q) && (nz == (int)q || nz == 2 * (int)q), "Z_C is not that of the untwisted TRUE class");
        lgo_set_free(&C);
        if (same) {
            lgo_set_init(&C, Gc);
            lgo_class_brute(Gc, nd->w0, nd->w1, &bo, false, &C);
            const lgo_lim_t mf = lgo_set_min(&C);
            xs_check(X, xs6_is(Gc, lv, col, Lfull, &mf), "the better candidate is not the least of the TRUE class");
            xs_check(X, tw == (lgo_cmp(Gc, &mf, &mu) < 0), "the twisted flag is not that of the TRUE class");
            lgo_set_free(&C);
            lgo_cx v[LGO_MAX_DIM];
            lgo_node_vec(Gc, nd->w0, nd->w1, &bo, v);
            const bool skippable = lgo_skippable(Gn, v);
            xs_check(X, skippable == (L == LIMDD_LIM_IDENTITY), "skippable is not the same as an untwisted label I");
            K->skip_brute += skippable;
            lgo_set_t Sv;
            lgo_set_init(&Sv, Gn);
            lgo_stab(Gn, v, &Sv);
            bool x1 = false;
            for (size_t i = 0; i < Sv.n && !x1; i++) x1 = (Sv.el[i].x & lgo_qubit_bit(Gn->m, 0)) != 0;
            lgo_set_free(&Sv);
            xs_check(X, x1 == (glimdd_lim_cmp(Lw, L) == 0), "cor:r4x-xone: one label for both runs is not an element with x_var = 1");
            K->xone_stab++;
        }
        K->true_cls++;
    }
    K->skip += same && L == LIMDD_LIM_IDENTITY;

    if (it % 3 == 0) {
        xs6_scrambled(X, Gc, Gn, var, col, coln, nd->w0, nd->w1, &bo, b, h0, h1, same, L, Lw, zc, false);
        xs6_scrambled(X, Gc, Gn, var, col, coln, nd->w0, nd->w1, &bo, b, h0, h1, same, L, Lw, zc, true);
        K->scrambled++;
    }
    lgo_set_free(&S0);
    lgo_set_free(&S1);
    free(nd);
    return 0;
}

static int
xs6_session(const lgs_session_t *S)
{
    xs6_ctx_t *ctx = (xs6_ctx_t *)S->ctx;
    const xs4_cfg_t *cf = &ctx->cfg;
    test_assert(glimdd_session.x && S->n == cf->n && cf->m >= 1 && cf->m + 1 <= cf->n);
    const uint32_t lv = cf->n - cf->m;
    lgo_group_t Gc, Gn;
    lgo_group_init(&Gc, (int)cf->m, (int)cf->k, (int)cf->q, true);
    lgo_group_init(&Gn, (int)cf->m + 1, (int)cf->k, (int)cf->q, true);
    int col[LGO_MAX_SETS], coln[LGO_MAX_SETS];
    if (lgo4_cols(&Gc, lv, col) || lgo4_cols(&Gn, lv - 1, coln)) return 1;
    const size_t depth = glimdd_scratch_depth();
    uint64_t br0[XS6_NBR], br1[XS6_NBR];
    xs6_own(br0);
    const uint32_t nodes = Gc.size > XS4_LARGE ? XS6_NODES_LARGE : XS6_NODES;
    for (uint32_t it = 0; it < nodes; it++) {
        snprintf(ctx->Xa->where, sizeof(ctx->Xa->where), "children (%u,%u,%u,X) at level %u of %u qubits, node %u (%s)", cf->m,
                 cf->k, cf->q, lv, cf->n, it, lgo4_kind_name_r4x[it % LGO4_NKINDS_R4X]);
        if (xs6_node(ctx, S, &Gc, &Gn, col, coln, it)) return 1;
    }
    xs6_own(br1);
    for (uint32_t i = 0; i < XS6_NBR; i++) ctx->K->br[i] += br1[i] - br0[i];
    test_assert(glimdd_scratch_depth() == depth);
    return 0;
}

/* --- XS6 (b): the fixtures' lgm4_r4x records --- */

/*
 * A record's label at lv: the fixtures' weight wi (or its inverse, with inv) times w_2q to the power p, on the group
 * part with the X-part x and the digits d in the fixtures' order. Exact on qisq2.
 */
static LIMDD_LIM
xs6_fix_label(uint32_t n, uint32_t k, uint32_t lv, uint32_t x, const uint8_t *d, uint16_t wi, bool inv, uint32_t p)
{
    EVBDD_WGT w = xs_fix_weight(wi);
    if (inv) w = wgt_div(EVBDD_ONE, w);
    return glimdd_lim_with_weight(xs4_fix_label(n, k, lv, x, d), wgt_mul(w, glimdd_omega2q(p)));
}

/*
 * Whether the library's label L is the record's E: by handle on exact weights; on floats the group parts by handle
 * and the scalars within 1e-9, as the fixtures' header says.
 */
static bool
xs6_fix_same(LIMDD_LIM L, LIMDD_LIM E)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) return L == E;
    if (glimdd_lim_with_weight(L, EVBDD_ONE) != glimdd_lim_with_weight(E, EVBDD_ONE)) return false;
    const complex_t a = weight_as_complex(glimdd_lim_weight(L)), b = weight_as_complex(glimdd_lim_weight(E));
    return hypot((double)a.r - (double)b.r, (double)a.i - (double)b.i) <= 1e-9 * fmax(1.0, hypot((double)b.r, (double)b.i));
}

static int
xs6_fix_session(const lgs_session_t *S)
{
    xs6_ctx_t *ctx = (xs6_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xb;
    xs6_count_t *K = ctx->K;
    const lgm4_cell_t *c = &lgm4_cell[ctx->cell];
    test_assert(glimdd_session.x && c->nnode <= XS_FIX_MAX_NODES);
    xs_fix_list_t *C = (xs_fix_list_t *)calloc(1, sizeof(xs_fix_list_t));
    test_assert(C != NULL);
    C->part = "xs6 (b)";
    C->n = c->n;
    C->k = c->k;
    C->q = c->q;
    C->nnode = c->nnode;
    C->rec = &lgm4_node[c->node];
    xs_fix_build_checked(X, C);
    const size_t depth = glimdd_scratch_depth();
    for (uint32_t j = 0; j < c->nr4x; j++) {
        const lgm4_r4x_t *R = &lgm4_r4x[c->r4x + j];
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) lgm4_r4x record %u (var %u, t0 %d, t1 %d)", c->n, c->k, c->q, j,
                 (unsigned)R->var, (int)R->t0, (int)R->t1);
        if (R->var >= c->n) {
            fprintf(stderr, "xs6 (b): cell (%u,%u,%u,X), lgm4_r4x record %u: var %u\n", c->n, c->k, c->q, j, (unsigned)R->var);
            xs_check(X, false, "the record's var is no level of the cell");
            continue;
        }
        const uint32_t var = R->var, lv = var + 1, m = c->n - lv;
        uint64_t h0 = 0, h1 = 0;
        lgo_cx v0[LGO_MAX_DIM], v1[LGO_MAX_DIM];
        memset(v0, 0, sizeof(v0));
        memset(v1, 0, sizeof(v1));
        bool has0 = false, has1 = false;
        if (xs4_fix_child(C, "lgm4_r4x", j, R->t0, "t0", lv, &h0, v0, &has0, &K->fix_lifted)
            || xs4_fix_child(C, "lgm4_r4x", j, R->t1, "t1", lv, &h1, v1, &has1, &K->fix_lifted)) {
            xs_check(X, false, "a child of the record could not be read");
            continue;
        }
        const LIMDD_LIM b = xs6_fix_label(c->n, c->k, lv, R->x, &lgm4_u8[R->d], R->w, false, 0);
        LIMDD_LIM U = LIMDD_LIM_IDENTITY;
        const LIMDD_LIM L = glimdd_min_coset_x(var, b, h0, h1, LIMDD_COSET_NODE, &U);
        const LIMDD_LIM E = xs6_fix_label(c->n, c->k, lv, R->star_x, &lgm4_u8[R->star], R->w, false, R->p);
        xs_check(X, xs6_fix_same(L, E), "the least label is not the record's");
        bool zc = false;
        {
            const glimdd_frame_t f = glimdd_scratch_open();
            const glimdd_xdata_t C0 = glimdd_xdata_load(h0, lv), C1 = glimdd_xdata_load(h1, lv);
            LIMDD_LIM Uc = LIMDD_LIM_IDENTITY;
            const LIMDD_LIM Lc = glimdd_min_coset_x_data(var, b, &C0, &C1, &Uc, &zc);
            xs_check(X, Lc == L && Uc == U, "the body on the loaded stores gives another label or undo than NODE");
            glimdd_scratch_close(f);
        }
        xs_check(X, R->zc == (zc ? 2 * c->q : c->q), "Z_C is not the record's");
        const bool skip = R->t0 == R->t1 && L == LIMDD_LIM_IDENTITY;
        xs_check(X, (R->skip != 0) == skip, "the skip (one target and the label I) is not the record's");
        xs_check(X, (R->same != 0) == (R->t0 == R->t1 && !skip), "the record's same is not one target without a skip");
        LIMDD_LIM Lw = LIMDD_LIM_IDENTITY, Uw = LIMDD_LIM_IDENTITY;
        if (R->same) {
            Lw = glimdd_min_coset_x(var, glimdd_lim_inverse(b), h0, h0, LIMDD_COSET_NODE, &Uw);
            const LIMDD_LIM Ew = xs6_fix_label(c->n, c->k, lv, R->tw_x, &lgm4_u8[R->tw], R->w, true, R->tw_p);
            xs_check(X, xs6_fix_same(Lw, Ew), "the twisted candidate is not the record's");
            xs_check(X, (R->twist != 0) == (glimdd_lim_cmp(Lw, L) < 0), "the twisted flag is not the record's");
            K->fix_same++;
            K->fix_twist += R->twist != 0;
        }
        K->fix_records++;
        K->fix_skip += skip;
        K->fix_zc2q += zc;
        /* The class by pairs, and the undo and witness, where the list holds both children's states and their group is affordable. */
        if (!has0 || !has1) continue;
        lgo_group_t Gc, Gn;
        lgo_group_init(&Gc, (int)m, (int)c->k, (int)c->q, true);
        if (!xs_affordable(&Gc) || m + 1 > LGO_MAX_QUBITS) continue;
        lgo_group_init(&Gn, (int)m + 1, (int)c->k, (int)c->q, true);
        int col[LGO_MAX_SETS], coln[LGO_MAX_SETS];
        if (lgo4_cols(&Gc, lv, col) || lgo4_cols(&Gn, var, coln)) {
            xs_check(X, false, "the oracle's groups of the record have no columns");
            continue;
        }
        lgo_lim_t bo = lgo_lim_identity();
        if (lgo4_from_lim(&Gc, lv, col, b, &bo)) {
            xs_check(X, false, "the record's label has no oracle form");
            continue;
        }
        lgo_set_t S0, S1;
        lgo_set_init(&S0, &Gc);
        lgo_set_init(&S1, &Gc);
        lgo_stab(&Gc, v0, &S0);
        lgo_stab(&Gc, v1, &S1);
        lgo_lim_t pm = lgo_lim_identity();
        int pnz = 0;
        uint64_t np = 0;
        if (lgo4_class_pairs(&Gc, &S0, &S1, &bo, false, &pm, &pnz, &np)) {
            xs_check(X, false, "lgo4_class_pairs failed on the record");
        } else {
            xs_check(X, xs6_is(&Gc, lv, col, L, &pm), "the record's least label is not the least of the class by pairs");
            xs_check(X, pnz == (int)R->zc, "the record's Z_C is not that of the class by pairs");
        }
        xs6_witness(X, &Gc, &Gn, var, col, coln, v0, v1, &bo, L, U, "the record's untwisted run");
        if (R->same) {
            const lgo_lim_t bio = lgo_inv(&Gc, &bo);
            xs6_witness(X, &Gc, &Gn, var, col, coln, v0, v0, &bio, Lw, Uw, "the record's twisted run");
        }
        lgo_set_free(&S0);
        lgo_set_free(&S1);
        K->fix_brute++;
    }
    test_assert(glimdd_scratch_depth() == depth);
    free(C);
    return 0;
}

/* --- XS6 (c): literal rows --- */

/*
 * Literal rows, R4X called on stores from the enumeration of the states given, labels made here, no node made, so no
 * R2 decision is read (design 7.11 rule 4); each also against the untwisted TRUE class and with its undo and witness.
 *   0  MX4 (b)'s B+ (design 1.9), (1,4,X): w0 = (1, -w_8, -1, w_8), w1 = (1, w_8, w_8, i) on qubits a = 1 (upper) and
 *      b = 2, L1 = -R[ab]^3 R[a]^2 R[b]^1 X_b: the untwisted class has 1024 members, L* = R[ab]^1 with scalar 1,
 *      Z_C = <w_8>, reached through the odd lift.
 *   1  issue 1, exa:prop14-fails (b), (0,2,X): both children |0> + i|1>, the labels c Z_1 and -i c X_1 with
 *      c = 3/2 + i/2: one least label for both, untwisted and with the twisted run.
 *   2  issue 1, exa:prop14-fails (c), (0,1,X): children |+> and |->, the labels c I and -c I: one least label, c I, as
 *      -X fixes |-> and Z_C = <w_2>.
 *   3  issue 2, exa:omega2q (a), at k = 1 and q = 2 with X: the low child |+> on qubit 1 times |0> on qubit 2, the high
 *      child |0> + i|1> on qubit 1 times |1> on qubit 2, the labels I and i I: one least label, Z_C = <w_4>; and with
 *      the high child's qubit 2 in |0>, the labels X_2 and i X_2 both give X_2.
 *   4-6  issue 2, exa:omega2q (c), (0,q,X) for q = 2 (exact), 4 and 8 (floats: w_16, w_32 lie outside Q(zeta_8)): the
 *      child |0> + 2|1> on both sides, L1 = w_4q X_1: the untwisted run keeps w_4q X_1, the twisted run gives
 *      w_4q^3 X_1, which loses; the child's store is the trivial group.
 */
static int
xs6_literal_session(const lgs_session_t *S)
{
    xs6_ctx_t *ctx = (xs6_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xc;
    const uint32_t row = ctx->literal, m = S->n - 1, q = S->q;
    test_assert(glimdd_session.x);
    lgo_group_t Gc, Gn;
    lgo_group_init(&Gc, (int)m, (int)S->k, (int)q, true);
    lgo_group_init(&Gn, (int)m + 1, (int)S->k, (int)q, true);
    int col[LGO_MAX_SETS], coln[LGO_MAX_SETS];
    if (lgo4_cols(&Gc, 1, col) || lgo4_cols(&Gn, 0, coln)) return 1;
    const lgo_cx w8 = lgo_omega(8, 1), one = lgo_c(1.0, 0.0), i1 = lgo_c(0.0, 1.0);
    lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM], w2[LGO_MAX_DIM];
    memset(w0, 0, sizeof(w0));
    memset(w1, 0, sizeof(w1));
    memset(w2, 0, sizeof(w2));
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    /* Up to two labels (oracle group part, scalar) of one row, run on the same children. */
    lgo_lim_t g[2] = { lgo_lim_identity(), lgo_lim_identity() };
    EVBDD_WGT lw[2] = { EVBDD_ONE, EVBDD_ONE };
    lgo_cx lz[2] = { one, one };
    uint32_t nlab = 1;
    if (row == 0) {
        const lgo_cx a[4] = { one, lgo_cscale(w8, -1.0), lgo_c(-1.0, 0.0), w8 }, c[4] = { one, w8, w8, i1 };
        memcpy(w0, a, sizeof(a));
        memcpy(w1, c, sizeof(c));
        const int ab[2] = { 0, 1 }, qa[1] = { 0 }, qb[1] = { 1 };
        d[lgo_set_index(&Gc, ab, 2)] = 3;
        d[lgo_set_index(&Gc, qa, 1)] = 2;
        d[lgo_set_index(&Gc, qb, 1)] = 1;
        g[0] = lgo_lim_make(&Gc, lgo_qubit_bit(2, 1), d, one);
        lw[0] = xs_wgt(-1, 0);
        lz[0] = lgo_c(-1.0, 0.0);
    } else if (row == 1) {
        w0[0] = w1[0] = one;
        w0[1] = w1[1] = i1;
        d[0] = 1;
        g[0] = lgo_lim_make(&Gc, 0, d, one);
        g[1] = lgo_lim_make(&Gc, 1, NULL, one);
        lw[0] = qisq2_lookup(3, 2, 0, 1, 1, 2, 0, 1);
        lz[0] = lgo_c(1.5, 0.5);
        lw[1] = qisq2_lookup(1, 2, 0, 1, -3, 2, 0, 1);
        lz[1] = lgo_c(0.5, -1.5);
        nlab = 2;
    } else if (row == 2) {
        w0[0] = w0[1] = w1[0] = one;
        w1[1] = lgo_c(-1.0, 0.0);
        g[0] = g[1] = lgo_lim_identity();
        lw[0] = qisq2_lookup(3, 2, 0, 1, 1, 2, 0, 1);
        lz[0] = lgo_c(1.5, 0.5);
        lw[1] = qisq2_lookup(-3, 2, 0, 1, -1, 2, 0, 1);
        lz[1] = lgo_c(-1.5, -0.5);
        nlab = 2;
    } else if (row == 3) {
        w0[0] = w0[2] = one;
        w1[1] = one;
        w1[3] = i1;
        w2[0] = one;
        w2[2] = i1;
        g[0] = g[1] = lgo_lim_identity();
        lw[1] = xs_wgt(0, 1);
        lz[1] = i1;
        nlab = 2;
    } else {
        w0[0] = w1[0] = one;
        w0[1] = w1[1] = lgo_c(2.0, 0.0);
        g[0] = lgo_lim_make(&Gc, 1, NULL, one);
        lz[0] = lgo_omega(4 * (long)q, 1);
        lw[0] = q == 2 ? qisq2_lookup(0, 1, 1, 2, 0, 1, 1, 2) : complex_lookup(lz[0].re, lz[0].im);
    }
    const bool same = xs6_vsame(w0, w1, Gc.N);
    uint64_t h0 = 0, h1 = 0, h2 = 0;
    if (lgo4_store(&Gc, 1, w0, &h0) || lgo4_store(&Gc, 1, w1, &h1) || (row == 3 && lgo4_store(&Gc, 1, w2, &h2))) {
        xs_check(X, false, "the stores of the row could not be made");
        return 0;
    }
    LIMDD_LIM Ls[2] = { LIMDD_LIM_IDENTITY, LIMDD_LIM_IDENTITY }, Lf[2] = { LIMDD_LIM_IDENTITY, LIMDD_LIM_IDENTITY };
    bool zc[2] = { false, false };
    for (uint32_t i = 0; i < nlab; i++) {
        LIMDD_LIM b = LIMDD_LIM_IDENTITY, U = LIMDD_LIM_IDENTITY;
        if (xs6_label(&Gc, 1, col, &g[i], lw[i], &b)) {
            xs_check(X, false, "the label of the row could not be made");
            return 0;
        }
        lgo_lim_t bo = g[i];
        bo.mu = lz[i];
        Ls[i] = Lf[i] = glimdd_min_coset_x(0, b, h0, h1, LIMDD_COSET_NODE, &U);
        xs6_witness(X, &Gc, &Gn, 0, col, coln, w0, w1, &bo, Ls[i], U, "the row's untwisted run");
        {
            const glimdd_frame_t f = glimdd_scratch_open();
            const glimdd_xdata_t C0 = glimdd_xdata_load(h0, 1), C1 = glimdd_xdata_load(h1, 1);
            LIMDD_LIM Uc = LIMDD_LIM_IDENTITY;
            xs_check(X, glimdd_min_coset_x_data(0, b, &C0, &C1, &Uc, &zc[i]) == Ls[i] && Uc == U,
                     "the body on the loaded stores gives another label or undo than NODE");
            glimdd_scratch_close(f);
        }
        lgo_set_t C;
        lgo_set_init(&C, &Gc);
        lgo_class_brute(&Gc, w0, w1, &bo, true, &C);
        const lgo_lim_t mu = lgo_set_min(&C);
        xs_check(X, xs6_is(&Gc, 1, col, Ls[i], &mu), "the untwisted label is not the least of the untwisted TRUE class");
        xs_check(X, zc[i] == (lgo_set_scalar_group(&C, &mu, NULL) == 2 * (int)q), "Z_C is not that of the untwisted TRUE class");
        if (row == 0) xs_check(X, C.n == 1024, "the untwisted class of the B+ row has not 1024 members");
        lgo_set_free(&C);
        if (same) {
            LIMDD_LIM Uw = LIMDD_LIM_IDENTITY;
            const LIMDD_LIM Lw = glimdd_min_coset_x(0, glimdd_lim_inverse(b), h0, h0, LIMDD_COSET_NODE, &Uw);
            const lgo_lim_t bio = lgo_inv(&Gc, &bo);
            xs6_witness(X, &Gc, &Gn, 0, col, coln, w0, w0, &bio, Lw, Uw, "the row's twisted run");
            if (glimdd_lim_cmp(Lw, Ls[i]) < 0) Lf[i] = Lw;
            lgo_set_init(&C, &Gc);
            lgo_class_brute(&Gc, w0, w1, &bo, false, &C);
            const lgo_lim_t mf = lgo_set_min(&C);
            xs_check(X, xs6_is(&Gc, 1, col, Lf[i], &mf), "the better candidate is not the least of the TRUE class");
            lgo_set_free(&C);
            if (row >= 4) {
                lgo_lim_t e3 = g[0];
                e3.mu = lgo_omega(4 * (long)q, 3);
                xs_check(X, xs6_is(&Gc, 1, col, Lw, &e3), "exa:omega2q (c): the twisted candidate is not w_4q^3 X_1");
                xs_check(X, glimdd_lim_cmp(Lw, Ls[i]) > 0, "exa:omega2q (c): the twisted candidate does not lose");
            }
        }
    }
    if (row == 0) {
        LIMDD_LIM want = LIMDD_LIM_IDENTITY;
        memset(d, 0, sizeof(d));
        const int ab[2] = { 0, 1 };
        d[lgo_set_index(&Gc, ab, 2)] = 1;
        const lgo_lim_t e = lgo_lim_make(&Gc, 0, d, one);
        test_assert(xs6_label(&Gc, 1, col, &e, EVBDD_ONE, &want) == 0);
        xs_check(X, Ls[0] == want, "B+: L* is not R[ab]^1 with scalar 1");
        xs_check(X, zc[0], "B+: Z_C is not <w_8>");
    } else if (row == 1) {
        xs_check(X, Ls[0] == Ls[1] && Lf[0] == Lf[1], "exa:prop14-fails (b): c Z_1 and -i c X_1 give two labels");
    } else if (row == 2) {
        xs_check(X, Ls[0] == Ls[1] && Ls[0] == glimdd_lim_scalar(lw[0]), "exa:prop14-fails (c): c I and -c I do not both give c I");
        xs_check(X, zc[0] && zc[1], "exa:prop14-fails (c): Z_C is not <w_2>");
    } else if (row == 3) {
        xs_check(X, Ls[0] == Ls[1] && zc[0] && zc[1], "exa:omega2q (a): I and i I give two labels, or Z_C is not <w_4>");
        /* The same class read with the child (|0> + i|1>)|0> and the labels X_2 and i X_2: both give X_2. */
        const lgo_lim_t x2 = lgo_lim_make(&Gc, lgo_qubit_bit(2, 1), NULL, one);
        LIMDD_LIM b2[2] = { LIMDD_LIM_IDENTITY, LIMDD_LIM_IDENTITY }, L2[2] = { LIMDD_LIM_IDENTITY, LIMDD_LIM_IDENTITY };
        test_assert(xs6_label(&Gc, 1, col, &x2, EVBDD_ONE, &b2[0]) == 0 && xs6_label(&Gc, 1, col, &x2, xs_wgt(0, 1), &b2[1]) == 0);
        for (uint32_t i = 0; i < 2; i++) {
            LIMDD_LIM U = LIMDD_LIM_IDENTITY;
            L2[i] = glimdd_min_coset_x(0, b2[i], h0, h2, LIMDD_COSET_NODE, &U);
            lgo_lim_t bo = x2;
            bo.mu = i == 0 ? one : i1;
            xs6_witness(X, &Gc, &Gn, 0, col, coln, w0, w2, &bo, L2[i], U, "exa:omega2q (a), the labels X_2 and i X_2");
        }
        xs_check(X, L2[0] == b2[0] && L2[1] == b2[0], "exa:omega2q (a): X_2 and i X_2 do not both give X_2");
    } else {
        lgo_lim_t e1 = g[0];
        e1.mu = lz[0];
        xs_check(X, xs6_is(&Gc, 1, col, Ls[0], &e1) && Lf[0] == Ls[0], "exa:omega2q (c): the label is not w_4q X_1");
        xs_check(X, h0 == GLIMDD_STAB_TRIVIAL, "exa:omega2q (c): the child's store is not the trivial group");
    }
    ctx->K->lit++;
    return 0;
}

/*
 * A literal row for lem:r4x-step (iv), found by U4's probe (the session archive's m4/impl/u4/work/probe/): at (1,4,X),
 * children on qubits 1 to 3 whose supports are {000, 010, 011, 100, 101, 111} and {000, 001, 010, 011, 101, 110} (qubit 1 the
 * leftmost), with amplitudes 1 to 6 in that order, so that neither has a bit flip among its stabilisers, and four labels
 * whose digit on the top set {2, 3} is 2 or 3 when that set's turn comes. Their diagonal stabilisers vanish on the
 * supports, and the translations the two groups give the top digits reach 2Z_4 at {2, 3} only through the multiple
 * (q / h) P of the pivot at {1, 3}, once the generating sets lack the rows a Howell form adds for multiples. So, per
 * label: R4X by NODE against the class by pairs, and 6 times on data scrambled with no row to spare (xs6_scramble_min)
 * through glimdd_min_coset_x_data, each the same label as NODE, with its own undo and witness right.
 */
static int
xs6_pivot_session(const lgs_session_t *S)
{
    xs6_ctx_t *ctx = (xs6_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xc;
    test_assert(glimdd_session.x && S->n == 4 && S->k == 1 && S->q == 4);
    lgo_group_t Gc, Gn;
    lgo_group_init(&Gc, 3, 1, 4, true);
    lgo_group_init(&Gn, 4, 1, 4, true);
    int col[LGO_MAX_SETS], coln[LGO_MAX_SETS];
    if (lgo4_cols(&Gc, 1, col) || lgo4_cols(&Gn, 0, coln)) return 1;
    static const uint32_t t0[6] = { 0, 2, 3, 4, 5, 7 }, t1[6] = { 0, 1, 2, 3, 5, 6 };
    lgo_cx w0[LGO_MAX_DIM], w1[LGO_MAX_DIM];
    memset(w0, 0, sizeof(w0));
    memset(w1, 0, sizeof(w1));
    for (uint32_t i = 0; i < 6; i++) {
        w0[t0[i]] = lgo_c((double)(i + 1), 0.0);
        w1[t1[i]] = lgo_c((double)(i + 1), 0.0);
    }
    uint64_t h0 = 0, h1 = 0;
    if (lgo4_store(&Gc, 1, w0, &h0) || lgo4_store(&Gc, 1, w1, &h1)) {
        xs_check(X, false, "the stores of the row could not be made");
        return 0;
    }
    lgo_set_t S0, S1;
    lgo_set_init(&S0, &Gc);
    lgo_set_init(&S1, &Gc);
    lgo_stab(&Gc, w0, &S0);
    lgo_stab(&Gc, w1, &S1);
    bool flips = false;
    for (size_t i = 0; i < S0.n; i++) flips = flips || S0.el[i].x != 0;
    for (size_t i = 0; i < S1.n; i++) flips = flips || S1.el[i].x != 0;
    xs_check(X, !flips, "the pivot's multiple: a child has a bit flip among its stabilisers");
    /* The labels' digits on the top sets {1, 2}, {1, 3}, {2, 3}: the last one 2 or 3 where the first two leave it so. */
    static const uint8_t top[4][3] = { { 0, 0, 2 }, { 0, 0, 3 }, { 1, 1, 2 }, { 0, 1, 3 } };
    const int s12[2] = { 0, 1 }, s13[2] = { 0, 2 }, s23[2] = { 1, 2 };
    for (uint32_t l = 0; l < 4; l++) {
        uint8_t d[LGO_MAX_SETS];
        memset(d, 0, sizeof(d));
        d[lgo_set_index(&Gc, s12, 2)] = top[l][0];
        d[lgo_set_index(&Gc, s13, 2)] = top[l][1];
        d[lgo_set_index(&Gc, s23, 2)] = top[l][2];
        const lgo_lim_t bo = lgo_lim_make(&Gc, 0, d, lgo_c(1.0, 0.0));
        LIMDD_LIM b = LIMDD_LIM_IDENTITY, U = LIMDD_LIM_IDENTITY;
        if (xs6_label(&Gc, 1, col, &bo, EVBDD_ONE, &b)) {
            xs_check(X, false, "the label of the row could not be made");
            continue;
        }
        const LIMDD_LIM L = glimdd_min_coset_x(0, b, h0, h1, LIMDD_COSET_NODE, &U);
        xs6_witness(X, &Gc, &Gn, 0, col, coln, w0, w1, &bo, L, U, "the pivot's multiple, NODE");
        lgo_lim_t pm = lgo_lim_identity();
        int pnz = 0;
        uint64_t np = 0;
        if (lgo4_class_pairs(&Gc, &S0, &S1, &bo, false, &pm, &pnz, &np)) xs_check(X, false, "lgo4_class_pairs failed on the row");
        else xs_check(X, xs6_is(&Gc, 1, col, L, &pm), "the pivot's multiple: NODE's label is not the least of the class by pairs");
        for (uint32_t r = 0; r < 6; r++) {
            const glimdd_frame_t f = glimdd_scratch_open();
            glimdd_xdata_t D0 = glimdd_xdata_load(h0, 1), D1 = glimdd_xdata_load(h1, 1);
            xs6_scramble_min(X, &D0);
            xs6_scramble_min(X, &D1);
            LIMDD_LIM Us = LIMDD_LIM_IDENTITY;
            const LIMDD_LIM Ls = glimdd_min_coset_x_data(0, b, &D0, &D1, &Us, NULL);
            xs_check(X, Ls == L, "the pivot's multiple: data with no row to spare give another label than NODE");
            xs6_witness(X, &Gc, &Gn, 0, col, coln, w0, w1, &bo, Ls, Us, "the pivot's multiple, scrambled data");
            glimdd_scratch_close(f);
        }
    }
    lgo_set_free(&S0);
    lgo_set_free(&S1);
    ctx->K->lit++;
    return 0;
}

/*
 * The r4x record of the root of the first state of the family "ex:..." in the fixtures, matched by its node record's
 * var, children and high label with its scalar; NULL, naming the family, if there is none.
 */
static const lgm4_r4x_t *
xs6_fix_root_r4x(const char *family, const lgm4_cell_t **cell)
{
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        const lgm4_cell_t *cl = &lgm4_cell[c];
        for (uint32_t s = 0; s < cl->nstate; s++) {
            const lgm4_state_t *st = &lgm4_state[cl->state + s];
            if (strcmp(lgm4_family[st->family], family) != 0 || st->root < 0 || (uint32_t)st->root >= cl->nnode) continue;
            const lgm4_node_t *nr = &lgm4_node[cl->node + (uint32_t)st->root];
            const uint32_t M = (uint32_t)lgm4_nsets((int)(cl->n - nr->var - 1), (int)cl->k);
            for (uint32_t j = 0; j < cl->nr4x; j++) {
                const lgm4_r4x_t *R = &lgm4_r4x[cl->r4x + j];
                if (R->var != nr->var || R->t0 != nr->low || R->t1 != nr->high || R->x != nr->high_x || R->w != nr->high_w) continue;
                if (memcmp(&lgm4_u8[R->d], &lgm4_u8[nr->high_d], M) != 0) continue;
                *cell = cl;
                return R;
            }
        }
    }
    fprintf(stderr, "xs6 (c): no lgm4_r4x record for the root of the family %s\n", family);
    return NULL;
}

/* Whether the fixtures' weight wi times w_2q^p is w_N^e, to 1e-12. */
static bool
xs6_fix_root_of_unity(uint16_t wi, uint32_t q, uint32_t p, long N, long e)
{
    const lgo_cx z = lgo_cmul(xs_fix_wvalue(wi), lgo_omega(2 * (long)q, (long)p));
    return lgo_cabs(lgo_csub(z, lgo_omega(N, e))) <= 1e-12;
}

static int
xs6(void)
{
    if (xs23_env()) return 1;
    xs_run_t X, Xb, Xc;
    memset(&X, 0, sizeof(X));
    memset(&Xb, 0, sizeof(Xb));
    memset(&Xc, 0, sizeof(Xc));
    X.part = "xs6 (a)";
    Xb.part = "xs6 (b)";
    Xc.part = "xs6 (c)";
    X.rng = xs23_seed ^ UINT64_C(0x6666);
    xs6_count_t K;
    memset(&K, 0, sizeof(K));
    xs6_ctx_t *ctx = (xs6_ctx_t *)calloc(1, sizeof(xs6_ctx_t));
    test_assert(ctx != NULL);
    ctx->Xa = &X;
    ctx->Xb = &Xb;
    ctx->Xc = &Xc;
    ctx->K = &K;
    ctx->rng = xs23_seed ^ UINT64_C(0x5234584e4f44);
    uint64_t checks = 0, fails = 0, checks_b = 0, fails_b = 0, checks_c = 0, fails_c = 0;

    /* (a) The streams, on XS4's configurations: children of 1 to 3 qubits, k <= 2, q from 1 to 24, across qubit 64 at W = 2. */
    static const uint32_t qs[] = { 1, 2, 3, 4, 6, 8, 12, 24 };
    xs4_cfg_t cfgs[96];
    memset(cfgs, 0, sizeof(cfgs));
    uint32_t ncfg = 0;
    for (size_t iq = 0; iq < sizeof(qs) / sizeof(qs[0]); iq++)
        for (uint32_t m = 1; m <= 3; m++)
            for (uint32_t k = 0; k <= 2 && k <= m; k++) {
                lgo_group_t Gc;
                lgo_group_init(&Gc, (int)m, (int)k, (int)qs[iq], true);
                if (!xs_affordable(&Gc) || (qs[iq] > 8 && Gc.size > XS4_LARGE)) continue;
                const xs4_cfg_t cf = { m, k, qs[iq], m + 1 };
                cfgs[ncfg++] = cf;
            }
    if (LIMDD_PAULI_WORDS >= 2) {
        const xs4_cfg_t far[] = { { 3, 0, 2, 66 }, { 3, 1, 4, 66 }, { 2, 1, 6, 65 }, { 3, 0, 12, 66 } };
        for (size_t i = 0; i < sizeof(far) / sizeof(far[0]); i++) cfgs[ncfg++] = far[i];
    }
    test_assert(ncfg <= sizeof(cfgs) / sizeof(cfgs[0]));
    for (uint32_t i = 0; i < ncfg; i++) {
        ctx->cfg = cfgs[i];
        /* Floats where the streams' states leave Q(zeta_8): at q = 8 their w_2q factors are powers of w_16 (design 0.6). */
        const int backend = 8 % cfgs[i].q == 0 && cfgs[i].q != 8 ? QISQ2_MAP : COMP_HASHMAP;
        lgs_session_t S = lgs_session_of(cfgs[i].n, cfgs[i].k, cfgs[i].q, backend, xs6_session);
        S.x = true;
        S.ctx = ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs6 (a): children (%u,%u,%u,X) in %u qubits failed\n", cfgs[i].m, cfgs[i].k, cfgs[i].q, cfgs[i].n);
            free(ctx);
            return 1;
        }
        K.cfgs++;
        K.straddle += cfgs[i].n > cfgs[i].m + 1;
    }
    char line[1400];
    snprintf(line, sizeof(line),
             "xs6 (a): seed %" PRIu64 ", %" PRIu64 " configurations of children with X (%" PRIu64 " of them across qubit 64),"
             " %" PRIu64 " nodes of the streams (coset %" PRIu64 ", ghz %" PRIu64 ", eigen %" PRIu64 ", x-sym %" PRIu64
             ", hyper %" PRIu64 ", w_2q %" PRIu64 ", skip %" PRIu64 ", unfold %" PRIu64 ", same %" PRIu64 ", x-sym D %" PRIu64
             ", half phase %" PRIu64 ", eigen pair %" PRIu64 "), %" PRIu64 " with w0 = w1 (the twisted candidate the less on"
             " %" PRIu64 "): R4X's label against the class by pairs of members of the two groups up to D_{k-1} on %" PRIu64
             " (%" PRIu64 " products), the formula class on %" PRIu64 ", the TRUE class on %" PRIu64 "; Z_C = <w_2q> on %" PRIu64
             "; the label I on %" PRIu64 ", %" PRIu64 " with w0 = w1, %" PRIu64
             " of them skippable by the node's group; cor:r4x-xone on %" PRIu64 " (one label for both runs on %" PRIu64
             ", against the node's group on %" PRIu64 "); undo and witness of %" PRIu64 " runs; %" PRIu64
             " again on scrambled data, with rows to spare and with none; the branches of MX4 and MX7 taken",
             xs23_seed, K.cfgs, K.straddle, K.nodes, K.kinds[LGO4_COSET], K.kinds[LGO4_GHZ], K.kinds[LGO4_EIGEN], K.kinds[LGO4_XSYM],
             K.kinds[LGO4_HYPER], K.kinds[LGO4_Z2Q], K.kinds[LGO4_SKIP], K.kinds[LGO4_UNFOLD], K.kinds[LGO4_SAME],
             K.kinds[LGO4_XSYMD], K.kinds[LGO4_HALFPH], K.kinds[LGO4_EIGPAIR], K.same, K.twist, K.pairs_cls, K.pairs,
             K.formula_cls, K.true_cls, K.zc2q, K.label1, K.skip, K.skip_brute, K.xone, K.xone_eq, K.xone_stab, K.witness,
             K.scrambled);
    xs_line(&X, &checks, &fails, line);
    /*
     * Branch coverage (design 7.1 XS6, design_verification 2.8): on the default inputs each of the six counters moved; no
     * sum is printed. Under another GLIMDD_TEST_SEED the rarest branches (r4x_em_fix, r4x_half) may stay untaken, so the
     * row is asserted on the default seed only, and says so otherwise.
     */
    if (getenv("GLIMDD_TEST_SEED") == NULL) {
        for (uint32_t i = 0; i < XS6_NBR; i++) {
            snprintf(X.where, sizeof(X.where), "branch coverage");
            char msg[120];
            snprintf(msg, sizeof(msg), "the counter %s did not move on the streams", xs6_br_name[i]);
            xs_check(&X, K.br[i] > 0, msg);
        }
    } else {
        printf("xs6: GLIMDD_TEST_SEED is set: the branch coverage of MX4 and MX7 is asserted on the default inputs only\n");
    }
    test_assert(K.same > 0 && K.twist > 0 && K.skip > 0 && K.skip_brute > 0 && K.zc2q > 0 && K.xone_eq > 0 && K.xone_stab > 0);
    test_assert(K.pairs_cls == K.nodes && K.formula_cls > 0 && K.true_cls > 0 && K.scrambled > 0 && K.unfold > 0);
    test_assert(LIMDD_PAULI_WORDS < 2 || K.straddle > 0);

    /* (b) The fixtures' lgm4_r4x records, cell by cell. */
    uint32_t cells = 0;
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        if (lgm4_cell[c].nr4x == 0) continue;
        cells++;
        ctx->cell = c;
        const lgm4_cell_t *cl = &lgm4_cell[c];
        lgs_session_t S = lgs_session_of(cl->n, cl->k, cl->q, 8 % cl->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs6_fix_session);
        S.x = true;
        S.ctx = ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs6 (b): fixture cell (%u,%u,%u,X) failed\n", cl->n, cl->k, cl->q);
            free(ctx);
            return 1;
        }
    }
    snprintf(line, sizeof(line),
             "xs6 (b): %" PRIu64 " lgm4_r4x records of %u cells, each on its cell's list built by hand with the records' words,"
             " the children's stores the node records' as stored, lifted by ST2X over %" PRIu64 " levels: the least label,"
             " Z_C and the skip as stored (Z_C = <w_2q> on %" PRIu64 ", a skip on %" PRIu64 "), and on %" PRIu64
             " with one target the twisted candidate and the twisted flag (the twisted candidate the less on %" PRIu64 ");"
             " %" PRIu64 " against the class by pairs, with their undo and witness",
             K.fix_records, cells, K.fix_lifted, K.fix_zc2q, K.fix_skip, K.fix_same, K.fix_twist, K.fix_brute);
    xs_line(&Xb, &checks_b, &fails_b, line);
    test_assert(K.fix_records == LGM4_N_R4X && K.fix_brute > 0 && K.fix_zc2q > 0 && K.fix_skip > 0 && K.fix_twist > 0);

    /* (c) The literal rows, and the fixtures' records of the same nodes. */
    static const struct {
        uint32_t n, k, q;
        int backend;
        const char *name;
    } rows[] = {
        { 3, 1, 4, QISQ2_MAP, "MX4 (b)'s B+" },
        { 2, 0, 2, QISQ2_MAP, "issue 1, exa:prop14-fails (b)" },
        { 2, 0, 1, QISQ2_MAP, "issue 1, exa:prop14-fails (c)" },
        { 3, 1, 2, QISQ2_MAP, "issue 2, exa:omega2q (a)" },
        { 2, 0, 2, QISQ2_MAP, "issue 2, exa:omega2q (c) at q = 2" },
        { 2, 0, 4, COMP_HASHMAP, "issue 2, exa:omega2q (c) at q = 4" },
        { 2, 0, 8, COMP_HASHMAP, "issue 2, exa:omega2q (c) at q = 8" },
        { 4, 1, 4, QISQ2_MAP, "lem:r4x-step (iv), the pivot's multiple" },
    };
    const uint32_t nrows = (uint32_t)(sizeof(rows) / sizeof(rows[0]));
    for (uint32_t r = 0; r < nrows; r++) {
        ctx->literal = r;
        lgs_session_t S = lgs_session_of(rows[r].n, rows[r].k, rows[r].q, rows[r].backend,
                                         r + 1 == nrows ? xs6_pivot_session : xs6_literal_session);
        S.x = true;
        S.ctx = ctx;
        snprintf(Xc.where, sizeof(Xc.where), "%s", rows[r].name);
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs6 (c): the row %s failed\n", rows[r].name);
            free(ctx);
            return 1;
        }
    }
    const lgm4_cell_t *ca = NULL, *cc = NULL;
    const lgm4_r4x_t *Ra = xs6_fix_root_r4x("ex:omega2q_a", &ca), *Rc = xs6_fix_root_r4x("ex:omega2q_c", &cc);
    snprintf(Xc.where, sizeof(Xc.where), "the fixtures' records of exa:omega2q");
    bool zd = Ra != NULL && ca != NULL;
    for (uint32_t j = 0; zd && j < (uint32_t)lgm4_nsets((int)(ca->n - Ra->var - 1), (int)ca->k); j++) zd = lgm4_u8[Ra->star + j] == 0;
    xs_check(&Xc, zd && Ra->star_x == 1 && Ra->zc == 2 * ca->q && xs6_fix_root_of_unity(Ra->w, ca->q, Ra->p, 1, 0),
             "the record of ex:omega2q_a's root is not X_2 with scalar 1 and Z_C = <w_4>");
    zd = Rc != NULL && cc != NULL;
    for (uint32_t j = 0; zd && j < (uint32_t)lgm4_nsets((int)(cc->n - Rc->var - 1), (int)cc->k); j++)
        zd = lgm4_u8[Rc->star + j] == 0 && lgm4_u8[Rc->tw + j] == 0;
    xs_check(&Xc, zd && cc->q == 2 && Rc->star_x == 1 && Rc->tw_x == 1 && Rc->same && !Rc->twist
                      && xs6_fix_root_of_unity(Rc->w, cc->q, Rc->p, 8, 1),
             "the record of ex:omega2q_c's root is not w_8 X_1 against a losing twisted candidate");
    snprintf(line, sizeof(line),
             "xs6 (c): %" PRIu64 " literal rows on stores from the enumeration, each with its undo and witness and against the"
             " TRUE class (the last against the class by pairs): MX4 (b)'s B+ (L* = R[ab]^1, Z_C = <w_8>, a class of 1024); issue 1, exa:prop14-fails (b) and (c)"
             " (one label for the two labels each); issue 2, exa:omega2q (a) (one label, Z_C = <w_4>; X_2 and i X_2 give X_2)"
             " and (c) at q = 2, 4 and 8 (w_4q X_1 against the losing w_4q^3 X_1); lem:r4x-step (iv), a pivot's multiple"
             " needed on data with no row to spare (4 labels, each 6 times the label of NODE); the fixtures' records of ex:omega2q_a's"
             " and ex:omega2q_c's roots the same",
             K.lit);
    xs_line(&Xc, &checks_c, &fails_c, line);
    test_assert(K.lit == nrows);
    free(ctx);
    test_assert(X.fails == 0 && Xb.fails == 0 && Xc.fails == 0);
    return 0;
}

/* --- Shared by XS5 and XS7 to XS10: the bits a store says, literal stores, the exact store ------------------------- */

/* This worker's X counter f, from its own block (no TOGETHER inside a session's task). */
#define XS_OWN(f) (glimdd_xtls_block == NULL ? UINT64_C(0) : glimdd_xtls_block->stats.f)

/*
 * The bits a store at level says exactly (the note's rem:nodestab (4)): T_i, for i = 0 to k + 1, fails exactly when the
 * first nonzero column of some Howell row is a set of at most k + 1 - i qubits; rho holds exactly when R is empty.
 */
static void
xs_store_bits(uint64_t h, uint32_t level, bool *T, bool *rho)
{
    const uint32_t k = glimdd_session.k, M = glimdd_level_M(level);
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xdata_t D = glimdd_xdata_load(h, level);
    uint32_t least = UINT32_MAX;
    for (uint32_t r = 0; r < D.L.nrows; r++) {
        if (D.L.piv[r] >= M) continue;
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        glimdd_col_set(level, D.L.piv[r], &a);
        if (a.r < least) least = a.r;
    }
    for (uint32_t i = 0; i <= k + 1; i++) T[i] = least == UINT32_MAX || least > k + 1 - i;
    *rho = D.t == 0;
    glimdd_scratch_close(f);
}

/* |L| of Howell rows over Z_q: the product of the additive orders of the pivot entries. */
static uint64_t
xs_howell_order(const glimdd_mat_t *L)
{
    const uint32_t q = glimdd_session.q;
    uint64_t n = 1;
    for (uint32_t r = 0; r < L->nrows; r++) n *= q / zn_gcd(glimdd_mat_row(L, r)[L->piv[r]] % q, q);
    return n;
}

/*
 * A store at level written out by hand, for k = 0 (each digit on one qubit): rows [d on {level}, ..., d on {n - 1}, phase],
 * and t fibres, each with its X-part (bit j for qubit j), its phase digit in Z_2q and its digits in the same order.
 */
typedef struct {
    uint32_t nrows, t;
    uint8_t rows[2][6];
    uint8_t fx[2], fp[2], fd[2][5];
} xs_lit_store_t;

/* *h = the handle of the literal store L at level, interned as it stands. 1 if it does not fit the session. */
static int
xs_lit_store(uint32_t level, const xs_lit_store_t *L, uint64_t *h)
{
    const uint32_t n = glimdd_sets_n(), M = glimdd_level_M(level);
    *h = 0;
    test_assert(glimdd_session.k == 0 && M == n - level && M <= 5 && L->nrows <= 2 && L->t <= 2);
    const glimdd_frame_t f = glimdd_scratch_open();
    uint32_t col[5] = { 0 };
    for (uint32_t j = 0; j < M; j++) {
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        a.r = 1;
        a.a[0] = (uint8_t)(level + j);
        col[j] = glimdd_set_col(level, &a);
    }
    glimdd_mat_t A = glimdd_mat_alloc(M + 1, M + 1);
    for (uint32_t r = 0; r < L->nrows; r++) {
        glimdd_dig_t *const row = glimdd_mat_row(&A, r);
        for (uint32_t j = 0; j < M; j++) row[col[j]] = L->rows[r][j];
        row[M] = L->rows[r][M];
    }
    A.nrows = L->nrows;
    glimdd_mat_find_pivots(&A);
    glimdd_xel_t *const th = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)(L->t + 1) * sizeof(glimdd_xel_t));
    for (uint32_t i = 0; i < L->t; i++) {
        th[i] = xel_alloc(level);
        for (uint32_t j = 0; j < 8; j++)
            if ((L->fx[i] >> j) & 1u) glimdd_xmask_flip(&th[i].x, j);
        th[i].p = L->fp[i];
        for (uint32_t j = 0; j < M; j++) th[i].d[col[j]] = L->fd[i][j];
    }
    *h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &A, L->t, th);
    glimdd_scratch_close(f);
    return 0;
}

/*
 * The store of the node t on the X path with no flag test: ST4X with a zero edge, else NodeStab on its children's
 * stores read at var + 1 by glimdd_stab_at, as glimdd_node_stab computes it where the flags do not answer. What the
 * flags are checked against, so that a flag set wrongly cannot vouch for itself.
 */
static uint64_t
xs_exact_store(LIMDD_TARG t)
{
    const uint32_t var = limdd_node_var(t);
    const LIMDD lo = limdd_node_low(t), hi = limdd_node_high(t);
    const bool zl = limdd_edge_is_zero(lo), zh = limdd_edge_is_zero(hi);
    const uint64_t s0 = zl ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(lo));
    const uint64_t s1 = zh ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(hi));
    if (zh) return glimdd_stab_dead_x(var, s0, false);
    if (zl) return glimdd_stab_dead_x(var, s1, true);
    return glimdd_node_stab_x(var, s0, s1, limdd_label(hi), limdd_target(lo) == limdd_target(hi));
}

/* Whether the word w holds KT_0 and rho. */
static bool
xs_kt0_rho(uint32_t w)
{
    return (w & 1u) != 0 && ((w >> (glimdd_session.k + 1)) & 1u) != 0;
}

/* --- XS5: NodeStab --------------------------------------------------------------------------------- */

#define XS5_NODES 24                        /* nodes per configuration of the streams: two of each kind */
#define XS5_NODES_LARGE 12                  /* where a child's group has more than XS4_LARGE elements */

typedef struct {
    uint64_t nodes, kinds[LGO4_NKINDS_R4X], cfgs, straddle, same, x1, brute, equiv, split, xone_pairs, even_q8, bits;
    uint64_t fix_records, fix_cells, fix_brute, fix_trivial, fix_x1, fix_flagged, fix_even_q8;
} xs5_count_t;

typedef struct {
    xs_run_t *Xa, *Xb;                  /* (a) the streams, (b) the fixtures */
    xs5_count_t *K;
    xs4_cfg_t cfg;
    uint32_t cell;
    uint64_t rng;
} xs5_ctx_t;

/* The pairs of elements without X-part of S0 and S1 on Gc with equal top digits: |L(v)| by prop:diag18 and NX5. */
static uint64_t
xs5_pairs(const lgo_group_t *Gc, const lgo_set_t *S0, const lgo_set_t *S1)
{
    uint64_t n = 0;
    for (size_t i = 0; i < S0->n; i++) {
        if (S0->el[i].x != 0) continue;
        for (size_t j = 0; j < S1->n; j++) {
            if (S1->el[j].x != 0) continue;
            bool eq = true;
            for (int a = 0; a < Gc->M && eq; a++)
                if (Gc->arity[a] == Gc->k + 1) eq = S0->el[i].d[a] == S1->el[j].d[a];
            n += eq;
        }
    }
    return n;
}

/*
 * The store h of a node at var as returned, against v on Gn: R reduced echelon, the element with X on var first exactly
 * where x1 says, every row and fibre element fixing v, every fibre phase even on exact weights at q = 8 (design 3.3),
 * and the rest of the store that of hz, NX1 to NX5's alone.
 */
static void
xs5_returned(xs_run_t *X, xs5_count_t *K, const lgo_group_t *Gn, const int *coln, uint32_t var, uint64_t h, uint64_t hz,
             bool x1, const lgo_cx *v)
{
    const glimdd_zn_t *const Z = &glimdd_session.Z;
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xdata_t D = glimdd_xdata_load(h, var), Dz = glimdd_xdata_load(hz, var);
    xs_check(X, xs4_is_rref(D.t, D.R), "the store's R is not reduced echelon");
    const bool lead = D.t > 0 && glimdd_xmask_lead(&D.R[0]) == var;
    xs_check(X, lead == x1, "the store holds an element with X on var exactly where nodestab_x1 did not move, or the other way");
    bool fix = true;
    glimdd_xel_t e = xel_alloc(var);
    for (uint32_t r = 0; r < D.L.nrows; r++) {
        xel_row_elem(Z, glimdd_mat_row(&D.L, r), &e);
        fix = fix && xs_fixes(Gn, var, coln, &e, v);
    }
    for (uint32_t i = 0; i < D.t; i++) fix = fix && xs_fixes(Gn, var, coln, &D.th[i], v);
    xs_check(X, fix, "a row or a fibre element of NodeStab's store does not fix v");
    if (glimdd_session.exact && glimdd_session.q == 8) {
        bool even = true;
        for (uint32_t i = 0; i < D.t; i++) even = even && (D.th[i].p & 1u) == 0;
        xs_check(X, even, "an odd fibre phase on exact weights at q = 8");
        K->even_q8++;
    }
    const uint32_t s = x1 ? 1 : 0;
    bool rest = Dz.L.nrows == D.L.nrows && Dz.t + s == D.t;
    for (uint32_t r = 0; rest && r < D.L.nrows; r++)
        rest = memcmp(glimdd_mat_row(&D.L, r), glimdd_mat_row(&Dz.L, r), (size_t)D.L.ncols * sizeof(glimdd_dig_t)) == 0;
    for (uint32_t i = 0; rest && i < Dz.t; i++)
        rest = glimdd_xmask_cmp(&Dz.R[i], &D.R[i + s]) == 0 && xel_eq(&Dz.th[i], &D.th[i + s]);
    xs_check(X, rest, "the store less its element with X on var is not NX1 to NX5's store");
    glimdd_scratch_close(f);
}

/*
 * One node of R4X's streams at var = n - m - 1 (design 7.1 XS5): its children's groups by enumeration and their stores, its
 * label with a scalar drawn; glimdd_node_stab_x with one target where w0 = w1, and once more with two (NX1 to NX5 alone),
 * nodestab_x and nodestab_x1 moved on this worker's block; the store as returned (xs5_returned); against the brute-force
 * stores of Stab(v) and of its elements without X on var, and the exact bits against M1's, where the node's group is
 * affordable; else the split check: |L(v)| as the pairs of L(S0) and L(S1') with equal top digits and R(v) with
 * x_var = 0 as the enumeration of K' gives it; and with one target the element with X on var where the two classes
 * of prop:xone, of L1 and of its inverse against (S0, S0), have one least element by pairs (lgo4_class_pairs).
 */
static int
xs5_node(xs5_ctx_t *ctx, const lgs_session_t *S, const lgo_group_t *Gc, const lgo_group_t *Gn, const int *col, const int *coln,
         uint32_t it)
{
    xs_run_t *X = ctx->Xa;
    xs5_count_t *K = ctx->K;
    const uint32_t m = (uint32_t)Gc->m, var = S->n - m - 1, lv = var + 1, N = Gc->N;
    lgo4_node_t *nd = (lgo4_node_t *)calloc(1, sizeof(lgo4_node_t));
    test_assert(nd != NULL);
    if (lgo4_r4x_node_make(Gc, it, &ctx->rng, nd)) {
        xs_check(X, false, "lgo4_r4x_node_make failed");
        free(nd);
        return 0;
    }
    K->nodes++;
    K->kinds[nd->kind]++;
    const bool same = xs6_vsame(nd->w0, nd->w1, N);
    const bool exact = sylvan_get_edge_weight_type() == WGT_QISQ2;
    const uint32_t sc = nd->kind == LGO4_SKIP ? 0 : xs_below(X, exact ? XS6_SCALARS - 1 : XS6_SCALARS);
    lgo_cx z = lgo_c(1.0, 0.0);
    const EVBDD_WGT lam = xs6_scalar(sc, &z);
    lgo_lim_t bo = nd->L1;
    bo.mu = z;
    lgo_cx w1p[LGO_MAX_DIM], v[LGO_MAX_DIM];
    lgo_apply(Gc, &nd->L1, nd->w1, w1p);
    lgo_node_vec(Gc, nd->w0, nd->w1, &bo, v);
    lgo_set_t S0, S1, S1p;
    lgo_set_init(&S0, Gc);
    lgo_set_init(&S1, Gc);
    lgo_set_init(&S1p, Gc);
    lgo_stab(Gc, nd->w0, &S0);
    lgo_stab(Gc, nd->w1, &S1);
    lgo_stab(Gc, w1p, &S1p);
    uint64_t h0 = 0, h1 = 0;
    LIMDD_LIM b = LIMDD_LIM_IDENTITY;
    if (lgo4_store_set(Gc, lv, &S0, &h0) || lgo4_store_set(Gc, lv, &S1, &h1) || xs6_label(Gc, lv, col, &nd->L1, lam, &b)) {
        xs_check(X, false, "the enumeration, a store or the label failed");
    } else {
        xs_check(X, !same || h0 == h1, "equal children have two stores");
        K->same += same;
        const uint64_t n0 = XS_OWN(nodestab_x), x10 = XS_OWN(nodestab_x1);
        const uint64_t h = glimdd_node_stab_x(var, h0, h1, b, same);
        const uint64_t n1 = XS_OWN(nodestab_x), x11 = XS_OWN(nodestab_x1);
        const uint64_t hz = glimdd_node_stab_x(var, h0, h1, b, false);
        xs_check(X, n1 - n0 == 1 && x11 - x10 <= 1 && (same || x11 == x10),
                 "nodestab_x did not move by one, or nodestab_x1 moved by more than one or with two targets");
        const bool x1 = x11 - x10 == 1;
        K->x1 += x1;
        xs_check(X, same || hz == h, "NodeStab with two targets gives two stores");
        xs5_returned(X, K, Gn, coln, var, h, hz, x1, v);
        if (xs_affordable(Gn)) {
            lgo_set_t Sv, Sx0;
            lgo_set_init(&Sv, Gn);
            lgo_set_init(&Sx0, Gn);
            lgo_stab(Gn, v, &Sv);
            const uint32_t top = lgo_qubit_bit(Gn->m, 0);
            bool hx1 = false, hx = false;
            for (size_t i = 0; i < Sv.n; i++) {
                hx = hx || Sv.el[i].x != 0;
                if (Sv.el[i].x & top) hx1 = true;
                else lgo_set_add(&Sx0, &Sv.el[i]);
            }
            uint64_t hf = 0, hx0 = 0;
            if (lgo4_store_set(Gn, var, &Sv, &hf) || lgo4_store_set(Gn, var, &Sx0, &hx0)) {
                xs_check(X, false, "lgo4_store_set of the node's group failed");
            } else {
                xs_check(X, h == (same ? hf : hx0), "NodeStab's store is not the brute-force store, as returned");
                xs_check(X, hz == hx0, "NX1 to NX5's store is not the brute-force store of Stab(v) without X on var");
                xs_check(X, !same || x1 == hx1, "the element with X on var is not where the node's group has one");
                K->equiv += !same && hx1;
                if (same || !hx1) {
                    bool Tb[8] = { false }, Ts[8] = { false };
                    bool rho = false;
                    lgo_tbits(&Sv, Tb);
                    xs_store_bits(h, var, Ts, &rho);
                    bool eq = rho == !hx;
                    for (uint32_t i = 0; i <= S->k + 1; i++) eq = eq && Tb[i] == Ts[i];
                    xs_check(X, eq, "the exact bits of NodeStab's store are not those of the node's group");
                    K->bits++;
                }
                K->brute++;
            }
            lgo_set_free(&Sv);
            lgo_set_free(&Sx0);
        } else {
            lgo4_kp_t bk;
            memset(&bk, 0, sizeof(bk));
            if (lgo4_kp_brute(Gc, &S0, &S1p, &bk)) {
                xs_check(X, false, "lgo4_kp_brute failed");
            } else {
                const glimdd_frame_t f = glimdd_scratch_open();
                const glimdd_xdata_t Dz = glimdd_xdata_load(hz, var);
                bool inR[LGO_MAX_DIM] = { false };
                bool ok = xs4_span(lv, m, Dz.t, Dz.R, inR);
                for (uint32_t x = 0; ok && x < N; x++) ok = inR[x] == bk.inR0[x];
                xs_check(X, ok, "R(v) cap {x_var = 0} of NX1 to NX5's store is not that of the enumeration of K'");
                xs_check(X, xs_howell_order(&Dz.L) == xs5_pairs(Gc, &S0, &S1p),
                         "|L(v)| is not the number of pairs of L(S0) and L(S1') with equal top digits");
                glimdd_scratch_close(f);
            }
            K->split++;
        }
        if (same) {
            lgo_lim_t pm = lgo_lim_identity(), pmi = lgo_lim_identity();
            int nz = 0, nzi = 0;
            uint64_t np = 0, npi = 0;
            const lgo_lim_t bio = lgo_inv(Gc, &bo);
            if (lgo4_class_pairs(Gc, &S0, &S0, &bo, false, &pm, &nz, &np)
                || lgo4_class_pairs(Gc, &S0, &S0, &bio, false, &pmi, &nzi, &npi)) {
                xs_check(X, false, "lgo4_class_pairs failed");
            } else {
                xs_check(X, x1 == (lgo_cmp(Gc, &pm, &pmi) == 0),
                         "prop:xone: the element with X on var is not where the two classes have one least element");
                K->xone_pairs++;
            }
        }
    }
    lgo_set_free(&S0);
    lgo_set_free(&S1);
    lgo_set_free(&S1p);
    free(nd);
    return 0;
}

static int
xs5_session(const lgs_session_t *S)
{
    xs5_ctx_t *ctx = (xs5_ctx_t *)S->ctx;
    const xs4_cfg_t *cf = &ctx->cfg;
    test_assert(glimdd_session.x && S->n == cf->n && cf->m >= 1 && cf->m + 1 <= cf->n);
    const uint32_t lv = cf->n - cf->m;
    lgo_group_t Gc, Gn;
    lgo_group_init(&Gc, (int)cf->m, (int)cf->k, (int)cf->q, true);
    lgo_group_init(&Gn, (int)cf->m + 1, (int)cf->k, (int)cf->q, true);
    int col[LGO_MAX_SETS], coln[LGO_MAX_SETS];
    if (lgo4_cols(&Gc, lv, col) || lgo4_cols(&Gn, lv - 1, coln)) return 1;
    const size_t depth = glimdd_scratch_depth();
    const uint32_t nodes = Gc.size > XS4_LARGE ? XS5_NODES_LARGE : XS5_NODES;
    for (uint32_t it = 0; it < nodes; it++) {
        snprintf(ctx->Xa->where, sizeof(ctx->Xa->where), "children (%u,%u,%u,X) at level %u of %u qubits, node %u (%s)", cf->m,
                 cf->k, cf->q, lv, cf->n, it, lgo4_kind_name_r4x[it % LGO4_NKINDS_R4X]);
        if (xs5_node(ctx, S, &Gc, &Gn, col, coln, it)) return 1;
    }
    test_assert(glimdd_scratch_depth() == depth);
    return 0;
}

/*
 * (b) Each cell's lgm4_node list built by hand with the records' words (design 7.11 rule 1): glimdd_node_stab of every
 * node, and glimdd_stab_at at its own level, equal by handle to the record's store interned as stored; where the oracle
 * holds the node's state and its group is affordable, also the brute-force store.
 */
static int
xs5_fix_session(const lgs_session_t *S)
{
    xs5_ctx_t *ctx = (xs5_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xb;
    xs5_count_t *K = ctx->K;
    const lgm4_cell_t *c = &lgm4_cell[ctx->cell];
    test_assert(glimdd_session.x && c->nnode <= XS_FIX_MAX_NODES);
    xs_fix_list_t *C = (xs_fix_list_t *)calloc(1, sizeof(xs_fix_list_t));
    test_assert(C != NULL);
    C->part = "xs5 (b)";
    C->n = c->n;
    C->k = c->k;
    C->q = c->q;
    C->nnode = c->nnode;
    C->rec = &lgm4_node[c->node];
    xs_fix_build_checked(X, C);
    const size_t depth = glimdd_scratch_depth();
    for (uint32_t i = 0; i < C->nnode; i++) {
        if (!C->built[i]) continue;
        const lgm4_node_t *R = &C->rec[i];
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) lgm4_node record %u (var %u)", c->n, c->k, c->q, i, (unsigned)R->var);
        uint64_t hr = 0;
        if (xs_fix_store(&R->st, c->n, c->k, R->var, &hr)) {
            xs_check(X, false, "the record's store could not be read");
            continue;
        }
        K->fix_flagged += xs_kt0_rho(R->flags);
        const uint64_t h = glimdd_node_stab(C->t[i]);
        xs_check(X, h == hr, "glimdd_node_stab of the list's node is not the record's store");
        xs_check(X, glimdd_stab_at(R->var, C->t[i]) == hr, "glimdd_stab_at at the node's own level is not the record's store");
        K->fix_records++;
        K->fix_trivial += hr == GLIMDD_STAB_TRIVIAL;
        {
            const glimdd_frame_t f = glimdd_scratch_open();
            const glimdd_xdata_t D = glimdd_xdata_load(h, R->var);
            K->fix_x1 += D.t > 0 && glimdd_xmask_lead(&D.R[0]) == R->var;
            if (glimdd_session.exact && c->q == 8) {
                bool even = true;
                for (uint32_t j = 0; j < D.t; j++) even = even && (D.th[j].p & 1u) == 0;
                xs_check(X, even, "an odd fibre phase on exact weights at q = 8");
                K->fix_even_q8++;
            }
            glimdd_scratch_close(f);
        }
        if (!C->has_v[i] || c->n - R->var > LGO_MAX_QUBITS) continue;
        lgo_group_t Gn;
        lgo_group_init(&Gn, (int)(c->n - R->var), (int)c->k, (int)c->q, true);
        if (!xs_affordable(&Gn)) continue;
        uint64_t hb = 0;
        if (lgo4_store(&Gn, R->var, C->v[i], &hb)) xs_check(X, false, "lgo4_store of the node's state failed");
        else xs_check(X, hb == h, "NodeStab's store of the list's node is not the brute-force store of its state");
        K->fix_brute++;
    }
    test_assert(glimdd_scratch_depth() == depth);
    free(C);
    return 0;
}

static int
xs5(void)
{
    if (xs23_env()) return 1;
    xs_run_t X, Xb;
    memset(&X, 0, sizeof(X));
    memset(&Xb, 0, sizeof(Xb));
    X.part = "xs5 (a)";
    Xb.part = "xs5 (b)";
    X.rng = xs23_seed ^ UINT64_C(0x5555);
    xs5_count_t K;
    memset(&K, 0, sizeof(K));
    xs5_ctx_t *ctx = (xs5_ctx_t *)calloc(1, sizeof(xs5_ctx_t));
    test_assert(ctx != NULL);
    ctx->Xa = &X;
    ctx->Xb = &Xb;
    ctx->K = &K;
    ctx->rng = xs23_seed ^ UINT64_C(0x4e4f44455354);
    uint64_t checks = 0, fails = 0, checks_b = 0, fails_b = 0;

    /* (a) R4X's streams on XS4's configurations, floats at q = 8 as XS6 has them (D179). */
    static const uint32_t qs[] = { 1, 2, 3, 4, 6, 8, 12, 24 };
    xs4_cfg_t cfgs[96];
    memset(cfgs, 0, sizeof(cfgs));
    uint32_t ncfg = 0;
    for (size_t iq = 0; iq < sizeof(qs) / sizeof(qs[0]); iq++)
        for (uint32_t m = 1; m <= 3; m++)
            for (uint32_t k = 0; k <= 2 && k <= m; k++) {
                lgo_group_t Gc;
                lgo_group_init(&Gc, (int)m, (int)k, (int)qs[iq], true);
                if (!xs_affordable(&Gc) || (qs[iq] > 8 && Gc.size > XS4_LARGE)) continue;
                const xs4_cfg_t cf = { m, k, qs[iq], m + 1 };
                cfgs[ncfg++] = cf;
            }
    if (LIMDD_PAULI_WORDS >= 2) {
        const xs4_cfg_t far[] = { { 3, 0, 2, 66 }, { 3, 1, 4, 66 }, { 2, 1, 6, 65 }, { 3, 0, 12, 66 } };
        for (size_t i = 0; i < sizeof(far) / sizeof(far[0]); i++) cfgs[ncfg++] = far[i];
    }
    test_assert(ncfg <= sizeof(cfgs) / sizeof(cfgs[0]));
    for (uint32_t i = 0; i < ncfg; i++) {
        ctx->cfg = cfgs[i];
        const int backend = 8 % cfgs[i].q == 0 && cfgs[i].q != 8 ? QISQ2_MAP : COMP_HASHMAP;
        lgs_session_t S = lgs_session_of(cfgs[i].n, cfgs[i].k, cfgs[i].q, backend, xs5_session);
        S.x = true;
        S.ctx = ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs5 (a): children (%u,%u,%u,X) in %u qubits failed\n", cfgs[i].m, cfgs[i].k, cfgs[i].q, cfgs[i].n);
            free(ctx);
            return 1;
        }
        K.cfgs++;
        K.straddle += cfgs[i].n > cfgs[i].m + 1;
    }
    char line[1400];
    snprintf(line, sizeof(line),
             "xs5 (a): seed %" PRIu64 ", %" PRIu64 " configurations of children with X (%" PRIu64 " of them across qubit 64),"
             " %" PRIu64 " nodes of R4X's streams, %" PRIu64 " with one target (%" PRIu64 " of them with an element with X on"
             " var, prop:xone by the two classes' minima by pairs on %" PRIu64 "): NodeStab's store as returned (R reduced"
             " echelon, every row and fibre element fixing v, the rest NX1 to NX5's alone); against the brute-force stores"
             " of the node's group on %" PRIu64 " (%" PRIu64 " pairs of equivalent children given as two, %" PRIu64
             " exact bits), by the split check on %" PRIu64 " (|L(v)| by pairs, R(v) with x_var = 0 by K')",
             xs23_seed, K.cfgs, K.straddle, K.nodes, K.same, K.x1, K.xone_pairs, K.brute, K.equiv, K.bits, K.split);
    xs_line(&X, &checks, &fails, line);
    test_assert(K.x1 > 0 && K.same > K.x1 && K.brute > 0 && K.split > 0 && K.bits > 0 && K.xone_pairs == K.same);
    test_assert(LIMDD_PAULI_WORDS < 2 || K.straddle > 0);

    /* (b) The fixtures' node records, cell by cell. */
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        if (lgm4_cell[c].nnode == 0) continue;
        K.fix_cells++;
        ctx->cell = c;
        const lgm4_cell_t *cl = &lgm4_cell[c];
        lgs_session_t S = lgs_session_of(cl->n, cl->k, cl->q, 8 % cl->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs5_fix_session);
        S.x = true;
        S.ctx = ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs5 (b): fixture cell (%u,%u,%u,X) failed\n", cl->n, cl->k, cl->q);
            free(ctx);
            return 1;
        }
    }
    snprintf(line, sizeof(line),
             "xs5 (b): %" PRIu64 " lgm4_node records of %" PRIu64 " cells, each on its cell's list built by hand with the"
             " records' words: glimdd_node_stab and glimdd_stab_at at the node's level equal by handle to the record's store,"
             " as stored (%" PRIu64 " trivial, %" PRIu64 " through the flags KT_0 and rho, %" PRIu64 " with an element with X"
             " on var); %" PRIu64 " also against the brute force; every fibre phase even on the %" PRIu64 " stores of exact"
             " cells at q = 8 (design 3.3; the streams of (a) run on floats at q = 8)",
             K.fix_records, K.fix_cells, K.fix_trivial, K.fix_flagged, K.fix_x1, K.fix_brute, K.fix_even_q8);
    xs_line(&Xb, &checks_b, &fails_b, line);
    test_assert(K.fix_records == LGM4_N_NODE && K.fix_brute > 0 && K.fix_x1 > 0 && K.fix_flagged > 0 && K.fix_even_q8 > 0);
    free(ctx);
    test_assert(X.fails == 0 && Xb.fails == 0);
    return 0;
}

/* --- XS7: the trivial bits with rho (TBX) ---------------------------------------------------------- */

typedef struct {
    uint64_t nodes, words, stores, sound, flagged, fix_cells, reach[9], lit_rows, lit_nodes, guard, trivx;
} xs7_count_t;

typedef struct {
    xs_run_t *Xa, *Xb, *Xc;             /* (a) soundness and (b) the fixtures' lists; (c) the literal rows and the guard */
    xs7_count_t *K;
    uint32_t cell, row;
} xs7_ctx_t;

/*
 * The soundness of TBX's word w on the node t at var (design 7.1 XS7): each KT_i set implies T_i, and rho known implies
 * R(v) empty, by the bits the exact store says (xs_exact_store, with no flag test, so that a wrong flag shows); at q = 1
 * every KT_i is set. Where the oracle holds the node's state v and its group is affordable, the exact store is also the
 * brute-force store.
 */
static void
xs7_sound(xs_run_t *X, xs7_count_t *K, LIMDD_TARG t, uint32_t w, const lgo_cx *v)
{
    const uint32_t var = limdd_node_var(t), k = glimdd_session.k, n = glimdd_sets_n();
    const uint64_t h = xs_exact_store(t);
    bool T[8] = { false };
    bool rho = false;
    xs_store_bits(h, var, T, &rho);
    bool ok = !((w >> (k + 1)) & 1u) || rho;
    for (uint32_t i = 0; i <= k; i++) ok = ok && (!((w >> i) & 1u) || T[i]);
    xs_check(X, ok, "TBX: a known-true bit that the node's exact store contradicts");
    const uint32_t kt_all = (UINT32_C(1) << (k + 1)) - 1;
    xs_check(X, glimdd_session.q != 1 || (w & kt_all) == kt_all, "TBX at q = 1: a KT bit not set");
    K->sound++;
    if (v == NULL || n - var > LGO_MAX_QUBITS) return;
    lgo_group_t Gn;
    lgo_group_init(&Gn, (int)(n - var), (int)k, (int)glimdd_session.q, true);
    if (!xs_affordable(&Gn)) return;
    uint64_t hb = 0;
    if (lgo4_store(&Gn, var, v, &hb)) xs_check(X, false, "lgo4_store of the node's state failed");
    else xs_check(X, hb == h, "the exact store of the node is not the brute-force store of its state");
}

/*
 * Whether TBX4's chi/2d test is reached on the node (var, lo, hi): two live edges to one target t, KT_0(t), rho_read of
 * the edges, level var + 1 with top sets and the high label inside it (the guard). Read here from the node's parts, as
 * the library's TBX does not say whether it decoded a label.
 */
static bool
xs7_tbx4_reached(uint32_t var, LIMDD lo, LIMDD hi)
{
    if (limdd_edge_is_zero(lo) || limdd_edge_is_zero(hi) || limdd_target(lo) != limdd_target(hi)) return false;
    const LIMDD_TARG t = limdd_target(lo);
    if (!glimdd_tbit(t, 0) || limdd_level(t) != var + 1) return false;
    if (t != LIMDD_TERMINAL && !((limdd_node_flags(t) >> (glimdd_session.k + 1)) & 1u)) return false;
    if (glimdd_level_T(var + 1) == 0) return false;
    uint32_t top = 0, nnz = 0;
    bool has_x = false, has_low = false;
    glimdd_lim_summary(limdd_label(hi), &top, &has_x, &has_low, &nnz);
    return top >= var + 1;
}

/*
 * (a) and (b): the cell's lgm4_node list built by hand in list order, each node with the word glimdd_tflags gives it
 * (design 7.1 XS7, the only list built with TBX's word): the word equal to the record's flags exactly, bits 0 to k + 1;
 * bit 63 of the node KT_0 and rho of them; glimdd_node_stab equal by handle to the record's store interned; and the
 * soundness of the word on every node, against the brute force where the oracle holds the node's state.
 */
static int
xs7_fix_session(const lgs_session_t *S)
{
    xs7_ctx_t *ctx = (xs7_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xb, *Xa = ctx->Xa;
    xs7_count_t *K = ctx->K;
    const lgm4_cell_t *c = &lgm4_cell[ctx->cell];
    test_assert(glimdd_session.x && c->nnode <= XS_FIX_MAX_NODES);
    xs_fix_list_t *C = (xs_fix_list_t *)calloc(1, sizeof(xs_fix_list_t));
    test_assert(C != NULL);
    C->part = "xs7 (b)";
    C->n = c->n;
    C->k = c->k;
    C->q = c->q;
    C->nnode = c->nnode;
    C->rec = &lgm4_node[c->node];
    C->tbx = true;
    xs_fix_build_checked(X, C);
    const size_t depth = glimdd_scratch_depth();
    const uint32_t mask = (UINT32_C(1) << (c->k + 2)) - 1;
    for (uint32_t i = 0; i < C->nnode; i++) {
        if (!C->built[i]) continue;
        const lgm4_node_t *R = &C->rec[i];
        const LIMDD_TARG t = C->t[i];
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) lgm4_node record %u (var %u)", c->n, c->k, c->q, i, (unsigned)R->var);
        snprintf(Xa->where, sizeof(Xa->where), "%s", X->where);
        const uint32_t w = C->word[i];
        xs_check(X, (w & ~mask) == 0 && w == (uint32_t)R->flags, "TBX's word is not the record's flags");
        xs_check(X, limdd_node_flags(t) == w, "the node's flags are not the word it was made with");
        xs_check(X, limdd_node_stab_is_trivial(t) == xs_kt0_rho(w), "bit 63 of the node is not KT_0 and rho of its word");
        if (xs7_tbx4_reached(R->var, limdd_node_low(t), limdd_node_high(t))) K->reach[c->q]++;
        K->words++;
        K->flagged += xs_kt0_rho(w);
        uint64_t hr = 0;
        if (xs_fix_store(&R->st, c->n, c->k, R->var, &hr)) {
            xs_check(X, false, "the record's store could not be read");
            continue;
        }
        xs_check(X, glimdd_node_stab(t) == hr, "glimdd_node_stab of the node is not the record's store");
        K->stores++;
        xs7_sound(Xa, K, t, w, C->has_v[i] ? C->v[i] : NULL);
        K->nodes++;
    }
    test_assert(glimdd_scratch_depth() == depth);
    free(C);
    return 0;
}

/* (c) The literal rows of design 1.9, k = 0: each node with its children (earlier nodes of the row, the leaf or zero). */
#define XS7_LEAF (-1)
#define XS7_ZERO (-2)

typedef struct {
    int8_t lo, hi;              /* earlier nodes of the row, XS7_LEAF or XS7_ZERO */
    uint8_t var, x;             /* the high label's X-part, bit j for qubit j */
    uint8_t d[5];               /* the high label's digit on the qubit j alone, for each j */
    uint8_t num, den;           /* its scalar num / den */
    uint8_t word;               /* below the top call the node's word as made; at the top the word TBX must give */
} xs7_lnode_t;

typedef struct {
    const char *name;
    uint32_t n, nnode;          /* the last node is the top call */
    xs7_lnode_t node[8];
    int8_t amp[32][2];          /* the top node's amplitudes, re and im, in the oracle's order */
    xs_lit_store_t st;          /* the top node's store */
} xs7_row_t;

/* The nodes below the top call of rows B, C and D: |0> and |0> + 1/2 |1> at var 2, and w = |0>|0> + |1>(|0> + 2|1>). */
#define XS7_BCD                                                                                                   \
    { XS7_LEAF, XS7_ZERO, 2, 0, { 0 }, 1, 1, 0x2 }, { XS7_LEAF, XS7_LEAF, 2, 0, { 0 }, 1, 2, 0x1 },              \
    { 0, 1, 1, 0x4, { 0 }, 2, 1, 0x3 }

static const xs7_row_t xs7_rows[] = {
    { "row B, L1 = R_4[1]", 3, 4,
      { XS7_BCD, { 2, 2, 0, 0x0, { 0, 1 }, 1, 1, 0x3 } },
      { { 1, 0 }, { 0, 0 }, { 1, 0 }, { 2, 0 }, { 1, 0 }, { 0, 0 }, { 0, 1 }, { 0, 2 } },
      { 0, 0, { { 0 } }, { 0 }, { 0 }, { { 0 } } } },
    { "row C, L1 = R_4[1] X_1", 3, 4,
      { XS7_BCD, { 2, 2, 0, 0x2, { 0, 1 }, 1, 1, 0x1 } },
      { { 1, 0 }, { 0, 0 }, { 1, 0 }, { 2, 0 }, { 1, 0 }, { 2, 0 }, { 0, 1 }, { 0, 0 } },
      { 0, 1, { { 0 } }, { 0x3 }, { 6 }, { { 1, 1, 0 } } } },
    { "row D, L1 = Z_1", 3, 4,
      { XS7_BCD, { 2, 2, 0, 0x0, { 0, 2 }, 1, 1, 0x1 } },
      { { 1, 0 }, { 0, 0 }, { 1, 0 }, { 2, 0 }, { 1, 0 }, { 0, 0 }, { -1, 0 }, { -2, 0 } },
      { 0, 1, { { 0 } }, { 0x1 }, { 0 }, { { 0, 2, 0 } } } },
    { "row K, L1 = R_4[2] R_4[3] R_4[4]", 5, 7,
      { { XS7_LEAF, XS7_ZERO, 4, 0, { 0 }, 1, 1, 0x2 }, { 0, XS7_ZERO, 3, 0, { 0 }, 1, 1, 0x2 },
        { 1, XS7_ZERO, 2, 0, { 0 }, 1, 1, 0x2 }, { 0, 0, 3, 0x10, { 0 }, 1, 1, 0x0 }, { 3, 3, 2, 0x10, { 0 }, 1, 1, 0x0 },
        { 2, 4, 1, 0, { 0 }, 1, 1, 0x2 }, { 5, 5, 0, 0, { 0, 0, 1, 1, 1 }, 1, 1, 0x0 } },
      { { 1, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 },
        { 1, 0 }, { 0, 0 }, { 0, 0 }, { 1, 0 }, { 0, 0 }, { 1, 0 }, { 1, 0 }, { 0, 0 },
        { 1, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 },
        { 1, 0 }, { 0, 0 }, { 0, 0 }, { -1, 0 }, { 0, 0 }, { -1, 0 }, { -1, 0 }, { 0, 0 } },
      { 1, 1, { { 0, 0, 2, 2, 2, 0 } }, { 0x1 }, { 0 }, { { 0, 0, 1, 1, 1 } } } },
    { "row K4, L1 = R_4[2] R_4[3]^3 X_1", 4, 5,
      { { XS7_LEAF, XS7_ZERO, 3, 0, { 0 }, 1, 1, 0x2 }, { 0, XS7_ZERO, 2, 0, { 0 }, 1, 1, 0x2 },
        { 0, 0, 2, 0x8, { 0 }, 1, 1, 0x0 }, { 1, 2, 1, 0x8, { 0 }, 1, 1, 0x2 }, { 3, 3, 0, 0x2, { 0, 0, 1, 3 }, 1, 1, 0x0 } },
      { { 1, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 }, { 1, 0 }, { 1, 0 }, { 0, 0 },
        { 0, 0 }, { 0, -1 }, { 0, 1 }, { 0, 0 }, { 1, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 } },
      { 1, 1, { { 2, 2, 2, 2, 0 } }, { 0x3 }, { 0 }, { { 1, 3, 0, 2 } } } },
    { "rho_read, an edge to the leaf across a level", 2, 1,
      { { XS7_LEAF, XS7_LEAF, 0, 0, { 0, 1 }, 1, 1, 0x1 } },
      { { 1, 0 }, { 1, 0 }, { 1, 0 }, { 0, 1 } },
      { 0, 1, { { 0 } }, { 0x3 }, { 6 }, { { 1, 1 } } } },
};
#define XS7_NROWS ((uint32_t)(sizeof(xs7_rows) / sizeof(xs7_rows[0])))

/* The high label at var + 1 of a literal node, with its scalar on exact weights. */
static LIMDD_LIM
xs7_label(uint32_t n, const xs7_lnode_t *N)
{
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    uint64_t key[5] = { 0 };
    glimdd_dig_t dig[5] = { 0 };
    uint32_t nd = 0;
    for (uint32_t j = 0; j < n && j < 5; j++) {
        if ((N->x >> j) & 1u) glimdd_xmask_flip(&x, j);
        if (N->d[j] == 0) continue;
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        a.r = 1;
        a.a[0] = (uint8_t)j;
        key[nd] = glimdd_set_skey(&a);
        dig[nd] = N->d[j];
        nd++;
    }
    return glimdd_lim_make(&x, nd, key, dig, qisq2_lookup((long)N->num, (unsigned long)N->den, 0, 1, 0, 1, 0, 1));
}

/*
 * One literal row in a session of its own (design 1.9; 7.11 rule 4): the nodes below the top call made by hand in the
 * order given, each with its listed word, which must also be TBX's; then the top call, limdd_makenode_flags with the
 * word glimdd_tflags gives, which must be the listed one; the top node's amplitudes; glimdd_node_stab of it equal to the
 * literal store and to the brute-force store of its state, by handle; and the soundness of every node's word.
 */
static int
xs7_row_session(const lgs_session_t *S)
{
    xs7_ctx_t *ctx = (xs7_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xc, *Xa = ctx->Xa;
    xs7_count_t *K = ctx->K;
    const xs7_row_t *W = &xs7_rows[ctx->row];
    test_assert(glimdd_session.x && S->n == W->n && W->nnode <= 8);
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    LIMDD_TARG t[8] = { 0 };
    for (uint32_t i = 0; i < W->nnode; i++) {
        const xs7_lnode_t *N = &W->node[i];
        test_assert(N->lo < (int)i && N->hi < (int)i && N->lo != XS7_ZERO);
        const LIMDD lo = N->lo == XS7_LEAF ? one : limdd_bundle(LIMDD_LIM_IDENTITY, t[N->lo]);
        const LIMDD hi = N->hi == XS7_ZERO ? zero
                         : limdd_bundle(xs7_label(W->n, N), N->hi == XS7_LEAF ? LIMDD_TERMINAL : t[N->hi]);
        const uint32_t w = glimdd_tflags(N->var, lo, hi);
        const bool top = i + 1 == W->nnode;
        snprintf(X->where, sizeof(X->where), "%s, node %u%s", W->name, i, top ? " (the top call)" : "");
        snprintf(Xa->where, sizeof(Xa->where), "%s", X->where);
        xs_check(X, w == N->word, top ? "TBX's word at the top call is not the row's" : "TBX's word below the top call is not the row's");
        t[i] = limdd_makenode_flags(N->var, lo, hi, top ? w : N->word);
        xs_check(X, limdd_node_stab_is_trivial(t[i]) == xs_kt0_rho(N->word), "bit 63 of the node is not KT_0 and rho");
        lgo_cx v[LGO_MAX_DIM];
        const uint32_t Nv = UINT32_C(1) << (W->n - N->var);
        for (uint32_t y = 0; y < Nv; y++) v[y] = lgs_amp(limdd_bundle(LIMDD_LIM_IDENTITY, t[i]), W->n, y);
        xs7_sound(Xa, K, t[i], N->word, v);
        K->lit_nodes++;
        if (!top) continue;
        bool amp = true;
        for (uint32_t y = 0; y < Nv; y++) amp = amp && lgo_cabs(lgo_csub(v[y], lgo_c(W->amp[y][0], W->amp[y][1]))) < 1e-9;
        xs_check(X, amp, "the top node's amplitudes are not the row's");
        uint64_t hl = 0, hb = 0;
        lgo_group_t Gn;
        lgo_group_init(&Gn, (int)W->n, 0, (int)S->q, true);
        test_assert(xs_affordable(&Gn));
        if (xs_lit_store(0, &W->st, &hl) || lgo4_store(&Gn, 0, v, &hb)) {
            xs_check(X, false, "the literal or the brute-force store could not be made");
            continue;
        }
        const uint64_t h = glimdd_node_stab(t[i]);
        xs_check(X, h == hl, "glimdd_node_stab of the top node is not the row's literal store");
        xs_check(X, h == hb, "glimdd_node_stab of the top node is not the brute-force store");
    }
    return 0;
}

/*
 * (c) TBX4's guard (design 2.7), with no node read for its store: at var n - 1 over the leaf twice with a label on
 * level 0's columns and a bit flip there (M2's module test's pattern), where level n has no top set; and at var 0 over
 * row B's node w at var 1, whose KT_0 and rho let TBX4 go on, with the label R_4[0], which acts on qubit 0, outside level
 * 1. In both the word comes without a decode (a Debug build asserts a decode's level), KT_0 alone.
 */
static int
xs7_guard_session(const lgs_session_t *S)
{
    xs7_ctx_t *ctx = (xs7_ctx_t *)S->ctx;
    xs_run_t *X = ctx->Xc;
    test_assert(glimdd_session.x && S->n == 3 && S->k == 0 && S->q == 4);
    const LIMDD one = limdd_one_edge();
    const xs7_lnode_t out = { XS7_LEAF, XS7_LEAF, 0, 0x1, { 1 }, 1, 1, 0x1 };
    const LIMDD hl = limdd_bundle(xs7_label(S->n, &out), LIMDD_TERMINAL);
    snprintf(X->where, sizeof(X->where), "TBX4's guard, var n - 1 over the leaf, a label on level 0's columns");
    const uint32_t w0 = glimdd_tflags(S->n - 1, one, hl);
    (void)limdd_makenode_flags(S->n - 1, one, hl, w0);
    xs_check(X, w0 == 0x1, "the word over the leaf twice with a label outside the level is not KT_0 alone");
    const xs7_row_t *B = &xs7_rows[0];
    LIMDD_TARG t[3] = { 0 };
    for (uint32_t i = 0; i < 3; i++) {
        const xs7_lnode_t *N = &B->node[i];
        const LIMDD lo = N->lo == XS7_LEAF ? one : limdd_bundle(LIMDD_LIM_IDENTITY, t[N->lo]);
        const LIMDD hi = N->hi == XS7_ZERO ? limdd_zero_edge()
                         : limdd_bundle(xs7_label(S->n, N), N->hi == XS7_LEAF ? LIMDD_TERMINAL : t[N->hi]);
        t[i] = limdd_makenode_flags(N->var, lo, hi, N->word);
    }
    snprintf(X->where, sizeof(X->where), "TBX4's guard, var 0 over w with R_4[0] as the high label");
    const LIMDD e = limdd_bundle(LIMDD_LIM_IDENTITY, t[2]), h0 = limdd_bundle(xs7_label(S->n, &out), t[2]);
    const uint32_t w1 = glimdd_tflags(0, e, h0);
    xs_check(X, w1 == 0x1, "the word over w twice with a label on qubit 0 is not KT_0 alone");
    ctx->K->guard += 2;
    return 0;
}

static int
xs7(void)
{
    if (xs23_env()) return 1;
    xs_run_t X, Xb, Xc;
    memset(&X, 0, sizeof(X));
    memset(&Xb, 0, sizeof(Xb));
    memset(&Xc, 0, sizeof(Xc));
    X.part = "xs7 (a)";
    Xb.part = "xs7 (b)";
    Xc.part = "xs7 (c)";
    xs7_count_t K;
    memset(&K, 0, sizeof(K));
    xs7_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.Xa = &X;
    ctx.Xb = &Xb;
    ctx.Xc = &Xc;
    ctx.K = &K;
    uint64_t checks = 0, fails = 0, checks_b = 0, fails_b = 0, checks_c = 0, fails_c = 0;
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        if (lgm4_cell[c].nnode == 0) continue;
        K.fix_cells++;
        ctx.cell = c;
        const lgm4_cell_t *cl = &lgm4_cell[c];
        lgs_session_t S = lgs_session_of(cl->n, cl->k, cl->q, 8 % cl->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs7_fix_session);
        S.x = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs7 (b): fixture cell (%u,%u,%u,X) failed\n", cl->n, cl->k, cl->q);
            return 1;
        }
    }
    const uint64_t fix_sound = K.sound;
    for (uint32_t r = 0; r < XS7_NROWS; r++) {
        ctx.row = r;
        lgs_session_t S = lgs_session_of(xs7_rows[r].n, 0, 4, QISQ2_MAP, xs7_row_session);
        S.x = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs7 (c): %s failed\n", xs7_rows[r].name);
            return 1;
        }
        K.lit_rows++;
    }
    lgs_session_t G = lgs_session_of(3, 0, 4, QISQ2_MAP, xs7_guard_session);
    G.x = true;
    G.ctx = &ctx;
    if (lgs_session_run(&G)) {
        fprintf(stderr, "xs7 (c): TBX4's guard failed\n");
        return 1;
    }
    char line[1200];
    snprintf(line, sizeof(line),
             "xs7 (a): TBX's word sound on %" PRIu64 " nodes, those of (b) and (c): each KT_i set holds T_i and rho known holds"
             " R(v) = {} by the node's exact store (no flag test), every KT_i at q = 1; the exact store against the brute"
             " force where the oracle holds the node's state",
             K.sound);
    xs_line(&X, &checks, &fails, line);
    snprintf(line, sizeof(line),
             "xs7 (b): the lgm4_node lists of %" PRIu64 " cells built by hand with TBX's words: %" PRIu64 " words equal to the"
             " records' flags (bits 0 to k + 1), bit 63 KT_0 and rho of them (%" PRIu64 " both), %" PRIu64 " stores by"
             " glimdd_node_stab equal by handle to the records'; TBX4's chi/2d test reached on %" PRIu64 " nodes at q = 1,"
             " %" PRIu64 " at q = 2, %" PRIu64 " at q = 4",
             K.fix_cells, K.words, K.flagged, K.stores, K.reach[1], K.reach[2], K.reach[4]);
    xs_line(&Xb, &checks_b, &fails_b, line);
    snprintf(line, sizeof(line),
             "xs7 (c): %" PRIu64 " literal rows of design 1.9 built by hand below the top call, %" PRIu64 " nodes: rows B, C"
             " and D at (3,0,4,X) (the child w KT_0 and rho, cor:trivX (a); the top KT_0 and rho by TBX4 on B, KT_0 alone on C"
             " and D), K at (5,0,4,X) and K4 at (4,0,4,X) (the child rho alone, the top 0: TBX4 needs KT_0 of the child),"
             " rho_read at (0,4,X) (KT_0 alone); each top node's amplitudes, and its store by glimdd_node_stab the row's"
             " literal store and the brute-force store; TBX4's guard on %" PRIu64 " nodes with labels outside their level,"
             " no decode",
             K.lit_rows, K.lit_nodes, K.guard);
    xs_line(&Xc, &checks_c, &fails_c, line);
    test_assert(K.words == LGM4_N_NODE && K.stores == LGM4_N_NODE && K.flagged > 0 && fix_sound == LGM4_N_NODE);
    test_assert(K.reach[1] == 6 && K.reach[2] == 2 && K.reach[4] == 2 && K.lit_rows == XS7_NROWS && K.guard == 2);
    test_assert(X.fails == 0 && Xb.fails == 0 && Xc.fails == 0);
    return 0;
}

/* --- XS8: the four entries through the group's table ---------------------------------------------- */

typedef struct {
    uint64_t nodes, trivial, stores, extends, mincoset, cells, edge, edge_sn3;
} xs8_count_t;

typedef struct {
    xs_run_t *X;
    xs8_count_t *K;
    uint32_t cell;
} xs8_ctx_t;

/* A label at level with a digit drawn on every set, an X-part drawn on the level's qubits, and the scalar 1 or -1. */
static LIMDD_LIM
xs8_label(uint32_t level, uint64_t *seed)
{
    const uint32_t n = glimdd_sets_n(), M = glimdd_level_M(level), q = glimdd_session.q;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t e = xel_alloc(level);
    for (uint32_t c = 0; c < M; c++) e.d[c] = (glimdd_dig_t)lgo4_below(seed, q);
    for (uint32_t j = level; j < n; j++)
        if (lgo4_below(seed, 2)) glimdd_xmask_flip(&e.x, j);
    const LIMDD_LIM L = xel_to_lim(&e, lgo4_below(seed, 2) ? EVBDD_ONE : EVBDD_MIN_ONE);
    glimdd_scratch_close(f);
    return L;
}

/*
 * Every node of each cell's lgm4_node list, built by hand with TBX's words, through limdd_group against the direct calls
 * (design 0.3, 7.1 XS8): trivially_trivial against glimdd_trivially_trivial_x and bit 63 of the node; stab_of_node with s0
 * and s1 as ST1 reads them against glimdd_stab_of_node_x and glimdd_node_stab; stab_extend from var to each level at or
 * above it against glimdd_stab_extend_x and glimdd_stab_at; min_coset NODE on a label drawn at var + 1 for a node with two
 * live edges against glimdd_min_coset_x, label and undo; and (step U6) min_coset EDGE at each level at or above var, on a
 * label drawn there and the store stab_extend gives, against glimdd_min_coset_x and glimdd_min_coset_diag in that mode and
 * against the label of glimdd_edge_canonical, where that reaches SN3 (a label with digits or an X-part, a store not trivial).
 * Labels are drawn from the cell, the node's place in the list and the level, never from a handle.
 */
static int
xs8_session(const lgs_session_t *S)
{
    xs8_ctx_t *ctx = (xs8_ctx_t *)S->ctx;
    xs_run_t *X = ctx->X;
    xs8_count_t *K = ctx->K;
    const limdd_group_t *const g = limdd_group;
    const lgm4_cell_t *c = &lgm4_cell[ctx->cell];
    test_assert(glimdd_session.x && c->nnode <= XS_FIX_MAX_NODES);
    test_assert(g->trivially_trivial == glimdd_trivially_trivial_x && g->stab_of_node == glimdd_stab_of_node_x);
    test_assert(g->stab_extend == glimdd_stab_extend_x && g->min_coset == glimdd_min_coset_x);
    xs_fix_list_t *C = (xs_fix_list_t *)calloc(1, sizeof(xs_fix_list_t));
    test_assert(C != NULL);
    C->part = "xs8";
    C->n = c->n;
    C->k = c->k;
    C->q = c->q;
    C->nnode = c->nnode;
    C->rec = &lgm4_node[c->node];
    C->tbx = true;
    xs_fix_build_checked(X, C);
    for (uint32_t i = 0; i < C->nnode; i++) {
        if (!C->built[i]) continue;
        const LIMDD_TARG t = C->t[i];
        const uint32_t var = limdd_node_var(t);
        const LIMDD lo = limdd_node_low(t), hi = limdd_node_high(t);
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) lgm4_node record %u (var %u)", c->n, c->k, c->q, i, var);
        const bool tt = g->trivially_trivial(var, lo, hi);
        xs_check(X, tt == glimdd_trivially_trivial_x(var, lo, hi) && tt == limdd_node_stab_is_trivial(t),
                 "trivially_trivial through the table is not the direct call or bit 63");
        K->trivial += tt;
        const uint64_t s0 = limdd_edge_is_zero(lo) ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(lo));
        const uint64_t s1 = limdd_edge_is_zero(hi) ? GLIMDD_STAB_TRIVIAL : glimdd_stab_at(var + 1, limdd_target(hi));
        const uint64_t h = glimdd_node_stab(t);
        xs_check(X, g->stab_of_node(var, lo, hi, s0, s1) == h && glimdd_stab_of_node_x(var, lo, hi, s0, s1) == h,
                 "stab_of_node through the table or the direct call is not glimdd_node_stab");
        K->stores++;
        for (uint32_t l = var + 1; l-- > 0;) {
            const uint64_t a = g->stab_extend(h, l, var);
            xs_check(X, a == glimdd_stab_extend_x(h, l, var) && a == glimdd_stab_at(l, t),
                     "stab_extend through the table is not the direct call or glimdd_stab_at");
            K->extends++;
            /* min_coset EDGE (U6): the table, the direct calls, and SN where it reaches SN3. */
            uint64_t es = (UINT64_C(0x58538E) << 40) ^ ((uint64_t)ctx->cell << 24) ^ ((uint64_t)i << 8) ^ l;
            const LIMDD_LIM eb = xs8_label(l, &es);
            const LIMDD_LIM m1 = g->min_coset(l, eb, GLIMDD_STAB_TRIVIAL, a, LIMDD_COSET_EDGE, NULL);
            const LIMDD_LIM m2 = glimdd_min_coset_x(l, eb, GLIMDD_STAB_TRIVIAL, a, LIMDD_COSET_EDGE, NULL);
            const LIMDD_LIM m3 = glimdd_min_coset_diag(l, eb, GLIMDD_STAB_TRIVIAL, a, LIMDD_COSET_EDGE, NULL);
            xs_check(X, m1 == m2 && m1 == m3, "min_coset EDGE through the table is not the direct calls'");
            K->edge++;
            if (a != GLIMDD_STAB_TRIVIAL && glimdd_lim_body(eb) != 0) {
                const LIMDD r = glimdd_edge_canonical(l, limdd_bundle(eb, t));
                xs_check(X, !limdd_edge_is_zero(r) && limdd_target(r) == t && limdd_label(r) == m1,
                         "min_coset EDGE through the table is not the root edge's label (SN3)");
                K->edge_sn3++;
            }
        }
        if (!limdd_edge_is_zero(lo) && !limdd_edge_is_zero(hi)) {
            uint64_t seed = (UINT64_C(0x58538) << 40) ^ ((uint64_t)ctx->cell << 24) ^ ((uint64_t)i << 8) ^ var;
            const LIMDD_LIM b = xs8_label(var + 1, &seed);
            LIMDD_LIM u1 = LIMDD_LIM_ZERO, u2 = LIMDD_LIM_ZERO;
            const LIMDD_LIM l1 = g->min_coset(var, b, s0, s1, LIMDD_COSET_NODE, &u1);
            const LIMDD_LIM l2 = glimdd_min_coset_x(var, b, s0, s1, LIMDD_COSET_NODE, &u2);
            xs_check(X, l1 == l2 && u1 == u2, "min_coset NODE through the table is not the direct call");
            K->mincoset++;
        }
        K->nodes++;
    }
    free(C);
    return 0;
}

static int
xs8(void)
{
    xs_run_t X;
    memset(&X, 0, sizeof(X));
    X.part = "xs8";
    xs8_count_t K;
    memset(&K, 0, sizeof(K));
    xs8_ctx_t ctx = { &X, &K, 0 };
    uint64_t checks = 0, fails = 0;
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        if (lgm4_cell[c].nnode == 0) continue;
        K.cells++;
        ctx.cell = c;
        const lgm4_cell_t *cl = &lgm4_cell[c];
        lgs_session_t S = lgs_session_of(cl->n, cl->k, cl->q, 8 % cl->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs8_session);
        S.x = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs8: fixture cell (%u,%u,%u,X) failed\n", cl->n, cl->k, cl->q);
            return 1;
        }
    }
    char line[800];
    snprintf(line, sizeof(line),
             "xs8: the four entries of design 0.3 through limdd_group on the %" PRIu64 " nodes of %" PRIu64 " cells' lists built by"
             " hand with TBX's words: trivially_trivial the direct call and bit 63 (true on %" PRIu64 "); stab_of_node with s0"
             " and s1 as ST1 reads them glimdd_node_stab's handle (%" PRIu64 "); stab_extend at the node's level and each level"
             " above glimdd_stab_at's (%" PRIu64 "); min_coset NODE on a drawn label the direct call's label and undo (%" PRIu64
             "); min_coset EDGE at those levels the direct calls' (%" PRIu64 "), and the root edge's label where SN reaches SN3 (%" PRIu64 ")",
             K.nodes, K.cells, K.trivial, K.stores, K.extends, K.mincoset, K.edge, K.edge_sn3);
    xs_line(&X, &checks, &fails, line);
    test_assert(K.nodes == LGM4_N_NODE && K.trivial > 0 && K.mincoset > 0 && K.edge_sn3 > 0);
    test_assert(X.fails == 0);
    return 0;
}

/* --- XS9: what the flags spare (design 7.8) -------------------------------------------------------- */

typedef struct {
    uint64_t flagged, lifted, cells;
} xs9_count_t;

typedef struct {
    xs_run_t *X;
    xs9_count_t *K;
    uint32_t cell;
} xs9_ctx_t;

/*
 * design 7.8's first claim, on each cell's list built by hand with TBX's words, before any store of the session is
 * asked for: around glimdd_stab_at of a node at its own level whose flags hold KT_0 and rho, nodestab_x on this worker's
 * block and the three tables' counts do not move, flag_trivial_x moves by one, and the answer is the trivial group; read
 * one level up the same node is not trivial (ST2X), as a lift holds X on the level it adds.
 */
static int
xs9_session(const lgs_session_t *S)
{
    xs9_ctx_t *ctx = (xs9_ctx_t *)S->ctx;
    xs_run_t *X = ctx->X;
    xs9_count_t *K = ctx->K;
    const lgm4_cell_t *c = &lgm4_cell[ctx->cell];
    test_assert(glimdd_session.x && c->nnode <= XS_FIX_MAX_NODES);
    xs_fix_list_t *C = (xs_fix_list_t *)calloc(1, sizeof(xs_fix_list_t));
    test_assert(C != NULL);
    C->part = "xs9";
    C->n = c->n;
    C->k = c->k;
    C->q = c->q;
    C->nnode = c->nnode;
    C->rec = &lgm4_node[c->node];
    C->tbx = true;
    xs_fix_build_checked(X, C);
    for (uint32_t i = 0; i < C->nnode; i++) {
        if (!C->built[i] || !xs_kt0_rho(C->word[i])) continue;
        const LIMDD_TARG t = C->t[i];
        const uint32_t var = limdd_node_var(t);
        snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) lgm4_node record %u (var %u)", c->n, c->k, c->q, i, var);
        size_t b0 = 0, l0 = 0, s0 = 0, b1 = 0, l1 = 0, s1 = 0;
        const uint64_t n0 = XS_OWN(nodestab_x), f0 = XS_OWN(flag_trivial_x);
        glimdd_table_counts(&b0, &l0, &s0);
        const uint64_t h = glimdd_stab_at(var, t);
        glimdd_table_counts(&b1, &l1, &s1);
        const uint64_t n1 = XS_OWN(nodestab_x), f1 = XS_OWN(flag_trivial_x);
        xs_check(X, h == GLIMDD_STAB_TRIVIAL, "a node with KT_0 and rho read at its level is not the trivial group");
        xs_check(X, n1 == n0 && b1 == b0 && l1 == l0 && s1 == s0, "a store was computed or a cell made for a node with KT_0 and rho");
        xs_check(X, f1 == f0 + 1, "flag_trivial_x did not move by one");
        K->flagged++;
        if (var == 0) continue;
        xs_check(X, glimdd_stab_at(var - 1, t) != GLIMDD_STAB_TRIVIAL, "read one level up the node is trivial");
        K->lifted++;
    }
    free(C);
    return 0;
}

/*
 * design 7.8's SN0 and swap rows (step U6). SN0: a root label with neither digits nor X-part reads no store, so around
 * glimdd_edge_canonical of (lambda, t), t a node of a cell's list built by hand with TBX's words, read at its own level
 * and at level 0, the result is the edge itself, snf_nodigit on this worker's block moves by one, and nodestab_x and the
 * three tables' counts do not move. The swap: in a fresh session, so on cold caches, the node |0> at var 2 made first and
 * |0>|0> at var 1 after it, whose stores need no R4X run (ST4X); one MakeEdge at var 0 on (A, |0>|0>) and (B, |0>), whose
 * high target precedes its low one by index, swaps (swap moves by one) and runs R4X once (r4x_miss moves by one).
 */
#define XS_OWN3(f) (glimdd_tls_block == NULL ? UINT64_C(0) : glimdd_tls_block->stats.f)

typedef struct {
    xs_run_t *X;
    uint32_t cell;
    uint64_t sn0, swaps;
} xs9u6_ctx_t;

static int
xs9_sn0_session(const lgs_session_t *S)
{
    xs9u6_ctx_t *ctx = (xs9u6_ctx_t *)S->ctx;
    xs_run_t *X = ctx->X;
    const lgm4_cell_t *c = &lgm4_cell[ctx->cell];
    xs_fix_list_t *C = (xs_fix_list_t *)calloc(1, sizeof(xs_fix_list_t));
    test_assert(C != NULL);
    C->part = "xs9";
    C->n = c->n;
    C->k = c->k;
    C->q = c->q;
    C->nnode = c->nnode;
    C->rec = &lgm4_node[c->node];
    C->tbx = true;
    xs_fix_build_checked(X, C);
    const LIMDD_LIM lam = glimdd_lim_scalar(xs_wgt(2, 1));
    for (uint32_t i = 0; i < C->nnode; i++) {
        if (!C->built[i]) continue;
        const LIMDD_TARG t = C->t[i];
        const uint32_t var = limdd_node_var(t);
        for (uint32_t l = 0; l <= var; l += var > 0 ? var : 1) {
            snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) lgm4_node record %u (var %u) read at level %u", c->n, c->k, c->q, i, var, l);
            const LIMDD e = limdd_bundle(lam, t);
            size_t b0 = 0, l0 = 0, s0 = 0, b1 = 0, l1 = 0, s1 = 0;
            const uint64_t d0 = XS_OWN3(snf_nodigit), n0 = XS_OWN(nodestab_x);
            glimdd_table_counts(&b0, &l0, &s0);
            const LIMDD r = glimdd_edge_canonical(l, e);
            glimdd_table_counts(&b1, &l1, &s1);
            const uint64_t d1 = XS_OWN3(snf_nodigit), n1 = XS_OWN(nodestab_x);
            xs_check(X, r == e, "SN changed a root label without digits or X-part");
            xs_check(X, d1 == d0 + 1, "snf_nodigit did not move by one (SN0)");
            xs_check(X, n1 == n0 && b1 == b0 && l1 == l0 && s1 == s0, "SN0 computed a store or made a cell");
            ctx->sn0++;
            if (var == 0) break;
        }
    }
    free(C);
    return 0;
}

static int
xs9_swap_session(const lgs_session_t *S)
{
    xs9u6_ctx_t *ctx = (xs9u6_ctx_t *)S->ctx;
    xs_run_t *X = ctx->X;
    snprintf(X->where, sizeof(X->where), "(%u,%u,%u,X) the swap row, seed %" PRIu64, S->n, S->k, S->q, S->seed);
    const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
    const LIMDD_TARG ta = limdd_makenode_flags(2, one, zero, glimdd_tflags(2, one, zero));
    const LIMDD la = limdd_bundle(LIMDD_LIM_IDENTITY, ta);
    const LIMDD_TARG tb = limdd_makenode_flags(1, la, zero, glimdd_tflags(1, la, zero));
    xs_check(X, ta < tb, "the node made first does not have the lower index on a fresh table");
    X->rng = S->seed;
    const LIMDD_LIM A = xs8_label(1, &X->rng), B = xs8_label(1, &X->rng);
    const uint64_t sw0 = XS_OWN(swap), m0 = XS_OWN(r4x_miss), nd0 = XS_OWN3(node);
    const LIMDD e = glimdd_makeedge(0, limdd_bundle(A, tb), limdd_bundle(B, ta));
    const uint64_t sw1 = XS_OWN(swap), m1 = XS_OWN(r4x_miss), nd1 = XS_OWN3(node);
    xs_check(X, sw1 == sw0 + 1, "a MakeEdge whose high target precedes its low one did not swap once");
    xs_check(X, m1 == m0 + 1, "the swapped MakeEdge ran R4X other than once on cold caches");
    xs_check(X, nd1 == nd0 + 1 && !limdd_edge_is_zero(e) && limdd_node_var(limdd_target(e)) == 0, "the call did not end in a node at var 0");
    xs_check(X, !limdd_edge_is_zero(e) && limdd_target(limdd_node_low(limdd_target(e))) == ta, "the node's low child is not the one made first");
    ctx->swaps++;
    return 0;
}

static int
xs9_u6(void)
{
    xs_run_t X;
    memset(&X, 0, sizeof(X));
    X.part = "xs9";
    xs9u6_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.X = &X;
    uint64_t checks = 0, fails = 0;
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        if (lgm4_cell[c].nnode == 0) continue;
        ctx.cell = c;
        const lgm4_cell_t *cl = &lgm4_cell[c];
        lgs_session_t S = lgs_session_of(cl->n, cl->k, cl->q, 8 % cl->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs9_sn0_session);
        S.x = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) return 1;
    }
    static const xs_cell_t sc[] = { { 3, 0, 4 }, { 3, 1, 2 }, { 3, 0, 2 }, { 3, 2, 8 }, { 3, 0, 1 }, { 3, 1, 3 } };
    for (uint32_t c = 0; c < sizeof(sc) / sizeof(sc[0]); c++)
        for (uint32_t r = 0; r < 4; r++) {
            lgs_session_t S = lgs_session_of(sc[c].n, sc[c].k, sc[c].q, 8 % sc[c].q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs9_swap_session);
            S.x = true;
            S.workers = 1;
            S.ctx = &ctx;
            S.seed = xs23_seed + 97 * c + r;
            if (lgs_session_run(&S)) return 1;
        }
    char line[600];
    snprintf(line, sizeof(line),
             "xs9: design 7.8's SN0 row on %" PRIu64 " root edges (lambda, t) of the cells' lists, read at the node's level and at 0:"
             " the edge returned, snf_nodigit moved by one, nodestab_x and the tables unmoved; the swap row in %" PRIu64 " fresh sessions"
             " of one worker: one MakeEdge with the high target first by index swaps once and runs R4X once",
             ctx.sn0, ctx.swaps);
    xs_line(&X, &checks, &fails, line);
    test_assert(ctx.sn0 > 0 && ctx.swaps > 0);
    test_assert(X.fails == 0);
    return 0;
}

/*
 * design 7.8's lift row (step U8; D199 and D209 had left it to a later step): in a fresh session at k = 0, one worker, the
 * leaf's trivial group lifted by ST2X one level at a time from level n down to level 0. Each lift makes exactly one root
 * cell and one list cell in the stab table (the fibre element of X_level at the head of the fibre list, whose tail is the
 * list of the store it lifts, and the rows, none here, shared) and one body cell (the X cell of X_level), moves lift_x on
 * this worker's block by one and the LIM table not at all; the store it gives has no rows and the t = n - level fibres
 * X_level, ..., X_(n - 1), each its own element (lem:tlift). A second lift of the same store finds the handle again and
 * makes no cell (lift_x moves by at most one, as STABEXT is a lossy cache, D165). Then the stores of the nodes of every
 * fixture list at k = 0 (built as 7.11 rule 1 says), most of them with rows, lifted the same way from each node's var down
 * to level 0: at k = 0 a lift keeps the rows, so the lifted store has the same row list (the same word0) and X_level's
 * fibre element at the head of its fibre list, whose tail is the fibre list of the store it lifts, and t one more. So a
 * lift makes at most one root cell, one list cell and one body cell, each of which another store's lift may have made
 * already (stores and lifts share cells), the LIM table not at all, and moves lift_x by at most one, and by one where it
 * made a cell; over the part some lift of a store with rows makes both stab cells.
 */
typedef struct {
    xs_run_t *X;
    uint64_t lifts;
    uint32_t cell;
    uint64_t node_lifts, row_lifts, row_new;
} xs9lift_ctx_t;

static int
xs9_lift_session(const lgs_session_t *S)
{
    xs9lift_ctx_t *ctx = (xs9lift_ctx_t *)S->ctx;
    xs_run_t *X = ctx->X;
    test_assert(glimdd_session.x && S->k == 0);
    uint64_t h = GLIMDD_STAB_TRIVIAL;
    for (uint32_t l = S->n; l-- > 0;) {
        snprintf(X->where, sizeof(X->where), "(%u,0,%u,X) the lift row, the lift to level %u", S->n, S->q, l);
        size_t b0 = 0, l0 = 0, s0 = 0, b1 = 0, l1 = 0, s1 = 0, b2 = 0, l2 = 0, s2 = 0;
        const uint64_t c0 = XS_OWN(lift_x);
        glimdd_table_counts(&b0, &l0, &s0);
        const uint64_t g = glimdd_stab_lift1_x(h, l);
        glimdd_table_counts(&b1, &l1, &s1);
        const uint64_t c1 = XS_OWN(lift_x);
        xs_check(X, s1 == s0 + 2 && b1 == b0 + 1 && l1 == l0, "a lift at k = 0 did not make one root cell, one list cell and one body cell");
        xs_check(X, c1 == c0 + 1, "lift_x did not move by one");
        const glimdd_frame_t f = glimdd_scratch_open();
        const glimdd_xdata_t D = glimdd_xdata_load(g, l);
        bool form = D.L.nrows == 0 && D.t == S->n - l;
        for (uint32_t i = 0; form && i < D.t; i++) {
            glimdd_xmask_t want;
            memset(&want, 0, sizeof(want));
            glimdd_xmask_flip(&want, l + i);
            form = glimdd_xmask_cmp(&D.R[i], &want) == 0 && glimdd_xmask_cmp(&D.th[i].x, &want) == 0 && D.th[i].p == 0;
            for (uint32_t c = 0; form && c < glimdd_level_M(l); c++) form = D.th[i].d[c] == 0;
        }
        glimdd_scratch_close(f);
        xs_check(X, form, "the lifted store is not <X_level, ..., X_(n - 1)> with no rows");
        const uint64_t g2 = glimdd_stab_lift1_x(h, l);
        glimdd_table_counts(&b2, &l2, &s2);
        xs_check(X, g2 == g && s2 == s1 && b2 == b1 && l2 == l1 && XS_OWN(lift_x) <= c1 + 1, "a second lift of the same store made a cell or another handle");
        h = g;
        ctx->lifts++;
    }
    return 0;
}

/* The lift row on the stores of a fixture list's nodes at k = 0, each lifted level by level from its var down to 0. */
static int
xs9_lift_rows_session(const lgs_session_t *S)
{
    xs9lift_ctx_t *ctx = (xs9lift_ctx_t *)S->ctx;
    xs_run_t *X = ctx->X;
    const lgm4_cell_t *c = &lgm4_cell[ctx->cell];
    test_assert(glimdd_session.x && S->k == 0 && c->k == 0 && c->nnode <= XS_FIX_MAX_NODES);
    xs_fix_list_t *C = (xs_fix_list_t *)calloc(1, sizeof(xs_fix_list_t));
    test_assert(C != NULL);
    C->part = "xs9";
    C->n = c->n;
    C->k = c->k;
    C->q = c->q;
    C->nnode = c->nnode;
    C->rec = &lgm4_node[c->node];
    xs_fix_build_checked(X, C);
    for (uint32_t i = 0; i < C->nnode; i++) {
        if (!C->built[i]) continue;
        const uint32_t var = limdd_node_var(C->t[i]);
        uint64_t h = glimdd_node_stab(C->t[i]);
        for (uint32_t l = var; l-- > 0;) {
            snprintf(X->where, sizeof(X->where), "(%u,0,%u,X) the lift row, node record %u (var %u) lifted to level %u", c->n, c->q, i, var, l);
            uint64_t h0 = 0, h1 = 0, g0 = 0, g1 = 0, f0 = 0, f1 = 0;
            if (h != GLIMDD_STAB_TRIVIAL) glimdd_stab_cell(h, &h0, &h1);
            size_t b0 = 0, l0 = 0, s0 = 0, b1 = 0, l1 = 0, s1 = 0;
            const uint64_t c0 = XS_OWN(lift_x);
            glimdd_table_counts(&b0, &l0, &s0);
            const uint64_t g = glimdd_stab_lift1_x(h, l);
            glimdd_table_counts(&b1, &l1, &s1);
            const uint64_t c1 = XS_OWN(lift_x);
            const bool made = s1 != s0 || b1 != b0;
            xs_check(X, s1 <= s0 + 2 && b1 <= b0 + 1 && l1 == l0, "a lift at k = 0 made more than one root cell, one list cell and one body cell, or a label");
            xs_check(X, c1 <= c0 + 1 && (!made || c1 == c0 + 1), "lift_x moved by more than one, or not at all where the lift made a cell");
            bool form = g > GLIMDD_STAB_TRIVIAL;
            if (form) {
                glimdd_stab_cell(g, &g0, &g1);
                glimdd_stab_cell(g1 & GLIMDD_INDEX_MASK, &f0, &f1);
                form = g0 == h0 && ((g1 >> 55) & 0xff) == l && ((g1 >> 47) & 0xff) == ((h1 >> 47) & 0xff) + 1 &&
                       (g1 & GLIMDD_INDEX_MASK) != 0 && f1 == (h1 & GLIMDD_INDEX_MASK);
            }
            if (form) {
                const glimdd_frame_t f = glimdd_scratch_open();
                const glimdd_xdata_t D = glimdd_xdata_load(g, l);
                glimdd_xmask_t want;
                memset(&want, 0, sizeof(want));
                glimdd_xmask_flip(&want, l);
                form = D.t > 0 && glimdd_xmask_cmp(&D.R[0], &want) == 0 && glimdd_xmask_cmp(&D.th[0].x, &want) == 0 && D.th[0].p == 0;
                for (uint32_t m = 0; form && m < glimdd_level_M(l); m++) form = D.th[0].d[m] == 0;
                glimdd_scratch_close(f);
            }
            xs_check(X, form, "the lift does not share the store's row list, or its fibre list is not X_level over the store's");
            ctx->node_lifts++;
            if ((h0 >> 40) > 0) {
                ctx->row_lifts++;
                if (s1 == s0 + 2) ctx->row_new++;
            }
            h = g;
        }
    }
    free(C);
    return 0;
}

static int
xs9_lift(void)
{
    xs_run_t X;
    memset(&X, 0, sizeof(X));
    X.part = "xs9";
    xs9lift_ctx_t ctx = { &X, 0, 0, 0, 0, 0 };
    uint64_t checks = 0, fails = 0;
    /* q = 2 exact and q = 3 on floats; at two words a session whose levels lie on both sides of qubit 64 too. */
    static const xs_cell_t lc[] = { { 8, 0, 2 }, { 8, 0, 3 }, { 70, 0, 2 } };
    uint32_t sessions = 0;
    for (uint32_t c = 0; c < sizeof(lc) / sizeof(lc[0]); c++) {
        if (lc[c].n > 64 * LIMDD_PAULI_WORDS) continue;
        lgs_session_t S = lgs_session_of(lc[c].n, lc[c].k, lc[c].q, 8 % lc[c].q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs9_lift_session);
        S.x = true;
        S.workers = 1;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) return 1;
        sessions++;
    }
    uint32_t cells = 0;
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        const lgm4_cell_t *cl = &lgm4_cell[c];
        if (cl->k != 0 || cl->nnode == 0) continue;
        ctx.cell = c;
        lgs_session_t S = lgs_session_of(cl->n, 0, cl->q, 8 % cl->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs9_lift_rows_session);
        S.x = true;
        S.workers = 1;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs9: the lift row on fixture cell (%u,0,%u,X) failed\n", cl->n, cl->q);
            return 1;
        }
        cells++;
    }
    char line[800];
    snprintf(line, sizeof(line),
             "xs9: design 7.8's lift row in %u fresh sessions of one worker at k = 0: %" PRIu64 " lifts by ST2X from the leaf's trivial group"
             " level by level, each one root cell, one list cell and one body cell, lift_x moved by one, the store <X_level, ...,"
             " X_(n - 1)>; a second lift of each the same handle and no cell. In %u more, the k = 0 fixture lists: %" PRIu64 " lifts of"
             " their nodes' stores level by level (%" PRIu64 " of stores with rows, %" PRIu64 " of those making both stab cells), each at"
             " most one root cell, one list cell and one body cell, the rows shared and X_level over the store's fibre list",
             sessions, ctx.lifts, cells, ctx.node_lifts, ctx.row_lifts, ctx.row_new);
    xs_line(&X, &checks, &fails, line);
    test_assert(ctx.lifts > 0 && ctx.row_lifts > 0 && ctx.row_new > 0);
    test_assert(X.fails == 0);
    return 0;
}

static int
xs9(void)
{
    xs_run_t X;
    memset(&X, 0, sizeof(X));
    X.part = "xs9";
    xs9_count_t K;
    memset(&K, 0, sizeof(K));
    xs9_ctx_t ctx = { &X, &K, 0 };
    uint64_t checks = 0, fails = 0;
    for (uint32_t c = 0; c < LGM4_N_CELL; c++) {
        if (lgm4_cell[c].nnode == 0) continue;
        K.cells++;
        ctx.cell = c;
        const lgm4_cell_t *cl = &lgm4_cell[c];
        lgs_session_t S = lgs_session_of(cl->n, cl->k, cl->q, 8 % cl->q == 0 ? QISQ2_MAP : COMP_HASHMAP, xs9_session);
        S.x = true;
        S.ctx = &ctx;
        if (lgs_session_run(&S)) {
            fprintf(stderr, "xs9: fixture cell (%u,%u,%u,X) failed\n", cl->n, cl->k, cl->q);
            return 1;
        }
    }
    char line[600];
    snprintf(line, sizeof(line),
             "xs9: the flag row of design 7.8 on %" PRIu64 " nodes with KT_0 and rho of %" PRIu64 " cells' lists: read at their"
             " own level, the trivial group with nodestab_x and the three tables' counts unmoved and flag_trivial_x moved by"
             " one; %" PRIu64 " of them read one level up, not trivial (ST2X). The SN0 and swap rows follow (U6), then the lift row (U8)",
             K.flagged, K.cells, K.lifted);
    xs_line(&X, &checks, &fails, line);
    test_assert(K.flagged > 0 && K.lifted > 0);
    test_assert(X.fails == 0);
    if (xs9_u6()) return 1;
    return xs9_lift();
}

/* --- XS10: the refusals lifted ---------------------------------------------------------------------- */

#if defined(__SANITIZE_ADDRESS__)
#define XS_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define XS_ASAN 1
#endif
#endif

#ifdef XS_ASAN
/*
 * A child that fails leaves its session behind, held by its threads, which LeakSanitizer may not find in a forked child
 * and so report as a leak: such a child ends here, before LeakSanitizer's own exit handler runs. A child that passes
 * ends by _exit(0) and runs no handler.
 */
static void
xs10_child_leave(void)
{
    _exit(1);
}
#endif

/* What the last child wrote on stderr. */
static char xs10_said[4096];

/*
 * Runs body(arg) in a forked child with its stderr in a pipe, from main with Lace stopped, so that the fork copies one
 * thread (D112): the child must exit 0 and write nothing.
 */
static int
xs10_fork(void (*body)(const void *), const void *arg, const char *what)
{
    int fd[2] = { -1, -1 };
    test_assert(pipe(fd) == 0);
    fflush(stdout);
    fflush(stderr);
    const pid_t pid = fork();
    test_assert(pid >= 0);
    if (pid == 0) {
        close(fd[0]);
        if (dup2(fd[1], 2) < 0) _exit(2);
#ifdef XS_ASAN
        if (atexit(xs10_child_leave) != 0) _exit(2);
#endif
        body(arg);
        _exit(0);
    }
    close(fd[1]);
    size_t len = 0;
    for (;;) {
        const ssize_t r = read(fd[0], xs10_said + len, sizeof(xs10_said) - 1 - len);
        if (r <= 0) break;
        len += (size_t)r;
    }
    xs10_said[len] = '\0';
    close(fd[0]);
    int st = 0;
    test_assert(waitpid(pid, &st, 0) == pid);
    if (!WIFEXITED(st) || WEXITSTATUS(st) != 0 || len != 0) {
        fprintf(stderr, "xs10: %s: wanted exit status 0 and nothing said; wait status %d, it said:\n%s\n", what, st, xs10_said);
        return 1;
    }
    return 0;
}

/* A child's call: glimdd_node_stab or glimdd_stab_at at level 0, on the leaf or on the node |0> at var 1, made by hand. */
typedef struct {
    bool node, at;
} xs10_case_t;

/*
 * In a session (2,0,2,X): the call comes back with the store of design fix/logs/probe_ca13.log, by handle against the
 * store written out here and the brute-force store of the state it reads: glimdd_node_stab of the leaf the trivial group;
 * glimdd_stab_at(0, leaf) <X_0, X_1>, the store of |+>|+>; glimdd_node_stab of |0> at var 1 L = <Z_1> with no X-part;
 * glimdd_stab_at(0, |0>) L = <Z_1> and R = {X_0}, the store of |+>|0>.
 */
static int
xs10_session(const lgs_session_t *S)
{
    const xs10_case_t *c = (const xs10_case_t *)S->ctx;
    test_assert(glimdd_session.x && S->n == 2 && S->k == 0 && S->q == 2);
    LIMDD_TARG t = LIMDD_TERMINAL;
    if (c->node) {
        const LIMDD one = limdd_one_edge(), zero = limdd_zero_edge();
        t = limdd_makenode_flags(1, one, zero, glimdd_tflags(1, one, zero));
    }
    const uint32_t level = c->at ? 0 : limdd_level(t);
    const uint64_t h = c->at ? glimdd_stab_at(0, t) : glimdd_node_stab(t);
    xs_lit_store_t L;
    memset(&L, 0, sizeof(L));
    if (c->node) {
        L.nrows = 1;
        L.rows[0][c->at ? 1 : 0] = 1;
    }
    if (c->at) {
        L.t = c->node ? 1 : 2;
        L.fx[0] = 0x1;
        L.fx[1] = 0x2;
    }
    if (level < 2) {
        uint64_t hl = 0, hb = 0;
        lgo_group_t G;
        lgo_group_init(&G, (int)(2 - level), 0, 2, true);
        lgo_cx v[4] = { { 1.0, 0.0 }, { 1.0, 0.0 }, { 1.0, 0.0 }, { 1.0, 0.0 } };
        if (c->node) {
            v[1] = lgo_c(0.0, 0.0);
            if (level == 0) v[3] = lgo_c(0.0, 0.0);
        }
        test_assert(xs_lit_store(level, &L, &hl) == 0 && lgo4_store(&G, level, v, &hb) == 0);
        test_assert(h == hl && h == hb);
    } else {
        test_assert(h == GLIMDD_STAB_TRIVIAL);
    }
    return 0;
}

static void
xs10_child(const void *arg)
{
    xs10_case_t c = *(const xs10_case_t *)arg;
    lgs_session_t S = lgs_session_of(2, 0, 2, QISQ2_MAP, xs10_session);
    S.x = true;
    S.workers = 1;
    S.ctx = &c;
    if (lgs_session_run(&S) != 0) _exit(2);
}

/*
 * design 7.1 XS10, the inversion of milestone M3's CA13 rows of ST1 and ST3: in forked children with Lace stopped,
 * glimdd_node_stab and glimdd_stab_at in a session with X, on the leaf and on a node, come back with exit status 0, say
 * nothing, and give the stores of the probe; a refusal left in place fails here.
 */
static int
xs10(void)
{
    uint32_t children = 0;
    for (int at = 0; at < 2; at++) {
        for (int node = 0; node < 2; node++) {
            const xs10_case_t c = { node != 0, at != 0 };
            char what[128];
            snprintf(what, sizeof(what), "%s on %s with X", at ? "glimdd_stab_at" : "glimdd_node_stab", node ? "a node" : "the leaf");
            if (xs10_fork(xs10_child, &c, what)) return 1;
            children++;
        }
    }
    printf("xs10: %u children with X: glimdd_node_stab and glimdd_stab_at, on the leaf and on the node |0>, come back, exit 0"
           " and silent, with the probe's stores: the leaf's 1 at its level and <X_0, X_1> at level 0, |0>'s <Z_1> at its level"
           " and <Z_1> with R = {X_0} at level 0\n",
           children);
    return 0;
}

/* --- XS11: a high scalar just past the band -------------------------------------------------------- */

/*
 * The two runs of R4X agree on floats to more than one band of glimdd_wgt_cmp, so the high label's scalar may lie past
 * the band of glimdd_wgt_phase_digit, where NodeStab used to stop the run. Four weights, interned in this order, give
 * such a node at (0,2,X): MakeEdge keeps E1 as the high scalar, between one and two bands from 1. Its store is that of
 * |+00>.
 */
static int
xs11_session(const lgs_session_t *S)
{
    test_assert(glimdd_session.x && S->n == 3);
    const bool z[3] = { false, false, false };
    LIMDD lo, hi;
    glimdd_cofactors(glimdd_basis_state(z), 0, &lo, &hi);

    const EVBDD_WGT E2 = complex_lookup(0.99999999993644739, -2.1930824747325164e-17);
    const EVBDD_WGT E3 = complex_lookup(1 + 6.36e-11, 5e-13);
    const EVBDD_WGT E1 = complex_lookup(0.99999999993568989, -9.1467803745266832e-13);
    const EVBDD_WGT E4 = complex_lookup(1 - 6.465e-11, 5e-13);
    test_assert(E1 != E2 && E4 != E1 && E4 != E2 && E3 != E1);
    const complex_t c = weight_as_complex(E1);
    const double off = fabs(hypot((double)c.r, (double)c.i) - 1.0), band = limdd_lim_float_tol();
    test_assert(off > band && off < 2.0 * band);

    const LIMDD_TARG t = limdd_target(glimdd_makeedge(0, lo, glimdd_scale(lo, E4)));
    test_assert(limdd_level(t) == 0);
    test_assert(glimdd_lim_weight(limdd_label(limdd_node_high(t))) == E1);
    const uint64_t h = glimdd_stab_at(0, t);
    const uint64_t plus = glimdd_stab_at(0, limdd_target(glimdd_makeedge(0, lo, lo)));
    test_assert(h == plus && h != GLIMDD_STAB_TRIVIAL);
    printf("xs11: a high scalar %.3f bands from 1: NodeStab gives the store of |+00>\n", off / band);
    return 0;
}

static int
xs11(void)
{
    lgs_session_t S = lgs_session_of(3, 0, 2, COMP_HASHMAP, xs11_session);
    S.x = true;
    S.l2 = true;
    return lgs_session_run(&S);
}

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_xstab")) return 1;
    printf("test_limdd_gen_xstab: parts XS0 to XS10 of design 7.1, steps U0 to U6, and XS11\n");
    if (lgs_part("xs0") && xs0()) return 1;
    if (lgs_part("xs1") && xs1()) return 1;
    if (lgs_part("xs2") && xs2()) return 1;
    if (lgs_part("xs3") && xs3()) return 1;
    if (lgs_part("xs4") && xs4()) return 1;
    if (lgs_part("xs5") && xs5()) return 1;
    if (lgs_part("xs6") && xs6()) return 1;
    if (lgs_part("xs7") && xs7()) return 1;
    if (lgs_part("xs8") && xs8()) return 1;
    if (lgs_part("xs9") && xs9()) return 1;
    if (lgs_part("xs10") && xs10()) return 1;
    if (lgs_part("xs11") && xs11()) return 1;
    return 0;
}
