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
 * Heap accounting of the Pauli table.
 *
 * Above one word per component (LIMDD_PAULI_WORDS > 1) a Pauli word does not
 * fit in its bucket, and the table keeps a copy on the heap: llmsset's create
 * hook makes it and its destroy hook frees it. llmsset calls the destroy hook
 * only where it is told to, so a collection that does not tell it keeps every
 * word it sweeps, and the next occupant of the bucket overwrites the last
 * pointer to it. Nothing ever reads such a word again, so no other test can
 * notice; the run only grows.
 *
 * limdd_pauli_heap_count counts the copies where the hooks make and free them.
 * Every word the table holds has one and every other copy has been freed
 * exactly when, after a collection, the count equals the table's occupancy,
 * and after limdd_nodes_quit, 0. Garbage words are interned twice over by
 * workers running at once, so lookups that lose their race make and free a
 * copy too. Diagrams on every qubit are kept across the collections, so the
 * words that live nodes and their groups reach must survive; they are read
 * back after each collection, and again once the next round has allocated
 * over the freed copies.
 *
 * At one word the table holds no heap copies and the count stays 0, and the
 * collections run all the same.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan.h>

#include "qsylvan_limdd_gc.h"
#include "sylvan_edge_weights_complex.h"
#include "test_assert.h"

/* Every qubit a word can name, so at two words every label crosses qubit 64. */
#define NQUBITS  LIMDD_MAX_QUBITS
#define NWORDS   20000u   /* garbage words per round */
#define NCHAIN   4        /* diagrams kept across each collection ... */
#define NLABEL   64       /* ... and bare labels */
#define NROUNDS  6

static uint64_t
mix(uint64_t x)
{
    x += UINT64_C(0x9E3779B97F4A7C15);
    x = (x ^ (x >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    x = (x ^ (x >> 27)) * UINT64_C(0x94D049BB133111EB);
    return x ^ (x >> 31);
}

/* Word number i: a random I, X, Y or Z on every qubit. */
static limdd_pauli_t
word(uint64_t i)
{
    limdd_pauli_t p = limdd_pauli_identity();
    for (unsigned k = 0; k < LIMDD_PAULI_WORDS; k++) {
        p.x[k] = mix(2 * (i * LIMDD_PAULI_WORDS + k));
        p.z[k] = mix(2 * (i * LIMDD_PAULI_WORDS + k) + 1);
    }
    return p;
}

/* `p` on the qubits below `var` only, the support of an edge read at var+1. */
static limdd_pauli_t
below(limdd_pauli_t p, uint32_t var)
{
    for (unsigned k = 0; k < LIMDD_PAULI_WORDS; k++) {
        const uint32_t lo = 64 * k;
        uint64_t keep;
        if (lo + 63 <= var) keep = 0;
        else if (lo > var) keep = ~UINT64_C(0);
        else keep = ~UINT64_C(0) << (var - lo + 1);
        p.x[k] &= keep;
        p.z[k] &= keep;
    }
    return p;
}

static uint64_t
word_hash(uint64_t h, limdd_pauli_t p)
{
    for (unsigned k = 0; k < LIMDD_PAULI_WORDS; k++) h = mix(mix(h ^ p.x[k]) ^ p.z[k]);
    return h;
}

/* What a kept root says: its labels' words and its nodes' levels. Edges here
 * are chains, both branches of every node pointing at one target. */
static uint64_t
fingerprint(LIMDD e)
{
    uint64_t h = word_hash(0, limdd_lim_pauli(limdd_label(e)));
    for (LIMDD_TARG t = limdd_target(e); t != LIMDD_TERMINAL; t = limdd_target(limdd_node_low(t))) {
        h = mix(h ^ limdd_node_var(t));
        h = word_hash(h, limdd_lim_pauli(limdd_label(limdd_node_high(t))));
    }
    return h;
}

static EVBDD_WGT
some_weight(uint64_t r)
{
    if ((r & 7) < 4) return limdd_wgt_i_pow((unsigned)(r & 3));
    return complex_lookup((r & 1) ? 0.5 : 2.0, (r & 2) ? 0.25 : -1.5);
}

/* A diagram on every qubit, level by level from the bottom: |0>e + |1>(w P)e,
 * with P a random word on the qubits below the level. */
static LIMDD
chain(uint64_t seed)
{
    LIMDD e = limdd_one_edge();
    for (uint32_t v = NQUBITS; v-- > 0;) {
        const uint64_t r = mix(seed ^ ((uint64_t)v << 32));
        const LIMDD_LIM p = limdd_lim_make(below(word(r), v), some_weight(r >> 8));
        const LIMDD high = limdd_bundle(limdd_lim_mul(p, limdd_label(e)), limdd_target(e));
        e = limdd_makeedge(v, e, high);
    }
    return e;
}

/* Words first..first+count-1, as labels nothing refers to. */
VOID_TASK_2(intern_words, uint64_t, first, uint64_t, count)
{
    if (count > 256) {
        SPAWN(intern_words, first, count / 2);
        CALL(intern_words, first + count / 2, count - count / 2);
        SYNC(intern_words);
        return;
    }
    for (uint64_t i = first; i < first + count; i++)
        (void)limdd_lim_make(word(i), some_weight(i));
}

/* The copies the table should hold: one per word above one word, none at one. */
static size_t
heap_expected(void)
{
    return LIMDD_PAULI_WORDS > 1 ? limdd_pauli_table_count() : 0;
}

static LIMDD    kept[NCHAIN + NLABEL];
static uint64_t kept_fp[NCHAIN + NLABEL];

static int
check_kept(const char *when)
{
    for (int i = 0; i < NCHAIN + NLABEL; i++) {
        if (fingerprint(kept[i]) != kept_fp[i]) {
            fprintf(stderr, "kept root %d reads back differently %s\n", i, when);
            return 1;
        }
    }
    return 0;
}

/* Refills half the kept roots, the even ones in even rounds and the odd ones
 * in odd rounds, so each collection also sweeps what the last one kept. */
static void
refill(int round, uint64_t seed)
{
    for (int i = round & 1; i < NCHAIN + NLABEL; i += 2) {
        const uint64_t r = mix(seed + (uint64_t)i);
        kept[i] = i < NCHAIN ? chain(r)
            : limdd_bundle(limdd_lim_make(word(r), some_weight(r >> 8)), LIMDD_TERMINAL);
        kept_fp[i] = fingerprint(kept[i]);
    }
}

/* `nrounds` rounds; then, if `collect_last`, a collection with no roots before
 * quitting, else quitting with everything the last round kept still there. */
TASK_2(int, session, int, nrounds, int, collect_last)
{
    limdd_nodes_init(NQUBITS, 1LL << 16, 1LL << 17, 1LL << 17, 1LL << 18);
    test_assert(limdd_pauli_heap_count() == heap_expected());

    for (int i = 0; i < NCHAIN + NLABEL; i++) {
        kept[i] = limdd_one_edge();
        limdd_protect(&kept[i]);
    }
    refill(0, 1);
    refill(1, 2);

    uint64_t base = 1u << 20;
    for (int round = 0; round < nrounds; round++) {
        /* Twice over at once: of two workers interning one word, the one that
         * loses the race for its bucket frees the copy it made. */
        SPAWN(intern_words, base, NWORDS);
        CALL(intern_words, base, NWORDS);
        SYNC(intern_words);
        base += NWORDS;

        /* What the last collection kept, now that the garbage has been
         * allocated over whatever it freed. */
        if (check_kept("after allocating over a collection")) return 1;
        refill(round, base);

        const size_t before = limdd_pauli_table_count();
        test_assert(before >= NWORDS);
        CALL(limdd_gc);
        const size_t after = limdd_pauli_table_count();
        const size_t heap = limdd_pauli_heap_count();
        printf("  round %d: %zu Pauli words -> %zu, %zu on the heap\n", round, before, after, heap);
        if (heap != heap_expected()) {
            fprintf(stderr, "after a collection the table holds %zu words and %zu heap "
                            "copies; it should hold %zu\n", after, heap, heap_expected());
            return 1;
        }
        test_assert(after + NWORDS <= before);   /* the garbage was swept */
        if (check_kept("after a collection")) return 1;
    }

    for (int i = 0; i < NCHAIN + NLABEL; i++) limdd_unprotect(&kept[i]);
    if (collect_last) {
        CALL(limdd_gc);
        /* The identity word alone, which the identity and the zero LIM share. */
        test_assert(limdd_pauli_table_count() == 1);
        test_assert(limdd_pauli_heap_count() == heap_expected());
    } else {
        /* Words that are live, and garbage that no collection has swept. */
        CALL(intern_words, base, NWORDS);
        printf("  quitting with %zu Pauli words, %zu on the heap\n",
               limdd_pauli_table_count(), limdd_pauli_heap_count());
        test_assert(limdd_pauli_heap_count() == heap_expected());
    }

    limdd_nodes_quit();
    if (limdd_pauli_heap_count() != 0) {
        fprintf(stderr, "limdd_nodes_quit left %zu Pauli copies on the heap\n",
                limdd_pauli_heap_count());
        return 1;
    }
    return 0;
}

int
main(void)
{
    printf("%u Pauli word%s per component, %d qubits: the table keeps %s\n",
           LIMDD_PAULI_WORDS, LIMDD_PAULI_WORDS == 1 ? "" : "s", NQUBITS,
           LIMDD_PAULI_WORDS > 1 ? "its words on the heap" : "no heap copies");

    lace_start(4, 0);
    sylvan_set_sizes(1LL << 16, 1LL << 16, 1LL << 16, 1LL << 16);
    sylvan_init_package();
    sylvan_init_edge_weights(1LL << 18, 1LL << 18, 1e-14, WGT_COMPLEX_128, COMP_HASHMAP);

    /* Two sessions, as a program that opens several does (test_bqd one per
     * label family). The first ends as a simulator does, with its state
     * still live; the second starts from what the first left. */
    int res = RUN(session, 2, 0);
    if (res == 0) res = RUN(session, NROUNDS, 1);
    if (res == 0) printf("heap copies match the table after every collection, none after quit: ok\n");

    sylvan_edge_weights_free();
    sylvan_quit();
    lace_stop();
    return res;
}
