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
#include <stdlib.h>
#include <string.h>

#include <sylvan_int.h>

#include "qsylvan_limdd_lim.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

/*
 * Written once by limdd_lims_init and only read afterwards. Read-only shared
 * data cannot be false-shared: a line nobody writes is never invalidated.
 */
static llmsset_t pauli_table = NULL;
static llmsset_t lim_table   = NULL;
static size_t    lim_nqubits = 0;
/* Set by limdd_lims_init, read-only after: see limdd_lim_float_tol. */
static double    lim_float_tol = 0.0;
static double    lim_float_tol_abs = 0.0;

/*
 * The generation of the LIM indices: moved on whenever an index may come to
 * mean another LIM, which is at every collection, where a swept bucket is
 * handed out again and the weights a LIM holds may be renumbered, and at every
 * new pair of tables. A memo of interned LIMs kept outside the table is
 * valid for one generation (the BQD's, in qsylvan_bqd.c). Moved on by the
 * collector and the session start for the labels of every group
 * (limdd_lim_next_generation), and again here for the Pauli tables' own
 * callers, such as a test that collects by hand; a second move changes
 * nothing, since only equality is asked. Written only while no operation runs,
 * so a reader never sees it change under it.
 */
static _Atomic(uint64_t) lim_generation = 1;

/**
 * i^0, i^1, i^2, i^3 as edge weights.
 *
 * Multiplying two Pauli words produces a factor of i^k, and that factor is
 * folded into the scalar rather than stored alongside the word. Interning the
 * four powers once turns that fold into a single table multiply.
 */
static EVBDD_WGT i_pow[4];

static void
die(const char *what, llmsset_t dbs)
{
    fprintf(stderr, "sylvan: LIMDD %s table is full (%llu of %llu buckets used)\n",
            what, (unsigned long long)llmsset_count_marked(dbs),
            (unsigned long long)dbs->table_size);
    exit(1);
}

size_t
limdd_lims_nqubits(void)
{
    return lim_nqubits;
}

double
limdd_lim_float_tol(void)
{
    return lim_float_tol;
}

double
limdd_lim_float_tol_abs(void)
{
    return lim_float_tol_abs;
}

void
limdd_lim_float_tol_init(void)
{
    /* The merging rule is fixed before the weight table exists, which is
     * before this, so it cannot change under the canonical form. */
    lim_float_tol = LIMDD_FLOAT_DECIDE_FACTOR * sylvan_edge_weights_merge_tolerance();
    if (lim_float_tol > LIMDD_FLOAT_DECIDE_MAX) lim_float_tol = LIMDD_FLOAT_DECIDE_MAX;
    /* Under the absolute rule the residues are absolute too: a weight within
     * --tol of 0 in a component is merged there, whatever its size. */
    lim_float_tol_abs = sylvan_edge_weights_merge_is_relative() ? 0.0 : lim_float_tol;
}

#if LIMDD_PAULI_WORDS > 1
/*
 * Above one word a Pauli does not fit in a 16-byte bucket, so the bucket
 * holds a pointer to 2W words on the heap and these four hooks make the table
 * hash and compare what it points at. Content addressing, and therefore
 * dedup, is preserved; only the storage moves.
 *
 * llmsset calls the destructor only where it is told to: in a lookup that
 * loses its race, which frees the copy it made, and in
 * llmsset_destroy_unmarked, which frees the words of the buckets a collection
 * left unmarked. Neither llmsset_clear_data nor llmsset_free calls it. So a
 * collection calls limdd_gc_sweep_lims once marking is done, and
 * limdd_lims_quit unmarks the whole table and destroys it before freeing it.
 * Without the first every word a collection swept stayed on the heap, and the
 * next occupant of its bucket overwrote the last pointer to it.
 */

/*
 * The words on the heap, for limdd_pauli_heap_count: the create hook adds
 * one, the destroy hook takes one off. One line per worker, as for the
 * canonical form's work counter: every lookup that misses runs the create
 * hook, and a single counter would be written by all the workers. Made with
 * the table and summed only when asked, between operations.
 */
typedef struct {
    int64_t n;
    char pad[SYLVAN_SHARING_PAD - sizeof(int64_t)];
} heap_counter_t;

static heap_counter_t *heap_counters = NULL;
static unsigned heap_nworkers = 0;
/* What the last limdd_lims_quit left on the heap, for after the table is gone. */
static size_t heap_left = 0;

static inline void
heap_count(int64_t d)
{
    /* The hooks run inside llmsset lookups and collections, so on a worker;
     * slot 0 for any other thread, as limdd_canon_count does. */
    WorkerP *w = lace_get_worker();
    heap_counters[w ? (unsigned)w->worker : 0].n += d;
}

static uint64_t
pauli_hash_cb(const uint64_t a, const uint64_t b, const uint64_t seed)
{
    (void)b;
    const uint64_t *w = (const uint64_t *)(uintptr_t)a;
    const uint64_t prime = UINT64_C(1099511628211);
    uint64_t h = seed;
    for (unsigned i = 0; i < 2 * LIMDD_PAULI_WORDS; i++) {
        h = (h ^ w[i]) * prime;
        h ^= h >> 32;
    }
    return h;
}

static int
pauli_equals_cb(const uint64_t a1, const uint64_t b1,
                const uint64_t a2, const uint64_t b2)
{
    (void)b1; (void)b2;
    const uint64_t *x = (const uint64_t *)(uintptr_t)a1;
    const uint64_t *y = (const uint64_t *)(uintptr_t)a2;
    for (unsigned i = 0; i < 2 * LIMDD_PAULI_WORDS; i++)
        if (x[i] != y[i]) return 0;
    return 1;
}

static void
pauli_create_cb(uint64_t *a, uint64_t *b)
{
    (void)b;
    uint64_t *heap = (uint64_t *)malloc(2 * LIMDD_PAULI_WORDS * sizeof(uint64_t));
    if (heap == NULL) {
        fprintf(stderr, "sylvan: out of memory interning a Pauli word\n");
        exit(1);
    }
    memcpy(heap, (const void *)(uintptr_t)*a, 2 * LIMDD_PAULI_WORDS * sizeof(uint64_t));
    *a = (uint64_t)(uintptr_t)heap;
    heap_count(1);
}

static void
pauli_destroy_cb(uint64_t a, uint64_t b)
{
    (void)b;
    free((void *)(uintptr_t)a);
    heap_count(-1);
}
#endif

size_t
limdd_pauli_heap_count(void)
{
#if LIMDD_PAULI_WORDS > 1
    if (heap_counters == NULL) return heap_left;
    int64_t n = 0;
    for (unsigned i = 0; i < heap_nworkers; i++) n += heap_counters[i].n;
    return (size_t)n;
#else
    return 0;
#endif
}

LIMDD_PAULI_REF
limdd_pauli_intern(limdd_pauli_t p)
{
    assert(pauli_table != NULL);
    assert(limdd_pauli_is_canonical(p, lim_nqubits));

    int created;
    uint64_t w[2 * LIMDD_PAULI_WORDS];
    limdd_pauli_store(p, w);
#if LIMDD_PAULI_WORDS == 1
    uint64_t ref = llmsset_lookup(pauli_table, w[0], w[1], &created);
#else
    /* A bucket holds two words, a Pauli holds 2W. Above one word the entry is
     * kept on the heap and the bucket holds a pointer to it, which is what
     * llmsset's custom hooks are for -- the same shape sylvan_gmp.c uses for
     * its rationals. The callbacks hash and compare the pointed-to words, so
     * the table still dedups by content. */
    uint64_t ref = llmsset_lookupc(pauli_table, (uint64_t)(uintptr_t)w, 0, &created);
#endif
    if (ref == 0) die("Pauli", pauli_table);
    return ref;
}

limdd_pauli_t
limdd_pauli_deref(LIMDD_PAULI_REF ref)
{
    assert(pauli_table != NULL);
    const uint64_t *bucket = (const uint64_t *)llmsset_index_to_ptr(pauli_table, ref);
#if LIMDD_PAULI_WORDS == 1
    return limdd_pauli_load(bucket);
#else
    return limdd_pauli_load((const uint64_t *)(uintptr_t)bucket[0]);
#endif
}

/**
 * llmsset counts occupied buckets, and buckets 0 and 1 are reserved and marked
 * occupied when the table is created, so they have to come off the total.
 */
static size_t
table_count(llmsset_t dbs)
{
    if (dbs == NULL) return 0;
    const size_t occupied = (size_t)llmsset_count_marked(dbs);
    return occupied < 2 ? 0 : occupied - 2;
}

size_t
limdd_pauli_table_count(void)
{
    return table_count(pauli_table);
}

size_t
limdd_pauli_table_size(void)
{
    return pauli_table == NULL ? 0 : llmsset_get_size(pauli_table);
}

size_t
limdd_lim_table_size(void)
{
    return lim_table == NULL ? 0 : llmsset_get_size(lim_table);
}

size_t
limdd_lim_table_regions(void)
{
    return lim_table == NULL ? 0 : llmsset_count_regions(lim_table);
}

size_t
limdd_pauli_table_regions(void)
{
    return pauli_table == NULL ? 0 : llmsset_count_regions(pauli_table);
}

size_t
limdd_lim_table_count(void)
{
    return table_count(lim_table);
}

uint64_t
limdd_lim_generation(void)
{
    return atomic_load_explicit(&lim_generation, memory_order_relaxed);
}

void
limdd_lim_next_generation(void)
{
    atomic_fetch_add_explicit(&lim_generation, 1, memory_order_relaxed);
}

/*
 * An edge carries a LIM index in LIMDD_LIM_BITS bits, so an index at or above
 * the limit cannot be represented: limdd_bundle would overflow it into the
 * target field and hand back an edge pointing at an unrelated node. That is
 * silent in a release build -- the assertion in limdd_makenode_ex is compiled
 * out -- so it is checked here, where the index is produced, rather than where
 * the corruption is noticed.
 */
static LIMDD_LIM
lim_checked(uint64_t lim)
{
    if (lim == 0) die("LIM", lim_table);
    if (lim >= LIMDD_LIM_MAX) {
        fprintf(stderr, "sylvan: LIMDD LIM table index %llu exceeds the %d-bit "
                        "edge field; the LIM table cannot exceed %llu entries\n",
                (unsigned long long)lim, LIMDD_LIM_BITS,
                (unsigned long long)LIMDD_LIM_MAX);
        exit(1);
    }
    return lim;
}

/*
 * The identity word is interned with the identity LIM and marked with it at
 * every collection, and llmsset keeps a marked bucket where it is, so its
 * reference is read from the identity's bucket instead of being looked up.
 * One table lookup where limdd_lim_make makes two, and no word to build.
 */
LIMDD_LIM
limdd_lim_scalar(EVBDD_WGT w)
{
    assert(lim_table != NULL);
    if (w == EVBDD_ZERO) return LIMDD_LIM_ZERO;
    int created;
    return lim_checked(llmsset_lookup(lim_table, limdd_lim_pauli_ref(LIMDD_LIM_IDENTITY), w,
                                      &created));
}

LIMDD_LIM
limdd_lim_make(limdd_pauli_t p, EVBDD_WGT w)
{
    assert(lim_table != NULL);

    /*
     * The zero map does not depend on the Pauli word, so every zero-scalar LIM
     * must land on the same index. Skipping this would hand out a different
     * index per Pauli word for one and the same map, and node lookup would
     * then fail to find nodes that already exist.
     */
    if (w == EVBDD_ZERO) return LIMDD_LIM_ZERO;

    const LIMDD_PAULI_REF pref = limdd_pauli_intern(p);

    int created;
    return lim_checked(llmsset_lookup(lim_table, pref, w, &created));
}

limdd_pauli_t
limdd_lim_pauli(LIMDD_LIM lim)
{
    assert(lim_table != NULL);
    const uint64_t *bucket = (const uint64_t *)llmsset_index_to_ptr(lim_table, lim);
    return limdd_pauli_deref(bucket[0]);
}

LIMDD_PAULI_REF
limdd_lim_pauli_ref(LIMDD_LIM lim)
{
    assert(lim_table != NULL);
    const uint64_t *bucket = (const uint64_t *)llmsset_index_to_ptr(lim_table, lim);
    return bucket[0];
}

EVBDD_WGT
limdd_lim_weight(LIMDD_LIM lim)
{
    assert(lim_table != NULL);
    const uint64_t *bucket = (const uint64_t *)llmsset_index_to_ptr(lim_table, lim);
    return (EVBDD_WGT)bucket[1];
}

LIMDD_LIM
limdd_lim_mul(LIMDD_LIM a, LIMDD_LIM b)
{
    if (limdd_lim_is_zero(a) || limdd_lim_is_zero(b)) return LIMDD_LIM_ZERO;
    if (limdd_lim_is_identity(a)) return b;
    if (limdd_lim_is_identity(b)) return a;

    limdd_pauli_t pa = limdd_lim_pauli(a);
    const limdd_pauli_t pb = limdd_lim_pauli(b);

    // pa becomes the product; the returned k is the power of i left over
    const unsigned k = limdd_pauli_rightmul(&pa, pb, lim_nqubits);

    EVBDD_WGT w = wgt_mul(limdd_lim_weight(a), limdd_lim_weight(b));
    if (k != 0) w = wgt_mul(w, i_pow[k]);

    return limdd_lim_make(pa, w);
}

/*
 * a^-1 b and a b^-1 with ONE division of the scalars. Through limdd_lim_inverse
 * the scalar 1/a is interned first, and on float weights the table merges any
 * value within its tolerance of 0 with 0: a label above 1/tolerance then has an
 * inverse of 0, and a quotient that should be about 1 comes out as the zero map.
 * Words are their own inverses, so (1/a) A . b B = (b/a) A B, the power of i
 * from A B folded into the scalar as limdd_lim_mul does. The quotient itself
 * still becomes the zero map when it is within the tolerance of 0.
 */
static LIMDD_LIM
lim_quotient(LIMDD_LIM a, LIMDD_LIM b, EVBDD_WGT scalar)
{
    limdd_pauli_t pa = limdd_lim_pauli(a);
    const unsigned k = limdd_pauli_rightmul(&pa, limdd_lim_pauli(b), lim_nqubits);
    EVBDD_WGT w = scalar;
    if (k != 0) w = wgt_mul(w, i_pow[k]);
    return limdd_lim_make(pa, w);
}

LIMDD_LIM
limdd_lim_ldiv(LIMDD_LIM a, LIMDD_LIM b)
{
    assert(!limdd_lim_is_zero(a) && "the zero map has no inverse");
    if (limdd_lim_is_zero(b)) return LIMDD_LIM_ZERO;
    if (limdd_lim_is_identity(a)) return b;
    return lim_quotient(a, b, wgt_div(limdd_lim_weight(b), limdd_lim_weight(a)));
}

LIMDD_LIM
limdd_lim_rdiv(LIMDD_LIM a, LIMDD_LIM b)
{
    assert(!limdd_lim_is_zero(b) && "the zero map has no inverse");
    if (limdd_lim_is_zero(a)) return LIMDD_LIM_ZERO;
    if (limdd_lim_is_identity(b)) return a;
    return lim_quotient(a, b, wgt_div(limdd_lim_weight(a), limdd_lim_weight(b)));
}

LIMDD_LIM
limdd_lim_inverse(LIMDD_LIM lim)
{
    if (limdd_lim_is_zero(lim)) return LIMDD_LIM_ZERO;
    if (limdd_lim_is_identity(lim)) return LIMDD_LIM_IDENTITY;

    // A Pauli word squares to the identity with no leftover phase, so the word
    // is its own inverse and only the scalar has to be inverted.
    const EVBDD_WGT w = wgt_div(EVBDD_ONE, limdd_lim_weight(lim));
    return limdd_lim_make(limdd_lim_pauli(lim), w);
}

EVBDD_WGT
limdd_wgt_i_pow(unsigned k)
{
    assert(k < 4);
    return i_pow[k & 3];
}

void
limdd_lim_fprint(FILE *out, LIMDD_LIM lim)
{
    char buf[LIMDD_MAX_QUBITS + 1];
    limdd_pauli_to_string(limdd_lim_pauli(lim), lim_nqubits, buf);
    wgt_fprint(out, limdd_lim_weight(lim));
    fprintf(out, " * %s", buf);
}

void
limdd_gc_mark_lim(LIMDD_LIM lim)
{
    assert(lim_table != NULL);
    if (lim == 0) return;
    if (llmsset_mark(lim_table, lim) == 0) return;   /* already seen */

    const uint64_t *bucket = (const uint64_t *)llmsset_index_to_ptr(lim_table, lim);
    llmsset_mark(pauli_table, bucket[0]);
}

void
limdd_gc_clear_lims(void)
{
    atomic_fetch_add_explicit(&lim_generation, 1, memory_order_relaxed);
    llmsset_clear_data(lim_table);
    llmsset_clear_data(pauli_table);
}

void
limdd_gc_sweep_lims(void)
{
#if LIMDD_PAULI_WORDS > 1
    /* The order of Sylvan's own collector (sylvan_clear_and_mark): clear,
     * mark, then destroy what is unmarked, before the buckets are reused. */
    llmsset_destroy_unmarked(pauli_table);
#endif
}

size_t
limdd_gc_remap_weights(void)
{
    assert(lim_table != NULL);

    /* The new table is seeded with 1, 0, -1 and the gate entries: gates[][]
     * holds weight indices too, and they are about to go stale, so the hook
     * Q-Sylvan recorded at init has to re-create them in the new table. */
    wgt_table_gc_init_new(init_wgt_table_entries);

    /*
     * The four powers of i, which live in a file static rather than in any
     * LIM, so the sweep below does not reach them and the re-seeding hook
     * does not know about them -- it re-creates Q-Sylvan's gate weights, not
     * ours. Left stale they are indices into a table that has just been
     * freed.
     *
     * They have been right so far only because the LIMDD weight table is
     * pinned to a single size (min == max in the simulator), so re-interning
     * the same value reproduces the same hash & mask and hands back the same
     * index. That is an accident of the pin, not a property of the table, and
     * it is exactly what would break on the first collection that resized.
     */
    for (unsigned k = 0; k < 4; k++)
        i_pow[k] = (EVBDD_WGT)wgt_table_gc_keep(i_pow[k]);

    size_t kept = 0;
    const size_t n = llmsset_get_size(lim_table);
    for (size_t i = 2; i < n; i++) {          /* 0 and 1 are reserved */
        if (!llmsset_is_marked(lim_table, i)) continue;
        uint64_t *bucket = (uint64_t *)llmsset_index_to_ptr(lim_table, i);
        bucket[1] = (uint64_t)wgt_table_gc_keep((EVBDD_WGT)bucket[1]);
        kept++;
    }

    wgt_table_gc_delete_old();
    return kept;
}

void
limdd_gc_rehash_lims(void)
{
    llmsset_clear_hashes(lim_table);
    llmsset_clear_hashes(pauli_table);
    if (llmsset_rehash(pauli_table) != 0 || llmsset_rehash(lim_table) != 0) {
        fprintf(stderr, "sylvan: LIMDD labels could not all be rehashed\n");
        exit(1);
    }
}

void
limdd_lims_init(size_t nqubits, size_t pauli_tablesize, size_t lim_tablesize)
{
    if (nqubits > LIMDD_MAX_QUBITS) {
        fprintf(stderr, "sylvan: LIMDD supports at most %d qubits, got %zu\n",
                LIMDD_MAX_QUBITS, nqubits);
        exit(1);
    }

    atomic_fetch_add_explicit(&lim_generation, 1, memory_order_relaxed);
    lim_nqubits  = nqubits;
    limdd_lim_float_tol_init();
#if LIMDD_PAULI_WORDS > 1
    /* Before the table: the identity word below is the first one made. */
    heap_nworkers = (unsigned)lace_workers();
    if (heap_nworkers == 0) heap_nworkers = 1;
    heap_counters = (heap_counter_t *)sylvan_alloc_padded(heap_nworkers * sizeof(heap_counter_t));
    if (heap_counters == NULL) {
        fprintf(stderr, "sylvan: out of memory for the Pauli heap counters\n");
        exit(1);
    }
    memset(heap_counters, 0, heap_nworkers * sizeof(heap_counter_t));
    heap_left = 0;
#endif
    pauli_table  = llmsset_create(pauli_tablesize, pauli_tablesize);
#if LIMDD_PAULI_WORDS > 1
    llmsset_set_custom(pauli_table, pauli_hash_cb, pauli_equals_cb,
                       pauli_create_cb, pauli_destroy_cb);
#endif
    lim_table    = llmsset_create(lim_tablesize, lim_tablesize);

    /*
     * The four powers of i. A Pauli product can produce any of them, so all
     * four must exist in the weight table; that in turn requires the weights
     * to be complex.
     */
    /*
     * i and -i, in whichever representation the weights use. Both lie in
     * Q[i,sqrt2], so an exact backend holds them exactly -- which is the whole
     * reason a LIMDD wants one: a LIM is interned under (Pauli word, scalar),
     * and the products a Pauli multiplication generates are these four.
     */
    i_pow[0] = EVBDD_ONE;
    i_pow[2] = EVBDD_MIN_ONE;
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        i_pow[1] = qisq2_lookup(0,1, 0,1,  1,1, 0,1);
        i_pow[3] = qisq2_lookup(0,1, 0,1, -1,1, 0,1);
    } else {
        i_pow[1] = complex_lookup(0.0, 1.0);
        i_pow[3] = complex_lookup(0.0, -1.0);
    }

    if (i_pow[1] == i_pow[0] || i_pow[1] == i_pow[2]) {
        fprintf(stderr, "sylvan: LIMDD needs a weight type containing i; "
                        "the current one does not represent it\n");
        exit(1);
    }

    LIMDD_LIM_IDENTITY = limdd_lim_make(limdd_pauli_identity(), EVBDD_ONE);

    /*
     * LIMDD_LIM_ZERO must be interned by hand rather than through
     * limdd_lim_make, because that function maps every zero-scalar LIM onto
     * this value and so cannot be used to create it.
     */
    int created;
    const LIMDD_PAULI_REF id_ref = limdd_pauli_intern(limdd_pauli_identity());
    LIMDD_LIM_ZERO = llmsset_lookup(lim_table, id_ref, EVBDD_ZERO, &created);
    if (LIMDD_LIM_ZERO == 0) die("LIM", lim_table);
}

void
limdd_lims_quit(void)
{
    if (lim_table != NULL) {
        llmsset_free(lim_table);
        lim_table = NULL;
    }
    if (pauli_table != NULL) {
#if LIMDD_PAULI_WORDS > 1
        /* llmsset_free releases the buckets, not the copies they point at:
         * unmark every bucket and destroy the unmarked, as a collection that
         * found nothing live would. Both are Lace tasks (llmsset_clear_data
         * runs on every worker together, llmsset_destroy_unmarked is RUN), so
         * Lace must still be running here, from a worker or from outside it,
         * as limdd_nodes_quit already needs; after lace_stop the first of them
         * would wait for ever. */
        llmsset_clear_data(pauli_table);
        llmsset_destroy_unmarked(pauli_table);
#endif
        llmsset_free(pauli_table);
        pauli_table = NULL;
    }
#if LIMDD_PAULI_WORDS > 1
    if (heap_counters != NULL) {
        heap_left = limdd_pauli_heap_count();
        sylvan_free_padded(heap_counters);
        heap_counters = NULL;
        heap_nworkers = 0;
    }
#endif
    lim_nqubits = 0;
    lim_float_tol = 0.0;
    lim_float_tol_abs = 0.0;
    LIMDD_LIM_IDENTITY = 0;
    LIMDD_LIM_ZERO = 0;
}
