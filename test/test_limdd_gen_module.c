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
 * Modules of the generalised LIMDD (arXiv 2609.35271): arithmetic over Z_N,
 * Howell forms, interned modules and stabiliser handles, per-worker scratch.
 *
 * The parts:
 *   M1   Z_N against brute force and uint64 arithmetic with %;
 *   M2   the module, sumcap, kernel, solve and coset fixtures, byte for byte, and
 *        the 628 lcoset records against fibre_min and coset_min (D22), in sessions;
 *   M3   Howell forms against enumerated submodules;
 *   M3w  Howell forms at N near 2^16, by certificates that pin them;
 *   M4   the chain path and the xgcd path agree on prime powers;
 *   M5   interned stabiliser stores (qsylvan_glimdd_module.h): one handle per
 *        module, round trips, the dual rule, fibres, the raw cells reached from the
 *        handles, coset_min and membership against stabilisers enumerated by
 *        limdd_gen_oracle.h; the store's contract of D67 (relevel, the full map,
 *        handle 1, intern of nothing); the collector's walk, called by hand; in
 *        Debug the exact lookups and reads of every call (D33, D69); in forked
 *        children the stops of D70 and D71 and, in Debug, intern's recomputation
 *        of its data (3.4);
 *   M6   a collection with stabiliser handles on glimdd nodes: what a protected tree keeps and what
 *        an unprotected one loses, cell by cell, X cells and shared lists included; node_stab purged;
 *        gc_wanted against the trigger on the stab table; gc_mark_stab on 8 workers at once, round
 *        after round;
 *   M7   the arena part, and no routine leaves a frame open, and on macOS what a new arena takes from
 *        the heap; 1000 stores interned on 8 workers at once, in a tree of tasks and released by one
 *        barrier: equal handles in every leaf, and the cells of one worker;
 *   statics, design 4.5: no operation on stores writes static storage (macOS);
 *   M8   a full stab table, in forked children, also met by each of the store's
 *        five lookups in turn.
 * The parts of M2 to M4 run on every engine, and on a second row type of the
 * driver, whose rows are not the matrix's lanes (design 1.5).
 * The arena part takes the arena (qsylvan_glimdd_scratch.h) as a black box:
 * how large a chunk is, it finds out by filling the chunk, since a chunk's
 * blocks stand at known distances and its own words lie between it and the next.
 */

#include <inttypes.h>
#include <sched.h>
#include <signal.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#if defined(__APPLE__)
#include <dlfcn.h>
#include <mach-o/dyld.h>
#include <mach-o/loader.h>
#include <malloc/malloc.h>
#endif

#include <lace.h>
#include <sylvan.h>
#include <sylvan_platform.h>

#include "qsylvan.h"
#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_group.h"
#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_group.h"

#include "limdd_gen_m2_fixtures.h"
#include "limdd_gen_oracle.h"
#include "test_assert.h"

#if defined(__SANITIZE_ADDRESS__)
#define TEST_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define TEST_ASAN 1
#endif
#endif

#if defined(__SANITIZE_THREAD__)
#define TEST_TSAN 1
#elif defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define TEST_TSAN 1
#endif
#endif

#ifdef TEST_ASAN
#include <sanitizer/asan_interface.h>
#endif

/*
 * Where blocks stand. Everywhere a block starts where the one before it ended, rounded
 * up to 16, but under ASan an offset in a chunk counts double, for a poisoned gap after
 * each block, and a chunk's first block stands further from the chunk's start.
 * ARENA_NEXT(p, n): the next block, after the block at p of n rounded bytes.
 */
#ifdef TEST_ASAN
#define ARENA_STRETCH 2
#define ARENA_HEAD 128
#else
#define ARENA_STRETCH 1
#define ARENA_HEAD 16
#endif
#define ARENA_NEXT(p, n) ((p) + ARENA_STRETCH * (n))

#ifdef NDEBUG
/*
 * With NDEBUG the library has no counters of the stab table, as it has none of cells (D33). This
 * program defines their names itself, as the check of that which a test run can make: if the
 * library's object has them too, this test does not link. It uses none of them.
 */
uint64_t glimdd_tls_stab_lookups = 0, glimdd_tls_stab_reads = 0;
void glimdd_stab_count_reset(void) {}
uint64_t glimdd_stab_count_lookups(void) { return 0; }
uint64_t glimdd_stab_count_reads(void) { return 0; }
#endif

/*
 * What ThreadSanitizer is shown of Lace's hand-offs, which it cannot see itself: lace.c is built
 * without it, and Lace's inline parts synchronise by fences, which it does not model. So the test
 * marks the hand-offs it makes with a release and an acquire of its own: main to the session's
 * worker and back (around RUN), every worker's history to every other (a TOGETHER task with a
 * barrier in it, after init and before quit), the leaves of M7's tree, and the arena part's
 * TOGETHER tasks. In real terms Lace orders all of these already.
 */
static _Atomic(uint64_t) handoff_word;

static void
handoff_give(void)
{
    atomic_fetch_add_explicit(&handoff_word, 1, memory_order_release);
}

static void
handoff_take(void)
{
    (void)atomic_load_explicit(&handoff_word, memory_order_acquire);
}

#ifdef TEST_TSAN
VOID_TASK_0(handoff_all_task)
{
    handoff_give();
    lace_barrier();
    handoff_take();
}
#endif

/*
 * Every worker's history to every other, as ThreadSanitizer sees it. From a Lace task. Only under
 * ThreadSanitizer: a TOGETHER task waits for every worker, which on a loaded machine is slow at 8 workers,
 * and other builds have nothing to show.
 */
static void
handoff_all(void)
{
#ifdef TEST_TSAN
    TOGETHER(handoff_all_task);
#endif
}

/* --- M7, the arena: blocks whose bytes show that they were left alone ------ */

typedef struct {
    uint8_t *p;
    size_t n;
    uint64_t tag;
} arena_block_t;

static uint64_t
arena_rnd(uint64_t *s)
{
    uint64_t z = (*s += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

static uint8_t
arena_byte(const arena_block_t *b, size_t i)
{
    return (uint8_t)((b->tag >> (i % 8 * 8)) + i);
}

static arena_block_t
arena_block(uint64_t *rng, size_t n)
{
    arena_block_t b = { (uint8_t *)glimdd_scratch_alloc(n), n, arena_rnd(rng) };
    for (size_t i = 0; i < n; i++) b.p[i] = arena_byte(&b, i);
    return b;
}

static bool
arena_intact(const arena_block_t *b)
{
    if (((uintptr_t)b->p & 15) != 0) return false;
    for (size_t i = 0; i < b->n; i++)
        if (b->p[i] != arena_byte(b, i)) return false;
    return true;
}

/* --- M7, the arena: nested frames ------------------------------------------ */

#define ARENA_FRAME_BLOCKS 4

/* One routine's worth: a frame of random blocks, some with frames nested in
 * between; each must leave the depth and the blocks outside it as they were. */
static int
arena_frame(uint64_t *rng, int levels)
{
    const size_t depth = glimdd_scratch_depth();
    const glimdd_frame_t f = glimdd_scratch_open();
    test_assert(glimdd_scratch_depth() == depth + 1);

    arena_block_t b[ARENA_FRAME_BLOCKS];
    const unsigned nb = 1 + (unsigned)(arena_rnd(rng) % ARENA_FRAME_BLOCKS);
    for (unsigned i = 0; i < nb; i++) {
        /* Mostly small, up to 64 KiB, the size of the first chunk. */
        const size_t range = (size_t)1 << (arena_rnd(rng) % 17);
        b[i] = arena_block(rng, 1 + (size_t)(arena_rnd(rng) % range));
        if (levels > 0 && arena_rnd(rng) % 3 == 0) {
            if (arena_frame(rng, levels - 1)) return 1;
            test_assert(glimdd_scratch_depth() == depth + 1);
        }
        for (unsigned j = 0; j <= i; j++) test_assert(arena_intact(&b[j]));
    }

    glimdd_scratch_close(f);
    test_assert(glimdd_scratch_depth() == depth);
    return 0;
}

/* Last in, first out, to the byte: a block is where ARENA_NEXT says, and closing
 * a frame gives back exactly what it took. */
static int
arena_lifo(void)
{
    glimdd_scratch_quit();
    test_assert(glimdd_scratch_depth() == 0);

    const glimdd_frame_t f0 = glimdd_scratch_open();
    test_assert(glimdd_scratch_depth() == 1);
    uint8_t *a = (uint8_t *)glimdd_scratch_alloc(100);
    test_assert(((uintptr_t)a & 15) == 0);

    const glimdd_frame_t f1 = glimdd_scratch_open();
    test_assert(glimdd_scratch_depth() == 2);
    uint8_t *b = (uint8_t *)glimdd_scratch_alloc(200);
    test_assert(b == ARENA_NEXT(a, 112));

    const glimdd_frame_t f2 = glimdd_scratch_open();
    test_assert(glimdd_scratch_depth() == 3);
    uint8_t *c = (uint8_t *)glimdd_scratch_alloc(1);
    test_assert(c == ARENA_NEXT(b, 208));
    glimdd_scratch_close(f2);

    test_assert(glimdd_scratch_depth() == 2);
    test_assert((uint8_t *)glimdd_scratch_alloc(16) == c);
    glimdd_scratch_close(f1);

    test_assert(glimdd_scratch_depth() == 1);
    test_assert((uint8_t *)glimdd_scratch_alloc(1) == b);

    /* Every size is 16-byte aligned, and rounded to no more than it needs. */
    uint8_t *prev = ARENA_NEXT(b, 16);
    for (size_t n = 1; n <= 64; n++) {
        uint8_t *p = (uint8_t *)glimdd_scratch_alloc(n);
        test_assert(p == prev && ((uintptr_t)p & 15) == 0);
        prev = ARENA_NEXT(p, (n + 15) & ~(size_t)15);
    }

    /* No bytes still gives a block of its own. */
    uint8_t *z0 = (uint8_t *)glimdd_scratch_alloc(0);
    uint8_t *z1 = (uint8_t *)glimdd_scratch_alloc(0);
    test_assert(z0 == prev && z1 == ARENA_NEXT(z0, 16));

    glimdd_scratch_close(f0);
    test_assert(glimdd_scratch_depth() == 0);

    /* And the first block of the next outermost frame is the first one again. */
    const glimdd_frame_t f3 = glimdd_scratch_open();
    test_assert((uint8_t *)glimdd_scratch_alloc(100) == a);
    glimdd_scratch_close(f3);
    return 0;
}

/* --- M7, the arena: growth ------------------------------------------------- */

/* Takes 16 bytes at a time from the chunk of <at>, a block of 16 bytes just
 * taken: the bytes that chunk had from <at> on. The block that no longer fitted
 * is in *next, in the chunk after it. */
static size_t
arena_rest_of_chunk(uint8_t *at, uint8_t **next)
{
    size_t rest = 16;
    for (;;) {
        uint8_t *p = (uint8_t *)glimdd_scratch_alloc(16);
        if (p != ARENA_NEXT(at, 16)) {
            *next = p;
            return rest;
        }
        at = p;
        rest += 16;
    }
}

/* A new arena's first chunk, by filling it. */
static size_t
arena_first_chunk(void)
{
    uint8_t *next;
    const glimdd_frame_t f = glimdd_scratch_open();
    const size_t cap = arena_rest_of_chunk((uint8_t *)glimdd_scratch_alloc(16), &next);
    glimdd_scratch_close(f);
    return cap;
}

/* A new chunk has max(2 x the last, the request) bytes, and every chunk stays:
 * the same requests give the same blocks, and a request skips to the first
 * chunk that holds it. */
static int
arena_growth(size_t *first_chunk)
{
    glimdd_scratch_quit();
    const glimdd_frame_t f = glimdd_scratch_open();

    uint8_t *s0 = (uint8_t *)glimdd_scratch_alloc(16), *s1, *s2, *s3;
    const size_t c0 = arena_rest_of_chunk(s0, &s1);
    const size_t c1 = arena_rest_of_chunk(s1, &s2);
    const size_t c2 = arena_rest_of_chunk(s2, &s3);
    test_assert(c0 >= 4096 && c0 % 16 == 0);
    test_assert(c1 == 2 * c0);
    test_assert(c2 == 2 * c1);
    *first_chunk = c0;

    /* A request above twice the last chunk gets a chunk of just its size. */
    const size_t big = 20 * c0;
    test_assert(big > 2 * (2 * c2));
    uint8_t *p = (uint8_t *)glimdd_scratch_alloc(big);
    memset(p, 0x5a, big);
    uint8_t *q = (uint8_t *)glimdd_scratch_alloc(16);
    test_assert(q != ARENA_NEXT(p, big));

    /* The one after it has twice that, and no more. */
    uint8_t *r = (uint8_t *)glimdd_scratch_alloc(2 * big - 16);
    test_assert(r == ARENA_NEXT(q, 16));
    memset(r, 0x5b, 2 * big - 16);
    uint8_t *t = (uint8_t *)glimdd_scratch_alloc(16);
    test_assert(t != ARENA_NEXT(r, 2 * big - 16));

    /* Nothing moved, in the bytes of the big blocks. */
    for (size_t i = 0; i < big; i += 509) test_assert(p[i] == 0x5a);
    for (size_t i = 0; i < 2 * big - 16; i += 509) test_assert(r[i] == 0x5b);
    glimdd_scratch_close(f);
    test_assert(glimdd_scratch_depth() == 0);

    /* Every chunk stayed, for the same requests. */
    const glimdd_frame_t g = glimdd_scratch_open();
    test_assert((uint8_t *)glimdd_scratch_alloc(16) == s0);
    test_assert((uint8_t *)glimdd_scratch_alloc(c0 - 16) == ARENA_NEXT(s0, 16));
    test_assert((uint8_t *)glimdd_scratch_alloc(c1) == s1);
    test_assert((uint8_t *)glimdd_scratch_alloc(c2) == s2);
    test_assert((uint8_t *)glimdd_scratch_alloc(16) == s3);
    glimdd_scratch_close(g);

    /* A request too large for the chunks after the current one goes to the first
     * that holds it, and the next requests stay there or later. */
    const glimdd_frame_t h = glimdd_scratch_open();
    test_assert((uint8_t *)glimdd_scratch_alloc(c0 + 16) == s1);
    test_assert((uint8_t *)glimdd_scratch_alloc(c1) == s2);
    glimdd_scratch_close(h);
    const glimdd_frame_t h2 = glimdd_scratch_open();
    test_assert((uint8_t *)glimdd_scratch_alloc(c1 + 16) == s2);
    test_assert((uint8_t *)glimdd_scratch_alloc(16) == ARENA_NEXT(s2, c1 + 16));
    glimdd_scratch_close(h2);

    /* An inner frame's close comes back across the chunks it spans. */
    const glimdd_frame_t outer = glimdd_scratch_open();
    test_assert((uint8_t *)glimdd_scratch_alloc(16) == s0);
    const glimdd_frame_t inner = glimdd_scratch_open();
    test_assert((uint8_t *)glimdd_scratch_alloc(c1) == s1);
    test_assert((uint8_t *)glimdd_scratch_alloc(c2) == s2);
    glimdd_scratch_close(inner);
    test_assert((uint8_t *)glimdd_scratch_alloc(16) == ARENA_NEXT(s0, 16));
    glimdd_scratch_close(outer);
    return 0;
}

/* Gives this thread's arena a chunk that a new arena would not have. */
static void
arena_mark(size_t first_chunk)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    (void)glimdd_scratch_alloc(100 * first_chunk);
    glimdd_scratch_close(f);
}

/* Whether this thread's arena is not the marked one: only that one has a chunk
 * that holds both blocks, as a new chunk would have just the first one's size. */
static bool
arena_is_new(size_t first_chunk)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    uint8_t *p = (uint8_t *)glimdd_scratch_alloc(50 * first_chunk);
    uint8_t *q = (uint8_t *)glimdd_scratch_alloc(10 * first_chunk);
    glimdd_scratch_close(f);
    return q != ARENA_NEXT(p, 50 * first_chunk);
}

#define ARENA_KEPT_BLOCKS 256

/* Pointers stay valid within a frame, through growth and nested frames. */
static int
arena_stable(uint64_t seed)
{
    glimdd_scratch_quit();
    uint64_t rng = seed;
    arena_block_t b[ARENA_KEPT_BLOCKS];

    const glimdd_frame_t f = glimdd_scratch_open();
    for (unsigned i = 0; i < ARENA_KEPT_BLOCKS; i++) {
        const size_t range = (size_t)1 << (arena_rnd(&rng) % 15);
        b[i] = arena_block(&rng, 1 + (size_t)(arena_rnd(&rng) % range));
        if (i % 16 == 7 && arena_frame(&rng, 2)) return 1;
        if (i % 32 == 31) {
            for (unsigned j = 0; j <= i; j++) test_assert(arena_intact(&b[j]));
        }
    }
    glimdd_scratch_close(f);
    test_assert(glimdd_scratch_depth() == 0);
    return 0;
}

/* --- M7, the arena: what a Debug or an ASan build adds --------------------- */

#ifndef NDEBUG
/* A block never shows a chunk's zeroes, new or kept. */
static int
arena_debug_fill(void)
{
    glimdd_scratch_quit();
    for (int pass = 0; pass < 2; pass++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        uint8_t *p = (uint8_t *)glimdd_scratch_alloc(64);
        for (int i = 0; i < 64; i++) test_assert(p[i] == 0xa5);
        memset(p, 0, 64);
        glimdd_scratch_close(f);
    }
    return 0;
}
#endif

#ifdef TEST_ASAN
static bool
arena_all_poisoned(const uint8_t *from, const uint8_t *to)
{
    for (const uint8_t *x = from; x < to; x++)
        if (!__asan_address_is_poisoned(x)) return false;
    return true;
}

/*
 * Only what is handed out is addressable, in every chunk a frame spans, and blocks do
 * not touch: an overrun meets a poisoned gap before it can meet the next block.
 */
static int
arena_poison(void)
{
    glimdd_scratch_quit();
    const glimdd_frame_t f = glimdd_scratch_open();
    uint8_t *p = (uint8_t *)glimdd_scratch_alloc(20);
    test_assert(!__asan_address_is_poisoned(p));
    test_assert(!__asan_address_is_poisoned(p + 19));
    /* Before a chunk's first block, back to the chunk's own words. */
    test_assert(arena_all_poisoned(p - (ARENA_HEAD - 16), p));
    /* The gap, from the block's last byte to the next block, rounding included. */
    test_assert(arena_all_poisoned(p + 20, ARENA_NEXT(p, 32)));

    const glimdd_frame_t g = glimdd_scratch_open();
    uint8_t *q = (uint8_t *)glimdd_scratch_alloc(40);
    test_assert(q == ARENA_NEXT(p, 32));
    test_assert(__asan_address_is_poisoned(q - 1));
    const size_t big = (size_t)1 << 20;
    uint8_t *r = (uint8_t *)glimdd_scratch_alloc(big);
    test_assert(!__asan_address_is_poisoned(q));
    test_assert(!__asan_address_is_poisoned(r));
    test_assert(!__asan_address_is_poisoned(r + big - 1));
    glimdd_scratch_close(g);
    test_assert(__asan_address_is_poisoned(q));
    test_assert(__asan_address_is_poisoned(r));
    test_assert(__asan_address_is_poisoned(r + big - 1));
    test_assert(!__asan_address_is_poisoned(p + 19));

    /* The same bytes again, now that they are handed out again. */
    test_assert((uint8_t *)glimdd_scratch_alloc(40) == q);
    test_assert(!__asan_address_is_poisoned(q + 39));
    test_assert(arena_all_poisoned(q + 40, ARENA_NEXT(q, 48)));

    glimdd_scratch_close(f);
    test_assert(__asan_address_is_poisoned(p));
    test_assert(__asan_address_is_poisoned(q));

    /* Closing a frame takes all its blocks, however far they stand. */
    const glimdd_frame_t k = glimdd_scratch_open();
    uint8_t *k1 = (uint8_t *)glimdd_scratch_alloc(64), *k2 = (uint8_t *)glimdd_scratch_alloc(64);
    uint8_t *k3 = (uint8_t *)glimdd_scratch_alloc(64);
    test_assert(!__asan_address_is_poisoned(k3 + 63));
    glimdd_scratch_close(k);
    test_assert(arena_all_poisoned(k1, k1 + 64) && arena_all_poisoned(k2, k2 + 64));
    test_assert(arena_all_poisoned(k3, k3 + 64));

    /* One row past a matrix's lanes, and one pivot past its piv[], are in their gaps. */
    const glimdd_frame_t m = glimdd_scratch_open();
    const glimdd_mat_t A = glimdd_mat_alloc(3, 8);
    test_assert(!__asan_address_is_poisoned(A.e + 3 * A.stride - 1));
    test_assert(arena_all_poisoned((const uint8_t *)(A.e + 3 * A.stride), (const uint8_t *)(A.e + 4 * A.stride)));
    test_assert(!__asan_address_is_poisoned(A.piv + 2));
    test_assert(arena_all_poisoned((const uint8_t *)(A.piv + 3), (const uint8_t *)(A.piv + 4)));
    glimdd_scratch_close(m);

    /*
     * A block that fills its chunk, larger than twice the last, so a chunk of just its
     * size. The 16 bytes above a multiple of 128 leave the allocation 96 bytes of padding
     * after the block's gap, and those are not addressable either.
     */
    const glimdd_frame_t h = glimdd_scratch_open();
    const size_t fills = ((size_t)1 << 22) + 16;
    uint8_t *e = (uint8_t *)glimdd_scratch_alloc(fills);
    test_assert(!__asan_address_is_poisoned(e + fills - 1));
    test_assert(arena_all_poisoned(e + fills, ARENA_NEXT(e, fills) + 96));
    glimdd_scratch_close(h);
    return 0;
}
#endif

/* --- M7, the arena: on 8 workers ------------------------------------------- */

#define ARENA_MAX_WORKERS 64

static _Atomic(int) arena_each_failures;

/* Each worker grows its own arena past the first chunks, all at the same time,
 * and holds its blocks until every other worker has written its own. */
static int
arena_each_body(unsigned worker)
{
    uint64_t rng = UINT64_C(0x5851F42D4C957F2D) * (worker + 1);
    const glimdd_frame_t f = glimdd_scratch_open();
    arena_block_t b[4];
    for (unsigned i = 0; i < 4; i++) b[i] = arena_block(&rng, (size_t)1 << (17 + i));

    /* No test_assert before this: a worker that left early would hang the rest. */
    lace_barrier();

    for (unsigned i = 0; i < 4; i++) test_assert(arena_intact(&b[i]));
    if (arena_frame(&rng, 2)) return 1;
    for (unsigned i = 0; i < 4; i++) test_assert(arena_intact(&b[i]));
    glimdd_scratch_close(f);
    test_assert(glimdd_scratch_depth() == 0);
    return 0;
}

VOID_TASK_0(arena_each_task)
{
    if (arena_each_body((unsigned)LACE_WORKER_ID)) atomic_fetch_add(&arena_each_failures, 1);
}

static int
arena_each_worker(void)
{
    atomic_store(&arena_each_failures, 0);
    glimdd_scratch_quit();

    TOGETHER(arena_each_task);
    test_assert(atomic_load(&arena_each_failures) == 0);
    return 0;
}

static uintptr_t arena_line_block[ARENA_MAX_WORKERS];

/* Under the limit that arena_lines sets, this block is the whole of a new first chunk. */
VOID_TASK_1(arena_line_task, size_t, bytes)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    uint8_t *p = (uint8_t *)glimdd_scratch_alloc(bytes);
    memset(p, 0x5a, bytes);
    if (LACE_WORKER_ID < ARENA_MAX_WORKERS) arena_line_block[LACE_WORKER_ID] = (uintptr_t)p;
    glimdd_scratch_close(f);
    handoff_give();
}

/*
 * No two arenas share a cache line, as a chunk starts on a line. That is what can fail
 * here: chunks this small come from the allocator's pages for small blocks, where a plain
 * malloc would put them on any 16-byte boundary. That sylvan_alloc_padded also pads a
 * chunk's end, and that the arena's header comes from it too, cannot be seen from here.
 */
static int
arena_lines(void)
{
    const unsigned n = lace_workers();
    const uintptr_t pad = SYLVAN_SHARING_PAD;
    test_assert(n <= ARENA_MAX_WORKERS);
    for (size_t round = 0; round < 8; round++) {
        const size_t bytes = 256 + 16 * round;
        char limit[32];
        snprintf(limit, sizeof(limit), "%zu", bytes);
        memset(arena_line_block, 0, sizeof(arena_line_block));
        glimdd_scratch_quit();
        test_assert(setenv("GLIMDD_SCRATCH_MAX", limit, 1) == 0);
        TOGETHER(arena_line_task, bytes);
        handoff_take();
        test_assert(unsetenv("GLIMDD_SCRATCH_MAX") == 0);

        for (unsigned a = 0; a < n; a++) {
            test_assert(arena_line_block[a] != 0);
            const uintptr_t start = arena_line_block[a] - ARENA_HEAD;
            const uintptr_t last = arena_line_block[a] + ARENA_STRETCH * bytes - 1;
            test_assert(start % pad == 0);
            for (unsigned b = 0; b < a; b++) {
                const uintptr_t start_b = arena_line_block[b] - ARENA_HEAD;
                const uintptr_t last_b = arena_line_block[b] + ARENA_STRETCH * bytes - 1;
                test_assert(last / pad < start_b / pad || last_b / pad < start / pad);
            }
        }
    }
    glimdd_scratch_quit();
    return 0;
}

/* Quit frees every worker's arena, not just the caller's; on arm64 macOS, where
 * ASan has no leak detection, nothing else here would notice. */
VOID_TASK_1(arena_each_mark_task, size_t, first_chunk)
{
    arena_mark(first_chunk);
    if (arena_is_new(first_chunk)) atomic_fetch_add(&arena_each_failures, 1);
}

VOID_TASK_1(arena_each_new_task, size_t, first_chunk)
{
    if (!arena_is_new(first_chunk)) atomic_fetch_add(&arena_each_failures, 1);
}

static int
arena_each_quit(size_t first_chunk)
{
    atomic_store(&arena_each_failures, 0);
    TOGETHER(arena_each_mark_task, first_chunk);
    test_assert(atomic_load(&arena_each_failures) == 0);

    /* The next frame makes a new arena; a second quit does nothing. */
    glimdd_scratch_quit();
    test_assert(glimdd_scratch_depth() == 0);
    glimdd_scratch_quit();
    test_assert(glimdd_scratch_depth() == 0);

    TOGETHER(arena_each_new_task, first_chunk);
    test_assert(atomic_load(&arena_each_failures) == 0);
    glimdd_scratch_quit();
    return 0;
}

static _Atomic(uint64_t) arena_tree_workers;

/* Each task runs a routine with its frames closed again before any SPAWN, and
 * no frame is open at its entry, after the routine or after the SYNC, on
 * whichever worker it runs and whatever that worker leapt to in its SYNC. */
TASK_2(int, arena_tree, int, height, uint64_t, seed)
{
    /* Only for the count printed below; written once per worker, not per task. */
    const uint64_t me = UINT64_C(1) << (LACE_WORKER_ID % 64);
    if ((atomic_load_explicit(&arena_tree_workers, memory_order_relaxed) & me) == 0)
        atomic_fetch_or(&arena_tree_workers, me);
    test_assert(glimdd_scratch_depth() == 0);
    uint64_t rng = seed;
    if (arena_frame(&rng, 3)) return 1;
    test_assert(glimdd_scratch_depth() == 0);
    if (height == 0) return 0;

    SPAWN(arena_tree, height - 1, 3 * seed + 1);
    const int here = CALL(arena_tree, height - 1, 3 * seed + 2);
    const int there = SYNC(arena_tree);
    test_assert(glimdd_scratch_depth() == 0);
    return here | there;
}

/* The arena part of M7 on the workers Lace has. */
TASK_0(int, m7_arena)
{
    size_t first_chunk = 0;
    if (arena_lifo()) return 1;
    if (arena_growth(&first_chunk)) return 1;
    if (arena_stable(UINT64_C(0x123456789ABCDEF))) return 1;
#ifndef NDEBUG
    if (arena_debug_fill()) return 1;
#endif
#ifdef TEST_ASAN
    if (arena_poison()) return 1;
#endif
    if (arena_each_worker()) return 1;
    if (arena_lines()) return 1;

    atomic_store(&arena_tree_workers, 0);
    glimdd_scratch_quit();
    if (CALL(arena_tree, 8, UINT64_C(0xFEDCBA987654321))) return 1;
    test_assert(glimdd_scratch_depth() == 0);

    if (arena_each_quit(first_chunk)) return 1;

    test_assert(arena_first_chunk() == first_chunk);
    glimdd_scratch_quit();

    printf("M7 arena, on %u worker(s): first chunk %zu bytes; the task tree ran on %d\n",
           lace_workers(), first_chunk, __builtin_popcountll(atomic_load(&arena_tree_workers)));
    return 0;
}

/* --- M7, the arena: what stops a run --------------------------------------- */

#ifdef TEST_ASAN
/*
 * A run that stops leaves its arena behind, held through its thread's TLS. In a
 * forked child LeakSanitizer may not find that thread (it looks it up by the id
 * it had before the fork) and call the arena a leak, so the child leaves before
 * LeakSanitizer looks, whose own atexit handler runs after this one. So under
 * ASan any exit() of a child reads as status 1; the other builds see the real one.
 */
static void
arena_leave(void)
{
    _exit(1);
}
#endif

/*
 * Run body(arg) in a child, its stderr in a pipe; it must end with the exit
 * status, and with status 0 say nothing and otherwise say <text>. Run before
 * Lace starts, or after it stopped, so that the fork copies a single thread.
 * What the child said stays in child_out.
 */
static char child_out[4096];

static int
arena_child(void (*body)(const void *), const void *arg, int status, const char *text,
            const char *what)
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
        if (atexit(arena_leave) != 0) _exit(2);
#endif
        body(arg);
        _exit(0);
    }
    close(fd[1]);

    char *const out = child_out;
    size_t len = 0;
    for (;;) {
        const ssize_t r = read(fd[0], out + len, sizeof(child_out) - 1 - len);
        if (r <= 0) break;
        len += (size_t)r;
    }
    out[len] = '\0';
    close(fd[0]);

    int st = 0;
    test_assert(waitpid(pid, &st, 0) == pid);
    const bool said = status == 0 ? len == 0 : strstr(out, text) != NULL;
    if (!WIFEXITED(st) || WEXITSTATUS(st) != status || !said) {
        fprintf(stderr, "%s: wanted exit status %d saying \"%s\"; wait status %d, it said:\n%s\n",
                what, status, status == 0 ? "" : text, st, out);
        return 1;
    }
    return 0;
}

typedef struct {
    const char *limit;      /* GLIMDD_SCRATCH_MAX, NULL for none */
    size_t request[3];
    unsigned nrequests;
    int status;
    const char *text;       /* what it says; NULL: it names the last request */
} arena_stop_t;

static void
arena_stop_body(const void *arg)
{
    const arena_stop_t *c = (const arena_stop_t *)arg;
    if (c->limit == NULL) unsetenv("GLIMDD_SCRATCH_MAX");
    else setenv("GLIMDD_SCRATCH_MAX", c->limit, 1);
    (void)glimdd_scratch_open();
    for (unsigned i = 0; i < c->nrequests; i++)
        memset(glimdd_scratch_alloc(c->request[i]), 0x5a, c->request[i]);
}

#define ARENA_GIB ((size_t)1 << 30)
#define ARENA_BAD_LIMIT "GLIMDD_SCRATCH_MAX must be"

/* The first chunk has 64 KiB, or the limit if that is less. */
static const arena_stop_t arena_stops[] = {
    /* The default limit, tested only as refusals, which allocate nothing. */
    { NULL, { ARENA_GIB + 1 }, 1, 1, NULL },
    { NULL, { ARENA_GIB }, 1, 1, NULL },                /* the first chunk counts */
    { NULL, { SIZE_MAX }, 1, 1, NULL },                 /* rounding it must not wrap */
    { NULL, { SIZE_MAX - 7 }, 1, 1, NULL },
    /* Chunks are appended up to the limit exactly, and not past it. */
    { "1048576", { 2097152 }, 1, 1, NULL },
    { "1048576", { 1048576 }, 1, 1, NULL },
    { "1048576", { 524288, 458752 }, 2, 0, NULL },
    { "1048576", { 524288, 458752, 1 }, 3, 1, NULL },
    { "1048576", { 524288, 458753 }, 2, 1, NULL },
    /* A doubling that the limit cuts short still serves what fits. */
    { "100000", { 65536, 34464 }, 2, 0, NULL },
    { "100000", { 65536, 34465 }, 2, 1, NULL },
    { "100000", { 65536, 16, 34448 }, 3, 0, NULL },
    /* A limit below the first chunk. */
    { "4096", { 4096 }, 1, 0, NULL },
    { "4096", { 4097 }, 1, 1, NULL },
    { "4096", { 4096, 1 }, 2, 1, NULL },
    { "15", { 1 }, 1, 1, NULL },
    /* A limit that means nothing stops the first frame. */
    { "0", { 16 }, 1, 1, ARENA_BAD_LIMIT },
    { "12x", { 16 }, 1, 1, ARENA_BAD_LIMIT },
    { "-1", { 16 }, 1, 1, ARENA_BAD_LIMIT },
    { "", { 16 }, 1, 1, ARENA_BAD_LIMIT },
    { " 5", { 16 }, 1, 1, ARENA_BAD_LIMIT },
    { "99999999999999999999", { 16 }, 1, 1, ARENA_BAD_LIMIT },
    { "18446744073709551615", { 16 }, 1, 1, ARENA_BAD_LIMIT },
};

#ifndef NDEBUG
static void
arena_on_abort(int sig)
{
    (void)sig;
    _exit(3);
}

/* Each breaks the rules; the arena's Debug asserts must say so. */
static void
arena_close_twice(const void *arg)
{
    (void)arg;
    signal(SIGABRT, arena_on_abort);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_scratch_close(f);
    glimdd_scratch_close(f);
}

static void
arena_close_outer_first(const void *arg)
{
    (void)arg;
    signal(SIGABRT, arena_on_abort);
    const glimdd_frame_t f = glimdd_scratch_open();
    (void)glimdd_scratch_open();
    glimdd_scratch_close(f);
}

static void
arena_alloc_no_frame(const void *arg)
{
    (void)arg;
    signal(SIGABRT, arena_on_abort);
    glimdd_scratch_close(glimdd_scratch_open());
    (void)glimdd_scratch_alloc(16);
}

static void
arena_alloc_no_arena(const void *arg)
{
    (void)arg;
    signal(SIGABRT, arena_on_abort);
    (void)glimdd_scratch_alloc(16);
}

static void
arena_quit_in_frame(const void *arg)
{
    (void)arg;
    signal(SIGABRT, arena_on_abort);
    (void)glimdd_scratch_open();
    glimdd_scratch_quit();
}
#endif

static int
m7_arena_stops(void)
{
    const size_t n = sizeof(arena_stops) / sizeof(arena_stops[0]);
    for (size_t i = 0; i < n; i++) {
        const arena_stop_t *c = &arena_stops[i];
        char want[64], what[128];
        snprintf(want, sizeof(want), "request of %zu bytes", c->request[c->nrequests - 1]);
        snprintf(what, sizeof(what), "stop case %zu (limit %s)", i, c->limit == NULL ? "unset" : c->limit);
        if (arena_child(arena_stop_body, c, c->status, c->text == NULL ? want : c->text, what)) return 1;
    }
#ifndef NDEBUG
    if (arena_child(arena_close_twice, NULL, 3, "depth", "close twice")) return 1;
    if (arena_child(arena_close_outer_first, NULL, 3, "depth", "close the outer frame first")) return 1;
    if (arena_child(arena_alloc_no_frame, NULL, 3, "depth", "alloc outside a frame")) return 1;
    if (arena_child(arena_alloc_no_arena, NULL, 3, "a != NULL", "alloc before the first frame")) return 1;
    if (arena_child(arena_quit_in_frame, NULL, 3, "depth", "quit with a frame open")) return 1;
    printf("M7 arena: %zu stop cases and 5 misuses\n", n);
#else
    printf("M7 arena: %zu stop cases (the misuses are Debug asserts)\n", n);
#endif
    return 0;
}

/* A thread that is no worker has an arena too: quit frees it, Lace or no Lace. */
static int
m7_arena_off_worker(void)
{
    test_assert(glimdd_scratch_depth() == 0);
    const size_t first_chunk = arena_first_chunk();
    test_assert(glimdd_scratch_depth() == 0);
    arena_mark(first_chunk);
    test_assert(!arena_is_new(first_chunk));
    glimdd_scratch_quit();
    test_assert(glimdd_scratch_depth() == 0);
    test_assert(arena_is_new(first_chunk));
    glimdd_scratch_quit();
    return 0;
}

/*
 * The arena's own blocks come from sylvan_alloc_padded (design 4.4): its header, and each chunk rounded up to
 * whole lines, so that no other allocation shares a line with what the owner writes. Neither shows in what the
 * arena hands out (D23), and a reader of the header would be scratch.c's, so this asks the heap: a thread with
 * no arena opens a frame, and the heap must then hold exactly what sylvan_alloc_padded takes for a block of one
 * line, which the header's seven words fill, and for the first chunk, its words (ARENA_HEAD) and, under a limit of
 * ARENA_PADDED_CAP bytes, that many (stretched under ASan); and give it all back at quit. A header from calloc
 * takes less. So does a chunk not rounded up to a line under ASan's count, which is of the bytes asked for: the
 * limit is chosen so that the chunk's bytes are no whole lines in either layout (16 + 272 and 128 + 2 x 272).
 * macOS's zones round a block aligned to a line up to whole lines themselves, so there a chunk not rounded up
 * takes as much, and shares no line either. Off a worker, before Lace starts, so that nothing else allocates.
 * Only where the heap's count is exact: macOS's zones, and a sanitizer's own count there (glibc's mallinfo2
 * counts its thread caches as in use).
 */
#define ARENA_PADDED_CAP 272

#if defined(__APPLE__)
#if defined(TEST_ASAN) || defined(TEST_TSAN)
extern size_t __sanitizer_get_current_allocated_bytes(void);
#endif

static uint64_t
heap_in_use(void)
{
#if defined(TEST_ASAN) || defined(TEST_TSAN)
    return __sanitizer_get_current_allocated_bytes();
#else
    malloc_statistics_t st;
    malloc_zone_statistics(NULL, &st);
    return st.size_in_use;
#endif
}

static int
arena_padded_blocks(void)
{
    test_assert(glimdd_scratch_depth() == 0);
    glimdd_scratch_quit();
    char limit[32];
    snprintf(limit, sizeof(limit), "%d", ARENA_PADDED_CAP);
    test_assert(setenv("GLIMDD_SCRATCH_MAX", limit, 1) == 0);

    /* What sylvan_alloc_padded takes for a line and for the chunk, the second time: TSan's allocator counts its own
     * records of a size class at the first block of it. */
    uint64_t r0 = 0, r1 = 0;
    for (int pass = 0; pass < 2; pass++) {
        r0 = heap_in_use();
        void *h = sylvan_alloc_padded(1);
        void *c = sylvan_alloc_padded(ARENA_HEAD + ARENA_STRETCH * ARENA_PADDED_CAP);
        test_assert(h != NULL && c != NULL);
        r1 = heap_in_use();
        sylvan_free_padded(c);
        sylvan_free_padded(h);
    }

    /* What a new arena takes, and gives back. */
    const uint64_t a0 = heap_in_use();
    const glimdd_frame_t f = glimdd_scratch_open();
    const uint64_t a1 = heap_in_use();
    glimdd_scratch_close(f);
    glimdd_scratch_quit();
    const uint64_t a2 = heap_in_use();
    test_assert(unsetenv("GLIMDD_SCRATCH_MAX") == 0);
    if (a1 - a0 != r1 - r0 || a2 != a0) {
        fprintf(stderr, "M7 arena: a new arena took %" PRIu64 " bytes of the heap and gave back %" PRIu64 ", where sylvan_alloc_padded "
                        "takes %" PRIu64 " for a line and a chunk of %d bytes\n", a1 - a0, a1 - a2, r1 - r0, ARENA_PADDED_CAP);
        return 1;
    }
    printf("M7 arena: a new arena's header and first chunk take %" PRIu64 " bytes of the heap, as sylvan_alloc_padded does for a line "
           "and for the chunk, and quit gives them back\n", a1 - a0);
    return 0;
}
#else
static int
arena_padded_blocks(void)
{
    printf("M7 arena: the heap's count of a new arena NOT RUN on this system (macOS only)\n");
    return 0;
}
#endif

/* --- Z_N and Howell forms: the test's own arithmetic ----------------------- */

/*
 * The oracles of M1, M3 and M3w reduce and multiply with uint64 arithmetic and %,
 * never through the library, and take nothing from a form but its lanes and piv[].
 * Nothing below needs Lace, so these parts run off a worker; each ends with
 * glimdd_scratch_quit().
 */

/*
 * The close of a frame of the test's own. Every library routine that ran in it must
 * have closed its own frames, or the depth is off. Only Debug's glimdd_scratch_close
 * looks at that and Release's would hide it, so this does, on every path the parts take.
 */
#define FRAME_CLOSE(f)                                                                       \
    do {                                                                                     \
        test_assert(glimdd_scratch_depth() == (f).depth + 1);                                \
        glimdd_scratch_close(f);                                                             \
    } while (0)

/*
 * A routine returned the rank of its form. A function, not rank == M->nrows at the call:
 * the operands of == can be evaluated in either order, and the routine sets nrows.
 */
static bool
rank_ok(uint32_t rank, const glimdd_mat_t *M)
{
    return rank == M->nrows;
}

/*
 * For runs by hand; the defaults are what ctest runs. GLIMDD_TEST_SEED and
 * GLIMDD_TEST_SCALE (a factor on the random modules) go deeper, GLIMDD_TEST_PARTS
 * (say "m3w,m4"; also m5, m5stops, m5misuse, lcoset, m6, m7, m8, statics) runs some of the parts, to
 * see what each one catches by itself (the arena part runs whatever it says), and GLIMDD_TEST_WORKERS
 * (1 to 8, by default 1) is the Lace workers of every session but those that set their own: M6's
 * marks and M7's concurrency part on 8, and the statics part on 1.
 */
static uint64_t test_seed = UINT64_C(20261106);
static uint32_t test_scale = 1;
static const char *test_parts = NULL;

static bool
test_part(const char *name)
{
    if (test_parts == NULL) return true;
    const size_t n = strlen(name);
    for (const char *s = test_parts; (s = strstr(s, name)) != NULL; s += n)
        if ((s == test_parts || s[-1] == ',') && (s[n] == ',' || s[n] == '\0')) return true;
    return false;
}

static uint64_t
rnd_below(uint64_t *rng, uint64_t n)
{
    return arena_rnd(rng) % n;
}

static double
now_seconds(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static uint32_t
own_gcd(uint32_t a, uint32_t b)
{
    while (b != 0) {
        const uint32_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static uint32_t
own_omega(uint64_t n)
{
    uint32_t count = 0;
    for (uint64_t d = 2; d * d <= n; d++) {
        while (n % d == 0) {
            n /= d;
            count++;
        }
    }
    return n > 1 ? count + 1 : count;
}

/* (d - t x) mod N. */
static uint32_t
own_submul(uint32_t N, uint32_t d, uint32_t t, uint32_t x)
{
    return (uint32_t)(((uint64_t)d % N + N - ((uint64_t)t * x) % N) % N);
}

static uint32_t
own_lead(const glimdd_dig_t *r, uint32_t n)
{
    uint32_t c = 0;
    while (c < n && r[c] == 0) c++;
    return c;
}

static bool
own_is_zero(const glimdd_dig_t *x, uint32_t n)
{
    return own_lead(x, n) == n;
}

static glimdd_dig_t *
dig_alloc(uint32_t n)
{
    return (glimdd_dig_t *)glimdd_scratch_alloc((size_t)n * sizeof(glimdd_dig_t));
}

/* x reduced by the rows of the echelon matrix H from row <from> on: x_c mod p at each pivot. */
static void
own_reduce(uint32_t N, const glimdd_mat_t *H, uint32_t from, glimdd_dig_t *x)
{
    for (uint32_t j = 0; j < H->ncols; j++) x[j] = (glimdd_dig_t)(x[j] % N);
    for (uint32_t i = from; i < H->nrows; i++) {
        const glimdd_dig_t *r = glimdd_mat_row(H, i);
        const uint32_t c = own_lead(r, H->ncols);
        const uint32_t t = x[c] / (uint32_t)r[c];
        if (t == 0) continue;
        for (uint32_t j = c; j < H->ncols; j++) x[j] = (glimdd_dig_t)own_submul(N, x[j], t, r[j]);
    }
}

/* b = sum_i c_i A_i, over the first s rows of A. */
static void
own_combo(uint32_t N, const glimdd_dig_t *c, const glimdd_mat_t *A, uint32_t s, glimdd_dig_t *b)
{
    for (uint32_t j = 0; j < A->ncols; j++) {
        uint64_t sum = 0;
        for (uint32_t i = 0; i < s; i++) sum = (sum + (uint64_t)c[i] * glimdd_mat_row(A, i)[j]) % N;
        b[j] = (glimdd_dig_t)sum;
    }
}

/* The sum over the pivots p of Omega(N/p). */
static uint64_t
own_length(uint32_t N, const glimdd_mat_t *H)
{
    uint64_t length = 0;
    for (uint32_t i = 0; i < H->nrows; i++) {
        const glimdd_dig_t *r = glimdd_mat_row(H, i);
        length += own_omega(N / (uint32_t)r[own_lead(r, H->ncols)]);
    }
    return length;
}

/* The product over the pivots p of N/p, saturated. */
static uint64_t
own_size(uint32_t N, const glimdd_mat_t *H)
{
    uint64_t size = 1;
    for (uint32_t i = 0; i < H->nrows; i++) {
        const glimdd_dig_t *r = glimdd_mat_row(H, i);
        const uint64_t m = N / (uint32_t)r[own_lead(r, H->ncols)];
        if (size > UINT64_MAX / m) return UINT64_MAX;
        size *= m;
    }
    return size;
}

/*
 * H has the shape of a Howell form, by which a form is pinned once it also spans the
 * right module: no zero rows, pivots strictly increasing and dividing N, each entry in a
 * pivot's column on an earlier row below that pivot, the Howell property ((N/p_i) h_i
 * reduces to 0 by the later rows), and piv[] as the entries say.
 */
static int
own_form(uint32_t N, const glimdd_mat_t *H)
{
    if (N == 1) test_assert(H->nrows == 0);
    uint32_t last = 0;
    for (uint32_t i = 0; i < H->nrows; i++) {
        const glimdd_dig_t *r = glimdd_mat_row(H, i);
        const uint32_t c = own_lead(r, H->ncols);
        test_assert(c < H->ncols);
        test_assert(H->piv[i] == c);
        test_assert(i == 0 || c > last);
        last = c;
        const uint32_t p = r[c];
        test_assert(N % p == 0);
        for (uint32_t j = 0; j < H->ncols; j++) test_assert((uint32_t)r[j] < N);
        for (uint32_t k = 0; k < i; k++) test_assert((uint32_t)glimdd_mat_row(H, k)[c] < p);
    }
    for (uint32_t i = H->nrows; i < H->cap; i++) test_assert(H->piv[i] == GLIMDD_NOPIV);

    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *x = dig_alloc(H->ncols);
    for (uint32_t i = 0; i < H->nrows; i++) {
        const glimdd_dig_t *r = glimdd_mat_row(H, i);
        const uint32_t m = N / (uint32_t)r[own_lead(r, H->ncols)];
        for (uint32_t j = 0; j < H->ncols; j++) x[j] = (glimdd_dig_t)(((uint64_t)m * r[j]) % N);
        own_reduce(N, H, i + 1, x);
        test_assert(own_is_zero(x, H->ncols));
    }
    FRAME_CLOSE(f);
    return 0;
}

static bool
same_form(const glimdd_mat_t *A, const glimdd_mat_t *B)
{
    if (A->nrows != B->nrows || A->ncols != B->ncols) return false;
    for (uint32_t i = 0; i < A->nrows; i++) {
        if (A->piv[i] != B->piv[i]) return false;
        const size_t bytes = (size_t)A->ncols * sizeof(glimdd_dig_t);
        if (memcmp(glimdd_mat_row(A, i), glimdd_mat_row(B, i), bytes) != 0) return false;
    }
    return true;
}

/* A copy of the rows and pivots of A, with room for <cap> rows. */
static glimdd_mat_t
mat_dup(const glimdd_mat_t *A, uint32_t cap)
{
    glimdd_mat_t B = glimdd_mat_alloc(cap, A->ncols);
    for (uint32_t i = 0; i < A->nrows; i++) {
        memcpy(glimdd_mat_row(&B, i), glimdd_mat_row(A, i), (size_t)A->ncols * sizeof(glimdd_dig_t));
        B.piv[i] = A->piv[i];
    }
    B.nrows = A->nrows;
    return B;
}

static void
show_matrix(const char *what, const glimdd_mat_t *A)
{
    fprintf(stderr, "%s, %u rows over %u columns:\n", what, A->nrows, A->ncols);
    for (uint32_t i = 0; i < A->nrows; i++) {
        for (uint32_t j = 0; j < A->ncols; j++) fprintf(stderr, " %u", (unsigned)glimdd_mat_row(A, i)[j]);
        fprintf(stderr, "\n");
    }
}

typedef glimdd_howell_engine_t engine_t;

/* --- A second row type: the driver on rows that are not the matrix's lanes ------- */

/*
 * What M8's bit-sliced engine needs of the driver (design 1.5): rows that live apart from
 * A. Here they are uint32 lanes in a block of the routine's frame, behind a handle that is
 * no pointer, and row_open scrubs A's lanes: a routine that read them under elimination,
 * or that did not write the rows back, gives a wrong form. It takes every N and runs the
 * parts of an engine (howell_parts).
 */
typedef struct {
    const glimdd_zn_t *Z;
    uint32_t *lanes;
    uint32_t ncols;
} drv_ctx_t;

typedef struct {
    uint32_t *l;
} drv_row_t;

static inline drv_row_t
row_at(const drv_ctx_t *C, uint32_t i)
{
    const drv_row_t r = { C->lanes + (size_t)i * C->ncols };
    return r;
}

static inline void
row_open(drv_ctx_t *C, const glimdd_zn_t *Z, const glimdd_mat_t *A)
{
    C->Z = Z;
    C->ncols = A->ncols;
    C->lanes = (uint32_t *)glimdd_scratch_alloc((size_t)A->cap * A->ncols * sizeof(uint32_t));
    for (uint32_t i = 0; i < A->nrows; i++) {
        glimdd_dig_t *r = glimdd_mat_row(A, i);
        for (uint32_t j = 0; j < A->ncols; j++) {
            row_at(C, i).l[j] = zn_red(Z, r[j]);
            r[j] = 0x5a5a;
        }
    }
}

static inline void
row_close(const drv_ctx_t *C, const glimdd_mat_t *A, uint32_t n)
{
    for (uint32_t i = 0; i < n; i++) {
        glimdd_dig_t *r = glimdd_mat_row(A, i);
        for (uint32_t j = 0; j < C->ncols; j++) r[j] = (glimdd_dig_t)row_at(C, i).l[j];
    }
}

static inline drv_row_t
row_temp(const drv_ctx_t *C)
{
    const drv_row_t r = { (uint32_t *)glimdd_scratch_alloc((size_t)C->ncols * sizeof(uint32_t)) };
    return r;
}

static inline void
row_export(const drv_ctx_t *C, drv_row_t r, uint32_t from, glimdd_dig_t *x)
{
    for (uint32_t j = from; j < C->ncols; j++) x[j - from] = (glimdd_dig_t)r.l[j];
}

static inline uint32_t
row_get(const drv_ctx_t *C, drv_row_t r, uint32_t c)
{
    (void)C;
    return r.l[c];
}

static inline uint32_t
row_lead(const drv_ctx_t *C, drv_row_t r, uint32_t from)
{
    uint32_t c = from;
    while (c < C->ncols && r.l[c] == 0) c++;
    return c;
}

static inline int
row_is_zero(const drv_ctx_t *C, drv_row_t r, uint32_t from)
{
    return row_lead(C, r, from) == C->ncols;
}

static inline void
row_copy(const drv_ctx_t *C, drv_row_t dst, drv_row_t src)
{
    for (uint32_t j = 0; j < C->ncols; j++) dst.l[j] = src.l[j];
}

static inline void
row_axpy(const drv_ctx_t *C, drv_row_t dst, uint32_t t, drv_row_t src, uint32_t from)
{
    for (uint32_t j = from; j < C->ncols; j++) dst.l[j] = zn_sub(C->Z, dst.l[j], zn_mul(C->Z, t, src.l[j]));
}

static inline void
row_scale(const drv_ctx_t *C, drv_row_t r, uint32_t u, uint32_t from)
{
    for (uint32_t j = from; j < C->ncols; j++) r.l[j] = zn_mul(C->Z, u, r.l[j]);
}

static inline uint32_t
row_pick_chain(const drv_ctx_t *C, const uint32_t *work, uint32_t n, uint32_t c, uint32_t *v)
{
    uint32_t at = GLIMDD_NOPIV, least = UINT32_MAX;
    for (uint32_t i = 0; i < n; i++) {
        const uint32_t x = row_get(C, row_at(C, work[i]), c);
        if (x == 0) continue;
        const uint32_t val = zn_val(C->Z, x);
        if (val < least) {
            at = i;
            least = val;
        }
    }
    *v = least;
    return at;
}

static inline void
row_mul_pow(const drv_ctx_t *C, drv_row_t r, uint32_t j, uint32_t from)
{
    row_scale(C, r, zn_ppow(C->Z, j), from);
}

static inline void
row_combine2(const drv_ctx_t *C, drv_row_t r1, drv_row_t r2, uint32_t s, uint32_t t, uint32_t u, uint32_t v,
             uint32_t from)
{
    for (uint32_t j = from; j < C->ncols; j++) {
        const uint32_t a = r1.l[j], b = r2.l[j];
        r1.l[j] = zn_add(C->Z, zn_mul(C->Z, s, a), zn_mul(C->Z, t, b));
        r2.l[j] = zn_add(C->Z, zn_mul(C->Z, u, a), zn_mul(C->Z, v, b));
    }
}

static inline void
row_mul(const drv_ctx_t *C, drv_row_t r, uint32_t a, uint32_t from)
{
    row_scale(C, r, a, from);
}

#define GLIMDD_DRV(name) apart_##name
#include "qsylvan_glimdd_howell_driver.inc"
#undef GLIMDD_DRV

static bool
apart_accepts(const glimdd_zn_t *Z)
{
    (void)Z;
    return true;
}

/* hreduce, hmember and hsolve read dense forms, so they are the library's on any row type. */
static const engine_t apart_engine = {
    "uint32 apart", apart_accepts, apart_howell, glimdd_hreduce, glimdd_hmember, apart_hsum,
    apart_hcap, apart_hkernel, apart_hsolver, glimdd_hsolve, apart_hdual,
};

/* Whether E refuses no N, so that a part must not skip anything on it. */
static bool
takes_every_N(const engine_t *E)
{
    return E == &glimdd_howell_engines[0] || E == &apart_engine;
}

/*
 * The first engine is the library's routines, which work for every N. If it refused some
 * N, the parts would skip that N and say nothing, so this looks at the whole range.
 */
static int
first_engine_accepts(void)
{
    const engine_t *E0 = &glimdd_howell_engines[0];
    for (uint32_t N = 1; N <= 65536; N++) {
        glimdd_zn_t Z, Zx;
        zn_init(&Z, N);
        zn_init_xgcd(&Zx, N);
        test_assert(E0->accepts(&Z));
        test_assert(E0->accepts(&Zx));
    }
    return 0;
}

/* The large N: products of two lanes near 2^32, on every path (design 5.3). */
static const uint32_t large_Ns[] = { 65535, 65521, 49152, 65536 };
#define LARGE_NS (sizeof(large_Ns) / sizeof(large_Ns[0]))

/* --- Generating sets, in lanes the test writes itself ---------------------- */

#define GENS_ROWS 40
#define GENS_COLS 32

typedef struct {
    uint32_t s, w;
    glimdd_dig_t v[GENS_ROWS][GENS_COLS];
} gens_t;

/* A matrix of the rows of g, with <spare> more rows allocated. */
static glimdd_mat_t
gens_mat(const gens_t *g, uint32_t spare)
{
    glimdd_mat_t A = glimdd_mat_alloc(g->s + spare, g->w);
    for (uint32_t i = 0; i < g->s; i++)
        memcpy(glimdd_mat_row(&A, i), g->v[i], (size_t)g->w * sizeof(glimdd_dig_t));
    A.nrows = g->s;
    return A;
}

static void
gens_from_mat(gens_t *g, const glimdd_mat_t *A)
{
    g->s = A->nrows;
    g->w = A->ncols;
    for (uint32_t i = 0; i < A->nrows; i++)
        memcpy(g->v[i], glimdd_mat_row(A, i), (size_t)A->ncols * sizeof(glimdd_dig_t));
}

static glimdd_dig_t *
gens_append(gens_t *g)
{
    if (g->s >= GENS_ROWS) abort();
    return g->v[g->s++];
}

static void
gens_shuffle(uint64_t *rng, gens_t *g)
{
    for (uint32_t i = g->s; i > 1; i--) {
        const uint32_t j = (uint32_t)rnd_below(rng, i);
        for (uint32_t k = 0; k < g->w; k++) {
            const glimdd_dig_t t = g->v[i - 1][k];
            g->v[i - 1][k] = g->v[j][k];
            g->v[j][k] = t;
        }
    }
}

static uint32_t
rnd_unit(uint64_t *rng, uint32_t N)
{
    if (N == 1) return 0;
    for (;;) {
        const uint32_t u = (uint32_t)rnd_below(rng, N);
        if (own_gcd(u, N) == 1) return u;
    }
}

/* The same span: 3 s + 2 random elementary row operations. */
static void
gens_unimodular(uint64_t *rng, uint32_t N, gens_t *g)
{
    if (g->s == 0) return;
    for (uint32_t step = 0; step < 3 * g->s + 2; step++) {
        const uint32_t i = (uint32_t)rnd_below(rng, g->s);
        switch (rnd_below(rng, 3)) {
        case 0: {
            if (g->s == 1) break;
            const uint32_t j = (i + 1 + (uint32_t)rnd_below(rng, g->s - 1)) % g->s;
            const uint64_t t = rnd_below(rng, N);
            for (uint32_t k = 0; k < g->w; k++)
                g->v[i][k] = (glimdd_dig_t)((g->v[i][k] + t * g->v[j][k]) % N);
            break;
        }
        case 1: {
            const uint64_t u = rnd_unit(rng, N);
            for (uint32_t k = 0; k < g->w; k++) g->v[i][k] = (glimdd_dig_t)((u * g->v[i][k]) % N);
            break;
        }
        default: {
            const uint32_t j = (uint32_t)rnd_below(rng, g->s);
            for (uint32_t k = 0; k < g->w; k++) {
                const glimdd_dig_t t = g->v[i][k];
                g->v[i][k] = g->v[j][k];
                g->v[j][k] = t;
            }
            break;
        }
        }
    }
}

/* Appends a random combination of the rows of <from> to g. */
static void
gens_append_combo(uint64_t *rng, uint32_t N, gens_t *g, const gens_t *from)
{
    glimdd_dig_t *r = gens_append(g);
    memset(r, 0, sizeof(g->v[0]));
    for (uint32_t i = 0; i < from->s; i++) {
        const uint64_t c = rnd_below(rng, N);
        for (uint32_t k = 0; k < g->w; k++) r[k] = (glimdd_dig_t)((r[k] + c * from->v[i][k]) % N);
    }
}

/* One of the prime factors of N, with multiplicity; 1 at N = 1. */
static uint32_t
rnd_prime(uint64_t *rng, uint32_t N)
{
    uint32_t primes[16], n = 0, rest = N;
    for (uint32_t d = 2; d * d <= rest; d++) {
        while (rest % d == 0) {
            primes[n++] = d;
            rest /= d;
        }
    }
    if (rest > 1) primes[n++] = rest;
    return n == 0 ? 1 : primes[rnd_below(rng, n)];
}

/* A random row of one of the reference test's kinds, in [0, N). */
static void
rand_row(uint64_t *rng, uint32_t N, uint32_t w, glimdd_dig_t *r)
{
    for (uint32_t j = 0; j < w; j++) r[j] = (glimdd_dig_t)rnd_below(rng, N);
    switch (rnd_below(rng, 7)) {
    case 1: {   /* a divisor of N times the row */
        uint64_t d = 1, rest = N;
        for (uint32_t i = 0; i < 16 && rest > 1; i++) {
            const uint32_t p = rnd_prime(rng, (uint32_t)rest);
            rest /= p;
            if (rnd_below(rng, 2) == 0) d *= p;
        }
        for (uint32_t j = 0; j < w; j++) r[j] = (glimdd_dig_t)((d * r[j]) % N);
        break;
    }
    case 2:     /* sparse */
        for (uint32_t j = 0; j < w; j++)
            if (rnd_below(rng, 10) >= 4) r[j] = 0;
        break;
    case 3: {   /* leading zeros */
        const uint32_t z = (uint32_t)rnd_below(rng, w);
        for (uint32_t j = 0; j < z; j++) r[j] = 0;
        break;
    }
    case 4:     /* the first column annihilated by 2, when N is even */
        r[0] = (glimdd_dig_t)(((uint64_t)r[0] * (N % 2 == 0 ? N / 2 : N)) % N);
        break;
    case 5: {   /* in the socle of a prime */
        const uint32_t p = rnd_prime(rng, N);
        for (uint32_t j = 0; j < w; j++)
            r[j] = (glimdd_dig_t)(((uint64_t)(N / p) * (r[j] % p)) % N);
        break;
    }
    case 6: {   /* a unit times the row */
        const uint64_t u = rnd_unit(rng, N);
        for (uint32_t j = 0; j < w; j++) r[j] = (glimdd_dig_t)((u * r[j]) % N);
        break;
    }
    default:
        break;
    }
}

/*
 * The order of row r, and a generating set of 0 to max_rows rows of mixed kinds, a
 * quarter of them combinations of earlier ones. With <capped>, each row is cut down by
 * primes of N until the product of the orders stays within 2^15: small modules at a
 * large N, which random rows alone hardly ever give.
 */
static uint64_t
row_order(uint32_t N, uint32_t w, const glimdd_dig_t *r)
{
    uint32_t d = N;
    for (uint32_t j = 0; j < w; j++) d = own_gcd(d, r[j] % N);
    return N / d;
}

static void
rand_gens(uint64_t *rng, uint32_t N, uint32_t w, uint32_t max_rows, bool capped, gens_t *g)
{
    g->w = w;
    g->s = 0;
    const uint32_t s = (uint32_t)rnd_below(rng, max_rows + 1);
    uint64_t bound = 1;
    for (uint32_t i = 0; i < s; i++) {
        if (g->s > 0 && rnd_below(rng, 4) == 0) {
            const gens_t from = *g;
            gens_append_combo(rng, N, g, &from);
            continue;
        }
        glimdd_dig_t *r = gens_append(g);
        rand_row(rng, N, w, r);
        if (capped) {
            while (bound * row_order(N, w, r) > (UINT64_C(1) << 15)) {
                const uint64_t p = rnd_prime(rng, N);
                for (uint32_t j = 0; j < w; j++) r[j] = (glimdd_dig_t)((p * r[j]) % N);
            }
            bound *= row_order(N, w, r);
        }
    }
}

/* The fixed generating sets of the reference test's large-N stage, and of M3. */
static void
gens_zero_rows(uint32_t N, uint32_t w, gens_t *g)
{
    g->w = w;
    g->s = 2;
    for (uint32_t j = 0; j < w; j++) {
        g->v[0][j] = 0;
        g->v[1][j] = (glimdd_dig_t)N;   /* 0 in a lane at N = 65536, where N does not fit */
    }
}

static void
gens_identity(uint32_t w, gens_t *g)
{
    g->w = w;
    g->s = w;
    for (uint32_t i = 0; i < w; i++)
        for (uint32_t j = 0; j < w; j++) g->v[i][j] = (glimdd_dig_t)(i == j);
}

/* Another generating set of the module of g, whose form is H. */
#define ALT_KINDS 7

static void
alt_gens(uint64_t *rng, uint32_t kind, uint32_t N, const gens_t *g, const glimdd_mat_t *H, gens_t *out)
{
    switch (kind) {
    case 0:     /* shuffled */
        *out = *g;
        gens_shuffle(rng, out);
        break;
    case 1:     /* random unimodular row operations */
        *out = *g;
        gens_unimodular(rng, N, out);
        break;
    case 2:     /* with dependent rows and a zero row */
        *out = *g;
        for (uint32_t i = 0; i < 3; i++) gens_append_combo(rng, N, out, g);
        memset(gens_append(out), 0, sizeof(out->v[0]));
        gens_shuffle(rng, out);
        break;
    case 3:     /* lanes above N, where they fit */
        *out = *g;
        for (uint32_t i = 0; i < out->s; i++) {
            for (uint32_t j = 0; j < out->w; j++) {
                const uint32_t v = out->v[i][j] % N;
                out->v[i][j] = (glimdd_dig_t)(v + N * rnd_below(rng, (65535 - v) / N + 1));
            }
        }
        break;
    case 4:     /* the form itself */
        gens_from_mat(out, H);
        break;
    case 5:     /* the form, shuffled */
        gens_from_mat(out, H);
        gens_shuffle(rng, out);
        break;
    default: {  /* the form, scrambled */
        gens_from_mat(out, H);
        const gens_t form = *out;
        gens_unimodular(rng, N, out);
        for (uint32_t i = 0; i < 2; i++) gens_append_combo(rng, N, out, &form);
        break;
    }
    }
}

/* The Howell form of g, as E computes it; the matrix has room for no more rows. */
static glimdd_mat_t
form_of(const engine_t *E, const glimdd_zn_t *Z, const gens_t *g)
{
    glimdd_mat_t H = gens_mat(g, g->w);
    if (!rank_ok(E->howell(Z, &H), &H)) abort();
    return H;
}

/* Every other generating set of the module gives the form H, byte for byte. */
static int
alt_forms(const engine_t *E, const glimdd_zn_t *Z, uint64_t *rng, const gens_t *g, const glimdd_mat_t *H)
{
    gens_t alt;
    for (uint32_t kind = 0; kind < ALT_KINDS; kind++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        alt_gens(rng, kind, Z->N, g, H, &alt);
        const glimdd_mat_t B = form_of(E, Z, &alt);
        if (!same_form(&B, H)) {
            fprintf(stderr, "over Z_%u, generating set of kind %u:\n", Z->N, kind);
            show_matrix("the form", H);
            show_matrix("this form", &B);
        }
        test_assert(same_form(&B, H));
        FRAME_CLOSE(f);
    }
    return 0;
}

/* --- M1: Z_N by brute force ------------------------------------------------ */

static int
m1_unit(const glimdd_zn_t *Z, uint32_t a)
{
    const uint32_t N = Z->N;
    const uint32_t u = zn_unit_normaliser(Z, a);
    test_assert(u < N || N == 1);
    test_assert(own_gcd(u, N) == 1);
    test_assert(((uint64_t)u * a) % N == own_gcd(a, N) % N);
    return 0;
}

static int
m1_xgcd(uint32_t a, uint32_t b)
{
    int64_t s, t;
    const uint32_t g = zn_xgcd(a, b, &s, &t);
    test_assert(g == own_gcd(a, b));
    test_assert(s * (int64_t)a + t * (int64_t)b == (int64_t)g);
    test_assert(llabs(s) <= (b > 1 ? (int64_t)b : 1));
    test_assert(llabs(t) <= (a > 1 ? (int64_t)a : 1));
    return 0;
}

/* zn_init over its whole range: the fields, and zn_red on what 5.3 names. */
static int
m1_init_all(void)
{
    uint32_t *spf = (uint32_t *)calloc(65537, sizeof(uint32_t));   /* least prime factors */
    test_assert(spf != NULL);
    for (uint32_t i = 2; i <= 65536; i++) {
        if (spf[i] != 0) continue;
        for (uint32_t j = i; j <= 65536; j += i)
            if (spf[j] == 0) spf[j] = i;
    }
    for (uint32_t N = 1; N <= 65536; N++) {
        glimdd_zn_t Z;
        zn_init(&Z, N);
        test_assert(Z.N == N);
        test_assert(Z.mask == ((N & (N - 1)) == 0 ? N - 1 : 0));
        test_assert(Z.rcp == UINT64_MAX / N + 1);
        uint32_t p = N == 1 ? 0 : spf[N], e = 0, rest = N;
        while (p != 0 && rest % p == 0) {
            rest /= p;
            e++;
        }
        if (rest != 1) p = e = 0;
        test_assert(Z.p == p && Z.e == e);

        const uint64_t edge[] = { 0, 1, N - 1, N, 2 * (uint64_t)N - 1, (uint64_t)(N - 1) * (N - 1),
                                  UINT32_MAX };
        for (size_t i = 0; i < sizeof(edge) / sizeof(edge[0]); i++)
            test_assert(zn_red(&Z, edge[i]) == edge[i] % N);
    }
    free(spf);
    return 0;
}

/* Every operation on every a and b, at every N <= 64. */
static int
m1_small(void)
{
    for (uint32_t N = 1; N <= 64; N++) {
        glimdd_zn_t Z, Zx;
        zn_init(&Z, N);
        zn_init_xgcd(&Zx, N);
        test_assert(Zx.N == N && Zx.mask == Z.mask && Zx.rcp == Z.rcp && Zx.p == 0 && Zx.e == 0);

        test_assert(zn_omega(N) == own_omega(N));
        uint32_t alpha, o;
        zn_two_adic(N, &alpha, &o);
        test_assert((UINT64_C(1) << alpha) * o == N && o % 2 == 1);
        for (uint32_t j = 0, pj = 1; Z.p != 0 && j <= Z.e; j++, pj *= Z.p)
            test_assert(zn_ppow(&Z, j) == pj);

        for (uint32_t a = 0; a < N; a++) {
            if (m1_unit(&Z, a) || m1_unit(&Zx, a)) return 1;
            test_assert(zn_neg(&Z, a) == (N - a) % N);
            if (Z.p != 0) {
                uint32_t v = 0, rest = a;
                while (rest != 0 && rest % Z.p == 0) {
                    rest /= Z.p;
                    v++;
                }
                test_assert(zn_val(&Z, a) == (a == 0 ? Z.e : v));
            }
            const uint32_t g = own_gcd(a, N);
            for (uint32_t b = 0; b < N; b++) {
                if (m1_xgcd(a, b)) return 1;
                test_assert(zn_mul(&Z, a, b) == (a * b) % N);
                test_assert(zn_add(&Z, a, b) == (a + b) % N);
                test_assert(zn_sub(&Z, a, b) == (a + N - b) % N);
                if (b % g == 0) {
                    const uint32_t c = zn_solve_lin(a, b, N);
                    test_assert((c * a) % N == b);
                    for (uint32_t less = 0; less < c; less++) test_assert((less * a) % N != b);
                }
                if (a != 0 && b != 0) {
                    /* The multipliers of a merge, and the determinant -1. */
                    const glimdd_merge_t m = zn_merge(&Z, a, b);
                    const uint32_t d = own_gcd(a, b);
                    test_assert(m.s < N && m.t < N && m.u < N && m.v < N);
                    test_assert((m.s * a + m.t * b) % N == d % N);
                    test_assert((m.u * a + m.v * b) % N == 0);
                    test_assert((m.s * (uint64_t)m.v + (N - m.t) * (uint64_t)m.u + 1) % N == 0);
                }
            }
        }
    }
    for (uint32_t q = 1; q <= 4096; q++) test_assert(zn_omega(q) == own_omega(q));
    return 0;
}

typedef struct {
    uint32_t N, a, b;
    uint32_t g;
    int64_t s, t;
    uint64_t newp_sum, newr_sum;    /* s'x + t'y and (b/g)x + (N-a/g)y, with s', t' mod N and lanes N - 1 */
} merge_vector_t;

/* Pivot pairs whose unreduced sums reach 2^32, whatever path the driver takes at that N. */
static const merge_vector_t merge_vectors[] = {
    { 65535,   632, 65075, 1,  30993,   -301, UINT64_C(6306140218), UINT64_C(8517978252) },
    { 65535,     1, 65534, 1,      1,      0, UINT64_C(65534),      UINT64_C(8589410312) },
    { 65535, 65534, 65533, 1,      1,     -1, UINT64_C(4294770690), UINT64_C(4294705156) },
    { 65521, 64981,  3643, 1,  -1800,  32107, UINT64_C(6278650560), UINT64_C(274070160) },
    { 65521,     1, 65520, 1,      1,      0, UINT64_C(65520),      UINT64_C(8585740800) },
    { 49152,  3884, 48821, 1,  23870,  -1899, UINT64_C(3495766573), UINT64_C(4624568439) },
    { 49152,     1, 49151, 1,      1,      0, UINT64_C(49151),      UINT64_C(4831641602) },
    { 65536,  1796, 64711, 1,  30590,   -849, UINT64_C(6243978195), UINT64_C(8418036285) },
    { 65536,     1, 65535, 1,      1,      0, UINT64_C(65535),      UINT64_C(8589672450) },
};

#define M1_LANES 37

/* One merge step, on rows that start with the pair and go on with lanes N - 1 and N - 2. */
static int
m1_merge_vector(const merge_vector_t *V)
{
    const uint32_t N = V->N;
    glimdd_zn_t Z;
    zn_init(&Z, N);

    int64_t s, t;
    test_assert(zn_xgcd(V->a, V->b, &s, &t) == V->g);
    test_assert(s == V->s && t == V->t);

    const glimdd_merge_t m = zn_merge(&Z, V->a, V->b);
    test_assert(m.s == (uint32_t)(((s % (int64_t)N) + (int64_t)N) % (int64_t)N));
    test_assert(m.t == (uint32_t)(((t % (int64_t)N) + (int64_t)N) % (int64_t)N));
    test_assert(m.u == V->b / V->g);
    test_assert(m.v == N - V->a / V->g);

    /* That the vector does what 5.3 says it does. */
    test_assert(((uint64_t)m.s + m.t) * (N - 1) == V->newp_sum);
    test_assert(((uint64_t)m.u + m.v) * (N - 1) == V->newr_sum);

    for (uint32_t fill = 1; fill <= 2; fill++) {
        glimdd_dig_t x[M1_LANES], y[M1_LANES], x0[M1_LANES], y0[M1_LANES];
        for (uint32_t j = 0; j < M1_LANES; j++) {
            x[j] = (glimdd_dig_t)(N - 1);
            y[j] = (glimdd_dig_t)(N - (j % 2 == 0 ? 1 : fill));
        }
        x[0] = (glimdd_dig_t)V->a;
        y[0] = (glimdd_dig_t)V->b;
        memcpy(x0, x, sizeof(x));
        memcpy(y0, y, sizeof(y));
        zn_combine2(&Z, x, y, m.s, m.t, m.u, m.v, M1_LANES);
        for (uint32_t j = 0; j < M1_LANES; j++) {
            const uint64_t p = ((uint64_t)m.s * x0[j] + (uint64_t)m.t * y0[j]) % N;
            const uint64_t r = ((uint64_t)m.u * x0[j] + (uint64_t)m.v * y0[j]) % N;
            test_assert(x[j] == p);
            test_assert(y[j] == r);
        }
        test_assert(x[0] == V->g);
        test_assert(y[0] == 0);
    }
    return 0;
}

/* What 5.3 asks at one large N, against uint64 arithmetic with %. */
static int
m1_large(uint32_t N, uint64_t *rng)
{
    glimdd_zn_t Z, Zx;
    zn_init(&Z, N);
    zn_init_xgcd(&Zx, N);

    const uint64_t edge[] = { 0, 1, N - 1, N, 2 * (uint64_t)N - 1, (uint64_t)(N - 1) * (N - 1), UINT32_MAX };
    for (size_t i = 0; i < sizeof(edge) / sizeof(edge[0]); i++)
        test_assert(zn_red(&Z, edge[i]) == edge[i] % N);
    for (uint32_t i = 0; i < 100000; i++) {
        const uint64_t v = arena_rnd(rng) & UINT32_MAX;
        test_assert(zn_red(&Z, v) == v % N);
    }

    const uint32_t lanes[] = { 0, 1, N / 2, N - 2, N - 1, (uint32_t)rnd_below(rng, N),
                               (uint32_t)rnd_below(rng, N) };
    for (size_t i = 0; i < sizeof(lanes) / sizeof(lanes[0]); i++) {
        const uint32_t a = lanes[i];
        test_assert(zn_neg(&Z, a) == (N - a) % N);
        for (size_t k = 0; k < sizeof(lanes) / sizeof(lanes[0]); k++) {
            const uint32_t b = lanes[k];
            test_assert(zn_mul(&Z, a, b) == ((uint64_t)a * b) % N);
            test_assert(zn_add(&Z, a, b) == ((uint64_t)a + b) % N);
            test_assert(zn_sub(&Z, a, b) == ((uint64_t)a + N - b) % N);
        }

        /* zn_axpy and zn_scale on rows of N - 1 and N - 2 entries, at several lengths. */
        const uint32_t n = 1 + (uint32_t)(i * 5 % M1_LANES);
        glimdd_dig_t d[M1_LANES], x[M1_LANES], d0[M1_LANES];
        for (uint32_t fill = 1; fill <= 2; fill++) {
            for (uint32_t j = 0; j < M1_LANES; j++) {
                d0[j] = d[j] = (glimdd_dig_t)(N - fill);
                x[j] = (glimdd_dig_t)(N - (3 - fill));
            }
            zn_axpy(&Z, d, a, x, n);
            for (uint32_t j = 0; j < M1_LANES; j++)
                test_assert(d[j] == (j < n ? own_submul(N, d0[j], a, x[j]) : d0[j]));
            memcpy(d, d0, sizeof(d));
            zn_scale(&Z, d, a, n);
            for (uint32_t j = 0; j < M1_LANES; j++)
                test_assert(d[j] == (j < n ? ((uint64_t)a * d0[j]) % N : d0[j]));
        }
    }

    /* xgcd on the longest Euclid chain below 2^16, the extremes, zeros and random pairs. */
    const uint32_t pairs[][2] = {
        { 46368, 28657 }, { 28657, 46368 }, { N - 1, N - 2 }, { N - 2, N - 1 },
        { N - 1, 1 }, { 1, N - 1 }, { 0, N - 1 }, { N - 1, 0 }, { 0, 0 },
    };
    for (size_t i = 0; i < sizeof(pairs) / sizeof(pairs[0]); i++)
        if (m1_xgcd(pairs[i][0], pairs[i][1])) return 1;
    for (uint32_t i = 0; i < 2000; i++)
        if (m1_xgcd((uint32_t)rnd_below(rng, N), (uint32_t)rnd_below(rng, N))) return 1;

    /* unit_normaliser for every a, on its own path and on the general one. */
    for (uint32_t a = 0; a < N; a++) {
        if (m1_unit(&Z, a) || m1_unit(&Zx, a)) return 1;
    }
    return 0;
}

/* Design 0.3, D97: a Howell modulus outside [1, 2^16] stops zn_init with a message, in every build. */
static void
zn_init_stop(const void *arg)
{
    glimdd_zn_t Z;
    zn_init(&Z, *(const uint32_t *)arg);
}

static const uint32_t zn_bad_N[] = { 0, 65537, 70000 };

static int
m1_zn(void)
{
    const double t0 = now_seconds();
    if (m1_init_all()) return 1;
    if (m1_small()) return 1;
    for (size_t i = 0; i < sizeof(zn_bad_N) / sizeof(zn_bad_N[0]); i++) {
        char want[96], what[64];
        snprintf(want, sizeof(want), "sylvan: glimdd: Z_N with N = %u; a Howell modulus is 1 to 2^16\n", zn_bad_N[i]);
        snprintf(what, sizeof(what), "zn_init at N = %u", zn_bad_N[i]);
        if (arena_child(zn_init_stop, &zn_bad_N[i], 1, want, what)) return 1;
    }

    int64_t s, t;
    test_assert(zn_xgcd(46368, 28657, &s, &t) == 1 && s == 10946 && t == -17711);
    test_assert(zn_xgcd(0, 0, &s, &t) == 0 && s == 1 && t == 0);

    uint64_t rng = test_seed ^ UINT64_C(0x4d31);
    for (size_t i = 0; i < LARGE_NS; i++)
        if (m1_large(large_Ns[i], &rng)) return 1;
    const size_t nv = sizeof(merge_vectors) / sizeof(merge_vectors[0]);
    for (size_t i = 0; i < nv; i++)
        if (m1_merge_vector(&merge_vectors[i])) return 1;

    printf("M1 Z_N: zn_init and zn_red at every N, all of it at N <= 64, %zu large N, %zu merge vectors; zn_init stops at"
           " N = 0, 65537 and 70000 [%.2f s]\n",
           (size_t)LARGE_NS, nv, now_seconds() - t0);
    return 0;
}

#ifndef NDEBUG
/* Each breaks a precondition; the Debug asserts must say so. */
static void
zn_red_misuse(const void *arg)
{
    signal(SIGABRT, arena_on_abort);
    glimdd_zn_t Z;
    zn_init(&Z, 65535);
    (void)zn_red(&Z, *(const uint64_t *)arg);
}

static void
zn_mul_misuse(const void *arg)
{
    (void)arg;
    signal(SIGABRT, arena_on_abort);
    glimdd_zn_t Z;
    zn_init(&Z, 6);
    (void)zn_mul(&Z, 6, 1);
}

static void
howell_cap_misuse(const void *arg)
{
    (void)arg;
    signal(SIGABRT, arena_on_abort);
    glimdd_zn_t Z;
    zn_init(&Z, 4);
    (void)glimdd_scratch_open();
    glimdd_mat_t A = glimdd_mat_alloc(2, 2);
    A.nrows = 1;
    glimdd_mat_row(&A, 0)[0] = 2;
    (void)glimdd_howell(&Z, &A);
}

static int
m1_misuses(void)
{
    const uint64_t at_2_32 = UINT64_C(1) << 32, summed = UINT64_C(6306140218);
    const uint64_t negative = (uint64_t)(int64_t)-5;
    if (arena_child(zn_red_misuse, &at_2_32, 3, "v >> 32 == 0", "zn_red at 2^32")) return 1;
    if (arena_child(zn_red_misuse, &summed, 3, "v >> 32 == 0", "zn_red on a summed merge")) return 1;
    if (arena_child(zn_red_misuse, &negative, 3, "v >> 32 == 0", "zn_red on a negative")) return 1;
    if (arena_child(zn_mul_misuse, NULL, 3, "a < Z->N", "zn_mul on no lane of Z_6")) return 1;
    if (arena_child(howell_cap_misuse, NULL, 3, "A->cap", "glimdd_howell without room for completions"))
        return 1;
    printf("M1: 5 misuses\n");
    return 0;
}
#endif

/* --- M2: the fixtures, byte for byte --------------------------------------- */

/* Which rings the fixtures run on: <xgcd> forces the general path, for M4. */
static void
fx_ring(glimdd_zn_t *Z, uint32_t N, bool xgcd)
{
    if (xgcd) zn_init_xgcd(Z, N);
    else zn_init(Z, N);
}

/* On the forced path a record counts only at a prime power: elsewhere it is M2 again. */
static bool
fx_skip(const engine_t *E, const glimdd_zn_t *Z, bool xgcd)
{
    if (!E->accepts(Z)) return true;
    if (!xgcd) return false;
    glimdd_zn_t Zc;
    zn_init(&Zc, Z->N);
    return Zc.p == 0;
}

static glimdd_mat_t
fx_mat(uint32_t off, uint32_t nrows, uint32_t ncols, uint32_t spare)
{
    glimdd_mat_t A = glimdd_mat_alloc(nrows + spare, ncols);
    for (uint32_t i = 0; i < nrows; i++) {
        glimdd_dig_t *r = glimdd_mat_row(&A, i);
        for (uint32_t j = 0; j < ncols; j++) r[j] = lgf_u8[off + (size_t)i * ncols + j];
    }
    A.nrows = nrows;
    return A;
}

static glimdd_dig_t *
fx_vec(uint32_t off, uint32_t n)
{
    glimdd_dig_t *x = dig_alloc(n);
    for (uint32_t j = 0; j < n; j++) x[j] = lgf_u8[off + j];
    return x;
}

/* H is the form at <off> in the pool, byte for byte, and has its pivots where they are. */
static bool
fx_same(const char *what, const glimdd_mat_t *H, uint32_t off, uint32_t nrows)
{
    bool same = H->nrows == nrows;
    for (uint32_t i = 0; same && i < nrows; i++) {
        const glimdd_dig_t *r = glimdd_mat_row(H, i);
        for (uint32_t j = 0; j < H->ncols; j++)
            same = same && r[j] == lgf_u8[off + (size_t)i * H->ncols + j];
        same = same && H->piv[i] == own_lead(r, H->ncols);
    }
    if (!same) {
        const glimdd_mat_t W = fx_mat(off, nrows, H->ncols, 0);
        fprintf(stderr, "%s:\n", what);
        show_matrix("  wanted", &W);
        show_matrix("  got", H);
    }
    return same;
}

static int
fx_module(const engine_t *E, const glimdd_zn_t *Z, const lgf_module_t *R)
{
    glimdd_mat_t A = fx_mat(R->gens, R->ngens, R->ncols, R->ncols);
    test_assert(E->howell(Z, &A) == R->nrows);
    test_assert(fx_same("form", &A, R->rows, R->nrows));
    test_assert(glimdd_hsize(Z, &A) == R->size);
    test_assert(glimdd_hlength(Z, &A) == own_omega(R->size));

    /* The form of a form is itself. */
    glimdd_mat_t B = fx_mat(R->rows, R->nrows, R->ncols, R->ncols);
    test_assert(E->howell(Z, &B) == R->nrows);
    test_assert(fx_same("form of the form", &B, R->rows, R->nrows));
    return 0;
}

static int
fx_sumcap(const engine_t *E, const glimdd_zn_t *Z, const lgf_sumcap_t *R)
{
    const glimdd_mat_t A = fx_mat(R->a, R->na, R->ncols, 0);
    const glimdd_mat_t B = fx_mat(R->b, R->nb, R->ncols, 0);
    glimdd_mat_t out = glimdd_mat_alloc(R->ncols, R->ncols);

    test_assert(E->hsum(Z, &A, &B, &out) == R->nsum);
    test_assert(fx_same("sum", &out, R->sum, R->nsum));
    test_assert(glimdd_hsize(Z, &out) == R->sum_size);
    test_assert(E->hsum(Z, &B, &A, &out) == R->nsum);
    test_assert(fx_same("sum, the other way round", &out, R->sum, R->nsum));

    test_assert(E->hcap(Z, &A, &B, &out) == R->ncap);
    test_assert(fx_same("cap", &out, R->cap, R->ncap));
    test_assert(glimdd_hsize(Z, &out) == R->cap_size);
    test_assert(E->hcap(Z, &B, &A, &out) == R->ncap);
    test_assert(fx_same("cap, the other way round", &out, R->cap, R->ncap));
    return 0;
}

static int
fx_kernel(const engine_t *E, const glimdd_zn_t *Z, const lgf_kernel_t *R)
{
    const glimdd_mat_t A = fx_mat(R->a, R->s, R->ncols, 0);
    glimdd_mat_t K = glimdd_mat_alloc(R->s, R->s);
    test_assert(E->hkernel(Z, &A, &K) == R->nker);
    test_assert(fx_same("kernel", &K, R->ker, R->nker));
    test_assert(glimdd_hsize(Z, &K) == R->ker_size);
    return 0;
}

static int
fx_solve(const engine_t *E, const glimdd_zn_t *Z, const lgf_solve_t *R)
{
    const uint32_t s = R->s, c = R->ncols;
    const glimdd_mat_t A = fx_mat(R->a, s, c, 0);
    glimdd_mat_t S = glimdd_mat_alloc(c + s, c + s);
    test_assert(rank_ok(E->hsolver(Z, &A, s, &S), &S));
    const glimdd_dig_t *b = fx_vec(R->b, c);
    glimdd_dig_t *w = dig_alloc(s), *y = dig_alloc(c);
    const bool found = E->hsolve(Z, &S, s, b, w);
    test_assert(found == (R->found != 0));
    if (found) {
        for (uint32_t i = 0; i < s; i++) test_assert(w[i] == lgf_u8[R->w + i]);
        own_combo(Z->N, w, &A, s, y);
        for (uint32_t j = 0; j < c; j++) test_assert(y[j] == b[j]);
    }
    return 0;
}

static int
fx_coset(const engine_t *E, const glimdd_zn_t *Z, const lgf_coset_t *R)
{
    test_assert(R->module < LGF_N_MODULE);
    const lgf_module_t *M = &lgf_module[R->module];
    test_assert(M->N == R->N && M->ncols == R->ncols && M->rows == R->rows && M->nrows == R->nrows);

    glimdd_mat_t H = fx_mat(R->rows, R->nrows, R->ncols, 0);
    glimdd_mat_find_pivots(&H);
    glimdd_dig_t *x = fx_vec(R->x, R->ncols);
    const glimdd_dig_t *x0 = fx_vec(R->x, R->ncols);
    E->hreduce(Z, &H, x);
    bool zero = true;
    for (uint32_t j = 0; j < R->ncols; j++) {
        test_assert(x[j] == lgf_u8[R->min + j]);
        zero = zero && x[j] == 0;
    }
    test_assert(E->hmember(Z, &H, x0) == zero);
    return 0;
}

/*
 * The fixtures put qubit i of m at bit m-1-i, most significant first, and the library puts
 * qubit j at bit j%64 of word j/64: a placement l0 makes fixture bit m-1-i library qubit l0+i.
 * Digit j of a record on m qubits is column j at level n - m, whose sets are those m qubits in
 * the same order (15), as test_limdd_gen_label's L1 and L2 show.
 */
static glimdd_xmask_t
fx_to_xmask(uint32_t mask, uint32_t m, uint32_t l0)
{
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    for (uint32_t i = 0; i < m; i++)
        if (((mask >> (m - 1 - i)) & 1) != 0) glimdd_xmask_flip(&x, l0 + i);
    return x;
}

/* A record's element x, d_0, ..., d_{M-1}, p in Z_P at level l0, in the innermost open frame: p_lib = (2q / P) p. */
static glimdd_xel_t
lc_elem(uint32_t off, uint32_t m, uint32_t l0, uint32_t q, uint32_t P)
{
    const uint8_t *s = lgf_u8 + off;
    const uint32_t M = glimdd_level_M(l0);
    glimdd_xel_t e = xel_alloc(l0);
    e.x = fx_to_xmask(s[0], m, l0);
    for (uint32_t j = 0; j < M; j++) e.d[j] = s[1 + j];
    e.p = (2 * q / P) * s[1 + M];
    return e;
}

/* e against a record's element, byte for byte. */
static bool
lc_same(const char *what, const glimdd_xel_t *e, uint32_t off, uint32_t m, uint32_t q, uint32_t P)
{
    const uint8_t *s = lgf_u8 + off;
    const uint32_t M = glimdd_level_M(e->level), scale = 2 * q / P;
    const glimdd_xmask_t x = fx_to_xmask(s[0], m, e->level);
    bool same = glimdd_xmask_cmp(&e->x, &x) == 0 && e->p == scale * s[1 + M];
    for (uint32_t j = 0; j < M; j++) same = same && e->d[j] == s[1 + j];
    if (!same) {
        fprintf(stderr, "%s at level %u: p %u, digits", what, e->level, e->p);
        for (uint32_t j = 0; j < M; j++) fprintf(stderr, " %u", e->d[j]);
        fprintf(stderr, "; wanted p %u, digits", scale * s[1 + M]);
        for (uint32_t j = 0; j < M; j++) fprintf(stderr, " %u", s[1 + j]);
        fprintf(stderr, "\n");
    }
    return same;
}

/*
 * A label module L and an element g (D22): lmin, the least element of L g, is glimdd_fibre_min of g
 * modulo L, and rmin, the least of g L, is glimdd_coset_min of g modulo the store of L with R empty,
 * at level n - m. In a session of the record's group; L also goes through the store and back, and
 * g is in it iff its X-part is 0 and lmin the identity.
 */
static int
fx_lcoset(const lgf_lcoset_t *R, uint32_t n)
{
    const uint32_t q = R->q, P = R->P, m = R->m, level = n - m, M = glimdd_level_M(level);
    test_assert(R->m <= n && P == (R->X ? 2 * q : q));
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = fx_mat(R->rows, R->nrows, M + 1, M + 1);
    glimdd_mat_find_pivots(&L);
    const glimdd_xel_t g = lc_elem(R->g, m, level, q, P);
    glimdd_xel_t e = xel_alloc(level);

    xel_copy(&e, &g);
    glimdd_fibre_min(&glimdd_session.Z, &L, &e);
    test_assert(lc_same("lmin", &e, R->lmin, m, q, P));
    bool identity = glimdd_xmask_is_zero(&e.x) && e.p == 0;
    for (uint32_t j = 0; j < M; j++) identity = identity && e.d[j] == 0;

    const uint64_t h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &L, 0, NULL);
    test_assert((h == GLIMDD_STAB_TRIVIAL) == (L.nrows == 0));
    xel_copy(&e, &g);
    glimdd_coset_min(level, h, &e);
    test_assert(lc_same("rmin", &e, R->rmin, m, q, P));

    glimdd_mat_t B = glimdd_mat_alloc(M + 1, M + 1);
    glimdd_stab_load_primal(h, level, GLIMDD_CMAP_FULL, &B);
    test_assert(fx_same("the stored L", &B, R->rows, R->nrows));
    test_assert(glimdd_stab_contains(h, &g) == identity);
    FRAME_CLOSE(f);
    return 0;
}

/*
 * Every module, sumcap, kernel, solve and coset record, in its own frame. The 628 lcoset
 * records of design 5.3 need a session, for the store of coset_min: lcoset_records below
 * runs them, with fx_lcoset.
 */
#define FX_LOOP(kind, nrec, recs, check)                                                     \
    for (size_t i = 0; i < (nrec); i++) {                                                    \
        const glimdd_frame_t f = glimdd_scratch_open();                                      \
        glimdd_zn_t Z;                                                                       \
        fx_ring(&Z, (recs)[i].N, xgcd);                                                      \
        if (!fx_skip(E, &Z, xgcd)) {                                                         \
            ran++;                                                                           \
            if (check(E, &Z, &(recs)[i])) {                                                  \
                fprintf(stderr, "%s record %zu (%s, N = %u, %s path)\n", kind, i,            \
                        (recs)[i].tag, (unsigned)(recs)[i].N, xgcd ? "xgcd" : "own");        \
                return 1;                                                                    \
            }                                                                                \
        }                                                                                    \
        FRAME_CLOSE(f);                                                                      \
    }

static int
m2_fixtures(const engine_t *E, bool xgcd)
{
    const double t0 = now_seconds();
    size_t ran = 0;
    FX_LOOP("module", LGF_N_MODULE, lgf_module, fx_module)
    const size_t modules = ran;
    FX_LOOP("sumcap", LGF_N_SUMCAP, lgf_sumcap, fx_sumcap)
    const size_t sumcaps = ran - modules;
    FX_LOOP("kernel", LGF_N_KERNEL, lgf_kernel, fx_kernel)
    const size_t kernels = ran - modules - sumcaps;
    FX_LOOP("solve", LGF_N_SOLVE, lgf_solve, fx_solve)
    const size_t solves = ran - modules - sumcaps - kernels;
    FX_LOOP("coset", LGF_N_COSET, lgf_coset, fx_coset)
    const size_t cosets = ran - modules - sumcaps - kernels - solves;

    /* An engine that takes every N takes them all; the forced path, just those at prime powers. */
    if (xgcd || !takes_every_N(E)) {
        test_assert(modules > 0 && sumcaps > 0 && kernels > 0 && solves > 0 && cosets > 0);
    } else {
        test_assert(modules == LGF_N_MODULE && sumcaps == LGF_N_SUMCAP && kernels == LGF_N_KERNEL);
        test_assert(solves == LGF_N_SOLVE && cosets == LGF_N_COSET);
    }
    printf("%s fixtures on %s, %s path: %zu module, %zu sumcap, %zu kernel, %zu solve, %zu coset records"
           "; the %d lcoset records run in sessions (part lcoset) [%.2f s]\n",
           xgcd ? "M4" : "M2", E->name, xgcd ? "xgcd" : "its own", modules, sumcaps, kernels, solves,
           cosets, LGF_N_LCOSET, now_seconds() - t0);
    return 0;
}

/* --- M3: enumerated submodules ---------------------------------------------- */

/* N^w <= 2^16: a vector of Z_N^w is its code, column 0 most significant, so that code
 * order is the lexicographic order of the columns as given. */
#define CELL_CODES 65536u
#define CELL_WIDTHS 17

typedef struct {
    uint32_t N, w, total;
    glimdd_dig_t *dec;              /* the entries of every code, row-major */
} cell_t;

/* N^w, or 0 above CELL_CODES. */
static uint32_t
cell_total(uint32_t N, uint32_t w)
{
    uint64_t total = 1;
    for (uint32_t j = 0; j < w; j++) {
        total *= N;
        if (total > CELL_CODES) return 0;
    }
    return (uint32_t)total;
}

static const cell_t *
cell_get(cell_t *cells, uint32_t N, uint32_t w)
{
    if (w >= CELL_WIDTHS || cell_total(N, w) == 0) abort();
    cell_t *c = &cells[w];
    if (c->dec != NULL) return c;
    c->N = N;
    c->w = w;
    c->total = cell_total(N, w);
    c->dec = (glimdd_dig_t *)malloc(((size_t)c->total * w + 1) * sizeof(glimdd_dig_t));
    if (c->dec == NULL) abort();
    for (uint32_t code = 0; code < c->total; code++) {
        uint32_t x = code;
        for (uint32_t j = w; j > 0; j--) {
            c->dec[(size_t)code * w + j - 1] = (glimdd_dig_t)(x % N);
            x /= N;
        }
    }
    return c;
}

static const glimdd_dig_t *
cell_vec(const cell_t *c, uint32_t code)
{
    return c->dec + (size_t)code * c->w;
}

static uint32_t
cell_code(const cell_t *c, const glimdd_dig_t *x)
{
    uint32_t code = 0;
    for (uint32_t j = 0; j < c->w; j++) code = code * c->N + x[j] % c->N;
    return code;
}

static uint32_t
cell_add(const cell_t *c, uint32_t a, uint32_t b)
{
    const glimdd_dig_t *x = cell_vec(c, a), *y = cell_vec(c, b);
    uint32_t code = 0;
    for (uint32_t j = 0; j < c->w; j++) {
        uint32_t d = (uint32_t)x[j] + y[j];
        if (d >= c->N) d -= c->N;
        code = code * c->N + d;
    }
    return code;
}

/*
 * The span of the rows, by closure: map[code] says who is in it, list[0..n) lists it, and
 * n is returned. Adding a generator g adds the cosets t g + S of what was there, for t up
 * to the first t g already in S.
 */
static uint32_t
cell_span(const cell_t *c, const glimdd_mat_t *A, uint32_t nrows, uint8_t *map, uint32_t *list)
{
    memset(map, 0, c->total);
    map[0] = 1;
    list[0] = 0;
    uint32_t n = 1;
    for (uint32_t i = 0; i < nrows; i++) {
        const uint32_t g = cell_code(c, glimdd_mat_row(A, i));
        const uint32_t n0 = n;
        for (uint32_t v = g; !map[v]; v = cell_add(c, v, g)) {
            for (uint32_t k = 0; k < n0; k++) {
                const uint32_t e = cell_add(c, list[k], v);
                map[e] = 1;
                list[n++] = e;
            }
        }
    }
    return n;
}

typedef struct {
    uint8_t *map, *map2, *map3, *map_prev;
    uint32_t *list, *list2, *list_prev, *minof;
    gens_t prev;
    uint32_t prev_size;
    bool have_prev;
    /* What ran. */
    uint64_t modules, kernels_enum, kernels_cert, reduced, solved, duals, pairs, pairs_direct, crt;
} m3_work_t;

static int
m3_work_make(m3_work_t *W)
{
    memset(W, 0, sizeof(*W));
    W->map = (uint8_t *)malloc(CELL_CODES);
    W->map2 = (uint8_t *)malloc(CELL_CODES);
    W->map3 = (uint8_t *)malloc(CELL_CODES);
    W->map_prev = (uint8_t *)malloc(CELL_CODES);
    W->list = (uint32_t *)malloc(CELL_CODES * sizeof(uint32_t));
    W->list2 = (uint32_t *)malloc(CELL_CODES * sizeof(uint32_t));
    W->list_prev = (uint32_t *)malloc(CELL_CODES * sizeof(uint32_t));
    W->minof = (uint32_t *)malloc(CELL_CODES * sizeof(uint32_t));
    test_assert(W->map != NULL && W->map2 != NULL && W->map3 != NULL && W->map_prev != NULL);
    test_assert(W->list != NULL && W->list2 != NULL && W->list_prev != NULL && W->minof != NULL);
    return 0;
}

static void
m3_work_free(m3_work_t *W)
{
    free(W->map);
    free(W->map2);
    free(W->map3);
    free(W->map_prev);
    free(W->list);
    free(W->list2);
    free(W->list_prev);
    free(W->minof);
}

/* hreduce gives the least element of every coset, and hmember the module, on every x. */
static int
m3_cosets(const engine_t *E, const glimdd_zn_t *Z, const cell_t *c, const glimdd_mat_t *H,
          uint32_t size, m3_work_t *W)
{
    memset(W->minof, 0xff, (size_t)c->total * sizeof(uint32_t));
    for (uint32_t code = 0; code < c->total; code++) {
        if (W->minof[code] != UINT32_MAX) continue;
        for (uint32_t k = 0; k < size; k++) W->minof[cell_add(c, code, W->list[k])] = code;
    }
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *x = dig_alloc(c->w);
    for (uint32_t code = 0; code < c->total; code++) {
        const glimdd_dig_t *v = cell_vec(c, code);
        memcpy(x, v, (size_t)c->w * sizeof(glimdd_dig_t));
        E->hreduce(Z, H, x);
        for (uint32_t j = 0; j < c->w; j++) test_assert((uint32_t)x[j] < Z->N);
        test_assert(cell_code(c, x) == W->minof[code]);
        test_assert(E->hmember(Z, H, v) == (W->map[code] != 0));
    }
    FRAME_CLOSE(f);
    W->reduced += c->total;
    return 0;
}

/*
 * The kernel: the enumerated one when N^s is small enough, otherwise the certificate of
 * M3w. Leaves its form in *K for the solver.
 */
static int
m3_kernel(const engine_t *E, const glimdd_zn_t *Z, cell_t *cells, const glimdd_mat_t *A, uint32_t s,
          uint32_t size, glimdd_mat_t *K, m3_work_t *W)
{
    const uint32_t N = Z->N;
    *K = glimdd_mat_alloc(s, s);
    test_assert(rank_ok(E->hkernel(Z, A, K), K));
    if (own_form(N, K)) return 1;

    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *y = dig_alloc(A->ncols);
    for (uint32_t i = 0; i < K->nrows; i++) {
        own_combo(N, glimdd_mat_row(K, i), A, s, y);
        test_assert(own_is_zero(y, A->ncols));
    }
    test_assert(own_length(N, K) + own_omega(size) == (uint64_t)s * own_omega(N));
    test_assert(glimdd_hlength(Z, K) == own_length(N, K));

    /* It is its own form. */
    glimdd_mat_t K2 = mat_dup(K, 2 * s);
    test_assert(rank_ok(E->howell(Z, &K2), &K2));
    test_assert(same_form(&K2, K));

    const uint32_t total = cell_total(N, s);
    if (total != 0) {
        const cell_t *cs = cell_get(cells, N, s);
        memset(W->map3, 0, total);
        for (uint32_t code = 0; code < total; code++) {
            own_combo(N, cell_vec(cs, code), A, s, y);
            W->map3[code] = own_is_zero(y, A->ncols);
        }
        (void)cell_span(cs, K, K->nrows, W->map2, W->list2);
        test_assert(memcmp(W->map2, W->map3, total) == 0);
        W->kernels_enum++;
    } else {
        uint64_t ns = 1;
        for (uint32_t i = 0; i < s; i++) ns *= N;
        test_assert(own_size(N, K) * size == ns);
        W->kernels_cert++;
    }
    FRAME_CLOSE(f);
    return 0;
}

/* The solver on every b: found iff b is in the module, w a = b, and -w least modulo the kernel. */
static int
m3_solver(const engine_t *E, const glimdd_zn_t *Z, const cell_t *c, const glimdd_mat_t *A, uint32_t s,
          const glimdd_mat_t *K, m3_work_t *W)
{
    const uint32_t N = Z->N, w = c->w;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t S = glimdd_mat_alloc(w + s, w + s);
    test_assert(rank_ok(E->hsolver(Z, A, s, &S), &S));
    if (own_form(N, &S)) return 1;

    /* The solver of the first s rows does not look at the others. */
    glimdd_mat_t Aplus = glimdd_mat_alloc(s + 1, w);
    for (uint32_t i = 0; i < s; i++)
        memcpy(glimdd_mat_row(&Aplus, i), glimdd_mat_row(A, i), (size_t)w * sizeof(glimdd_dig_t));
    for (uint32_t j = 0; j < w; j++) glimdd_mat_row(&Aplus, s)[j] = 1;
    Aplus.nrows = s + 1;
    glimdd_mat_t S2 = glimdd_mat_alloc(w + s, w + s);
    test_assert(rank_ok(E->hsolver(Z, &Aplus, s, &S2), &S2));
    test_assert(same_form(&S, &S2));

    glimdd_dig_t *wit = dig_alloc(s), *neg = dig_alloc(s), *y = dig_alloc(w);
    for (uint32_t code = 0; code < c->total; code++) {
        const glimdd_dig_t *b = cell_vec(c, code);
        const bool found = E->hsolve(Z, &S, s, b, wit);
        test_assert(found == (W->map[code] != 0));
        if (!found) continue;
        own_combo(N, wit, A, s, y);
        test_assert(memcmp(y, b, (size_t)w * sizeof(glimdd_dig_t)) == 0);
        for (uint32_t i = 0; i < s; i++) neg[i] = (glimdd_dig_t)((N - wit[i]) % N);
        memcpy(wit, neg, (size_t)s * sizeof(glimdd_dig_t));
        own_reduce(N, K, 0, neg);
        test_assert(memcmp(wit, neg, (size_t)s * sizeof(glimdd_dig_t)) == 0);
    }
    FRAME_CLOSE(f);
    W->solved += c->total;
    return 0;
}

/* The dual against the enumerated annihilator; the dual of the dual; the lengths. */
static int
m3_dual(const engine_t *E, const glimdd_zn_t *Z, const cell_t *c, const glimdd_mat_t *A, uint32_t s,
        const glimdd_mat_t *H, m3_work_t *W)
{
    const uint32_t N = Z->N, w = c->w;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t D = glimdd_mat_alloc(w, w);
    test_assert(rank_ok(E->hdual(Z, H, w, &D), &D));
    if (own_form(N, &D)) return 1;

    for (uint32_t code = 0; code < c->total; code++) {
        const glimdd_dig_t *e = cell_vec(c, code);
        bool in = true;
        for (uint32_t i = 0; i < s && in; i++) {
            const glimdd_dig_t *r = glimdd_mat_row(A, i);
            uint64_t dot = 0;
            for (uint32_t j = 0; j < w; j++) dot += (uint64_t)e[j] * r[j];
            in = dot % N == 0;
        }
        W->map3[code] = in;
    }
    (void)cell_span(c, &D, D.nrows, W->map2, W->list2);
    test_assert(memcmp(W->map2, W->map3, c->total) == 0);

    /* (L^perp)^perp = L */
    glimdd_mat_t DD = glimdd_mat_alloc(w, w);
    test_assert(rank_ok(E->hdual(Z, &D, w, &DD), &DD));
    test_assert(same_form(&DD, H));

    /* The generators give the dual their form gives. */
    glimdd_mat_t D2 = glimdd_mat_alloc(w, w);
    test_assert(rank_ok(E->hdual(Z, A, w, &D2), &D2));
    test_assert(same_form(&D2, &D));

    /* <out> may be the input. */
    glimdd_mat_t X = mat_dup(H, w);
    test_assert(rank_ok(E->hdual(Z, &X, w, &X), &X));
    test_assert(same_form(&X, &D));

    test_assert(own_length(N, H) + own_length(N, &D) == (uint64_t)w * own_omega(N));
    test_assert(glimdd_hlength(Z, H) + glimdd_hlength(Z, &D) == (uint64_t)w * own_omega(N));
    FRAME_CLOSE(f);
    W->duals++;
    return 0;
}

/* Sum and intersection with the module before it, against set operations. */
static int
m3_pair(const engine_t *E, const glimdd_zn_t *Z, const cell_t *c, const glimdd_mat_t *A, uint32_t s,
        uint32_t size, m3_work_t *W)
{
    const uint32_t N = Z->N, w = c->w;
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_mat_t P = gens_mat(&W->prev, 0);
    glimdd_mat_t out = glimdd_mat_alloc(w, w), out2 = glimdd_mat_alloc(w, w);

    /* The sum: every a + b when that is few enough, else the closure of both generating sets. */
    uint32_t sum_size;
    if ((uint64_t)W->prev_size * size <= (1u << 16)) {
        memset(W->map3, 0, c->total);
        sum_size = 0;
        for (uint32_t i = 0; i < W->prev_size; i++) {
            for (uint32_t k = 0; k < size; k++) {
                const uint32_t e = cell_add(c, W->list_prev[i], W->list[k]);
                sum_size += !W->map3[e];
                W->map3[e] = 1;
            }
        }
        W->pairs_direct++;
    } else {
        glimdd_mat_t U = glimdd_mat_alloc(P.nrows + s, w);
        for (uint32_t i = 0; i < P.nrows; i++)
            memcpy(glimdd_mat_row(&U, i), glimdd_mat_row(&P, i), (size_t)w * sizeof(glimdd_dig_t));
        for (uint32_t i = 0; i < s; i++)
            memcpy(glimdd_mat_row(&U, P.nrows + i), glimdd_mat_row(A, i), (size_t)w * sizeof(glimdd_dig_t));
        U.nrows = P.nrows + s;
        sum_size = cell_span(c, &U, U.nrows, W->map3, W->list2);
    }
    test_assert(rank_ok(E->hsum(Z, &P, A, &out), &out));
    if (own_form(N, &out)) return 1;
    test_assert(own_size(N, &out) == sum_size);
    (void)cell_span(c, &out, out.nrows, W->map2, W->list2);
    test_assert(memcmp(W->map2, W->map3, c->total) == 0);
    test_assert(rank_ok(E->hsum(Z, A, &P, &out2), &out2));
    test_assert(same_form(&out, &out2));
    /* <out> may be an input. */
    glimdd_mat_t X = mat_dup(A, s + w);
    test_assert(rank_ok(E->hsum(Z, &X, &P, &X), &X));
    test_assert(same_form(&out, &X));

    /* The intersection. */
    uint32_t cap_size = 0;
    for (uint32_t code = 0; code < c->total; code++) {
        W->map3[code] = W->map_prev[code] && W->map[code];
        cap_size += W->map3[code];
    }
    test_assert(rank_ok(E->hcap(Z, &P, A, &out), &out));
    if (own_form(N, &out)) return 1;
    test_assert(own_size(N, &out) == cap_size);
    (void)cell_span(c, &out, out.nrows, W->map2, W->list2);
    test_assert(memcmp(W->map2, W->map3, c->total) == 0);
    test_assert(rank_ok(E->hcap(Z, A, &P, &out2), &out2));
    test_assert(same_form(&out, &out2));
    X = mat_dup(A, s + w);
    test_assert(rank_ok(E->hcap(Z, &X, &P, &X), &X));
    test_assert(same_form(&out, &X));

    test_assert((uint64_t)sum_size * cap_size == (uint64_t)W->prev_size * size);
    FRAME_CLOSE(f);
    W->pairs++;
    return 0;
}

/* The CRT parts of a module, for M4's 2-part and odd part: |L| = |L mod 2^alpha| |L mod o|. */
static int
m3_crt(const engine_t *E, const glimdd_zn_t *Z, const glimdd_mat_t *H, uint32_t size, m3_work_t *W)
{
    uint32_t alpha, o;
    zn_two_adic(Z->N, &alpha, &o);
    if (alpha == 0 || o == 1) return 0;

    const uint32_t parts[2] = { (uint32_t)1 << alpha, o };
    uint64_t product = 1;
    for (uint32_t k = 0; k < 2; k++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_zn_t Zp;
        zn_init(&Zp, parts[k]);
        glimdd_mat_t B = mat_dup(H, H->nrows + H->ncols);
        glimdd_mat_reduce(&Zp, &B);
        for (uint32_t i = 0; i < B.nrows; i++) {
            test_assert(B.piv[i] == GLIMDD_NOPIV);
            for (uint32_t j = 0; j < B.ncols; j++)
                test_assert(glimdd_mat_row(&B, i)[j] == glimdd_mat_row(H, i)[j] % parts[k]);
        }
        test_assert(rank_ok(E->howell(&Zp, &B), &B));
        if (own_form(parts[k], &B)) return 1;
        product *= own_size(parts[k], &B);
        FRAME_CLOSE(f);
    }
    test_assert(product == size);
    W->crt++;
    return 0;
}

/* Zero columns anywhere stay zero columns of the form: the active columns of design 1.3. */
static int
m3_zero_columns(const engine_t *E, const glimdd_zn_t *Z, uint64_t *rng, const gens_t *g, const glimdd_mat_t *H)
{
    const uint32_t w = g->w;
    const uint32_t at = (uint32_t)rnd_below(rng, w + 1);
    gens_t wider;
    wider.s = g->s;
    wider.w = w + 1;
    for (uint32_t i = 0; i < g->s; i++) {
        for (uint32_t j = 0; j <= w; j++)
            wider.v[i][j] = j < at ? g->v[i][j] : j == at ? 0 : g->v[i][j - 1];
    }
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_mat_t B = form_of(E, Z, &wider);
    test_assert(B.nrows == H->nrows);
    for (uint32_t i = 0; i < H->nrows; i++) {
        const glimdd_dig_t *r = glimdd_mat_row(H, i), *q = glimdd_mat_row(&B, i);
        for (uint32_t j = 0; j <= w; j++) test_assert(q[j] == (j < at ? r[j] : j == at ? 0 : r[j - 1]));
    }
    FRAME_CLOSE(f);
    return 0;
}

static int
m3_module(const engine_t *E, const glimdd_zn_t *Z, cell_t *cells, const gens_t *g, uint64_t *rng, m3_work_t *W)
{
    const uint32_t N = Z->N, w = g->w, s = g->s;
    const cell_t *c = cell_get(cells, N, w);
    const glimdd_frame_t f = glimdd_scratch_open();

    const glimdd_mat_t A = gens_mat(g, 0);
    const glimdd_mat_t H = form_of(E, Z, g);
    if (own_form(N, &H)) return 1;

    /* span(H) = span(gens), by closure; |span| = the product of N/p; the length. */
    const uint32_t size = cell_span(c, &A, s, W->map, W->list);
    const uint32_t size_h = cell_span(c, &H, H.nrows, W->map2, W->list2);
    test_assert(size == size_h);
    test_assert(memcmp(W->map, W->map2, c->total) == 0);
    test_assert(glimdd_hsize(Z, &H) == size);
    test_assert(glimdd_hlength(Z, &H) == own_omega(size));
    test_assert(own_length(N, &H) == own_omega(size));

    if (alt_forms(E, Z, rng, g, &H)) return 1;
    if (m3_zero_columns(E, Z, rng, g, &H)) return 1;
    if (m3_cosets(E, Z, c, &H, size, W)) return 1;

    glimdd_mat_t K;
    if (m3_kernel(E, Z, cells, &A, s, size, &K, W)) return 1;
    if (m3_solver(E, Z, c, &A, s, &K, W)) return 1;
    if (m3_dual(E, Z, c, &A, s, &H, W)) return 1;
    if (m3_crt(E, Z, &H, size, W)) return 1;

    if (W->have_prev && m3_pair(E, Z, c, &A, s, size, W)) return 1;
    W->prev = *g;
    W->prev_size = size;
    W->have_prev = true;
    memcpy(W->map_prev, W->map, c->total);
    memcpy(W->list_prev, W->list, (size_t)size * sizeof(uint32_t));

    FRAME_CLOSE(f);
    W->modules++;
    return 0;
}

/* The zero module as no rows and as rows of 0 and of N entries, the identity, a unimodular
 * basis, then <count> random modules of 0 to 8 generators. */
static int
m3_cell(const engine_t *E, const glimdd_zn_t *Z, cell_t *cells, uint32_t w, uint32_t count, m3_work_t *W)
{
    const uint32_t N = Z->N;
    uint64_t rng = test_seed ^ ((uint64_t)N << 32) ^ ((uint64_t)w << 8);
    W->have_prev = false;

    gens_t g;
    for (uint32_t i = 0; i < 4 + count; i++) {
        switch (i) {
        case 0:
            g.s = 0;
            g.w = w;
            break;
        case 1:
            gens_zero_rows(N, w, &g);
            break;
        case 2:
            gens_identity(w, &g);
            break;
        case 3:
            gens_identity(w, &g);
            gens_unimodular(&rng, N, &g);
            break;
        default:
            rand_gens(&rng, N, w, 8, false, &g);
            break;
        }
        if (m3_module(E, Z, cells, &g, &rng, W)) {
            fprintf(stderr, "M3, N = %u, width %u, module %u of %s\n", N, w, i, E->name);
            return 1;
        }
    }
    return 0;
}

/* How many random modules a cell gets: the checks walk all of Z_N^w, some more than once. */
static uint32_t
m3_count(uint32_t total)
{
    uint32_t count = (UINT32_C(1) << 18) / total;
    if (count > 100) count = 100;
    if (count < 8) count = 8;
    return count * test_scale;
}

static void
cells_free(cell_t *cells)
{
    for (uint32_t w = 0; w < CELL_WIDTHS; w++) {
        free(cells[w].dec);
        cells[w].dec = NULL;
    }
}

static const uint32_t m3_Ns[] = { 1, 2, 3, 4, 6, 8, 9, 12, 16 };

/* The enumeration over one engine; with <xgcd>, on the forced path at the prime powers, up to <max_total>
 * codes. */
static int
m3_enumeration(const engine_t *E, bool xgcd, uint32_t max_total)
{
    const double t0 = now_seconds();
    m3_work_t W;
    if (m3_work_make(&W)) return 1;
    cell_t cells[CELL_WIDTHS];
    memset(cells, 0, sizeof(cells));
    uint32_t ncells = 0;

    for (size_t n = 0; n < sizeof(m3_Ns) / sizeof(m3_Ns[0]); n++) {
        const uint32_t N = m3_Ns[n];
        glimdd_zn_t Z;
        fx_ring(&Z, N, xgcd);
        if (fx_skip(E, &Z, xgcd)) continue;
        /* Over Z_1 any width has one vector. */
        const uint32_t wmax = N == 1 ? 5 : CELL_WIDTHS - 1;
        for (uint32_t w = 1; w <= wmax; w++) {
            const uint32_t total = cell_total(N, w);
            if (total == 0 || total > max_total) break;
            if (m3_cell(E, &Z, cells, w, m3_count(total), &W)) return 1;
            ncells++;
        }
        cells_free(cells);
    }
    m3_work_free(&W);
    /* Nothing was skipped: the cells of m3_Ns with N^w <= 2^16, and 5 at N = 1. */
    if (!xgcd && max_total == CELL_CODES && takes_every_N(E)) test_assert(ncells == 63);

    printf("%s enumeration on %s, %s path, %u cells: %" PRIu64 " modules, %" PRIu64 " + %" PRIu64
           " kernels (enumerated + certified), %" PRIu64 " reductions, %" PRIu64 " solves, %" PRIu64
           " duals, %" PRIu64 " sum/cap pairs (%" PRIu64 " direct), %" PRIu64 " CRT splits [%.2f s]\n",
           xgcd ? "M4" : "M3", E->name, xgcd ? "xgcd" : "its own", ncells, W.modules, W.kernels_enum,
           W.kernels_cert, W.reduced, W.solved, W.duals, W.pairs, W.pairs_direct, W.crt, now_seconds() - t0);
    return 0;
}

/* --- M3w: certificates at large N ------------------------------------------- */

typedef struct {
    const char *tag;
    uint32_t N, w, s;
    uint32_t gens[2][2];
    uint32_t nrows;
    uint32_t rows[2][2];
} wide_edge_t;

/* The seven forms worked by hand in the reference test (EDGE_WIDE). */
static const wide_edge_t wide_edges[] = {
    { "Z65535_31",     65535, 2, 1, { { 3, 1 }, { 0, 0 } },                 2, { { 3, 1 }, { 0, 21845 } } },
    { "Z65536_half",   65536, 2, 1, { { 32768, 1 }, { 0, 0 } },             2, { { 32768, 1 }, { 0, 2 } } },
    { "Z65521_unit",   65521, 2, 1, { { 65520, 3 }, { 0, 0 } },             1, { { 1, 65518 }, { 0, 0 } } },
    { "Z49152_3_5",    49152, 2, 1, { { 3, 5 }, { 0, 0 } },                 2, { { 3, 5 }, { 0, 16384 } } },
    { "Z49152_det1",   49152, 2, 2, { { 49151, 2 }, { 49150, 3 } },         2, { { 1, 0 }, { 0, 1 } } },
    { "Z65535_fib",    65535, 2, 2, { { 46368, 65534 }, { 28657, 65533 } }, 2, { { 1, 0 }, { 0, 1 } } },
    { "Z65536_fib_w1", 65536, 1, 2, { { 46368, 0 }, { 28657, 0 } },         1, { { 1, 0 }, { 0, 0 } } },
};

typedef struct {
    uint64_t modules, closed, solves, reductions, pairs, big;
} m3w_counts_t;

/*
 * Pinned by uniqueness: the shape and the Howell property (own_form), every generator
 * reduces to 0 modulo H, and every row of H has a witness w with w gens = h.
 */
static int
m3w_form(const engine_t *E, const glimdd_zn_t *Z, const glimdd_mat_t *A, uint32_t s, const glimdd_mat_t *H)
{
    const uint32_t N = Z->N, w = A->ncols;
    if (own_form(N, H)) return 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *x = dig_alloc(w), *wit = dig_alloc(s);
    for (uint32_t i = 0; i < s; i++) {
        memcpy(x, glimdd_mat_row(A, i), (size_t)w * sizeof(glimdd_dig_t));
        own_reduce(N, H, 0, x);
        test_assert(own_is_zero(x, w));
    }
    glimdd_mat_t S = glimdd_mat_alloc(w + s, w + s);
    test_assert(rank_ok(E->hsolver(Z, A, s, &S), &S));
    if (own_form(N, &S)) return 1;
    for (uint32_t i = 0; i < H->nrows; i++) {
        const glimdd_dig_t *h = glimdd_mat_row(H, i);
        test_assert(E->hsolve(Z, &S, s, h, wit));
        own_combo(N, wit, A, s, x);
        test_assert(memcmp(x, h, (size_t)w * sizeof(glimdd_dig_t)) == 0);
    }
    FRAME_CLOSE(f);
    return 0;
}

static int
m3w_kernel(const engine_t *E, const glimdd_zn_t *Z, const glimdd_mat_t *A, uint32_t s, const glimdd_mat_t *H,
           glimdd_mat_t *K)
{
    const uint32_t N = Z->N, w = A->ncols;
    *K = glimdd_mat_alloc(s, s);
    test_assert(rank_ok(E->hkernel(Z, A, K), K));
    if (own_form(N, K)) return 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *x = dig_alloc(w);
    for (uint32_t i = 0; i < K->nrows; i++) {
        own_combo(N, glimdd_mat_row(K, i), A, s, x);
        test_assert(own_is_zero(x, w));
    }
    /* With K inside the kernel, the lengths force equality; sizes overflow, at 65536^4 = 2^64. */
    test_assert(own_length(N, K) + own_length(N, H) == (uint64_t)s * own_omega(N));
    test_assert(glimdd_hlength(Z, K) == own_length(N, K));

    glimdd_mat_t K2 = mat_dup(K, 2 * s);
    test_assert(rank_ok(E->howell(Z, &K2), &K2));
    test_assert(same_form(&K2, K));
    FRAME_CLOSE(f);
    return 0;
}

/* w a = b, or b does not reduce to 0 by the certified H; and -w least modulo the kernel. */
static int
m3w_solver(const engine_t *E, const glimdd_zn_t *Z, const glimdd_mat_t *A, uint32_t s, const glimdd_mat_t *H,
           const glimdd_mat_t *K, uint64_t *rng, m3w_counts_t *cnt)
{
    const uint32_t N = Z->N, w = A->ncols;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t S = glimdd_mat_alloc(w + s, w + s);
    test_assert(rank_ok(E->hsolver(Z, A, s, &S), &S));
    glimdd_dig_t *b = dig_alloc(w), *y = dig_alloc(w);
    glimdd_dig_t *wit = dig_alloc(s), *c = dig_alloc(s), *neg = dig_alloc(s);
    for (uint32_t round = 0; round < 6; round++) {
        if (round % 2 == 0) {
            /* In the span. */
            for (uint32_t i = 0; i < s; i++) c[i] = (glimdd_dig_t)rnd_below(rng, N);
            own_combo(N, c, A, s, b);
        } else {
            for (uint32_t j = 0; j < w; j++) b[j] = (glimdd_dig_t)rnd_below(rng, N);
        }
        memcpy(y, b, (size_t)w * sizeof(glimdd_dig_t));
        own_reduce(N, H, 0, y);
        const bool in = own_is_zero(y, w);
        if (round % 2 == 0) test_assert(in);
        const bool found = E->hsolve(Z, &S, s, b, wit);
        test_assert(found == in);
        cnt->solves++;
        if (!found) continue;
        own_combo(N, wit, A, s, y);
        test_assert(memcmp(y, b, (size_t)w * sizeof(glimdd_dig_t)) == 0);
        for (uint32_t i = 0; i < s; i++) neg[i] = (glimdd_dig_t)((N - wit[i]) % N);
        memcpy(c, neg, (size_t)s * sizeof(glimdd_dig_t));
        own_reduce(N, K, 0, neg);
        test_assert(memcmp(c, neg, (size_t)s * sizeof(glimdd_dig_t)) == 0);
    }
    FRAME_CLOSE(f);
    return 0;
}

/* hreduce and hmember against the own reduction by the certified form. */
static int
m3w_reduce(const engine_t *E, const glimdd_zn_t *Z, const glimdd_mat_t *H, uint64_t *rng, m3w_counts_t *cnt)
{
    const uint32_t N = Z->N, w = H->ncols;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *x = dig_alloc(w), *y = dig_alloc(w);
    for (uint32_t round = 0; round < 8; round++) {
        for (uint32_t j = 0; j < w; j++) {
            /* Round 0: the lanes that are largest; round 1: 0, as a lane above N where it fits. */
            const uint64_t v = round == 0 ? N - 1 : round == 1 ? (N == 65536 ? 0 : N) : rnd_below(rng, N);
            x[j] = (glimdd_dig_t)v;
            y[j] = x[j];
        }
        own_reduce(N, H, 0, y);
        test_assert(E->hmember(Z, H, x) == own_is_zero(y, w));
        E->hreduce(Z, H, x);
        test_assert(memcmp(x, y, (size_t)w * sizeof(glimdd_dig_t)) == 0);
        /* Below every pivot, so the least of its coset, given the Howell property. */
        for (uint32_t i = 0; i < H->nrows; i++) {
            const glimdd_dig_t *r = glimdd_mat_row(H, i);
            const uint32_t c = own_lead(r, w);
            test_assert((uint32_t)x[c] < (uint32_t)r[c]);
        }
        cnt->reductions++;
    }
    FRAME_CLOSE(f);
    return 0;
}

/* Width 1: the form is {(gcd(gens, N))}, empty when that gcd is N, and hreduce(x) = x mod the gcd. */
static int
m3w_closed_form(const engine_t *E, const glimdd_zn_t *Z, const glimdd_mat_t *A, uint32_t s, const glimdd_mat_t *H,
                uint64_t *rng, m3w_counts_t *cnt)
{
    const uint32_t N = Z->N;
    uint32_t d = N;
    for (uint32_t i = 0; i < s; i++) d = own_gcd(d, glimdd_mat_row(A, i)[0] % N);
    test_assert(H->nrows == (d == N ? 0u : 1u));
    if (d != N) test_assert(glimdd_mat_row(H, 0)[0] == d);
    const uint32_t xs[] = { 0, 1, d - 1, d % N, (d + 1) % N, N - 1, N - 2, (uint32_t)rnd_below(rng, N),
                            (uint32_t)rnd_below(rng, N) };
    for (size_t i = 0; i < sizeof(xs) / sizeof(xs[0]); i++) {
        glimdd_dig_t x = (glimdd_dig_t)xs[i];
        E->hreduce(Z, H, &x);
        test_assert(x == xs[i] % d);
    }
    cnt->closed++;
    return 0;
}

/* The dual: its rows annihilate H, the lengths add up, and the dual of the dual is H. */
static int
m3w_dual(const engine_t *E, const glimdd_zn_t *Z, const glimdd_mat_t *H)
{
    const uint32_t N = Z->N, w = H->ncols;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t D = glimdd_mat_alloc(w, w);
    test_assert(rank_ok(E->hdual(Z, H, w, &D), &D));
    if (own_form(N, &D)) return 1;
    for (uint32_t i = 0; i < D.nrows; i++) {
        for (uint32_t k = 0; k < H->nrows; k++) {
            uint64_t dot = 0;
            for (uint32_t j = 0; j < w; j++)
                dot = (dot + (uint64_t)glimdd_mat_row(&D, i)[j] * glimdd_mat_row(H, k)[j]) % N;
            test_assert(dot == 0);
        }
    }
    test_assert(own_length(N, H) + own_length(N, &D) == (uint64_t)w * own_omega(N));
    glimdd_mat_t DD = glimdd_mat_alloc(w, w);
    test_assert(rank_ok(E->hdual(Z, &D, w, &DD), &DD));
    test_assert(same_form(&DD, H));
    FRAME_CLOSE(f);
    return 0;
}

static int
m3w_module(const engine_t *E, const glimdd_zn_t *Z, const gens_t *g, uint64_t *rng, m3w_counts_t *cnt)
{
    const uint32_t N = Z->N;
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_mat_t A = gens_mat(g, 0);
    const glimdd_mat_t H = form_of(E, Z, g);
    if (m3w_form(E, Z, &A, g->s, &H)) return 1;
    test_assert(glimdd_hlength(Z, &H) == own_length(N, &H));
    test_assert(glimdd_hsize(Z, &H) == own_size(N, &H));
    if (alt_forms(E, Z, rng, g, &H)) return 1;

    glimdd_mat_t K;
    if (m3w_kernel(E, Z, &A, g->s, &H, &K)) return 1;
    if (m3w_solver(E, Z, &A, g->s, &H, &K, rng, cnt)) return 1;
    if (m3w_reduce(E, Z, &H, rng, cnt)) return 1;
    if (g->w == 1 && m3w_closed_form(E, Z, &A, g->s, &H, rng, cnt)) return 1;
    if (m3w_dual(E, Z, &H)) return 1;
    FRAME_CLOSE(f);
    cnt->modules++;
    return 0;
}

/* Sum and intersection: pinned by the shape, witnesses for the sum, membership of the cap, the lengths. */
static int
m3w_pair(const engine_t *E, const glimdd_zn_t *Z, const gens_t *a, const gens_t *b, m3w_counts_t *cnt)
{
    const uint32_t N = Z->N, w = a->w;
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_mat_t A = gens_mat(a, 0), B = gens_mat(b, 0);
    const glimdd_mat_t HA = form_of(E, Z, a), HB = form_of(E, Z, b);
    glimdd_mat_t Hs = glimdd_mat_alloc(w, w), Hc = glimdd_mat_alloc(w, w);
    test_assert(rank_ok(E->hsum(Z, &A, &B, &Hs), &Hs));
    test_assert(rank_ok(E->hcap(Z, &A, &B, &Hc), &Hc));

    gens_t u = *a;
    for (uint32_t i = 0; i < b->s; i++) memcpy(gens_append(&u), b->v[i], sizeof(u.v[0]));
    const glimdd_mat_t U = gens_mat(&u, 0);
    if (m3w_form(E, Z, &U, u.s, &Hs)) return 1;

    if (own_form(N, &Hc)) return 1;
    glimdd_dig_t *x = dig_alloc(w);
    for (uint32_t i = 0; i < Hc.nrows; i++) {
        memcpy(x, glimdd_mat_row(&Hc, i), (size_t)w * sizeof(glimdd_dig_t));
        own_reduce(N, &HA, 0, x);
        test_assert(own_is_zero(x, w));
        memcpy(x, glimdd_mat_row(&Hc, i), (size_t)w * sizeof(glimdd_dig_t));
        own_reduce(N, &HB, 0, x);
        test_assert(own_is_zero(x, w));
    }
    test_assert(own_length(N, &Hs) + own_length(N, &Hc) == own_length(N, &HA) + own_length(N, &HB));
    FRAME_CLOSE(f);
    cnt->pairs++;
    return 0;
}

/* The 8 fixed generating sets and the random modules at one (N, width), each with the one before it. */
static int
m3w_cell(const engine_t *E, const glimdd_zn_t *Z, uint32_t w, m3w_counts_t *cnt)
{
    const uint32_t N = Z->N;
    uint64_t rng = test_seed ^ ((uint64_t)N << 24) ^ ((uint64_t)w << 4) ^ UINT64_C(0x4d3377);
    const uint32_t nrandom = 40 * test_scale;
    gens_t g, prev;
    prev.s = 0;
    prev.w = w;
    for (uint32_t i = 0; i < 8 + nrandom; i++) {
        g.w = w;
        g.s = 0;
        switch (i) {
        case 0:     /* the zero module as no rows */
            break;
        case 1:     /* and as rows of 0 and of N entries */
            gens_zero_rows(N, w, &g);
            break;
        case 2:     /* the identity */
            gens_identity(w, &g);
            break;
        case 3:     /* a unimodular basis */
            gens_identity(w, &g);
            gens_unimodular(&rng, N, &g);
            break;
        case 4:     /* rows of N - 1 and N - 2 entries, */
        case 5:     /* with a row of -1 */
            g.s = i == 4 ? 2 : 3;
            for (uint32_t j = 0; j < w; j++) {
                g.v[0][j] = (glimdd_dig_t)(N - 1);
                g.v[1][j] = (glimdd_dig_t)(N - 2);
                g.v[2][j] = (glimdd_dig_t)(N - 1);
            }
            break;
        case 6:     /* the Fibonacci pair, */
        case 7:     /* in both orders */
            g.s = 2;
            g.v[i - 6][0] = 46368 % N;
            g.v[7 - i][0] = 28657 % N;
            g.v[i - 6][1] = (glimdd_dig_t)(N - 1);
            g.v[7 - i][1] = (glimdd_dig_t)(N - 2);
            break;
        default:
            /* Mostly large modules, some cut down to at most 2^15 elements. */
            rand_gens(&rng, N, w, 8, rnd_below(&rng, 10) < 3, &g);
            break;
        }
        if (m3w_module(E, Z, &g, &rng, cnt) || m3w_pair(E, Z, &prev, &g, cnt)) {
            fprintf(stderr, "M3w, N = %u, width %u, module %u of %s\n", N, w, i, E->name);
            return 1;
        }
        prev = g;
    }
    return 0;
}

/*
 * A matrix of the size a level with k >= 1 has, past the arena's first chunk, pinned by
 * the same certificates. Sizes overflow here, where hsize saturates.
 */
static int
m3w_big(const engine_t *E, const glimdd_zn_t *Z, uint64_t *rng, m3w_counts_t *cnt)
{
    const uint32_t N = Z->N, c = 96, s = 64;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t A = glimdd_mat_alloc(s, c), H = glimdd_mat_alloc(s + c, c);
    for (uint32_t i = 0; i < s; i++) {
        rand_row(rng, N, c, glimdd_mat_row(&A, i));
        memcpy(glimdd_mat_row(&H, i), glimdd_mat_row(&A, i), (size_t)c * sizeof(glimdd_dig_t));
    }
    A.nrows = s;
    H.nrows = s;
    test_assert(rank_ok(E->howell(Z, &H), &H));
    if (m3w_form(E, Z, &A, s, &H)) return 1;
    test_assert(glimdd_hlength(Z, &H) == own_length(N, &H));
    test_assert(glimdd_hsize(Z, &H) == own_size(N, &H));

    glimdd_mat_t K;
    if (m3w_kernel(E, Z, &A, s, &H, &K)) return 1;
    if (m3w_solver(E, Z, &A, s, &H, &K, rng, cnt)) return 1;
    if (m3w_reduce(E, Z, &H, rng, cnt)) return 1;
    if (m3w_dual(E, Z, &H)) return 1;
    FRAME_CLOSE(f);
    cnt->big++;
    return 0;
}

static int
m3w_wide(const engine_t *E, bool xgcd)
{
    const double t0 = now_seconds();
    m3w_counts_t cnt;
    memset(&cnt, 0, sizeof(cnt));

    uint64_t rng = test_seed ^ UINT64_C(0x4d3365);
    uint32_t nedge = 0;
    for (size_t i = 0; i < sizeof(wide_edges) / sizeof(wide_edges[0]); i++) {
        const wide_edge_t *W = &wide_edges[i];
        glimdd_zn_t Z;
        fx_ring(&Z, W->N, xgcd);
        if (fx_skip(E, &Z, xgcd)) continue;
        gens_t g;
        g.s = W->s;
        g.w = W->w;
        for (uint32_t r = 0; r < W->s; r++)
            for (uint32_t j = 0; j < W->w; j++) g.v[r][j] = (glimdd_dig_t)W->gens[r][j];
        const glimdd_frame_t f = glimdd_scratch_open();
        const glimdd_mat_t H = form_of(E, &Z, &g);
        bool same = H.nrows == W->nrows;
        for (uint32_t r = 0; same && r < W->nrows; r++)
            for (uint32_t j = 0; j < W->w; j++) same = same && glimdd_mat_row(&H, r)[j] == W->rows[r][j];
        if (!same) {
            fprintf(stderr, "edge form %s:\n", W->tag);
            show_matrix("  got", &H);
        }
        test_assert(same);
        FRAME_CLOSE(f);
        if (m3w_module(E, &Z, &g, &rng, &cnt)) {
            fprintf(stderr, "M3w, edge form %s of %s\n", W->tag, E->name);
            return 1;
        }
        nedge++;
    }

    for (size_t n = 0; n < LARGE_NS; n++) {
        glimdd_zn_t Z;
        fx_ring(&Z, large_Ns[n], xgcd);
        if (fx_skip(E, &Z, xgcd)) continue;
        for (uint32_t w = 1; w <= 2; w++)
            if (m3w_cell(E, &Z, w, &cnt)) return 1;
    }

    static const uint32_t big_Ns[] = { 8, 12, 65535, 65521, 49152, 65536 };
    for (size_t n = 0; n < sizeof(big_Ns) / sizeof(big_Ns[0]); n++) {
        glimdd_zn_t Z;
        fx_ring(&Z, big_Ns[n], xgcd);
        if (fx_skip(E, &Z, xgcd)) continue;
        for (uint32_t i = 0; i < test_scale; i++) {
            if (m3w_big(E, &Z, &rng, &cnt)) {
                fprintf(stderr, "M3w, a large matrix over Z_%u of %s\n", big_Ns[n], E->name);
                return 1;
            }
        }
    }

    /* Nothing was skipped: at scale 1, the 391 modules of design 5.3. */
    if (!xgcd && takes_every_N(E)) {
        const uint64_t edges = sizeof(wide_edges) / sizeof(wide_edges[0]);
        const uint64_t cells = LARGE_NS * 2, per_cell = 8 + (uint64_t)40 * test_scale;
        test_assert(nedge == edges);
        test_assert(cnt.modules == edges + cells * per_cell);
        test_assert(cnt.pairs == cells * per_cell);
        test_assert(cnt.big == (sizeof(big_Ns) / sizeof(big_Ns[0])) * test_scale);
    }

    printf("%s large N on %s, %s path: %u edge forms, %" PRIu64 " modules certified, %" PRIu64
           " against the closed form, %" PRIu64 " solves, %" PRIu64 " reductions, %" PRIu64
           " sum/cap pairs, %" PRIu64 " large matrices [%.2f s]\n",
           xgcd ? "M4" : "M3w", E->name, xgcd ? "xgcd" : "its own", nedge, cnt.modules, cnt.closed,
           cnt.solves, cnt.reductions, cnt.pairs, cnt.big, now_seconds() - t0);
    return 0;
}

/* --- M4: the two paths, and the engines, agree -------------------------------- */

/* Prime powers across the range: where the chain path runs, to the top of the lanes. */
static const uint32_t m4_prime_powers[] = {
    2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536,
    3, 9, 27, 81, 243, 729, 2187, 6561, 19683, 59049,
    5, 25, 125, 625, 3125, 15625, 7, 49, 343, 2401, 16807, 11, 121, 1331, 14641,
    31, 961, 29791, 37, 1369, 50653, 127, 16129, 251, 63001, 257, 65521,
};

/* One module on rings Za and Zb, engines Ea and Eb: every routine gives the same bytes. */
static int
m4_compare(const engine_t *Ea, const glimdd_zn_t *Za, const engine_t *Eb, const glimdd_zn_t *Zb,
           const gens_t *g, const gens_t *g2)
{
    const uint32_t w = g->w, s = g->s;
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_mat_t A = gens_mat(g, 0), A2 = gens_mat(g2, 0);

    const glimdd_mat_t Ha = form_of(Ea, Za, g), Hb = form_of(Eb, Zb, g);
    test_assert(same_form(&Ha, &Hb));
    test_assert(glimdd_hsize(Za, &Ha) == glimdd_hsize(Zb, &Hb));
    test_assert(glimdd_hlength(Za, &Ha) == glimdd_hlength(Zb, &Hb));

    glimdd_mat_t ca = glimdd_mat_alloc(s, s), cb = glimdd_mat_alloc(s, s);
    test_assert(rank_ok(Ea->hkernel(Za, &A, &ca), &ca));
    test_assert(rank_ok(Eb->hkernel(Zb, &A, &cb), &cb));
    test_assert(same_form(&ca, &cb));

    glimdd_mat_t sa = glimdd_mat_alloc(w + s, w + s), sb = glimdd_mat_alloc(w + s, w + s);
    test_assert(rank_ok(Ea->hsolver(Za, &A, s, &sa), &sa));
    test_assert(rank_ok(Eb->hsolver(Zb, &A, s, &sb), &sb));
    test_assert(same_form(&sa, &sb));

    glimdd_mat_t ra = glimdd_mat_alloc(w, w), rb = glimdd_mat_alloc(w, w);
    test_assert(rank_ok(Ea->hsum(Za, &A, &A2, &ra), &ra));
    test_assert(rank_ok(Eb->hsum(Zb, &A, &A2, &rb), &rb));
    test_assert(same_form(&ra, &rb));
    test_assert(rank_ok(Ea->hcap(Za, &A, &A2, &ra), &ra));
    test_assert(rank_ok(Eb->hcap(Zb, &A, &A2, &rb), &rb));
    test_assert(same_form(&ra, &rb));
    test_assert(rank_ok(Ea->hdual(Za, &Ha, w, &ra), &ra));
    test_assert(rank_ok(Eb->hdual(Zb, &Hb, w, &rb), &rb));
    test_assert(same_form(&ra, &rb));
    FRAME_CLOSE(f);
    return 0;
}

static int
m4_paths(const engine_t *E)
{
    const double t0 = now_seconds();
    const engine_t *E0 = &glimdd_howell_engines[0];
    uint64_t rng = test_seed ^ UINT64_C(0x4d34);
    uint64_t modules = 0;
    gens_t g, g2;
    for (size_t n = 0; n < sizeof(m4_prime_powers) / sizeof(m4_prime_powers[0]); n++) {
        const uint32_t N = m4_prime_powers[n];
        glimdd_zn_t Z, Zx;
        zn_init(&Z, N);
        zn_init_xgcd(&Zx, N);
        test_assert(Z.p != 0);
        if (!E->accepts(&Z)) continue;
        for (uint32_t i = 0; i < 80 * test_scale; i++) {
            const uint32_t w = 1 + (uint32_t)rnd_below(&rng, 24);
            const bool capped = rnd_below(&rng, 4) == 0;
            rand_gens(&rng, N, w, 12, capped, &g);
            rand_gens(&rng, N, w, 12, capped, &g2);
            /* This engine's two paths; and its own path against the first engine's. */
            if (m4_compare(E, &Z, E, &Zx, &g, &g2) || (E != E0 && m4_compare(E, &Z, E0, &Z, &g, &g2))) {
                fprintf(stderr, "M4, N = %u, module %u, on %s\n", N, i, E->name);
                return 1;
            }
            modules++;
        }
    }
    /* Nothing was skipped. */
    if (takes_every_N(E))
        test_assert(modules == (sizeof(m4_prime_powers) / sizeof(m4_prime_powers[0])) * 80 * test_scale);
    printf("M4 paths on %s: %" PRIu64 " random modules over %zu prime powers, every routine byte for byte"
           " [%.2f s]\n",
           E->name, modules, sizeof(m4_prime_powers) / sizeof(m4_prime_powers[0]), now_seconds() - t0);

    /* And the fixtures, the large N and the enumeration again on the forced path. */
    if (m2_fixtures(E, true)) return 1;
    if (m3w_wide(E, true)) return 1;
    if (m3_enumeration(E, true, 1u << 10)) return 1;
    return 0;
}

/* --- Sessions, for the stab table ------------------------------------------------ */

/*
 * The widest session: 64 qubits at W=1, and 66 at W=2, so that a placement on its last qubits
 * crosses the word boundary and a fibre has X cells in both words.
 */
#define TEST_WIDE_N (LIMDD_PAULI_WORDS >= 2 ? UINT32_C(66) : UINT32_C(64))

typedef struct session session_t;

struct session {
    uint32_t n, k, q;
    bool x, dual;           /* the group has X; dual storage is on (design 3.3) */
    bool counted;           /* the group's table with its collector's entries counted (gc_calls) */
    unsigned workers;       /* Lace's */
    uint32_t mode;          /* for fn */
    size_t body, lim, stab;
    int (*fn)(const session_t *);
    uint64_t seed;
};

/*
 * The Lace workers of a session, GLIMDD_TEST_WORKERS, 1 to 8 (by default 1). M6's marks and M7's
 * concurrency part always run on 8, the statics part on 1. A session's tables are at least 4096
 * buckets, the least size of design 0.3 up to 8 workers.
 */
static unsigned test_workers = 1;

static session_t
session_of(uint32_t n, uint32_t k, uint32_t q, bool x, bool dual, int (*fn)(const session_t *))
{
    session_t S;
    memset(&S, 0, sizeof(S));
    S.n = n;
    S.k = k;
    S.q = q;
    S.x = x;
    S.dual = dual;
    S.workers = test_workers;
    S.body = (size_t)1 << 18;
    S.lim = (size_t)1 << 14;
    S.stab = (size_t)1 << 14;
    S.fn = fn;
    S.seed = test_seed ^ ((uint64_t)n << 48 | (uint64_t)k << 40 | (uint64_t)q << 8 | (uint64_t)x << 1 | (uint64_t)dual);
    return S;
}


/*
 * Sylvan's start and end, in Lace tasks, so that what Sylvan hands from main to a worker inside them
 * (its RUN of a TOGETHER) happens on one worker and is no hand-off ThreadSanitizer cannot see.
 */
TASK_4(int, sylvan_start_task, size_t, weights, double, tol, int, backend, int, norm)
{
    handoff_take();
    sylvan_set_sizes(1LL << 14, 1LL << 14, 1LL << 14, 1LL << 14);
    sylvan_init_package();
    qsylvan_init_simulator(weights, weights, tol, backend, norm);
    handoff_all();
    handoff_give();
    return 0;
}

VOID_TASK_0(sylvan_stop_task)
{
    handoff_take();
    handoff_all();
    sylvan_quit();
    handoff_give();
}

static void
sylvan_start(size_t weights, double tol, int backend, int norm)
{
    handoff_give();
    (void)RUN(sylvan_start_task, weights, tol, backend, norm);
    handoff_take();
}

static void
sylvan_stop(void)
{
    handoff_give();
    RUN(sylvan_stop_task);
    handoff_take();
}

/*
 * The collector's eight entries, counted: a copy of the group's table whose gc_* entries count their
 * calls and go on to the group's own, for the numbers of the gate's (e). The count of a mark entry is
 * written by every marking worker; it is a test's.
 */
enum { GC_CLEAR, GC_MARK_LIM, GC_MARK_STAB, GC_SWEEP, GC_REMAP, GC_REHASH, GC_WANTED, GC_FLOORS, GC_ENTRIES };

static const char *const gc_entry_name[GC_ENTRIES] = {
    "gc_clear", "gc_mark_lim", "gc_mark_stab", "gc_sweep", "gc_remap_weights", "gc_rehash", "gc_wanted", "gc_floors",
};

static _Atomic(uint64_t) gc_calls[GC_ENTRIES];
static limdd_group_t counted_group;
static limdd_group_t counted_inner;

static void counted_clear(void) { atomic_fetch_add_explicit(&gc_calls[GC_CLEAR], 1, memory_order_relaxed); counted_inner.gc_clear(); }
static void counted_mark_lim(LIMDD_LIM l) { atomic_fetch_add_explicit(&gc_calls[GC_MARK_LIM], 1, memory_order_relaxed); counted_inner.gc_mark_lim(l); }
static void counted_mark_stab(uint64_t s) { atomic_fetch_add_explicit(&gc_calls[GC_MARK_STAB], 1, memory_order_relaxed); counted_inner.gc_mark_stab(s); }
static void counted_sweep(void) { atomic_fetch_add_explicit(&gc_calls[GC_SWEEP], 1, memory_order_relaxed); counted_inner.gc_sweep(); }
static size_t counted_remap(void) { atomic_fetch_add_explicit(&gc_calls[GC_REMAP], 1, memory_order_relaxed); return counted_inner.gc_remap_weights(); }
static void counted_rehash(void) { atomic_fetch_add_explicit(&gc_calls[GC_REHASH], 1, memory_order_relaxed); counted_inner.gc_rehash(); }
static bool counted_wanted(void) { atomic_fetch_add_explicit(&gc_calls[GC_WANTED], 1, memory_order_relaxed); return counted_inner.gc_wanted(); }
static void counted_floors(void) { atomic_fetch_add_explicit(&gc_calls[GC_FLOORS], 1, memory_order_relaxed); counted_inner.gc_floors(); }

/* The table g with its collector's entries counted from 0; written before the session's init, which reads its spec. */
static const limdd_group_t *
counted_group_of(const limdd_group_t *g)
{
    counted_inner = *g;
    counted_group = *g;
    counted_group.gc_clear = counted_clear;
    counted_group.gc_mark_lim = counted_mark_lim;
    counted_group.gc_mark_stab = counted_mark_stab;
    counted_group.gc_sweep = counted_sweep;
    counted_group.gc_remap_weights = counted_remap;
    counted_group.gc_rehash = counted_rehash;
    counted_group.gc_wanted = counted_wanted;
    counted_group.gc_floors = counted_floors;
    for (int i = 0; i < GC_ENTRIES; i++) atomic_store_explicit(&gc_calls[i], 0, memory_order_relaxed);
    return &counted_group;
}

static uint64_t
gc_count(int entry)
{
    return atomic_load_explicit(&gc_calls[entry], memory_order_relaxed);
}

static void
gc_counts_print(const char *what)
{
    printf("%s: the collector's entries called", what);
    for (int i = 0; i < GC_ENTRIES; i++) printf("%s %s %" PRIu64, i == 0 ? "" : ",", gc_entry_name[i], gc_count(i));
    printf("\n");
}

TASK_1(int, session_task, const session_t *, S)
{
    handoff_take();
    const limdd_group_spec_t spec = { .k = S->k, .q = S->q, .x = S->x };
    const limdd_group_t *const g0 = glimdd_group(spec);
    const limdd_group_t *const g = S->counted ? counted_group_of(g0) : g0;
    limdd_nodes_init_with(g, S->n, (size_t)1 << 14, S->body, S->lim, S->stab);
    test_assert(limdd_group == g);
    glimdd_set_dual_storage(S->dual);
    handoff_all();
    const int rc = S->fn(S);
    test_assert(glimdd_scratch_depth() == 0);
    handoff_all();
    limdd_nodes_quit();
    handoff_all();
    handoff_give();
    return rc;
}

/*
 * One session of a group on complex weights, from Lace's start to its stop; fn runs inside it, on the
 * worker that runs the session's task. The weight table has room for the 2q powers of w_2q four times over.
 */
static int
session_run(const session_t *S)
{
    size_t weights = (size_t)1 << 14;
    while (weights < 8 * (size_t)S->q) weights <<= 1;
    lace_start(S->workers, 0);
    sylvan_start(weights, -1.0, COMP_HASHMAP, NORM_LOW);
    handoff_give();
    const int rc = RUN(session_task, S);
    handoff_take();
    sylvan_stop();
    lace_stop();
    return rc;
}

/* What the three tables hold (glimdd_table_counts), read with no worker inserting. */
typedef struct {
    size_t body, lim, stab;
} counts_t;

static counts_t
counts_now(void)
{
    counts_t c;
    glimdd_table_counts(&c.body, &c.lim, &c.stab);
    return c;
}

static bool
counts_same(counts_t a, counts_t b)
{
    return a.body == b.body && a.lim == b.lim && a.stab == b.stab;
}

/* In a count's place: any count. */
#define COUNT_ANY UINT64_MAX

#ifndef NDEBUG
static void
count_open(void)
{
    glimdd_count_reset();
    glimdd_stab_count_reset();
}

/*
 * Whether the window since count_open holds these counts of the calling thread: stab lookups, stab
 * reads (this file's library, qsylvan_glimdd_module.h), body lookups, body reads and LIM lookups (D33,
 * D61). It says what it holds if not.
 */
static bool
count_is(const char *what, uint64_t sl, uint64_t sr, uint64_t bl, uint64_t br, uint64_t ll)
{
    const uint64_t got[5] = { glimdd_stab_count_lookups(), glimdd_stab_count_reads(), glimdd_count_lookups(),
                              glimdd_count_reads(), glimdd_count_lim_lookups() };
    const uint64_t want[5] = { sl, sr, bl, br, ll };
    for (int i = 0; i < 5; i++) {
        if (want[i] == COUNT_ANY || want[i] == got[i]) continue;
        fprintf(stderr,
                "%s: counted %" PRIu64 " stab lookups, %" PRIu64 " stab reads, %" PRIu64 " body lookups, %" PRIu64
                " body reads, %" PRIu64 " LIM lookups; count %d should be %" PRIu64 "\n",
                what, got[0], got[1], got[2], got[3], got[4], i, want[i]);
        return false;
    }
    return true;
}
/*
 * The body cells of the rows of R and of t fibres, by the test's own count: a row's body holds a cell per
 * nonzero digit and no X cell, and a fibre's an X cell per nonzero word of its mask and a cell per nonzero
 * digit (design 2.2, 3.1). Interning makes a lookup per cell (3.4) and loading a read per cell (D33), so
 * these are exact counts: a read of a body cell past glimdd_cell_read would leave the count short. Only in
 * the arguments of COUNT_IS, which a build with NDEBUG drops.
 */
static uint64_t
own_cells(const glimdd_mat_t *R, uint32_t t, const glimdd_xel_t *fib)
{
    uint64_t n = 0;
    for (uint32_t i = 0; i < R->nrows; i++) {
        const glimdd_dig_t *r = glimdd_mat_row(R, i);
        for (uint32_t j = 0; j + 1 < R->ncols; j++) n += r[j] != 0;
    }
    for (uint32_t i = 0; i < t; i++) {
        for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++) n += fib[i].x.w[w] != 0;
        const uint32_t M = glimdd_level_M(fib[i].level);
        for (uint32_t j = 0; j < M; j++) n += fib[i].d[j] != 0;
    }
    return n;
}
#define COUNT_OPEN() count_open()
#define COUNT_IS(what, sl, sr, bl, br, ll) test_assert(count_is((what), (sl), (sr), (bl), (br), (ll)))
#else
#define COUNT_OPEN() ((void)0)
#define COUNT_IS(what, sl, sr, bl, br, ll) ((void)0)
#endif

/* --- M5: the stores a session made, and what the stab table must hold -------------- */

/*
 * Every handle a session's M5 interned, with the row words its two lists must hold in order: the rows
 * of the first list (L's, or E's if dual), then the fibres. Read from the handles, never from a scan
 * of the table (D67), by m5_cells, and walked by m5_walk.
 */
#define REC_MAX 4096
#define REC_WORDS (UINT32_C(1) << 18)

typedef struct {
    uint64_t h;
    uint32_t level, nl, t, word;
    bool dual;
} rec_t;

static rec_t recs[REC_MAX];
static uint64_t rec_words[REC_WORDS];
static uint32_t nrecs, nrec_words;

static int
rec_find(uint64_t h)
{
    for (uint32_t i = 0; i < nrecs; i++)
        if (recs[i].h == h) return (int)i;
    return -1;
}

/*
 * Records the store h of the rows of R, on the level's full layout, and of t fibres, with the row words
 * of its lists, which xel_to_body makes here: hits, as h holds them. A handle seen before holds the same.
 */
static int
rec_add(uint64_t h, uint32_t level, const glimdd_mat_t *R, uint32_t t, const glimdd_xel_t *fib, bool dual)
{
    if (h == GLIMDD_STAB_TRIVIAL) return 0;
    const glimdd_frame_t f = glimdd_scratch_open();
    const uint32_t nl = R->nrows;
    uint64_t *w = (uint64_t *)glimdd_scratch_alloc((size_t)(nl + t) * sizeof(uint64_t));
    glimdd_xel_t e = xel_alloc(level);
    for (uint32_t i = 0; i < nl; i++) {
        xel_row_elem(&glimdd_session.Z, glimdd_mat_row(R, i), &e);
        w[i] = xel_to_body(&e, GLIMDD_WORD_ROW);
    }
    for (uint32_t i = 0; i < t; i++) w[nl + i] = xel_to_body(&fib[i], GLIMDD_WORD_FIBRE);
    const int j = rec_find(h);
    if (j >= 0) {
        const rec_t *r = &recs[j];
        test_assert(r->level == level && r->nl == nl && r->t == t && r->dual == dual);
        test_assert(memcmp(rec_words + r->word, w, (size_t)(nl + t) * sizeof(uint64_t)) == 0);
    } else {
        test_assert(nrecs < REC_MAX && nrec_words + nl + t <= REC_WORDS);
        recs[nrecs].h = h;
        recs[nrecs].level = level;
        recs[nrecs].nl = nl;
        recs[nrecs].t = t;
        recs[nrecs].word = nrec_words;
        recs[nrecs].dual = dual;
        memcpy(rec_words + nrec_words, w, (size_t)(nl + t) * sizeof(uint64_t));
        nrec_words += nl + t;
        nrecs++;
    }
    FRAME_CLOSE(f);
    return 0;
}

/* Records h2, the lists of the record of h at another level. */
static int
rec_relevel(uint64_t h, uint64_t h2, uint32_t level)
{
    const int j = rec_find(h);
    test_assert(j >= 0);
    const rec_t r = recs[j];
    const int k = rec_find(h2);
    if (k >= 0) {
        test_assert(recs[k].level == level && recs[k].nl == r.nl && recs[k].t == r.t && recs[k].dual == r.dual);
        test_assert(memcmp(rec_words + recs[k].word, rec_words + r.word, (size_t)(r.nl + r.t) * sizeof(uint64_t)) == 0);
        return 0;
    }
    test_assert(nrecs < REC_MAX);
    recs[nrecs] = r;
    recs[nrecs].h = h2;
    recs[nrecs].level = level;
    nrecs++;
    return 0;
}

/* What M5 saw over all its sessions, so that each kind of case is there at least once. */
typedef struct {
    uint64_t sessions, stores, duals, primal_flag_on, ties, fibres, both_words, wide_phase, maps, gens;
    uint64_t level0_roots, relevels, cosets, coset_fibres, coset_checks, members, stops, sentinels;
} m5_counts_t;

static m5_counts_t m5_seen;

/* --- M5: stores from random data ---------------------------------------------------- */

/* A random Howell form of up to <rows> rows, a lane nonzero with probability 1/density, in A (cap >= rows + ncols). */
static void
rand_form(uint64_t *rng, uint32_t rows, uint32_t density, glimdd_mat_t *A)
{
    const uint32_t q = glimdd_session.q;
    for (uint32_t i = 0; i < rows; i++) {
        glimdd_dig_t *r = glimdd_mat_row(A, i);
        for (uint32_t j = 0; j < A->ncols; j++) r[j] = rnd_below(rng, density) == 0 ? (glimdd_dig_t)rnd_below(rng, q) : 0;
    }
    A->nrows = rows;
    (void)glimdd_howell(&glimdd_session.Z, A);
}

/*
 * Up to <want> fibres at a level, for the full form A: an RREF basis of X-parts inside Q_level, by
 * ascending pivots, and each with random digits and phase made least in its fibre by the test's own
 * reduction of [d ..., p / 2] modulo A, the parity of p kept. In a session past 64 qubits, at a level
 * below 64, the first one has qubits in both words.
 */
static uint32_t
rand_fibres(uint64_t *rng, const session_t *S, uint32_t level, const glimdd_mat_t *A, uint32_t want,
            glimdd_xel_t *fib)
{
    const uint32_t n = S->n, q = S->q, M = glimdd_level_M(level);
    uint32_t t = want < n - level ? want : n - level, piv[8];
    if (t > 8) t = 8;
    for (uint32_t i = 0; i < t; i++) {
        uint32_t c;
        bool fresh;
        do {
            c = level + (uint32_t)rnd_below(rng, n - level);
            fresh = true;
            for (uint32_t j = 0; j < i; j++) fresh = fresh && piv[j] != c;
        } while (!fresh);
        piv[i] = c;
    }
    for (uint32_t i = 1; i < t; i++)
        for (uint32_t j = i; j > 0 && piv[j - 1] > piv[j]; j--) {
            const uint32_t s = piv[j];
            piv[j] = piv[j - 1];
            piv[j - 1] = s;
        }
    glimdd_dig_t *x = dig_alloc(M + 1);
    for (uint32_t i = 0; i < t; i++) {
        glimdd_xel_t *e = &fib[i];
        *e = xel_alloc(level);
        glimdd_xmask_flip(&e->x, piv[i]);
        for (uint32_t j = piv[i] + 1; j < n; j++) {
            bool pivot = false;
            for (uint32_t s = 0; s < t; s++) pivot = pivot || piv[s] == j;
            if (!pivot && rnd_below(rng, 3) == 0) glimdd_xmask_flip(&e->x, j);
        }
        if (i == 0 && n > 64 && piv[0] < 64) {
            for (uint32_t j = 64; j < n; j++) {
                bool pivot = false;
                for (uint32_t s = 0; s < t; s++) pivot = pivot || piv[s] == j;
                if (!pivot && !glimdd_xmask_has(&e->x, j)) {
                    glimdd_xmask_flip(&e->x, j);
                    break;
                }
            }
        }
        const uint32_t density = M < 6 ? 2 : M / 3;
        for (uint32_t j = 0; j < M; j++) x[j] = rnd_below(rng, density) == 0 ? (glimdd_dig_t)rnd_below(rng, q) : 0;
        const uint32_t p = (uint32_t)rnd_below(rng, 2 * (uint64_t)q);
        x[M] = (glimdd_dig_t)(p / 2);
        own_reduce(q, A, 0, x);
        memcpy(e->d, x, (size_t)M * sizeof(glimdd_dig_t));
        e->p = 2 * (uint32_t)x[M] + (p & 1);
        if (LIMDD_PAULI_WORDS >= 2 && e->x.w[0] != 0 && e->x.w[LIMDD_PAULI_WORDS - 1] != 0) m5_seen.both_words++;
        if (e->p >= 65536) m5_seen.wide_phase++;
    }
    return t;
}

/* Another generating set of span(A): its rows times units, shuffled, each plus multiples of the others, two combinations and a zero row more. */
static void
other_gens(uint64_t *rng, const glimdd_mat_t *A, glimdd_mat_t *G)
{
    const uint32_t q = glimdd_session.q, r = A->nrows, w = A->ncols;
    uint32_t perm[64];
    for (uint32_t i = 0; i < r; i++) perm[i] = i;
    for (uint32_t i = r; i > 1; i--) {
        const uint32_t j = (uint32_t)rnd_below(rng, i), s = perm[i - 1];
        perm[i - 1] = perm[j];
        perm[j] = s;
    }
    for (uint32_t i = 0; i < r; i++) {
        uint32_t u;
        do u = (uint32_t)rnd_below(rng, q);
        while (own_gcd(u, q) != 1);
        const glimdd_dig_t *a = glimdd_mat_row(A, perm[i]);
        glimdd_dig_t *g = glimdd_mat_row(G, i);
        for (uint32_t j = 0; j < w; j++) g[j] = (glimdd_dig_t)(((uint64_t)a[j] * u) % q);
    }
    for (uint32_t s = 0; r >= 2 && s < 2 * r; s++) {
        const uint32_t i = (uint32_t)rnd_below(rng, r), j = (i + 1 + (uint32_t)rnd_below(rng, r - 1)) % r;
        const uint32_t c = (uint32_t)rnd_below(rng, q);
        glimdd_dig_t *gi = glimdd_mat_row(G, i);
        const glimdd_dig_t *gj = glimdd_mat_row(G, j);
        for (uint32_t k = 0; k < w; k++) gi[k] = (glimdd_dig_t)(((uint64_t)gi[k] + (uint64_t)c * gj[k]) % q);
    }
    for (uint32_t s = 0; s < 3; s++) {
        glimdd_dig_t *g = glimdd_mat_row(G, r + s);
        memset(g, 0, (size_t)w * sizeof(glimdd_dig_t));
        for (uint32_t i = 0; s < 2 && i < r; i++) {
            const uint32_t c = (uint32_t)rnd_below(rng, q);
            const glimdd_dig_t *gi = glimdd_mat_row(G, i);
            for (uint32_t k = 0; k < w; k++) g[k] = (glimdd_dig_t)(((uint64_t)g[k] + (uint64_t)c * gi[k]) % q);
        }
    }
    G->nrows = r + 3;
}

/* The rows of A at level from (full layout), on the full layout of level to <= from, in B: the same rows, other columns. */
static void
relay_rows(const glimdd_mat_t *A, uint32_t from, uint32_t to, glimdd_mat_t *B)
{
    const uint32_t Mf = glimdd_level_M(from), Mt = glimdd_level_M(to);
    for (uint32_t i = 0; i < A->nrows; i++) {
        const glimdd_dig_t *a = glimdd_mat_row(A, i);
        glimdd_dig_t *b = glimdd_mat_row(B, i);
        memset(b, 0, (size_t)(Mt + 1) * sizeof(glimdd_dig_t));
        for (uint32_t j = 0; j < Mf; j++) {
            if (a[j] == 0) continue;
            glimdd_set_t s;
            glimdd_col_set(from, j, &s);
            b[glimdd_set_col(to, &s)] = a[j];
        }
        b[Mt] = a[Mf];
    }
    B->nrows = A->nrows;
    glimdd_mat_find_pivots(B);
}

/* e at level to <= its own, in the innermost open frame. */
static glimdd_xel_t
relay_elem(const glimdd_xel_t *e, uint32_t to)
{
    glimdd_xel_t r = xel_alloc(to);
    r.p = e->p;
    r.x = e->x;
    for (uint32_t j = 0; j < glimdd_level_M(e->level); j++) {
        if (e->d[j] == 0) continue;
        glimdd_set_t s;
        glimdd_col_set(e->level, j, &s);
        r.d[glimdd_set_col(to, &s)] = e->d[j];
    }
    return r;
}

/*
 * A on an explicit map, in out (cap >= A's rows): the map's columns are the okeys given, which must
 * hold A's support; its phase is A's.
 */
static void
map_rows(uint32_t level, const glimdd_cmap_t *map, const glimdd_mat_t *A, glimdd_mat_t *out)
{
    const uint32_t M = glimdd_level_M(level);
    for (uint32_t i = 0; i < A->nrows; i++) {
        const glimdd_dig_t *a = glimdd_mat_row(A, i);
        glimdd_dig_t *o = glimdd_mat_row(out, i);
        memset(o, 0, (size_t)(map->n + 1) * sizeof(glimdd_dig_t));
        for (uint32_t j = 0; j < M; j++) {
            if (a[j] == 0) continue;
            glimdd_set_t s;
            glimdd_col_set(level, j, &s);
            const uint64_t okey = glimdd_set_okey(&s);
            uint32_t c = 0;
            while (c < map->n && map->okey[c] != okey) c++;
            o[c] = a[j];
        }
        o[map->n] = a[M];
    }
    out->nrows = A->nrows;
    glimdd_mat_find_pivots(out);
}

/*
 * One store, (A, t fibres) at a level, A a Howell form on the full layout (design 3.4, 5.3 M5): what the
 * Debug counters see of intern and load; the handle, raw and primal, its readers; interning again makes
 * no cell; the same handle from an explicit map of A's support, from a wider one given unsorted, from the
 * explicit map of every column (D67 (b)), from intern_dual, and from other generators of the module.
 * Intern of nothing is GLIMDD_STAB_TRIVIAL, with no lookup of any kind and no cell (D67 (d)).
 */
static int
m5_store(const session_t *S, uint64_t *rng, uint32_t level, const glimdd_mat_t *A, uint32_t t,
         const glimdd_xel_t *fib)
{
    const glimdd_zn_t *Z = &glimdd_session.Z;
    const uint32_t q = S->q, M = glimdd_level_M(level), M1 = M + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    const bool trivial = A->nrows == 0 && t == 0;
    const bool dual = !trivial && !S->x && S->dual && 2 * own_length(q, A) > (uint64_t)M1 * own_omega(q);
    glimdd_mat_t E = glimdd_mat_alloc(M1, M1);
    if (dual) (void)glimdd_hdual(Z, A, M1, &E);
    const glimdd_mat_t *stored = dual ? &E : A;
    const uint32_t nstored = stored->nrows;

    /* In, on the full layout: a lookup per list cell and one for the root, one per body cell (3.4), no read. */
    const counts_t c0 = counts_now();
    COUNT_OPEN();
    const uint64_t h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, A, t, fib);
    COUNT_IS("intern", trivial ? 0 : nstored + t + 1, 0, own_cells(stored, t, fib), 0, 0);
    test_assert((h == GLIMDD_STAB_TRIVIAL) == trivial);
    if (trivial) test_assert(counts_same(c0, counts_now()));
    else test_assert(h >= 2 && h < llmsset_get_size(glimdd_session.stab));
    if (!trivial) {
        uint32_t tl = UINT32_MAX;
        COUNT_OPEN();
        test_assert(glimdd_stab_is_dual(h) == dual && glimdd_stab_level(h) == level);
        test_assert(glimdd_stab_nrows(h) == nstored && glimdd_stab_nfib(h) == t);
        COUNT_IS("the root's readers", 0, 4, 0, 0, 0);
        COUNT_OPEN();
        const uint64_t length = glimdd_stab_length(h, &tl);
        COUNT_IS("length", 0, 1 + nstored, 0, own_cells(stored, 0, NULL), 0);
        test_assert(length == own_length(q, A) && tl == t);
    }

    /* Out, raw and primal: a read of the root and of each list cell, and of each body cell (D33). */
    glimdd_mat_t B = glimdd_mat_alloc(M1, M1);
    uint32_t tb = UINT32_MAX;
    glimdd_xel_t *fb = NULL;
    COUNT_OPEN();
    glimdd_stab_load(h, level, GLIMDD_CMAP_FULL, &B, &tb, &fb);
    COUNT_IS("load", 0, trivial ? 0 : 1 + nstored + t, 0, own_cells(stored, t, fib), 0);
    if (!same_form(&B, stored)) {
        show_matrix("loaded", &B);
        show_matrix("stored", stored);
        test_assert(false);
    }
    test_assert(tb == t && (t == 0) == (fb == NULL));
    for (uint32_t i = 0; i < t; i++) test_assert(xel_eq(&fb[i], &fib[i]));
    COUNT_OPEN();
    glimdd_stab_load_primal(h, level, GLIMDD_CMAP_FULL, &B);
    COUNT_IS("load_primal", 0, trivial ? 0 : 1 + nstored, 0, own_cells(stored, 0, NULL), 0);
    test_assert(same_form(&B, A));

    /* Again: the same handle, and no cell in any table. */
    const counts_t c1 = counts_now();
    test_assert(glimdd_stab_intern(level, GLIMDD_CMAP_FULL, A, t, fib) == h);
    test_assert(counts_same(c1, counts_now()));
    if (rec_add(h, level, stored, t, fib, dual)) return 1;

    /* D67 (b): the explicit map of every column is the full layout. */
    test_assert(GLIMDD_CMAP_FULL == NULL && glimdd_cmap_ncols(GLIMDD_CMAP_FULL, level) == M1);
    uint64_t *all = (uint64_t *)glimdd_scratch_alloc((size_t)M * sizeof(uint64_t) + 8);
    for (uint32_t j = 0; j < M; j++) {
        glimdd_set_t s;
        glimdd_col_set(level, j, &s);
        all[j] = glimdd_set_okey(&s);
    }
    const glimdd_cmap_t full = { M, all };
    test_assert(glimdd_cmap_ncols(&full, level) == M1);
    for (uint32_t j = 0; j < M; j++) {
        const uint64_t skey = glimdd_cmap_skey(GLIMDD_CMAP_FULL, level, j);
        test_assert(skey == glimdd_cmap_skey(&full, level, j));
        test_assert(glimdd_cmap_col(GLIMDD_CMAP_FULL, level, skey) == j && glimdd_cmap_col(&full, level, skey) == j);
    }
    test_assert(glimdd_stab_intern(level, &full, A, t, fib) == h);
    glimdd_stab_load_primal(h, level, &full, &B);
    test_assert(same_form(&B, A));
    test_assert(counts_same(c1, counts_now()));

    /* An explicit map of A's support, and a wider one, given unsorted and with repeats. */
    uint64_t *sup = (uint64_t *)glimdd_scratch_alloc((size_t)M * 2 * sizeof(uint64_t) + 8);
    uint32_t ns = 0;
    for (uint32_t j = 0; j < M; j++) {
        bool used = false;
        for (uint32_t i = 0; i < A->nrows; i++) used = used || glimdd_mat_row(A, i)[j] != 0;
        if (used) sup[ns++] = all[j];
    }
    const glimdd_cmap_t smap = { ns, sup };
    glimdd_mat_t As = glimdd_mat_alloc(ns + 1 + A->nrows, ns + 1), Bs = glimdd_mat_alloc(ns + 1, ns + 1);
    map_rows(level, &smap, A, &As);
    test_assert(glimdd_stab_intern(level, &smap, &As, t, fib) == h);
    glimdd_stab_load_primal(h, level, &smap, &Bs);
    test_assert(same_form(&Bs, &As));
    if (!dual) {
        COUNT_OPEN();
        glimdd_stab_load(h, level, &smap, &Bs, &tb, &fb);
        COUNT_IS("load on a map", 0, trivial ? 0 : 1 + nstored + t, 0, own_cells(stored, t, fib), 0);
        test_assert(same_form(&Bs, &As) && tb == t);
        for (uint32_t i = 0; i < t; i++) test_assert(xel_eq(&fb[i], &fib[i]));
    }
    uint64_t *wide = (uint64_t *)glimdd_scratch_alloc((size_t)M * 3 * sizeof(uint64_t) + 8);
    uint32_t nw = 0;
    for (uint32_t j = 0; j < ns; j++) wide[nw++] = sup[ns - 1 - j];
    for (uint32_t j = 0; j < M; j++)
        if (rnd_below(rng, 3) == 0) wide[nw++] = all[j];
    if (ns > 0) wide[nw++] = sup[0];
    nw = glimdd_cmap_sort(nw, wide);
    for (uint32_t j = 1; j < nw; j++) test_assert(wide[j - 1] < wide[j]);
    const glimdd_cmap_t wmap = { nw, wide };
    glimdd_mat_t Aw = glimdd_mat_alloc(nw + 1 + A->nrows, nw + 1), Bw = glimdd_mat_alloc(nw + 1, nw + 1);
    map_rows(level, &wmap, A, &Aw);
    test_assert(glimdd_stab_intern(level, &wmap, &Aw, t, fib) == h);
    glimdd_stab_load_primal(h, level, &wmap, &Bw);
    test_assert(same_form(&Bw, &Aw));
    test_assert(counts_same(c1, counts_now()));
    m5_seen.maps++;

    /* From L's dual: the rule is a function of L, from whichever side. */
    if (t == 0) {
        glimdd_mat_t Ed = glimdd_mat_alloc(M1, M1);
        (void)glimdd_hdual(Z, A, M1, &Ed);
        test_assert(glimdd_stab_intern_dual(level, &Ed) == h);
        test_assert(counts_same(c1, counts_now()));
    }

    /* Other generators of the module: one form, one handle. */
    if (q > 1 && A->nrows < 60) {
        glimdd_mat_t G = glimdd_mat_alloc(A->nrows + 3 + M1, M1);
        other_gens(rng, A, &G);
        (void)glimdd_howell(Z, &G);
        test_assert(same_form(&G, A));
        test_assert(glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &G, t, fib) == h);
        test_assert(counts_same(c1, counts_now()));
        m5_seen.gens++;
    }

    m5_seen.stores++;
    if (dual) m5_seen.duals++;
    if (S->dual && !dual && !trivial) m5_seen.primal_flag_on++;
    m5_seen.fibres += t;
    FRAME_CLOSE(f);
    return 0;
}

/*
 * The stores of a level: the empty one, fibres alone, random forms with and without fibres, and with
 * dual storage on the two forms on either side of the rule's tie and the tie itself.
 */
static int
m5_level(const session_t *S, uint64_t *rng, uint32_t level)
{
    const uint32_t q = S->q, M1 = glimdd_level_M(level) + 1, rounds = S->n <= 8 ? 7 : 4;
    for (uint32_t round = 0; round < rounds; round++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        const uint32_t most = M1 < 6 ? M1 : 6;
        const uint32_t rows = round < 2 ? 0 : 1 + (uint32_t)rnd_below(rng, most);
        glimdd_mat_t A = glimdd_mat_alloc(rows + M1, M1);
        rand_form(rng, rows, M1 < 8 ? 2 : M1 / 3, &A);
        glimdd_xel_t fib[8];
        uint32_t t = 0;
        if (S->x && level < S->n && round != 0 && round % 3 != 2) t = rand_fibres(rng, S, level, &A, 1 + (uint32_t)rnd_below(rng, 3), fib);
        if (m5_store(S, rng, level, &A, t, fib)) {
            fprintf(stderr, "M5 store at level %u, round %u, %u rows, %u fibres\n", level, round, A.nrows, t);
            return 1;
        }
        FRAME_CLOSE(f);
    }

    /* The tie, 2 len(L) = (M + 1) Omega(q), is primal; one row more is dual (with dual storage on, no X). */
    const uint32_t om = own_omega(q);
    if (q > 1 && (M1 % 2 == 0 || om == 2)) {
        uint32_t d = 1, rows = M1 / 2;
        if (M1 % 2 != 0) {
            for (d = 2; q % d != 0; d++) {}
            rows = M1;
        }
        for (uint32_t more = 0; more < 2; more++) {
            const glimdd_frame_t f = glimdd_scratch_open();
            const uint32_t nr = rows + (more && rows < M1 ? 1 : 0);
            glimdd_mat_t A = glimdd_mat_alloc(nr + M1, M1);
            for (uint32_t i = 0; i < nr; i++) glimdd_mat_row(&A, i)[i] = (glimdd_dig_t)(i < rows ? d : 1);
            A.nrows = nr;
            glimdd_mat_find_pivots(&A);
            test_assert(2 * own_length(q, &A) == (uint64_t)M1 * om || more);
            if (S->dual && !S->x && !more) m5_seen.ties++;
            if (m5_store(S, rng, level, &A, 0, NULL)) {
                fprintf(stderr, "M5 tie at level %u, %u rows\n", level, nr);
                return 1;
            }
            FRAME_CLOSE(f);
        }
    }
    return 0;
}

/*
 * D67 (a): relevel. The lists of a primal store at a level above: one lookup, one read, no list cell
 * looked up, one root cell more and nothing else in any table, the handle that interning the same
 * data at that level gives, and back again the first handle; back up, with dual storage on and without
 * X, relevel also reads the rows once, to apply the rule of design 3.3 at the higher level (D95), which
 * says primal there, as it did for the store. Handle 1 gives itself, with nothing. Each record that can
 * be relevelled is taken on a coin, at most 12; if the coins passed them all over, the first one is taken
 * after all (D101), so that every session but those with no such record relevels.
 */
static int
m5_relevel(const session_t *S, uint64_t *rng)
{
    const uint32_t n0 = nrecs;
    uint32_t done = 0;
    for (uint32_t pass = 0; pass < 2 && done == 0; pass++) {
        for (uint32_t r = 0; r < n0 && done < (pass == 0 ? 12u : 1u); r++) {
            const rec_t R = recs[r];
            if (R.dual || R.level == 0 || (R.nl == 0 && R.t == 0) || (pass == 0 && rnd_below(rng, 2) != 0)) continue;
            const uint32_t to = (uint32_t)rnd_below(rng, R.level), M1 = glimdd_level_M(R.level) + 1,
                           N1 = glimdd_level_M(to) + 1;
            const glimdd_frame_t f = glimdd_scratch_open();
            glimdd_mat_t A = glimdd_mat_alloc(M1, M1), A2 = glimdd_mat_alloc(N1, N1), B = glimdd_mat_alloc(N1, N1);
            uint32_t t;
            glimdd_xel_t *fib;
            glimdd_stab_load(R.h, R.level, GLIMDD_CMAP_FULL, &A, &t, &fib);
            relay_rows(&A, R.level, to, &A2);
            glimdd_xel_t *fib2 = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)(t + 1) * sizeof(glimdd_xel_t));
            for (uint32_t i = 0; i < t; i++) fib2[i] = relay_elem(&fib[i], to);

            const counts_t c0 = counts_now();
            COUNT_OPEN();
            const uint64_t h2 = glimdd_stab_relevel(R.h, to);
            COUNT_IS("relevel", 1, 1, 0, 0, 0);
            const bool fresh = rec_find(h2) < 0;
            const counts_t c1 = counts_now();
            test_assert(c1.stab == c0.stab + (fresh ? 1 : 0) && c1.body == c0.body && c1.lim == c0.lim);
            test_assert(h2 >= 2 && h2 != R.h && glimdd_stab_level(h2) == to);
            test_assert(glimdd_stab_nrows(h2) == R.nl && glimdd_stab_nfib(h2) == R.t && !glimdd_stab_is_dual(h2));
            test_assert(glimdd_stab_intern(to, GLIMDD_CMAP_FULL, &A2, t, fib2) == h2);
            test_assert(counts_same(c1, counts_now()));
            uint32_t t2;
            glimdd_xel_t *fb;
            COUNT_OPEN();
            glimdd_stab_load(h2, to, GLIMDD_CMAP_FULL, &B, &t2, &fb);
            COUNT_IS("load after relevel", 0, 1 + R.nl + R.t, 0, own_cells(&A2, t, fib2), 0);
            test_assert(same_form(&B, &A2) && t2 == t);
            for (uint32_t i = 0; i < t; i++) test_assert(xel_eq(&fb[i], &fib2[i]));
            COUNT_OPEN();
            test_assert(glimdd_stab_relevel(h2, R.level) == R.h);
            COUNT_IS("relevel back", 1, 1 + (S->dual && !S->x ? R.nl : 0), 0, S->dual && !S->x ? own_cells(&A2, 0, NULL) : 0, 0);
            test_assert(glimdd_stab_relevel(R.h, R.level) == R.h);
            test_assert(counts_same(c1, counts_now()));
            if (rec_relevel(R.h, h2, to)) return 1;
            FRAME_CLOSE(f);
            done++;
            m5_seen.relevels++;
        }
    }
    test_assert(done > 0 || S->n == 0 || S->q == 1);

    const counts_t c0 = counts_now();
    COUNT_OPEN();
    for (uint32_t l = 0; l <= S->n; l++) test_assert(glimdd_stab_relevel(GLIMDD_STAB_TRIVIAL, l) == GLIMDD_STAB_TRIVIAL);
    COUNT_IS("relevel of handle 1", 0, 0, 0, 0, 0);
    test_assert(counts_same(c0, counts_now()));
    return 0;
}

/*
 * The readers on handle 1, in a window of the Debug counters: no cell read, no lookup, empty forms.
 * e is in the store sent, so a reader that read a sentinel would take e in or move it.
 */
static int
m5_trivial_reads(uint32_t level, const glimdd_xel_t *e, const char *what)
{
    const uint32_t M1 = glimdd_level_M(level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(M1, M1);
    glimdd_xel_t one = xel_alloc(level), g = xel_alloc(level);
    xel_copy(&g, e);
    uint32_t t = UINT32_MAX, tl = UINT32_MAX;
    glimdd_xel_t *fib = (glimdd_xel_t *)&L;
    L.nrows = 7;
    COUNT_OPEN();
    glimdd_stab_load(GLIMDD_STAB_TRIVIAL, level, GLIMDD_CMAP_FULL, &L, &t, &fib);
    test_assert(L.nrows == 0 && t == 0 && fib == NULL);
    L.nrows = 7;
    glimdd_stab_load_primal(GLIMDD_STAB_TRIVIAL, level, GLIMDD_CMAP_FULL, &L);
    test_assert(L.nrows == 0);
    test_assert(glimdd_stab_nrows(GLIMDD_STAB_TRIVIAL) == 0 && glimdd_stab_nfib(GLIMDD_STAB_TRIVIAL) == 0);
    test_assert(glimdd_stab_level(GLIMDD_STAB_TRIVIAL) == GLIMDD_STAB_NOLEVEL && !glimdd_stab_is_dual(GLIMDD_STAB_TRIVIAL));
    test_assert(glimdd_stab_length(GLIMDD_STAB_TRIVIAL, &tl) == 0 && tl == 0);
    test_assert(glimdd_stab_relevel(GLIMDD_STAB_TRIVIAL, level) == GLIMDD_STAB_TRIVIAL);
    test_assert(glimdd_stab_contains(GLIMDD_STAB_TRIVIAL, &one) && !glimdd_stab_contains(GLIMDD_STAB_TRIVIAL, e));
    glimdd_coset_min(level, GLIMDD_STAB_TRIVIAL, &g);
    test_assert(xel_eq(&g, e));
    glimdd_stab_mark(GLIMDD_STAB_TRIVIAL);
    COUNT_IS(what, 0, 0, 0, 0, 0);
    (void)what;
    FRAME_CLOSE(f);
    return 0;
}

/*
 * D67 (c): handle 1, the trivial group, has no cell, and the readers give it nothing without reading
 * one, in every build. The Debug counters see no read; with NDEBUG a sentinel does: bucket 1, which
 * llmsset reserves and never fills, takes a real root cell's words for the time of the check (and
 * once more with its dual bit set), so that a reader that read bucket 1 would load that store.
 */
static int
m5_trivial(const session_t *S)
{
    int pick = -1;
    for (uint32_t r = 0; r < nrecs; r++) {
        const rec_t *R = &recs[r];
        if (R->dual || R->nl == 0 || R->level == S->n) continue;
        if (pick < 0 || (R->t > 0 && recs[pick].t == 0)) pick = (int)r;
    }
    if (pick < 0) return 0;
    const rec_t R = recs[pick];
    const uint32_t M1 = glimdd_level_M(R.level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t L = glimdd_mat_alloc(M1, M1);
    glimdd_stab_load_primal(R.h, R.level, GLIMDD_CMAP_FULL, &L);
    glimdd_xel_t e = xel_alloc(R.level);
    xel_row_elem(&glimdd_session.Z, glimdd_mat_row(&L, 0), &e);
    test_assert(glimdd_stab_contains(R.h, &e));

    if (m5_trivial_reads(R.level, &e, "handle 1")) return 1;
    uint64_t w0, w1;
    glimdd_stab_cell(R.h, &w0, &w1);
    uint64_t *const b1 = (uint64_t *)llmsset_index_to_ptr(glimdd_session.stab, 1);
    const uint64_t s0 = b1[0], s1 = b1[1];
    for (int round = 0; round < 2; round++) {
        b1[0] = w0;
        b1[1] = round == 0 ? w1 : w1 | UINT64_C(1) << 63;
        const int bad = m5_trivial_reads(R.level, &e, round == 0 ? "handle 1, a root in bucket 1" : "handle 1, a dual root in bucket 1");
        b1[0] = s0;
        b1[1] = s1;
        if (bad) return 1;
        m5_seen.sentinels++;
    }
    (void)S;
    FRAME_CLOSE(f);
    return 0;
}

/*
 * The raw cells of every handle the session recorded (design 3.2, D67): from the handles, never from a
 * scan. A root cell: word1 >= 2^46, by the root bit, the six bits under its fields 0, and its fields
 * as the record says; a primal root at level 0 with t = 0 has word1 = 2^46 exactly, which without the
 * bit would be 0, a list's last cell. A list cell: word1 < 2^40, the row words in the order of the
 * record, the list as long as the root says and ending at 0. Those cells are all the stab table holds.
 */
static int
m5_cells(void)
{
    const size_t size = llmsset_get_size(glimdd_session.stab);
    uint8_t *seen = (uint8_t *)calloc(size, 1);
    test_assert(seen != NULL);
    size_t distinct = 0;
    for (uint32_t r = 0; r < nrecs; r++) {
        const rec_t *R = &recs[r];
        uint64_t w0, w1;
        glimdd_stab_cell(R->h, &w0, &w1);
        test_assert(w1 >= UINT64_C(1) << 46);
        test_assert(((w1 >> 46) & 1) == 1 && ((w1 >> 40) & 0x3f) == 0);
        test_assert((w1 >> 63) == (uint64_t)R->dual && ((w1 >> 55) & 0xff) == R->level && ((w1 >> 47) & 0xff) == R->t);
        test_assert(w0 >> 40 == R->nl);
        if (R->level == 0 && R->t == 0 && !R->dual) {
            test_assert(w1 == UINT64_C(1) << 46);
            m5_seen.level0_roots++;
        }
        if (!seen[R->h]) distinct++;
        seen[R->h] = 1;
        const uint64_t head[2] = { w0 & GLIMDD_INDEX_MASK, w1 & GLIMDD_INDEX_MASK };
        const uint32_t len[2] = { R->nl, R->t };
        uint32_t k = 0;
        for (int l = 0; l < 2; l++) {
            uint64_t i = head[l];
            for (uint32_t c = 0; c < len[l]; c++, k++) {
                test_assert(i >= 2 && i < size);
                uint64_t a, b;
                glimdd_stab_cell(i, &a, &b);
                test_assert(b < UINT64_C(1) << 40);
                test_assert(a == rec_words[R->word + k]);
                if (!seen[i]) distinct++;
                seen[i] = 1;
                i = b;
            }
            test_assert(i == 0);
        }
    }
    free(seen);
    test_assert(counts_now().stab == distinct);
    return 0;
}

/* The cells of a record's store into ws, and of its row words' bodies into wb, before a clear; sizes in *ns, *nb. */
static void
rec_cells(const rec_t *R, uint8_t *ws, size_t *ns, uint8_t *wb, size_t *nb)
{
    uint64_t w0, w1;
    glimdd_stab_cell(R->h, &w0, &w1);
    if (!ws[R->h]) (*ns)++;
    ws[R->h] = 1;
    const uint64_t head[2] = { w0 & GLIMDD_INDEX_MASK, w1 & GLIMDD_INDEX_MASK };
    for (int l = 0; l < 2; l++) {
        for (uint64_t i = head[l]; i != 0;) {
            uint64_t a, b;
            glimdd_stab_cell(i, &a, &b);
            if (!ws[i]) (*ns)++;
            ws[i] = 1;
            for (uint64_t c = a & GLIMDD_INDEX_MASK; c != 0 && !wb[c];) {
                uint64_t c0, c1;
                wb[c] = 1;
                (*nb)++;
                glimdd_body_cell(c, &c0, &c1);
                c = c1 & GLIMDD_INDEX_MASK;
            }
            i = b;
        }
    }
}

/*
 * The collector's walk (design 4.3) by hand, as step S8 wires it into the collector. After gc_clear,
 * glimdd_stab_mark of every other recorded handle marks the cells reached from them and the bodies of
 * their row words, all of them and nothing else, with no LIM bucket; again, nothing more; handles 0
 * and 1 mark nothing. A root marked already stops the walk at once. A list cell marked already, as
 * another worker leaves it in the middle of its walk, stops its list after the walk has marked its
 * row's body: content before cell, which only this case can see, as in a collection the worker that
 * marked the cell marks its content either way. The tables are left without a rehash, so the session
 * ends after this.
 */
/* The cells of the body chain from i into mark[], before a clear. */
static void
body_reach(uint64_t i, uint8_t *mark)
{
    while (i != 0 && !mark[i]) {
        uint64_t w0, w1;
        mark[i] = 1;
        glimdd_body_cell(i, &w0, &w1);
        i = w1 & GLIMDD_INDEX_MASK;
    }
}

static int
m5_walk(void)
{
    const llmsset_t stab = glimdd_session.stab, body = glimdd_session.body;
    const size_t ssize = llmsset_get_size(stab), bsize = llmsset_get_size(body);
    uint8_t *ws = (uint8_t *)calloc(ssize, 1), *wb = (uint8_t *)calloc(bsize, 1), *xb = (uint8_t *)calloc(bsize, 1);
    test_assert(ws != NULL && wb != NULL && xb != NULL);
    size_t ns = 0, nb = 0;
    for (uint32_t r = 0; r < nrecs; r += 2) rec_cells(&recs[r], ws, &ns, wb, &nb);

    /* The stop: a first list of three cells or more, whose second row's body is reached from neither the first's nor the fibres'. */
    int stop = -1;
    uint64_t c1 = 0, c2 = 0, c3 = 0, chain[64];
    uint32_t nchain = 0;
    for (uint32_t r = 0; r < nrecs && stop < 0; r++) {
        const rec_t *R = &recs[r];
        if (R->nl < 3) continue;
        uint64_t w0, w1, a1, b1, a2, b2;
        glimdd_stab_cell(R->h, &w0, &w1);
        c1 = w0 & GLIMDD_INDEX_MASK;
        glimdd_stab_cell(c1, &a1, &b1);
        c2 = b1;
        glimdd_stab_cell(c2, &a2, &b2);
        c3 = b2;
        const uint64_t head2 = a2 & GLIMDD_INDEX_MASK;
        if (head2 == 0) continue;
        memset(xb, 0, bsize);
        body_reach(a1 & GLIMDD_INDEX_MASK, xb);
        for (uint64_t i = w1 & GLIMDD_INDEX_MASK; i != 0;) {
            uint64_t a, b;
            glimdd_stab_cell(i, &a, &b);
            body_reach(a & GLIMDD_INDEX_MASK, xb);
            i = b;
        }
        if (xb[head2]) continue;
        nchain = 0;
        for (uint64_t i = head2; i != 0 && nchain < 64;) {
            uint64_t d0, d1;
            chain[nchain++] = i;
            glimdd_body_cell(i, &d0, &d1);
            i = d1 & GLIMDD_INDEX_MASK;
        }
        stop = (int)r;
    }

    const limdd_group_t *g = limdd_group;
    g->gc_clear();
    test_assert(counts_now().stab == 0 && counts_now().body == 0 && counts_now().lim == 0);
    for (uint32_t r = 0; r < nrecs; r += 2) glimdd_stab_mark(recs[r].h);
    glimdd_stab_mark(0);
    glimdd_stab_mark(GLIMDD_STAB_TRIVIAL);
    counts_t c = counts_now();
    test_assert(c.stab == ns && c.body == nb && c.lim == 0);
    for (size_t i = 2; i < ssize; i++) test_assert(llmsset_is_marked(stab, i) == ws[i]);
    for (size_t i = 2; i < bsize; i++) test_assert(llmsset_is_marked(body, i) == wb[i]);
    for (uint32_t r = 0; r < nrecs; r += 2) glimdd_stab_mark(recs[r].h);
    test_assert(counts_same(c, counts_now()));

    /* A root marked already. */
    if (nrecs > 0) {
        g->gc_clear();
        test_assert(llmsset_mark(stab, recs[0].h) == 1);
        glimdd_stab_mark(recs[0].h);
        c = counts_now();
        test_assert(c.stab == 1 && c.body == 0 && c.lim == 0);
    }

    /* A list cell marked already: its row's body, then the stop. */
    if (stop >= 0) {
        const rec_t *R = &recs[stop];
        g->gc_clear();
        test_assert(llmsset_mark(stab, c2) == 1);
        glimdd_stab_mark(R->h);
        test_assert(llmsset_is_marked(stab, R->h) && llmsset_is_marked(stab, c1) && llmsset_is_marked(stab, c2));
        test_assert(!llmsset_is_marked(stab, c3));
        for (uint32_t i = 0; i < nchain; i++) test_assert(llmsset_is_marked(body, chain[i]));
        test_assert(counts_now().stab == 3 + R->t);
        m5_seen.stops++;
    }
    free(ws);
    free(wb);
    free(xb);
    return 0;
}

/* --- M5: coset_min and membership against stabilisers the oracle enumerates ---------- */

/* A state on m qubits, of six families, as limdd_gen_oracle.h holds states: qubit 0 the most significant bit. */
static void
coset_state(uint64_t *rng, uint32_t m, uint32_t q, uint32_t kind, lgo_cx *v)
{
    const uint32_t N = UINT32_C(1) << m;
    const long Qs[4] = { 2 * (long)q, 4, 8, q < 2 ? 2 : (long)q };
    const long Q = Qs[rnd_below(rng, 4)];
    for (uint32_t y = 0; y < N; y++) v[y] = lgo_c(0.0, 0.0);
    switch (kind) {
    case 0: /* a basis state */
        v[rnd_below(rng, N)] = lgo_c(1.0, 0.0);
        break;
    case 1: /* |+>^m */
        for (uint32_t y = 0; y < N; y++) v[y] = lgo_c(1.0, 0.0);
        break;
    case 2: /* |0...0> + w_Q^r |1...1> */
        v[0] = lgo_c(1.0, 0.0);
        v[N - 1] = lgo_omega(Q, (long)rnd_below(rng, (uint64_t)Q));
        break;
    case 3: /* a product of |0>, |1> and |0> + w_Q^r |1>, qubit 0 first */
        v[0] = lgo_c(1.0, 0.0);
        for (uint32_t i = 0; i < m; i++) {
            const uint32_t which = (uint32_t)rnd_below(rng, 3);
            const lgo_cx s0 = lgo_c(which == 1 ? 0.0 : 1.0, 0.0);
            const lgo_cx s1 = which == 0 ? lgo_c(0.0, 0.0) : which == 1 ? lgo_c(1.0, 0.0) : lgo_omega(Q, (long)rnd_below(rng, (uint64_t)Q));
            for (uint32_t y = UINT32_C(1) << i; y-- > 0;) {
                const lgo_cx a = v[y];
                v[2 * y + 1] = lgo_cmul(a, s1);
                v[2 * y] = lgo_cmul(a, s0);
            }
        }
        break;
    case 4: /* phases that are roots of unity */
        for (uint32_t y = 0; y < N; y++) v[y] = lgo_omega(Q, (long)rnd_below(rng, (uint64_t)Q));
        break;
    default: { /* small integers, not all 0 */
        const lgo_cx small[6] = { lgo_c(0, 0), lgo_c(1, 0), lgo_c(-1, 0), lgo_c(0, 1), lgo_c(0, -1), lgo_c(2, 0) };
        bool zero = true;
        while (zero) {
            for (uint32_t y = 0; y < N; y++) {
                v[y] = small[rnd_below(rng, 6)];
                zero = zero && v[y].re == 0 && v[y].im == 0;
            }
        }
        break;
    }
    }
}

/* An oracle LIM on the m qubits of level n - m as the library's element, its scalar w_2q^p, in the innermost open frame. */
static int
coset_lib(const lgo_group_t *G, const lgo_lim_t *g, uint32_t level, uint32_t q, glimdd_xel_t *e)
{
    *e = xel_alloc(level);
    e->x = fx_to_xmask(g->x, (uint32_t)G->m, level);
    for (int j = 0; j < G->M; j++) e->d[j] = g->d[j];
    const int p = lgo_root_index(g->mu, 2 * (int)q);
    test_assert(p >= 0);
    e->p = (uint32_t)p;
    return 0;
}

/* x reduced by the RREF basis R[0..t), pivots its leading qubits; a nonzero rest joins it, which stays reduced and by ascending pivots. */
static uint32_t
rref_add(glimdd_xmask_t *R, uint32_t t, glimdd_xmask_t x)
{
    for (uint32_t i = 0; i < t; i++)
        if (glimdd_xmask_has(&x, glimdd_xmask_lead(&R[i]))) x = glimdd_xmask_xor(&x, &R[i]);
    if (glimdd_xmask_is_zero(&x)) return t;
    const uint32_t p = glimdd_xmask_lead(&x);
    for (uint32_t i = 0; i < t; i++)
        if (glimdd_xmask_has(&R[i], p)) R[i] = glimdd_xmask_xor(&R[i], &x);
    uint32_t j = t;
    for (; j > 0 && glimdd_xmask_lead(&R[j - 1]) > p; j--) R[j] = R[j - 1];
    R[j] = x;
    return t + 1;
}

/*
 * The stabiliser S of a state, enumerated by lgo_stab and normalised by enumeration here: L(S) the
 * Howell form of the rows [d ..., p / 2] of its diagonal elements, R(S) the RREF basis of its X-parts,
 * and over each basis vector the least element of S in the oracle's order (Def. 1.7). Interned at level
 * n - m, the store gives this back, with |S| = |L(S)| 2^t; every element of S is in it, and a random
 * element is iff the oracle says so; and coset_min of a random g is the least of the products g s, s in
 * S, that the oracle makes and orders (design 5.3 M5).
 */
static int
coset_store(const session_t *S, uint64_t *rng, const lgo_group_t *G, const lgo_set_t *SS)
{
    const glimdd_zn_t *Z = &glimdd_session.Z;
    const uint32_t q = S->q, m = (uint32_t)G->m, level = S->n - m, M = (uint32_t)G->M, M1 = M + 1;
    test_assert(glimdd_level_M(level) == M && SS->n > 0);
    const glimdd_frame_t f = glimdd_scratch_open();

    glimdd_mat_t H = glimdd_mat_alloc(2 * M1 + 2, M1);
    glimdd_dig_t *row = dig_alloc(M1);
    glimdd_xmask_t R[LGO_MAX_QUBITS + 1];
    uint64_t ndiag = 0;
    uint32_t t = 0;
    for (size_t i = 0; i < SS->n; i++) {
        const lgo_lim_t *s = &SS->el[i];
        const int p = lgo_root_index(s->mu, 2 * (int)q);
        test_assert(p >= 0);
        if (s->x != 0) {
            t = rref_add(R, t, fx_to_xmask(s->x, m, level));
            continue;
        }
        test_assert(p % 2 == 0);
        ndiag++;
        for (uint32_t j = 0; j < M; j++) row[j] = s->d[j];
        row[M] = (glimdd_dig_t)(p / 2);
        own_reduce(q, &H, 0, row);
        if (own_is_zero(row, M1)) continue;
        memcpy(glimdd_mat_row(&H, H.nrows), row, (size_t)M1 * sizeof(glimdd_dig_t));
        H.nrows++;
        (void)glimdd_howell(Z, &H);
    }
    test_assert(own_size(q, &H) == ndiag && SS->n == (size_t)(ndiag << t));

    glimdd_xel_t *th = (glimdd_xel_t *)glimdd_scratch_alloc((size_t)(t + 1) * sizeof(glimdd_xel_t));
    for (uint32_t i = 0; i < t; i++) {
        size_t best = SIZE_MAX, first = SIZE_MAX;
        for (size_t j = 0; j < SS->n; j++) {
            const lgo_lim_t *s = &SS->el[j];
            const glimdd_xmask_t x = fx_to_xmask(s->x, m, level);
            if (s->x == 0 || glimdd_xmask_cmp(&x, &R[i]) != 0) continue;
            if (first == SIZE_MAX) first = j;
            if (best == SIZE_MAX || lgo_cmp(G, s, &SS->el[best]) < 0) best = j;
        }
        test_assert(best != SIZE_MAX);
        if (coset_lib(G, &SS->el[best], level, q, &th[i])) return 1;
        /* The least is the reduction modulo L(S): the test's own, and the library's from another element of the fibre. */
        for (uint32_t j = 0; j < M; j++) row[j] = th[i].d[j];
        row[M] = (glimdd_dig_t)(th[i].p / 2);
        own_reduce(q, &H, 0, row);
        test_assert(memcmp(row, th[i].d, (size_t)M * sizeof(glimdd_dig_t)) == 0 && row[M] == th[i].p / 2);
        glimdd_xel_t e;
        if (coset_lib(G, &SS->el[first], level, q, &e)) return 1;
        glimdd_fibre_min(Z, &H, &e);
        test_assert(xel_eq(&e, &th[i]));
    }

    const uint64_t h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &H, t, th);
    const bool dual = h != GLIMDD_STAB_TRIVIAL && glimdd_stab_is_dual(h);
    test_assert(dual == (!S->x && S->dual && 2 * own_length(q, &H) > (uint64_t)M1 * own_omega(q)));
    /* What the store holds: E for a dual, which has no fibres (no X). coset_min and contains read it once. */
    glimdd_mat_t E = glimdd_mat_alloc(M1, M1);
    if (dual) (void)glimdd_hdual(Z, &H, M1, &E);
    const glimdd_mat_t *st = dual ? &E : &H;
    test_assert(!dual || t == 0);
    if (rec_add(h, level, st, t, th, dual)) return 1;
    uint32_t tl = UINT32_MAX;
    test_assert(glimdd_stab_length(h, &tl) == own_omega(ndiag) && tl == t);
    glimdd_mat_t B = glimdd_mat_alloc(M1, M1);
    glimdd_stab_load_primal(h, level, GLIMDD_CMAP_FULL, &B);
    test_assert(same_form(&B, &H));
    if (!dual) {
        uint32_t tb = UINT32_MAX;
        glimdd_xel_t *fb;
        glimdd_stab_load(h, level, GLIMDD_CMAP_FULL, &B, &tb, &fb);
        test_assert(tb == t);
        for (uint32_t i = 0; i < t; i++) test_assert(xel_eq(&fb[i], &th[i]));
    }

    const size_t step = SS->n > 256 ? SS->n / 256 : 1;
    for (size_t i = 0; i < SS->n; i += step) {
        glimdd_xel_t e;
        if (coset_lib(G, &SS->el[i], level, q, &e)) return 1;
        COUNT_OPEN();
        const bool in = glimdd_stab_contains(h, &e);
        COUNT_IS("contains", 0, h == GLIMDD_STAB_TRIVIAL ? 0 : 1 + st->nrows + t, 0, own_cells(st, t, th), 0);
        test_assert(in);
        m5_seen.members++;
    }
    const uint32_t P2 = 2 * q, rounds = SS->n > 8192 ? 2 : 8;
    for (uint32_t r = 0; r < rounds; r++) {
        uint8_t d[LGO_MAX_SETS];
        for (uint32_t j = 0; j < M; j++) d[j] = (uint8_t)rnd_below(rng, q);
        const uint32_t x = S->x ? (uint32_t)rnd_below(rng, G->N) : 0, p = (uint32_t)rnd_below(rng, P2);
        lgo_lim_t g = lgo_lim_make(G, x, d, lgo_omega((long)P2, (long)p));
        if (r == 0) g = SS->el[rnd_below(rng, SS->n)];
        glimdd_xel_t e, want;
        if (coset_lib(G, &g, level, q, &e)) return 1;
        test_assert(glimdd_stab_contains(h, &e) == lgo_set_contains(SS, &g));
        if (r == 0) {
            /* s in S, so s w_2q is not, or w_2q I would be: membership needs the phase's parity. */
            const uint32_t p0 = e.p;
            e.p = (p0 + 1) % P2;
            test_assert(!glimdd_stab_contains(h, &e));
            e.p = p0;
        }
        lgo_lim_t least = lgo_mul(G, &g, &SS->el[0]);
        for (size_t i = 1; i < SS->n; i++) {
            const lgo_lim_t gs = lgo_mul(G, &g, &SS->el[i]);
            if (lgo_cmp(G, &gs, &least) < 0) least = gs;
        }
        if (coset_lib(G, &least, level, q, &want)) return 1;
        COUNT_OPEN();
        glimdd_coset_min(level, h, &e);
        COUNT_IS("coset_min", 0, h == GLIMDD_STAB_TRIVIAL ? 0 : 1 + st->nrows + t, 0, own_cells(st, t, th), 0);
        if (!xel_eq(&e, &want)) {
            fprintf(stderr, "coset_min at level %u with %u fibres: p %u, x %" PRIx64 "; wanted p %u, x %" PRIx64 "\n", level, t, e.p,
                    e.x.w[0], want.p, want.x.w[0]);
            test_assert(false);
        }
        m5_seen.coset_checks++;
    }
    m5_seen.cosets++;
    if (t > 0) m5_seen.coset_fibres++;
    FRAME_CLOSE(f);
    return 0;
}

/* States on 1 to 3 qubits at level n - m, where the oracle enumerates their stabilisers (groups of at most 2^18 elements). */
static int
m5_cosets(const session_t *S, uint64_t *rng)
{
    for (uint32_t m = 1; m <= 3 && m <= S->n; m++) {
        lgo_group_t G;
        lgo_group_init(&G, (int)m, (int)S->k, (int)S->q, S->x);
        if (!G.enumerable || G.size > (UINT64_C(1) << 18)) continue;
        for (uint32_t kind = 0; kind < 6; kind++) {
            lgo_cx v[LGO_MAX_DIM];
            coset_state(rng, m, S->q, kind, v);
            lgo_set_t SS;
            lgo_set_init(&SS, &G);
            lgo_stab(&G, v, &SS);
            const int bad = coset_store(S, rng, &G, &SS);
            lgo_set_free(&SS);
            if (bad) {
                fprintf(stderr, "M5 coset_min: a state of family %u on %u qubits\n", kind, m);
                return 1;
            }
        }
    }
    return 0;
}

/* --- M5: the sessions -------------------------------------------------------------- */

/*
 * A session's stores, at every level of a small session and at the deep levels (and level 0 at k = 0)
 * of a wide one; then relevel, handle 1, the oracle's stabilisers, the raw cells, and the walk, which
 * leaves the tables to the session's quit.
 */
static int
m5_session(const session_t *S)
{
    nrecs = nrec_words = 0;
    uint64_t rng = S->seed;
    uint32_t levels[16], nl = 0;
    if (S->n <= 8) {
        for (uint32_t l = 0; l <= S->n; l++) levels[nl++] = l;
    } else {
        static const uint32_t back[] = { 12, 8, 5, 4, 3, 2, 1, 0 };
        if (S->k == 0) levels[nl++] = 0;
        for (size_t i = 0; i < sizeof(back) / sizeof(back[0]); i++) levels[nl++] = S->n - back[i];
    }
    for (uint32_t i = 0; i < nl; i++) {
        if (m5_level(S, &rng, levels[i])) {
            fprintf(stderr, "M5 at level %u\n", levels[i]);
            return 1;
        }
    }
    if (m5_relevel(S, &rng)) return 1;
    if (m5_trivial(S)) return 1;
    if (S->q <= 8 && m5_cosets(S, &rng)) return 1;
    if (m5_cells()) return 1;
    if (m5_walk()) return 1;
    m5_seen.sessions++;
    return 0;
}

static int
m5_run(uint32_t n, uint32_t k, uint32_t q, bool x, bool dual)
{
    const session_t S = session_of(n, k, q, x, dual, m5_session);
    if (session_run(&S) == 0) return 0;
    fprintf(stderr, "M5 in the session n = %u, k = %u, q = %u, X %s, dual storage %s\n", n, k, q, x ? "on" : "off",
            dual ? "on" : "off");
    return 1;
}

#if LIMDD_PAULI_WORDS >= 2
/*
 * D101: a root cell's level of 128 or more, at W >= 2 (n = 128): a store of the phase alone at level 127,
 * relevelled to 128, says level 128, loads there as it went in, and interning its data at 128 gives the same
 * handle; relevelled back, it is the first handle again.
 */
static int
m5_level128_session(const session_t *S)
{
    test_assert(S->n == 128 && glimdd_level_M(128) == 0);
    const glimdd_frame_t f = glimdd_scratch_open();
    const uint32_t M1 = glimdd_level_M(127) + 1;
    glimdd_mat_t A = glimdd_mat_alloc(2 * M1, M1);
    glimdd_mat_row(&A, 0)[M1 - 1] = 1;
    A.nrows = 1;
    glimdd_mat_find_pivots(&A);
    const uint64_t h127 = glimdd_stab_intern(127, GLIMDD_CMAP_FULL, &A, 0, NULL);
    test_assert(h127 >= 2 && glimdd_stab_level(h127) == 127);
    const uint64_t h128 = glimdd_stab_relevel(h127, 128);
    test_assert(h128 >= 2 && h128 != h127 && glimdd_stab_level(h128) == 128);
    glimdd_mat_t B = glimdd_mat_alloc(1, 1), C = glimdd_mat_alloc(2, 1);
    uint32_t t = 1;
    glimdd_xel_t *fb = NULL;
    glimdd_stab_load(h128, 128, GLIMDD_CMAP_FULL, &B, &t, &fb);
    test_assert(B.nrows == 1 && t == 0 && glimdd_mat_row(&B, 0)[0] == 1);
    glimdd_mat_row(&C, 0)[0] = 1;
    C.nrows = 1;
    glimdd_mat_find_pivots(&C);
    test_assert(glimdd_stab_intern(128, GLIMDD_CMAP_FULL, &C, 0, NULL) == h128);
    test_assert(glimdd_stab_relevel(h128, 127) == h127);
    FRAME_CLOSE(f);
    return 0;
}
#endif

/* Design 5.3 M5 and D67, in sessions of the grid, wide ones that cross the word boundary at W=2, and at the top of q's range. */
static int
m5_sessions(void)
{
    const double t0 = now_seconds();
    static const uint32_t qs[] = { 1, 2, 3, 4, 6, 8 };
    memset(&m5_seen, 0, sizeof(m5_seen));
    for (uint32_t k = 0; k <= 2; k++)
        for (size_t i = 0; i < sizeof(qs) / sizeof(qs[0]); i++)
            for (uint32_t x = 0; x < 2; x++)
                if (m5_run(4, k, qs[i], x != 0, false)) return 1;
    for (uint32_t k = 0; k <= 2; k++)
        for (size_t i = 0; i < sizeof(qs) / sizeof(qs[0]); i++)
            if (m5_run(4, k, qs[i], false, true)) return 1;
    if (m5_run(4, 1, 4, true, true)) return 1;
    for (uint32_t k = 0; k <= 1; k++)
        for (uint32_t x = 0; x < 2; x++)
            for (uint32_t q = 2; q <= 8; q += 6)
                if (m5_run(TEST_WIDE_N, k, q, x != 0, false)) return 1;
    if (m5_run(TEST_WIDE_N, 0, 3, false, true)) return 1;
    for (uint32_t q = 65535; q <= 65536; q++) {
        if (m5_run(6, 0, q, true, false)) return 1;
        if (m5_run(TEST_WIDE_N, 0, q, true, false)) return 1;
    }
#if LIMDD_PAULI_WORDS >= 2
    {
        const session_t S = session_of(128, 0, 2, false, false, m5_level128_session);
        if (session_run(&S)) return 1;
        printf("M5 level 128 (D101): a store relevelled from level 127 of 128 qubits to 128 reads level 128, loads there, is what "
               "intern gives at 128, and relevels back\n");
    }
#endif
    const m5_counts_t *c = &m5_seen;
    test_assert(c->duals > 0 && c->primal_flag_on > 0 && c->ties > 0 && c->maps > 0 && c->gens > 0);
    test_assert(c->level0_roots > 0 && c->relevels > 0 && c->stops > 0 && c->sentinels > 0);
    test_assert(c->cosets > 0 && c->coset_fibres > 0 && c->wide_phase > 0);
    if (LIMDD_PAULI_WORDS >= 2) test_assert(c->both_words > 0);
    printf("M5: %" PRIu64 " sessions, %" PRIu64 " stores (%" PRIu64 " dual, %" PRIu64 " primal with dual storage on, %" PRIu64
           " ties), %" PRIu64 " fibres (%" PRIu64 " in both words, %" PRIu64 " with p >= 2^16); explicit maps and other generators on each; "
           "%" PRIu64 " relevels; %" PRIu64 " primal roots at level 0 with t = 0 among the raw cells; %" PRIu64 " walks stopped at a marked cell; "
           "handle 1 with %" PRIu64 " sentinels; %" PRIu64 " oracle stabilisers (%" PRIu64 " with fibres), %" PRIu64 " members, %" PRIu64
           " coset_min against the least of g S [%.2f s]\n",
           c->sessions, c->stores, c->duals, c->primal_flag_on, c->ties, c->fibres, c->both_words, c->wide_phase, c->relevels,
           c->level0_roots, c->stops, c->sentinels, c->cosets, c->coset_fibres, c->members, c->coset_checks, now_seconds() - t0);
    return 0;
}

/* --- M2's lcoset records, in sessions (D22) ------------------------------------------------ */

static uint8_t lcoset_ran[LGF_N_LCOSET];

/* The records of the session's group, at level n - m. */
static int
lcoset_session(const session_t *S)
{
    for (size_t i = 0; i < LGF_N_LCOSET; i++) {
        const lgf_lcoset_t *R = &lgf_lcoset[i];
        if (R->k != S->k || R->q != S->q || (R->X != 0) != S->x || R->m > S->n) continue;
        if (fx_lcoset(R, S->n)) {
            fprintf(stderr, "lcoset record %zu (%s, m = %u, k = %u, q = %u, X = %u) at level %u of %u qubits, dual storage %s\n",
                    i, R->tag, R->m, R->k, R->q, R->X, S->n - R->m, S->n, S->dual ? "on" : "off");
            return 1;
        }
        lcoset_ran[i]++;
    }
    return 0;
}

/* Every lcoset record: at n = 4, at the widest n, and without X with dual storage on. */
static int
lcoset_records(void)
{
    const double t0 = now_seconds();
    static const uint32_t qs[] = { 1, 2, 3, 4, 6, 8 };
    uint32_t sessions = 0;
    memset(lcoset_ran, 0, sizeof(lcoset_ran));
    for (uint32_t k = 0; k <= 2; k++)
        for (size_t i = 0; i < sizeof(qs) / sizeof(qs[0]); i++)
            for (uint32_t x = 0; x < 2; x++)
                for (uint32_t v = 0; v < (x ? 2u : 3u); v++) {
                    const session_t S = session_of(v == 1 ? TEST_WIDE_N : 4, k, qs[i], x != 0, v == 2, lcoset_session);
                    if (session_run(&S)) return 1;
                    sessions++;
                }
    size_t runs = 0;
    for (size_t i = 0; i < LGF_N_LCOSET; i++) {
        test_assert(lcoset_ran[i] >= (lgf_lcoset[i].X ? 2 : 3));
        runs += lcoset_ran[i];
    }
    printf("M2 lcoset records: all %d, lmin by fibre_min and rmin by coset_min with R empty, at level n - m, in %u sessions "
           "(n = 4 and %u, and without X with dual storage on): %zu runs [%.2f s]\n",
           LGF_N_LCOSET, sessions, TEST_WIDE_N, runs, now_seconds() - t0);
    return 0;
}

/* --- M6 and M7: stores kept apart from the session's frames ---------------------------------------- */

/* A store's data on the heap, so that no frame stays open across a collection or a tree of tasks. */
typedef struct {
    uint64_t h;
    uint32_t level, M1, nrows, t;
    glimdd_dig_t *rows;                 /* nrows x M1: the Howell form on the full layout */
    uint32_t *fp;                       /* the t fibres' phases */
    glimdd_xmask_t *fx;                 /* their X-parts */
    glimdd_dig_t *fd;                   /* their digits, t x (M1 - 1) */
} kept_t;

static int
kept_of(kept_t *K, uint32_t level, const glimdd_mat_t *A, uint32_t t, const glimdd_xel_t *fib)
{
    memset(K, 0, sizeof(*K));
    K->level = level;
    K->M1 = A->ncols;
    K->nrows = A->nrows;
    K->t = t;
    K->rows = (glimdd_dig_t *)calloc((size_t)A->nrows * A->ncols + 1, sizeof(glimdd_dig_t));
    K->fp = (uint32_t *)calloc((size_t)t + 1, sizeof(uint32_t));
    K->fx = (glimdd_xmask_t *)calloc((size_t)t + 1, sizeof(glimdd_xmask_t));
    K->fd = (glimdd_dig_t *)calloc((size_t)t * (A->ncols - 1) + 1, sizeof(glimdd_dig_t));
    test_assert(K->rows != NULL && K->fp != NULL && K->fx != NULL && K->fd != NULL);
    for (uint32_t i = 0; i < A->nrows; i++) memcpy(K->rows + (size_t)i * A->ncols, glimdd_mat_row(A, i), (size_t)A->ncols * sizeof(glimdd_dig_t));
    for (uint32_t i = 0; i < t; i++) {
        test_assert(fib[i].level == level);
        K->fp[i] = fib[i].p;
        K->fx[i] = fib[i].x;
        memcpy(K->fd + (size_t)i * (A->ncols - 1), fib[i].d, (size_t)(A->ncols - 1) * sizeof(glimdd_dig_t));
    }
    return 0;
}

static void
kept_free(kept_t *K)
{
    free(K->rows);
    free(K->fp);
    free(K->fx);
    free(K->fd);
    memset(K, 0, sizeof(*K));
}

/* The data again, in the innermost open frame: the form (cap = rows + ncols) and the fibres. */
static void
kept_load(const kept_t *K, glimdd_mat_t *A, glimdd_xel_t **fib)
{
    *A = glimdd_mat_alloc(K->nrows + K->M1, K->M1);
    for (uint32_t i = 0; i < K->nrows; i++) memcpy(glimdd_mat_row(A, i), K->rows + (size_t)i * K->M1, (size_t)K->M1 * sizeof(glimdd_dig_t));
    A->nrows = K->nrows;
    glimdd_mat_find_pivots(A);
    *fib = (glimdd_xel_t *)glimdd_scratch_alloc(((size_t)K->t + 1) * sizeof(glimdd_xel_t));
    for (uint32_t i = 0; i < K->t; i++) {
        (*fib)[i] = xel_alloc(K->level);
        (*fib)[i].p = K->fp[i];
        (*fib)[i].x = K->fx[i];
        memcpy((*fib)[i].d, K->fd + (size_t)i * (K->M1 - 1), (size_t)(K->M1 - 1) * sizeof(glimdd_dig_t));
    }
}

/* A random store at a level, interned: up to 4 rows and, with X, up to 3 fibres. */
static int
kept_random(const session_t *S, uint64_t *rng, uint32_t level, kept_t *K)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    const uint32_t M1 = glimdd_level_M(level) + 1, most = M1 < 4 ? M1 : 4;
    glimdd_mat_t A = glimdd_mat_alloc(most + M1, M1);
    rand_form(rng, 1 + (uint32_t)rnd_below(rng, most), M1 < 8 ? 2 : M1 / 3, &A);
    glimdd_xel_t fib[8];
    const uint32_t t = S->x && level < S->n ? rand_fibres(rng, S, level, &A, 1 + (uint32_t)rnd_below(rng, 3), fib) : 0;
    if (kept_of(K, level, &A, t, fib)) return 1;
    K->h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &A, t, fib);
    FRAME_CLOSE(f);
    return 0;
}

/* The store of K loads as K holds it, and interning it again gives K's handle. */
static int
kept_same(const kept_t *K, uint64_t h)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t A, B = glimdd_mat_alloc(K->M1, K->M1);
    glimdd_xel_t *fib, *fb = NULL;
    kept_load(K, &A, &fib);
    uint32_t t = 0;
    if (glimdd_stab_is_dual(h)) glimdd_stab_load_primal(h, K->level, GLIMDD_CMAP_FULL, &B);
    else glimdd_stab_load(h, K->level, GLIMDD_CMAP_FULL, &B, &t, &fb);
    test_assert(same_form(&A, &B) && t == K->t);
    for (uint32_t i = 0; i < t; i++) test_assert(xel_eq(&fb[i], &fib[i]));
    test_assert(glimdd_stab_intern(K->level, GLIMDD_CMAP_FULL, &A, K->t, fib) == K->h);
    FRAME_CLOSE(f);
    return 0;
}

/* The stab cells and body cells reached from a handle, into maps over the two tables. */
static void
reach_store(uint64_t h, uint8_t *ws, uint8_t *wb)
{
    if (h <= GLIMDD_STAB_TRIVIAL) return;
    uint64_t w0, w1;
    glimdd_stab_cell(h, &w0, &w1);
    ws[h] = 1;
    const uint64_t head[2] = { w0 & GLIMDD_INDEX_MASK, w1 & GLIMDD_INDEX_MASK };
    for (int l = 0; l < 2; l++) {
        for (uint64_t i = head[l]; i != 0;) {
            uint64_t a, b;
            glimdd_stab_cell(i, &a, &b);
            ws[i] = 1;
            for (uint64_t c = a & GLIMDD_INDEX_MASK; c != 0;) {
                uint64_t c0, c1;
                wb[c] = 1;
                glimdd_body_cell(c, &c0, &c1);
                c = c1 & GLIMDD_INDEX_MASK;
            }
            i = b;
        }
    }
}

static void
reach_label(LIMDD_LIM l, uint8_t *wb)
{
    for (uint64_t c = glimdd_lim_body(l); c != 0;) {
        uint64_t c0, c1;
        wb[c] = 1;
        glimdd_body_cell(c, &c0, &c1);
        c = c1 & GLIMDD_INDEX_MASK;
    }
}

/* The trigger of design 4.3, written out from M1's rule (qsylvan_limdd_gc.h). */
static bool
own_wants(size_t count, size_t size, uint64_t floor)
{
    return count > size - size / 4 && count > floor + (size - floor) / 4;
}

/* --- M6: a collection with stabiliser handles on nodes ----------------------------------------- */

/*
 * Design 5.3 M6. Two trees of 15 glimdd nodes (limdd_makenode with glimdd labels, every low label IDENTITY
 * [P18]), each node holding a store through limdd_node_set_stab_raw [P12]; the edge into the first tree's
 * root is protected, the second tree is not. The collection marks the first tree in parallel tasks on the
 * session's workers. Then: each kept store loads unchanged, fibres and their X cells included, and interning
 * it again gives the same handle and makes no cell; the kept cells, by table counts and cell by cell, are
 * those reached from the kept handles and the protected labels, and the lost stores' cells are swept, X cells
 * included, unless a kept store or label holds them; node_stab of the lost nodes is purged and of the kept
 * ones is their handle. Shared on purpose: a kept store relevelled onto a lost node (its root goes, its lists
 * stay), a lost store relevelled onto a kept node (the other way round), and a kept label on the body of a
 * lost store's first row. The floors after it are what it left.
 */
#define M6_NODES 15

static LIMDD m6_root_edge;

typedef struct {
    LIMDD_TARG node[M6_NODES];
    LIMDD_LIM label[M6_NODES];          /* the high edge's label of each node */
    kept_t store[M6_NODES];
    uint64_t handle[M6_NODES];          /* node_stab: the store's handle, or a relevel of another */
} m6_tree_t;

/*
 * The label of an edge, the index-th of the session's (below 32): a digit on column index of level 0, and
 * so no other label's; maybe a second on a column past 31; a random X-part.
 */
static LIMDD_LIM
m6_label(const session_t *S, uint64_t *rng, uint32_t index)
{
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    if (S->x) glimdd_xmask_flip(&x, (uint32_t)rnd_below(rng, S->n));
    const uint32_t M = glimdd_level_M(0);
    uint64_t key[2];
    glimdd_dig_t dig[2];
    glimdd_set_t a, b;
    glimdd_col_set(0, index, &a);
    glimdd_col_set(0, 32 + (uint32_t)rnd_below(rng, M - 32), &b);
    key[0] = glimdd_set_skey(&a);
    key[1] = glimdd_set_skey(&b);
    dig[0] = (glimdd_dig_t)(1 + rnd_below(rng, S->q - 1));
    dig[1] = (glimdd_dig_t)(1 + rnd_below(rng, S->q - 1));
    return glimdd_lim_make(&x, 1 + (uint32_t)rnd_below(rng, 2), key, dig, EVBDD_ONE);
}

/* Leaves at var n - 1 (0 to 7), then n - 2 (8 to 11), n - 3 (12, 13) and the root at n - 4 (14). */
static int
m6_tree(const session_t *S, uint64_t *rng, m6_tree_t *T, uint32_t first_label)
{
    const LIMDD one = limdd_bundle(LIMDD_LIM_IDENTITY, LIMDD_TERMINAL);
    for (uint32_t i = 0; i < M6_NODES; i++) {
        T->label[i] = m6_label(S, rng, first_label + i);
        /* Store 0 at level 1, where it is primal, for the relevels to level 0. */
        const uint32_t level = i == 0 ? 1 : 1 + (uint32_t)rnd_below(rng, S->n - 1);
        if (kept_random(S, rng, level, &T->store[i])) return 1;
        T->handle[i] = T->store[i].h;
        if (i < 8) {
            T->node[i] = limdd_makenode(S->n - 1, one, limdd_bundle(T->label[i], LIMDD_TERMINAL));
        } else {
            const uint32_t lo = i < 12 ? 2 * (i - 8) : i < 14 ? 8 + 2 * (i - 12) : 12;
            const uint32_t var = i < 12 ? S->n - 2 : i < 14 ? S->n - 3 : S->n - 4;
            T->node[i] = limdd_makenode(var, limdd_bundle(LIMDD_LIM_IDENTITY, T->node[lo]),
                                        limdd_bundle(T->label[i], T->node[lo + 1]));
        }
    }
    return 0;
}

static int
m6_session(const session_t *S)
{
    LACE_VARS;
    const limdd_group_t *const g = limdd_group;
    test_assert(g == &counted_group && S->n >= 6);
    uint64_t rng = S->seed;
    m6_tree_t *keep = (m6_tree_t *)calloc(1, sizeof(m6_tree_t)), *lose = (m6_tree_t *)calloc(1, sizeof(m6_tree_t));
    test_assert(keep != NULL && lose != NULL);
    if (m6_tree(S, &rng, keep, 0) || m6_tree(S, &rng, lose, M6_NODES)) return 1;
    const LIMDD_LIM top = m6_label(S, &rng, 2 * M6_NODES);

    /* The relevels both ways, of primal stores at level 1 to level 0. */
    test_assert(!glimdd_stab_is_dual(keep->store[0].h) && !glimdd_stab_is_dual(lose->store[0].h));
    test_assert(keep->store[0].level == 1 && lose->store[0].level == 1);
    lose->handle[1] = glimdd_stab_relevel(keep->store[0].h, 0);
    keep->handle[1] = glimdd_stab_relevel(lose->store[0].h, 0);
    test_assert(lose->handle[1] != keep->store[0].h && keep->handle[1] != lose->store[0].h);

    /* Lost store 2 is one row with a digit, at level 1, and a kept label sits on that row's body. */
    kept_free(&lose->store[2]);
    {
        const glimdd_frame_t f = glimdd_scratch_open();
        const uint32_t M1 = glimdd_level_M(1) + 1;
        glimdd_mat_t A = glimdd_mat_alloc(1 + M1, M1);
        glimdd_mat_row(&A, 0)[0] = 1;
        glimdd_mat_row(&A, 0)[M1 / 2] = (glimdd_dig_t)(S->q - 1);
        glimdd_mat_row(&A, 0)[M1 - 1] = 1;
        A.nrows = 1;
        (void)glimdd_howell(&glimdd_session.Z, &A);
        test_assert(A.nrows == 1);
        if (kept_of(&lose->store[2], 1, &A, 0, NULL)) return 1;
        lose->store[2].h = lose->handle[2] = glimdd_stab_intern(1, GLIMDD_CMAP_FULL, &A, 0, NULL);
        test_assert(!glimdd_stab_is_dual(lose->handle[2]));
        FRAME_CLOSE(f);
    }
    LIMDD_LIM row_label = 0;
    {
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_xel_t e = xel_alloc(lose->store[2].level);
        xel_row_elem(&glimdd_session.Z, lose->store[2].rows, &e);
        const uint64_t word = xel_to_body(&e, GLIMDD_WORD_ROW);
        glimdd_xmask_t x0;
        memset(&x0, 0, sizeof(x0));
        glimdd_sparse_t D;
        glimdd_body_decode_all(glimdd_rowword_body(word), &D);
        row_label = glimdd_lim_make(&x0, D.n, D.key, D.dig, EVBDD_ONE);
        test_assert(glimdd_lim_body(row_label) == glimdd_rowword_body(word));
        FRAME_CLOSE(f);
    }
    /* That label on a kept edge: a node of its own under the root's low child, at var n - 5. */
    const LIMDD_TARG extra = limdd_makenode(S->n - 5, limdd_bundle(LIMDD_LIM_IDENTITY, keep->node[M6_NODES - 1]),
                                            limdd_bundle(row_label, LIMDD_TERMINAL));
    m6_root_edge = limdd_bundle(top, extra);

    for (uint32_t i = 0; i < M6_NODES; i++) {
        limdd_node_set_stab_raw(keep->node[i], keep->handle[i]);
        limdd_node_set_stab_raw(lose->node[i], lose->handle[i]);
    }

    /* What must stay: the cells reached from the kept handles and the labels of the protected tree's edges. */
    const size_t ssize = llmsset_get_size(glimdd_session.stab), bsize = llmsset_get_size(glimdd_session.body);
    uint8_t *ws = (uint8_t *)calloc(ssize, 1), *wb = (uint8_t *)calloc(bsize, 1);
    uint8_t *ls = (uint8_t *)calloc(ssize, 1), *lb = (uint8_t *)calloc(bsize, 1);
    test_assert(ws != NULL && wb != NULL && ls != NULL && lb != NULL);
    for (uint32_t i = 0; i < M6_NODES; i++) {
        reach_store(keep->handle[i], ws, wb);
        reach_label(keep->label[i], wb);
        reach_store(lose->handle[i], ls, lb);
        reach_label(lose->label[i], lb);
    }
    reach_label(top, wb);
    reach_label(row_label, wb);
    size_t ns = 0, nb = 0, gone_s = 0, gone_b = 0, gone_x = 0;
    for (size_t i = 2; i < ssize; i++) {
        ns += ws[i];
        gone_s += ls[i] && !ws[i];
    }
    for (size_t i = 2; i < bsize; i++) {
        nb += wb[i];
        if (lb[i] && !wb[i]) {
            uint64_t w0, w1;
            glimdd_body_cell(i, &w0, &w1);
            gone_b++;
            gone_x += (w1 >> 63) != 0;
        }
    }
    /* The relevelled lists stay through their kept owner; the kept label holds the lost row's body. */
    test_assert(ws[lose->store[0].h] == 0 && ws[keep->store[0].h] == 1);
    test_assert(glimdd_lim_body(row_label) != 0 && wb[glimdd_lim_body(row_label)] && lb[glimdd_lim_body(row_label)]);
    /* The labels on the kept edges: 15 high labels, the root edge's and the extra node's, all distinct. */
    LIMDD_LIM labels[M6_NODES + 2];
    for (uint32_t i = 0; i < M6_NODES; i++) labels[i] = keep->label[i];
    labels[M6_NODES] = top;
    labels[M6_NODES + 1] = row_label;
    for (uint32_t i = 0; i < M6_NODES + 2; i++)
        for (uint32_t j = 0; j < i; j++) test_assert(labels[i] != labels[j]);

    limdd_protect(&m6_root_edge);
    uint64_t before[GC_ENTRIES];
    for (int e = 0; e < GC_ENTRIES; e++) before[e] = gc_count(e);
    handoff_all();
    CALL(limdd_gc);
    handoff_all();

    /* One collection, which marked 16 nodes' edges (2 each and the root's) and 15 stores, and IDENTITY and ZERO. */
    test_assert(gc_count(GC_CLEAR) - before[GC_CLEAR] == 1 && gc_count(GC_SWEEP) - before[GC_SWEEP] == 1);
    test_assert(gc_count(GC_REHASH) - before[GC_REHASH] == 1 && gc_count(GC_FLOORS) - before[GC_FLOORS] == 1);
    test_assert(gc_count(GC_MARK_STAB) - before[GC_MARK_STAB] == M6_NODES);
    test_assert(gc_count(GC_MARK_LIM) - before[GC_MARK_LIM] == 2 + 1 + 2 * (M6_NODES + 1));
    test_assert(gc_count(GC_REMAP) == before[GC_REMAP]);

    /* Kept and swept, by table counts and cell by cell. */
    const counts_t c = counts_now();
    if (c.stab != ns || c.body != nb || c.lim != 2 + M6_NODES + 2) {
        fprintf(stderr, "M6: the tables hold %zu stab cells, %zu body cells and %zu LIM buckets, where %zu, %zu and %u are due\n",
                c.stab, c.body, c.lim, ns, nb, 2 + M6_NODES + 2);
        return 1;
    }
    for (size_t i = 2; i < ssize; i++) {
        if (ws[i]) test_assert(llmsset_is_marked(glimdd_session.stab, i));
        if (ls[i] && !ws[i]) test_assert(!llmsset_is_marked(glimdd_session.stab, i));
    }
    for (size_t i = 2; i < bsize; i++) {
        if (wb[i]) test_assert(llmsset_is_marked(glimdd_session.body, i));
        if (lb[i] && !wb[i]) test_assert(!llmsset_is_marked(glimdd_session.body, i));
    }
    uint64_t f[3];
    glimdd_gc_floor_values(&f[0], &f[1], &f[2]);
    test_assert(f[0] == c.body && f[1] == c.lim && f[2] == c.stab);

    /* node_stab: the kept nodes' handles, and 0 for the lost ones. */
    for (uint32_t i = 0; i < M6_NODES; i++) {
        test_assert(limdd_node_stab_raw(keep->node[i]) == keep->handle[i]);
        test_assert(limdd_node_stab_raw(lose->node[i]) == 0);
    }
    /* The kept stores load unchanged and intern to themselves, with no cell made. */
    for (uint32_t i = 0; i < M6_NODES; i++) {
        if (i != 1 && kept_same(&keep->store[i], keep->handle[i])) return 1;
    }
    test_assert(counts_same(c, counts_now()));
    /* The lost stores' content interns again, to stores that load as they were. */
    for (uint32_t i = 0; i < M6_NODES; i++) {
        kept_t *K = &lose->store[i];
        const glimdd_frame_t fr = glimdd_scratch_open();
        glimdd_mat_t A;
        glimdd_xel_t *fib;
        kept_load(K, &A, &fib);
        K->h = glimdd_stab_intern(K->level, GLIMDD_CMAP_FULL, &A, K->t, fib);
        FRAME_CLOSE(fr);
        if (kept_same(K, K->h)) return 1;
        /* In buckets that are in use: the rehash left no entry that leads to a swept one. */
        memset(ls, 0, ssize);
        memset(lb, 0, bsize);
        reach_store(K->h, ls, lb);
        for (size_t j = 2; j < ssize; j++) test_assert(!ls[j] || llmsset_is_marked(glimdd_session.stab, j));
        for (size_t j = 2; j < bsize; j++) test_assert(!lb[j] || llmsset_is_marked(glimdd_session.body, j));
    }
    /* Lost store 0 again: its relevel is the kept node's handle, whose lists stayed. */
    test_assert(glimdd_stab_relevel(lose->store[0].h, 0) == keep->handle[1]);

    limdd_unprotect(&m6_root_edge);
    printf("M6 n = %u, k = %u, q = %u, %s%s: a collection kept the 15 stores of a protected tree, %zu stab cells and %zu body cells, and "
           "swept those of a tree of 15 more, %zu stab cells and %zu body cells (%zu X cells); node_stab purged\n",
           S->n, S->k, S->q, S->x ? "X" : "no X", S->dual ? ", dual storage on" : "", ns, nb, gone_s, gone_b, gone_x);
    gc_counts_print("M6");
    for (uint32_t i = 0; i < M6_NODES; i++) {
        kept_free(&keep->store[i]);
        kept_free(&lose->store[i]);
    }
    free(keep);
    free(lose);
    free(ws);
    free(wb);
    free(ls);
    free(lb);
    return 0;
}

/*
 * gc_wanted and the stab table: stores of one row each, one at a time, until the table wants a
 * collection, with gc_wanted against the trigger at every step; then a collection that keeps none.
 */
static int
m6_wanted_session(const session_t *S)
{
    LACE_VARS;
    const limdd_group_t *const g = limdd_group;
    const glimdd_zn_t *Z = &glimdd_session.Z;
    const uint32_t M = glimdd_level_M(0), M1 = M + 1;
    const size_t size[3] = { llmsset_get_size(glimdd_session.body), llmsset_get_size(glimdd_session.lim),
                             llmsset_get_size(glimdd_session.stab) };
    uint32_t made = 0;
    bool want = false;
    while (!want) {
        test_assert(made < M * S->q);
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_mat_t A = glimdd_mat_alloc(1 + M1, M1);
        glimdd_mat_row(&A, 0)[made % M] = 1;
        glimdd_mat_row(&A, 0)[M] = (glimdd_dig_t)(made / M);
        A.nrows = 1;
        (void)glimdd_howell(Z, &A);
        const uint64_t h = glimdd_stab_intern(0, GLIMDD_CMAP_FULL, &A, 0, NULL);
        FRAME_CLOSE(f);
        test_assert(h >= 2);
        made++;
        const counts_t c = counts_now();
        want = own_wants(c.body, size[0], 0) || own_wants(c.lim, size[1], 0) || own_wants(c.stab, size[2], 0);
        test_assert(!own_wants(c.body, size[0], 0) && !own_wants(c.lim, size[1], 0));
        if (g->gc_wanted() != want) {
            fprintf(stderr, "M6: gc_wanted says %d at %zu stab cells of %zu\n", !want, c.stab, size[2]);
            return 1;
        }
    }
    uint64_t f[3];
    glimdd_gc_floor_values(&f[0], &f[1], &f[2]);
    test_assert(f[0] == 0 && f[1] == 0 && f[2] == 0);
    const counts_t full = counts_now();
    handoff_all();
    CALL(limdd_gc);
    handoff_all();
    const counts_t c = counts_now();
    test_assert(c.stab == 0 && c.body == 0 && c.lim == 2);
    glimdd_gc_floor_values(&f[0], &f[1], &f[2]);
    test_assert(f[0] == 0 && f[1] == 2 && f[2] == 0);
    test_assert(!g->gc_wanted());
    printf("M6 gc_wanted, the stab table: the trigger at each of %u stores, until %zu of %zu cells; a collection kept none\n", made,
           full.stab, size[2]);
    return 0;
}

/*
 * The floor's share of gc_wanted's bound on the stab table, as L7 has it on the others (limdd_gc_occupancy: what
 * the last collection kept, plus 512 for each region claimed since). Above, one worker fills the table, and after a
 * collection it would pass every full region on its way to room and claim it. Here all 8 workers intern stores at
 * once, each three quarters of a stab region of its own (a root and a list cell per store of one row), nodes hold
 * every store (node_stab), and a collection keeps them all: every region then holds kept cells and has room, and
 * one worker reaches the trigger having claimed a few regions, where 512 per region alone would say under three
 * quarters. Always on 8 workers.
 */
#define M6_PAR_WORKERS 8
#define M6_PAR_EACH 192
#define M6_PAR_STORES (M6_PAR_WORKERS * M6_PAR_EACH)
#define M6_PAR_MAX (M6_PAR_STORES + 512)

static LIMDD m6_par_edges[M6_PAR_STORES];
static uint64_t m6_par_handles[M6_PAR_STORES];

/* The i-th store of one row: column i of level 0, digit 1, phase 0. */
static uint64_t
m6_one_row(uint32_t i)
{
    const uint32_t M = glimdd_level_M(0), M1 = M + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t A = glimdd_mat_alloc(1 + M1, M1);
    glimdd_mat_row(&A, 0)[i % M] = 1;
    A.nrows = 1;
    (void)glimdd_howell(&glimdd_session.Z, &A);
    const uint64_t h = glimdd_stab_intern(0, GLIMDD_CMAP_FULL, &A, 0, NULL);
    glimdd_scratch_close(f);
    return h;
}

VOID_TASK_0(m6_par_fill_task)
{
    handoff_take();
    const uint32_t w = (uint32_t)LACE_WORKER_ID;
    for (uint32_t t = 0; t < M6_PAR_EACH; t++) {
        const uint32_t i = w + M6_PAR_WORKERS * t;
        m6_par_handles[i] = m6_one_row(i);
    }
    handoff_give();
}

static int
m6_wanted_par_session(const session_t *S)
{
    LACE_VARS;
    const limdd_group_t *const g = limdd_group;
    test_assert(lace_workers() == M6_PAR_WORKERS && g == &counted_group);
    const size_t size[3] = { llmsset_get_size(glimdd_session.body), llmsset_get_size(glimdd_session.lim),
                             llmsset_get_size(glimdd_session.stab) };
    test_assert(size[2] == 512 * M6_PAR_WORKERS && M6_PAR_MAX < glimdd_level_M(0) && S->q >= 2);

    handoff_give();
    TOGETHER(m6_par_fill_task);
    handoff_take();
    /* Each worker in a region of its own. */
    test_assert(llmsset_count_regions(glimdd_session.stab) == M6_PAR_WORKERS);
    /* A node of its own holds each store, under an edge that the collection keeps: high labels of one digit each. */
    const uint32_t M = glimdd_level_M(0);
    const LIMDD one = limdd_bundle(LIMDD_LIM_IDENTITY, LIMDD_TERMINAL);
    glimdd_xmask_t x0;
    memset(&x0, 0, sizeof(x0));
    for (uint32_t i = 0; i < M6_PAR_STORES; i++) {
        test_assert(m6_par_handles[i] >= 2);
        glimdd_set_t a;
        glimdd_col_set(0, i % M, &a);
        const uint64_t key = glimdd_set_skey(&a);
        const glimdd_dig_t d = 1;
        const LIMDD_TARG node = limdd_makenode(S->n - 1, one, limdd_bundle(glimdd_lim_make(&x0, 1, &key, &d, EVBDD_ONE), LIMDD_TERMINAL));
        limdd_node_set_stab_raw(node, m6_par_handles[i]);
        m6_par_edges[i] = limdd_bundle(LIMDD_LIM_IDENTITY, node);
        limdd_protect(&m6_par_edges[i]);
    }
    test_assert(counts_now().stab == 2 * (size_t)M6_PAR_STORES);
    handoff_all();
    CALL(limdd_gc);
    handoff_all();
    const counts_t c = counts_now();
    test_assert(c.stab == 2 * (size_t)M6_PAR_STORES);
    uint64_t f[3];
    glimdd_gc_floor_values(&f[0], &f[1], &f[2]);
    test_assert(f[0] == c.body && f[1] == c.lim && f[2] == c.stab);

    uint32_t made = M6_PAR_STORES, steps = 0;
    bool want = false;
    test_assert(!g->gc_wanted());
    while (!want) {
        test_assert(made < M6_PAR_MAX);
        test_assert(m6_one_row(made) >= 2);
        made++;
        steps++;
        const counts_t now = counts_now();
        want = own_wants(now.body, size[0], f[0]) || own_wants(now.lim, size[1], f[1]) || own_wants(now.stab, size[2], f[2]);
        test_assert(!own_wants(now.body, size[0], f[0]) && !own_wants(now.lim, size[1], f[1]));
        if (g->gc_wanted() != want) {
            fprintf(stderr, "M6: gc_wanted says %d at %zu stab cells of %zu with the floor at %" PRIu64 ", %zu regions claimed\n", !want,
                    now.stab, size[2], f[2], llmsset_count_regions(glimdd_session.stab));
            return 1;
        }
    }
    /* Where the trigger came, the regions claimed since the collection, at 512 each, are under three quarters: the floor told. */
    const size_t regions = llmsset_count_regions(glimdd_session.stab);
    test_assert(512 * regions <= size[2] - size[2] / 4);
    for (uint32_t i = 0; i < M6_PAR_STORES; i++) limdd_unprotect(&m6_par_edges[i]);
    printf("M6 gc_wanted, the stab table filled by %u workers at once, %u stores each, all kept on nodes: the trigger at each of %u "
           "stores of one worker after it, with the floor at %" PRIu64 "; there %zu regions claimed since, %zu cells at 512 each\n",
           M6_PAR_WORKERS, M6_PAR_EACH, steps, f[2], regions, 512 * regions);
    return 0;
}

/*
 * P10: gc_mark_stab runs on all marking workers at once. The collection above marks the protected tree's
 * stores in tasks that Lace spreads as it can, which at the default of one worker is no spread at all, so this
 * calls the entry as the collector does, by hand: after gc_clear all 8 workers at once (TOGETHER starts them at a
 * barrier) mark handles of their own, every 8th of a list interned in order, so that the words of the stab and
 * body bitmaps hold bits of every worker; the list holds each store and then a relevel of it, whose root leads to
 * the store's lists (D67 (a)), so that two workers meet in those lists. The marks must be exactly what the handles
 * reach, round after round: a mark that is no atomic read-modify-write loses other workers' bits. Nothing is looked
 * up between the rounds and the session's end, as the hashes still lead to buckets that a round left unmarked.
 */
#define M6_MARK_STORES 512
#define M6_MARK_ROUNDS 32
#define M6_MARK_WORKERS 8

static uint64_t m6_mark_handles[2 * M6_MARK_STORES];

VOID_TASK_0(m6_mark_task)
{
    handoff_take();
    const uint32_t w = (uint32_t)LACE_WORKER_ID, n = lace_workers();
    for (uint32_t i = w; i < 2 * M6_MARK_STORES; i += n) limdd_group->gc_mark_stab(m6_mark_handles[i]);
    handoff_give();
}

static int
m6_marks_session(const session_t *S)
{
    LACE_VARS;
    const limdd_group_t *const g = limdd_group;
    test_assert(lace_workers() == M6_MARK_WORKERS && g == &counted_group);
    uint64_t rng = S->seed;
    for (uint32_t i = 0; i < M6_MARK_STORES; i++) {
        kept_t K;
        const uint32_t level = (uint32_t)rnd_below(&rng, S->n);
        if (kept_random(S, &rng, level, &K)) return 1;
        m6_mark_handles[2 * i] = K.h;
        const uint32_t to = level == 0 ? 1 : level - 1;
        m6_mark_handles[2 * i + 1] = K.h > GLIMDD_STAB_TRIVIAL && !glimdd_stab_is_dual(K.h) ? glimdd_stab_relevel(K.h, to) : GLIMDD_STAB_TRIVIAL;
        kept_free(&K);
    }
    /* What they reach: stab cells, roots and lists, and the body cells of rows and fibres. */
    const size_t ssize = llmsset_get_size(glimdd_session.stab), bsize = llmsset_get_size(glimdd_session.body);
    uint8_t *ws = (uint8_t *)calloc(ssize, 1), *wb = (uint8_t *)calloc(bsize, 1);
    test_assert(ws != NULL && wb != NULL);
    for (uint32_t i = 0; i < 2 * M6_MARK_STORES; i++) reach_store(m6_mark_handles[i], ws, wb);
    size_t ns = 0, nb = 0;
    for (size_t i = 2; i < ssize; i++) ns += ws[i];
    for (size_t i = 2; i < bsize; i++) nb += wb[i];

    const uint64_t marks0 = gc_count(GC_MARK_STAB);
    for (uint32_t round = 0; round < M6_MARK_ROUNDS; round++) {
        g->gc_clear();
        handoff_give();
        TOGETHER(m6_mark_task);
        handoff_take();
        const counts_t c = counts_now();
        if (c.stab != ns || c.body != nb || c.lim != 0) {
            fprintf(stderr, "M6 marks, round %u: %zu stab cells, %zu body cells and %zu LIM buckets marked, where %zu, %zu and 0 are due\n",
                    round, c.stab, c.body, c.lim, ns, nb);
            return 1;
        }
        for (size_t i = 2; i < ssize; i++) test_assert((llmsset_is_marked(glimdd_session.stab, i) != 0) == (ws[i] != 0));
        for (size_t i = 2; i < bsize; i++) test_assert((llmsset_is_marked(glimdd_session.body, i) != 0) == (wb[i] != 0));
    }
    test_assert(gc_count(GC_MARK_STAB) - marks0 == (uint64_t)M6_MARK_ROUNDS * 2 * M6_MARK_STORES);
    printf("M6 marks, n = %u, k = %u, q = %u, %s: %u rounds of gc_mark_stab on %u workers at once, %u stores and a relevel of each: "
           "each round exactly the %zu stab cells and %zu body cells they reach\n", S->n, S->k, S->q, S->x ? "X" : "no X", M6_MARK_ROUNDS,
           M6_MARK_WORKERS, M6_MARK_STORES, ns, nb);
    free(ws);
    free(wb);
    return 0;
}

static int
m6_collection(void)
{
    static const struct { uint32_t n, k, q; bool x, dual; } groups[] = {
        { 0, 0, 2, true, false },               /* n: the width's widest, 64 or 66 */
        { 8, 1, 4, true, false },
        { 8, 1, 6, false, true },
    };
    for (size_t i = 0; i < sizeof(groups) / sizeof(groups[0]); i++) {
        session_t S = session_of(groups[i].n == 0 ? TEST_WIDE_N : groups[i].n, groups[i].k, groups[i].q, groups[i].x, groups[i].dual,
                                 m6_session);
        S.counted = true;
        if (session_run(&S)) return 1;
    }
    session_t S = session_of(64, 1, 3, false, false, m6_wanted_session);
    S.counted = true;
    S.stab = 4096;
    if (session_run(&S)) return 1;
    gc_counts_print("M6 gc_wanted");
    session_t W = session_of(64, 1, 3, false, false, m6_wanted_par_session);
    W.counted = true;
    W.stab = 4096;
    W.workers = M6_PAR_WORKERS;
    if (session_run(&W)) return 1;
    for (size_t i = 0; i < 2; i++) {
        session_t P = session_of(groups[i].n == 0 ? TEST_WIDE_N : groups[i].n, groups[i].k, groups[i].q, groups[i].x, groups[i].dual,
                                 m6_marks_session);
        P.counted = true;
        P.workers = M6_MARK_WORKERS;
        if (session_run(&P)) return 1;
    }
    return 0;
}

/* --- M7: the same modules on 8 workers at once ---------------------------------------------------- */

/*
 * Design 5.3 M7, its concurrency part. 8 workers intern the same random stores at once, each in frames of
 * its own: the even leaves from the Howell form, the odd ones from another generating set of the module, whose
 * form each computes itself; each leaf also relevels a store and loads it back. Twice, each in a session of
 * its own: in a tree of tasks, whose leaves wait for each other up to 5 s; and in a TOGETHER task, every
 * worker a leaf, all released by one barrier (a leaf that waits does not hand its deque's tasks to thieves,
 * so the tree runs some leaves later, and Lace promises no steal at all). Each leaf counts how many leaves
 * are at work as it goes, and the most is printed: in the tree that is Lace's choice and not asserted; in
 * TOGETHER every worker runs a leaf, which waits with no bound until all 8 have started, so the first sample
 * after a wait sees all 8 at work, and 8 is asserted (D99). Every leaf must get the same handles; the
 * session's worker then does all of it again, which
 * must find every handle and make no cell; and the tables must hold what one worker makes of the same list
 * in a session of its own.
 */
#define M7_STORES 1000
#define M7_LEAVES 8
#define M7_HEIGHT 3

/* The sessions of a group: the tree, one worker alone, the barrier. */
enum { M7_TREE, M7_ONE, M7_TOGETHER, M7_MODES };

typedef struct {
    kept_t K;                           /* the form and the fibres */
    glimdd_dig_t *gens;                 /* another generating set, ngens x M1 */
    uint32_t ngens, to;                 /* and a level to relevel to */
} m7_spec_t;

static struct {
    m7_spec_t *spec;
    uint64_t *out;                      /* M7_LEAVES rows of 2 M7_STORES */
    _Atomic(uint32_t) started, finished, overlap;
    _Atomic(bool) wait_all;             /* TOGETHER: each leaf waits for all, with no bound */
    _Atomic(uint64_t) go;
    _Atomic(uint32_t) done[M7_LEAVES];
} m7;

static size_t m7_tables[M7_MODES][2];
static uint32_t m7_overlap[M7_MODES];

static double
m7_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* How many leaves are at work now, started and not finished, into the most seen; sequentially consistent, as 8 rests on it. */
static void
m7_sample(void)
{
    const uint32_t running = atomic_load(&m7.started) - atomic_load(&m7.finished);
    uint32_t seen = atomic_load_explicit(&m7.overlap, memory_order_relaxed);
    while (running > seen &&
           !atomic_compare_exchange_weak_explicit(&m7.overlap, &seen, running, memory_order_relaxed, memory_order_relaxed)) {
    }
}

/* Every store of the list into out, from start on, around: its handle and its relevel's. */
static int
m7_compute(uint64_t *out, uint32_t start, bool from_gens)
{
    const glimdd_zn_t *Z = &glimdd_session.Z;
    for (uint32_t s = 0; s < M7_STORES; s++) {
        const uint32_t i = (start + s) % M7_STORES;
        const m7_spec_t *P = &m7.spec[i];
        const kept_t *K = &P->K;
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_mat_t A;
        glimdd_xel_t *fib;
        kept_load(K, &A, &fib);
        if (from_gens) {
            glimdd_mat_t G = glimdd_mat_alloc(P->ngens + K->M1, K->M1);
            for (uint32_t r = 0; r < P->ngens; r++)
                memcpy(glimdd_mat_row(&G, r), P->gens + (size_t)r * K->M1, (size_t)K->M1 * sizeof(glimdd_dig_t));
            G.nrows = P->ngens;
            (void)glimdd_howell(Z, &G);
            test_assert(same_form(&G, &A));
            A = G;
        }
        const uint64_t h = glimdd_stab_intern(K->level, GLIMDD_CMAP_FULL, &A, K->t, fib);
        out[2 * (size_t)i] = h;
        out[2 * (size_t)i + 1] = h > GLIMDD_STAB_TRIVIAL && !glimdd_stab_is_dual(h) ? glimdd_stab_relevel(h, P->to) : 0;
        /* It loads back as it went in, at both levels. */
        glimdd_mat_t B = glimdd_mat_alloc(K->M1, K->M1);
        uint32_t t;
        glimdd_xel_t *fb;
        glimdd_stab_load_primal(h, K->level, GLIMDD_CMAP_FULL, &B);
        test_assert(same_form(&B, &A));
        if (out[2 * (size_t)i + 1] != 0) {
            const uint32_t N1 = glimdd_level_M(P->to) + 1;
            glimdd_mat_t C = glimdd_mat_alloc(N1, N1);
            glimdd_stab_load(out[2 * (size_t)i + 1], P->to, GLIMDD_CMAP_FULL, &C, &t, &fb);
            test_assert(C.nrows == A.nrows && t == K->t);
        }
        FRAME_CLOSE(f);
        if (s % 100 == 99) m7_sample();
    }
    return 0;
}

static int
m7_leaf(uint32_t leaf)
{
    (void)atomic_load_explicit(&m7.go, memory_order_acquire);
    test_assert(glimdd_scratch_depth() == 0);
    atomic_fetch_add(&m7.started, 1);
    if (atomic_load_explicit(&m7.wait_all, memory_order_relaxed)) {
        while (atomic_load(&m7.started) < M7_LEAVES) sched_yield();
    } else {
        const double t0 = m7_now();
        while (atomic_load(&m7.started) < M7_LEAVES && m7_now() - t0 < 5.0) {
        }
    }
    /* How many leaves are at work: as this one starts, and every 100 stores as it goes. */
    m7_sample();
    const int rc = m7_compute(m7.out + (size_t)leaf * 2 * M7_STORES, leaf * (M7_STORES / M7_LEAVES), leaf % 2 == 1);
    test_assert(glimdd_scratch_depth() == 0);
    atomic_fetch_add(&m7.finished, 1);
    atomic_store_explicit(&m7.done[leaf], 1, memory_order_release);
    return rc;
}

TASK_2(int, m7_tree, uint32_t, height, uint32_t, leaf)
{
    if (height == 0) return m7_leaf(leaf);
    SPAWN(m7_tree, height - 1, 2 * leaf + 1);
    const int here = CALL(m7_tree, height - 1, 2 * leaf);
    const int there = SYNC(m7_tree);
    return here | there;
}

static _Atomic(uint32_t) m7_together_bad;

/* Every worker a leaf, all started at TOGETHER's barrier. */
VOID_TASK_0(m7_together_task)
{
    if (m7_leaf((uint32_t)LACE_WORKER_ID) != 0) atomic_fetch_add(&m7_together_bad, 1);
}

static int
m7_session(const session_t *S)
{
    LACE_VARS;
    uint64_t rng = S->seed;
    m7.spec = (m7_spec_t *)calloc(M7_STORES, sizeof(m7_spec_t));
    test_assert(m7.spec != NULL);
    for (uint32_t i = 0; i < M7_STORES; i++) {
        m7_spec_t *P = &m7.spec[i];
        const glimdd_frame_t f = glimdd_scratch_open();
        const uint32_t level = (uint32_t)rnd_below(&rng, S->n), M1 = glimdd_level_M(level) + 1, most = M1 < 5 ? M1 : 5;
        glimdd_mat_t A = glimdd_mat_alloc(most + M1, M1);
        rand_form(&rng, (uint32_t)rnd_below(&rng, most + 1), M1 < 8 ? 2 : M1 / 3, &A);
        glimdd_xel_t fib[8];
        const uint32_t t = S->x ? rand_fibres(&rng, S, level, &A, (uint32_t)rnd_below(&rng, 4), fib) : 0;
        if (kept_of(&P->K, level, &A, t, fib)) return 1;
        glimdd_mat_t G = glimdd_mat_alloc(A.nrows + 3 + M1, M1);
        other_gens(&rng, &A, &G);
        P->ngens = G.nrows;
        P->gens = (glimdd_dig_t *)calloc((size_t)G.nrows * M1 + 1, sizeof(glimdd_dig_t));
        test_assert(P->gens != NULL);
        for (uint32_t r = 0; r < G.nrows; r++) memcpy(P->gens + (size_t)r * M1, glimdd_mat_row(&G, r), (size_t)M1 * sizeof(glimdd_dig_t));
        P->to = (uint32_t)rnd_below(&rng, level + 1);
        FRAME_CLOSE(f);
    }
    const size_t row = 2 * (size_t)M7_STORES;
    counts_t c;
    if (S->mode != M7_ONE) {
        test_assert(lace_workers() == M7_LEAVES);
        m7.out = (uint64_t *)calloc(M7_LEAVES * row, sizeof(uint64_t));
        test_assert(m7.out != NULL);
        atomic_store(&m7.started, 0);
        atomic_store(&m7.finished, 0);
        atomic_store(&m7.overlap, 0);
        atomic_store(&m7.wait_all, S->mode == M7_TOGETHER);
        for (uint32_t leaf = 0; leaf < M7_LEAVES; leaf++) atomic_store(&m7.done[leaf], 0);
        atomic_fetch_add_explicit(&m7.go, 1, memory_order_release);
        int bad = 0;
        if (S->mode == M7_TREE) {
            bad = CALL(m7_tree, M7_HEIGHT, 0);
        } else {
            atomic_store(&m7_together_bad, 0);
            TOGETHER(m7_together_task);
            bad = (int)atomic_load(&m7_together_bad);
        }
        for (uint32_t leaf = 0; leaf < M7_LEAVES; leaf++) test_assert(atomic_load_explicit(&m7.done[leaf], memory_order_acquire) == 1);
        test_assert(bad == 0);
        m7_overlap[S->mode] = atomic_load(&m7.overlap);
        for (uint32_t leaf = 1; leaf < M7_LEAVES; leaf++) {
            for (size_t e = 0; e < row; e++) {
                if (m7.out[leaf * row + e] != m7.out[e]) {
                    fprintf(stderr, "M7: leaf %u has %" PRIu64 " where leaf 0 has %" PRIu64 ", store %zu, %s\n", leaf, m7.out[leaf * row + e],
                            m7.out[e], e / 2, e % 2 == 0 ? "its handle" : "its relevel");
                    return 1;
                }
            }
        }
        /* The tree's count is Lace's choice and only printed; TOGETHER's leaves all waited for each other. */
        if (S->mode == M7_TOGETHER) test_assert(atomic_load(&m7.overlap) == M7_LEAVES);
        c = counts_now();
        uint64_t *again = (uint64_t *)calloc(row, sizeof(uint64_t));
        test_assert(again != NULL);
        if (m7_compute(again, 0, false)) return 1;
        test_assert(memcmp(again, m7.out, row * sizeof(uint64_t)) == 0);
        test_assert(counts_same(c, counts_now()));
        free(again);
        free(m7.out);
        m7.out = NULL;
    } else {
        uint64_t *once = (uint64_t *)calloc(row, sizeof(uint64_t));
        test_assert(once != NULL);
        if (m7_compute(once, 0, true)) return 1;
        free(once);
        c = counts_now();
    }
    m7_tables[S->mode][0] = c.stab;
    m7_tables[S->mode][1] = c.body;
    for (uint32_t i = 0; i < M7_STORES; i++) {
        kept_free(&m7.spec[i].K);
        free(m7.spec[i].gens);
    }
    free(m7.spec);
    m7.spec = NULL;
    return 0;
}

static int
m7_concurrency(void)
{
    static const struct { uint32_t n, k, q; bool x, dual; } groups[] = {
        { 0, 0, 2, true, false },               /* n: the width's widest, 64 or 66 */
        { 8, 1, 4, true, false },
        { 8, 1, 6, false, true },
    };
    for (size_t g = 0; g < sizeof(groups) / sizeof(groups[0]); g++) {
        const uint32_t n = groups[g].n == 0 ? TEST_WIDE_N : groups[g].n;
        for (uint32_t mode = 0; mode < M7_MODES; mode++) {
            session_t S = session_of(n, groups[g].k, groups[g].q, groups[g].x, groups[g].dual, m7_session);
            S.workers = mode == M7_ONE ? 1 : M7_LEAVES;
            S.mode = mode;
            S.seed = test_seed ^ (UINT64_C(0x6d37) << 32 | g);
            if (session_run(&S)) return 1;
        }
        for (uint32_t mode = 0; mode < M7_MODES; mode++) {
            if (m7_tables[mode][0] != m7_tables[M7_ONE][0] || m7_tables[mode][1] != m7_tables[M7_ONE][1]) {
                fprintf(stderr, "M7: on 8 workers (%s) %zu stab cells and %zu body cells, on 1 worker %zu and %zu\n",
                        mode == M7_TREE ? "a tree" : "a barrier", m7_tables[mode][0], m7_tables[mode][1], m7_tables[M7_ONE][0],
                        m7_tables[M7_ONE][1]);
                return 1;
            }
        }
        printf("M7 n = %u, k = %u, q = %u, %s%s: %u stores on %u workers at once, from forms and from other generators, each "
               "relevelled and loaded: equal handles in every leaf and again on one, and as many cells as on one worker alone: "
               "%zu stab cells, %zu body cells\n",
               n, groups[g].k, groups[g].q, groups[g].x ? "X" : "no X", groups[g].dual ? ", dual storage on" : "", M7_STORES, M7_LEAVES,
               m7_tables[M7_TREE][0], m7_tables[M7_TREE][1]);
        printf("M7 leaves at work at once, at most: %u in the tree of tasks, %u released by one barrier\n", m7_overlap[M7_TREE],
               m7_overlap[M7_TOGETHER]);
    }
    return 0;
}

/* --- Design 4.5: no operation writes static storage ---------------------------------------------- */

/*
 * "No shared counter is written on a hot path" (design 4.5). ThreadSanitizer cannot see a counter that is an
 * atomic, and no result shows one, so this looks at the memory itself: every writable segment of the image
 * that holds the library, its statics and Sylvan's, Lace's and this program's with them, is copied before and
 * after a burst of operations on stores, and no word may differ. The burst runs on the session's one worker,
 * after the same operations ran once (lazy bindings, first uses): it repeats them, so that every lookup finds
 * its cell, and does as much on stores not interned yet, so that lookups make cells and claim regions. It
 * interns, relevels, loads both ways, reads the length and takes coset_min and contains of an element. That is
 * more than 4.5 asks, as no static may change at all, Sylvan's and Lace's included. Only on macOS, where the
 * test walks its image's segments (mach-o); elsewhere NOT RUN.
 */
#define STATICS_STORES 200

#if defined(__APPLE__)
#define STATICS_RANGES 16

typedef struct {
    const volatile uint64_t *at[STATICS_RANGES];
    size_t words[STATICS_RANGES];
    unsigned n;
    size_t total;
    intptr_t slide;
} statics_t;

/* The writable segments of the image that holds fn. */
static int
statics_find(const void *fn, statics_t *W)
{
    memset(W, 0, sizeof(*W));
    Dl_info info;
    test_assert(dladdr(fn, &info) != 0 && info.dli_fbase != NULL);
    const struct mach_header_64 *mh = (const struct mach_header_64 *)info.dli_fbase;
    test_assert(mh->magic == MH_MAGIC_64);
    bool found = false;
    for (uint32_t i = 0; i < _dyld_image_count() && !found; i++) {
        if ((const void *)_dyld_get_image_header(i) == (const void *)mh) {
            W->slide = _dyld_get_image_vmaddr_slide(i);
            found = true;
        }
    }
    test_assert(found);
    const uint8_t *lc = (const uint8_t *)(mh + 1);
    for (uint32_t c = 0; c < mh->ncmds; c++) {
        const struct load_command *L = (const struct load_command *)(const void *)lc;
        if (L->cmd == LC_SEGMENT_64) {
            const struct segment_command_64 *sg = (const struct segment_command_64 *)(const void *)lc;
            if ((sg->initprot & VM_PROT_WRITE) != 0 && sg->vmsize >= 8) {
                test_assert(W->n < STATICS_RANGES);
                W->at[W->n] = (const volatile uint64_t *)(uintptr_t)(sg->vmaddr + (uint64_t)W->slide);
                W->words[W->n] = (size_t)(sg->vmsize / 8);
                W->total += W->words[W->n];
                W->n++;
            }
        }
        lc += L->cmdsize;
    }
    test_assert(W->n > 0);
    return 0;
}

/* The copy and the comparison read every word as it is, sanitizers' redzones and other threads' data included. */
#if defined(__clang__)
#define STATICS_RAW __attribute__((no_sanitize("address", "thread", "undefined")))
#else
#define STATICS_RAW
#endif

static STATICS_RAW void
statics_copy(const statics_t *W, uint64_t *to)
{
    size_t o = 0;
    for (unsigned r = 0; r < W->n; r++)
        for (size_t k = 0; k < W->words[r]; k++) to[o++] = W->at[r][k];
}

/* The first word that differs from the copy, or NULL. */
static STATICS_RAW const volatile uint64_t *
statics_changed(const statics_t *W, const uint64_t *was, uint64_t *before, uint64_t *now)
{
    size_t o = 0;
    for (unsigned r = 0; r < W->n; r++) {
        for (size_t k = 0; k < W->words[r]; k++, o++) {
            const uint64_t v = W->at[r][k];
            if (v != was[o]) {
                *before = was[o];
                *now = v;
                return &W->at[r][k];
            }
        }
    }
    return NULL;
}

/* A store's data, random as kept_random's, not interned. */
static int
statics_spec(const session_t *S, uint64_t *rng, kept_t *K)
{
    const uint32_t level = (uint32_t)rnd_below(rng, S->n);
    const glimdd_frame_t f = glimdd_scratch_open();
    const uint32_t M1 = glimdd_level_M(level) + 1, most = M1 < 4 ? M1 : 4;
    glimdd_mat_t A = glimdd_mat_alloc(most + M1, M1);
    rand_form(rng, 1 + (uint32_t)rnd_below(rng, most), M1 < 8 ? 2 : M1 / 3, &A);
    glimdd_xel_t fib[8];
    const uint32_t t = S->x && level < S->n ? rand_fibres(rng, S, level, &A, 1 + (uint32_t)rnd_below(rng, 3), fib) : 0;
    const int rc = kept_of(K, level, &A, t, fib);
    FRAME_CLOSE(f);
    return rc;
}

/* The burst: each store interned, relevelled, loaded, its length, and coset_min and contains of an element. */
static uint64_t
statics_ops(const kept_t *K, uint32_t count)
{
    uint64_t sum = 0;
    for (uint32_t i = 0; i < count; i++) {
        const kept_t *P = &K[i];
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_mat_t A, B = glimdd_mat_alloc(P->M1, P->M1);
        glimdd_xel_t *fib, *fb = NULL;
        kept_load(P, &A, &fib);
        const uint64_t h = glimdd_stab_intern(P->level, GLIMDD_CMAP_FULL, &A, P->t, fib);
        uint32_t t = 0;
        const uint64_t length = glimdd_stab_length(h, &t);
        uint64_t r = h;
        if (h > GLIMDD_STAB_TRIVIAL && !glimdd_stab_is_dual(h)) {
            r = glimdd_stab_relevel(h, P->level == 0 ? 1 : P->level - 1);
            glimdd_stab_load(h, P->level, GLIMDD_CMAP_FULL, &B, &t, &fb);
        } else {
            glimdd_stab_load_primal(h, P->level, GLIMDD_CMAP_FULL, &B);
        }
        glimdd_xel_t e = xel_alloc(P->level);
        if (P->M1 > 1) e.d[0] = 1;
        glimdd_coset_min(P->level, h, &e);
        sum += h + 3 * r + 5 * length + 7 * B.nrows + (glimdd_stab_contains(h, &e) ? 11 : 0) + e.p;
        FRAME_CLOSE(f);
    }
    return sum;
}

static int
statics_session(const session_t *S)
{
    uint64_t rng = S->seed;
    kept_t *K = (kept_t *)calloc(2 * STATICS_STORES, sizeof(kept_t));
    test_assert(K != NULL);
    for (uint32_t i = 0; i < 2 * STATICS_STORES; i++)
        if (statics_spec(S, &rng, &K[i])) return 1;
    /* Once, as a warm-up. */
    const uint64_t first = statics_ops(K, STATICS_STORES);
    statics_t W;
    if (statics_find((const void *)glimdd_stab_intern, &W)) return 1;
    uint64_t *was = (uint64_t *)calloc(W.total, sizeof(uint64_t));
    test_assert(was != NULL);
    const counts_t c0 = counts_now();
    statics_copy(&W, was);
    const uint64_t again = statics_ops(K, STATICS_STORES);
    (void)statics_ops(K + STATICS_STORES, STATICS_STORES);
    uint64_t before = 0, now = 0;
    const volatile uint64_t *at = statics_changed(&W, was, &before, &now);
    const counts_t c1 = counts_now();
    if (at != NULL) {
        Dl_info info;
        const bool named = dladdr((const void *)(uintptr_t)at, &info) != 0 && info.dli_sname != NULL;
        fprintf(stderr, "statics: operations on stores wrote static storage at %p, image address 0x%" PRIx64 " (%s%s), 0x%016" PRIx64
                        " where it held 0x%016" PRIx64 "\n", (const void *)(uintptr_t)at, (uint64_t)((uintptr_t)at - (uintptr_t)W.slide),
                named ? "after " : "", named ? info.dli_sname : "no symbol", now, before);
        return 1;
    }
    test_assert(again == first);
    /* The new stores made cells. */
    test_assert(c1.stab > c0.stab && c1.body > c0.body);
    printf("Statics, n = %u, k = %u, q = %u, %s%s: %u stores again and %u new, interned, relevelled, loaded, measured and reduced on one "
           "worker: no word of the image's %zu writable ones changed (%zu stab cells made)\n", S->n, S->k, S->q, S->x ? "X" : "no X",
           S->dual ? ", dual storage on" : "", STATICS_STORES, STATICS_STORES, W.total, c1.stab - c0.stab);
    free(was);
    for (uint32_t i = 0; i < 2 * STATICS_STORES; i++) kept_free(&K[i]);
    free(K);
    return 0;
}
#endif

static int
statics_watch(void)
{
#if defined(__APPLE__)
    static const struct { uint32_t n, k, q; bool x, dual; } groups[] = {
        { 8, 1, 4, true, false },
        { 8, 1, 6, false, true },
    };
    for (size_t i = 0; i < sizeof(groups) / sizeof(groups[0]); i++) {
        session_t S = session_of(groups[i].n, groups[i].k, groups[i].q, groups[i].x, groups[i].dual, statics_session);
        S.workers = 1;
        if (session_run(&S)) return 1;
    }
#else
    printf("Statics: the image's writable segments NOT RUN on this system (macOS only)\n");
#endif
    return 0;
}

/* --- M8: a full stab table -------------------------------------------------------------------- */

/* How far a fill got and in which phase, in memory shared with the parent, which reads it when the child has stopped. */
static volatile uint64_t *m8_shared;

#define M8_STORES 80
#define M8_LEVEL 56

/* The store of one row at a level of a session with k = 0 and q = 2: the bits of i from column c0 on, phase 0. */
static uint64_t
m8_store(uint32_t level, uint64_t i, uint32_t c0)
{
    const uint32_t M1 = glimdd_level_M(level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t A = glimdd_mat_alloc(1, M1);
    glimdd_dig_t *r = glimdd_mat_row(&A, 0);
    for (uint32_t j = 0; j < 13 && c0 + j + 1 < M1; j++) r[c0 + j] = (glimdd_dig_t)((i >> j) & 1);
    A.nrows = 1;
    glimdd_mat_find_pivots(&A);
    const uint64_t h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &A, 0, NULL);
    glimdd_scratch_close(f);
    return h;
}

/* Distinct stores, a list cell and a root cell each. */
static int
m8_fill_stores(const session_t *S)
{
    (void)S;
    for (uint64_t i = 1; i <= 4096; i++) {
        (void)m8_store(0, i, 0);
        m8_shared[0] = i;
    }
    return 0;
}

/* Some stores, then only relevel: a root cell each, so that the lookup that meets the full table is relevel's. */
static int
m8_fill_relevel(const session_t *S)
{
    (void)S;
    static uint64_t h[M8_STORES];
    for (uint64_t i = 0; i < M8_STORES; i++) h[i] = m8_store(M8_LEVEL, i + 1, 0);
    m8_shared[1] = 1;
    for (uint32_t l = M8_LEVEL; l-- > 0;) {
        for (uint64_t i = 0; i < M8_STORES; i++) {
            (void)glimdd_stab_relevel(h[i], l);
            m8_shared[0]++;
        }
    }
    return 0;
}

/* Some stores, then the same rows interned at other levels: hits on every list cell, so that the lookup that meets the full table is intern's root. */
static int
m8_fill_levels(const session_t *S)
{
    (void)S;
    for (uint64_t i = 0; i < M8_STORES; i++) (void)m8_store(M8_LEVEL, i + 1, 0);
    m8_shared[1] = 1;
    for (uint32_t l = M8_LEVEL; l-- > 0;) {
        for (uint64_t i = 0; i < M8_STORES; i++) {
            (void)m8_store(l, i + 1, M8_LEVEL - l);
            m8_shared[0]++;
        }
    }
    return 0;
}

/* The column of the set {a} at a level of a session with k = 0, and its okey. */
static uint32_t
col1(uint32_t level, uint32_t a)
{
    glimdd_set_t s;
    memset(&s, 0, sizeof(s));
    s.r = 1;
    s.a[0] = (uint8_t)a;
    return glimdd_set_col(level, &s);
}

static uint64_t
okey1(uint32_t a)
{
    glimdd_set_t s;
    memset(&s, 0, sizeof(s));
    s.r = 1;
    s.a[0] = (uint8_t)a;
    return glimdd_set_okey(&s);
}

/* The store at a level of k = 0, q = 2 of the rows e_a + e_c and e_d (a < c, a < d, c != d: a Howell form, e_d last), and t fibres. */
static uint64_t
m8_pair(uint32_t level, uint32_t a, uint32_t c, uint32_t d, uint32_t t, const glimdd_xel_t *fib)
{
    const uint32_t M1 = glimdd_level_M(level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t A = glimdd_mat_alloc(2 + M1, M1);
    glimdd_mat_row(&A, 0)[col1(level, a)] = 1;
    glimdd_mat_row(&A, 0)[col1(level, c)] = 1;
    glimdd_mat_row(&A, 1)[col1(level, d)] = 1;
    A.nrows = 2;
    (void)glimdd_howell(&glimdd_session.Z, &A);
    const uint64_t h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &A, t, fib);
    glimdd_scratch_close(f);
    return h;
}

/*
 * The rest of the stab table filled by the test's own lookups, unchecked, up to its last bucket, of words
 * that no cell of a store has (word1 with bits 40 to 45 set: no list cell's tail and no root's). After it
 * every lookup that would make a cell fails, and one that finds a cell does not, as nothing is swept.
 */
static void
m8_fill_rest(void)
{
    const llmsset_t stab = glimdd_session.stab;
    const size_t size = llmsset_get_size(stab);
    size_t used = 0;
    for (size_t i = 0; i < size; i++) used += (size_t)llmsset_is_marked(stab, i);
    for (uint64_t i = 1; used < size; i++) {
        if (i > 64 * (uint64_t)size) {
            fprintf(stderr, "m8_fill_rest: the table would not fill (%zu of %zu)\n", used, size);
            _exit(2);
        }
        int created = 0;
        if (llmsset_lookup(stab, i, UINT64_C(0x3f) << GLIMDD_INDEX_BITS | i, &created) != 0 && created) used++;
    }
}

/* Which of the store's five lookups a fill by hand aims at, set before the fork, which copies it. */
static int m8_site;

/* At the child's exit, the stab lookups its thread made: glimdd_lookup stops the run on the thread that looked up. */
static void
m8_at_exit(void)
{
    m8_shared[3] = glimdd_stab_count_lookups();
    m8_shared[4] = 1;
}

/*
 * The five lookups of the store, each the first one to meet a stab table full to its last bucket: the stores
 * whose cells the call will find come first, then m8_fill_rest, then the one call. Its lookups up to the
 * stop are counted (Debug): an unchecked lookup goes on to the next checked one, the root's, or out of the
 * call, so that the count, or the exit status, differs from the lookup that met the full table.
 */
static int
m8_fill_site(const session_t *S)
{
    const glimdd_frame_t fr = glimdd_scratch_open();
    glimdd_xel_t f[2];
    for (uint32_t i = 0; i < 2; i++) {
        f[i] = xel_alloc(0);
        if (S->x) glimdd_xmask_flip(&f[i].x, 5 + i);
    }
    uint64_t h = 0;
    if (m8_site == 1) (void)m8_pair(0, 0, 2, 3, 0, NULL);
    if (m8_site == 2) (void)m8_pair(0, 0, 2, 3, 1, &f[0]);
    if (m8_site >= 3) h = m8_pair(10, 10, 12, 13, 0, NULL);
    m8_fill_rest();
    m8_shared[1] = 1;
    if (atexit(m8_at_exit) != 0) _exit(2);
    m8_shared[2] = glimdd_stab_count_lookups();
    switch (m8_site) {
    case 0: /* every cell new: the first lookup is the L list's last cell */
        (void)m8_pair(0, 5, 6, 7, 0, NULL);
        break;
    case 1: /* the last row's cell found, the first row's new */
        (void)m8_pair(0, 1, 2, 3, 0, NULL);
        break;
    case 2: /* both rows' cells found, the fibre's new */
        (void)m8_pair(0, 0, 2, 3, 1, &f[1]);
        break;
    case 3: /* both rows' cells found at another level: the root new */
        (void)m8_pair(9, 10, 12, 13, 0, NULL);
        break;
    default: /* relevel's root */
        (void)glimdd_stab_relevel(h, 9);
        break;
    }
    fprintf(stderr, "the call went on\n");
    glimdd_scratch_close(fr);
    return 0;
}

static void
m8_child(const void *arg)
{
    (void)session_run((const session_t *)arg);
}

/* <used> of the child's message: between least and most, and of 4096 buckets. */
static int
m8_numbers(uint64_t least, uint64_t most, const char *what)
{
    const char *const s = strstr(child_out, "table is full (");
    unsigned long long used = 0, of = 0;
    test_assert(s != NULL && sscanf(s, "table is full (%llu of %llu buckets used)", &used, &of) == 2);
    if (used < least || used > most || of != 4096) {
        fprintf(stderr, "%s: wanted %" PRIu64 " to %" PRIu64 " of 4096 buckets used; it said:\n%s\n", what, least, most, child_out);
        return 1;
    }
    return 0;
}

/*
 * Design 5.3 M8, as L9 does it: a stab table of 4096 buckets, filled in a child process, which must end
 * with exit status 1 and "sylvan: glimdd stab table is full" (4.1) within 4096 new cells; an unchecked 0
 * goes on, and the child ends with 0. Filled three ways, so that the lookup that meets it is a list cell's
 * or a root's of intern, relevel's, or intern's root alone; <used> is 2 reserved buckets and the cells the
 * fill made.
 */
static int
m8_full_table(void)
{
    const double t0 = now_seconds();
    m8_shared = (volatile uint64_t *)mmap(NULL, 4096, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANON, -1, 0);
    test_assert(m8_shared != (volatile uint64_t *)MAP_FAILED);
    const char *const full = "sylvan: glimdd stab table is full (";
    int (*const fills[3])(const session_t *) = { m8_fill_stores, m8_fill_relevel, m8_fill_levels };
    const char *const what[3] = { "M8, distinct stores", "M8, relevel alone", "M8, intern of known lists at new levels" };
    uint64_t made_by[3] = { 0, 0, 0 };
    for (int i = 0; i < 3; i++) {
        session_t S = session_of(64, 0, 2, false, false, fills[i]);
        S.stab = 4096;
        m8_shared[0] = 0;
        m8_shared[1] = 0;
        if (arena_child(m8_child, &S, 1, full, what[i])) return 1;
        const uint64_t made = m8_shared[0];
        if (i == 0) {
            test_assert(made > 0 && made < 4096);
            if (m8_numbers(2 + 2 * made, 3 + 2 * made, what[i])) return 1;
        } else {
            test_assert(m8_shared[1] == 1 && made < (uint64_t)M8_LEVEL * M8_STORES);
            if (m8_numbers(2 + 2 * M8_STORES + made, 2 + 2 * M8_STORES + made, what[i])) return 1;
        }
        made_by[i] = made;
    }

    /* Each lookup of the store the first to meet a table full to its last bucket; with X for the fibre list's. */
    static const char *const site[5] = { "an L list's cell", "an L list's cell after a cell found",
                                         "a fibre list's cell after the L list's cells found",
                                         "a store's root after both lists' cells found", "relevel's root" };
#ifndef NDEBUG
    static const uint64_t site_lookup[5] = { 1, 2, 3, 3, 1 };
#endif
    for (int i = 0; i < 5; i++) {
        session_t S = session_of(64, 0, 2, i == 2, false, m8_fill_site);
        S.stab = 4096;
        m8_site = i;
        for (int j = 0; j < 5; j++) m8_shared[j] = 0;
        char what_site[160];
        snprintf(what_site, sizeof(what_site), "M8 by hand, %s", site[i]);
        if (arena_child(m8_child, &S, 1, "sylvan: glimdd stab table is full (4096 of 4096 buckets used)", what_site)) return 1;
        test_assert(m8_shared[1] == 1);
#ifndef NDEBUG
        if (m8_shared[4] != 1 || m8_shared[3] - m8_shared[2] != site_lookup[i]) {
            fprintf(stderr, "%s: the run stopped at stab lookup %" PRIu64 " of the call (exit handler %s), wanted lookup %" PRIu64 "\n",
                    what_site, m8_shared[3] - m8_shared[2], m8_shared[4] == 1 ? "ran" : "did not run", site_lookup[i]);
            return 1;
        }
#endif
    }
    test_assert(munmap((void *)m8_shared, 4096) == 0);
    m8_shared = NULL;
#ifndef NDEBUG
    const char *const at = ", each at its own lookup by the counter";
#else
    const char *const at = " (at which lookup, the counter says in Debug)";
#endif
    printf("M8: a stab table of 4096 buckets, filled in 3 forked children, each stopped naming it: after %" PRIu64
           " stores; after %d stores and %" PRIu64 " relevels; after %d stores and %" PRIu64 " roots of known lists; "
           "and 5 children filled by hand to the last bucket, stopped at an L list's cell (twice), a fibre list's cell, a "
           "store's root and relevel's root%s [%.2f s]\n",
           made_by[0], M8_STORES, made_by[1], M8_STORES, made_by[2], at, now_seconds() - t0);
    return 0;
}

/* --- M5: what stops a run, and the Debug recomputation of intern's data, in forked children ------- */

/* Which case a child runs, set before the fork, which copies it. */
static int child_case;

typedef struct {
    const char *what;
    uint32_t k, q;
    bool x, dual;           /* the session: n = 4 (66 for the last stop case), k, q, X, dual storage */
    const char *text;       /* what the child must say */
} child_case_t;

#define STOP_OUTSIDE "sylvan: glimdd: a stored row has a digit outside the column map at level "
#define STOP_XBIT "sylvan: glimdd: a stored row has an X bit outside the qubits of level "
#define STOP_SMALL "sylvan: glimdd: a matrix of "

/*
 * D70, D71: a caller's error that would write past a block, or make a handle that does not name its group,
 * stops the run with a message in every build. A store relevelled past the qubits of its rows or fibres
 * stops where it is loaded: rows, fibres' digits and fibres' X bits, through load, coset_min and contains
 * (D71). A map without one of a row's sets; a matrix too small for the rows; a dual's L projected onto a
 * map without its sets or of too few columns; relevel of a dual handle, or to a level past n.
 */
static const child_case_t stop_cases[] = {
    { "load on an explicit map without one of a row's sets", 0, 4, false, false, STOP_OUTSIDE "0\n" },
    { "load_primal on that map", 0, 4, false, false, STOP_OUTSIDE "0\n" },
    { "a row on {0} relevelled from level 0 to 1 and loaded there", 0, 4, false, false, STOP_OUTSIDE "1\n" },
    { "a row on {0} relevelled from level 0 to 2 and loaded there", 0, 4, false, false, STOP_OUTSIDE "2\n" },
    { "a fibre with a digit on {0} and X on qubit 3 relevelled from level 0 to 1 and loaded there", 0, 4, true, false,
      STOP_OUTSIDE "1\n" },
    { "a fibre with X on qubit 0 alone relevelled from level 0 to 1 and loaded there", 0, 4, true, false, STOP_XBIT "1\n" },
    { "a fibre with X on qubit 0 and a digit on {0} relevelled from level 0 to 1 and loaded there", 0, 4, true, false,
      STOP_XBIT "1\n" },
    { "a fibre with a digit on {0} and X on qubit 3 relevelled from level 0 to 2 and loaded there", 0, 4, true, false,
      STOP_OUTSIDE "2\n" },
    { "coset_min at level 1 of that fibre's store relevelled to 1", 0, 4, true, false, STOP_OUTSIDE "1\n" },
    { "contains at level 1 of that fibre's store relevelled to 1", 0, 4, true, false, STOP_OUTSIDE "1\n" },
    { "load of 3 rows into a matrix of 2", 0, 4, false, false, STOP_SMALL "2 rows cannot take the 3 rows of a stabiliser\n" },
    { "load_primal of 3 rows into a matrix of 2", 0, 4, false, false,
      STOP_SMALL "2 rows cannot take the 3 rows of a stabiliser\n" },
    { "load_primal of a dual handle into a matrix of fewer rows than its columns", 0, 2, false, true,
      STOP_SMALL "2 rows cannot take the 5 rows of a stabiliser\n" },
    { "load_primal of a dual handle onto an explicit map without one of L's sets", 0, 2, false, true, STOP_OUTSIDE "0\n" },
    { "load_primal of a dual handle onto an explicit map of no set", 0, 2, false, true,
      STOP_SMALL "1 rows cannot take the 3 rows of a stabiliser\n" },
    { "relevel of a dual handle", 0, 2, false, true, "sylvan: glimdd: relevel of a dual stabiliser handle" },
    { "relevel to level 5 in a session of 4 qubits", 0, 4, false, false, "sylvan: glimdd: level 5 in a session of 4 qubits\n" },
    /* Cases 2 and 4 at k = 1, where the column a codec would give {0} at level 1 lies inside the level's columns. */
    { "at k = 1, a row on {0} relevelled from level 0 to 1 and loaded there", 1, 4, false, false, STOP_OUTSIDE "1\n" },
    { "at k = 1, a fibre with a digit on {0} and X on qubit 3 relevelled from level 0 to 1 and loaded there", 1, 4, true,
      false, STOP_OUTSIDE "1\n" },
    /* W >= 2 only: n = 66, an X bit in word 1 below the level. */
    { "a fibre with X on qubit 64 alone relevelled from level 64 to 65 and loaded there", 0, 4, true, false, STOP_XBIT "65\n" },
};
#define STOP_K1 17
#define STOP_WIDE 19

/* The store at a level of k = 0 of the rows e_{a} for the first nrows qubits given (unit pivots: a Howell form), and t fibres. */
static uint64_t
unit_store(uint32_t level, const uint32_t *qubits, uint32_t nrows, uint32_t t, const glimdd_xel_t *fib)
{
    const uint32_t M1 = glimdd_level_M(level) + 1;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_mat_t A = glimdd_mat_alloc(nrows + M1, M1);
    for (uint32_t i = 0; i < nrows; i++) glimdd_mat_row(&A, i)[col1(level, qubits[i])] = 1;
    A.nrows = nrows;
    (void)glimdd_howell(&glimdd_session.Z, &A);
    const uint64_t h = glimdd_stab_intern(level, GLIMDD_CMAP_FULL, &A, t, fib);
    glimdd_scratch_close(f);
    return h;
}

/* The call of stop case child_case, which must not return; if it does, the child says so and ends with 0. */
static int
stop_session(const session_t *S)
{
    (void)S;
    static const uint32_t qubits[3] = { 0, 1, 2 };
    /* The cases at k = 1 run the code of cases 2 and 4. */
    const int c = child_case == STOP_K1 ? 2 : child_case == STOP_K1 + 1 ? 4 : child_case;
    const glimdd_frame_t f = glimdd_scratch_open();
    const uint32_t M1 = glimdd_level_M(0) + 1;
    uint32_t t = 0;
    glimdd_xel_t *fb = NULL;
    if (c <= 1) {
        /* One row, the digit 1 on {1} and on {2}, read on the map of {1} alone. */
        glimdd_mat_t A = glimdd_mat_alloc(1 + M1, M1);
        glimdd_mat_row(&A, 0)[col1(0, 1)] = 1;
        glimdd_mat_row(&A, 0)[col1(0, 2)] = 1;
        A.nrows = 1;
        (void)glimdd_howell(&glimdd_session.Z, &A);
        const uint64_t h = glimdd_stab_intern(0, GLIMDD_CMAP_FULL, &A, 0, NULL);
        const uint64_t ok[1] = { okey1(1) };
        const glimdd_cmap_t map = { 1, ok };
        glimdd_mat_t B = glimdd_mat_alloc(2, 2);
        if (c == 0) glimdd_stab_load(h, 0, &map, &B, &t, &fb);
        else glimdd_stab_load_primal(h, 0, &map, &B);
    } else if (c <= 3) {
        const uint32_t to = (uint32_t)c - 1, N1 = glimdd_level_M(to) + 1;
        const uint64_t h = glimdd_stab_relevel(unit_store(0, qubits, 1, 0, NULL), to);
        glimdd_mat_t B = glimdd_mat_alloc(N1, N1);
        glimdd_stab_load(h, to, GLIMDD_CMAP_FULL, &B, &t, &fb);
    } else if (c <= 9) {
        /* One fibre at level 0, as the case says, and no L row. */
        glimdd_xel_t e = xel_alloc(0);
        glimdd_xmask_flip(&e.x, c == 5 || c == 6 ? 0 : 3);
        if (c != 5) e.d[col1(0, 0)] = 1;
        const uint32_t to = c == 7 ? 2 : 1, N1 = glimdd_level_M(to) + 1;
        const uint64_t h = glimdd_stab_relevel(unit_store(0, qubits, 0, 1, &e), to);
        glimdd_xel_t g = xel_alloc(to);
        glimdd_mat_t B = glimdd_mat_alloc(N1, N1);
        if (c == 8) glimdd_coset_min(to, h, &g);
        else if (c == 9) (void)glimdd_stab_contains(h, &g);
        else glimdd_stab_load(h, to, GLIMDD_CMAP_FULL, &B, &t, &fb);
    } else if (c <= 11) {
        const uint64_t h = unit_store(0, qubits, 3, 0, NULL);
        glimdd_mat_t B = glimdd_mat_alloc(2, M1);
        if (c == 10) glimdd_stab_load(h, 0, GLIMDD_CMAP_FULL, &B, &t, &fb);
        else glimdd_stab_load_primal(h, 0, GLIMDD_CMAP_FULL, &B);
    } else if (c <= 15) {
        /* L on {0}, {1}, {2} at level 0 of q = 2: 2 len(L) = 6 > 5, so with dual storage on the store holds E. */
        const uint64_t h = unit_store(0, qubits, 3, 0, NULL);
        test_assert(glimdd_stab_is_dual(h));
        if (c == 12) {
            glimdd_mat_t B = glimdd_mat_alloc(2, M1);
            glimdd_stab_load_primal(h, 0, GLIMDD_CMAP_FULL, &B);
        } else if (c == 13) {
            uint64_t ok[2] = { okey1(1), okey1(0) };
            const glimdd_cmap_t map = { glimdd_cmap_sort(2, ok), ok };
            glimdd_mat_t B = glimdd_mat_alloc(3, 3);
            glimdd_stab_load_primal(h, 0, &map, &B);
        } else if (c == 14) {
            const glimdd_cmap_t map = { 0, NULL };
            glimdd_mat_t B = glimdd_mat_alloc(1, 1);
            glimdd_stab_load_primal(h, 0, &map, &B);
        } else {
            (void)glimdd_stab_relevel(h, 1);
        }
    } else if (c < STOP_WIDE) {
        (void)glimdd_stab_relevel(unit_store(0, qubits, 1, 0, NULL), 5);
    } else {
#if LIMDD_PAULI_WORDS >= 2
        /* At level 64 of 66 qubits, X on qubit 64: bit 0 of word 1, outside Q_65. */
        glimdd_xel_t e = xel_alloc(64);
        glimdd_xmask_flip(&e.x, 64);
        const uint32_t N1 = glimdd_level_M(65) + 1;
        const uint64_t h = glimdd_stab_relevel(unit_store(64, qubits, 0, 1, &e), 65);
        glimdd_mat_t B = glimdd_mat_alloc(N1, N1);
        glimdd_stab_load(h, 65, GLIMDD_CMAP_FULL, &B, &t, &fb);
#endif
    }
    fprintf(stderr, "the call went on\n");
    glimdd_scratch_close(f);
    return 0;
}

/*
 * More stops of D70, D73, D74, D95 and D96, each at an edge the cases above miss (D101): handle 1 relevelled
 * past n, which comes before handle 1's own return; a dual handle's L into a matrix of exactly one row too
 * few; a row whose set lies between two sets of an explicit map; a fibre whose X word lies wholly below the
 * level (the level n at W=1, word 0 below level 65 at W >= 2); a relevel up to a level where the rule of
 * design 3.3 says dual, after one up to a level where it does not, which must give what intern gives there;
 * intern's dual path on a map holding a set outside the level, which Debug's map_ok assert stops first; and,
 * in Release, a store of exactly 2^24 rows, which Debug's recomputation of intern's data stops first.
 */
typedef struct {
    const char *what;
    uint32_t n, k, q;
    bool x, dual;           /* the session */
    uint32_t words;         /* the least LIMDD_PAULI_WORDS that has the case */
    bool release;           /* run in Release only */
    const char *text;       /* what the child must say, with exit status 1 */
    const char *debug_text; /* not NULL: a Debug build aborts first, in the assert of this expression (status 3) */
} edge_case_t;

#define STOP_RELEVEL_UP "sylvan: glimdd: relevel of a primal stabiliser handle to level "
#define STOP_MAP_LEVEL "sylvan: glimdd: a column map at level "

static const edge_case_t edge_cases[] = {
    { "relevel of handle 1 to level 5 in a session of 4 qubits", 4, 0, 4, false, false, 1, false,
      "sylvan: glimdd: level 5 in a session of 4 qubits\n", NULL },
    { "load_primal of a dual handle of the whole space into a matrix of 4 rows, its columns less one", 4, 0, 2, false, true, 1,
      false, STOP_SMALL "4 rows cannot take the 5 rows of a stabiliser\n", NULL },
    { "load of a row on {1} onto the explicit map of {0} and {2}", 4, 0, 2, false, false, 1, false, STOP_OUTSIDE "0\n", NULL },
    { "load_primal of a row on {1} onto the explicit map of {0} and {2}", 4, 0, 2, false, false, 1, false, STOP_OUTSIDE "0\n",
      NULL },
    { "a fibre with X on qubit 3 alone relevelled from level 0 to level 4 of 4 qubits and loaded there", 4, 0, 4, true, false, 1,
      false, STOP_XBIT "4\n", NULL },
    { "a fibre with X on qubit 3 alone relevelled from level 0 to level 65 of 66 qubits and loaded there", 66, 0, 4, true, false, 2,
      false, STOP_XBIT "65\n", NULL },
    { "a primal store of {2} and {3} at level 0 relevelled to 1, as intern gives there, then to 2, where the rule says dual", 4, 0, 2,
      false, true, 1, false, STOP_RELEVEL_UP "2, where dual storage keeps its group as E\n", NULL },
    { "intern on the dual path at level 1 with the explicit map of {0} and {1}", 4, 0, 2, false, true, 1, false,
      STOP_MAP_LEVEL "1 holds a set that has no column at that level\n", "map_ok(map, level)" },
    { "intern of 2^24 rows of the phase alone, on the map of no set", 4, 0, 2, false, false, 1, true,
      "sylvan: glimdd: a stabiliser of 16777216 rows; a root cell holds fewer than 2^24\n", NULL },
};

/* The call of edge case child_case, which must not return; if it does, the child says so and ends with 0. */
static int
edge_session(const session_t *S)
{
#ifndef NDEBUG
    signal(SIGABRT, arena_on_abort);
#endif
    static const uint32_t on0[1] = { 0 }, on1[1] = { 1 }, on23[2] = { 2, 3 };
    const glimdd_frame_t f = glimdd_scratch_open();
    uint32_t t = 0;
    glimdd_xel_t *fb = NULL;
    switch (child_case) {
    case 0:
        (void)glimdd_stab_relevel(GLIMDD_STAB_TRIVIAL, 5);
        break;
    case 1: {
        /* L the whole space, the phase column too: 2 len(L) = 10 > 5, so the store holds E, of no row. */
        const uint32_t M1 = glimdd_level_M(0) + 1;
        glimdd_mat_t A = glimdd_mat_alloc(2 * M1, M1);
        for (uint32_t i = 0; i < M1; i++) glimdd_mat_row(&A, i)[i] = 1;
        A.nrows = M1;
        glimdd_mat_find_pivots(&A);
        const uint64_t h = glimdd_stab_intern(0, GLIMDD_CMAP_FULL, &A, 0, NULL);
        test_assert(glimdd_stab_is_dual(h) && glimdd_stab_nrows(h) == 0);
        glimdd_mat_t B = glimdd_mat_alloc(M1 - 1, M1);
        glimdd_stab_load_primal(h, 0, GLIMDD_CMAP_FULL, &B);
        break;
    }
    case 2:
    case 3: {
        /* okey({1}) lies between okey({0}) and okey({2}): the map's search ends inside it, on {2}. */
        const uint64_t h = unit_store(0, on1, 1, 0, NULL);
        uint64_t ok[2] = { okey1(2), okey1(0) };
        const glimdd_cmap_t map = { glimdd_cmap_sort(2, ok), ok };
        glimdd_mat_t B = glimdd_mat_alloc(3, 3);
        if (child_case == 2) glimdd_stab_load(h, 0, &map, &B, &t, &fb);
        else glimdd_stab_load_primal(h, 0, &map, &B);
        break;
    }
    case 4:
    case 5: {
        const uint32_t to = S->n == 4 ? 4 : 65, N1 = glimdd_level_M(to) + 1;
        glimdd_xel_t e = xel_alloc(0);
        glimdd_xmask_flip(&e.x, 3);
        const uint64_t h = glimdd_stab_relevel(unit_store(0, on0, 0, 1, &e), to);
        glimdd_mat_t B = glimdd_mat_alloc(N1, N1);
        glimdd_stab_load(h, to, GLIMDD_CMAP_FULL, &B, &t, &fb);
        break;
    }
    case 6: {
        /* q = 2, len(L) = 2: primal at level 0 (4 <= 5) and 1 (4 <= 4), dual at level 2 (4 > 3). */
        const uint64_t h = unit_store(0, on23, 2, 0, NULL);
        test_assert(!glimdd_stab_is_dual(h));
        test_assert(glimdd_stab_relevel(h, 1) == unit_store(1, on23, 2, 0, NULL));
        (void)glimdd_stab_relevel(h, 2);
        break;
    }
    case 7: {
        /* {0} is outside Q_1; L the identity on the map's three columns, 2 len(L) = 6 > 4, so intern takes the dual path. */
        uint64_t ok[2] = { okey1(1), okey1(0) };
        const glimdd_cmap_t map = { glimdd_cmap_sort(2, ok), ok };
        glimdd_mat_t L = glimdd_mat_alloc(6, 3);
        for (uint32_t i = 0; i < 3; i++) glimdd_mat_row(&L, i)[i] = 1;
        L.nrows = 3;
        glimdd_mat_find_pivots(&L);
        (void)glimdd_stab_intern(1, &map, &L, 0, NULL);
        break;
    }
    default: {
        const glimdd_cmap_t map = { 0, NULL };
        glimdd_mat_t L = glimdd_mat_alloc(UINT32_C(1) << 24, 1);
        for (uint32_t i = 0; i < L.cap; i++) glimdd_mat_row(&L, i)[0] = 1;
        L.nrows = L.cap;
        glimdd_mat_find_pivots(&L);
        (void)glimdd_stab_intern(0, &map, &L, 0, NULL);
        break;
    }
    }
    fprintf(stderr, "the call went on\n");
    glimdd_scratch_close(f);
    return 0;
}

static int
m5_stops(void)
{
    const double t0 = now_seconds();
    const size_t n = sizeof(stop_cases) / sizeof(stop_cases[0]);
    _Static_assert(sizeof(stop_cases) / sizeof(stop_cases[0]) == STOP_WIDE + 1, "the wide case is the last");
    size_t ran = 0;
    for (size_t i = 0; i < n; i++) {
        const child_case_t *C = &stop_cases[i];
        if (i == STOP_WIDE && LIMDD_PAULI_WORDS < 2) continue;
        const session_t S = session_of(i == STOP_WIDE ? 66 : 4, C->k, C->q, C->x, C->dual, stop_session);
        child_case = (int)i;
        char what[200];
        snprintf(what, sizeof(what), "M5 stop %zu, %s", i, C->what);
        if (arena_child(m8_child, &S, 1, C->text, what)) return 1;
        ran++;
    }
    size_t edges = 0, debug_asserts = 0, release_only = 0;
    for (size_t i = 0; i < sizeof(edge_cases) / sizeof(edge_cases[0]); i++) {
        const edge_case_t *C = &edge_cases[i];
        if (LIMDD_PAULI_WORDS < C->words) continue;
        int status = 1;
        const char *text = C->text;
#ifndef NDEBUG
        if (C->release) {
            release_only++;
            continue;
        }
        if (C->debug_text != NULL) {
            status = 3;
            text = C->debug_text;
            debug_asserts++;
        }
#endif
        const session_t S = session_of(C->n, C->k, C->q, C->x, C->dual, edge_session);
        child_case = (int)i;
        char what[200];
        snprintf(what, sizeof(what), "M5 edge stop %zu, %s", i, C->what);
        if (arena_child(m8_child, &S, status, text, what)) return 1;
        edges++;
    }
    printf("M5 stops (D70, D71, D95, D96): %zu cases in forked children, each stopped with its message, and %zu at the edges "
           "(D101), %zu of them by a Debug assert first, %zu Release's alone [%.2f s]\n", ran, edges, debug_asserts, release_only,
           now_seconds() - t0);
    return 0;
}

#ifndef NDEBUG
/*
 * Design 3.4: intern takes its data canonical, and a Debug build recomputes it and asserts. Each case breaks
 * one property, at level 1 of n = 4, k = 0, q = 4 with X, so that its own assert of data_check fires; the
 * last breaks the Howell form of intern_dual's E (no X, dual storage on, q = 2), which intern_dual asserts.
 */
static const child_case_t misuse_cases[] = {
    { "a fibre that L lowers: the digit 1 on {1}, which L's row clears", 0, 4, true, false, "xel_eq(&e, &fib[i])" },
    { "a fibre whose phase L lowers", 0, 4, true, false, "xel_eq(&e, &fib[i])" },
    { "two fibres in descending pivot order", 0, 4, true, false, "lead > glimdd_xmask_lead(&fib[i - 1].x)" },
    { "two fibres not reduced: the first holds the second's pivot", 0, 4, true, false, "!glimdd_xmask_has(&fib[j].x, lead)" },
    { "L's rows out of order", 0, 4, true, false, "form_ok(L)" },
    { "L's pivot wrong", 0, 4, true, false, "form_ok(L)" },
    { "a fibre with no X-part", 0, 4, true, false, "fib[i].level == level" },
    { "a fibre at another level", 0, 4, true, false, "fib[i].level == level" },
    { "intern_dual of an E that is no Howell form", 0, 2, false, true, "form_ok(E)" },
};

/* The intern of misuse case child_case, which must abort in its assert; if it returns, the child says so and ends with 0. */
static int
misuse_session(const session_t *S)
{
    (void)S;
    signal(SIGABRT, arena_on_abort);
    const int c = child_case;
    const glimdd_frame_t f = glimdd_scratch_open();
    if (c == 8) {
        /* The phase row before the row of {0}: rows out of order, pivots as they stand. */
        const uint32_t M1 = glimdd_level_M(0) + 1;
        glimdd_mat_t E = glimdd_mat_alloc(2, M1);
        glimdd_mat_row(&E, 0)[M1 - 1] = 1;
        glimdd_mat_row(&E, 1)[col1(0, 0)] = 1;
        E.nrows = 2;
        E.piv[0] = M1 - 1;
        E.piv[1] = col1(0, 0);
        (void)glimdd_stab_intern_dual(0, &E);
    } else {
        const uint32_t l = 1, M1 = glimdd_level_M(l) + 1, c1 = col1(l, 1);
        glimdd_mat_t L = glimdd_mat_alloc(2 + M1, M1);
        glimdd_xel_t fib[2];
        uint32_t t = 0;
        if (c == 0 || c == 5) {
            glimdd_mat_row(&L, 0)[c1] = 1;      /* L = <D(the digit 1 on {1})> */
            L.nrows = 1;
        } else if (c == 1) {
            glimdd_mat_row(&L, 0)[M1 - 1] = 1;  /* the phase row */
            L.nrows = 1;
        } else if (c == 4) {
            glimdd_mat_row(&L, 0)[M1 - 1] = 1;
            glimdd_mat_row(&L, 1)[c1] = 1;
            L.nrows = 2;
        }
        glimdd_mat_find_pivots(&L);
        if (c == 5) L.piv[0] = c1 + 1;
        fib[0] = xel_alloc(c == 7 ? l + 1 : l);
        fib[1] = xel_alloc(l);
        if (c != 6) glimdd_xmask_flip(&fib[0].x, c == 2 ? 3 : 2);
        if (c == 0) fib[0].d[c1] = 1;
        if (c == 1) fib[0].p = 2;
        if (c == 6) fib[0].p = 1;
        if (c == 2) glimdd_xmask_flip(&fib[1].x, 2);
        if (c == 3) {
            glimdd_xmask_flip(&fib[0].x, 3);
            glimdd_xmask_flip(&fib[1].x, 3);
        }
        if (c <= 3 || c >= 6) t = c == 2 || c == 3 ? 2 : 1;
        (void)glimdd_stab_intern(l, GLIMDD_CMAP_FULL, &L, t, fib);
    }
    fprintf(stderr, "intern took it\n");
    glimdd_scratch_close(f);
    return 0;
}

static int
m5_misuses(void)
{
    const double t0 = now_seconds();
    const size_t n = sizeof(misuse_cases) / sizeof(misuse_cases[0]);
    for (size_t i = 0; i < n; i++) {
        const child_case_t *C = &misuse_cases[i];
        const session_t S = session_of(4, C->k, C->q, C->x, C->dual, misuse_session);
        child_case = (int)i;
        char what[200];
        snprintf(what, sizeof(what), "M5 misuse %zu, %s", i, C->what);
        if (arena_child(m8_child, &S, 3, C->text, what)) return 1;
        const char *const fn = i + 1 == n ? "glimdd_stab_intern_dual" : "data_check";
        if (strstr(child_out, fn) == NULL) {
            fprintf(stderr, "%s: the assert that fired is not %s's; it said:\n%s\n", what, fn, child_out);
            return 1;
        }
    }
    printf("M5 misuses (design 3.4): %zu kinds of data that intern takes canonical, each stopped by its assert of the "
           "Debug recomputation, in forked children [%.2f s]\n", n, now_seconds() - t0);
    return 0;
}
#endif

static int
m3_mat_alloc(void)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    static const uint32_t widths[][2] = {
        { 0, 0 }, { 1, 8 }, { 7, 8 }, { 8, 8 }, { 9, 16 }, { 64, 64 }, { 65, 72 },
    };
    for (size_t i = 0; i < sizeof(widths) / sizeof(widths[0]); i++) {
        const glimdd_mat_t A = glimdd_mat_alloc(5, widths[i][0]);
        test_assert(A.ncols == widths[i][0] && A.stride == widths[i][1] && A.cap == 5 && A.nrows == 0);
        test_assert(((uintptr_t)A.e & 15) == 0);
        for (uint32_t r = 0; r < 5; r++) {
            test_assert(A.piv[r] == GLIMDD_NOPIV);
            test_assert(glimdd_mat_row(&A, r) == A.e + (size_t)r * A.stride);
            for (uint32_t j = 0; j < A.stride; j++) test_assert(glimdd_mat_row(&A, r)[j] == 0);
        }
    }
    const glimdd_mat_t none = glimdd_mat_alloc(0, 0);
    test_assert(none.cap == 0 && none.nrows == 0);

    /* The pivots of a matrix whose rows came from elsewhere. */
    glimdd_mat_t B = glimdd_mat_alloc(3, 3);
    B.nrows = 3;
    glimdd_mat_row(&B, 0)[1] = 2;
    glimdd_mat_row(&B, 0)[2] = 3;
    glimdd_mat_row(&B, 2)[2] = 1;
    glimdd_mat_find_pivots(&B);
    test_assert(B.piv[0] == 1 && B.piv[1] == GLIMDD_NOPIV && B.piv[2] == 2);
    B.piv[1] = 0;
    glimdd_mat_find_pivots(&B);
    test_assert(B.piv[1] == GLIMDD_NOPIV);

    /* A form says nothing of the rows it no longer has. */
    glimdd_zn_t Z;
    zn_init(&Z, 7);
    glimdd_mat_t C = glimdd_mat_alloc(5, 2);
    C.nrows = 2;
    glimdd_mat_row(&C, 0)[0] = 1;
    glimdd_mat_row(&C, 1)[0] = 2;
    for (uint32_t i = 0; i < C.cap; i++) C.piv[i] = 0;
    test_assert(glimdd_howell(&Z, &C) == 1);
    if (own_form(7, &C)) return 1;

    /* Sizes saturate where 65536^4 = 2^64 does not fit; lengths are exact at any size. */
    zn_init(&Z, 65536);
    for (uint32_t w = 1; w <= 5; w++) {
        glimdd_mat_t I = glimdd_mat_alloc(2 * w, w);
        for (uint32_t i = 0; i < w; i++) glimdd_mat_row(&I, i)[i] = 1;
        I.nrows = w;
        test_assert(rank_ok(glimdd_howell(&Z, &I), &I));
        test_assert(I.nrows == w);
        test_assert(glimdd_hsize(&Z, &I) == (w < 4 ? UINT64_C(1) << (16 * w) : UINT64_MAX));
        test_assert(glimdd_hlength(&Z, &I) == 16 * (uint64_t)w);
    }
    FRAME_CLOSE(f);
    return 0;
}

/* The parts of one engine, up to <max_total> codes in the enumeration; no frame stays open. */
static int
engine_parts(const engine_t *E, uint32_t max_total)
{
    if (test_part("m2") && m2_fixtures(E, false)) return 1;
    test_assert(glimdd_scratch_depth() == 0);
    if (test_part("m3") && m3_enumeration(E, false, max_total)) return 1;
    test_assert(glimdd_scratch_depth() == 0);
    if (test_part("m3w") && m3w_wide(E, false)) return 1;
    test_assert(glimdd_scratch_depth() == 0);
    if (test_part("m4") && m4_paths(E)) return 1;
    test_assert(glimdd_scratch_depth() == 0);
    return 0;
}

/* Every part on every engine and on the driver's second row type, off a worker. */
static int
howell_parts(void)
{
    const char *seed = getenv("GLIMDD_TEST_SEED"), *scale = getenv("GLIMDD_TEST_SCALE");
    if (seed != NULL) test_seed = strtoull(seed, NULL, 10);
    if (scale != NULL) test_scale = (uint32_t)strtoul(scale, NULL, 10);
    test_parts = getenv("GLIMDD_TEST_PARTS");
    test_assert(test_scale >= 1);
    printf("seed %" PRIu64 ", scale %u, parts %s\n", test_seed, test_scale,
           test_parts == NULL ? "all" : test_parts);
    const char *workers = getenv("GLIMDD_TEST_WORKERS");
    if (workers != NULL) {
        const unsigned long w = strtoul(workers, NULL, 10);
        if (w < 1 || w > 8) {
            fprintf(stderr, "GLIMDD_TEST_WORKERS takes 1 to 8 workers, not %s\n", workers);
            return 1;
        }
        test_workers = (unsigned)w;
    }
    printf("Sessions on %u Lace worker(s), M6's marks and M7's concurrency part on %d\n", test_workers, M7_LEAVES);

    if (test_part("m3") && m3_mat_alloc()) return 1;
    if (test_part("m1") && m1_zn()) return 1;
    test_assert(glimdd_howell_nengines >= 1);
    if (first_engine_accepts()) return 1;
    for (uint32_t i = 0; i < glimdd_howell_nengines; i++)
        if (engine_parts(&glimdd_howell_engines[i], CELL_CODES)) return 1;
    /* The enumeration's larger cells take most of its time and try the driver no further. */
    if (engine_parts(&apart_engine, 1u << 10)) return 1;
    glimdd_scratch_quit();
    return 0;
}

int
main(void)
{
    /* A line at a time, so that a log shows how far a run got, whatever stdout is. */
    setvbuf(stdout, NULL, _IOLBF, 0);
    /* The default limit, unless a child or arena_lines sets one. */
    unsetenv("GLIMDD_SCRATCH_MAX");

    if (m7_arena_stops()) return 1;
#ifndef NDEBUG
    if (m1_misuses()) return 1;
#endif

    /* Off a worker, with Lace not started. */
    if (m7_arena_off_worker()) return 1;
    if (arena_padded_blocks()) return 1;
    if (howell_parts()) return 1;

    /* The stab table, in sessions, each from Lace's start to its stop; the forks of M8 and M5 first, as no Lace runs yet. */
    if (test_part("m8") && m8_full_table()) return 1;
    if (test_part("m5stops") && m5_stops()) return 1;
#ifndef NDEBUG
    if (test_part("m5misuse") && m5_misuses()) return 1;
#endif
    if (test_part("lcoset") && lcoset_records()) return 1;
    if (test_part("m5") && m5_sessions()) return 1;
    if (test_part("m6") && m6_collection()) return 1;
    if (test_part("m7") && m7_concurrency()) return 1;
    if (test_part("statics") && statics_watch()) return 1;
    test_assert(glimdd_scratch_depth() == 0);

    static const unsigned workers[] = { 8, 1 };
    for (unsigned i = 0; i < sizeof(workers) / sizeof(workers[0]); i++) {
        lace_start(workers[i], 0);
        const int res = RUN(m7_arena);
        /* Off a worker, with Lace running. */
        const int off = res != 0 || m7_arena_off_worker();
        lace_stop();
        if (off) return 1;
    }
    test_assert(glimdd_scratch_depth() == 0);
    return 0;
}
