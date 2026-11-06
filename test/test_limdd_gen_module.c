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
 * So far these parts run, and later steps of milestone M2 add the others:
 *   M1   Z_N against brute force and uint64 arithmetic with %;
 *   M2   the module, sumcap, kernel, solve and coset fixtures, byte for byte;
 *   M3   Howell forms against enumerated submodules;
 *   M3w  Howell forms at N near 2^16, by certificates that pin them;
 *   M4   the chain path and the xgcd path agree on prime powers;
 *   M7   the arena part, and no routine leaves a frame open.
 * The parts of M2 to M4 run on every engine, and on a second row type of the
 * driver, whose rows are not the matrix's lanes (design 1.5).
 * The arena part takes the arena (qsylvan_glimdd_scratch.h) as a black box:
 * how large a chunk is, it finds out by filling the chunk, since a chunk's
 * blocks stand at known distances and its own words lie between it and the next.
 */

#include <inttypes.h>
#include <signal.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#include <lace.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_howell.h"
#include "qsylvan_glimdd_scratch.h"

#include "limdd_gen_m2_fixtures.h"
#include "test_assert.h"

#if defined(__SANITIZE_ADDRESS__)
#define TEST_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define TEST_ASAN 1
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
 * Lace starts, so that the fork copies a single thread.
 */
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

    char out[4096];
    size_t len = 0;
    for (;;) {
        const ssize_t r = read(fd[0], out + len, sizeof(out) - 1 - len);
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
 * GLIMDD_TEST_SCALE (a factor on the random modules) go deeper, and GLIMDD_TEST_PARTS
 * (say "m3w,m4") runs some of the parts, to see what each one catches by itself.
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
 * right module: no zero rows, pivots strictly increasing and dividing N, entries above
 * a pivot p in [0, p), the Howell property ((N/p_i) h_i reduces to 0 by the later rows),
 * and piv[] as the entries say.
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

static int
m1_zn(void)
{
    const double t0 = now_seconds();
    if (m1_init_all()) return 1;
    if (m1_small()) return 1;

    int64_t s, t;
    test_assert(zn_xgcd(46368, 28657, &s, &t) == 1 && s == 10946 && t == -17711);
    test_assert(zn_xgcd(0, 0, &s, &t) == 0 && s == 1 && t == 0);

    uint64_t rng = test_seed ^ UINT64_C(0x4d31);
    for (size_t i = 0; i < LARGE_NS; i++)
        if (m1_large(large_Ns[i], &rng)) return 1;
    const size_t nv = sizeof(merge_vectors) / sizeof(merge_vectors[0]);
    for (size_t i = 0; i < nv; i++)
        if (m1_merge_vector(&merge_vectors[i])) return 1;

    printf("M1 Z_N: zn_init and zn_red at every N, all of it at N <= 64, %zu large N, %zu merge vectors"
           " [%.2f s]\n",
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
 * Every module, sumcap, kernel, solve and coset record, in its own frame. The 628 lcoset
 * records of design 5.3 are not here: they need fibre_min and coset_min, which come with
 * the module store of step S7, and they go in beside fx_coset then.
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
           "; the %d lcoset records come with fibre_min and coset_min [%.2f s]\n",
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

/* --- What a matrix is ------------------------------------------------------- */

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
    /* The default limit, unless a child or arena_lines sets one. */
    unsetenv("GLIMDD_SCRATCH_MAX");

    if (m7_arena_stops()) return 1;
#ifndef NDEBUG
    if (m1_misuses()) return 1;
#endif

    /* Off a worker, with Lace not started. */
    if (m7_arena_off_worker()) return 1;
    if (howell_parts()) return 1;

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
