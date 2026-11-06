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
 * The per-worker LIFO arena of qsylvan_glimdd_scratch.h. All state is behind
 * one thread-local pointer, in padded blocks written only by their owner; there
 * is no shared mutable state here at all, not even the limit, which each arena
 * reads for itself.
 */

#include <assert.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_scratch.h"

/*
 * A bump allocator looks like one big live block to AddressSanitizer, which
 * would then see neither a pointer kept past its frame nor an overrun into the
 * next block. So the arena tells it what is handed out, and only that is
 * addressable. And blocks must not touch: a matrix's lanes end where its piv[]
 * starts, so an overrun of one row would land in a live block. Under ASan an
 * offset in a chunk therefore counts SCRATCH_STRETCH bytes, which leaves after
 * every block a poisoned gap as long as the block. Sizes, the chunk rule and the
 * limit go by the offsets, so they are the same in every build; only the chunks'
 * allocations are larger. And the chunk's words get a poisoned gap after them.
 */
#if defined(__SANITIZE_ADDRESS__)
#define GLIMDD_SCRATCH_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define GLIMDD_SCRATCH_ASAN 1
#endif
#endif

#ifdef GLIMDD_SCRATCH_ASAN
#include <sanitizer/asan_interface.h>
#define SCRATCH_POISON(p, n)   __asan_poison_memory_region((p), (n))
#define SCRATCH_UNPOISON(p, n) __asan_unpoison_memory_region((p), (n))
#define SCRATCH_STRETCH        ((size_t)2)
#define SCRATCH_LEAD           ((size_t)112)    /* with the chunk's words, 128 */
#else
#define SCRATCH_POISON(p, n)   ((void)(p), (void)(n))
#define SCRATCH_UNPOISON(p, n) ((void)(p), (void)(n))
#define SCRATCH_STRETCH        ((size_t)1)
#define SCRATCH_LEAD           ((size_t)0)
#endif

#define SCRATCH_FIRST       ((size_t)1 << 16)   /* the first chunk's bytes */
#define SCRATCH_MAX_DEFAULT ((size_t)1 << 30)
/* A larger limit could wrap the sizes computed from it, stretched ones too. */
#define SCRATCH_MAX_MAX     (SIZE_MAX / 4)

#define SCRATCH_ROUND_DOWN(n) ((n) & ~(size_t)15)
#define SCRATCH_ROUND_UP(n)   SCRATCH_ROUND_DOWN((n) + 15)

typedef struct glimdd_chunk {
    struct glimdd_chunk *next;  /* the next chunk appended, or NULL */
    size_t cap;                 /* bytes of data, a multiple of 16 */
} glimdd_chunk_t;

/* The data follows the chunk's two words, at a 16-byte boundary; a chunk itself
 * is aligned to SYLVAN_SHARING_PAD. */
#define SCRATCH_HEAD (SCRATCH_ROUND_UP(sizeof(glimdd_chunk_t)) + SCRATCH_LEAD)

static inline char *
chunk_data(glimdd_chunk_t *c)
{
    return (char *)c + SCRATCH_HEAD;
}

/* What sylvan_alloc_padded allocates for a chunk of <cap> bytes of data: it rounds
 * the size up to a multiple of SYLVAN_SHARING_PAD (sylvan_platform.h). */
static inline size_t
chunk_bytes(size_t cap)
{
    const size_t pad = SYLVAN_SHARING_PAD;
    return (SCRATCH_HEAD + SCRATCH_STRETCH * cap + pad - 1) & ~(pad - 1);
}

typedef struct {
    glimdd_chunk_t *cur;        /* the chunk blocks come from */
    size_t used;                /* bytes of cur handed out, a multiple of 16 */
    size_t depth;               /* open frames */
    glimdd_chunk_t *first, *last;
    size_t held;                /* bytes of data in all the chunks */
    size_t limit;               /* GLIMDD_SCRATCH_MAX, at most SCRATCH_MAX_MAX */
} glimdd_arena_t;

static SYLVAN_TLS glimdd_arena_t *glimdd_arena = NULL;

static size_t
scratch_limit(void)
{
    const char *s = getenv("GLIMDD_SCRATCH_MAX");
    if (s == NULL) return SCRATCH_MAX_DEFAULT;
    char *end = NULL;
    errno = 0;
    const unsigned long long v = strtoull(s, &end, 10);
    if (*s < '0' || *s > '9' || *end != '\0' || errno != 0 || v == 0 || v > SCRATCH_MAX_MAX) {
        fprintf(stderr, "sylvan: GLIMDD_SCRATCH_MAX must be a positive number of bytes "
                        "up to %zu, not '%s'\n", (size_t)SCRATCH_MAX_MAX, s);
        exit(1);
    }
    return (size_t)v;
}

/* Append a chunk of <cap> bytes, a multiple of 16; held + cap is within the limit. */
static glimdd_chunk_t *
scratch_append(glimdd_arena_t *a, size_t cap, size_t bytes)
{
    glimdd_chunk_t *c = (glimdd_chunk_t *)sylvan_alloc_padded(SCRATCH_HEAD + SCRATCH_STRETCH * cap);
    if (c == NULL) {
        fprintf(stderr, "sylvan: out of memory for a glimdd scratch chunk of %zu bytes "
                        "(a request of %zu bytes)\n", cap, bytes);
        exit(1);
    }
    c->cap = cap;
    /* All but the chunk's words, up to the end of the allocation. */
    SCRATCH_POISON((char *)c + sizeof(glimdd_chunk_t), chunk_bytes(cap) - sizeof(glimdd_chunk_t));
    if (a->last == NULL) a->first = c;
    else a->last->next = c;
    a->last = c;
    a->held += cap;
    return c;
}

static SYLVAN_NOINLINE glimdd_arena_t *
scratch_make(void)
{
    glimdd_arena_t *a = (glimdd_arena_t *)sylvan_alloc_padded(sizeof(glimdd_arena_t));
    if (a == NULL) {
        fprintf(stderr, "sylvan: out of memory for a glimdd scratch arena\n");
        exit(1);
    }
    a->limit = scratch_limit();
    const size_t cap = a->limit < SCRATCH_FIRST ? SCRATCH_ROUND_DOWN(a->limit) : SCRATCH_FIRST;
    a->cur = scratch_append(a, cap, 0);
    glimdd_arena = a;
    return a;
}

static void
scratch_refuse(const glimdd_arena_t *a, size_t bytes)
{
    fprintf(stderr, "sylvan: a glimdd scratch request of %zu bytes is above GLIMDD_SCRATCH_MAX "
                    "(%zu bytes, of which this worker holds %zu)\n", bytes, a->limit, a->held);
    exit(1);
}

/*
 * The current chunk has no room for <bytes>: the first kept chunk after it that
 * has, or a new one. The tails left behind come back when their frames close.
 */
static SYLVAN_NOINLINE char *
scratch_grow(glimdd_arena_t *a, size_t bytes)
{
    /* First, since <bytes> can be anything and rounding it must not wrap. */
    if (bytes > a->limit) scratch_refuse(a, bytes);
    const size_t need = SCRATCH_ROUND_UP(bytes);

    glimdd_chunk_t *c = a->cur->next;
    while (c != NULL && c->cap < need) c = c->next;
    if (c == NULL) {
        const size_t room = SCRATCH_ROUND_DOWN(a->limit - a->held);
        if (need > room) scratch_refuse(a, bytes);
        size_t cap = 2 * a->last->cap;
        if (cap < need) cap = need;
        if (cap > room) cap = room;     /* so that only the limit stops a run */
        c = scratch_append(a, cap, bytes);
    }
    a->cur = c;
    a->used = need;
    return chunk_data(c);
}

glimdd_frame_t
glimdd_scratch_open(void)
{
    glimdd_arena_t *a = glimdd_arena;
    if (SYLVAN_UNLIKELY(a == NULL)) a = scratch_make();
    const glimdd_frame_t f = { a->cur, a->used, a->depth };
    a->depth++;
    return f;
}

void *
glimdd_scratch_alloc(size_t bytes)
{
    glimdd_arena_t *a = glimdd_arena;
    assert(a != NULL && a->depth > 0);
    if (bytes == 0) bytes = 1;

    glimdd_chunk_t *c = a->cur;
    char *p;
    /* cap - used is a multiple of 16, so the rounded size fits as well. */
    if (SYLVAN_LIKELY(bytes <= c->cap - a->used)) {
        p = chunk_data(c) + SCRATCH_STRETCH * a->used;
        a->used += SCRATCH_ROUND_UP(bytes);
    } else {
        p = scratch_grow(a, bytes);
    }

    SCRATCH_UNPOISON(p, bytes);
#ifndef NDEBUG
    memset(p, 0xa5, bytes);
#endif
    return p;
}

void
glimdd_scratch_close(glimdd_frame_t f)
{
    glimdd_arena_t *a = glimdd_arena;
    assert(a != NULL && a->depth == f.depth + 1 && f.used <= f.chunk->cap);
#ifdef GLIMDD_SCRATCH_ASAN
    /* What the frame handed out, from where it opened to where the arena is. */
    for (glimdd_chunk_t *c = f.chunk; ; c = c->next) {
        const size_t from = c == f.chunk ? f.used : 0;
        const size_t to = c == a->cur ? a->used : c->cap;
        SCRATCH_POISON(chunk_data(c) + SCRATCH_STRETCH * from, SCRATCH_STRETCH * (to - from));
        if (c == a->cur) break;
    }
#endif
    a->cur = f.chunk;
    a->used = f.used;
    a->depth = f.depth;
}

size_t
glimdd_scratch_depth(void)
{
    const glimdd_arena_t *a = glimdd_arena;
    return a == NULL ? 0 : a->depth;
}

static void
scratch_free_own(void)
{
    glimdd_arena_t *a = glimdd_arena;
    if (a == NULL) return;
    assert(a->depth == 0);
    glimdd_chunk_t *c = a->first;
    while (c != NULL) {
        glimdd_chunk_t *next = c->next;
        SCRATCH_UNPOISON(c, chunk_bytes(c->cap));
        sylvan_free_padded(c);
        c = next;
    }
    sylvan_free_padded(a);
    glimdd_arena = NULL;
}

VOID_TASK_0(glimdd_scratch_quit_task)
{
    scratch_free_own();
}

void
glimdd_scratch_quit(void)
{
    if (lace_is_running()) TOGETHER(glimdd_scratch_quit_task);
    scratch_free_own();
}
