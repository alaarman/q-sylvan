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
 * Direct builders of the generalised LIMDD, qsylvan_glimdd_build.h. As of step T5 of milestone M3
 * the build from amplitudes has landed (BD1, design_m3.md 5); the other builders stop the run until
 * step T7 lands them, and the test hook until T8 (design 0.3).
 *
 * Its one global, the word glimdd_build_gc_every names, is written by the session's init and by
 * test_limdd_gen_gc between operations only, and read-only while operations run, on a line of its
 * own (design 6.3).
 */

#include <assert.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>

#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_limdd_gc.h"

/* M3 makes cells only through M1's makenode and M2's interning routines (design 7.4). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* A function whose step of milestone M3 has not landed stops the run here (design 0.3). */
static SYLVAN_NORETURN void
not_landed(const char *what, const char *step)
{
    fprintf(stderr, "glimdd: %s: %s of milestone M3 has not landed\n", what, step);
    exit(1);
}

glimdd_build_gc_line_t glimdd_build_gc_line = { 0 };

/* --- From amplitudes: step T5 ------------------------------------------------------------------ */

/* The most qubits BD1 builds: a basis state is a word y, bit j for qubit j (design 5). */
#define BD1_MAX_QUBITS 62

#if defined(__SANITIZE_THREAD__)
#define BD1_TSAN 1
#elif defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define BD1_TSAN 1
#endif
#endif

#ifdef BD1_TSAN
/*
 * ThreadSanitizer builds only (design 5, 6.1). TSan sees none of Lace's hand-offs, so it would read BD1's
 * SPAWN and SYNC as races: a thief reads what the owner wrote before SPAWN (the callback's ctx, which the
 * caller filled), and the owner reads after SYNC what the thief made (the edge, its node, its label and its
 * store). Each spawn shows both directions to TSan on a word of its own: the word lives in the owner's frame,
 * and its address goes down to the spawned task as an extra argument, so that no two spawns share a word
 * while both are open. The owner releases on it before SPAWN, the spawned task acquires at its entry and
 * releases as it returns its edge, and the owner acquires after SYNC. One word for all would order every
 * task after every other, and hide real races. The low branch, CALLed by the owner itself, needs no mark.
 */
typedef struct {
    _Atomic(uint64_t) word;
} bd1_mark_t;

static inline void
bd1_give(bd1_mark_t *m)
{
    if (m != NULL) atomic_fetch_add_explicit(&m->word, 1, memory_order_release);
}

static inline void
bd1_take(bd1_mark_t *m)
{
    if (m != NULL) (void)atomic_load_explicit(&m->word, memory_order_acquire);
}
#endif

/*
 * BD1's recursion: the edge, read at level, of the amplitudes fn(y', ctx) of the basis states y' that agree
 * with y on the qubits above level. The high half is spawned, the low half called, each kept on the refs
 * while the other runs and while the hook may collect (design 6.3, 6.4); a leaf calls back, so that no weight
 * index is held across a safepoint (design 3.2). Under ThreadSanitizer it takes the mark of its spawn.
 */
#ifdef BD1_TSAN
TASK_5(LIMDD, bd1_build, uint32_t, level, uint64_t, y, glimdd_amp_fn_t, fn, void *, ctx, bd1_mark_t *, up)
#else
TASK_4(LIMDD, bd1_build, uint32_t, level, uint64_t, y, glimdd_amp_fn_t, fn, void *, ctx)
#endif
{
#ifdef BD1_TSAN
    bd1_take(up);
#endif
    assert(glimdd_scratch_depth() == 0);
    /* A safepoint: everything live is on the refs. */
    sylvan_gc_test();
    LIMDD e;
    if (level == limdd_level(LIMDD_TERMINAL)) {
        const EVBDD_WGT w = fn(y, ctx);
        e = w == EVBDD_ZERO ? limdd_zero_edge() : limdd_bundle(limdd_group->scalar(w), LIMDD_TERMINAL);
    } else {
        const uint64_t y1 = y | (UINT64_C(1) << level);
#ifdef BD1_TSAN
        bd1_mark_t mark;
        atomic_init(&mark.word, 0);
        bd1_give(&mark);
        limdd_refs_spawn(SPAWN(bd1_build, level + 1, y1, fn, ctx, &mark));
        const LIMDD lo = CALL(bd1_build, level + 1, y, fn, ctx, NULL);
        limdd_refs_push(lo);
        const LIMDD hi = limdd_refs_sync(SYNC(bd1_build));
        bd1_take(&mark);
#else
        limdd_refs_spawn(SPAWN(bd1_build, level + 1, y1, fn, ctx));
        const LIMDD lo = CALL(bd1_build, level + 1, y, fn, ctx);
        limdd_refs_push(lo);
        const LIMDD hi = limdd_refs_sync(SYNC(bd1_build));
#endif
        limdd_refs_push(hi);
        /* The test hook of design 6.3: a collection point, with lo and hi on the refs. */
        if (glimdd_build_gc_every != 0) CALL(glimdd_build_gc_hook);
        e = glimdd_makeedge(level, lo, hi);
        limdd_refs_pop(2);
    }
#ifdef BD1_TSAN
    bd1_give(up);
#endif
    return e;
}

TASK_IMPL_4(LIMDD, glimdd_from_amps_task, uint32_t, level, uint64_t, y, glimdd_amp_fn_t, fn, void *, ctx)
{
    /* Design 0.4: refused first, as a state on no qubit would need no MakeEdge to refuse it. */
    if (limdd_group->spec.x) glimdd_refuse_x("glimdd_from_amps");
    const uint32_t n = limdd_level(LIMDD_TERMINAL);
    if (n > BD1_MAX_QUBITS) {
        fprintf(stderr, "glimdd: glimdd_from_amps: %u qubits, more than the %d a basis word holds\n", n, BD1_MAX_QUBITS);
        exit(1);
    }
    assert(level <= n && (y >> level) == 0);
#ifdef BD1_TSAN
    return CALL(bd1_build, level, y, fn, ctx, NULL);
#else
    return CALL(bd1_build, level, y, fn, ctx);
#endif
}

/* --- Towers, IQP, Boolean states, the QFT's terms: step T7 ---------------------------------------- */

LIMDD
glimdd_tower(const glimdd_term_t *terms, size_t nterms, uint32_t p, EVBDD_WGT r)
{
    (void)terms;
    (void)nterms;
    (void)p;
    (void)r;
    not_landed("glimdd_tower", "T7");
}

LIMDD
glimdd_iqp_edge(const glimdd_term_t *terms, size_t nterms, uint32_t p)
{
    (void)terms;
    (void)nterms;
    (void)p;
    not_landed("glimdd_iqp_edge", "T7");
}

LIMDD
glimdd_from_bdd(BDD f)
{
    (void)f;
    not_landed("glimdd_from_bdd", "T7");
}

size_t
glimdd_qft_terms(uint32_t npairs, const uint32_t *pairs, glimdd_term_t *out)
{
    (void)npairs;
    (void)pairs;
    (void)out;
    not_landed("glimdd_qft_terms", "T7");
}

/* --- The test hook: step T8 ------------------------------------------------------------------------ */

VOID_TASK_IMPL_0(glimdd_build_gc_hook)
{
    not_landed("glimdd_build_gc_hook", "T8");
}
