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
 * Direct builders of the generalised LIMDD, qsylvan_glimdd_build.h. As of step T0 of milestone M3
 * every builder stops the run until its step lands: the build from amplitudes at T5, the others at
 * T7, the test hook at T8 (design_m3.md 0.3).
 *
 * Its one global, the word glimdd_build_gc_every names, is written by the session's init and by
 * test_limdd_gen_gc between operations only, and read-only while operations run, on a line of its
 * own (design 6.3).
 */

#include <stdio.h>
#include <stdlib.h>

#include <sylvan_platform.h>

#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_canon.h"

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

TASK_IMPL_4(LIMDD, glimdd_from_amps_task, uint32_t, level, uint64_t, y, glimdd_amp_fn_t, fn, void *, ctx)
{
    (void)level;
    (void)y;
    (void)fn;
    (void)ctx;
    not_landed("glimdd_from_amps", "T5");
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
