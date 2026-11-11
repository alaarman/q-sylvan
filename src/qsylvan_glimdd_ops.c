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
 * Reading a diagram of the generalised LIMDD, qsylvan_glimdd_ops.h. As of step T0 of milestone M3
 * every function stops the run until step T6 lands (design_m3.md 0.3). No state of its own.
 */

#include <stdio.h>
#include <stdlib.h>

#include <sylvan_platform.h>

#include "qsylvan_glimdd_canon.h"
#include "qsylvan_glimdd_ops.h"

/* M3 makes cells only through M1's makenode and M2's interning routines (design 7.4). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* A function whose step of milestone M3 has not landed stops the run here (design 0.3). */
static SYLVAN_NORETURN void
not_landed(const char *what, const char *step)
{
    fprintf(stderr, "glimdd: %s: %s of milestone M3 has not landed\n", what, step);
    exit(1);
}

/* --- Reading: step T6 -------------------------------------------------------------------------- */

void
glimdd_cofactors(LIMDD e, uint32_t var, LIMDD *low, LIMDD *high)
{
    (void)e;
    (void)var;
    (void)low;
    (void)high;
    not_landed("glimdd_cofactors", "T6");
}

double
glimdd_norm_squared(LIMDD e)
{
    (void)e;
    not_landed("glimdd_norm_squared", "T6");
}

double
glimdd_prob_qubit_one(LIMDD e, uint32_t qubit)
{
    (void)e;
    (void)qubit;
    not_landed("glimdd_prob_qubit_one", "T6");
}
