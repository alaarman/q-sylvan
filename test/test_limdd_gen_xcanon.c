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
 * The canonical form of the generalised LIMDD (arXiv 2609.35271) with X in its group, G(k,q,X):
 * MakeEdge with X, R4X through it, the root edge with fibres and the reading of a diagram, against
 * brute force, dense vectors and the fixtures of benchmark/glimdd/gen_m4_fixtures.py
 * (limdd_gen_m4_fixtures.h).
 *
 * The parts are design_m4.md 7.1's XC1 to XC14; they join at steps U6 and U7 (design 8). Step U0
 * makes the test, so that CMake and CI see it, with no part yet: it includes the headers its parts will
 * read, so that every build compiles them.
 *
 * GLIMDD_TEST_WORKERS (1 to 8) and GLIMDD_TEST_PARTS as design 7's conventions say.
 */

#include <stdio.h>

#include "qsylvan_glimdd_gf2.h"
#include "qsylvan_glimdd_r4x.h"
#include "qsylvan_glimdd_xstab.h"

#include "limdd_gen_m4_fixtures.h"
#include "limdd_gen_oracle_m4.h"
#include "limdd_gen_session.h"

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_xcanon")) return 1;
    printf("test_limdd_gen_xcanon: no parts yet\n");
    return 0;
}
