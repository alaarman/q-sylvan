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
 * Collections and concurrency of the generalised LIMDD with X in its group, G(k,q,X): milestone
 * M3's collection parts on sessions with X, compared by counts, amplitudes and store keys, and the
 * fibre lists of the stores walked at a collection.
 *
 * The parts are design_m4.md 7.1's XG1 to XG6; they join at step U8 (design 8). Step U0 makes the
 * test, so that CMake and CI see it, with no part yet.
 *
 * GLIMDD_TEST_WORKERS (1 to 8) and GLIMDD_TEST_PARTS as design 7's conventions say.
 */

#include <stdio.h>

#include "qsylvan_glimdd_gf2.h"
#include "qsylvan_glimdd_r4x.h"
#include "qsylvan_glimdd_xstab.h"

#include "limdd_gen_oracle_m4.h"
#include "limdd_gen_session.h"

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_xgc")) return 1;
    printf("test_limdd_gen_xgc: no parts yet\n");
    return 0;
}
