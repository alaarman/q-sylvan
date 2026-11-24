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
 * Collections and concurrency inside the gates and operations of the generalised LIMDD (milestone
 * M5, design_m5.md 5 and 6.1): collections forced at the tasks' entries by the test hook
 * (glimdd_gates_gc_line), compared with runs without them by counts, amplitudes and store keys; 8
 * workers against 1; the table-full paths; and a weight remap inside an operation.
 *
 * The parts are design 6.1's GG1 to GG7; they join at step V9 (design 7). Step V0 makes the test, so
 * that CMake and CI see it, with no part yet.
 *
 * GLIMDD_TEST_WORKERS (1 to 8) and GLIMDD_TEST_PARTS as design 6's conventions say.
 */

#include <stdio.h>

#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_gates.h"

#include "limdd_gen_oracle_m5.h"
#include "limdd_gen_session.h"

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_opsgc")) return 1;
    printf("test_limdd_gen_opsgc: no parts yet\n");
    return 0;
}
