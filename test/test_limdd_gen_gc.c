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
 * Collections and concurrency of the generalised LIMDD in the diagonal family: what a collection
 * keeps and what it lets go, the stores after a purge, the remap of the weights, collections inside a
 * build, and builds on many workers at once, compared by the structural digest of
 * limdd_gen_session.h.
 *
 * The parts are design_m3.md 7.1's GC1 to GC6. None has landed yet: step T8 adds them (design 8). The
 * note's labels this test covers, by the table of design 7.2: none yet.
 *
 * GLIMDD_TEST_WORKERS (1 to 8) is the Lace workers of the parts that name no count, and
 * GLIMDD_TEST_PARTS runs the parts it names (design 7's conventions).
 */

#include <stdio.h>

#include "limdd_gen_oracle_m3.h"
#include "limdd_gen_session.h"

int
main(void)
{
    if (lgs_main_init("test_limdd_gen_gc")) return 1;
    printf("test_limdd_gen_gc: no parts yet\n");
    return 0;
}
