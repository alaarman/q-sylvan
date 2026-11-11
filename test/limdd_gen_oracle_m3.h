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
 * Oracles of milestone M3 beyond limdd_gen_oracle.h, whose code M3 leaves as it is (design_m3.md 0.1,
 * 8.1): dense gates for the states of the corpus (7.3), the node counts of a plain OBDD, and walks of
 * an EVBDD for the differential at q = 1. Test code only, independent of the library's canonical form:
 * what they compute comes from the definitions, on dense vectors and on the BDD's own words.
 *
 * Step T0 makes this header; the steps whose parts need an oracle add it here (T5 and T7). It holds
 * none yet.
 */

#ifndef LIMDD_GEN_ORACLE_M3_H
#define LIMDD_GEN_ORACLE_M3_H

#include "limdd_gen_oracle.h"

#endif // LIMDD_GEN_ORACLE_M3_H
