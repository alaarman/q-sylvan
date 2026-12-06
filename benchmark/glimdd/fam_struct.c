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
 * The structured families of milestone M7 (owner fam-struct; design_m7.md 3.5 to 3.8): CSS cosets
 * (the paper's Theorem 11, Corollary 12), D|S> (p. 8), the QFT matrix as a 2n-qubit state
 * (Theorem 13) and |sum^n> with SWAP_{1,n+2} (Theorem 25). Stubs until fam-struct fills them in; the
 * entries' names are fixed (m7_collect.py and the job files name them).
 */

#include <stdbool.h>
#include <stdio.h>

#include "m7_core.h"

static int
struct_todo(m7_run_t *R)
{
    fprintf(stderr, "%s: not implemented yet (fam-struct, design_m7.md)\n", R->family->name);
    return 1;
}

const m7_family_t m7_fam_struct[] = {
    { "css", "fam-struct", "CSS coset state, direct, H+CX circuit or BDD (Thm 11, Cor 12) [stub]", true, struct_todo, struct_todo },
    { "ds", "fam-struct", "D|S>: random Clifford circuit, then a level-w diagonal layer (p. 8) [stub]", false, struct_todo, struct_todo },
    { "qft", "fam-struct", "QFT matrix as a 2n-qubit state (Thm 13) [stub]", false, struct_todo, struct_todo },
    { "sum", "fam-struct", "|sum^n> and SWAP_{1,n+2} (Thm 25) [stub]", false, struct_todo, struct_todo },
    { NULL, NULL, NULL, false, NULL, NULL },
};
