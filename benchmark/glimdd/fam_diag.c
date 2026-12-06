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
 * The diagonal families of milestone M7 (owner fam-diag; design_m7.md 3.1 to 3.4): hypergraph
 * p-states (the paper's Theorems 4 and 5), grid hyperisations (Theorem 6), biased states (Lemma 19,
 * Theorem 9) and IQP states (p. 7).
 *
 * hyper, the pipeline proof of the infrastructure, reads an instance of gen_diag.py:
 *
 *     n N           qubits
 *     p P           the phases are powers of w_P
 *     edge M Q...   a hyperedge on the qubits Q (distinct, 1 to 8 of them) of multiplicity M (mod P);
 *                   the multiset of hyperedges may repeat a set
 *
 * and makes up to three builds of the unnormalised state sum_y w_P^f(y) |y>, f = sum_e M_e prod_{j in e} y_j:
 *   tower    glimdd_tower(edges, P, 1), where P divides Q and no edge has more than K + 2 qubits;
 *   amps     glimdd_from_amps of f, where n <= --param amps_max (default 12);
 *   circuit  |0^n>, H on every qubit, then (C^{|e|-1} R_P)^M per edge in file order (GL first, else
 *            glimdd_phase_gate), where no edge has more than 4 qubits; it is 2^(-n/2) times the others.
 * --param builds=tower,amps,circuit picks among the applicable ones (default all of them). The checks
 * amps_eq_tower and circuit_eq_ref compare the edges (circuit against the tower, else amps, scaled by
 * 2^(-n/2)): by handle on exact weights, m7_same_edge on floats.
 */

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan.h>

#include "qsylvan.h"
#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_build.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_node.h"

#include "m7_core.h"

/* --- hyper: hypergraph p-states ------------------------------------------------------------------ */

typedef struct {
    uint32_t n, p;
    glimdd_term_t *t;
    size_t nt;
    uint32_t maxr;          /* the most qubits of an edge */
    int64_t amps_max;
    bool want_tower, want_amps, want_circuit;
} hyper_t;

static hyper_t hyper_data;

/* Whether the comma-separated list names word. */
static bool
hyper_listed(const char *list, const char *word)
{
    const size_t n = strlen(word);
    for (const char *s = list; (s = strstr(s, word)) != NULL; s += n)
        if ((s == list || s[-1] == ',') && (s[n] == ',' || s[n] == '\0')) return true;
    return false;
}

static int
hyper_prepare(m7_run_t *R)
{
    hyper_t *H = &hyper_data;
    memset(H, 0, sizeof(*H));
    if (R->instance_path == NULL) {
        fprintf(stderr, "hyper: --instance is needed\n");
        return 1;
    }
    const m7_line_t *ln = m7_inst_find(&R->inst, "n"), *lp = m7_inst_find(&R->inst, "p");
    int64_t v = 0;
    if (ln == NULL || lp == NULL) {
        fprintf(stderr, "hyper: the instance needs lines n and p\n");
        return 1;
    }
    if (!m7_tok_int(ln, 1, 1, 255, &v)) return 1;
    H->n = (uint32_t)v;
    if (!m7_tok_int(lp, 1, 1, 65536, &v)) return 1;
    H->p = (uint32_t)v;
    size_t cap = 0;
    for (uint32_t i = 0; i < R->inst.nlines; i++) {
        const m7_line_t *L = &R->inst.lines[i];
        if (strcmp(L->tok[0], "edge") != 0) continue;
        if (L->ntok < 3 || L->ntok > 10) {
            fprintf(stderr, "hyper: instance line %u: an edge has 1 to 8 qubits\n", L->lineno);
            return 1;
        }
        if (H->nt == cap) {
            cap = cap ? 2 * cap : 64;
            glimdd_term_t *t = (glimdd_term_t *)realloc(H->t, cap * sizeof(glimdd_term_t));
            if (t == NULL) {
                fprintf(stderr, "hyper: out of memory\n");
                return 1;
            }
            H->t = t;
        }
        glimdd_term_t *t = &H->t[H->nt++];
        memset(t, 0, sizeof(*t));
        if (!m7_tok_int(L, 1, 0, INT64_C(1) << 31, &v)) return 1;
        t->m = (uint32_t)(v % H->p);
        t->r = (uint8_t)(L->ntok - 2);
        for (uint32_t j = 0; j < t->r; j++) {
            if (!m7_tok_int(L, 2 + j, 0, (int64_t)H->n - 1, &v)) return 1;
            t->q[j] = (uint8_t)v;
        }
        /* ascending, distinct */
        for (uint32_t a = 1; a < t->r; a++)
            for (uint32_t b = a; b > 0 && t->q[b - 1] > t->q[b]; b--) {
                const uint8_t s = t->q[b];
                t->q[b] = t->q[b - 1];
                t->q[b - 1] = s;
            }
        for (uint32_t a = 1; a < t->r; a++)
            if (t->q[a] == t->q[a - 1]) {
                fprintf(stderr, "hyper: instance line %u: qubit %u twice in an edge\n", L->lineno, t->q[a]);
                return 1;
            }
        if (t->r > H->maxr) H->maxr = t->r;
    }
    if (!m7_param_int(R, "amps_max", 0, 24, 12, &H->amps_max)) return 1;
    const char *b = m7_param(R, "builds");
    const uint32_t K = R->spec.k, q = R->spec.q;
    H->want_tower = (b == NULL || hyper_listed(b, "tower")) && q % H->p == 0 && H->maxr <= K + 2;
    H->want_amps = (b == NULL || hyper_listed(b, "amps")) && (int64_t)H->n <= H->amps_max;
    H->want_circuit = (b == NULL || hyper_listed(b, "circuit")) && H->maxr <= 4;
    if (R->exact && 8 % H->p != 0) {
        fprintf(stderr, "hyper: p = %u is not exact on qisq2 weights\n", H->p);
        return 1;
    }
    R->n = H->n;
    R->fam = H;
    return 0;
}

/* BD1's callback: w_p^f(y), bit j of y for qubit j. Read only, from any worker. */
static EVBDD_WGT
hyper_amp(uint64_t y, void *ctx)
{
    const hyper_t *H = (const hyper_t *)ctx;
    uint64_t f = 0;
    for (size_t i = 0; i < H->nt; i++) {
        bool in = true;
        for (uint32_t j = 0; j < H->t[i].r && in; j++) in = ((y >> H->t[i].q[j]) & 1) != 0;
        if (in) f += H->t[i].m;
    }
    return m7_omega(H->p, (uint32_t)(f % H->p));
}

static int
hyper_run(m7_run_t *R)
{
    const hyper_t *H = (const hyper_t *)R->fam;
    const uint32_t n = H->n;
    LIMDD tower = limdd_zero_edge(), amps = limdd_zero_edge(), circ = limdd_zero_edge();
    limdd_protect(&tower);
    limdd_protect(&amps);
    limdd_protect(&circ);
    m7_extra_int(R, "edges", (int64_t)H->nt);
    m7_extra_int(R, "max_edge", (int64_t)H->maxr);

    if (H->want_tower) {
        m7_build_begin(R, "tower");
        tower = glimdd_tower(H->t, H->nt, H->p, EVBDD_ONE);
        m7_build_end(R, tower);
    }
    if (H->want_amps && !m7_past_deadline(R)) {
        m7_build_begin(R, "amps");
        amps = glimdd_from_amps(hyper_amp, (void *)H);
        m7_build_end(R, amps);
        if (H->want_tower) m7_check(R, "amps_eq_tower", m7_same_edge(amps, tower));
    }
    if (H->want_circuit && !m7_past_deadline(R)) {
        m7_build_begin(R, "circuit");
        bool zero[256] = { false };
        circ = glimdd_basis_state(zero);
        bool go = true;
        for (uint32_t j = 0; j < n && go; j++) go = m7_gate(R, &circ, GATEID_H, j);
        for (size_t i = 0; i < H->nt && go; i++) {
            if (H->t[i].m == 0) continue;
            uint32_t qs[4] = { 0, 0, 0, 0 };
            for (uint32_t j = 0; j < H->t[i].r; j++) qs[j] = H->t[i].q[j];
            go = m7_phase(R, &circ, qs, H->t[i].r, H->p, H->t[i].m);
        }
        if (go) {
            m7_build_end(R, circ);
            const bool have = H->want_tower || H->want_amps;
            if (have) {
                const LIMDD ref = glimdd_scale(H->want_tower ? tower : amps, m7_inv_sqrt2_pow(n));
                m7_check(R, "circuit_eq_ref", m7_same_edge(circ, ref));
            }
        }
    }
    limdd_unprotect(&circ);
    limdd_unprotect(&amps);
    limdd_unprotect(&tower);
    return 0;
}

/* --- Stubs for fam-diag ------------------------------------------------------------------------- */

static int
diag_todo(m7_run_t *R)
{
    fprintf(stderr, "%s: not implemented yet (fam-diag, design_m7.md)\n", R->family->name);
    return 1;
}

const m7_family_t m7_fam_diag[] = {
    { "hyper", "fam-diag", "hypergraph p-state: tower, amps, circuit (Thm 4/5)", false, hyper_prepare, hyper_run },
    { "grid", "fam-diag", "grid hyperisation |psi^n_{k+1,p}> (Thm 6) [stub]", false, diag_todo, diag_todo },
    { "biased", "fam-diag", "r-biased hypergraph state (Lemma 19, Thm 9) [stub]", false, diag_todo, diag_todo },
    { "iqp", "fam-diag", "IQP D|+>^n, then the closing H layer (p. 7) [stub]", false, diag_todo, diag_todo },
    { NULL, NULL, NULL, false, NULL, NULL },
};
