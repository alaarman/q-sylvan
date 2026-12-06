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
#include "sylvan_edge_weights.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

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

/* --- grid: the hyper entry on a grid hyperisation --------------------------------------------------------- */

/*
 * grid (Thm 6) reads the same instance format as hyper (gen_diag.py grid writes the (k+1)-hyperisation of the
 * n x n grid as a multiset of hyperedges, plus lines "super V Q..." naming each supernode's subnodes, which this
 * file ignores and predict_diag.py reads), and makes the same builds: the entry is hyper's under its own name, so
 * that the records carry the family grid.
 */

/* --- biased: r-biased hypergraph states (Definition 8, Lemma 19, Theorem 9) -------------------------------- */

/*
 * biased reads a hyper instance (a random hypergraph or a grid hyperisation) and makes up to three builds of the
 * unnormalised state sum_y r^|y| w_P^f(y) |y>, r = --param r (an integer, 2 to 4; default 2), exact on qisq2:
 *   tower    glimdd_tower(edges, P, r), where P divides Q and no edge has more than K + 2 qubits (Lemma 19);
 *   amps     glimdd_from_amps, where n <= --param amps_max (default 12);
 *   circuit  the product state (|0> + r|1>)^n (glimdd_tower of no term at p = 1), then (C^{|e|-1} R_P)^M per
 *            edge in file order, where no edge has more than 4 qubits; no gate scales, so it is the same state.
 * --param builds= picks among them, as hyper's. The check circuit_eq_ref compares the circuit with the tower (else
 * amps), and amps_eq_tower the amps with the tower: by handle on exact weights.
 */

typedef struct {
    int64_t r;
    bool want_tower, want_amps, want_circuit;
} biased_t;

static biased_t biased_data;

/* r as a weight of the session's table. */
static EVBDD_WGT
biased_weight(uint64_t v)
{
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) return qisq2_lookup((signed long)v, 1, 0, 1, 0, 1, 0, 1);
    return complex_lookup((double)v, 0.0);
}

static int
biased_prepare(m7_run_t *R)
{
    if (hyper_prepare(R) != 0) return 1;
    const hyper_t *H = &hyper_data;
    biased_t *B = &biased_data;
    memset(B, 0, sizeof(*B));
    if (!m7_param_int(R, "r", 2, 4, 2, &B->r)) return 1;
    B->want_tower = H->want_tower;
    B->want_amps = H->want_amps;
    B->want_circuit = H->want_circuit;
    return 0;   /* R->fam is hyper's data (hyper_prepare) */
}

/* r^|y| w_P^f(y); read only, from any worker. */
static EVBDD_WGT
biased_amp(uint64_t y, void *ctx)
{
    uint64_t rp = 1;
    for (uint64_t z = y; z != 0; z &= z - 1) rp *= (uint64_t)biased_data.r;
    const EVBDD_WGT w = hyper_amp(y, ctx);
    return wgt_mul(w, biased_weight(rp));
}

static int
biased_run(m7_run_t *R)
{
    const hyper_t *H = (const hyper_t *)R->fam;
    const biased_t *B = &biased_data;
    LIMDD tower = limdd_zero_edge(), amps = limdd_zero_edge(), circ = limdd_zero_edge();
    limdd_protect(&tower);
    limdd_protect(&amps);
    limdd_protect(&circ);
    m7_extra_int(R, "edges", (int64_t)H->nt);
    m7_extra_int(R, "max_edge", (int64_t)H->maxr);
    m7_extra_int(R, "r", B->r);

    if (B->want_tower) {
        m7_build_begin(R, "tower");
        tower = glimdd_tower(H->t, H->nt, H->p, biased_weight((uint64_t)B->r));
        m7_build_end(R, tower);
    }
    if (B->want_amps && !m7_past_deadline(R)) {
        m7_build_begin(R, "amps");
        amps = glimdd_from_amps(biased_amp, (void *)H);
        m7_build_end(R, amps);
        if (B->want_tower) m7_check(R, "amps_eq_tower", m7_same_edge(amps, tower));
    }
    if (B->want_circuit && !m7_past_deadline(R)) {
        m7_build_begin(R, "circuit");
        circ = glimdd_tower(NULL, 0, 1, biased_weight((uint64_t)B->r));   /* the product state: not a gate */
        bool go = true;
        for (size_t i = 0; i < H->nt && go; i++) {
            if (H->t[i].m == 0) continue;
            uint32_t qs[4] = { 0, 0, 0, 0 };
            for (uint32_t j = 0; j < H->t[i].r; j++) qs[j] = H->t[i].q[j];
            go = m7_phase(R, &circ, qs, H->t[i].r, H->p, H->t[i].m);
        }
        if (go) {
            m7_build_end(R, circ);
            if (B->want_tower || B->want_amps) m7_check(R, "circuit_eq_ref", m7_same_edge(circ, B->want_tower ? tower : amps));
        }
    }
    limdd_unprotect(&circ);
    limdd_unprotect(&amps);
    limdd_unprotect(&tower);
    return 0;
}

/* --- iqp: D|+>^n, then the closing H layer (p. 7) ----------------------------------------------------------- */

/*
 * iqp reads a hyper instance whose edges are the terms of D (gen_diag.py iqp: degree at most deg, multiplicities
 * mod P, P the common denominator of the angles 2 pi M / P) and makes up to six builds:
 *   iqp          glimdd_iqp_edge(edges, P): one label on the terminal edge, where P divides Q and no edge has more
 *                than K + 1 qubits;
 *   tower        glimdd_tower(edges, P, 1), where P divides Q and no edge has more than K + 2 qubits;
 *   amps         glimdd_from_amps, where n <= --param amps_max (default 12);
 *   circuit      |0^n>, H on every qubit, then (C^{|e|-1} R_P)^M per edge in file order (edges of at most 4
 *                qubits); 2^(-n/2) times the others;
 *   circuit_rev  the same with the edges in reverse file order;
 *   circuit_h    the circuit, then H on every qubit again (the IQP output state), where n <= --param h_max
 *                (default 0: not made unless asked).
 * --param builds= picks among them (default: all that apply). Checks: iqp_eq_tower (by handle on exact weights),
 * amps_eq_ref, circuit_eq_ref (the circuit against 2^(-n/2) times the iqp edge, else the tower, else amps) and
 * rev_eq_circuit (the two gate orders give one edge).
 */

typedef struct {
    int64_t h_max;
    bool want_iqp, want_tower, want_amps, want_circuit, want_rev, want_h;
} iqp_t;

static iqp_t iqp_data;

static int
iqp_prepare(m7_run_t *R)
{
    if (hyper_prepare(R) != 0) return 1;
    const hyper_t *H = &hyper_data;
    iqp_t *I = &iqp_data;
    memset(I, 0, sizeof(*I));
    if (!m7_param_int(R, "h_max", 0, 62, 0, &I->h_max)) return 1;
    const char *b = m7_param(R, "builds");
    const uint32_t K = R->spec.k, q = R->spec.q;
    I->want_iqp = (b == NULL || hyper_listed(b, "iqp")) && q % H->p == 0 && H->maxr <= K + 1;
    I->want_tower = H->want_tower;
    I->want_amps = H->want_amps;
    I->want_circuit = H->want_circuit;
    I->want_rev = (b == NULL || hyper_listed(b, "circuit_rev")) && H->maxr <= 4;
    I->want_h = (b != NULL && hyper_listed(b, "circuit_h")) && H->maxr <= 4 && (int64_t)H->n <= I->h_max;
    if (b != NULL && hyper_listed(b, "circuit_h") && !I->want_h) {
        fprintf(stderr, "iqp: circuit_h needs edges of at most 4 qubits and n <= h_max\n");
        return 1;
    }
    return 0;   /* R->fam is hyper's data (hyper_prepare) */
}

/* |0^n>, H on every qubit, then the phases of the edges in file order (or reversed). */
static bool
iqp_circuit(m7_run_t *R, const hyper_t *H, LIMDD *circ, bool reverse)
{
    bool zero[256] = { false };
    *circ = glimdd_basis_state(zero);
    bool go = true;
    for (uint32_t j = 0; j < H->n && go; j++) go = m7_gate(R, circ, GATEID_H, j);
    for (size_t c = 0; c < H->nt && go; c++) {
        const size_t i = reverse ? H->nt - 1 - c : c;
        if (H->t[i].m == 0) continue;
        uint32_t qs[4] = { 0, 0, 0, 0 };
        for (uint32_t j = 0; j < H->t[i].r; j++) qs[j] = H->t[i].q[j];
        go = m7_phase(R, circ, qs, H->t[i].r, H->p, H->t[i].m);
    }
    return go;
}

static int
iqp_run(m7_run_t *R)
{
    const hyper_t *H = (const hyper_t *)R->fam;
    const iqp_t *I = &iqp_data;
    const uint32_t n = H->n;
    LIMDD iqp = limdd_zero_edge(), tower = limdd_zero_edge(), amps = limdd_zero_edge();
    LIMDD circ = limdd_zero_edge(), rev = limdd_zero_edge(), hl = limdd_zero_edge();
    limdd_protect(&iqp);
    limdd_protect(&tower);
    limdd_protect(&amps);
    limdd_protect(&circ);
    limdd_protect(&rev);
    limdd_protect(&hl);
    int64_t gates = 0;
    for (size_t i = 0; i < H->nt; i++)
        if (H->t[i].m != 0) gates++;
    m7_extra_int(R, "edges", (int64_t)H->nt);
    m7_extra_int(R, "phase_gates", gates);
    m7_extra_int(R, "max_edge", (int64_t)H->maxr);

    if (I->want_iqp) {
        m7_build_begin(R, "iqp");
        iqp = glimdd_iqp_edge(H->t, H->nt, H->p);
        m7_build_end(R, iqp);
    }
    if (I->want_tower && !m7_past_deadline(R)) {
        m7_build_begin(R, "tower");
        tower = glimdd_tower(H->t, H->nt, H->p, EVBDD_ONE);
        m7_build_end(R, tower);
        if (I->want_iqp) m7_check(R, "iqp_eq_tower", m7_same_edge(iqp, tower));
    }
    if (I->want_amps && !m7_past_deadline(R)) {
        m7_build_begin(R, "amps");
        amps = glimdd_from_amps(hyper_amp, (void *)H);
        m7_build_end(R, amps);
        if (I->want_iqp || I->want_tower) m7_check(R, "amps_eq_ref", m7_same_edge(amps, I->want_iqp ? iqp : tower));
    }
    const bool have = I->want_iqp || I->want_tower || I->want_amps;
    const LIMDD unscaled = I->want_iqp ? iqp : I->want_tower ? tower : amps;
    bool circ_done = false;
    if (I->want_circuit && !m7_past_deadline(R)) {
        m7_build_begin(R, "circuit");
        if (iqp_circuit(R, H, &circ, false)) {
            m7_build_end(R, circ);
            circ_done = true;
            if (have) m7_check(R, "circuit_eq_ref", m7_same_edge(circ, glimdd_scale(unscaled, m7_inv_sqrt2_pow(n))));
        }
    }
    if (I->want_rev && !m7_past_deadline(R)) {
        m7_build_begin(R, "circuit_rev");
        if (iqp_circuit(R, H, &rev, true)) {
            m7_build_end(R, rev);
            if (circ_done) m7_check(R, "rev_eq_circuit", m7_same_edge(rev, circ));
            if (have) m7_check(R, "rev_eq_ref", m7_same_edge(rev, glimdd_scale(unscaled, m7_inv_sqrt2_pow(n))));
        }
    }
    if (I->want_h && !m7_past_deadline(R)) {
        m7_build_begin(R, "circuit_h");
        bool go = iqp_circuit(R, H, &hl, false);
        for (uint32_t j = 0; j < n && go; j++) go = m7_gate(R, &hl, GATEID_H, j);
        if (go) m7_build_end(R, hl);
    }
    limdd_unprotect(&hl);
    limdd_unprotect(&rev);
    limdd_unprotect(&circ);
    limdd_unprotect(&amps);
    limdd_unprotect(&tower);
    limdd_unprotect(&iqp);
    return 0;
}

const m7_family_t m7_fam_diag[] = {
    { "hyper", "fam-diag", "hypergraph p-state: tower, amps, circuit (Thm 4/5)", false, hyper_prepare, hyper_run },
    { "grid", "fam-diag", "grid hyperisation |psi^n_{k+1,p}> as a hyper instance: tower, amps, circuit (Thm 6)", false, hyper_prepare,
      hyper_run },
    { "biased", "fam-diag", "r-biased hypergraph state: tower, amps, circuit (Lemma 19, Thm 9)", false, biased_prepare, biased_run },
    { "iqp", "fam-diag", "IQP D|+>^n: iqp edge, tower, amps, two gate orders, closing H layer (p. 7)", false, iqp_prepare, iqp_run },
    { NULL, NULL, NULL, false, NULL, NULL },
};
