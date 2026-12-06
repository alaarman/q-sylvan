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
 * The structured families of milestone M7 (owner fam-struct; design_m7.md 3.5 to 3.8). Instances
 * come from gen_struct.py; predictions are in predict_struct.py.
 *
 * css   the coset state sum_{c in C} |c + s> of a binary linear code C (the paper's Theorem 11,
 *       Corollary 12). Instance: n M; dim K; gen BITS (K rows in reduced row echelon form, character
 *       j for qubit j, the pivot the first 1); check BITS (the parity checks); shift BITS. Builds:
 *       amps (glimdd_from_amps of the indicator, n <= --param amps_max, default 16), bdd
 *       (glimdd_from_bdd of the indicator's Sylvan BDD, the conjunction of the parity checks), circuit
 *       (|0^M>, H on the pivots, CX from each pivot to the other ones of its row, X on the shift; it is
 *       2^(-K/2) times the others). extra: the Sylvan OBDD's nodes per variable (obdd_stored) and its
 *       distinct nonzero subfunctions per level (obdd_quasi), read from the BDD, not from a LIMDD.
 * ds    D|S> (p. 8). Instance: n N; w W; c h A | c s A | c cx A B | c cz A B (the Clifford circuit);
 *       layer L T (layer L has T gates of level W); d L M J Q... (layer L: the phase w_M^J on the all-ones
 *       of the qubits Q, a controlled rotation). Builds: S (the circuit on |0^N>), then D<L> per layer,
 *       each from the protected S, its gates through m7_phase (a label of the group where it is one).
 * qft   the QFT matrix as a 2N-qubit state (Theorem 13), sum_{x,x'} w_P^(x x') |x, x'> with P = 2^N.
 *       Instance (a superset of hyper's): n 2N; p P; pairs N; x D Q and xp D Q (the qubit of x_D and
 *       x'_D); edge M A B (the phase polynomial, M = 2^(D+D') mod P on the qubits of x_D and x'_D').
 *       Builds: tower (glimdd_tower of the edges, P dividing the group's q), amps (2N <= --param
 *       amps_max, default 20), circuit (Bell pairs x_D x'_D, the QFT on x' by H and controlled phases,
 *       its final swaps; 2^(-N) times the others). Check bd5_terms_eq: on adjacent orders the edges are
 *       glimdd_qft_terms' terms.
 * sum   |sum^N> = |0>|+>^N|0> + |1>|rot^N>|0> on N + 2 qubits (Theorem 25; the note's prop:thm25),
 *       theta_j = e^(i pi 2^-j / q) with q the session's (--param n=N; complex weights). Builds: sum
 *       (glimdd_from_amps), swapped (sum, then m7_swap of qubits 0 and N + 1), swap_amps (the swapped
 *       state from its amplitudes, N + 2 <= --param amps_max, default 22).
 * Every build is unnormalised as written; the checks compare the builds (m7_same_edge).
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

/* --- Shared helpers ------------------------------------------------------------------------------- */

/* Whether the comma-separated list names word. */
static bool
struct_listed(const char *list, const char *word)
{
    const size_t n = strlen(word);
    for (const char *s = list; (s = strstr(s, word)) != NULL; s += n)
        if ((s == list || s[-1] == ',') && (s[n] == ',' || s[n] == '\0')) return true;
    return false;
}

static bool
struct_want(const m7_run_t *R, const char *word)
{
    const char *b = m7_param(R, "builds");
    return b == NULL || struct_listed(b, word);
}

/* Token i of L as a bit string of length n (character j for bit j) into *out. */
static bool
struct_bits(const m7_line_t *L, uint32_t i, uint32_t n, uint64_t *out)
{
    *out = 0;
    if (i >= L->ntok || strlen(L->tok[i]) != n) {
        fprintf(stderr, "glimdd_m7: instance line %u ('%s'): token %u is not %u bits\n", L->lineno, L->tok[0], i, n);
        return false;
    }
    for (uint32_t j = 0; j < n; j++) {
        const char c = L->tok[i][j];
        if (c != '0' && c != '1') {
            fprintf(stderr, "glimdd_m7: instance line %u: '%c' in a bit string\n", L->lineno, c);
            return false;
        }
        if (c == '1') *out |= UINT64_C(1) << j;
    }
    return true;
}

static uint32_t
struct_parity(uint64_t x)
{
    return (uint32_t)__builtin_popcountll(x) & 1u;
}

/* The instance's line with key key and integer n, as m7_inst_find does for the key alone. */
static int
struct_need_n(m7_run_t *R, const char *fam, uint32_t lo, uint32_t hi, uint32_t *n)
{
    const m7_line_t *L = m7_inst_find(&R->inst, "n");
    int64_t v = 0;
    if (L == NULL) {
        fprintf(stderr, "%s: the instance needs a line n\n", fam);
        return 1;
    }
    if (!m7_tok_int(L, 1, lo, hi, &v)) return 1;
    *n = (uint32_t)v;
    return 0;
}

/* --- css: coset states of binary linear codes ------------------------------------------------------- */

#define CSS_MAX 64

typedef struct {
    uint32_t m, k, nchk;
    uint64_t gen[CSS_MAX], chk[CSS_MAX], shift;
    uint32_t pivot[CSS_MAX];
    int64_t amps_max;
    bool want_amps, want_bdd, want_circuit;
} css_t;

static css_t css_data;

static int
css_prepare(m7_run_t *R)
{
    css_t *C = &css_data;
    memset(C, 0, sizeof(*C));
    if (R->instance_path == NULL) {
        fprintf(stderr, "css: --instance is needed\n");
        return 1;
    }
    if (struct_need_n(R, "css", 1, CSS_MAX, &C->m) != 0) return 1;
    const m7_line_t *ls = m7_inst_find(&R->inst, "shift");
    if (ls == NULL) {
        fprintf(stderr, "css: the instance needs a line shift\n");
        return 1;
    }
    if (!struct_bits(ls, 1, C->m, &C->shift)) return 1;
    for (uint32_t i = 0; i < R->inst.nlines; i++) {
        const m7_line_t *L = &R->inst.lines[i];
        const bool g = strcmp(L->tok[0], "gen") == 0, h = strcmp(L->tok[0], "check") == 0;
        if (!g && !h) continue;
        uint64_t b = 0;
        if (!struct_bits(L, 1, C->m, &b)) return 1;
        if (b == 0) {
            fprintf(stderr, "css: instance line %u: a zero row\n", L->lineno);
            return 1;
        }
        if (g) {
            if (C->k == CSS_MAX) return 1;
            C->pivot[C->k] = (uint32_t)__builtin_ctzll(b);
            C->gen[C->k++] = b;
        }
        else {
            if (C->nchk == CSS_MAX) return 1;
            C->chk[C->nchk++] = b;
        }
    }
    /* Reduced row echelon form: each pivot is 0 in every other row. */
    for (uint32_t a = 0; a < C->k; a++)
        for (uint32_t b = 0; b < C->k; b++)
            if (a != b && ((C->gen[b] >> C->pivot[a]) & 1) != 0) {
                fprintf(stderr, "css: the generator rows are not in reduced row echelon form\n");
                return 1;
            }
    if (C->k + C->nchk != C->m) {
        fprintf(stderr, "css: %u generator rows and %u checks on %u qubits\n", C->k, C->nchk, C->m);
        return 1;
    }
    for (uint32_t a = 0; a < C->k; a++)
        for (uint32_t b = 0; b < C->nchk; b++)
            if (struct_parity(C->gen[a] & C->chk[b]) != 0) {
                fprintf(stderr, "css: generator row %u fails check %u\n", a, b);
                return 1;
            }
    if (!m7_param_int(R, "amps_max", 0, 24, 16, &C->amps_max)) return 1;
    C->want_amps = struct_want(R, "amps") && (int64_t)C->m <= C->amps_max;
    C->want_bdd = struct_want(R, "bdd");
    C->want_circuit = struct_want(R, "circuit");
    R->n = C->m;
    R->fam = C;
    return 0;
}

/* The indicator of s + C: every check holds on y + s. Read only, from any worker. */
static EVBDD_WGT
css_amp(uint64_t y, void *ctx)
{
    const css_t *C = (const css_t *)ctx;
    for (uint32_t b = 0; b < C->nchk; b++)
        if (struct_parity((y ^ C->shift) & C->chk[b]) != 0) return EVBDD_ZERO;
    return EVBDD_ONE;
}

/* The BDD of parity(x & mask) = par, variable j for qubit j: two nodes per variable, from the bottom. */
static BDD
css_xor_bdd(uint64_t mask, uint32_t par, uint32_t m)
{
    BDD even = sylvan_true, odd = sylvan_false;   /* the parity still needed below is 0, resp. 1 */
    for (uint32_t j = m; j-- > 0;) {
        if (((mask >> j) & 1) == 0) continue;
        const BDD e = sylvan_makenode(j, even, odd);
        const BDD o = sylvan_makenode(j, odd, even);
        even = e;
        odd = o;
    }
    return par ? odd : even;
}

/* An open-addressing map from BDD values to their index in the walk. */
typedef struct {
    BDD *key;
    uint32_t *val;
    size_t cap, used;
} css_map_t;

static uint64_t
css_mix(uint64_t z)
{
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

/* The index of f, or UINT32_MAX; with add, adds f at index *next if absent. */
static uint32_t
css_map_get(css_map_t *M, BDD f, bool add, uint32_t next)
{
    if (add && 2 * (M->used + 1) > M->cap) {
        css_map_t G = { NULL, NULL, M->cap ? 2 * M->cap : 4096, 0 };
        G.key = (BDD *)calloc(G.cap, sizeof(BDD));
        G.val = (uint32_t *)calloc(G.cap, sizeof(uint32_t));
        if (G.key == NULL || G.val == NULL) {
            fprintf(stderr, "css: out of memory\n");
            exit(1);
        }
        for (size_t i = 0; i < M->cap; i++)
            if (M->key[i] != 0) (void)css_map_get(&G, M->key[i] - 1, true, M->val[i]);
        free(M->key);
        free(M->val);
        *M = G;
    }
    if (M->cap == 0) return UINT32_MAX;
    size_t i = (size_t)css_mix(f) & (M->cap - 1);
    while (M->key[i] != 0) {
        if (M->key[i] == f + 1) return M->val[i];
        i = (i + 1) & (M->cap - 1);
    }
    if (!add) return UINT32_MAX;
    M->key[i] = f + 1;
    M->val[i] = next;
    M->used++;
    return next;
}

/*
 * The reduced OBDD's counts per level, read from Sylvan's BDD f (complement edges resolved by
 * sylvan_low/high, so a value is one function): stored[i] the distinct nonconstant subfunctions with
 * top variable i, quasi[i] the distinct subfunctions other than false that an edge (or the root)
 * crossing level i reaches. Not sylvan_nodecount: its mark bits are glimdd_from_bdd's business.
 */
static void
css_obdd_counts(BDD f, uint32_t m, size_t *stored, size_t *quasi, size_t *nodes)
{
    memset(stored, 0, m * sizeof(size_t));
    memset(quasi, 0, m * sizeof(size_t));
    *nodes = 0;
    if (f == sylvan_false) return;
    css_map_t M = { NULL, NULL, 0, 0 };
    size_t cap = 1024, cnt = 0, top = 0;
    BDD *val = (BDD *)malloc(cap * sizeof(BDD));
    int32_t *minpar = (int32_t *)malloc(cap * sizeof(int32_t));
    BDD *stack = (BDD *)malloc(cap * sizeof(BDD));
    size_t scap = cap;
    if (val == NULL || minpar == NULL || stack == NULL) exit(1);
    (void)css_map_get(&M, f, true, 0);
    val[0] = f;
    minpar[0] = -1;
    cnt = 1;
    stack[top++] = f;
    while (top > 0) {
        const BDD g = stack[--top];
        if (sylvan_isconst(g)) continue;
        const int32_t v = (int32_t)sylvan_var(g);
        const BDD ch[2] = { sylvan_low(g), sylvan_high(g) };
        for (int c = 0; c < 2; c++) {
            if (ch[c] == sylvan_false) continue;
            uint32_t idx = css_map_get(&M, ch[c], false, 0);
            if (idx == UINT32_MAX) {
                if (cnt == cap) {
                    cap *= 2;
                    val = (BDD *)realloc(val, cap * sizeof(BDD));
                    minpar = (int32_t *)realloc(minpar, cap * sizeof(int32_t));
                    if (val == NULL || minpar == NULL) exit(1);
                }
                idx = css_map_get(&M, ch[c], true, (uint32_t)cnt);
                val[cnt] = ch[c];
                minpar[cnt] = v;
                cnt++;
                if (top == scap) {
                    scap *= 2;
                    stack = (BDD *)realloc(stack, scap * sizeof(BDD));
                    if (stack == NULL) exit(1);
                }
                stack[top++] = ch[c];
            }
            else if (v < minpar[idx]) minpar[idx] = v;
        }
    }
    for (size_t i = 0; i < cnt; i++) {
        const int32_t v = sylvan_isconst(val[i]) ? (int32_t)m : (int32_t)sylvan_var(val[i]);
        if (v < (int32_t)m) {
            stored[v]++;
            (*nodes)++;
        }
        for (int32_t l = minpar[i] + 1; l <= v && l < (int32_t)m; l++) quasi[l]++;
    }
    free(val);
    free(minpar);
    free(stack);
    free(M.key);
    free(M.val);
}

/* A JSON array of the m counts. */
static void
struct_extra_levels(m7_run_t *R, const char *key, const size_t *v, uint32_t m)
{
    char *buf = (char *)calloc((size_t)m * 24 + 4, 1);
    if (buf == NULL) exit(1);
    size_t at = 0;
    buf[at++] = '[';
    for (uint32_t i = 0; i < m; i++) at += (size_t)snprintf(buf + at, 24, "%s%zu", i ? "," : "", v[i]);
    buf[at++] = ']';
    buf[at] = '\0';
    m7_extra_json(R, key, buf);
    free(buf);
}

static int
css_run(m7_run_t *R)
{
    const css_t *C = (const css_t *)R->fam;
    const uint32_t m = C->m;
    LIMDD amps = limdd_zero_edge(), bdd = limdd_zero_edge(), circ = limdd_zero_edge();
    limdd_protect(&amps);
    limdd_protect(&bdd);
    limdd_protect(&circ);
    m7_extra_int(R, "dim", (int64_t)C->k);

    if (C->want_amps) {
        m7_build_begin(R, "amps");
        amps = glimdd_from_amps(css_amp, (void *)C);
        m7_build_end(R, amps);
    }
    if (C->want_bdd && !m7_past_deadline(R)) {
        /* Sylvan collects nothing while the BDD is alive: its table is sized for it (--sylvan). */
        sylvan_gc_disable();
        BDD f = sylvan_true;
        for (uint32_t b = 0; b < C->nchk; b++) f = sylvan_and(f, css_xor_bdd(C->chk[b], struct_parity(C->chk[b] & C->shift), m));
        size_t *os = (size_t *)calloc(m, sizeof(size_t)), *oq = (size_t *)calloc(m, sizeof(size_t)), on = 0;
        if (os == NULL || oq == NULL) exit(1);
        css_obdd_counts(f, m, os, oq, &on);
        struct_extra_levels(R, "obdd_stored", os, m);
        struct_extra_levels(R, "obdd_quasi", oq, m);
        m7_extra_int(R, "obdd_nodes", (int64_t)on);
        free(os);
        free(oq);
        m7_build_begin(R, "bdd");
        bdd = glimdd_from_bdd(f);
        m7_build_end(R, bdd);
        sylvan_gc_enable();
        if (C->want_amps) m7_check(R, "amps_eq_bdd", m7_same_edge(amps, bdd));
    }
    if (C->want_circuit && !m7_past_deadline(R)) {
        m7_build_begin(R, "circuit");
        bool zero[256] = { false };
        circ = glimdd_basis_state(zero);
        bool go = true;
        for (uint32_t a = 0; a < C->k && go; a++) go = m7_gate(R, &circ, GATEID_H, C->pivot[a]);
        for (uint32_t a = 0; a < C->k && go; a++)
            for (uint32_t j = 0; j < m && go; j++)
                if (j != C->pivot[a] && ((C->gen[a] >> j) & 1) != 0) go = m7_cgate(R, &circ, GATEID_X, &C->pivot[a], 1, j);
        for (uint32_t j = 0; j < m && go; j++)
            if (((C->shift >> j) & 1) != 0) go = m7_x(R, &circ, j);
        if (go) {
            m7_build_end(R, circ);
            if (C->want_bdd || C->want_amps) {
                const LIMDD ref = glimdd_scale(C->want_bdd ? bdd : amps, m7_inv_sqrt2_pow(C->k));
                m7_check(R, "circuit_eq_ref", m7_same_edge(circ, ref));
            }
        }
    }
    limdd_unprotect(&circ);
    limdd_unprotect(&bdd);
    limdd_unprotect(&amps);
    return 0;
}

/* --- ds: D|S> ---------------------------------------------------------------------------------------- */

#define DS_MAX_LAYERS 7

typedef struct {
    uint8_t kind;           /* 0 h, 1 s, 2 cx, 3 cz */
    uint8_t a, b;
} ds_cliff_t;

typedef struct {
    uint8_t layer, nq;
    uint8_t q[4];
    uint32_t m, j;
} ds_phase_t;

typedef struct {
    uint32_t n, w, nlayers;
    ds_cliff_t *c;
    size_t nc;
    ds_phase_t *d;
    size_t nd;
} ds_t;

static ds_t ds_data;

static const char *const ds_names[DS_MAX_LAYERS] = { "D0", "D1", "D2", "D3", "D4", "D5", "D6" };

static int
ds_prepare(m7_run_t *R)
{
    ds_t *D = &ds_data;
    memset(D, 0, sizeof(*D));
    if (R->instance_path == NULL) {
        fprintf(stderr, "ds: --instance is needed\n");
        return 1;
    }
    if (struct_need_n(R, "ds", 1, 255, &D->n) != 0) return 1;
    const m7_line_t *lw = m7_inst_find(&R->inst, "w");
    int64_t v = 0;
    if (lw == NULL || !m7_tok_int(lw, 1, 1, 8, &v)) {
        fprintf(stderr, "ds: the instance needs a line w (1 to 8)\n");
        return 1;
    }
    D->w = (uint32_t)v;
    size_t ccap = 0, dcap = 0;
    for (uint32_t i = 0; i < R->inst.nlines; i++) {
        const m7_line_t *L = &R->inst.lines[i];
        if (strcmp(L->tok[0], "c") == 0) {
            if (L->ntok < 3) {
                fprintf(stderr, "ds: instance line %u: c GATE A [B]\n", L->lineno);
                return 1;
            }
            if (D->nc == ccap) {
                ccap = ccap ? 2 * ccap : 256;
                D->c = (ds_cliff_t *)realloc(D->c, ccap * sizeof(ds_cliff_t));
                if (D->c == NULL) exit(1);
            }
            ds_cliff_t *g = &D->c[D->nc++];
            memset(g, 0, sizeof(*g));
            const char *name = L->tok[1];
            if (strcmp(name, "h") == 0) g->kind = 0;
            else if (strcmp(name, "s") == 0) g->kind = 1;
            else if (strcmp(name, "cx") == 0) g->kind = 2;
            else if (strcmp(name, "cz") == 0) g->kind = 3;
            else {
                fprintf(stderr, "ds: instance line %u: gate %s (h, s, cx, cz)\n", L->lineno, name);
                return 1;
            }
            const uint32_t want = g->kind >= 2 ? 4 : 3;
            if (L->ntok != want) {
                fprintf(stderr, "ds: instance line %u: %u tokens wanted\n", L->lineno, want);
                return 1;
            }
            if (!m7_tok_int(L, 2, 0, (int64_t)D->n - 1, &v)) return 1;
            g->a = (uint8_t)v;
            if (g->kind >= 2) {
                if (!m7_tok_int(L, 3, 0, (int64_t)D->n - 1, &v)) return 1;
                g->b = (uint8_t)v;
                if (g->b == g->a) {
                    fprintf(stderr, "ds: instance line %u: one qubit twice\n", L->lineno);
                    return 1;
                }
            }
        }
        else if (strcmp(L->tok[0], "d") == 0) {
            if (L->ntok < 5 || L->ntok > 8) {
                fprintf(stderr, "ds: instance line %u: d LAYER M J Q... (1 to 4 qubits)\n", L->lineno);
                return 1;
            }
            if (D->nd == dcap) {
                dcap = dcap ? 2 * dcap : 256;
                D->d = (ds_phase_t *)realloc(D->d, dcap * sizeof(ds_phase_t));
                if (D->d == NULL) exit(1);
            }
            ds_phase_t *g = &D->d[D->nd++];
            memset(g, 0, sizeof(*g));
            if (!m7_tok_int(L, 1, 0, DS_MAX_LAYERS - 1, &v)) return 1;
            g->layer = (uint8_t)v;
            if (g->layer + 1u > D->nlayers) D->nlayers = g->layer + 1u;
            if (!m7_tok_int(L, 2, 1, 1 << 20, &v)) return 1;
            g->m = (uint32_t)v;
            if (!m7_tok_int(L, 3, 0, 1 << 20, &v)) return 1;
            g->j = (uint32_t)v;
            g->nq = (uint8_t)(L->ntok - 4);
            for (uint32_t a = 0; a < g->nq; a++) {
                if (!m7_tok_int(L, 4 + a, 0, (int64_t)D->n - 1, &v)) return 1;
                g->q[a] = (uint8_t)v;
                for (uint32_t b = 0; b < a; b++)
                    if (g->q[b] == g->q[a]) {
                        fprintf(stderr, "ds: instance line %u: one qubit twice\n", L->lineno);
                        return 1;
                    }
            }
        }
    }
    if (R->exact)
        for (size_t i = 0; i < D->nd; i++)
            if (8 % D->d[i].m != 0) {
                fprintf(stderr, "ds: the phase w_%u is not exact on qisq2 weights (--weights=complex)\n", D->d[i].m);
                return 1;
            }
    R->n = D->n;
    R->fam = D;
    return 0;
}

static int
ds_run(m7_run_t *R)
{
    const ds_t *D = (const ds_t *)R->fam;
    LIMDD S = limdd_zero_edge(), st = limdd_zero_edge();
    limdd_protect(&S);
    limdd_protect(&st);
    m7_extra_int(R, "clifford_gates", (int64_t)D->nc);
    m7_extra_int(R, "layers", (int64_t)D->nlayers);

    m7_build_begin(R, "S");
    bool zero[256] = { false };
    S = glimdd_basis_state(zero);
    bool go = true;
    for (size_t i = 0; i < D->nc && go; i++) {
        const ds_cliff_t *g = &D->c[i];
        uint32_t qs[2] = { g->a, g->b };
        switch (g->kind) {
        case 0: go = m7_gate(R, &S, GATEID_H, g->a); break;
        case 1: go = m7_phase(R, &S, qs, 1, 4, 1); break;
        case 2: go = m7_cgate(R, &S, GATEID_X, &qs[0], 1, g->b); break;
        default: go = m7_phase(R, &S, qs, 2, 2, 1); break;
        }
    }
    if (go) m7_build_end(R, S);
    for (uint32_t L = 0; L < D->nlayers && go; L++) {
        m7_build_begin(R, ds_names[L]);
        st = S;
        for (size_t i = 0; i < D->nd && go; i++) {
            const ds_phase_t *g = &D->d[i];
            if (g->layer != L) continue;
            const uint32_t qs[4] = { g->q[0], g->q[1], g->q[2], g->q[3] };
            go = m7_phase(R, &st, qs, g->nq, g->m, g->j);
        }
        if (go) m7_build_end(R, st);
    }
    limdd_unprotect(&st);
    limdd_unprotect(&S);
    return 0;
}

/* --- qft: the QFT matrix as a state ----------------------------------------------------------------- */

#define QFT_MAX_PAIRS 16

typedef struct {
    uint32_t npairs, n, p;
    uint32_t qx[QFT_MAX_PAIRS], qxp[QFT_MAX_PAIRS];
    glimdd_term_t t[QFT_MAX_PAIRS * QFT_MAX_PAIRS];
    size_t nt;
    int64_t amps_max;
    bool adjacent, want_tower, want_amps, want_circuit;
} qft_t;

static qft_t qft_data;

static int
qft_prepare(m7_run_t *R)
{
    qft_t *Q = &qft_data;
    memset(Q, 0, sizeof(*Q));
    if (R->instance_path == NULL) {
        fprintf(stderr, "qft: --instance is needed\n");
        return 1;
    }
    const m7_line_t *lp = m7_inst_find(&R->inst, "pairs"), *lpp = m7_inst_find(&R->inst, "p");
    int64_t v = 0;
    if (struct_need_n(R, "qft", 2, 2 * QFT_MAX_PAIRS, &Q->n) != 0) return 1;
    if (lp == NULL || lpp == NULL) {
        fprintf(stderr, "qft: the instance needs lines pairs and p\n");
        return 1;
    }
    if (!m7_tok_int(lp, 1, 1, QFT_MAX_PAIRS, &v)) return 1;
    Q->npairs = (uint32_t)v;
    if (!m7_tok_int(lpp, 1, 2, 65536, &v)) return 1;
    Q->p = (uint32_t)v;
    if (Q->n != 2 * Q->npairs || Q->p != UINT32_C(1) << Q->npairs) {
        fprintf(stderr, "qft: n = 2 pairs and p = 2^pairs are wanted\n");
        return 1;
    }
    bool seen_x[QFT_MAX_PAIRS] = { false }, seen_xp[QFT_MAX_PAIRS] = { false }, used[2 * QFT_MAX_PAIRS] = { false };
    for (uint32_t i = 0; i < R->inst.nlines; i++) {
        const m7_line_t *L = &R->inst.lines[i];
        const bool isx = strcmp(L->tok[0], "x") == 0, isxp = strcmp(L->tok[0], "xp") == 0;
        if (isx || isxp) {
            int64_t d = 0, q = 0;
            if (!m7_tok_int(L, 1, 0, (int64_t)Q->npairs - 1, &d) || !m7_tok_int(L, 2, 0, (int64_t)Q->n - 1, &q)) return 1;
            bool *seen = isx ? seen_x : seen_xp;
            if (seen[d] || used[q]) {
                fprintf(stderr, "qft: instance line %u: a bit or a qubit twice\n", L->lineno);
                return 1;
            }
            seen[d] = true;
            used[q] = true;
            (isx ? Q->qx : Q->qxp)[d] = (uint32_t)q;
        }
        else if (strcmp(L->tok[0], "edge") == 0) {
            if (L->ntok != 4 || Q->nt == QFT_MAX_PAIRS * QFT_MAX_PAIRS) {
                fprintf(stderr, "qft: instance line %u: edge M A B\n", L->lineno);
                return 1;
            }
            glimdd_term_t *t = &Q->t[Q->nt++];
            memset(t, 0, sizeof(*t));
            int64_t a = 0, b = 0;
            if (!m7_tok_int(L, 1, 0, INT64_C(1) << 31, &v) || !m7_tok_int(L, 2, 0, (int64_t)Q->n - 1, &a) ||
                !m7_tok_int(L, 3, 0, (int64_t)Q->n - 1, &b))
                return 1;
            if (a == b) {
                fprintf(stderr, "qft: instance line %u: a qubit twice\n", L->lineno);
                return 1;
            }
            t->m = (uint32_t)(v % Q->p);
            t->r = 2;
            t->q[0] = (uint8_t)(a < b ? a : b);
            t->q[1] = (uint8_t)(a < b ? b : a);
        }
    }
    for (uint32_t d = 0; d < Q->npairs; d++)
        if (!seen_x[d] || !seen_xp[d]) {
            fprintf(stderr, "qft: bit %u has no qubit\n", d);
            return 1;
        }
    Q->adjacent = true;
    for (uint32_t d = 0; d < Q->npairs; d++) Q->adjacent = Q->adjacent && Q->qx[d] % 2 == 0 && Q->qxp[d] == Q->qx[d] + 1;
    if (!m7_param_int(R, "amps_max", 0, 24, 20, &Q->amps_max)) return 1;
    Q->want_tower = struct_want(R, "tower") && R->spec.q % Q->p == 0;
    Q->want_amps = struct_want(R, "amps") && (int64_t)Q->n <= Q->amps_max;
    Q->want_circuit = struct_want(R, "circuit");
    if (R->exact && Q->p > 8) {
        fprintf(stderr, "qft: p = %u is not exact on qisq2 weights (--weights=complex)\n", Q->p);
        return 1;
    }
    R->n = Q->n;
    R->fam = Q;
    return 0;
}

/* w_P^(x x' mod P), bit j of y for qubit j. Read only, from any worker. */
static EVBDD_WGT
qft_amp(uint64_t y, void *ctx)
{
    const qft_t *Q = (const qft_t *)ctx;
    uint64_t x = 0, xp = 0;
    for (uint32_t d = 0; d < Q->npairs; d++) {
        x |= ((y >> Q->qx[d]) & 1) << d;
        xp |= ((y >> Q->qxp[d]) & 1) << d;
    }
    return m7_omega(Q->p, (uint32_t)((x * xp) % Q->p));
}

static int
qft_term_cmp(const void *a, const void *b)
{
    const glimdd_term_t *s = (const glimdd_term_t *)a, *t = (const glimdd_term_t *)b;
    if (s->q[0] != t->q[0]) return s->q[0] < t->q[0] ? -1 : 1;
    if (s->q[1] != t->q[1]) return s->q[1] < t->q[1] ? -1 : 1;
    if (s->m != t->m) return s->m < t->m ? -1 : 1;
    return 0;
}

/* The nonzero terms of t, sorted, into out (r = 2 each); how many. */
static size_t
qft_norm_terms(const glimdd_term_t *t, size_t nt, uint32_t p, glimdd_term_t *out)
{
    size_t k = 0;
    for (size_t i = 0; i < nt; i++) {
        if (t[i].r != 2 || t[i].m % p == 0) continue;
        memset(&out[k], 0, sizeof(out[k]));
        out[k].r = 2;
        out[k].q[0] = t[i].q[0] < t[i].q[1] ? t[i].q[0] : t[i].q[1];
        out[k].q[1] = t[i].q[0] < t[i].q[1] ? t[i].q[1] : t[i].q[0];
        out[k].m = t[i].m % p;
        k++;
    }
    qsort(out, k, sizeof(glimdd_term_t), qft_term_cmp);
    return k;
}

static int
qft_run(m7_run_t *R)
{
    const qft_t *Q = (const qft_t *)R->fam;
    const uint32_t N = Q->npairs;
    LIMDD tower = limdd_zero_edge(), amps = limdd_zero_edge(), circ = limdd_zero_edge();
    limdd_protect(&tower);
    limdd_protect(&amps);
    limdd_protect(&circ);
    m7_extra_int(R, "pairs", (int64_t)N);
    m7_extra_int(R, "adjacent", Q->adjacent ? 1 : 0);

    if (Q->adjacent) {
        /* BD5's terms for the same pair order: pair i (qubits 2i, 2i + 1) holds bit pairs[i]. */
        uint32_t pairs[QFT_MAX_PAIRS] = { 0 };
        for (uint32_t d = 0; d < N; d++) pairs[Q->qx[d] / 2] = d;
        static glimdd_term_t bd5[QFT_MAX_PAIRS * QFT_MAX_PAIRS], a[QFT_MAX_PAIRS * QFT_MAX_PAIRS], b[QFT_MAX_PAIRS * QFT_MAX_PAIRS];
        memset(bd5, 0, sizeof(bd5));
        const size_t n5 = glimdd_qft_terms(N, pairs, bd5);
        const size_t na = qft_norm_terms(Q->t, Q->nt, Q->p, a), nb = qft_norm_terms(bd5, n5, Q->p, b);
        bool eq = na == nb;
        for (size_t i = 0; i < na && eq; i++) eq = qft_term_cmp(&a[i], &b[i]) == 0;
        m7_check(R, "bd5_terms_eq", eq);
    }
    if (Q->want_tower) {
        m7_build_begin(R, "tower");
        tower = glimdd_tower(Q->t, Q->nt, Q->p, EVBDD_ONE);
        m7_build_end(R, tower);
    }
    if (Q->want_amps && !m7_past_deadline(R)) {
        m7_build_begin(R, "amps");
        amps = glimdd_from_amps(qft_amp, (void *)Q);
        m7_build_end(R, amps);
        if (Q->want_tower) m7_check(R, "amps_eq_tower", m7_same_edge(amps, tower));
    }
    if (Q->want_circuit && !m7_past_deadline(R)) {
        m7_build_begin(R, "circuit");
        bool zero[256] = { false };
        circ = glimdd_basis_state(zero);
        bool go = true;
        /* Bell pairs: sum_x |x>|x>. */
        for (uint32_t d = 0; d < N && go; d++) go = m7_gate(R, &circ, GATEID_H, Q->qx[d]);
        for (uint32_t d = 0; d < N && go; d++) go = m7_cgate(R, &circ, GATEID_X, &Q->qx[d], 1, Q->qxp[d]);
        /* The QFT on x': the qubit of x'_D gets output bit N - 1 - D, then the swaps put it on x'_(N-1-D). */
        for (uint32_t d = N; d-- > 0 && go;) {
            go = m7_gate(R, &circ, GATEID_H, Q->qxp[d]);
            for (uint32_t e = d; e-- > 0 && go;) {
                const uint32_t qs[2] = { Q->qxp[e], Q->qxp[d] };
                go = m7_phase(R, &circ, qs, 2, UINT32_C(1) << (d - e + 1), 1);
            }
        }
        for (uint32_t d = 0; d < N / 2 && go; d++) go = m7_swap(R, &circ, Q->qxp[d], Q->qxp[N - 1 - d]);
        if (go) {
            m7_build_end(R, circ);
            if (Q->want_tower || Q->want_amps) {
                const LIMDD ref = glimdd_scale(Q->want_tower ? tower : amps, m7_inv_sqrt2_pow(2 * N));
                m7_check(R, "circuit_eq_ref", m7_same_edge(circ, ref));
            }
        }
    }
    limdd_unprotect(&circ);
    limdd_unprotect(&amps);
    limdd_unprotect(&tower);
    return 0;
}

/* --- sum: |sum^N> and the swap of its first and last qubit ------------------------------------------- */

typedef struct {
    uint32_t N, q;
    int64_t amps_max;
    bool swapped;   /* the amplitude function's state: |sum^N> or its swap */
} sum_t;

static sum_t sum_data;

static int
sum_prepare(m7_run_t *R)
{
    sum_t *S = &sum_data;
    memset(S, 0, sizeof(*S));
    int64_t v = 0;
    if (m7_param(R, "n") == NULL || !m7_param_int(R, "n", 1, 20, 0, &v)) {
        fprintf(stderr, "sum: --param n=N (1 to 20) is needed\n");
        return 1;
    }
    S->N = (uint32_t)v;
    S->q = R->spec.q;
    if (((uint64_t)2 << S->N) * S->q >= (UINT64_C(1) << 24)) {
        fprintf(stderr, "sum: 2^(N+1) q is not below 2^24 (glimdd_dcode_phase)\n");
        return 1;
    }
    if (R->exact) {
        fprintf(stderr, "sum: the phases e^(i pi 2^-j / q) need --weights=complex\n");
        return 1;
    }
    if (!m7_param_int(R, "amps_max", 0, 24, 22, &S->amps_max)) return 1;
    R->n = S->N + 2;
    R->fam = S;
    return 0;
}

/*
 * The amplitude of |sum^N> at y (bit j for qubit j): qubit N + 1 must be 0; qubit 0 = 0 gives 1 (|+>
 * unnormalised), qubit 0 = 1 gives prod_j theta_j^(y_j) = w_(2^(N+1) q)^(sum_j y_j 2^(N-j)). For the
 * swapped state, the bits of qubits 0 and N + 1 trade places first.
 */
static EVBDD_WGT
sum_amp(uint64_t y, void *ctx)
{
    const sum_t *S = (const sum_t *)ctx;
    const uint32_t last = S->N + 1;
    if (S->swapped) {
        const uint64_t b0 = y & 1, bl = (y >> last) & 1;
        y = (y & ~(UINT64_C(1) | (UINT64_C(1) << last))) | (b0 << last) | bl;
    }
    if (((y >> last) & 1) != 0) return EVBDD_ZERO;
    if ((y & 1) == 0) return EVBDD_ONE;
    uint32_t e = 0;
    for (uint32_t j = 1; j <= S->N; j++)
        if (((y >> j) & 1) != 0) e += UINT32_C(1) << (S->N - j);
    return m7_omega((UINT32_C(2) << S->N) * S->q, e);
}

static int
sum_run(m7_run_t *R)
{
    sum_t *S = (sum_t *)R->fam;
    LIMDD sum = limdd_zero_edge(), sw = limdd_zero_edge(), swa = limdd_zero_edge();
    limdd_protect(&sum);
    limdd_protect(&sw);
    limdd_protect(&swa);
    m7_extra_int(R, "sum_n", (int64_t)S->N);

    if (struct_want(R, "sum") || struct_want(R, "swapped")) {
        m7_build_begin(R, "sum");
        S->swapped = false;
        sum = glimdd_from_amps(sum_amp, (void *)S);
        m7_build_end(R, sum);
    }
    bool sw_done = false;
    if (struct_want(R, "swapped") && !m7_past_deadline(R)) {
        m7_build_begin(R, "swapped");
        sw = sum;
        if (m7_swap(R, &sw, 0, S->N + 1)) {
            m7_build_end(R, sw);
            sw_done = true;
        }
    }
    if (struct_want(R, "swap_amps") && (int64_t)(S->N + 2) <= S->amps_max && !m7_past_deadline(R)) {
        m7_build_begin(R, "swap_amps");
        S->swapped = true;
        swa = glimdd_from_amps(sum_amp, (void *)S);
        m7_build_end(R, swa);
        if (sw_done) m7_check(R, "swap_eq_amps", m7_same_edge(sw, swa));
    }
    limdd_unprotect(&swa);
    limdd_unprotect(&sw);
    limdd_unprotect(&sum);
    return 0;
}

const m7_family_t m7_fam_struct[] = {
    { "css", "fam-struct", "CSS coset state: amps, BDD, H+CX circuit (Thm 11, Cor 12)", true, css_prepare, css_run },
    { "ds", "fam-struct", "D|S>: random Clifford circuit, then level-w diagonal layers (p. 8)", false, ds_prepare, ds_run },
    { "qft", "fam-struct", "QFT matrix as a 2n-qubit state: tower, amps, Bell+QFT circuit (Thm 13)", false, qft_prepare, qft_run },
    { "sum", "fam-struct", "|sum^n> and SWAP_{1,n+2}: amps, swap, swapped amps (Thm 25)", false, sum_prepare, sum_run },
    { NULL, NULL, NULL, false, NULL, NULL },
};
