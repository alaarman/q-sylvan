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
 * The common core of the M7 experiment driver glimdd_m7 (m7_core.h): options, instance files, the
 * session, the gate helpers, and the run's JSON line.
 *
 *   glimdd_m7 --family=NAME --group=K,Q[,x] [options]      one run, one JSON line
 *   glimdd_m7 --list                                       the families
 *
 * Options (sizes are log2 of buckets):
 *   --weights=qisq2|complex   default qisq2 where Q divides 8, complex otherwise
 *   --merging=hybrid|abs      floats: hybrid (relative --rel-tol, zero --zero-tol) or absolute --tol
 *   --tol=X --rel-tol=X --zero-tol=X    defaults 1e-14, 1e-12, 0 (as the runner's glimdd arm)
 *   --l2                      read nodes at norm 1 (floats only)
 *   --workers=W               Lace workers, default 1
 *   --nodes= --lim= --body= --stab= --wgt= --sylvan= --cache=    defaults 18 20 20 18 20 18 20
 *   --instance=PATH --seed=S --param=KEY=VALUE (repeatable) --tag=STR
 *   --deadline=SEC            stop building after SEC wall seconds (status timeout); default none
 *   --count-every=N           peak counts every N gates of a build, 0 never; default 1
 *   --out=PATH                append the line to PATH instead of stdout
 *   --strict                  exit 2 when an internal check failed (the line is written)
 *   --expect-stored-total=N   exit 3 unless every finished build stores N nodes (the smoke test)
 */

#include <inttypes.h>
#include <math.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>

#include <lace.h>
#include <sylvan.h>

#include "qsylvan.h"
#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_gates.h"
#include "qsylvan_glimdd_group.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_group.h"
#include "qsylvan_limdd_inspect.h"
#include "qsylvan_limdd_node.h"
#include "qsylvan_limdd_ops.h"
#include "sylvan_edge_weights.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "m7_core.h"

#define M7_SQRT1_2 0.70710678118654752440

/* --- Small helpers ---------------------------------------------------------------------------- */

static void *
m7_alloc(size_t n)
{
    void *p = calloc(n ? n : 1, 1);
    if (p == NULL) {
        fprintf(stderr, "glimdd_m7: out of memory\n");
        exit(1);
    }
    return p;
}

static double
m7_now(void)
{
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return (double)tv.tv_sec + 1e-6 * (double)tv.tv_usec;
}

/* A growable string. */
typedef struct {
    char *s;
    size_t len, cap;
} m7_str_t;

static void
m7_str_add(m7_str_t *b, const char *fmt, ...) __attribute__((format(printf, 2, 3)));

static void
m7_str_add(m7_str_t *b, const char *fmt, ...)
{
    for (;;) {
        va_list ap;
        va_start(ap, fmt);
        const size_t room = b->cap - b->len;
        const int w = vsnprintf(b->s == NULL ? NULL : b->s + b->len, b->s == NULL ? 0 : room, fmt, ap);
        va_end(ap);
        if (w < 0) {
            fprintf(stderr, "glimdd_m7: formatting failed\n");
            exit(1);
        }
        if (b->s != NULL && (size_t)w < room) {
            b->len += (size_t)w;
            return;
        }
        size_t cap = b->cap ? 2 * b->cap : 1024;
        while (cap < b->len + (size_t)w + 1) cap *= 2;
        char *s = (char *)realloc(b->s, cap);
        if (s == NULL) {
            fprintf(stderr, "glimdd_m7: out of memory\n");
            exit(1);
        }
        b->s = s;
        b->cap = cap;
    }
}

/* A JSON string literal of s. */
static void
m7_str_json(m7_str_t *b, const char *s)
{
    m7_str_add(b, "\"");
    for (const unsigned char *p = (const unsigned char *)(s == NULL ? "" : s); *p != '\0'; p++) {
        if (*p == '"' || *p == '\\') m7_str_add(b, "\\%c", *p);
        else if (*p < 0x20 || *p >= 0x7f) m7_str_add(b, "\\u%04x", (unsigned)*p);
        else m7_str_add(b, "%c", *p);
    }
    m7_str_add(b, "\"");
}

static void
m7_str_real(m7_str_t *b, double v)
{
    if (isfinite(v)) m7_str_add(b, "%.17g", v);
    else m7_str_add(b, "null");
}

/* --- Instance files ----------------------------------------------------------------------------- */

int
m7_inst_load(const char *path, m7_inst_t *I)
{
    memset(I, 0, sizeof(*I));
    FILE *f = fopen(path, "r");
    if (f == NULL) {
        fprintf(stderr, "glimdd_m7: cannot read the instance %s\n", path);
        return 1;
    }
    uint32_t cap = 0, lineno = 0;
    static char buf[65536] = { 0 };   /* the main thread's, once per run */
    static char *toks[4096] = { NULL };
    while (fgets(buf, sizeof(buf), f) != NULL) {
        lineno++;
        const size_t len = strlen(buf);
        if (len + 1 == sizeof(buf) && buf[len - 1] != '\n') {
            fprintf(stderr, "glimdd_m7: %s:%u: line too long\n", path, lineno);
            fclose(f);
            return 1;
        }
        char *hash = strchr(buf, '#');
        if (hash != NULL) *hash = '\0';
        uint32_t nt = 0;
        for (char *t = strtok(buf, " \t\r\n"); t != NULL; t = strtok(NULL, " \t\r\n")) {
            if (nt == 4096) {
                fprintf(stderr, "glimdd_m7: %s:%u: more than 4096 tokens\n", path, lineno);
                fclose(f);
                return 1;
            }
            toks[nt++] = t;
        }
        if (nt == 0) continue;
        if (I->nlines == cap) {
            cap = cap ? 2 * cap : 64;
            m7_line_t *l = (m7_line_t *)realloc(I->lines, cap * sizeof(m7_line_t));
            if (l == NULL) {
                fprintf(stderr, "glimdd_m7: out of memory\n");
                exit(1);
            }
            I->lines = l;
        }
        m7_line_t *L = &I->lines[I->nlines++];
        L->ntok = nt;
        L->lineno = lineno;
        L->tok = (char **)m7_alloc(nt * sizeof(char *));
        for (uint32_t i = 0; i < nt; i++) {
            const size_t tl = strlen(toks[i]);
            L->tok[i] = (char *)m7_alloc(tl + 1);
            memcpy(L->tok[i], toks[i], tl + 1);
        }
    }
    fclose(f);
    return 0;
}

void
m7_inst_free(m7_inst_t *I)
{
    for (uint32_t i = 0; i < I->nlines; i++) {
        for (uint32_t j = 0; j < I->lines[i].ntok; j++) free(I->lines[i].tok[j]);
        free(I->lines[i].tok);
    }
    free(I->lines);
    memset(I, 0, sizeof(*I));
}

const m7_line_t *
m7_inst_find(const m7_inst_t *I, const char *key)
{
    for (uint32_t i = 0; i < I->nlines; i++)
        if (strcmp(I->lines[i].tok[0], key) == 0) return &I->lines[i];
    return NULL;
}

static bool
m7_parse_int(const char *s, int64_t lo, int64_t hi, int64_t *out)
{
    if (s == NULL || *s == '\0') return false;
    char *end = NULL;
    const long long v = strtoll(s, &end, 10);
    if (*end != '\0' || v < lo || v > hi) return false;
    *out = (int64_t)v;
    return true;
}

bool
m7_tok_int(const m7_line_t *L, uint32_t i, int64_t lo, int64_t hi, int64_t *out)
{
    if (i < L->ntok && m7_parse_int(L->tok[i], lo, hi, out)) return true;
    fprintf(stderr, "glimdd_m7: instance line %u ('%s'): token %u is not an integer in [%" PRId64 ", %" PRId64 "]\n",
            L->lineno, L->tok[0], i, lo, hi);
    return false;
}

/* --- The run's options and record ----------------------------------------------------------------- */

const char *
m7_param(const m7_run_t *R, const char *key)
{
    for (uint32_t i = 0; i < R->nparams; i++)
        if (strcmp(R->param_key[i], key) == 0) return R->param_val[i];
    return NULL;
}

bool
m7_param_int(const m7_run_t *R, const char *key, int64_t lo, int64_t hi, int64_t def, int64_t *out)
{
    const char *v = m7_param(R, key);
    if (v == NULL) {
        *out = def;
        return true;
    }
    if (m7_parse_int(v, lo, hi, out)) return true;
    fprintf(stderr, "glimdd_m7: --param %s=%s is not an integer in [%" PRId64 ", %" PRId64 "]\n", key, v, lo, hi);
    return false;
}

double
m7_elapsed(const m7_run_t *R)
{
    return m7_now() - R->t0;
}

bool
m7_past_deadline(m7_run_t *R)
{
    if (R->deadline_s > 0 && m7_elapsed(R) > R->deadline_s) R->timed_out = true;
    return R->timed_out;
}

void
m7_check(m7_run_t *R, const char *name, bool ok)
{
    for (uint32_t i = 0; i < R->nchecks; i++)
        if (strcmp(R->check_name[i], name) == 0) {
            R->check_ok[i] = R->check_ok[i] && ok;
            return;
        }
    if (R->nchecks == M7_MAX_CHECKS) {
        fprintf(stderr, "glimdd_m7: more than %d checks\n", M7_MAX_CHECKS);
        exit(1);
    }
    R->check_name[R->nchecks] = name;
    R->check_ok[R->nchecks++] = ok;
}

static void
m7_extra_key(m7_run_t *R, const char *key, m7_str_t *b)
{
    b->s = R->extra;
    b->len = R->extra_len;
    b->cap = R->extra_cap;
    if (b->len != 0) m7_str_add(b, ",");
    m7_str_json(b, key);
    m7_str_add(b, ":");
}

static void
m7_extra_done(m7_run_t *R, const m7_str_t *b)
{
    R->extra = b->s;
    R->extra_len = b->len;
    R->extra_cap = b->cap;
}

void
m7_extra_int(m7_run_t *R, const char *key, int64_t v)
{
    m7_str_t b;
    m7_extra_key(R, key, &b);
    m7_str_add(&b, "%" PRId64, v);
    m7_extra_done(R, &b);
}

void
m7_extra_real(m7_run_t *R, const char *key, double v)
{
    m7_str_t b;
    m7_extra_key(R, key, &b);
    m7_str_real(&b, v);
    m7_extra_done(R, &b);
}

void
m7_extra_str(m7_run_t *R, const char *key, const char *v)
{
    m7_str_t b;
    m7_extra_key(R, key, &b);
    m7_str_json(&b, v);
    m7_extra_done(R, &b);
}

void
m7_extra_json(m7_run_t *R, const char *key, const char *json)
{
    m7_str_t b;
    m7_extra_key(R, key, &b);
    m7_str_add(&b, "%s", json);
    m7_extra_done(R, &b);
}

/* --- Weights and edges -------------------------------------------------------------------------------- */

EVBDD_WGT
m7_omega(uint32_t m, uint32_t j)
{
    EVBDD_WGT w0 = EVBDD_ONE, w1 = EVBDD_ONE;
    glimdd_dcode_weights(glimdd_dcode_phase(m, j % m), &w0, &w1);
    return w1;
}

EVBDD_WGT
m7_inv_sqrt2_pow(uint32_t e)
{
    if (e > 124) {
        fprintf(stderr, "glimdd_m7: 2^(-%u/2) is out of range\n", e);
        exit(1);
    }
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        if (e % 2 == 0) return qisq2_lookup(1, 1UL << (e / 2), 0, 1, 0, 1, 0, 1);
        return qisq2_lookup(0, 1, 1, 1UL << ((e + 1) / 2), 0, 1, 0, 1);
    }
    const double v = (e % 2 == 0) ? ldexp(1.0, -(int)(e / 2)) : ldexp(M7_SQRT1_2, -(int)(e / 2));
    return complex_lookup(v, 0.0);
}

bool
m7_same_edge(LIMDD a, LIMDD b)
{
    if (a == b) return true;
    if (sylvan_get_edge_weight_type() == WGT_QISQ2 || limdd_edge_is_zero(a) || limdd_edge_is_zero(b)) return false;
    if (limdd_target(a) != limdd_target(b)) return false;
    const LIMDD_LIM la = limdd_label(a), lb = limdd_label(b);
    if (glimdd_lim_body(la) != glimdd_lim_body(lb)) return false;
    const complex_t x = weight_as_complex(glimdd_lim_weight(la)), y = weight_as_complex(glimdd_lim_weight(lb));
    return hypot(x.r - y.r, x.i - y.i) <= 1e-9 * fmax(1.0, hypot(x.r, x.i));
}

/* --- Builds ------------------------------------------------------------------------------------------------ */

static size_t *m7_quasi_buf;   /* the peak's level counts; the main thread's, read on the one worker that builds */

void
m7_build_begin(m7_run_t *R, const char *name)
{
    if (R->cur != NULL) {
        fprintf(stderr, "glimdd_m7: build %s begun inside build %s\n", name, R->cur->name);
        exit(1);
    }
    if (R->nbuilds == M7_MAX_BUILDS) {
        fprintf(stderr, "glimdd_m7: more than %d builds\n", M7_MAX_BUILDS);
        exit(1);
    }
    m7_build_t *B = &R->builds[R->nbuilds++];
    memset(B, 0, sizeof(*B));
    B->name = name;
    B->n = R->n;
    B->wall_s = m7_now();
    R->cur = B;
}

/* The labels of the stored nodes' edges: a walk with a memo of the nodes met. */
typedef struct {
    LIMDD_TARG *t;
    size_t cap, used;
} m7_seen_t;

static uint64_t
m7_mix(uint64_t z)
{
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

/* Whether t was met before; marks it met. */
static bool
m7_seen(m7_seen_t *S, LIMDD_TARG t)
{
    if (2 * (S->used + 1) > S->cap) {
        m7_seen_t G = { NULL, S->cap ? 2 * S->cap : 1024, 0 };
        G.t = (LIMDD_TARG *)m7_alloc(G.cap * sizeof(LIMDD_TARG));
        for (size_t i = 0; i < S->cap; i++)
            if (S->t[i] != 0) (void)m7_seen(&G, S->t[i]);
        free(S->t);
        *S = G;
    }
    size_t i = (size_t)m7_mix(t) & (S->cap - 1);
    while (S->t[i] != 0) {
        if (S->t[i] == t) return true;
        i = (i + 1) & (S->cap - 1);
    }
    S->t[i] = t;
    S->used++;
    return false;
}

static void
m7_label_stats(LIMDD_LIM l, uint32_t *nnz, bool *has_x)
{
    *nnz = 0;
    *has_x = false;
    if (l == LIMDD_LIM_IDENTITY) return;
    uint32_t top = 0;
    bool has_low = false;
    glimdd_lim_summary(l, &top, has_x, &has_low, nnz);
}

static void
m7_walk(m7_build_t *B, m7_seen_t *S, LIMDD_TARG t)
{
    if (t == LIMDD_TERMINAL || m7_seen(S, t)) return;
    const LIMDD e[2] = { limdd_node_low(t), limdd_node_high(t) };
    for (int c = 0; c < 2; c++) {
        if (limdd_edge_is_zero(e[c])) continue;
        uint32_t nnz = 0;
        bool x = false;
        m7_label_stats(limdd_label(e[c]), &nnz, &x);
        B->labels++;
        B->label_nnz_sum += nnz;
        if (nnz > B->label_nnz_max) B->label_nnz_max = nnz;
        m7_walk(B, S, limdd_target(e[c]));
    }
}

void
m7_build_end(m7_run_t *R, LIMDD e)
{
    m7_build_t *B = R->cur;
    if (B == NULL) {
        fprintf(stderr, "glimdd_m7: m7_build_end outside a build\n");
        exit(1);
    }
    const uint32_t n = R->n;
    B->stored = (size_t *)m7_alloc(n * sizeof(size_t));
    B->quasi = (size_t *)m7_alloc(n * sizeof(size_t));
    B->quasi_total = limdd_quasi_counts(e, B->stored, B->quasi, n);
    B->stored_total = 0;
    for (uint32_t i = 0; i < n; i++) B->stored_total += B->stored[i];
    B->width = limdd_width(e, n);
    B->terminal = !limdd_edge_is_zero(e) && limdd_target(e) == LIMDD_TERMINAL;
    if (!limdd_edge_is_zero(e)) {
        uint32_t nnz = 0;
        bool x = false;
        m7_label_stats(limdd_label(e), &nnz, &x);
        B->root_nnz = nnz;
        B->root_x = x;
        m7_seen_t S = { NULL, 0, 0 };
        m7_walk(B, &S, limdd_target(e));
        free(S.t);
    }
    B->wall_s = m7_now() - B->wall_s;
    B->done = true;
    R->cur = NULL;
}

/* --- Gates ----------------------------------------------------------------------------------------------- */

static m7_build_t *
m7_cur(m7_run_t *R)
{
    if (R->cur == NULL) {
        fprintf(stderr, "glimdd_m7: a gate outside a build\n");
        exit(1);
    }
    return R->cur;
}

bool
m7_step(m7_run_t *R, LIMDD *state, bool root)
{
    m7_build_t *B = m7_cur(R);
    B->gates++;
    if (root) B->root_label_gates++;
    else B->recursive_gates++;
    if (R->count_every != 0 && B->gates % R->count_every == 0) {
        const uint64_t c = limdd_countnodes(*state);
        if (c > B->peak_nodes) B->peak_nodes = c;
        const uint64_t cq = limdd_quasi_counts(*state, NULL, m7_quasi_buf, R->n);
        if (cq > B->peak_quasi) B->peak_quasi = cq;
    }
    if (limdd_gc_wanted()) {
        RUN(limdd_gc);   /* inline on this worker (lace_run_task) */
        B->collections++;
    }
    return !m7_past_deadline(R);
}

bool
m7_phase(m7_run_t *R, LIMDD *state, const uint32_t *qubits, uint32_t nq, uint32_t m, uint32_t j)
{
    (void)m7_cur(R);
    if (nq < 1 || nq > 4) {
        fprintf(stderr, "glimdd_m7: a phase on %u qubits (1 to 4)\n", nq);
        exit(1);
    }
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = LIMDD_GATE_PHASE;
    d.nq = nq;
    for (uint32_t i = 0; i < nq; i++) d.qubits[i] = qubits[i];
    d.m = m;
    d.j = j;
    const LIMDD_LIM L = glimdd_gate_label(&d);
    if (L != 0) *state = glimdd_apply_label(*state, L);
    else *state = glimdd_phase_gate(*state, qubits, nq, m, j);
    return m7_step(R, state, L != 0);
}

bool
m7_x(m7_run_t *R, LIMDD *state, uint32_t target)
{
    (void)m7_cur(R);
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = LIMDD_GATE_X;
    d.nq = 1;
    d.qubits[0] = target;
    const LIMDD_LIM L = glimdd_gate_label(&d);
    if (L != 0) *state = glimdd_apply_label(*state, L);
    else *state = glimdd_gate(*state, GATEID_X, target, R->n);
    return m7_step(R, state, L != 0);
}

bool
m7_gate(m7_run_t *R, LIMDD *state, uint32_t gateid, uint32_t target)
{
    (void)m7_cur(R);
    *state = glimdd_gate(*state, gateid, target, R->n);
    return m7_step(R, state, false);
}

bool
m7_cgate(m7_run_t *R, LIMDD *state, uint32_t gateid, const uint32_t *controls, uint32_t nc, uint32_t target)
{
    (void)m7_cur(R);
    *state = glimdd_cgate(*state, gateid, controls, nc, target, R->n);
    return m7_step(R, state, false);
}

bool
m7_swap(m7_run_t *R, LIMDD *state, uint32_t a, uint32_t b)
{
    (void)m7_cur(R);
    *state = glimdd_swap(*state, a, b, R->n);
    return m7_step(R, state, false);
}

/* --- The record --------------------------------------------------------------------------------------- */

static glimdd_gstats_t m7_counters;
static size_t m7_cells[3];
static int m7_family_rc;

static void
m7_levels(m7_str_t *b, const size_t *v, uint32_t n)
{
    m7_str_add(b, "[");
    for (uint32_t i = 0; i < n; i++) m7_str_add(b, "%s%zu", i ? "," : "", v[i]);
    m7_str_add(b, "]");
}

static const char *
m7_status(const m7_run_t *R)
{
    if (m7_family_rc != 0) return "error";
    if (R->timed_out) return "timeout";
    return "finished";
}

static void
m7_record(const m7_run_t *R, m7_str_t *b)
{
    m7_str_add(b, "{\"schema\":\"m7/1\",\"family\":");
    m7_str_json(b, R->family->name);
    m7_str_add(b, ",\"owner\":");
    m7_str_json(b, R->family->owner);
    m7_str_add(b, ",\"tag\":");
    m7_str_json(b, R->tag);
    m7_str_add(b, ",\"instance\":");
    if (R->instance_path != NULL) m7_str_json(b, R->instance_path);
    else m7_str_add(b, "null");
    m7_str_add(b, ",\"seed\":%" PRIu64 ",\"params\":{", R->seed);
    for (uint32_t i = 0; i < R->nparams; i++) {
        if (i) m7_str_add(b, ",");
        m7_str_json(b, R->param_key[i]);
        m7_str_add(b, ":");
        m7_str_json(b, R->param_val[i]);
    }
    m7_str_add(b, "},\"n\":%u,\"group\":{\"k\":%u,\"q\":%u,\"x\":%s}", R->n, R->spec.k, R->spec.q, R->spec.x ? "true" : "false");
    static const char *const merging[3] = { "exact", "hybrid", "abs" };
    m7_str_add(b, ",\"weights\":\"%s\",\"merging\":\"%s\",\"tol\":{\"abs\":", R->exact ? "qisq2" : "complex", merging[R->merging]);
    m7_str_real(b, R->abs_tol);
    m7_str_add(b, ",\"rel\":");
    m7_str_real(b, R->rel_tol);
    m7_str_add(b, ",\"zero\":");
    m7_str_real(b, R->zero_tol);
    m7_str_add(b, "},\"l2\":%s,\"workers\":%u,\"pauli_words\":%d", R->l2 ? "true" : "false", R->workers, (int)LIMDD_PAULI_WORDS);
    m7_str_add(b, ",\"tables\":{\"nodes\":%u,\"lim\":%u,\"body\":%u,\"stab\":%u,\"wgt\":%u,\"sylvan\":%u,\"cache\":%u}", R->log_nodes,
               R->log_lim, R->log_body, R->log_stab, R->log_wgt, R->log_sylvan, R->log_cache);
    m7_str_add(b, ",\"status\":\"%s\",\"builds\":{", m7_status(R));
    for (uint32_t i = 0; i < R->nbuilds; i++) {
        const m7_build_t *B = &R->builds[i];
        if (i) m7_str_add(b, ",");
        m7_str_json(b, B->name);
        m7_str_add(b, ":{\"done\":%s", B->done ? "true" : "false");
        if (B->done) {
            m7_str_add(b, ",\"stored\":");
            m7_levels(b, B->stored, B->n);
            m7_str_add(b, ",\"quasi\":");
            m7_levels(b, B->quasi, B->n);
            m7_str_add(b, ",\"stored_total\":%zu,\"quasi_total\":%zu,\"width\":%zu,\"terminal\":%s", B->stored_total, B->quasi_total,
                       B->width, B->terminal ? "true" : "false");
            m7_str_add(b, ",\"root_nnz\":%u,\"root_x\":%s,\"labels\":%" PRIu64 ",\"label_nnz_sum\":%" PRIu64 ",\"label_nnz_max\":%" PRIu64,
                       B->root_nnz, B->root_x ? "true" : "false", B->labels, B->label_nnz_sum, B->label_nnz_max);
            m7_str_add(b, ",\"wall_s\":");
            m7_str_real(b, B->wall_s);
        }
        m7_str_add(b, ",\"gates\":%" PRIu64 ",\"root_label_gates\":%" PRIu64 ",\"recursive_gates\":%" PRIu64 ",\"collections\":%" PRIu64,
                   B->gates, B->root_label_gates, B->recursive_gates, B->collections);
        if (R->count_every != 0 && B->gates != 0)
            m7_str_add(b, ",\"peak_nodes\":%" PRIu64 ",\"peak_quasi\":%" PRIu64, B->peak_nodes, B->peak_quasi);
        else m7_str_add(b, ",\"peak_nodes\":null,\"peak_quasi\":null");
        m7_str_add(b, "}");
    }
    m7_str_add(b, "},\"checks\":{");
    for (uint32_t i = 0; i < R->nchecks; i++) {
        if (i) m7_str_add(b, ",");
        m7_str_json(b, R->check_name[i]);
        m7_str_add(b, ":%s", R->check_ok[i] ? "true" : "false");
    }
    m7_str_add(b, "},\"counters\":{");
    const char *sep = "";
#define M7_COUNTER(f)                                                         \
    m7_str_add(b, "%s\"%s\":%" PRIu64, sep, #f, m7_counters.f);               \
    sep = ",";
    GLIMDD_GSTATS_FIELDS(M7_COUNTER)
#undef M7_COUNTER
    m7_str_add(b, "},\"cells\":{\"body\":%zu,\"lim\":%zu,\"stab\":%zu}", m7_cells[0], m7_cells[1], m7_cells[2]);
    m7_str_add(b, ",\"extra\":{%s}", R->extra == NULL ? "" : R->extra);
    m7_str_add(b, ",\"wall_s\":");
    m7_str_real(b, m7_elapsed(R));
    m7_str_add(b, "}\n");
}

/* --- The session --------------------------------------------------------------------------------------- */

TASK_1(int, m7_session_task, m7_run_t *, R)
{
    limdd_nodes_init_with(glimdd_group(R->spec), R->n, (size_t)1 << R->log_nodes, (size_t)1 << R->log_body,
                          (size_t)1 << R->log_lim, (size_t)1 << R->log_stab);
    limdd_set_l2(R->l2);
    R->l2 = limdd_get_l2();     /* what the session reads nodes by */
    m7_family_rc = R->family->run(R);
    if (R->cur != NULL) R->cur = NULL;   /* a build cut short: done = false in the record */
    glimdd_gstats_read(&m7_counters);
    glimdd_table_counts(&m7_cells[0], &m7_cells[1], &m7_cells[2]);
    limdd_set_l2(false);
    limdd_nodes_quit();
    return 0;
}

/* --- Options --------------------------------------------------------------------------------------------- */

static const m7_family_t *const m7_tables[2] = { m7_fam_diag, m7_fam_struct };

static const m7_family_t *
m7_find_family(const char *name)
{
    for (int t = 0; t < 2; t++)
        for (const m7_family_t *f = m7_tables[t]; f->name != NULL; f++)
            if (strcmp(f->name, name) == 0) return f;
    return NULL;
}

static void
m7_usage(const char *msg, const char *arg)
{
    fprintf(stderr, "glimdd_m7: %s%s%s\n", msg, arg ? ": " : "", arg ? arg : "");
    fprintf(stderr, "usage: glimdd_m7 --family=NAME --group=K,Q[,x] [options] (see m7_core.c); glimdd_m7 --list\n");
    exit(1);
}

/* The value of --key=VALUE when arg is that option, else NULL. */
static const char *
m7_opt(const char *arg, const char *key)
{
    const size_t n = strlen(key);
    if (strncmp(arg, key, n) == 0 && arg[n] == '=') return arg + n + 1;
    return NULL;
}

static uint32_t
m7_opt_log(const char *v, const char *what)
{
    int64_t x = 0;
    if (!m7_parse_int(v, 12, 40, &x)) m7_usage("a table size is log2 of buckets, 12 to 40", what);
    return (uint32_t)x;
}

static double
m7_opt_real(const char *v, const char *what)
{
    char *end = NULL;
    const double x = strtod(v, &end);
    if (v[0] == '\0' || *end != '\0' || !isfinite(x) || x < 0) m7_usage("not a nonnegative number", what);
    return x;
}

static bool
m7_parse_group(const char *s, limdd_group_spec_t *g)
{
    char buf[64] = { 0 };
    const size_t len = strlen(s);
    if (len >= sizeof(buf)) return false;
    memcpy(buf, s, len + 1);
    char *f[4] = { NULL, NULL, NULL, NULL };
    int nf = 0;
    for (char *p = buf, *t; nf < 4; p = NULL) {
        t = strtok(p, ",");
        if (t == NULL) break;
        f[nf++] = t;
    }
    int64_t k = 0, q = 0;
    if (nf < 2 || nf > 3 || !m7_parse_int(f[0], 0, 6, &k) || !m7_parse_int(f[1], 1, 65536, &q)) return false;
    if (nf == 3 && strcmp(f[2], "x") != 0 && strcmp(f[2], "X") != 0) return false;
    g->k = (uint32_t)k;
    g->q = (uint32_t)q;
    g->x = nf == 3;
    return true;
}

int
main(int argc, char *argv[])
{
    static m7_run_t R;
    memset(&R, 0, sizeof(R));
    R.t0 = m7_now();
    R.abs_tol = 1e-14;
    R.rel_tol = 1e-12;
    R.zero_tol = 0.0;
    R.merging = M7_MERGE_HYBRID;
    R.workers = 1;
    R.log_nodes = 18;
    R.log_lim = 20;
    R.log_body = 20;
    R.log_stab = 18;
    R.log_wgt = 20;
    R.log_sylvan = 18;
    R.log_cache = 20;
    R.count_every = 1;
    R.tag = "";
    const char *family = NULL, *weights = NULL, *merging = NULL, *out = NULL;
    bool group_set = false, strict = false, list = false;
    int64_t expect_total = -1;

    for (int a = 1; a < argc; a++) {
        const char *s = argv[a], *v;
        if ((v = m7_opt(s, "--family")) != NULL) family = v;
        else if ((v = m7_opt(s, "--group")) != NULL) {
            if (!m7_parse_group(v, &R.spec)) m7_usage("--group takes K,Q[,x] with K 0 to 6 and Q 1 to 65536", v);
            group_set = true;
        }
        else if ((v = m7_opt(s, "--weights")) != NULL) weights = v;
        else if ((v = m7_opt(s, "--merging")) != NULL) merging = v;
        else if ((v = m7_opt(s, "--tol")) != NULL) R.abs_tol = m7_opt_real(v, s);
        else if ((v = m7_opt(s, "--rel-tol")) != NULL) R.rel_tol = m7_opt_real(v, s);
        else if ((v = m7_opt(s, "--zero-tol")) != NULL) R.zero_tol = m7_opt_real(v, s);
        else if (strcmp(s, "--l2") == 0) R.l2 = true;
        else if ((v = m7_opt(s, "--workers")) != NULL) {
            int64_t w = 0;
            if (!m7_parse_int(v, 1, 64, &w)) m7_usage("--workers takes 1 to 64", v);
            R.workers = (unsigned)w;
        }
        else if ((v = m7_opt(s, "--nodes")) != NULL) R.log_nodes = m7_opt_log(v, s);
        else if ((v = m7_opt(s, "--lim")) != NULL) R.log_lim = m7_opt_log(v, s);
        else if ((v = m7_opt(s, "--body")) != NULL) R.log_body = m7_opt_log(v, s);
        else if ((v = m7_opt(s, "--stab")) != NULL) R.log_stab = m7_opt_log(v, s);
        else if ((v = m7_opt(s, "--wgt")) != NULL) R.log_wgt = m7_opt_log(v, s);
        else if ((v = m7_opt(s, "--sylvan")) != NULL) R.log_sylvan = m7_opt_log(v, s);
        else if ((v = m7_opt(s, "--cache")) != NULL) R.log_cache = m7_opt_log(v, s);
        else if ((v = m7_opt(s, "--instance")) != NULL) R.instance_path = v;
        else if ((v = m7_opt(s, "--seed")) != NULL) {
            char *end = NULL;
            R.seed = (uint64_t)strtoull(v, &end, 10);
            if (v[0] < '0' || v[0] > '9' || *end != '\0') m7_usage("--seed takes a decimal integer", v);
        }
        else if ((v = m7_opt(s, "--param")) != NULL) {
            const char *eq = strchr(v, '=');
            if (eq == NULL || eq == v) m7_usage("--param takes KEY=VALUE", v);
            if (R.nparams == M7_MAX_PARAMS) m7_usage("too many --param", v);
            char *key = (char *)m7_alloc((size_t)(eq - v) + 1);
            memcpy(key, v, (size_t)(eq - v));
            R.param_key[R.nparams] = key;
            R.param_val[R.nparams++] = eq + 1;
        }
        else if ((v = m7_opt(s, "--deadline")) != NULL) R.deadline_s = m7_opt_real(v, s);
        else if ((v = m7_opt(s, "--count-every")) != NULL) {
            int64_t c = 0;
            if (!m7_parse_int(v, 0, INT64_C(1) << 31, &c)) m7_usage("--count-every takes 0 or more", v);
            R.count_every = (uint32_t)c;
        }
        else if ((v = m7_opt(s, "--tag")) != NULL) R.tag = v;
        else if ((v = m7_opt(s, "--out")) != NULL) out = v;
        else if (strcmp(s, "--strict") == 0) strict = true;
        else if ((v = m7_opt(s, "--expect-stored-total")) != NULL) {
            if (!m7_parse_int(v, 0, INT64_MAX, &expect_total)) m7_usage("--expect-stored-total takes 0 or more", v);
        }
        else if (strcmp(s, "--list") == 0) list = true;
        else m7_usage("unknown option", s);
    }

    if (list) {
        for (int t = 0; t < 2; t++)
            for (const m7_family_t *f = m7_tables[t]; f->name != NULL; f++) printf("%-8s %-10s %s\n", f->name, f->owner, f->about);
        return 0;
    }
    if (family == NULL) m7_usage("--family is needed", NULL);
    R.family = m7_find_family(family);
    if (R.family == NULL) m7_usage("no such family (--list names them)", family);
    if (!group_set) m7_usage("--group is needed", NULL);
    if (weights == NULL) R.exact = 8 % R.spec.q == 0;
    else if (strcmp(weights, "qisq2") == 0) R.exact = true;
    else if (strcmp(weights, "complex") == 0) R.exact = false;
    else m7_usage("--weights takes qisq2 or complex", weights);
    if (R.exact && 8 % R.spec.q != 0) m7_usage("qisq2 weights take a Q that divides 8", NULL);
    if (R.exact) R.merging = M7_MERGE_EXACT;
    else if (merging == NULL || strcmp(merging, "hybrid") == 0) R.merging = M7_MERGE_HYBRID;
    else if (strcmp(merging, "abs") == 0) R.merging = M7_MERGE_ABS;
    else m7_usage("--merging takes hybrid or abs", merging);
    if (R.l2 && R.exact) m7_usage("--l2 takes complex weights", NULL);
    if (R.instance_path != NULL && m7_inst_load(R.instance_path, &R.inst) != 0) return 1;

    if (R.family->prepare(&R) != 0) return 1;
    const uint32_t most = LIMDD_MAX_QUBITS < 255 ? LIMDD_MAX_QUBITS : 255;
    if (R.n < 1 || R.n > most) {
        fprintf(stderr, "glimdd_m7: %u qubits; this build takes 1 to %u (LIMDD_PAULI_WORDS=%d)\n", R.n, most, (int)LIMDD_PAULI_WORDS);
        return 1;
    }
    m7_quasi_buf = (size_t *)m7_alloc(R.n * sizeof(size_t));

    lace_start(R.workers, 0);
    sylvan_set_sizes((size_t)1 << R.log_sylvan, (size_t)1 << R.log_sylvan, (size_t)1 << R.log_cache, (size_t)1 << R.log_cache);
    sylvan_init_package();
    if (R.family->needs_bdd) sylvan_init_bdd();
    /* The rule decides how a weight is hashed: before the table is made (the runner's order). */
    if (R.merging == M7_MERGE_HYBRID) sylvan_edge_weights_set_hybrid_tolerance(R.rel_tol, R.zero_tol);
    qsylvan_init_simulator((size_t)1 << R.log_wgt, (size_t)1 << R.log_wgt, R.abs_tol, R.exact ? QISQ2_MAP : COMP_HASHMAP, NORM_LOW);
    (void)RUN(m7_session_task, &R);
    sylvan_quit();
    lace_stop();

    m7_str_t b = { NULL, 0, 0 };
    m7_record(&R, &b);
    FILE *f = out == NULL ? stdout : fopen(out, "a");
    if (f == NULL) {
        fprintf(stderr, "glimdd_m7: cannot append to %s\n", out);
        return 1;
    }
    fputs(b.s, f);
    if (f != stdout) fclose(f);
    else fflush(stdout);

    int rc = m7_family_rc != 0 ? 1 : 0;
    for (uint32_t i = 0; i < R.nchecks; i++)
        if (strict && !R.check_ok[i]) {
            fprintf(stderr, "glimdd_m7: check %s failed\n", R.check_name[i]);
            if (rc == 0) rc = 2;
        }
    if (expect_total >= 0) {
        uint32_t done = 0;
        for (uint32_t i = 0; i < R.nbuilds; i++) {
            if (!R.builds[i].done) continue;
            done++;
            if (R.builds[i].stored_total != (size_t)expect_total) {
                fprintf(stderr, "glimdd_m7: build %s stores %zu nodes, expected %" PRId64 "\n", R.builds[i].name, R.builds[i].stored_total,
                        expect_total);
                if (rc == 0) rc = 3;
            }
        }
        if (done == 0 && rc == 0) rc = 3;
    }
    for (uint32_t i = 0; i < R.nbuilds; i++) {
        free(R.builds[i].stored);
        free(R.builds[i].quasi);
    }
    for (uint32_t i = 0; i < R.nparams; i++) free((void *)R.param_key[i]);
    free(R.extra);
    free(b.s);
    free(m7_quasi_buf);
    m7_inst_free(&R.inst);
    return rc;
}
