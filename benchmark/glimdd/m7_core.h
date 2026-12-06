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
 * The experiment driver of milestone M7 (glimdd_m7): the common core that the family files use.
 *
 * One process makes one run: it reads its options and its instance file, opens one session of the
 * group G(K,Q) or G(K,Q,X) on the family's number of qubits, lets the family build its states
 * (each a named "build"), and prints one JSON line (schema "m7/1") with every build's per-level
 * stored and quasi counts. The merging rule of float weights is chosen once per process, before
 * the weight table exists, and the library stops the process on a full table, so a run that does
 * not finish leaves no line: benchmark/glimdd/m7_run.py writes that record from the exit status.
 *
 * A family is an entry of a table in its own file (fam_diag.c, fam_struct.c): prepare reads the
 * instance off Lace and sets the number of qubits; run builds the states inside the session, on a
 * Lace worker. The core owns everything else: options, the session, the gate helpers that count
 * root-label and recursive gates and the peak, the record and its JSON.
 */

#ifndef GLIMDD_M7_CORE_H
#define GLIMDD_M7_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include <lace.h>
#include <sylvan.h>

#include "qsylvan.h"
#include "qsylvan_limdd_group.h"
#include "qsylvan_limdd_node.h"

#ifdef __cplusplus
extern "C" {
#endif

/* --- Instance files ------------------------------------------------------------------------- */

/*
 * An instance file is text: one record per line, whitespace-separated tokens, the first token the
 * record's key; '#' starts a comment. Each family reads its own keys (design_m7.md, 2.2).
 */
typedef struct {
    uint32_t ntok;
    uint32_t lineno;
    char **tok;
} m7_line_t;

typedef struct {
    m7_line_t *lines;
    uint32_t nlines;
} m7_inst_t;

/** Reads path into I; 0 on success, else 1 with a message on stderr. */
int m7_inst_load(const char *path, m7_inst_t *I);
void m7_inst_free(m7_inst_t *I);
/** The first line whose key is key, or NULL. */
const m7_line_t *m7_inst_find(const m7_inst_t *I, const char *key);
/** Token i of L as an integer in [lo, hi]; false (with a message naming the line) otherwise. */
bool m7_tok_int(const m7_line_t *L, uint32_t i, int64_t lo, int64_t hi, int64_t *out);

/* --- The run ---------------------------------------------------------------------------------- */

#define M7_MAX_PARAMS 32
#define M7_MAX_BUILDS 8
#define M7_MAX_CHECKS 16

typedef enum { M7_MERGE_EXACT, M7_MERGE_HYBRID, M7_MERGE_ABS } m7_merging_t;

typedef struct m7_run m7_run_t;

typedef struct {
    const char *name;   /* --family */
    const char *owner;  /* the agent that owns the entry: fam-diag or fam-struct */
    const char *about;
    bool needs_bdd;     /* Sylvan's BDDs are initialised for it */
    int (*prepare)(m7_run_t *R);  /* off Lace, before the session: reads R->inst, sets R->n; 0 on success */
    int (*run)(m7_run_t *R);      /* in the session, on a Lace worker; 0 on success */
} m7_family_t;

/* The family tables, each ended by an entry whose name is NULL. */
extern const m7_family_t m7_fam_diag[];
extern const m7_family_t m7_fam_struct[];

/* One build's record; written by the core's calls only. */
typedef struct {
    const char *name;
    bool done;              /* m7_build_end reached */
    uint32_t n;
    size_t *stored, *quasi; /* per level, the terminal left out (limdd_quasi_counts) */
    size_t stored_total, quasi_total, width;
    bool terminal;          /* the edge points at the terminal: no node */
    uint32_t root_nnz;      /* nonzero digits of the root label */
    bool root_x;            /* the root label has an X-part */
    uint64_t labels, label_nnz_sum, label_nnz_max;  /* over the high labels of the stored nodes */
    uint64_t gates, root_label_gates, recursive_gates, collections;
    uint64_t peak_nodes, peak_quasi;   /* over the gates counted (--count-every) */
    double wall_s;
} m7_build_t;

struct m7_run {
    /* Options: read only for the families. */
    const m7_family_t *family;
    limdd_group_spec_t spec;
    bool exact;                 /* qisq2 weights */
    m7_merging_t merging;
    double abs_tol, rel_tol, zero_tol;
    bool l2;
    unsigned workers;
    uint32_t log_nodes, log_lim, log_body, log_stab, log_wgt, log_sylvan, log_cache;
    const char *instance_path;  /* NULL: no instance */
    m7_inst_t inst;
    uint64_t seed;
    double deadline_s;          /* wall seconds from the start; 0: none */
    uint32_t count_every;       /* peak counts every so many gates of a build; 0: never */
    const char *tag;
    const char *param_key[M7_MAX_PARAMS];
    const char *param_val[M7_MAX_PARAMS];
    uint32_t nparams;

    /* Set by the family's prepare. */
    uint32_t n;
    void *fam;                  /* the family's own data */

    /* The record (core). */
    double t0;
    bool timed_out;
    m7_build_t builds[M7_MAX_BUILDS];
    uint32_t nbuilds;
    m7_build_t *cur;
    const char *check_name[M7_MAX_CHECKS];
    bool check_ok[M7_MAX_CHECKS];
    uint32_t nchecks;
    char *extra;                /* rendered JSON members, comma-separated */
    size_t extra_len, extra_cap;
};

/** The value of --param key=value, or NULL. */
const char *m7_param(const m7_run_t *R, const char *key);
/** --param key as an integer in [lo, hi], def when absent; false (with a message) when malformed. */
bool m7_param_int(const m7_run_t *R, const char *key, int64_t lo, int64_t hi, int64_t def, int64_t *out);

/** Wall seconds since the run began. */
double m7_elapsed(const m7_run_t *R);
/** Whether the deadline has passed (and marks the run timed out if so). */
bool m7_past_deadline(m7_run_t *R);

/* --- Builds ----------------------------------------------------------------------------------- */

/** Starts a build of this name (a string literal or one that outlives the run). */
void m7_build_begin(m7_run_t *R, const char *name);
/**
 * Ends the build in progress with its final edge e, read at level 0: the per-level counts, the
 * width, the root label and the walk over the stored nodes' labels. On a worker; e protected or
 * no collection since it was made.
 */
void m7_build_end(m7_run_t *R, LIMDD e);

/*
 * Gates on the build in progress. *state is read at level 0 and protected by the caller. Each
 * counts the gate as root-label (glimdd_gate_label gave a label: glimdd_apply_label) or recursive,
 * then steps: the peak counts every --count-every gates, and a collection when the tables ask for
 * one. Each returns false once the deadline has passed; the family then stops building.
 */
bool m7_phase(m7_run_t *R, LIMDD *state, const uint32_t *qubits, uint32_t nq, uint32_t m, uint32_t j);
bool m7_x(m7_run_t *R, LIMDD *state, uint32_t target);
bool m7_gate(m7_run_t *R, LIMDD *state, uint32_t gateid, uint32_t target);
bool m7_cgate(m7_run_t *R, LIMDD *state, uint32_t gateid, const uint32_t *controls, uint32_t nc, uint32_t target);
bool m7_swap(m7_run_t *R, LIMDD *state, uint32_t a, uint32_t b);
/** The step after a gate a family applied itself (a counted gate: root says which kind). */
bool m7_step(m7_run_t *R, LIMDD *state, bool root);

/* --- Checks and extra fields ------------------------------------------------------------------ */

/** A named internal check (a string literal); a false one fails the run under --strict. */
void m7_check(m7_run_t *R, const char *name, bool ok);
/** Extra members of the record's "extra" object. */
void m7_extra_int(m7_run_t *R, const char *key, int64_t v);
void m7_extra_real(m7_run_t *R, const char *key, double v);
void m7_extra_str(m7_run_t *R, const char *key, const char *v);
/** A member whose value is JSON the caller rendered. */
void m7_extra_json(m7_run_t *R, const char *key, const char *json);

/* --- Weights and edges -------------------------------------------------------------------------- */

/** w_m^j as a weight of the session's table (exact on qisq2 where m divides 8; the library stops the run otherwise). */
EVBDD_WGT m7_omega(uint32_t m, uint32_t j);
/** 2^(-e/2), exact on qisq2, for e in [0, 124]. */
EVBDD_WGT m7_inv_sqrt2_pow(uint32_t e);
/** Two edges are one: by handle on exact weights; on floats one target, one label body, scalars within 1e-9. */
bool m7_same_edge(LIMDD a, LIMDD b);

#ifdef __cplusplus
}
#endif

#endif // GLIMDD_M7_CORE_H
