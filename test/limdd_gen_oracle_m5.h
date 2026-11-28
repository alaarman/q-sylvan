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
 * Oracles of milestone M5 (design_m5.md 0.1, 0.5 and 6), beside limdd_gen_oracle.h and the session
 * header, which M5 leaves as they are. Test code only, and independent of the library's gates: every
 * matrix here comes from the gate's definition, and a gate is applied to a dense vector entry by entry.
 *
 * Step V0 made this header with three things, V1 added the fourth, the membership decoder, and V2 the
 * fifth, the corpus; the steps whose parts need more add it here (the circuit generator at V5, the chi^2
 * thresholds at V6, the growth bounds, the |sum^n> states and the X-orbit witnesses at V7, the Pauli
 * differential's circuits at V8):
 *
 * - THE CATALOGUE (lgo5_gate): the gates the parts apply, by name, kind, number of qubits and the
 *   flag that says whether the gate runs on exact weights (qisq2), with its dense matrix on its own
 *   qubits (lgo5_matrix, doubles) and the same matrix as weights of the session's table
 *   (lgo5_matrix_wgt): the entries of gates[] for a gate the library names by an id, and for a phase
 *   w_m^j looked up by its value, exactly as a number of Q(zeta_8) on qisq2 (lgo5_omega_wgt), so that
 *   no index of a weight is kept in the catalogue (design 7.4, R5).
 * - DENSE APPLICATION (lgo5_apply_cx, lgo5_apply_wgt): a gate's matrix on chosen qubits of a dense
 *   vector of 2^n amplitudes, as doubles or as weights of the session's table (wgt_mul and wgt_add,
 *   exact on qisq2). Both vectors are in the library's basis order, bit j of an index for qubit j, as
 *   glimdd_from_amps reads its amplitudes; lgs_rev converts to the order of limdd_gen_oracle.h and
 *   lgs_dense, where qubit 0 is the most significant bit.
 * - THE PRNG (lgo5_rng_t): splitmix64 on a 64-bit state, for the seeded draws of the parts (design
 *   6.1's OP5 and 6.4).
 * - THE MEMBERSHIP DECODER (lgo5_decode, step V1): the note's lem:member read off a gate's dense matrix
 *   with limdd_gen_oracle.h's group and Moebius inversion, never by enumerating G (design 6.1's OP1);
 *   lgo5_to_oracle_order puts a placed gate's matrix in that header's order first.
 * - THE CORPUS (lgo5_state_cx, lgo5_state_wgt, step V2): design 6.2's states per (group, n), as doubles
 *   and as weights of the session's table (exact on qisq2), both from one set of seeded draws, so that a
 *   test builds a state and keeps its dense reference beside it.
 * - RANDOM CIRCUITS (lgo5_circuit, step V5): OP4's circuits of 4n gates, from the Clifford+T set or from
 *   design 6.1's generic set, each gate a row of the catalogue with its qubits and, for the gates that take
 *   angles, angles of its own.
 * - THE CHI^2 THRESHOLDS (lgo5_chi2_tail, lgo5_chi2_limit, step V6): the upper tail of the chi^2
 *   distribution with an integer number of degrees of freedom, in closed form, and the point above which a
 *   correct sampler's statistic lies with probability 1e-6 (design 6.1's OP5: 56.49 at df 15, 40.52 at df 7).
 * - GROWTH AND THEOREM 25 (step V7; design 2.7, 6.1's OP6 and OP7): the per-level factors of the note's
 *   prop:growth, c_i by its formula (lgo5_growth_c) and c*_i by its definition, the classes of the set V_i
 *   modulo LIMs, each pair decided by the membership decoder (lgo5_growth_cstar); design 2.7's pinned X-orbit
 *   witnesses (lgo5_witness_cx, lgo5_witness_wgt); and the note's |sum^n> of prop:thm25 (lgo5_sum_cx).
 * - THE ARTIFACT'S CIRCUITS (lgo5_art_circuit, step V8; design 6.4): random Clifford+T circuits by the sampling model of
 *   the exact-DD artifact, seed s on 3 + (s mod 10) qubits, each gate a row of the catalogue with its qubits and the
 *   library's gate id, for test_limdd_gen_circ.
 *
 * A gate's own qubits are numbered 0 to nq - 1 in the order a placement names them, and bit i of a
 * row or column index of its matrix is its qubit i. For a controlled gate the target is the last of
 * them and the controls come first; a phase is symmetric in its qubits.
 */

#ifndef LIMDD_GEN_ORACLE_M5_H
#define LIMDD_GEN_ORACLE_M5_H

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include <sylvan.h>

#include "qsylvan_gates.h"
#include "sylvan_edge_weights.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_oracle.h"

/* --- The PRNG ------------------------------------------------------------------------------ */

/** splitmix64's state. */
typedef struct {
    uint64_t s;
} lgo5_rng_t;

/** A generator started at seed. */
static inline lgo5_rng_t
lgo5_rng(uint64_t seed)
{
    lgo5_rng_t r;
    r.s = seed;
    return r;
}

/** The next 64 bits. */
static inline uint64_t
lgo5_next(lgo5_rng_t *r)
{
    uint64_t z = (r->s += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

/** A double in [0, 1), from the top 53 bits. */
static inline double
lgo5_uniform(lgo5_rng_t *r)
{
    return (double)(lgo5_next(r) >> 11) * 0x1.0p-53;
}

/** A number in [0, n), n >= 1, by the high half of a 64 by 32 bit product. */
static inline uint32_t
lgo5_below(lgo5_rng_t *r, uint32_t n)
{
    return (uint32_t)(((lgo5_next(r) >> 32) * (uint64_t)n) >> 32);
}

/* --- The catalogue -------------------------------------------------------------------------- */

/** What a gate of the catalogue is. */
typedef enum {
    LGO5_PHASE,   /* (R_m)^j with every other qubit a control: a diagonal, w_m^j where all nq bits are set, else 1 */
    LGO5_RZ,      /* rz at the angle 2 pi j / m: diag(w_2m^-j, w_2m^j) */
    LGO5_CRZ,     /* crz at the angle 2 pi j / m on (control, target): that rz on the target where the control is 1 */
    LGO5_CU,      /* a one-qubit gate u on the last qubit, controlled by the other nq - 1 (none for nq = 1) */
    LGO5_SWAP,    /* the exchange of its two qubits */
} lgo5_kind_t;

/** Where the one-qubit gate u of an LGO5_CU row comes from. */
typedef enum {
    LGO5_U_ID,    /* a gate of the library's table, by its id */
    LGO5_U_RX,    /* rx(angle[0]), by GATEID_Rx */
    LGO5_U_RY,    /* ry(angle[0]), by GATEID_Ry */
    LGO5_U_U3,    /* u(angle[0], angle[1], angle[2]), by GATEID_U */
} lgo5_ufrom_t;

/** A row of the catalogue. */
typedef struct {
    const char  *name;
    lgo5_kind_t  kind;
    uint32_t     nq;        /* 1 to 4 */
    uint32_t     m, j;      /* LGO5_PHASE, LGO5_RZ, LGO5_CRZ: the angle 2 pi j / m */
    lgo5_ufrom_t ufrom;     /* LGO5_CU */
    uint32_t     gateid;    /* LGO5_CU from the table: X, Y, H or sqrtX */
    double       angle[3];  /* LGO5_CU by a constructor: its angles */
    bool         exact;     /* its entries lie in Q(zeta_8), so it runs on qisq2 too (design 1.1) */
} lgo5_gate_t;

/** How many rows the catalogue has. */
#define LGO5_GATES 36

/**
 * Row i of the catalogue, or NULL past its end: the gates of design 1.1's brute-force check, in the
 * gates' order there. The one-qubit gates first (x, y, the phases z, s, sdg, t, tdg, p(3,1), p(16,1),
 * p(6,5), the rz at (4,1), (8,1), (16,3), then h, sx, rx, ry and a fixed generic u), then the two-qubit
 * ones (the controlled phases cz, cs, csdg, ct, cp(16,1), cp(3,1), crz at (2,1), (4,1), (8,3), cx, cy,
 * ch, a controlled generic u and swap), ccz, ccp(8,1), ccx and cccz. The generic gates have fixed
 * angles with no special value, so that a run can be repeated.
 */
static inline const lgo5_gate_t *
lgo5_gate(uint32_t i)
{
#define LGO5_P(nm, q, mm, jj, ex) { nm, LGO5_PHASE, q, mm, jj, LGO5_U_ID, 0, { 0, 0, 0 }, ex }
#define LGO5_R(nm, kd, q, mm, jj, ex) { nm, kd, q, mm, jj, LGO5_U_ID, 0, { 0, 0, 0 }, ex }
#define LGO5_I(nm, q, id, ex) { nm, LGO5_CU, q, 0, 0, LGO5_U_ID, id, { 0, 0, 0 }, ex }
#define LGO5_A(nm, q, fr, a0, a1, a2) { nm, LGO5_CU, q, 0, 0, fr, 0, { a0, a1, a2 }, false }
    static const lgo5_gate_t cat[LGO5_GATES] = {
        LGO5_I("x", 1, GATEID_X, true),
        LGO5_I("y", 1, GATEID_Y, true),
        LGO5_P("z", 1, 2, 1, true),
        LGO5_P("s", 1, 4, 1, true),
        LGO5_P("sdg", 1, 4, 3, true),
        LGO5_P("t", 1, 8, 1, true),
        LGO5_P("tdg", 1, 8, 7, true),
        LGO5_P("p(3,1)", 1, 3, 1, false),
        LGO5_P("p(16,1)", 1, 16, 1, false),
        LGO5_P("p(6,5)", 1, 6, 5, false),
        LGO5_R("rz(4,1)", LGO5_RZ, 1, 4, 1, true),
        LGO5_R("rz(8,1)", LGO5_RZ, 1, 8, 1, false),
        LGO5_R("rz(16,3)", LGO5_RZ, 1, 16, 3, false),
        LGO5_I("h", 1, GATEID_H, true),
        LGO5_I("sx", 1, GATEID_sqrtX, true),
        LGO5_A("rx", 1, LGO5_U_RX, 1.3, 0, 0),
        LGO5_A("ry", 1, LGO5_U_RY, 2.2, 0, 0),
        LGO5_A("u", 1, LGO5_U_U3, 1.1, 0.4, -0.7),
        LGO5_P("cz", 2, 2, 1, true),
        LGO5_P("cs", 2, 4, 1, true),
        LGO5_P("csdg", 2, 4, 3, true),
        LGO5_P("ct", 2, 8, 1, true),
        LGO5_P("cp(16,1)", 2, 16, 1, false),
        LGO5_P("cp(3,1)", 2, 3, 1, false),
        LGO5_R("crz(2,1)", LGO5_CRZ, 2, 2, 1, true),
        LGO5_R("crz(4,1)", LGO5_CRZ, 2, 4, 1, true),
        LGO5_R("crz(8,3)", LGO5_CRZ, 2, 8, 3, false),
        LGO5_I("cx", 2, GATEID_X, true),
        LGO5_I("cy", 2, GATEID_Y, true),
        LGO5_I("ch", 2, GATEID_H, true),
        LGO5_A("cu", 2, LGO5_U_U3, 0.9, -1.3, 0.25),
        { "swap", LGO5_SWAP, 2, 0, 0, LGO5_U_ID, 0, { 0, 0, 0 }, true },
        LGO5_P("ccz", 3, 2, 1, true),
        LGO5_P("ccp(8,1)", 3, 8, 1, true),
        LGO5_I("ccx", 3, GATEID_X, true),
        LGO5_P("cccz", 4, 2, 1, true),
    };
#undef LGO5_P
#undef LGO5_R
#undef LGO5_I
#undef LGO5_A
    return i < LGO5_GATES ? &cat[i] : NULL;
}

/** The row named name, or NULL. */
static inline const lgo5_gate_t *
lgo5_gate_named(const char *name)
{
    for (uint32_t i = 0; i < LGO5_GATES; i++)
        if (strcmp(lgo5_gate(i)->name, name) == 0) return lgo5_gate(i);
    return NULL;
}

/** The side of a gate's matrix, 2^nq. */
static inline uint32_t
lgo5_dim(const lgo5_gate_t *g)
{
    return UINT32_C(1) << g->nq;
}

/* --- Dense matrices of the catalogue, as doubles ---------------------------------------------- */

/** The one-qubit gate u of an LGO5_CU row, row-major (u00, u01, u10, u11), from its definition. */
static inline void
lgo5_u_cx(const lgo5_gate_t *g, lgo_cx u[4])
{
    const double h = 1.0 / sqrt(2.0);
    const double c = cos(g->angle[0] / 2.0), s = sin(g->angle[0] / 2.0);
    switch (g->ufrom) {
    case LGO5_U_RX:
        u[0] = lgo_c(c, 0); u[1] = lgo_c(0, -s); u[2] = lgo_c(0, -s); u[3] = lgo_c(c, 0);
        return;
    case LGO5_U_RY:
        u[0] = lgo_c(c, 0); u[1] = lgo_c(-s, 0); u[2] = lgo_c(s, 0); u[3] = lgo_c(c, 0);
        return;
    case LGO5_U_U3: {
        const double phi = g->angle[1], lam = g->angle[2];
        u[0] = lgo_c(c, 0);
        u[1] = lgo_c(-s * cos(lam), -s * sin(lam));
        u[2] = lgo_c(s * cos(phi), s * sin(phi));
        u[3] = lgo_c(c * cos(phi + lam), c * sin(phi + lam));
        return;
    }
    case LGO5_U_ID:
        break;
    }
    switch (g->gateid) {
    case GATEID_X: u[0] = lgo_c(0, 0); u[1] = lgo_c(1, 0); u[2] = lgo_c(1, 0); u[3] = lgo_c(0, 0); return;
    case GATEID_Y: u[0] = lgo_c(0, 0); u[1] = lgo_c(0, -1); u[2] = lgo_c(0, 1); u[3] = lgo_c(0, 0); return;
    case GATEID_H: u[0] = lgo_c(h, 0); u[1] = lgo_c(h, 0); u[2] = lgo_c(h, 0); u[3] = lgo_c(-h, 0); return;
    case GATEID_sqrtX:
        u[0] = lgo_c(0.5, 0.5); u[1] = lgo_c(0.5, -0.5); u[2] = lgo_c(0.5, -0.5); u[3] = lgo_c(0.5, 0.5);
        return;
    default:
        /* No other id is in the catalogue. */
        u[0] = u[1] = u[2] = u[3] = lgo_c(NAN, NAN);
        return;
    }
}

/**
 * The gate's matrix, M[r * dim + c] for its rows r and columns c (bit i of each for the gate's
 * qubit i), into M of dim^2 entries, dim = lgo5_dim(g).
 */
static inline void
lgo5_matrix(const lgo5_gate_t *g, lgo_cx *M)
{
    const uint32_t dim = lgo5_dim(g), all = dim - 1, tbit = UINT32_C(1) << (g->nq - 1);
    lgo_cx u[4];
    if (g->kind == LGO5_CU) lgo5_u_cx(g, u);
    for (uint32_t r = 0; r < dim; r++) {
        for (uint32_t c = 0; c < dim; c++) {
            lgo_cx v = lgo_c(0, 0);
            switch (g->kind) {
            case LGO5_PHASE:
                if (r == c) v = r == all ? lgo_omega((long)g->m, (long)g->j) : lgo_c(1, 0);
                break;
            case LGO5_RZ:
                if (r == c) v = lgo_omega(2 * (long)g->m, r == 0 ? -(long)g->j : (long)g->j);
                break;
            case LGO5_CRZ:
                /* qubit 0 the control, qubit 1 the target */
                if (r == c) v = (r & 1) == 0 ? lgo_c(1, 0) : lgo_omega(2 * (long)g->m, (r & 2) == 0 ? -(long)g->j : (long)g->j);
                break;
            case LGO5_CU:
                if ((r & ~tbit) != (c & ~tbit)) break;
                if ((r | tbit) == all) v = u[((r & tbit) ? 2 : 0) + ((c & tbit) ? 1 : 0)];
                else if (r == c) v = lgo_c(1, 0);
                break;
            case LGO5_SWAP:
                if (r == (((c & 1) << 1) | ((c >> 1) & 1))) v = lgo_c(1, 0);
                break;
            }
            M[(size_t)r * dim + c] = v;
        }
    }
}

/* --- The same matrices as weights of the session's table -------------------------------------- */

/**
 * w_8^p as a weight of the session's table: on qisq2 the exact number of Q(zeta_8), (a + b sqrt 2) +
 * i (c + d sqrt 2) with halves, looked up by its rationals; on floats its double value.
 */
static inline EVBDD_WGT
lgo5_omega8_wgt(uint32_t p)
{
    p %= 8;
    if (sylvan_get_edge_weight_type() != WGT_QISQ2) {
        const lgo_cx w = lgo_omega(8, (long)p);
        return complex_lookup(w.re, w.im);
    }
    /* the real and imaginary parts of w_8^p, each 0, +-1 or +-sqrt(2)/2 */
    static const signed long re_one[8] = { 1, 0, 0, 0, -1, 0, 0, 0 }, re_half[8] = { 0, 1, 0, -1, 0, -1, 0, 1 };
    static const signed long im_one[8] = { 0, 0, 1, 0, 0, 0, -1, 0 }, im_half[8] = { 0, 1, 0, 1, 0, -1, 0, -1 };
    return qisq2_lookup(re_one[p], 1, re_half[p], re_half[p] != 0 ? 2 : 1, im_one[p], 1, im_half[p], im_half[p] != 0 ? 2 : 1);
}

/**
 * w_N^j as a weight of the session's table, j taken modulo N: on qisq2 only where w_N^j lies in
 * Q(zeta_8), N / gcd(j mod N, N) dividing 8, and otherwise *ok becomes false and 0 is returned; on
 * floats the value in double precision.
 */
static inline EVBDD_WGT
lgo5_omega_wgt(uint32_t N, int64_t j, bool *ok)
{
    int64_t r = j % (int64_t)N;
    if (r < 0) r += (int64_t)N;
    if (sylvan_get_edge_weight_type() != WGT_QISQ2) {
        const lgo_cx w = lgo_omega((long)N, (long)r);
        return complex_lookup(w.re, w.im);
    }
    if ((8 * (uint64_t)r) % N != 0) {
        *ok = false;
        return EVBDD_ZERO;
    }
    return lgo5_omega8_wgt((uint32_t)((8 * (uint64_t)r) / N));
}

/**
 * The one-qubit gate u of an LGO5_CU row as weights of the session's table, (u00, u01, u10, u11): the
 * entries of gates[] for an id, read now; for an angle, the library's constructor, which clears the
 * operation cache and rewrites gates[GATEID_dynamic] (floats only: it refuses qisq2).
 */
static inline void
lgo5_u_wgt(const lgo5_gate_t *g, EVBDD_WGT u[4])
{
    uint32_t id = g->gateid;
    switch (g->ufrom) {
    case LGO5_U_RX: id = GATEID_Rx(g->angle[0]); break;
    case LGO5_U_RY: id = GATEID_Ry(g->angle[0]); break;
    case LGO5_U_U3: id = GATEID_U(g->angle[0], g->angle[1], g->angle[2]); break;
    case LGO5_U_ID: break;
    }
    for (int i = 0; i < 4; i++) u[i] = gates[id][i];
}

/**
 * The gate's matrix as weights of the session's table, in lgo5_matrix's layout, into W of dim^2
 * entries. False, with W unset, for a gate that does not run on the session's weights (a row not
 * flagged exact, on qisq2).
 */
static inline bool
lgo5_matrix_wgt(const lgo5_gate_t *g, EVBDD_WGT *W)
{
    if (!g->exact && sylvan_get_edge_weight_type() == WGT_QISQ2) return false;
    const uint32_t dim = lgo5_dim(g), all = dim - 1, tbit = UINT32_C(1) << (g->nq - 1);
    bool ok = true;
    EVBDD_WGT u[4] = { EVBDD_ZERO, EVBDD_ZERO, EVBDD_ZERO, EVBDD_ZERO };
    EVBDD_WGT w0 = EVBDD_ONE, w1 = EVBDD_ONE;
    switch (g->kind) {
    case LGO5_PHASE: w1 = lgo5_omega_wgt(g->m, (int64_t)g->j, &ok); break;
    case LGO5_RZ:
    case LGO5_CRZ:
        w0 = lgo5_omega_wgt(2 * g->m, -(int64_t)g->j, &ok);
        w1 = lgo5_omega_wgt(2 * g->m, (int64_t)g->j, &ok);
        break;
    case LGO5_CU: lgo5_u_wgt(g, u); break;
    case LGO5_SWAP: break;
    }
    if (!ok) return false;
    for (uint32_t r = 0; r < dim; r++) {
        for (uint32_t c = 0; c < dim; c++) {
            EVBDD_WGT v = EVBDD_ZERO;
            switch (g->kind) {
            case LGO5_PHASE:
                if (r == c) v = r == all ? w1 : EVBDD_ONE;
                break;
            case LGO5_RZ:
                if (r == c) v = r == 0 ? w0 : w1;
                break;
            case LGO5_CRZ:
                if (r == c) v = (r & 1) == 0 ? EVBDD_ONE : ((r & 2) == 0 ? w0 : w1);
                break;
            case LGO5_CU:
                if ((r & ~tbit) != (c & ~tbit)) break;
                if ((r | tbit) == all) v = u[((r & tbit) ? 2 : 0) + ((c & tbit) ? 1 : 0)];
                else if (r == c) v = EVBDD_ONE;
                break;
            case LGO5_SWAP:
                if (r == (((c & 1) << 1) | ((c >> 1) & 1))) v = EVBDD_ONE;
                break;
            }
            W[(size_t)r * dim + c] = v;
        }
    }
    return true;
}

/* --- Dense application ------------------------------------------------------------------------ */

/**
 * Whether the nq qubits qs[] are distinct and below n, n <= 30; if so *mask gets their bits in a
 * basis index of n qubits.
 */
static inline bool
lgo5_placement_ok(const uint32_t *qs, uint32_t nq, uint32_t n, uint64_t *mask)
{
    uint64_t mk = 0;
    if (n > 30 || nq < 1 || nq > 4) return false;
    for (uint32_t i = 0; i < nq; i++) {
        if (qs[i] >= n || (mk >> qs[i]) & 1) return false;
        mk |= UINT64_C(1) << qs[i];
    }
    *mask = mk;
    return true;
}

/** The basis index with the gate's qubit i at bit qs[i], for the bits of a, over base. */
static inline uint64_t
lgo5_spread(uint64_t base, uint32_t a, const uint32_t *qs, uint32_t nq)
{
    for (uint32_t i = 0; i < nq; i++)
        if ((a >> i) & 1) base |= UINT64_C(1) << qs[i];
    return base;
}

/**
 * v, 2^n amplitudes in the library's order, becomes M v for the matrix M of nq qubits (lgo5_matrix's
 * layout) on the qubits qs[0 .. nq - 1]. False, with v unchanged, if the placement is not one.
 */
static inline bool
lgo5_apply_matrix_cx(const lgo_cx *M, uint32_t nq, const uint32_t *qs, uint32_t n, lgo_cx *v)
{
    uint64_t mask = 0;
    if (!lgo5_placement_ok(qs, nq, n, &mask)) return false;
    const uint32_t dim = UINT32_C(1) << nq;
    lgo_cx in[16], out[16];
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        if ((y & mask) != 0) continue;
        for (uint32_t c = 0; c < dim; c++) in[c] = v[lgo5_spread(y, c, qs, nq)];
        for (uint32_t r = 0; r < dim; r++) {
            lgo_cx s = lgo_c(0, 0);
            for (uint32_t c = 0; c < dim; c++) s = lgo_cadd(s, lgo_cmul(M[(size_t)r * dim + c], in[c]));
            out[r] = s;
        }
        for (uint32_t r = 0; r < dim; r++) v[lgo5_spread(y, r, qs, nq)] = out[r];
    }
    return true;
}

/**
 * As lgo5_apply_matrix_cx, on a vector of weights of the session's table, by wgt_mul and wgt_add:
 * exact on qisq2. The weights it makes are looked up as it goes; a caller keeps none of them across
 * a collection (design 7.4, R5).
 */
static inline bool
lgo5_apply_matrix_wgt(const EVBDD_WGT *W, uint32_t nq, const uint32_t *qs, uint32_t n, EVBDD_WGT *v)
{
    uint64_t mask = 0;
    if (!lgo5_placement_ok(qs, nq, n, &mask)) return false;
    const uint32_t dim = UINT32_C(1) << nq;
    EVBDD_WGT in[16], out[16];
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        if ((y & mask) != 0) continue;
        for (uint32_t c = 0; c < dim; c++) in[c] = v[lgo5_spread(y, c, qs, nq)];
        for (uint32_t r = 0; r < dim; r++) {
            EVBDD_WGT s = EVBDD_ZERO;
            for (uint32_t c = 0; c < dim; c++) {
                const EVBDD_WGT m = W[(size_t)r * dim + c];
                if (m == EVBDD_ZERO || in[c] == EVBDD_ZERO) continue;
                s = wgt_add(s, wgt_mul(m, in[c]));
            }
            out[r] = s;
        }
        for (uint32_t r = 0; r < dim; r++) v[lgo5_spread(y, r, qs, nq)] = out[r];
    }
    return true;
}

/** The gate g on the qubits qs[0 .. g->nq - 1] of v, 2^n doubles in the library's order. */
static inline bool
lgo5_apply_cx(const lgo5_gate_t *g, const uint32_t *qs, uint32_t n, lgo_cx *v)
{
    lgo_cx M[256];
    lgo5_matrix(g, M);
    return lgo5_apply_matrix_cx(M, g->nq, qs, n, v);
}

/**
 * The gate g on the qubits qs[0 .. g->nq - 1] of v, 2^n weights of the session's table in the
 * library's order. False, with v unchanged, for a placement that is none or a gate that does not
 * run on the session's weights.
 */
static inline bool
lgo5_apply_wgt(const lgo5_gate_t *g, const uint32_t *qs, uint32_t n, EVBDD_WGT *v)
{
    EVBDD_WGT W[256];
    if (!lgo5_matrix_wgt(g, W)) return false;
    return lgo5_apply_matrix_wgt(W, g->nq, qs, n, v);
}

/* --- The membership decoder (step V1; the note's lem:member) --------------------------------------- */

/**
 * M, a gate's matrix in lgo5_matrix's layout placed on the session's qubits qs[0 .. nq - 1], in the order
 * of limdd_gen_oracle.h: its qubits sorted ascending, the least of them the most significant bit of an
 * index (lgo_qubit_bit). Into O of dim^2 entries, dim = 2^nq.
 */
static inline void
lgo5_to_oracle_order(const lgo_cx *M, uint32_t nq, const uint32_t *qs, lgo_cx *O)
{
    const uint32_t dim = UINT32_C(1) << nq;
    uint32_t bit[4] = { 0, 0, 0, 0 };
    for (uint32_t i = 0; i < nq; i++) {
        int rank = 0;
        for (uint32_t j = 0; j < nq; j++)
            if (qs[j] < qs[i]) rank++;
        bit[i] = lgo_qubit_bit((int)nq, rank);
    }
    for (uint32_t r = 0; r < dim; r++) {
        uint32_t R = 0;
        for (uint32_t i = 0; i < nq; i++)
            if ((r >> i) & 1) R |= bit[i];
        for (uint32_t c = 0; c < dim; c++) {
            uint32_t C = 0;
            for (uint32_t i = 0; i < nq; i++)
                if ((c >> i) & 1) C |= bit[i];
            O[(size_t)R * dim + C] = M[(size_t)r * dim + c];
        }
    }
}

/**
 * The note's lem:member as a test of a matrix: whether O, on the m qubits of G (lgo_group_init(G, m, k, q,
 * X)) in the oracle's order, is a LIM of G, and if so its standard form in *g. O must be monomial with a
 * flip for its permutation, its entry in row y nonzero in column y ^ x only, for one x; the ratio of each
 * such entry to the one of row 0 a q-th root of unity, read by lgo_root_index; and then lgo_from_mono reads
 * the digits back by Moebius inversion, refusing a digit on more than k + 1 qubits, and a flip where the
 * group has none. It reads the matrix and never enumerates G, which at G(1,16) on four qubits has 16^10
 * elements modulo phase.
 */
/*
 * lgo_from_mono, kept out of line: inlined into a caller whose group size GCC cannot bound, gcc-15 at -O3 reads its
 * exponent array as maybe uninitialized, which it is not (every entry below 2^m is set before any is read).
 */
static __attribute__((noinline, unused)) bool
lgo5_from_mono(const lgo_group_t *G, const lgo_mono_t *o, lgo_lim_t *g)
{
    return lgo_from_mono(G, o, g);
}

static inline bool
lgo5_decode(const lgo_group_t *G, const lgo_cx *O, lgo_lim_t *g)
{
    const uint32_t N = G->N;
    uint32_t x = LGO_NONE;
    for (uint32_t c = 0; c < N; c++) {
        if (lgo_cabs(O[c]) <= LGO_RTOL) continue;
        if (x != LGO_NONE) return false;
        x = c;
    }
    if (x == LGO_NONE) return false;
    lgo_mono_t o;
    memset(&o, 0, sizeof o);
    o.x = x;
    o.mu = O[x];
    for (uint32_t y = 0; y < N; y++) {
        for (uint32_t c = 0; c < N; c++) {
            const bool nonzero = lgo_cabs(O[(size_t)y * N + c]) > LGO_RTOL;
            if (nonzero != (c == (y ^ x))) return false;
        }
        const int e = lgo_root_index(lgo_cdiv(O[(size_t)y * N + (y ^ x)], o.mu), G->q);
        if (e < 0) return false;
        o.e[y] = (uint8_t)e;
    }
    return lgo5_from_mono(G, &o, g);
}

/* --- The corpus (step V2; design 6.2) ---------------------------------------------------------- */

/** The most qubits of a corpus state: design 6.2's full scale. */
#define LGO5_STATE_MAX_N 8

/** The states of design 6.2's corpus, per (group, n), in this order. */
typedef enum {
    LGO5_ST_ZERO,     /* |0^n> */
    LGO5_ST_BASIS,    /* a random basis state */
    LGO5_ST_PLUS,     /* |+>^n unnormalised: every amplitude 1 */
    LGO5_ST_GHZ,      /* |0^n> + |1^n> */
    LGO5_ST_CLIFT1,   /* a random Clifford+T circuit of 3n gates on |0^n> */
    LGO5_ST_CLIFT2,   /* a second one */
    LGO5_ST_HYPER,    /* a hypergraph state: every amplitude w_p^f(y), p = max(2, q) */
    LGO5_ST_SPARSE,   /* random complex amplitudes, 0 with probability 0.3: on floats only */
    LGO5_STATES
} lgo5_state_t;

/** A state's name, for a test's messages. */
static inline const char *
lgo5_state_name(lgo5_state_t s)
{
    static const char *const names[LGO5_STATES] = { "|0^n>", "basis", "|+>^n", "GHZ", "Clifford+T 1", "Clifford+T 2", "hypergraph", "sparse" };
    return (unsigned)s < LGO5_STATES ? names[s] : "?";
}

/** One gate of a corpus circuit: a catalogue row on its qubits. */
typedef struct {
    const lgo5_gate_t *g;
    uint32_t qs[2];
} lgo5_step_t;

/** What a corpus state draws from its seed, so that its two forms below are one state. */
typedef struct {
    uint64_t basis;                                  /* LGO5_ST_BASIS: its index, bit j for qubit j */
    uint32_t nsteps;                                 /* LGO5_ST_CLIFT1, 2: the circuit */
    lgo5_step_t steps[3 * LGO5_STATE_MAX_N];
    uint32_t p;                                      /* LGO5_ST_HYPER: the order of the phases */
    uint32_t coef[UINT32_C(1) << LGO5_STATE_MAX_N];  /* LGO5_ST_HYPER: the multiplicity of each hyperedge, by its mask */
} lgo5_draw_t;

/**
 * The draws of state s on n qubits (1 <= n <= LGO5_STATE_MAX_N) in a group of order q, from seed: a basis
 * index; 3n gates drawn from h, s, t, cz and cx (h, s and t only at n = 1), each on random distinct
 * qubits; for the hypergraph state, p = max(2, q) and each set of 1 to 3 qubits a hyperedge with
 * probability 1/2, with a multiplicity in 1 .. p - 1. The sparse state draws its amplitudes in
 * lgo5_state_cx, after these.
 */
static inline void
lgo5_state_draw(lgo5_state_t s, uint32_t n, uint32_t q, lgo5_rng_t *rng, lgo5_draw_t *d)
{
    memset(d, 0, sizeof(*d));
    switch (s) {
    case LGO5_ST_BASIS:
        d->basis = (uint64_t)lgo5_below(rng, UINT32_C(1) << n);
        break;
    case LGO5_ST_CLIFT1:
    case LGO5_ST_CLIFT2: {
        static const char *const names[5] = { "h", "s", "t", "cz", "cx" };
        d->nsteps = 3 * n;
        for (uint32_t i = 0; i < d->nsteps; i++) {
            lgo5_step_t *st = &d->steps[i];
            st->g = lgo5_gate_named(names[lgo5_below(rng, n >= 2 ? 5 : 3)]);
            st->qs[0] = lgo5_below(rng, n);
            if (st->g->nq == 2) {
                st->qs[1] = lgo5_below(rng, n - 1);
                if (st->qs[1] >= st->qs[0]) st->qs[1]++;
            }
        }
        break;
    }
    case LGO5_ST_HYPER:
        d->p = q > 2 ? q : 2;
        for (uint32_t e = 1; e < (UINT32_C(1) << n); e++)
            if (__builtin_popcount(e) <= 3 && lgo5_below(rng, 2)) d->coef[e] = 1 + lgo5_below(rng, d->p - 1);
        break;
    default:
        break;
    }
}

/** The phase exponent of the hypergraph state at y: the multiplicities of the hyperedges within y, mod p. */
static inline uint32_t
lgo5_hyper_exponent(const lgo5_draw_t *d, uint32_t n, uint64_t y)
{
    uint64_t f = 0;
    for (uint32_t e = 1; e < (UINT32_C(1) << n); e++)
        if (d->coef[e] != 0 && (y & e) == e) f += d->coef[e];
    return (uint32_t)(f % d->p);
}

/**
 * State s of the corpus on n qubits as 2^n doubles in the library's order (bit j of an index for qubit
 * j), unnormalised, its draws from seed (q as in lgo5_state_draw).
 */
static inline void
lgo5_state_cx(lgo5_state_t s, uint32_t n, uint32_t q, uint64_t seed, lgo_cx *v)
{
    const uint64_t N = UINT64_C(1) << n;
    lgo5_rng_t rng = lgo5_rng(seed);
    lgo5_draw_t d;
    lgo5_state_draw(s, n, q, &rng, &d);
    for (uint64_t y = 0; y < N; y++) v[y] = lgo_c(0, 0);
    switch (s) {
    case LGO5_ST_ZERO: v[0] = lgo_c(1, 0); break;
    case LGO5_ST_BASIS: v[d.basis] = lgo_c(1, 0); break;
    case LGO5_ST_PLUS:
        for (uint64_t y = 0; y < N; y++) v[y] = lgo_c(1, 0);
        break;
    case LGO5_ST_GHZ:
        v[0] = lgo_c(1, 0);
        v[N - 1] = lgo_c(1, 0);
        break;
    case LGO5_ST_CLIFT1:
    case LGO5_ST_CLIFT2:
        v[0] = lgo_c(1, 0);
        for (uint32_t i = 0; i < d.nsteps; i++) (void)lgo5_apply_cx(d.steps[i].g, d.steps[i].qs, n, v);
        break;
    case LGO5_ST_HYPER:
        for (uint64_t y = 0; y < N; y++) v[y] = lgo_omega((long)d.p, (long)lgo5_hyper_exponent(&d, n, y));
        break;
    case LGO5_ST_SPARSE: {
        bool any = false;
        for (uint64_t y = 0; y < N; y++) {
            const double keep = lgo5_uniform(&rng), re = 2 * lgo5_uniform(&rng) - 1, im = 2 * lgo5_uniform(&rng) - 1;
            if (keep < 0.3) continue;
            v[y] = lgo_c(re, im);
            any = true;
        }
        if (!any) v[0] = lgo_c(1, 0);
        break;
    }
    default: break;
    }
}

/**
 * The same state as weights of the session's table, exact on qisq2, into w (2^n entries): false, with w
 * unset, for the sparse state on qisq2 (it runs on floats, design 6.2) and for a hypergraph state whose
 * phases are not exact there (p not dividing 8). The weights are looked up now; a caller keeps none of
 * them across a collection (design 7.4, R5).
 */
static inline bool
lgo5_state_wgt(lgo5_state_t s, uint32_t n, uint32_t q, uint64_t seed, EVBDD_WGT *w)
{
    const bool exact = sylvan_get_edge_weight_type() == WGT_QISQ2;
    const uint64_t N = UINT64_C(1) << n;
    lgo5_rng_t rng = lgo5_rng(seed);
    lgo5_draw_t d;
    lgo5_state_draw(s, n, q, &rng, &d);
    if (s == LGO5_ST_SPARSE && exact) return false;
    if (s == LGO5_ST_HYPER && exact && 8 % d.p != 0) return false;
    if (s == LGO5_ST_SPARSE) {
        lgo_cx *v = (lgo_cx *)malloc((size_t)N * sizeof(lgo_cx));
        if (v == NULL) return false;
        lgo5_state_cx(s, n, q, seed, v);
        for (uint64_t y = 0; y < N; y++) w[y] = (v[y].re == 0 && v[y].im == 0) ? EVBDD_ZERO : complex_lookup(v[y].re, v[y].im);
        free(v);
        return true;
    }
    for (uint64_t y = 0; y < N; y++) w[y] = EVBDD_ZERO;
    switch (s) {
    case LGO5_ST_ZERO: w[0] = EVBDD_ONE; break;
    case LGO5_ST_BASIS: w[d.basis] = EVBDD_ONE; break;
    case LGO5_ST_PLUS:
        for (uint64_t y = 0; y < N; y++) w[y] = EVBDD_ONE;
        break;
    case LGO5_ST_GHZ:
        w[0] = EVBDD_ONE;
        w[N - 1] = EVBDD_ONE;
        break;
    case LGO5_ST_CLIFT1:
    case LGO5_ST_CLIFT2:
        w[0] = EVBDD_ONE;
        for (uint32_t i = 0; i < d.nsteps; i++)
            if (!lgo5_apply_wgt(d.steps[i].g, d.steps[i].qs, n, w)) return false;
        break;
    case LGO5_ST_HYPER:
        for (uint64_t y = 0; y < N; y++) {
            bool ok = true;
            w[y] = lgo5_omega_wgt(d.p, (int64_t)lgo5_hyper_exponent(&d, n, y), &ok);
            if (!ok) return false;
        }
        break;
    default: break;
    }
    return true;
}

/* --- Random circuits (step V5; design 6.1's OP4) -------------------------------------------------- */

/** The most gates of a circuit: 4n at n <= LGO5_STATE_MAX_N. */
#define LGO5_CIRC_MAX (4 * LGO5_STATE_MAX_N)

/** One gate of a random circuit: a row of the catalogue, its angles drawn where it takes any, on its qubits. */
typedef struct {
    lgo5_gate_t g;
    uint32_t qs[4];
} lgo5_cstep_t;

/**
 * A random circuit of 4n gates on n qubits (2 <= n <= LGO5_STATE_MAX_N), as design 6.1's OP4 draws them, into steps:
 * with generic false from Clifford+T gates (cx, h, s, t, the Paulis, sdg, tdg, cz and swap, eleven rows); with
 * generic true from design 6.1's generic set (the catalogue's rows of its names, crz at the angle 2 pi 3/8). Each gate is
 * drawn uniformly from the names of the set that fit n qubits, then its qubits uniformly among the ordered placements of
 * distinct ones; rx, ry, u and cu draw their angles uniformly in [-pi, pi), so that the dynamic gate's entries change
 * from one such gate to the next (design 7.4, R6). Returns how many gates (4n).
 */
static inline uint32_t
lgo5_circuit(bool generic, uint32_t n, uint64_t seed, lgo5_cstep_t *steps)
{
    static const char *const cliff[] = { "cx", "h", "s", "t", "x", "sdg", "tdg", "y", "z", "cz", "swap" };
    static const char *const gen[] = { "x", "y", "h", "t", "ct", "cx", "cz", "ccx", "ccz", "cccz", "swap", "rx", "ry", "u", "cu", "p(3,1)", "crz(8,3)" };
    const char *const *names = generic ? gen : cliff;
    const uint32_t nnames = generic ? (uint32_t)(sizeof(gen) / sizeof(gen[0])) : (uint32_t)(sizeof(cliff) / sizeof(cliff[0]));
    const lgo5_gate_t *fit[32];
    uint32_t nfit = 0;
    for (uint32_t i = 0; i < nnames; i++) {
        const lgo5_gate_t *g = lgo5_gate_named(names[i]);
        if (g != NULL && g->nq <= n) fit[nfit++] = g;
    }
    lgo5_rng_t rng = lgo5_rng(seed);
    const uint32_t len = 4 * n;
    for (uint32_t s = 0; s < len; s++) {
        lgo5_cstep_t *st = &steps[s];
        memset(st, 0, sizeof(*st));
        st->g = *fit[lgo5_below(&rng, nfit)];
        for (uint32_t i = 0; i < st->g.nq; i++) {
            uint32_t a;
            bool fresh;
            do {
                a = lgo5_below(&rng, n);
                fresh = true;
                for (uint32_t k = 0; k < i; k++) fresh = fresh && st->qs[k] != a;
            } while (!fresh);
            st->qs[i] = a;
        }
        if (st->g.kind == LGO5_CU && st->g.ufrom != LGO5_U_ID)
            for (int k = 0; k < 3; k++) st->g.angle[k] = (2.0 * lgo5_uniform(&rng) - 1.0) * M_PI;
    }
    return len;
}

/* --- The chi^2 thresholds (step V6; design 6.1's OP5) -------------------------------------------- */

/**
 * P(X > x) for X chi^2 distributed with df >= 1 degrees of freedom, in closed form. With h = x / 2: for an even
 * df = 2k the tail is e^-h times the sum of h^i / i! for i < k; for an odd df = 2k + 1 it is erfc(sqrt h) plus e^-h
 * times the sum over i = 1 .. k of h^(i - 1/2) / Gamma(i + 1/2), each term the one before times h / (i + 1/2), the
 * first sqrt(h) / Gamma(3/2) with Gamma(3/2) = sqrt(pi) / 2.
 */
static inline double
lgo5_chi2_tail(uint32_t df, double x)
{
    if (x <= 0) return 1.0;
    const double h = x / 2.0;
    double sum = 0.0;
    if (df % 2 == 0) {
        double term = 1.0;
        for (uint32_t i = 0; i < df / 2; i++) {
            if (i > 0) term *= h / (double)i;
            sum += term;
        }
        return exp(-h) * sum;
    }
    double term = sqrt(h) / (sqrt(M_PI) / 2.0);
    for (uint32_t i = 1; i <= df / 2; i++) {
        sum += term;
        term *= h / ((double)i + 0.5);
    }
    return erfc(sqrt(h)) + exp(-h) * sum;
}

/** The x at which lgo5_chi2_tail(df, x) is alpha (0 < alpha < 1), by bisection on [0, 2000]: OP5's test bound at alpha = 1e-6. */
static inline double
lgo5_chi2_limit(uint32_t df, double alpha)
{
    double lo = 0.0, hi = 2000.0;
    for (int it = 0; it < 200; it++) {
        const double mid = (lo + hi) / 2.0;
        if (lgo5_chi2_tail(df, mid) > alpha) lo = mid;
        else hi = mid;
    }
    return lo;
}

/* --- Growth bounds, witnesses and |sum^n> (step V7; design 2.7) ------------------------------------- */

/**
 * The factor c_i of the note's prop:growth at one level i: 1 for X_a (xgate) and for a phase none of whose qubits lies at or
 * below i (nb = 0, nb counting the phase's qubits at or below i, the set B); otherwise 2^nb + above in a group with X and
 * 1 + above in one without, where above says whether some qubit of the phase lies above i.
 */
static inline uint32_t
lgo5_growth_c(bool xgate, bool X, uint32_t nb, bool above)
{
    if (xgate || nb == 0) return 1;
    return (X ? UINT32_C(1) << nb : UINT32_C(1)) + (above ? 1 : 0);
}

/**
 * Whether the diagonal matrix with the 2^G->m entries d (each nonzero) on the G->m qubits of G is a LIM of G, by the
 * membership decoder (lgo5_decode); the order of the qubits does not matter, as G treats every qubit alike.
 */
static inline bool
lgo5_diag_is_lim(const lgo_group_t *G, const lgo_cx *d)
{
    lgo_cx O[256];
    const uint32_t N = G->N;
    for (uint32_t r = 0; r < N; r++)
        for (uint32_t c = 0; c < N; c++) O[(size_t)r * N + c] = r == c ? d[r] : lgo_c(0, 0);
    lgo_lim_t g;
    memset(&g, 0, sizeof(g));
    return lgo5_decode(G, O, &g);
}

/** Whether a b^-1 is a LIM of G, for two diagonals a and b on G's qubits (lgo5_diag_is_lim). */
static inline bool
lgo5_diag_ratio_is_lim(const lgo_group_t *G, const lgo_cx *a, const lgo_cx *b)
{
    lgo_cx d[16];
    for (uint32_t y = 0; y < G->N; y++) d[y] = lgo_cdiv(a[y], b[y]);
    return lgo5_diag_is_lim(G, d);
}

/**
 * The factor c*_i of the note's prop:growth for the multiply controlled phase w_m^j on a set A, in G(k, q, X), at a level whose set B
 * (those of the phase's qubits numbered as the level or more) has nb <= 4 qubits, with a qubit of the phase above the level or not:
 * the number of classes of the set V_i, two members falling in one class when their quotient is a LIM. By the note's definition V_i is {I, w_m^j I} where B is empty, and otherwise
 * holds I if above, and the conjugates X^z U_B X^z for every z on B in a group with X, or U_B alone without, U_B being the phase
 * w_m^j on the pattern of B where every qubit reads 1. Every member is diagonal on B, and a diagonal on B, lifted to the
 * qubits of the level, is a LIM iff it is one on B (design 2.7), so each pair is decided by the decoder on nb qubits, and G is
 * never enumerated: a member starts a class of its own unless its ratio to a member of a class found before it is a LIM. For
 * nb >= 1, *lower tells whether each conjugate, divided by U_B or multiplied by it, gives a LIM, the case in which the note's
 * text after prop:growth bounds c*_i by 2 + above; for nb = 0 it is false.
 */
static inline uint32_t
lgo5_growth_cstar(uint32_t k, uint32_t q, bool X, uint32_t m, uint32_t j, uint32_t nb, bool above, bool *lower)
{
    lgo_group_t G;
    lgo_group_init(&G, (int)nb, (int)k, (int)q, X);
    const uint32_t N = UINT32_C(1) << nb, all = N - 1;
    const lgo_cx w = lgo_omega((long)m, (long)(j % m)), one = lgo_c(1, 0);
    lgo_cx V[17][16];
    memset(V, 0, sizeof(V));
    uint32_t nv = 0, first = 0;
    *lower = false;
    if (nb == 0) {
        V[0][0] = one;
        V[1][0] = w;
        nv = 2;
    } else {
        if (above) {
            for (uint32_t y = 0; y < N; y++) V[nv][y] = one;
            nv++;
            first = 1;
        }
        const uint32_t nz = X ? N : 1;
        for (uint32_t z = 0; z < nz; z++, nv++)
            for (uint32_t y = 0; y < N; y++) V[nv][y] = y == (all ^ z) ? w : one;
        /* V[first] is U_B itself (z = 0); the others are its conjugates by flips */
        lgo_cx ones[16], prod[16];
        for (uint32_t y = 0; y < N; y++) ones[y] = one;
        *lower = true;
        for (uint32_t i = first + 1; i < nv; i++) {
            for (uint32_t y = 0; y < N; y++) prod[y] = lgo_cmul(V[i][y], V[first][y]);
            if (!lgo5_diag_ratio_is_lim(&G, V[i], V[first]) && !lgo5_diag_ratio_is_lim(&G, prod, ones)) *lower = false;
        }
    }
    uint32_t rep[17], nrep = 0;
    for (uint32_t i = 0; i < nv; i++) {
        bool found = false;
        for (uint32_t r = 0; r < nrep && !found; r++) found = lgo5_diag_ratio_is_lim(&G, V[i], V[rep[r]]);
        if (!found) rep[nrep++] = i;
    }
    return nrep;
}

/**
 * The amplitude, an integer, of design 2.7's pinned X-orbit witness on n qubits (n <= 30) with the bottom nb at the basis
 * index y of the library's order (bit l of y for qubit l): with the top n - nb qubits reading t and the bottom nb reading b,
 * each read with its lower-numbered qubit as the more significant bit (limdd_gen_oracle.h's order), it is v_{b XOR x(t)} with
 * v_b = b + 1 and x(t) = t mod 2^nb. So every residual at level n - nb is a flip of v, one orbit where the group has X (the
 * note's exa:growth).
 */
static inline uint32_t
lgo5_witness_value(uint32_t n, uint32_t nb, uint64_t y)
{
    uint64_t o = 0;
    for (uint32_t l = 0; l < n; l++)
        if ((y >> l) & 1) o |= UINT64_C(1) << (n - 1 - l);
    const uint64_t low = (UINT64_C(1) << nb) - 1;
    return (uint32_t)(((o & low) ^ ((o >> nb) & low)) + 1);
}

/** The pinned witness as 2^n doubles in the library's order (lgo5_witness_value). */
static inline void
lgo5_witness_cx(uint32_t n, uint32_t nb, lgo_cx *v)
{
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) v[y] = lgo_c((double)lgo5_witness_value(n, nb, y), 0);
}

/** The pinned witness as weights of the session's table, exact on qisq2 (integers), into w (2^n entries). */
static inline void
lgo5_witness_wgt(uint32_t n, uint32_t nb, EVBDD_WGT *w)
{
    const bool exact = sylvan_get_edge_weight_type() == WGT_QISQ2;
    for (uint64_t y = 0; y < (UINT64_C(1) << n); y++) {
        const uint32_t c = lgo5_witness_value(n, nb, y);
        w[y] = exact ? qisq2_lookup((signed long)c, 1, 0, 1, 0, 1, 0, 1) : complex_lookup((double)c, 0.0);
    }
}

/**
 * The note's |sum^n> of prop:thm25 on n + 2 qubits (n + 2 <= 30) for a group of order q, unnormalised, as 2^(n+2) doubles in
 * the library's order: qubit 0 carries the first factor, qubit l for l = 1 .. n the l-th factor of |+>^n and of |rot^n>, and
 * qubit n + 1 the last |0>. So the amplitude at y is 0 where qubit n + 1 reads 1; else 1 where qubit 0 reads 0, and where it
 * reads 1 the product of theta_l = e^{i pi 2^-l / q} over the qubits l of 1 .. n that read 1, formed as one angle.
 */
static inline void
lgo5_sum_cx(uint32_t n, uint32_t q, lgo_cx *v)
{
    for (uint64_t y = 0; y < (UINT64_C(1) << (n + 2)); y++) {
        if ((y >> (n + 1)) & 1) {
            v[y] = lgo_c(0, 0);
            continue;
        }
        if ((y & 1) == 0) {
            v[y] = lgo_c(1, 0);
            continue;
        }
        double t = 0;
        for (uint32_t l = 1; l <= n; l++)
            if ((y >> l) & 1) t += M_PI / (ldexp(1.0, (int)l) * (double)q);
        v[y] = lgo_c(cos(t), sin(t));
    }
}

/* --- Circuits of the exact-DD artifact's sampling model (step V8; design 6.4) ------------------------ */

/** The qubits and gates of the largest such circuit: n = 12, 10n gates at full scale. */
#define LGO5_ART_MAX_N     12
#define LGO5_ART_MAX_GATES (10 * LGO5_ART_MAX_N)

/** The number of qubits of circuit s, 3 to 12 (design 6.4: n = 3 + (s mod 10)). */
static inline uint32_t
lgo5_art_n(uint32_t s)
{
    return 3 + s % 10;
}

/** The number of gates of a circuit on n qubits: 3n, or 10n at full scale (design 6.4). */
static inline uint32_t
lgo5_art_gates(uint32_t n, bool full)
{
    return (full ? 10 : 3) * n;
}

/**
 * One gate of such a circuit: its catalogue row and qubits, as lgo5_apply_cx and lgo5_apply_wgt take them, and the
 * library's gate id the two diagrams are called with (for cx and cz the id of the gate on the target, for swap none).
 */
typedef struct {
    lgo5_cstep_t step;
    uint32_t gateid;
} lgo5_astep_t;

/**
 * Circuit s of design 6.4 on lgo5_art_n(s) qubits with len gates (at most LGO5_ART_MAX_GATES), into steps, drawn by
 * splitmix64 from a state made of s alone. The model is the one benchmark/exactdd/README.md measured off the artifact's
 * files: a gate picks one of three classes with equal chances, the T gate; a one-qubit Clifford gate, one of h, s, sdg,
 * x, y and z; a two-qubit one, one of cx, cz and swap; and then uniformly within its class. A one-qubit gate's qubit is
 * uniform. A two-qubit gate takes an ordered pair of distinct qubits, uniform over the n (n - 1) pairs (the first a
 * uniform qubit, the second a uniform one of the others), so that the control of cx and cz lies below the target about as
 * often as above it, as in the artifact; the pair is the control and the target, in that order. Returns len.
 */
static inline uint32_t
lgo5_art_circuit(uint32_t s, uint32_t len, lgo5_astep_t *steps)
{
    static const char *const one[6] = { "h", "s", "sdg", "x", "y", "z" };
    static const uint32_t one_id[6] = { GATEID_H, GATEID_S, GATEID_Sdag, GATEID_X, GATEID_Y, GATEID_Z };
    static const char *const two[3] = { "cx", "cz", "swap" };
    static const uint32_t two_id[3] = { GATEID_X, GATEID_Z, 0 };
    const uint32_t n = lgo5_art_n(s);
    lgo5_rng_t rng = lgo5_rng(UINT64_C(0x6578616374646463) ^ ((uint64_t)s * UINT64_C(0xD1B54A32D192ED03)));
    for (uint32_t i = 0; i < len; i++) {
        lgo5_astep_t *a = &steps[i];
        memset(a, 0, sizeof(*a));
        const char *name = "t";
        uint32_t id = GATEID_T;
        const uint32_t cls = lgo5_below(&rng, 3);
        if (cls == 1) {
            const uint32_t w = lgo5_below(&rng, 6);
            name = one[w];
            id = one_id[w];
        } else if (cls == 2) {
            const uint32_t w = lgo5_below(&rng, 3);
            name = two[w];
            id = two_id[w];
        }
        a->step.g = *lgo5_gate_named(name);
        a->gateid = id;
        a->step.qs[0] = lgo5_below(&rng, n);
        if (a->step.g.nq == 2) {
            const uint32_t b = lgo5_below(&rng, n - 1);
            a->step.qs[1] = b >= a->step.qs[0] ? b + 1 : b;
        }
    }
    return len;
}

#endif // LIMDD_GEN_ORACLE_M5_H
