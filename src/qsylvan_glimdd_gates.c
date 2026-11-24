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

/*
 * Gates of the generalised LIMDD, qsylvan_glimdd_gates.h. Step V0 of milestone M5 (design_m5.md 7)
 * lands the counter blocks, their read, the session's start and end and the test hook whole, and
 * every other function of the file as a stub that names the step replacing it (design 0.5) and stops
 * the run; no function of milestones M1 to M4 calls one of them. Step V1 replaces the stubs of the
 * group's two entries, the gate codes, the phase of a gate id and the angle snap; step V2 the update
 * of a root label by a gate of the group.
 *
 * The only mutable state is the counter blocks, one per worker behind a thread-local pointer, and the
 * hook's word, on a line of its own, which the session's init and the tests (test_limdd_gen_opsgc, and
 * op0 of test_limdd_gen_ops) write between operations only. No lock.
 */

#include <assert.h>
#include <math.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan_int.h>
#include <sylvan_platform.h>

#include "qsylvan_gates.h"
#include "qsylvan_glimdd_gates.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_limdd_gc.h"
#include "sylvan_edge_weights_complex.h"

/* M5 makes cells only through M1's makenode and M2's interning routines, as M3 (design 5.7). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

/* A function of this file before its step: says so and stops the run. */
static SYLVAN_NORETURN void
gates_not_landed(const char *what, const char *step)
{
    fprintf(stderr, "glimdd: %s: %s of milestone M5 has not landed\n", what, step);
    exit(1);
}

/* --- Argument checks (design 1.1) ------------------------------------------------------------ */

/* Stops the run with a message about a gate's arguments. */
static SYLVAN_NORETURN void
gates_bad_argument(const char *message, uint32_t value)
{
    fprintf(stderr, message, value);
    fputc('\n', stderr);
    exit(1);
}

/*
 * A gate's nq qubits, ascending into a, for a phase and for a qubit list: 1 to 4 of them, M1's
 * descriptor's limit, and no qubit twice, as a digit's set needs its qubits ascending and distinct
 * (design 1.1; M6 hands controls and target in the order of the QASM file). Stops the run otherwise.
 */
static void
gate_qubits_sorted(const uint32_t *qubits, uint32_t nq, uint32_t a[4])
{
    if (nq == 0) gates_bad_argument("glimdd: a gate on no qubit (%u qubits named)", nq);
    if (nq > 4) gates_bad_argument("glimdd: a gate on more than 4 qubits (%u named)", nq);
    for (uint32_t i = 0; i < nq; i++) {
        const uint32_t v = qubits[i];
        uint32_t p = i;
        while (p > 0 && a[p - 1] > v) {
            a[p] = a[p - 1];
            p--;
        }
        a[p] = v;
    }
    for (uint32_t i = 1; i < nq; i++)
        if (a[i] == a[i - 1]) gates_bad_argument("glimdd: a gate names qubit %u twice", a[i]);
}

/* Stops the run unless qubit a is one of the session's. */
static void
gate_qubit_check(uint32_t a)
{
    if (a >= glimdd_session.n) {
        fprintf(stderr, "glimdd: a gate names qubit %u of a session of %u qubits\n", a, glimdd_session.n);
        exit(1);
    }
}

static uint32_t
gcd_u32(uint32_t a, uint32_t b)
{
    while (b != 0) {
        const uint32_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

/*
 * The phase (R_m)^j = diag(1, w_m^j) reduced: w_m^j = w_m'^j' with g = gcd(j mod m, m), m' = m / g and
 * j' = (j mod m) / g, so that j' and m' are coprime and j' < m'; j mod m = 0 gives (1, 0). m = 0 names
 * no phase and stops the run.
 */
static void
phase_reduce(uint32_t m, uint32_t j, uint32_t *mr, uint32_t *jr)
{
    if (m == 0) gates_bad_argument("glimdd: a phase (R_m)^j needs m >= 1, not m = %u", m);
    const uint32_t r = j % m;
    const uint32_t g = gcd_u32(r, m);
    *mr = m / g;
    *jr = r / g;
}

/* --- The group's two entries: step V1 ------------------------------------------------------ */

/*
 * GL (design 1.1; the note's lem:member and cor:member). A gate is a label of G iff its matrix is a
 * flip times a diagonal whose ratios to its first entry are powers of w_q with Moebius digits of arity
 * at most k + 1, the flip only with X. For the three kinds of M1's descriptor that reads:
 *   X on a        a label iff X is in the group: X_a, scalar 1;
 *   Y on a        a label iff X is in the group and q is even: -i Z_a X_a, as Y = diag(-i, i) X and
 *                 -1 = w_q^(q/2); its scalar -i is the only scalar other than 1 GL returns (design 9,
 *                 F7: M1's comment says scalar 1);
 *   PHASE         (R_m)^j on all nq qubits (the others its controls): the identity if j = 0 mod m, and
 *                 otherwise, with (m', j') reduced, a label iff m' divides q and nq <= k + 1: one digit,
 *                 j' q / m', whose set is all its qubits (the gcd matters: (R_4)^2 = Z is in G(0, 2)).
 * T is (R_8)^1 (the note's issue 6), crz is two phases (the dispatch's), and gates given by entries are
 * no descriptor. Exact on every backend: the digits are integers and -i is Sdag's entry u11, which both
 * gate tables hold exactly. A plain function: a few lookups and no Lace call.
 */
LIMDD_LIM
glimdd_gate_label(const limdd_gate_desc_t *g)
{
    const uint32_t q = glimdd_session.q;
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    glimdd_set_t s;
    memset(&s, 0, sizeof(s));
    switch (g->kind) {
    case LIMDD_GATE_X:
    case LIMDD_GATE_Y: {
        const uint32_t a = g->qubits[0];
        gate_qubit_check(a);
        if (!glimdd_session.x) return 0;
        if (g->kind == LIMDD_GATE_X) return glimdd_lim_flip_at(a);
        if (q % 2 != 0) return 0;
        s.r = 1;
        s.a[0] = (uint8_t)a;
        const uint64_t key = glimdd_set_skey(&s);
        const glimdd_dig_t d = (glimdd_dig_t)(q / 2);
        glimdd_xmask_flip(&x, a);
        return glimdd_lim_make(&x, 1, &key, &d, (EVBDD_WGT)gates[GATEID_Sdag][3]);
    }
    case LIMDD_GATE_PHASE: {
        uint32_t a[4];
        gate_qubits_sorted(g->qubits, g->nq, a);
        for (uint32_t i = 0; i < g->nq; i++) gate_qubit_check(a[i]);
        uint32_t mr, jr;
        phase_reduce(g->m, g->j, &mr, &jr);
        if (jr == 0) return LIMDD_LIM_IDENTITY;
        if (q % mr != 0 || g->nq > glimdd_session.k + 1) return 0;
        s.r = (uint8_t)g->nq;
        for (uint32_t i = 0; i < g->nq; i++) s.a[i] = (uint8_t)a[i];
        const uint64_t key = glimdd_set_skey(&s);
        const glimdd_dig_t d = (glimdd_dig_t)((uint64_t)jr * (q / mr));
        return glimdd_lim_make(&x, 1, &key, &d, EVBDD_ONE);
    }
    }
    gates_bad_argument("glimdd: a gate descriptor of no kind (%u)", (uint32_t)g->kind);
}

/* Whether the set with this skey has a qubit of P. */
static bool
set_meets(uint64_t skey, const glimdd_xmask_t *P)
{
    glimdd_set_t s;
    glimdd_skey_set(skey, &s);
    for (uint32_t i = 0; i < s.r; i++)
        if (glimdd_xmask_has(P, s.a[i])) return true;
    return false;
}

/*
 * SG (design 2.2; the note's lem:hoist), for l = lambda D(d) X^x and the gate's qubits P:
 *   SG0  no digit, no X-part, and no scalar to take out (floats, or lambda = 1): outer = I, inner = l,
 *        with no cell read. The zero map too, which no recursion passes, splits so.
 *   SG1  outer = lambda_e D(d_H) X^(x \ P): every digit for a diagonal gate, and for any other the
 *        digits on sets that miss P; lambda_e = lambda on exact weights and 1 on floats, where taking the
 *        scalar out and back would change the rounding and so which weights merge.
 *   SG2  inner = outer^-1 l, one ldiv. Not what l has on P alone: where x \ P meets a set of a digit
 *        that meets P, conjugation by that flip makes digits of lower arity (lem:conj), which only the
 *        quotient keeps (the note's exa:components). The quotient is lem:hoist's formula (ii): for a
 *        diagonal gate (lambda / lambda_e) X^(x cap P), otherwise (lambda / lambda_e) D(Psi(d', x \ P))
 *        X^(x cap P), each of whose digits has a qubit of P in its set; so split_gate(inner) = (I, inner).
 * outer commutes with every gate on P (with every diagonal one if diagonal), so U l = outer U inner.
 * Counts hoist when outer is not I. One scratch frame, closed before it returns; no Lace call.
 */
LIMDD_LIM
glimdd_split_gate(LIMDD_LIM l, const uint32_t *qubits, uint32_t nq, bool diagonal, LIMDD_LIM *inner)
{
    if (l == LIMDD_LIM_ZERO ||
        (glimdd_lim_body(l) == 0 && (!glimdd_session.exact || glimdd_lim_weight(l) == EVBDD_ONE))) {
        *inner = l;
        return LIMDD_LIM_IDENTITY;
    }
    glimdd_xmask_t P;
    memset(&P, 0, sizeof(P));
    for (uint32_t i = 0; i < nq; i++) {
        gate_qubit_check(qubits[i]);
        if (!glimdd_xmask_has(&P, qubits[i])) glimdd_xmask_flip(&P, qubits[i]);
    }

    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_sparse_t D;
    glimdd_lim_decode(l, &D);
    const uint32_t cap = D.n > 0 ? D.n : 1;
    uint64_t *key = (uint64_t *)glimdd_scratch_alloc((size_t)cap * sizeof(uint64_t));
    glimdd_dig_t *dig = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)cap * sizeof(glimdd_dig_t));
    uint32_t kept = 0;
    for (uint32_t e = 0; e < D.n; e++) {
        if (diagonal || !set_meets(D.key[e], &P)) {
            key[kept] = D.key[e];
            dig[kept] = D.dig[e];
            kept++;
        }
    }
    glimdd_xmask_t r;
    for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++) r.w[w] = D.x.w[w] & ~P.w[w];
    const EVBDD_WGT lambda_e = glimdd_session.exact ? glimdd_lim_weight(l) : EVBDD_ONE;
    const LIMDD_LIM outer = glimdd_lim_make(&r, kept, key, dig, lambda_e);
    glimdd_scratch_close(f);

    if (outer == LIMDD_LIM_IDENTITY) {
        *inner = l;
        return outer;
    }
    *inner = glimdd_lim_ldiv(outer, l);
    GLIMDD_GCOUNT(hoist);
    return outer;
}

/* --- Gate codes and the angle snap: step V1 ------------------------------------------------ */

#define CODE_PAYLOAD_24 ((UINT64_C(1) << 24) - 1)

uint64_t
glimdd_qlist(const uint32_t *qubits, uint32_t nq)
{
    uint32_t a[4];
    gate_qubits_sorted(qubits, nq, a);
    uint64_t l = 0;
    for (uint32_t i = nq; i-- > 0;) {
        if (a[i] >= 0xffff) gates_bad_argument("glimdd: qubit %u does not fit a qubit list", a[i]);
        l = l << 16 | (uint64_t)(a[i] + 1);
    }
    return l;
}

uint64_t
glimdd_dcode_phase(uint32_t m, uint32_t j)
{
    uint32_t mr, jr;
    phase_reduce(m, j, &mr, &jr);
    if (mr > CODE_PAYLOAD_24) gates_bad_argument("glimdd: a phase whose reduced order %u is not below 2^24", mr);
    return (uint64_t)mr << 24 | jr;
}

uint64_t
glimdd_dcode_gateid(uint32_t gateid)
{
    if (gateid > CODE_PAYLOAD_24) gates_bad_argument("glimdd: gate id %u is not below 2^24", gateid);
    return UINT64_C(1) << 62 | gateid;
}

uint64_t
glimdd_dcode_proj(int b)
{
    assert(b == 0 || b == 1);
    return UINT64_C(2) << 62 | (uint64_t)(b != 0);
}

/*
 * w_m'^j' for a reduced phase, looked up now (design 4.1, 4.2). On exact weights it lies in Q(zeta_8)
 * iff m' divides 8, and is then w_8^p, p = 8 j' / m', from the gate table's exact entries of S, Sdag,
 * T and Tdag and their negatives; not from the omega table, which on exact weights lacks w_8 at q <= 2
 * and w_4 at q = 1. Otherwise the run stops. On floats the omega table's entry where m' divides 2q,
 * and else the value computed in long double, exact at the quarter turns.
 */
static EVBDD_WGT
phase_weight(uint32_t mr, uint32_t jr)
{
    if (jr == 0) return EVBDD_ONE;
    if (glimdd_session.exact) {
        if (8 % mr != 0) {
            fprintf(stderr, "glimdd: w_m^j is not exact on qisq2 weights (m' must divide 8; here m' = %u)\n", mr);
            exit(1);
        }
        switch (8 * jr / mr) {
        case 1: return (EVBDD_WGT)gates[GATEID_T][3];
        case 2: return (EVBDD_WGT)gates[GATEID_S][3];
        case 3: return wgt_neg((EVBDD_WGT)gates[GATEID_Tdag][3]);
        case 4: return EVBDD_MIN_ONE;
        case 5: return wgt_neg((EVBDD_WGT)gates[GATEID_T][3]);
        case 6: return (EVBDD_WGT)gates[GATEID_Sdag][3];
        default: return (EVBDD_WGT)gates[GATEID_Tdag][3];
        }
    }
    const uint64_t q2 = 2 * (uint64_t)glimdd_session.q;
    if (q2 % mr == 0) return glimdd_omega2q((uint32_t)(jr * (q2 / mr)));
    if (4 * (uint64_t)jr % mr == 0) {
        switch (4 * (uint64_t)jr / mr) {
        case 1: return complex_lookup(0.0, 1.0);
        case 2: return EVBDD_MIN_ONE;
        default: return complex_lookup(0.0, -1.0);
        }
    }
    const long double t = 6.283185307179586476925286766559005768L * (long double)jr / (long double)mr;
    return complex_lookup((fl_t)cosl(t), (fl_t)sinl(t));
}

void
glimdd_dcode_weights(uint64_t code, EVBDD_WGT *w0, EVBDD_WGT *w1)
{
    switch (GLIMDD_CODE_KIND(code)) {
    case 0:
        *w0 = EVBDD_ONE;
        *w1 = phase_weight((uint32_t)(code >> 24) & (uint32_t)CODE_PAYLOAD_24, (uint32_t)code & (uint32_t)CODE_PAYLOAD_24);
        return;
    case 1: {
        const uint32_t id = (uint32_t)code & (uint32_t)CODE_PAYLOAD_24;
        *w0 = (EVBDD_WGT)gates[id][0];
        *w1 = (EVBDD_WGT)gates[id][3];
        return;
    }
    case 2:
        *w0 = (code & 1) ? EVBDD_ZERO : EVBDD_ONE;
        *w1 = (code & 1) ? EVBDD_ONE : EVBDD_ZERO;
        return;
    default:
        gates_bad_argument("glimdd: no diagonal code has kind %u", GLIMDD_CODE_KIND(code));
    }
}

uint64_t
glimdd_ucode_gateid(uint32_t gateid)
{
    if (gateid > CODE_PAYLOAD_24) gates_bad_argument("glimdd: gate id %u is not below 2^24", gateid);
    return gateid;
}

uint64_t
glimdd_ucode_restrict(int b)
{
    assert(b == 0 || b == 1);
    return UINT64_C(1) << 62 | (uint64_t)(b != 0);
}

void
glimdd_ucode_weights(uint64_t code, EVBDD_WGT u[4])
{
    switch (GLIMDD_CODE_KIND(code)) {
    case 0: {
        const uint32_t id = (uint32_t)code & (uint32_t)CODE_PAYLOAD_24;
        for (int i = 0; i < 4; i++) u[i] = (EVBDD_WGT)gates[id][i];
        return;
    }
    case 1: {
        const bool b = (code & 1) != 0;
        u[0] = u[2] = b ? EVBDD_ZERO : EVBDD_ONE;
        u[1] = u[3] = b ? EVBDD_ONE : EVBDD_ZERO;
        return;
    }
    default:
        gates_bad_argument("glimdd: no gate code has kind %u", GLIMDD_CODE_KIND(code));
    }
}

/* The gate ids that are phases (design 1.1): I, Z, S, Sdag, T = R_8, Tdag, and Rk(k), Rk_dag(k) up to k = 16. */
bool
glimdd_gateid_phase(uint32_t gateid, uint32_t *m, uint32_t *j)
{
    switch (gateid) {
    case GATEID_I: *m = 1; *j = 0; return true;
    case GATEID_Z: *m = 2; *j = 1; return true;
    case GATEID_S: *m = 4; *j = 1; return true;
    case GATEID_Sdag: *m = 4; *j = 3; return true;
    case GATEID_T: *m = 8; *j = 1; return true;
    case GATEID_Tdag: *m = 8; *j = 7; return true;
    default: break;
    }
    if (gateid >= GATEID_Rk(0) && gateid <= GATEID_Rk(16)) {
        *m = UINT32_C(1) << (gateid - GATEID_Rk(0));
        *j = 1;
        return true;
    }
    if (gateid >= GATEID_Rk_dag(0) && gateid <= GATEID_Rk_dag(16)) {
        *m = UINT32_C(1) << (gateid - GATEID_Rk_dag(0));
        *j = *m - 1;
        return true;
    }
    return false;
}

/*
 * The float snap of design 1.1: x = theta q / 2 pi in long double and c the integer nearest to it;
 * true iff |x - c| <= 1e-12 max(1, |x|), with *c = c mod q taken into 0 .. q - 1 (C's % leaves a
 * negative remainder for a negative c, which q then lifts). The tolerance is relative to x,
 * not to theta. False for q = 0, for an angle that is no finite number, and for |x| >= 2^62.
 */
bool
glimdd_angle_digit(double theta, uint32_t q, uint32_t *c)
{
    if (q == 0 || !isfinite(theta)) return false;
    const long double x = (long double)theta * (long double)q / 6.283185307179586476925286766559005768L;
    if (!(fabsl(x) < 0x1p62L)) return false;
    const long double r = roundl(x);
    if (fabsl(x - r) > 1e-12L * fmaxl(1.0L, fabsl(x))) return false;
    int64_t v = (int64_t)r % (int64_t)q;
    if (v < 0) v += (int64_t)q;
    *c = (uint32_t)v;
    return true;
}

/* --- RL: step V2 ---------------------------------------------------------------------------- */

/*
 * RL (design 1.2; the note's cor:gate-root). For e = (A, t) read at level 0 and U a label of the group:
 *   RL0  the zero edge stays the zero edge;
 *   RL1  B = U A, U on the left: U |A, t> = U A lift_S(t) for the levels S that e skips; a product that
 *        the weight table merges with 0 gives the zero edge, as no label may be 0 on a live target;
 *   RL2  the least element of the coset B Stab(lift_S t), M3's skip normal form at level 0 (SN0 to SN3),
 *        on the same target.
 * U A and A denote equivalent states, so by the note's thm:canon the canonical edge of the new state keeps
 * the target t, and its label is that least element: the target and the skipped levels stay, no node is
 * made (SN computes and interns stores, never a node), and the counts of every level stay. RL2 is needed:
 * U A itself is often not the least of its coset (rem:gate-cost). Counts gate_root at RL2. The label 0
 * names no gate, as glimdd_gate_label returns it for a gate outside the group, and stops the run. A plain
 * function: no Lace call, so no collection inside it.
 */
LIMDD
glimdd_apply_label(LIMDD e, LIMDD_LIM U)
{
    if (U == 0) gates_bad_argument("glimdd: glimdd_apply_label on label %u, which names no gate of the group", 0);
    if (limdd_edge_is_zero(e)) return limdd_zero_edge();
    const LIMDD_LIM B = glimdd_lim_mul(U, limdd_label(e));
    if (B == LIMDD_LIM_ZERO) return limdd_zero_edge();
    GLIMDD_GCOUNT(gate_root);
    return glimdd_edge_canonical(0, limdd_bundle(B, limdd_target(e)));
}

/* --- The recursions: steps V3, V4 and V5 ----------------------------------------------------- */

TASK_IMPL_3(LIMDD, glimdd_diag_task, LIMDD, e, uint64_t, A, uint64_t, code)
{
    (void)e;
    (void)A;
    (void)code;
    gates_not_landed("glimdd_diag_task", "V3");
}

TASK_IMPL_3(LIMDD, glimdd_gate_task, LIMDD, e, uint64_t, code, uint32_t, target)
{
    (void)e;
    (void)code;
    (void)target;
    gates_not_landed("glimdd_gate_task", "V4");
}

TASK_IMPL_4(LIMDD, glimdd_cgate_task, LIMDD, e, uint64_t, code, uint64_t, controls, uint32_t, target)
{
    (void)e;
    (void)code;
    (void)controls;
    (void)target;
    gates_not_landed("glimdd_cgate_task", "V5");
}

/* --- The public gate calls: steps V3 and V5 -------------------------------------------------- */

LIMDD
glimdd_phase_gate(LIMDD e, const uint32_t *qubits, uint32_t nq, uint32_t m, uint32_t j)
{
    (void)e;
    (void)qubits;
    (void)nq;
    (void)m;
    (void)j;
    gates_not_landed("glimdd_phase_gate", "V3");
}

LIMDD
glimdd_gate(LIMDD e, uint32_t gateid, uint32_t target, uint32_t nqubits)
{
    (void)e;
    (void)gateid;
    (void)target;
    (void)nqubits;
    gates_not_landed("glimdd_gate", "V5");
}

LIMDD
glimdd_cgate(LIMDD e, uint32_t gateid, const uint32_t *controls, uint32_t nc, uint32_t target, uint32_t nqubits)
{
    (void)e;
    (void)gateid;
    (void)controls;
    (void)nc;
    (void)target;
    (void)nqubits;
    gates_not_landed("glimdd_cgate", "V5");
}

LIMDD
glimdd_cgate_either(LIMDD e, uint32_t gateid, uint32_t control, uint32_t target, uint32_t nqubits, bool *ok)
{
    (void)e;
    (void)gateid;
    (void)control;
    (void)target;
    (void)nqubits;
    (void)ok;
    gates_not_landed("glimdd_cgate_either", "V5");
}

LIMDD
glimdd_swap(LIMDD e, uint32_t a, uint32_t b, uint32_t nqubits)
{
    (void)e;
    (void)a;
    (void)b;
    (void)nqubits;
    gates_not_landed("glimdd_swap", "V5");
}

/* --- Counters: step V0 ----------------------------------------------------------------------- */

SYLVAN_TLS glimdd_gblock_t *glimdd_gtls_block = NULL;

SYLVAN_NOINLINE glimdd_gblock_t *
glimdd_gblock_make(void)
{
    assert(glimdd_gtls_block == NULL);
    /* Zeroed, on a line of its own and padded to whole lines (sylvan_platform.h). */
    glimdd_gblock_t *b = (glimdd_gblock_t *)sylvan_alloc_padded(sizeof(glimdd_gblock_t));
    if (b == NULL) {
        fprintf(stderr, "sylvan: out of memory for a glimdd gate counter block\n");
        exit(1);
    }
    glimdd_gtls_block = b;
    return b;
}

/*
 * The sum of a read, in the caller's frame, beside the word that orders it (D109): the caller zeroes
 * the sum and releases the word; each worker acquires it, adds its block with relaxed atomics and
 * releases it; the caller acquires it once the TOGETHER task is done. Lace orders all of it already;
 * the word is what ThreadSanitizer is shown, and no static is written.
 */
typedef struct {
    glimdd_gstats_t   sum;
    _Atomic(uint64_t) word;
} gstats_read_t;

static void
gstats_add_own(gstats_read_t *r)
{
    const glimdd_gblock_t *b = glimdd_gtls_block;
    if (b == NULL) return;
#define GLIMDD_GSTATS_ADD(f) __atomic_fetch_add(&r->sum.f, b->stats.f, __ATOMIC_RELAXED);
    GLIMDD_GSTATS_FIELDS(GLIMDD_GSTATS_ADD)
#undef GLIMDD_GSTATS_ADD
}

VOID_TASK_1(glimdd_gstats_read_task, gstats_read_t *, r)
{
    (void)atomic_load_explicit(&r->word, memory_order_acquire);
    gstats_add_own(r);
    atomic_fetch_add_explicit(&r->word, 1, memory_order_release);
}

void
glimdd_gstats_read(glimdd_gstats_t *out)
{
    gstats_read_t r;
    memset(&r.sum, 0, sizeof(r.sum));
    atomic_store_explicit(&r.word, 0, memory_order_release);
    if (lace_is_running()) TOGETHER(glimdd_gstats_read_task, &r);
    (void)atomic_load_explicit(&r.word, memory_order_acquire);
    /* The caller's own block, if it is no worker: a worker's was in the task. */
    if (!lace_is_worker()) gstats_add_own(&r);
    *out = r.sum;
}

/* --- The session: step V0 -------------------------------------------------------------------- */

glimdd_gates_gc_line_t glimdd_gates_gc_line = { 0 };

static void
gblock_free_own(void)
{
    glimdd_gblock_t *b = glimdd_gtls_block;
    if (b == NULL) return;
    glimdd_gtls_block = NULL;
    sylvan_free_padded(b);
}

/* The argument keeps TOGETHER's variadic part from being empty, a C23 extension that -Wpedantic reports. */
VOID_TASK_1(glimdd_gblock_free_task, int, unused)
{
    (void)unused;
    gblock_free_own();
}

void
glimdd_gates_session_init(void)
{
    glimdd_gates_gc_line.every = 0;
}

void
glimdd_gates_session_quit(void)
{
    if (lace_is_running()) TOGETHER(glimdd_gblock_free_task, 0);
    gblock_free_own();
}

/* --- The test hook: step V0 ------------------------------------------------------------------- */

/*
 * A collection point for test_limdd_gen_opsgc (design 5.4), which each of M5's tasks calls at its
 * entry while the word is nonzero. Each worker counts its own calls in the gc_hook word of its block,
 * which no other worker writes and glimdd_gstats_read leaves out, and collects at every every-th of
 * them. A collection from inside a task is a CALL of limdd_gc, which opens a frame that every worker
 * joins (qsylvan_limdd_gc.h); what is live on any worker is on its refs at that point. The block is
 * not used after the CALL.
 */
VOID_TASK_IMPL_0(glimdd_gates_gc_hook)
{
    const uint64_t every = glimdd_gates_gc_line.every;
    if (every == 0) return;
    glimdd_gblock_t *b = glimdd_gtls_block != NULL ? glimdd_gtls_block : glimdd_gblock_make();
    b->gc_hook++;
    if (b->gc_hook % every != 0) return;
    CALL(limdd_gc);
}
