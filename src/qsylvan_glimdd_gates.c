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
 * of a root label by a gate of the group; step V3 the diagonal recursion and the public phase gate;
 * step V4 the recursion of a one-qubit gate at its target, with no control; step V5, which leaves no
 * stub, the recursion with controls above the target, the controls below it by projections and sums,
 * the swap, and the public gate calls with their dispatch.
 *
 * The only mutable state is the counter blocks, one per worker behind a thread-local pointer, and the
 * hook's word, on a line of its own, which the session's init and the tests (test_limdd_gen_opsgc, and
 * op0 and op13 of test_limdd_gen_ops) write between operations only. No lock. The recursions share results
 * through Sylvan's operation cache only, keyed on protected edges and integers (design 0.4, 5.3).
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
#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_gates.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_ops.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_limdd_gc.h"
#include "sylvan_edge_weights_complex.h"

/* M5 makes cells only through M1's makenode and M2's interning routines, as M3 (design 5.7). */
#pragma GCC poison llmsset_lookup llmsset_index_to_ptr glimdd_lookup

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
 *   SG0  no digit, no X-part, and no scalar to take out (the absolute rule, or lambda = 1): outer = I, inner = l,
 *        with no cell read. The zero map too, which no recursion passes, splits so.
 *   SG1  outer = lambda_e D(d_H) X^(x \ P): every digit for a diagonal gate, and for any other the
 *        digits on sets that miss P; lambda_e = lambda on exact weights and on floats under the hybrid
 *        rule, and 1 on floats under the absolute rule, where taking the scalar out and back would change
 *        the rounding and so which weights merge.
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
    const bool scalar = glimdd_session.exact || sylvan_edge_weights_merge_is_relative();
    if (l == LIMDD_LIM_ZERO ||
        (glimdd_lim_body(l) == 0 && (!scalar || glimdd_lim_weight(l) == EVBDD_ONE))) {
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
    /* SG2's quotient divides lambda by itself, which wgt_div answers with 1 by index, so it rounds nothing. */
    const EVBDD_WGT lambda_e = scalar ? glimdd_lim_weight(l) : EVBDD_ONE;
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

/*
 * The first lines of each of M5's tasks (design 5.1, 5.4): a safepoint, where the task joins a collection
 * that another worker has opened; the test hook while its word is set; and in Debug builds no scratch frame
 * open, as qsylvan_glimdd_scratch.h lets a task assert at its entry. The task's only live values there are
 * its arguments, which its caller keeps on the refs.
 */
#define GATES_TASK_ENTRY()                                                                         \
    do {                                                                                           \
        sylvan_gc_test();                                                                          \
        if (glimdd_gates_gc_line.every != 0) CALL(glimdd_gates_gc_hook);                           \
        assert(glimdd_scratch_depth() == 0);                                                       \
    } while (0)

/*
 * ThreadSanitizer builds only (D284): Lace's hand-off of a spawned task to a thief, and of its result back,
 * which TSan does not see (D82 (b)), shown on M3's hashed marks (canon.h) under two ids that no cache uses.
 * The owner gives the spawn mark of the spawned task's arguments before SPAWN and takes their done mark
 * after SYNC; each task takes the spawn mark of its own arguments first and gives their done mark before it
 * returns. Other builds compile none of it.
 */
#define GLIMDD_MARK_DG_SPAWN (UINT64_MAX - 1)
#define GLIMDD_MARK_DG_DONE (UINT64_MAX - 2)

/* The qubits of a list, ascending, into q; returns how many there are (0 to 4). */
static uint32_t
qlist_unpack(uint64_t A, uint32_t q[4])
{
    uint32_t nq = 0;
    while (A != 0 && nq < 4) {
        q[nq++] = glimdd_qlist_first(A);
        A = glimdd_qlist_rest(A);
    }
    return nq;
}

/*
 * The label l applied to the state of the edge c, on c's target: the zero edge for a zero c, and for a
 * product that the weight table merges with 0, since a live target carries no zero label.
 */
static LIMDD
label_times_edge(LIMDD_LIM l, LIMDD c)
{
    if (limdd_edge_is_zero(c)) return limdd_zero_edge();
    if (l == LIMDD_LIM_IDENTITY) return c;
    const LIMDD_LIM m = glimdd_lim_mul(l, limdd_label(c));
    return m == LIMDD_LIM_ZERO ? limdd_zero_edge() : limdd_bundle(m, limdd_target(c));
}

/* The least qubit a label acts on, from the summary of its bucket (no cell read): 255 for an empty body. */
static uint32_t
label_top(LIMDD_LIM l)
{
    uint32_t top = 255, nnz = 0;
    bool has_x = false, has_low = false;
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
    return top;
}

/* A result of glimdd_diag_task as it leaves the task: under ThreadSanitizer the done mark of its arguments first. */
static inline LIMDD
dg_done(LIMDD e, uint64_t A, uint64_t code, LIMDD res)
{
    GLIMDD_MARK_GIVE(GLIMDD_MARK_DG_DONE, e, A, code, 0);
    (void)e;
    (void)A;
    (void)code;
    return res;
}

/*
 * DG (design 2.3; the note's lem:recurse and cor:recurse-canon (i)). The diagonal gate named by code on the
 * qubits of the list A, applied to e, which is read at a level at or above A's first qubit: on the basis
 * states where the qubits of A but its last all read 1, it multiplies by w0 where the last reads 0 and by
 * w1 where it reads 1, (w0, w1) the code's two weights; elsewhere it changes nothing. So the controlled
 * phase whose target applies w_m^j has the weights 1 and w_m^j, the projector P_b on one qubit 1 - b and b,
 * and a diagonal gate id the two diagonal entries of its matrix.
 *   DG1  SG for a diagonal gate (lem:hoist): outer, made of every digit, the X-part off A and on exact
 *        weights the scalar, commutes with the gate, so the task works on (inner, t), inner = outer^-1 l,
 *        and multiplies outer back. outer stays on the refs inside the edge (outer, t) across that call.
 *   DG2  var, the level of this step: the least of the target's level, the first qubit inner acts on, and
 *        A's first qubit; nothing acts above var (lem:recurse (i)). For a diagonal gate inner is a scalar
 *        times flips on A, so its first qubit is never above A's; the general rule is the one V4 and V5
 *        share. var follows from the key, which so needs no level.
 *   DG3  the cache, keyed on (e, A, code): within a table epoch e's handle names its label and its target,
 *        and A and the code are integers, so the key holds no weight index (design 5.3).
 *   DG4  e's two halves at var (lem:split; lem:recurse (ii)): at a node its two edges, exchanged by the
 *        label's flip there; at a level e skips, both from e's own target.
 *   DG5  var is A's last qubit: the halves times w0 and w1, read from the code here, where they are used
 *        (lem:recurse (iii)(d)); a weight 0, as a projector has, makes the zero half, which MakeEdge turns
 *        into a dead branch.
 *   DG6  var is a control: the 0-half stays as it is, and the 1-half recurses on A without var, by CALL
 *        ((iii)(b)).
 *   DG7  var lies above A: both halves recurse on A, the high one spawned and the low one called ((iii)(a)).
 *   DG8  MakeEdge at var on the two new halves: every node it returns is a fully reduced one, and the
 *        result is in skip normal form at var (cor:recurse-canon (i)); the caller multiplies its outer in,
 *        and the public functions put the root in skip normal form at level 0.
 * Counts diag_miss for each entry it computes, and hoist through SG. Across each Lace call what is live is
 * on the refs: the cofactors, the low result before the SYNC, and outer inside (outer, t); no weight is held
 * across one.
 */
TASK_IMPL_3(LIMDD, glimdd_diag_task, LIMDD, e, uint64_t, A, uint64_t, code)
{
    GLIMDD_MARK_TAKE(GLIMDD_MARK_DG_SPAWN, e, A, code, 0);
    GATES_TASK_ENTRY();
    if (limdd_edge_is_zero(e) || A == 0) return dg_done(e, A, code, e);
    uint32_t q[4] = { 0, 0, 0, 0 };
    const uint32_t nq = qlist_unpack(A, q);
    LIMDD_LIM inner = LIMDD_LIM_IDENTITY;
    const LIMDD_LIM outer = glimdd_split_gate(limdd_label(e), q, nq, true, &inner);
    const LIMDD_TARG t = limdd_target(e);
    if (outer != LIMDD_LIM_IDENTITY) {
        /* DG1: the hoisted part commutes with the gate; it goes back on the result. */
        limdd_refs_push(limdd_bundle(outer, t));
        const LIMDD ie = limdd_refs_push(limdd_bundle(inner, t));
        const LIMDD r = CALL(glimdd_diag_task, ie, A, code);
        const LIMDD res = label_times_edge(outer, r);
        limdd_refs_pop(2);
        return dg_done(e, A, code, res);
    }

    /* DG2 */
    const uint32_t lev = limdd_level(t), top = label_top(inner);
    uint32_t var = lev < q[0] ? lev : q[0];
    if (top < var) var = top;

    /* DG3 */
    const uint64_t opid = GLIMDD_CODE_KIND(code) == 2 ? CACHE_GLIMDD_PROJECT : CACHE_GLIMDD_PHASE;
    LIMDD res = limdd_zero_edge();
    if (cache_get6(opid, e, A, code, 0, 0, &res, NULL)) {
        GLIMDD_MARK_TAKE(opid, e, A, code, 0);
        return dg_done(e, A, code, res);
    }
    GLIMDD_GCOUNT(diag_miss);

    /* DG4 */
    LIMDD lo = limdd_zero_edge(), hi = limdd_zero_edge();
    glimdd_cofactors(e, var, &lo, &hi);
    limdd_refs_push(lo);
    limdd_refs_push(hi);
    LIMDD nlo = lo, nhi = hi;
    if (var == q[0] && nq == 1) {
        /* DG5: the gate's last qubit. */
        EVBDD_WGT w0 = EVBDD_ZERO, w1 = EVBDD_ZERO;
        glimdd_dcode_weights(code, &w0, &w1);
        nlo = glimdd_scale(lo, w0);
        nhi = glimdd_scale(hi, w1);
    } else if (var == q[0]) {
        /* DG6: a control; the gate acts where it reads 1, on the qubits after it. */
        nhi = CALL(glimdd_diag_task, hi, glimdd_qlist_rest(A), code);
    } else {
        /* DG7: a level above the gate's qubits. */
        GLIMDD_MARK_GIVE(GLIMDD_MARK_DG_SPAWN, hi, A, code, 0);
        limdd_refs_spawn(SPAWN(glimdd_diag_task, hi, A, code));
        nlo = limdd_refs_push(CALL(glimdd_diag_task, lo, A, code));
        nhi = limdd_refs_sync(SYNC(glimdd_diag_task));
        GLIMDD_MARK_TAKE(GLIMDD_MARK_DG_DONE, hi, A, code, 0);
        limdd_refs_pop(1);
    }

    /* DG8 */
    limdd_refs_push(nlo);
    limdd_refs_push(nhi);
    res = glimdd_makeedge(var, nlo, nhi);
    limdd_refs_pop(4);
    GLIMDD_MARK_GIVE(opid, e, A, code, 0);
    cache_put6(opid, e, A, code, 0, 0, res, 0);
    return dg_done(e, A, code, res);
}

/* ThreadSanitizer builds only (D293): the hand-offs of glimdd_gate_task's spawn and of its result, as DG's (D284). */
#define GLIMDD_MARK_CG_SPAWN (UINT64_MAX - 5)
#define GLIMDD_MARK_CG_DONE (UINT64_MAX - 6)

/* A result of glimdd_gate_task as it leaves the task: under ThreadSanitizer the done mark of its arguments first. */
static inline LIMDD
cg_done(LIMDD e, uint64_t code, uint32_t target, LIMDD res)
{
    GLIMDD_MARK_GIVE(GLIMDD_MARK_CG_DONE, e, code, target, 0);
    (void)e;
    (void)code;
    (void)target;
    return res;
}

/*
 * CG with no control (design 2.4; the note's lem:recurse and cor:recurse-canon (i)). The one-qubit map u named by code
 * on the qubit target, applied to e, which is read at a level at or above target. u is a gate id's four entries or, for
 * the restriction of design 3.3, the matrix whose two rows both read 1 - b, then b; it need not be unitary, nor invertible.
 *   CG1  SG for a gate that is not diagonal (lem:hoist): outer, made of the digits on sets without target, the X-part
 *        off target and the scalar where SG takes it out, commutes with u, so the task works on (inner, t), inner = outer^-1 l,
 *        and multiplies outer back; outer stays on the refs inside the edge (outer, t) across that call.
 *   CG2  var, the level of this step: the least of the target's level, the first qubit inner acts on, and target. For a
 *        gate that is not diagonal inner keeps the digits on sets that hold target, and such a set may hold qubits above
 *        it (the note's exa:var-top), so var can lie above target; nothing acts above var (lem:recurse (i)). var follows
 *        from the key.
 *   CG3  the cache, keyed on (e, code, target): GATE for a gate id, RESTRICT for a restriction; no weight index.
 *   CG4  e's two halves at var (lem:split; lem:recurse (ii)): at a node its two edges, exchanged by the label's flip
 *        there; at a level e skips, both from e's own target.
 *   CG6  var is target: u's entries, read here, make the half b of the result u_b0 lo + u_b1 hi (lem:recurse (iii)(c),
 *        which mixes the halves): four scaled edges and two sums by glimdd_plus_task at var + 1, the high one spawned. A
 *        zero entry scales to the zero edge, which plus answers with the other operand, so X and Y need no sum.
 *   CG7  var lies above target: both halves recurse with the same gate, the high one spawned and the low one called
 *        ((iii)(a)).
 *   CG8  MakeEdge at var on the two new halves: every node it returns is a fully reduced one (cor:recurse-canon (i),
 *        with plus within its contract, design 3.1); the caller multiplies its outer in, and the public functions put
 *        the root in skip normal form at level 0.
 * Counts gate_miss for each entry it computes, and hoist through SG. Across each Lace call what is live is on the refs:
 * the cofactors, the four scaled edges, the low result before the SYNC, and outer inside (outer, t); u's entries are
 * read after the cofactors and used before the first SPAWN, so no weight is held across a call.
 */
TASK_IMPL_3(LIMDD, glimdd_gate_task, LIMDD, e, uint64_t, code, uint32_t, target)
{
    GLIMDD_MARK_TAKE(GLIMDD_MARK_CG_SPAWN, e, code, target, 0);
    GATES_TASK_ENTRY();
    if (limdd_edge_is_zero(e)) return cg_done(e, code, target, e);
    LIMDD_LIM inner = LIMDD_LIM_IDENTITY;
    const LIMDD_LIM outer = glimdd_split_gate(limdd_label(e), &target, 1, false, &inner);
    const LIMDD_TARG t = limdd_target(e);
    if (outer != LIMDD_LIM_IDENTITY) {
        /* CG1: the hoisted part commutes with u; it goes back on the result. */
        limdd_refs_push(limdd_bundle(outer, t));
        const LIMDD ie = limdd_refs_push(limdd_bundle(inner, t));
        const LIMDD r = CALL(glimdd_gate_task, ie, code, target);
        const LIMDD res = label_times_edge(outer, r);
        limdd_refs_pop(2);
        return cg_done(e, code, target, res);
    }

    /* CG2 */
    const uint32_t lev = limdd_level(t), top = label_top(inner);
    uint32_t var = lev < target ? lev : target;
    if (top < var) var = top;

    /* CG3 */
    const uint64_t opid = GLIMDD_CODE_KIND(code) == 1 ? CACHE_GLIMDD_RESTRICT : CACHE_GLIMDD_GATE;
    LIMDD res = limdd_zero_edge();
    if (cache_get6(opid, e, code, target, 0, 0, &res, NULL)) {
        GLIMDD_MARK_TAKE(opid, e, code, target, 0);
        return cg_done(e, code, target, res);
    }
    GLIMDD_GCOUNT(gate_miss);

    /* CG4 */
    LIMDD lo = limdd_zero_edge(), hi = limdd_zero_edge();
    glimdd_cofactors(e, var, &lo, &hi);
    limdd_refs_push(lo);
    limdd_refs_push(hi);
    long pushed = 2;
    LIMDD nlo = lo, nhi = hi;
    if (var == target) {
        /* CG6: the gate's qubit; its entries read here, where they are used. */
        EVBDD_WGT u[4] = { EVBDD_ZERO, EVBDD_ZERO, EVBDD_ZERO, EVBDD_ZERO };
        glimdd_ucode_weights(code, u);
        const LIMDD a = limdd_refs_push(glimdd_scale(lo, u[0]));
        const LIMDD b = limdd_refs_push(glimdd_scale(hi, u[1]));
        const LIMDD c = limdd_refs_push(glimdd_scale(lo, u[2]));
        const LIMDD d = limdd_refs_push(glimdd_scale(hi, u[3]));
        GLIMDD_MARK_GIVE(GLIMDD_MARK_PL_SPAWN, c, d, var + 1, 0);
        limdd_refs_spawn(SPAWN(glimdd_plus_task, c, d, var + 1));
        nlo = limdd_refs_push(CALL(glimdd_plus_task, a, b, var + 1));
        nhi = limdd_refs_sync(SYNC(glimdd_plus_task));
        GLIMDD_MARK_TAKE(GLIMDD_MARK_PL_DONE, c, d, var + 1, 0);
        pushed += 5;
    } else {
        /* CG7: a level above the gate's qubit. */
        GLIMDD_MARK_GIVE(GLIMDD_MARK_CG_SPAWN, hi, code, target, 0);
        limdd_refs_spawn(SPAWN(glimdd_gate_task, hi, code, target));
        nlo = limdd_refs_push(CALL(glimdd_gate_task, lo, code, target));
        nhi = limdd_refs_sync(SYNC(glimdd_gate_task));
        GLIMDD_MARK_TAKE(GLIMDD_MARK_CG_DONE, hi, code, target, 0);
        pushed += 1;
    }

    /* CG8 */
    limdd_refs_push(nlo);
    limdd_refs_push(nhi);
    res = glimdd_makeedge(var, nlo, nhi);
    limdd_refs_pop(pushed + 2);
    GLIMDD_MARK_GIVE(opid, e, code, target, 0);
    cache_put6(opid, e, code, target, 0, 0, res, 0);
    return cg_done(e, code, target, res);
}

/* ThreadSanitizer builds only (D284, D293; V5): the hand-offs of glimdd_cgate_task's spawn and of its result, as DG's. */
#define GLIMDD_MARK_CC_SPAWN (UINT64_MAX - 7)
#define GLIMDD_MARK_CC_DONE (UINT64_MAX - 8)

/* A result of glimdd_cgate_task as it leaves the task: under ThreadSanitizer the done mark of its arguments first. */
static inline LIMDD
cc_done(LIMDD e, uint64_t code, uint64_t controls, uint32_t target, LIMDD res)
{
    GLIMDD_MARK_GIVE(GLIMDD_MARK_CC_DONE, e, code, controls, target);
    (void)e;
    (void)code;
    (void)controls;
    (void)target;
    return res;
}

/*
 * CG with controls (design 2.4; the note's lem:recurse and cor:recurse-canon (i)). The one-qubit map u named by code on
 * the qubit target, where every qubit of the list controls reads 1, applied to e, which is read at a level at or above
 * the first control; every control lies above target (a control below it is design 2.5's, glimdd_cgate). The case of
 * no control is glimdd_gate_task's, with its own cache id, and this task hands it over.
 *   CC1  SG on the controls and target, for a gate that is not diagonal (lem:hoist): outer, made of the digits on sets
 *        that hold none of those qubits, the X-part off them and the scalar where SG takes it out, commutes with the
 *        controlled map, so the task works on (inner, t), inner = outer^-1 l, and multiplies outer back; outer stays on
 *        the refs inside the edge (outer, t) across that call.
 *   CC2  var, the level of this step: the least of the target's level, the first qubit inner acts on, and the first
 *        control (lem:recurse (i)); inner may act above the controls (a digit whose set holds one of them and a qubit
 *        above it), as in CG2. var follows from the key.
 *   CC3  the cache, keyed on (e, code, controls, target) under CGATE: within a table epoch e's handle names its label
 *        and its target, and the rest are integers, so the key holds no weight index (design 5.3).
 *   CC4  e's two halves at var (lem:split; lem:recurse (ii)), at a node or at a level e skips alike.
 *   CC5  var is the first control: the 0-half stays as it is, and the 1-half takes the map with the other controls
 *        ((iii)(b)), by CALL: this task on the rest of the list, or glimdd_gate_task where none is left.
 *   CC7  var lies above the first control: both halves recurse with the same map, the high one spawned and the low one
 *        called ((iii)(a)).
 *   CC8  MakeEdge at var on the two new halves (cor:recurse-canon (i)); the caller multiplies its outer in, and the
 *        public functions put the root in skip normal form at level 0.
 * (No step at the target: below the last control the map is glimdd_gate_task's CG6.) Counts cgate_miss for each entry
 * it computes, and hoist through SG. Across each Lace call what is live is on the refs: the cofactors, the low result
 * before the SYNC, and outer inside (outer, t).
 */
TASK_IMPL_4(LIMDD, glimdd_cgate_task, LIMDD, e, uint64_t, code, uint64_t, controls, uint32_t, target)
{
    GLIMDD_MARK_TAKE(GLIMDD_MARK_CC_SPAWN, e, code, controls, target);
    GATES_TASK_ENTRY();
    if (limdd_edge_is_zero(e)) return cc_done(e, code, controls, target, e);
    if (controls == 0) return cc_done(e, code, controls, target, CALL(glimdd_gate_task, e, code, target));
    uint32_t q[4] = { 0, 0, 0, 0 };
    const uint32_t nc = qlist_unpack(controls, q);
    assert(nc >= 1 && nc <= 3 && q[nc - 1] < target);
    q[nc] = target;
    LIMDD_LIM inner = LIMDD_LIM_IDENTITY;
    const LIMDD_LIM outer = glimdd_split_gate(limdd_label(e), q, nc + 1, false, &inner);
    const LIMDD_TARG t = limdd_target(e);
    if (outer != LIMDD_LIM_IDENTITY) {
        /* CC1: the hoisted part commutes with the controlled map; it goes back on the result. */
        limdd_refs_push(limdd_bundle(outer, t));
        const LIMDD ie = limdd_refs_push(limdd_bundle(inner, t));
        const LIMDD r = CALL(glimdd_cgate_task, ie, code, controls, target);
        const LIMDD res = label_times_edge(outer, r);
        limdd_refs_pop(2);
        return cc_done(e, code, controls, target, res);
    }

    /* CC2 */
    const uint32_t lev = limdd_level(t), top = label_top(inner);
    uint32_t var = lev < q[0] ? lev : q[0];
    if (top < var) var = top;

    /* CC3 */
    LIMDD res = limdd_zero_edge();
    if (cache_get6(CACHE_GLIMDD_CGATE, e, code, controls, target, 0, &res, NULL)) {
        GLIMDD_MARK_TAKE(CACHE_GLIMDD_CGATE, e, code, controls, target);
        return cc_done(e, code, controls, target, res);
    }
    GLIMDD_GCOUNT(cgate_miss);

    /* CC4 */
    LIMDD lo = limdd_zero_edge(), hi = limdd_zero_edge();
    glimdd_cofactors(e, var, &lo, &hi);
    limdd_refs_push(lo);
    limdd_refs_push(hi);
    long pushed = 2;
    LIMDD nlo = lo, nhi = hi;
    if (var == q[0]) {
        /* CC5: the first control; the map acts where it reads 1, with the controls after it. */
        const uint64_t rest = glimdd_qlist_rest(controls);
        nhi = rest == 0 ? CALL(glimdd_gate_task, hi, code, target) : CALL(glimdd_cgate_task, hi, code, rest, target);
    } else {
        /* CC7: a level above the map's qubits. */
        GLIMDD_MARK_GIVE(GLIMDD_MARK_CC_SPAWN, hi, code, controls, target);
        limdd_refs_spawn(SPAWN(glimdd_cgate_task, hi, code, controls, target));
        nlo = limdd_refs_push(CALL(glimdd_cgate_task, lo, code, controls, target));
        nhi = limdd_refs_sync(SYNC(glimdd_cgate_task));
        GLIMDD_MARK_TAKE(GLIMDD_MARK_CC_DONE, hi, code, controls, target);
        pushed += 1;
    }

    /* CC8 */
    limdd_refs_push(nlo);
    limdd_refs_push(nhi);
    res = glimdd_makeedge(var, nlo, nhi);
    limdd_refs_pop(pushed + 2);
    GLIMDD_MARK_GIVE(CACHE_GLIMDD_CGATE, e, code, controls, target);
    cache_put6(CACHE_GLIMDD_CGATE, e, code, controls, target, 0, res, 0);
    return cc_done(e, code, controls, target, res);
}

/* --- The public gate calls: steps V3 and V5 -------------------------------------------------- */

/*
 * The phase (R_m)^j on the nq qubits, controlled by all of them but one (design 2.8). GL first: a phase that
 * is a label of the group goes to the root (RL; the note's cor:member and cor:gate-root), which makes no
 * node; any other goes to DG by its phase code, (m, j) reduced, and DG's result to skip normal form at level
 * 0 (lem:recurse, cor:recurse-canon (i)). The qubits may come in any order. GL stops the run on a bad list of
 * qubits or m = 0 (design 1.1), and DG5 on a phase that is not exact on qisq2 weights (design 4.1). e is
 * read at level 0 and kept by the caller; from a worker the recursion runs on the calling worker's frame.
 */
LIMDD
glimdd_phase_gate(LIMDD e, const uint32_t *qubits, uint32_t nq, uint32_t m, uint32_t j)
{
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = LIMDD_GATE_PHASE;
    d.nq = nq;
    for (uint32_t i = 0; i < nq && i < 4; i++) d.qubits[i] = qubits[i];
    d.m = m;
    d.j = j;
    const LIMDD_LIM L = glimdd_gate_label(&d);
    if (L != 0) return glimdd_apply_label(e, L);
    const uint64_t A = glimdd_qlist(qubits, nq);
    const uint64_t code = glimdd_dcode_phase(m, j);
    return glimdd_edge_canonical(0, RUN(glimdd_diag_task, e, A, code));
}

/*
 * The arguments of a public gate call (D299): nqubits must be the session's, the gate id one of the gate table's rows,
 * the gate's qubits 1 to 4 (the controls and the target), none named twice and each one of the session's. Stops the run
 * with a message otherwise, before anything is read or counted.
 */
static void
gate_call_check(uint32_t gateid, const uint32_t *controls, uint32_t nc, uint32_t target, uint32_t nqubits)
{
    if (nqubits != glimdd_session.n) {
        fprintf(stderr, "glimdd: a gate call names %u qubits, and the session has %u\n", nqubits, glimdd_session.n);
        exit(1);
    }
    if (gateid >= num_static_gates) gates_bad_argument("glimdd: gate id %u is not a row of the gate table", gateid);
    if (nc > 3) gates_bad_argument("glimdd: a gate on more than 4 qubits (%u named)", nc + 1);
    uint32_t all[4] = { 0, 0, 0, 0 }, sorted[4] = { 0, 0, 0, 0 };
    for (uint32_t i = 0; i < nc; i++) all[i] = controls[i];
    all[nc] = target;
    gate_qubits_sorted(all, nc + 1, sorted);
    for (uint32_t i = 0; i <= nc; i++) gate_qubit_check(sorted[i]);
}

/*
 * Design 2.5 (the note's cor:recurse-canon (ii)): the gate id's one-qubit map u on target, controlled by the qubits above
 * it (na of them, ascending, maybe none) and by those below it (nb >= 1, ascending b_1 < ... < b_r), applied to e, which
 * is read at level 0 and kept by the caller. With P0, P1 the projections of a qubit on 0 and 1, Ca the controls above
 * and U_t the map u on target,
 *   C u e = sum_{i=1..r} P1(b_1) ... P1(b_{i-1}) P0(b_i) e + C_{Ca} U_t (P1(b_1) ... P1(b_r) e),
 * r + 1 terms whose supports are disjoint (they differ in the first control below target that reads 0), so no sum adds
 * two nonzero amplitudes and none can leave noise on floats. The projections are DG's (design 3.3's map, without the
 * public projection's count or normal form, which (ii) does not need); the last term is CG with the controls above, or,
 * with none above, the root label of u where u is a label of the group (X, and Y where q is even, with X in it), and
 * glimdd_gate_task otherwise; the sums are taken as (ii) nests them, term_r first and term_1 last, each by
 * glimdd_plus_task within the sum contract of design 3.1; and skip normal form at level 0 after the last one. GL's label
 * is made after the projections, just before its use, so that no label is held across a Lace call. Every edge made here
 * stays on the refs until the result is made. Counts below.
 */
static LIMDD
gate_below(LIMDD e, uint32_t gateid, const uint32_t *above, uint32_t na, const uint32_t *below, uint32_t nb, uint32_t target)
{
    GLIMDD_GCOUNT(below);
    const uint64_t code = glimdd_ucode_gateid(gateid);
    LIMDD terms[3] = { limdd_zero_edge(), limdd_zero_edge(), limdd_zero_edge() };
    LIMDD cur = e;
    for (uint32_t i = 0; i < nb; i++) {
        const uint64_t B = glimdd_qlist(&below[i], 1);
        terms[i] = limdd_refs_push(RUN(glimdd_diag_task, cur, B, glimdd_dcode_proj(0)));
        cur = limdd_refs_push(RUN(glimdd_diag_task, cur, B, glimdd_dcode_proj(1)));
    }
    LIMDD res = limdd_zero_edge();
    if (na > 0) {
        res = RUN(glimdd_cgate_task, cur, code, glimdd_qlist(above, na), target);
    } else {
        LIMDD_LIM L = 0;
        if (gateid == GATEID_X || gateid == GATEID_Y) {
            limdd_gate_desc_t d;
            memset(&d, 0, sizeof(d));
            d.kind = gateid == GATEID_X ? LIMDD_GATE_X : LIMDD_GATE_Y;
            d.nq = 1;
            d.qubits[0] = target;
            L = glimdd_gate_label(&d);
        }
        res = L != 0 ? glimdd_apply_label(cur, L) : RUN(glimdd_gate_task, cur, code, target);
    }
    limdd_refs_push(res);
    for (uint32_t i = nb; i-- > 0;) res = limdd_refs_push(RUN(glimdd_plus_task, terms[i], res, 0));
    res = glimdd_edge_canonical(0, res);
    limdd_refs_pop((long)(3 * nb + 1));
    return res;
}

/*
 * The dispatch of design 2.8 for a gate id, its arguments checked (gate_call_check): the map gates[gateid] on target,
 * controlled by the nc controls, in any position. The gate is classified from its id and its entries, read here before
 * any Lace call and read again at their use (design 5.3):
 *   X, Y   with no control: GL first, and a label of the group goes to the root (RL; cor:member, cor:gate-root);
 *   phase  an id glimdd_gateid_phase knows: glimdd_phase_gate on all its qubits, as a phase is symmetric in them (GL,
 *          or DG by its phase code);
 *   none   on qisq2 an id whose four entries are all 0, as the gate table leaves R_k for k > 3 there: the run stops;
 *   diag   off-diagonal entries 0: with no control, or with u00 = 1 (then symmetric in its qubits), DG by its gate-id
 *          code on all its qubits sorted, which multiplies by u00 and u11 and needs no scale first (design 2.8's rz);
 *   else   CG: no control, glimdd_gate_task; every control above target, glimdd_cgate_task; a control below, design
 *          2.5 (gate_below). A controlled diagonal map with u00 != 1 (a controlled dynamic rz) comes here too.
 * Every path but the root label's and gate_below's ends in skip normal form at level 0 here; those end in it already.
 * Plain function calls but the tasks' RUNs, which run on the calling worker's frame; e is kept by the caller.
 */
static LIMDD
gate_dispatch(LIMDD e, uint32_t gateid, const uint32_t *controls, uint32_t nc, uint32_t target)
{
    if (nc == 0 && (gateid == GATEID_X || gateid == GATEID_Y)) {
        limdd_gate_desc_t d;
        memset(&d, 0, sizeof(d));
        d.kind = gateid == GATEID_X ? LIMDD_GATE_X : LIMDD_GATE_Y;
        d.nq = 1;
        d.qubits[0] = target;
        const LIMDD_LIM L = glimdd_gate_label(&d);
        if (L != 0) return glimdd_apply_label(e, L);
    }
    uint32_t all[4] = { 0, 0, 0, 0 };
    for (uint32_t i = 0; i < nc; i++) all[i] = controls[i];
    all[nc] = target;
    uint32_t m = 0, j = 0;
    if (glimdd_gateid_phase(gateid, &m, &j)) return glimdd_phase_gate(e, all, nc + 1, m, j);
    if (glimdd_session.exact && gates[gateid][0] == EVBDD_ZERO && gates[gateid][1] == EVBDD_ZERO && gates[gateid][2] == EVBDD_ZERO &&
        gates[gateid][3] == EVBDD_ZERO)
        gates_bad_argument("glimdd: gate %u has no entries on qisq2 weights", gateid);
    if (gates[gateid][1] == EVBDD_ZERO && gates[gateid][2] == EVBDD_ZERO && (nc == 0 || gates[gateid][0] == EVBDD_ONE))
        return glimdd_edge_canonical(0, RUN(glimdd_diag_task, e, glimdd_qlist(all, nc + 1), glimdd_dcode_gateid(gateid)));
    const uint64_t code = glimdd_ucode_gateid(gateid);
    if (nc == 0) return glimdd_edge_canonical(0, RUN(glimdd_gate_task, e, code, target));
    uint32_t above[3] = { 0, 0, 0 }, below[3] = { 0, 0, 0 }, sorted[4] = { 0, 0, 0, 0 }, na = 0, nb = 0;
    gate_qubits_sorted(controls, nc, sorted);
    for (uint32_t i = 0; i < nc; i++) {
        if (sorted[i] < target) above[na++] = sorted[i];
        else below[nb++] = sorted[i];
    }
    if (nb == 0) return glimdd_edge_canonical(0, RUN(glimdd_cgate_task, e, code, glimdd_qlist(above, na), target));
    return gate_below(e, gateid, above, na, below, nb, target);
}

/* The gate id on target (design 2.8, 3.6): a root label, DG or CG by the dispatch's classification. */
LIMDD
glimdd_gate(LIMDD e, uint32_t gateid, uint32_t target, uint32_t nqubits)
{
    gate_call_check(gateid, NULL, 0, target, nqubits);
    return gate_dispatch(e, gateid, NULL, 0, target);
}

/* The gate id on target controlled by the nc controls, each above or below it (design 2.4, 2.5, 2.8). */
LIMDD
glimdd_cgate(LIMDD e, uint32_t gateid, const uint32_t *controls, uint32_t nc, uint32_t target, uint32_t nqubits)
{
    gate_call_check(gateid, controls, nc, target, nqubits);
    return gate_dispatch(e, gateid, controls, nc, target);
}

/*
 * One control in either position (design 3.6): a control below the target needs no identity that reorders the qubits,
 * as design 2.5 serves it, so *ok is always set true.
 */
LIMDD
glimdd_cgate_either(LIMDD e, uint32_t gateid, uint32_t control, uint32_t target, uint32_t nqubits, bool *ok)
{
    const LIMDD r = glimdd_cgate(e, gateid, &control, 1, target, nqubits);
    *ok = true;
    return r;
}

/*
 * The swap of qubits a and b (design 2.6) as three controlled X, for a < b: CX(a -> b), CX(b -> a), CX(a -> b), the middle
 * one with its control below its target (design 2.5), so that every group has what it needs. a = b returns e in skip
 * normal form at level 0, which is e itself for an e in that form, with nothing counted (D299, D309). Counts swap. Each
 * intermediate edge stays on the refs while the next gate runs.
 */
LIMDD
glimdd_swap(LIMDD e, uint32_t a, uint32_t b, uint32_t nqubits)
{
    gate_call_check(GATEID_X, &a, 0, a, nqubits);
    gate_call_check(GATEID_X, &b, 0, b, nqubits);
    if (a == b) return glimdd_edge_canonical(0, e);
    const uint32_t lo = a < b ? a : b, hi = a < b ? b : a;
    GLIMDD_GCOUNT(swap);
    const LIMDD e1 = limdd_refs_push(gate_dispatch(e, GATEID_X, &lo, 1, hi));
    const LIMDD e2 = limdd_refs_push(gate_dispatch(e1, GATEID_X, &hi, 1, lo));
    const LIMDD r = gate_dispatch(e2, GATEID_X, &lo, 1, hi);
    limdd_refs_pop(2);
    return r;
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

#ifdef GLIMDD_MARKS_TSAN
#include <sched.h>

/*
 * ThreadSanitizer builds only (D354): the hook's collection, which opens inside an operation, with every worker's history
 * handed to every other before it and after it, as the tests hand off around a collection they make between operations
 * (D82 (c)). TSan sees none of Lace's frames (D82 (b)), so it would read the collector's work and the operations of the
 * other workers on both sides of it as races: the collector's last read of the weight table's estimate, say, and an
 * addition to it by a worker whose operation went on after the frame. Every worker joins one TOGETHER task: each leaf
 * releases on the task's word and, once every leaf has, acquires on it; then the hook's worker collects while the others
 * wait in the task, joining the collection's frame; then the same hand-off again, so that no worker goes back to its
 * operation before it has acquired what the collection did. The task's state lives in the hook's frame and goes down by
 * its address; each leaf's last touch of it is a release that the hook's worker acquires before its frame goes on, so
 * that TSan sees the leaves done with it before that stack is used again. Every wait yields to a frame another worker
 * opens. Other builds compile none of it.
 */
typedef struct {
    _Atomic(uint64_t) word;
    _Atomic(uint32_t) gave[2], collected, owner, workers, left;
} gates_tsan_gc_t;

#define GATES_TSAN_HANDOFF(c, r)                                                                   \
    do {                                                                                           \
        const uint32_t gates_w = atomic_load_explicit(&(c)->workers, memory_order_acquire);        \
        atomic_fetch_add_explicit(&(c)->word, 1, memory_order_release);                            \
        atomic_fetch_add_explicit(&(c)->gave[r], 1, memory_order_acq_rel);                         \
        while (atomic_load_explicit(&(c)->gave[r], memory_order_acquire) < gates_w) {              \
            YIELD_NEWFRAME();                                                                      \
            sched_yield();                                                                         \
        }                                                                                          \
        (void)atomic_load_explicit(&(c)->word, memory_order_acquire);                              \
    } while (0)

VOID_TASK_1(gates_tsan_gc_task, gates_tsan_gc_t *, c)
{
    GATES_TSAN_HANDOFF(c, 0);
    if ((uint32_t)LACE_WORKER_ID == atomic_load_explicit(&c->owner, memory_order_acquire)) {
        CALL(limdd_gc);
        atomic_store_explicit(&c->collected, 1, memory_order_release);
    } else {
        while (atomic_load_explicit(&c->collected, memory_order_acquire) == 0) {
            YIELD_NEWFRAME();
            sched_yield();
        }
    }
    GATES_TSAN_HANDOFF(c, 1);
    atomic_fetch_add_explicit(&c->left, 1, memory_order_release);
}

/* The hook's collection under ThreadSanitizer: the task above on every worker, from the hook's worker owner. */
static void
gates_tsan_collect(uint32_t owner)
{
    gates_tsan_gc_t c;
    atomic_init(&c.word, 0);
    atomic_init(&c.gave[0], 0);
    atomic_init(&c.gave[1], 0);
    atomic_init(&c.collected, 0);
    atomic_init(&c.owner, 0);
    atomic_init(&c.workers, 0);
    atomic_init(&c.left, 0);
    atomic_store_explicit(&c.owner, owner, memory_order_release);
    atomic_store_explicit(&c.workers, lace_workers(), memory_order_release);
    TOGETHER(gates_tsan_gc_task, &c);
    while (atomic_load_explicit(&c.left, memory_order_acquire) < lace_workers()) sched_yield();
}

#define GATES_HOOK_COLLECT() gates_tsan_collect((uint32_t)LACE_WORKER_ID)
#else
#define GATES_HOOK_COLLECT() CALL(limdd_gc)
#endif

/*
 * A collection point for test_limdd_gen_opsgc (design 5.4), which each of M5's tasks calls at its
 * entry while the word is nonzero. Each worker counts its own calls in the gc_hook word of its block,
 * which no other worker writes and glimdd_gstats_read leaves out, and collects at every every-th of
 * them. A collection from inside a task is a CALL of limdd_gc, which opens a frame that every worker
 * joins (qsylvan_limdd_gc.h); what is live on any worker is on its refs at that point. The block is
 * not used after the CALL. Under ThreadSanitizer the CALL sits between two hand-offs of every worker
 * (gates_tsan_collect, D354).
 */
VOID_TASK_IMPL_0(glimdd_gates_gc_hook)
{
    const uint64_t every = glimdd_gates_gc_line.every;
    if (every == 0) return;
    glimdd_gblock_t *b = glimdd_gtls_block != NULL ? glimdd_gtls_block : glimdd_gblock_make();
    b->gc_hook++;
    if (b->gc_hook % every != 0) return;
    GATES_HOOK_COLLECT();
}
