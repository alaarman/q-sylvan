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
 * The algebras of the generalised LIMDD (qsylvan_glimdd_sets.h, THE ALGEBRA): k0 against sparse,
 * which must agree bit for bit.
 *
 * The parts:
 *   A   the set codec and the elements, with no session: at k = 0, q in {2, 4, 8}, with and
 *       without X, on n in {1..9, 31..33, 63, 64} and, where the width has them, 65, 127 and 128.
 *       The accessors level_M, level_T, set_col and col_set on every column, chibit on every
 *       column against random masks, and every routine on elements (mul, inv, prod, psi_phi,
 *       phi_row, split, tensor, ctl, node_row, apply_basis) on 200 random inputs each, the
 *       outputs apart from the inputs and on them: run under sparse and under k0, switched by
 *       glimdd_algebra_force, every lane, phase and mask equal, and the lanes past an output
 *       untouched. The same on rings other than Z_q, which the routines take as given. The k0
 *       flag cleared by every glimdd_sets_init, at k = 0 too, and by glimdd_sets_quit; a session
 *       that asks for k0 runs it, and its quit clears it; the refusals of k0, and of an algebra
 *       that is none of the three, in forked children; auto, the default, resolved to k0 at k = 0
 *       and q in {2, 4, 8}, with and without X, and to sparse elsewhere (q = 16 with and without
 *       X among them), and sparse or k0 asked kept.
 *   B   the lane kernels of qsylvan_glimdd_zn.h (zn_reduce_lanes, zn_scale, zn_axpy, zn_combine2),
 *       which split once per call on the mask under every algebra, against M7's per-lane loops,
 *       copied here, and against uint64 arithmetic modulo N: N in {1..17, 32, 64, 2^15, 49152,
 *       65521, 65535, 2^16}, lengths 0 to 130 at 8 offsets, the second row at another offset;
 *       lanes random, N - 1 and N - 2 with multipliers N - 1 and N - 2, or multipliers 0, 1 and
 *       N - 1; exact-size heap blocks, the lanes around each row untouched.
 *   C   circuits in sessions, a session under sparse and then one under k0 (glimdd_set_algebra),
 *       in G(0,q) and G(0,q,X) for q in {2, 4, 8}, on qisq2 weights. The circuits are
 *       test_limdd_gen_circ's model (the T gate; h, s, sdg, x, y, z; cx, cz, swap; a control
 *       below its target half the time), applied as it applies them (glimdd_gate,
 *       glimdd_cgate_either, glimdd_swap). Each session records after every gate the root edge
 *       word, the stored and quasi-reduced nodes of every level and the fills of the node, body,
 *       LIM, store and weight tables, and at the end the amplitudes at every basis state of the
 *       circuit's qubits, or at 1024 of them, and at some with a qubit outside them set.
 *   (a)  60 circuits of 5n gates, n from 3 to 16, one session per group, n and algebra, at
 *        1 worker, tables so large that no collection runs (asserted): k0's records are
 *        sparse's, every word of them.
 *   (b)  the same at 2 workers, or at GLIMDD_TEST_WORKERS where that is more: both algebras'
 *        counts after every gate and amplitudes at the end are (a)'s sparse ones.
 *   (c)  word boundaries: 300 gates on the 18 qubits that straddle bit 63/64 of a mask, 55 to
 *        72 of 73 at two words or more and 46 to 63 of 64 at one, in (0,2,X) and (0,8,X), at
 *        1 worker: k0's records are sparse's.
 *   (d)  collections: (a)'s first 10 circuits on at most 10 qubits, a collection
 *        (RUN(limdd_gc), the state on the refs, as test_limdd_gen_opsgc's gg6) after every 8th
 *        gate, at 1 worker, under sparse and under k0: k0's records are sparse's, with the
 *        amplitudes at 64 basis states after every gate, and both runs' counts after every
 *        gate and amplitudes at the end are (a)'s. No other collection runs (asserted).
 *   (e)  states from amplitudes, as test_limdd_gen_xdiff's xd1 draws them, built by
 *        glimdd_from_amps in (0,2,X), (0,4,X) and (0,8,X) on 4 to 12 qubits: pairs
 *        |0> r + |1> mu Z^z X^x r, with r the state of a Clifford or a Clifford+T circuit or a
 *        random one, and cosets of random codes. A session per group, n and algebra, at 1 worker,
 *        no collection (asserted): every amplitude reads its input's weight under both, and k0's
 *        root edge words, fills and per-level counts after every state are sparse's.
 *       Whether a collection runs on its own between gates is decided by a counter that outlives
 *       a session (limdd_gc_wanted), so collections that the tables ask for are compared across
 *       processes, by test_sim_qasm_glimdd.py, and not here.
 *
 * R4X keeps each pool row's first nonzero top column under k0 (qsylvan_glimdd_r4x.c). The
 * circuits of (a) to (d) seldom give a pool where a merge or a pivot's scaling moves that column
 * in a way that matters, so a column kept stale passes them in a Release build. The pairs of (e)
 * give such pools, and so does the gen suite, which runs k0 at k = 0; a Debug build also checks
 * every column against a fresh scan (r4x_keep_k0).
 *
 * For runs by hand; the defaults are what ctest runs. GLIMDD_TEST_SEED and GLIMDD_TEST_SCALE (a
 * factor on the random cases and circuits) go deeper, GLIMDD_TEST_PARTS ("a,b,c") runs some of
 * the parts, and GLIMDD_TEST_WORKERS sets (b)'s workers where it is more than 2.
 */

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "qsylvan_gates.h"
#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_build.h"
#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_gates.h"
#include "qsylvan_glimdd_group.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_zn.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_inspect.h"
#include "qsylvan_limdd_lim.h"
#include "qsylvan_limdd_node.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_oracle_m3.h"
#include "limdd_gen_session.h"
#include "test_assert.h"

#if defined(__SANITIZE_ADDRESS__)
#define TEST_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define TEST_ASAN 1
#endif
#endif

/* The largest session: the width's qubits, and at most 255, as a key holds a qubit in 8 bits. */
#define TEST_MAX_QUBITS (LIMDD_MAX_QUBITS < 255 ? LIMDD_MAX_QUBITS : 255)

static uint64_t test_seed = UINT64_C(20261206);
static uint32_t test_scale = 1;

static uint64_t
rnd(uint64_t *s)
{
    uint64_t z = (*s += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

static uint64_t
rnd_below(uint64_t *rng, uint64_t n)
{
    return rnd(rng) % n;
}

/* The close of a frame of the test's own: every library routine in it closed its own frames. */
#define FRAME_CLOSE(f)                                                                       \
    do {                                                                                     \
        test_assert(glimdd_scratch_depth() == (f).depth + 1);                                \
        glimdd_scratch_close(f);                                                             \
    } while (0)

/* --- Forked children ------------------------------------------------------------------------ */

#ifdef TEST_ASAN
/* A child that stops leaves what it holds; it leaves before LeakSanitizer looks, keeping its status. */
static void
child_leave(void)
{
    _exit(1);
}
#endif

/* What the last child said on stderr. */
static char child_said[4096];

/*
 * Run body(arg) in a child, with its stderr in child_said: it must end with exit status 1 and say
 * text. Lace is not running here, so the fork copies a single thread.
 */
static int
child_refused(void (*body)(const void *), const void *arg, const char *text, const char *what)
{
    int fd[2] = { -1, -1 };
    test_assert(pipe(fd) == 0);
    fflush(stdout);
    fflush(stderr);
    const pid_t pid = fork();
    test_assert(pid >= 0);
    if (pid == 0) {
        close(fd[0]);
        if (dup2(fd[1], 2) < 0) _exit(2);
#ifdef TEST_ASAN
        if (atexit(child_leave) != 0) _exit(2);
#endif
        body(arg);
        _exit(0);
    }
    close(fd[1]);
    size_t len = 0;
    for (;;) {
        const ssize_t r = read(fd[0], child_said + len, sizeof(child_said) - 1 - len);
        if (r <= 0) break;
        len += (size_t)r;
    }
    child_said[len] = '\0';
    close(fd[0]);
    int st = 0;
    test_assert(waitpid(pid, &st, 0) == pid);
    if (!WIFEXITED(st) || WEXITSTATUS(st) != 1 || strstr(child_said, text) == NULL) {
        fprintf(stderr, "%s: wanted exit status 1 saying \"%s\"; wait status %d, it said:\n%s\n", what, text, st,
                child_said);
        return 1;
    }
    return 0;
}

/* --- Part A: the set codec and the elements, k0 against sparse ------------------------------ */

/* Lanes past every output, which a routine must leave as they were. */
#define CANARY 8

/* The fill of the outputs of each run, so that a lane one run leaves unwritten differs. */
static const glimdd_dig_t a_fill[2] = { 0x5a5a, 0xa5a5 };

/* Run under k0 or under sparse. */
static void
a_algebra(int k0)
{
    glimdd_algebra_force(k0 ? GLIMDD_ALGEBRA_K0 : GLIMDD_ALGEBRA_SPARSE);
}

/* count + CANARY lanes of fill, in the innermost open frame. */
static glimdd_dig_t *
a_lanes(uint32_t count, glimdd_dig_t fill)
{
    glimdd_dig_t *v = (glimdd_dig_t *)glimdd_scratch_alloc((size_t)(count + CANARY) * sizeof(glimdd_dig_t));
    for (uint32_t j = 0; j < count + CANARY; j++) v[j] = fill;
    return v;
}

/* Whether the CANARY lanes past count are fill. */
static bool
a_canary(const glimdd_dig_t *v, uint32_t count, glimdd_dig_t fill)
{
    for (uint32_t j = count; j < count + CANARY; j++)
        if (v[j] != fill) return false;
    return true;
}

/* An element at a level with its lanes, phase and mask all fill, and CANARY lanes past them. */
static glimdd_xel_t
a_elem(uint32_t level, glimdd_dig_t fill)
{
    glimdd_xel_t e;
    memset(&e, 0, sizeof(e));
    e.level = level;
    e.p = fill;
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) e.x.w[i] = UINT64_C(0x0101010101010101) * (fill & 0xff);
    e.d = a_lanes(glimdd_level_M(level), fill);
    return e;
}

/* A copy of e with CANARY lanes of fill past it. */
static glimdd_xel_t
a_elem_copy(const glimdd_xel_t *e, glimdd_dig_t fill)
{
    glimdd_xel_t c = a_elem(e->level, fill);
    c.p = e->p;
    c.x = e->x;
    memcpy(c.d, e->d, (size_t)glimdd_level_M(e->level) * sizeof(glimdd_dig_t));
    return c;
}

/* Whether a and b are equal bit for bit: level, phase, mask and lanes. */
static bool
a_elem_eq(const glimdd_xel_t *a, const glimdd_xel_t *b)
{
    if (a->level != b->level || a->p != b->p || memcmp(&a->x, &b->x, sizeof(a->x)) != 0) return false;
    return memcmp(a->d, b->d, (size_t)glimdd_level_M(a->level) * sizeof(glimdd_dig_t)) == 0;
}

/* A mask of qubits inside Q_level: one qubit, about half of them, or all of them; none if Q_level is empty. */
static glimdd_xmask_t
a_mask(uint64_t *rng, uint32_t level)
{
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    const uint32_t n = glimdd_sets_n();
    if (level >= n) return x;
    const uint32_t kind = (uint32_t)rnd_below(rng, 3);
    if (kind == 0) {
        const uint32_t j = level + (uint32_t)rnd_below(rng, n - level);
        glimdd_xmask_flip(&x, j);
    } else {
        for (uint32_t j = level; j < n; j++) {
            const bool on = kind == 2 || rnd_below(rng, 2) != 0;
            if (on) glimdd_xmask_flip(&x, j);
        }
    }
    return x;
}

/* Lanes in [0, N) with no, few, half or all of them random, else 0. */
static void
a_digits(uint64_t *rng, const glimdd_zn_t *Z, glimdd_dig_t *d, uint32_t count)
{
    const uint32_t dens = (uint32_t)rnd_below(rng, 4);
    for (uint32_t j = 0; j < count; j++) {
        d[j] = 0;
        if (dens == 0) continue;
        const uint64_t roll = rnd_below(rng, 8);
        if (dens == 3 || (dens == 2 && roll < 4) || (dens == 1 && roll == 0)) d[j] = (glimdd_dig_t)rnd_below(rng, Z->N);
    }
}

/* Lanes read modulo q: entries as a_digits, or every lane any 16-bit value. */
static void
a_row(uint64_t *rng, const glimdd_zn_t *Z, glimdd_dig_t *v, uint32_t count)
{
    if (rnd_below(rng, 2) == 0) {
        a_digits(rng, Z, v, count);
        return;
    }
    for (uint32_t j = 0; j < count; j++) v[j] = (glimdd_dig_t)rnd_below(rng, UINT64_C(1) << 16);
}

/* A random element at its level: a phase in Z_2N, digits in Z_N, and a mask inside Q_level with X only. */
static void
a_random(uint64_t *rng, const glimdd_zn_t *Z, glimdd_xel_t *e, bool with_x)
{
    e->p = (uint32_t)rnd_below(rng, 2 * (uint64_t)Z->N);
    a_digits(rng, Z, e->d, glimdd_level_M(e->level));
    memset(&e->x, 0, sizeof(e->x));
    if (with_x) e->x = a_mask(rng, e->level);
}

/* A level of case i: the first case at level 0, the second at the last, the others random. */
static uint32_t
a_level(uint64_t *rng, uint32_t i, uint32_t last)
{
    if (i == 0) return 0;
    if (i == 1) return last;
    return (uint32_t)rnd_below(rng, (uint64_t)last + 1);
}

/* The accessors on every column of every level: k0 against sparse, and k = 0's own shape. */
static int
a_accessors(uint64_t *rng)
{
    const uint32_t n = glimdd_sets_n();
    for (uint32_t l = 0; l <= n; l++) {
        uint32_t M[2] = { 0, 0 }, T[2] = { 0, 0 };
        for (int k0 = 0; k0 < 2; k0++) {
            a_algebra(k0);
            M[k0] = glimdd_level_M(l);
            T[k0] = glimdd_level_T(l);
        }
        test_assert(M[0] == n - l && M[1] == M[0] && T[0] == M[0] && T[1] == M[0]);
        test_assert(glimdd_level_off(l, 1) == 0 && glimdd_level_off(l, 0) == M[0]);
        for (uint32_t c = 0; c < M[0]; c++) {
            glimdd_set_t s[2];
            memset(s, 0xee, sizeof(s));
            uint32_t back[2] = { 0, 0 };
            for (int k0 = 0; k0 < 2; k0++) {
                a_algebra(k0);
                glimdd_col_set(l, c, &s[k0]);
                back[k0] = glimdd_set_col(l, &s[k0]);
            }
            test_assert(memcmp(&s[0], &s[1], sizeof(s[0])) == 0);
            test_assert(s[0].r == 1 && (uint32_t)s[0].a[0] == l + c && back[0] == c && back[1] == c);
        }
        /* chi on every column against masks of every kind, inside Q_l and not. */
        for (uint32_t t = 0; t < 4; t++) {
            glimdd_xmask_t r = a_mask(rng, 0);
            if (t == 3) memset(&r, 0xff, sizeof(r));
            for (uint32_t c = 0; c < M[0]; c++) {
                uint32_t bit[2] = { 0, 0 };
                int chi[2] = { 0, 0 };
                for (int k0 = 0; k0 < 2; k0++) {
                    a_algebra(k0);
                    bit[k0] = xel_chibit(l, c, &r);
                    chi[k0] = xel_chi(l, c, &r);
                }
                test_assert(bit[0] == bit[1] && chi[0] == chi[1]);
                test_assert(bit[0] == (glimdd_xmask_has(&r, l + c) ? 1u : 0u));
            }
        }
    }
    a_algebra(0);
    return 0;
}

/* mul, inv and prod on random elements of one level, apart from and on their inputs. */
static int
a_products(uint64_t *rng, const glimdd_zn_t *Z, uint32_t level, bool with_x)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t in[3];
    memset(in, 0, sizeof(in));
    for (uint32_t i = 0; i < 3; i++) {
        in[i] = a_elem(level, 0);
        a_random(rng, Z, &in[i], with_x);
    }
    const glimdd_xel_t a = in[0], b = in[1];
    glimdd_xel_t keep_a = a_elem_copy(&a, 0), keep_b = a_elem_copy(&b, 0);
    glimdd_xel_t out[2][7];
    memset(out, 0, sizeof(out));
    for (int k0 = 0; k0 < 2; k0++) {
        const glimdd_dig_t fill = a_fill[k0];
        a_algebra(k0);
        out[k0][0] = a_elem(level, fill);
        xel_mul(Z, &out[k0][0], &a, &b);
        out[k0][1] = a_elem_copy(&a, fill);
        xel_mul(Z, &out[k0][1], &out[k0][1], &b);
        out[k0][2] = a_elem_copy(&b, fill);
        xel_mul(Z, &out[k0][2], &a, &out[k0][2]);
        out[k0][3] = a_elem_copy(&a, fill);
        xel_mul(Z, &out[k0][3], &out[k0][3], &out[k0][3]);
        out[k0][4] = a_elem(level, fill);
        xel_inv(Z, &out[k0][4], &a);
        out[k0][5] = a_elem_copy(&a, fill);
        xel_inv(Z, &out[k0][5], &out[k0][5]);
        out[k0][6] = a_elem(level, fill);
        xel_prod(Z, &out[k0][6], in, 3);
    }
    a_algebra(0);
    for (uint32_t c = 0; c < 7; c++) {
        if (!a_elem_eq(&out[0][c], &out[1][c])) {
            fprintf(stderr, "products: case %u differs at level %u, N = %u\n", c, level, Z->N);
            return 1;
        }
        const uint32_t M = glimdd_level_M(level);
        test_assert(a_canary(out[0][c].d, M, a_fill[0]) && a_canary(out[1][c].d, M, a_fill[1]));
    }
    test_assert(a_elem_eq(&a, &keep_a) && a_elem_eq(&b, &keep_b));
    FRAME_CLOSE(f);
    return 0;
}

/* psi_phi and phi_row on random lanes, apart from and on their input. */
static int
a_psi_phi(uint64_t *rng, const glimdd_zn_t *Z, uint32_t level)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    const uint32_t M = glimdd_level_M(level);
    glimdd_dig_t *d = a_lanes(M + 1, 0);
    a_row(rng, Z, d, M + 1);
    const glimdd_xmask_t r = a_mask(rng, level);
    glimdd_dig_t *keep = a_lanes(M + 1, 0);
    memcpy(keep, d, (size_t)(M + 1) * sizeof(glimdd_dig_t));
    glimdd_dig_t *out[2][4] = { { NULL } };
    uint32_t phi[2][2] = { { 0, 0 }, { 0, 0 } };
    for (int k0 = 0; k0 < 2; k0++) {
        const glimdd_dig_t fill = a_fill[k0];
        a_algebra(k0);
        out[k0][0] = a_lanes(M + 1, fill);
        phi[k0][0] = xel_psi_phi(Z, level, d, &r, out[k0][0]);
        out[k0][1] = a_lanes(M + 1, fill);
        memcpy(out[k0][1], d, (size_t)M * sizeof(glimdd_dig_t));
        phi[k0][1] = xel_psi_phi(Z, level, out[k0][1], &r, out[k0][1]);
        out[k0][2] = a_lanes(M + 1, fill);
        xel_phi_row(Z, level, d, &r, out[k0][2]);
        out[k0][3] = a_lanes(M + 1, fill);
        memcpy(out[k0][3], d, (size_t)(M + 1) * sizeof(glimdd_dig_t));
        xel_phi_row(Z, level, out[k0][3], &r, out[k0][3]);
    }
    a_algebra(0);
    test_assert(phi[0][0] == phi[1][0] && phi[0][1] == phi[1][1] && phi[0][0] == phi[0][1]);
    for (uint32_t c = 0; c < 4; c++) {
        /* psi_phi writes M lanes and leaves lane M, phi_row writes M + 1. */
        const uint32_t w = c < 2 ? M : M + 1;
        if (memcmp(out[0][c], out[1][c], (size_t)w * sizeof(glimdd_dig_t)) != 0) {
            fprintf(stderr, "psi_phi: case %u differs at level %u, N = %u\n", c, level, Z->N);
            return 1;
        }
        for (int k0 = 0; k0 < 2; k0++) test_assert(a_canary(out[k0][c], w, a_fill[k0]));
    }
    test_assert(memcmp(d, keep, (size_t)(M + 1) * sizeof(glimdd_dig_t)) == 0);
    FRAME_CLOSE(f);
    return 0;
}

/* The node maps of one level l < n: split, tensor, ctl and node_row. */
static int
a_node_maps(uint64_t *rng, const glimdd_zn_t *Z, uint32_t l, bool with_x)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    const uint32_t Mc = glimdd_level_M(l + 1);
    glimdd_xel_t g = a_elem(l, 0), e = a_elem(l + 1, 0), h = a_elem(l + 1, 0);
    a_random(rng, Z, &g, with_x);
    a_random(rng, Z, &e, with_x);
    /* ctl's input is in D_{-1}: diagonal, p even and, as every digit is a top digit, no digit. */
    const uint32_t half = (uint32_t)rnd_below(rng, Z->N);
    h.p = 2 * half;
    memset(&h.x, 0, sizeof(h.x));
    memset(h.d, 0, (size_t)Mc * sizeof(glimdd_dig_t));
    /* node_row's rows: u read modulo q, and g with every digit lane 0 modulo q. */
    glimdd_dig_t *u = a_lanes(Mc + 1, 0), *gr = a_lanes(Mc + 1, 0);
    a_row(rng, Z, u, Mc + 1);
    for (uint32_t j = 0; j < Mc; j++) {
        const uint64_t times = rnd_below(rng, ((UINT64_C(1) << 16) - 1) / Z->N + 1);
        gr[j] = (glimdd_dig_t)(times * Z->N);
    }
    gr[Mc] = (glimdd_dig_t)rnd_below(rng, UINT64_C(1) << 16);
    glimdd_xel_t keep_g = a_elem_copy(&g, 0), keep_e = a_elem_copy(&e, 0);

    glimdd_xel_t A[2], gt[2], te[2], ct[2];
    memset(A, 0, sizeof(A));
    memset(gt, 0, sizeof(gt));
    memset(te, 0, sizeof(te));
    memset(ct, 0, sizeof(ct));
    glimdd_dig_t *row[2] = { NULL, NULL };
    uint32_t xtop[2] = { 7, 7 };
    for (int k0 = 0; k0 < 2; k0++) {
        const glimdd_dig_t fill = a_fill[k0];
        a_algebra(k0);
        A[k0] = a_elem(l + 1, fill);
        gt[k0] = a_elem(l + 1, fill);
        xel_split(&g, &xtop[k0], &A[k0], &gt[k0]);
        te[k0] = a_elem(l, fill);
        xel_tensor(&te[k0], &e);
        ct[k0] = a_elem(l, fill);
        xel_ctl(&ct[k0], &h);
        row[k0] = a_lanes(Mc + 2, fill);
        xel_node_row(Z, l, u, gr, row[k0]);
    }
    a_algebra(0);
    test_assert(xtop[0] == xtop[1] && xtop[0] <= 1);
    test_assert(a_elem_eq(&A[0], &A[1]) && a_elem_eq(&gt[0], &gt[1]));
    test_assert(a_elem_eq(&te[0], &te[1]) && a_elem_eq(&ct[0], &ct[1]));
    test_assert(memcmp(row[0], row[1], (size_t)(Mc + 2) * sizeof(glimdd_dig_t)) == 0);
    for (int k0 = 0; k0 < 2; k0++) {
        test_assert(a_canary(A[k0].d, Mc, a_fill[k0]) && a_canary(gt[k0].d, Mc, a_fill[k0]));
        test_assert(a_canary(te[k0].d, Mc + 1, a_fill[k0]) && a_canary(ct[k0].d, Mc + 1, a_fill[k0]));
        test_assert(a_canary(row[k0], Mc + 2, a_fill[k0]));
    }
    test_assert(a_elem_eq(&g, &keep_g) && a_elem_eq(&e, &keep_e));
    FRAME_CLOSE(f);
    return 0;
}

/* apply_basis on a random element and a random basis state, bits outside Q_level included. */
static int
a_apply_basis(uint64_t *rng, const glimdd_zn_t *Z, uint32_t level, bool with_x)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t e = a_elem(level, 0);
    a_random(rng, Z, &e, with_x);
    uint64_t bits0[LIMDD_PAULI_WORDS] = { 0 };
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) bits0[i] = rnd(rng);
    uint64_t bits[2][LIMDD_PAULI_WORDS] = { { 0 } };
    uint32_t val[2] = { 0, 0 };
    for (int k0 = 0; k0 < 2; k0++) {
        a_algebra(k0);
        memcpy(bits[k0], bits0, sizeof(bits0));
        val[k0] = xel_apply_basis(Z, &e, bits[k0]);
    }
    a_algebra(0);
    test_assert(val[0] == val[1] && val[0] < Z->N);
    test_assert(memcmp(bits[0], bits[1], sizeof(bits0)) == 0);
    FRAME_CLOSE(f);
    return 0;
}

/* Every routine on elements, cases each, at the n of the tables, in Z_N, with or without X. */
static int
a_routines(uint64_t *rng, uint32_t N, bool with_x, uint32_t cases)
{
    glimdd_zn_t Z;
    zn_init(&Z, N);
    const uint32_t n = glimdd_sets_n();
    for (uint32_t i = 0; i < cases; i++) {
        const uint32_t level = a_level(rng, i, n);
        if (a_products(rng, &Z, level, with_x) || a_psi_phi(rng, &Z, level) || a_apply_basis(rng, &Z, level, with_x))
            return 1;
        if (n >= 1 && a_node_maps(rng, &Z, a_level(rng, i, n - 1), with_x)) return 1;
    }
    return 0;
}

/* The flag: set by glimdd_algebra_force at k = 0 only, and cleared by every init and by quit. */
static int
a_flag(uint32_t n)
{
    glimdd_sets_init(n, 0);
    test_assert(!glimdd_sets_k0());
    glimdd_algebra_force(GLIMDD_ALGEBRA_K0);
    test_assert(glimdd_sets_k0() && glimdd_session.alg == GLIMDD_ALGEBRA_K0);
    glimdd_sets_init(n, 1);
    test_assert(!glimdd_sets_k0());
    glimdd_sets_init(n, 0);
    test_assert(!glimdd_sets_k0());
    /* A re-init at k = 0, the k of the flag, clears it too. */
    glimdd_algebra_force(GLIMDD_ALGEBRA_K0);
    glimdd_sets_init(n, 0);
    test_assert(!glimdd_sets_k0());
    glimdd_algebra_force(GLIMDD_ALGEBRA_K0);
    glimdd_sets_quit();
    test_assert(!glimdd_sets_k0());
    glimdd_sets_init(n, 0);
    glimdd_algebra_force(GLIMDD_ALGEBRA_K0);
    glimdd_algebra_force(GLIMDD_ALGEBRA_SPARSE);
    test_assert(!glimdd_sets_k0() && glimdd_session.alg == GLIMDD_ALGEBRA_SPARSE);
    glimdd_sets_quit();
    return 0;
}

static void
refuse_force_k1(const void *arg)
{
    (void)arg;
    glimdd_sets_init(4, 1);
    glimdd_algebra_force(GLIMDD_ALGEBRA_K0);
}

static void
refuse_force_unbuilt(const void *arg)
{
    (void)arg;
    glimdd_sets_quit();
    glimdd_algebra_force(GLIMDD_ALGEBRA_K0);
}

static void
refuse_force_auto(const void *arg)
{
    (void)arg;
    glimdd_algebra_force(GLIMDD_ALGEBRA_AUTO);
}

/* A request for an algebra that is none of the three. */
static void
refuse_set_unknown(const void *arg)
{
    (void)arg;
    glimdd_set_algebra((glimdd_algebra_t)7);
}

/* A session that asks for k0 where it does not apply; arg is its spec. */
static void
refuse_session(const void *arg)
{
    const lgs_session_t *S = (const lgs_session_t *)arg;
    glimdd_set_algebra(GLIMDD_ALGEBRA_K0);
    (void)lgs_session_run(S);
}

/* Inside a session that asked for k0. */
static int
a_k0_session(const lgs_session_t *S)
{
    (void)S;
    test_assert(glimdd_session.alg == GLIMDD_ALGEBRA_K0 && glimdd_sets_k0());
    return 0;
}

/* The refusals of k0, in children, and a session that runs it. */
static int
a_sessions(uint32_t *refusals)
{
    if (child_refused(refuse_force_k1, NULL, "k0 algebra takes the tables of a k = 0 session", "k0 forced at k = 1") ||
        child_refused(refuse_force_unbuilt, NULL, "k0 algebra takes the tables of a k = 0 session",
                      "k0 forced without the tables") ||
        child_refused(refuse_force_auto, NULL, "takes sparse or k0", "auto forced") ||
        child_refused(refuse_set_unknown, NULL, "glimdd has no algebra 7", "algebra 7 requested"))
        return 1;
    *refusals = 4;
    const struct {
        uint32_t k, q;
        bool x;
        int backend;
    } no[] = { { 1, 8, true, QISQ2_MAP }, { 1, 2, false, QISQ2_MAP }, { 0, 1, false, QISQ2_MAP },
               { 0, 16, true, COMP_HASHMAP }, { 0, 3, false, COMP_HASHMAP } };
    for (size_t i = 0; i < sizeof(no) / sizeof(no[0]); i++) {
        lgs_session_t S = lgs_session_of(6, no[i].k, no[i].q, no[i].backend, NULL);
        S.x = no[i].x;
        S.workers = 1;
        if (child_refused(refuse_session, &S, "k0 algebra takes k = 0 and q = 2, 4 or 8", "k0 where it does not apply"))
            return 1;
        (*refusals)++;
    }
    glimdd_set_algebra(GLIMDD_ALGEBRA_K0);
    lgs_session_t S = lgs_session_of(8, 0, 4, QISQ2_MAP, a_k0_session);
    S.x = true;
    S.workers = 1;
    const int rc = lgs_session_run(&S);
    glimdd_set_algebra(GLIMDD_ALGEBRA_AUTO);
    test_assert(rc == 0);
    test_assert(!glimdd_sets_k0() && glimdd_session.alg == GLIMDD_ALGEBRA_SPARSE);
    return 0;
}

/* Inside a session: the algebra it resolved is the one ctx points to. */
static int
a_resolved_session(const lgs_session_t *S)
{
    const glimdd_algebra_t want = *(const glimdd_algebra_t *)S->ctx;
    test_assert(glimdd_session.alg == want && glimdd_sets_k0() == (want == GLIMDD_ALGEBRA_K0));
    return 0;
}

/* AUTO, the default, resolves K0 at k = 0 and q in {2, 4, 8}, with and without X, and SPARSE elsewhere; SPARSE or K0 asked is kept. */
static int
a_auto(uint32_t *sessions)
{
    const struct {
        uint32_t k, q;
        bool x;
        int backend;
        glimdd_algebra_t asked, want;
    } row[] = {
        { 0, 2, true, QISQ2_MAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_K0 },
        { 0, 4, true, QISQ2_MAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_K0 },
        { 0, 8, true, QISQ2_MAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_K0 },
        { 0, 2, false, QISQ2_MAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_K0 },
        { 0, 4, false, COMP_HASHMAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_K0 },
        { 0, 8, false, QISQ2_MAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_K0 },
        { 1, 8, true, QISQ2_MAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_SPARSE },
        { 1, 2, false, QISQ2_MAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_SPARSE },
        { 2, 4, true, QISQ2_MAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_SPARSE },
        { 0, 1, false, QISQ2_MAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_SPARSE },
        { 0, 1, true, QISQ2_MAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_SPARSE },
        { 0, 3, false, COMP_HASHMAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_SPARSE },
        { 0, 16, true, COMP_HASHMAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_SPARSE },
        { 0, 16, false, COMP_HASHMAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_SPARSE },
        { 0, 32, true, COMP_HASHMAP, GLIMDD_ALGEBRA_AUTO, GLIMDD_ALGEBRA_SPARSE },
        { 0, 2, true, QISQ2_MAP, GLIMDD_ALGEBRA_SPARSE, GLIMDD_ALGEBRA_SPARSE },
        { 0, 8, false, QISQ2_MAP, GLIMDD_ALGEBRA_SPARSE, GLIMDD_ALGEBRA_SPARSE },
        { 0, 4, true, QISQ2_MAP, GLIMDD_ALGEBRA_K0, GLIMDD_ALGEBRA_K0 },
    };
    for (size_t i = 0; i < sizeof(row) / sizeof(row[0]); i++) {
        glimdd_algebra_t want = row[i].want;
        lgs_session_t S = lgs_session_of(6, row[i].k, row[i].q, row[i].backend, a_resolved_session);
        S.x = row[i].x;
        S.workers = 1;
        S.ctx = &want;
        glimdd_set_algebra(row[i].asked);
        const int rc = lgs_session_run(&S);
        glimdd_set_algebra(GLIMDD_ALGEBRA_AUTO);
        test_assert(rc == 0 && !glimdd_sets_k0() && glimdd_session.alg == GLIMDD_ALGEBRA_SPARSE);
        (*sessions)++;
    }
    return 0;
}

static int
part_a(void)
{
    static const uint32_t ns[] = { 1, 2, 3, 4, 5, 6, 7, 8, 9, 31, 32, 33, 63, 64, 65, 127, 128 };
    static const uint32_t qs[] = { 2, 4, 8 };
    /* Rings other than Z_q: the routines take Z as given, so k0's paths must be right in any. */
    static const uint32_t other[] = { 1, 3, 6, 16, 1u << 16 };
    uint64_t rng = test_seed ^ UINT64_C(0x6b30616c67);
    const uint32_t cases = 200 * test_scale;
    uint32_t sizes = 0;
    for (size_t in = 0; in < sizeof(ns) / sizeof(ns[0]); in++) {
        const uint32_t n = ns[in];
        if (n > TEST_MAX_QUBITS) continue;
        sizes++;
        glimdd_sets_init(n, 0);
        if (a_accessors(&rng)) return 1;
        for (size_t iq = 0; iq < sizeof(qs) / sizeof(qs[0]); iq++) {
            for (int x = 0; x < 2; x++)
                if (a_routines(&rng, qs[iq], x != 0, cases)) return 1;
        }
        if (n == 5 || n == TEST_MAX_QUBITS) {
            for (size_t io = 0; io < sizeof(other) / sizeof(other[0]); io++)
                if (a_routines(&rng, other[io], true, cases / 4)) return 1;
        }
        if (a_flag(n)) return 1;
    }
    test_assert(!glimdd_sets_k0() && glimdd_session.alg == GLIMDD_ALGEBRA_SPARSE);
    printf("A: accessors and element routines, k0 = sparse bit for bit on %u sizes up to n = %u, %u cases each\n", sizes,
           (uint32_t)TEST_MAX_QUBITS, cases);
    uint32_t refusals = 0, resolved = 0;
    if (a_sessions(&refusals)) return 1;
    printf("A: the flag's clearing, a k0 session, and %u refusals\n", refusals);
    if (a_auto(&resolved)) return 1;
    printf("A: auto resolves k0 at k = 0 and q in {2, 4, 8} and sparse elsewhere, and sparse or k0 asked is kept: %u sessions\n",
           resolved);
    return 0;
}

/* --- Part B: the lane kernels of qsylvan_glimdd_zn.h against M7's per-lane loops ------------- */

/*
 * The kernels as milestone M7 had them, one zn_red, zn_mul, zn_add or zn_sub per lane, before each one split once on
 * the mask. Part B's oracle, with plain uint64 arithmetic modulo N beside it.
 */
static void
m7_reduce_lanes(const glimdd_zn_t *Z, glimdd_dig_t *r, size_t n)
{
    for (size_t j = 0; j < n; j++) r[j] = (glimdd_dig_t)zn_red(Z, r[j]);
}

static void
m7_axpy(const glimdd_zn_t *Z, glimdd_dig_t *dst, uint32_t t, const glimdd_dig_t *src, size_t n)
{
    for (size_t j = 0; j < n; j++)
        dst[j] = (glimdd_dig_t)zn_sub(Z, dst[j], zn_mul(Z, t, src[j]));
}

static void
m7_scale(const glimdd_zn_t *Z, glimdd_dig_t *r, uint32_t a, size_t n)
{
    for (size_t j = 0; j < n; j++) r[j] = (glimdd_dig_t)zn_mul(Z, a, r[j]);
}

static void
m7_combine2(const glimdd_zn_t *Z, glimdd_dig_t *x, glimdd_dig_t *y, uint32_t s, uint32_t t, uint32_t u, uint32_t v,
            size_t n)
{
    for (size_t j = 0; j < n; j++) {
        const uint32_t a = x[j], b = y[j];
        x[j] = (glimdd_dig_t)zn_add(Z, zn_mul(Z, s, a), zn_mul(Z, t, b));
        y[j] = (glimdd_dig_t)zn_add(Z, zn_mul(Z, u, a), zn_mul(Z, v, b));
    }
}

/* The lanes before and after a kernel's run, which it must leave as they were. */
static const glimdd_dig_t b_fill = 0x5a5a;

static void *
b_alloc(size_t bytes)
{
    void *p = malloc(bytes > 0 ? bytes : 1);
    if (p == NULL) {
        fprintf(stderr, "part B: out of memory\n");
        exit(1);
    }
    return p;
}

/*
 * One block of off + n + CANARY lanes, exactly that size on the heap so that a sanitizer sees a lane past it: b_fill
 * before and after the n lanes at off. Those are any 16-bit values (raw), or entries: edge at kind 1, else random.
 */
static glimdd_dig_t *
b_block(uint64_t *rng, uint32_t N, size_t n, size_t off, int kind, bool raw, glimdd_dig_t edge)
{
    glimdd_dig_t *b = (glimdd_dig_t *)b_alloc((off + n + CANARY) * sizeof(glimdd_dig_t));
    for (size_t j = 0; j < off + n + CANARY; j++) b[j] = b_fill;
    for (size_t j = off; j < off + n; j++) {
        if (raw)
            b[j] = kind == 1 ? (glimdd_dig_t)0xffff : (glimdd_dig_t)rnd_below(rng, UINT64_C(1) << 16);
        else
            b[j] = kind == 1 ? edge : (glimdd_dig_t)rnd_below(rng, N);
    }
    return b;
}

static glimdd_dig_t *
b_copy(const glimdd_dig_t *b, size_t count)
{
    glimdd_dig_t *c = (glimdd_dig_t *)b_alloc(count * sizeof(glimdd_dig_t));
    memcpy(c, b, count * sizeof(glimdd_dig_t));
    return c;
}

/* A multiplier in [0, N): random (kind 0), N - 1 (kind 1), one of 0, 1, N - 1 (kind 2), or N - 2 (kind 3). */
static uint32_t
b_mult(uint64_t *rng, uint32_t N, int kind)
{
    if (kind == 1) return N - 1;
    if (kind == 3) return N >= 2 ? N - 2 : 0;
    if (kind == 2) {
        const uint32_t pick = (uint32_t)rnd_below(rng, 3);
        return pick == 0 ? 0 : pick == 1 ? 1 % N : N - 1;
    }
    return (uint32_t)rnd_below(rng, N);
}

/*
 * Whether the kernel's block k equals M7's block m on all its lanes, the n lanes at off equal want (the uint64
 * oracle), and the lanes outside them are still b_fill.
 */
static bool
b_same(const glimdd_dig_t *k, const glimdd_dig_t *m, const uint64_t *want, size_t off, size_t n)
{
    if (memcmp(k, m, (off + n + CANARY) * sizeof(glimdd_dig_t)) != 0) return false;
    for (size_t j = 0; j < off + n + CANARY; j++) {
        if (j >= off && j < off + n) {
            if (k[j] != want[j - off]) return false;
        } else if (k[j] != b_fill) {
            return false;
        }
    }
    return true;
}

/*
 * The four kernels on n lanes at off, the second row of zn_axpy and zn_combine2 at another offset, on lanes and
 * multipliers of a kind: random, N - 1 and N - 2 (at 2^16 the products 65535 * 65535), or 0, 1 and N - 1.
 */
static int
b_case(uint64_t *rng, const glimdd_zn_t *Z, size_t n, size_t off, int kind)
{
    const uint32_t N = Z->N;
    const size_t off2 = (off + 3) % 8, cnt = off + n + CANARY, cnt2 = off2 + n + CANARY;
    const glimdd_dig_t e1 = (glimdd_dig_t)(N - 1), e2 = (glimdd_dig_t)(N >= 2 ? N - 2 : 0);
    uint64_t *want = (uint64_t *)b_alloc(n * sizeof(uint64_t));
    uint64_t *want2 = (uint64_t *)b_alloc(n * sizeof(uint64_t));
    const char *bad = NULL;

    /* zn_reduce_lanes, on any 16-bit lanes. */
    glimdd_dig_t *r0 = b_block(rng, N, n, off, kind, true, 0);
    glimdd_dig_t *rk = b_copy(r0, cnt);
    glimdd_dig_t *rm = b_copy(r0, cnt);
    zn_reduce_lanes(Z, rk + off, n);
    m7_reduce_lanes(Z, rm + off, n);
    for (size_t j = 0; j < n; j++) want[j] = (uint64_t)r0[off + j] % N;
    if (!b_same(rk, rm, want, off, n)) bad = "zn_reduce_lanes";
    free(r0);
    free(rk);
    free(rm);

    /* zn_scale */
    const uint32_t a = b_mult(rng, N, kind);
    glimdd_dig_t *s0 = b_block(rng, N, n, off, kind, false, e1);
    glimdd_dig_t *sk = b_copy(s0, cnt);
    glimdd_dig_t *sm = b_copy(s0, cnt);
    zn_scale(Z, sk + off, a, n);
    m7_scale(Z, sm + off, a, n);
    for (size_t j = 0; j < n; j++) want[j] = (uint64_t)a * s0[off + j] % N;
    if (bad == NULL && !b_same(sk, sm, want, off, n)) bad = "zn_scale";
    free(s0);
    free(sk);
    free(sm);

    /* zn_axpy: dst -= t src, src at the other offset. */
    const uint32_t t = b_mult(rng, N, kind);
    glimdd_dig_t *d0 = b_block(rng, N, n, off, kind, false, e1);
    glimdd_dig_t *x0 = b_block(rng, N, n, off2, kind, false, e2);
    glimdd_dig_t *dk = b_copy(d0, cnt);
    glimdd_dig_t *dm = b_copy(d0, cnt);
    glimdd_dig_t *xk = b_copy(x0, cnt2);
    zn_axpy(Z, dk + off, t, xk + off2, n);
    m7_axpy(Z, dm + off, t, x0 + off2, n);
    for (size_t j = 0; j < n; j++) want[j] = ((uint64_t)d0[off + j] + N - (uint64_t)t * x0[off2 + j] % N) % N;
    if (bad == NULL && !b_same(dk, dm, want, off, n)) bad = "zn_axpy";
    if (bad == NULL && memcmp(xk, x0, cnt2 * sizeof(glimdd_dig_t)) != 0) bad = "zn_axpy's source";
    free(d0);
    free(x0);
    free(dk);
    free(dm);
    free(xk);

    /* zn_combine2: (x, y) <- (s x + t y, u x + v y), y at the other offset. */
    const uint32_t ms = b_mult(rng, N, kind);
    const uint32_t mt = b_mult(rng, N, kind == 1 ? 3 : kind);
    const uint32_t mu = b_mult(rng, N, kind);
    const uint32_t mv = b_mult(rng, N, kind == 1 ? 3 : kind);
    glimdd_dig_t *p0 = b_block(rng, N, n, off, kind, false, e1);
    glimdd_dig_t *q0 = b_block(rng, N, n, off2, kind, false, e2);
    glimdd_dig_t *pk = b_copy(p0, cnt);
    glimdd_dig_t *pm = b_copy(p0, cnt);
    glimdd_dig_t *qk = b_copy(q0, cnt2);
    glimdd_dig_t *qm = b_copy(q0, cnt2);
    zn_combine2(Z, pk + off, qk + off2, ms, mt, mu, mv, n);
    m7_combine2(Z, pm + off, qm + off2, ms, mt, mu, mv, n);
    for (size_t j = 0; j < n; j++) {
        const uint64_t xa = p0[off + j], yb = q0[off2 + j];
        want[j] = (ms * xa + mt * yb) % N;
        want2[j] = (mu * xa + mv * yb) % N;
    }
    if (bad == NULL && !b_same(pk, pm, want, off, n)) bad = "zn_combine2's x";
    if (bad == NULL && !b_same(qk, qm, want2, off2, n)) bad = "zn_combine2's y";
    free(p0);
    free(q0);
    free(pk);
    free(pm);
    free(qk);
    free(qm);
    free(want);
    free(want2);

    if (bad != NULL) {
        fprintf(stderr, "part B: %s differs at N = %u, n = %zu, offset %zu, kind %d\n", bad, N, n, off, kind);
        return 1;
    }
    return 0;
}

static int
part_b(void)
{
    static const uint32_t Ns[] = { 1,  2,  3,  4,  5,  6,  7,        8,     9,     10,    11,    12,
                                   13, 14, 15, 16, 17, 32, 64, 1u << 15, 49152, 65521, 65535, 1u << 16 };
    const size_t nN = sizeof(Ns) / sizeof(Ns[0]);
    uint64_t rng = test_seed ^ UINT64_C(0x6b306c616e6573);
    uint64_t cases = 0;
    for (size_t i = 0; i < nN; i++) {
        glimdd_zn_t Z;
        zn_init(&Z, Ns[i]);
        for (size_t n = 0; n <= 130; n++) {
            for (size_t off = 0; off < 8; off++) {
                for (int kind = 0; kind < 4; kind++) {
                    const uint32_t reps = kind == 0 ? test_scale : 1;
                    for (uint32_t r = 0; r < reps; r++) {
                        if (b_case(&rng, &Z, n, off, kind)) return 1;
                        cases++;
                    }
                }
            }
        }
    }
    printf("B: zn_reduce_lanes, zn_scale, zn_axpy, zn_combine2 = M7's per-lane loops = uint64 arithmetic modulo N, on "
           "%zu moduli, lengths 0-130, 8 offsets: %" PRIu64 " cases\n",
           nN, cases);
    return 0;
}

/* --- Part C: circuits in sessions, k0 against sparse ----------------------------------------- */

#define C_MAX_GATES  300    /* the most gates of a circuit: (c)'s */
#define C_MIN_N      3      /* (a)'s circuits: n = C_MIN_N + i mod (C_MAX_N - C_MIN_N + 1) */
#define C_MAX_N      16
#define C_CIRCUITS   60     /* (a) and (b), times GLIMDD_TEST_SCALE */
#define C_GATES_PER  5      /* (a)'s gates per qubit */
#define C_WINDOW     18     /* (c): the qubits its gates act on */
#define C_WGATES     300    /* (c): its gates */
#define C_GC_CIRC    10     /* (d): (a)'s first circuits on at most C_GC_MAX_N qubits */
#define C_GC_MAX_N   10
#define C_GC_EVERY   8      /* (d): a collection after every 8th gate */
#define C_END_PTS    1024   /* the amplitudes at a circuit's end: every basis state of its window, or this many */
#define C_OUT_PTS    8      /* and this many with one qubit outside the window set, where there is one */
#define C_GATE_PTS   64     /* (d): the amplitudes after every gate */
#define C_LOGT       15     /* every LIMDD table of a session of (a), (b) and (d) has 2^C_LOGT buckets */
#define C_WLOGT      17     /* and of (c) */
#define C_TABS       5      /* the fills recorded: nodes, bodies, LIMs, stores, weights */

/* A gate: one of the circuit model's ten, as test_limdd_gen_circ's calls take it. */
typedef struct {
    uint32_t kind;  /* 0 a one-qubit gate (t, h, s, sdg, x, y, z), 1 a controlled one (cx, cz), 2 swap */
    uint32_t id;    /* the library's gate id: the gate's, or for cx and cz the one on the target */
    uint32_t a, b;  /* the qubit; the control and the target; or the two qubits swapped */
} c_gate_t;

/* A basis state whose amplitude is read: bits over the window, and one qubit outside it set, or none (UINT32_MAX). */
typedef struct {
    uint64_t in;
    uint32_t out;
} c_point_t;

/* A circuit on the window [base, base + width) of a session of n qubits, and the basis states read off its states. */
typedef struct {
    uint32_t n, base, width, len;
    c_gate_t g[C_MAX_GATES];
    c_point_t pts[C_END_PTS + C_OUT_PTS];
    c_point_t gpts[C_GATE_PTS];
    uint32_t npts, ngpts;
} c_circ_t;

/*
 * Circuit of len gates on the window, by test_limdd_gen_circ's model (lgo5_art_circuit, the exact-DD artifact's): three
 * classes of equal weight, the T gate, one of h, s, sdg, x, y and z, and one of cx, cz and swap; a uniform qubit, and for
 * a two-qubit gate a uniform ordered pair of distinct qubits, so that a control lies below its target about half the
 * time. Here n and the window are the caller's.
 */
static int
c_circuit(c_circ_t *C, uint64_t seed, uint32_t n, uint32_t base, uint32_t width, uint32_t len)
{
    static const uint32_t one[6] = { GATEID_H, GATEID_S, GATEID_Sdag, GATEID_X, GATEID_Y, GATEID_Z };
    static const uint32_t ctl[2] = { GATEID_X, GATEID_Z };
    test_assert(len <= C_MAX_GATES && width >= 2 && width <= 64 && base + width <= n);
    memset(C, 0, sizeof(*C));
    C->n = n;
    C->base = base;
    C->width = width;
    C->len = len;
    uint64_t rng = seed;
    for (uint32_t i = 0; i < len; i++) {
        c_gate_t *g = &C->g[i];
        const uint32_t cls = (uint32_t)rnd_below(&rng, 3);
        const uint32_t which = (uint32_t)rnd_below(&rng, cls == 1 ? 6 : 3);
        g->a = base + (uint32_t)rnd_below(&rng, width);
        if (cls == 0) {
            g->id = GATEID_T;
        } else if (cls == 1) {
            g->id = one[which];
        } else {
            const uint32_t other = base + (uint32_t)rnd_below(&rng, width - 1);
            g->b = other >= g->a ? other + 1 : other;
            g->kind = which == 2 ? 2 : 1;
            g->id = which == 2 ? 0 : ctl[which];
        }
    }
    /* At the end every basis state of a window of at most 10 qubits, else C_END_PTS random ones; after a gate 64. */
    const uint64_t mask = width == 64 ? ~UINT64_C(0) : (UINT64_C(1) << width) - 1;
    if (width <= 10) {
        for (uint64_t y = 0; y <= mask; y++) C->pts[C->npts++] = (c_point_t){ y, UINT32_MAX };
    } else {
        while (C->npts < C_END_PTS) {
            const uint64_t y = rnd(&rng) & mask;
            C->pts[C->npts++] = (c_point_t){ y, UINT32_MAX };
        }
    }
    for (uint32_t i = 0; n > width && i < C_OUT_PTS; i++) {
        const uint32_t r = (uint32_t)rnd_below(&rng, n - width);
        const uint64_t y = rnd(&rng) & mask;
        C->pts[C->npts++] = (c_point_t){ y, r < base ? r : r + width };
    }
    if (width <= 6) {
        for (uint64_t y = 0; y <= mask; y++) C->gpts[C->ngpts++] = (c_point_t){ y, UINT32_MAX };
    } else {
        while (C->ngpts < C_GATE_PTS) {
            const uint64_t y = rnd(&rng) & mask;
            C->gpts[C->ngpts++] = (c_point_t){ y, UINT32_MAX };
        }
    }
    return 0;
}

/* What a session records of a circuit: after every gate (row 0 the input), and its amplitudes at the end. */
typedef struct {
    LIMDD *root;        /* the root edge word */
    size_t *st, *qu;    /* stored and quasi-reduced nodes per level, n a row (limdd_quasi_counts) */
    size_t *tab;        /* the fills, C_TABS a row */
    double *gamp;       /* (d): the amplitudes at gpts, re and im, ngpts a row */
    double *amp;        /* at pts, re and im, at the end */
} c_rec_t;

static void *
c_alloc(size_t count, size_t size)
{
    void *p = calloc(count > 0 ? count : 1, size);
    if (p == NULL) {
        fprintf(stderr, "part C: out of memory\n");
        exit(1);
    }
    return p;
}

static void
c_rec_init(c_rec_t *R, const c_circ_t *C)
{
    const size_t rows = (size_t)C->len + 1;
    R->root = (LIMDD *)c_alloc(rows, sizeof(LIMDD));
    R->st = (size_t *)c_alloc(rows * C->n, sizeof(size_t));
    R->qu = (size_t *)c_alloc(rows * C->n, sizeof(size_t));
    R->tab = (size_t *)c_alloc(rows * C_TABS, sizeof(size_t));
    R->gamp = (double *)c_alloc(rows * C->ngpts * 2, sizeof(double));
    R->amp = (double *)c_alloc((size_t)C->npts * 2, sizeof(double));
}

static void
c_rec_free(c_rec_t *R)
{
    free(R->root);
    free(R->st);
    free(R->qu);
    free(R->tab);
    free(R->gamp);
    free(R->amp);
    memset(R, 0, sizeof(*R));
}

/* What a session runs: count circuits on its n qubits, in one algebra, each recorded in rec. */
typedef struct {
    const c_circ_t *const *circ;
    size_t count;
    c_rec_t *rec;
    glimdd_algebra_t alg;       /* what the session must have resolved */
    uint32_t gc_every;          /* (d): a collection after every gc_every-th gate; 0 none */
    bool gate_amps;             /* (d): the amplitudes at gpts after every gate */
    uint64_t forced, collections, refused, below, swaps, nonzero;
    size_t fill[C_TABS];        /* the largest fills met */
} c_job_t;

/* One gate on e, as test_limdd_gen_circ applies it to G(k,q[,X]). */
static LIMDD
c_apply(LIMDD e, const c_gate_t *g, uint32_t n, bool *ok)
{
    *ok = true;
    if (g->kind == 2) return glimdd_swap(e, g->a, g->b, n);
    if (g->kind == 1) return glimdd_cgate_either(e, g->id, g->a, g->b, n, ok);
    return glimdd_gate(e, g->id, g->a, n);
}

/* The amplitude of e at a basis state of the circuit, re and im into out. On a worker. */
static void
c_eval(LIMDD e, const c_circ_t *C, const c_point_t *p, double *out)
{
    bool bits[64 * LIMDD_PAULI_WORDS] = { false };
    for (uint32_t j = 0; j < C->width; j++) bits[C->base + j] = ((p->in >> j) & 1u) != 0;
    if (p->out != UINT32_MAX) bits[p->out] = true;
    const complex_t c = weight_as_complex(limdd_eval(e, bits, C->n));
    out[0] = c.r;
    out[1] = c.i;
}

/* The fills of the session's tables into row, and the largest into fill. Between operations, on a worker. */
static void
c_fills(size_t *row, size_t *fill)
{
    glimdd_table_counts(&row[1], &row[2], &row[3]);
    row[0] = limdd_node_table_count();
    row[4] = (size_t)sylvan_edge_weights_count_entries();
    for (uint32_t t = 0; t < C_TABS; t++)
        if (row[t] > fill[t]) fill[t] = row[t];
}

static int
c_session(const lgs_session_t *S)
{
    c_job_t *J = (c_job_t *)S->ctx;
    test_assert(glimdd_session.alg == J->alg && glimdd_sets_k0() == (J->alg == GLIMDD_ALGEBRA_K0));
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    bool zeros[64 * LIMDD_PAULI_WORDS] = { false };
    glimdd_gstats_t g0, g1;
    memset(&g0, 0, sizeof(g0));
    memset(&g1, 0, sizeof(g1));
    glimdd_gstats_read(&g0);
    const uint64_t gen0 = limdd_lim_generation();
    for (size_t i = 0; i < J->count; i++) {
        const c_circ_t *C = J->circ[i];
        c_rec_t *R = &J->rec[i];
        test_assert(C->n == S->n);
        e = glimdd_basis_state(zeros);
        for (uint32_t row = 0; row <= C->len; row++) {
            if (row > 0) {
                bool ok = false;
                e = c_apply(e, &C->g[row - 1], C->n, &ok);
                if (!ok) J->refused++;
                if (J->gc_every != 0 && row % J->gc_every == 0) {
                    handoff_all();
                    RUN(limdd_gc);
                    handoff_all();
                    J->forced++;
                }
            }
            R->root[row] = e;
            (void)limdd_quasi_counts(e, R->st + (size_t)row * C->n, R->qu + (size_t)row * C->n, C->n);
            c_fills(R->tab + (size_t)row * C_TABS, J->fill);
            for (uint32_t p = 0; J->gate_amps && p < C->ngpts; p++)
                c_eval(e, C, &C->gpts[p], R->gamp + ((size_t)row * C->ngpts + p) * 2);
        }
        for (uint32_t p = 0; p < C->npts; p++) {
            c_eval(e, C, &C->pts[p], R->amp + (size_t)p * 2);
            if (R->amp[2 * p] != 0 || R->amp[2 * p + 1] != 0) J->nonzero++;
        }
        e = limdd_zero_edge();
    }
    J->collections = limdd_lim_generation() - gen0;
    glimdd_gstats_read(&g1);
    J->below = g1.below - g0.below;
    J->swaps = g1.swap - g0.swap;
    limdd_refs_popptr(1);
    return 0;
}

/* The groups of (a), (b) and (d), at k = 0, where k0 applies; (c) takes those with X at q = 2 and 8. */
static const struct {
    uint32_t q;
    bool x;
} c_groups[] = { { 2, true }, { 4, true }, { 8, true }, { 2, false }, { 4, false }, { 8, false } };

#define C_GROUPS (sizeof(c_groups) / sizeof(c_groups[0]))

/*
 * A session of G(0,q[,X]) on n qubits and W workers in algebra alg (requested, and so resolved, as K0 or SPARSE) that runs
 * J's circuits; qisq2 weights, every LIMDD table 2^logt buckets and the weight table 2^16, so large that no collection
 * runs but J's own. From main.
 */
static int
c_run(c_job_t *J, uint32_t n, uint32_t q, bool x, unsigned workers, glimdd_algebra_t alg, uint32_t logt)
{
    lgs_session_t S = lgs_session_of(n, 0, q, QISQ2_MAP, c_session);
    S.x = x;
    S.workers = workers;
    S.ctx = J;
    S.node_t = S.body_t = S.lim_t = S.stab_t = (size_t)1 << logt;
    S.wgt = S.wgt_max = (size_t)1 << 16;
    J->alg = alg;
    J->forced = J->collections = J->refused = J->below = J->swaps = J->nonzero = 0;
    memset(J->fill, 0, sizeof(J->fill));
    glimdd_set_algebra(alg);
    const int rc = lgs_session_run(&S);
    glimdd_set_algebra(GLIMDD_ALGEBRA_AUTO);
    test_assert(!glimdd_sets_k0() && glimdd_session.alg == GLIMDD_ALGEBRA_SPARSE);
    if (rc != 0) return rc;
    /* No collection but J's own, no gate refused, and no table past half full (a quarter of the weights'). */
    if (J->collections != J->forced || J->refused != 0) {
        fprintf(stderr, "part C: n = %u, (0,%u%s) %s: %" PRIu64 " collections for %" PRIu64 " forced, %" PRIu64 " gates refused\n", n, q,
                x ? ",X" : "", glimdd_algebra_name(alg), J->collections, J->forced, J->refused);
        return 1;
    }
    for (uint32_t t = 0; t < 4; t++) test_assert(2 * J->fill[t] <= S.node_t);
    test_assert(4 * J->fill[4] <= S.wgt);
    return 0;
}

/* What two records are compared by. */
enum {
    C_ROOT = 1,     /* the root edge words: one process, one worker, no collection or the same ones */
    C_TABLES = 2,   /* the fills */
    C_GAMPS = 4,    /* the amplitudes after every gate */
};

/*
 * Record b against a, on circuit C: the counts after every gate, the amplitudes at the end bit for bit, and what what
 * names. 0 if equal, else 1 with the first difference on stderr after label.
 */
static int
c_compare(const c_circ_t *C, const c_rec_t *a, const c_rec_t *b, unsigned what, const char *label)
{
    const uint32_t n = C->n;
    for (uint32_t row = 0; row <= C->len; row++) {
        const char *at = row == 0 ? "the input" : "after gate";
        const uint32_t g = row == 0 ? 0 : row - 1;
        if ((what & C_ROOT) && a->root[row] != b->root[row]) {
            fprintf(stderr, "%s: %s %u: root edge word %016" PRIx64 " against %016" PRIx64 "\n", label, at, g, (uint64_t)b->root[row],
                    (uint64_t)a->root[row]);
            return 1;
        }
        for (uint32_t l = 0; l < n; l++) {
            const size_t i = (size_t)row * n + l;
            if (a->st[i] != b->st[i] || a->qu[i] != b->qu[i]) {
                fprintf(stderr, "%s: %s %u, level %u: stored %zu, quasi %zu against %zu, %zu\n", label, at, g, l, b->st[i], b->qu[i], a->st[i],
                        a->qu[i]);
                return 1;
            }
        }
        if ((what & C_TABLES) && memcmp(a->tab + (size_t)row * C_TABS, b->tab + (size_t)row * C_TABS, C_TABS * sizeof(size_t)) != 0) {
            const size_t *x = a->tab + (size_t)row * C_TABS, *y = b->tab + (size_t)row * C_TABS;
            fprintf(stderr, "%s: %s %u: fills (nodes, bodies, LIMs, stores, weights) %zu %zu %zu %zu %zu against %zu %zu %zu %zu %zu\n", label,
                    at, g, y[0], y[1], y[2], y[3], y[4], x[0], x[1], x[2], x[3], x[4]);
            return 1;
        }
        if ((what & C_GAMPS) &&
            memcmp(a->gamp + (size_t)row * C->ngpts * 2, b->gamp + (size_t)row * C->ngpts * 2, (size_t)C->ngpts * 2 * sizeof(double)) != 0) {
            fprintf(stderr, "%s: %s %u: an amplitude differs\n", label, at, g);
            return 1;
        }
    }
    for (uint32_t p = 0; p < C->npts; p++) {
        if (memcmp(a->amp + 2 * (size_t)p, b->amp + 2 * (size_t)p, 2 * sizeof(double)) != 0) {
            fprintf(stderr, "%s: at the end, the amplitude at point %u (%016" PRIx64 ", outside %d) %.17g%+.17gi against %.17g%+.17gi\n",
                    label, p, C->pts[p].in, C->pts[p].out == UINT32_MAX ? -1 : (int)C->pts[p].out, b->amp[2 * p], b->amp[2 * p + 1], a->amp[2 * p],
                    a->amp[2 * p + 1]);
            return 1;
        }
    }
    return 0;
}

/* The group's name, as "(0,q[,X])". */
static const char *
c_group_str(uint32_t q, bool x, char *buf, size_t len)
{
    snprintf(buf, len, "(0,%u%s)", q, x ? ",X" : "");
    return buf;
}

/* The circuits of (a) by their n: the indices of those on n qubits, into idx, and how many. */
static size_t
c_of_n(c_circ_t *const *all, size_t total, uint32_t n, const c_circ_t **idx)
{
    size_t m = 0;
    for (size_t i = 0; i < total; i++)
        if (all[i]->n == n) idx[m++] = all[i];
    return m;
}

/* Totals over a part, for its line. */
typedef struct {
    uint64_t circuits, gates, sessions, below, swaps, nonzero, collections;
    size_t fill[C_TABS];
} c_tally_t;

static void
c_tally(c_tally_t *T, const c_job_t *J, size_t circuits, uint64_t gates)
{
    T->circuits += circuits;
    T->gates += gates;
    T->sessions++;
    T->below += J->below;
    T->swaps += J->swaps;
    T->nonzero += J->nonzero;
    T->collections += J->collections;
    for (uint32_t t = 0; t < C_TABS; t++)
        if (J->fill[t] > T->fill[t]) T->fill[t] = J->fill[t];
}

/*
 * (a) at 1 worker and (b) at W workers: each group's circuits of each n in a session under sparse, then one under k0.
 * (a): k0's records equal sparse's in everything, the root edge words and the fills too. (b): both W-worker sessions'
 * counts and amplitudes equal (a)'s sparse ones. (d): (a)'s first C_GC_CIRC circuits on at most C_GC_MAX_N qubits with a
 * collection after every C_GC_EVERY-th gate, the state on the refs, in both algebras: k0's records equal sparse's in
 * everything, the amplitudes after every gate too, and both runs' counts and end amplitudes equal (a)'s.
 */
static int
c_circuits(c_circ_t *const *all, size_t total, unsigned wb)
{
    const c_circ_t **idx = (const c_circ_t **)c_alloc(total, sizeof(*idx));
    c_rec_t *ref = (c_rec_t *)c_alloc(total, sizeof(c_rec_t));
    c_rec_t *got = (c_rec_t *)c_alloc(total, sizeof(c_rec_t));
    c_rec_t *gc0 = (c_rec_t *)c_alloc(total, sizeof(c_rec_t));
    c_tally_t ta, tb, td;
    memset(&ta, 0, sizeof(ta));
    memset(&tb, 0, sizeof(tb));
    memset(&td, 0, sizeof(td));
    int rc = 0;
    for (size_t gi = 0; gi < C_GROUPS && rc == 0; gi++) {
        const uint32_t q = c_groups[gi].q;
        const bool x = c_groups[gi].x;
        char gs[16] = { 0 };
        c_group_str(q, x, gs, sizeof(gs));
        for (uint32_t n = C_MIN_N; n <= C_MAX_N && rc == 0; n++) {
            const size_t m = c_of_n(all, total, n, idx);
            if (m == 0) continue;
            uint64_t gates = 0;
            for (size_t i = 0; i < m; i++) {
                gates += idx[i]->len;
                c_rec_init(&ref[i], idx[i]);
                c_rec_init(&got[i], idx[i]);
                c_rec_init(&gc0[i], idx[i]);
            }
            c_job_t J;
            memset(&J, 0, sizeof(J));
            J.circ = idx;
            J.count = m;
            char label[256] = { 0 };
            /* (a) */
            J.rec = ref;
            rc = c_run(&J, n, q, x, 1, GLIMDD_ALGEBRA_SPARSE, C_LOGT);
            if (rc == 0) {
                c_tally(&ta, &J, m, gates);
                J.rec = got;
                rc = c_run(&J, n, q, x, 1, GLIMDD_ALGEBRA_K0, C_LOGT);
                c_tally(&ta, &J, 0, 0);
            }
            for (size_t i = 0; i < m && rc == 0; i++) {
                snprintf(label, sizeof(label), "C(a) %s n = %u, circuit %zu of %zu, 1 worker, k0 against sparse", gs, n, i, m);
                rc = c_compare(idx[i], &ref[i], &got[i], C_ROOT | C_TABLES, label);
            }
            /* (b) */
            for (int k0 = 0; k0 < 2 && rc == 0; k0++) {
                J.rec = got;
                rc = c_run(&J, n, q, x, wb, k0 ? GLIMDD_ALGEBRA_K0 : GLIMDD_ALGEBRA_SPARSE, C_LOGT);
                if (rc == 0) c_tally(&tb, &J, k0 ? 0 : m, k0 ? 0 : gates);
                for (size_t i = 0; i < m && rc == 0; i++) {
                    snprintf(label, sizeof(label), "C(b) %s n = %u, circuit %zu of %zu, %u workers, %s against (a)'s sparse", gs, n, i, m, wb,
                             k0 ? "k0" : "sparse");
                    rc = c_compare(idx[i], &ref[i], &got[i], 0, label);
                }
            }
            /*
             * (d): the circuits on n qubits among (a)'s first C_GC_CIRC on at most C_GC_MAX_N qubits. As idx lists the
             * circuits on n in (a)'s order, they are its first md.
             */
            size_t md = 0, seen = 0;
            for (size_t i = 0; i < total && seen < C_GC_CIRC; i++) {
                if (all[i]->n > C_GC_MAX_N) continue;
                seen++;
                if (all[i]->n == n) md++;
            }
            if (md > 0 && rc == 0) {
                J.count = md;
                J.gc_every = C_GC_EVERY;
                J.gate_amps = true;
                J.rec = gc0;
                rc = c_run(&J, n, q, x, 1, GLIMDD_ALGEBRA_SPARSE, C_LOGT);
                if (rc == 0) {
                    uint64_t dg = 0;
                    for (size_t i = 0; i < md; i++) dg += idx[i]->len;
                    c_tally(&td, &J, md, dg);
                    J.rec = got;
                    rc = c_run(&J, n, q, x, 1, GLIMDD_ALGEBRA_K0, C_LOGT);
                    if (rc == 0) c_tally(&td, &J, 0, 0);
                }
                for (size_t i = 0; i < md && rc == 0; i++) {
                    snprintf(label, sizeof(label), "C(d) %s n = %u, circuit %zu, collections, k0 against sparse", gs, n, i);
                    rc = c_compare(idx[i], &gc0[i], &got[i], C_ROOT | C_TABLES | C_GAMPS, label);
                    snprintf(label, sizeof(label), "C(d) %s n = %u, circuit %zu, collections, against (a)'s sparse", gs, n, i);
                    if (rc == 0) rc = c_compare(idx[i], &ref[i], &gc0[i], 0, label);
                }
                J.gc_every = 0;
                J.gate_amps = false;
            }
            for (size_t i = 0; i < m; i++) {
                c_rec_free(&ref[i]);
                c_rec_free(&got[i]);
                c_rec_free(&gc0[i]);
            }
        }
    }
    if (rc == 0) {
        /* Not vacuous: controls below targets, swaps, nonzero amplitudes, and (d)'s collections. */
        test_assert(ta.below > 0 && ta.swaps > 0 && ta.nonzero > 0 && tb.below > 0 && td.collections > 0 && td.below > 0);
        printf("C(a): %zu circuits, n %u to %u, in each of %zu groups, %" PRIu64 " gates in all, %" PRIu64 " sessions at 1 worker: k0 = sparse "
               "in root edge words, fills and counts after every gate and amplitudes at the end; %" PRIu64 " controls below targets, %" PRIu64
               " swaps; largest fills nodes %zu, bodies %zu, LIMs %zu, stores %zu, weights %zu\n",
               total, (uint32_t)C_MIN_N, (uint32_t)C_MAX_N, (size_t)C_GROUPS, ta.gates, ta.sessions, ta.below, ta.swaps, ta.fill[0], ta.fill[1],
               ta.fill[2], ta.fill[3], ta.fill[4]);
        printf("C(b): the same circuits at %u workers, %" PRIu64 " sessions: sparse and k0 = (a)'s sparse in counts after every gate and "
               "amplitudes at the end\n",
               wb, tb.sessions);
        printf("C(d): (a)'s first %u circuits on at most %u qubits in each group, %" PRIu64 " gates in all, %" PRIu64 " sessions at 1 worker, %" PRIu64
               " collections, one after every %u-th gate: k0 = sparse in root edge words, fills, counts and amplitudes after every gate; both = "
               "(a)'s sparse in counts after every gate and amplitudes at the end\n",
               (uint32_t)C_GC_CIRC, (uint32_t)C_GC_MAX_N, td.gates, td.sessions, td.collections, (uint32_t)C_GC_EVERY);
    }
    free(idx);
    free(ref);
    free(got);
    free(gc0);
    return rc;
}

/*
 * (c): word boundaries. C_WGATES gates on the C_WINDOW qubits that straddle bit 63/64 of the masks: qubits 55 to 72 of 73
 * at two words or more, 46 to 63 of 64 at one, in (0,2,X) and (0,8,X), at 1 worker, sparse then k0: equal in everything,
 * and some amplitude in the window nonzero.
 */
static int
c_words(uint64_t *rng)
{
    const uint32_t n = LIMDD_PAULI_WORDS >= 2 ? 73 : 64, base = n - C_WINDOW;
    c_circ_t *C = (c_circ_t *)c_alloc(1, sizeof(c_circ_t));
    const c_circ_t *one[1] = { C };
    c_rec_t ref, got;
    uint64_t gates = 0, nonzero = 0, sessions = 0;
    size_t nodes = 0;
    int rc = 0;
    for (uint32_t q = 2; q <= 8 && rc == 0; q += 6) {
        for (uint32_t s = 0; s < test_scale && rc == 0; s++) {
            const uint64_t seed = rnd(rng);
            if (c_circuit(C, seed, n, base, C_WINDOW, C_WGATES)) return 1;
            c_rec_init(&ref, C);
            c_rec_init(&got, C);
            c_job_t J;
            memset(&J, 0, sizeof(J));
            J.circ = one;
            J.count = 1;
            J.rec = &ref;
            rc = c_run(&J, n, q, true, 1, GLIMDD_ALGEBRA_SPARSE, C_WLOGT);
            nonzero += J.nonzero;
            if (J.fill[0] > nodes) nodes = J.fill[0];
            if (rc == 0) {
                J.rec = &got;
                rc = c_run(&J, n, q, true, 1, GLIMDD_ALGEBRA_K0, C_WLOGT);
            }
            if (rc == 0) {
                char label[256] = { 0 };
                snprintf(label, sizeof(label), "C(c) (0,%u,X) n = %u, qubits %u to %u, k0 against sparse", q, n, base, n - 1);
                rc = c_compare(C, &ref, &got, C_ROOT | C_TABLES, label);
            }
            gates += C->len;
            sessions += 2;
            c_rec_free(&ref);
            c_rec_free(&got);
        }
    }
    free(C);
    if (rc == 0) {
        test_assert(nonzero > 0);
        printf("C(c): %" PRIu64 " gates on qubits %u to %u of %u in (0,2,X) and (0,8,X), %" PRIu64 " sessions at 1 worker: k0 = sparse in root "
               "edge words, fills, counts after every gate and amplitudes at the end; largest node fill %zu\n",
               gates, base, n - 1, n, sessions, nodes);
    }
    return rc;
}

/*
 * (e): states from amplitudes, as test_limdd_gen_xdiff's xd1 draws them, built by glimdd_from_amps in G(0,q,X) for q in
 * {2, 4, 8}: pairs |0> r + |1> mu Z^z X^x r, with r the state of a Clifford circuit, of a Clifford+T circuit or random
 * over AL6 (half of its amplitudes nonzero, or all), x and z random and mu in {1, -1, i, -i, w_8, w_8^3, (3 + i) / 2,
 * 1 + i}, and cosets of random codes, plain, with a Z phase and with an S phase. Their nodes give R4X pools where a merge
 * moves a row's first nonzero top column past columns that the pivot fills, and where a pivot scaled by q / h keeps
 * columns after its own: (a) to (d) meet both too rarely to show a column kept stale in a Release build. Most of the
 * pairs are of random states, as at q = 4 and 8 those give the second kind.
 */
#define E_MIN_N   4
#define E_MAX_N   12
#define E_PAIRS   20    /* per n, times GLIMDD_TEST_SCALE: r of a Clifford circuit (2), of a Clifford+T one (2), random (8 + 8) */
#define E_COSETS  3     /* and the three cosets */
#define E_SHOWN   8     /* the differences written out; the rest are counted */

/* The states of one n: count of them, 2^n amplitudes each in the oracle's order (qubit 0 the high bit of an index). */
typedef struct {
    uint32_t n, count;
    lgq8_t *a;
    const char **family;
} e_corpus_t;

static uint32_t
e_popcount(uint32_t v)
{
    uint32_t c = 0;
    for (; v != 0; v &= v - 1) c++;
    return c;
}

/* A random circuit of 4m gates on |0..0> of m qubits by the oracle's dense gates: H (twice as likely), S, CZ, CX, and T if asked. */
static void
e_circuit(lgq8_t *a, uint32_t m, bool t_gates, uint64_t *rng)
{
    a[0] = lgq8_int(1);
    uint32_t done = 0;
    while (done < 4 * m) {
        const uint32_t kind = (uint32_t)rnd_below(rng, t_gates ? 6 : 5);
        const uint32_t i = (uint32_t)rnd_below(rng, m);
        const uint32_t j = (uint32_t)rnd_below(rng, m);
        if ((kind == 2 || kind == 3) && i == j) continue;
        if (kind == 0 || kind == 4) lgc_gate_h(a, m, i);
        else if (kind == 1) lgc_gate_phase(a, m, i, 2);
        else if (kind == 2) lgc_gate_cz(a, m, i, j);
        else if (kind == 3) lgc_gate_cx(a, m, i, j);
        else lgc_gate_phase(a, m, i, 1);
        done++;
    }
}

/* State s of n qubits into a, 2^n amplitudes that are 0 on entry: the pairs, then the cosets. Returns its family. */
static const char *
e_state(lgq8_t *a, uint32_t n, uint32_t s, uint64_t *rng)
{
    const uint32_t N = UINT32_C(1) << n, half = N / 2;
    const uint32_t kind = s % (E_PAIRS + E_COSETS);
    if (kind < E_PAIRS) {
        lgq8_t *const r = a, *const hr = a + half;
        if (kind < 4) e_circuit(r, n - 1, kind >= 2, rng);
        else lgc_random(n - 1, rng, kind < 12 ? 2 : 1, r);
        const lgq8_t c = { { 3, 0, 1, 0 }, 1 };
        const lgq8_t mus[8] = { lgq8_int(1), lgq8_int(-1), lgq8_w(2), lgq8_w(6),
                                lgq8_w(1),   lgq8_w(3),    lgq8_norm(c), lgq8_add(lgq8_int(1), lgq8_w(2)) };
        const uint32_t x = (uint32_t)rnd_below(rng, half);
        const uint32_t z = (uint32_t)rnd_below(rng, half);
        const uint32_t which = (uint32_t)rnd_below(rng, 8);
        for (uint32_t y = 0; y < half; y++) {
            const lgq8_t v = lgq8_mul(mus[which], r[y ^ x]);
            hr[y] = (e_popcount(z & y) & 1u) ? lgq8_neg(v) : v;
        }
        return kind < 2 ? "pair of a Clifford state" : kind < 4 ? "pair of a Clifford+T state" : "pair of a random state";
    }
    const uint32_t f = kind - E_PAIRS;
    const uint32_t dim = 1 + (uint32_t)rnd_below(rng, n - 1);
    uint32_t gen[E_MAX_N] = { 0 };
    for (uint32_t g = 0; g < dim; g++) gen[g] = (uint32_t)rnd_below(rng, N);
    const uint32_t off = (uint32_t)rnd_below(rng, N);
    const uint32_t ph = (uint32_t)rnd_below(rng, N);
    for (uint32_t c = 0; c < (UINT32_C(1) << dim); c++) {
        uint32_t v = off;
        for (uint32_t g = 0; g < dim; g++)
            if ((c >> g) & 1u) v ^= gen[g];
        const uint32_t cnt = e_popcount(v & ph);
        a[v] = f == 0 ? lgq8_int(1) : f == 1 ? lgq8_w(4 * (long)(cnt & 1u)) : lgq8_w(2 * (long)cnt);
    }
    return f == 0 ? "coset" : f == 1 ? "coset with a Z phase" : "coset with an S phase";
}

/* What a session of (e) builds, and what it records of each state. */
typedef struct {
    const e_corpus_t *C;
    glimdd_algebra_t alg;       /* what the session must have resolved */
    LIMDD *root;                /* the root edge word */
    size_t *st, *qu;            /* stored and quasi-reduced nodes per level, n a row */
    size_t *tab;                /* the fills after the state, C_TABS a row */
    bool *misread;              /* an amplitude of the state did not read its input's weight */
    uint64_t reads, nonzero, collections;
    size_t fill[C_TABS];
} e_job_t;

/* The session's weight of an exact value. */
static EVBDD_WGT
e_weight(lgq8_t v)
{
    if (lgq8_is_zero(v)) return EVBDD_ZERO;
    long num[4] = { 0, 0, 0, 0 };
    unsigned long den[4] = { 1, 1, 1, 1 };
    lgq8_qisq2(v, num, den);
    return qisq2_lookup(num[0], den[0], num[1], den[1], num[2], den[2], num[3], den[3]);
}

/* glimdd_from_amps' callback: the weights by the library's index. */
static EVBDD_WGT
e_amp(uint64_t y, void *ctx)
{
    return ((const EVBDD_WGT *)ctx)[y];
}

static int
e_session(const lgs_session_t *S)
{
    e_job_t *J = (e_job_t *)S->ctx;
    const e_corpus_t *C = J->C;
    const uint32_t n = C->n;
    const uint64_t N = UINT64_C(1) << n;
    test_assert(S->n == n && glimdd_session.alg == J->alg && glimdd_sets_k0() == (J->alg == GLIMDD_ALGEBRA_K0));
    EVBDD_WGT *w = (EVBDD_WGT *)c_alloc((size_t)N, sizeof(EVBDD_WGT));
    LIMDD e = limdd_zero_edge();
    limdd_refs_pushptr(&e);
    const uint64_t gen0 = limdd_lim_generation();
    bool bits[64 * LIMDD_PAULI_WORDS] = { false };
    for (uint32_t s = 0; s < C->count; s++) {
        const lgq8_t *a = C->a + (size_t)s * N;
        for (uint64_t y = 0; y < N; y++) w[y] = e_weight(a[lgs_rev(y, n)]);
        e = glimdd_from_amps(e_amp, w);
        J->root[s] = e;
        (void)limdd_quasi_counts(e, J->st + (size_t)s * n, J->qu + (size_t)s * n, n);
        c_fills(J->tab + (size_t)s * C_TABS, J->fill);
        J->misread[s] = false;
        for (uint64_t y = 0; y < N && !J->misread[s]; y++) {
            for (uint32_t j = 0; j < n; j++) bits[j] = ((y >> j) & 1u) != 0;
            J->reads++;
            if (w[y] != EVBDD_ZERO) J->nonzero++;
            J->misread[s] = limdd_eval(e, bits, n) != w[y];
        }
        e = limdd_zero_edge();
    }
    J->collections = limdd_lim_generation() - gen0;
    limdd_refs_popptr(1);
    free(w);
    return 0;
}

/*
 * A session of G(0,q,X) on J's states at 1 worker in algebra alg (requested, and so resolved): qisq2 weights, every LIMDD
 * table with room for twice the states' leaves and the weight table for four times, so that no collection runs. From main.
 */
static int
e_run(e_job_t *J, uint32_t q, glimdd_algebra_t alg)
{
    const e_corpus_t *C = J->C;
    lgs_session_t S = lgs_session_of(C->n, 0, q, QISQ2_MAP, e_session);
    S.x = true;
    S.workers = 1;
    S.ctx = J;
    size_t t = (size_t)1 << 14;
    while (t < ((size_t)C->count << (C->n + 1))) t *= 2;
    S.node_t = S.body_t = S.lim_t = S.stab_t = t;
    S.wgt = S.wgt_max = 4 * t;
    J->alg = alg;
    J->reads = J->nonzero = J->collections = 0;
    memset(J->fill, 0, sizeof(J->fill));
    glimdd_set_algebra(alg);
    const int rc = lgs_session_run(&S);
    glimdd_set_algebra(GLIMDD_ALGEBRA_AUTO);
    test_assert(!glimdd_sets_k0() && glimdd_session.alg == GLIMDD_ALGEBRA_SPARSE);
    if (rc != 0) return rc;
    if (J->collections != 0) {
        fprintf(stderr, "C(e): n = %u, (0,%u,X) %s: %" PRIu64 " collections\n", C->n, q, glimdd_algebra_name(alg), J->collections);
        return 1;
    }
    for (uint32_t i = 0; i < 4; i++) test_assert(2 * J->fill[i] <= S.node_t);
    test_assert(4 * J->fill[4] <= S.wgt);
    return 0;
}

/*
 * What differs in state s between sparse's job a and k0's job b, into what: 0 nothing, 1 an amplitude, 2 the nodes of a level,
 * 3 the root edge word, 4 the fills. A difference in a session moves the words and fills of the states after it, but not
 * their amplitudes and counts.
 */
static int
e_differ(const e_job_t *a, const e_job_t *b, uint32_t s, char *what, size_t len)
{
    const uint32_t n = a->C->n;
    what[0] = '\0';
    if (a->misread[s] || b->misread[s]) {
        snprintf(what, len, "an amplitude reads wrong under %s", a->misread[s] && b->misread[s] ? "both" : b->misread[s] ? "k0" : "sparse");
        return 1;
    }
    for (uint32_t l = 0; l < n; l++) {
        const size_t i = (size_t)s * n + l;
        if (a->st[i] != b->st[i] || a->qu[i] != b->qu[i]) {
            snprintf(what, len, "level %u: stored %zu, quasi %zu against %zu, %zu", l, b->st[i], b->qu[i], a->st[i], a->qu[i]);
            return 2;
        }
    }
    if (a->root[s] != b->root[s]) {
        snprintf(what, len, "root edge word %016" PRIx64 " against %016" PRIx64, (uint64_t)b->root[s], (uint64_t)a->root[s]);
        return 3;
    }
    if (memcmp(a->tab + (size_t)s * C_TABS, b->tab + (size_t)s * C_TABS, C_TABS * sizeof(size_t)) != 0) {
        const size_t *x = a->tab + (size_t)s * C_TABS, *y = b->tab + (size_t)s * C_TABS;
        snprintf(what, len, "fills %zu %zu %zu %zu %zu against %zu %zu %zu %zu %zu", y[0], y[1], y[2], y[3], y[4], x[0], x[1], x[2], x[3],
                 x[4]);
        return 4;
    }
    return 0;
}

/*
 * (e) at 1 worker: for each n, the states in a session under sparse and then one under k0, in each group. Every amplitude
 * reads its input's weight in both, and k0's root edge words, fills and counts after every state are sparse's.
 */
static int
c_states(void)
{
    static const uint32_t qs[] = { 2, 4, 8 };
    uint64_t rng = test_seed ^ UINT64_C(0x6b30616d7073);
    const uint32_t per = (E_PAIRS + E_COSETS) * test_scale;
    uint64_t states = 0, sessions = 0, reads = 0, nonzero = 0, differ = 0, counts = 0;
    uint64_t differ_q[sizeof(qs) / sizeof(qs[0])] = { 0 };     /* the n whose sessions differ, per group */
    size_t nodes = 0;
    int rc = 0;
    for (uint32_t n = E_MIN_N; n <= E_MAX_N && rc == 0; n++) {
        const size_t N = (size_t)1 << n;
        e_corpus_t C;
        C.n = n;
        C.count = per;
        C.a = (lgq8_t *)c_alloc((size_t)per * N, sizeof(lgq8_t));
        C.family = (const char **)c_alloc(per, sizeof(*C.family));
        for (uint32_t s = 0; s < per; s++) C.family[s] = e_state(C.a + (size_t)s * N, n, s, &rng);
        e_job_t J[2];
        memset(J, 0, sizeof(J));
        for (int k = 0; k < 2; k++) {
            J[k].C = &C;
            J[k].root = (LIMDD *)c_alloc(per, sizeof(LIMDD));
            J[k].st = (size_t *)c_alloc((size_t)per * n, sizeof(size_t));
            J[k].qu = (size_t *)c_alloc((size_t)per * n, sizeof(size_t));
            J[k].tab = (size_t *)c_alloc((size_t)per * C_TABS, sizeof(size_t));
            J[k].misread = (bool *)c_alloc(per, sizeof(bool));
        }
        for (size_t iq = 0; iq < sizeof(qs) / sizeof(qs[0]) && rc == 0; iq++) {
            rc = e_run(&J[0], qs[iq], GLIMDD_ALGEBRA_SPARSE);
            if (rc == 0) rc = e_run(&J[1], qs[iq], GLIMDD_ALGEBRA_K0);
            if (rc != 0) break;
            sessions += 2;
            for (int k = 0; k < 2; k++) {
                reads += J[k].reads;
                nonzero += J[k].nonzero;
                if (J[k].fill[0] > nodes) nodes = J[k].fill[0];
            }
            bool first = true;
            for (uint32_t s = 0; s < per; s++) {
                char what[256] = { 0 };
                const int kind = e_differ(&J[0], &J[1], s, what, sizeof(what));
                if (kind == 0) continue;
                if (first) differ_q[iq]++;
                first = false;
                if (kind <= 2) counts++;
                if (differ++ < E_SHOWN)
                    fprintf(stderr, "C(e) (0,%u,X) n = %u, state %u (%s), k0 against sparse: %s\n", qs[iq], n, s, C.family[s], what);
            }
        }
        for (int k = 0; k < 2; k++) {
            free(J[k].root);
            free(J[k].st);
            free(J[k].qu);
            free(J[k].tab);
            free(J[k].misread);
        }
        free(C.a);
        free(C.family);
        states += per;
    }
    if (rc == 0 && differ != 0) {
        fprintf(stderr, "C(e): k0 against sparse differ on %" PRIu64 " of %" PRIu64 " states and groups, %" PRIu64 " of them in amplitudes or"
                " counts; sessions that differ, of %u n each: %" PRIu64 " in (0,2,X), %" PRIu64 " in (0,4,X), %" PRIu64 " in (0,8,X)\n",
                differ, 3 * states, counts, (uint32_t)(E_MAX_N - E_MIN_N + 1), differ_q[0], differ_q[1], differ_q[2]);
        rc = 1;
    }
    if (rc == 0) {
        test_assert(nonzero > 0);
        printf("C(e): %" PRIu64 " states from amplitudes (pairs and cosets) on %u to %u qubits in (0,2,X), (0,4,X) and (0,8,X), %" PRIu64
               " sessions at 1 worker: every amplitude read (%" PRIu64 " reads), and k0 = sparse in root edge words, fills and counts after "
               "every state; largest node fill %zu\n",
               states, (uint32_t)E_MIN_N, (uint32_t)E_MAX_N, sessions, reads, nodes);
    }
    return rc;
}

static int
part_c(void)
{
    uint64_t rng = test_seed ^ UINT64_C(0x6b3063697263);
    const size_t total = (size_t)C_CIRCUITS * test_scale;
    c_circ_t **all = (c_circ_t **)c_alloc(total, sizeof(*all));
    for (size_t i = 0; i < total; i++) {
        const uint32_t n = C_MIN_N + (uint32_t)(i % (C_MAX_N - C_MIN_N + 1));
        const uint64_t seed = rnd(&rng);
        all[i] = (c_circ_t *)c_alloc(1, sizeof(c_circ_t));
        if (c_circuit(all[i], seed, n, 0, n, C_GATES_PER * n)) return 1;
    }
    /* (b) at 2 workers, or at GLIMDD_TEST_WORKERS where that is more. */
    const unsigned wb = lgs_test_workers > 2 ? lgs_test_workers : 2;
    int rc = c_circuits(all, total, wb);
    for (size_t i = 0; i < total; i++) free(all[i]);
    free(all);
    if (rc == 0) rc = c_words(&rng);
    if (rc == 0) rc = c_states();
    return rc;
}

int
main(void)
{
    if (lgs_main_init("test_glimdd_algebra")) return 1;
    const char *s = getenv("GLIMDD_TEST_SEED");
    if (s != NULL) test_seed = strtoull(s, NULL, 0);
    s = getenv("GLIMDD_TEST_SCALE");
    if (s != NULL) test_scale = (uint32_t)strtoul(s, NULL, 0);
    printf("seed %" PRIu64 ", scale %u\n", test_seed, test_scale);

    if (lgs_part("a") && part_a()) return 1;
    if (lgs_part("b") && part_b()) return 1;
    if (lgs_part("c") && part_c()) return 1;

    glimdd_scratch_quit();
    test_assert(glimdd_scratch_depth() == 0);
    return 0;
}
