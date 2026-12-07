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
 *       flag cleared by every glimdd_sets_init and by glimdd_sets_quit; a session that asks for
 *       k0 runs it, and its quit clears it; the refusals of k0, in forked children.
 *   B   the lane kernels of qsylvan_glimdd_zn.h (zn_reduce_lanes, zn_scale, zn_axpy, zn_combine2),
 *       which split once per call on the mask under every algebra, against M7's per-lane loops,
 *       copied here, and against uint64 arithmetic modulo N: N in {1..17, 32, 64, 2^15, 49152,
 *       65521, 65535, 2^16}, lengths 0 to 130 at 8 offsets, the second row at another offset;
 *       lanes random, N - 1 and N - 2 with multipliers N - 1 and N - 2, or multipliers 0, 1 and
 *       N - 1; exact-size heap blocks, the lanes around each row untouched.
 *
 * For runs by hand; the defaults are what ctest runs. GLIMDD_TEST_SEED and GLIMDD_TEST_SCALE (a
 * factor on the random cases) go deeper, and GLIMDD_TEST_PARTS ("a,b") runs some of the parts.
 */

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_group.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_glimdd_zn.h"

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
        child_refused(refuse_force_auto, NULL, "takes sparse or k0", "auto forced"))
        return 1;
    *refusals = 3;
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
    uint32_t refusals = 0;
    if (a_sessions(&refusals)) return 1;
    printf("A: the flag's clearing, a k0 session, and %u refusals\n", refusals);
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

    glimdd_scratch_quit();
    test_assert(glimdd_scratch_depth() == 0);
    return 0;
}
