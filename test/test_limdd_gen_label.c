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
 * Labels of the generalised LIMDD (arXiv 2609.35271): the set codec, exact
 * elements, the group law on interned labels, their order and collection.
 *
 * So far these parts run, and later steps of milestone M2 add the others:
 *   L1   the set codec: the fixtures' set tables, rank and unrank against an
 *        enumeration, the block tails and node maps, both key orders, the limits;
 *   L2   on exact elements: every mul, conj, split and apply record, byte for byte,
 *        at placements that cross a word boundary where the width has one;
 *   L8   on make: sessions over the design's grid of groups; the canonical form from the
 *        raw cells, the summary, decode(make(x, d)) = (x, d), the digit head, the X-part in
 *        one word, masks that look like keys, the conversions of elements; and in a Debug
 *        build what make, decode, the X-parts and build cost, by the counters. Beyond the
 *        grid, each cheap: labels at k = 3 to 6, and indices past 32 bits, in the fields
 *        everywhere and in real tables where the system gives such virtual memory;
 *   L9   full tables and init's limits, in forked children.
 * Beyond the fixtures, which stop at q = 8, k = 2 and 4 qubits:
 *   L2x  every routine on elements against an exact monomial oracle written here
 *        (integers modulo 2q, no floats and nothing of the library's), for q up to
 *        2^16 and k up to 6, and algebra on elements of thousands of digits.
 *
 * L2 on labels, L3 to L7, and the rest of L8 come with the label algebra and the collector: see
 * l2_labels. L1, L2 and L2x need no Lace and no session, and run off a worker.
 *
 * For runs by hand; the defaults are what ctest runs. GLIMDD_TEST_SEED and
 * GLIMDD_TEST_SCALE (a factor on the random cases) go deeper, GLIMDD_TEST_WALK is how
 * many columns L1 walks in order per level before it samples them instead (2000000000
 * walks every column of every level, about 3 10^8 at n = 128, k = 3), and
 * GLIMDD_TEST_PARTS (say "l2,l2x"; also session, l8, l9, misuse) runs some of the parts.
 */

#include <inttypes.h>
#include <math.h>
#include <signal.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>

#if defined(__APPLE__)
#include <malloc/malloc.h>
#endif

#include <lace.h>
#include <sylvan.h>

#include "qsylvan.h"
#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_group.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_limdd_group.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_m2_fixtures.h"
#include "test_assert.h"

#if defined(__SANITIZE_ADDRESS__)
#define TEST_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define TEST_ASAN 1
#endif
#endif

#ifdef NDEBUG
/*
 * With NDEBUG the library has no counters of cells (D33): no symbol and no instruction. This
 * program defines the names itself, as the check of that which a test run can make: if the
 * library's object has them too, this test does not link. It uses none of them.
 */
uint64_t glimdd_tls_lookups = 0, glimdd_tls_reads = 0;
void glimdd_count_reset(void) {}
uint64_t glimdd_count_lookups(void) { return 0; }
uint64_t glimdd_count_reads(void) { return 0; }
#endif

/* --- Helpers -------------------------------------------------------------- */

/*
 * The largest session, design 0.3: the width's qubits, and at most 255, as a key holds a
 * qubit in 8 bits. The test's sessions go by this and not by the width alone.
 */
#define TEST_MAX_QUBITS (LIMDD_MAX_QUBITS < 255 ? LIMDD_MAX_QUBITS : 255)

static uint64_t test_seed = UINT64_C(20261106);
static uint32_t test_scale = 1;
static uint64_t test_walk = 512;
static const char *test_parts = NULL;

static bool
test_part(const char *name)
{
    if (test_parts == NULL) return true;
    const size_t n = strlen(name);
    for (const char *s = test_parts; (s = strstr(s, name)) != NULL; s += n)
        if ((s == test_parts || s[-1] == ',') && (s[n] == ',' || s[n] == '\0')) return true;
    return false;
}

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

/* C(n, r) by the product formula, with nothing of the library's Pascal triangle. */
static uint64_t own_binom[256][GLIMDD_SET_MAX + 1];

_Static_assert(TEST_MAX_QUBITS < sizeof(own_binom) / sizeof(own_binom[0]), "a row for every session's n");

static void
own_binom_init(void)
{
    for (uint64_t n = 0; n < 256; n++) {
        for (uint64_t r = 0; r <= GLIMDD_SET_MAX; r++) {
            uint64_t c = r > n ? 0 : 1;
            for (uint64_t i = 1; i <= r && c != 0; i++) c = c * (n - r + i) / i;
            own_binom[n][r] = c;
        }
    }
}

/*
 * The close of a frame of the test's own. Every library routine that ran in it must have
 * closed its own frames, or the depth is off. Only Debug's glimdd_scratch_close looks at
 * that, so this does, on every path.
 */
#define FRAME_CLOSE(f)                                                                       \
    do {                                                                                     \
        test_assert(glimdd_scratch_depth() == (f).depth + 1);                                \
        glimdd_scratch_close(f);                                                             \
    } while (0)

static glimdd_dig_t *
dig_alloc(uint32_t n)
{
    return (glimdd_dig_t *)glimdd_scratch_alloc((size_t)n * sizeof(glimdd_dig_t));
}

#ifdef TEST_ASAN
/*
 * A run that stops leaves what it holds behind, and in a forked child LeakSanitizer may
 * call that a leak. So the child leaves before LeakSanitizer looks, whose own atexit
 * handler runs after this one, and under ASan any exit() of a child reads as status 1.
 */
static void
child_leave(void)
{
    _exit(1);
}
#endif

/* What the last child said on stderr. */
static char child_said[4096];

/* Run body(arg) in a child, its stderr in child_said, and tell its wait status. Lace is not running: a fork copies a single thread. */
static int
child_wait(void (*body)(const void *), const void *arg, int *st)
{
    int fd[2];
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

    test_assert(waitpid(pid, st, 0) == pid);
    return 0;
}

/* Run body(arg) in a child: it must end with the exit status, and with status 0 say nothing and otherwise say <text>. */
static int
child_run(void (*body)(const void *), const void *arg, int status, const char *text, const char *what)
{
    int st = 0;
    if (child_wait(body, arg, &st)) return 1;
    const bool said = status == 0 ? child_said[0] == '\0' : strstr(child_said, text) != NULL;
    if (!WIFEXITED(st) || WEXITSTATUS(st) != status || !said) {
        fprintf(stderr, "%s: wanted exit status %d saying \"%s\"; wait status %d, it said:\n%s\n",
                what, status, status == 0 ? "" : text, st, child_said);
        return 1;
    }
    return 0;
}

/* --- The one conversion between the fixtures' bits and the library's qubits --- */

/*
 * The fixtures put qubit i of m at bit m-1-i, most significant first, and the library puts
 * qubit j at bit j%64 of word j/64. A placement l0 makes fixture bit m-1-i library qubit
 * l0+i. Everything that crosses over goes through these two (design R1), and fx_set_mask
 * and fx_mask_set go through them. Two places spell out m-1-i apart, on purpose: l2x_xmask
 * checks these two against it, and the oracle's mono_sets has no library qubit, as it
 * builds its masks from a record's own qubits 0 to m-1.
 */
static glimdd_xmask_t
fx_to_xmask(uint32_t mask, uint32_t m, uint32_t l0)
{
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    for (uint32_t i = 0; i < m; i++)
        if (((mask >> (m - 1 - i)) & 1) != 0) glimdd_xmask_flip(&x, l0 + i);
    return x;
}

/* The way back; UINT32_MAX if x holds a qubit outside the placement. */
static uint32_t
fx_from_xmask(const glimdd_xmask_t *x, uint32_t m, uint32_t l0)
{
    glimdd_xmask_t rest = *x;
    uint32_t mask = 0;
    for (uint32_t i = 0; i < m; i++) {
        if (glimdd_xmask_has(x, l0 + i)) {
            mask |= UINT32_C(1) << (m - 1 - i);
            glimdd_xmask_flip(&rest, l0 + i);
        }
    }
    return glimdd_xmask_is_zero(&rest) ? mask : UINT32_MAX;
}

/* A set as the fixtures' mask. */
static uint32_t
fx_set_mask(const glimdd_set_t *a, uint32_t m, uint32_t l0)
{
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    for (uint32_t i = 0; i < a->r; i++) glimdd_xmask_flip(&x, a->a[i]);
    return fx_from_xmask(&x, m, l0);
}

/* The fixtures' mask as a set, in ascending order. The mask has at most GLIMDD_SET_MAX bits. */
static glimdd_set_t
fx_mask_set(uint32_t mask, uint32_t m, uint32_t l0)
{
    const glimdd_xmask_t x = fx_to_xmask(mask, m, l0);
    glimdd_set_t a;
    memset(&a, 0, sizeof(a));
    for (uint32_t i = 0; i < m; i++)
        if (glimdd_xmask_has(&x, l0 + i)) a.a[a.r++] = (uint8_t)(l0 + i);
    return a;
}

/* The placements of an m-qubit record, n = l0 + m: the top of the session's range, a
 * shifted one, and those across and just past the word boundary where there is one. */
static uint32_t
placements(uint32_t m, uint32_t *l0, bool need_parent)
{
    uint32_t count = 0;
    const uint32_t last = TEST_MAX_QUBITS - m;
    const uint32_t list[] = { 0, 1, 5, 60, 62, 63, 64, last };
    for (uint32_t i = 0; i < sizeof(list) / sizeof(list[0]); i++) {
        const uint32_t p = list[i];
        if (p + m > TEST_MAX_QUBITS || (need_parent && p == 0)) continue;
        bool seen = false;
        for (uint32_t j = 0; j < count; j++) seen = seen || l0[j] == p;
        if (!seen) l0[count++] = p;
    }
    return count;
}

#define MAX_PLACEMENTS 8

/* --- Sets and their orders, as the test's own --------------------------------- */

static bool
set_same(const glimdd_set_t *a, const glimdd_set_t *b)
{
    return memcmp(a, b, sizeof(*a)) == 0;
}

/* The first set of r qubits of Q_l. */
static glimdd_set_t
set_first(uint32_t l, uint32_t r)
{
    glimdd_set_t a;
    memset(&a, 0, sizeof(a));
    a.r = (uint8_t)r;
    for (uint32_t i = 0; i < r; i++) a.a[i] = (uint8_t)(l + i);
    return a;
}

/* The next set of the same arity inside {.., n-1}, in lexicographic order; false after the last. */
static bool
set_next(glimdd_set_t *a, uint32_t n)
{
    const uint32_t r = a->r;
    for (uint32_t i = r; i-- > 0;) {
        if (a->a[i] < n - (r - i)) {
            a->a[i]++;
            for (uint32_t j = i + 1; j < r; j++) a->a[j] = (uint8_t)(a->a[j - 1] + 1);
            return true;
        }
    }
    return false;
}

/* r distinct qubits of [lo, hi), sorted. */
static glimdd_set_t
set_random(uint64_t *rng, uint32_t r, uint32_t lo, uint32_t hi)
{
    glimdd_set_t a;
    memset(&a, 0, sizeof(a));
    a.r = (uint8_t)r;
    for (uint32_t i = 0; i < r;) {
        const uint8_t v = (uint8_t)(lo + rnd_below(rng, hi - lo));
        uint32_t at = 0;
        while (at < i && a.a[at] < v) at++;
        if (at < i && a.a[at] == v) continue;
        for (uint32_t j = i; j > at; j--) a.a[j] = a.a[j - 1];
        a.a[at] = v;
        i++;
    }
    return a;
}

/* The paper's order (15), written out: arity descending, then lexicographic. */
static int
own_order15(const glimdd_set_t *a, const glimdd_set_t *b)
{
    if (a->r != b->r) return a->r > b->r ? -1 : 1;
    for (uint32_t i = 0; i < a->r; i++)
        if (a->a[i] != b->a[i]) return a->a[i] < b->a[i] ? -1 : 1;
    return 0;
}

/* Qubit-major, written out: by top qubit; within it as order (15). */
static int
own_major(const glimdd_set_t *a, const glimdd_set_t *b)
{
    if (a->a[0] != b->a[0]) return a->a[0] < b->a[0] ? -1 : 1;
    return own_order15(a, b);
}

static int
sign_of(uint64_t a, uint64_t b)
{
    return a < b ? -1 : a > b ? 1 : 0;
}

/* --- L1, the keys ------------------------------------------------------------- */

typedef struct {
    uint8_t r;
    uint8_t a[GLIMDD_SET_MAX];
    uint64_t skey, okey;
} key_vector_t;

static const key_vector_t key_vectors[] = {
    { 1, { 0 }, UINT64_C(0x0007000000000000), UINT64_C(0x0700000000000000) },
    { 1, { 9 }, UINT64_C(0x0907000000000000), UINT64_C(0x0709000000000000) },
    { 1, { 254 }, UINT64_C(0xfe07000000000000), UINT64_C(0x07fe000000000000) },
    { 2, { 0, 1 }, UINT64_C(0x0006010000000000), UINT64_C(0x0600010000000000) },
    { 3, { 3, 5, 9 }, UINT64_C(0x0305050900000000), UINT64_C(0x0503050900000000) },
    { 6, { 1, 2, 3, 4, 5, 6 }, UINT64_C(0x0102020304050600), UINT64_C(0x0201020304050600) },
    { 7, { 10, 20, 30, 40, 50, 60, 254 }, UINT64_C(0x0a01141e28323cfe), UINT64_C(0x010a141e28323cfe) },
    { 7, { 248, 249, 250, 251, 252, 253, 254 }, UINT64_C(0xf801f9fafbfcfdfe), UINT64_C(0x01f8f9fafbfcfdfe) },
};

/* Both keys of a set take it back, and neither looks at more than the first r qubits. */
static int
l1_key_round_trip(const glimdd_set_t *a)
{
    const uint64_t skey = glimdd_set_skey(a), okey = glimdd_set_okey(a);
    test_assert(glimdd_skey_top(skey) == a->a[0] && glimdd_skey_arity(skey) == a->r);
    test_assert(glimdd_skey_kind(skey) == 8u - a->r);
    glimdd_set_t u;
    memset(&u, 0xa5, sizeof(u));
    glimdd_skey_set(skey, &u);
    test_assert(set_same(&u, a));
    memset(&u, 0xa5, sizeof(u));
    glimdd_okey_set(okey, &u);
    test_assert(set_same(&u, a));
    test_assert(glimdd_skey_to_okey(skey) == okey);
    test_assert(glimdd_okey_to_skey(okey) == skey);

    glimdd_set_t stale = *a;
    for (uint32_t i = a->r; i < GLIMDD_SET_MAX; i++) stale.a[i] = 0xa5;
    test_assert(glimdd_set_skey(&stale) == skey);
    test_assert(glimdd_set_okey(&stale) == okey);
    return 0;
}

/* A pair of digit sets: both keys order them as the test's own orders do. */
static int
l1_key_pair(const glimdd_set_t *a, const glimdd_set_t *b)
{
    const int major = own_major(a, b);
    test_assert(sign_of(glimdd_set_skey(a), glimdd_set_skey(b)) == major);
    /* The digits of a top qubit are a prefix of a list. */
    if (a->a[0] != b->a[0]) test_assert(major == (a->a[0] < b->a[0] ? -1 : 1));
    const int o = own_order15(a, b);
    test_assert(sign_of(glimdd_set_okey(a), glimdd_set_okey(b)) == o);
    /* On the sets of one arity the two orders agree. */
    if (a->r == b->r) test_assert(major == o);
    return 0;
}

static int
l1_keys(void)
{
    for (size_t i = 0; i < sizeof(key_vectors) / sizeof(key_vectors[0]); i++) {
        const key_vector_t *v = &key_vectors[i];
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        a.r = v->r;
        memcpy(a.a, v->a, sizeof(a.a));
        test_assert(glimdd_set_skey(&a) == v->skey);
        test_assert(glimdd_set_okey(&a) == v->okey);
        if (l1_key_round_trip(&a)) return 1;
    }

    /* All sets of up to 7 of 9 qubits, every ordered pair: every kind in 1 to 7, and no skey is 0. */
    enum { KEY_QUBITS = 9, KEY_ENTRIES = 501 };
    static glimdd_set_t entries[KEY_ENTRIES];
    uint32_t count = 0, kinds = 0;
    for (uint32_t r = 1; r <= GLIMDD_SET_MAX; r++) {
        glimdd_set_t a = set_first(0, r);
        do {
            test_assert(count < KEY_ENTRIES);
            if (l1_key_round_trip(&a)) return 1;
            const uint64_t skey = glimdd_set_skey(&a);
            test_assert(skey != 0);
            kinds |= UINT32_C(1) << ((skey >> 48) & 0xff);
            entries[count++] = a;
        } while (set_next(&a, KEY_QUBITS));
    }
    test_assert(count == KEY_ENTRIES);
    test_assert(kinds == 0xfe);
    for (uint32_t i = 0; i < count; i++)
        for (uint32_t j = 0; j < count; j++)
            if (l1_key_pair(&entries[i], &entries[j])) return 1;

    /* Random pairs over the whole byte range, many of them with a long common prefix. */
    uint64_t rng = test_seed ^ UINT64_C(0x6b657973);
    const uint32_t pairs = 20000 * test_scale;
    for (uint32_t i = 0; i < pairs; i++) {
        const glimdd_set_t a = set_random(&rng, 1 + (uint32_t)rnd_below(&rng, GLIMDD_SET_MAX), 0, 255);
        glimdd_set_t b = set_random(&rng, 1 + (uint32_t)rnd_below(&rng, GLIMDD_SET_MAX), 0, 255);
        if (i % 2 == 0) {
            /* b = a but for its tail: its first qubits are a's. */
            b = a;
            b.r = (uint8_t)(1 + rnd_below(&rng, a.r));
            for (uint32_t j = b.r; j < GLIMDD_SET_MAX; j++) b.a[j] = 0;
            if (b.a[b.r - 1] < 254 && i % 4 == 0) b.a[b.r - 1]++;
        }
        if (l1_key_pair(&a, &b) || l1_key_pair(&b, &a)) return 1;
        if (l1_key_round_trip(&a)) return 1;
        if (l1_key_round_trip(&b)) return 1;
    }
    printf("L1 keys: %zu vectors, every pair of %u digit sets, %u random pairs\n",
           sizeof(key_vectors) / sizeof(key_vectors[0]), count, pairs);
    return 0;
}

/* --- L1, the fixtures' set tables ----------------------------------------------- */

/* Tables are rebuilt only when (n, k) changes. */
static uint32_t codec_n = UINT32_MAX, codec_k = UINT32_MAX;

static void
codec(uint32_t n, uint32_t k)
{
    if (n == codec_n && k == codec_k) return;
    glimdd_sets_init(n, k);
    codec_n = n;
    codec_k = k;
}

static int
l1_record(const lgf_sets_t *R, uint32_t l0)
{
    const uint32_t m = R->m, k = R->k, M = R->M;
    const uint8_t *mask = lgf_u8 + R->mask, *arity = lgf_u8 + R->arity, *index = lgf_u8 + R->index;
    codec(l0 + m, k);
    test_assert(glimdd_level_M(l0) == M);
    test_assert(glimdd_level_T(l0) == R->ntop);

    for (uint32_t j = 0; j < M; j++) {
        glimdd_set_t a;
        glimdd_col_set(l0, j, &a);
        test_assert(a.r == arity[j]);
        test_assert(fx_set_mask(&a, m, l0) == mask[j]);
        test_assert(index[mask[j]] == j);
        test_assert(glimdd_set_col(l0, &a) == j);
        test_assert((j < R->ntop) == (a.r == k + 1));
    }

    /* The inverse index, over every mask: a column for a set of 1 to k+1 qubits. */
    for (uint32_t bits = 0; bits < (UINT32_C(1) << m); bits++) {
        const uint32_t r = (uint32_t)popcnt_uint64(bits);
        if (r == 0 || r > k + 1) {
            test_assert(index[bits] == LGF_NOSET);
            continue;
        }
        const glimdd_set_t a = fx_mask_set(bits, m, l0);
        test_assert(a.r == r && fx_set_mask(&a, m, l0) == bits);
        test_assert(glimdd_set_col(l0, &a) == index[bits]);
    }
    return 0;
}

static int
l1_records(void)
{
    uint32_t cases = 0;
    for (uint32_t i = 0; i < LGF_N_SETS; i++) {
        const lgf_sets_t *R = &lgf_sets[i];
        uint32_t l0[MAX_PLACEMENTS];
        const uint32_t np = placements(R->m, l0, false);
        for (uint32_t p = 0; p < np; p++) {
            if (l1_record(R, l0[p])) {
                fprintf(stderr, "set table m = %d, k = %d at placement %u\n", R->m, R->k, l0[p]);
                return 1;
            }
            cases++;
        }
    }
    printf("L1 set tables: %d records, %u placements of them\n", LGF_N_SETS, cases);
    return 0;
}

/* --- L1, rank and unrank at every level ------------------------------------------ */

/* A level's layout, by the test's own binomials: off[r], with off[0] = M. */
typedef struct {
    uint32_t off[GLIMDD_SET_MAX + 2];
} own_layout_t;

static void
own_layout(uint32_t n, uint32_t k, uint32_t l, own_layout_t *L)
{
    uint64_t sum = 0;
    L->off[k + 1] = 0;
    for (uint32_t r = k + 1; r >= 1; r--) {
        sum += own_binom[n - l][r];
        L->off[r - 1] = (uint32_t)sum;
    }
}

typedef struct {
    uint32_t n, k, l;
    own_layout_t here, parent, root;
    uint64_t visits;
} l1_level_t;

static int
l1_level_open(l1_level_t *W, uint32_t n, uint32_t k, uint32_t l)
{
    W->n = n;
    W->k = k;
    W->l = l;
    own_layout(n, k, l, &W->here);
    own_layout(n, k, l == 0 ? 0 : l - 1, &W->parent);
    own_layout(n, k, 0, &W->root);
    test_assert(glimdd_level_M(l) == W->here.off[0]);
    test_assert(glimdd_level_T(l) == own_binom[n - l][k + 1]);
    for (uint32_t r = 0; r <= k + 1; r++) test_assert(glimdd_level_off(l, r) == W->here.off[r]);
    if (l > 0) {
        /* A set's digit on {l-1} is g~'s phase: the first column of block 1 of the parent. */
        const glimdd_set_t top = set_first(l - 1, 1);
        test_assert(glimdd_set_col(l - 1, &top) == W->parent.off[1]);
    }
    return 0;
}

/* What must hold of the set at column c of the level. */
static int
l1_visit(l1_level_t *W, uint32_t c, const glimdd_set_t *a)
{
    const uint32_t n = W->n, k = W->k, l = W->l, r = a->r;
    glimdd_set_t u;
    W->visits++;

    /* Rank and unrank are each other's inverse, and unrank zeroes what it leaves. */
    test_assert(glimdd_set_col(l, a) == c);
    memset(&u, 0xa5, sizeof(u));
    glimdd_col_set(l, c, &u);
    test_assert(set_same(&u, a));

    /* In its block, and pi_top a prefix. */
    test_assert(W->here.off[r] <= c && c < W->here.off[r - 1]);
    test_assert((c < W->here.off[k]) == (r == k + 1));

    /* The sets inside Q_l are the tail of each block of level 0. */
    const uint32_t in_block = c - W->here.off[r];
    test_assert((uint64_t)glimdd_set_col(0, a) ==
                W->root.off[r] + own_binom[n][r] - own_binom[n - l][r] + in_block);

    if (l == 0) return 0;

    /* The node maps. I (x) u: a child column lands behind the sets holding l-1. */
    test_assert((uint64_t)glimdd_set_col(l - 1, a) == W->parent.off[r] + own_binom[n - l][r - 1] + in_block);
    /* g~: its set gains l-1, and stays at its place within a block one arity up. */
    if (r <= k) {
        glimdd_set_t g;
        memset(&g, 0, sizeof(g));
        g.r = (uint8_t)(r + 1);
        g.a[0] = (uint8_t)(l - 1);
        for (uint32_t i = 0; i < r; i++) g.a[i + 1] = a->a[i];
        test_assert(glimdd_set_col(l - 1, &g) == W->parent.off[r + 1] + in_block);
    }
    return 0;
}

/* Every column of the level, against an enumeration in order (15) that knows no rank. */
static int
l1_walk(l1_level_t *W)
{
    const uint32_t n = W->n, k = W->k, l = W->l;
    uint64_t prev_okey = 0;
    uint32_t c = 0;
    for (uint32_t r = k + 1; r >= 1; r--) {
        if (r > n - l) continue;
        glimdd_set_t a = set_first(l, r);
        uint64_t prev_skey = 0;
        do {
            if (l1_visit(W, c, &a)) return 1;
            const uint64_t okey = glimdd_set_okey(&a), skey = glimdd_set_skey(&a);
            test_assert(okey > prev_okey);
            test_assert(skey > prev_skey);
            prev_okey = okey;
            prev_skey = skey;
            c++;
        } while (set_next(&a, n));
    }
    test_assert(c == W->here.off[0]);
    return 0;
}

/* The position of a set among the r-subsets of Q_l, by counting those before it. */
static uint64_t
own_rank(uint32_t n, uint32_t l, const glimdd_set_t *a)
{
    const uint32_t r = a->r;
    uint64_t rank = 0;
    uint32_t v = l;
    for (uint32_t i = 0; i < r; i++) {
        for (; v < a->a[i]; v++) rank += own_binom[n - 1 - v][r - 1 - i];
        v++;
    }
    return rank;
}

/* A run of columns from c, in the order set_next walks; it starts from an unrank. */
static int
l1_run(l1_level_t *W, uint32_t c, uint32_t len)
{
    glimdd_set_t a;
    glimdd_col_set(W->l, c, &a);
    const uint32_t r = a.r;
    test_assert(r >= 1 && r <= W->k + 1);
    test_assert(a.a[0] >= W->l && a.a[r - 1] < W->n);
    for (uint32_t i = 1; i < r; i++) test_assert(a.a[i - 1] < a.a[i]);
    test_assert(W->here.off[r] <= c && c < W->here.off[r - 1]);
    test_assert(own_rank(W->n, W->l, &a) == c - W->here.off[r]);

    uint64_t prev = glimdd_set_okey(&a);
    for (uint32_t i = 0; i < len; i++) {
        if (l1_visit(W, c, &a)) return 1;
        if (i + 1 == len || !set_next(&a, W->n)) return 0;
        c++;
        const uint64_t okey = glimdd_set_okey(&a);
        test_assert(okey > prev);
        prev = okey;
    }
    return 0;
}

#define L1_RUN 16

/* Both ends of every block, then runs from random columns, up to about <budget> columns. */
static int
l1_sample(l1_level_t *W, uint64_t *rng, uint64_t budget)
{
    for (uint32_t r = W->k + 1; r >= 1; r--) {
        const uint32_t from = W->here.off[r], to = W->here.off[r - 1];
        if (from == to) continue;
        const uint32_t len = to - from < L1_RUN ? to - from : L1_RUN;
        if (l1_run(W, from, len) || l1_run(W, to - len, len)) return 1;
    }
    const uint64_t stop = W->visits + budget;
    while (W->visits < stop) {
        if (l1_run(W, (uint32_t)rnd_below(rng, W->here.off[0]), L1_RUN)) return 1;
    }
    return 0;
}

/* The session of (n, k): every level, walked if it fits <cap> columns and sampled if not. */
static int
l1_session(uint32_t n, uint32_t k, uint64_t cap, uint64_t *rng, uint64_t *visits, uint32_t *levels)
{
    codec(n, k);
    test_assert(glimdd_sets_n() == n && glimdd_sets_k() == k);
    for (uint32_t i = 0; i <= n; i++)
        for (uint32_t j = 0; j <= k + 1; j++) test_assert(glimdd_binom(i, j) == own_binom[i][j]);
    for (uint32_t l = 0; l <= n; l++) {
        l1_level_t W;
        memset(&W, 0, sizeof(W));
        if (l1_level_open(&W, n, k, l)) return 1;
        const int bad = W.here.off[0] <= cap ? l1_walk(&W) : l1_sample(&W, rng, cap);
        if (bad) {
            fprintf(stderr, "n = %u, k = %u, level %u\n", n, k, l);
            return 1;
        }
        *visits += W.visits;
        (*levels)++;
    }
    return 0;
}

static int
l1_rank(void)
{
    uint64_t rng = test_seed ^ UINT64_C(0x72616e6b);
    uint64_t visits = 0;
    uint32_t levels = 0, sessions = 0;
    const uint32_t nmax = TEST_MAX_QUBITS;
    for (uint32_t n = 0; n <= nmax; n++) {
        for (uint32_t k = 0; k <= 3; k++) {
            if (l1_session(n, k, test_walk, &rng, &visits, &levels)) return 1;
            sessions++;
        }
    }

    /* And every column of a large session's level 0, whose blocks hold those of all its levels. */
    static const struct { uint32_t n, k; } whole[] = { { 64, 3 }, { 128, 2 } };
    for (size_t i = 0; i < sizeof(whole) / sizeof(whole[0]); i++) {
        if (whole[i].n > TEST_MAX_QUBITS) continue;
        l1_level_t W;
        memset(&W, 0, sizeof(W));
        codec(whole[i].n, whole[i].k);
        if (l1_level_open(&W, whole[i].n, whole[i].k, 0) || l1_walk(&W)) return 1;
        visits += W.visits;
        levels++;
    }
    printf("L1 rank and unrank: n <= %u, k <= 3: %u sessions, %u levels, %" PRIu64 " columns\n",
           nmax, sessions, levels, visits);
    return 0;
}

/* --- L1, the limits of 0.3 --------------------------------------------------------- */

typedef struct {
    uint32_t n, k;
} init_args_t;

static void
init_body(const void *arg)
{
    const init_args_t *a = (const init_args_t *)arg;
    glimdd_sets_init(a->n, a->k);
}

static uint64_t
own_M0(uint32_t n, uint32_t k)
{
    uint64_t sum = 0;
    for (uint32_t r = 1; r <= k + 1; r++) sum += own_binom[n][r];
    return sum;
}

static int
l1_limits(void)
{
    const uint32_t nmax = TEST_MAX_QUBITS;
    uint64_t rng = test_seed ^ UINT64_C(0x6c696d69);
    uint32_t refused = 0;

    /* n = 0 has no sets at all. */
    glimdd_sets_init(0, 0);
    codec_n = UINT32_MAX;
    test_assert(glimdd_level_M(0) == 0 && glimdd_level_T(0) == 0);

    /* Too many qubits for the width, or for a key's 8 bits; k + 1 past 7. */
    const init_args_t bad_n[] = { { nmax + 1, 0 }, { 256, 0 }, { 4096, 0 }, { UINT32_MAX, 0 } };
    for (size_t i = 0; i < sizeof(bad_n) / sizeof(bad_n[0]); i++) {
        if (child_run(init_body, &bad_n[i], 1, "qubits", "too many qubits")) return 1;
        refused++;
    }
    const init_args_t bad_k[] = { { 8, 7 }, { 8, 8 }, { 8, UINT32_MAX }, { 2, 255 } };
    for (size_t i = 0; i < sizeof(bad_k) / sizeof(bad_k[0]); i++) {
        if (child_run(init_body, &bad_k[i], 1, "k + 1", "k too large")) return 1;
        refused++;
    }

    /* For each k the largest n with M_0 < 2^31 runs, at the columns near 2^31 too, and the
     * next is refused. One word of X-part never gets that far: at n = 64, k = 6 has 7 10^8. */
    for (uint32_t k = 0; k < GLIMDD_SET_MAX; k++) {
        uint32_t n = nmax;
        while (own_M0(n, k) >= (UINT64_C(1) << 31)) n--;
        codec(n, k);
        for (uint32_t i = 0; i <= n; i++)
            for (uint32_t j = 0; j <= k + 1; j++) test_assert(glimdd_binom(i, j) == own_binom[i][j]);
        for (uint32_t step = 0; step <= 8; step++) {
            const uint32_t l = n * step / 8;
            l1_level_t W;
            memset(&W, 0, sizeof(W));
            if (l1_level_open(&W, n, k, l)) return 1;
            if (W.here.off[0] > 0 && l1_sample(&W, &rng, 256)) return 1;
        }
        if (n < nmax) {
            const init_args_t next = { n + 1, k };
            if (child_run(init_body, &next, 1, "2^31", "too many digit sets")) return 1;
            refused++;
        }
    }
    /* The design's own examples. */
    test_assert(own_M0(64, 6) < (UINT64_C(1) << 31) && own_M0(128, 4) < (UINT64_C(1) << 31));
    test_assert(own_M0(128, 5) >= (UINT64_C(1) << 31));
    const init_args_t ok = { 64, 6 };
    if (child_run(init_body, &ok, 0, "", "n = 64, k = 6")) return 1;
    if (nmax >= 128) {
        const init_args_t ok2 = { 128, 4 }, no2 = { 128, 5 };
        if (child_run(init_body, &ok2, 0, "", "n = 128, k = 4")) return 1;
        if (child_run(init_body, &no2, 1, "2^31", "n = 128, k = 5")) return 1;
        refused++;
    }
    printf("L1 limits: n and k at their edges, %u refusals\n", refused);
    return 0;
}

/* --- L2 on elements: the fixtures, byte for byte -------------------------------------- */

/* An element that holds something everywhere, to take a result: a part left alone shows. */
static void
elem_dirty(glimdd_xel_t *e, uint32_t q)
{
    const uint32_t M = glimdd_level_M(e->level), n = glimdd_sets_n();
    for (uint32_t j = 0; j < M; j++) e->d[j] = (glimdd_dig_t)(q - 1);
    e->p = 1;
    memset(&e->x, 0, sizeof(e->x));
    for (uint32_t j = e->level; j < n; j++) glimdd_xmask_flip(&e->x, j);
}

/* What a record's elements need. */
typedef struct {
    glimdd_zn_t Z;
    uint32_t q, P;
} fx_t;

static void
fx_open(fx_t *F, uint32_t n, uint32_t k, uint32_t q, uint32_t P)
{
    codec(n, k);
    zn_init(&F->Z, q);
    F->q = q;
    F->P = P;
}

/* A record's element on m qubits, as x, d_0, ..., d_{M-1}, p in Z_P: at level l0, in the layout
 * that L1 shows to be the fixture's. The library's phase is in Z_2q: p_lib = (2q/P) p. */
static glimdd_xel_t
fx_elem(const fx_t *F, uint32_t off, uint32_t m, uint32_t l0)
{
    const uint8_t *s = lgf_u8 + off;
    const uint32_t M = glimdd_level_M(l0);
    glimdd_xel_t e = xel_alloc(l0);
    e.x = fx_to_xmask(s[0], m, l0);
    for (uint32_t j = 0; j < M; j++) e.d[j] = s[1 + j];
    e.p = (2 * F->q / F->P) * s[1 + M];
    return e;
}

/* e against a record's bytes, each of them. */
static int
fx_same(const fx_t *F, const char *what, const glimdd_xel_t *e, uint32_t off, uint32_t m, uint32_t l0)
{
    const uint8_t *s = lgf_u8 + off;
    const uint32_t M = glimdd_level_M(l0), scale = 2 * F->q / F->P;
    bool same = e->level == l0 && fx_from_xmask(&e->x, m, l0) == s[0] && e->p % scale == 0 &&
                e->p / scale == s[1 + M];
    for (uint32_t j = 0; j < M; j++) same = same && e->d[j] == s[1 + j];
    if (same) return 0;
    fprintf(stderr, "%s, at level %u, placement %u of %u qubits: x %u, p %u, digits", what, e->level, l0, m,
            fx_from_xmask(&e->x, m, l0), e->p);
    for (uint32_t j = 0; j < M; j++) fprintf(stderr, " %u", e->d[j]);
    fprintf(stderr, "; wanted x %u, p %u in Z_%u, digits", s[0], s[1 + M], F->P);
    for (uint32_t j = 0; j < M; j++) fprintf(stderr, " %u", s[1 + j]);
    fprintf(stderr, "\n");
    return 1;
}

static int
fx_mul(const lgf_mul_t *R, uint32_t l0)
{
    fx_t F;
    test_assert(R->P == (R->X ? 2 * R->q : R->q));
    fx_open(&F, l0 + R->m, R->k, R->q, R->P);
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xel_t a = fx_elem(&F, R->a, R->m, l0), b = fx_elem(&F, R->b, R->m, l0);
    glimdd_xel_t t = xel_alloc(l0), one = xel_alloc(l0);

    elem_dirty(&t, F.q);
    xel_mul(&F.Z, &t, &a, &b);
    if (fx_same(&F, "ab", &t, R->ab, R->m, l0)) return 1;
    elem_dirty(&t, F.q);
    xel_inv(&F.Z, &t, &a);
    if (fx_same(&F, "ainv", &t, R->ainv, R->m, l0)) return 1;

    /* The result into an input. */
    xel_copy(&t, &a);
    xel_mul(&F.Z, &t, &t, &b);
    if (fx_same(&F, "ab, into a", &t, R->ab, R->m, l0)) return 1;
    xel_copy(&t, &b);
    xel_mul(&F.Z, &t, &a, &t);
    if (fx_same(&F, "ab, into b", &t, R->ab, R->m, l0)) return 1;
    xel_copy(&t, &a);
    xel_inv(&F.Z, &t, &t);
    if (fx_same(&F, "ainv, into a", &t, R->ainv, R->m, l0)) return 1;

    /* a a^-1 = a^-1 a = 1. */
    xel_mul(&F.Z, &t, &a, &t);
    test_assert(xel_eq(&t, &one));
    xel_inv(&F.Z, &t, &a);
    xel_mul(&F.Z, &t, &t, &a);
    test_assert(xel_eq(&t, &one));
    FRAME_CLOSE(f);
    return 0;
}

static int
fx_conj(const lgf_conj_t *R, uint32_t l0)
{
    fx_t F;
    fx_open(&F, l0 + R->m, R->k, R->q, 2 * (uint32_t)R->q);
    const uint32_t M = glimdd_level_M(l0), q = R->q;
    const uint8_t *d = lgf_u8 + R->d, *want = lgf_u8 + R->psi;
    const glimdd_xmask_t r = fx_to_xmask(R->r, R->m, l0);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *in = dig_alloc(M + 1), *psi = dig_alloc(M + 1);
    for (uint32_t j = 0; j < M; j++) in[j] = d[j];

    test_assert(xel_psi_phi(&F.Z, l0, in, &r, psi) == R->phi);
    for (uint32_t j = 0; j < M; j++) test_assert(psi[j] == want[j]);

    /* On a row: the phase takes Phi on top of what it was. */
    const uint32_t cs[3] = { 0, 1 % q, q - 1 };
    for (uint32_t i = 0; i < 3; i++) {
        in[M] = (glimdd_dig_t)cs[i];
        xel_phi_row(&F.Z, l0, in, &r, psi);
        for (uint32_t j = 0; j < M; j++) test_assert(psi[j] == want[j]);
        test_assert(psi[M] == (cs[i] + R->phi) % q);
    }

    /* Into its input. */
    memcpy(psi, in, (size_t)(M + 1) * sizeof(glimdd_dig_t));
    test_assert(xel_psi_phi(&F.Z, l0, psi, &r, psi) == R->phi);
    for (uint32_t j = 0; j < M; j++) test_assert(psi[j] == want[j]);
    memcpy(psi, in, (size_t)(M + 1) * sizeof(glimdd_dig_t));
    xel_phi_row(&F.Z, l0, psi, &r, psi);
    for (uint32_t j = 0; j < M; j++) test_assert(psi[j] == want[j]);
    test_assert(psi[M] == (q - 1 + R->phi) % q);
    FRAME_CLOSE(f);
    return 0;
}

static int
fx_split(const lgf_split_t *R, uint32_t l0)
{
    fx_t F;
    test_assert(R->P == (R->X ? 2 * R->q : R->q));
    fx_open(&F, l0 + R->m, R->k, R->q, R->P);
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xel_t g = fx_elem(&F, R->g, R->m, l0);
    glimdd_xel_t A = xel_alloc(l0 + 1), gt = xel_alloc(l0 + 1);
    uint32_t xtop = UINT32_MAX;

    elem_dirty(&A, F.q);
    elem_dirty(&gt, F.q);
    xel_split(&g, &xtop, &A, &gt);
    test_assert(xtop == R->xtop);
    if (fx_same(&F, "A", &A, R->A, R->m - 1u, l0 + 1)) return 1;
    if (fx_same(&F, "gt", &gt, R->gt, R->m - 1u, l0 + 1)) return 1;
    test_assert(xel_in_Dk1(&gt));

    /* Reassembled: g = ctl_l(gt) X_l^xtop (I (x) A). */
    glimdd_xel_t ctl = xel_alloc(l0), flip = xel_alloc(l0), lift = xel_alloc(l0), t = xel_alloc(l0);
    elem_dirty(&ctl, F.q);
    xel_ctl(&ctl, &gt);
    if (xtop != 0) glimdd_xmask_flip(&flip.x, l0);
    elem_dirty(&lift, F.q);
    xel_tensor(&lift, &A);
    xel_mul(&F.Z, &t, &ctl, &flip);
    xel_mul(&F.Z, &t, &t, &lift);
    test_assert(xel_eq(&t, &g));
    FRAME_CLOSE(f);
    return 0;
}

static int
fx_apply(const lgf_apply_t *R, uint32_t l0)
{
    fx_t F;
    test_assert(R->P == (R->X ? 2 * R->q : R->q));
    fx_open(&F, l0 + R->m, R->k, R->q, R->P);
    const uint32_t M = glimdd_level_M(l0);
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_xel_t g = fx_elem(&F, R->g, R->m, l0);

    /* The record is a ket: g|y> = w_P^phase |target>. Read the other way round, the bra of
     * <target| must return j = (phase - p) / (P/q) and move the bits to y. */
    const uint32_t pfix = lgf_u8[R->g + 1 + M], ratio = (uint32_t)R->P / R->q;
    const uint32_t delta = ((uint32_t)R->phase + R->P - pfix) % R->P;
    test_assert(delta % ratio == 0);
    const uint32_t want = (delta / ratio) % R->q;

    const glimdd_xmask_t target = fx_to_xmask(R->target, R->m, l0), y = fx_to_xmask(R->y, R->m, l0);
    glimdd_xmask_t x = fx_to_xmask(lgf_u8[R->g], R->m, l0);
    x = glimdd_xmask_xor(&x, &y);
    test_assert(glimdd_xmask_cmp(&x, &target) == 0);

    /* The bits outside Q_l stay, and do not matter: all clear, then all set. */
    for (uint32_t round = 0; round < 2; round++) {
        uint64_t bits[LIMDD_PAULI_WORDS], outside[LIMDD_PAULI_WORDS];
        for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) outside[i] = round == 0 ? 0 : UINT64_MAX;
        for (uint32_t j = 0; j < R->m; j++)
            outside[(l0 + j) / 64] &= ~(UINT64_C(1) << ((l0 + j) % 64));
        for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) bits[i] = outside[i] | target.w[i];
        test_assert(xel_apply_basis(&F.Z, &g, bits) == want);
        for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) test_assert(bits[i] == (outside[i] | y.w[i]));
    }
    FRAME_CLOSE(f);
    return 0;
}

#define L2_LOOP(what, count, recs, fn)                                                       \
    for (uint32_t i = 0; i < (count); i++) {                                                 \
        const uint32_t m = (recs)[i].m;                                                      \
        uint32_t l0[MAX_PLACEMENTS];                                                         \
        const uint32_t np = placements(m, l0, false);                                        \
        for (uint32_t p = 0; p < np; p++) {                                                  \
            if (fn(&(recs)[i], l0[p])) {                                                     \
                fprintf(stderr, what " record %u at placement %u\n", i, l0[p]);              \
                return 1;                                                                    \
            }                                                                                \
            cases++;                                                                         \
        }                                                                                    \
    }

static int
l2_elements(void)
{
    /* The last placement of a record is the top of the session's range. */
    for (uint32_t m = 1; m <= 8; m++) {
        uint32_t top[MAX_PLACEMENTS];
        const uint32_t ntop = placements(m, top, false);
        test_assert(ntop > 0 && top[ntop - 1] + m == TEST_MAX_QUBITS);
    }

    /* Where the width has a word boundary, a placement crosses it: l0 = 62 (design 5.2). */
    if (LIMDD_MAX_QUBITS > 64) {
        uint32_t l0[MAX_PLACEMENTS];
        const uint32_t np = placements(4, l0, false);
        bool crossing = false;
        for (uint32_t p = 0; p < np; p++) crossing = crossing || l0[p] == 62;
        test_assert(crossing);
        const glimdd_xmask_t x = fx_to_xmask(15, 4, 62);
        test_assert(x.w[0] == (UINT64_C(3) << 62) && glimdd_xmask_has(&x, 64) && glimdd_xmask_has(&x, 65));
    }

    uint64_t cases = 0;
    L2_LOOP("mul", LGF_N_MUL, lgf_mul, fx_mul)
    L2_LOOP("conj", LGF_N_CONJ, lgf_conj, fx_conj)
    L2_LOOP("split", LGF_N_SPLIT, lgf_split, fx_split)
    L2_LOOP("apply", LGF_N_APPLY, lgf_apply, fx_apply)
    test_assert(glimdd_scratch_depth() == 0);
    printf("L2 on elements: %d mul, %d conj, %d split, %d apply records, byte for byte, "
           "%" PRIu64 " cases over the placements of up to %d qubits\n",
           LGF_N_MUL, LGF_N_CONJ, LGF_N_SPLIT, LGF_N_APPLY, cases, TEST_MAX_QUBITS);
    return 0;
}

/*
 * L2 on labels, step S6. Every mul, conj, split and apply record again, on labels placed
 * at l0 in {0, n - m}, plus l0 = 62 at W=2 (design 5.2): x and the digits exactly, through
 * fx_to_xmask and the digits' sets, and the scalar through its phase digit (exact on qisq2,
 * within the band on complex). split: lo = A and hi = gt A. apply: the same bra and ket as
 * fx_apply. A session per group, inside a Lace task, for the groups of the design's grid.
 * Then L3 to L7. This is the place for them, and they go in here.
 */
static int
l2_labels(void)
{
    printf("L2 on labels, L3 to L7, L8 on the label algebra: not yet, steps S6 and S8\n");
    return 0;
}

/* --- L2x: an exact monomial oracle -------------------------------------------------- */

/*
 * A monomial matrix with integer phases: g|y> = w_2q^ph[y] |to[y]>, on 2^m basis states,
 * qubit i at bit m-1-i, as the fixtures have it. Nothing here comes from the library but
 * the element it reads: its digits by column, which L1 has checked against the sets.
 */
#define MONO_MAX_QUBITS 8
#define MONO_DIM (UINT32_C(1) << MONO_MAX_QUBITS)
#define MONO_MAX_SETS 255

typedef struct {
    uint32_t dim;
    uint32_t to[MONO_DIM];
    uint32_t ph[MONO_DIM];
} mono_t;

/* The sets of m qubits, arity at most k + 1, in order (15), as fixture masks. */
typedef struct {
    uint32_t M;
    uint32_t mask[MONO_MAX_SETS];
} mono_sets_t;

static void
mono_sets(mono_sets_t *S, uint32_t m, uint32_t k)
{
    S->M = 0;
    for (uint32_t r = k + 1; r >= 1; r--) {
        if (r > m) continue;
        glimdd_set_t a = set_first(0, r);
        do {
            uint32_t mask = 0;
            for (uint32_t i = 0; i < r; i++) mask |= UINT32_C(1) << (m - 1 - a.a[i]);
            S->mask[S->M++] = mask;
        } while (set_next(&a, m));
    }
}

/* The oracle's own sets are the fixtures', where they have them. */
static int
mono_sets_check(void)
{
    for (uint32_t i = 0; i < LGF_N_SETS; i++) {
        const lgf_sets_t *R = &lgf_sets[i];
        mono_sets_t S;
        mono_sets(&S, R->m, R->k);
        test_assert(S.M == R->M);
        for (uint32_t j = 0; j < S.M; j++) test_assert(S.mask[j] == lgf_u8[R->mask + j]);
    }
    return 0;
}

/* The matrix of (p, d, x), given as lanes and a mask: f_d(y) by a zeta transform. */
static void
mono_of_parts(mono_t *g, const mono_sets_t *S, uint32_t q, uint32_t m, uint32_t p, const glimdd_dig_t *d, uint32_t x)
{
    const uint32_t dim = UINT32_C(1) << m;
    uint64_t f[MONO_DIM];
    memset(f, 0, (size_t)dim * sizeof(f[0]));
    for (uint32_t j = 0; j < S->M; j++) f[S->mask[j]] = d[j];
    for (uint32_t i = 0; i < m; i++)
        for (uint32_t y = 0; y < dim; y++)
            if (((y >> i) & 1) != 0) f[y] += f[y ^ (UINT32_C(1) << i)];
    g->dim = dim;
    for (uint32_t y = 0; y < dim; y++) {
        const uint32_t t = y ^ x;
        g->to[y] = t;
        g->ph[y] = (uint32_t)((p + 2 * (f[t] % q)) % (2 * (uint64_t)q));
    }
}

static void
mono_of(mono_t *g, const mono_sets_t *S, uint32_t q, uint32_t m, uint32_t l0, const glimdd_xel_t *e)
{
    mono_of_parts(g, S, q, m, e->p, e->d, fx_from_xmask(&e->x, m, l0));
}

/* c = a b: first b, then a. c may be either. */
static void
mono_mul(mono_t *c, const mono_t *a, const mono_t *b, uint32_t q)
{
    mono_t t;
    t.dim = b->dim;
    for (uint32_t y = 0; y < b->dim; y++) {
        const uint32_t mid = b->to[y];
        t.to[y] = a->to[mid];
        t.ph[y] = (uint32_t)(((uint64_t)a->ph[mid] + b->ph[y]) % (2 * (uint64_t)q));
    }
    *c = t;
}

static void
mono_identity(mono_t *g, uint32_t m)
{
    g->dim = UINT32_C(1) << m;
    for (uint32_t y = 0; y < g->dim; y++) {
        g->to[y] = y;
        g->ph[y] = 0;
    }
}

static bool
mono_eq(const mono_t *a, const mono_t *b)
{
    return a->dim == b->dim && memcmp(a->to, b->to, (size_t)a->dim * sizeof(a->to[0])) == 0 &&
           memcmp(a->ph, b->ph, (size_t)a->dim * sizeof(a->ph[0])) == 0;
}

/* a^n, by squaring. */
static void
mono_pow(mono_t *c, const mono_t *a, uint64_t n, uint32_t q, uint32_t m)
{
    mono_t base = *a;
    mono_identity(c, m);
    for (; n != 0; n >>= 1) {
        if ((n & 1) != 0) mono_mul(c, &base, c, q);
        mono_mul(&base, &base, &base, q);
    }
}

/* One group and placement: the session's tables and the oracle's sets, on m and m+1 qubits. */
typedef struct {
    glimdd_zn_t Z;
    uint32_t m, k, q, l0;
    mono_sets_t S, Sp;
    uint64_t *rng;
    uint64_t checks;
} xc_t;

typedef enum { SHAPE_DENSE, SHAPE_SPARSE, SHAPE_MAX, SHAPE_ZERO, SHAPE_COUNT } xc_shape_t;

/* Digits of a shape. */
static void
xc_digits(const xc_t *C, glimdd_dig_t *d, uint32_t M, xc_shape_t shape)
{
    for (uint32_t j = 0; j < M; j++) {
        switch (shape) {
        case SHAPE_DENSE: d[j] = (glimdd_dig_t)rnd_below(C->rng, C->q); break;
        case SHAPE_SPARSE: d[j] = rnd_below(C->rng, 8) == 0 ? (glimdd_dig_t)rnd_below(C->rng, C->q) : 0; break;
        case SHAPE_MAX: d[j] = (glimdd_dig_t)(C->q - 1); break;
        default: d[j] = 0; break;
        }
    }
}

/* A random element on the m qubits from l0 on, at level <level>. */
static void
xc_random(const xc_t *C, glimdd_xel_t *e, uint32_t m, xc_shape_t shape, bool diagonal)
{
    xc_digits(C, e->d, glimdd_level_M(e->level), shape);
    e->p = (uint32_t)rnd_below(C->rng, 2 * (uint64_t)C->q);
    const uint32_t mask = diagonal ? 0 : shape == SHAPE_MAX ? (UINT32_C(1) << m) - 1 : (uint32_t)rnd_below(C->rng, UINT64_C(1) << m);
    e->x = fx_to_xmask(mask, m, e->level);
}

/* The same lanes, each plus some multiple of q that still fits: a row is read modulo q. */
static void
xc_lanes_above(const xc_t *C, glimdd_dig_t *high, const glimdd_dig_t *row, uint32_t n)
{
    for (uint32_t j = 0; j < n; j++) {
        const uint64_t room = (UINT16_MAX - (uint32_t)row[j]) / C->q;
        high[j] = (glimdd_dig_t)(row[j] + C->q * rnd_below(C->rng, room + 1));
    }
}

/* The helpers that the checks below lean on. */
static int
xc_basics(xc_t *C)
{
    const uint32_t m = C->m, q = C->q, l0 = C->l0, M = glimdd_level_M(l0);
    const glimdd_frame_t f = glimdd_scratch_open();
    /* A new element is the identity, on whatever the frame's memory held. */
    glimdd_xel_t a = xel_alloc(l0), t = xel_alloc(l0), up = xel_alloc(l0 - 1);
    test_assert(a.level == l0 && a.p == 0 && glimdd_xmask_is_zero(&a.x));
    for (uint32_t j = 0; j < M; j++) test_assert(a.d[j] == 0);
    test_assert(xel_eq(&a, &t));
    /* The identities of two levels are not one element. */
    test_assert(!xel_eq(&up, &a));

    xc_random(C, &a, m, SHAPE_DENSE, false);
    xel_copy(&t, &a);
    test_assert(t.p == a.p && glimdd_xmask_cmp(&t.x, &a.x) == 0);
    test_assert(memcmp(t.d, a.d, (size_t)M * sizeof(glimdd_dig_t)) == 0);
    test_assert(xel_eq(&t, &a));
    xel_copy(&t, &t);
    test_assert(xel_eq(&t, &a));

    /* A difference in any one part is a difference. */
    t.p = (t.p + 1) % (2 * q);
    test_assert(!xel_eq(&t, &a));
    t.p = a.p;
    glimdd_xmask_flip(&t.x, l0 + m - 1);
    test_assert(!xel_eq(&t, &a));
    t.x = a.x;
    if (q > 1 && M > 0) {
        const uint32_t j = (uint32_t)rnd_below(C->rng, M);
        t.d[j] = (glimdd_dig_t)((t.d[j] + 1) % q);
        test_assert(!xel_eq(&t, &a));
        xel_copy(&t, &a);
    }
    test_assert(xel_eq(&t, &a));

    xel_set_identity(&t);
    test_assert(t.p == 0 && glimdd_xmask_is_zero(&t.x));
    for (uint32_t j = 0; j < M; j++) test_assert(t.d[j] == 0);
    C->checks += 1;
    FRAME_CLOSE(f);
    return 0;
}

/* The group law and the conjugation, on the matrices. */
static int
xc_law(xc_t *C, xc_shape_t sa, xc_shape_t sb)
{
    const uint32_t m = C->m, q = C->q, l0 = C->l0, M = glimdd_level_M(l0);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t a = xel_alloc(l0), b = xel_alloc(l0), t = xel_alloc(l0);
    mono_t ma, mb, mt, mw, mr;
    xc_random(C, &a, m, sa, false);
    xc_random(C, &b, m, sb, false);
    mono_of(&ma, &C->S, q, m, l0, &a);
    mono_of(&mb, &C->S, q, m, l0, &b);

    /* mul */
    xel_mul(&C->Z, &t, &a, &b);
    mono_of(&mt, &C->S, q, m, l0, &t);
    mono_mul(&mw, &ma, &mb, q);
    test_assert(mono_eq(&mt, &mw));

    /* inv */
    xel_inv(&C->Z, &t, &a);
    mono_of(&mt, &C->S, q, m, l0, &t);
    mono_mul(&mw, &mt, &ma, q);
    mono_identity(&mt, m);
    test_assert(mono_eq(&mw, &mt));

    /* X^r D(d) X^r = w_q^Phi D(Psi), r = b's X-part; the identical thing on a row. */
    glimdd_dig_t *row = dig_alloc(M + 1), *out = dig_alloc(M + 1);
    xc_digits(C, row, M, sa);
    row[M] = (glimdd_dig_t)rnd_below(C->rng, q);
    const uint32_t r = fx_from_xmask(&b.x, m, l0);
    glimdd_dig_t *none = dig_alloc(M);
    memset(none, 0, (size_t)M * sizeof(glimdd_dig_t));
    mono_of_parts(&mr, &C->S, q, m, 0, none, r);
    const uint32_t phi = xel_psi_phi(&C->Z, l0, row, &b.x, out);
    mono_of_parts(&mt, &C->S, q, m, 2 * phi, out, 0);
    mono_of_parts(&mw, &C->S, q, m, 0, row, 0);
    mono_mul(&mw, &mr, &mw, q);
    mono_mul(&mw, &mw, &mr, q);
    test_assert(mono_eq(&mt, &mw));
    /* lem:conj (iii): on a top set Psi is chi_a(r) d_a, and chi is the parity. */
    for (uint32_t j = 0; j < M; j++) {
        const uint32_t bit = popcnt_uint64(C->S.mask[j] & r) & 1;
        test_assert(xel_chibit(l0, j, &b.x) == bit);
        test_assert(xel_chi(l0, j, &b.x) == (bit != 0 ? -1 : 1));
        if (j < glimdd_level_T(l0)) test_assert(out[j] == (bit != 0 ? (q - row[j]) % q : row[j]));
    }

    /* phi_x on the row: as an element (2c, d, 0). */
    xel_phi_row(&C->Z, l0, row, &b.x, out);
    mono_of_parts(&mt, &C->S, q, m, 2 * (uint32_t)out[M], out, 0);
    mono_of_parts(&mw, &C->S, q, m, 2 * (uint32_t)row[M], row, 0);
    mono_mul(&mw, &mr, &mw, q);
    mono_mul(&mw, &mw, &mr, q);
    test_assert(mono_eq(&mt, &mw));
    /* And phi_x is an involution. */
    xel_phi_row(&C->Z, l0, out, &b.x, out);
    test_assert(memcmp(out, row, (size_t)(M + 1) * sizeof(glimdd_dig_t)) == 0);

    /* Lanes above q read modulo q, wherever a row or a digit vector comes in. */
    glimdd_dig_t *high = dig_alloc(M + 1), *res = dig_alloc(M + 1);
    xc_lanes_above(C, high, row, M + 1);
    test_assert(xel_psi_phi(&C->Z, l0, high, &b.x, out) == phi);
    test_assert(xel_psi_phi(&C->Z, l0, row, &b.x, res) == phi);
    test_assert(memcmp(out, res, (size_t)M * sizeof(glimdd_dig_t)) == 0);
    xel_phi_row(&C->Z, l0, high, &b.x, out);
    xel_phi_row(&C->Z, l0, row, &b.x, res);
    test_assert(memcmp(out, res, (size_t)(M + 1) * sizeof(glimdd_dig_t)) == 0);
    xel_row_elem(&C->Z, high, &t);
    test_assert(t.p == 2 * (uint32_t)row[M] && memcmp(t.d, row, (size_t)M * sizeof(glimdd_dig_t)) == 0);

    /* The bra on every basis state: <b| g = w_2q^p w_q^j <b ^ x|, so g|b ^ x> = ... |b>,
     * whatever the bits outside the placement hold; those stay. */
    const glimdd_xmask_t placed = fx_to_xmask((UINT32_C(1) << m) - 1, m, l0);
    for (uint32_t bra = 0; bra < (UINT32_C(1) << m); bra++) {
        const glimdd_xmask_t in = fx_to_xmask(bra, m, l0);
        uint64_t bits[LIMDD_PAULI_WORDS], want[LIMDD_PAULI_WORDS];
        for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) {
            bits[i] = in.w[i] | (rnd(C->rng) & ~placed.w[i]);
            want[i] = bits[i] ^ a.x.w[i];
        }
        const uint32_t j = xel_apply_basis(&C->Z, &a, bits);
        const uint32_t ket = bra ^ fx_from_xmask(&a.x, m, l0);
        test_assert(ma.to[ket] == bra);
        test_assert(ma.ph[ket] == (a.p + 2 * (uint64_t)j) % (2 * (uint64_t)q));
        test_assert(j < q);
        test_assert(memcmp(bits, want, sizeof(bits)) == 0);
    }
    C->checks += 5;
    FRAME_CLOSE(f);
    return 0;
}

/* Powers and products. */
static int
xc_powers(xc_t *C, xc_shape_t shape)
{
    const uint32_t m = C->m, q = C->q, l0 = C->l0, M = glimdd_level_M(l0);
    const uint64_t q2 = 2 * (uint64_t)q;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t a = xel_alloc(l0), t = xel_alloc(l0);
    mono_t ma, mt, mw;
    xc_random(C, &a, m, shape, true);
    mono_of(&ma, &C->S, q, m, l0, &a);

    const uint64_t rnd_n = rnd(C->rng) & UINT32_MAX;
    const uint64_t ns[] = { 0, 1, 2, 3, 5, q2 - 1, q2, q2 + 1, UINT32_MAX, rnd_n };
    for (size_t i = 0; i < sizeof(ns) / sizeof(ns[0]); i++) {
        elem_dirty(&t, q);
        xel_dpow(&C->Z, &t, &a, (uint32_t)ns[i]);
        test_assert(glimdd_xmask_is_zero(&t.x));
        mono_of(&mt, &C->S, q, m, l0, &t);
        mono_pow(&mw, &ma, ns[i], q, m);
        test_assert(mono_eq(&mt, &mw));
        /* Into its input. */
        xel_copy(&t, &a);
        xel_dpow(&C->Z, &t, &t, (uint32_t)ns[i]);
        mono_of(&mt, &C->S, q, m, l0, &t);
        test_assert(mono_eq(&mt, &mw));
    }

    /* Products of 0 to 3 elements, the result also into one of them. */
    glimdd_xel_t elems[3] = { xel_alloc(l0), xel_alloc(l0), xel_alloc(l0) };
    for (uint32_t i = 0; i < 3; i++) xc_random(C, &elems[i], m, shape, false);
    mono_identity(&mw, m);
    for (uint32_t count = 0; count <= 3; count++) {
        xel_prod(&C->Z, &t, elems, count);
        mono_of(&mt, &C->S, q, m, l0, &t);
        test_assert(mono_eq(&mt, &mw));
        if (count == 3) break;
        mono_of(&ma, &C->S, q, m, l0, &elems[count]);
        mono_mul(&mw, &mw, &ma, q);
    }
    glimdd_xel_t saved = xel_alloc(l0);
    xel_copy(&saved, &elems[1]);
    xel_prod(&C->Z, &elems[1], elems, 3);
    mono_of(&mt, &C->S, q, m, l0, &elems[1]);
    test_assert(mono_eq(&mt, &mw));
    xel_copy(&elems[1], &saved);

    /* Rows and D_{k-1}. */
    glimdd_dig_t *row = dig_alloc(M + 1), *back = dig_alloc(M + 1);
    xc_digits(C, row, M + 1, shape);
    elem_dirty(&t, q);
    xel_row_elem(&C->Z, row, &t);
    test_assert(t.p == 2 * (uint32_t)row[M] && glimdd_xmask_is_zero(&t.x));
    test_assert(memcmp(t.d, row, (size_t)M * sizeof(glimdd_dig_t)) == 0);
    xel_elem_row(&t, back);
    test_assert(memcmp(back, row, (size_t)(M + 1) * sizeof(glimdd_dig_t)) == 0);

    /* The view of pi_top, and who is in D_{k-1}. */
    const uint32_t T = glimdd_level_T(l0);
    test_assert(xel_ptop(&t) == t.d);
    bool has_top = false;
    for (uint32_t j = 0; j < T; j++) has_top = has_top || t.d[j] != 0;
    test_assert(xel_in_Dk1(&t) == !has_top);
    for (uint32_t j = 0; j < T; j++) t.d[j] = 0;
    test_assert(xel_in_Dk1(&t));
    t.p ^= 1;
    test_assert(!xel_in_Dk1(&t));
    t.p ^= 1;
    glimdd_xmask_flip(&t.x, l0);
    test_assert(!xel_in_Dk1(&t));
    glimdd_xmask_flip(&t.x, l0);
    if (T > 0 && q > 1) {
        t.d[rnd_below(C->rng, T)] = 1;
        test_assert(!xel_in_Dk1(&t));
    }
    C->checks += 4;
    FRAME_CLOSE(f);
    return 0;
}

/* The node maps: I (x) e and ctl_l(g), and the split, from level l0 to level l0 - 1. */
static int
xc_nodes(xc_t *C, xc_shape_t shape)
{
    const uint32_t m = C->m, q = C->q, l0 = C->l0, lp = l0 - 1, M = glimdd_level_M(l0), Mp = glimdd_level_M(lp);
    const uint32_t half = UINT32_C(1) << m, T = glimdd_level_T(l0);
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t e = xel_alloc(l0), g = xel_alloc(l0), t = xel_alloc(lp), s = xel_alloc(lp);
    mono_t me, mt, mw, mg;

    /* I (x) e. */
    xc_random(C, &e, m, shape, false);
    elem_dirty(&t, q);
    xel_tensor(&t, &e);
    mono_of(&me, &C->S, q, m, l0, &e);
    mono_of(&mt, &C->Sp, q, m + 1, lp, &t);
    mw.dim = 2 * half;
    for (uint32_t y = 0; y < half; y++) {
        mw.to[y] = me.to[y];
        mw.ph[y] = me.ph[y];
        mw.to[half + y] = half + me.to[y];
        mw.ph[half + y] = me.ph[y];
    }
    test_assert(mono_eq(&mt, &mw));

    /* ctl_l(g), for g in D_{k-1}: g on the part where qubit l is 1, the identity on the other. */
    xc_random(C, &g, m, shape, true);
    g.p &= ~UINT32_C(1);
    for (uint32_t j = 0; j < T; j++) g.d[j] = 0;
    test_assert(xel_in_Dk1(&g));
    elem_dirty(&t, q);
    xel_ctl(&t, &g);
    test_assert(t.p == 0 && glimdd_xmask_is_zero(&t.x));
    mono_of(&mg, &C->S, q, m, l0, &g);
    mono_of(&mt, &C->Sp, q, m + 1, lp, &t);
    mw.dim = 2 * half;
    for (uint32_t y = 0; y < half; y++) {
        mw.to[y] = y;
        mw.ph[y] = 0;
        mw.to[half + y] = half + mg.to[y];
        mw.ph[half + y] = mg.ph[y];
    }
    test_assert(mono_eq(&mt, &mw));

    /* The node row of ctl_l(g) (I (x) u), for a diagonal u: the row of the product. */
    glimdd_xel_t u = xel_alloc(l0), lift = xel_alloc(lp);
    xc_random(C, &u, m, shape, true);
    u.p &= ~UINT32_C(1);
    glimdd_dig_t *ru = dig_alloc(M + 1), *rg = dig_alloc(M + 1), *rn = dig_alloc(Mp + 1), *rw = dig_alloc(Mp + 1);
    xel_elem_row(&u, ru);
    xel_elem_row(&g, rg);
    xel_node_row(&C->Z, lp, ru, rg, rn);
    xel_tensor(&lift, &u);
    xel_mul(&C->Z, &s, &t, &lift);
    xel_elem_row(&s, rw);
    test_assert(memcmp(rn, rw, (size_t)(Mp + 1) * sizeof(glimdd_dig_t)) == 0);
    /* Lanes above q read modulo q. A row's top digits stay 0 in g, whose asserts read them so. */
    glimdd_dig_t *hu = dig_alloc(M + 1), *hg = dig_alloc(M + 1);
    xc_lanes_above(C, hu, ru, M + 1);
    xc_lanes_above(C, hg, rg, M + 1);
    xel_node_row(&C->Z, lp, hu, hg, rn);
    test_assert(memcmp(rn, rw, (size_t)(Mp + 1) * sizeof(glimdd_dig_t)) == 0);

    /* The split of g at the parent's level, on every basis state. */
    glimdd_xel_t A = xel_alloc(l0), gt = xel_alloc(l0);
    xc_random(C, &s, m + 1, shape, false);
    uint32_t xtop = 2;
    elem_dirty(&A, q);
    elem_dirty(&gt, q);
    xel_split(&s, &xtop, &A, &gt);
    test_assert(xtop == (glimdd_xmask_has(&s.x, lp) ? 1 : 0));
    test_assert(xel_in_Dk1(&gt));
    mono_of(&mg, &C->Sp, q, m + 1, lp, &s);
    mono_of(&me, &C->S, q, m, l0, &A);
    mono_of(&mt, &C->S, q, m, l0, &gt);
    mono_mul(&mt, &mt, &me, q);     /* gt A */
    mw.dim = 2 * half;
    for (uint32_t y = 0; y < half; y++) {
        /* xtop = 0: |0, y> goes to |0> A|y> and |1, y> to |1> gt A|y>; xtop = 1 swaps the two inputs. */
        const uint32_t in0 = xtop == 0 ? y : half + y, in1 = xtop == 0 ? half + y : y;
        mw.to[in0] = me.to[y];
        mw.ph[in0] = me.ph[y];
        mw.to[in1] = half + mt.to[y];
        mw.ph[in1] = mt.ph[y];
    }
    test_assert(mono_eq(&mg, &mw));
    C->checks += 4;
    FRAME_CLOSE(f);
    return 0;
}

static const uint32_t xc_qs[] = { 1, 2, 3, 4, 6, 8, 9, 12, 16, 49152, 65521, 65535, 65536 };

static int
l2x_monomial(void)
{
    if (mono_sets_check()) return 1;
    uint64_t rng = test_seed ^ UINT64_C(0x6d6f6e6f);
    uint64_t checks = 0, cases = 0;
    for (uint32_t m = 1; m < MONO_MAX_QUBITS; m++) {
        for (uint32_t k = 0; k <= m && k < GLIMDD_SET_MAX; k++) {
            uint32_t l0[MAX_PLACEMENTS];
            const uint32_t np = placements(m, l0, true);
            for (uint32_t p = 0; p < np; p++) {
                /* Near n = 128 the session's own limit on k comes first. */
                if (own_M0(l0[p] + m, k) >= (UINT64_C(1) << 31)) continue;
                for (size_t iq = 0; iq < sizeof(xc_qs) / sizeof(xc_qs[0]); iq++) {
                    xc_t C;
                    C.m = m;
                    C.k = k;
                    C.q = xc_qs[iq];
                    C.l0 = l0[p];
                    C.rng = &rng;
                    C.checks = 0;
                    zn_init(&C.Z, C.q);
                    codec(l0[p] + m, k);
                    mono_sets(&C.S, m, k);
                    mono_sets(&C.Sp, m + 1, k);
                    test_assert(glimdd_level_M(C.l0) == C.S.M && glimdd_level_M(C.l0 - 1) == C.Sp.M);
                    for (uint32_t round = 0; round < test_scale; round++) {
                        const int bad = xc_basics(&C) || xc_law(&C, SHAPE_DENSE, SHAPE_DENSE) || xc_law(&C, SHAPE_SPARSE, SHAPE_MAX) ||
                                        xc_law(&C, SHAPE_MAX, SHAPE_ZERO) || xc_powers(&C, SHAPE_DENSE) ||
                                        xc_powers(&C, SHAPE_MAX) || xc_nodes(&C, SHAPE_DENSE) ||
                                        xc_nodes(&C, SHAPE_SPARSE) || xc_nodes(&C, SHAPE_MAX);
                        if (bad) {
                            fprintf(stderr, "m = %u, k = %u, q = %u, placement %u\n", m, k, C.q, C.l0);
                            return 1;
                        }
                        test_assert(glimdd_scratch_depth() == 0);
                    }
                    checks += C.checks;
                    cases++;
                }
            }
        }
    }
    printf("L2x monomials: %" PRIu64 " groups and placements, m < %d, %" PRIu64 " sets of checks\n", cases,
           MONO_MAX_QUBITS, checks);
    return 0;
}

/* --- L2x: elements of thousands of digits --------------------------------------------- */

/* The expected Psi of a single digit v on a set: each b inside a cap r gives (a - r) u b. */
static int
large_single_digit(const glimdd_zn_t *Z, uint64_t *rng, uint32_t n, uint32_t k, uint32_t l)
{
    const uint32_t M = glimdd_level_M(l), q = Z->N;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_dig_t *d = dig_alloc(M), *psi = dig_alloc(M), *want = dig_alloc(M);
    memset(d, 0, (size_t)M * sizeof(glimdd_dig_t));
    memset(want, 0, (size_t)M * sizeof(glimdd_dig_t));

    const uint32_t r = 1 + (uint32_t)rnd_below(rng, k + 1 < n - l ? k + 1 : n - l);
    const glimdd_set_t a = set_random(rng, r, l, n);
    const uint32_t v = 1 + (uint32_t)rnd_below(rng, q - 1);
    d[glimdd_set_col(l, &a)] = (glimdd_dig_t)v;

    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    for (uint32_t j = l; j < n; j++)
        if (rnd_below(rng, 2) != 0) glimdd_xmask_flip(&x, j);

    uint32_t phi = 0;
    for (uint32_t bits = 0; bits < (UINT32_C(1) << r); bits++) {
        /* bits picks members of a; those outside x all stay, those inside x are b. */
        glimdd_set_t c;
        memset(&c, 0, sizeof(c));
        bool valid = true;
        uint32_t sign = 0;
        for (uint32_t i = 0; i < r; i++) {
            const bool in_x = glimdd_xmask_has(&x, a.a[i]), pick = ((bits >> i) & 1) != 0;
            if (!in_x && !pick) valid = false;
            if (pick) c.a[c.r++] = a.a[i];
            if (in_x && pick) sign ^= 1;
        }
        if (!valid) continue;
        if (c.r == 0) {
            phi = (phi + v) % q;
            continue;
        }
        const uint32_t col = glimdd_set_col(l, &c);
        want[col] = (glimdd_dig_t)((want[col] + (sign != 0 ? q - v : v)) % q);
    }
    test_assert(xel_psi_phi(Z, l, d, &x, psi) == phi);
    test_assert(memcmp(psi, want, (size_t)M * sizeof(glimdd_dig_t)) == 0);
    FRAME_CLOSE(f);
    return 0;
}

/* The law where no matrix fits: associativity, inverses, and the split reassembled. */
static int
large_algebra(const glimdd_zn_t *Z, uint64_t *rng, uint32_t n, uint32_t l)
{
    const uint32_t M = glimdd_level_M(l), q = Z->N;
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_xel_t e[3] = { xel_alloc(l), xel_alloc(l), xel_alloc(l) };
    glimdd_xel_t t = xel_alloc(l), u = xel_alloc(l), one = xel_alloc(l);
    for (uint32_t i = 0; i < 3; i++) {
        e[i].p = (uint32_t)rnd_below(rng, 2 * (uint64_t)q);
        for (uint32_t j = 0; j < M; j++) e[i].d[j] = (glimdd_dig_t)rnd_below(rng, q);
        for (uint32_t j = l; j < n; j++)
            if (rnd_below(rng, 2) != 0) glimdd_xmask_flip(&e[i].x, j);
    }
    xel_mul(Z, &t, &e[0], &e[1]);
    xel_mul(Z, &t, &t, &e[2]);
    xel_mul(Z, &u, &e[1], &e[2]);
    xel_mul(Z, &u, &e[0], &u);
    test_assert(xel_eq(&t, &u));
    xel_prod(Z, &u, e, 3);
    test_assert(xel_eq(&t, &u));
    xel_inv(Z, &u, &t);
    xel_mul(Z, &u, &u, &t);
    test_assert(xel_eq(&u, &one));

    glimdd_xel_t A = xel_alloc(l + 1), gt = xel_alloc(l + 1);
    glimdd_xel_t ctl = xel_alloc(l), lift = xel_alloc(l), flip = xel_alloc(l);
    uint32_t xtop = 2;
    xel_split(&t, &xtop, &A, &gt);
    test_assert(xel_in_Dk1(&gt));
    xel_ctl(&ctl, &gt);
    xel_tensor(&lift, &A);
    if (xtop != 0) glimdd_xmask_flip(&flip.x, l);
    xel_mul(Z, &u, &ctl, &flip);
    xel_mul(Z, &u, &u, &lift);
    test_assert(xel_eq(&u, &t));
    FRAME_CLOSE(f);
    return 0;
}

/*
 * A bra whose digit sum passes 2^32, with a q that does not divide 2^32: only a sum in 64
 * bits keeps its residue. 102090 digits of 65534 at n = 40, k = 3.
 */
static int
large_apply_sum(void)
{
    static const uint32_t qs[] = { 65535, 65521 };
    codec(40, 3);
    const uint32_t M = glimdd_level_M(0);
    for (size_t i = 0; i < sizeof(qs) / sizeof(qs[0]); i++) {
        glimdd_zn_t Z;
        zn_init(&Z, qs[i]);
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_xel_t e = xel_alloc(0);
        for (uint32_t j = 0; j < M; j++) e.d[j] = (glimdd_dig_t)(qs[i] - 1);
        uint64_t bits[LIMDD_PAULI_WORDS];
        memset(bits, 0, sizeof(bits));
        bits[0] = (UINT64_C(1) << 40) - 1;
        const uint64_t sum = (uint64_t)M * (qs[i] - 1);
        test_assert(sum >> 32 != 0);
        test_assert(xel_apply_basis(&Z, &e, bits) == sum % qs[i]);
        FRAME_CLOSE(f);
    }
    return 0;
}

static int
l2x_large(void)
{
    static const struct { uint32_t n, k; } sizes[] = { { 44, 1 }, { 64, 1 }, { 20, 3 }, { 16, 5 }, { 128, 1 }, { 70, 2 } };
    static const uint32_t qs[] = { 2, 8, 12, 65536, 65535 };
    uint64_t rng = test_seed ^ UINT64_C(0x6c617267);
    uint32_t count = 0, most = 0;
    for (size_t i = 0; i < sizeof(sizes) / sizeof(sizes[0]); i++) {
        const uint32_t n = sizes[i].n, k = sizes[i].k;
        if (n > TEST_MAX_QUBITS) continue;
        codec(n, k);
        if (glimdd_level_M(0) > most) most = glimdd_level_M(0);
        for (size_t iq = 0; iq < sizeof(qs) / sizeof(qs[0]); iq++) {
            glimdd_zn_t Z;
            zn_init(&Z, qs[iq]);
            for (uint32_t round = 0; round < 2 * test_scale; round++) {
                const uint32_t levels[] = { 0, 1, n / 2, n - 2 };
                for (uint32_t il = 0; il < 4; il++) {
                    if (large_algebra(&Z, &rng, n, levels[il])) return 1;
                    if (large_single_digit(&Z, &rng, n, k, levels[il])) return 1;
                    count++;
                }
            }
        }
    }
    if (large_apply_sum()) return 1;
    test_assert(glimdd_scratch_depth() == 0);
    printf("L2x large: %u cases, up to %u digits\n", count, most);
    return 0;
}

/* --- L2x: X-parts ---------------------------------------------------------------------- */

static int
l2x_xmask(void)
{
    uint64_t rng = test_seed ^ UINT64_C(0x786d736b);
    uint32_t l0[MAX_PLACEMENTS];
    for (uint32_t m = 1; m <= 30; m++) {
        const uint32_t np = placements(m, l0, false);
        for (uint32_t p = 0; p < np; p++) {
            const uint32_t limit = UINT32_C(1) << m;
            for (uint32_t i = 0; i < 200 * test_scale; i++) {
                /* The fixtures' X-parts are integers, qubit 0 the most significant bit: their
                 * order is the note's order on X-parts, top-most qubit first. */
                const uint32_t a = (uint32_t)rnd_below(&rng, limit);
                uint32_t b = (uint32_t)rnd_below(&rng, limit);
                if (i % 2 == 0) b = a ^ (UINT32_C(1) << rnd_below(&rng, m));
                if (i % 16 == 0) b = a;
                const glimdd_xmask_t xa = fx_to_xmask(a, m, l0[p]), xb = fx_to_xmask(b, m, l0[p]);
                test_assert(glimdd_xmask_cmp(&xa, &xb) == sign_of(a, b));
                const glimdd_xmask_t xx = glimdd_xmask_xor(&xa, &xb);
                test_assert(fx_from_xmask(&xx, m, l0[p]) == (a ^ b));
                test_assert(glimdd_xmask_is_zero(&xx) == (a == b));
                test_assert(fx_from_xmask(&xa, m, l0[p]) == a);
                /* The leading bit: the most significant set bit of the integer. */
                uint32_t lead = UINT32_MAX;
                if (a != 0) lead = l0[p] + (m - 1 - (31 - (uint32_t)clz_uint32(a)));
                test_assert(glimdd_xmask_lead(&xa) == lead);
                for (uint32_t j = 0; j < m; j++)
                    test_assert(glimdd_xmask_has(&xa, l0[p] + j) == (((a >> (m - 1 - j)) & 1) != 0));
            }
        }
    }
    /* The layout itself, in the words: qubit j at bit j % 64 of word j / 64. */
    glimdd_xmask_t raw;
    memset(&raw, 0, sizeof(raw));
    glimdd_xmask_flip(&raw, 3);
    test_assert(raw.w[0] == 8 && glimdd_xmask_has(&raw, 3) && !glimdd_xmask_has(&raw, 60));
    glimdd_xmask_flip(&raw, 63);
    test_assert(raw.w[0] == (UINT64_C(8) | (UINT64_C(1) << 63)));
    test_assert(glimdd_xmask_lead(&raw) == 3);
    glimdd_xmask_flip(&raw, 3);
    glimdd_xmask_flip(&raw, 63);
    test_assert(raw.w[0] == 0 && glimdd_xmask_is_zero(&raw) && glimdd_xmask_lead(&raw) == UINT32_MAX);

    /* Across a word: the lower word decides first. */
#if LIMDD_PAULI_WORDS >= 2
    glimdd_xmask_t hi, lo;
    memset(&hi, 0, sizeof(hi));
    memset(&lo, 0, sizeof(lo));
    glimdd_xmask_flip(&lo, 63);
    glimdd_xmask_flip(&hi, 64);
    test_assert(glimdd_xmask_lead(&lo) == 63 && glimdd_xmask_lead(&hi) == 64);
    test_assert(glimdd_xmask_cmp(&lo, &hi) == 1 && glimdd_xmask_cmp(&hi, &lo) == -1);
    test_assert(lo.w[0] == (UINT64_C(1) << 63) && hi.w[1] == 1);
#endif
    printf("L2x X-parts: against integers at every placement\n");
    return 0;
}

/* --- Sessions ------------------------------------------------------------------------- */

/*
 * One session of a group, from Lace's start to its stop, as limdd_nodes_init_with asks; fn,
 * if any, runs inside it, on the worker that runs the session's task. The grid of design 5.2
 * and every table's size come in through this.
 */
typedef struct session session_t;

struct session {
    uint32_t n, k, q;
    bool x;
    int backend;        /* COMP_HASHMAP or QISQ2_MAP */
    unsigned workers;
    size_t nodes, body, lim, stab, weights;
    int (*fn)(const session_t *);
    size_t wide_n;      /* if not 0, the qubits init is told, where they do not fit n */
    double tol;         /* the weight table's tolerance; negative for its default */
    bool huge;          /* tables of virtual memory: nothing may walk their bitmaps, so no table counts */
    uint32_t mode;      /* for fn */
    uint64_t seed;      /* for fn */
};

static session_t
session_of(uint32_t n, uint32_t k, uint32_t q, bool x, int backend, int (*fn)(const session_t *))
{
    session_t S;
    memset(&S, 0, sizeof(S));
    S.n = n;
    S.k = k;
    S.q = q;
    S.x = x;
    S.backend = backend;
    S.workers = 1;
    S.nodes = (size_t)1 << 14;
    S.body = (size_t)1 << 16;
    S.lim = (size_t)1 << 14;
    S.stab = (size_t)1 << 14;
    S.weights = (size_t)1 << 14;
    S.tol = -1.0;
    S.fn = fn;
    S.seed = test_seed;
    return S;
}

/* All of the session's record is zero between sessions: "clear the static state", design 4.2. */
static const glimdd_session_t no_session = { .body = NULL };

TASK_1(int, session_task, const session_t *, S)
{
    test_assert(memcmp(&glimdd_session, &no_session, sizeof(no_session)) == 0);
    const limdd_group_spec_t spec = { .k = S->k, .q = S->q, .x = S->x };
    const limdd_group_t *const g = glimdd_group(spec);
    limdd_nodes_init_with(g, S->wide_n != 0 ? S->wide_n : S->n, S->nodes, S->body, S->lim, S->stab);
    test_assert(limdd_group == g);
    test_assert(strcmp(g->name, "glimdd") == 0);
    const int rc = S->fn == NULL ? 0 : S->fn(S);
    test_assert(glimdd_scratch_depth() == 0);
    limdd_nodes_quit();
    /* What the session's quit leaves behind (design 4.2). */
    test_assert(limdd_group == &limdd_group_pauli);
    test_assert(LIMDD_LIM_IDENTITY == 0 && LIMDD_LIM_ZERO == 0);
    test_assert(memcmp(&glimdd_session, &no_session, sizeof(no_session)) == 0);
    return rc;
}

static int
session_run(const session_t *S)
{
    lace_start(S->workers, 0);
    sylvan_set_sizes(1LL << 14, 1LL << 14, 1LL << 14, 1LL << 14);
    sylvan_init_package();
    qsylvan_init_simulator(S->weights, S->weights, S->tol, S->backend, NORM_LOW);
    const int rc = RUN(session_task, S);
    sylvan_quit();
    lace_stop();
    /* The session's quit took the codec's tables with it. */
    codec_n = UINT32_MAX;
    return rc;
}

/* The grid of design 5.2. */
static const uint32_t grid_q[] = { 1, 2, 3, 4, 6, 8 };

#define GRID_K 3

static const char *
backend_name(int backend)
{
    return backend == QISQ2_MAP ? "qisq2" : "complex";
}

/*
 * What the Debug build's counters say an operation costs, design 2.4 and D33: reset, the
 * operation, then the exact numbers. In other builds the counters do not exist.
 */
#ifndef NDEBUG
#define COUNT_OPEN() glimdd_count_reset()
#define COUNT_IS(lookups, reads)                                                             \
    do {                                                                                     \
        const uint64_t count_l_ = (lookups), count_r_ = (reads);                             \
        if (glimdd_count_lookups() != count_l_ || glimdd_count_reads() != count_r_) {        \
            fprintf(stderr, "wanted %" PRIu64 " body lookups and %" PRIu64 " cell reads, "   \
                            "counted %" PRIu64 " and %" PRIu64 "\n", count_l_, count_r_,     \
                    glimdd_count_lookups(), glimdd_count_reads());                           \
        }                                                                                    \
        test_assert(glimdd_count_lookups() == count_l_ && glimdd_count_reads() == count_r_); \
        count_checks++;                                                                      \
    } while (0)
static uint64_t count_checks = 0;
#else
#define COUNT_OPEN() ((void)0)
#define COUNT_IS(lookups, reads)                                                             \
    do {                                                                                     \
        (void)(lookups);                                                                     \
        (void)(reads);                                                                       \
    } while (0)
#endif

/* --- Group parts, as the test makes them ------------------------------------------------ */

/* (x, d) on Q_level, as a test made it: the digits in no order, with nothing of the body's. */
typedef struct {
    uint32_t level;
    glimdd_xmask_t x;
    uint32_t nd;
    glimdd_set_t *set;
    glimdd_dig_t *dig;
    uint64_t *key;      /* the skey of each */
} part_t;

static part_t
part_alloc(uint32_t level, uint32_t cap)
{
    part_t P;
    memset(&P, 0, sizeof(P));
    P.level = level;
    P.set = (glimdd_set_t *)glimdd_scratch_alloc((size_t)cap * sizeof(glimdd_set_t));
    P.dig = dig_alloc(cap);
    P.key = (uint64_t *)glimdd_scratch_alloc((size_t)cap * sizeof(uint64_t));
    return P;
}

static void
part_add(part_t *P, const glimdd_set_t *a, uint32_t digit)
{
    P->set[P->nd] = *a;
    P->dig[P->nd] = (glimdd_dig_t)digit;
    P->key[P->nd] = glimdd_set_skey(a);
    P->nd++;
}

/* The nonzero words of an X-part. */
static uint32_t
x_words(const glimdd_xmask_t *x)
{
    uint32_t c = 0;
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) c += x->w[i] != 0;
    return c;
}

/* An X-part inside Q_level of the session, of one of several shapes. */
static void
x_random(const session_t *S, uint64_t *rng, uint32_t level, glimdd_xmask_t *x)
{
    memset(x, 0, sizeof(*x));
    if (!S->x || level >= S->n) return;
    const uint32_t first = level / 64, last = (S->n - 1) / 64;
    const uint64_t shape = rnd_below(rng, 7);
    for (uint32_t j = level; j < S->n; j++) {
        bool in = false;
        switch (shape) {
        case 0: break;                                  /* diagonal */
        case 1: in = rnd_below(rng, S->n - level) == 0; break;
        case 2: in = rnd_below(rng, 2) == 0; break;
        case 3: in = true; break;
        case 4: in = j / 64 == first && rnd_below(rng, 2) == 0; break;
        case 5: in = j / 64 == last && rnd_below(rng, 2) == 0; break;
        default: in = rnd_below(rng, 16) == 0; break;
        }
        if (in) glimdd_xmask_flip(x, j);
    }
}

static uint32_t
digit_random(const session_t *S, uint64_t *rng)
{
    return rnd_below(rng, 4) == 0 ? S->q - 1 : 1 + (uint32_t)rnd_below(rng, S->q - 1);
}

/* <want> digits on distinct sets of Q_level, every arity in turn, in the order they came. */
static void
digits_random(const session_t *S, uint64_t *rng, part_t *P, uint32_t want, uint32_t *picked)
{
    P->nd = 0;
    const uint32_t M = glimdd_level_M(P->level);
    if (S->q == 1 || M == 0) return;
    if (want > M) want = M;
    uint32_t count = 0, guard = 0;
    while (count < want) {
        const uint32_t r = 1 + (uint32_t)rnd_below(rng, S->k + 1);
        const uint32_t from = glimdd_level_off(P->level, r), to = glimdd_level_off(P->level, r - 1);
        /* Every so often a uniform column, so that a small level fills up. */
        const uint32_t c = from < to && ++guard < 64 * want ? from + (uint32_t)rnd_below(rng, to - from)
                                                            : (uint32_t)rnd_below(rng, M);
        bool seen = false;
        for (uint32_t i = 0; i < count && !seen; i++) seen = picked[i] == c;
        if (seen) continue;
        picked[count++] = c;
        glimdd_set_t a;
        glimdd_col_set(P->level, c, &a);
        part_add(P, &a, digit_random(S, rng));
    }
}

/* The most random digits a part here has. */
#define PART_MAX 96

/* A random part on Q_level, in the frame. */
static part_t
part_random(const session_t *S, uint64_t *rng, uint32_t level)
{
    part_t P = part_alloc(level, PART_MAX);
    x_random(S, rng, level, &P.x);
    static const uint32_t wants[] = { 0, 1, 2, 3, 5, 8, 21, 64, PART_MAX };
    const uint32_t want = wants[rnd_below(rng, sizeof(wants) / sizeof(wants[0]))];
    uint32_t *picked = (uint32_t *)glimdd_scratch_alloc(sizeof(uint32_t) * PART_MAX);
    digits_random(S, rng, &P, want, picked);
    return P;
}

/* A level the session has, the two word boundaries' neighbours more often than the others. */
static uint32_t
level_random(const session_t *S, uint64_t *rng)
{
    const uint32_t n = S->n;
    const uint32_t list[] = { 0, 0, 1, n / 2, n - 1, n, 61, 62, 63, 64 };
    for (;;) {
        const uint32_t l = rnd_below(rng, 4) == 0 ? (uint32_t)rnd_below(rng, n + 1)
                                                  : list[rnd_below(rng, sizeof(list) / sizeof(list[0]))];
        if (l <= n) return l;
    }
}

/* A weight other than 0, as far apart as the backend allows. */
static EVBDD_WGT
weight_random(const session_t *S, uint64_t *rng)
{
    switch (rnd_below(rng, 4)) {
    case 0: return EVBDD_ONE;
    case 1: return EVBDD_MIN_ONE;
    case 2: return S->backend == QISQ2_MAP ? qisq2_lookup(1, 2, 0, 1, 0, 1, 0, 1) : complex_lookup(0.3, -0.4);
    default: return S->backend == QISQ2_MAP ? qisq2_lookup(3, 4, 0, 1, -1, 3, 0, 1) : complex_lookup(-0.125, 0.25);
    }
}

/* The digits of a part sorted by the test's own order: what a body must hold. */
typedef struct {
    glimdd_set_t s;
    glimdd_dig_t d;
} sorted_t;

static int
sorted_cmp(const void *a, const void *b)
{
    return own_major(&((const sorted_t *)a)->s, &((const sorted_t *)b)->s);
}

static sorted_t *
part_sorted(const part_t *P)
{
    sorted_t *e = (sorted_t *)glimdd_scratch_alloc(((size_t)P->nd + 1) * sizeof(sorted_t));
    for (uint32_t i = 0; i < P->nd; i++) {
        e[i].s = P->set[i];
        e[i].d = P->dig[i];
    }
    qsort(e, P->nd, sizeof(sorted_t), sorted_cmp);
    return e;
}

/* --- L8 (a): a body read from its raw words, with the test's own reading of the fields --- */

typedef struct {
    uint32_t nx, nd;
    glimdd_xmask_t x;
    uint64_t xcell[LIMDD_PAULI_WORDS], xtail[LIMDD_PAULI_WORDS];
    uint64_t dhead;
    uint64_t *key;
    glimdd_dig_t *dig;
    uint64_t *cell;
} raw_t;

/* Fills R in the frame. Anything out of canonical form, design 2.2, fails here. */
static int
raw_read(const session_t *S, uint64_t head, raw_t *R)
{
    memset(R, 0, sizeof(*R));
    uint64_t w0, w1;
    uint32_t cells = 0;
    for (uint64_t i = head; i != 0; i = w1 & UINT64_C(0xffffffffff)) {
        glimdd_body_cell(i, &w0, &w1);
        cells++;
    }
    R->key = (uint64_t *)glimdd_scratch_alloc(((size_t)cells + 1) * sizeof(uint64_t));
    R->dig = dig_alloc(cells + 1);
    R->cell = (uint64_t *)glimdd_scratch_alloc(((size_t)cells + 1) * sizeof(uint64_t));

    int last_word = -1;
    uint64_t last_key = 0;
    for (uint64_t i = head; i != 0; i = w1 & UINT64_C(0xffffffffff)) {
        test_assert(i >= 2);
        glimdd_body_cell(i, &w0, &w1);
        const uint32_t field = (uint32_t)(w1 >> 40);
        const uint64_t tail = w1 & UINT64_C(0xffffffffff);
        test_assert(field != 0);
        if ((field & 0x800000) != 0) {
            /* X cells first, by strictly ascending word, no zero mask, qubits of the session. */
            test_assert(R->nd == 0);
            const uint32_t word = field & 0x7fffff;
            test_assert(word < LIMDD_PAULI_WORDS && (int)word > last_word);
            last_word = (int)word;
            test_assert(w0 != 0);
            for (uint32_t b = 0; b < 64; b++)
                if (((w0 >> b) & 1) != 0) test_assert(word * 64 + b < S->n);
            R->x.w[word] = w0;
            R->xcell[word] = i;
            R->xtail[word] = tail;
            R->nx++;
        } else {
            /* Digit cells in strictly increasing skey, digits in [1, q), keys of digit sets. */
            test_assert(field < S->q);
            test_assert(w0 > last_key);
            last_key = w0;
            const uint32_t kind = (uint32_t)(w0 >> 48) & 0xff;
            test_assert(kind >= 8 - (S->k + 1) && kind <= 7);
            const uint32_t r = 8 - kind;
            uint32_t prev = (uint32_t)(w0 >> 56);
            test_assert(prev < S->n);
            for (uint32_t j = 1; j < 7; j++) {
                const uint32_t q = (uint32_t)(w0 >> (48 - 8 * j)) & 0xff;
                if (j < r) {
                    test_assert(q > prev && q < S->n);
                    prev = q;
                } else {
                    test_assert(q == 0);
                }
            }
            if (R->nd == 0) R->dhead = i;
            R->key[R->nd] = w0;
            R->dig[R->nd] = (glimdd_dig_t)field;
            R->cell[R->nd] = i;
            R->nd++;
        }
    }
    return 0;
}

/* --- L8 (b): the summary, against the raw cells and against what the test made --------- */

typedef struct {
    uint32_t top, nnz;
    bool has_x, has_low;
} summary_t;

static summary_t
summary_raw(const session_t *S, const raw_t *R)
{
    summary_t s;
    s.top = 255;
    s.has_x = R->nx != 0;
    s.has_low = false;
    for (uint32_t i = LIMDD_PAULI_WORDS; i-- > 0;)
        for (uint32_t b = 64; b-- > 0;)
            if (((R->x.w[i] >> b) & 1) != 0) s.top = i * 64 + b;
    if (R->nd > 0 && (uint32_t)(R->key[0] >> 56) < s.top) s.top = (uint32_t)(R->key[0] >> 56);
    for (uint32_t j = 0; j < R->nd; j++)
        if (8 - ((uint32_t)(R->key[j] >> 48) & 0xff) <= S->k) s.has_low = true;
    s.nnz = R->nd < 16383 ? R->nd : 16383;
    return s;
}

static summary_t
summary_part(const session_t *S, const part_t *P)
{
    summary_t s;
    s.top = 255;
    s.has_x = false;
    s.has_low = false;
    for (uint32_t j = S->n; j-- > 0;) {
        if (glimdd_xmask_has(&P->x, j)) {
            s.top = j;
            s.has_x = true;
        }
    }
    for (uint32_t i = 0; i < P->nd; i++) {
        if (P->set[i].a[0] < s.top) s.top = P->set[i].a[0];
        if (P->set[i].r <= S->k) s.has_low = true;
    }
    s.nnz = P->nd < 16383 ? P->nd : 16383;
    return s;
}

/* The summary of a label on all three counts. */
static int
summary_check(const session_t *S, const part_t *P, LIMDD_LIM l, const raw_t *R)
{
    summary_t got, a = summary_raw(S, R), b = summary_part(S, P);
    glimdd_lim_summary(l, &got.top, &got.has_x, &got.has_low, &got.nnz);
    if (got.top != b.top || got.has_x != b.has_x || got.has_low != b.has_low || got.nnz != b.nnz) {
        fprintf(stderr, "summary: top %u, has_x %d, has_low %d, nnz %u; the test's top %u, has_x %d, has_low %d, nnz %u\n", got.top,
                got.has_x, got.has_low, got.nnz, b.top, b.has_x, b.has_low, b.nnz);
    }
    test_assert(got.top == b.top && got.has_x == b.has_x && got.has_low == b.has_low && got.nnz == b.nnz);
    test_assert(got.top == a.top && got.has_x == a.has_x && got.has_low == a.has_low && got.nnz == a.nnz);
    /* The exact bits a bucket holds are one per body: the same from every route. */
    test_assert(glimdd_summary_of(&P->x, P->nd, P->key) ==
                ((b.top << 16) | ((uint32_t)b.has_x << 15) | ((uint32_t)b.has_low << 14) | b.nnz));
    return 0;
}

/* --- decode(make(x, d)) = (x, d), and the readers ----------------------------------------- */

/* The raw cells of a body against what the test made. */
static int
raw_same_part(const raw_t *R, const part_t *P, const sorted_t *e)
{
    test_assert(R->nd == P->nd);
    test_assert(glimdd_xmask_cmp(&R->x, &P->x) == 0);
    test_assert(R->nx == x_words(&P->x));
    for (uint32_t j = 0; j < P->nd; j++) {
        test_assert(R->key[j] == glimdd_set_skey(&e[j].s));
        test_assert(R->dig[j] == e[j].d);
    }
    return 0;
}

/* A decoded form against the raw cells, all of it. */
static int
decoded_same_raw(const glimdd_sparse_t *D, const raw_t *R)
{
    test_assert(D->n == R->nd);
    test_assert(glimdd_xmask_cmp(&D->x, &R->x) == 0);
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) {
        test_assert(D->xcell[i] == R->xcell[i]);
        test_assert(D->xtail[i] == R->xtail[i]);
    }
    for (uint32_t j = 0; j < R->nd; j++) {
        test_assert(D->key[j] == R->key[j]);
        test_assert(D->dig[j] == R->dig[j]);
        test_assert(D->cell[j] == R->cell[j]);
    }
    return 0;
}

/* What a walk of the X cells reads: each, and the first digit cell unless word W - 1 ended it. */
static uint64_t
x_walk_reads(const glimdd_xmask_t *x, uint32_t nd)
{
    return x_words(x) + (x->w[LIMDD_PAULI_WORDS - 1] == 0 && nd > 0 ? 1 : 0);
}

static int
readers_check(const part_t *P, LIMDD_LIM l, const raw_t *R)
{
    const uint32_t c = x_words(&P->x), nd = P->nd;
    const uint64_t body = glimdd_lim_body(l);
    glimdd_xmask_t x;
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);

    /* Decode, in arrays sized by the label's nnz or by the test. */
    const glimdd_frame_t f = glimdd_scratch_open();
    glimdd_sparse_t D = glimdd_sparse_alloc(nd);
    /* A form that held something else, every field, so that one left alone shows. */
    D.n = 12345;
    memset(&D.x, 0xa5, sizeof(D.x));
    memset(D.xcell, 0xa5, sizeof(D.xcell));
    memset(D.xtail, 0xa5, sizeof(D.xtail));
    COUNT_OPEN();
    test_assert(glimdd_body_decode(body, nd, &D) == 0);
    COUNT_IS(0, c + nd);
    if (decoded_same_raw(&D, R)) return 1;

    /* More room than it needs. */
    glimdd_sparse_t Dr = glimdd_sparse_alloc(nd + 3);
    COUNT_OPEN();
    test_assert(glimdd_body_decode(body, nd + 3, &Dr) == 0);
    COUNT_IS(0, c + nd);
    if (decoded_same_raw(&Dr, R)) return 1;

    COUNT_OPEN();
    glimdd_lim_decode(l, &D);
    COUNT_IS(0, nnz == GLIMDD_NNZ_SAT ? 2 * (uint64_t)(c + nd) : (uint64_t)(c + nd));
    if (decoded_same_raw(&D, R)) return 1;

    /* A row or a fibre has no summary, so the count comes first and the reads double. */
    COUNT_OPEN();
    glimdd_body_decode_all(body, &D);
    COUNT_IS(0, 2 * (uint64_t)(c + nd));
    if (decoded_same_raw(&D, R)) return 1;

    /* At most cap entries, and where it stopped. */
    if (nd > 0) {
        const uint32_t cap = nd / 2;
        glimdd_sparse_t Dp = glimdd_sparse_alloc(cap);
        COUNT_OPEN();
        test_assert(glimdd_body_decode(body, cap, &Dp) == R->cell[cap]);
        COUNT_IS(0, c + (cap == 0 ? 1 : cap));
        test_assert(Dp.n == cap && glimdd_xmask_cmp(&Dp.x, &R->x) == 0);
        for (uint32_t j = 0; j < cap; j++) test_assert(Dp.key[j] == R->key[j] && Dp.dig[j] == R->dig[j]);
    } else {
        glimdd_sparse_t Dp = glimdd_sparse_alloc(0);
        COUNT_OPEN();
        test_assert(glimdd_body_decode(body, 0, &Dp) == 0);
        COUNT_IS(0, c);
        test_assert(Dp.n == 0 && glimdd_xmask_cmp(&Dp.x, &R->x) == 0);
    }
    FRAME_CLOSE(f);

    /* The count. */
    COUNT_OPEN();
    test_assert(glimdd_body_nnz(body) == nd);
    COUNT_IS(0, c + nd);

    /* Both X-parts, on every label. */
    memset(&x, 0xa5, sizeof(x));
    COUNT_OPEN();
    glimdd_body_xmask(body, &x);
    COUNT_IS(0, x_walk_reads(&P->x, nd));
    test_assert(glimdd_xmask_cmp(&x, &P->x) == 0);
    memset(&x, 0xa5, sizeof(x));
    COUNT_OPEN();
    glimdd_lim_xmask(l, &x);
    COUNT_IS(0, c == 0 ? 0 : x_walk_reads(&P->x, nd));
    test_assert(glimdd_xmask_cmp(&x, &P->x) == 0);

    /* The digit head alone. */
    COUNT_OPEN();
    test_assert(glimdd_body_digit_head(body) == R->dhead);
    COUNT_IS(0, x_walk_reads(&P->x, nd));

    /* Reading a label's bucket touches no cell. */
    COUNT_OPEN();
    (void)glimdd_lim_body(l);
    glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
    (void)limdd_group->weight(l);
    COUNT_IS(0, 0);
    return 0;
}

/* --- L8 (h): the conversions ---------------------------------------------------------- */

/* Past this many lanes at a level an element is too large to make for every label. Above any level of the design's grid at W <= 2. */
#define CONV_LANES ((uint32_t)1 << 20)

/* e against the part it should hold: the digits at their columns, every other lane 0. */
static int
elem_same_part(const glimdd_xel_t *e, const part_t *P)
{
    const uint32_t M = glimdd_level_M(e->level);
    test_assert(glimdd_xmask_cmp(&e->x, &P->x) == 0);
    uint32_t nonzero = 0;
    for (uint32_t j = 0; j < M; j++) nonzero += e->d[j] != 0;
    test_assert(nonzero == P->nd);
    for (uint32_t i = 0; i < P->nd; i++) test_assert(e->d[glimdd_set_col(e->level, &P->set[i])] == P->dig[i]);
    return 0;
}

static int
conversions_check(const session_t *S, uint64_t *rng, const part_t *P, LIMDD_LIM l, EVBDD_WGT w)
{
    const uint32_t c = x_words(&P->x), nd = P->nd, level = P->level;
    const uint64_t body = glimdd_lim_body(l), dhead = nd == 0 ? 0 : glimdd_body_digit_head(body);
    const glimdd_frame_t f = glimdd_scratch_open();
    EVBDD_WGT lambda = 0;

    /* xel_to_lim(xel_from_lim(l, level, &lambda), lambda) = l, x and the digits as made. */
    COUNT_OPEN();
    glimdd_xel_t e = xel_from_lim(l, level, &lambda);
    COUNT_IS(0, c + nd);
    test_assert(e.level == level && e.p == 0 && lambda == w);
    if (elem_same_part(&e, P)) return 1;
    COUNT_OPEN();
    test_assert(xel_to_lim(&e, lambda) == l);
    COUNT_IS(nd + c, 0);

    /* The same at a level above its own, where the session's layout is larger. */
    if (level > 0 && glimdd_level_M(0) <= 4096) {
        COUNT_OPEN();
        const glimdd_xel_t up = xel_from_lim(l, 0, &lambda);
        COUNT_IS(0, c + nd);
        COUNT_OPEN();
        test_assert(up.level == 0 && xel_to_lim(&up, lambda) == l);
        COUNT_IS(nd + c, 0);
    }

    /* A phase on the element goes into the scalar: lambda w_2q^p, and ZERO stays ZERO. */
    const bool all_powers = !(S->backend == QISQ2_MAP && S->q == 8);
    const uint32_t p = (uint32_t)rnd_below(rng, 2 * (uint64_t)S->q) & (all_powers ? UINT32_MAX : ~UINT32_C(1));
    e.p = p;
    const LIMDD_LIM phased = limdd_group->with_weight(l, p == 0 ? lambda : wgt_mul(lambda, glimdd_omega2q(p)));
    COUNT_OPEN();
    test_assert(xel_to_lim(&e, lambda) == phased);
    COUNT_IS(nd + c, 0);
    COUNT_OPEN();
    test_assert(xel_to_lim(&e, EVBDD_ZERO) == LIMDD_LIM_ZERO);
    COUNT_IS(0, 0);

    /* A fibre: its X cells and digits, and the phase word p in Z_2q, unhalved. */
    COUNT_OPEN();
    const uint64_t fibre = xel_to_body(&e, GLIMDD_WORD_FIBRE);
    COUNT_IS(nd + c, 0);
    test_assert((fibre & UINT64_C(0xffffffffff)) == body && (fibre >> 40) == p);
    COUNT_OPEN();
    const glimdd_xel_t ef = xel_from_body(fibre, GLIMDD_WORD_FIBRE, level);
    COUNT_IS(0, c + nd);
    test_assert(xel_eq(&ef, &e));

    /* Without a phase word: the body alone, and p comes back 0. */
    COUNT_OPEN();
    const uint64_t bare = xel_to_body(&e, GLIMDD_WORD_BODY);
    COUNT_IS(nd + c, 0);
    test_assert(bare == body);
    COUNT_OPEN();
    const glimdd_xel_t eb = xel_from_body(bare, GLIMDD_WORD_BODY, level);
    COUNT_IS(0, c + nd);
    test_assert(eb.p == 0);
    if (elem_same_part(&eb, P)) return 1;

    /* A row: no X cell, and the phase word c, with p = 2c on the element. Its body is the
     * digit head of the label, whatever the label's X-part. */
    const uint32_t cc = (uint32_t)rnd_below(rng, S->q);
    glimdd_xel_t er = xel_alloc(level);
    xel_copy(&er, &e);
    memset(&er.x, 0, sizeof(er.x));
    er.p = 2 * cc;
    COUNT_OPEN();
    const uint64_t row = xel_to_body(&er, GLIMDD_WORD_ROW);
    COUNT_IS(nd, 0);
    test_assert((row & UINT64_C(0xffffffffff)) == dhead && (row >> 40) == cc);
    COUNT_OPEN();
    const glimdd_xel_t rb = xel_from_body(row, GLIMDD_WORD_ROW, level);
    COUNT_IS(0, nd);
    test_assert(xel_eq(&rb, &er));
    COUNT_OPEN();
    const uint64_t rowbare = xel_to_body(&er, GLIMDD_WORD_BODY);
    COUNT_IS(nd, 0);
    test_assert(rowbare == dhead);
    COUNT_OPEN();
    const glimdd_xel_t rc = xel_from_body(rowbare, GLIMDD_WORD_BODY, level);
    COUNT_IS(0, nd);
    test_assert(rc.p == 0 && glimdd_xmask_is_zero(&rc.x));
    FRAME_CLOSE(f);
    return 0;
}

/* --- L8 on make: one part, through every route S5 has ------------------------------------ */

static uint64_t l8_labels = 0, l8_with_x = 0, l8_with_digits = 0, l8_two_words = 0, l8_low = 0, l8_x_and_digits = 0;

/* The table counts, or zeroes on a session too large to count, where a test of "no new cell" then says nothing. */
static void
counts_of(const session_t *S, size_t *body, size_t *lim, size_t *stab)
{
    *body = *lim = *stab = 0;
    if (!S->huge) glimdd_table_counts(body, lim, stab);
}

/* All that holds of the label of a part. */
static int
part_check(const session_t *S, uint64_t *rng, const part_t *P)
{
    const uint32_t c = x_words(&P->x), nd = P->nd;
    const EVBDD_WGT w = weight_random(S, rng);
    const glimdd_frame_t f = glimdd_scratch_open();
    const sorted_t *e = part_sorted(P);
    size_t b0, l0, s0, b1, l1, s1;

    /* A zero scalar is ZERO, with no cell touched. */
    counts_of(S, &b0, &l0, &s0);
    COUNT_OPEN();
    test_assert(glimdd_lim_make(&P->x, nd, P->key, P->dig, EVBDD_ZERO) == LIMDD_LIM_ZERO);
    COUNT_IS(0, 0);
    counts_of(S, &b1, &l1, &s1);
    test_assert(b1 == b0 && l1 == l0 && s1 == s0);

    /* make: a lookup per digit and per nonzero word, and no read. */
    COUNT_OPEN();
    const LIMDD_LIM l = glimdd_lim_make(&P->x, nd, P->key, P->dig, w);
    COUNT_IS(nd + c, 0);
    test_assert(l >= 2 && l < LIMDD_LIM_MAX);
    test_assert(limdd_group->weight(l) == w);

    /* (a) and (b), and decode(make(x, d)) = (x, d). */
    raw_t R;
    const uint64_t body = glimdd_lim_body(l);
    if (raw_read(S, body, &R) || raw_same_part(&R, P, e)) return 1;
    if (summary_check(S, P, l, &R)) return 1;
    if (readers_check(P, l, &R)) return 1;

    /* The first cell is the X cell of the lowest nonzero word, else the digit head. */
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) {
        if (P->x.w[i] != 0) {
            test_assert(body == R.xcell[i]);
            break;
        }
        if (i == LIMDD_PAULI_WORDS - 1) test_assert(body == R.dhead);
    }

    /* Equal group parts have equal handles, in any order of the digits, and no new cell. */
    counts_of(S, &b0, &l0, &s0);
    uint64_t *key = (uint64_t *)glimdd_scratch_alloc(((size_t)nd + 1) * sizeof(uint64_t));
    glimdd_dig_t *dig = dig_alloc(nd + 1);
    memcpy(key, P->key, (size_t)nd * sizeof(uint64_t));
    memcpy(dig, P->dig, (size_t)nd * sizeof(glimdd_dig_t));
    for (uint32_t i = nd; i > 1; i--) {
        const uint32_t j = (uint32_t)rnd_below(rng, i);
        const uint64_t tk = key[i - 1];
        const glimdd_dig_t td = dig[i - 1];
        key[i - 1] = key[j];
        dig[i - 1] = dig[j];
        key[j] = tk;
        dig[j] = td;
    }
    COUNT_OPEN();
    test_assert(glimdd_lim_make(&P->x, nd, key, dig, w) == l);
    COUNT_IS(nd + c, 0);
    COUNT_OPEN();
    test_assert(glimdd_body_make(&P->x, nd, key, dig) == body);
    COUNT_IS(nd + c, 0);
    counts_of(S, &b1, &l1, &s1);
    test_assert(b1 == b0 && l1 == l0 && s1 == s0);

    /* The sort that make uses, by itself: what the cells hold. */
    glimdd_digits_sort(nd, key, dig);
    for (uint32_t j = 0; j < nd; j++) test_assert(key[j] == R.key[j] && dig[j] == R.dig[j]);

    /* Interning by hand, as a routine that holds its digits does: the same bucket, and ZERO for 0. */
    const uint32_t summary = glimdd_summary_of(&P->x, nd, P->key);
    test_assert(glimdd_lim_intern(body, summary, w) == l);
    test_assert(glimdd_lim_intern(body, summary, EVBDD_ZERO) == LIMDD_LIM_ZERO);

    /* The scalar: the same body and summary, another bucket; ZERO for 0. */
    const EVBDD_WGT w2 = weight_random(S, rng);
    COUNT_OPEN();
    const LIMDD_LIM l2 = limdd_group->with_weight(l, w2);
    COUNT_IS(0, 0);
    test_assert(glimdd_lim_body(l2) == body && limdd_group->weight(l2) == w2);
    test_assert((w2 == w) == (l2 == l));
    if (summary_check(S, P, l2, &R)) return 1;
    test_assert(limdd_group->with_weight(l2, w) == l);
    test_assert(limdd_group->with_weight(l, EVBDD_ZERO) == LIMDD_LIM_ZERO);

    /* (c): the digit head is the body of the diagonal label with those digits, under any X-part. */
    glimdd_xmask_t none;
    memset(&none, 0, sizeof(none));
    const LIMDD_LIM diag = glimdd_lim_make(&none, nd, P->key, P->dig, EVBDD_ONE);
    test_assert(glimdd_lim_body(diag) == R.dhead);
    glimdd_xmask_t other;
    x_random(S, rng, P->level, &other);
    const uint64_t body2 = glimdd_body_make(&other, nd, P->key, P->dig);
    test_assert(glimdd_body_digit_head(body2) == R.dhead);
    test_assert((body2 == body) == (glimdd_xmask_cmp(&other, &P->x) == 0));

    /* (h). */
    if (glimdd_level_M(P->level) <= CONV_LANES && conversions_check(S, rng, P, l, w)) return 1;

    l8_labels++;
    if (c != 0) l8_with_x++;
    if (nd != 0) l8_with_digits++;
    if (c >= 2) l8_two_words++;
    if (c != 0 && nd != 0) l8_x_and_digits++;
    if (summary_part(S, P).has_low) l8_low++;
    FRAME_CLOSE(f);
    return 0;
}

/* (e), at W >= 2: an X-part in one word only is one X cell of that word, the head. */
static int
l8_one_word(const session_t *S, uint64_t *rng)
{
    const uint32_t last = (S->n - 1) / 64;
    if (!S->x || last == 0) return 0;
    for (uint32_t word = 0; word <= last; word++) {
        const uint32_t room = S->n - word * 64 < 64 ? S->n - word * 64 : 64;
        const glimdd_frame_t f = glimdd_scratch_open();
        part_t P = part_alloc(0, 4);
        P.x.w[word] = room == 64 ? rnd(rng) | 1 : (rnd(rng) | 1) & ((UINT64_C(1) << room) - 1);
        if (S->q > 1) {
            const glimdd_set_t a = set_first(S->n - 1, 1);
            part_add(&P, &a, S->q - 1);
        }
        const LIMDD_LIM l = glimdd_lim_make(&P.x, P.nd, P.key, P.dig, EVBDD_ONE);
        const uint64_t body = glimdd_lim_body(l);
        uint64_t w0, w1;
        glimdd_body_cell(body, &w0, &w1);
        test_assert((w1 >> 40) == (UINT64_C(0x800000) | word));
        test_assert(w0 == P.x.w[word]);
        raw_t R;
        if (raw_read(S, body, &R)) return 1;
        test_assert(R.nx == 1 && R.xcell[word] == body);
        /* X-only: the X cell's tail is 0. */
        if (P.nd == 0) test_assert((w1 & UINT64_C(0xffffffffff)) == 0);
        if (part_check(S, rng, &P)) return 1;
        FRAME_CLOSE(f);
    }
    return 0;
}

/* (g), on make: masks that look like keys. X bits 48, 49, 50 are the value of skey({0}). */
static int
l8_raw_masks(const session_t *S, uint64_t *rng)
{
    if (!S->x || S->n < 64 || S->q < 2) return 0;
    const glimdd_set_t zero = set_first(0, 1);
    test_assert(glimdd_set_skey(&zero) == UINT64_C(7) << 48);
    static const uint64_t masks[] = { UINT64_C(7) << 48, UINT64_C(0xff) << 56 };
    uint64_t bodies[2 * sizeof(masks) / sizeof(masks[0])];
    uint32_t count = 0;
    for (size_t im = 0; im < sizeof(masks) / sizeof(masks[0]); im++) {
        for (uint32_t with = 0; with < 2; with++) {
            const glimdd_frame_t f = glimdd_scratch_open();
            part_t P = part_alloc(0, 1);
            P.x.w[0] = masks[im];
            if (with != 0) part_add(&P, &zero, 1);
            const LIMDD_LIM l = glimdd_lim_make(&P.x, P.nd, P.key, P.dig, EVBDD_ONE);
            uint32_t top, nnz;
            bool has_x, has_low;
            glimdd_lim_summary(l, &top, &has_x, &has_low, &nnz);
            test_assert(has_x && nnz == with);
            test_assert(top == (with != 0 ? 0 : (uint32_t)ctz_uint64(masks[im])));
            bodies[count] = glimdd_lim_body(l);
            for (uint32_t i = 0; i < count; i++) test_assert(bodies[i] != bodies[count]);
            count++;
            if (part_check(S, rng, &P)) return 1;
            FRAME_CLOSE(f);
        }
    }
    /* The digit {0} itself, a cell with the same word0 as an X cell: not one bucket. */
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t P = part_alloc(0, 1);
    part_add(&P, &zero, 1);
    const LIMDD_LIM l = glimdd_lim_make(&P.x, P.nd, P.key, P.dig, EVBDD_ONE);
    for (uint32_t i = 0; i < count; i++) test_assert(glimdd_lim_body(l) != bodies[i]);
    if (part_check(S, rng, &P)) return 1;
    FRAME_CLOSE(f);
    return 0;
}

/* --- build: its count, design 2.2, and that the result is the body of its parts ------------- */

static uint32_t
common_suffix(uint32_t na, const uint64_t *ka, const glimdd_dig_t *da, uint32_t nb, const uint64_t *kb, const glimdd_dig_t *db)
{
    uint32_t c = 0;
    while (c < na && c < nb && ka[na - 1 - c] == kb[nb - 1 - c] && da[na - 1 - c] == db[nb - 1 - c]) c++;
    return c;
}

/* The count, from the text of 2.2. */
static uint64_t
rule_build(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig,
           const glimdd_sparse_t *const *in, uint32_t ninputs)
{
    uint32_t s = 0;
    for (uint32_t i = 0; i < ninputs; i++) {
        const uint32_t c = common_suffix(n, key, dig, in[i]->n, in[i]->key, in[i]->dig);
        if (c > s) s = c;
    }
    uint32_t xl = x_words(x);
    for (uint32_t i = 0; i < ninputs; i++) {
        if (in[i]->n != n || common_suffix(n, key, dig, in[i]->n, in[i]->key, in[i]->dig) != n) continue;
        int h = -1;
        for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++)
            if (x->w[w] != in[i]->x.w[w]) h = (int)w;
        uint32_t count = 0;
        for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++)
            if (x->w[w] != 0 && (int)w <= h) count++;
        if (count < xl) xl = count;
    }
    return (n - s) + xl;
}

static uint64_t build_cases = 0;

static int
build_check(const session_t *S, const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig,
            const glimdd_sparse_t *const *in, uint32_t ninputs)
{
    (void)S;
    const uint64_t want = rule_build(x, n, key, dig, in, ninputs);
    COUNT_OPEN();
    const uint64_t head = glimdd_body_build(x, n, key, dig, in, ninputs);
    COUNT_IS(want, 0);
    /* Hash-consing gives the same index with no input, a lookup per cell. */
    COUNT_OPEN();
    test_assert(glimdd_body_build(x, n, key, dig, NULL, 0) == head);
    COUNT_IS(n + x_words(x), 0);
    build_cases++;
    return 0;
}

/* A body as a decoded form, in the frame. */
static glimdd_sparse_t
decoded_of(const glimdd_xmask_t *x, uint32_t n, const uint64_t *key, const glimdd_dig_t *dig)
{
    glimdd_sparse_t D = glimdd_sparse_alloc(n);
    (void)glimdd_body_decode(glimdd_body_build(x, n, key, dig, NULL, 0), n, &D);
    return D;
}

/* Variations on two inputs, the digit lists and the X-parts in turn. */
static int
l8_build(const session_t *S, uint64_t *rng)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    const uint32_t level = level_random(S, rng);
    part_t Pa = part_random(S, rng, level), Pb = part_random(S, rng, level);
    /* Sorted, as build takes them: by way of the decoded form. */
    uint64_t *ka = (uint64_t *)glimdd_scratch_alloc(((size_t)Pa.nd + 1) * sizeof(uint64_t));
    uint64_t *kb = (uint64_t *)glimdd_scratch_alloc(((size_t)Pb.nd + 1) * sizeof(uint64_t));
    glimdd_dig_t *da = dig_alloc(Pa.nd + 1), *db = dig_alloc(Pb.nd + 1);
    const sorted_t *ea = part_sorted(&Pa), *eb = part_sorted(&Pb);
    for (uint32_t i = 0; i < Pa.nd; i++) {
        ka[i] = glimdd_set_skey(&ea[i].s);
        da[i] = ea[i].d;
    }
    for (uint32_t i = 0; i < Pb.nd; i++) {
        kb[i] = glimdd_set_skey(&eb[i].s);
        db[i] = eb[i].d;
    }
    const glimdd_sparse_t Da = decoded_of(&Pa.x, Pa.nd, ka, da), Db = decoded_of(&Pb.x, Pb.nd, kb, db);
    const glimdd_sparse_t *const one[1] = { &Da };
    const glimdd_sparse_t *const both[2] = { &Da, &Db };
    const glimdd_sparse_t *const swap[2] = { &Db, &Da };

    /* The input itself: no lookup at all. */
    COUNT_OPEN();
    const uint64_t same = glimdd_body_build(&Pa.x, Pa.nd, ka, da, one, 1);
    COUNT_IS(0, 0);
    test_assert(same == glimdd_body_build(&Pa.x, Pa.nd, ka, da, NULL, 0));

    /* A's digits under other X-parts: the product's x_a xor x_b, a random one, each word changed, emptied. */
    const glimdd_xmask_t xx = glimdd_xmask_xor(&Pa.x, &Pb.x);
    if (build_check(S, &xx, Pa.nd, ka, da, both, 2) || build_check(S, &xx, Pa.nd, ka, da, swap, 2)) return 1;
    glimdd_xmask_t xr;
    x_random(S, rng, level, &xr);
    if (build_check(S, &xr, Pa.nd, ka, da, one, 1) || build_check(S, &xr, Pa.nd, ka, da, both, 2)) return 1;
    for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++) {
        glimdd_xmask_t xw = Pa.x;
        if (S->x && level < S->n) {
            /* One bit flipped, inside Q_level, in the word w if it has one. */
            const uint32_t from = w * 64 > level ? w * 64 : level, to = (w + 1) * 64 < S->n ? (w + 1) * 64 : S->n;
            if (from < to) glimdd_xmask_flip(&xw, from + (uint32_t)rnd_below(rng, to - from));
        }
        if (build_check(S, &xw, Pa.nd, ka, da, one, 1)) return 1;
        xw = Pa.x;
        xw.w[w] = 0;
        if (build_check(S, &xw, Pa.nd, ka, da, one, 1)) return 1;
    }

    /* A's digits with some dropped or changed: every suffix length. */
    uint64_t *kn = (uint64_t *)glimdd_scratch_alloc(((size_t)Pa.nd + 1) * sizeof(uint64_t));
    glimdd_dig_t *dn = dig_alloc(Pa.nd + 1);
    for (uint32_t round = 0; round < 4; round++) {
        uint32_t n = 0;
        const uint32_t cut = Pa.nd == 0 ? 0 : (uint32_t)rnd_below(rng, Pa.nd + 1);
        for (uint32_t i = 0; i < Pa.nd; i++) {
            /* Above the cut only some stay, and those with another digit where there is one. */
            if (i < cut && rnd_below(rng, 2) == 0) continue;
            kn[n] = ka[i];
            dn[n] = i < cut && S->q > 2 ? (glimdd_dig_t)(1 + da[i] % (S->q - 1)) : da[i];
            n++;
        }
        if (build_check(S, &Pa.x, n, kn, dn, one, 1) || build_check(S, &xx, n, kn, dn, both, 2) ||
            build_check(S, &xr, n, kn, dn, swap, 2))
            return 1;
    }
    FRAME_CLOSE(f);
    return 0;
}

/* The example of 2.2 at W = 2: the chain X(0, m0) -> X(1, m1) -> t. */
static int
l8_build_example(const session_t *S)
{
#if LIMDD_PAULI_WORDS == 2
    if (!S->x || S->n < 66 || S->q < 2) return 0;
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_set_t a1 = set_first(1, 1), a2 = set_first(2, 1);
    const uint64_t key[2] = { glimdd_set_skey(&a1), glimdd_set_skey(&a2) };
    const glimdd_dig_t dig[2] = { 1, 1 };
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    x.w[0] = 5;
    x.w[1] = 3;
    const glimdd_sparse_t D = decoded_of(&x, 2, key, dig);
    const glimdd_sparse_t *const in[1] = { &D };
    glimdd_xmask_t y;
    const uint64_t head = D.xcell[0];
    test_assert(head != 0 && D.xcell[1] != 0 && D.xtail[0] == D.xcell[1] && D.xtail[1] == D.cell[0]);

    /* A new m0: one lookup. */
    y = x;
    y.w[0] = 9;
    COUNT_OPEN();
    uint64_t h = glimdd_body_build(&y, 2, key, dig, in, 1);
    COUNT_IS(1, 0);
    uint64_t w0, w1;
    glimdd_body_cell(h, &w0, &w1);
    test_assert(w0 == 9 && (w1 & UINT64_C(0xffffffffff)) == D.xcell[1]);
    /* A new m1: two. */
    y = x;
    y.w[1] = 1;
    COUNT_OPEN();
    (void)glimdd_body_build(&y, 2, key, dig, in, 1);
    COUNT_IS(2, 0);
    /* A new digit head: two more than the digit. */
    const glimdd_dig_t dig2[2] = { S->q > 2 ? 2 : 1, 1 };
    const uint64_t key2[1] = { key[1] };
    COUNT_OPEN();
    (void)glimdd_body_build(&x, 1, key2, dig + 1, in, 1);
    COUNT_IS(2, 0);
    if (S->q > 2) {
        COUNT_OPEN();
        (void)glimdd_body_build(&x, 2, key, dig2, in, 1);
        COUNT_IS(3, 0);
    }
    /* m0 = 0: none, the head then being X(1, m1). */
    y = x;
    y.w[0] = 0;
    COUNT_OPEN();
    h = glimdd_body_build(&y, 2, key, dig, in, 1);
    COUNT_IS(0, 0);
    test_assert(h == D.xcell[1]);
    /* x unchanged: none. */
    COUNT_OPEN();
    h = glimdd_body_build(&x, 2, key, dig, in, 1);
    COUNT_IS(0, 0);
    test_assert(h == head);
    FRAME_CLOSE(f);
#else
    (void)S;
#endif
    return 0;
}

/* --- IDENTITY, ZERO, the group's table and the scalars ------------------------------------ */

static int
constants_check(const session_t *S)
{
    const limdd_group_t *const g = limdd_group;
    const LIMDD_LIM I = LIMDD_LIM_IDENTITY, Z = LIMDD_LIM_ZERO;
    size_t b, l, s;
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == 0 && l == 2 && s == 0);

    /* Each is on body 0 with the identity body's summary, and its scalar is what it says. */
    test_assert(I >= 2 && Z >= 2 && I != Z && I < LIMDD_LIM_MAX && Z < LIMDD_LIM_MAX);
    test_assert(g->weight(I) == EVBDD_ONE && g->weight(Z) == EVBDD_ZERO);
    const LIMDD_LIM both[2] = { I, Z };
    for (uint32_t i = 0; i < 2; i++) {
        uint32_t top = 0, nnz = 1;
        bool has_x = true, has_low = true;
        glimdd_lim_summary(both[i], &top, &has_x, &has_low, &nnz);
        test_assert(top == 255 && !has_x && !has_low && nnz == 0);
        test_assert(glimdd_lim_body(both[i]) == 0);
        /* And nothing to read. */
        glimdd_xmask_t x;
        memset(&x, 0xa5, sizeof(x));
        COUNT_OPEN();
        glimdd_lim_xmask(both[i], &x);
        COUNT_IS(0, 0);
        test_assert(glimdd_xmask_is_zero(&x));
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_sparse_t D;
        COUNT_OPEN();
        glimdd_lim_decode(both[i], &D);
        COUNT_IS(0, 0);
        test_assert(D.n == 0 && glimdd_xmask_is_zero(&D.x));
        /* The conversions at any level: the identity element, and the scalar apart. */
        EVBDD_WGT lambda = 0;
        COUNT_OPEN();
        const glimdd_xel_t e = xel_from_lim(both[i], glimdd_level_M(S->n / 2) <= CONV_LANES ? S->n / 2 : S->n, &lambda);
        COUNT_IS(0, 0);
        test_assert(lambda == g->weight(both[i]) && e.p == 0 && glimdd_xmask_is_zero(&e.x));
        COUNT_OPEN();
        test_assert(xel_to_lim(&e, lambda) == both[i]);
        COUNT_IS(0, 0);
        FRAME_CLOSE(f);
    }

    /* Each with its one bucket: every route to them lands there, and makes nothing. */
    glimdd_xmask_t none;
    memset(&none, 0, sizeof(none));
    test_assert(g->scalar(EVBDD_ONE) == I && g->scalar(EVBDD_ZERO) == Z);
    test_assert(g->with_weight(I, EVBDD_ZERO) == Z && g->with_weight(I, EVBDD_ONE) == I);
    test_assert(g->with_weight(Z, EVBDD_ONE) == I && g->with_weight(Z, EVBDD_ZERO) == Z);
    test_assert(glimdd_lim_make(&none, 0, NULL, NULL, EVBDD_ONE) == I);
    test_assert(glimdd_lim_make(&none, 0, NULL, NULL, EVBDD_ZERO) == Z);
    test_assert(glimdd_body_make(&none, 0, NULL, NULL) == 0);
    /* And a scalar on any other weight is another bucket on body 0, with that summary. */
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == 0 && l == 2 && s == 0);
    const LIMDD_LIM minus = g->scalar(EVBDD_MIN_ONE);
    test_assert(minus != I && minus != Z && g->weight(minus) == EVBDD_MIN_ONE && glimdd_lim_body(minus) == 0);
    test_assert(g->with_weight(minus, EVBDD_ONE) == I);
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == 0 && l == 3 && s == 0);

    /* The table of design 4.2: what S5 sets, and what stays NULL for later milestones. */
    test_assert(g->spec.k == S->k && g->spec.q == S->q && g->spec.x == S->x && g->phase_order == S->q);
    test_assert(g->stab_of_node == NULL && g->stab_extend == NULL && g->min_coset == NULL);
    test_assert(g->gate_label == NULL && g->split_gate == NULL && g->cofactors == NULL);
    test_assert(!g->gc_wanted());
    test_assert(!g->trivially_trivial(0, 0, 0));

    /* The session's own record of itself. */
    test_assert(glimdd_session.n == S->n && glimdd_session.k == S->k && glimdd_session.q == S->q && glimdd_session.x == S->x);
    test_assert(glimdd_session.exact == (S->backend == QISQ2_MAP) && !glimdd_session.dual_storage);
    test_assert(strcmp(glimdd_session.codec->name, "sparse") == 0);
    test_assert(glimdd_session.codec->make != NULL && glimdd_session.codec->decode != NULL && glimdd_session.codec->xmask != NULL);
    test_assert(glimdd_session.codec->mark != NULL && glimdd_session.codec->nnz != NULL);
    test_assert(glimdd_session.Z.N == S->q);
    test_assert(glimdd_sets_n() == S->n && glimdd_sets_k() == S->k);

    /* What cmp will read: the tolerance of float weights, none on exact ones [P8]. */
    if (S->backend == QISQ2_MAP) test_assert(limdd_lim_float_tol() == 0.0);
    else test_assert(limdd_lim_float_tol() > 0.0);
    return 0;
}

static int
word_cmp(const void *a, const void *b)
{
    return sign_of(*(const uint64_t *)a, *(const uint64_t *)b);
}

/* How far a weight is from exp(pi i j / q). */
static double
omega_error(EVBDD_WGT w, uint32_t j, uint32_t q)
{
    const double theta = acos(-1.0) * (double)j / (double)q;
    const complex_t c = weight_as_complex(w);
    return hypot((double)c.r - cos(theta), (double)c.i - sin(theta));
}

/* The omega table and phase, design 2.5, against the formula. */
static int
omega_check(const session_t *S)
{
    const uint32_t q = S->q;
    const bool exact = S->backend == QISQ2_MAP;
    const uint64_t q2 = 2 * (uint64_t)q;
    const uint64_t step = q2 > 4096 ? q2 / 4093 : 1;
    test_assert(limdd_group->phase(0) == EVBDD_ONE);
    test_assert(glimdd_omega2q(0) == EVBDD_ONE && glimdd_omega2q(q) == EVBDD_MIN_ONE);
    for (uint64_t j = 0; j < q2; j += step) {
        const EVBDD_WGT w = glimdd_omega2q_entry((uint32_t)j);
        if (exact && q == 8 && j % 2 == 1) {
            test_assert(w == EVBDD_ZERO);
            continue;
        }
        test_assert(w != EVBDD_ZERO);
        test_assert(omega_error(w, (uint32_t)j, q) < 1e-12);
        test_assert(glimdd_omega2q((uint32_t)j) == w);
        if (j % 2 == 0) test_assert(limdd_group->phase((uint32_t)(j / 2)) == w);
        /* The exact table holds no two equal, and neither does a float one at these q. */
        if (j > 0) test_assert(w != glimdd_omega2q_entry(0));
    }
    /* No two the same, whichever the session's q, of those the table holds. */
    const glimdd_frame_t f = glimdd_scratch_open();
    uint64_t *seen = (uint64_t *)glimdd_scratch_alloc((size_t)q2 * sizeof(uint64_t));
    uint64_t present = 0;
    for (uint64_t j = 0; j < q2; j++) {
        if (!(exact && q == 8 && j % 2 == 1)) seen[present++] = glimdd_omega2q_entry((uint32_t)j);
    }
    qsort(seen, present, sizeof(uint64_t), word_cmp);
    for (uint64_t i = 1; i < present; i++) test_assert(seen[i - 1] != seen[i]);
    FRAME_CLOSE(f);

    /* Quarter turns are exact on both backends. */
    const complex_t half = weight_as_complex(glimdd_omega2q(q));
    test_assert(half.r == -1.0 && half.i == 0.0);
    if (q % 2 == 0) {
        const complex_t quarter = weight_as_complex(glimdd_omega2q(q / 2));
        test_assert(quarter.r == 0.0 && quarter.i == 1.0);
        const complex_t three = weight_as_complex(glimdd_omega2q(3 * q / 2));
        test_assert(three.r == 0.0 && three.i == -1.0);
    }
    /* On exact weights the powers multiply to the table's, to the index. */
    if (exact) {
        for (uint32_t a = 0; a < q2; a++) {
            for (uint32_t b = 0; b < q2; b++) {
                if (q == 8 && (a % 2 != 0 || b % 2 != 0)) continue;
                test_assert(wgt_mul(glimdd_omega2q(a), glimdd_omega2q(b)) == glimdd_omega2q((a + b) % (uint32_t)q2));
            }
        }
    }
    return 0;
}

/* A session of the grid: everything S5 has, on random parts. */
static int
session_checks(const session_t *S)
{
    uint64_t rng = S->seed ^ ((uint64_t)S->n << 40) ^ ((uint64_t)S->k << 32) ^ ((uint64_t)S->q << 16) ^ (S->x ? 2 : 0) ^
                   (S->backend == QISQ2_MAP ? 1 : 0);
    if (constants_check(S) || omega_check(S)) return 1;
    const uint32_t labels = 12 * test_scale;
    for (uint32_t i = 0; i < labels; i++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        const part_t P = part_random(S, &rng, level_random(S, &rng));
        if (part_check(S, &rng, &P)) {
            fprintf(stderr, "part: level %u, %u digits, top X word %" PRIx64 "\n", P.level, P.nd, P.x.w[LIMDD_PAULI_WORDS - 1]);
            return 1;
        }
        FRAME_CLOSE(f);
    }
    if (l8_one_word(S, &rng) || l8_raw_masks(S, &rng)) return 1;
    for (uint32_t i = 0; i < 3 * test_scale; i++)
        if (l8_build(S, &rng)) return 1;
    if (l8_build_example(S)) return 1;
    test_assert(glimdd_scratch_depth() == 0);
    return 0;
}

/* The sessions' n: small, at a word's end, and past it where the width has more. */
static uint32_t
grid_ns(uint32_t *ns)
{
    uint32_t count = 0;
    ns[count++] = 1;
    ns[count++] = 5;
    ns[count++] = 64;
    if (TEST_MAX_QUBITS >= 66) ns[count++] = 66;
    if (TEST_MAX_QUBITS >= 128) ns[count++] = 128;
    if (TEST_MAX_QUBITS > 128) ns[count++] = TEST_MAX_QUBITS;
    return count;
}

static int
l8_grid(void)
{
    uint32_t ns[6];
    const uint32_t nns = grid_ns(ns);
    uint32_t sessions = 0, exact = 0;
    for (uint32_t k = 0; k < GRID_K; k++) {
        for (size_t iq = 0; iq < sizeof(grid_q) / sizeof(grid_q[0]); iq++) {
            const uint32_t q = grid_q[iq];
            for (uint32_t x = 0; x < 2; x++) {
                for (int backend = 0; backend < 2; backend++) {
                    const int be = backend == 0 ? COMP_HASHMAP : QISQ2_MAP;
                    if (be == QISQ2_MAP && 8 % q != 0) continue;
                    for (uint32_t in = 0; in < nns; in++) {
                        const session_t S = session_of(ns[in], k, q, x != 0, be, session_checks);
                        if (session_run(&S)) {
                            fprintf(stderr, "session n = %u, k = %u, q = %u, X %s, %s\n", ns[in], k, q, x != 0 ? "on" : "off",
                                    backend_name(be));
                            return 1;
                        }
                        sessions++;
                        if (be == QISQ2_MAP) exact++;
                    }
                }
            }
        }
    }
    /* That it saw what it is for. */
    test_assert(l8_with_x > 0 && l8_with_digits > 0 && l8_low > 0 && l8_x_and_digits > 0);
    if (TEST_MAX_QUBITS > 64) test_assert(l8_two_words > 0);
    printf("L8 grid: %u sessions, %u of them on qisq2; %" PRIu64 " labels, %" PRIu64 " with an X-part, %" PRIu64
           " in two words or more, %" PRIu64 " with digits, %" PRIu64 " with both, %" PRIu64 " with has_low; %" PRIu64
           " builds with inputs\n", sessions, exact, l8_labels, l8_with_x, l8_two_words, l8_with_digits, l8_x_and_digits, l8_low,
           build_cases);
    return 0;
}

/* --- L8 (b) past saturation: more than 2^14 digits at n = 64, k = 2 ---------------------------- */

static int
saturation_session(const session_t *S)
{
    uint64_t rng = S->seed ^ UINT64_C(0x7361747572);
    static const uint32_t sizes[] = { 16382, 16383, 16384, 17000 };
    for (size_t is = 0; is < sizeof(sizes) / sizeof(sizes[0]); is++) {
        const uint32_t nd = sizes[is], M = glimdd_level_M(0);
        test_assert(M == 43744);
        const glimdd_frame_t f = glimdd_scratch_open();
        part_t P = part_alloc(0, nd);
        /* Each mode in turn: no X-part, one word, every word. */
        if (S->x) {
            if (is % 3 == 1) glimdd_xmask_flip(&P.x, 3);
            if (is % 3 == 2) {
                for (uint32_t i = 0; i < S->n; i += 7) glimdd_xmask_flip(&P.x, i);
            }
        }
        /* From the head of the layout only top digits, so has_low = 0; from its tail every arity. */
        for (uint32_t i = 0; i < nd; i++) {
            glimdd_set_t a;
            glimdd_col_set(0, is % 2 == 0 ? M - 1 - i : i, &a);
            part_add(&P, &a, 1 + (uint32_t)rnd_below(&rng, S->q - 1));
        }
        if (part_check(S, &rng, &P)) {
            fprintf(stderr, "saturation at %u digits\n", nd);
            return 1;
        }
        FRAME_CLOSE(f);
    }
    return 0;
}

static int
l8_saturation(void)
{
    uint32_t count = 0;
    for (uint32_t x = 0; x < 2; x++) {
        session_t S = session_of(64, 2, 3, x != 0, COMP_HASHMAP, saturation_session);
        S.body = (size_t)1 << 19;
        if (session_run(&S)) return 1;
        count++;
    }
    /* And on exact weights, where the digits are another q's. */
    session_t S = session_of(64, 2, 8, true, QISQ2_MAP, saturation_session);
    S.body = (size_t)1 << 19;
    if (session_run(&S)) return 1;
    count++;
    printf("L8 past saturation: %u sessions, labels of up to 17000 digits at n = 64, k = 2\n", count);
    return 0;
}

/* --- The top of q's range --------------------------------------------------------------- */

static int
top_q_session(const session_t *S)
{
    uint64_t rng = S->seed ^ S->q;
    test_assert(glimdd_session.Z.N == S->q);
    if (constants_check(S) || omega_check(S)) return 1;
    /* The largest digit, in a cell's field beside the X flag. */
    for (uint32_t i = 0; i < 8; i++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        part_t P = part_alloc(0, 8);
        x_random(S, &rng, 0, &P.x);
        for (uint32_t j = 0; j < 8; j++) {
            const glimdd_set_t a = set_first(j, 1);
            part_add(&P, &a, S->q - 1);
        }
        if (part_check(S, &rng, &P)) return 1;
        FRAME_CLOSE(f);
    }
    return 0;
}

static int
l8_top_q(void)
{
    static const uint32_t qs[] = { 65536, 65535, 16, 9 };
    for (size_t i = 0; i < sizeof(qs) / sizeof(qs[0]); i++) {
        session_t S = session_of(16, 1, qs[i], true, COMP_HASHMAP, top_q_session);
        S.weights = (size_t)1 << 19;
        if (session_run(&S)) return 1;
    }
    printf("L8 at the top of q's range: q in {65536, 65535, 16, 9}\n");
    return 0;
}

/* --- Beyond the grid of 5.2: labels at k = 3 to 6, the rest of 0.3's range ------------------- */

static uint64_t arity_labels = 0, arity_runs = 0;

/*
 * All of a grid session; and for each arity a run of neighbouring columns, sets that differ in their
 * last qubit only, so that a key's lowest field decides between them. At arity r that is the field
 * of a_r, which at r > 3 a key's top 32 bits do not hold.
 */
static int
arity_session(const session_t *S)
{
    uint64_t rng = S->seed ^ ((uint64_t)S->n << 40) ^ ((uint64_t)S->k << 32) ^ ((uint64_t)S->q << 16) ^ (S->x ? 2 : 0);
    if (session_checks(S)) return 1;
    for (uint32_t r = S->k + 1; r >= 1; r--) {
        const uint32_t level = (uint32_t)rnd_below(&rng, S->n - (S->k + 1) + 1);
        const uint32_t from = glimdd_level_off(level, r), to = glimdd_level_off(level, r - 1);
        const uint32_t count = to - from < PART_MAX ? to - from : PART_MAX;
        test_assert(count >= 1);
        const uint32_t first = from + (uint32_t)rnd_below(&rng, to - from - count + 1);
        const glimdd_frame_t f = glimdd_scratch_open();
        part_t P = part_alloc(level, count);
        x_random(S, &rng, level, &P.x);
        /* From the last to the first, so that make must sort them. */
        for (uint32_t i = count; i-- > 0;) {
            glimdd_set_t a;
            glimdd_col_set(level, first + i, &a);
            test_assert(a.r == r);
            part_add(&P, &a, digit_random(S, &rng));
        }
        if (part_check(S, &rng, &P)) {
            fprintf(stderr, "a run of %u columns of arity %u at level %u\n", count, r, level);
            return 1;
        }
        FRAME_CLOSE(f);
        arity_runs++;
    }
    arity_labels += 12 * test_scale;
    return 0;
}

static int
l8_arity(void)
{
    /* At n = 64, k <= 6, and at n = 128, k <= 4 (design 0.3). */
    static const struct { uint32_t n, k; } grid[] = {
        { 16, 3 }, { 16, 4 }, { 16, 5 }, { 16, 6 }, { 64, 3 }, { 64, 4 }, { 64, 5 }, { 64, 6 }, { 128, 3 }, { 128, 4 },
    };
    static const uint32_t qs[] = { 2, 3, 8 };
    uint32_t sessions = 0, largest = 0;
    for (size_t i = 0; i < sizeof(grid) / sizeof(grid[0]); i++) {
        if (grid[i].n > TEST_MAX_QUBITS) continue;
        for (size_t iq = 0; iq < sizeof(qs) / sizeof(qs[0]); iq++) {
            for (uint32_t x = 0; x < 2; x++) {
                const session_t S = session_of(grid[i].n, grid[i].k, qs[iq], x != 0, COMP_HASHMAP, arity_session);
                if (session_run(&S)) {
                    fprintf(stderr, "session n = %u, k = %u, q = %u, X %s\n", grid[i].n, grid[i].k, qs[iq], x != 0 ? "on" : "off");
                    return 1;
                }
                sessions++;
                if (grid[i].n > largest) largest = grid[i].n;
            }
        }
    }
    printf("L8 beyond the grid: %u sessions at k = 3 to 6, n up to %u: %" PRIu64 " random labels, %" PRIu64 " runs of neighbouring sets\n",
           sessions, largest, arity_labels, arity_runs);
    return 0;
}

/* --- Indices past 32 bits: the 40-bit tails of 2.2, the index field of 2.3 ---------------------- */

/*
 * What a word holds needs no table of that size: an index is a number to the routines that only pass it
 * on. So these run everywhere, on cells whose tails lead nowhere, which nothing here follows.
 */
static int
wide_fields_session(const session_t *S)
{
    static const uint64_t wide[] = { UINT64_C(1) << 32, (UINT64_C(1) << 32) + 5, (UINT64_C(1) << 39) + 5, (UINT64_C(1) << 40) - 1 };
    const uint32_t xw = (S->n - 1) / 64, last = LIMDD_PAULI_WORDS - 1, digit = S->q - 1;
    const glimdd_set_t a0 = set_first(0, 1), a1 = set_first(1, 1);
    const uint64_t key0 = glimdd_set_skey(&a0), key1 = glimdd_set_skey(&a1);
    const uint64_t flag = UINT64_C(0x800000);
    for (size_t i = 0; i < sizeof(wide) / sizeof(wide[0]); i++) {
        const uint64_t t = wide[i];

        /* The accessors, on a cell as its two words. */
        const glimdd_cell_t xc = { 5, (flag | last) << 40 | t }, dc = { key0, (uint64_t)digit << 40 | t };
        test_assert(glimdd_cell_is_x(xc) && glimdd_cell_tail(xc) == t && glimdd_cell_xword(xc) == last && glimdd_cell_mask(xc) == 5);
        test_assert(!glimdd_cell_is_x(dc) && glimdd_cell_tail(dc) == t && glimdd_cell_key(dc) == key0 && glimdd_cell_digit(dc) == digit);

        /* A row word. */
        const uint64_t word = glimdd_rowword(digit, t);
        test_assert(word == ((uint64_t)digit << 40 | t) && glimdd_rowword_body(word) == t && glimdd_rowword_phase(word) == digit);

        /* A label's bucket holds the index beside its summary, and with_weight keeps both. */
        const uint32_t want = (9u << 16) | (1u << 15) | (1u << 14) | 21u;
        const LIMDD_LIM l = glimdd_lim_intern(t, want, EVBDD_MIN_ONE);
        const LIMDD_LIM l2 = limdd_group->with_weight(l, EVBDD_ONE);
        const LIMDD_LIM both[2] = { l, l2 };
        for (uint32_t j = 0; j < 2; j++) {
            uint32_t top, nnz;
            bool has_x, has_low;
            glimdd_lim_summary(both[j], &top, &has_x, &has_low, &nnz);
            test_assert(glimdd_lim_body(both[j]) == t);
            test_assert(top == 9 && has_x && has_low && nnz == 21);
        }

        /* An X cell of the last word: the walks of the X cells give its tail unread. */
        int created = 0;
        const uint64_t cell = glimdd_lookup(glimdd_session.body, "body", 5, (flag | last) << 40 | t, &created);
        test_assert(created == 1);
        test_assert(glimdd_body_digit_head(cell) == t);

        /* build compares and passes on the cells of its inputs, and reads none. */
        uint64_t ikey[1] = { key1 }, icell[1] = { t };
        glimdd_dig_t idig[1] = { (glimdd_dig_t)digit };
        glimdd_sparse_t I;
        memset(&I, 0, sizeof(I));
        I.n = 1;
        I.key = ikey;
        I.dig = idig;
        I.cell = icell;
        I.x.w[xw] = 5;
        I.xcell[xw] = (UINT64_C(1) << 39) + 77;
        const glimdd_sparse_t *const in[1] = { &I };
        glimdd_xmask_t x;
        memset(&x, 0, sizeof(x));
        x.w[xw] = 5;
        uint64_t w0, w1;

        /* The input's digits give t. An X cell whose tail has t's low 32 bits and not t: no reuse. */
        I.xtail[xw] = t & UINT64_C(0xffffffff);
        COUNT_OPEN();
        uint64_t head = glimdd_body_build(&x, 1, ikey, idig, in, 1);
        COUNT_IS(1, 0);
        test_assert(head != I.xcell[xw]);
        glimdd_body_cell(head, &w0, &w1);
        test_assert(w0 == 5 && w1 == ((flag | xw) << 40 | t));

        /* Its tail is t: reuse, and no lookup. */
        I.xtail[xw] = t;
        COUNT_OPEN();
        head = glimdd_body_build(&x, 1, ikey, idig, in, 1);
        COUNT_IS(0, 0);
        test_assert(head == I.xcell[xw]);

        /* A digit consed on t. */
        const uint64_t key2[2] = { key0, key1 };
        const glimdd_dig_t dig2[2] = { 1, (glimdd_dig_t)digit };
        glimdd_xmask_t none;
        memset(&none, 0, sizeof(none));
        COUNT_OPEN();
        head = glimdd_body_build(&none, 2, key2, dig2, in, 1);
        COUNT_IS(1, 0);
        glimdd_body_cell(head, &w0, &w1);
        test_assert(w0 == key0 && w1 == (UINT64_C(1) << 40 | t));
    }
    return 0;
}

/*
 * And on real cells, of a table of 2^33 buckets or more: each worker's regions start at its share of the
 * table (sylvan_table.c, claim_data_bucket), so worker 1 of 2 makes indices from half way. All the virtual
 * memory such a table asks for need not be there, so nothing here may walk a bitmap.
 */
#define HIGH_LABELS 48

static struct {
    int rc;
    const session_t *S;
    uint64_t max_body, max_lim;
    LIMDD_LIM label[HIGH_LABELS];
} high;

static int
high_on_worker(const session_t *S)
{
    uint64_t rng = S->seed ^ UINT64_C(0x68696768) ^ S->body;
    for (uint32_t t = 0; t < HIGH_LABELS; t++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        const part_t P = part_random(S, &rng, level_random(S, &rng));
        const LIMDD_LIM l = glimdd_lim_make(&P.x, P.nd, P.key, P.dig, EVBDD_ONE);
        const uint64_t body = glimdd_lim_body(l);
        if (body > high.max_body) high.max_body = body;
        if (l > high.max_lim) high.max_lim = l;
        high.label[t] = l;
        if (part_check(S, &rng, &P)) return 1;
        if (t % 4 == 0 && l8_build(S, &rng)) return 1;
        FRAME_CLOSE(f);
    }
    return 0;
}

VOID_TASK_0(high_task)
{
    if (lace_get_worker()->worker == 1) high.rc = high_on_worker(high.S);
}

static int
high_session(const session_t *S)
{
    high.rc = 1;
    high.S = S;
    TOGETHER(high_task);
    test_assert(high.rc == 0);
    test_assert(high.max_body >= S->body / 2);
    test_assert(high.max_lim >= S->lim / 2 && high.max_lim < LIMDD_LIM_MAX);

    /* The collector's walk, past 32 bits: half the labels marked, each cell of theirs marked, and the others' buckets not. */
    const limdd_group_t *const g = limdd_group;
    llmsset_t const body = glimdd_session.body;
    g->gc_clear();
    for (uint32_t t = 0; t < HIGH_LABELS; t += 2) g->gc_mark_lim(high.label[t]);
    uint32_t walked = 0, unmarked = 0;
    for (uint32_t t = 0; t < HIGH_LABELS; t += 2) {
        test_assert(llmsset_is_marked(glimdd_session.lim, high.label[t]));
        uint64_t w0, w1;
        for (uint64_t i = glimdd_lim_body(high.label[t]); i != 0; i = w1 & UINT64_C(0xffffffffff)) {
            test_assert(llmsset_is_marked(body, i));
            glimdd_body_cell(i, &w0, &w1);
            walked++;
        }
    }
    for (uint32_t t = 1; t < HIGH_LABELS; t += 2) unmarked += llmsset_is_marked(glimdd_session.lim, high.label[t]) == 0;
    test_assert(walked > 0 && unmarked > 0);
    printf("L8 past 32 bits: tables of 2^%d, 2^%d and 2^%d buckets: largest body index %#" PRIx64 ", largest handle %#" PRIx64 ", %u marked cells walked\n",
           ctz_uint64(S->body), ctz_uint64(S->lim), ctz_uint64(S->stab), high.max_body, high.max_lim, walked);
    return 0;
}

/* A session that must pass, in a child, as its tables' size is more than a refusal should cost the test. */
static void
session_must_pass(const void *arg)
{
    if (session_run((const session_t *)arg)) _exit(5);
    fflush(stdout);
}

static int
l8_wide(void)
{
    {
        const session_t S = session_of(TEST_MAX_QUBITS, 1, 8, true, COMP_HASHMAP, wide_fields_session);
        if (session_run(&S)) return 1;
    }
    uint32_t ran = 0, refused = 0;
    /* The largest of 0.3 is among them, all three tables at their exact limits. Without mmap the tables would be written out. */
    static const struct { int body, lim, stab; } sizes[] = { { 33, 32, 14 }, { 40, 32, 40 } };
    for (size_t i = 0; SYLVAN_USE_MMAP && i < sizeof(sizes) / sizeof(sizes[0]); i++) {
        session_t S = session_of(TEST_MAX_QUBITS, 1, 8, true, COMP_HASHMAP, high_session);
        S.workers = 2;
        S.huge = true;
        S.body = (size_t)1 << sizes[i].body;
        S.lim = (size_t)1 << sizes[i].lim;
        S.stab = (size_t)1 << sizes[i].stab;
        int st = 0;
        if (child_wait(session_must_pass, &S, &st)) return 1;
        if (WIFEXITED(st) && WEXITSTATUS(st) == 0 && child_said[0] == '\0') {
            ran++;
        } else if (WIFEXITED(st) && WEXITSTATUS(st) == 1 && strstr(child_said, "Unable to allocate memory") != NULL) {
            /* llmsset_create's own stop, as overcommit on Linux may refuse so much at once. */
            printf("L8 past 32 bits: NOT RUN at tables of 2^%d, 2^%d and 2^%d buckets, the system gives no such virtual memory\n",
                   sizes[i].body, sizes[i].lim, sizes[i].stab);
            refused++;
        } else {
            fprintf(stderr, "L8 past 32 bits: wait status %d, it said:\n%s\n", st, child_said);
            return 1;
        }
    }
    printf("L8 past 32 bits: the fields at 4 indices, and sessions on real cells: %u run, %u refused by the system%s\n", ran, refused,
           SYLVAN_USE_MMAP ? "" : ", none tried without mmap");
    return 0;
}

/* --- Workers, codecs and the session's sizes ----------------------------------------------- */

static int
small_session(const session_t *S)
{
    if (constants_check(S)) return 1;
    /* A frame on this worker, for the session's quit to free. */
    uint64_t rng = S->seed;
    const glimdd_frame_t f = glimdd_scratch_open();
    const part_t P = part_random(S, &rng, 0);
    if (part_check(S, &rng, &P)) return 1;
    FRAME_CLOSE(f);
    /* For the next session's init to switch off, which constants_check sees. */
    glimdd_set_dual_storage(true);
    test_assert(glimdd_session.dual_storage);
    return 0;
}

/* A Pauli session after a glimdd session: the session's quit put everything back [P6, P7]. */
TASK_0(int, pauli_task)
{
    test_assert(limdd_group == &limdd_group_pauli && LIMDD_LIM_IDENTITY == 0 && LIMDD_LIM_ZERO == 0);
    limdd_nodes_init(8, (size_t)1 << 14, (size_t)1 << 14, (size_t)1 << 14, (size_t)1 << 14);
    test_assert(limdd_group == &limdd_group_pauli && LIMDD_LIM_IDENTITY != 0 && LIMDD_LIM_ZERO != 0);
    test_assert(limdd_lim_weight(LIMDD_LIM_IDENTITY) == EVBDD_ONE);
    limdd_nodes_quit();
    test_assert(LIMDD_LIM_IDENTITY == 0 && LIMDD_LIM_ZERO == 0);
    return 0;
}

static int
pauli_session(void)
{
    lace_start(1, 0);
    sylvan_set_sizes(1LL << 14, 1LL << 14, 1LL << 14, 1LL << 14);
    sylvan_init_package();
    qsylvan_init_simulator((size_t)1 << 14, (size_t)1 << 14, -1, COMP_HASHMAP, NORM_LOW);
    const int rc = RUN(pauli_task);
    sylvan_quit();
    lace_stop();
    return rc;
}

static int
sessions_shapes(void)
{
    /* Sessions in a row on 1 to 16 workers, at the least table sizes of 0.3 or, as llmsset takes
     * powers of two only, at the next one. */
    static const struct { unsigned workers; size_t least; } shapes[] = {
        { 1, 4096 }, { 2, 4096 }, { 8, 4096 }, { 9, 8192 }, { 16, 8192 },
    };
    for (size_t i = 0; i < sizeof(shapes) / sizeof(shapes[0]); i++) {
        session_t S = session_of(8, 1, 4, true, COMP_HASHMAP, small_session);
        S.workers = shapes[i].workers;
        S.body = S.lim = S.stab = shapes[i].least;
        if (session_run(&S)) return 1;
    }
    if (pauli_session()) return 1;
    /* n = 0: 0.3 has no lower limit, and there is nothing to act on. */
    {
        const session_t S = session_of(0, 0, 2, true, COMP_HASHMAP, small_session);
        if (session_run(&S)) return 1;
    }
    /* The codec loop of design 1.5: one session per codec, each a full table. */
    for (uint32_t c = 0; c < GLIMDD_BODY_CODECS; c++) {
        glimdd_group_set_codec(c);
        const session_t S = session_of(8, 2, 8, true, QISQ2_MAP, session_checks);
        if (session_run(&S)) return 1;
    }
    glimdd_group_set_codec(0);
    printf("Sessions on 1 to 16 workers at the least table sizes, a Pauli session between them, at n = 0; %d codec(s)\n",
           GLIMDD_BODY_CODECS);
    return 0;
}

/* --- The counters between threads, and what quit frees --------------------------------------- */

#ifndef NDEBUG
/* D33: a thread's counters are its own. Each round runs on one of two workers, with a barrier between rounds. */
static int counters_rc;

static int
counters_round(uint32_t round, uint32_t me)
{
    if (me != round % 2) return 0;
    /* What each does: another count of lookups and of reads, so that one thread's numbers do not pass for the other's. */
    const uint32_t digits = me == 0 ? 3 : 5, reads = me == 0 ? 1 : 2;
    if (round < 2) {
        test_assert(glimdd_count_lookups() == 0 && glimdd_count_reads() == 0);
        glimdd_count_reset();
        uint64_t key[5];
        glimdd_dig_t dig[5];
        for (uint32_t i = 0; i < digits; i++) {
            const glimdd_set_t a = set_first(i, 1);
            key[i] = glimdd_set_skey(&a);
            dig[i] = 1;
        }
        glimdd_xmask_t x;
        memset(&x, 0, sizeof(x));
        const uint64_t body = glimdd_body_make(&x, digits, key, dig);
        for (uint32_t i = 0; i < reads; i++) (void)glimdd_cell_read(body);
    }
    /* Then, and after the other's round. */
    test_assert(glimdd_count_lookups() == digits && glimdd_count_reads() == reads);
    return 0;
}

VOID_TASK_1(counters_task, uint32_t, round)
{
    if (counters_round(round, (uint32_t)lace_get_worker()->worker)) counters_rc = 1;
}

static int
counters_session(const session_t *S)
{
    (void)S;
    counters_rc = 0;
    for (uint32_t round = 0; round < 4; round++) TOGETHER(counters_task, round);
    test_assert(counters_rc == 0);
    return 0;
}
#endif

/*
 * What quit frees: the arena of each worker and the omega table. The session's record says nothing of
 * it, as its pointer is zero with or without a free. So by what the heap holds, over sessions that
 * leave it a megabyte or more if they keep either. On Linux the CI job's LeakSanitizer sees these; on
 * macOS Apple's ASan has no leak detection, so this asks the allocator, as macOS and ASan have a call for it.
 */
#if defined(__APPLE__)
#ifdef TEST_ASAN
extern size_t __sanitizer_get_current_allocated_bytes(void);
#endif

static uint64_t
heap_in_use(void)
{
#ifdef TEST_ASAN
    return __sanitizer_get_current_allocated_bytes();
#else
    malloc_statistics_t st;
    malloc_zone_statistics(NULL, &st);
    return st.size_in_use;
#endif
}

VOID_TASK_0(quit_frees_task)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    (void)glimdd_scratch_alloc((size_t)4 << 20);
    glimdd_scratch_close(f);
}

static int
quit_frees_session(const session_t *S)
{
    (void)S;
    TOGETHER(quit_frees_task);
    return 0;
}

static int
quit_frees(void)
{
    session_t S = session_of(4, 0, 65536, true, COMP_HASHMAP, quit_frees_session);
    S.workers = 2;
    S.weights = (size_t)1 << 19;
    /* The first for what stays after any session. */
    if (session_run(&S)) return 1;
    const uint64_t before = heap_in_use();
    test_assert(before > 0);
    for (uint32_t i = 0; i < 4; i++)
        if (session_run(&S)) return 1;
    const uint64_t after = heap_in_use();
    if (after >= before + ((uint64_t)1 << 20)) {
        fprintf(stderr, "4 sessions left the heap holding %" PRIu64 " bytes more\n", after - before);
    }
    test_assert(after < before + ((uint64_t)1 << 20));
    printf("What quit frees: 4 sessions of q = 65536 with arenas of 4 MiB on 2 workers, the heap in use %" PRIu64 " to %" PRIu64 " bytes\n", before, after);
    return 0;
}
#else
static int
quit_frees(void)
{
    printf("What quit frees: only by LeakSanitizer on this system\n");
    return 0;
}
#endif

/* --- The collector's label entries, as far as they go without a rehash ----------------------- */

/* Mark, count, and end the session: without step S8's rehash nothing can be interned after gc_clear. */
static int
gc_entries_session(const session_t *S)
{
    const limdd_group_t *const g = limdd_group;
    uint64_t rng = S->seed;
    const glimdd_frame_t f = glimdd_scratch_open();

    /* A digit list, under two X-parts, and a label of its own, to be swept. */
    part_t A = part_alloc(0, 4), B = part_alloc(0, 4), C = part_alloc(0, 1);
    for (uint32_t j = 0; j < 3; j++) {
        const glimdd_set_t a = set_first(j, 1);
        part_add(&A, &a, 1);
        part_add(&B, &a, 1);
    }
    const glimdd_set_t last = set_first(S->n - 1, 1);
    part_add(&C, &last, 1);
    x_random(S, &rng, 0, &C.x);
    if (S->x) {
        glimdd_xmask_flip(&A.x, 0);
        glimdd_xmask_flip(&B.x, 1);
#if LIMDD_PAULI_WORDS >= 2
        if (S->n > 64) {
            glimdd_xmask_flip(&A.x, 64);
            glimdd_xmask_flip(&B.x, 65);
        }
#endif
    }
    const LIMDD_LIM la = glimdd_lim_make(&A.x, A.nd, A.key, A.dig, EVBDD_ONE);
    /* Three scalars, as without X the two bodies are one. */
    const EVBDD_WGT third = S->backend == QISQ2_MAP ? qisq2_lookup(1, 2, 0, 1, 0, 1, 0, 1) : complex_lookup(0.5, 0.0);
    const LIMDD_LIM lb = glimdd_lim_make(&B.x, B.nd, B.key, B.dig, third);
    const LIMDD_LIM la2 = g->with_weight(la, EVBDD_MIN_ONE);
    const LIMDD_LIM lc = glimdd_lim_make(&C.x, C.nd, C.key, C.dig, EVBDD_ONE);
    test_assert(la != lb && la != la2 && lb != la2 && la != lc);
    FRAME_CLOSE(f);

    /* A cell of the stab table, for gc_clear to see: its lookup is the checked one, and no body's. */
    size_t b, l, s;
    int created = 0;
    COUNT_OPEN();
    const uint64_t cell = glimdd_lookup(glimdd_session.stab, "stab", 5, 7, &created);
    COUNT_IS(0, 0);
    test_assert(cell >= 2 && created == 1);
    test_assert(glimdd_lookup(glimdd_session.stab, "stab", 5, 7, &created) == cell && created == 0);
    glimdd_table_counts(&b, &l, &s);
    test_assert(l >= 6 && b >= 3 && s == 1);

    /* The collector's order: clear, IDENTITY and ZERO, then the live labels. */
    COUNT_OPEN();
    g->gc_clear();
    COUNT_IS(0, 0);
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == 0 && l == 0 && s == 0);
    g->gc_mark_lim(LIMDD_LIM_IDENTITY);
    g->gc_mark_lim(LIMDD_LIM_ZERO);
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == 0 && l == 2 && s == 0);

    /* 0 marks nothing. */
    g->gc_mark_lim(0);
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == 0 && l == 2);

    /* A label marks its X cells and its digit cells, as tails: no read is counted. */
    const uint32_t xa = S->x ? (S->n > 64 && LIMDD_PAULI_WORDS >= 2 ? 2 : 1) : 0;
    COUNT_OPEN();
    g->gc_mark_lim(la);
    COUNT_IS(0, 0);
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == xa + 3 && l == 3);
    /* Seen: nothing new. */
    g->gc_mark_lim(la);
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == xa + 3 && l == 3);
    /* Another label on the same body: its bucket only. */
    g->gc_mark_lim(la2);
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == xa + 3 && l == 4);
    /* The same digit list under another X-part: only its X cells are new. */
    g->gc_mark_lim(lb);
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == 2 * xa + 3 && l == 5);
    /* A stab cell marked, as the walk of step S7 will: gc_clear took the count to 0 above. */
    test_assert(llmsset_mark(glimdd_session.stab, cell) == 1);
    glimdd_table_counts(&b, &l, &s);
    test_assert(s == 1);
    /* And a sweep frees nothing in any of the three, with nothing on the heap. */
    g->gc_sweep();
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == 2 * xa + 3 && l == 5 && s == 1);
    return 0;
}

static int
gc_entries(void)
{
    uint32_t count = 0;
    const uint32_t nmax = TEST_MAX_QUBITS >= 66 ? 66 : 8;
    for (uint32_t x = 0; x < 2; x++) {
        const session_t S = session_of(nmax, 0, 2, x != 0, COMP_HASHMAP, gc_entries_session);
        if (session_run(&S)) return 1;
        const session_t Se = session_of(8, 1, 4, x != 0, QISQ2_MAP, gc_entries_session);
        if (session_run(&Se)) return 1;
        count += 2;
    }
    printf("The collector's label entries: gc_clear, gc_mark_lim, gc_sweep in %u sessions\n", count);
    return 0;
}

/* --- L9: full tables, and init's limits ------------------------------------------------------- */

static void
session_in_child(const void *arg)
{
    (void)session_run((const session_t *)arg);
}

static void
no_such_codec(const void *arg)
{
    (void)arg;
    glimdd_group_set_codec(GLIMDD_BODY_CODECS);
}

/* In every mode at least a new cell a label, so 4096 labels overflow 4096 buckets. */
#define FILL_LABELS 4096

/* How many labels a fill finished, in memory shared with its parent, which reads it when the child has stopped. */
static volatile uint64_t *fill_made;

static int
fill_x_only(const session_t *S)
{
    const uint32_t last = (S->n - 1) / 64;
    for (uint64_t i = 1; i <= FILL_LABELS; i++) {
        glimdd_xmask_t x;
        memset(&x, 0, sizeof(x));
        if (S->mode != 1) x.w[0] = i;
        if (S->mode != 0) x.w[last] = i;
        (void)glimdd_lim_make(&x, 0, NULL, NULL, EVBDD_ONE);
        *fill_made = i;
    }
    return 0;
}

static int
fill_diagonal(const session_t *S)
{
    (void)S;
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    for (uint64_t i = 1; i <= FILL_LABELS; i++) {
        uint64_t key[16];
        glimdd_dig_t dig[16];
        uint32_t nd = 0;
        for (uint32_t j = 0; j < 13; j++) {
            if (((i >> j) & 1) != 0) {
                const glimdd_set_t a = set_first(j, 1);
                key[nd] = glimdd_set_skey(&a);
                dig[nd] = 1;
                nd++;
            }
        }
        (void)glimdd_lim_make(&x, nd, key, dig, EVBDD_ONE);
    }
    return 0;
}

static int
fill_scalars(const session_t *S)
{
    for (uint32_t i = 1; i <= FILL_LABELS; i++) {
        const EVBDD_WGT w = complex_lookup(1.0 + (double)i / 16.0, 0.0);
        if (S->mode == 0) (void)limdd_group->scalar(w);
        else (void)limdd_group->with_weight(LIMDD_LIM_IDENTITY, w);
        *fill_made = i;
    }
    return 0;
}

/* The numbers of the message in child_said: of <size> buckets, and <used> between the two bounds. */
static int
full_numbers(uint64_t least, uint64_t most, uint64_t size, const char *what)
{
    const char *const s = strstr(child_said, "table is full (");
    unsigned long long used = 0, of = 0;
    test_assert(s != NULL);
    test_assert(sscanf(s, "table is full (%llu of %llu buckets used)", &used, &of) == 2);
    if (used < least || used > most || of != size) {
        fprintf(stderr, "%s: wanted %" PRIu64 " to %" PRIu64 " of %" PRIu64 " buckets used; it said:\n%s\n", what, least, most, size, child_said);
        return 1;
    }
    return 0;
}


static int
l9_full_tables(void)
{
    uint32_t cases = 0;
    const uint32_t nmax = TEST_MAX_QUBITS;
    const uint32_t x_modes = TEST_MAX_QUBITS > 64 ? 3 : 1;
    const char *const body_full = "sylvan: glimdd body table is full (", *const lim_full = "sylvan: glimdd LIM table is full (";
    fill_made = (volatile uint64_t *)mmap(NULL, 4096, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANON, -1, 0);
    test_assert(fill_made != (volatile uint64_t *)MAP_FAILED);

    /* (a) A body table of 4096 buckets and a large LIM table: stage 2 of build meets it. */
    for (uint32_t mode = 0; mode < x_modes; mode++) {
        session_t S = session_of(nmax, 0, 2, true, COMP_HASHMAP, fill_x_only);
        S.body = 4096;
        S.lim = (size_t)1 << 16;
        S.mode = mode;
        *fill_made = 0;
        if (child_run(session_in_child, &S, 1, body_full, "L9 (a), a body table full of X cells")) return 1;
        /* The 2 reserved buckets and the cells of the labels it finished: one each, or two, and then the last may have made one. */
        const uint64_t cells = mode == 2 ? 2 * *fill_made : *fill_made;
        if (full_numbers(cells + 2, mode == 2 ? cells + 3 : cells + 2, 4096, "L9 (a), its numbers")) return 1;
        test_assert(*fill_made > 0);
        cases++;
    }

    /* (a) again with diagonal labels: stage 1 of build meets it. */
    {
        session_t S = session_of(nmax, 0, 2, false, COMP_HASHMAP, fill_diagonal);
        S.body = 4096;
        S.lim = (size_t)1 << 16;
        if (child_run(session_in_child, &S, 1, body_full, "L9 (a), a body table full of digit cells")) return 1;
        if (full_numbers(2048, 4096, 4096, "L9 (a), its numbers")) return 1;
        cases++;
    }

    /* (b) A LIM table of 4096 buckets and a large body table: the same X-only labels. */
    for (uint32_t mode = 0; mode < x_modes; mode++) {
        session_t S = session_of(nmax, 0, 2, true, COMP_HASHMAP, fill_x_only);
        S.body = (size_t)1 << 16;
        S.lim = 4096;
        S.mode = mode;
        *fill_made = 0;
        if (child_run(session_in_child, &S, 1, lim_full, "L9 (b), a LIM table full of X-only labels")) return 1;
        /* The 2 reserved buckets, IDENTITY and ZERO, and a bucket per label it finished. */
        if (full_numbers(*fill_made + 4, *fill_made + 4, 4096, "L9 (b), its numbers")) return 1;
        test_assert(*fill_made > 0);
        cases++;
    }

    /* (b) by the two routes with no make in them. */
    for (uint32_t mode = 0; mode < 2; mode++) {
        session_t S = session_of(8, 0, 2, true, COMP_HASHMAP, fill_scalars);
        S.lim = 4096;
        S.mode = mode;
        *fill_made = 0;
        if (child_run(session_in_child, &S, 1, lim_full, mode == 0 ? "L9 (b), by scalar" : "L9 (b), by with_weight")) return 1;
        if (full_numbers(*fill_made + 4, *fill_made + 4, 4096, "L9 (b), its numbers")) return 1;
        test_assert(*fill_made > 0);
        cases++;
    }
    test_assert(munmap((void *)fill_made, 4096) == 0);
    fill_made = NULL;

    /* (c) init with a table below the least size of 0.3. */
    static const struct { const char *name; size_t body, lim, stab; unsigned workers; } small[] = {
        { "body", 2048, 4096, 4096, 1 },
        { "LIM", 4096, 2048, 4096, 1 },
        { "stab", 4096, 4096, 2048, 1 },
        /* At 9 workers the least size is 4608, and at 16 it is 8192. */
        { "body", 4096, 8192, 8192, 9 },
        { "body", 4096, 8192, 8192, 16 },
        { "LIM", 8192, 4096, 8192, 16 },
        { "stab", 8192, 8192, 4096, 16 },
    };
    for (size_t i = 0; i < sizeof(small) / sizeof(small[0]); i++) {
        session_t S = session_of(8, 0, 2, true, COMP_HASHMAP, NULL);
        S.body = small[i].body;
        S.lim = small[i].lim;
        S.stab = small[i].stab;
        S.workers = small[i].workers;
        char want[128];
        snprintf(want, sizeof(want), "a glimdd %s table of %zu buckets is below the least size", small[i].name,
                 i < 3 ? (size_t)2048 : (size_t)4096);
        if (child_run(session_in_child, &S, 1, want, "L9 (c), a table below the least size")) return 1;
        cases++;
    }

    /* A size that is no power of two: llmsset_create's own stop, which init lets through. */
    {
        session_t S = session_of(8, 0, 2, true, COMP_HASHMAP, NULL);
        S.body = 5000;
        if (child_run(session_in_child, &S, 1, "not a power of 2", "L9 (c), a size that is no power of two")) return 1;
        cases++;
    }

    /* And above the largest, which allocates nothing either. */
    static const struct { const char *name; size_t body, lim, stab; } big[] = {
        { "body", (size_t)1 << 41, 4096, 4096 },
        { "LIM", 4096, (size_t)1 << 33, 4096 },
        { "stab", 4096, 4096, (size_t)1 << 41 },
    };
    for (size_t i = 0; i < sizeof(big) / sizeof(big[0]); i++) {
        session_t S = session_of(8, 0, 2, true, COMP_HASHMAP, NULL);
        S.body = big[i].body;
        S.lim = big[i].lim;
        S.stab = big[i].stab;
        char want[128];
        snprintf(want, sizeof(want), "a glimdd %s table of", big[i].name);
        if (child_run(session_in_child, &S, 1, want, "L9 (c), a table above the largest size")) return 1;
        if (child_run(session_in_child, &S, 1, "buckets is above the largest size", "L9 (c), its words")) return 1;
        cases += 2;
    }

    /*
     * Exactly the largest sizes pass, all three at once. So that this holds on a system that would not give so much virtual
     * memory, the next limit stops it: k, in the codec, before any table is made. A lower limit on any table says so instead.
     */
    {
        session_t S = session_of(8, GLIMDD_SET_MAX, 2, true, COMP_HASHMAP, NULL);
        S.body = (size_t)1 << 40;
        S.lim = (size_t)1 << 32;
        S.stab = (size_t)1 << 40;
        if (child_run(session_in_child, &S, 1, "k + 1", "L9 (c), tables of exactly the largest sizes")) return 1;
        cases++;
    }

    /*
     * A tolerance that merges powers of w_2q stops init. At the first two, w_2q itself stays apart from 1 and
     * others merge; at the last, some merge with 0. At the end one that merges none starts.
     */
    static const struct { uint32_t q; double tol; const char *text; } coarse[] = {
        { 16, 0.3, "sylvan: glimdd cannot tell w_32^" },
        { 65536, 4e-5, "sylvan: glimdd cannot tell w_131072^" },
        { 16, 0.5, "sylvan: glimdd cannot tell w_32^" },
        { 65536, 1e-4, "sylvan: glimdd cannot tell w_131072^" },
        { 3, 2.0, "from 0: the weight table's tolerance merges them" },
    };
    for (size_t i = 0; i < sizeof(coarse) / sizeof(coarse[0]); i++) {
        session_t S = session_of(4, 0, coarse[i].q, true, COMP_HASHMAP, NULL);
        S.tol = coarse[i].tol;
        S.weights = (size_t)1 << 19;
        if (child_run(session_in_child, &S, 1, coarse[i].text, "a tolerance that merges powers of w_2q")) return 1;
        cases++;
    }
    {
        session_t S = session_of(4, 0, 8, true, COMP_HASHMAP, NULL);
        S.tol = 0.5;
        if (child_run(session_must_pass, &S, 0, "", "a coarse tolerance that merges no power")) return 1;
        cases++;
    }

    /* The other limits of 0.3: q, the weights, and what the codec keeps. */
    {
        session_t S = session_of(8, 0, 0, true, COMP_HASHMAP, NULL);
        if (child_run(session_in_child, &S, 1, "q = 0", "q = 0")) return 1;
        S.q = 65537;
        if (child_run(session_in_child, &S, 1, "q <= 2^16", "q = 65537")) return 1;
        static const uint32_t not_exact[] = { 3, 5, 6, 7, 9, 12, 16, 65536 };
        for (size_t i = 0; i < sizeof(not_exact) / sizeof(not_exact[0]); i++) {
            S.q = not_exact[i];
            S.backend = QISQ2_MAP;
            if (child_run(session_in_child, &S, 1, "a q that divides 8", "qisq2 with a q that does not divide 8")) return 1;
            cases++;
        }
        S.q = 2;
        S.backend = COMP_HASHMAP;
        S.n = TEST_MAX_QUBITS + 1;
        if (child_run(session_in_child, &S, 1, "qubits", "too many qubits")) return 1;
        /* Past a byte and past 32 bits, which must not wrap on the way to the limit. */
        S.n = 8;
        S.wide_n = 256 + 8;
        if (child_run(session_in_child, &S, 1, "qubits", "n past a byte")) return 1;
        S.wide_n = ((size_t)1 << 32) + 8;
        if (child_run(session_in_child, &S, 1, "qubits", "n past 32 bits")) return 1;
        S.wide_n = 0;
        S.k = GLIMDD_SET_MAX;
        if (child_run(session_in_child, &S, 1, "k + 1", "k too large")) return 1;
        cases += 6;
        if (TEST_MAX_QUBITS >= 128) {
            S.n = 128;
            S.k = 5;
            if (child_run(session_in_child, &S, 1, "2^31", "M_0 of 2^31 or more")) return 1;
            cases++;
        }
    }

    if (child_run(no_such_codec, NULL, 1, "no codec", "a codec past the table")) return 1;
    cases++;
    printf("L9: %u cases in forked children, each with its exit status and message\n", cases);
    return 0;
}

/* --- The stubs of 4.2: each stops with a message naming its step, and steps S6 and S8 end the list --- */

static int stub_fprint_call(const session_t *S) { (void)S; limdd_group->fprint(stderr, LIMDD_LIM_IDENTITY); return 0; }

static int
stub_apply_call(const session_t *S)
{
    (void)S;
    uint64_t bits[LIMDD_PAULI_WORDS] = { 0 };
    (void)limdd_group->apply_basis(LIMDD_LIM_IDENTITY, 0, bits);
    return 0;
}

static int stub_mark_stab_call(const session_t *S) { (void)S; limdd_group->gc_mark_stab(2); return 0; }
static int stub_remap_call(const session_t *S) { (void)S; (void)limdd_group->gc_remap_weights(); return 0; }
static int stub_rehash_call(const session_t *S) { (void)S; limdd_group->gc_rehash(); return 0; }
static int stub_floors_call(const session_t *S) { (void)S; limdd_group->gc_floors(); return 0; }

static int
stubs_check(void)
{
    static const struct { int (*fn)(const session_t *); const char *text; } stubs[] = {
        { stub_fprint_call, "no fprint until step S6" },
        { stub_apply_call, "no apply_basis until step S6" },
        { stub_mark_stab_call, "no gc_mark_stab until step S8" },
        { stub_remap_call, "no gc_remap_weights until step S8" },
        { stub_rehash_call, "no gc_rehash until step S8" },
        { stub_floors_call, "no gc_floors until step S8" },
    };
    for (size_t i = 0; i < sizeof(stubs) / sizeof(stubs[0]); i++) {
        const session_t S = session_of(8, 0, 2, true, COMP_HASHMAP, stubs[i].fn);
        if (child_run(session_in_child, &S, 1, stubs[i].text, stubs[i].text)) return 1;
    }
    printf("The stubs of 4.2: %zu entries stop naming their step, in forked children\n", sizeof(stubs) / sizeof(stubs[0]));
    return 0;
}

/* --- Misuses, which only a Debug build's asserts see ------------------------------------- */

#ifndef NDEBUG
static void
on_abort(int sig)
{
    (void)sig;
    _exit(3);
}

#define MISUSE(name, ...)                                                                    \
    static void                                                                              \
    name(const void *arg)                                                                    \
    {                                                                                        \
        (void)arg;                                                                           \
        signal(SIGABRT, on_abort);                                                           \
        __VA_ARGS__                                                                          \
    }

MISUSE(mis_before_init, glimdd_sets_quit(); (void)glimdd_level_M(0);)
MISUSE(mis_level_past_n, glimdd_sets_init(4, 1); (void)glimdd_level_M(5);)
MISUSE(mis_off_past_block, glimdd_sets_init(4, 1); (void)glimdd_level_off(0, 3);)
MISUSE(mis_binom_past_n, glimdd_sets_init(4, 1); (void)glimdd_binom(5, 1);)
MISUSE(mis_binom_past_k, glimdd_sets_init(4, 1); (void)glimdd_binom(4, 3);)
MISUSE(mis_col_is_phase, glimdd_set_t a; glimdd_sets_init(4, 1); glimdd_col_set(0, glimdd_level_M(0), &a);)
MISUSE(mis_set_empty, const glimdd_set_t a = { 0, { 0 } }; glimdd_sets_init(4, 1); (void)glimdd_set_col(0, &a);)
MISUSE(mis_set_arity, const glimdd_set_t a = { 3, { 0, 1, 2 } }; glimdd_sets_init(4, 1); (void)glimdd_set_col(0, &a);)
MISUSE(mis_set_unsorted, const glimdd_set_t a = { 2, { 2, 1 } }; glimdd_sets_init(4, 1); (void)glimdd_set_col(0, &a);)
MISUSE(mis_set_repeat, const glimdd_set_t a = { 2, { 1, 1 } }; glimdd_sets_init(4, 1); (void)glimdd_set_col(0, &a);)
MISUSE(mis_set_past_n, const glimdd_set_t a = { 1, { 4 } }; glimdd_sets_init(4, 1); (void)glimdd_set_col(0, &a);)
MISUSE(mis_set_above_level, const glimdd_set_t a = { 1, { 1 } }; glimdd_sets_init(4, 1); (void)glimdd_set_col(2, &a);)
MISUSE(mis_key_empty, const glimdd_set_t a = { 0, { 0 } }; (void)glimdd_set_skey(&a);)
MISUSE(mis_key_kind0_set, glimdd_set_t a; glimdd_skey_set(UINT64_C(3) << 56, &a);)
MISUSE(mis_key_kind8_set, glimdd_set_t a; glimdd_skey_set((UINT64_C(3) << 56) | (UINT64_C(8) << 48), &a);)
MISUSE(mis_key_kind0_okey, (void)glimdd_skey_to_okey(UINT64_C(3) << 56);)
MISUSE(mis_key_kind8_okey, (void)glimdd_skey_to_okey((UINT64_C(3) << 56) | (UINT64_C(8) << 48));)
MISUSE(mis_key_kind0_arity, (void)glimdd_skey_arity(UINT64_C(3) << 56);)
MISUSE(mis_key_kind8_arity, (void)glimdd_skey_arity((UINT64_C(3) << 56) | (UINT64_C(8) << 48));)
MISUSE(mis_key_kind0_skey, (void)glimdd_okey_to_skey(UINT64_C(3) << 48);)
MISUSE(mis_key_kind8_skey, (void)glimdd_okey_to_skey((UINT64_C(8) << 56) | (UINT64_C(3) << 48));)

static glimdd_zn_t mis_Z;

static void
mis_open(void)
{
    zn_init(&mis_Z, 4);
    glimdd_sets_init(4, 1);
    (void)glimdd_scratch_open();
}

MISUSE(mis_mul_levels, mis_open(); glimdd_xel_t a = xel_alloc(0), b = xel_alloc(1); xel_mul(&mis_Z, &a, &a, &b);)
MISUSE(mis_mul_digit, mis_open(); glimdd_xel_t a = xel_alloc(0); a.d[0] = 4; xel_mul(&mis_Z, &a, &a, &a);)
MISUSE(mis_mul_phase, mis_open(); glimdd_xel_t a = xel_alloc(0); a.p = 8; xel_mul(&mis_Z, &a, &a, &a);)
MISUSE(mis_mul_x_above, mis_open(); glimdd_xel_t a = xel_alloc(1); a.x.w[0] = 1; xel_mul(&mis_Z, &a, &a, &a);)
MISUSE(mis_mul_x_past, mis_open(); glimdd_xel_t a = xel_alloc(0); a.x.w[0] = 16; xel_mul(&mis_Z, &a, &a, &a);)
MISUSE(mis_psi_r_above, mis_open(); glimdd_xel_t a = xel_alloc(1); glimdd_xmask_t r; memset(&r, 0, sizeof(r));
       r.w[0] = 1; (void)xel_psi_phi(&mis_Z, 1, a.d, &r, a.d);)
MISUSE(mis_dpow_x, mis_open(); glimdd_xel_t a = xel_alloc(0); a.x.w[0] = 1; xel_dpow(&mis_Z, &a, &a, 2);)
MISUSE(mis_row_odd, mis_open(); glimdd_xel_t a = xel_alloc(0); a.p = 1; glimdd_dig_t r[16]; xel_elem_row(&a, r);)
MISUSE(mis_row_x, mis_open(); glimdd_xel_t a = xel_alloc(0); a.x.w[0] = 1; glimdd_dig_t r[16]; xel_elem_row(&a, r);)
MISUSE(mis_tensor_levels, mis_open(); glimdd_xel_t a = xel_alloc(0), b = xel_alloc(2); xel_tensor(&a, &b);)
MISUSE(mis_tensor_bottom, mis_open(); glimdd_xel_t a = xel_alloc(4), b = xel_alloc(4); xel_tensor(&a, &b);)
MISUSE(mis_ctl_top, mis_open(); glimdd_xel_t a = xel_alloc(0), b = xel_alloc(1); b.d[0] = 1; xel_ctl(&a, &b);)
MISUSE(mis_ctl_odd, mis_open(); glimdd_xel_t a = xel_alloc(0), b = xel_alloc(1); b.p = 1; xel_ctl(&a, &b);)
MISUSE(mis_ctl_x, mis_open(); glimdd_xel_t a = xel_alloc(0), b = xel_alloc(1); b.x.w[0] = 2; xel_ctl(&a, &b);)
MISUSE(mis_node_row_top, mis_open(); glimdd_dig_t u[8] = { 0 }; glimdd_dig_t g[8] = { 1 }; glimdd_dig_t o[16];
       xel_node_row(&mis_Z, 0, u, g, o);)
MISUSE(mis_split_bottom, mis_open(); glimdd_xel_t a = xel_alloc(4); uint32_t t; xel_split(&a, &t, &a, &a);)
MISUSE(mis_split_levels, mis_open(); glimdd_xel_t a = xel_alloc(0), b = xel_alloc(1), c = xel_alloc(2);
       uint32_t t; xel_split(&a, &t, &b, &c);)
MISUSE(mis_copy_levels, mis_open(); glimdd_xel_t a = xel_alloc(0), b = xel_alloc(1); xel_copy(&a, &b);)
MISUSE(mis_alloc_no_frame, zn_init(&mis_Z, 4); glimdd_sets_init(4, 1); glimdd_scratch_close(glimdd_scratch_open());
       (void)xel_alloc(0);)

typedef struct {
    void (*body)(const void *);
    const char *text, *what;
} misuse_t;

static const misuse_t misuses[] = {
    { mis_before_init, "ready", "use before init" },
    { mis_level_past_n, "level <= sets.n", "a level past n" },
    { mis_off_past_block, "r <= sets.k + 1", "a block past k + 1" },
    { mis_binom_past_n, "i <= sets.n", "C(i, j) past n" },
    { mis_binom_past_k, "j <= sets.k + 1", "C(i, j) past k + 1" },
    { mis_col_is_phase, "c < sets.off", "the phase's column as a set" },
    { mis_set_empty, "sets_valid", "the empty set" },
    { mis_set_arity, "sets_valid", "a set of k + 2 qubits" },
    { mis_set_unsorted, "sets_valid", "an unsorted set" },
    { mis_set_repeat, "sets_valid", "a repeated qubit" },
    { mis_set_past_n, "sets_valid", "a qubit past n" },
    { mis_set_above_level, "sets_valid", "a qubit above the level" },
    { mis_key_empty, "a->r >= 1", "a key of the empty set" },
    { mis_key_kind0_set, "kind >= 1", "a key of kind 0 as a set" },
    { mis_key_kind8_set, "kind <= GLIMDD_SET_MAX", "a key of kind 8 as a set" },
    { mis_key_kind0_okey, ">= 1", "the okey of a key of kind 0" },
    { mis_key_kind8_okey, "<= GLIMDD_SET_MAX", "the okey of a key of kind 8" },
    { mis_key_kind0_arity, "kind >= 1", "the arity of a key of kind 0" },
    { mis_key_kind8_arity, "kind <= GLIMDD_SET_MAX", "the arity of a key of kind 8" },
    { mis_key_kind0_skey, "okey >> 56 >= 1", "the skey of an okey of kind 0" },
    { mis_key_kind8_skey, "okey >> 56 <= GLIMDD_SET_MAX", "the skey of an okey of kind 8" },
    { mis_mul_levels, "a->level == b->level", "a product across levels" },
    { mis_mul_digit, "xel_ok", "a digit of q" },
    { mis_mul_phase, "xel_ok", "a phase of 2q" },
    { mis_mul_x_above, "xel_ok", "x above the level" },
    { mis_mul_x_past, "xel_ok", "x past n" },
    { mis_psi_r_above, "xmask_inside", "r above the level" },
    { mis_dpow_x, "glimdd_xmask_is_zero", "a power of a non-diagonal element" },
    { mis_row_odd, "e->p % 2 == 0", "an odd phase as a row" },
    { mis_row_x, "glimdd_xmask_is_zero", "an X-part as a row" },
    { mis_tensor_levels, "e->level == l + 1", "I (x) e across two levels" },
    { mis_tensor_bottom, "e->level == l + 1", "I (x) e at the bottom" },
    { mis_ctl_top, "xel_in_Dk1", "ctl of a top digit" },
    { mis_ctl_odd, "xel_in_Dk1", "ctl of an odd phase" },
    { mis_ctl_x, "xel_in_Dk1", "ctl with an X-part" },
    { mis_node_row_top, "zn_red", "a node row of g with a top digit" },
    { mis_split_bottom, "l < n", "a split at the bottom" },
    { mis_split_levels, "gt->level == l + 1", "a split into another level" },
    { mis_copy_levels, "dst->level == src->level", "a copy across levels" },
    { mis_alloc_no_frame, "depth", "an element outside a frame" },
};

static int
l1_l2_misuses(void)
{
    const size_t n = sizeof(misuses) / sizeof(misuses[0]);
    for (size_t i = 0; i < n; i++)
        if (child_run(misuses[i].body, NULL, 3, misuses[i].text, misuses[i].what)) return 1;
    printf("L1, L2: %zu misuses\n", n);
    return 0;
}

/* In a session: each runs in a child, and stops at its assert. */
static glimdd_xmask_t mis_x;

static uint64_t
mis_key(uint32_t a, uint32_t b)
{
    glimdd_set_t s;
    memset(&s, 0, sizeof(s));
    s.a[0] = (uint8_t)a;
    s.a[1] = (uint8_t)b;
    s.r = b == UINT32_MAX ? 1 : 2;
    if (b == UINT32_MAX) s.a[1] = 0;
    return glimdd_set_skey(&s);
}

#define MIS_MAKE(name, key0, dig0, key1, dig1)                                               \
    static int                                                                               \
    name(const session_t *S)                                                                 \
    {                                                                                        \
        (void)S;                                                                             \
        const uint64_t key[2] = { (key0), (key1) };                                          \
        const glimdd_dig_t dig[2] = { (dig0), (dig1) };                                      \
        (void)glimdd_body_make(&mis_x, 2, key, dig);                                         \
        return 0;                                                                            \
    }

/* A session of n = 8, k = 1, q = 4 unless a row below says else. */
MIS_MAKE(mis_make_zero, mis_key(0, UINT32_MAX), 1, mis_key(1, UINT32_MAX), 0)
MIS_MAKE(mis_make_q, mis_key(0, UINT32_MAX), 1, mis_key(1, UINT32_MAX), 4)
MIS_MAKE(mis_make_twice, mis_key(0, UINT32_MAX), 1, mis_key(0, UINT32_MAX), 2)
MIS_MAKE(mis_make_kind0, mis_key(0, UINT32_MAX), 1, UINT64_C(3) << 56, 1)
MIS_MAKE(mis_make_past_n, mis_key(0, UINT32_MAX), 1, mis_key(8, UINT32_MAX), 1)
MIS_MAKE(mis_make_second_past_n, mis_key(0, UINT32_MAX), 1, mis_key(1, 8), 1)
MIS_MAKE(mis_make_field, mis_key(0, UINT32_MAX), 1, mis_key(1, UINT32_MAX) | UINT64_C(3), 1)
MIS_MAKE(mis_make_unsorted_set, mis_key(0, UINT32_MAX), 1, (UINT64_C(3) << 56) | (UINT64_C(6) << 48) | (UINT64_C(1) << 40), 1)

/* At k = 3, its session below: the fourth qubit of a set. */
MIS_MAKE(mis_make_fourth_qubit, mis_key(0, UINT32_MAX), 1, (UINT64_C(1) << 56) | (UINT64_C(4) << 48) | (UINT64_C(2) << 40) | (UINT64_C(4) << 32) | (UINT64_C(3) << 24), 1)

static int
mis_make_arity(const session_t *S)
{
    (void)S;
    const glimdd_set_t a = set_first(0, 3);
    const uint64_t key[1] = { glimdd_set_skey(&a) };
    const glimdd_dig_t dig[1] = { 1 };
    (void)glimdd_body_make(&mis_x, 1, key, dig);
    return 0;
}

static int
mis_make_x_past_n(const session_t *S)
{
    (void)S;
    glimdd_xmask_t x = mis_x;
    x.w[0] = UINT64_C(1) << 8;
    (void)glimdd_lim_make(&x, 0, NULL, NULL, EVBDD_ONE);
    return 0;
}

static int
mis_make_x_no_group(const session_t *S)
{
    (void)S;
    glimdd_xmask_t x = mis_x;
    x.w[0] = 1;
    (void)glimdd_lim_make(&x, 0, NULL, NULL, EVBDD_ONE);
    return 0;
}

static int
mis_build_unsorted(const session_t *S)
{
    (void)S;
    const uint64_t key[2] = { mis_key(1, UINT32_MAX), mis_key(0, UINT32_MAX) };
    const glimdd_dig_t dig[2] = { 1, 1 };
    (void)glimdd_body_build(&mis_x, 2, key, dig, NULL, 0);
    return 0;
}

/* A label with an X cell and a digit cell, and its two cells. */
static void
mis_cells(glimdd_cell_t *xc, glimdd_cell_t *dc)
{
    glimdd_xmask_t x = mis_x;
    x.w[0] = 1;
    const uint64_t key[1] = { mis_key(0, UINT32_MAX) };
    const glimdd_dig_t dig[1] = { 1 };
    const uint64_t body = glimdd_body_make(&x, 1, key, dig);
    *xc = glimdd_cell_read(body);
    *dc = glimdd_cell_read(glimdd_cell_tail(*xc));
}

#define MIS_CELL(name, expr)                                                                 \
    static int                                                                               \
    name(const session_t *S)                                                                 \
    {                                                                                        \
        (void)S;                                                                             \
        glimdd_cell_t xc, dc;                                                                \
        mis_cells(&xc, &dc);                                                                 \
        (void)(expr);                                                                        \
        return 0;                                                                            \
    }

MIS_CELL(mis_mask_of_digit, glimdd_cell_mask(dc))
MIS_CELL(mis_xword_of_digit, glimdd_cell_xword(dc))
MIS_CELL(mis_key_of_x, glimdd_cell_key(xc))
MIS_CELL(mis_digit_of_x, glimdd_cell_digit(xc))
MIS_CELL(mis_read_0, glimdd_cell_read(0))
MIS_CELL(mis_read_1, glimdd_cell_read(1))
MIS_CELL(mis_read_past, glimdd_cell_read(llmsset_get_size(glimdd_session.body)))
MIS_CELL(mis_read_free, glimdd_cell_read(1000))

static int mis_weight_0(const session_t *S) { (void)S; (void)limdd_group->weight(0); return 0; }
static int mis_body_past(const session_t *S) { (void)S; (void)glimdd_lim_body(llmsset_get_size(glimdd_session.lim)); return 0; }
static int mis_phase_q(const session_t *S) { (void)limdd_group->phase(S->q); return 0; }
static int mis_omega_2q(const session_t *S) { (void)glimdd_omega2q(2 * S->q); return 0; }
static int mis_omega_odd(const session_t *S) { (void)S; (void)glimdd_omega2q(3); return 0; }

static int
mis_to_lim_odd(const session_t *S)
{
    (void)S;
    (void)glimdd_scratch_open();
    glimdd_xel_t e = xel_alloc(0);
    e.p = 1;
    (void)xel_to_lim(&e, EVBDD_ONE);
    return 0;
}

static int
mis_from_lim_level(const session_t *S)
{
    (void)S;
    (void)glimdd_scratch_open();
    const uint64_t key[1] = { mis_key(1, UINT32_MAX) };
    const glimdd_dig_t dig[1] = { 1 };
    const LIMDD_LIM l = glimdd_lim_make(&mis_x, 1, key, dig, EVBDD_ONE);
    EVBDD_WGT w;
    (void)xel_from_lim(l, 2, &w);
    return 0;
}

static int
mis_row_with_x(const session_t *S)
{
    (void)S;
    (void)glimdd_scratch_open();
    glimdd_xel_t e = xel_alloc(0);
    e.x.w[0] = 1;
    (void)xel_to_body(&e, GLIMDD_WORD_ROW);
    return 0;
}

static int
mis_row_odd_phase(const session_t *S)
{
    (void)S;
    (void)glimdd_scratch_open();
    glimdd_xel_t e = xel_alloc(0);
    e.p = 1;
    (void)xel_to_body(&e, GLIMDD_WORD_ROW);
    return 0;
}

static int
mis_row_from_x_cell(const session_t *S)
{
    (void)S;
    (void)glimdd_scratch_open();
    glimdd_xmask_t x = mis_x;
    x.w[0] = 1;
    (void)xel_from_body(glimdd_body_make(&x, 0, NULL, NULL), GLIMDD_WORD_ROW, 0);
    return 0;
}

static int
mis_body_with_phase(const session_t *S)
{
    (void)S;
    (void)glimdd_scratch_open();
    (void)xel_from_body(glimdd_rowword(1, 0), GLIMDD_WORD_BODY, 0);
    return 0;
}

static int
mis_body_x_above(const session_t *S)
{
    (void)S;
    (void)glimdd_scratch_open();
    glimdd_xmask_t x = mis_x;
    x.w[0] = 1;
    (void)xel_from_body(glimdd_body_make(&x, 0, NULL, NULL), GLIMDD_WORD_FIBRE, 1);
    return 0;
}

static int
mis_body_digit_above(const session_t *S)
{
    (void)S;
    (void)glimdd_scratch_open();
    const uint64_t key[1] = { mis_key(0, UINT32_MAX) };
    const glimdd_dig_t dig[1] = { 1 };
    (void)xel_from_body(glimdd_body_make(&mis_x, 1, key, dig), GLIMDD_WORD_BODY, 1);
    return 0;
}

static int
mis_group_in_session(const session_t *S)
{
    const limdd_group_spec_t spec = { .k = S->k, .q = S->q, .x = S->x };
    (void)glimdd_group(spec);
    return 0;
}

typedef struct {
    int (*fn)(const session_t *);
    const char *text, *what;
    uint32_t q;
    bool x;
    int backend;
} session_misuse_t;

static const session_misuse_t session_misuses[] = {
    { mis_make_zero, "parts_of_session", "a digit of 0", 4, true, COMP_HASHMAP },
    { mis_make_q, "parts_of_session", "a digit of q", 4, true, COMP_HASHMAP },
    { mis_make_twice, "parts_of_session", "one set twice", 4, true, COMP_HASHMAP },
    { mis_make_kind0, "parts_of_session", "a key of kind 0", 4, true, COMP_HASHMAP },
    { mis_make_past_n, "parts_of_session", "a set past n", 4, true, COMP_HASHMAP },
    { mis_make_second_past_n, "parts_of_session", "a set's second qubit past n", 4, true, COMP_HASHMAP },
    { mis_make_field, "parts_of_session", "a key with a field past its arity", 4, true, COMP_HASHMAP },
    { mis_make_unsorted_set, "parts_of_session", "a key with its qubits unsorted", 4, true, COMP_HASHMAP },
    { mis_make_arity, "parts_of_session", "a set of k + 2 qubits", 4, true, COMP_HASHMAP },
    { mis_make_x_past_n, "parts_of_session", "an X-part past n", 4, true, COMP_HASHMAP },
    { mis_make_x_no_group, "parts_of_session", "an X-part in a group without X", 4, false, COMP_HASHMAP },
    { mis_build_unsorted, "parts_of_session", "a build out of order", 4, true, COMP_HASHMAP },
    { mis_mask_of_digit, "glimdd_cell_is_x(c)", "the mask of a digit cell", 4, true, COMP_HASHMAP },
    { mis_xword_of_digit, "glimdd_cell_is_x(c)", "the word index of a digit cell", 4, true, COMP_HASHMAP },
    { mis_key_of_x, "!glimdd_cell_is_x(c)", "the key of an X cell", 4, true, COMP_HASHMAP },
    { mis_digit_of_x, "!glimdd_cell_is_x(c)", "the digit of an X cell", 4, true, COMP_HASHMAP },
    { mis_read_0, "i >= 2", "a read of cell 0", 4, true, COMP_HASHMAP },
    { mis_read_1, "i >= 2", "a read of cell 1", 4, true, COMP_HASHMAP },
    { mis_read_past, "llmsset_get_size", "a read past the table", 4, true, COMP_HASHMAP },
    { mis_read_free, "llmsset_is_marked", "a read of a free bucket", 4, true, COMP_HASHMAP },
    { mis_weight_0, "l >= 2", "the scalar of handle 0", 4, true, COMP_HASHMAP },
    { mis_body_past, "llmsset_get_size", "the body of a handle past the table", 4, true, COMP_HASHMAP },
    { mis_phase_q, "j < glimdd_session.q", "phase(q)", 4, true, COMP_HASHMAP },
    { mis_omega_2q, "glimdd_session.q", "w_2q^2q", 4, true, COMP_HASHMAP },
    { mis_omega_odd, "w != EVBDD_ZERO", "an absent odd power", 8, true, QISQ2_MAP },
    { mis_to_lim_odd, "w != EVBDD_ZERO", "an odd p where the table lacks the odd powers", 8, true, QISQ2_MAP },
    { mis_from_lim_level, "top >= level", "a label above the level", 4, true, COMP_HASHMAP },
    { mis_row_with_x, "glimdd_xmask_is_zero", "a row with an X-part", 4, true, COMP_HASHMAP },
    { mis_row_odd_phase, "e->p % 2 == 0", "a row with an odd phase", 4, true, COMP_HASHMAP },
    { mis_row_from_x_cell, "glimdd_xmask_is_zero", "a row's body with an X cell", 4, true, COMP_HASHMAP },
    { mis_body_with_phase, "phase == 0", "a bare body with a phase word", 4, true, COMP_HASHMAP },
    { mis_body_x_above, "xmask_inside", "a fibre's X cell above its level", 4, true, COMP_HASHMAP },
    { mis_body_digit_above, "sets_valid", "a digit above the level", 4, true, COMP_HASHMAP },
    { mis_group_in_session, "limdd_group != g", "glimdd_group during its session", 4, true, COMP_HASHMAP },
};

static void
session_misuse_body(const void *arg)
{
    signal(SIGABRT, on_abort);
    (void)session_run((const session_t *)arg);
}

/* The session's quit took the codec's tables with it: "clear the static state", design 4.2. */
static void
after_session_body(const void *arg)
{
    signal(SIGABRT, on_abort);
    (void)session_run((const session_t *)arg);
    (void)glimdd_level_M(0);
}

static int
session_misuse_check(void)
{
    const size_t count = sizeof(session_misuses) / sizeof(session_misuses[0]);
    for (size_t i = 0; i < count; i++) {
        const session_misuse_t *m = &session_misuses[i];
        const session_t S = session_of(8, 1, m->q, m->x, m->backend, m->fn);
        if (child_run(session_misuse_body, &S, 3, m->text, m->what)) return 1;
    }
    const session_t Sk = session_of(8, 3, 4, true, COMP_HASHMAP, mis_make_fourth_qubit);
    if (child_run(session_misuse_body, &Sk, 3, "parts_of_session", "a key with its fourth qubit out of order")) return 1;
    const session_t S = session_of(8, 1, 4, true, COMP_HASHMAP, NULL);
    if (child_run(after_session_body, &S, 3, "sets.ready", "the codec's tables after a session's quit")) return 1;
    printf("Sessions: %zu misuses and one after its quit\n", count + 1);
    return 0;
}
#endif

/* ------------------------------------------------------------------------------------- */

int
main(void)
{
    const char *s = getenv("GLIMDD_TEST_SEED");
    if (s != NULL) test_seed = strtoull(s, NULL, 0);
    s = getenv("GLIMDD_TEST_SCALE");
    if (s != NULL) test_scale = (uint32_t)strtoul(s, NULL, 0);
    s = getenv("GLIMDD_TEST_WALK");
    if (s != NULL) test_walk = strtoull(s, NULL, 0);
    test_parts = getenv("GLIMDD_TEST_PARTS");
    /* The default limit, whatever the caller's environment says. */
    unsetenv("GLIMDD_SCRATCH_MAX");
    own_binom_init();

    if (test_part("l1")) {
        if (l1_keys() || l1_records() || l1_rank() || l1_limits()) return 1;
    }
    if (test_part("l2")) {
        if (l2_elements()) return 1;
    }
    if (test_part("l2x")) {
        if (l2x_xmask() || l2x_monomial() || l2x_large()) return 1;
    }
#ifndef NDEBUG
    if (test_part("misuse") && l1_l2_misuses()) return 1;
#endif
    if (test_part("session")) {
        if (sessions_shapes() || gc_entries() || stubs_check() || quit_frees()) return 1;
#ifndef NDEBUG
        session_t S = session_of(8, 1, 4, true, COMP_HASHMAP, counters_session);
        S.workers = 2;
        if (session_run(&S)) return 1;
        printf("The counters of D33: each thread's its own, on 2 workers\n");
#endif
    }
    if (test_part("l8")) {
        if (l8_grid() || l8_saturation() || l8_top_q() || l8_arity() || l8_wide()) return 1;
#ifndef NDEBUG
        printf("L8 (i), in a build without NDEBUG: %" PRIu64 " counted operations\n", count_checks);
#endif
    }
    if (test_part("l9") && l9_full_tables()) return 1;
#ifndef NDEBUG
    if (test_part("misuse") && session_misuse_check()) return 1;
#endif
    if (l2_labels()) return 1;

    glimdd_sets_quit();
    glimdd_scratch_quit();
    test_assert(glimdd_scratch_depth() == 0);
    return 0;
}
