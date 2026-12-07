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
 * The parts:
 *   L1   the set codec: the fixtures' set tables, rank and unrank against an
 *        enumeration, the block tails and node maps, both key orders, the limits;
 *   L2   every mul, conj, split and apply record, byte for byte: on exact elements, at
 *        placements that cross a word boundary where the width has one, and on labels;
 *   L3   the label algebra against the oracle's dense monomials, n <= 5, and five qubits
 *        placed across a word boundary at W = 2;
 *   L4   the order against lgo_cmp, placed the same way, and scalars of one group part against the test's own order;
 *   L5   the scalars of design 2.5: the omega table, the phase digit, the bands of the order within and just past, at moduli
 *        where the floor and where the relative band rule, and on exact weights the order and the least exponent against
 *        floats of 4096 bits and against integers, where a double image has lost its accuracy, overflows or is nan;
 *   L6   10^4 random labels and their products, quotients, inverses, splits and scalar changes on
 *        8 workers at once, in a tree of tasks and released by one barrier, one group with scalars whose
 *        products multiply weights: equal handles in every leaf, and the cells of one worker;
 *   L7   a collection with a remap of the weights into a table that doubles: what is kept and what is
 *        swept, cell by cell, X cells and a digit list shared with a lost label included; the scalars,
 *        the omega table and phase(j) after the remap, and exactly which weights the new table holds;
 *        gc_wanted against the trigger at every step, and the floors, also after 8 workers filled the
 *        table at once; gc_mark_lim on 8 workers at once, round after round;
 *   statics, design 4.5: no operation on labels writes static storage (macOS);
 *   L8   sessions over the design's grid of groups, on make and on the results of every
 *        operation: the canonical form from the raw cells, the summary, decode(make(x, d)) =
 *        (x, d), the digit head, the X-part in one word, a split across the word boundary, masks
 *        that look like keys, the conversions of elements; and in a Debug build what each
 *        row of the design's table "Cells per operation" costs, by the counters. Beyond the
 *        grid, each cheap: labels at k = 3 to 6, and indices past 32 bits, in the fields
 *        everywhere and in real tables where the system gives such virtual memory;
 *   L9   full tables and init's limits, in forked children.
 * Beyond the fixtures, which stop at q = 8, k = 2 and 4 qubits:
 *   L2x  every routine on elements against an exact monomial oracle written here
 *        (integers modulo 2q, no floats and nothing of the library's), for q up to
 *        2^16 and k up to 6, and algebra on elements of thousands of digits.
 *
 * L1, L2 on elements and L2x need no Lace and no session, and run off a worker. L2 on labels, L3, L4 and L5 run on every entry of glimdd_body_codecs, and
 * what reads cells or their counters, L8, L8 (f) and L9, on `sparse` alone (design 1.5).
 *
 * For runs by hand; the defaults are what ctest runs. GLIMDD_TEST_SEED and
 * GLIMDD_TEST_SCALE (a factor on the random cases) go deeper, GLIMDD_TEST_WALK is how
 * many columns L1 walks in order per level before it samples them instead (2000000000
 * walks every column of every level, about 3 10^8 at n = 128, k = 3), and
 * GLIMDD_TEST_PARTS (say "l2,l2x"; also hybrid, l3, l4, l5, l6, statics, l7, session, l8, l8b, l9, misuse) runs some of
 * the parts. GLIMDD_TEST_WORKERS (1 to 8, by default 1) is the Lace workers of every session but those that set
 * their own: L6's and L7's parts on 8 workers at once, and the statics part's, on 1.
 */

#include <inttypes.h>
#include <math.h>
#include <sched.h>
#include <signal.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

#if defined(__APPLE__)
#include <dlfcn.h>
#include <mach-o/dyld.h>
#include <mach-o/loader.h>
#include <malloc/malloc.h>
#endif

#include <lace.h>
#include <sylvan.h>

#include "qsylvan.h"
#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_group.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_module.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_group.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"

#include "limdd_gen_m2_fixtures.h"
#include "limdd_gen_oracle.h"
#include "test_assert.h"

#if defined(__SANITIZE_ADDRESS__)
#define TEST_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define TEST_ASAN 1
#endif
#endif

#if defined(__SANITIZE_THREAD__)
#define TEST_TSAN 1
#elif defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define TEST_TSAN 1
#endif
#endif

#ifdef NDEBUG
/*
 * With NDEBUG the library has no counters of cells (D33): no symbol and no instruction. This
 * program defines the names itself, as the check of that which a test run can make: if the
 * library's object has them too, this test does not link. It uses none of them.
 */
uint64_t glimdd_tls_lookups = 0, glimdd_tls_lim_lookups = 0, glimdd_tls_reads = 0;
void glimdd_count_reset(void) {}
uint64_t glimdd_count_lookups(void) { return 0; }
uint64_t glimdd_count_lim_lookups(void) { return 0; }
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

/*
 * The next set of the same arity inside {.., n-1}, in lexicographic order; false after the last. A set
 * has at most GLIMDD_SET_MAX qubits, and r and the inner loop say so to the compiler too, as GCC 13 at -O3
 * cannot see that a->a[j] stays inside the array otherwise (D77; the bound in the loop is what it needs).
 */
static bool
set_next(glimdd_set_t *a, uint32_t n)
{
    const uint32_t r = a->r < GLIMDD_SET_MAX ? a->r : GLIMDD_SET_MAX;
    for (uint32_t i = r; i-- > 0;) {
        if (a->a[i] < n - (r - i)) {
            a->a[i]++;
            for (uint32_t j = i + 1; j < r && j < GLIMDD_SET_MAX; j++) a->a[j] = (uint8_t)(a->a[j - 1] + 1);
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

    /* Conjugating D(d) by X^r, r = b's X-part, gives w_q^Phi D(Psi); the identical thing on a row. */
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

    /* xel_node_row for a diagonal u: it must give the row of the product of ctl_l(g) and I (x) u. */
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
                /* The fixtures' X-parts are integers whose leading bit belongs to qubit 0: their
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
    size_t weights_max; /* if not 0, the weight table may grow to this, doubling at each remap; else it stays at weights */
    int (*fn)(const session_t *);
    size_t wide_n;      /* if not 0, the qubits init is told, where they do not fit n */
    double tol;         /* the weight table's tolerance; negative for its default */
    int norm;           /* the weights' normalisation */
    bool huge;          /* tables of virtual memory: nothing may walk their bitmaps, so no table counts */
    bool counted;       /* the group's table with its collector's entries counted (gc_calls) */
    bool scalars;       /* L6: labels with scalars of their own, not 1 */
    uint32_t mode;      /* for fn */
    uint64_t seed;      /* for fn */
};

/*
 * The Lace workers of a session, GLIMDD_TEST_WORKERS, 1 to 8 (by default 1). L6, L7's parts on 8 workers at once
 * and the statics part set their own.
 * A session's tables are at least 4096 buckets, the least size of design 0.3 up to 8 workers.
 */
static unsigned test_workers = 1;

/*
 * What ThreadSanitizer is shown of Lace's hand-offs, which it cannot see itself: lace.c is built
 * without it, and Lace's inline parts synchronise by fences, which it does not model. So the test
 * marks the hand-offs it makes with a release and an acquire of its own: main to the session's
 * worker and back (around RUN), every worker's history to every other (a TOGETHER task with a
 * barrier in it, after init and before quit), and the leaves of L6's tree. In real terms Lace
 * orders all of these already; the marks cost nothing that a test would notice.
 */
static _Atomic(uint64_t) handoff_word;

static void
handoff_give(void)
{
    atomic_fetch_add_explicit(&handoff_word, 1, memory_order_release);
}

static void
handoff_take(void)
{
    (void)atomic_load_explicit(&handoff_word, memory_order_acquire);
}

#ifdef TEST_TSAN
VOID_TASK_0(handoff_all_task)
{
    handoff_give();
    lace_barrier();
    handoff_take();
}
#endif

/*
 * Every worker's history to every other, as ThreadSanitizer sees it. From a Lace task. Only under
 * ThreadSanitizer: a TOGETHER task waits for every worker, which on a loaded machine is slow at 8 workers,
 * and other builds have nothing to show.
 */
static void
handoff_all(void)
{
#ifdef TEST_TSAN
    TOGETHER(handoff_all_task);
#endif
}

/*
 * Sylvan's start and end, in Lace tasks, so that what Sylvan hands from main to a worker inside them
 * (its RUN of a TOGETHER) happens on one worker and is no hand-off ThreadSanitizer cannot see.
 */
TASK_5(int, sylvan_start_task, size_t, weights, size_t, weights_max, double, tol, int, backend, int, norm)
{
    handoff_take();
    sylvan_set_sizes(1LL << 14, 1LL << 14, 1LL << 14, 1LL << 14);
    sylvan_init_package();
    qsylvan_init_simulator(weights, weights_max, tol, backend, norm);
    handoff_all();
    handoff_give();
    return 0;
}

VOID_TASK_0(sylvan_stop_task)
{
    handoff_take();
    handoff_all();
    sylvan_quit();
    handoff_give();
}

/* A weight table of <weights> entries, which a remap doubles up to <weights_max>. */
static void
sylvan_start(size_t weights, size_t weights_max, double tol, int backend, int norm)
{
    handoff_give();
    (void)RUN(sylvan_start_task, weights, weights_max < weights ? weights : weights_max, tol, backend, norm);
    handoff_take();
}

static void
sylvan_stop(void)
{
    handoff_give();
    RUN(sylvan_stop_task);
    handoff_take();
}

/*
 * The collector's eight entries, counted: a copy of the group's table whose gc_* entries count their
 * calls and go on to the group's own, for the numbers of the gate's (e). The count of a mark entry is
 * written by every marking worker; it is a test's.
 */
enum { GC_CLEAR, GC_MARK_LIM, GC_MARK_STAB, GC_SWEEP, GC_REMAP, GC_REHASH, GC_WANTED, GC_FLOORS, GC_ENTRIES };

static const char *const gc_entry_name[GC_ENTRIES] = {
    "gc_clear", "gc_mark_lim", "gc_mark_stab", "gc_sweep", "gc_remap_weights", "gc_rehash", "gc_wanted", "gc_floors",
};

static _Atomic(uint64_t) gc_calls[GC_ENTRIES];
static limdd_group_t counted_group;
static limdd_group_t counted_inner;

static void counted_clear(void) { atomic_fetch_add_explicit(&gc_calls[GC_CLEAR], 1, memory_order_relaxed); counted_inner.gc_clear(); }
static void counted_mark_lim(LIMDD_LIM l) { atomic_fetch_add_explicit(&gc_calls[GC_MARK_LIM], 1, memory_order_relaxed); counted_inner.gc_mark_lim(l); }
static void counted_mark_stab(uint64_t s) { atomic_fetch_add_explicit(&gc_calls[GC_MARK_STAB], 1, memory_order_relaxed); counted_inner.gc_mark_stab(s); }
static void counted_sweep(void) { atomic_fetch_add_explicit(&gc_calls[GC_SWEEP], 1, memory_order_relaxed); counted_inner.gc_sweep(); }
static size_t counted_remap(void) { atomic_fetch_add_explicit(&gc_calls[GC_REMAP], 1, memory_order_relaxed); return counted_inner.gc_remap_weights(); }
static void counted_rehash(void) { atomic_fetch_add_explicit(&gc_calls[GC_REHASH], 1, memory_order_relaxed); counted_inner.gc_rehash(); }
static bool counted_wanted(void) { atomic_fetch_add_explicit(&gc_calls[GC_WANTED], 1, memory_order_relaxed); return counted_inner.gc_wanted(); }
static void counted_floors(void) { atomic_fetch_add_explicit(&gc_calls[GC_FLOORS], 1, memory_order_relaxed); counted_inner.gc_floors(); }

/* The table g with its collector's entries counted from 0; written before the session's init, which reads its spec. */
static const limdd_group_t *
counted_group_of(const limdd_group_t *g)
{
    counted_inner = *g;
    counted_group = *g;
    counted_group.gc_clear = counted_clear;
    counted_group.gc_mark_lim = counted_mark_lim;
    counted_group.gc_mark_stab = counted_mark_stab;
    counted_group.gc_sweep = counted_sweep;
    counted_group.gc_remap_weights = counted_remap;
    counted_group.gc_rehash = counted_rehash;
    counted_group.gc_wanted = counted_wanted;
    counted_group.gc_floors = counted_floors;
    for (int i = 0; i < GC_ENTRIES; i++) atomic_store_explicit(&gc_calls[i], 0, memory_order_relaxed);
    return &counted_group;
}

static uint64_t
gc_count(int entry)
{
    return atomic_load_explicit(&gc_calls[entry], memory_order_relaxed);
}

/* The counts of one collection, or of several, on one line. */
static void
gc_counts_print(const char *what)
{
    printf("%s: the collector's entries called", what);
    for (int i = 0; i < GC_ENTRIES; i++) printf("%s %s %" PRIu64, i == 0 ? "" : ",", gc_entry_name[i], gc_count(i));
    printf("\n");
}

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
    S.workers = test_workers;
    S.nodes = (size_t)1 << 14;
    S.body = (size_t)1 << 16;
    S.lim = (size_t)1 << 14;
    S.stab = (size_t)1 << 14;
    S.weights = (size_t)1 << 14;
    S.tol = -1.0;
    S.norm = NORM_LOW;
    S.fn = fn;
    S.seed = test_seed;
    return S;
}

/* All of the session's record is zero between sessions: "clear the static state", design 4.2. */
static const glimdd_session_t no_session = { .body = NULL };

TASK_1(int, session_task, const session_t *, S)
{
    handoff_take();
    test_assert(memcmp(&glimdd_session, &no_session, sizeof(no_session)) == 0);
    const limdd_group_spec_t spec = { .k = S->k, .q = S->q, .x = S->x };
    const limdd_group_t *const g0 = glimdd_group(spec);
    const limdd_group_t *const g = S->counted ? counted_group_of(g0) : g0;
    limdd_nodes_init_with(g, S->wide_n != 0 ? S->wide_n : S->n, S->nodes, S->body, S->lim, S->stab);
    test_assert(limdd_group == g);
    test_assert(strcmp(g->name, "glimdd") == 0);
    handoff_all();
    const int rc = S->fn == NULL ? 0 : S->fn(S);
    test_assert(glimdd_scratch_depth() == 0);
    handoff_all();
    limdd_nodes_quit();
    /* What the session's quit leaves behind (design 4.2). */
    test_assert(limdd_group == &limdd_group_pauli);
    test_assert(LIMDD_LIM_IDENTITY == 0 && LIMDD_LIM_ZERO == 0);
    test_assert(memcmp(&glimdd_session, &no_session, sizeof(no_session)) == 0);
    handoff_all();
    handoff_give();
    return rc;
}

static int
session_run(const session_t *S)
{
    lace_start(S->workers, 0);
    sylvan_start(S->weights, S->weights_max, S->tol, S->backend, S->norm);
    handoff_give();
    const int rc = RUN(session_task, S);
    handoff_take();
    sylvan_stop();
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
/* The LIM lookups of the same window, hits too: 2.4's "no lookup of either kind". */
#define COUNT_LIM_IS(lookups)                                                                \
    do {                                                                                     \
        const uint64_t count_m_ = (lookups);                                                 \
        if (glimdd_count_lim_lookups() != count_m_) {                                        \
            fprintf(stderr, "wanted %" PRIu64 " LIM lookups, counted %" PRIu64 "\n", count_m_, \
                    glimdd_count_lim_lookups());                                             \
        }                                                                                    \
        test_assert(glimdd_count_lim_lookups() == count_m_);                                 \
    } while (0)
static uint64_t count_checks = 0;
#else
#define COUNT_OPEN() ((void)0)
#define COUNT_IS(lookups, reads)                                                             \
    do {                                                                                     \
        (void)(lookups);                                                                     \
        (void)(reads);                                                                       \
    } while (0)
#define COUNT_LIM_IS(lookups) ((void)(lookups))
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

/*
 * The codec the next sessions take, by the test (design 1.5). Cells, the counters of L8 (i) and every clause that names them are
 * those of `sparse`: L8, L8 (f) and L9 run on it alone, and what loops over the codecs reads a label through label_read.
 */
static uint32_t test_codec = 0;

static void
codec_use(uint32_t c)
{
    glimdd_group_set_codec(c);
    test_codec = c;
}

static bool
codec_is_sparse(uint32_t c)
{
    return strcmp(glimdd_body_codecs[c].name, "sparse") == 0;
}

/* The first entry of that name: the one the parts of `sparse` run on. */
static uint32_t
codec_sparse(void)
{
    for (uint32_t c = 0; c < GLIMDD_BODY_CODECS; c++)
        if (codec_is_sparse(c)) return c;
    return UINT32_MAX;
}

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

/* What a label holds, in the frame: on `sparse` its raw cells, and on another codec what that codec decodes (n, x, key and dig: design 2.2). */
static int
label_read(const session_t *S, LIMDD_LIM l, raw_t *R)
{
    if (codec_is_sparse(test_codec)) return raw_read(S, glimdd_lim_body(l), R);
    glimdd_sparse_t D;
    glimdd_lim_decode(l, &D);
    memset(R, 0, sizeof(*R));
    R->x = D.x;
    R->nx = x_words(&D.x);
    R->nd = D.n;
    R->key = D.key;
    R->dig = D.dig;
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
    COUNT_LIM_IS(1);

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
    COUNT_LIM_IS(0);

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

/*
 * All that holds of a label whatever route made it, with the group part it should have and the
 * scalar: (a), (b), (c), decode and the readers, and (h) where its level has at most <lanes> lanes.
 */
static int
label_check(const session_t *S, uint64_t *rng, const part_t *P, LIMDD_LIM l, EVBDD_WGT w, uint32_t lanes)
{
    const uint32_t c = x_words(&P->x), nd = P->nd;
    const glimdd_frame_t f = glimdd_scratch_open();
    const sorted_t *e = part_sorted(P);
    size_t b0, l0, s0, b1, l1, s1;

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
    COUNT_LIM_IS(1);
    COUNT_OPEN();
    test_assert(glimdd_body_make(&P->x, nd, key, dig) == body);
    COUNT_IS(nd + c, 0);
    COUNT_LIM_IS(0);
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
    COUNT_LIM_IS(1);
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

    /* (h): all of it, or where there are too many lanes for so many labels the round trip alone. */
    if (glimdd_level_M(P->level) <= lanes) {
        if (conversions_check(S, rng, P, l, w)) return 1;
    } else if (glimdd_level_M(P->level) <= CONV_LANES) {
        EVBDD_WGT lambda = 0;
        const glimdd_xel_t el = xel_from_lim(l, P->level, &lambda);
        test_assert(lambda == w && el.p == 0);
        if (elem_same_part(&el, P)) return 1;
        test_assert(xel_to_lim(&el, lambda) == l);
    }

    l8_labels++;
    if (c != 0) l8_with_x++;
    if (nd != 0) l8_with_digits++;
    if (c >= 2) l8_two_words++;
    if (c != 0 && nd != 0) l8_x_and_digits++;
    if (summary_part(S, P).has_low) l8_low++;
    FRAME_CLOSE(f);
    return 0;
}

/* The label of a part, by make, and all that holds of it. */
static int
part_check(const session_t *S, uint64_t *rng, const part_t *P)
{
    const uint32_t c = x_words(&P->x), nd = P->nd;
    const EVBDD_WGT w = weight_random(S, rng);
    size_t b0, l0, s0, b1, l1, s1;

    /* A zero scalar is ZERO, with no cell touched. */
    counts_of(S, &b0, &l0, &s0);
    COUNT_OPEN();
    test_assert(glimdd_lim_make(&P->x, nd, P->key, P->dig, EVBDD_ZERO) == LIMDD_LIM_ZERO);
    COUNT_IS(0, 0);
    COUNT_LIM_IS(0);
    counts_of(S, &b1, &l1, &s1);
    test_assert(b1 == b0 && l1 == l0 && s1 == s0);

    /* make: a lookup per digit and per nonzero word, and no read. */
    COUNT_OPEN();
    const LIMDD_LIM l = glimdd_lim_make(&P->x, nd, P->key, P->dig, w);
    COUNT_IS(nd + c, 0);
    COUNT_LIM_IS(1);
    return label_check(S, rng, P, l, w, CONV_LANES);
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

/* What holds of a session on any codec: the group's table and the session's record of itself. It reads no cell and counts nothing. */
static int
table_check(const session_t *S)
{
    const limdd_group_t *const g = limdd_group;
    /* The table of design 4.2: what S5 sets, and what stays NULL for later milestones. */
    test_assert(g->spec.k == S->k && g->spec.q == S->q && g->spec.x == S->x && g->phase_order == S->q);
    test_assert(g->mul == glimdd_lim_mul && g->inverse == glimdd_lim_inverse && g->ldiv == glimdd_lim_ldiv && g->rdiv == glimdd_lim_rdiv);
    test_assert(g->cmp == glimdd_lim_cmp && g->fprint == glimdd_lim_fprint && g->split == glimdd_lim_split);
    test_assert(g->ctl_at == glimdd_lim_ctl_at && g->apply_basis == glimdd_lim_apply_basis);
    test_assert(g->flip_at == (S->x ? glimdd_lim_flip_at : NULL));
    test_assert(g->stab_of_node != NULL && g->stab_extend != NULL && g->min_coset != NULL);
    test_assert(g->gate_label != NULL && g->split_gate != NULL && g->cofactors == NULL);
    /* The collector's eight entries, all M2's since step S8 (design 4.3), and the floors as init leaves them. */
    test_assert(g->gc_mark_lim == glimdd_lim_mark && g->gc_mark_stab == glimdd_stab_mark);
    test_assert(g->gc_remap_weights == glimdd_label_remap_weights);
    test_assert(g->gc_clear != NULL && g->gc_sweep != NULL && g->gc_rehash != NULL && g->gc_wanted != NULL && g->gc_floors != NULL);
    uint64_t fb, fl, fs;
    glimdd_gc_floor_values(&fb, &fl, &fs);
    test_assert(fb == 0 && fl == 0 && fs == 0);
    test_assert(!g->gc_wanted());
    test_assert(!S->x || !g->trivially_trivial(0, limdd_zero_edge(), limdd_zero_edge()));

    /* The session's own record of itself. */
    test_assert(glimdd_session.n == S->n && glimdd_session.k == S->k && glimdd_session.q == S->q && glimdd_session.x == S->x);
    test_assert(glimdd_session.exact == (S->backend == QISQ2_MAP) && !glimdd_session.dual_storage);
    test_assert(glimdd_session.codec == &glimdd_body_codecs[test_codec]);
    test_assert(glimdd_session.codec->name != NULL);
    test_assert(glimdd_session.codec->make != NULL && glimdd_session.codec->decode != NULL && glimdd_session.codec->xmask != NULL);
    test_assert(glimdd_session.codec->mark != NULL && glimdd_session.codec->nnz != NULL);
    test_assert(glimdd_session.codec->mul != NULL && glimdd_session.codec->inv != NULL && glimdd_session.codec->ldiv != NULL);
    test_assert(glimdd_session.codec->rdiv != NULL && glimdd_session.codec->split != NULL && glimdd_session.codec->ctl != NULL);
    test_assert(glimdd_session.codec->drop_low != NULL && glimdd_session.codec->cmp != NULL && glimdd_session.codec->apply_basis != NULL);
    test_assert(glimdd_session.Z.N == S->q);
    test_assert(glimdd_sets_n() == S->n && glimdd_sets_k() == S->k);
    return 0;
}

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
    /* A zero scalar looks nothing up, of either kind, and another scalar one LIM bucket. */
    COUNT_OPEN();
    test_assert(g->scalar(EVBDD_ZERO) == Z && g->with_weight(I, EVBDD_ZERO) == Z && glimdd_lim_make(&none, 0, NULL, NULL, EVBDD_ZERO) == Z);
    COUNT_IS(0, 0);
    COUNT_LIM_IS(0);
    COUNT_OPEN();
    const LIMDD_LIM minus = g->scalar(EVBDD_MIN_ONE);
    COUNT_IS(0, 0);
    COUNT_LIM_IS(1);
    test_assert(minus != I && minus != Z && g->weight(minus) == EVBDD_MIN_ONE && glimdd_lim_body(minus) == 0);
    test_assert(g->with_weight(minus, EVBDD_ONE) == I);
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == 0 && l == 3 && s == 0);

    if (table_check(S)) return 1;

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

/* --- The label law, as the test's own: design 2.4, on sets and not on keys ------------------- */

/*
 * What an operation should give, written apart from the library: digits as (set, digit), emitted in
 * any order and then collected. L2 ties this to the fixtures through the labels, and L3 to the
 * matrices. Here it carries the checks to the sizes those two cannot reach.
 */

#define ROOM(n, S) ((((size_t)(n)) << ((S)->k + 1)) + 1)

/* A part of up to cap digits, in the frame, with no digits yet. */
static part_t
part_room(uint32_t level, const glimdd_xmask_t *x, size_t cap)
{
    part_t P;
    memset(&P, 0, sizeof(P));
    P.level = level;
    if (x != NULL) P.x = *x;
    P.set = (glimdd_set_t *)glimdd_scratch_alloc(cap * sizeof(glimdd_set_t));
    P.dig = (glimdd_dig_t *)glimdd_scratch_alloc(cap * sizeof(glimdd_dig_t));
    P.key = (uint64_t *)glimdd_scratch_alloc(cap * sizeof(uint64_t));
    return P;
}

/* Equal sets added, zero sums dropped, and the order of a body. */
static void
part_collect(const session_t *S, part_t *P)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    const sorted_t *e = part_sorted(P);
    uint32_t out = 0;
    for (uint32_t i = 0; i < P->nd;) {
        uint64_t sum = 0;
        uint32_t j = i;
        for (; j < P->nd && own_major(&e[i].s, &e[j].s) == 0; j++) sum += e[j].d;
        sum %= S->q;
        if (sum != 0) {
            P->set[out] = e[i].s;
            P->dig[out] = (glimdd_dig_t)sum;
            P->key[out] = glimdd_set_skey(&e[i].s);
            out++;
        }
        i = j;
    }
    P->nd = out;
    glimdd_scratch_close(f);
}

static void
part_add_all(const session_t *S, part_t *out, const part_t *in, bool neg)
{
    for (uint32_t i = 0; i < in->nd; i++) part_add(out, &in->set[i], neg ? S->q - in->dig[i] : in->dig[i]);
}

/*
 * Psi and Phi of lem:conj, emitted into out without collecting (D(d) conjugated by X^r is w_q^Phi D(Psi)).
 * The digit v on a set a goes, times (-1)^|b|, to (a minus r) plus b for every subset b of a and r; Phi is
 * what lands on the empty set.
 */
static uint32_t
own_psi(const session_t *S, part_t *out, const part_t *in, const glimdd_xmask_t *r, bool neg)
{
    uint64_t phi = 0;
    for (uint32_t i = 0; i < in->nd; i++) {
        const glimdd_set_t *a = &in->set[i];
        const uint32_t v = neg ? S->q - in->dig[i] : in->dig[i];
        for (uint32_t b = 0; b < (UINT32_C(1) << a->r); b++) {
            glimdd_set_t c;
            memset(&c, 0, sizeof(c));
            bool inside = true;
            for (uint32_t j = 0; j < a->r; j++) {
                const bool in_r = glimdd_xmask_has(r, a->a[j]), in_b = ((b >> j) & 1) != 0;
                if (in_b && !in_r) inside = false;
                if (!in_r || in_b) c.a[c.r++] = a->a[j];
            }
            if (!inside) continue;
            if (c.r == 0) phi += v;
            else part_add(out, &c, (popcnt_uint64(b) & 1) != 0 ? S->q - v : v);
        }
    }
    return (uint32_t)(phi % S->q);
}

static uint32_t
level_of_two(const part_t *a, const part_t *b)
{
    return a->level < b->level ? a->level : b->level;
}

static part_t
own_mul(const session_t *S, const part_t *a, const part_t *b, uint32_t *phi)
{
    const glimdd_xmask_t x = glimdd_xmask_xor(&a->x, &b->x);
    part_t out = part_room(level_of_two(a, b), &x, a->nd + ROOM(b->nd, S));
    part_add_all(S, &out, a, false);
    *phi = own_psi(S, &out, b, &a->x, false);
    part_collect(S, &out);
    return out;
}

static part_t
own_inverse(const session_t *S, const part_t *a, uint32_t *phi)
{
    part_t out = part_room(a->level, &a->x, ROOM(a->nd, S));
    *phi = own_psi(S, &out, a, &a->x, true);
    part_collect(S, &out);
    return out;
}

static part_t
own_ldiv(const session_t *S, const part_t *a, const part_t *b, uint32_t *phi)
{
    const uint32_t level = level_of_two(a, b);
    const glimdd_xmask_t x = glimdd_xmask_xor(&a->x, &b->x);
    part_t diff = part_room(level, NULL, (size_t)a->nd + b->nd + 1);
    part_add_all(S, &diff, b, false);
    part_add_all(S, &diff, a, true);
    part_collect(S, &diff);
    part_t out = part_room(level, &x, ROOM(diff.nd, S));
    *phi = own_psi(S, &out, &diff, &a->x, false);
    part_collect(S, &out);
    return out;
}

static part_t
own_rdiv(const session_t *S, const part_t *a, const part_t *b, uint32_t *phi)
{
    const glimdd_xmask_t x = glimdd_xmask_xor(&a->x, &b->x);
    part_t out = part_room(level_of_two(a, b), &x, a->nd + ROOM(b->nd, S));
    part_add_all(S, &out, a, false);
    *phi = own_psi(S, &out, b, &x, true);
    part_collect(S, &out);
    return out;
}

static EVBDD_WGT
own_phase(EVBDD_WGT w, uint32_t phi)
{
    return phi != 0 ? wgt_mul(w, limdd_group->phase(phi)) : w;
}

/* The order of def:order on two group parts, as sets: -1, 0 or 1; 0 leaves it to the scalars. */
static int
own_order_cmp(const void *a, const void *b)
{
    return own_order15(&((const sorted_t *)a)->s, &((const sorted_t *)b)->s);
}

static int
own_cmp(const part_t *a, const part_t *b)
{
    const uint32_t n = glimdd_sets_n();
    for (uint32_t j = 0; j < n; j++) {
        const bool ha = glimdd_xmask_has(&a->x, j), hb = glimdd_xmask_has(&b->x, j);
        if (ha != hb) return ha ? 1 : -1;
    }
    const glimdd_frame_t f = glimdd_scratch_open();
    sorted_t *ea = part_sorted(a), *eb = part_sorted(b);
    qsort(ea, a->nd, sizeof(sorted_t), own_order_cmp);
    qsort(eb, b->nd, sizeof(sorted_t), own_order_cmp);
    int r = 0;
    for (uint32_t i = 0; r == 0 && (i < a->nd || i < b->nd); i++) {
        if (i == a->nd) r = -1;
        else if (i == b->nd) r = 1;
        else {
            const int o = own_order15(&ea[i].s, &eb[i].s);
            /* The earlier set's holder has a digit where the other has 0. */
            r = o != 0 ? -o : ea[i].d < eb[i].d ? -1 : ea[i].d > eb[i].d ? 1 : 0;
        }
    }
    glimdd_scratch_close(f);
    return r;
}

/* --- L8 on the results of every operation, and L8 (i) on the rows of "Cells per operation" ---- */

/* An operand: its part, its handle, and its cells as a decoded form, read from the raw words. */
typedef struct {
    part_t P;
    LIMDD_LIM l;
    EVBDD_WGT w;
    glimdd_sparse_t D;
    uint32_t c;
} operand_t;

/*
 * A number that the operand's group part gives, for what the test picks by. Not the handle: a bucket's
 * index depends on the worker that made it, so that a pick by handle differs between worker counts and
 * between runs on several workers (design_verification R8.3), and a run's cases with it.
 */
static uint64_t
operand_key(const operand_t *a)
{
    uint64_t h = UINT64_C(0x9E3779B97F4A7C15) ^ a->P.level ^ (uint64_t)a->P.nd << 32;
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) h = (h ^ a->P.x.w[i]) * UINT64_C(0xBF58476D1CE4E5B9);
    for (uint32_t i = 0; i < a->P.nd; i++) h = (h ^ a->P.key[i] ^ (uint64_t)a->P.dig[i] << 56) * UINT64_C(0x94D049BB133111EB);
    return h ^ (h >> 31);
}

/* Past this many lanes at its level a result gets one round trip and not all of conversions_check, as there are so many results. */
#define RESULT_LANES ((uint32_t)1 << 12)

/* Fills I in the frame. */
static int
operand_of(const session_t *S, const part_t *P, EVBDD_WGT w, operand_t *I)
{
    I->P = *P;
    I->w = w;
    I->l = glimdd_lim_make(&P->x, P->nd, P->key, P->dig, w);
    I->c = x_words(&P->x);
    raw_t R;
    if (raw_read(S, glimdd_lim_body(I->l), &R)) return 1;
    memset(&I->D, 0, sizeof(I->D));
    I->D.n = R.nd;
    I->D.x = R.x;
    memcpy(I->D.xcell, R.xcell, sizeof(R.xcell));
    memcpy(I->D.xtail, R.xtail, sizeof(R.xtail));
    I->D.key = R.key;
    I->D.dig = R.dig;
    I->D.cell = R.cell;
    return 0;
}

/* What decoding it costs: c(x) + nnz, twice that with a count first, as a saturated nnz sizes nothing. */
static uint64_t
reads_of(const operand_t *I)
{
    const uint64_t once = (uint64_t)I->c + I->P.nd;
    return I->P.nd >= GLIMDD_NNZ_SAT ? 2 * once : once;
}

static bool
body_is_empty(const operand_t *I)
{
    return I->P.nd == 0 && I->c == 0;
}

/* A result against the law's part and scalar. */
static int
result_check(const session_t *S, uint64_t *rng, const part_t *want, LIMDD_LIM r, EVBDD_WGT w)
{
    if (w == EVBDD_ZERO) {
        test_assert(r == LIMDD_LIM_ZERO);
        return 0;
    }
    return label_check(S, rng, want, r, w, RESULT_LANES);
}

/* The dense law of 2.6 on the same two labels, where the level is small enough to make them: separate code, one answer. */
static int
dense_check(const part_t *want, uint32_t phi, LIMDD_LIM la, LIMDD_LIM lb, uint32_t op)
{
    const uint32_t level = want->level;
    if (glimdd_level_M(level) > RESULT_LANES) return 0;
    const glimdd_zn_t *Z = &glimdd_session.Z;
    const glimdd_frame_t f = glimdd_scratch_open();
    EVBDD_WGT unused;
    const glimdd_xel_t ea = xel_from_lim(la, level, &unused);
    glimdd_xel_t t = xel_alloc(level);
    if (op == 0) {
        const glimdd_xel_t eb = xel_from_lim(lb, level, &unused);
        xel_mul(Z, &t, &ea, &eb);
    } else if (op == 1) {
        xel_inv(Z, &t, &ea);
    } else if (op == 2) {
        const glimdd_xel_t eb = xel_from_lim(lb, level, &unused);
        xel_inv(Z, &t, &ea);
        xel_mul(Z, &t, &t, &eb);
    } else {
        const glimdd_xel_t eb = xel_from_lim(lb, level, &unused);
        xel_inv(Z, &t, &eb);
        xel_mul(Z, &t, &ea, &t);
    }
    if (elem_same_part(&t, want)) return 1;
    test_assert(t.p == 2 * phi);
    FRAME_CLOSE(f);
    return 0;
}

static int
mul_check(const session_t *S, uint64_t *rng, const operand_t *a, const operand_t *b)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    uint32_t phi;
    const part_t want = own_mul(S, &a->P, &b->P, &phi);
    const glimdd_sparse_t *const in[2] = { &a->D, &b->D };
    const bool shortcut = body_is_empty(a) || body_is_empty(b);
    const uint64_t lookups = shortcut ? 0 : rule_build(&want.x, want.nd, want.key, want.dig, in, 2);
    const uint64_t reads = shortcut ? 0 : reads_of(a) + reads_of(b);
    /* What the table says of the rule: at most nnz_r + c(x_r). */
    test_assert(lookups <= (uint64_t)want.nd + x_words(&want.x));
    COUNT_OPEN();
    const LIMDD_LIM r = limdd_group->mul(a->l, b->l);
    COUNT_IS(lookups, reads);
    COUNT_LIM_IS(1);
    if (result_check(S, rng, &want, r, own_phase(wgt_mul(a->w, b->w), phi))) return 1;
    if (dense_check(&want, phi, a->l, b->l, 0)) return 1;
    FRAME_CLOSE(f);
    return 0;
}

static int
inverse_check(const session_t *S, uint64_t *rng, const operand_t *a)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    uint32_t phi;
    const part_t want = own_inverse(S, &a->P, &phi);
    const glimdd_sparse_t *const in[1] = { &a->D };
    const uint64_t lookups = rule_build(&want.x, want.nd, want.key, want.dig, in, 1);
    COUNT_OPEN();
    const LIMDD_LIM r = limdd_group->inverse(a->l);
    COUNT_IS(lookups, reads_of(a));
    COUNT_LIM_IS(1);
    if (result_check(S, rng, &want, r, own_phase(wgt_div(EVBDD_ONE, a->w), phi))) return 1;
    if (dense_check(&want, phi, a->l, 0, 1)) return 1;
    FRAME_CLOSE(f);

    /* a a^-1 = a^-1 a = 1, on the identity body. At q = 2, k = 0 the inverse has a's body. */
    if (S->q == 2 && S->k == 0) test_assert(glimdd_lim_body(r) == glimdd_lim_body(a->l));
    const LIMDD_LIM one[2] = { limdd_group->mul(a->l, r), limdd_group->mul(r, a->l) };
    /* The very bucket on complex weights too, as makenode tests lab1 == IDENTITY. */
    for (uint32_t i = 0; i < 2; i++) test_assert(glimdd_lim_body(one[i]) == 0 && one[i] == LIMDD_LIM_IDENTITY);
    return 0;
}

/*
 * One division of the scalars, and no 1 / la interned: design 2.4, for the float's sake. On exact weights a fresh scalar makes the
 * count of the weight table tell: a quotient is one new weight, and a product by a reciprocal two.
 */
static int
quotient_check(const session_t *S)
{
    if (S->backend != QISQ2_MAP) return 0;
    const limdd_group_t *const g = limdd_group;
    /* Fresh for each session and each call: rationals no session has made. */
    static long fresh = 101;
    fresh += 2;
    const EVBDD_WGT wa = qisq2_lookup(fresh, 7, 0, 1, 0, 1, 0, 1), wb = qisq2_lookup(fresh + 1, 11, 0, 1, 0, 1, 0, 1);
    const LIMDD_LIM la = g->scalar(wa), lb = g->scalar(wb);
    uint64_t before = sylvan_edge_weights_count_entries();
    const LIMDD_LIM l = g->ldiv(la, lb);
    test_assert(sylvan_edge_weights_count_entries() == before + 1);
    test_assert(g->weight(l) == wgt_div(wb, wa));
    before = sylvan_edge_weights_count_entries();
    const LIMDD_LIM r = g->rdiv(la, lb);
    test_assert(sylvan_edge_weights_count_entries() == before + 1);
    test_assert(g->weight(r) == wgt_div(wa, wb));
    return 0;
}

static int
div_check(const session_t *S, uint64_t *rng, const operand_t *a, const operand_t *b)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    const glimdd_sparse_t *const in[2] = { &a->D, &b->D };
    uint32_t phi;
    {
        const part_t want = own_ldiv(S, &a->P, &b->P, &phi);
        const uint64_t lookups = rule_build(&want.x, want.nd, want.key, want.dig, in, 2);
        COUNT_OPEN();
        const LIMDD_LIM r = limdd_group->ldiv(a->l, b->l);
        COUNT_IS(lookups, reads_of(a) + reads_of(b));
        COUNT_LIM_IS(1);
        if (result_check(S, rng, &want, r, own_phase(wgt_div(b->w, a->w), phi))) return 1;
        if (dense_check(&want, phi, a->l, b->l, 2)) return 1;
        /* a (a^-1 b) = b: the group part always, and on exact weights the handle. */
        const LIMDD_LIM back = limdd_group->mul(a->l, r);
        test_assert(glimdd_lim_body(back) == glimdd_lim_body(b->l));
        if (S->backend == QISQ2_MAP) test_assert(back == b->l);
    }
    {
        const part_t want = own_rdiv(S, &a->P, &b->P, &phi);
        const uint64_t lookups = rule_build(&want.x, want.nd, want.key, want.dig, in, 2);
        COUNT_OPEN();
        const LIMDD_LIM r = limdd_group->rdiv(a->l, b->l);
        COUNT_IS(lookups, reads_of(a) + reads_of(b));
        COUNT_LIM_IS(1);
        if (result_check(S, rng, &want, r, own_phase(wgt_div(a->w, b->w), phi))) return 1;
        if (dense_check(&want, phi, a->l, b->l, 3)) return 1;
        const LIMDD_LIM back = limdd_group->mul(r, b->l);
        test_assert(glimdd_lim_body(back) == glimdd_lim_body(a->l));
        if (S->backend == QISQ2_MAP) test_assert(back == a->l);
    }
    FRAME_CLOSE(f);
    return 0;
}

/* A zero factor or an identity body: no cell touched, of either side [P16]. */
static int
zero_checks(const session_t *S, const operand_t *a)
{
    const limdd_group_t *const g = limdd_group;
    const LIMDD_LIM Z = LIMDD_LIM_ZERO, I = LIMDD_LIM_IDENTITY;
    size_t b0, l0, s0, b1, l1, s1;
    counts_of(S, &b0, &l0, &s0);
    /* ZERO at once, before any wgt_div (2.4): 1 / 0 would be a new weight on complex weights. */
    const uint64_t weights = sylvan_edge_weights_count_entries();
    COUNT_OPEN();
    test_assert(g->mul(Z, a->l) == Z && g->mul(a->l, Z) == Z && g->inverse(Z) == Z);
    test_assert(g->ldiv(a->l, Z) == Z && g->rdiv(Z, a->l) == Z);
    test_assert(g->mul(Z, Z) == Z);
    COUNT_IS(0, 0);
    COUNT_LIM_IS(0);
    test_assert(sylvan_edge_weights_count_entries() == weights);
    counts_of(S, &b1, &l1, &s1);
    test_assert(b1 == b0 && l1 == l0 && s1 == s0);

    /* On the identity body: the scalar moves, and nothing else; the cells stay unread. */
    COUNT_OPEN();
    test_assert(g->mul(I, a->l) == a->l && g->mul(a->l, I) == a->l);
    COUNT_IS(0, 0);
    COUNT_LIM_IS(2);
    const EVBDD_WGT w2 = weight_random(S, &(uint64_t){ a->l });
    const LIMDD_LIM sc = g->scalar(w2);
    const LIMDD_LIM want = g->with_weight(a->l, wgt_mul(w2, a->w));
    COUNT_OPEN();
    const LIMDD_LIM left = g->mul(sc, a->l), right = g->mul(a->l, sc);
    COUNT_IS(0, 0);
    COUNT_LIM_IS(2);
    test_assert(left == want && right == want);

    /* A division by a scalar or of one goes the long way, and costs what it reads. */
    COUNT_OPEN();
    test_assert(g->ldiv(I, a->l) == a->l);
    COUNT_IS(0, reads_of(a));
    COUNT_LIM_IS(1);
    COUNT_OPEN();
    test_assert(g->rdiv(a->l, I) == a->l);
    COUNT_IS(0, reads_of(a));
    COUNT_LIM_IS(1);

    /* ZERO is least, of a scalar too small for the band to tell from 0 on the absolute rule. */
    if (S->backend != QISQ2_MAP) {
        const EVBDD_WGT tiny = complex_lookup(1e-13, 0.0);
        if (tiny != EVBDD_ZERO) {
            const LIMDD_LIM small = g->scalar(tiny);
            test_assert(g->cmp(Z, small) < 0 && g->cmp(small, Z) > 0);
        }
    }

    /* The rest on what has no cell: apply_basis, a split with no entry, the shapes. */
    uint64_t bits[LIMDD_PAULI_WORDS], before[LIMDD_PAULI_WORDS];
    memset(bits, 0x5a, sizeof(bits));
    memcpy(before, bits, sizeof(bits));
    const LIMDD_LIM both[2] = { Z, I };
    for (uint32_t i = 0; i < 2; i++) {
        bool flip = true;
        LIMDD_LIM lo = 0, hi = 0;
        COUNT_OPEN();
        test_assert(g->apply_basis(both[i], 0, bits) == 0);
        g->split(both[i], 0, &flip, &lo, &hi);
        test_assert(glimdd_lim_is_high_shape(both[i]) && glimdd_lim_drop_low(both[i]) == both[i]);
        COUNT_IS(0, 0);
        COUNT_LIM_IS(0);
        test_assert(!flip && lo == both[i] && hi == both[i]);
        test_assert(memcmp(bits, before, sizeof(bits)) == 0);
    }
    return 0;
}

static uint64_t zero_scalar_cases = 0;

/*
 * D59: a product or a quotient whose scalar comes out as 0 is ZERO, with no build. On the absolute rule 1e-8 times 1e-8
 * and 1e-8 / 1e8 merge with 0. It reads its operands, as it knows the scalar only then, and makes nothing of them.
 */
static int
zero_scalar_checks(const session_t *S)
{
    if (S->backend == QISQ2_MAP || S->n < 2 || S->q < 2) return 0;
    const limdd_group_t *const g = limdd_group;
    const EVBDD_WGT small = complex_lookup(1e-8, 0.0), large = complex_lookup(1e8, 0.0);
    /* A rule with no collapse to 0 has no such scalar. */
    if (small == EVBDD_ZERO || wgt_mul(small, small) != EVBDD_ZERO || wgt_div(small, large) != EVBDD_ZERO) return 0;
    for (uint32_t i = 0; i + 1 < S->n && i < 4; i++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        part_t Pa = part_alloc(i, 1), Pb = part_alloc(i, 1);
        const glimdd_set_t sa = set_first(i, 1), sb = set_first(i + 1, 1);
        part_add(&Pa, &sa, 1);
        part_add(&Pb, &sb, 1);
        operand_t a, b, c;
        if (operand_of(S, &Pa, small, &a) || operand_of(S, &Pb, small, &b) || operand_of(S, &Pb, large, &c)) return 1;
        size_t b0, l0, s0, b1, l1, s1;
        counts_of(S, &b0, &l0, &s0);
        COUNT_OPEN();
        test_assert(g->mul(a.l, b.l) == LIMDD_LIM_ZERO);
        COUNT_IS(0, reads_of(&a) + reads_of(&b));
        COUNT_LIM_IS(0);
        COUNT_OPEN();
        test_assert(g->ldiv(c.l, a.l) == LIMDD_LIM_ZERO);
        COUNT_IS(0, reads_of(&c) + reads_of(&a));
        COUNT_LIM_IS(0);
        COUNT_OPEN();
        test_assert(g->rdiv(a.l, c.l) == LIMDD_LIM_ZERO);
        COUNT_IS(0, reads_of(&a) + reads_of(&c));
        COUNT_LIM_IS(0);
        counts_of(S, &b1, &l1, &s1);
        test_assert(b1 == b0 && l1 == l0 && s1 == s0);
        FRAME_CLOSE(f);
        zero_scalar_cases++;
    }
    return 0;
}

/* --- cmp: the bound of the table, and that it walks and decodes nothing --------------------- */

#ifndef NDEBUG
/* The digit passes as 2.4 walks them, in reads, stopping where it decides. */
static uint64_t
digit_walk_reads(const session_t *S, const glimdd_sparse_t *A, const glimdd_sparse_t *B)
{
    uint64_t reads = 0;
    for (uint32_t r = S->k + 1; r >= 1; r--) {
        uint32_t ia = 0, ib = 0;
        for (;;) {
            uint64_t ka = 0, kb = 0;
            uint32_t da = 0, db = 0;
            while (ia < A->n && glimdd_skey_arity(A->key[ia]) != r) {
                ia++;
                reads++;
            }
            if (ia < A->n) {
                ka = A->key[ia];
                da = A->dig[ia];
                ia++;
                reads++;
            }
            while (ib < B->n && glimdd_skey_arity(B->key[ib]) != r) {
                ib++;
                reads++;
            }
            if (ib < B->n) {
                kb = B->key[ib];
                db = B->dig[ib];
                ib++;
                reads++;
            }
            if (ka == 0 && kb == 0) break;
            if (ka != kb || da != db) return reads;
        }
    }
    return reads;
}

/* The X walk as 2.4 words it, in reads: each side's next cell, up to the word that decides. */
static uint64_t
x_walk_cmp_reads(const glimdd_sparse_t *A, const glimdd_sparse_t *B)
{
    uint64_t reads = 0;
    uint32_t pa = 0, pb = 0;
    for (;;) {
        while (pa < LIMDD_PAULI_WORDS && A->x.w[pa] == 0) pa++;
        while (pb < LIMDD_PAULI_WORDS && B->x.w[pb] == 0) pb++;
        const bool ax = pa < LIMDD_PAULI_WORDS, bx = pb < LIMDD_PAULI_WORDS;
        reads += (ax || A->n > 0 ? 1 : 0) + (bx || B->n > 0 ? 1 : 0);
        if (!ax && !bx) return reads;
        if (ax != bx || pa != pb || A->x.w[pa] != B->x.w[pb]) return reads;
        if (pa == LIMDD_PAULI_WORDS - 1) return reads;
        pa++;
        pb++;
    }
}
#endif

static int
cmp_case(const session_t *S, const operand_t *a, const operand_t *b)
{
    (void)S;
    const int want = own_cmp(&a->P, &b->P);
    const bool same_body = glimdd_lim_body(a->l) == glimdd_lim_body(b->l);
    test_assert((want == 0) == same_body);

    COUNT_OPEN();
    const int got = limdd_group->cmp(a->l, b->l);
#ifndef NDEBUG
    const uint64_t lookups = glimdd_count_lookups(), reads = glimdd_count_reads();
    test_assert(lookups == 0 && glimdd_count_lim_lookups() == 0);
    count_checks++;
    const bool hx_a = a->c != 0, hx_b = b->c != 0;
    if (same_body || hx_a != hx_b) {
        /* Equal bodies go to the scalars, and only one with an X-part decides: no read. */
        test_assert(reads == 0);
    } else {
        const uint64_t xr = hx_a ? 2 * (uint64_t)LIMDD_PAULI_WORDS : 0;
        const bool xsame = glimdd_xmask_cmp(&a->P.x, &b->P.x) == 0;
        /* The table's bound. */
        test_assert(reads <= xr + (S->k + 1) * ((uint64_t)a->P.nd + b->P.nd));
        /* And the walk the text words, cell by cell, so that a read past the accessor shows here too. */
        const uint64_t xwalk = hx_a ? x_walk_cmp_reads(&a->D, &b->D) : 0;
        test_assert(xwalk <= xr);
        if (!xsame) {
            /* X-parts apart: from the X cells, before any digit. */
            test_assert(reads == xwalk);
        } else {
            test_assert(reads == xwalk + digit_walk_reads(S, &a->D, &b->D));
        }
    }
#endif
    if (want != 0) test_assert((got < 0) == (want < 0) && got != 0);
    else test_assert(got == glimdd_wgt_cmp(a->w, b->w));

    /* The other way round. */
    const int other = limdd_group->cmp(b->l, a->l);
    test_assert((got > 0) == (other < 0) && (got < 0) == (other > 0));
    return 0;
}

static int
cmp_check(const session_t *S, const operand_t *a, const operand_t *b)
{
    const LIMDD_LIM Z = LIMDD_LIM_ZERO;
    COUNT_OPEN();
    test_assert(limdd_group->cmp(a->l, a->l) == 0);
    test_assert(limdd_group->cmp(Z, Z) == 0);
    test_assert(limdd_group->cmp(Z, a->l) < 0 && limdd_group->cmp(a->l, Z) > 0);
    COUNT_IS(0, 0);
    COUNT_LIM_IS(0);
    if (cmp_case(S, a, b)) return 1;

    /* Equal group parts: the scalars decide, with no read at all. */
    const EVBDD_WGT w2 = weight_random(S, &(uint64_t){ operand_key(a) ^ 3 * operand_key(b) });
    const glimdd_frame_t f = glimdd_scratch_open();
    operand_t c;
    if (operand_of(S, &a->P, w2, &c) || cmp_case(S, a, &c)) return 1;

    /* The same X-part and the digits one apart, where a walk is all it takes. */
    if (a->P.nd > 0 && S->q > 2) {
        part_t P = part_room(a->P.level, &a->P.x, a->P.nd);
        for (uint32_t i = 0; i < a->P.nd; i++) part_add(&P, &a->P.set[i], a->P.dig[i]);
        const uint32_t at = (uint32_t)(operand_key(a) % a->P.nd);
        P.dig[at] = (glimdd_dig_t)(1 + P.dig[at] % (S->q - 1));
        operand_t d;
        if (operand_of(S, &P, a->w, &d) || cmp_case(S, a, &d)) return 1;
    }
    /* One digit fewer, so one holds a set the other does not. */
    if (a->P.nd > 0) {
        part_t P = part_room(a->P.level, &a->P.x, a->P.nd);
        const uint32_t at = (uint32_t)(operand_key(a) % a->P.nd);
        for (uint32_t i = 0; i < a->P.nd; i++)
            if (i != at) part_add(&P, &a->P.set[i], a->P.dig[i]);
        operand_t d;
        if (operand_of(S, &P, a->w, &d) || cmp_case(S, a, &d)) return 1;
    }
    /* The same digits, one X bit apart, in each place it may be. */
    if (S->x && a->P.level < S->n) {
        part_t P = part_room(a->P.level, &a->P.x, a->P.nd + 1);
        for (uint32_t i = 0; i < a->P.nd; i++) part_add(&P, &a->P.set[i], a->P.dig[i]);
        glimdd_xmask_flip(&P.x, a->P.level + (uint32_t)(operand_key(a) % (S->n - a->P.level)));
        operand_t d;
        if (operand_of(S, &P, a->w, &d) || cmp_case(S, a, &d)) return 1;
    }
    FRAME_CLOSE(f);
    return 0;
}

/* --- split: lem:split, the rules of "split(l, var) in cells" ---------------------------------- */

typedef struct {
    bool entry, flip;
    uint32_t phase;         /* c, the digit on {var} */
    uint32_t np, ng;        /* the digits with top qubit var, and those of them that are gt's */
    part_t lo, hi, gt;
} own_split_t;

/* lem:split on the test's own sets. */
static own_split_t
own_split(const session_t *S, const part_t *P, uint32_t var)
{
    own_split_t O;
    memset(&O, 0, sizeof(O));
    O.flip = glimdd_xmask_has(&P->x, var);
    glimdd_xmask_t x = P->x;
    if (O.flip) glimdd_xmask_flip(&x, var);
    O.lo = part_room(var + 1, &x, (size_t)P->nd + 1);
    O.hi = part_room(var + 1, &x, 2 * (size_t)P->nd + 1);
    O.gt = part_room(var + 1, NULL, (size_t)P->nd + 1);
    for (uint32_t i = 0; i < P->nd; i++) {
        const glimdd_set_t *a = &P->set[i];
        if (a->a[0] == var) {
            O.np++;
            if (a->r == 1) {
                O.phase = P->dig[i];
            } else {
                glimdd_set_t b;
                memset(&b, 0, sizeof(b));
                b.r = (uint8_t)(a->r - 1);
                for (uint32_t j = 1; j < a->r; j++) b.a[j - 1] = a->a[j];
                part_add(&O.gt, &b, P->dig[i]);
                part_add(&O.hi, &b, P->dig[i]);
                O.ng++;
            }
        } else {
            part_add(&O.lo, a, P->dig[i]);
            part_add(&O.hi, a, P->dig[i]);
        }
    }
    part_collect(S, &O.lo);
    part_collect(S, &O.hi);
    part_collect(S, &O.gt);
    O.entry = O.flip || O.np != 0;
    return O;
}

/* Back together: l = ctl_var(gt) X_var^flip (I (x) A'), with gt = hi lo^-1, through the library's own operations. */
static int
split_reassembled(const session_t *S, const operand_t *a, uint32_t var, bool flip, LIMDD_LIM lo, LIMDD_LIM hi)
{
    const limdd_group_t *const g = limdd_group;
    const LIMDD_LIM gt = g->rdiv(hi, lo);
    const LIMDD_LIM ctl = g->ctl_at(var, gt);
    test_assert(ctl != 0);
    LIMDD_LIM t = ctl;
    if (flip) t = g->mul(t, g->flip_at(var));
    t = g->mul(t, lo);
    test_assert(glimdd_lim_body(t) == glimdd_lim_body(a->l));
    if (S->backend == QISQ2_MAP) test_assert(t == a->l);
    else test_assert(glimdd_wgt_cmp(g->weight(t), a->w) == 0);
    return 0;
}

static int
split_case(const session_t *S, uint64_t *rng, const operand_t *a, uint32_t var, bool reassemble)
{
    const uint32_t k = S->k, v = var / 64, c = a->c, nd = a->P.nd;
    const glimdd_frame_t f = glimdd_scratch_open();
    const own_split_t O = own_split(S, &a->P, var);
    size_t b0, l0, s0, b1, l1, s1;
    bool flip = !O.flip;
    LIMDD_LIM lo = 0, hi = 0;

    counts_of(S, &b0, &l0, &s0);
    if (!O.entry) {
        /* No entry at var: lo = hi = l, no read, no lookup of either kind, no new cell (L8 (d)). */
        COUNT_OPEN();
        limdd_group->split(a->l, var, &flip, &lo, &hi);
        COUNT_IS(0, 0);
        COUNT_LIM_IS(0);
        counts_of(S, &b1, &l1, &s1);
        test_assert(b1 == b0 && l1 == l0 && s1 == s0);
        test_assert(!flip && lo == a->l && hi == a->l);
        FRAME_CLOSE(f);
        return 0;
    }

    /* The rule, from what the test made. */
    const uint32_t cp = x_words(&O.lo.x), nt = nd - O.np;
    uint64_t lookups = 0, reads = 0;
    if (O.np == 0) {
        lookups = O.lo.x.w[v] != 0 ? 1 : 0;
        reads = c + (nt > 0 ? 1 : 0);
    } else if (k == 0) {
        lookups = cp;
        reads = c + O.np + (nt > 0 ? 1 : 0);
    } else {
        const uint32_t s = common_suffix(O.hi.nd, O.hi.key, O.hi.dig, O.lo.nd, O.lo.key, O.lo.dig);
        lookups = cp + (O.ng != 0 ? (O.hi.nd - s) + cp : 0);
        reads = c + nd + (nd >= GLIMDD_NNZ_SAT ? nd : 0);
    }
    COUNT_OPEN();
    limdd_group->split(a->l, var, &flip, &lo, &hi);
    COUNT_IS(lookups, reads);
    /* LIM lookups: one if hi = lo, otherwise two (2.4). */
    COUNT_LIM_IS(O.ng == 0 && O.phase == 0 ? 1 : 2);
    counts_of(S, &b1, &l1, &s1);

    /* New cells: at most what it looked up, so at k = 0, W = 1 at most one (L8 (d)). And LIM buckets: at most two, and one if hi = lo. */
    test_assert(b1 - b0 <= lookups);
    if (k == 0 && LIMDD_PAULI_WORDS == 1) test_assert(b1 - b0 <= 1);
    test_assert(l1 - l0 <= (lo == hi ? 1u : 2u));
    if (k == 0) test_assert(reads <= LIMDD_PAULI_WORDS + 2 && lookups <= cp);
    else test_assert(lookups <= 2 * (uint64_t)cp + O.hi.nd);

    test_assert(flip == O.flip);
    const EVBDD_WGT whi = own_phase(a->w, O.phase);
    if (result_check(S, rng, &O.lo, lo, a->w) || result_check(S, rng, &O.hi, hi, whi)) return 1;
    test_assert((lo == hi) == (O.ng == 0 && O.phase == 0));
    /* k = 0 and no digits in gt: one body. */
    if (O.ng == 0) test_assert(glimdd_lim_body(lo) == glimdd_lim_body(hi));
    if (reassemble && split_reassembled(S, a, var, flip, lo, hi)) return 1;
    FRAME_CLOSE(f);
    return 0;
}

static int
split_check(const session_t *S, uint64_t *rng, const operand_t *a)
{
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(a->l, &top, &has_x, &has_low, &nnz);
    const uint32_t level = a->P.level;
    if (level >= S->n) return 0;
    /* At its top qubit, where it has an entry; above it, where it has none. */
    if (top < S->n && split_case(S, rng, a, top, true)) return 1;
    if (top > level && split_case(S, rng, a, level, false)) return 1;
    if (top < S->n && top > level + 1 && split_case(S, rng, a, level + (uint32_t)rnd_below(rng, top - level), false)) return 1;
    return 0;
}

/* --- ctl_at, flip_at, apply_basis, the shapes ------------------------------------------------ */

static int
ctl_check(const session_t *S, uint64_t *rng, const operand_t *a)
{
    const limdd_group_t *const g = limdd_group;
    const uint32_t level = a->P.level;
    if (level >= S->n) return 0;
    const uint32_t var = level;
    const glimdd_frame_t f = glimdd_scratch_open();

    /* A label of D_{k-1} on the qubits past var: a's digits there, of arity <= k. */
    part_t G = part_room(var + 1, NULL, (size_t)a->P.nd + 1);
    for (uint32_t i = 0; i < a->P.nd; i++)
        if (a->P.set[i].a[0] > var && a->P.set[i].r <= S->k) part_add(&G, &a->P.set[i], a->P.dig[i]);
    const uint32_t c = (uint32_t)rnd_below(rng, S->q);
    operand_t g0;
    if (operand_of(S, &G, g->phase(c), &g0)) return 1;

    part_t want = part_room(var, NULL, (size_t)G.nd + 1);
    for (uint32_t i = 0; i < G.nd; i++) {
        glimdd_set_t b;
        memset(&b, 0, sizeof(b));
        b.r = (uint8_t)(G.set[i].r + 1);
        b.a[0] = (uint8_t)var;
        for (uint32_t j = 0; j < G.set[i].r; j++) b.a[j + 1] = G.set[i].a[j];
        part_add(&want, &b, G.dig[i]);
    }
    if (c != 0) {
        const glimdd_set_t b = set_first(var, 1);
        part_add(&want, &b, c);
    }
    part_collect(S, &want);

    COUNT_OPEN();
    const LIMDD_LIM r = g->ctl_at(var, g0.l);
    COUNT_IS((uint64_t)G.nd + (c != 0 ? 1 : 0), G.nd);
    COUNT_LIM_IS(1);
    test_assert(r != 0);
    if (result_check(S, rng, &want, r, EVBDD_ONE)) return 1;

    /* Refused. An X-part: no read. */
    if (S->x && var + 1 < S->n) {
        part_t P = part_room(var + 1, NULL, (size_t)G.nd + 1);
        for (uint32_t i = 0; i < G.nd; i++) part_add(&P, &G.set[i], G.dig[i]);
        glimdd_xmask_flip(&P.x, var + 1 + (uint32_t)rnd_below(rng, S->n - var - 1));
        const LIMDD_LIM l = glimdd_lim_make(&P.x, P.nd, P.key, P.dig, g->phase(c));
        COUNT_OPEN();
        test_assert(g->ctl_at(var, l) == 0);
        COUNT_IS(0, 0);
        COUNT_LIM_IS(0);
    }
    /* A scalar that is no power of w_q: no read needed, and no lookup. */
    {
        const EVBDD_WGT half = S->backend == QISQ2_MAP ? qisq2_lookup(1, 2, 0, 1, 0, 1, 0, 1) : complex_lookup(0.5, 0.0);
        const LIMDD_LIM l = g->with_weight(g0.l, half);
        COUNT_OPEN();
        test_assert(g->ctl_at(var, l) == 0);
#ifndef NDEBUG
        test_assert(glimdd_count_lookups() == 0 && glimdd_count_lim_lookups() == 0 && glimdd_count_reads() <= G.nd);
        count_checks++;
#endif
        test_assert(g->ctl_at(var, LIMDD_LIM_ZERO) == 0);
    }
    /* An odd power of w_2q is a scalar of the group with X, and no power of w_q. */
    if (glimdd_omega2q_entry(1) != EVBDD_ZERO) {
        const LIMDD_LIM l = g->with_weight(g0.l, glimdd_omega2q(1));
        COUNT_OPEN();
        test_assert(g->ctl_at(var, l) == 0);
#ifndef NDEBUG
        test_assert(glimdd_count_lookups() == 0 && glimdd_count_lim_lookups() == 0 && glimdd_count_reads() <= G.nd);
        count_checks++;
#endif
    }
    /* A digit of arity k + 1: it reads at most the digits, and looks nothing up. */
    if (var + 1 + S->k + 1 <= S->n && S->q > 1) {
        part_t P = part_room(var + 1, NULL, (size_t)G.nd + 2);
        for (uint32_t i = 0; i < G.nd; i++) part_add(&P, &G.set[i], G.dig[i]);
        const glimdd_set_t top = set_first(S->n - (S->k + 1), S->k + 1);
        part_add(&P, &top, 1);
        const LIMDD_LIM l = glimdd_lim_make(&P.x, P.nd, P.key, P.dig, g->phase(c));
        COUNT_OPEN();
        test_assert(g->ctl_at(var, l) == 0);
#ifndef NDEBUG
        test_assert(glimdd_count_lookups() == 0 && glimdd_count_lim_lookups() == 0 && glimdd_count_reads() <= P.nd);
        count_checks++;
#endif
    }
    FRAME_CLOSE(f);
    return 0;
}

static int
flip_check(const session_t *S, uint64_t *rng, const operand_t *a)
{
    const limdd_group_t *const g = limdd_group;
    test_assert((g->flip_at != NULL) == S->x);
    if (!S->x || S->n == 0) return 0;
    const uint32_t var = (uint32_t)(operand_key(a) % S->n);
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t want = part_room(var, NULL, 1);
    glimdd_xmask_flip(&want.x, var);
    COUNT_OPEN();
    const LIMDD_LIM r = g->flip_at(var);
    COUNT_IS(1, 0);
    COUNT_LIM_IS(1);
    if (result_check(S, rng, &want, r, EVBDD_ONE)) return 1;
    /* X_var squared is the identity, and made the other way is the same label. */
    test_assert(g->mul(r, r) == LIMDD_LIM_IDENTITY);
    test_assert(glimdd_lim_make(&want.x, 0, NULL, NULL, EVBDD_ONE) == r);
    FRAME_CLOSE(f);
    return 0;
}

/* The digit sum of a part on a basis state, the bits as they came. */
static uint64_t
own_sum(const part_t *P, const uint64_t *bits)
{
    uint64_t sum = 0;
    for (uint32_t i = 0; i < P->nd; i++) {
        bool inside = true;
        for (uint32_t j = 0; j < P->set[i].r; j++) {
            const uint32_t q = P->set[i].a[j];
            if (((bits[q / 64] >> (q % 64)) & 1) == 0) inside = false;
        }
        if (inside) sum += P->dig[i];
    }
    return sum;
}

static int
apply_check(const session_t *S, uint64_t *rng, const operand_t *a)
{
    const glimdd_set_t *sets = a->P.set;
    for (uint32_t round = 0; round < 3; round++) {
        uint64_t bits[LIMDD_PAULI_WORDS], before[LIMDD_PAULI_WORDS];
        for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) bits[i] = rnd(rng);
        /* Often enough a state on which some digit counts, and on X bits too, so that the order of XOR and sum shows. */
        if (a->P.nd > 0 && round > 0) {
            const glimdd_set_t *s = &sets[rnd_below(rng, a->P.nd)];
            for (uint32_t j = 0; j < s->r; j++) bits[s->a[j] / 64] |= UINT64_C(1) << (s->a[j] % 64);
            /* And now and then the X-part removed under it, so that the digit counts only by the bits as they came. */
            if (round == 2) {
                for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) bits[i] &= ~a->P.x.w[i];
                for (uint32_t j = 0; j < s->r; j++) bits[s->a[j] / 64] |= UINT64_C(1) << (s->a[j] % 64);
            }
        }
        memcpy(before, bits, sizeof(bits));
        const uint32_t want = (uint32_t)(own_sum(&a->P, bits) % S->q);
        COUNT_OPEN();
        const uint32_t j = limdd_group->apply_basis(a->l, a->P.level, bits);
        COUNT_IS(0, (uint64_t)a->c + a->P.nd);
        COUNT_LIM_IS(0);
        test_assert(j == want);
        for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) test_assert(bits[i] == (before[i] ^ a->P.x.w[i]));
    }
    return 0;
}

static int
shape_check(const session_t *S, uint64_t *rng, const operand_t *a)
{
    const bool low = summary_part(S, &a->P).has_low;
    COUNT_OPEN();
    const bool high = glimdd_lim_is_high_shape(a->l);
    COUNT_IS(0, 0);
    COUNT_LIM_IS(0);
    test_assert(high == !low);
    if (!low) {
        COUNT_OPEN();
        test_assert(glimdd_lim_drop_low(a->l) == a->l);
        COUNT_IS(0, 0);
        COUNT_LIM_IS(0);
        return 0;
    }
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t want = part_room(a->P.level, &a->P.x, (size_t)a->P.nd + 1);
    for (uint32_t i = 0; i < a->P.nd; i++)
        if (a->P.set[i].r == S->k + 1) part_add(&want, &a->P.set[i], a->P.dig[i]);
    part_collect(S, &want);
    const glimdd_sparse_t *const in[1] = { &a->D };
    const uint64_t lookups = rule_build(&want.x, want.nd, want.key, want.dig, in, 1);
    /* The table's: at most nnz_r + c(x). */
    test_assert(lookups <= (uint64_t)want.nd + a->c);
    COUNT_OPEN();
    const LIMDD_LIM r = glimdd_lim_drop_low(a->l);
    COUNT_IS(lookups, reads_of(a));
    COUNT_LIM_IS(1);
    if (result_check(S, rng, &want, r, a->w)) return 1;
    test_assert(glimdd_lim_is_high_shape(r));
    test_assert(glimdd_lim_drop_low(r) == r);
    FRAME_CLOSE(f);
    return 0;
}

/* --- One round of it ------------------------------------------------------------------------ */

/* Up to <most> digits at most, on Q_level, in the frame. */
static part_t
part_upto(const session_t *S, uint64_t *rng, uint32_t level, uint32_t most)
{
    part_t P = part_alloc(level, most + 1);
    x_random(S, rng, level, &P.x);
    uint32_t *picked = (uint32_t *)glimdd_scratch_alloc(((size_t)most + 1) * sizeof(uint32_t));
    digits_random(S, rng, &P, (uint32_t)rnd_below(rng, most + 1), picked);
    return P;
}

/* b from a, in the ways an operation can share with its operands. */
static part_t
partner_of(const session_t *S, uint64_t *rng, const part_t *A, uint32_t most)
{
    const uint32_t level = A->level;
    part_t B = part_alloc(level, A->nd + most + 1);
    const uint64_t how = rnd_below(rng, 8);
    switch (how) {
    case 0: /* no digits, only an X-part: the product has a's digit list */
        x_random(S, rng, level, &B.x);
        break;
    case 1: /* a's digits under another X-part */
        x_random(S, rng, level, &B.x);
        for (uint32_t i = 0; i < A->nd; i++) part_add(&B, &A->set[i], A->dig[i]);
        break;
    case 2: /* a's digits and a's X-part, so the X-parts cancel */
        B.x = A->x;
        for (uint32_t i = 0; i < A->nd; i++) part_add(&B, &A->set[i], A->dig[i]);
        break;
    case 3: /* the digits that cancel a's: the merge leaves nothing, or what a's sum leaves */
        x_random(S, rng, level, &B.x);
        for (uint32_t i = 0; i < A->nd; i++) part_add(&B, &A->set[i], S->q - A->dig[i]);
        break;
    case 4: /* the deeper half of a's digits, so that a suffix may be shared */
        B.x = A->x;
        {
            const glimdd_frame_t f = glimdd_scratch_open();
            const sorted_t *e = part_sorted(A);
            for (uint32_t i = A->nd / 2; i < A->nd; i++) part_add(&B, &e[i].s, e[i].d);
            glimdd_scratch_close(f);
        }
        break;
    case 5: /* one word of a's X-part emptied */
        B.x = A->x;
        B.x.w[rnd_below(rng, LIMDD_PAULI_WORDS)] = 0;
        for (uint32_t i = 0; i < A->nd; i++) part_add(&B, &A->set[i], A->dig[i]);
        break;
    default: { /* apart */
        x_random(S, rng, level, &B.x);
        uint32_t *picked = (uint32_t *)glimdd_scratch_alloc(((size_t)most + 1) * sizeof(uint32_t));
        digits_random(S, rng, &B, (uint32_t)rnd_below(rng, most + 1), picked);
        break;
    }
    }
    return B;
}

/* Every operation on two labels that may share: their results by L8, and their cost by L8 (i). */
static int
ops_round(const session_t *S, uint64_t *rng, uint32_t most)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    const uint32_t level = level_random(S, rng);
    const part_t Pa = part_upto(S, rng, level, most), Pb = partner_of(S, rng, &Pa, most);
    operand_t a, b;
    if (operand_of(S, &Pa, weight_random(S, rng), &a) || operand_of(S, &Pb, weight_random(S, rng), &b)) return 1;

    if (mul_check(S, rng, &a, &b) || mul_check(S, rng, &b, &a)) return 1;
    if (inverse_check(S, rng, &a)) return 1;
    if (div_check(S, rng, &a, &b) || quotient_check(S)) return 1;
    if (zero_checks(S, &a) || zero_scalar_checks(S)) return 1;
    if (cmp_check(S, &a, &b)) return 1;
    if (split_check(S, rng, &a) || split_check(S, rng, &b)) return 1;
    if (ctl_check(S, rng, &a)) return 1;
    if (flip_check(S, rng, &a)) return 1;
    if (apply_check(S, rng, &a) || apply_check(S, rng, &b)) return 1;
    if (shape_check(S, rng, &a)) return 1;
    FRAME_CLOSE(f);
    return 0;
}

/* (e), on results: an X-part only in word 1 at W >= 2, by mul, split and inverse, is one X cell of word 1, the head. */
static int
results_one_word(const session_t *S, uint64_t *rng)
{
    if (!S->x || S->n < 66) return 0;
    const limdd_group_t *const g = limdd_group;
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t P = part_room(64, NULL, 2);
    glimdd_xmask_flip(&P.x, 64);
    glimdd_xmask_flip(&P.x, 65);

    LIMDD_LIM results[3];
    results[0] = g->mul(g->flip_at(64), g->flip_at(65));
    bool flip;
    LIMDD_LIM hi;
    g->split(g->mul(results[0], g->flip_at(63)), 63, &flip, &results[1], &hi);
    test_assert(flip && hi == results[1]);
    results[2] = g->inverse(results[0]);
    for (uint32_t i = 0; i < 3; i++) {
        const uint64_t body = glimdd_lim_body(results[i]);
        uint64_t w0, w1;
        glimdd_body_cell(body, &w0, &w1);
        test_assert((w1 >> 40) == (UINT64_C(0x800000) | 1));
        test_assert(w0 == UINT64_C(3));
        raw_t R;
        if (raw_read(S, body, &R)) return 1;
        test_assert(R.nx == 1 && R.xcell[LIMDD_PAULI_WORDS - 1 < 1 ? 0 : 1] == body);
        if (label_check(S, rng, &P, results[i], EVBDD_ONE, RESULT_LANES)) return 1;
    }
    FRAME_CLOSE(f);
    return 0;
}

/* (g), on results: masks that look like keys, by the product and the split, with the digit {0} and without. */
static int
results_raw_masks(const session_t *S, uint64_t *rng)
{
    if (!S->x || S->n < 64 || S->q < 2) return 0;
    const limdd_group_t *const g = limdd_group;
    const glimdd_set_t zero = set_first(0, 1);
    static const struct { uint64_t mask; uint32_t below; } cases[] = { { UINT64_C(7) << 48, 47 }, { UINT64_C(0xff) << 56, 55 } };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        part_t PX = part_room(0, NULL, 2), PD = part_room(0, NULL, 2), PB = part_room(0, NULL, 2);
        PX.x.w[0] = cases[i].mask;
        part_add(&PD, &zero, 1);
        PB.x.w[0] = cases[i].mask;
        part_add(&PB, &zero, 1);
        const LIMDD_LIM X = glimdd_lim_make(&PX.x, 0, NULL, NULL, EVBDD_ONE);
        const LIMDD_LIM Dz = glimdd_lim_make(&PD.x, 1, PD.key, PD.dig, EVBDD_ONE);

        /* D X and X D: {0} is not under the mask, so one label. */
        const LIMDD_LIM both = g->mul(Dz, X);
        test_assert(g->mul(X, Dz) == both);
        if (label_check(S, rng, &PB, both, EVBDD_ONE, RESULT_LANES)) return 1;
        test_assert(glimdd_lim_body(both) != glimdd_lim_body(X) && glimdd_lim_body(both) != glimdd_lim_body(Dz));

        /* Split the digit off: the mask, on no digits, is X's own body. */
        bool flip;
        LIMDD_LIM lo, hi;
        g->split(both, 0, &flip, &lo, &hi);
        test_assert(!flip && lo == X && hi == g->with_weight(X, g->phase(1 % S->q)));

        /* And the mask got by a split: one qubit more above it, in word 0. */
        part_t PU = part_room(cases[i].below, NULL, 1);
        PU.x.w[0] = cases[i].mask | UINT64_C(1) << cases[i].below;
        const LIMDD_LIM U = glimdd_lim_make(&PU.x, 0, NULL, NULL, EVBDD_ONE);
        g->split(U, cases[i].below, &flip, &lo, &hi);
        test_assert(flip && lo == X && hi == X);
        PX.level = cases[i].below + 1;
        if (label_check(S, rng, &PX, lo, EVBDD_ONE, RESULT_LANES)) return 1;
        FRAME_CLOSE(f);
    }
    return 0;
}

/* --- (f): split across the word boundary, in a fresh session per case, as a count hangs on the table -- */

typedef struct {
    uint32_t var;
    uint32_t x[3], nx;
    bool digit_at_var, digit_below;
    uint32_t new_cells;    /* at k = 0 */
} boundary_case_t;

static const boundary_case_t boundary_cases[] = {
    { 62, { 62, 63, 64 }, 3, false, false, 1 },
    { 62, { 62, 63, 64 }, 3, true, false, 2 },
    { 63, { 63, 64, 0 }, 2, false, false, 0 },
    { 63, { 63, 64, 0 }, 2, true, false, 1 },
    { 64, { 64, 65, 0 }, 2, false, false, 1 },
    { 64, { 64, 65, 0 }, 2, true, false, 1 },
    /* The same with a digit deeper down, which the X cells' tails then hold. */
    { 62, { 62, 63, 64 }, 3, false, true, 1 },
    { 62, { 62, 63, 64 }, 3, true, true, 2 },
    { 63, { 63, 64, 0 }, 2, false, true, 0 },
    { 63, { 63, 64, 0 }, 2, true, true, 1 },
    { 64, { 64, 65, 0 }, 2, false, true, 1 },
    { 64, { 64, 65, 0 }, 2, true, true, 1 },
    /* Bit 63 alone in word 0, nothing in word 1: lo's head is the digit list, or the identity body. */
    { 63, { 63, 0, 0 }, 1, false, true, 0 },
    { 63, { 63, 0, 0 }, 1, false, false, 0 },
};

static uint32_t boundary_ran = 0;

static int
boundary_session(const session_t *S)
{
    uint64_t rng = S->seed ^ S->mode;
    const boundary_case_t *K = &boundary_cases[S->mode];
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t P = part_room(K->var, NULL, 4);
    for (uint32_t i = 0; i < K->nx; i++) glimdd_xmask_flip(&P.x, K->x[i]);
    if (K->digit_at_var) {
        const glimdd_set_t a = set_first(K->var, 1);
        part_add(&P, &a, 1);
    }
    if (K->digit_below) {
        const glimdd_set_t a = set_first(65, 1);
        part_add(&P, &a, 1);
    }
    operand_t a;
    if (operand_of(S, &P, EVBDD_ONE, &a)) return 1;

    /* The old cells, for lo's head. */
    size_t b0, l0, s0, b1, l1, s1;
    glimdd_table_counts(&b0, &l0, &s0);
    bool flip;
    LIMDD_LIM lo, hi;
    limdd_group->split(a.l, K->var, &flip, &lo, &hi);
    glimdd_table_counts(&b1, &l1, &s1);
    if (b1 - b0 != K->new_cells) fprintf(stderr, "split at %u: %zu new cells, wanted %u\n", K->var, b1 - b0, K->new_cells);
    test_assert(b1 - b0 == K->new_cells);
    test_assert(s1 == s0);
    test_assert(flip == glimdd_xmask_has(&P.x, K->var));
    /* LIM lookups: one if hi = lo, otherwise two; all new here, but for the identity, which every session has. */
    test_assert(l1 - l0 == (lo == LIMDD_LIM_IDENTITY ? 0u : lo == hi ? 1u : 2u));
    test_assert((lo == hi) == !K->digit_at_var);

    /* At var = 63, with bit 63 alone in word 0 and no digit there, lo's head is word 1's old cell. */
    if (K->var == 63 && !K->digit_at_var) {
        test_assert(lo == hi);
        test_assert(glimdd_lim_body(lo) == a.D.xtail[0]);
        if (K->nx == 2) test_assert(glimdd_lim_body(lo) == a.D.xcell[LIMDD_PAULI_WORDS - 1 < 1 ? 0 : 1]);
    }
    if (split_case(S, &rng, &a, K->var, true)) return 1;
    boundary_ran++;
    FRAME_CLOSE(f);
    return 0;
}

/* At k = 1, what k = 0 does not have: a digit list with a gt, and hi's own X cells, on Q_var across the words. */
static int
boundary_k1_session(const session_t *S)
{
    uint64_t rng = S->seed ^ S->mode;
    const boundary_case_t *K = &boundary_cases[S->mode];
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t P = part_room(K->var, NULL, 6);
    for (uint32_t i = 0; i < K->nx; i++) glimdd_xmask_flip(&P.x, K->x[i]);
    /* {var, 65}: a gt digit on {65}, and {65} below it: they merge. And {var}: the phase. */
    glimdd_set_t a2 = set_first(K->var, 2);
    a2.a[1] = 65;
    part_add(&P, &a2, 1);
    if (K->digit_at_var) {
        const glimdd_set_t a1 = set_first(K->var, 1);
        part_add(&P, &a1, 1);
    }
    if (K->digit_below) {
        const glimdd_set_t a1 = set_first(65, 1);
        part_add(&P, &a1, S->q - 1);
    }
    operand_t a;
    if (operand_of(S, &P, EVBDD_ONE, &a) || split_case(S, &rng, &a, K->var, true)) return 1;
    boundary_ran++;
    FRAME_CLOSE(f);
    return 0;
}

static int
l8_boundary(void)
{
    if (TEST_MAX_QUBITS < 66) {
        printf("L8 (f): no word boundary at this width\n");
        return 0;
    }
    const size_t count = sizeof(boundary_cases) / sizeof(boundary_cases[0]);
    for (size_t i = 0; i < count; i++) {
        session_t S = session_of(66, 0, 4, true, COMP_HASHMAP, boundary_session);
        S.mode = (uint32_t)i;
        if (session_run(&S)) {
            fprintf(stderr, "(f), case %zu\n", i);
            return 1;
        }
        session_t E = session_of(66, 0, 4, true, QISQ2_MAP, boundary_session);
        E.mode = (uint32_t)i;
        if (session_run(&E)) {
            fprintf(stderr, "(f), case %zu, qisq2\n", i);
            return 1;
        }
        session_t K = session_of(66, 1, 3, true, COMP_HASHMAP, boundary_k1_session);
        K.mode = (uint32_t)i;
        if (session_run(&K)) {
            fprintf(stderr, "(f), case %zu, k = 1\n", i);
            return 1;
        }
    }
    printf("L8 (f): split across the word boundary, %u fresh sessions at k = 0 and k = 1\n", boundary_ran);
    return 0;
}

/* --- L2 on labels: every mul, conj, split and apply record, byte for byte --------------------- */

/*
 * The records again, on labels placed at l0 in {0, n - m}, plus l0 = 62 where the width has a word
 * boundary (design 5.2): x and the digits exactly, through the one conversion of this file, and the
 * scalar through its phase digit, exact on qisq2 and within the band on complex. The labels' sets are
 * global, so that a placement needs no layout: only a mask, read as qubits from l0.
 */

/* The digits d_0 .. d_{M-1} of a record as a part's, at the placement. */
static void
fx_add_digits(part_t *P, const uint8_t *d, uint32_t m, uint32_t k, uint32_t l0)
{
    const lgf_sets_t *T = lgf_sets_of((int)m, (int)k);
    const uint8_t *mask = lgf_u8 + T->mask;
    for (uint32_t j = 0; j < T->M; j++) {
        if (d[j] != 0) {
            const glimdd_set_t a = fx_mask_set(mask[j], m, l0);
            part_add(P, &a, d[j]);
        }
    }
}

/* A record's element on m qubits as the part of a label placed at l0. */
static part_t
fx_part(uint32_t off, uint32_t m, uint32_t k, uint32_t l0)
{
    const uint32_t M = lgf_sets_of((int)m, (int)k)->M;
    part_t P = part_alloc(l0, M + 1);
    P.x = fx_to_xmask(lgf_u8[off], m, l0);
    fx_add_digits(&P, lgf_u8 + off + 1, m, k, l0);
    return P;
}

/* A record's element: its phase in Z_P. */
static uint32_t
fx_phase(uint32_t off, uint32_t m, uint32_t k)
{
    return lgf_u8[off + 1 + lgf_sets_of((int)m, (int)k)->M];
}

/* w_P^p as the omega table holds it: EVBDD_ZERO where a power is absent. */
static EVBDD_WGT
fx_weight(const session_t *S, uint32_t P, uint32_t p)
{
    return glimdd_omega2q_entry(p * (2 * S->q / P));
}

static LIMDD_LIM
fx_label(const part_t *P, EVBDD_WGT w)
{
    return glimdd_lim_make(&P->x, P->nd, P->key, P->dig, w);
}

/* A label against a record's element, byte for byte: x and the digits, and the phase digit in Z_P. */
static int
fx_label_same(const session_t *S, const char *what, LIMDD_LIM l, const part_t *want, uint32_t P, uint32_t phase)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    raw_t R;
    const sorted_t *e = part_sorted(want);
    if (label_read(S, l, &R)) return 1;
    bool same = R.nd == want->nd && glimdd_xmask_cmp(&R.x, &want->x) == 0;
    for (uint32_t j = 0; same && j < want->nd; j++) same = R.key[j] == glimdd_set_skey(&e[j].s) && R.dig[j] == e[j].d;
    uint32_t p = UINT32_MAX;
    const bool root = glimdd_wgt_phase_digit(limdd_group->weight(l), P, &p);
    if (!same || !root || p != phase) {
        fprintf(stderr, "%s: same group part %d; phase digit in Z_%u: found %d, %u, wanted %u; the label: ", what, same, P, root, p, phase);
        limdd_group->fprint(stderr, l);
        fprintf(stderr, "\n");
    }
    test_assert(same && root && p == phase);
    if (summary_check(S, want, l, &R)) return 1;
    FRAME_CLOSE(f);
    return 0;
}

static uint64_t l2_mul_cases = 0, l2_conj_cases = 0, l2_split_cases = 0, l2_apply_cases = 0, l2_free_cases = 0;

/* Which records ran, one by one. */
static bool l2_ran_mul[LGF_N_MUL], l2_ran_conj[LGF_N_CONJ], l2_ran_split[LGF_N_SPLIT], l2_ran_apply[LGF_N_APPLY];

static int
l2_mul(const session_t *S, const lgf_mul_t *R, uint32_t l0)
{
    const limdd_group_t *const g = limdd_group;
    const uint32_t m = R->m, k = R->k, P = R->P;
    const glimdd_frame_t f = glimdd_scratch_open();
    const part_t pa = fx_part(R->a, m, k, l0), pb = fx_part(R->b, m, k, l0), pab = fx_part(R->ab, m, k, l0), pinv = fx_part(R->ainv, m, k, l0);
    const uint32_t ca = fx_phase(R->a, m, k), cb = fx_phase(R->b, m, k), cab = fx_phase(R->ab, m, k), cinv = fx_phase(R->ainv, m, k);

    /* On qisq2 at q = 8 an odd phase has no weight (design 2.5): then the labels go without their
     * scalars, and only the phase the product adds is compared, which is even (2 Phi). */
    const EVBDD_WGT wa = fx_weight(S, P, ca), wb = fx_weight(S, P, cb);
    const bool carry = wa != EVBDD_ZERO && wb != EVBDD_ZERO;
    if (!carry) l2_free_cases++;
    const LIMDD_LIM la = fx_label(&pa, carry ? wa : EVBDD_ONE), lb = fx_label(&pb, carry ? wb : EVBDD_ONE);
    const uint32_t eab = carry ? cab : (cab + 2 * P - ca - cb) % P, einv = carry ? cinv : (cinv + ca) % P;

    const LIMDD_LIM ab = g->mul(la, lb);
    if (fx_label_same(S, "ab", ab, &pab, P, eab)) return 1;
    const LIMDD_LIM ainv = g->inverse(la);
    if (fx_label_same(S, "ainv", ainv, &pinv, P, einv)) return 1;

    /* a a^-1 = a^-1 a = 1, and the two divisions take the product back. */
    const part_t none = part_alloc(l0, 1);
    if (fx_label_same(S, "a ainv", g->mul(la, ainv), &none, P, 0)) return 1;
    if (fx_label_same(S, "ainv a", g->mul(ainv, la), &none, P, 0)) return 1;
    if (fx_label_same(S, "ldiv(a, ab)", g->ldiv(la, ab), &pb, P, carry ? cb : 0)) return 1;
    if (fx_label_same(S, "rdiv(ab, b)", g->rdiv(ab, lb), &pa, P, carry ? ca : 0)) return 1;
    FRAME_CLOSE(f);
    l2_mul_cases++;
    return 0;
}

static int
l2_conj(const session_t *S, const lgf_conj_t *R, uint32_t l0)
{
    const limdd_group_t *const g = limdd_group;
    const uint32_t m = R->m, k = R->k, q = R->q;
    const uint32_t M = lgf_sets_of((int)m, (int)k)->M;
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t pd = part_alloc(l0, M + 1), ppsi = part_alloc(l0, M + 1), pr = part_alloc(l0, 1);
    fx_add_digits(&pd, lgf_u8 + R->d, m, k, l0);
    fx_add_digits(&ppsi, lgf_u8 + R->psi, m, k, l0);
    pr.x = fx_to_xmask(R->r, m, l0);
    const LIMDD_LIM ld = fx_label(&pd, EVBDD_ONE), lr = fx_label(&pr, EVBDD_ONE);

    /* First X^r times D(d), which is w_q^Phi D(Psi) X^r; times X^r once more, that leaves w_q^Phi D(Psi). */
    const LIMDD_LIM half = g->mul(lr, ld);
    part_t ppsix = part_alloc(l0, M + 1);
    fx_add_digits(&ppsix, lgf_u8 + R->psi, m, k, l0);
    ppsix.x = pr.x;
    if (fx_label_same(S, "X^r D", half, &ppsix, q, R->phi)) return 1;
    if (fx_label_same(S, "X^r D X^r", g->mul(half, lr), &ppsi, q, R->phi)) return 1;
    FRAME_CLOSE(f);
    l2_conj_cases++;
    return 0;
}

static int
l2_split(const session_t *S, const lgf_split_t *R, uint32_t l0)
{
    const limdd_group_t *const g = limdd_group;
    const uint32_t m = R->m, k = R->k, P = R->P, q = R->q, M1 = lgf_sets_of((int)m - 1, (int)k)->M;
    const glimdd_frame_t f = glimdd_scratch_open();
    const part_t pg = fx_part(R->g, m, k, l0), pA = fx_part(R->A, m - 1, k, l0 + 1), pgt = fx_part(R->gt, m - 1, k, l0 + 1);
    const uint32_t cg = fx_phase(R->g, m, k), cA = fx_phase(R->A, m - 1, k), cgt = fx_phase(R->gt, m - 1, k);
    test_assert(glimdd_xmask_is_zero(&pgt.x));

    const EVBDD_WGT wg = fx_weight(S, P, cg);
    const bool carry = wg != EVBDD_ZERO;
    if (!carry) l2_free_cases++;
    const LIMDD_LIM lg = fx_label(&pg, carry ? wg : EVBDD_ONE);

    bool flip = R->xtop == 0;
    LIMDD_LIM lo = 0, hi = 0;
    g->split(lg, l0, &flip, &lo, &hi);
    test_assert(flip == (R->xtop != 0));

    /* lo = A, with g's scalar. hi = gt A, as the record has them: the digits added mod q, set by set. */
    if (fx_label_same(S, "lo = A", lo, &pA, P, carry ? cA : 0)) return 1;
    const uint8_t *sA = lgf_u8 + R->A + 1, *sg = lgf_u8 + R->gt + 1;
    uint8_t lane[256];
    for (uint32_t j = 0; j < M1; j++) lane[j] = (uint8_t)((sA[j] + sg[j]) % q);
    part_t phi = part_alloc(l0 + 1, M1 + 1);
    phi.x = pA.x;
    fx_add_digits(&phi, lane, m - 1, k, l0 + 1);
    if (fx_label_same(S, "hi = gt A", hi, &phi, P, ((carry ? cA : 0) + cgt) % P)) return 1;

    /* Back together, with the record's gt: g = ctl_l(gt) X_l^xtop (I (x) A). */
    const EVBDD_WGT wgt = fx_weight(S, P, cgt);
    test_assert(wgt != EVBDD_ZERO);
    const LIMDD_LIM ctl = g->ctl_at(l0, fx_label(&pgt, wgt));
    test_assert(ctl != 0);
    LIMDD_LIM t = ctl;
    if (R->xtop != 0) t = g->mul(t, g->flip_at(l0));
    t = g->mul(t, lo);
    if (fx_label_same(S, "ctl X lo", t, &pg, P, carry ? cg : 0)) return 1;
    FRAME_CLOSE(f);
    l2_split_cases++;
    return 0;
}

static int
l2_apply(const session_t *S, const lgf_apply_t *R, uint32_t l0)
{
    const uint32_t m = R->m, k = R->k, P = R->P, q = R->q;
    const glimdd_frame_t f = glimdd_scratch_open();
    const part_t pg = fx_part(R->g, m, k, l0);
    const uint32_t cg = fx_phase(R->g, m, k);
    const EVBDD_WGT wg = fx_weight(S, P, cg);
    const LIMDD_LIM lg = fx_label(&pg, wg != EVBDD_ZERO ? wg : EVBDD_ONE);

    /* As fx_apply: the ket g|y> = w_P^phase |target>, read as the bra of <target|. */
    const uint32_t delta = ((uint32_t)R->phase + P - cg) % P, ratio = P / q;
    test_assert(delta % ratio == 0);
    const uint32_t want = (delta / ratio) % q;
    const glimdd_xmask_t target = fx_to_xmask(R->target, m, l0), y = fx_to_xmask(R->y, m, l0);
    for (uint32_t round = 0; round < 2; round++) {
        uint64_t bits[LIMDD_PAULI_WORDS], outside[LIMDD_PAULI_WORDS];
        for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) outside[i] = round == 0 ? 0 : UINT64_MAX;
        for (uint32_t j = 0; j < m; j++) outside[(l0 + j) / 64] &= ~(UINT64_C(1) << ((l0 + j) % 64));
        for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) bits[i] = outside[i] | target.w[i];
        test_assert(limdd_group->apply_basis(lg, l0, bits) == want);
        for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) test_assert(bits[i] == (outside[i] | y.w[i]));
    }
    (void)S;
    FRAME_CLOSE(f);
    l2_apply_cases++;
    return 0;
}

/* Placements of an m-qubit record in a session of n: 0, n - m, and 62 where it fits past a word boundary. */
static uint32_t
l2_placements(uint32_t n, uint32_t m, uint32_t *l0)
{
    uint32_t count = 0;
    if (m > n) return 0;
    l0[count++] = 0;
    if (n - m != 0) l0[count++] = n - m;
    if (n >= 66 && 62 + m <= n && n - m != 62) l0[count++] = 62;
    return count;
}

#define L2_LABEL_LOOP(what, count, recs, ran, match, fn)                                     \
    for (uint32_t i = 0; i < (count); i++) {                                                 \
        const __typeof__((recs)[0]) *R = &(recs)[i];                                         \
        if (!(match)) continue;                                                              \
        uint32_t l0[3];                                                                      \
        const uint32_t np = l2_placements(S->n, R->m, l0);                                   \
        for (uint32_t p = 0; p < np; p++) {                                                  \
            if (fn(S, R, l0[p])) {                                                           \
                fprintf(stderr, what " record %u at placement %u of %u\n", i, l0[p], S->n);  \
                return 1;                                                                    \
            }                                                                                \
            (ran)[i] = true;                                                                 \
        }                                                                                    \
    }

static int
l2_labels_session(const session_t *S)
{
    L2_LABEL_LOOP("mul", LGF_N_MUL, lgf_mul, l2_ran_mul, R->k == S->k && R->q == S->q && (R->X != 0) == S->x, l2_mul)
    L2_LABEL_LOOP("split", LGF_N_SPLIT, lgf_split, l2_ran_split, R->k == S->k && R->q == S->q && (R->X != 0) == S->x, l2_split)
    L2_LABEL_LOOP("apply", LGF_N_APPLY, lgf_apply, l2_ran_apply, R->k == S->k && R->q == S->q && (R->X != 0) == S->x, l2_apply)
    /* A conj record has no X field: it needs a group with X. */
    L2_LABEL_LOOP("conj", LGF_N_CONJ, lgf_conj, l2_ran_conj, S->x && R->k == S->k && R->q == S->q, l2_conj)
    return 0;
}

static int
l2_labels(void)
{
    uint32_t ns[3] = { 4, 8, TEST_MAX_QUBITS };
    uint32_t sessions = 0;
    memset(l2_ran_mul, 0, sizeof(l2_ran_mul));
    memset(l2_ran_conj, 0, sizeof(l2_ran_conj));
    memset(l2_ran_split, 0, sizeof(l2_ran_split));
    memset(l2_ran_apply, 0, sizeof(l2_ran_apply));
    for (uint32_t in = 0; in < 3; in++) {
        for (uint32_t k = 0; k < GRID_K; k++) {
            for (size_t iq = 0; iq < sizeof(grid_q) / sizeof(grid_q[0]); iq++) {
                const uint32_t q = grid_q[iq];
                for (uint32_t x = 0; x < 2; x++) {
                    for (int backend = 0; backend < 2; backend++) {
                        const int be = backend == 0 ? COMP_HASHMAP : QISQ2_MAP;
                        if (be == QISQ2_MAP && 8 % q != 0) continue;
                        const session_t S = session_of(ns[in], k, q, x != 0, be, l2_labels_session);
                        if (session_run(&S)) {
                            fprintf(stderr, "session n = %u, k = %u, q = %u, X %s, %s\n", ns[in], k, q, x != 0 ? "on" : "off", backend_name(be));
                            return 1;
                        }
                        sessions++;
                    }
                }
            }
        }
    }
    /* Every record ran, each by itself. */
    for (uint32_t i = 0; i < LGF_N_MUL; i++) test_assert(l2_ran_mul[i]);
    for (uint32_t i = 0; i < LGF_N_CONJ; i++) test_assert(l2_ran_conj[i]);
    for (uint32_t i = 0; i < LGF_N_SPLIT; i++) test_assert(l2_ran_split[i]);
    for (uint32_t i = 0; i < LGF_N_APPLY; i++) test_assert(l2_ran_apply[i]);
    printf("L2 on labels: %d mul, %d conj, %d split, %d apply records, byte for byte, in %u sessions, n in {4, 8, %d}; "
           "%" PRIu64 " mul, %" PRIu64 " conj, %" PRIu64 " split and %" PRIu64 " apply cases; %" PRIu64 " of them on labels without scalars, whose phases are odd on qisq2\n",
           LGF_N_MUL, LGF_N_CONJ, LGF_N_SPLIT, LGF_N_APPLY, sessions, TEST_MAX_QUBITS, l2_mul_cases, l2_conj_cases, l2_split_cases, l2_apply_cases, l2_free_cases);
    return 0;
}

/* --- L3: dense matrices, by the oracle's monomials ------------------------------------------- */

/* An element of the oracle's group, and its label. */
typedef struct {
    lgo_lim_t g;
    LIMDD_LIM l;
    EVBDD_WGT w;
} duo_t;

static lgo_cx
image_of(EVBDD_WGT w)
{
    const complex_t c = weight_as_complex(w);
    return lgo_c((double)c.r, (double)c.i);
}

/* A weight with an image the oracle can use, as far apart as the backend allows, or a power of w_2q. */
static EVBDD_WGT
weight_pool(const session_t *S, uint64_t *rng)
{
    const EVBDD_WGT w = weight_random(S, rng);
    if (rnd_below(rng, 2) == 0) return w;
    const uint64_t q2 = 2 * (uint64_t)S->q;
    uint32_t j = (uint32_t)rnd_below(rng, q2);
    if (S->backend == QISQ2_MAP && S->q == 8) j &= ~UINT32_C(1);
    return wgt_mul(w, glimdd_omega2q(j));
}

/* The label of an oracle's element placed at l0. */
static LIMDD_LIM
label_of_lgo(const lgo_group_t *G, uint32_t l0, const lgo_lim_t *g, EVBDD_WGT w)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t P = part_alloc(l0, (uint32_t)G->M + 1);
    P.x = fx_to_xmask(g->x, (uint32_t)G->m, l0);
    for (int j = 0; j < G->M; j++) {
        if (g->d[j] != 0) {
            const glimdd_set_t a = fx_mask_set(G->mask[j], (uint32_t)G->m, l0);
            part_add(&P, &a, g->d[j]);
        }
    }
    const LIMDD_LIM l = glimdd_lim_make(&P.x, P.nd, P.key, P.dig, w);
    glimdd_scratch_close(f);
    return l;
}

static duo_t
duo_of(const lgo_group_t *G, uint32_t l0, uint32_t x, const uint8_t *d, EVBDD_WGT w)
{
    duo_t D;
    D.g = lgo_lim_make(G, x, d, image_of(w));
    D.w = w;
    D.l = label_of_lgo(G, l0, &D.g, w);
    return D;
}

/* An element of G: an X-part of some shape, digits of some density, an arity at a time. */
static duo_t
duo_random(const session_t *S, const lgo_group_t *G, uint32_t l0, uint64_t *rng)
{
    uint32_t x = 0;
    if (G->X) {
        switch (rnd_below(rng, 4)) {
        case 0: break;
        case 1: x = UINT32_C(1) << rnd_below(rng, (uint64_t)G->m == 0 ? 1 : (uint64_t)G->m); break;
        default: x = (uint32_t)rnd_below(rng, G->N); break;
        }
        if (x >= G->N) x = 0;
    }
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    const uint64_t density = rnd_below(rng, 4);
    const uint64_t only = rnd_below(rng, 8);
    for (int j = 0; j < G->M; j++) {
        if (only < 2 && G->arity[j] != (only == 0 ? 1 : (int)S->k + 1)) continue;
        if (density == 0 || rnd_below(rng, density + 1) == 0) d[j] = (uint8_t)rnd_below(rng, (uint64_t)G->q);
    }
    return duo_of(G, l0, x, d, weight_pool(S, rng));
}

/* What a label is in the oracle's terms, read from its raw cells. */
static int
lgo_of_label(const session_t *S, const lgo_group_t *G, uint32_t l0, LIMDD_LIM l, lgo_lim_t *out)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    raw_t R;
    if (label_read(S, l, &R)) return 1;
    memset(out, 0, sizeof(*out));
    out->x = fx_from_xmask(&R.x, (uint32_t)G->m, l0);
    test_assert(out->x != UINT32_MAX);
    for (uint32_t i = 0; i < R.nd; i++) {
        glimdd_set_t a;
        glimdd_skey_set(R.key[i], &a);
        const uint32_t mask = fx_set_mask(&a, (uint32_t)G->m, l0);
        test_assert(mask != UINT32_MAX);
        test_assert(G->pos[mask] >= 0);
        out->d[G->pos[mask]] = (uint8_t)R.dig[i];
    }
    out->mu = image_of(limdd_group->weight(l));
    FRAME_CLOSE(f);
    return 0;
}

static int
l3_same(const session_t *S, const lgo_group_t *G, uint32_t l0, const char *what, LIMDD_LIM l, const lgo_lim_t *want)
{
    lgo_lim_t got;
    if (lgo_of_label(S, G, l0, l, &got)) return 1;
    if (!lgo_lim_eq(G, &got, want)) {
        fprintf(stderr, "%s: got ", what);
        lgo_lim_fprint(stderr, G, &got);
        fprintf(stderr, "; wanted ");
        lgo_lim_fprint(stderr, G, want);
        fprintf(stderr, "\n");
        return 1;
    }
    return 0;
}

static uint64_t l3_cases = 0, l3_groups_whole = 0, l3_elements = 0;

/* Two labels on the same group part, of scalars within the oracle's reach. On exact weights, the handle. */
static int
l3_equal(const session_t *S, const lgo_group_t *G, uint32_t l0, const char *what, LIMDD_LIM a, LIMDD_LIM b)
{
    lgo_lim_t ga, gb;
    if (lgo_of_label(S, G, l0, a, &ga) || lgo_of_label(S, G, l0, b, &gb)) return 1;
    if (S->backend == QISQ2_MAP) test_assert(a == b);
    if (!lgo_lim_eq(G, &ga, &gb)) {
        fprintf(stderr, "%s\n", what);
        return 1;
    }
    return 0;
}

/* lem:split by the matrices: row y of l is row y of lo where qubit var of y is 0, and of hi where it is 1. */
static int
l3_split(const session_t *S, const lgo_group_t *G, uint32_t l0, const duo_t *a, uint32_t i)
{
    const limdd_group_t *const g = limdd_group;
    const uint32_t var = l0 + i, bit = lgo_qubit_bit(G->m, (int)i);
    bool flip = true;
    LIMDD_LIM lo = 0, hi = 0;
    g->split(a->l, var, &flip, &lo, &hi);
    lgo_lim_t glo, ghi;
    if (lgo_of_label(S, G, l0, lo, &glo) || lgo_of_label(S, G, l0, hi, &ghi)) return 1;
    lgo_mono_t mo, ml, mh;
    lgo_to_mono(G, &a->g, &mo);
    lgo_to_mono(G, &glo, &ml);
    lgo_to_mono(G, &ghi, &mh);
    test_assert(flip == ((a->g.x & bit) != 0));
    test_assert(glo.x == ghi.x);
    test_assert((glo.x ^ (flip ? bit : 0)) == a->g.x);
    for (uint32_t y = 0; y < G->N; y++) {
        const lgo_cx want = lgo_cmul(mo.mu, G->wq[mo.e[y]]);
        const lgo_mono_t *m = (y & bit) != 0 ? &mh : &ml;
        const lgo_cx got = lgo_cmul(m->mu, G->wq[m->e[y]]);
        test_assert(lgo_ceq(got, want, LGO_MTOL));
    }
    /* lo acts past var, and so does hi: nothing of theirs depends on qubit var. */
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(lo, &top, &has_x, &has_low, &nnz);
    test_assert(top > var);
    glimdd_lim_summary(hi, &top, &has_x, &has_low, &nnz);
    test_assert(top > var);
    /* Back together, through ctl_at and mul. */
    const LIMDD_LIM ctl = g->ctl_at(var, g->rdiv(hi, lo));
    test_assert(ctl != 0);
    LIMDD_LIM t = ctl;
    if (flip) t = g->mul(t, g->flip_at(var));
    return l3_equal(S, G, l0, "ctl X lo", g->mul(t, lo), a->l);
}

/* ctl_at by the matrices: 1 where qubit var of y is 0, and g's row where it is 1. */
static int
l3_ctl(const session_t *S, const lgo_group_t *G, uint32_t l0, uint64_t *rng, uint32_t i)
{
    const limdd_group_t *const g = limdd_group;
    const uint32_t var = l0 + i, bit = lgo_qubit_bit(G->m, (int)i);
    /* Digits of arity <= k on qubits past i. */
    uint8_t d[LGO_MAX_SETS];
    memset(d, 0, sizeof(d));
    uint32_t top_set = UINT32_MAX;
    for (int j = 0; j < G->M; j++) {
        if ((G->mask[j] >> (G->m - 1 - (int)i)) != 0) continue;
        if (G->arity[j] == (int)S->k + 1) {
            if (top_set == UINT32_MAX) top_set = (uint32_t)j;
            continue;
        }
        if (rnd_below(rng, 2) == 0) d[j] = (uint8_t)rnd_below(rng, (uint64_t)G->q);
    }
    const uint32_t c = (uint32_t)rnd_below(rng, (uint64_t)G->q);
    const duo_t lg = duo_of(G, l0, 0, d, g->phase(c));
    const LIMDD_LIM r = g->ctl_at(var, lg.l);
    test_assert(r != 0);
    lgo_lim_t gr;
    if (lgo_of_label(S, G, l0, r, &gr)) return 1;
    lgo_mono_t m;
    lgo_to_mono(G, &gr, &m);
    test_assert(gr.x == 0 && lgo_ceq(gr.mu, lgo_c(1.0, 0.0), LGO_MTOL));
    for (uint32_t y = 0; y < G->N; y++) {
        const uint32_t want = (y & bit) != 0 ? (c + lgo_fd(G, d, y)) % (uint32_t)G->q : 0;
        test_assert(m.e[y] == want);
    }
    /* Off D_{k-1}: a digit of arity k + 1, an X-part, a scalar that is no power of w_q. */
    if (top_set != UINT32_MAX && G->q > 1) {
        uint8_t dt[LGO_MAX_SETS];
        memcpy(dt, d, sizeof(dt));
        dt[top_set] = 1;
        test_assert(g->ctl_at(var, duo_of(G, l0, 0, dt, g->phase(c)).l) == 0);
    }
    if (G->X && i + 1 < (uint32_t)G->m) test_assert(g->ctl_at(var, duo_of(G, l0, lgo_qubit_bit(G->m, (int)i + 1), d, g->phase(c)).l) == 0);
    const EVBDD_WGT half = S->backend == QISQ2_MAP ? qisq2_lookup(1, 2, 0, 1, 0, 1, 0, 1) : complex_lookup(0.5, 0.0);
    test_assert(g->ctl_at(var, g->with_weight(lg.l, half)) == 0);
    return 0;
}

/* apply_basis against every row of the matrix. */
static int
l3_apply(const lgo_group_t *G, uint32_t l0, const duo_t *a, uint32_t level)
{
    lgo_mono_t m;
    lgo_to_mono(G, &a->g, &m);
    for (uint32_t y = 0; y < G->N; y++) {
        for (uint32_t round = 0; round < 2; round++) {
            uint64_t bits[LIMDD_PAULI_WORDS], outside[LIMDD_PAULI_WORDS];
            for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) outside[i] = round == 0 ? 0 : UINT64_MAX;
            for (uint32_t j = 0; j < (uint32_t)G->m; j++) outside[(l0 + j) / 64] &= ~(UINT64_C(1) << ((l0 + j) % 64));
            const glimdd_xmask_t b = fx_to_xmask(y, (uint32_t)G->m, l0), to = fx_to_xmask(y ^ a->g.x, (uint32_t)G->m, l0);
            for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) bits[i] = outside[i] | b.w[i];
            test_assert(limdd_group->apply_basis(a->l, level, bits) == m.e[y]);
            for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) test_assert(bits[i] == (outside[i] | to.w[i]));
        }
    }
    return 0;
}

/* One case of L3: three labels, and all of it. */
static int
l3_case(const session_t *S, const lgo_group_t *G, uint32_t l0, uint64_t *rng)
{
    const limdd_group_t *const g = limdd_group;
    const duo_t a = duo_random(S, G, l0, rng), b = duo_random(S, G, l0, rng), c = duo_random(S, G, l0, rng);

    /* mul is the matrix product; inverse; ldiv and rdiv. */
    const lgo_lim_t gab = lgo_mul(G, &a.g, &b.g), gainv = lgo_inv(G, &a.g), gbinv = lgo_inv(G, &b.g);
    const LIMDD_LIM ab = g->mul(a.l, b.l);
    if (l3_same(S, G, l0, "mul", ab, &gab)) return 1;
    if (l3_same(S, G, l0, "inverse", g->inverse(a.l), &gainv)) return 1;
    const lgo_lim_t gl = lgo_mul(G, &gainv, &b.g), gr = lgo_mul(G, &a.g, &gbinv);
    if (l3_same(S, G, l0, "ldiv", g->ldiv(a.l, b.l), &gl)) return 1;
    if (l3_same(S, G, l0, "rdiv", g->rdiv(a.l, b.l), &gr)) return 1;

    /* With a ZERO operand, directly: lgo_inv has no zero case [P16]. */
    const LIMDD_LIM Z = LIMDD_LIM_ZERO;
    test_assert(g->mul(Z, a.l) == Z && g->mul(a.l, Z) == Z && g->inverse(Z) == Z);
    test_assert(g->ldiv(a.l, Z) == Z && g->rdiv(Z, a.l) == Z);

    /* Associativity. */
    if (l3_equal(S, G, l0, "associativity", g->mul(ab, c.l), g->mul(a.l, g->mul(b.l, c.l)))) return 1;
    const lgo_lim_t gabc = lgo_mul(G, &gab, &c.g);
    if (l3_same(S, G, l0, "a b c", g->mul(ab, c.l), &gabc)) return 1;

    /* lem:conj, conjugation by X^r taking D(d) to w_q^Phi D(Psi): the matrices against the digit form. */
    if (G->X) {
        const uint32_t r = a.g.x;
        const duo_t Xr = duo_of(G, l0, r, NULL, EVBDD_ONE), Dd = duo_of(G, l0, 0, b.g.d, EVBDD_ONE);
        const lgo_lim_t once = lgo_mul(G, &Xr.g, &Dd.g), twice = lgo_mul(G, &once, &Xr.g);
        const LIMDD_LIM conj = g->mul(g->mul(Xr.l, Dd.l), Xr.l);
        if (l3_same(S, G, l0, "conj", conj, &twice)) return 1;
        /* Phi is the phase digit of the conjugate, which lands in <w_q>. */
        uint32_t phi;
        test_assert(glimdd_wgt_phase_digit(g->weight(conj), S->q, &phi));
        test_assert(lgo_ceq(twice.mu, G->wq[phi], LGO_MTOL));
    }

    /* The split at each qubit it acts on, and at each above where it has no entry; ctl_at at each. */
    uint32_t top, nnz;
    bool has_x, has_low;
    glimdd_lim_summary(a.l, &top, &has_x, &has_low, &nnz);
    for (uint32_t i = 0; i < (uint32_t)G->m; i++) {
        if (l0 + i <= top && l3_split(S, G, l0, &a, i)) return 1;
        if (l3_ctl(S, G, l0, rng, i)) return 1;
    }
    /* apply_basis, on every row. */
    if (l3_apply(G, l0, &a, l0)) return 1;

    /* flip_at. */
    if (G->X) {
        for (uint32_t i = 0; i < (uint32_t)G->m; i++) {
            const lgo_lim_t want = lgo_lim_make(G, lgo_qubit_bit(G->m, (int)i), NULL, lgo_c(1.0, 0.0));
            if (l3_same(S, G, l0, "flip_at", g->flip_at(l0 + i), &want)) return 1;
        }
    }
    l3_cases++;
    return 0;
}

/* Standard-form uniqueness: over all of a tiny group, equal matrices iff equal handles. */
typedef struct {
    LIMDD_LIM l;
    uint32_t x;
    uint8_t e[LGO_MAX_DIM];
} whole_t;

static uint32_t whole_dim;

static int
whole_cmp(const void *a, const void *b)
{
    const whole_t *p = (const whole_t *)a, *r = (const whole_t *)b;
    if (p->x != r->x) return p->x < r->x ? -1 : 1;
    return memcmp(p->e, r->e, whole_dim);
}

static int
l3_whole(const session_t *S, const lgo_group_t *G, uint32_t l0)
{
    if (!G->enumerable || G->size > 4096) return 0;
    const glimdd_frame_t f = glimdd_scratch_open();
    whole_t *w = (whole_t *)glimdd_scratch_alloc((size_t)G->size * sizeof(whole_t));
    LIMDD_LIM *h = (LIMDD_LIM *)glimdd_scratch_alloc((size_t)G->size * sizeof(LIMDD_LIM));
    for (uint64_t key = 0; key < G->size; key++) {
        const lgo_lim_t g = lgo_from_key(G, key, lgo_c(1.0, 0.0));
        lgo_mono_t m;
        lgo_to_mono(G, &g, &m);
        w[key].l = label_of_lgo(G, l0, &g, EVBDD_ONE);
        w[key].x = g.x;
        memset(w[key].e, 0, sizeof(w[key].e));
        memcpy(w[key].e, m.e, G->N);
        h[key] = w[key].l;

        /* The same group part from another route: D(d) times X^x. */
        const lgo_lim_t gd = lgo_lim_make(G, 0, g.d, lgo_c(1.0, 0.0)), gx = lgo_lim_make(G, g.x, NULL, lgo_c(1.0, 0.0));
        test_assert(limdd_group->mul(label_of_lgo(G, l0, &gd, EVBDD_ONE), label_of_lgo(G, l0, &gx, EVBDD_ONE)) == h[key]);
    }
    whole_dim = G->N;
    qsort(w, (size_t)G->size, sizeof(whole_t), whole_cmp);
    for (uint64_t i = 1; i < G->size; i++) {
        /* Sorted by matrix: neighbours differ, in the matrix and in the handle. */
        test_assert(whole_cmp(&w[i - 1], &w[i]) != 0);
    }
    qsort(h, (size_t)G->size, sizeof(LIMDD_LIM), word_cmp);
    for (uint64_t i = 1; i < G->size; i++) test_assert(h[i - 1] != h[i]);
    (void)S;
    FRAME_CLOSE(f);
    l3_groups_whole++;
    l3_elements += G->size;
    return 0;
}

static int
l3_session(const session_t *S)
{
    const uint32_t l0 = S->mode, m = S->n - l0;
    lgo_group_t G;
    lgo_group_init(&G, (int)m, (int)S->k, (int)S->q, S->x);
    uint64_t rng = S->seed ^ ((uint64_t)S->n << 40) ^ ((uint64_t)S->k << 32) ^ ((uint64_t)S->q << 16) ^ (S->x ? 2 : 0) ^ (S->backend == QISQ2_MAP ? 1 : 0);
    const uint32_t cases = 4 * test_scale;
    for (uint32_t i = 0; i < cases; i++)
        if (l3_case(S, &G, l0, &rng)) return 1;
    return l3_whole(S, &G, l0);
}

/* The sessions of L3 and L4: n <= 5 at placement 0; five placed qubits across each word boundary of the width. */
static int
placed_grid(int (*fn)(const session_t *), const char *what, uint32_t *sessions_out)
{
    static const struct { uint32_t n, l0; } shapes[] = {
        { 1, 0 }, { 2, 0 }, { 3, 0 }, { 4, 0 }, { 5, 0 }, { 64, 59 }, { 66, 61 },
    };
    uint32_t sessions = 0;
    for (size_t is = 0; is < sizeof(shapes) / sizeof(shapes[0]); is++) {
        if (shapes[is].n > TEST_MAX_QUBITS) continue;
        for (uint32_t k = 0; k < GRID_K; k++) {
            for (size_t iq = 0; iq < sizeof(grid_q) / sizeof(grid_q[0]); iq++) {
                const uint32_t q = grid_q[iq];
                for (uint32_t x = 0; x < 2; x++) {
                    for (int backend = 0; backend < 2; backend++) {
                        const int be = backend == 0 ? COMP_HASHMAP : QISQ2_MAP;
                        if (be == QISQ2_MAP && 8 % q != 0) continue;
                        session_t S = session_of(shapes[is].n, k, q, x != 0, be, fn);
                        S.mode = shapes[is].l0;
                        if (session_run(&S)) {
                            fprintf(stderr, "%s: session n = %u, l0 = %u, k = %u, q = %u, X %s, %s\n", what, shapes[is].n, shapes[is].l0, k, q, x != 0 ? "on" : "off", backend_name(be));
                            return 1;
                        }
                        sessions++;
                    }
                }
            }
        }
    }
    *sessions_out = sessions;
    return 0;
}

static int
l3_dense(void)
{
    uint32_t sessions = 0;
    if (placed_grid(l3_session, "L3", &sessions)) return 1;
    printf("L3: %" PRIu64 " random cases in %u sessions, n <= 5 and five qubits placed at 59 of 64%s; all of G for %" PRIu64 " tiny groups, %" PRIu64 " elements\n",
           l3_cases, sessions, TEST_MAX_QUBITS >= 66 ? " and at 61 of 66" : "", l3_groups_whole, l3_elements);
    return 0;
}

/* --- The scalar order by the test's own numbers ----------------------------------------------- */

static int
sign_int(int c)
{
    return c < 0 ? -1 : c > 0 ? 1 : 0;
}

/*
 * The order of 2.5 on complex weights, written out from its text and D52 on the double images: by the modulus outside the
 * band, then by the argument outside the band over the larger modulus, an argument within that of 2 pi counting as 0. *sure
 * is false if a comparison lies within 1 % of a band's edge, where a rounding decides.
 */
static int
own_float_order(lgo_cx a, lgo_cx b, bool *sure)
{
    const double tol = limdd_lim_float_tol(), tol_abs = limdd_lim_float_tol_abs();
    const double ma = hypot(a.re, a.im), mb = hypot(b.re, b.im), larger = fmax(ma, mb);
    const double band = fmax(tol * larger, tol_abs);
    *sure = true;
    const double dm = fabs(ma - mb);
    if (fabs(dm - band) <= 0.01 * band) *sure = false;
    if (dm > band) return ma < mb ? -1 : 1;
    const double aband = larger > 0.0 ? band / larger : 0.0;
    double ta = atan2(a.im, a.re), tb = atan2(b.im, b.re);
    if (ta < 0.0) ta += LGO_TAU;
    if (tb < 0.0) tb += LGO_TAU;
    if (fabs(ta - (LGO_TAU - aband)) <= 0.01 * aband || fabs(tb - (LGO_TAU - aband)) <= 0.01 * aband) *sure = false;
    if (ta > LGO_TAU - aband) ta = 0.0;
    if (tb > LGO_TAU - aband) tb = 0.0;
    const double da = fabs(ta - tb);
    if (fabs(da - aband) <= 0.01 * aband) *sure = false;
    if (da > aband) return ta < tb ? -1 : 1;
    return 0;
}

/*
 * The order of def:order on exact weights, by the test's own arithmetic: not in Q(sqrt2), as the library, but on floats of
 * OWN_BITS bits, where a number of this test is either below 2^-OWN_ZERO of its scale, which is 0, or far above it: its
 * rationals have some hundred bits, and a cancellation in a + b sqrt2 costs what they have.
 */
#define OWN_BITS 4096
#define OWN_ZERO 2000

static int
own_sign(mpf_srcptr x, mpf_srcptr scale)
{
    mpf_t eps, a;
    mpf_init2(eps, OWN_BITS);
    mpf_init2(a, OWN_BITS);
    mpf_div_2exp(eps, scale, OWN_ZERO);
    mpf_abs(a, x);
    const int zero = mpf_cmp(a, eps) <= 0;
    mpf_clear(eps);
    mpf_clear(a);
    return zero ? 0 : mpf_sgn(x);
}

static void
own_exact_image(EVBDD_WGT w, mpf_ptr re, mpf_ptr im)
{
    const qisq2_t *v = (const qisq2_t *)wgt_store_get(wgt_storage, w);
    mpf_t root, t;
    mpf_init2(root, OWN_BITS);
    mpf_init2(t, OWN_BITS);
    mpf_sqrt_ui(root, 2);
    mpf_set_q(re, v->a);
    mpf_set_q(t, v->b);
    mpf_mul(t, t, root);
    mpf_add(re, re, t);
    mpf_set_q(im, v->c);
    mpf_set_q(t, v->d);
    mpf_mul(t, t, root);
    mpf_add(im, im, t);
    mpf_clear(root);
    mpf_clear(t);
}

/* -1, 0 or 1: 0 for one number only. */
static int
own_exact_cmp(EVBDD_WGT a, EVBDD_WGT b)
{
    mpf_t ra, ia, rb, ib, ma, mb, t, scale, root;
    mpf_init2(ra, OWN_BITS);
    mpf_init2(ia, OWN_BITS);
    mpf_init2(rb, OWN_BITS);
    mpf_init2(ib, OWN_BITS);
    mpf_init2(ma, OWN_BITS);
    mpf_init2(mb, OWN_BITS);
    mpf_init2(t, OWN_BITS);
    mpf_init2(scale, OWN_BITS);
    mpf_init2(root, OWN_BITS);
    own_exact_image(a, ra, ia);
    own_exact_image(b, rb, ib);
    mpf_mul(ma, ra, ra);
    mpf_mul(t, ia, ia);
    mpf_add(ma, ma, t);
    mpf_mul(mb, rb, rb);
    mpf_mul(t, ib, ib);
    mpf_add(mb, mb, t);
    mpf_add(scale, ma, mb);
    mpf_sub(t, ma, mb);
    int r = own_sign(t, scale);
    if (r == 0) {
        /* One modulus. [0, pi) comes before [pi, 2 pi), and within one half the cross product says. */
        mpf_sqrt(root, scale);
        const int ya = own_sign(ia, root), yb = own_sign(ib, root), xa = own_sign(ra, root), xb = own_sign(rb, root);
        const int ha = ya > 0 || (ya == 0 && xa > 0) ? 0 : 1, hb = yb > 0 || (yb == 0 && xb > 0) ? 0 : 1;
        if (ha != hb) {
            r = ha < hb ? -1 : 1;
        } else {
            mpf_t c;
            mpf_init2(c, OWN_BITS);
            mpf_mul(c, ra, ib);
            mpf_mul(t, ia, rb);
            mpf_sub(c, c, t);
            r = -own_sign(c, scale);
            mpf_clear(c);
        }
    }
    mpf_clear(ra);
    mpf_clear(ia);
    mpf_clear(rb);
    mpf_clear(ib);
    mpf_clear(ma);
    mpf_clear(mb);
    mpf_clear(t);
    mpf_clear(scale);
    mpf_clear(root);
    return r;
}

/* --- L4: the order, against lgo_cmp ------------------------------------------------------------ */

static uint64_t l4_pairs = 0, l4_both_decide = 0, l4_cmp_ties = 0, l4_oracle_ties = 0, l4_triples = 0, l4_one_sided = 0, l4_word_diff = 0, l4_snapped = 0, l4_by_argument = 0;

/* Whether lgo_arg02 takes this argument for 0 when it is not. */
static bool
arg_snapped(lgo_cx mu)
{
    const double t = atan2(mu.im, mu.re);
    return t < 0.0 && t > -1e-7;
}

/* Scalars of modulus 1 with arguments near 0 and near 2 pi: each pair of them is a tie or a decision by argument. */
static EVBDD_WGT
near_scalar(const session_t *S, uint64_t *rng)
{
    static const double near[] = { 1e-3, 1e-5, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14, 1e-15 };
    const uint64_t i = rnd_below(rng, sizeof(near) / sizeof(near[0]));
    const double sign = rnd_below(rng, 2) == 0 ? 1.0 : -1.0;
    if (S->backend == QISQ2_MAP) {
        /* A rational point on the unit circle, t = 1 / N: exact, and of modulus 1. */
        static const long Ns[] = { 1000, 100000, 10000000, 1000000000 };
        const long N = Ns[rnd_below(rng, sizeof(Ns) / sizeof(Ns[0]))];
        const unsigned long den = (unsigned long)(N * N + 1);
        const long im = sign > 0 ? 2 * N : -2 * N;
        return qisq2_lookup(N * N - 1, den, 0, 1, im, den, 0, 1);
    }
    const double e = sign * near[i];
    return complex_lookup(cos(e), sin(e));
}

static EVBDD_WGT
order_scalar(const session_t *S, uint64_t *rng)
{
    switch (rnd_below(rng, 4)) {
    case 0: return weight_pool(S, rng);
    case 1: return near_scalar(S, rng);
    case 2: {
        /* The same near a power of w_q, so that the arguments are near another multiple. */
        const EVBDD_WGT w = near_scalar(S, rng);
        return wgt_mul(w, limdd_group->phase((uint32_t)rnd_below(rng, S->q)));
    }
    default: return EVBDD_ONE;
    }
}

/* b from a: one thing apart, so that that thing decides. */
static duo_t
duo_near(const session_t *S, const lgo_group_t *G, uint32_t l0, uint64_t *rng, const duo_t *a)
{
    uint32_t x = a->g.x;
    uint8_t d[LGO_MAX_SETS];
    memcpy(d, a->g.d, sizeof(d));
    EVBDD_WGT w = a->w;
    switch (rnd_below(rng, 5)) {
    case 0:
        /* One X bit. */
        if (G->X && G->m > 0) x ^= UINT32_C(1) << rnd_below(rng, (uint64_t)G->m);
        break;
    case 1:
    case 2:
        /* One digit. */
        if (G->M > 0) {
            const uint64_t j = rnd_below(rng, (uint64_t)G->M);
            d[j] = (uint8_t)rnd_below(rng, (uint64_t)G->q);
        }
        break;
    default:
        /* The scalar. */
        w = order_scalar(S, rng);
        break;
    }
    return duo_of(G, l0, x, d, w);
}

static int
l4_pair(const lgo_group_t *G, uint32_t l0, const duo_t *a, const duo_t *b)
{
    const int s = limdd_group->cmp(a->l, b->l), o = limdd_group->cmp(b->l, a->l);
    const int t = lgo_cmp(G, &a->g, &b->g);
    /* Antisymmetry. */
    test_assert((s > 0) == (o < 0) && (s < 0) == (o > 0));
    /* Reflexive, on the handle. */
    test_assert(limdd_group->cmp(a->l, a->l) == 0);
    bool same_part = a->g.x == b->g.x;
    for (int j = 0; same_part && j < G->M; j++) same_part = a->g.d[j] == b->g.d[j];
    if (!same_part) {
        /* Only scalars tie. */
        test_assert(s != 0 && t != 0);
        test_assert((s < 0) == (t < 0));
    }
    l4_pairs++;
    /*
     * lgo_cmp takes an argument less than LGO_MTOL below 2 pi for 0, which cmp, whose band is much
     * narrower and on exact weights absent, does not: there lgo_cmp's answer says nothing. With equal
     * moduli the arguments themselves say it.
     */
    const bool snapped = same_part && (arg_snapped(a->g.mu) || arg_snapped(b->g.mu));
    if (s != 0 && t != 0 && !snapped) {
        if ((s < 0) != (t < 0)) {
            fprintf(stderr, "cmp says %d, lgo_cmp says %d, of ", s, t);
            lgo_lim_fprint(stderr, G, &a->g);
            fprintf(stderr, " and ");
            lgo_lim_fprint(stderr, G, &b->g);
            fprintf(stderr, "\n");
        }
        test_assert((s < 0) == (t < 0));
        l4_both_decide++;
    } else {
        if (s == 0) l4_cmp_ties++;
        if (t == 0) l4_oracle_ties++;
        if (snapped) l4_snapped++;
    }
    if (same_part && a->l != b->l) {
        /* Equal group parts: the scalars by the test's own order, which what lgo_cmp ties or snaps cannot say. */
        bool sure = true;
        const int own = glimdd_session.exact ? own_exact_cmp(a->w, b->w) : own_float_order(a->g.mu, b->g.mu, &sure);
        if (sure) {
            if (sign_int(s) != own) {
                fprintf(stderr, "cmp says %d, the test's own order %d, of (%.17g, %.17g) and (%.17g, %.17g)\n", s, own, a->g.mu.re, a->g.mu.im, b->g.mu.re, b->g.mu.im);
            }
            test_assert(sign_int(s) == own);
            l4_by_argument++;
        }
    }
    /* The lowest word where the X-parts differ held by one side only: the label holding it is the larger. With an X cell on both sides elsewhere, only a label placed across a boundary has that. */
    const glimdd_xmask_t xa = fx_to_xmask(a->g.x, (uint32_t)G->m, l0), xb = fx_to_xmask(b->g.x, (uint32_t)G->m, l0);
    for (uint32_t i = 0; i < LIMDD_PAULI_WORDS; i++) {
        if (xa.w[i] == xb.w[i]) continue;
        if (xa.w[i] == 0 || xb.w[i] == 0) {
            test_assert((s > 0) == (xa.w[i] != 0));
            if (!glimdd_xmask_is_zero(&xa) && !glimdd_xmask_is_zero(&xb)) l4_one_sided++;
        }
        l4_word_diff++;
        break;
    }
    return 0;
}

#define L4_POOL 10

static int
l4_session(const session_t *S)
{
    const uint32_t l0 = S->mode, m = S->n - l0;
    lgo_group_t G;
    lgo_group_init(&G, (int)m, (int)S->k, (int)S->q, S->x);
    uint64_t rng = S->seed ^ ((uint64_t)S->n << 40) ^ ((uint64_t)S->k << 32) ^ ((uint64_t)S->q << 16) ^ (S->x ? 2 : 0) ^ (S->backend == QISQ2_MAP ? 1 : 0);
    const uint32_t rounds = 4 * test_scale;
    for (uint32_t round = 0; round < rounds; round++) {
        /* A pool in which many differ in one thing only. */
        duo_t p[L4_POOL];
        p[0] = duo_random(S, &G, l0, &rng);
        for (uint32_t i = 1; i < L4_POOL; i++) {
            const uint64_t how = rnd_below(&rng, 3);
            p[i] = how == 0 ? duo_random(S, &G, l0, &rng) : duo_near(S, &G, l0, &rng, &p[rnd_below(&rng, i)]);
        }
        for (uint32_t i = 0; i < L4_POOL; i++) {
            for (uint32_t j = 0; j < L4_POOL; j++)
                if (l4_pair(&G, l0, &p[i], &p[j])) return 1;
            /* ZERO is least, and of nothing less. */
            test_assert(limdd_group->cmp(LIMDD_LIM_ZERO, p[i].l) < 0 && limdd_group->cmp(p[i].l, LIMDD_LIM_ZERO) > 0);
        }
        test_assert(limdd_group->cmp(LIMDD_LIM_ZERO, LIMDD_LIM_ZERO) == 0);
        /* Transitivity: where both steps decide, so does the whole, and the same way. */
        for (uint32_t i = 0; i < L4_POOL; i++) {
            for (uint32_t j = 0; j < L4_POOL; j++) {
                if (limdd_group->cmp(p[i].l, p[j].l) >= 0) continue;
                for (uint32_t t = 0; t < L4_POOL; t++) {
                    if (limdd_group->cmp(p[j].l, p[t].l) >= 0) continue;
                    /* A chain inside the band can come back: on scalars of one modulus, near each other. */
                    const int whole = limdd_group->cmp(p[i].l, p[t].l);
                    test_assert(whole <= 0);
                    if (whole == 0) test_assert(glimdd_lim_body(p[i].l) == glimdd_lim_body(p[t].l));
                    l4_triples++;
                }
            }
        }
    }
    return 0;
}

static int
l4_order(void)
{
    uint32_t sessions = 0;
    if (placed_grid(l4_session, "L4", &sessions)) return 1;
    test_assert((l4_one_sided > 0) == (TEST_MAX_QUBITS >= 66));
    printf("L4: %" PRIu64 " pairs in %u sessions against lgo_cmp: %" PRIu64 " where both decide, %" PRIu64 " ties of cmp, %" PRIu64 " ties of lgo_cmp, %" PRIu64 " within 1e-7 below 2 pi, which only lgo_cmp takes for 0; "
           "%" PRIu64 " pairs of one group part against the test's own order of the scalars; %" PRIu64 " triples; X-parts apart in %" PRIu64 " pairs, on a word held by one side, both with X cells, in %" PRIu64 "\n",
           l4_pairs, sessions, l4_both_decide, l4_cmp_ties, l4_oracle_ties, l4_snapped, l4_by_argument, l4_triples, l4_word_diff, l4_one_sided);
    return 0;
}

/* --- L5: scalars ------------------------------------------------------------------------------ */

static uint64_t l5_digits = 0, l5_exponents = 0, l5_bands = 0, l5_exact_pairs = 0, l5_exact_exponents = 0, l5_cosets = 0, l5_ties = 0, l5_third = 0;

/* The exponent of the least scalar among all the candidates, by the test's own order; *sure false where that order is no answer, within 1 % of a band's edge or on a tie. */
static uint32_t
own_best_exponent(EVBDD_WGT lambda, uint32_t p0, uint32_t step, uint32_t q2, bool *sure)
{
    uint32_t best = 0;
    EVBDD_WGT least = EVBDD_ZERO;
    *sure = true;
    for (uint32_t i = 0; i < q2 / step; i++) {
        const uint32_t e = (p0 + step * i) % q2;
        const EVBDD_WGT mu = wgt_mul(lambda, glimdd_omega2q(e));
        int c = -1;
        if (i != 0) {
            bool one = true;
            c = glimdd_session.exact ? own_exact_cmp(mu, least) : own_float_order(image_of(mu), image_of(least), &one);
            if (!one || c == 0) *sure = false;
        }
        if (c < 0) {
            best = e;
            least = mu;
        }
    }
    return best;
}

/* That two scalars compare as wanted: as labels both ways, and as weights. */
static int
scalars_are(EVBDD_WGT a, EVBDD_WGT b, int want, const char *what)
{
    const LIMDD_LIM la = limdd_group->scalar(a), lb = limdd_group->scalar(b);
    const int s = sign_int(limdd_group->cmp(la, lb)), o = sign_int(limdd_group->cmp(lb, la)), w = sign_int(glimdd_wgt_cmp(a, b));
    if (s != want || o != -want || w != want) {
        const lgo_cx ca = image_of(a), cb = image_of(b);
        fprintf(stderr, "%s: cmp %d and %d, wgt_cmp %d, wanted %d; (%.17g, %.17g) and (%.17g, %.17g), tol %.3g, abs %.3g\n", what, s, o, w, want, ca.re, ca.im, cb.re, cb.im,
                limdd_lim_float_tol(), limdd_lim_float_tol_abs());
    }
    test_assert(s == want && o == -want && w == want);
    l5_bands++;
    return 0;
}

#define SCALARS_ARE(a, b, want, what)                                                        \
    do {                                                                                     \
        if (scalars_are((a), (b), (want), (what))) return 1;                                 \
    } while (0)

static EVBDD_WGT
polar_weight(double m, double t)
{
    return complex_lookup(m * cos(t), m * sin(t));
}

/*
 * The bands of 2.5 on complex weights, just inside and just past: 0.5 and 1.5 of a band, which is 64 merging tolerances, at
 * moduli where the band is the absolute floor and where it is relative, on the modulus and along the circle, near 2 pi too.
 */
static int
bands_check(void)
{
    const double tol = limdd_lim_float_tol(), tol_abs = limdd_lim_float_tol_abs();
    static const double mods[] = { 1.0, 0.25, 4.0, 1e-3, 1e3 };
    for (size_t im = 0; im < sizeof(mods) / sizeof(mods[0]); im++) {
        const double m = mods[im], band = fmax(tol * m, tol_abs), aband = band / m;
        static const double thetas[] = { 1.0, 3.0, 5.5 };
        for (size_t it = 0; it < sizeof(thetas) / sizeof(thetas[0]); it++) {
            const double t = thetas[it];
            const EVBDD_WGT base = polar_weight(m, t);
            SCALARS_ARE(polar_weight(m + 0.5 * band, t), base, 0, "modulus just inside");
            SCALARS_ARE(polar_weight(m - 0.5 * band, t), base, 0, "modulus just inside, below");
            SCALARS_ARE(polar_weight(m + 1.5 * band, t), base, 1, "modulus just past");
            SCALARS_ARE(polar_weight(m - 1.5 * band, t), base, -1, "modulus just past, below");
            /* Outside its band the modulus goes before the argument. */
            SCALARS_ARE(polar_weight(m + 1.5 * band, 0.5), base, 1, "the modulus first");
            SCALARS_ARE(polar_weight(m - 1.5 * band, 6.0), base, -1, "the modulus first, below");
            SCALARS_ARE(polar_weight(m, t + 0.5 * aband), base, 0, "argument just inside");
            SCALARS_ARE(polar_weight(m, t + 1.5 * aband), base, 1, "argument just past");
            SCALARS_ARE(polar_weight(m, t - 1.5 * aband), base, -1, "argument just past, below");
        }
        const EVBDD_WGT zero_arg = complex_lookup(m, 0.0);
        SCALARS_ARE(polar_weight(m, 0.5 * aband), zero_arg, 0, "just above 0");
        SCALARS_ARE(polar_weight(m, -0.5 * aband), zero_arg, 0, "just below 2 pi counts as 0");
        SCALARS_ARE(polar_weight(m, 1.5 * aband), zero_arg, 1, "above 0, past the band");
        SCALARS_ARE(polar_weight(m, -1.5 * aband), zero_arg, 1, "below 2 pi, past the band: the largest argument");
        SCALARS_ARE(polar_weight(m, -0.5 * aband), polar_weight(m, 1.5 * aband), -1, "2 pi counted as 0, against a small argument");
        SCALARS_ARE(polar_weight(m, -1.5 * aband), polar_weight(m, 0.5 * aband), 1, "below 2 pi, against just above 0");
        SCALARS_ARE(polar_weight(m, -1.5 * aband), polar_weight(m, 3.0), 1, "below 2 pi, against 3 radians");
    }
    /* And the own order says the same of them, near the edges too. */
    uint64_t rng = test_seed;
    for (uint32_t i = 0; i < 2000; i++) {
        const double m = mods[rnd_below(&rng, sizeof(mods) / sizeof(mods[0]))], band = fmax(tol * m, tol_abs);
        static const double offs[] = { 0.0, 0.25, 0.5, 0.9, 1.1, 1.5, 3.0 };
        const double dm = band * offs[rnd_below(&rng, 7)] * (rnd_below(&rng, 2) == 0 ? 1.0 : -1.0);
        const double dt = band / m * offs[rnd_below(&rng, 7)] * (rnd_below(&rng, 2) == 0 ? 1.0 : -1.0);
        const double t = rnd_below(&rng, 2) == 0 ? 0.0 : 2.5;
        const EVBDD_WGT a = polar_weight(m, t), b = polar_weight(m + dm, t + dt);
        bool sure;
        const int own = own_float_order(image_of(a), image_of(b), &sure);
        if (sure && a != b) SCALARS_ARE(a, b, own, "the own order");
    }
    return 0;
}

/* The phase digit's band, 2.5 with D50: half a band and one and a half, around the first powers, the middle and the last. */
static int
phase_band_check(uint32_t q)
{
    const double tol = limdd_lim_float_tol();
    const uint32_t Ps[2] = { q, 2 * q };
    for (uint32_t ip = 0; ip < 2; ip++) {
        const uint32_t P = Ps[ip];
        const double radians = tol * fmax(1.0, (double)P / LGO_TAU) * LGO_TAU / (double)P;
        const uint32_t ps[3] = { 0, P / 2, P - 1 };
        for (uint32_t ic = 0; ic < 3; ic++) {
            const uint32_t p = ps[ic];
            const double t = LGO_TAU * (double)p / (double)P;
            uint32_t got = UINT32_MAX;
            test_assert(glimdd_wgt_phase_digit(polar_weight(1.0, t + 0.5 * radians), P, &got) && got == p);
            got = UINT32_MAX;
            test_assert(glimdd_wgt_phase_digit(polar_weight(1.0, t - 0.5 * radians), P, &got) && got == p);
            test_assert(!glimdd_wgt_phase_digit(polar_weight(1.0, t + 1.5 * radians), P, &got));
            test_assert(!glimdd_wgt_phase_digit(polar_weight(1.0, t - 1.5 * radians), P, &got));
            /* Across the circle the band itself, not in steps. */
            got = UINT32_MAX;
            test_assert(glimdd_wgt_phase_digit(polar_weight(1.0 + 0.5 * tol, t), P, &got) && got == p);
            test_assert(!glimdd_wgt_phase_digit(polar_weight(1.0 + 1.5 * tol, t), P, &got));
            test_assert(!glimdd_wgt_phase_digit(polar_weight(1.0 - 1.5 * tol, t), P, &got));
            l5_digits += 7;
        }
    }
    return 0;
}

/* (a + b sqrt2) w_8^e, written out by hand in the four parts of a weight. */
static EVBDD_WGT
own_w8_times(int64_t a, int64_t b, uint32_t e)
{
    switch (e % 8) {
    case 0: return qisq2_lookup(a, 1, b, 1, 0, 1, 0, 1);
    case 1: return qisq2_lookup(b, 1, a, 2, b, 1, a, 2);
    case 2: return qisq2_lookup(0, 1, 0, 1, a, 1, b, 1);
    case 3: return qisq2_lookup(-b, 1, -a, 2, b, 1, a, 2);
    case 4: return qisq2_lookup(-a, 1, -b, 1, 0, 1, 0, 1);
    case 5: return qisq2_lookup(-b, 1, -a, 2, -b, 1, -a, 2);
    case 6: return qisq2_lookup(0, 1, 0, 1, -a, 1, -b, 1);
    default: return qisq2_lookup(b, 1, a, 2, -b, 1, -a, 2);
    }
}

/* (sqrt2 - 1)^n = a + b sqrt2, a and b of opposite signs and growing, the value shrinking: where a double image has lost its accuracy. */
static void
sqrt2_unit_pow(uint32_t n, int64_t *pa, int64_t *pb)
{
    int64_t a = 1, b = 0;
    for (uint32_t i = 0; i < n; i++) {
        const int64_t na = 2 * b - a, nb = a - b;
        a = na;
        b = nb;
    }
    *pa = a;
    *pb = b;
}

/* The scalar order and the least exponent on exact weights: against the test's own numbers, and by the integers where the argument is known. */
static int
exact_order_check(const session_t *S, uint64_t *rng)
{
    const uint32_t q = S->q, q2 = 2 * q, ministep = q == 8 ? 2 : 1;
#define EXACT_POOL 96
    EVBDD_WGT pool[EXACT_POOL];
    uint32_t np = 0;
#define POOL_ADD(w) do { test_assert(np < EXACT_POOL); pool[np++] = (w); } while (0)
    const EVBDD_WGT one = EVBDD_ONE;
    POOL_ADD(one);
    POOL_ADD(EVBDD_MIN_ONE);
    POOL_ADD(qisq2_lookup(1, 2, 0, 1, 0, 1, 0, 1));
    POOL_ADD(qisq2_lookup(3, 5, 0, 1, 4, 5, 0, 1));
    POOL_ADD(qisq2_lookup(3, 5, 0, 1, -4, 5, 0, 1));
    /* Moduli next to 1: each of these decides, where a band of 1e-13 tied the first ones. */
    static const int64_t Ds[][2] = { { INT64_C(10000000000000000), 900 }, { INT64_C(10000000000000000), 1100 }, { INT64_C(1000000000000000000), 1 }, { INT64_C(1000), 1 } };
    for (size_t i = 0; i < sizeof(Ds) / sizeof(Ds[0]); i++) {
        POOL_ADD(qisq2_lookup(Ds[i][0] + Ds[i][1], (unsigned long)Ds[i][0], 0, 1, 0, 1, 0, 1));
        POOL_ADD(qisq2_lookup(Ds[i][0] - Ds[i][1], (unsigned long)Ds[i][0], 0, 1, 0, 1, 0, 1));
    }
    /* Rational points near 0 and 2 pi, and two whose product is at +-2e-18, an argument a double holds as 0 or 2 pi. */
    static const long Ns[] = { 1000, 10000000, 1000000000 };
    for (size_t i = 0; i < sizeof(Ns) / sizeof(Ns[0]); i++) {
        const long N = Ns[i];
        const unsigned long den = (unsigned long)(N * N + 1);
        POOL_ADD(qisq2_lookup(N * N - 1, den, 0, 1, 2 * N, den, 0, 1));
        POOL_ADD(qisq2_lookup(N * N - 1, den, 0, 1, -2 * N, den, 0, 1));
    }
    const long N1 = 1000000000, N2 = 1000000001;
    const unsigned long d1 = (unsigned long)(N1 * N1 + 1), d2 = (unsigned long)(N2 * N2 + 1);
    const EVBDD_WGT tiny_up = wgt_mul(qisq2_lookup(N1 * N1 - 1, d1, 0, 1, 2 * N1, d1, 0, 1), qisq2_lookup(N2 * N2 - 1, d2, 0, 1, -2 * N2, d2, 0, 1));
    const EVBDD_WGT tiny_down = wgt_mul(qisq2_lookup(N1 * N1 - 1, d1, 0, 1, -2 * N1, d1, 0, 1), qisq2_lookup(N2 * N2 - 1, d2, 0, 1, 2 * N2, d2, 0, 1));
    test_assert(image_of(tiny_up).im > 0.0 && image_of(tiny_up).im < 1e-17 && image_of(tiny_down).im < 0.0 && image_of(tiny_down).im > -1e-17);
    POOL_ADD(tiny_up);
    POOL_ADD(tiny_down);
    /* Numbers whose image cancels, each with a rotation of it: one modulus. */
    static const uint32_t pows[] = { 1, 2, 4, 5, 6, 21, 22, 23, 44 };
    for (size_t i = 0; i < sizeof(pows) / sizeof(pows[0]); i++) {
        int64_t a, b;
        sqrt2_unit_pow(pows[i], &a, &b);
        for (uint32_t e = 0; e < 3; e++) POOL_ADD(own_w8_times(a, b, e * 3));
    }
    /* All four parts, of either sign, so that every branch of a sign in Q(sqrt2) is taken. */
    for (uint32_t i = 0; i < 12; i++) {
        const long pa = (long)rnd_below(rng, 15) - 7, pb = (long)rnd_below(rng, 15) - 7, pc = (long)rnd_below(rng, 15) - 7, pd = (long)rnd_below(rng, 15) - 7;
        if (pa != 0 || pb != 0 || pc != 0 || pd != 0) POOL_ADD(qisq2_lookup(pa, 3, pb, 7, pc, 5, pd, 11));
    }
    /* Images past the doubles' range: inf, 0, and nan where two parts overflow with opposite signs. */
    EVBDD_WGT huge = EVBDD_ONE, tiny = EVBDD_ONE, nan_image = EVBDD_ONE;
    const EVBDD_WGT big = qisq2_lookup(INT64_C(1) << 62, 1, 0, 1, 0, 1, 0, 1), small = qisq2_lookup(1, UINT64_C(1) << 62, 0, 1, 0, 1, 0, 1);
    const EVBDD_WGT unit_big = qisq2_lookup(-(INT64_C(1) << 61), 1, INT64_C(1) << 61, 1, 0, 1, 0, 1);
    for (uint32_t i = 0; i < 18; i++) {
        huge = wgt_mul(huge, big);
        tiny = wgt_mul(tiny, small);
        nan_image = wgt_mul(nan_image, unit_big);
    }
    test_assert(isinf(image_of(huge).re) && image_of(tiny).re == 0.0 && isnan(image_of(nan_image).re));
    POOL_ADD(huge);
    POOL_ADD(tiny);
    POOL_ADD(nan_image);
    POOL_ADD(wgt_mul(nan_image, own_w8_times(1, 0, 2)));

    /* Every pair, against the own numbers. */
    for (uint32_t i = 0; i < np; i++) {
        for (uint32_t j = 0; j < np; j++) {
            const int own = own_exact_cmp(pool[i], pool[j]);
            test_assert((own == 0) == (pool[i] == pool[j]));
            SCALARS_ARE(pool[i], pool[j], own, "exact: the own numbers");
            l5_exact_pairs++;
        }
        SCALARS_ARE(EVBDD_ZERO, pool[i], -1, "exact: 0 is least");
    }

    /* By hand, what the bands of the double images got wrong. */
    SCALARS_ARE(qisq2_lookup(INT64_C(10000000000000900), UINT64_C(10000000000000000), 0, 1, 0, 1, 0, 1), one, 1, "exact: 1 + 9e-14 decides");
    SCALARS_ARE(qisq2_lookup(INT64_C(9999999999999100), UINT64_C(10000000000000000), 0, 1, 0, 1, 0, 1), one, -1, "exact: 1 - 9e-14 decides");
    SCALARS_ARE(tiny_down, one, 1, "exact: an argument of -2e-18 is above 0");
    SCALARS_ARE(tiny_down, tiny_up, 1, "exact: -2e-18 against +2e-18");
    SCALARS_ARE(tiny_down, EVBDD_MIN_ONE, 1, "exact: -2e-18 against pi");
    SCALARS_ARE(tiny_up, one, 1, "exact: +2e-18 above 0");
    for (size_t i = 0; i < sizeof(pows) / sizeof(pows[0]); i++) {
        /* lambda w_8^e for the eight powers, lambda > 0: one modulus, the argument in eighths of a turn. */
        int64_t a, b;
        sqrt2_unit_pow(pows[i], &a, &b);
        for (uint32_t e = 0; e < 8; e++)
            for (uint32_t f = 0; f < 8; f++)
                SCALARS_ARE(own_w8_times(a, b, e), own_w8_times(a, b, f), e < f ? -1 : e > f ? 1 : 0, "exact: one modulus, by the argument");
        /* Smaller and smaller, whatever the images say. */
        if (i > 0) {
            int64_t pa, pb;
            sqrt2_unit_pow(pows[i - 1], &pa, &pb);
            SCALARS_ARE(own_w8_times(a, b, 3), own_w8_times(pa, pb, 0), -1, "exact: the smaller power");
        }
    }

    /* The least exponent: every start of every coset, on r w_8^f, whose argument the integers know. */
    uint32_t steps[16], ns = 0;
    for (uint32_t st = ministep; st <= q2; st++)
        if (q2 % st == 0 && st % ministep == 0) steps[ns++] = st;
    for (size_t i = 0; i < sizeof(pows) / sizeof(pows[0]); i++) {
        int64_t a, b;
        sqrt2_unit_pow(pows[i], &a, &b);
        for (uint32_t f = 0; f < 8; f += 3) {
            const EVBDD_WGT w = own_w8_times(a, b, f);
            for (uint32_t is = 0; is < ns; is++) {
                const uint32_t st = steps[is];
                for (uint32_t p0 = 0; p0 < q2; p0 += ministep) {
                    /* Sixteenths of a turn. */
                    uint32_t bestj = UINT32_MAX;
                    for (uint32_t c = 0; c < q2 / st; c++) {
                        const uint32_t j = (2 * f + (p0 + st * c) % q2 * (16 / q2)) % 16;
                        if (j < bestj) bestj = j;
                    }
                    const uint32_t e = glimdd_wgt_best_exponent(w, p0, st);
                    test_assert(e < q2 && (e + q2 - p0) % st == 0);
                    test_assert((2 * f + e * (16 / q2)) % 16 == bestj);
                    l5_exact_exponents++;
                }
            }
        }
    }
    /* On all of the pool, by the own numbers; and from lambda w^t with the coset moved, one scalar (lem:normal). */
    for (uint32_t i = 0; i < np; i++) {
        const uint32_t st = steps[rnd_below(rng, ns)];
        const uint32_t p0 = (uint32_t)rnd_below(rng, q2 / ministep) * ministep;
        bool sure;
        const uint32_t want = own_best_exponent(pool[i], p0, st, q2, &sure);
        const uint32_t e = glimdd_wgt_best_exponent(pool[i], p0, st);
        test_assert(sure && e == want);
        const EVBDD_WGT mu = wgt_mul(pool[i], glimdd_omega2q(e));
        for (uint32_t t = 0; t < q2; t += ministep) {
            const EVBDD_WGT moved = wgt_mul(pool[i], glimdd_omega2q(t));
            const uint32_t em = glimdd_wgt_best_exponent(moved, (p0 + q2 - t) % q2, st);
            test_assert(wgt_mul(moved, glimdd_omega2q(em)) == mu);
            l5_cosets++;
        }
        l5_exact_exponents++;
    }
    /* A root's image and no root: the phase digit of exact weights goes by the index (2.5). */
    uint32_t none = UINT32_MAX;
    const EVBDD_WGT near1 = qisq2_lookup(INT64_C(1000000000000000001), UINT64_C(1000000000000000000), 0, 1, 0, 1, 0, 1);
    test_assert(near1 != EVBDD_ONE && image_of(near1).re == 1.0);
    for (uint32_t j = 0; j < q2; j += ministep) {
        const EVBDD_WGT w = wgt_mul(near1, glimdd_omega2q(j));
        test_assert(!glimdd_wgt_phase_digit(w, q, &none) && !glimdd_wgt_phase_digit(w, q2, &none));
    }
    test_assert(none == UINT32_MAX);
#undef POOL_ADD
#undef EXACT_POOL
    return 0;
}

/* A zero lambda ties every candidate, so the first: p0 - step, on either kind of weight (D59). */
static int
zero_exponent_check(uint32_t q2, uint32_t ministep)
{
    for (uint32_t st = ministep; st <= q2; st++) {
        if (q2 % st != 0 || st % ministep != 0) continue;
        for (uint32_t p0 = 0; p0 < q2; p0 += ministep) {
            test_assert(glimdd_wgt_best_exponent(EVBDD_ZERO, p0, st) == (p0 + q2 - st) % q2);
            l5_ties++;
        }
    }
    return 0;
}

/* D59 again, on the absolute rule: a scalar below the band's floor has every candidate within the band, and the first stays. */
static int
tie_exponent_check(const session_t *S, uint64_t *rng)
{
    if (S->backend == QISQ2_MAP || limdd_lim_float_tol_abs() <= 0.0 || S->q < 8 || S->q > 64) return 0;
    const uint32_t q2 = 2 * S->q;
    const double unit = LGO_TAU / (double)q2;
    for (uint32_t i = 0; i < 200; i++) {
        const double t = LGO_TAU * (double)rnd_below(rng, 1000000) / 1000000.0;
        const EVBDD_WGT w = polar_weight(0.3 * limdd_lim_float_tol_abs(), t);
        if (w == EVBDD_ZERO) continue;
        const uint32_t p0 = (uint32_t)rnd_below(rng, q2);
        const lgo_cx c = image_of(wgt_mul(w, glimdd_omega2q(p0)));
        double a = atan2(c.im, c.re);
        if (a < 0.0) a += LGO_TAU;
        const uint32_t m = (uint32_t)floor(a / unit) % q2, j0 = (q2 - m) % q2;
        test_assert(glimdd_wgt_best_exponent(w, p0, 1) == (p0 + (j0 + q2 - 1) % q2) % q2);
        l5_ties++;
    }
    return 0;
}

/* Complex weights: one exponent from every start of a coset, with arguments on, next to and past the band of a multiple of the unit (lem:normal). */
static int
coset_exponent_check(const session_t *S, uint64_t *rng)
{
    const uint32_t q = S->q, q2 = 2 * q;
    const double tol = limdd_lim_float_tol();
    const double deltas[] = { 0.0, 0.5 * tol, -0.5 * tol, 1.5 * tol, -1.5 * tol, 4.0 * tol, -4.0 * tol, 1e-9, -1e-9, 1e-7, -1e-7 };
    static const double mods[] = { 1.0, 0.5, 3.0 };
    uint32_t steps[64], ns = 0;
    for (uint32_t st = 1; st <= q2 && ns < 64; st++)
        if (q2 % st == 0) steps[ns++] = st;
    for (uint32_t c = 0; c < 60; c++) {
        const double d = deltas[rnd_below(rng, sizeof(deltas) / sizeof(deltas[0]))], m = mods[rnd_below(rng, 3)];
        const uint32_t st = steps[rnd_below(rng, ns)], count = q2 / st;
        const double t = LGO_TAU / (double)q2 * (double)rnd_below(rng, q2) + d / m;
        const EVBDD_WGT w = polar_weight(m, t);
        const uint32_t r = (uint32_t)rnd_below(rng, st);
        uint32_t first = UINT32_MAX;
        const uint32_t tries = count > 16 ? 16 : count;
        for (uint32_t i = 0; i < tries; i++) {
            const uint32_t p0 = (r + st * (count > 16 ? (uint32_t)rnd_below(rng, count) : i)) % q2;
            const uint32_t e = glimdd_wgt_best_exponent(w, p0, st);
            test_assert((e + q2 - r) % st == 0);
            if (i == 0) first = e;
            test_assert(e == first);
            l5_cosets++;
        }
    }
    return 0;
}

/*
 * That all three candidates are compared, the third too. Past the band's cap (LIMDD_FLOAT_DECIDE_MAX) the weight table merges
 * further than the band, so that candidates of one scalar can differ in the modulus and the modulus decides, as 2.5 compares
 * them. A weight planted in the cell of lambda w_8, the candidate j0 + 1 of lambda at 0.3 radians, with a modulus below the
 * others', makes that one the least. On exact weights, where every candidate counts, exact_order_check has -2e-18.
 */
static int
third_candidate_session(const session_t *S)
{
    (void)S;
    const double merge = sylvan_edge_weights_merge_tolerance(), shrink = 0.3 * merge;
    test_assert(limdd_lim_float_tol() < 0.5 * shrink);
    const EVBDD_WGT w8 = glimdd_omega2q(1);
    const double root = sqrt(0.5);
    /* An argument whose product lies well inside its cell, also once shrunk. */
    double t = 0.3, re = 0.0, im = 0.0;
    bool found = false;
    for (uint32_t i = 0; i < 100000 && !found; i++) {
        t = 0.3 + (double)i * 0.01 * merge;
        re = root * (cos(t) - sin(t));
        im = root * (cos(t) + sin(t));
        found = fabs(re / merge - round(re / merge)) < 0.15 && fabs(im / merge - round(im / merge)) < 0.15;
    }
    test_assert(found);
    const EVBDD_WGT plant = complex_lookup((1.0 - shrink) * re, (1.0 - shrink) * im), lambda = polar_weight(1.0, t);
    test_assert(wgt_mul(lambda, w8) == plant);
    /* The floor of 0.3 is 0, so j0 = 0 and the candidates are 7, 0, 1; without the plant it is 0. */
    test_assert(glimdd_wgt_best_exponent(lambda, 0, 1) == 1);
    l5_third++;
    return 0;
}

static int
l5_session(const session_t *S)
{
    const limdd_group_t *const g = limdd_group;
    const uint32_t q = S->q, q2 = 2 * q;
    const bool exact = S->backend == QISQ2_MAP, odd_absent = exact && q == 8;
    uint64_t rng = S->seed ^ ((uint64_t)q << 16) ^ (S->x ? 2 : 0) ^ (exact ? 1 : 0);

    /* phase(j), and the table against the formula. */
    if (omega_check(S)) return 1;

    /* The odd powers of w_16 are absent at q = 8 on qisq2, and only those. */
    for (uint32_t j = 0; j < q2; j++) test_assert((glimdd_omega2q_entry(j) == EVBDD_ZERO) == (odd_absent && j % 2 == 1));

    /* The phase digit of every w_P^p. */
    const uint32_t Ps[2] = { q, q2 };
    for (uint32_t ip = 0; ip < 2; ip++) {
        const uint32_t P = Ps[ip];
        for (uint32_t p = 0; p < P; p++) {
            const EVBDD_WGT w = glimdd_omega2q_entry(p * (q2 / P));
            if (w == EVBDD_ZERO) continue;
            uint32_t got = UINT32_MAX;
            test_assert(glimdd_wgt_phase_digit(w, P, &got));
            test_assert(got == p);
            l5_digits++;
            if (P == q2 && p % 2 == 0) {
                /* Each power of w_q, read in Z_2q and in Z_q. */
                test_assert(glimdd_wgt_phase_digit(w, q, &got));
                test_assert(got == p / 2);
            } else if (P == q2) {
                /* An odd power of w_2q is no power of w_q. */
                test_assert(!glimdd_wgt_phase_digit(w, q, &got));
            }
        }
    }
    /* What is no root: 0, 1/2, 2 and points off the circle or between the powers. */
    uint32_t none = UINT32_MAX;
    test_assert(!glimdd_wgt_phase_digit(EVBDD_ZERO, q, &none) && !glimdd_wgt_phase_digit(EVBDD_ZERO, q2, &none));
    const EVBDD_WGT half = exact ? qisq2_lookup(1, 2, 0, 1, 0, 1, 0, 1) : complex_lookup(0.5, 0.0);
    const EVBDD_WGT two = exact ? qisq2_lookup(2, 1, 0, 1, 0, 1, 0, 1) : complex_lookup(2.0, 0.0);
    test_assert(!glimdd_wgt_phase_digit(half, q, &none) && !glimdd_wgt_phase_digit(half, q2, &none));
    test_assert(!glimdd_wgt_phase_digit(two, q, &none) && !glimdd_wgt_phase_digit(two, q2, &none));
    test_assert(!glimdd_wgt_phase_digit(wgt_mul(half, g->phase(1 % q)), q, &none));
    test_assert(none == UINT32_MAX);
    /* An exact point on the circle that no power of w_16 is: 3/5 + 4/5 i. */
    const EVBDD_WGT pyth = exact ? qisq2_lookup(3, 5, 0, 1, 4, 5, 0, 1) : complex_lookup(0.6, 0.8);
    test_assert(!glimdd_wgt_phase_digit(pyth, q, &none) && !glimdd_wgt_phase_digit(pyth, q2, &none));

    if (exact) {
        if (exact_order_check(S, &rng)) return 1;
    } else {
        if (bands_check() || phase_band_check(q) || coset_exponent_check(S, &rng) || tie_exponent_check(S, &rng)) return 1;
    }
    if (zero_exponent_check(q2, odd_absent ? 2 : 1)) return 1;

    if (!exact) {
        /* Well within the band, and far outside it, along the circle and across it. */
        const double tol = limdd_lim_float_tol(), unit = acos(-1.0) / (double)q;
        /* Just a step away from a power, and halfway: well outside. */
        const double t = 3.0 * unit;
        const double out = 1e3 * tol * fmax(1.0, (double)q2 / (2.0 * acos(-1.0)));
        const EVBDD_WGT off = complex_lookup(cos(t + out), sin(t + out));
        test_assert(!glimdd_wgt_phase_digit(off, q2, &none));
        test_assert(!glimdd_wgt_phase_digit(complex_lookup(1.0 + 1e3 * tol, 0.0), q2, &none));
        test_assert(!glimdd_wgt_phase_digit(complex_lookup(1.0 - 1e3 * tol, 0.0), q2, &none));
        uint32_t got = UINT32_MAX;
        const double in = 0.25 * tol;
        const EVBDD_WGT close_to = complex_lookup((1.0 + in) * cos(in), (1.0 + in) * sin(in));
        test_assert(glimdd_wgt_phase_digit(close_to, q2, &got));
        test_assert(got == 0);
        const EVBDD_WGT close_below = complex_lookup((1.0 - in) * cos(-in), (1.0 - in) * sin(-in));
        test_assert(glimdd_wgt_phase_digit(close_below, q2, &got));
        test_assert(got == 0);

        /* The scalar order within its band: no decision, on the modulus or the argument, and just below 2 pi is 0. */
        const EVBDD_WGT up = complex_lookup(cos(in), sin(in)), down = complex_lookup(cos(-in), sin(-in));
        const EVBDD_WGT larger = complex_lookup(1.0 + in, 0.0), smaller = complex_lookup(1.0 - in, 0.0);
        test_assert(up != EVBDD_ONE && down != EVBDD_ONE && larger != EVBDD_ONE && smaller != EVBDD_ONE);
        const EVBDD_WGT within[4] = { up, down, larger, smaller };
        for (uint32_t i = 0; i < 4; i++) {
            test_assert(glimdd_wgt_cmp(within[i], EVBDD_ONE) == 0 && glimdd_wgt_cmp(EVBDD_ONE, within[i]) == 0);
            /* And outside it they all come before a larger argument. */
            const EVBDD_WGT w_q2 = glimdd_omega2q(q2 / 2 + (q2 > 2 ? 1 : 0));
            test_assert(glimdd_wgt_cmp(within[i], w_q2) < 0 && glimdd_wgt_cmp(w_q2, within[i]) > 0);
        }
        /* Just outside: the band decides no more, and a power of w_2q is not near any of it. */
        const double beyond = 16.0 * tol;
        test_assert(glimdd_wgt_cmp(complex_lookup(cos(beyond), sin(beyond)), EVBDD_ONE) > 0);
        test_assert(glimdd_wgt_cmp(complex_lookup(cos(-beyond), sin(-beyond)), EVBDD_ONE) > 0);
        test_assert(glimdd_wgt_cmp(complex_lookup(1.0 + beyond, 0.0), EVBDD_ONE) > 0);
        test_assert(glimdd_wgt_cmp(complex_lookup(1.0 - beyond, 0.0), EVBDD_ONE) < 0);
    }

    /* The scalar order on the powers: one modulus, so by the exponent. */
    {
        const uint32_t step = odd_absent ? 2 : 1;
        for (uint32_t i = 0; i < q2; i += step) {
            for (uint32_t j = 0; j < q2; j += step) {
                const int c = glimdd_wgt_cmp(glimdd_omega2q(i), glimdd_omega2q(j));
                if (i == j) test_assert(c == 0);
                else test_assert((c < 0) == (i < j) && c != 0);
            }
        }
        /* The modulus first: a small one with a large argument precedes a large one with a small argument. */
        const EVBDD_WGT small = wgt_mul(half, glimdd_omega2q(q2 - step));
        test_assert(glimdd_wgt_cmp(small, EVBDD_ONE) < 0 && glimdd_wgt_cmp(EVBDD_ONE, small) > 0);
        test_assert(glimdd_wgt_cmp(two, glimdd_omega2q(q2 - step)) > 0);
        test_assert(glimdd_wgt_cmp(EVBDD_ZERO, half) < 0 && glimdd_wgt_cmp(half, EVBDD_ZERO) > 0);
        test_assert(glimdd_wgt_cmp(half, half) == 0);
    }

    /* On exact weights a double image can overflow, and the scalar order must still say what it can. */
    if (exact) {
        EVBDD_WGT huge = EVBDD_ONE;
        const EVBDD_WGT big = qisq2_lookup(INT64_C(1) << 62, 1, 0, 1, 0, 1, 0, 1);
        for (uint32_t i = 0; i < 17; i++) huge = wgt_mul(huge, big);
        test_assert(isinf(image_of(huge).re));
        test_assert(glimdd_wgt_cmp(huge, EVBDD_ONE) > 0 && glimdd_wgt_cmp(EVBDD_ONE, huge) < 0);
        test_assert(glimdd_wgt_cmp(huge, huge) == 0);
    }

    /* The exponent of the least argument, against all candidates. */
    const uint32_t pool = 6;
    for (uint32_t ip = 0; ip < pool; ip++) {
        const EVBDD_WGT lambda = ip == 0 ? EVBDD_ONE : ip == 1 ? half : ip == 2 ? pyth : order_scalar(S, &rng);
        for (uint32_t step = 1; step <= q2; step++) {
            if (q2 % step != 0 || (odd_absent && step % 2 != 0)) continue;
            for (uint32_t p0 = 0; p0 < q2; p0 += odd_absent ? 2 : 1) {
                const uint32_t e = glimdd_wgt_best_exponent(lambda, p0, step);
                bool sure = false;
                const uint32_t want = own_best_exponent(lambda, p0, step, q2, &sure);
                if (sure && e != want) {
                    fprintf(stderr, "best exponent of p0 = %u, step = %u, at q = %u: %u, the candidates' least %u\n", p0, step, q, e, want);
                }
                if (sure) test_assert(e == want);
                test_assert((e + q2 - p0) % step == 0);
                l5_exponents++;
            }
        }
    }
    return 0;
}

static int
l5_scalars(void)
{
    uint32_t sessions = 0;
    for (size_t iq = 0; iq < sizeof(grid_q) / sizeof(grid_q[0]); iq++) {
        const uint32_t q = grid_q[iq];
        for (int backend = 0; backend < 2; backend++) {
            const int be = backend == 0 ? COMP_HASHMAP : QISQ2_MAP;
            if (be == QISQ2_MAP && 8 % q != 0) continue;
            const session_t S = session_of(3, 0, q, true, be, l5_session);
            if (session_run(&S)) {
                fprintf(stderr, "L5: q = %u, %s\n", q, backend_name(be));
                return 1;
            }
            sessions++;
        }
    }
    /* The third candidate of the least exponent, in a session of its own: at q = 4 w_8 is in the table. */
    {
        session_t S = session_of(3, 0, 4, true, COMP_HASHMAP, third_candidate_session);
        S.tol = 1e-5;
        if (session_run(&S)) return 1;
        sessions++;
    }
    test_assert(l5_exact_pairs > 0 && l5_third > 0);
    printf("L5: %u sessions, the phase digit of %" PRIu64 " powers and band cases, %" PRIu64 " least-argument exponents, %" PRIu64 " band cases of the order; on exact weights %" PRIu64 " pairs and %" PRIu64
           " exponents against the own numbers and the integers; %" PRIu64 " starts of cosets, %" PRIu64 " ties, %" PRIu64 " by the third candidate\n",
           sessions, l5_digits, l5_exponents, l5_bands, l5_exact_pairs, l5_exact_exponents, l5_cosets, l5_ties, l5_third);
    return 0;
}

/* --- fprint ---------------------------------------------------------------------------------- */

/* What fprint writes of a label: no newline, and <text> after the scalar and " * ". */
static int
fprint_is(LIMDD_LIM l, const char *text)
{
    char *got = NULL;
    size_t len = 0;
    FILE *mem = open_memstream(&got, &len);
    test_assert(mem != NULL);
    limdd_group->fprint(mem, l);
    test_assert(fclose(mem) == 0);
    test_assert(strchr(got, '\n') == NULL && strchr(got, '\t') == NULL);
    test_assert(len > 0 && got[0] != ' ' && got[len - 1] != ' ');
    const char *star = strstr(got, " * ");
    test_assert(star != NULL);
    if (strcmp(star + 3, text) != 0) fprintf(stderr, "fprint: \"%s\", wanted its end \"%s\"\n", got, text);
    test_assert(strcmp(star + 3, text) == 0);
    free(got);
    return 0;
}

static int
fprint_session(const session_t *S)
{
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t P = part_room(0, NULL, 4);
    glimdd_xmask_flip(&P.x, 0);
    glimdd_xmask_flip(&P.x, 3);
    const glimdd_set_t a0 = set_first(0, 1);
    glimdd_set_t a2 = set_first(0, 2);
    a2.a[1] = 2;
    part_add(&P, &a2, 5);
    part_add(&P, &a0, 3);
    if (fprint_is(glimdd_lim_make(&P.x, P.nd, P.key, P.dig, EVBDD_ONE), "X[0,3] R8[0]^3 R8[0,2]^5")) return 1;
    /* The scalar as wgt_fprint has it, and the example of the design for every scalar. */
    if (fprint_is(glimdd_lim_make(&P.x, P.nd, P.key, P.dig, EVBDD_MIN_ONE), "X[0,3] R8[0]^3 R8[0,2]^5")) return 1;
    /* Words: the sets read as words, across arities. */
    part_t Q = part_room(0, NULL, 4);
    const glimdd_set_t a1 = set_first(1, 1);
    glimdd_set_t a3 = set_first(0, 3);
    a3.a[1] = 2;
    a3.a[2] = 3;
    part_add(&Q, &a1, 1);
    part_add(&Q, &a2, 7);
    part_add(&Q, &a3, 2);
    part_add(&Q, &a0, 1);
    if (fprint_is(glimdd_lim_make(&Q.x, Q.nd, Q.key, Q.dig, EVBDD_ONE), "R8[0]^1 R8[0,2]^7 R8[0,2,3]^2 R8[1]^1")) return 1;
    /* More words, so that the sort meets pairs in both orders: a body holds them qubit-major, longer sets first (D101). */
    static const uint8_t words[8][4] = {
        { 1, 5 }, { 2, 2, 7 }, { 3, 1, 4, 9 }, { 1, 2 }, { 2, 1, 4 }, { 2, 0, 9 }, { 1, 1 }, { 2, 9, 10 },
    };
    part_t U = part_room(0, NULL, 8);
    for (uint32_t i = 0; i < 8; i++) {
        glimdd_set_t a;
        memset(&a, 0, sizeof(a));
        a.r = words[i][0];
        for (uint32_t j = 0; j < a.r && j < 3; j++) a.a[j] = words[i][1 + j];
        part_add(&U, &a, 1 + i % 7);
    }
    if (fprint_is(glimdd_lim_make(&U.x, U.nd, U.key, U.dig, EVBDD_ONE),
                  "R8[0,9]^6 R8[1]^7 R8[1,4]^5 R8[1,4,9]^3 R8[2]^4 R8[2,7]^2 R8[5]^1 R8[9,10]^1"))
        return 1;
    if (fprint_is(LIMDD_LIM_IDENTITY, "I") || fprint_is(LIMDD_LIM_ZERO, "I")) return 1;
    if (fprint_is(limdd_group->flip_at(S->n - 1), S->n > 64 ? "X[65]" : "X[63]")) return 1;

    /* The whole text on complex weights, where wgt_fprint has three decimals. */
    if (S->backend != QISQ2_MAP) {
        char *got = NULL;
        size_t len = 0;
        FILE *mem = open_memstream(&got, &len);
        test_assert(mem != NULL);
        limdd_group->fprint(mem, LIMDD_LIM_IDENTITY);
        test_assert(fclose(mem) == 0);
        test_assert(strcmp(got, "1.000 * I") == 0);
        free(got);
    }
    FRAME_CLOSE(f);
    return 0;
}

static int
fprint_check(void)
{
    const uint32_t n = TEST_MAX_QUBITS >= 66 ? 66 : 64;
    const session_t S = session_of(n, 2, 8, true, COMP_HASHMAP, fprint_session), E = session_of(n, 2, 8, true, QISQ2_MAP, fprint_session);
    if (session_run(&S) || session_run(&E)) return 1;
    printf("fprint: the design's example, on both backends, no newline\n");
    return 0;
}

/* A session of the grid: everything on make, on random parts, and every operation on them. */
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

    /* Every operation of 2.4, on labels that may share: L8 on the results, and L8 (i) on the costs. */
    const uint32_t rounds = 5 * test_scale, most = S->k <= 2 ? 32 : 12;
    for (uint32_t i = 0; i < rounds; i++) {
        if (ops_round(S, &rng, most)) {
            fprintf(stderr, "a round of operations, %u of %u\n", i, rounds);
            return 1;
        }
    }
    if (results_one_word(S, &rng) || results_raw_masks(S, &rng)) return 1;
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
    test_assert(l8_with_x > 0 && l8_with_digits > 0 && l8_low > 0 && l8_x_and_digits > 0 && zero_scalar_cases > 0);
    if (TEST_MAX_QUBITS > 64) test_assert(l8_two_words > 0);
    printf("L8 grid: %u sessions, %u of them on qisq2; %" PRIu64 " labels, %" PRIu64 " with an X-part, %" PRIu64
           " in two words or more, %" PRIu64 " with digits, %" PRIu64 " with both, %" PRIu64 " with has_low; %" PRIu64
           " builds with inputs; %" PRIu64 " products and quotients whose scalar merges with 0\n", sessions, exact, l8_labels, l8_with_x, l8_two_words, l8_with_digits, l8_x_and_digits, l8_low,
           build_cases, zero_scalar_cases);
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

        /* Every operation on it, and its results past saturation or just below: the count-first decode costs what 2.2 says. */
        operand_t a, b, c;
        part_t PX = part_alloc(0, 1), PD = part_alloc(0, nd);
        if (S->x) glimdd_xmask_flip(&PX.x, 1);
        for (uint32_t i = 0; i + 1 < nd; i++) part_add(&PD, &P.set[i], P.dig[i]);
        PD.x = P.x;
        if (operand_of(S, &P, EVBDD_ONE, &a) || operand_of(S, &PX, EVBDD_ONE, &b) || operand_of(S, &PD, EVBDD_ONE, &c)) return 1;
        if (mul_check(S, &rng, &a, &b) || mul_check(S, &rng, &b, &a) || inverse_check(S, &rng, &a)) return 1;
        if (cmp_case(S, &a, &c)) return 1;
        if (split_case(S, &rng, &a, 0, false) || split_case(S, &rng, &c, 0, false)) return 1;
        if (shape_check(S, &rng, &a) || apply_check(S, &rng, &a)) return 1;
        FRAME_CLOSE(f);
    }
    return 0;
}

/*
 * What walks the cells takes no scratch (2.4): a decoded form sized by the level's digit columns would read just what the walk
 * reads, so that the counters cannot tell. At n = 64, k = 3 those are 679120, 12 MB in a decoded form, and the child's arena may
 * hold 8 MiB, plenty for labels of 17000 digits.
 */
#define NO_SCRATCH_LIMIT "8388608"

static int
no_scratch_session(const session_t *S)
{
    uint64_t rng = S->seed;
    const uint32_t nd = 17000, M = glimdd_level_M(0);
    test_assert(M == 679120 && (uint64_t)M * 18 > (UINT64_C(8) << 20));
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t P = part_alloc(0, nd), Q = part_alloc(0, nd);
    for (uint32_t i = 0; i < nd; i++) {
        glimdd_set_t a;
        glimdd_col_set(0, M - 1 - i, &a);
        const uint32_t d = 1 + (uint32_t)rnd_below(&rng, S->q - 1);
        part_add(&P, &a, d);
        part_add(&Q, &a, i + 1 == nd ? 1 + d % (S->q - 1) : d);
    }
    const LIMDD_LIM a = glimdd_lim_make(&P.x, P.nd, P.key, P.dig, EVBDD_ONE), b = glimdd_lim_make(&Q.x, Q.nd, Q.key, Q.dig, EVBDD_ONE);
    test_assert(a != b);
    uint64_t bits[LIMDD_PAULI_WORDS];
    memset(bits, 0xff, sizeof(bits));
    (void)limdd_group->apply_basis(a, 0, bits);
    test_assert(limdd_group->cmp(a, b) != 0);
    FRAME_CLOSE(f);
    return 0;
}

static void
no_scratch_body(const void *arg)
{
    setenv("GLIMDD_SCRATCH_MAX", NO_SCRATCH_LIMIT, 1);
    if (session_run((const session_t *)arg)) _exit(5);
    fflush(stdout);
}

/* ctl_at on a g of more than 2^14 digits of arity <= k: at n = 64 that takes k = 3. */
static int
saturation_ctl_session(const session_t *S)
{
    uint64_t rng = S->seed;
    const uint32_t level = 1, M = glimdd_level_M(level);
    static const uint32_t sizes[] = { 16382, 16383, 17000 };
    for (size_t is = 0; is < sizeof(sizes) / sizeof(sizes[0]); is++) {
        const uint32_t nd = sizes[is];
        const glimdd_frame_t f = glimdd_scratch_open();
        part_t G = part_alloc(level, nd);
        for (uint32_t i = 0; i < nd; i++) {
            glimdd_set_t a;
            glimdd_col_set(level, M - 1 - i, &a);
            test_assert(a.r <= S->k);
            part_add(&G, &a, 1 + (uint32_t)rnd_below(&rng, S->q - 1));
        }
        const LIMDD_LIM g = glimdd_lim_make(&G.x, G.nd, G.key, G.dig, EVBDD_ONE);
        part_t want = part_alloc(0, nd);
        for (uint32_t i = 0; i < nd; i++) {
            glimdd_set_t b;
            memset(&b, 0, sizeof(b));
            b.r = (uint8_t)(G.set[i].r + 1);
            for (uint32_t j = 0; j < G.set[i].r; j++) b.a[j + 1] = G.set[i].a[j];
            part_add(&want, &b, G.dig[i]);
        }
        COUNT_OPEN();
        const LIMDD_LIM r = limdd_group->ctl_at(0, g);
        COUNT_IS(nd, nd >= GLIMDD_NNZ_SAT ? 2 * (uint64_t)nd : (uint64_t)nd);
        COUNT_LIM_IS(1);
        test_assert(r != 0);
        if (label_check(S, &rng, &want, r, EVBDD_ONE, 0)) return 1;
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
    /* ctl_at takes no digit of arity k + 1, so it saturates only past k = 2. */
    session_t C = session_of(64, 3, 3, false, COMP_HASHMAP, saturation_ctl_session);
    C.body = (size_t)1 << 19;
    if (session_run(&C)) return 1;
    count++;
    session_t N = session_of(64, 3, 3, false, COMP_HASHMAP, no_scratch_session);
    N.body = (size_t)1 << 19;
    if (child_run(no_scratch_body, &N, 0, "", "apply_basis and cmp past saturation, with an arena of 8 MiB")) return 1;
    count++;
    printf("L8 past saturation: %u sessions, labels of up to 17000 digits at n = 64, k = 2 and k = 3, and every operation on them\n", count);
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
    /* Every operation, where a sum of two digits passes 2^16. */
    for (uint32_t i = 0; i < 4 * test_scale; i++)
        if (ops_round(S, &rng, 12)) return 1;

    /* L5 at the top of the range: the phase digit of every power, where a step of 2 pi / 2q is shorter than the rounding of arg in steps. */
    const uint32_t q = S->q, q2 = 2 * q;
    for (uint32_t j = 0; j < q2; j++) {
        uint32_t p = UINT32_MAX;
        test_assert(glimdd_wgt_phase_digit(glimdd_omega2q(j), q2, &p));
        test_assert(p == j);
        if (j % 2 == 0) {
            test_assert(glimdd_wgt_phase_digit(glimdd_omega2q(j), q, &p));
            test_assert(p == j / 2);
        } else {
            test_assert(!glimdd_wgt_phase_digit(glimdd_omega2q(j), q, &p));
        }
    }
    /* And of a product: what wgt_mul leaves, merged into the table or close by. */
    for (uint32_t i = 0; i < 256; i++) {
        const uint32_t a = (uint32_t)rnd_below(&rng, q2), b = (uint32_t)rnd_below(&rng, q2);
        uint32_t p = UINT32_MAX;
        test_assert(glimdd_wgt_phase_digit(wgt_mul(glimdd_omega2q(a), glimdd_omega2q(b)), q2, &p));
        test_assert(p == (a + b) % q2);
    }
    /* The scalar order between neighbours, and the exponent, for the steps that leave few candidates. */
    const uint32_t stride = q2 / 251 + 1;
    for (uint32_t j = 0; j + stride < q2; j += stride) {
        test_assert(glimdd_wgt_cmp(glimdd_omega2q(j), glimdd_omega2q(j + 1)) < 0);
        test_assert(glimdd_wgt_cmp(glimdd_omega2q(j + 1), glimdd_omega2q(j)) > 0);
    }
    for (uint32_t step = 1; step <= q2; step++) {
        if (q2 % step != 0 || q2 / step > 64) continue;
        for (uint32_t i = 0; i < 16; i++) {
            const uint32_t p0 = (uint32_t)rnd_below(&rng, q2);
            const EVBDD_WGT lambda = wgt_mul(weight_random(S, &rng), glimdd_omega2q((uint32_t)rnd_below(&rng, q2)));
            const uint32_t e = glimdd_wgt_best_exponent(lambda, p0, step);
            bool sure = false;
            const uint32_t want = own_best_exponent(lambda, p0, step, q2, &sure);
            if (sure) test_assert(e == want);
        }
    }
    /* The band of the phase digit and the order's, at a step far shorter than a radian (D50). */
    if (phase_band_check(q) || bands_check()) return 1;
    return 0;
}

static int
l8_top_q(void)
{
    static const uint32_t qs[] = { 65536, 65535, 16, 9 };
    for (size_t i = 0; i < sizeof(qs) / sizeof(qs[0]); i++) {
        session_t S = session_of(16, 1, qs[i], true, COMP_HASHMAP, top_q_session);
        S.weights = (size_t)1 << 20;
        if (session_run(&S)) return 1;
    }
    printf("L8 at the top of q's range: q in {65536, 65535, 16, 9}\n");
    return 0;
}

/* --- apply_basis: a sum past 2^32 ----------------------------------------------------------- */

/* More than 65537 digits inside b, as there can be from k = 3 at n = 64: M1 takes any j as a uint32_t, and a sum wrapped at 2^32 keeps its residue only if q divides 2^32 (design 2.4). */
static int
apply_sum_session(const session_t *S)
{
    const uint32_t M = glimdd_level_M(0);
    test_assert(M == 102090);
    const glimdd_frame_t f = glimdd_scratch_open();
    part_t P = part_alloc(0, M);
    for (uint32_t c = 0; c < M; c++) {
        glimdd_set_t a;
        glimdd_col_set(0, c, &a);
        part_add(&P, &a, S->q - 1);
    }
    const LIMDD_LIM l = glimdd_lim_make(&P.x, P.nd, P.key, P.dig, EVBDD_ONE);
    uint64_t bits[LIMDD_PAULI_WORDS];
    memset(bits, 0xff, sizeof(bits));
    const uint64_t sum = (uint64_t)M * (S->q - 1);
    test_assert(sum >> 32 != 0);
    COUNT_OPEN();
    const uint32_t j = limdd_group->apply_basis(l, 0, bits);
    /* A saturated nnz sizes nothing, but this routine sizes nothing either: one walk. */
    COUNT_IS(0, M);
    test_assert(j == (uint32_t)(sum % S->q));
    FRAME_CLOSE(f);
    return 0;
}

static int
l8_apply_sum(void)
{
    static const uint32_t qs[] = { 65535, 65521 };
    for (size_t i = 0; i < sizeof(qs) / sizeof(qs[0]); i++) {
        session_t S = session_of(40, 3, qs[i], false, COMP_HASHMAP, apply_sum_session);
        S.weights = (size_t)1 << 20;
        S.body = (size_t)1 << 18;
        if (session_run(&S)) return 1;
    }
    printf("L8 apply_basis: a sum past 2^32 at q in {65535, 65521}, 102090 digits at n = 40, k = 3\n");
    return 0;
}

/* --- Beyond the grid of 5.2: labels at k = 3 to 6, the rest of 0.3's range ------------------- */

static uint64_t arity_labels = 0, arity_runs = 0, arity_cmps = 0;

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
        /* cmp on neighbours, one digit each and then over a shared tail: a key's lowest field decides, which at r > 3 its top 32 bits do not hold. */
        for (uint32_t i = 0; i + 1 < count && i < 8; i++) {
            part_t A = part_alloc(level, 2), B = part_alloc(level, 2);
            A.x = P.x;
            B.x = P.x;
            part_add(&A, &P.set[i], 1);
            part_add(&B, &P.set[i + 1], 1);
            operand_t oa, ob;
            if (operand_of(S, &A, EVBDD_ONE, &oa) || operand_of(S, &B, EVBDD_ONE, &ob) || cmp_case(S, &oa, &ob)) return 1;
            if (i + 2 < count) {
                part_add(&A, &P.set[i + 2], 1);
                part_add(&B, &P.set[i + 2], 1);
                if (operand_of(S, &A, EVBDD_ONE, &oa) || operand_of(S, &B, EVBDD_ONE, &ob) || cmp_case(S, &oa, &ob)) return 1;
            }
            arity_cmps++;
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
                session_t S = session_of(grid[i].n, grid[i].k, qs[iq], x != 0, COMP_HASHMAP, arity_session);
                S.body = (size_t)1 << 19;
                if (session_run(&S)) {
                    fprintf(stderr, "session n = %u, k = %u, q = %u, X %s\n", grid[i].n, grid[i].k, qs[iq], x != 0 ? "on" : "off");
                    return 1;
                }
                sessions++;
                if (grid[i].n > largest) largest = grid[i].n;
            }
        }
    }
    test_assert(arity_cmps > 0);
    printf("L8 beyond the grid: %u sessions at k = 3 to 6, n up to %u: %" PRIu64 " random labels, %" PRIu64 " runs of neighbouring sets, cmp on %" PRIu64 " pairs of them\n",
           sessions, largest, arity_labels, arity_runs, arity_cmps);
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
        if (t % 4 == 1 && ops_round(S, &rng, 12)) return 1;
        FRAME_CLOSE(f);
    }
    return 0;
}

/* What the session's worker and worker 1 hand each other is marked for ThreadSanitizer (handoff_word). */
VOID_TASK_0(high_task)
{
    handoff_take();
    if (lace_get_worker()->worker == 1) high.rc = high_on_worker(high.S);
    handoff_give();
}

static int
high_session(const session_t *S)
{
    high.rc = 1;
    high.S = S;
    handoff_give();
    TOGETHER(high_task);
    handoff_take();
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
    printf("L8 past 32 bits: k = %u, tables of 2^%d, 2^%d and 2^%d buckets: largest body index %#" PRIx64 ", largest handle %#" PRIx64 ", %u marked cells walked\n",
           S->k, ctz_uint64(S->body), ctz_uint64(S->lim), ctz_uint64(S->stab), high.max_body, high.max_lim, walked);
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
    /* The largest of 0.3 is among them, all three tables at their exact limits. Without mmap the tables would be written out. Split at k = 0 has lookups of its own, which build's are not. */
    static const struct { int body, lim, stab; uint32_t k; } sizes[] = { { 33, 32, 14, 1 }, { 33, 32, 14, 0 }, { 40, 32, 40, 1 } };
    for (size_t i = 0; SYLVAN_USE_MMAP && i < sizeof(sizes) / sizeof(sizes[0]); i++) {
        session_t S = session_of(TEST_MAX_QUBITS, sizes[i].k, 8, true, COMP_HASHMAP, high_session);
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

/* --- The rule the runner takes for a float LIMDD -------------------------------------------- */

/*
 * The sessions here are on the absolute rule at NORM_LOW; the runner's float LIMDD is on the hybrid rule at a relative
 * 1e-12, no zero collapse, L2 (D49), where limdd_lim_float_tol_abs is 0 and the band is another. The rule can be chosen
 * once per process, before its first weight table, so a child of a process that has made no table runs these.
 */
static void
hybrid_body(const void *arg)
{
    (void)arg;
    sylvan_edge_weights_set_hybrid_tolerance(1e-12, 0.0);
    static const struct { uint32_t n, l0, k, q; bool x; int (*fn)(const session_t *); } runs[] = {
        { 5, 0, 0, 2, true, l3_session }, { 5, 0, 1, 3, true, l3_session }, { 5, 0, 2, 8, true, l3_session }, { 5, 0, 1, 6, false, l3_session },
        { 5, 0, 0, 2, true, l4_session }, { 5, 0, 1, 3, true, l4_session }, { 5, 0, 2, 8, true, l4_session }, { 5, 0, 1, 6, false, l4_session },
        { 3, 0, 0, 1, true, l5_session }, { 3, 0, 0, 3, true, l5_session }, { 3, 0, 0, 8, true, l5_session }, { 3, 0, 1, 6, true, l5_session },
        { 5, 0, 0, 2, true, session_checks }, { 8, 0, 1, 3, true, session_checks }, { 8, 0, 2, 8, true, session_checks },
        { 64, 0, 0, 8, true, session_checks }, { 64, 0, 1, 4, true, session_checks }, { 8, 0, 1, 6, false, session_checks },
#if LIMDD_PAULI_WORDS >= 2
        { 66, 61, 1, 3, true, l3_session }, { 66, 61, 2, 8, true, l4_session }, { 66, 0, 1, 3, true, session_checks },
#endif
    };
    uint32_t ran = 0;
    for (uint32_t c = 0; c < GLIMDD_BODY_CODECS; c++) {
        codec_use(c);
        for (size_t i = 0; i < sizeof(runs) / sizeof(runs[0]); i++) {
            /* session_checks is L8: `sparse`'s alone (design 1.5). */
            if (runs[i].fn == session_checks && !codec_is_sparse(c)) continue;
            session_t S = session_of(runs[i].n, runs[i].k, runs[i].q, runs[i].x, COMP_HASHMAP, runs[i].fn);
            S.mode = runs[i].l0;
            S.norm = NORM_L2;
            if (session_run(&S)) {
                fprintf(stderr, "on the hybrid rule: run %zu on codec %s\n", i, glimdd_body_codecs[c].name);
                _exit(5);
            }
            ran++;
        }
    }
    printf("On the hybrid rule at 1e-12 with L2, as the runner's float LIMDD: %u sessions of L3, L4, L5 and L8\n", ran);
    fflush(stdout);
}

static int
hybrid_rule(void)
{
    int st = 0;
    if (child_wait(hybrid_body, NULL, &st)) return 1;
    if (!WIFEXITED(st) || WEXITSTATUS(st) != 0 || child_said[0] != '\0') {
        fprintf(stderr, "on the hybrid rule: wait status %d, it said:\n%s\n", st, child_said);
        return 1;
    }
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
    handoff_take();
    test_assert(limdd_group == &limdd_group_pauli && LIMDD_LIM_IDENTITY == 0 && LIMDD_LIM_ZERO == 0);
    limdd_nodes_init(8, (size_t)1 << 14, (size_t)1 << 14, (size_t)1 << 14, (size_t)1 << 14);
    test_assert(limdd_group == &limdd_group_pauli && LIMDD_LIM_IDENTITY != 0 && LIMDD_LIM_ZERO != 0);
    test_assert(limdd_lim_weight(LIMDD_LIM_IDENTITY) == EVBDD_ONE);
    handoff_all();
    limdd_nodes_quit();
    test_assert(LIMDD_LIM_IDENTITY == 0 && LIMDD_LIM_ZERO == 0);
    handoff_all();
    handoff_give();
    return 0;
}

static int
pauli_session(void)
{
    lace_start(test_workers, 0);
    sylvan_start((size_t)1 << 14, 0, -1, COMP_HASHMAP, NORM_LOW);
    handoff_give();
    const int rc = RUN(pauli_task);
    handoff_take();
    sylvan_stop();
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
    /* Every entry of every codec's table is set, and init takes the codec it is told. What runs on each is in main. */
    const uint32_t before = test_codec;
    for (uint32_t c = 0; c < GLIMDD_BODY_CODECS; c++) {
        codec_use(c);
        const session_t S = session_of(8, 2, 8, true, QISQ2_MAP, table_check);
        if (session_run(&S)) return 1;
    }
    codec_use(before);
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
    /* What each does: another count of lookups of both kinds and of reads, so that one thread's numbers do not pass for the other's. */
    const uint32_t digits = me == 0 ? 3 : 5, reads = me == 0 ? 1 : 2, labels = me == 0 ? 2 : 4;
    if (round < 2) {
        /* Nothing yet of either, but for the two LIM lookups of init on the worker that ran it. */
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
        for (uint32_t i = 0; i < labels; i++) (void)glimdd_lim_scalar(EVBDD_MIN_ONE);
    }
    /* Then, and after the other's round. */
    test_assert(glimdd_count_lookups() == digits && glimdd_count_lim_lookups() == labels && glimdd_count_reads() == reads);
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
#if defined(TEST_ASAN) || defined(TEST_TSAN)
extern size_t __sanitizer_get_current_allocated_bytes(void);
#endif

/* The sanitizers' allocators keep their own count, which the zone's statistics do not see. */
static uint64_t
heap_in_use(void)
{
#if defined(TEST_ASAN) || defined(TEST_TSAN)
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

/* --- The collector's label entries by hand, as far as they go without a rehash ----------------- */

/* Mark, count, and end the session: without a rehash nothing can be interned after gc_clear. L7 collects whole. */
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

/* --- L6: the same labels on 8 workers at once ------------------------------------------------- */

/*
 * 8 workers build the same 10^4 random labels, and their products, quotients, inverses, splits and
 * scalar changes, from one list that the session's worker drew (design 5.2 L6). Twice, each in a
 * session of its own: in a tree of tasks, whose leaves wait for each other up to 5 s; and in a TOGETHER
 * task, every worker a leaf, all released by one barrier. A leaf that waits does not hand the tasks of
 * its deque to thieves, so the tree runs some leaves at once and others later, and Lace promises no
 * steal at all: how many ran at once there is printed and not asserted (D99). In TOGETHER every worker
 * runs a leaf, so each waits, with no bound, until all 8 have started: the first leaf to sample after its
 * wait then sees 8 at work, as no leaf finishes before its own first sample, and 8 is asserted.
 * Each leaf goes through the list from a starting point of its own, so that workers reach the same
 * cells at the same time, and counts how many leaves are at work as it goes; the most, in either
 * session, is printed. Every leaf must get the same handles; the session's worker then makes all of it
 * again, which must find every handle and make no cell; and the tables must hold what one worker makes
 * of the same list in a session of its own, so that no race made a cell twice. In three groups the
 * labels' scalars are 1, so that a result's scalar is a power of w_q that init made and no two weights
 * are multiplied: M2's interning alone. In the second, scalars r i^c with r in {1/2, 1, 2}, so that its
 * products and quotients multiply two weights on 8 workers at once, through Sylvan's operation cache;
 * every such value is exact in binary, so that one value is one word whichever worker computes it. The
 * cache is a seqlock, whose reads race with its writes by design, which ThreadSanitizer reports; the
 * TSan runs of the gate suppress exactly those (sylvan_cache.c).
 */
#define L6_LABELS 10000
#define L6_LEAVES 8
#define L6_HEIGHT 3
#define L6_RESULTS 7
#define L6_DIGITS 8

/* The sessions of a group: the tree, one worker alone, the barrier. */
enum { L6_TREE, L6_ONE, L6_TOGETHER, L6_MODES };

typedef struct {
    glimdd_xmask_t x;
    uint32_t level, nd, a, b, j;
    uint64_t key[L6_DIGITS];
    glimdd_dig_t dig[L6_DIGITS];
    EVBDD_WGT w;        /* the label's scalar */
} l6_spec_t;

static struct {
    l6_spec_t *spec;
    uint64_t *out;                      /* L6_LEAVES rows of L6_LABELS * L6_RESULTS */
    _Atomic(uint32_t) started, finished, overlap;
    _Atomic(bool) wait_all;             /* TOGETHER: each leaf waits for all, with no bound */
    _Atomic(uint64_t) go;
    _Atomic(uint32_t) done[L6_LEAVES];
} l6;

/* The body cells and LIM buckets of each session of a group, and the most leaves at work at once. */
static size_t l6_tables[L6_MODES][2];
static uint32_t l6_overlap[L6_MODES];

/* How many leaves are at work now, started and not finished, into the most seen; sequentially consistent, as 8 rests on it. */
static void
l6_sample(void)
{
    const uint32_t running = atomic_load(&l6.started) - atomic_load(&l6.finished);
    uint32_t seen = atomic_load_explicit(&l6.overlap, memory_order_relaxed);
    while (running > seen &&
           !atomic_compare_exchange_weak_explicit(&l6.overlap, &seen, running, memory_order_relaxed, memory_order_relaxed)) {
    }
}

/* The list's labels and results into out, from the label at start on, around. */
static void
l6_compute(uint64_t *out, uint32_t start)
{
    for (uint32_t s = 0; s < L6_LABELS; s++) {
        const uint32_t i = (start + s) % L6_LABELS;
        const l6_spec_t *P = &l6.spec[i];
        out[(size_t)i * L6_RESULTS] = glimdd_lim_make(&P->x, P->nd, P->key, P->dig, P->w);
        if (s % 1000 == 999) l6_sample();
    }
    for (uint32_t s = 0; s < L6_LABELS; s++) {
        const uint32_t i = (start + s) % L6_LABELS;
        const l6_spec_t *P = &l6.spec[i];
        uint64_t *o = out + (size_t)i * L6_RESULTS;
        const LIMDD_LIM l = o[0], a = out[(size_t)P->a * L6_RESULTS], b = out[(size_t)P->b * L6_RESULTS];
        o[1] = glimdd_lim_mul(l, a);
        o[2] = glimdd_lim_ldiv(l, b);
        o[3] = glimdd_lim_inverse(l);
        bool flip;
        LIMDD_LIM lo, hi;
        glimdd_lim_split(l, P->level, &flip, &lo, &hi);
        o[4] = lo | (uint64_t)flip << 63;
        o[5] = hi;
        o[6] = glimdd_lim_with_weight(l, glimdd_phase(P->j));
        if (s % 1000 == 999) l6_sample();
    }
}

static double
l6_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int
l6_leaf(uint32_t leaf)
{
    (void)atomic_load_explicit(&l6.go, memory_order_acquire);
    test_assert(glimdd_scratch_depth() == 0);
    atomic_fetch_add(&l6.started, 1);
    if (atomic_load_explicit(&l6.wait_all, memory_order_relaxed)) {
        while (atomic_load(&l6.started) < L6_LEAVES) sched_yield();
    } else {
        const double t0 = l6_now();
        while (atomic_load(&l6.started) < L6_LEAVES && l6_now() - t0 < 5.0) {
        }
    }
    /* How many leaves are at work: as this one starts, and every 1000 labels as it goes. */
    l6_sample();
    l6_compute(l6.out + (size_t)leaf * L6_LABELS * L6_RESULTS, leaf * (L6_LABELS / L6_LEAVES));
    test_assert(glimdd_scratch_depth() == 0);
    atomic_fetch_add(&l6.finished, 1);
    atomic_store_explicit(&l6.done[leaf], 1, memory_order_release);
    return 0;
}

TASK_2(int, l6_tree, uint32_t, height, uint32_t, leaf)
{
    if (height == 0) return l6_leaf(leaf);
    SPAWN(l6_tree, height - 1, 2 * leaf + 1);
    const int here = CALL(l6_tree, height - 1, 2 * leaf);
    const int there = SYNC(l6_tree);
    return here | there;
}

/* Every worker a leaf, all started at TOGETHER's barrier. */
VOID_TASK_0(l6_together_task)
{
    (void)l6_leaf((uint32_t)LACE_WORKER_ID);
}

static int
l6_session(const session_t *S)
{
    LACE_VARS;
    uint64_t rng = S->seed;
    l6.spec = (l6_spec_t *)calloc(L6_LABELS, sizeof(l6_spec_t));
    test_assert(l6.spec != NULL);
    for (uint32_t i = 0; i < L6_LABELS; i++) {
        l6_spec_t *P = &l6.spec[i];
        const glimdd_frame_t f = glimdd_scratch_open();
        P->level = (uint32_t)rnd_below(&rng, S->n);
        const part_t A = part_upto(S, &rng, P->level, L6_DIGITS);
        P->x = A.x;
        P->nd = A.nd;
        memcpy(P->key, A.key, (size_t)A.nd * sizeof(uint64_t));
        memcpy(P->dig, A.dig, (size_t)A.nd * sizeof(glimdd_dig_t));
        FRAME_CLOSE(f);
        P->a = (uint32_t)rnd_below(&rng, L6_LABELS);
        P->b = (uint32_t)rnd_below(&rng, L6_LABELS);
        P->j = (uint32_t)rnd_below(&rng, S->q);
        P->w = EVBDD_ONE;
        if (S->scalars) {
            /* r i^c, r in {1/2, 1, 2}: every product and quotient of these is exact in binary, so that equal values are equal words. */
            static const double r[3] = { 0.5, 1.0, 2.0 };
            const double m = r[rnd_below(&rng, 3)];
            const uint64_t c = rnd_below(&rng, 4);
            P->w = complex_lookup(c == 0 ? m : c == 2 ? -m : 0.0, c == 1 ? m : c == 3 ? -m : 0.0);
        }
    }
    const size_t row = (size_t)L6_LABELS * L6_RESULTS;
    size_t body, lim, stab;
    if (S->mode != L6_ONE) {
        test_assert(lace_workers() == L6_LEAVES);
        l6.out = (uint64_t *)calloc(L6_LEAVES * row, sizeof(uint64_t));
        test_assert(l6.out != NULL);
        atomic_store(&l6.started, 0);
        atomic_store(&l6.finished, 0);
        atomic_store(&l6.overlap, 0);
        atomic_store(&l6.wait_all, S->mode == L6_TOGETHER);
        for (uint32_t leaf = 0; leaf < L6_LEAVES; leaf++) atomic_store(&l6.done[leaf], 0);
        atomic_fetch_add_explicit(&l6.go, 1, memory_order_release);
        int bad = 0;
        if (S->mode == L6_TREE) bad = CALL(l6_tree, L6_HEIGHT, 0);
        else TOGETHER(l6_together_task);
        for (uint32_t leaf = 0; leaf < L6_LEAVES; leaf++) test_assert(atomic_load_explicit(&l6.done[leaf], memory_order_acquire) == 1);
        test_assert(bad == 0);
        l6_overlap[S->mode] = atomic_load(&l6.overlap);
        for (uint32_t leaf = 1; leaf < L6_LEAVES; leaf++) {
            for (size_t e = 0; e < row; e++) {
                if (l6.out[leaf * row + e] != l6.out[e]) {
                    fprintf(stderr, "L6: leaf %u has %" PRIu64 " where leaf 0 has %" PRIu64 ", label %zu, result %zu\n", leaf,
                            l6.out[leaf * row + e], l6.out[e], e / L6_RESULTS, e % L6_RESULTS);
                    return 1;
                }
            }
        }
        /* The tree's count is Lace's choice and only printed; TOGETHER's leaves all waited for each other. */
        if (S->mode == L6_TOGETHER) test_assert(atomic_load(&l6.overlap) == L6_LEAVES);
        glimdd_table_counts(&body, &lim, &stab);
        /* All of it again on this worker: every handle found, no cell made. */
        uint64_t *again = (uint64_t *)calloc(row, sizeof(uint64_t));
        test_assert(again != NULL);
        l6_compute(again, 0);
        test_assert(memcmp(again, l6.out, row * sizeof(uint64_t)) == 0);
        size_t b2, l2, s2;
        glimdd_table_counts(&b2, &l2, &s2);
        test_assert(b2 == body && l2 == lim && s2 == stab);
        free(again);
        free(l6.out);
        l6.out = NULL;
    } else {
        uint64_t *once = (uint64_t *)calloc(row, sizeof(uint64_t));
        test_assert(once != NULL);
        l6_compute(once, 0);
        free(once);
        glimdd_table_counts(&body, &lim, &stab);
    }
    test_assert(stab == 0);
    l6_tables[S->mode][0] = body;
    l6_tables[S->mode][1] = lim;
    free(l6.spec);
    l6.spec = NULL;
    return 0;
}

static int
l6_concurrency(void)
{
    /* The second group's labels have scalars of their own, so that its products multiply two weights. */
    static const struct { uint32_t n, k, q; bool x; int backend; bool scalars; } groups[] = {
        { 0, 0, 2, true, COMP_HASHMAP, false },         /* n: the width's widest, 64 or 66 */
        { 8, 1, 4, true, COMP_HASHMAP, true },
        { 8, 2, 3, false, COMP_HASHMAP, false },
        { 12, 1, 8, true, QISQ2_MAP, false },
    };
    const uint32_t wide = TEST_MAX_QUBITS >= 66 ? 66 : 64;
    for (size_t g = 0; g < sizeof(groups) / sizeof(groups[0]); g++) {
        const uint32_t n = groups[g].n == 0 ? wide : groups[g].n;
        for (uint32_t mode = 0; mode < L6_MODES; mode++) {
            session_t S = session_of(n, groups[g].k, groups[g].q, groups[g].x, groups[g].backend, l6_session);
            S.workers = mode == L6_ONE ? 1 : L6_LEAVES;
            S.mode = mode;
            S.scalars = groups[g].scalars;
            S.seed = test_seed ^ (UINT64_C(0x6c36) << 32 | g);
            S.body = (size_t)1 << 20;
            S.lim = (size_t)1 << 17;
            if (session_run(&S)) return 1;
        }
        for (uint32_t mode = 0; mode < L6_MODES; mode++) {
            if (l6_tables[mode][0] != l6_tables[L6_ONE][0] || l6_tables[mode][1] != l6_tables[L6_ONE][1]) {
                fprintf(stderr, "L6: on 8 workers (%s) %zu body cells and %zu LIM buckets, on 1 worker %zu and %zu\n",
                        mode == L6_TREE ? "a tree" : "a barrier", l6_tables[mode][0], l6_tables[mode][1], l6_tables[L6_ONE][0],
                        l6_tables[L6_ONE][1]);
                return 1;
            }
        }
        printf("L6 n = %u, k = %u, q = %u, %s, %s, %s: %u labels and %u results each on %u workers at once, equal handles in every "
               "leaf and again on one, and as many cells as on one worker alone: %zu body cells, %zu LIM buckets\n",
               n, groups[g].k, groups[g].q, groups[g].x ? "X" : "no X", backend_name(groups[g].backend),
               groups[g].scalars ? "scalars r i^c" : "scalars 1", L6_LABELS, L6_RESULTS - 1, L6_LEAVES, l6_tables[L6_TREE][0],
               l6_tables[L6_TREE][1]);
        printf("L6 leaves at work at once, at most: %u in the tree of tasks, %u released by one barrier\n", l6_overlap[L6_TREE],
               l6_overlap[L6_TOGETHER]);
    }
    return 0;
}

/* --- Design 4.5: no operation writes static storage ---------------------------------------------- */

/*
 * "No shared counter is written on a hot path" (design 4.5). ThreadSanitizer cannot see a counter that is an
 * atomic, and no result shows one, so this looks at the memory itself: every writable segment of the image
 * that holds the library, its statics and Sylvan's, Lace's and this program's with them, is copied before and
 * after a burst of operations on labels, and no word may differ. The burst runs on the session's one worker,
 * after the same operations ran once (lazy bindings, first uses): it repeats them, so that every lookup finds
 * its cell, and does as much on labels not made yet, so that lookups make cells and claim regions. The scalars
 * are powers of w_q, which init made, so that no weight is made (Sylvan's estimate of the weight table is a
 * static it adds to every 1000 new weights). That is more than 4.5 asks, as no static may change at all,
 * Sylvan's and Lace's included. Only on macOS, where the test walks its image's segments (mach-o); elsewhere
 * NOT RUN.
 */
#define STATICS_LABELS 2000

#if defined(__APPLE__)
#define STATICS_RANGES 16

typedef struct {
    const volatile uint64_t *at[STATICS_RANGES];
    size_t words[STATICS_RANGES];
    unsigned n;
    size_t total;
    intptr_t slide;
} statics_t;

/* The writable segments of the image that holds fn. */
static int
statics_find(const void *fn, statics_t *W)
{
    memset(W, 0, sizeof(*W));
    Dl_info info;
    test_assert(dladdr(fn, &info) != 0 && info.dli_fbase != NULL);
    const struct mach_header_64 *mh = (const struct mach_header_64 *)info.dli_fbase;
    test_assert(mh->magic == MH_MAGIC_64);
    bool found = false;
    for (uint32_t i = 0; i < _dyld_image_count() && !found; i++) {
        if ((const void *)_dyld_get_image_header(i) == (const void *)mh) {
            W->slide = _dyld_get_image_vmaddr_slide(i);
            found = true;
        }
    }
    test_assert(found);
    const uint8_t *lc = (const uint8_t *)(mh + 1);
    for (uint32_t c = 0; c < mh->ncmds; c++) {
        const struct load_command *L = (const struct load_command *)(const void *)lc;
        if (L->cmd == LC_SEGMENT_64) {
            const struct segment_command_64 *sg = (const struct segment_command_64 *)(const void *)lc;
            if ((sg->initprot & VM_PROT_WRITE) != 0 && sg->vmsize >= 8) {
                test_assert(W->n < STATICS_RANGES);
                W->at[W->n] = (const volatile uint64_t *)(uintptr_t)(sg->vmaddr + (uint64_t)W->slide);
                W->words[W->n] = (size_t)(sg->vmsize / 8);
                W->total += W->words[W->n];
                W->n++;
            }
        }
        lc += L->cmdsize;
    }
    test_assert(W->n > 0);
    return 0;
}

/* The copy and the comparison read every word as it is, sanitizers' redzones and other threads' data included. */
#if defined(__clang__)
#define STATICS_RAW __attribute__((no_sanitize("address", "thread", "undefined")))
#else
#define STATICS_RAW
#endif

static STATICS_RAW void
statics_copy(const statics_t *W, uint64_t *to)
{
    size_t o = 0;
    for (unsigned r = 0; r < W->n; r++)
        for (size_t k = 0; k < W->words[r]; k++) to[o++] = W->at[r][k];
}

/* The first word that differs from the copy, or NULL. */
static STATICS_RAW const volatile uint64_t *
statics_changed(const statics_t *W, const uint64_t *was, uint64_t *before, uint64_t *now)
{
    size_t o = 0;
    for (unsigned r = 0; r < W->n; r++) {
        for (size_t k = 0; k < W->words[r]; k++, o++) {
            const uint64_t v = W->at[r][k];
            if (v != was[o]) {
                *before = was[o];
                *now = v;
                return &W->at[r][k];
            }
        }
    }
    return NULL;
}

/* The burst: each label made, and every operation of the group on it, with another of the list where one takes two. */
static uint64_t
statics_ops(const session_t *S, const l6_spec_t *spec, uint32_t count, LIMDD_LIM *made)
{
    uint64_t sum = 0;
    for (uint32_t i = 0; i < count; i++) {
        const l6_spec_t *P = &spec[i];
        made[i] = glimdd_lim_make(&P->x, P->nd, P->key, P->dig, glimdd_phase(P->j));
    }
    for (uint32_t i = 0; i < count; i++) {
        const l6_spec_t *P = &spec[i];
        const LIMDD_LIM l = made[i], a = made[P->a % count], b = made[P->b % count];
        bool flip;
        LIMDD_LIM lo, hi;
        glimdd_lim_split(l, P->level, &flip, &lo, &hi);
        uint64_t bits[LIMDD_PAULI_WORDS];
        for (uint32_t w = 0; w < LIMDD_PAULI_WORDS; w++) bits[w] = (P->nd > 0 ? P->key[0] : 0) ^ (UINT64_C(0x9e3779b97f4a7c15) * (i + w + 1));
        sum += glimdd_lim_mul(l, a) + 3 * glimdd_lim_ldiv(l, b) + 5 * glimdd_lim_rdiv(l, b) + 7 * glimdd_lim_inverse(l);
        sum += 11 * lo + 13 * hi + (flip ? 1 : 0) + 17 * (uint64_t)(glimdd_lim_cmp(l, a) + 1);
        sum += 19 * (uint64_t)glimdd_lim_apply_basis(l, P->level, bits) + 23 * glimdd_lim_drop_low(l) + (glimdd_lim_is_high_shape(l) ? 29 : 0);
        sum += 31 * glimdd_lim_with_weight(l, glimdd_phase((P->j + 1) % S->q)) + 37 * glimdd_lim_weight(l);
        sum += 41 * glimdd_lim_scalar(glimdd_phase(P->j));
        if (P->level >= 1) sum += 43 * glimdd_lim_ctl_at(P->level - 1, l);
        if (S->x && P->level < S->n) sum += 47 * glimdd_lim_flip_at(P->level);
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_sparse_t D;
        glimdd_lim_decode(l, &D);
        glimdd_xmask_t x;
        glimdd_lim_xmask(l, &x);
        sum += 53 * D.n + x.w[0] + 59 * glimdd_body_nnz(glimdd_lim_body(l));
        glimdd_scratch_close(f);
    }
    return sum;
}

static int
statics_session(const session_t *S)
{
    uint64_t rng = S->seed;
    l6_spec_t *spec = (l6_spec_t *)calloc(2 * STATICS_LABELS, sizeof(l6_spec_t));
    LIMDD_LIM *made = (LIMDD_LIM *)calloc(STATICS_LABELS, sizeof(LIMDD_LIM));
    test_assert(spec != NULL && made != NULL);
    for (uint32_t i = 0; i < 2 * STATICS_LABELS; i++) {
        l6_spec_t *P = &spec[i];
        const glimdd_frame_t f = glimdd_scratch_open();
        P->level = (uint32_t)rnd_below(&rng, S->n);
        const part_t A = part_upto(S, &rng, P->level, L6_DIGITS);
        P->x = A.x;
        P->nd = A.nd;
        memcpy(P->key, A.key, (size_t)A.nd * sizeof(uint64_t));
        memcpy(P->dig, A.dig, (size_t)A.nd * sizeof(glimdd_dig_t));
        FRAME_CLOSE(f);
        P->a = (uint32_t)rnd_below(&rng, STATICS_LABELS);
        P->b = (uint32_t)rnd_below(&rng, STATICS_LABELS);
        P->j = (uint32_t)rnd_below(&rng, S->q);
    }
    /* Once, as a warm-up. */
    const uint64_t first = statics_ops(S, spec, STATICS_LABELS, made);
    test_assert(glimdd_scratch_depth() == 0);
    statics_t W;
    if (statics_find((const void *)glimdd_lim_make, &W)) return 1;
    uint64_t *was = (uint64_t *)calloc(W.total, sizeof(uint64_t));
    test_assert(was != NULL);
    const uint64_t weights = sylvan_edge_weights_count_entries();
    size_t b0, l0, s0;
    glimdd_table_counts(&b0, &l0, &s0);
    statics_copy(&W, was);
    const uint64_t again = statics_ops(S, spec, STATICS_LABELS, made);
    (void)statics_ops(S, spec + STATICS_LABELS, STATICS_LABELS, made);
    uint64_t before = 0, now = 0;
    const volatile uint64_t *at = statics_changed(&W, was, &before, &now);
    size_t b1, l1, s1;
    glimdd_table_counts(&b1, &l1, &s1);
    /* The burst made no weight, which would have moved Sylvan's own counter. */
    test_assert(sylvan_edge_weights_count_entries() == weights);
    if (at != NULL) {
        Dl_info info;
        const bool named = dladdr((const void *)(uintptr_t)at, &info) != 0 && info.dli_sname != NULL;
        fprintf(stderr, "statics: operations on labels wrote static storage at %p, image address 0x%" PRIx64 " (%s%s), 0x%016" PRIx64
                        " where it held 0x%016" PRIx64 "\n", (const void *)(uintptr_t)at, (uint64_t)((uintptr_t)at - (uintptr_t)W.slide),
                named ? "after " : "", named ? info.dli_sname : "no symbol", now, before);
        return 1;
    }
    test_assert(again == first && glimdd_scratch_depth() == 0);
    /* The new labels made cells. */
    test_assert(b1 > b0 && l1 > l0);
    printf("Statics, n = %u, k = %u, q = %u, %s, %s: %u labels again and %u new, made and through every operation on one worker: "
           "no word of the image's %zu writable ones changed (%zu body cells and %zu LIM buckets made)\n", S->n, S->k, S->q,
           S->x ? "X" : "no X", backend_name(S->backend), STATICS_LABELS, STATICS_LABELS, W.total, b1 - b0, l1 - l0);
    free(was);
    free(spec);
    free(made);
    return 0;
}
#endif

static int
statics_watch(void)
{
#if defined(__APPLE__)
    static const struct { uint32_t n, k, q; bool x; int backend; } groups[] = {
        { 0, 1, 4, true, COMP_HASHMAP },        /* n: the width's widest, 64 or 66 */
        { 12, 1, 8, true, QISQ2_MAP },
    };
    const uint32_t wide = TEST_MAX_QUBITS >= 66 ? 66 : 64;
    for (size_t g = 0; g < sizeof(groups) / sizeof(groups[0]); g++) {
        session_t S = session_of(groups[g].n == 0 ? wide : groups[g].n, groups[g].k, groups[g].q, groups[g].x, groups[g].backend,
                                 statics_session);
        S.workers = 1;
        S.seed = test_seed ^ (UINT64_C(0x7374) << 32 | g);
        S.body = (size_t)1 << 18;
        S.lim = (size_t)1 << 16;
        if (session_run(&S)) return 1;
    }
#else
    printf("Statics: the image's writable segments NOT RUN on this system (macOS only)\n");
#endif
    return 0;
}

/* --- L7: a collection, with a remap of the weights ---------------------------------------------- */

/*
 * The trigger of design 4.3, written out here from M1's rule (qsylvan_limdd_gc.h): a table more than
 * three quarters full, and a quarter of what the last collection freed, down to its floor, used up again.
 */
static bool
own_wants(size_t count, size_t size, uint64_t floor)
{
    return count > size - size / 4 && count > floor + (size - floor) / 4;
}

/* gc_wanted against the trigger on the three tables' counts and the floors the test expects. */
static int
wanted_is(const limdd_group_t *g, const uint64_t floor[3], bool *wants)
{
    size_t c[3];
    glimdd_table_counts(&c[0], &c[1], &c[2]);
    const size_t size[3] = { llmsset_get_size(glimdd_session.body), llmsset_get_size(glimdd_session.lim),
                             llmsset_get_size(glimdd_session.stab) };
    bool want = false;
    for (int t = 0; t < 3; t++) want = want || own_wants(c[t], size[t], floor[t]);
    const bool got = g->gc_wanted();
    if (got != want) {
        fprintf(stderr, "gc_wanted says %d at %zu, %zu and %zu of %zu, %zu and %zu buckets with floors %" PRIu64 ", %" PRIu64
                        " and %" PRIu64 "\n", got, c[0], c[1], c[2], size[0], size[1], size[2], floor[0], floor[1], floor[2]);
        return 1;
    }
    *wants = want;
    return 0;
}

/* The floors the library holds must be the test's. */
static int
floors_are(const uint64_t floor[3])
{
    uint64_t f[3];
    glimdd_gc_floor_values(&f[0], &f[1], &f[2]);
    if (f[0] != floor[0] || f[1] != floor[1] || f[2] != floor[2]) {
        fprintf(stderr, "floors %" PRIu64 ", %" PRIu64 ", %" PRIu64 " where %" PRIu64 ", %" PRIu64 ", %" PRIu64 " are due\n", f[0],
                f[1], f[2], floor[0], floor[1], floor[2]);
        return 1;
    }
    return 0;
}

#define L7_KEPT 40
#define L7_GONE 40
#define L7_DIGITS 8
#define L7_WANTED_MAX 4096

/* The protected edges: the collector reads them through their addresses, until the session unprotects them. */
static LIMDD l7_edges[L7_KEPT + 2];
static LIMDD l7_wanted_edges[L7_WANTED_MAX];

/* The omega indices that the four sessions' remaps moved, over all of them. */
static uint32_t l7_omega_moved;

typedef struct {
    LIMDD_LIM l;
    uint64_t body;
    glimdd_xmask_t x;
    uint32_t nd;
    uint64_t key[L7_DIGITS + 1];
    glimdd_dig_t dig[L7_DIGITS + 1];
    complex_t w;
    EVBDD_WGT widx;     /* the weight's index before the collection */
} l7_label_t;

/* A weight of its own: a new one in the table almost always. */
static EVBDD_WGT
l7_weight(const session_t *S, uint64_t *rng)
{
    if (S->backend == QISQ2_MAP) {
        const int64_t a = (int64_t)rnd_below(rng, 2001) - 1000, c = (int64_t)rnd_below(rng, 2001) - 1000;
        return qisq2_lookup(a, 1 + (int64_t)rnd_below(rng, 97), 0, 1, c, 1 + (int64_t)rnd_below(rng, 89), 0, 1);
    }
    const double r = (double)rnd_below(rng, UINT64_C(1) << 40) / (double)(UINT64_C(1) << 40) - 0.5;
    const double i = (double)rnd_below(rng, UINT64_C(1) << 40) / (double)(UINT64_C(1) << 40) - 0.5;
    return complex_lookup(r, i);
}

/*
 * A weight that is new to the table, one entry more, so that what the remap keeps can be counted: no two kept
 * labels' weights are one entry, and none is init's or the omega table's.
 */
static EVBDD_WGT
l7_new_weight(const session_t *S, uint64_t *rng)
{
    for (uint32_t tries = 0;; tries++) {
        test_assert(tries < 64);
        const uint64_t before = sylvan_edge_weights_count_entries();
        const EVBDD_WGT w = l7_weight(S, rng);
        if (sylvan_edge_weights_count_entries() == before + 1) return w;
    }
}

static LIMDD_LIM
l7_make(l7_label_t *L, const glimdd_xmask_t *x, uint32_t nd, const uint64_t *key, const glimdd_dig_t *dig, EVBDD_WGT w)
{
    L->x = *x;
    L->nd = nd;
    memcpy(L->key, key, (size_t)nd * sizeof(uint64_t));
    memcpy(L->dig, dig, (size_t)nd * sizeof(glimdd_dig_t));
    L->l = glimdd_lim_make(x, nd, key, dig, w);
    L->body = glimdd_lim_body(L->l);
    L->widx = glimdd_lim_weight(L->l);
    L->w = weight_as_complex(L->widx);
    return L->l;
}

/* The cells of a body, into a map over the body table. */
static void
l7_cells(uint64_t body, uint8_t *map)
{
    uint64_t w0, w1;
    for (uint64_t i = body; i != 0; i = w1 & GLIMDD_INDEX_MASK) {
        glimdd_body_cell(i, &w0, &w1);
        map[i] = 1;
    }
}

static int
l7_session(const session_t *S)
{
    LACE_VARS;
    const limdd_group_t *const g = limdd_group;
    test_assert(g == &counted_group);
    uint64_t rng = S->seed;
    const llmsset_t body = glimdd_session.body;
    const size_t bsize = llmsset_get_size(body);
    /* What a new weight table holds before any label's weight goes in: init's entries and the omega table's. */
    const uint64_t base_entries = sylvan_edge_weights_count_entries();
    /* The shared digit list adds one kept label and two lost ones. */
    l7_label_t *K = (l7_label_t *)calloc(L7_KEPT + 1, sizeof(l7_label_t)), *G = (l7_label_t *)calloc(L7_GONE + 2, sizeof(l7_label_t));
    uint8_t *keep = (uint8_t *)calloc(bsize, 1), *gone = (uint8_t *)calloc(bsize, 1);
    test_assert(K != NULL && G != NULL && keep != NULL && gone != NULL);

    /*
     * Labels to keep and labels to lose, at random levels, kept or lost by a coin: LIM buckets are handed out in
     * order, so the kept ones lie in buckets of every residue mod 4, not of every other one. Each has a weight of its
     * own, the kept ones new to the table.
     */
    uint32_t nk = 0, ng = 0;
    for (uint32_t i = 0; i < L7_KEPT + L7_GONE; i++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        const uint32_t level = (uint32_t)rnd_below(&rng, S->n);
        const part_t P = part_upto(S, &rng, level, L7_DIGITS);
        const bool kept = ng == L7_GONE || (nk < L7_KEPT && rnd_below(&rng, 2) == 0);
        l7_label_t *L = kept ? &K[nk++] : &G[ng++];
        (void)l7_make(L, &P.x, P.nd, P.key, P.dig, kept ? l7_new_weight(S, &rng) : l7_weight(S, &rng));
        FRAME_CLOSE(f);
    }
    test_assert(nk == L7_KEPT && ng == L7_GONE);
    /* One digit list under two X-parts, the kept one in both words where the width has two, and with none. */
    uint32_t shared = 0;
    if (S->x && S->q >= 2 && S->n >= 2) {
        glimdd_xmask_t xk, xg, x0;
        memset(&xk, 0, sizeof(xk));
        memset(&xg, 0, sizeof(xg));
        memset(&x0, 0, sizeof(x0));
        glimdd_xmask_flip(&xk, 0);
        glimdd_xmask_flip(&xg, 1);
#if LIMDD_PAULI_WORDS >= 2
        if (S->n > 64) {
            glimdd_xmask_flip(&xk, 65);
            glimdd_xmask_flip(&xg, 64);
        }
#endif
        uint64_t key[2];
        glimdd_dig_t dig[2] = { 1, (glimdd_dig_t)(S->q - 1) };
        const glimdd_set_t a = set_first(0, 1), b = set_first(S->n - 1, 1);
        key[0] = glimdd_set_skey(&a);
        key[1] = glimdd_set_skey(&b);
        (void)l7_make(&K[nk++], &xk, 2, key, dig, l7_new_weight(S, &rng));
        (void)l7_make(&G[ng++], &xg, 2, key, dig, l7_weight(S, &rng));
        (void)l7_make(&G[ng++], &x0, 2, key, dig, EVBDD_ONE);
        shared = 1;
    }
    for (uint32_t i = 0; i < nk; i++) l7_cells(K[i].body, keep);
    for (uint32_t i = 0; i < ng; i++) l7_cells(G[i].body, gone);
    size_t nkeep = 0, ngone = 0, gone_x = 0;
    for (size_t i = 0; i < bsize; i++) {
        nkeep += keep[i];
        if (gone[i] && !keep[i]) {
            uint64_t w0, w1;
            glimdd_body_cell(i, &w0, &w1);
            ngone++;
            gone_x += (w1 >> 63) != 0;
        }
    }
    /*
     * The digit list stays under the kept X-part alone, and only the lost labels go: the other X-part's cells,
     * and the bucket of the diagonal label whose body is that digit list.
     */
    if (shared) {
        const uint64_t head = G[ng - 1].body;
        test_assert(head != 0 && keep[head] && gone[head]);
        test_assert(glimdd_body_digit_head(K[nk - 1].body) == head && glimdd_body_digit_head(G[ng - 2].body) == head);
        test_assert(!keep[G[ng - 2].body]);
    }
    /* The kept labels are all distinct, and none is lost as well. */
    for (uint32_t i = 0; i < nk; i++) {
        for (uint32_t j = 0; j < i; j++) test_assert(K[i].l != K[j].l);
        for (uint32_t j = 0; j < ng; j++) test_assert(K[i].l != G[j].l);
    }
    /* Their LIM buckets have every residue mod 4: a remap that skipped some marked buckets would show. */
    uint32_t residues = 0;
    for (uint32_t i = 0; i < nk; i++) residues |= UINT32_C(1) << (K[i].l % 4);
    test_assert(residues == 0xf);

    /* The weight table past half full, so that the collector remaps it (gc.c:396-397); it may grow, so the remap doubles it. */
    const uint64_t wsize = sylvan_get_edge_weight_table_size();
    test_assert(S->weights_max >= 2 * wsize);
    uint32_t fills = 0;
    while (wgt_table_entries_estimate() <= wsize / 2) {
        (void)l7_weight(S, &rng);
        fills++;
        test_assert(fills < wsize);
    }

    /* What must hold of the omega table after the remap: the values of all 2q powers, and which are absent. */
    const uint32_t q = S->q, q2 = 2 * S->q;
    complex_t *phase = (complex_t *)calloc(q, sizeof(complex_t)), *omega = (complex_t *)calloc(q2, sizeof(complex_t));
    EVBDD_WGT *omega_was = (EVBDD_WGT *)calloc(q2, sizeof(EVBDD_WGT));
    bool *absent = (bool *)calloc(q2, sizeof(bool));
    test_assert(phase != NULL && omega != NULL && omega_was != NULL && absent != NULL);
    for (uint32_t j = 0; j < q; j++) phase[j] = weight_as_complex(glimdd_phase(j));
    for (uint32_t j = 0; j < q2; j++) {
        omega_was[j] = glimdd_omega2q_entry(j);
        absent[j] = omega_was[j] == EVBDD_ZERO;
        if (!absent[j]) omega[j] = weight_as_complex(omega_was[j]);
    }

    /* Nothing writes a floor between collections: not operations, not gc_wanted. */
    uint64_t floor[3] = { 0, 0, 0 };
    bool wants;
    if (wanted_is(g, floor, &wants) || floors_are(floor)) return 1;
    test_assert(!wants);

    for (uint32_t i = 0; i < nk; i++) {
        l7_edges[i] = limdd_bundle(K[i].l, LIMDD_TERMINAL);
        limdd_protect(&l7_edges[i]);
    }
    uint64_t before[GC_ENTRIES];
    for (int e = 0; e < GC_ENTRIES; e++) before[e] = gc_count(e);
    handoff_all();
    CALL(limdd_gc);
    handoff_all();

    if (getenv("LIMDD_NO_WGT_GC") != NULL) {
        fprintf(stderr, "L7: LIMDD_NO_WGT_GC is set, so the collector does not remap the weights, which L7 must see\n");
        return 1;
    }
    /* One collection, with a remap, which marked the kept labels and IDENTITY and ZERO. */
    test_assert(gc_count(GC_CLEAR) - before[GC_CLEAR] == 1 && gc_count(GC_SWEEP) - before[GC_SWEEP] == 1);
    test_assert(gc_count(GC_REMAP) - before[GC_REMAP] == 1 && gc_count(GC_REHASH) - before[GC_REHASH] == 1);
    test_assert(gc_count(GC_FLOORS) - before[GC_FLOORS] == 1 && gc_count(GC_MARK_STAB) == before[GC_MARK_STAB]);
    test_assert(gc_count(GC_MARK_LIM) - before[GC_MARK_LIM] == (uint64_t)nk + 2);
    test_assert(gc_count(GC_WANTED) == before[GC_WANTED]);

    /* What was kept, cell by cell, and the floors that the collection left. */
    size_t b, l, s;
    glimdd_table_counts(&b, &l, &s);
    test_assert(b == nkeep && l == 2 + (size_t)nk && s == 0);
    for (size_t i = 2; i < bsize; i++) {
        if (keep[i]) test_assert(llmsset_is_marked(body, i));
        if (gone[i] && !keep[i]) test_assert(!llmsset_is_marked(body, i));
    }
    floor[0] = b;
    floor[1] = l;
    floor[2] = s;
    if (floors_are(floor)) return 1;

    /*
     * The weights. The remap made a table of twice the size, where a weight hashes elsewhere, so it gave many of
     * them new indices: the omega table holds the same values and absences, at the indices the new table gave
     * them, and phase(j) the same values. The new table holds init's entries, the omega table's and the kept
     * labels' weights, one entry each, and nothing more: no swept label's weight came along (IDENTITY's 1 and
     * ZERO's 0 are init's).
     */
    test_assert(sylvan_get_edge_weight_table_size() == 2 * wsize && wgt_table_entries_estimate() <= wsize);
    const uint64_t entries = sylvan_edge_weights_count_entries();
    if (entries != base_entries + nk) {
        fprintf(stderr, "L7: the weight table holds %" PRIu64 " entries after the remap, where init's and the omega table's %" PRIu64
                        " and the %u kept labels' are due\n", entries, base_entries, nk);
        return 1;
    }
    uint32_t omega_moved = 0, kept_moved = 0;
    for (uint32_t j = 0; j < q2; j++) {
        const EVBDD_WGT w = glimdd_omega2q_entry(j);
        test_assert((w == EVBDD_ZERO) == absent[j]);
        if (absent[j]) continue;
        const complex_t c = weight_as_complex(w);
        if (c.r != omega[j].r || c.i != omega[j].i) {
            fprintf(stderr, "L7: w_2q^%u is %.17g%+.17gi after the remap, was %.17g%+.17gi\n", j, c.r, c.i, omega[j].r, omega[j].i);
            return 1;
        }
        omega_moved += w != omega_was[j];
    }
    for (uint32_t j = 0; j < q; j++) {
        const complex_t c = weight_as_complex(glimdd_phase(j));
        test_assert(c.r == phase[j].r && c.i == phase[j].i);
    }
    for (uint32_t i = 0; i < nk; i++) kept_moved += glimdd_lim_weight(K[i].l) != K[i].widx;
    /* So the values above were read at new indices: the remap stored them. */
    test_assert(kept_moved > 0);
    l7_omega_moved += omega_moved;
    test_assert(glimdd_lim_weight(LIMDD_LIM_IDENTITY) == EVBDD_ONE && glimdd_lim_weight(LIMDD_LIM_ZERO) == EVBDD_ZERO);
    test_assert(glimdd_lim_scalar(EVBDD_ONE) == LIMDD_LIM_IDENTITY);
    test_assert(glimdd_lim_with_weight(K[0].l, EVBDD_ZERO) == LIMDD_LIM_ZERO);

    /* Each kept label in place, and its content made again is the same handle, with no new cell. */
    for (uint32_t i = 0; i < nk; i++) {
        const l7_label_t *L = &K[i];
        test_assert(glimdd_lim_body(L->l) == L->body);
        const complex_t c = weight_as_complex(glimdd_lim_weight(L->l));
        test_assert(c.r == L->w.r && c.i == L->w.i);
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_sparse_t D;
        glimdd_lim_decode(L->l, &D);
        test_assert(glimdd_xmask_cmp(&D.x, &L->x) == 0 && D.n == L->nd);
        uint64_t *key = (uint64_t *)glimdd_scratch_alloc(((size_t)L->nd + 1) * sizeof(uint64_t));
        glimdd_dig_t *dig = dig_alloc(L->nd + 1);
        memcpy(key, L->key, (size_t)L->nd * sizeof(uint64_t));
        memcpy(dig, L->dig, (size_t)L->nd * sizeof(glimdd_dig_t));
        glimdd_digits_sort(L->nd, key, dig);
        for (uint32_t e = 0; e < L->nd; e++) test_assert(D.key[e] == key[e] && D.dig[e] == dig[e]);
        test_assert(glimdd_lim_make(&L->x, L->nd, L->key, L->dig, glimdd_lim_weight(L->l)) == L->l);
        FRAME_CLOSE(f);
    }
    size_t b2, l2, s2;
    glimdd_table_counts(&b2, &l2, &s2);
    test_assert(b2 == b && l2 == l && s2 == s);

    /*
     * The session goes on: the lost labels' content makes labels again, in buckets that are in use, as the
     * rehash left no entry that leads to a swept one; and no floor moved.
     */
    for (uint32_t i = 0; i < ng; i++) {
        const l7_label_t *L = &G[i];
        const LIMDD_LIM r = glimdd_lim_make(&L->x, L->nd, L->key, L->dig, EVBDD_ONE);
        test_assert(llmsset_is_marked(glimdd_session.lim, r));
        uint64_t w0, w1;
        for (uint64_t c = glimdd_lim_body(r); c != 0; c = w1 & GLIMDD_INDEX_MASK) {
            test_assert(llmsset_is_marked(body, c));
            glimdd_body_cell(c, &w0, &w1);
        }
        const glimdd_frame_t f = glimdd_scratch_open();
        glimdd_sparse_t D;
        glimdd_lim_decode(r, &D);
        test_assert(glimdd_xmask_cmp(&D.x, &L->x) == 0 && D.n == L->nd);
        FRAME_CLOSE(f);
    }
    if (wanted_is(g, floor, &wants) || floors_are(floor)) return 1;
    test_assert(!wants);

    for (uint32_t i = 0; i < nk; i++) limdd_unprotect(&l7_edges[i]);
    printf("L7 n = %u, k = %u, q = %u, %s, %s: kept %u labels%s and %zu body cells, swept %u labels and %zu cells (%zu X cells); "
           "%u weights filled the table past half, the remap kept the scalars and phase(j)\n",
           S->n, S->k, S->q, S->x ? "X" : "no X", backend_name(S->backend), nk, shared ? " (a digit list shared with a lost one)" : "",
           nkeep, ng, ngone, gone_x, fills);
    printf("L7 the remap into a table of %" PRIu64 " weights: %" PRIu64 " entries, init's and the omega table's %" PRIu64 " and the %u kept "
           "labels'; new indices for %u of %u omega powers and %u of %u kept weights, the values the same\n",
           2 * wsize, entries, base_entries, nk, omega_moved, q2, kept_moved, nk);
    gc_counts_print("L7");
    free(phase);
    free(omega);
    free(omega_was);
    free(absent);
    free(K);
    free(G);
    free(keep);
    free(gone);
    return 0;
}

/*
 * gc_wanted against the trigger at every step (design 4.3): a table filled one label at a time until it
 * wants a collection; then a collection that keeps every label, after which the floor holds it back past
 * three quarters until a quarter of the rest is used up again. Mode 0 fills the body table (a digit of its
 * own per label), mode 1 the LIM table (one body, a weight of its own per label). The floors stay put
 * between collections, and after one they are what it left.
 */
static int
l7_wanted_session(const session_t *S)
{
    LACE_VARS;
    const limdd_group_t *const g = limdd_group;
    uint64_t rng = S->seed;
    uint64_t floor[3] = { 0, 0, 0 };
    uint32_t made = 0, steps = 0, kept = 0;
    const uint32_t M = glimdd_level_M(0);
    glimdd_xmask_t x0;
    memset(&x0, 0, sizeof(x0));
    LIMDD_LIM base = 0;
    if (S->mode == 1) {
        const glimdd_set_t a = set_first(0, 1);
        const uint64_t key = glimdd_set_skey(&a);
        const glimdd_dig_t one = 1;
        base = glimdd_lim_make(&x0, 1, &key, &one, EVBDD_ONE);
        l7_wanted_edges[made++] = limdd_bundle(base, LIMDD_TERMINAL);
    }
    bool wants = false;
    for (int round = 0; round < 2; round++) {
        if (wanted_is(g, floor, &wants) || floors_are(floor)) return 1;
        test_assert(!wants);
        while (!wants) {
            test_assert(made < L7_WANTED_MAX);
            LIMDD_LIM l;
            if (S->mode == 0) {
                /* Column made % M with a digit of made / M + 1: a body of one cell each. */
                glimdd_set_t a;
                glimdd_col_set(0, made % M, &a);
                const uint64_t key = glimdd_set_skey(&a);
                const glimdd_dig_t d = (glimdd_dig_t)(made / M + 1);
                test_assert(d < S->q);
                l = glimdd_lim_make(&x0, 1, &key, &d, EVBDD_ONE);
            } else {
                l = glimdd_lim_with_weight(base, l7_weight(S, &rng));
            }
            l7_wanted_edges[made++] = limdd_bundle(l, LIMDD_TERMINAL);
            if (wanted_is(g, floor, &wants)) return 1;
            steps++;
        }
        if (floors_are(floor)) return 1;
        /* Keep every label made, so that the floor is past three quarters. */
        if (round == 0) {
            kept = made;
            for (uint32_t i = 0; i < kept; i++) limdd_protect(&l7_wanted_edges[i]);
            handoff_all();
            CALL(limdd_gc);
            handoff_all();
            size_t c[3];
            glimdd_table_counts(&c[0], &c[1], &c[2]);
            floor[0] = c[0];
            floor[1] = c[1];
            floor[2] = c[2];
            if (floors_are(floor)) return 1;
            const size_t size = S->mode == 0 ? llmsset_get_size(glimdd_session.body) : llmsset_get_size(glimdd_session.lim);
            test_assert(floor[S->mode] > size - size / 4);
        }
    }
    for (uint32_t i = 0; i < kept; i++) limdd_unprotect(&l7_wanted_edges[i]);
    printf("L7 gc_wanted, the %s table: the trigger at each of %u steps, %u labels, a collection that kept the first %u and "
           "left the floor at %" PRIu64 "\n", S->mode == 0 ? "body" : "LIM", steps, made, kept, floor[S->mode]);
    gc_counts_print("L7 gc_wanted");
    return 0;
}

/*
 * The floor's share of gc_wanted's bound (limdd_gc_occupancy: what the last collection kept, plus 512 for each
 * region claimed since; design 4.3). Above, one worker fills the table, and after a collection it passes every
 * full region on its way to room and claims it, so that 512 per region bounds the table without the floor. Here
 * all 8 workers fill the table at once, each three quarters of a region of its own (llmsset starts worker w at
 * region w of the 8 that 4096 buckets have), and a collection keeps it all: every region then holds kept buckets
 * and has room, and one worker reaches the trigger having claimed a few regions, where 512 per region alone would
 * say under three quarters. Mode 0 fills the LIM table, mode 1 the body table; a label of one digit is one cell
 * and one bucket. Always on 8 workers.
 */
#define L7_PAR_WORKERS 8
#define L7_PAR_EACH 384

/* The i-th label of one digit: column i % M of level 0, digit i / M + 1. */
static LIMDD_LIM
l7_one_digit(uint32_t i)
{
    const uint32_t M = glimdd_level_M(0);
    glimdd_xmask_t x0;
    memset(&x0, 0, sizeof(x0));
    glimdd_set_t a;
    glimdd_col_set(0, i % M, &a);
    const uint64_t key = glimdd_set_skey(&a);
    const glimdd_dig_t d = (glimdd_dig_t)(i / M + 1);
    return glimdd_lim_make(&x0, 1, &key, &d, EVBDD_ONE);
}

VOID_TASK_0(l7_par_fill_task)
{
    handoff_take();
    const uint32_t w = (uint32_t)LACE_WORKER_ID;
    for (uint32_t t = 0; t < L7_PAR_EACH; t++) {
        const uint32_t i = w + L7_PAR_WORKERS * t;
        l7_wanted_edges[i] = limdd_bundle(l7_one_digit(i), LIMDD_TERMINAL);
    }
    handoff_give();
}

static int
l7_wanted_par_session(const session_t *S)
{
    LACE_VARS;
    const limdd_group_t *const g = limdd_group;
    test_assert(lace_workers() == L7_PAR_WORKERS);
    const llmsset_t table = S->mode == 0 ? glimdd_session.lim : glimdd_session.body;
    const size_t size = llmsset_get_size(table);
    test_assert(size == 512 * L7_PAR_WORKERS && S->q >= 3);
    uint32_t made = L7_PAR_WORKERS * L7_PAR_EACH;
    test_assert(made + 512 < L7_WANTED_MAX && made + 512 < (S->q - 1) * glimdd_level_M(0));

    handoff_give();
    TOGETHER(l7_par_fill_task);
    handoff_take();
    /* Each worker in a region of its own. */
    test_assert(llmsset_count_regions(table) == L7_PAR_WORKERS);
    const uint32_t kept = made;
    for (uint32_t i = 0; i < kept; i++) limdd_protect(&l7_wanted_edges[i]);
    handoff_all();
    CALL(limdd_gc);
    handoff_all();
    size_t c[3];
    glimdd_table_counts(&c[0], &c[1], &c[2]);
    const uint64_t floor[3] = { c[0], c[1], c[2] };
    if (floors_are(floor)) return 1;
    /* It kept every label: a cell each, and a bucket each beside IDENTITY's and ZERO's. */
    test_assert(S->mode == 0 ? c[1] == (size_t)kept + 2 : c[0] == (size_t)kept);

    bool wants;
    if (wanted_is(g, floor, &wants)) return 1;
    test_assert(!wants);
    uint32_t steps = 0;
    while (!wants) {
        test_assert(made < L7_WANTED_MAX);
        l7_wanted_edges[made] = limdd_bundle(l7_one_digit(made), LIMDD_TERMINAL);
        made++;
        steps++;
        if (wanted_is(g, floor, &wants)) return 1;
    }
    /* Where the trigger came, the regions claimed since the collection, at 512 each, are under three quarters: the floor told. */
    const size_t regions = llmsset_count_regions(table);
    test_assert(512 * regions <= size - size / 4);
    for (uint32_t i = 0; i < kept; i++) limdd_unprotect(&l7_wanted_edges[i]);
    printf("L7 gc_wanted, the %s table filled by %u workers at once, %u each, all kept: the trigger at each of %u steps of one worker "
           "after it, with the floor at %" PRIu64 "; there %zu regions claimed since, %zu buckets at 512 each\n",
           S->mode == 0 ? "LIM" : "body", L7_PAR_WORKERS, L7_PAR_EACH, steps, floor[S->mode == 0 ? 1 : 0], regions, 512 * regions);
    return 0;
}

/*
 * P10: gc_mark_lim runs on all marking workers at once. A collection marks from the protected edges, which one
 * worker takes here, so this calls the entry as the collector does, by hand: after gc_clear all 8 workers at once
 * (TOGETHER starts them at a barrier) mark labels of their own, every 8th of a list made in order, so that the
 * words of both bitmaps hold bits of every worker; X-parts of their own over digit lists they share, so that
 * they meet in the lists; then every worker marks the diagonal labels whose bodies those lists are, which it
 * finds marked. The marks must be exactly what the labels reach, round after round: a mark that is no atomic
 * read-modify-write loses other workers' bits. Nothing is looked up between the rounds and the session's end, as
 * the hashes still lead to buckets that a round left unmarked.
 */
#define L7_MARK_LISTS 256
#define L7_MARK_X 15
#define L7_MARK_ROUNDS 32

static LIMDD_LIM *l7_mark_labels;   /* L7_MARK_LISTS rows of 1 + L7_MARK_X: the diagonal label, then X-parts over it */

VOID_TASK_0(l7_mark_task)
{
    handoff_take();
    const uint32_t w = (uint32_t)LACE_WORKER_ID, n = lace_workers();
    const uint32_t row = 1 + L7_MARK_X, total = L7_MARK_LISTS * row;
    for (uint32_t i = w; i < total; i += n) limdd_group->gc_mark_lim(l7_mark_labels[i]);
    for (uint32_t s = 0; s < L7_MARK_LISTS; s++) limdd_group->gc_mark_lim(l7_mark_labels[((s + w * L7_MARK_LISTS / n) % L7_MARK_LISTS) * row]);
    handoff_give();
}

static int
l7_marks_session(const session_t *S)
{
    LACE_VARS;
    const limdd_group_t *const g = limdd_group;
    test_assert(lace_workers() == L7_PAR_WORKERS && S->x && S->q >= 2);
    uint64_t rng = S->seed;
    const uint32_t row = 1 + L7_MARK_X, total = L7_MARK_LISTS * row;
    l7_mark_labels = (LIMDD_LIM *)calloc(total, sizeof(LIMDD_LIM));
    test_assert(l7_mark_labels != NULL);
    for (uint32_t s = 0; s < L7_MARK_LISTS; s++) {
        const glimdd_frame_t f = glimdd_scratch_open();
        part_t P = part_upto(S, &rng, 0, L7_DIGITS);
        if (P.nd == 0) {
            const glimdd_set_t a = set_first(0, 1);
            part_add(&P, &a, 1);
        }
        glimdd_xmask_t x;
        memset(&x, 0, sizeof(x));
        l7_mark_labels[s * row] = glimdd_lim_make(&x, P.nd, P.key, P.dig, EVBDD_ONE);
        for (uint32_t t = 1; t < row; t++) {
            memset(&x, 0, sizeof(x));
            glimdd_xmask_flip(&x, t - 1);
            glimdd_xmask_flip(&x, 16 + (uint32_t)rnd_below(&rng, S->n - 16));
            l7_mark_labels[s * row + t] = glimdd_lim_make(&x, P.nd, P.key, P.dig, EVBDD_ONE);
        }
        FRAME_CLOSE(f);
    }
    /* What they reach: LIM buckets and body cells. */
    const size_t lsize = llmsset_get_size(glimdd_session.lim), bsize = llmsset_get_size(glimdd_session.body);
    uint8_t *lmap = (uint8_t *)calloc(lsize, 1), *bmap = (uint8_t *)calloc(bsize, 1);
    test_assert(lmap != NULL && bmap != NULL);
    for (uint32_t i = 0; i < total; i++) {
        lmap[l7_mark_labels[i]] = 1;
        l7_cells(glimdd_lim_body(l7_mark_labels[i]), bmap);
    }
    size_t nl = 0, nb = 0;
    for (size_t i = 2; i < lsize; i++) nl += lmap[i];
    for (size_t i = 2; i < bsize; i++) nb += bmap[i];

    const uint64_t marks0 = gc_count(GC_MARK_LIM);
    for (uint32_t round = 0; round < L7_MARK_ROUNDS; round++) {
        g->gc_clear();
        handoff_give();
        TOGETHER(l7_mark_task);
        handoff_take();
        size_t b, l, s;
        glimdd_table_counts(&b, &l, &s);
        if (b != nb || l != nl || s != 0) {
            fprintf(stderr, "L7 marks, round %u: %zu body cells, %zu LIM buckets and %zu stab cells marked, where %zu, %zu and 0 are due\n",
                    round, b, l, s, nb, nl);
            return 1;
        }
        for (size_t i = 2; i < lsize; i++) test_assert((llmsset_is_marked(glimdd_session.lim, i) != 0) == (lmap[i] != 0));
        for (size_t i = 2; i < bsize; i++) test_assert((llmsset_is_marked(glimdd_session.body, i) != 0) == (bmap[i] != 0));
    }
    test_assert(gc_count(GC_MARK_LIM) - marks0 == (uint64_t)L7_MARK_ROUNDS * L7_PAR_WORKERS * (total / L7_PAR_WORKERS + L7_MARK_LISTS));
    printf("L7 marks: %u rounds of gc_mark_lim on %u workers at once, %u labels over %u shared digit lists: each round exactly the %zu "
           "LIM buckets and %zu body cells they reach\n", L7_MARK_ROUNDS, L7_PAR_WORKERS, total, L7_MARK_LISTS, nl, nb);
    free(lmap);
    free(bmap);
    free(l7_mark_labels);
    l7_mark_labels = NULL;
    return 0;
}

/*
 * The remap of every worker's region (D100). L7's sessions above make their labels on GLIMDD_TEST_WORKERS
 * workers, 1 under ctest, so every label they keep lies in the first region of the LIM table, and a remap that
 * rewrote that region alone passed them. Here all 8 workers make labels at once in a TOGETHER task, each in a
 * region of its own of a LIM table of 4096 buckets (llmsset starts worker w at region w of 8), every label with
 * a weight of its own that the session's worker made before, new to the table; they are protected, the weight
 * table is filled past half, and the collection remaps it into a table of twice the size. Every label must keep
 * its body and the value of its weight, the table must hold init's and the omega table's entries and these
 * labels' alone, and some label outside the first region must have a weight at a new index, so that a region
 * the remap skipped shows. Always on 8 workers.
 */
#define L7_REGION_EACH 16
#define L7_REGION_LABELS (L7_PAR_WORKERS * L7_REGION_EACH)

static LIMDD_LIM l7_region_labels[L7_REGION_LABELS];
static EVBDD_WGT l7_region_weights[L7_REGION_LABELS];
static LIMDD l7_region_edges[L7_REGION_LABELS];

/* Label i: the digit 1 + (i / M) % (q - 1) on the set of column i % M of level 0, and the weight made for it. */
static LIMDD_LIM
l7_region_label(uint32_t i)
{
    const uint32_t M = glimdd_level_M(0);
    glimdd_xmask_t x0;
    memset(&x0, 0, sizeof(x0));
    glimdd_set_t a;
    glimdd_col_set(0, i % M, &a);
    const uint64_t key = glimdd_set_skey(&a);
    const glimdd_dig_t d = (glimdd_dig_t)(1 + (i / M) % (glimdd_session.q - 1));
    return glimdd_lim_make(&x0, 1, &key, &d, l7_region_weights[i]);
}

VOID_TASK_0(l7_region_task)
{
    handoff_take();
    const uint32_t w = (uint32_t)LACE_WORKER_ID;
    for (uint32_t t = 0; t < L7_REGION_EACH; t++) l7_region_labels[w * L7_REGION_EACH + t] = l7_region_label(w * L7_REGION_EACH + t);
    handoff_give();
}

static int
l7_regions_session(const session_t *S)
{
    LACE_VARS;
    test_assert(lace_workers() == L7_PAR_WORKERS && S->q >= 2 && limdd_group == &counted_group);
    const llmsset_t lim = glimdd_session.lim;
    const size_t region = llmsset_get_size(lim) / L7_PAR_WORKERS;
    test_assert(region == 512);
    uint64_t rng = S->seed;
    const uint64_t base_entries = sylvan_edge_weights_count_entries();
    complex_t *was = (complex_t *)calloc(L7_REGION_LABELS, sizeof(complex_t));
    EVBDD_WGT *widx = (EVBDD_WGT *)calloc(L7_REGION_LABELS, sizeof(EVBDD_WGT));
    uint64_t *body = (uint64_t *)calloc(L7_REGION_LABELS, sizeof(uint64_t));
    test_assert(was != NULL && widx != NULL && body != NULL);
    for (uint32_t i = 0; i < L7_REGION_LABELS; i++) l7_region_weights[i] = l7_new_weight(S, &rng);

    handoff_give();
    TOGETHER(l7_region_task);
    handoff_take();
    /* Each worker in a region of its own, and each worker's labels in one region. */
    test_assert(llmsset_count_regions(lim) == L7_PAR_WORKERS);
    uint32_t regions = 0;
    for (uint32_t w = 0; w < L7_PAR_WORKERS; w++) {
        const uint64_t r = l7_region_labels[w * L7_REGION_EACH] / region;
        for (uint32_t t = 1; t < L7_REGION_EACH; t++) test_assert(l7_region_labels[w * L7_REGION_EACH + t] / region == r);
        regions |= UINT32_C(1) << r;
    }
    test_assert(regions == (UINT32_C(1) << L7_PAR_WORKERS) - 1);
    for (uint32_t i = 0; i < L7_REGION_LABELS; i++) {
        const LIMDD_LIM l = l7_region_labels[i];
        for (uint32_t j = 0; j < i; j++) test_assert(l7_region_labels[j] != l);
        widx[i] = glimdd_lim_weight(l);
        test_assert(widx[i] == l7_region_weights[i]);
        was[i] = weight_as_complex(widx[i]);
        body[i] = glimdd_lim_body(l);
        l7_region_edges[i] = limdd_bundle(l, LIMDD_TERMINAL);
        limdd_protect(&l7_region_edges[i]);
    }

    /* The weight table past half full, so that the collector remaps it into one of twice the size. */
    const uint64_t wsize = sylvan_get_edge_weight_table_size();
    test_assert(S->weights_max >= 2 * wsize);
    for (uint32_t fills = 0; wgt_table_entries_estimate() <= wsize / 2; fills++) {
        test_assert(fills < wsize);
        (void)l7_weight(S, &rng);
    }
    const uint64_t remaps = gc_count(GC_REMAP);
    handoff_all();
    CALL(limdd_gc);
    handoff_all();
    if (getenv("LIMDD_NO_WGT_GC") != NULL) {
        fprintf(stderr, "L7 regions: LIMDD_NO_WGT_GC is set, so the collector does not remap the weights, which L7 must see\n");
        return 1;
    }
    test_assert(gc_count(GC_REMAP) - remaps == 1 && sylvan_get_edge_weight_table_size() == 2 * wsize);

    size_t b, l, st;
    glimdd_table_counts(&b, &l, &st);
    test_assert(l == 2 + (size_t)L7_REGION_LABELS && st == 0);
    const uint64_t entries = sylvan_edge_weights_count_entries();
    if (entries != base_entries + L7_REGION_LABELS) {
        fprintf(stderr, "L7 regions: the weight table holds %" PRIu64 " entries after the remap, where init's and the omega table's %" PRIu64
                        " and the %u labels' are due\n", entries, base_entries, L7_REGION_LABELS);
        return 1;
    }
    uint32_t moved_beyond_first = 0;
    for (uint32_t i = 0; i < L7_REGION_LABELS; i++) {
        const LIMDD_LIM r = l7_region_labels[i];
        const EVBDD_WGT w = glimdd_lim_weight(r);
        const complex_t c = weight_as_complex(w);
        if (glimdd_lim_body(r) != body[i] || c.r != was[i].r || c.i != was[i].i) {
            fprintf(stderr, "L7 regions: the label in LIM bucket %" PRIu64 " (region %" PRIu64 ") reads body %" PRIu64 " and weight %.17g%+.17gi "
                            "after the remap, where it had body %" PRIu64 " and weight %.17g%+.17gi\n", r, r / region, glimdd_lim_body(r), c.r, c.i,
                    body[i], was[i].r, was[i].i);
            return 1;
        }
        if (r >= region && w != widx[i]) moved_beyond_first++;
        limdd_unprotect(&l7_region_edges[i]);
    }
    test_assert(moved_beyond_first > 0);
    printf("L7 regions: %u labels made by %u workers at once, in %u regions of the LIM table, each with a weight of its own; the remap into "
           "a table of %" PRIu64 " weights kept every body and weight value, and only those weights\n",
           L7_REGION_LABELS, L7_PAR_WORKERS, L7_PAR_WORKERS, 2 * wsize);
    free(was);
    free(widx);
    free(body);
    return 0;
}

static int
l7_collection(void)
{
    static const struct { uint32_t n, k, q; bool x; int backend; } groups[] = {
        { 0, 1, 4, true, COMP_HASHMAP },        /* n: the width's widest, 64 or 66 */
        { 8, 0, 2, true, COMP_HASHMAP },
        { 8, 2, 3, false, COMP_HASHMAP },
        { 8, 1, 8, true, QISQ2_MAP },
    };
    const uint32_t wide = TEST_MAX_QUBITS >= 66 ? 66 : 64;
    l7_omega_moved = 0;
    for (size_t i = 0; i < sizeof(groups) / sizeof(groups[0]); i++) {
        session_t S = session_of(groups[i].n == 0 ? wide : groups[i].n, groups[i].k, groups[i].q, groups[i].x, groups[i].backend,
                                 l7_session);
        S.counted = true;
        S.seed = test_seed ^ (UINT64_C(0x6c37) << 32 | i);
        /* A table that may grow, as a run's does: the remap then doubles it, and weights change their indices. */
        S.weights_max = 2 * S.weights;
        if (session_run(&S)) return 1;
    }
    /* Over the four, the omega table's values were read at indices the remaps changed (q = 2 alone can keep all 4). */
    test_assert(l7_omega_moved > 0);
    for (uint32_t mode = 0; mode < 2; mode++) {
        session_t S = session_of(64, 1, 4, true, COMP_HASHMAP, l7_wanted_session);
        S.counted = true;
        S.mode = mode;
        S.seed = test_seed ^ (UINT64_C(0x6c77) << 32 | mode);
        if (mode == 0) {
            S.body = 4096;
            S.lim = (size_t)1 << 16;
        } else {
            S.lim = 4096;
        }
        if (session_run(&S)) return 1;
    }
    for (uint32_t mode = 0; mode < 2; mode++) {
        session_t S = session_of(64, 1, 4, true, COMP_HASHMAP, l7_wanted_par_session);
        S.counted = true;
        S.mode = mode;
        S.workers = L7_PAR_WORKERS;
        if (mode == 0) {
            S.lim = 4096;
        } else {
            S.body = 4096;
            S.lim = (size_t)1 << 16;
        }
        if (session_run(&S)) return 1;
    }
    {
        session_t S = session_of(wide, 1, 4, true, COMP_HASHMAP, l7_marks_session);
        S.counted = true;
        S.workers = L7_PAR_WORKERS;
        S.seed = test_seed ^ (UINT64_C(0x6c6d) << 32);
        if (session_run(&S)) return 1;
    }
    {
        session_t S = session_of(8, 0, 4, true, COMP_HASHMAP, l7_regions_session);
        S.counted = true;
        S.workers = L7_PAR_WORKERS;
        S.lim = 512 * L7_PAR_WORKERS;
        S.weights_max = 2 * S.weights;
        S.seed = test_seed ^ (UINT64_C(0x6c72) << 32);
        if (session_run(&S)) return 1;
    }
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

/*
 * A split's own lookup meets the full table: its labels are made first, 3000 cells or so of 4096, and then each split at qubit 0 makes
 * a new X cell. Mode 0: var in the X-part and no digit there, the word of var keeping its tail. Mode 1: a digit at var, so the X cells
 * on the tail after it. *fill_made passes the labels' count only once it is the splits that run.
 */
#define FILL_SPLITS 3000

static int
fill_by_split(const session_t *S)
{
    static LIMDD_LIM labels[FILL_SPLITS];
    const glimdd_set_t a = set_first(0, 1);
    const uint64_t key[1] = { glimdd_set_skey(&a) };
    const glimdd_dig_t dig[1] = { 1 };
    for (uint64_t i = 0; i < FILL_SPLITS; i++) {
        glimdd_xmask_t x;
        memset(&x, 0, sizeof(x));
        x.w[0] = (i + 1) << 1 | (S->mode == 0 ? 1 : 0);
        labels[i] = glimdd_lim_make(&x, S->mode == 0 ? 0 : 1, key, dig, EVBDD_ONE);
    }
    for (uint64_t i = 0; i < FILL_SPLITS; i++) {
        bool flip;
        LIMDD_LIM lo, hi;
        *fill_made = FILL_SPLITS + i;
        limdd_group->split(labels[i], 0, &flip, &lo, &hi);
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

    /* (a) again, where a split meets it, by its own lookups and not build's. */
    for (uint32_t mode = 0; mode < 2; mode++) {
        session_t S = session_of(nmax, 0, 2, true, COMP_HASHMAP, fill_by_split);
        S.body = 4096;
        S.lim = (size_t)1 << 16;
        S.mode = mode;
        *fill_made = 0;
        if (child_run(session_in_child, &S, 1, body_full, "L9 (a), a split meets a full body table")) return 1;
        test_assert(*fill_made >= FILL_SPLITS);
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
    { mis_level_past_n, "level <= glimdd_sets_tables.n", "a level past n" },
    { mis_off_past_block, "r <= sets->k + 1", "a block past k + 1" },
    { mis_binom_past_n, "i <= sets->n", "C(i, j) past n" },
    { mis_binom_past_k, "j <= sets->k + 1", "C(i, j) past k + 1" },
    { mis_col_is_phase, "c < sets->off", "the phase's column as a set" },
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

/* The label X_3 D_3, on Q_3. */
static LIMDD_LIM
mis_label_on_3(void)
{
    glimdd_xmask_t x;
    memset(&x, 0, sizeof(x));
    glimdd_xmask_flip(&x, 3);
    return glimdd_lim_make(&x, 0, NULL, NULL, EVBDD_ONE);
}

static int mis_split_above(const session_t *S) { (void)S; bool flip; LIMDD_LIM lo, hi; limdd_group->split(mis_label_on_3(), 4, &flip, &lo, &hi); return 0; }
static int mis_ctl_onto(const session_t *S) { (void)S; (void)limdd_group->ctl_at(3, mis_label_on_3()); return 0; }
static int mis_ldiv_zero(const session_t *S) { (void)S; (void)limdd_group->ldiv(LIMDD_LIM_ZERO, LIMDD_LIM_IDENTITY); return 0; }
static int mis_rdiv_zero(const session_t *S) { (void)S; (void)limdd_group->rdiv(LIMDD_LIM_IDENTITY, LIMDD_LIM_ZERO); return 0; }
static int mis_flip_no_x(const session_t *S) { (void)S; (void)glimdd_lim_flip_at(0); return 0; }
static int mis_flip_past(const session_t *S) { (void)limdd_group->flip_at(S->n); return 0; }
static int mis_digit_P(const session_t *S) { uint32_t p; (void)glimdd_wgt_phase_digit(EVBDD_ONE, S->q + 1, &p); return 0; }
static int mis_best_step(const session_t *S) { (void)S; (void)glimdd_wgt_best_exponent(EVBDD_ONE, 0, 3); return 0; }
static int mis_best_step0(const session_t *S) { (void)S; (void)glimdd_wgt_best_exponent(EVBDD_ONE, 0, 0); return 0; }
static int mis_best_p0(const session_t *S) { (void)glimdd_wgt_best_exponent(EVBDD_ONE, 2 * S->q, 1); return 0; }
static int mis_best_odd(const session_t *S) { (void)S; (void)glimdd_wgt_best_exponent(EVBDD_ONE, 1, 2); return 0; }

static int
mis_apply_above(const session_t *S)
{
    (void)S;
    uint64_t bits[LIMDD_PAULI_WORDS] = { 0 };
    (void)limdd_group->apply_basis(mis_label_on_3(), 4, bits);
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
    { mis_split_above, "top >= var", "a split above the label's level", 4, true, COMP_HASHMAP },
    { mis_apply_above, "top >= level", "apply_basis above the label's level", 4, true, COMP_HASHMAP },
    { mis_ctl_onto, "top > var", "ctl_at on a label holding var", 4, true, COMP_HASHMAP },
    { mis_ldiv_zero, "a != LIMDD_LIM_ZERO", "ldiv by ZERO", 4, true, COMP_HASHMAP },
    { mis_rdiv_zero, "b != LIMDD_LIM_ZERO", "rdiv by ZERO", 4, true, COMP_HASHMAP },
    { mis_flip_no_x, "glimdd_session.x", "flip_at in a group without X", 4, false, COMP_HASHMAP },
    { mis_flip_past, "var < glimdd_session.n", "flip_at past n", 4, true, COMP_HASHMAP },
    { mis_digit_P, "P == q", "a phase digit in Z_P for another P", 4, true, COMP_HASHMAP },
    { mis_best_step, "q2 % step", "a step that does not divide 2q", 4, true, COMP_HASHMAP },
    { mis_best_step0, "step >= 1", "a step of 0", 4, true, COMP_HASHMAP },
    { mis_best_p0, "p0 < q2", "p0 past 2q", 4, true, COMP_HASHMAP },
    { mis_best_odd, "w != EVBDD_ZERO", "an odd exponent where the odd powers are absent", 8, true, QISQ2_MAP },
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
    if (child_run(after_session_body, &S, 3, "glimdd_sets_tables.ready", "the codec's tables after a session's quit")) return 1;
    printf("Sessions: %zu misuses and one after its quit\n", count + 1);
    return 0;
}
#endif

/* ------------------------------------------------------------------------------------- */

int
main(void)
{
    /* A line at a time, so that a log shows how far a run got, whatever stdout is. */
    setvbuf(stdout, NULL, _IOLBF, 0);
    const char *s = getenv("GLIMDD_TEST_SEED");
    if (s != NULL) test_seed = strtoull(s, NULL, 0);
    s = getenv("GLIMDD_TEST_SCALE");
    if (s != NULL) test_scale = (uint32_t)strtoul(s, NULL, 0);
    s = getenv("GLIMDD_TEST_WALK");
    if (s != NULL) test_walk = strtoull(s, NULL, 0);
    test_parts = getenv("GLIMDD_TEST_PARTS");
    s = getenv("GLIMDD_TEST_WORKERS");
    if (s != NULL) {
        const unsigned long w = strtoul(s, NULL, 10);
        if (w < 1 || w > 8) {
            fprintf(stderr, "GLIMDD_TEST_WORKERS takes 1 to 8 workers, not %s\n", s);
            return 1;
        }
        test_workers = (unsigned)w;
    }
    printf("Sessions on %u Lace worker(s), L6 and L7's parts at once on %d\n", test_workers, L6_LEAVES);
    /* The default limit, whatever the caller's environment says. */
    unsetenv("GLIMDD_SCRATCH_MAX");
    own_binom_init();
    /* What reads cells runs on the first entry of the table named `sparse`, wherever M8 puts its own (design 1.5). */
    test_assert(codec_sparse() != UINT32_MAX);
    codec_use(codec_sparse());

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
    /* Before the first weight table of this process. */
    if (test_part("hybrid") && hybrid_rule()) return 1;
    if (test_part("session")) {
        if (sessions_shapes() || gc_entries() || quit_frees()) return 1;
#ifndef NDEBUG
        session_t S = session_of(8, 1, 4, true, COMP_HASHMAP, counters_session);
        S.workers = 2;
        if (session_run(&S)) return 1;
        printf("The counters of D33: each thread's its own, on 2 workers\n");
#endif
    }
    if (test_part("l8")) {
        if (l8_grid() || l8_saturation() || l8_top_q() || l8_apply_sum() || l8_arity() || l8_wide()) return 1;
#ifndef NDEBUG
        printf("L8 (i), in a build without NDEBUG: %" PRIu64 " counted operations\n", count_checks);
#endif
    }
    if (test_part("l8b") && l8_boundary()) return 1;
    if (test_part("l6") && l6_concurrency()) return 1;
    if (test_part("statics") && statics_watch()) return 1;
    if (test_part("l7") && l7_collection()) return 1;
    if (test_part("l9") && l9_full_tables()) return 1;
#ifndef NDEBUG
    if (test_part("misuse") && session_misuse_check()) return 1;
#endif
    /* Design 1.5: M2's fixtures and enumerations on every codec, unchanged. */
    for (uint32_t c = 0; c < GLIMDD_BODY_CODECS; c++) {
        codec_use(c);
        printf("On the codec %s:\n", glimdd_body_codecs[c].name);
        if (test_part("l2") && l2_labels()) return 1;
        if (test_part("l3") && l3_dense()) return 1;
        if (test_part("l4") && l4_order()) return 1;
        if (test_part("l5") && (l5_scalars() || fprint_check())) return 1;
    }
    codec_use(codec_sparse());

    glimdd_sets_quit();
    glimdd_scratch_quit();
    test_assert(glimdd_scratch_depth() == 0);
    return 0;
}
