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
 *        at placements that cross a word boundary where the width has one.
 * Beyond the fixtures, which stop at q = 8, k = 2 and 4 qubits:
 *   L2x  every routine on elements against an exact monomial oracle written here
 *        (integers modulo 2q, no floats and nothing of the library's), for q up to
 *        2^16 and k up to 6, and algebra on elements of thousands of digits.
 *
 * The conversions of elements, L2 on labels, L3 to L7 need a session and come with the
 * label tables: see l2_labels. Nothing below needs Lace or a session, so all of this runs
 * off a worker.
 *
 * For runs by hand; the defaults are what ctest runs. GLIMDD_TEST_SEED and
 * GLIMDD_TEST_SCALE (a factor on the random cases) go deeper, GLIMDD_TEST_WALK is how
 * many columns L1 walks in order per level before it samples them instead (2000000000
 * walks every column of every level, about 3 10^8 at n = 128, k = 3), and
 * GLIMDD_TEST_PARTS (say "l2,l2x") runs some of the parts.
 */

#include <inttypes.h>
#include <signal.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "qsylvan_glimdd_elem.h"
#include "qsylvan_glimdd_scratch.h"
#include "qsylvan_glimdd_sets.h"

#include "limdd_gen_m2_fixtures.h"
#include "test_assert.h"

#if defined(__SANITIZE_ADDRESS__)
#define TEST_ASAN 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer)
#define TEST_ASAN 1
#endif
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

/*
 * Run body(arg) in a child, its stderr in a pipe; it must end with the exit status, and
 * with status 0 say nothing and otherwise say <text>. Lace is not running: a fork copies
 * a single thread.
 */
static int
child_run(void (*body)(const void *), const void *arg, int status, const char *text, const char *what)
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

    char out[4096];
    size_t len = 0;
    for (;;) {
        const ssize_t r = read(fd[0], out + len, sizeof(out) - 1 - len);
        if (r <= 0) break;
        len += (size_t)r;
    }
    out[len] = '\0';
    close(fd[0]);

    int st = 0;
    test_assert(waitpid(pid, &st, 0) == pid);
    const bool said = status == 0 ? len == 0 : strstr(out, text) != NULL;
    if (!WIFEXITED(st) || WEXITSTATUS(st) != status || !said) {
        fprintf(stderr, "%s: wanted exit status %d saying \"%s\"; wait status %d, it said:\n%s\n",
                what, status, status == 0 ? "" : text, st, out);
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

/* An entry of a body: a digit's set, or the X entry of a qubit. */
typedef struct {
    bool x;
    uint32_t j;         /* the X entry's qubit */
    glimdd_set_t s;     /* the digit's set */
} entry_t;

static uint32_t
entry_top(const entry_t *e)
{
    return e->x ? e->j : e->s.a[0];
}

static uint64_t
entry_skey(const entry_t *e)
{
    return e->x ? glimdd_xentry_skey(e->j) : glimdd_set_skey(&e->s);
}

/* Qubit-major, written out: by top qubit; within it X_j first, then as order (15). */
static int
own_major(const entry_t *a, const entry_t *b)
{
    const uint32_t ta = entry_top(a), tb = entry_top(b);
    if (ta != tb) return ta < tb ? -1 : 1;
    if (a->x != b->x) return a->x ? -1 : 1;
    return a->x ? 0 : own_order15(&a->s, &b->s);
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

/* A pair of entries: both keys order them as the test's own orders do. */
static int
l1_key_pair(const entry_t *a, const entry_t *b)
{
    const int major = own_major(a, b);
    test_assert(sign_of(entry_skey(a), entry_skey(b)) == major);
    /* The entries of a top qubit are a prefix of a list. */
    if (entry_top(a) != entry_top(b)) test_assert(major == (entry_top(a) < entry_top(b) ? -1 : 1));
    if (!a->x && !b->x) {
        const int o = own_order15(&a->s, &b->s);
        test_assert(sign_of(glimdd_set_okey(&a->s), glimdd_set_okey(&b->s)) == o);
        /* On the sets of one arity the two orders agree. */
        if (a->s.r == b->s.r) test_assert(major == o);
    }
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

    /* The X entry's skey, by hand: S5's design drops it, and this with it. */
    test_assert(glimdd_xentry_skey(0) == 0);
    test_assert(glimdd_xentry_skey(9) == UINT64_C(0x0900000000000000));
    test_assert(glimdd_xentry_skey(254) == UINT64_C(0xfe00000000000000));

    /* All sets of up to 7 of 9 qubits and all X entries, every ordered pair: X_j first. */
    enum { KEY_QUBITS = 9, KEY_ENTRIES = 501 + KEY_QUBITS };
    static entry_t entries[KEY_ENTRIES];
    uint32_t count = 0;
    for (uint32_t j = 0; j < KEY_QUBITS; j++) {
        memset(&entries[count], 0, sizeof(entries[count]));
        entries[count].x = true;
        entries[count].j = j;
        count++;
    }
    for (uint32_t r = 1; r <= GLIMDD_SET_MAX; r++) {
        glimdd_set_t a = set_first(0, r);
        do {
            test_assert(count < KEY_ENTRIES);
            if (l1_key_round_trip(&a)) return 1;
            memset(&entries[count], 0, sizeof(entries[count]));
            entries[count].s = a;
            count++;
        } while (set_next(&a, KEY_QUBITS));
    }
    test_assert(count == KEY_ENTRIES);
    for (uint32_t i = 0; i < count; i++)
        for (uint32_t j = 0; j < count; j++)
            if (l1_key_pair(&entries[i], &entries[j])) return 1;

    /* Random pairs over the whole byte range, many of them with a long common prefix. */
    uint64_t rng = test_seed ^ UINT64_C(0x6b657973);
    const uint32_t pairs = 20000 * test_scale;
    for (uint32_t i = 0; i < pairs; i++) {
        entry_t a, b;
        memset(&a, 0, sizeof(a));
        memset(&b, 0, sizeof(b));
        a.s = set_random(&rng, 1 + (uint32_t)rnd_below(&rng, GLIMDD_SET_MAX), 0, 255);
        b.s = set_random(&rng, 1 + (uint32_t)rnd_below(&rng, GLIMDD_SET_MAX), 0, 255);
        if (i % 2 == 0) {
            /* b = a but for its tail: its first qubits are a's. */
            b.s = a.s;
            b.s.r = (uint8_t)(1 + rnd_below(&rng, a.s.r));
            for (uint32_t j = b.s.r; j < GLIMDD_SET_MAX; j++) b.s.a[j] = 0;
            if (b.s.a[b.s.r - 1] < 254 && i % 4 == 0) b.s.a[b.s.r - 1]++;
        }
        if (i % 8 == 1) {
            a.x = true;
            a.j = entry_top(&b);
        }
        if (l1_key_pair(&a, &b) || l1_key_pair(&b, &a)) return 1;
        if (!a.x && l1_key_round_trip(&a.s)) return 1;
        if (l1_key_round_trip(&b.s)) return 1;
    }
    printf("L1 keys: %zu vectors, every pair of %u entries, %u random pairs\n",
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
 * The conversions, step S5: xel_from_lim, xel_to_lim, xel_from_body and xel_to_body (design
 * 2.6), which nothing here covers yet. An element to a label and back, and to a body and
 * back with and without a phase word, at L2's placements; and the assert on an odd p where
 * the table lacks the odd powers.
 *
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
    printf("The conversions of elements, L2 on labels, L3 to L7: not yet, steps S5 to S8\n");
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
MISUSE(mis_key_xentry_set, glimdd_set_t a; glimdd_skey_set(glimdd_xentry_skey(3), &a);)
MISUSE(mis_key_xentry_okey, (void)glimdd_skey_to_okey(glimdd_xentry_skey(3));)
MISUSE(mis_xentry_big, (void)glimdd_xentry_skey(256);)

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
    { mis_key_xentry_set, "kind >= 1", "an X entry as a set" },
    { mis_key_xentry_okey, ">= 1", "an X entry's okey" },
    { mis_xentry_big, "j <= UINT8_MAX", "an X entry past a byte" },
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
    if (l2_labels()) return 1;

    glimdd_sets_quit();
    glimdd_scratch_quit();
    test_assert(glimdd_scratch_depth() == 0);
    return 0;
}
