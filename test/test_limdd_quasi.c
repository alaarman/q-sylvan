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
 * limdd_quasi_counts: the per-level node counts of a diagram and of its
 * quasi-reduced form, against two counts that share nothing with it.
 *
 * ORBITS. The theory note's Prop. 11.1 (prop:counts) says what the counts of
 * a canonical fully reduced diagram are: quasi(i) is the number of orbits of
 * the nonzero residuals at level i under the label group, and stored(i) the
 * number of those orbits that are not skippable. limdd_gen_oracle.h counts
 * them by brute force from the dense vector, for the group (k,q,X) = (0,2,X),
 * whose LIMs are the Pauli LIMs (note cor:known (a)). The Pauli LIMDD must
 * give the same numbers, on random diagrams of up to five qubits under exact
 * weights; which is also the first evidence for cor:known (a), the note's
 * "no test yet".
 *
 * EXPANSION. Up to twelve qubits, the diagram is rebuilt with every skipped
 * level made a node with two equal edges, one per target and level
 * (limdd_makenode, which leaves skipping to makeedge), and limdd_level_counts
 * counts that diagram's nodes, which skips nothing: per level, they must be
 * quasi. stored must be limdd_level_counts of the diagram itself.
 *
 * Qubit order: the oracle's index has qubit 0 as its most significant bit,
 * limdd_eval's bits[k] is qubit k.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <lace.h>
#include <sylvan.h>

#include "qsylvan.h"
#include "qsylvan_limdd_canon.h"
#include "qsylvan_limdd_inspect.h"
#include "qsylvan_limdd_ops.h"
#include "sylvan_edge_weights_complex.h"
#include "sylvan_edge_weights_qisq2.h"
#include "limdd_gen_oracle.h"
#include "test_assert.h"

#define MAXQ 12

static uint64_t rng_state = UINT64_C(0x9E3779B97F4A7C15);
static uint64_t
rnd(void)
{
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return rng_state;
}

/* --- random diagrams, as test_limdd_canon draws them ---------------------- */

/* The scalars of test_limdd_canon, in both backends exactly the same numbers
 * (1/sqrt2 rounded under complex weights). */
static EVBDD_WGT
random_scalar(void)
{
    const unsigned w = (unsigned)(rnd() % 6);
    if (sylvan_get_edge_weight_type() == WGT_QISQ2) {
        switch (w) {
        case 0: return qisq2_lookup( 1,1, 0,1,  0,1, 0,1);   //  1
        case 1: return qisq2_lookup( 0,1, 0,1,  1,1, 0,1);   //  i
        case 2: return qisq2_lookup(-1,1, 0,1,  0,1, 0,1);   // -1
        case 3: return qisq2_lookup( 0,1, 0,1, -1,1, 0,1);   // -i
        case 4: return qisq2_lookup( 1,2, 0,1,  0,1, 0,1);   //  1/2
        default:return qisq2_lookup( 0,1, 1,2,  0,1, 0,1);   //  (1/2)sqrt2
        }
    }
    static const double re[6] = { 1.0, 0.0, -1.0,  0.0, 0.5, 0.70710678118654752440 };
    static const double im[6] = { 0.0, 1.0,  0.0, -1.0, 0.0, 0.0 };
    return complex_lookup(re[w], im[w]);
}

/* A random Pauli word on the qubits below `var`, var+1..n-1. */
static limdd_pauli_t
random_word_below(uint32_t var, uint32_t n)
{
    limdd_pauli_t p = limdd_pauli_identity();
    for (uint32_t q = var + 1; q < n; q++)
        limdd_pauli_set(&p, q, (limdd_pauli_op_t)(rnd() & 3u));
    return p;
}

static LIMDD
relabel(LIMDD e, LIMDD_LIM l)
{
    if (limdd_edge_is_zero(e)) return e;
    return limdd_bundle(limdd_lim_mul(l, limdd_label(e)), limdd_target(e));
}

/*
 * A random canonical edge at `var`, built with makeedge all the way down. The
 * children are often one edge twice, or one edge and a relabelling of it, so
 * that skips, shared targets and stabilisers are common; sometimes a branch
 * is dead.
 */
static LIMDD
random_edge(uint32_t var, uint32_t n)
{
    if (var == n) return limdd_one_edge();

    LIMDD lo = random_edge(var + 1, n);
    LIMDD hi;
    const unsigned dice = (unsigned)(rnd() % 8);
    if (dice < 3)      hi = lo;
    else if (dice < 6) hi = relabel(lo, limdd_lim_make(random_word_below(var, n), random_scalar()));
    else               hi = random_edge(var + 1, n);

    if ((rnd() % 12) == 0) hi = limdd_zero_edge();
    else if ((rnd() % 12) == 0) lo = limdd_zero_edge();

    return limdd_makeedge(var, lo, hi);
}

/* A random Clifford+T circuit on |0..0>. */
static LIMDD
random_circuit(uint32_t n, int ngates)
{
    static const uint32_t one[] = { GATEID_H, GATEID_H, GATEID_S, GATEID_T, GATEID_X,
                                    GATEID_Z, GATEID_Tdag };
    LIMDD e = limdd_all_zero_state(n);
    for (int g = 0; g < ngates; g++) {
        const unsigned dice = (unsigned)(rnd() % 10);
        if (dice < 7) {
            e = limdd_gate(e, one[dice], (uint32_t)(rnd() % n), n);
        } else {
            const uint32_t c = (uint32_t)(rnd() % n);
            uint32_t t = (uint32_t)(rnd() % (n - 1));
            if (t >= c) t++;
            bool ok;
            e = limdd_cgate_either(e, dice == 7 ? GATEID_Z : GATEID_X, c, t, n, &ok);
        }
    }
    return e;
}

/* --- the counts under test, and their sums -------------------------------- */

typedef struct {
    size_t stored[MAXQ], quasi[MAXQ], total;
} counts_t;

static int
count(LIMDD e, uint32_t n, counts_t *c)
{
    c->total = limdd_quasi_counts(e, c->stored, c->quasi, n);

    size_t levels[MAXQ], sum = 0, nodes = 0;
    test_assert(limdd_level_counts(e, levels, n) == limdd_countnodes(e));
    size_t only_quasi[MAXQ];
    test_assert(limdd_quasi_counts(e, NULL, only_quasi, n) == c->total);
    for (uint32_t i = 0; i < n; i++) {
        test_assert(c->stored[i] == levels[i]);
        test_assert(c->quasi[i] == only_quasi[i]);
        test_assert(c->quasi[i] >= c->stored[i]);
        sum += c->quasi[i];
        nodes += c->stored[i];
    }
    test_assert(sum == c->total);
    test_assert(nodes == limdd_countnodes(e));
    return 0;
}

static void
print_counts(const char *what, const size_t *v, uint32_t n)
{
    fprintf(stderr, "  %-8s", what);
    for (uint32_t i = 0; i < n; i++) fprintf(stderr, " %zu", v[i]);
    fprintf(stderr, "\n");
}

/* --- the orbit oracle ----------------------------------------------------- */

static int orbit_states = 0, orbit_skipping = 0;

static int
check_orbits(LIMDD e, uint32_t n, const char *what)
{
    counts_t c;
    if (count(e, n, &c)) return 1;

    lgo_cx s[LGO_MAX_DIM];
    bool bits[LGO_MAX_QUBITS];
    for (uint32_t y = 0; y < (1u << n); y++) {
        for (uint32_t i = 0; i < n; i++) bits[i] = (y >> (n - 1 - i)) & 1u;
        const complex_t a = weight_as_complex(limdd_eval(e, bits, n));
        s[y] = lgo_c((double)a.r, (double)a.i);
    }
    int quasi[LGO_MAX_QUBITS], stored[LGO_MAX_QUBITS];
    lgo_level_counts((int)n, 0, 2, true, s, quasi, stored);

    for (uint32_t i = 0; i < n; i++) {
        if (c.stored[i] != (size_t)stored[i] || c.quasi[i] != (size_t)quasi[i]) {
            fprintf(stderr, "%s, %u qubits, level %u: the diagram has %zu stored and %zu "
                            "quasi, the orbits say %d and %d\n",
                    what, n, i, c.stored[i], c.quasi[i], stored[i], quasi[i]);
            print_counts("stored", c.stored, n);
            print_counts("quasi", c.quasi, n);
            return 1;
        }
    }
    orbit_states++;
    for (uint32_t i = 0; i < n; i++) {
        if (c.quasi[i] != c.stored[i]) { orbit_skipping++; break; }
    }
    return 0;
}

/* --- the expansion -------------------------------------------------------- */

static LIMDD expand_edge(LIMDD e, uint32_t level, uint32_t n);

/* The node for target t read at `level`: t's own node with its edges expanded,
 * or, at a level it is skipped over, a node whose two edges are both the
 * identity into the expansion one level down. */
static LIMDD_TARG
expand_target(LIMDD_TARG t, uint32_t level, uint32_t n)
{
    const uint32_t lev = (t == LIMDD_TERMINAL) ? n : limdd_node_var(t);
    if (level == lev) {
        if (t == LIMDD_TERMINAL) return t;
        return limdd_makenode(lev, expand_edge(limdd_node_low(t), lev + 1, n),
                                   expand_edge(limdd_node_high(t), lev + 1, n));
    }
    const LIMDD below = limdd_bundle(LIMDD_LIM_IDENTITY, expand_target(t, level + 1, n));
    return limdd_makenode(level, below, below);
}

static LIMDD
expand_edge(LIMDD e, uint32_t level, uint32_t n)
{
    if (limdd_edge_is_zero(e)) return e;
    return limdd_bundle(limdd_label(e), expand_target(limdd_target(e), level, n));
}

static int expand_states = 0, expand_skipping = 0;

static int
check_expansion(LIMDD e, uint32_t n, const char *what)
{
    counts_t c;
    if (count(e, n, &c)) return 1;

    const LIMDD x = expand_edge(e, 0, n);
    size_t levels[MAXQ];
    const size_t total = limdd_level_counts(x, levels, n);
    counts_t cx;
    if (count(x, n, &cx)) return 1;
    for (uint32_t i = 0; i < n; i++) {
        if (levels[i] != c.quasi[i] || cx.quasi[i] != levels[i]) {
            fprintf(stderr, "%s, %u qubits, level %u: %zu quasi, but the expanded diagram "
                            "has %zu nodes there (and %zu quasi)\n",
                    what, n, i, c.quasi[i], levels[i], cx.quasi[i]);
            print_counts("stored", c.stored, n);
            print_counts("quasi", c.quasi, n);
            print_counts("expanded", levels, n);
            return 1;
        }
    }
    test_assert(total == c.total);
    expand_states++;
    if (c.total != limdd_countnodes(e)) expand_skipping++;
    return 0;
}

/* --- states with known counts --------------------------------------------- */

static int
check_known(void)
{
    const uint32_t n = 6;
    counts_t c;

    if (count(limdd_zero_edge(), n, &c)) return 1;
    test_assert(c.total == 0);
    for (uint32_t i = 0; i < n; i++) test_assert(c.stored[i] == 0 && c.quasi[i] == 0);

    /* |+>^n: one edge into the terminal, which every level skips. */
    if (count(limdd_one_edge(), n, &c)) return 1;
    test_assert(c.total == n);
    for (uint32_t i = 0; i < n; i++) test_assert(c.stored[i] == 0 && c.quasi[i] == 1);

    /* |0..0>: a node per level, nothing skipped. */
    if (count(limdd_all_zero_state(n), n, &c)) return 1;
    test_assert(c.total == n);
    for (uint32_t i = 0; i < n; i++) test_assert(c.stored[i] == 1 && c.quasi[i] == 1);

    /* |0>|+>^(n-1): the root node's low edge skips every level below it. */
    const LIMDD half = limdd_makeedge(0, limdd_one_edge(), limdd_zero_edge());
    if (count(half, n, &c)) return 1;
    test_assert(c.stored[0] == 1 && c.total == n);
    for (uint32_t i = 1; i < n; i++) test_assert(c.stored[i] == 0 && c.quasi[i] == 1);

    /* |0>|0>|+>^(n-2) + |1>|+>|0>|+>^(n-3): the low child is the node of
     * |0>|+>..., read at level 1, and the high child |+>|0>|+>... skips level
     * 1 to the node of |0>|+>... at level 2; both end in the terminal, which
     * the deepest node's low edge reaches from level 3 and the low child's
     * from level 2. Per level: stored 1, 1, 1, 0.., quasi 1, 2, 2, 1... */
    LIMDD low2 = limdd_makeedge(2, limdd_one_edge(), limdd_zero_edge());   /* |0>|+>.. at 2 */
    LIMDD low1 = limdd_makeedge(1, limdd_one_edge(), limdd_zero_edge());   /* |0>|+>.. at 1 */
    const LIMDD mixed = limdd_makeedge(0, low1, low2);
    if (count(mixed, n, &c)) return 1;
    const size_t want_stored[6] = { 1, 1, 1, 0, 0, 0 };
    const size_t want_quasi[6]  = { 1, 2, 2, 1, 1, 1 };
    for (uint32_t i = 0; i < n; i++) {
        if (c.stored[i] != want_stored[i] || c.quasi[i] != want_quasi[i]) {
            fprintf(stderr, "the mixed state's counts are wrong\n");
            print_counts("stored", c.stored, n);
            print_counts("quasi", c.quasi, n);
            return 1;
        }
    }
    if (check_expansion(mixed, n, "the mixed state")) return 1;

    /* GHZ: a node per level. */
    LIMDD ghz = limdd_gate(limdd_all_zero_state(n), GATEID_H, 0, n);
    for (uint32_t q = 1; q < n; q++) {
        bool ok;
        ghz = limdd_cgate_either(ghz, GATEID_X, 0, q, n, &ok);
    }
    if (count(ghz, n, &c)) return 1;
    for (uint32_t i = 0; i < n; i++) test_assert(c.stored[i] == 1 && c.quasi[i] == 1);
    return 0;
}

/*
 * A session per width: the terminal sits at level n, so a diagram on fewer
 * qubits than the session's would be read with |+> on the rest.
 */
static void
open_session(uint32_t n)
{
    limdd_nodes_init(n, 1LL << 18, 1LL << 16, 1LL << 18, 1LL << 18);
}

TASK_1(int, runtests, int, with_orbits)
{
    open_session(6);
    if (check_known()) return 1;
    limdd_nodes_quit();
    printf("  zero, |+>^n, |0..0>, |0>|+>.., a shared target, GHZ: ok\n");

    char what[64];
    if (with_orbits) {
        for (uint32_t n = 1; n <= LGO_MAX_QUBITS; n++) {
            open_session(n);
            for (int trial = 0; trial < 150; trial++) {
                snprintf(what, sizeof(what), "random diagram %d", trial);
                if (check_orbits(random_edge(0, n), n, what)) return 1;
            }
            for (int trial = 0; n >= 2 && trial < 40; trial++) {
                snprintf(what, sizeof(what), "random circuit %d", trial);
                if (check_orbits(random_circuit(n, 6 * (int)n), n, what)) return 1;
            }
            limdd_nodes_quit();
        }
        printf("  per level, the orbits of the residuals under the Pauli LIMs: ok "
               "(%d states, %d with a skipped level)\n", orbit_states, orbit_skipping);
        test_assert(orbit_skipping * 4 > orbit_states);
    }

    for (uint32_t n = 2; n <= MAXQ; n++) {
        open_session(n);
        for (int trial = 0; trial < 40; trial++) {
            snprintf(what, sizeof(what), "random diagram %d", trial);
            if (check_expansion(random_edge(0, n), n, what)) return 1;
        }
        for (int trial = 0; trial < 8; trial++) {
            snprintf(what, sizeof(what), "random circuit %d", trial);
            if (check_expansion(random_circuit(n, 8 * (int)n), n, what)) return 1;
        }
        limdd_nodes_quit();
    }
    printf("  per level, the nodes of the diagram with its skipped levels expanded: ok "
           "(%d states, %d with a skipped level)\n", expand_states, expand_skipping);
    test_assert(expand_skipping * 4 > expand_states);
    return 0;
}

static int
run_with(int backend, const char *name, int orbits)
{
    printf("%s weights:\n", name);
    orbit_states = orbit_skipping = expand_states = expand_skipping = 0;
    lace_start(4, 0);
    sylvan_set_sizes(1LL << 16, 1LL << 16, 1LL << 16, 1LL << 16);
    sylvan_init_package();
    /* Through the simulator's initialiser, so the gate table is populated. */
    qsylvan_init_simulator(1LL << 18, 1LL << 18, -1, backend, NORM_LOW);
    const int res = RUN(runtests, orbits);
    sylvan_quit();
    lace_stop();
    return res;
}

int
main(void)
{
    /* The orbits under exact weights only: on floats two equivalent residuals
     * can round onto two nodes, which is the canonical form's tolerance at
     * work, not the count's (test_limdd_canon allows for it). */
    if (run_with(QISQ2_MAP, "exact (Q[i,sqrt2])", 1)) return 1;
    if (run_with(COMP_HASHMAP, "complex", 0)) return 1;
    return 0;
}
