/**
 * Copyright 2024 System Verification Lab, LIACS, Leiden University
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
 * 
 */

#include <inttypes.h>
#include <argp.h>
#include <sys/time.h>

#include "qsylvan.h"
#include "qsylvan_limdd_canon.h"
#include "qsylvan_limdd_ops.h"
#include "qsylvan_limdd_gc.h"
#include "qsylvan_limdd_inspect.h"
#include "sylvan_edge_weights_qisq2.h"
#include "qsylvan_bqd.h"
#include "qsylvan_bqd_ops.h"
#include "qsylvan_bqd_gates.h"
#include "qsylvan_glimdd_arith.h"
#include "qsylvan_glimdd_gates.h"
#include "qsylvan_glimdd_group.h"
#include "qsylvan_glimdd_label.h"
#include "qsylvan_glimdd_ops.h"
#include "qsylvan_qasm_parser.h"

/**********************<Arguments (configured via argp)>***********************/

static int workers = 1;
static int rseed = 0;
static bool count_nodes = false;
static bool count_qisq2_size = false;
static bool calc_measurement_prob = false;
static bool output_vector = false;
static size_t min_tablesize = 1LL<<25;
static size_t max_tablesize = 1LL<<25;
static size_t min_cachesize = 1LL<<16;
static size_t max_cachesize = 1LL<<16;
static bool cache_size_set = false;
static bool wgt_tab_fixed = false;      /* --wgt-tab-fixed */
static size_t min_wgt_tab_size = 1LL<<23;
static size_t max_wgt_tab_size = 1LL<<23;
static double tolerance = 1e-14;
static int wgt_table_type = COMP_HASHMAP;
static int wgt_norm_strat = NORM_L2;
static int wgt_inv_caching = -1;     /* -1: the library default, exact weights only */
/*
 * The merging rule: when are two edge weights the same table entry. Below
 * zero keeps the historical absolute rule; a relative tolerance selects the
 * hybrid rule, which compares relative to magnitude and collapses anything
 * smaller than zero_tolerance. See cmap.c.
 */
static int canon_policy = -1;        /* -1: follow --dd */
static uint64_t canon_interval = 100000;
static const char *canon_name = "always";
static double rel_tolerance = -1;
static double zero_tolerance = 1e-14;
static bool zero_tolerance_set = false;   /* did the user ask for one? */
static bool norm_strat_set = false;       /* did the user give -s? */
static bool force_absolute = false;       /* --merging=abs: keep the historical rule */
static bool node_tab_size_set = false;    /* was --node-tab-size given? */
static int  lim_tab_size_log2  = 0;       /* --lim-tab-size; 0 = derive from the node table */
static bool lim_stats = false;
static char *trace_file = NULL;   /* --trace: per-gate telemetry */
static FILE *trace_out = NULL;
typedef enum { DD_QMDD, DD_LIMDD, DD_LIMDD_HEUR, DD_BQD, DD_GLIMDD } dd_kind_t;
static dd_kind_t dd_kind = DD_QMDD;
static const char *dd_kind_name = "qmdd";
static bqd_family_t bqd_family_opt = BQD_FAMILY_SCALAR;   /* --bqd-family */
static const char *bqd_family_opt_name = "scalar";
static bool bqd_family_set = false;
static bqd_zero_rule_t bqd_zero_opt = BQD_ZERO_SM;          /* --bqd-zero, every family */
static bool bqd_zero_set = false;
static bool bqd_float_unsafe = false;                        /* --bqd-float=unsafe */
static limdd_group_spec_t glimdd_spec = { 0, 0, false };     /* --group, with -d glimdd */
static bool glimdd_spec_set = false;
static glimdd_algebra_t glimdd_algebra_opt = GLIMDD_ALGEBRA_AUTO;   /* --glimdd-algebra */
static bool glimdd_algebra_set = false;
static int reorder_qubits = 0;
static char* qasm_inputfile = NULL;
static char* json_outputfile = NULL;
/*
 * -v on the LIMDD and BQD arms: the amplitudes, in the order fprint_stats
 * prints them, taken before the diagram's tables are freed (up to
 * DECODE_MAX_QUBITS). The QMDD arm reads its state when it prints.
 */
#define DECODE_MAX_QUBITS 24     /* 2^24 weights, 128 MB */
static EVBDD_WGT *final_vector = NULL;

/*
 * --amp-sample and --amp-at: amplitudes of the final state at a few basis
 * states, so that two arms can be checked against each other on circuits too
 * wide to decode (DECODE_MAX_QUBITS). A point is a string of n characters 0/1,
 * character q the value of qubit q. One arm samples points from its own state
 * (by |amplitude|^2, so they are where the state lives) and the others read
 * the same points; benchmark/exactdd/amendment/amp_check.py compares them.
 */
#define AMP_MAX 1024
static int amp_sample = 0;                 /* --amp-sample=K */
static const char *amp_at_file = NULL;     /* --amp-at=FILE */
static char *amp_points[AMP_MAX];
static complex_t amp_values[AMP_MAX];
static size_t amp_count = 0;


static struct argp_option options[] =
{
    {"workers", 'w', "<workers>", 0, "Number of workers/threads (default=1)", 0},
    {"rseed", 'r', "<random-seed>", 0, "Set random seed", 0},
    {"norm-strat", 's', "<low|max|min|l2>", 0, "Edge weight normalization strategy", 0},
    {"edge-weight-type", 'e', "<float|qisq2>", 0, "Edge weight type (default float)", 0},
    {"tol", 't', "<tolerance>", 0, "Tolerance for deciding edge weights equal (default=1e-14)", 0},
    {"json", 'j', "<filename>", 0, "Write stats to given filename as json", 0},
    {"count-nodes", 'c', 0, 0, "Track maximum number of nodes", 0},
    {"cache-size", 1010, "<size>", 0, "log2 of the operation cache size, fixed; an entry takes 36 bytes, so 2^20 is 36 MB and 2^24 576 MB (default 16 with -d qmdd, 20 with -d limdd or limdd-heur; with -d bqd it starts at 20 and grows, up to 24, after a gate whose results fill a sixteenth of it)", 0},
    {"trace", 1013, "<filename>", 0, "Write per-gate telemetry as CSV: after every gate, the running T count, the node count, the LIMDD width and the largest algebraic weight in bits, the gate's wall-clock time in seconds, and, with -d bqd, whether the state had full support before the gate (1 or 0), which decides whether a diagonal gate takes the O(n) walk. This is what relates the theorems to a run -- width against 2^t, and coefficient size against the bound of Section 5 -- and shows which gates the time goes to. With -d qmdd the width and the support are left empty. Every row is written as it is made, so a run that is killed keeps the rows of the gates it finished.", 0},
    {"lim-stats", 1009, 0, 0, "For limdd: report the Pauli support of the high-edge LIM per level, to size an inline encoding", 0},
    {"count-qisq-size", 'q', 0, 0, "Count the number of bits of the largest qisq value", 0},
    {"calc-measurement-prob", 'm', 0, 0, "Calculate the probability on a specific outcome of the final state", 0},
    {"state-vector", 'v', 0, 0, "Also output the complete state vector. With -e qisq2 it is output a second time exactly, as state_vector_exact: per amplitude a + b sqrt2 + i(c + d sqrt2) the rationals [a, b, c, d], as strings", 0},
    {"node-tab-size", 1000, "<size>", 0, "log2 of max node table size (max 40)", 0},
    {"lim-tab-size", 1012, "<size>", 0, "With -d limdd, limdd-heur or bqd: log2 of the LIM table size. Default is four times the node table, and sixteen times with --bqd-family pauli. A LIMDD mints far more labels than it keeps, and so does a BQD with x or pauli labels, so this is what fills first on wide circuits; it has no QMDD counterpart, so raising it does not change how a QMDD is resourced. With --bqd-family x or pauli the Pauli-word table gets the same size, since there every label product can make a new word.", 0},
    {"wgt-tab-size", 1001, "<size>", 0, "log2 of max edge weigth table size (max 30 (23 if node table >2^30))", 0},
    {"wgt-tab-fixed", 1020, 0, 0, "Allocate the whole weight table (--wgt-tab-size) from the start, as -d limdd and -d bqd always do. Without it a QMDD's table starts at 2^23 and doubles at a collection, up to --wgt-tab-size. With --cache-size=20 it gives a QMDD the tables of a LIMDD, so that the two differ in nothing else.", 0},
    {"reorder", 1002, 0, 0, "Reorders the qubits once such that (most) controls occur before targets in the variable order.", 0},
    {"reorder-swaps", 1003, 0, 0, "Reorders the qubits such that all controls occur before targets (requires inserting SWAP gates).", 0},
    {"disable-inv-caching", 1004, 0, 0, "Disable storing inverse of MUL and DIV in cache.", 0},
    {"enable-inv-caching", 1016, 0, 0, "Store the inverse of MUL and DIV in the cache with float weights too, as before 17 Oct 2026. The default stores them for exact weights only: on floats an inverse entry returns what recomputing would not, so results changed with --wgt-tab-size.", 0},
    {"canon", 1008, "<always|never|ops:K|adaptive|lazy>", 0, "LIMDD only: when to apply the canonical form. always (default) canonicalises inside every operation; never leaves it off; ops:K rebuilds after every K node-building operations; adaptive tunes the interval by how much the last rebuild helped; lazy keeps one node per LIM class, as always does, but searches for the canonical label only when another node may share the class (same node counts, other labels).", 0},
    {"rel-tol", 1006, "<tolerance>", 0, "Relative tolerance; selects the hybrid merging rule (default: off for qmdd, --tol for limdd, which needs it)", 0},
    {"zero-tol", 1007, "<tolerance>", 0, "Zero-collapse tolerance for the hybrid merging rule (default: 1e-14 for qmdd, 0 for limdd, whose weights are legitimately tiny)", 0},
    {"merging", 1011, "<abs|hybrid>", 0, "Which merging rule to use, overriding the per-diagram default. abs is the historical single absolute tolerance (--tol); hybrid is relative plus zero-collapse. A LIMDD defaults to hybrid and needs --merging=abs to be held to the absolute rule; exact (qisq2) weights ignore both.", 0},
    {"dd", 'd', "<qmdd|limdd|limdd-heur|bqd>", 0, "Decision diagram to simulate with (default qmdd). limdd applies the full canonical form; limdd-heur skips the search for a canonical high-edge label and only divides the low label out, which is cheaper per node but stops nodes that are the same state up to a LIM from merging. bqd is the binary quotient diagram, with scalar labels unless --bqd-family picks others, on the LIMDD's gate set: the diagonal gates by the paper's O(n) algorithm while the state has full support, everything else by a recursion that is exact and has no size bound. It is meant for -e qisq2: float weights are refused unless --bqd-float=unsafe, since after a gate that can cancel amplitudes a rounding residue can move an amplitude by orders of magnitude. It has no norm or measurement algorithm, so -m and -v decode the state when it has at most 24 qubits and report -1 otherwise.", 0},
    {"bqd-family", 1014, "<scalar|x|pauli>", 0, "With -d bqd: the label family (default scalar). scalar labels an edge with a number c, the BQD above. x labels it with c X^t, a number and a translation of the domain, the X-BQD, so that a function and its translates share a node; pauli with c Z^s X^t, the Pauli-BQD, so that its sign patterns share it too. Both run the diagonal gates by the O(n) walk while the state has full support, and every other gate by the recursion on labelled edges, exact and without a size bound, under either zero rule (--bqd-zero). Fewer nodes do not make a faster run: a gate's cost follows the labelled cofactors it meets, which the diagram does not hold. Under sm, on a 16-qubit Clifford+T circuit of 500 gates x takes as long as the scalar family with two fifths of its nodes, and pauli two and a half times as long with less than a third; on a 20-qubit Clifford circuit of 400 gates x takes as long with a fifth of them, and pauli twice as long with a twenty-fifth. pauli mints far more labels, Pauli words and weights than the others: its LIM table defaults to sixteen times its node table, which defaults to 2^21, and it can need a larger --wgt-tab-size. On -e float (with --bqd-float=unsafe) both are more fragile than the scalar family: their canonical form also places every translation by comparing values with zero, and the pauli family compares arguments with [0, pi), which a rounding error decides either way for a real value.", 0},
    {"bqd-zero", 1015, "<sm|copy>", 0, "With -d bqd: what a node does where its low cofactor is zero, the zero rule (default sm, in every family). copy is the paper's def:bqd: every node stores its low cofactor and the ratio of the two, and where the low cofactor is zero the ratio holds a copy of the high one, so a gate that recurses on a node's stored edges has to multiply that part off again. sm, Shannon where misaligned, has no copy: a node whose high cofactor is zero wherever its low one is stores the ratio, as before, and any other node stores its two cofactors and says so in a tag. The two give the same diagram on every state of full support and on every state whose support is an affine subspace, the stabiliser states among them; elsewhere they differ, and on the circuits measured in the scalar family sm's has had no more nodes than copy's at the end of a run or at its peak, and between gates at most 7.5% more, on 21 of 17,721 states. Each rule has its own gate algorithms, so a timing of one against the other measures the rule and the algorithms together. On a state of full support the two hold one diagram and sm's recursion is still the faster one: it takes a gate through a node whose ratio does not depend on the gate's qubit without forming the high cofactor, and multiplies and divides two nodes that store ratios level by level. On clifford_T_circuit_20_700 copy spends 89% of its time on the 39 gates it meets on full support, and sm runs those 148 times faster. On a state with zeros no gate under sm makes a copy or multiplies one off, which adds to that. With a node table of 2^25, in the scalar family, hidden-shift_n30, which never has full support, fills it under copy and takes 1 s under sm, clifford_T_circuit_20_700 runs out of 900 s under copy and takes 50 s under sm, and rand_18_500, with 5 of 500 gates on full support, takes 20 s under copy and 1 s under sm. x and pauli have sm too: there a node's high cofactor is moved by its least point before its tag is decided, so a translation can turn a node of one kind into the other, and the two rules are again one diagram on full and affine supports. With the same table, rand_18_500 takes 0.9 s in x and 1.6 s in pauli under sm, and 61 s and 145 s under copy; hidden-shift_n30 takes 1.5 s and 2.0 s under sm, and copy reaches gate 325 and 301 of 431 in 900 s; clifford_T_circuit_20_700 takes 41 s and 48 s under sm, and copy reaches gate 681 and 654 of 700. On those three and ising_n16_s3, sm's diagram had more nodes than copy's after 7 of the 3,133 gates both rules ran, at most 7.1% more, and never a larger peak; on 36 smaller circuits it had neither a larger final count nor a larger peak in either family. copy is kept as the paper's definition and as a reference for the tests; speed work goes into sm only, so do not time copy against sm as two tuned rules.", 0},
    {"bqd-float", 1017, "<unsafe>", 0, "With -d bqd: run on float weights (-e float) all the same. Refused without it: the quotient rule divides by values a rounding residue can stand in for, and a weight that merges into 0 changes a node's kind, so after a gate that can cancel the state can be far off with no sign of it in the run; -e qisq2 is exact.", 0},
    {"amp-sample", 1018, "<K>", 0, "Sample K basis states from the final state, each with probability |amplitude|^2 (seeded by -r), and write them with their amplitudes into the JSON (amp_points, amp_values). qmdd and limdd; at most 1024.", 0},
    {"amp-at", 1019, "<file>", 0, "Write the final state's amplitudes at the basis states listed in FILE into the JSON: one string of 0s and 1s per line, character q the value of qubit q, or the JSON of a run with --amp-sample. Every diagram; checks an arm against another above the 24 qubits that are decoded.", 0},
    {"group", 1021, "<K,Q[,x]>", 0, "With -d glimdd, which needs it: the label group of the generalised LIMDD (arXiv 2609.35271), whose edges are labelled by the group G(K,Q) generated by the phases diag(1, w_Q) on every set of up to K+1 qubits (w_Q = exp(2 pi i/Q)), or with ',x' also the bit flips X, G(K,Q,X); (0,2,x) is the Pauli group. K is 0 to 6 and Q 1 to 65536; -e qisq2 takes a Q that divides 8. It takes every gate the QMDD arm takes: a gate in the group (x, y, z, s, t, cz, ccz, and p, rz, cp and crz at an angle in 2 pi Z/Q, as far as K allows) only changes the root label and adds no node, any other gate recurses. An angle of at most 20 pi in absolute value that is within 1e-12 of 2 pi j/m with m <= 2^16 is applied as that exact phase, on qisq2 weights too where it is exact, and any other angle as on the QMDD arm (floats only). A gate after a measurement is refused. -s l2 reads nodes at norm 1 on floats; -s max and min, --canon other than always (glimdd is always canonical) and --lim-stats are refused. The JSON reports the group, whether nodes are read at norm 1 (glimdd_l2), how many gates changed the root label only (root_label_gates) and how many recursed (recursive_gates), the nodes and the quasi-reduced nodes per level, and the counters of the gate operations. --lim-tab-size sizes its LIM table and its table of label bodies alike. -m, -v, --amp-sample and --amp-at work as on the LIMDD arm.", 0},
    {"glimdd-algebra", 1022, "<auto|sparse|k0>", 0, "With -d glimdd: the algebra of its labels. sparse is the general one, for every group. k0, for K = 0 and Q of 2, 4 or 8 only, with or without x, lets the routines that have one take a path of their own for digit sets of one qubit; the diagram, its labels and its amplitudes are sparse's, bit for bit. auto, the default, is k0 where k0 applies and sparse elsewhere. k0 at any other group stops the run (exit 1). The JSON's glimdd_algebra says which one the session ran.", 0},
    {0, 0, 0, 0, 0, 0}
};

/*
 * One decimal field of --group: digits only (no sign, no blank, which strtoul would
 * take), at most 5 of them, into *v; *s moves past it. False on anything else.
 */
static bool
parse_group_field(const char **s, uint32_t *v)
{
    uint32_t x = 0;
    int len = 0;
    while (**s >= '0' && **s <= '9' && len < 6) {
        x = 10 * x + (uint32_t)(**s - '0');
        (*s)++;
        len++;
    }
    *v = x;
    return len >= 1 && len <= 5;
}

/* --group=K,Q[,x]: 0 <= K <= 6 (the library's k + 1 <= 7), 1 <= Q <= 2^16, x or X. */
static bool
parse_group_spec(const char *s, limdd_group_spec_t *out)
{
    uint32_t k = 0, q = 0;
    bool x = false;
    if (!parse_group_field(&s, &k) || *s++ != ',') return false;
    if (!parse_group_field(&s, &q)) return false;
    if (*s == ',') {
        s++;
        if (*s != 'x' && *s != 'X') return false;
        s++;
        x = true;
    }
    if (*s != '\0' || k > 6 || q < 1 || q > (UINT32_C(1) << 16)) return false;
    out->k = k;
    out->q = q;
    out->x = x;
    return true;
}

static error_t
parse_opt(int key, char *arg, struct argp_state *state)
{
    switch (key) {
    case 'w':
        workers = atoi(arg);
        break;
    case 'r':
        rseed = atoi(arg);
        break;
    case 's':
        if (strcmp(arg, "low")==0) wgt_norm_strat = NORM_LOW;
        else if (strcmp(arg, "max")==0) wgt_norm_strat = NORM_MAX;
        else if (strcmp(arg, "min")==0) wgt_norm_strat = NORM_MIN;
        else if (strcasecmp(arg, "l2")==0) wgt_norm_strat = NORM_L2;
        else argp_usage(state);
        norm_strat_set = true;
        break;
    case 'e':
        if (strcmp(arg, "float")==0) wgt_table_type = COMP_HASHMAP;
        else if (strcasecmp(arg, "qisq2")==0) wgt_table_type = QISQ2_MAP;
        else argp_usage(state);
        break;
    case 't':
        tolerance = atof(arg);
        break;
    case 'j':
        json_outputfile = arg;
        break;
    case 'c':
        count_nodes = true;
        break;
    case 1009:
        lim_stats = true;
        break;
    case 1013:
        trace_file = arg;
        break;
    case 1012:
        if (atoi(arg) > 40) argp_usage(state);
        lim_tab_size_log2 = atoi(arg);
        break;
    case 1011:
        if (strcasecmp(arg, "abs")==0 || strcasecmp(arg, "absolute")==0) force_absolute = true;
        else if (strcasecmp(arg, "hybrid")==0) force_absolute = false;
        else argp_usage(state);
        break;
    case 1010:
        if (atoi(arg) > 30) argp_usage(state);
        min_cachesize = max_cachesize = 1LL<<(atoi(arg));
        cache_size_set = true;
        break;
    case 'q':
        count_qisq2_size = true;
        break;
    case 'm':
        calc_measurement_prob = true;
        break;
    case 'v':
        output_vector = true;
        break;
    case 1000:
        if (atoi(arg) > 40) argp_usage(state);
        max_tablesize = 1LL<<(atoi(arg));
        node_tab_size_set = true;
        break;
    case 1001:
        if (atoi(arg) > 30) argp_usage(state);
        max_wgt_tab_size = 1LL<<(atoi(arg));
        break;
    case 1002:
        reorder_qubits = 1;
        break;
    case 1003:
        reorder_qubits = 2;
        break;
    case 1004:
        wgt_inv_caching = 0;
        break;
    case 1016:
        wgt_inv_caching = 1;
        break;
    case 1008:
        canon_name = arg;
        if (strcmp(arg, "always") == 0) canon_policy = LIMDD_CANON_ALWAYS;
        else if (strcmp(arg, "never") == 0) canon_policy = LIMDD_CANON_MANUAL;
        else if (strcmp(arg, "adaptive") == 0) canon_policy = LIMDD_CANON_ADAPTIVE;
        else if (strcmp(arg, "lazy") == 0) canon_policy = LIMDD_CANON_LAZY;
        else if (strncmp(arg, "ops:", 4) == 0) {
            canon_policy = LIMDD_CANON_OPS;
            canon_interval = (uint64_t) atoll(arg + 4);
            if (canon_interval == 0) argp_error(state, "--canon=ops:K needs K > 0");
        }
        else argp_error(state, "unknown canonization policy '%s'", arg);
        break;
    case 1006:
        rel_tolerance = atof(arg);
        break;
    case 1007:
        zero_tolerance = atof(arg);
        zero_tolerance_set = true;
        break;
    case 'd':
        dd_kind_name = arg;
        if (strcmp(arg, "qmdd") == 0)             dd_kind = DD_QMDD;
        else if (strcmp(arg, "limdd") == 0)       dd_kind = DD_LIMDD;
        else if (strcmp(arg, "limdd-heur") == 0)  dd_kind = DD_LIMDD_HEUR;
        else if (strcmp(arg, "bqd") == 0)         dd_kind = DD_BQD;
        else if (strcmp(arg, "glimdd") == 0)      dd_kind = DD_GLIMDD;
        else argp_error(state, "unknown dd type '%s'", arg);
        break;
    case 1014:
        bqd_family_opt_name = arg;
        bqd_family_set = true;
        if (strcmp(arg, "scalar") == 0)      bqd_family_opt = BQD_FAMILY_SCALAR;
        else if (strcmp(arg, "x") == 0)      bqd_family_opt = BQD_FAMILY_X;
        else if (strcmp(arg, "pauli") == 0)  bqd_family_opt = BQD_FAMILY_PAULI;
        else argp_error(state, "unknown bqd family '%s'", arg);
        break;
    case 1015:
        bqd_zero_set = true;
        if (strcmp(arg, "sm") == 0)         bqd_zero_opt = BQD_ZERO_SM;
        else if (strcmp(arg, "copy") == 0)  bqd_zero_opt = BQD_ZERO_COPY;
        else argp_error(state, "unknown bqd zero rule '%s'", arg);
        break;
    case 1017:
        if (strcmp(arg, "unsafe") == 0) bqd_float_unsafe = true;
        else argp_error(state, "--bqd-float takes 'unsafe', not '%s'", arg);
        break;
    case 1018:
        amp_sample = atoi(arg);
        if (amp_sample < 1 || amp_sample > AMP_MAX) argp_error(state, "--amp-sample takes 1 to %d", AMP_MAX);
        break;
    case 1019:
        amp_at_file = arg;
        break;
    case 1020:
        wgt_tab_fixed = true;
        break;
    case 1021:
        if (!parse_group_spec(arg, &glimdd_spec))
            argp_error(state, "--group takes K,Q or K,Q,x with 0 <= K <= 6 and 1 <= Q <= 65536, not '%s'", arg);
        glimdd_spec_set = true;
        break;
    case 1022:
        if (strcmp(arg, "auto") == 0)        glimdd_algebra_opt = GLIMDD_ALGEBRA_AUTO;
        else if (strcmp(arg, "sparse") == 0) glimdd_algebra_opt = GLIMDD_ALGEBRA_SPARSE;
        else if (strcmp(arg, "k0") == 0)     glimdd_algebra_opt = GLIMDD_ALGEBRA_K0;
        else argp_error(state, "--glimdd-algebra takes auto, sparse or k0, not '%s'", arg);
        glimdd_algebra_set = true;
        break;
    case ARGP_KEY_ARG:
        if (state->arg_num >= 1) argp_usage(state);
        qasm_inputfile = arg;
        break;
    case ARGP_KEY_END:
        if (state->arg_num < 1) argp_usage(state);
        if (bqd_family_set && dd_kind != DD_BQD) argp_error(state, "--bqd-family needs -d bqd");
        if (bqd_zero_set && dd_kind != DD_BQD) argp_error(state, "--bqd-zero needs -d bqd");
        if (bqd_float_unsafe && dd_kind != DD_BQD) argp_error(state, "--bqd-float needs -d bqd");
        if (amp_sample && amp_at_file) argp_error(state, "--amp-sample and --amp-at exclude each other");
        if (amp_sample && dd_kind == DD_BQD)
            argp_error(state, "--amp-sample needs -d qmdd, limdd or limdd-heur; sample with one of those and pass its JSON to --amp-at");
        if (dd_kind == DD_BQD && wgt_table_type != QISQ2_MAP && !bqd_float_unsafe)
            argp_error(state, "-d bqd on float weights can give a wrong state with no sign of "
                              "it; use -e qisq2, or --bqd-float=unsafe to run it all the same");
        if (glimdd_spec_set && dd_kind != DD_GLIMDD) argp_error(state, "--group needs -d glimdd");
        /* k0 at a group where it does not apply is the session's init's to refuse. */
        if (glimdd_algebra_set && dd_kind != DD_GLIMDD) argp_error(state, "--glimdd-algebra needs -d glimdd");
        if (dd_kind == DD_GLIMDD) {
            if (!glimdd_spec_set)
                argp_error(state, "-d glimdd needs --group=K,Q[,x], the label group G(K,Q) or G(K,Q,X)");
            if (wgt_table_type == QISQ2_MAP && 8 % glimdd_spec.q != 0)
                argp_error(state, "-d glimdd on qisq2 weights takes a Q that divides 8, not Q = %u: "
                                  "the powers of w_Q are not exact there", glimdd_spec.q);
            if (canon_policy >= 0 && canon_policy != LIMDD_CANON_ALWAYS)
                argp_error(state, "-d glimdd is canonical in every operation; --canon=%s is for -d limdd",
                           canon_name);
            if (norm_strat_set && (wgt_norm_strat == NORM_MAX || wgt_norm_strat == NORM_MIN))
                argp_error(state, "-d glimdd normalises low or l2 (-s l2, floats only), not max or min");
            if (lim_stats) argp_error(state, "--lim-stats reads Pauli LIMs; it needs -d limdd or limdd-heur");
        }
        break;
    default:
        return ARGP_ERR_UNKNOWN;
    }
    return 0;
}
static struct argp argp = { options, parse_opt, "<qasm_file>", 0, 0, 0, 0 };

/*********************</Arguments (configured via argp)>***********************/


// NOTE: If there are only measurements at the end of the circuit, 'final_nodes' 
// and 'norm' will contain the node count and the norm of the state QMDD before
// the measurements.
typedef struct stats_s {
    uint64_t applied_gates;
    uint64_t final_nodes;
    uint64_t max_nodes;
    uint64_t t_count;        /* T and Tdg gates applied */
    uint64_t final_width;    /* LIMDD only */
    uint64_t max_width;
    uint64_t final_qisq_size;
    uint64_t max_qisq_size;
    /* LIMDD only, of the final diagram: nodes per level, and nodes per level
     * of its quasi-reduced form, n_levels of each (limdd_quasi_counts); NULL
     * on the other arms */
    size_t  *final_level_stored;
    size_t  *final_level_quasi;
    uint32_t n_levels;
    uint64_t final_nodes_quasi;  /* the sum of final_level_quasi */
    uint64_t limdd_collections;  /* LIMDD and BQD only: limdd_gc runs between gates */
    uint64_t final_cache_size;   /* the operation cache's size at the end, which the BQD grows */
    uint64_t shots;
    double simulation_time;
    double norm;
    double normed_prob;
    double unnormed_prob;
    double first_qubit_prob;
    QMDD final_state;
    /* -d glimdd only: QASM gates applied as root labels only, and the others
     * but id; the largest quasi-reduced total with -c; the occupancy of the
     * body, LIM and stab tables at the end; the gate operations' counters;
     * whether the session reads nodes at norm 1 (limdd_get_l2); the algebra
     * the session resolved (glimdd_session.alg) */
    uint64_t root_label_gates;
    uint64_t recursive_gates;
    uint64_t max_nodes_quasi;
    size_t   glimdd_cells[3];
    glimdd_gstats_t glimdd_counters;
    bool     glimdd_l2;
    glimdd_algebra_t glimdd_algebra;
} stats_t;
stats_t stats;


/* JSON has no NaN or infinity, which a float BQD can reach once a ratio is
 * taken over a rounding residue: those print as null. */
static void
fprint_json_double(FILE *stream, const char *fmt, double v)
{
    if (isfinite(v)) fprintf(stream, fmt, v);
    else fprintf(stream, "null");
}

/* One count per level, as a JSON array; [] where there are none. */
static void
fprint_json_levels(FILE *stream, const char *name, const size_t *counts, uint32_t n)
{
    fprintf(stream, "    \"%s\": [", name);
    for (uint32_t i = 0; counts != NULL && i < n; i++)
        fprintf(stream, "%s%zu", i ? ", " : "", counts[i]);
    fprintf(stream, "],\n");
}

/* -v with -e qisq2: an amplitude a + b sqrt2 + i(c + d sqrt2) exactly, as
 * the four rationals [a, b, c, d], in strings, which JSON numbers cannot be. */
static void
fprint_json_qisq2(FILE *stream, EVBDD_WGT w)
{
    qisq2_t *x = weight_qisq2_malloc();
    weight_value(w, x);
    fprintf(stream, "[\"");
    mpq_out_str(stream, 10, x->a); fprintf(stream, "\", \"");
    mpq_out_str(stream, 10, x->b); fprintf(stream, "\", \"");
    mpq_out_str(stream, 10, x->c); fprintf(stream, "\", \"");
    mpq_out_str(stream, 10, x->d); fprintf(stream, "\"]");
    weight_qisq2_free(x);
}

/*
 * The keys of -d glimdd, on every arm: -1, false, "n/a" or null where the arm
 * has no such thing, so that one reader takes every arm's JSON.
 */
static void
fprint_glimdd_stats(FILE *stream)
{
    const bool g = dd_kind == DD_GLIMDD;
    fprintf(stream, "    \"group_k\": %d,\n", g ? (int)glimdd_spec.k : -1);
    fprintf(stream, "    \"group_q\": %ld,\n", g ? (long)glimdd_spec.q : -1L);
    fprintf(stream, "    \"group_x\": %s,\n", g && glimdd_spec.x ? "true" : "false");
    /* the algebra as the session resolved it: sparse or k0 */
    fprintf(stream, "    \"glimdd_algebra\": \"%s\",\n", g ? glimdd_algebra_name(stats.glimdd_algebra) : "n/a");
    /* -s l2 as the session took it: false on qisq2, which falls back to low */
    fprintf(stream, "    \"glimdd_l2\": %s,\n", g && stats.glimdd_l2 ? "true" : "false");
    if (g) {
        fprintf(stream, "    \"root_label_gates\": %" PRIu64 ",\n", stats.root_label_gates);
        fprintf(stream, "    \"recursive_gates\": %" PRIu64 ",\n", stats.recursive_gates);
    } else {
        fprintf(stream, "    \"root_label_gates\": -1,\n");
        fprintf(stream, "    \"recursive_gates\": -1,\n");
    }
    if (g && count_nodes)
        fprintf(stream, "    \"max_nodes_quasi\": %" PRIu64 ",\n", stats.max_nodes_quasi);
    else
        fprintf(stream, "    \"max_nodes_quasi\": -1,\n");
    static const char *const cells[3] = { "glimdd_body_cells", "glimdd_lim_cells", "glimdd_stab_cells" };
    for (int i = 0; i < 3; i++) {
        if (g) fprintf(stream, "    \"%s\": %zu,\n", cells[i], stats.glimdd_cells[i]);
        else fprintf(stream, "    \"%s\": -1,\n", cells[i]);
    }
    if (!g) {
        fprintf(stream, "    \"glimdd_counters\": null,\n");
        return;
    }
    fprintf(stream, "    \"glimdd_counters\": {");
    const char *sep = "";
#define FPRINT_GLIMDD_COUNTER(f)                                                       \
    fprintf(stream, "%s\"%s\": %" PRIu64, sep, #f, stats.glimdd_counters.f);          \
    sep = ", ";
    GLIMDD_GSTATS_FIELDS(FPRINT_GLIMDD_COUNTER)
#undef FPRINT_GLIMDD_COUNTER
    fprintf(stream, "},\n");
}

void fprint_stats(FILE *stream, quantum_circuit_t* circuit)
{
    fprintf(stream, "{\n");
    fprintf(stream, "  \"measurement_results\": {\n");
    fprintf(stream, "    \""); fprint_creg(stream, circuit); fprintf(stream, "\": 1\n");
    fprintf(stream, "  },\n");
    if (output_vector && (dd_kind == DD_QMDD || final_vector != NULL))
    {
        fprintf(stream, "  \"state_vector\": [\n");
        for (int k = 0; k < (1<<(circuit->qreg_size)); k++) {
            bool *x = int_to_bitarray(k, circuit->qreg_size, !(circuit->reversed_qubit_order));
            const complex_t c = (dd_kind == DD_QMDD)
                ? qmdd_get_amplitude(stats.final_state, x, circuit->qreg_size)
                : weight_as_complex(final_vector[k]);
            fprintf(stream, "    [\n");
            fprintf(stream, "      "); fprint_json_double(stream, "%.16lf", c.r);
            fprintf(stream, ",\n      "); fprint_json_double(stream, "%.16lf", c.i);
            fprintf(stream, "\n");
            if (k == (1<<(circuit->qreg_size))-1)
                fprintf(stream, "    ]\n");
            else
                fprintf(stream, "    ],\n");
            free(x);
        }
        fprintf(stream, "  ],\n");
        if (wgt_table_type == QISQ2_MAP) {
            fprintf(stream, "  \"state_vector_exact\": [\n");
            for (int k = 0; k < (1<<(circuit->qreg_size)); k++) {
                bool *x = int_to_bitarray(k, circuit->qreg_size, !(circuit->reversed_qubit_order));
                EVBDD_WGT w;
                if (dd_kind == DD_QMDD) {
                    /* as qmdd_get_amplitude_qisq2 */
                    reverse_bit_array(x, circuit->qreg_size);
                    w = evbdd_getvalue(stats.final_state, x);
                } else {
                    w = final_vector[k];
                }
                fprintf(stream, "    ");
                fprint_json_qisq2(stream, w);
                fprintf(stream, k == (1<<(circuit->qreg_size))-1 ? "\n" : ",\n");
                free(x);
            }
            fprintf(stream, "  ],\n");
        }
    }
    if (amp_count > 0) {
        fprintf(stream, "  \"amp_points\": [");
        for (size_t k = 0; k < amp_count; k++)
            fprintf(stream, "%s\"%s\"", k ? ", " : "", amp_points[k]);
        fprintf(stream, "],\n  \"amp_values\": [");
        for (size_t k = 0; k < amp_count; k++) {
            fprintf(stream, "%s[", k ? ", " : "");
            fprint_json_double(stream, "%.17g", amp_values[k].r);
            fprintf(stream, ", ");
            fprint_json_double(stream, "%.17g", amp_values[k].i);
            fprintf(stream, "]");
        }
        fprintf(stream, "],\n");
    }
    fprintf(stream, "  \"statistics\": {\n");
    fprintf(stream, "    \"applied_gates\": %" PRIu64 ",\n", stats.applied_gates);
    fprintf(stream, "    \"benchmark\": \"%s\",\n", circuit->name);
    fprintf(stream, "    \"final_nodes\": %" PRIu64 ",\n", stats.final_nodes);
    fprintf(stream, "    \"max_nodes\": %" PRIu64 ",\n", stats.max_nodes);
    fprintf(stream, "    \"t_count\": %" PRIu64 ",\n", stats.t_count);
    fprintf(stream, "    \"final_width\": %" PRIu64 ",\n", stats.final_width);
    fprintf(stream, "    \"max_width\": %" PRIu64 ",\n", stats.max_width);
    fprintf(stream, "    \"final_qisq_size\": %" PRIu64 ",\n", stats.final_qisq_size);
    fprintf(stream, "    \"max_qisq_size\": %" PRIu64 ",\n", stats.max_qisq_size);
    fprint_json_levels(stream, "final_level_stored", stats.final_level_stored, stats.n_levels);
    fprint_json_levels(stream, "final_level_quasi", stats.final_level_quasi, stats.n_levels);
    if (stats.final_level_quasi != NULL)
        fprintf(stream, "    \"final_nodes_quasi\": %" PRIu64 ",\n", stats.final_nodes_quasi);
    else
        fprintf(stream, "    \"final_nodes_quasi\": -1,\n");
    fprintf(stream, "    \"limdd_collections\": %" PRIu64 ",\n", stats.limdd_collections);
    fprintf(stream, "    \"n_qubits\": %d,\n", circuit->qreg_size);
    fprintf(stream, "    \"norm\": "); fprint_json_double(stream, "%.5e", stats.norm); fprintf(stream, ",\n");
    fprintf(stream, "    \"unnormed_measurement_prob\": "); fprint_json_double(stream, "%.5e", stats.unnormed_prob); fprintf(stream, ",\n");
    fprintf(stream, "    \"normed_measurement_prob\": "); fprint_json_double(stream, "%.5e", stats.normed_prob); fprintf(stream, ",\n");
    fprintf(stream, "    \"first_qubit_measurement_prob\": "); fprint_json_double(stream, "%.5e", stats.first_qubit_prob); fprintf(stream, ",\n");
    fprintf(stream, "    \"reorder\": %d,\n", reorder_qubits);
    fprintf(stream, "    \"seed\": %d,\n", rseed);
    fprintf(stream, "    \"shots\": %" PRIu64 ",\n", stats.shots);
    fprintf(stream, "    \"simulation_time\": %lf,\n", stats.simulation_time);
    fprintf(stream, "    \"tolerance\": %.5e,\n", tolerance);
    fprintf(stream, "    \"wgt_inv_caching\": %d,\n", (int)wgt_get_inverse_caching());
    fprintf(stream, "    \"dd\": \"%s\",\n", dd_kind_name);
    fprintf(stream, "    \"canon\": \"%s\",\n", canon_name);
    fprintf(stream, "    \"bqd_family\": \"%s\",\n", dd_kind == DD_BQD ? bqd_family_opt_name : "n/a");
    fprintf(stream, "    \"bqd_zero\": \"%s\",\n",
            dd_kind == DD_BQD ? bqd_zero_rule_name(bqd_zero_opt) : "n/a");
    fprintf(stream, "    \"merging_rule\": \"%s\",\n",
            rel_tolerance >= 0 ? "hybrid" : "absolute");
    fprintf(stream, "    \"rel_tol\": %.5e,\n", rel_tolerance);
    fprintf(stream, "    \"zero_tol\": %.5e,\n", zero_tolerance);
    fprintf(stream, "    \"wgt_norm_strat\": %d,\n", wgt_norm_strat);
    fprintf(stream, "    \"wgt_type\": %d,\n", wgt_table_type);
    fprintf(stream, "    \"min_node_tab_size\": %" PRId64 ",\n", min_tablesize);
    fprintf(stream, "    \"max_node_tab_size\": %" PRId64 ",\n", max_tablesize);
    fprintf(stream, "    \"min_wgt_tab_size\": %" PRId64 ",\n", min_wgt_tab_size);
    fprintf(stream, "    \"max_wgt_tab_size\": %" PRId64 ",\n", max_wgt_tab_size);
    fprintf(stream, "    \"min_cache_size\": %zu,\n", min_cachesize);
    fprintf(stream, "    \"max_cache_size\": %zu,\n", max_cachesize);
    fprintf(stream, "    \"final_cache_size\": %" PRIu64 ",\n", stats.final_cache_size);
    fprint_glimdd_stats(stream);
    fprintf(stream, "    \"workers\": %d\n", workers);
    fprintf(stream, "  }\n");
    fprintf(stream, "}\n");
}

static double
wctime()
{
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return (tv.tv_sec + 1E-6 * tv.tv_usec);
}

/**
 * Here we match the name of a gate in QASM to
 * the GATEID 
 */
QMDD apply_gate(QMDD state, quantum_op_t* gate, BDDVAR nqubits)
{
    // TODO: move this relation between parsed quantum_op and internal gate
    // somewhere else?
    stats.applied_gates++;

  if (strcmp(gate->name, "id") == 0) {
        stats.applied_gates--;
        return state;
    }
    else if (strcmp(gate->name, "x") == 0) {
        return qmdd_gate(state, GATEID_X, gate->targets[0]);
    }
    else if (strcmp(gate->name, "y") == 0) {
        return qmdd_gate(state, GATEID_Y, gate->targets[0]);
    }
    else if (strcmp(gate->name, "z") == 0) {
        return qmdd_gate(state, GATEID_Z, gate->targets[0]);
    }
    else if (strcmp(gate->name, "h") == 0) {
        return qmdd_gate(state, GATEID_H, gate->targets[0]);
    }
    else if (strcmp(gate->name, "s") == 0) {
        return qmdd_gate(state, GATEID_S, gate->targets[0]);
    }
    else if (strcmp(gate->name, "sdg") == 0) {
        return qmdd_gate(state, GATEID_Sdag, gate->targets[0]);
    }
    else if (strcmp(gate->name, "t") == 0) {
        stats.t_count++;   /* counted on both paths: it is a property of the
                            * circuit, and the bounds are stated in terms of it */
        return qmdd_gate(state, GATEID_T, gate->targets[0]);
    }
    else if (strcmp(gate->name, "tdg") == 0) {
        stats.t_count++;
        return qmdd_gate(state, GATEID_Tdag, gate->targets[0]);
    }
    else if (strcmp(gate->name, "sx") == 0) {
        return qmdd_gate(state, GATEID_sqrtX, gate->targets[0]);
    }
    else if (strcmp(gate->name, "sxdg") == 0) {
        return qmdd_gate(state, GATEID_sqrtXdag, gate->targets[0]);
    }
    else if (strcmp(gate->name, "rx") == 0) {
        return qmdd_gate(state, GATEID_Rx(gate->angle[0]), gate->targets[0]);
    }
    else if (strcmp(gate->name, "ry") == 0) {
        return qmdd_gate(state, GATEID_Ry(gate->angle[0]), gate->targets[0]);
    }
    else if (strcmp(gate->name, "rz") == 0) {
        return qmdd_gate(state, GATEID_Rz(gate->angle[0]), gate->targets[0]);
    }
    else if (strcmp(gate->name, "p") == 0) {
        return qmdd_gate(state, GATEID_Phase(gate->angle[0]), gate->targets[0]);
    }
    else if (strcmp(gate->name, "u2") == 0) {
        fl_t pi_over_2 = flt_acos(0.0);
        return qmdd_gate(state, GATEID_U(pi_over_2, gate->angle[0], gate->angle[1]), gate->targets[0]);
    }
    else if (strcmp(gate->name, "u") == 0) {
        return qmdd_gate(state, GATEID_U(gate->angle[0], gate->angle[1], gate->angle[2]), gate->targets[0]);
    }
    else if (strcmp(gate->name, "cx") == 0) {
        return qmdd_cgate(state, GATEID_X, gate->ctrls[0], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "cy") == 0) {
        return qmdd_cgate(state, GATEID_Y, gate->ctrls[0], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "cz") == 0) {
        return qmdd_cgate(state, GATEID_Z, gate->ctrls[0], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "ch") == 0) {
        return qmdd_cgate(state, GATEID_H, gate->ctrls[0], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "csx") == 0) {
        return qmdd_cgate(state, GATEID_sqrtX, gate->ctrls[0], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "crx") == 0) {
        return qmdd_cgate(state, GATEID_Rx(gate->angle[0]), gate->ctrls[0], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "cry") == 0) {
        return qmdd_cgate(state, GATEID_Ry(gate->angle[0]), gate->ctrls[0], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "crz") == 0) {
        return qmdd_cgate(state, GATEID_Rz(gate->angle[0]), gate->ctrls[0], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "cp") == 0) {
        return qmdd_cgate(state, GATEID_Phase(gate->angle[0]), gate->ctrls[0], gate->targets[0], nqubits);
    }
    /*
     * cs, csdg and ccz are level-3 diagonal gates that every arm applies as
     * one gate. Their T-count is that of the ancilla-free Clifford+T
     * decomposition, 3 for a controlled S and 7 for a CCZ, so that t_count
     * stays the T-count of the circuit and the bounds stated in it apply.
     */
    else if (strcmp(gate->name, "cs") == 0 || strcmp(gate->name, "csdg") == 0) {
        stats.t_count += 3;
        return qmdd_cgate(state, gate->name[2] == 'd' ? GATEID_Sdag : GATEID_S,
                          gate->ctrls[0], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "ccz") == 0) {
        stats.t_count += 7;
        return qmdd_cgate2(state, GATEID_Z, gate->ctrls[0], gate->ctrls[1], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "cu") == 0) {
        return qmdd_cgate(state, GATEID_U(gate->angle[0], gate->angle[1], gate->angle[2]), gate->ctrls[0], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "ccx") == 0) {
        return qmdd_cgate2(state, GATEID_X, gate->ctrls[0], gate->ctrls[1], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "c3x") == 0) {
        return qmdd_cgate3(state, GATEID_X, gate->ctrls[0], gate->ctrls[1], gate->ctrls[2], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "c3sx") == 0) {
        return qmdd_cgate3(state, GATEID_sqrtX, gate->ctrls[0], gate->ctrls[1], gate->ctrls[2], gate->targets[0], nqubits);
    }
    else if (strcmp(gate->name, "swap") == 0) {
        // no native SWAP gates in Q-Sylvan
        stats.applied_gates += 4;
        return qmdd_circuit_swap(state, gate->targets[0], gate->targets[1]);
    }
    else if (strcmp(gate->name, "cswap") == 0) {
        // no native CSWAP gates in Q-Sylvan
        stats.applied_gates += 4;
        // CCNOT
        state = qmdd_cgate2(state, GATEID_X, gate->ctrls[0], gate->targets[0], gate->targets[1], nqubits);
        // upside down CCNOT (equivalent)
        state = qmdd_cgate(state, GATEID_H, gate->ctrls[0], gate->targets[0], nqubits);
        state = qmdd_cgate2(state, GATEID_Z, gate->ctrls[0], gate->targets[0], gate->targets[1], nqubits);
        state = qmdd_cgate(state, GATEID_H, gate->ctrls[0], gate->targets[0], nqubits);
        // CCNOT
        state = qmdd_cgate2(state, GATEID_X, gate->ctrls[0], gate->targets[0], gate->targets[1], nqubits);

        return state;
    }
    else if (strcmp(gate->name, "rccx") == 0) {
        // no native RCCX (simplified Toffoli) gates in Q-Sylvan
        stats.applied_gates += 3;
        state = qmdd_cgate2(state, GATEID_X, gate->ctrls[0], gate->ctrls[1], gate->targets[0], nqubits);
        state = qmdd_gate(state, GATEID_X, gate->ctrls[1]);
        state = qmdd_cgate2(state, GATEID_Z, gate->ctrls[0], gate->ctrls[1], gate->targets[0], nqubits);
        state = qmdd_gate(state, GATEID_X, gate->ctrls[1]);
        return state;
    }
    else if (strcmp(gate->name, "rzz") == 0 ) {
        // no native RZZ gates in Q-Sylvan
        stats.applied_gates += 2;
        state = qmdd_cgate(state, GATEID_X, gate->targets[0], gate->targets[1], nqubits);
        state = qmdd_gate(state, GATEID_Phase(gate->angle[0]), gate->targets[1]);
        state = qmdd_cgate(state, GATEID_X, gate->targets[0], gate->targets[1], nqubits);
        return state;
    }
    else if (strcmp(gate->name, "rxx") == 0) {
        // no native RXX gates in Q-Sylvan
        fl_t pi = flt_acos(0.0) * 2;
        stats.applied_gates += 6;
        state = qmdd_gate(state, GATEID_U(pi/2.0, gate->angle[0], 0), gate->targets[0]);
        state = qmdd_gate(state, GATEID_H, gate->targets[1]);
        state = qmdd_cgate(state, GATEID_X, gate->targets[0], gate->targets[1], nqubits);
        state = qmdd_gate(state, GATEID_Phase(-(gate->angle[0])), gate->targets[1]);
        state = qmdd_cgate(state, GATEID_X, gate->targets[0], gate->targets[1], nqubits);
        state = qmdd_gate(state, GATEID_H, gate->targets[1]);
        state = qmdd_gate(state, GATEID_U(pi/2.0, -pi, pi - gate->angle[0]), gate->targets[0]);
        return state;
    }
    else {
        fprintf(stderr, "Gate '%s' currently unsupported\n", gate->name);
        return state;
    }
}


QMDD measure(QMDD state, quantum_op_t *meas, quantum_circuit_t* circuit)
{
    double p;
    int m;
    printf("measure qubit %d, store result in creg[%d]\n", meas->targets[0], meas->meas_dest);
    qmdd_measure_qubit(state, meas->targets[0], circuit->qreg_size, &m, &p);
    circuit->creg[meas->meas_dest] = m;
    return state;
}



/* --- LIMDD and BQD simulation ------------------------------------------- */

/*
 * The two diagrams are called the same way: a BQD edge is a LIMDD edge, and
 * qsylvan_bqd_gates.h has the signatures of limdd_gate, limdd_cgate,
 * limdd_cgate_either and limdd_swap. So one dispatch serves both, through
 * this table, and the two arms differ only in how they start, what they do
 * between gates and what they can report at the end.
 */
typedef struct {
    const char *name;
    LIMDD (*gate)(LIMDD e, uint32_t gateid, uint32_t target, uint32_t n);
    /* the controls as a list of k qubits, so that a control can be any
     * qubit: a 64-bit mask stops at qubit 63 */
    LIMDD (*cgate)(LIMDD e, uint32_t gateid, const uint32_t *controls, uint32_t k,
                   uint32_t target, uint32_t n);
    LIMDD (*cgate_either)(LIMDD e, uint32_t gateid, uint32_t c, uint32_t t, uint32_t n, bool *ok);
    LIMDD (*swap)(LIMDD e, uint32_t a, uint32_t b, uint32_t n);
} dd_gate_ops_t;

static LIMDD op_limdd_gate(LIMDD e, uint32_t g, uint32_t t, uint32_t n) { return limdd_gate(e, g, t, n); }
static LIMDD op_limdd_cgate(LIMDD e, uint32_t g, const uint32_t *c, uint32_t k, uint32_t t, uint32_t n)
{
    return limdd_cgate_list(e, g, limdd_control_list(c, k), t, n);
}
static LIMDD op_bqd_gate(LIMDD e, uint32_t g, uint32_t t, uint32_t n) { return bqd_gate(e, g, t, n); }
static LIMDD op_bqd_cgate(LIMDD e, uint32_t g, const uint32_t *c, uint32_t k, uint32_t t, uint32_t n)
{
    uint64_t m = 0;   /* a BQD has at most 63 qubits */
    for (uint32_t i = 0; i < k; i++) m |= UINT64_C(1) << c[i];
    return bqd_cgate(e, g, m, t, n);
}

static const dd_gate_ops_t LIMDD_GATES = { "limdd", op_limdd_gate, op_limdd_cgate, limdd_cgate_either, limdd_swap };
static const dd_gate_ops_t BQD_GATES   = { "bqd",   op_bqd_gate,   op_bqd_cgate,   bqd_cgate_either,   bqd_swap };

/**
 * The Clifford+T gate set, which is what the LIMDD and BQD paths support.
 *
 * Arbitrary-angle rotations are deliberately absent. With floating point
 * weights they would work, but the point of running LIMDDs here is to pair
 * them with exact coefficients, and e^(i*theta) is in Q[i,sqrt2] only for
 * theta a multiple of pi/4. Refusing is better than quietly producing a
 * number whose exactness is a fiction.
 *
 * Returns false and leaves *state alone if the gate is not supported.
 */
static bool
dd_apply_gate(const dd_gate_ops_t *dd, LIMDD *state, quantum_op_t *gate, BDDVAR nqubits)
{
    const uint32_t t = gate->targets[0];
    uint32_t id = 0;
    stats.applied_gates++;

    if      (strcmp(gate->name, "id")   == 0) return true;
    else if (strcmp(gate->name, "x")    == 0) id = GATEID_X;
    else if (strcmp(gate->name, "y")    == 0) id = GATEID_Y;
    else if (strcmp(gate->name, "z")    == 0) id = GATEID_Z;
    else if (strcmp(gate->name, "h")    == 0) id = GATEID_H;
    else if (strcmp(gate->name, "s")    == 0) id = GATEID_S;
    else if (strcmp(gate->name, "sdg")  == 0) id = GATEID_Sdag;
    else if (strcmp(gate->name, "t")    == 0) id = GATEID_T;
    else if (strcmp(gate->name, "tdg")  == 0) id = GATEID_Tdag;
    else if (strcmp(gate->name, "swap") == 0) {
        *state = dd->swap(*state, gate->targets[0], gate->targets[1], nqubits);
        return true;
    }
    else if (strcmp(gate->name, "cx")   == 0 || strcmp(gate->name, "cy") == 0 ||
             strcmp(gate->name, "cz")   == 0 || strcmp(gate->name, "ch") == 0) {
        const uint32_t cid = (gate->name[1] == 'x') ? GATEID_X
                           : (gate->name[1] == 'y') ? GATEID_Y
                           : (gate->name[1] == 'z') ? GATEID_Z : GATEID_H;
        bool ok;
        *state = dd->cgate_either(*state, cid, gate->ctrls[0], t, nqubits, &ok);
        if (!ok) {
            fprintf(stderr, "%s: '%s' with control %u below target %u has no "
                            "exact reordering identity\n",
                    dd->name, gate->name, gate->ctrls[0], t);
            return false;
        }
        return true;
    }
    else if (strcmp(gate->name, "cs") == 0 || strcmp(gate->name, "csdg") == 0) {
        /* symmetric, so the lower qubit is the control: a cgate needs
         * every control above the target. T-count as in apply_gate. */
        const uint32_t a = gate->ctrls[0] < t ? gate->ctrls[0] : t;
        const uint32_t b = gate->ctrls[0] < t ? t : gate->ctrls[0];
        stats.t_count += 3;
        *state = dd->cgate(*state, gate->name[2] == 'd' ? GATEID_Sdag : GATEID_S,
                           &a, 1, b, nqubits);
        return true;
    }
    else if (strcmp(gate->name, "ccz") == 0) {
        /* symmetric in all three: the highest-numbered qubit is the target */
        uint32_t q[3] = { (uint32_t)gate->ctrls[0], (uint32_t)gate->ctrls[1], t };
        for (int i = 0; i < 2; i++) for (int j = i + 1; j < 3; j++)
            if (q[j] < q[i]) { const uint32_t x = q[i]; q[i] = q[j]; q[j] = x; }
        stats.t_count += 7;
        *state = dd->cgate(*state, GATEID_Z, q, 2, q[2], nqubits);
        return true;
    }
    else {
        fprintf(stderr, "%s: gate '%s' is outside Clifford+T\n", dd->name, gate->name);
        return false;
    }

    if (id == GATEID_T || id == GATEID_Tdag) stats.t_count++;

    *state = dd->gate(*state, id, t, nqubits);
    return true;
}

/**
 * One line of per-gate telemetry.
 *
 * Width and coefficient size both need a walk of the whole diagram, so this
 * is only done when --trace asks for it: on a circuit with a large diagram it
 * costs more than the gates do. `seconds` is the gate alone, taken around the
 * call that applies it, and on the LIMDD arm the rebuild --canon schedules
 * after it, so neither these walks nor a collection between gates is in it.
 * `full` is whether the state had full support before the gate, 1 or 0, on
 * the BQD arm, and -1, an empty field, on the others.
 */
#define TRACE_HEADER "gate_index,gate,t_count,nodes,width,wgt_bits,seconds,full_support\n"

static void
trace_full(int full)
{
    if (full < 0) fprintf(trace_out, "\n");
    else fprintf(trace_out, "%d\n", full);
}

static void
trace_row(uint64_t gate_idx, const char *gate, LIMDD state, uint32_t n, double seconds, int full)
{
    if (trace_out == NULL) return;
    const size_t nodes = limdd_nodecount(state, n);
    const size_t width = limdd_width(state, n);
    const uint64_t bits = limdd_max_wgt_bits(state, n);
    if (width > stats.max_width) stats.max_width = width;
    fprintf(trace_out, "%" PRIu64 ",%s,%" PRIu64 ",%zu,%zu,%" PRIu64 ",%.6f,",
            gate_idx, gate, stats.t_count, nodes, width, bits, seconds);
    trace_full(full);
}

/* --- --amp-sample and --amp-at ------------------------------------------------ */

/* The points of --amp-at: the "amp_points" of a JSON, or else every word of
 * 0s and 1s in the file, one per line; '#' starts a comment line. */
static void
amp_read_points(uint32_t n)
{
    FILE *f = fopen(amp_at_file, "r");
    if (f == NULL) { fprintf(stderr, "--amp-at: cannot open %s\n", amp_at_file); exit(1); }
    /* read to the end in chunks: a pipe has no length to ask for */
    size_t len = 0, cap = 1 << 16;
    char *buf = malloc(cap);
    for (;;) {
        if (buf == NULL) { fprintf(stderr, "out of memory\n"); exit(1); }
        len += fread(buf + len, 1, cap - 1 - len, f);
        if (len < cap - 1) break;
        cap *= 2;
        buf = realloc(buf, cap);
    }
    if (ferror(f)) { fprintf(stderr, "--amp-at: cannot read %s\n", amp_at_file); exit(1); }
    buf[len] = 0;
    fclose(f);
    char *p = buf;
    const char *key = strstr(buf, "\"amp_points\"");
    if (key != NULL) p = strchr(key, '[');
    while (p != NULL && *p && amp_count < AMP_MAX) {
        if (key != NULL && *p == ']') break;
        if (key == NULL && *p == '#') { p = strchr(p, '\n'); continue; }
        if (*p == '0' || *p == '1') {
            const size_t l = strspn(p, "01");
            if (l != n) {
                fprintf(stderr, "--amp-at: a point of %zu characters, but %u qubits\n", l, n);
                exit(1);
            }
            amp_points[amp_count] = strndup(p, l);
            amp_values[amp_count].r = amp_values[amp_count].i = 0.0;
            amp_count++;
            p += l;
        } else {
            p++;
        }
    }
    free(buf);
    if (amp_count == 0) { fprintf(stderr, "--amp-at: no points in %s\n", amp_at_file); exit(1); }
}

static char *
amp_new_point(uint32_t n)
{
    char *s = malloc(n + 1);
    if (s == NULL) { fprintf(stderr, "out of memory\n"); exit(1); }
    memset(s, '0', n);
    s[n] = 0;
    return s;
}

/* A uniform double in [0,1) from a private generator, so that sampling does
 * not depend on, or disturb, rand(). */
static double
amp_uniform(uint64_t *s)
{
    *s ^= *s << 13; *s ^= *s >> 7; *s ^= *s << 17;
    return (double)(*s >> 11) * 0x1.0p-53;
}

/* The QMDD arm: sample by walking down the diagram, at each qubit taking a
 * branch with its share of the probability; it builds no node, so it cannot
 * set off a collection (qmdd_measure_all builds the measured basis state).
 * qmdd_get_amplitude reads qubit n-1-j from x[j]. */
static void
amp_qmdd(QMDD state, uint32_t n)
{
    bool *x = malloc(n * sizeof(bool));
    if (amp_sample) {
        uint64_t rs = (uint64_t)(uint32_t)rseed * UINT64_C(0x9E3779B97F4A7C15) | 1u;
        for (int k = 0; k < amp_sample; k++) {
            char *pt = amp_new_point(n);
            QMDD e = state;
            for (uint32_t q = 0; q < n; q++) {
                BDDVAR top; QMDD lo, hi;
                evbdd_get_topvar(e, q, &top, &lo, &hi);
                const double pl = qmdd_unnormed_prob(lo, q + 1, n);
                const double ph = qmdd_unnormed_prob(hi, q + 1, n);
                if (amp_uniform(&rs) * (pl + ph) < pl) {
                    e = lo;
                } else {
                    e = hi;
                    pt[q] = '1';
                }
            }
            amp_points[amp_count++] = pt;
        }
    }
    for (size_t k = 0; k < amp_count; k++) {
        for (uint32_t j = 0; j < n; j++) x[j] = amp_points[k][n - 1 - j] == '1';
        amp_values[k] = qmdd_get_amplitude(state, x, n);
    }
    free(x);
}

/* The LIMDD arm: sample qubit by qubit, projecting onto the outcome drawn
 * with its share of the norm. From the simulation task, so a collection inside
 * a projection keeps what is pushed. */
static void
amp_limdd(LIMDD state, uint32_t n)
{
    bool *bits = malloc(n * sizeof(bool));
    if (amp_sample) {
        uint64_t rs = (uint64_t)(uint32_t)rseed * UINT64_C(0x9E3779B97F4A7C15) | 1u;
        for (int k = 0; k < amp_sample; k++) {
            /* n projections per sample: let the tables be collected in
             * between, as between gates (state is protected) */
            if (limdd_gc_wanted()) RUN(limdd_gc);
            LIMDD e = state;
            limdd_refs_pushptr(&e);
            double norm = limdd_norm_squared(e, n);
            char *pt = amp_new_point(n);
            for (uint32_t q = 0; q < n; q++) {
                const LIMDD e0 = limdd_refs_push(limdd_project(e, q, 0, 0));
                const double n0 = limdd_norm_squared(e0, n);
                if (amp_uniform(&rs) * norm < n0) {
                    e = e0;
                    norm = n0;
                } else {
                    e = limdd_project(e, q, 1, 0);
                    norm = limdd_norm_squared(e, n);
                    pt[q] = '1';
                }
                limdd_refs_pop(1);
            }
            limdd_refs_popptr(1);
            amp_points[amp_count++] = pt;
        }
    }
    for (size_t k = 0; k < amp_count; k++) {
        for (uint32_t q = 0; q < n; q++) bits[q] = amp_points[k][q] == '1';
        amp_values[k] = weight_as_complex(limdd_eval(state, bits, n));
    }
    free(bits);
}

/* The BQD arm: points only (--amp-at); bqd_eval reads qubit q at bit n-1-q. */
static void
amp_bqd(BQD state, uint32_t n)
{
    for (size_t k = 0; k < amp_count; k++) {
        uint64_t idx = 0;
        for (uint32_t q = 0; q < n; q++)
            if (amp_points[k][q] == '1') idx |= UINT64_C(1) << (n - 1 - q);
        amp_values[k] = weight_as_complex(bqd_eval(state, n, idx));
    }
}

TASK_1(int, limdd_simulate_circuit, quantum_circuit_t*, circuit)
{
    const BDDVAR n = circuit->qreg_size;
    if (n > LIMDD_MAX_QUBITS) {
        fprintf(stderr, "limdd: %u qubits, but a Pauli word holds one bit per "
                        "qubit per component so the limit is %d\n",
                n, LIMDD_MAX_QUBITS);
        return 1;
    }

    const double t_start = wctime();
    LIMDD state = limdd_all_zero_state(n);
    limdd_protect(&state);
    uint64_t gate_idx = 0;
    if (trace_out != NULL) fprintf(trace_out, TRACE_HEADER);

    for (quantum_op_t *op = circuit->operations; op != NULL; op = op->next) {
        const double t_gate = wctime();
        if (op->type == op_gate) {
            if (!dd_apply_gate(&LIMDD_GATES, &state, op, n)) { limdd_unprotect(&state); return 1; }
        }
        else if (op->type == op_measurement) {
            break;   /* the probability is taken from the final state below */
        }
        /* Between operations, never inside one: limdd_canonize rebuilds
         * nodes bottom-up and needs a root that is not half-built. */
        if (limdd_canon_due()) state = limdd_canonize(state);
        const double seconds = wctime() - t_gate;

        if (count_nodes) {
            const uint64_t c = limdd_countnodes(state);
            if (c > stats.max_nodes) stats.max_nodes = c;
        }

        if (trace_out != NULL) {
            trace_row(gate_idx, op->type == op_gate ? op->name : "-", state, n, seconds, -1);
        }
        gate_idx++;

        /*
         * Nothing is freed until it is collected, and a few hundred gates
         * intern far more LIMs than stay reachable. `state` is protected, so
         * a collection here keeps exactly what the circuit still needs.
         * Between gates is the only safe moment: the collector has explicit
         * roots and does not see a half-finished operation's temporaries.
         */
        /*
         * The thresholds, the every-16th-gate amortisation of the bitmap
         * scans, and the damping that stops a collection which freed nothing
         * from being repeated all live in limdd_gc_wanted. They were once
         * spelled out here instead, which is how the damping came to be
         * written and never used: this loop tested its own undamped copy.
         */
        if (limdd_gc_wanted()) { CALL(limdd_gc); stats.limdd_collections++; }
    }

    stats.final_width = limdd_width(state, n);
    if (stats.final_width > stats.max_width) stats.max_width = stats.final_width;
    stats.final_qisq_size = limdd_max_wgt_bits(state, n);

    /* A final rebuild, so a deferred run is compared in its canonical form
     * rather than mid-batch. */
    if (!limdd_get_high_determinism()) state = limdd_canonize(state);

    stats.simulation_time = wctime() - t_start;
    stats.norm = limdd_norm_squared(state, n);

    /*
     * Computed from the final state, not inside the measurement branch: the
     * paper's benchmark circuits carry no measure statement at all, so that
     * branch never runs and the figure stayed at its initial zero -- which
     * looked exactly like a wrong state.
     *
     * The quantity is the QMDD path's: the probability of |0> on the TOP
     * qubit as a fraction of the norm. Reporting P(1), or P on some other
     * qubit, would make the two columns disagree where they do not.
     */
    {
        const double p1 = limdd_prob_qubit_one(state, 0, n);
        stats.first_qubit_prob = (stats.norm > 0.0)
                               ? (stats.norm - p1) / stats.norm : 1e10;
    }
    stats.final_nodes = limdd_countnodes(state);
    /* After the clock, as the node count: a walk of the diagram, with a map
     * of its targets. */
    stats.n_levels = n;
    stats.final_level_stored = calloc(n ? n : 1, sizeof(size_t));
    stats.final_level_quasi  = calloc(n ? n : 1, sizeof(size_t));
    if (stats.final_level_stored == NULL || stats.final_level_quasi == NULL) {
        fprintf(stderr, "limdd: out of memory for the level counts\n");
        limdd_unprotect(&state);
        return 1;
    }
    stats.final_nodes_quasi = limdd_quasi_counts(state, stats.final_level_stored,
                                                 stats.final_level_quasi, n);
    if (lim_stats) limdd_report_lim_stats(stderr, state, n);
    if (amp_sample || amp_count) amp_limdd(state, n);

    /* -v reads the amplitudes now, while the tables exist: fprint_stats
     * runs after limdd_nodes_quit. It used to read stats.final_state, which
     * only the QMDD arm sets, and loop forever on the null edge. */
    if (output_vector) {
        if (n > DECODE_MAX_QUBITS) {
            fprintf(stderr, "limdd: %u qubits is too many for -v\n", n);
        } else {
            const uint64_t len = UINT64_C(1) << n;
            final_vector = malloc(len * sizeof(EVBDD_WGT));
            bool *bits = malloc(n * sizeof(bool));
            for (uint64_t k = 0; k < len; k++) {
                bool *x = int_to_bitarray(k, n, !(circuit->reversed_qubit_order));
                for (uint32_t q = 0; q < n; q++) bits[q] = x[n - 1 - q];   /* as qmdd_get_amplitude */
                final_vector[k] = limdd_eval(state, bits, n);
                free(x);
            }
            free(bits);
        }
    }
    limdd_unprotect(&state);
    return 0;
}

/**
 * The BQD arm: the binary quotient diagram, with the labels --bqd-family
 * picks, on the same Clifford+T gate set and through the same dispatch as
 * the LIMDD arm. What follows is about the scalar family; the other two come
 * after it.
 *
 * The paper proves two operations on it (tab:ops), the product on full
 * support (prop:prodscalar) and one monomial of a diagonal gate (prop:diag),
 * and those are what z, s, sdg, t, tdg, cz, cs, csdg and ccz take while the
 * state has full support: O(n) per gate. Every other gate, and a diagonal one
 * on a state with a zero, goes through the recursion of qsylvan_bqd_gates.h,
 * which is correct on every function and has no bound; the paper shows none
 * is possible for the Hadamard in general. An IQP circuit, a Hadamard on
 * every qubit and then diagonal gates, therefore stays on the proved path
 * after its first layer.
 *
 * The zero rule, --bqd-zero, is fixed with the tables. Under the copy rule of
 * the paper's def:bqd a node whose low cofactor is zero somewhere holds a copy
 * of its high cofactor there, and the gates that recurse on stored edges
 * multiply it off again; under rule SM, the default in every family
 * (qsylvan_bqd_sm.h, qsylvan_bqd_xp_sm.h), such a node stores its two
 * cofactors instead, and no gate multiplies anything off. On full support and
 * on affine supports the two are one diagram, so the proved path above is the
 * same under both.
 *
 * Exact weights are what the arm is for. Float weights are taken only with
 * --bqd-float=unsafe, in every family and for every gate, with a warning: what they do is
 * worth measuring, and it is not what they do to an EVDD. Under the copy
 * rule a residue where a value should be 0 turns a copy point into a ratio
 * point, and a value that merges into 0 turns a ratio point into a copy
 * point, so a node that stored 1 / 1e-14 decodes to 1e14 where it decoded
 * to 1. Under rule SM the same residue makes a node Q that should be S, and
 * a low value that merges into 0 in an operation that takes the low
 * cofactors and the ratios apart, such as the nested product, leaves its
 * ratio standing where the low cofactor is now 0: the high value there
 * decodes to 0, and the support walks (Sub, Ind, Side), which take the
 * support of a Q node's ratio for that of its high cofactor, misjudge it.
 * One merge within the tolerance can then move an amplitude by orders of
 * magnitude, where in an EVDD it loses one that was small already, and no
 * tolerance avoids that (test_bqd_gates.c has the measurements). Only the
 * gates that cannot cancel are safe on floats: the diagonal ones, and a
 * Hadamard on a qubit no gate has touched, which is the IQP layer.
 *
 * The translation and Pauli families, the X-BQD and the Pauli-BQD, take the
 * same gates through the same entry points (qsylvan_bqd_xp_sm.h under rule
 * SM, qsylvan_bqd_xp.h under the copy rule): the diagonal ones by the O(n)
 * walk while the state has full support, the scalar family's in the
 * translation family and one with label products in the Pauli family, and
 * every other gate by the recursion on labelled edges.
 * They start from the same |0...0>. On floats they have two more ways to go
 * wrong. Their canonical form places every translation at the least point of
 * a support, a comparison with zero that a residue decides wrongly, and in
 * the Pauli family it takes the sign of a pivot from an argument in [0, pi),
 * which a Clifford+T value on the real axis has at the edge: a rounding error
 * of either sign in its imaginary part flips the node and moves a Z onto the
 * incoming edge. That still denotes the same function, so it costs sharing
 * and not accuracy. The same warning covers them.
 */

TASK_1(int, bqd_simulate_circuit, quantum_circuit_t*, circuit)
{
    const uint32_t n = (uint32_t)circuit->qreg_size;
    if (n > 63) {
        fprintf(stderr, "bqd: %u qubits, but a vector index is one 64-bit word\n", n);
        return 1;
    }
    if (sylvan_get_edge_weight_type() != WGT_QISQ2) {
        fprintf(stderr, "bqd: warning: float weights. The quotient rule divides by values "
                        "a rounding residue can stand in for, and a value that merges into "
                        "0 %s, so after a gate that can cancel the state can be far off; "
                        "-e qisq2 is exact\n",
                bqd_zero_rule() == BQD_ZERO_COPY
                    ? "turns a ratio into a copy"
                    : "changes a node's tag or leaves a ratio standing where the low "
                      "cofactor is 0");
    }

    const double t_start = wctime();
    BQD state = bqd_basis_state(0, n);
    limdd_protect(&state);
    uint64_t gate_idx = 0;
    if (trace_out != NULL) fprintf(trace_out, TRACE_HEADER);

    for (quantum_op_t *op = circuit->operations; op != NULL; op = op->next) {
        if (op->type == op_measurement) break;   /* nothing to take from it */
        if (op->type != op_gate) continue;
        /* before the gate and outside its time: a walk memoised on nodes,
         * which a diagonal gate makes itself anyway */
        const int full = (trace_out != NULL) ? (int)bqd_has_full_support(state) : -1;
        const double t_gate = wctime();
        if (!dd_apply_gate(&BQD_GATES, &state, op, n)) { limdd_unprotect(&state); return 1; }
        const double seconds = wctime() - t_gate;

        if (count_nodes) {
            const uint64_t c = limdd_countnodes(state);
            if (c > stats.max_nodes) stats.max_nodes = c;
        }
        if (trace_out != NULL) trace_row(gate_idx, op->name, state, n, seconds, full);
        gate_idx++;

        /* between gates, as the collection below: no worker is using the cache */
        bqd_cache_fit();

        /* Between gates only, as on the LIMDD arm: the root is protected and
         * no operation's temporaries are live. */
        if (limdd_gc_wanted()) { CALL(limdd_gc); stats.limdd_collections++; }
    }

    stats.final_width = limdd_width(state, n);
    if (stats.final_width > stats.max_width) stats.max_width = stats.final_width;
    stats.final_qisq_size = limdd_max_wgt_bits(state, n);
    stats.final_nodes = limdd_countnodes(state);
    stats.simulation_time = wctime() - t_start;

    /*
     * No norm and no measurement: the paper leaves every summation query
     * open, and computing one here by decoding would make the arm look as if
     * it had an algorithm it does not have. The two figures are taken from
     * the decoded vector when that fits, as a correctness check against the
     * other arms, and reported as -1 otherwise. The decode is not timed.
     */
    stats.norm = -1.0;
    stats.first_qubit_prob = -1.0;
    if (calc_measurement_prob || output_vector) {
        if (n > DECODE_MAX_QUBITS) {
            fprintf(stderr, "bqd: %u qubits is too many to decode; norm and "
                            "measurement probability are reported as -1\n", n);
        } else {
            const uint64_t len = UINT64_C(1) << n;
            EVBDD_WGT *vec = malloc(len * sizeof(EVBDD_WGT));
            bqd_to_vector(state, n, vec);
            double norm = 0.0, p_top_zero = 0.0;
            for (uint64_t x = 0; x < len; x++) {
                const complex_t c = weight_as_complex(vec[x]);
                const double m = c.r * c.r + c.i * c.i;
                norm += m;
                if ((x >> (n - 1)) == 0) p_top_zero += m;
            }
            stats.norm = norm;
            stats.first_qubit_prob = (norm > 0.0) ? p_top_zero / norm : 1e10;
            if (output_vector) {
                /* the vector has qubit q at bit n-1-q, and qubit q's value in
                 * print order k is x[n-1-q] (see qmdd_get_amplitude), so bit
                 * j of the index is x[j] */
                final_vector = malloc(len * sizeof(EVBDD_WGT));
                for (uint64_t k = 0; k < len; k++) {
                    bool *x = int_to_bitarray(k, n, !(circuit->reversed_qubit_order));
                    uint64_t idx = 0;
                    for (uint32_t j = 0; j < n; j++) if (x[j]) idx |= UINT64_C(1) << j;
                    final_vector[k] = vec[idx];
                    free(x);
                }
            }
            free(vec);
        }
    }
    if (amp_count) amp_bqd(state, n);
    limdd_unprotect(&state);
    return 0;
}

/* --- The generalised LIMDD (-d glimdd) ------------------------------------ */

/*
 * The arm of the generalised LIMDD of arXiv 2609.35271 (design_m6.md): edges
 * labelled by the group G(K,Q) or G(K,Q,X) of --group, on the gate calls of
 * qsylvan_glimdd_gates.h and the readers of qsylvan_glimdd_ops.h and _arith.h.
 * It has its own gate dispatch and loop, so the LIMDD and BQD arms run exactly
 * as before, and it takes every gate the QMDD arm takes.
 *
 * A gate that is a label of the group (glimdd_gate_label) only changes the root
 * label (glimdd_apply_label): no node is made. The dispatch asks for the label
 * itself, as glimdd_gate and glimdd_phase_gate would first, so it knows which
 * gates went that way; every other call recurses. Every result is the canonical
 * edge of its state, so there is no rebuild between gates, and every call takes
 * the protected state and returns the new one, which is protected in its turn.
 */

static bool garm_all_root;   /* every call of the current gate was a root label */

/* X or Y on t: a root label if the group has it, else the recursion. */
static void
garm_xy(LIMDD *state, bool y, uint32_t t, uint32_t n)
{
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = y ? LIMDD_GATE_Y : LIMDD_GATE_X;
    d.nq = 1;
    d.qubits[0] = t;
    const LIMDD_LIM L = glimdd_gate_label(&d);
    if (L != 0) {
        *state = glimdd_apply_label(*state, L);
    } else {
        garm_all_root = false;
        *state = glimdd_gate(*state, y ? GATEID_Y : GATEID_X, t, n);
    }
}

/* The phase (R_m)^j on the nq qubits, controlled by all but one of them: a
 * root label if the group has it, else the diagonal recursion. */
static void
garm_phase(LIMDD *state, const uint32_t *qubits, uint32_t nq, uint32_t m, uint32_t j)
{
    limdd_gate_desc_t d;
    memset(&d, 0, sizeof(d));
    d.kind = LIMDD_GATE_PHASE;
    d.nq = nq;
    for (uint32_t i = 0; i < nq && i < 4; i++) d.qubits[i] = qubits[i];
    d.m = m;
    d.j = j;
    const LIMDD_LIM L = glimdd_gate_label(&d);
    if (L != 0) {
        *state = glimdd_apply_label(*state, L);
    } else {
        garm_all_root = false;
        *state = glimdd_phase_gate(*state, qubits, nq, m, j);
    }
}

/* A gate id on t, with nc controls in any position: the recursion. The id is
 * made by the caller right before this call, as a dynamic one rewrites its row. */
static void
garm_cg(LIMDD *state, uint32_t id, const uint32_t *controls, uint32_t nc, uint32_t t, uint32_t n)
{
    garm_all_root = false;
    *state = (nc == 0) ? glimdd_gate(*state, id, t, n) : glimdd_cgate(*state, id, controls, nc, t, n);
}

#define GLIMDD_TWO_PI 6.283185307179586476925286766559005768L

/*
 * The angle snap (design_m6.md 4): whether theta is 2 pi C/m for an integer C
 * and 1 <= m <= 2^16, to within 1e-12 rad (design_architecture 5) and by the
 * rule of glimdd_angle_digit, which gives the digit (|x - round x| <=
 * 1e-12 max(1, |x|), x = theta m/2 pi; relative to x, so on its own it lets
 * the phase be off by 1e-12 |theta|). Only while |theta| <= 20 pi: there
 * theta - 2 pi C/m is computed to a few ulps of theta, about 1e-14, on every
 * long double (on arm64 it is a double), while from about 4e3 rad on an ulp
 * of theta is 1e-12 or more and the difference is rounding. A larger angle
 * goes to the gate table, as on the QMDD arm (which refuses it on qisq2).
 * The m tried are the denominators of the convergents of y = theta/2 pi in
 * turn: an accepted C/m is within 1e-12/2 pi < 1/(2 m^2) turns of y, so it is
 * a convergent (Legendre); both rules accept C/m in lowest terms whenever
 * they accept it with a multiple of its denominator, so the least m is found.
 * Writes m, C mod m into *c, and C itself, unreduced, into *cfull, which rz's
 * scalar w_2m^(-C) needs.
 */
static bool
garm_snap(double theta, uint32_t *m, uint32_t *c, int64_t *cfull)
{
    if (!isfinite(theta)) return false;
    const long double y = (long double)theta / GLIMDD_TWO_PI;
    if (!(fabsl(y) <= 10.0L)) return false;
    long double r = y;
    int64_t k1 = 0, k2 = 1;
    for (int it = 0; it < 64; it++) {
        const long double a = floorl(r);
        if (it > 0 && a > 65536.0L) break;
        const int64_t k = (int64_t)a * k1 + k2;
        if (k > 65536) break;
        uint32_t cm = 0;
        if (k >= 1 && glimdd_angle_digit(theta, (uint32_t)k, &cm)) {
            const long double cf = roundl((long double)theta * (long double)k / GLIMDD_TWO_PI);
            if (fabsl((long double)theta - GLIMDD_TWO_PI * cf / (long double)k) <= 1e-12L) {
                *m = (uint32_t)k;
                *c = cm;
                *cfull = (int64_t)cf;
                return true;
            }
        }
        const long double f = r - a;
        if (!(f > 0.0L)) break;
        r = 1.0L / f;
        k2 = k1;
        k1 = k;
    }
    return false;
}

/* (-C) mod 2m, in 0 .. 2m - 1. */
static uint32_t
garm_neg_mod2m(int64_t cfull, uint32_t m)
{
    const int64_t two_m = 2 * (int64_t)m;
    int64_t s = (-cfull) % two_m;
    if (s < 0) s += two_m;
    return (uint32_t)s;
}

/*
 * rz(theta) = e^(-i theta/2) p(theta) at a snapped angle 2 pi C/m: the scalar
 * w_2m^(-C) first, read just before its use (on qisq2 by the gate table's exact
 * w_8^p, which stops the run unless it is exact there), then the phase (m, C).
 */
static void
garm_rz_snapped(LIMDD *state, uint32_t t, uint32_t m, uint32_t c, int64_t cfull)
{
    EVBDD_WGT w0, w1;
    glimdd_dcode_weights(glimdd_dcode_phase(2 * m, garm_neg_mod2m(cfull, m)), &w0, &w1);
    *state = glimdd_scale(*state, w1);
    garm_phase(state, &t, 1, m, c);
}

/* p(theta) on the nq qubits (cp with two): the exact phase where it snaps. */
static void
garm_p(LIMDD *state, double theta, const uint32_t *qubits, uint32_t nq, uint32_t n)
{
    uint32_t m, c;
    int64_t cfull;
    if (garm_snap(theta, &m, &c, &cfull)) garm_phase(state, qubits, nq, m, c);
    else garm_cg(state, GATEID_Phase(theta), qubits, nq - 1, qubits[nq - 1], n);
}

/*
 * One QASM gate on the glimdd arm (design_m6.md 4). applied_gates and t_count
 * as the QMDD arm counts them. False, with a message, for a gate it does not
 * take; every angle the gate table refuses on qisq2 stops the run there.
 */
static bool
garm_apply_gate(LIMDD *state, quantum_op_t *gate, uint32_t n)
{
    const char *g = gate->name;
    const uint32_t t = (uint32_t)gate->targets[0];
    const uint32_t c0 = (uint32_t)gate->ctrls[0];
    uint32_t m = 0, c = 0;
    int64_t cfull = 0;
    stats.applied_gates++;
    garm_all_root = true;

    if (strcmp(g, "id") == 0) {
        stats.applied_gates--;
        return true;
    }
    else if (strcmp(g, "x") == 0)    garm_xy(state, false, t, n);
    else if (strcmp(g, "y") == 0)    garm_xy(state, true, t, n);
    else if (strcmp(g, "z") == 0)    garm_phase(state, &t, 1, 2, 1);
    else if (strcmp(g, "s") == 0)    garm_phase(state, &t, 1, 4, 1);
    else if (strcmp(g, "sdg") == 0)  garm_phase(state, &t, 1, 4, 3);
    else if (strcmp(g, "t") == 0)   { stats.t_count++; garm_phase(state, &t, 1, 8, 1); }
    else if (strcmp(g, "tdg") == 0) { stats.t_count++; garm_phase(state, &t, 1, 8, 7); }
    else if (strcmp(g, "h") == 0)    garm_cg(state, GATEID_H, NULL, 0, t, n);
    else if (strcmp(g, "sx") == 0)   garm_cg(state, GATEID_sqrtX, NULL, 0, t, n);
    else if (strcmp(g, "sxdg") == 0) garm_cg(state, GATEID_sqrtXdag, NULL, 0, t, n);
    else if (strcmp(g, "rx") == 0)   garm_cg(state, GATEID_Rx(gate->angle[0]), NULL, 0, t, n);
    else if (strcmp(g, "ry") == 0)   garm_cg(state, GATEID_Ry(gate->angle[0]), NULL, 0, t, n);
    else if (strcmp(g, "rz") == 0) {
        if (garm_snap(gate->angle[0], &m, &c, &cfull)) garm_rz_snapped(state, t, m, c, cfull);
        else garm_cg(state, GATEID_Rz(gate->angle[0]), NULL, 0, t, n);   /* its own scalar: no scale */
    }
    else if (strcmp(g, "p") == 0)    garm_p(state, gate->angle[0], &t, 1, n);
    else if (strcmp(g, "u2") == 0) {
        const fl_t pi_over_2 = flt_acos(0.0);
        garm_cg(state, GATEID_U(pi_over_2, gate->angle[0], gate->angle[1]), NULL, 0, t, n);
    }
    else if (strcmp(g, "u") == 0)
        garm_cg(state, GATEID_U(gate->angle[0], gate->angle[1], gate->angle[2]), NULL, 0, t, n);
    else if (strcmp(g, "cx") == 0)   garm_cg(state, GATEID_X, &c0, 1, t, n);
    else if (strcmp(g, "cy") == 0)   garm_cg(state, GATEID_Y, &c0, 1, t, n);
    else if (strcmp(g, "ch") == 0)   garm_cg(state, GATEID_H, &c0, 1, t, n);
    else if (strcmp(g, "csx") == 0)  garm_cg(state, GATEID_sqrtX, &c0, 1, t, n);
    else if (strcmp(g, "crx") == 0)  garm_cg(state, GATEID_Rx(gate->angle[0]), &c0, 1, t, n);
    else if (strcmp(g, "cry") == 0)  garm_cg(state, GATEID_Ry(gate->angle[0]), &c0, 1, t, n);
    else if (strcmp(g, "cu") == 0)
        garm_cg(state, GATEID_U(gate->angle[0], gate->angle[1], gate->angle[2]), &c0, 1, t, n);
    else if (strcmp(g, "cz") == 0 || strcmp(g, "cs") == 0 || strcmp(g, "csdg") == 0) {
        const uint32_t q[2] = { c0, t };
        if (g[1] == 'z') {
            garm_phase(state, q, 2, 2, 1);
        } else {
            stats.t_count += 3;   /* as apply_gate */
            garm_phase(state, q, 2, 4, g[2] == 'd' ? 3 : 1);
        }
    }
    else if (strcmp(g, "cp") == 0) {
        const uint32_t q[2] = { c0, t };
        garm_p(state, gate->angle[0], q, 2, n);
    }
    else if (strcmp(g, "crz") == 0) {
        /* crz(theta) = p_c(-theta/2) cp(theta) (design_m5 2.8, D300) */
        if (garm_snap(gate->angle[0], &m, &c, &cfull)) {
            const uint32_t q[2] = { c0, t };
            garm_phase(state, &c0, 1, 2 * m, garm_neg_mod2m(cfull, m));
            garm_phase(state, q, 2, m, c);
        } else {
            garm_cg(state, GATEID_Rz(gate->angle[0]), &c0, 1, t, n);
        }
    }
    else if (strcmp(g, "ccz") == 0) {
        const uint32_t q[3] = { c0, (uint32_t)gate->ctrls[1], t };
        stats.t_count += 7;
        garm_phase(state, q, 3, 2, 1);
    }
    else if (strcmp(g, "ccx") == 0) {
        const uint32_t cs[2] = { c0, (uint32_t)gate->ctrls[1] };
        garm_cg(state, GATEID_X, cs, 2, t, n);
    }
    else if (strcmp(g, "c3x") == 0 || strcmp(g, "c3sx") == 0) {
        const uint32_t cs[3] = { c0, (uint32_t)gate->ctrls[1], (uint32_t)gate->ctrls[2] };
        garm_cg(state, g[2] == 'x' ? GATEID_X : GATEID_sqrtX, cs, 3, t, n);
    }
    else if (strcmp(g, "swap") == 0) {
        stats.applied_gates += 4;   /* as apply_gate */
        garm_all_root = false;
        *state = glimdd_swap(*state, t, (uint32_t)gate->targets[1], n);
    }
    else if (strcmp(g, "cswap") == 0) {
        /* three Toffolis: the swap of a and b controlled by c */
        const uint32_t a = t, b = (uint32_t)gate->targets[1];
        const uint32_t ca[2] = { c0, a }, cb[2] = { c0, b };
        stats.applied_gates += 4;
        garm_cg(state, GATEID_X, ca, 2, b, n);
        garm_cg(state, GATEID_X, cb, 2, a, n);
        garm_cg(state, GATEID_X, ca, 2, b, n);
    }
    else if (strcmp(g, "rccx") == 0) {
        /* apply_gate's: CCX, X on the second control, CCZ, X on it again */
        const uint32_t c1 = (uint32_t)gate->ctrls[1];
        const uint32_t cs[2] = { c0, c1 }, q[3] = { c0, c1, t };
        stats.applied_gates += 3;
        garm_cg(state, GATEID_X, cs, 2, t, n);
        garm_xy(state, false, c1, n);
        garm_phase(state, q, 3, 2, 1);
        garm_xy(state, false, c1, n);
    }
    else if (strcmp(g, "rzz") == 0) {
        /* apply_gate's: CX, p(theta) on the second qubit, CX */
        const uint32_t a = t, b = (uint32_t)gate->targets[1];
        stats.applied_gates += 2;
        garm_cg(state, GATEID_X, &a, 1, b, n);
        garm_p(state, gate->angle[0], &b, 1, n);
        garm_cg(state, GATEID_X, &a, 1, b, n);
    }
    else if (strcmp(g, "rxx") == 0) {
        /* apply_gate's sequence */
        const fl_t pi = flt_acos(0.0) * 2;
        const uint32_t a = t, b = (uint32_t)gate->targets[1];
        stats.applied_gates += 6;
        garm_cg(state, GATEID_U(pi/2.0, gate->angle[0], 0), NULL, 0, a, n);
        garm_cg(state, GATEID_H, NULL, 0, b, n);
        garm_cg(state, GATEID_X, &a, 1, b, n);
        garm_p(state, -(gate->angle[0]), &b, 1, n);
        garm_cg(state, GATEID_X, &a, 1, b, n);
        garm_cg(state, GATEID_H, NULL, 0, b, n);
        garm_cg(state, GATEID_U(pi/2.0, -pi, pi - gate->angle[0]), NULL, 0, a, n);
    }
    else {
        fprintf(stderr, "glimdd: gate '%s' is not supported\n", g);
        return false;
    }

    if (garm_all_root) stats.root_label_gates++;
    else stats.recursive_gates++;
    return true;
}

/* The glimdd arm of --amp-sample and --amp-at: glimdd_sample's walk, with one
 * coin per qubit from the private generator, as amp_limdd draws them. */
static void
amp_glimdd(LIMDD state, uint32_t n)
{
    bool *bits = malloc((n ? n : 1) * sizeof(bool));
    double *coins = malloc((n ? n : 1) * sizeof(double));
    if (bits == NULL || coins == NULL) { fprintf(stderr, "out of memory\n"); exit(1); }
    if (amp_sample) {
        uint64_t rs = (uint64_t)(uint32_t)rseed * UINT64_C(0x9E3779B97F4A7C15) | 1u;
        for (int k = 0; k < amp_sample; k++) {
            /* the walk interns labels: let the tables be collected in between,
             * as between gates (state is protected) */
            if (limdd_gc_wanted()) RUN(limdd_gc);
            for (uint32_t q = 0; q < n; q++) coins[q] = amp_uniform(&rs);
            glimdd_sample(state, coins, bits);
            char *pt = amp_new_point(n);
            for (uint32_t q = 0; q < n; q++) if (bits[q]) pt[q] = '1';
            amp_points[amp_count++] = pt;
        }
    }
    for (size_t k = 0; k < amp_count; k++) {
        for (uint32_t q = 0; q < n; q++) bits[q] = amp_points[k][q] == '1';
        amp_values[k] = weight_as_complex(limdd_eval(state, bits, n));
    }
    free(coins);
    free(bits);
}

TASK_1(int, glimdd_simulate_circuit, quantum_circuit_t*, circuit)
{
    const uint32_t n = (uint32_t)circuit->qreg_size;
    size_t *quasi = NULL;
    if (count_nodes) {
        quasi = calloc(n ? n : 1, sizeof(size_t));
        if (quasi == NULL) { fprintf(stderr, "glimdd: out of memory for the level counts\n"); return 1; }
    }

    const double t_start = wctime();
    LIMDD state;
    {
        bool *zero = calloc(n ? n : 1, sizeof(bool));
        if (zero == NULL) { fprintf(stderr, "glimdd: out of memory\n"); free(quasi); return 1; }
        state = glimdd_basis_state(zero);
        free(zero);
    }
    limdd_protect(&state);
    stats.root_label_gates = stats.recursive_gates = stats.max_nodes_quasi = 0;
    uint64_t gate_idx = 0;
    if (trace_out != NULL) fprintf(trace_out, TRACE_HEADER);

    for (quantum_op_t *op = circuit->operations; op != NULL; op = op->next) {
        const double t_gate = wctime();
        if (op->type == op_gate) {
            if (!garm_apply_gate(&state, op, n)) { limdd_unprotect(&state); free(quasi); return 1; }
        }
        else if (op->type == op_measurement) {
            break;   /* the probability is taken from the final state below */
        }
        const double seconds = wctime() - t_gate;

        if (count_nodes) {
            const uint64_t c = limdd_countnodes(state);
            if (c > stats.max_nodes) stats.max_nodes = c;
            const uint64_t cq = limdd_quasi_counts(state, NULL, quasi, n);
            if (cq > stats.max_nodes_quasi) stats.max_nodes_quasi = cq;
        }
        if (trace_out != NULL) {
            trace_row(gate_idx, op->type == op_gate ? op->name : "-", state, n, seconds, -1);
        }
        gate_idx++;

        /* between gates only, as on the LIMDD arm */
        if (limdd_gc_wanted()) { CALL(limdd_gc); stats.limdd_collections++; }
    }
    free(quasi);

    stats.final_width = limdd_width(state, n);
    if (stats.final_width > stats.max_width) stats.max_width = stats.final_width;
    stats.final_qisq_size = limdd_max_wgt_bits(state, n);
    stats.simulation_time = wctime() - t_start;
    stats.norm = glimdd_norm_squared(state);
    /* P(|0>) on the top qubit as a fraction of the norm, as on the LIMDD arm */
    if (n > 0) {
        const double p1 = glimdd_prob_qubit_one(state, 0);
        stats.first_qubit_prob = (stats.norm > 0.0) ? (stats.norm - p1) / stats.norm : 1e10;
    }
    stats.final_nodes = limdd_countnodes(state);
    stats.n_levels = n;
    stats.final_level_stored = calloc(n ? n : 1, sizeof(size_t));
    stats.final_level_quasi  = calloc(n ? n : 1, sizeof(size_t));
    if (stats.final_level_stored == NULL || stats.final_level_quasi == NULL) {
        fprintf(stderr, "glimdd: out of memory for the level counts\n");
        limdd_unprotect(&state);
        return 1;
    }
    stats.final_nodes_quasi = limdd_quasi_counts(state, stats.final_level_stored,
                                                 stats.final_level_quasi, n);
    if (amp_sample || amp_count) amp_glimdd(state, n);

    /* -v while the tables exist, as on the LIMDD arm */
    if (output_vector) {
        if (n > DECODE_MAX_QUBITS) {
            fprintf(stderr, "glimdd: %u qubits is too many for -v\n", n);
        } else {
            const uint64_t len = UINT64_C(1) << n;
            final_vector = malloc(len * sizeof(EVBDD_WGT));
            bool *bits = malloc((n ? n : 1) * sizeof(bool));
            if (final_vector == NULL || bits == NULL) {
                fprintf(stderr, "glimdd: out of memory for -v\n");
                limdd_unprotect(&state);
                return 1;
            }
            for (uint64_t k = 0; k < len; k++) {
                bool *x = int_to_bitarray(k, n, !(circuit->reversed_qubit_order));
                for (uint32_t q = 0; q < n; q++) bits[q] = x[n - 1 - q];   /* as qmdd_get_amplitude */
                final_vector[k] = limdd_eval(state, bits, n);
                free(x);
            }
            free(bits);
        }
    }

    /* between operations: the counters of every worker, and what the tables hold */
    glimdd_gstats_read(&stats.glimdd_counters);
    glimdd_table_counts(&stats.glimdd_cells[0], &stats.glimdd_cells[1], &stats.glimdd_cells[2]);
    limdd_unprotect(&state);
    return 0;
}

void simulate_circuit(quantum_circuit_t* circuit)
{
    double t_start = wctime();
    QMDD state = qmdd_create_all_zero_state(circuit->qreg_size);
    quantum_op_t *op = circuit->operations;
    uint64_t gate_idx = 0;
    if (trace_out != NULL) fprintf(trace_out, TRACE_HEADER);
    while (op != NULL) {
        if (op->type == op_gate) {
            const double t_gate = wctime();
            state = apply_gate(state, op, circuit->qreg_size);
            if (trace_out != NULL) {
                /* as the other arms' rows, without a width, which is a LIMDD
                 * walk; the weight size is the largest over the nodes */
                const double seconds = wctime() - t_gate;
                const uint64_t bits = (sylvan_get_edge_weight_type() == WGT_QISQ2)
                                    ? evbdd_qisqsize(state) : 0;
                fprintf(trace_out, "%" PRIu64 ",%s,%" PRIu64 ",%" PRIu64 ",,%" PRIu64 ",%.6f,",
                        gate_idx, op->name, stats.t_count, evbdd_countnodes(state), bits, seconds);
                trace_full(-1);
            }
            gate_idx++;
        }
        else if (op->type == op_measurement) {
            if (circuit->has_intermediate_measurements) {
                state = measure(state, op, circuit);
            }
            else {
                double p;
                // don't set state = post measurement state
                qmdd_measure_all(state, circuit->qreg_size, circuit->creg, &p);
                if (circuit->reversed_qubit_order) {
                    reverse_bit_array(circuit->creg, circuit->qreg_size);
                }
                break;
            }
        }
        if (count_nodes) {
            uint64_t count = evbdd_countnodes(state);
            if (count > stats.max_nodes) stats.max_nodes = count;
        }
        if (count_qisq2_size) {
            uint64_t count = evbdd_qisqsize(state);
            if (count > stats.max_qisq_size) stats.max_qisq_size = count;
        }
        op = op->next;
    }
    if (count_qisq2_size) {
        uint64_t count = evbdd_qisqsize(state);
        stats.final_qisq_size = count;
    }
    stats.simulation_time = wctime() - t_start;
    stats.final_state = state;
    stats.shots = 1;
    stats.final_nodes = evbdd_countnodes(state);
    stats.norm = qmdd_get_norm(state, circuit->qreg_size);
    if (amp_sample || amp_count) amp_qmdd(state, circuit->qreg_size);

    if (calc_measurement_prob){
        srand(12345);
        uint64_t k  = rand();
        bool *x = int_to_bitarray(k, circuit->qreg_size, !(circuit->reversed_qubit_order));
        complex_t c = qmdd_get_amplitude(stats.final_state, x, circuit->qreg_size);
        /*
         * c.i*c.i, not c.r*c.i. The second term was a typo, so this reported
         * sqrt(re^2 + re*im) rather than the modulus -- right only when the
         * amplitude is real, and not even monotone in |c| otherwise.
         *
         * Left alone: the name says probability but this is |c|, an
         * amplitude, and the probability is |c|^2. Changing that would move
         * published numbers, so it is flagged rather than silently altered.
         */
        stats.unnormed_prob = sqrt(c.r*c.r+c.i*c.i);
        if (stats.norm != 0.0){
            stats.normed_prob = stats.unnormed_prob/stats.norm;
        }
        else {
            stats.normed_prob = 1e10;
        }
        free(x);
    }
    if (calc_measurement_prob){
        /*
         * Through evbdd_get_topvar, not the root node's children: a QMDD
         * skips qubit 0 when both of its cofactors are the same, and then the
         * root node decides another qubit, or the root is the terminal and
         * its "node" is a reserved slot. The probability was of the wrong
         * qubit then (qreg q[2]; h q[0] gave 1.0), or an assertion on one
         * qubit. A skipped qubit 0 gets the same child twice, so 0.5.
         */
        EVBDD low_edge, high_edge;
        BDDVAR top;
        evbdd_get_topvar(state, 0, &top, &low_edge, &high_edge);
        double low_norm = qmdd_unnormed_prob(low_edge, 1, circuit->qreg_size);
        double high_norm = qmdd_unnormed_prob(high_edge, 1, circuit->qreg_size);
        if (low_norm != 0.0 || high_norm != 0.0){
            stats.first_qubit_prob = low_norm/(low_norm+high_norm);
        }
        else {
            stats.first_qubit_prob = 1e10;
        }
    }

}


/**
 * Sylvan operations must run inside a Lace worker (Lace >= 1.6); the thread
 * that calls lace_start() is not one. Both the simulation and writing the
 * stats (which computes amplitudes) touch the EVBDD/QMDD tables.
 */
VOID_TASK_1(run_simulation, quantum_circuit_t*, circuit)
{
    if (dd_kind != DD_QMDD) {
        /* Inside the task: llmsset claims buckets from a per-worker region,
         * and the thread that called lace_start is not a worker. */
        /* --canon wins; otherwise --dd picks: limdd canonicalises eagerly,
         * limdd-heur never does. */
        if (dd_kind == DD_BQD)
            ;                       /* no canonical form to schedule: every node is built canonical */
        else if (dd_kind == DD_GLIMDD)
            ;                       /* the same: every operation returns the canonical edge */
        else if (canon_policy >= 0)
            limdd_set_canon_policy((limdd_canon_policy_t) canon_policy, canon_interval);
        else
            limdd_set_canon_policy(dd_kind == DD_LIMDD ? LIMDD_CANON_ALWAYS
                                                       : LIMDD_CANON_MANUAL, 0);
        /*
         * Four tables plus a word per node bucket, so the node table's own
         * size is not a safe default here: at 2^25 that is over 2 GB before a
         * single node exists. Capped by default; --node-tab-size lifts the
         * cap, and is the only way to raise these tables, since unlike the
         * weight table they are allocated once and never grow.
         */
        size_t lt = node_tab_size_set ? max_tablesize : min_tablesize;
        if (!node_tab_size_set && lt > (1LL<<23)) lt = 1LL<<23;

        /*
         * The LIM table wants to be several times the node table, not equal
         * to it. Every live node holds one label, but the arithmetic mints
         * far more: each limdd_lim_mul as a label is pushed through a node,
         * each limdd_scale in the four-way gate mix, each inverse. Those are
         * dead as soon as the operation ends but occupy buckets until the
         * next collection, and measured between collections the table runs
         * about eight times the node count. At parity a 20-qubit, 700-gate
         * circuit filled the LIM table with its node table an eighth used.
         *
         * Four times, capped by what an edge can address -- beyond
         * LIMDD_LIM_MAX the index does not fit in an edge however much room
         * the table has.
         */
        /*
         * The BQD's Pauli family mints about eleven LIMs per node it mints,
         * and up to 70,000 in one gate on a 16-qubit Clifford+T circuit whose
         * state has a few hundred nodes, so its LIM table fills first by far.
         * It gets sixteen times the node table, and by default a node table a
         * quarter of the others', which it does not come near filling, so that
         * its LIM table is the size the others' is.
         */
        const bool bqd_pauli = dd_kind == DD_BQD && bqd_family_opt == BQD_FAMILY_PAULI;
        if (bqd_pauli && !node_tab_size_set && lt > (1LL<<21)) lt = 1LL<<21;
        size_t lim_t = lim_tab_size_log2 ? (1ULL << lim_tab_size_log2) : (lt << (bqd_pauli ? 4 : 2));
        if (lim_t > LIMDD_LIM_MAX) lim_t = LIMDD_LIM_MAX;

        /*
         * The Pauli words. A LIMDD and the scalar BQD make few, but in the
         * BQD's translation and Pauli families every label product can make
         * a new word, in the Pauli family at about a third of the rate of new
         * LIMs. As large as the LIM table, the Pauli table cannot fill first:
         * every word it holds is the word of a LIM.
         */
        const size_t pauli_t = (dd_kind == DD_BQD && bqd_family_opt != BQD_FAMILY_SCALAR) ? lim_t : lt;

        /* The circuit's width, not LIMDD_MAX_QUBITS: the recursions stop when
         * they reach it, so a value larger than the diagram is deep sends
         * them past the terminal. */
        if (dd_kind == DD_BQD) {
            /* The same tables, read under the quotient rule; see qsylvan_bqd.h. */
            bqd_init_rule(bqd_family_opt, bqd_zero_opt, circuit->qreg_size, lt, pauli_t, lim_t, lt);
            if (CALL(bqd_simulate_circuit, circuit) != 0) {
                bqd_quit();
                exit(1);
            }
            bqd_quit();
        } else if (dd_kind == DD_GLIMDD) {
            /*
             * The group's three tables: the LIM and stabiliser tables sized
             * as on the LIMDD arm, and the labels' bodies as the LIM table,
             * not as the node table: at K >= 1 few labels share a body, and
             * with (1,8,x) on 9 qubits at --node-tab-size=15 a body table of
             * the node table's size filled within a gate while the LIM
             * table, four times its size, did not. The session takes at
             * most min(LIMDD_MAX_QUBITS, 255) qubits.
             */
            const int most = LIMDD_MAX_QUBITS < 255 ? LIMDD_MAX_QUBITS : 255;
            if (circuit->qreg_size > most) {
                fprintf(stderr, "glimdd: %d qubits, but a session takes at most %d in this build "
                                "(LIMDD_PAULI_WORDS=%d)\n", circuit->qreg_size, most, LIMDD_PAULI_WORDS);
                exit(1);
            }
            /* The gate loop stops at the first measurement, as on the LIMDD
             * arm, so a gate after one would be dropped without a word. */
            if (circuit->has_intermediate_measurements) {
                fprintf(stderr, "glimdd: a gate follows a measurement; -d glimdd takes measurements "
                                "at the end of the circuit only\n");
                exit(1);
            }
            glimdd_set_algebra(glimdd_algebra_opt);
            limdd_nodes_init_with(glimdd_group(glimdd_spec), circuit->qreg_size, lt, lim_t, lim_t, lt);
            limdd_set_l2(wgt_norm_strat == NORM_L2);
            stats.glimdd_l2 = limdd_get_l2();   /* what the session reads nodes by */
            stats.glimdd_algebra = glimdd_session.alg;  /* what it resolved; quit zeroes the session */
            if (CALL(glimdd_simulate_circuit, circuit) != 0) {
                limdd_nodes_quit();
                exit(1);
            }
            limdd_nodes_quit();
        } else {
            limdd_nodes_init(circuit->qreg_size, lt, lt, lim_t, lt);
            limdd_set_l2(wgt_norm_strat == NORM_L2);
            if (CALL(limdd_simulate_circuit, circuit) != 0) {
                limdd_nodes_quit();
                exit(1);
            }
            limdd_nodes_quit();
        }
    } else {
        simulate_circuit(circuit);
    }
    stats.final_cache_size = cache_getsize();

    if (json_outputfile != NULL) {
        FILE *fp = fopen(json_outputfile, "w");
        fprint_stats(fp, circuit);
        fclose(fp);
    } else {
        fprint_stats(stdout, circuit);
    }
}


int main(int argc, char *argv[])
{
    argp_parse(&argp, argc, argv, 0, 0, 0);
    quantum_circuit_t* circuit = parse_qasm_file(qasm_inputfile);
    if (reorder_qubits)
        optimize_qubit_order(circuit, reorder_qubits == 2);
    /* before the run, so that a bad file stops it at once */
    if (amp_at_file) amp_read_points(circuit->qreg_size);

    /*
     * LIMDD needs the relative merging rule, and gets it unless asked
     * otherwise.
     *
     * A LIMDD stores no weight on a low edge: the whole scale of a subdiagram
     * rides on the parent, so weights range over many orders of magnitude
     * instead of sitting near 1 the way a QMDD's do. A single ABSOLUTE
     * threshold cannot serve that range -- every weight smaller than it merges
     * with every other, which silently rewrites the state. On a 10-qubit,
     * 300-gate Clifford+T circuit the absolute rule loses norm (0.94 rather
     * than 1) and the answer moves with the weight table's size, since which
     * entry a weight meets first depends on where it hashes. Relative merging
     * bounds the error by the flow through a weight rather than by its
     * magnitude, which is exactly the insensitivity a LIMDD needs; see
     * cmap.c and Brand et al.
     *
     * QMDD keeps the historical absolute default: its normalisation holds
     * weights near 1, and the paper's numbers were taken that way.
     */
    /*
     * Allocate the whole weight table up front.
     *
     * limdd_gc does collect it now, and wgt_table_gc_init_new doubles it
     * when it runs, so in principle --wgt-tab-size could be a maximum to
     * grow towards. In practice growth never gets the chance: a collection
     * can only happen between gates, and one gate on a large diagram mints
     * millions of weights, so the table fills mid-gate and dies before
     * anything can enlarge it. Measured -- starting at 2^23 and growing,
     * rand_n20_d700 fails at every maximum up to 2^28; starting at 2^24 it
     * finishes in 53s.
     */
    if (dd_kind != DD_QMDD || wgt_tab_fixed) {
        min_wgt_tab_size = max_wgt_tab_size;
    }

    /*
     * A bigger operation cache for LIMDD, which needs one far more than a
     * QMDD does. Every node it builds runs a coset minimisation whose result
     * is memoised, and those entries are large in number and expensive to
     * recompute, where a QMDD's are neither. Measured on a 32-qubit graph
     * state: LIMDD goes from 32.0s at the 2^16 default to 11.2s at 2^22,
     * while the same circuit on a QMDD moves from 2.33s to 1.80s and two
     * other circuits get slightly slower. 2^20 is 33 MB and captures nearly
     * all of it -- 11.3s against 10.7s at four times the size.
     */
    if (dd_kind != DD_QMDD && !cache_size_set) {
        min_cachesize = max_cachesize = 1LL << 20;
    }
    /*
     * And up to a bigger one still for the BQD, whose Hadamard is a product
     * and a quotient at every node above its target, nested, with hundreds of
     * thousands to millions of distinct high cofactors in one gate, and whose
     * results the next gate asks for again. A miss there recomputes a whole
     * product. Measured with -e qisq2 on one worker: the Hadamard at gate 638
     * of clifford_T_circuit_20_700 takes more than 600s at 2^20, 74s at 2^22
     * and 33s at 2^24 and 2^26; the first 271 gates of hidden-shift_n30 go
     * from 560s to 69s, and ising_n16_s3's first 80 from 469s to 171s. But
     * 2^24 is 576 MB, whose pages cost a circuit of small gates more than its
     * gates do, again after every collection, which empties the cache. So it
     * starts at 2^20 and bqd_cache_fit grows it between gates, up to 2^24,
     * when a gate makes more results than a sixteenth of it. The maximum is
     * reserved and not touched until it is reached. --cache-size fixes it.
     */
    if (dd_kind == DD_BQD && !cache_size_set) {
        min_cachesize = 1LL << 20;
        max_cachesize = 1LL << 24;
    }

    if (dd_kind != DD_QMDD && rel_tolerance < 0 && !force_absolute) {
        /*
         * 1e-12, not the storage tolerance.
         *
         * A LIMDD's whole claim is that a stabiliser state costs O(n) nodes,
         * and that holds only if subdiagrams denoting the same state actually
         * merge. Their scalars are reached by different multiplication orders,
         * so they differ in the last bits, and at 1e-14 those differences
         * survive: a 20-qubit, 400-gate Clifford circuit -- no T gates at all
         * -- came out as 7816 nodes with 92% of the stabiliser groups trivial,
         * where exact arithmetic gives 19 nodes and none trivial. One decade
         * coarser absorbs the accumulated rounding and reproduces the exact
         * diagram node for node on 18 of 19 circuits measured, norms and
         * probabilities matching throughout.
         *
         * Erring coarse is the safe direction here, and measurably so: across
         * that suite 1e-12 never produced FEWER nodes than exact arithmetic,
         * which is what over-merging would look like. It is also why this does
         * not track -t, whose default of 1e-14 is a storage tolerance for
         * weights near 1 rather than a statement about accumulated error.
         */
        rel_tolerance = 1e-12;
        /*
         * And no zero-collapse, unless asked for. The hybrid rule normally
         * rounds anything tiny down to exactly zero, which suits a QMDD,
         * where a weight that small is numerical dust. In a LIMDD it can be
         * the entire scale of the state: the root weight of a 300-gate
         * circuit is a product of a few hundred factors and is legitimately
         * far below 1e-14. Collapsing it deletes the state rather than
         * cleaning it up, and costs about 1% of the norm on q_10 at one
         * weight table size out of six.
         */
        if (!zero_tolerance_set) zero_tolerance = 0.0;
    }

    /*
     * The normalisation strategy is a QMDD notion: which of a node's two
     * weights is divided out. A LIMDD's low edge carries the identity and all
     * scale goes up, except that L2 can be had on complex weights, by
     * reading every node at norm 1 (limdd_set_l2, in run_simulation) -- when
     * asked for with -s l2, not by the QMDD's default. Max and min are
     * unused, and demanding a strategy the backend supports would refuse
     * exact weights for no reason. qisq2 has no absolute value and so rejects
     * max, min and L2, which fall back to low.
     */
    if (dd_kind != DD_QMDD && !qsylvan_norm_supported(wgt_table_type, wgt_norm_strat)) {
        wgt_norm_strat = NORM_LOW;
    }
    /* and the JSON then says what the diagram did */
    if (dd_kind != DD_QMDD && wgt_norm_strat == NORM_L2 && !norm_strat_set) {
        wgt_norm_strat = NORM_LOW;
    }

    if (trace_file != NULL) {
        trace_out = fopen(trace_file, "w");
        if (trace_out == NULL) {
            fprintf(stderr, "cannot write the trace to %s\n", trace_file);
            exit(1);
        }
        /* a row per line as it is made: a run stopped by a timeout keeps
         * every gate it finished, where a full buffer kept the first 8 kB */
        setvbuf(trace_out, NULL, _IOLBF, 0);
    }

    if (dd_kind == DD_BQD) canon_name = "n/a";

    if (rseed == 0) rseed = time(NULL);
    srand(rseed);
    
    // Standard Lace initialization
    lace_start(workers, 0);

    // Simple Sylvan initialization
    sylvan_set_sizes(min_tablesize, max_tablesize, min_cachesize, max_cachesize);
    sylvan_init_package();
    /*
     * Before qsylvan_init_simulator, not after: the rule decides how a weight
     * is hashed, and the table is populated during initialisation (1, 0 and
     * -1, then the gate entries). Switching afterwards leaves those at
     * positions the new hash never probes, and the next lookup of 1 creates a
     * second entry for it -- two indices for one value, which breaks every
     * comparison that goes through EVBDD_ONE.
     */
    if (force_absolute) rel_tolerance = -1;
    if (rel_tolerance >= 0)
        sylvan_edge_weights_set_hybrid_tolerance(rel_tolerance, zero_tolerance);

    qsylvan_init_simulator(min_wgt_tab_size, max_wgt_tab_size, tolerance, wgt_table_type, wgt_norm_strat);
    if (wgt_inv_caching >= 0) wgt_set_inverse_chaching(wgt_inv_caching != 0);

    RUN(run_simulation, circuit);

    if (trace_out != NULL) fclose(trace_out);

    sylvan_quit();
    lace_stop();
    free_quantum_circuit(circuit);

    return 0;
}
