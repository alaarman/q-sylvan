/*
 * Copyright 2011-2016 Formal Methods and Tools, University of Twente
 * Copyright 2016-2017 Tom van Dijk, Johannes Kepler University Linz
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
 * Sylvan: parallel MTBDD/ListDD package.
 * Include this file for access to internals.
 */

#include <sylvan.h>

#ifdef __cplusplus
namespace sylvan {
#endif

/**
 * Sylvan internal header files inside the namespace
 */

#include <sylvan_cache.h>
#include <sylvan_table.h>
#include <sylvan_hash.h>

#ifndef SYLVAN_INT_H
#define SYLVAN_INT_H

#ifdef __cplusplus
extern "C" {
#endif /* __cplusplus */

/**
 * Nodes table.
 */
extern llmsset_t nodes;

/**
 * Macros for all operation identifiers for the operation cache
 */

// BDD operations
static const uint64_t CACHE_BDD_ITE                 = (0LL<<40);
static const uint64_t CACHE_BDD_AND                 = (1LL<<40);
static const uint64_t CACHE_BDD_XOR                 = (2LL<<40);
static const uint64_t CACHE_BDD_EXISTS              = (3LL<<40);
static const uint64_t CACHE_BDD_PROJECT             = (4LL<<40);
static const uint64_t CACHE_BDD_AND_EXISTS          = (5LL<<40);
static const uint64_t CACHE_BDD_AND_PROJECT         = (6LL<<40);
static const uint64_t CACHE_BDD_RELNEXT             = (7LL<<40);
static const uint64_t CACHE_BDD_RELPREV             = (8LL<<40);
static const uint64_t CACHE_BDD_SATCOUNT            = (9LL<<40);
static const uint64_t CACHE_BDD_COMPOSE             = (10LL<<40);
static const uint64_t CACHE_BDD_RESTRICT            = (11LL<<40);
static const uint64_t CACHE_BDD_CONSTRAIN           = (12LL<<40);
static const uint64_t CACHE_BDD_CLOSURE             = (13LL<<40);
static const uint64_t CACHE_BDD_ISBDD               = (14LL<<40);
static const uint64_t CACHE_BDD_SUPPORT             = (15LL<<40);
static const uint64_t CACHE_BDD_PATHCOUNT           = (16LL<<40);
static const uint64_t CACHE_BDD_DISJOINT            = (17LL<<40);

// MDD operations
static const uint64_t CACHE_MDD_RELPROD             = (20LL<<40);
static const uint64_t CACHE_MDD_MINUS               = (21LL<<40);
static const uint64_t CACHE_MDD_UNION               = (22LL<<40);
static const uint64_t CACHE_MDD_INTERSECT           = (23LL<<40);
static const uint64_t CACHE_MDD_PROJECT             = (24LL<<40);
static const uint64_t CACHE_MDD_JOIN                = (25LL<<40);
static const uint64_t CACHE_MDD_MATCH               = (26LL<<40);
static const uint64_t CACHE_MDD_RELPREV             = (27LL<<40);
static const uint64_t CACHE_MDD_SATCOUNT            = (28LL<<40);
static const uint64_t CACHE_MDD_SATCOUNTL1          = (29LL<<40);
static const uint64_t CACHE_MDD_SATCOUNTL2          = (30LL<<40);

// MTBDD operations
static const uint64_t CACHE_MTBDD_APPLY             = (40LL<<40);
static const uint64_t CACHE_MTBDD_UAPPLY            = (41LL<<40);
static const uint64_t CACHE_MTBDD_ABSTRACT          = (42LL<<40);
static const uint64_t CACHE_MTBDD_ITE               = (43LL<<40);
static const uint64_t CACHE_MTBDD_AND_ABSTRACT_PLUS = (44LL<<40);
static const uint64_t CACHE_MTBDD_AND_ABSTRACT_MAX  = (45LL<<40);
static const uint64_t CACHE_MTBDD_SUPPORT           = (46LL<<40);
static const uint64_t CACHE_MTBDD_COMPOSE           = (47LL<<40);
static const uint64_t CACHE_MTBDD_EQUAL_NORM        = (48LL<<40);
static const uint64_t CACHE_MTBDD_EQUAL_NORM_REL    = (49LL<<40);
static const uint64_t CACHE_MTBDD_MINIMUM           = (50LL<<40);
static const uint64_t CACHE_MTBDD_MAXIMUM           = (51LL<<40);
static const uint64_t CACHE_MTBDD_LEQ               = (52LL<<40);
static const uint64_t CACHE_MTBDD_LESS              = (53LL<<40);
static const uint64_t CACHE_MTBDD_GEQ               = (54LL<<40);
static const uint64_t CACHE_MTBDD_GREATER           = (55LL<<40);
static const uint64_t CACHE_MTBDD_EVAL_COMPOSE      = (56LL<<40);
static const uint64_t CACHE_MTBDD_MATVEC_MULT       = (57LL<<40);
static const uint64_t CACHE_MTBDD_MATMAT_MULT       = (58LL<<40);
static const uint64_t CACHE_MTBDD_RENUMBER_VARS     = (59LL<<40);
static const uint64_t CACHE_MTBDD_TOPVAR            = (60LL<<40);
static const uint64_t CACHE_MTBDD_TENSOR            = (61LL<<40);
static const uint64_t CACHE_MTBDD_GETNORM_MPC       = (62LL<<40);


// EVBDD operations
static const uint64_t CACHE_EVBDD_PLUS               = (70LL<<40);
static const uint64_t CACHE_EVBDD_MATVEC_MULT        = (71LL<<40);
static const uint64_t CACHE_EVBDD_MATMAT_MULT        = (72LL<<40);
static const uint64_t CACHE_EVBDD_INPROD             = (73LL<<40); // was <<30, which lands inside another op's key space
static const uint64_t CACHE_EVBDD_REPLACE_TERMINAL   = (74LL<<40);
static const uint64_t CACHE_EVBDD_INC_VARS           = (75LL<<40);
static const uint64_t CACHE_EVBDD_CLEAN_WGT_TABLE    = (76LL<<40);
static const uint64_t CACHE_EVBDD_IS_ORDERED         = (77LL<<40);

/*
 * 84..87, NOT 80..83: those are the edge weight operations below, and an
 * operation id is not a tag that is checked -- it is simply OR-ed into the
 * first key word. Two operations sharing an id therefore share cache entries
 * whenever the rest of the key agrees, and each reads back whatever the other
 * stored. That is what these four did: cache_get3 passes 0 as the first key
 * for a LIMDD operation and a weight index for a weight operation, so the
 * first words coincide whenever that weight is EVBDD_ZERO, and CANONIZE's
 * second key is a node index while WGT_DIV's is a weight index -- both small
 * integers, so they met often. CANONIZE then read a weight index back as an
 * edge. It showed up only with a deferred canonical form, since that is when
 * CANONIZE entries and weight arithmetic are live at the same time.
 */
static const uint64_t CACHE_LIMDD_PLUS               = (84LL<<40);
static const uint64_t CACHE_LIMDD_GATE               = (85LL<<40);
static const uint64_t CACHE_LIMDD_CGATE              = (86LL<<40);
static const uint64_t CACHE_LIMDD_CANONIZE           = (87LL<<40);
static const uint64_t CACHE_LIMDD_NORMSQ             = (88LL<<40);
static const uint64_t CACHE_LIMDD_MINCOSET           = (89LL<<40);
/* the lazy canonical form's canonical node of a stored node, keyed by node */
static const uint64_t CACHE_LIMDD_CLASSKEY           = (189LL<<40);
/* 200 and up: the generic LIMDD over a group <C^{<=k}R_q(,X)> (glimdd), whose
 * keys hold its own labels and stabiliser handles, never a Pauli LIMDD's. Its
 * operations, the coset minimisation (by var and mode as well) and the
 * stabiliser lifted over skipped levels; set now, before the milestones that
 * use them, so that work on them in parallel draws on one list. Not 190:
 * 190 and 191 are the EVBDD plus by bitwise and by ratio keys of the
 * cache-ratio-keys branch (CACHE_EVBDD_PLUS_BITWISE, _RATIO), not merged
 * here, and 190-199 are left to it, so that the two lists meet without
 * renumbering; test_cache_opids sees only one tree at a time. */
static const uint64_t CACHE_GLIMDD_PLUS              = (200LL<<40);
static const uint64_t CACHE_GLIMDD_TIMES             = (201LL<<40);
static const uint64_t CACHE_GLIMDD_RESTRICT          = (202LL<<40);
static const uint64_t CACHE_GLIMDD_PROJECT           = (203LL<<40);
static const uint64_t CACHE_GLIMDD_GATE              = (204LL<<40);
static const uint64_t CACHE_GLIMDD_CGATE             = (205LL<<40);
static const uint64_t CACHE_GLIMDD_PHASE             = (206LL<<40);
static const uint64_t CACHE_GLIMDD_CANONIZE          = (207LL<<40);
static const uint64_t CACHE_GLIMDD_NORMSQ            = (208LL<<40);
static const uint64_t CACHE_GLIMDD_MINCOSET          = (209LL<<40);
static const uint64_t CACHE_GLIMDD_STABEXT           = (210LL<<40);
/* 95, and not 91, which is CACHE_QMDD_CGATE below: the comment above applies
 * to every block, and test_cache_opids checks that no two ids agree. */
static const uint64_t CACHE_BQD_PROD                 = (95LL<<40);
/* the BQD's pointwise operations on any support, and its gates */
static const uint64_t CACHE_BQD_MUL                  = (96LL<<40);
static const uint64_t CACHE_BQD_ADD                  = (97LL<<40);
static const uint64_t CACHE_BQD_XPROD                = (98LL<<40);
static const uint64_t CACHE_BQD_XQUOT                = (99LL<<40);
static const uint64_t CACHE_BQD_COF1                 = (114LL<<40);
static const uint64_t CACHE_BQD_GATE                 = (115LL<<40);
static const uint64_t CACHE_BQD_FULL                 = (116LL<<40);
static const uint64_t CACHE_BQD_RESTRICT             = (117LL<<40);
static const uint64_t CACHE_BQD_PROJECT              = (118LL<<40);
/* the pointwise operations and restrictions of qsylvan_evdd_ops.h and of
 * qsylvan_limdd_ops.h, with the same meaning on every diagram */
static const uint64_t CACHE_EVBDD_TIMES              = (119LL<<40);
static const uint64_t CACHE_EVBDD_RESTRICT           = (120LL<<40);
static const uint64_t CACHE_EVBDD_PROJECT            = (121LL<<40);
static const uint64_t CACHE_LIMDD_TIMES              = (122LL<<40);
static const uint64_t CACHE_LIMDD_RESTRICT           = (123LL<<40);
static const uint64_t CACHE_LIMDD_PROJECT            = (124LL<<40);
/* the BQD's translation and Pauli families, qsylvan_bqd_xp.h: their keys hold
 * labelled edges, which the scalar family's never do */
static const uint64_t CACHE_BQD_XP_MUL               = (125LL<<40);
static const uint64_t CACHE_BQD_XP_ADD               = (126LL<<40);
static const uint64_t CACHE_BQD_XP_XPROD             = (127LL<<40);
static const uint64_t CACHE_BQD_XP_XQUOT             = (128LL<<40);
static const uint64_t CACHE_BQD_XP_CANON             = (129LL<<40);
static const uint64_t CACHE_BQD_XP_JOIN              = (130LL<<40);
static const uint64_t CACHE_BQD_XP_GATE              = (131LL<<40);
static const uint64_t CACHE_BQD_XP_RESTRICT          = (132LL<<40);
static const uint64_t CACHE_BQD_XP_PROJECT           = (133LL<<40);
/* the BQD's gates without the high cofactor (skip:sec:ratio of bqd-skip.tex):
 * the support indicator and its exponent, the permutations of two qubits,
 * X, the phase multiplications, and the exponent diagrams they recurse on */
static const uint64_t CACHE_BQD_IND                  = (134LL<<40);
static const uint64_t CACHE_BQD_IOTA                 = (135LL<<40);
static const uint64_t CACHE_BQD_SUBSET               = (136LL<<40);
static const uint64_t CACHE_BQD_PERM                 = (137LL<<40);
static const uint64_t CACHE_BQD_PAIR                 = (138LL<<40);
static const uint64_t CACHE_BQD_XQ                   = (139LL<<40);
static const uint64_t CACHE_BQD_PHASEMUL             = (140LL<<40);
static const uint64_t CACHE_BQD_EXP                  = (141LL<<40);
static const uint64_t CACHE_BQD_EXP_SUB              = (142LL<<40);
static const uint64_t CACHE_BQD_EXP_ADD              = (143LL<<40);
static const uint64_t CACHE_BQD_EXP_SEL              = (144LL<<40);
static const uint64_t CACHE_BQD_EXP_TRANSLATE        = (145LL<<40);
static const uint64_t CACHE_BQD_XP_IND               = (146LL<<40);
static const uint64_t CACHE_BQD_XP_IOTA              = (147LL<<40);
static const uint64_t CACHE_BQD_XP_PERM              = (148LL<<40);
/* two, for the two values of the high operand's restriction: the key has no
 * room for it beside the scalar, the qubit and the low one's */
static const uint64_t CACHE_BQD_XP_PAIR0             = (149LL<<40);
static const uint64_t CACHE_BQD_XP_PAIR1             = (150LL<<40);
static const uint64_t CACHE_BQD_XP_CANONT            = (151LL<<40);
static const uint64_t CACHE_BQD_XP_PHASEMUL          = (152LL<<40);
static const uint64_t CACHE_BQD_XP_PHASEMULP         = (153LL<<40);
/* the scalar family under rule SM, qsylvan_bqd_sm.h (skip:sec:sm:impl of
 * bqd-skip.tex): Apply, the high cofactor, the support walks, the gates,
 * selections and phase multiplications */
static const uint64_t CACHE_BQD_SM_MUL               = (154LL<<40);
static const uint64_t CACHE_BQD_SM_RATIO             = (155LL<<40);
static const uint64_t CACHE_BQD_SM_ADD               = (156LL<<40);
static const uint64_t CACHE_BQD_SM_COF1              = (157LL<<40);
static const uint64_t CACHE_BQD_SM_GATE              = (158LL<<40);
static const uint64_t CACHE_BQD_SM_RESTRICT          = (159LL<<40);
static const uint64_t CACHE_BQD_SM_PROJECT           = (160LL<<40);
static const uint64_t CACHE_BQD_SM_IND               = (161LL<<40);
static const uint64_t CACHE_BQD_SM_SUBSET            = (162LL<<40);
static const uint64_t CACHE_BQD_SM_DEP               = (163LL<<40);
static const uint64_t CACHE_BQD_SM_SIDE              = (164LL<<40);
static const uint64_t CACHE_BQD_SM_XQ                = (165LL<<40);
static const uint64_t CACHE_BQD_SM_PAIR              = (166LL<<40);
static const uint64_t CACHE_BQD_SM_PERM              = (167LL<<40);
static const uint64_t CACHE_BQD_SM_DIAG              = (168LL<<40);
static const uint64_t CACHE_BQD_SM_PHASEMUL          = (169LL<<40);
static const uint64_t CACHE_BQD_SM_EXP               = (170LL<<40);
static const uint64_t CACHE_BQD_SM_IOTA              = (171LL<<40);
/* the translation and Pauli families under rule SM, qsylvan_bqd_xp_sm.h
 * (skip:sec:sm:xp of bqd-skip.tex): keys of labelled edges, as the copy
 * rule's of those families, under ids of their own */
static const uint64_t CACHE_BQD_XPSM_MUL             = (172LL<<40);
static const uint64_t CACHE_BQD_XPSM_RATIO           = (173LL<<40);
static const uint64_t CACHE_BQD_XPSM_ADD             = (174LL<<40);
static const uint64_t CACHE_BQD_XPSM_COF1            = (175LL<<40);
static const uint64_t CACHE_BQD_XPSM_CANON           = (176LL<<40);
static const uint64_t CACHE_BQD_XPSM_IND             = (177LL<<40);
static const uint64_t CACHE_BQD_XPSM_SUBSET          = (178LL<<40);
static const uint64_t CACHE_BQD_XPSM_DEP             = (179LL<<40);
static const uint64_t CACHE_BQD_XPSM_GATE            = (180LL<<40);
static const uint64_t CACHE_BQD_XPSM_RESTRICT        = (181LL<<40);
static const uint64_t CACHE_BQD_XPSM_PROJECT         = (182LL<<40);
static const uint64_t CACHE_BQD_XPSM_PAIR0           = (183LL<<40);
static const uint64_t CACHE_BQD_XPSM_PAIR1           = (184LL<<40);
static const uint64_t CACHE_BQD_XPSM_PERM            = (185LL<<40);
static const uint64_t CACHE_BQD_XPSM_PHASEMUL        = (186LL<<40);
static const uint64_t CACHE_BQD_XPSM_PHASEMULP       = (187LL<<40);
static const uint64_t CACHE_BQD_XPSM_SIDE            = (188LL<<40);

// Operations on EVBDD edge weights
static const uint64_t CACHE_WGT_ADD                 = (80LL<<40);
static const uint64_t CACHE_WGT_SUB                 = (81LL<<40);
static const uint64_t CACHE_WGT_MUL                 = (82LL<<40);
static const uint64_t CACHE_WGT_DIV                 = (83LL<<40);

// QMDD operations
static const uint64_t CACHE_QMDD_GATE               = (90LL<<40);
static const uint64_t CACHE_QMDD_CGATE              = (91LL<<40);
static const uint64_t CACHE_QMDD_CGATE_RANGE        = (92LL<<40);
static const uint64_t CACHE_QMDD_SUBCIRC            = (93LL<<40);
static const uint64_t CACHE_QMDD_PROB               = (94LL<<40);

// TODO: renumber

// ZDD operations
static const uint64_t CACHE_ZDD_FROM_MTBDD          = (100LL<<40);
static const uint64_t CACHE_ZDD_TO_MTBDD            = (101LL<<40);
static const uint64_t CACHE_ZDD_EXTEND_DOMAIN       = (102LL<<40);
static const uint64_t CACHE_ZDD_SUPPORT             = (103LL<<40);
static const uint64_t CACHE_ZDD_PATHCOUNT           = (104LL<<40);
static const uint64_t CACHE_ZDD_AND                 = (105LL<<40);
static const uint64_t CACHE_ZDD_OR                  = (106LL<<40);
static const uint64_t CACHE_ZDD_ITE                 = (107LL<<40);
static const uint64_t CACHE_ZDD_NOT                 = (108LL<<40);
static const uint64_t CACHE_ZDD_DIFF                = (109LL<<40);
static const uint64_t CACHE_ZDD_EXISTS              = (110LL<<40);
static const uint64_t CACHE_ZDD_PROJECT             = (111LL<<40);
static const uint64_t CACHE_ZDD_ISOP                = (112LL<<40);
static const uint64_t CACHE_ZDD_COVER_TO_BDD        = (113LL<<40);

#ifdef __cplusplus
}
#endif /* __cplusplus */

#include <sylvan_evbdd_int.h>
#include <sylvan_mtbdd_int.h>
#include <sylvan_ldd_int.h>
#include <sylvan_zdd_int.h>

#ifdef __cplusplus
} /* namespace */
#endif

#endif
