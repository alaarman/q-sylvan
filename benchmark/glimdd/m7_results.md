# M7 results: predictions met and growth rates

Generated from the M7 runs (`m7_collect.py` verdicts). Counts are per level, the terminal not counted. 'Met' counts verdicts on exact weights and on floats under the default hybrid merging rule; float runs under the absolute rule (`--merging=abs`) are not listed (that rule is not canonical near the edges of the weight table's cells). Check rows compare two builds' edges by handle on exact weights and, on floats, by target, label body and scalar to 1e-9 relative. Times are not reported. See README_m7.md for how to rerun.

| family | row | kind | prediction | source | met |
|---|---|---|---|---|---|
| hyper | H0 | check | the builds agree: amps = tower, circuit = 2^(-n/2) tower (one edge) | design 3.2 (Thm 4/5 row) | 2476 |
| hyper | H1 | exact | tower rows (p \| q, K >= d-2): quasi(i) = 1 at every level, with and without X | Thm 4 | 3480 |
| hyper | H2 | exact | tower rows, no X: stored(i) = [some S, \|S\| = K+2, min S = i, c_S != 0 mod p] | design 3.2 *derivation* (skip rule) | 1980 |
| hyper | H2x | exact | tower rows with X: stored(i) = H2's formula | note lem:orbit | 1500 |
| hyper | H3 | oracle | no X, n <= 14: stored(i), quasi(i) = orbit counts of residual phase polynomials | note prop:counts (independent oracle) | 1947 |
| hyper | H3c | oracle | as H3 for n > 14 where the oracle is cheap | note prop:counts | 1409 |
| grid | G0 | check | the builds agree (as H0) | design 3.2 | 360 |
| grid | G1 | exact | h >= k, p \| q: quasi(i) = 1 | Thm 4 | 534 |
| grid | G2 | exact | no X: H2's stored formula on the grid | design 3.2 *derivation* | 318 |
| grid | G2x | exact | with X: H2's stored formula (exact) | note lem:orbit | 216 |
| grid | G3 | oracle | no X: orbit oracle per level | note prop:counts | 358 |
| grid | G4 | bound | growth rows: quasi(d) >= 2^\|U'\| at the proof's level d, U' from the instance | Thm 6 proof (p. 14) | 278 |
| biased | B0 | check | tower, amps and circuit agree | design 3.3 | 1588 |
| biased | B1 | exact | tower rows, with and without X: stored(i) = quasi(i) = 1 | Lemma 19, \|r\| = 2, lem:orbit | 2266 |
| biased | B2 | oracle | no X: quasi = the unbiased orbit count, stored = quasi | note prop:counts | 1962 |
| biased | B2x | oracle | with X: = the no-X oracle | Lemma 20 *derivation* + prop:counts | 1735 |
| biased | B3 | bound | growth rows: quasi(d) >= 2^\|U'\| at level d (without X Thm 6's, with X Thm 9's conditions) | Thm 6 / Thm 9 proofs | 311 |
| biased | B3d | bound | with X, h < k, q = 2p: the same bound | *derivation* (Lemma 20 + Thm 6's argument) | 43 |
| biased | B4 | relational | counts with X = counts without X, per level | Lemma 20 | 1818 |
| iqp | I0 | check | iqp edge = tower; circuit = 2^(-n/2) iqp; both gate orders one edge; iqp build iff p \| q and every term <= K+1 qubits | p. 7, design 3.4 | 2224 |
| iqp | I1 | exact | K >= d-1, p \| q: terminal edge, stored 0, quasi 1; root-label gates = #terms, recursive = n (H layer) + the rest | p. 7 (D is a root label) | 2352 |
| iqp | I2 | exact | K = d-2: quasi 1 and H2's stored formula | Thm 4, design 3.2 | 1452 |
| iqp | I2x | exact | K = d-2 with X: H2's stored formula (exact) | note lem:orbit | 464 |
| iqp | I3 | oracle | no X: orbit oracle per level | note prop:counts | 1856 |
| iqp | I5 | exact | closing H on D of degree <= 2 over Z_2, 2 \| q, X: quasi(i) = 1 (a stabiliser state) | [40] + cor:mono | 61 |
| css | C0 | check | amps = bdd, circuit = 2^(-k/2) bdd (one edge) | design 3.5 | 666 |
| css | C1 | exact | with X: quasi(i) = 1 | Thm 11, [40, Thm 10] | 1123 |
| css | C2 | exact | with X: stored(i) = 1 - [e_i in C] (total m - #units) | design 3.2 *derivation* | 1123 |
| css | C3 | exact | no X: quasi(i) = 2^(s_i), stored(i) = 2^(s_i) (1 - [e_i in C]) (trellis) | note cor:bool, C11.4 | 901 |
| css | C3o | check | Sylvan's OBDD counts = the C3 formula | cor:bool | 1008 |
| css | C3t | check | brute-force enumeration of s + C = the C3 formula (m <= 24) | check | 70 |
| ds | D1 | relational | in G(w-1, 2^w, X): counts of D\|S> = counts of \|S>, per level | p. 8 | 205 |
| ds | D2 | exact | \|S> (and D\|S> at w <= 2): quasi(i) = 1 in every group with X, 2 \| q | [40] + cor:mono | 311 |
| ds | D3 | check | in G(w-1, 2^w, X): every gate of D is a root label | p. 8 | 205 |
| ds | D4 | relational | in G(w-1, 2^w, X): counts independent of the T-count | p. 8 | 55 |
| qft | Q0 | check | amps = tower, circuit = 2^(-N) tower; BD5's terms = the instance's | design 3.7 | 277 |
| qft | Q1 | exact | 2^N \| q: quasi(i) = 1 in every variable order | Thm 13; Thm 4 (degree 2) | 204 |
| qft | Q2 | exact | q = 2^N: stored(i) = 1 iff qubit i couples nonzero mod 2^N to a later qubit of the other kind | design 3.2 | 204 |
| qft | Q3 | exact | MSB-first adjacent: stored total 2N - 1; LSB-first adjacent: N | th5 closed form | 68 |
| qft | Q4 | oracle | 2N <= 14, every group: orbit oracle per level | note prop:counts | 342 |
| sum | S0 | check | the swap of \|sum^n> = the swapped state built from amplitudes (one edge) | check | 108 |
| sum | S1 | exact | \|sum^n>: quasi = (1, 2, ..., 2, 1), stored = (1, ..., 1) | note prop:thm25 (iv) | 108 |
| sum | S2 | exact | after the swap: stored(n) = quasi(n) = 2^(n-1) | Thm 25 (>=); note prop:thm25 (iii) | 216 |
| sum | S4 | exact | after the swap, every level: quasi = (1, 1, 2, ..., 2^(n-1), 2^n), stored the same but 2^n - 1 at level n+1 | *derivation* from prop:thm25 | 216 |
| chain | R1 | relational | (0,2,X) = Pauli LIMDD in every count, per level and peak | C11.3, cor:known(a) | 89 |
| chain | R2 | relational | counts non-increasing along Pauli, (0,2,X), (0,4,X), (0,8,X), (1,8,X), (2,8,X), per level and peaks | C11.2, cor:mono | 337 |
| chain | R3 | relational | norms 1 and equal across arms | check | 90 |
| chain | R4 | relational | amplitudes at 32 shared points and P(q0 = 0) equal across arms | check | 90 |
| chain | R5 | exact | root-label gates = #gates lying in G, recursive = the rest | Table 1, runner dispatch | 338 |

## Growth rates (least squares of log2 count against the size; documented, no prediction)

Least squares of log2(count) = a + b x over the finished sizes of a setting (base = 2^b per unit of x), with at least
3 distinct sizes; exact weights and the hybrid float rule. The rates describe the measured ranges only.

| family | setting | x | rate |
|---|---|---|---|
| grid (Thm 6) | row-major, no X or X, p = 2, q in {2, 4}, k = 1, 2 | grid side 2..8 | width x2.00 per side (r2 1.000); quasi total x3.3 to x4.3 |
| grid (Thm 6) | row-major, k = 1, p = 4, every q; k = 1, p = 2, q = 1 without X | grid side 2..6 | width x3.00 per side (r2 1.000); quasi total x5.6 to x7.0 |
| grid (Thm 6) | row-major, k = 2, p = 4, q in {4, 8} | grid side 2..5 | width x4.00 per side (r2 1.000); quasi total x8.4 |
| grid (Thm 6) | row-major, q = 1 (other) | grid side 2..6 | width x3.1 to x4.7 per side |
| grid (Thm 6) | random orders | grid side 2..5 | quasi total up to x131 per side |
| grid, biased (Thm 6/9) | the proof's level d | - | quasi(d) >= 2^\|U'\| met in every run (664), attained in 56 |
| biased (Lemma 20) | with X | - | counts equal to those without X, per level |
| iqp closing H layer | 28 settings | n 4..16 | quasi total x1.12 to x1.75 per qubit (median x1.29) |
| css without X (Cor 12) | random [m, m/2] codes | m 20..40 | stored total x1.40 to x1.41 per qubit (ceiling 2^(m/2)) |
| css with X (Thm 11) | the same codes | m 4..40 | m - #{i : e_i in C} stored nodes (a tower) |
| qft (Thm 13), q = 2^m < 2^N, m = 1..3 | MSB-first / LSB-first adjacent | N 2..12 | stored total x3.5 to x3.7 / x2.05 to x2.11 per pair |
| qft, q = 2^m < 2^N, m = 1..3 | random adjacent / non-adjacent | N 2..12 | x2.8 to x3.2 / x2.2 to x2.5 per pair |
| qft, q = 2^(N-1) | every order | N 5..12 | linear (x1.05 to x1.16 per pair; N + 1 nodes LSB-first) |
| sum after the swap (Thm 25) | every group | n 1..18 | exactly 2^(n+1) - 1 stored, 2^(n+1) quasi |
| D\|S> (p. 8), Pauli group | layers of level 3 | n 4..64 | stored total x1.04 to x1.14 per qubit, seed-dependent (up to 3.3e5 nodes at n = 64) |
| D\|S>, G(w-1, 2^w, X) | every layer | n 4..64 (w = 2), 4..32 (w = 3), 4..16 (w = 4) | the counts of \|S> (at most n nodes) |
| Clifford+T, random circuits | per gate set, depth, arm | n 4..16 | final nodes x1.10 to x1.48 per qubit (gate sets ct, ctp); every larger group at or below the Pauli LIMDD |
| Clifford+T corpus | (0,4,X), (0,8,X) | 90 circuits | summed final nodes 0.506 and 0.498 of (0,2,X) |

