# Where the generalised LIMDD is faster

Run times of `-d glimdd` against the Pauli LIMDD and the QMDD, December 2026. This is a summary: the
circuits and the scripts of this comparison are not in the repository.

`-d glimdd` beats both other diagrams when three things hold:

1. the state is a large superposition whose phases are sums of products of two or three bits;
2. all angles are multiples of 2 pi/Q, with Q at most 65536;
3. the other two diagrams grow exponentially in every qubit order tried, and no order of the gates avoids
   the large states.

On small circuits the factor is often below 5. It rises with every added qubit.

## Set-up

- G(K,Q): labels with phases in multiples of 2 pi/Q on products of up to K+1 qubits; `x` adds bit flips.
- "Faster by" is against the fastest of the Pauli LIMDD, the QMDD and glimdd with the group (0,1), which
  has no labels.
- The Pauli LIMDD is `-d limdd` where it takes all gates, and glimdd with (0,2,x) where it refuses p, cp or rz.
- "Table full": 2^23 nodes, 2^24 labels or 2^22 weights were not enough in any setting tried.
- Every diagram has the qubit order, the sequence of commuting gates, the operand order of symmetric
  phase gates, the cache size and the canonical form that suited it best.
- Exact weights (`-e qisq2`) where all angles are multiples of pi/4, else floats under the hybrid merging rule
  (`--merging=hybrid --rel-tol 1e-12`). The float runs include the change that takes an edge's scalar out of
  the cache keys of gates and sums.
- One worker, at most three runs at once on one Apple M1 Pro with 32 GB, 600 s per run, the simulator's own
  time, median of 5 runs (3 above 0.2 s, one above 60 s).

## Wins

| Circuit | Qubits | Group | glimdd | Pauli LIMDD | QMDD | Faster by |
|---|---|---|---|---|---|---|
| Exact QFT as an operator, 14 qubits | 28 | (0,2^14) | 3.9 ms | 63 ms | 12 ms | 3.2x |
| Exact QFT as an operator, 22 qubits | 44 | (0,2^16) | 25 ms | 8.4 s | 2 s | 79x |
| Cluster state of 4-level systems, 8 x 8 grid | 128 | (0,4) | 9.4 ms | 198 ms | 449 ms | 21x |
| Cluster state of 8-level systems, 6 x 7 grid | 126 | (0,8) | 13 ms | 2.4 s | 12 s | 192x |
| Cluster state of 16-level systems, 5 x 6 grid | 120 | (0,16) | 16 ms | 15 s | table full | 970x |
| Ising evolution, random long-range couplings | 20 | (0,2^16) | 5.2 ms | 4.3 s | 392 ms | 76x |
| Ising evolution, random long-range couplings | 24 | (0,2^16) | 7.7 ms | table full | table full | only glimdd |
| Coupled cat maps, 3 maps of 8 bits | 24 | (0,512) | 96 ms | 2.1 s | 203 ms | 2.1x |
| Coupled cat maps, 5 maps of 8 bits | 40 | (0,512) | 547 ms | 222 s | 61 s | 111x |
| Coupled cat maps, 8 maps of 8 bits | 64 | (0,512) | 2.1 s | table full | table full | only glimdd |
| Random IQP circuit, 1000 gates (*) | 20 | (1,4) | 6.7 ms | 164 ms | 74 ms | 11x |
| Random IQP circuit, 1000 gates (*) | 30 | (1,8) | 11 ms | 10 s | 14 s | 983x |
| GF(2^10) multiplier (*) | 30 | (1,2) | 6.8 ms | 94 ms | 1.2 s | 14x |
| GF(2^16) multiplier (*) | 48 | (1,2) | 43 ms | 31 s | table full | 714x |
| QFT multiplier, 8 x 8 bits (*) | 32 | (1,2^16) | 302 ms | 327 s | 13 s | 44x |

(*) Without the last Hadamard layer or inverse QFT. On the two multipliers the gain is gone with it. The QFT
runs on Bell pairs, so that the state holds the whole matrix.

## Small gains and losses

| Circuit | Qubits | Group | glimdd | Pauli LIMDD | QMDD | Faster by |
|---|---|---|---|---|---|---|
| IQP on a hypercube of 12 blocks, 2 seeds | 36 | (1,2) | 58, 52 ms | 61, 53 ms | 0.34, 1.3 s | 1.0x |
| IQP on a hypercube of 16 blocks, 2 seeds | 48 | (1,2) | 483, 207 ms | 1.1 s, 598 ms | table full | 2.3x, 2.9x |
| Random CNOT+T circuit, 2 seeds | 22 | (1,8) | 7.4, 6 s | 21, 13 s | 16, 13 s | 2.2x, 2.1x |
| Random Clifford circuit, then T, CS and CCZ | 128 | (0,8,x) | 1.6 s | 1.2 s | table full | 0.75x |
| Draper adder, 16 bits | 32 | (0,2^16) | 17 ms | 865 ms | 19 ms | 1.1x |
| Approximate QFT (8 bands), 64 qubits | 128 | (0,256) | 26 ms | 100 ms | 19 ms | 0.74x |
| Surface code, distance 11, T on every qubit | 121 | (0,8) | 367 ms | 869 ms | 174 ms | 0.47x |
| ham15_med, T-count form | 102 | (1,2) | 428 ms | 61 ms | table full | 0.14x |

On 86 circuits of QASMBench and MQT Bench, glimdd with labels is more than 1.5 times faster on 8, ties on 14
and loses on 35; the others take a few milliseconds or finish with no diagram. With free angles (VQE, QAOA,
QNN) it never wins.

## Choosing the group

| Circuit | Group |
|---|---|
| Quadratic phases, angles 2 pi/2^k (QFT, cat maps, clusters, Ising, adder) | (0,Q) |
| CCZ phases (Toffoli circuits in T-count form, GF(2^m) multipliers) | (1,2) |
| T, CS and CCZ phases on a uniform superposition | (1,8) |
| Hidden shift | (1,2,x) |
| A random Clifford circuit, then T, CS and CCZ | (0,8,x) |

- K = 2 or 3 never gave fewer nodes by more than 1.3%.
- Q half of what the angles need costs nodes. Q too large costs little, so Q = 65536 is safe for unknown angles.
- Bit flips cost time (3 to 100 times on several families). With quadratic phases they help if no good qubit
  order is known.
- On floats use zero tolerance 0 above 90 qubits: 1e-14 is then larger than the amplitudes, and the state
  silently becomes 0. Check the norm in the output.

## Limits

- One machine, and one to three seeds or parameter sets per size. Qubit orders come from searches: a better
  one can still change a factor.
- The group was chosen per circuit; the other two diagrams have no such choice.
- Amplitudes were compared between the diagrams at up to 48 basis states per circuit (largest relative
  difference 2e-14). Where only glimdd finishes, they were compared with a direct formula instead.
- Decision diagrams are not the only way to simulate these states. The exact QFT, the cluster states and the
  cat maps are Clifford circuits on systems of 2^m levels, and the others are short phase polynomials.
