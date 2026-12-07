function(sylvan_test_warnings target)
    target_compile_options(${target} PRIVATE
        $<$<COMPILE_LANG_AND_ID:C,GNU,Clang,AppleClang>:-Wall -Wextra -Werror -Wno-deprecated>
        $<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang>:-Wall -Wextra -Werror -Wno-deprecated>
        $<$<COMPILE_LANG_AND_ID:C,MSVC>:/W4>
        $<$<COMPILE_LANG_AND_ID:CXX,MSVC>:/W4>
    )
endfunction()

# ── Upstream Sylvan tests ────────────────────────────────────────────────────

add_executable(test_basic)
target_sources(test_basic PRIVATE test_basic.c)
target_link_libraries(test_basic PRIVATE qsylvan::sylvan)
target_compile_features(test_basic PRIVATE c_std_11)
sylvan_test_warnings(test_basic)

add_executable(test_zdd)
target_sources(test_zdd PRIVATE test_zdd.c)
target_link_libraries(test_zdd PRIVATE qsylvan::sylvan)
target_compile_features(test_zdd PRIVATE c_std_11)
sylvan_test_warnings(test_zdd)

add_executable(test_table)
target_sources(test_table PRIVATE test_table.c)
target_link_libraries(test_table PRIVATE qsylvan::sylvan)
target_compile_features(test_table PRIVATE c_std_11)
sylvan_test_warnings(test_table)

add_executable(test_cxx)
target_sources(test_cxx PRIVATE test_cxx.cpp)
target_link_libraries(test_cxx PRIVATE qsylvan::sylvan)
target_compile_features(test_cxx PRIVATE cxx_std_11)
sylvan_test_warnings(test_cxx)

add_executable(test_table_multi)
target_sources(test_table_multi PRIVATE test_table_multi.c)
target_link_libraries(test_table_multi PRIVATE qsylvan::sylvan)
target_compile_features(test_table_multi PRIVATE c_std_11)
sylvan_test_warnings(test_table_multi)

add_test(NAME test_table_multi COMMAND test_table_multi)

add_test(NAME test_basic COMMAND test_basic)
add_test(NAME test_zdd   COMMAND test_zdd)
add_test(NAME test_table COMMAND test_table)
add_test(NAME test_cxx   COMMAND test_cxx)

# ── Q-Sylvan MTBDD tests ─────────────────────────────────────────────────────

add_executable(test_mtbdd)
target_sources(test_mtbdd PRIVATE test_mtbdd.c)
target_link_libraries(test_mtbdd PRIVATE qsylvan::sylvan)
target_compile_features(test_mtbdd PRIVATE c_std_11)
sylvan_test_warnings(test_mtbdd)

add_executable(test_simulator_mtbdd)
target_sources(test_simulator_mtbdd PRIVATE test_simulator_mtbdd.c)
target_link_libraries(test_simulator_mtbdd PRIVATE qsylvan::sylvan)
target_compile_features(test_simulator_mtbdd PRIVATE c_std_11)
sylvan_test_warnings(test_simulator_mtbdd)

add_test(NAME test_mtbdd           COMMAND test_mtbdd)
add_test(NAME test_simulator_mtbdd COMMAND test_simulator_mtbdd)

# ── Q-Sylvan LIMDD tests ─────────────────────────────────────────────────────

add_executable(test_limdd_pauli)
target_sources(test_limdd_pauli PRIVATE test_limdd_pauli.c)
target_link_libraries(test_limdd_pauli PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_pauli PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_pauli)

add_test(NAME test_limdd_pauli COMMAND test_limdd_pauli)

add_executable(test_limdd_lim)
target_sources(test_limdd_lim PRIVATE test_limdd_lim.c)
target_link_libraries(test_limdd_lim PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_lim PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_lim)

add_test(NAME test_limdd_lim COMMAND test_limdd_lim)

add_executable(test_limdd_node)
target_sources(test_limdd_node PRIVATE test_limdd_node.c)
target_link_libraries(test_limdd_node PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_node PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_node)

add_test(NAME test_limdd_node COMMAND test_limdd_node)

add_executable(test_limdd_stab)
target_sources(test_limdd_stab PRIVATE test_limdd_stab.c)
target_link_libraries(test_limdd_stab PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_stab PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_stab)

add_test(NAME test_limdd_stab COMMAND test_limdd_stab)

add_executable(test_limdd_stab_node)
target_sources(test_limdd_stab_node PRIVATE test_limdd_stab_node.c)
target_link_libraries(test_limdd_stab_node PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_stab_node PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_stab_node)

add_test(NAME test_limdd_stab_node COMMAND test_limdd_stab_node)

add_executable(test_limdd_coset)
target_sources(test_limdd_coset PRIVATE test_limdd_coset.c)
target_link_libraries(test_limdd_coset PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_coset PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_coset)

add_test(NAME test_limdd_coset COMMAND test_limdd_coset)

add_executable(test_limdd_canon)
target_sources(test_limdd_canon PRIVATE test_limdd_canon.c)
target_link_libraries(test_limdd_canon PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_canon PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_canon)

add_test(NAME test_limdd_canon COMMAND test_limdd_canon)

add_executable(test_limdd_gc)
target_sources(test_limdd_gc PRIVATE test_limdd_gc.c)
target_link_libraries(test_limdd_gc PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gc PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gc)

add_test(NAME test_limdd_gc COMMAND test_limdd_gc)

add_executable(test_limdd_structure)
target_sources(test_limdd_structure PRIVATE test_limdd_structure.c)
target_link_libraries(test_limdd_structure PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_structure PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_structure)

add_test(NAME test_limdd_structure COMMAND test_limdd_structure)

add_executable(test_limdd_shape)
target_sources(test_limdd_shape PRIVATE test_limdd_shape.c)
target_link_libraries(test_limdd_shape PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_shape PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_shape)

add_test(NAME test_limdd_shape COMMAND test_limdd_shape)

add_executable(test_bqd)
target_sources(test_bqd PRIVATE test_bqd.c)
target_link_libraries(test_bqd PRIVATE qsylvan::sylvan)
target_compile_features(test_bqd PRIVATE c_std_11)
sylvan_test_warnings(test_bqd)

add_test(NAME test_bqd COMMAND test_bqd)

# Two cache operations with one id read each other's entries; nothing else
# would notice. Checked on the header itself, so it needs no build.
add_test(NAME test_cache_opids
         COMMAND ${CMAKE_COMMAND} -DHEADER=${PROJECT_SOURCE_DIR}/src/sylvan_int.h
                 -P ${CMAKE_CURRENT_SOURCE_DIR}/check_cache_opids.cmake)

add_executable(test_bqd_ops)
target_sources(test_bqd_ops PRIVATE test_bqd_ops.c)
target_link_libraries(test_bqd_ops PRIVATE qsylvan::sylvan)
target_compile_features(test_bqd_ops PRIVATE c_std_11)
sylvan_test_warnings(test_bqd_ops)

add_test(NAME test_bqd_ops COMMAND test_bqd_ops)

add_executable(test_bqd_gates)
target_sources(test_bqd_gates PRIVATE test_bqd_gates.c)
target_link_libraries(test_bqd_gates PRIVATE qsylvan::sylvan)
target_compile_features(test_bqd_gates PRIVATE c_std_11)
sylvan_test_warnings(test_bqd_gates)

add_test(NAME test_bqd_gates COMMAND test_bqd_gates)

add_executable(test_bqd_skip)
target_sources(test_bqd_skip PRIVATE test_bqd_skip.c)
target_link_libraries(test_bqd_skip PRIVATE qsylvan::sylvan)
target_compile_features(test_bqd_skip PRIVATE c_std_11)
sylvan_test_warnings(test_bqd_skip)

add_test(NAME test_bqd_skip COMMAND test_bqd_skip)

add_executable(test_bqd_ratio)
target_sources(test_bqd_ratio PRIVATE test_bqd_ratio.c)
target_link_libraries(test_bqd_ratio PRIVATE qsylvan::sylvan)
target_compile_features(test_bqd_ratio PRIVATE c_std_11)
sylvan_test_warnings(test_bqd_ratio)

add_test(NAME test_bqd_ratio COMMAND test_bqd_ratio)

add_executable(test_bqd_sm)
target_sources(test_bqd_sm PRIVATE test_bqd_sm.c)
target_link_libraries(test_bqd_sm PRIVATE qsylvan::sylvan)
target_compile_features(test_bqd_sm PRIVATE c_std_11)
sylvan_test_warnings(test_bqd_sm)

add_test(NAME test_bqd_sm COMMAND test_bqd_sm)

add_executable(test_bqd_xp_sm)
target_sources(test_bqd_xp_sm PRIVATE test_bqd_xp_sm.c)
target_link_libraries(test_bqd_xp_sm PRIVATE qsylvan::sylvan)
target_compile_features(test_bqd_xp_sm PRIVATE c_std_11)
sylvan_test_warnings(test_bqd_xp_sm)

add_test(NAME test_bqd_xp_sm COMMAND test_bqd_xp_sm)

add_executable(test_qisq2_ops)
target_sources(test_qisq2_ops PRIVATE test_qisq2_ops.c)
target_link_libraries(test_qisq2_ops PRIVATE qsylvan::sylvan)
target_compile_features(test_qisq2_ops PRIVATE c_std_11)
sylvan_test_warnings(test_qisq2_ops)
add_test(NAME test_qisq2_ops COMMAND test_qisq2_ops)

add_executable(test_lowlevel_ops)
target_sources(test_lowlevel_ops PRIVATE test_lowlevel_ops.c)
target_link_libraries(test_lowlevel_ops PRIVATE qsylvan::sylvan)
target_compile_features(test_lowlevel_ops PRIVATE c_std_11)
sylvan_test_warnings(test_lowlevel_ops)

add_test(NAME test_lowlevel_ops COMMAND test_lowlevel_ops)

add_executable(test_wgt_table_race)
target_sources(test_wgt_table_race PRIVATE test_wgt_table_race.c)
target_link_libraries(test_wgt_table_race PRIVATE qsylvan::sylvan)
target_compile_features(test_wgt_table_race PRIVATE c_std_11)
sylvan_test_warnings(test_wgt_table_race)

add_test(NAME test_wgt_table_race COMMAND test_wgt_table_race)

add_executable(test_limdd_ops)
target_sources(test_limdd_ops PRIVATE test_limdd_ops.c)
target_link_libraries(test_limdd_ops PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_ops PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_ops)

add_test(NAME test_limdd_ops COMMAND test_limdd_ops)

# Gates on qubits 64 and up. It runs at every LIMDD_PAULI_WORDS, and is the
# test the CI's two-word build is there for.
add_executable(test_limdd_wide)
target_sources(test_limdd_wide PRIVATE test_limdd_wide.c)
target_link_libraries(test_limdd_wide PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_wide PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_wide)

add_test(NAME test_limdd_wide COMMAND test_limdd_wide)

# The heap copies of Pauli words above one word, against what the table holds
# after each collection and after quit. Its name puts it in the CI's two-word
# job, the width where the copies exist.
add_executable(test_limdd_heap)
target_sources(test_limdd_heap PRIVATE test_limdd_heap.c)
target_link_libraries(test_limdd_heap PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_heap PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_heap)

add_test(NAME test_limdd_heap COMMAND test_limdd_heap)

# The brute-force oracle of the generalised LIMDD tests (limdd_gen_oracle.h)
# against fixtures written by glimdd_ref.py, the theory note's reference
# script (benchmark/glimdd/gen_oracle_fixtures.py). Needs no library state.
add_executable(test_limdd_gen_oracle)
target_sources(test_limdd_gen_oracle PRIVATE test_limdd_gen_oracle.c)
target_link_libraries(test_limdd_gen_oracle PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_oracle PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_oracle)

add_test(NAME test_limdd_gen_oracle
         COMMAND test_limdd_gen_oracle ${CMAKE_CURRENT_SOURCE_DIR}/limdd_gen_oracle_fixtures.txt)

# The label group interface (qsylvan_limdd_group.h) through its slow path: a
# copy of the Pauli group, at another address, must compute what the Pauli
# group computes, and every entry the shared layer uses must be called.
add_executable(test_limdd_group)
target_sources(test_limdd_group PRIVATE test_limdd_group.c)
target_link_libraries(test_limdd_group PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_group PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_group)

add_test(NAME test_limdd_group COMMAND test_limdd_group)

# The per-level counts of a diagram and of its quasi-reduced form
# (limdd_quasi_counts), against the orbits of limdd_gen_oracle.h and against
# the diagram with its skipped levels expanded.
add_executable(test_limdd_quasi)
target_sources(test_limdd_quasi PRIVATE test_limdd_quasi.c)
target_link_libraries(test_limdd_quasi PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_quasi PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_quasi)

add_test(NAME test_limdd_quasi COMMAND test_limdd_quasi)

# The labels of the generalised LIMDD (qsylvan_glimdd_sets.h, _elem.h, _label.h,
# _group.h), against the fixtures written by benchmark/glimdd/gen_m2_fixtures.py
# and the dense matrices of limdd_gen_oracle.h.
add_executable(test_limdd_gen_label)
target_sources(test_limdd_gen_label PRIVATE test_limdd_gen_label.c)
target_link_libraries(test_limdd_gen_label PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_label PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_label)

add_test(NAME test_limdd_gen_label COMMAND test_limdd_gen_label)

# The modules of the generalised LIMDD (qsylvan_glimdd_zn.h, _howell.h,
# _module.h, _scratch.h), against the same fixtures, enumerated submodules and
# certificates at large moduli.
add_executable(test_limdd_gen_module)
target_sources(test_limdd_gen_module PRIVATE test_limdd_gen_module.c)
target_link_libraries(test_limdd_gen_module PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_module PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_module)

add_test(NAME test_limdd_gen_module COMMAND test_limdd_gen_module)

# Milestone M3 of the generalised LIMDD, the diagonal family G(k,q) with skipping (design_m3.md 7).
# Its trivial bits and stabiliser stores (qsylvan_glimdd_stab.h), against limdd_gen_oracle.h, dense
# vectors and the fixtures of benchmark/glimdd/gen_m3_fixtures.py (limdd_gen_m3_fixtures.h).
add_executable(test_limdd_gen_stab)
target_sources(test_limdd_gen_stab PRIVATE test_limdd_gen_stab.c)
target_link_libraries(test_limdd_gen_stab PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_stab PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_stab)

add_test(NAME test_limdd_gen_stab COMMAND test_limdd_gen_stab)

# Its canonical form (qsylvan_glimdd_canon.h, _ops.h): scalars, R4, the root edge, MakeEdge and the
# reading of a diagram, against brute force, dense vectors and the same fixtures.
add_executable(test_limdd_gen_canon)
target_sources(test_limdd_gen_canon PRIVATE test_limdd_gen_canon.c)
target_link_libraries(test_limdd_gen_canon PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_canon PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_canon)

add_test(NAME test_limdd_gen_canon COMMAND test_limdd_gen_canon)

# The paper's theorems through the direct builders (qsylvan_glimdd_build.h).
add_executable(test_limdd_gen_theory)
target_sources(test_limdd_gen_theory PRIVATE test_limdd_gen_theory.c)
target_link_libraries(test_limdd_gen_theory PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_theory PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_theory)

add_test(NAME test_limdd_gen_theory COMMAND test_limdd_gen_theory)

# Collections and concurrency of the diagonal family.
add_executable(test_limdd_gen_gc)
target_sources(test_limdd_gen_gc PRIVATE test_limdd_gen_gc.c)
target_link_libraries(test_limdd_gen_gc PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_gc PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_gc)

add_test(NAME test_limdd_gen_gc COMMAND test_limdd_gen_gc)

# At q = 1, the diagram against the EVDD of the same states.
add_executable(test_limdd_gen_diff)
target_sources(test_limdd_gen_diff PRIVATE test_limdd_gen_diff.c)
target_link_libraries(test_limdd_gen_diff PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_diff PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_diff)

add_test(NAME test_limdd_gen_diff COMMAND test_limdd_gen_diff)

# Milestone M4 of the generalised LIMDD, G(k,q,X), the family with X (design_m4.md 7). Its stores,
# K', R4X and trivial bits (qsylvan_glimdd_gf2.h, _xstab.h, _r4x.h), against limdd_gen_oracle_m4.h,
# dense vectors and the fixtures of benchmark/glimdd/gen_m4_fixtures.py (limdd_gen_m4_fixtures.h).
add_executable(test_limdd_gen_xstab)
target_sources(test_limdd_gen_xstab PRIVATE test_limdd_gen_xstab.c)
target_link_libraries(test_limdd_gen_xstab PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_xstab PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_xstab)

add_test(NAME test_limdd_gen_xstab COMMAND test_limdd_gen_xstab)

# Its canonical form: MakeEdge with X, the root edge and the reading of a diagram, against brute
# force, dense vectors and the same fixtures.
add_executable(test_limdd_gen_xcanon)
target_sources(test_limdd_gen_xcanon PRIVATE test_limdd_gen_xcanon.c)
target_link_libraries(test_limdd_gen_xcanon PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_xcanon PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_xcanon)

add_test(NAME test_limdd_gen_xcanon COMMAND test_limdd_gen_xcanon)

# At (k,q) = (0,2) with X, the diagram against the Pauli LIMDD of the same states; monotonicity
# and the builders with X.
add_executable(test_limdd_gen_xdiff)
target_sources(test_limdd_gen_xdiff PRIVATE test_limdd_gen_xdiff.c)
target_link_libraries(test_limdd_gen_xdiff PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_xdiff PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_xdiff)

add_test(NAME test_limdd_gen_xdiff COMMAND test_limdd_gen_xdiff)

# Collections and concurrency of the family with X.
add_executable(test_limdd_gen_xgc)
target_sources(test_limdd_gen_xgc PRIVATE test_limdd_gen_xgc.c)
target_link_libraries(test_limdd_gen_xgc PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_xgc PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_xgc)

add_test(NAME test_limdd_gen_xgc COMMAND test_limdd_gen_xgc)

# Milestone M5 of the generalised LIMDD, gates and operations (design_m5.md 6): the gates and
# operations of qsylvan_glimdd_gates.h and _arith.h against dense vectors and the canonical builds
# of their results (limdd_gen_oracle_m5.h). Each with ctest's default timeout made explicit.
add_executable(test_limdd_gen_ops)
target_sources(test_limdd_gen_ops PRIVATE test_limdd_gen_ops.c)
target_link_libraries(test_limdd_gen_ops PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_ops PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_ops)

add_test(NAME test_limdd_gen_ops COMMAND test_limdd_gen_ops)
set_tests_properties(test_limdd_gen_ops PROPERTIES TIMEOUT 1500)

# Random circuits: the Pauli LIMDD at (0,2,X), the EVDD at q = 1, monotonicity and worker counts.
add_executable(test_limdd_gen_circ)
target_sources(test_limdd_gen_circ PRIVATE test_limdd_gen_circ.c)
target_link_libraries(test_limdd_gen_circ PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_circ PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_circ)

add_test(NAME test_limdd_gen_circ COMMAND test_limdd_gen_circ)
set_tests_properties(test_limdd_gen_circ PROPERTIES TIMEOUT 1500)

# Collections inside the gates and operations, worker counts and full tables.
add_executable(test_limdd_gen_opsgc)
target_sources(test_limdd_gen_opsgc PRIVATE test_limdd_gen_opsgc.c)
target_link_libraries(test_limdd_gen_opsgc PRIVATE qsylvan::sylvan)
target_compile_features(test_limdd_gen_opsgc PRIVATE c_std_11)
sylvan_test_warnings(test_limdd_gen_opsgc)

add_test(NAME test_limdd_gen_opsgc COMMAND test_limdd_gen_opsgc)
set_tests_properties(test_limdd_gen_opsgc PROPERTIES TIMEOUT 1500)

# Milestone M8 of the generalised LIMDD, its algebras (design_m8.md 6.1): the k0 algebra against
# sparse, bit for bit, on the set codec and the elements.
add_executable(test_glimdd_algebra)
target_sources(test_glimdd_algebra PRIVATE test_glimdd_algebra.c)
target_link_libraries(test_glimdd_algebra PRIVATE qsylvan::sylvan)
target_compile_features(test_glimdd_algebra PRIVATE c_std_11)
sylvan_test_warnings(test_glimdd_algebra)

add_test(NAME test_glimdd_algebra COMMAND test_glimdd_algebra)
set_tests_properties(test_glimdd_algebra PROPERTIES TIMEOUT 1500)

# ── Q-Sylvan QMDD tests ──────────────────────────────────────────────────────

foreach(_qmdd_test
        test_qmdd_normalization
        test_qmdd_basics
        test_qmdd_gates
        test_qmdd_circuits
        test_qmdd_matrix)
    add_executable(${_qmdd_test} ${_qmdd_test}.c)
    target_link_libraries(${_qmdd_test} PRIVATE qsylvan::sylvan)
    add_test(NAME ${_qmdd_test} COMMAND ${_qmdd_test})
endforeach()

add_executable(test_qmdd_gc test_qmdd_gc.c ../examples/grover.c)
target_link_libraries(test_qmdd_gc PRIVATE qsylvan::sylvan)
add_test(NAME test_qmdd_gc COMMAND test_qmdd_gc)
