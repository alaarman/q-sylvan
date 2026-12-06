# The experiment driver of the generalised LIMDD's milestone M7 (benchmark/glimdd/design: the
# archive's design_m7.md). One executable: the common core (m7_core.c, shared) and one source file
# per family owner (fam_diag.c, fam_struct.c). Built with the examples, so the default build (CI's
# Release job, GCC) compiles it with -Werror; the Python scripts next to it run the experiments.
add_executable(glimdd_m7 m7_core.c fam_diag.c fam_struct.c)
target_link_libraries(glimdd_m7 PRIVATE qsylvan::sylvan)
target_compile_features(glimdd_m7 PRIVATE c_std_11)
if(CMAKE_C_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(glimdd_m7 PRIVATE -Wall -Wextra -Werror -Wno-deprecated)
endif()

# A smoke test of seconds on exact weights: the paper's Figure 5 (a 4-hypergraph on 5 qubits, p = 8),
# one stored node at K = 2 and none at K = 3, also one at K = 2 with the bit flips (the same skip rule),
# and the builds agree (--strict). --expect-stored-total also fails a run that made no build, which
# --strict alone would pass. Not named test_limdd_*: the Debug and sanitizer jobs run that prefix only.
if(BUILD_TESTING)
    add_test(NAME glimdd_m7_smoke_fig5_k2
             COMMAND glimdd_m7 --family=hyper --group=2,8 --instance=${CMAKE_CURRENT_SOURCE_DIR}/m7_fig5.inst
                     --strict --expect-stored-total=1 --nodes=14 --lim=14 --body=14 --stab=14 --wgt=14 --sylvan=14 --cache=14)
    add_test(NAME glimdd_m7_smoke_fig5_k3
             COMMAND glimdd_m7 --family=hyper --group=3,8 --instance=${CMAKE_CURRENT_SOURCE_DIR}/m7_fig5.inst
                     --strict --expect-stored-total=0 --nodes=14 --lim=14 --body=14 --stab=14 --wgt=14 --sylvan=14 --cache=14)
    add_test(NAME glimdd_m7_smoke_fig5_k2x
             COMMAND glimdd_m7 --family=hyper --group=2,8,x --instance=${CMAKE_CURRENT_SOURCE_DIR}/m7_fig5.inst
                     --strict --expect-stored-total=1 --nodes=14 --lim=14 --body=14 --stab=14 --wgt=14 --sylvan=14 --cache=14)
endif()
