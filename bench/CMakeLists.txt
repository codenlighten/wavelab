add_executable(bench_fdtd bench_fdtd.cpp)

target_link_libraries(bench_fdtd PRIVATE
    wavelab::core
    wavelab::flags)

if(WAVELAB_BUILD_CUDA)
    target_link_libraries(bench_fdtd PRIVATE wavelab::cuda)
    target_compile_definitions(bench_fdtd PRIVATE WAVELAB_BENCH_HAVE_CUDA=1)
else()
    target_compile_definitions(bench_fdtd PRIVATE WAVELAB_BENCH_HAVE_CUDA=0)
endif()

# WL-OP-001J: the economics sweep. Shares the test suite's operator probing
# helper so the bench and the unit test cannot drift apart.
add_executable(op_economics op_economics.cpp)

target_link_libraries(op_economics PRIVATE
    wavelab::core
    wavelab::flags)

target_include_directories(op_economics PRIVATE ${CMAKE_SOURCE_DIR}/tests)

# WL-OP-001L: the horizon sweep. Shares the unit test's method implementations
# so the bench and the test cannot drift apart.
add_executable(transfer_economics transfer_economics.cpp)
target_link_libraries(transfer_economics PRIVATE wavelab::core wavelab::flags)
target_include_directories(transfer_economics PRIVATE ${CMAKE_SOURCE_DIR}/tests)

# WL-OP-001N: the damping sweep. Same method implementations as the unit
# test, so the bench cannot drift away from what the test certifies.
add_executable(damping_economics damping_economics.cpp)
target_link_libraries(damping_economics PRIVATE wavelab::core wavelab::flags)
target_include_directories(damping_economics PRIVATE ${CMAKE_SOURCE_DIR}/tests)

# WL-OP-002: the tensor sweep. Same method implementations as the unit
# test, so the bench cannot drift away from what the test certifies.
add_executable(tensor_economics tensor_economics.cpp)
target_link_libraries(tensor_economics PRIVATE wavelab::core wavelab::flags)
target_include_directories(tensor_economics PRIVATE ${CMAKE_SOURCE_DIR}/tests)

# WL-OP-002E5: the strict-gap sweep. Shares the unit test's exact
# arithmetic so the bench and the test cannot drift apart.
add_executable(gap_sweep gap_sweep.cpp)
target_link_libraries(gap_sweep PRIVATE wavelab::core wavelab::flags)
target_include_directories(gap_sweep PRIVATE ${CMAKE_SOURCE_DIR}/tests)
