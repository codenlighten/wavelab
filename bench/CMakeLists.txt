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
