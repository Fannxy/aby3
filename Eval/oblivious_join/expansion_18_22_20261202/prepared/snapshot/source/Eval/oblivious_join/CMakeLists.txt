find_package(MPI REQUIRED)
add_executable(oblivious_join_bench oblivious_join_bench.cpp)
target_link_libraries(oblivious_join_bench aby3-Feddb-Core aby3-RTR
    aby3-GORAM-Core aby3-ML aby3 MPI::MPI_CXX)

set_target_properties(oblivious_join_bench PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin")

add_executable(q0_schema_bench q0_schema_bench.cpp)
target_link_libraries(q0_schema_bench aby3-Feddb-Core aby3-RTR
    aby3-GORAM-Core aby3-ML aby3 MPI::MPI_CXX)
set_target_properties(q0_schema_bench PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin")

add_executable(baseline_export baseline_export.cpp)
set_target_properties(baseline_export PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin")
