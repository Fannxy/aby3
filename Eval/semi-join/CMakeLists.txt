find_package(MPI REQUIRED)
add_executable(semi_join_bench semi_join_main.cpp semi_join_bench.cpp)
target_link_libraries(semi_join_bench aby3-Feddb-Core aby3-RTR
    aby3-GORAM-Core aby3-ML aby3 MPI::MPI_CXX)
set_target_properties(semi_join_bench PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin")

add_subdirectory(new)
