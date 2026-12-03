find_package(MPI REQUIRED)

set(PII_FEDDB_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../../../..")

add_executable(hybrid_public_bench
    hybrid_public_bench.cpp
    plain_match.cpp
)

set_target_properties(hybrid_public_bench PROPERTIES
    CXX_STANDARD 17
    CXX_STANDARD_REQUIRED YES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/bin"
)

target_include_directories(hybrid_public_bench PRIVATE
    "${PII_FEDDB_ROOT}/src/backend/aby3/runtime"
    "${PII_FEDDB_ROOT}/src/backend/common"
    "${PII_FEDDB_ROOT}/src/backend/plain/libs"
)

target_link_libraries(hybrid_public_bench
    aby3-Feddb-Core
    aby3-RTR
    aby3-GORAM-Core
    aby3-ML
    aby3
    MPI::MPI_CXX
)
