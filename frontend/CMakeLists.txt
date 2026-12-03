
#project(fronend)


 

#############################################
#               Build fronend.exe           #
#############################################

file(GLOB_RECURSE SRC_FRONTEND ${CMAKE_SOURCE_DIR}/frontend/*.cpp)
include_directories(${CMAKE_SOURCE_DIR}/frontend/)

add_executable(frontend ${SRC_FRONTEND})
set_target_properties(frontend PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES)

target_link_libraries(frontend com-psi)
target_link_libraries(frontend aby3-ML)
target_link_libraries(frontend com-psi_Tests)
target_link_libraries(frontend aby3_Tests)
target_link_libraries(frontend oc::tests_cryptoTools)
target_link_libraries(frontend aby3-RTR)
target_link_libraries(frontend aby3-GORAM-Core)
target_link_libraries(frontend aby3-GORAM)
target_link_libraries(frontend aby3-Feddb-Core)

find_package(MPI REQUIRED)  
target_link_libraries(frontend MPI::MPI_CXX)

