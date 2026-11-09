cmake_minimum_required(VERSION 3.20)
project(MetasurfaceRCWA LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(FetchContent)
# Eigen is header-only: fetched, not built (SOURCE_SUBDIR names no CMakeLists).
FetchContent_Declare(eigen
  URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
  URL_HASH SHA256=8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
  SOURCE_SUBDIR no-cmake)
FetchContent_MakeAvailable(eigen)

add_library(rcwa STATIC src/rcwa.cpp src/batch.cpp)
target_include_directories(rcwa PUBLIC include)
target_include_directories(rcwa SYSTEM PUBLIC ${eigen_SOURCE_DIR})
if(MSVC)
  target_compile_options(rcwa PUBLIC /bigobj /W4 /permissive-)
endif()

enable_testing()
add_executable(uniform tests/uniform.cpp)
target_link_libraries(uniform PRIVATE rcwa)
add_test(NAME uniform COMMAND uniform check ${CMAKE_SOURCE_DIR}/../references/uniform)
add_executable(energy tests/energy.cpp)
target_link_libraries(energy PRIVATE rcwa)
add_test(NAME energy COMMAND energy)
add_executable(grating tests/grating.cpp)
target_link_libraries(grating PRIVATE rcwa)
add_test(NAME grating COMMAND grating check ${CMAKE_SOURCE_DIR}/../references/gratings)
add_executable(two_d tests/two_d.cpp)
target_link_libraries(two_d PRIVATE rcwa)
add_test(NAME two_d COMMAND two_d)
add_executable(posts tests/posts.cpp)
target_link_libraries(posts PRIVATE rcwa)
add_test(NAME posts COMMAND posts check ${CMAKE_SOURCE_DIR}/../references/posts)
add_executable(batch tests/batch.cpp)
target_link_libraries(batch PRIVATE rcwa)
add_test(NAME batch COMMAND batch)
add_executable(symmetry tests/symmetry.cpp)
target_link_libraries(symmetry PRIVATE rcwa)
add_test(NAME symmetry COMMAND symmetry)
add_executable(amplitudes tests/amplitudes.cpp)
target_link_libraries(amplitudes PRIVATE rcwa)
add_test(NAME amplitudes COMMAND amplitudes)
add_executable(absorption tests/absorption.cpp)
target_link_libraries(absorption PRIVATE rcwa)
add_test(NAME absorption COMMAND absorption)
add_executable(schlipf tests/schlipf.cpp)
target_link_libraries(schlipf PRIVATE rcwa)
add_test(NAME schlipf COMMAND schlipf ${CMAKE_SOURCE_DIR}/../references/schlipf)

add_executable(moharam tests/moharam.cpp)
target_link_libraries(moharam PRIVATE rcwa)
add_test(NAME moharam COMMAND moharam)

# Tools
add_executable(stacked tools/stacked.cpp)
target_link_libraries(stacked PRIVATE rcwa)
add_executable(library tools/library.cpp)
target_link_libraries(library PRIVATE rcwa)
add_executable(supercell tools/supercell.cpp)
target_link_libraries(supercell PRIVATE rcwa)
add_executable(msquery tools/msquery.cpp)
target_include_directories(msquery PRIVATE include)

