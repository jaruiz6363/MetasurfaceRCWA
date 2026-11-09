cmake_minimum_required(VERSION 3.20)
project(MetasurfaceRCWA LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(FetchContent)
# Extracted files get the extraction time (CMake 3.24 and later; older versions do so anyway).
if(POLICY CMP0135)
  cmake_policy(SET CMP0135 NEW)
endif()
# Eigen is header-only: fetched, not built (SOURCE_SUBDIR names no CMakeLists).
FetchContent_Declare(eigen
  URL https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
  URL_HASH SHA256=8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72
  SOURCE_SUBDIR no-cmake)
FetchContent_MakeAvailable(eigen)

add_library(rcwa STATIC src/rcwa.cpp src/batch.cpp)
target_include_directories(rcwa PUBLIC include)
target_include_directories(rcwa SYSTEM PUBLIC ${eigen_SOURCE_DIR})
# solve_all runs on std::thread; older Linux C libraries need pthread linked explicitly.
find_package(Threads REQUIRED)
target_link_libraries(rcwa PUBLIC Threads::Threads)
if(MSVC)
  target_compile_options(rcwa PUBLIC /bigobj /W4 /permissive-)
endif()
# Position-independent and with hidden symbols, so that it can go into the shared library below,
# which exports only its C interface.
set_target_properties(rcwa PROPERTIES POSITION_INDEPENDENT_CODE ON CXX_VISIBILITY_PRESET hidden
                      VISIBILITY_INLINES_HIDDEN ON)

# The shared library: rcwa_c.dll (Windows), librcwa_c.dylib (macOS), librcwa_c.so (Linux), with
# the C interface include/rcwa/rcwa_c.h. Only that interface is exported.
add_library(rcwa_c SHARED src/rcwa_c.cpp)
target_link_libraries(rcwa_c PRIVATE rcwa)
target_include_directories(rcwa_c PUBLIC include)
set_target_properties(rcwa_c PROPERTIES CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN ON)
include(GNUInstallDirs)
install(TARGETS rcwa_c RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(FILES include/rcwa/rcwa_c.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/rcwa)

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

add_executable(shapes tests/shapes.cpp)
target_link_libraries(shapes PRIVATE rcwa)
add_test(NAME shapes COMMAND shapes)

add_executable(atoms tests/atoms.cpp)
target_link_libraries(atoms PRIVATE rcwa)
target_include_directories(atoms PRIVATE include)
add_test(NAME atoms COMMAND atoms ${CMAKE_SOURCE_DIR}/../examples/libraries)

add_executable(c_api tests/c_api.c)
target_link_libraries(c_api PRIVATE rcwa_c)
if(NOT MSVC)
  target_link_libraries(c_api PRIVATE m)
endif()
add_test(NAME c_api COMMAND c_api)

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

