# Builds the benchmarks against an installed HElib:
#   cmake -S . -B build -Dhelib_DIR=<prefix>/share/cmake/helib [-DZLW25_DIR=<HEMat_nonsquare checkout>]
#   cmake --build build
# scripts/install.sh does this with the pinned versions of NTL, HElib and HEMat_nonsquare.
cmake_minimum_required(VERSION 3.16)
project(nbmm LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(helib REQUIRED)

# All programs, HEMat_nonsquare included, are compiled with these flags. scripts/install.sh builds HEMat
# from its own CMakeLists.txt with Release and -march=native.
set(BENCH_FLAGS -O3 -march=native -DNDEBUG -fopenmp)

foreach(program bench_nbmm bench_pow2 ring_info)
  add_executable(${program} src/${program}.cpp)
  target_compile_options(${program} PRIVATE ${BENCH_FLAGS})
  target_link_options(${program} PRIVATE -fopenmp)
  target_link_libraries(${program} helib)
endforeach()

# The operation counter is preloaded into a run and finds HElib's functions at run time, so it is not
# linked against HElib.
add_library(opcount SHARED src/opcount.cpp)
target_compile_options(opcount PRIVATE -O2)
target_link_libraries(opcount ${CMAKE_DL_LIBS})

# HEMat_nonsquare of Zheng, Li and Wang, from its two source files, with src/zlw25_main.cpp as main().
set(ZLW25_DIR "" CACHE PATH "Checkout of HEMat_nonsquare (optional)")
if(ZLW25_DIR)
  add_executable(zlw25_nonsquare src/zlw25_main.cpp ${ZLW25_DIR}/BGV_matrix_new.cpp ${ZLW25_DIR}/matrix_new.cpp)
  target_include_directories(zlw25_nonsquare PRIVATE ${ZLW25_DIR})
  set_source_files_properties(${ZLW25_DIR}/BGV_matrix_new.cpp PROPERTIES COMPILE_DEFINITIONS main=zlw25_original_main)
  target_compile_options(zlw25_nonsquare PRIVATE ${BENCH_FLAGS})
  target_link_options(zlw25_nonsquare PRIVATE -fopenmp)
  target_link_libraries(zlw25_nonsquare helib)
endif()
