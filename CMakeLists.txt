cmake_minimum_required(VERSION 3.5 FATAL_ERROR)

if (NOT APPLE)
set(CMAKE_C_COMPILER /usr/bin/gcc)
set(CMAKE_CXX_COMPILER /usr/bin/g++)
endif()
project(JGSL CXX)

set(LINEAR_SOLVER "CHOLMOD" CACHE STRING "Direct linear system solver to use (options: EIGEN, CHOLMOD)")
set_property(CACHE LINEAR_SOLVER PROPERTY STRINGS "EIGEN" "CHOLMOD")

set(ENABLE_FEM_SHELL ON)

add_definitions(-DSTORAGE_ENABLED_OPENMP )
if (ENABLE_FEM_SHELL)
  add_definitions(-DENABLE_FEM_SHELL)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} -mfma -mbmi2 -mavx2 -fPIC -Wno-unused-variable -Wno-sign-compare -Wno-reorder -include cstdint -include limits -Wno-changes-meaning -Wno-template-body")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/build")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/build")
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/CMake)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/Library)

find_package(PythonInterp 3 REQUIRED)
add_subdirectory(Externals)

# pybind11 is expected to be installed in the Python environment (pip install pybind11); the configure step needs its
# CMake directory, e.g.  cmake -S . -B build -Dpybind11_DIR=$(python -m pybind11 --cmakedir)
set(PYBIND11_FINDPYTHON ON)
find_package(pybind11 CONFIG REQUIRED)
include_directories(Externals/flat_hash_map)
include_directories(Externals/meta/include)

pybind11_add_module(JGSL Library/EXPORTER.cpp
  Library/Math/Distance/EVCTCD/CTCD.cpp)

find_package(Eigen3 REQUIRED)
add_library(eigen INTERFACE IMPORTED)
include(libshell)

find_package(Boost REQUIRED)

if(LINEAR_SOLVER STREQUAL "CHOLMOD")
  message("Linear solver: use CHOLMOD")
  include(onetbb)
  include(suitesparse)
  target_compile_definitions(JGSL PUBLIC CHOLMOD_DIRECT_SOLVER)
else()
  message("Linear solver: use Eigen (default)")
endif()

find_package(GLUT REQUIRED)

if(LINEAR_SOLVER STREQUAL "CHOLMOD")
  set(JGSL_DEPS Kokkos::kokkos cabanacore eigen amgcl libshell TBB::tbb SuiteSparse::SuiteSparse ${GLUT_LIBRARY})
else()
  set(JGSL_DEPS Kokkos::kokkos cabanacore eigen amgcl libshell ${GLUT_LIBRARY})
endif()

target_include_directories(JGSL SYSTEM PUBLIC ${EIGEN3_INCLUDE_DIR} ${Boost_INCLUDE_DIRS})
target_link_libraries(JGSL PUBLIC ${JGSL_DEPS})
