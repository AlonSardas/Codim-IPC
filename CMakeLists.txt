cmake_minimum_required(VERSION 3.5 FATAL_ERROR)

# Only force the compiler when this is the top-level project (plain standalone build). Setting
# CMAKE_C/CXX_COMPILER has no effect once a parent project's project() has already picked a
# compiler (e.g. when pulled in via FetchContent) -- worse, CMake detects the mismatch mid-
# configure and wipes the whole cache to restart, silently dropping the parent's cache variables
# (e.g. pybind11_DIR) along with it.
if (NOT APPLE AND CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
set(CMAKE_C_COMPILER /usr/bin/gcc)
set(CMAKE_CXX_COMPILER /usr/bin/g++)
endif()
project(JGSL CXX)

# pybind11's own CMake defaults CMAKE_BUILD_TYPE to RelWithDebInfo, whose standard flags are
# "-O2 -g -DNDEBUG". The -g (full debug symbols) adds real, measured compiler memory for
# EXPORTER_FEM_SHELL.cpp's heavily-templated/inlined code (the difference between fitting under
# a 10 GB cap and not fitting at all) for no benefit we need, since nobody debugs this at the
# C++ level. Drop just the -g, keep -O2.
# CACHE ... FORCE is itself global (unlike include_directories/add_definitions/CMAKE_CXX_FLAGS,
# which are directory-scoped and don't leak to a parent project), so only do it when this is the
# top-level build; when embedded (e.g. via FetchContent) the same thing is done further down,
# scoped to just the JGSL target via target_compile_options.
if (CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-O2 -DNDEBUG" CACHE STRING "" FORCE)
endif()

set(LINEAR_SOLVER "CHOLMOD" CACHE STRING "Direct linear system solver to use (options: EIGEN, CHOLMOD)")
set_property(CACHE LINEAR_SOLVER PROPERTY STRINGS "EIGEN" "CHOLMOD")

set(ENABLE_FEM_SHELL ON)

# These time steppers are exported regardless of ENABLE_FEM_SHELL (Export_Time_Stepper is called
# unconditionally); they are needed by Codim-IPC's own generic Python drivers (FEMSimulationBase.py
# calls Advance_One_Step_SU) but not by shell+IPC-only use (we use plain implicit Euler). Each is a
# large, independently-instantiated template, so turning them off noticeably reduces the compile
# memory and time of Library/EXPORTER.cpp. Turn one back on if you need it.
option(ENABLE_TIMESTEPPER_SYMPLECTIC "Export the symplectic Euler time stepper" OFF)
option(ENABLE_TIMESTEPPER_SHAPEUP "Export the Shape-Up time stepper (used by FEMSimulationBase.py)" OFF)
option(ENABLE_TIMESTEPPER_ADMM "Export the ADMM time stepper" OFF)

add_definitions(-DSTORAGE_ENABLED_OPENMP )
if (ENABLE_FEM_SHELL)
  add_definitions(-DENABLE_FEM_SHELL)
endif()
if (ENABLE_TIMESTEPPER_SYMPLECTIC)
  add_definitions(-DENABLE_TIMESTEPPER_SYMPLECTIC)
endif()
if (ENABLE_TIMESTEPPER_SHAPEUP)
  add_definitions(-DENABLE_TIMESTEPPER_SHAPEUP)
endif()
if (ENABLE_TIMESTEPPER_ADMM)
  add_definitions(-DENABLE_TIMESTEPPER_ADMM)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} -mfma -mbmi2 -mavx2 -fPIC -Wno-unused-variable -Wno-sign-compare -Wno-reorder")
# CMAKE_CURRENT_BINARY_DIR (not _SOURCE_DIR) so this lands in whatever build tree is actually
# being built -- for a standalone build that's already .../build (same as before); for an
# embedding project (e.g. via FetchContent) it's that project's own build tree, not this
# checkout's source directory. The source-dir version caused a FetchContent-embedded build to
# silently overwrite this checkout's own build/JGSL*.so, discovered via a literal dry run.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/CMake)
include_directories(${CMAKE_CURRENT_SOURCE_DIR}/Library)

find_package(PythonInterp 3 REQUIRED)
add_subdirectory(Externals)

# pybind11 is expected to be installed in the Python environment (pip install pybind11); the configure step needs its
# CMake directory, e.g.  cmake -S . -B build -Dpybind11_DIR=$(python -m pybind11 --cmakedir)
set(PYBIND11_FINDPYTHON ON)
find_package(pybind11 CONFIG REQUIRED)
include_directories(Externals/flat_hash_map)

pybind11_add_module(JGSL Library/EXPORTER.cpp
  Library/EXPORTER_FEM_BASE.cpp
  Library/EXPORTER_FEM_SHELL.cpp
  Library/Math/Distance/EVCTCD/CTCD.cpp)
if (NOT CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  # Embedded build: force -O2 -g0 scoped to just this target, instead of the global CACHE FORCE
  # above (so an embedding project's own targets keep their own optimization level and debug
  # info). Do NOT rely on the embedder picking CMAKE_BUILD_TYPE=RelWithDebInfo: a plain
  # scikit-build-core/pip install defaults to Release (-O3, no -g to begin with), and -O3 needs
  # MORE compiler memory than the already-tight -O2 budget this was tuned for -- confirmed the
  # hard way (an uncapped -O3 build of EXPORTER_FEM_SHELL.cpp hit 4+ GB and climbing on a system
  # already low on memory). GCC takes the last -O/-g flag on the command line, so this overrides
  # whatever the embedder's build type set, regardless of what it is.
  target_compile_options(JGSL PRIVATE -O2 -g0)
endif()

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

if(LINEAR_SOLVER STREQUAL "CHOLMOD")
  set(JGSL_DEPS Kokkos::kokkos cabanacore eigen amgcl libshell TBB::tbb SuiteSparse::SuiteSparse)
else()
  set(JGSL_DEPS Kokkos::kokkos cabanacore eigen amgcl libshell)
endif()

target_include_directories(JGSL SYSTEM PUBLIC ${EIGEN3_INCLUDE_DIR} ${Boost_INCLUDE_DIRS})
target_link_libraries(JGSL PUBLIC ${JGSL_DEPS})

if(LINEAR_SOLVER STREQUAL "CHOLMOD" AND MKL_LINKING STREQUAL "dynamic" AND MKL_ROOT)
  # A plain build keeps working by accident: CMake auto-embeds the build-tree RPATH (which
  # includes MKL_ROOT/lib, used at link time) into a just-built target by default. `cmake
  # --install` (what `pip install`/scikit-build-core runs to assemble a wheel) does NOT keep
  # that -- it clears RPATH unless INSTALL_RPATH is set, which broke `import JGSL` with
  # "libmkl_intel_lp64.so.3: cannot open shared object file" the first time this was packaged.
  set_target_properties(JGSL PROPERTIES INSTALL_RPATH "${MKL_ROOT}/lib")
endif()
