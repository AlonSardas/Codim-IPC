# libshell (https://github.com/evouga/libshell): thin-shell energies; we use its per-face first and second
# fundamental forms with analytic derivatives and Hessians. Fetched at configure time, pinned to one commit.
# Only its library sources are built (its own CMakeLists, with libigl/optimization/example/tests, is not used).
if(TARGET libshell)
    return()
endif()

message(STATUS "Third-party (external): creating target 'libshell'")

include(FetchContent)
FetchContent_Declare(
    libshell
    GIT_REPOSITORY https://github.com/evouga/libshell.git
    GIT_TAG 6072d9e4b3c9f99c8cfe538b8b5560954d87dfdf
    SOURCE_SUBDIR  do_not_use_the_upstream_cmakelists
)
FetchContent_MakeAvailable(libshell)

file(GLOB LIBSHELL_SOURCES
    ${libshell_SOURCE_DIR}/src/*.cpp
    ${libshell_SOURCE_DIR}/src/SecondFundamentalForm/*.cpp
    ${libshell_SOURCE_DIR}/src/MaterialModel/*.cpp)
add_library(libshell STATIC ${LIBSHELL_SOURCES})
set_target_properties(libshell PROPERTIES POSITION_INDEPENDENT_CODE ON)
# public headers (include/) and the internal GeometryDerivatives.h (src/), which has the first fundamental form
target_include_directories(libshell PUBLIC ${libshell_SOURCE_DIR}/include ${libshell_SOURCE_DIR}/src)
target_include_directories(libshell SYSTEM PUBLIC ${EIGEN3_INCLUDE_DIR})
