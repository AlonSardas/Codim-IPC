# pybind11, fetched at configure time and pinned to the commit of tag v3.1.0 (needed for Python 3.14; the copy that
# is bundled in Externals/ is 2.x and not used any more). Provides pybind11_add_module().
if(TARGET pybind11::module)
    return()
endif()

message(STATUS "Third-party (external): fetching pybind11")

include(FetchContent)
FetchContent_Declare(
    pybind11
    GIT_REPOSITORY https://github.com/pybind/pybind11.git
    GIT_TAG 97bf890db679505a14dfe547a5e77bb2bd05dc90   # v3.1.0
)
set(PYBIND11_FINDPYTHON ON)                       # use CMake's FindPython, with the same interpreter as above
set(Python_EXECUTABLE "${PYTHON_EXECUTABLE}")
FetchContent_MakeAvailable(pybind11)
