// Split out on its own: FEM/SHELL.h and FEM/Shell/DISCRETE_SHELL.h are, individually, the
// heaviest headers in the whole EXPORTER (shell physics + IPC contact for shells). Giving them
// their own translation unit, separate from everything in EXPORTER_FEM_BASE.cpp, keeps any
// single file's peak compile memory lower. No functionality moves or changes.
#include <Eigen/Eigen>
#include <Math/VECTOR.h>
#include <Math/CSR_MATRIX.h>
#include <Utils/MESHIO.h>
#include <FEM/BOUNDARY_CONDITION.h>
#include <FEM/IPC.h>
#include <Physics/NEOHOOKEAN.h>
#include <FEM/FRICTION.h>
#include <Math/DIRECT_SOLVER.h>
#include <FEM/DEFORMATION_GRADIENT.h>
#include <FEM/ELEM_TO_NODE.h>
#include <pybind11/pybind11.h>
#ifdef ENABLE_FEM_SHELL
#include <FEM/SHELL.h>
#include <FEM/Shell/DISCRETE_SHELL.h>
#endif

namespace py = pybind11;
namespace JGSL {

void Export_FEM_Shell_TU(py::module& m) {
#ifdef ENABLE_FEM_SHELL
    Export_Shell(m);
    Export_Discrete_Shell(m);
#endif
}

}
