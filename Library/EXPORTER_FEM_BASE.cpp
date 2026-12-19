// Split out of EXPORTER.cpp (and, later, out of what used to be one combined EXPORTER_FEM.cpp)
// purely to keep compiler memory down: each of these headers is individually heavy to compile,
// and giving them their own translation unit, separate from the Shell/DiscreteShell one (see
// EXPORTER_FEM_SHELL.cpp), keeps any single file's peak memory lower. No functionality moves or
// changes; these are the exact same calls that used to be made inside Export_FEM
// (FEM/FEM_EXPORTER.h), which is still there and still does the same thing in one call, for
// anyone who wants it; we just don't call it from here anymore.
#include <Eigen/Eigen>
#include <Math/VECTOR.h>
#include <pybind11/pybind11.h>
#include <FEM/DEFORMATION_GRADIENT.h>
#include <FEM/ELEM_TO_NODE.h>
#include <FEM/BOUNDARY_CONDITION.h>
// FEM/TimeStepper/IMPLICIT_EULER.h (pulled in by TIME_STEPPER.h below) calls Compute_DBC_Energy;
// in the old combined EXPORTER_FEM.cpp this came transitively via Physics/CONSTITUTIVE_MODEL.h
// (included by EXPORTER.cpp, a different, separate translation unit now), so it needs its own
// explicit include here.
#include <FEM/Shell/DIRICHLET.h>
#include <FEM/TimeStepper/TIME_STEPPER.h>

namespace py = pybind11;
namespace JGSL {

void Export_FEM_Base_TU(py::module& m) {
    Export_Deformation_Gradient(m);
    Export_Elem_To_Node(m);
    Export_Boundary_Condition(m);

    py::module time_stepper_m = m.def_submodule("TimeStepper", "A submodule of JGSL for FEM time steppers");
    Export_Time_Stepper(time_stepper_m);
}

}
