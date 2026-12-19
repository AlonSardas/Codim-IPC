#pragma once

#include <FEM/DEFORMATION_GRADIENT.h>
#include <FEM/ELEM_TO_NODE.h>
#include <FEM/BOUNDARY_CONDITION.h>
#include <FEM/TimeStepper/TIME_STEPPER.h>
#include <FEM/SHELL.h>
#include <FEM/Shell/DISCRETE_SHELL.h>
#include <FEM/FRACTURE.h>
#include <FEM/IPC.h>
#include <pybind11/pybind11.h>

namespace py = pybind11;
namespace JGSL {

void Export_FEM(py::module& m) {
    Export_Deformation_Gradient(m);
    Export_Elem_To_Node(m);
    Export_Boundary_Condition(m);

    py::module time_stepper_m = m.def_submodule("TimeStepper", "A submodule of JGSL for FEM time steppers");
    Export_Time_Stepper(time_stepper_m);

#ifdef ENABLE_FEM_SHELL
    Export_Shell(m);
    Export_Discrete_Shell(m);
#endif

#ifdef ENABLE_FEM_FRACTURE
    py::module fracture_m = m.def_submodule("Fracture", "A submodule of JGSL for FEM fracture");
    Export_Fracture(fracture_m);
#endif
}

}
