// Split out of EXPORTER.cpp purely to keep compiler memory down: FEM/FEM_EXPORTER.h's own
// transitive includes (DEFORMATION_GRADIENT, ELEM_TO_NODE, BOUNDARY_CONDITION, TimeStepper,
// SHELL, DISCRETE_SHELL, FRACTURE) are individually heavy to compile, and compiling them in a
// separate translation unit from everything else in EXPORTER.cpp roughly halves the peak memory
// of either single file. No functionality moves or changes; these are the exact same calls that
// used to be made directly inside PYBIND11_MODULE(JGSL, m) in EXPORTER.cpp.
#include <FEM/FEM_EXPORTER.h>

namespace py = pybind11;
namespace JGSL {

// Export_Storage is a template defined inside FEM_EXPORTER.h itself (not FEM-related, but it
// lives there); wrapping it here keeps the Kokkos:: template arguments out of EXPORTER.cpp.
void Export_Storage_TU(py::module& m) {
    Export_Storage<Kokkos::Serial, Kokkos::HostSpace, 4>(m);
}

void Export_FEM_TU(py::module& m) {
    Export_FEM(m);
}

}
