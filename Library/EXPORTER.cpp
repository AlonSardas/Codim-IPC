#include <Eigen/Eigen>
#include <Math/VECTOR.h>
#include <Math/CSR_MATRIX.h>
#include <Physics/CONSTITUTIVE_MODEL.h>
#include <Utils/STDCONTAINER.h>
#include <Utils/MESHIO.h>
#include <Utils/RANDOM.h>
#include <Utils/PROFILER.h>
#include <Utils/PARAMETER.h>
#include <Storage/prelude.hpp>
#include <Storage2/PRELUDE.hpp>
#include <pybind11/pybind11.h>

namespace py = pybind11;
namespace JGSL {

// Defined in EXPORTER_FEM_BASE.cpp / EXPORTER_FEM_SHELL.cpp (separate translation units,
// purely to keep compiler memory down; see those files' top comments).
void Export_FEM_Base_TU(py::module& m);
void Export_FEM_Shell_TU(py::module& m);

// Not FEM-related, but kept here (it only needs Storage/prelude.hpp and Math/VECTOR.h, both
// already included above) rather than in its own translation unit, since it is small.
template <class EX_SPACE, class MEM_SPACE, std::size_t BIN_SIZE> void Export_Storage(py::module &m) {
    // Basic Single Element, Single Precision Float Storages
    py::class_<BASE_STORAGE<float>>(m, "SfStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<float, 2>>>(m, "V2fStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<float, 3>>>(m, "V3fStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<float, 4>>>(m, "V4fStorage").def(py::init());
    py::class_<BASE_STORAGE<MATRIX<float, 2>>>(m, "M2fStorage").def(py::init());
    py::class_<BASE_STORAGE<MATRIX<float, 3>>>(m, "M3fStorage").def(py::init());
    py::class_<BASE_STORAGE<MATRIX<float, 4>>>(m, "M4fStorage").def(py::init());
    // Basic Single Element, Double Precision Float Storages
    py::class_<BASE_STORAGE<double>>(m, "SdStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<double, 2>>>(m, "V2dStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<double, 3>>>(m, "V3dStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<double, 4>>>(m, "V4dStorage").def(py::init());
    py::class_<BASE_STORAGE<MATRIX<double, 2>>>(m, "M2dStorage").def(py::init());
    py::class_<BASE_STORAGE<MATRIX<double, 3>>>(m, "M3dStorage").def(py::init());
    py::class_<BASE_STORAGE<MATRIX<double, 4>>>(m, "M4dStorage").def(py::init());
    py::class_<BASE_STORAGE<int>>(m, "SiStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<int, 2>>>(m, "V2iStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<int, 3>>>(m, "V3iStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<int, 4>>>(m, "V4iStorage").def(py::init());
    // advanced mesh storage
    py::class_<BASE_STORAGE<VECTOR<double, 2>, VECTOR<double, 2>, VECTOR<double, 2>, double>>(m, "V2dV2dV2dSdStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<double, 3>, VECTOR<double, 3>, VECTOR<double, 3>, double>>(m, "V3dV3dV3dSdStorage").def(py::init());
    py::class_<BASE_STORAGE<MATRIX<double, 2>, MATRIX<double, 2>>>(m, "M2dM2dSdStorage").def(py::init());
    py::class_<BASE_STORAGE<MATRIX<double, 3>, MATRIX<double, 3>>>(m, "M3dM3dSdStorage").def(py::init());
    // advanced moving boundary condition storage
    py::class_<BASE_STORAGE<VECTOR<int, 2>, VECTOR<double, 2>, VECTOR<double, 2>, VECTOR<double, 2>, double>>(m, "V2iV2dV2dV2dSdStorage").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<int, 2>, VECTOR<double, 3>, VECTOR<double, 3>, VECTOR<double, 3>, double>>(m, "V2iV3dV3dV3dSdStorage").def(py::init());
    // Advanced Particle Storages
    py::class_<BASE_STORAGE<VECTOR<float, 2>, VECTOR<float, 2>, float>>(m, "XVm2f").def(py::init());
    py::class_<BASE_STORAGE<VECTOR<float, 3>, VECTOR<float, 3>, float>>(m, "XVm3f").def(py::init());
}

PYBIND11_MODULE(JGSL, m) {
    m.def("Kokkos_Initialize", &Kokkos_Initialize);
    m.def("Kokkos_Finalize", &Kokkos_Finalize);
    Export_Vector(m);
    Export_Random(m);
    py::module meshIO_m = m.def_submodule("MeshIO", "A submodule of JGSL for mesh IO");
    Export_MeshIO(meshIO_m);
    Export_StdContainer(m);
    Export_Constitutive_Model<double, 2>(m);
    Export_Constitutive_Model<double, 3>(m);
    py::module storage_m = m.def_submodule("Storage", "A submodule of JGSL for Storage");
    Export_Storage<Kokkos::Serial, Kokkos::HostSpace, 4>(storage_m);
    py::module storage_2_m = m.def_submodule("Storage2", "The newer version of Storage");
    Export_Storage_2(storage_2_m);
    Export_Profiler(m);
    py::module FEM_m = m.def_submodule("FEM", "A submodule of JGSL for FEM utils");
    Export_FEM_Base_TU(FEM_m);
    Export_FEM_Shell_TU(FEM_m);
    Export_SPARSE_MATRIX(m);
    PARAMETER::Export(m);
}

}
