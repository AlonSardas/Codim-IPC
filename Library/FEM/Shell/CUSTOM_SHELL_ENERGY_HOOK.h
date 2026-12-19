#pragma once
// A pluggable per-element shell energy: Compute_IncPotential/_Gradient/_Hessian call this
// instead of the built-in membrane + bending energy when a non-null hook is passed in. This
// header deliberately knows nothing about how the energy is computed (strain-based, mass-spring,
// anything else) -- that's entirely up to whoever implements it (e.g. ShellSimulation, which
// implements a Psi(a, b) strain-based energy on top of libshell). Passing a null hook means this
// energy is off.

#include <FEM/DATA_TYPE.h>

#include <Eigen/Sparse>
#include <vector>

namespace JGSL {

template <class T, int dim>
struct CUSTOM_SHELL_ENERGY_HOOK {
    virtual ~CUSTOM_SHELL_ENERGY_HOOK() = default;
    virtual void Compute_Energy(T h, MESH_NODE<T, dim>& X, T& value) = 0;
    virtual void Compute_Gradient(T h, MESH_NODE<T, dim>& X, MESH_NODE_ATTR<T, dim>& nodeAttr) = 0;
    virtual void Compute_Hessian(T h, bool projectSPD, MESH_NODE<T, dim>& X, std::vector<Eigen::Triplet<T>>& triplets) = 0;
};

}  // namespace JGSL
