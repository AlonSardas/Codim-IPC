#pragma once
// Shell energy density Psi given by a Python function. Per triangle: E = A * Psi(z), with
// z = (a_xx, a_xy, a_yy, b_xx, b_xy, b_yy) the fundamental forms in the triangle's reference frame, which comes from
// the reference mesh X0 (a = I there, b = the second form of X0). The rest state is whatever Psi says, so X0 itself
// is strained unless Psi's rest forms are I and b(X0).
// z, dz/dq, d2z/dq2 come from SHELL_GEOMETRY.h; Python gives dPsi/dz and d2Psi/dz2.
// The caller holds the returned state and passes it explicitly into Compute_IncPotential* (replaces both the
// built-in membrane and bending energies there); passing a null state means this energy is off.

#include <FEM/DATA_TYPE.h>
#include <FEM/Shell/SHELL_GEOMETRY.h>
#include <Math/UTILS.h>
#include <Utils/PROFILER.h>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <array>
#include <memory>
#include <vector>

namespace JGSL {

namespace py = pybind11;
using PyArr = py::array_t<double, py::array::c_style | py::array::forcecast>;

struct CUSTOM_SHELL_ENERGY_STATE {
    py::function* fn = nullptr;                          // the Python Psi model
    std::unique_ptr<LibShell::MeshConnectivity> mesh;    // the triangles of the range (global vertex indices)
    std::vector<Eigen::Matrix2d> P;                      // per triangle: inverse of the reference edge matrix
    std::vector<double> area;                            // per triangle: reference area
    std::vector<std::array<int, 6>> idx;                 // patch vertices: 3 own, then 3 opposite (-1: no neighbour)
    Eigen::MatrixXd pos;                                 // current node positions (buffer for libshell)
};

// X0: reference mesh (any surface; it only fixes the coordinates and areas), Elem: triangles. Only triangles triBegin .. triEnd-1 get the energy
// (triEnd < 0: up to the last one), so other shells in the scene (e.g. an obstacle) are left alone; they must
// not share nodes with them. Psi: Python callable fn(Z, order) with Z of shape (triangles, 6), one row per
// triangle of the range, in order; it must return, per unit reference area:
//   order 0: psi (T,)    order 1: (psi, dpsi (T,6))    order 2: (psi, dpsi, d2psi (T,6,6))
// Returns the state object: the caller (the Python driver) holds it and passes it into every
// Advance_One_Step_* call that should use it, instead of it living in hidden global state.
template <class T, int dim>
std::shared_ptr<CUSTOM_SHELL_ENERGY_STATE> Set_Custom_Shell_Energy(MESH_NODE<T, dim>& X0, MESH_ELEM<dim - 1>& Elem, py::function fn, int triBegin = 0, int triEnd = -1)
{
    static_assert(dim == 3, "the shell Psi is implemented for 3D shells");
    auto Sp = std::make_shared<CUSTOM_SHELL_ENERGY_STATE>();
    auto& S = *Sp;
    S.fn = new py::function(fn);  // deliberately never freed (avoids teardown-order crashes)

    if (triEnd < 0 || triEnd > (int)Elem.size) triEnd = Elem.size;
    triBegin = std::max(0, triBegin);
    const int nT = triEnd - triBegin;

    Eigen::MatrixXi F(nT, 3);
    S.P.assign(nT, Eigen::Matrix2d::Identity());
    S.area.assign(nT, 0.0);
    for (int f = 0; f < nT; ++f) {
        auto tv = std::get<0>(Elem.Get_Unchecked(triBegin + f));
        Eigen::Vector3d x[3];
        for (int k = 0; k < 3; ++k) {
            F(f, k) = tv[k];
            const VECTOR<T, dim>& v = std::get<0>(X0.Get_Unchecked(tv[k]));
            x[k] = Eigen::Vector3d(v[0], v[1], v[2]);
        }
        // reference axes of the triangle: x = the world x axis projected on its plane (world y if that vanishes),
        // y = normal cross x. Sheets in any plane work; for one in the world x-z plane this is (x, +-z).
        Eigen::Vector3d n = (x[1] - x[0]).cross(x[2] - x[0]).normalized();
        Eigen::Vector3d ex = Eigen::Vector3d::UnitX() - Eigen::Vector3d::UnitX().dot(n) * n;
        if (ex.norm() < 1e-6) ex = Eigen::Vector3d::UnitY() - Eigen::Vector3d::UnitY().dot(n) * n;
        ex.normalize();
        Eigen::Vector3d ey = n.cross(ex);
        Eigen::Matrix2d Dm;  // columns: the reference edges in (x, y)
        for (int k = 0; k < 2; ++k) Dm.col(k) << (x[k + 1] - x[0]).dot(ex), (x[k + 1] - x[0]).dot(ey);
        S.P[f] = Dm.inverse();
        S.area[f] = 0.5 * std::abs(Dm.determinant());
    }

    S.mesh.reset(new LibShell::MeshConnectivity(F));
    S.idx.resize(nT);
    int nMissing = 0;
    for (int f = 0; f < nT; ++f) {
        bool missing = false;
        for (int k = 0; k < 3; ++k) {
            S.idx[f][k] = S.mesh->faceVertex(f, k);
            S.idx[f][3 + k] = S.mesh->vertexOppositeFaceEdge(f, k);
            if (S.idx[f][3 + k] < 0) missing = true;
        }
        if (missing) ++nMissing;
    }
    printf("Custom shell energy on: %d triangles (%d .. %d), %d with a free edge (libshell: no second-form contribution there)\n",
        nT, triBegin, triEnd - 1, nMissing);
    return Sp;
}

// strains of all triangles of the range at the current positions X
template <class T, int dim>
std::vector<SHELLGEOM::Strains> Eval_Strains(CUSTOM_SHELL_ENERGY_STATE& S, MESH_NODE<T, dim>& X, int order) {
    if (S.pos.rows() != (Eigen::Index)X.size) S.pos.resize(X.size, 3);
    for (int v = 0; v < (int)X.size; ++v) {
        const VECTOR<T, dim>& x = std::get<0>(X.Get_Unchecked(v));
        S.pos.row(v) << x[0], x[1], x[2];
    }
    std::vector<SHELLGEOM::Strains> out(S.idx.size());
    for (size_t f = 0; f < out.size(); ++f) out[f] = SHELLGEOM::patch_strains(*S.mesh, S.pos, (int)f, S.P[f], order);
    return out;
}

// the strain vectors of all triangles -> Python -> result object
inline py::object Call_Energy_Function(CUSTOM_SHELL_ENERGY_STATE& S, const std::vector<SHELLGEOM::Strains>& strains, int order) {
    PyArr Z({(py::ssize_t)strains.size(), (py::ssize_t)6});
    auto zb = Z.mutable_unchecked<2>();
    for (size_t t = 0; t < strains.size(); ++t)
        for (int k = 0; k < 6; ++k) zb((py::ssize_t)t, k) = strains[t].z[k];
    return (*S.fn)(Z, order);
}

template <class T, int dim>
void Compute_CustomShellEnergy_Energy(CUSTOM_SHELL_ENERGY_STATE& S, T h, MESH_NODE<T, dim>& X, T& value) {
    TIMER_FLAG("Compute_CustomShellEnergy_Energy");
    PyArr psi = PyArr::ensure(Call_Energy_Function(S, Eval_Strains<T, dim>(S, X, 0), 0));
    auto p = psi.unchecked<1>();
    double sum = 0;
    for (size_t t = 0; t < S.idx.size(); ++t) sum += S.area[t] * p((py::ssize_t)t);
    value += h * h * sum;
}

template <class T, int dim>
void Compute_CustomShellEnergy_Gradient(CUSTOM_SHELL_ENERGY_STATE& S, T h, MESH_NODE<T, dim>& X, MESH_NODE_ATTR<T, dim>& nodeAttr) {
    TIMER_FLAG("Compute_CustomShellEnergy_Gradient");
    auto strains = Eval_Strains<T, dim>(S, X, 1);
    py::tuple res = Call_Energy_Function(S, strains, 1).template cast<py::tuple>();
    PyArr dpsi = PyArr::ensure(res[1]);
    auto dp = dpsi.unchecked<2>();
    for (size_t t = 0; t < S.idx.size(); ++t) {
        Eigen::Matrix<double, 6, 1> d;
        for (int k = 0; k < 6; ++k) d[k] = dp((py::ssize_t)t, k);
        Eigen::Matrix<double, SHELLGEOM::ND, 1> g = S.area[t] * (strains[t].J.transpose() * d);
        for (int k = 0; k < 6; ++k) {
            if (S.idx[t][k] < 0) continue;  // no neighbour
            VECTOR<T, dim>& gn = std::get<FIELDS<MESH_NODE_ATTR<T, dim>>::g>(nodeAttr.Get_Unchecked(S.idx[t][k]));
            for (int c = 0; c < 3; ++c) gn[c] += h * h * g[3 * k + c];
        }
    }
}

template <class T, int dim>
void Compute_CustomShellEnergy_Hessian(CUSTOM_SHELL_ENERGY_STATE& S, T h, bool projectSPD, MESH_NODE<T, dim>& X, std::vector<Eigen::Triplet<T>>& triplets) {
    TIMER_FLAG("Compute_CustomShellEnergy_Hessian");
    auto strains = Eval_Strains<T, dim>(S, X, 2);
    py::tuple res = Call_Energy_Function(S, strains, 2).template cast<py::tuple>();  // one Python call for all triangles
    PyArr dpsiA = PyArr::ensure(res[1]), d2psiA = PyArr::ensure(res[2]);
    auto dp = dpsiA.unchecked<2>();
    auto d2 = d2psiA.unchecked<3>();
    for (size_t t = 0; t < S.idx.size(); ++t) {
        const SHELLGEOM::Strains& s = strains[t];
        Eigen::Matrix<double, SHELLGEOM::ND, SHELLGEOM::ND> H = Eigen::Matrix<double, SHELLGEOM::ND, SHELLGEOM::ND>::Zero();
        Eigen::Matrix<double, 6, 6> P2;
        for (int k = 0; k < 6; ++k) {
            H += dp((py::ssize_t)t, k) * s.H[k];
            for (int l = 0; l < 6; ++l) P2(k, l) = d2((py::ssize_t)t, k, l);
        }
        H += s.J.transpose() * P2 * s.J;
        H *= h * h * S.area[t];
        if (projectSPD) makePD<double, SHELLGEOM::ND>(H);
        for (int i = 0; i < 6; ++i) {
            if (S.idx[t][i] < 0) continue;
            for (int j = 0; j < 6; ++j) {
                if (S.idx[t][j] < 0) continue;
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b)
                        triplets.emplace_back(S.idx[t][i] * dim + a, S.idx[t][j] * dim + b, H(3 * i + a, 3 * j + b));
            }
        }
    }
}

}  // namespace JGSL
