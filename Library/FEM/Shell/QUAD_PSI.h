#pragma once
// Shell energy Psi(z) defined by a Python function, for the incremental potential.
//
//   per triangle:  E_t = A * Psi(z),   z = (a_xx, a_xy, a_yy, b_xx, b_xy, b_yy)
// the first and second fundamental forms in orthonormal reference coordinates (a = I, b = 0 at rest).
// The forms, and their derivatives dz/dq and d2z/dq2 with respect to the 18 coordinates q of the triangle's
// patch (the triangle and its three neighbours), come from libshell through SHELL_GEOMETRY.h. The Python
// function (Set_Psi_Model) gives Psi and its derivatives dPsi/dz, d2Psi/dz2; this file only applies the chain rule
//     gradient = A J^T dPsi,    Hessian = A [ J^T d2Psi J + sum_k dPsi_k d2 z_k/dq2 ]
// (then projects each 18 x 18 block to positive semi-definite) and adds the result to the solver.
// When switched on it REPLACES the membrane and bending energies of the shell (INC_POTENTIAL.h skips them);
// inertia, gravity, contact and Dirichlet conditions are unchanged. The rest shape must lie in the x-z plane.

#include <FEM/Shell/SHELL_GEOMETRY.h>
#include <Math/UTILS.h>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <array>
#include <memory>
#include <vector>

namespace JGSL {

namespace py = pybind11;
using PyArr = py::array_t<double, py::array::c_style | py::array::forcecast>;

struct QUAD_PSI_STATE {
    bool on = false;
    py::function* fn = nullptr;                          // the Python Psi model
    std::unique_ptr<LibShell::MeshConnectivity> mesh;    // the triangles of the range (global vertex indices)
    std::vector<Eigen::Matrix2d> P;                      // per triangle: inverse of the reference edge matrix
    std::vector<double> area;                            // per triangle: reference area
    std::vector<std::array<int, 6>> idx;                 // patch vertices: 3 own, then 3 opposite (-1: no neighbour)
    Eigen::MatrixXd pos;                                 // current node positions (buffer for libshell)
};

inline QUAD_PSI_STATE& QuadPsiState() {
    static QUAD_PSI_STATE s;
    return s;
}

// X0: rest positions (in the x-z plane), Elem: triangles. Only triangles triBegin .. triEnd-1 get the energy
// (triEnd < 0: up to the last one), so other shells in the scene (e.g. an obstacle) are left alone; they must
// not share nodes with them. Psi: Python callable fn(Z, order) with Z of shape (triangles, 6), one row per
// triangle of the range, in order; it must return, per unit reference area:
//   order 0: psi (T,)    order 1: (psi, dpsi (T,6))    order 2: (psi, dpsi, d2psi (T,6,6))
template <class T, int dim>
void Set_Psi_Model(MESH_NODE<T, dim>& X0, MESH_ELEM<dim - 1>& Elem, py::function fn, int triBegin = 0, int triEnd = -1)
{
    static_assert(dim == 3, "the shell Psi is implemented for 3D shells");
    auto& S = QuadPsiState();
    S.fn = new py::function(fn);  // deliberately never freed (avoids teardown-order crashes)

    if (triEnd < 0 || triEnd > (int)Elem.size) triEnd = Elem.size;
    triBegin = std::max(0, triBegin);
    const int nT = triEnd - triBegin;

    Eigen::MatrixXi F(nT, 3);
    S.P.assign(nT, Eigen::Matrix2d::Identity());
    S.area.assign(nT, 0.0);
    double maxY = 0;
    for (int f = 0; f < nT; ++f) {
        auto tv = std::get<0>(Elem.Get_Unchecked(triBegin + f));
        Eigen::Vector2d p[3];
        for (int k = 0; k < 3; ++k) {
            F(f, k) = tv[k];
            const VECTOR<T, dim>& x = std::get<0>(X0.Get_Unchecked(tv[k]));
            p[k] = Eigen::Vector2d(x[0], x[2]);  // reference coordinates: the world (x, z)
            maxY = std::max(maxY, std::abs((double)x[1]));
        }
        Eigen::Matrix2d Dm;
        Dm.col(0) = p[1] - p[0];
        Dm.col(1) = p[2] - p[0];
        S.P[f] = Dm.inverse();
        S.area[f] = 0.5 * std::abs(Dm.determinant());
    }
    if (maxY > 1e-3) puts("Set_Psi_Model: warning, the rest shape is not flat in the x-z plane");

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
    S.on = true;
    printf("Shell Psi on: %d triangles (%d .. %d), %d with a free edge (libshell: no second-form contribution there)\n",
        nT, triBegin, triEnd - 1, nMissing);
}

inline void Unset_Psi_Model() { QuadPsiState().on = false; }

// strains of all triangles of the range at the current positions X
template <class T, int dim>
std::vector<SHELLGEOM::Strains> Eval_Strains(MESH_NODE<T, dim>& X, int order) {
    auto& S = QuadPsiState();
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
inline py::object Call_Psi_Model(const std::vector<SHELLGEOM::Strains>& strains, int order) {
    PyArr Z({(py::ssize_t)strains.size(), (py::ssize_t)6});
    auto zb = Z.mutable_unchecked<2>();
    for (size_t t = 0; t < strains.size(); ++t)
        for (int k = 0; k < 6; ++k) zb((py::ssize_t)t, k) = strains[t].z[k];
    return (*QuadPsiState().fn)(Z, order);
}

template <class T, int dim>
void Compute_QuadPsi_Energy(T h, MESH_NODE<T, dim>& X, T& value) {
    TIMER_FLAG("Compute_QuadPsi_Energy");
    auto& S = QuadPsiState();
    PyArr psi = PyArr::ensure(Call_Psi_Model(Eval_Strains<T, dim>(X, 0), 0));
    auto p = psi.unchecked<1>();
    double sum = 0;
    for (size_t t = 0; t < S.idx.size(); ++t) sum += S.area[t] * p((py::ssize_t)t);
    value += h * h * sum;
}

template <class T, int dim>
void Compute_QuadPsi_Gradient(T h, MESH_NODE<T, dim>& X, MESH_NODE_ATTR<T, dim>& nodeAttr) {
    TIMER_FLAG("Compute_QuadPsi_Gradient");
    auto& S = QuadPsiState();
    auto strains = Eval_Strains<T, dim>(X, 1);
    py::tuple res = Call_Psi_Model(strains, 1).template cast<py::tuple>();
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
void Compute_QuadPsi_Hessian(T h, bool projectSPD, MESH_NODE<T, dim>& X, std::vector<Eigen::Triplet<T>>& triplets) {
    TIMER_FLAG("Compute_QuadPsi_Hessian");
    auto& S = QuadPsiState();
    auto strains = Eval_Strains<T, dim>(X, 2);
    py::tuple res = Call_Psi_Model(strains, 2).template cast<py::tuple>();  // one Python call for all triangles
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
