#pragma once
// Quadratic Psi(a, b) shell energy for the incremental potential (see QUAD_PSI_CORE.h for the math).
// When switched on with Set_Quadratic_Psi, it REPLACES the membrane and the bending energies of the
// shell (INC_POTENTIAL.h skips them); everything else (inertia, gravity, contact, Dirichlet
// conditions) is unchanged. The rest shape must lie in the x-z plane: the material axes are x and z.

#include <FEM/Shell/QUAD_PSI_CORE.h>
#include <Math/UTILS.h>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <array>
#include <map>

namespace JGSL {

struct QUAD_PSI_STATE {
    bool on = false;
    QPSI::Params P;
    std::vector<std::array<int, 6>> idx;  // patch vertices: 3 own, then the 3 opposite ones
    std::vector<QPSI::PatchRef> ref;      // per triangle reference data
    pybind11::function* fn = nullptr;     // Python Psi model (see Set_Psi_Model); null: the quadratic Psi
};

inline QUAD_PSI_STATE& QuadPsiState() {
    static QUAD_PSI_STATE s;
    return s;
}

// X0: rest positions (in the x-z plane), Elem: triangles. Builds the neighbour patches.
// Only triangles triBegin .. triEnd-1 get the energy (triEnd < 0: up to the last one), so other
// shells in the scene (e.g. a fixed obstacle) are left alone; they must not share nodes with them.
template <class T, int dim>
void Build_Patches(MESH_NODE<T, dim>& X0, MESH_ELEM<dim - 1>& Elem, int triBegin, int triEnd)
{
    static_assert(dim == 3, "quadratic Psi is implemented for 3D shells");
    auto& S = QuadPsiState();
    S.idx.clear();
    S.ref.clear();

    auto tri = [&](int t) { return std::get<0>(Elem.Get_Unchecked(t)); };
    auto pos2 = [&](int v) {
        const VECTOR<T, dim>& x = std::get<0>(X0.Get_Unchecked(v));
        return Eigen::Vector2d(x[0], x[2]);  // reference coordinates: (x, z)
    };

    if (triEnd < 0 || triEnd > (int)Elem.size) triEnd = Elem.size;
    triBegin = std::max(0, triBegin);

    double maxY = 0;
    for (int t = triBegin; t < triEnd; ++t) {
        auto tv = tri(t);
        for (int k = 0; k < 3; ++k) maxY = std::max(maxY, std::abs((double)std::get<0>(X0.Get_Unchecked(tv[k]))[1]));
    }
    if (maxY > 1e-3) puts("Set_Quadratic_Psi: warning, the rest shape is not flat in the x-z plane");

    // edge -> the triangles sharing it, with the local index of their vertex opposite the edge
    std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> edgeTris;
    for (int t = triBegin; t < triEnd; ++t) {
        auto tv = tri(t);
        for (int k = 0; k < 3; ++k) {
            int a = tv[(k + 1) % 3], b = tv[(k + 2) % 3];
            edgeTris[{std::min(a, b), std::max(a, b)}].push_back({t, k});
        }
    }

    int nMissing = 0;
    for (int t = triBegin; t < triEnd; ++t) {
        auto tv = tri(t);
        std::array<int, 6> id = {tv[0], tv[1], tv[2], tv[0], tv[0], tv[0]};
        Eigen::Vector2d p[3] = {pos2(tv[0]), pos2(tv[1]), pos2(tv[2])};
        Eigen::Vector2d q[3] = {p[0], p[0], p[0]};
        bool hasOpp = true;
        for (int k = 0; k < 3; ++k) {
            int a = tv[(k + 1) % 3], b = tv[(k + 2) % 3];
            const auto& lst = edgeTris[{std::min(a, b), std::max(a, b)}];
            int apex = -1;
            for (auto& tk : lst)
                if (tk.first != t) apex = tri(tk.first)[tk.second];
            if (apex < 0) { hasOpp = false; }
            else { id[3 + k] = apex; q[k] = pos2(apex); }
        }
        if (!hasOpp) ++nMissing;
        S.idx.push_back(id);
        S.ref.push_back(QPSI::make_patch_ref(p, q, hasOpp));
    }
    S.on = true;
    printf("Shell Psi on: %d triangles (%d .. %d), %d without full neighbours (no bending energy there)\n",
        triEnd - triBegin, triBegin, triEnd - 1, nMissing);
}

template <class T, int dim>
void Set_Quadratic_Psi(MESH_NODE<T, dim>& X0, MESH_ELEM<dim - 1>& Elem,
    double Cxx, double Czz, double Cxz, double G,
    double Dxx, double Dzz, double Dxz, double Dtw,
    int triBegin = 0, int triEnd = -1)
{
    auto& S = QuadPsiState();
    S.P.Cxx = Cxx; S.P.Czz = Czz; S.P.Cxz = Cxz; S.P.G = G;
    S.P.Dxx = Dxx; S.P.Dzz = Dzz; S.P.Dxz = Dxz; S.P.Dtw = Dtw;
    S.fn = nullptr;
    Build_Patches<T, dim>(X0, Elem, triBegin, triEnd);
}

// Psi given by a Python callable: fn(Z, order) with Z an array (triangles, 6) of strain vectors
// z = (a_xx, a_xz, a_zz, b_xx, b_xz, b_zz), one row per triangle in the range, in order.
// It must return, per unit reference area:
//   order 0: psi (T,)    order 1: (psi, dpsi (T,6))    order 2: (psi, dpsi, d2psi (T,6,6))
template <class T, int dim>
void Set_Psi_Model(MESH_NODE<T, dim>& X0, MESH_ELEM<dim - 1>& Elem, pybind11::function fn,
    int triBegin = 0, int triEnd = -1)
{
    auto& S = QuadPsiState();
    S.fn = new pybind11::function(fn);  // deliberately never freed (avoids teardown-order crashes)
    Build_Patches<T, dim>(X0, Elem, triBegin, triEnd);
}

inline void Unset_Quadratic_Psi() { QuadPsiState().on = false; }

template <class T, int dim>
Eigen::Matrix<double, 3, QPSI::NV> Gather_Patch(const std::array<int, 6>& id, MESH_NODE<T, dim>& X) {
    Eigen::Matrix<double, 3, QPSI::NV> P;
    for (int k = 0; k < QPSI::NV; ++k) {
        const VECTOR<T, dim>& x = std::get<0>(X.Get_Unchecked(id[k]));
        P.col(k) << x[0], x[1], x[2];
    }
    return P;
}

namespace py = pybind11;
using PyArr = py::array_t<double, py::array::c_style | py::array::forcecast>;

// strain vectors of all triangles -> Python -> result object
template <class T, int dim>
py::object Call_Psi_Model(MESH_NODE<T, dim>& X, int order) {
    auto& S = QuadPsiState();
    const py::ssize_t nT = (py::ssize_t)S.idx.size();
    PyArr Z({nT, (py::ssize_t)6});
    auto zb = Z.mutable_unchecked<2>();
    for (py::ssize_t t = 0; t < nT; ++t) {
        Eigen::Matrix<double, 6, 1> z = QPSI::patch_strains_value(S.ref[t], Gather_Patch<T, dim>(S.idx[t], X));
        for (int k = 0; k < 6; ++k) zb(t, k) = z[k];
    }
    return (*S.fn)(Z, order);
}

template <class T, int dim>
void Compute_QuadPsi_Energy(T h, MESH_NODE<T, dim>& X, T& value) {
    TIMER_FLAG("Compute_QuadPsi_Energy");
    auto& S = QuadPsiState();
    if (S.fn) {
        PyArr psi = PyArr::ensure(Call_Psi_Model<T, dim>(X, 0));
        auto p = psi.unchecked<1>();
        double sum = 0;
        for (size_t t = 0; t < S.idx.size(); ++t) sum += S.ref[t].area * p((py::ssize_t)t);
        value += h * h * sum;
        return;
    }
    double sum = 0;
    for (size_t t = 0; t < S.idx.size(); ++t)
        sum += QPSI::patch_energy_value(S.P, S.ref[t], Gather_Patch<T, dim>(S.idx[t], X));
    value += h * h * sum;
}

template <class T, int dim>
void Compute_QuadPsi_Gradient(T h, MESH_NODE<T, dim>& X, MESH_NODE_ATTR<T, dim>& nodeAttr) {
    TIMER_FLAG("Compute_QuadPsi_Gradient");
    auto& S = QuadPsiState();
    if (S.fn) {  // chain rule: grad = A * sum_k dpsi/dz_k * dz_k/dq
        py::tuple res = Call_Psi_Model<T, dim>(X, 1).template cast<py::tuple>();
        PyArr dpsi = PyArr::ensure(res[1]);
        auto dp = dpsi.unchecked<2>();
        for (size_t t = 0; t < S.idx.size(); ++t) {
            auto z = QPSI::patch_strains_jet(S.ref[t], Gather_Patch<T, dim>(S.idx[t], X));
            Eigen::Matrix<double, QPSI::ND, 1> g = Eigen::Matrix<double, QPSI::ND, 1>::Zero();
            for (int k = 0; k < 6; ++k) g += dp((py::ssize_t)t, k) * z[k].g;
            g *= S.ref[t].area;
            int nv = S.ref[t].bend ? QPSI::NV : 3;
            for (int k = 0; k < nv; ++k) {
                VECTOR<T, dim>& gn = std::get<FIELDS<MESH_NODE_ATTR<T, dim>>::g>(nodeAttr.Get_Unchecked(S.idx[t][k]));
                for (int d = 0; d < 3; ++d) gn[d] += h * h * g[3 * k + d];
            }
        }
        return;
    }
    for (size_t t = 0; t < S.idx.size(); ++t) {
        QPSI::Jet J = QPSI::patch_energy_jet(S.P, S.ref[t], Gather_Patch<T, dim>(S.idx[t], X));
        int nv = S.ref[t].bend ? QPSI::NV : 3;
        for (int k = 0; k < nv; ++k) {
            VECTOR<T, dim>& g = std::get<FIELDS<MESH_NODE_ATTR<T, dim>>::g>(nodeAttr.Get_Unchecked(S.idx[t][k]));
            for (int d = 0; d < 3; ++d) g[d] += h * h * J.g[3 * k + d];
        }
    }
}

template <class T, int dim>
void Compute_QuadPsi_Hessian(T h, bool projectSPD, MESH_NODE<T, dim>& X, std::vector<Eigen::Triplet<T>>& triplets) {
    TIMER_FLAG("Compute_QuadPsi_Hessian");
    auto& S = QuadPsiState();
    PyArr dpsiA, d2psiA;
    if (S.fn) {  // one Python call for all triangles
        py::tuple res = Call_Psi_Model<T, dim>(X, 2).template cast<py::tuple>();
        dpsiA = PyArr::ensure(res[1]);
        d2psiA = PyArr::ensure(res[2]);
    }
    for (size_t t = 0; t < S.idx.size(); ++t) {
        Eigen::Matrix<double, QPSI::ND, QPSI::ND> H;
        if (S.fn) {
            // chain rule: H = A [ Jz^T psi'' Jz + sum_k psi'_k d2 z_k / dq2 ]
            auto dp = dpsiA.unchecked<2>();
            auto d2 = d2psiA.unchecked<3>();
            auto z = QPSI::patch_strains_jet(S.ref[t], Gather_Patch<T, dim>(S.idx[t], X));
            Eigen::Matrix<double, 6, QPSI::ND> Jz;
            Eigen::Matrix<double, 6, 6> P2;
            H.setZero();
            for (int k = 0; k < 6; ++k) {
                Jz.row(k) = z[k].g.transpose();
                for (int l = 0; l < 6; ++l) P2(k, l) = d2((py::ssize_t)t, k, l);
                H += dp((py::ssize_t)t, k) * z[k].H;
            }
            H += Jz.transpose() * P2 * Jz;
            H *= h * h * S.ref[t].area;
        } else {
            QPSI::Jet J = QPSI::patch_energy_jet(S.P, S.ref[t], Gather_Patch<T, dim>(S.idx[t], X));
            H = h * h * J.H;
        }
        if (projectSPD) makePD<double, QPSI::ND>(H);
        int nv = S.ref[t].bend ? QPSI::NV : 3;
        for (int i = 0; i < 3 * nv; ++i)
            for (int j = 0; j < 3 * nv; ++j)
                triplets.emplace_back(S.idx[t][i / 3] * dim + i % 3, S.idx[t][j / 3] * dim + j % 3, H(i, j));
    }
}

}  // namespace JGSL
