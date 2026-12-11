#pragma once
// Per-triangle strains of a shell mesh, from libshell (https://github.com/evouga/libshell).
//
// For one triangle ("face") and its three neighbours (the patch of 6 vertices: the face's own 3 vertices,
// then the vertex of each neighbour opposite to the shared edge) this returns
//     z = (a_xx, a_xy, a_yy, b_xx, b_xy, b_yy)
// the first (a) and second (b) fundamental forms in the orthonormal coordinates (x, y) of the face's reference frame
// (a = I and b = its own second form at the reference mesh), together with dz/dq (6 x 18) and d2z/dq2 (6 matrices 18 x 18), where q are
// the 18 patch coordinates. Nothing is computed here by hand: libshell gives the forms and their analytic
// derivatives in the face's barycentric basis (edges q1 - q0, q2 - q0), and this file only changes basis.
//   first form:  LibShell::firstFundamentalForm          (src/GeometryDerivatives.h)
//   second form: LibShell::MidedgeAverageFormulation     (normal = mean of the neighbouring face normals;
//                                                         no extra degrees of freedom)
// A neighbour that does not exist (free edge) contributes zero to the second form (libshell's convention);
// its columns of J and H are zero.
#include <Eigen/Dense>
#include <array>
#include <vector>

#include "GeometryDerivatives.h"
#include "MeshConnectivity.h"
#include "MidedgeAverageFormulation.h"

namespace SHELLGEOM {

constexpr int ND = 18;  // patch degrees of freedom: 6 vertices x 3

struct Strains {
    Eigen::Matrix<double, 6, 1> z = Eigen::Matrix<double, 6, 1>::Zero();
    Eigen::Matrix<double, 6, ND> J = Eigen::Matrix<double, 6, ND>::Zero();             // dz/dq        (order >= 1)
    std::array<Eigen::Matrix<double, ND, ND>, 6> H;                                    // d2 z_k/dq2   (order == 2)
};

// Z = P^T A P for a symmetric 2x2 form A: Z_kl = sum_ij P(i,k) A(i,j) P(j,l). Returns the map from the 4 entries of
// A (row-major: 00, 01, 10, 11) to the 3 independent entries of Z (00, 01, 11).
inline Eigen::Matrix<double, 3, 4> basis_change(const Eigen::Matrix2d& P) {
    Eigen::Matrix<double, 3, 4> T;
    const int kk[3] = {0, 0, 1}, ll[3] = {0, 1, 1};
    for (int r = 0; r < 3; ++r)
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) T(r, 2 * i + j) = P(i, kk[r]) * P(j, ll[r]);
    return T;
}

// face: index in `mesh`. P = inverse of the reference edge matrix [p1 - p0, p2 - p0] of the face, with p the
// reference coordinates in the orthonormal reference plane. order: 0 = z, 1 = z and J, 2 = z, J and H.
inline Strains patch_strains(const LibShell::MeshConnectivity& mesh, const Eigen::MatrixXd& curPos, int face,
                             const Eigen::Matrix2d& P, int order) {
    Strains S;
    Eigen::Matrix<double, 4, 9> dG;
    std::vector<Eigen::Matrix<double, 9, 9>> hG;
    Eigen::Matrix2d G = LibShell::firstFundamentalForm(mesh, curPos, face, order >= 1 ? &dG : nullptr,
                                                       order >= 2 ? &hG : nullptr);

    Eigen::VectorXd noExtraDOFs(0);
    Eigen::Matrix<double, 4, ND> dB;
    std::vector<Eigen::Matrix<double, ND, ND>> hB;
    Eigen::Matrix2d B = LibShell::MidedgeAverageFormulation::secondFundamentalForm(
        mesh, curPos, noExtraDOFs, face, order >= 1 ? &dB : nullptr, order >= 2 ? &hB : nullptr);

    const Eigen::Matrix<double, 3, 4> T = basis_change(P);
    Eigen::Matrix<double, 4, 1> g, b;
    g << G(0, 0), G(0, 1), G(1, 0), G(1, 1);
    b << B(0, 0), B(0, 1), B(1, 0), B(1, 1);
    S.z.head<3>() = T * g;
    S.z.tail<3>() = T * b;

    if (order >= 1) {
        Eigen::Matrix<double, 4, ND> dGfull = Eigen::Matrix<double, 4, ND>::Zero();
        dGfull.leftCols<9>() = dG;  // the first form depends on the face's own 3 vertices only
        S.J.topRows<3>() = T * dGfull;
        S.J.bottomRows<3>() = T * dB;
    }
    if (order >= 2) {
        for (int k = 0; k < 6; ++k) S.H[k].setZero();
        for (int k = 0; k < 3; ++k)
            for (int e = 0; e < 4; ++e) {
                S.H[k].topLeftCorner<9, 9>() += T(k, e) * hG[e];
                S.H[3 + k] += T(k, e) * hB[e];
            }
    }
    return S;
}

}  // namespace SHELLGEOM
