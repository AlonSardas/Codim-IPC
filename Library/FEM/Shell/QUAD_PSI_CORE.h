#pragma once
// Quadratic energy density Psi(a, b) on a triangle patch: membrane in the first fundamental form
// a, bending in the second fundamental form b, both in the cloth's material axes (u, v) = (x, z).
// Gradient and Hessian are exact, by forward-mode second-order differentiation ("jets").
// This file depends on Eigen only, so it can be tested on its own.
//
//   Psi = Psi_s(E) + Psi_b(b),   E = (a - I) / 2
//   Psi_s = 1/2 [ Cxx Exx^2 + Czz Ezz^2 + 2 Cxz Exx Ezz + 4 G Exz^2 ]      (per reference area)
//   Psi_b = 1/2 [ Dxx bxx^2 + Dzz bzz^2 + 2 Dxz bxx bzz + 4 Dtw bxz^2 ]    (per reference area)
//
// a is the metric of the deformation gradient F = [x1-x0, x2-x0] * Dm^-1 (Dm: reference edges).
// b comes from a quadratic height field fitted over the triangle and its three neighbours:
// the heights of the three opposite vertices above the plane of the triangle, in reference
// coordinates, give b = W d (W precomputed from the reference mesh).
#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <map>
#include <vector>

namespace QPSI {

constexpr int NV = 6;       // patch vertices: 3 own + 3 opposite
constexpr int ND = 3 * NV;  // patch degrees of freedom

// ---------------------------------------------------------------- jets (value, gradient, Hessian)
struct Jet {
    double v = 0;
    Eigen::Matrix<double, ND, 1> g = Eigen::Matrix<double, ND, 1>::Zero();
    Eigen::Matrix<double, ND, ND> H = Eigen::Matrix<double, ND, ND>::Zero();
    Jet() {}
    Jet(double c) : v(c) {}
};
inline Jet operator+(const Jet& a, const Jet& b) { Jet r; r.v = a.v + b.v; r.g = a.g + b.g; r.H = a.H + b.H; return r; }
inline Jet operator-(const Jet& a, const Jet& b) { Jet r; r.v = a.v - b.v; r.g = a.g - b.g; r.H = a.H - b.H; return r; }
inline Jet operator-(const Jet& a) { Jet r; r.v = -a.v; r.g = -a.g; r.H = -a.H; return r; }
inline Jet operator*(const Jet& a, const Jet& b) {
    Jet r;
    r.v = a.v * b.v;
    r.g = a.g * b.v + b.g * a.v;
    r.H = a.H * b.v + b.H * a.v + a.g * b.g.transpose() + b.g * a.g.transpose();
    return r;
}
inline Jet operator*(double c, const Jet& a) { Jet r; r.v = c * a.v; r.g = c * a.g; r.H = c * a.H; return r; }
inline Jet operator*(const Jet& a, double c) { return c * a; }
inline Jet operator+(const Jet& a, double c) { Jet r = a; r.v += c; return r; }
inline Jet operator-(const Jet& a, double c) { Jet r = a; r.v -= c; return r; }
// chain rule for a scalar function f with derivatives f1 = f', f2 = f'' at a.v
inline Jet chain(const Jet& a, double f, double f1, double f2) {
    Jet r;
    r.v = f;
    r.g = f1 * a.g;
    r.H = f1 * a.H + f2 * (a.g * a.g.transpose());
    return r;
}
inline Jet inv(const Jet& a) { double x = a.v; return chain(a, 1 / x, -1 / (x * x), 2 / (x * x * x)); }
inline Jet operator/(const Jet& a, const Jet& b) { return a * inv(b); }
inline Jet qsqrt(const Jet& a) { double s = std::sqrt(a.v); return chain(a, s, 0.5 / s, -0.25 / (s * a.v)); }
inline double qsqrt(double a) { return std::sqrt(a); }

// ---------------------------------------------------------------- small 3-vectors of scalars S
template <class S> struct V3 { S c[3]; };
template <class S> V3<S> sub(const V3<S>& a, const V3<S>& b) { return {{a.c[0] - b.c[0], a.c[1] - b.c[1], a.c[2] - b.c[2]}}; }
template <class S> V3<S> scale(const V3<S>& a, const S& s) { return {{a.c[0] * s, a.c[1] * s, a.c[2] * s}}; }
template <class S> V3<S> add(const V3<S>& a, const V3<S>& b) { return {{a.c[0] + b.c[0], a.c[1] + b.c[1], a.c[2] + b.c[2]}}; }
template <class S> S dot(const V3<S>& a, const V3<S>& b) { return a.c[0] * b.c[0] + a.c[1] * b.c[1] + a.c[2] * b.c[2]; }
template <class S> V3<S> cross(const V3<S>& a, const V3<S>& b) {
    return {{a.c[1] * b.c[2] - a.c[2] * b.c[1], a.c[2] * b.c[0] - a.c[0] * b.c[2], a.c[0] * b.c[1] - a.c[1] * b.c[0]}};
}

// ---------------------------------------------------------------- material and reference data
struct Params {
    double Cxx = 0, Czz = 0, Cxz = 0, G = 0;      // membrane stiffness [N/m]
    double Dxx = 0, Dzz = 0, Dxz = 0, Dtw = 0;    // bending stiffness [N m]
};

// Isotropic plate: membrane Y = E t, bending D = E t^3 / (12 (1 - nu^2)).
// full_bending = true : D_xx = D_zz = D, D_xz = nu D, D_tw = (1 - nu) D / 2   (standard material)
// full_bending = false: only D_xx = D_zz = D; cross and twist terms are zero  (what cylinders measure)
inline Params isotropic_params(double E_membrane, double E_bending, double nu, double t, bool full_bending) {
    Params p;
    double Y = E_membrane * t;
    p.Cxx = p.Czz = Y / (1 - nu * nu);
    p.Cxz = nu * Y / (1 - nu * nu);
    p.G = Y / (2 * (1 + nu));
    double D = E_bending * t * t * t / (12 * (1 - nu * nu));
    p.Dxx = p.Dzz = D;
    p.Dxz = full_bending ? nu * D : 0;
    p.Dtw = full_bending ? (1 - nu) * D / 2 : 0;
    return p;
}

struct PatchRef {
    Eigen::Matrix2d DmInv = Eigen::Matrix2d::Identity();  // inverse of reference edge matrix [X1-X0, X2-X0] in (x, z)
    double area = 0;                                      // reference area
    Eigen::Matrix3d W = Eigen::Matrix3d::Zero();          // opposite-vertex heights -> (bxx, bxz, bzz)
    bool bend = false;                                    // false: a neighbour is missing, no bending energy
};

// Reference data of one patch from reference (x, z) coordinates of own vertices p[0..2] and
// opposite vertices q[0..2] (q[k] across the edge opposite own vertex k). hasOpp: all three exist.
inline PatchRef make_patch_ref(const Eigen::Vector2d p[3], const Eigen::Vector2d q[3], bool hasOpp) {
    PatchRef R;
    Eigen::Matrix2d Dm;
    Dm.col(0) = p[1] - p[0];
    Dm.col(1) = p[2] - p[0];
    R.area = 0.5 * std::abs(Dm.determinant());
    R.DmInv = Dm.inverse();
    R.bend = hasOpp;
    if (hasOpp) {
        // height field h(u,v) = c0 + c1 u + c2 v + 1/2 buu u^2 + buv u v + 1/2 bvv v^2, with
        // coordinates relative to own vertex 0; zero at own vertices, d_k at opposite vertex k
        Eigen::Matrix<double, 6, 6> M;
        auto row = [&](int i, const Eigen::Vector2d& x) {
            Eigen::Vector2d r = x - p[0];
            M.row(i) << 1, r[0], r[1], 0.5 * r[0] * r[0], r[0] * r[1], 0.5 * r[1] * r[1];
        };
        for (int k = 0; k < 3; ++k) { row(k, p[k]); row(3 + k, q[k]); }
        Eigen::Matrix<double, 6, 6> Minv = M.inverse();
        R.W = Minv.block<3, 3>(3, 3);  // rows (buu, buv, bvv), columns = opposite heights
    }
    return R;
}

// ---------------------------------------------------------------- the patch energy
// x[0..2]: current positions of the own vertices; x[3..5]: opposite vertices (unused if !R.bend).
// S = double (energy only) or Jet (energy, gradient, Hessian).
template <class S>
S patch_energy(const Params& P, const PatchRef& R, const std::array<V3<S>, NV>& x) {
    // --- membrane: metric a of the deformation gradient, strain E = (a - I) / 2
    V3<S> e1 = sub(x[1], x[0]), e2 = sub(x[2], x[0]);
    V3<S> fu = add(scale(e1, S(R.DmInv(0, 0))), scale(e2, S(R.DmInv(1, 0))));
    V3<S> fv = add(scale(e1, S(R.DmInv(0, 1))), scale(e2, S(R.DmInv(1, 1))));
    S Exx = (dot(fu, fu) - 1.0) * 0.5;
    S Ezz = (dot(fv, fv) - 1.0) * 0.5;
    S Exz = dot(fu, fv) * 0.5;
    S psi = (Exx * Exx * P.Cxx + Ezz * Ezz * P.Czz + Exx * Ezz * (2 * P.Cxz) + Exz * Exz * (4 * P.G)) * 0.5;

    // --- bending: second fundamental form from the heights of the opposite vertices
    if (R.bend) {
        V3<S> nn = cross(e1, e2);
        S len = qsqrt(dot(nn, nn));
        S inv_len = S(1.0) / len;
        V3<S> n = scale(nn, inv_len);
        S d[3];
        for (int k = 0; k < 3; ++k) d[k] = dot(sub(x[3 + k], x[0]), n);
        S b[3];  // bxx, bxz, bzz
        for (int i = 0; i < 3; ++i) b[i] = d[0] * R.W(i, 0) + d[1] * R.W(i, 1) + d[2] * R.W(i, 2);
        psi = psi + (b[0] * b[0] * P.Dxx + b[2] * b[2] * P.Dzz + b[0] * b[2] * (2 * P.Dxz) + b[1] * b[1] * (4 * P.Dtw)) * 0.5;
    }
    return psi * R.area;
}

// ---------------------------------------------------------------- strain vector (for external Psi)
// z = (a_xx, a_xz, a_zz, b_xx, b_xz, b_zz): metric of the deformation gradient and second fundamental
// form, in the material axes (a = I and b = 0 for the flat rest shape). b is zero where the patch has
// no full set of neighbours.
template <class S>
std::array<S, 6> patch_strains(const PatchRef& R, const std::array<V3<S>, NV>& x) {
    V3<S> e1 = sub(x[1], x[0]), e2 = sub(x[2], x[0]);
    V3<S> fu = add(scale(e1, S(R.DmInv(0, 0))), scale(e2, S(R.DmInv(1, 0))));
    V3<S> fv = add(scale(e1, S(R.DmInv(0, 1))), scale(e2, S(R.DmInv(1, 1))));
    std::array<S, 6> z;
    z[0] = dot(fu, fu);
    z[1] = dot(fu, fv);
    z[2] = dot(fv, fv);
    if (R.bend) {
        V3<S> nn = cross(e1, e2);
        S len = qsqrt(dot(nn, nn));
        V3<S> n = scale(nn, S(1.0) / len);
        S d[3];
        for (int k = 0; k < 3; ++k) d[k] = dot(sub(x[3 + k], x[0]), n);
        for (int i = 0; i < 3; ++i) z[3 + i] = d[0] * R.W(i, 0) + d[1] * R.W(i, 1) + d[2] * R.W(i, 2);
    } else {
        z[3] = z[4] = z[5] = S(0.0);
    }
    return z;
}

inline Eigen::Matrix<double, 6, 1> patch_strains_value(const PatchRef& R, const Eigen::Matrix<double, 3, NV>& X) {
    std::array<V3<double>, NV> x;
    for (int k = 0; k < NV; ++k) x[k] = {{X(0, k), X(1, k), X(2, k)}};
    auto z = patch_strains<double>(R, x);
    Eigen::Matrix<double, 6, 1> r;
    for (int i = 0; i < 6; ++i) r[i] = z[i];
    return r;
}

inline std::array<Jet, 6> patch_strains_jet(const PatchRef& R, const Eigen::Matrix<double, 3, NV>& X) {
    std::array<V3<Jet>, NV> x;
    for (int k = 0; k < NV; ++k)
        for (int d = 0; d < 3; ++d) {
            x[k].c[d].v = X(d, k);
            x[k].c[d].g[3 * k + d] = 1.0;
        }
    return patch_strains<Jet>(R, x);
}

// plain-double convenience: energy of a patch given as 6 positions
inline double patch_energy_value(const Params& P, const PatchRef& R, const Eigen::Matrix<double, 3, NV>& X) {
    std::array<V3<double>, NV> x;
    for (int k = 0; k < NV; ++k) x[k] = {{X(0, k), X(1, k), X(2, k)}};
    return patch_energy<double>(P, R, x);
}

// energy, gradient (ND) and Hessian (ND x ND) of a patch
inline Jet patch_energy_jet(const Params& P, const PatchRef& R, const Eigen::Matrix<double, 3, NV>& X) {
    std::array<V3<Jet>, NV> x;
    for (int k = 0; k < NV; ++k)
        for (int d = 0; d < 3; ++d) {
            x[k].c[d].v = X(d, k);
            x[k].c[d].g[3 * k + d] = 1.0;  // seed: d x_{k,d} / d dof_{3k+d} = 1
        }
    return patch_energy<Jet>(P, R, x);
}

}  // namespace QPSI
