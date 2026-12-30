// SPDX-License-Identifier: GPL-3.0-or-later
// Lightweight shared math helpers. Domain-specific third-party dependencies
// (Eigen modules, Boost.Math, Boost.Odeint, Boost.Geometry, GMP/MPFR, GSL)
// live in algebra_deps.hpp, ode_deps.hpp, geo_deps.hpp and la_deps.hpp.
#pragma once

#include "framework.hpp"
#include "contract_util.hpp"

#include <Eigen/Core>

#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace ml {

using Real = long double;
using D = double;
using Cplx = std::complex<double>;
using Vec = Eigen::VectorXd;
using Mat = Eigen::MatrixXd;
using CVec = Eigen::VectorXcd;
using CMat = Eigen::MatrixXcd;
using iVec = Eigen::VectorXi;
using iMat = Eigen::MatrixXi;

inline int& alg_counter() {
    static int c = 0;
    return c;
}

inline double poly_eval_real(const std::vector<double>& coeff_asc, double x) {
    double r = 0;
    for (size_t i = coeff_asc.size(); i-- > 0;) r = r * x + coeff_asc[i];
    return r;
}

inline std::vector<double> poly_mul_real(const std::vector<double>& a, const std::vector<double>& b) {
    std::vector<double> c(a.size() + b.size() - 1, 0.0);
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) c[i + j] += a[i] * b[j];
    return c;
}

inline std::vector<Cplx> poly_mul_complex(const std::vector<Cplx>& a, const std::vector<Cplx>& b) {
    std::vector<Cplx> c(a.size() + b.size() - 1, Cplx(0, 0));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) c[i + j] += a[i] * b[j];
    return c;
}

inline Cplx poly_eval_complex(const std::vector<Cplx>& coeff_asc, Cplx z) {
    Cplx r(0, 0);
    for (size_t i = coeff_asc.size(); i-- > 0;) r = r * z + coeff_asc[i];
    return r;
}

inline double poly_eval(const std::vector<double>& coeff_asc, double x) {
    return poly_eval_real(coeff_asc, x);
}

inline std::string mat_str(const Mat& A) {
    std::ostringstream os;
    os << std::setprecision(8);
    for (int i = 0; i < A.rows(); ++i) {
        if (i) os << "; ";
        for (int j = 0; j < A.cols(); ++j) {
            if (j) os << " ";
            os << A(i, j);
        }
    }
    return os.str();
}

inline double mat_diff_norm(const Mat& A, const Mat& B) {
    if (A.rows() != B.rows() || A.cols() != B.cols()) throw harness::ValidationError("matrix dimension mismatch");
    return (A - B).cwiseAbs().maxCoeff();
}

inline void check_mat_close(const Mat& A, const Mat& B, double tol, const std::string& msg) {
    double err = mat_diff_norm(A, B);
    if (!(err <= tol)) {
        std::ostringstream os;
        os << msg << " max elementwise error " << std::setprecision(4) << err << " > tol " << tol;
        throw harness::ValidationError(os.str());
    }
}

inline void check_mat_relative(const Mat& A, const Mat& B, double rtol, double atol, const std::string& msg) {
    double scale = std::max(1.0, std::max(A.norm(), B.norm()));
    double err = (A - B).norm();
    if (!(err <= std::max(atol, rtol * scale))) {
        std::ostringstream os;
        os << msg << " error " << err << " scale " << scale << " rtol " << rtol;
        throw harness::ValidationError(os.str());
    }
}

inline double cmat_diff_norm(const CMat& A, const CMat& B) {
    if (A.rows() != B.rows() || A.cols() != B.cols())
        throw harness::ValidationError("complex matrix dimension mismatch");
    return (A - B).cwiseAbs().maxCoeff();
}

inline void check_cmat_close(const CMat& A, const CMat& B, double tol, const std::string& msg) {
    double err = cmat_diff_norm(A, B);
    if (!(err <= tol)) {
        std::ostringstream os;
        os << msg << " complex max elementwise error " << std::setprecision(4) << err
           << " > tol " << tol;
        throw harness::ValidationError(os.str());
    }
}

inline void check_transpose_orthonormal(const CMat& Q, double tol, const std::string& msg) {
    CMat I = CMat::Identity(Q.rows(), Q.rows());
    double err = (Q * Q.adjoint() - I).norm();
    if (!(err <= tol)) throw harness::ValidationError(msg + ": non-orthonormal columns, err=" + std::to_string(err));
}

inline Mat random_mat(harness::Rng& rng, int r, int c, double lo = -3.0, double hi = 3.0) {
    Mat A(r, c);
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < c; ++j) A(i, j) = std::round(rng.uniform_real(lo, hi));
    return A;
}

inline Mat random_int_mat(harness::Rng& rng, int r, int c, int lo = -4, int hi = 4) {
    Mat A(r, c);
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < c; ++j) A(i, j) = rng.uniform_int(lo, hi);
    return A;
}

inline CMat random_complex_mat(harness::Rng& rng, int r, int c, double lo = -2.0, double hi = 2.0) {
    CMat A(r, c);
    for (int i = 0; i < r; ++i)
        for (int j = 0; j < c; ++j)
            A(i, j) = Cplx(std::round(rng.uniform_real(lo, hi)), std::round(rng.uniform_real(lo, hi)));
    return A;
}

inline Vec random_vec(harness::Rng& rng, int n, double lo = -3.0, double hi = 3.0) {
    Vec v(n);
    for (int i = 0; i < n; ++i) v(i) = std::round(rng.uniform_real(lo, hi));
    return v;
}

template <typename T>
inline void require(bool cond, const std::string& msg) {
    if (!cond) throw harness::ValidationError(msg);
}

} // namespace ml
