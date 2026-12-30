// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "la_deps.hpp"

namespace la {

using ml::Mat;
using ml::Vec;
using ml::CMat;
using ml::CVec;
using ml::Cplx;
using ml::mpfr100;
using harness::Outcome;
using harness::Rng;
using harness::ValidationError;
using harness::check_close;
using harness::check_rel;
using harness::check_true;
using harness::fmt;
using harness::rng_for;
using ml::check_mat_close;
using ml::check_mat_relative;
using ml::check_cmat_close;

inline int& la_id_counter() {
    static int c = 0;
    return c;
}

struct Adder {
    int offset;
    int counter = 0;
    explicit Adder(int off) : offset(off) { (void)offset; }
    void add(const std::string& cat, const std::string& diff,
             const std::string& desc, const std::string& input,
             const std::string& expected, const std::string& val,
             std::function<Outcome()> fn,
             std::function<harness::ProblemContract()> contract_fn = {}) {
        if (harness::in_lazy_materialize()) {
            harness::emit_materialized(harness::TestCase{
                std::string(), "linear_algebra", cat, diff, desc, input, expected, val, std::move(fn), 0,
                std::move(contract_fn)});
            return;
        }
        ++counter;
        int n = ++la_id_counter();
        std::ostringstream os;
        os << "LA-" << std::setw(4) << std::setfill('0') << n;
        harness::Registrar reg(harness::TestCase{
            os.str(), "linear_algebra", cat, diff, desc, input, expected, val, std::move(fn), 0,
            std::move(contract_fn)});
    }
};

inline Mat rand_invertible(Rng& rng, int n, int lo = -3, int hi = 3) {
    for (int attempt = 0; attempt < 200; ++attempt) {
        Mat A = ml::random_int_mat(rng, n, n, lo, hi);
        if (A.fullPivLu().rank() == n && std::fabs(A.determinant()) > 0.5) return A;
    }
    return Mat::Identity(n, n) * 2.0;
}

inline Mat rand_full_rank(Rng& rng, int r, int c, int lo = -3, int hi = 3) {
    for (int attempt = 0; attempt < 200; ++attempt) {
        Mat A = ml::random_int_mat(rng, r, c, lo, hi);
        if (A.fullPivLu().rank() == std::min(r, c)) return A;
    }
    Mat A = Mat::Zero(r, c);
    for (int i = 0; i < std::min(r, c); ++i) A(i, i) = 1.0 + i;
    return A;
}

inline Mat rand_spd(Rng& rng, int n) {
    Mat M = ml::random_int_mat(rng, n, n, -2, 2);
    return M.transpose() * M + Mat::Identity(n, n) * (1.0 + (n % 3));
}

inline Mat rand_orthogonal(Rng& rng, int n) {
    if (n <= 0) return Mat();
    auto normal01 = [&rng]() {
        double u1 = static_cast<double>(rng.uniform_real(0.0L, 1.0L));
        double u2 = static_cast<double>(rng.uniform_real(0.0L, 1.0L));
        if (u1 <= 0.0) u1 = 1e-15;
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * 3.14159265358979323846 * u2);
    };
    Mat G(n, n);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i)
            G(i, j) = normal01();
    Eigen::HouseholderQR<Mat> qr(G);
    Mat Q = qr.householderQ() * Mat::Identity(n, n);
    Mat R = qr.matrixQR().triangularView<Eigen::Upper>();
    for (int i = 0; i < n; ++i)
        if (R(i, i) < 0.0) Q.col(i) = -Q.col(i);
    return Q;
}

inline CMat rand_hermitian(Rng& rng, int n) {
    CMat M = ml::random_complex_mat(rng, n, n, -2, 2);
    CMat H = M + M.adjoint();
    return H;
}

inline CVec rand_complex_vec(Rng& rng, int n, int lo = -2, int hi = 2) {
    CVec v(n);
    for (int i = 0; i < n; ++i)
        v(i) = Cplx(std::round(rng.uniform_real(lo, hi)), std::round(rng.uniform_real(lo, hi)));
    return v;
}

inline CMat rand_unitary(Rng& rng, int n) {
    CMat G = ml::random_complex_mat(rng, n, n, -2, 2);
    if (G.norm() < 1e-9) G = CMat::Identity(n, n);
    Eigen::HouseholderQR<CMat> qr(G);
    CMat Q = qr.householderQ();
    return Q;
}

inline CMat rand_hermitian_pd(Rng& rng, int n) {
    CMat M = ml::random_complex_mat(rng, n, n, -2, 2);
    CMat H = M.adjoint() * M + CMat::Identity(n, n) * (1.0 + 0.5 * (n % 3));
    return H;
}

inline CMat rand_complex_invertible(Rng& rng, int n, double max_cond = 300.0) {
    for (int attempt = 0; attempt < 100; ++attempt) {
        CMat A = ml::random_complex_mat(rng, n, n, -2, 2);
        Eigen::JacobiSVD<CMat> svd(A);
        auto s = svd.singularValues();
        if (s.size() == n && s(n - 1) > 1e-6 && s(0) / s(n - 1) < max_cond &&
            std::abs(A.determinant()) > 0.1)
            return A;
    }
    CMat U = rand_unitary(rng, n), V = rand_unitary(rng, n);
    CVec d(n);
    for (int i = 0; i < n; ++i) d(i) = Cplx(1.5 + 0.3 * i, 0.2 * (i % 3));
    CMat A = U * d.asDiagonal() * V.adjoint();
    return A;
}

} // namespace la
