// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helper definitions for the linear_algebra_ext suite.
#pragma once

// Mathematics-driven linear algebra tests that go beyond the built-in kernel:
// complex systems, complex decompositions, matrix functions, Sylvester/Lyapunov
// equations, sparse/iterative solvers, tensor identities and defective matrices.
#include "la_common.hpp"

#include <Eigen/Sparse>
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <type_traits>

using namespace la;

namespace {


using harness::cjson;


// ---------------------------------------------------------------------------
// Clean formatting and local oracle helpers for live-core contracts
// ---------------------------------------------------------------------------
std::string laext_num(double x) {
    if (std::abs(x) < 1e-13) x = 0.0;
    std::ostringstream os;
    os << std::setprecision(15) << x;
    std::string s = os.str();
    if (s == "-0") s = "0";
    return s;
}


std::string laext_fmtz(const Cplx& z) {
    double a = z.real(), b = z.imag();
    if (std::abs(a) < 1e-13) a = 0.0;
    if (std::abs(b) < 1e-13) b = 0.0;
    if (b == 0.0) return laext_num(a);
    if (a == 0.0) {
        if (b == 1.0) return "i";
        if (b == -1.0) return "-i";
        return laext_num(b) + "*i";
    }
    if (b > 0.0) return laext_num(a) + "+" + laext_num(b) + "*i";
    return laext_num(a) + laext_num(b) + "*i";
}


std::string laext_cmat_csv(const CMat& A) {
    std::ostringstream os;
    for (int r = 0; r < A.rows(); ++r) {
        if (r) os << "; ";
        for (int c = 0; c < A.cols(); ++c) {
            if (c) os << ", ";
            os << laext_fmtz(A(r, c));
        }
    }
    return os.str();
}


std::string laext_cvec_csv(const CVec& v) {
    std::ostringstream os;
    for (int r = 0; r < v.size(); ++r) {
        if (r) os << ", ";
        os << laext_fmtz(v(r));
    }
    return os.str();
}


std::string laext_rmat_csv(const Mat& A) {
    std::ostringstream os;
    for (int r = 0; r < A.rows(); ++r) {
        if (r) os << "; ";
        for (int c = 0; c < A.cols(); ++c) {
            if (c) os << ", ";
            os << laext_num(A(r, c));
        }
    }
    return os.str();
}


std::string laext_rvec_csv(const Vec& v) {
    std::ostringstream os;
    for (int r = 0; r < v.size(); ++r) {
        if (r) os << ", ";
        os << laext_num(v(r));
    }
    return os.str();
}


std::string laext_sparse_real_rows(int n) {
    std::ostringstream os;
    bool first = true;
    auto row = [&](int r, int c, double v) {
        if (!first) os << "\n";
        first = false;
        os << r << " " << c << " " << laext_num(v);
    };
    for (int r = 0; r < n; ++r) {
        row(r + 1, r + 1, 4.0);
        if (r + 1 < n) {
            row(r + 1, r + 2, -1.0);
            row(r + 2, r + 1, -1.0);
        }
    }
    return os.str();
}


std::string laext_sparse_complex_rows(int n, int mod3) {
    std::ostringstream os;
    bool first = true;
    auto row = [&](int r, int c, const Cplx& v) {
        if (!first) os << "\n";
        first = false;
        os << r << " " << c << " " << laext_fmtz(v);
    };
    const double diag = 4.0 + 0.1 * (mod3 % 3);
    for (int r = 0; r < n; ++r) {
        row(r + 1, r + 1, Cplx(diag, 0.0));
        if (r + 1 < n) {
            row(r + 1, r + 2, Cplx(-1.0, 0.25));
            row(r + 2, r + 1, Cplx(-1.0, -0.25));
        }
    }
    return os.str();
}


template <typename Derived>
cjson laext_pairvec_json(const Eigen::MatrixBase<Derived>& v) {
    cjson a = cjson::array();
    for (int i = 0; i < v.size(); ++i) {
        cjson cell = cjson::array();
        if constexpr (std::is_same<typename Derived::Scalar, Cplx>::value) {
            Cplx z = v(i);
            cell.push_back(harness::jsafe_num(z.real()));
            cell.push_back(harness::jsafe_num(z.imag()));
        } else {
            cell.push_back(harness::jsafe_num(static_cast<double>(v(i))));
            cell.push_back(0.0);
        }
        a.push_back(cell);
    }
    return a;
}

} // namespace

