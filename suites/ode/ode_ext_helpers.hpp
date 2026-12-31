// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helper definitions for the ode_ext suite.
#pragma once

// Mathematics-driven ODE/PDE tests beyond the standard suite scope:
// complex IVPs and complex linear systems, 3-variable systems, 4D-6D systems,
// 5th/6th-order equations, Sturm-Liouville BVPs, separation-of-variables PDEs
// and delay differential equations.
#include "ode_common.hpp"

#include <Eigen/Dense>
#include <boost/math/constants/constants.hpp>

using namespace odeh;
using ml::Cplx;
using ml::CMat;
using ml::CVec;
using ml::Mat;
using ml::Vec;

namespace {


std::string odex_num(double v) { return harness::num_str(v, 12); }


std::string odex_complex_expr(const Cplx& z) {
    double re = z.real(), im = z.imag();
    if (std::fabs(im) < 1e-15) return odex_num(re);
    std::string s = odex_num(re);
    s += (im >= 0 ? " + " : " - ");
    s += odex_num(std::fabs(im)) + "*i";
    return s;
}


template <typename M>
std::string odex_linear_field(const M& A, int row, int n) {
    std::string s;
    for (int j = 0; j < n; ++j) {
        double a = static_cast<double>(A(row, j));
        if (std::fabs(a) < 1e-15) continue;
        if (!s.empty()) s += (a >= 0 ? " + " : " - ");
        else if (a < 0) s += "-";
        double mag = std::fabs(a);
        if (std::fabs(mag - 1.0) > 1e-15) s += "(" + odex_num(mag) + ")*";
        s += "y" + std::to_string(j + 1);
    }
    if (s.empty()) s = "0";
    return s;
}


template <typename M>
std::string odex_complex_linear_field(const M& A, int row, int n) {
    std::string s;
    for (int j = 0; j < n; ++j) {
        Cplx a = A(row, j);
        if (std::abs(a) < 1e-15) continue;
        std::string term = "(" + odex_complex_expr(a) + ")*z" + std::to_string(j + 1);
        if (s.empty()) s = term;
        else s += " + " + term;
    }
    return s.empty() ? "0" : s;
}


harness::cjson odex_complex_scalar_fields(const std::string& f1,
                                          const std::string& z0, double t1) {
    harness::cjson fields = harness::cjson::object();
    fields["f1"] = f1;
    fields["z0"] = z0;
    fields["x0"] = 0.0;
    fields["xend"] = t1;
    fields["rtol"] = 1e-9;
    fields["atol"] = 1e-12;
    return fields;
}


template <typename M, typename V>
harness::cjson odex_system_fields(const M& A, const V& y0, double x0, double xend,
                                  double rtol = 1e-9, double atol = 1e-12) {
    const int n = static_cast<int>(A.rows());
    harness::cjson f = harness::cjson::object();
    f["x0"] = x0;
    f["xend"] = xend;
    f["rtol"] = rtol;
    f["atol"] = atol;
    for (int i = 0; i < n; ++i) {
        f["f" + std::to_string(i + 1)] = odex_linear_field(A, i, n);
        f["y" + std::to_string(i + 1) + "_0"] = harness::jsafe_num(static_cast<double>(y0(i)));
    }
    return f;
}


template <typename V>
harness::cjson odex_named_vector(const V& v, double t) {
    harness::cjson exp = harness::cjson::object();
    const std::string ts = fmt(t, 6);
    for (int i = 0; i < static_cast<int>(v.size()); ++i) {
        exp["y" + std::to_string(i + 1) + "(" + ts + ")"] =
            harness::jsafe_num(static_cast<double>(v(i)));
    }
    return exp;
}


harness::cjson odex_samples2(const std::vector<std::pair<double, double>>& pts,
                             const std::function<double(double, double)>& fn) {
    harness::cjson arr = harness::cjson::array();
    for (const auto& pt : pts) {
        harness::cjson s = harness::cjson::object();
        s["vars"] = harness::cjson::object({{"x", pt.first}, {"y", pt.second}});
        s["value"] = harness::jsafe_num(fn(pt.first, pt.second));
        arr.push_back(s);
    }
    return arr;
}


template <size_t N>
std::array<Cplx, N> rk4_complex(const CMat& A, const std::array<Cplx, N>& y0,
                                double t0, double t1, int steps) {
    auto sys = [&](const std::array<Cplx, N>& y, std::array<Cplx, N>& dy, double) {
        Eigen::Map<const CVec> v(y.data(), N);
        CVec out = A * v;
        for (size_t k = 0; k < N; ++k) dy[k] = out(static_cast<int>(k));
    };
    return rk4_integrate(sys, y0, t0, t1, steps);
}


template <size_t N>
std::array<double, N> rk4_real(const Mat& A, const std::array<double, N>& y0,
                               double t0, double t1, int steps) {
    auto sys = [&](const std::array<double, N>& y, std::array<double, N>& dy, double) {
        Eigen::Map<const Vec> v(y.data(), N);
        Vec out = A * v;
        for (size_t k = 0; k < N; ++k) dy[k] = out(static_cast<int>(k));
    };
    return rk4_integrate(sys, y0, t0, t1, steps);
}


template <size_t N>
double vec_abs_norm(const std::array<Cplx, N>& a, const std::array<Cplx, N>& b) {
    double s = 0;
    for (size_t k = 0; k < N; ++k) s += std::norm(a[k] - b[k]);
    return std::sqrt(s);
}

} // namespace

