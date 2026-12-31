// SPDX-License-Identifier: GPL-3.0-or-later
// Numerical suite builders: root finding and interpolation categories.
#pragma once

#include "numerical_deps.hpp"

#include <string>
#include <utility>
#include <vector>

namespace numerical_suite {

using numerical::json;
using numerical::kPi;

constexpr const char* kCapBisection = "NUM.RootFinding.Bisection";
constexpr const char* kCapNewton = "NUM.RootFinding.Newton";
constexpr const char* kCapSecant = "NUM.RootFinding.Secant";
constexpr const char* kCapBrent = "NUM.RootFinding.Brent";
constexpr const char* kCapMultiRoot = "NUM.RootFinding.MultiRoot";
constexpr const char* kCapLagrange = "NUM.Interpolation.Lagrange";
constexpr const char* kCapDividedDiff = "NUM.Interpolation.DividedDifferences";
constexpr const char* kCapChebyshev = "NUM.Interpolation.Chebyshev";
constexpr const char* kCapRunge = "NUM.Interpolation.Runge";
constexpr const char* kCapSpline = "NUM.Interpolation.Spline";
constexpr const char* kCapForwardDiff = "NUM.Differentiation.Forward";
constexpr const char* kCapCentralDiff = "NUM.Differentiation.Central";
constexpr const char* kCapRichardson = "NUM.Differentiation.Richardson";
constexpr const char* kCapGaussLegendre = "NUM.Quadrature.GaussLegendre";
constexpr const char* kCapGaussKronrod = "NUM.Quadrature.GaussKronrod";
constexpr const char* kCapRomberg = "NUM.Quadrature.Romberg";
constexpr const char* kCapAdaptiveSimpson = "NUM.Quadrature.AdaptiveSimpson";
constexpr const char* kCapLinProg = "NUM.Optimization.LinearProgramming";
constexpr const char* kCapKktQp = "NUM.Optimization.KktQp";
constexpr const char* kCapConvex2d = "NUM.Optimization.Convex2D";
constexpr const char* kCapGradientNewton = "NUM.Optimization.GradientNewton";
constexpr const char* kCapConditioning = "NUM.Conditioning.FloatingPoint";
constexpr const char* kCapCancellation = "NUM.Conditioning.Cancellation";
constexpr const char* kCapBackwardError = "NUM.Conditioning.BackwardError";
constexpr const char* kCapLinSolve = "NUM.LinearAlgebra.Solve";
constexpr const char* kCapLinInverse = "NUM.LinearAlgebra.Inverse";
constexpr const char* kCapLinLu = "NUM.LinearAlgebra.LU";
constexpr const char* kCapLinQr = "NUM.LinearAlgebra.QR";
constexpr const char* kCapLinCholesky = "NUM.LinearAlgebra.Cholesky";
constexpr const char* kCapLinEigen = "NUM.LinearAlgebra.Eigen";
constexpr const char* kCapLinSvd = "NUM.LinearAlgebra.SVD";
constexpr const char* kCapLinLeastSquares = "NUM.LinearAlgebra.LeastSquares";

struct CaseData {
    std::string capability;
    std::string operation;
    json params;
    json expected;
    std::string input;
    std::string validation_method;
    double abs_tol = 1e-6;
    double rel_tol = 1e-6;
};

inline std::string num(double v, int prec = 12) { return numerical::num_text(v, prec); }

inline std::string fnum(double v, int prec = 12) {
    // Integer-like values keep expression strings compact and exact.
    if (std::fabs(v - std::round(v)) < 1e-12) {
        return std::to_string(static_cast<long long>(std::llround(v)));
    }
    return num(v, prec);
}

inline CaseData make_case(const std::string& capability, const std::string& operation,
                          const json& params, const std::string& input,
                          const std::string& validation_method,
                          double abs_tol = 1e-6, double rel_tol = 1e-6) {
    json expected = numerical::expected_fields(operation, params);
    return CaseData{capability, operation, params, expected, input, validation_method,
                    abs_tol, rel_tol};
}

// 1) rootfinding_bisection (100)
inline CaseData build_bisection(int i) {
    const int k = 1 + i % 17, m = 1 + i;
    const std::string f = "x^3 - " + std::to_string(k) + "*x - " + std::to_string(m);
    json params = {{"method", "bisection"}, {"f", f}, {"a", 1}, {"b", 10},
                   {"tol", 1e-8}, {"max_iter", 200}};
    return make_case(kCapBisection, "num.root_finding", params,
                     "bisection root of " + f + " = 0 on [1,10], tol 1e-8",
                     "independent bracketed bisection and residual oracle");
}

// 2) rootfinding_newton (100)
inline CaseData build_newton(int i) {
    const int k = 2 + i;
    const double x0 = 1.0 + (i % 5) * 0.25;
    const std::string f = "x^2 - " + std::to_string(k);
    json params = {{"method", "newton"}, {"f", f}, {"df", "2*x"}, {"x0", x0},
                   {"tol", 1e-12}, {"max_iter", 100}};
    return make_case(kCapNewton, "num.root_finding", params,
                     "Newton root of " + f + " from x0=" + num(x0, 4),
                     "independent Newton iteration and residual oracle");
}

// 3) rootfinding_secant (100)
inline CaseData build_secant(int i) {
    const int c = 1 + i;
    const std::string f = "cos(x) - " + std::to_string(c) + "/100";
    json params = {{"method", "secant"}, {"f", f}, {"x0", 0}, {"x1", 1},
                   {"tol", 1e-10}, {"max_iter", 100}};
    return make_case(kCapSecant, "num.root_finding", params,
                     "secant root of " + f + " = 0 from x0=0, x1=1, tol 1e-10",
                     "independent secant iteration and residual oracle");
}

// 4) rootfinding_brent (50)
inline CaseData build_brent(int i) {
    const int k = 2 * i + 1;
    const std::string f = "x^3 - " + std::to_string(k);
    json params = {{"method", "brent"}, {"f", f}, {"a", 0}, {"b", 10},
                   {"tol", 1e-12}, {"max_iter", 200}};
    return make_case(kCapBrent, "num.root_finding", params,
                     "Brent root of " + f + " = 0 on [0,10], tol 1e-12",
                     "independent bracketed root refinement oracle");
}

// 5) rootfinding_multiroot (50)
inline CaseData build_multiroot(int i) {
    const int r1 = (i % 10) - 5;
    const int r2 = 6 + ((i / 10) % 5);
    const int r3 = 12 + (i / 50);
    const std::string f = "(x - " + std::to_string(r1) + ")*(x - " +
                          std::to_string(r2) + ")*(x - " + std::to_string(r3) + ")";
    json params = {{"method", "multiroot"}, {"f", f}, {"a", -10}, {"b", 20},
                   {"tol", 1e-10}};
    return make_case(kCapMultiRoot, "num.root_finding", params,
                     "all real roots of " + f + " = 0 on [-10,20]",
                     "independent sign-change scan and bisection root oracle");
}

// 6) interpolation_lagrange (80)
inline CaseData build_lagrange(int i) {
    const int a = 1 + i % 10, b = i / 10;
    const std::string f = "x^3 + " + std::to_string(a) + "*x + " + std::to_string(b);
    const double x = 0.5 + 0.1 * (i % 3);
    json params = {{"method", "lagrange"}, {"f", f}, {"nodes", {0, 1, 2}},
                   {"x", x}};
    return make_case(kCapLagrange, "num.interpolation", params,
                     "Lagrange interpolation of " + f + " at nodes 0,1,2 queried at x=" + num(x),
                     "independent divided-difference and Lagrange polynomial oracle");
}

// 7) interpolation_newton_divided_differences (80)
inline CaseData build_divided_differences(int i) {
    const int m = 2 + i % 8, k = 10 + i / 8;
    const double x = 0.5 + 0.25 * (i % 3);
    json params = {{"method", "divided_differences"}, {"nodes", {0, 1, m}},
                   {"values", {1, 4, k}}, {"x", x}};
    return make_case(kCapDividedDiff, "num.interpolation", params,
                     "Newton divided differences for nodes 0,1," + std::to_string(m) +
                         " with values 1,4," + std::to_string(k) +
                         " queried at x=" + num(x),
                     "independent divided-difference table and Newton evaluation oracle");
}

// 8) interpolation_chebyshev_nodes (80)
inline CaseData build_chebyshev(int i) {
    const int degree = 3 + i % 5;
    const int a = 1 + i / 5;
    const std::string f = "exp(" + std::to_string(a) + "*x)";
    const double x = 0.37 - 0.1 * (i % 4);
    json params = {{"method", "chebyshev"}, {"f", f}, {"degree", degree},
                   {"x", x}};
    return make_case(kCapChebyshev, "num.interpolation", params,
                     "Chebyshev interpolation of " + f + " on [-1,1] degree " +
                         std::to_string(degree),
                     "independent Chebyshev-node interpolation and error oracle");
}

// 9) interpolation_runge (80)
inline CaseData build_runge(int i) {
    const int n = 4 + i % 10;
    const int a = 1 + i / 10;
    const std::string f = "1/(1 + " + std::to_string(a) + "*x^2)";
    const double x = 0.55 + 0.1 * (i % 4);
    json params = {{"method", "runge"}, {"f", f}, {"n", n}, {"x", x}};
    return make_case(kCapRunge, "num.interpolation", params,
                     "Runge interpolation of " + f + " on [-1,1] with " +
                         std::to_string(n) + " equidistant nodes",
                     "independent equidistant interpolation and error oracle", 1e-5, 1e-5);
}

// 10) interpolation_splines (80)
inline CaseData build_spline(int i) {
    const int m = 1 + i / 10, k = i % 10;
    const double x = 0.25 + 0.25 * (i % 3);
    json params = {{"method", "spline"}, {"nodes", {0, 1, m + 1, m + 2}},
                   {"values", {0, k, 1, 0}}, {"x", x}};
    return make_case(kCapSpline, "num.interpolation", params,
                     "natural cubic spline through (0,0),(1," + std::to_string(k) +
                         "),(" + std::to_string(m + 1) + ",1),(" +
                         std::to_string(m + 2) + ",0)",
                     "independent natural cubic spline tridiagonal solve oracle");
}

} // namespace numerical_suite
