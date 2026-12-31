// SPDX-License-Identifier: GPL-3.0-or-later
// Numerical suite builders: differentiation, quadrature, optimization,
// conditioning/floating-point, and linear algebra categories.
#pragma once

#include "numerical_builders.hpp"

#include <string>
#include <utility>
#include <vector>

namespace numerical_suite {

// 11) numerical_differentiation_forward (50)
inline CaseData build_forward_diff(int i) {
    const int a = 1 + i % 10, b = i / 10;
    const std::string f = "sin(" + std::to_string(a) + "*x) + x^2";
    const std::string df = std::to_string(a) + "*cos(" + std::to_string(a) +
                           "*x) + 2*x";
    json params = {{"method", "forward"}, {"f", f}, {"df", df},
                   {"x", b}, {"h", 1e-6}};
    return make_case(kCapForwardDiff, "num.differentiation", params,
                     "forward difference of " + f + " at x=" + std::to_string(b) +
                         " with h=1e-6",
                     "independent forward-difference and analytic derivative oracle");
}

// 12) numerical_differentiation_central (40)
inline CaseData build_central_diff(int i) {
    const int a = 1 + i % 8, b = 1 + i / 8;
    const double x = b * 0.25;
    const std::string f = "exp(" + std::to_string(a) + "*x)*cos(x)";
    const std::string df = std::to_string(a) + "*exp(" + std::to_string(a) +
                           "*x)*cos(x) - exp(" + std::to_string(a) + "*x)*sin(x)";
    json params = {{"method", "central"}, {"f", f}, {"df", df},
                   {"x", x}, {"h", 1e-5}};
    return make_case(kCapCentralDiff, "num.differentiation", params,
                     "central difference of " + f + " at x=" + num(x, 4) +
                         " with h=1e-5",
                     "independent central-difference and analytic derivative oracle");
}

// 13) numerical_differentiation_richardson (40)
inline CaseData build_richardson(int i) {
    const int a = 1 + i % 8, p = 2 + i / 8;
    const int x = 2 + (i % 5);
    const std::string f = "x^" + std::to_string(p) + " + " + std::to_string(a) + "*ln(x)";
    const std::string df = std::to_string(p) + "*x^" + std::to_string(p - 1) +
                           " + " + std::to_string(a) + "/x";
    json params = {{"method", "richardson"}, {"f", f}, {"df", df},
                   {"x", x}, {"h", 0.1}, {"levels", 4}};
    return make_case(kCapRichardson, "num.differentiation", params,
                     "Richardson extrapolation of " + f + " at x=" + std::to_string(x) +
                         " with step ratio 2 and levels 4",
                     "independent Richardson extrapolation and analytic derivative oracle");
}

// 14) quadrature_gauss_legendre (50)
inline CaseData build_gauss_legendre(int i) {
    const int points = 2 + i % 4;
    const int degree = 1 + i / 4;
    const std::string f = "x^" + std::to_string(degree);
    json params = {{"method", "gauss_legendre"}, {"f", f}, {"points", points},
                   {"degree", degree}, {"a", 0}, {"b", 1}};
    return make_case(kCapGaussLegendre, "num.quadrature", params,
                     "Gauss-Legendre " + std::to_string(points) +
                         "-point quadrature of x^" + std::to_string(degree) + " on [0,1]",
                     "independent Gauss-Legendre rule and exact-power error oracle");
}

// 15) quadrature_gauss_kronrod (40)
inline CaseData build_gauss_kronrod(int i) {
    const int coef = 1 + i % 10, b = 1 + i / 10;
    const std::string f = "exp(-" + std::to_string(coef) + "*x^2)";
    json params = {{"method", "gauss_kronrod"}, {"f", f}, {"points", 15},
                   {"coef", coef}, {"a", 0}, {"b", b}};
    return make_case(kCapGaussKronrod, "num.quadrature", params,
                     "Gauss-Kronrod 15-point quadrature of " + f + " on [0," +
                         std::to_string(b) + "]",
                     "independent Gauss-Kronrod 15-point rule and erf oracle");
}

// 16) quadrature_romberg (30)
inline CaseData build_romberg(int i) {
    const int coef = 1 + i % 9, depth = 3 + i / 9;
    const std::string f = "sin(" + std::to_string(coef) + "*x)";
    json params = {{"method", "romberg"}, {"f", f}, {"coef", coef},
                   {"depth", depth}, {"a", 0}, {"b", kPi}};
    return make_case(kCapRomberg, "num.quadrature", params,
                     "Romberg integration of " + f + " on [0,pi] to depth " +
                         std::to_string(depth),
                     "independent Romberg table and analytic integral oracle");
}

// 17) quadrature_adaptive_simpson (30)
inline CaseData build_adaptive_simpson(int i) {
    const int coef = 1 + i % 5, b = 1 + i / 5;
    const std::string f = "1/(1 + " + std::to_string(coef) + "*x)";
    json params = {{"method", "adaptive_simpson"}, {"f", f}, {"coef", coef},
                   {"a", 0}, {"b", b}, {"tol", 1e-9}};
    return make_case(kCapAdaptiveSimpson, "num.quadrature", params,
                     "adaptive Simpson quadrature of " + f + " on [0," +
                         std::to_string(b) + "] tol 1e-9",
                     "independent adaptive Simpson and logarithmic antiderivative oracle");
}

// 18) linear_programming (30)
inline CaseData build_linear_programming(int i) {
    const int c1 = 1 + i % 7, c2 = 1 + (i / 7) % 5;
    const int a11 = 1 + i % 3, a12 = 1 + ((i / 3) % 4);
    const int b1 = 22 + i, b2 = 3 + (i % 6), b3 = 4 + (i % 7);
    const std::string f = std::to_string(c1) + "*x + " + std::to_string(c2) + "*y";
    json params = {{"method", "linear_programming"}, {"f", f},
                   {"c", {c1, c2}},
                   {"matrix", {{a11, a12}, {1, 0}, {0, 1}}},
                   {"rhs", {b1, b2, b3}}};
    return make_case(kCapLinProg, "num.optimization", params,
                     "maximize " + f + " subject to 2D constraints and x,y >= 0",
                     "independent 2D LP vertex enumeration oracle", 1e-6, 1e-6);
}

// 19) kkt_qp (35)
inline CaseData build_kkt_qp(int i) {
    int q11 = 2 + (i % 3), q22 = 2 + ((i / 3) % 3);
    const int q12 = (i % 2 == 0) ? 0 : 1;
    if (q11 * q22 - q12 * q12 <= 0) q22 += 2;
    const int c1 = -2 - (i % 8), c2 = -1 - ((i / 8) % 5);
    const int a11 = 1, a12 = 1 + (i % 3), b = 1 + (i % 9);
    const std::string f = "0.5*x^T*Q*x + c^T*x";
    json params = {{"method", "kkt_qp"}, {"f", f},
                   {"matrix", {{q11, q12}, {q12, q22}}},
                   {"c", {c1, c2}},
                   {"constraints", {{a11, a12}}},
                   {"rhs", {b}}};
    return make_case(kCapKktQp, "num.optimization", params,
                     "minimize 1/2 x^T [" + std::to_string(q11) + ", " +
                         std::to_string(q12) + "; " + std::to_string(q12) + ", " +
                         std::to_string(q22) + "] x + (" + std::to_string(c1) + ", " +
                         std::to_string(c2) + ").x subject to x + " +
                         std::to_string(a12) + "*y = " + std::to_string(b),
                     "independent KKT saddle-point linear system oracle");
}

// 20) convex_2d_minimization (35)
inline CaseData build_convex_2d(int i) {
    const int A = 1 + i, C = 1 + (i % 5);
    const int B = 0;
    const int D = -2 * A * (1 + (i % 7));
    const int E = -2 * C * (-1 + (i % 5));
    const int F = (i % 9) - 4;
    const std::string f = std::to_string(A) + "*x^2 + " + std::to_string(C) +
                          "*y^2 + (" + std::to_string(D) + ")*x + (" +
                          std::to_string(E) + ")*y + " + std::to_string(F);
    json params = {{"method", "convex_quadratic"}, {"task", "convex_2d"},
                   {"f", f}, {"A", A}, {"B", B}, {"C", C}, {"D", D},
                   {"E", E}, {"F", F}};
    return make_case(kCapConvex2d, "num.optimization", params,
                     "minimize " + f + " over R^2",
                     "independent convex quadratic stationarity oracle");
}

// 21) gradient_newton_minimization (40)
inline CaseData build_gradient_newton(int i) {
    const int A = 1 + (i % 4), B = 1 + (i / 4) % 3, C = 1 + (i % 3);
    const int D = 1 + (i % 6), E = -1 - (i % 5), F = i;
    const int qa = A, qb = C, qc = B, qd = 2 * A * D, qe = -2 * B * E;
    const int qf = A * D * D + B * E * E + F;
    const std::string f = std::to_string(A) + "*(x + " + std::to_string(D) +
                          ")^2 + " + std::to_string(B) + "*(y - (" +
                          std::to_string(E) + "))^2 + " + std::to_string(C) +
                          "*x*y + " + std::to_string(F);
    json params = {{"method", "convex_quadratic"}, {"task", "gradient_newton"},
                   {"f", f}, {"A", qa}, {"B", qb}, {"C", qc}, {"D", qd},
                   {"E", qe}, {"F", qf}};
    return make_case(kCapGradientNewton, "num.optimization", params,
                     "Newton/gradient minimization of " + f,
                     "independent convex quadratic Hessian stationarity oracle");
}

// 22) floating_point_conditioning (50)
inline CaseData build_conditioning(int i) {
    const int a = 1 + i % 10;
    const int x0 = i / 10;
    const double x = 1.0 + 0.5 * x0;
    const std::string f = "log(x + " + std::to_string(a) + ")";
    json params = {{"method", "condition_number"}, {"f", f}, {"coef", a},
                   {"x", x}};
    return make_case(kCapConditioning, "num.conditioning", params,
                     "relative condition number of f(x)=" + f + " at x=" + num(x, 4),
                     "independent relative condition-number oracle", 1e-8, 1e-8);
}

// 23) floating_point_cancellation (50)
inline CaseData build_cancellation(int i) {
    const int a = 1 + i % 25, k = 1 + i / 25;
    const int exponent = k + 2;
    const double x = std::pow(10.0, -static_cast<double>(exponent));
    const std::string f = "sqrt(" + std::to_string(a * a) + " + x) - " +
                          std::to_string(a);
    json params = {{"method", "cancellation"}, {"f", f}, {"coef", a},
                   {"perturbation_exponent", exponent}, {"x", x}};
    return make_case(kCapCancellation, "num.conditioning", params,
                     "catastrophic cancellation in " + f + " near x=1e-" +
                         std::to_string(exponent),
                     "independent rationalized stable-evaluation oracle", 1e-8, 1e-8);
}

// 24) floating_point_backward_error (50)
inline CaseData build_backward_error(int i) {
    const int n = 2 + i % 9, shift = 1 + i / 9;
    const int diagonal = 2 * shift + 3;
    std::vector<double> rhs(static_cast<size_t>(n), 1.0);
    const std::string f = "tridiagonal matrix diag " + std::to_string(diagonal) +
                          ", off-diag -1";
    json params = {{"method", "backward_error"}, {"f", f},
                   {"matrix_family", "tridiagonal"}, {"n", n},
                   {"diagonal", diagonal}, {"off_diagonal", -1},
                   {"rhs", rhs}};
    return make_case(kCapBackwardError, "num.conditioning", params,
                     "backward error of LU solve for " + f + " of order " +
                         std::to_string(n),
                     "independent tridiagonal solve and sup-norm backward-error oracle",
                     1e-9, 1e-9);
}

// 25) numerical_linear_solve (20)
inline CaseData build_linear_solve(int i) {
    const int a = 2 + i, b = 1 + i % 3, c = 1 + (i % 4);
    int d = 3 + i % 5;
    if (a * d - b * c == 0) d += 1;
    const int r1 = (i % 7) - 3, r2 = (i % 5) - 2;
    json params = {{"method", "solve"}, {"matrix", {{a, b}, {c, d}}},
                   {"rhs", {r1, r2}}, {"n", 2}};
    return make_case(kCapLinSolve, "num.linear_algebra", params,
                     "numeric solve [" + std::to_string(a) + ", " + std::to_string(b) +
                         "; " + std::to_string(c) + ", " + std::to_string(d) +
                         "] x = (" + std::to_string(r1) + ", " + std::to_string(r2) + ")",
                     "independent 2x2 linear solve and residual oracle", 1e-8, 1e-8);
}

// 26) numerical_linear_inverse (20)
inline CaseData build_linear_inverse(int i) {
    const int a = 3 + i, b = 1 + i % 2, c = 1 + (i % 3);
    int d = 4 + i % 4;
    if (a * d - b * c == 0) d += 2;
    json params = {{"method", "inverse"}, {"matrix", {{a, b}, {c, d}}},
                   {"n", 2}};
    return make_case(kCapLinInverse, "num.linear_algebra", params,
                     "numeric inverse of [" + std::to_string(a) + ", " +
                         std::to_string(b) + "; " + std::to_string(c) + ", " +
                         std::to_string(d) + "]",
                     "independent 2x2 adjugate inverse and residual oracle", 1e-8, 1e-8);
}

// 27) numerical_linear_lu (20)
inline CaseData build_linear_lu(int i) {
    const int a = 3 + i, b = 1 + i % 3, c = 1 + (i % 4);
    int d = 5 + i % 4;
    if (a * d - b * c == 0) d += 2;
    json params = {{"method", "lu"}, {"matrix", {{a, b}, {c, d}}},
                   {"n", 2}};
    return make_case(kCapLinLu, "num.linear_algebra", params,
                     "numeric LU factorization of [" + std::to_string(a) + ", " +
                         std::to_string(b) + "; " + std::to_string(c) + ", " +
                         std::to_string(d) + "]",
                     "independent partial-pivoting Doolittle LU oracle", 1e-8, 1e-8);
}

// 28) numerical_linear_qr (15)
inline CaseData build_linear_qr(int i) {
    const int a = 2 + i, b = i % 4, c = 1 + i % 5, d = 2 + (i % 4);
    const int r3 = 1 + i % 3;
    json params = {{"method", "qr"},
                   {"matrix", {{a, b}, {c, d}, {1, r3}}}, {"n", 2}};
    return make_case(kCapLinQr, "num.linear_algebra", params,
                     "numeric QR factorization of 3x2 [" + std::to_string(a) + ", " +
                         std::to_string(b) + "; " + std::to_string(c) + ", " +
                         std::to_string(d) + "; 1, " + std::to_string(r3) + "]",
                     "independent modified Gram-Schmidt QR with positive R diagonal oracle",
                     1e-8, 1e-8);
}

// 29) numerical_linear_cholesky (15)
inline CaseData build_linear_cholesky(int i) {
    const int p = 1 + i % 4, q = 1 + (i / 4) % 3, r = 2 + i;
    const int a = p * p + r + 1, b = p * q, d = q * q + r + 2;
    json params = {{"method", "cholesky"}, {"matrix", {{a, b}, {b, d}}},
                   {"n", 2}};
    return make_case(kCapLinCholesky, "num.linear_algebra", params,
                     "numeric Cholesky factorization of [" + std::to_string(a) +
                         ", " + std::to_string(b) + "; " + std::to_string(b) + ", " +
                         std::to_string(d) + "]",
                     "independent SPD Cholesky factor oracle", 1e-8, 1e-8);
}

// 30) numerical_linear_eigen (15)
inline CaseData build_linear_eigen(int i) {
    const int a = 3 + i, d = 2 + (i % 5), b = 1 + i % 3;
    json params = {{"method", "eigen"}, {"matrix", {{a, b}, {b, d}}},
                   {"n", 2}, {"task", "symmetric_2x2"}};
    return make_case(kCapLinEigen, "num.linear_algebra", params,
                     "numeric symmetric eigenpairs of [" + std::to_string(a) + ", " +
                         std::to_string(b) + "; " + std::to_string(b) + ", " +
                         std::to_string(d) + "]",
                     "independent 2x2 symmetric eigenpair oracle", 1e-7, 1e-7);
}

// 31) numerical_linear_svd (10)
inline CaseData build_linear_svd(int i) {
    const int a = 2 + i, b = 1 + i % 4, c = 1 + (i % 3);
    int d = 3 + i % 4;
    if (std::llabs(a * d - b * c) < 1) d += 2;
    json params = {{"method", "svd"}, {"matrix", {{a, b}, {c, d}}},
                   {"n", 2}, {"task", "2x2"}};
    return make_case(kCapLinSvd, "num.linear_algebra", params,
                     "numeric SVD of [" + std::to_string(a) + ", " + std::to_string(b) +
                         "; " + std::to_string(c) + ", " + std::to_string(d) + "]",
                     "independent 2x2 singular-value spectrum oracle", 1e-6, 1e-6);
}

// 32) numerical_linear_least_squares (15)
inline CaseData build_linear_least_squares(int i) {
    const int x1 = -20 + i, x2 = x1 + 1, x3 = x1 + 3;
    const int y1 = (i % 9) - 4, y2 = (i % 7) - 3, y3 = (i % 5) - 2;
    json params = {{"method", "least_squares"},
                   {"matrix", {{1, x1}, {1, x2}, {1, x3}}},
                   {"rhs", {y1, y2, y3}}, {"n", 2}, {"task", "linear_fit"}};
    return make_case(kCapLinLeastSquares, "num.linear_algebra", params,
                     "numeric least squares [" + std::to_string(1) + ", " +
                         std::to_string(x1) + "; 1, " + std::to_string(x2) + "; 1, " +
                         std::to_string(x3) + "] x ~ (" + std::to_string(y1) + ", " +
                         std::to_string(y2) + ", " + std::to_string(y3) + ")",
                     "independent normal-equations 2x2 least-squares oracle", 1e-5, 1e-5);
}

} // namespace numerical_suite
