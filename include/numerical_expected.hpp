// SPDX-License-Identifier: GPL-3.0-or-later
// Independent reference-field computation for canonical numerical operations.
#pragma once

#include "numerical_common.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace numerical {

inline double pd(const json& p, const std::string& key, double fallback = 0.0) {
    if (!p.contains(key)) return fallback;
    if (p[key].is_number()) return p[key].get<double>();
    throw ValidationError("numerical param '" + key + "' must be numeric");
}

inline int pi(const json& p, const std::string& key, int fallback = 0) {
    if (!p.contains(key)) return fallback;
    if (p[key].is_number()) return static_cast<int>(std::llround(p[key].get<double>()));
    throw ValidationError("numerical param '" + key + "' must be numeric");
}

inline std::string ps(const json& p, const std::string& key,
                      const std::string& fallback = "") {
    if (!p.contains(key)) return fallback;
    if (p[key].is_string()) return p[key].get<std::string>();
    throw ValidationError("numerical param '" + key + "' must be a string");
}

inline Vector pv(const json& p, const std::string& key) {
    if (!p.contains(key) || !p[key].is_array())
        throw ValidationError("numerical param '" + key + "' must be an array");
    Vector out;
    for (const auto& item : p[key]) {
        if (!item.is_number())
            throw ValidationError("numerical param '" + key + "' must contain numbers");
        out.push_back(item.get<double>());
    }
    return out;
}

inline Matrix pm(const json& p, const std::string& key) {
    if (!p.contains(key) || !p[key].is_array())
        throw ValidationError("numerical param '" + key + "' must be a matrix");
    Matrix out;
    for (const auto& rowj : p[key]) {
        if (!rowj.is_array())
            throw ValidationError("numerical param '" + key + "' must be a matrix");
        Vector row;
        for (const auto& item : rowj) {
            if (!item.is_number())
                throw ValidationError("numerical param '" + key + "' must contain numbers");
            row.push_back(item.get<double>());
        }
        out.push_back(std::move(row));
    }
    return out;
}

inline json expected_fields(const std::string& operation, const json& params) {
    if (operation == "num.root_finding") {
        const std::string method = ps(params, "method");
        const NodePtr f = compile_expr(ps(params, "f"));
        auto fn = [&](double x) { return eval_node(f, x); };
        if (method == "bisection" || method == "brent") {
            const double a = pd(params, "a"), b = pd(params, "b");
            const double tol = pd(params, "tol", 1e-10);
            const int max_iter = pi(params, "max_iter", 200);
            const double root = bisection_root(fn, a, b, tol, max_iter);
            return {{"root", jnum(root, "root")},
                    {"residual", jnum(std::fabs(fn(root)), "residual")}};
        }
        if (method == "newton") {
            const NodePtr dfn = compile_expr(ps(params, "df"));
            const double root = newton_root(
                fn, [&](double x) { return eval_node(dfn, x); },
                pd(params, "x0"), pd(params, "tol", 1e-12), pi(params, "max_iter", 100));
            return {{"root", jnum(root, "root")},
                    {"residual", jnum(std::fabs(fn(root)), "residual")}};
        }
        if (method == "secant") {
            const double root = secant_root(
                fn, pd(params, "x0"), pd(params, "x1"),
                pd(params, "tol", 1e-10), pi(params, "max_iter", 100));
            return {{"root", jnum(root, "root")},
                    {"residual", jnum(std::fabs(fn(root)), "residual")}};
        }
        if (method == "multiroot") {
            const Vector roots = find_all_roots_scan(
                fn, pd(params, "a", -100.0), pd(params, "b", 100.0), 4000);
            json set = json::object();
            set["__set__"] = jvec(roots, "root_set");
            return {{"root_set", set}};
        }
        throw ValidationError("unsupported root-finding method: " + method);
    }

    if (operation == "num.interpolation") {
        const std::string method = ps(params, "method");
        if (method == "lagrange") {
            const NodePtr f = compile_expr(ps(params, "f"));
            const Vector nodes = pv(params, "nodes");
            Vector values;
            for (double x : nodes) values.push_back(eval_node(f, x));
            const double x = pd(params, "x");
            const Vector coeffs = interpolation_monomial_coefficients(nodes, values);
            const double value = lagrange_value(nodes, values, x);
            return {{"coefficients", jvec(coeffs, "coefficients")},
                    {"value", jnum(value, "value")}};
        }
        if (method == "divided_differences") {
            const Vector nodes = pv(params, "nodes");
            const Vector values = pv(params, "values");
            const Vector coeffs = newton_divided_differences(nodes, values);
            const double value =
                eval_newton_polynomial(nodes, coeffs, pd(params, "x"));
            return {{"coefficients", jvec(coeffs, "coefficients")},
                    {"value", jnum(value, "value")}};
        }
        if (method == "chebyshev") {
            const NodePtr f = compile_expr(ps(params, "f"));
            const Vector nodes = chebyshev_nodes(pi(params, "degree"));
            Vector values;
            for (double x : nodes) values.push_back(eval_node(f, x));
            const Vector coeffs = newton_divided_differences(nodes, values);
            const double x = pd(params, "x");
            const double value = eval_newton_polynomial(nodes, coeffs, x);
            const double err = std::fabs(value - eval_node(f, x));
            return {{"value", jnum(value, "value")}, {"error", jnum(err, "error")}};
        }
        if (method == "runge") {
            const NodePtr f = compile_expr(ps(params, "f"));
            const Vector nodes = equidistant_nodes(pi(params, "n"), -1.0, 1.0);
            Vector values;
            for (double x : nodes) values.push_back(eval_node(f, x));
            const Vector coeffs = newton_divided_differences(nodes, values);
            const double x = pd(params, "x");
            const double value = eval_newton_polynomial(nodes, coeffs, x);
            const double err = std::fabs(value - eval_node(f, x));
            return {{"value", jnum(value, "value")}, {"error", jnum(err, "error")}};
        }
        if (method == "spline") {
            const Vector nodes = pv(params, "nodes");
            const Vector values = pv(params, "values");
            const auto [value, deriv] =
                natural_cubic_spline(nodes, values, pd(params, "x"));
            return {{"value", jnum(value, "value")},
                    {"derivative", jnum(deriv, "derivative")}};
        }
        throw ValidationError("unsupported interpolation method: " + method);
    }

    if (operation == "num.differentiation") {
        const std::string method = ps(params, "method");
        const NodePtr f = compile_expr(ps(params, "f"));
        const NodePtr dfn = compile_expr(ps(params, "df"));
        const double x = pd(params, "x");
        const double h = pd(params, "h");
        auto fn = [&](double t) { return eval_node(f, t); };
        double numeric = 0.0;
        if (method == "forward") {
            numeric = forward_difference(fn, x, h);
        } else if (method == "central") {
            numeric = central_difference(fn, x, h);
        } else if (method == "richardson") {
            numeric = richardson_derivative(fn, x, h, pi(params, "levels", 4));
        } else {
            throw ValidationError("unsupported differentiation method: " + method);
        }
        const double analytic = eval_node(dfn, x);
        return {{"derivative", jnum(numeric, "derivative")},
                {"error", jnum(std::fabs(numeric - analytic), "error")}};
    }

    if (operation == "num.quadrature") {
        const std::string method = ps(params, "method");
        const double a = pd(params, "a", 0.0), b = pd(params, "b", 1.0);
        if (method == "gauss_legendre") {
            const NodePtr f = compile_expr(ps(params, "f"));
            const int points = pi(params, "points", 2);
            const int degree = pi(params, "degree", 1);
            const double approx = gauss_legendre(
                [&](double x) { return eval_node(f, x); }, a, b, points);
            const double exact =
                (std::pow(b, degree + 1) - std::pow(a, degree + 1)) /
                static_cast<double>(degree + 1);
            return {{"integral", jnum(approx, "integral")},
                    {"error", jnum(std::fabs(approx - exact), "error")}};
        }
        if (method == "gauss_kronrod" || method == "romberg" ||
            method == "adaptive_simpson") {
            const NodePtr f = compile_expr(ps(params, "f"));
            const double coef = pd(params, "coef", 1.0);
            auto fn = [&](double x) { return eval_node(f, x); };
            if (method == "gauss_kronrod") {
                const double approx = gauss_kronrod_15(fn, a, b);
                const double exact = std::sqrt(kPi) / (2.0 * std::sqrt(coef)) *
                                     std::erf(b * std::sqrt(coef));
                return {{"integral", jnum(approx, "integral")},
                        {"error", jnum(std::fabs(approx - exact), "error")}};
            }
            if (method == "romberg") {
                const double approx = romberg_integral(fn, a, b, pi(params, "depth", 4));
                const double exact = (1.0 - std::cos(coef * kPi)) / coef;
                return {{"integral", jnum(approx, "integral")},
                        {"error", jnum(std::fabs(approx - exact), "error")}};
            }
            const double approx =
                adaptive_simpson(fn, a, b, pd(params, "tol", 1e-9));
            const double exact = std::log(1.0 + coef * b) / coef;
            return {{"integral", jnum(approx, "integral")},
                    {"error", jnum(std::fabs(approx - exact), "error")}};
        }
        throw ValidationError("unsupported quadrature method: " + method);
    }

    if (operation == "num.optimization") {
        const std::string method = ps(params, "method");
        if (method == "linear_programming") {
            const Vector c = pv(params, "c");
            const Matrix A = pm(params, "matrix");
            const Vector rhs = pv(params, "rhs");
            if (c.size() != 2 || A.size() != rhs.size() || A.empty())
                throw ValidationError("invalid 2D LP params");
            std::vector<std::pair<double, double>> cand;
            auto add = [&](double x, double y) {
                if (!std::isfinite(x) || !std::isfinite(y)) return;
                if (x < -1e-9 || y < -1e-9) return;
                for (size_t i = 0; i < A.size(); ++i)
                    if (A[i][0] * x + A[i][1] * y > rhs[i] + 1e-8) return;
                for (const auto& q : cand)
                    if (std::fabs(q.first - x) < 1e-9 && std::fabs(q.second - y) < 1e-9)
                        return;
                cand.push_back({x, y});
            };
            add(0.0, 0.0);
            for (size_t i = 0; i < A.size(); ++i) {
                if (std::fabs(A[i][0]) > 1e-12) add(rhs[i] / A[i][0], 0.0);
                if (std::fabs(A[i][1]) > 1e-12) add(0.0, rhs[i] / A[i][1]);
                for (size_t j = i + 1; j < A.size(); ++j) {
                    const double det = det2(A[i][0], A[i][1], A[j][0], A[j][1]);
                    if (std::fabs(det) < 1e-12) continue;
                    const double x = det2(rhs[i], A[i][1], rhs[j], A[j][1]) / det;
                    const double y = det2(A[i][0], rhs[i], A[j][0], rhs[j]) / det;
                    add(x, y);
                }
            }
            if (cand.empty()) throw ValidationError("LP has no feasible vertex");
            double best = -std::numeric_limits<double>::max();
            for (const auto& q : cand)
                best = std::max(best, c[0] * q.first + c[1] * q.second);
            std::vector<std::pair<double, double>> optimal;
            for (const auto& q : cand)
                if (std::fabs(c[0] * q.first + c[1] * q.second - best) <= 1e-8)
                    optimal.push_back(q);
            std::sort(optimal.begin(), optimal.end());
            json out = {{"objective", jnum(best, "objective")}};
            if (optimal.size() == 1)
                out["primal"] = jvec({optimal[0].first, optimal[0].second}, "primal");
            return out;
        }
        if (method == "kkt_qp") {
            const Matrix Q = pm(params, "matrix");
            const Vector c = pv(params, "c");
            const Matrix A = pm(params, "constraints");
            const Vector b = pv(params, "rhs");
            if (Q.size() != 2 || Q[0].size() != 2 || c.size() != 2 || A.empty() ||
                A[0].size() != 2 || b.size() != A.size())
                throw ValidationError("invalid KKT QP params");
            const size_t m = A.size();
            Matrix K(2 + m, Vector(2 + m, 0.0));
            Vector rhs(2 + m, 0.0);
            for (size_t i = 0; i < 2; ++i) {
                for (size_t j = 0; j < 2; ++j) K[i][j] = Q[i][j];
                rhs[i] = -c[i];
            }
            for (size_t i = 0; i < m; ++i) {
                for (size_t j = 0; j < 2; ++j) {
                    K[j][2 + i] = A[i][j];
                    K[2 + i][j] = A[i][j];
                }
                rhs[2 + i] = b[i];
            }
            const Vector sol = solve_linear(K, rhs);
            const double x0 = sol[0], x1 = sol[1];
            const double objective =
                0.5 * (Q[0][0] * x0 * x0 + 2.0 * Q[0][1] * x0 * x1 +
                       Q[1][1] * x1 * x1) + c[0] * x0 + c[1] * x1;
            Vector mult;
            for (size_t i = 0; i < m; ++i) mult.push_back(sol[2 + i]);
            return {{"primal", jvec({x0, x1}, "primal")},
                    {"multipliers", jvec(mult, "multipliers")},
                    {"objective", jnum(objective, "objective")}};
        }
        if (method == "convex_quadratic") {
            const double A = pd(params, "A", 1.0), B = pd(params, "B", 0.0);
            const double C = pd(params, "C", 1.0), D = pd(params, "D", 0.0);
            const double E = pd(params, "E", 0.0), F = pd(params, "F", 0.0);
            const Matrix H = {{2.0 * A, B}, {B, 2.0 * C}};
            const Vector z = solve_linear(H, {-D, -E});
            const double objective = A * z[0] * z[0] + B * z[0] * z[1] +
                                     C * z[1] * z[1] + D * z[0] + E * z[1] + F;
            return {{"primal", jvec(z, "primal")},
                    {"objective", jnum(objective, "objective")}};
        }
        throw ValidationError("unsupported optimization method: " + method);
    }

    if (operation == "num.conditioning") {
        const std::string method = ps(params, "method");
        if (method == "condition_number") {
            const double coef = pd(params, "coef", pd(params, "a"));
            const double x = pd(params, "x");
            const double cond =
                std::fabs(x / ((x + coef) * std::log(x + coef)));
            return {{"condition_number", jnum(cond, "condition_number")}};
        }
        if (method == "cancellation") {
            const double coef = pd(params, "coef", pd(params, "a"));
            const double x = pd(params, "x");
            const double stable = x / (std::sqrt(coef * coef + x) + coef);
            return {{"value", jnum(stable, "value")}};
        }
        if (method == "backward_error") {
            const int n = pi(params, "n");
            const double diagonal = pd(params, "diagonal");
            const double off = pd(params, "off_diagonal", -1.0);
            const Vector rhs = pv(params, "rhs");
            if (n < 2 || static_cast<int>(rhs.size()) != n)
                throw ValidationError("invalid tridiagonal backward-error params");
            Matrix A(static_cast<size_t>(n), Vector(static_cast<size_t>(n), 0.0));
            for (int i = 0; i < n; ++i) {
                A[static_cast<size_t>(i)][static_cast<size_t>(i)] = diagonal;
                if (i > 0) A[static_cast<size_t>(i)][static_cast<size_t>(i - 1)] = off;
                if (i + 1 < n) A[static_cast<size_t>(i)][static_cast<size_t>(i + 1)] = off;
            }
            const Vector x = solve_linear(A, rhs);
            const Vector ax = mat_vec(A, x);
            Vector r(static_cast<size_t>(n));
            for (int i = 0; i < n; ++i)
                r[static_cast<size_t>(i)] =
                    ax[static_cast<size_t>(i)] - rhs[static_cast<size_t>(i)];
            const double res = norm_inf_vec(r);
            const double be = res / (norm_inf_mat(A) * norm_inf_vec(x) +
                                     norm_inf_vec(rhs));
            return {{"residual", jnum(res, "residual")},
                    {"backward_error", jnum(be, "backward_error")}};
        }
        throw ValidationError("unsupported conditioning method: " + method);
    }

    if (operation == "num.linear_algebra") {
        const std::string method = ps(params, "method");
        const Matrix A = pm(params, "matrix");
        if (method == "solve") {
            const Vector b = pv(params, "rhs");
            const Vector x = solve_linear(A, b);
            const Vector ax = mat_vec(A, x);
            Vector r(b.size());
            for (size_t i = 0; i < b.size(); ++i) r[i] = ax[i] - b[i];
            return {{"solution", jvec(x, "solution")},
                    {"residual", jnum(norm2_vec(r), "residual")}};
        }
        if (method == "inverse") {
            if (A.size() != 2 || A[0].size() != 2) throw ValidationError("inverse requires 2x2");
            const double det = det2(A[0][0], A[0][1], A[1][0], A[1][1]);
            if (std::fabs(det) < 1e-14) throw ValidationError("singular inverse matrix");
            const Matrix inv = {{A[1][1] / det, -A[0][1] / det},
                                {-A[1][0] / det, A[0][0] / det}};
            const Matrix prod = mat_mul(A, inv);
            double err = 0.0;
            for (size_t i = 0; i < 2; ++i)
                for (size_t j = 0; j < 2; ++j) {
                    const double d = prod[i][j] - (i == j ? 1.0 : 0.0);
                    err += d * d;
                }
            return {{"inverse_matrix", jmat(inv, "inverse_matrix")},
                    {"residual", jnum(std::sqrt(err), "residual")}};
        }
        if (method == "lu") {
            const size_t n = A.size();
            if (n == 0 || A[0].size() != n) throw ValidationError("LU requires square matrix");
            Matrix L(n, Vector(n, 0.0)), U = A, P(n, Vector(n, 0.0));
            for (size_t i = 0; i < n; ++i) {
                L[i][i] = 1.0;
                P[i][i] = 1.0;
            }
            for (size_t k = 0; k < n; ++k) {
                size_t pivot = k;
                for (size_t i = k + 1; i < n; ++i)
                    if (std::fabs(U[i][k]) > std::fabs(U[pivot][k])) pivot = i;
                if (std::fabs(U[pivot][k]) < 1e-14) throw ValidationError("singular LU matrix");
                if (pivot != k) {
                    std::swap(U[pivot], U[k]);
                    std::swap(P[pivot], P[k]);
                    for (size_t j = 0; j < k; ++j) std::swap(L[pivot][j], L[k][j]);
                }
                for (size_t i = k + 1; i < n; ++i) {
                    L[i][k] = U[i][k] / U[k][k];
                    for (size_t j = k; j < n; ++j) U[i][j] -= L[i][k] * U[k][j];
                }
            }
            return {{"P", jmat(P, "P")}, {"L", jmat(L, "L")}, {"U", jmat(U, "U")}};
        }
        if (method == "qr") {
            if (A.empty() || A[0].size() != 2) throw ValidationError("QR requires 3x2 matrix");
            const size_t m = A.size();
            Vector a1(m), a2(m);
            for (size_t i = 0; i < m; ++i) {
                a1[i] = A[i][0];
                a2[i] = A[i][1];
            }
            const double r11 = norm2_vec(a1);
            if (r11 < 1e-14) throw ValidationError("rank-deficient QR matrix");
            Vector q1(m);
            for (size_t i = 0; i < m; ++i) q1[i] = a1[i] / r11;
            double r12 = 0.0;
            for (size_t i = 0; i < m; ++i) r12 += q1[i] * a2[i];
            Vector a2p(m);
            for (size_t i = 0; i < m; ++i) a2p[i] = a2[i] - r12 * q1[i];
            const double r22 = norm2_vec(a2p);
            if (r22 < 1e-14) throw ValidationError("rank-deficient QR matrix");
            Vector q2(m);
            for (size_t i = 0; i < m; ++i) q2[i] = a2p[i] / r22;
            Matrix Q(m, Vector(2, 0.0)), R = {{r11, r12}, {0.0, r22}};
            for (size_t i = 0; i < m; ++i) {
                Q[i][0] = q1[i];
                Q[i][1] = q2[i];
            }
            return {{"Q", jmat(Q, "Q")}, {"R", jmat(R, "R")}};
        }
        if (method == "cholesky") {
            if (A.size() != 2 || A[0].size() != 2) throw ValidationError("Cholesky requires 2x2");
            const double l11 = std::sqrt(A[0][0]);
            if (!(A[0][0] > 0.0)) throw ValidationError("matrix is not positive definite");
            const double l21 = A[1][0] / l11;
            const double inner = A[1][1] - l21 * l21;
            if (inner <= 0.0) throw ValidationError("matrix is not positive definite");
            const double l22 = std::sqrt(inner);
            const Matrix L = {{l11, 0.0}, {l21, l22}};
            return {{"L", jmat(L, "L")}};
        }
        if (method == "eigen") {
            if (A.size() != 2 || A[0].size() != 2) throw ValidationError("eigen requires 2x2");
            const double a = A[0][0], b = A[0][1], c = A[1][0], d = A[1][1];
            if (std::fabs(b - c) > 1e-9) throw ValidationError("eigen requires symmetric matrix");
            const double mid = 0.5 * (a + d);
            const double rad = std::hypot(0.5 * (a - d), b);
            const double lam_lo = mid - rad, lam_hi = mid + rad;
            auto eigenvector = [&](double lambda) {
                double vx, vy;
                if (std::fabs(b) > 1e-12) {
                    vx = b;
                    vy = lambda - a;
                } else if (std::fabs(lambda - a) < 1e-10) {
                    vx = 1.0;
                    vy = 0.0;
                } else {
                    vx = 0.0;
                    vy = 1.0;
                }
                const double len = std::hypot(vx, vy);
                if (len < 1e-15) throw ValidationError("degenerate eigenvector");
                vx /= len;
                vy /= len;
                if (vx < -1e-12 || (std::fabs(vx) <= 1e-12 && vy < 0.0)) {
                    vx = -vx;
                    vy = -vy;
                }
                return Vector{vx, vy};
            };
            const Vector vlo = eigenvector(lam_lo), vhi = eigenvector(lam_hi);
            return {{"eigenvalues", jvec({lam_lo, lam_hi}, "eigenvalues")},
                    {"eigenvectors", jmat({vlo, vhi}, "eigenvectors")}};
        }
        if (method == "svd") {
            if (A.size() != 2 || A[0].size() != 2) throw ValidationError("SVD requires 2x2");
            const double a = A[0][0], b = A[0][1], c = A[1][0], d = A[1][1];
            const double p = a * a + c * c;
            const double q = a * b + c * d;
            const double r = b * b + d * d;
            const double tr = p + r;
            const double det = a * d - b * c;
            const double disc = std::sqrt(std::max(0.0, tr * tr - 4.0 * det * det));
            const double s1sq = 0.5 * (tr + disc);
            const double s2sq = std::max(0.0, 0.5 * (tr - disc));
            const double s1 = std::sqrt(std::max(0.0, s1sq));
            const double s2 = std::sqrt(s2sq);
            const double cond = (s2 > 1e-14) ? s1 / s2 : 0.0;
            return {{"singular_values", jvec({s1, s2}, "singular_values")},
                    {"condition_number", jnum(cond, "condition_number")}};
        }
        if (method == "least_squares") {
            if (A.empty() || A[0].size() != 2) throw ValidationError("least squares requires 2 columns");
            const Vector b = pv(params, "rhs");
            if (b.size() != A.size()) throw ValidationError("least squares rhs mismatch");
            Matrix G(2, Vector(2, 0.0));
            Vector g(2, 0.0);
            for (size_t i = 0; i < A.size(); ++i) {
                for (size_t j = 0; j < 2; ++j) {
                    g[j] += A[i][j] * b[i];
                    for (size_t k = 0; k < 2; ++k) G[j][k] += A[i][j] * A[i][k];
                }
            }
            const Vector x = solve_linear(G, g);
            const Vector ax = mat_vec(A, x);
            Vector r(b.size());
            for (size_t i = 0; i < b.size(); ++i) r[i] = ax[i] - b[i];
            return {{"solution", jvec(x, "solution")},
                    {"residual", jnum(norm2_vec(r), "residual")}};
        }
        throw ValidationError("unsupported numerical linear algebra method: " + method);
    }

    throw ValidationError("numerical expected_fields does not recognize operation " +
                          operation);
}

} // namespace numerical
