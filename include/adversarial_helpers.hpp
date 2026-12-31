// SPDX-License-Identifier: GPL-3.0-or-later
// Adversarial matrix, integrand, and limit helper functions.
#pragma once

#include "adversarial_base.hpp"

namespace adversarial {
// ---------------------------------------------------------------------------
// Matrix helpers (small integer matrices, deterministic inverse/residual)
// ---------------------------------------------------------------------------
inline double determinant(const std::vector<std::vector<double>>& A) {
    const int n = static_cast<int>(A.size());
    if (n == 0) return 1.0;
    if (n == 1) return A[0][0];
    if (n == 2) return A[0][0] * A[1][1] - A[0][1] * A[1][0];
    std::vector<std::vector<double>> M(n, std::vector<double>(n));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) M[i][j] = A[i][j];
    double det = 1.0;
    for (int i = 0; i < n; ++i) {
        int pivot = i;
        for (int r = i + 1; r < n; ++r)
            if (std::fabs(M[r][i]) > std::fabs(M[pivot][i])) pivot = r;
        if (std::fabs(M[pivot][i]) < 1e-14) return 0.0;
        if (pivot != i) {
            std::swap(M[pivot], M[i]);
            det = -det;
        }
        det *= M[i][i];
        for (int r = i + 1; r < n; ++r) {
            const double f = M[r][i] / M[i][i];
            for (int c = i; c < n; ++c) M[r][c] -= f * M[i][c];
        }
    }
    return det;
}

inline bool invert_matrix(const std::vector<std::vector<double>>& A,
                          std::vector<std::vector<double>>& inv) {
    const int n = static_cast<int>(A.size());
    if (n == 0) return false;
    for (const auto& row : A)
        if (static_cast<int>(row.size()) != n) return false;
    if (std::fabs(determinant(A)) < 1e-12) return false;
    std::vector<std::vector<double>> aug(n, std::vector<double>(2 * n, 0.0));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) aug[i][j] = A[i][j];
        aug[i][n + i] = 1.0;
    }
    for (int col = 0; col < n; ++col) {
        int piv = col;
        for (int r = col + 1; r < n; ++r)
            if (std::fabs(aug[r][col]) > std::fabs(aug[piv][col])) piv = r;
        if (std::fabs(aug[piv][col]) < 1e-14) return false;
        if (piv != col) std::swap(aug[piv], aug[col]);
        const double d = aug[col][col];
        for (int c = 0; c < 2 * n; ++c) aug[col][c] /= d;
        for (int r = 0; r < n; ++r) {
            if (r == col) continue;
            const double f = aug[r][col];
            for (int c = 0; c < 2 * n; ++c) aug[r][c] -= f * aug[col][c];
        }
    }
    inv.assign(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double v = aug[i][n + j];
            if (std::fabs(v - std::round(v)) < 1e-9) v = std::round(v);
            inv[i][j] = v;
        }
    return true;
}

inline double condition_number_2x2(const std::vector<std::vector<double>>& A) {
    if (A.size() != 2 || A[0].size() != 2 || A[1].size() != 2)
        throw ValidationError("2x2 matrix required for condition number");
    const double a = A[0][0], b = A[0][1], c = A[1][0], d = A[1][1];
    const double tr = a * a + b * b + c * c + d * d;
    const double detA = a * d - b * c;
    const double disc = std::sqrt(std::max(0.0, tr * tr - 4.0 * detA * detA));
    const double lmax = 0.5 * (tr + disc);
    const double lmin = 0.5 * (tr - disc);
    if (lmin <= 1e-15) return HUGE_VAL;
    return std::sqrt(lmax / lmin);
}

inline json vec_json(const std::vector<double>& v) {
    json a = json::array();
    for (double x : v) a.push_back(x);
    return a;
}

inline json mat_json(const std::vector<std::vector<double>>& M) {
    json rows = json::array();
    for (const auto& row : M) rows.push_back(vec_json(row));
    return rows;
}

inline double vector_norm(const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) s += x * x;
    return std::sqrt(s);
}

// ---------------------------------------------------------------------------
// Known classification tables for non-elementary / Wester antiderivatives
// ---------------------------------------------------------------------------
struct IntegrandClass {
    const char* integrand;
    bool elementary;
};

inline const std::vector<IntegrandClass>& non_elementary_integrands() {
    static const std::vector<IntegrandClass> v = {
        {"erf(x)", true}, {"erf(2*x)", true}, {"erf(3*x)", true},
        {"erf(x/2)", true}, {"erfc(x)", true}, {"erfc(2*x)", true},
        {"erfc(3*x)", true}, {"erfc(x/3)", true}, {"sin(x)/x", false},
        {"sin(2*x)/x", false}, {"sin(3*x)/x", false}, {"sin(x/2)/x", false},
        {"cos(x)/x", false}, {"cos(2*x)/x", false}, {"cos(3*x)/x", false},
        {"exp(x^2)", false}, {"exp(2*x^2)", false}, {"exp(-x^2)", false},
        {"exp(-2*x^2)", false}, {"exp(-3*x^2)", false}, {"exp(-x^2/2)", false},
        {"exp(x)/x", false}, {"exp(2*x)/x", false}, {"exp(-x)/x", false},
        {"1/ln(x)", false}, {"1/ln(2*x)", false}, {"1/ln(x^2)", false},
        {"ln(ln(x))", false}, {"ln(sin(x))", false}, {"ln(cos(x))", false},
        {"ln(x)/x", true}, {"sin(x^2)", false}, {"cos(x^2)", false},
        {"sin(x^3)", false}, {"cos(x^3)", false}, {"sqrt(1 + x^4)", false},
        {"sqrt(1 + x^3)", false}, {"sqrt(1 - x^4)", false},
        {"1/sqrt(1 + x^4)", false}, {"1/sqrt(1 - x^4)", false},
        {"x^2*exp(x^2)", false}, {"x^3*exp(-x^2)", true},
        {"exp(x)*ln(x)", false}, {"ln(x)^2", true},
        {"sqrt(x)*ln(x)", true}, {"1/(x^5 + 1)", true},
        {"1/(x^4 + 1)", true}, {"1/(x^6 + 1)", true},
        {"sin(x)*exp(x^2)", false}, {"tan(x)/x", false}
    };
    return v;
}

inline const std::vector<std::string>& wester_integrands() {
    static const std::vector<std::string> v = {
        "1/(x^4 + 4*x^2 + 4)", "1/(x^6 + 1)", "(x^4 + 1)/(x^6 + 1)",
        "1/(2 + cos(x))", "1/(1 + sin(x)^2)", "sin(x)^4*cos(x)^3",
        "exp(x)/(1 + exp(x)^2)", "exp(x)*sin(exp(x))",
        "1/(exp(x) + exp(-x))", "ln(x)/sqrt(x)", "ln(x + sqrt(1 + x^2))",
        "x/sqrt(x^2 + 2*x + 5)", "1/(x^2*sqrt(x^2 + 1))",
        "sqrt(1 + sqrt(x))"
    };
    return v;
}

inline bool integrand_elementary(const std::string& s, bool& found) {
    found = false;
    for (const auto& item : non_elementary_integrands()) {
        if (s == item.integrand) {
            found = true;
            return item.elementary;
        }
    }
    return false;
}

inline bool contains(const std::vector<std::string>& v, const std::string& s) {
    return std::find(v.begin(), v.end(), s) != v.end();
}

inline std::string strip_simplify(const std::string& expr) {
    const std::string prefix = "simplify(";
    if (expr.rfind(prefix, 0) != 0)
        throw ValidationError("expected simplify(...) expression: " + expr);
    if (expr.size() <= prefix.size() + 1 || expr.back() != ')')
        throw ValidationError("malformed simplify(...) expression: " + expr);
    return expr.substr(prefix.size(), expr.size() - prefix.size() - 1);
}

// ---------------------------------------------------------------------------
// Numeric limit closed forms
// ---------------------------------------------------------------------------
inline double limit_value(const std::string& kind, double a, double b) {
    if (kind == "sin_ratio") return a / b;
    if (kind == "exp_ratio_power") return std::exp(a);
    if (kind == "exp_ratio") return a / b;
    if (kind == "log_ratio") return a / b;
    if (kind == "cos_ratio") return -(a * a) / (2.0 * b);
    if (kind == "tan_minus_sin") return (a * a * a) / (2.0 * b);
    if (kind == "removable_quotient") return 2.0 * a;
    if (kind == "rational_tail_ratio") return a / b;
    if (kind == "one_minus_cos") return (a * a) / (2.0 * b);
    if (kind == "x_minus_sin") return 1.0 / (6.0 * b);
    if (kind == "exp_taylor_3") return 1.0 / 6.0;
    throw ValidationError("unknown numeric-limit kind: " + kind);
}

} // namespace adversarial
