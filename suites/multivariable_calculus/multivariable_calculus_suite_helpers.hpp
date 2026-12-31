// SPDX-License-Identifier: GPL-3.0-or-later
// Shared generator helpers and builder declarations for the multivariable_calculus_suite suite.
#pragma once

// Multivariable calculus suite (MVC-0001..2000): canonical
// ProblemSpec/OracleSpec contracts for partial derivatives/gradients,
// Hessians/Schwarz, chain rule, implicit differentiation, critical-point
// portraits, Hamiltonian/gradient systems, coordinate Jacobians, multiple
// integrals, Lagrange/KKT constrained optimization, and vector calculus.
// Independent reference values come from a small exact-forward-mode AD
// evaluator, Eigen linear algebra, closed-form analysis, and Boost.Math
// Gauss-Kronrod quadrature; no engine under test is used as an oracle.
#include "multivariable_calculus_deps.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace mvc_gen {


using mvch::json;

using harness::ValidationError;


inline constexpr double kMvcTol = 1e-6;


inline constexpr const char* kCapPartial = "MultivariableCalculus.PartialGradient";

inline constexpr const char* kCapHessian = "MultivariableCalculus.HessianSchwarz";

inline constexpr const char* kCapChain = "MultivariableCalculus.ChainRule";

inline constexpr const char* kCapImplicit = "MultivariableCalculus.ImplicitFunction";

inline constexpr const char* kCapCritical = "MultivariableCalculus.SaddlePoints";

inline constexpr const char* kCapPotential = "MultivariableCalculus.HamiltonianGradient";

inline constexpr const char* kCapCoords = "MultivariableCalculus.CoordinateJacobians";

inline constexpr const char* kCapIntegral = "MultivariableCalculus.MultipleIntegrals";

inline constexpr const char* kCapKkt = "MultivariableCalculus.LagrangeMultipliers";

inline constexpr const char* kCapVector = "MultivariableCalculus.VectorCalculus";


inline std::string lower_copy(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}


inline void add_case(const std::string& capability, const std::string& operation,
              const json& params, const json& expected,
              const std::string& input_text, const std::string& validation_method) {
    mvch::emit_mvc_case(capability, operation, params, expected, input_text,
                        validation_method, kMvcTol, kMvcTol);
}


inline std::string add_term(long long c, const std::string& var_expr) {
    if (c == 0) return "";
    std::string s = c < 0 ? " - " : " + ";
    const long long m = std::llabs(c);
    if (m != 1 || var_expr.empty()) s += std::to_string(m);
    if (!var_expr.empty()) {
        if (m != 1) s += "*";
        s += var_expr;
    }
    return s;
}


inline std::string poly(const std::vector<std::pair<long long, std::string>>& terms) {
    std::string s = "0";
    for (const auto& t : terms) s += add_term(t.first, t.second);
    return s;
}


inline std::string term(long long c, const std::string& var_expr) {
    return "(" + std::to_string(c) + ")*" + var_expr;
}


inline std::string jarr_str(const json& a) {
    std::ostringstream os;
    for (size_t i = 0; i < a.size(); ++i) {
        if (i) os << ", ";
        if (a[i].is_number()) os << mvch::fmt_num(a[i].get<double>(), 15);
        else if (a[i].is_string()) os << a[i].get<std::string>();
        else os << a[i].dump();
    }
    return os.str();
}


struct MvcExprCase {
    std::string expr;
    std::vector<std::string> vars;
    std::vector<double> point;
};


inline MvcExprCase make_mvc_expr(mvch::SplitMix64& rng, int kind, bool three_var) {
    MvcExprCase c;
    long long a = rng.rangeInt(1, 4), b = rng.rangeInt(-3, 3), d = rng.rangeInt(-3, 3);
    const long long off = rng.rangeInt(2, 7);
    if (!three_var) {
        c.vars = {"x", "y"};
        c.point = {double(rng.rangeInt(-2, 2)), double(rng.rangeInt(-2, 2))};
        switch (kind % 10) {
            case 0: c.expr = poly({{a, "x^2*y"}, {b, "x*y^2"}, {d, "x"}, {1, "y"}}); break;
            case 1: c.expr = "sin(" + std::to_string(a) + "*x + (" + std::to_string(b) +
                              ")*y) + cos(" + std::to_string(d) + "*x - y)"; break;
            case 2: c.expr = "exp(" + std::to_string(a) + "*x + (" + std::to_string(b) +
                              ")*y) + " + poly({{d, "x*y^2"}, {1, "x"}}); break;
            case 3: c.expr = "ln(" + std::to_string(off) + " + x^2 + y^2) + " +
                              poly({{a, "x*y"}, {d, "y"}}); break;
            case 4: c.expr = "sqrt(" + std::to_string(off) + " + x^2 + 2*y^2) + " +
                              poly({{b, "x^2*y"}, {a, "y"}}); break;
            case 5: c.expr = "(" + std::to_string(a) + "*x + (" + std::to_string(b) +
                              ")*y)^3 + " + poly({{d, "x*y"}, {1, "x^2"}}); break;
            case 6: c.expr = "sin(x*y)*cos(" + std::to_string(a) + "*x + (" +
                              std::to_string(b) + ")*y)"; break;
            case 7: c.expr = "cosh(x) + " + std::to_string(a) + "*sinh(y) + " +
                              poly({{b, "x^2*y"}, {d, "y^2"}}); break;
            case 8: c.expr = "(x*y + " + std::to_string(off) + ")/(" +
                              std::to_string(a + 1) + " + x^2 + y^2)"; break;
            default: c.expr = "cos(x^2 - y^2) + " +
                              poly({{a, "x^3"}, {b, "x*y"}, {d, "y"}}); break;
        }
    } else {
        c.vars = {"x", "y", "z"};
        c.point = {double(rng.rangeInt(-2, 2)), double(rng.rangeInt(-2, 2)),
                   double(rng.rangeInt(-2, 2))};
        switch (kind % 8) {
            case 0: c.expr = poly({{a, "x^2*y"}, {b, "y*z^2"}, {d, "x*z"}, {1, "z"}}); break;
            case 1: c.expr = "sin(" + std::to_string(a) + "*x + y*z) + exp(" +
                              std::to_string(b) + "*z - y) + " +
                              poly({{d, "x*y"}, {1, "z^2"}}); break;
            case 2: c.expr = "ln(" + std::to_string(off) + " + x^2 + y^2 + z^2) + " +
                              poly({{a, "x*y*z"}, {b, "y"}, {d, "z"}}); break;
            case 3: c.expr = "cosh(x - " + std::to_string(a) + "*y) + " +
                              std::to_string(a + 1) + "*sqrt(" + std::to_string(off) +
                              " + y^2 + z^2) + " + poly({{b, "x*z"}}); break;
            case 4: c.expr = poly({{a, "x*y^2*z"}, {b, "sin(x*z)"}, {d, "exp(y*z)"}}); break;
            case 5: c.expr = "exp(x + y + z) + " +
                              poly({{a, "x^2"}, {b, "y^2"}, {d, "z^2"}}); break;
            case 6: c.expr = "cos(x*y) + sin(y*z) + " +
                              poly({{a, "x*z"}, {1, "z^3"}}); break;
            default: c.expr = "(x*y + z + " + std::to_string(off) + ")/(" +
                              std::to_string(a + 1) + " + x^2 + y^2 + z^2)"; break;
        }
    }
    return c;
}


inline std::string potential_string(mvch::SplitMix64& rng, int kind, bool allow_cross) {
    const long long a = rng.rangeInt(1, 4), b = rng.rangeInt(1, 4);
    const long long d = rng.rangeInt(1, 3), e = rng.rangeInt(1, 3);
    switch (kind % 5) {
        case 0: return poly({{a, "x^2"}, {b, "y^2"}});
        case 1: {
            long long cross = 0;
            if (allow_cross) {
                cross = rng.rangeInt(-2, 2);
                if (cross * cross >= 4 * a * b) cross = 0;
            }
            return poly({{a, "x^2"}, {b, "y^2"}, {cross, "x*y"}});
        }
        case 2: return poly({{a, "x^2"}, {b, "y^2"}, {d, "x^4"}, {e, "y^4"}});
        case 3: return poly({{a, "x^2"}, {b, "y^2"}, {d, "x^2*y^2"}});
        default: return poly({{a, "x^2"}, {b, "y^2"}, {d, "x^4"}, {e, "x^2*y^2"}});
    }
}


inline double vec_sum(const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) s += x;
    return s;
}


inline json partial_expected(const std::string& f, const std::vector<std::string>& vars,
                      const std::vector<double>& point,
                      const std::vector<double>* direction) {
    const mvch::Expr e = mvch::parse_expr(f, vars);
    const mvch::Jet j = e.jet(point);
    std::vector<double> g(vars.size()), diagonal(vars.size());
    std::vector<std::vector<double>> H(vars.size(), std::vector<double>(vars.size()));
    for (size_t i = 0; i < vars.size(); ++i) {
        g[i] = j.g[i];
        diagonal[i] = j.H[i][i];
        for (size_t k = 0; k < vars.size(); ++k) H[i][k] = j.H[i][k];
    }
    json out = {{"value", mvch::jnum(j.v, "partial.value")},
                {"gradient", mvch::jvec(g, "partial.gradient")},
                {"hessian", mvch::jmat(H, "partial.hessian")},
                {"laplacian", mvch::jnum(vec_sum(diagonal), "partial.laplacian")}};
    if (direction) {
        double norm2 = 0.0, dot = 0.0;
        for (double d : *direction) norm2 += d * d;
        const double norm = std::sqrt(norm2);
        for (size_t i = 0; i < vars.size(); ++i) dot += g[i] * (*direction)[i] / norm;
        out["directional"] = mvch::jnum(dot, "partial.directional");
    }
    return out;
}


inline bool find_implicit_point(const std::string& lhs, const std::string& rhs,
                         double x_seed, std::vector<double>& found) {
    const std::vector<std::string> vars = {"x", "y"};
    const mvch::Expr F = mvch::parse_expr("(" + lhs + ") - (" + rhs + ")", vars);
    const double xs[] = {x_seed, 0.0, 0.25, -0.25, 0.5, -0.5, 0.75, -0.75,
                         1.0, -1.0, 1.25, -1.25, 1.5, -1.5, 0.125, -0.125};
    for (double x : xs) {
        double prev_y = -5.0, prev_f = 0.0;
        bool prev_ok = false;
        for (int i = 0; i <= 200; ++i) {
            const double y = -5.0 + 0.05 * i;
            double fv = 0.0;
            bool ok = true;
            try { fv = F.value({x, y}); } catch (...) { ok = false; }
            if (!ok || !std::isfinite(fv)) { prev_ok = false; continue; }
            auto accept = [&](double yy) -> bool {
                try {
                    const mvch::Jet j = F.jet({x, yy});
                    if (std::fabs(j.v) > 1e-8) return false;
                    if (std::fabs(j.g[1]) < 1e-4) return false;
                    found = {x, yy};
                    return true;
                } catch (...) { return false; }
            };
            if (std::fabs(fv) < 1e-10 && accept(y)) return true;
            if (prev_ok && ((prev_f < 0.0 && fv > 0.0) || (prev_f > 0.0 && fv < 0.0))) {
                double lo = prev_y, hi = y, flo = prev_f;
                for (int it = 0; it < 100; ++it) {
                    const double mid = 0.5 * (lo + hi);
                    double fm = 0.0;
                    try { fm = F.value({x, mid}); } catch (...) { break; }
                    if (!std::isfinite(fm)) break;
                    if ((flo <= 0.0 && fm <= 0.0) || (flo >= 0.0 && fm >= 0.0)) {
                        lo = mid; flo = fm;
                    } else {
                        hi = mid;
                    }
                }
                if (accept(0.5 * (lo + hi))) return true;
            }
            prev_y = y; prev_f = fv; prev_ok = true;
        }
    }
    return false;
}


inline void emit_integral_case(const std::string& input,
                        const std::string& integrand,
                        const std::vector<std::string>& vars,
                        const std::vector<std::string>& lower,
                        const std::vector<std::string>& upper,
                        const std::string& method) {
    const mvch::Expr f = mvch::parse_expr(integrand, vars);
    std::vector<mvch::Expr> lo, hi;
    for (size_t i = 0; i < vars.size(); ++i) {
        lo.push_back(mvch::parse_expr(lower[i], vars));
        hi.push_back(mvch::parse_expr(upper[i], vars));
    }
    const double val = mvch::integrate_iterated_gk(f, lo, hi);
    json params = {{"f", integrand}, {"variables", vars},
                   {"lower", lower}, {"upper", upper}};
    json expected = {{"integral", mvch::jnum(val, "integral.value")}};
    add_case(kCapIntegral, "mvc.multiple_integral", params, expected, input, method);
}

void build_partial_case(int local);

void build_hessian_case(int local);

void build_chain_explicit_case(int local);

void build_chain_partial_case(int local);

void build_implicit_case(int local);

void build_critical_case(int local);

void build_potential_case(int local);

void build_coordinates_case(int local);

void build_integral_case(int local);

void build_kkt_case(int local);

void build_vector_case(int local);

} // namespace mvc_gen
