// SPDX-License-Identifier: GPL-3.0-or-later
// Adversarial canonical contract recomputation and local oracle validation.
#pragma once

#include "adversarial_helpers.hpp"

namespace adversarial {
// ---------------------------------------------------------------------------
// Canonical expected-field recomputation
// ---------------------------------------------------------------------------
inline json expected_fields(const std::string& operation, const json& params) {
    if (operation.rfind("adv.", 0) != 0)
        throw ValidationError("adversarial contract requires adv.* operation");
    const std::string kind = ps(params, "kind");

    if (kind == "legendre") {
        const int n = pi(params, "n");
        const double x = pd(params, "x");
        return {{"value", legendre_rec(n, x)}};
    }
    if (kind == "bessel") {
        const double nu = pd(params, "nu");
        const double x = pd(params, "x");
        return {{"bessel_j", std::cyl_bessel_j(nu, x)},
                {"bessel_y", std::cyl_neumann(nu, x)}};
    }
    if (kind == "bessel_series") {
        return {{"value", bessel_series_value(ps(params, "f"), pi(params, "nu"),
                                              pd(params, "L"), pd(params, "x0"),
                                              pi(params, "N"))}};
    }
    if (kind == "orthogonal_series") {
        return {{"value", orthogonal_series_value(
                             ps(params, "family"), ps(params, "f"), pd(params, "a"),
                             pd(params, "b"), pd(params, "x0"), pi(params, "N"))}};
    }
    if (kind == "erf_numeric") {
        const std::string fn = ps(params, "function");
        const double x = pd(params, "x");
        if (fn == "erf") return {{"value", std::erf(x)}};
        if (fn == "erfc") return {{"value", std::erfc(x)}};
        throw ValidationError("unknown erf function: " + fn);
    }
    if (kind == "gaussian_integral") {
        return {{"value", gaussian_integral(pd(params, "a"), pd(params, "b"))}};
    }
    if (kind == "special_gap") {
        const std::string family = ps(params, "family");
        if (family == "hermite" || family == "laguerre" || family == "chebyshev") {
            const int n = pi(params, "n");
            if (!params.contains("x"))
                throw ValidationError("polynomial special gap requires x");
            if (params["x"].is_string()) {
                if (params["x"].get<std::string>() != "x")
                    throw ValidationError("polynomial special gap variable must be x");
                return {{"coefficients", vec_json(polynomial_coefficients(family, n))}};
            }
            const double x = pd(params, "x");
            return {{"value", eval_poly_asc(polynomial_coefficients(family, n), x)}};
        }
        return {{"value", specfun_gap_value(params)}};
    }
    if (kind == "non_elementary_integral") {
        const std::string integrand = ps(params, "integrand");
        bool found = false;
        const bool elementary = integrand_elementary(integrand, found);
        if (!found) throw ValidationError("unknown non-elementary integrand: " + integrand);
        return {{"elementary", elementary},
                {"classification", elementary ? "elementary" : "non_elementary"}};
    }
    if (kind == "quadratic_roots") {
        const int m = pi(params, "m");
        return {{"root_set", {{"__set__", json::array({m, -m})}}}};
    }
    if (kind == "complex_roots") {
        const int m = pi(params, "m");
        return {{"root_set",
                 {{"__set__", json::array({json::array({0, m}), json::array({0, -m})})}}}};
    }
    if (kind == "syntax_probe") {
        const std::string expr = ps(params, "expression");
        bool parsed = true;
        try {
            (void)numerical::compile_expr(expr);
        } catch (const ValidationError&) {
            parsed = false;
        }
        if (parsed) throw ValidationError("syntax probe expression unexpectedly parsed");
        if (!pb(params, "expected_rejection", true))
            throw ValidationError("syntax probe must declare expected_rejection");
        return {{"rejected", true}, {"classification", "malformed_syntax"}};
    }
    if (kind == "symbolic_identity") {
        const int family = pi(params, "family");
        const int k = pi(params, "parameter");
        const std::string expr = ps(params, "expression");
        const std::string inner = strip_simplify(expr);
        const double samples[] = {0.17, 0.41, 0.73, 1.19};
        auto verify_zero = [&](const std::function<double(double)>& f) {
            for (double x : samples) {
                if (!std::isfinite(f(x)) || std::fabs(f(x)) > 1e-8)
                    throw ValidationError("symbolic identity residual is nonzero");
            }
            return true;
        };
        auto verify_value = [&](const std::function<double(double)>& f,
                                const std::function<double(double)>& want) {
            for (double x : samples) {
                if (!std::isfinite(f(x)) || std::fabs(f(x) - want(x)) > 1e-8)
                    throw ValidationError("symbolic identity value mismatch");
            }
            return true;
        };
        if (family == 0) {
            verify_value([&](double x) { return eval_at(inner, x); },
                         [](double) { return 1.0; });
            return {{"value", 1.0}};
        }
        if (family == 1 || family == 3 || family == 4 || family == 5 ||
            family == 6 || family == 7) {
            verify_zero([&](double x) { return eval_at(inner, x); });
            return {{"residual", 0.0}};
        }
        if (family == 2) {
            verify_value([&](double x) { return eval_at(inner, x); },
                         [&](double x) { return x + k; });
            return {{"value", "x + " + std::to_string(k)}};
        }
        throw ValidationError("unknown symbolic identity family");
    }
    if (kind == "numeric_limit") {
        const double a = pd(params, "a", 1.0);
        const double b = pd(params, "b", 1.0);
        return {{"value", limit_value(ps(params, "limit_kind"), a, b)}};
    }
    if (kind == "wester_integral") {
        const std::string integrand = ps(params, "integrand");
        if (!contains(wester_integrands(), integrand))
            throw ValidationError("unknown Wester integrand: " + integrand);
        return {{"elementary", true}, {"classification", "elementary"}};
    }
    if (kind == "wester_taylor") {
        const std::string fn = ps(params, "function");
        const int order = pi(params, "order");
        return {{"coefficients", vec_json(taylor_coefficients(fn, order))}};
    }
    if (kind == "wester_simplify_trig" || kind == "wester_simplify_rational") {
        const std::string expr = ps(params, "expression");
        const std::string inner = strip_simplify(expr);
        const double samples[] = {0.13, 0.47, 1.23};
        for (double x : samples) {
            const double v = eval_at(inner, x);
            if (!std::isfinite(v) || std::fabs(v) > 1e-8)
                throw ValidationError("Wester simplification residual is nonzero");
        }
        return {{"residual", 0.0}};
    }
    if (kind == "wester_abs_square") {
        const std::string expr = ps(params, "expression");
        const std::string inner = strip_simplify(expr);
        const double samples[] = {0.13, 0.47, 1.23, -0.8, -2.1};
        for (double x : samples) {
            const double v = eval_at(inner, x);
            if (!std::isfinite(v) || std::fabs(v - std::fabs(x + 1.0)) > 1e-8)
                throw ValidationError("absolute-square simplification mismatch");
        }
        return {{"value", "abs(x + 1)"}};
    }
    if (kind == "wester_nested_abs_roots") {
        const int center = pi(params, "center");
        const int offset = pi(params, "offset");
        const int rhs = pi(params, "rhs");
        std::vector<int> roots;
        roots.push_back(center + offset + rhs);
        roots.push_back(center + offset - rhs);
        roots.push_back(center - offset + rhs);
        roots.push_back(center - offset - rhs);
        std::sort(roots.begin(), roots.end());
        roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
        json arr = json::array();
        for (int r : roots) arr.push_back(r);
        return {{"root_set", {{"__set__", arr}}}};
    }
    if (kind == "wester_nested_quartic_roots") {
        const double p = pd(params, "p");
        const double q = pd(params, "q");
        // (x^2 + p)^2 - q = 0 -> x^2 = -p +/- sqrt(q)
        const double s = std::sqrt(q);
        json arr = json::array();
        const double branches[2] = {-p + s, -p - s};
        for (double sq : branches) {
            if (sq >= -1e-12) {
                const double r = std::sqrt(std::max(0.0, sq));
                arr.push_back(json::array({r, 0.0}));
                arr.push_back(json::array({-r, 0.0}));
            } else {
                const double im = std::sqrt(-sq);
                arr.push_back(json::array({0.0, im}));
                arr.push_back(json::array({0.0, -im}));
            }
        }
        return {{"root_set", {{"__set__", arr}}}};
    }
    if (kind == "wester_branch_log") {
        return {{"value", "i*pi"}};
    }
    if (kind == "wester_sqrt_neg_square") {
        return {{"value", -1.0}};
    }
    if (kind == "wester_det") {
        return {{"value", determinant(pmat(params, "matrix"))}};
    }
    if (kind == "zero_pow_zero" || kind == "one_pow_zero" ||
        kind == "neg_one_pow_zero") {
        return {{"value", 1.0}};
    }
    if (kind == "zero_pow_zero_plus_one") return {{"value", 2.0}};
    if (kind == "zero_pow_zero_times_five") return {{"value", 5.0}};
    if (kind == "zero_pow_n" || kind == "zero_pow_zero_minus_one")
        return {{"value", 0.0}};
    if (kind == "log_neg_one") return {{"value", "i*pi"}};
    if (kind == "log_neg_n") {
        const int n = pi(params, "n");
        if (n <= 0) throw ValidationError("log_neg_n requires positive n");
        return {{"value", "ln(" + std::to_string(n) + ") + i*pi"}};
    }
    if (kind == "log_zero") return {{"value", "ln(0)"}};
    if (kind == "domain_division" || kind == "tan_pole_reject") {
        return {{"rejected", true}, {"classification", "domain_error"}};
    }
    if (kind == "overflow_guard") {
        return {{"rejected", true}, {"classification", "overflow_guard"}};
    }
    if (kind == "nan_value" || kind == "indeterminate_nan")
        return {{"value", "NaN"}};
    if (kind == "inf_value" || kind == "inf_named_value")
        return {{"value", "Inf"}};
    if (kind == "neg_inf_value") return {{"value", "-Inf"}};
    if (kind == "near_singular_inverse") {
        const auto A = pmat(params, "matrix");
        std::vector<std::vector<double>> inv;
        if (!invert_matrix(A, inv))
            throw ValidationError("near-singular oracle matrix is singular");
        const int n = static_cast<int>(A.size());
        std::vector<double> rhs;
        if (params.contains("rhs")) {
            rhs = pvec(params, "rhs");
        } else {
            rhs.resize(static_cast<size_t>(n), 0.0);
            for (int i = 0; i < n; ++i) rhs[static_cast<size_t>(i)] = 1.0 + 0.5 * i;
        }
        if (static_cast<int>(rhs.size()) != n)
            throw ValidationError("near-singular inverse rhs length mismatch");
        std::vector<double> x(static_cast<size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) x[static_cast<size_t>(i)] +=
                inv[static_cast<size_t>(i)][static_cast<size_t>(j)] *
                rhs[static_cast<size_t>(j)];
        }
        std::vector<double> residual_vec(n, 0.0);
        for (int i = 0; i < n; ++i) {
            double ax = 0.0;
            for (int j = 0; j < n; ++j) ax += A[i][j] * x[j];
            residual_vec[i] = ax - rhs[i];
        }
        return {{"inverse_matrix", mat_json(inv)},
                {"condition_number", condition_number_2x2(A)},
                {"residual", vector_norm(residual_vec)}};
    }
    if (kind == "singular_inverse") {
        const auto A = pmat(params, "matrix");
        if (std::fabs(determinant(A)) > 1e-12)
            throw ValidationError("singular-matrix oracle case has nonzero determinant");
        return {{"singular", true}};
    }
    throw ValidationError("unknown adversarial probe kind: " + kind);
}

// ---------------------------------------------------------------------------
// Oracle validation / emission
// ---------------------------------------------------------------------------
inline bool json_close_recursive(const json& want, const json& got, const std::string& path);

inline bool json_close_number(double want, double got) {
    return std::isfinite(want) && std::isfinite(got) &&
           std::fabs(want - got) <= 1e-7 * (1.0 + std::max(std::fabs(want), std::fabs(got)));
}

inline bool json_close_set(const json& want, const json& got, const std::string& path) {
    if (!want.contains("__set__") || !got.contains("__set__"))
        throw ValidationError(path + ": expected __set__ marker object");
    const json& wa = want["__set__"];
    const json& ga = got["__set__"];
    if (!wa.is_array() || !ga.is_array())
        throw ValidationError(path + ": __set__ payload must be an array");
    if (wa.size() != ga.size())
        throw ValidationError(path + ": set cardinality mismatch");
    std::vector<bool> used(ga.size(), false);
    for (const auto& w : wa) {
        bool found = false;
        for (size_t i = 0; i < ga.size(); ++i) {
            if (used[i]) continue;
            try {
                if (json_close_recursive(w, ga[i], path)) {
                    used[i] = true;
                    found = true;
                    break;
                }
            } catch (const ValidationError&) {
            }
        }
        if (!found) throw ValidationError(path + ": set element mismatch");
    }
    return true;
}

inline bool json_close_recursive(const json& want, const json& got, const std::string& path) {
    if (want.is_number() && got.is_number())
        return json_close_number(want.get<double>(), got.get<double>());
    if (want.is_string() && got.is_string())
        return want.get<std::string>() == got.get<std::string>();
    if (want.is_boolean() && got.is_boolean())
        return want.get<bool>() == got.get<bool>();
    if (want.is_array() && got.is_array()) {
        if (want.size() != got.size())
            throw ValidationError(path + ": array length mismatch");
        for (size_t i = 0; i < want.size(); ++i)
            if (!json_close_recursive(want[i], got[i], path + "[" + std::to_string(i) + "]"))
                throw ValidationError(path + "[" + std::to_string(i) + "]: numeric mismatch");
        return true;
    }
    if (want.is_object() && got.is_object()) {
        if (want.contains("__set__") || got.contains("__set__"))
            return json_close_set(want, got, path);
        if (want.size() != got.size())
            throw ValidationError(path + ": field key count mismatch");
        for (auto it = want.begin(); it != want.end(); ++it) {
            if (!got.contains(it.key()))
                throw ValidationError(path + ": missing field '" + it.key() + "'");
            if (!json_close_recursive(it.value(), got[it.key()], path + "." + it.key()))
                throw ValidationError(path + "." + it.key() + ": numeric mismatch");
        }
        return true;
    }
    throw ValidationError(path + ": type mismatch");
}

inline std::string validate_adversarial_oracle(const std::string& operation,
                                               const json& params,
                                               const std::string& expected_json) {
    json got;
    try {
        got = json::parse(expected_json);
    } catch (const std::exception& e) {
        throw ValidationError(std::string("malformed expected JSON: ") + e.what());
    }
    if (!got.is_object())
        throw ValidationError("expected adversarial contract must be a JSON object");
    const json want = expected_fields(operation, params);
    if (!json_close_recursive(want, got, "fields"))
        throw ValidationError("adversarial oracle field mismatch for " + operation);
    return "independent C++ adversarial oracle recomputation matched";
}

inline void emit_adversarial_case(const std::string& capability,
                                  const std::string& operation,
                                  const json& params,
                                  const json& expected,
                                  const std::string& input_text,
                                  const std::string& validation_method,
                                  double abs_tol = 1e-6,
                                  double rel_tol = 1e-6) {
    const std::string expected_json = expected.dump();
    auto fn = [operation, params, expected_json, validation_method]() -> Outcome {
        const std::string check =
            validate_adversarial_oracle(operation, params, expected_json);
        return {expected_json, validation_method + "; " + check};
    };
    auto contract_fn = [capability, operation, params, expected_json, abs_tol,
                        rel_tol]() -> harness::ProblemContract {
        auto req = harness::topic_problem(operation, params);
        return harness::make_problem_contract(capability, req, expected_json,
                                              "fields", abs_tol, rel_tol);
    };
    harness::TestCase tc;
    tc.domain = "adversarial";
    tc.input = input_text;
    tc.expected = expected_json;
    tc.validation_method = validation_method;
    tc.fn = std::move(fn);
    tc.contract_fn = std::move(contract_fn);
    harness::emit_materialized(std::move(tc));
}

} // namespace adversarial
