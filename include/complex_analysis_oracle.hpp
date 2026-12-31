// SPDX-License-Identifier: GPL-3.0-or-later
// Complex-analysis local oracle validation helpers (split from deps).
#pragma once

#include "complex_analysis_calculus.hpp"

namespace cpx {
// ---------------------------------------------------------------------------
// Expected-object comparison helpers for local validation.
// ---------------------------------------------------------------------------
inline double expect_number(const json& obj, const std::string& key, const std::string& what) {
    if (!obj.is_object() || !obj.contains(key) || !obj.at(key).is_number())
        throw ValidationError(what + ": expected numeric field '" + key + "'");
    double v = obj.at(key).get<double>();
    if (!std::isfinite(v)) throw ValidationError(what + ": non-finite expected field " + key);
    return v;
}

inline cd expect_pair(const json& obj, const std::string& key, const std::string& what) {
    if (!obj.is_object() || !obj.contains(key))
        throw ValidationError(what + ": missing expected complex field '" + key + "'");
    return json_cd(obj.at(key), what + "." + key);
}

inline void check_num_field(const json& got, const std::string& key, double want,
                            const std::string& what, double tol = 1e-6) {
    double v = expect_number(got, key, what);
    if (!close_num(v, want, tol))
        throw ValidationError(what + ": field '" + key + "' mismatch: expected " +
                              num_text(want, 15) + ", got " + num_text(v, 15));
}

inline void check_pair_field(const json& got, const std::string& key, cd want,
                             const std::string& what, double tol = 1e-6) {
    cd v = expect_pair(got, key, what);
    if (!close_c(v, want, tol))
        throw ValidationError(what + ": field '" + key + "' mismatch: expected (" +
                              num_text(want.real(), 12) + ", " + num_text(want.imag(), 12) +
                              "), got (" + num_text(v.real(), 12) + ", " +
                              num_text(v.imag(), 12) + ")");
}

inline void check_pair_array(const json& got, const std::string& key,
                             const std::vector<cd>& want, const std::string& what,
                             double tol = 1e-6) {
    if (!got.is_object() || !got.contains(key))
        throw ValidationError(what + ": missing expected array field '" + key + "'");
    std::vector<cd> v = json_cd_vec(got.at(key), what + "." + key);
    if (v.size() != want.size())
        throw ValidationError(what + ": field '" + key + "' length mismatch");
    for (size_t i = 0; i < v.size(); ++i)
        if (!close_c(v[i], want[i], tol))
            throw ValidationError(what + ": field '" + key + "[" + std::to_string(i) +
                                  "]' mismatch");
}

inline std::vector<cd> parse_expected_multiset(const json& expected, const std::string& key,
                                               const std::string& what) {
    if (!expected.is_object() || !expected.contains(key))
        throw ValidationError(what + ": missing expected field '" + key + "'");
    const json& v = expected.at(key);
    if (!v.is_object() || !v.contains("__multiset__") || !v.at("__multiset__").is_array())
        throw ValidationError(what + ": expected '" + key + "' to be a __multiset__ marker");
    return json_cd_vec(v.at("__multiset__"), what + "." + key);
}

inline void compare_multiset_cd(const std::vector<cd>& want, const std::vector<cd>& got,
                                const std::string& what, double tol = 1e-6) {
    if (want.size() != got.size())
        throw ValidationError(what + ": root count mismatch");
    std::vector<char> used(got.size(), 0);
    for (const auto& w : want) {
        bool found = false;
        for (size_t j = 0; j < got.size(); ++j) {
            if (used[j]) continue;
            if (close_c(w, got[j], tol)) {
                used[j] = 1;
                found = true;
                break;
            }
        }
        if (!found) throw ValidationError(what + ": root multiset mismatch");
    }
}

// ---------------------------------------------------------------------------
// Independent operation-specific oracle validator.
// ---------------------------------------------------------------------------
inline std::string validate_complex_oracle(const std::string& operation,
                                           const json& params,
                                           const std::string& expected_json) {
    json got;
    try {
        got = json::parse(expected_json);
    } catch (...) {
        throw ValidationError(operation + ": expected_json is not valid JSON");
    }
    if (!got.is_object())
        throw ValidationError(operation + ": expected answer must be a JSON object");

    const std::string what = operation;

    if (operation == "complex.arithmetic") {
        const std::string case_name = params.value("case", std::string());
        if (case_name == "modulus" || case_name == "conjugate" || case_name == "argument") {
            const std::string expr = params.at("expression").get<std::string>();
            cd z = eval_complex_text(expr);
            if (case_name == "modulus") {
                check_num_field(got, "modulus", std::abs(z), what);
            } else if (case_name == "conjugate") {
                check_pair_field(got, "conjugate", std::conj(z), what);
            } else {
                double arg = std::arg(cd(z.real(), z.imag() == 0.0 ? 0.0 : z.imag()));
                check_num_field(got, "argument", arg, what);
            }
            return "independent complex modulus/conjugate/argument check passed";
        }
        const std::string expr = params.at("expression").get<std::string>();
        check_pair_field(got, "value", eval_complex_text(expr), what);
        return "independent complex expression evaluation passed";
    }

    if (operation == "complex.powers") {
        const std::string expr = params.at("expression").get<std::string>();
        check_pair_field(got, "value", eval_complex_text(expr), what);
        return "independent complex power evaluation passed";
    }

    if (operation == "complex.roots") {
        const std::string case_name = params.value("case", std::string("polynomial_roots"));
        if (case_name == "polynomial_roots") {
            std::vector<cd> coeffs = json_cd_vec(params.at("coefficients"), what + ".coefficients");
            std::vector<cd> roots = poly_roots(coeffs);
            for (const auto& r : roots) {
                if (std::abs(eval_poly_asc(coeffs, r)) > 1e-5 * (1.0 + std::abs(r)))
                    throw ValidationError(what + ": polynomial root residual too large");
            }
            std::vector<cd> expected_roots = parse_expected_multiset(got, "root_set", what);
            compare_multiset_cd(roots, expected_roots, what + ".root_set", 1e-5);
            return "independent Durand-Kerner root residual and multiset check passed";
        }
        if (case_name == "argument_principle") {
            std::vector<cd> coeffs = json_cd_vec(params.at("coefficients"), what + ".coefficients");
            double R = params.at("R").get<double>();
            int winding = polynomial_winding_count(coeffs, R);
            double expected_count = expect_number(got, "zeros_inside", what);
            if (!close_num(expected_count, static_cast<double>(winding), 0.0))
                throw ValidationError(what + ": zeros_inside winding-number mismatch");
            return "independent argument-principle winding quadrature passed";
        }
        const std::string expr = params.at("expression").get<std::string>();
        check_pair_field(got, "value", eval_complex_text(expr), what);
        return "independent root-of-unity expression evaluation passed";
    }

    if (operation == "complex.branch_cut") {
        const std::string case_name = params.value("case", std::string("branch_cut"));
        if (case_name == "analytic_continuation") {
            const std::string fn = params.at("function").get<std::string>();
            cd end = json_cd(params.at("end"), what + ".end");
            cd want;
            if (fn == "sqrt") want = principal_sqrt(end);
            else if (fn == "ln") want = principal_log(end);
            else if (fn == "cuberoot") want = std::exp(principal_log(end) / cd(3.0, 0.0));
            else throw ValidationError(what + ": unknown continuation function " + fn);
            check_pair_field(got, "value", want, what);
            return "independent principal-branch analytic continuation check passed";
        }
        const std::string expr = params.at("expression").get<std::string>();
        check_pair_field(got, "value", eval_complex_text(expr), what);
        return "independent principal-branch evaluation passed";
    }

    if (operation == "complex.transcendental") {
        const std::string case_name = params.value("case", std::string("evaluate"));
        if (case_name == "topic") {
            cd z = json_cd(params.at("z0"), what + ".z0");
            check_pair_field(got, "sin", std::sin(z), what);
            check_pair_field(got, "cos", std::cos(z), what);
            check_pair_field(got, "sinh", std::sinh(z), what);
            check_pair_field(got, "cosh", std::cosh(z), what);
            check_pair_field(got, "ln", principal_log(z), what);
            return "independent complex transcendental identity values passed";
        }
        const std::string expr = params.at("expression").get<std::string>();
        check_pair_field(got, "value", eval_complex_text(expr), what);
        return "independent complex transcendental evaluation passed";
    }

    if (operation == "complex.mobius") {
        cd a = json_cd(params.at("a"), what + ".a");
        cd b = json_cd(params.at("b"), what + ".b");
        cd c = json_cd(params.at("c"), what + ".c");
        cd d = json_cd(params.at("d"), what + ".d");
        std::vector<cd> z(4);
        for (int i = 0; i < 4; ++i)
            z[static_cast<size_t>(i)] = json_cd(params.at("z" + std::to_string(i + 1)),
                                                what + ".z" + std::to_string(i + 1));
        cd det = a * d - b * c;
        if (std::abs(det) < 1e-12) throw ValidationError(what + ": singular Mobius matrix");
        std::vector<cd> img(4);
        for (int i = 0; i < 4; ++i) img[static_cast<size_t>(i)] = mobius_eval(a, b, c, d, z[static_cast<size_t>(i)]);
        cd cr_before = cross_ratio(z);
        cd cr_after = cross_ratio(img);
        if (!close_c(cr_before, cr_after, 1e-7))
            throw ValidationError(what + ": cross-ratio invariant failed internally");
        check_pair_field(got, "determinant", det, what);
        check_pair_array(got, "images", img, what);
        check_pair_field(got, "cross_ratio_before", cr_before, what);
        check_pair_field(got, "cross_ratio_after", cr_after, what);
        std::vector<cd> fp = mobius_fixed_points(a, b, c, d);
        std::vector<cd> exp_fp = parse_expected_multiset(got, "fixed_points", what);
        compare_multiset_cd(fp, exp_fp, what + ".fixed_points", 1e-5);
        for (const auto& zf : fp)
            if (!close_c(mobius_eval(a, b, c, d, zf), zf, 1e-6))
                throw ValidationError(what + ": reported fixed point is not fixed");
        return "independent Mobius image, cross-ratio, determinant, and fixed-point checks passed";
    }

    if (operation == "complex.conformal") {
        const std::string f = params.at("f").get<std::string>();
        cd z0 = json_cd(params.at("z0"), what + ".z0");
        cd v1 = json_cd(params.at("v1"), what + ".v1");
        cd v2 = json_cd(params.at("v2"), what + ".v2");
        CNodePtr ast = CParser(f).parse();
        CDual d = eval_cnode_dual(ast, z0);
        if (std::abs(d.d) < 1e-10)
            throw ValidationError(what + ": conformal derivative vanished");
        check_pair_field(got, "f_value", d.v, what);
        check_pair_field(got, "derivative", d.d, what);
        check_pair_field(got, "v1_image", d.d * v1, what);
        check_pair_field(got, "v2_image", d.d * v2, what);
        auto arg_of = [](cd w) {
            if (w.imag() == 0.0) w = cd(w.real(), 0.0);
            return std::atan2(w.imag(), w.real());
        };
        double angle = arg_of(v2) - arg_of(v1);
        while (angle > kPi) angle -= 2.0 * kPi;
        while (angle <= -kPi) angle += 2.0 * kPi;
        check_num_field(got, "angle_before", angle, what, 1e-6);
        check_num_field(got, "angle_after", angle, what, 1e-6);
        return "independent conformal value, derivative, tangent-image, and angle checks passed";
    }

    if (operation == "complex.cauchy_riemann") {
        const std::string u = params.at("u").get<std::string>();
        const std::string v = params.at("v").get<std::string>();
        auto pt = params.at("point");
        if (!pt.is_array() || pt.size() != 2)
            throw ValidationError(what + ": point must be [x, y]");
        double x0 = pt[0].get<double>(), y0 = pt[1].get<double>();
        RNodePtr ua = RParser(u).parse(), va = RParser(v).parse();
        Jet ju = eval_rnode(ua, x0, y0), jv = eval_rnode(va, x0, y0);
        if (!close_num(ju.dx, jv.dy, 1e-8) || !close_num(ju.dy, -jv.dx, 1e-8))
            throw ValidationError(what + ": input pair does not satisfy Cauchy-Riemann equations");
        check_num_field(got, "u_x", ju.dx, what, 1e-6);
        check_num_field(got, "u_y", ju.dy, what, 1e-6);
        check_num_field(got, "v_x", jv.dx, what, 1e-6);
        check_num_field(got, "v_y", jv.dy, what, 1e-6);
        check_pair_field(got, "derivative", cd(ju.dx, jv.dx), what, 1e-6);
        return "independent Cauchy-Riemann partial derivative and analytic derivative checks passed";
    }

    if (operation == "complex.harmonic_conjugate") {
        const std::string u = params.at("u").get<std::string>();
        auto pt = params.at("point");
        if (!pt.is_array() || pt.size() != 2)
            throw ValidationError(what + ": point must be [x, y]");
        double x0 = pt[0].get<double>(), y0 = pt[1].get<double>();
        RNodePtr ua = RParser(u).parse();
        Jet ju = eval_rnode(ua, x0, y0);
        if (!close_num(ju.dxx + ju.dyy, 0.0, 1e-8))
            throw ValidationError(what + ": input function is not harmonic");
        // Conjugate value from the exact 1-form dv = -u_y dx + u_x dy along
        // the straight segment from the origin, normalized by v(0,0) = 0.
        double integral = harmonic_conjugate_at(ua, x0, y0);
        check_num_field(got, "u_x", ju.dx, what, 1e-6);
        check_num_field(got, "u_y", ju.dy, what, 1e-6);
        check_num_field(got, "u_xx", ju.dxx, what, 1e-6);
        check_num_field(got, "u_yy", ju.dyy, what, 1e-6);
        check_num_field(got, "laplacian", 0.0, what, 1e-7);
        check_num_field(got, "v", integral, what, 1e-5);
        check_num_field(got, "v_x", -ju.dy, what, 1e-6);
        check_num_field(got, "v_y", ju.dx, what, 1e-6);
        return "independent harmonic Laplacian, path-integral conjugate, and C-R checks passed";
    }

    if (operation == "complex.contour_integral") {
        const std::string case_name = params.value("case", std::string("cauchy_integral"));
        if (case_name == "winding_number") {
            double a = params.at("a").get<double>();
            int b = params.at("b").get<int>();
            cd z0 = json_cd(params.at("z0"), what + ".z0");
            if (close_num(std::abs(z0), a, 1e-12))
                throw ValidationError(what + ": winding base point lies on the curve");
            cd integral = (std::abs(z0) < a) ? cd(0.0, 2.0 * kPi * static_cast<double>(b))
                                             : cd(0.0, 0.0);
            int winding = (std::abs(z0) < a) ? b : 0;
            int num_w = winding_quadrature(a, b, z0);
            if (num_w != winding)
                throw ValidationError(what + ": winding quadrature mismatch");
            check_num_field(got, "winding_number", static_cast<double>(winding), what, 0.0);
            check_pair_field(got, "integral", integral, what, 1e-5);
            return "independent contour winding-number and integral quadrature passed";
        }
        const std::string f = params.at("f").get<std::string>();
        cd z0 = json_cd(params.at("z0"), what + ".z0");
        double R = params.at("R").get<double>();
        cd fz0 = eval_complex_text(f, z0);
        cd integral = cd(0.0, 2.0 * kPi) * fz0;
        check_pair_field(got, "f_at_center", fz0, what);
        check_pair_field(got, "integral", integral, what, 1e-6);
        cd quad = cauchy_integral_quadrature(f, z0, R, 256);
        if (!close_c(quad, integral, 1e-5))
            throw ValidationError(what + ": Cauchy contour quadrature mismatch");
        return "independent Cauchy formula and contour-quadrature checks passed";
    }

    if (operation == "complex.residue") {
        const std::string f = params.at("f").get<std::string>();
        cd z0 = json_cd(params.at("z0"), what + ".z0");
        double r = params.at("r").get<double>();
        int order = params.at("order").get<int>();
        cd residue = contour_integral_circle(f, z0, r, 512);
        check_pair_field(got, "residue", residue, what, 2e-5);
        check_pair_field(got, "pole", z0, what, 1e-9);
        double got_order = expect_number(got, "order", what);
        if (!close_num(got_order, static_cast<double>(order), 0.0))
            throw ValidationError(what + ": residue order mismatch");
        return "independent contour residue quadrature check passed";
    }

    if (operation == "complex.laurent") {
        const std::string f = params.at("f").get<std::string>();
        int min_power = params.at("min_power").get<int>();
        int max_power = params.at("max_power").get<int>();
        std::vector<cd> expected_coeffs = json_cd_vec(got.at("coefficients"), what + ".coefficients");
        std::vector<cd> coeffs = laurent_coefficients(f, min_power, max_power);
        if (expected_coeffs.size() != coeffs.size())
            throw ValidationError(what + ": Laurent coefficient array length mismatch");
        for (size_t i = 0; i < coeffs.size(); ++i)
            if (!close_c(expected_coeffs[i], coeffs[i], 1e-8))
                throw ValidationError(what + ": Laurent coefficient mismatch at index " +
                                      std::to_string(i));
        return "independent Laurent coefficient closed-form check passed";
    }

    throw ValidationError("complex validator does not recognize operation " + operation);
}

inline void emit_complex_case(const std::string& capability,
                              const std::string& operation,
                              const json& params,
                              const json& expected,
                              const std::string& input_text,
                              const std::string& validation_method,
                              double abs_tol = 1e-6,
                              double rel_tol = 1e-6) {
    const std::string expected_json = expected.dump();
    auto fn = [operation, params, expected_json, validation_method]() -> Outcome {
        const std::string check = validate_complex_oracle(operation, params, expected_json);
        return {expected_json, validation_method + "; " + check};
    };
    auto contract_fn = [capability, operation, params, expected_json, abs_tol,
                        rel_tol]() -> harness::ProblemContract {
        auto req = harness::topic_problem(operation, params);
        return harness::make_problem_contract(capability, req, expected_json,
                                              "fields", abs_tol, rel_tol);
    };
    harness::TestCase tc;
    tc.domain = "complex_analysis";
    tc.input = input_text;
    tc.expected = expected_json;
    tc.validation_method = validation_method;
    tc.fn = std::move(fn);
    tc.contract_fn = std::move(contract_fn);
    harness::emit_materialized(std::move(tc));
}

} // namespace cpx
