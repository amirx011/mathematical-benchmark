// SPDX-License-Identifier: GPL-3.0-or-later
// Public comparator dispatch.
#include "compare_internal.hpp"

namespace answer_compare {
using namespace detail;

// ---------------------------------------------------------------------------
// Public compare()
// ---------------------------------------------------------------------------

CompareResult compare(const std::string& expected_json,
                      const std::string& answer_json,
                      const std::string& comparator,
                      double abs_tol,
                      double rel_tol) {
    json exp;
    try { exp = json::parse(expected_json); }
    catch (const std::exception& e) {
        CompareResult res;
        res.comparator = comparator;
        res.detail = std::string("invalid expected JSON: ") + e.what();
        return res;
    }
    return compare_parsed(exp, answer_json, comparator, abs_tol, rel_tol);
}

CompareResult compare_parsed(const json& exp,
                             const std::string& answer_json,
                             const std::string& comparator,
                             double abs_tol,
                             double rel_tol) {
    CompareResult res;
    res.comparator = comparator;
    res.expected_normalized = exp.dump();
    json ans;
    try { ans = answer_object(answer_json); }
    catch (...) { ans = json::object(); }
    res.answer_normalized = ans.dump();

    std::string c = lower(comparator);
    if (abs_tol == 0.0 && rel_tol == 0.0 && c != "exact" && c != "exact_int" &&
        c != "exact_rational" && c != "discrete_exact" && c != "exact_string" && c != "bool_exact") {
        abs_tol = 1e-9;
        rel_tol = 1e-8;
    }

    if (c == "named_values" || c == "named" || c == "topic_fields" || c == "fields") {
        if (!exp.is_object()) {
            res.detail = "named_values expects a JSON object of field -> expected value";
            return res;
        }
        NamedMap nm = collect_named(ans);
        for (auto it = exp.begin(); it != exp.end(); ++it) {
            if (!lookup_expected_named(nm, it.key(), it.value(), abs_tol, rel_tol, res.detail))
                return res;
        }
        res.match = true;
        res.detail = "all named core fields matched oracle";
        return res;
    }

    if (c == "complex_tol" || c == "complex_scalar" || c == "complex") {
        std::vector<cd> e = expected_complex_list(exp);
        cd ev = e.empty() ? cd(0, 0) : e.front();
        std::vector<cd> gv;
        if (ans.is_object() && ans.contains("solution") && ans["solution"].is_string()) {
            gv = complex_values_from_json(ans["solution"]);
        }
        if (gv.empty()) gv = answer_complex_list(ans);
        if (!gv.empty() && close_complex(ev, gv.front(), abs_tol, rel_tol)) {
            res.match = true;
            res.detail = "complex scalar match within tolerance";
        } else {
            res.detail = "complex scalar mismatch: expected " + exp.dump();
        }
        return res;
    }

    if (c == "complex_matrix_tol" || c == "complex_matrix" || c == "cplx_matrix") {
        CMatrix em = expected_cmatrix(exp);
        if (em.empty() && exp.is_string()) {
            parse_complex_matrix_text(exp.get<std::string>(), em);
        }
        if (em.empty()) {
            res.detail = "failed to parse expected complex matrix";
            return res;
        }
        CMatrix gm = extract_got_cmatrix(ans);
        if (gm.empty()) {
            res.detail = "no complex matrix answer extracted from core response";
            return res;
        }
        res.match = cmatrix_equal(em, gm, abs_tol, rel_tol);
        res.detail = res.match ? "complex matrix match within tolerance"
                               : "complex matrix mismatch against expected";
        return res;
    }

    if (c == "complex_vector_tol" || c == "complex_vector" || c == "cplx_vector") {
        std::vector<cd> ev = expected_cvector(exp);
        if (ev.empty() && exp.is_string()) ev = split_complex_string(exp.get<std::string>());
        if (ev.empty()) {
            res.detail = "failed to parse expected complex vector";
            return res;
        }
        std::vector<cd> gv;
        if (!extract_got_cvector(ans, gv)) {
            res.detail = "no complex vector answer extracted from core response";
            return res;
        }
        res.match = cvector_equal(ev, gv, abs_tol, rel_tol);
        res.detail = res.match ? "complex vector match within tolerance"
                               : "complex vector mismatch against expected";
        return res;
    }

    if (c == "decomposition_invariant" || c == "matrix_invariant" || c == "qr_invariant" ||
        c == "svd_invariant" || c == "eigen_invariant" || c == "schur_invariant" ||
        c == "lu_invariant" || c == "polar_invariant") {
        if (c == "qr_invariant" || c == "svd_invariant" || c == "eigen_invariant" ||
            c == "schur_invariant" || c == "lu_invariant" || c == "polar_invariant") {
            json wrapped = exp;
            if (exp.is_array()) wrapped = json{{"op", c.substr(0, c.find('_'))}, {"matrix", exp}};
            res.match = compare_invariant(wrapped, ans, abs_tol, rel_tol, res.detail);
        } else {
            res.match = compare_invariant(exp, ans, abs_tol, rel_tol, res.detail);
        }
        return res;
    }

    if (c.rfind("exact", 0) == 0 || c == "discrete_exact" || c == "bool_exact") {
        res.match = compare_exact(exp, ans, abs_tol, rel_tol, res.detail);
        if (res.match) res.detail = "exact match";
        return res;
    }

    if (c == "root_set" || c == "roots" || c == "root_multiset" || c == "complex_set") {
        auto expected = expected_root_list(exp);
        auto got = answer_complex_list(ans);
        res.match = match_multiset_c(expected, got, abs_tol, rel_tol, res.detail);
        if (res.match) res.detail = "root/complex set match within tolerance";
        return res;
    }

    if (c == "interval_set" || c == "intervals") {
        auto e = expected_intervals(exp);
        std::vector<Interval> a;
        for (const auto& s : candidate_strings(ans)) {
            auto v = parse_intervals(s);
            a.insert(a.end(), v.begin(), v.end());
        }
        double tol = std::max(abs_tol, 1e-9);
        sort_dedupe_intervals(e, abs_tol, rel_tol);
        sort_dedupe_intervals(a, abs_tol, rel_tol);
        if (e.size() != a.size()) {
            res.detail = "interval count mismatch: expected " + std::to_string(e.size()) +
                         ", got " + std::to_string(a.size());
            return res;
        }
        for (size_t i = 0; i < e.size(); ++i) {
            if (!close_num(e[i].lo, a[i].lo, tol, rel_tol) ||
                !close_num(e[i].hi, a[i].hi, tol, rel_tol) ||
                e[i].lo_open != a[i].lo_open || e[i].hi_open != a[i].hi_open) {
                res.detail = "interval mismatch at position " + std::to_string(i);
                return res;
            }
        }
        res.match = true;
        res.detail = "interval set match";
        return res;
    }

    if (c == "matrix_tol" || c == "matrix" || c == "vector_tol" || c == "vector" ||
        c == "point_tol" || c == "point") {
        if (expected_is_complex_matrix(exp)) {
            CMatrix em = expected_cmatrix(exp);
            if (em.empty()) {
                res.detail = "failed to parse expected complex matrix";
                return res;
            }
            CMatrix gm = extract_got_cmatrix(ans);
            if (gm.empty()) {
                res.detail = "no complex matrix answer extracted from core response";
                return res;
            }
            res.match = cmatrix_equal(em, gm, abs_tol, rel_tol);
            res.detail = res.match ? "complex matrix match within tolerance"
                                   : "complex matrix mismatch against expected";
            return res;
        }
        // Complex vector represented as array of [re, im] pairs when the core
        // answer is complex-textual.
        if (expected_is_complex_vector(exp)) {
            bool answer_has_complex = false;
            for (const auto& s : candidate_strings(ans))
                if (has_imaginary_token(s)) {
                    answer_has_complex = true;
                    break;
                }
            if (answer_has_complex) {
                std::vector<cd> ev = expected_cvector(exp);
                if (ev.empty()) {
                    res.detail = "failed to parse expected complex vector";
                    return res;
                }
                std::vector<cd> gv;
                if (!extract_got_cvector(ans, gv)) {
                    res.detail = "no complex vector answer extracted from core response";
                    return res;
                }
                res.match = cvector_equal(ev, gv, abs_tol, rel_tol);
                res.detail = res.match ? "complex vector match within tolerance"
                                       : "complex vector mismatch against expected";
                return res;
            }
        }
        Matrix em;
        if (exp.is_array() && !exp.empty() && exp[0].is_array()) em = parse_expected_matrix(exp);
        if (!em.empty()) {
            auto mats = all_matrices_in(ans);
            for (const auto& m : mats) {
                if (matrix_equal(em, m, abs_tol, rel_tol)) {
                    res.match = true;
                    res.detail = "matrix match within tolerance";
                    return res;
                }
            }
            res.detail = "matrix mismatch: expected " + exp.dump();
            return res;
        }
        std::vector<double> en;
        if (exp.is_array()) {
            for (const auto& x : exp) if (x.is_number()) en.push_back(x.get<double>());
        } else if (exp.is_number()) {
            en.push_back(exp.get<double>());
        }
        NamedMap nm = collect_named(ans);
        // Try direct vector match on named values.
        for (const auto& kv : nm) {
            for (const auto& v : kv.second) {
                if (exp.is_array() && v.is_array() && compare_value_types(exp, v, abs_tol, rel_tol, res.detail)) {
                    res.match = true;
                    res.detail = "vector match within tolerance";
                    return res;
                }
            }
        }
        auto an = answer_numbers(ans);
        if (en.size() == 1) {
            for (double v : an) {
                if (close_num(en[0], v, abs_tol, rel_tol)) {
                    res.match = true;
                    res.detail = "numeric scalar match within tolerance";
                    return res;
                }
            }
            res.detail = "expected " + fmt_num(en[0]) + " not found in core answer";
            return res;
        }
        if (en.size() == an.size()) {
            bool ordered = true;
            for (size_t i = 0; i < en.size(); ++i)
                if (!close_num(en[i], an[i], abs_tol, rel_tol)) { ordered = false; break; }
            if (ordered) { res.match = true; res.detail = "vector match within tolerance"; return res; }
        }
        res.match = match_multiset(en, an, abs_tol, rel_tol, res.detail);
        if (res.match) res.detail = "unordered numeric multiset match within tolerance";
        return res;
    }

    if (c == "symbolic_samples" || c == "expression_samples" ||
        c == "symbolic_samples_up_to_constant") {
        bool up_to_const = (c == "symbolic_samples_up_to_constant");
        auto got_list = expression_candidates(ans);
        if (got_list.empty()) {
            res.detail = "no symbolic expression answer extracted from core response";
            return res;
        }
        struct Sample { std::map<char, double> vars; double value; };
        std::vector<Sample> samples;
        if (exp.is_array()) {
            for (const auto& item : exp) {
                Sample sp;
                if (item.is_object() && item.contains("vars") && item.contains("value")) {
                    for (auto it = item["vars"].begin(); it != item["vars"].end(); ++it)
                        if (it.value().is_number()) sp.vars[it.key()[0]] = it.value().get<double>();
                    sp.value = item["value"].get<double>();
                    samples.push_back(sp);
                } else if (item.is_object() && item.contains("value")) {
                    sp.value = item["value"].get<double>();
                    if (item.contains("x") && item["x"].is_number()) sp.vars['x'] = item["x"].get<double>();
                    samples.push_back(sp);
                } else if (item.is_array() && item.size() == 2 && item[0].is_number() && item[1].is_number()) {
                    sp.vars['x'] = item[0].get<double>();
                    sp.value = item[1].get<double>();
                    samples.push_back(sp);
                }
            }
        }
        if (samples.empty()) {
            res.detail = "expected symbolic_samples must be an array of sample values";
            return res;
        }
        for (const auto& g : got_list) {
            std::vector<double> diffs;
            bool ok = true;
            int used = 0;
            for (const auto& sp : samples) {
                double val = 0;
                if (!eval_symbolic(g, sp.vars, val)) { ok = false; break; }
                if (std::isnan(val) || std::isinf(val)) { ok = false; break; }
                if (up_to_const) {
                    diffs.push_back(sp.value - val);
                    ++used;
                } else if (!close_num(sp.value, val, abs_tol, rel_tol)) {
                    ok = false; break;
                } else ++used;
            }
            if (ok && up_to_const && !diffs.empty()) {
                double d0 = diffs[0];
                for (double d : diffs)
                    if (!close_num(d0, d, std::max(abs_tol, 1e-6), std::max(rel_tol, 1e-6))) { ok = false; break; }
            }
            if (ok && used == static_cast<int>(samples.size())) {
                res.match = true;
                res.detail = up_to_const ? "symbolic expression matches oracle samples up to additive constant"
                                         : "symbolic expression matches oracle samples";
                return res;
            }
        }
        res.detail = "core symbolic expression does not match oracle sample values";
        return res;
    }

    if (c == "symbolic" || c == "expression" || c == "symbolic_equivalent" ||
        c == "symbolic_up_to_constant" || c == "antiderivative" || c == "derivative" ||
        c == "ode_solution" || c == "symbolic_residual") {
        bool up_to_const = (c == "symbolic_up_to_constant" || c == "antiderivative");
        auto expected_list = expected_expression_list(exp);
        if (expected_list.empty()) {
            auto en = std::vector<double>();
            if (exp.is_number()) en.push_back(exp.get<double>());
            else if (exp.is_array()) for (auto& x : exp) if (x.is_number()) en.push_back(x.get<double>());
            auto an = answer_numbers(ans);
            res.match = match_multiset(en, an, abs_tol, rel_tol, res.detail);
            if (res.match) res.detail = "symbolic fallback numeric match";
            return res;
        }
        auto got_list = expression_candidates(ans);
        for (const auto& e : expected_list) {
            bool ok = false;
            for (const auto& g : got_list) {
                if (symbolic_match_one(e, g, up_to_const, abs_tol, rel_tol)) { ok = true; break; }
            }
            if (!ok) {
                res.detail = "expected expression '" + e + "' not equivalent to any core expression";
                return res;
            }
        }
        res.match = true;
        res.detail = up_to_const ? "symbolic equivalence up to additive constant" : "symbolic equivalence match";
        return res;
    }

    if (c == "real_multiset" || c == "numeric_set" || c == "eigenvalues") {
        std::vector<double> en;
        if (exp.is_number()) en.push_back(exp.get<double>());
        else if (exp.is_array()) {
            for (const auto& x : exp) {
                if (x.is_number()) en.push_back(x.get<double>());
                else if (x.is_array() && x.size() == 2 && x[0].is_number() && x[1].is_number()) {
                    // Real part of complex pair expected in real multiset.
                    en.push_back(x[0].get<double>());
                }
            }
        }
        auto an = answer_numbers(ans);
        res.match = match_multiset(en, an, abs_tol, rel_tol, res.detail);
        if (res.match) res.detail = "multiset match within tolerance";
        return res;
    }

    if (c == "distribution_summary" || c == "stat_summary") {
        res.match = compare_hypothesis_or_distribution(exp, ans, abs_tol, rel_tol, res.detail);
        if (res.match) res.detail = "distribution/hypothesis/regression fields matched";
        return res;
    }

    if (c == "vector_calculus" || c == "gradient_field") {
        res.match = compare_vector_calculus(exp, ans, abs_tol, rel_tol, res.detail);
        if (res.match) res.detail = "vector-calculus fields matched within tolerance";
        return res;
    }

    if (c == "eigen_spectrum" || c == "spectrum") {
        res.match = compare_eigen_spectrum(exp, ans, abs_tol, rel_tol, res.detail);
        return res;
    }

    if (c == "special_function" || c == "special_value") {
        res.match = compare_special_function(exp, ans, abs_tol, rel_tol, res.detail);
        return res;
    }

    if (c == "contour_series" || c == "series_structure") {
        res.match = compare_contour_series(exp, ans, abs_tol, rel_tol, res.detail);
        return res;
    }

    if (c == "tensor_tol" || c == "tensor" || c == "multidim_tol") {
        res.match = compare_tensor_tol(exp, ans, abs_tol, rel_tol, res.detail);
        return res;
    }

    // Default: real_tol / numeric scalar / geometry scalar.
    {
        auto en = std::vector<double>();
        if (exp.is_number()) en.push_back(exp.get<double>());
        else if (exp.is_array()) {
            for (const auto& x : exp) {
                if (x.is_number()) en.push_back(x.get<double>());
                else if (x.is_array()) for (const auto& y : x) if (y.is_number()) en.push_back(y.get<double>());
            }
        }
        if (en.empty()) {
            res.match = compare_exact(exp, ans, abs_tol, rel_tol, res.detail);
            return res;
        }
        // Restrict fallback extraction to the direct answer payload (solution,
        // canonical_result, result_expr, value, ...) rather than scanning all
        // named `functions` entries, to avoid matching an unrelated field.
        json direct = json::object();
        if (ans.is_object()) {
            for (const char* key : {"solution", "canonical_result", "result_expr",
                                    "simplified_result", "value", "result", "expression"}) {
                if (ans.contains(key) && !ans[key].is_null()) direct[key] = ans[key];
            }
            if (ans.contains("finite_solutions")) direct["finite_solutions"] = ans["finite_solutions"];
        } else if (ans.is_string()) {
            direct = ans;
        }
        // Direct scalar solution first.
        if (en.size() == 1 && ans.is_object() && ans.contains("solution")) {
            json pv = ans["solution"].is_string() ? parse_value(ans["solution"].get<std::string>())
                                                  : ans["solution"];
            std::string d;
            if ((pv.is_number() || pv.is_array()) &&
                compare_value_types(exp.is_number() ? exp : json(en[0]), pv, abs_tol, rel_tol, d)) {
                res.match = true;
                res.detail = "numeric scalar match within tolerance";
                return res;
            }
        }
        // If solution is an assignment with a scalar RHS, use that assignment
        // only (solution.plain / direct result expressions), not functions.
        auto direct_numbers = answer_numbers(direct);
        if (en.size() == 1) {
            // Accept only a unique direct numeric value, to avoid arbitrary
            // multi-number flattening.
            std::vector<double> uniq;
            for (double v : direct_numbers) {
                bool seen = false;
                for (double u : uniq)
                    if (close_num(u, v, std::max(abs_tol, 1e-12), std::max(rel_tol, 1e-12))) { seen = true; break; }
                if (!seen) uniq.push_back(v);
            }
            if (uniq.size() > 1) {
                // Look for an assignment whose RHS evaluates to a single scalar in solution text.
                json only_solution = json::object();
                if (ans.is_object() && ans.contains("solution")) only_solution["solution"] = ans["solution"];
                auto sol_nums = answer_numbers(only_solution);
                std::vector<double> sol_uniq;
                for (double v : sol_nums) {
                    bool seen = false;
                    for (double u : sol_uniq)
                        if (close_num(u, v, std::max(abs_tol, 1e-12), std::max(rel_tol, 1e-12))) { seen = true; break; }
                    if (!seen) sol_uniq.push_back(v);
                }
                if (sol_uniq.size() == 1) uniq = sol_uniq;
            }
            if (uniq.size() == 1 && close_num(en[0], uniq[0], abs_tol, rel_tol)) {
                res.match = true;
                res.detail = "numeric scalar match within tolerance";
                return res;
            }
            if (uniq.size() <= 1) {
                res.detail = "expected " + fmt_num(en[0]) + " not found in direct core answer";
                return res;
            }
            // Multiple direct values (e.g. solution.plain listing a vector):
            // match one component only if the solution itself is a vector/point.
            if (match_multiset(en, direct_numbers, abs_tol, rel_tol, res.detail)) {
                res.match = true;
                res.detail = "numeric scalar present in direct answer values";
                return res;
            }
            return res;
        }
        if (direct_numbers.empty()) {
            res.detail = "no numeric answer extracted from core response";
            return res;
        }
        if (en.size() <= direct_numbers.size()) {
            for (size_t off = 0; off + en.size() <= direct_numbers.size(); ++off) {
                bool ok = true;
                for (size_t i = 0; i < en.size(); ++i)
                    if (!close_num(en[i], direct_numbers[off + i], abs_tol, rel_tol)) { ok = false; break; }
                if (ok) {
                    res.match = true;
                    res.detail = "numeric vector match within tolerance";
                    return res;
                }
            }
        }
        if (match_multiset(en, direct_numbers, abs_tol, rel_tol, res.detail)) {
            res.match = true;
            res.detail = "numeric multiset match within tolerance";
            return res;
        }
        return res;
    }

}


} // namespace answer_compare
