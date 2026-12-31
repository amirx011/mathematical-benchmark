// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_structured.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

// ---------------------------------------------------------------------------
// Structured domain comparators
// ---------------------------------------------------------------------------

bool compare_named_fields(const json& exp, const json& ans, double abs_tol, double rel_tol,
                          std::string& detail) {
    if (!exp.is_object()) {
        detail = "structured comparator expects an expected JSON object";
        return false;
    }
    NamedMap nm = collect_named(ans);
    std::string last;
    if (ans.is_object()) {
        if (ans.contains("fields") && ans["fields"].is_object()) {
            std::string d;
            if (compare_value_types(exp, ans["fields"], abs_tol, rel_tol, d)) return true;
            last = "fields: " + d;
        }
        std::string d;
        if (compare_value_types(exp, ans, abs_tol, rel_tol, d)) return true;
        last = d;
    }
    bool all = true;
    for (auto it = exp.begin(); it != exp.end(); ++it) {
        if (!lookup_expected_named(nm, it.key(), it.value(), abs_tol, rel_tol, last)) {
            all = false;
            break;
        }
    }
    if (all) return true;
    detail = last.empty() ? "structured answer fields did not match expected object" : last;
    return false;
}

bool compare_hypothesis_or_distribution(const json& exp, const json& ans,
                                        double abs_tol, double rel_tol,
                                        std::string& detail) {
    if (!exp.is_object()) {
        detail = "distribution_summary expects a JSON object of expected fields";
        return false;
    }
    return compare_named_fields(exp, ans, abs_tol, rel_tol, detail);
}

bool compare_vector_calculus(const json& exp, const json& ans, double abs_tol, double rel_tol,
                             std::string& detail) {
    if (exp.is_object()) {
        return compare_named_fields(exp, ans, abs_tol, rel_tol, detail);
    }
    // Scalar/array vector-calculus payloads fall back to tolerant numeric matching.
    if (compare_exact(exp, ans, abs_tol, rel_tol, detail)) return true;
    detail = "vector_calculus expected object or numeric tensor not matched";
    return false;
}

bool compare_eigen_spectrum(const json& exp, const json& ans, double abs_tol, double rel_tol,
                            std::string& detail) {
    bool has_eigen = false;
    json eigen_value = exp;
    json rest = json::object();
    if (exp.is_object()) {
        rest = exp;
        if (exp.contains("eigenvalues")) {
            eigen_value = exp["eigenvalues"];
            has_eigen = true;
            rest.erase("eigenvalues");
        } else if (exp.contains("spectrum")) {
            eigen_value = exp["spectrum"];
            has_eigen = true;
            rest.erase("spectrum");
        }
    } else if (exp.is_array() || exp.is_number()) {
        has_eigen = true;
    }
    if (!has_eigen) return compare_named_fields(exp, ans, abs_tol, rel_tol, detail);
    json ev = eigen_value;
    if (ev.is_object()) {
        if (ev.contains("__multiset__")) ev = ev["__multiset__"];
        else if (ev.contains("__set__")) ev = ev["__set__"];
        else if (ev.contains("value")) ev = ev["value"];
    }
    std::vector<cd> expected = expected_root_list(ev);
    std::vector<cd> got = answer_complex_list(ans);
    if (got.empty()) {
        NamedMap nm = collect_named(ans);
        const auto* vals = find_named_all(nm, "eigenvalues");
        if (vals) {
            for (const auto& v : *vals) {
                auto sub = expected_root_list(v.is_object() && v.contains("value")
                                                  ? v["value"] : v);
                if (!sub.empty()) { got = sub; break; }
            }
        }
    }
    std::string md;
    if (!match_multiset_c(expected, got, abs_tol, rel_tol, md)) {
        detail = "eigenvalue spectrum mismatch: " + md;
        return false;
    }
    if (rest.is_object() && !rest.empty()) {
        if (!compare_named_fields(rest, ans, abs_tol, rel_tol, detail)) return false;
    }
    detail = "eigenvalue spectrum matches as unordered complex multiset";
    return true;
}

bool compare_special_function(const json& exp, const json& ans, double abs_tol, double rel_tol,
                              std::string& detail) {
    if (exp.is_object()) {
        if (exp.contains("value") && exp.contains("derivative")) {
            return compare_named_fields(exp, ans, abs_tol, rel_tol, detail);
        }
        return compare_named_fields(exp, ans, abs_tol, rel_tol, detail);
    }
    if (exp.is_array() || exp.is_number() || exp.is_string()) {
        if (compare_exact(exp, ans, abs_tol, rel_tol, detail)) {
            detail = "special-function value matched within tolerance";
            return true;
        }
        detail = "special-function answer did not match expected value";
        return false;
    }
    detail = "special_function expects a numeric, array, or object oracle value";
    return false;
}

bool compare_contour_series(const json& exp, const json& ans, double abs_tol, double rel_tol,
                            std::string& detail) {
    if (exp.is_object()) {
        return compare_named_fields(exp, ans, abs_tol, rel_tol, detail);
    }
    if (exp.is_array() || exp.is_number() || exp.is_string()) {
        if (compare_exact(exp, ans, abs_tol, rel_tol, detail)) {
            detail = "contour/series value matched within tolerance";
            return true;
        }
        detail = "contour/series answer did not match expected value";
        return false;
    }
    detail = "contour_series expects an object, array, or scalar oracle value";
    return false;
}

bool compare_nested_numeric(const json& exp, const json& got, double abs_tol, double rel_tol,
                            std::string& detail) {
    if (exp.is_number()) {
        if (got.is_number()) {
            if (close_num(exp.get<double>(), got.get<double>(), abs_tol, rel_tol)) return true;
            detail = "expected " + fmt_num(exp.get<double>()) + ", got " +
                     fmt_num(got.get<double>());
            return false;
        }
        if (got.is_string()) {
            double v = 0;
            if (eval_expr_strict(got.get<std::string>(), nullptr, v) &&
                close_num(exp.get<double>(), v, abs_tol, rel_tol)) {
                return true;
            }
            detail = "expected numeric component " + fmt_num(exp.get<double>()) +
                     ", got " + got.dump();
            return false;
        }
        if (got.is_array() && got.size() == 1)
            return compare_nested_numeric(exp, got[0], abs_tol, rel_tol, detail);
        detail = "expected numeric tensor component, got " + got.dump();
        return false;
    }
    if (exp.is_array()) {
        if (!got.is_array() || got.size() != exp.size()) {
            detail = "tensor shape mismatch: expected length " +
                     std::to_string(exp.size()) + ", got " +
                     (got.is_array() ? std::to_string(got.size()) : std::string("non-array"));
            return false;
        }
        for (size_t i = 0; i < exp.size(); ++i) {
            if (!compare_nested_numeric(exp[i], got[i], abs_tol, rel_tol, detail)) {
                detail = "index " + std::to_string(i) + ": " + detail;
                return false;
            }
        }
        return true;
    }
    if (exp.is_object()) {
        if (exp.size() == 1 && exp.contains("value"))
            return compare_nested_numeric(exp["value"], got, abs_tol, rel_tol, detail);
        std::string kind;
        if (is_unordered_marker(exp, kind))
            return compare_unordered_marker(exp, got, abs_tol, rel_tol, detail);
        if (got.is_object()) {
            for (auto it = exp.begin(); it != exp.end(); ++it) {
                if (!got.contains(it.key())) {
                    detail = "missing tensor component '" + it.key() + "'";
                    return false;
                }
                if (!compare_nested_numeric(it.value(), got[it.key()], abs_tol, rel_tol, detail))
                    return false;
            }
            return true;
        }
        return compare_value_types(exp, got, abs_tol, rel_tol, detail);
    }
    return compare_value_types(exp, got, abs_tol, rel_tol, detail);
}

bool parse_tensor_candidate(const json& raw, json& out) {
    if (raw.is_array() || raw.is_number() || raw.is_boolean()) {
        out = raw;
        return true;
    }
    if (raw.is_string()) {
        std::string s = trim(raw.get<std::string>());
        if (s.empty()) return false;
        if (s.front() == '[' || s.front() == '{') {
            try {
                out = json::parse(s);
                return true;
            } catch (...) {
                (void)0;
            }
        }
        double v = 0;
        if (eval_expr_strict(s, nullptr, v)) {
            out = v;
            return true;
        }
        std::vector<std::vector<double>> m;
        if (parse_matrix_text(s, m)) {
            json j = json::array();
            for (const auto& row : m) j.push_back(row);
            out = j;
            return true;
        }
        std::vector<double> vec;
        if (parse_vector_text(s, vec)) {
            out = vec;
            return true;
        }
        return false;
    }
    if (raw.is_object()) {
        out = raw;
        return true;
    }
    return false;
}

bool compare_tensor_tol(const json& exp, const json& ans, double abs_tol, double rel_tol,
                        std::string& detail) {
    json expected = exp;
    if (expected.is_object() && expected.size() == 1 &&
        (expected.contains("components") || expected.contains("value") ||
         expected.contains("tensor"))) {
        expected = expected.contains("components") ? expected["components"] : expected.value("tensor", expected["value"]);
    }
    std::vector<json> candidates;
    auto add_candidate = [&](const json& raw) {
        json parsed;
        if (!parse_tensor_candidate(raw, parsed)) return;
        if (parsed.is_array() || parsed.is_number() || parsed.is_string() || parsed.is_object()) {
            bool duplicate = false;
            for (const auto& c : candidates)
                if (c == parsed) { duplicate = true; break; }
            if (!duplicate) candidates.push_back(parsed);
        }
    };
    if (ans.is_array() || ans.is_number() || ans.is_string()) add_candidate(ans);
    if (ans.is_object()) {
        for (const char* key : {"solution", "canonical_result", "result_expr", "value",
                                "result", "components", "tensor", "matrix", "expression",
                                "fields"}) {
            if (ans.contains(key) && !ans[key].is_null()) add_candidate(ans[key]);
        }
        if (ans.contains("candidates") && ans["candidates"].is_array())
            for (const auto& c : ans["candidates"]) add_candidate(c);
        if (ans.contains("finite_solutions") && ans["finite_solutions"].is_array())
            add_candidate(ans["finite_solutions"]);
    }
    if (ans.is_object() && ans.contains("fields") && ans["fields"].is_object()) {
        const auto& f = ans["fields"];
        for (const char* key : {"value", "components", "tensor", "matrix", "result"}) {
            if (f.contains(key)) add_candidate(f[key]);
        }
    }
    std::string last;
    for (const auto& candidate : candidates) {
        if (candidate.is_object() && !expected.is_object()) {
            for (const char* key : {"value", "components", "tensor", "matrix", "result"}) {
                if (candidate.contains(key)) {
                    std::string d;
                    if (compare_nested_numeric(expected, candidate[key], abs_tol, rel_tol, d)) {
                        detail = "tensor elements match within tolerance";
                        return true;
                    }
                    last = d;
                }
            }
        }
        std::string d;
        if (compare_nested_numeric(expected, candidate, abs_tol, rel_tol, d)) {
            detail = "tensor elements match within tolerance";
            return true;
        }
        last = d;
    }
    detail = last.empty() ? "no tensor answer extracted from core response" : last;
    return false;
}

} // namespace detail
} // namespace answer_compare
