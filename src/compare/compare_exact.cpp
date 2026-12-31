// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_exact.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

bool compare_exact_scalar(const json& exp, const json& got, double abs_tol, double rel_tol,
                          std::string& detail);
bool compare_value_types(const json& exp, const json& got, double abs_tol, double rel_tol,
                         std::string& detail);

// Structured unordered markers: {"__set__": [...]} ignores order, and
// {"__multiset__": [...]} ignores order while preserving multiplicity.
bool is_unordered_marker(const json& exp, std::string& kind) {
    if (!exp.is_object() || exp.size() != 1) return false;
    if (exp.contains("__set__") && exp["__set__"].is_array()) {
        kind = "set";
        return true;
    }
    if (exp.contains("__multiset__") && exp["__multiset__"].is_array()) {
        kind = "multiset";
        return true;
    }
    return false;
}

bool compare_unordered_marker(const json& exp, const json& got, double abs_tol, double rel_tol,
                              std::string& detail) {
    std::string kind;
    if (!is_unordered_marker(exp, kind)) return false;
    json e = exp.contains("__set__") ? exp["__set__"] : exp["__multiset__"];
    json g = got;
    if (g.is_string()) {
        std::string s = trim(g.get<std::string>());
        if (s.size() >= 2 && (s.front() == '[' || s.front() == '{')) {
            try { g = json::parse(s); } catch (...) { g = got; }
        }
    }
    std::string got_kind;
    if (is_unordered_marker(g, got_kind))
        g = g.contains("__set__") ? g["__set__"] : g["__multiset__"];
    if (!g.is_array()) {
        detail = "expected " + kind + " marker, got non-array " + got.dump();
        return false;
    }
    if (kind == "set") {
        // Set semantics: duplicates in either collection collapse. Deduplicate
        // with the same tolerance-aware equivalence used for element matching
        // so values differing only within abs/rel tolerance count as one item.
        auto dedup = [&](const json& arr) {
            std::vector<json> out;
            for (const auto& x : arr) {
                bool duplicate = false;
                for (const auto& y : out) {
                    std::string d;
                    if (compare_value_types(y, x, abs_tol, rel_tol, d)) {
                        duplicate = true;
                        break;
                    }
                }
                if (!duplicate) out.push_back(x);
            }
            return out;
        };
        auto e2 = dedup(e);
        auto g2 = dedup(g);
        if (e2.size() != g2.size()) {
            detail = "set size mismatch: expected " + std::to_string(e2.size()) +
                     ", got " + std::to_string(g2.size());
            return false;
        }
        const size_t n = e2.size();
        std::vector<std::vector<size_t>> adj(n);
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                std::string d;
                if (compare_value_types(e2[i], g2[j], abs_tol, rel_tol, d)) adj[i].push_back(j);
            }
        }
        std::vector<int> match(n, -1);
        std::function<bool(size_t, std::vector<char>&)> dfs = [&](size_t i, std::vector<char>& seen) {
            for (size_t j : adj[i]) {
                if (seen[j]) continue;
                seen[j] = 1;
                if (match[j] < 0 || dfs(static_cast<size_t>(match[j]), seen)) {
                    match[j] = static_cast<int>(i);
                    return true;
                }
            }
            return false;
        };
        for (size_t i = 0; i < n; ++i) {
            std::vector<char> seen(n, 0);
            if (!dfs(i, seen)) {
                detail = "set element " + std::to_string(i) + " has no unordered match";
                return false;
            }
        }
        return true;
    }
    // Multiset semantics: order ignored, multiplicity preserved.
    if (e.size() != g.size()) {
        detail = "multiset size mismatch: expected " + std::to_string(e.size()) +
                 ", got " + std::to_string(g.size());
        return false;
    }
    const size_t n = e.size();
    std::vector<std::vector<size_t>> adj(n);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            std::string d;
            if (compare_value_types(e[i], g[j], abs_tol, rel_tol, d)) adj[i].push_back(j);
        }
    }
    std::vector<int> match(n, -1);
    std::function<bool(size_t, std::vector<char>&)> dfs = [&](size_t i, std::vector<char>& seen) {
        for (size_t j : adj[i]) {
            if (seen[j]) continue;
            seen[j] = 1;
            if (match[j] < 0 || dfs(static_cast<size_t>(match[j]), seen)) {
                match[j] = static_cast<int>(i);
                return true;
            }
        }
        return false;
    };
    for (size_t i = 0; i < n; ++i) {
        std::vector<char> seen(n, 0);
        if (!dfs(i, seen)) {
            detail = "multiset element " + std::to_string(i) + " has no unordered match";
            return false;
        }
    }
    return true;
}

bool compare_value_types(const json& exp, const json& got, double abs_tol, double rel_tol,
                         std::string& detail) {
    // Structured unordered collections must be handled before generic objects.
    {
        std::string kind;
        if (is_unordered_marker(exp, kind)) {
            return compare_unordered_marker(exp, got, abs_tol, rel_tol, detail);
        }
        // If the expected value is a container and the core answer carries it as
        // serialized JSON text, parse it for recursive comparison.
        if (exp.is_object() && got.is_string()) {
            std::string s = trim(got.get<std::string>());
            if (s.size() >= 2 && s.front() == '{') {
                try {
                    json parsed = json::parse(s);
                    if (parsed.is_object()) {
                        return compare_value_types(exp, parsed, abs_tol, rel_tol, detail);
                    }
                } catch (...) {
                    (void)0;
                }
            }
        }
    }
    if (exp.is_null()) {
        if (got.is_null()) return true;
        detail = "expected null, got " + got.dump();
        return false;
    }
    // Complex matrix expected (rows -> cols -> pair/string).
    if (expected_is_complex_matrix(exp)) {
        CMatrix em = expected_cmatrix(exp);
        if (em.empty() && got.is_string()) {
            detail = "expected complex matrix contains an unparseable cell";
            return false;
        }
        CMatrix gm;
        if (got.is_string()) {
            std::string gs = got.get<std::string>();
            size_t pos = gs.find("[[");
            if (pos == std::string::npos) pos = gs.find("\\begin{");
            if (pos != std::string::npos && parse_complex_matrix_text(gs.substr(pos), gm)) {
                if (cmatrix_equal(em, gm, abs_tol, rel_tol)) return true;
                detail = "complex matrix mismatch";
                return false;
            }
        } else if (got.is_array()) {
            // Compare structural pair matrices recursively.
            if (got.size() == exp.size()) {
                bool ok = true;
                for (size_t i = 0; i < exp.size() && ok; ++i) {
                    if (!got[i].is_array() || got[i].size() != exp[i].size()) { ok = false; break; }
                    for (size_t j = 0; j < exp[i].size(); ++j) {
                        auto ez = expected_cell_complex(exp[i][j]);
                        if (!ez) { ok = false; break; }
                        cd e = *ez;
                        cd g(0, 0);
                        if (got[i][j].is_number()) g = cd(got[i][j].get<double>(), 0);
                        else if (is_num_pair(got[i][j]))
                            g = cd(got[i][j][0].get<double>(), got[i][j][1].get<double>());
                        else if (got[i][j].is_string()) {
                            if (!eval_complex_expr(got[i][j].get<std::string>(), g)) { ok = false; break; }
                        } else { ok = false; break; }
                        if (!close_complex(e, g, abs_tol, rel_tol)) { ok = false; break; }
                    }
                }
                if (ok) return true;
            }
        }
        detail = "expected complex matrix " + exp.dump() + " not matched by core answer";
        return false;
    }
    // Expected complex vector (array of pairs) against a complex string/answer.
    if (expected_is_complex_vector(exp) && got.is_string()) {
        std::string gs = got.get<std::string>();
        bool has_complex = has_imaginary_token(gs);
        std::vector<cd> ev = expected_cvector(exp);
        if (ev.empty()) {
            detail = "expected complex vector contains an unparseable cell";
            return false;
        }
        std::vector<cd> gv;
        std::string t = trim(gs);
        size_t eq = find_top_eq(t);
        if (eq != std::string::npos) t = trim(t.substr(eq + 1));
        // Keep only the leading bracketed/parenthesized vector, dropping any
        // trailing ", residual = ..." text from the core solution line.
        if (t.size() >= 2 && (t.front() == '(' || t.front() == '[')) {
            char open = t.front();
            char close = open == '[' ? ']' : ')';
            int depth = 0;
            for (size_t i = 0; i < t.size(); ++i) {
                if (t[i] == open) ++depth;
                else if (t[i] == close && --depth == 0) {
                    t = trim(t.substr(0, i + 1));
                    break;
                }
            }
        }
        bool parsed = false;
        if (t.size() >= 2 && ((t.front() == '(' && t.back() == ')') ||
                              (t.front() == '[' && t.back() == ']'))) {
            std::string inner = t.substr(1, t.size() - 2);
            std::string sep = inner.find(';') != std::string::npos ? ";" : ",";
            auto cells = split_top(inner, sep);
            parsed = !cells.empty();
            for (auto& cell : cells) {
                cd z;
                if (!eval_complex_cell(cell, z)) { parsed = false; break; }
                gv.push_back(z);
            }
        }
        if (parsed) {
            if (cvector_equal(ev, gv, abs_tol, rel_tol)) return true;
            detail = "complex vector mismatch";
            return false;
        }
        if (has_complex) {
            detail = "complex vector mismatch";
            return false;
        }
    }
    // Pair expected vs complex string answer.
    if (is_num_pair(exp) && got.is_string() && has_imaginary_token(got.get<std::string>())) {
        cd g;
        if (eval_complex_expr(got.get<std::string>(), g)) {
            cd e(exp[0].get<double>(), exp[1].get<double>());
            if (close_complex(e, g, abs_tol, rel_tol)) return true;
            detail = "complex scalar mismatch";
            return false;
        }
    }
    // Complex scalar strings.
    if ((exp.is_string() || exp.is_number()) && got.is_string()) {
        std::string es = exp.is_string() ? exp.get<std::string>() : fmt_num(exp.get<double>());
        std::string gs = got.get<std::string>();
        bool maybe_complex = has_imaginary_token(es) || has_imaginary_token(gs);
        if (maybe_complex) {
            cd e, g;
            if (eval_complex_expr(es, e) && eval_complex_expr(gs, g)) {
                if (close_complex(e, g, abs_tol, rel_tol)) return true;
                detail = "complex scalar mismatch";
                return false;
            }
        }
    }
    // Pair notation "(re, im)" or complex values among strings.
    if (exp.is_string() && got.is_string()) {
        std::string es = exp.get<std::string>();
        std::string gs = got.get<std::string>();
        if ((es.find('(') == 0 && es.find(',') != std::string::npos) ||
            (gs.find('(') == 0 && gs.find(',') != std::string::npos)) {
            cd e, g;
            if (eval_complex_expr(es, e) || eval_complex_expr(gs, g)) {
                // Only apply when one side is a pair-style complex value.
                bool epair = es.size() >= 2 && es.front() == '(' && es.back() == ')' &&
                             split_top(trim(es.substr(1, es.size() - 2)), ",").size() == 2;
                bool gpair = gs.size() >= 2 && gs.front() == '(' && gs.back() == ')' &&
                             split_top(trim(gs.substr(1, gs.size() - 2)), ",").size() == 2;
                if (epair || gpair) {
                    cd e2, g2;
                    if (eval_complex_cell(es, e2) && eval_complex_cell(gs, g2) &&
                        close_complex(e2, g2, abs_tol, rel_tol)) return true;
                }
            }
        }
    }
    if (exp.is_number()) {
        const double expected_value = exp.get<double>();
        if (got.is_number()) {
            const double got_value = got.get<double>();
            if (close_num(expected_value, got_value, abs_tol, rel_tol)) return true;
            detail = "expected number " + fmt_num(expected_value) + ", got " +
                     fmt_num(got_value);
            return false;
        }
        if (got.is_string()) {
            double v = 0;
            if (eval_expr_strict(got.get<std::string>(), nullptr, v)) {
                if (close_num(expected_value, v, abs_tol, rel_tol)) return true;
                detail = "expected number " + fmt_num(expected_value) + ", got " +
                         fmt_num(v) + " (from " + got.dump() + ")";
                return false;
            }
        }
        if (got.is_array() && got.size() == 1) return compare_value_types(exp, got[0], abs_tol, rel_tol, detail);
        detail = "expected number " + fmt_num(expected_value) + ", got " + got.dump();
        return false;
    }
    if (exp.is_boolean()) {
        if (got.is_boolean()) return exp.get<bool>() == got.get<bool>();
        if (got.is_string()) {
            std::string s = lower(trim(got.get<std::string>()));
            if (exp.get<bool>()) return s == "yes" || s == "true";
            return s == "no" || s == "false";
        }
        detail = "expected boolean";
        return false;
    }
    if (exp.is_string()) {
        std::string es = trim(exp.get<std::string>());
        if (got.is_string()) {
            std::string gs = trim(got.get<std::string>());
            if (es == gs) return true;
            if (lower(squeeze_ws(es)) == lower(squeeze_ws(gs))) return true;
            double ev = 0, gv = 0;
            if (eval_expr_strict(es, nullptr, ev) && eval_expr_strict(gs, nullptr, gv)) {
                if (close_num(ev, gv, abs_tol, rel_tol)) return true;
                detail = "expected number " + fmt_num(ev) + " (from '" + es +
                         "'), got " + fmt_num(gv) + " (from '" + gs + "')";
                return false;
            }
        } else if (got.is_number()) {
            double ev = 0;
            const double gv = got.get<double>();
            if (eval_expr_strict(es, nullptr, ev)) {
                if (close_num(ev, gv, abs_tol, rel_tol)) return true;
                detail = "expected number " + fmt_num(ev) + " (from '" + es +
                         "'), got " + fmt_num(gv);
                return false;
            }
        } else if (got.is_boolean()) {
            std::string ls = lower(es);
            if (ls == "yes" || ls == "true") return got.get<bool>();
            if (ls == "no" || ls == "false") return !got.get<bool>();
        }
        detail = "expected string '" + es + "', got " + got.dump();
        return false;
    }
    if (exp.is_array()) {
        if (got.is_array()) {
            if (exp.size() != got.size()) {
                detail = "array length mismatch: expected " + std::to_string(exp.size()) +
                         ", got " + std::to_string(got.size());
                return false;
            }
            for (size_t i = 0; i < exp.size(); ++i) {
                if (!compare_value_types(exp[i], got[i], abs_tol, rel_tol, detail)) {
                    detail = "array element " + std::to_string(i) + ": " + detail;
                    return false;
                }
            }
            return true;
        }
        // Allow a scalar expected array member? No: shape mismatch.
        detail = "expected array, got " + got.dump();
        return false;
    }
    if (exp.is_object()) {
        if (exp.size() == 1 && exp.contains("value"))
            return compare_value_types(exp["value"], got, abs_tol, rel_tol, detail);
        json g = got;
        if (g.is_string()) {
            std::string s = trim(g.get<std::string>());
            if (s.size() >= 2 && s.front() == '{') {
                try {
                    json parsed = json::parse(s);
                    if (parsed.is_object()) g = parsed;
                } catch (...) {
                    (void)0;
                }
            }
        }
        if (!g.is_object()) {
            detail = "expected structured object " + exp.dump() + ", got " + got.dump();
            return false;
        }
        // Structured objects use recursive partial-key matching: every key in
        // the expected object must be present in the answer object and match.
        for (auto it = exp.begin(); it != exp.end(); ++it) {
            if (!g.contains(it.key())) {
                detail = "missing object key '" + it.key() + "'";
                return false;
            }
            std::string d;
            if (!compare_value_types(it.value(), g[it.key()], abs_tol, rel_tol, d)) {
                detail = "object key '" + it.key() + "': " + d;
                return false;
            }
        }
        return true;
    }
    return false;
}

bool compare_exact_scalar(const json& exp, const json& got, double abs_tol, double rel_tol,
                          std::string& detail) {
    return compare_value_types(exp, got, abs_tol, rel_tol, detail);
}

bool lookup_expected_named(const NamedMap& nm, const std::string& key, const json& exp_val,
                           double abs_tol, double rel_tol, std::string& detail);

bool compare_exact(const json& exp, const json& ans, double abs_tol, double rel_tol, std::string& detail) {
    if (exp.is_number() || exp.is_boolean() || exp.is_string()) {
        NamedMap nm = collect_named(ans);
        // Direct solution/value match first.
        if (ans.is_object()) {
            for (const char* key : {"solution", "canonical_result", "result_expr", "simplified_result", "value"}) {
                if (ans.contains(key) && !ans[key].is_null()) {
                    const json& v = ans[key];
                    std::string d;
                    if (v.is_number() || v.is_boolean() || v.is_string()) {
                        if (compare_value_types(exp, v, abs_tol, rel_tol, d)) return true;
                    }
                }
            }
        }
        // Try single-number candidates.
        if (exp.is_number()) {
            auto nums = answer_numbers(ans);
            for (double v : nums)
                if (close_num(exp.get<double>(), v, abs_tol, rel_tol)) return true;
            detail = "expected " + fmt_num(exp.get<double>()) + ", core answer numbers: ";
            for (size_t i = 0; i < nums.size(); ++i) {
                if (i) detail += ", ";
                detail += fmt_num(nums[i]);
            }
            return false;
        }
        // Search named values for a matching value (string/boolean/string-numeric).
        for (const auto& kv : nm) {
            for (const auto& v : kv.second) {
                std::string d;
                if (compare_value_types(exp, v, abs_tol, rel_tol, d)) return true;
            }
        }
        if (exp.is_string()) {
            std::string e = exp.get<std::string>();
            for (const auto& s : candidate_strings(ans)) {
                if (trim(s) == trim(e) || squeeze_ws(s) == squeeze_ws(e)) return true;
                if (lower(squeeze_ws(s)) == lower(squeeze_ws(e))) return true;
            }
        }
        detail = "expected value " + exp.dump() + " not found in core answer";
        return false;
    }
    if (exp.is_array()) {
        // If matrix-like, try matrix comparator behavior.
        bool matrix_like = !exp.empty() && exp[0].is_array();
        if (matrix_like) {
            Matrix em = parse_expected_matrix(exp);
            NamedMap nm = collect_named(ans);
            // Check named arrays directly.
            for (const auto& kv : nm)
                for (const auto& v : kv.second)
                    if (compare_value_types(exp, v, abs_tol, rel_tol, detail)) return true;
            auto mats = all_matrices_in(ans);
            for (const auto& m : mats)
                if (matrix_equal(em, m, abs_tol, rel_tol)) return true;
            detail = "expected matrix " + exp.dump() + " not matched by core answer";
            return false;
        }
        // Vector/array: try named arrays and answer_numbers ordered/multiset.
        NamedMap nm = collect_named(ans);
        for (const auto& kv : nm)
            for (const auto& v : kv.second)
                if (compare_value_types(exp, v, abs_tol, rel_tol, detail)) return true;
        auto en = std::vector<double>();
        for (const auto& x : exp) if (x.is_number()) en.push_back(x.get<double>());
        auto an = answer_numbers(ans);
        if (en.size() == an.size()) {
            bool ordered = true;
            for (size_t i = 0; i < en.size(); ++i)
                if (!close_num(en[i], an[i], abs_tol, rel_tol)) { ordered = false; break; }
            if (ordered) return true;
        }
        if (!en.empty()) return match_multiset(en, an, abs_tol, rel_tol, detail);
        detail = "expected array not matched in core answer";
        return false;
    }
    if (exp.is_object()) {
        if (exp.size() == 1 && exp.contains("value"))
            return compare_exact(exp["value"], ans, abs_tol, rel_tol, detail);
        if (exp.size() == 1 && exp.contains("expr"))
            return compare_exact(exp["expr"], ans, abs_tol, rel_tol, detail);
        std::string kind;
        if (is_unordered_marker(exp, kind)) {
            std::string last;
            if (ans.is_object()) {
                if (ans.contains("fields") && ans["fields"].is_object()) {
                    std::string d;
                    if (compare_value_types(exp, ans["fields"], abs_tol, rel_tol, d)) return true;
                    last = d;
                }
                std::string d;
                if (compare_value_types(exp, ans, abs_tol, rel_tol, d)) return true;
                last = d;
            }
            NamedMap nm = collect_named(ans);
            for (const auto& kv : nm) {
                for (const auto& v : kv.second) {
                    std::string d;
                    if (compare_value_types(exp, v, abs_tol, rel_tol, d)) return true;
                    last = d;
                }
            }
            detail = "expected " + kind + " marker not matched: " + last;
            return false;
        }
        // Structured JSON object: compare against answer fields (or the answer
        // object itself) with recursive partial-key matching, and fall back to
        // named-field lookup for adapters that expose fields at top level.
        NamedMap nm = collect_named(ans);
        std::string last;
        if (ans.is_object()) {
            if (ans.contains("fields") && ans["fields"].is_object()) {
                std::string d;
                if (compare_value_types(exp, ans["fields"], abs_tol, rel_tol, d)) return true;
                last = d;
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
        detail = "expected structured JSON object not matched: " + last;
        return false;
    }
    detail = "unsupported expected JSON type";
    return false;
}

} // namespace detail
} // namespace answer_compare
