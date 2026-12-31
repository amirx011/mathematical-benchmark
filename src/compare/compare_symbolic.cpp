// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_symbolic.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

// ---------------------------------------------------------------------------
// Symbolic equivalence
// ---------------------------------------------------------------------------

std::vector<std::string> expected_expression_list(const json& exp) {
    std::vector<std::string> out;
    if (exp.is_string()) out.push_back(exp.get<std::string>());
    else if (exp.is_array()) {
        for (const auto& x : exp) if (x.is_string()) out.push_back(x.get<std::string>());
    } else if (exp.is_object() && exp.contains("expr") && exp["expr"].is_string()) {
        out.push_back(exp["expr"].get<std::string>());
    }
    return out;
}

std::vector<char> free_variables(const std::string& expr) {
    std::set<char> found;
    for (size_t i = 0; i < expr.size();) {
        const unsigned char c = static_cast<unsigned char>(expr[i]);
        if (std::isalpha(c) || c == '_') {
            size_t j = i + 1;
            while (j < expr.size() &&
                   (std::isalnum(static_cast<unsigned char>(expr[j])) || expr[j] == '_'))
                ++j;
            const size_t next = j;
            if (j - i == 1) {
                size_t k = j;
                while (k < expr.size() &&
                       std::isspace(static_cast<unsigned char>(expr[k])))
                    ++k;
                const char name = expr[i];
                if (k >= expr.size() || expr[k] != '(') {
                    if (name != 'e') found.insert(name);
                }
            }
            i = next;
        } else {
            ++i;
        }
    }
    return std::vector<char>(found.begin(), found.end());
}

bool symbolic_match_one(const std::string& expected, const std::string& got,
                        bool up_to_constant, double abs_tol, double rel_tol) {
    if (squeeze_ws(expected) == squeeze_ws(got)) return true;
    std::set<char> var_set;
    for (char c : free_variables(expected)) var_set.insert(c);
    for (char c : free_variables(got)) var_set.insert(c);
    std::vector<char> vars_sorted(var_set.begin(), var_set.end());

    // Sample every free variable over distinct deterministic values.  Pinning
    // secondary variables to a single value can let multivariate mismatches
    // pass (or cause false negatives) depending on the expression.
    const double grid[] = {-1.371, -0.917, -0.613, -0.381, -0.247, 0.289,
                           0.413,  0.743,  0.887,  1.183,  1.417};
    const size_t grid_n = sizeof(grid) / sizeof(grid[0]);
    const size_t sample_count = vars_sorted.empty() ? 1 : grid_n;

    std::vector<double> diffs;
    int good = 0;
    for (size_t s = 0; s < sample_count; ++s) {
        std::map<char, double> vars;
        for (size_t vi = 0; vi < vars_sorted.size(); ++vi)
            vars[vars_sorted[vi]] = grid[(s + 3 * vi) % grid_n];
        double e = 0, a = 0;
        bool e_ok = eval_symbolic(expected, vars, e);
        bool a_ok = eval_symbolic(got, vars, a);
        if (e_ok && !std::isfinite(e)) e_ok = false;
        if (a_ok && !std::isfinite(a)) a_ok = false;
        if (!e_ok && !a_ok) continue;
        if (e_ok != a_ok) return false;
        if (!up_to_constant) {
            if (!close_num(e, a, abs_tol, rel_tol)) return false;
            ++good;
        } else {
            diffs.push_back(e - a);
            ++good;
        }
    }
    const int min_good = vars_sorted.empty() ? 1 : 3;
    if (good < min_good) return false;
    if (up_to_constant) {
        double d0 = diffs[0];
        for (double d : diffs)
            if (!close_num(d0, d, std::max(abs_tol, 1e-6), std::max(rel_tol, 1e-6))) return false;
    }
    return true;
}

// ---------------------------------------------------------------------------
// Interval helpers
// ---------------------------------------------------------------------------


void sort_dedupe_intervals(std::vector<Interval>& v, double abs_tol, double rel_tol) {
    std::sort(v.begin(), v.end(), [](const Interval& x, const Interval& y) {
        if (x.lo != y.lo) return x.lo < y.lo;
        if (x.hi != y.hi) return x.hi < y.hi;
        if (x.lo_open != y.lo_open) return x.lo_open < y.lo_open;
        return x.hi_open < y.hi_open;
    });
    std::vector<Interval> unique;
    unique.reserve(v.size());
    const double tol = std::max(abs_tol, 1e-9);
    for (const auto& iv : v) {
        if (!unique.empty()) {
            const Interval& last = unique.back();
            if (close_num(last.lo, iv.lo, tol, rel_tol) &&
                close_num(last.hi, iv.hi, tol, rel_tol) &&
                last.lo_open == iv.lo_open && last.hi_open == iv.hi_open)
                continue;
        }
        unique.push_back(iv);
    }
    v.swap(unique);
}

std::vector<Interval> parse_intervals(const std::string& raw) {
    std::vector<Interval> out;
    std::string s = raw;
    size_t i = 0;
    while (i < s.size()) {
        if (s[i] != '(' && s[i] != '[') { ++i; continue; }
        bool lo_open = s[i] == '(';
        size_t j = i + 1;
        int depth = 0;
        while (j < s.size()) {
            if (s[j] == '(' || s[j] == '[') ++depth;
            if ((s[j] == ')' || s[j] == ']') && depth == 0) break;
            if ((s[j] == ')' || s[j] == ']') && depth > 0) --depth;
            ++j;
        }
        if (j >= s.size()) break;
        std::string body = s.substr(i + 1, j - i - 1);
        bool hi_open = s[j] == ')';
        // Find top-level comma.
        auto cells = split_top(body, ",");
        if (cells.size() >= 2) {
            double lo = 0, hi = 0;
            bool ok1 = eval_expr_strict(cells[0], nullptr, lo);
            bool ok2 = eval_expr_strict(cells[1], nullptr, hi);
            if (ok1 && ok2) out.push_back({lo, hi, lo_open, hi_open});
        }
        i = j + 1;
    }
    return out;
}

std::vector<Interval> expected_intervals(const json& exp) {
    if (exp.is_array()) {
        std::vector<Interval> out;
        for (const auto& x : exp) {
            if (x.is_string()) {
                auto v = parse_intervals(x.get<std::string>());
                out.insert(out.end(), v.begin(), v.end());
            } else if (x.is_object()) {
                out.push_back({x.value("lo", 0.0), x.value("hi", 0.0),
                               x.value("open_lo", x.value("lo_open", false)),
                               x.value("open_hi", x.value("hi_open", false))});
            } else if (x.is_array() && x.size() >= 2) {
                double lo = x[0].is_number() ? x[0].get<double>() : 0.0;
                double hi = x[1].is_number() ? x[1].get<double>() : 0.0;
                bool ol = x.size() > 2 ? (x[2].is_boolean() ? x[2].get<bool>() : false) : false;
                bool oh = x.size() > 3 ? (x[3].is_boolean() ? x[3].get<bool>() : false) : false;
                out.push_back({lo, hi, ol, oh});
            }
        }
        return out;
    }
    if (exp.is_string()) return parse_intervals(exp.get<std::string>());
    return {};
}

// ---------------------------------------------------------------------------
// Named-values comparator
// ---------------------------------------------------------------------------

bool lookup_expected_named(const NamedMap& nm, const std::string& key, const json& exp_val,
                           double abs_tol, double rel_tol, std::string& detail) {
    const auto* vals = find_named_all(nm, key);
    if (!vals || vals->empty()) {
        detail = "core answer does not expose field '" + key + "'";
        return false;
    }
    std::string last;
    for (const auto& got : *vals) {
        std::string d;
        if (compare_value_types(exp_val, got, abs_tol, rel_tol, d)) return true;
        last = d;
    }
    detail = "field '" + key + "': " + last;
    return false;
}

} // namespace detail
} // namespace answer_compare
