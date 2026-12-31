// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_complex.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

// ---------------------------------------------------------------------------
// Complex root/list helpers
// ---------------------------------------------------------------------------

// Complex expression evaluator for core numeric/complex answers.
struct CplxEval {
    std::string s;
    size_t pos = 0;
    bool ok = true;
    explicit CplxEval(std::string src) : s(std::move(src)) {}
    void skip() { while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos; }
    char peek() { skip(); return pos < s.size() ? s[pos] : '\0'; }
    bool eat(char c) { skip(); if (pos < s.size() && s[pos] == c) { ++pos; return true; } return false; }
    static bool starts_primary(char c) {
        return std::isdigit(static_cast<unsigned char>(c)) || c == '.' || c == '(' ||
               std::isalpha(static_cast<unsigned char>(c));
    }
    cd parse_expr() {
        cd v = parse_term();
        for (;;) {
            skip();
            if (pos < s.size() && (s[pos] == '+' || s[pos] == '-')) {
                char op = s[pos++];
                cd r = parse_term();
                v = (op == '+') ? (v + r) : (v - r);
            } else break;
        }
        return v;
    }
    cd parse_term() {
        cd v = parse_unary();
        for (;;) {
            skip();
            if (pos >= s.size()) break;
            char c = s[pos];
            if (c == '*' || c == '/') {
                ++pos;
                cd r = parse_unary();
                if (c == '*') v *= r; else v /= r;
            } else if (starts_primary(c)) {
                cd r = parse_unary();
                v *= r;
            } else break;
        }
        return v;
    }
    cd parse_unary() {
        skip();
        if (pos < s.size() && s[pos] == '+') { ++pos; return parse_unary(); }
        if (pos < s.size() && s[pos] == '-') { ++pos; return -parse_unary(); }
        return parse_power();
    }
    cd parse_power() {
        cd v = parse_primary();
        skip();
        if (pos < s.size() && s[pos] == '^') {
            ++pos;
            cd e = parse_unary();
            // Exact integer powers first; otherwise principal complex power.
            if (std::fabs(e.imag()) < 1e-14 && std::fabs(e.real() - std::round(e.real())) < 1e-12) {
                long long n = static_cast<long long>(std::round(e.real()));
                cd r(1, 0);
                if (n >= 0) { for (long long k = 0; k < n; ++k) r *= v; }
                else { for (long long k = 0; k < -n; ++k) r *= v; if (r != cd(0, 0)) r = cd(1, 0) / r; else ok = false; }
                v = r;
            } else v = std::pow(v, e);
        }
        return v;
    }
    cd parse_primary() {
        skip();
        if (pos >= s.size()) { ok = false; return cd(0, 0); }
        char c = s[pos];
        if (c == '(') {
            ++pos;
            cd v = parse_expr();
            if (!eat(')')) { ok = false; return cd(0, 0); }
            return v;
        }
        if (std::isdigit(static_cast<unsigned char>(c)) || c == '.') {
            size_t b = pos;
            while (pos < s.size() && (std::isdigit(static_cast<unsigned char>(s[pos])) || s[pos] == '.')) ++pos;
            if (pos < s.size() && (s[pos] == 'e' || s[pos] == 'E')) {
                size_t save = pos++;
                if (pos < s.size() && (s[pos] == '+' || s[pos] == '-')) ++pos;
                size_t d0 = pos;
                while (pos < s.size() && std::isdigit(static_cast<unsigned char>(s[pos]))) ++pos;
                if (pos == d0) pos = save;
            }
            try { return cd(std::stod(s.substr(b, pos - b)), 0); }
            catch (...) { ok = false; return cd(0, 0); }
        }
        if (std::isalpha(static_cast<unsigned char>(c))) {
            size_t b = pos;
            while (pos < s.size() &&
                   (std::isalnum(static_cast<unsigned char>(s[pos])) || s[pos] == '_')) ++pos;
            std::string id = s.substr(b, pos - b);
            std::string lid = lower(id);
            if (lid == "i") return cd(0, 1);
            if (lid == "pi") return cd(3.14159265358979323846, 0);
            if (lid == "e") return cd(2.71828182845904523536, 0);
            if (lid == "inf" || lid == "oo") return cd(HUGE_VAL, 0);
            skip();
            if (pos < s.size() && s[pos] == '(') {
                ++pos;
                std::vector<cd> args;
                args.push_back(parse_expr());
                while (eat(',')) args.push_back(parse_expr());
                if (!eat(')')) { ok = false; return cd(0, 0); }
                cd a = args[0];
                if (lid == "sqrt") return std::sqrt(a);
                if (lid == "cbrt") return std::pow(a, cd(1.0 / 3.0, 0));
                if (lid == "abs") return cd(std::abs(a), 0);
                if (lid == "exp") return std::exp(a);
                if (lid == "ln" || lid == "log") return std::log(a);
                if (lid == "sin") return std::sin(a);
                if (lid == "cos") return std::cos(a);
                if (lid == "tan") return std::tan(a);
                if (lid == "sinh") return std::sinh(a);
                if (lid == "cosh") return std::cosh(a);
                if (lid == "tanh") return std::tanh(a);
                if (lid == "coth") return cd(1, 0) / std::tanh(a);
                if (lid == "sech") return cd(1, 0) / std::cosh(a);
                if (lid == "csch") return cd(1, 0) / std::sinh(a);
                if (lid == "asinh") return std::asinh(a);
                if (lid == "acosh") return std::acosh(a);
                if (lid == "atanh") return std::atanh(a);
                if (lid == "asin") return std::asin(a);
                if (lid == "acos") return std::acos(a);
                if (lid == "atan") return std::atan(a);
                if (lid == "sign" || lid == "sgn") {
                    if (std::fabs(a.imag()) < 1e-14) return cd((a.real() > 0) - (a.real() < 0), 0);
                    return a / std::abs(a);
                }
                if (lid == "pow" && args.size() >= 2) return std::pow(a, args[1]);
                ok = false;
                return cd(0, 0);
            }
            // Reject arbitrary identifiers in strict scalar parsing.
            ok = false;
            return cd(0, 0);
        }
        ok = false;
        return cd(0, 0);
    }
};

bool eval_complex_expr(const std::string& raw, cd& out) {
    std::string src = trim(raw);
    if (src.empty()) return false;
    // Strip enclosing parentheses if they wrap the whole expression.
    auto stripped_outer = [](const std::string& t) {
        std::string r = trim(t);
        while (r.size() >= 2 && r.front() == '(' && r.back() == ')') {
            int d = 0; bool outer = true;
            for (size_t i = 0; i + 1 < r.size(); ++i) {
                if (r[i] == '(') ++d;
                else if (r[i] == ')') {
                    --d;
                    if (d == 0) { outer = false; break; }
                }
            }
            if (!outer) break;
            r = trim(r.substr(1, r.size() - 2));
        }
        return r;
    };
    src = stripped_outer(src);
    src = preprocess_expr(src);
    cd v;
    // preprocess_expr treats '=' specially; reject any residual assignment.
    if (find_top_eq(src) != std::string::npos) return false;
    try {
        CplxEval p(src);
        v = p.parse_expr();
        p.skip();
        if (p.pos != p.s.size() || !p.ok) return false;
        if (std::isnan(v.real()) || std::isnan(v.imag())) return false;
        out = v;
        return true;
    } catch (...) { return false; }
}

std::optional<cd> parse_complex_token(const std::string& raw) {
    // Pair notation "(re, im)" as produced by complex formatters.
    std::string pair_s = trim(raw);
    if (pair_s.size() >= 2 && pair_s.front() == '(' && pair_s.back() == ')') {
        std::string inner = trim(pair_s.substr(1, pair_s.size() - 2));
        auto cells = split_top(inner, ",");
        if (cells.size() == 2) {
            cd a, b;
            if (eval_complex_expr(cells[0], a) && eval_complex_expr(cells[1], b) &&
                std::fabs(a.imag()) < 1e-12 && std::fabs(b.imag()) < 1e-12) {
                return cd(a.real(), b.real());
            }
        }
    }
    cd z;
    if (eval_complex_expr(raw, z)) return z;
    // No silent (0, 0) fallback: unparseable complex tokens are reported as
    // parse failures rather than masquerading as the origin.
    return std::nullopt;
}

std::vector<cd> split_complex_string(const std::string& raw) {
    std::vector<cd> out;
    std::string s = trim(raw);
    if (s.empty()) return out;
    // Strip LaTeX set delimiters \varnothing, \{ \}, { }, [ ] around a set.
    std::string ls = lower(s);
    if (ls == "\\varnothing" || ls == "varnothing" || ls == "emptyset" || ls == "{}" ||
        ls == "\\{\\}" || ls == "no solution" || ls == "none")
        return out;
    auto strip_set_wrap = [&](std::string t) {
        for (;;) {
            std::string r = trim(t);
            if (r.empty()) return r;
            bool braced = r.find("\\{") == 0 && r.size() >= 4 && r.rfind("\\}") == r.size() - 2;
            bool curly = r.front() == '{' && r.back() == '}';
            bool bracket = r.front() == '[' && r.back() == ']';
            if (braced) return trim(r.substr(2, r.size() - 4));
            if (curly || bracket) return trim(r.substr(1, r.size() - 2));
            break;
        }
        return trim(t);
    };
    std::string inner = strip_set_wrap(s);
    auto parts = split_top(inner, ",");
    if (parts.size() > 1) {
        for (auto& part : parts) {
            auto sub = split_complex_string(part);
            out.insert(out.end(), sub.begin(), sub.end());
        }
        return out;
    }
    // Handle ± notation: a ± b -> a+b, a-b.
    size_t pm = inner.find("\xC2\xB1"); // UTF-8 ±
    if (pm == std::string::npos) pm = inner.find("+-");
    if (pm != std::string::npos) {
        const size_t len = 2;
        std::string a = trim(inner.substr(0, pm));
        std::string b = trim(inner.substr(pm + len));
        auto sub1 = split_complex_string(a + " + " + b);
        auto sub2 = split_complex_string(a + " - " + b);
        out.insert(out.end(), sub1.begin(), sub1.end());
        out.insert(out.end(), sub2.begin(), sub2.end());
        return out;
    }
    // Strip a leading variable assignment in a single root entry: "x = ..."
    size_t eq = find_top_eq(inner);
    if (eq != std::string::npos) inner = trim(inner.substr(eq + 1));
    if (inner.empty()) return out;
    if (auto z = parse_complex_token(inner)) out.push_back(*z);
    return out;
}

std::vector<cd> expected_complex_list(const json& exp) {
    std::vector<cd> out;
    if (exp.is_number()) { out.push_back(cd(exp.get<double>(), 0)); return out; }
    if (exp.is_string()) return split_complex_string(exp.get<std::string>());
    if (exp.is_object()) {
        if (exp.contains("re") || exp.contains("im")) {
            out.push_back(cd(exp.value("re", 0.0), exp.value("im", 0.0)));
            return out;
        }
        if (exp.contains("value")) return expected_complex_list(exp["value"]);
        return out;
    }
    if (exp.is_array()) {
        if (exp.empty()) return out;
        // Array of [re, im] pairs.
        bool all_pairs = true;
        for (const auto& x : exp) {
            if (!(x.is_array() && x.size() == 2 && x[0].is_number() && x[1].is_number())) {
                all_pairs = false;
                break;
            }
        }
        if (all_pairs) {
            for (const auto& x : exp)
                out.push_back(cd(x[0].get<double>(), x[1].get<double>()));
            return out;
        }
        // Flat array of numbers is a list of real roots.
        for (const auto& x : exp) {
            auto sub = expected_complex_list(x);
            out.insert(out.end(), sub.begin(), sub.end());
        }
    }
    return out;
}

std::vector<cd> expected_root_list(const json& exp) {
    if (!exp.is_array()) return expected_complex_list(exp);
    std::vector<cd> out;
    for (const auto& x : exp) {
        if (x.is_array() && x.size() == 2 && x[0].is_number() && x[1].is_number()) {
            out.push_back(cd(x[0].get<double>(), x[1].get<double>()));
        } else if (x.is_number()) {
            out.push_back(cd(x.get<double>(), 0));
        } else if (x.is_string()) {
            auto sub = split_complex_string(x.get<std::string>());
            out.insert(out.end(), sub.begin(), sub.end());
        } else {
            auto sub = expected_root_list(x);
            out.insert(out.end(), sub.begin(), sub.end());
        }
    }
    return out;
}

std::vector<cd> complex_values_from_json(const json& j) {
    std::vector<cd> out;
    if (j.is_number()) { out.push_back(cd(j.get<double>(), 0)); return out; }
    if (j.is_string()) return split_complex_string(j.get<std::string>());
    if (j.is_object()) {
        if (j.contains("re") || j.contains("im")) {
            out.push_back(cd(j.value("re", 0.0), j.value("im", 0.0)));
            return out;
        }
        if (j.contains("value")) return complex_values_from_json(j["value"]);
        return out;
    }
    if (j.is_array()) {
        if (j.empty()) return out;
        if (j.size() == 2 && j[0].is_number() && j[1].is_number()) {
            out.push_back(cd(j[0].get<double>(), j[1].get<double>()));
            return out;
        }
        for (const auto& x : j) {
            auto sub = complex_values_from_json(x);
            out.insert(out.end(), sub.begin(), sub.end());
        }
    }
    return out;
}

std::vector<cd> answer_complex_list(const json& ans) {
    std::vector<cd> got;
    if (ans.is_object() && ans.contains("finite_solutions") && ans["finite_solutions"].is_array()) {
        for (const auto& v : ans["finite_solutions"]) {
            auto sub = complex_values_from_json(v);
            got.insert(got.end(), sub.begin(), sub.end());
        }
        if (!got.empty()) return got;
        // An explicitly empty finite_solutions array denotes an empty solution
        // set. Only direct answer fields may override it; never fall back to
        // generic candidate/metadata strings (which can include the request
        // expression or its coefficients).
        if (ans["finite_solutions"].empty()) {
            for (const char* key : {"solution", "canonical_result", "result_expr",
                                    "solution_set", "simplified_result"}) {
                if (!ans.contains(key) || !ans[key].is_string()) continue;
                auto sub = split_complex_string(ans[key].get<std::string>());
                if (!sub.empty()) {
                    got.insert(got.end(), sub.begin(), sub.end());
                    return got;
                }
            }
            return got;
        }
    }
    if (ans.is_object() && ans.contains("solution")) {
        if (ans["solution"].is_string()) {
            auto sub = split_complex_string(ans["solution"].get<std::string>());
            got.insert(got.end(), sub.begin(), sub.end());
            if (!got.empty()) return got;
        }
    }
    for (const auto& s : candidate_strings(ans)) {
        std::string t = trim(s);
        // Skip assignment text that is not a solution expression.
        auto sub = split_complex_string(t);
        if (!sub.empty()) { got.insert(got.end(), sub.begin(), sub.end()); return got; }
    }
    auto nums = answer_numbers(ans);
    for (double v : nums) got.push_back(cd(v, 0));
    return got;
}

} // namespace detail
} // namespace answer_compare
