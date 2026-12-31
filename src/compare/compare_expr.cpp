// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_expr.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

// ---------------------------------------------------------------------------
// Expression evaluator (recursive descent)
// ---------------------------------------------------------------------------

struct ExprEval {
    std::string s;
    size_t pos = 0;
    const std::map<char, double>* vars = nullptr;
    bool strict = true;
    bool ok = true;

    ExprEval(std::string src, const std::map<char, double>* v, bool strict_mode)
        : s(std::move(src)), vars(v), strict(strict_mode) {}

    void skip() { while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos; }
    char peek() { skip(); return pos < s.size() ? s[pos] : '\0'; }
    bool eat(char c) { skip(); if (pos < s.size() && s[pos] == c) { ++pos; return true; } return false; }

    double parse_expr() {
        double v = parse_term();
        for (;;) {
            skip();
            if (pos < s.size() && (s[pos] == '+' || s[pos] == '-')) {
                char op = s[pos++];
                double r = parse_term();
                v = (op == '+') ? (v + r) : (v - r);
            } else break;
        }
        return v;
    }

    bool starts_primary(char c) const {
        return std::isdigit(static_cast<unsigned char>(c)) || c == '.' || c == '(' ||
               std::isalpha(static_cast<unsigned char>(c));
    }

    double parse_term() {
        double v = parse_unary();
        for (;;) {
            skip();
            if (pos >= s.size()) break;
            char c = s[pos];
            if (c == '*' || c == '/') {
                ++pos;
                double r = parse_unary();
                if (c == '*') v *= r; else v /= r;
            } else if (starts_primary(c)) {
                double r = parse_unary();
                v *= r;
            } else break;
        }
        return v;
    }

    double parse_unary() {
        skip();
        if (pos < s.size() && s[pos] == '+') { ++pos; return parse_unary(); }
        if (pos < s.size() && s[pos] == '-') { ++pos; return -parse_unary(); }
        return parse_power();
    }

    double parse_power() {
        double v = parse_primary();
        skip();
        if (pos < s.size() && s[pos] == '^') {
            ++pos;
            double e = parse_unary();
            v = std::pow(v, e);
        }
        return v;
    }

    double var_value(char name) {
        if (vars && vars->count(name)) return vars->at(name);
        if (strict) { ok = false; return 0.0; }
        return 0.73;
    }

    double parse_primary() {
        skip();
        if (pos >= s.size()) { ok = false; return 0.0; }
        char c = s[pos];
        if (c == '(') {
            ++pos;
            double v = parse_expr();
            if (!eat(')')) { ok = false; return 0.0; }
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
            try { return std::stod(s.substr(b, pos - b)); }
            catch (...) { ok = false; return 0.0; }
        }
        if (std::isalpha(static_cast<unsigned char>(c))) {
            size_t b = pos;
            while (pos < s.size() &&
                   (std::isalnum(static_cast<unsigned char>(s[pos])) || s[pos] == '_')) ++pos;
            std::string id = s.substr(b, pos - b);
            std::string lid = lower(id);
            if (lid == "pi") return 3.14159265358979323846;
            if (lid == "e") return 2.71828182845904523536;
            if (lid == "inf" || lid == "oo")
                return HUGE_VAL;
            skip();
            if (pos < s.size() && s[pos] == '(') {
                ++pos;
                std::vector<double> args;
                args.push_back(parse_expr());
                while (eat(',')) args.push_back(parse_expr());
                if (!eat(')')) { ok = false; return 0.0; }
                double a = args[0];
                if (lid == "sin") return std::sin(a);
                if (lid == "cos") return std::cos(a);
                if (lid == "tan") return std::tan(a);
                if (lid == "sec") return 1.0 / std::cos(a);
                if (lid == "csc") return 1.0 / std::sin(a);
                if (lid == "cot") return 1.0 / std::tan(a);
                if (lid == "asin" || lid == "arcsin") return std::asin(a);
                if (lid == "acos" || lid == "arccos") return std::acos(a);
                if (lid == "atan" || lid == "arctan") return std::atan(a);
                if (lid == "sinh") return std::sinh(a);
                if (lid == "cosh") return std::cosh(a);
                if (lid == "tanh") return std::tanh(a);
                if (lid == "asinh") return std::asinh(a);
                if (lid == "acosh") return std::acosh(a);
                if (lid == "atanh") return std::atanh(a);
                if (lid == "coth") return 1.0 / std::tanh(a);
                if (lid == "sech") return 1.0 / std::cosh(a);
                if (lid == "csch") return 1.0 / std::sinh(a);
                if (lid == "erf") return std::erf(a);
                if (lid == "erfc") return std::erfc(a);
                if (lid == "sign" || lid == "sgn") return (a > 0) - (a < 0);
                if (lid == "exp") return std::exp(a);
                if (lid == "ln" || lid == "log") return std::log(a);
                if (lid == "sqrt") return std::sqrt(a);
                if (lid == "cbrt") return std::cbrt(a);
                if (lid == "abs") return std::fabs(a);
                if (lid == "floor") return std::floor(a);
                if (lid == "ceil") return std::ceil(a);
                if (lid == "round") return std::round(a);
                if (lid == "min" && args.size() >= 2) return std::min(a, args[1]);
                if (lid == "max" && args.size() >= 2) return std::max(a, args[1]);
                if (lid == "atan2" && args.size() >= 2) return std::atan2(a, args[1]);
                if (lid == "pow" && args.size() >= 2) return std::pow(a, args[1]);
                ok = false;
                return 0.0;
            }
            if (id.size() == 1) return var_value(id[0]);
            ok = false;
            return 0.0;
        }
        ok = false;
        return 0.0;
    }
};

std::string preprocess_expr(std::string s) {
    std::string src = trim(s);
    if (src.empty()) return src;
    // Strip an assignment prefix such as "y(x) = ..." or "f(x) = ..." only
    // when there is a single top-level assignment and no multi-part output.
    int depth = 0;
    int top_level_eq_count = 0;
    size_t first_top_eq = std::string::npos;
    bool has_top_level_sep = false;
    for (size_t i = 0; i < src.size(); ++i) {
        char c = src[i];
        if (c == '(' || c == '[' || c == '{') ++depth;
        else if (c == ')' || c == ']' || c == '}') --depth;
        else if (depth == 0) {
            if (c == ',' || c == ';') {
                has_top_level_sep = true;
            } else if (c == '=' &&
                       (i == 0 || (src[i - 1] != '!' && src[i - 1] != '<' &&
                                   src[i - 1] != '>' && src[i - 1] != '=')) &&
                       (i + 1 == src.size() || src[i + 1] != '=')) {
                ++top_level_eq_count;
                if (first_top_eq == std::string::npos) first_top_eq = i;
            }
        }
    }
    if (!has_top_level_sep && top_level_eq_count == 1 && first_top_eq != std::string::npos) {
        // Only strip a plain assignment/function definition such as "y = ...",
        // "y(x) = ..." or "f(t) = ...". Implicit relations such as
        // "f(x, y) = 0" or "x^2 + y^2 = 1" must stay intact as relations.
        std::string lhs = squeeze_ws(trim(src.substr(0, first_top_eq)));
        auto is_ident = [](const std::string& t, size_t& p) {
            if (p >= t.size()) return false;
            unsigned char ch = static_cast<unsigned char>(t[p]);
            if (!(std::isalpha(ch) || ch == '_')) return false;
            ++p;
            while (p < t.size()) {
                unsigned char c2 = static_cast<unsigned char>(t[p]);
                if (!(std::isalnum(c2) || c2 == '_')) break;
                ++p;
            }
            return true;
        };
        size_t p = 0;
        bool plain_assignment = is_ident(lhs, p);
        if (plain_assignment && p < lhs.size() && lhs[p] == '(') {
            ++p;
            plain_assignment = is_ident(lhs, p) && p < lhs.size() && lhs[p] == ')';
            if (plain_assignment) ++p;
        }
        if (plain_assignment && p == lhs.size()) {
            src = trim(src.substr(first_top_eq + 1));
        }
    }
    // Common LaTeX / unicode conversions.
    auto replace_all = [](std::string& t, const std::string& from, const std::string& to) {
        size_t p = 0;
        while ((p = t.find(from, p)) != std::string::npos) {
            t.replace(p, from.size(), to);
            p += to.size();
        }
    };
    replace_all(src, "\\cdot", "*");
    replace_all(src, "\\times", "*");
    replace_all(src, "\\left", "");
    replace_all(src, "\\right", "");
    replace_all(src, "\\,", "");
    replace_all(src, "\\;", "");
    replace_all(src, "\\!", "");
    replace_all(src, "\\ ", "");
    replace_all(src, "\\ln", "ln");
    replace_all(src, "\\log", "log");
    replace_all(src, "\\sin", "sin");
    replace_all(src, "\\cos", "cos");
    replace_all(src, "\\tan", "tan");
    replace_all(src, "\\sec", "sec");
    replace_all(src, "\\csc", "csc");
    replace_all(src, "\\cot", "cot");
    replace_all(src, "\\arcsin", "asin");
    replace_all(src, "\\arccos", "acos");
    replace_all(src, "\\arctan", "atan");
    replace_all(src, "\\sinh", "sinh");
    replace_all(src, "\\cosh", "cosh");
    replace_all(src, "\\tanh", "tanh");
    replace_all(src, "\\exp", "exp");
    replace_all(src, "\\sqrt", "sqrt");
    replace_all(src, "\\pi", "pi");
    replace_all(src, "\\infty", "inf");
    replace_all(src, "\\lvert", "abs(");
    replace_all(src, "\\rvert", ")");
    replace_all(src, "\\frac{", "frac{");
    replace_all(src, "**", "^");
    // Convert unicode minus / middle dot.
    replace_all(src, "−", "-");
    replace_all(src, "·", "*");
    replace_all(src, "π", "pi");
    replace_all(src, "√", "sqrt");
    replace_all(src, "²", "^2");
    replace_all(src, "³", "^3");
    replace_all(src, "×", "*");
    // Replace remaining braces with parentheses for simple ^{...} forms.
    for (char& c : src) {
        if (c == '{') c = '(';
        else if (c == '}') c = ')';
    }
    // Handle simple \frac{a}{b} -> ((a)/(b)) after brace conversion.
    auto handle_frac = [&](std::string& t) {
        size_t p;
        while ((p = t.find("frac(")) != std::string::npos) {
            size_t i = p + 5;
            int depth = 1;
            size_t j = i;
            while (j < t.size() && depth > 0) {
                if (t[j] == '(') ++depth;
                else if (t[j] == ')') --depth;
                ++j;
            }
            if (depth != 0) break;
            std::string num = t.substr(i, j - i - 1);
            size_t k = j;
            while (k < t.size() && std::isspace(static_cast<unsigned char>(t[k]))) ++k;
            if (k >= t.size() || t[k] != '(') break;
            ++k;
            depth = 1;
            size_t m = k;
            while (m < t.size() && depth > 0) {
                if (t[m] == '(') ++depth;
                else if (t[m] == ')') --depth;
                ++m;
            }
            if (depth != 0) break;
            std::string den = t.substr(k, m - k - 1);
            t.replace(p, m - p, "((" + num + ")/(" + den + "))");
        }
    };
    handle_frac(src);
    return src;
}

bool eval_expr_strict(const std::string& raw, const std::map<char, double>* vars, double& out) {
    std::string src = preprocess_expr(raw);
    if (src.empty()) return false;
    // Strip a trailing unit suffix such as "deg" / "rad" / "%" when present.
    std::string t = trim(src);
    std::string lt = lower(t);
    if (lt.size() > 4 &&
        (lt.substr(lt.size() - 4) == " deg" || lt.substr(lt.size() - 4) == " rad")) {
        src = trim(t.substr(0, t.size() - 4));
    } else if (!t.empty() && t.back() == '%') {
        src = trim(t.substr(0, t.size() - 1));
    }
    try {
        ExprEval p(src, vars, true);
        double v = p.parse_expr();
        p.skip();
        if (p.pos != p.s.size() || !p.ok) return false;
        if (std::isnan(v)) return false;
        out = v;
        return true;
    } catch (...) {
        return false;
    }
}

bool eval_symbolic(const std::string& raw, const std::map<char, double>& vars, double& out) {
    std::string src = preprocess_expr(raw);
    if (src.empty()) return false;
    std::string t = trim(src);
    std::string lt = lower(t);
    if (lt.size() > 4 && lt.substr(lt.size() - 4) == " deg") { t = trim(t.substr(0, t.size() - 4)); src = t; }
    try {
        ExprEval p(src, &vars, true);
        double v = p.parse_expr();
        p.skip();
        if (p.pos != p.s.size() || !p.ok) return false;
        if (std::isnan(v)) return false;
        out = v;
        return true;
    } catch (...) {
        return false;
    }
}

} // namespace detail
} // namespace answer_compare
