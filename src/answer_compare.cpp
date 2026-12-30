// SPDX-License-Identifier: GPL-3.0-or-later
// Deterministic expected-vs-engine comparators.
#include "answer_compare.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Eigen/Dense>
#include <nlohmann/json.hpp>

namespace answer_compare {
namespace {

using json = nlohmann::json;
using cd = std::complex<double>;

std::string trim(std::string s) {
    size_t a = 0;
    while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    size_t b = s.size();
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

std::string lower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    return s;
}

std::string squeeze_ws(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) if (!std::isspace(static_cast<unsigned char>(c))) out.push_back(c);
    return out;
}

// True only when the imaginary unit appears as its own identifier token.
// This prevents words such as "matrix", "residual", "inverse" or "identity"
// from being misclassified as complex expressions.
bool has_imaginary_token(const std::string& s) {
    for (size_t i = 0; i < s.size();) {
        const unsigned char c = static_cast<unsigned char>(s[i]);
        if (std::isalpha(c) || c == '_') {
            size_t j = i + 1;
            while (j < s.size() &&
                   (std::isalnum(static_cast<unsigned char>(s[j])) || s[j] == '_'))
                ++j;
            const std::string tok = s.substr(i, j - i);
            if (tok == "i" || tok == "I") return true;
            i = j;
        } else {
            ++i;
        }
    }
    return false;
}

std::string fmt_num(double v) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    std::ostringstream os;
    os.precision(12);
    os << v;
    return os.str();
}

bool close_num(double e, double a, double abs_tol, double rel_tol) {
    if (std::isnan(e) || std::isnan(a)) return std::isnan(e) && std::isnan(a);
    if (std::isinf(e) || std::isinf(a))
        return std::isinf(e) && std::isinf(a) && ((e > 0) == (a > 0));
    double diff = std::fabs(e - a);
    double scale = std::max({1.0, std::fabs(e), std::fabs(a)});
    double tol = std::max(abs_tol, rel_tol * scale);
    return diff <= tol;
}

bool close_complex(cd e, cd a, double abs_tol, double rel_tol) {
    return close_num(e.real(), a.real(), abs_tol, rel_tol) &&
           close_num(e.imag(), a.imag(), abs_tol, rel_tol);
}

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

// ---------------------------------------------------------------------------
// Basic parsing helpers
// ---------------------------------------------------------------------------

bool starts_number(const std::string& s, size_t i, size_t& begin, size_t& end) {
    begin = i;
    size_t j = i;
    if (j < s.size() && (s[j] == '+' || s[j] == '-')) {
        if (j + 1 >= s.size()) return false;
        if (!(std::isdigit(static_cast<unsigned char>(s[j + 1])) || s[j + 1] == '.')) return false;
        ++j;
    }
    if (j >= s.size()) return false;
    bool digits = false;
    while (j < s.size() && std::isdigit(static_cast<unsigned char>(s[j]))) { digits = true; ++j; }
    if (j < s.size() && s[j] == '.') {
        ++j;
        while (j < s.size() && std::isdigit(static_cast<unsigned char>(s[j]))) { digits = true; ++j; }
    }
    if (!digits) return false;
    if (j < s.size() && (s[j] == 'e' || s[j] == 'E')) {
        size_t k = j + 1;
        if (k < s.size() && (s[k] == '+' || s[k] == '-')) ++k;
        size_t d0 = k;
        while (k < s.size() && std::isdigit(static_cast<unsigned char>(s[k]))) ++k;
        if (k > d0) j = k;
    }
    end = j;
    return true;
}

// Split top-level text by delimiter chars, respecting () [] {}.
std::vector<std::string> split_top(const std::string& s, const std::string& dels) {
    std::vector<std::string> out;
    int d1 = 0, d2 = 0, d3 = 0;
    size_t start = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        if (c == '(') ++d1;
        else if (c == ')') d1 = std::max(0, d1 - 1);
        else if (c == '[') ++d2;
        else if (c == ']') d2 = std::max(0, d2 - 1);
        else if (c == '{') ++d3;
        else if (c == '}') d3 = std::max(0, d3 - 1);
        if (d1 == 0 && d2 == 0 && d3 == 0 && dels.find(c) != std::string::npos) {
            out.push_back(trim(s.substr(start, i - start)));
            start = i + 1;
        }
    }
    out.push_back(trim(s.substr(start)));
    return out;
}

// Find the first top-level '=' in s; returns npos if none.
size_t find_top_eq(const std::string& s) {
    int d1 = 0, d2 = 0, d3 = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        if (c == '(') ++d1;
        else if (c == ')') d1 = std::max(0, d1 - 1);
        else if (c == '[') ++d2;
        else if (c == ']') d2 = std::max(0, d2 - 1);
        else if (c == '{') ++d3;
        else if (c == '}') d3 = std::max(0, d3 - 1);
        else if (c == '=' && d1 == 0 && d2 == 0 && d3 == 0) return i;
    }
    return std::string::npos;
}

// Geometry/ODE numeric fields sometimes use '~' for an approximate value;
// accept it as an assignment separator when no exact '=' is present.
size_t find_top_approx_sep(const std::string& s) {
    int d1 = 0, d2 = 0, d3 = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        if (c == '(') ++d1;
        else if (c == ')') d1 = std::max(0, d1 - 1);
        else if (c == '[') ++d2;
        else if (c == ']') d2 = std::max(0, d2 - 1);
        else if (c == '{') ++d3;
        else if (c == '}') d3 = std::max(0, d3 - 1);
        else if ((c == '~' || c == '\xE2') && d1 == 0 && d2 == 0 && d3 == 0) {
            if (c == '~') return i;
            if (i + 2 < s.size() && (unsigned char)s[i + 1] == 0x88 &&
                (unsigned char)s[i + 2] == 0xBC)
                return i;
        }
    }
    return std::string::npos;
}

bool eval_real_cell(const std::string& cell, double& out) {
    std::string c = trim(cell);
    if (c.empty()) return false;
    if (eval_expr_strict(c, nullptr, out)) return true;
    return false;
}

bool parse_matrix_text(const std::string& raw, std::vector<std::vector<double>>& m) {
    std::string s = trim(raw);
    if (s.empty()) return false;

    // LaTeX matrix environments: \begin{pmatrix} ... \end{pmatrix}
    for (const char* env : {"pmatrix", "bmatrix", "matrix", "smallmatrix"}) {
        std::string beg = std::string("\\begin{") + env + "}";
        size_t bp = s.find(beg);
        if (bp == std::string::npos) continue;
        std::string endtok = std::string("\\end{") + env + "}";
        size_t ep = s.find(endtok, bp + beg.size());
        if (ep == std::string::npos) return false;
        std::string body = s.substr(bp + beg.size(), ep - (bp + beg.size()));
        // Split rows on \\ (double backslash), cells on &.
        std::string norm;
        for (size_t i = 0; i < body.size(); ++i) {
            if (body[i] == '\\' && i + 1 < body.size() && body[i + 1] == '\\') {
                norm.push_back(';');
                ++i;
            } else norm.push_back(body[i]);
        }
        auto row_strs = split_top(norm, ";");
        std::vector<std::vector<double>> rows;
        for (auto& rs : row_strs) {
            if (trim(rs).empty()) continue;
            auto cells = split_top(rs, "&");
            std::vector<double> row;
            for (auto& cell : cells) {
                double v = 0;
                if (!eval_real_cell(cell, v)) { row.clear(); break; }
                row.push_back(v);
            }
            if (!row.empty()) rows.push_back(row);
        }
        if (!rows.empty()) { m = rows; return true; }
    }

    // Core JSON-ish nested matrix [[...],[...]] or [[...]; [...]]
    if (s.find("[[") != std::string::npos) {
        size_t open = s.find("[[");
        // Find matching closing double bracket or the matching bracket for the outer '['.
        size_t i = open;
        int depth = 0;
        size_t close = std::string::npos;
        for (; i < s.size(); ++i) {
            if (s[i] == '[') ++depth;
            else if (s[i] == ']') {
                --depth;
                if (depth == 0) { close = i; break; }
            }
        }
        if (close == std::string::npos) return false;
        std::string body = s.substr(open + 1, close - open - 1); // [ ... ] outer
        body = trim(body);
        std::vector<std::vector<double>> rows;
        if (!body.empty() && body.front() == '[') {
            // Collect each top-level [...] row.
            size_t pos = 0;
            while (pos < body.size()) {
                while (pos < body.size() && (std::isspace(static_cast<unsigned char>(body[pos])) ||
                                             body[pos] == ',' || body[pos] == ';')) ++pos;
                if (pos >= body.size()) break;
                if (body[pos] != '[') break;
                size_t rstart = pos;
                int d = 0;
                size_t rend = std::string::npos;
                for (size_t k = pos; k < body.size(); ++k) {
                    if (body[k] == '[') ++d;
                    else if (body[k] == ']') {
                        --d;
                        if (d == 0) { rend = k; break; }
                    }
                }
                if (rend == std::string::npos) return false;
                std::string inner = body.substr(rstart + 1, rend - rstart - 1);
                auto cells = split_top(inner, ",");
                std::vector<double> row;
                for (auto& cell : cells) {
                    double v = 0;
                    if (!eval_real_cell(cell, v)) { row.clear(); break; }
                    row.push_back(v);
                }
                if (row.empty()) return false;
                rows.push_back(row);
                pos = rend + 1;
            }
        } else {
            // Semicolon-separated rows without inner brackets: "a, b; c, d"
            auto row_strs = split_top(body, ";");
            for (auto& rs : row_strs) {
                std::string r = trim(rs);
                if (r.size() >= 2 && r.front() == '[' && r.back() == ']') r = r.substr(1, r.size() - 2);
                auto cells = split_top(r, ",");
                std::vector<double> row;
                for (auto& cell : cells) {
                    double v = 0;
                    if (!eval_real_cell(cell, v)) { row.clear(); break; }
                    row.push_back(v);
                }
                if (!row.empty()) rows.push_back(row);
            }
        }
        if (!rows.empty()) { m = rows; return true; }
    }

    // Single-bracket semicolon matrix: [a, b; c, d]
    if (s.front() == '[' && s.back() == ']' && s.find("[[") == std::string::npos &&
        s.find(';') != std::string::npos) {
        std::string body = s.substr(1, s.size() - 2);
        auto row_strs = split_top(body, ";");
        std::vector<std::vector<double>> rows;
        for (auto& rs : row_strs) {
            auto cells = split_top(rs, ",");
            std::vector<double> row;
            for (auto& cell : cells) {
                double v = 0;
                if (!eval_real_cell(cell, v)) { row.clear(); break; }
                row.push_back(v);
            }
            if (!row.empty()) rows.push_back(row);
        }
        if (!rows.empty()) { m = rows; return true; }
    }
    return false;
}

bool parse_vector_text(const std::string& raw, std::vector<double>& out) {
    std::string s = trim(raw);
    if (s.size() < 2) return false;
    if (!((s.front() == '(' && s.back() == ')') || (s.front() == '[' && s.back() == ']')))
        return false;
    if (s.rfind("[[", 0) == 0) return false;
    std::string inner = s.substr(1, s.size() - 2);
    auto cells = split_top(inner, ",");
    if (cells.empty()) return false;
    std::vector<double> v;
    for (auto& cell : cells) {
        double x = 0;
        if (!eval_expr_strict(cell, nullptr, x)) return false;
        v.push_back(x);
    }
    out = v;
    return true;
}

json parse_value(const std::string& raw) {
    std::string s = trim(raw);
    if (s.empty()) return nullptr;
    // Complex-valued strings must stay textual: the real parser drops any
    // complex cell and could return a bogus partial real matrix. Detect the
    // imaginary unit as a token (not the 'i' inside sin/pi/increasing).
    bool complex_text = false;
    for (size_t p = 0; p < s.size() && !complex_text; ++p) {
        if (s[p] != 'i' && s[p] != 'I') continue;
        bool left_ok = p == 0 || (!std::isalnum(static_cast<unsigned char>(s[p - 1])) &&
                                  s[p - 1] != '_');
        bool right_ok = p + 1 == s.size() ||
                        (!std::isalnum(static_cast<unsigned char>(s[p + 1])) &&
                         s[p + 1] != '_');
        if (left_ok && right_ok) complex_text = true;
    }
    if (!complex_text) {
        // matrix
        if (s.find("[[") != std::string::npos || s.find("\\begin{") != std::string::npos ||
            (s.size() >= 2 && s.front() == '[' && s.back() == ']' && s.find(';') != std::string::npos)) {
            std::vector<std::vector<double>> m;
            if (parse_matrix_text(s, m)) {
                json j = json::array();
                for (auto& r : m) j.push_back(r);
                return j;
            }
        }
        // vector / parenthesized tuple
        std::vector<double> vec;
        if (parse_vector_text(s, vec)) return json(vec);
    }
    // numeric expression
    double v = 0;
    if (eval_expr_strict(s, nullptr, v)) return v;
    // Dimensionless numeric fields may carry a trailing angle unit.
    {
        std::string lower_s = lower(s);
        const std::string suffix = " deg";
        if (lower_s.size() > suffix.size() &&
            lower_s.compare(lower_s.size() - suffix.size(), suffix.size(), suffix) == 0) {
            std::string numeric = trim(s.substr(0, s.size() - suffix.size()));
            if (eval_expr_strict(numeric, nullptr, v)) return v;
        }
    }
    // strip trailing punctuation
    std::string t = s;
    while (!t.empty() && (t.back() == '.' || t.back() == ',' || t.back() == ';')) t.pop_back();
    if (eval_expr_strict(t, nullptr, v)) return v;
    // boolean-ish
    std::string lt = lower(s);
    if (lt == "yes" || lt == "true") return true;
    if (lt == "no" || lt == "false") return false;
    return s;
}

json answer_object(const std::string& answer_json) {
    try { return json::parse(answer_json); }
    catch (...) { return json{{"text", answer_json}, {"candidates", json::array({answer_json})}}; }
}

std::vector<std::string> candidate_strings(const json& ans) {
    std::vector<std::string> out;
    auto push = [&](const std::string& s) {
        std::string t = trim(s);
        if (!t.empty() && std::find(out.begin(), out.end(), t) == out.end()) out.push_back(t);
    };
    if (ans.is_string()) { push(ans.get<std::string>()); return out; }
    if (ans.contains("text") && ans["text"].is_string()) push(ans["text"].get<std::string>());
    if (ans.contains("candidates") && ans["candidates"].is_array())
        for (const auto& c : ans["candidates"]) if (c.is_string()) push(c.get<std::string>());
    for (const char* key : {"solution", "result_expr", "canonical_result", "solution_set", "simplified_result"}) {
        if (ans.contains(key) && ans[key].is_string()) push(ans[key].get<std::string>());
    }
    if (ans.contains("finite_solutions") && ans["finite_solutions"].is_array())
        for (const auto& c : ans["finite_solutions"])
            push(c.is_string() ? c.get<std::string>() : c.dump());
    if (ans.contains("functions") && ans["functions"].is_array())
        for (const auto& c : ans["functions"])
            push(c.is_string() ? c.get<std::string>() : c.dump());
    return out;
}

// ---------------------------------------------------------------------------
// Named assignment extraction (topic/ODE/geometry/LA responses)
// ---------------------------------------------------------------------------

using NamedMap = std::map<std::string, std::vector<json>>;

void add_named(NamedMap& nm, const std::string& key, const json& val) {
    std::string k = trim(key);
    if (k.empty()) return;
    auto& vec = nm[k];
    if (std::find(vec.begin(), vec.end(), val) == vec.end()) vec.push_back(val);
}

void parse_assignments(const std::string& text, NamedMap& nm, int depth = 0);

void parse_rhs_inner_assignments(const std::string& rhs, NamedMap& nm, int depth) {
    if (depth > 6) return;
    std::string r = trim(rhs);
    if (r.size() >= 2 && r.front() == '(' && r.back() == ')')
        r = r.substr(1, r.size() - 2);
    parse_assignments(r, nm, depth + 1);
}

void parse_assignments(const std::string& text, NamedMap& nm, int depth) {
    if (depth > 6) return;
    std::string t = trim(text);
    if (t.empty()) return;
    // Split top-level by commas and newlines.
    std::string norm = t;
    for (char& c : norm) if (c == '\n') c = ',';
    auto parts = split_top(norm, ",");
    for (auto& part_raw : parts) {
        std::string part = trim(part_raw);
        if (part.empty()) continue;
        // Special pattern: "sigma = (sigma_1 = 3.1, sigma_2 = 1.3)".
        size_t eq = find_top_eq(part);
        size_t sep_len = 1;
        if (eq == std::string::npos) {
            size_t tilde = find_top_approx_sep(part);
            if (tilde != std::string::npos) {
                eq = tilde;
                sep_len = ((unsigned char)part[tilde] == 0xE2) ? 3 : 1;
            }
        }
        if (eq != std::string::npos) {
            std::string lhs = trim(part.substr(0, eq));
            std::string rhs = trim(part.substr(eq + sep_len));
            if (lhs.empty() || rhs.empty()) continue;
            json val = parse_value(rhs);
            add_named(nm, lhs, val);
            // If rhs is parenthesized and contains nested '=', parse nested assignments too.
            if (rhs.size() >= 2 && rhs.front() == '(' && rhs.back() == ')' && rhs.find('=') != std::string::npos)
                parse_rhs_inner_assignments(rhs, nm, depth);
            // Sometimes lhs itself is a compound list like "a = 1, b = 2" already split.
        } else {
            // If a parenthesized part contains assignments, parse inside.
            if (part.size() >= 2 && part.front() == '(' && part.back() == ')' && part.find('=') != std::string::npos)
                parse_rhs_inner_assignments(part, nm, depth);
        }
    }
}

NamedMap collect_named(const json& ans) {
    NamedMap nm;
    if (ans.is_object()) {
        if (ans.contains("fields") && ans["fields"].is_object()) {
            for (auto it = ans["fields"].begin(); it != ans["fields"].end(); ++it)
                add_named(nm, it.key(), it.value());
        }
        auto add_raw = [&](const char* key) {
            if (!ans.contains(key) || ans[key].is_null()) return;
            if (ans[key].is_string()) {
                std::string s = ans[key].get<std::string>();
                add_named(nm, key, parse_value(s));
                parse_assignments(s, nm);
            } else if (ans[key].is_object() && ans[key].contains("plain") &&
                       ans[key]["plain"].is_string()) {
                std::string s = ans[key]["plain"].get<std::string>();
                add_named(nm, key, parse_value(s));
                parse_assignments(s, nm);
            } else {
                add_named(nm, key, ans[key]);
            }
        };
        for (const char* key : {"solution", "canonical_result", "result_expr", "solution_set",
                                "simplified_result", "expression", "value", "result"})
            add_raw(key);
        if (ans.contains("functions") && ans["functions"].is_array()) {
            for (const auto& f : ans["functions"]) {
                if (f.is_string()) parse_assignments(f.get<std::string>(), nm);
            }
        }
        if (ans.contains("candidates") && ans["candidates"].is_array()) {
            for (const auto& c : ans["candidates"]) {
                if (c.is_string()) parse_assignments(c.get<std::string>(), nm);
            }
        }
    } else if (ans.is_string()) {
        parse_assignments(ans.get<std::string>(), nm);
    }
    return nm;
}

const json* find_named(const NamedMap& nm, const std::string& key) {
    auto it = nm.find(key);
    if (it != nm.end() && !it->second.empty()) return &it->second.front();
    // Case-insensitive / whitespace-insensitive fallback.
    std::string lk = lower(squeeze_ws(key));
    for (const auto& kv : nm) {
        if (lower(squeeze_ws(kv.first)) == lk && !kv.second.empty()) return &kv.second.front();
    }
    return nullptr;
}

const std::vector<json>* find_named_all(const NamedMap& nm, const std::string& key) {
    auto it = nm.find(key);
    if (it != nm.end() && !it->second.empty()) return &it->second;
    std::string lk = lower(squeeze_ws(key));
    for (const auto& kv : nm) {
        if (lower(squeeze_ws(kv.first)) == lk && !kv.second.empty()) return &kv.second;
    }
    return nullptr;
}

// ---------------------------------------------------------------------------
// Numeric extraction from answer object
// ---------------------------------------------------------------------------

void flatten_numbers_into(const json& j, std::vector<double>& out) {
    if (j.is_number()) { out.push_back(j.get<double>()); return; }
    if (j.is_string()) {
        double v = 0;
        if (eval_expr_strict(j.get<std::string>(), nullptr, v)) out.push_back(v);
        return;
    }
    if (j.is_array()) {
        for (const auto& x : j) flatten_numbers_into(x, out);
        return;
    }
    if (j.is_object()) {
        if (j.contains("value")) { flatten_numbers_into(j["value"], out); return; }
        if (j.contains("re") || j.contains("im")) {
            out.push_back(j.value("re", 0.0));
            out.push_back(j.value("im", 0.0));
            return;
        }
        // Never flatten arbitrary structured fields here.
    }
}

std::vector<double> answer_numbers(const json& ans) {
    std::vector<double> out;
    if (ans.is_object() && ans.contains("finite_solutions") && ans["finite_solutions"].is_array()) {
        for (const auto& v : ans["finite_solutions"]) {
            json pv = v.is_string() ? parse_value(v.get<std::string>()) : v;
            flatten_numbers_into(pv, out);
        }
        if (!out.empty()) return out;
    }
    // Prefer solution text if present and non-empty.
    if (ans.is_object() && ans.contains("solution")) {
        json pv = ans["solution"].is_string() ? parse_value(ans["solution"].get<std::string>()) : ans["solution"];
        if (pv.is_number() || pv.is_array()) {
            std::vector<double> cand;
            flatten_numbers_into(pv, cand);
            if (!cand.empty()) return cand;
        }
    }
    // Parse numbers from candidate strings with expression-aware scan.
    for (const auto& s : candidate_strings(ans)) {
        // First: if the whole candidate evaluates numerically, use it.
        double whole = 0;
        if (eval_expr_strict(s, nullptr, whole)) {
            out.push_back(whole);
            return out;
        }
        // Try named assignment values if this string contains '='.
        NamedMap nm;
        parse_assignments(s, nm);
        for (const auto& kv : nm) {
            for (const auto& val : kv.second) {
                if (val.is_number()) out.push_back(val.get<double>());
                else if (val.is_array()) {
                    bool all_num = true;
                    std::vector<double> tmp;
                    std::function<void(const json&)> rec = [&](const json& x) {
                        if (x.is_number()) tmp.push_back(x.get<double>());
                        else if (x.is_array()) { for (auto& y : x) rec(y); }
                        else all_num = false;
                    };
                    rec(val);
                    if (all_num) out.insert(out.end(), tmp.begin(), tmp.end());
                }
            }
        }
        if (!out.empty()) return out;
    }
    // Fallback plain number scanner.
    for (const auto& s : candidate_strings(ans)) {
        size_t i = 0;
        while (i < s.size()) {
            size_t b = 0, e = 0;
            char prev = i ? s[i - 1] : '\0';
            bool ok = false;
            if (!(std::isalpha(static_cast<unsigned char>(prev)) || prev == '_' || prev == '^'))
                ok = starts_number(s, i, b, e);
            if (!ok) { ++i; continue; }
            try {
                std::string tok = s.substr(b, e - b);
                double v = std::stod(tok);
                // Absorb a simple rational suffix.
                if (e < s.size() && s[e] == '/') {
                    size_t nb = 0, ne = 0;
                    if (starts_number(s, e + 1, nb, ne) && s[e + 1] != '-' && s[e + 1] != '+') {
                        double den = std::stod(s.substr(nb, ne - nb));
                        if (den != 0) { v /= den; e = ne; }
                    }
                }
                out.push_back(v);
                i = e;
            } catch (...) { ++i; }
        }
    }
    return out;
}

std::vector<std::string> expression_candidates(const json& ans) {
    std::vector<std::string> out;
    auto add = [&](const std::string& s) {
        std::string t = trim(s);
        if (t.empty()) return;
        if (std::find(out.begin(), out.end(), t) == out.end()) out.push_back(t);
    };
    if (ans.is_string()) { add(ans.get<std::string>()); return out; }
    for (const char* key : {"result_expr", "canonical_result", "simplified_result", "solution", "text"}) {
        if (ans.contains(key) && ans[key].is_string()) add(ans[key].get<std::string>());
    }
    if (ans.contains("candidates") && ans["candidates"].is_array())
        for (const auto& c : ans["candidates"]) if (c.is_string()) add(c.get<std::string>());
    if (ans.contains("functions") && ans["functions"].is_array())
        for (const auto& c : ans["functions"]) if (c.is_string()) {
            const std::string s = c.get<std::string>();
            add(s);
            size_t sep = find_top_eq(s);
            size_t sep_len = 1;
            if (sep == std::string::npos) {
                sep = find_top_approx_sep(s);
                if (sep != std::string::npos)
                    sep_len = ((unsigned char)s[sep] == 0xE2) ? 3 : 1;
            }
            if (sep != std::string::npos) add(s.substr(sep + sep_len));
        }
    return out;
}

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

// ---------------------------------------------------------------------------
// Complex matrices/vectors helpers
// ---------------------------------------------------------------------------

using CMatrix = std::vector<std::vector<cd>>;

bool is_num_pair(const json& x) {
    return x.is_array() && x.size() == 2 && x[0].is_number() && x[1].is_number();
}

bool cell_is_complex_marker(const json& x) {
    if (is_num_pair(x)) return true;
    if (x.is_string()) {
        std::string s = x.get<std::string>();
        return has_imaginary_token(s) || s.find(',') != std::string::npos;
    }
    return false;
}

// Detect expected JSON representing a complex matrix (rows -> cols -> pair/string)
// or a complex vector (entries -> pair/string).  `as_matrix` distinguishes:
// 3-deep is matrix, 2-deep with pair/string entries is vector.
bool expected_is_complex_matrix(const json& exp) {
    if (!exp.is_array() || exp.empty()) return false;
    for (const auto& row : exp) {
        if (!row.is_array() || row.empty()) return false;
        for (const auto& cell : row) {
            if (cell.is_array()) {
                if (!is_num_pair(cell)) return false;
            } else if (!cell_is_complex_marker(cell)) {
                return false;
            }
        }
    }
    bool has_pair = false;
    for (const auto& row : exp)
        for (const auto& cell : row)
            if (cell.is_array() || (cell.is_string() && cell_is_complex_marker(cell))) has_pair = true;
    return has_pair;
}

bool expected_is_complex_scalar(const json& exp) {
    if (is_num_pair(exp)) return false; // shape-ambiguous with a 2-vector; handled contextually
    if (exp.is_string()) return has_imaginary_token(exp.get<std::string>());
    return false;
}

bool expected_is_complex_vector(const json& exp) {
    if (!exp.is_array() || exp.empty()) return false;
    for (const auto& cell : exp) {
        if (cell.is_array()) {
            if (!is_num_pair(cell)) return false;
        } else if (!(cell.is_number() || cell.is_string())) {
            return false;
        }
    }
    // If entries are all arrays of 2 numbers this could also be a real 2-column matrix.
    bool any_pair = false;
    for (const auto& cell : exp) if (is_num_pair(cell)) any_pair = true;
    return any_pair;
}

std::optional<cd> expected_cell_complex(const json& cell) {
    if (cell.is_number()) return cd(cell.get<double>(), 0);
    if (is_num_pair(cell)) return cd(cell[0].get<double>(), cell[1].get<double>());
    if (cell.is_string()) {
        cd z;
        if (eval_complex_expr(cell.get<std::string>(), z)) return z;
        return parse_complex_token(cell.get<std::string>());
    }
    return std::nullopt;
}

CMatrix expected_cmatrix(const json& exp) {
    CMatrix out;
    if (!exp.is_array()) return out;
    for (const auto& row : exp) {
        if (!row.is_array()) return {};
        std::vector<cd> r;
        for (const auto& cell : row) {
            auto z = expected_cell_complex(cell);
            if (!z) return {};
            r.push_back(*z);
        }
        out.push_back(r);
    }
    return out;
}

std::vector<cd> expected_cvector(const json& exp) {
    std::vector<cd> out;
    if (!exp.is_array()) return out;
    for (const auto& cell : exp) {
        auto z = expected_cell_complex(cell);
        if (!z) return {};
        out.push_back(*z);
    }
    return out;
}

bool eval_complex_cell(const std::string& raw, cd& out) {
    if (eval_complex_expr(raw, out)) return true;
    // Strip enclosing braces/parens again for simple pair notation.
    std::string t = trim(raw);
    if (t.size() >= 2 && t.front() == '(' && t.back() == ')') {
        std::string inner = trim(t.substr(1, t.size() - 2));
        auto cells = split_top(inner, ",");
        if (cells.size() == 2) {
            cd a, b;
            if (eval_complex_expr(cells[0], a) && eval_complex_expr(cells[1], b)) {
                out = cd(a.real(), b.real());
                return true;
            }
        }
    }
    return false;
}

bool parse_complex_matrix_text(const std::string& raw, CMatrix& m) {
    std::string s = trim(raw);
    if (s.empty()) return false;
    // LaTeX matrix env.
    for (const char* env : {"pmatrix", "bmatrix", "matrix", "smallmatrix"}) {
        std::string beg = std::string("\\begin{") + env + "}";
        size_t bp = s.find(beg);
        if (bp == std::string::npos) continue;
        std::string endtok = std::string("\\end{") + env + "}";
        size_t ep = s.find(endtok, bp + beg.size());
        if (ep == std::string::npos) return false;
        std::string body = s.substr(bp + beg.size(), ep - (bp + beg.size()));
        std::string norm;
        for (size_t i = 0; i < body.size(); ++i) {
            if (body[i] == '\\' && i + 1 < body.size() && body[i + 1] == '\\') {
                norm.push_back(';'); ++i;
            } else norm.push_back(body[i]);
        }
        auto row_strs = split_top(norm, ";");
        CMatrix rows;
        for (auto& rs : row_strs) {
            if (trim(rs).empty()) continue;
            auto cells = split_top(rs, "&");
            std::vector<cd> row;
            for (auto& cell : cells) {
                cd z;
                if (!eval_complex_cell(cell, z)) { row.clear(); break; }
                row.push_back(z);
            }
            if (!row.empty()) rows.push_back(row);
        }
        if (!rows.empty()) { m = rows; return true; }
    }
    if (s.find("[[") != std::string::npos) {
        size_t open = s.find("[[");
        size_t i = open;
        int depth = 0;
        size_t close = std::string::npos;
        for (; i < s.size(); ++i) {
            if (s[i] == '[') ++depth;
            else if (s[i] == ']') {
                --depth;
                if (depth == 0) { close = i; break; }
            }
        }
        if (close == std::string::npos) return false;
        std::string body = trim(s.substr(open + 1, close - open - 1));
        CMatrix rows;
        if (!body.empty() && body.front() == '[') {
            size_t pos = 0;
            while (pos < body.size()) {
                while (pos < body.size() && (std::isspace(static_cast<unsigned char>(body[pos])) ||
                                             body[pos] == ',' || body[pos] == ';')) ++pos;
                if (pos >= body.size()) break;
                if (body[pos] != '[') break;
                size_t rstart = pos;
                int d = 0;
                size_t rend = std::string::npos;
                for (size_t k = pos; k < body.size(); ++k) {
                    if (body[k] == '[') ++d;
                    else if (body[k] == ']') {
                        --d;
                        if (d == 0) { rend = k; break; }
                    }
                }
                if (rend == std::string::npos) return false;
                std::string inner = body.substr(rstart + 1, rend - rstart - 1);
                auto cells = split_top(inner, ",");
                std::vector<cd> row;
                for (auto& cell : cells) {
                    cd z;
                    if (!eval_complex_cell(cell, z)) { row.clear(); break; }
                    row.push_back(z);
                }
                if (row.empty()) return false;
                rows.push_back(row);
                pos = rend + 1;
            }
        } else {
            auto row_strs = split_top(body, ";");
            for (auto& rs : row_strs) {
                std::string r = trim(rs);
                if (r.size() >= 2 && r.front() == '[' && r.back() == ']') r = r.substr(1, r.size() - 2);
                auto cells = split_top(r, ",");
                std::vector<cd> row;
                for (auto& cell : cells) {
                    cd z;
                    if (!eval_complex_cell(cell, z)) { row.clear(); break; }
                    row.push_back(z);
                }
                if (!row.empty()) rows.push_back(row);
            }
        }
        if (!rows.empty()) { m = rows; return true; }
    }
    if (s.front() == '[' && s.back() == ']' && s.find(';') != std::string::npos) {
        std::string body = s.substr(1, s.size() - 2);
        auto row_strs = split_top(body, ";");
        CMatrix rows;
        for (auto& rs : row_strs) {
            auto cells = split_top(rs, ",");
            std::vector<cd> row;
            for (auto& cell : cells) {
                cd z;
                if (!eval_complex_cell(cell, z)) { row.clear(); break; }
                row.push_back(z);
            }
            if (!row.empty()) rows.push_back(row);
        }
        if (!rows.empty()) { m = rows; return true; }
    }
    return false;
}

CMatrix extract_got_cmatrix(const json& ans) {
    // Named values first.
    NamedMap nm = collect_named(ans);
    for (const auto& kv : nm) {
        for (const auto& v : kv.second) {
            if (v.is_string()) {
                std::string t = v.get<std::string>();
                if (t.find("[[") != std::string::npos ||
                    t.find("\\begin{") != std::string::npos) {
                    CMatrix m;
                    if (parse_complex_matrix_text(t.substr(t.find("[[") == std::string::npos
                                                               ? t.find("\\begin{")
                                                               : t.find("[[")), m))
                        return m;
                }
            } else if (v.is_array() && !v.empty() && v[0].is_array()) {
                // Could already be a JSON numeric matrix or pair matrix.
                CMatrix m;
                bool ok = true;
                for (const auto& row : v) {
                    if (!row.is_array()) { ok = false; break; }
                    std::vector<cd> r;
                    for (const auto& cell : row) {
                        if (cell.is_number()) r.push_back(cd(cell.get<double>(), 0));
                        else if (is_num_pair(cell)) r.push_back(cd(cell[0].get<double>(), cell[1].get<double>()));
                        else if (cell.is_string()) {
                            cd z;
                            if (eval_complex_expr(cell.get<std::string>(), z)) r.push_back(z);
                            else { ok = false; break; }
                        } else { ok = false; break; }
                    }
                    if (!ok) break;
                    if (!r.empty()) m.push_back(r);
                }
                if (ok && !m.empty()) return m;
            }
        }
    }
    for (const auto& s : candidate_strings(ans)) {
        size_t pos = 0;
        size_t begin = s.find("[[");
        if (begin == std::string::npos) {
            begin = s.find("\\begin{");
            if (begin == std::string::npos) continue;
        }
        pos = begin;
        CMatrix m;
        if (parse_complex_matrix_text(s.substr(pos), m)) return m;
    }
    return {};
}

bool extract_got_cvector(const json& ans, std::vector<cd>& out) {
    // Named array values or strings in solution text.
    NamedMap nm = collect_named(ans);
    auto try_string = [&](const std::string& raw) -> bool {
        std::vector<cd> vec;
        std::string t = trim(raw);
        // Strip assignment prefix if present.
        size_t eq = find_top_eq(t);
        if (eq != std::string::npos) t = trim(t.substr(eq + 1));
        if (t.size() < 2) return false;
        if (!((t.front() == '(' && t.back() == ')') || (t.front() == '[' && t.back() == ']')))
            return false;
        if (t.rfind("[[", 0) == 0 || t.find("[[") != std::string::npos) return false;
        std::string inner = t.substr(1, t.size() - 2);
        auto cells = split_top(inner, ",");
        if (cells.size() < 2) return false;
        for (auto& cell : cells) {
            cd z;
            if (!eval_complex_cell(cell, z)) return false;
            vec.push_back(z);
        }
        out = vec;
        return true;
    };
    if (ans.is_object() && ans.contains("solution") && ans["solution"].is_string()) {
        if (try_string(ans["solution"].get<std::string>())) return true;
    }
    for (const auto& kv : nm) {
        for (const auto& v : kv.second) {
            if (v.is_string()) {
                if (try_string(v.get<std::string>())) return true;
            } else if (v.is_array() && !v.empty()) {
                std::vector<cd> vec;
                bool ok = true;
                for (const auto& cell : v) {
                    if (cell.is_number()) vec.push_back(cd(cell.get<double>(), 0));
                    else if (is_num_pair(cell)) vec.push_back(cd(cell[0].get<double>(), cell[1].get<double>()));
                    else if (cell.is_string()) {
                        cd z;
                        if (eval_complex_cell(cell.get<std::string>(), z)) vec.push_back(z);
                        else { ok = false; break; }
                    } else { ok = false; break; }
                }
                if (ok && !vec.empty()) { out = vec; return true; }
            }
        }
    }
    for (const auto& s : candidate_strings(ans)) if (try_string(s)) return true;
    // Last-resort scalar wrapped as one element.
    auto cl = answer_complex_list(ans);
    if (!cl.empty()) { out = cl; return true; }
    return false;
}

bool cmatrix_equal(const CMatrix& a, const CMatrix& b, double abs_tol, double rel_tol) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].size() != b[i].size()) return false;
        for (size_t j = 0; j < a[i].size(); ++j)
            if (!close_complex(a[i][j], b[i][j], abs_tol, rel_tol)) return false;
    }
    return true;
}

bool cvector_equal(const std::vector<cd>& a, const std::vector<cd>& b,
                   double abs_tol, double rel_tol) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (!close_complex(a[i], b[i], abs_tol, rel_tol)) return false;
    return true;
}

// ---------------------------------------------------------------------------
// Matrices and invariants
// ---------------------------------------------------------------------------

using Matrix = std::vector<std::vector<double>>;

bool parse_matrix_text(const std::string& raw, Matrix& m);

// ---------------------------------------------------------------------------
// Complex-aware matrix helpers for strict decomposition invariants
// ---------------------------------------------------------------------------

bool cmat_rectangular(const CMatrix& m) {
    if (m.empty() || m[0].empty()) return false;
    const size_t cols = m[0].size();
    for (const auto& r : m) if (r.size() != cols) return false;
    return true;
}

bool cmat_all_finite(const CMatrix& m) {
    for (const auto& r : m)
        for (const auto& z : r)
            if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) return false;
    return true;
}

std::optional<CMatrix> parse_cmatrix_json(const json& j) {
    if (j.is_string()) {
        std::string s = j.get<std::string>();
        CMatrix m;
        if (parse_complex_matrix_text(s, m) && cmat_rectangular(m) && cmat_all_finite(m))
            return m;
        Matrix rm;
        if (parse_matrix_text(s, rm) && !rm.empty() && !rm[0].empty()) {
            bool rect = true;
            for (const auto& r : rm) if (r.size() != rm[0].size()) { rect = false; break; }
            if (!rect) return std::nullopt;
            CMatrix cm;
            for (const auto& r : rm) {
                std::vector<cd> cr;
                cr.reserve(r.size());
                for (double v : r) cr.emplace_back(v, 0.0);
                cm.push_back(std::move(cr));
            }
            return cm;
        }
        return std::nullopt;
    }
    if (!j.is_array() || j.empty()) return std::nullopt;
    CMatrix out;
    for (const auto& row : j) {
        if (!row.is_array() || row.empty()) return std::nullopt;
        std::vector<cd> r;
        r.reserve(row.size());
        for (const auto& cell : row) {
            if (cell.is_number()) {
                r.emplace_back(cell.get<double>(), 0.0);
            } else if (is_num_pair(cell)) {
                r.emplace_back(cell[0].get<double>(), cell[1].get<double>());
            } else if (cell.is_string()) {
                cd z;
                if (eval_complex_expr(cell.get<std::string>(), z)) {
                    r.push_back(z);
                } else {
                    double v = 0.0;
                    if (!eval_expr_strict(cell.get<std::string>(), nullptr, v))
                        return std::nullopt;
                    r.emplace_back(v, 0.0);
                }
            } else if (cell.is_object() && cell.contains("re") && cell.contains("im") &&
                       cell["re"].is_number() && cell["im"].is_number()) {
                r.emplace_back(cell["re"].get<double>(), cell["im"].get<double>());
            } else {
                return std::nullopt;
            }
        }
        out.push_back(std::move(r));
    }
    if (!cmat_rectangular(out) || !cmat_all_finite(out)) return std::nullopt;
    return out;
}

std::optional<CMatrix> named_complex_matrix(const NamedMap& nm, const std::string& key) {
    const auto* vals = find_named_all(nm, key);
    if (!vals) return std::nullopt;
    for (const auto& v : *vals) {
        auto m = parse_cmatrix_json(v);
        if (m) return m;
    }
    return std::nullopt;
}

std::optional<CMatrix> get_named_cmatrix(const NamedMap& nm,
                                         std::initializer_list<const char*> keys) {
    for (const char* key : keys) {
        auto m = named_complex_matrix(nm, key);
        if (m) return m;
    }
    return std::nullopt;
}

CMatrix cmat_identity(size_t n) {
    CMatrix I(n, std::vector<cd>(n, cd(0.0, 0.0)));
    for (size_t i = 0; i < n; ++i) I[i][i] = cd(1.0, 0.0);
    return I;
}

bool cmat_to_eigen(const CMatrix& a, Eigen::MatrixXcd& out) {
    if (a.empty() || a[0].empty()) return false;
    const size_t cols = a[0].size();
    for (const auto& row : a)
        if (row.size() != cols) return false;
    out.resize(static_cast<Eigen::Index>(a.size()),
               static_cast<Eigen::Index>(cols));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < cols; ++j)
            out(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = a[i][j];
    return true;
}

CMatrix eigen_to_cmat(const Eigen::MatrixXcd& m) {
    CMatrix out(static_cast<size_t>(m.rows()),
                std::vector<cd>(static_cast<size_t>(m.cols()), cd(0.0, 0.0)));
    for (Eigen::Index i = 0; i < m.rows(); ++i)
        for (Eigen::Index j = 0; j < m.cols(); ++j)
            out[static_cast<size_t>(i)][static_cast<size_t>(j)] = m(i, j);
    return out;
}

bool matrix_to_eigen(const std::vector<std::vector<double>>& a,
                     Eigen::MatrixXd& out) {
    if (a.empty() || a[0].empty()) return false;
    const size_t cols = a[0].size();
    for (const auto& row : a)
        if (row.size() != cols) return false;
    out.resize(static_cast<Eigen::Index>(a.size()),
               static_cast<Eigen::Index>(cols));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < cols; ++j)
            out(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = a[i][j];
    return true;
}

CMatrix cmat_mul(const CMatrix& a, const CMatrix& b) {
    if (a.empty() || b.empty() || a[0].size() != b.size()) return {};
    Eigen::MatrixXcd ea, eb;
    if (!cmat_to_eigen(a, ea) || !cmat_to_eigen(b, eb)) return {};
    if (ea.cols() != eb.rows()) return {};
    return eigen_to_cmat(ea * eb);
}

CMatrix cmat_sub(const CMatrix& a, const CMatrix& b);
double cmat_norm(const CMatrix& m);

constexpr size_t kFullMatrixCheckThreshold = 64;

// Deterministic splitmix64 stream used by the randomized residual checks.
struct ResidualRng {
    uint64_t state;
    explicit ResidualRng(uint64_t seed) : state(seed) {}
    uint64_t next_u64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double next_unit() {
        // Map 53 bits into [-1, 1).
        const uint64_t bits = next_u64() >> 11;
        const double u = static_cast<double>(bits) / 9007199254740992.0;
        return 2.0 * u - 1.0;
    }
};

bool cproduct_multiply(const std::vector<const CMatrix*>& factors, CMatrix& out) {
    if (factors.empty() || !factors[0]) return false;
    CMatrix acc = *factors[0];
    for (size_t i = 1; i < factors.size(); ++i) {
        if (!factors[i]) return false;
        acc = cmat_mul(acc, *factors[i]);
        if (acc.empty()) return false;
    }
    out = std::move(acc);
    return true;
}

struct EigenFactors {
    std::vector<Eigen::MatrixXcd> mats;
    size_t rows = 0;
    size_t cols = 0;

    bool build(const std::vector<const CMatrix*>& factors) {
        mats.clear();
        if (factors.empty()) return false;
        for (const CMatrix* f : factors) {
            Eigen::MatrixXcd m;
            if (!f || !cmat_to_eigen(*f, m)) return false;
            mats.push_back(std::move(m));
        }
        for (size_t i = 1; i < mats.size(); ++i)
            if (mats[i - 1].cols() != mats[i].rows()) return false;
        rows = static_cast<size_t>(mats.front().rows());
        cols = static_cast<size_t>(mats.back().cols());
        return true;
    }

    Eigen::VectorXcd apply(const Eigen::VectorXcd& x) const {
        Eigen::VectorXcd y = x;
        for (size_t i = mats.size(); i-- > 0;) y = mats[i] * y;
        return y;
    }
};

// Compare two products of matrices. Small products (<= 64 in every dimension)
// are multiplied in full via Eigen; large products use deterministic
// Freivalds-style vector residuals so verification stays O(k n^2) per trial
// instead of multiplying full dense matrices.
bool cproduct_close(const std::vector<const CMatrix*>& lhs,
                    const std::vector<const CMatrix*>& rhs,
                    double tol, double scale) {
    if (lhs.empty() || rhs.empty()) return false;
    size_t max_dim = 0;
    for (const CMatrix* f : lhs) {
        if (!f) return false;
        max_dim = std::max(max_dim, f->size());
        if (!f->empty()) max_dim = std::max(max_dim, (*f)[0].size());
    }
    for (const CMatrix* f : rhs) {
        if (!f) return false;
        max_dim = std::max(max_dim, f->size());
        if (!f->empty()) max_dim = std::max(max_dim, (*f)[0].size());
    }
    if (max_dim <= kFullMatrixCheckThreshold) {
        CMatrix a, b;
        if (!cproduct_multiply(lhs, a) || !cproduct_multiply(rhs, b)) return false;
        if (a.size() != b.size() || a[0].size() != b[0].size()) return false;
        CMatrix d = cmat_sub(a, b);
        if (d.empty()) return false;
        return cmat_norm(d) <= tol * scale;
    }
    EigenFactors lf, rf;
    if (!lf.build(lhs) || !rf.build(rhs)) return false;
    if (lf.rows != rf.rows || lf.cols != rf.cols) return false;
    ResidualRng rng(0x4f1bbcdcULL ^ (lf.rows * 1315423911ULL) ^
                    (lf.cols * 2654435761ULL));
    for (int trial = 0; trial < 8; ++trial) {
        Eigen::VectorXcd x(static_cast<Eigen::Index>(lf.cols));
        for (Eigen::Index i = 0; i < x.size(); ++i)
            x(i) = cd(rng.next_unit(), rng.next_unit());
        const double xnorm = x.norm();
        if (xnorm <= 1e-300) continue;
        Eigen::VectorXcd lx = lf.apply(x);
        Eigen::VectorXcd rx = rf.apply(x);
        if ((lx - rx).norm() > tol * scale * xnorm) return false;
    }
    return true;
}



CMatrix cmat_adjoint(const CMatrix& a) {
    if (a.empty()) return {};
    CMatrix t(a[0].size(), std::vector<cd>(a.size(), cd(0.0, 0.0)));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < a[0].size(); ++j)
            t[j][i] = std::conj(a[i][j]);
    return t;
}

CMatrix cmat_sub(const CMatrix& a, const CMatrix& b) {
    if (a.size() != b.size()) return {};
    CMatrix c = a;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].size() != b[i].size()) return {};
        for (size_t j = 0; j < a[i].size(); ++j) c[i][j] -= b[i][j];
    }
    return c;
}

double cmat_norm(const CMatrix& m) {
    double s = 0.0;
    for (const auto& r : m)
        for (const auto& z : r) s += std::norm(z);
    return std::sqrt(s);
}

bool is_lower_triangular_c(const CMatrix& m, double tol) {
    if (!cmat_rectangular(m)) return false;
    for (size_t i = 0; i < m.size(); ++i)
        for (size_t j = i + 1; j < m[i].size(); ++j)
            if (std::abs(m[i][j]) > tol) return false;
    return true;
}

bool is_upper_triangular_c(const CMatrix& m, double tol) {
    if (!cmat_rectangular(m)) return false;
    for (size_t i = 0; i < m.size(); ++i) {
        const size_t cols = m[i].size();
        for (size_t j = 0; j < std::min(i, cols); ++j)
            if (std::abs(m[i][j]) > tol) return false;
    }
    return true;
}

bool is_orthonormal_columns_c(const CMatrix& q, double tol) {
    if (!cmat_rectangular(q) || q.size() < q[0].size()) return false;
    if (!cmat_all_finite(q)) return false;
    Eigen::MatrixXcd eq;
    if (!cmat_to_eigen(q, eq)) return false;
    const size_t rows = q.size();
    const size_t cols = q[0].size();
    const double scale = std::max(1.0, std::sqrt(static_cast<double>(cols)));
    if (rows <= kFullMatrixCheckThreshold) {
        Eigen::MatrixXcd gram = eq.adjoint() * eq;
        gram -= Eigen::MatrixXcd::Identity(static_cast<Eigen::Index>(cols),
                                           static_cast<Eigen::Index>(cols));
        return gram.norm() <= tol * scale;
    }
    // Large matrices: exact column norms (O(m n)) plus randomized
    // Freivalds-style tests for the off-diagonal Gram entries.
    for (size_t j = 0; j < cols; ++j) {
        const double norm2 = eq.col(static_cast<Eigen::Index>(j)).squaredNorm();
        if (std::fabs(norm2 - 1.0) > tol * scale) return false;
    }
    ResidualRng rng(0x51a7f00dULL);
    for (int trial = 0; trial < 8; ++trial) {
        Eigen::VectorXcd x(static_cast<Eigen::Index>(cols));
        for (size_t j = 0; j < cols; ++j)
            x(static_cast<Eigen::Index>(j)) =
                cd(rng.next_unit(), rng.next_unit());
        Eigen::VectorXcd y = eq.adjoint() * (eq * x) - x;
        if (y.norm() > tol * scale * x.norm()) return false;
    }
    return true;
}

bool is_unitary_c(const CMatrix& q, double tol) {
    if (!cmat_rectangular(q) || q.size() != q[0].size()) return false;
    return is_orthonormal_columns_c(q, tol);
}

std::vector<double> real_symmetric_eigenvalues(std::vector<std::vector<double>> a) {
    const size_t n = a.size();
    if (n == 0) return {};
    Eigen::MatrixXd em;
    if (!matrix_to_eigen(a, em)) return {};
    em = 0.5 * (em + em.transpose());
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(em);
    if (solver.info() != Eigen::Success) return {};
    std::vector<double> vals(static_cast<size_t>(solver.eigenvalues().size()));
    for (Eigen::Index i = 0; i < solver.eigenvalues().size(); ++i)
        vals[static_cast<size_t>(i)] = solver.eigenvalues()(i);
    return vals;
}

std::vector<double> hermitian_eigenvalues(const CMatrix& h) {
    const size_t n = h.size();
    if (n == 0 || !cmat_rectangular(h) || h[0].size() != n) return {};
    Eigen::MatrixXcd eh;
    if (!cmat_to_eigen(h, eh)) return {};
    eh = 0.5 * (eh + eh.adjoint());
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(eh);
    if (solver.info() != Eigen::Success) return {};
    std::vector<double> vals(static_cast<size_t>(solver.eigenvalues().size()));
    for (Eigen::Index i = 0; i < solver.eigenvalues().size(); ++i)
        vals[static_cast<size_t>(i)] = solver.eigenvalues()(i);
    return vals;
}

bool is_hermitian_psd_c(const CMatrix& p, double tol) {
    if (!cmat_rectangular(p) || p.size() != p[0].size()) return false;
    if (!cmat_all_finite(p)) return false;
    double scale = std::max(1.0, cmat_norm(p));
    CMatrix diff = cmat_sub(p, cmat_adjoint(p));
    if (diff.empty() || cmat_norm(diff) > tol * scale) return false;
    auto ev = hermitian_eigenvalues(p);
    if (ev.empty()) return false;
    double min_eig = *std::min_element(ev.begin(), ev.end());
    return min_eig >= -tol * scale;
}

bool is_invertible_c(const CMatrix& p, double tol) {
    if (!cmat_rectangular(p) || p.size() != p[0].size()) return false;
    if (!cmat_all_finite(p)) return false;
    if (cmat_norm(p) <= tol) return false;
    Eigen::MatrixXcd ep;
    if (!cmat_to_eigen(p, ep)) return false;
    Eigen::JacobiSVD<Eigen::MatrixXcd> svd(ep);
    const auto& s = svd.singularValues();
    if (s.size() == 0 || s(0) <= tol) return false;
    const double smax = s(0);
    const double smin = s(s.size() - 1);
    return (smin / smax) > tol;
}

bool is_diagonal_c(const CMatrix& m, double tol) {
    if (!cmat_rectangular(m)) return false;
    for (size_t i = 0; i < m.size(); ++i)
        for (size_t j = 0; j < m[i].size(); ++j)
            if (i != j && std::abs(m[i][j]) > tol) return false;
    return true;
}

std::vector<Matrix> all_matrices_in(const json& ans) {
    std::vector<Matrix> out;
    // Named matrices first (map order deterministic).
    NamedMap nm = collect_named(ans);
    for (const auto& kv : nm) {
        for (const auto& v : kv.second) {
            if (v.is_array() && !v.empty() && v[0].is_array()) {
                Matrix m;
                bool ok = true;
                for (const auto& row : v) {
                    if (!row.is_array()) { ok = false; break; }
                    std::vector<double> r;
                    for (const auto& x : row) {
                        if (x.is_number()) r.push_back(x.get<double>());
                        else { ok = false; break; }
                    }
                    if (!ok) break;
                    m.push_back(r);
                }
                if (ok && !m.empty()) out.push_back(m);
            }
        }
    }
    if (!out.empty()) return out;
    for (const auto& s : candidate_strings(ans)) {
        size_t pos = 0;
        while ((pos = s.find("[[", pos)) != std::string::npos) {
            Matrix m;
            if (parse_matrix_text(s.substr(pos), m)) out.push_back(m);
            pos += 2;
        }
    }
    return out;
}

std::optional<Matrix> named_matrix(const NamedMap& nm, const std::string& key) {
    auto cm = named_complex_matrix(nm, key);
    if (!cm) return std::nullopt;
    Matrix out;
    for (const auto& row : *cm) {
        std::vector<double> r;
        r.reserve(row.size());
        for (const auto& z : row) {
            if (std::fabs(z.imag()) > 1e-9) return std::nullopt;
            r.push_back(z.real());
        }
        out.push_back(std::move(r));
    }
    return out;
}

bool matrix_equal(const Matrix& a, const Matrix& b, double abs_tol, double rel_tol) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].size() != b[i].size()) return false;
        for (size_t j = 0; j < a[i].size(); ++j)
            if (!close_num(a[i][j], b[i][j], abs_tol, rel_tol)) return false;
    }
    return true;
}

Matrix mat_mul(const Matrix& a, const Matrix& b) {
    if (a.empty() || b.empty() || a[0].size() != b.size()) return {};
    Eigen::MatrixXd ea, eb;
    if (!matrix_to_eigen(a, ea) || !matrix_to_eigen(b, eb)) return {};
    if (ea.cols() != eb.rows()) return {};
    Eigen::MatrixXd ec = ea * eb;
    Matrix c(static_cast<size_t>(ec.rows()),
             std::vector<double>(static_cast<size_t>(ec.cols()), 0.0));
    for (Eigen::Index i = 0; i < ec.rows(); ++i)
        for (Eigen::Index j = 0; j < ec.cols(); ++j)
            c[static_cast<size_t>(i)][static_cast<size_t>(j)] = ec(i, j);
    return c;
}

Matrix mat_transpose(const Matrix& a) {
    if (a.empty()) return {};
    Matrix t(a[0].size(), std::vector<double>(a.size(), 0.0));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < a[0].size(); ++j) t[j][i] = a[i][j];
    return t;
}

Matrix mat_identity(size_t n) {
    Matrix I(n, std::vector<double>(n, 0.0));
    for (size_t i = 0; i < n; ++i) I[i][i] = 1.0;
    return I;
}

bool mat_close_identity(const Matrix& a, double tol) {
    if (a.empty() || a.size() != a[0].size()) return false;
    size_t n = a.size();
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            if (!close_num(i == j ? 1.0 : 0.0, a[i][j], tol, 0.0)) return false;
    return true;
}

bool mat_diagonal(const Matrix& a, double tol) {
    if (a.empty()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < a[i].size(); ++j)
            if (i != j && !close_num(0.0, a[i][j], tol, 0.0)) return false;
    return true;
}

Matrix parse_expected_matrix(const json& j) {
    Matrix m;
    if (!j.is_array()) return m;
    for (const auto& row : j) {
        if (row.is_array()) {
            std::vector<double> r;
            for (const auto& x : row) {
                if (x.is_number()) r.push_back(x.get<double>());
                else if (x.is_string()) {
                    double v = 0;
                    if (eval_expr_strict(x.get<std::string>(), nullptr, v)) r.push_back(v);
                }
            }
            m.push_back(r);
        } else if (row.is_number()) {
            m.push_back({row.get<double>()});
        }
    }
    return m;
}

// ---------------------------------------------------------------------------
// Comparison primitives
// ---------------------------------------------------------------------------

struct CellKey {
    long long x;
    long long y;
    bool operator==(const CellKey& other) const { return x == other.x && y == other.y; }
};

struct CellKeyHash {
    size_t operator()(const CellKey& k) const {
        uint64_t a = static_cast<uint64_t>(k.x);
        uint64_t b = static_cast<uint64_t>(k.y);
        a ^= a >> 33; a *= 0xff51afd7ed558ccdULL; a ^= a >> 33;
        b ^= b >> 33; b *= 0xc4ceb9fe1a85ec53ULL; b ^= b >> 33;
        return static_cast<size_t>(a ^ (b + 0x9e3779b97f4a7c15ULL + (a << 6) + (a >> 2)));
    }
};

bool cell_coords(double value, double cell, long long& out) {
    if (!(cell > 0.0) || !std::isfinite(cell)) return false;
    const double q = std::floor(value / cell);
    if (!std::isfinite(q) || q < -4e15 || q > 4e15) return false;
    out = static_cast<long long>(q);
    return true;
}

// O(n log n) sorted fast path for 1-D multisets; falls back to a spatial
// bucket index (O(n) average) and finally an exact linear scan.
bool match_multiset(const std::vector<double>& e, const std::vector<double>& a,
                    double abs_tol, double rel_tol, std::string& detail) {
    if (e.size() != a.size()) {
        detail = "cardinality mismatch: expected " + std::to_string(e.size()) +
                 " values, got " + std::to_string(a.size());
        return false;
    }
    const size_t n = e.size();
    if (n == 0) return true;
    {
        std::vector<double> es = e;
        std::vector<double> as = a;
        std::sort(es.begin(), es.end());
        std::sort(as.begin(), as.end());
        bool ok = true;
        for (size_t i = 0; i < n; ++i) {
            if (!close_num(es[i], as[i], abs_tol, rel_tol)) { ok = false; break; }
        }
        if (ok) return true;
    }
    double max_abs = 1.0;
    for (double v : e) max_abs = std::max(max_abs, std::fabs(v));
    for (double v : a) max_abs = std::max(max_abs, std::fabs(v));
    const double cell = std::max(abs_tol, rel_tol * max_abs);
    bool use_buckets = cell > 0.0 && std::isfinite(cell);
    std::unordered_map<CellKey, std::vector<size_t>, CellKeyHash> buckets;
    if (use_buckets) {
        buckets.reserve(n * 2);
        for (size_t j = 0; j < n; ++j) {
            long long cx = 0;
            if (!cell_coords(a[j], cell, cx)) { use_buckets = false; break; }
            buckets[CellKey{cx, 0}].push_back(j);
        }
    }
    std::vector<char> used(n, 0);
    for (size_t i = 0; i < n; ++i) {
        bool found = false;
        if (use_buckets) {
            long long cx = 0;
            if (cell_coords(e[i], cell, cx)) {
                for (long long dx = -1; dx <= 1 && !found; ++dx) {
                    auto it = buckets.find(CellKey{cx + dx, 0});
                    if (it == buckets.end()) continue;
                    for (size_t j : it->second) {
                        if (!used[j] && close_num(e[i], a[j], abs_tol, rel_tol)) {
                            used[j] = 1;
                            found = true;
                            break;
                        }
                    }
                }
            }
        }
        if (!found) {
            for (size_t j = 0; j < n; ++j) {
                if (!used[j] && close_num(e[i], a[j], abs_tol, rel_tol)) {
                    used[j] = 1;
                    found = true;
                    break;
                }
            }
        }
        if (!found) {
            detail = "missing expected value " + fmt_num(e[i]) + " in core answer";
            return false;
        }
    }
    return true;
}

bool match_multiset_c(const std::vector<cd>& e, const std::vector<cd>& a,
                      double abs_tol, double rel_tol, std::string& detail) {
    if (e.size() != a.size()) {
        detail = "cardinality mismatch: expected " + std::to_string(e.size()) +
                 " values, got " + std::to_string(a.size());
        return false;
    }
    const size_t n = e.size();
    if (n == 0) return true;
    {
        std::vector<cd> es = e;
        std::vector<cd> as = a;
        auto cmp = [](const cd& x, const cd& y) {
            if (x.real() != y.real()) return x.real() < y.real();
            return x.imag() < y.imag();
        };
        std::sort(es.begin(), es.end(), cmp);
        std::sort(as.begin(), as.end(), cmp);
        bool ok = true;
        for (size_t i = 0; i < n; ++i) {
            if (!close_complex(es[i], as[i], abs_tol, rel_tol)) { ok = false; break; }
        }
        if (ok) return true;
    }
    double max_abs = 1.0;
    for (const auto& z : e) max_abs = std::max(max_abs, std::abs(z));
    for (const auto& z : a) max_abs = std::max(max_abs, std::abs(z));
    const double cell = std::max(abs_tol, rel_tol * max_abs);
    bool use_buckets = cell > 0.0 && std::isfinite(cell);
    std::unordered_map<CellKey, std::vector<size_t>, CellKeyHash> buckets;
    if (use_buckets) {
        buckets.reserve(n * 2);
        for (size_t j = 0; j < n; ++j) {
            long long cx = 0, cy = 0;
            if (!cell_coords(a[j].real(), cell, cx) ||
                !cell_coords(a[j].imag(), cell, cy)) {
                use_buckets = false;
                break;
            }
            buckets[CellKey{cx, cy}].push_back(j);
        }
    }
    std::vector<char> used(n, 0);
    for (size_t i = 0; i < n; ++i) {
        bool found = false;
        if (use_buckets) {
            long long cx = 0, cy = 0;
            if (cell_coords(e[i].real(), cell, cx) &&
                cell_coords(e[i].imag(), cell, cy)) {
                for (long long dx = -1; dx <= 1 && !found; ++dx) {
                    for (long long dy = -1; dy <= 1 && !found; ++dy) {
                        auto it = buckets.find(CellKey{cx + dx, cy + dy});
                        if (it == buckets.end()) continue;
                        for (size_t j : it->second) {
                            if (!used[j] && close_complex(e[i], a[j], abs_tol, rel_tol)) {
                                used[j] = 1;
                                found = true;
                                break;
                            }
                        }
                    }
                }
            }
        }
        if (!found) {
            for (size_t j = 0; j < n; ++j) {
                if (!used[j] && close_complex(e[i], a[j], abs_tol, rel_tol)) {
                    used[j] = 1;
                    found = true;
                    break;
                }
            }
        }
        if (!found) {
            detail = "missing expected complex value (" + fmt_num(e[i].real()) + "," +
                     fmt_num(e[i].imag()) + ") in core answer";
            return false;
        }
    }
    return true;
}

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

struct Interval { double lo, hi; bool lo_open, hi_open; };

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

// ---------------------------------------------------------------------------
// Decomposition invariants
// ---------------------------------------------------------------------------

bool compare_invariant(const json& exp, const json& ans, double abs_tol, double rel_tol,
                       std::string& detail) {
    if (!exp.is_object() || !exp.contains("op") || !exp["op"].is_string()) {
        detail = "decomposition_invariant expects {\"op\":..., \"matrix\":...}";
        return false;
    }
    std::string op = lower(exp["op"].get<std::string>());
    std::optional<CMatrix> A;
    if (exp.contains("matrix")) A = parse_cmatrix_json(exp["matrix"]);
    else if (exp.contains("A")) A = parse_cmatrix_json(exp["A"]);
    if (!A || !cmat_rectangular(*A)) {
        detail = "decomposition_invariant expected matrix is missing or invalid";
        return false;
    }
    NamedMap nm = collect_named(ans);
    const double tol = std::max({abs_tol, rel_tol, 1e-5});
    auto fail = [&](const std::string& msg) {
        detail = msg;
        return false;
    };
    auto is_square = [](const CMatrix& m) {
        return cmat_rectangular(m) && m.size() == m[0].size();
    };

    if (op == "lu") {
        auto L = get_named_cmatrix(nm, {"L"});
        auto U = get_named_cmatrix(nm, {"U"});
        if (!L || !U) return fail("LU answer did not contain L and U matrices");
        if (!is_square(*A)) return fail("LU expected matrix must be square");
        const size_t n = A->size();
        if (!is_square(*L) || !is_square(*U) || L->size() != n || U->size() != n)
            return fail("LU factor dimensions do not match A");
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!is_lower_triangular_c(*L, tol * scale))
            return fail("L is not lower triangular");
        if (!is_upper_triangular_c(*U, tol * scale))
            return fail("U is not upper triangular");
        auto P = get_named_cmatrix(nm, {"P"});
        if (P) {
            if (!is_square(*P) || P->size() != n)
                return fail("LU permutation matrix dimension mismatch");
            if (!cproduct_close({&*P, &*A}, {&*L, &*U}, tol, scale))
                return fail("P*A != L*U");
            detail = "LU invariant L lower triangular, U upper triangular, P*A=L*U satisfied";
        } else {
            if (!cproduct_close({&*A}, {&*L, &*U}, tol, scale))
                return fail("L*U != A");
            detail = "LU invariant L lower triangular, U upper triangular, L*U=A satisfied";
        }
        return true;
    }

    if (op == "qr") {
        auto Q = get_named_cmatrix(nm, {"Q"});
        auto R = get_named_cmatrix(nm, {"R"});
        if (!Q || !R) return fail("QR answer did not contain Q and R matrices");
        const size_t m = A->size();
        const size_t n = A->front().size();
        if (!cmat_rectangular(*Q) || !cmat_rectangular(*R))
            return fail("QR factors are not rectangular matrices");
        if (Q->size() != m || R->front().size() != n ||
            Q->front().size() != R->size() || Q->front().size() == 0)
            return fail("QR factor dimensions do not match A");
        if (!is_orthonormal_columns_c(*Q, tol))
            return fail("Q does not have orthonormal columns");
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!is_upper_triangular_c(*R, tol * scale))
            return fail("R is not upper triangular");
        if (!cproduct_close({&*Q, &*R}, {&*A}, tol, scale))
            return fail("Q*R != A");
        detail = "QR invariant Q^H Q=I, R upper triangular, Q*R=A satisfied";
        return true;
    }

    if (op == "svd") {
        auto U = get_named_cmatrix(nm, {"U"});
        auto S = get_named_cmatrix(nm, {"S"});
        auto V = get_named_cmatrix(nm, {"V"});
        if (!U || !S || !V)
            return fail("SVD answer did not contain U, S, V matrices");
        const size_t m = A->size();
        const size_t n = A->front().size();
        if (!cmat_rectangular(*U) || !cmat_rectangular(*S) || !cmat_rectangular(*V))
            return fail("SVD factors are not rectangular matrices");
        const size_t k = std::min(m, n);
        const size_t ur = U->size(), uc = U->front().size();
        const size_t sr = S->size(), sc = S->front().size();
        const size_t vr = V->size(), vc = V->front().size();
        const bool fullShape =
            (ur == m && uc == m && sr == m && sc == n && vr == n && vc == n);
        const bool thinShape =
            (ur == m && uc == k && sr == k && sc == k && vr == n && vc == k);
        if (!fullShape && !thinShape)
            return fail("SVD factor dimensions do not match A");
        if (!is_orthonormal_columns_c(*U, tol))
            return fail("U does not have orthonormal columns");
        if (!is_orthonormal_columns_c(*V, tol))
            return fail("V does not have orthonormal columns");
        const double s_scale = std::max(1.0, cmat_norm(*S));
        if (!is_diagonal_c(*S, tol * s_scale))
            return fail("S is not diagonal");
        for (size_t i = 0; i < k; ++i) {
            const cd diag = (*S)[i][i];
            if (std::fabs(diag.imag()) > tol * s_scale ||
                diag.real() < -tol * s_scale)
                return fail("S has a negative or complex singular value");
        }
        CMatrix vh = cmat_adjoint(*V);
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!cproduct_close({&*U, &*S, &vh}, {&*A}, tol, scale))
            return fail("U*S*V^H != A");
        detail = "SVD invariant U^H U=I, V^H V=I, S diagonal, U*S*V^H=A satisfied";
        return true;
    }

    if (op == "eigen" || op == "diagonalize") {
        auto P = get_named_cmatrix(nm, {"P"});
        auto D = get_named_cmatrix(nm, {"D"});
        if (!P || !D)
            return fail("diagonalization answer did not contain P and D matrices");
        if (!is_square(*A)) return fail("eigen/diagonalize expected matrix must be square");
        const size_t n = A->size();
        if (!is_square(*P) || !is_square(*D) || P->size() != n || D->size() != n)
            return fail("eigen/diagonalize factor dimensions do not match A");
        const double d_scale = std::max(1.0, cmat_norm(*D));
        if (!is_diagonal_c(*D, tol * d_scale))
            return fail("D is not diagonal");
        if (!is_invertible_c(*P, std::max(tol, 1e-12)))
            return fail("P is not invertible");
        const double scale = std::max(1.0, cmat_norm(*A)) *
                             std::max(1.0, cmat_norm(*P));
        if (!cproduct_close({&*A, &*P}, {&*P, &*D}, tol, scale))
            return fail("A*P != P*D");
        detail = "eigen/diagonalization invariant D diagonal, P invertible, A*P=P*D satisfied";
        return true;
    }

    if (op == "schur") {
        auto Q = get_named_cmatrix(nm, {"Q"});
        auto T = get_named_cmatrix(nm, {"T"});
        if (!Q || !T) return fail("Schur answer did not contain Q and T matrices");
        if (!is_square(*A)) return fail("Schur expected matrix must be square");
        const size_t n = A->size();
        if (!is_square(*Q) || !is_square(*T) || Q->size() != n || T->size() != n)
            return fail("Schur factor dimensions do not match A");
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!is_unitary_c(*Q, tol))
            return fail("Schur Q is not unitary");
        if (!is_upper_triangular_c(*T, tol * scale))
            return fail("Schur T is not upper triangular");
        CMatrix qh = cmat_adjoint(*Q);
        if (!cproduct_close({&*Q, &*T, &qh}, {&*A}, tol, scale))
            return fail("Q*T*Q^H != A");
        detail = "Schur invariant Q unitary, T upper triangular, Q*T*Q^H=A satisfied";
        return true;
    }

    if (op == "polar") {
        auto U = get_named_cmatrix(nm, {"U"});
        auto P = get_named_cmatrix(nm, {"P"});
        if (!U || !P) return fail("polar answer did not contain U and P matrices");
        if (!is_square(*A)) return fail("polar expected matrix must be square");
        const size_t n = A->size();
        if (!is_square(*U) || !is_square(*P) || U->size() != n || P->size() != n)
            return fail("polar factor dimensions do not match A");
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!is_unitary_c(*U, tol)) return fail("polar U is not unitary");
        if (!is_hermitian_psd_c(*P, tol))
            return fail("polar P is not Hermitian positive semidefinite");
        if (!cproduct_close({&*U, &*P}, {&*A}, tol, scale))
            return fail("U*P != A");
        detail = "polar invariant U^H U=I, P Hermitian PSD, U*P=A satisfied";
        return true;
    }

    if (op == "pseudoinverse") {
        auto Ap = get_named_cmatrix(nm, {"A^+", "A+", "Aplus", "pinv", "A⁺"});
        if (!Ap) return fail("pseudoinverse answer did not contain A^+ matrix");
        const size_t m = A->size();
        const size_t n = A->front().size();
        if (!cmat_rectangular(*Ap) || Ap->size() != n || Ap->front().size() != m)
            return fail("pseudoinverse A^+ has wrong dimensions");
        const double sa = std::max(1.0, cmat_norm(*A));
        const double sap = std::max(1.0, cmat_norm(*Ap));
        const double sprod = sa * sap;
        if (!cproduct_close({&*A, &*Ap, &*A}, {&*A}, tol, sprod))
            return fail("Penrose identity A*A^+*A=A failed");
        if (!cproduct_close({&*Ap, &*A, &*Ap}, {&*Ap}, tol, sprod))
            return fail("Penrose identity A^+*A*A^+=A^+ failed");
        CMatrix ah = cmat_adjoint(*A);
        CMatrix aph = cmat_adjoint(*Ap);
        // (A A^+)^H = A^{+H} A^H and (A^+ A)^H = A^H A^{+H}.
        if (!cproduct_close({&*A, &*Ap}, {&aph, &ah}, tol, sprod))
            return fail("Penrose identity (A*A^+)^H=A*A^+ failed");
        if (!cproduct_close({&*Ap, &*A}, {&ah, &aph}, tol, sprod))
            return fail("Penrose identity (A^+*A)^H=A^+*A failed");
        detail = "pseudoinverse satisfies the four Penrose identities";
        return true;
    }

    if (op == "cholesky") {
        auto L = get_named_cmatrix(nm, {"L"});
        if (!L) {
            for (const char* key : {"result_expr", "canonical_result", "solution"}) {
                L = named_complex_matrix(nm, key);
                if (L) break;
            }
        }
        if (!L) {
            CMatrix gm = extract_got_cmatrix(ans);
            if (!gm.empty()) L = gm;
        }
        if (!L) return fail("Cholesky answer did not contain L matrix");
        if (!is_square(*A)) return fail("Cholesky expected matrix must be square");
        const size_t n = A->size();
        if (!is_square(*L) || L->size() != n)
            return fail("Cholesky factor dimensions do not match A");
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!is_lower_triangular_c(*L, tol * scale))
            return fail("Cholesky L is not lower triangular");
        for (size_t i = 0; i < n; ++i) {
            const cd d = (*L)[i][i];
            if (std::fabs(d.imag()) > tol * scale || d.real() <= 0.0)
                return fail("Cholesky diagonal is not positive real");
        }
        CMatrix lh = cmat_adjoint(*L);
        if (!cproduct_close({&*L, &lh}, {&*A}, tol, scale))
            return fail("L*L^H != A");
        detail = "Cholesky invariant L lower triangular, positive real diagonal, L*L^H=A satisfied";
        return true;
    }

    if (op == "generalized_eigen" || op == "qz") {
        auto Q = get_named_cmatrix(nm, {"Q"});
        auto Z = get_named_cmatrix(nm, {"Z"});
        auto S = get_named_cmatrix(nm, {"S"});
        auto T = get_named_cmatrix(nm, {"T"});
        if (!Q || !Z || !S || !T)
            return fail("generalized eigen answer did not contain Q, Z, S, T matrices");
        if (!is_square(*A)) return fail("generalized eigen expected A must be square");
        const size_t n = A->size();
        CMatrix B;
        if (exp.contains("B")) {
            auto Bopt = parse_cmatrix_json(exp["B"]);
            if (!Bopt || !is_square(*Bopt) || Bopt->size() != n)
                return fail("generalized eigen expected B is missing or has wrong dimensions");
            B = *Bopt;
        } else if (exp.contains("matrix_b")) {
            auto Bopt = parse_cmatrix_json(exp["matrix_b"]);
            if (!Bopt || !is_square(*Bopt) || Bopt->size() != n)
                return fail("generalized eigen expected B is missing or has wrong dimensions");
            B = *Bopt;
        } else {
            B = cmat_identity(n);
        }
        if (!is_square(*Q) || !is_square(*Z) || !is_square(*S) || !is_square(*T) ||
            Q->size() != n || Z->size() != n || S->size() != n || T->size() != n)
            return fail("generalized eigen factor dimensions do not match A and B");
        const double scaleA = std::max(1.0, cmat_norm(*A));
        const double scaleB = std::max(1.0, cmat_norm(B));
        if (!is_unitary_c(*Q, tol))
            return fail("generalized eigen Q is not unitary");
        if (!is_unitary_c(*Z, tol))
            return fail("generalized eigen Z is not unitary");
        if (!is_upper_triangular_c(*S, tol * scaleA))
            return fail("generalized eigen S is not upper triangular");
        if (!is_upper_triangular_c(*T, tol * scaleB))
            return fail("generalized eigen T is not upper triangular");
        CMatrix zh = cmat_adjoint(*Z);
        if (!cproduct_close({&*Q, &*S, &zh}, {&*A}, tol, scaleA))
            return fail("Q*S*Z^H != A");
        if (!cproduct_close({&*Q, &*T, &zh}, {&B}, tol, scaleB))
            return fail("Q*T*Z^H != B");
        if (exp.contains("eigenvalues")) {
            std::vector<cd> expected_eigs = expected_complex_list(exp["eigenvalues"]);
            std::vector<cd> got_eigs;
            got_eigs.reserve(n);
            for (size_t i = 0; i < n; ++i) {
                cd tii = (*T)[i][i];
                if (std::abs(tii) <= 1e-14 * scaleB)
                    return fail("generalized eigen T diagonal is singular");
                got_eigs.push_back((*S)[i][i] / tii);
            }
            std::string md;
            if (!match_multiset_c(expected_eigs, got_eigs, tol, tol, md))
                return fail("generalized eigenvalues mismatch: " + md);
        }
        detail = "generalized eigen invariant Q,Z unitary; S,T upper triangular; "
                 "Q*S*Z^H=A; Q*T*Z^H=B satisfied";
        return true;
    }

    if (op == "product" || op == "matrix_product" || op == "matmul") {
        std::optional<CMatrix> B;
        if (exp.contains("matrix_b")) B = parse_cmatrix_json(exp["matrix_b"]);
        else if (exp.contains("B")) B = parse_cmatrix_json(exp["B"]);
        if (!B || !cmat_rectangular(*B))
            return fail("matrix product expected B is missing or invalid");
        auto C = get_named_cmatrix(nm, {"C", "result", "product", "A*B", "AB"});
        if (!C) {
            CMatrix gm = extract_got_cmatrix(ans);
            if (!gm.empty()) C = gm;
        }
        if (!C || !cmat_rectangular(*C))
            return fail("matrix product answer did not contain C matrix");
        if (A->front().size() != B->size())
            return fail("matrix product A and B dimensions are incompatible");
        if (C->size() != A->size() || C->front().size() != B->front().size())
            return fail("matrix product C dimensions do not match A*B");
        const double scale = std::max(1.0, cmat_norm(*A) * cmat_norm(*B));
        if (!cproduct_close({&*A, &*B}, {&*C}, tol, scale))
            return fail("A*B != C");
        detail = "matrix product invariant A*B=C satisfied";
        return true;
    }

    if (op == "linear_solve" || op == "solve" || op == "linear_system") {
        std::optional<std::vector<cd>> bvec;
        if (exp.contains("rhs")) bvec = expected_cvector(exp["rhs"]);
        else if (exp.contains("b")) bvec = expected_cvector(exp["b"]);
        if (!bvec || bvec->empty())
            return fail("linear solve expected rhs vector is missing or invalid");
        std::vector<cd> x;
        if (!extract_got_cvector(ans, x) || x.empty())
            return fail("linear solve answer did not contain solution vector x");
        const size_t m = A->size();
        const size_t n = A->front().size();
        if (bvec->size() != m)
            return fail("linear solve rhs size does not match matrix rows");
        if (x.size() != n)
            return fail("linear solve solution size does not match matrix columns");
        Eigen::MatrixXcd ea;
        Eigen::VectorXcd ex(static_cast<Eigen::Index>(n));
        Eigen::VectorXcd eb(static_cast<Eigen::Index>(m));
        if (!cmat_to_eigen(*A, ea))
            return fail("linear solve expected matrix is invalid");
        for (size_t i = 0; i < n; ++i) ex(static_cast<Eigen::Index>(i)) = x[i];
        for (size_t i = 0; i < m; ++i) eb(static_cast<Eigen::Index>(i)) = (*bvec)[i];
        Eigen::VectorXcd r = ea * ex - eb;
        const double denom = cmat_norm(*A) * ex.norm() + eb.norm();
        const double bound = tol * std::max(1.0, denom);
        if (r.norm() > bound)
            return fail("linear solve residual ||Ax-b|| exceeds tolerance");
        detail = "linear solve residual ||Ax-b||/(||A||||x||+||b||) within tolerance";
        return true;
    }

    return fail("unknown decomposition invariant op '" + op + "'");
}

} // namespace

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
