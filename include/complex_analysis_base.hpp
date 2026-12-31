// SPDX-License-Identifier: GPL-3.0-or-later
// Independent dependency header and analytic oracle helpers for the complex
// analysis suite. Reference values are computed locally with C++ complex
// arithmetic, a small floating-point complex/real expression evaluator with
// automatic differentiation, closed-form residue/Laurent formulas, polynomial
// root iteration, and contour quadrature; no external math engine is used as
// an oracle.
#pragma once

#include "contract_util.hpp"
#include "framework.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cpx {

using json = nlohmann::json;
using cd = std::complex<double>;
using harness::Outcome;
using harness::ValidationError;

constexpr double kPi = 3.141592653589793238462643383279502884;

class SplitMix64 {
public:
    explicit SplitMix64(uint64_t seed = 0xC0A1E5ULL) : state_(seed) {}
    uint64_t next() {
        uint64_t z = (state_ += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    uint64_t range(uint64_t n) {
        if (n == 0) return 0;
        const uint64_t limit = UINT64_MAX - (UINT64_MAX % n);
        for (;;) {
            const uint64_t v = next();
            if (v < limit) return v % n;
        }
    }
    int rangeInt(int lo, int hi) { // inclusive
        if (hi <= lo) return lo;
        return lo + static_cast<int>(range(static_cast<uint64_t>(hi - lo + 1)));
    }

private:
    uint64_t state_;
};

inline uint64_t complex_block_seed(uint64_t tag, int index) {
    return harness::config().seed ^ 0xC0A1E5ULL ^ tag ^
           (0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(index + 1));
}

inline double require_finite(double v, const std::string& what) {
    if (!std::isfinite(v))
        throw ValidationError("non-finite complex oracle value: " + what);
    return v;
}

inline cd require_finite_c(cd z, const std::string& what) {
    require_finite(z.real(), what + ".re");
    require_finite(z.imag(), what + ".im");
    return z;
}

inline json jnum(double v, const std::string& what) {
    return json(require_finite(v, what));
}

inline json jpair(cd z, const std::string& what) {
    require_finite_c(z, what);
    double re = z.real(), im = z.imag();
    if (std::fabs(re) < 1e-15) re = 0.0;
    if (std::fabs(im) < 1e-15) im = 0.0;
    return json::array({re, im});
}

inline json jpair_vec(const std::vector<cd>& v, const std::string& what) {
    json a = json::array();
    for (size_t i = 0; i < v.size(); ++i)
        a.push_back(jpair(v[i], what + "[" + std::to_string(i) + "]"));
    return a;
}

inline cd json_cd(const json& j, const std::string& what) {
    if (!j.is_array() || j.size() != 2 || !j[0].is_number() || !j[1].is_number())
        throw ValidationError(what + ": expected a [re, im] complex pair");
    return cd(j[0].get<double>(), j[1].get<double>());
}

inline std::vector<cd> json_cd_vec(const json& j, const std::string& what) {
    if (!j.is_array())
        throw ValidationError(what + ": expected an array of [re, im] pairs");
    std::vector<cd> out;
    out.reserve(j.size());
    for (size_t i = 0; i < j.size(); ++i)
        out.push_back(json_cd(j[i], what + "[" + std::to_string(i) + "]"));
    return out;
}

inline double close_abs(cd z) { return std::abs(z); }

inline bool close_num(double a, double b, double tol = 1e-7) {
    return std::fabs(a - b) <= tol + tol * std::max(std::fabs(a), std::fabs(b));
}

inline bool close_c(cd a, cd b, double tol = 1e-7) {
    return std::abs(a - b) <= tol + tol * std::max(std::abs(a), std::abs(b));
}

inline cd principal_log(cd z) {
    double re = z.real(), im = z.imag();
    if (im == 0.0) im = 0.0; // canonicalize signed zero for the branch cut
    if (re == 0.0) re = 0.0;
    return std::log(cd(re, im));
}

inline cd principal_sqrt(cd z) {
    double re = z.real(), im = z.imag();
    if (im == 0.0) im = 0.0;
    if (re == 0.0) re = 0.0;
    return std::sqrt(cd(re, im));
}

inline cd cpow_int(cd base, long long n) {
    if (n == 0) return cd(1.0, 0.0);
    bool neg = n < 0;
    unsigned long long m = static_cast<unsigned long long>(neg ? -n : n);
    cd result(1.0, 0.0);
    while (m > 0) {
        if (m & 1ULL) result *= base;
        base *= base;
        m >>= 1ULL;
    }
    if (neg) {
        if (std::abs(result) == 0.0)
            throw ValidationError("division by zero in negative integer power");
        result = cd(1.0, 0.0) / result;
    }
    return result;
}

inline double factorial_ll(long long n) {
    if (n < 0) throw ValidationError("factorial of negative integer");
    double f = 1.0;
    for (long long k = 2; k <= n; ++k) f *= static_cast<double>(k);
    return f;
}

inline std::string num_text(double v, int prec = 12) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    std::ostringstream os;
    os << std::setprecision(prec) << v;
    return os.str();
}

inline std::string z_text(cd z, int prec = 10) {
    double re = std::fabs(z.real()) < 5e-12 ? 0.0 : z.real();
    double im = std::fabs(z.imag()) < 5e-12 ? 0.0 : z.imag();
    if (im == 0.0) return num_text(re, prec);
    if (re == 0.0) {
        if (std::fabs(im - 1.0) < 1e-12) return "i";
        if (std::fabs(im + 1.0) < 1e-12) return "-i";
        return num_text(im, prec) + "*i";
    }
    return num_text(re, prec) + (im < 0 ? " - " : " + ") +
           num_text(std::fabs(im), prec) + "*i";
}

inline std::string c_expr_text(cd z) {
    std::ostringstream os;
    os << std::setprecision(12);
    double re = std::fabs(z.real()) < 5e-13 ? 0.0 : z.real();
    double im = std::fabs(z.imag()) < 5e-13 ? 0.0 : z.imag();
    if (re != 0.0 || im == 0.0) os << re;
    if (im != 0.0) {
        if (os.tellp() > 0) os << (im < 0 ? " - " : " + ");
        else if (im < 0) os << "-";
        os << std::fabs(im) << "*i";
    }
    std::string s = os.str();
    return s.empty() ? "0" : s;
}

inline std::string zin(long long a, long long b) {
    std::ostringstream os;
    os << "(" << a;
    if (b >= 0) os << " + " << b << "*i";
    else os << " - " << -b << "*i";
    os << ")";
    return os.str();
}

// ---------------------------------------------------------------------------
// Complex expression parser and forward-mode derivative evaluator.
// ---------------------------------------------------------------------------
enum class COp { Const, Var, Add, Sub, Mul, Div, Pow, Neg, Func };

struct CNode {
    COp op = COp::Const;
    cd c = cd(0.0, 0.0);
    std::string fn;
    std::shared_ptr<CNode> a;
    std::shared_ptr<CNode> b;
};

using CNodePtr = std::shared_ptr<CNode>;

inline CNodePtr c_const(cd v) {
    auto n = std::make_shared<CNode>();
    n->op = COp::Const;
    n->c = v;
    return n;
}
inline CNodePtr c_unary(COp op, CNodePtr a, std::string fn = "") {
    auto n = std::make_shared<CNode>();
    n->op = op;
    n->a = std::move(a);
    n->fn = std::move(fn);
    return n;
}
inline CNodePtr c_binary(COp op, CNodePtr a, CNodePtr b) {
    auto n = std::make_shared<CNode>();
    n->op = op;
    n->a = std::move(a);
    n->b = std::move(b);
    return n;
}

class CParser {
public:
    explicit CParser(const std::string& text) : s_(text) {}

    CNodePtr parse() {
        CNodePtr n = parse_expr();
        skip();
        if (pos_ != s_.size())
            throw ValidationError("unexpected token in complex expression: " +
                                  s_.substr(pos_));
        return n;
    }

private:
    const std::string& s_;
    size_t pos_ = 0;

    void skip() {
        while (pos_ < s_.size() &&
               std::isspace(static_cast<unsigned char>(s_[pos_]))) ++pos_;
    }
    bool take(char c) {
        skip();
        if (pos_ < s_.size() && s_[pos_] == c) { ++pos_; return true; }
        return false;
    }
    char peek() {
        skip();
        return pos_ < s_.size() ? s_[pos_] : '\0';
    }
    std::string ident() {
        skip();
        size_t start = pos_;
        if (pos_ >= s_.size() ||
            !(std::isalpha(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '_'))
            return "";
        ++pos_;
        while (pos_ < s_.size() &&
               (std::isalnum(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '_'))
            ++pos_;
        return s_.substr(start, pos_ - start);
    }
    CNodePtr parse_expr() {
        CNodePtr n = parse_term();
        for (;;) {
            if (take('+')) n = c_binary(COp::Add, n, parse_term());
            else if (take('-')) n = c_binary(COp::Sub, n, parse_term());
            else return n;
        }
    }
    CNodePtr parse_term() {
        CNodePtr n = parse_unary();
        for (;;) {
            if (take('*')) n = c_binary(COp::Mul, n, parse_unary());
            else if (take('/')) n = c_binary(COp::Div, n, parse_unary());
            else return n;
        }
    }
    CNodePtr parse_unary() {
        if (take('+')) return parse_unary();
        if (take('-')) return c_unary(COp::Neg, parse_unary());
        return parse_power();
    }
    CNodePtr parse_power() {
        CNodePtr base = parse_primary();
        if (take('^')) return c_binary(COp::Pow, base, parse_unary());
        return base;
    }
    CNodePtr parse_primary() {
        skip();
        if (pos_ >= s_.size()) throw ValidationError("unexpected end of complex expression");
        if (take('(')) {
            CNodePtr n = parse_expr();
            if (!take(')')) throw ValidationError("missing ')' in complex expression");
            return n;
        }
        char ch = s_[pos_];
        if (std::isdigit(static_cast<unsigned char>(ch)) || ch == '.') {
            size_t start = pos_;
            while (pos_ < s_.size() &&
                   (std::isdigit(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '.'))
                ++pos_;
            if (pos_ < s_.size() && (s_[pos_] == 'e' || s_[pos_] == 'E')) {
                size_t save = pos_;
                ++pos_;
                if (pos_ < s_.size() && (s_[pos_] == '+' || s_[pos_] == '-')) ++pos_;
                size_t dig = pos_;
                while (pos_ < s_.size() &&
                       std::isdigit(static_cast<unsigned char>(s_[pos_]))) ++pos_;
                if (dig == pos_) pos_ = save;
            }
            return c_const(cd(std::stod(s_.substr(start, pos_ - start)), 0.0));
        }
        if (std::isalpha(static_cast<unsigned char>(ch)) || ch == '_') {
            std::string id = ident();
            if (take('(')) {
                CNodePtr arg = parse_expr();
                if (!take(')')) throw ValidationError("missing ')' after function argument");
                return c_unary(COp::Func, arg, id);
            }
            if (id == "z") return c_unary(COp::Var, nullptr);
            if (id == "i" || id == "I") return c_const(cd(0.0, 1.0));
            if (id == "pi") return c_const(cd(kPi, 0.0));
            if (id == "e") return c_const(cd(std::exp(1.0), 0.0));
            throw ValidationError("unknown identifier in complex expression: " + id);
        }
        throw ValidationError("unexpected character in complex expression: " +
                              std::string(1, ch));
    }
};

struct CDual {
    cd v = cd(0.0, 0.0);
    cd d = cd(0.0, 0.0);
};

inline CDual cdual_add(CDual a, CDual b) { return {a.v + b.v, a.d + b.d}; }
inline CDual cdual_sub(CDual a, CDual b) { return {a.v - b.v, a.d - b.d}; }
inline CDual cdual_mul(CDual a, CDual b) {
    return {a.v * b.v, a.d * b.v + a.v * b.d};
}
inline CDual cdual_inv(CDual a) {
    if (std::abs(a.v) == 0.0) throw ValidationError("division by zero in complex expression");
    cd r = cd(1.0, 0.0) / a.v;
    return {r, -a.d / (a.v * a.v)};
}
inline CDual cdual_div(CDual a, CDual b) { return cdual_mul(a, cdual_inv(b)); }

inline bool is_int_value(cd z) {
    return std::fabs(z.imag()) < 1e-12 &&
           std::fabs(z.real() - std::round(z.real())) < 1e-12;
}

inline CDual cdual_pow(CDual a, CDual b) {
    if (std::abs(b.d) < 1e-15 && is_int_value(b.v)) {
        long long n = static_cast<long long>(std::llround(b.v.real()));
        cd v = cpow_int(a.v, n);
        cd d(0.0, 0.0);
        if (n == 0) {
            d = cd(0.0, 0.0);
        } else {
            cd p = cpow_int(a.v, n - 1);
            d = static_cast<double>(n) * p * a.d;
        }
        return {v, d};
    }
    if (std::abs(a.v) == 0.0) throw ValidationError("non-integer power of zero in complex expression");
    cd lg = principal_log(a.v);
    cd v = std::exp(b.v * lg);
    cd d = v * (b.d * lg + b.v * a.d / a.v);
    return {v, d};
}

inline CDual cdual_func(const std::string& fn, CDual a) {
    if (fn == "exp") {
        cd v = std::exp(a.v);
        return {v, v * a.d};
    }
    if (fn == "sin") {
        return {std::sin(a.v), std::cos(a.v) * a.d};
    }
    if (fn == "cos") {
        return {std::cos(a.v), -std::sin(a.v) * a.d};
    }
    if (fn == "tan") {
        cd v = std::tan(a.v);
        cd c = std::cos(a.v);
        return {v, a.d / (c * c)};
    }
    if (fn == "sinh") {
        return {std::sinh(a.v), std::cosh(a.v) * a.d};
    }
    if (fn == "cosh") {
        return {std::cosh(a.v), std::sinh(a.v) * a.d};
    }
    if (fn == "tanh") {
        cd v = std::tanh(a.v);
        cd c = std::cosh(a.v);
        return {v, a.d / (c * c)};
    }
    if (fn == "ln" || fn == "log") {
        if (std::abs(a.v) == 0.0) throw ValidationError("log of zero in complex expression");
        return {principal_log(a.v), a.d / a.v};
    }
    if (fn == "sqrt") {
        cd v = principal_sqrt(a.v);
        return {v, a.d / (2.0 * v)};
    }
    if (fn == "abs") return {cd(std::abs(a.v), 0.0), cd(0.0, 0.0)};
    if (fn == "arg") {
        cd z = a.v;
        if (z.imag() == 0.0) z = cd(z.real(), 0.0);
        return {cd(std::arg(z), 0.0), cd(0.0, 0.0)};
    }
    if (fn == "conj") return {std::conj(a.v), cd(0.0, 0.0)};
    if (fn == "re") return {cd(a.v.real(), 0.0), cd(0.0, 0.0)};
    if (fn == "im") return {cd(a.v.imag(), 0.0), cd(0.0, 0.0)};
    throw ValidationError("unknown function in complex expression: " + fn);
}

inline CDual eval_cnode_dual(const CNodePtr& n, cd z) {
    if (!n) throw ValidationError("empty complex expression node");
    switch (n->op) {
        case COp::Const: return {n->c, cd(0.0, 0.0)};
        case COp::Var: return {z, cd(1.0, 0.0)};
        case COp::Neg: {
            CDual a = eval_cnode_dual(n->a, z);
            return {-a.v, -a.d};
        }
        case COp::Add: return cdual_add(eval_cnode_dual(n->a, z), eval_cnode_dual(n->b, z));
        case COp::Sub: return cdual_sub(eval_cnode_dual(n->a, z), eval_cnode_dual(n->b, z));
        case COp::Mul: return cdual_mul(eval_cnode_dual(n->a, z), eval_cnode_dual(n->b, z));
        case COp::Div: return cdual_div(eval_cnode_dual(n->a, z), eval_cnode_dual(n->b, z));
        case COp::Pow: return cdual_pow(eval_cnode_dual(n->a, z), eval_cnode_dual(n->b, z));
        case COp::Func: return cdual_func(n->fn, eval_cnode_dual(n->a, z));
    }
    throw ValidationError("invalid complex expression node");
}

inline cd eval_complex_text(const std::string& text, cd z = cd(0.0, 0.0)) {
    return eval_cnode_dual(CParser(text).parse(), z).v;
}

inline std::pair<cd, cd> eval_complex_dual_text(const std::string& text, cd z) {
    CDual d = eval_cnode_dual(CParser(text).parse(), z);
    return {d.v, d.d};
}

} // namespace cpx
