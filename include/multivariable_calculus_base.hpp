// SPDX-License-Identifier: GPL-3.0-or-later
// Third-party dependency header and independent oracle helpers for the
// multivariable calculus suite. A small exact-forward-mode automatic
// differentiation evaluator, Eigen linear algebra, and Boost.Math
// Gauss-Kronrod quadrature provide reference values; no external math engine
// is used as an oracle.
#pragma once

#include "contract_util.hpp"
#include "framework.hpp"

#include <Eigen/Dense>
#include <Eigen/LU>
#include <Eigen/QR>

#include <boost/math/quadrature/gauss_kronrod.hpp>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace mvch {

using json = nlohmann::json;
using harness::Outcome;
using harness::ValidationError;

class SplitMix64 {
public:
    explicit SplitMix64(uint64_t seed = 0x4D5643ULL) : state_(seed) {}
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

inline uint64_t mvc_block_seed(uint64_t tag, int index) {
    return harness::config().seed ^ 0x4D5643ULL ^ tag ^
           (0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(index + 1));
}

inline double require_finite(double v, const std::string& what) {
    if (!std::isfinite(v))
        throw ValidationError("non-finite oracle value: " + what);
    return v;
}

inline json jnum(double v, const std::string& what) {
    return json(require_finite(v, what));
}

inline json jvec(const std::vector<double>& v, const std::string& what) {
    json a = json::array();
    for (size_t i = 0; i < v.size(); ++i)
        a.push_back(jnum(v[i], what + "[" + std::to_string(i) + "]"));
    return a;
}

inline json jmat(const std::vector<std::vector<double>>& m, const std::string& what) {
    json a = json::array();
    for (size_t i = 0; i < m.size(); ++i) {
        json row = json::array();
        for (size_t j = 0; j < m[i].size(); ++j)
            row.push_back(jnum(m[i][j], what + "[" + std::to_string(i) + "][" +
                                              std::to_string(j) + "]"));
        a.push_back(std::move(row));
    }
    return a;
}

inline double pi_value() { return 3.141592653589793238462643383279502884; }

inline std::string fmt_num(double v, int prec = 12) {
    std::ostringstream os;
    os << std::setprecision(prec) << v;
    return os.str();
}

inline std::string point_text(const std::vector<double>& p) {
    std::ostringstream os;
    os << "(";
    for (size_t i = 0; i < p.size(); ++i) {
        if (i) os << ", ";
        if (std::fabs(p[i] - std::round(p[i])) < 1e-12)
            os << static_cast<long long>(std::llround(p[i]));
        else
            os << std::setprecision(12) << p[i];
    }
    os << ")";
    return os.str();
}

// ---------------------------------------------------------------------------
// Small expression parser with exact forward-mode value/gradient/Hessian AD.
// Supported syntax is the generated multivariable corpus subset:
//   numbers, pi, variables, + - * / ^, parentheses, and
//   sin cos exp ln sqrt cosh sinh.
// ---------------------------------------------------------------------------
enum class NodeOp {
    Const, Var, Add, Sub, Mul, Div, Pow, Neg,
    Sin, Cos, Exp, Ln, Sqrt, Cosh, Sinh
};

struct Node {
    NodeOp op = NodeOp::Const;
    double c = 0.0;
    int var = -1;
    std::shared_ptr<Node> a;
    std::shared_ptr<Node> b;
};

using ExprPtr = std::shared_ptr<Node>;

inline ExprPtr make_const(double v) {
    auto n = std::make_shared<Node>();
    n->op = NodeOp::Const;
    n->c = v;
    return n;
}

inline ExprPtr make_unary(NodeOp op, ExprPtr a) {
    auto n = std::make_shared<Node>();
    n->op = op;
    n->a = std::move(a);
    return n;
}

inline ExprPtr make_binary(NodeOp op, ExprPtr a, ExprPtr b) {
    auto n = std::make_shared<Node>();
    n->op = op;
    n->a = std::move(a);
    n->b = std::move(b);
    return n;
}

class ExprParser {
public:
    ExprParser(const std::string& text, const std::vector<std::string>& vars)
        : s_(text), vars_(vars) {}

    ExprPtr parse() {
        ExprPtr n = parse_expr();
        skip();
        if (pos_ != s_.size())
            throw ValidationError("unexpected token in expression: " + s_.substr(pos_));
        return n;
    }

private:
    const std::string& s_;
    const std::vector<std::string>& vars_;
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
    ExprPtr parse_expr() {
        ExprPtr n = parse_term();
        for (;;) {
            if (take('+')) n = make_binary(NodeOp::Add, n, parse_term());
            else if (take('-')) n = make_binary(NodeOp::Sub, n, parse_term());
            else return n;
        }
    }
    ExprPtr parse_term() {
        ExprPtr n = parse_unary();
        for (;;) {
            if (take('*')) n = make_binary(NodeOp::Mul, n, parse_unary());
            else if (take('/')) n = make_binary(NodeOp::Div, n, parse_unary());
            else return n;
        }
    }
    ExprPtr parse_unary() {
        if (take('+')) return parse_unary();
        if (take('-')) return make_unary(NodeOp::Neg, parse_unary());
        return parse_power();
    }
    ExprPtr parse_power() {
        ExprPtr base = parse_primary();
        if (take('^')) return make_binary(NodeOp::Pow, base, parse_power());
        return base;
    }
    ExprPtr parse_primary() {
        skip();
        if (pos_ >= s_.size()) throw ValidationError("unexpected end of expression");
        if (take('(')) {
            ExprPtr n = parse_expr();
            if (!take(')')) throw ValidationError("missing ')' in expression");
            return n;
        }
        const char ch = s_[pos_];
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
            return make_const(std::stod(s_.substr(start, pos_ - start)));
        }
        if (std::isalpha(static_cast<unsigned char>(ch)) || ch == '_') {
            size_t start = pos_;
            while (pos_ < s_.size() &&
                   (std::isalnum(static_cast<unsigned char>(s_[pos_])) || s_[pos_] == '_'))
                ++pos_;
            const std::string id = s_.substr(start, pos_ - start);
            skip();
            if (pos_ < s_.size() && s_[pos_] == '(') {
                if (id != "sin" && id != "cos" && id != "exp" && id != "ln" &&
                    id != "sqrt" && id != "cosh" && id != "sinh")
                    throw ValidationError("unsupported function: " + id);
                ++pos_;
                ExprPtr arg = parse_expr();
                if (!take(')')) throw ValidationError("missing ')' after function " + id);
                NodeOp op = NodeOp::Sin;
                if (id == "cos") op = NodeOp::Cos;
                else if (id == "exp") op = NodeOp::Exp;
                else if (id == "ln") op = NodeOp::Ln;
                else if (id == "sqrt") op = NodeOp::Sqrt;
                else if (id == "cosh") op = NodeOp::Cosh;
                else if (id == "sinh") op = NodeOp::Sinh;
                return make_unary(op, arg);
            }
            if (id == "pi") return make_const(pi_value());
            for (size_t i = 0; i < vars_.size(); ++i) {
                if (vars_[i] == id) {
                    auto n = std::make_shared<Node>();
                    n->op = NodeOp::Var;
                    n->var = static_cast<int>(i);
                    return n;
                }
            }
            throw ValidationError("unknown identifier in expression: " + id);
        }
        throw ValidationError("unexpected character in expression");
    }
};

constexpr int kMaxVars = 4;

struct Jet {
    double v = 0.0;
    std::array<double, kMaxVars> g{};
    std::array<std::array<double, kMaxVars>, kMaxVars> H{};

    Jet() = default;
    explicit Jet(double c) : v(c) {}
};

inline Jet jet_add(const Jet& a, const Jet& b, int n, double sign = 1.0) {
    Jet r;
    r.v = a.v + sign * b.v;
    for (int i = 0; i < n; ++i) {
        r.g[i] = a.g[i] + sign * b.g[i];
        for (int j = 0; j < n; ++j) r.H[i][j] = a.H[i][j] + sign * b.H[i][j];
    }
    return r;
}

inline Jet jet_mul(const Jet& a, const Jet& b, int n) {
    Jet r;
    r.v = a.v * b.v;
    for (int i = 0; i < n; ++i) {
        r.g[i] = a.g[i] * b.v + a.v * b.g[i];
        for (int j = 0; j < n; ++j)
            r.H[i][j] = a.H[i][j] * b.v + a.v * b.H[i][j] +
                        a.g[i] * b.g[j] + b.g[i] * a.g[j];
    }
    return r;
}

inline Jet jet_inv(const Jet& a, int n) {
    if (std::fabs(a.v) < 1e-300)
        throw ValidationError("division by zero in expression evaluation");
    const double inv = 1.0 / a.v;
    Jet r;
    r.v = inv;
    for (int i = 0; i < n; ++i) {
        r.g[i] = -a.g[i] * inv * inv;
        for (int j = 0; j < n; ++j)
            r.H[i][j] = 2.0 * a.g[i] * a.g[j] * inv * inv * inv -
                        a.H[i][j] * inv * inv;
    }
    return r;
}

inline Jet jet_pow_const(const Jet& a, double p, int n) {
    if (p == 0.0) return Jet(1.0);
    if (std::fabs(p - std::round(p)) > 1e-12 && a.v <= 0.0)
        throw ValidationError("non-integer power of non-positive base");
    const double vp = std::pow(a.v, p);
    const double fp = p * std::pow(a.v, p - 1.0);
    const double fpp = p * (p - 1.0) * std::pow(a.v, p - 2.0);
    Jet r;
    r.v = vp;
    for (int i = 0; i < n; ++i) {
        r.g[i] = fp * a.g[i];
        for (int j = 0; j < n; ++j)
            r.H[i][j] = fpp * a.g[i] * a.g[j] + fp * a.H[i][j];
    }
    return r;
}

inline Jet jet_unary(NodeOp op, const Jet& a, int n) {
    Jet r;
    double f = 0.0, f1 = 0.0, f2 = 0.0;
    switch (op) {
        case NodeOp::Sin:
            f = std::sin(a.v); f1 = std::cos(a.v); f2 = -f; break;
        case NodeOp::Cos:
            f = std::cos(a.v); f1 = -std::sin(a.v); f2 = -f; break;
        case NodeOp::Exp:
            f = std::exp(a.v); f1 = f; f2 = f; break;
        case NodeOp::Ln:
            if (a.v <= 0.0) throw ValidationError("ln of non-positive value");
            f = std::log(a.v); f1 = 1.0 / a.v; f2 = -1.0 / (a.v * a.v); break;
        case NodeOp::Sqrt:
            if (a.v < 0.0) throw ValidationError("sqrt of negative value");
            f = std::sqrt(a.v);
            if (f == 0.0) throw ValidationError("sqrt derivative singular at zero");
            f1 = 0.5 / f; f2 = -0.25 / (f * a.v); break;
        case NodeOp::Cosh:
            f = std::cosh(a.v); f1 = std::sinh(a.v); f2 = f; break;
        case NodeOp::Sinh:
            f = std::sinh(a.v); f1 = std::cosh(a.v); f2 = f; break;
        default:
            throw ValidationError("unsupported unary jet operation");
    }
    r.v = f;
    for (int i = 0; i < n; ++i) {
        r.g[i] = f1 * a.g[i];
        for (int j = 0; j < n; ++j)
            r.H[i][j] = f2 * a.g[i] * a.g[j] + f1 * a.H[i][j];
    }
    return r;
}

inline Jet eval_node(const ExprPtr& node, int n, const double* vals) {
    switch (node->op) {
        case NodeOp::Const: return Jet(node->c);
        case NodeOp::Var: {
            Jet r(vals[node->var]);
            r.g[node->var] = 1.0;
            return r;
        }
        case NodeOp::Neg: {
            Jet a = eval_node(node->a, n, vals);
            for (int i = 0; i < n; ++i) {
                a.g[i] = -a.g[i];
                for (int j = 0; j < n; ++j) a.H[i][j] = -a.H[i][j];
            }
            a.v = -a.v;
            return a;
        }
        case NodeOp::Add: return jet_add(eval_node(node->a, n, vals), eval_node(node->b, n, vals), n);
        case NodeOp::Sub: return jet_add(eval_node(node->a, n, vals), eval_node(node->b, n, vals), n, -1.0);
        case NodeOp::Mul: return jet_mul(eval_node(node->a, n, vals), eval_node(node->b, n, vals), n);
        case NodeOp::Div: return jet_mul(eval_node(node->a, n, vals), jet_inv(eval_node(node->b, n, vals), n), n);
        case NodeOp::Pow: {
            double p = 0.0;
            if (node->b->op == NodeOp::Const) p = node->b->c;
            else throw ValidationError("only constant exponents are supported");
            return jet_pow_const(eval_node(node->a, n, vals), p, n);
        }
        default: return jet_unary(node->op, eval_node(node->a, n, vals), n);
    }
}

struct Expr {
    std::string text;
    std::vector<std::string> vars;
    ExprPtr root;

    Jet jet(const std::vector<double>& vals) const {
        if (vals.size() != vars.size())
            throw ValidationError("evaluation point dimension mismatch");
        std::array<double, kMaxVars> v{};
        for (size_t i = 0; i < vals.size() && i < kMaxVars; ++i) v[i] = vals[i];
        return eval_node(root, static_cast<int>(vars.size()), v.data());
    }
    double value(const std::vector<double>& vals) const { return jet(vals).v; }
    std::vector<double> gradient(const std::vector<double>& vals) const {
        const Jet j = jet(vals);
        std::vector<double> g(vars.size());
        for (size_t i = 0; i < vars.size(); ++i) g[i] = j.g[i];
        return g;
    }
    std::vector<std::vector<double>> hessian(const std::vector<double>& vals) const {
        const Jet j = jet(vals);
        std::vector<std::vector<double>> H(vars.size(), std::vector<double>(vars.size()));
        for (size_t i = 0; i < vars.size(); ++i)
            for (size_t k = 0; k < vars.size(); ++k) H[i][k] = j.H[i][k];
        return H;
    }
};

inline Expr parse_expr(const std::string& text, const std::vector<std::string>& vars) {
    if (vars.size() > static_cast<size_t>(kMaxVars))
        throw ValidationError("too many variables for expression evaluator");
    Expr e;
    e.text = text;
    e.vars = vars;
    e.root = ExprParser(text, vars).parse();
    return e;
}

// ---------------------------------------------------------------------------
// Quadrature and evaluation helpers.
// ---------------------------------------------------------------------------

using BoundFn = std::function<double(const std::vector<double>&)>;

inline std::vector<double> json_double_vec(const json& j, const std::string& what) {
    if (!j.is_array()) throw ValidationError(what + " must be an array");
    std::vector<double> out;
    for (const auto& v : j) {
        if (!v.is_number()) throw ValidationError(what + " must contain numbers");
        out.push_back(v.get<double>());
    }
    return out;
}

inline std::vector<std::vector<double>> json_double_mat(const json& j,
                                                        const std::string& what) {
    if (!j.is_array()) throw ValidationError(what + " must be a matrix");
    std::vector<std::vector<double>> out;
    for (const auto& row : j) out.push_back(json_double_vec(row, what));
    return out;
}

// Boost.Math adaptive Gauss-Kronrod quadrature used for generated oracle
// values. Variables are listed inner-to-outer, matching the source semantics.
inline double integrate_iterated_gk(const Expr& integrand,
                                    const std::vector<Expr>& lower,
                                    const std::vector<Expr>& upper) {
    const int n = static_cast<int>(integrand.vars.size());
    std::vector<double> cur(static_cast<size_t>(n), 0.0);
    std::function<double(int)> rec = [&](int dim) -> double {
        if (dim < 0) return integrand.value(cur);
        const double a = lower[static_cast<size_t>(dim)].value(cur);
        const double b = upper[static_cast<size_t>(dim)].value(cur);
        if (b <= a) return 0.0;
        auto fn = [&](double t) -> double {
            cur[static_cast<size_t>(dim)] = t;
            return rec(dim - 1);
        };
        const double v = boost::math::quadrature::gauss_kronrod<double, 15>::integrate(
            fn, a, b, 12, 1e-11);
        cur[static_cast<size_t>(dim)] = 0.0;
        return v;
    };
    return rec(n - 1);
}

// Independent fixed-order Gauss-Legendre quadrature (20 points) computed at
// runtime from Legendre roots; used for local contract validation rather than
// reusing the oracle's adaptive Gauss-Kronrod path.
inline void gauss_legendre_rule(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(static_cast<size_t>(n), 0.0);
    w.assign(static_cast<size_t>(n), 0.0);
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(pi_value() * (static_cast<double>(i) + 0.75) /
                            (static_cast<double>(n) + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double z1 = z;
            z = z1 - p1 / pp;
            if (std::fabs(z - z1) < 1e-15) break;
        }
        x[static_cast<size_t>(i)] = -z;
        x[static_cast<size_t>(n - 1 - i)] = z;
        const double wi = 2.0 / ((1.0 - z * z) * pp * pp);
        w[static_cast<size_t>(i)] = wi;
        w[static_cast<size_t>(n - 1 - i)] = wi;
    }
}

inline double integrate_iterated_gl(const Expr& integrand,
                                    const std::vector<Expr>& lower,
                                    const std::vector<Expr>& upper) {
    static const auto rule = []() {
        std::vector<double> x, w;
        gauss_legendre_rule(20, x, w);
        return std::make_pair(x, w);
    }();
    const auto& nodes = rule.first;
    const auto& weights = rule.second;
    const int n = static_cast<int>(integrand.vars.size());
    std::vector<double> cur(static_cast<size_t>(n), 0.0);
    std::function<double(int)> rec = [&](int dim) -> double {
        if (dim < 0) return integrand.value(cur);
        const double a = lower[static_cast<size_t>(dim)].value(cur);
        const double b = upper[static_cast<size_t>(dim)].value(cur);
        if (b <= a) return 0.0;
        const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        double sum = 0.0;
        for (size_t i = 0; i < nodes.size(); ++i) {
            cur[static_cast<size_t>(dim)] = mid + half * nodes[i];
            sum += weights[i] * rec(dim - 1);
        }
        cur[static_cast<size_t>(dim)] = 0.0;
        return half * sum;
    };
    return rec(n - 1);
}

inline double finite_diff_derivative(const Expr& e, const std::vector<double>& point,
                                     int var_index) {
    const double h = 1e-5 * std::max(1.0, std::fabs(point[static_cast<size_t>(var_index)]));
    std::vector<double> plus = point, minus = point;
    plus[static_cast<size_t>(var_index)] += h;
    minus[static_cast<size_t>(var_index)] -= h;
    return (e.value(plus) - e.value(minus)) / (2.0 * h);
}

inline double finite_diff_partial(const Expr& e, const std::vector<double>& point,
                                  int i, int j) {
    const double hi = 1e-4 * std::max(1.0, std::fabs(point[static_cast<size_t>(i)]));
    const double hj = 1e-4 * std::max(1.0, std::fabs(point[static_cast<size_t>(j)]));
    if (i == j) {
        std::vector<double> p0 = point, pp = point, pm = point;
        pp[static_cast<size_t>(i)] += hi;
        pm[static_cast<size_t>(i)] -= hi;
        return (e.value(pp) - 2.0 * e.value(p0) + e.value(pm)) / (hi * hi);
    }
    std::vector<double> pp = point, pm = point, mp = point, mm = point;
    pp[static_cast<size_t>(i)] += hi; pp[static_cast<size_t>(j)] += hj;
    pm[static_cast<size_t>(i)] += hi; pm[static_cast<size_t>(j)] -= hj;
    mp[static_cast<size_t>(i)] -= hi; mp[static_cast<size_t>(j)] += hj;
    mm[static_cast<size_t>(i)] -= hi; mm[static_cast<size_t>(j)] -= hj;
    return (e.value(pp) - e.value(pm) - e.value(mp) + e.value(mm)) / (4.0 * hi * hj);
}

inline bool close_val(double a, double b, double tol = 1e-5) {
    return std::isfinite(a) && std::isfinite(b) &&
           std::fabs(a - b) <= tol * std::max(1.0, std::max(std::fabs(a), std::fabs(b)));
}

inline void require_json_num(const json& e, const std::string& key, double& out,
                             const std::string& op) {
    if (!e.contains(key) || !e.at(key).is_number())
        throw ValidationError(op + ": missing numeric field " + key);
    out = e.at(key).get<double>();
    require_finite(out, op + "." + key);
}

inline void require_json_vec(const json& e, const std::string& key, std::vector<double>& out,
                             const std::string& op) {
    if (!e.contains(key)) throw ValidationError(op + ": missing array field " + key);
    out = json_double_vec(e.at(key), op + "." + key);
}

inline void require_json_mat(const json& e, const std::string& key,
                             std::vector<std::vector<double>>& out,
                             const std::string& op) {
    if (!e.contains(key)) throw ValidationError(op + ": missing matrix field " + key);
    out = json_double_mat(e.at(key), op + "." + key);
}

inline void compare_vec_close(const std::vector<double>& a, const std::vector<double>& b,
                              const std::string& what, double tol = 1e-5) {
    if (a.size() != b.size())
        throw ValidationError(what + ": vector size mismatch");
    for (size_t i = 0; i < a.size(); ++i)
        if (!close_val(a[i], b[i], tol))
            throw ValidationError(what + ": component " + std::to_string(i) + " mismatch");
}

inline void compare_mat_close(const std::vector<std::vector<double>>& a,
                              const std::vector<std::vector<double>>& b,
                              const std::string& what, double tol = 1e-5) {
    if (a.size() != b.size())
        throw ValidationError(what + ": matrix row count mismatch");
    for (size_t i = 0; i < a.size(); ++i)
        compare_vec_close(a[i], b[i], what + " row " + std::to_string(i), tol);
}

} // namespace mvch
