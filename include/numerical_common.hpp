// SPDX-License-Identifier: GPL-3.0-or-later
// Independent numerical algorithms and expression helpers for the numerical
// domain oracle. All reference values are computed locally in C++ without an
// external math engine.
#pragma once

#include "contract_util.hpp"
#include "framework.hpp"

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

namespace numerical {

using json = nlohmann::json;
using harness::ValidationError;

constexpr double kPi = 3.141592653589793238462643383279502884;

class SplitMix64 {
public:
    explicit SplitMix64(uint64_t seed = 0x4E554DULL) : state_(seed) {}
    uint64_t next() {
        uint64_t z = (state_ += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    int rangeInt(int lo, int hi) {
        if (hi <= lo) return lo;
        const uint64_t span = static_cast<uint64_t>(hi - lo + 1);
        return lo + static_cast<int>(next() % span);
    }

private:
    uint64_t state_;
};

inline double require_finite(double v, const std::string& what) {
    if (!std::isfinite(v))
        throw ValidationError("non-finite numerical oracle value: " + what);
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
    json rows = json::array();
    for (size_t i = 0; i < m.size(); ++i) {
        json row = json::array();
        for (size_t j = 0; j < m[i].size(); ++j)
            row.push_back(jnum(m[i][j], what + "[" + std::to_string(i) + "][" +
                                             std::to_string(j) + "]"));
        rows.push_back(row);
    }
    return rows;
}

inline std::string num_text(double v, int prec = 12) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    std::ostringstream os;
    os << std::setprecision(prec) << v;
    return os.str();
}

inline bool close_num(double a, double b, double tol = 1e-7) {
    return std::isfinite(a) && std::isfinite(b) &&
           std::fabs(a - b) <= tol * (1.0 + std::max(std::fabs(a), std::fabs(b)));
}

// ---------------------------------------------------------------------------
// Real expression parser over variable x.
// ---------------------------------------------------------------------------
struct ExprNode {
    enum class Kind { Number, Var, Add, Sub, Mul, Div, Pow, Neg, Func };
    Kind kind = Kind::Number;
    double number = 0.0;
    std::string func;
    std::shared_ptr<ExprNode> a;
    std::shared_ptr<ExprNode> b;
};
using NodePtr = std::shared_ptr<ExprNode>;

inline NodePtr mk_num(double v) {
    auto n = std::make_shared<ExprNode>();
    n->kind = ExprNode::Kind::Number;
    n->number = v;
    return n;
}
inline NodePtr mk_var() {
    auto n = std::make_shared<ExprNode>();
    n->kind = ExprNode::Kind::Var;
    return n;
}
inline NodePtr mk_unary(ExprNode::Kind k, NodePtr a) {
    auto n = std::make_shared<ExprNode>();
    n->kind = k;
    n->a = std::move(a);
    return n;
}
inline NodePtr mk_binary(ExprNode::Kind k, NodePtr a, NodePtr b) {
    auto n = std::make_shared<ExprNode>();
    n->kind = k;
    n->a = std::move(a);
    n->b = std::move(b);
    return n;
}
inline NodePtr mk_func(const std::string& name, NodePtr a, NodePtr b = nullptr) {
    auto n = std::make_shared<ExprNode>();
    n->kind = ExprNode::Kind::Func;
    n->func = name;
    n->a = std::move(a);
    n->b = std::move(b);
    return n;
}

class ExprParser {
public:
    explicit ExprParser(std::string text) : s_(std::move(text)) {}

    NodePtr parse() {
        auto n = parse_expr();
        skip();
        if (pos_ != s_.size())
            throw ValidationError("unexpected trailing text in numerical expression: " + s_);
        return n;
    }

private:
    std::string s_;
    size_t pos_ = 0;

    void skip() {
        while (pos_ < s_.size() && std::isspace(static_cast<unsigned char>(s_[pos_])))
            ++pos_;
    }
    char peek() {
        skip();
        return pos_ < s_.size() ? s_[pos_] : '\0';
    }
    bool eat(char c) {
        skip();
        if (pos_ < s_.size() && s_[pos_] == c) {
            ++pos_;
            return true;
        }
        return false;
    }
    NodePtr parse_expr() {
        auto n = parse_term();
        for (;;) {
            const char c = peek();
            if (c == '+' || c == '-') {
                ++pos_;
                auto r = parse_term();
                n = mk_binary(c == '+' ? ExprNode::Kind::Add : ExprNode::Kind::Sub, n, r);
            } else {
                break;
            }
        }
        return n;
    }
    NodePtr parse_term() {
        auto n = parse_unary();
        for (;;) {
            const char c = peek();
            if (c == '*' || c == '/') {
                ++pos_;
                auto r = parse_unary();
                n = mk_binary(c == '*' ? ExprNode::Kind::Mul : ExprNode::Kind::Div, n, r);
            } else {
                break;
            }
        }
        return n;
    }
    NodePtr parse_unary() {
        const char c = peek();
        if (c == '+') {
            ++pos_;
            return parse_unary();
        }
        if (c == '-') {
            ++pos_;
            return mk_unary(ExprNode::Kind::Neg, parse_unary());
        }
        return parse_power();
    }
    NodePtr parse_power() {
        auto base = parse_primary();
        if (peek() == '^') {
            ++pos_;
            auto exponent = parse_unary();
            return mk_binary(ExprNode::Kind::Pow, base, exponent);
        }
        return base;
    }
    NodePtr parse_primary() {
        skip();
        if (pos_ >= s_.size())
            throw ValidationError("unexpected end of numerical expression: " + s_);
        if (s_[pos_] == '(') {
            ++pos_;
            auto n = parse_expr();
            if (!eat(')'))
                throw ValidationError("unbalanced parentheses in numerical expression: " + s_);
            return n;
        }
        const unsigned char ch = static_cast<unsigned char>(s_[pos_]);
        if (std::isdigit(ch) || s_[pos_] == '.') {
            const char* begin = s_.c_str() + pos_;
            char* end = nullptr;
            const double v = std::strtod(begin, &end);
            if (end == begin)
                throw ValidationError("invalid number in numerical expression: " + s_);
            pos_ = static_cast<size_t>(end - s_.c_str());
            return mk_num(v);
        }
        if (std::isalpha(ch) || s_[pos_] == '_') {
            const size_t start = pos_;
            while (pos_ < s_.size()) {
                const unsigned char cc = static_cast<unsigned char>(s_[pos_]);
                if (std::isalnum(cc) || s_[pos_] == '_') ++pos_;
                else break;
            }
            const std::string name = s_.substr(start, pos_ - start);
            if (eat('(')) {
                NodePtr first = parse_expr();
                NodePtr second;
                if (eat(',')) second = parse_expr();
                if (!eat(')'))
                    throw ValidationError("unbalanced function call in numerical expression: " + s_);
                if (name == "pow") {
                    if (!second)
                        throw ValidationError("pow requires two arguments");
                    return mk_func(name, first, second);
                }
                if (second) throw ValidationError("unexpected second argument for " + name);
                return mk_func(name, first);
            }
            if (name == "pi") return mk_num(kPi);
            if (name == "e") return mk_num(std::exp(1.0));
            if (name == "x") return mk_var();
            throw ValidationError("unknown identifier '" + name + "' in numerical expression");
        }
        throw ValidationError("unexpected character in numerical expression: " + s_);
    }
};

inline NodePtr compile_expr(const std::string& text) {
    return ExprParser(text).parse();
}

inline double eval_node(const NodePtr& n, double x) {
    if (!n) throw ValidationError("null numerical expression node");
    switch (n->kind) {
        case ExprNode::Kind::Number: return n->number;
        case ExprNode::Kind::Var: return x;
        case ExprNode::Kind::Add: return eval_node(n->a, x) + eval_node(n->b, x);
        case ExprNode::Kind::Sub: return eval_node(n->a, x) - eval_node(n->b, x);
        case ExprNode::Kind::Mul: return eval_node(n->a, x) * eval_node(n->b, x);
        case ExprNode::Kind::Div: return eval_node(n->a, x) / eval_node(n->b, x);
        case ExprNode::Kind::Pow: return std::pow(eval_node(n->a, x), eval_node(n->b, x));
        case ExprNode::Kind::Neg: return -eval_node(n->a, x);
        case ExprNode::Kind::Func: {
            const double v = eval_node(n->a, x);
            if (n->func == "sin") return std::sin(v);
            if (n->func == "cos") return std::cos(v);
            if (n->func == "tan") return std::tan(v);
            if (n->func == "exp") return std::exp(v);
            if (n->func == "log" || n->func == "ln") return std::log(v);
            if (n->func == "sqrt") return std::sqrt(v);
            if (n->func == "sinh") return std::sinh(v);
            if (n->func == "cosh") return std::cosh(v);
            if (n->func == "tanh") return std::tanh(v);
            if (n->func == "abs") return std::fabs(v);
            if (n->func == "pow") return std::pow(v, eval_node(n->b, x));
            throw ValidationError("unknown function '" + n->func + "'");
        }
    }
    return 0.0;
}

inline double eval_expr(const std::string& expr, double x) {
    return eval_node(compile_expr(expr), x);
}

// ---------------------------------------------------------------------------
// Root finding
// ---------------------------------------------------------------------------
inline double bisection_root(const std::function<double(double)>& f, double a, double b,
                             double tol, int max_iter) {
    double fa = f(a), fb = f(b);
    if (!std::isfinite(fa) || !std::isfinite(fb))
        throw ValidationError("bisection interval evaluation is not finite");
    if (fa == 0.0) return a;
    if (fb == 0.0) return b;
    if (fa * fb > 0.0)
        throw ValidationError("bisection interval does not bracket a root");
    for (int it = 0; it < max_iter && (b - a) > tol; ++it) {
        const double m = 0.5 * (a + b);
        const double fm = f(m);
        if (fm == 0.0 || (b - a) * 0.5 <= tol) return m;
        if (fa * fm < 0.0) {
            b = m;
            fb = fm;
        } else {
            a = m;
            fa = fm;
        }
    }
    return 0.5 * (a + b);
}

inline double newton_root(const std::function<double(double)>& f,
                          const std::function<double(double)>& df, double x0,
                          double tol, int max_iter) {
    double x = x0;
    for (int it = 0; it < max_iter; ++it) {
        const double fx = f(x);
        if (std::fabs(fx) <= 1e-15) return x;
        const double d = df(x);
        if (std::fabs(d) < 1e-15) throw ValidationError("Newton derivative vanished");
        const double step = fx / d;
        x -= step;
        if (std::fabs(step) <= tol) return x;
    }
    throw ValidationError("Newton iteration did not converge");
}

inline double secant_root(const std::function<double(double)>& f, double x0, double x1,
                          double tol, int max_iter) {
    double f0 = f(x0), f1 = f(x1);
    for (int it = 0; it < max_iter; ++it) {
        if (std::fabs(f1) <= 1e-15) return x1;
        const double den = f1 - f0;
        if (std::fabs(den) < 1e-18) throw ValidationError("secant denominator vanished");
        const double x2 = x1 - f1 * (x1 - x0) / den;
        if (std::fabs(x2 - x1) <= tol) return x2;
        x0 = x1;
        f0 = f1;
        x1 = x2;
        f1 = f(x1);
    }
    throw ValidationError("secant iteration did not converge");
}

inline std::vector<double> find_all_roots_scan(const std::function<double(double)>& f,
                                               double a, double b, int steps = 4000) {
    std::vector<double> roots;
    const double h = (b - a) / static_cast<double>(steps);
    double prev_x = a, prev_f = f(a);
    auto add_root = [&](double r) {
        for (double e : roots)
            if (std::fabs(e - r) < 1e-6) return;
        roots.push_back(r);
    };
    if (std::fabs(prev_f) < 1e-12) add_root(a);
    for (int k = 1; k <= steps; ++k) {
        const double x = a + h * static_cast<double>(k);
        const double fx = f(x);
        if (std::fabs(fx) < 1e-12) {
            add_root(x);
        } else if (std::fabs(prev_f) >= 1e-12 && prev_f * fx < 0.0) {
            add_root(bisection_root(f, prev_x, x, 1e-13, 200));
        }
        prev_x = x;
        prev_f = fx;
    }
    std::sort(roots.begin(), roots.end());
    return roots;
}

// ---------------------------------------------------------------------------
// Interpolation
// ---------------------------------------------------------------------------
inline std::vector<double> newton_divided_differences(const std::vector<double>& nodes,
                                                       const std::vector<double>& values) {
    const size_t n = nodes.size();
    if (values.size() != n || n == 0)
        throw ValidationError("interpolation nodes/values size mismatch");
    std::vector<std::vector<double>> table(n, std::vector<double>(n, 0.0));
    for (size_t i = 0; i < n; ++i) table[i][0] = values[i];
    for (size_t j = 1; j < n; ++j) {
        for (size_t i = 0; i + j < n; ++i) {
            const double den = nodes[i + j] - nodes[i];
            if (std::fabs(den) < 1e-14)
                throw ValidationError("duplicate interpolation node");
            table[i][j] = (table[i + 1][j - 1] - table[i][j - 1]) / den;
        }
    }
    std::vector<double> coeffs(n);
    for (size_t i = 0; i < n; ++i) coeffs[i] = table[0][i];
    return coeffs;
}

inline double eval_newton_polynomial(const std::vector<double>& nodes,
                                     const std::vector<double>& coeffs, double x) {
    const size_t n = coeffs.size();
    if (n == 0) return 0.0;
    double result = coeffs[n - 1];
    for (size_t i = n - 1; i-- > 0;) result = result * (x - nodes[i]) + coeffs[i];
    return result;
}

inline std::vector<double> interpolation_monomial_coefficients(
    const std::vector<double>& nodes, const std::vector<double>& values) {
    const std::vector<double> c = newton_divided_differences(nodes, values);
    std::vector<double> poly(1, c[0]);
    for (size_t j = 1; j < nodes.size(); ++j) {
        std::vector<double> next(poly.size() + 1, 0.0);
        for (size_t k = 0; k < poly.size(); ++k) {
            next[k + 1] += poly[k];
            next[k] -= poly[k] * nodes[j - 1];
        }
        next[0] += c[j];
        poly = std::move(next);
    }
    return poly;
}

inline double lagrange_value(const std::vector<double>& nodes,
                             const std::vector<double>& values, double x) {
    double total = 0.0;
    const size_t n = nodes.size();
    for (size_t i = 0; i < n; ++i) {
        double basis = 1.0;
        for (size_t j = 0; j < n; ++j) {
            if (j == i) continue;
            basis *= (x - nodes[j]) / (nodes[i] - nodes[j]);
        }
        total += values[i] * basis;
    }
    return total;
}

inline std::vector<double> chebyshev_nodes(int degree) {
    const int n = degree + 1;
    std::vector<double> nodes;
    nodes.reserve(static_cast<size_t>(n));
    for (int j = 0; j < n; ++j)
        nodes.push_back(std::cos(kPi * (2.0 * j + 1.0) / (2.0 * n)));
    std::sort(nodes.begin(), nodes.end());
    return nodes;
}

inline std::vector<double> equidistant_nodes(int n, double a, double b) {
    if (n < 2) throw ValidationError("equidistant interpolation needs at least 2 nodes");
    std::vector<double> nodes;
    nodes.reserve(static_cast<size_t>(n));
    for (int j = 0; j < n; ++j)
        nodes.push_back(a + (b - a) * static_cast<double>(j) / static_cast<double>(n - 1));
    return nodes;
}

inline std::pair<double, double> natural_cubic_spline(const std::vector<double>& nodes,
                                                       const std::vector<double>& values,
                                                       double x) {
    const size_t n = nodes.size();
    if (n < 3 || values.size() != n)
        throw ValidationError("natural cubic spline requires at least three nodes");
    const size_t interior = n - 2;
    std::vector<double> lower(interior, 0.0), diag(interior, 0.0),
        upper(interior, 0.0), rhs(interior, 0.0), second(n, 0.0);
    for (size_t i = 1; i < n - 1; ++i) {
        const double h0 = nodes[i] - nodes[i - 1];
        const double h1 = nodes[i + 1] - nodes[i];
        if (h0 <= 0.0 || h1 <= 0.0) throw ValidationError("spline nodes must increase");
        lower[i - 1] = (i > 1) ? h0 : 0.0;
        diag[i - 1] = 2.0 * (h0 + h1);
        upper[i - 1] = (i + 1 < n - 1) ? h1 : 0.0;
        rhs[i - 1] = 6.0 * ((values[i + 1] - values[i]) / h1 -
                            (values[i] - values[i - 1]) / h0);
    }
    // Independent Thomas solve.
    std::vector<double> cprime(interior, 0.0), dprime(interior, 0.0);
    cprime[0] = upper[0] / diag[0];
    dprime[0] = rhs[0] / diag[0];
    for (size_t i = 1; i < interior; ++i) {
        const double den = diag[i] - lower[i] * cprime[i - 1];
        if (std::fabs(den) < 1e-15) throw ValidationError("singular spline system");
        cprime[i] = upper[i] / den;
        dprime[i] = (rhs[i] - lower[i] * dprime[i - 1]) / den;
    }
    second[n - 2] = dprime[interior - 1];
    for (size_t i = interior - 1; i-- > 0;)
        second[i + 1] = dprime[i] - cprime[i] * second[i + 2];
    second[0] = 0.0;
    second[n - 1] = 0.0;

    if (x < nodes.front() - 1e-12 || x > nodes.back() + 1e-12)
        throw ValidationError("spline query outside node interval");
    size_t seg = 0;
    while (seg + 1 < n - 1 && x > nodes[seg + 1]) ++seg;
    const double h = nodes[seg + 1] - nodes[seg];
    const double t = x - nodes[seg];
    const double b = (values[seg + 1] - values[seg]) / h -
                     h * (2.0 * second[seg] + second[seg + 1]) / 6.0;
    const double c = second[seg] / 2.0;
    const double d = (second[seg + 1] - second[seg]) / (6.0 * h);
    const double value = values[seg] + t * (b + t * (c + t * d));
    const double deriv = b + t * (2.0 * c + t * 3.0 * d);
    return {value, deriv};
}

// ---------------------------------------------------------------------------
// Differentiation
// ---------------------------------------------------------------------------
inline double forward_difference(const std::function<double(double)>& f, double x,
                                 double h) {
    return (f(x + h) - f(x)) / h;
}

inline double central_difference(const std::function<double(double)>& f, double x,
                                 double h) {
    return (f(x + h) - f(x - h)) / (2.0 * h);
}

inline double richardson_derivative(const std::function<double(double)>& f, double x,
                                    double h, int levels) {
    if (levels < 1) throw ValidationError("Richardson levels must be positive");
    std::vector<std::vector<double>> r(static_cast<size_t>(levels),
                                       std::vector<double>(static_cast<size_t>(levels), 0.0));
    for (int k = 0; k < levels; ++k) {
        r[k][0] = central_difference(f, x, h / std::pow(2.0, k));
        for (int j = 1; j <= k; ++j) {
            const double factor = std::pow(4.0, j) - 1.0;
            r[k][j] = r[k][j - 1] + (r[k][j - 1] - r[k - 1][j - 1]) / factor;
        }
    }
    return r[levels - 1][levels - 1];
}

// ---------------------------------------------------------------------------
// Quadrature
// ---------------------------------------------------------------------------
inline double gauss_legendre(const std::function<double(double)>& f, double a, double b,
                             int points) {
    static const double x2[1] = {0.57735026918962576451};
    static const double w2[1] = {1.0};
    static const double x3[2] = {0.77459666924148337704, 0.0};
    static const double w3[2] = {0.55555555555555555556, 0.88888888888888888889};
    static const double x4[2] = {0.33998104358485626480, 0.86113631159405257522};
    static const double w4[2] = {0.65214515486254614263, 0.34785484513745385737};
    static const double x5[3] = {0.53846931010568309104, 0.90617984593866399280, 0.0};
    static const double w5[3] = {0.47862867049936646804, 0.23692688505618908751,
                                 0.56888888888888888889};
    const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
    double total = 0.0;
    auto add_pair = [&](double node, double weight) {
        total += weight * (f(mid - half * node) + f(mid + half * node));
    };
    if (points == 2) {
        for (int i = 0; i < 1; ++i) add_pair(x2[i], w2[i]);
    } else if (points == 3) {
        add_pair(x3[0], w3[0]);
        total += w3[1] * f(mid);
    } else if (points == 4) {
        for (int i = 0; i < 2; ++i) add_pair(x4[i], w4[i]);
    } else if (points == 5) {
        add_pair(x5[0], w5[0]);
        add_pair(x5[1], w5[1]);
        total += w5[2] * f(mid);
    } else {
        throw ValidationError("unsupported Gauss-Legendre point count");
    }
    return half * total;
}

inline double gauss_kronrod_15(const std::function<double(double)>& f, double a, double b) {
    static const double xp[8] = {
        0.991455371120812639206854697526329,
        0.949107912342758524526189684047851,
        0.864864423359769072789712788640926,
        0.741531185599394439863864773280788,
        0.586087235467691130294144838258730,
        0.405845151377397166906606412076961,
        0.207784955007898467600689403773245,
        0.0};
    static const double wk[8] = {
        0.022935322010529224963732008058970,
        0.063092092629978553290700663189204,
        0.104790010322250183839876322541518,
        0.140653259715525918745189590510238,
        0.169004726639267902826583426598550,
        0.190350578064785409913256402421014,
        0.204432940075298892414161999234649,
        0.209482141084727828012999174891714};
    const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
    double total = wk[7] * f(mid);
    for (int i = 0; i < 7; ++i)
        total += wk[i] * (f(mid - half * xp[i]) + f(mid + half * xp[i]));
    return half * total;
}

inline double romberg_integral(const std::function<double(double)>& f, double a, double b,
                               int depth) {
    if (depth < 0) throw ValidationError("negative Romberg depth");
    auto trap = [&](int n) {
        const double h = (b - a) / static_cast<double>(n);
        double s = 0.5 * (f(a) + f(b));
        for (int i = 1; i < n; ++i) s += f(a + h * static_cast<double>(i));
        return s * h;
    };
    std::vector<std::vector<double>> r(static_cast<size_t>(depth + 1),
                                       std::vector<double>(static_cast<size_t>(depth + 1), 0.0));
    r[0][0] = trap(1);
    for (int k = 1; k <= depth; ++k) {
        r[k][0] = trap(1 << k);
        for (int j = 1; j <= k; ++j)
            r[k][j] = r[k][j - 1] + (r[k][j - 1] - r[k - 1][j - 1]) /
                                         (std::pow(4.0, j) - 1.0);
    }
    return r[depth][depth];
}

inline double adaptive_simpson_rec(const std::function<double(double)>& f, double a,
                                   double b, double eps, double whole, int depth) {
    const double m = 0.5 * (a + b);
    const double lm = 0.5 * (a + m), rm = 0.5 * (m + b);
    const double left = (m - a) / 6.0 * (f(a) + 4.0 * f(lm) + f(m));
    const double right = (b - m) / 6.0 * (f(m) + 4.0 * f(rm) + f(b));
    const double delta = left + right - whole;
    if (depth <= 0 || std::fabs(delta) <= 15.0 * eps)
        return left + right + delta / 15.0;
    return adaptive_simpson_rec(f, a, m, eps * 0.5, left, depth - 1) +
           adaptive_simpson_rec(f, m, b, eps * 0.5, right, depth - 1);
}

inline double adaptive_simpson(const std::function<double(double)>& f, double a, double b,
                               double eps) {
    const double m = 0.5 * (a + b);
    const double whole = (b - a) / 6.0 * (f(a) + 4.0 * f(m) + f(b));
    return adaptive_simpson_rec(f, a, b, eps, whole, 30);
}

// ---------------------------------------------------------------------------
// Dense small-matrix helpers
// ---------------------------------------------------------------------------
using Matrix = std::vector<std::vector<double>>;
using Vector = std::vector<double>;

inline Vector solve_linear(Matrix A, Vector b) {
    const size_t n = A.size();
    if (b.size() != n) throw ValidationError("linear solve dimension mismatch");
    for (size_t i = 0; i < n; ++i)
        if (A[i].size() != n) throw ValidationError("matrix must be square");
    for (size_t col = 0; col < n; ++col) {
        size_t pivot = col;
        double best = std::fabs(A[col][col]);
        for (size_t row = col + 1; row < n; ++row) {
            if (std::fabs(A[row][col]) > best) {
                best = std::fabs(A[row][col]);
                pivot = row;
            }
        }
        if (best < 1e-14) throw ValidationError("singular linear system");
        if (pivot != col) {
            std::swap(A[pivot], A[col]);
            std::swap(b[pivot], b[col]);
        }
        for (size_t row = col + 1; row < n; ++row) {
            const double factor = A[row][col] / A[col][col];
            for (size_t j = col; j < n; ++j) A[row][j] -= factor * A[col][j];
            b[row] -= factor * b[col];
        }
    }
    Vector x(n, 0.0);
    for (size_t ii = n; ii-- > 0;) {
        double s = b[ii];
        for (size_t j = ii + 1; j < n; ++j) s -= A[ii][j] * x[j];
        x[ii] = s / A[ii][ii];
    }
    return x;
}

inline double det2(double a, double b, double c, double d) {
    return a * d - b * c;
}

inline double norm_inf_vec(const Vector& v) {
    double m = 0.0;
    for (double x : v) m = std::max(m, std::fabs(x));
    return m;
}

inline double norm_inf_mat(const Matrix& A) {
    double m = 0.0;
    for (const auto& row : A) {
        double s = 0.0;
        for (double x : row) s += std::fabs(x);
        m = std::max(m, s);
    }
    return m;
}

inline double norm2_vec(const Vector& v) {
    double s = 0.0;
    for (double x : v) s += x * x;
    return std::sqrt(s);
}

inline Vector mat_vec(const Matrix& A, const Vector& x) {
    if (A.empty()) throw ValidationError("matrix-vector mismatch");
    Vector y(A.size(), 0.0);
    for (size_t i = 0; i < A.size(); ++i) {
        if (A[i].size() != x.size()) throw ValidationError("matrix-vector size mismatch");
        for (size_t j = 0; j < x.size(); ++j) y[i] += A[i][j] * x[j];
    }
    return y;
}

inline Matrix mat_mul(const Matrix& A, const Matrix& B) {
    if (A.empty() || B.empty() || A[0].size() != B.size())
        throw ValidationError("matrix multiply dimension mismatch");
    Matrix C(A.size(), Vector(B[0].size(), 0.0));
    for (size_t i = 0; i < A.size(); ++i)
        for (size_t k = 0; k < B.size(); ++k)
            for (size_t j = 0; j < B[0].size(); ++j) C[i][j] += A[i][k] * B[k][j];
    return C;
}

} // namespace numerical
