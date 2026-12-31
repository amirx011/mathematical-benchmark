// SPDX-License-Identifier: GPL-3.0-or-later
// Independent dependency header and analytic oracle helpers for the PDE
// domain. Reference values are computed locally in C++ from closed-form PDE
// solutions, characteristic/implicit relations, series coefficients, and
// direct symbolic/numerical substitution; a small real expression parser and
// Simpson quadrature are used for profile and Parseval checks. No external
// math engine is used as an oracle.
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
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace pde {

using json = nlohmann::json;
using harness::Outcome;
using harness::ValidationError;

constexpr double kPi = 3.141592653589793238462643383279502884;

class SplitMix64 {
public:
    explicit SplitMix64(uint64_t seed = 0x504445ULL) : state_(seed) {}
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
    int rangeInt(int lo, int hi) {
        if (hi <= lo) return lo;
        return lo + static_cast<int>(range(static_cast<uint64_t>(hi - lo + 1)));
    }

private:
    uint64_t state_;
};

inline double require_finite(double v, const std::string& what) {
    if (!std::isfinite(v))
        throw ValidationError("non-finite PDE oracle value: " + what);
    return v;
}

inline json jnum(double v, const std::string& what) {
    return json(require_finite(v, what));
}

inline json jvec(const std::vector<double>& v, const std::string& what) {
    json arr = json::array();
    for (size_t i = 0; i < v.size(); ++i)
        arr.push_back(jnum(v[i], what + "[" + std::to_string(i) + "]"));
    return arr;
}

inline std::string num_text(double v, int prec = 12) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    std::ostringstream os;
    os << std::setprecision(prec) << v;
    return os.str();
}

// ---------------------------------------------------------------------------
// Small real expression parser over variables x, y, t, s, z, r, theta, u, n.
// ---------------------------------------------------------------------------
enum VarId {
    VX = 0, VY, VT, VS, VZ, VR, VTHETA, VU, VN, VAR_COUNT
};

inline int var_index(const std::string& name) {
    if (name == "x") return VX;
    if (name == "y") return VY;
    if (name == "t") return VT;
    if (name == "s") return VS;
    if (name == "z") return VZ;
    if (name == "r") return VR;
    if (name == "theta") return VTHETA;
    if (name == "u") return VU;
    if (name == "n") return VN;
    return -1;
}

struct ExprNode {
    enum class Kind { Number, Var, Add, Sub, Mul, Div, Pow, Neg, Func };
    Kind kind = Kind::Number;
    double number = 0.0;
    int var = -1;
    std::string func;
    std::shared_ptr<ExprNode> a;
    std::shared_ptr<ExprNode> b;
};
using NodePtr = std::shared_ptr<ExprNode>;

inline NodePtr make_number(double v) {
    auto n = std::make_shared<ExprNode>();
    n->kind = ExprNode::Kind::Number;
    n->number = v;
    return n;
}

inline NodePtr make_var(int id) {
    auto n = std::make_shared<ExprNode>();
    n->kind = ExprNode::Kind::Var;
    n->var = id;
    return n;
}

inline NodePtr make_unary(ExprNode::Kind k, NodePtr a) {
    auto n = std::make_shared<ExprNode>();
    n->kind = k;
    n->a = std::move(a);
    return n;
}

inline NodePtr make_binary(ExprNode::Kind k, NodePtr a, NodePtr b) {
    auto n = std::make_shared<ExprNode>();
    n->kind = k;
    n->a = std::move(a);
    n->b = std::move(b);
    return n;
}

inline NodePtr make_func(const std::string& name, NodePtr a, NodePtr b = nullptr) {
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
            throw ValidationError("unexpected trailing text in expression: " + s_);
        return n;
    }

private:
    std::string s_;
    size_t pos_ = 0;

    void skip() {
        while (pos_ < s_.size() &&
               std::isspace(static_cast<unsigned char>(s_[pos_])))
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
                n = make_binary(c == '+' ? ExprNode::Kind::Add : ExprNode::Kind::Sub,
                                n, r);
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
                n = make_binary(c == '*' ? ExprNode::Kind::Mul : ExprNode::Kind::Div,
                                n, r);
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
            return make_unary(ExprNode::Kind::Neg, parse_unary());
        }
        return parse_power();
    }

    NodePtr parse_power() {
        auto base = parse_primary();
        if (peek() == '^') {
            ++pos_;
            auto exponent = parse_unary();
            return make_binary(ExprNode::Kind::Pow, base, exponent);
        }
        return base;
    }

    NodePtr parse_primary() {
        skip();
        if (pos_ >= s_.size())
            throw ValidationError("unexpected end of expression: " + s_);
        if (s_[pos_] == '(') {
            ++pos_;
            auto n = parse_expr();
            if (!eat(')'))
                throw ValidationError("unbalanced parentheses in expression: " + s_);
            return n;
        }
        const unsigned char ch = static_cast<unsigned char>(s_[pos_]);
        if (std::isdigit(ch) || s_[pos_] == '.') {
            const char* begin = s_.c_str() + pos_;
            char* end = nullptr;
            const double v = std::strtod(begin, &end);
            if (end == begin)
                throw ValidationError("invalid number in expression: " + s_);
            pos_ = static_cast<size_t>(end - s_.c_str());
            return make_number(v);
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
                    throw ValidationError("unbalanced function call in expression: " + s_);
                if (name == "pow") {
                    if (!second)
                        throw ValidationError("pow requires two arguments in expression: " + s_);
                    return make_func(name, first, second);
                }
                if (second)
                    throw ValidationError("unexpected second argument for " + name);
                return make_func(name, first);
            }
            if (name == "pi") return make_number(kPi);
            if (name == "e") return make_number(std::exp(1.0));
            const int id = var_index(name);
            if (id < 0)
                throw ValidationError("unknown identifier '" + name + "' in expression: " + s_);
            return make_var(id);
        }
        throw ValidationError("unexpected character in expression: " + s_);
    }
};

inline NodePtr compile_expr(const std::string& text) {
    return ExprParser(text).parse();
}

inline double eval_node(const NodePtr& n, const std::array<double, VAR_COUNT>& vars) {
    if (!n) throw ValidationError("null expression node");
    switch (n->kind) {
        case ExprNode::Kind::Number: return n->number;
        case ExprNode::Kind::Var: return vars[static_cast<size_t>(n->var)];
        case ExprNode::Kind::Add: return eval_node(n->a, vars) + eval_node(n->b, vars);
        case ExprNode::Kind::Sub: return eval_node(n->a, vars) - eval_node(n->b, vars);
        case ExprNode::Kind::Mul: return eval_node(n->a, vars) * eval_node(n->b, vars);
        case ExprNode::Kind::Div: return eval_node(n->a, vars) / eval_node(n->b, vars);
        case ExprNode::Kind::Pow: return std::pow(eval_node(n->a, vars), eval_node(n->b, vars));
        case ExprNode::Kind::Neg: return -eval_node(n->a, vars);
        case ExprNode::Kind::Func: {
            const double v = eval_node(n->a, vars);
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
            if (n->func == "pow") return std::pow(v, eval_node(n->b, vars));
            throw ValidationError("unknown function '" + n->func + "'");
        }
    }
    return 0.0;
}

inline double eval_at_x(const NodePtr& n, double x, double y = 0.0) {
    std::array<double, VAR_COUNT> vars{};
    vars[VX] = x;
    vars[VY] = y;
    return eval_node(n, vars);
}

inline double eval_at_xy(const NodePtr& n, double x, double y) {
    return eval_at_x(n, x, y);
}

template <typename F>
inline double simpson(F&& f, double a, double b, int intervals = 512) {
    if (intervals < 2) intervals = 2;
    if (intervals % 2) ++intervals;
    const double h = (b - a) / static_cast<double>(intervals);
    double sum = f(a) + f(b);
    for (int i = 1; i < intervals; ++i) {
        const double x = a + h * static_cast<double>(i);
        sum += (i % 2 ? 4.0 : 2.0) * f(x);
    }
    return sum * h / 3.0;
}

inline bool close_num(double a, double b, double tol = 1e-7) {
    return std::isfinite(a) && std::isfinite(b) &&
           std::fabs(a - b) <= tol * (1.0 + std::max(std::fabs(a), std::fabs(b)));
}

// ---------------------------------------------------------------------------
// Closed-form analytic helpers used by generators and validators.
// ---------------------------------------------------------------------------
inline std::pair<std::string, double> classify_pde(double A, double B, double C) {
    const double disc = B * B - 4.0 * A * C;
    const double tol = 1e-10 * (1.0 + std::fabs(B * B) + std::fabs(4.0 * A * C));
    if (disc > tol) return {"hyperbolic", disc};
    if (disc < -tol) return {"elliptic", disc};
    return {"parabolic", disc};
}

inline double legendre_P(int n, double x) {
    if (n <= 0) return 1.0;
    if (n == 1) return x;
    double p0 = 1.0, p1 = x;
    for (int k = 1; k < n; ++k) {
        const double p2 = ((2.0 * k + 1.0) * x * p1 - k * p0) /
                          static_cast<double>(k + 1);
        p0 = p1;
        p1 = p2;
    }
    return p1;
}

inline double first_order_solution(double a, double b, double c,
                                   const NodePtr& f, double x, double y) {
    return eval_at_x(f, x - (a / b) * y) + (c / b) * y;
}

inline double characteristics_solution(double a, double b, double p, double q,
                                       const NodePtr& f, double x, double y) {
    const double arg = x - (a / b) * y;
    if (std::fabs(p) < 1e-12) return eval_at_x(f, arg) + (q / b) * y;
    return (eval_at_x(f, arg) + q / p) * std::exp((p / b) * y) - q / p;
}

inline double implicit_transport_root(const NodePtr& f, double c, double b,
                                      double x, double t) {
    auto f_at = [&](double u) {
        return eval_at_x(f, x - (c * u + b) * t);
    };
    double u = f_at(0.0);
    for (int iter = 0; iter < 80; ++iter) {
        const double res = u - f_at(u);
        if (std::fabs(res) < 1e-14) return u;
        const double arg = x - (c * u + b) * t;
        const double h = 1e-6;
        const double fp = (eval_at_x(f, arg + h) - eval_at_x(f, arg - h)) / (2.0 * h);
        const double deriv = 1.0 + c * t * fp;
        if (std::fabs(deriv) < 1e-12)
            throw ValidationError("implicit transport root derivative vanished");
        const double step = res / deriv;
        u -= step;
        if (std::fabs(step) < 1e-14) return u;
    }
    throw ValidationError("implicit transport root did not converge");
}

inline double separation_solution(double A, double C, double L, int mode,
                                  double x, double y) {
    const double k = mode * kPi / L;
    const double ratio = A / C;
    if (ratio > 0.0) {
        return std::sin(k * x) * std::sinh(k * std::sqrt(ratio) * y);
    }
    return std::sin(k * x) * std::sin(k * std::sqrt(-ratio) * y);
}

inline double heat_series_solution(double amp, double alpha, double L, int m,
                                   double x, double t) {
    const double k = m * kPi / L;
    return amp * std::sin(k * x) * std::exp(-alpha * alpha * k * k * t);
}

inline double heat_series_decay(double alpha, double L, int m) {
    const double k = m * kPi / L;
    return alpha * alpha * k * k;
}

inline double wave_series_solution(double amp, double c, double L, int m,
                                   double x, double t) {
    const double k = m * kPi / L;
    return amp * std::sin(k * x) * std::cos(c * k * t);
}

inline double wave_series_frequency(double c, double L, int m) {
    return c * m * kPi / L;
}

inline double laplace_series_solution(double amp, double a, double b, int m,
                                      double x, double y) {
    const double k = m * kPi / a;
    const double den = std::sinh(k * b);
    if (std::fabs(den) < 1e-12)
        throw ValidationError("degenerate Laplace-series sinh denominator");
    return amp * std::sin(k * x) * std::sinh(k * y) / den;
}

inline double heat_kernel_solution(int mode, double alpha, double coef,
                                   double x, double t) {
    if (mode == 0) {
        const double den = 1.0 + 4.0 * coef * alpha * alpha * t;
        return std::exp(-coef * x * x / den) / std::sqrt(den);
    }
    if (mode == 1) {
        return std::sin(coef * x) * std::exp(-alpha * alpha * coef * coef * t);
    }
    return x * x + 2.0 * alpha * alpha * t + coef;
}

inline double disk_solution(double R, int mode, int k, double amp,
                            double r, double theta) {
    const double rho = r / R;
    if (mode == 0) return amp;
    if (mode == 1) return amp * std::pow(rho, k) * std::sin(k * theta);
    return amp * std::pow(rho, k) * std::cos(k * theta);
}

inline double annulus_solution(double R1, double R2, int k, int trig,
                               double amp, double r, double theta) {
    const double den = std::pow(R2, k) - std::pow(R1, 2 * k) * std::pow(R2, -k);
    if (std::fabs(den) < 1e-12)
        throw ValidationError("degenerate annulus denominator");
    const double radial =
        (std::pow(r, k) - std::pow(R1, 2 * k) * std::pow(r, -k)) / den;
    const double ang = trig == 1 ? std::sin(k * theta) : std::cos(k * theta);
    return amp * radial * ang;
}

inline double sphere_solution(double R, int l, double amp,
                              double r, double theta) {
    return amp * std::pow(r / R, l) * legendre_P(l, std::cos(theta));
}

inline double step_F(int mode, double a, double s) {
    switch (mode) {
        case 0: return 1.0 / (s * s);
        case 1: return 1.0 / s;
        case 2: return 2.0 / (s * s * s);
        case 3: return 1.0 / (s + a);
        case 4: return a / (s * s + a * a);
        default: return s / (s * s + a * a);
    }
}

inline double laplace_F(int mode, double a, double s) {
    switch (mode) {
        case 0: return 1.0 / (s + a);
        case 1: return 1.0 / ((s + a) * (s + a));
        case 2: return a / (s * s + a * a);
        case 3: return s / (s * s + a * a);
        case 4: return a / (s * s);
        default: return 2.0 * a / (s * s * s);
    }
}

inline double inverse_laplace_value(int mode, double a, double t) {
    switch (mode) {
        case 0: return std::exp(-a * t);
        case 1: return t * std::exp(-a * t);
        case 2: return std::sin(a * t) / a;
        case 3: return std::cos(a * t);
        default: return std::exp(-a * t) * std::sin(t);
    }
}

inline double transform_derivative_F(int mode, double a, double s) {
    switch (mode) {
        case 0: return 1.0 / (s + a);
        case 1: return 1.0 / ((s + a) * (s + a));
        case 2: return a / (s * s + a * a);
        default: return s / (s * s + a * a);
    }
}

inline double transform_derivative_value(int mode, double a, double y0,
                                         double v0, double s) {
    return s * s * transform_derivative_F(mode, a, s) - s * y0 - v0;
}

inline double factorial_d(int n) {
    double v = 1.0;
    for (int k = 2; k <= n; ++k) v *= static_cast<double>(k);
    return v;
}

inline double continuous_convolution_value(int p, int q, double t) {
    const double coef = factorial_d(p) * factorial_d(q) / factorial_d(p + q + 1);
    return coef * std::pow(t, p + q + 1);
}

inline double discrete_convolution_value(double a, double b, int n) {
    double s = 0.0;
    for (int k = 0; k <= n; ++k)
        s += std::pow(a, k) * std::pow(b, n - k);
    return s;
}

inline double fourier_gaussian_value(double a, double w) {
    return std::sqrt(kPi / a) * std::exp(-w * w / (4.0 * a));
}

inline double helmholtz_solution(double a, double b, double k, int m, int n,
                                 double amp, double x, double y) {
    const double la = m * kPi / a;
    const double lb = n * kPi / b;
    const double den = k * k - la * la - lb * lb;
    if (std::fabs(den) < 1e-6)
        throw ValidationError("Helmholtz resonance denominator vanished");
    return amp * std::sin(la * x) * std::sin(lb * y) / den;
}

inline double dalembert_unbounded_value(const NodePtr& f, const NodePtr& g,
                                       double c, double x, double t,
                                       int intervals = 512) {
    const double lo = x - c * t;
    const double hi = x + c * t;
    const double integral = simpson([&](double s) { return eval_at_x(g, s); },
                                    lo, hi, intervals);
    return 0.5 * (eval_at_x(f, lo) + eval_at_x(f, hi)) + integral / (2.0 * c);
}

inline double dalembert_finite_value(double L, double c, double x, double t,
                                     int mf, int mg, double ampf, double ampg) {
    const double muf = mf * kPi / L;
    double v = ampf * std::cos(c * muf * t) * std::sin(muf * x);
    if (mg > 0 && std::fabs(ampg) > 0.0) {
        const double mug = mg * kPi / L;
        const double B = ampg / (c * mug);
        v += B * std::sin(c * mug * t) * std::sin(mug * x);
    }
    return v;
}

struct FourierSeriesData {
    double a0 = 0.0;
    std::vector<double> an;
    std::vector<double> bn;
};

inline FourierSeriesData compute_fourier_series(const NodePtr& f, double L,
                                                int terms, int intervals = 512) {
    FourierSeriesData out;
    auto fx = [&](double x) { return eval_at_x(f, x); };
    out.a0 = simpson(fx, -L, L, intervals) / L;
    out.an.resize(static_cast<size_t>(terms), 0.0);
    out.bn.resize(static_cast<size_t>(terms), 0.0);
    for (int k = 1; k <= terms; ++k) {
        const double w = k * kPi / L;
        out.an[static_cast<size_t>(k - 1)] =
            simpson([&](double x) { return fx(x) * std::cos(w * x); },
                    -L, L, intervals) / L;
        out.bn[static_cast<size_t>(k - 1)] =
            simpson([&](double x) { return fx(x) * std::sin(w * x); },
                    -L, L, intervals) / L;
    }
    return out;
}

inline double fourier_series_value(const FourierSeriesData& coeff, double L,
                                   int terms, double x) {
    double v = coeff.a0 / 2.0;
    for (int k = 1; k <= terms; ++k) {
        const double arg = k * kPi * x / L;
        v += coeff.an[static_cast<size_t>(k - 1)] * std::cos(arg) +
             coeff.bn[static_cast<size_t>(k - 1)] * std::sin(arg);
    }
    return v;
}

struct OrthSeriesData {
    std::vector<double> coefficients;
    std::vector<double> norms;
    double value = 0.0;
    double energy = 0.0;
};

inline double orth_phi(const std::string& family, double a, double b,
                       int n, double x) {
    const double L = b - a;
    if (family == "sine") return std::sin(n * kPi * (x - a) / L);
    if (family == "cosine")
        return n == 0 ? 1.0 : std::cos(n * kPi * (x - a) / L);
    const double xi = 2.0 * (x - a) / L - 1.0;
    return legendre_P(n, xi);
}

inline double orth_norm_sq(const std::string& family, double a, double b, int n) {
    const double L = b - a;
    if (family == "sine") return 0.5 * L;
    if (family == "cosine") return n == 0 ? L : 0.5 * L;
    return L / (2.0 * n + 1.0);
}

inline OrthSeriesData compute_orth_series(const std::string& family,
                                          const NodePtr& f, double a, double b,
                                          double x0, int N,
                                          int intervals = 512) {
    OrthSeriesData out;
    const int first = family == "sine" ? 1 : 0;
    auto fx = [&](double x) { return eval_at_x(f, x); };
    for (int n = first; n <= N; ++n) {
        const double norm2 = orth_norm_sq(family, a, b, n);
        const double integ = simpson([&](double x) {
            return fx(x) * orth_phi(family, a, b, n, x);
        }, a, b, intervals);
        const double c = integ / norm2;
        out.coefficients.push_back(c);
        out.norms.push_back(norm2);
        out.value += c * orth_phi(family, a, b, n, x0);
    }
    out.energy = simpson([&](double x) {
        const double v = fx(x);
        return v * v;
    }, a, b, intervals);
    return out;
}

// ---------------------------------------------------------------------------
// Independent local validation of expected structured fields.
} // namespace pde
