// SPDX-License-Identifier: GPL-3.0-or-later
// Complex/real expression parsing and evaluation helpers (split from deps).
#pragma once

#include "complex_analysis_base.hpp"

namespace cpx {
// ---------------------------------------------------------------------------
// Real two-variable expression parser with second-order forward AD.
// ---------------------------------------------------------------------------
enum class ROp { Const, Var, Add, Sub, Mul, Div, Pow, Neg, Func };

struct RNode {
    ROp op = ROp::Const;
    double c = 0.0;
    int var = 0; // 0 = x, 1 = y
    std::string fn;
    std::shared_ptr<RNode> a;
    std::shared_ptr<RNode> b;
};

using RNodePtr = std::shared_ptr<RNode>;

inline RNodePtr r_const(double v) {
    auto n = std::make_shared<RNode>();
    n->op = ROp::Const;
    n->c = v;
    return n;
}
inline RNodePtr r_var(int v) {
    auto n = std::make_shared<RNode>();
    n->op = ROp::Var;
    n->var = v;
    return n;
}
inline RNodePtr r_unary(ROp op, RNodePtr a, std::string fn = "") {
    auto n = std::make_shared<RNode>();
    n->op = op;
    n->a = std::move(a);
    n->fn = std::move(fn);
    return n;
}
inline RNodePtr r_binary(ROp op, RNodePtr a, RNodePtr b) {
    auto n = std::make_shared<RNode>();
    n->op = op;
    n->a = std::move(a);
    n->b = std::move(b);
    return n;
}

class RParser {
public:
    explicit RParser(const std::string& text) : s_(text) {}

    RNodePtr parse() {
        RNodePtr n = parse_expr();
        skip();
        if (pos_ != s_.size())
            throw ValidationError("unexpected token in real expression: " + s_.substr(pos_));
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
    RNodePtr parse_expr() {
        RNodePtr n = parse_term();
        for (;;) {
            if (take('+')) n = r_binary(ROp::Add, n, parse_term());
            else if (take('-')) n = r_binary(ROp::Sub, n, parse_term());
            else return n;
        }
    }
    RNodePtr parse_term() {
        RNodePtr n = parse_unary();
        for (;;) {
            if (take('*')) n = r_binary(ROp::Mul, n, parse_unary());
            else if (take('/')) n = r_binary(ROp::Div, n, parse_unary());
            else return n;
        }
    }
    RNodePtr parse_unary() {
        if (take('+')) return parse_unary();
        if (take('-')) return r_unary(ROp::Neg, parse_unary());
        return parse_power();
    }
    RNodePtr parse_power() {
        RNodePtr base = parse_primary();
        if (take('^')) return r_binary(ROp::Pow, base, parse_unary());
        return base;
    }
    RNodePtr parse_primary() {
        skip();
        if (pos_ >= s_.size()) throw ValidationError("unexpected end of real expression");
        if (take('(')) {
            RNodePtr n = parse_expr();
            if (!take(')')) throw ValidationError("missing ')' in real expression");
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
            return r_const(std::stod(s_.substr(start, pos_ - start)));
        }
        if (std::isalpha(static_cast<unsigned char>(ch)) || ch == '_') {
            std::string id = ident();
            if (take('(')) {
                RNodePtr arg = parse_expr();
                if (!take(')')) throw ValidationError("missing ')' after real function argument");
                return r_unary(ROp::Func, arg, id);
            }
            if (id == "x") return r_var(0);
            if (id == "y") return r_var(1);
            if (id == "pi") return r_const(kPi);
            throw ValidationError("unknown identifier in real expression: " + id);
        }
        throw ValidationError("unexpected character in real expression: " +
                              std::string(1, ch));
    }
};

struct Jet {
    double v = 0.0;
    double dx = 0.0, dy = 0.0;
    double dxx = 0.0, dxy = 0.0, dyy = 0.0;
};

inline Jet rconst(double v) {
    Jet j;
    j.v = v;
    return j;
}
inline Jet radd(const Jet& a, const Jet& b) {
    return {a.v + b.v, a.dx + b.dx, a.dy + b.dy,
            a.dxx + b.dxx, a.dxy + b.dxy, a.dyy + b.dyy};
}
inline Jet rsub(const Jet& a, const Jet& b) {
    return {a.v - b.v, a.dx - b.dx, a.dy - b.dy,
            a.dxx - b.dxx, a.dxy - b.dxy, a.dyy - b.dyy};
}
inline Jet rmul(const Jet& a, const Jet& b) {
    Jet r;
    r.v = a.v * b.v;
    r.dx = a.dx * b.v + a.v * b.dx;
    r.dy = a.dy * b.v + a.v * b.dy;
    r.dxx = a.dxx * b.v + 2.0 * a.dx * b.dx + a.v * b.dxx;
    r.dxy = a.dxy * b.v + a.dx * b.dy + a.dy * b.dx + a.v * b.dxy;
    r.dyy = a.dyy * b.v + 2.0 * a.dy * b.dy + a.v * b.dyy;
    return r;
}
inline Jet rcompose(const Jet& a, double f0, double f1, double f2) {
    Jet r;
    r.v = f0;
    r.dx = f1 * a.dx;
    r.dy = f1 * a.dy;
    r.dxx = f2 * a.dx * a.dx + f1 * a.dxx;
    r.dxy = f2 * a.dx * a.dy + f1 * a.dxy;
    r.dyy = f2 * a.dy * a.dy + f1 * a.dyy;
    return r;
}
inline Jet rinv(const Jet& a) {
    if (std::abs(a.v) < 1e-300) throw ValidationError("division by zero in real expression");
    return rcompose(a, 1.0 / a.v, -1.0 / (a.v * a.v), 2.0 / (a.v * a.v * a.v));
}
inline Jet rdiv(const Jet& a, const Jet& b) { return rmul(a, rinv(b)); }
inline Jet rpow_int(Jet base, long long n) {
    if (n == 0) return rconst(1.0);
    bool neg = n < 0;
    unsigned long long m = static_cast<unsigned long long>(neg ? -n : n);
    Jet result = rconst(1.0);
    while (m > 0) {
        if (m & 1ULL) result = rmul(result, base);
        base = rmul(base, base);
        m >>= 1ULL;
    }
    return neg ? rinv(result) : result;
}
inline Jet rpow(const Jet& a, const Jet& b) {
    if (std::fabs(b.dx) < 1e-15 && std::fabs(b.dy) < 1e-15 &&
        std::fabs(b.dxx) < 1e-15 && std::fabs(b.dxy) < 1e-15 &&
        std::fabs(b.dyy) < 1e-15 &&
        std::fabs(b.v - std::round(b.v)) < 1e-12) {
        return rpow_int(a, static_cast<long long>(std::llround(b.v)));
    }
    if (a.v <= 0.0)
        throw ValidationError("non-integer real power requires positive base");
    Jet l = rcompose(a, std::log(a.v), 1.0 / a.v, -1.0 / (a.v * a.v));
    Jet e = rmul(b, l);
    double ev = std::exp(e.v);
    return rcompose(e, ev, ev, ev);
}
inline Jet rfunc(const std::string& fn, const Jet& a) {
    if (fn == "exp") {
        double v = std::exp(a.v);
        return rcompose(a, v, v, v);
    }
    if (fn == "sin") {
        double s = std::sin(a.v), c = std::cos(a.v);
        return rcompose(a, s, c, -s);
    }
    if (fn == "cos") {
        double s = std::sin(a.v), c = std::cos(a.v);
        return rcompose(a, c, -s, -c);
    }
    if (fn == "sinh") {
        double s = std::sinh(a.v), c = std::cosh(a.v);
        return rcompose(a, s, c, s);
    }
    if (fn == "cosh") {
        double s = std::sinh(a.v), c = std::cosh(a.v);
        return rcompose(a, c, s, c);
    }
    if (fn == "tan") {
        double c = std::cos(a.v);
        if (std::abs(c) < 1e-14) throw ValidationError("tan singular in real expression");
        double t = std::tan(a.v);
        double sec2 = 1.0 / (c * c);
        double f2 = 2.0 * t * sec2;
        return rcompose(a, t, sec2, f2);
    }
    if (fn == "tanh") {
        double c = std::cosh(a.v);
        if (std::abs(c) < 1e-14) throw ValidationError("tanh singular in real expression");
        double t = std::tanh(a.v);
        double sech2 = 1.0 / (c * c);
        double f2 = -2.0 * t * sech2;
        return rcompose(a, t, sech2, f2);
    }
    if (fn == "ln" || fn == "log") {
        if (a.v <= 0.0) throw ValidationError("log of non-positive value in real expression");
        return rcompose(a, std::log(a.v), 1.0 / a.v, -1.0 / (a.v * a.v));
    }
    if (fn == "sqrt") {
        if (a.v <= 0.0) throw ValidationError("sqrt of non-positive value in real expression");
        double s = std::sqrt(a.v);
        return rcompose(a, s, 1.0 / (2.0 * s), -1.0 / (4.0 * a.v * s));
    }
    throw ValidationError("unknown function in real expression: " + fn);
}

inline Jet eval_rnode(const RNodePtr& n, double x, double y) {
    if (!n) throw ValidationError("empty real expression node");
    switch (n->op) {
        case ROp::Const: return rconst(n->c);
        case ROp::Var: {
            Jet j;
            if (n->var == 0) { j.v = x; j.dx = 1.0; }
            else { j.v = y; j.dy = 1.0; }
            return j;
        }
        case ROp::Neg: {
            Jet a = eval_rnode(n->a, x, y);
            return {-a.v, -a.dx, -a.dy, -a.dxx, -a.dxy, -a.dyy};
        }
        case ROp::Add: return radd(eval_rnode(n->a, x, y), eval_rnode(n->b, x, y));
        case ROp::Sub: return rsub(eval_rnode(n->a, x, y), eval_rnode(n->b, x, y));
        case ROp::Mul: return rmul(eval_rnode(n->a, x, y), eval_rnode(n->b, x, y));
        case ROp::Div: return rdiv(eval_rnode(n->a, x, y), eval_rnode(n->b, x, y));
        case ROp::Pow: return rpow(eval_rnode(n->a, x, y), eval_rnode(n->b, x, y));
        case ROp::Func: return rfunc(n->fn, eval_rnode(n->a, x, y));
    }
    throw ValidationError("invalid real expression node");
}

// ---------------------------------------------------------------------------
// Polynomial root iteration (Durand-Kerner) and polynomial helpers.
// ---------------------------------------------------------------------------
inline cd eval_poly_asc(const std::vector<cd>& coeffs, cd z) {
    cd r(0.0, 0.0);
    for (size_t i = coeffs.size(); i-- > 0;) r = r * z + coeffs[i];
    return r;
}

inline std::vector<cd> poly_roots(std::vector<cd> coeffs) {
    while (coeffs.size() > 1 && std::abs(coeffs.back()) < 1e-13) coeffs.pop_back();
    if (coeffs.size() <= 1) return {};
    size_t n = coeffs.size() - 1;
    cd lead = coeffs.back();
    std::vector<cd> monic(coeffs.size());
    for (size_t i = 0; i < coeffs.size(); ++i) monic[i] = coeffs[i] / lead;
    double radius = 1.0;
    for (size_t i = 0; i < n; ++i)
        radius = std::max(radius, std::pow(std::abs(monic[i]), 1.0 / static_cast<double>(n - i)) + 0.5);
    radius = std::min(radius, 25.0);
    std::vector<cd> roots(n);
    for (size_t k = 0; k < n; ++k) {
        double t = 2.0 * kPi * static_cast<double>(k) / static_cast<double>(n) + 0.37;
        roots[k] = radius * cd(std::cos(t), std::sin(t));
    }
    for (int iter = 0; iter < 2000; ++iter) {
        double max_delta = 0.0;
        std::vector<cd> next = roots;
        for (size_t i = 0; i < n; ++i) {
            cd p = eval_poly_asc(monic, roots[i]);
            cd denom(1.0, 0.0);
            for (size_t j = 0; j < n; ++j)
                if (j != i) denom *= (roots[i] - roots[j]);
            if (std::abs(denom) < 1e-28) continue;
            cd delta = p / denom;
            next[i] = roots[i] - delta;
            max_delta = std::max(max_delta, std::abs(delta));
        }
        roots.swap(next);
        if (max_delta < 1e-14) break;
    }
    return roots;
}

inline int polynomial_winding_count(const std::vector<cd>& coeffs, double R, int samples = 2048) {
    cd prev = eval_poly_asc(coeffs, cd(R, 0.0));
    if (std::abs(prev) < 1e-12)
        throw ValidationError("polynomial zero on argument-principle contour");
    double total = 0.0;
    for (int k = 1; k <= samples; ++k) {
        double t = 2.0 * kPi * static_cast<double>(k) / static_cast<double>(samples);
        cd z(R * std::cos(t), R * std::sin(t));
        cd cur = eval_poly_asc(coeffs, z);
        if (std::abs(cur) < 1e-12)
            throw ValidationError("polynomial zero on argument-principle contour");
        total += std::arg(cur / prev);
        prev = cur;
    }
    return static_cast<int>(std::llround(total / (2.0 * kPi)));
}

// ---------------------------------------------------------------------------
// Closed-form Laurent coefficient tables for the supported source functions.
// ---------------------------------------------------------------------------
inline bool laurent_coeff(const std::string& f, int k, cd& out) {
    if (f == "1/(z*(1-z))") {
        out = (k >= -1) ? cd(1.0, 0.0) : cd(0.0, 0.0);
        return true;
    }
    if (f == "exp(z)/z^3") {
        out = (k >= -3) ? cd(1.0 / factorial_ll(k + 3), 0.0) : cd(0.0, 0.0);
        return true;
    }
    if (f == "sin(z)/z^4") {
        if (k < -3 || (k % 2) == 0) { out = cd(0.0, 0.0); return true; }
        long long m = (static_cast<long long>(k) + 3) / 2;
        double sign = (m % 2 == 0) ? 1.0 : -1.0;
        out = cd(sign / factorial_ll(static_cast<long long>(k) + 4), 0.0);
        return true;
    }
    if (f == "1/(z^2*(z-1))") {
        out = (k >= -2) ? cd(-1.0, 0.0) : cd(0.0, 0.0);
        return true;
    }
    if (f == "cos(z)/z^2") {
        if (k < -2 || (k % 2) != 0) { out = cd(0.0, 0.0); return true; }
        long long m = (static_cast<long long>(k) + 2) / 2;
        double sign = (m % 2 == 0) ? 1.0 : -1.0;
        out = cd(sign / factorial_ll(static_cast<long long>(k) + 2), 0.0);
        return true;
    }
    if (f == "(z+1)/(z^2*(z-2))") {
        if (k == -2) out = cd(-0.5, 0.0);
        else if (k == -1) out = cd(-0.75, 0.0);
        else if (k >= 0) out = cd(-3.0 / std::pow(2.0, static_cast<double>(k + 3)), 0.0);
        else out = cd(0.0, 0.0);
        return true;
    }
    if (f == "1/(z*sin(z))") {
        if (k < -2 || (k % 2) != 0) { out = cd(0.0, 0.0); return true; }
        long long m = (static_cast<long long>(k) + 2) / 2;
        std::vector<double> a(static_cast<size_t>(m) + 1, 0.0);
        std::vector<double> b(static_cast<size_t>(m) + 1, 0.0);
        for (long long j = 0; j <= m; ++j) {
            double sign = (j % 2 == 0) ? 1.0 : -1.0;
            a[static_cast<size_t>(j)] = sign / factorial_ll(2 * j + 1);
        }
        b[0] = 1.0;
        for (long long j = 1; j <= m; ++j) {
            double sum = 0.0;
            for (long long t = 1; t <= j; ++t)
                sum += a[static_cast<size_t>(t)] * b[static_cast<size_t>(j - t)];
            b[static_cast<size_t>(j)] = -sum;
        }
        out = cd(b[static_cast<size_t>(m)], 0.0);
        return true;
    }
    if (f == "exp(1/z)") {
        out = (k <= 0) ? cd(1.0 / factorial_ll(-static_cast<long long>(k)), 0.0)
                       : cd(0.0, 0.0);
        return true;
    }
    if (f == "1/(z^2+1)") {
        if (k < 0 || (k % 2) != 0) out = cd(0.0, 0.0);
        else {
            long long m = k / 2;
            out = cd((m % 2 == 0) ? 1.0 : -1.0, 0.0);
        }
        return true;
    }
    if (f == "z^3/(z-1)^2") {
        out = (k >= 3) ? cd(static_cast<double>(k - 2), 0.0) : cd(0.0, 0.0);
        return true;
    }
    return false;
}

inline std::vector<cd> laurent_coefficients(const std::string& f, int min_power, int max_power) {
    if (max_power < min_power)
        throw ValidationError("laurent: max_power is smaller than min_power");
    std::vector<cd> out;
    out.reserve(static_cast<size_t>(max_power - min_power + 1));
    for (int k = min_power; k <= max_power; ++k) {
        cd c;
        if (!laurent_coeff(f, k, c))
            throw ValidationError("laurent: unsupported function " + f);
        out.push_back(c);
    }
    return out;
}

// ---------------------------------------------------------------------------
// Conformal-map derivative table via the generic complex parser.
// ---------------------------------------------------------------------------
inline cd mobius_eval(cd a, cd b, cd c, cd d, cd z) {
    cd den = c * z + d;
    if (std::abs(den) < 1e-12) throw ValidationError("mobius denominator vanished");
    return (a * z + b) / den;
}

inline cd cross_ratio(const std::vector<cd>& z) {
    if (z.size() != 4) throw ValidationError("cross ratio requires four points");
    cd den = (z[0] - z[3]) * (z[1] - z[2]);
    if (std::abs(den) < 1e-14) throw ValidationError("cross ratio denominator vanished");
    return ((z[0] - z[2]) * (z[1] - z[3])) / den;
}

inline std::vector<cd> mobius_fixed_points(cd a, cd b, cd c, cd d) {
    std::vector<cd> out;
    if (std::abs(c) < 1e-12) {
        if (std::abs(d - a) > 1e-12) {
            out.push_back(b / (d - a));
        }
        return out;
    }
    // c z^2 + (d - a) z - b = 0
    cd B = d - a;
    cd C = -b;
    cd disc = principal_sqrt(B * B - cd(4.0, 0.0) * c * C);
    out.push_back((-B + disc) / (2.0 * c));
    out.push_back((-B - disc) / (2.0 * c));
    return out;
}

// ---------------------------------------------------------------------------
// Numerical contour helpers for independent validation.
// ---------------------------------------------------------------------------
inline cd contour_integral_circle(const std::string& f, cd center, double radius,
                                  int samples = 256) {
    CNodePtr ast = CParser(f).parse();
    cd sum(0.0, 0.0);
    for (int k = 0; k < samples; ++k) {
        double t = 2.0 * kPi * static_cast<double>(k) / static_cast<double>(samples);
        cd z = center + radius * cd(std::cos(t), std::sin(t));
        cd dz = cd(0.0, radius) * cd(std::cos(t), std::sin(t));
        cd fv = eval_cnode_dual(ast, z).v;
        sum += fv * dz;
    }
    return sum * (2.0 * kPi / static_cast<double>(samples)) / (2.0 * kPi * cd(0.0, 1.0));
}

inline cd cauchy_integral_quadrature(const std::string& f, cd center, double radius,
                                     int samples = 256) {
    CNodePtr ast = CParser(f).parse();
    cd sum(0.0, 0.0);
    for (int k = 0; k < samples; ++k) {
        double t = 2.0 * kPi * static_cast<double>(k) / static_cast<double>(samples);
        cd z = center + radius * cd(std::cos(t), std::sin(t));
        cd dz = cd(0.0, radius) * cd(std::cos(t), std::sin(t));
        cd fv = eval_cnode_dual(ast, z).v;
        sum += (fv / (z - center)) * dz;
    }
    return sum * (2.0 * kPi / static_cast<double>(samples));
}

inline int winding_quadrature(double a, int b, cd z0, int samples = 1024) {
    cd sum(0.0, 0.0);
    for (int k = 0; k < samples; ++k) {
        double t = 2.0 * kPi * (static_cast<double>(k) + 0.5) / static_cast<double>(samples);
        cd z = a * cd(std::cos(static_cast<double>(b) * t), std::sin(static_cast<double>(b) * t));
        cd dz = cd(0.0, static_cast<double>(b)) * z;
        cd den = z - z0;
        if (std::abs(den) < 1e-12)
            throw ValidationError("winding curve passes through base point");
        sum += dz / den;
    }
    cd integral = sum * (2.0 * kPi / static_cast<double>(samples));
    return static_cast<int>(std::llround(integral.imag() / (2.0 * kPi)));
}

// Harmonic-conjugate value from the exact 1-form
// dv = -u_y dx + u_x dy along the straight segment from the origin,
// normalized by v(0,0) = 0, using composite Simpson quadrature.
inline double harmonic_conjugate_at(const RNodePtr& ua, double x0, double y0) {
    const int panels = 128;
    auto integrand = [&](double t) {
        double x = t * x0, y = t * y0;
        Jet j = eval_rnode(ua, x, y);
        return (-j.dy) * x0 + j.dx * y0;
    };
    double h = 1.0 / static_cast<double>(panels);
    double integral = integrand(0.0) + integrand(1.0);
    for (int k = 1; k < panels; ++k)
        integral += ((k % 2 == 0) ? 2.0 : 4.0) * integrand(static_cast<double>(k) * h);
    return integral * (h / 3.0);
}

} // namespace cpx
