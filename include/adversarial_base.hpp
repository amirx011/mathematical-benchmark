// SPDX-License-Identifier: GPL-3.0-or-later
// Independent C++ oracles and canonical contract emission for the adversarial
// domain. Reference values are recomputed locally from mathematical recurrences,
// closed forms, quadrature, power-series arithmetic, and deterministic small
// matrix algebra; no external math engine is used as an oracle.
#pragma once

#include "framework.hpp"
#include "numerical_common.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace adversarial {

using json = nlohmann::json;
using harness::Outcome;
using harness::ValidationError;

constexpr double kPi = 3.141592653589793238462643383279502884;

inline std::string frac_string(int p, int q) {
    if (q < 0) {
        p = -p;
        q = -q;
    }
    const int g = std::gcd(std::abs(p), q);
    if (g > 1) {
        p /= g;
        q /= g;
    }
    if (q == 1) return std::to_string(p);
    return std::to_string(p) + "/" + std::to_string(q);
}

inline double pd(const json& p, const std::string& key, double fallback = 0.0) {
    if (!p.contains(key)) return fallback;
    if (p[key].is_number()) return p[key].get<double>();
    throw ValidationError("adversarial param '" + key + "' must be numeric");
}

inline int pi(const json& p, const std::string& key, int fallback = 0) {
    if (!p.contains(key)) return fallback;
    if (p[key].is_number()) return static_cast<int>(std::llround(p[key].get<double>()));
    throw ValidationError("adversarial param '" + key + "' must be numeric");
}

inline std::string ps(const json& p, const std::string& key,
                      const std::string& fallback = "") {
    if (!p.contains(key)) return fallback;
    if (p[key].is_string()) return p[key].get<std::string>();
    throw ValidationError("adversarial param '" + key + "' must be a string");
}

inline bool pb(const json& p, const std::string& key, bool fallback = false) {
    if (!p.contains(key)) return fallback;
    if (p[key].is_boolean()) return p[key].get<bool>();
    throw ValidationError("adversarial param '" + key + "' must be boolean");
}

inline std::vector<double> pvec(const json& p, const std::string& key) {
    if (!p.contains(key) || !p[key].is_array())
        throw ValidationError("adversarial param '" + key + "' must be an array");
    std::vector<double> out;
    for (const auto& v : p[key]) {
        if (!v.is_number())
            throw ValidationError("adversarial param '" + key + "' must contain numbers");
        out.push_back(v.get<double>());
    }
    return out;
}

inline std::vector<std::vector<double>> pmat(const json& p, const std::string& key) {
    if (!p.contains(key) || !p[key].is_array())
        throw ValidationError("adversarial param '" + key + "' must be a matrix");
    std::vector<std::vector<double>> out;
    for (const auto& row : p[key]) {
        if (!row.is_array())
            throw ValidationError("adversarial param '" + key + "' must be a matrix");
        std::vector<double> r;
        for (const auto& v : row) {
            if (!v.is_number())
                throw ValidationError("adversarial param '" + key + "' must be numeric matrix");
            r.push_back(v.get<double>());
        }
        out.push_back(std::move(r));
    }
    return out;
}

// ---------------------------------------------------------------------------
// Deterministic reference math
// ---------------------------------------------------------------------------

inline double legendre_rec(int n, double x) {
    if (n == 0) return 1.0;
    if (n == 1) return x;
    double p0 = 1.0, p1 = x;
    for (int k = 2; k <= n; ++k) {
        const double p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
        p0 = p1;
        p1 = p2;
    }
    return p1;
}

inline double chebyshev_t(int n, double x) {
    if (n == 0) return 1.0;
    if (n == 1) return x;
    double t0 = 1.0, t1 = x;
    for (int k = 2; k <= n; ++k) {
        const double t2 = 2.0 * x * t1 - t0;
        t0 = t1;
        t1 = t2;
    }
    return t1;
}

template <typename F>
inline double simpson(F f, double a, double b, int n) {
    if (n % 2) ++n;
    const double h = (b - a) / n;
    double s = f(a) + f(b);
    for (int i = 1; i < n; ++i)
        s += (i % 2 ? 4.0 : 2.0) * f(a + i * h);
    return s * h / 3.0;
}

inline double eval_at(const std::string& expr, double x) {
    using numerical::compile_expr;
    using numerical::eval_node;
    static thread_local std::string cached_expr;
    static thread_local numerical::NodePtr cached_node;
    if (cached_expr != expr || !cached_node) {
        cached_expr = expr;
        cached_node = compile_expr(expr);
    }
    return eval_node(cached_node, x);
}

inline double bessel_zero(int nu, int s) {
    if (s < 1) throw ValidationError("Bessel zero index must be positive");
    static thread_local std::map<std::pair<int, int>, double> cache;
    const auto key = std::make_pair(nu, s);
    const auto found_cached = cache.find(key);
    if (found_cached != cache.end()) return found_cached->second;
    auto f = [&](double x) { return std::cyl_bessel_j(static_cast<double>(nu), x); };
    const double xmin = 1e-5;
    double prev_x = xmin;
    double prev_f = f(prev_x);
    int found = 0;
    const double step = 0.02;
    for (double x = xmin + step; x <= 80.0; x += step) {
        const double fx = f(x);
        if (prev_f == 0.0 || prev_f * fx < 0.0) {
            double lo = prev_x, hi = x;
            double flo = prev_f;
            for (int it = 0; it < 90; ++it) {
                const double mid = 0.5 * (lo + hi);
                const double fm = f(mid);
                if (flo * fm <= 0.0)
                    hi = mid;
                else {
                    lo = mid;
                    flo = fm;
                }
            }
            ++found;
            if (found == s) {
                const double result = 0.5 * (lo + hi);
                cache[key] = result;
                return result;
            }
        }
        prev_x = x;
        prev_f = fx;
    }
    throw ValidationError("failed to bracket requested Bessel zero");
}

inline double bessel_series_value(const std::string& f, int nu, double L,
                                  double x0, int N) {
    double sum = 0.0;
    for (int k = 1; k <= N; ++k) {
        const double alpha = bessel_zero(nu, k);
        const double jnu1 = std::cyl_bessel_j(static_cast<double>(nu) + 1.0, alpha);
        auto integrand = [&](double x) {
            return x * eval_at(f, x) *
                   std::cyl_bessel_j(static_cast<double>(nu), alpha * x / L);
        };
        const double integral = simpson(integrand, 0.0, L, 1200);
        const double ck = 2.0 * integral / (L * L * jnu1 * jnu1);
        sum += ck * std::cyl_bessel_j(static_cast<double>(nu), alpha * x0 / L);
    }
    return sum;
}

inline double orthogonal_series_value(const std::string& family, const std::string& f,
                                      double a, double b, double x0, int N) {
    const double L = b - a;
    auto x_of = [&](double xi) { return 0.5 * (a + b) + 0.5 * L * xi; };
    auto xi_of = [&](double x) { return 2.0 * (x - a) / L - 1.0; };
    double sum = 0.0;
    if (family == "legendre") {
        for (int n = 0; n <= N; ++n) {
            auto integrand = [&](double xi) { return eval_at(f, x_of(xi)) * legendre_rec(n, xi); };
            const double integral = simpson(integrand, -1.0, 1.0, 1200);
            const double cn = 0.5 * (2.0 * n + 1.0) * integral;
            sum += cn * legendre_rec(n, xi_of(x0));
        }
    } else if (family == "chebyshev") {
        const int M = 800;
        for (int n = 0; n <= N; ++n) {
            double integral = 0.0;
            for (int k = 0; k < M; ++k) {
                const double th = (k + 0.5) * kPi / M;
                integral += eval_at(f, x_of(std::cos(th))) * std::cos(n * th);
            }
            integral *= kPi / M;
            const double cn = (n == 0 ? 1.0 : 2.0) * integral / kPi;
            sum += cn * chebyshev_t(n, xi_of(x0));
        }
    } else if (family == "sine") {
        for (int n = 1; n <= N; ++n) {
            auto integrand = [&](double x) {
                return eval_at(f, x) * std::sin(n * kPi * (x - a) / L);
            };
            const double integral = simpson(integrand, a, b, 1200);
            const double cn = 2.0 * integral / L;
            sum += cn * std::sin(n * kPi * (x0 - a) / L);
        }
    } else if (family == "cosine") {
        for (int n = 0; n <= N; ++n) {
            auto integrand = [&](double x) {
                const double ph = (n == 0) ? 1.0 : std::cos(n * kPi * (x - a) / L);
                return eval_at(f, x) * ph;
            };
            const double integral = simpson(integrand, a, b, 1200);
            const double cn = (n == 0 ? 1.0 : 2.0) * integral / L;
            sum += cn * ((n == 0) ? 1.0 : std::cos(n * kPi * (x0 - a) / L));
        }
    } else {
        throw ValidationError("unknown orthogonal series family: " + family);
    }
    return sum;
}

inline double gaussian_integral(double a, double b) {
    return std::sqrt(kPi) / (2.0 * std::sqrt(a)) * std::erf(std::sqrt(a) * b);
}

// ---------------------------------------------------------------------------
// Truncated power-series arithmetic for independent Taylor oracle checks
// ---------------------------------------------------------------------------
struct PowerSeries {
    std::vector<double> c;
    PowerSeries() = default;
    explicit PowerSeries(int order) : c(static_cast<size_t>(order + 1), 0.0) {}
};

inline int ps_order(const PowerSeries& a) { return static_cast<int>(a.c.size()) - 1; }

inline PowerSeries ps_add(const PowerSeries& a, const PowerSeries& b, double sign = 1.0) {
    PowerSeries r(ps_order(a));
    for (size_t i = 0; i < r.c.size(); ++i) r.c[i] = a.c[i] + sign * b.c[i];
    return r;
}

inline PowerSeries ps_mul(const PowerSeries& a, const PowerSeries& b) {
    const int n = ps_order(a);
    PowerSeries r(n);
    for (int i = 0; i <= n; ++i)
        for (int j = 0; i + j <= n; ++j) r.c[i + j] += a.c[i] * b.c[j];
    return r;
}

inline PowerSeries ps_div(const PowerSeries& a, const PowerSeries& b) {
    const int n = ps_order(a);
    if (std::fabs(b.c[0]) < 1e-15) throw ValidationError("power-series division by zero");
    PowerSeries r(n);
    r.c[0] = a.c[0] / b.c[0];
    for (int m = 1; m <= n; ++m) {
        double s = a.c[m];
        for (int k = 1; k <= m; ++k) s -= b.c[k] * r.c[m - k];
        r.c[m] = s / b.c[0];
    }
    return r;
}

inline PowerSeries ps_deriv(const PowerSeries& a) {
    const int n = ps_order(a);
    PowerSeries r(n);
    for (int k = 0; k < n; ++k) r.c[k] = (k + 1) * a.c[k + 1];
    return r;
}

inline PowerSeries ps_exp(const PowerSeries& f) {
    const int n = ps_order(f);
    PowerSeries h(n);
    h.c[0] = std::exp(f.c[0]);
    PowerSeries g = f;
    g.c[0] = 0.0;
    PowerSeries gp = ps_deriv(g);
    for (int m = 0; m < n; ++m) {
        double s = 0.0;
        for (int k = 0; k <= m; ++k) s += gp.c[k] * h.c[m - k];
        h.c[m + 1] = s / (m + 1);
    }
    return h;
}

inline PowerSeries ps_log(const PowerSeries& f) {
    const int n = ps_order(f);
    if (std::fabs(f.c[0]) < 1e-15) throw ValidationError("power-series log of zero");
    PowerSeries one(n);
    one.c[0] = 1.0;
    PowerSeries q = ps_mul(ps_deriv(f), ps_div(one, f));
    PowerSeries h(n);
    h.c[0] = std::log(f.c[0]);
    for (int m = 0; m < n; ++m) h.c[m + 1] = q.c[m] / (m + 1);
    return h;
}

inline std::pair<PowerSeries, PowerSeries> ps_sin_cos(const PowerSeries& f) {
    const int n = ps_order(f);
    PowerSeries s(n), c(n);
    s.c[0] = std::sin(f.c[0]);
    c.c[0] = std::cos(f.c[0]);
    PowerSeries fp = ps_deriv(f);
    for (int m = 0; m < n; ++m) {
        double ds = 0.0, dc = 0.0;
        for (int k = 0; k <= m; ++k) {
            ds += fp.c[k] * c.c[m - k];
            dc += fp.c[k] * s.c[m - k];
        }
        s.c[m + 1] = ds / (m + 1);
        c.c[m + 1] = -dc / (m + 1);
    }
    return {s, c};
}

inline PowerSeries ps_pow(const PowerSeries& a, const PowerSeries& b) {
    const int n = ps_order(a);
    bool const_exp = true;
    for (int k = 1; k <= n; ++k)
        if (std::fabs(b.c[k]) > 1e-13) const_exp = false;
    if (const_exp) {
        const double e = b.c[0];
        const double er = std::round(e);
        if (std::fabs(e - er) < 1e-12 && er >= 0 && er < 100.0) {
            PowerSeries r(n);
            r.c[0] = 1.0;
            int power = static_cast<int>(er);
            PowerSeries base = a;
            while (power > 0) {
                if (power & 1) r = ps_mul(r, base);
                power >>= 1;
                if (power) base = ps_mul(base, base);
            }
            return r;
        }
        if (std::fabs(e - er) < 1e-12 && er < 0 && er > -100.0) {
            PowerSeries one(n);
            one.c[0] = 1.0;
            PowerSeries r(n);
            r.c[0] = 1.0;
            int power = static_cast<int>(-er);
            PowerSeries base = a;
            while (power > 0) {
                if (power & 1) r = ps_mul(r, base);
                power >>= 1;
                if (power) base = ps_mul(base, base);
            }
            return ps_div(one, r);
        }
    }
    return ps_exp(ps_mul(b, ps_log(a)));
}

inline PowerSeries ps_eval_node(const numerical::NodePtr& node, int order) {
    using K = numerical::ExprNode::Kind;
    if (!node) throw ValidationError("null expression node in series evaluator");
    switch (node->kind) {
        case K::Number: {
            PowerSeries r(order);
            r.c[0] = node->number;
            return r;
        }
        case K::Var: {
            PowerSeries r(order);
            if (order >= 1) r.c[1] = 1.0;
            return r;
        }
        case K::Add: return ps_add(ps_eval_node(node->a, order), ps_eval_node(node->b, order));
        case K::Sub: return ps_add(ps_eval_node(node->a, order), ps_eval_node(node->b, order), -1.0);
        case K::Mul: return ps_mul(ps_eval_node(node->a, order), ps_eval_node(node->b, order));
        case K::Div: return ps_div(ps_eval_node(node->a, order), ps_eval_node(node->b, order));
        case K::Pow: return ps_pow(ps_eval_node(node->a, order), ps_eval_node(node->b, order));
        case K::Neg: {
            PowerSeries a = ps_eval_node(node->a, order);
            for (double& v : a.c) v = -v;
            return a;
        }
        case K::Func: {
            const PowerSeries a = ps_eval_node(node->a, order);
            if (node->func == "exp") return ps_exp(a);
            if (node->func == "log" || node->func == "ln") return ps_log(a);
            if (node->func == "sin") return ps_sin_cos(a).first;
            if (node->func == "cos") return ps_sin_cos(a).second;
            if (node->func == "sqrt") {
                PowerSeries two(order);
                two.c[0] = 2.0;
                return ps_exp(ps_div(ps_log(a), two));
            }
            if (node->func == "sinh") {
                PowerSeries neg = a;
                for (double& v : neg.c) v = -v;
                const PowerSeries ep = ps_exp(a), em = ps_exp(neg);
                PowerSeries r(order);
                for (size_t i = 0; i < r.c.size(); ++i) r.c[i] = 0.5 * (ep.c[i] - em.c[i]);
                return r;
            }
            if (node->func == "cosh") {
                PowerSeries neg = a;
                for (double& v : neg.c) v = -v;
                const PowerSeries ep = ps_exp(a), em = ps_exp(neg);
                PowerSeries r(order);
                for (size_t i = 0; i < r.c.size(); ++i) r.c[i] = 0.5 * (ep.c[i] + em.c[i]);
                return r;
            }
            if (node->func == "pow")
                return ps_pow(a, ps_eval_node(node->b, order));
            throw ValidationError("unsupported series function '" + node->func + "'");
        }
    }
    throw ValidationError("invalid series expression node");
}

inline std::vector<double> taylor_coefficients(const std::string& expr, int order) {
    if (order < 0) throw ValidationError("negative Taylor order");
    const numerical::NodePtr node = numerical::compile_expr(expr);
    return ps_eval_node(node, order).c;
}

// ---------------------------------------------------------------------------
// Special-function coverage values (gamma, beta, zeta, polynomials, hypergeom)
// ---------------------------------------------------------------------------
inline std::vector<double> poly_hermite(int n) {
    if (n < 0) throw ValidationError("negative Hermite degree");
    std::vector<double> h0{1.0};
    if (n == 0) return h0;
    std::vector<double> h1{0.0, 2.0};
    if (n == 1) return h1;
    for (int k = 2; k <= n; ++k) {
        std::vector<double> h2(static_cast<size_t>(k + 1), 0.0);
        for (size_t i = 0; i < h1.size(); ++i) h2[i + 1] += 2.0 * h1[i];
        for (size_t i = 0; i < h0.size(); ++i) h2[i] -= 2.0 * (k - 1) * h0[i];
        h0 = h1;
        h1 = h2;
    }
    return h1;
}

inline std::vector<double> poly_laguerre(int n) {
    if (n < 0) throw ValidationError("negative Laguerre degree");
    std::vector<double> l0{1.0};
    if (n == 0) return l0;
    std::vector<double> l1{1.0, -1.0};
    if (n == 1) return l1;
    for (int k = 2; k <= n; ++k) {
        std::vector<double> l2(static_cast<size_t>(k + 1), 0.0);
        for (size_t i = 0; i < l1.size(); ++i) {
            l2[i] += (2.0 * k - 1.0) * l1[i];
            l2[i + 1] -= l1[i];
        }
        for (size_t i = 0; i < l0.size(); ++i) l2[i] -= (k - 1.0) * l0[i];
        for (double& v : l2) v /= k;
        l0 = l1;
        l1 = l2;
    }
    return l1;
}

inline std::vector<double> poly_chebyshev_t(int n) {
    if (n < 0) throw ValidationError("negative Chebyshev degree");
    std::vector<double> t0{1.0};
    if (n == 0) return t0;
    std::vector<double> t1{0.0, 1.0};
    if (n == 1) return t1;
    for (int k = 2; k <= n; ++k) {
        std::vector<double> t2(static_cast<size_t>(k + 1), 0.0);
        for (size_t i = 0; i < t1.size(); ++i) t2[i + 1] += 2.0 * t1[i];
        for (size_t i = 0; i < t0.size(); ++i) t2[i] -= t0[i];
        t0 = t1;
        t1 = t2;
    }
    return t1;
}

inline double eval_poly_asc(const std::vector<double>& c, double x) {
    double v = 0.0;
    for (size_t i = c.size(); i-- > 0;) v = v * x + c[i];
    return v;
}

inline double hypergeometric_value(const std::string& family,
                                   const std::vector<double>& p) {
    if (family == "hypergeometric_2f1") {
        if (p.size() != 4) throw ValidationError("2F1 requires four parameters");
        const double a = p[0], b = p[1], c = p[2], z = p[3];
        if (std::fabs(c - std::round(c)) < 1e-12 && c <= 0) return 0.0;
        double sum = 0.0, term = 1.0;
        for (int k = 0; k < 20000; ++k) {
            if (k > 0)
                term *= (a + k - 1.0) * (b + k - 1.0) / ((c + k - 1.0) * k) * z;
            sum += term;
            if (std::fabs(term) < 1e-16 * (1.0 + std::fabs(sum))) break;
        }
        return sum;
    }
    if (family == "hypergeometric_1f1") {
        if (p.size() != 3) throw ValidationError("1F1 requires three parameters");
        const double a = p[0], c = p[1], z = p[2];
        double sum = 0.0, term = 1.0;
        for (int k = 0; k < 20000; ++k) {
            if (k > 0) term *= (a + k - 1.0) / (c + k - 1.0) / k * z;
            sum += term;
            if (std::fabs(term) < 1e-16 * (1.0 + std::fabs(sum))) break;
        }
        return sum;
    }
    if (family == "hypergeometric_0f1") {
        if (p.size() != 2) throw ValidationError("0F1 requires two parameters");
        const double c = p[0], z = p[1];
        double sum = 0.0, term = 1.0;
        for (int k = 0; k < 20000; ++k) {
            if (k > 0) term *= z / (c + k - 1.0) / k;
            sum += term;
            if (std::fabs(term) < 1e-16 * (1.0 + std::fabs(sum))) break;
        }
        return sum;
    }
    throw ValidationError("unknown hypergeometric family: " + family);
}

inline double specfun_gap_value(const json& params) {
    const std::string family = ps(params, "family");
    if (family == "gamma") {
        const auto p = pvec(params, "parameters");
        if (p.size() != 1) throw ValidationError("gamma requires one argument");
        return std::tgamma(p[0]);
    }
    if (family == "beta") {
        const auto p = pvec(params, "parameters");
        if (p.size() != 2) throw ValidationError("beta requires two arguments");
        return std::tgamma(p[0]) * std::tgamma(p[1]) / std::tgamma(p[0] + p[1]);
    }
    if (family == "zeta") {
        const auto p = pvec(params, "parameters");
        if (p.size() != 1) throw ValidationError("zeta requires one argument");
        return std::riemann_zeta(p[0]);
    }
    if (family == "hypergeometric_2f1" || family == "hypergeometric_1f1" ||
        family == "hypergeometric_0f1") {
        return hypergeometric_value(family, pvec(params, "parameters"));
    }
    throw ValidationError("unknown special-gap family: " + family);
}

inline std::vector<double> polynomial_coefficients(const std::string& family, int n) {
    if (family == "hermite") return poly_hermite(n);
    if (family == "laguerre") return poly_laguerre(n);
    if (family == "chebyshev") return poly_chebyshev_t(n);
    throw ValidationError("unknown polynomial family: " + family);
}

} // namespace adversarial
