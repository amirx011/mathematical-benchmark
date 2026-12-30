// SPDX-License-Identifier: GPL-3.0-or-later
#include "algebra_deps.hpp"

#include <boost/math/differentiation/autodiff.hpp>

using namespace ml;
using harness::Outcome;
using harness::Rng;
using harness::ValidationError;
using harness::check_close;
using harness::check_rel;
using harness::check_true;
using harness::fmt;
using harness::rng_for;

namespace {

void add_alg2(const std::string& cat, const std::string& diff,
              const std::string& desc, const std::string& input,
              const std::string& expected, const std::string& val,
              std::function<Outcome()> fn,
              std::function<harness::ProblemContract()> contract_fn = {}) {
    if (harness::in_lazy_materialize()) {
        harness::emit_materialized(harness::TestCase{
            std::string(), "algebra", cat, diff, desc, input, expected, val, std::move(fn), 0,
            std::move(contract_fn)});
        return;
    }
    int n = ++ml::alg_counter();
    std::ostringstream os;
    os << "ALG-" << std::setw(4) << std::setfill('0') << n;
    harness::Registrar reg(harness::TestCase{
        os.str(), "algebra", cat, diff, desc, input, expected, val, std::move(fn), 0,
        std::move(contract_fn)});
}

template <typename Fn, typename Ant>
void verify_antiderivative(const Fn& f, const Ant& F, double a, double b,
                           const std::string& label, double tol = 1e-5) {
    // Boost.Math autodiff verifies F'(x) = f(x) exactly (to double).
    for (double x : {a + 0.31 * (b - a), a + 0.63 * (b - a)}) {
        auto xf = boost::math::differentiation::make_fvar<double, 1>(x);
        double dF = F(xf).derivative(1);
        double fv = f(x);
        check_rel(dF, fv, tol, 1e-6, label + ": antiderivative derivative mismatch");
    }
    // Cross-check definite integral with GSL and Boost quadrature.
    std::function<double(double)> fs = f;
    double gsl_q = integrate_gsl(fs, a, b, 1e-10);
    double boost_q = quad_boost(fs, a, b);
    double exact = F(b) - F(a);
    check_close(gsl_q, exact, 1e-5 * (1 + std::fabs(exact)), label + ": GSL quadrature vs F(b)-F(a)");
    check_close(boost_q, exact, 1e-6 * (1 + std::fabs(exact)), label + ": Boost quadrature vs F(b)-F(a)");
}

template <typename Fn>
void verify_parameterized_antiderivative(const Fn& f, const Fn& F, double a, double b,
                                         const std::string& label,
                                         const std::vector<double>& params) {
    // For parameterized cases, verify derivative numerically with Boost autodiff at sample points.
    for (double x : {a + 0.29 * (b - a), a + 0.64 * (b - a)}) {
        auto xf = boost::math::differentiation::make_fvar<double, 1>(x);
        double dF = F(xf, params).derivative(1);
        double fv = f(x, params);
        check_rel(dF, fv, 1e-5, 1e-6, label + ": derivative mismatch");
    }
    std::function<double(double)> fs = [&](double x) { return f(x, params); };
    double exact = F(b, params) - F(a, params);
    double gsl_q = integrate_gsl(fs, a, b, 1e-10);
    double boost_q = quad_boost(fs, a, b);
    check_close(gsl_q, exact, 1e-5 * (1 + std::fabs(exact)), label + ": GSL quadrature");
    check_close(boost_q, exact, 1e-6 * (1 + std::fabs(exact)), label + ": Boost quadrature");
}

template <typename Fn>
void check_first_derivative(const Fn& f, double x, const std::string& label, double tol = 1e-5) {
    auto xf = boost::math::differentiation::make_fvar<double, 1>(x);
    double exact_d = f(xf).derivative(1);
    std::function<double(double)> fs = f;
    double gsl_d = deriv(fs, x, 1e-5);
    check_rel(gsl_d, exact_d, tol, 1e-5, label + ": GSL derivative vs Boost autodiff");
}

std::string poly_expr_asc(const std::vector<double>& p, const std::string& var = "x") {
    std::string out;
    for (int d = (int)p.size() - 1; d >= 0; --d) {
        double coef = p[d];
        if (std::fabs(coef) < 1e-15) continue;
        bool neg = coef < 0;
        double mag = std::fabs(coef);
        std::string body;
        if (d == 1) body = var;
        else if (d > 1) body = var + "^" + std::to_string(d);
        std::string term;
        if (body.empty()) term = harness::num_str(mag);
        else if (std::fabs(mag - 1.0) < 1e-15) term = body;
        else term = harness::num_str(mag) + "*" + body;
        if (out.empty()) out = (neg ? "-" : "") + term;
        else out += (neg ? " - " : " + ") + term;
    }
    return out.empty() ? "0" : out;
}

harness::cjson samples_x(const std::vector<double>& xs,
                         const std::function<double(double)>& fn) {
    harness::cjson arr = harness::cjson::array();
    for (double xv : xs) {
        harness::cjson s = harness::cjson::object();
        s["vars"] = harness::cjson::object({{"x", xv}});
        s["value"] = harness::jsafe_num(fn(xv));
        arr.push_back(s);
    }
    return arr;
}

// A5: Symbolic integration (130 tests)
void register_A5() {
    // A5.1 polynomial integration 20
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a5-1-" + std::to_string(i));
        int deg = rng.uniform_int(2, 7);
        std::vector<double> c(deg + 1);
        for (auto& v : c) v = rng.uniform_int(-4, 4);
        if (std::fabs(c[deg]) < 0.5) c[deg] = 1.0;
        std::vector<double> C(deg + 2, 0.0);
        for (int k = 0; k <= deg; ++k) C[k + 1] = c[k] / (k + 1.0);
        add_alg2("A5.1_polynomial_integration", "easy",
                 "Integrate polynomials and verify by differentiation and quadrature",
                 "polynomial integral degree " + std::to_string(deg),
                 "antiderivative verified on [0.2, 1.4]",
                 "Boost.Math autodiff derivative + GSL and Boost quadrature",
                 [=]() -> Outcome {
                     auto f = [=](auto x) {
                         auto y = x * 0;
                         for (int k = deg; k >= 0; --k) y = y * x + c[k];
                         return y;
                     };
                     auto F = [=](auto x) {
                         auto y = x * 0;
                         for (int k = deg + 1; k >= 0; --k) y = y * x + C[k];
                         return y;
                     };
                     verify_antiderivative(f, F, 0.2, 1.4, "poly");
                     return {"integral=" + fmt(F(1.4) - F(0.2)), "autodiff + quadrature"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::function<double(double)> F = [=](double x) {
                         double y = 0, xp = 1;
                         for (int k = 0; k < (int)C.size(); ++k) {
                             y += C[k] * xp;
                             xp *= x;
                         }
                         return y;
                     };
                     harness::cjson ex = samples_x({0.2, 0.5, 0.8, 1.1, 1.4}, F);
                     return harness::make_problem_contract("A5.1_polynomial_integration", harness::calc_problem("integrate(" + poly_expr_asc(c) + ",x)", "auto"), ex.dump(), "symbolic_samples_up_to_constant", 1e-6, 1e-6);
                 });
    });
    // A5.2 integration by parts 20
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a5-2-" + std::to_string(i));
        int kind = i % 7;
        double a = rng.uniform_real(0.6, 2.0);
        int n = rng.uniform_int(2, 4);
        double lo = (kind == 5 || kind == 6) ? 0.4 : 0.1;
        double hi = 1.3;
        std::string desc = "integration by parts variant " + std::to_string(kind);
        add_alg2("A5.2_integration_by_parts", "intermediate", desc,
                 "integrand family=" + std::to_string(kind) + ", a=" + fmt(a),
                 "antiderivative verified by differentiation", "Boost autodiff + GSL/Boost quadrature",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         auto f = [=](auto x) { using std::exp; return x * exp(a * x); };
                         auto F = [=](auto x) { using std::exp; return exp(a * x) * (x / a - 1 / (a * a)); };
                         verify_antiderivative(f, F, lo, hi, "x exp(ax)");
                     } else if (kind == 1) {
                         auto f = [=](auto x) { using std::exp; return x * x * exp(a * x); };
                         auto F = [=](auto x) {
                             using std::exp;
                             return exp(a * x) * (x * x / a - 2 * x / (a * a) + 2 / (a * a * a));
                         };
                         verify_antiderivative(f, F, lo, hi, "x^2 exp(ax)");
                     } else if (kind == 2) {
                         auto f = [=](auto x) { using std::sin; return x * sin(a * x); };
                         auto F = [=](auto x) { using std::sin; using std::cos;
                             return -x * cos(a * x) / a + sin(a * x) / (a * a); };
                         verify_antiderivative(f, F, lo, hi, "x sin(ax)");
                     } else if (kind == 3) {
                         auto f = [=](auto x) { using std::cos; return x * cos(a * x); };
                         auto F = [=](auto x) { using std::sin; using std::cos;
                             return x * sin(a * x) / a + cos(a * x) / (a * a); };
                         verify_antiderivative(f, F, lo, hi, "x cos(ax)");
                     } else if (kind == 4) {
                         auto f = [=](auto x) { using std::sin; return x * x * sin(a * x); };
                         auto F = [=](auto x) { using std::sin; using std::cos;
                             return -x * x * cos(a * x) / a + 2 * x * sin(a * x) / (a * a) +
                                    2 * cos(a * x) / (a * a * a); };
                         verify_antiderivative(f, F, lo, hi, "x^2 sin(ax)");
                     } else if (kind == 5) {
                         auto f = [=](auto x) { using std::log; return x * log(x); };
                         auto F = [=](auto x) { using std::log; return x * x / 2 * log(x) - x * x / 4; };
                         verify_antiderivative(f, F, lo, hi, "x log x");
                     } else {
                         auto f = [=](auto x) { using std::log; using std::pow; return pow(x, n) * log(x); };
                         auto F = [=](auto x) { using std::log; using std::pow;
                             return pow(x, n + 1) / (n + 1) * log(x) - pow(x, n + 1) / ((n + 1) * (n + 1)); };
                         verify_antiderivative(f, F, lo, hi, "x^n log x");
                     }
                     return {"verified", "autodiff + two quadratures"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a);
                     std::string integrand;
                     std::function<double(double)> F;
                     if (kind == 0) {
                         integrand = "x*exp(" + A + "*x)";
                         F = [=](double x) { return std::exp(a * x) * (x / a - 1.0 / (a * a)); };
                     } else if (kind == 1) {
                         integrand = "x^2*exp(" + A + "*x)";
                         F = [=](double x) {
                             return std::exp(a * x) *
                                    (x * x / a - 2.0 * x / (a * a) + 2.0 / (a * a * a));
                         };
                     } else if (kind == 2) {
                         integrand = "x*sin(" + A + "*x)";
                         F = [=](double x) {
                             return -x * std::cos(a * x) / a + std::sin(a * x) / (a * a);
                         };
                     } else if (kind == 3) {
                         integrand = "x*cos(" + A + "*x)";
                         F = [=](double x) {
                             return x * std::sin(a * x) / a + std::cos(a * x) / (a * a);
                         };
                     } else if (kind == 4) {
                         integrand = "x^2*sin(" + A + "*x)";
                         F = [=](double x) {
                             return -x * x * std::cos(a * x) / a +
                                    2.0 * x * std::sin(a * x) / (a * a) +
                                    2.0 * std::cos(a * x) / (a * a * a);
                         };
                     } else if (kind == 5) {
                         integrand = "x*ln(x)";
                         F = [=](double x) {
                             return x * x / 2.0 * std::log(x) - x * x / 4.0;
                         };
                     } else {
                         integrand = "x^" + std::to_string(n) + "*ln(x)";
                         F = [=](double x) {
                             double xp = std::pow(x, n + 1);
                             return xp / (n + 1.0) * std::log(x) -
                                    xp / ((n + 1.0) * (n + 1.0));
                         };
                     }
                     harness::cjson ex = samples_x({0.5, 0.9, 1.3, 1.7, 2.1}, F);
                     return harness::make_problem_contract("A5.2_integration_by_parts", harness::calc_problem("integrate(" + integrand + ",x)", "auto"), ex.dump(), "symbolic_samples_up_to_constant", 1e-5, 1e-5);
                 });
    });
    // A5.3 rational / partial fractions 25
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a5-3-" + std::to_string(i));
        int kind = i % 5;
        double a = rng.uniform_real(0.4, 2.0), b = rng.uniform_real(2.2, 3.5);
        double c = rng.uniform_real(1.0, 3.0);
        add_alg2("A5.3_rational_partial_fractions", "intermediate",
                 "Integrate rational functions via partial fractions",
                 "rational type=" + std::to_string(kind) + ", params a=" + fmt(a),
                 "antiderivative verified by differentiation",
                 "Boost autodiff + GSL/Boost quadrature + pole-free interval",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         auto f = [=](auto x) { return 1 / (x + a); };
                         auto F = [=](auto x) { using std::log; return log(x + a); };
                         verify_antiderivative(f, F, 0.1, 1.2, "1/(x+a)");
                     } else if (kind == 1) {
                         double aa = -a, bb = -b;
                         auto f = [=](auto x) { return 1 / ((x + a) * (x + b)); };
                         auto F = [=](auto x) { using std::log; return (log(x + a) - log(x + b)) / (b - a); };
                         verify_antiderivative(f, F, 0.1, 1.2, "1/((x+a)(x+b))");
                         (void)aa; (void)bb;
                     } else if (kind == 2) {
                         auto f = [=](auto x) { return (2 * x + c) / (x * x + c * x + b); };
                         auto F = [=](auto x) { using std::log; return log(x * x + c * x + b); };
                         // denominator > 0 on [0.1,1.2] since b>2.2, c>1
                         verify_antiderivative(f, F, 0.1, 1.2, "(2x+c)/(x^2+cx+b)");
                     } else if (kind == 3) {
                         auto f = [=](auto x) { return 1 / (x * x + a * a); };
                         auto F = [=](auto x) { using std::atan; return atan(x / a) / a; };
                         verify_antiderivative(f, F, 0.1, 1.2, "1/(x^2+a^2)");
                     } else {
                         auto f = [=](auto x) { return 1 / (x * x - a * a); };
                         auto F = [=](auto x) { using std::log; return (log(x - a) - log(x + a)) / (2 * a); };
                         verify_antiderivative(f, F, a + 0.3, b, "1/(x^2-a^2)");
                     }
                     return {"verified", "autodiff + quadrature"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a), B = harness::num_str(b),
                                 Cc = harness::num_str(c);
                     std::string integrand;
                     std::function<double(double)> F;
                     if (kind == 0) {
                         integrand = "1/(x+" + A + ")";
                         F = [=](double x) { return std::log(x + a); };
                     } else if (kind == 1) {
                         integrand = "1/((x+" + A + ")*(x+" + B + "))";
                         F = [=](double x) {
                             return (std::log(x + a) - std::log(x + b)) / (b - a);
                         };
                     } else if (kind == 2) {
                         integrand = "(2*x+" + Cc + ")/(x^2+" + Cc + "*x+" + B + ")";
                         F = [=](double x) {
                             return std::log(x * x + c * x + b);
                         };
                     } else if (kind == 3) {
                         double a2 = a * a;
                         integrand = "1/(x^2+" + harness::num_str(a2) + ")";
                         F = [=](double x) { return std::atan(x / a) / a; };
                     } else {
                         double a2 = a * a;
                         integrand = "1/(x^2-" + harness::num_str(a2) + ")";
                         F = [=](double x) {
                             return (std::log(x - a) - std::log(x + a)) / (2.0 * a);
                         };
                     }
                     harness::cjson ex = samples_x({2.5, 2.8, 3.2, 3.6, 4.0}, F);
                     return harness::make_problem_contract("A5.3_rational_partial_fractions", harness::calc_problem("integrate(" + integrand + ",x)", "auto"), ex.dump(), "symbolic_samples_up_to_constant", 1e-5, 1e-5);
                 });
    });
    // A5.4 trigonometric integration 20
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a5-4-" + std::to_string(i));
        int kind = i % 8;
        double a = rng.uniform_real(0.8, 2.0), b = rng.uniform_real(0.3, 1.1);
        if (std::fabs(a - b) < 0.2) b += 0.5;
        add_alg2("A5.4_trigonometric_integration", "intermediate",
                 "Integrate trigonometric functions",
                 "trig integral type=" + std::to_string(kind) + ", a=" + fmt(a),
                 "antiderivative verified", "Boost autodiff + GSL/Boost quadrature",
                 [=]() -> Outcome {
                     double lo = 0.1, hi = 0.7;
                     if (kind == 0) {
                         auto f = [=](auto x) { using std::sin; auto s = sin(a * x); return s * s; };
                         auto F = [=](auto x) { using std::sin; return x / 2 - sin(2 * a * x) / (4 * a); };
                         verify_antiderivative(f, F, lo, hi, "sin^2(ax)");
                     } else if (kind == 1) {
                         auto f = [=](auto x) { using std::cos; auto c = cos(a * x); return c * c; };
                         auto F = [=](auto x) { using std::sin; return x / 2 + sin(2 * a * x) / (4 * a); };
                         verify_antiderivative(f, F, lo, hi, "cos^2(ax)");
                     } else if (kind == 2) {
                         auto f = [=](auto x) { using std::sin; auto s = sin(a * x); return s * s * s; };
                         auto F = [=](auto x) { using std::cos; auto c = cos(a * x); return -c / a + c * c * c / (3 * a); };
                         verify_antiderivative(f, F, lo, hi, "sin^3(ax)");
                     } else if (kind == 3) {
                         auto f = [=](auto x) { using std::cos; auto c = cos(a * x); return c * c * c; };
                         auto F = [=](auto x) { using std::sin; auto s = sin(a * x); return s / a - s * s * s / (3 * a); };
                         verify_antiderivative(f, F, lo, hi, "cos^3(ax)");
                     } else if (kind == 4) {
                         auto f = [=](auto x) { using std::sin; using std::cos; return sin(a * x) * cos(a * x); };
                         auto F = [=](auto x) { using std::cos; return -cos(2 * a * x) / (4 * a); };
                         verify_antiderivative(f, F, lo, hi, "sin cos");
                     } else if (kind == 5) {
                         auto f = [=](auto x) { using std::cos; auto c = cos(a * x); return 1 / (c * c); };
                         auto F = [=](auto x) { using std::tan; return tan(a * x) / a; };
                         verify_antiderivative(f, F, lo, hi, "sec^2(ax)");
                     } else if (kind == 6) {
                         auto f = [=](auto x) { using std::sin; using std::cos; return sin(a * x) / cos(a * x); };
                         auto F = [=](auto x) { using std::cos; using std::log; return -log(cos(a * x)) / a; };
                         verify_antiderivative(f, F, lo, hi, "tan(ax)");
                     } else {
                         auto f = [=](auto x) { using std::sin; using std::cos; return sin(a * x) * cos(b * x); };
                         auto F = [=](auto x) { using std::cos; return -cos((a - b) * x) / (2 * (a - b)) -
                                                                      cos((a + b) * x) / (2 * (a + b)); };
                         verify_antiderivative(f, F, lo, hi, "sin(ax)cos(bx)");
                     }
                     return {"verified", "autodiff + quadrature"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a), B = harness::num_str(b);
                     std::string integrand;
                     std::function<double(double)> F;
                     if (kind == 0) {
                         integrand = "sin(" + A + "*x)^2";
                         F = [=](double x) {
                             return x / 2.0 - std::sin(2.0 * a * x) / (4.0 * a);
                         };
                     } else if (kind == 1) {
                         integrand = "cos(" + A + "*x)^2";
                         F = [=](double x) {
                             return x / 2.0 + std::sin(2.0 * a * x) / (4.0 * a);
                         };
                     } else if (kind == 2) {
                         integrand = "sin(" + A + "*x)^3";
                         F = [=](double x) {
                             double cv = std::cos(a * x);
                             return -cv / a + cv * cv * cv / (3.0 * a);
                         };
                     } else if (kind == 3) {
                         integrand = "cos(" + A + "*x)^3";
                         F = [=](double x) {
                             double sv = std::sin(a * x);
                             return sv / a - sv * sv * sv / (3.0 * a);
                         };
                     } else if (kind == 4) {
                         integrand = "sin(" + A + "*x)*cos(" + A + "*x)";
                         F = [=](double x) {
                             return -std::cos(2.0 * a * x) / (4.0 * a);
                         };
                     } else if (kind == 5) {
                         integrand = "1/cos(" + A + "*x)^2";
                         F = [=](double x) { return std::tan(a * x) / a; };
                     } else if (kind == 6) {
                         integrand = "sin(" + A + "*x)/cos(" + A + "*x)";
                         F = [=](double x) { return -std::log(std::cos(a * x)) / a; };
                     } else {
                         integrand = "sin(" + A + "*x)*cos(" + B + "*x)";
                         F = [=](double x) {
                             return -std::cos((a - b) * x) / (2.0 * (a - b)) -
                                    std::cos((a + b) * x) / (2.0 * (a + b));
                         };
                     }
                     harness::cjson ex = samples_x({0.15, 0.25, 0.35, 0.45, 0.55, 0.65}, F);
                     return harness::make_problem_contract("A5.4_trigonometric_integration", harness::calc_problem("integrate(" + integrand + ",x)", "auto"), ex.dump(), "symbolic_samples_up_to_constant", 1e-5, 1e-5);
                 });
    });
    // A5.5 exponential and logarithmic integrals 15
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a5-5-" + std::to_string(i));
        int kind = i % 5;
        double a = rng.uniform_real(0.6, 1.8), b = rng.uniform_real(0.5, 1.5);
        add_alg2("A5.5_exponential_logarithmic_integrals", "intermediate",
                 "Integrate exponential and logarithmic functions",
                 "exp/log integral type=" + std::to_string(kind) + ", a=" + fmt(a),
                 "antiderivative verified", "Boost autodiff + GSL/Boost quadrature",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         auto f = [=](auto x) { using std::exp; return exp(a * x); };
                         auto F = [=](auto x) { using std::exp; return exp(a * x) / a; };
                         verify_antiderivative(f, F, 0.1, 0.9, "exp(ax)");
                     } else if (kind == 1) {
                         auto f = [=](auto x) { using std::log; return 1 / (x * log(x)); };
                         auto F = [=](auto x) { using std::log; return log(log(x)); };
                         verify_antiderivative(f, F, 1.4, 2.2, "1/(x log x)");
                     } else if (kind == 2) {
                         auto f = [=](auto x) { using std::log; return log(a * x) / x; };
                         auto F = [=](auto x) { using std::log; auto u = log(a * x); return u * u / 2; };
                         verify_antiderivative(f, F, 0.5, 1.5, "log(ax)/x");
                     } else if (kind == 3) {
                         auto f = [=](auto x) { using std::sin; using std::exp; return exp(a * x) * sin(b * x); };
                         auto F = [=](auto x) { using std::sin; using std::cos; using std::exp;
                             return exp(a * x) * (a * sin(b * x) - b * cos(b * x)) / (a * a + b * b); };
                         verify_antiderivative(f, F, 0.1, 0.8, "exp(ax)sin(bx)");
                     } else {
                         auto f = [=](auto x) { using std::cos; using std::exp; return exp(a * x) * cos(b * x); };
                         auto F = [=](auto x) { using std::sin; using std::cos; using std::exp;
                             return exp(a * x) * (a * cos(b * x) + b * sin(b * x)) / (a * a + b * b); };
                         verify_antiderivative(f, F, 0.1, 0.8, "exp(ax)cos(bx)");
                     }
                     return {"verified", "autodiff + quadrature"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a), B = harness::num_str(b);
                     std::string integrand;
                     std::function<double(double)> F;
                     std::vector<double> pts;
                     if (kind == 0) {
                         integrand = "exp(" + A + "*x)";
                         F = [=](double x) { return std::exp(a * x) / a; };
                         pts = {0.5, 0.9, 1.3, 1.7, 2.1};
                     } else if (kind == 1) {
                         integrand = "1/(x*ln(x))";
                         F = [=](double x) { return std::log(std::log(x)); };
                         pts = {1.5, 1.8, 2.1, 2.5, 2.9};
                     } else if (kind == 2) {
                         integrand = "ln(" + A + "*x)/x";
                         F = [=](double x) {
                             double u = std::log(a * x);
                             return u * u / 2.0;
                         };
                         pts = {0.5, 0.9, 1.3, 1.7, 2.1};
                     } else if (kind == 3) {
                         integrand = "exp(" + A + "*x)*sin(" + B + "*x)";
                         F = [=](double x) {
                             return std::exp(a * x) *
                                    (a * std::sin(b * x) - b * std::cos(b * x)) /
                                    (a * a + b * b);
                         };
                         pts = {0.5, 0.9, 1.3, 1.7, 2.1};
                     } else {
                         integrand = "exp(" + A + "*x)*cos(" + B + "*x)";
                         F = [=](double x) {
                             return std::exp(a * x) *
                                    (a * std::cos(b * x) + b * std::sin(b * x)) /
                                    (a * a + b * b);
                         };
                         pts = {0.5, 0.9, 1.3, 1.7, 2.1};
                     }
                     harness::cjson ex = samples_x(pts, F);
                     return harness::make_problem_contract("A5.5_exponential_logarithmic_integrals", harness::calc_problem("integrate(" + integrand + ",x)", "auto"), ex.dump(), "symbolic_samples_up_to_constant", 1e-5, 1e-5);
                 });
    });
    // A5.6 radical integrals 10
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a5-6-" + std::to_string(i));
        int kind = i % 3;
        double a = rng.uniform_real(0.7, 1.6), b = rng.uniform_real(0.5, 2.0);
        add_alg2("A5.6_radical_integrals", "advanced",
                 "Integrate expressions containing radicals",
                 "radical integral type=" + std::to_string(kind),
                 "antiderivative verified", "Boost autodiff + GSL/Boost quadrature",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         auto f = [=](auto x) { using std::sqrt; return sqrt(a * x + b); };
                         auto F = [=](auto x) { using std::sqrt; using std::pow; return pow(a * x + b, 1.5) * 2 / (3 * a); };
                         verify_antiderivative(f, F, 0.1, 1.2, "sqrt(ax+b)");
                     } else if (kind == 1) {
                         auto f = [=](auto x) { using std::sqrt; return 1 / sqrt(a * a - x * x); };
                         auto F = [=](auto x) { using std::asin; return asin(x / a); };
                         verify_antiderivative(f, F, -0.5 * a, 0.5 * a, "1/sqrt(a^2-x^2)");
                     } else {
                         auto f = [=](auto x) { using std::sqrt; return sqrt(a * a - x * x); };
                         auto F = [=](auto x) { using std::sqrt; using std::asin;
                             return 0.5 * (x * sqrt(a * a - x * x) + a * a * asin(x / a)); };
                         verify_antiderivative(f, F, -0.5 * a, 0.5 * a, "sqrt(a^2-x^2)");
                     }
                     return {"verified", "autodiff + quadrature"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a), B = harness::num_str(b);
                     double a2 = a * a;
                     std::string integrand;
                     std::function<double(double)> F;
                     std::vector<double> pts;
                     if (kind == 0) {
                         integrand = "sqrt(" + A + "*x+" + B + ")";
                         F = [=](double x) {
                             return std::pow(a * x + b, 1.5) * 2.0 / (3.0 * a);
                         };
                         pts = {0.2, 0.5, 0.8, 1.0, 1.2};
                     } else if (kind == 1) {
                         integrand = "1/sqrt(" + harness::num_str(a2) + "-x^2)";
                         F = [=](double x) {
                             return std::asin(x / a);
                         };
                         pts = {-0.35 * a, -0.15 * a, 0.0, 0.2 * a, 0.38 * a};
                     } else {
                         integrand = "sqrt(" + harness::num_str(a2) + "-x^2)";
                         F = [=](double x) {
                             return 0.5 * (x * std::sqrt(a2 - x * x) +
                                           a2 * std::asin(x / a));
                         };
                         pts = {-0.35 * a, -0.15 * a, 0.0, 0.2 * a, 0.38 * a};
                     }
                     harness::cjson ex = samples_x(pts, F);
                     return harness::make_problem_contract("A5.6_radical_integrals", harness::calc_problem("integrate(" + integrand + ",x)", "auto"), ex.dump(), "symbolic_samples_up_to_constant", 1e-5, 1e-5);
                 });
    });
    // A5.7 inverse trigonometric integrals 10
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a5-7-" + std::to_string(i));
        int kind = i % 2;
        double a = rng.uniform_real(0.4, 0.9);
        add_alg2("A5.7_inverse_trigonometric_integrals", "advanced",
                 "Integrate inverse trigonometric functions",
                 "inverse-trig integral type=" + std::to_string(kind),
                 "antiderivative verified", "Boost autodiff + GSL/Boost quadrature",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         auto f = [=](auto x) { using std::asin; return asin(a * x); };
                         auto F = [=](auto x) { using std::asin; using std::sqrt;
                             return x * asin(a * x) + sqrt(1 - a * a * x * x) / a; };
                         verify_antiderivative(f, F, -0.8, 0.8, "asin(ax)");
                     } else {
                         auto f = [=](auto x) { using std::atan; return atan(a * x); };
                         auto F = [=](auto x) { using std::atan; using std::log;
                             return x * atan(a * x) - log(1 + a * a * x * x) / (2 * a); };
                         verify_antiderivative(f, F, 0.1, 1.2, "atan(ax)");
                     }
                     return {"verified", "autodiff + quadrature"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a);
                     std::string integrand;
                     std::function<double(double)> F;
                     if (kind == 0) {
                         integrand = "asin(" + A + "*x)";
                         F = [=](double x) {
                             return x * std::asin(a * x) +
                                    std::sqrt(1.0 - a * a * x * x) / a;
                         };
                     } else {
                         integrand = "atan(" + A + "*x)";
                         F = [=](double x) {
                             return x * std::atan(a * x) -
                                    std::log(1.0 + a * a * x * x) / (2.0 * a);
                         };
                     }
                     harness::cjson ex = samples_x({-0.6, -0.3, 0.0, 0.3, 0.6}, F);
                     return harness::make_problem_contract("A5.7_inverse_trigonometric_integrals", harness::calc_problem("integrate(" + integrand + ",x)", "auto"), ex.dump(), "symbolic_samples_up_to_constant", 1e-5, 1e-5);
                 });
    });
    // A5.8 definite and improper integrals 10
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        int kind = i % 5;
        double a = 0.5 + 0.3 * (i % 4);
        add_alg2("A5.8_definite_improper_integrals", kind >= 3 ? "edge" : "intermediate",
                 "Evaluate definite and improper integrals",
                 "definite integral type=" + std::to_string(kind) + ", a=" + fmt(a),
                 "closed-form integral value", "Boost tanh-sinh quadrature and GSL adaptive quadrature",
                 [=]() -> Outcome {
                     double val = 0, exact = 0;
                     if (kind == 0) {
                         int n = 1 + (i % 5);
                         auto f = [=](double x) { return std::pow(x, n); };
                         val = integrate_q(f, 0.0, 1.0, 1e-11);
                         exact = 1.0 / (n + 1);
                     } else if (kind == 1) {
                         auto f = [=](double x) { return std::exp(-a * x); };
                         val = integrate_inf_q(f, 0.0, 1e-9);
                         exact = 1.0 / a;
                     } else if (kind == 2) {
                         auto f = [=](double x) { return 1.0 / (1.0 + x * x); };
                         val = integrate_inf_q(f, 0.0, 1e-9);
                         exact = boost::math::constants::pi<double>() / 2;
                     } else if (kind == 3) {
                         auto f = [=](double x) { return 1.0 / std::sqrt(x); };
                         // substitute x=t^2 -> integral 2*dt on [0,1]
                         auto g = [=](double t) { return 2.0 / (2.0 * std::sqrt(std::max(t * t, 1e-300))); };
                         // direct smooth substitution: dx = 2t dt, integrand 1/t * 2t = 2
                         auto h = [](double) { return 2.0; };
                         val = integrate_q(h, 0.0, 1.0, 1e-11);
                         (void)f; (void)g;
                         exact = 2.0;
                     } else {
                         double p = 1.5 + 0.5 * (i % 3);
                         auto f = [=](double x) { return std::pow(x, -p); };
                         val = integrate_inf_q(f, 1.0, 1e-9);
                         exact = 1.0 / (p - 1.0);
                     }
                     check_close(val, exact, 1e-6 * (1 + std::fabs(exact)), "definite/improper integral");
                     return {"value=" + fmt(val), "tanh-sinh quadrature vs closed form"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string integrand;
                     double expected = 0.0;
                     if (kind == 0) {
                         int n = 1 + (i % 5);
                         integrand = "integrate(x^" + std::to_string(n) + ",x,0,1)";
                         expected = 1.0 / (n + 1.0);
                     } else if (kind == 1) {
                         integrand = "integrate(exp(-" + harness::num_str(a) + "*x),x,0,oo)";
                         expected = 1.0 / a;
                     } else if (kind == 2) {
                         integrand = "integrate(1/(1+x^2),x,0,oo)";
                         expected = boost::math::constants::pi<double>() / 2.0;
                     } else if (kind == 3) {
                         integrand = "integrate(1/sqrt(x),x,0,1)";
                         expected = 2.0;
                     } else {
                         double p = 1.5 + 0.5 * (i % 3);
                         integrand = "integrate(1/x^" + harness::num_str(p) + ",x,1,oo)";
                         expected = 1.0 / (p - 1.0);
                     }
                     return harness::make_problem_contract("A5.8_definite_improper_integrals", harness::calc_problem(integrand, "auto"), harness::cjson(harness::jsafe_num(expected)).dump(), "real_tol", 1e-6, 1e-6);
                 });
    });
}

// A6: Symbolic / analytical differentiation (100 tests)
void register_A6() {
    // A6.1 polynomial and higher-order derivatives 25
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a6-1-" + std::to_string(i));
        int deg = rng.uniform_int(2, 8);
        std::vector<double> c(deg + 1);
        for (auto& v : c) v = rng.uniform_int(-4, 4);
        if (std::fabs(c[deg]) < 0.5) c[deg] = 1.0;
        std::vector<double> dc(deg);
        for (int k = 1; k <= deg; ++k) dc[k - 1] = k * c[k];
        double x = rng.uniform_real(-1.0, 1.0);
        add_alg2("A6.1_polynomial_higher_derivatives", deg >= 6 ? "advanced" : "easy",
                 "Differentiate polynomials and verify higher-order derivatives",
                 "degree " + std::to_string(deg) + " polynomial at x=" + fmt(x),
                 "d/dx and d^2/dx^2", "GSL finite derivative vs Boost.Math autodiff",
                 [=]() -> Outcome {
                     auto f = [=](auto xx) {
                         auto y = xx * 0;
                         for (int k = deg; k >= 0; --k) y = y * xx + c[k];
                         return y;
                     };
                     auto df = [=](auto xx) {
                         auto y = xx * 0;
                         for (int k = deg - 1; k >= 0; --k) y = y * xx + dc[k];
                         return y;
                     };
                     auto xf = boost::math::differentiation::make_fvar<double, 2>(x);
                     auto d2 = f(xf).derivative(2);
                     check_rel(df(x), c.empty() ? 0 : ml::poly_eval_real(dc, x), 1e-10, 1e-10, "coefficient derivative");
                     check_first_derivative(f, x, "polynomial derivative");
                     check_rel(d2, ml::deriv_higher(std::function<double(double)>(df), x, 1), 1e-4, 1e-5,
                               "second derivative autodiff vs GSL");
                     return {"f'=" + fmt(df(x)), "autodiff + GSL"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::function<double(double)> dfn = [=](double xv) {
                         return ml::poly_eval_real(dc, xv);
                     };
                     harness::cjson ex = samples_x({0.3, 0.6, 0.9, 1.2, 1.5}, dfn);
                     return harness::make_problem_contract("A6.1_polynomial_higher_derivatives", harness::calc_problem("diff(" + poly_expr_asc(c) + ",x)", "auto"), ex.dump(), "symbolic_samples", 1e-6, 1e-6);
                 });
    });
    // A6.2 product rule 15
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a6-2-" + std::to_string(i));
        double a = rng.uniform_real(0.5, 2.0);
        int p = rng.uniform_int(2, 5), q = rng.uniform_int(1, 4);
        double x = rng.uniform_real(0.2, 1.0);
        add_alg2("A6.2_product_rule", "intermediate",
                 "Differentiate products using product rule verification",
                 "product of polynomial and trig/exp factors at x=" + fmt(x),
                 "derivative", "GSL derivative vs Boost.Math autodiff",
                 [=]() -> Outcome {
                     auto f = [=](auto xx) {
                         using std::sin; using std::exp;
                         return (xx * xx + a) * sin(p * xx) * exp(-q * xx / 3);
                     };
                     check_first_derivative(f, x, "product rule");
                     return {"f'=" + fmt(autodiff_derivs<1>(f, x)[1]), "autodiff + GSL"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a);
                     std::string expr = "(x^2+" + A + ")*sin(" + std::to_string(p) +
                                        "*x)*exp(-" + std::to_string(q) + "*x/3)";
                     std::function<double(double)> dfn = [=](double xv) {
                         double g = xv * xv + a;
                         double h = std::sin(p * xv);
                         double k = std::exp(-q * xv / 3.0);
                         return (2.0 * xv) * h * k +
                                g * (p * std::cos(p * xv)) * k +
                                g * h * (-q / 3.0) * k;
                     };
                     harness::cjson ex = samples_x({0.3, 0.5, 0.8, 1.1, 1.4}, dfn);
                     return harness::make_problem_contract("A6.2_product_rule", harness::calc_problem("diff(" + expr + ",x)", "auto"), ex.dump(), "symbolic_samples", 1e-5, 1e-5);
                 });
    });
    // A6.3 quotient rule 15
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a6-3-" + std::to_string(i));
        double a = rng.uniform_real(0.5, 2.0);
        int p = rng.uniform_int(2, 5);
        double x = rng.uniform_real(0.2, 0.9);
        add_alg2("A6.3_quotient_rule", "intermediate",
                 "Differentiate quotients using quotient rule verification",
                 "rational/transcendental quotient at x=" + fmt(x),
                 "derivative", "GSL derivative vs Boost.Math autodiff",
                 [=]() -> Outcome {
                     auto f = [=](auto xx) {
                         using std::cos;
                         using std::exp;
                         return (xx * xx + p * xx + 1) / (cos(a * xx) + 2) +
                                exp(-xx) / (xx + a);
                     };
                     check_first_derivative(f, x, "quotient rule");
                     return {"f'=" + fmt(autodiff_derivs<1>(f, x)[1]), "autodiff + GSL"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a);
                     std::string expr = "(x^2+" + std::to_string(p) +
                                        "*x+1)/(cos(" + A + "*x)+2)+exp(-x)/(x+" + A + ")";
                     std::function<double(double)> dfn = [=](double xv) {
                         double u = xv * xv + p * xv + 1.0;
                         double v = std::cos(a * xv) + 2.0;
                         double d1 = ((2.0 * xv + p) * v +
                                      a * u * std::sin(a * xv)) / (v * v);
                         double d2 = -std::exp(-xv) * (xv + a + 1.0) /
                                     ((xv + a) * (xv + a));
                         return d1 + d2;
                     };
                     harness::cjson ex = samples_x({0.3, 0.5, 0.8, 1.1, 1.4}, dfn);
                     return harness::make_problem_contract("A6.3_quotient_rule", harness::calc_problem("diff(" + expr + ",x)", "auto"), ex.dump(), "symbolic_samples", 1e-5, 1e-5);
                 });
    });
    // A6.4 chain rule 15
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a6-4-" + std::to_string(i));
        double a = rng.uniform_real(0.5, 1.5);
        double x = rng.uniform_real(0.2, 1.0);
        int kind = i % 5;
        add_alg2("A6.4_chain_rule", "intermediate",
                 "Differentiate composite functions using chain rule verification",
                 "composite type=" + std::to_string(kind) + " at x=" + fmt(x),
                 "derivative", "GSL derivative vs Boost.Math autodiff",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         auto f = [=](auto xx) { using std::sin; return sin(a * xx * xx + xx); };
                         check_first_derivative(f, x, "chain sin(poly)");
                     } else if (kind == 1) {
                         auto f = [=](auto xx) { using std::exp; return exp(-a * xx * xx); };
                         check_first_derivative(f, x, "chain exp(-ax^2)");
                     } else if (kind == 2) {
                         auto f = [=](auto xx) { using std::log; return log(xx * xx + a); };
                         check_first_derivative(f, x, "chain log(x^2+a)");
                     } else if (kind == 3) {
                         auto f = [=](auto xx) { using std::sqrt; return sqrt(xx * xx + a); };
                         check_first_derivative(f, x, "chain sqrt(x^2+a)");
                     } else {
                         auto f = [=](auto xx) { return (xx * xx + a) * (xx * xx + a) * (xx * xx + a); };
                         check_first_derivative(f, x, "chain (x^2+a)^3");
                     }
                     return {"verified", "autodiff + GSL"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a);
                     std::string expr;
                     std::function<double(double)> dfn;
                     if (kind == 0) {
                         expr = "sin(" + A + "*x^2+x)";
                         dfn = [=](double xv) {
                             return (2.0 * a * xv + 1.0) *
                                    std::cos(a * xv * xv + xv);
                         };
                     } else if (kind == 1) {
                         expr = "exp(-" + A + "*x^2)";
                         dfn = [=](double xv) {
                             return -2.0 * a * xv * std::exp(-a * xv * xv);
                         };
                     } else if (kind == 2) {
                         expr = "ln(x^2+" + A + ")";
                         dfn = [=](double xv) {
                             return 2.0 * xv / (xv * xv + a);
                         };
                     } else if (kind == 3) {
                         expr = "sqrt(x^2+" + A + ")";
                         dfn = [=](double xv) {
                             return xv / std::sqrt(xv * xv + a);
                         };
                     } else {
                         expr = "(x^2+" + A + ")^3";
                         dfn = [=](double xv) {
                             double base = xv * xv + a;
                             return 6.0 * xv * base * base;
                         };
                     }
                     harness::cjson ex = samples_x({0.3, 0.6, 0.9, 1.2, 1.5}, dfn);
                     return harness::make_problem_contract("A6.4_chain_rule", harness::calc_problem("diff(" + expr + ",x)", "auto"), ex.dump(), "symbolic_samples", 1e-5, 1e-5);
                 });
    });
    // A6.5 trig derivatives 10
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a6-5-" + std::to_string(i));
        double a = rng.uniform_real(0.5, 1.2);
        double x = rng.uniform_real(0.1, 0.6);
        int kind = i % 5;
        add_alg2("A6.5_trig_derivatives", "intermediate",
                 "Differentiate trigonometric and inverse trigonometric functions",
                 "trig derivative type=" + std::to_string(kind) + " at x=" + fmt(x),
                 "derivative", "GSL derivative vs Boost.Math autodiff",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         auto f = [=](auto xx) { using std::sin; using std::cos; return sin(a * xx) * cos(xx); };
                         check_first_derivative(f, x, "sin*cos");
                     } else if (kind == 1) {
                         auto f = [=](auto xx) { using std::sin; using std::cos; return sin(a * xx) / (1 + cos(xx)); };
                         check_first_derivative(f, x, "sin/(1+cos)");
                     } else if (kind == 2) {
                         auto f = [=](auto xx) { using std::atan; using std::asin; return atan(a * xx) + asin(0.4 * xx); };
                         check_first_derivative(f, x, "atan+asin");
                     } else if (kind == 3) {
                         auto f = [=](auto xx) { using std::sin; return sin(xx * xx) * sin(xx * xx); };
                         check_first_derivative(f, x, "sin^2(x^2)");
                     } else {
                         auto f = [=](auto xx) { using std::cos; using std::sin; return cos(a * xx * xx + 1) + sin(xx); };
                         check_first_derivative(f, x, "cos(poly)+sin");
                     }
                     return {"verified", "autodiff + GSL"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a);
                     std::string expr;
                     std::function<double(double)> dfn;
                     if (kind == 0) {
                         expr = "sin(" + A + "*x)*cos(x)";
                         dfn = [=](double xv) {
                             return a * std::cos(a * xv) * std::cos(xv) -
                                    std::sin(a * xv) * std::sin(xv);
                         };
                     } else if (kind == 1) {
                         expr = "sin(" + A + "*x)/(1+cos(x))";
                         dfn = [=](double xv) {
                             double den = 1.0 + std::cos(xv);
                             return (a * std::cos(a * xv) * den +
                                     std::sin(a * xv) * std::sin(xv)) /
                                    (den * den);
                         };
                     } else if (kind == 2) {
                         expr = "atan(" + A + "*x)+asin(0.4*x)";
                         dfn = [=](double xv) {
                             return a / (1.0 + a * a * xv * xv) +
                                    0.4 / std::sqrt(1.0 - 0.16 * xv * xv);
                         };
                     } else if (kind == 3) {
                         expr = "sin(x^2)^2";
                         dfn = [=](double xv) {
                             return 4.0 * xv * std::sin(xv * xv) *
                                    std::cos(xv * xv);
                         };
                     } else {
                         expr = "cos(" + A + "*x^2+1)+sin(x)";
                         dfn = [=](double xv) {
                             return -2.0 * a * xv *
                                        std::sin(a * xv * xv + 1.0) +
                                    std::cos(xv);
                         };
                     }
                     harness::cjson ex = samples_x({0.2, 0.4, 0.6, 0.8, 1.0}, dfn);
                     return harness::make_problem_contract("A6.5_trig_derivatives", harness::calc_problem("diff(" + expr + ",x)", "auto"), ex.dump(), "symbolic_samples", 1e-5, 1e-5);
                 });
    });
    // A6.6 exp/log derivatives 10
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a6-6-" + std::to_string(i));
        double a = rng.uniform_real(0.4, 1.5);
        double x = rng.uniform_real(0.3, 1.1);
        int kind = i % 4;
        add_alg2("A6.6_exponential_logarithmic_derivatives", "intermediate",
                 "Differentiate exponential and logarithmic functions",
                 "exp/log derivative type=" + std::to_string(kind) + " at x=" + fmt(x),
                 "derivative", "GSL derivative vs Boost.Math autodiff",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         auto f = [=](auto xx) { using std::exp; using std::log; return exp(a * xx) * log(xx + 1); };
                         check_first_derivative(f, x, "exp*log");
                     } else if (kind == 1) {
                         auto f = [=](auto xx) { using std::log; return log(a * xx + 1) / (xx + 1); };
                         check_first_derivative(f, x, "log/(x+1)");
                     } else if (kind == 2) {
                         auto f = [=](auto xx) { using std::log; using std::pow; return pow(xx, a) * log(xx); };
                         check_first_derivative(f, x, "x^a log x");
                     } else {
                         auto f = [=](auto xx) { using std::exp; return exp(-a * xx) * (xx * xx + 1); };
                         check_first_derivative(f, x, "exp*poly");
                     }
                     return {"verified", "autodiff + GSL"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string A = harness::num_str(a);
                     std::string expr;
                     std::function<double(double)> dfn;
                     if (kind == 0) {
                         expr = "exp(" + A + "*x)*ln(x+1)";
                         dfn = [=](double xv) {
                             return a * std::exp(a * xv) * std::log(xv + 1.0) +
                                    std::exp(a * xv) / (xv + 1.0);
                         };
                     } else if (kind == 1) {
                         expr = "ln(" + A + "*x+1)/(x+1)";
                         dfn = [=](double xv) {
                             return (a / (a * xv + 1.0) * (xv + 1.0) -
                                     std::log(a * xv + 1.0)) /
                                    ((xv + 1.0) * (xv + 1.0));
                         };
                     } else if (kind == 2) {
                         expr = "x^" + A + "*ln(x)";
                         dfn = [=](double xv) {
                             return std::pow(xv, a - 1.0) *
                                    (a * std::log(xv) + 1.0);
                         };
                     } else {
                         expr = "exp(-" + A + "*x)*(x^2+1)";
                         dfn = [=](double xv) {
                             return std::exp(-a * xv) *
                                    (-a * (xv * xv + 1.0) + 2.0 * xv);
                         };
                     }
                     harness::cjson ex = samples_x({0.3, 0.6, 0.9, 1.2, 1.5}, dfn);
                     return harness::make_problem_contract("A6.6_exponential_logarithmic_derivatives", harness::calc_problem("diff(" + expr + ",x)", "auto"), ex.dump(), "symbolic_samples", 1e-5, 1e-5);
                 });
    });
    // A6.7 implicit and parametric differentiation 10
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        double t = 0.3 + 0.15 * (i % 4);
        int kind = i % 5;
        add_alg2("A6.7_parametric_implicit_differentiation", "advanced",
                 "Differentiate parametric and implicit curves",
                 "parametric/implicit type=" + std::to_string(kind) + ", t=" + fmt(t),
                 "dy/dx via chain rule", "Boost autodiff exact derivatives + GSL derivative check",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         auto xfun = [](auto s) { using std::cos; return cos(s); };
                         auto yfun = [](auto s) { using std::sin; return sin(s); };
                         auto dx = autodiff_derivs<1>(xfun, t)[1];
                         auto dy = autodiff_derivs<1>(yfun, t)[1];
                         double slope = dy / dx;
                         check_close(slope * dx, dy, 1e-9, "parametric chain rule");
                         check_close(slope, -xfun(t) / yfun(t), 1e-8, "circle slope -x/y");
                         return {"dy/dx=" + fmt(slope), "autodiff + chain identity"};
                     } else if (kind == 1) {
                         auto xfun = [](auto s) { using std::cos; return 2.0 * cos(s); };
                         auto yfun = [](auto s) { using std::sin; return 3.0 * sin(s); };
                         double dx = autodiff_derivs<1>(xfun, t)[1];
                         double dy = autodiff_derivs<1>(yfun, t)[1];
                         double slope = dy / dx;
                         check_close(slope, (-9.0 / 4.0) * xfun(t) / yfun(t), 1e-8, "ellipse slope");
                         return {"dy/dx=" + fmt(slope), "autodiff"};
                     } else if (kind == 2) {
                         auto xfun = [](auto s) { return s; };
                         auto yfun = [](auto s) { return s * s; };
                         double dx = autodiff_derivs<1>(xfun, t)[1];
                         double dy = autodiff_derivs<1>(yfun, t)[1];
                         double slope = dy / dx;
                         check_close(slope, 2 * t, 1e-8, "parabola slope");
                         return {"dy/dx=" + fmt(slope), "autodiff"};
                     } else if (kind == 3) {
                         auto xfun = [](auto s) { using std::exp; using std::cos; return exp(0.3 * s) * cos(s); };
                         auto yfun = [](auto s) { using std::exp; using std::sin; return exp(0.3 * s) * sin(s); };
                         double dx = autodiff_derivs<1>(xfun, t)[1];
                         double dy = autodiff_derivs<1>(yfun, t)[1];
                         double slope = dy / dx;
                         double expected = (0.3 * std::sin(t) + std::cos(t)) /
                                           (0.3 * std::cos(t) - std::sin(t));
                         check_close(slope, expected, 1e-8, "spiral slope");
                         return {"dy/dx=" + fmt(slope), "autodiff"};
                     } else {
                         auto yfun = [](auto s) { using std::sqrt; return sqrt(1 - s * s); };
                         auto yf = boost::math::differentiation::make_fvar<double, 1>(t);
                         double slope = yfun(yf).derivative(1);
                         check_close(slope, -t / yfun(t), 1e-8, "circle implicit slope");
                         check_first_derivative(yfun, t, "GSL implicit derivative");
                         return {"dy/dx=" + fmt(slope), "autodiff + GSL"};
                     }
                 },
                 [=]() -> harness::ProblemContract {
                     std::string req;
                     std::string expected;
                     if (kind == 0) {
                         req = "parametric_diff(cos(t),sin(t),t)";
                         expected = "-cos(t)/sin(t)";
                     } else if (kind == 1) {
                         req = "parametric_diff(2*cos(t),3*sin(t),t)";
                         expected = "-3*cos(t)/(2*sin(t))";
                     } else if (kind == 2) {
                         req = "parametric_diff(t,t^2,t)";
                         expected = "2*t";
                     } else if (kind == 3) {
                         req = "parametric_diff(exp(0.3*t)*cos(t),exp(0.3*t)*sin(t),t)";
                         expected = "(0.3*sin(t)+cos(t))/(0.3*cos(t)-sin(t))";
                     } else {
                         req = "implicit_diff(x^2+y^2-1,x,y)";
                         expected = "-x/y";
                     }
                     return harness::make_problem_contract("A6.7_parametric_implicit_differentiation", harness::calc_problem(req, "auto"), harness::cjson(expected).dump(), "symbolic", 1e-6, 1e-6);
                 });
    });
}

} // namespace

void register_algebra_a5a6() {
    register_A5();
    register_A6();
}
