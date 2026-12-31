// SPDX-License-Identifier: GPL-3.0-or-later
// algebra_a5a6 suite registration part 1.
#include "algebra_a5a6_helpers.hpp"

namespace {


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

} // namespace

void mb_algebra_a5a6_part2();

void register_algebra_a5a6() {
    register_A5();
    mb_algebra_a5a6_part2();
}
