// SPDX-License-Identifier: GPL-3.0-or-later
// algebra_a5a6 suite registration part 2.
#include "algebra_a5a6_helpers.hpp"

namespace {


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

void mb_algebra_a5a6_part2() {
    register_A6();
}

