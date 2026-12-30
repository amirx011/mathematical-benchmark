// SPDX-License-Identifier: GPL-3.0-or-later
#include "ode_common.hpp"

using namespace odeh;

namespace {

inline double b1_q4(double v) { return std::round(v * 10000.0) / 10000.0; }
inline std::string b1_ns(double v) { return harness::num_str(v, 12); }

harness::cjson b1_samples_explicit(const std::vector<double>& xs,
                                   const std::function<double(double)>& fn) {
    harness::cjson arr = harness::cjson::array();
    for (double x : xs) {
        harness::cjson s = harness::cjson::object();
        s["vars"] = harness::cjson::object({{"x", x}});
        s["value"] = harness::jsafe_num(fn(x));
        arr.push_back(s);
    }
    return arr;
}

// B1: First-order ODEs (220 tests)
void register_B1() {
    Adder ad(0);

    // B1.1 Separable equations: 40
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-b1-1-" + std::to_string(i));
        int kind = i % 3;
        if (kind == 0) {
            double a = rng.uniform_real(-1.5, 1.5);
            if (std::fabs(a) < 0.2) a = 0.7;
            double x0 = 0.0, y0 = rng.uniform_real(0.5, 2.0);
            auto y = [=](auto x) { using std::exp; return y0 * exp(a * (x * x - x0 * x0) / 2); };
            auto res = [=](double x, const std::array<double, 2>& d) { return d[1] - a * x * d[0]; };
            ad.add("B1.1_separable_equations", "easy",
                   "Solve separable ODE y'=a x y and verify residual + RK4",
                   "y'=" + fmt(a) + " x y, y(0)=" + fmt(y0), "exponential solution",
                   "Boost.Autodiff residual + Boost RK4 endpoint + GSL odeiv2",
                   [=]() -> Outcome {
                       verify_ode(y, res, x0, {y(x0), a * x0 * y(x0)}, {0.3, 0.7, 1.2}, "separable");
                       auto sys = [=](const State1& s, State1& ds, double t) { ds[0] = a * t * s[0]; };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 1.0, 500)[0];
                       check_close(num, y(1.0), 1e-7, "RK4 vs analytic");
                       double g = gsl_odeiv_f1([=](double t, double v) { return a * t * v; }, 0.0, y0, 1.0, 500);
                       check_close(g, y(1.0), 1e-7, "GSL rk4 vs analytic");
                       return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4 + GSL"};
                   },
                   [=]() -> harness::ProblemContract {
                       double ar = b1_q4(a), y0r = b1_q4(y0);
                       auto yr = [=](double x) {
                           using std::exp;
                           return y0r * exp(ar * (x * x) / 2.0);
                       };
                       std::string inp = "y' = (" + b1_ns(ar) + ")*x*y, y(0) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.1_separable_equations", harness::ode_problem(inp), b1_samples_explicit({0.2, 0.5, 0.9, 1.2}, yr).dump(), "symbolic_samples", 1e-4, 1e-4, false);
                   });
        } else if (kind == 1) {
            double a = rng.uniform_real(0.4, 2.0);
            double x0 = 0.0, y0 = rng.uniform_real(0.5, 2.0);
            auto y = [=](auto x) {
                using std::exp; using std::cos;
                return y0 * exp(-a * (cos(x) - cos(x0)));
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                return d[1] - a * std::sin(x) * d[0];
            };
            ad.add("B1.1_separable_equations", "easy",
                   "Solve separable ODE y'=a sin(x) y",
                   "y'=" + fmt(a) + " sin(x) y, y(0)=" + fmt(y0), "exp(-a(cos x - cos x0))",
                   "Boost.Autodiff residual + RK4 + GSL odeiv2",
                   [=]() -> Outcome {
                       verify_ode(y, res, x0, {y(x0), a * std::sin(x0) * y(x0)}, {0.4, 1.0, 2.0}, "separable trig");
                       auto sys = [=](const State1& s, State1& ds, double t) { ds[0] = a * std::sin(t) * s[0]; };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 1.5, 800)[0];
                       check_close(num, y(1.5), 1e-7, "RK4 vs analytic");
                       double g = gsl_odeiv_f1([=](double t, double v) { return a * std::sin(t) * v; }, 0.0, y0, 1.5, 800);
                       check_close(g, y(1.5), 1e-7, "GSL rk4 vs analytic");
                       return {"y(1.5)=" + fmt(y(1.5)), "autodiff + RK4 + GSL"};
                   },
                   [=]() -> harness::ProblemContract {
                       double ar = b1_q4(a), y0r = b1_q4(y0);
                       auto yr = [=](double x) {
                           using std::exp; using std::cos;
                           return y0r * exp(-ar * (cos(x) - 1.0));
                       };
                       std::string inp = "y' = (" + b1_ns(ar) + ")*sin(x)*y, y(0) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.1_separable_equations", harness::ode_problem(inp), b1_samples_explicit({0.2, 0.5, 0.9, 1.2}, yr).dump(), "symbolic_samples", 1e-4, 1e-4, false);
                   });
        } else {
            double a = double(rng.uniform_int(-2, 2));
            if (std::fabs(a) < 0.5) a = 1.0;
            double x0 = 0.0, y0 = rng.uniform_real(0.4, 1.2);
            auto y = [=](auto x) { return y0 / (1 - a * y0 * (x - x0)); };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x;
                return d[1] - a * d[0] * d[0];
            };
            ad.add("B1.1_separable_equations", "intermediate",
                   "Solve separable nonlinear ODE y'=a y^2",
                   "y'=" + fmt(a) + " y^2, y(0)=" + fmt(y0), "rational solution",
                   "Boost.Autodiff residual + RK4 + GSL odeiv2",
                   [=]() -> Outcome {
                       verify_ode(y, res, x0, {y0, a * y0 * y0}, {0.03, 0.08, 0.14}, "separable quadratic");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t;
                           ds[0] = a * s[0] * s[0];
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 0.1, 2000)[0];
                       check_close(num, y(0.1), 1e-7, "RK4 vs analytic");
                       double g = gsl_odeiv_f1([=](double t, double v) { (void)t; return a * v * v; }, 0.0, y0, 0.1, 2000);
                       check_close(g, y(0.1), 1e-7, "GSL rk4 vs analytic");
                       return {"y(0.1)=" + fmt(y(0.1)), "autodiff + RK4 + GSL"};
                   },
                   [=]() -> harness::ProblemContract {
                       double ar = b1_q4(a), y0r = b1_q4(y0);
                       auto yr = [=](double x) { return y0r / (1.0 - ar * y0r * x); };
                       std::string inp = "y' = (" + b1_ns(ar) + ")*y^2, y(0) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.1_separable_equations", harness::ode_problem(inp), b1_samples_explicit({0.02, 0.05, 0.09, 0.13}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        }
    });

    // B1.2 Linear first-order: 40
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-b1-2-" + std::to_string(i));
        int kind = i % 3;
        double a = rng.uniform_real(0.4, 1.6);
        if (i % 5 == 0) a = -a;
        double b = double(rng.uniform_int(-3, 3));
        if (std::fabs(b) < 1.0) b = 1.5;
        double x0 = 0.0, y0 = rng.uniform_real(0.5, 1.5);
        if (kind == 0) {
            auto y = [=](auto x) {
                using std::exp;
                return -b / a + (y0 + b / a) * exp(a * (x - x0));
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x;
                return d[1] - (a * d[0] + b);
            };
            ad.add("B1.2_first_order_linear", "easy",
                   "Solve linear ODE y'=a y + b",
                   "y'=" + fmt(a) + " y + " + fmt(b) + ", y(0)=" + fmt(y0),
                   "steady-state + exponential", "Boost.Autodiff residual + RK4 + GSL",
                   [=]() -> Outcome {
                       verify_ode(y, res, x0, {y0, a * y0 + b}, {0.25, 0.6, 1.1}, "linear constant");
                       auto sys = [=](const State1& s, State1& ds, double t) { (void)t; ds[0] = a * s[0] + b; };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 1.0, 500)[0];
                       check_close(num, y(1.0), 1e-7, "RK4");
                       double g = gsl_odeiv_f1([=](double t, double v) { (void)t; return a * v + b; }, 0.0, y0, 1.0, 500);
                       check_close(g, y(1.0), 1e-7, "GSL");
                       return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4 + GSL"};
                   },
                   [=]() -> harness::ProblemContract {
                       double ar = b1_q4(a), br = b1_q4(b), y0r = b1_q4(y0);
                       auto yr = [=](double x) {
                           using std::exp;
                           return -br / ar + (y0r + br / ar) * exp(ar * x);
                       };
                       std::string inp = "y' = (" + b1_ns(ar) + ")*y + (" + b1_ns(br) + "), y(0) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.2_first_order_linear", harness::ode_problem(inp), b1_samples_explicit({0.2, 0.5, 0.9, 1.2}, yr).dump(), "symbolic_samples", 1e-4, 1e-4, false);
                   });
        } else if (kind == 1) {
            auto yp = [=](double x) { return -(b / a) * x - b / (a * a); };
            auto y = [=](auto x) {
                using std::exp;
                return -(b / a) * x - b / (a * a) + (y0 - yp(x0)) * exp(a * (x - x0));
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                return d[1] - (a * d[0] + b * x);
            };
            ad.add("B1.2_first_order_linear", "intermediate",
                   "Solve linear ODE y'=a y + b x with polynomial particular solution",
                   "y'=" + fmt(a) + " y + " + fmt(b) + " x, y(0)=" + fmt(y0),
                   "linear particular + exponential", "Boost.Autodiff residual + RK4 + GSL",
                   [=]() -> Outcome {
                       verify_ode(y, res, x0, {y0, a * y0}, {0.3, 0.8, 1.2}, "linear x");
                       auto sys = [=](const State1& s, State1& ds, double t) { ds[0] = a * s[0] + b * t; };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 1.0, 500)[0];
                       check_close(num, y(1.0), 1e-7, "RK4");
                       double g = gsl_odeiv_f1([=](double t, double v) { return a * v + b * t; }, 0.0, y0, 1.0, 500);
                       check_close(g, y(1.0), 1e-7, "GSL");
                       return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4 + GSL"};
                   },
                   [=]() -> harness::ProblemContract {
                       double ar = b1_q4(a), br = b1_q4(b), y0r = b1_q4(y0);
                       auto yr = [=](double x) {
                           using std::exp;
                           return -(br / ar) * x - br / (ar * ar) +
                                  (y0r + br / (ar * ar)) * exp(ar * x);
                       };
                       std::string inp = "y' = (" + b1_ns(ar) + ")*y + (" + b1_ns(br) + ")*x, y(0) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.2_first_order_linear", harness::ode_problem(inp), b1_samples_explicit({0.2, 0.5, 0.9, 1.2}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else {
            double c = rng.uniform_real(0.8, 2.2);
            double den = a * a + c * c;
            double A = -a * b / den, B = -b * c / den;
            auto yp = [=](double x) { return A * std::sin(c * x) + B * std::cos(c * x); };
            auto y = [=](auto x) {
                using std::sin; using std::cos; using std::exp;
                return A * sin(c * x) + B * cos(c * x) + (y0 - yp(x0)) * exp(a * (x - x0));
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                return d[1] - (a * d[0] + b * std::sin(c * x));
            };
            ad.add("B1.2_first_order_linear", "intermediate",
                   "Solve linear ODE y'=a y + b sin(c x)",
                   "y'=" + fmt(a) + " y + " + fmt(b) + " sin(" + fmt(c) + "x)",
                   "sinusoidal particular + exponential", "Boost.Autodiff residual + RK4 + GSL",
                   [=]() -> Outcome {
                       verify_ode(y, res, x0, {y0, a * y0 + b * std::sin(c * x0)},
                                  {0.4, 0.9, 1.4}, "linear sin");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           ds[0] = a * s[0] + b * std::sin(c * t);
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 1.0, 800)[0];
                       check_close(num, y(1.0), 1e-7, "RK4");
                       double g = gsl_odeiv_f1([=](double t, double v) {
                           return a * v + b * std::sin(c * t);
                       }, 0.0, y0, 1.0, 800);
                       check_close(g, y(1.0), 1e-7, "GSL");
                       return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4 + GSL"};
                   },
                   [=]() -> harness::ProblemContract {
                       double ar = b1_q4(a), br = b1_q4(b), cr = b1_q4(c), y0r = b1_q4(y0);
                       double den = ar * ar + cr * cr;
                       double A = -ar * br / den, B = -br * cr / den;
                       auto yr = [=](double x) {
                           using std::sin; using std::cos; using std::exp;
                           return A * sin(cr * x) + B * cos(cr * x) + (y0r - B) * exp(ar * x);
                       };
                       std::string inp = "y' = (" + b1_ns(ar) + ")*y + (" + b1_ns(br) +
                                         ")*sin((" + b1_ns(cr) + ")*x), y(0) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.2_first_order_linear", harness::ode_problem(inp), b1_samples_explicit({0.2, 0.5, 0.9, 1.2}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        }
    });

    // B1.3 Homogeneous equations: 30
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b1-3-" + std::to_string(i));
        int n = 2 + (i % 3);
        double c = double(rng.uniform_int(-3, 3));
        if (std::fabs(c) < 0.5) c = 1.0;
        double x0 = 1.0, y0 = rng.uniform_real(0.6, 2.2);
        double K = (y0 - c / (1.0 - n) * x0);
        auto y = [=](auto x) {
            using std::pow;
            return K * pow(x, n) + c / (1.0 - n) * x;
        };
        auto res = [=](double x, const std::array<double, 2>& d) {
            return d[1] - (n * d[0] / x + c);
        };
        ad.add("B1.3_homogeneous_equations", "intermediate",
               "Solve homogeneous ODE y'=n y/x + c",
               "y'=" + std::to_string(n) + " y/x + " + fmt(c) + ", y(1)=" + fmt(y0),
               "K x^n + c x/(1-n)", "Boost.Autodiff residual + RK4 + GSL",
               [=]() -> Outcome {
                   verify_ode(y, res, x0, {y0, n * y0 / x0 + c}, {1.2, 1.5, 1.9}, "homogeneous");
                   auto sys = [=](const State1& s, State1& ds, double t) { ds[0] = n * s[0] / t + c; };
                   double num = rk4_integrate(sys, State1{y0}, 1.0, 2.0, 500)[0];
                   check_close(num, y(2.0), 1e-7, "RK4");
                   double g = gsl_odeiv_f1([=](double t, double v) { return n * v / t + c; }, 1.0, y0, 2.0, 500);
                   check_close(g, y(2.0), 1e-7, "GSL");
                   return {"y(2)=" + fmt(y(2.0)), "autodiff + RK4 + GSL"};
               },
               [=]() -> harness::ProblemContract {
                   double cr = b1_q4(c), y0r = b1_q4(y0);
                   double K = y0r - cr / (1.0 - n);
                   auto yr = [=](double x) {
                       using std::pow;
                       return K * pow(x, n) + cr / (1.0 - n) * x;
                   };
                   std::string inp = "y' = (" + std::to_string(n) + ")*y/x + (" + b1_ns(cr) +
                                     "), y(1) = " + b1_ns(y0r);
                   return harness::make_problem_contract("B1.3_homogeneous_equations", harness::ode_problem(inp), b1_samples_explicit({1.2, 1.5, 1.8, 2.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B1.4 Exact equations: 30
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b1-4-" + std::to_string(i));
        int kind = i % 3;
        if (kind == 0) {
            double a = rng.uniform_real(0.5, 2.0), b = rng.uniform_real(0.5, 2.0);
            double x0 = 0.8, y0 = 1.6;
            auto y = [=](auto x) {
                using std::sqrt;
                return sqrt(y0 * y0 + (a / b) * (x0 * x0 - x * x));
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                return d[1] + (a * x) / (b * d[0]);
            };
            ad.add("B1.4_exact_equations", "intermediate",
                   "Solve exact ODE from potential F=a x^2 + b y^2",
                   "y'=-(a x)/(b y), a=" + fmt(a) + ", b=" + fmt(b),
                   "level curve y(x)=sqrt(...)", "Boost.Autodiff residual + potential check + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.4, {y(0.4), -(a * 0.4) / (b * y(0.4))},
                                  {0.6, 0.9, 1.0}, "exact quadratic");
                       double C0 = a * 0.4 * 0.4 + b * y(0.4) * y(0.4);
                       for (double x : {0.6, 0.9, 1.0}) {
                           check_close(a * x * x + b * y(x) * y(x), C0, 1e-9, "potential constant");
                       }
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           ds[0] = -(a * t) / (b * s[0]);
                       };
                       double num = rk4_integrate(sys, State1{y(0.4)}, 0.4, 1.0, 600)[0];
                       check_close(num, y(1.0), 1e-7, "RK4");
                       return {"y(1)=" + fmt(y(1.0)), "potential + residual + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       double ar = b1_q4(a), br = b1_q4(b), y0r = 1.6;
                       auto yr = [=](double x) {
                           using std::sqrt;
                           return sqrt(y0r * y0r + (ar / br) * (0.8 * 0.8 - x * x));
                       };
                       std::string inp = "y' = -(" + b1_ns(ar) + "*x)/(" + b1_ns(br) +
                                         "*y), y(0.8) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.4_exact_equations", harness::ode_problem(inp), b1_samples_explicit({0.3, 0.5, 0.7, 0.9}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else if (kind == 1) {
            int m = 1 + (i % 3);
            double x0 = 1.0, y0 = rng.uniform_real(0.5, 2.0);
            auto y = [=](auto x) {
                using std::pow;
                return y0 * pow(x0 / x, m);
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                return d[1] + m * d[0] / x;
            };
            ad.add("B1.4_exact_equations", "intermediate",
                   "Solve exact ODE from potential F=x^m y",
                   "y'=-" + std::to_string(m) + " y/x, y(1)=" + fmt(y0),
                   "y0 x0^m / x^m", "Boost.Autodiff residual + potential + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, x0, {y0, -m * y0 / x0}, {1.2, 1.6, 2.2}, "exact power");
                       double C0 = y0 * std::pow(x0, m);
                       for (double x : {1.2, 1.6, 2.2})
                           check_close(std::pow(x, m) * y(x), C0, 1e-7, "F constant");
                       auto sys = [=](const State1& s, State1& ds, double t) { ds[0] = -m * s[0] / t; };
                       double num = rk4_integrate(sys, State1{y0}, 1.0, 2.2, 600)[0];
                       check_close(num, y(2.2), 1e-7, "RK4");
                       return {"y(2.2)=" + fmt(y(2.2)), "potential + residual + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       double y0r = b1_q4(y0);
                       auto yr = [=](double x) {
                           using std::pow;
                           return y0r * pow(1.0 / x, m);
                       };
                       std::string inp = "y' = -(" + std::to_string(m) + ")*y/x, y(1) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.4_exact_equations", harness::ode_problem(inp), b1_samples_explicit({1.2, 1.6, 2.0, 2.2}, yr).dump(), "symbolic_samples", 1e-4, 1e-4, false);
                   });
        } else {
            double k = rng.uniform_real(0.4, 1.5);
            double x0 = 0.0, y0 = 2.0;
            auto y = [=](auto x) {
                using std::sqrt;
                return sqrt(y0 * y0 - (x - x0) / k);
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x;
                return d[1] + 1.0 / (2.0 * k * d[0]);
            };
            ad.add("B1.4_exact_equations", "intermediate",
                   "Solve exact ODE from potential F=x + k y^2",
                   "y'=-1/(2ky), k=" + fmt(k), "sqrt(y0^2 - x/k)",
                   "Boost.Autodiff residual + potential + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {y0, -1.0 / (2 * k * y0)}, {0.5, 1.0, 1.5}, "exact linear potential");
                       double C0 = k * y0 * y0;
                       for (double x : {0.5, 1.0, 1.5})
                           check_close(x + k * y(x) * y(x), C0, 1e-9, "F constant");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t;
                           ds[0] = -1.0 / (2 * k * s[0]);
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 1.5, 600)[0];
                       check_close(num, y(1.5), 1e-7, "RK4");
                       return {"y(1.5)=" + fmt(y(1.5)), "potential + residual + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       double kr = b1_q4(k), y0r = 2.0;
                       auto yr = [=](double x) {
                           using std::sqrt;
                           return sqrt(y0r * y0r - x / kr);
                       };
                       std::string inp = "y' = -1/(2*" + b1_ns(kr) + "*y), y(0) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.4_exact_equations", harness::ode_problem(inp), b1_samples_explicit({0.2, 0.6, 1.0, 1.4}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        }
    });

    // B1.5 Integrating factor: 25
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-b1-5-" + std::to_string(i));
        int a = 1 + (i % 3);
        int c = 1 + (i % 4);
        double b = double(rng.uniform_int(-3, 3));
        if (std::fabs(b) < 0.5) b = 1.0;
        double x0 = 1.0, y0 = rng.uniform_real(0.5, 2.0);
        double C = y0 - b / (a + c + 1.0);
        auto y = [=](auto x) {
            using std::pow;
            return pow(x, -a) * (C + b / (a + c + 1.0) * pow(x, a + c + 1.0));
        };
        auto res = [=](double x, const std::array<double, 2>& d) {
            return d[1] + (a / x) * d[0] - b * std::pow(x, c);
        };
        ad.add("B1.5_integrating_factor", "intermediate",
               "Solve linear ODE y' + (a/x)y = b x^c by integrating factor x^a",
               "y'+" + std::to_string(a) + "/x y = " + fmt(b) + " x^" + std::to_string(c),
               "x^-a (C + b x^(a+c+1)/(a+c+1))", "Boost.Autodiff residual + RK4 + GSL",
               [=]() -> Outcome {
                   verify_ode(y, res, x0, {y0, -a * y0 + b * std::pow(x0, c)},
                              {1.2, 1.6, 2.0}, "integrating factor");
                   auto sys = [=](const State1& s, State1& ds, double t) {
                       ds[0] = -(a / t) * s[0] + b * std::pow(t, c);
                   };
                   double num = rk4_integrate(sys, State1{y0}, 1.0, 2.0, 600)[0];
                   check_close(num, y(2.0), 1e-7, "RK4");
                   double g = gsl_odeiv_f1([=](double t, double v) {
                       return -(a / t) * v + b * std::pow(t, c);
                   }, 1.0, y0, 2.0, 600);
                   check_close(g, y(2.0), 1e-7, "GSL");
                   return {"y(2)=" + fmt(y(2.0)), "autodiff + RK4 + GSL"};
               },
               [=]() -> harness::ProblemContract {
                   double br = b1_q4(b), y0r = b1_q4(y0);
                   double C = y0r - br / (a + c + 1.0);
                   auto yr = [=](double x) {
                       using std::pow;
                       return pow(x, -a) * (C + br / (a + c + 1.0) * pow(x, a + c + 1.0));
                   };
                   std::string inp = "y' + (" + std::to_string(a) + "/x)*y = (" + b1_ns(br) +
                                     ")*x^" + std::to_string(c) + ", y(1) = " + b1_ns(y0r);
                   return harness::make_problem_contract("B1.5_integrating_factor", harness::ode_problem(inp), b1_samples_explicit({1.2, 1.5, 1.8, 2.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B1.6 Bernoulli equations: 25
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-b1-6-" + std::to_string(i));
        int k = (i % 2 == 0) ? 2 : 3;
        double r = rng.uniform_real(0.4, 1.4);
        double K = rng.uniform_real(2.0, 5.0);
        double y0 = rng.uniform_real(0.2, 0.8) * K;
        double x0 = 0.0;
        if (k == 2) {
            auto y = [=](auto x) {
                using std::exp;
                return K / (1 + (K / y0 - 1) * exp(-r * (x - x0)));
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x;
                return d[1] - (r * d[0] - (r / K) * d[0] * d[0]);
            };
            ad.add("B1.6_bernoulli_equations", "intermediate",
                   "Solve logistic Bernoulli ODE y'=r y - (r/K)y^2",
                   "r=" + fmt(r) + ", K=" + fmt(K) + ", y(0)=" + fmt(y0),
                   "K/(1+(K/y0-1)e^-rx)", "Boost.Autodiff residual + RK4 + GSL",
                   [=]() -> Outcome {
                       double yp0 = r * y0 - (r / K) * y0 * y0;
                       verify_ode(y, res, x0, {y0, yp0}, {0.5, 1.2, 2.0}, "logistic");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t;
                           ds[0] = r * s[0] - (r / K) * s[0] * s[0];
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 2.0, 1000)[0];
                       check_close(num, y(2.0), 1e-6, "RK4");
                       double g = gsl_odeiv_f1([=](double t, double v) {
                           (void)t;
                           return r * v - (r / K) * v * v;
                       }, 0.0, y0, 2.0, 1000);
                       check_close(g, y(2.0), 1e-6, "GSL");
                       return {"y(2)=" + fmt(y(2.0)), "autodiff + RK4 + GSL"};
                   },
                   [=]() -> harness::ProblemContract {
                       double rr = b1_q4(r), Kr = b1_q4(K), y0r = b1_q4(y0);
                       double c2 = b1_q4(rr / Kr);
                       double Keff = rr / c2;
                       auto yr = [=](double x) {
                           using std::exp;
                           return Keff / (1.0 + (Keff / y0r - 1.0) * exp(-rr * x));
                       };
                       std::string inp = "y' = (" + b1_ns(rr) + ")*y - (" + b1_ns(c2) +
                                         ")*y^2, y(0) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.6_bernoulli_equations", harness::ode_problem(inp), b1_samples_explicit({0.3, 0.8, 1.3, 1.8}, yr).dump(), "symbolic_samples", 1e-4, 1e-4, false);
                   });
        } else {
            double B = r / (K * K);
            auto y = [=](auto x) {
                using std::exp; using std::sqrt;
                auto u = B / r + (1.0 / (y0 * y0) - B / r) * exp(-2 * r * (x - x0));
                return 1.0 / sqrt(u);
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x;
                return d[1] - (r * d[0] - B * d[0] * d[0] * d[0]);
            };
            ad.add("B1.6_bernoulli_equations", "advanced",
                   "Solve cubic Bernoulli ODE y'=r y - (r/K^2) y^3",
                   "r=" + fmt(r) + ", K=" + fmt(K) + ", y(0)=" + fmt(y0),
                   "u=y^-2 linear solution", "Boost.Autodiff residual + RK4 + GSL",
                   [=]() -> Outcome {
                       double yp0 = r * y0 - B * y0 * y0 * y0;
                       verify_ode(y, res, x0, {y0, yp0}, {0.5, 1.2, 2.0}, "bernoulli cubic");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t;
                           ds[0] = r * s[0] - B * s[0] * s[0] * s[0];
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 2.0, 1500)[0];
                       check_close(num, y(2.0), 1e-6, "RK4");
                       double g = gsl_odeiv_f1([=](double t, double v) {
                           (void)t;
                           return r * v - B * v * v * v;
                       }, 0.0, y0, 2.0, 1500);
                       check_close(g, y(2.0), 1e-6, "GSL");
                       return {"y(2)=" + fmt(y(2.0)), "autodiff + RK4 + GSL"};
                   },
                   [=]() -> harness::ProblemContract {
                       double rr = b1_q4(r), Kr = b1_q4(K), y0r = b1_q4(y0);
                       double c3 = b1_q4(rr / (Kr * Kr));
                       auto yr = [=](double x) {
                           using std::exp; using std::sqrt;
                           double u = c3 / rr + (1.0 / (y0r * y0r) - c3 / rr) * exp(-2.0 * rr * x);
                           return 1.0 / sqrt(u);
                       };
                       std::string inp = "y' = (" + b1_ns(rr) + ")*y - (" + b1_ns(c3) +
                                         ")*y^3, y(0) = " + b1_ns(y0r);
                       return harness::make_problem_contract("B1.6_bernoulli_equations", harness::ode_problem(inp), b1_samples_explicit({0.3, 0.8, 1.3, 1.8}, yr).dump(), "symbolic_samples", 1e-4, 1e-4, false);
                   });
        }
    });

    // B1.7 Initial value problems with independent numerical cross-check: 30
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b1-7-" + std::to_string(i));
        double a = double(rng.uniform_int(-2, 2));
        if (std::fabs(a) < 0.5) a = 1.0;
        double c = (i % 2 == 0) ? rng.uniform_real(0.5, 1.5) : rng.uniform_real(-1.5, -0.4);
        if (std::fabs(a - c) < 0.2) c = a + 0.8;
        double b = double(rng.uniform_int(-2, 2));
        if (std::fabs(b) < 0.5) b = 1.0;
        double x0 = 0.0, y0 = rng.uniform_real(0.4, 1.6);
        double yp0 = b / (c - a);
        auto y = [=](auto x) {
            using std::exp;
            return yp0 * exp(c * x) + (y0 - yp0) * exp(a * (x - x0));
        };
        auto res = [=](double x, const std::array<double, 2>& d) {
            using std::exp;
            return d[1] - (a * d[0] + b * exp(c * x));
        };
        ad.add("B1.7_initial_value_problems", "intermediate",
               "Solve IVP y'=a y + b exp(c x) and validate with two numerical integrators",
               "y'=" + fmt(a) + " y + " + fmt(b) + " exp(" + fmt(c) + "x), y(0)=" + fmt(y0),
               "analytic IVP solution", "Boost.Autodiff residual + Boost RK4 + GSL odeiv2",
               [=]() -> Outcome {
                   verify_ode(y, res, x0, {y0, a * y0 + b}, {0.3, 0.6, 0.9}, "ivp exp");
                   auto sys = [=](const State1& s, State1& ds, double t) {
                       ds[0] = a * s[0] + b * std::exp(c * t);
                   };
                   double num = rk4_integrate(sys, State1{y0}, 0.0, 1.0, 800)[0];
                   check_close(num, y(1.0), 1e-7, "RK4");
                   double g = gsl_odeiv_f1([=](double t, double v) {
                       return a * v + b * std::exp(c * t);
                   }, 0.0, y0, 1.0, 800);
                   check_close(g, y(1.0), 1e-7, "GSL odeiv2");
                   return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4 + GSL"};
               },
               [=]() -> harness::ProblemContract {
                   double ar = b1_q4(a), br = b1_q4(b), cr = b1_q4(c), y0r = b1_q4(y0);
                   double yp0 = br / (cr - ar);
                   auto yr = [=](double x) {
                       using std::exp;
                       return yp0 * exp(cr * x) + (y0r - yp0) * exp(ar * x);
                   };
                   std::string inp = "y' = (" + b1_ns(ar) + ")*y + (" + b1_ns(br) +
                                     ")*exp((" + b1_ns(cr) + ")*x), y(0) = " + b1_ns(y0r);
                   return harness::make_problem_contract("B1.7_initial_value_problems", harness::ode_problem(inp), b1_samples_explicit({0.2, 0.5, 0.8, 1.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });
}

} // namespace

void register_ode_b1() {
    register_B1();
    if (harness::Registry::instance().test_count() < 220)
        throw std::runtime_error("B1 registration failed");
}
