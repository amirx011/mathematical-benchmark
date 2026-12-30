// SPDX-License-Identifier: GPL-3.0-or-later
#include "ode_common.hpp"

using namespace odeh;

namespace {

harness::cjson b5_samples_explicit(const std::vector<double>& xs,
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

// B5: Nonlinear ODEs (120 tests)
void register_B5() {
    Adder ad(660);

    // B5.1 Separable nonlinear autonomous: 30
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b5-1-" + std::to_string(i));
        int kind = i % 3;
        if (kind == 0) {
            double r = rng.uniform_real(0.4, 1.5);
            double K = rng.uniform_real(1.5, 4.0);
            double y0 = 0.2 * K;
            auto y = [=](auto x) {
                using std::exp;
                return K / (1 + (K / y0 - 1) * exp(-r * x));
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x;
                return d[1] - r * d[0] * (1 - d[0] / K);
            };
            ad.add("B5.1_nonlinear_autonomous", "intermediate",
                   "Solve autonomous logistic ODE",
                   "r=" + fmt(r) + ", K=" + fmt(K), "K/(1+(K/y0-1)e^{-r x})",
                   "Boost.Autodiff residual + RK4 + GSL",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {y0, r * y0 * (1 - y0 / K)},
                                  {0.4, 1.0, 2.0}, "logistic autonomous");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t;
                           ds[0] = r * s[0] * (1 - s[0] / K);
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 2.0, 1000)[0];
                       check_close(num, y(2.0), 1e-6, "RK4");
                       double g = gsl_odeiv_f1([=](double t, double v) {
                           (void)t;
                           return r * v * (1 - v / K);
                       }, 0.0, y0, 2.0, 1000);
                       check_close(g, y(2.0), 1e-6, "GSL");
                       return {"y(2)=" + fmt(y(2.0)), "autodiff + RK4 + GSL"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) {
                           using std::exp;
                           return K / (1 + (K / y0 - 1) * exp(-r * x));
                       };
                       std::string inp = "y' = (" + harness::num_str(r) + ")*y*(1 - y/(" +
                                         harness::num_str(K) + ")), y(0) = " + harness::num_str(y0);
                       return harness::make_problem_contract("B5.1_nonlinear_autonomous", harness::ode_problem(inp), b5_samples_explicit({0.4, 1.0, 2.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else if (kind == 1) {
            double k = rng.uniform_real(0.3, 1.0);
            double y0 = rng.uniform_real(1.5, 2.5);
            // y = (sqrt(y0) - k x/2)^2
            auto y = [=](auto x) {
                using std::sqrt;
                auto s = sqrt(y0) - k * x / 2;
                return s * s;
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x;
                return d[1] + k * std::sqrt(d[0]);
            };
            ad.add("B5.1_nonlinear_autonomous", "intermediate",
                   "Solve fractional-power ODE y'=-k sqrt(y)",
                   "k=" + fmt(k) + ", y(0)=" + fmt(y0), "(sqrt(y0)-kx/2)^2",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {y0, -k * std::sqrt(y0)}, {0.2, 0.5, 0.9}, "sqrt ode");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t;
                           ds[0] = -k * std::sqrt(s[0]);
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 1.0, 1000)[0];
                       check_close(num, y(1.0), 1e-6, "RK4");
                       return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) {
                           using std::sqrt;
                           auto sv = sqrt(y0) - k * x / 2.0;
                           return sv * sv;
                       };
                       std::string inp = "y' = -(" + harness::num_str(k) + ")*sqrt(y), y(0) = " +
                                         harness::num_str(y0);
                       return harness::make_problem_contract("B5.1_nonlinear_autonomous", harness::ode_problem(inp), b5_samples_explicit({0.2, 0.5, 0.9}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else {
            double a = rng.uniform_real(0.4, 1.4);
            double y0 = rng.uniform_real(0.6, 2.0);
            auto y = [=](auto x) { return y0 / (1 + a * y0 * x); };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x;
                return d[1] + a * d[0] * d[0];
            };
            ad.add("B5.1_nonlinear_autonomous", "intermediate",
                   "Solve quadratic decay ODE y'=-a y^2",
                   "a=" + fmt(a) + ", y(0)=" + fmt(y0), "y0/(1+a y0 x)",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {y0, -a * y0 * y0}, {0.3, 0.8, 1.4}, "quadratic decay");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t;
                           ds[0] = -a * s[0] * s[0];
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 1.5, 1000)[0];
                       check_close(num, y(1.5), 1e-6, "RK4");
                       return {"y(1.5)=" + fmt(y(1.5)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) { return y0 / (1.0 + a * y0 * x); };
                       std::string inp = "y' = -(" + harness::num_str(a) + ")*y^2, y(0) = " +
                                         harness::num_str(y0);
                       return harness::make_problem_contract("B5.1_nonlinear_autonomous", harness::ode_problem(inp), b5_samples_explicit({0.3, 0.8, 1.4}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        }
    });

    // B5.2 Riccati equations: 25
    harness::lazy_loop("ode", 15, [=](int i) mutable {
        Rng rng = rng_for("ode-b5-2-" + std::to_string(i));
        if (i < 10) {
            double y0 = rng.uniform_real(-1.0, 1.0);
            double c = std::atan(y0);
            auto y = [=](auto x) { using std::tan; return tan(x + c); };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x; return d[1] - (1 + d[0] * d[0]);
            };
            ad.add("B5.2_riccati_equations", "advanced",
                   "Solve Riccati ODE y'=1+y^2",
                   "y(0)=" + fmt(y0), "tan(x+atan y0)",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {y0, 1 + y0 * y0}, {0.1, 0.3, 0.5}, "riccati 1+y^2");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t; ds[0] = 1 + s[0] * s[0];
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 0.5, 800)[0];
                       check_close(num, y(0.5), 1e-6, "RK4");
                       return {"y(0.5)=" + fmt(y(0.5)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) { using std::tan; return tan(x + std::atan(y0)); };
                       std::string inp = "y' = 1 + y^2, y(0) = " + harness::num_str(y0);
                       return harness::make_problem_contract("B5.2_riccati_equations", harness::ode_problem(inp), b5_samples_explicit({0.1, 0.3, 0.5}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else if (i < 12) {
            double a = 0.4 + 0.15 * (i % 4);
            double sa = std::sqrt(a);
            double y0 = rng.uniform_real(-0.5, 0.5);
            double c = std::atan(y0 / sa);
            auto y = [=](auto x) { using std::tan; return sa * tan(sa * x + c); };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x; return d[1] - (a + d[0] * d[0]);
            };
            ad.add("B5.2_riccati_equations", "advanced",
                   "Solve Riccati ODE y'=a+y^2",
                   "a=" + fmt(a) + ", y(0)=" + fmt(y0), "sqrt(a) tan(sqrt(a)x + c)",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {y0, a + y0 * y0}, {0.1, 0.25, 0.4}, "riccati a+y^2");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t; ds[0] = a + s[0] * s[0];
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 0.4, 800)[0];
                       check_close(num, y(0.4), 1e-6, "RK4");
                       return {"y(0.4)=" + fmt(y(0.4)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) {
                           using std::tan;
                           double sr = std::sqrt(a);
                           return sr * tan(sr * x + std::atan(y0 / sr));
                       };
                       std::string inp = "y' = (" + harness::num_str(a) + ") + y^2, y(0) = " +
                                         harness::num_str(y0);
                       return harness::make_problem_contract("B5.2_riccati_equations", harness::ode_problem(inp), b5_samples_explicit({0.1, 0.25, 0.4}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else {
            double y0 = rng.uniform_real(-0.8, 0.8);
            double c = std::atanh(y0);
            auto y = [=](auto x) { using std::tanh; return tanh(x + c); };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x; return d[1] - (1 - d[0] * d[0]);
            };
            ad.add("B5.2_riccati_equations", "advanced",
                   "Solve Riccati ODE y'=1-y^2",
                   "y(0)=" + fmt(y0), "tanh(x+atanh y0)",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {y0, 1 - y0 * y0}, {0.2, 0.6, 1.0}, "riccati 1-y^2");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t; ds[0] = 1 - s[0] * s[0];
                       };
                       double num = rk4_integrate(sys, State1{y0}, 0.0, 1.0, 1000)[0];
                       check_close(num, y(1.0), 1e-6, "RK4");
                       return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) { using std::tanh; return tanh(x + std::atanh(y0)); };
                       std::string inp = "y' = 1 - y^2, y(0) = " + harness::num_str(y0);
                       return harness::make_problem_contract("B5.2_riccati_equations", harness::ode_problem(inp), b5_samples_explicit({0.2, 0.6, 1.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        }
    });

    // B5.3 Nonlinear conservative analytic solutions: 25
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-b5-3-" + std::to_string(i));
        double c = 1.6 + 0.2 * (i % 4);
        double A = rng.uniform_real(0.5, 1.5);
        if (i % 2 == 0) {
            auto y = [=](auto x) { return A / (c - x); };
            auto res = [=](double x, const std::array<double, 3>& d) {
                (void)x;
                return d[2] - (2.0 / (A * A)) * d[0] * d[0] * d[0];
            };
            ad.add("B5.3_nonlinear_second_order", "advanced",
                   "Solve nonlinear ODE y''=(2/A^2)y^3",
                   "A=" + fmt(A) + ", c=" + fmt(c), "A/(c-x)",
                   "Boost.Autodiff order-2 residual + RK4",
                   [=]() -> Outcome {
                       double y0 = A / c, yp0 = A / (c * c);
                       verify_ode(y, res, 0.0, {y0, yp0}, {0.2, 0.5, 0.8}, "nonlinear cubic");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           (void)t;
                           ds[0] = s[1];
                           ds[1] = (2.0 / (A * A)) * s[0] * s[0] * s[0];
                       };
                       double num = rk4_integrate(sys, State2{y0, yp0}, 0.0, 0.8, 1200)[0];
                       check_close(num, y(0.8), 1e-6, "RK4");
                       return {"y(0.8)=" + fmt(y(0.8)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) { return A / (c - x); };
                       double y0v = A / c, yp0v = A / (c * c);
                       std::string inp = "y'' = (2/(" + harness::num_str(A) + ")^2)*y^3, y(0) = " +
                                         harness::num_str(y0v) + ", y'(0) = " + harness::num_str(yp0v);
                       return harness::make_problem_contract("B5.3_nonlinear_second_order", harness::ode_problem(inp), b5_samples_explicit({0.2, 0.5, 0.8}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false, false, true);
                   });
        } else {
            double AA = 0.5 + 0.1 * (i % 6);
            auto y = [=](auto x) { return AA / ((c - x) * (c - x)); };
            auto res = [=](double x, const std::array<double, 3>& d) {
                (void)x;
                return d[2] - (6.0 / AA) * d[0] * d[0];
            };
            ad.add("B5.3_nonlinear_second_order", "advanced",
                   "Solve nonlinear ODE y''=(6/A)y^2",
                   "A=" + fmt(AA) + ", c=" + fmt(c), "A/(c-x)^2",
                   "Boost.Autodiff order-2 residual + RK4",
                   [=]() -> Outcome {
                       double y0 = AA / (c * c), yp0 = 2 * AA / (c * c * c);
                       verify_ode(y, res, 0.0, {y0, yp0}, {0.2, 0.5, 0.8}, "nonlinear quadratic");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           (void)t;
                           ds[0] = s[1];
                           ds[1] = (6.0 / AA) * s[0] * s[0];
                       };
                       double num = rk4_integrate(sys, State2{y0, yp0}, 0.0, 0.8, 1200)[0];
                       check_close(num, y(0.8), 1e-6, "RK4");
                       return {"y(0.8)=" + fmt(y(0.8)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) { return AA / ((c - x) * (c - x)); };
                       double y0v = AA / (c * c), yp0v = 2 * AA / (c * c * c);
                       std::string inp = "y'' = (6/(" + harness::num_str(AA) + "))*y^2, y(0) = " +
                                         harness::num_str(y0v) + ", y'(0) = " + harness::num_str(yp0v);
                       return harness::make_problem_contract("B5.3_nonlinear_second_order", harness::ode_problem(inp), b5_samples_explicit({0.2, 0.5, 0.8}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false, false, true);
                   });
        }
    });

    // B5.4 Nonlinear pendulum energy conservation: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b5-4-" + std::to_string(i));
        double omega = 0.8 + 0.15 * (i % 5);
        double theta0 = rng.uniform_real(0.2, 1.2);
        double v0 = rng.uniform_real(-0.3, 0.3);
        double T = 2.0 + 0.2 * (i % 4);
        ad.add("B5.4_pendulum_energy", "advanced",
               "Integrate nonlinear pendulum theta'' + omega^2 sin(theta)=0 and verify energy",
               "omega=" + fmt(omega) + ", theta0=" + fmt(theta0) + ", v0=" + fmt(v0),
               "conserved energy E=0.5 v^2 - omega^2 cos(theta)",
               "Boost.Odeint DOPRI5 adaptive integration + energy invariant",
               [=]() -> Outcome {
                   auto sys = [=](const State2& s, State2& ds, double t) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = -omega * omega * std::sin(s[0]);
                   };
                   double E0 = 0.5 * v0 * v0 - omega * omega * std::cos(theta0);
                   State2 s = dopri_integrate(sys, State2{theta0, v0}, 0.0, T, 1e-12);
                   double E1 = 0.5 * s[1] * s[1] - omega * omega * std::cos(s[0]);
                   check_close(E1, E0, 1e-6, "pendulum energy conservation");
                   State2 s2 = adaptive_integrate(sys, State2{theta0, v0}, 0.0, T, 1e-12);
                   check_close(s2[0], s[0], 1e-4, "RK45 vs DOPRI5 angle");
                   return {"theta(T)=" + fmt(s[0]) + ", E=" + fmt(E0), "energy invariant + adaptive steppers"};
               },
               [=]() -> harness::ProblemContract {
                   auto sys = [=](const State2& s, State2& ds, double t) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = -omega * omega * std::sin(s[0]);
                   };
                   State2 st = dopri_integrate(sys, State2{theta0, v0}, 0.0, T, 1e-12);
                   harness::cjson fields = harness::cjson::object();
                   fields["g"] = omega * omega;
                   fields["L"] = 1.0;
                   fields["theta0"] = theta0;
                   fields["omega0"] = v0;
                   fields["t"] = T;
                   harness::cjson exp = harness::cjson::object();
                   exp["theta"] = st[0];
                   exp["omega"] = st[1];
                   return harness::make_problem_contract("B5.4_pendulum_energy", harness::topic_problem("ode.nonlinear_pendulum", fields), exp.dump(), "named_values", 2e-4, 2e-4, false);
               });
    });

    // B5.5 Lotka-Volterra nonlinear systems: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b5-5-" + std::to_string(i));
        double a = 1.0 + 0.1 * (i % 4);
        double b = 0.35 + 0.05 * (i % 3);
        double cc = 0.3 + 0.04 * (i % 5);
        double d = 0.9 + 0.1 * (i % 3);
        double x0 = rng.uniform_real(1.5, 2.5);
        double y0 = rng.uniform_real(0.6, 1.4);
        ad.add("B5.5_lotka_volterra", "advanced",
               "Integrate Lotka-Volterra predator-prey system and verify first integral",
               "a=" + fmt(a) + ", b=" + fmt(b) + ", c=" + fmt(cc) + ", d=" + fmt(d),
               "H=c x - d ln x + b y - a ln y conserved",
               "Boost.Odeint DOPRI5 adaptive integration + Hamiltonian invariant",
               [=]() -> Outcome {
                   auto sys = [=](const State2& s, State2& ds, double t) {
                       (void)t;
                       ds[0] = a * s[0] - b * s[0] * s[1];
                       ds[1] = cc * s[0] * s[1] - d * s[1];
                   };
                   auto H = [=](const State2& s) {
                       return cc * s[0] - d * std::log(s[0]) + b * s[1] - a * std::log(s[1]);
                   };
                   double H0 = H(State2{x0, y0});
                   State2 s = dopri_integrate(sys, State2{x0, y0}, 0.0, 3.0, 1e-12);
                   double H1 = H(s);
                   check_close(H1, H0, 1e-5, "Lotka-Volterra first integral");
                   check_true(s[0] > 0 && s[1] > 0, "positive populations");
                   // Verify directional derivative of first integral vanishes via autodiff.
                   auto Hx = [=](auto xx, double yy) {
                       using std::log;
                       return cc * xx - d * log(xx) + b * yy - a * log(yy);
                   };
                   auto Hy = [=](auto yy, double xx) {
                       using std::log;
                       return cc * xx - d * log(xx) + b * yy - a * log(yy);
                   };
                   auto xf = boost::math::differentiation::make_fvar<double, 1>(x0);
                   auto yf = boost::math::differentiation::make_fvar<double, 1>(y0);
                   double Hx0 = Hx(xf, y0).derivative(1);
                   double Hy0 = Hy(yf, x0).derivative(1);
                   double fx0 = a * x0 - b * x0 * y0;
                   double fy0 = cc * x0 * y0 - d * y0;
                   check_close(Hx0 * fx0 + Hy0 * fy0, 0.0, 1e-10, "H'=0 via chain rule");
                   return {"H=" + fmt(H0) + " -> " + fmt(H1), "first integral + adaptive integration"};
               },
               [=]() -> harness::ProblemContract {
                   auto sys = [=](const State2& s, State2& ds, double t) {
                       (void)t;
                       ds[0] = a * s[0] - b * s[0] * s[1];
                       ds[1] = cc * s[0] * s[1] - d * s[1];
                   };
                   State2 st = dopri_integrate(sys, State2{x0, y0}, 0.0, 3.0, 1e-12);
                   harness::cjson fields = harness::cjson::object();
                   fields["a"] = a;
                   fields["b"] = b;
                   fields["c"] = cc;
                   fields["d"] = d;
                   fields["x0"] = x0;
                   fields["y0"] = y0;
                   fields["t"] = 3.0;
                   harness::cjson exp = harness::cjson::object();
                   exp["x"] = st[0];
                   exp["y"] = st[1];
                   return harness::make_problem_contract("B5.5_lotka_volterra", harness::topic_problem("ode.predator_prey", fields), exp.dump(), "named_values", 2e-2, 2e-2, false);
               });
    });
}

} // namespace

void register_ode_b5() {
    register_B5();
}
