// SPDX-License-Identifier: GPL-3.0-or-later
#include "ode_common.hpp"

using namespace odeh;

namespace {

// B6: Numerical ODE method verification (110 tests)
void register_B6() {
    Adder ad(780);

    // B6.1 Euler / midpoint / RK4 convergence orders: 25
    harness::lazy_loop("ode", 15, [=](int i) mutable {
        int method = i % 3;
        double a = 0.5 + 0.1 * (i % 4);
        double y0 = 1.0;
        double exact = std::exp(a);
        auto sys = [=](const State1& s, State1& ds, double t) {
            (void)t;
            ds[0] = a * s[0];
        };
        std::string mname = method == 0 ? "euler" : (method == 1 ? "modified_midpoint" : "runge_kutta4");
        ad.add("B6.1_convergence_orders", method == 2 ? "advanced" : "intermediate",
               "Measure convergence order of Boost.Odeint steppers on y'=a y",
               "method=" + mname + ", a=" + fmt(a), "error ratio 2, 4, or 16",
               "Boost.Odeint euler/modified_midpoint/RK4 with h and h/2",
               [=]() -> Outcome {
                   auto run = [&](double h) -> double {
                       State1 s{y0};
                       double t = 0.0;
                       int n = static_cast<int>(std::round(1.0 / h));
                       if (method == 0) {
                           boost::numeric::odeint::euler<State1> st;
                           for (int k = 0; k < n; ++k) { st.do_step(sys, s, t, h); t += h; }
                       } else if (method == 1) {
                           boost::numeric::odeint::modified_midpoint<State1> st;
                           for (int k = 0; k < n; ++k) { st.do_step(sys, s, t, h); t += h; }
                       } else {
                           boost::numeric::odeint::runge_kutta4<State1> st;
                           for (int k = 0; k < n; ++k) { st.do_step(sys, s, t, h); t += h; }
                       }
                       return s[0];
                   };
                   double e1 = std::fabs(run(0.1) - exact);
                   double e2 = std::fabs(run(0.05) - exact);
                   check_true(e1 > 1e-11, "error too small to measure ratio");
                   double expected_order = method == 0 ? 1.0 : (method == 1 ? 2.0 : 4.0);
                   double ratio = e1 / e2;
                   double expected_ratio = std::pow(2.0, expected_order);
                   check_true(ratio > 0.7 * expected_ratio && ratio < 1.4 * expected_ratio,
                              "convergence ratio off: got " + fmt(ratio) +
                                  " expected " + fmt(expected_ratio));
                   return {"e1=" + fmt(e1) + ", e2=" + fmt(e2) + ", ratio=" + fmt(ratio),
                           "numerical convergence order check"};
               },
               [=]() -> harness::ProblemContract {
                   double hv = 0.1;
                   int n = 10;
                   double yv = y0;
                   auto f = [=](double xv, double yy) { (void)xv; return a * yy; };
                   for (int k = 0; k < n; ++k) {
                       double xk = k * hv;
                       double fk = f(xk, yv);
                       if (method == 0) {
                           yv = yv + hv * fk;
                       } else if (method == 1) {
                           yv = yv + hv * 0.5 * (fk + f(xk + hv, yv + hv * fk));
                       } else {
                           double k1 = fk;
                           double k2 = f(xk + hv / 2.0, yv + hv * k1 / 2.0);
                           double k3 = f(xk + hv / 2.0, yv + hv * k2 / 2.0);
                           double k4 = f(xk + hv, yv + hv * k3);
                           yv = yv + hv / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4);
                       }
                   }
                   harness::cjson fields = harness::cjson::object();
                   fields["f"] = harness::num_str(a) + "*y";
                   fields["x0"] = 0.0;
                   fields["y0"] = y0;
                   fields["h"] = hv;
                   fields["n"] = n;
                   fields["method"] = mname;
                   fields["exact"] = "exp(" + harness::num_str(a) + "*x)";
                   return harness::make_problem_contract("B6.1_convergence_orders", harness::topic_problem("ode.numerical_convergence", fields), harness::cjson(harness::jsafe_num(yv)).dump(), "real_tol", 2e-4, 2e-4, false);
               });
    });

    // B6.2 Adaptive RK45/DOPRI5 error and accuracy: 25
    harness::lazy_loop("ode", 15, [=](int i) mutable {
        Rng rng = rng_for("ode-b6-2-" + std::to_string(i));
        int method = i % 2;
        double a = rng.uniform_real(-0.8, 0.8);
        double b = double(rng.uniform_int(-2, 2));
        if (std::fabs(b) < 0.5) b = 1.0;
        double c = 0.7 + 0.3 * (i % 5);
        double y0 = rng.uniform_real(0.3, 1.4);
        double den = a * a + c * c;
        double A = -a * b / den, B = -b * c / den;
        auto rhs = [=](double x) { return a * std::sin(c * x) + 0.0 + b * std::sin(c * x); };
        (void)rhs;
        auto exact = [=](double x) {
            return A * std::sin(c * x) + B * std::cos(c * x) + (y0 - B) * std::exp(a * x);
        };
        auto sys = [=](const State1& s, State1& ds, double t) {
            ds[0] = a * s[0] + b * std::sin(c * t);
        };
        ad.add("B6.2_adaptive_rk45_dopri5", "intermediate",
               "Validate adaptive RK45 and DOPRI5 integration on forced linear ODE",
               "method=" + std::string(method == 0 ? "cash_karp54" : "dopri5") +
                   ", a=" + fmt(a) + ", b=" + fmt(b) + ", c=" + fmt(c),
               "adaptive solution matches analytic within 1e-7",
               "Boost.Odeint make_controlled + integrate_adaptive vs analytic formula",
               [=]() -> Outcome {
                   State1 s = method == 0
                                  ? adaptive_integrate(sys, State1{y0}, 0.0, 1.0, 1e-11)
                                  : dopri_integrate(sys, State1{y0}, 0.0, 1.0, 1e-11);
                   double ex = exact(1.0);
                   check_close(s[0], ex, 1e-7 * (1 + std::fabs(ex)), "adaptive RK accuracy");
                   // Fixed RK4 cross-check with h=0.02.
                   double rk = rk4_integrate(sys, State1{y0}, 0.0, 1.0, 50)[0];
                   check_close(rk, ex, 1e-8 * (1 + std::fabs(ex)), "RK4 fixed accuracy");
                   return {"adaptive=" + fmt(s[0]) + ", exact=" + fmt(ex),
                           "Boost controlled stepper + RK4"};
               },
               [=]() -> harness::ProblemContract {
                   double ex = exact(1.0);
                   harness::cjson fields = harness::cjson::object();
                   fields["f"] = harness::num_str(a) + "*y + (" + harness::num_str(b) +
                                 ")*sin(" + harness::num_str(c) + "*x)";
                   fields["x0"] = 0.0;
                   fields["xend"] = 1.0;
                   fields["y0"] = y0;
                   fields["rtol"] = 1e-9;
                   fields["atol"] = 1e-12;
                   return harness::make_problem_contract("B6.2_adaptive_rk45_dopri5", harness::topic_problem("ode.numeric", fields), harness::cjson(harness::jsafe_num(ex)).dump(), "real_tol", 2e-4, 2e-4, false);
               });
    });

    // B6.3 Adaptive step-size error control: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        double eps = std::pow(10.0, -5.0 - (i % 5));
        double y0 = 0.2 + 0.15 * (i % 5);
        auto sys = [=](const State1& s, State1& ds, double t) {
            ds[0] = -s[0] + std::cos(t);
        };
        auto exact = [=](double t) {
            return 0.5 * (std::cos(t) + std::sin(t)) + (y0 - 0.5) * std::exp(-t);
        };
        ad.add("B6.3_adaptive_error_control", "intermediate",
               "Verify adaptive stepper respects requested error tolerance",
               "tol=" + fmt(eps) + ", y0=" + fmt(y0),
               "actual error within tolerance bound",
               "Boost.Odeint make_controlled(eps,eps) + error bound assertion",
               [=]() -> Outcome {
                   State1 s = adaptive_integrate(sys, State1{y0}, 0.0, 2.0, eps);
                   double err = std::fabs(s[0] - exact(2.0));
                   double bound = std::max(1e-8, 200.0 * eps);
                   check_true(err <= bound, "adaptive error " + fmt(err) +
                                                " exceeds bound " + fmt(bound));
                   return {"error=" + fmt(err) + " (tol=" + fmt(eps) + ")",
                           "controlled RK error bound"};
               },
               [=]() -> harness::ProblemContract {
                   double ex = exact(2.0);
                   harness::cjson fields = harness::cjson::object();
                   fields["f"] = "-y + cos(x)";
                   fields["x0"] = 0.0;
                   fields["xend"] = 2.0;
                   fields["y0"] = y0;
                   fields["rtol"] = eps;
                   fields["atol"] = eps;
                   double tol = std::max(2e-4, 200.0 * eps);
                   return harness::make_problem_contract("B6.3_adaptive_error_control", harness::topic_problem("ode.numeric", fields), harness::cjson(harness::jsafe_num(ex)).dump(), "real_tol", tol, tol, false);
               });
    });

    // B6.4 GSL odeiv2 cross-check: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        double y0 = 0.3 + 0.1 * (i % 6);
        double lam = -1.0 - 0.2 * (i % 3);
        auto f = [=](double t, double v) { return lam * v + std::cos(t); };
        // Analytic solution: y = A cos t + B sin t + C e^{lam t}.
        // lam*(A cos + B sin) - A sin + B cos = cos t
        // cos: lam A + B = 1 ; sin: lam B - A = 0 -> A = -lam B -> lam^2 B + B = 1 -> B = 1/(lam^2+1)
        double B = 1.0 / (lam * lam + 1.0), A = -lam * B;
        double C = y0 - A;
        auto exact = [=](double t) {
            return A * std::cos(t) + B * std::sin(t) + C * std::exp(lam * t);
        };
        bool use_bsimp = i >= 10;
        ad.add("B6.4_gsl_odeiv2_crosscheck", "intermediate",
               "Cross-check GSL odeiv2 integrators against analytic solution",
               "integrator=" + std::string(use_bsimp ? "bsimp" : "rk4") +
                   ", lambda=" + fmt(lam) + ", y0=" + fmt(y0),
               "numerical solution near analytic at t=1",
               "GSL odeiv2 driver_apply vs closed form",
               [=]() -> Outcome {
                   double num = use_bsimp ? gsl_bsimp_1(f, 0.0, y0, 1.0, 400)
                                          : gsl_odeiv_f1(f, 0.0, y0, 1.0, 800);
                   double ex = exact(1.0);
                   double tol = use_bsimp ? 1e-4 : 1e-7;
                   check_close(num, ex, tol * (1 + std::fabs(ex)), "GSL vs analytic");
                   return {"num=" + fmt(num) + ", exact=" + fmt(ex), "GSL odeiv2"};
               },
               [=]() -> harness::ProblemContract {
                   double ex = exact(1.0);
                   harness::cjson fields = harness::cjson::object();
                   fields["f"] = "(" + harness::num_str(lam) + ")*y + cos(x)";
                   fields["x0"] = 0.0;
                   fields["xend"] = 1.0;
                   fields["y0"] = y0;
                   fields["rtol"] = 1e-9;
                   fields["atol"] = 1e-12;
                   return harness::make_problem_contract("B6.4_gsl_odeiv2_crosscheck", harness::topic_problem("ode.numeric", fields), harness::cjson(harness::jsafe_num(ex)).dump(), "real_tol", 2e-4, 2e-4, false);
               });
    });

    // B6.5 Symplectic integration of harmonic oscillator: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b6-5-" + std::to_string(i));
        double omega = 0.7 + 0.15 * (i % 5);
        double q0 = rng.uniform_real(0.4, 1.5), p0 = rng.uniform_real(-1.0, 1.0);
        double T = 3.0 + 0.25 * (i % 4);
        int steps = 400 + 100 * (i % 3);
        ad.add("B6.5_symplectic_integrator", "advanced",
               "Test symplectic RKN integrator energy stability on harmonic oscillator",
               "omega=" + fmt(omega) + ", steps=" + std::to_string(steps),
               "energy drift small and trajectory matches analytic",
               "Boost.Odeint symplectic_rkn_sb3a_mclachlan + analytic q(t), p(t)",
               [=]() -> Outcome {
                   using boost::numeric::odeint::symplectic_rkn_sb3a_mclachlan;
                   State1 q{q0}, p{p0};
                   auto qdot = [=](const State1& pp, State1& dq) { dq[0] = pp[0]; };
                   auto pdot = [=](const State1& qq, State1& dp) { dp[0] = -omega * omega * qq[0]; };
                   auto sys = std::make_pair(qdot, pdot);
                   symplectic_rkn_sb3a_mclachlan<State1, State1> stepper;
                   double h = T / steps;
                   for (int k = 0; k < steps; ++k) stepper.do_step(sys, q, p, k * h, h);
                   double E0 = 0.5 * (p0 * p0 + omega * omega * q0 * q0);
                   double E1 = 0.5 * (p[0] * p[0] + omega * omega * q[0] * q[0]);
                   check_close(E1, E0, 1e-6 * E0, "symplectic energy drift");
                   double q_exact = q0 * std::cos(omega * T) + p0 / omega * std::sin(omega * T);
                   double p_exact = p0 * std::cos(omega * T) - omega * q0 * std::sin(omega * T);
                   check_close(q[0], q_exact, 1e-4, "symplectic q");
                   check_close(p[0], p_exact, 1e-4, "symplectic p");
                   return {"E=" + fmt(E0) + "->" + fmt(E1), "symplectic energy + phase"};
               },
               [=]() -> harness::ProblemContract {
                   double q_exact = q0 * std::cos(omega * T) + p0 / omega * std::sin(omega * T);
                   double p_exact = p0 * std::cos(omega * T) - omega * q0 * std::sin(omega * T);
                   harness::cjson fields = harness::cjson::object();
                   fields["f"] = "z";
                   fields["g"] = "-(" + harness::num_str(omega * omega) + ")*y";
                   fields["x0"] = 0.0;
                   fields["xend"] = T;
                   fields["y0"] = q0;
                   fields["z0"] = p0;
                   fields["rtol"] = 1e-10;
                   fields["atol"] = 1e-12;
                   harness::cjson exp = harness::cjson::object();
                   exp["y(" + fmt(T) + ")"] = q_exact;
                   exp["z(" + fmt(T) + ")"] = p_exact;
                   return harness::make_problem_contract("B6.5_symplectic_integrator", harness::topic_problem("ode.numeric", fields), exp.dump(), "named_values", 2e-4, 2e-4, false);
               });
    });
}

} // namespace

void register_ode_b6() {
    register_B6();
}
