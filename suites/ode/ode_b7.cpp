// SPDX-License-Identifier: GPL-3.0-or-later
#include "ode_common.hpp"

using namespace odeh;

namespace {

double fact_d(int k) {
    double r = 1;
    for (int i = 2; i <= k; ++i) r *= i;
    return r;
}

harness::cjson b7_samples(const std::vector<double>& xs,
                          const std::function<double(double)>& fn) {
    harness::cjson arr = harness::cjson::array();
    for (double x : xs) {
        harness::cjson s = harness::cjson::object();
        s["vars"] = harness::cjson::object({{"t", x}});
        s["value"] = harness::jsafe_num(fn(x));
        arr.push_back(s);
    }
    return arr;
}

// B7: ODE applications and modeling (110 tests)
void register_B7() {
    Adder ad(890);

    // B7.1 Radioactive decay and Newton cooling: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b7-1-" + std::to_string(i));
        if (i < 10) {
            double k = rng.uniform_real(0.05, 0.5);
            double N0 = rng.uniform_real(10.0, 100.0);
            double half = std::log(2.0) / k;
            auto y = [=](auto x) { using std::exp; return N0 * exp(-k * x); };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x; return d[1] + k * d[0];
            };
            ad.add("B7.1_radioactive_decay_newton_cooling", "easy",
                   "Model radioactive decay N'=-k N",
                   "k=" + fmt(k) + ", N0=" + fmt(N0), "N0 exp(-k t)",
                   "Boost.Autodiff residual + half-life check + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {N0}, {0.5, 1.0, 2.0}, "decay");
                       check_close(y(half), N0 / 2, 1e-9 * N0, "half-life");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t; ds[0] = -k * s[0];
                       };
                       double num = rk4_integrate(sys, State1{N0}, 0.0, 2.0, 800)[0];
                       check_close(num, y(2.0), 1e-6 * N0, "RK4 decay");
                       return {"half-life=" + fmt(half), "autodiff + half-life + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) { using std::exp; return N0 * exp(-k * x); };
                       harness::cjson fields = {
                           {"equation", "y' = -k*(y - room)"},
                           {"variable", "t"},
                           {"unknown", "y"},
                           {"parameters", {{"k", k}, {"room", 0.0}}},
                           {"initial_conditions", {{"t0", 0.0}, {"y0", N0}}},
                           {"at", 2.0}};
                       return harness::make_problem_contract("B7.1_radioactive_decay_newton_cooling", harness::topic_problem("ode.ivp", fields), b7_samples({0.5, 1.0, 2.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else {
            double k = rng.uniform_real(0.1, 0.8);
            double Tenv = rng.uniform_real(15.0, 25.0);
            double T0 = Tenv + rng.uniform_real(20.0, 60.0);
            auto y = [=](auto x) {
                using std::exp;
                return Tenv + (T0 - Tenv) * exp(-k * x);
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x; return d[1] + k * (d[0] - Tenv);
            };
            ad.add("B7.1_radioactive_decay_newton_cooling", "easy",
                   "Model Newton cooling T'=-k(T-Tenv)",
                   "k=" + fmt(k) + ", Tenv=" + fmt(Tenv) + ", T0=" + fmt(T0),
                   "Tenv+(T0-Tenv)e^{-k t}",
                   "Boost.Autodiff residual + RK4 + GSL odeiv2",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {T0}, {0.5, 1.5, 3.0}, "cooling");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t; ds[0] = -k * (s[0] - Tenv);
                       };
                       double num = rk4_integrate(sys, State1{T0}, 0.0, 3.0, 800)[0];
                       check_close(num, y(3.0), 1e-6, "RK4 cooling");
                       double g = gsl_odeiv_f1([=](double t, double v) {
                           (void)t; return -k * (v - Tenv);
                       }, 0.0, T0, 3.0, 800);
                       check_close(g, y(3.0), 1e-6, "GSL cooling");
                       return {"T(3)=" + fmt(y(3.0)), "autodiff + RK4 + GSL"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) {
                           using std::exp;
                           return Tenv + (T0 - Tenv) * exp(-k * x);
                       };
                       harness::cjson fields = {
                           {"equation", "y' = -k*(y - room)"},
                           {"variable", "t"},
                           {"unknown", "y"},
                           {"parameters", {{"k", k}, {"room", Tenv}}},
                           {"initial_conditions", {{"t0", 0.0}, {"y0", T0}}},
                           {"at", 3.0}};
                       return harness::make_problem_contract("B7.1_radioactive_decay_newton_cooling", harness::topic_problem("ode.ivp", fields), b7_samples({0.5, 1.5, 3.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        }
    });

    // B7.2 Population growth models: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b7-2-" + std::to_string(i));
        if (i < 10) {
            double r = rng.uniform_real(0.4, 1.2);
            double K = rng.uniform_real(100.0, 500.0);
            double N0 = rng.uniform_real(0.1, 0.4) * K;
            auto y = [=](auto x) {
                using std::exp;
                return K / (1 + (K / N0 - 1) * exp(-r * x));
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x; return d[1] - r * d[0] * (1 - d[0] / K);
            };
            ad.add("B7.2_population_growth", "easy",
                   "Model logistic population growth",
                   "r=" + fmt(r) + ", K=" + fmt(K) + ", N0=" + fmt(N0),
                   "K/(1+(K/N0-1)e^{-rt})",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {N0}, {1.0, 3.0, 6.0}, "logistic");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t; ds[0] = r * s[0] * (1 - s[0] / K);
                       };
                       double num = rk4_integrate(sys, State1{N0}, 0.0, 6.0, 1500)[0];
                       check_close(num, y(6.0), 1e-4 * K, "RK4 logistic");
                       return {"N(6)=" + fmt(y(6.0)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) {
                           using std::exp;
                           return K / (1 + (K / N0 - 1) * exp(-r * x));
                       };
                       harness::cjson fields = {
                           {"equation", "N' = r*N*(1 - N/K)"},
                           {"variable", "t"},
                           {"unknown", "N"},
                           {"parameters", {{"r", r}, {"K", K}}},
                           {"initial_conditions", {{"t0", 0.0}, {"y0", N0}}},
                           {"at", 6.0}};
                       return harness::make_problem_contract("B7.2_population_growth", harness::topic_problem("ode.ivp", fields), b7_samples({1.0, 3.0, 6.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else {
            double r = rng.uniform_real(0.3, 1.0);
            double K = rng.uniform_real(50.0, 200.0);
            double N0 = rng.uniform_real(0.1, 0.5) * K;
            auto y = [=](auto x) {
                using std::exp; using std::log;
                return K * exp(log(N0 / K) * exp(-r * x));
            };
            auto res = [=](double x, const std::array<double, 2>& d) {
                (void)x;
                using std::log;
                return d[1] - r * d[0] * log(K / d[0]);
            };
            ad.add("B7.2_population_growth", "intermediate",
                   "Model Gompertz population growth",
                   "r=" + fmt(r) + ", K=" + fmt(K) + ", N0=" + fmt(N0),
                   "K exp(ln(N0/K) e^{-r t})",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {N0}, {1.0, 3.0, 5.0}, "gompertz");
                       auto sys = [=](const State1& s, State1& ds, double t) {
                           (void)t; ds[0] = r * s[0] * std::log(K / s[0]);
                       };
                       double num = rk4_integrate(sys, State1{N0}, 0.0, 5.0, 1500)[0];
                       check_close(num, y(5.0), 1e-4 * K, "RK4 gompertz");
                       return {"N(5)=" + fmt(y(5.0)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) {
                           using std::exp; using std::log;
                           return K * exp(log(N0 / K) * exp(-r * x));
                       };
                       harness::cjson fields = harness::cjson::object();
                       fields["f"] = "(" + harness::num_str(r) + ")*y*log((" +
                                     harness::num_str(K) + ")/y)";
                       fields["x0"] = 0.0;
                       fields["xend"] = 5.0;
                       fields["y0"] = N0;
                       fields["rtol"] = 1e-9;
                       fields["atol"] = 1e-12;
                       return harness::make_problem_contract("B7.2_population_growth", harness::topic_problem("ode.numeric", fields), harness::cjson(harness::jsafe_num(yr(5.0))).dump(), "real_tol", 2e-3, 2e-3, false);
                   });
        }
    });

    // B7.3 Spring-damper systems: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b7-3-" + std::to_string(i));
        int regime = i % 3;
        double kspring = 4.0 + (i % 4);
        double omega0 = std::sqrt(kspring);
        double c = regime == 0 ? rng.uniform_real(0.4, 1.5)
                               : (regime == 1 ? 2.0 * omega0 : 2.0 * omega0 + 1.0 + 0.5 * (i % 3));
        double y0 = rng.uniform_real(0.5, 2.0);
        auto res = [=](double x, const std::array<double, 3>& d) {
            (void)x; return d[2] + c * d[1] + kspring * d[0];
        };
        if (regime == 0) {
            double alpha = -c / 2.0, beta = std::sqrt(kspring - c * c / 4.0);
            double C1 = y0, C2 = -alpha * y0 / beta;
            auto y = [=](auto x) {
                using std::exp; using std::cos; using std::sin;
                return exp(alpha * x) * (C1 * cos(beta * x) + C2 * sin(beta * x));
            };
            ad.add("B7.3_spring_damper", "intermediate",
                   "Solve underdamped spring-damper y''+c y'+k y=0",
                   "c=" + fmt(c) + ", k=" + fmt(kspring), "damped oscillation",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {y0, 0.0}, {0.3, 0.9, 1.6}, "underdamped");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           (void)t; ds[0] = s[1]; ds[1] = -c * s[1] - kspring * s[0];
                       };
                       double num = rk4_integrate(sys, State2{y0, 0.0}, 0.0, 1.6, 1000)[0];
                       check_close(num, y(1.6), 1e-5, "RK4 underdamped");
                       return {"y(1.6)=" + fmt(y(1.6)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = {
                           {"equation", "m*y'' + c*y' + k*y = f0"},
                           {"variable", "t"},
                           {"unknown", "y"},
                           {"parameters", {{"m", 1.0}, {"c", c}, {"k", kspring}, {"f0", 0.0}}},
                           {"initial_conditions", {{"t0", 0.0}, {"y0", y0}, {"dy0", 0.0}}},
                           {"at", 1.6}};
                       return harness::make_problem_contract("B7.3_spring_damper", harness::topic_problem("ode.ivp", fields), b7_samples({0.3, 0.9, 1.6}, y).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else if (regime == 1) {
            double r = -omega0;
            double C1 = y0, C2 = omega0 * y0;
            auto y = [=](auto x) {
                using std::exp;
                return (C1 + C2 * x) * exp(r * x);
            };
            ad.add("B7.3_spring_damper", "intermediate",
                   "Solve critically damped spring-damper",
                   "c=" + fmt(c) + ", k=" + fmt(kspring), "(C1+C2 t)e^{-omega0 t}",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {y0, 0.0}, {0.3, 0.9, 1.6}, "critical");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           (void)t; ds[0] = s[1]; ds[1] = -c * s[1] - kspring * s[0];
                       };
                       double num = rk4_integrate(sys, State2{y0, 0.0}, 0.0, 1.6, 1000)[0];
                       check_close(num, y(1.6), 1e-5, "RK4 critical");
                       return {"y(1.6)=" + fmt(y(1.6)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = {
                           {"equation", "m*y'' + c*y' + k*y = f0"},
                           {"variable", "t"},
                           {"unknown", "y"},
                           {"parameters", {{"m", 1.0}, {"c", c}, {"k", kspring}, {"f0", 0.0}}},
                           {"initial_conditions", {{"t0", 0.0}, {"y0", y0}, {"dy0", 0.0}}},
                           {"at", 1.6}};
                       return harness::make_problem_contract("B7.3_spring_damper", harness::topic_problem("ode.ivp", fields), b7_samples({0.3, 0.9, 1.6}, y).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else {
            double disc = std::sqrt(c * c / 4.0 - kspring);
            double r1 = -c / 2.0 + disc, r2 = -c / 2.0 - disc;
            double C1 = y0 * r2 / (r2 - r1), C2 = -y0 * r1 / (r2 - r1);
            auto y = [=](auto x) {
                using std::exp;
                return C1 * exp(r1 * x) + C2 * exp(r2 * x);
            };
            ad.add("B7.3_spring_damper", "intermediate",
                   "Solve overdamped spring-damper",
                   "c=" + fmt(c) + ", k=" + fmt(kspring), "C1 e^{r1 t}+C2 e^{r2 t}",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       verify_ode(y, res, 0.0, {y0, 0.0}, {0.3, 0.9, 1.6}, "overdamped");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           (void)t; ds[0] = s[1]; ds[1] = -c * s[1] - kspring * s[0];
                       };
                       double num = rk4_integrate(sys, State2{y0, 0.0}, 0.0, 1.6, 1000)[0];
                       check_close(num, y(1.6), 1e-5, "RK4 overdamped");
                       return {"y(1.6)=" + fmt(y(1.6)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = {
                           {"equation", "m*y'' + c*y' + k*y = f0"},
                           {"variable", "t"},
                           {"unknown", "y"},
                           {"parameters", {{"m", 1.0}, {"c", c}, {"k", kspring}, {"f0", 0.0}}},
                           {"initial_conditions", {{"t0", 0.0}, {"y0", y0}, {"dy0", 0.0}}},
                           {"at", 1.6}};
                       return harness::make_problem_contract("B7.3_spring_damper", harness::topic_problem("ode.ivp", fields), b7_samples({0.3, 0.9, 1.6}, y).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        }
    });

    // B7.4 RLC circuits: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b7-4-" + std::to_string(i));
        double L = 0.5 + 0.25 * (i % 4);
        double C = 0.5 + 0.2 * (i % 3);
        double omega0sq = 1.0 / (L * C);
        double R = 0.3 + 0.2 * (i % 5);
        R = std::min(R, 0.8 * 2.0 * std::sqrt(L / C));
        double p = R / L, qcoef = 1.0 / (L * C);
        double alpha = -p / 2.0;
        double beta = std::sqrt(std::max(1e-6, qcoef - alpha * alpha));
        double q0 = rng.uniform_real(0.5, 2.0);
        double C1 = q0, C2 = -alpha * q0 / beta;
        auto q = [=](auto x) {
            using std::exp; using std::cos; using std::sin;
            return exp(alpha * x) * (C1 * cos(beta * x) + C2 * sin(beta * x));
        };
        auto res = [=](double x, const std::array<double, 3>& d) {
            (void)x;
            return L * d[2] + R * d[1] + (1.0 / C) * d[0];
        };
        ad.add("B7.4_rlc_circuit", "advanced",
               "Model underdamped RLC circuit L q'' + R q' + q/C = 0",
               "L=" + fmt(L) + ", R=" + fmt(R) + ", C=" + fmt(C),
               "damped charge oscillation",
               "Boost.Autodiff residual + energy dissipation identity + RK4",
               [=]() -> Outcome {
                   verify_ode(q, res, 0.0, {q0, 0.0}, {0.2, 0.7, 1.3}, "rlc");
                   double E0 = 0.5 * q0 * q0 / C;
                   for (double t : {0.2, 0.7, 1.3}) {
                       auto d = autodiff_derivs<2>(q, t);
                       double E = 0.5 * L * d[1] * d[1] + 0.5 * d[0] * d[0] / C;
                       check_true(E <= E0 + 1e-9, "passive RLC energy must decrease");
                       double dEdt = L * d[1] * d[2] + d[0] * d[1] / C;
                       check_close(dEdt, -R * d[1] * d[1], 1e-8, "dE/dt=-R i^2");
                   }
                   auto sys = [=](const State2& s, State2& ds, double t) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = -(R * s[1] + s[0] / C) / L;
                   };
                   double num = rk4_integrate(sys, State2{q0, 0.0}, 0.0, 1.3, 1000)[0];
                   check_close(num, q(1.3), 1e-5, "RK4 RLC");
                   (void)omega0sq;
                   return {"q(1.3)=" + fmt(q(1.3)), "autodiff + energy identity + RK4"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = {
                       {"equation", "L*q'' + R*q' + q/C = 0"},
                       {"variable", "t"},
                       {"unknown", "q"},
                       {"parameters", {{"L", L}, {"R", R}, {"C", C}}},
                       {"initial_conditions", {{"t0", 0.0}, {"y0", q0}, {"dy0", 0.0}}},
                       {"at", 1.3}};
                   return harness::make_problem_contract("B7.4_rlc_circuit", harness::topic_problem("ode.ivp", fields), b7_samples({0.2, 0.7, 1.3}, q).dump(), "symbolic_samples", 1e-4, 1e-4, false);
               });
    });

    // B7.5 Mixing tank problems: 15
    harness::lazy_loop("ode", 15, [=](int i) mutable {
        Rng rng = rng_for("ode-b7-5-" + std::to_string(i));
        double V = 50.0 + 10.0 * (i % 6);
        double rate = 2.0 + 0.5 * (i % 5);
        double cin = rng.uniform_real(0.2, 2.0);
        double A0 = rng.uniform_real(0.0, 0.5) * V * cin;
        double target = V * cin;
        double lam = rate / V;
        auto A = [=](auto t) {
            using std::exp;
            return target + (A0 - target) * exp(-lam * t);
        };
        auto res = [=](double t, const std::array<double, 2>& d) {
            (void)t;
            return d[1] - (rate * cin - lam * d[0]);
        };
        ad.add("B7.5_mixing_tank", "easy",
               "Model well-mixed tank A'=r cin - (r/V) A",
               "V=" + fmt(V) + ", r=" + fmt(rate) + ", cin=" + fmt(cin),
               "V cin + (A0-V cin)e^{-r t/V}",
               "Boost.Autodiff residual + RK4 + GSL",
               [=]() -> Outcome {
                   verify_ode(A, res, 0.0, {A0}, {1.0, 5.0, 10.0}, "mixing tank");
                   auto sys = [=](const State1& s, State1& ds, double t) {
                       (void)t; ds[0] = rate * cin - lam * s[0];
                   };
                   double num = rk4_integrate(sys, State1{A0}, 0.0, 10.0, 1200)[0];
                   check_close(num, A(10.0), 1e-5, "RK4 tank");
                   double g = gsl_odeiv_f1([=](double t, double v) {
                       (void)t; return rate * cin - lam * v;
                   }, 0.0, A0, 10.0, 1200);
                   check_close(g, A(10.0), 1e-5, "GSL tank");
                   return {"A(10)=" + fmt(A(10.0)), "autodiff + RK4 + GSL"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = {
                       {"equation", "A' = rin*cin - (rout/V0)*A"},
                       {"variable", "t"},
                       {"unknown", "A"},
                       {"parameters", {{"V0", V}, {"rin", rate}, {"rout", rate}, {"cin", cin}}},
                       {"initial_conditions", {{"t0", 0.0}, {"y0", A0}}},
                       {"at", 10.0}};
                   return harness::make_problem_contract("B7.5_mixing_tank", harness::topic_problem("ode.ivp", fields), b7_samples({1.0, 5.0, 10.0}, A).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B7.6 Series solutions via automatic differentiation: 15
    harness::lazy_loop("ode", 15, [=](int i) mutable {
        int kind = i % 5;
        int n = 4 + (i % 5);
        double x = 0.2 + 0.03 * (i % 4);
        constexpr size_t Ord = 8;
        ad.add("B7.6_series_solution", i % 3 == 0 ? "advanced" : "intermediate",
               "Construct Taylor series solution coefficients via Boost.Autodiff",
               "kind=" + std::to_string(kind) + ", terms=" + std::to_string(n) + ", x=" + fmt(x),
               "coefficients match closed-form derivatives; partial sum approximates function",
               "Boost.Math autodiff derivatives at 0 + factorial normalization + remainder check",
               [=]() -> Outcome {
                   std::vector<double> coef(n + 1, 0.0);
                   double approx = 0, direct = 0;
                   if (kind == 0) {
                       auto f = [](auto t) { using std::exp; return exp(t); };
                       auto d = autodiff_derivs<Ord>(f, 0.0);
                       for (int k = 0; k <= n; ++k) {
                           coef[k] = d[k] / fact_d(k);
                           check_close(coef[k], 1.0 / fact_d(k), 1e-9, "exp coefficient");
                       }
                       for (int k = n; k >= 0; --k) approx = approx * x + coef[k];
                       direct = std::exp(x);
                   } else if (kind == 1) {
                       auto f = [](auto t) { using std::sin; return sin(t); };
                       auto d = autodiff_derivs<Ord>(f, 0.0);
                       for (int k = 0; k <= n; ++k) {
                           coef[k] = d[k] / fact_d(k);
                           double expc = (k % 2 == 1)
                               ? std::pow(-1.0, (k - 1) / 2) / fact_d(k)
                               : 0.0;
                           check_close(coef[k], expc, 1e-9, "sin coefficient");
                       }
                       for (int k = n; k >= 0; --k) approx = approx * x + coef[k];
                       direct = std::sin(x);
                   } else if (kind == 2) {
                       auto f = [](auto t) { using std::cos; return cos(t); };
                       auto d = autodiff_derivs<Ord>(f, 0.0);
                       for (int k = 0; k <= n; ++k) {
                           coef[k] = d[k] / fact_d(k);
                           double expc = (k % 2 == 0)
                               ? std::pow(-1.0, k / 2) / fact_d(k) : 0.0;
                           check_close(coef[k], expc, 1e-9, "cos coefficient");
                       }
                       for (int k = n; k >= 0; --k) approx = approx * x + coef[k];
                       direct = std::cos(x);
                   } else if (kind == 3) {
                       auto f = [](auto t) { return 1.0 / (1.0 - t); };
                       auto d = autodiff_derivs<Ord>(f, 0.0);
                       for (int k = 0; k <= n; ++k) {
                           coef[k] = d[k] / fact_d(k);
                           check_close(coef[k], 1.0, 1e-9, "geometric coefficient");
                       }
                       for (int k = n; k >= 0; --k) approx = approx * x + coef[k];
                       direct = 1.0 / (1.0 - x);
                   } else {
                       auto f = [](auto t) { using std::log; return log(1.0 + t); };
                       auto d = autodiff_derivs<Ord>(f, 0.0);
                       for (int k = 0; k <= n; ++k) {
                           coef[k] = d[k] / fact_d(k);
                           double expc = (k == 0) ? 0.0 :
                               std::pow(-1.0, k - 1) / static_cast<double>(k);
                           check_close(coef[k], expc, 1e-9, "log coefficient");
                       }
                       for (int k = n; k >= 0; --k) approx = approx * x + coef[k];
                       direct = std::log(1.0 + x);
                   }
                   double remainder = direct - approx;
                   double bound = std::pow(x, n + 1) * 2.0;
                   check_true(std::fabs(remainder) <= bound, "Taylor remainder bound exceeded");
                   return {"approx=" + fmt(approx) + ", direct=" + fmt(direct) +
                           ", remainder=" + fmt(remainder),
                           "autodiff coefficients + remainder bound"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   std::string pText = "0", qText = "0";
                   std::function<double(double)> basis;
                   if (kind == 0) {
                       pText = "0"; qText = "-1";
                       basis = [](double xv) { return 1.0 + xv * xv / 2.0 + std::pow(xv, 4) / 24.0; };
                   } else if (kind == 1) {
                       pText = "0"; qText = "1";
                       basis = [](double xv) { return xv - std::pow(xv, 3) / 6.0; };
                   } else if (kind == 2) {
                       pText = "0"; qText = "1";
                       basis = [](double xv) { return 1.0 - xv * xv / 2.0 + std::pow(xv, 4) / 24.0; };
                   } else if (kind == 3) {
                       pText = "-2/(1-x)"; qText = "0";
                       basis = [](double xv) {
                           return xv + xv * xv + xv * xv * xv + std::pow(xv, 4);
                       };
                   } else {
                       pText = "1/(1+x)"; qText = "0";
                       basis = [](double xv) {
                           return xv - xv * xv / 2.0 + std::pow(xv, 3) / 3.0 - std::pow(xv, 4) / 4.0;
                       };
                   }
                   fields["p"] = pText;
                   fields["q"] = qText;
                   fields["x0"] = 0.0;
                   fields["terms"] = 5;
                   harness::cjson exp = harness::cjson::array();
                   for (double xv : {x, 0.35, 0.55}) {
                       harness::cjson s = harness::cjson::object();
                       s["vars"] = harness::cjson::object({{"x", xv}});
                       s["value"] = harness::jsafe_num(basis(xv));
                       exp.push_back(s);
                   }
                   return harness::make_problem_contract("B7.6_series_solution", harness::topic_problem("ode.series_solution", fields), exp.dump(), "symbolic_samples", 1e-6, 1e-6, false);
               });
    });
}

} // namespace

void register_ode_b7() {
    register_B7();
}
