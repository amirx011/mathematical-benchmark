// SPDX-License-Identifier: GPL-3.0-or-later
#include "ode_common.hpp"

using namespace odeh;

namespace {

inline double b2_q4(double v) { return std::round(v * 10000.0) / 10000.0; }
inline std::string b2_ns(double v) { return harness::num_str(v, 12); }

harness::cjson b2_samples(const std::vector<double>& xs,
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

// B2: Linear second-order ODEs (180 tests)
void register_B2() {
    Adder ad(220);

    // B2.1 Distinct real characteristic roots: 35
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b2-1-" + std::to_string(i));
        int r1 = -3 + (i % 5);
        int r2 = r1 + 1 + (i % 2);
        if (r2 > 4) r2 = r1 - 1;
        double C1 = double(rng.uniform_int(-2, 2)), C2 = double(rng.uniform_int(-2, 2));
        if (std::fabs(C1) < 0.5) C1 = 1.0;
        if (std::fabs(C2) < 0.5) C2 = -1.5;
        double p = -(r1 + r2), q = double(r1 * r2);
        auto y = [=](auto x) {
            using std::exp;
            return C1 * exp(r1 * x) + C2 * exp(r2 * x);
        };
        auto res = [=](double x, const std::array<double, 3>& d) {
            (void)x;
            return d[2] + p * d[1] + q * d[0];
        };
        ad.add("B2.1_distinct_real_roots", "easy",
               "Solve y'' + p y' + q y = 0 with distinct real characteristic roots",
               "roots r1=" + std::to_string(r1) + ", r2=" + std::to_string(r2),
               "C1 exp(r1 x) + C2 exp(r2 x)", "Boost.Autodiff residual + RK4 + GSL bsimp",
               [=]() -> Outcome {
                   double y0 = C1 + C2, yp0 = r1 * C1 + r2 * C2;
                   verify_ode(y, res, 0.0, {y0, yp0}, {0.25, 0.7, 1.1}, "distinct roots");
                   auto sys = [=](const State2& s, State2& ds, double t) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = -p * s[1] - q * s[0];
                   };
                   double num = rk4_integrate(sys, State2{y0, yp0}, 0.0, 1.0, 400)[0];
                   check_close(num, y(1.0), 1e-6, "RK4");
                   double g0, g1;
                   gsl_bsimp_2([=](double t, const double* s, double* ds) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = -p * s[1] - q * s[0];
                   }, 0.0, y0, yp0, 1.0, 200, &g0, &g1);
                   check_close(g0, y(1.0), 1e-5, "GSL bsimp");
                   return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4 + GSL"};
               },
               [=]() -> harness::ProblemContract {
                   auto yr = [=](double x) {
                       using std::exp;
                       return C1 * exp(r1 * x) + C2 * exp(r2 * x);
                   };
                   double y0 = C1 + C2, yp0 = r1 * C1 + r2 * C2;
                   std::string inp = "y'' + (" + b2_ns(p) + ")*y' + (" + b2_ns(q) +
                                     ")*y = 0, y(0) = " + b2_ns(y0) +
                                     ", y'(0) = " + b2_ns(yp0);
                   return harness::make_problem_contract("B2.1_distinct_real_roots", harness::ode_problem(inp), b2_samples({0.2, 0.5, 0.9, 1.1}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B2.2 Repeated real root: 25
    harness::lazy_loop("ode", 15, [=](int i) mutable {
        Rng rng = rng_for("ode-b2-2-" + std::to_string(i));
        int r = -2 + (i % 5);
        double C1 = double(rng.uniform_int(-2, 2)), C2 = double(rng.uniform_int(-2, 2));
        if (std::fabs(C1) < 0.5) C1 = 1.0;
        if (std::fabs(C2) < 0.5) C2 = 0.8;
        double p = -2.0 * r, q = double(r * r);
        auto y = [=](auto x) {
            using std::exp;
            return (C1 + C2 * x) * exp(r * x);
        };
        auto res = [=](double x, const std::array<double, 3>& d) {
            (void)x;
            return d[2] + p * d[1] + q * d[0];
        };
        ad.add("B2.2_repeated_root", "intermediate",
               "Solve y'' + p y' + q y = 0 with repeated characteristic root",
               "root r=" + std::to_string(r), "(C1 + C2 x) exp(r x)",
               "Boost.Autodiff residual + RK4 + GSL bsimp",
               [=]() -> Outcome {
                   double y0 = C1, yp0 = r * C1 + C2;
                   verify_ode(y, res, 0.0, {y0, yp0}, {0.3, 0.8, 1.2}, "repeated root");
                   auto sys = [=](const State2& s, State2& ds, double t) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = -p * s[1] - q * s[0];
                   };
                   double num = rk4_integrate(sys, State2{y0, yp0}, 0.0, 1.0, 400)[0];
                   check_close(num, y(1.0), 1e-6, "RK4");
                   double g0, g1;
                   gsl_bsimp_2([=](double t, const double* s, double* ds) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = -p * s[1] - q * s[0];
                   }, 0.0, y0, yp0, 1.0, 200, &g0, &g1);
                   check_close(g0, y(1.0), 1e-5, "GSL bsimp");
                   return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4 + GSL"};
               },
               [=]() -> harness::ProblemContract {
                   auto yr = [=](double x) {
                       using std::exp;
                       return (C1 + C2 * x) * exp(r * x);
                   };
                   double y0 = C1, yp0 = r * C1 + C2;
                   std::string inp = "y'' + (" + b2_ns(p) + ")*y' + (" + b2_ns(q) +
                                     ")*y = 0, y(0) = " + b2_ns(y0) +
                                     ", y'(0) = " + b2_ns(yp0);
                   return harness::make_problem_contract("B2.2_repeated_root", harness::ode_problem(inp), b2_samples({0.3, 0.8, 1.2}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B2.3 Complex conjugate roots: 35
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b2-3-" + std::to_string(i));
        double alpha = -1.0 + 0.25 * (i % 9);
        double beta = 0.7 + 0.35 * (i % 5);
        double C1 = double(rng.uniform_int(-2, 2)), C2 = double(rng.uniform_int(-2, 2));
        if (std::fabs(C1) < 0.5) C1 = 1.0;
        if (std::fabs(C2) < 0.5) C2 = 0.9;
        double p = -2.0 * alpha, q = alpha * alpha + beta * beta;
        auto y = [=](auto x) {
            using std::exp; using std::cos; using std::sin;
            return exp(alpha * x) * (C1 * cos(beta * x) + C2 * sin(beta * x));
        };
        auto res = [=](double x, const std::array<double, 3>& d) {
            (void)x;
            return d[2] + p * d[1] + q * d[0];
        };
        ad.add("B2.3_complex_roots", "intermediate",
               "Solve y'' + p y' + q y = 0 with complex conjugate characteristic roots",
               "alpha=" + fmt(alpha) + ", beta=" + fmt(beta),
               "exp(alpha x)(C1 cos beta x + C2 sin beta x)",
               "Boost.Autodiff residual + RK4 + GSL bsimp",
               [=]() -> Outcome {
                   double y0 = C1, yp0 = alpha * C1 + beta * C2;
                   verify_ode(y, res, 0.0, {y0, yp0}, {0.3, 0.9, 1.5}, "complex roots");
                   auto sys = [=](const State2& s, State2& ds, double t) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = -p * s[1] - q * s[0];
                   };
                   double num = rk4_integrate(sys, State2{y0, yp0}, 0.0, 1.5, 600)[0];
                   check_close(num, y(1.5), 1e-6, "RK4");
                   double g0, g1;
                   gsl_bsimp_2([=](double t, const double* s, double* ds) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = -p * s[1] - q * s[0];
                   }, 0.0, y0, yp0, 1.5, 300, &g0, &g1);
                   check_close(g0, y(1.5), 1e-5, "GSL bsimp");
                   return {"y(1.5)=" + fmt(y(1.5)), "autodiff + RK4 + GSL"};
               },
               [=]() -> harness::ProblemContract {
                   double ar = b2_q4(alpha), br = b2_q4(beta);
                   double pr = -2.0 * ar, qr = b2_q4(ar * ar + br * br);
                   double brEff = std::sqrt(std::max(0.0, qr - pr * pr / 4.0));
                   auto yr = [=](double x) {
                       using std::exp; using std::cos; using std::sin;
                       return exp(ar * x) * (C1 * cos(brEff * x) + C2 * sin(brEff * x));
                   };
                   double y0 = C1, yp0 = ar * C1 + brEff * C2;
                   std::string inp = "y'' + (" + b2_ns(pr) + ")*y' + (" + b2_ns(qr) +
                                     ")*y = 0, y(0) = " + b2_ns(y0) +
                                     ", y'(0) = " + b2_ns(yp0);
                   return harness::make_problem_contract("B2.3_complex_roots", harness::ode_problem(inp), b2_samples({0.3, 0.8, 1.2, 1.5}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B2.4 Polynomial right-hand side: 25
    harness::lazy_loop("ode", 15, [=](int i) mutable {
        Rng rng = rng_for("ode-b2-4-" + std::to_string(i));
        int r1 = -2 + (i % 4), r2 = r1 + 1 + (i % 2);
        double C1 = double(rng.uniform_int(-2, 2)), C2 = double(rng.uniform_int(-2, 2));
        if (std::fabs(C1) < 0.5) C1 = 1.0;
        if (std::fabs(C2) < 0.5) C2 = -1.0;
        double a0 = double(rng.uniform_int(-2, 2)), a1 = double(rng.uniform_int(-3, 3)),
               a2 = double(rng.uniform_int(-2, 2));
        double p = -(r1 + r2), q = double(r1 * r2);
        auto rhs = [=](double x) {
            return 2 * a2 + p * (a1 + 2 * a2 * x) + q * (a0 + a1 * x + a2 * x * x);
        };
        auto y = [=](auto x) {
            using std::exp;
            return C1 * exp(r1 * x) + C2 * exp(r2 * x) + a0 + a1 * x + a2 * x * x;
        };
        auto res = [=](double x, const std::array<double, 3>& d) {
            return d[2] + p * d[1] + q * d[0] - rhs(x);
        };
        ad.add("B2.4_polynomial_rhs", "intermediate",
               "Solve nonhomogeneous ODE with polynomial forcing",
               "y'' + " + fmt(p) + " y' + " + fmt(q) + " y = polynomial",
               "homogeneous + quadratic particular", "Boost.Autodiff residual + RK4",
               [=]() -> Outcome {
                   double y0 = C1 + C2 + a0, yp0 = r1 * C1 + r2 * C2 + a1;
                   verify_ode(y, res, 0.0, {y0, yp0}, {0.3, 0.8, 1.3}, "polynomial rhs");
                   auto sys = [=](const State2& s, State2& ds, double t) {
                       ds[0] = s[1];
                       ds[1] = -p * s[1] - q * s[0] + rhs(t);
                   };
                   double num = rk4_integrate(sys, State2{y0, yp0}, 0.0, 1.0, 600)[0];
                   check_close(num, y(1.0), 1e-6, "RK4");
                   return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4"};
               },
               [=]() -> harness::ProblemContract {
                   auto yr = [=](double x) {
                       using std::exp;
                       return C1 * exp(r1 * x) + C2 * exp(r2 * x) +
                              a0 + a1 * x + a2 * x * x;
                   };
                   double c0 = 2.0 * a2 + p * a1 + q * a0;
                   double c1 = 2.0 * p * a2 + q * a1;
                   double c2 = q * a2;
                   double y0 = C1 + C2 + a0;
                   double yp0 = r1 * C1 + r2 * C2 + a1;
                   std::string inp = "y'' + (" + b2_ns(p) + ")*y' + (" + b2_ns(q) +
                                     ")*y = (" + b2_ns(c0) + ") + (" + b2_ns(c1) +
                                     ")*x + (" + b2_ns(c2) + ")*x^2, y(0) = " +
                                     b2_ns(y0) + ", y'(0) = " + b2_ns(yp0);
                   return harness::make_problem_contract("B2.4_polynomial_rhs", harness::ode_problem(inp), b2_samples({0.3, 0.8, 1.3}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B2.5 Exponential / trigonometric forcing: 25
    harness::lazy_loop("ode", 15, [=](int i) mutable {
        if (i < 13) {
            Rng rng = rng_for("ode-b2-5-exp-" + std::to_string(i));
            double p = double(-2 + (i % 5));
            double q = 2.0 + (i % 3);
            if (q <= p * p / 4.0) q = p * p / 4.0 + 1.0;
            double c = 0.5 + 0.35 * (i % 4);
            double denom = c * c + p * c + q;
            if (std::fabs(denom) < 0.2) c += 0.6, denom = c * c + p * c + q;
            double A = 1.0 / denom;
            double alpha = -p / 2.0;
            double beta = std::sqrt(q - p * p / 4.0);
            double C1 = double(rng.uniform_int(-2, 2)), C2 = double(rng.uniform_int(-2, 2));
            if (std::fabs(C1) < 0.5) C1 = 1.0;
            if (std::fabs(C2) < 0.5) C2 = 1.0;
            auto y = [=](auto x) {
                using std::exp; using std::cos; using std::sin;
                return exp(alpha * x) * (C1 * cos(beta * x) + C2 * sin(beta * x)) + A * exp(c * x);
            };
            auto res = [=](double x, const std::array<double, 3>& d) {
                using std::exp;
                return d[2] + p * d[1] + q * d[0] - exp(c * x);
            };
            ad.add("B2.5_nonhomogeneous_exp_trig", "advanced",
                   "Solve y'' + p y' + q y = exp(c x) with resonant check",
                   "p=" + fmt(p) + ", q=" + fmt(q) + ", c=" + fmt(c),
                   "damped homogeneous + A exp(c x)", "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       double y0 = C1 + A, yp0 = alpha * C1 + beta * C2 + A * c;
                       verify_ode(y, res, 0.0, {y0, yp0}, {0.3, 0.8, 1.2}, "exp forcing");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           ds[0] = s[1];
                           ds[1] = -p * s[1] - q * s[0] + std::exp(c * t);
                       };
                       double num = rk4_integrate(sys, State2{y0, yp0}, 0.0, 1.0, 600)[0];
                       check_close(num, y(1.0), 1e-6, "RK4");
                       return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       double cr = b2_q4(c), qr = b2_q4(q);
                       double Ar = 1.0 / (cr * cr + p * cr + qr);
                       double alphar = -p / 2.0;
                       double betar = std::sqrt(std::max(0.0, qr - p * p / 4.0));
                       auto yr = [=](double x) {
                           using std::exp; using std::cos; using std::sin;
                           return exp(alphar * x) *
                                      (C1 * cos(betar * x) + C2 * sin(betar * x)) +
                                  Ar * exp(cr * x);
                       };
                       double y0 = C1 + Ar;
                       double yp0 = alphar * C1 + betar * C2 + Ar * cr;
                       std::string inp = "y'' + (" + b2_ns(p) + ")*y' + (" + b2_ns(qr) +
                                         ")*y = exp((" + b2_ns(cr) + ")*x), y(0) = " +
                                         b2_ns(y0) + ", y'(0) = " + b2_ns(yp0);
                       return harness::make_problem_contract("B2.5_nonhomogeneous_exp_trig", harness::ode_problem(inp), b2_samples({0.3, 0.8, 1.2}, yr).dump(), "symbolic_samples", 1e-4, 1e-4, false);
                   });
        } else {
            Rng rng = rng_for("ode-b2-5-trig-" + std::to_string(i));
            double q = 0.8 + 0.45 * (i % 5);
            double w = 0.4 + 0.3 * (i % 4);
            if (std::fabs(q - w * w) < 0.2) w += 0.45;
            double A = 1.0 / (q - w * w);
            double beta = std::sqrt(q);
            double C1 = double(rng.uniform_int(-2, 2)), C2 = double(rng.uniform_int(-2, 2));
            if (std::fabs(C1) < 0.5) C1 = 1.0;
            if (std::fabs(C2) < 0.5) C2 = -1.0;
            auto y = [=](auto x) {
                using std::cos; using std::sin;
                return C1 * cos(beta * x) + C2 * sin(beta * x) + A * sin(w * x);
            };
            auto res = [=](double x, const std::array<double, 3>& d) {
                return d[2] + q * d[0] - std::sin(w * x);
            };
            ad.add("B2.5_nonhomogeneous_exp_trig", "advanced",
                   "Solve y'' + q y = sin(w x) with nonresonant particular",
                   "q=" + fmt(q) + ", w=" + fmt(w), "sin(beta x), cos(beta x) + A sin(w x)",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       double y0 = C1, yp0 = beta * C2 + A * w;
                       verify_ode(y, res, 0.0, {y0, yp0}, {0.3, 0.8, 1.2}, "sin forcing");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           ds[0] = s[1];
                           ds[1] = -q * s[0] + std::sin(w * t);
                       };
                       double num = rk4_integrate(sys, State2{y0, yp0}, 0.0, 1.0, 600)[0];
                       check_close(num, y(1.0), 1e-6, "RK4");
                       return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       double qr = b2_q4(q), wr = b2_q4(w);
                       double Ar = 1.0 / (qr - wr * wr);
                       double betar = std::sqrt(qr);
                       auto yr = [=](double x) {
                           using std::cos; using std::sin;
                           return C1 * cos(betar * x) + C2 * sin(betar * x) +
                                  Ar * sin(wr * x);
                       };
                       double y0 = C1;
                       double yp0 = betar * C2 + Ar * wr;
                       std::string inp = "y'' + (" + b2_ns(qr) + ")*y = sin((" +
                                         b2_ns(wr) + ")*x), y(0) = " + b2_ns(y0) +
                                         ", y'(0) = " + b2_ns(yp0);
                       return harness::make_problem_contract("B2.5_nonhomogeneous_exp_trig", harness::ode_problem(inp), b2_samples({0.3, 0.8, 1.2}, yr).dump(), "symbolic_samples", 1e-4, 1e-4, false);
                   });
        }
    });

    // B2.6 Euler-Cauchy equations: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b2-6-" + std::to_string(i));
        double C1 = double(rng.uniform_int(-2, 2)), C2 = double(rng.uniform_int(-2, 2));
        if (std::fabs(C1) < 0.5) C1 = 1.0;
        if (std::fabs(C2) < 0.5) C2 = 1.5;
        if (i < 15) {
            int m1 = -2 + (i % 4);
            int m2 = m1 + 1 + (i % 3);
            double a = 1.0 - (m1 + m2), b = double(m1 * m2);
            auto y = [=](auto x) {
                using std::pow;
                return C1 * pow(x, m1) + C2 * pow(x, m2);
            };
            auto res = [=](double x, const std::array<double, 3>& d) {
                return x * x * d[2] + a * x * d[1] + b * d[0];
            };
            ad.add("B2.6_euler_cauchy", "intermediate",
                   "Solve Euler-Cauchy equation x^2 y'' + a x y' + b y = 0",
                   "m1=" + std::to_string(m1) + ", m2=" + std::to_string(m2),
                   "C1 x^m1 + C2 x^m2", "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       double y0 = C1 + C2, yp0 = m1 * C1 + m2 * C2;
                       verify_ode(y, res, 1.0, {y0, yp0}, {1.2, 1.5, 2.0}, "euler-cauchy distinct");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           ds[0] = s[1];
                           ds[1] = -(a * t * s[1] + b * s[0]) / (t * t);
                       };
                       double num = rk4_integrate(sys, State2{y0, yp0}, 1.0, 2.0, 500)[0];
                       check_close(num, y(2.0), 1e-6, "RK4");
                       return {"y(2)=" + fmt(y(2.0)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) {
                           using std::pow;
                           return C1 * pow(x, m1) + C2 * pow(x, m2);
                       };
                       double y0 = C1 + C2, yp0 = m1 * C1 + m2 * C2;
                       std::string inp = "x^2*y'' + (" + b2_ns(a) +
                                         ")*x*y' + (" + b2_ns(b) +
                                         ")*y = 0, y(1) = " + b2_ns(y0) +
                                         ", y'(1) = " + b2_ns(yp0);
                       return harness::make_problem_contract("B2.6_euler_cauchy", harness::ode_problem(inp), b2_samples({1.2, 1.5, 2.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else {
            int m = -1 + ((i - 15) % 4);
            double a = 1.0 - 2.0 * m, b = double(m * m);
            auto y = [=](auto x) {
                using std::log; using std::pow;
                return (C1 + C2 * log(x)) * pow(x, m);
            };
            auto res = [=](double x, const std::array<double, 3>& d) {
                return x * x * d[2] + a * x * d[1] + b * d[0];
            };
            ad.add("B2.6_euler_cauchy", "advanced",
                   "Solve Euler-Cauchy equation with repeated indicial root",
                   "repeated m=" + std::to_string(m), "(C1 + C2 ln x) x^m",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       double y0 = C1, yp0 = m * C1 + C2;
                       verify_ode(y, res, 1.0, {y0, yp0}, {1.2, 1.5, 2.0}, "euler-cauchy repeated");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           ds[0] = s[1];
                           ds[1] = -(a * t * s[1] + b * s[0]) / (t * t);
                       };
                       double num = rk4_integrate(sys, State2{y0, yp0}, 1.0, 2.0, 500)[0];
                       check_close(num, y(2.0), 1e-6, "RK4");
                       return {"y(2)=" + fmt(y(2.0)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) {
                           using std::log; using std::pow;
                           return (C1 + C2 * log(x)) * pow(x, m);
                       };
                       double y0 = C1, yp0 = m * C1 + C2;
                       std::string inp = "x^2*y'' + (" + b2_ns(a) +
                                         ")*x*y' + (" + b2_ns(b) +
                                         ")*y = 0, y(1) = " + b2_ns(y0) +
                                         ", y'(1) = " + b2_ns(yp0);
                       return harness::make_problem_contract("B2.6_euler_cauchy", harness::ode_problem(inp), b2_samples({1.2, 1.5, 2.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        }
    });

    // B2.7 Boundary value problems: 15
    harness::lazy_loop("ode", 15, [=](int i) mutable {
        double k = 0.7 + 0.11 * i;
        auto y = [=](auto x) { using std::sin; return sin(k * x); };
        auto res = [=](double x, const std::array<double, 3>& d) {
            (void)x;
            return d[2] + k * k * d[0];
        };
        ad.add("B2.7_boundary_value_problems", "advanced",
               "Solve BVP y'' + k^2 y = 0, y(0)=0, y(1)=sin(k)",
               "k=" + fmt(k), "y=sin(k x)", "Boost.Autodiff residual + Dirichlet BC checks",
               [=]() -> Outcome {
                   verify_ode(y, res, 0.0, {0.0, k}, {0.2, 0.5, 0.8, 1.0}, "bvp");
                   check_close(y(0.0), 0.0, 1e-12, "left BC");
                   check_close(y(1.0), std::sin(k), 1e-12, "right BC");
                   return {"y(1)=" + fmt(y(1.0)), "residual + BC"};
               },
               [=]() -> harness::ProblemContract {
                   double kr = b2_q4(k);
                   double k2 = b2_q4(kr * kr);
                   double keff = std::sqrt(k2);
                   double beta = std::sin(kr);
                   auto yr = [=](double x) {
                       using std::sin;
                       return beta * sin(keff * x) / sin(keff);
                   };
                   harness::cjson fields = harness::cjson::object();
                   fields["equation"] = "y'' + (" + b2_ns(k2) + ")*y = 0";
                   fields["a"] = 0;
                   fields["b"] = 1;
                   fields["alpha"] = 0;
                   fields["beta"] = harness::jsafe_num(beta);
                   return harness::make_problem_contract("B2.7_boundary_value_problems", harness::topic_problem("ode.bvp_symbolic", fields), b2_samples({0.2, 0.5, 0.8}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });
}

} // namespace

void register_ode_b2() {
    register_B2();
}
