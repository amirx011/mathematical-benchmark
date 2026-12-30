// SPDX-License-Identifier: GPL-3.0-or-later
#include "ode_common.hpp"

using namespace odeh;

namespace {

inline double b4_q4(double v) { return std::round(v * 10000.0) / 10000.0; }
inline std::string b4_ns(double v) { return harness::num_str(v, 12); }

harness::cjson b4_samples(const std::vector<double>& xs,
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

double b4_implicit_euler(const std::function<double(double, double)>& f,
                         double x0, double y0, double xend, double h) {
    int steps = (int)std::llround((xend - x0) / h);
    double y = y0;
    for (int i = 1; i <= steps; ++i) {
        double xnew = x0 + i * h;
        double z = y;
        for (int iter = 0; iter < 40; ++iter) {
            double fz = f(xnew, z);
            const double eps = 1e-7;
            double df = (f(xnew, z + eps) - f(xnew, z - eps)) / (2.0 * eps);
            double F = z - y - h * fz;
            double dF = 1.0 - h * df;
            double dz = F / dF;
            z -= dz;
            if (std::fabs(dz) < 1e-12) break;
        }
        y = z;
    }
    return y;
}

// B4: Stiff ODEs (130 tests)
void register_B4() {
    Adder ad(530);

    // B4.1 Stiff scalar relaxation: 30
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b4-1-" + std::to_string(i));
        double a = 20.0 + 6.0 * (i % 8);
        double g = rng.uniform_real(-1.0, 1.0);
        double y0 = g + rng.uniform_real(0.5, 2.0) * (i % 2 ? 1.0 : -1.0);
        auto y = [=](auto x) {
            using std::exp;
            return g + (y0 - g) * exp(-a * x);
        };
        auto res = [=](double x, const std::array<double, 2>& d) {
            (void)x;
            return d[1] + a * (d[0] - g);
        };
        ad.add("B4.1_stiff_scalar_relaxation", "advanced",
               "Solve stiff relaxation ODE y'=-a(y-g)",
               "a=" + fmt(a) + ", g=" + fmt(g) + ", y(0)=" + fmt(y0),
               "g + (y0-g) e^{-a x}", "Boost.Autodiff residual + GSL bsimp stiff integrator",
               [=]() -> Outcome {
                   verify_ode(y, res, 0.0, {y0, -a * (y0 - g)}, {0.02, 0.05, 0.1, 0.4},
                              "stiff relaxation", 1e-5);
                   double num = gsl_bsimp_1([=](double t, double v) {
                       (void)t;
                       return -a * (v - g);
                   }, 0.0, y0, 0.4, 200);
                   check_close(num, y(0.4), 1e-4, "GSL bsimp vs analytic");
                   return {"y(0.4)=" + fmt(y(0.4)), "autodiff + GSL bsimp"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   fields["f"] = "-" + b4_ns(a) + "*(y - (" + b4_ns(g) + "))";
                   fields["x0"] = 0.0;
                   fields["y0"] = harness::jsafe_num(y0);
                   fields["xend"] = 0.4;
                   fields["h"] = 0.01;
                   auto f = [=](double, double v) { return -a * (v - g); };
                   double expected = b4_implicit_euler(f, 0.0, y0, 0.4, 0.01);
                   harness::cjson exp = harness::cjson::object();
                   exp["numeric_value"] = harness::jsafe_num(expected);
                   return harness::make_problem_contract("B4.1_stiff_scalar_relaxation", harness::topic_problem("ode.stiff", fields), exp.dump(), "named_values", 1e-5, 1e-5, false);
               });
    });

    // B4.2 Stiff 2x2 linear systems: 25
    const int pp[5] = {0, 0, 1, -1, 1};
    const int qq[5] = {0, 1, 0, 1, 2};
    harness::lazy_loop("ode", 15, [=](int i) mutable {
        Rng rng = rng_for("ode-b4-2-" + std::to_string(i));
        double p = pp[i % 5], q = qq[i % 5];
        double l1 = -(20.0 + 5.0 * (i % 6));
        double l2 = -0.4 - 0.1 * (i % 4);
        double v0 = double(rng.uniform_int(-2, 2)), v1 = double(rng.uniform_int(-2, 2));
        Mat P(2, 2), D(2, 2);
        P << 1, p, q, 1;
        D << l1, 0, 0, l2;
        Mat Pi = P.inverse();
        Mat A = P * D * Pi;
        Eigen::Vector2d c = Pi * Eigen::Vector2d(v0, v1);
        auto y1 = [=](auto x) {
            using std::exp;
            return c(0) * exp(l1 * x) + p * c(1) * exp(l2 * x);
        };
        auto y2 = [=](auto x) {
            using std::exp;
            return q * c(0) * exp(l1 * x) + c(1) * exp(l2 * x);
        };
        double A00 = A(0, 0), A01 = A(0, 1), A10 = A(1, 0), A11 = A(1, 1);
        auto res1 = [=](double x, const std::array<double, 2>& d) {
            (void)x;
            return d[1] - (A00 * d[0] + A01 * y2(x));
        };
        auto res2 = [=](double x, const std::array<double, 2>& d) {
            (void)x;
            return d[1] - (A10 * y1(x) + A11 * d[0]);
        };
        ad.add("B4.2_stiff_linear_systems", "advanced",
               "Solve stiff 2x2 linear system with eigenvalues -large and -small",
               "lambda1=" + fmt(l1) + ", lambda2=" + fmt(l2),
               "eigen-decomposition exponential solution",
               "Boost.Autodiff residual + GSL bsimp",
               [=]() -> Outcome {
                   verify_ode(y1, res1, 0.0, {y1(0.0)}, {0.05, 0.2, 0.8}, "stiff sys1", 1e-5);
                   verify_ode(y2, res2, 0.0, {y2(0.0)}, {0.05, 0.2, 0.8}, "stiff sys2", 1e-5);
                   double o0, o1;
                   gsl_bsimp_2([=](double t, const double* s, double* ds) {
                       (void)t;
                       ds[0] = A00 * s[0] + A01 * s[1];
                       ds[1] = A10 * s[0] + A11 * s[1];
                   }, 0.0, v0, v1, 1.0, 120, &o0, &o1);
                   check_close(o0, y1(1.0), 1e-3, "bsimp y1");
                   check_close(o1, y2(1.0), 1e-3, "bsimp y2");
                   return {"Y(1)=(" + fmt(y1(1.0)) + "," + fmt(y2(1.0)) + ")",
                           "autodiff + GSL bsimp"};
               },
               [=]() -> harness::ProblemContract {
                   double det = 1.0 - p * q;
                   double c0 = (v0 - p * v1) / det;
                   double c1 = (-q * v0 + v1) / det;
                   auto comp1 = [=](double x) {
                       using std::exp;
                       return c0 * exp(l1 * x) + p * c1 * exp(l2 * x);
                   };
                   auto comp2 = [=](double x) {
                       using std::exp;
                       return q * c0 * exp(l1 * x) + c1 * exp(l2 * x);
                   };
                   bool use1 = std::fabs(comp1(0.05)) + std::fabs(comp1(0.1)) >=
                               std::fabs(comp2(0.05)) + std::fabs(comp2(0.1));
                   std::function<double(double)> yr =
                       use1 ? std::function<double(double)>(comp1)
                            : std::function<double(double)>(comp2);
                   double y0 = use1 ? v0 : v1;
                   double yp0 = use1 ? (c0 * l1 + p * c1 * l2)
                                     : (q * c0 * l1 + c1 * l2);
                   double oP = b4_q4(-(l1 + l2)), oQ = b4_q4(l1 * l2);
                   std::string inp = "y'' + (" + b4_ns(oP) + ")*y' + (" + b4_ns(oQ) +
                                     ")*y = 0, y(0) = " + b4_ns(y0) +
                                     ", y'(0) = " + b4_ns(yp0);
                   return harness::make_problem_contract("B4.2_stiff_linear_systems", harness::ode_problem(inp), b4_samples({0.02, 0.05, 0.1}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B4.3 Stiff nonlinear/forced tracking: 25
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-b4-3-" + std::to_string(i));
        double a = 15.0 + 4.0 * (i % 8);
        double C = double(rng.uniform_int(-2, 2));
        if (std::fabs(C) < 0.5) C = 1.0;
        double w = 0.8 + 0.3 * (i % 4);
        auto y = [=](auto x) {
            using std::cos; using std::sin; using std::exp;
            return (i % 2 == 0) ? (cos(w * x) + C * exp(-a * x))
                                : (sin(w * x) + C * exp(-a * x));
        };
        auto res = [=](double x, const std::array<double, 2>& d) {
            using std::sin; using std::cos;
            double target = (i % 2 == 0) ? std::cos(w * x) : std::sin(w * x);
            double target_d = (i % 2 == 0) ? -w * std::sin(w * x) : w * std::cos(w * x);
            return d[1] + a * (d[0] - target) - target_d;
        };
        ad.add("B4.3_stiff_nonlinear_tracking", "advanced",
               "Solve stiff forced tracking ODE with fast transient",
               "a=" + fmt(a) + ", forcing frequency=" + fmt(w),
               "forcing function + C exp(-a x)", "Boost.Autodiff residual + GSL bsimp",
               [=]() -> Outcome {
                   double y0 = (i % 2 == 0 ? 1.0 : 0.0) + C;
                   verify_ode(y, res, 0.0, {y0}, {0.03, 0.08, 0.3}, "stiff tracking", 1e-5);
                   auto f = [=](double t, double v) {
                       using std::sin; using std::cos;
                       double target = (i % 2 == 0) ? std::cos(w * t) : std::sin(w * t);
                       double target_d = (i % 2 == 0) ? -w * std::sin(w * t) : w * std::cos(w * t);
                       return -a * (v - target) + target_d;
                   };
                   double num = gsl_bsimp_1(f, 0.0, y0, 0.4, 160);
                   check_close(num, y(0.4), 1e-3, "bsimp stiff tracking");
                   return {"y(0.4)=" + fmt(y(0.4)), "autodiff + GSL bsimp"};
               },
               [=]() -> harness::ProblemContract {
                   double ar = a, wr = b4_q4(w);
                   bool even = (i % 2 == 0);
                   double y0 = (even ? 1.0 : 0.0) + C;
                   std::string fs;
                   if (even) {
                       fs = "-" + b4_ns(ar) + "*(y - cos((" + b4_ns(wr) +
                            ")*x)) - " + b4_ns(wr) + "*sin((" + b4_ns(wr) + ")*x)";
                   } else {
                       fs = "-" + b4_ns(ar) + "*(y - sin((" + b4_ns(wr) +
                            ")*x)) + " + b4_ns(wr) + "*cos((" + b4_ns(wr) + ")*x)";
                   }
                   harness::cjson fields = harness::cjson::object();
                   fields["f"] = fs;
                   fields["x0"] = 0.0;
                   fields["y0"] = harness::jsafe_num(y0);
                   fields["xend"] = 0.4;
                   fields["h"] = 0.01;
                   auto f = [=](double x, double v) {
                       using std::sin; using std::cos;
                       if (even) return -ar * (v - cos(wr * x)) - wr * sin(wr * x);
                       return -ar * (v - sin(wr * x)) + wr * cos(wr * x);
                   };
                   double expected = b4_implicit_euler(f, 0.0, y0, 0.4, 0.01);
                   harness::cjson exp = harness::cjson::object();
                   exp["numeric_value"] = harness::jsafe_num(expected);
                   return harness::make_problem_contract("B4.3_stiff_nonlinear_tracking", harness::topic_problem("ode.stiff", fields), exp.dump(), "named_values", 1e-5, 1e-5, false);
               });
    });

    // B4.4 Stability functions of implicit methods: 25
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        double lam = -(10.0 + 4.0 * (i % 8));
        double h = 0.05 + 0.02 * (i % 4);
        double z = lam * h;
        ad.add("B4.4_implicit_method_stability", "advanced",
               "Analyze implicit Euler/trapezoidal stability on y'=lambda y",
               "lambda=" + fmt(lam) + ", h=" + fmt(h),
               "|R(z)|<=1 for z<0", "Backward Euler/trapezoid stability functions + GSL bsimp",
               [=]() -> Outcome {
                   double R_be = 1.0 / (1.0 - z);
                   double R_tr = (1.0 + z / 2.0) / (1.0 - z / 2.0);
                   double ex = std::exp(z);
                   check_true(std::fabs(R_be) <= 1.0 + 1e-12, "backward Euler A-stability");
                   check_true(std::fabs(R_tr) <= 1.0 + 1e-12, "trapezoid A-stability");
                   check_true(std::fabs(ex) <= 1.0 + 1e-12, "exact decay");
                   check_true(R_be > 0 && std::fabs(R_be - 1.0 / (1.0 - z)) < 1e-12,
                              "backward Euler formula");
                   double num = gsl_bsimp_1([=](double t, double v) {
                       (void)t;
                       return lam * v;
                   }, 0.0, 1.0, 1.0, 120);
                   check_close(num, std::exp(lam), 1e-3 * std::max(1.0, std::exp(lam)),
                               "GSL bsimp stiff decay");
                   return {"R_be=" + fmt(R_be) + ", R_tr=" + fmt(R_tr),
                           "stability formulas + GSL bsimp"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   fields["f"] = b4_ns(lam) + "*y";
                   fields["x0"] = 0.0;
                   fields["y0"] = 1.0;
                   fields["xend"] = h;
                   fields["h"] = h;
                   double expected = 1.0 / (1.0 - lam * h);
                   harness::cjson exp = harness::cjson::object();
                   exp["numeric_value"] = harness::jsafe_num(expected);
                   return harness::make_problem_contract("B4.4_implicit_method_stability", harness::topic_problem("ode.stiff", fields), exp.dump(), "named_values", 1e-6, 1e-6, false);
               });
    });

    // B4.5 Boundary layers / singular perturbations: 25
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        double eps = 0.06 + 0.02 * (i % 6);
        double a = 0.6 + 0.2 * (i % 5);
        double rate = a / eps;
        double denom = 1.0 - std::exp(-rate);
        auto y = [=](auto x) {
            using std::exp;
            return (1.0 - exp(-rate * x)) / denom;
        };
        auto res = [=](double x, const std::array<double, 3>& d) {
            (void)x;
            return eps * d[2] + a * d[1];
        };
        ad.add("B4.5_boundary_layers", "edge",
               "Solve singular perturbation boundary-layer problem eps y'' + a y' = 0",
               "eps=" + fmt(eps) + ", a=" + fmt(a),
               "y=(1-e^{-a x/eps})/(1-e^{-a/eps})", "Boost.Autodiff residual + boundary conditions",
               [=]() -> Outcome {
                   verify_ode(y, res, 0.0, {0.0, rate / denom}, {0.05, 0.2, 0.5, 0.9}, "boundary layer", 1e-4);
                   check_close(y(0.0), 0.0, 1e-12, "BC at 0");
                   check_close(y(1.0), 1.0, 1e-10, "BC at 1");
                   check_true(y(0.05) < 1.0 && y(0.05) >= 0.0, "boundary layer profile in [0,1]");
                   return {"y(0.5)=" + fmt(y(0.5)), "autodiff residual + BC"};
               },
               [=]() -> harness::ProblemContract {
                   double epsr = b4_q4(eps), ar = b4_q4(a);
                   double rate = ar / epsr;
                   double denom = 1.0 - std::exp(-rate);
                   auto yr = [=](double x) {
                       using std::exp;
                       return (1.0 - exp(-rate * x)) / denom;
                   };
                   harness::cjson fields = harness::cjson::object();
                   fields["equation"] = "(" + b4_ns(epsr) + ")*y'' + (" +
                                        b4_ns(ar) + ")*y' = 0";
                   fields["a"] = 0;
                   fields["b"] = 1;
                   fields["alpha"] = 0;
                   fields["beta"] = 1;
                   return harness::make_problem_contract("B4.5_boundary_layers", harness::topic_problem("ode.bvp_symbolic", fields), b4_samples({0.05, 0.2, 0.5, 0.9}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });
}

} // namespace

void register_ode_b4() {
    register_B4();
}
