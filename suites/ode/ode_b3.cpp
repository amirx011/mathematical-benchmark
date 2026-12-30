// SPDX-License-Identifier: GPL-3.0-or-later
#include "ode_common.hpp"

using namespace odeh;

namespace {

inline double b3_q4(double v) { return std::round(v * 10000.0) / 10000.0; }
inline std::string b3_ns(double v) { return harness::num_str(v, 12); }

harness::cjson b3_samples(const std::vector<double>& xs,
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

// B3: Higher-order ODEs and systems (130 tests)
void register_B3() {
    Adder ad(400);

    // B3.1 Third-order constant coefficient: 30
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b3-1-" + std::to_string(i));
        int r1 = -2 + (i % 4);
        int r2 = r1 + 1;
        int r3 = r1 + 2 + (i % 2);
        double C1 = double(rng.uniform_int(-2, 2)), C2 = double(rng.uniform_int(-2, 2)),
               C3 = double(rng.uniform_int(-2, 2));
        if (std::fabs(C1) < 0.5) C1 = 1.0;
        if (std::fabs(C2) < 0.5) C2 = -0.8;
        if (std::fabs(C3) < 0.5) C3 = 0.6;
        auto p = ml::poly_mul_real(ml::poly_mul_real({-double(r1), 1.0}, {-double(r2), 1.0}),
                                   {-double(r3), 1.0});
        double p0 = p[0], p1 = p[1], p2 = p[2];
        auto y = [=](auto x) {
            using std::exp;
            return C1 * exp(r1 * x) + C2 * exp(r2 * x) + C3 * exp(r3 * x);
        };
        auto res = [=](double x, const std::array<double, 4>& d) {
            (void)x;
            return d[3] + p2 * d[2] + p1 * d[1] + p0 * d[0];
        };
        ad.add("B3.1_third_order_constant_coefficients", "intermediate",
               "Solve third-order linear ODE with distinct real roots",
               "roots {" + std::to_string(r1) + "," + std::to_string(r2) + "," +
                   std::to_string(r3) + "}",
               "sum Ci exp(ri x)", "Boost.Autodiff residual + RK4 system",
               [=]() -> Outcome {
                   double y0 = C1 + C2 + C3;
                   double y1 = r1 * C1 + r2 * C2 + r3 * C3;
                   double y2 = r1 * r1 * C1 + r2 * r2 * C2 + r3 * r3 * C3;
                   verify_ode_order<3>(y, res, 0.0, {y0, y1, y2}, {0.2, 0.5, 0.9}, "third order");
                   auto sys = [=](const State3& s, State3& ds, double t) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = s[2];
                       ds[2] = -p2 * s[2] - p1 * s[1] - p0 * s[0];
                   };
                   double num = rk4_integrate(sys, State3{y0, y1, y2}, 0.0, 1.0, 800)[0];
                   check_close(num, y(1.0), 1e-6, "RK4 third-order system");
                   return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4"};
               },
               [=]() -> harness::ProblemContract {
                   auto yr = [=](double x) {
                       using std::exp;
                       return C1 * exp(r1 * x) + C2 * exp(r2 * x) + C3 * exp(r3 * x);
                   };
                   double y0 = C1 + C2 + C3;
                   double y1ic = r1 * C1 + r2 * C2 + r3 * C3;
                   double y2ic = r1 * r1 * C1 + r2 * r2 * C2 + r3 * r3 * C3;
                   std::string inp = std::string("y''' + (") + b3_ns(p2) + ")*y'' + (" +
                                     b3_ns(p1) + ")*y' + (" + b3_ns(p0) +
                                     ")*y = 0, y(0) = " + b3_ns(y0) +
                                     ", y'(0) = " + b3_ns(y1ic) +
                                     ", y''(0) = " + b3_ns(y2ic);
                   return harness::make_problem_contract("B3.1_third_order_constant_coefficients", harness::ode_problem(inp), b3_samples({0.2, 0.5, 0.9}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B3.2 Fourth-order constant coefficient: 25
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-b3-2-" + std::to_string(i));
        std::vector<int> roots;
        while (roots.size() < 4) {
            int r = rng.uniform_int(-3, 3);
            if (std::find(roots.begin(), roots.end(), r) == roots.end()) roots.push_back(r);
        }
        std::vector<double> C(4);
        for (auto& v : C) {
            v = double(rng.uniform_int(-2, 2));
            if (std::fabs(v) < 0.5) v = 1.0;
        }
        std::vector<double> p = {1.0};
        for (int r : roots) p = ml::poly_mul_real(p, {-double(r), 1.0});
        double p0 = p[0], p1 = p[1], p2 = p[2], p3 = p[3];
        auto y = [=](auto x) {
            using std::exp;
            return C[0] * exp(roots[0] * x) + C[1] * exp(roots[1] * x) +
                   C[2] * exp(roots[2] * x) + C[3] * exp(roots[3] * x);
        };
        auto res = [=](double x, const std::array<double, 5>& d) {
            (void)x;
            return d[4] + p3 * d[3] + p2 * d[2] + p1 * d[1] + p0 * d[0];
        };
        ad.add("B3.2_fourth_order_constant_coefficients", "advanced",
               "Solve fourth-order linear ODE with four distinct real roots",
               "roots {" + std::to_string(roots[0]) + "," + std::to_string(roots[1]) + "," +
                   std::to_string(roots[2]) + "," + std::to_string(roots[3]) + "}",
               "sum Ci exp(ri x)", "Boost.Autodiff order-4 residual + RK4 state system",
               [=]() -> Outcome {
                   std::array<double, 4> ic{};
                   for (int k = 0; k < 4; ++k)
                       for (int j = 0; j < 4; ++j) ic[k] += C[j] * std::pow(roots[j], k);
                   verify_ode_order<4>(y, res, 0.0, {ic[0], ic[1], ic[2], ic[3]}, {0.2, 0.5, 0.8}, "fourth order");
                   auto sys = [=](const State4& s, State4& ds, double t) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = s[2];
                       ds[2] = s[3];
                       ds[3] = -p3 * s[3] - p2 * s[2] - p1 * s[1] - p0 * s[0];
                   };
                   double num = rk4_integrate(sys, State4{ic[0], ic[1], ic[2], ic[3]}, 0.0, 0.8, 800)[0];
                   check_close(num, y(0.8), 1e-6, "RK4 fourth-order system");
                   return {"y(0.8)=" + fmt(y(0.8)), "autodiff + RK4"};
               },
               [=]() -> harness::ProblemContract {
                   auto yr = [=](double x) {
                       using std::exp;
                       return C[0] * exp(roots[0] * x) + C[1] * exp(roots[1] * x) +
                              C[2] * exp(roots[2] * x) + C[3] * exp(roots[3] * x);
                   };
                   std::array<double, 4> ic{};
                   for (int k = 0; k < 4; ++k)
                       for (int j = 0; j < 4; ++j) ic[k] += C[j] * std::pow(roots[j], k);
                   std::string inp = "y'''' + (" + b3_ns(p3) + ")*y''' + (" +
                                     b3_ns(p2) + ")*y'' + (" + b3_ns(p1) +
                                     ")*y' + (" + b3_ns(p0) + ")*y = 0, y(0) = " +
                                     b3_ns(ic[0]) + ", y'(0) = " + b3_ns(ic[1]) +
                                     ", y''(0) = " + b3_ns(ic[2]) +
                                     ", y'''(0) = " + b3_ns(ic[3]);
                   return harness::make_problem_contract("B3.2_fourth_order_constant_coefficients", harness::ode_problem(inp), b3_samples({0.2, 0.5, 0.8}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B3.3 Reduction of order and variable coefficients: 25
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-b3-3-" + std::to_string(i));
        double C1 = double(rng.uniform_int(-2, 2)), C2 = double(rng.uniform_int(-2, 2));
        if (std::fabs(C1) < 0.5) C1 = 1.0;
        if (std::fabs(C2) < 0.5) C2 = 1.2;
        if (i < 15) {
            int m = i % 5;
            auto y = [=](auto x) {
                using std::pow;
                return C1 * pow(x, m) + C2 * pow(x, m + 1);
            };
            auto res = [=](double x, const std::array<double, 3>& d) {
                return d[2] - (2.0 * m / x) * d[1] + (double(m) * (m + 1) / (x * x)) * d[0];
            };
            ad.add("B3.3_reduction_of_order", "advanced",
                   "Solve variable-coefficient ODE y'' - (2m/x)y' + m(m+1)/x^2 y = 0",
                   "m=" + std::to_string(m), "C1 x^m + C2 x^(m+1)",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       double y0 = C1 + C2, yp0 = m * C1 + (m + 1) * C2;
                       verify_ode(y, res, 1.0, {y0, yp0}, {1.2, 1.5, 2.0}, "power solutions");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           ds[0] = s[1];
                           ds[1] = (2.0 * m / t) * s[1] -
                                   (double(m) * (m + 1) / (t * t)) * s[0];
                       };
                       double num = rk4_integrate(sys, State2{y0, yp0}, 1.0, 2.0, 600)[0];
                       check_close(num, y(2.0), 1e-6, "RK4");
                       return {"y(2)=" + fmt(y(2.0)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) {
                           using std::pow;
                           return C1 * pow(x, m) + C2 * pow(x, m + 1);
                       };
                       double y0 = C1 + C2, yp0 = m * C1 + (m + 1) * C2;
                       std::string inp = "y'' - (" + b3_ns(2.0 * m) +
                                         "/x)*y' + (" + b3_ns(double(m) * (m + 1)) +
                                         "/x^2)*y = 0, y(1) = " + b3_ns(y0) +
                                         ", y'(1) = " + b3_ns(yp0);
                       return harness::make_problem_contract("B3.3_reduction_of_order", harness::ode_problem(inp), b3_samples({1.2, 1.5, 2.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        } else {
            int m = -1 + ((i - 15) % 4);
            auto y = [=](auto x) {
                using std::log; using std::pow;
                return (C1 + C2 * log(x)) * pow(x, m);
            };
            auto a = 1.0 - 2.0 * m;
            double b = double(m * m);
            auto res = [=](double x, const std::array<double, 3>& d) {
                return x * x * d[2] + a * x * d[1] + b * d[0];
            };
            ad.add("B3.3_reduction_of_order", "advanced",
                   "Solve variable-coefficient Euler equation with logarithm solution",
                   "repeated m=" + std::to_string(m), "(C1 + C2 ln x) x^m",
                   "Boost.Autodiff residual + RK4",
                   [=]() -> Outcome {
                       double y0 = C1, yp0 = m * C1 + C2;
                       verify_ode(y, res, 1.0, {y0, yp0}, {1.2, 1.5, 2.0}, "log solution");
                       auto sys = [=](const State2& s, State2& ds, double t) {
                           ds[0] = s[1];
                           ds[1] = -(a * t * s[1] + b * s[0]) / (t * t);
                       };
                       double num = rk4_integrate(sys, State2{y0, yp0}, 1.0, 2.0, 600)[0];
                       check_close(num, y(2.0), 1e-6, "RK4");
                       return {"y(2)=" + fmt(y(2.0)), "autodiff + RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto yr = [=](double x) {
                           using std::log; using std::pow;
                           return (C1 + C2 * log(x)) * pow(x, m);
                       };
                       double y0 = C1, yp0 = m * C1 + C2;
                       std::string inp = "x^2*y'' + (" + b3_ns(a) +
                                         ")*x*y' + (" + b3_ns(b) +
                                         ")*y = 0, y(1) = " + b3_ns(y0) +
                                         ", y'(1) = " + b3_ns(yp0);
                       return harness::make_problem_contract("B3.3_reduction_of_order", harness::ode_problem(inp), b3_samples({1.2, 1.5, 2.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        }
    });

    // B3.4 Systems Y' = A Y: 30
    struct Pair { int p, q; };
    const std::vector<Pair> pairs = {{0, 0}, {0, 1}, {0, 2}, {1, 0}, {1, 2},
                                     {-1, 0}, {-1, 1}, {-1, 2}};
    const double lvals[4] = {-2.0, -0.5, 0.7, 1.4};
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b3-4-" + std::to_string(i));
        auto pq = pairs[i % pairs.size()];
        double p = pq.p, q = pq.q;
        double det = 1.0 - p * q;
        double l1 = lvals[i % 4];
        double l2 = lvals[(i / 4 + i + 1) % 4];
        if (std::fabs(l1 - l2) < 0.2) l2 = l1 + 1.3;
        double v0 = double(rng.uniform_int(-2, 2)), v1 = double(rng.uniform_int(-2, 2));
        Mat P(2, 2), D(2, 2);
        P << 1, p, q, 1;
        D << l1, 0, 0, l2;
        Mat Pi = P.inverse();
        Mat A = P * D * Pi;
        Eigen::Vector2d v(v0, v1);
        Eigen::Vector2d c = Pi * v;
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
        ad.add("B3.4_systems_of_odes", "advanced",
               "Solve linear system Y'=A Y via eigen-decomposition",
               "A=(" + fmt(A00) + "," + fmt(A01) + ";" + fmt(A10) + "," + fmt(A11) + ")",
               "P diag(exp(l1 x), exp(l2 x)) P^-1 v0",
               "Boost.Autodiff residual + Eigen matrix exponential + RK4",
               [=]() -> Outcome {
                   verify_ode(y1, res1, 0.0, {y1(0.0), A00 * y1(0.0) + A01 * y2(0.0)},
                               {0.3, 0.7, 1.1}, "system y1");
                   verify_ode(y2, res2, 0.0, {y2(0.0), A10 * y1(0.0) + A11 * y2(0.0)},
                               {0.3, 0.7, 1.1}, "system y2");
                   check_close(y1(0.0), v0, 1e-9, "initial y1");
                   check_close(y2(0.0), v1, 1e-9, "initial y2");
                   auto sys = [=](const State2& s, State2& ds, double t) {
                       (void)t;
                       ds[0] = A00 * s[0] + A01 * s[1];
                       ds[1] = A10 * s[0] + A11 * s[1];
                   };
                   State2 num = rk4_integrate(sys, State2{v0, v1}, 0.0, 1.0, 800);
                   check_close(num[0], y1(1.0), 1e-6, "RK4 y1");
                   check_close(num[1], y2(1.0), 1e-6, "RK4 y2");
                   Eigen::Vector2d expm = (A * 1.0).exp() * v;
                   check_close(expm(0), y1(1.0), 1e-8, "Eigen expm y1");
                   check_close(expm(1), y2(1.0), 1e-8, "Eigen expm y2");
                   (void)det;
                   return {"Y(1)=(" + fmt(y1(1.0)) + "," + fmt(y2(1.0)) + ")",
                           "autodiff + Eigen expm + RK4"};
               },
               [=]() -> harness::ProblemContract {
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
                   bool use1 = std::fabs(comp1(0.37)) + std::fabs(comp1(0.73)) >=
                               std::fabs(comp2(0.37)) + std::fabs(comp2(0.73));
                   std::function<double(double)> yr =
                       use1 ? std::function<double(double)>(comp1)
                            : std::function<double(double)>(comp2);
                   double y0 = use1 ? v0 : v1;
                   double yp0 = use1 ? (c0 * l1 + p * c1 * l2)
                                     : (q * c0 * l1 + c1 * l2);
                   double oP = b3_q4(-(l1 + l2)), oQ = b3_q4(l1 * l2);
                   std::string inp = "y'' + (" + b3_ns(oP) + ")*y' + (" + b3_ns(oQ) +
                                     ")*y = 0, y(0) = " + b3_ns(y0) +
                                     ", y'(0) = " + b3_ns(yp0);
                   return harness::make_problem_contract("B3.4_systems_of_odes", harness::ode_problem(inp), b3_samples({0.2, 0.5, 0.9}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });

    // B3.5 Third-order ODE converted to first-order system: 20
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-b3-5-" + std::to_string(i));
        int r1 = -1 + (i % 3);
        int r2 = r1 + 1;
        int r3 = r1 + 3;
        double C1 = double(rng.uniform_int(-2, 2)), C2 = double(rng.uniform_int(-2, 2)),
               C3 = double(rng.uniform_int(-2, 2));
        if (std::fabs(C1) < 0.5) C1 = 1.0;
        if (std::fabs(C2) < 0.5) C2 = 1.0;
        if (std::fabs(C3) < 0.5) C3 = 0.7;
        auto p = ml::poly_mul_real(ml::poly_mul_real({-double(r1), 1.0}, {-double(r2), 1.0}),
                                   {-double(r3), 1.0});
        double p0 = p[0], p1 = p[1], p2 = p[2];
        auto y = [=](auto x) {
            using std::exp;
            return C1 * exp(r1 * x) + C2 * exp(r2 * x) + C3 * exp(r3 * x);
        };
        auto res = [=](double x, const std::array<double, 4>& d) {
            (void)x;
            return d[3] + p2 * d[2] + p1 * d[1] + p0 * d[0];
        };
        ad.add("B3.5_coupled_systems_conversion", "advanced",
               "Convert third-order ODE to first-order system and validate RK4",
               "roots {" + std::to_string(r1) + "," + std::to_string(r2) + "," +
                   std::to_string(r3) + "}",
               "RK4 state matches analytical y(1)",
               "Boost.Autodiff residual + RK4 coupled system + GSL odeiv2",
               [=]() -> Outcome {
                   double y0 = C1 + C2 + C3;
                   double y1 = r1 * C1 + r2 * C2 + r3 * C3;
                   double y2 = r1 * r1 * C1 + r2 * r2 * C2 + r3 * r3 * C3;
                   verify_ode_order<3>(y, res, 0.0, {y0, y1, y2}, {0.3, 0.7}, "conversion");
                   auto sys = [=](const State3& s, State3& ds, double t) {
                       (void)t;
                       ds[0] = s[1];
                       ds[1] = s[2];
                       ds[2] = -p2 * s[2] - p1 * s[1] - p0 * s[0];
                   };
                   State3 num = rk4_integrate(sys, State3{y0, y1, y2}, 0.0, 1.0, 1200);
                   check_close(num[0], y(1.0), 1e-6, "RK4 y(1)");
                   check_close(num[1], autodiff_derivs<1>(y, 1.0)[1], 1e-5, "RK4 y'(1)");
                   return {"y(1)=" + fmt(y(1.0)), "autodiff + RK4"};
               },
               [=]() -> harness::ProblemContract {
                   auto yr = [=](double x) {
                       using std::exp;
                       return C1 * exp(r1 * x) + C2 * exp(r2 * x) + C3 * exp(r3 * x);
                   };
                   double y0 = C1 + C2 + C3;
                   double y1ic = r1 * C1 + r2 * C2 + r3 * C3;
                   double y2ic = r1 * r1 * C1 + r2 * r2 * C2 + r3 * r3 * C3;
                   std::string inp = std::string("y''' + (") + b3_ns(p2) + ")*y'' + (" +
                                     b3_ns(p1) + ")*y' + (" + b3_ns(p0) +
                                     ")*y = 0, y(0) = " + b3_ns(y0) +
                                     ", y'(0) = " + b3_ns(y1ic) +
                                     ", y''(0) = " + b3_ns(y2ic);
                   return harness::make_problem_contract("B3.5_coupled_systems_conversion", harness::ode_problem(inp), b3_samples({0.3, 0.7, 1.0}, yr).dump(), "symbolic_samples", 1e-5, 1e-5, false);
               });
    });
}

} // namespace

void register_ode_b3() {
    register_B3();
}
