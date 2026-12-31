// SPDX-License-Identifier: GPL-3.0-or-later
// ode_ext suite registration part 2.
#include "ode_ext_helpers.hpp"

namespace {


// ---------------------------------------------------------------------------
// Fifth/sixth-order scalar ODEs (25)
// ---------------------------------------------------------------------------
void register_ode_high_order() {
    Adder ad(0);
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-ext-highorder-" + std::to_string(i));
        int m = (i % 2 == 0) ? 5 : 6;
        std::vector<double> roots;
        while ((int)roots.size() < m) {
            double r = 0.4 * rng.uniform_int(-5, 5);
            if (std::abs(r) < 0.2) r = 0.3 + 0.2 * roots.size();
            bool dup = false;
            for (double v : roots) if (std::abs(v - r) < 0.25) dup = true;
            if (!dup) roots.push_back(r);
        }
        std::vector<double> p = {1.0};
        for (double r : roots) p = ml::poly_mul_real(p, {-r, 1.0});
        // p ascending, p[m]=1. Solution y(t)=sum c_j exp(roots[j] t).
        std::vector<double> c(m);
        for (int k = 0; k < m; ++k) c[k] = 0.4 * ((k + 1) % 3 - 1) + 0.15 * (i % 4) + 0.2;
        double t1 = 0.35 + 0.06 * (i % 4);
        auto y_exact = [=](double t) {
            double y = 0;
            for (int k = 0; k < m; ++k) y += c[k] * std::exp(roots[k] * t);
            return y;
        };
        std::vector<double> init(m, 0.0);
        for (int d = 0; d < m; ++d) {
            for (int k = 0; k < m; ++k) init[d] += c[k] * std::pow(roots[k], d);
        }
        double exact_y = y_exact(t1);
        ad.add("ODEExt.HighOrder", "advanced",
               std::to_string(m) + "th-order constant-coefficient ODE converted to first-order system",
               "characteristic roots=" + std::to_string(m) + ", t1=" + fmt(t1),
               "y(t1) matches analytic exponential sum; characteristic polynomial vanishes at roots",
               "Eigen polynomial build + Boost.Odeint RK4 first-order reduction",
               [=]() -> Outcome {
                   for (double r : roots)
                       check_true(std::abs(ml::poly_eval_real(p, r)) <= 1e-9 * (1.0 + std::abs(r)),
                                  "characteristic polynomial residual at root");
                   // y^(m) = -sum_{k=0}^{m-1} p[k] y^(k)
                   auto sys = [=](const std::array<double, 6>& y, std::array<double, 6>& dy, double) {
                       for (int k = 0; k + 1 < m; ++k) dy[k] = y[k + 1];
                       double val = 0;
                       for (int k = 0; k < m; ++k) val -= p[k] * y[k] / p[m];
                       dy[m - 1] = val;
                       for (size_t k = m; k < 6; ++k) dy[k] = 0.0;
                   };
                   std::array<double, 6> s{};
                   for (int k = 0; k < m; ++k) s[k] = init[k];
                   auto out = rk4_integrate(sys, s, 0.0, t1, 500);
                   double got = out[0];
                   double err = std::abs(got - exact_y);
                   check_true(err <= 1e-5 * (1.0 + std::abs(exact_y)),
                              "high-order ODE error " + fmt(err));
                   return {"order=" + std::to_string(m) + ", err=" + fmt(err),
                           "Boost.Odeint high-order reduction"};
               },
               [=]() -> harness::ProblemContract {
                   auto der = [](int order) {
                       return order == 0 ? std::string("y")
                                         : std::string("y") + std::string(order, '\'');
                   };
                   std::string eq;
                   for (int k = m; k >= 0; --k) {
                       double coeff = p[k];
                       if (std::fabs(coeff) < 1e-12) continue;
                       if (!eq.empty()) eq += (coeff >= 0 ? " + " : " - ");
                       else if (coeff < 0) eq += "-";
                       double mag = std::fabs(coeff);
                       if (std::fabs(mag - 1.0) > 1e-12)
                           eq += harness::num_str(mag, 10) + "*";
                       eq += der(k);
                   }
                   eq += " = 0";
                   for (int d = 1; d < m; ++d) {
                       eq += ", " + der(d) + "(0) = " + harness::num_str(init[d], 12);
                   }
                   // Include y(0) at the front for readability; core accepts any order.
                   eq += ", y(0) = " + harness::num_str(init[0], 12);
                   harness::cjson samples = harness::cjson::array();
                   for (double xv : {0.1, 0.2, t1}) {
                       harness::cjson smp = harness::cjson::object();
                       smp["vars"] = harness::cjson::object({{"x", xv}});
                       smp["value"] = harness::jsafe_num(y_exact(xv));
                       samples.push_back(smp);
                   }
                   return harness::make_problem_contract("ODEExt.HighOrder", harness::ode_problem(eq), samples.dump(), "symbolic_samples", 2e-4, 2e-4, false);
               });
    });
}


// ---------------------------------------------------------------------------
// Sturm-Liouville boundary value problems (25)
// ---------------------------------------------------------------------------
void register_ode_bvp() {
    Adder ad(0);
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        if (i < 12) {
            int n = 1 + (i % 4);
            int N = 70 + 5 * (i % 5);
            double h = 1.0 / N;
            double lambda_exact = std::pow(n * M_PI, 2);
            ad.add("ODEExt.SturmLiouville", "advanced",
                   "Dirichlet Laplacian eigenvalue problem -y''=lambda y discretized and solved with Eigen",
                   "mode n=" + std::to_string(n) + ", N=" + std::to_string(N),
                   "nth discrete eigenvalue approaches (n pi)^2 with O(h^2) error",
                   "Eigen SelfAdjointEigenSolver on tridiagonal finite-difference matrix",
                   [=]() -> Outcome {
                       int M = N - 1;
                       Mat T = Mat::Zero(M, M);
                       for (int r = 0; r < M; ++r) {
                           T(r, r) = 2.0 / (h * h);
                           if (r > 0) T(r, r - 1) = -1.0 / (h * h);
                           if (r + 1 < M) T(r, r + 1) = -1.0 / (h * h);
                       }
                       Eigen::SelfAdjointEigenSolver<Mat> es(T);
                       check_true(es.info() == Eigen::Success, "tridiagonal eigensolver failed");
                       double lam = es.eigenvalues()(n - 1);
                       double rel = std::abs(lam - lambda_exact) / lambda_exact;
                       check_true(rel <= 3e-3, "BVP eigenvalue relative error " + fmt(rel));
                       Vec v = es.eigenvectors().col(n - 1);
                       check_true((T * v - lam * v).norm() <= 1e-8 * (1.0 + lam),
                                  "discrete eigenvector residual");
                       // Count sign changes: nth Dirichlet eigenvector has exactly n-1 interior sign changes.
                       int changes = 0;
                       for (int k = 1; k < M; ++k)
                           if (v(k) * v(k - 1) < 0) ++changes;
                       check_true(changes == n - 1, "eigenvector oscillation count mismatch");
                       return {"lambda_num=" + fmt(lam) + ", rel=" + fmt(rel),
                               "Eigen Sturm-Liouville eigenvalue"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = harness::cjson::object();
                       fields["a"] = 0.0;
                       fields["b"] = 1.0;
                       fields["N"] = N;
                       fields["K"] = n;
                       fields["p"] = "1";
                       fields["q"] = "0";
                       fields["w"] = "1";
                       fields["alpha1"] = 1.0;
                       fields["beta1"] = 0.0;
                       fields["alpha2"] = 1.0;
                       fields["beta2"] = 0.0;
                       harness::cjson exp = harness::cjson::object();
                       exp["lambda_" + std::to_string(n)] = lambda_exact;
                       return harness::make_problem_contract("ODEExt.SturmLiouville", harness::topic_problem("ode.sturm_liouville", fields), exp.dump(), "named_values", 1e-6, 3e-3, false);
                   });
        } else {
            int N = 110;
            double h = 1.0 / N;
            int k = 1 + (i % 3);
            double q = 0.5 + 0.25 * (i % 4);
            double a = 0.2 + 0.1 * (i % 3);
            auto y_exact = [=](double x) {
                return std::sin(k * M_PI * x) + a * x * (1.0 - x);
            };
            auto f_exact = [=](double x) {
                // -y'' + q y; y'' = -(k pi)^2 sin(kpi x) - 2a
                return (k * M_PI) * (k * M_PI) * std::sin(k * M_PI * x) + 2.0 * a +
                       q * (std::sin(k * M_PI * x) + a * x * (1.0 - x));
            };
            ad.add("ODEExt.SturmLiouville", "advanced",
                   "Inhomogeneous Sturm-Liouville BVP -y''+q y=f with analytic solution",
                   "N=" + std::to_string(N) + ", k=" + std::to_string(k) + ", q=" + fmt(q),
                   "finite-difference solution matches y*=sin(k pi x)+a x(1-x)",
                   "Eigen sparse/dense tridiagonal linear solve",
                   [=]() -> Outcome {
                       int M = N - 1;
                       Mat L = Mat::Zero(M, M);
                       Vec rhs(M);
                       for (int r = 0; r < M; ++r) {
                           double x = (r + 1) * h;
                           L(r, r) = 2.0 / (h * h) + q;
                           if (r > 0) L(r, r - 1) = -1.0 / (h * h);
                           if (r + 1 < M) L(r, r + 1) = -1.0 / (h * h);
                           rhs(r) = f_exact(x);
                       }
                       Vec u = L.fullPivLu().solve(rhs);
                       check_true((L * u - rhs).norm() <= 1e-8 * (1.0 + rhs.norm()),
                                  "BVP linear residual");
                       double maxerr = 0;
                       for (int r = 0; r < M; ++r) {
                           double x = (r + 1) * h;
                           maxerr = std::max(maxerr, std::abs(u(r) - y_exact(x)));
                       }
                       check_true(maxerr <= 5e-3, "BVP solution max error " + fmt(maxerr));
                       double b0 = y_exact(0.0), b1 = y_exact(1.0);
                       check_true(std::abs(b0) < 1e-12 && std::abs(b1) < 1e-12,
                                  "BVP boundary values not zero");
                       return {"maxerr=" + fmt(maxerr), "Eigen finite-difference BVP"};
                   },
                   [=]() -> harness::ProblemContract {
                       double kp = k * M_PI;
                       std::string fstr =
                           "(" + odex_num(kp * kp) + ")*sin(" + odex_num(kp) + "*x) + " +
                           odex_num(2.0 * a) + " + (" + odex_num(q) + ")*sin(" +
                           odex_num(kp) + "*x) + (" + odex_num(q * a) + ")*x*(1 - x)";
                       harness::cjson fields = harness::cjson::object();
                       fields["a"] = 0.0;
                       fields["b"] = 1.0;
                       fields["alpha"] = 0.0;
                       fields["beta"] = 0.0;
                       fields["N"] = N;
                       fields["p"] = "1";
                       fields["q"] = harness::num_str(q, 12);
                       fields["f"] = fstr;
                       harness::cjson exp = harness::cjson::object();
                       exp["value"] = y_exact(0.5);
                       return harness::make_problem_contract("ODEExt.SturmLiouville", harness::topic_problem("ode.bvp_nonhomogeneous", fields), exp.dump(), "named_values", 5e-3, 5e-3, false);
                   });
        }
    });
}


// ---------------------------------------------------------------------------
// Separation-of-variables PDE checks (25)
// ---------------------------------------------------------------------------
void register_ode_pde() {
    Adder ad(0);
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        int kind = i % 3;
        int k = 1 + (i % 4);
        double x = 0.27 + 0.09 * (i % 4);
        double t = 0.12 + 0.05 * (i % 5);
        if (kind == 0) {
            double alpha = 0.4 + 0.15 * (i % 3);
            double amp = 0.7 + 0.2 * (i % 4);
            double rate = -alpha * std::pow(k * M_PI, 2);
            double decay = rate * t;
            ad.add("ODEExt.PDESeparation", "advanced",
                   "Heat equation u_t=alpha u_xx: residual, Fourier orthogonality and energy decay",
                   "mode k=" + std::to_string(k) + ", alpha=" + fmt(alpha) + ", t=" + fmt(t),
                   "PDE residual ~0 via autodiff, sine modes orthogonal, L2 energy decays exponentially",
                   "Boost.Autodiff second derivatives + Boost.Quadrature orthogonality",
                   [=]() -> Outcome {
                       auto U = [=](auto xv) {
                           using std::sin; using std::exp;
                           return amp * sin(k * boost::math::constants::pi<double>() * xv) * exp(decay);
                       };
                       auto dx2 = ml::autodiff_derivs<2>([&](auto xv) { return U(xv); }, x);
                       double uxx = dx2[2];
                       double ut = rate * amp * std::sin(k * M_PI * x) * std::exp(decay);
                       check_true(std::abs(ut - alpha * uxx) <= 1e-9 * (1.0 + std::abs(ut)),
                                  "heat PDE residual");
                       double inner = ml::integrate_q([=](double xv) {
                           return std::sin(k * M_PI * xv) * std::sin((k + 1) * M_PI * xv);
                       }, 0.0, 1.0);
                       check_true(std::abs(inner) <= 1e-9, "sine modes not orthogonal");
                       double norm2 = ml::integrate_q([=](double xv) {
                           return std::sin(k * M_PI * xv) * std::sin(k * M_PI * xv);
                       }, 0.0, 1.0);
                       check_true(std::abs(norm2 - 0.5) <= 1e-8, "sine mode norm != 1/2");
                       double e = ml::integrate_q([=](double xv) {
                           double u = amp * std::sin(k * M_PI * xv) * std::exp(decay);
                           return u * u;
                       }, 0.0, 1.0);
                       double e_expected = amp * amp * 0.5 * std::exp(2.0 * decay);
                       check_true(std::abs(e - e_expected) <= 1e-8 * (1.0 + e_expected),
                                  "heat energy decay mismatch");
                       return {"decay=" + fmt(decay), "heat PDE separation + quadrature"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = harness::cjson::object();
                       double x0 = 0.25;
                       double t_eval = 0.1 / alpha;
                       fields["equation"] = "u_t = alpha*u_xx";
                       fields["parameters"] = {{"alpha", alpha}};
                       fields["spatial_domain"] = harness::cjson::array({0.0, 1.0});
                       fields["initial_condition"] = "(" + odex_num(amp) + ")*sin(" +
                                                     odex_num(k * M_PI) + "*x)";
                       fields["time"] = t_eval;
                       fields["terms"] = 20;
                       fields["evaluation_point"] = x0;
                       double expected = amp * std::sin(k * M_PI * x0) *
                                         std::exp(-alpha * std::pow(k * M_PI, 2) * t_eval);
                       harness::cjson exp = harness::cjson::object();
                       exp["value"] = harness::jsafe_num(expected);
                       return harness::make_problem_contract("ODEExt.PDESeparation", harness::topic_problem("pde.solve", fields), exp.dump(), "named_values", 2e-5, 2e-5, false);
                   });
        } else if (kind == 1) {
            double cc = 0.8 + 0.2 * (i % 3);
            double phase = 0.3 + 0.1 * i;
            double amp = 0.6 + 0.15 * (i % 4);
            ad.add("ODEExt.PDESeparation", "advanced",
                   "Wave equation u_tt=c^2 u_xx: residual, standing mode and conserved energy",
                   "mode k=" + std::to_string(k) + ", c=" + fmt(cc),
                   "PDE residual ~0, energy functional constant in time",
                   "Boost.Autodiff second derivatives + Boost.Quadrature energy",
                   [=]() -> Outcome {
                       auto u = [=](auto xv, auto tv) {
                           using std::sin; using std::cos;
                           return amp * sin(k * M_PI * xv) *
                                  cos(cc * k * M_PI * tv + phase);
                       };
                       auto xd = ml::autodiff_derivs<2>([=](auto xv) { return u(xv, t); }, x);
                       auto td = ml::autodiff_derivs<2>([=](auto tv) { return u(x, tv); }, t);
                       check_true(std::abs(td[2] - cc * cc * xd[2]) <= 1e-9 * (1.0 + std::abs(td[2])),
                                  "wave PDE residual");
                       auto energy = [=](double tv) {
                           return ml::integrate_q([=](double xv) {
                               // Compute u_x and u_t analytically from separated mode.
                               double ux_v = amp * k * M_PI * std::cos(k * M_PI * xv) *
                                      std::cos(cc * k * M_PI * tv + phase);
                               double ut_v = -amp * cc * k * M_PI * std::sin(k * M_PI * xv) *
                                             std::sin(cc * k * M_PI * tv + phase);
                               return 0.5 * (ut_v * ut_v + cc * cc * ux_v * ux_v);
                           }, 0.0, 1.0);
                       };
                       double e0 = energy(0.1), e1 = energy(t + 0.2);
                       check_true(std::abs(e0 - e1) <= 1e-8 * (1.0 + e0),
                                  "wave energy not conserved");
                       return {"energy=" + fmt(e0), "wave PDE separation of variables"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = harness::cjson::object();
                       double x0 = 0.25;
                       double kp = k * M_PI;
                       double t_eval = 1.0 / (2.0 * cc);
                       fields["equation"] = "u_tt = c^2*u_xx";
                       fields["parameters"] = {{"c", cc}};
                       fields["spatial_domain"] = harness::cjson::array({0.0, 1.0});
                       fields["initial_condition"] = "(" + odex_num(amp * std::cos(phase)) + ")*sin(" +
                                                     odex_num(kp) + "*x)";
                       fields["initial_velocity"] = "(" + odex_num(-amp * cc * kp * std::sin(phase)) +
                                                     ")*sin(" + odex_num(kp) + "*x)";
                       fields["time"] = t_eval;
                       fields["terms"] = 20;
                       fields["evaluation_point"] = x0;
                       double expected = amp * std::sin(kp * x0) *
                                         std::cos(phase + cc * kp * t_eval);
                       harness::cjson exp = harness::cjson::object();
                       exp["value"] = harness::jsafe_num(expected);
                       return harness::make_problem_contract("ODEExt.PDESeparation", harness::topic_problem("pde.solve", fields), exp.dump(), "named_values", 5e-5, 5e-5, false);
                   });
        } else {
            double amp = 0.5 + 0.1 * (i % 4);
            double a = k * M_PI;
            double y = 0.25 + 0.12 * (i % 4);
            ad.add("ODEExt.PDESeparation", "advanced",
                   "Laplace equation on a square: separated harmonic mode satisfies u_xx+u_yy=0",
                   "mode k=" + std::to_string(k) + ", y=" + fmt(y),
                   "autodiff Laplace residual zero, boundary values match separated sine",
                   "Boost.Autodiff second derivatives in x and y",
                   [=]() -> Outcome {
                       auto u = [=](auto xv, auto yv) {
                           using std::sin; using std::exp;
                           auto sh = 0.5 * (exp(a * yv) - exp(-a * yv));
                           double sh1 = 0.5 * (std::exp(a) - std::exp(-a));
                           return amp * sin(a * xv) * sh / sh1;
                       };
                       auto xd = ml::autodiff_derivs<2>([=](auto xv) { return u(xv, y); }, x);
                       auto yd = ml::autodiff_derivs<2>([=](auto yv) { return u(x, yv); }, y);
                       check_true(std::abs(xd[2] + yd[2]) <= 1e-9 * (1.0 + std::abs(xd[2])),
                                  "Laplace PDE residual");
                       check_true(std::abs(u(0.0, y)) < 1e-12 && std::abs(u(1.0, y)) < 1e-12,
                                  "Laplace x-boundary values nonzero");
                       double top = u(0.35, 1.0);
                       double expected_top = amp * std::sin(a * 0.35);
                       check_true(std::abs(top - expected_top) <= 1e-9, "Laplace top boundary mismatch");
                       return {"residual=" + fmt(std::abs(xd[2] + yd[2])), "Laplace separated harmonic"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = harness::cjson::object();
                       double kp = k * M_PI;
                       fields["equation"] = "u_xx + u_yy = 0";
                       fields["spatial_domain_x"] = harness::cjson::array({0.0, 1.0});
                       fields["spatial_domain_y"] = harness::cjson::array({0.0, 1.0});
                       fields["boundary_condition"] = "(" + odex_num(amp) + ")*sin(" +
                                                       odex_num(kp) + "*x)";
                       fields["terms"] = k;
                       auto sol = [=](double xv, double yv) {
                           return amp * std::sin(kp * xv) *
                                  std::sinh(kp * yv) / std::sinh(kp);
                       };
                       harness::cjson expected = odex_samples2(
                           {{0.2, 0.3}, {x, y}, {0.6, 0.75}, {0.35, 1.0}}, sol);
                       return harness::make_problem_contract("ODEExt.PDESeparation", harness::topic_problem("pde.solve", fields), expected.dump(), "symbolic_samples", 1e-5, 1e-5, false);
                   });
        }
    });
}


// ---------------------------------------------------------------------------
// Delay differential equations by method of steps (25)
// ---------------------------------------------------------------------------
void register_ode_dde() {
    Adder ad(0);
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-ext-dde-" + std::to_string(i));
        double a = -0.8 + 0.15 * rng.uniform_int(-4, 4);
        if (std::abs(a) < 0.1) a = 0.5;
        double tau = 0.3 + 0.06 * (i % 5);
        double y0 = 0.5 + 0.3 * ((i % 4) - 1);
        if (std::abs(y0) < 0.15) y0 = 1.0;
        double frac = 0.35 + 0.12 * (i % 5);
        double t1 = tau + frac * tau;
        ad.add("ODEExt.DelayDifferential", "advanced",
               "Linear delay differential equation y'(t)=a y(t-tau) solved by method of steps",
               "a=" + fmt(a) + ", tau=" + fmt(tau) + ", y0=" + fmt(y0),
               "two-interval solution y=y0[1+a t+(a^2/2)(t-tau)^2] for t in [tau,2tau]",
               "Boost.Odeint RK4 with analytic history forcing on each interval",
               [=]() -> Outcome {
                   using State = std::array<double, 1>;
                   // Interval 1: history y(t-tau)=y0 for t in [0,tau].
                   auto sys1 = [=](const State&, State& dy, double) { dy[0] = a * y0; };
                   State y{y0};
                   y = rk4_integrate(sys1, y, 0.0, tau, 80);
                   double y_tau_exact = y0 * (1.0 + a * tau);
                   check_true(std::abs(y[0] - y_tau_exact) <= 1e-7 * (1.0 + std::abs(y_tau_exact)),
                              "DDE first interval mismatch");
                   // Interval 2: y(t-tau)=y0(1+a(t-tau)) for t in [tau,2tau].
                   auto sys2 = [=](const State&, State& dy, double t) {
                       double hist = y0 * (1.0 + a * (t - tau));
                       dy[0] = a * hist;
                   };
                   State y2 = y;
                   y2 = rk4_integrate(sys2, y2, tau, t1, 120);
                   double exact2 = y0 * (1.0 + a * t1 + 0.5 * a * a * (t1 - tau) * (t1 - tau));
                   double err = std::abs(y2[0] - exact2);
                   check_true(err <= 1e-5 * (1.0 + std::abs(exact2)),
                              "DDE second interval error " + fmt(err));
                   double cont = std::abs(y[0] - y0 * (1.0 + a * tau));
                   check_true(cont <= 1e-7, "DDE continuity at t=tau failed");
                   return {"err=" + fmt(err) + ", tau=" + fmt(tau), "Boost.Odeint DDE method of steps"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   fields["rhs"] = "(" + odex_num(a) + ")*y(t - tau)";
                   fields["history"] = odex_num(y0);
                   fields["tau"] = tau;
                   fields["t0"] = 0.0;
                   fields["tend"] = t1;
                   fields["steps_per_tau"] = 120;
                   double exact = y0 * (1.0 + a * t1 + 0.5 * a * a * (t1 - tau) * (t1 - tau));
                   harness::cjson exp = harness::cjson::object();
                   exp["numeric_value"] = exact;
                   return harness::make_problem_contract("ODEExt.DelayDifferential", harness::topic_problem("ode.dde", fields), exp.dump(), "named_values", 1e-4, 1e-4, false);
               });
    });
}

} // namespace

void mb_ode_ext_part2() {
    register_ode_high_order();
    register_ode_bvp();
    register_ode_pde();
    register_ode_dde();
}

