// SPDX-License-Identifier: GPL-3.0-or-later
// ode_ext suite registration part 1.
#include "ode_ext_helpers.hpp"

namespace {


// ---------------------------------------------------------------------------
// Complex-valued scalar IVPs (25)
// ---------------------------------------------------------------------------
void register_ode_complex_scalar() {
    Adder ad(0);
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-ext-cscalar-" + std::to_string(i));
        int kind = i % 5;
        const int group = i / 5;
        Cplx y0(0.5 * rng.uniform_int(-2, 2) + 0.3, 0.4 * rng.uniform_int(-2, 2) - 0.2);
        if (std::abs(y0) < 0.2) y0 = Cplx(0.8, -0.4);
        double t1 = 0.3 + 0.12 * (i % 5);
        if (kind == 0 || kind == 1) {
            Cplx lambda = (kind == 1) ? Cplx(0.0, 0.6 + 0.25 * group)
                                      : Cplx(-0.4 + 0.15 * rng.uniform_int(-3, 3),
                                             0.3 + 0.2 * rng.uniform_int(-3, 3));
            if (std::abs(lambda) < 0.15) lambda = Cplx(-0.5, 0.8);
            ad.add("ODEExt.ComplexScalar", "advanced",
                   "Integrate complex-valued linear IVP with Boost.Odeint RK4",
                   "y'=lambda y, complex lambda=(" + fmt(lambda.real()) + "," + fmt(lambda.imag()) + ")",
                   "y(t1)=y0 exp(lambda t1)",
                   "Boost.Odeint runge_kutta4<std::array<complex<double>,1>>",
                   [=]() -> Outcome {
                       using State = std::array<Cplx, 1>;
                       auto sys = [=](const State& y, State& dy, double) { dy[0] = lambda * y[0]; };
                       State s{y0};
                       s = rk4_integrate(sys, s, 0.0, t1, 240);
                       Cplx exact = y0 * std::exp(lambda * t1);
                       double err = std::abs(s[0] - exact);
                       check_true(err <= 1e-5 * (1.0 + std::abs(exact)),
                                  "complex linear IVP error " + fmt(err));
                       return {"err=" + fmt(err), "Boost.Odeint complex RK4"};
                   },
                   [=]() -> harness::ProblemContract {
                       Cplx exact = y0 * std::exp(lambda * t1);
                       harness::cjson fields = odex_complex_scalar_fields(
                           "(" + odex_complex_expr(lambda) + ")*z",
                           odex_complex_expr(y0), t1);
                       return harness::make_problem_contract("ODEExt.ComplexScalar", harness::topic_problem("ode.complex", fields), harness::cjson(harness::cplx_str(exact)).dump(), "complex_scalar", 1e-6, 1e-6, false);
                   });
        } else if (kind == 2) {
            if (std::abs(y0 * t1) > 0.35) y0 *= 0.35 / std::abs(y0 * t1);
            ad.add("ODEExt.ComplexNonlinear", "advanced",
                   "Integrate complex Riccati IVP y'=y^2",
                   "y0=(" + fmt(y0.real()) + "," + fmt(y0.imag()) + "), t1=" + fmt(t1),
                   "y(t)=y0/(1-y0 t) away from pole",
                   "Boost.Odeint RK4 on complex state",
                   [=]() -> Outcome {
                       using State = std::array<Cplx, 1>;
                       auto sys = [=](const State& y, State& dy, double) { dy[0] = y[0] * y[0]; };
                       State s{y0};
                       s = rk4_integrate(sys, s, 0.0, t1, 320);
                       Cplx exact = y0 / (Cplx(1, 0) - y0 * t1);
                       double err = std::abs(s[0] - exact);
                       check_true(err <= 1e-4 * (1.0 + std::abs(exact)),
                                  "complex Riccati error " + fmt(err));
                       return {"|y(t1)|=" + fmt(std::abs(s[0])), "Boost.Odeint complex Riccati"};
                   },
                   [=]() -> harness::ProblemContract {
                       Cplx exact = y0 / (Cplx(1, 0) - y0 * t1);
                       harness::cjson fields = odex_complex_scalar_fields(
                           "z^2", odex_complex_expr(y0), t1);
                       return harness::make_problem_contract("ODEExt.ComplexNonlinear", harness::topic_problem("ode.complex", fields), harness::cjson(harness::cplx_str(exact)).dump(), "complex_scalar", 1e-6, 1e-6, false);
                   });
        } else if (kind == 3) {
            Cplx lam(-0.5, 0.35 + 0.1 * group);
            Cplx om(0.0, 1.1 + 0.2 * group);
            Cplx c(0.3 + 0.1 * (i % 3), -0.2);
            if (std::abs(om - lam) < 0.3) om = Cplx(0.0, 1.7);
            ad.add("ODEExt.ComplexForced", "advanced",
                   "Non-autonomous complex forced linear ODE with exact particular solution",
                   "z'=lambda z + c exp(i omega t)",
                   "closed-form z(t)=z0 e^{lam t}+c(e^{i om t}-e^{lam t})/(i om-lam)",
                   "Boost.Odeint RK4 + std::complex exp",
                   [=]() -> Outcome {
                       using State = std::array<Cplx, 1>;
                       auto sys = [=](const State& y, State& dy, double t) {
                           dy[0] = lam * y[0] + c * std::exp(om * t);
                       };
                       State s{y0};
                       s = rk4_integrate(sys, s, 0.0, t1, 320);
                       Cplx exact = y0 * std::exp(lam * t1) +
                                    c * (std::exp(om * t1) - std::exp(lam * t1)) / (om - lam);
                       double err = std::abs(s[0] - exact);
                       check_true(err <= 1e-5 * (1.0 + std::abs(exact)),
                                  "complex forced ODE error " + fmt(err));
                       return {"err=" + fmt(err), "Boost.Odeint complex forced ODE"};
                   },
                   [=]() -> harness::ProblemContract {
                       Cplx exact = y0 * std::exp(lam * t1) +
                                    c * (std::exp(om * t1) - std::exp(lam * t1)) / (om - lam);
                       std::string f1 = "(" + odex_complex_expr(lam) + ")*z + (" +
                                        odex_complex_expr(c) + ")*exp((" +
                                        odex_complex_expr(om) + ")*t)";
                       harness::cjson fields = odex_complex_scalar_fields(
                           f1, odex_complex_expr(y0), t1);
                       return harness::make_problem_contract("ODEExt.ComplexForced", harness::topic_problem("ode.complex", fields), harness::cjson(harness::cplx_str(exact)).dump(), "complex_scalar", 1e-6, 1e-6, false);
                   });
        } else {
            Cplx z0(0.25 + 0.05 * (i % 3), 0.15);
            ad.add("ODEExt.ComplexNonlinear", "advanced",
                   "Complex logistic equation z'=z(1-z) with closed-form solution",
                   "z0=(" + fmt(z0.real()) + "," + fmt(z0.imag()) + "), t1=" + fmt(t1),
                   "z(t)=z0 e^t/(1-z0+z0 e^t)",
                   "Boost.Odeint RK4 complex state",
                   [=]() -> Outcome {
                       using State = std::array<Cplx, 1>;
                       auto sys = [=](const State& y, State& dy, double) {
                           dy[0] = y[0] * (Cplx(1, 0) - y[0]);
                       };
                       State s{z0};
                       s = rk4_integrate(sys, s, 0.0, t1, 240);
                       Cplx et = std::exp(t1);
                       Cplx exact = z0 * et / (Cplx(1, 0) - z0 + z0 * et);
                       double err = std::abs(s[0] - exact);
                       check_true(err <= 1e-5 * (1.0 + std::abs(exact)),
                                  "complex logistic error " + fmt(err));
                       return {"err=" + fmt(err), "Boost.Odeint complex logistic"};
                   },
                   [=]() -> harness::ProblemContract {
                       Cplx exact = z0 * std::exp(t1) /
                                    (Cplx(1, 0) - z0 + z0 * std::exp(t1));
                       harness::cjson fields = odex_complex_scalar_fields(
                           "z*(1 - z)", odex_complex_expr(z0), t1);
                       return harness::make_problem_contract("ODEExt.ComplexNonlinear", harness::topic_problem("ode.complex", fields), harness::cjson(harness::cplx_str(exact)).dump(), "complex_scalar", 1e-6, 1e-6, false);
                   });
        }
    });
}


// ---------------------------------------------------------------------------
// Complex linear systems (25)
// ---------------------------------------------------------------------------
void register_ode_complex_systems() {
    Adder ad(0);
    harness::lazy_loop("ode", 25, [=](int i) mutable {
        Rng rng = rng_for("ode-ext-csys-" + std::to_string(i));
        int n = 2 + (i % 3);
        double t1 = 0.4 + 0.1 * (i % 4);
        CMat A = ml::random_complex_mat(rng, n, n, -2, 2) * 0.22;
        CVec y0(n);
        for (int k = 0; k < n; ++k) y0(k) = Cplx(0.4 * (k + 1), -0.3 + 0.2 * k);
        CVec exact_vec = (A * t1).exp() * y0;
        ad.add("ODEExt.ComplexSystems", "advanced",
               "Complex linear ODE system Y'=A Y integrated with Boost.Odeint and Eigen matrix exponential",
               "complex " + std::to_string(n) + "x" + std::to_string(n) + " system, t1=" + fmt(t1),
               "Y(t1)=exp(A t1) Y(0)",
               "Eigen MatrixFunctions exp + Boost.Odeint complex RK4",
               [=]() -> Outcome {
                   double err = 0;
                   if (n == 2) {
                       std::array<Cplx, 2> s{Cplx(y0(0)), Cplx(y0(1))};
                       auto got = rk4_complex<2>(A, s, 0.0, t1, 360);
                       std::array<Cplx, 2> ex{Cplx(exact_vec(0)), Cplx(exact_vec(1))};
                       err = vec_abs_norm<2>(got, ex);
                   } else if (n == 3) {
                       std::array<Cplx, 3> s{Cplx(y0(0)), Cplx(y0(1)), Cplx(y0(2))};
                       auto got = rk4_complex<3>(A, s, 0.0, t1, 360);
                       std::array<Cplx, 3> ex{Cplx(exact_vec(0)), Cplx(exact_vec(1)), Cplx(exact_vec(2))};
                       err = vec_abs_norm<3>(got, ex);
                   } else {
                       std::array<Cplx, 4> s{Cplx(y0(0)), Cplx(y0(1)), Cplx(y0(2)), Cplx(y0(3))};
                       auto got = rk4_complex<4>(A, s, 0.0, t1, 360);
                       std::array<Cplx, 4> ex{Cplx(exact_vec(0)), Cplx(exact_vec(1)),
                                              Cplx(exact_vec(2)), Cplx(exact_vec(3))};
                       err = vec_abs_norm<4>(got, ex);
                   }
                   check_true(err <= 1e-5 * (1.0 + exact_vec.norm()),
                              "complex system integration error " + fmt(err));
                   CVec residual = (A * t1).exp() * y0 - exact_vec;
                   check_true(residual.norm() <= 1e-9 * (1.0 + exact_vec.norm()),
                              "matrix exponential residual");
                   return {"n=" + std::to_string(n) + ", err=" + fmt(err),
                           "Eigen expm complex system"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson ev = harness::cjson::array();
                   for (int k = 0; k < n; ++k) {
                       ev.push_back(harness::cjson::array(
                           {harness::jsafe_num(exact_vec(k).real()),
                            harness::jsafe_num(exact_vec(k).imag())}));
                   }
                   harness::cjson fields = harness::cjson::object();
                   fields["x0"] = 0.0;
                   fields["xend"] = t1;
                   fields["rtol"] = 1e-9;
                   fields["atol"] = 1e-12;
                   std::string z0text;
                   for (int k = 0; k < n; ++k) {
                       fields["f" + std::to_string(k + 1)] =
                           odex_complex_linear_field(A, k, n);
                       if (k) z0text += ", ";
                       z0text += odex_complex_expr(y0(k));
                   }
                   fields["z0"] = z0text;
                   return harness::make_problem_contract("ODEExt.ComplexSystems", harness::topic_problem("ode.complex", fields), ev.dump(), "complex_vector", 1e-6, 1e-6, false);
               });
    });
}


// ---------------------------------------------------------------------------
// 3-variable coupled systems (30)
// ---------------------------------------------------------------------------
void register_ode_three_variable() {
    Adder ad(0);
    harness::lazy_loop("ode", 20, [=](int i) mutable {
        Rng rng = rng_for("ode-ext-3var-" + std::to_string(i));
        int kind = i % 3;
        if (kind == 0) {
            Mat A = ml::random_int_mat(rng, 3, 3, -2, 2) * 0.3;
            Eigen::Vector3d y0(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            double t1 = 0.5 + 0.08 * (i % 4);
            Eigen::Vector3d exact = (A * t1).exp() * y0;
            ad.add("ODEExt.Coupled3D", "advanced",
                   "Integrate a coupled 3-variable linear system and compare with matrix exponential",
                   "3x3 A, t1=" + fmt(t1), "state at t1 equals exp(A t1) y0",
                   "Boost.Odeint RK4 + Eigen MatrixFunctions exp",
                   [=]() -> Outcome {
                       std::array<double, 3> s{y0(0), y0(1), y0(2)};
                       auto got = rk4_real<3>(A, s, 0.0, t1, 360);
                       double err = std::abs(got[0] - exact(0)) + std::abs(got[1] - exact(1)) +
                                    std::abs(got[2] - exact(2));
                       check_true(err <= 1e-5 * (1.0 + exact.norm()),
                                  "3D linear system error " + fmt(err));
                       return {"err=" + fmt(err), "Eigen/odeint 3D system"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = odex_system_fields(A, y0, 0.0, t1);
                       return harness::make_problem_contract("ODEExt.Coupled3D", harness::topic_problem("ode.numeric_system", fields), odex_named_vector(exact, t1).dump(), "named_values", 2e-5, 2e-5, false);
                   });
        } else if (kind == 1) {
            Mat A = ml::random_int_mat(rng, 3, 3, -2, 2) * 0.25;
            Eigen::Vector3d c(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            Eigen::Vector3d y0(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            double k = 0.4 + 0.15 * (i % 4);
            Mat M = Mat::Zero(4, 4);
            M.topLeftCorner(3, 3) = A;
            M.topRightCorner(3, 1) = c;
            M(3, 3) = k;
            Eigen::Vector4d aug;
            aug << y0, 1.0;
            double t1 = 0.45 + 0.07 * (i % 3);
            Eigen::Vector4d exact = (M * t1).exp() * aug;
            ad.add("ODEExt.Forced3D", "advanced",
                   "Forced 3-variable linear system y'=A y + c e^{kt} via augmented 4D exponential",
                   "3x3 A, forcing constant c with u'=k u", "y(t1) equals top 3 components of exp(M t1)[y0;1]",
                   "Eigen 4x4 augmented expm + Boost.Odeint RK4",
                   [=]() -> Outcome {
                       std::array<double, 4> s{y0(0), y0(1), y0(2), 1.0};
                       auto got = rk4_real<4>(M, s, 0.0, t1, 400);
                       double err = 0;
                       for (int k2 = 0; k2 < 4; ++k2) err += std::abs(got[k2] - exact(k2));
                       check_true(err <= 1e-5 * (1.0 + exact.norm()),
                                  "augmented 3D forced system error " + fmt(err));
                       check_true(std::abs(got[3] - std::exp(k * t1)) < 1e-5,
                                  "augmented forcing variable mismatch");
                       return {"err=" + fmt(err), "Eigen augmented exponential"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = odex_system_fields(M, aug, 0.0, t1);
                       return harness::make_problem_contract("ODEExt.Forced3D", harness::topic_problem("ode.numeric_system", fields), odex_named_vector(exact, t1).dump(), "named_values", 3e-5, 3e-5, false);
                   });
        } else {
            Eigen::Vector3d I(1.0 + 0.2 * (i % 3), 2.0 + 0.1 * (i % 4), 3.0 + 0.15 * (i % 2));
            Eigen::Vector3d w0(rng.uniform_real(-1, 1), rng.uniform_real(-1, 1), rng.uniform_real(-1, 1));
            double t1 = 1.2 + 0.2 * (i % 3);
            ad.add("ODEExt.EulerTop", "advanced",
                   "Rigid-body Euler top equations conserve kinetic energy and angular momentum norm",
                   "I=(" + fmt(I(0)) + "," + fmt(I(1)) + "," + fmt(I(2)) + "), t1=" + fmt(t1),
                   "E=0.5 sum I_k w_k^2 and |I w| conserved",
                   "Boost.Odeint RK4 on nonlinear 3D Euler equations",
                   [=]() -> Outcome {
                       auto sys = [=](const std::array<double, 3>& w, std::array<double, 3>& dw, double) {
                           dw[0] = (I(1) - I(2)) / I(0) * w[1] * w[2];
                           dw[1] = (I(2) - I(0)) / I(1) * w[2] * w[0];
                           dw[2] = (I(0) - I(1)) / I(2) * w[0] * w[1];
                       };
                       auto invariants = [&](const std::array<double, 3>& w) {
                           double E = 0.5 * (I(0) * w[0] * w[0] + I(1) * w[1] * w[1] + I(2) * w[2] * w[2]);
                           double L2 = std::pow(I(0) * w[0], 2) + std::pow(I(1) * w[1], 2) +
                                       std::pow(I(2) * w[2], 2);
                           return std::pair<double, double>(E, L2);
                       };
                       std::array<double, 3> s{w0(0), w0(1), w0(2)};
                       auto before = invariants(s);
                       auto after_s = rk4_integrate(sys, s, 0.0, t1, 500);
                       auto after = invariants(after_s);
                       check_true(std::abs(after.first - before.first) <= 1e-6 * (1.0 + before.first),
                                  "Euler top energy drift too large");
                       check_true(std::abs(after.second - before.second) <= 1e-6 * (1.0 + before.second),
                                  "Euler top angular momentum drift too large");
                       return {"dE=" + fmt(std::abs(after.first - before.first)),
                               "Boost.Odeint Euler top invariants"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto sys = [=](const std::array<double, 3>& w,
                                      std::array<double, 3>& dw, double) {
                           dw[0] = (I(1) - I(2)) / I(0) * w[1] * w[2];
                           dw[1] = (I(2) - I(0)) / I(1) * w[2] * w[0];
                           dw[2] = (I(0) - I(1)) / I(2) * w[0] * w[1];
                       };
                       std::array<double, 3> s{w0(0), w0(1), w0(2)};
                       auto fin = rk4_integrate(sys, s, 0.0, t1, 500);
                       Eigen::Vector3d v(fin[0], fin[1], fin[2]);
                       harness::cjson fields = harness::cjson::object();
                       fields["x0"] = 0.0;
                       fields["xend"] = t1;
                       fields["rtol"] = 1e-9;
                       fields["atol"] = 1e-12;
                       fields["f1"] = "(" + odex_num((I(1) - I(2)) / I(0)) + ")*y2*y3";
                       fields["f2"] = "(" + odex_num((I(2) - I(0)) / I(1)) + ")*y3*y1";
                       fields["f3"] = "(" + odex_num((I(0) - I(1)) / I(2)) + ")*y1*y2";
                       fields["y1_0"] = w0(0);
                       fields["y2_0"] = w0(1);
                       fields["y3_0"] = w0(2);
                       return harness::make_problem_contract("ODEExt.EulerTop", harness::topic_problem("ode.numeric_system", fields), odex_named_vector(v, t1).dump(), "named_values", 2e-4, 2e-4, false);
                   });
        }
    });
}


// ---------------------------------------------------------------------------
// Higher-dimensional systems 4D-6D (30)
// ---------------------------------------------------------------------------
void register_ode_higher_dim() {
    Adder ad(0);
    harness::lazy_loop("ode", 30, [=](int i) mutable {
        Rng rng = rng_for("ode-ext-highdim-" + std::to_string(i));
        int kind = i % 2;
        if (kind == 0) {
            int n = 4 + (i % 2) * 2;
            Mat A = ml::random_int_mat(rng, n, n, -2, 2) * 0.18;
            Vec y0(n);
            for (int k = 0; k < n; ++k) y0(k) = 0.5 * (k + 1) - 0.3 * (i % 3);
            double t1 = 0.4 + 0.1 * (i % 4);
            Vec exact = (A * t1).exp() * y0;
            ad.add("ODEExt.HighDimensional", "advanced",
                   "Integrate a " + std::to_string(n) + "-dimensional linear system against Eigen matrix exponential",
                   "n=" + std::to_string(n) + ", t1=" + fmt(t1), "state vector matches exp(A t1) y0",
                   "Boost.Odeint RK4 + Eigen MatrixFunctions exp",
                   [=]() -> Outcome {
                       double err = 0;
                       if (n == 4) {
                           std::array<double, 4> s{y0(0), y0(1), y0(2), y0(3)};
                           auto got = rk4_real<4>(A, s, 0.0, t1, 450);
                           for (int k = 0; k < 4; ++k) err += std::abs(got[k] - exact(k));
                       } else {
                           std::array<double, 6> s{y0(0), y0(1), y0(2), y0(3), y0(4), y0(5)};
                           auto got = rk4_real<6>(A, s, 0.0, t1, 450);
                           for (int k = 0; k < 6; ++k) err += std::abs(got[k] - exact(k));
                       }
                       check_true(err <= 1e-4 * (1.0 + exact.norm()),
                                  "high-dimensional linear error " + fmt(err));
                       return {"n=" + std::to_string(n) + ", err=" + fmt(err),
                               "Eigen expm high-dimensional system"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = odex_system_fields(A, y0, 0.0, t1);
                       return harness::make_problem_contract("ODEExt.HighDimensional", harness::topic_problem("ode.numeric_system", fields), odex_named_vector(exact, t1).dump(), "named_values", 5e-5, 5e-5, false);
                   });
        } else {
            int nmass = 2 + (i % 2); // 2 masses -> 4D, 3 masses -> 6D
            int dim = 2 * nmass;
            Vec k(nmass), y0(dim);
            for (int kk = 0; kk < nmass; ++kk) k(kk) = 0.8 + 0.3 * kk + 0.1 * (i % 3);
            double kc = 0.4 + 0.15 * (i % 4);
            for (int kk = 0; kk < dim; ++kk) y0(kk) = 0.3 * ((kk % 3) - 1) + 0.2;
            Mat A = Mat::Zero(dim, dim);
            for (int kk = 0; kk < nmass; ++kk) {
                A(2 * kk, 2 * kk + 1) = 1.0;
                if (kk > 0) {
                    A(2 * kk + 1, 2 * (kk - 1)) += kc;
                    A(2 * kk + 1, 2 * kk) -= kc;
                }
                if (kk + 1 < nmass) {
                    A(2 * kk + 1, 2 * (kk + 1)) += kc;
                    A(2 * kk + 1, 2 * kk) -= kc;
                }
                A(2 * kk + 1, 2 * kk) -= k(kk);
            }
            Vec exact = (A * 0.7).exp() * y0;
            ad.add("ODEExt.OscillatorChain", "advanced",
                   "Coupled " + std::to_string(nmass) + "-mass oscillator chain in " +
                       std::to_string(dim) + " dimensions conserves energy and matches exact flow",
                   "dim=" + std::to_string(dim) + ", kc=" + fmt(kc),
                   "energy invariant and final state equals exp(A t) y0",
                   "Boost.Odeint RK4 + Eigen expm + quadratic energy",
                   [=]() -> Outcome {
                       auto energy = [&](const Vec& z) {
                           double e = 0;
                           for (int kk = 0; kk < nmass; ++kk) {
                               double q = z(2 * kk), v = z(2 * kk + 1);
                               e += 0.5 * v * v + 0.5 * k(kk) * q * q;
                               if (kk + 1 < nmass) {
                                   double q2 = z(2 * (kk + 1));
                                   e += 0.5 * kc * (q - q2) * (q - q2);
                               }
                           }
                           return e;
                       };
                       double e0 = energy(y0);
                       double err = 0;
                       if (dim == 4) {
                           std::array<double, 4> s{y0(0), y0(1), y0(2), y0(3)};
                           auto got = rk4_real<4>(A, s, 0.0, 0.7, 600);
                           for (int kk = 0; kk < 4; ++kk) err += std::abs(got[kk] - exact(kk));
                           Vec z(4);
                           for (int kk = 0; kk < 4; ++kk) z(kk) = got[kk];
                           check_true(std::abs(energy(z) - e0) <= 1e-6 * (1.0 + e0),
                                      "4D oscillator energy drift");
                       } else {
                           std::array<double, 6> s{y0(0), y0(1), y0(2), y0(3), y0(4), y0(5)};
                           auto got = rk4_real<6>(A, s, 0.0, 0.7, 600);
                           for (int kk = 0; kk < 6; ++kk) err += std::abs(got[kk] - exact(kk));
                           Vec z(6);
                           for (int kk = 0; kk < 6; ++kk) z(kk) = got[kk];
                           check_true(std::abs(energy(z) - e0) <= 1e-6 * (1.0 + e0),
                                      "6D oscillator energy drift");
                       }
                       check_true(err <= 1e-4 * (1.0 + exact.norm()),
                                  "oscillator chain state error " + fmt(err));
                       return {"dim=" + std::to_string(dim) + ", err=" + fmt(err),
                               "Eigen/odeint oscillator chain"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = odex_system_fields(A, y0, 0.0, 0.7);
                       return harness::make_problem_contract("ODEExt.OscillatorChain", harness::topic_problem("ode.numeric_system", fields), odex_named_vector(exact, 0.7).dump(), "named_values", 5e-5, 5e-5, false);
                   });
        }
    });
}

} // namespace

void mb_ode_ext_part2();

void register_ode_ext() {
    register_ode_complex_scalar();
    register_ode_complex_systems();
    register_ode_three_variable();
    register_ode_higher_dim();
    mb_ode_ext_part2();
}
