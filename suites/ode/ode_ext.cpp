// SPDX-License-Identifier: GPL-3.0-or-later
// Mathematics-driven ODE/PDE tests beyond the standard suite scope:
// complex IVPs and complex linear systems, 3-variable systems, 4D-6D systems,
// 5th/6th-order equations, Sturm-Liouville BVPs, separation-of-variables PDEs
// and delay differential equations.
#include "ode_common.hpp"

#include <Eigen/Dense>
#include <boost/math/constants/constants.hpp>

using namespace odeh;
using ml::Cplx;
using ml::CMat;
using ml::CVec;
using ml::Mat;
using ml::Vec;

namespace {

std::string odex_num(double v) { return harness::num_str(v, 12); }

std::string odex_complex_expr(const Cplx& z) {
    double re = z.real(), im = z.imag();
    if (std::fabs(im) < 1e-15) return odex_num(re);
    std::string s = odex_num(re);
    s += (im >= 0 ? " + " : " - ");
    s += odex_num(std::fabs(im)) + "*i";
    return s;
}

template <typename M>
std::string odex_linear_field(const M& A, int row, int n) {
    std::string s;
    for (int j = 0; j < n; ++j) {
        double a = static_cast<double>(A(row, j));
        if (std::fabs(a) < 1e-15) continue;
        if (!s.empty()) s += (a >= 0 ? " + " : " - ");
        else if (a < 0) s += "-";
        double mag = std::fabs(a);
        if (std::fabs(mag - 1.0) > 1e-15) s += "(" + odex_num(mag) + ")*";
        s += "y" + std::to_string(j + 1);
    }
    if (s.empty()) s = "0";
    return s;
}

template <typename M>
std::string odex_complex_linear_field(const M& A, int row, int n) {
    std::string s;
    for (int j = 0; j < n; ++j) {
        Cplx a = A(row, j);
        if (std::abs(a) < 1e-15) continue;
        std::string term = "(" + odex_complex_expr(a) + ")*z" + std::to_string(j + 1);
        if (s.empty()) s = term;
        else s += " + " + term;
    }
    return s.empty() ? "0" : s;
}

harness::cjson odex_complex_scalar_fields(const std::string& f1,
                                          const std::string& z0, double t1) {
    harness::cjson fields = harness::cjson::object();
    fields["f1"] = f1;
    fields["z0"] = z0;
    fields["x0"] = 0.0;
    fields["xend"] = t1;
    fields["rtol"] = 1e-9;
    fields["atol"] = 1e-12;
    return fields;
}

template <typename M, typename V>
harness::cjson odex_system_fields(const M& A, const V& y0, double x0, double xend,
                                  double rtol = 1e-9, double atol = 1e-12) {
    const int n = static_cast<int>(A.rows());
    harness::cjson f = harness::cjson::object();
    f["x0"] = x0;
    f["xend"] = xend;
    f["rtol"] = rtol;
    f["atol"] = atol;
    for (int i = 0; i < n; ++i) {
        f["f" + std::to_string(i + 1)] = odex_linear_field(A, i, n);
        f["y" + std::to_string(i + 1) + "_0"] = harness::jsafe_num(static_cast<double>(y0(i)));
    }
    return f;
}

template <typename V>
harness::cjson odex_named_vector(const V& v, double t) {
    harness::cjson exp = harness::cjson::object();
    const std::string ts = fmt(t, 6);
    for (int i = 0; i < static_cast<int>(v.size()); ++i) {
        exp["y" + std::to_string(i + 1) + "(" + ts + ")"] =
            harness::jsafe_num(static_cast<double>(v(i)));
    }
    return exp;
}

harness::cjson odex_samples2(const std::vector<std::pair<double, double>>& pts,
                             const std::function<double(double, double)>& fn) {
    harness::cjson arr = harness::cjson::array();
    for (const auto& pt : pts) {
        harness::cjson s = harness::cjson::object();
        s["vars"] = harness::cjson::object({{"x", pt.first}, {"y", pt.second}});
        s["value"] = harness::jsafe_num(fn(pt.first, pt.second));
        arr.push_back(s);
    }
    return arr;
}

template <size_t N>
std::array<Cplx, N> rk4_complex(const CMat& A, const std::array<Cplx, N>& y0,
                                double t0, double t1, int steps) {
    auto sys = [&](const std::array<Cplx, N>& y, std::array<Cplx, N>& dy, double) {
        Eigen::Map<const CVec> v(y.data(), N);
        CVec out = A * v;
        for (size_t k = 0; k < N; ++k) dy[k] = out(static_cast<int>(k));
    };
    return rk4_integrate(sys, y0, t0, t1, steps);
}

template <size_t N>
std::array<double, N> rk4_real(const Mat& A, const std::array<double, N>& y0,
                               double t0, double t1, int steps) {
    auto sys = [&](const std::array<double, N>& y, std::array<double, N>& dy, double) {
        Eigen::Map<const Vec> v(y.data(), N);
        Vec out = A * v;
        for (size_t k = 0; k < N; ++k) dy[k] = out(static_cast<int>(k));
    };
    return rk4_integrate(sys, y0, t0, t1, steps);
}

template <size_t N>
double vec_abs_norm(const std::array<Cplx, N>& a, const std::array<Cplx, N>& b) {
    double s = 0;
    for (size_t k = 0; k < N; ++k) s += std::norm(a[k] - b[k]);
    return std::sqrt(s);
}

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

void register_ode_ext() {
    register_ode_complex_scalar();
    register_ode_complex_systems();
    register_ode_three_variable();
    register_ode_higher_dim();
    register_ode_high_order();
    register_ode_bvp();
    register_ode_pde();
    register_ode_dde();
}
