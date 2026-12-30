// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "ode_deps.hpp"

#include <array>
#include <tuple>
#include <boost/math/differentiation/autodiff.hpp>
#include <boost/numeric/odeint.hpp>
#include <boost/numeric/odeint/stepper/rosenbrock4.hpp>
#include <boost/numeric/odeint/stepper/implicit_euler.hpp>
#include <boost/numeric/odeint/stepper/symplectic_rkn_sb3a_mclachlan.hpp>
#include <boost/numeric/odeint/stepper/euler.hpp>
#include <boost/numeric/odeint/stepper/modified_midpoint.hpp>
#include <boost/numeric/odeint/stepper/velocity_verlet.hpp>
#include <gsl/gsl_odeiv2.h>

namespace odeh {

using namespace ml;
using harness::Outcome;
using harness::Rng;
using harness::ValidationError;
using harness::check_close;
using harness::check_rel;
using harness::check_true;
using harness::fmt;
using harness::rng_for;
using State1 = std::array<double, 1>;
using State2 = std::array<double, 2>;
using State3 = std::array<double, 3>;
using State4 = std::array<double, 4>;

inline int& odeh_id_counter() {
    static int c = 0;
    return c;
}

struct Adder {
    int offset;
    int counter = 0;
    explicit Adder(int off) : offset(off) { (void)offset; }
    void add(const std::string& cat, const std::string& diff,
             const std::string& desc, const std::string& input,
             const std::string& expected, const std::string& val,
             std::function<Outcome()> fn,
             std::function<harness::ProblemContract()> contract_fn = {}) {
        if (harness::in_lazy_materialize()) {
            harness::emit_materialized(harness::TestCase{
                std::string(), "ode", cat, diff, desc, input, expected, val, std::move(fn), 0,
                std::move(contract_fn)});
            return;
        }
        ++counter;
        int n = ++odeh_id_counter();
        std::ostringstream os;
        os << "ODE-" << std::setw(4) << std::setfill('0') << n;
        harness::Registrar reg(harness::TestCase{
            os.str(), "ode", cat, diff, desc, input, expected, val, std::move(fn), 0,
            std::move(contract_fn)});
    }
};

namespace detail {
template <typename T> struct ResTraits;
template <typename C, typename R, typename A>
struct ResTraits<R (C::*)(double, const A&) const> {
    using Arr = A;
};
template <typename T>
using ResArr = typename ResTraits<decltype(&T::operator())>::Arr;
template <typename T>
constexpr size_t res_order() {
    return std::tuple_size<ResArr<T>>::value - 1;
}
} // namespace detail

template <size_t Order, typename Y, typename Res>
void verify_ode_order(const Y& y, const Res& res, double x0,
                      std::initializer_list<double> ic,
                      const std::vector<double>& xs, const std::string& label,
                      double tol = 1e-6) {
    auto d0 = autodiff_derivs<Order>(y, x0);
    size_t kk = 0;
    for (double v : ic) {
        if (kk > Order) break;
        check_close(d0[kk], v, 1e-8 * (1 + std::fabs(v)), label + ": initial condition");
        ++kk;
    }
    if (kk < Order) throw ValidationError(label + ": missing initial conditions");
    for (double x : xs) {
        auto d = autodiff_derivs<Order>(y, x);
        double r = res(x, d);
        check_rel(r, 0.0, tol, tol, label + ": ODE residual");
    }
}

template <typename Y, typename Res>
void verify_ode(const Y& y, const Res& res, double x0,
                std::initializer_list<double> ic,
                const std::vector<double>& xs, const std::string& label,
                double tol = 1e-6) {
    verify_ode_order<detail::res_order<Res>()>(y, res, x0, ic, xs, label, tol);
}

template <typename Sys, typename State>
State rk4_integrate(Sys sys, State s0, double t0, double t1, int steps) {
    boost::numeric::odeint::runge_kutta4<State> stepper;
    State s = s0;
    double h = (t1 - t0) / steps;
    for (int i = 0; i < steps; ++i) stepper.do_step(sys, s, t0 + i * h, h);
    return s;
}

template <typename Sys, typename State>
State adaptive_integrate(Sys sys, State s0, double t0, double t1, double eps = 1e-10) {
    using namespace boost::numeric::odeint;
    State s = s0;
    auto stepper = make_controlled(eps, eps, runge_kutta_cash_karp54<State>());
    integrate_adaptive(stepper, sys, s, t0, t1, 0.01);
    return s;
}

template <typename Sys, typename State>
State dopri_integrate(Sys sys, State s0, double t0, double t1, double eps = 1e-10) {
    using namespace boost::numeric::odeint;
    State s = s0;
    auto stepper = make_controlled(eps, eps, runge_kutta_dopri5<State>());
    integrate_adaptive(stepper, sys, s, t0, t1, 0.01);
    return s;
}

struct GosllParams {
    const std::function<double(double, double)>* f1 = nullptr;
};

inline int gsl_f1(double t, const double y[], double dydt[], void* params) {
    auto* p = static_cast<GosllParams*>(params);
    dydt[0] = (*p->f1)(t, y[0]);
    return GSL_SUCCESS;
}

inline int gsl_f1_jac(double t, const double y[], double* dfdy, double dfdt[], void* params) {
    auto* p = static_cast<GosllParams*>(params);
    const double h = 1e-6;
    double f0 = (*p->f1)(t, y[0]);
    double fp = (*p->f1)(t, y[0] + h);
    double fm = (*p->f1)(t, y[0] - h);
    dfdy[0] = (fp - fm) / (2 * h);
    if (dfdt) {
        double tp = (*p->f1)(t + h, y[0]);
        double tm = (*p->f1)(t - h, y[0]);
        dfdt[0] = (tp - tm) / (2 * h);
    }
    (void)f0;
    return GSL_SUCCESS;
}

inline double gsl_odeiv_f1_impl(const std::function<double(double, double)>& f,
                                double t0, double y0, double t1, int steps,
                                const gsl_odeiv2_step_type* stype) {
    GosllParams p{&f};
    gsl_odeiv2_system sys{gsl_f1, gsl_f1_jac, 1, &p};
    gsl_odeiv2_driver* d = gsl_odeiv2_driver_alloc_y_new(
        &sys, stype, (t1 - t0) / steps, 1e-10, 1e-10);
    double y[1] = {y0};
    double t = t0;
    for (int i = 0; i < steps; ++i) {
        double h = (t1 - t0) / steps;
        int rc = gsl_odeiv2_driver_apply(d, &t, t + h, y);
        if (rc != GSL_SUCCESS) { gsl_odeiv2_driver_free(d); throw std::runtime_error("gsl_odeiv2 failed"); }
    }
    gsl_odeiv2_driver_free(d);
    return y[0];
}

inline double gsl_odeiv_f1(const std::function<double(double, double)>& f,
                           double t0, double y0, double t1, int steps) {
    return gsl_odeiv_f1_impl(f, t0, y0, t1, steps, gsl_odeiv2_step_rk4);
}

inline double gsl_bsimp_1(const std::function<double(double, double)>& f,
                          double t0, double y0, double t1, int steps) {
    return gsl_odeiv_f1_impl(f, t0, y0, t1, steps, gsl_odeiv2_step_bsimp);
}

struct GosllBsim {
    const std::function<void(double, const double*, double*)>* f = nullptr;
};

inline int gsl_fsys(double t, const double y[], double dydt[], void* params) {
    auto* p = static_cast<GosllBsim*>(params);
    (*p->f)(t, y, dydt);
    return GSL_SUCCESS;
}

inline int gsl_fsys_jac(double t, const double y[], double* dfdy, double dfdt[], void* params) {
    auto* p = static_cast<GosllBsim*>(params);
    const double h = 1e-6;
    for (int j = 0; j < 2; ++j) {
        double yp[2] = {y[0], y[1]}, ym[2] = {y[0], y[1]};
        yp[j] += h;
        ym[j] -= h;
        double fp[2], fm[2];
        (*p->f)(t, yp, fp);
        (*p->f)(t, ym, fm);
        dfdy[0 * 2 + j] = (fp[0] - fm[0]) / (2 * h);
        dfdy[1 * 2 + j] = (fp[1] - fm[1]) / (2 * h);
    }
    if (dfdt) {
        double fp[2], fm[2];
        (*p->f)(t + h, y, fp);
        (*p->f)(t - h, y, fm);
        dfdt[0] = (fp[0] - fm[0]) / (2 * h);
        dfdt[1] = (fp[1] - fm[1]) / (2 * h);
    }
    return GSL_SUCCESS;
}

inline void gsl_bsimp_2(const std::function<void(double, const double*, double*)>& f,
                        double t0, double y0, double y1, double t1, int steps,
                        double* out0, double* out1) {
    GosllBsim p{&f};
    gsl_odeiv2_system sys{gsl_fsys, gsl_fsys_jac, 2, &p};
    gsl_odeiv2_driver* d = gsl_odeiv2_driver_alloc_y_new(
        &sys, gsl_odeiv2_step_bsimp, (t1 - t0) / steps, 1e-10, 1e-10);
    double y[2] = {y0, y1};
    double t = t0;
    for (int i = 0; i < steps; ++i) {
        double h = (t1 - t0) / steps;
        int rc = gsl_odeiv2_driver_apply(d, &t, t + h, y);
        if (rc != GSL_SUCCESS) { gsl_odeiv2_driver_free(d); throw std::runtime_error("gsl bsimp failed"); }
    }
    gsl_odeiv2_driver_free(d);
    *out0 = y[0];
    *out1 = y[1];
}

} // namespace odeh
