// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helper definitions for the algebra_a5a6 suite.
#pragma once

#include "algebra_deps.hpp"

#include <boost/math/differentiation/autodiff.hpp>

using namespace ml;
using harness::Outcome;
using harness::Rng;
using harness::ValidationError;
using harness::check_close;
using harness::check_rel;
using harness::check_true;
using harness::fmt;
using harness::rng_for;

namespace {


void add_alg2(const std::string& cat, const std::string& diff,
              const std::string& desc, const std::string& input,
              const std::string& expected, const std::string& val,
              std::function<Outcome()> fn,
              std::function<harness::ProblemContract()> contract_fn = {}) {
    if (harness::in_lazy_materialize()) {
        harness::emit_materialized(harness::TestCase{
            std::string(), "algebra", cat, diff, desc, input, expected, val, std::move(fn), 0,
            std::move(contract_fn)});
        return;
    }
    int n = ++ml::alg_counter();
    std::ostringstream os;
    os << "ALG-" << std::setw(4) << std::setfill('0') << n;
    harness::Registrar reg(harness::TestCase{
        os.str(), "algebra", cat, diff, desc, input, expected, val, std::move(fn), 0,
        std::move(contract_fn)});
}


template <typename Fn, typename Ant>
void verify_antiderivative(const Fn& f, const Ant& F, double a, double b,
                           const std::string& label, double tol = 1e-5) {
    // Boost.Math autodiff verifies F'(x) = f(x) exactly (to double).
    for (double x : {a + 0.31 * (b - a), a + 0.63 * (b - a)}) {
        auto xf = boost::math::differentiation::make_fvar<double, 1>(x);
        double dF = F(xf).derivative(1);
        double fv = f(x);
        check_rel(dF, fv, tol, 1e-6, label + ": antiderivative derivative mismatch");
    }
    // Cross-check definite integral with GSL and Boost quadrature.
    std::function<double(double)> fs = f;
    double gsl_q = integrate_gsl(fs, a, b, 1e-10);
    double boost_q = quad_boost(fs, a, b);
    double exact = F(b) - F(a);
    check_close(gsl_q, exact, 1e-5 * (1 + std::fabs(exact)), label + ": GSL quadrature vs F(b)-F(a)");
    check_close(boost_q, exact, 1e-6 * (1 + std::fabs(exact)), label + ": Boost quadrature vs F(b)-F(a)");
}


template <typename Fn>
void verify_parameterized_antiderivative(const Fn& f, const Fn& F, double a, double b,
                                         const std::string& label,
                                         const std::vector<double>& params) {
    // For parameterized cases, verify derivative numerically with Boost autodiff at sample points.
    for (double x : {a + 0.29 * (b - a), a + 0.64 * (b - a)}) {
        auto xf = boost::math::differentiation::make_fvar<double, 1>(x);
        double dF = F(xf, params).derivative(1);
        double fv = f(x, params);
        check_rel(dF, fv, 1e-5, 1e-6, label + ": derivative mismatch");
    }
    std::function<double(double)> fs = [&](double x) { return f(x, params); };
    double exact = F(b, params) - F(a, params);
    double gsl_q = integrate_gsl(fs, a, b, 1e-10);
    double boost_q = quad_boost(fs, a, b);
    check_close(gsl_q, exact, 1e-5 * (1 + std::fabs(exact)), label + ": GSL quadrature");
    check_close(boost_q, exact, 1e-6 * (1 + std::fabs(exact)), label + ": Boost quadrature");
}


template <typename Fn>
void check_first_derivative(const Fn& f, double x, const std::string& label, double tol = 1e-5) {
    auto xf = boost::math::differentiation::make_fvar<double, 1>(x);
    double exact_d = f(xf).derivative(1);
    std::function<double(double)> fs = f;
    double gsl_d = deriv(fs, x, 1e-5);
    check_rel(gsl_d, exact_d, tol, 1e-5, label + ": GSL derivative vs Boost autodiff");
}


std::string poly_expr_asc(const std::vector<double>& p, const std::string& var = "x") {
    std::string out;
    for (int d = (int)p.size() - 1; d >= 0; --d) {
        double coef = p[d];
        if (std::fabs(coef) < 1e-15) continue;
        bool neg = coef < 0;
        double mag = std::fabs(coef);
        std::string body;
        if (d == 1) body = var;
        else if (d > 1) body = var + "^" + std::to_string(d);
        std::string term;
        if (body.empty()) term = harness::num_str(mag);
        else if (std::fabs(mag - 1.0) < 1e-15) term = body;
        else term = harness::num_str(mag) + "*" + body;
        if (out.empty()) out = (neg ? "-" : "") + term;
        else out += (neg ? " - " : " + ") + term;
    }
    return out.empty() ? "0" : out;
}


harness::cjson samples_x(const std::vector<double>& xs,
                         const std::function<double(double)>& fn) {
    harness::cjson arr = harness::cjson::array();
    for (double xv : xs) {
        harness::cjson s = harness::cjson::object();
        s["vars"] = harness::cjson::object({{"x", xv}});
        s["value"] = harness::jsafe_num(fn(xv));
        arr.push_back(s);
    }
    return arr;
}

} // namespace

