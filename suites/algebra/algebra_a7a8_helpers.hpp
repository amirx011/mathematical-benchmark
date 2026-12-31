// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helper definitions for the algebra_a7a8 suite.
#pragma once

#include "algebra_deps.hpp"

#include <boost/math/differentiation/autodiff.hpp>
#include <boost/multiprecision/mpfr.hpp>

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


void add_alg3(const std::string& cat, const std::string& diff,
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


double fact(int k) {
    double r = 1;
    for (int i = 2; i <= k; ++i) r *= i;
    return r;
}


double round_dec(double v, int decimals) {
    double scale = std::pow(10.0, decimals);
    double r = std::round(v * scale) / scale;
    if (std::fabs(r) < 1e-12) r = 0.0;
    return r;
}


double round_half(double v) {
    double r = std::round(v * 2.0) / 2.0;
    if (std::fabs(r) < 1e-12) r = 0.0;
    return r;
}


std::string real_poly_expr(const std::vector<double>& p, const std::string& var = "x") {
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


std::string affine_expr(double a, double b, const std::string& var, int prec = 3) {
    std::string out = harness::num_str(a, prec) + "*" + var;
    if (std::fabs(b) > 1e-15) {
        out += (b >= 0 ? " + " : " - ") + harness::num_str(std::fabs(b), prec);
    }
    return out;
}


std::string x_minus(double c, int prec = 3) {
    if (std::fabs(c) < 1e-15) return "x";
    if (c > 0) return "x - " + harness::num_str(c, prec);
    return "x + " + harness::num_str(-c, prec);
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

