// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helper definitions for the algebra_a1a4 suite.
#pragma once

#include "algebra_deps.hpp"

#include <complex>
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


void add_alg1(const std::string& cat, const std::string& diff,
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


std::vector<double> poly_from_real_roots(const std::vector<double>& roots, double lead = 1.0) {
    std::vector<double> p = {lead};
    for (double r : roots) p = ml::poly_mul_real(p, {-r, 1.0});
    return p;
}


std::vector<Cplx> cpoly_from_roots(const std::vector<Cplx>& roots, Cplx lead = Cplx(1, 0)) {
    std::vector<Cplx> p = {lead};
    for (const auto& r : roots) p = ml::poly_mul_complex(p, {-r, Cplx(1, 0)});
    return p;
}


std::vector<double> poly_from_complex_roots_real(const std::vector<Cplx>& roots, double lead = 1.0) {
    auto cp = cpoly_from_roots(roots, Cplx(lead, 0));
    std::vector<double> p(cp.size());
    for (size_t i = 0; i < cp.size(); ++i) {
        if (std::abs(cp[i].imag()) > 1e-9) throw std::runtime_error("complex root set does not produce real polynomial");
        p[i] = cp[i].real();
    }
    return p;
}


void check_vieta_real(const std::vector<double>& p, const std::vector<Cplx>& roots, double tol = 1e-6) {
    size_t n = p.size() - 1;
    if (roots.size() != n) throw ValidationError("Vieta: root count mismatch");
    Cplx sum(0, 0), prod(1, 0);
    for (auto r : roots) {
        sum += r;
        prod *= r;
    }
    Cplx expected_sum = -p[n - 1] / p[n];
    Cplx expected_prod = ((n % 2 == 0) ? Cplx(1) : Cplx(-1)) * p[0] / p[n];
    if (std::abs(sum - expected_sum) > tol * std::max(1.0, std::abs(expected_sum)) ||
        std::abs(prod - expected_prod) > tol * std::max(1.0, std::abs(expected_prod))) {
        throw ValidationError("Vieta symmetric sums do not match coefficients");
    }
}


int count_near(const std::vector<Cplx>& roots, Cplx target, double radius) {
    int c = 0;
    for (auto r : roots) if (std::abs(r - target) <= radius) ++c;
    return c;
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


std::string linear_expr(double a, double b, const std::string& var = "x") {
    std::string out;
    if (std::fabs(a) > 1e-15) out = harness::num_str(a) + "*" + var;
    if (std::fabs(b) > 1e-15 || out.empty()) {
        if (out.empty()) out = harness::num_str(b);
        else out += (b >= 0 ? " + " : " - ") + harness::num_str(std::fabs(b));
    }
    return out;
}


std::string linear2_expr(double a, const std::string& v1, double b, const std::string& v2) {
    std::string out;
    if (std::fabs(a) > 1e-15) out = harness::num_str(a) + "*" + v1;
    if (std::fabs(b) > 1e-15) {
        std::string t = harness::num_str(b) + "*" + v2;
        if (out.empty()) out = t;
        else if (b >= 0) out += " + " + harness::num_str(std::fabs(b)) + "*" + v2;
        else out += " - " + harness::num_str(std::fabs(b)) + "*" + v2;
    }
    return out.empty() ? "0" : out;
}


std::string complex_literal(const Cplx& z) {
    double re = std::fabs(z.real()) < 1e-15 ? 0.0 : z.real();
    double im = std::fabs(z.imag()) < 1e-15 ? 0.0 : z.imag();
    return "(" + harness::num_str(re) + (im >= 0 ? "+" : "-") +
           harness::num_str(std::fabs(im)) + "*i)";
}


std::string complex_poly_expr(const std::vector<Cplx>& p, const std::string& var = "x") {
    std::string out;
    for (int d = (int)p.size() - 1; d >= 0; --d) {
        if (std::abs(p[d]) < 1e-14) continue;
        std::string body = (d == 0) ? "" : (d == 1 ? var : var + "^" + std::to_string(d));
        std::string term = complex_literal(p[d]);
        if (!body.empty()) term += "*" + body;
        if (out.empty()) out = term;
        else out += " + " + term;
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


harness::cjson complex_roots_json(const std::vector<Cplx>& roots) {
    harness::cjson arr = harness::cjson::array();
    for (const auto& z : roots) {
        if (std::fabs(z.imag()) < 1e-9) arr.push_back(z.real());
        else arr.push_back(harness::cjson::array({z.real(), z.imag()}));
    }
    return arr;
}


std::string factored_real_from_roots(const std::vector<Cplx>& roots) {
    std::map<long, int> mult;
    for (const auto& z : roots) ++mult[(long)std::llround(z.real())];
    std::string out;
    for (const auto& kv : mult) {
        long r = kv.first;
        std::string body = (r == 0) ? "x"
                          : (r > 0 ? "(x - " + std::to_string(r) + ")"
                                   : "(x + " + std::to_string(-r) + ")");
        if (kv.second > 1) body += "^" + std::to_string(kv.second);
        if (!out.empty()) out += "*";
        out += body;
    }
    return out.empty() ? "1" : out;
}

} // namespace

