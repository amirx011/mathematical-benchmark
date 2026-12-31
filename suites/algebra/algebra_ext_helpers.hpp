// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helper definitions for the algebra_ext suite.
#pragma once

// Mathematics-driven algebra tests independent of any specific engine kernel:
// complex coefficients/roots, complex analysis, multivariate systems and
// elimination, exact number theory, inequalities/optimization, sequences and
// combinatorics, finite fields, and quaternions/Mobius geometry.
#include "algebra_deps.hpp"

#include <Eigen/Geometry>
#include <boost/math/constants/constants.hpp>
#include <algorithm>
#include <cmath>
#include <set>

using namespace ml;
using harness::Outcome;
using harness::Rng;
using harness::ValidationError;
using harness::check_close;
using harness::check_true;
using harness::fmt;
using harness::rng_for;

namespace {


void add_alg_ext(const std::string& cat, const std::string& diff,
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


std::vector<Cplx> cpoly_from_roots(const std::vector<Cplx>& roots, Cplx lead) {
    std::vector<Cplx> p = {lead};
    for (const auto& r : roots) p = ml::poly_mul_complex(p, {-r, Cplx(1, 0)});
    return p;
}


// ---------------------------------------------------------------------------
// Helpers for live-core contract requests/oracles (derived from actual inputs)
// ---------------------------------------------------------------------------
std::string ext_cstr(const Cplx& z, int prec = 15) {
    std::string rs = harness::num_str(z.real(), prec);
    double im = z.imag();
    if (std::abs(im) < 1e-300) return rs;
    std::string is = harness::num_str(std::abs(im), prec);
    return rs + (im >= 0 ? "+" : "-") + is + "*i";
}


std::string ext_clit(const Cplx& z, int prec = 15) {
    return "(" + ext_cstr(z, prec) + ")";
}


std::string ext_poly_expr_z(const std::vector<Cplx>& coeffs, int prec = 15) {
    std::string out;
    for (size_t k = 0; k < coeffs.size(); ++k) {
        const Cplx& c = coeffs[k];
        if (std::abs(c) < 1e-14) continue;
        std::string term = ext_clit(c, prec);
        if (k == 1) term += "*z";
        else if (k > 1) term += "*z^" + std::to_string(k);
        if (out.empty()) out = term;
        else out += " + " + term;
    }
    return out.empty() ? "0" : out;
}


std::string ext_factor_poly_expr(const std::vector<Cplx>& roots, const Cplx& lead,
                                 int prec = 15) {
    std::string out = ext_clit(lead, prec);
    for (const auto& r : roots) {
        out += "*(x-(" + ext_cstr(r, prec) + "))";
    }
    return out;
}


std::string ext_mpq_lit(const Cplx& z, int prec = 15) {
    return "[" + ext_cstr(z, prec) + "]";
}


std::string ext_fp_poly_text(std::vector<long long> coeffs, long long p) {
    for (auto& c : coeffs) {
        c %= p;
        if (c < 0) c += p;
    }
    while (coeffs.size() > 1 && coeffs.back() == 0) coeffs.pop_back();
    std::string out;
    bool first = true;
    for (int k = static_cast<int>(coeffs.size()) - 1; k >= 0; --k) {
        long long c = coeffs[k];
        if (c == 0) continue;
        if (!first) out += " + ";
        if (k == 0 || c != 1) out += std::to_string(c);
        if (k > 0) {
            out += "x";
            if (k > 1) out += "^" + std::to_string(k);
        }
        first = false;
    }
    return out.empty() ? "0" : out;
}


long long ext_primitive_root_ll(long long p) {
    for (long long g = 2; g < p; ++g) {
        long long order = 1;
        long long v = g % p;
        while (v != 1 && order <= p) {
            v = static_cast<long long>((__int128)v * g % p);
            ++order;
        }
        if (order == p - 1) return g;
    }
    return -1;
}


bool ext_is_prime_ll(long long n) {
    if (n < 2) return false;
    if (n % 2 == 0) return n == 2;
    for (long long d = 3; d * d <= n; d += 2)
        if (n % d == 0) return false;
    return true;
}


std::string ext_quadratic_form_expr(const Mat& A) {
    static const char* vars[3] = {"x", "y", "z"};
    std::string out;
    for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
            double v = static_cast<double>(A(r, c));
            if (std::abs(v) < 1e-14) continue;
            bool neg = v < 0;
            double av = std::fabs(v);
            std::string term;
            if (std::abs(av - 1.0) > 1e-14) term += harness::num_str(av, 15) + "*";
            term += vars[r];
            term += "*";
            term += vars[c];
            if (out.empty()) {
                out = (neg ? "-" : "") + term;
            } else {
                out += (neg ? " - " : " + ") + term;
            }
        }
    }
    return out.empty() ? "0" : out;
}


long long ext_stirling2(int n, int k) {
    std::vector<std::vector<long long>> S(n + 1, std::vector<long long>(k + 1, 0));
    S[0][0] = 1;
    for (int row = 1; row <= n; ++row) {
        for (int j = 1; j <= std::min(row, k); ++j)
            S[row][j] = j * S[row - 1][j] + S[row - 1][j - 1];
    }
    return (k >= 0 && k <= n) ? S[n][k] : 0;
}


std::string ext_fp_factor_text(const std::vector<long>& roots, long p) {
    std::map<long, int> mult;
    for (long r : roots) {
        long rr = ((r % p) + p) % p;
        mult[rr]++;
    }
    std::string out;
    for (const auto& kv : mult) {
        long r = kv.first;
        if (r == 0) out += "(x)";
        else out += "(x - " + std::to_string(r) + ")";
        if (kv.second > 1) out += "^" + std::to_string(kv.second);
    }
    return out;
}


// ---------------------------------------------------------------------------
// Complex analysis: derivatives, harmonicity, transcendence, integrals (25)
// ---------------------------------------------------------------------------
double contour_real(const std::function<Cplx(Cplx)>& f, double R, double a_re, double a_im) {
    return integrate_gsl([&](double t) {
        Cplx z(R * std::cos(t), R * std::sin(t));
        Cplx dz(-R * std::sin(t), R * std::cos(t));
        Cplx a(a_re, a_im);
        return (f(z) / (z - a) * dz).real();
    }, 0.0, 2.0 * M_PI, 1e-9);
}

double contour_imag(const std::function<Cplx(Cplx)>& f, double R, double a_re, double a_im) {
    return integrate_gsl([&](double t) {
        Cplx z(R * std::cos(t), R * std::sin(t));
        Cplx dz(-R * std::sin(t), R * std::cos(t));
        Cplx a(a_re, a_im);
        return (f(z) / (z - a) * dz).imag();
    }, 0.0, 2.0 * M_PI, 1e-9);
}


// ---------------------------------------------------------------------------
// Finite fields and modular polynomial algebra (25)
// ---------------------------------------------------------------------------
long mod_pow_ll(long a, long e, long p) {
    long r = 1 % p;
    a %= p;
    if (a < 0) a += p;
    while (e > 0) {
        if (e & 1) r = (__int128)r * a % p;
        a = (__int128)a * a % p;
        e >>= 1;
    }
    return r;
}

} // namespace

