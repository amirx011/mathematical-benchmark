// SPDX-License-Identifier: GPL-3.0-or-later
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
// Complex-coefficient polynomial roots (25)
// ---------------------------------------------------------------------------
void register_alg_complex_poly() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-cpoly-" + std::to_string(i));
        int deg = 2 + (i % 4);
        std::vector<Cplx> roots;
        for (int k = 0; k < deg; ++k) {
            double re = 0.5 * rng.uniform_int(-4, 4);
            double im = 0.5 * rng.uniform_int(-4, 4);
            if (std::abs(Cplx(re, im)) < 0.25) re += 1.25 + 0.3 * k;
            roots.emplace_back(re, im);
        }
        Cplx lead(1.0 + 0.25 * (i % 3), -0.35 + 0.15 * (i % 4));
        if (std::abs(lead) < 0.2) lead = Cplx(1.0, 0.5);
        auto coeffs = cpoly_from_roots(roots, lead);
        add_alg_ext("ComplexAlgebra.Polynomials",
                    deg >= 4 ? "advanced" : "intermediate",
                    "Find all complex roots of a polynomial with complex coefficients",
                    "degree=" + std::to_string(deg) + ", complex coefficients",
                    "residual |p(r)| ~ 0, Vieta sums match, all constructed roots recovered",
                    "Eigen companion ComplexEigenSolver + polynomial evaluation",
                    [=]() -> Outcome {
                        auto found = roots_eigen_complex(coeffs);
                        check_poly_roots_complex(coeffs, found, 1e-6,
                                                 "complex polynomial root residual");
                        size_t n = coeffs.size() - 1;
                        check_true(found.size() == n, "root count mismatch");
                        Cplx sum(0, 0), prod(1, 0), target_sum(0, 0), target_prod(1, 0);
                        for (const auto& r : found) { sum += r; prod *= r; }
                        for (const auto& r : roots) { target_sum += r; target_prod *= r; }
                        double scale_sum = 1.0 + std::abs(target_sum);
                        double scale_prod = 1.0 + std::abs(target_prod);
                        check_true(std::abs(sum - (-coeffs[n - 1] / coeffs[n])) <
                                       1e-5 * scale_sum,
                                   "Vieta root sum mismatch");
                        Cplx vieta_prod = ((n % 2 == 0) ? Cplx(1, 0) : Cplx(-1, 0)) *
                                          coeffs[0] / coeffs[n];
                        check_true(std::abs(prod - vieta_prod) < 1e-5 * scale_prod,
                                   "Vieta root product mismatch");
                        check_true(std::abs(sum - target_sum) < 1e-5 * scale_sum,
                                   "recovered root sum mismatch");
                        check_true(std::abs(prod - target_prod) < 1e-5 * scale_prod,
                                   "recovered root product mismatch");
                        return {"deg=" + std::to_string(deg), "Eigen complex polynomial" };
                    },
                    [=]() -> harness::ProblemContract {
                        std::string poly = ext_poly_expr_z(coeffs, 12);
                        harness::ProblemSpec req = harness::calc_problem(
                            "solve_complex(" + poly + ", z)", "solve_complex");
                        harness::cjson exp = harness::cjson::array();
                        for (const auto& r : roots)
                            exp.push_back(harness::cjson::array({r.real(), r.imag()}));
                        return harness::make_problem_contract("ComplexAlgebra.Polynomials", req, exp.dump(), "root_set", 1e-6, 1e-6, false, false);
                    });
    });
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

void register_alg_complex_analysis() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-canalysis-" + std::to_string(i));
        int kind = i % 5;
        const int group = i / 5;
        if (kind == 0) {
            Cplx a(0.5 * rng.uniform_int(-2, 2), 0.25 * rng.uniform_int(-2, 2));
            Cplx b(0.2 * rng.uniform_int(-3, 3), 0.3 * rng.uniform_int(-2, 2));
            Cplx z0(0.4 + 0.1 * group, -0.3 + 0.2 * group);
            auto f = [=](Cplx z) { return z * z * z + a * z * z + b * z + Cplx(1, -1); };
            add_alg_ext("ComplexAnalysis.Derivatives", "advanced",
                        "Analytic derivative of a complex polynomial via GSL real-part differentiation",
                        "f(z)=z^3+a z^2+b z+(1-i) at z0", "f'(z0)=3z0^2+2a z0+b",
                        "GSL central difference on real/imag parts",
                        [=]() -> Outcome {
                            Cplx d = complex_deriv(f, z0, 1e-5);
                            Cplx exact = 3.0 * z0 * z0 + 2.0 * a * z0 + b;
                            check_true(std::abs(d - exact) <= 1e-4 * (1.0 + std::abs(exact)),
                                       "complex derivative mismatch: diff=" + fmt(std::abs(d - exact)));
                            Cplx xstep = (f(z0 + Cplx(1e-6, 0)) - f(z0)) / Cplx(1e-6, 0);
                            Cplx ystep = (f(z0 + Cplx(0, 1e-6)) - f(z0)) / Cplx(0, 1e-6);
                            check_true(std::abs(xstep - ystep) < 1e-4 * (1.0 + std::abs(exact)),
                                       "Cauchy-Riemann along x and y disagree");
                            return {"|f'(z0)|=" + fmt(std::abs(exact)), "GSL complex derivative"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string fstr = "z^3 + " + ext_clit(a, 17) + "*z^2 + " +
                                               ext_clit(b, 17) + "*z + (1-i)";
                            auto req = harness::topic_problem("analysis.complex", {{"case", "cauchy_riemann"}, {"f", fstr},
                                 {"z0", ext_cstr(z0, 17)}});
                            double ar = a.real(), ai = a.imag(), br = b.real();
                            std::string ux = "3*x^2 - 3*y^2 + (" +
                                             harness::num_str(2.0 * ar, 17) + ")*x + (" +
                                             harness::num_str(-2.0 * ai, 17) + ")*y + (" +
                                             harness::num_str(br, 17) + ")";
                            return harness::make_problem_contract("ComplexAnalysis.Derivatives", req, harness::cjson(ux).dump(), "symbolic", 1e-7, 1e-7);
                        });
        } else if (kind == 1) {
            int k = 2 + (i % 3);
            Cplx c(0.2 * rng.uniform_int(-2, 2), 0.1 * rng.uniform_int(-2, 2));
            double x0 = 0.3 + 0.1 * group, y0 = -0.2 + 0.05 * group;
            auto f = [=](Cplx z) { return std::pow(z, k) + c * z * z; };
            add_alg_ext("ComplexAnalysis.Harmonic", "advanced",
                        "Real and imaginary parts of a holomorphic function satisfy Laplace's equation",
                        "f(z)=z^" + std::to_string(k) + "+c z^2", "u_xx+u_yy=0, v_xx+v_yy=0",
                        "GSL second derivatives of real/imag parts",
                        [=]() -> Outcome {
                            auto u = [&](double x, double y) { return f(Cplx(x, y)).real(); };
                            auto v = [&](double x, double y) { return f(Cplx(x, y)).imag(); };
                            std::function<double(double)> ux = [&](double x) { return u(x, y0); };
                            std::function<double(double)> uy = [&](double y) { return u(x0, y); };
                            std::function<double(double)> vx = [&](double x) { return v(x, y0); };
                            std::function<double(double)> vy = [&](double y) { return v(x0, y); };
                            double lap_u = deriv_higher(ux, x0, 2) + deriv_higher(uy, y0, 2);
                            double lap_v = deriv_higher(vx, x0, 2) + deriv_higher(vy, y0, 2);
                            double scale = 1.0 + std::pow(std::abs(x0) + std::abs(y0), k);
                            check_true(std::abs(lap_u) < 2e-2 * scale, "u not harmonic: " + fmt(lap_u));
                            check_true(std::abs(lap_v) < 2e-2 * scale, "v not harmonic: " + fmt(lap_v));
                            Cplx d = complex_deriv(f, Cplx(x0, y0));
                            Cplx exact = double(k) * std::pow(Cplx(x0, y0), k - 1) + 2.0 * c * Cplx(x0, y0);
                            check_true(std::abs(d - exact) < 1e-3 * (1.0 + std::abs(exact)),
                                       "holomorphic derivative mismatch");
                            return {"Laplace residual=" + fmt(lap_u), "GSL harmonic check"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string fstr = "z^" + std::to_string(k) + " + " +
                                               ext_clit(c, 17) + "*z^2";
                            auto req = harness::topic_problem("analysis.complex", {{"case", "harmonic"}, {"f", fstr},
                                 {"x0", x0}, {"y0", y0}});
                            double cr = c.real();
                            std::string uxx;
                            if (k == 2) {
                                uxx = harness::num_str(2.0 + 2.0 * cr, 17);
                            } else if (k == 3) {
                                uxx = "6*x + (" + harness::num_str(2.0 * cr, 17) + ")";
                            } else {
                                uxx = "12*x^2 - 12*y^2 + (" +
                                      harness::num_str(2.0 * cr, 17) + ")";
                            }
                            return harness::make_problem_contract("ComplexAnalysis.Harmonic", req, harness::cjson(uxx).dump(), "symbolic", 1e-7, 1e-7);
                        });
        } else if (kind == 2) {
            double mag = 0.5 + 0.35 * (group + 1);
            double arg = -2.5 + 0.4 * i;
            Cplx w = std::polar(mag, arg);
            int branch = (i % 3) - 1;
            add_alg_ext("ComplexAnalysis.Transcendental", "intermediate",
                        "Solve exp(z)=w on a specified logarithmic branch and verify inverse identities",
                        "|w|=" + fmt(mag) + ", arg(w)=" + fmt(arg) + ", branch k=" + std::to_string(branch),
                        "exp(z)=w, exp(log w)=w, sin^2+cos^2=1",
                        "std::complex log/exp/sin/cos",
                        [=]() -> Outcome {
                            Cplx z = std::log(w) + Cplx(0, 2.0 * M_PI * branch);
                            Cplx ew = std::exp(z);
                            check_true(std::abs(ew - w) < 1e-9 * (1.0 + std::abs(w)),
                                       "exp(log w + 2 pi i k) != w");
                            Cplx lz = std::log(std::exp(z));
                            check_true(std::abs(std::exp(lz) - w) < 1e-9 * (1.0 + std::abs(w)),
                                       "log branch inverse residual");
                            Cplx th = 0.3 * i - 0.7;
                            Cplx sinth = std::sin(th), costh = std::cos(th);
                            check_true(std::abs(sinth * sinth + costh * costh - Cplx(1, 0)) < 1e-10,
                                       "complex Pythagorean identity failed");
                            check_true(std::abs(std::sin(std::asin(w)) - w) < 1e-7 * (1.0 + std::abs(w)),
                                       "complex asin inverse residual");
                            return {"arg(z)=" + fmt(z.imag()), "complex transcendental branches"};
                        },
                        [=]() -> harness::ProblemContract {
                            Cplx z = std::log(w) + Cplx(0, 2.0 * M_PI * branch);
                            auto req = harness::topic_problem("analysis.complex", {{"case", "transcendental"}, {"z0", ext_cstr(z, 15)}});
                            harness::cjson exp = harness::cjson::object();
                            exp["sin(z0)"] = ext_cstr(std::sin(z), 15);
                            exp["cos(z0)"] = ext_cstr(std::cos(z), 15);
                            exp["sinh(z0)"] = ext_cstr(std::sinh(z), 15);
                            exp["cosh(z0)"] = ext_cstr(std::cosh(z), 15);
                            exp["ln(z0)"] = ext_cstr(std::log(z), 15);
                            return harness::make_problem_contract("ComplexAnalysis.Transcendental", req, exp.dump(), "named_values", 1e-5, 1e-5, false, true);
                        });
        } else if (kind == 3) {
            double R = 2.0;
            Cplx a(0.3 * (group % 3 - 1) + 0.2, 0.25 * (group % 2) + 0.1);
            Cplx c(1.0, -0.5);
            auto f = [=](Cplx z) { return z * z * z + c * z + Cplx(0.5, 0.25); };
            add_alg_ext("ComplexAnalysis.CauchyIntegral", "advanced",
                        "Cauchy integral formula via GSL quadrature on a circle",
                        "f(z)=z^3+c z+0.5+0.25i, a inside |z|=2",
                        "(1/2pi i) contour f(z)/(z-a) dz = f(a)",
                        "GSL qags + complex parametrization",
                        [=]() -> Outcome {
                            Cplx integral(contour_real(f, R, a.real(), a.imag()),
                                          contour_imag(f, R, a.real(), a.imag()));
                            Cplx expected = 2.0 * Cplx(0, 1) * M_PI * f(a);
                            check_true(std::abs(integral - expected) <= 1e-4 * (1.0 + std::abs(expected)),
                                       "Cauchy integral mismatch: " + fmt(std::abs(integral - expected)));
                            return {"error=" + fmt(std::abs(integral - expected)), "GSL Cauchy integral"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string fstr = "z^3 + " + ext_clit(c, 15) + "*z + " +
                                               ext_clit(Cplx(0.5, 0.25), 15);
                            auto req = harness::topic_problem("analysis.complex", {{"case", "cauchy_integral"}, {"f", fstr},
                                 {"z0", ext_cstr(a, 15)}, {"R", R}});
                            Cplx val = 2.0 * Cplx(0, 1) * M_PI * f(a);
                            harness::cjson exp = harness::cjson::object();
                            exp["2*pi*i*f(z0)"] = ext_cstr(val, 15);
                            return harness::make_problem_contract("ComplexAnalysis.CauchyIntegral", req, exp.dump(), "named_values", 2e-5, 2e-5, false, true);
                        });
        } else {
            double R = 2.0;
            Cplx a(0.25 + 0.2 * group, 0.35);
            add_alg_ext("ComplexAnalysis.Residue", "advanced",
                        "Residue theorem for z/(z^2-a^2) inside |z|=2 with two simple poles",
                        "a=(" + fmt(a.real()) + "," + fmt(a.imag()) + "), R=2",
                        "contour integral = 2 pi i * (res(a)+res(-a)) = 2 pi i",
                        "GSL qags contour quadrature + residue sum",
                        [=]() -> Outcome {
                            auto g = [=](Cplx z) { return z / (z * z - a * a); };
                            Cplx direct;
                            direct.real(integrate_gsl([&](double t) {
                                Cplx z(R * std::cos(t), R * std::sin(t));
                                Cplx dz(-R * std::sin(t), R * std::cos(t));
                                return (g(z) * dz).real();
                            }, 0.0, 2.0 * M_PI, 1e-9));
                            direct.imag(integrate_gsl([&](double t) {
                                Cplx z(R * std::cos(t), R * std::sin(t));
                                Cplx dz(-R * std::sin(t), R * std::cos(t));
                                return (g(z) * dz).imag();
                            }, 0.0, 2.0 * M_PI, 1e-9));
                            Cplx expected(0.0, 2.0 * M_PI);
                            check_true(std::abs(direct - expected) <= 1e-5 * (1.0 + 2.0 * M_PI),
                                       "residue integral mismatch: " + fmt(std::abs(direct - expected)));
                            return {"residue_sum=1", "GSL residue theorem contour"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string fstr = "z/((z - " + ext_clit(a, 15) +
                                               ")*(z + " + ext_clit(a, 15) + "))";
                            auto req = harness::topic_problem("analysis.complex", {{"case", "residue"}, {"f", fstr},
                                 {"z0", ext_cstr(a, 15)}, {"order", 1}, {"r", 0.1}});
                            harness::cjson exp = harness::cjson::object();
                            exp["Res(f, z0)"] = 0.5;
                            exp["contour residue"] = 0.5;
                            return harness::make_problem_contract("ComplexAnalysis.Residue", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        }
    });
}

// ---------------------------------------------------------------------------
// Multivariate (x,y,z) polynomial systems and elimination (30)
// ---------------------------------------------------------------------------
void register_alg_multivariate_systems() {
    harness::lazy_loop("algebra", 30, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-multivar-" + std::to_string(i));
        int kind = i % 3;
        if (kind == 0) {
            int x0 = rng.uniform_int(-4, 4), y0 = rng.uniform_int(-4, 4), z0 = rng.uniform_int(-4, 4);
            if (x0 == y0) y0 += 1;
            if (z0 == x0 || z0 == y0) z0 += 2;
            double s1 = x0 + y0 + z0;
            double s2 = x0 * y0 + x0 * z0 + y0 * z0;
            double s3 = x0 * y0 * z0;
            std::vector<double> cubic = {-s3, s2, -s1, 1.0};
            add_alg_ext("MultivariateSystems.Elimination", "advanced",
                        "Solve symmetric 3-variable system via cubic elimination",
                        "x+y+z=" + fmt(s1) + ", xy+xz+yz=" + fmt(s2) + ", xyz=" + fmt(s3),
                        "roots of t^3-s1 t^2+s2 t-s3 recover {x,y,z}",
                        "GSL cubic roots + Vieta verification",
                        [=]() -> Outcome {
                            auto roots = roots_gsl(cubic);
                            check_true(roots.size() == 3, "cubic root count");
                            std::vector<double> expected = {double(x0), double(y0), double(z0)};
                            std::vector<bool> used(3, false);
                            double sum = 0;
                            for (const auto& r : roots) {
                                check_true(std::abs(r.imag()) <= 1e-6 * (1.0 + std::abs(r)),
                                           "symmetric system root not real");
                                double rr = r.real();
                                sum += rr;
                                int best = -1;
                                double bd = 1e100;
                                for (int k = 0; k < 3; ++k) {
                                    if (used[k]) continue;
                                    double dd = std::abs(rr - expected[k]);
                                    if (dd < bd) { bd = dd; best = k; }
                                }
                                check_true(best >= 0 && bd <= 1e-5 * (1.0 + std::abs(rr)),
                                           "eliminated roots differ from constructed x,y,z");
                                used[best] = true;
                            }
                            check_true(std::abs(sum - s1) <= 1e-6 * (1.0 + std::abs(s1)),
                                       "sum of roots != s1");
                            double pair = 0.0, prod = 1.0;
                            for (size_t u = 0; u < roots.size(); ++u) {
                                prod *= roots[u].real();
                                for (size_t v = u + 1; v < roots.size(); ++v)
                                    pair += roots[u].real() * roots[v].real();
                            }
                            check_true(std::abs(pair - s2) <= 1e-5 * (1.0 + std::abs(s2)),
                                       "pair sum of roots != s2");
                            check_true(std::abs(prod - s3) <= 1e-5 * (1.0 + std::abs(s3)),
                                       "product of roots != s3");
                            return {"s1=" + fmt(s1) + ", roots=3", "GSL cubic elimination"};
                        },
                        [=]() -> harness::ProblemContract {
                            long long S1 = std::llround(s1), S2 = std::llround(s2),
                                      S3 = std::llround(s3);
                            std::string expr = "solve_system([x+y+z=" +
                                std::to_string(S1) + ", x*y+x*z+y*z=" +
                                std::to_string(S2) + ", x*y*z=" + std::to_string(S3) +
                                "], [x,y,z])";
                            harness::ProblemSpec req = harness::calc_problem(expr, "solve_system");
                            harness::cjson rows = harness::cjson::array();
                            int perm[3] = {0, 1, 2};
                            int vals[3] = {x0, y0, z0};
                            std::set<std::string> seen;
                            do {
                                std::string key = std::to_string(vals[perm[0]]) + "|" +
                                                  std::to_string(vals[perm[1]]) + "|" +
                                                  std::to_string(vals[perm[2]]);
                                if (!seen.insert(key).second) continue;
                                rows.push_back({{"x", vals[perm[0]]},
                                                {"y", vals[perm[1]]},
                                                {"z", vals[perm[2]]}});
                            } while (std::next_permutation(perm, perm + 3));
                            harness::cjson exp = {{"solutions", {{"__set__", rows}}}};
                            return harness::make_problem_contract("MultivariateSystems.Elimination", req, exp.dump(), "fields", 1e-6, 1e-6);
                        });
        } else if (kind == 1) {
            int x0 = rng.uniform_int(-3, 3);
            int y0 = 2 * x0 + 1;
            int z0 = x0 * x0 - 1;
            double a = x0 + y0 + z0;
            // Substitute y=2x+1, z=x^2-1 -> x + 2x+1 + x^2-1 = a -> x^2+3x-a=0.
            std::vector<double> quad = {-a, 3.0, 1.0};
            add_alg_ext("MultivariateSystems.Triangular", "advanced",
                        "Solve 3-variable triangular polynomial system by substitution",
                        "x+y+z=" + fmt(a) + ", y-2x=1, z-x^2=-1",
                        "eliminated quadratic x^2+3x-a=0, recovered triples satisfy all three equations",
                        "GSL quadratic + substitution residuals",
                        [=]() -> Outcome {
                            auto roots = roots_gsl(quad);
                            check_true(roots.size() == 2, "quadratic root count");
                            bool matched = false;
                            for (const auto& r : roots) {
                                check_true(std::abs(r.imag()) <= 1e-7, "eliminated root not real");
                                double x = r.real(), y = 2.0 * x + 1.0, z = x * x - 1.0;
                                check_true(std::abs(x + y + z - a) <= 1e-6 * (1.0 + std::abs(a)),
                                           "full system residual");
                                check_true(std::abs(y - 2.0 * x - 1.0) <= 1e-8, "linear equation residual");
                                check_true(std::abs(z - (x * x - 1.0)) <= 1e-8, "quadratic constraint residual");
                                if (std::abs(x - x0) < 1e-6 && std::abs(y - y0) < 1e-6 &&
                                    std::abs(z - z0) < 1e-6) matched = true;
                            }
                            check_true(matched, "constructed solution not among eliminated triples");
                            return {"solutions=2, a=" + fmt(a), "GSL substitution elimination"};
                        },
                        [=]() -> harness::ProblemContract {
                            long long A = std::llround(a);
                            std::string expr = "solve_system([x+y+z=" +
                                std::to_string(A) + ", y-2*x=1, z-x^2=-1], [x,y,z])";
                            harness::ProblemSpec req = harness::calc_problem(expr, "solve_system");
                            long long other = -3 - x0;
                            harness::cjson rows = harness::cjson::array();
                            for (long long xv : {static_cast<long long>(x0), other}) {
                                rows.push_back({{"x", xv},
                                                {"y", 2 * xv + 1},
                                                {"z", xv * xv - 1}});
                            }
                            harness::cjson exp = {{"solutions", {{"__set__", rows}}}};
                            return harness::make_problem_contract("MultivariateSystems.Triangular", req, exp.dump(), "fields", 1e-6, 1e-6);
                        });
        } else {
            Cplx r1(0.4 * rng.uniform_int(-2, 2), 0.3 * rng.uniform_int(-2, 2));
            Cplx r2(0.5 * rng.uniform_int(-2, 2), 0.2 * rng.uniform_int(-2, 2));
            Cplx r3(0.3 * rng.uniform_int(-2, 2), -0.4 * rng.uniform_int(-2, 2));
            if (std::abs(r1 - r3) < 0.1) r3 += Cplx(1.2, 0.4);
            std::vector<Cplx> fr = {r1, r2}, gr = {r1, r3};
            Cplx lead_f(1.0, 0.5), lead_g(2.0, -0.25);
            auto f = cpoly_from_roots(fr, lead_f);
            auto g = cpoly_from_roots(gr, lead_g);
            add_alg_ext("MultivariateSystems.Resultant", "advanced",
                        "Compute resultant via Sylvester determinant and relate to common root",
                        "quadratic complex f=(x-r1)(x-r2), g=(x-r1)(x-r3)",
                        "Res(f,g)=0, Sylvester determinant matches product formula",
                        "Eigen determinant of Sylvester matrix + companion roots",
                        [=]() -> Outcome {
                            // Sylvester matrix (ascending coefficients), size 4.
                            int m = 2, n = 2;
                            CMat S = CMat::Zero(m + n, m + n);
                            // Use descending coefficients for rows.
                            std::vector<Cplx> fd(f.rbegin(), f.rend());
                            std::vector<Cplx> gd(g.rbegin(), g.rend());
                            for (int row = 0; row < n; ++row)
                                for (int k = 0; k <= m; ++k) S(row, row + k) = fd[k];
                            for (int row = 0; row < m; ++row)
                                for (int k = 0; k <= n; ++k) S(n + row, row + k) = gd[k];
                            Cplx res_syl = S.determinant();
                            Cplx product = std::pow(lead_f, n) * std::pow(lead_g, m);
                            for (int k = 0; k < m; ++k)
                                product *= poly_eval_complex(g, fr[k]);
                            check_true(std::abs(res_syl - product) <= 1e-7 * (1.0 + std::abs(product)),
                                       "Sylvester resultant != product formula");
                            check_true(std::abs(res_syl) < 1e-8, "shared root should give zero resultant");
                            auto roots = roots_eigen_complex(f);
                            check_poly_roots_complex(f, roots, 1e-7, "f root residual");
                            bool found_r1 = false;
                            for (const auto& r : roots)
                                if (std::abs(r - r1) < 1e-6) found_r1 = true;
                            check_true(found_r1, "common root missing from f");
                            return {"|Res|=" + fmt(std::abs(res_syl)), "Eigen Sylvester resultant"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string pstr = ext_factor_poly_expr(fr, lead_f, 15);
                            std::string qstr = ext_factor_poly_expr(gr, lead_g, 15);
                            auto req = harness::topic_problem("geom.resultant_elim", {{"case", "resultant"}, {"p", pstr}, {"q", qstr},
                                 {"var", "x"}});
                            harness::cjson exp = {
                                {"resultant", 0}, {"degree_p", 2}, {"degree_q", 2}};
                            return harness::make_problem_contract("MultivariateSystems.Resultant", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        }
    });
}

// ---------------------------------------------------------------------------
// GMP exact number theory (25)
// ---------------------------------------------------------------------------
void register_alg_gmp_number_theory() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-gmp-" + std::to_string(i));
        int kind = i % 5;
        if (kind == 0) {
            long a1 = rng.uniform_int(1000, 9000), b1 = rng.uniform_int(1000, 9000);
            mpz_class a = (mpz_class(a1) * a1 + 7) * (mpz_class(b1) + 11);
            mpz_class b = (mpz_class(b1) * b1 + 3) * (mpz_class(a1) + 5);
            add_alg_ext("NumberTheory.GMP", "intermediate",
                        "Big-integer gcd/lcm identity gcd(a,b)*lcm(a,b)=a*b",
                        "a,b products of ~10^8 factors", "gcd*lcm==a*b and divisibility",
                        "GMP mpz_gcd/mpz_lcm",
                        [=]() -> Outcome {
                            mpz_class g, l;
                            mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
                            mpz_lcm(l.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
                            check_true(g * l == a * b, "gcd*lcm != a*b");
                            check_true(a % g == 0 && b % g == 0, "gcd does not divide");
                            check_true(g > 0, "gcd not positive");
                            check_true(l % a == 0 && l % b == 0, "lcm not common multiple");
                            return {"gcd_digits=" + std::to_string(g.get_str().size()), "GMP gcd/lcm"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class g;
                            mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
                            auto req = harness::topic_problem("discrete.gcd", {{"a", a.get_str()}, {"b", b.get_str()}});
                            harness::cjson exp = {{"gcd", g.get_si()}};
                            return harness::make_problem_contract("NumberTheory.GMP", req, exp.dump(), "fields");
                        });
        } else if (kind == 1) {
            unsigned long m = 8UL + static_cast<unsigned long>(rng.uniform_int(0, 35));
            unsigned long n = 8UL + static_cast<unsigned long>(rng.uniform_int(0, 35));
            add_alg_ext("NumberTheory.GMP", "advanced",
                        "Fibonacci gcd identity gcd(F_m,F_n)=F_gcd(m,n) and Cassini identity",
                        "m=" + std::to_string(m) + ", n=" + std::to_string(n),
                        "GCD of Fibonacci numbers equals Fibonacci of GCD; F_{n+1}F_{n-1}-F_n^2=(-1)^n",
                        "GMP mpz_fib_ui + mpz_gcd",
                        [=]() -> Outcome {
                            mpz_class Fm, Fn, Fg, Fn1, Fn_1, lhs;
                            mpz_fib_ui(Fm.get_mpz_t(), m);
                            mpz_fib_ui(Fn.get_mpz_t(), n);
                            unsigned long g = std::gcd(m, n);
                            mpz_fib_ui(Fg.get_mpz_t(), g);
                            mpz_class got;
                            mpz_gcd(got.get_mpz_t(), Fm.get_mpz_t(), Fn.get_mpz_t());
                            check_true(got == Fg, "Fibonacci gcd identity failed");
                            mpz_fib_ui(Fn1.get_mpz_t(), n + 1);
                            mpz_fib_ui(Fn_1.get_mpz_t(), n - 1);
                            mpz_class Fn2;
                            mpz_fib_ui(Fn2.get_mpz_t(), n);
                            lhs = Fn1 * Fn_1 - Fn2 * Fn2;
                            mpz_class sign = (n % 2 == 0) ? mpz_class(1) : mpz_class(-1);
                            check_true(lhs == sign, "Cassini identity failed");
                            return {"F_gcd digits=" + std::to_string(Fg.get_str().size()), "GMP Fibonacci identities"};
                        },
                        [=]() -> harness::ProblemContract {
                            unsigned long gg = std::gcd(m, n);
                            mpz_class Fg;
                            mpz_fib_ui(Fg.get_mpz_t(), gg);
                            long csign = (n % 2 == 0) ? 1 : -1;
                            auto req = harness::topic_problem("discrete.recurrence", {{"task", "fibonacci_identities"}, {"m", m}, {"n", n}});
                            harness::cjson exp = {{"gcd_fib", Fg.get_si()}, {"cassini", csign}};
                            return harness::make_problem_contract("NumberTheory.GMP", req, exp.dump(), "fields");
                        });
        } else if (kind == 2) {
            const unsigned long primes[5] = {1009, 1013, 1019, 1021, 1031};
            unsigned long p = primes[i % 5];
            unsigned long a = 10UL + static_cast<unsigned long>(rng.uniform_int(0, 500));
            add_alg_ext("NumberTheory.Modular", "intermediate",
                        "Fermat little theorem and modular inverse in a prime field",
                        "p=" + std::to_string(p) + ", a=" + std::to_string(a),
                        "a^(p-1) mod p = 1, a*inv(a) mod p = 1, a^p mod p = a",
                        "GMP mpz_powm + mpz_invert",
                        [=]() -> Outcome {
                            mpz_class A(a), P(p), r, inv;
                            mpz_powm_ui(r.get_mpz_t(), A.get_mpz_t(), p - 1, P.get_mpz_t());
                            check_true(r == 1, "Fermat little theorem failed");
                            int ok = mpz_invert(inv.get_mpz_t(), A.get_mpz_t(), P.get_mpz_t());
                            check_true(ok != 0, "modular inverse does not exist");
                            mpz_class prod = (A * inv) % P;
                            check_true(prod == 1, "a * inv(a) != 1 mod p");
                            mpz_class ap;
                            mpz_powm_ui(ap.get_mpz_t(), A.get_mpz_t(), p, P.get_mpz_t());
                            check_true(ap == A % P, "a^p != a mod p");
                            return {"p=" + std::to_string(p), "GMP prime field"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class A(a), P(p), inv;
                            mpz_invert(inv.get_mpz_t(), A.get_mpz_t(), P.get_mpz_t());
                            auto req = harness::topic_problem("discrete.modinv", {{"a", a}, {"m", p}});
                            harness::cjson exp = {{"inverse", inv.get_si()}};
                            return harness::make_problem_contract("NumberTheory.Modular", req, exp.dump(), "fields");
                        });
        } else if (kind == 3) {
            unsigned long n = 10UL + static_cast<unsigned long>(rng.uniform_int(0, 30));
            unsigned long k = 2UL + static_cast<unsigned long>(rng.uniform_int(0, 8));
            add_alg_ext("NumberTheory.Combinatorics", "easy",
                        "Binomial coefficient Pascal identity with GMP exact integers",
                        "n=" + std::to_string(n) + ", k=" + std::to_string(k),
                        "C(n,k)+C(n,k+1)=C(n+1,k+1), C(n,k)=C(n,n-k)",
                        "GMP mpz_bin_uiui",
                        [=]() -> Outcome {
                            mpz_class a, b, c, sym;
                            mpz_bin_uiui(a.get_mpz_t(), n, k);
                            mpz_bin_uiui(b.get_mpz_t(), n, k + 1);
                            mpz_bin_uiui(c.get_mpz_t(), n + 1, k + 1);
                            check_true(a + b == c, "Pascal identity failed");
                            mpz_bin_uiui(sym.get_mpz_t(), n, n - k);
                            check_true(a == sym, "binomial symmetry failed");
                            mpz_class fac, fact_nk, fact_k;
                            mpz_fac_ui(fac.get_mpz_t(), n);
                            mpz_fac_ui(fact_nk.get_mpz_t(), n - k);
                            mpz_fac_ui(fact_k.get_mpz_t(), k);
                            check_true(fact_nk * fact_k * a == fac, "factorial formula failed");
                            return {"C(" + std::to_string(n) + "," + std::to_string(k) + ") digits=" +
                                    std::to_string(a.get_str().size()), "GMP binomial"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class comb;
                            mpz_bin_uiui(comb.get_mpz_t(), n, k);
                            auto req = harness::topic_problem("discrete.combinations", {{"n", n}, {"k", k}});
                            harness::cjson exp = {{"binomial", comb.get_si()}};
                            return harness::make_problem_contract("NumberTheory.Combinatorics", req, exp.dump(), "fields");
                        });
        } else {
            mpz_class n = mpz_class(1000000) + 37 * i + 1;
            add_alg_ext("NumberTheory.GMP", "easy",
                        "Integer square root remainder identity and primality testing",
                        "n~10^6, composite n^2 and prime candidates",
                        "n=q^2+r, 0<=r<=2q; mpz_probab_prime_p detects primes/composites",
                        "GMP mpz_sqrtrem + mpz_probab_prime_p + mpz_nextprime",
                        [=]() -> Outcome {
                            mpz_class sq = n * n + 12345, q, r;
                            mpz_sqrtrem(q.get_mpz_t(), r.get_mpz_t(), sq.get_mpz_t());
                            check_true(q * q + r == sq, "sqrtrem reconstruction failed");
                            check_true(r >= 0 && r <= 2 * q, "sqrtrem remainder bounds failed");
                            mpz_class prime = (sq * 0) + 1000003 + 2 * i;
                            mpz_class np;
                            mpz_nextprime(np.get_mpz_t(), prime.get_mpz_t());
                            int isp = mpz_probab_prime_p(np.get_mpz_t(), 25);
                            check_true(isp > 0, "nextprime is not prime");
                            mpz_class comp = np * np;
                            int isc = mpz_probab_prime_p(comp.get_mpz_t(), 25);
                            check_true(isc == 0, "composite classified as prime");
                            mpz_class diff = np - prime;
                            check_true(diff >= 0, "nextprime is below input");
                            return {"prime=" + np.get_str(), "GMP primality/sqrtrem"};
                        },
                        [=]() -> harness::ProblemContract {
                            long long nv = n.get_si();
                            bool isp = ext_is_prime_ll(nv);
                            auto req = harness::topic_problem("discrete.isprime", {{"n", nv}});
                            harness::cjson exp = {{"is_prime", isp}};
                            return harness::make_problem_contract("NumberTheory.GMP", req, exp.dump(), "fields");
                        });
        }
    });
}

// ---------------------------------------------------------------------------
// Inequalities and constrained optimization (25)
// ---------------------------------------------------------------------------
void register_alg_inequalities_optimization() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-ineq-" + std::to_string(i));
        int kind = i % 5;
        if (kind == 0) {
            double x = 0.2 + std::abs(rng.uniform_real(-3, 3));
            double y = 0.2 + std::abs(rng.uniform_real(-3, 3));
            double z = 0.2 + std::abs(rng.uniform_real(-3, 3));
            Eigen::Vector3d u(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
            Eigen::Vector3d v(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
            add_alg_ext("Inequalities.Classical", "intermediate",
                        "3-variable AM-GM and 3D Cauchy-Schwarz inequalities",
                        "positive x,y,z and 3-vectors u,v", "(x+y+z)/3 >= (xyz)^(1/3), |u.v|<=||u||||v||",
                        "direct arithmetic bounds with long double",
                        [=]() -> Outcome {
                            double am = (x + y + z) / 3.0;
                            double gm = std::cbrt(x * y * z);
                            check_true(am + 1e-12 >= gm, "AM-GM failed");
                            check_true(x + y + z >= 3.0 * std::cbrt(x * y * z) - 1e-10, "AM-GM sum form failed");
                            double dot = u.dot(v);
                            check_true(std::abs(dot) <= u.norm() * v.norm() + 1e-10, "Cauchy-Schwarz failed");
                            check_true((u + v).norm() <= u.norm() + v.norm() + 1e-10, "triangle inequality failed");
                            check_true(u.squaredNorm() >= 0, "norm squared negative");
                            return {"AM=" + fmt(am) + ", GM=" + fmt(gm), "classical inequalities"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string vals = harness::num_str(x, 17) + "," +
                                harness::num_str(y, 17) + "," + harness::num_str(z, 17);
                            auto req = harness::topic_problem("ineq.verify", {{"kind", "am_gm"}, {"values", vals}});
                            harness::cjson exp = {
                                {"AM", (x + y + z) / 3.0},
                                {"GM", std::cbrt(x * y * z)}};
                            return harness::make_problem_contract("Inequalities.Classical", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        } else if (kind == 1) {
            Mat A = random_int_mat(rng, 3, 3, -2, 2);
            Mat S = A + A.transpose();
            Eigen::SelfAdjointEigenSolver<Mat> es(S);
            Eigen::Vector3d v = Eigen::Vector3d::Random();
            v.normalize();
            add_alg_ext("Optimization.Rayleigh", "advanced",
                        "Optimize quadratic form x^T S x on the 3D unit sphere",
                        "3x3 symmetric S", "min eigenvalue <= Rayleigh <= max eigenvalue",
                        "Eigen SelfAdjointEigenSolver<Mat>",
                        [=]() -> Outcome {
                            check_true(es.info() == Eigen::Success, "eigensolver failed");
                            double q = v.dot(S * v);
                            double lmin = es.eigenvalues().minCoeff();
                            double lmax = es.eigenvalues().maxCoeff();
                            check_true(q >= lmin - 1e-9 && q <= lmax + 1e-9,
                                       "Rayleigh quotient outside spectral interval");
                            Eigen::Vector3d vmin = es.eigenvectors().col(0).normalized();
                            Eigen::Vector3d vmax = es.eigenvectors().col(2).normalized();
                            double qmin = vmin.dot(S * vmin);
                            double qmax = vmax.dot(S * vmax);
                            check_close(qmin, lmin, 1e-7 * (1.0 + std::abs(lmin)), "minimum eigenvector value");
                            check_close(qmax, lmax, 1e-7 * (1.0 + std::abs(lmax)), "maximum eigenvector value");
                            check_true(es.eigenvalues()(0) <= es.eigenvalues()(1) + 1e-9 &&
                                       es.eigenvalues()(1) <= es.eigenvalues()(2) + 1e-9,
                                       "eigenvalues not sorted");
                            return {"lmin=" + fmt(lmin) + ", lmax=" + fmt(lmax), "Eigen sphere optimization"};
                        },
                        [=]() -> harness::ProblemContract {
                            auto req = harness::topic_problem("opt.rayleigh", {{"matrix", harness::mat_csv(S, 15)},
                                 {"v", harness::vec_csv(v, 15)}});
                            double rq = v.dot(S * v);
                            harness::cjson exp = {
                                {"lambda_min", es.eigenvalues()(0)},
                                {"lambda_max", es.eigenvalues()(2)},
                                {"R(A, v)", rq}};
                            return harness::make_problem_contract("Optimization.Rayleigh", req, exp.dump(), "named_values", 1e-5, 1e-5, false, true);
                        });
        } else if (kind == 2) {
            Mat M = random_int_mat(rng, 3, 3, -2, 2);
            Mat A = M.transpose() * M + Mat::Identity(3, 3) * 2.0;
            Eigen::Vector3d b(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            Eigen::Vector3d c(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            if (c.norm() < 0.5) c = Eigen::Vector3d(1, 1, 0);
            double d = rng.uniform_int(-2, 2);
            std::vector<Eigen::Vector3d> deltas;
            for (int t = 0; t < 3; ++t) {
                Eigen::Vector3d delta(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2),
                                      rng.uniform_int(-2, 2));
                delta -= (c.dot(delta) / c.squaredNorm()) * c;
                deltas.push_back(delta);
            }
            add_alg_ext("Optimization.KKT", "advanced",
                        "Minimize a strictly convex quadratic in 3 variables subject to c^T x = d",
                        "SPD A, vectors b,c, scalar d", "KKT residual A x - b + lambda c = 0, c^T x = d",
                        "Eigen KKT linear solve + feasible perturbation comparison",
                        [=]() -> Outcome {
                            Mat K = Mat::Zero(4, 4);
                            K.topLeftCorner(3, 3) = A;
                            K.topRightCorner(3, 1) = c;
                            K.bottomLeftCorner(1, 3) = c.transpose();
                            Eigen::Vector4d rhs;
                            rhs << b, d;
                            Eigen::Vector4d sol = K.fullPivLu().solve(rhs);
                            Eigen::Vector3d x = sol.head<3>();
                            double lam = sol(3);
                            check_true((A * x - b + lam * c).norm() <= 1e-7 * (1.0 + b.norm()),
                                       "KKT stationarity residual");
                            check_true(std::abs(c.dot(x) - d) <= 1e-7 * (1.0 + std::abs(d)),
                                       "constraint residual");
                            auto obj = [&](const Eigen::Vector3d& y) {
                                return 0.5 * y.dot(A * y) - b.dot(y);
                            };
                            double f0 = obj(x);
                            for (int trial = 0; trial < 3; ++trial) {
                                Eigen::Vector3d delta = deltas[trial];
                                check_true(std::abs(c.dot(delta)) <= 1e-9, "perturbation not tangent");
                                double f1 = obj(x + 0.1 * delta);
                                check_true(f1 >= f0 - 1e-8 * (1.0 + std::abs(f0)),
                                           "feasible perturbation decreased objective");
                            }
                            return {"lambda=" + fmt(lam), "Eigen KKT optimization"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string row = harness::num_str(c(0), 15) + ", " +
                                harness::num_str(c(1), 15) + ", " +
                                harness::num_str(c(2), 15);
                            auto req = harness::topic_problem("opt.kkt_qp", {{"matrix_q", harness::mat_csv(A, 15)},
                                 {"c", harness::vec_csv(-b, 15)},
                                 {"matrix_a", row},
                                 {"rhs", harness::num_str(d, 15)}});
                            Mat K = Mat::Zero(4, 4);
                            K.topLeftCorner(3, 3) = A;
                            K.topRightCorner(3, 1) = c;
                            K.bottomLeftCorner(1, 3) = c.transpose();
                            Eigen::Vector4d rhs;
                            rhs << b, d;
                            Eigen::Vector4d sol = K.fullPivLu().solve(rhs);
                            Eigen::Vector3d x = sol.head<3>();
                            double lam2 = sol(3);
                            double fval = 0.5 * x.dot(A * x) - b.dot(x);
                            harness::cjson exp = {
                                {"x*", harness::mat_json(x)},
                                {"lambda*", harness::cjson::array(
                                    {harness::cjson::array({lam2})})},
                                {"f*", fval}};
                            return harness::make_problem_contract("Optimization.KKT", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        } else if (kind == 3) {
            double a = 0.5 + std::abs(rng.uniform_real(-2, 2));
            double b = 0.5 + std::abs(rng.uniform_real(-2, 2));
            double c = 0.5 + std::abs(rng.uniform_real(-2, 2));
            add_alg_ext("Inequalities.Classical", "easy",
                        "Quadratic and p-norm inequalities in 3 variables",
                        "positive a,b,c", "a^2+b^2+c^2 >= ab+bc+ca and (sum a)^2 <= 3 sum a^2",
                        "direct algebraic verification",
                        [=]() -> Outcome {
                            check_true(a * a + b * b + c * c >= a * b + b * c + c * a - 1e-10,
                                       "quadratic inequality failed");
                            check_true((a + b + c) * (a + b + c) <= 3.0 * (a * a + b * b + c * c) + 1e-10,
                                       "Cauchy 3-square inequality failed");
                            check_true((a + b) * (a + b) >= 4.0 * a * b - 1e-10, "AM-GM two-variable failed");
                            check_true(1.0 / a + 1.0 / b + 1.0 / c >= 9.0 / (a + b + c) - 1e-10,
                                       "harmonic-arithmetic inequality failed");
                            return {"sum=" + fmt(a + b + c), "3-variable inequalities"};
                        },
                        [=]() -> harness::ProblemContract {
                            double ar = std::round(a * 1e8) / 1e8;
                            double br = std::round(b * 1e8) / 1e8;
                            double cr = std::round(c * 1e8) / 1e8;
                            std::string as = harness::num_str(ar, 12);
                            std::string bs = harness::num_str(br, 12);
                            std::string cs = harness::num_str(cr, 12);
                            std::string expr = "(" + as + "*x - " + bs + "*y)^2 + (" +
                                bs + "*y - " + cs + "*z)^2 + (" + cs +
                                "*z - " + as + "*x)^2";
                            auto req = harness::topic_problem("ineq.verify", {{"kind", "sos"}, {"expr", expr}});
                            std::string poly =
                                harness::num_str(2.0 * ar * ar, 15) + "*x^2 + " +
                                harness::num_str(2.0 * br * br, 15) + "*y^2 + " +
                                harness::num_str(2.0 * cr * cr, 15) + "*z^2 - " +
                                harness::num_str(2.0 * ar * br, 15) + "*x*y - " +
                                harness::num_str(2.0 * br * cr, 15) + "*y*z - " +
                                harness::num_str(2.0 * ar * cr, 15) + "*z*x";
                            return harness::make_problem_contract("Inequalities.Classical", req, harness::cjson(poly).dump(), "symbolic", 1e-6, 1e-6);
                        });
        } else {
            Mat M = random_int_mat(rng, 2, 2, -2, 2);
            Mat A = M.transpose() * M + Mat::Identity(2, 2) * 1.5;
            Eigen::Vector2d b(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            std::vector<Eigen::Vector2d> pert;
            for (int t = 0; t < 4; ++t) {
                Eigen::Vector2d d(rng.uniform_real(-1, 1), rng.uniform_real(-1, 1));
                if (d.norm() < 0.1) d = Eigen::Vector2d(0.5, -0.25);
                pert.push_back(d);
            }
            add_alg_ext("Optimization.Convex2D", "intermediate",
                        "Minimize a 2D strictly convex quadratic and verify positive-definite Hessian",
                        "2x2 SPD A, linear term b", "gradient A x - b = 0, Hessian eigenvalues > 0, sampled points higher",
                        "Eigen LDLT/FullPivLU + SelfAdjointEigenSolver",
                        [=]() -> Outcome {
                            Eigen::Vector2d x = A.fullPivLu().solve(b);
                            check_true((A * x - b).norm() <= 1e-9 * (1.0 + b.norm()),
                                       "convex quadratic gradient residual");
                            Eigen::SelfAdjointEigenSolver<Mat> es(A);
                            check_true(es.info() == Eigen::Success, "Hessian eig failed");
                            check_true(es.eigenvalues().minCoeff() > 0, "Hessian not positive definite");
                            auto obj = [&](const Eigen::Vector2d& y) {
                                return 0.5 * y.dot(A * y) - b.dot(y);
                            };
                            double f0 = obj(x);
                            for (int trial = 0; trial < 4; ++trial) {
                                Eigen::Vector2d d = pert[trial];
                                check_true(obj(x + 0.2 * d) >= f0 - 1e-9,
                                           "sampled point lower than convex minimizer");
                            }
                            return {"f_min=" + fmt(f0), "Eigen 2D convex optimization"};
                        },
                        [=]() -> harness::ProblemContract {
                            auto req = harness::topic_problem("opt.convex_2d", {{"matrix_q", harness::mat_csv(A, 15)},
                                 {"c", harness::vec_csv(-b, 15)}});
                            Eigen::Vector2d x = A.fullPivLu().solve(b);
                            double fval = 0.5 * x.dot(A * x) - b.dot(x);
                            harness::cjson exp = {
                                {"x*", harness::mat_json(x)},
                                {"f*", fval}};
                            return harness::make_problem_contract("Optimization.Convex2D", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        }
    });
}

// ---------------------------------------------------------------------------
// Sequences, series and combinatorics (25)
// ---------------------------------------------------------------------------
void register_alg_sequences_combinatorics() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-seq-" + std::to_string(i));
        int kind = i % 5;
        if (kind == 0) {
            unsigned long n = 10UL + static_cast<unsigned long>(rng.uniform_int(0, 35));
            add_alg_ext("Sequences.FibonacciPell", "easy",
                        "Fibonacci recurrence and Pell norm identity with exact integers",
                        "index n=" + std::to_string(n), "F_{n+2}=F_{n+1}+F_n; (1+sqrt2)^n norm (-1)^n",
                        "GMP mpz_fib_ui + exact recurrence",
                        [=]() -> Outcome {
                            mpz_class f0, f1, f2;
                            mpz_fib_ui(f0.get_mpz_t(), n);
                            mpz_fib_ui(f1.get_mpz_t(), n + 1);
                            mpz_fib_ui(f2.get_mpz_t(), n + 2);
                            check_true(f0 + f1 == f2, "Fibonacci recurrence failed");
                            mpz_class a = 1, b = 0;
                            for (unsigned long k = 0; k < n; ++k) {
                                mpz_class na = a + 2 * b;
                                mpz_class nb = a + b;
                                a = na;
                                b = nb;
                            }
                            check_true(a * a - 2 * b * b == ((n % 2 == 0) ? mpz_class(1) : mpz_class(-1)),
                                       "Pell norm identity failed");
                            return {"F_n digits=" + std::to_string(f0.get_str().size()), "GMP sequences"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class Fn;
                            mpz_fib_ui(Fn.get_mpz_t(), n);
                            auto req = harness::topic_problem("discrete.recurrence", {{"coeffs", "1,1"}, {"initials", "0,1"},
                                 {"index", n}});
                            harness::cjson exp = {{"value", Fn.get_si()}};
                            return harness::make_problem_contract("Sequences.FibonacciPell", req, exp.dump(), "fields");
                        });
        } else if (kind == 1) {
            unsigned long m = 5UL + static_cast<unsigned long>(rng.uniform_int(0, 8));
            unsigned long n = 5UL + static_cast<unsigned long>(rng.uniform_int(0, 8));
            unsigned long k = static_cast<unsigned long>(rng.uniform_int(0, 5));
            add_alg_ext("Combinatorics.Binomial", "intermediate",
                        "Vandermonde convolution and Pascal identities",
                        "m=" + std::to_string(m) + ", n=" + std::to_string(n) + ", k=" + std::to_string(k),
                        "sum_j C(m,j)C(n,k-j)=C(m+n,k)",
                        "GMP mpz_bin_uiui exact sums",
                        [=]() -> Outcome {
                            mpz_class sum = 0, rhs;
                            for (long j = 0; j <= (long)k; ++j) {
                                if ((unsigned long)j > m || k - (unsigned long)j > n) continue;
                                mpz_class a, b;
                                mpz_bin_uiui(a.get_mpz_t(), m, (unsigned long)j);
                                mpz_bin_uiui(b.get_mpz_t(), n, k - (unsigned long)j);
                                sum += a * b;
                            }
                            mpz_bin_uiui(rhs.get_mpz_t(), m + n, k);
                            check_true(sum == rhs, "Vandermonde convolution failed");
                            return {"C(m+n,k) digits=" + std::to_string(rhs.get_str().size()), "GMP Vandermonde"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class comb;
                            mpz_bin_uiui(comb.get_mpz_t(), m + n, k);
                            auto req = harness::topic_problem("discrete.combinations", {{"n", m + n}, {"k", k}});
                            harness::cjson exp = {{"binomial", comb.get_si()}};
                            return harness::make_problem_contract("Combinatorics.Binomial", req, exp.dump(), "fields");
                        });
        } else if (kind == 2) {
            unsigned long n = 3UL + static_cast<unsigned long>(rng.uniform_int(0, 9));
            add_alg_ext("Sequences.Catalan", "intermediate",
                        "Catalan numbers satisfy the exact binomial formula and recurrence",
                        "n=" + std::to_string(n), "C_n=binom(2n,n)/(n+1), C_{n+1}=C_n*2(2n+1)/(n+2)",
                        "GMP mpz_bin_uiui exact division",
                        [=]() -> Outcome {
                            mpz_class bin, cn, bin2, cn2;
                            mpz_bin_uiui(bin.get_mpz_t(), 2 * n, n);
                            mpz_class den(n + 1);
                            check_true(bin % den == 0, "Catalan binomial not divisible");
                            cn = bin / den;
                            mpz_bin_uiui(bin2.get_mpz_t(), 2 * (n + 1), n + 1);
                            mpz_class den2(n + 2);
                            check_true(bin2 % den2 == 0, "Catalan second binomial not divisible");
                            cn2 = bin2 / den2;
                            mpz_class rec = cn * 2 * mpz_class(2 * n + 1) / mpz_class(n + 2);
                            check_true(cn2 == rec, "Catalan recurrence mismatch");
                            mpz_class sum = 0;
                            for (unsigned long j = 0; j <= n; ++j) {
                                mpz_class b1, b2;
                                mpz_bin_uiui(b1.get_mpz_t(), n, j);
                                mpz_bin_uiui(b2.get_mpz_t(), n, j);
                                sum += b1 * b2;
                            }
                            check_true(sum == bin && sum / mpz_class(n + 1) == cn,
                                       "Catalan ballot sum mismatch");
                            return {"C_" + std::to_string(n) + "=" + cn.get_str().substr(0, 12), "GMP Catalan"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class bin, cn;
                            mpz_bin_uiui(bin.get_mpz_t(), 2 * n, n);
                            cn = bin / mpz_class(n + 1);
                            auto req = harness::topic_problem("discrete.catalan", {{"n", n}});
                            harness::cjson exp = {{"catalan", cn.get_si()}};
                            return harness::make_problem_contract("Sequences.Catalan", req, exp.dump(), "fields");
                        });
        } else if (kind == 3) {
            int n = 4 + rng.uniform_int(0, 5);
            int x = 2 + rng.uniform_int(0, 3);
            add_alg_ext("Combinatorics.Stirling", "advanced",
                        "Stirling numbers of the second kind and falling/rising factorial identity",
                        "n=" + std::to_string(n) + ", x=" + std::to_string(x),
                        "sum_k S(n,k) x(x+1)...(x+k-1) = x^n",
                        "exact recurrence with GMP integers",
                        [=]() -> Outcome {
                            std::vector<mpz_class> S(n + 1);
                            S[0] = 1;
                            for (int row = 1; row <= n; ++row) {
                                std::vector<mpz_class> T(n + 1);
                                for (int k = 1; k <= row; ++k)
                                    T[k] = mpz_class(k) * S[k] + S[k - 1];
                                S = T;
                            }
                            check_true(S[0] == 0 && S[n] == 1, "Stirling endpoint values failed");
                            mpz_class sum = 0, falling = 1;
                            for (int k = 0; k <= n; ++k) {
                                if (k > 0) falling *= mpz_class(x - (k - 1));
                                sum += S[k] * falling;
                            }
                            mpz_class xn = 1;
                            for (int k = 0; k < n; ++k) xn *= x;
                            check_true(sum == xn, "Stirling rising factorial identity failed");
                            mpz_class bell = 0;
                            for (int k = 0; k <= n; ++k) bell += S[k];
                            check_true(bell > 0, "Bell number not positive");
                            return {"Bell(" + std::to_string(n) + ")=" + bell.get_str(), "Stirling identities"};
                        },
                        [=]() -> harness::ProblemContract {
                            long long sn = ext_stirling2(n, x);
                            auto req = harness::topic_problem("discrete.stirling", {{"n", n}, {"k", x}});
                            harness::cjson exp = {{"stirling", sn}};
                            return harness::make_problem_contract("Combinatorics.Stirling", req, exp.dump(), "fields");
                        });
        } else {
            int n = 5 + rng.uniform_int(0, 25);
            add_alg_ext("Sequences.Sums", "easy",
                        "Closed-form power sums and alternating harmonic rational sums",
                        "n=" + std::to_string(n), "sum k^2 and sum k^3 formulas; alternating harmonic sum exact",
                        "exact integer and mpq_class arithmetic",
                        [=]() -> Outcome {
                            long s2 = 0, s3 = 0, s1 = 0;
                            for (int k = 1; k <= n; ++k) {
                                s1 += k;
                                s2 += 1LL * k * k;
                                s3 += 1LL * k * k * k;
                            }
                            long f2 = 1LL * n * (n + 1) * (2 * n + 1) / 6;
                            long f3 = (1LL * n * (n + 1) / 2) * (1LL * n * (n + 1) / 2);
                            check_true(s1 == 1LL * n * (n + 1) / 2, "sum k formula failed");
                            check_true(s2 == f2, "sum k^2 formula failed");
                            check_true(s3 == f3, "sum k^3 formula failed");
                            mpq_class alt = 0;
                            for (int k = 1; k <= n; ++k) alt += mpq_class((k % 2) ? 1 : -1, k);
                            check_true(alt.get_den() > 0 && alt != 0, "alternating harmonic sum invalid");
                            mpq_class geo = 0, power = 1;
                            mpz_class p3 = 1;
                            for (int k = 0; k < n; ++k) {
                                geo += power;
                                power *= 3;
                                p3 *= 3;
                            }
                            mpq_class geo_closed(p3 - 1);
                            geo_closed /= 2;
                            check_true(geo == geo_closed, "geometric series closed form failed");
                            return {"n=" + std::to_string(n) + ", alt=" + ml::fraction_str(alt),
                                    "exact sequence sums"};
                        },
                        [=]() -> harness::ProblemContract {
                            long long sum2 = 1LL * n * (n + 1) * (2 * n + 1) / 6;
                            std::string expr = "sum(k^2,k=1," + std::to_string(n) + ")";
                            harness::ProblemSpec req = harness::calc_problem(expr, "sum");
                            harness::cjson exp = {{"sum", sum2}};
                            return harness::make_problem_contract("Sequences.Sums", req, exp.dump(), "fields");
                        });
        }
    });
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

void register_alg_finite_fields() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-finite-" + std::to_string(i));
        int kind = i % 5;
        if (kind == 0) {
            const long primes[5] = {101, 103, 107, 109, 113};
            long p = primes[i % 5];
            long a = 2 + rng.uniform_int(0, 70);
            add_alg_ext("FiniteFields.FermatWilson", "intermediate",
                        "Fermat and Wilson theorems in F_p verified with GMP modular arithmetic",
                        "prime p=" + std::to_string(p) + ", a=" + std::to_string(a),
                        "a^(p-1)=1 mod p and (p-1)!=-1 mod p",
                        "GMP mpz_powm + exact factorial loop",
                        [=]() -> Outcome {
                            mpz_class A(a), P(p), r;
                            mpz_powm_ui(r.get_mpz_t(), A.get_mpz_t(), p - 1, P.get_mpz_t());
                            check_true(r == 1, "Fermat theorem failed");
                            mpz_class fact = 1;
                            for (long k = 2; k < p; ++k) fact = (fact * k) % p;
                            check_true(fact == p - 1, "Wilson theorem failed");
                            mpz_class base(p - 1);
                            mpz_powm_ui(r.get_mpz_t(), base.get_mpz_t(), p - 1, P.get_mpz_t());
                            check_true(r == 1, "(-1)^(p-1) != 1");
                            return {"p=" + std::to_string(p), "GMP finite-field theorems"};
                        },
                        [=]() -> harness::ProblemContract {
                            long reduced = ((a % p) + p) % p;
                            auto req = harness::topic_problem("discrete.finite_field", {{"task", "fermat_wilson"}, {"p", p}, {"a", a}});
                            harness::cjson exp = {{"fermat", 1},
                                                  {"wilson_minus_one", true},
                                                  {"p", p},
                                                  {"a", reduced}};
                            return harness::make_problem_contract("FiniteFields.FermatWilson", req, exp.dump(), "fields");
                        });
        } else if (kind == 1) {
            const long ps[5] = {23, 29, 31, 37, 41};
            long p = ps[i % 5];
            std::vector<long> roots;
            int nr = 2 + (i % 3);
            for (int k = 0; k < nr; ++k) {
                long r = rng.uniform_int(1, p - 1);
                while (std::find(roots.begin(), roots.end(), r) != roots.end())
                    r = rng.uniform_int(1, p - 1);
                roots.push_back(r);
            }
            std::vector<long> poly = {1};
            for (long r : roots) {
                std::vector<long> next(poly.size() + 1, 0);
                for (size_t d = 0; d < poly.size(); ++d) {
                    next[d] = (next[d] - poly[d] * r) % p;
                    next[d + 1] = (next[d + 1] + poly[d]) % p;
                }
                poly = next;
            }
            add_alg_ext("FiniteFields.Polynomials", "advanced",
                        "Factor a polynomial over F_p by exhaustive root search",
                        "p=" + std::to_string(p) + ", known roots=" + std::to_string(nr),
                        "polynomial vanishes exactly at the constructed roots in F_p",
                        "finite-field Horner evaluation + brute-force root enumeration",
                        [=]() -> Outcome {
                            std::vector<long> found;
                            for (long x = 0; x < p; ++x) {
                                long v = 0;
                                for (size_t k = poly.size(); k-- > 0;)
                                    v = ((__int128)v * x + poly[k]) % p;
                                if (v == 0) found.push_back(x);
                            }
                            check_true(found.size() == roots.size(),
                                       "number of F_p roots differs from degree/constructed count");
                            for (long r : roots) {
                                bool seen = false;
                                for (long f : found) if (f == r) seen = true;
                                check_true(seen, "constructed finite-field root missing");
                            }
                            return {"p=" + std::to_string(p) + ", roots=" + std::to_string(found.size()),
                                    "finite-field polynomial roots"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::vector<long long> llpoly(poly.begin(), poly.end());
                            std::string lhs = ext_fp_poly_text(llpoly, p);
                            auto req = harness::topic_problem("discrete.finite_field", {{"task", "poly_factor_fp"}, {"poly", lhs},
                                 {"var", "x"}, {"p", p}});
                            harness::cjson exp = {{"poly", lhs},
                                                  {"factorization", ext_fp_factor_text(roots, p)},
                                                  {"mod", p}};
                            return harness::make_problem_contract("FiniteFields.Polynomials", req, exp.dump(), "fields");
                        });
        } else if (kind == 2) {
            const long ms[3] = {7, 11, 13};
            long m1 = ms[0], m2 = ms[1], m3 = ms[2];
            long x_true = rng.uniform_int(0, 1000);
            long r1 = x_true % m1, r2 = x_true % m2, r3 = x_true % m3;
            add_alg_ext("FiniteFields.CRT", "intermediate",
                        "Chinese remainder theorem reconstruction for three pairwise coprime moduli",
                        "moduli 7,11,13 residues from x=" + std::to_string(x_true),
                        "unique x mod 1001 satisfying all congruences",
                        "GMP mpz_invert + CRT expansion",
                        [=]() -> Outcome {
                            long M = m1 * m2 * m3;
                            long x = 0;
                            mpz_class inv;
                            long terms[3] = {r1, r2, r3};
                            long mods[3] = {m1, m2, m3};
                            for (int k = 0; k < 3; ++k) {
                                long M_i = M / mods[k];
                                mpz_class mm(M_i), mod(mods[k]);
                                mpz_invert(inv.get_mpz_t(), mm.get_mpz_t(), mod.get_mpz_t());
                                long invv = inv.get_si();
                                x = (x + (__int128)terms[k] * M_i % M * invv) % M;
                            }
                            check_true(x == x_true % M, "CRT reconstruction mismatch");
                            check_true(x % m1 == r1 && x % m2 == r2 && x % m3 == r3,
                                       "CRT congruences failed");
                            return {"x mod 1001=" + std::to_string(x), "CRT with GMP inverse"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string residues = std::to_string(r1) + "," +
                                std::to_string(r2) + "," + std::to_string(r3);
                            auto req = harness::topic_problem("discrete.crt", {{"moduli", "7,11,13"}, {"residues", residues}});
                            long long xr = ((x_true % 1001) + 1001) % 1001;
                            harness::cjson exp = {{"x", xr}, {"mod", 1001}};
                            return harness::make_problem_contract("FiniteFields.CRT", req, exp.dump(), "fields");
                        });
        } else if (kind == 3) {
            const long ps[5] = {47, 53, 59, 61, 67};
            long p = ps[i % 5];
            long a = 2 + rng.uniform_int(0, p - 3);
            add_alg_ext("FiniteFields.QuadraticResidues", "advanced",
                        "Euler criterion and Legendre symbol by brute-force squares in F_p",
                        "p=" + std::to_string(p) + ", a=" + std::to_string(a),
                        "a^((p-1)/2) mod p = +1 iff a is a quadratic residue",
                        "GMP mpz_powm + exhaustive square enumeration",
                        [=]() -> Outcome {
                            bool is_square = false;
                            for (long x = 1; x < p; ++x)
                                if ((__int128)x * x % p == a % p) is_square = true;
                            mpz_class A(a), P(p), e((p - 1) / 2), r;
                            mpz_powm(r.get_mpz_t(), A.get_mpz_t(), e.get_mpz_t(), P.get_mpz_t());
                            long rv = r.get_si();
                            if (is_square) check_true(rv == 1, "Euler criterion missed a square");
                            else check_true(rv == p - 1, "Euler criterion missed a non-square");
                            long root = -1;
                            for (long x = 1; x < p; ++x)
                                if ((__int128)x * x % p == a % p) { root = x; break; }
                            if (is_square) {
                                check_true(root >= 0 && (__int128)root * root % p == a % p,
                                           "square root not verified");
                            }
                            return {"a=" + std::to_string(a) + ", square=" + (is_square ? "1" : "0"),
                                    "finite-field Euler criterion"};
                        },
                        [=]() -> harness::ProblemContract {
                            long reduced = ((a % p) + p) % p;
                            long leg = mod_pow_ll(reduced, (p - 1) / 2, p);
                            int symbol = reduced == 0 ? 0 : (leg == 1 ? 1 : -1);
                            auto req = harness::topic_problem("discrete.finite_field", {{"task", "quadratic_residue"}, {"a", a},
                                 {"p", p}});
                            harness::cjson exp = {{"legendre", symbol},
                                                  {"a", reduced},
                                                  {"p", p}};
                            return harness::make_problem_contract("FiniteFields.QuadraticResidues", req, exp.dump(), "fields");
                        });
        } else {
            const long ps[4] = {101, 103, 107, 109};
            long p = ps[i % 4];
            long g = 2;
            while (g < p) {
                // Verify candidate is primitive root: order = p-1 (p-1 is 100,102,106,108).
                long order = 1;
                long v = g % p;
                while (v != 1 && order <= p) {
                    v = (__int128)v * g % p;
                    ++order;
                }
                if (order == p - 1) {
                    add_alg_ext("FiniteFields.Multiplicative", "advanced",
                                "Order of a generator of the multiplicative group F_p^*",
                                "p=" + std::to_string(p) + ", g=" + std::to_string(g),
                                "g^(p-1)=1 and no smaller positive exponent gives 1",
                                "GMP mpz_powm + repeated modular multiplication",
                                [=]() -> Outcome {
                                    mpz_class G(g), P(p), r;
                                    mpz_powm_ui(r.get_mpz_t(), G.get_mpz_t(), p - 1, P.get_mpz_t());
                                    check_true(r == 1, "generator^(p-1) != 1");
                                    long cur = 1 % p, first = -1;
                                    for (long k = 1; k <= p - 1; ++k) {
                                        cur = (__int128)cur * g % p;
                                        if (cur == 1 && first < 0) first = k;
                                    }
                                    check_true(first == p - 1, "generator order is not p-1");
                                    long sum = 0;
                                    cur = 1;
                                    for (long k = 0; k < p - 1; ++k) {
                                        sum = (sum + cur) % p;
                                        cur = (__int128)cur * g % p;
                                    }
                                    check_true(sum == 0, "sum over multiplicative group != 0 mod p");
                                    return {"p=" + std::to_string(p) + ", g=" + std::to_string(g),
                                            "finite-field multiplicative group"};
                                },
                                [=]() -> harness::ProblemContract {
                                    auto req = harness::topic_problem("discrete.finite_field", {{"task", "primitive_root"}, {"p", p}});
                                    long long root = ext_primitive_root_ll(p);
                                    harness::cjson exp = {{"primitive_root", root}, {"p", p}};
                                    return harness::make_problem_contract("FiniteFields.Multiplicative", req, exp.dump(), "fields");
                                });
                    break;
                }
                ++g;
            }
            if (g >= p) {
                add_alg_ext("FiniteFields.Multiplicative", "advanced",
                            "Primitive root search in small prime field", "p=" + std::to_string(p),
                            "must find a generator", "repeated modular multiplication",
                            [=]() -> Outcome { throw ValidationError("no primitive root found"); },
                            [=]() -> harness::ProblemContract {
                                auto req = harness::topic_problem("discrete.finite_field", {{"task", "primitive_root"}, {"p", p}});
                                long long root = ext_primitive_root_ll(p);
                                harness::cjson exp = {{"primitive_root", root}, {"p", p}};
                                return harness::make_problem_contract("FiniteFields.Multiplicative", req, exp.dump(), "fields");
                            });
            }
        }
    });
}

// ---------------------------------------------------------------------------
// Quaternions, De Moivre and Mobius transformations (20)
// ---------------------------------------------------------------------------
void register_alg_quaternion_mobius() {
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-qmob-" + std::to_string(i));
        int kind = i % 4;
        if (kind == 0) {
            Eigen::Quaterniond q(1.0 + 0.1 * rng.uniform_real(0, 2),
                                 0.3 * rng.uniform_int(-2, 2),
                                 0.3 * rng.uniform_int(-2, 2),
                                 0.3 * rng.uniform_int(-2, 2));
            q.normalize();
            Eigen::Quaterniond p(0.8 + 0.2 * i,
                                 0.2 * rng.uniform_int(-2, 2),
                                 0.4 * rng.uniform_int(-2, 2),
                                -0.3 * rng.uniform_int(-2, 2));
            p.normalize();
            add_alg_ext("Quaternions.Algebra", "intermediate",
                        "Quaternion norm multiplicativity, inverse and noncommutativity",
                        "unit quaternions q,p", "|qp|=|q||p|=1, q q^{-1}=1, qp != pq generally",
                        "Eigen::Quaterniond products",
                        [=]() -> Outcome {
                            Eigen::Quaterniond qp = q * p;
                            check_true(std::abs(qp.norm() - q.norm() * p.norm()) < 1e-10,
                                       "quaternion norm multiplicativity failed");
                            Eigen::Quaterniond id = q * q.inverse();
                            check_true(std::abs(id.w() - 1.0) < 1e-10 &&
                                       std::abs(id.x()) + std::abs(id.y()) + std::abs(id.z()) < 1e-10,
                                       "quaternion inverse failed");
                            Eigen::Quaterniond pq = p * q;
                            check_true(std::abs(qp.w() - pq.w()) + std::abs(qp.x() - pq.x()) +
                                       std::abs(qp.y() - pq.y()) + std::abs(qp.z() - pq.z()) > 1e-5,
                                       "quaternion commutator unexpectedly zero");
                            Eigen::Quaterniond qi = q.conjugate();
                            check_true(std::abs(qi.norm() - q.norm()) < 1e-10, "conjugate norm");
                            return {"norm(qp)=" + fmt(qp.norm()), "Eigen quaternion algebra"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string expr = "qconj([" +
                                harness::num_str(q.w(), 17) + "," +
                                harness::num_str(q.x(), 17) + "," +
                                harness::num_str(q.y(), 17) + "," +
                                harness::num_str(q.z(), 17) + "])";
                            harness::ProblemSpec req = harness::calc_problem(expr, "qconj");
                            harness::cjson exp = {{"conjugate",
                                                   {q.w(), -q.x(), -q.y(), -q.z()}}};
                            return harness::make_problem_contract("Quaternions.Algebra", req, exp.dump(), "fields", 1e-6, 1e-6);
                        });
        } else if (kind == 1) {
            Eigen::Quaterniond q(0.7 + 0.05 * i, 0.2 * rng.uniform_int(-2, 2),
                                 0.3 * rng.uniform_int(-2, 2), 0.1 * rng.uniform_int(-2, 2));
            q.normalize();
            Eigen::Vector3d v(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            add_alg_ext("Quaternions.Rotation", "advanced",
                        "Unit quaternion induces a proper orthogonal SO(3) rotation preserving norms",
                        "unit quaternion q and 3-vector v", "||qv||=||v||, R in SO(3), det R=1",
                        "Eigen::Quaterniond + Matrix3d + SelfAdjointEigenSolver",
                        [=]() -> Outcome {
                            Eigen::Quaterniond rv = q * Eigen::Quaterniond(0, v.x(), v.y(), v.z()) * q.conjugate();
                            Eigen::Vector3d w(rv.x(), rv.y(), rv.z());
                            check_true(std::abs(w.norm() - v.norm()) < 1e-9 * (1.0 + v.norm()),
                                       "quaternion rotation changed norm");
                            Mat R = q.toRotationMatrix();
                            check_true((R * R.transpose() - Mat::Identity(3, 3)).norm() < 1e-10,
                                       "rotation matrix not orthogonal");
                            check_true(std::abs(R.determinant() - 1.0) < 1e-10, "rotation det != 1");
                            check_true((R * v - w).norm() < 1e-9 * (1.0 + v.norm()),
                                       "matrix rotation differs from quaternion sandwich");
                            Eigen::Vector3d e1(1, 0, 0), e2(0, 1, 0);
                            check_true(std::abs((R * v).dot(R * e1) - v.dot(e1)) < 1e-8,
                                       "rotation does not preserve inner product");
                            return {"||w||=" + fmt(w.norm()), "Eigen SO(3) quaternion rotation"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string qs = harness::num_str(q.w(), 17) + "," +
                                harness::num_str(q.x(), 17) + "," +
                                harness::num_str(q.y(), 17) + "," +
                                harness::num_str(q.z(), 17);
                            auto req = harness::topic_problem("geom.transform_3d", {{"kind", "so3"}, {"q", qs},
                                 {"v", harness::vec_csv(v, 17)}});
                            Mat R = q.toRotationMatrix();
                            Eigen::Vector3d rv = R * v;
                            harness::cjson exp = {
                                {"matrix", harness::mat_json(R)},
                                {"R_v", harness::vec_json(rv)},
                                {"norm_error", 0.0}};
                            return harness::make_problem_contract("Quaternions.Rotation", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        } else if (kind == 2) {
            int n = 3 + (i % 4);
            double theta = 0.27 * i - 0.8;
            add_alg_ext("ComplexAlgebra.DeMoivre", "easy",
                        "De Moivre identity, roots of unity and geometric series in C",
                        "n=" + std::to_string(n) + ", theta=" + fmt(theta),
                        "(cos+i sin)^n=cos(n theta)+i sin(n theta), sum roots of unity = 0",
                        "std::complex pow/polar + direct trig",
                        [=]() -> Outcome {
                            Cplx z(std::cos(theta), std::sin(theta));
                            Cplx zn = std::pow(z, n);
                            Cplx trig(std::cos(n * theta), std::sin(n * theta));
                            check_true(std::abs(zn - trig) < 1e-9, "De Moivre failed");
                            Cplx sum(0, 0);
                            for (int k = 0; k < n; ++k) {
                                Cplx w = std::polar(1.0, 2.0 * M_PI * k / n);
                                check_true(std::abs(std::pow(w, n) - Cplx(1, 0)) < 1e-9,
                                           "nth root of unity not a root");
                                sum += w;
                            }
                            check_true(std::abs(sum) < 1e-9, "sum of roots of unity nonzero");
                            Cplx geo(0, 0), term(1, 0);
                            for (int k = 0; k < n; ++k) { geo += term; term *= z; }
                            Cplx closed = (Cplx(1, 0) - std::pow(z, n)) / (Cplx(1, 0) - z);
                            check_true(std::abs(geo - closed) < 1e-8 * (1.0 + std::abs(geo)),
                                       "complex geometric sum identity");
                            return {"n=" + std::to_string(n), "std::complex De Moivre"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string ts = harness::num_str(theta, 17);
                            std::string expr = "(cos(" + ts + ")+i*sin(" + ts +
                                "))^" + std::to_string(n);
                            harness::ProblemSpec req = harness::calc_problem(expr, "expand");
                            harness::cjson exp = {
                                {"re", std::cos(n * theta)},
                                {"im", std::sin(n * theta)}};
                            return harness::make_problem_contract("ComplexAlgebra.DeMoivre", req, exp.dump(), "complex_scalar", 1e-6, 1e-6);
                        });
        } else {
            Cplx a(0.6 + 0.1 * (i % 3), 0.2), b(-0.3, 0.4 + 0.05 * (i % 2));
            Cplx c(0.2, -0.5), d(0.9, 0.1 + 0.03 * (i % 3));
            if (std::abs(a * d - b * c) < 0.2) d += Cplx(0.7, 0.2);
            Cplx z1(0.4, 0.3), z2(-0.2, 0.7), z3(1.1, -0.3), z4(0.5, -0.8);
            add_alg_ext("ComplexGeometry.Mobius", "advanced",
                        "Mobius transformation maps the complex plane bijectively and preserves cross ratio",
                        "T(z)=(az+b)/(cz+d), four sample points",
                        "T(T^{-1}(z))=z and cross ratio invariant",
                        "std::complex arithmetic + cross-ratio identity",
                        [=]() -> Outcome {
                            auto T = [=](Cplx z) { return (a * z + b) / (c * z + d); };
                            Cplx det = a * d - b * c;
                            check_true(std::abs(det) > 1e-6, "singular Mobius map");
                            Cplx w = T(z1);
                            Cplx back = (d * w - b) / (-c * w + a);
                            check_true(std::abs(back - z1) < 1e-9 * (1.0 + std::abs(z1)),
                                       "Mobius inverse failed");
                            auto cr = [](Cplx u, Cplx v, Cplx ww, Cplx q) {
                                return ((u - ww) * (v - q)) / ((u - q) * (v - ww));
                            };
                            Cplx cr0 = cr(z1, z2, z3, z4);
                            Cplx cr1 = cr(T(z1), T(z2), T(z3), T(z4));
                            check_true(std::abs(cr0 - cr1) < 1e-8 * (1.0 + std::abs(cr0)),
                                       "cross ratio not invariant under Mobius map");
                            check_true(std::abs(T(z1) - T(z2)) > 1e-9 ||
                                       std::abs(z1 - z2) < 1e-12, "Mobius map not injective");
                            return {"|det|=" + fmt(std::abs(det)), "complex Mobius/cross-ratio"};
                        },
                        [=]() -> harness::ProblemContract {
                            auto req = harness::topic_problem("geom.complex_plane", {{"case", "mobius"},
                                 {"a", ext_cstr(a, 17)},
                                 {"b", ext_cstr(b, 17)},
                                 {"c", ext_cstr(c, 17)},
                                 {"d", ext_cstr(d, 17)},
                                 {"z1", ext_cstr(z1, 17)},
                                 {"z2", ext_cstr(z2, 17)},
                                 {"z3", ext_cstr(z3, 17)},
                                 {"z4", ext_cstr(z4, 17)}});
                            Cplx w = (a * z1 + b) / (c * z1 + d);
                            harness::cjson exp = {
                                {"re", w.real()}, {"im", w.imag()}};
                            return harness::make_problem_contract("ComplexGeometry.Mobius", req, exp.dump(), "complex_scalar", 1e-6, 1e-6);
                        });
        }
    });
}


// ---------------------------------------------------------------------------
// Multivariate identities and complex series (20)
// ---------------------------------------------------------------------------
void register_alg_multivar_identities() {
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-mvid-" + std::to_string(i));
        int kind = i % 3;
        if (kind == 0) {
            long x = rng.uniform_int(-4, 4), y = rng.uniform_int(-4, 4), z = rng.uniform_int(-4, 4);
            if (x == 0 && y == 0 && z == 0) x = 1;
            add_alg_ext("MultivariateAlgebra.Identities", "intermediate",
                        "Three-variable sum-of-cubes factorization x^3+y^3+z^3-3xyz",
                        "x=" + std::to_string(x) + ", y=" + std::to_string(y) + ", z=" + std::to_string(z),
                        "(x+y+z)(x^2+y^2+z^2-xy-yz-zx) equals left side exactly",
                        "exact 64-bit integer arithmetic",
                        [=]() -> Outcome {
                            long lhs = x * x * x + y * y * y + z * z * z - 3 * x * y * z;
                            long rhs = (x + y + z) * (x * x + y * y + z * z - x * y - y * z - z * x);
                            check_true(lhs == rhs, "sum-of-cubes factorization failed");
                            long sum = x + y + z;
                            long cube_lhs = sum * sum * sum - (x * x * x + y * y * y + z * z * z);
                            long cube_rhs = 3 * (x + y) * (y + z) * (z + x);
                            check_true(cube_lhs == cube_rhs, "symmetric cube identity failed");
                            return {"lhs=" + std::to_string(lhs), "multivariate cubic identity"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string expr =
                                "(x+y+z)*(x^2+y^2+z^2-x*y-y*z-z*x)";
                            harness::ProblemSpec req = harness::calc_problem(expr, "expand");
                            harness::cjson samples = harness::cjson::array();
                            auto add_sample = [&](double xv, double yv, double zv) {
                                double val = xv * xv * xv + yv * yv * yv +
                                    zv * zv * zv - 3.0 * xv * yv * zv;
                                harness::cjson vars = {
                                    {"x", xv}, {"y", yv}, {"z", zv}};
                                samples.push_back(
                                    {{"vars", vars}, {"value", val}});
                            };
                            add_sample(static_cast<double>(x), static_cast<double>(y),
                                       static_cast<double>(z));
                            add_sample(1.0, 2.0, 3.0);
                            add_sample(-2.0, 0.5, 1.5);
                            return harness::make_problem_contract("MultivariateAlgebra.Identities", req, samples.dump(), "symbolic_samples", 1e-6, 1e-6);
                        });
        } else if (kind == 1) {
            Mat M = random_int_mat(rng, 3, 3, -2, 2);
            Mat A = (M + M.transpose()) * 0.5;
            Eigen::Vector3d x(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            Eigen::Vector3d v(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            if (v.norm() < 0.5) v = Eigen::Vector3d(1, 0, -1);
            add_alg_ext("MultivariateAlgebra.QuadraticForms", "advanced",
                        "Gradient and Hessian of a 3-variable quadratic form x^T A x",
                        "symmetric 3x3 A and integer vector x",
                        "directional derivative matches 2(Ax).v, Hessian equals 2A",
                        "Eigen matrix-vector algebra + central difference",
                        [=]() -> Outcome {
                            double h = 1e-5;
                            auto q = [&](const Eigen::Vector3d& p) { return p.dot(A * p); };
                            double fd = (q(x + h * v) - q(x - h * v)) / (2.0 * h);
                            double exact = 2.0 * (A * x).dot(v);
                            check_true(std::abs(fd - exact) <= 1e-5 * (1.0 + std::abs(exact)),
                                       "quadratic form directional derivative mismatch");
                            check_true((A - A.transpose()).norm() <= 1e-10, "quadratic form not symmetric");
                            double value = q(x);
                            double explicit_sum = 0;
                            for (int r = 0; r < 3; ++r)
                                for (int c = 0; c < 3; ++c)
                                    explicit_sum += x(r) * A(r, c) * x(c);
                            check_true(std::abs(value - explicit_sum) <= 1e-9 * (1.0 + std::abs(value)),
                                       "quadratic form expansion mismatch");
                            return {"q=" + fmt(value), "Eigen 3-variable quadratic form"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string expr = ext_quadratic_form_expr(A);
                            harness::ProblemSpec req = harness::calc_problem(expr, "expand");
                            harness::cjson samples = harness::cjson::array();
                            auto add_q = [&](double xv, double yv, double zv) {
                                Eigen::Vector3d p(xv, yv, zv);
                                double val = p.dot(A * p);
                                harness::cjson vars = {
                                    {"x", xv}, {"y", yv}, {"z", zv}};
                                samples.push_back(
                                    {{"vars", vars}, {"value", val}});
                            };
                            add_q(x(0), x(1), x(2));
                            add_q(1.0, -1.0, 0.5);
                            add_q(-2.0, 1.5, 0.25);
                            return harness::make_problem_contract("MultivariateAlgebra.QuadraticForms", req, samples.dump(), "symbolic_samples", 1e-6, 1e-6);
                        });
        } else {
            double mod = 0.35 + 0.08 * (i % 4);
            Cplx z = std::polar(mod, 0.4 + 0.3 * i);
            int N = 12 + 3 * (i % 5);
            add_alg_ext("ComplexAlgebra.Series", "intermediate",
                        "Complex geometric series converges to 1/(1-z) with sharp remainder bound",
                        "|z|=" + fmt(mod) + ", N=" + std::to_string(N),
                        "|partial_sum - 1/(1-z)| <= |z|^(N+1)/|1-z|",
                        "std::complex arithmetic + repeated product",
                        [=]() -> Outcome {
                            Cplx partial(0, 0), term(1, 0);
                            for (int k = 0; k <= N; ++k) {
                                partial += term;
                                term *= z;
                            }
                            Cplx closed = Cplx(1, 0) / (Cplx(1, 0) - z);
                            double err = std::abs(partial - closed);
                            double bound = std::pow(mod, N + 1) / std::abs(Cplx(1, 0) - z);
                            check_true(err <= bound + 1e-12, "geometric remainder bound violated");
                            check_true(err <= 1e-3 * (1.0 + std::abs(closed)),
                                       "series error not small enough");
                            // Partial fraction identity for two simple complex poles.
                            Cplx a = 0.2 + 0.1 * i, b = -0.4 + 0.2 * i;
                            if (std::abs(a - b) < 1e-6) b += Cplx(1, 0);
                            Cplx r1 = 1.0 / (a - b), r2 = 1.0 / (b - a);
                            Cplx s = 0.3 - 0.2 * i;
                            Cplx f = Cplx(1, 0) / ((s - a) * (s - b));
                            Cplx pf = r1 / (s - a) + r2 / (s - b);
                            check_true(std::abs(f - pf) <= 1e-9 * (1.0 + std::abs(f)),
                                       "complex partial fraction identity failed");
                            return {"err=" + fmt(err) + ", bound=" + fmt(bound),
                                    "complex series and partial fractions"};
                        },
                        [=]() -> harness::ProblemContract {
                            Cplx partial(0, 0), term(1, 0);
                            for (int k = 0; k <= N; ++k) {
                                partial += term;
                                term *= z;
                            }
                            std::string expr = "sum((" + ext_cstr(z, 15) +
                                ")^k,k=0," + std::to_string(N) + ")";
                            harness::ProblemSpec req = harness::calc_problem(expr, "sum");
                            harness::cjson exp = {
                                {"re", partial.real()}, {"im", partial.imag()}};
                            return harness::make_problem_contract("ComplexAlgebra.Series", req, exp.dump(), "complex_scalar", 1e-6, 1e-6);
                        });
        }
    });
}

} // namespace

void register_algebra_ext() {
    register_alg_complex_poly();
    register_alg_complex_analysis();
    register_alg_multivariate_systems();
    register_alg_gmp_number_theory();
    register_alg_inequalities_optimization();
    register_alg_sequences_combinatorics();
    register_alg_finite_fields();
    register_alg_quaternion_mobius();
    register_alg_multivar_identities();
}
