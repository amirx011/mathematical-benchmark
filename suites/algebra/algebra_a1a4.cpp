// SPDX-License-Identifier: GPL-3.0-or-later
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

// A1: Elementary algebra (180 tests)
void register_A1() {
    // A1.1 linear equations: 30
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a1-1-" + std::to_string(i));
        long a = rng.uniform_int(-9, 9);
        if (a == 0) a = 3;
        long b = rng.uniform_int(-9, 9);
        long c = rng.uniform_int(-9, 9);
        if (i % 5 == 0) a = (i % 2 ? 1 : -1);
        mpq_class x = (mpq_class(c) - mpq_class(b)) / mpq_class(a);
        std::string inp = std::to_string(a) + "x + " + std::to_string(b) + " = " + std::to_string(c);
        std::string exp = fraction_str(x);
        add_alg1("A1.1_linear_equations", i < 10 ? "easy" : (i < 22 ? "intermediate" : "edge"),
                 "Solve a one-variable linear equation exactly",
                 inp, exp, "GMP rational substitution into original equation",
                 [=]() -> Outcome {
                     mpq_class sol = (mpq_class(c) - mpq_class(b)) / mpq_class(a);
                     mpq_class lhs = mpq_class(a) * sol + mpq_class(b);
                     check_true(lhs == mpq_class(c), "exact rational solution does not satisfy equation");
                     return {fraction_str(sol), "exact substitution"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq = std::to_string(a) + "*x + " + std::to_string(b) +
                                      " = " + std::to_string(c);
                     return harness::make_problem_contract("A1.1_linear_equations", harness::calc_problem(eq), harness::cjson(x.get_d()).dump(), "exact_rational", 1e-12, 1e-12);
                 });
    });

    // A1.2 quadratic equations: 30
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a1-2-" + std::to_string(i));
        std::vector<double> roots_real;
        std::vector<double> p;
        int kind = i % 3;
        double lead = (i % 2 ? 1.0 : -2.0);
        std::string exp;
        if (kind == 0) {
            int r1 = rng.uniform_int(-5, 5), r2 = rng.uniform_int(-5, 5);
            if (r1 == r2) r2 += 3;
            roots_real = {double(r1), double(r2)};
            p = poly_from_real_roots(roots_real, lead);
            exp = "two distinct real roots {" + std::to_string(r1) + ", " + std::to_string(r2) + "}";
        } else if (kind == 1) {
            int r = rng.uniform_int(-4, 4);
            p = ml::poly_mul_real(ml::poly_mul_real({-double(r), 1.0}, {-double(r), 1.0}), {lead});
            exp = "repeated real root " + std::to_string(r);
        } else {
            int a = rng.uniform_int(-4, 4), b = rng.uniform_int(1, 4);
            Cplx r1(a, b), r2(a, -b);
            p = poly_from_complex_roots_real({r1, r2}, lead);
            exp = "complex conjugate pair " + std::to_string(a) + " +/- " + std::to_string(b) + "i";
        }
        std::string inp = "quadratic " + std::to_string(lead) + " x^2 + " +
                          std::to_string(p[1]) + " x + " + std::to_string(p[0]);
        add_alg1("A1.2_quadratic_equations", i < 10 ? "easy" : (kind == 2 ? "advanced" : "intermediate"),
                 "Solve quadratic equations including repeated and complex roots",
                 inp, exp, "GSL roots substituted into polynomial residual",
                 [=]() -> Outcome {
                     auto roots = ml::roots_gsl(p);
                     ml::check_poly_roots_real(p, roots, 1e-7);
                     if (kind == 0) {
                         for (double target : roots_real)
                             check_true(count_near(roots, Cplx(target, 0), 1e-5) >= 1,
                                        "expected real root missing");
                     } else if (kind == 1) {
                         double r = roots_real.empty() ? -p[1] / (2.0 * p[2]) : roots_real[0];
                         check_true(count_near(roots, Cplx(r, 0), 1e-3) >= 1,
                                    "repeated root missing");
                     } else {
                         check_true(roots.size() == 2 && std::abs(roots[0].imag()) > 1e-6,
                                    "complex roots expected");
                     }
                     std::string out = "roots=";
                     for (auto r : roots) out += "(" + fmt(r.real()) + "," + fmt(r.imag()) + ") ";
                     return {out, "GSL polynomial residual + structure check"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq = real_poly_expr(p) + " = 0";
                     harness::cjson exp_roots = harness::cjson::array();
                     if (kind == 0) {
                         for (double r : roots_real) exp_roots.push_back(r);
                     } else if (kind == 1) {
                         double r = -p[1] / (2.0 * p[2]);
                         exp_roots.push_back(r);
                         exp_roots.push_back(r);
                     } else {
                         double re = -p[1] / (2.0 * p[2]);
                         double im2 = p[0] / p[2] - re * re;
                         double im = std::sqrt(std::max(0.0, im2));
                         exp_roots.push_back(harness::cjson::array({re, im}));
                         exp_roots.push_back(harness::cjson::array({re, -im}));
                     }
                     if (kind == 2)
                         return harness::make_problem_contract("A1.2_quadratic_equations", harness::calc_problem(eq, "solve_complex"), exp_roots.dump(), "root_set", 1e-6, 1e-6);
                     return harness::make_problem_contract("A1.2_quadratic_equations", harness::calc_problem(eq, "auto"), exp_roots.dump(), "root_set", 1e-6, 1e-6);
                 });
    });

    // A1.3 polynomials degree 3..6: 25
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-a1-3-" + std::to_string(i));
        int deg = rng.uniform_int(3, 6);
        std::vector<double> roots;
        while ((int)roots.size() < deg) {
            int r = rng.uniform_int(-5, 5);
            if (std::find(roots.begin(), roots.end(), double(r)) == roots.end()) roots.push_back(r);
        }
        double lead = (i % 3 == 0 ? -1.0 : (i % 3 == 1 ? 1.0 : 2.0));
        auto p = poly_from_real_roots(roots, lead);
        std::string inp = "polynomial degree " + std::to_string(deg) + " with integer roots";
        add_alg1("A1.3_polynomial_equations", deg <= 4 ? "intermediate" : "advanced",
                 "Solve higher-degree polynomial equations with known real roots",
                 inp, "all " + std::to_string(deg) + " roots",
                 "GSL roots verified by residual and Vieta identities",
                 [=]() -> Outcome {
                     auto rr = ml::roots_gsl(p);
                     ml::check_poly_roots_real(p, rr, 1e-5);
                     check_vieta_real(p, rr, 1e-4);
                     for (double target : roots)
                         check_true(count_near(rr, Cplx(target, 0), 1e-3) >= 1, "known root missing");
                     return {"found " + std::to_string(rr.size()) + " roots", "residual + Vieta + known-root match"};
                 },
                 [=]() -> harness::ProblemContract {
                     harness::cjson ex = harness::cjson::array();
                     for (double r : roots) ex.push_back(r);
                     return harness::make_problem_contract("A1.3_polynomial_equations", harness::calc_problem(real_poly_expr(p) + " = 0", "auto"), ex.dump(), "root_set", 1e-6, 1e-6);
                 });
    });

    // A1.4 rational equations: 20
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("alg-a1-4-" + std::to_string(i));
        int r1 = rng.uniform_int(-4, 4);
        int r2 = rng.uniform_int(-4, 4);
        if (r1 == r2) r2 += 2;
        int d1 = rng.uniform_int(-4, 4);
        while (d1 == r1 || d1 == r2) d1 += 1;
        auto N = poly_from_real_roots({double(r1), double(r2)}, 1.0);
        std::vector<double> D;
        std::vector<double> expected_roots = {double(r1), double(r2)};
        if (i % 4 == 0) {
            D = poly_from_real_roots({double(r1), double(d1)}, 1.0); // common root r1 is a pole
            expected_roots = {double(r2)};
        } else {
            D = poly_from_real_roots({double(d1)}, 1.0);
        }
        std::string inp = "N(x)/D(x)=0, N roots {" + std::to_string(r1) + "," + std::to_string(r2) +
                          "}, pole at " + std::to_string(d1);
        add_alg1("A1.4_rational_equations", i % 4 == 0 ? "edge" : "intermediate",
                 "Solve rational equations and reject poles / extraneous roots",
                 inp, "valid roots excluding poles",
                 "GSL numerator roots filtered by non-zero denominator",
                 [=]() -> Outcome {
                     auto rr = ml::roots_gsl(N);
                     std::vector<Cplx> valid;
                     for (auto z : rr) {
                         Cplx dv = ml::poly_eval_complex(std::vector<Cplx>(D.begin(), D.end()), z);
                         if (std::abs(dv) > 1e-7) {
                             if (std::abs(ml::poly_eval_complex(std::vector<Cplx>(N.begin(), N.end()), z)) > 1e-5)
                                 throw ValidationError("numerator residual too large");
                             valid.push_back(z);
                         }
                     }
                     check_true(valid.size() == expected_roots.size(), "valid root count mismatch");
                     for (double target : expected_roots)
                         check_true(count_near(valid, Cplx(target, 0), 1e-4) == 1,
                                    "expected valid rational root missing");
                     return {"valid roots=" + std::to_string(valid.size()), "numerator residual + pole exclusion"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq = "(" + real_poly_expr(N) + ")/(" + real_poly_expr(D) + ") = 0";
                     harness::cjson ex = harness::cjson::array();
                     for (double r : expected_roots) ex.push_back(r);
                     return harness::make_problem_contract("A1.4_rational_equations", harness::calc_problem(eq, "auto"), ex.dump(), "root_set", 1e-6, 1e-6);
                 });
    });

    // A1.5 radical equations: 20
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a1-5-" + std::to_string(i));
        int x0 = rng.uniform_int(-2, 4);
        int a = rng.uniform_int(1, 3);
        int c = (i % 5 == 0) ? 0 : rng.uniform_int(1, 2);
        int d = rng.uniform_int(0, 3);
        int rhs0 = c * x0 + d;
        while (rhs0 <= 0) { d += 2; rhs0 = c * x0 + d; }
        int b = rhs0 * rhs0 - a * x0;
        // squared equation: (c x + d)^2 - (a x + b) = 0
        std::vector<double> sq = {double(d * d - b), double(2 * c * d - a), double(c * c)};
        std::string inp = "sqrt(" + std::to_string(a) + "x + " + std::to_string(b) + ") = " +
                          std::to_string(c) + "x + " + std::to_string(d);
        add_alg1("A1.5_radical_equations", i % 5 == 0 ? "edge" : "intermediate",
                 "Solve radical equations and apply domain/range filtering",
                 inp, "roots satisfying radicand >= 0 and RHS >= 0",
                 "GSL squared-polynomial roots filtered against original radical equation",
                 [=]() -> Outcome {
                     auto rr = ml::roots_gsl(sq);
                     std::vector<Cplx> valid;
                     for (auto z : rr) {
                         if (std::fabs(z.imag()) > 1e-6) continue;
                         double x = z.real();
                         double rad = a * x + b, rhs = c * x + d;
                         if (rad >= -1e-7 && rhs >= -1e-7 &&
                             std::fabs(std::sqrt(std::max(0.0, rad)) - rhs) < 1e-5)
                             valid.push_back(Cplx(x, 0));
                     }
                     check_true(valid.size() >= 1, "no valid radical solution");
                     check_true(count_near(valid, Cplx(x0, 0), 1e-4) >= 1, "constructed solution missing");
                     for (auto z : valid) {
                         double x = z.real();
                         check_true(a * x + b >= -1e-6 && c * x + d >= -1e-6,
                                    "domain/range violation");
                     }
                     return {"valid=" + std::to_string(valid.size()), "squared residual + domain check"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq = "sqrt(" + linear_expr(a, b) + ") = " + linear_expr(c, d);
                     harness::cjson ex = harness::cjson::array();
                     auto rr = ml::roots_gsl(sq);
                     for (auto z : rr) {
                         if (std::fabs(z.imag()) > 1e-6) continue;
                         double xv = z.real();
                         double rad = a * xv + b, rhs = c * xv + d;
                         if (rad >= -1e-7 && rhs >= -1e-7 &&
                             std::fabs(std::sqrt(std::max(0.0, rad)) - rhs) < 1e-5)
                             ex.push_back(xv);
                     }
                     return harness::make_problem_contract("A1.5_radical_equations", harness::calc_problem(eq, "auto"), ex.dump(), "root_set", 1e-6, 1e-6);
                 });
    });

    // A1.6 absolute value equations: 15
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a1-6-" + std::to_string(i));
        long a = rng.uniform_int(-4, 4);
        if (a == 0) a = 2;
        long b = rng.uniform_int(-6, 6);
        long c = (i == 0) ? -3 : (i == 1 ? 0 : rng.uniform_int(0, 7));
        std::string inp = "|" + std::to_string(a) + "x + " + std::to_string(b) + "| = " + std::to_string(c);
        add_alg1("A1.6_absolute_value_equations", c < 0 ? "edge" : "easy",
                 "Solve absolute-value equations including no-solution edge case",
                 inp, "exact rational roots or empty set",
                 "GMP rational substitution into |ax+b|=c",
                 [=]() -> Outcome {
                     std::vector<mpq_class> roots;
                     if (c >= 0) {
                         roots.push_back((mpq_class(c) - mpq_class(b)) / mpq_class(a));
                         if (c != 0) roots.push_back((mpq_class(-c) - mpq_class(b)) / mpq_class(a));
                     }
                     for (const auto& x : roots) {
                         mpq_class v = mpq_class(a) * x + mpq_class(b);
                         if (v < 0) v = -v;
                         check_true(v == mpq_class(c), "absolute-value substitution failed");
                     }
                     std::string out;
                     for (auto& x : roots) out += fraction_str(x) + " ";
                     if (roots.empty()) out = "no solution";
                     return {out, "exact absolute-value substitution"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq = "abs(" + linear_expr((double)a, (double)b) + ") = " +
                                      harness::num_str((double)c);
                     if (c < 0) {
                         harness::cjson empty = {{"finite_solutions", harness::cjson::array()}};
                         return harness::make_problem_contract("A1.6_absolute_value_equations", harness::calc_problem(eq, "auto"), empty.dump(), "exact", 1e-9, 1e-8);
                     }
                     harness::cjson ex = harness::cjson::array();
                     mpq_class r1 = (mpq_class(c) - mpq_class(b)) / mpq_class(a);
                     ex.push_back(r1.get_d());
                     if (c != 0) {
                         mpq_class r2 = (mpq_class(-c) - mpq_class(b)) / mpq_class(a);
                         ex.push_back(r2.get_d());
                     }
                     return harness::make_problem_contract("A1.6_absolute_value_equations", harness::calc_problem(eq, "auto"), ex.dump(), "root_set", 1e-9, 1e-8);
                 });
    });

    // A1.7 polynomial inequalities: 20
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a1-7-" + std::to_string(i));
        int nroots = rng.uniform_int(2, 4);
        std::vector<double> roots;
        while ((int)roots.size() < nroots) {
            int r = rng.uniform_int(-4, 4);
            if (std::find(roots.begin(), roots.end(), double(r)) == roots.end()) roots.push_back(r);
        }
        std::sort(roots.begin(), roots.end());
        double lead = (i % 2 ? 1.0 : -1.0);
        auto p = poly_from_real_roots(roots, lead);
        int op = i % 4; // 0: >, 1: >=, 2: <, 3: <=
        auto sat = [=](double v) {
            double y = ml::poly_eval_real(p, v);
            if (op == 0) return y > 0;
            if (op == 1) return y >= 0;
            if (op == 2) return y < 0;
            return y <= 0;
        };
        std::string ineq = (op == 0 ? "> 0" : op == 1 ? ">= 0" : op == 2 ? "< 0" : "<= 0");
        std::string inp = "polynomial with roots {";
        for (double r : roots) inp += std::to_string(int(r)) + ",";
        inp += "} " + ineq;
        add_alg1("A1.7_polynomial_inequalities", "intermediate",
                 "Solve polynomial inequalities and return valid intervals",
                 inp, "sign intervals separated by roots",
                 "GSL roots + independent sign sampling of intervals",
                 [=]() -> Outcome {
                     auto gsl_roots = ml::roots_gsl(p);
                     std::vector<double> sorted;
                     for (auto r : gsl_roots) {
                         if (std::fabs(r.imag()) > 1e-5) throw ValidationError("expected real roots");
                         sorted.push_back(r.real());
                     }
                     std::sort(sorted.begin(), sorted.end());
                     std::vector<std::pair<double, double>> intervals;
                     double left = -1e100;
                     bool in = false;
                     // sample within (-inf, r0)
                     for (size_t k = 0; k <= sorted.size(); ++k) {
                         double lo = (k == 0) ? sorted.front() - 10.0 : sorted[k - 1];
                         double hi = (k == sorted.size()) ? sorted.back() + 10.0 : sorted[k];
                         double mid = (k == 0) ? lo : (k == sorted.size() ? hi : (lo + hi) / 2);
                         bool val = sat(mid);
                         if (val && !in) {
                             left = (k == 0) ? -1e100 : sorted[k - 1];
                             in = true;
                         }
                         if (!val && in) {
                             intervals.push_back({left, sorted[k - 1]});
                             in = false;
                         }
                     }
                     if (in) intervals.push_back({left, 1e100});
                     // Validate membership on comprehensive test points
                     auto contains = [&](double x) {
                         for (auto& iv : intervals)
                             if (x > iv.first - 1e-9 && x < iv.second + 1e-9) return true;
                         return false;
                     };
                     for (int k = -60; k <= 60; ++k) {
                         double x = k * 0.25;
                         if (std::fabs(ml::poly_eval_real(p, x)) < 1e-9) {
                             if (op == 1 || op == 3) check_true(contains(x), "inclusive boundary missing");
                         } else {
                             check_true(contains(x) == sat(x), "interval membership mismatch at sample");
                         }
                     }
                     std::string out;
                     for (auto& iv : intervals) out += "(" + fmt(iv.first) + "," + fmt(iv.second) + ") ";
                     return {out, "interval sign sampling"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string ineq = (op == 0 ? "> 0" : op == 1 ? ">= 0" : op == 2 ? "< 0" : "<= 0");
                     harness::cjson ex = harness::cjson::array();
                     int n = (int)roots.size();
                     bool want_pos = (op == 0 || op == 1);
                     bool open = (op == 0 || op == 2);
                     for (int k = 0; k <= n; ++k) {
                         int sign = (lead > 0 ? 1 : -1);
                         if ((n - k) % 2 != 0) sign = -sign;
                         bool sat_interval = want_pos ? (sign > 0) : (sign < 0);
                         if (!sat_interval) continue;
                         bool lo_open = (k == 0) ? true : open;
                         bool hi_open = (k == n) ? true : open;
                         std::string lo = (k == 0) ? "-inf" : harness::num_str(roots[k - 1]);
                         std::string hi = (k == n) ? "inf" : harness::num_str(roots[k]);
                         std::string iv = std::string(lo_open ? "(" : "[") + lo + "," + hi +
                                          (hi_open ? ")" : "]");
                         ex.push_back(iv);
                     }
                     return harness::make_problem_contract("A1.7_polynomial_inequalities", harness::calc_problem(real_poly_expr(p) + " " + ineq, "auto"), ex.dump(), "interval_set", 1e-6, 1e-6);
                 });
    });

    // A1.8 systems of equations: 15 linear exact
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a1-8-" + std::to_string(i));
        long a = rng.uniform_int(-4, 4), b = rng.uniform_int(-4, 4);
        long c = rng.uniform_int(-4, 4), d = rng.uniform_int(-4, 4);
        if (a == 0) a = 1;
        if (d == 0) d = 2;
        long det = a * d - b * c;
        if (det == 0) { c += 1; det = a * d - b * c; }
        long e = rng.uniform_int(-5, 5), f = rng.uniform_int(-5, 5);
        mpq_class x = (mpq_class(e) * d - mpq_class(b) * f) / mpq_class(det);
        mpq_class y = (mpq_class(a) * f - mpq_class(e) * c) / mpq_class(det);
        std::string inp = std::to_string(a) + "x+" + std::to_string(b) + "y=" + std::to_string(e) +
                          "; " + std::to_string(c) + "x+" + std::to_string(d) + "y=" + std::to_string(f);
        std::string exp = "x=" + fraction_str(x) + ", y=" + fraction_str(y);
        add_alg1("A1.8_systems_of_equations", "intermediate",
                 "Solve 2x2 linear systems exactly via GMP rational arithmetic",
                 inp, exp, "exact back-substitution into both equations",
                 [=]() -> Outcome {
                     check_true(mpq_class(a) * x + mpq_class(b) * y == mpq_class(e), "eq1 failed");
                     check_true(mpq_class(c) * x + mpq_class(d) * y == mpq_class(f), "eq2 failed");
                     return {"x=" + fraction_str(x) + ", y=" + fraction_str(y), "GMP exact substitution"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq1 = linear2_expr((double)a, "x", (double)b, "y") + " = " +
                                       harness::num_str((double)e);
                     std::string eq2 = linear2_expr((double)c, "x", (double)d, "y") + " = " +
                                       harness::num_str((double)f);
                     std::string sys = "solve_system([" + eq1 + ", " + eq2 + "],[x,y])";
                     harness::cjson ex = harness::cjson::object();
                     ex["x"] = x.get_d();
                     ex["y"] = y.get_d();
                     return harness::make_problem_contract("A1.8_systems_of_equations", harness::calc_problem(sys, "auto"), ex.dump(), "named_values", 1e-6, 1e-6);
                 });
    });
}

// A2: Advanced polynomial equations (140 tests)
void register_A2() {
    // A2.1 cubic 25
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a2-1-" + std::to_string(i));
        std::vector<Cplx> roots;
        int r1 = rng.uniform_int(-4, 4), r2 = rng.uniform_int(-4, 4), r3 = rng.uniform_int(-4, 4);
        if (i % 3 == 0) {
            int a = rng.uniform_int(-3, 3), b = rng.uniform_int(1, 3);
            roots = {Cplx(r1, 0), Cplx(a, b), Cplx(a, -b)};
        } else {
            roots = {Cplx(r1, 0), Cplx(r2, 0), Cplx(r3, 0)};
        }
        double lead = (i % 4 == 0 ? -1.0 : 1.0);
        auto p = poly_from_complex_roots_real(roots, lead);
        std::string inp = "cubic x^3 + ... (coefficients " + fmt(p[0]) + "," + fmt(p[1]) + "," +
                          fmt(p[2]) + "," + fmt(p[3]) + ")";
        add_alg1("A2.1_cubic_equations", i % 3 == 0 ? "advanced" : "intermediate",
                 "Solve cubic equations with real or complex conjugate roots",
                 inp, "three roots counted with multiplicity",
                 "GSL roots + polynomial residual + Vieta identities",
                 [=]() -> Outcome {
                     auto rr = ml::roots_gsl(p);
                     ml::check_poly_roots_real(p, rr, 1e-6);
                     check_vieta_real(p, rr, 1e-5);
                     return {"cubic roots=" + std::to_string(rr.size()), "residual + Vieta"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string act = (i % 3 == 0) ? "solve_complex" : "auto";
                     return harness::make_problem_contract("A2.1_cubic_equations", harness::calc_problem(real_poly_expr(p) + " = 0", act), complex_roots_json(roots).dump(), "root_set", 2e-5, 1e-5);
                 });
    });
    // A2.2 quartic 25
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a2-2-" + std::to_string(i));
        std::vector<Cplx> roots;
        if (i % 4 == 0) {
            int a = rng.uniform_int(-3, 3), b = rng.uniform_int(1, 3);
            roots = {Cplx(a, b), Cplx(a, -b), Cplx(-a, b), Cplx(-a, -b)};
        } else {
            while (roots.size() < 4) {
                int r = rng.uniform_int(-4, 4);
                Cplx z(r, 0);
                bool dup = false;
                for (auto q : roots) if (std::abs(q - z) < 0.5) dup = true;
                if (!dup) roots.push_back(z);
            }
        }
        double lead = (i % 3 == 0 ? 2.0 : 1.0);
        auto p = poly_from_complex_roots_real(roots, lead);
        add_alg1("A2.2_quartic_equations", i % 4 == 0 ? "advanced" : "intermediate",
                 "Solve quartic equations with mixed real and complex roots",
                 "quartic degree 4 coefficients " + fmt(p[0]) + ".." + fmt(p[4]),
                 "four roots", "GSL roots + residual + Vieta",
                 [=]() -> Outcome {
                     auto rr = ml::roots_gsl(p);
                     ml::check_poly_roots_real(p, rr, 2e-5);
                     check_vieta_real(p, rr, 2e-4);
                     return {"quartic roots=" + std::to_string(rr.size()), "residual + Vieta"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string act = (i % 4 == 0) ? "solve_complex" : "auto";
                     return harness::make_problem_contract("A2.2_quartic_equations", harness::calc_problem(real_poly_expr(p) + " = 0", act), complex_roots_json(roots).dump(), "root_set", 5e-5, 2e-5, false);
                 });
    });
    // A2.3 higher degree 25
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a2-3-" + std::to_string(i));
        int deg = rng.uniform_int(5, 8);
        std::vector<double> roots;
        while ((int)roots.size() < deg) {
            int r = rng.uniform_int(-5, 5);
            if (std::find(roots.begin(), roots.end(), double(r)) == roots.end()) roots.push_back(r);
        }
        auto p = poly_from_real_roots(roots, 1.0);
        add_alg1("A2.3_higher_degree_polynomials", "advanced",
                 "Solve degree 5-8 polynomial equations",
                 "degree " + std::to_string(deg) + " monic polynomial",
                 std::to_string(deg) + " roots", "GSL residual + Vieta",
                 [=]() -> Outcome {
                     auto rr = ml::roots_gsl(p);
                     ml::check_poly_roots_real(p, rr, 1e-4);
                     check_vieta_real(p, rr, 1e-3);
                     return {"roots=" + std::to_string(rr.size()), "residual + Vieta"};
                 },
                 [=]() -> harness::ProblemContract {
                     harness::cjson ex = harness::cjson::array();
                     for (double r : roots) ex.push_back(r);
                     return harness::make_problem_contract("A2.3_higher_degree_polynomials", harness::calc_problem(real_poly_expr(p) + " = 0", "auto"), ex.dump(), "root_set", 5e-5, 2e-5);
                 });
    });
    // A2.4 repeated roots and multiplicity 25
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-a2-4-" + std::to_string(i));
        int mult = rng.uniform_int(2, 4);
        int r = rng.uniform_int(-3, 3);
        std::vector<Cplx> roots;
        for (int k = 0; k < mult; ++k) roots.push_back(Cplx(r, 0));
        int extra = rng.uniform_int(1, 2);
        for (int k = 0; k < extra; ++k) {
            int rr = rng.uniform_int(-4, 4);
            if (rr == r) rr += 3;
            roots.push_back(Cplx(rr, 0));
        }
        auto p = poly_from_complex_roots_real(roots, 1.0);
        add_alg1("A2.4_repeated_roots_multiplicity", "edge",
                 "Detect repeated roots and their algebraic multiplicities",
                 "polynomial with root " + std::to_string(r) + " of multiplicity " + std::to_string(mult),
                 "distinct roots with multiplicities", "GSL roots clustered + residual + multiplicity count",
                 [=]() -> Outcome {
                     auto rr = ml::roots_gsl(p);
                     ml::check_poly_roots_real(p, rr, 1e-3);
                     int cnt = count_near(rr, Cplx(r, 0), 5e-2);
                     check_true(cnt == mult, "multiplicity count mismatch: got " + std::to_string(cnt) +
                                                ", expected " + std::to_string(mult));
                     return {"root " + std::to_string(r) + " multiplicity=" + std::to_string(cnt),
                             "root clustering + residual"};
                 },
                 [=]() -> harness::ProblemContract {
                     return harness::make_problem_contract("A2.4_repeated_roots_multiplicity", harness::calc_problem(real_poly_expr(p), "factor"), harness::cjson(factored_real_from_roots(roots)).dump(), "symbolic", 1e-6, 1e-6);
                 });
    });
    // A2.5 polynomial factorization 20
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a2-5-" + std::to_string(i));
        std::vector<Cplx> roots;
        int deg = rng.uniform_int(4, 6);
        while ((int)roots.size() < deg) {
            int r = rng.uniform_int(-4, 4);
            if (i % 3 == 0 && roots.size() + 2 <= (size_t)deg) {
                int b = rng.uniform_int(1, 3);
                roots.push_back(Cplx(r, b));
                roots.push_back(Cplx(r, -b));
            } else {
                Cplx z(r, 0);
                bool dup = false;
                for (auto q : roots) if (std::abs(q - z) < 0.5) dup = true;
                if (!dup) roots.push_back(z);
            }
        }
        auto p = poly_from_complex_roots_real(roots, 1.0);
        add_alg1("A2.5_polynomial_factorization", "intermediate",
                 "Factor real polynomials into linear/quadratic irreducible factors",
                 "degree " + std::to_string(deg) + " polynomial", "factor product equals input",
                 "GSL root factorization + coefficient reconstruction",
                 [=]() -> Outcome {
                     auto rr = ml::roots_gsl(p);
                     std::vector<double> rebuilt = {1.0};
                     int factors = 0;
                     std::vector<bool> used(rr.size(), false);
                     for (size_t k = 0; k < rr.size(); ++k) {
                         if (used[k]) continue;
                         if (std::fabs(rr[k].imag()) < 1e-5) {
                             rebuilt = ml::poly_mul_real(rebuilt, {-rr[k].real(), 1.0});
                             used[k] = true;
                             ++factors;
                         } else {
                             size_t mate = rr.size();
                             for (size_t j = k + 1; j < rr.size(); ++j)
                                 if (std::fabs(rr[j].imag() + rr[k].imag()) < 1e-4 &&
                                     std::fabs(rr[j].real() - rr[k].real()) < 1e-4) { mate = j; break; }
                             check_true(mate < rr.size(), "conjugate root not found");
                             used[mate] = true;
                             used[k] = true;
                             double b = rr[k].real(), c = std::norm(rr[k]);
                             rebuilt = ml::poly_mul_real(rebuilt, {c, -2 * b, 1.0});
                             ++factors;
                         }
                     }
                     check_true(rebuilt.size() == p.size(), "factor degree mismatch");
                     for (size_t j = 0; j < p.size(); ++j)
                         check_close(rebuilt[j], p[j], 1e-3, "reconstructed factor coefficient");
                     return {"factors=" + std::to_string(factors), "coefficient reconstruction"};
                 },
                 [=]() -> harness::ProblemContract {
                     return harness::make_problem_contract("A2.5_polynomial_factorization", harness::calc_problem(real_poly_expr(p), "factor"), harness::cjson(real_poly_expr(p)).dump(), "symbolic", 1e-5, 1e-5);
                 });
    });
    // A2.6 complex roots 20
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a2-6-" + std::to_string(i));
        int a = rng.uniform_int(-3, 3), b = rng.uniform_int(1, 4);
        int realroot = rng.uniform_int(-4, 4);
        std::vector<Cplx> roots = {Cplx(a, b), Cplx(a, -b), Cplx(realroot, 0)};
        auto p = poly_from_complex_roots_real(roots, 1.0);
        add_alg1("A2.6_complex_roots", i % 2 ? "advanced" : "intermediate",
                 "Solve polynomials with non-real conjugate roots",
                 "polynomial with expected complex pair " + std::to_string(a) + "+/-" + std::to_string(b) + "i",
                 "complex conjugate pair + real root", "GSL roots + conjugate symmetry + residual",
                 [=]() -> Outcome {
                     auto rr = ml::roots_gsl(p);
                     ml::check_poly_roots_real(p, rr, 1e-6);
                     check_true(count_near(rr, Cplx(a, b), 1e-4) == 1 &&
                                count_near(rr, Cplx(a, -b), 1e-4) == 1, "conjugate pair missing");
                     return {"conjugate pair verified", "GSL residual + conjugate check"};
                 },
                 [=]() -> harness::ProblemContract {
                     return harness::make_problem_contract("A2.6_complex_roots", harness::calc_problem(real_poly_expr(p) + " = 0", "solve_complex"), complex_roots_json(roots).dump(), "root_set", 1e-5, 1e-5);
                 });
    });
}

// A3: Complex numbers (120 tests)
void register_A3() {
    // A3.1 complex arithmetic 30
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a3-1-" + std::to_string(i));
        Cplx a(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        Cplx b(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        if (std::abs(b) < 1e-9) b = Cplx(2, -1);
        add_alg1("A3.1_complex_arithmetic", "easy",
                 "Complex arithmetic identities",
                 "a=" + std::to_string(a.real()) + "+" + std::to_string(a.imag()) + "i, b=" +
                     std::to_string(b.real()) + "+" + std::to_string(b.imag()) + "i",
                 "sum/product/quotient identities", "algebraic field identities",
                 [=]() -> Outcome {
                     Cplx sum = a + b, diff = a - b, prod = a * b, quot = a / b;
                     check_true(std::abs((sum - b) - a) < 1e-10, "addition inverse");
                     check_true(std::abs((diff + b) - a) < 1e-10, "subtraction inverse");
                     check_true(std::abs((quot * b) - a) < 1e-10, "division inverse");
                     check_true(std::abs(prod - b * a) < 1e-10, "multiplication commutativity");
                     return {"|a*b|=" + fmt(std::abs(prod)) + ", |a/b|=" + fmt(std::abs(quot)),
                             "field identities"};
                 },
                 [=]() -> harness::ProblemContract {
                     Cplx prod = a * b;
                     harness::cjson ex = harness::cjson::array();
                     ex.push_back(harness::cjson::array({prod.real(), prod.imag()}));
                     return harness::make_problem_contract("A3.1_complex_arithmetic", harness::calc_problem(complex_literal(a) + "*" + complex_literal(b), "auto"), ex.dump(), "root_set", 1e-6, 1e-6);
                 });
    });
    // A3.2 complex polynomial equations 20
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("alg-a3-2-" + std::to_string(i));
        std::vector<Cplx> roots;
        int deg = rng.uniform_int(2, 4);
        for (int k = 0; k < deg; ++k)
            roots.push_back(Cplx(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3)));
        auto p = cpoly_from_roots(roots, Cplx(1, 0));
        add_alg1("A3.2_complex_polynomial_equations", "advanced",
                 "Solve polynomial equations with complex coefficients",
                 "degree " + std::to_string(deg) + " complex polynomial", "all complex roots",
                 "Eigen companion-matrix roots + residual",
                 [=]() -> Outcome {
                     auto rr = ml::roots_eigen_complex(p);
                     ml::check_poly_roots_complex(p, rr, 1e-5);
                     return {"complex roots=" + std::to_string(rr.size()), "residual"};
                 },
                 [=]() -> harness::ProblemContract {
                     return harness::make_problem_contract("A3.2_complex_polynomial_equations", harness::calc_problem(complex_poly_expr(p) + " = 0", "solve_complex"), complex_roots_json(roots).dump(), "root_set", 1e-4, 1e-4, false);
                 });
    });
    // A3.3 conjugate polar modulus 25
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a3-3-" + std::to_string(i));
        Cplx z(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        if (i == 0) z = Cplx(3, 0);
        if (i == 1) z = Cplx(0, -4);
        add_alg1("A3.3_conjugate_polar_modulus", "easy",
                 "Complex conjugate, modulus and polar representation",
                 "z=" + std::to_string(z.real()) + "+" + std::to_string(z.imag()) + "i",
                 "r, theta, conjugate", "Modulus/conjugation/polar reconstruction identities",
                 [=]() -> Outcome {
                     double r = std::abs(z), th = std::arg(z);
                     Cplx pol = std::polar(r, th);
                     check_close(std::abs(z * std::conj(z)), r * r, 1e-9, "z*conj(z)=|z|^2");
                     check_true(std::abs(pol - z) < 1e-9 * std::max(1.0, r), "polar reconstruction");
                     check_close(std::abs(std::conj(z)), r, 1e-9, "|conj z|=|z|");
                     return {"r=" + fmt(r) + ", theta=" + fmt(th), "polar identities"};
                 },
                 [=]() -> harness::ProblemContract {
                     double r = std::abs(z);
                     harness::cjson ex = harness::cjson::array();
                     ex.push_back(harness::cjson::array({r, 0.0}));
                     return harness::make_problem_contract("A3.3_conjugate_polar_modulus", harness::calc_problem("abs(" + complex_literal(z) + ")", "auto"), ex.dump(), "root_set", 1e-6, 1e-6);
                 });
    });
    // A3.4 roots of unity 20
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        int n = 3 + (i % 10);
        int k = i % n;
        std::vector<double> p(n + 1, 0.0);
        p[0] = -1.0;
        p[n] = 1.0;
        add_alg1("A3.4_roots_of_unity", i % 3 == 0 ? "advanced" : "intermediate",
                 "Roots of unity and their sum/product invariants",
                 "z^" + std::to_string(n) + " - 1 = 0, index k=" + std::to_string(k),
                 "unit modulus roots with sum 0 and product sign invariant",
                 "GSL roots + Euler formula + invariants",
                 [=]() -> Outcome {
                     auto rr = ml::roots_gsl(p);
                     check_true(rr.size() == (size_t)n, "root count");
                     Cplx sum(0, 0); Cplx prod(1, 0);
                     for (auto r : rr) {
                         check_close(std::abs(r), 1.0, 1e-6, "unit modulus");
                         check_true(std::abs(std::pow(r, n) - Cplx(1, 0)) < 1e-5, "z^n=1");
                         sum += r; prod *= r;
                     }
                     check_true(std::abs(sum) < 1e-5, "sum of roots is zero");
                     Cplx eprod = (n % 2 == 0) ? Cplx(-1, 0) : Cplx(1, 0);
                     check_true(std::abs(prod - eprod) < 1e-4, "product invariant");
                     Cplx z = std::polar(1.0, 2.0 * boost::math::constants::pi<double>() * k / n);
                     check_true(std::abs(std::pow(z, n) - Cplx(1, 0)) < 1e-9, "Euler root residual");
                     return {"modulus=1, n=" + std::to_string(n), "GSL + invariants"};
                 },
                 [=]() -> harness::ProblemContract {
                     double theta = 2.0 * boost::math::constants::pi<double>() * k / n;
                     harness::cjson ex = harness::cjson::array();
                     ex.push_back(harness::cjson::array({std::cos(theta), std::sin(theta)}));
                     std::string expr = "exp(i*2*pi*" + std::to_string(k) + "/" +
                                        std::to_string(n) + ")";
                     return harness::make_problem_contract("A3.4_roots_of_unity", harness::calc_problem(expr, "auto"), ex.dump(), "root_set", 1e-6, 1e-6);
                 });
    });
    // A3.5 complex exp log Euler 25
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-a3-5-" + std::to_string(i));
        double th = rng.uniform_real(-3.0, 3.0);
        double a = rng.uniform_real(0.3, 2.5), b = rng.uniform_real(-2.0, 2.0);
        add_alg1("A3.5_complex_exp_log_euler", i % 4 == 0 ? "advanced" : "intermediate",
                 "Euler formula, complex exponential and principal logarithm",
                 "theta=" + fmt(th) + ", z=" + fmt(a) + "+" + fmt(b) + "i",
                 "exp(i theta)=cos+i sin, log and exp inverse identities",
                 "complex identities and principal branch checks",
                 [=]() -> Outcome {
                     Cplx e = std::exp(Cplx(0, th));
                     check_true(std::abs(e - Cplx(std::cos(th), std::sin(th))) < 1e-12, "Euler formula");
                     Cplx z(a, b), w = std::log(z);
                     check_true(std::abs(std::exp(w) - z) < 1e-10, "exp(log z)=z");
                     check_true(std::fabs(w.imag()) <= boost::math::constants::pi<double>() + 1e-12,
                                "principal argument range");
                     Cplx p = std::pow(z, Cplx(2, 0));
                     check_true(std::abs(p - z * z) < 1e-9, "complex pow");
                     return {"|exp(i*theta)|=" + fmt(std::abs(e)), "Euler + log branch checks"};
                 },
                 [=]() -> harness::ProblemContract {
                     harness::cjson ex = harness::cjson::array();
                     ex.push_back(harness::cjson::array({std::cos(th), std::sin(th)}));
                     return harness::make_problem_contract("A3.5_complex_exp_log_euler", harness::calc_problem("exp(i*" + harness::num_str(th) + ")", "auto"), ex.dump(), "root_set", 1e-6, 1e-6);
                 });
    });
}

// A4: Transcendental equations (100 tests)
void register_A4() {
    auto solve_bisect = [](const std::function<double(double)>& f, double lo, double hi,
                           double expected, double* root_out) {
        boost::math::uintmax_t maxit = 200;
        auto r = boost::math::tools::toms748_solve(f, lo, hi, boost::math::tools::eps_tolerance<double>(60), maxit);
        double root = (r.first + r.second) / 2;
        check_close(root, expected, 1e-5, "root near constructed solution");
        check_true(std::fabs(f(root)) < 1e-5, "residual too large");
        *root_out = root;
    };

    // A4.1 exponential equations 20
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a4-1-" + std::to_string(i));
        double b = rng.uniform_real(0.5, 2.0);
        double x0 = rng.uniform_real(-1.0, 1.0);
        double c = rng.uniform_real(-1.0, 1.0);
        double a = rng.uniform_real(0.5, 2.0);
        double d = a * std::exp(b * x0 + c);
        auto f = [=](double x) { return a * std::exp(b * x + c) - d; };
        add_alg1("A4.1_exponential_equations", "intermediate",
                 "Solve exponential equations using bracketing root finding",
                 fmt(a) + "*exp(" + fmt(b) + "x+" + fmt(c) + ")=" + fmt(d),
                 "x=" + fmt(x0), "Boost toms748 root + residual check",
                 [=]() -> Outcome {
                     double root = 0;
                     solve_bisect(f, x0 - 3.0, x0 + 3.0, x0, &root);
                     return {"x=" + fmt(root), "residual"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq = harness::num_str(a) + "*exp(" + linear_expr(b, c) +
                                      ") = " + harness::num_str(d);
                     harness::cjson ex = harness::cjson::array();
                     ex.push_back(x0);
                     return harness::make_problem_contract("A4.1_exponential_equations", harness::calc_problem(eq, "auto"), ex.dump(), "root_set", 1e-5, 1e-5);
                 });
    });
    // A4.2 logarithmic equations 20
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a4-2-" + std::to_string(i));
        double b = rng.uniform_real(-2.0, 2.0);
        if (std::fabs(b) < 0.2) b = 1.0;
        double x0 = rng.uniform_real(-1.0, 1.5);
        double c = 2.0 - b * x0 + rng.uniform_real(0.1, 1.0);
        double a = rng.uniform_real(0.5, 2.0);
        double d = a * std::log(b * x0 + c);
        auto f = [=](double x) { return a * std::log(b * x + c) - d; };
        add_alg1("A4.2_logarithmic_equations", "intermediate",
                 "Solve logarithmic equations with domain constraint",
                 fmt(a) + "*ln(" + fmt(b) + "x+" + fmt(c) + ")=" + fmt(d),
                 "x=" + fmt(x0), "Boost root finder + arguments positive",
                 [=]() -> Outcome {
                     double root = 0;
                     solve_bisect(f, x0 - 0.5, x0 + 0.8, x0, &root);
                     check_true(b * root + c > 0, "log argument domain");
                     return {"x=" + fmt(root), "residual + domain"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq = harness::num_str(a) + "*ln(" + linear_expr(b, c) +
                                      ") = " + harness::num_str(d);
                     harness::cjson ex = harness::cjson::array();
                     ex.push_back(x0);
                     return harness::make_problem_contract("A4.2_logarithmic_equations", harness::calc_problem(eq, "auto"), ex.dump(), "root_set", 1e-5, 1e-5);
                 });
    });
    // A4.3 trigonometric equations 20
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a4-3-" + std::to_string(i));
        double a = rng.uniform_real(0.4, 1.2), b = rng.uniform_real(-0.6, 0.6);
        double x0 = rng.uniform_real(-0.7, 0.7);
        double c = std::sin(a * x0 + b);
        auto f = [=](double x) { return std::sin(a * x + b) - c; };
        add_alg1("A4.3_trigonometric_equations", "intermediate",
                 "Solve trigonometric equations on a monotone branch",
                 "sin(" + fmt(a) + "x+" + fmt(b) + ")=" + fmt(c),
                 "principal root x=" + fmt(x0), "Boost root finder + residual on branch",
                 [=]() -> Outcome {
                     double root = 0;
                     solve_bisect(f, x0 - 0.5, x0 + 0.5, x0, &root);
                     return {"x=" + fmt(root), "sin residual"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq = "sin(" + linear_expr(a, b) + ") - " + harness::num_str(c);
                     std::string req = "nsolve(" + eq + ",x," + harness::num_str(x0 - 0.25) +
                                       "," + harness::num_str(x0 + 0.25) + ")";
                     harness::cjson ex = harness::cjson::array();
                     ex.push_back(x0);
                     return harness::make_problem_contract("A4.3_trigonometric_equations", harness::calc_problem(req, "auto", true), ex.dump(), "root_set", 1e-5, 1e-5, false, true);
                 });
    });
    // A4.4 inverse trig 10
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a4-4-" + std::to_string(i));
        double a = rng.uniform_real(0.3, 0.8), b = rng.uniform_real(-0.2, 0.2);
        double x0 = rng.uniform_real(-0.6, 0.6);
        if (std::fabs(a * x0 + b) >= 0.9) x0 = 0.1;
        double c = std::asin(a * x0 + b);
        auto f = [=](double x) { return std::asin(a * x + b) - c; };
        add_alg1("A4.4_inverse_trigonometric", "intermediate",
                 "Solve inverse-trigonometric equations",
                 "asin(" + fmt(a) + "x+" + fmt(b) + ")=" + fmt(c),
                 "x=" + fmt(x0), "Boost root finder + range constraint",
                 [=]() -> Outcome {
                     double root = 0;
                     solve_bisect(f, -0.95, 0.95, x0, &root);
                     double arg = a * root + b;
                     check_true(arg >= -1.0 && arg <= 1.0, "asin domain");
                     return {"x=" + fmt(root), "residual + domain"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq = "asin(" + linear_expr(a, b) + ") = " + harness::num_str(c);
                     harness::cjson ex = harness::cjson::array();
                     ex.push_back(x0);
                     return harness::make_problem_contract("A4.4_inverse_trigonometric", harness::calc_problem(eq, "auto"), ex.dump(), "root_set", 1e-5, 1e-5);
                 });
    });
    // A4.5 hyperbolic 15
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a4-5-" + std::to_string(i));
        double a = rng.uniform_real(0.4, 1.5);
        double x0 = rng.uniform_real(-1.0, 1.0);
        int kind = i % 3;
        double c; std::function<double(double)> f;
        if (kind == 0) {
            c = std::sinh(a * x0);
            f = [=](double x) { return std::sinh(a * x) - c; };
        } else if (kind == 1) {
            x0 = std::fabs(x0) + 0.2;
            c = std::cosh(a * x0);
            f = [=](double x) { return std::cosh(a * x) - c; };
        } else {
            c = std::tanh(a * x0);
            f = [=](double x) { return std::tanh(a * x) - c; };
        }
        std::string fn = kind == 0 ? "sinh" : (kind == 1 ? "cosh" : "tanh");
        add_alg1("A4.5_hyperbolic_equations", "intermediate",
                 "Solve hyperbolic equations",
                 fn + "(" + fmt(a) + "x)=" + fmt(c),
                 "x=" + fmt(x0), "Boost root finder + residual",
                 [=]() -> Outcome {
                     double root = 0;
                     if (kind == 1) solve_bisect(f, 0.0, x0 + 2.0, x0, &root);
                     else solve_bisect(f, x0 - 2.0, x0 + 2.0, x0, &root);
                     return {"x=" + fmt(root), "hyperbolic residual"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string eq = fn + "(" + harness::num_str(a) + "*x) = " +
                                      harness::num_str(c);
                     harness::cjson ex = harness::cjson::array();
                     ex.push_back(x0);
                     if (kind == 1) ex.push_back(-x0);
                     return harness::make_problem_contract("A4.5_hyperbolic_equations", harness::calc_problem(eq, "auto"), ex.dump(), "root_set", 1e-5, 1e-5);
                 });
    });
    // A4.6 mixed transcendental 15
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a4-6-" + std::to_string(i));
        double a = rng.uniform_real(0.3, 1.3), b = rng.uniform_real(0.5, 1.5);
        double x0 = rng.uniform_real(0.3, 1.2);
        int kind = i % 3;
        double c; std::function<double(double)> f;
        if (kind == 0) {
            c = std::log(std::exp(a * x0) + b);
            f = [=](double x) { return std::log(std::exp(a * x) + b) - c; };
        } else if (kind == 1) {
            c = x0 + std::log(a * x0 + b);
            f = [=](double x) { return x + std::log(a * x + b) - c; };
        } else {
            c = std::exp(a * x0) + b * x0;
            f = [=](double x) { return std::exp(a * x) + b * x - c; };
        }
        add_alg1("A4.6_mixed_transcendental", "advanced",
                 "Solve mixed exponential/logarithmic/linear equations",
                 "mixed monotone equation, x0=" + fmt(x0),
                 "x=" + fmt(x0), "Boost root finder + residual",
                 [=]() -> Outcome {
                     double root = 0;
                     solve_bisect(f, x0 - 0.5, x0 + 0.6, x0, &root);
                     return {"x=" + fmt(root), "mixed residual"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string lhs;
                     if (kind == 0)
                         lhs = "ln(exp(" + harness::num_str(a) + "*x)+" +
                               harness::num_str(b) + ")";
                     else if (kind == 1)
                         lhs = "x+ln(" + linear_expr(a, b) + ")";
                     else
                         lhs = "exp(" + harness::num_str(a) + "*x)+" +
                               harness::num_str(b) + "*x";
                     std::string req = "nsolve((" + lhs + ")-(" + harness::num_str(c) +
                                       "),x," + harness::num_str(x0 - 0.5) + "," +
                                       harness::num_str(x0 + 0.6) + ")";
                     harness::cjson ex = harness::cjson::array();
                     ex.push_back(x0);
                     return harness::make_problem_contract("A4.6_mixed_transcendental", harness::calc_problem(req, "auto", true), ex.dump(), "root_set", 1e-5, 1e-5, false, true);
                 });
    });
}

} // namespace

void register_algebra_a1a4() {
    register_A1();
    register_A2();
    register_A3();
    register_A4();
}
