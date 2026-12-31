// SPDX-License-Identifier: GPL-3.0-or-later
// algebra_a1a4 suite registration part 2.
#include "algebra_a1a4_helpers.hpp"

namespace {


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
        std::uintmax_t maxit = 200;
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

void mb_algebra_a1a4_part2() {
    register_A3();
    register_A4();
}

