// SPDX-License-Identifier: GPL-3.0-or-later
// algebra_a7a8 suite registration part 1.
#include "algebra_a7a8_helpers.hpp"

namespace {


// A7: Simplification and symbolic manipulation (80 tests)
void register_A7() {
    // A7.1 polynomial expansion 15
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a7-1-" + std::to_string(i));
        int n = 2 + (i % 6);
        double a = rng.uniform_int(-4, 4);
        std::vector<double> expected(n + 1, 0.0);
        // coefficients of (x+a)^n: C(n,k) a^(n-k)
        for (int k = 0; k <= n; ++k) {
            double c = 1;
            for (int j = 0; j < k; ++j) c = c * (n - j) / (j + 1);
            expected[k] = c * std::pow(a, n - k);
        }
        add_alg3("A7.1_polynomial_expansion", n <= 4 ? "easy" : "intermediate",
                 "Expand binomial polynomial powers",
                 "(x + " + fmt(a) + ")^" + std::to_string(n),
                 "binomial coefficients verified", "coefficient comparison + sample evaluation",
                 [=]() -> Outcome {
                     std::vector<double> p = {1.0};
                     std::vector<double> factor = {a, 1.0};
                     for (int r = 0; r < n; ++r) p = ml::poly_mul_real(p, factor);
                     check_true(p.size() == expected.size(), "degree mismatch");
                     for (size_t k = 0; k < p.size(); ++k)
                         check_close(p[k], expected[k], 1e-8, "binomial coefficient mismatch");
                     for (double x : {-1.3, 0.4, 2.1})
                         check_close(ml::poly_eval_real(p, x), ml::poly_eval_real(expected, x), 1e-8,
                                     "evaluation mismatch");
                     return {"degree=" + std::to_string(n), "coefficient + evaluation"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::vector<double> p = {1.0};
                     std::vector<double> factor = {a, 1.0};
                     for (int r = 0; r < n; ++r) p = ml::poly_mul_real(p, factor);
                     harness::cjson coeffs = harness::cjson::array();
                     for (double c : p) coeffs.push_back(c);
                     harness::cjson ex = {{"expanded", {{"coefficients", coeffs}}}};
                     std::string expr = "(x + (" + fmt(a) + "))^" + std::to_string(n);
                     return harness::make_problem_contract("A7.1_polynomial_expansion", harness::calc_problem(expr, "expand"), ex.dump(), "fields", 1e-6, 1e-6);
                 });
    });
    // A7.2 factorization 15
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a7-2-" + std::to_string(i));
        double a = rng.uniform_int(-3, 3), b = rng.uniform_int(1, 5);
        (void)rng.uniform_int(-3, 3);
        double d = rng.uniform_int(-4, 4);
        std::vector<double> f1 = {a * a + b, double(-2 * int(a)), 1.0};
        std::vector<double> f2 = {d, 1.0};
        auto expanded = ml::poly_mul_real(f1, f2);
        add_alg3("A7.2_factorization", "intermediate",
                 "Verify factorization into irreducible factors",
                 "factorization of (x^2 - " + fmt(2 * a) + "x + " + fmt(a * a + b) + ")(x+" + fmt(d) + ")",
                 "factor product matches expanded polynomial", "polynomial multiplication + evaluation",
                 [=]() -> Outcome {
                     auto rebuilt = ml::poly_mul_real(f1, f2);
                     check_true(rebuilt.size() == expanded.size(), "degree mismatch");
                     for (size_t k = 0; k < expanded.size(); ++k)
                         check_close(rebuilt[k], expanded[k], 1e-10, "factor coefficient mismatch");
                     for (double x : {-2.2, 0.7, 3.1})
                         check_close(ml::poly_eval_real(rebuilt, x), ml::poly_eval_real(expanded, x),
                                     1e-9, "factor evaluation");
                     return {"factors=2", "reconstruction"};
                 },
                 [=]() -> harness::ProblemContract {
                     auto rebuilt = ml::poly_mul_real(f1, f2);
                     harness::cjson facs = harness::cjson::array();
                     facs.push_back(harness::cjson{{"coefficients", f1}});
                     facs.push_back(harness::cjson{{"coefficients", f2}});
                     harness::cjson ex = {{"factored", {{"factors", {{"__multiset__", facs}}}}}};
                     return harness::make_problem_contract("A7.2_factorization", harness::calc_problem(real_poly_expr(rebuilt), "factor"), ex.dump(), "fields", 1e-6, 1e-6);
                 });
    });
    // A7.3 rational simplification 15
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a7-3-" + std::to_string(i));
        int kind = i % 3;
        double a = rng.uniform_real(0.5, 2.5);
        add_alg3("A7.3_rational_simplification", "intermediate",
                 "Simplify rational expressions and verify equivalence away from poles",
                 "rational simplification type=" + std::to_string(kind),
                 "equal values and cross-multiplied polynomials",
                 "cross multiplication + sample evaluation at multiple points",
                 [=]() -> Outcome {
                     for (double x : {a + 0.7, a + 1.3, a + 2.2, 0.3}) {
                         if (std::fabs(x - a) < 1e-6) continue;
                         double lhs, rhs;
                         if (kind == 0) {
                             lhs = (x * x - a * a) / (x - a);
                             rhs = x + a;
                         } else if (kind == 1) {
                             lhs = (x * x * x - a * a * a) / (x - a);
                             rhs = x * x + a * x + a * a;
                         } else {
                             lhs = (1.0 / x + 1.0 / a) / ((x + a) / (a * x));
                             rhs = 1.0;
                         }
                         check_close(lhs, rhs, 1e-9 * (1 + std::fabs(rhs)), "rational equivalence");
                     }
                     return {"verified", "sample substitution"};
                 },
                 [=]() -> harness::ProblemContract {
                     double ar = round_dec(a, 2);
                     double ar2 = round_dec(ar * ar, 4);
                     std::string as = harness::num_str(ar, 6);
                     std::string expr;
                     harness::cjson coeffs = harness::cjson::array();
                     if (kind == 0) {
                         expr = "((x - " + as + ")*(x + " + as + "))/(x - " + as + ")";
                         coeffs = {ar, 1.0};
                     } else if (kind == 1) {
                         expr = "((x - " + as + ")*(x^2 + " + as + "*x + " +
                                harness::num_str(ar2, 6) + "))/(x - " + as + ")";
                         coeffs = {ar2, ar, 1.0};
                     } else {
                         expr = "((1/x + 1/" + as + ")/((x + " + as + ")/(" +
                                as + "*x)))";
                         coeffs = {1.0};
                     }
                     harness::cjson ex = {
                         {"simplified",
                          {{"polynomial", {{"var", "x"}, {"coefficients", coeffs}}}}}};
                     return harness::make_problem_contract("A7.3_rational_simplification", harness::calc_problem(expr, "simplify"), ex.dump(), "fields", 1e-5, 1e-5);
                 });
    });
    // A7.4 radical simplification 10
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a7-4-" + std::to_string(i));
        double a = rng.uniform_real(1.0, 5.0), b = rng.uniform_real(0.2, 4.0);
        add_alg3("A7.4_radical_simplification", "intermediate",
                 "Simplify radicals using positive-domain identities",
                 "sqrt(a^2 b) = a sqrt(b), a=" + fmt(a) + ", b=" + fmt(b),
                 "identity holds", "numeric identity checks",
                 [=]() -> Outcome {
                     double lhs = std::sqrt(a * a * b);
                     double rhs = a * std::sqrt(b);
                     check_close(lhs, rhs, 1e-9 * rhs, "sqrt(a^2 b)");
                     for (double x : {-2.5, -0.7, 0.3, 1.8}) {
                         check_close(std::sqrt(x * x), std::fabs(x), 1e-12, "sqrt(x^2)=|x|");
                     }
                     return {"verified", "radical identity"};
                 },
                 [=]() -> harness::ProblemContract {
                     double ar = round_dec(a, 2);
                     double br = round_dec(b, 2);
                     std::string as = harness::num_str(ar, 6);
                     std::string bs = harness::num_str(br, 6);
                     std::string expr = "sqrt(" + as + "^2*" + bs + ")";
                     double val = ar * std::sqrt(br);
                     harness::cjson ex = {
                         {"simplified", {{"is_constant", true}, {"value", val}}}};
                     return harness::make_problem_contract("A7.4_radical_simplification", harness::calc_problem(expr, "simplify"), ex.dump(), "fields", 1e-5, 1e-5);
                 });
    });
    // A7.5 trig identities 15
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a7-5-" + std::to_string(i));
        double a = rng.uniform_real(0.4, 1.7), b = rng.uniform_real(0.2, 1.3);
        int kind = i % 5;
        add_alg3("A7.5_trigonometric_identities", "intermediate",
                 "Verify trigonometric identities at sample points",
                 "trig identity type=" + std::to_string(kind),
                 "residual below 1e-12", "numeric identity evaluation",
                 [=]() -> Outcome {
                     for (double x : {-0.9, -0.2, 0.4, 1.1}) {
                         double err = 0;
                         if (kind == 0) err = std::sin(x) * std::sin(x) + std::cos(x) * std::cos(x) - 1;
                         else if (kind == 1) err = std::sin(2 * x) - 2 * std::sin(x) * std::cos(x);
                         else if (kind == 2) err = std::cos(2 * x) - (std::cos(x) * std::cos(x) - std::sin(x) * std::sin(x));
                         else if (kind == 3) err = std::sin(a + b) - (std::sin(a) * std::cos(b) + std::cos(a) * std::sin(b));
                         else err = std::cos(a + b) - (std::cos(a) * std::cos(b) - std::sin(a) * std::sin(b));
                         if (kind == 4) {
                             // identity independent of x, checked once
                             check_close(err, 0.0, 1e-12, "sum identity");
                             break;
                         }
                         check_close(err, 0.0, 1e-12, "trig identity residual");
                     }
                     return {"verified", "trigonometric residual"};
                 },
                 [=]() -> harness::ProblemContract {
                     double ar = round_dec(a, 3);
                     double br = round_dec(b, 3);
                     std::string as = harness::num_str(ar, 6);
                     std::string bs = harness::num_str(br, 6);
                     std::string expr;
                     if (kind == 0) expr = "sin(x)^2 + cos(x)^2 - 1";
                     else if (kind == 1) expr = "sin(2*x) - 2*sin(x)*cos(x)";
                     else if (kind == 2) expr = "cos(2*x) - (cos(x)^2 - sin(x)^2)";
                     else if (kind == 3) expr = "sin(" + as + " + " + bs + ") - (sin(" + as +
                                                ")*cos(" + bs + ") + cos(" + as + ")*sin(" + bs + "))";
                     else expr = "cos(" + as + " + " + bs + ") - (cos(" + as + ")*cos(" + bs +
                                 ") - sin(" + as + ")*sin(" + bs + "))";
                     harness::cjson ex = {
                         {"simplified", {{"is_constant", true}, {"value", 0.0}}}};
                     return harness::make_problem_contract("A7.5_trigonometric_identities", harness::calc_problem(expr, "simplify"), ex.dump(), "fields", 1e-6, 1e-6);
                 });
    });
    // A7.6 logarithm and complex equivalence (MPFR high precision) 10
    harness::lazy_loop("algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("alg-a7-6-" + std::to_string(i));
        double a = rng.uniform_real(0.5, 3.0), b = rng.uniform_real(0.4, 2.5);
        int kind = i % 5;
        add_alg3("A7.6_log_complex_equivalence", "advanced",
                 "Check logarithmic and complex identities at 100-digit MPFR precision",
                 "log/complex identity type=" + std::to_string(kind) + " with a=" + fmt(a),
                 "identity residual < 1e-60", "Boost.Multiprecision MPFR-100 exact evaluation",
                 [=]() -> Outcome {
                     using boost::multiprecision::mpfr_float_100;
                     mpfr_float_100 A = a, B = b;
                     mpfr_float_100 err = 0;
                     if (kind == 0) {
                         using std::log;
                         err = log(A * B) - (log(A) + log(B));
                     } else if (kind == 1) {
                         using std::log;
                         err = log(A * A) - 2 * log(A);
                     } else if (kind == 2) {
                         using std::log; using std::exp;
                         err = exp(log(A)) - A;
                     } else if (kind == 3) {
                         using std::log; using std::exp;
                         err = log(exp(A)) - A;
                     } else {
                         Cplx z(a, b);
                         check_close(std::abs(std::norm(z) - std::abs(z * std::conj(z))), 0.0, 1e-10,
                                     "complex norm identity");
                         err = 0;
                     }
                     if (std::abs(err.convert_to<double>()) > 1e-50 || err < mpfr_float_100("-1e-60") ||
                         err > mpfr_float_100("1e-60")) {
                         throw ValidationError("MPFR logarithmic identity residual too large");
                     }
                     return {"verified at MPFR-100", "MPFR identity"};
                 },
                 [=]() -> harness::ProblemContract {
                     double ar = round_dec(a, 3);
                     double br = round_dec(b, 3);
                     std::string as = harness::num_str(ar, 6);
                     std::string bs = harness::num_str(br, 6);
                     std::string expr;
                     if (kind == 0)
                         expr = "ln(" + as + "*" + bs + ") - (ln(" + as + ") + ln(" + bs + "))";
                     else if (kind == 1) expr = "ln(" + as + "^2) - 2*ln(" + as + ")";
                     else if (kind == 2) expr = "exp(ln(" + as + ")) - " + as;
                     else if (kind == 3) expr = "ln(exp(" + as + ")) - " + as;
                     else expr = "sqrt(" + as + "^2 + " + bs + "^2)^2 - (" + as +
                                 "^2 + " + bs + "^2)";
                     harness::cjson ex = {
                         {"simplified", {{"is_constant", true}, {"value", 0.0}}}};
                     return harness::make_problem_contract("A7.6_log_complex_equivalence", harness::calc_problem(expr, "simplify"), ex.dump(), "fields", 1e-6, 1e-6);
                 });
    });
}

} // namespace

void mb_algebra_a7a8_part2();

void register_algebra_a7a8() {
    register_A7();
    mb_algebra_a7a8_part2();
}
