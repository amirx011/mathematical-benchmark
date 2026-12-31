// SPDX-License-Identifier: GPL-3.0-or-later
// algebra_a7a8 suite registration part 2.
#include "algebra_a7a8_helpers.hpp"

namespace {


// A8: Limits and series (150 tests)
void register_A8() {
    // A8.1 finite limits 30
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("alg-a8-1-" + std::to_string(i));
        int kind = i % 6;
        double a = rng.uniform_real(0.5, 2.0);
        double x0 = (kind == 1 || kind == 2) ? rng.uniform_real(-1.5, 1.5) : 0.0;
        double expected = 0;
        if (kind == 0) expected = 1.0;
        else if (kind == 1) expected = 2 * x0;
        else if (kind == 2) expected = 3 * x0 * x0;
        else if (kind == 4) expected = a * a / 2;
        else expected = a;
        add_alg3("A8.1_finite_limits", kind < 3 ? "easy" : "intermediate",
                 "Evaluate finite limits including removable singularities",
                 "limit type=" + std::to_string(kind) + " at x0=" + fmt(x0),
                 "limit=" + fmt(expected), "MPFR-100 evaluation near limit + analytic value",
                 [=]() -> Outcome {
                     double v = 0;
                     if (kind == 0) {
                         auto f = [=](auto x) -> mpfr100 { return 1 + a * x + a * a * x * x; };
                         v = limit_mpfr(f, x0);
                     } else if (kind == 1) {
                         auto f = [=](auto x) -> mpfr100 { return (x * x - x0 * x0) / (x - x0); };
                         v = limit_mpfr(f, x0);
                     } else if (kind == 2) {
                         auto f = [=](auto x) -> mpfr100 { return (x * x * x - x0 * x0 * x0) / (x - x0); };
                         v = limit_mpfr(f, x0);
                     } else if (kind == 3) {
                         auto f = [=](auto x) -> mpfr100 { using std::sin; return sin(a * x) / x; };
                         v = limit_mpfr(f, 0.0);
                     } else if (kind == 4) {
                         auto f = [=](auto x) -> mpfr100 { using std::cos; return (1 - cos(a * x)) / (x * x); };
                         v = limit_mpfr(f, 0.0);
                     } else {
                         auto f = [=](auto x) -> mpfr100 { using std::exp; return (exp(a * x) - 1) / x; };
                         v = limit_mpfr(f, 0.0);
                     }
                     check_close(v, expected, 1e-5 * (1 + std::fabs(expected)), "finite limit mismatch");
                     return {"limit=" + fmt(v), "MPFR numeric limit"};
                 },
                 [=]() -> harness::ProblemContract {
                     std::string expr;
                     double expected_core = 0.0;
                     double x0r = round_dec(x0, 2);
                     double ar = round_half(a);
                     if (kind == 0) {
                         double a2 = round_dec(a, 2);
                         double ar2 = round_dec(a2 * a2, 4);
                         std::string as = harness::num_str(a2, 6);
                         expr = "1 + " + as + "*x + " + harness::num_str(ar2, 6) + "*x^2";
                         expected_core = 1.0;
                     } else if (kind == 1) {
                         double x0sq = round_dec(x0r * x0r, 4);
                         expr = "((x^2 - " + harness::num_str(x0sq, 6) + ")/(" +
                                x_minus(x0r, 6) + "))";
                         expected_core = 2.0 * x0r;
                     } else if (kind == 2) {
                         double x0cu = round_dec(x0r * x0r * x0r, 6);
                         expr = "((x^3 - " + harness::num_str(x0cu, 12) + ")/(" +
                                x_minus(x0r, 6) + "))";
                         expected_core = 3.0 * x0r * x0r;
                     } else if (kind == 3) {
                         std::string as = harness::num_str(ar, 6);
                         expr = "sin(" + as + "*x)/x";
                         expected_core = ar;
                     } else if (kind == 4) {
                         std::string as = harness::num_str(ar, 6);
                         expr = "(1 - cos(" + as + "*x))/x^2";
                         expected_core = ar * ar / 2.0;
                     } else {
                         std::string as = harness::num_str(ar, 6);
                         expr = "(exp(" + as + "*x) - 1)/x";
                         expected_core = ar;
                     }
                     std::string req_expr;
                     if (kind <= 2)
                         req_expr = "limit(" + expr + ",x," + harness::num_str(x0r, 6) + ")";
                     else
                         req_expr = "limit(" + expr + ",x,0)";
                     harness::cjson ex = {{"limit", harness::jsafe_num(expected_core)}};
                     return harness::make_problem_contract("A8.1_finite_limits", harness::calc_problem(req_expr, "limit"), ex.dump(), "fields", 1e-6, 1e-6);
                 });
    });
    // A8.2 unbounded limits 20
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("alg-a8-2-" + std::to_string(i));
        int kind = i % 4;
        double a = rng.uniform_real(0.5, 2.0);
        int sign = (i % 2 == 0) ? 1 : -1;
        double x0 = rng.uniform_real(-1.0, 1.0);
        add_alg3("A8.2_unbounded_limits", "intermediate",
                 "Evaluate divergent limits to +/- inf",
                 "unbounded limit type=" + std::to_string(kind),
                 sign > 0 ? "+inf" : "-inf",
                 "MPFR magnitude growth + sign check",
                 [=]() -> Outcome {
                     double v = 0;
                     if (kind == 0) {
                         auto f = [=](auto x) -> mpfr100 { return (sign * a) / ((x - x0) * (x - x0)); };
                         v = limit_mpfr(f, x0);
                     } else if (kind == 1) {
                         auto f = [=](auto x) -> mpfr100 { return (sign * a) * x * x * x * x; };
                         v = limit_inf_mpfr(f, 1);
                     } else if (kind == 2) {
                         auto f = [=](auto x) -> mpfr100 { return (sign * a) * x * x * x; };
                         v = limit_inf_mpfr(f, 1);
                     } else {
                         auto f = [=](auto x) -> mpfr100 { return (sign * a) / ((x - x0) * (x - x0) * (x - x0) * (x - x0)); };
                         v = limit_mpfr(f, x0);
                     }
                     check_true(std::fabs(v) > 1e15, "limit did not diverge strongly");
                     check_true((v > 0) == (sign > 0), "unbounded limit sign mismatch");
                     return {sign > 0 ? "+inf" : "-inf", "MPFR divergence check"};
                 },
                 [=]() -> harness::ProblemContract {
                     double ar = round_dec(a, 2);
                     double x0r = round_dec(x0, 2);
                     std::string coef = harness::num_str(sign * ar, 6);
                     std::string req_expr;
                     if (kind == 0) {
                         std::string expr = "(" + coef + ")/((" + x_minus(x0r, 6) + ")^2)";
                         req_expr = "limit(" + expr + ",x," + harness::num_str(x0r, 6) + ")";
                     } else if (kind == 1) {
                         req_expr = "limit(" + coef + "*x^4,x,inf)";
                     } else if (kind == 2) {
                         req_expr = "limit(" + coef + "*x^3,x,inf)";
                     } else {
                         std::string expr = "(" + coef + ")/((" + x_minus(x0r, 6) + ")^4)";
                         req_expr = "limit(" + expr + ",x," + harness::num_str(x0r, 6) + ")";
                     }
                     harness::cjson ex = {{"limit", sign > 0 ? "inf" : "-inf"}};
                     return harness::make_problem_contract("A8.2_unbounded_limits", harness::calc_problem(req_expr, "limit"), ex.dump(), "fields", 0.0, 0.0);
                 });
    });
    // A8.3 one-sided limits 20
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("alg-a8-3-" + std::to_string(i));
        int kind = i % 5;
        double a = rng.uniform_real(0.5, 1.8);
        double x0 = rng.uniform_real(-0.5, 0.5);
        add_alg3("A8.3_one_sided_limits", kind >= 2 ? "edge" : "intermediate",
                 "Evaluate one-sided limits and asymptotic signs",
                 "one-sided type=" + std::to_string(kind),
                 "correct finite value or signed divergence",
                 "MPFR one-sided evaluation",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         auto f = [=](auto x) -> mpfr100 { return a / (x - x0); };
                         double right = limit_mpfr(f, x0, +1);
                         double left = limit_mpfr(f, x0, -1);
                         check_true(right > 1e15, "right +inf");
                         check_true(left < -1e15, "left -inf");
                         return {"+inf (right), -inf (left)", "one-sided divergence"};
                     } else if (kind == 1) {
                         auto f = [=](auto x) -> mpfr100 { using std::abs; return a * x / abs(x); };
                         double right = limit_mpfr(f, 0.0, +1);
                         double left = limit_mpfr(f, 0.0, -1);
                         check_close(right, a, 1e-6, "right abs ratio");
                         check_close(left, -a, 1e-6, "left abs ratio");
                         return {"right=" + fmt(right) + ", left=" + fmt(left), "sign test"};
                     } else if (kind == 2) {
                         auto f = [=](auto x) -> mpfr100 { using std::sqrt; return sqrt(x - x0); };
                         double right = limit_mpfr(f, x0, +1);
                         check_close(right, 0.0, 1e-6, "sqrt endpoint");
                         return {"0+", "endpoint continuity"};
                     } else if (kind == 3) {
                         auto f = [=](auto x) -> mpfr100 { using std::log; return log(x - x0); };
                         double right = limit_mpfr(f, x0, +1);
                         check_true(right < -20.0, "log 0+ -> -inf");
                         return {"-inf", "log singularity"};
                     } else {
                         auto f = [=](auto x) -> mpfr100 { return a / ((x - x0) * (x - x0)); };
                         double right = limit_mpfr(f, x0, +1);
                         check_true(right > 1e15, "both sides +inf");
                         return {"+inf", "one-sided pole"};
                     }
                 },
                 [=]() -> harness::ProblemContract {
                     double ar = round_dec(a, 2);
                     double x0r = round_dec(x0, 2);
                     std::string as = harness::num_str(ar, 6);
                     std::string xm = x_minus(x0r, 6);
                     std::string req_expr;
                     harness::cjson expected;
                     if (kind == 0) {
                         req_expr = "limit((" + as + ")/(" + xm + "),x," +
                                    harness::num_str(x0r, 6) + ",+)";
                         expected = {{"limit", "inf"}};
                     } else if (kind == 1) {
                         req_expr = "limit(" + as + "*x/abs(x),x,0,+)";
                         expected = {{"limit", harness::jsafe_num(ar)}};
                     } else if (kind == 2) {
                         req_expr = "limit(sqrt(" + xm + "),x," +
                                    harness::num_str(x0r, 6) + ",+)";
                         expected = {{"limit", 0.0}};
                     } else if (kind == 3) {
                         req_expr = "limit(ln(" + xm + "),x," +
                                    harness::num_str(x0r, 6) + ",+)";
                         expected = {{"limit", "-inf"}};
                     } else {
                         req_expr = "limit((" + as + ")/((" + xm + ")^2),x," +
                                    harness::num_str(x0r, 6) + ",+)";
                         expected = {{"limit", "inf"}};
                     }
                     return harness::make_problem_contract("A8.3_one_sided_limits", harness::calc_problem(req_expr, "limit"), expected.dump(), "fields", 1e-6, 1e-6);
                 });
    });
    // A8.4 indeterminate forms / L'Hopital 25
    harness::lazy_loop("algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("alg-a8-4-" + std::to_string(i));
        int kind = i % 5;
        double a = rng.uniform_real(0.5, 2.0), b = rng.uniform_real(0.5, 2.0);
        if (std::fabs(a - b) < 0.1 && kind == 0) b += 0.4;
        int n = 2 + (i % 4);
        double x0 = (kind == 4) ? rng.uniform_real(0.5, 1.5) : 0.0;
        double expected = 0;
        if (kind <= 1) expected = a / b;
        else if (kind == 2) expected = a * a / 2;
        else if (kind == 3) expected = a;
        else expected = n * std::pow(x0, n - 1);
        add_alg3("A8.4_indeterminate_lhopital", "advanced",
                 "Resolve 0/0 indeterminate forms and verify L'Hopital result",
                 "indeterminate type=" + std::to_string(kind) + ", a=" + fmt(a),
                 "limit=" + fmt(expected), "MPFR-100 numeric limit + Boost autodiff derivative ratio",
                 [=]() -> Outcome {
                     double v = 0;
                     if (kind == 0) {
                         auto f = [=](auto x) -> mpfr100 { using std::sin; return sin(a * x) / sin(b * x); };
                         v = limit_mpfr(f, 0.0);
                         auto num = [=](auto x) { using std::sin; return sin(a * x); };
                         auto den = [=](auto x) { using std::sin; return sin(b * x); };
                         double ratio = autodiff_derivs<1>(num, 0.0)[1] / autodiff_derivs<1>(den, 0.0)[1];
                         check_close(ratio, expected, 1e-9, "L'Hopital derivative ratio");
                     } else if (kind == 1) {
                         auto f = [=](auto x) -> mpfr100 { using std::exp; return (exp(a * x) - 1) / (exp(b * x) - 1); };
                         v = limit_mpfr(f, 0.0);
                         auto num = [=](auto x) { using std::exp; return exp(a * x) - 1; };
                         auto den = [=](auto x) { using std::exp; return exp(b * x) - 1; };
                         double ratio = autodiff_derivs<1>(num, 0.0)[1] / autodiff_derivs<1>(den, 0.0)[1];
                         check_close(ratio, expected, 1e-9, "L'Hopital derivative ratio");
                     } else if (kind == 2) {
                         auto f = [=](auto x) -> mpfr100 { using std::cos; return (1 - cos(a * x)) / (x * x); };
                         v = limit_mpfr(f, 0.0);
                     } else if (kind == 3) {
                         auto f = [=](auto x) -> mpfr100 { using std::log; return log(1 + a * x) / x; };
                         v = limit_mpfr(f, 0.0);
                         auto num = [=](auto x) { using std::log; return log(1 + a * x); };
                         auto den = [=](auto x) { return x; };
                         double ratio = autodiff_derivs<1>(num, 0.0)[1] / autodiff_derivs<1>(den, 0.0)[1];
                         check_close(ratio, expected, 1e-9, "L'Hopital derivative ratio");
                     } else {
                         auto f = [=](auto x) -> mpfr100 {
                             using std::pow;
                             return (pow(x, n) - pow(x0, n)) / (x - x0);
                         };
                         v = limit_mpfr(f, x0);
                         auto num = [=](auto x) {
                             using std::pow;
                             return pow(x, n) - pow(x0, n);
                         };
                         auto den = [=](auto x) { return x - x0; };
                         double ratio = autodiff_derivs<1>(num, x0)[1] / autodiff_derivs<1>(den, x0)[1];
                         check_close(ratio, expected, 1e-8, "L'Hopital derivative ratio");
                     }
                     check_close(v, expected, 1e-4 * (1 + std::fabs(expected)), "indeterminate limit value");
                     return {"limit=" + fmt(v), "MPFR limit + derivative ratio"};
                 },
                 [=]() -> harness::ProblemContract {
                     double ar = round_half(a);
                     double br = round_half(b);
                     if (std::fabs(ar - br) < 1e-9)
                         br = (br < 1.5) ? br + 0.5 : br - 0.5;
                     std::string as = harness::num_str(ar, 6);
                     std::string bs = harness::num_str(br, 6);
                     std::string req_expr;
                     double expected_core = 0.0;
                     if (kind == 0) {
                         req_expr = "limit(sin(" + as + "*x)/sin(" + bs + "*x),x,0)";
                         expected_core = ar / br;
                     } else if (kind == 1) {
                         req_expr = "limit((exp(" + as + "*x) - 1)/(exp(" + bs + "*x) - 1),x,0)";
                         expected_core = ar / br;
                     } else if (kind == 2) {
                         req_expr = "limit((1 - cos(" + as + "*x))/x^2,x,0)";
                         expected_core = ar * ar / 2.0;
                     } else if (kind == 3) {
                         req_expr = "limit(ln(1 + " + as + "*x)/x,x,0)";
                         expected_core = ar;
                     } else {
                         double x0r = round_dec(x0, 1);
                         double x0n = round_dec(std::pow(x0r, n), 6);
                         req_expr = "limit((x^" + std::to_string(n) + " - " +
                                    harness::num_str(x0n, 6) + ")/(" + x_minus(x0r, 6) +
                                    "),x," + harness::num_str(x0r, 6) + ")";
                         expected_core = n * std::pow(x0r, n - 1);
                     }
                     harness::cjson ex = {{"limit", harness::jsafe_num(expected_core)}};
                     return harness::make_problem_contract("A8.4_indeterminate_lhopital", harness::calc_problem(req_expr, "limit"), ex.dump(), "fields", 1e-6, 1e-6);
                 });
    });
    // A8.5 Taylor and Maclaurin series 30
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("alg-a8-5-" + std::to_string(i));
        int kind = i % 5;
        double a = rng.uniform_real(0.5, 1.5), b = rng.uniform_real(-0.5, 0.5);
        int m = 2 + (i % 4);
        double x0 = (kind == 0 || kind == 1 || kind == 2) ? rng.uniform_real(-0.3, 0.3) : 0.2;
        add_alg3("A8.5_taylor_maclaurin_series", kind <= 1 ? "advanced" : "intermediate",
                 "Compute Taylor/Maclaurin coefficients and verify Taylor approximation",
                 "Taylor type=" + std::to_string(kind) + ", point=" + fmt(x0),
                 "exact derivatives via Boost autodiff match analytical coefficients",
                 "Boost.Math autodiff order 5 + factorial division + remainder check",
                 [=]() -> Outcome {
                     constexpr size_t Ord = 5;
                     std::vector<double> coeff(Ord + 1, 0.0);
                     if (kind == 0) {
                         auto f = [=](auto x) { using std::sin; return sin(a * x + b); };
                         auto d = autodiff_derivs<Ord>(f, x0);
                         for (size_t k = 0; k <= Ord; ++k) {
                             coeff[k] = d[k] / fact(k);
                             double expected = std::pow(a, (double)k) *
                                               std::sin(a * x0 + b + k * boost::math::constants::pi<double>() / 2) / fact(k);
                             check_rel(coeff[k], expected, 1e-7, 1e-8, "sin Taylor coefficient");
                         }
                     } else if (kind == 1) {
                         auto f = [=](auto x) { using std::cos; return cos(a * x + b); };
                         auto d = autodiff_derivs<Ord>(f, x0);
                         for (size_t k = 0; k <= Ord; ++k) {
                             coeff[k] = d[k] / fact(k);
                             double expected = std::pow(a, (double)k) *
                                               std::cos(a * x0 + b + k * boost::math::constants::pi<double>() / 2) / fact(k);
                             check_rel(coeff[k], expected, 1e-7, 1e-8, "cos Taylor coefficient");
                         }
                     } else if (kind == 2) {
                         auto f = [=](auto x) { using std::exp; return exp(a * x + b); };
                         auto d = autodiff_derivs<Ord>(f, x0);
                         for (size_t k = 0; k <= Ord; ++k) {
                             coeff[k] = d[k] / fact(k);
                             double expected = std::pow(a, (double)k) * std::exp(a * x0 + b) / fact(k);
                             check_rel(coeff[k], expected, 1e-7, 1e-8, "exp Taylor coefficient");
                         }
                     } else if (kind == 3) {
                         auto f = [=](auto x) { using std::log; return log(1 + a * x); };
                         auto d = autodiff_derivs<Ord>(f, x0);
                         for (size_t k = 0; k <= Ord; ++k) {
                             coeff[k] = d[k] / fact(k);
                             double expected;
                             if (k == 0) expected = std::log(1 + a * x0);
                             else expected = std::pow(-1.0, (double)(k - 1)) * std::pow(a, (double)k) /
                                             (static_cast<double>(k) * std::pow(1 + a * x0, (double)k));
                             check_rel(coeff[k], expected, 1e-6, 1e-8, "log Taylor coefficient");
                         }
                     } else {
                         auto f = [=](auto x) {
                             auto y = x * 0 + 1;
                             auto base = 1 + a * x;
                             for (int k = 0; k < m; ++k) y = y * base;
                             return y;
                         };
                         auto d = autodiff_derivs<Ord>(f, x0);
                         double binom = 1;
                         for (size_t k = 0; k <= Ord; ++k) {
                             coeff[k] = d[k] / fact(k);
                             double expected = 0;
                             if ((int)k <= m) expected = binom * std::pow(a, (double)k) *
                                                         std::pow(1 + a * x0, m - (int)k);
                             if ((int)k < m) binom = binom * (m - (int)k) / (k + 1);
                             check_rel(coeff[k], expected, 1e-6, 1e-8, "binomial Taylor coefficient");
                         }
                     }
                     // Validate partial Taylor polynomial at a nearby point.
                     double h = 0.01, approx = 0;
                     for (int k = (int)Ord; k >= 0; --k) approx = approx * h + coeff[k];
                     double direct = (kind == 0) ? std::sin(a * (x0 + h) + b) :
                                     (kind == 1) ? std::cos(a * (x0 + h) + b) :
                                     (kind == 2) ? std::exp(a * (x0 + h) + b) :
                                     (kind == 3) ? std::log(1 + a * (x0 + h)) :
                                     std::pow(1 + a * (x0 + h), m);
                     check_close(approx, direct, 1e-5 * (1 + std::fabs(direct)), "Taylor remainder too large");
                     return {"coeffs=" + std::to_string(coeff.size()), "autodiff + analytic coefficients"};
                 },
                 [=]() -> harness::ProblemContract {
                     double ar = round_dec(a, 1);
                     double br = round_dec(b, 1);
                     double x0r = round_dec(x0, 1);
                     std::string as = harness::num_str(ar, 6);
                     std::string xs = harness::num_str(x0r, 6);
                     std::string expr;
                     std::vector<double> coef(6, 0.0);
                     const double pi = boost::math::constants::pi<double>();
                     if (kind == 0) {
                         expr = "sin(" + affine_expr(ar, br, "x", 6) + ")";
                         for (int k = 0; k <= 5; ++k)
                             coef[k] = std::pow(ar, k) *
                                       std::sin(ar * x0r + br + k * pi / 2.0) / fact(k);
                     } else if (kind == 1) {
                         expr = "cos(" + affine_expr(ar, br, "x", 6) + ")";
                         for (int k = 0; k <= 5; ++k)
                             coef[k] = std::pow(ar, k) *
                                       std::cos(ar * x0r + br + k * pi / 2.0) / fact(k);
                     } else if (kind == 2) {
                         expr = "exp(" + affine_expr(ar, br, "x", 6) + ")";
                         for (int k = 0; k <= 5; ++k)
                             coef[k] = std::pow(ar, k) * std::exp(ar * x0r + br) / fact(k);
                     } else if (kind == 3) {
                         expr = "ln(1 + " + as + "*x)";
                         for (int k = 0; k <= 5; ++k) {
                             if (k == 0) coef[k] = std::log(1.0 + ar * x0r);
                             else coef[k] = std::pow(-1.0, k - 1) * std::pow(ar, k) /
                                            (k * std::pow(1.0 + ar * x0r, k));
                         }
                     } else {
                         expr = "(1 + " + as + "*x)^" + std::to_string(m);
                         double binom = 1.0;
                         for (int k = 0; k <= 5; ++k) {
                             if (k <= m)
                                 coef[k] = binom * std::pow(ar, k) *
                                           std::pow(1.0 + ar * x0r, m - k);
                             if (k < m) binom = binom * (m - k) / (k + 1);
                         }
                     }
                     harness::cjson coeffs = harness::cjson::array();
                     for (double c : coef) coeffs.push_back(c);
                     harness::cjson ex = {{"taylor", {{"coefficients", coeffs}}}};
                     std::string req_expr = "taylor(" + expr + ",x," + xs + ",5)";
                     return harness::make_problem_contract("A8.5_taylor_maclaurin_series", harness::calc_problem(req_expr, "taylor"), ex.dump(), "fields", 1e-5, 1e-5);
                 });
    });
    // A8.6 convergence and divergence of series 25
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        int kind = i % 5;
        double r = 0.35 + 0.08 * (i % 5);
        add_alg3("A8.6_convergence_divergence", kind >= 3 ? "edge" : "advanced",
                 "Classify and sum convergent/divergent series",
                 "series type=" + std::to_string(kind) + ", index=" + std::to_string(i),
                 "closed form or divergence verdict", "partial sums + Boost.Math zeta / exact closed form",
                 [=]() -> Outcome {
                     if (kind == 0) {
                         // geometric convergent
                         double sum = 0, term = 1;
                         for (int n = 0; n < 200; ++n) { sum += term; term *= r; }
                         double exact = 1.0 / (1.0 - r);
                         check_close(sum, exact, 1e-10 * exact, "geometric series sum");
                         return {"sum=" + fmt(sum), "closed form geometric"};
                     } else if (kind == 1) {
                         // p-series p = 2
                         int N = 5000;
                         double partial = 0;
                         for (int n = 1; n <= N; ++n) partial += 1.0 / ((double)n * n);
                         double exact = boost::math::zeta(2.0);
                         check_true(std::fabs(partial - exact) < 1e-3, "convergent p-series partial sum");
                         return {"sum~" + fmt(partial), "Boost zeta and partial sum"};
                     } else if (kind == 2) {
                         // alternating harmonic -> log 2
                         int N = 20000;
                         double partial = 0;
                         for (int n = 1; n <= N; ++n) partial += ((n % 2) ? 1.0 : -1.0) / n;
                         check_close(partial, std::log(2.0), 1e-3, "alternating harmonic series");
                         return {"sum~" + fmt(partial), "alternating series partial sums"};
                     } else if (kind == 3) {
                         // divergent geometric r > 1
                         double rr = 1.15 + 0.05 * (i % 4);
                         double term = 1, sum = 0;
                         for (int n = 0; n < 200; ++n) { sum += term; term *= rr; }
                         check_true(sum > 1e10 && term > 1e9 && term < sum, "geometric divergence detection");
                         return {"diverges (r=" + fmt(rr) + ")", "growth test"};
                     } else {
                         // divergent p-series p <= 1: harmonic or sqrt
                         int N = 10000;
                         double p = (i % 2 == 0) ? 1.0 : 0.5;
                         double partial = 0;
                         for (int n = 1; n <= N; ++n) partial += 1.0 / std::pow((double)n, p);
                         double threshold = (p == 1.0) ? 8.0 : 150.0;
                         check_true(partial > threshold, "divergent p-series must grow");
                         return {"diverges (p=" + fmt(p) + ", partial=" + fmt(partial) + ")",
                                 "unbounded partial sum growth"};
                     }
                 },
                 [=]() -> harness::ProblemContract {
                     if (kind == 0) {
                         double rr = round_dec(r, 2);
                         std::string rs = harness::num_str(rr, 6);
                         std::string expr = "sum((" + rs + ")^n,n=0,oo)";
                         harness::cjson ex = {{"sum", harness::jsafe_num(1.0 / (1.0 - rr))}};
                         return harness::make_problem_contract("A8.6_convergence_divergence", harness::calc_problem(expr, "sum"), ex.dump(), "fields", 1e-6, 1e-6);
                     }
                     if (kind == 1) {
                         double exact = boost::math::constants::pi<double>() *
                                        boost::math::constants::pi<double>() / 6.0;
                         harness::cjson ex = {{"sum", harness::jsafe_num(exact)}};
                         return harness::make_problem_contract("A8.6_convergence_divergence", harness::calc_problem("sum(1/n^2,n=1,oo)", "sum"), ex.dump(), "fields", 1e-6, 1e-6);
                     }
                     if (kind == 2) {
                         harness::cjson ex = {{"sum", std::log(2.0)}};
                         return harness::make_problem_contract("A8.6_convergence_divergence", harness::calc_problem("sum((-1)^(n-1)/n,n=1,oo)", "sum"), ex.dump(), "fields", 1e-6, 1e-6);
                     }
                     harness::cjson ex = {{"convergent", false}};
                     if (kind == 3) {
                         double rr = round_dec(1.15 + 0.05 * (i % 4), 2);
                         std::string expr = "series_test((" + harness::num_str(rr, 6) + ")^n,n=0)";
                         return harness::make_problem_contract("A8.6_convergence_divergence#divergent_geometric", harness::calc_problem(expr, "series_test"), ex.dump(), "fields");
                     }
                     double p = (i % 2 == 0) ? 1.0 : 0.5;
                     std::string expr = (p == 1.0) ? "series_test(1/n,n=1)"
                                                    : "series_test(1/n^0.5,n=1)";
                     return harness::make_problem_contract("A8.6_convergence_divergence#divergent_p_series", harness::calc_problem(expr, "series_test"), ex.dump(), "fields");
                 });
    });
}

} // namespace

void mb_algebra_a7a8_part2() {
    register_A8();
}

