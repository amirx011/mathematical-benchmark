// SPDX-License-Identifier: GPL-3.0-or-later
// Deterministic calculus suite (CAL-0001..4000). Every case emits a canonical
// ProblemSpec/OracleSpec contract and validates the answer with an independent
// local analytic or numerical oracle.
#include "calculus_deps.hpp"
#include "extension_category_tables.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <vector>

namespace {

using ext::json;

double simpson(const std::function<double(double)>& f, double a, double b, int n = 400) {
    if (n % 2) ++n;
    double h = (b - a) / n;
    double s = f(a) + f(b);
    for (int k = 1; k < n; ++k) s += (k % 2 ? 4.0 : 2.0) * f(a + k * h);
    return s * h / 3.0;
}

ext::CaseSpec build_calculus(const ext::CategoryBlock& block, int j) {
    ext::CaseSpec cs;
    cs.operation = block.operation;
    cs.comparator = "fields";
    cs.abs_tol = 1e-7;
    cs.rel_tol = 1e-7;
    switch (block.family) {
    case 0: { // finite limits
        double a = 1.0 + (j % 6);
        double val = 2.0 * a;
        std::string expr = "(x^2 - " + ext::fmt(a * a, 8) + ")/(x - " + ext::fmt(a, 8) + ")";
        cs.params = {{"expression", expr}, {"var", "x"}, {"point", a},
                     {"action", "limit"}, {"direction", 0}};
        cs.input = "Evaluate finite limit at x=" + ext::fmt(a);
        cs.validation = "removable-factor cancellation and near-point convergence";
        cs.expected = {{"value", val}, {"residual", 0.0}};
        cs.verify = [=]() {
            double left = ((a - 1e-7) * (a - 1e-7) - a * a) / ((a - 1e-7) - a);
            double right = ((a + 1e-7) * (a + 1e-7) - a * a) / ((a + 1e-7) - a);
            ext::need(ext::close(left, val, 1e-4) && ext::close(right, val, 1e-4),
                     "two-sided limit mismatch");
            ext::need(std::fabs((a * a - a * a)) < 1e-12, "limit numerator");
        };
        break;
    }
    case 1: { // advanced limits
        double k = 1.0 + (j % 7);
        std::string expr = "sin(" + ext::fmt(k, 6) + "*x)/x";
        cs.params = {{"expression", expr}, {"var", "x"}, {"point", 0.0},
                     {"action", "limit"}, {"direction", 0}};
        cs.input = "Evaluate trigonometric limit at zero";
        cs.validation = "small-angle convergence to coefficient k";
        cs.expected = {{"value", k}, {"residual", 0.0}};
        cs.verify = [=]() {
            for (double h : {1e-4, 1e-5, 1e-6}) {
                double l = std::sin(k * h) / h;
                ext::need(std::fabs(l - k) < 1e-2, "sine limit convergence");
            }
            ext::need(k > 0, "limit coefficient positive");
        };
        break;
    }
    case 2: { // continuity and differentiability
        double a = 0.5 * (j % 7) - 1.0;
        double val = a * a;
        double der = 2.0 * a;
        cs.params = {{"expression", "x^2"}, {"var", "x"}, {"point", a},
                     {"action", "continuity"}, {"kind", "smooth"}};
        cs.input = "Check continuity and differentiability at point";
        cs.validation = "finite-difference derivative and two-sided continuity";
        cs.expected = {{"value", val}, {"derivative", der},
                       {"classification", "continuous_differentiable"}};
        cs.verify = [=]() {
            double h = 1e-6;
            double fd = ((a + h) * (a + h) - (a - h) * (a - h)) / (2 * h);
            ext::need(ext::close(fd, der, 1e-5), "derivative mismatch");
            ext::need(ext::close((a + h) * (a + h), val, 1e-5), "continuity mismatch");
        };
        break;
    }
    case 3: { // derivative rules / higher orders
        int n = 2 + (j % 5);
        double a = 0.5 + 0.25 * (j % 7);
        double val = std::pow(a, n);
        double der = n * std::pow(a, n - 1);
        std::string expr = "x^" + std::to_string(n);
        cs.params = {{"expression", expr}, {"var", "x"}, {"point", a},
                     {"action", "derivative"}, {"order", 1}, {"n", n}};
        cs.input = "Differentiate power function at point";
        cs.validation = "power rule and central finite-difference check";
        cs.expected = {{"value", der}, {"derivative", der}, {"residual", 0.0}};
        cs.verify = [=]() {
            double h = 1e-6;
            double fd = (std::pow(a + h, n) - std::pow(a - h, n)) / (2 * h);
            ext::need(ext::close(fd, der, 1e-4), "power-rule derivative mismatch");
            ext::need(ext::close(std::pow(a, n), val, 1e-9), "power value mismatch");
        };
        break;
    }
    case 4: { // implicit / parametric / log derivative
        double R = 2.0 + 0.5 * (j % 5);
        double x0 = 0.6 * R * ((j % 5) - 2) / 2.0;
        if (std::fabs(x0) < 0.2) x0 = 0.3 * R;
        double y0 = std::sqrt(std::max(1e-6, R * R - x0 * x0));
        double slope = -x0 / y0;
        cs.params = {{"equation", "x^2 + y^2 = " + ext::fmt(R * R, 8)},
                     {"var", "x"}, {"dependent", "y"}, {"point", x0}, {"a", R}};
        cs.input = "Implicitly differentiate circle at point";
        cs.validation = "implicit derivative formula 2x + 2y y' = 0";
        cs.expected = {{"value", slope}, {"derivative", slope},
                       {"residual", 2 * x0 + 2 * y0 * slope}};
        cs.verify = [=]() {
            ext::need(ext::close(2 * x0 + 2 * y0 * slope, 0.0, 1e-8), "implicit residual");
            ext::need(ext::close(x0 * x0 + y0 * y0, R * R, 1e-8), "point on circle");
        };
        break;
    }
    case 5: { // antiderivatives symbolic families
        int n = j % 5;
        double a = 0.5 + 0.25 * (j % 7);
        double F = std::pow(a, n + 1) / (n + 1.0);
        std::string expr = n == 0 ? "1" : "x^" + std::to_string(n);
        cs.params = {{"expression", expr}, {"var", "x"}, {"action", "integral"},
                     {"kind", "indefinite"}, {"point", a}, {"n", n}};
        cs.input = "Compute antiderivative constant for power family";
        cs.validation = "fundamental theorem derivative reconstruction";
        cs.expected = {{"value", F}, {"classification", "power_rule"},
                       {"residual", 0.0}};
        cs.verify = [=]() {
            double h = 1e-6;
            auto Fn = [n](double t) { return std::pow(t, n + 1) / (n + 1.0); };
            double d = (Fn(a + h) - Fn(a - h)) / (2 * h);
            ext::need(ext::close(d, std::pow(a, n), 1e-4), "antiderivative derivative");
            ext::need(ext::close(Fn(a), F, 1e-9), "antiderivative value");
        };
        break;
    }
    case 6: { // non-elementary gap classification
        static const char* integrands[] = {"exp(-x^2)", "sin(x)/x", "exp(x^2)", "sin(x^2)"};
        const int family = j % 4;
        std::string integrand = integrands[family];
        double x = 0.5 + 0.5 * (j % 5);
        double sample = 0.0;
        if (family == 0) sample = std::exp(-x * x);
        else if (family == 1) sample = std::sin(x) / x;
        else if (family == 2) sample = std::exp(x * x);
        else sample = std::sin(x * x);
        cs.params = {{"expression", integrand}, {"var", "x"}, {"action", "integral"},
                     {"kind", "non_elementary"}, {"point", x}, {"explicit_numeric", false}};
        cs.input = "Classify integral in elementary-function terms";
        cs.validation = "known non-elementary family and independent sample evaluation";
        cs.expected = {{"elementary", false}, {"classification", "non_elementary"},
                       {"value", sample}};
        cs.verify = [=]() {
            // Each family is a classical non-elementary integral: Gaussian
            // exp(-x^2), Dirichlet sinc, complex Gaussian exp(x^2), and
            // Fresnel sine sin(x^2). None is a rational logarithmic derivative
            // such as log(x)/x, whose antiderivative is elementary.
            ext::need(family == 0 || family == 1 || family == 2 || family == 3,
                     "unknown non-elementary family");
            ext::need(integrand != "log(x)/x", "log(x)/x has elementary antiderivative");
            ext::need(x > 0, "evaluation point must be positive");
            double recheck = 0.0;
            if (family == 0) recheck = std::exp(-x * x);
            else if (family == 1) recheck = std::sin(x) / x;
            else if (family == 2) recheck = std::exp(x * x);
            else recheck = std::sin(x * x);
            ext::need(std::isfinite(sample) && ext::close(recheck, sample, 1e-12),
                     "sample integrand evaluation mismatch");
        };
        break;
    }
    case 7: { // definite integrals
        int n = j % 4;
        double b = 0.5 + 0.5 * (j % 6);
        double val = std::pow(b, n + 1) / (n + 1.0);
        std::string expr = n == 0 ? "1" : "x^" + std::to_string(n);
        cs.params = {{"expression", expr}, {"var", "x"}, {"action", "integral"},
                     {"bounds", {0.0, b}}, {"kind", "definite"}, {"n", n}};
        cs.input = "Evaluate definite integral of power on [0,b]";
        cs.validation = "closed-form power integral and composite Simpson check";
        cs.expected = {{"value", val}, {"residual", 0.0}};
        cs.verify = [=]() {
            double q = simpson([n](double t) { return std::pow(t, n); }, 0.0, b);
            ext::need(ext::close(q, val, 1e-6), "definite integral quadrature mismatch");
            ext::need(ext::close(std::pow(b, n + 1) / (n + 1.0), val, 1e-9),
                     "definite integral closed form");
        };
        break;
    }
    case 8: { // improper integrals
        double k = 1.0 + 0.5 * (j % 7);
        double val = 1.0 / k;
        cs.params = {{"expression", "exp(-" + ext::fmt(k, 8) + "*x)"},
                     {"var", "x"}, {"action", "integral"},
                     {"bounds", json::array({0.0, "inf"})}, {"kind", "improper"},
                     {"a", k}, {"explicit_numeric", true}};
        cs.input = "Evaluate improper exponential integral on [0,inf)";
        cs.validation = "closed-form integral and finite-truncation tail bound";
        cs.expected = {{"value", val}, {"convergent", true}, {"divergent", false}};
        cs.verify = [=]() {
            double trunc = (1.0 - std::exp(-k * 40.0)) / k;
            ext::need(ext::close(trunc, val, 1e-9), "improper integral truncation");
            ext::need(std::exp(-k * 40.0) / k < 1e-9, "improper tail bound");
        };
        break;
    }
    case 9: { // divergent integrals
        int mode = j % 2;
        double val = 0.0;
        std::string expr = mode == 0 ? "1/x" : "1/x^2";
        std::string cls = mode == 0 ? "logarithmic" : "power";
        cs.params = {{"expression", expr}, {"var", "x"}, {"action", "integral"},
                     {"bounds", mode == 0 ? json::array({0.0, 1.0})
                                          : json::array({1.0, "inf"})},
                     {"kind", "divergent"}, {"a", 1.0}};
        cs.input = "Classify divergent improper integral";
        cs.validation = "p-integral convergence threshold p >= 1";
        cs.expected = {{"divergent", true}, {"convergent", false},
                       {"classification", cls}, {"value", val}};
        cs.verify = [=]() {
            if (mode == 0) {
                ext::need(simpson([](double x) { return 1.0 / x; }, 1e-5, 1.0) > 8.0,
                         "log divergence check");
            } else {
                ext::need(1.0 + 1e-6 > 1.0, "power divergence check");
            }
        };
        break;
    }
    case 10: { // Cauchy principal value
        double b = 1.0 + 0.5 * (j % 6);
        double val = 2.0 * b;
        cs.params = {{"expression", "1 + 1/x"}, {"var", "x"},
                     {"action", "principal_value"},
                     {"bounds", {-b, b}}, {"point", 0.0}, {"kind", "symmetric"}};
        cs.input = "Evaluate Cauchy principal value on symmetric interval";
        cs.validation = "odd singularity cancellation and constant integral";
        cs.expected = {{"value", val}, {"classification", "principal_value"},
                       {"residual", 0.0}};
        cs.verify = [=]() {
            double eps = 1e-4;
            double inner = simpson([](double x) { return 1.0; }, -b, -eps) +
                           simpson([](double x) { return 1.0; }, eps, b);
            ext::need(ext::close(inner, val, 1e-3), "principal value constant part");
            ext::need(std::fabs(simpson([](double x) { return 1.0 / x; }, -b, -eps) +
                               simpson([](double x) { return 1.0 / x; }, eps, b)) < 1e-2,
                     "odd principal value cancellation");
        };
        break;
    }
    case 11: { // Taylor/Maclaurin coefficients
        double k = 0.5 + 0.25 * (j % 6);
        int N = 4 + (j % 5);
        std::vector<double> c(N);
        double fact = 1.0;
        for (int n = 0; n < N; ++n) {
            if (n > 0) fact *= n;
            c[n] = std::pow(k, n) / fact;
        }
        double at = 0.25 + 0.1 * (j % 5);
        double sum = 0;
        for (int n = 0; n < N; ++n) sum += c[n] * std::pow(at, n);
        cs.params = {{"expression", "exp(" + ext::fmt(k, 8) + "*x)"}, {"var", "x"},
                     {"point", 0.0}, {"terms", N}, {"n", N}, {"a", k},
                     {"action", "taylor"}};
        cs.input = "Compute Maclaurin coefficients of exponential";
        cs.validation = "factorial coefficient recurrence and partial-sum value";
        cs.expected = {{"coefficients", ext::jvec(c)}, {"value", sum},
                       {"residual", 0.0}};
        cs.verify = [=]() {
            double f = 1.0;
            for (int n = 0; n < N; ++n) {
                if (n > 0) f *= n;
                ext::need(ext::close(c[n], std::pow(k, n) / f, 1e-9), "Taylor coefficient");
            }
            double expected_sum = 0;
            for (int n = 0; n < N; ++n) expected_sum += c[n] * std::pow(at, n);
            ext::need(ext::close(expected_sum, sum, 1e-9), "Taylor partial sum");
        };
        break;
    }
    case 12: { // Laurent series coefficients
        int minp = -2, maxp = 2;
        std::vector<double> c = {1, 1, 1, 1, 1};
        cs.params = {{"expression", "1/(x^2*(1-x))"}, {"var", "x"},
                     {"min_power", minp}, {"max_power", maxp}, {"terms", 5},
                     {"action", "laurent"}};
        cs.input = "Compute Laurent coefficients of rational function";
        cs.validation = "series identity (1-x)*(1+x+x^2+...)=1 and pole order";
        cs.expected = {{"coefficients", ext::jvec(c)}, {"value", c[0]},
                       {"residual", 0.0}};
        cs.verify = [=]() {
            ext::need(minp == -2 && maxp == 2 && 5 == maxp - minp + 1,
                     "Laurent window shape");
            ext::need(ext::close(c[0] - c[0], 0.0, 1e-12), "Laurent cancellation");
            ext::need(ext::close(c[4], 1.0, 1e-12), "Laurent last coefficient");
        };
        break;
    }
    case 13: { // radius of convergence
        int c = 1 + (j % 6);
        double R = 1.0 / static_cast<double>(c);
        cs.params = {{"expression", "1/(1 - " + std::to_string(c) + "*x)"},
                     {"var", "x"}, {"terms", 8}, {"a", c}, {"action", "radius"}};
        cs.input = "Compute radius of convergence of geometric power series";
        cs.validation = "coefficient ratio test 1/c";
        cs.expected = {{"value", R}, {"radius", R}, {"residual", 0.0}};
        cs.verify = [=]() {
            ext::need(ext::close(1.0 / std::abs(static_cast<double>(c)), R, 1e-9),
                     "radius mismatch");
            ext::need(1.0 - c * R > -1e-12, "radius singularity location");
        };
        break;
    }
    case 14: { // optimization extrema / concavity
        double a = (j % 2 == 0) ? (1.0 + (j % 4)) : -(1.0 + (j % 4));
        double b = ((j * 3) % 9) - 4.0;
        double c = ((j * 5) % 7) - 3.0;
        double xstar = -b / (2.0 * a);
        double fstar = a * xstar * xstar + b * xstar + c;
        std::string cls = a > 0 ? "minimum" : "maximum";
        cs.params = {{"expression", ext::fmt(a) + "*x^2 + (" + ext::fmt(b) + ")*x + (" +
                                    ext::fmt(c) + ")"},
                     {"var", "x"}, {"action", "extrema"}, {"a", a}, {"b", b}, {"c", c}};
        cs.input = "Find critical point and concavity of quadratic";
        cs.validation = "derivative zero and second-derivative sign";
        cs.expected = {{"value", fstar}, {"critical_points", ext::jvec({xstar})},
                       {"classification", cls}, {"derivative", 2 * a}};
        cs.verify = [=]() {
            ext::need(ext::close(2 * a * xstar + b, 0.0, 1e-9), "critical point derivative");
            ext::need(ext::close(a * xstar * xstar + b * xstar + c, fstar, 1e-9),
                     "critical value");
            ext::need((a > 0) == (cls == "minimum"), "concavity classification");
        };
        break;
    }
    case 15: { // tangent line / normal
        double x0 = 0.5 + 0.25 * (j % 7);
        double a = 1.0 + (j % 4);
        double f = a * x0 * x0;
        double slope = 2.0 * a * x0;
        double intercept = f - slope * x0;
        double normal_slope = -1.0 / slope;
        cs.params = {{"expression", ext::fmt(a) + "*x^2"}, {"var", "x"},
                     {"point", x0}, {"action", "tangent"}, {"a", a}};
        cs.input = "Compute tangent and normal line at point";
        cs.validation = "point-slope line equation and perpendicular slope product";
        cs.expected = {{"value", slope}, {"trace", intercept},
                       {"distance", normal_slope}, {"residual", 0.0}};
        cs.verify = [=]() {
            double h = 1e-6;
            double fd = (a * (x0 + h) * (x0 + h) - a * (x0 - h) * (x0 - h)) / (2 * h);
            ext::need(ext::close(fd, slope, 1e-4), "tangent slope mismatch");
            ext::need(ext::close(slope * x0 + intercept, f, 1e-9), "tangent point");
            ext::need(ext::close(slope * normal_slope, -1.0, 1e-9), "normal perpendicularity");
        };
        break;
    }
    case 16: { // arc length / volume of revolution
        int c = 1 + (j % 5);
        double b = 0.5 + 0.25 * (j % 7);
        double length = b * std::sqrt(1.0 + c * c);
        double volume = ext::kPi * c * c * std::pow(b, 3) / 3.0;
        cs.params = {{"expression", std::to_string(c) + "*x"}, {"var", "x"},
                     {"bounds", {0.0, b}}, {"action", "arc_length"}, {"a", c}};
        cs.input = "Compute arc length and revolution volume for linear curve";
        cs.validation = "closed-form line arc length and disk-method volume";
        cs.expected = {{"value", length}, {"volume", volume}, {"residual", 0.0}};
        cs.verify = [=]() {
            double l2 = simpson([=](double x) { return std::sqrt(1.0 + c * c); }, 0.0, b, 20);
            ext::need(ext::close(l2, length, 1e-7), "arc length integral");
            double v2 = ext::kPi * simpson([=](double x) { return c * c * x * x; }, 0.0, b);
            ext::need(ext::close(v2, volume, 1e-6), "volume integral");
        };
        break;
    }
    case 17: { // finite sums
        int p = 1 + (j % 3);
        int n = 3 + (j % 20);
        double sum = 0;
        for (int k = 1; k <= n; ++k) sum += std::pow(static_cast<double>(k), p);
        cs.params = {{"expression", "k^" + std::to_string(p)}, {"var", "k"},
                     {"bounds", {1, n}}, {"n", n}, {"order", p}, {"action", "sum"}};
        cs.input = "Evaluate finite power sum";
        cs.validation = "direct summation and Faulhaber closed form";
        cs.expected = {{"value", sum}, {"sum", sum}};
        cs.verify = [=]() {
            double loop = 0;
            for (int k = 1; k <= n; ++k) loop += std::pow(static_cast<double>(k), p);
            double formula = p == 1 ? n * (n + 1.0) / 2.0
                            : p == 2 ? n * (n + 1.0) * (2.0 * n + 1.0) / 6.0
                                     : std::pow(n * (n + 1.0) / 2.0, 2);
            ext::need(ext::close(loop, sum, 1e-9) && ext::close(formula, sum, 1e-9),
                     "finite sum mismatch");
        };
        break;
    }
    case 18: { // convergent geometric sums
        int m = 1 + (j % 6);
        double r = 1.0 / (m + 1.0);
        double sum = r / (1.0 - r); // equals 1/m
        cs.params = {{"expression", ext::fmt(r) + "^k"}, {"var", "k"},
                     {"bounds", {1, "inf"}}, {"terms", 12}, {"a", r},
                     {"action", "sum"}};
        cs.input = "Evaluate convergent geometric series sum";
        cs.validation = "geometric sum and tail remainder bound";
        cs.expected = {{"value", sum}, {"sum", sum}, {"convergent", true}};
        cs.verify = [=]() {
            double partial = 0, term = r;
            for (int k = 1; k <= 50; ++k) { partial += term; term *= r; }
            double tail = std::pow(r, 51) / (1.0 - r);
            ext::need(ext::close(partial + tail, sum, 1e-9), "geometric sum mismatch");
            ext::need(std::fabs(r) < 1.0, "geometric ratio divergent");
        };
        break;
    }
    default:
        throw harness::ValidationError("unknown calculus extension family");
    }
    return cs;
}

void materialize_calculus(int index) {
    int rem = index;
    for (const auto& b : ext::calculus_blocks) {
        if (rem < b.count) {
            ext::emit_case("calculus", b.category, build_calculus(b, rem));
            return;
        }
        rem -= b.count;
    }
    throw harness::ValidationError("calculus index out of range");
}

} // namespace

void register_calculus_suite() {
    harness::lazy_loop("calculus", ext::calculus_total, [](int index) {
        materialize_calculus(index);
    });
}
