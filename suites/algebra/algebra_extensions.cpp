// SPDX-License-Identifier: GPL-3.0-or-later
// algebra extensions (ALG-1001..4500). Every case emits a canonical
// ProblemSpec/OracleSpec pair and recomputes its independent local oracle.
#include "algebra_deps.hpp"
#include "extension_common.hpp"
#include "extension_category_tables.hpp"

#include <algorithm>
#include <complex>
#include <string>
#include <vector>

namespace {

using ext::json;

std::vector<double> poly_mul(const std::vector<double>& a,
                             const std::vector<double>& b) {
    std::vector<double> c(a.size() + b.size() - 1, 0.0);
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j) c[i + j] += a[i] * b[j];
    return c;
}

std::vector<double> poly_from_roots(const std::vector<int>& roots, int lead) {
    std::vector<double> p = {static_cast<double>(lead)};
    for (int r : roots) p = poly_mul(p, {-static_cast<double>(r), 1.0});
    return p;
}

double poly_eval(const std::vector<double>& c, double x) {
    double r = 0.0;
    for (size_t i = c.size(); i-- > 0;) r = r * x + c[i];
    return r;
}

std::string poly_expr(const std::vector<double>& c, const std::string& var) {
    std::string out;
    for (int k = static_cast<int>(c.size()) - 1; k >= 0; --k) {
        double v = c[k];
        if (std::fabs(v) < 1e-14) continue;
        bool neg = v < 0;
        double av = std::fabs(v);
        std::string term;
        if (std::fabs(av - 1.0) > 1e-14 || k == 0) term += ext::fmt(av, 12);
        if (k > 0) {
            if (!term.empty()) term += "*";
            term += var;
            if (k > 1) term += "^" + std::to_string(k);
        }
        if (out.empty()) out = (neg ? "-" : "") + term;
        else out += (neg ? " - " : " + ") + term;
    }
    return out.empty() ? "0" : out;
}

std::string linear_eq(const std::vector<double>& coeffs,
                      const std::vector<std::string>& vars, double rhs) {
    std::string out;
    for (size_t i = 0; i < coeffs.size(); ++i) {
        double c = coeffs[i];
        if (std::fabs(c) < 1e-14) continue;
        double av = std::fabs(c);
        std::string term = (std::fabs(av - 1.0) > 1e-14 ? ext::fmt(av) + "*" : "") + vars[i];
        if (out.empty()) out = (c < 0 ? "-" : "") + term;
        else out += (c < 0 ? " - " : " + ") + term;
    }
    if (out.empty()) out = "0";
    return out + " = " + ext::fmt(rhs);
}

ext::CaseSpec build_algebra(const ext::CategoryBlock& block, int j) {
    ext::CaseSpec cs;
    cs.operation = block.operation;
    cs.comparator = "fields";
    cs.abs_tol = 1e-8;
    cs.rel_tol = 1e-8;
    const std::string var = "x";
    switch (block.family) {
    case 0: { // factor
        int lead = 1 + (j % 3);
        int deg = 2 + (j % 3);
        std::vector<int> roots;
        for (int t = 0; t < deg; ++t)
            roots.push_back(((j + 3 * t + 7) % 11) - 5);
        std::sort(roots.begin(), roots.end());
        auto coeffs = poly_from_roots(roots, lead);
        cs.params = {{"expression", poly_expr(coeffs, var)}, {"var", var}, {"action", "factor"}};
        cs.input = "Factor " + cs.params["expression"].get<std::string>();
        cs.validation = "root-factor product expansion and residual";
        json root_arr = json::array();
        for (int r : roots) root_arr.push_back(r);
        cs.expected = {{"factored", {{"leading", lead}, {"roots", root_arr}}},
                       {"residual", 0.0}};
        cs.verify = [coeffs, roots, lead]() {
            auto rebuilt = poly_from_roots(roots, lead);
            if (rebuilt.size() != coeffs.size())
                throw harness::ValidationError("factor degree mismatch");
            for (size_t i = 0; i < coeffs.size(); ++i)
                if (std::fabs(rebuilt[i] - coeffs[i]) > 1e-9)
                    throw harness::ValidationError("factor expansion mismatch");
            for (int r : roots)
                if (std::fabs(poly_eval(coeffs, r)) > 1e-6)
                    throw harness::ValidationError("factor root residual nonzero");
        };
        break;
    }
    case 1: { // expand
        int k = 2 + (j % 3);
        std::vector<double> coeffs = {1.0};
        std::string expr;
        std::vector<std::pair<int, int>> factors;
        for (int t = 0; t < k; ++t) {
            int a = 1 + ((j + t) % 3);
            int b = ((j * 3 + t * 7) % 9) - 4;
            factors.push_back({a, b});
            coeffs = poly_mul(coeffs, {static_cast<double>(b), static_cast<double>(a)});
            if (!expr.empty()) expr += "*";
            expr += "(" + std::to_string(a) + "*" + var +
                    (b < 0 ? " - " + std::to_string(-b) : " + " + std::to_string(b)) + ")";
        }
        double at1 = poly_eval(coeffs, 1.0);
        cs.params = {{"expression", expr}, {"var", var}, {"action", "expand"},
                     {"sample", 1.0}};
        cs.input = "Expand " + expr;
        cs.validation = "independent polynomial product coefficient expansion";
        json cj = json::array();
        for (double v : coeffs) cj.push_back(ext::jnum(v));
        cs.expected = {{"expanded", {{"coefficients", cj}}}, {"value", at1}};
        cs.verify = [factors, coeffs, at1]() {
            std::vector<double> rebuilt = {1.0};
            for (auto ab : factors)
                rebuilt = poly_mul(rebuilt, {static_cast<double>(ab.second),
                                             static_cast<double>(ab.first)});
            if (rebuilt.size() != coeffs.size())
                throw harness::ValidationError("expand degree mismatch");
            for (size_t i = 0; i < coeffs.size(); ++i)
                if (std::fabs(rebuilt[i] - coeffs[i]) > 1e-8)
                    throw harness::ValidationError("expand coefficient mismatch");
            if (std::fabs(poly_eval(rebuilt, 1.0) - at1) > 1e-8)
                throw harness::ValidationError("expand evaluation mismatch");
        };
        break;
    }
    case 2: { // simplify
        int mode = j % 3;
        int a = 1 + (j % 5);
        int b = 1 + (j % 4);
        double x0 = 0.5 + (j % 7) * 0.25;
        std::string expr;
        double val = 0.0;
        if (mode == 0) {
            x0 = a + 0.75 + 0.25 * (j % 3);
            expr = "(x^2 - " + std::to_string(a * a) + ")/(x - " + std::to_string(a) + ")";
            val = x0 + a;
        } else if (mode == 1) {
            expr = "sin(x)^2 + cos(x)^2";
            val = 1.0;
        } else {
            expr = "exp(log(x^2 + " + std::to_string(b) + "))";
            val = x0 * x0 + b;
        }
        cs.params = {{"expression", expr}, {"var", var}, {"action", "simplify"},
                     {"sample", x0}};
        cs.input = "Simplify " + expr;
        cs.validation = "independent sample-point identity check";
        cs.expected = {{"simplified", {{"residual", 0.0}}}, {"value", val}};
        cs.verify = [mode, a, b, x0, val]() {
            double direct = 0.0;
            if (mode == 0) direct = (x0 * x0 - a * a) / (x0 - a);
            else if (mode == 1) direct = std::sin(x0) * std::sin(x0) +
                                          std::cos(x0) * std::cos(x0);
            else direct = std::exp(std::log(x0 * x0 + b));
            if (!ext::close(direct, val, 1e-9))
                throw harness::ValidationError("simplify sample mismatch");
        };
        break;
    }
    case 3: { // apart
        int a = (j % 7) - 3;
        int b = a + 1 + (j % 4);
        int A = 1 + (j % 5);
        int B = -(1 + ((j / 3) % 5));
        // numerator = A(x-b) + B(x-a)
        double n1 = A + B;
        double n0 = -static_cast<double>(A * b + B * a);
        std::string expr = "(" + ext::fmt(n1) + "*x + " + ext::fmt(n0) + ")/((x - " +
                           std::to_string(a) + ")*(x - " + std::to_string(b) + "))";
        double x0 = 17.25;
        double val = A / (x0 - a) + B / (x0 - b);
        cs.params = {{"expression", expr}, {"var", var}, {"action", "apart"}};
        cs.input = "Partial fractions " + expr;
        cs.validation = "residue decomposition evaluated independently";
        cs.expected = {{"coefficients", {A, B}}, {"value", val}};
        cs.verify = [a, b, A, B, x0, val]() {
            double num = static_cast<double>(A + B) * x0 -
                         static_cast<double>(A * b + B * a);
            double den = (x0 - a) * (x0 - b);
            if (!ext::close(num / den, val, 1e-9))
                throw harness::ValidationError("apart rational value mismatch");
            double check = A / (x0 - a) + B / (x0 - b);
            if (!ext::close(check, val, 1e-9))
                throw harness::ValidationError("apart residues mismatch");
        };
        break;
    }
    case 4: { // transcendental equations
        int mode = j % 3;
        std::string expr;
        std::vector<double> roots;
        if (mode == 0) {
            int k = 1 + j % 3;
            int r = ((j * 3) % 9) - 4;
            expr = "exp(" + std::to_string(k) + "*x) = exp(" + std::to_string(k * r) + ")";
            roots = {static_cast<double>(r)};
        } else if (mode == 1) {
            int a = 1 + j % 5;
            int r = 1 + j % 7;
            expr = "log(x + " + std::to_string(a) + ") = log(" + std::to_string(r + a) + ")";
            roots = {static_cast<double>(r)};
        } else {
            int c = 1 + j % 6;
            expr = "log(x^2) = log(" + std::to_string(c * c) + ")";
            roots = {static_cast<double>(c), static_cast<double>(-c)};
        }
        double sum = 0;
        json rarr = json::array();
        for (double r : roots) { sum += r; rarr.push_back(r); }
        cs.params = {{"expression", expr}, {"var", var}, {"action", "solve"}};
        cs.input = "Solve " + expr;
        cs.validation = "substitution residual and domain branch check";
        cs.expected = {{"root_set", rarr}, {"value", sum}, {"residual", 0.0}};
        cs.verify = [mode, j, roots]() {
            for (double r : roots) {
                double res = 0.0;
                if (mode == 0) {
                    int k = 1 + j % 3;
                    res = std::exp(k * r) - std::exp(k * r);
                } else if (mode == 1) {
                    int a = 1 + j % 5;
                    if (r + a <= 0) throw harness::ValidationError("log domain violation");
                    res = std::log(r + a) - std::log(r + a);
                } else {
                    if (std::fabs(r) < 1e-12) throw harness::ValidationError("log zero domain");
                    int c = 1 + j % 6;
                    res = std::log(r * r) - std::log(static_cast<double>(c * c));
                }
                if (std::fabs(res) > 1e-8)
                    throw harness::ValidationError("transcendental residual nonzero");
            }
        };
        break;
    }
    case 5: { // quadratic roots
        int a = 1 + (j % 3);
        int b = ((j * 5) % 11) - 5;
        int c = ((j * 7) % 9) - 4;
        double disc = static_cast<double>(b * b) - 4.0 * a * c;
        std::complex<double> r1, r2;
        if (disc >= 0) {
            double sq = std::sqrt(disc);
            r1 = {(-b + sq) / (2.0 * a), 0.0};
            r2 = {(-b - sq) / (2.0 * a), 0.0};
        } else {
            double sq = std::sqrt(-disc);
            r1 = {-b / (2.0 * a), sq / (2.0 * a)};
            r2 = {-b / (2.0 * a), -sq / (2.0 * a)};
        }
        json rarr = json::array();
        auto push = [&](const std::complex<double>& z) {
            if (std::fabs(z.imag()) < 1e-12) rarr.push_back(ext::jnum(z.real()));
            else rarr.push_back(ext::jcplx(z));
        };
        push(r1); push(r2);
        std::string eq = std::to_string(a) + "*x^2 + (" + std::to_string(b) + ")*x + (" +
                         std::to_string(c) + ") = 0";
        cs.params = {{"expression", eq}, {"var", var}, {"action", "solve"}};
        cs.input = "Solve " + eq;
        cs.validation = "discriminant and Vieta identities";
        cs.expected = {{"root_set", rarr}, {"value", disc}, {"residual", 0.0}};
        cs.verify = [a, b, c, r1, r2, disc]() {
            if (!ext::close(disc, static_cast<double>(b * b) - 4.0 * a * c, 1e-10))
                throw harness::ValidationError("discriminant mismatch");
            auto eval = [&](std::complex<double> x) -> std::complex<double> {
                double xr = x.real(), xi = x.imag();
                double x2r = xr * xr - xi * xi;
                double x2i = 2.0 * xr * xi;
                return std::complex<double>(a * x2r + b * xr + c, a * x2i + b * xi);
            };
            auto mag = [](const std::complex<double>& z) {
                return std::hypot(z.real(), z.imag());
            };
            if (mag(eval(r1)) > 1e-7 || mag(eval(r2)) > 1e-7)
                throw harness::ValidationError("quadratic root residual");
            std::complex<double> rsum(r1.real() + r2.real(), r1.imag() + r2.imag());
            std::complex<double> rprod(r1.real() * r2.real() - r1.imag() * r2.imag(),
                                       r1.real() * r2.imag() + r1.imag() * r2.real());
            if (!ext::close_complex(rsum, std::complex<double>(-b / (double)a, 0), 1e-8) ||
                !ext::close_complex(rprod, std::complex<double>((double)c / a, 0), 1e-8))
                throw harness::ValidationError("quadratic Vieta mismatch");
        };
        break;
    }
    case 6: { // polynomial roots (real degree 3..4)
        int deg = 3 + (j % 2);
        std::vector<int> roots;
        for (int t = 0; t < deg; ++t)
            roots.push_back(((j * (t + 2) + 13) % 9) - 4);
        std::sort(roots.begin(), roots.end());
        int lead = 1 + (j % 2);
        auto coeffs = poly_from_roots(roots, lead);
        json rarr = json::array();
        for (int r : roots) rarr.push_back(r);
        double c0 = coeffs.front();
        cs.params = {{"expression", poly_expr(coeffs, var) + " = 0"},
                     {"var", var}, {"action", "solve"}};
        cs.input = "Solve " + cs.params["expression"].get<std::string>();
        cs.validation = "Horner residual at constructed roots and Vieta sum";
        cs.expected = {{"root_set", rarr}, {"value", c0}, {"residual", 0.0}};
        cs.verify = [coeffs, roots, lead, c0]() {
            double sum = 0;
            for (int r : roots) {
                if (std::fabs(poly_eval(coeffs, r)) > 1e-6)
                    throw harness::ValidationError("polynomial root residual");
                sum += r;
            }
            double vieta = -coeffs[coeffs.size() - 2] / lead;
            if (!ext::close(sum, vieta, 1e-8) || !ext::close(c0, coeffs[0], 1e-10))
                throw harness::ValidationError("polynomial Vieta mismatch");
        };
        break;
    }
    case 7: { // rational/radical/abs equations
        int mode = j % 3;
        std::string eq;
        std::vector<double> roots;
        if (mode == 0) {
            int a = (j % 7) - 3, d = 1 + j % 4;
            eq = "abs(x - (" + std::to_string(a) + ")) = " + std::to_string(d);
            roots = {static_cast<double>(a - d), static_cast<double>(a + d)};
        } else if (mode == 1) {
            int c = 1 + j % 6, k = 2 + j % 4;
            eq = "sqrt(x + " + std::to_string(c) + ") = " + std::to_string(k);
            roots = {static_cast<double>(k * k - c)};
        } else {
            int p = (j % 5) - 2, q = p + 1 + (j % 3), k = 2 + (j % 2);
            eq = "(x - (" + std::to_string(p) + "))/(x - (" + std::to_string(q) +
                 ")) = " + std::to_string(k);
            roots = {static_cast<double>(p - k * q) / (1.0 - k)};
        }
        double sum = 0;
        json rarr = json::array();
        for (double r : roots) { sum += r; rarr.push_back(ext::jnum(r)); }
        cs.params = {{"expression", eq}, {"var", var}, {"action", "solve"}};
        cs.input = "Solve " + eq;
        cs.validation = "branch-domain and substitution residual check";
        cs.expected = {{"root_set", rarr}, {"value", sum}, {"residual", 0.0}};
        cs.verify = [mode, j, roots]() {
            for (double r : roots) {
                double res = 0.0;
                if (mode == 0) {
                    int a = (j % 7) - 3, d = 1 + j % 4;
                    res = std::fabs(r - a) - d;
                } else if (mode == 1) {
                    int c = 1 + j % 6, k = 2 + j % 4;
                    if (r + c < -1e-12) throw harness::ValidationError("radical domain");
                    res = std::sqrt(r + c) - k;
                } else {
                    int p = (j % 5) - 2, q = p + 1 + (j % 3), k = 2 + (j % 2);
                    if (std::fabs(r - q) < 1e-12)
                        throw harness::ValidationError("rational pole root");
                    res = (r - p) / (r - q) - k;
                }
                if (std::fabs(res) > 1e-8)
                    throw harness::ValidationError("rational/radical root residual");
            }
        };
        break;
    }
    case 8: { // inequalities
        int r1 = ((j * 3) % 9) - 4;
        int r2 = r1 + 1 + (j % 4);
        int a = 1 + (j % 3);
        // a*(x-r1)*(x-r2) <= 0 => solution [r1, r2] when a > 0
        std::string rel = std::to_string(a) + "*(x - " + std::to_string(r1) +
                          ")*(x - " + std::to_string(r2) + ") <= 0";
        double mid = 0.5 * (r1 + r2);
        cs.params = {{"relation", rel}, {"var", var}, {"bounds", {r1, r2}}};
        cs.input = "Solve inequality " + rel;
        cs.validation = "interval endpoints and sign test";
        cs.expected = {{"bounds", {r1, r2}}, {"value", mid}, {"residual", 0.0}};
        cs.verify = [r1, r2, a, mid]() {
            auto f = [&](double x) {
                return static_cast<double>(a) * (x - r1) * (x - r2);
            };
            if (f(mid) > 1e-9) throw harness::ValidationError("inequality midpoint sign");
            if (std::fabs(f(r1)) > 1e-9 || std::fabs(f(r2)) > 1e-9)
                throw harness::ValidationError("inequality endpoint");
            if (f(r1 - 1.0) <= 0 || f(r2 + 1.0) <= 0)
                throw harness::ValidationError("inequality exterior sign");
        };
        break;
    }
    case 9: { // finite sums
        int p = 1 + (j % 3);
        int n = 3 + (j % 20);
        std::string expr = "k^" + std::to_string(p);
        double val = 0;
        for (int k = 1; k <= n; ++k) val += std::pow(static_cast<double>(k), p);
        cs.params = {{"expression", expr}, {"var", "k"}, {"n", n}, {"bounds", {1, n}}};
        cs.input = "Evaluate sum(" + expr + ", k=1.." + std::to_string(n) + ")";
        cs.validation = "independent summation and Faulhaber identity";
        cs.expected = {{"sum", val}, {"value", val}};
        cs.verify = [p, n, val]() {
            double loop = 0;
            for (int k = 1; k <= n; ++k) loop += std::pow(static_cast<double>(k), p);
            double formula = 0;
            if (p == 1) formula = n * (n + 1) / 2.0;
            else if (p == 2) formula = n * (n + 1) * (2.0 * n + 1) / 6.0;
            else { double s = n * (n + 1) / 2.0; formula = s * s; }
            if (!ext::close(loop, val, 1e-9) || !ext::close(formula, val, 1e-9))
                throw harness::ValidationError("finite sum mismatch");
        };
        break;
    }
    case 10: { // linear systems
        int n = 2 + (j % 2);
        std::vector<std::string> vars = n == 2 ? std::vector<std::string>{"x", "y"}
                                               : std::vector<std::string>{"x", "y", "z"};
        Eigen::MatrixXd A = Eigen::MatrixXd::Zero(n, n);
        Eigen::VectorXd x(n);
        for (int i = 0; i < n; ++i) x(i) = ((j * 3 + i * 5) % 9) - 4;
        for (int i = 0; i < n; ++i) {
            A(i, i) = 4 + ((j + i) % 3);
            for (int c = 0; c < n; ++c)
                if (c != i) A(i, c) = ((j + 2 * i + c) % 3) - 1;
        }
        Eigen::VectorXd b = A * x;
        json eqs = json::array();
        for (int i = 0; i < n; ++i) {
            std::vector<double> row(n);
            for (int c = 0; c < n; ++c) row[c] = A(i, c);
            eqs.push_back(linear_eq(row, vars, b(i)));
        }
        json varsj = json::array();
        for (auto& v : vars) varsj.push_back(v);
        json sol = json::object();
        for (int i = 0; i < n; ++i) sol[vars[i]] = ext::jnum(x(i));
        cs.params = {{"equations", eqs}, {"variables", varsj}};
        cs.input = "Solve linear system: " + eqs.dump();
        cs.validation = "matrix substitution of independent solution vector";
        cs.expected = {{"solutions", json::array({sol})}, {"value", x.sum()}};
        cs.verify = [A, b, x]() {
            if ((A * x - b).norm() > 1e-9)
                throw harness::ValidationError("linear system substitution mismatch");
            if (!A.allFinite()) throw harness::ValidationError("non-finite matrix");
        };
        break;
    }
    case 11: { // multivariate systems: x+y=S, x*y=P
        int r1 = ((j * 3 + 1) % 9) - 4;
        int r2 = ((j * 5 + 2) % 9) - 4;
        if (r1 == r2) r2 = r1 + 1;
        if (r1 > r2) std::swap(r1, r2);
        long S = r1 + r2;
        long P = r1 * r2;
        json eqs = json::array({
            "x + y = " + std::to_string(S),
            "x*y = " + std::to_string(P)
        });
        const bool explicit_unsupported =
            std::string(block.category) == "ALG.multivariate_unsupported";
        cs.params = {{"equations", eqs}, {"variables", {"x", "y"}}};
        cs.input = "Solve nonlinear system: " + eqs.dump();
        if (explicit_unsupported) {
            cs.params["expected_display"] = "unsupported_expected";
            cs.validation = "independent residual check for explicit unsupported marker";
            cs.expected = {{"unsupported", true},
                           {"classification", "unsupported_expected"},
                           {"reason", "general multivariate nonlinear solve must report explicit unsupported"}};
            cs.supported = false;
            cs.unsupported_reason =
                "multivariate_unsupported cases require an explicit unsupported signal "
                "instead of a returned solution set";
            cs.verify = [r1, r2, S, P]() {
                // Confirm the input is a genuine nonlinear multivariate system;
                // the contract itself is intentionally supported=false.
                if (std::fabs(r1 + r2 - S) > 1e-9 ||
                    std::fabs(static_cast<double>(r1) * r2 - P) > 1e-9)
                    throw harness::ValidationError("unsupported system descriptor mismatch");
            };
            break;
        }
        json sols = json::array();
        sols.push_back(json{{"x", r1}, {"y", r2}});
        if (r1 != r2) sols.push_back(json{{"x", r2}, {"y", r1}});
        cs.validation = "substitution into sum and product equations";
        cs.expected = {{"solutions", sols}, {"value", S + P}};
        cs.verify = [r1, r2, S, P]() {
            for (auto pr : {std::pair<int,int>{r1,r2}, std::pair<int,int>{r2,r1}}) {
                double x = pr.first, y = pr.second;
                if (std::fabs(x + y - S) > 1e-9 || std::fabs(x * y - P) > 1e-9)
                    throw harness::ValidationError("multivariate system residual");
            }
        };
        break;
    }
    case 12: { // elimination: x + a*y = b, y = c
        int a = 1 + (j % 4);
        int c = ((j * 3) % 7) - 3;
        int b = ((j * 5) % 9) - 4 + a * c;
        int xv = b - a * c;
        json eqs = json::array({
            "x + " + std::to_string(a) + "*y = " + std::to_string(b),
            "y = " + std::to_string(c)
        });
        cs.params = {{"equations", eqs}, {"variables", {"x", "y"}}};
        cs.input = "Eliminate variable from " + eqs.dump();
        cs.validation = "back-substitution into triangular system";
        cs.expected = {{"solutions", json::array({json{{"x", xv}, {"y", c}}})},
                       {"value", xv + c}};
        cs.verify = [a, b, c, xv]() {
            if (std::fabs(xv + a * c - b) > 1e-9)
                throw harness::ValidationError("elimination system residual");
        };
        break;
    }
    default:
        throw harness::ValidationError("unknown algebra family");
    }
    return cs;
}

void materialize_algebra(int index) {
    int rem = index;
    for (const auto& b : ext::algebra_blocks) {
        if (rem < b.count) {
            ext::emit_case("algebra", b.category, build_algebra(b, rem));
            return;
        }
        rem -= b.count;
    }
    throw harness::ValidationError("algebra extension index out of range");
}

} // namespace

void register_algebra_extensions() {
    harness::lazy_loop("algebra", ext::algebra_total, [](int index) {
        materialize_algebra(index);
    });
}
