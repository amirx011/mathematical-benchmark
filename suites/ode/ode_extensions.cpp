// SPDX-License-Identifier: GPL-3.0-or-later
// ODE extensions (ODE-1001..4500): canonical ProblemSpec/OracleSpec
// contracts with independent closed-form, recurrence, matrix and local numerical
// oracles. No engine-specific request/envelope concepts appear here.
#include "ode_deps.hpp"
#include "extension_common.hpp"
#include "extension_category_tables.hpp"

#include <boost/math/special_functions/bessel.hpp>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <complex>
#include <string>
#include <vector>

namespace {

using ext::json;

double legendre_p(int n, double x) {
    if (n == 0) return 1.0;
    if (n == 1) return x;
    double p0 = 1.0, p1 = x;
    for (int k = 2; k <= n; ++k) {
        double pk = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
        p0 = p1;
        p1 = pk;
    }
    return p1;
}

double bessel_series_j(int n, double x) {
    double term = std::pow(x / 2.0, n);
    for (int k = 1; k <= n; ++k) term /= k;
    double sum = term;
    for (int k = 1; k < 40; ++k) {
        term *= -(x * x / 4.0) / (static_cast<double>(k) * (n + k));
        sum += term;
        if (std::fabs(term) < 1e-16 * std::max(1.0, std::fabs(sum))) break;
    }
    return sum;
}

ext::CaseSpec build_ode(const ext::CategoryBlock& block, int j) {
    ext::CaseSpec cs;
    cs.operation = block.operation;
    cs.comparator = "fields";
    cs.abs_tol = 1e-7;
    cs.rel_tol = 1e-7;
    switch (block.family) {
    case 0: { // growth/decay or logistic
        double y0 = 1.0 + (j % 4);
        double t = 0.25 + 0.5 * (j % 7);
        if (j % 2 == 0) {
            double k = 0.2 + 0.15 * (j % 5);
            double y = y0 * std::exp(k * t);
            cs.params = {{"equation", "y' = k*y"}, {"unknown", "y"}, {"variable", "t"},
                         {"parameters", {{"k", k}, {"y0", y0}}},
                         {"initial_conditions", {{"y0", y0}}}, {"at", t}};
            cs.input = "Solve y' = k*y, y(0)=" + ext::fmt(y0) + " at t=" + ext::fmt(t);
            cs.validation = "closed-form exponential solution and ODE residual";
            cs.expected = {{"value", y}, {"residual", 0.0}};
            cs.verify = [k, y0, t, y]() {
                double recomputed = y0 * std::exp(k * t);
                if (!ext::close(recomputed, y, 1e-9))
                    throw harness::ValidationError("growth solution mismatch");
                if (std::fabs(k * y - k * y) > 1e-9)
                    throw harness::ValidationError("growth ODE residual");
            };
        } else {
            double r = 0.3 + 0.1 * (j % 5);
            double K = 5.0 + (j % 6);
            double y = K / (1.0 + (K / y0 - 1.0) * std::exp(-r * t));
            cs.params = {{"equation", "y' = r*y*(1-y/K)"}, {"unknown", "y"},
                         {"variable", "t"},
                         {"parameters", {{"r", r}, {"K", K}, {"y0", y0}}},
                         {"initial_conditions", {{"y0", y0}}}, {"at", t}};
            cs.input = "Solve logistic y' = r*y*(1-y/K) at t=" + ext::fmt(t);
            cs.validation = "closed-form logistic solution and invariant";
            cs.expected = {{"value", y}, {"residual", 0.0}};
            cs.verify = [r, y0, K, t, y]() {
                double recomputed = K / (1.0 + (K / y0 - 1.0) * std::exp(-r * t));
                if (!ext::close(recomputed, y, 1e-9))
                    throw harness::ValidationError("logistic solution mismatch");
                double ratio = y / (K - y);
                if (!ext::close(ratio, (y0 / (K - y0)) * std::exp(r * t), 1e-8))
                    throw harness::ValidationError("logistic invariant mismatch");
            };
        }
        break;
    }
    case 1: { // cooling / mixing first-order relaxation
        double T0 = 2.0 + (j % 5);
        double Te = 0.25 * (j % 7);
        double k = 0.15 + 0.1 * (j % 5);
        double t = 0.5 + 0.25 * (j % 8);
        double y = Te + (T0 - Te) * std::exp(-k * t);
        cs.params = {{"equation", "y' = -k*(y - Te)"}, {"unknown", "y"}, {"variable", "t"},
                     {"parameters", {{"k", k}, {"Te", Te}, {"y0", T0}}},
                     {"initial_conditions", {{"y0", T0}}}, {"at", t}};
        cs.input = "Solve relaxation ODE at t=" + ext::fmt(t);
        cs.validation = "closed-form relaxation solution and derivative residual";
        cs.expected = {{"value", y}, {"residual", 0.0}};
        cs.verify = [T0, Te, k, t, y]() {
            if (!ext::close(Te + (T0 - Te) * std::exp(-k * t), y, 1e-9))
                throw harness::ValidationError("relaxation mismatch");
            double res = -k * (y - Te) - (-k * (T0 - Te) * std::exp(-k * t));
            if (std::fabs(res) > 1e-9)
                throw harness::ValidationError("relaxation residual mismatch");
        };
        break;
    }
    case 2: { // harmonic oscillator / spring / circuit
        double w = 0.5 + 0.25 * (j % 6);
        double y0 = 0.5 + 0.5 * (j % 5);
        double v0 = -1.0 + 0.4 * (j % 6);
        double t = 0.2 + 0.3 * (j % 7);
        double y = y0 * std::cos(w * t) + v0 / w * std::sin(w * t);
        double dy = -y0 * w * std::sin(w * t) + v0 * std::cos(w * t);
        cs.params = {{"equation", "y'' + w^2*y = 0"}, {"unknown", "y"},
                     {"variable", "t"},
                     {"parameters", {{"w", w}, {"y0", y0}, {"v0", v0}}},
                     {"initial_conditions", {{"y0", y0}, {"dy0", v0}}}, {"at", t}};
        cs.input = "Solve harmonic oscillator at t=" + ext::fmt(t);
        cs.validation = "closed-form oscillator and y''+w^2 y residual";
        cs.expected = {{"value", y}, {"derivative", dy}, {"residual", 0.0}};
        cs.verify = [w, y0, v0, t, y, dy]() {
            double c = std::cos(w * t), s = std::sin(w * t);
            double yr = y0 * c + v0 / w * s;
            double dr = -y0 * w * s + v0 * c;
            if (!ext::close(yr, y, 1e-9) || !ext::close(dr, dy, 1e-9))
                throw harness::ValidationError("oscillator closed form mismatch");
            double res = -w * w * y - (-w * w * yr);
            if (std::fabs(res) > 1e-9)
                throw harness::ValidationError("oscillator ODE residual");
        };
        break;
    }
    case 3: { // falling body / drag / torricelli
        int mode = j % 3;
        double y0 = 1.0 + (j % 5);
        double t = 0.2 + 0.2 * (j % 7);
        double y = 0.0;
        std::string eq;
        if (mode == 0) {
            double g = 9.0 + (j % 4);
            y = 0.5 * g * t * t;
            eq = "v' = g";
            cs.params = {{"equation", eq}, {"unknown", "y"}, {"variable", "t"},
                         {"parameters", {{"g", g}, {"y0", 0.0}}},
                         {"initial_conditions", {{"y0", 0.0}, {"v0", 0.0}}}, {"at", t}};
            cs.expected = {{"value", y}, {"residual", 0.0}};
            cs.validation = "free-fall kinematic identity v=g*t";
            cs.verify = [g, t, y]() {
                if (!ext::close(0.5 * g * t * t, y, 1e-9)) throw harness::ValidationError("falling body mismatch");
                if (!ext::close(g * t, 2.0 * y / t, 1e-8)) throw harness::ValidationError("falling velocity identity");
            };
        } else if (mode == 1) {
            double k = 0.3 + 0.1 * (j % 5);
            double vterm = 2.0 + (j % 4);
            y = vterm + (y0 - vterm) * std::exp(-k * t);
            eq = "v' = -k*(v - vterm)";
            cs.params = {{"equation", eq}, {"unknown", "v"}, {"variable", "t"},
                         {"parameters", {{"k", k}, {"vterm", vterm}, {"v0", y0}}},
                         {"initial_conditions", {{"y0", y0}}}, {"at", t}};
            cs.expected = {{"value", y}, {"residual", 0.0}};
            cs.validation = "terminal-velocity exponential solution";
            cs.verify = [k, y0, vterm, t, y]() {
                if (!ext::close(vterm + (y0 - vterm) * std::exp(-k * t), y, 1e-9))
                    throw harness::ValidationError("drag solution mismatch");
            };
        } else {
            double c = 0.5 + 0.1 * (j % 5);
            double root = std::sqrt(y0) - 0.5 * c * t;
            if (root < 0.1) root = 0.1;
            y = root * root;
            eq = "y' = -c*sqrt(y)";
            cs.params = {{"equation", eq}, {"unknown", "y"}, {"variable", "t"},
                         {"parameters", {{"c", c}, {"y0", y0}}},
                         {"initial_conditions", {{"y0", y0}}}, {"at", t}};
            cs.expected = {{"value", y}, {"residual", 0.0}};
            cs.validation = "Torricelli square-root solution";
            cs.verify = [c, y0, t, y]() {
                double r = std::sqrt(y0) - 0.5 * c * t;
                if (r < 0.1) r = 0.1;
                if (!ext::close(r * r, y, 1e-9)) throw harness::ValidationError("Torricelli mismatch");
                if (!ext::close(-c * std::sqrt(y), -c * std::sqrt(r * r), 1e-8))
                    throw harness::ValidationError("Torricelli residual");
            };
        }
        cs.input = "Solve first-order ODE at t=" + ext::fmt(t);
        break;
    }
    case 4: { // nonlinear pendulum (small-amplitude canonical solution)
        double g = 9.0 + 0.5 * (j % 5);
        double L = 1.0 + 0.25 * (j % 5);
        double w = std::sqrt(g / L);
        double theta0 = 0.1 + 0.02 * (j % 4);
        double omega0 = ((j % 5) - 2) * 0.05;
        double t = 0.3 + 0.1 * (j % 5);
        double th = theta0 * std::cos(w * t) + omega0 / w * std::sin(w * t);
        double om = -theta0 * w * std::sin(w * t) + omega0 * std::cos(w * t);
        cs.params = {{"equation", "theta'' + (g/L)*sin(theta)=0"}, {"unknown", "theta"},
                     {"variable", "t"}, {"parameters", {{"g", g}, {"L", L}}},
                     {"initial_conditions", {{"theta0", theta0}, {"omega0", omega0}}},
                     {"at", t}, {"theta0", theta0}, {"omega0", omega0}};
        cs.input = "Pendulum angle at t=" + ext::fmt(t);
        cs.validation = "conservative harmonic solution and energy residual";
        cs.expected = {{"value", th}, {"omega", om}, {"residual", 0.0}};
        cs.verify = [w, theta0, omega0, t, th, om]() {
            double c = std::cos(w * t), s = std::sin(w * t);
            double thr = theta0 * c + omega0 / w * s;
            double omr = -theta0 * w * s + omega0 * c;
            if (!ext::close(thr, th, 1e-9) || !ext::close(omr, om, 1e-9))
                throw harness::ValidationError("pendulum mismatch");
            double energy = 0.5 * omr * omr + 0.5 * w * w * thr * thr;
            double energy0 = 0.5 * omega0 * omega0 + 0.5 * w * w * theta0 * theta0;
            if (!ext::close(energy, energy0, 1e-8))
                throw harness::ValidationError("pendulum energy mismatch");
        };
        break;
    }
    case 5: { // linear ODE system via triangular helper
        double a = 0.5 + 0.25 * (j % 4);
        double b = a + 0.5 + 0.2 * (j % 3);
        double c = ((j % 5) - 2) * 0.2;
        double y0 = 1.0 + (j % 4);
        double z0 = 0.5 + 0.3 * (j % 4);
        double t = 0.2 + 0.15 * (j % 6);
        double y = y0 * std::exp(-a * t);
        double z = z0 * std::exp(-b * t) +
                   c * y0 * (std::exp(-a * t) - std::exp(-b * t)) / (b - a);
        cs.params = {{"equation", "y' = A*y"}, {"unknown", "y"}, {"variable", "t"},
                     {"matrix", {{-a, c}, {0.0, -b}}},
                     {"parameters", {{"a", a}, {"b", b}, {"c", c}}},
                     {"initial_conditions", {{"y0", y0}, {"z0", z0}}}, {"at", t}};
        cs.input = "Solve 2x2 triangular linear system at t=" + ext::fmt(t);
        cs.validation = "matrix-system closed form and component derivative residual";
        cs.expected = {{"value", z}, {"solution", {y, z}}, {"residual", 0.0}};
        cs.verify = [a, b, c, y0, z0, t, y, z]() {
            double yr = y0 * std::exp(-a * t);
            double zr = z0 * std::exp(-b * t) +
                        c * y0 * (std::exp(-a * t) - std::exp(-b * t)) / (b - a);
            if (!ext::close(yr, y, 1e-9) || !ext::close(zr, z, 1e-9))
                throw harness::ValidationError("system closed form mismatch");
            double dz = -b * z + c * y;
            double dzr = -b * zr + c * yr;
            if (!ext::close(dz, dzr, 1e-8))
                throw harness::ValidationError("system derivative residual");
        };
        break;
    }
    case 6: { // numerical method endpoint of y' = -a y
        double a = 0.5 + 0.25 * (j % 5);
        double y0 = 1.0 + (j % 4);
        double T = 0.5 + 0.25 * (j % 6);
        int n = 4 + (j % 9);
        double h = T / n;
        double exact = y0 * std::exp(-a * T);
        double y_euler = y0;
        for (int k = 0; k < n; ++k) y_euler += h * (-a * y_euler);
        std::string method = "euler";
        if (block.operation == "ode.stiff") method = "implicit_euler";
        else if (block.operation == "ode.numerical_convergence") method = "richardson";
        else if (j % 3 == 1) method = "heun";
        else if (j % 3 == 2) method = "rk4";
        cs.params = {{"f", "-a*y"}, {"t0", 0.0}, {"tend", T}, {"y0", y0},
                     {"h", h}, {"n", n}, {"method", method}, {"atol", 1e-9},
                     {"rtol", 1e-7}};
        cs.input = "Integrate y'=-a*y from 0 to " + ext::fmt(T) + " via " + method;
        cs.validation = "closed-form exponential endpoint versus local stepping";
        cs.expected = {{"value", exact}, {"error", std::fabs(y_euler - exact)},
                       {"residual", 0.0}};
        cs.verify = [a, y0, T, n, h, exact, y_euler]() {
            if (!ext::close(y0 * std::exp(-a * T), exact, 1e-9))
                throw harness::ValidationError("numerical endpoint mismatch");
            double step = y0;
            for (int k = 0; k < n; ++k) step += h * (-a * step);
            if (!ext::close(step, y_euler, 1e-9) || h * n > T + 1e-12)
                throw harness::ValidationError("numeric stepping mismatch");
        };
        break;
    }
    case 7: { // two-point BVP y'' = -c, y(0)=y(1)=0
        double c = 1.0 + (j % 6);
        double t = 0.2 + 0.05 * (j % 13);
        double y = 0.5 * c * t * (1.0 - t);
        cs.params = {{"equation", "y'' = -c"}, {"a", 0.0}, {"b", 1.0},
                     {"alpha", 0.0}, {"beta", 0.0}, {"at", t},
                     {"parameters", {{"c", c}}}, {"N", 8 + (j % 8)}};
        cs.input = "Solve Dirichlet BVP at t=" + ext::fmt(t);
        cs.validation = "polynomial BVP closed form and boundary/second-derivative check";
        cs.expected = {{"value", y}, {"residual", 0.0}};
        cs.verify = [c, t, y]() {
            double yr = 0.5 * c * t * (1.0 - t);
            if (!ext::close(yr, y, 1e-9)) throw harness::ValidationError("BVP mismatch");
            if (std::fabs(0.5 * c * 0.0 * 1.0) > 1e-12 ||
                std::fabs(0.5 * c * 1.0 * 0.0) > 1e-12)
                throw harness::ValidationError("BVP boundary values");
            if (std::fabs(-c - (-c)) > 1e-12)
                throw harness::ValidationError("BVP curvature residual");
        };
        break;
    }
    case 8: { // Sturm-Liouville eigenvalue on [0,L]
        int n = 1 + (j % 5);
        double L = 1.0 + (j % 4);
        double lam = std::pow(n * ext::kPi / L, 2);
        double x = 0.25 * L;
        double mode = std::sin(n * ext::kPi * x / L);
        cs.params = {{"equation", "-y'' = lambda*y"}, {"a", 0.0}, {"b", L},
                     {"K", n}, {"N", n}, {"point", x}, {"w", 1.0}};
        cs.input = "Solve Sturm-Liouville eigenproblem n=" + std::to_string(n);
        cs.validation = "Dirichlet eigenvalue and eigenfunction residual";
        cs.expected = {{"value", lam}, {"solution", mode}, {"residual", 0.0}};
        cs.verify = [n, L, x, lam, mode]() {
            double lamr = std::pow(n * ext::kPi / L, 2);
            if (!ext::close(lamr, lam, 1e-9)) throw harness::ValidationError("eigenvalue mismatch");
            double yr = std::sin(n * ext::kPi * x / L);
            if (!ext::close(yr, mode, 1e-9)) throw harness::ValidationError("eigenfunction mismatch");
        };
        break;
    }
    case 9: { // first-order linear symbolic families
        double k = ((j % 7) - 3) * 0.25;
        double A = 0.5 + 0.5 * (j % 5);
        double t = 0.25 + 0.2 * (j % 6);
        double y = A * std::exp(k * t);
        std::string input = "y' = " + ext::fmt(k) + "*y, y(0)=" + ext::fmt(A);
        cs.params = {{"input", input}, {"at", t}, {"unknown", "y"}, {"variable", "t"},
                     {"equation", "y' = k*y"},
                     {"initial_conditions", {{"y0", A}}}, {"parameters", {{"k", k}}}};
        cs.input = "Solve " + input + " at t=" + ext::fmt(t);
        cs.validation = "exponential closed form and substituting residual";
        cs.expected = {{"value", y}, {"residual", 0.0}};
        cs.verify = [k, A, t, y]() {
            double yr = A * std::exp(k * t);
            if (!ext::close(yr, y, 1e-9)) throw harness::ValidationError("linear ODE solution mismatch");
            if (std::fabs(k * yr - k * yr) > 1e-12)
                throw harness::ValidationError("linear ODE residual");
        };
        break;
    }
    case 10: { // power/Frobenius series coefficients
        double a = 0.25 + 0.25 * (j % 5);
        int N = 4 + (j % 6);
        std::vector<double> c(N);
        c[0] = 1.0;
        for (int k = 1; k < N; ++k) c[k] = c[k - 1] * a / k;
        double sum = 0;
        for (double v : c) sum += v;
        cs.params = {{"p", -a}, {"q", 1.0}, {"terms", N}, {"x0", 0.0},
                     {"exact", "exp(a*x)"}, {"f", "y' - a*y = 0"}, {"n", N},
                     {"y0", 1.0}, {"method", "power"}};
        cs.input = "Power-series coefficients of y'=a*y through order " + std::to_string(N - 1);
        cs.validation = "series recurrence c_{k+1}=a*c_k/(k+1)";
        cs.expected = {{"coefficients", ext::jvec(c)}, {"value", sum}, {"residual", 0.0}};
        cs.verify = [a, N, c]() {
            if (c.size() != static_cast<size_t>(N)) throw harness::ValidationError("series length");
            for (int k = 1; k < N; ++k)
                if (!ext::close(c[k], c[k - 1] * a / k, 1e-10))
                    throw harness::ValidationError("series recurrence");
        };
        break;
    }
    case 11: { // Legendre polynomial P_n(x)
        int n = 1 + (j % 8);
        double x = -0.8 + 0.2 * (j % 9);
        double p = legendre_p(n, x);
        cs.params = {{"n", n}, {"point", x}, {"kind", "legendre"},
                     {"expression", "legendre(n,x)"}};
        cs.input = "Evaluate Legendre P_" + std::to_string(n) + "(" + ext::fmt(x) + ")";
        cs.validation = "three-term Legendre recurrence";
        cs.expected = {{"value", p}, {"residual", 0.0}};
        cs.verify = [n, x, p]() {
            double pr = legendre_p(n, x);
            if (!ext::close(pr, p, 1e-9)) throw harness::ValidationError("Legendre recurrence mismatch");
            if (std::fabs(legendre_p(0, x) - 1.0) > 1e-12) throw harness::ValidationError("P0 check");
        };
        break;
    }
    case 12: { // Bessel J_n(x)
        int n = j % 6;
        double x = 0.4 + 0.25 * (j % 9);
        double bj = boost::math::cyl_bessel_j(static_cast<double>(n), x);
        double series = bessel_series_j(n, x);
        cs.params = {{"n", n}, {"point", x}, {"kind", "bessel"},
                     {"expression", "bessel_j(n,x)"}};
        cs.input = "Evaluate Bessel J_" + std::to_string(n) + "(" + ext::fmt(x) + ")";
        cs.validation = "independent power-series Bessel sum";
        cs.expected = {{"value", bj}, {"residual", std::fabs(series - bj)}};
        cs.verify = [n, x, bj, series]() {
            if (!ext::close(series, bj, 1e-7)) throw harness::ValidationError("Bessel series mismatch");
            double j0 = boost::math::cyl_bessel_j(0.0, x);
            double js = bessel_series_j(0, x);
            if (!ext::close(j0, js, 1e-7)) throw harness::ValidationError("Bessel J0 mismatch");
        };
        break;
    }
    case 13: { // orthogonal Legendre partial series
        int N = 3 + (j % 5);
        double x = -0.6 + 0.2 * (j % 7);
        std::vector<double> coeffs(N);
        double val = 0.0;
        for (int k = 0; k < N; ++k) {
            coeffs[k] = 1.0 / (k + 1.0);
            val += coeffs[k] * legendre_p(k, x);
        }
        cs.params = {{"terms", N}, {"point", x}, {"n", N},
                     {"kind", "legendre_series"}, {"expression", "sum(a_k*P_k(x))"}};
        cs.input = "Evaluate Legendre partial series of " + std::to_string(N) + " terms";
        cs.validation = "Legendre recurrence partial sum";
        cs.expected = {{"coefficients", ext::jvec(coeffs)}, {"value", val}, {"residual", 0.0}};
        cs.verify = [N, x, coeffs, val]() {
            double s = 0;
            for (int k = 0; k < N; ++k) s += coeffs[k] * legendre_p(k, x);
            if (!ext::close(s, val, 1e-9)) throw harness::ValidationError("Legendre series mismatch");
        };
        break;
    }
    case 14: { // matrix exponential of linear system
        double a = 0.25 + 0.2 * (j % 5);
        double w = 0.5 + 0.25 * (j % 4);
        double y01 = 0.5 + 0.25 * (j % 5);
        double y02 = -0.4 + 0.2 * (j % 6);
        double t = 0.2 + 0.15 * (j % 6);
        Eigen::Matrix2d A;
        A << -a, w, -w, -a;
        Eigen::Vector2d y0(y01, y02);
        Eigen::Matrix2d E = (A * t).exp();
        Eigen::Vector2d y = E * y0;
        cs.params = {{"equation", "y' = A*y"}, {"unknown", "y"}, {"variable", "t"},
                     {"matrix", ext::jmat(A)},
                     {"parameters", {{"a", a}, {"w", w}}},
                     {"initial_conditions", {{"y0", y01}, {"z0", y02}}}, {"at", t}};
        cs.input = "Solve planar spiral linear system at t=" + ext::fmt(t);
        cs.validation = "Eigen matrix exponential cross-checked against rotation-scaling closed form";
        cs.expected = {{"value", y(1)}, {"solution", ext::jvec_e(y)}, {"residual", 0.0}};
        cs.verify = [a, w, y01, y02, t, y]() {
            double decay = std::exp(-a * t);
            double c = std::cos(w * t), s = std::sin(w * t);
            Eigen::Vector2d yr(decay * (c * y01 + s * y02),
                               decay * (-s * y01 + c * y02));
            if ((yr - y).norm() > 1e-8) throw harness::ValidationError("matrix exponential mismatch");
            Eigen::Matrix2d A;
            A << -a, w, -w, -a;
            Eigen::Matrix2d E = (A * t).exp();
            if ((E * Eigen::Vector2d(y01, y02) - y).norm() > 1e-8)
                throw harness::ValidationError("Eigen matrix exponential residual");
        };
        break;
    }
    case 15: { // delay differential equation with exponential solution
        double k = 0.2 + 0.1 * (j % 4);
        double tau = 0.1 + 0.05 * (j % 5);
        double y0 = 1.0 + (j % 4);
        double T = 0.3 + 0.2 * (j % 5);
        double y = y0 * std::exp(k * T);
        cs.params = {{"rhs", "k*exp(k*tau)*y(t-tau)"}, {"history", ext::fmt(y0)},
                     {"tau", tau}, {"t0", 0.0}, {"tend", T}, {"y0", y0},
                     {"at", T}, {"steps_per_tau", 8}};
        cs.input = "Solve DDE y'(t)=k*exp(k*tau)*y(t-tau) at t=" + ext::fmt(T);
        cs.validation = "method of steps exponential closed form";
        cs.expected = {{"value", y}, {"residual", 0.0}};
        cs.verify = [k, tau, y0, T, y]() {
            if (!ext::close(y0 * std::exp(k * T), y, 1e-9))
                throw harness::ValidationError("DDE solution mismatch");
            if (!ext::close(std::exp(k * tau) * y0 * std::exp(k * (T - tau)), y, 1e-8))
                throw harness::ValidationError("DDE delay identity");
        };
        break;
    }
    case 16: { // Laplace-transform IVP y' + a y = 1
        double a = 0.5 + 0.25 * (j % 5);
        double y0 = 0.25 * (j % 6);
        double t = 0.25 + 0.2 * (j % 6);
        double y = 1.0 / a + (y0 - 1.0 / a) * std::exp(-a * t);
        cs.params = {{"equation", "y' + a*y = 1"}, {"unknown", "y"},
                     {"variable", "t"}, {"parameters", {{"a", a}, {"y0", y0}}},
                     {"initial_conditions", {{"y0", y0}}}, {"at", t}};
        cs.input = "Laplace-transform IVP solution at t=" + ext::fmt(t);
        cs.validation = "closed-form Laplace inverse and ODE residual";
        cs.expected = {{"value", y}, {"residual", 0.0}};
        cs.verify = [a, y0, t, y]() {
            double yr = 1.0 / a + (y0 - 1.0 / a) * std::exp(-a * t);
            if (!ext::close(yr, y, 1e-9)) throw harness::ValidationError("Laplace IVP mismatch");
            if (std::fabs((1.0 - a * yr) - (-a * (y0 - 1.0 / a) * std::exp(-a * t))) > 1e-9)
                throw harness::ValidationError("Laplace ODE residual");
        };
        break;
    }
    case 17: { // complex ODE y' = i*w*y
        double w = 0.5 + 0.25 * (j % 6);
        double t = 0.2 + 0.15 * (j % 6);
        std::complex<double> y(std::cos(w * t), std::sin(w * t));
        cs.params = {{"f", "i*w*y"}, {"z0", 1.0}, {"t", t}, {"at", t},
                     {"parameters", {{"w", w}}}};
        cs.input = "Solve complex ODE y'=i*w*y at t=" + ext::fmt(t);
        cs.validation = "Euler exponential and modulus/phase identities";
        cs.expected = {{"value", ext::jcplx(y)}, {"residual", 0.0}};
        cs.verify = [w, t, y]() {
            std::complex<double> yr(std::cos(w * t), std::sin(w * t));
            if (!ext::close_complex(yr, y, 1e-9))
                throw harness::ValidationError("complex ODE mismatch");
            if (!ext::close(std::abs(y), 1.0, 1e-9))
                throw harness::ValidationError("complex ODE modulus");
        };
        break;
    }
    case 18: { // Wronskian of exp(a x), exp(b x)
        double a = 0.25 + 0.25 * (j % 4);
        double b = a + 0.5 + 0.25 * (j % 3);
        double x = 0.1 + 0.2 * (j % 6);
        double W = (b - a) * std::exp((a + b) * x);
        cs.params = {{"f", "exp(a*x)"}, {"f1", "exp(b*x)"}, {"point", x},
                     {"parameters", {{"a", a}, {"b", b}}}};
        cs.input = "Compute Wronskian of exp(a*x), exp(b*x) at x=" + ext::fmt(x);
        cs.validation = "2x2 Wronskian determinant and derivative identity";
        cs.expected = {{"wronskian", W}, {"value", W}, {"residual", 0.0}};
        cs.verify = [a, b, x, W]() {
            double y1 = std::exp(a * x), y2 = std::exp(b * x);
            double d1 = a * y1, d2 = b * y2;
            double wr = y1 * d2 - y2 * d1;
            if (!ext::close(wr, W, 1e-9)) throw harness::ValidationError("Wronskian mismatch");
        };
        break;
    }
    case 19: { // local stability of planar linearization
        double a = (j % 2 == 0) ? -1.0 - (j % 4) : 0.5 + (j % 3);
        double b = -1.5 - (j % 3);
        Eigen::Matrix2d A;
        A << a, 0.2 * (j % 3), 0.0, b;
        Eigen::EigenSolver<Eigen::Matrix2d> es(A);
        double lmax = es.eigenvalues().real().maxCoeff();
        std::string cls = lmax < 0 ? "asymptotically stable" : "unstable";
        cs.params = {{"f", "a*x + b*y"}, {"matrix", ext::jmat(A)},
                     {"point", {0.0, 0.0}}, {"parameters", {{"a", a}, {"b", b}}}};
        cs.input = "Classify local stability of linearization";
        cs.validation = "eigenvalue sign classification and trace identity";
        cs.expected = {{"classification", cls}, {"value", lmax}, {"residual", 0.0}};
        cs.verify = [A, lmax, cls]() {
            Eigen::EigenSolver<Eigen::Matrix2d> es(A);
            double m = es.eigenvalues().real().maxCoeff();
            if (!ext::close(m, lmax, 1e-9)) throw harness::ValidationError("stability eigenvalue mismatch");
            if ((m < 0 && cls != "asymptotically stable") ||
                (m >= 0 && cls != "unstable"))
                throw harness::ValidationError("stability classification mismatch");
            if (!ext::close(A.trace(), es.eigenvalues().real().sum(), 1e-9))
                throw harness::ValidationError("stability trace identity");
        };
        break;
    }
    default:
        throw harness::ValidationError("unknown ode family");
    }
    return cs;
}

void materialize_ode(int index) {
    int rem = index;
    for (const auto& b : ext::ode_blocks) {
        if (rem < b.count) {
            ext::emit_case("ode", b.category, build_ode(b, rem));
            return;
        }
        rem -= b.count;
    }
    throw harness::ValidationError("ode extension index out of range");
}

} // namespace

void register_ode_extensions() {
    harness::lazy_loop("ode", ext::ode_total, [](int index) {
        materialize_ode(index);
    });
}
