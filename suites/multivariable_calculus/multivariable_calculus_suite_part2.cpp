// SPDX-License-Identifier: GPL-3.0-or-later
// multivariable_calculus_suite suite case builders, part 2.
#include "multivariable_calculus_suite_helpers.hpp"

namespace mvc_gen {


void build_coordinates_case(int local) {
    json params, expected;
    std::string input;
    if (local < 60) {
        const int r = 1 + (local % 9);
        const int theta = 10 + 5 * (local / 9);
        params = {{"system", "polar"}, {"r", r}, {"theta", theta},
                  {"angle_unit", "degrees"}};
        expected = mvch::coordinate_expected("polar", r, 0.0, theta, 0.0, 0.0, "coords");
        input = "polar coordinate Jacobian at r=" + std::to_string(r) +
                ", theta=" + std::to_string(theta) + " deg";
    } else if (local < 110) {
        const int j = local - 60;
        const int r = 1 + (j % 5);
        const int theta = 10 + 5 * ((j / 5) % 5);
        const int z = -2 + (j / 25);
        params = {{"system", "cylindrical"}, {"r", r}, {"theta", theta}, {"z", z},
                  {"angle_unit", "degrees"}};
        expected = mvch::coordinate_expected("cylindrical", r, 0.0, theta, 0.0, z, "coords");
        input = "cylindrical coordinate Jacobian at r=" + std::to_string(r) +
                ", theta=" + std::to_string(theta) + " deg, z=" + std::to_string(z);
    } else {
        const int j = local - 110;
        const int rho = 1 + (j % 5);
        const int theta = 10 + 5 * ((j / 5) % 5);
        const int phi = 15 + 5 * (j / 25);
        params = {{"system", "spherical"}, {"rho", rho}, {"theta", theta},
                  {"phi", phi}, {"angle_unit", "degrees"}};
        expected = mvch::coordinate_expected("spherical", 0.0, rho, theta, phi, 0.0, "coords");
        input = "spherical coordinate Jacobian at rho=" + std::to_string(rho) +
                ", theta=" + std::to_string(theta) + " deg, phi=" + std::to_string(phi) + " deg";
    }
    add_case(kCapCoords, "mvc.jacobian", params, expected, input,
             "analytic coordinate conversion and Jacobian determinant validation");
}


void build_integral_case(int local) {
    if (local < 100) {
        if (local < 60) {
            const int xh = 1 + (local % 3), yh = 1 + ((local / 3) % 3);
            const long long a = 1 + ((local / 5) % 3);
            const long long b = -3 + ((local / 15) % 7);
            const long long c = 1 + ((local / 2) % 3);
            const long long d = -2 + ((local / 4) % 5);
            std::string integrand;
            switch (local % 5) {
                case 0: integrand = "x^2*y + " + term(a, "x*y^2") + " + (" + std::to_string(b) + ")"; break;
                case 1: integrand = "sin(" + std::to_string(a) + "*x)*cos(y) + " + term(c, "x*y"); break;
                case 2: integrand = "exp(" + std::to_string(a) + "*x + y) + " + term(b, "x"); break;
                case 3: integrand = "(" + std::to_string(a) + "*x + " + std::to_string(c) +
                                    "*y)^2 + " + std::to_string(d); break;
                default: integrand = "x*y + " + term(a, "y^2") + " + " + std::to_string(c); break;
            }
            std::string desc = "double integral over [" + std::to_string(0) + "," +
                               std::to_string(xh) + "]x[" + std::to_string(0) + "," +
                               std::to_string(yh) + "] of " + integrand;
            emit_integral_case(desc, integrand, {"x", "y"}, {"0", "0"},
                               {std::to_string(xh), std::to_string(yh)},
                               "iterated Gauss-Kronrod Cartesian double integral");
        } else {
            const int j = local - 60;
            const long long a = 1 + (j % 3);
            const long long b = -3 + ((j / 3) % 7);
            const long long c = 1 + ((j / 5) % 3);
            const long long d = -2 + ((j / 7) % 5);
            const int xh = 1 + (j % 2), yh = 1 + ((j / 2) % 2), zh = 1 + ((j / 4) % 2);
            std::string integrand;
            switch (j % 4) {
                case 0: integrand = "x*y*z + " + term(a, "x^2") + " + " + term(b, "y"); break;
                case 1: integrand = "exp(x + " + std::to_string(a) + "*y + " +
                                    std::to_string(c) + "*z)"; break;
                case 2: integrand = "sin(x)*cos(y)*z + " + term(a, "x*y*z"); break;
                default: integrand = "x^2*y + y^2*z + z^2*x + " + std::to_string(d); break;
            }
            std::string desc = "triple integral over [0," + std::to_string(xh) + "]x[0," +
                               std::to_string(yh) + "]x[0," + std::to_string(zh) +
                               "] of " + integrand;
            emit_integral_case(desc, integrand, {"x", "y", "z"}, {"0", "0", "0"},
                               {std::to_string(xh), std::to_string(yh), std::to_string(zh)},
                               "iterated Gauss-Kronrod Cartesian triple integral");
        }
        return;
    }
    if (local < 140) {
        const int j = local - 100;
        const long long a = 1 + (j % 4);
        const long long b = -3 + ((j / 4) % 7);
        const char* xups[] = {"x", "x^2", "1 - x", "2*x", "x^2 + 1"};
        const std::string xup = xups[j % 5];
        const std::string xhigh = "1";
        std::string integrand;
        switch (j % 4) {
            case 0: integrand = "x*y + " + std::to_string(a); break;
            case 1: integrand = "x^2 + y^2 + " + std::to_string(b); break;
            case 2: integrand = "x*y^2 + " + term(a, "y"); break;
            default: integrand = "sin(x)*y + " + term(a, "x^2"); break;
        }
        std::string desc = "iterated integral y=0.." + xup + ", x=0.." + xhigh +
                           " of " + integrand;
        emit_integral_case(desc, integrand, {"y", "x"}, {"0", "0"}, {xup, xhigh},
                           "iterated Gauss-Kronrod integral with variable inner upper bound");
        return;
    }
    if (local < 205) {
        const int j = local - 140;
        const int R = 1 + (j % 3);
        const char* angles[] = {"pi/2", "pi", "pi/3", "2"};
        const std::string ang = angles[(j / 3) % 4];
        const long long a = 1 + (j % 4);
        const long long b = -2 + ((j / 5) % 5);
        std::string integrand;
        switch (j % 5) {
            case 0: integrand = "((r*cos(theta))^2 + (r*sin(theta))^2 + " + std::to_string(a) + ")*r"; break;
            case 1: integrand = "((r*cos(theta)) + 2*(r*sin(theta)) + (" + std::to_string(b) + "))*r"; break;
            case 2: integrand = "((r*cos(theta))^2 + (r*sin(theta))^2 + " + std::to_string(a) + ")*r^2"; break;
            case 3: integrand = "((r*cos(theta))^2 + " + term(a, "r*sin(theta)") +
                                " + (" + std::to_string(b) + "))*r"; break;
            default: integrand = "((r*cos(theta)) + (r*sin(theta))^2 + " + std::to_string(a) + ")*r"; break;
        }
        std::string desc = "polar integral r=0.." + std::to_string(R) + ", theta=0.." + ang +
                           " of transformed integrand " + integrand;
        emit_integral_case(desc, integrand, {"r", "theta"}, {"0", "0"},
                           {std::to_string(R), ang},
                           "iterated Gauss-Kronrod polar Jacobian integral");
        return;
    }
    if (local < 235) {
        const int j = local - 205;
        const int R = 1 + (j % 2), H = 1 + ((j / 2) % 2);
        const std::string ang = (j % 3 == 0) ? "pi/2" : "pi";
        const long long a = 1 + (j % 3);
        const long long b = -2 + ((j / 5) % 5);
        std::string integrand;
        switch (j % 3) {
            case 0: integrand = "((r*cos(theta)) + (r*sin(theta)) + " + term(a, "z") +
                                " + (" + std::to_string(b) + "))*r"; break;
            case 1: integrand = "((r*cos(theta))^2 + z^2 + " + std::to_string(a) + ")*r"; break;
            default: integrand = "(r*sin(theta)*z + " + std::to_string(a) + ")*r"; break;
        }
        std::string desc = "cylindrical integral r=0.." + std::to_string(R) +
                           ", theta=0.." + ang + ", z=0.." + std::to_string(H) +
                           " of transformed integrand " + integrand;
        emit_integral_case(desc, integrand, {"r", "theta", "z"},
                           {"0", "0", "0"}, {std::to_string(R), ang, std::to_string(H)},
                           "iterated Gauss-Kronrod cylindrical Jacobian integral");
        return;
    }
    const int j = local - 235;
    const int R = 1 + (j % 2);
    const long long a = 1 + (j % 3);
    const long long b = -2 + ((j / 5) % 5);
    std::string integrand;
    switch (j % 3) {
        case 0: integrand = "(rho*sin(phi)*cos(theta) + " + std::to_string(a) +
                            ")*rho^2*sin(phi)"; break;
        case 1: integrand = "(" + std::to_string(a) + " + rho*cos(phi) + (" +
                            std::to_string(b) + "))*rho^2*sin(phi)"; break;
        default: integrand = "(rho*sin(phi)*sin(theta) + rho*cos(phi) + " +
                             std::to_string(a) + ")*rho^2*sin(phi)"; break;
    }
    std::string desc = "spherical integral rho=0.." + std::to_string(R) +
                       ", phi=0..pi/2, theta=0..pi/2 of transformed integrand " + integrand;
    emit_integral_case(desc, integrand, {"rho", "phi", "theta"},
                       {"0", "0", "0"}, {std::to_string(R), "pi/2", "pi/2"},
                       "iterated Gauss-Kronrod spherical Jacobian integral");
}


void build_kkt_case(int local) {
    for (int attempt = 0; attempt < 20; ++attempt) {
        mvch::SplitMix64 rng(mvch::mvc_block_seed(0x116,
            local * 31 + attempt * 1009));
        const int n = (local % 5 == 0) ? 3 : 2;
        const int m = (n == 3 && local % 10 == 0) ? 2 : 1;
        std::vector<std::vector<long long>> Q(n, std::vector<long long>(n, 0));
        for (int i = 0; i < n; ++i) Q[i][i] = 2 + rng.rangeInt(0, 3);
        if (n == 2) {
            const long long off = rng.rangeInt(-1, 1);
            Q[0][1] = Q[1][0] = off;
        } else {
            for (int i = 0; i < n; ++i)
                for (int j = i + 1; j < n; ++j)
                    Q[i][j] = Q[j][i] = rng.rangeInt(-1, 1);
        }
        std::vector<long long> c(n);
        for (int i = 0; i < n; ++i) c[i] = rng.rangeInt(-4, 4);
        std::vector<std::vector<long long>> A(m, std::vector<long long>(n, 0));
        if (m == 1) {
            for (int j = 0; j < n; ++j) A[0][j] = rng.rangeInt(-2, 2);
            bool all_zero = true;
            for (long long v : A[0]) if (v != 0) all_zero = false;
            if (all_zero) A[0][0] = 1;
        } else {
            A[0][0] = 1;
            for (int j = 1; j < n; ++j) A[0][j] = rng.rangeInt(-2, 2);
            A[1][0] = 0;
            A[1][1] = 1;
            for (int j = 2; j < n; ++j) A[1][j] = rng.rangeInt(-2, 2);
        }
        std::vector<long long> b(m);
        for (int i = 0; i < m; ++i) b[i] = rng.rangeInt(-4, 4);

        std::vector<std::vector<double>> Qd(n, std::vector<double>(n));
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) Qd[i][j] = static_cast<double>(Q[i][j]);
        std::vector<double> cd(c.begin(), c.end());
        std::vector<std::vector<double>> Ad(m, std::vector<double>(n));
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < n; ++j) Ad[i][j] = static_cast<double>(A[i][j]);
        std::vector<double> bd(b.begin(), b.end());
        json expected;
        try {
            expected = mvch::kkt_expected(Qd, cd, Ad, bd, "kkt");
            double xv = expected["primal"][0].get<double>();
            (void)xv;
        } catch (...) {
            continue;
        }
        std::ostringstream qs, cs, as, bs;
        for (int i = 0; i < n; ++i) {
            if (i) qs << "; ";
            for (int j = 0; j < n; ++j) {
                if (j) qs << ", ";
                qs << Q[i][j];
            }
        }
        for (int i = 0; i < n; ++i) { if (i) cs << ", "; cs << c[i]; }
        for (int i = 0; i < m; ++i) {
            if (i) as << "; ";
            for (int j = 0; j < n; ++j) { if (j) as << ", "; as << A[i][j]; }
        }
        for (int i = 0; i < m; ++i) { if (i) bs << ", "; bs << b[i]; }
        std::string input = "min 1/2 x^T Q x + c^T x s.t. A x = b with Q=[" +
                            qs.str() + "], c=[" + cs.str() + "], A=[" + as.str() +
                            "], b=[" + bs.str() + "]";
        json params = {{"Q", Q}, {"c", c}, {"A", A}, {"b", b}};
        add_case(kCapKkt, "mvc.lagrange_multipliers", params, expected, input,
                 "KKT linear-system solve with independent stationarity/feasibility checks");
        return;
    }
    throw ValidationError("failed to generate a non-singular KKT case");
}


void build_vector_case(int local) {
    mvch::SplitMix64 rng(mvch::mvc_block_seed(0x120, local));
    const long long a = rng.rangeInt(1, 5), b = rng.rangeInt(-4, 4);
    const long long c = rng.rangeInt(1, 4), d = rng.rangeInt(-3, 3);
    if (local < 20) {
        const long long k = local;
        (void)k;
        std::string fx = "(" + std::to_string(b) + ")*y + (" + std::to_string(a) + ")";
        std::string fy = "(" + std::to_string(c) + ")*x + (" + std::to_string(d) + ")";
        json params = {{"components", {fx, fy}},
                       {"variables", {"x", "y"}},
                       {"curve", {{"x", "(" + std::to_string(a) + ")*cos(t)"},
                                  {"y", "(" + std::to_string(c) + ")*sin(t)"},
                                  {"variable", "t"},
                                  {"lower", 0},
                                  {"upper", "2*pi"}}}};
        const double val = static_cast<double>(a) * static_cast<double>(c) *
                           mvch::pi_value() * static_cast<double>(c - b);
        json expected = {{"line_integral", mvch::jnum(val, "line_integral.value")}};
        std::string input = "line integral of F=(" + std::to_string(b) + "*y + " +
                            std::to_string(a) + ", " + std::to_string(c) + "*x + " +
                            std::to_string(d) + ") along r(t)=(" + std::to_string(a) +
                            "*cos(t), " + std::to_string(c) + "*sin(t)), t in [0, 2*pi]";
        add_case(kCapVector, "mvc.line_integral", params, expected, input,
                 "analytic ellipse line integral with independent quadrature validation");
        return;
    }
    if (local < 40) {
        std::string integrand = "(" + term(a, "x") + " + " + term(b, "y") + " + " +
                                term(c, "((" + std::to_string(d) + ") + x + 2*y)") +
                                ")*sqrt(6)";
        const double val = std::sqrt(6.0) *
                           ((static_cast<double>(a) + c) * 0.5 +
                            (static_cast<double>(b) + 2.0 * c) * 0.5 +
                            static_cast<double>(c) * d);
        json params = {{"f", integrand}, {"variables", {"x", "y"}},
                       {"lower", {"0", "0"}}, {"upper", {"1", "1"}},
                       {"region", "surface z=d+x+2y over unit square"}};
        json expected = {{"integral", mvch::jnum(val, "surface_integral.value")}};
        std::string input = "surface integral of f(x,y,z)=" + std::to_string(a) +
                            "*x + " + std::to_string(b) + "*y + " + std::to_string(c) +
                            "*z over z=" + std::to_string(d) + " + x + 2*y on unit square";
        add_case(kCapVector, "mvc.multiple_integral", params, expected, input,
                 "analytic graph-surface integral with independent quadrature validation");
        return;
    }
    if (local < 60) {
        std::string f1 = term(b, "x");
        std::string f2 = term(c, "y");
        std::string f3 = term(a, "z") + " + (" + std::to_string(d) + ")";
        json params = {{"task", "flux"},
                       {"components", {f1, f2, f3}},
                       {"variables", {"x", "y", "z"}},
                       {"surface", {{"type", "sphere"}, {"radius_squared", a}}}};
        const double flux = static_cast<double>(a + b + c) * (4.0 / 3.0) *
                            mvch::pi_value() * std::pow(static_cast<double>(a), 1.5);
        json expected = {{"flux", mvch::jnum(flux, "flux.value")}};
        std::string input = "flux of F=(" + std::to_string(b) + "*x, " +
                            std::to_string(c) + "*y, " + std::to_string(a) + "*z + " +
                            std::to_string(d) + ") across sphere x^2+y^2+z^2=" +
                            std::to_string(a);
        add_case(kCapVector, "mvc.vector_field", params, expected, input,
                 "divergence-theorem sphere flux with analytic volume validation");
        return;
    }
    if (local < 80) {
        const long long k = local - 60;
        const int R = 1 + static_cast<int>(k % 4);
        std::string P = term(b, "x") + " - " + term(c, "y");
        std::string Q = term(a, "x") + " + " + term(c, "y");
        json params = {{"task", "green"},
                       {"components", {P, Q}},
                       {"variables", {"x", "y"}},
                       {"region", {{"type", "disk"}, {"radius", R}}}};
        const double val = static_cast<double>(a + c) * mvch::pi_value() * R * R;
        json expected = {{"line_integral", mvch::jnum(val, "green.line")},
                         {"double_integral", mvch::jnum(val, "green.double")}};
        std::string input = "verify Green theorem for P=" + std::to_string(b) + "*x - " +
                            std::to_string(c) + "*y, Q=" + std::to_string(a) + "*x + " +
                            std::to_string(c) + "*y around disk radius " + std::to_string(R);
        add_case(kCapVector, "mvc.line_integral", params, expected, input,
                 "Green theorem line and double integral equality validation");
        return;
    }
    if (local < 100) {
        const long long k = local - 80;
        const int h = 1 + static_cast<int>(k % 3);
        std::string f1 = term(b, "z");
        std::string f2 = term(c, "x");
        std::string f3 = term(a, "y") + " + (" + std::to_string(d) + ")";
        json params = {{"task", "stokes_theorem"},
                       {"components", {f1, f2, f3}},
                       {"variables", {"x", "y", "z"}},
                       {"surface", {{"type", "plane_disk"}, {"z", h}, {"radius", 1}}}};
        const double val = static_cast<double>(c) * mvch::pi_value();
        json expected = {{"curl", {a, b, c}},
                         {"surface_integral", mvch::jnum(val, "stokes.surface")},
                         {"line_integral", mvch::jnum(val, "stokes.line")}};
        std::string input = "verify Stokes theorem for F=(" + std::to_string(b) +
                            "*z, " + std::to_string(c) + "*x, " + std::to_string(a) +
                            "*y + " + std::to_string(d) + ") on plane z=" +
                            std::to_string(h) + " over unit disk";
        add_case(kCapVector, "mvc.vector_field", params, expected, input,
                 "Stokes theorem curl/surface/line integral equality validation");
        return;
    }
    if (local < 120) {
        const long long k = local - 100;
        const int R = 1 + static_cast<int>(k % 3);
        std::string f1 = term(a, "x");
        std::string f2 = term(c, "y");
        std::string f3 = term(b, "z");
        json params = {{"task", "divergence_theorem"},
                       {"components", {f1, f2, f3}},
                       {"variables", {"x", "y", "z"}},
                       {"region", {{"type", "ball"}, {"radius", R}}}};
        const double flux = static_cast<double>(a + b + c) * (4.0 / 3.0) *
                            mvch::pi_value() * R * R * R;
        json expected = {{"divergence", static_cast<double>(a + b + c)},
                         {"volume_integral", mvch::jnum(flux, "divthm.volume")},
                         {"flux", mvch::jnum(flux, "divthm.flux")}};
        std::string input = "verify divergence theorem for F=(" + std::to_string(a) +
                            "*x, " + std::to_string(c) + "*y, " + std::to_string(b) +
                            "*z) on ball radius " + std::to_string(R);
        add_case(kCapVector, "mvc.vector_field", params, expected, input,
                 "divergence theorem volume and flux integral equality validation");
        return;
    }
    if (local < 130) {
        const long long k = local - 120;
        const double px = static_cast<double>(k), py = static_cast<double>(b),
                     pz = static_cast<double>(c);
        std::string f1 = term(b, "y*z") + " + (" + std::to_string(a) + ")";
        std::string f2 = term(c, "x*z") + " + (" + std::to_string(d) + ")";
        std::string f3 = term(a + 1, "x*y");
        json params = {{"components", {f1, f2, f3}},
                       {"variables", {"x", "y", "z"}},
                       {"point", {px, py, pz}}};
        const double cx = (static_cast<double>(a + 1) - c) * px;
        const double cy = (static_cast<double>(b) - (a + 1)) * py;
        const double cz = (static_cast<double>(c) - b) * pz;
        json expected = {{"curl", mvch::jvec({cx, cy, cz}, "curl_field.curl")}};
        std::string input = "curl of 3D field F=(" + std::to_string(b) + "*y*z + " +
                            std::to_string(a) + ", " + std::to_string(c) + "*x*z + " +
                            std::to_string(d) + ", " + std::to_string(a + 1) +
                            "*x*y) at point (" + std::to_string(k) + ", " +
                            std::to_string(b) + ", " + std::to_string(c) + ")";
        add_case(kCapVector, "mvc.curl", params, expected, input,
                 "analytic and AD 3D curl component validation");
        return;
    }
    const long long k = local - 130;
    std::string f1 = term(b, "x^2") + " + (" + std::to_string(a) + ")";
    std::string f2 = term(c, "y^2") + " + (" + std::to_string(d) + ")";
    std::string f3 = term(a, "z^2") + " + (" + std::to_string(c) + ")";
    json params = {{"components", {f1, f2, f3}},
                   {"variables", {"x", "y", "z"}},
                   {"point", {double(k), double(b), double(d)}}};
    const double div = 2.0 * b * k + 2.0 * c * b + 2.0 * a * d;
    json expected = {{"divergence", mvch::jnum(div, "divergence_field.value")}};
    std::string input = "divergence of 3D field F=(" + std::to_string(b) + "*x^2 + " +
                        std::to_string(a) + ", " + std::to_string(c) + "*y^2 + " +
                        std::to_string(d) + ", " + std::to_string(a) + "*z^2 + " +
                        std::to_string(c) + ") at point (" + std::to_string(k) + ", " +
                        std::to_string(b) + ", " + std::to_string(d) + ")";
    add_case(kCapVector, "mvc.divergence", params, expected, input,
             "analytic and AD 3D divergence validation");
}

} // namespace mvc_gen
