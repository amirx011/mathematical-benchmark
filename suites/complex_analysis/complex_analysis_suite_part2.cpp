// SPDX-License-Identifier: GPL-3.0-or-later
// complex_analysis_suite suite case builders, part 2.
#include "complex_analysis_suite_helpers.hpp"

namespace complex_gen {


// 13) complex transcendental values topic (70)
CaseData build_transcendental_topic(int local) {
    const std::vector<std::pair<int, int>> pts = {
        {1, 1}, {1, 2}, {2, 1}, {-1, 2}, {2, -3}, {3, 4}, {-2, -1},
        {1, -3}, {4, 1}, {-3, 2}, {0, 1}, {0, -2}, {1, 0}, {-1, 0},
        {2, 2}, {-2, 3}, {3, -2}, {5, -1}, {-4, -2}, {1, 5}};
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; emitted < 70 && i < 400; ++i) {
        const auto pr = pts[static_cast<size_t>(i % static_cast<int>(pts.size()))];
        const int scale = 1 + (i / static_cast<int>(pts.size())) % 4;
        const cd z{double(pr.first * scale), double(pr.second * scale)};
        const std::string input = "complex transcendental values at z0=" + cpx::z_text(z);
        if (!seen.insert(input).second) continue;
        json expected = {
            {"sin", cpx::jpair(std::sin(z), "transcendental_topic.sin")},
            {"cos", cpx::jpair(std::cos(z), "transcendental_topic.cos")},
            {"sinh", cpx::jpair(std::sinh(z), "transcendental_topic.sinh")},
            {"cosh", cpx::jpair(std::cosh(z), "transcendental_topic.cosh")},
            {"ln", cpx::jpair(cpx::principal_log(z), "transcendental_topic.ln")}
        };
        json params = {{"case", "topic"}, {"z0", cpx::jpair(z, "transcendental_topic.z0")}};
        CaseData out{kCapTranscendentalTopics, "complex.transcendental", params, expected,
                     input, "independent complex transcendental identity-value oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("complex transcendental topic generator exhausted");
}


// 14) Cauchy integral formula (50)
CaseData build_cauchy_integral(int local) {
    const std::vector<std::string> fs = {
        "exp(z)", "sin(z)", "cos(z)", "z^2 + 1", "(1+i)*z^3 + 2",
        "sinh(z)", "cosh(z)", "exp(2*z) + z", "z^4 - z + 3", "(2+i)*z^2 + i*z"};
    const std::vector<std::pair<int, int>> centers = {
        {0, 0}, {1, 0}, {0, 1}, {1, 1}, {-1, 1}, {2, -1}, {-1, -1}, {2, 1}};
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; emitted < 50 && i < 1000; ++i) {
        const std::string& f = fs[static_cast<size_t>(i % static_cast<int>(fs.size()))];
        const auto c = centers[static_cast<size_t>(
            (i / static_cast<int>(fs.size())) % static_cast<int>(centers.size()))];
        const double R = 0.5 + 0.25 * (i % 7);
        const cd z0{double(c.first), double(c.second)};
        const std::string input = "Cauchy integral of f(z)=" + f + " around z0=" +
            cpx::z_text(z0) + " with R=" + fmt_num(R, 4);
        if (!seen.insert(input).second) continue;
        const cd fz0 = cpx::eval_complex_text(f, z0);
        const cd integral = cd(0.0, 2.0 * kPi) * fz0;
        json params = {
            {"case", "cauchy_integral"}, {"f", f},
            {"z0", cpx::jpair(z0, "cauchy_integral.z0")}, {"R", R}
        };
        json expected = {
            {"f_at_center", cpx::jpair(fz0, "cauchy_integral.f_at_center")},
            {"integral", cpx::jpair(integral, "cauchy_integral.integral")}
        };
        CaseData out{kCapCauchyIntegral, "complex.contour_integral", params, expected,
                     input, "independent Cauchy formula and contour-quadrature oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("Cauchy integral generator exhausted");
}


// 15) residues (70)
CaseData build_residue(int local) {
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; emitted < 70 && i < 6000; ++i) {
        std::string f;
        std::string z0s;
        int order = 1;
        double r = 0.08 + 0.02 * (i % 5);
        cd expected;
        cd z0(0.0, 0.0);
        const int family = i % 5;
        if (family == 0) {
            const int a = (i % 9) - 4;
            const int b = a + 2 + ((i / 9) % 4);
            f = "1/((z - (" + std::to_string(a) + "))*(z - (" +
                std::to_string(b) + ")))";
            z0 = cd(double(a), 0.0);
            z0s = std::to_string(a);
            expected = cd(1.0 / (double(a) - double(b)), 0.0);
            r = std::min(r, std::abs(double(b - a)) / 4.0);
        } else if (family == 1) {
            const int c = 1 + ((i / 5) % 3);
            const int a = ((i / 15) % 5) - 2;
            order = 1 + ((i / 75) % 3);
            std::ostringstream fs;
            fs << "exp(" << c << "*z)/(z - (" << a << "))^" << order;
            f = fs.str();
            z0 = cd(double(a), 0.0);
            z0s = std::to_string(a);
            double num = std::pow(double(c), order - 1);
            double fact = 1.0;
            for (int k = 2; k <= order - 1; ++k) fact *= k;
            const cd e = std::exp(cd(double(c * a), 0.0));
            expected = (num / fact) * e;
        } else if (family == 2) {
            const int a = (i % 9) - 4;
            const int p = 1 + ((i / 9) % 5);
            f = "(z^2 + " + std::to_string(p) + ")/(z - (" +
                std::to_string(a) + "))^2";
            z0 = cd(double(a), 0.0);
            z0s = std::to_string(a);
            order = 2;
            expected = cd(2.0 * a, 0.0);
        } else if (family == 3) {
            const int p = 1 + ((i / 5) % 5);
            const int k = 1 + ((i / 25) % 4);
            f = std::to_string(k) + "/(z^2 + " + std::to_string(p * p) + ")";
            z0 = cd(0.0, double(p));
            z0s = cpx::z_text(z0);
            order = 1;
            r = std::min(r, double(p) / 3.0);
            expected = cd(0.0, -double(k) / (2.0 * p));
        } else {
            const int a = (i % 7) - 3;
            const int c = 1 + ((i / 7) % 3);
            const int m = (i / 21) % 3;
            const std::string za = "(z - (" + std::to_string(a) + "))";
            if (m == 0) {
                f = "sin(" + za + ")/" + za + "^2";
                order = 2;
                expected = cd(1.0, 0.0);
            } else if (m == 1) {
                f = "cos(" + za + ")/" + za + "^3";
                order = 3;
                expected = cd(-0.5, 0.0);
            } else {
                f = "exp(" + std::to_string(c) + "*" + za + ")/" + za + "^4";
                order = 4;
                expected = cd(double(c * c * c) / 6.0, 0.0);
            }
            z0 = cd(double(a), 0.0);
            z0s = std::to_string(a);
        }
        const std::string input = "residue of f(z)=" + f + " at z0=" + z0s +
                                  " of order " + std::to_string(order);
        if (!seen.insert(input).second) continue;
        json params = {
            {"case", "residue"}, {"f", f},
            {"z0", cpx::jpair(z0, "residue.z0")},
            {"r", r}, {"order", order}
        };
        json expected_json = {
            {"residue", cpx::jpair(expected, "residue.residue")},
            {"pole", cpx::jpair(z0, "residue.pole")},
            {"order", order}
        };
        CaseData out{kCapResidue, "complex.residue", params, expected_json,
                     input, "independent contour residue quadrature oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("residue generator exhausted");
}


// 16) complex polynomial roots solved over C (270)
CaseData build_complex_roots(int local) {
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; emitted < 270 && i < 100000; ++i) {
        const int k = emitted % 5;
        std::string eq;
        std::vector<cd> roots;
        std::vector<cd> coeffs;
        if (k == 0) {
            const int b = (i % 13) - 6;
            const int c = b * b / 4 + 1 + (i % 9);
            eq = "x^2";
            if (b > 0) eq += " + " + std::to_string(b) + "*x";
            else if (b < 0) eq += " - " + std::to_string(-b) + "*x";
            eq += " + " + std::to_string(c) + " = 0";
            const double disc = double(b * b) - 4.0 * c;
            const double s = std::sqrt(-disc);
            roots.push_back(cd(-double(b) / 2.0, s / 2.0));
            roots.push_back(cd(-double(b) / 2.0, -s / 2.0));
            coeffs = {cd(double(c), 0.0), cd(double(b), 0.0), cd(1.0, 0.0)};
        } else if (k == 1) {
            const int a = (i % 11) - 5;
            const int b = 1 + (i % 9);
            const int c1 = -2 * a, c0 = a * a + b * b;
            std::ostringstream os;
            os << "x^2";
            if (c1 > 0) os << " + " << c1 << "*x";
            else if (c1 < 0) os << " - " << -c1 << "*x";
            os << " + " << c0 << " = 0";
            eq = os.str();
            roots.push_back(cd(double(a), double(b)));
            roots.push_back(cd(double(a), -double(b)));
            coeffs = {cd(double(c0), 0.0), cd(double(c1), 0.0), cd(1.0, 0.0)};
        } else if (k == 2) {
            const int a = (i % 13) - 6;
            const int b = 1 + (i % 7);
            eq = "(x - (" + std::to_string(a) + "))*(x^2 + " +
                 std::to_string(b) + ") = 0";
            roots.push_back(cd(double(a), 0.0));
            roots.push_back(cd(0.0, std::sqrt(double(b))));
            roots.push_back(cd(0.0, -std::sqrt(double(b))));
            coeffs = {cd(-double(a * b), 0.0), cd(double(b), 0.0),
                      cd(-double(a), 0.0), cd(1.0, 0.0)};
        } else if (k == 3) {
            const int p = 1 + (i % 9);
            const int q = p + 1 + (i % 7);
            eq = "x^4 + " + std::to_string(p + q) + "*x^2 + " +
                 std::to_string(p * q) + " = 0";
            roots.push_back(cd(0.0, std::sqrt(double(p))));
            roots.push_back(cd(0.0, -std::sqrt(double(p))));
            roots.push_back(cd(0.0, std::sqrt(double(q))));
            roots.push_back(cd(0.0, -std::sqrt(double(q))));
            coeffs = {cd(double(p * q), 0.0), cd(0.0, 0.0),
                      cd(double(p + q), 0.0), cd(0.0, 0.0), cd(1.0, 0.0)};
        } else {
            const int a = (i % 7) - 3, b = 1 + (i % 5);
            const double c = double((i % 5) - 2), d = double((i % 3) + 1);
            const std::string bcoef = cpx::zin(a, b);
            const std::string ccoef = cpx::z_text(cd(c, d));
            eq = "x^2 + (" + bcoef + ")*x + (" + ccoef + ") = 0";
            const cd B{double(a), double(b)}, C{c, d};
            const cd disc = cpx::principal_sqrt(B * B - cd(4.0, 0.0) * C);
            roots.push_back((-B + disc) / 2.0);
            roots.push_back((-B - disc) / 2.0);
            coeffs = {C, B, cd(1.0, 0.0)};
        }
        const std::string input = eq + " over C";
        if (!seen.insert(input).second) continue;
        json params = {
            {"case", "polynomial_roots"},
            {"coefficients", cpx::jpair_vec(coeffs, "complex_roots.coefficients")}
        };
        json expected = {
            {"root_set", {{"__multiset__", cpx::jpair_vec(roots, "complex_roots.roots")}}}
        };
        CaseData out{kCapPolynomialRoots, "complex.roots", params, expected, input,
                     "independent polynomial-root residual and multiset oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("complex roots generator exhausted");
}


// 17) analytic continuation / Laurent series / argument principle / winding (160)
CaseData build_analytic_continuation(int local) {
    const int i = local;
    const int branch = i % 3;
    const int p = 1 + (i % 12);
    const int q = 1 + (i % 5);
    std::string fn;
    std::string input;
    cd end;
    if (branch == 0) {
        fn = "sqrt";
        input = "principal-branch analytic continuation of sqrt(z) from z=" +
                std::to_string(q) + " to z=-" + std::to_string(p) + " + " +
                std::to_string(q) + "*i in upper half-plane";
        end = cd(-double(p), double(q));
    } else if (branch == 1) {
        fn = "ln";
        input = "principal-branch analytic continuation of ln(z) from z=1 to z=-" +
                std::to_string(p) + " + " + std::to_string(q) +
                "*i avoiding the branch cut";
        end = cd(-double(p), double(q));
    } else {
        fn = "cuberoot";
        input = "principal-branch analytic continuation of z^(1/3) from z=1 to z=" +
                std::to_string(p) + " + " + std::to_string(q) +
                "*i in the principal branch";
        end = cd(double(p), double(q));
    }
    cd expected;
    if (fn == "sqrt") expected = cpx::principal_sqrt(end);
    else if (fn == "ln") expected = cpx::principal_log(end);
    else expected = std::exp(cpx::principal_log(end) / cd(3.0, 0.0));
    json params = {
        {"case", "analytic_continuation"}, {"function", fn},
        {"end", cpx::jpair(end, "analytic_continuation.end")}
    };
    return CaseData{kCapAnalyticTopological, "complex.branch_cut", params,
                    {{"value", cpx::jpair(expected, "analytic_continuation.value")}},
                    input, "independent principal-branch analytic-continuation oracle"};
}


CaseData build_laurent(int local) {
    const std::vector<std::string> lf = {
        "1/(z*(1-z))", "exp(z)/z^3", "sin(z)/z^4", "1/(z^2*(z-1))",
        "cos(z)/z^2", "(z+1)/(z^2*(z-2))", "1/(z*sin(z))", "exp(1/z)",
        "1/(z^2+1)", "z^3/(z-1)^2"};
    const int l = local - 50;
    const std::string& f = lf[static_cast<size_t>(l % 10)];
    const int order = 1 + ((l / 10) % 5);
    const int min_power = -3;
    const int max_power = order;
    const std::vector<cd> coeffs = cpx::laurent_coefficients(f, min_power, max_power);
    const std::string input = "Laurent expansion of " + f +
        " around z=0 with powers z^-3 through z^" + std::to_string(order);
    json params = {
        {"case", "laurent"}, {"f", f},
        {"min_power", min_power}, {"max_power", max_power}
    };
    json expected = {
        {"coefficients", cpx::jpair_vec(coeffs, "laurent.coefficients")}
    };
    return CaseData{kCapAnalyticTopological, "complex.laurent", params, expected,
                    input, "independent closed-form Laurent coefficient oracle"};
}


CaseData build_argument_principle(int local) {
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; emitted < 30 && i < 5000; ++i) {
        const int n = 3 + (i % 4);
        const int a = 1 + ((i / 4) % 6);
        const int R = 1 + ((i / 24) % 3);
        std::vector<cd> coeffs(static_cast<size_t>(n + 1), cd(0.0, 0.0));
        coeffs[0] = cd(1.0, 0.0);
        coeffs[1] = cd(-double(a), 0.0);
        coeffs[static_cast<size_t>(n)] = cd(1.0, 0.0);
        const std::vector<cd> roots = cpx::poly_roots(coeffs);
        double margin = 1e9;
        int inside = 0;
        for (const auto& r : roots) {
            const double m = std::fabs(std::abs(r) - double(R));
            margin = std::min(margin, m);
            if (std::abs(r) < double(R)) ++inside;
        }
        if (margin < 0.05) continue;
        int winding = 0;
        try {
            winding = cpx::polynomial_winding_count(coeffs, double(R));
        } catch (...) {
            continue;
        }
        if (winding != inside) continue;
        const std::string input = "argument principle for zeros of z^" +
            std::to_string(n) + " - " + std::to_string(a) +
            "*z + 1 inside |z|<" + std::to_string(R);
        if (!seen.insert(input).second) continue;
        json params = {
            {"case", "argument_principle"},
            {"coefficients", cpx::jpair_vec(coeffs, "argument_principle.coefficients")},
            {"R", double(R)}
        };
        json expected = {{"zeros_inside", inside}};
        CaseData out{kCapAnalyticTopological, "complex.roots", params, expected, input,
                     "independent argument-principle root count and winding oracle"};
        if (emitted == local - 100) return out;
        ++emitted;
    }
    throw ValidationError("argument principle generator exhausted");
}


CaseData build_winding_number(int local) {
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; emitted < 30 && i < 10000; ++i) {
        const int a = 1 + (i % 4);
        const int b = 2 + ((i / 4) % 5);
        const int z0i = ((i / 20) % 7) - 3;
        const int az = z0i < 0 ? -z0i : z0i;
        if (az == a) continue;
        const cd z0{double(z0i), 0.0};
        const std::string input = "winding number of closed curve z(t)=" +
            std::to_string(a) + "*exp(i*" + std::to_string(b) +
            "*t), t in [0,2*pi], around z0=" + std::to_string(z0i);
        if (!seen.insert(input).second) continue;
        const int winding = (std::abs(z0) < double(a)) ? b : 0;
        const cd integral(0.0, 2.0 * kPi * double(winding));
        json params = {
            {"case", "winding_number"}, {"a", double(a)}, {"b", b},
            {"z0", cpx::jpair(z0, "winding_number.z0")}
        };
        json expected = {
            {"winding_number", winding},
            {"integral", cpx::jpair(integral, "winding_number.integral")}
        };
        CaseData out{kCapAnalyticTopological, "complex.contour_integral", params,
                     expected, input,
                     "independent winding-number quadrature and contour-integral oracle"};
        if (emitted == local - 130) return out;
        ++emitted;
    }
    throw ValidationError("winding-number generator exhausted");
}


CaseData build_api_gaps(int local) {
    if (local < 50) return build_analytic_continuation(local);
    if (local < 100) return build_laurent(local);
    if (local < 130) return build_argument_principle(local);
    return build_winding_number(local);
}

} // namespace complex_gen
