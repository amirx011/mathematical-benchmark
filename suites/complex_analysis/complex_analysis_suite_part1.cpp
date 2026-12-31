// SPDX-License-Identifier: GPL-3.0-or-later
// complex_analysis_suite suite case builders, part 1.
#include "complex_analysis_suite_helpers.hpp"

namespace complex_gen {


// 1) complex arithmetic (180)
CaseData build_arithmetic(int local) {
    cpx::SplitMix64 rng(cpx::complex_block_seed(0x101, 0));
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; i < 100000 && emitted <= local; ++i) {
        const long long a = rng.rangeInt(-9, 9), b = rng.rangeInt(-9, 9);
        const long long c = rng.rangeInt(-9, 9), d = rng.rangeInt(-9, 9);
        const long long e = rng.rangeInt(-9, 9), f = rng.rangeInt(-9, 9);
        const int k = emitted % 4;
        std::string expr;
        cd expected;
        if (k == 0) {
            expr = cpx::zin(a, b) + "*" + cpx::zin(c, d);
            expected = cd(double(a), double(b)) * cd(double(c), double(d));
        } else if (k == 1) {
            expr = cpx::zin(a, b) + " + " + cpx::zin(c, d) + " - " + cpx::zin(e, f);
            expected = cd(double(a), double(b)) + cd(double(c), double(d)) -
                       cd(double(e), double(f));
        } else if (k == 2) {
            const long long m = 1 + (emitted % 7);
            expr = cpx::zin(a, b) + "*(1 + i)";
            if (m != 1) expr = cpx::zin(a, b) + "*(1 + i)*" + std::to_string(m);
            expected = cd(double(a), double(b)) * cd(1.0, 1.0) * double(m);
        } else {
            expr = cpx::zin(a, b) + "*i + " + cpx::zin(c, d) + "*" + cpx::zin(e, f);
            expected = cd(double(a), double(b)) * cd(0.0, 1.0) +
                       cd(double(c), double(d)) * cd(double(e), double(f));
        }
        if (!seen.insert(expr).second) continue;
        CaseData out{kCapArithmetic, "complex.arithmetic",
                     {{"case", "evaluate"}, {"expression", expr}},
                     {{"value", cpx::jpair(expected, "arithmetic")}},
                     expr, "independent complex arithmetic oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("complex arithmetic generator exhausted");
}


// 2) complex division / rationalization (150)
CaseData build_division(int local) {
    cpx::SplitMix64 rng(cpx::complex_block_seed(0x102, 0));
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; i < 100000 && emitted <= local; ++i) {
        const long long a = rng.rangeInt(-8, 8), b = rng.rangeInt(-8, 8);
        long long c = rng.rangeInt(-8, 8), d = rng.rangeInt(-8, 8);
        if (c == 0 && d == 0) c = 1;
        const std::string expr = cpx::zin(a, b) + "/" + cpx::zin(c, d);
        if (!seen.insert(expr).second) continue;
        const cd z = cd(double(a), double(b)) / cd(double(c), double(d));
        CaseData out{kCapDivision, "complex.arithmetic",
                     {{"case", "evaluate"}, {"expression", expr}},
                     {{"value", cpx::jpair(z, "division")}},
                     expr, "independent complex division oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("complex division generator exhausted");
}


// 3) integer powers (120)
CaseData build_powers(int local) {
    cpx::SplitMix64 rng(cpx::complex_block_seed(0x103, 0));
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; i < 100000 && emitted <= local; ++i) {
        const int n = 2 + (emitted % 7);
        std::string expr;
        cd expected;
        if (emitted % 3 != 0) {
            long long a = rng.rangeInt(-4, 4), b = rng.rangeInt(-4, 4);
            if (a == 0 && b == 0) a = 1;
            expr = cpx::zin(a, b) + "^" + std::to_string(n);
            expected = std::pow(cd(double(a), double(b)), n);
        } else {
            const int m = 2 * emitted + 1;
            expr = "(i)^" + std::to_string(m);
            expected = std::pow(cd(0.0, 1.0), m);
        }
        if (!seen.insert(expr).second) continue;
        CaseData out{kCapPowers, "complex.powers",
                     {{"case", "evaluate"}, {"expression", expr}},
                     {{"value", cpx::jpair(expected, "powers")}},
                     expr, "independent complex power oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("complex powers generator exhausted");
}


// 4) modulus, conjugate, argument (120)
CaseData build_modulus_arg(int local) {
    cpx::SplitMix64 rng(cpx::complex_block_seed(0x104, 0));
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; i < 100000 && emitted <= local; ++i) {
        long long a = rng.rangeInt(-12, 12), b = rng.rangeInt(-12, 12);
        if (a == 0 && b == 0) a = 3;
        const int k = emitted % 3;
        const std::string zarg = cpx::zin(a, b);
        const cd z{double(a), double(b)};
        std::string display;
        CaseData out;
        if (k == 0) {
            display = "abs" + zarg;
            out = CaseData{kCapModulusArgument, "complex.arithmetic",
                           {{"case", "modulus"}, {"expression", zarg}},
                           {{"modulus", cpx::jnum(std::abs(z), "modulus")}},
                           display,
                           "independent complex modulus oracle"};
        } else if (k == 1) {
            display = "conj" + zarg;
            out = CaseData{kCapModulusArgument, "complex.arithmetic",
                           {{"case", "conjugate"}, {"expression", zarg}},
                           {{"conjugate", cpx::jpair(std::conj(z), "conjugate")}},
                           display,
                           "independent complex conjugate oracle"};
        } else {
            display = "arg" + zarg;
            out = CaseData{kCapModulusArgument, "complex.arithmetic",
                           {{"case", "argument"}, {"expression", zarg}},
                           {{"argument", cpx::jnum(std::arg(z), "argument")}},
                           display,
                           "independent complex argument oracle"};
        }
        if (!seen.insert(display).second) continue;
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("complex modulus/argument generator exhausted");
}


// 5) De Moivre identities (120)
CaseData build_de_moivre(int local) {
    std::set<std::string> seen;
    int emitted = 0;
    for (int q = 2; q <= 12 && emitted < 120; ++q) {
        for (int p = 1; p < 2 * q && emitted < 120; ++p) {
            if (std::gcd(p, q) != 1) continue;
            for (int n : {q, q + 1, 2 * q}) {
                if (emitted >= 120) break;
                const int r = 1 + (emitted % 4);
                const std::string angle = std::to_string(p) + "*pi/" + std::to_string(q);
                const std::string expr = "(" + std::to_string(r) + "*(cos(" + angle +
                                         ") + i*sin(" + angle + ")))^" +
                                         std::to_string(n);
                if (!seen.insert(expr).second) continue;
                const cd base = double(r) * cd(std::cos(kPi * p / q),
                                               std::sin(kPi * p / q));
                const cd expected = std::pow(base, n);
                CaseData out{kCapDeMoivre, "complex.powers",
                             {{"case", "de_moivre"}, {"expression", expr}},
                             {{"value", cpx::jpair(expected, "de_moivre")}},
                             expr, "independent De Moivre power oracle"};
                if (emitted == local) return out;
                ++emitted;
            }
        }
    }
    for (int k = 1; emitted < 120; ++k) {
        if (emitted <= local) {
            const int n = 2 + (k % 6);
            const std::string expr = "(cos(" + std::to_string(k) + "*pi/6) + i*sin(" +
                                     std::to_string(k) + "*pi/6))^" +
                                     std::to_string(n);
            if (!seen.insert(expr).second) continue;
            const cd base(std::cos(kPi * k / 6), std::sin(kPi * k / 6));
            CaseData out{kCapDeMoivre, "complex.powers",
                         {{"case", "de_moivre"}, {"expression", expr}},
                         {{"value", cpx::jpair(std::pow(base, n), "de_moivre")}},
                         expr, "independent De Moivre power oracle"};
            if (emitted == local) return out;
            ++emitted;
        } else {
            break;
        }
    }
    throw ValidationError("De Moivre generator exhausted");
}


// 6) roots of unity (120)
CaseData build_roots_of_unity(int local) {
    std::set<std::string> seen;
    int emitted = 0;
    for (int n = 2; n <= 24 && emitted < 120; ++n) {
        for (int k = 0; k < n && emitted < 120; ++k) {
            if (n > 6 && k > 0 && (k % 2 == 1) && emitted % 2 == 0) continue;
            const std::string expr = "exp(2*pi*i*" + std::to_string(k) + "/" +
                                     std::to_string(n) + ")";
            if (!seen.insert(expr).second) continue;
            const cd expected = std::exp(cd(0.0, 2.0 * kPi * k / n));
            CaseData out{kCapRootsOfUnity, "complex.roots",
                         {{"case", "roots_of_unity"}, {"expression", expr}},
                         {{"value", cpx::jpair(expected, "roots_of_unity")}},
                         expr, "independent root-of-unity exponential oracle"};
            if (emitted == local) return out;
            ++emitted;
        }
    }
    for (int n = 2; emitted < 120; ++n) {
        std::string sum = "1";
        for (int k = 1; k < n; ++k)
            sum += " + exp(2*pi*i*" + std::to_string(k) + "/" + std::to_string(n) + ")";
        if (!seen.insert(sum).second) continue;
        CaseData out{kCapRootsOfUnity, "complex.roots",
                     {{"case", "roots_of_unity"}, {"expression", sum}},
                     {{"value", json::array({0.0, 0.0})}},
                     sum, "independent roots-of-unity sum identity oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("roots of unity generator exhausted");
}


// 7) branch cuts and principal log/powers (100)
CaseData build_branch_cuts(int local) {
    std::set<std::string> seen;
    int emitted = 0;
    for (int a = 1; a <= 20 && emitted < 100; ++a) {
        for (int variant = 0; variant < 5 && emitted < 100; ++variant) {
            const int b = 1 + (a % 4);
            std::string expr;
            cd expected;
            if (variant == 0) {
                expr = "ln(-" + std::to_string(a) + ")";
                expected = cpx::principal_log(cd(-double(a), 0.0));
            } else if (variant == 1) {
                expr = "ln(-" + std::to_string(a) + " + " + std::to_string(b) + "*i)";
                expected = cpx::principal_log(cd(-double(a), double(b)));
            } else if (variant == 2) {
                expr = "ln(-" + std::to_string(a) + " - " + std::to_string(b) + "*i)";
                expected = cpx::principal_log(cd(-double(a), -double(b)));
            } else if (variant == 3) {
                expr = "ln(-" + std::to_string(a) + "*i)";
                expected = cpx::principal_log(cd(0.0, -double(a)));
            } else {
                expr = "sqrt(-" + std::to_string(a) + ")";
                expected = cpx::principal_sqrt(cd(-double(a), 0.0));
            }
            if (!seen.insert(expr).second) continue;
            CaseData out{kCapBranchCuts, "complex.branch_cut",
                         {{"case", "branch_cut"}, {"expression", expr}},
                         {{"value", cpx::jpair(expected, "branch_cuts")}},
                         expr, "independent principal-branch evaluation oracle"};
            if (emitted == local) return out;
            ++emitted;
        }
    }
    throw ValidationError("branch cuts generator exhausted");
}


// 8) complex transcendental log/trig/hyperbolic (150)
CaseData build_transcendental(int local) {
    std::set<std::string> seen;
    int emitted = 0;
    for (int a = -6; a <= 6 && emitted < 150; ++a) {
        for (int b = -6; b <= 6 && emitted < 150; ++b) {
            if (a == 0 && b == 0) continue;
            const int k = (emitted + (a + 4) * 3 + (b + 4)) % 7;
            const std::string zarg = cpx::zin(a, b);
            const cd z{double(a), double(b)};
            std::string expr;
            cd expected;
            if (k == 0) { expr = "exp" + zarg; expected = std::exp(z); }
            else if (k == 1) { expr = "sin" + zarg; expected = std::sin(z); }
            else if (k == 2) { expr = "cos" + zarg; expected = std::cos(z); }
            else if (k == 3) { expr = "sinh" + zarg; expected = std::sinh(z); }
            else if (k == 4) { expr = "cosh" + zarg; expected = std::cosh(z); }
            else if (k == 5) {
                if (a <= 0) {
                    expr = "ln" + zarg;
                    expected = cpx::principal_log(z);
                } else {
                    expr = "tan" + zarg;
                    expected = std::tan(z);
                }
            } else {
                expr = "tanh" + zarg;
                expected = std::tanh(z);
            }
            if (!seen.insert(expr).second) continue;
            CaseData out{kCapTranscendental, "complex.transcendental",
                         {{"case", "evaluate"}, {"expression", expr}},
                         {{"value", cpx::jpair(expected, "transcendental")}},
                         expr, "independent complex transcendental evaluation oracle"};
            if (emitted == local) return out;
            ++emitted;
        }
    }
    throw ValidationError("complex transcendental generator exhausted");
}


// 9) Mobius transformations (120)
CaseData build_mobius(int local) {
    cpx::SplitMix64 rng(cpx::complex_block_seed(0x109, 0));
    const std::vector<std::pair<long long, long long>> smallC = {
        {1, 0}, {-1, 0}, {0, 1}, {0, -1}, {1, 1}, {1, -1}, {-1, 1}, {-1, -1},
        {2, 0}, {-2, 0}, {0, 2}, {0, -2}};
    std::set<std::string> seen;
    int emitted = 0;
    for (int outer = 0; outer < 200000 && emitted <= local; ++outer) {
        auto rc = [&]() { return smallC[static_cast<size_t>(rng.range(smallC.size()))]; };
        auto [ar, ai] = rc();
        auto [br, bi] = rc();
        auto [cr, ci] = rc();
        auto [dr, di] = rc();
        const cd a{double(ar), double(ai)}, b{double(br), double(bi)};
        const cd c{double(cr), double(ci)}, d{double(dr), double(di)};
        if (std::abs(a * d - b * c) < 1e-9) continue;
        if (std::abs(a) + std::abs(b) + std::abs(c) + std::abs(d) > 12) continue;
        // Avoid identity/translation affine maps with unboundedly many or no
        // finite fixed points.
        if (std::abs(c) < 1e-12 && std::abs(a - d) < 1e-12) continue;
        std::vector<cd> z(4);
        bool ok = true;
        std::set<std::string> local_points;
        for (int i = 0; i < 4; ++i) {
            bool placed = false;
            for (int attempt = 0; attempt < 50; ++attempt) {
                const long long xr = rng.rangeInt(-4, 4), xi = rng.rangeInt(-3, 3);
                const cd cand{double(xr), double(xi)};
                if (std::abs(c * cand + d) < 0.2) continue;
                if (i > 0 && std::abs(cand - z[0]) < 1e-9) continue;
                if (local_points.count(cpx::z_text(cand))) continue;
                z[i] = cand;
                local_points.insert(cpx::z_text(cand));
                placed = true;
                break;
            }
            if (!placed || std::abs(c * z[i] + d) < 0.2) { ok = false; break; }
        }
        if (!ok) continue;
        const std::string sa = cpx::z_text(a), sb = cpx::z_text(b);
        const std::string sc = cpx::z_text(c), sd = cpx::z_text(d);
        const std::string input = "Mobius T(z)=(" + sa + "*z + " + sb + ")/(" + sc +
            "*z + " + sd + ") at z=(" + cpx::z_text(z[0]) + "," + cpx::z_text(z[1]) +
            "," + cpx::z_text(z[2]) + "," + cpx::z_text(z[3]) + ")";
        if (!seen.insert(input).second) continue;
        std::vector<cd> img(4);
        for (int i = 0; i < 4; ++i)
            img[static_cast<size_t>(i)] = cpx::mobius_eval(a, b, c, d, z[static_cast<size_t>(i)]);
        const cd cr_before = cpx::cross_ratio(z);
        const cd cr_after = cpx::cross_ratio(img);
        const cd det = a * d - b * c;
        const std::vector<cd> fp = cpx::mobius_fixed_points(a, b, c, d);
        json expected = {
            {"determinant", cpx::jpair(det, "mobius.determinant")},
            {"images", cpx::jpair_vec(img, "mobius.images")},
            {"cross_ratio_before", cpx::jpair(cr_before, "mobius.cross_ratio_before")},
            {"cross_ratio_after", cpx::jpair(cr_after, "mobius.cross_ratio_after")},
            {"fixed_points", {{"__multiset__", cpx::jpair_vec(fp, "mobius.fixed_points")}}}
        };
        json params = {
            {"case", "mobius"},
            {"a", cpx::jpair(a, "mobius.a")}, {"b", cpx::jpair(b, "mobius.b")},
            {"c", cpx::jpair(c, "mobius.c")}, {"d", cpx::jpair(d, "mobius.d")},
            {"z1", cpx::jpair(z[0], "mobius.z1")}, {"z2", cpx::jpair(z[1], "mobius.z2")},
            {"z3", cpx::jpair(z[2], "mobius.z3")}, {"z4", cpx::jpair(z[3], "mobius.z4")}
        };
        CaseData out{kCapMobius, "complex.mobius", params, expected, input,
                     "independent Mobius image, cross-ratio, determinant, and fixed-point oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("Mobius generator exhausted");
}


// 10) conformal mappings (60)
CaseData build_conformal(int local) {
    const std::vector<std::string> funcs = {
        "z^2", "z^3", "z^2 + 2*z", "z^3 - 3*z", "2*z^2 + z + 1",
        "z^4 + z", "1/z", "(z + 1)/(z - 1)", "z^2/(z + 2)", "exp(z)"};
    const std::vector<std::pair<int, int>> derivSafe = {
        {1, 0}, {2, 0}, {3, 0}, {0, 1}, {0, 2}, {1, 1}, {-1, 1}, {1, -1},
        {-2, 0}, {0, -2}, {2, 1}, {2, -1}};
    std::set<std::string> seen;
    int emitted = 0;
    auto arg_of = [](cd w) {
        if (w.imag() == 0.0) w = cd(w.real(), 0.0);
        return std::atan2(w.imag(), w.real());
    };
    for (int fi = 0; fi < static_cast<int>(funcs.size()) && emitted < 60; ++fi) {
        for (int pi = 0; pi < static_cast<int>(derivSafe.size()) && emitted < 60; ++pi) {
            const std::string& f = funcs[static_cast<size_t>(fi)];
            const auto& dz = derivSafe[static_cast<size_t>((pi + fi) % derivSafe.size())];
            const cd z0{double(dz.first), double(dz.second)};
            const int vk = (emitted + fi) % 4;
            cd v1(1.0, 0.0), v2(0.0, 1.0);
            if (vk == 1) { v1 = cd(1.0, 1.0); v2 = cd(-1.0, 1.0); }
            else if (vk == 2) { v1 = cd(2.0, 1.0); v2 = cd(1.0, 2.0); }
            else if (vk == 3) { v1 = cd(1.0, -1.0); v2 = cd(1.0, 2.0); }
            const std::string input = "conformal map f(z)=" + f + " at z0=" +
                cpx::z_text(z0) + ", tangent vectors v1=" + cpx::z_text(v1) +
                ", v2=" + cpx::z_text(v2);
            if (!seen.insert(input).second) continue;
            cd fv, dv;
            try {
                auto ast = cpx::CParser(f).parse();
                auto d = cpx::eval_cnode_dual(ast, z0);
                fv = d.v;
                dv = d.d;
            } catch (...) {
                continue;
            }
            if (!std::isfinite(std::abs(fv)) || !std::isfinite(std::abs(dv)) ||
                std::abs(dv) <= 1e-8)
                continue;
            double angle = arg_of(v2) - arg_of(v1);
            while (angle > kPi) angle -= 2.0 * kPi;
            while (angle <= -kPi) angle += 2.0 * kPi;
            json params = {
                {"case", "conformal"}, {"f", f},
                {"z0", cpx::jpair(z0, "conformal.z0")},
                {"v1", cpx::jpair(v1, "conformal.v1")},
                {"v2", cpx::jpair(v2, "conformal.v2")}
            };
            json expected = {
                {"f_value", cpx::jpair(fv, "conformal.f_value")},
                {"derivative", cpx::jpair(dv, "conformal.derivative")},
                {"v1_image", cpx::jpair(dv * v1, "conformal.v1_image")},
                {"v2_image", cpx::jpair(dv * v2, "conformal.v2_image")},
                {"angle_before", cpx::jnum(angle, "conformal.angle_before")},
                {"angle_after", cpx::jnum(angle, "conformal.angle_after")}
            };
            CaseData out{kCapConformal, "complex.conformal", params, expected, input,
                         "independent conformal derivative and angle oracle"};
            if (emitted == local) return out;
            ++emitted;
        }
    }
    throw ValidationError("conformal generator exhausted");
}


// 11) Cauchy-Riemann equations (70)
CaseData build_cauchy_riemann(int local) {
    struct UV { std::string u, v; };
    const std::vector<UV> pairs = {
        {"x^2 - y^2", "2*x*y"},
        {"x^3 - 3*x*y^2", "3*x^2*y - y^3"},
        {"x^4 - 6*x^2*y^2 + y^4", "4*x^3*y - 4*x*y^3"},
        {"exp(x)*cos(y)", "exp(x)*sin(y)"},
        {"exp(2*x)*cos(2*y)", "exp(2*x)*sin(2*y)"},
        {"sinh(x)*sin(y)", "-cosh(x)*cos(y)"},
        {"cosh(x)*cos(y)", "sinh(x)*sin(y)"},
        {"x*y", "(y^2 - x^2)/2"},
        {"x/(x^2 + y^2)", "-y/(x^2 + y^2)"},
        {"3*x^2*y - y^3", "3*x*y^2 - x^3"}};
    const std::vector<std::pair<double, double>> pts = {
        {0.5, 0.25}, {1.0, -0.5}, {-0.75, 1.25}, {1.5, 0.75},
        {-1.25, -0.5}, {2.0, 0.5}, {0.25, -1.75}};
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; emitted < 70 && i < 1000; ++i) {
        const UV& pr = pairs[static_cast<size_t>(i % static_cast<int>(pairs.size()))];
        const int scale = 1 + (i / static_cast<int>(pairs.size()));
        std::string u = pr.u, v = pr.v;
        if (scale > 1) {
            u = std::to_string(scale) + "*(" + u + ")";
            v = std::to_string(scale) + "*(" + v + ")";
        }
        const auto& pt = pts[static_cast<size_t>(i % static_cast<int>(pts.size()))];
        const double x0 = pt.first, y0 = pt.second;
        const std::string input = "Cauchy-Riemann for u=" + u + ", v=" + v +
            " at (x,y)=(" + fmt_num(x0, 4) + "," + fmt_num(y0, 4) + ")";
        if (!seen.insert(input).second) continue;
        auto ua = cpx::RParser(u).parse();
        auto va = cpx::RParser(v).parse();
        const cpx::Jet ju = cpx::eval_rnode(ua, x0, y0);
        const cpx::Jet jv = cpx::eval_rnode(va, x0, y0);
        if (!cpx::close_num(ju.dx, jv.dy, 1e-8) || !cpx::close_num(ju.dy, -jv.dx, 1e-8))
            throw ValidationError("Cauchy-Riemann generator produced non-analytic pair");
        json expected = {
            {"u_x", cpx::jnum(ju.dx, "cauchy_riemann.u_x")},
            {"u_y", cpx::jnum(ju.dy, "cauchy_riemann.u_y")},
            {"v_x", cpx::jnum(jv.dx, "cauchy_riemann.v_x")},
            {"v_y", cpx::jnum(jv.dy, "cauchy_riemann.v_y")},
            {"derivative", cpx::jpair(cd(ju.dx, jv.dx), "cauchy_riemann.derivative")}
        };
        json params = {
            {"case", "cauchy_riemann"}, {"u", u}, {"v", v},
            {"point", json::array({x0, y0})}
        };
        CaseData out{kCapCauchyRiemann, "complex.cauchy_riemann", params, expected,
                     input, "independent Cauchy-Riemann derivative oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("Cauchy-Riemann generator exhausted");
}


// 12) harmonic conjugates (70)
CaseData build_harmonic(int local) {
    const std::vector<std::string> harmonics = {
        "x^2 - y^2", "x^3 - 3*x*y^2", "x^4 - 6*x^2*y^2 + y^4",
        "exp(x)*cos(y)", "exp(2*x)*cos(2*y)", "sinh(x)*sin(y)",
        "cosh(x)*cos(y)", "x^2*y - y^3/3"};
    const std::vector<std::pair<double, double>> pts = {
        {0.5, 0.25}, {-0.75, 0.5}, {1.25, -0.5}, {0.25, 1.0},
        {-1.0, -0.75}, {0.75, 1.25}, {1.5, 0.25}};
    std::set<std::string> seen;
    int emitted = 0;
    for (int i = 0; emitted < 70 && i < 1000; ++i) {
        const std::string& base =
            harmonics[static_cast<size_t>(i % static_cast<int>(harmonics.size()))];
        const int a = 1 + (i / static_cast<int>(harmonics.size())) % 5;
        const int b = 1 + (i / (static_cast<int>(harmonics.size()) * 5)) % 4;
        const std::string u = std::to_string(a) + "*(" + base + ") + " +
                              std::to_string(b) + "*(x^2 - y^2)";
        const auto& pt = pts[static_cast<size_t>(i % static_cast<int>(pts.size()))];
        const double x0 = pt.first, y0 = pt.second;
        const std::string input = "harmonic conjugate of u=" + u +
            " at (x,y)=(" + fmt_num(x0, 4) + "," + fmt_num(y0, 4) + ")";
        if (!seen.insert(input).second) continue;
        auto ua = cpx::RParser(u).parse();
        const cpx::Jet ju = cpx::eval_rnode(ua, x0, y0);
        if (!cpx::close_num(ju.dxx + ju.dyy, 0.0, 1e-8))
            throw ValidationError("harmonic generator produced non-harmonic function");
        const double vval = cpx::harmonic_conjugate_at(ua, x0, y0);
        json expected = {
            {"u_x", cpx::jnum(ju.dx, "harmonic.u_x")},
            {"u_y", cpx::jnum(ju.dy, "harmonic.u_y")},
            {"u_xx", cpx::jnum(ju.dxx, "harmonic.u_xx")},
            {"u_yy", cpx::jnum(ju.dyy, "harmonic.u_yy")},
            {"laplacian", 0.0},
            {"v", cpx::jnum(vval, "harmonic.v")},
            {"v_x", cpx::jnum(-ju.dy, "harmonic.v_x")},
            {"v_y", cpx::jnum(ju.dx, "harmonic.v_y")}
        };
        json params = {
            {"case", "harmonic"}, {"u", u},
            {"point", json::array({x0, y0})}
        };
        CaseData out{kCapHarmonic, "complex.harmonic_conjugate", params, expected,
                     input, "independent harmonic Laplacian, path-integral conjugate, and C-R oracle"};
        if (emitted == local) return out;
        ++emitted;
    }
    throw ValidationError("harmonic conjugate generator exhausted");
}

} // namespace complex_gen
