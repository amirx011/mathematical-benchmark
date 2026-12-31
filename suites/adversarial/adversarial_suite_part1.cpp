// SPDX-License-Identifier: GPL-3.0-or-later
// adversarial_suite suite case builders, part 1.
#include "adversarial_suite_helpers.hpp"

namespace adversarial_gen {


// 1) special_legendre (240)
CaseData build_legendre(int i) {
    static const int leg_x[20][2] = {
        {-5, 6}, {-4, 5}, {-3, 4}, {-2, 3}, {-3, 5}, {-1, 2}, {-2, 5}, {-1, 3}, {-1, 4}, {-1, 6},
        {1, 6}, {1, 4}, {1, 3}, {2, 5}, {1, 2}, {3, 5}, {2, 3}, {3, 4}, {4, 5}, {5, 6}
    };
    const int n = 1 + i / 20;
    const auto& fx = leg_x[i % 20];
    const double x = frac_val(fx[0], fx[1]);
    json params = {{"kind", "legendre"}, {"n", n}, {"x", x}};
    return make_case(kCapLegendre, "adv.special_function_gap", params,
                     "Legendre P_" + std::to_string(n) + "(" +
                         adversarial::frac_string(fx[0], fx[1]) + ")",
                     "independent Legendre three-term recurrence oracle",
                     1e-9, 1e-8);
}


// 2) special_bessel (200)
CaseData build_bessel(int i) {
    struct NuSpec { double value; const char* label; };
    static const NuSpec nus[10] = {
        {0.0, "0"}, {1.0, "1"}, {2.0, "2"}, {3.0, "3"}, {4.0, "4"},
        {0.5, "1/2"}, {1.5, "3/2"}, {2.5, "5/2"}, {0.25, "1/4"}, {0.75, "3/4"}
    };
    static const int bes_x[20][2] = {
        {1, 4}, {1, 2}, {3, 4}, {1, 1}, {5, 4}, {3, 2}, {7, 4}, {2, 1}, {9, 4}, {5, 2},
        {3, 1}, {7, 2}, {4, 1}, {9, 2}, {5, 1}, {11, 2}, {6, 1}, {13, 4}, {15, 4}, {8, 3}
    };
    const NuSpec& nu = nus[i / 20];
    const auto& fx = bes_x[i % 20];
    const double x = frac_val(fx[0], fx[1]);
    const std::string xs = adversarial::frac_string(fx[0], fx[1]);
    json params = {{"kind", "bessel"}, {"nu", nu.value}, {"x", x}};
    return make_case(kCapBessel, "adv.special_function_gap", params,
                     std::string("Bessel J_") + nu.label + "(" + xs + "), Y_" +
                         nu.label + "(" + xs + ")",
                     "independent C++ cylindrical Bessel and Neumann oracle",
                     1e-8, 1e-8);
}


// 3) bessel_series (70)
CaseData build_bessel_series(int i) {
    static const char* bf[14] = {
        "1", "x", "x^2", "x^3", "1 - x", "1 - x^2", "x*(1 - x)",
        "2*x + 1", "1 + x^2", "sin(x)", "cos(x)", "exp(-x)",
        "x^2 - x", "3 - 2*x"
    };
    static const char* bL[5] = {"1", "3/2", "2", "5/2", "3"};
    static const double b_frac[5] = {0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 0.75};
    const std::string f = bf[i % 14];
    const int k = i / 14;
    const int nu = k % 2;
    const double L = (k == 0) ? 1.0 : (k == 1 ? 1.5 : (k == 2 ? 2.0 : (k == 3 ? 2.5 : 3.0)));
    const int N = 3 + (i % 4);
    const double x0 = L * b_frac[i % 5];
    json params = {{"kind", "bessel_series"}, {"f", f}, {"nu", nu}, {"L", L},
                   {"x0", x0}, {"N", N}};
    return make_case(kCapBesselSeries, "adv.special_function_gap", params,
                     "Bessel series of " + f + " on [0," + bL[k] + "] nu=" +
                         std::to_string(nu) + " x0=" + numerical::num_text(x0, 6) +
                         " N=" + std::to_string(N),
                     "independent Bessel-zero bracketing and Simpson quadrature oracle",
                     1e-4, 1e-4);
}


// 4) orthogonal_series (100)
CaseData build_orthogonal_series(int i) {
    static const char* of[10] = {
        "1", "x", "x^2", "x^3", "1 - x^2", "x^2 + x",
        "exp(x)", "sin(x)", "cos(x)", "2*x + 1"
    };
    static const char* fams[4] = {"legendre", "chebyshev", "sine", "cosine"};
    static const double xfrac[5] = {0.2, 0.35, 0.5, 0.65, 0.8};
    const std::string fam = fams[i / 25];
    const int j = i % 25;
    const std::string f = of[j % 10];
    const int combo = j / 10;
    const double a = (combo == 0) ? -1.0 : 0.0;
    const double b = (combo == 2) ? 2.0 : 1.0;
    const int N = 3 + (j % 4);
    const double x0 = a + (b - a) * xfrac[j % 5];
    json params = {{"kind", "orthogonal_series"}, {"f", f}, {"family", fam},
                   {"a", a}, {"b", b}, {"x0", x0}, {"N", N}};
    const char* interval = (combo == 0) ? "-1,1" : (combo == 1 ? "0,1" : "0,2");
    return make_case(kCapOrthogonalSeries, "adv.symbolic_stress", params,
                     fam + " series of " + f + " on [" + interval + "] at x0=" +
                         numerical::num_text(x0, 4) + ", N=" + std::to_string(N),
                     "independent orthogonal-series coefficient quadrature oracle",
                     1e-4, 1e-4);
}


// 5) special_erf_numeric (190)
CaseData build_erf_numeric(int i) {
    struct Frac { int p; int q; };
    static const std::vector<Frac> rats = [] {
        std::vector<Frac> v;
        for (int q = 1; q <= 16 && v.size() < 260; ++q) {
            for (int p = -16; p <= 16 && v.size() < 260; ++p) {
                if (p == 0) continue;
                if (std::gcd(std::abs(p), q) != 1) continue;
                if (std::fabs(static_cast<double>(p) / q) > 5.0) continue;
                v.push_back({p, q});
            }
        }
        return v;
    }();
    const Frac fr = rats[static_cast<size_t>(i)];
    const bool use_erfc = (i % 2 == 1);
    const std::string arg = adversarial::frac_string(fr.p, fr.q);
    const double av = frac_val(fr.p, fr.q);
    const std::string fn = use_erfc ? "erfc" : "erf";
    const std::string expr = fn + "(" + arg + ")";
    json params = {{"kind", "erf_numeric"}, {"function", fn}, {"x", av},
                   {"expression", expr}};
    return make_case(kCapErfNumeric, "adv.special_function_gap", params, expr,
                     "independent C++ erf/erfc oracle", 1e-11, 1e-8);
}


// 6) gaussian_integral_erf (150)
CaseData build_gaussian(int i) {
    static const int b_fracs[15][2] = {
        {1, 4}, {1, 2}, {3, 4}, {1, 1}, {5, 4}, {3, 2}, {7, 4}, {2, 1},
        {9, 4}, {5, 2}, {3, 1}, {7, 2}, {4, 1}, {9, 2}, {5, 1}
    };
    const int a = 1 + i / 15;
    const auto& fb = b_fracs[i % 15];
    const std::string bstr = adversarial::frac_string(fb[0], fb[1]);
    const double bv = frac_val(fb[0], fb[1]);
    const std::string expr = "integrate(exp(-" + std::to_string(a) + "*x^2),x,0," + bstr + ")";
    json params = {{"kind", "gaussian_integral"}, {"a", a}, {"b", bv},
                   {"expression", expr}};
    return make_case(kCapGaussianIntegral, "adv.special_function_gap", params, expr,
                     "independent closed-form erf Gaussian integral oracle", 1e-9, 1e-7);
}


// 7) solve_quadratic_roots / solve_complex_roots_trap (120, interleaved)
CaseData build_roots(int i) {
    const bool complex_case = (i % 2 == 1);
    const int m = 1 + i / 2;
    if (!complex_case) {
        const std::string expr = "solve(x^2 - " + std::to_string(m * m) + "=0,x)";
        json params = {{"kind", "quadratic_roots"}, {"m", m}, {"expression", expr}};
        return make_case(kCapQuadraticRoots, "adv.domain_trap", params, expr,
                         "independent exact quadratic-root factorization oracle",
                         1e-9, 1e-9);
    }
    const std::string expr = "solve(x^2 + " + std::to_string(m * m) + "=0,x)";
    json params = {{"kind", "complex_roots"}, {"m", m}, {"expression", expr}};
    return make_case(kCapComplexRoots, "adv.domain_trap", params, expr,
                     "independent exact complex quadratic-root factorization oracle",
                     1e-9, 1e-9);
}


// 8) malformed_syntax_rejection (80)
CaseData build_malformed(int i) {
    const int k = i + 1;
    const std::string ks = std::to_string(k);
    std::string bad;
    switch (i % 28) {
        case 0: bad = "sin(" + ks + "*x"; break;
        case 1: bad = "(((" + ks; break;
        case 2: bad = "x + " + ks + " +"; break;
        case 3: bad = "1 +* " + ks; break;
        case 4: bad = "sqrt(" + ks + "*x"; break;
        case 5: bad = ks + "*sin(x"; break;
        case 6: bad = "cos(" + ks + "*x))"; break;
        case 7: bad = "x + " + ks + "**"; break;
        case 8: bad = ks + " /"; break;
        case 9: bad = ks + " + * * " + ks; break;
        case 10: bad = "log(" + ks; break;
        case 11: bad = "exp(" + ks + "*x"; break;
        case 12: bad = "((" + ks + " + x"; break;
        case 13: bad = "x^" + ks + " +"; break;
        case 14: bad = "2 / " + ks + " /"; break;
        case 15: bad = "sin(cos(" + ks + "*x)"; break;
        case 16: bad = "(" + ks + "*x))"; break;
        case 17: bad = "tan(" + ks + "*x"; break;
        case 18: bad = "abs(" + ks + "*x"; break;
        case 19: bad = "1.." + ks; break;
        case 20: bad = "*" + ks; break;
        case 21: bad = "x + ) " + ks; break;
        case 22: bad = "ln(" + ks + " +"; break;
        case 23: bad = "sqrt(x)) + " + ks; break;
        case 24: bad = "1 + (" + ks + " *"; break;
        case 25: bad = "sin(" + ks + " +)"; break;
        case 26: bad = "exp(" + ks + " +)"; break;
        default: bad = ks + " + " + ks + ")"; break;
    }
    json params = {{"kind", "syntax_probe"}, {"expression", bad},
                   {"expected_rejection", true}};
    return make_case(kCapSyntaxRejection, "adv.syntax_rejection", params,
                     "reject malformed: " + bad,
                     "deterministic expression-parser rejection oracle",
                     0.0, 0.0);
}


// 9) symbolic_identities (80)
CaseData build_symbolic_identity(int i) {
    const int fam = i / 10;
    const int k = (i % 10) + 1;
    const std::string ks = std::to_string(k);
    std::string expr;
    if (fam == 0) {
        expr = "simplify(sin(" + ks + "*x)^2 + cos(" + ks + "*x)^2)";
    } else if (fam == 1) {
        expr = "simplify(tan(" + ks + "*x)*cos(" + ks + "*x) - sin(" + ks + "*x))";
    } else if (fam == 2) {
        expr = "simplify((x^2 - " + std::to_string(k * k) + ")/(x - " + ks + "))";
    } else if (fam == 3) {
        expr = "simplify(exp(ln(" + ks + "*x)) - " + ks + "*x)";
    } else if (fam == 4) {
        const int c3 = 3 * k, c2 = 3 * k * k, c1 = k * k * k;
        expr = "simplify((x + " + ks + ")^3 - (x^3 + " + std::to_string(c3) +
               "*x^2 + " + std::to_string(c2) + "*x + " + std::to_string(c1) + "))";
    } else if (fam == 5) {
        expr = "simplify(sin(" + ks + "*x)*cos(" + ks + "*x) - sin(" +
               std::to_string(2 * k) + "*x)/2)";
    } else if (fam == 6) {
        expr = "simplify(exp(" + ks + "*x)*exp(-" + ks + "*x) - 1)";
    } else {
        expr = "simplify((x + " + ks + ")^2 - x^2 - " + std::to_string(2 * k) +
               "*x - " + std::to_string(k * k) + ")";
    }
    json params = {{"kind", "symbolic_identity"}, {"family", fam},
                   {"parameter", k}, {"expression", expr}};
    return make_case(kCapSymbolicIdentity, "adv.symbolic_identity", params, expr,
                     "independent multi-point numeric identity residual oracle",
                     1e-7, 1e-7);
}


// 10) limits_numeric (60)
CaseData build_limits(int i) {
    std::string expr;
    std::string kind;
    std::string limit_kind;
    json params = {{"kind", "numeric_limit"}};
    std::string operation = "adv.numeric_limit";
    if (i < 10) {
        const int a = 1 + i;
        const int b = 2 + (a % 4);
        expr = "limit(sin(" + std::to_string(a) + "*x)/(" + std::to_string(b) + "*x),x,0)";
        limit_kind = "sin_ratio";
        params["a"] = a;
        params["b"] = b;
    } else if (i < 18) {
        const int a = 1 + (i - 10);
        expr = "limit((1 + " + std::to_string(a) + "/x)^x,x,oo)";
        limit_kind = "exp_ratio_power";
        params["a"] = a;
    } else if (i < 23) {
        static const int pairs[5][2] = {{1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 2}};
        const auto& pr = pairs[i - 18];
        expr = "limit((exp(" + std::to_string(pr[0]) + "*x) - 1)/(" +
               std::to_string(pr[1]) + "*x),x,0)";
        limit_kind = "exp_ratio";
        params["a"] = pr[0];
        params["b"] = pr[1];
    } else if (i < 28) {
        static const int pairs[5][2] = {{1, 3}, {2, 5}, {3, 2}, {4, 3}, {5, 4}};
        const auto& pr = pairs[i - 23];
        expr = "limit(ln(1 + " + std::to_string(pr[0]) + "*x)/(" +
               std::to_string(pr[1]) + "*x),x,0)";
        limit_kind = "log_ratio";
        params["a"] = pr[0];
        params["b"] = pr[1];
    } else if (i < 33) {
        static const int pairs[5][2] = {{1, 1}, {2, 1}, {3, 1}, {1, 2}, {2, 3}};
        const auto& pr = pairs[i - 28];
        expr = "limit((cos(" + std::to_string(pr[0]) + "*x) - 1)/(" +
               std::to_string(pr[1]) + "*x^2),x,0)";
        limit_kind = "cos_ratio";
        params["a"] = pr[0];
        params["b"] = pr[1];
    } else if (i < 38) {
        static const int pairs[5][2] = {{1, 1}, {2, 1}, {1, 2}, {3, 1}, {2, 3}};
        const auto& pr = pairs[i - 33];
        expr = "limit((tan(" + std::to_string(pr[0]) + "*x) - sin(" +
               std::to_string(pr[0]) + "*x))/(" + std::to_string(pr[1]) + "*x^3),x,0)";
        limit_kind = "tan_minus_sin";
        params["a"] = pr[0];
        params["b"] = pr[1];
        operation = "adv.cancellation";
    } else if (i < 43) {
        const int a = 2 + (i - 38);
        expr = "limit((x^2 - " + std::to_string(a * a) + ")/(x - " +
               std::to_string(a) + "),x," + std::to_string(a) + ")";
        limit_kind = "removable_quotient";
        params["a"] = a;
    } else if (i < 48) {
        static const int quads[5][4] = {
            {1, 1, 2, 1}, {3, 2, 4, 5}, {5, 1, 2, 3}, {2, 3, 5, 7}, {4, 1, 3, 2}
        };
        const auto& q = quads[i - 43];
        expr = "limit((" + std::to_string(q[0]) + "*x^2 + " + std::to_string(q[1]) +
               "*x)/(" + std::to_string(q[2]) + "*x^2 + " + std::to_string(q[3]) +
               "),x,oo)";
        limit_kind = "rational_tail_ratio";
        params["a"] = q[0];
        params["b"] = q[2];
    } else if (i < 54) {
        static const int pairs[6][2] = {{1, 1}, {2, 1}, {3, 2}, {1, 3}, {2, 5}, {4, 3}};
        const auto& pr = pairs[i - 48];
        expr = "limit((1 - cos(" + std::to_string(pr[0]) + "*x))/(" +
               std::to_string(pr[1]) + "*x^2),x,0)";
        limit_kind = "one_minus_cos";
        params["a"] = pr[0];
        params["b"] = pr[1];
        operation = "adv.cancellation";
    } else {
        const int b = 1 + (i - 54);
        expr = "limit((x - sin(x))/(" + std::to_string(b) + "*x^3),x,0)";
        limit_kind = "x_minus_sin";
        params["b"] = b;
        operation = "adv.cancellation";
    }
    params["limit_kind"] = limit_kind;
    params["expression"] = expr;
    return make_case(kCapNumericLimits, operation, params, expr,
                     "independent series-expansion limit oracle", 1e-9, 1e-6);
}

} // namespace adversarial_gen
