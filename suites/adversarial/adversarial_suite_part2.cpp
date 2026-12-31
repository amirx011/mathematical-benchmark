// SPDX-License-Identifier: GPL-3.0-or-later
// adversarial_suite suite case builders, part 2.
#include "adversarial_suite_helpers.hpp"

namespace adversarial_gen {


// 11) calc_special_function_gap (60)
CaseData build_special_gap(int i) {
    const std::string kind = "special_gap";
    if (i < 10) {
        static const char* exprs[10] = {
            "Gamma(5)", "Gamma(1/2)", "Gamma(3/2)", "Gamma(5/2)", "Gamma(7/2)",
            "Gamma(1/3)", "Gamma(2/3)", "Gamma(4/3)", "Gamma(5/3)", "Gamma(1/4)"
        };
        static const double vals[10] = {
            5.0, 0.5, 1.5, 2.5, 3.5,
            1.0 / 3.0, 2.0 / 3.0, 4.0 / 3.0, 5.0 / 3.0, 0.25
        };
        json params = {{"kind", kind}, {"family", "gamma"},
                       {"parameters", json::array({vals[i]})},
                       {"expression", exprs[i]}};
        return make_case(kCapCoverageGap, "adv.special_function_gap", params, exprs[i],
                         "independent C++ gamma-function oracle", 1e-9, 1e-9);
    }
    if (i < 18) {
        static const char* exprs[8] = {
            "Beta(2, 3)", "Beta(1/2, 1/2)", "Beta(5/3, 2/3)", "Beta(3, 4)",
            "Beta(1/3, 2/3)", "Beta(7/2, 1/2)", "Beta(4, 5)", "Beta(3/2, 5/2)"
        };
        static const double pairs[8][2] = {
            {2.0, 3.0}, {0.5, 0.5}, {5.0 / 3.0, 2.0 / 3.0}, {3.0, 4.0},
            {1.0 / 3.0, 2.0 / 3.0}, {3.5, 0.5}, {4.0, 5.0}, {1.5, 2.5}
        };
        const int j = i - 10;
        json params = {{"kind", kind}, {"family", "beta"},
                       {"parameters", json::array({pairs[j][0], pairs[j][1]})},
                       {"expression", exprs[j]}};
        return make_case(kCapCoverageGap, "adv.special_function_gap", params, exprs[j],
                         "independent gamma-function beta identity oracle", 1e-9, 1e-9);
    }
    if (i < 27) {
        static const char* exprs[9] = {
            "Zeta(2)", "Zeta(3)", "Zeta(4)", "Zeta(5)", "Zeta(6)",
            "Zeta(1/2)", "Zeta(3/2)", "Zeta(2/3)", "Zeta(10)"
        };
        static const double vals[9] = {2.0, 3.0, 4.0, 5.0, 6.0,
                                       0.5, 1.5, 2.0 / 3.0, 10.0};
        const int j = i - 18;
        json params = {{"kind", kind}, {"family", "zeta"},
                       {"parameters", json::array({vals[j]})},
                       {"expression", exprs[j]}};
        return make_case(kCapCoverageGap, "adv.special_function_gap", params, exprs[j],
                         "independent C++ Riemann zeta oracle", 1e-9, 1e-9);
    }
    if (i < 35) {
        static const char* exprs[8] = {
            "HermiteH(1, x)", "HermiteH(2, x)", "HermiteH(3, x)",
            "HermiteH(4, x)", "HermiteH(5, x)", "HermiteH(2, 1/2)",
            "HermiteH(3, -1)", "HermiteH(4, 2)"
        };
        static const int ns[8] = {1, 2, 3, 4, 5, 2, 3, 4};
        static const bool symbolic[8] = {true, true, true, true, true, false, false, false};
        static const double xs[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.5, -1.0, 2.0};
        const int j = i - 27;
        json params = {{"kind", kind}, {"family", "hermite"}, {"n", ns[j]}};
        params["x"] = symbolic[j] ? json("x") : json(xs[j]);
        params["expression"] = exprs[j];
        return make_case(kCapCoverageGap, "adv.special_function_gap", params, exprs[j],
                         "independent Hermite polynomial recurrence oracle", 1e-9, 1e-8);
    }
    if (i < 43) {
        static const char* exprs[8] = {
            "LaguerreL(1, x)", "LaguerreL(2, x)", "LaguerreL(3, x)",
            "LaguerreL(4, x)", "LaguerreL(5, x)", "LaguerreL(2, 1/2)",
            "LaguerreL(3, -1)", "LaguerreL(4, 2)"
        };
        static const int ns[8] = {1, 2, 3, 4, 5, 2, 3, 4};
        static const bool symbolic[8] = {true, true, true, true, true, false, false, false};
        static const double xs[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.5, -1.0, 2.0};
        const int j = i - 35;
        json params = {{"kind", kind}, {"family", "laguerre"}, {"n", ns[j]}};
        params["x"] = symbolic[j] ? json("x") : json(xs[j]);
        params["expression"] = exprs[j];
        return make_case(kCapCoverageGap, "adv.special_function_gap", params, exprs[j],
                         "independent Laguerre polynomial recurrence oracle", 1e-9, 1e-8);
    }
    if (i < 51) {
        static const char* exprs[8] = {
            "ChebyshevT(1, x)", "ChebyshevT(2, x)", "ChebyshevT(3, x)",
            "ChebyshevT(4, x)", "ChebyshevT(5, x)", "ChebyshevT(3, 1/2)",
            "ChebyshevT(4, -1/2)", "ChebyshevT(6, 1/3)"
        };
        static const int ns[8] = {1, 2, 3, 4, 5, 3, 4, 6};
        static const bool symbolic[8] = {true, true, true, true, true, false, false, false};
        static const double xs[8] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.5, -0.5, 1.0 / 3.0};
        const int j = i - 43;
        json params = {{"kind", kind}, {"family", "chebyshev"}, {"n", ns[j]}};
        params["x"] = symbolic[j] ? json("x") : json(xs[j]);
        params["expression"] = exprs[j];
        return make_case(kCapCoverageGap, "adv.special_function_gap", params, exprs[j],
                         "independent Chebyshev polynomial recurrence oracle", 1e-9, 1e-8);
    }
    static const char* exprs[9] = {
        "Hypergeometric2F1(1/2, 1/2; 1; 1/2)",
        "Hypergeometric2F1(1, 1; 2; 1/4)",
        "Hypergeometric2F1(1/3, 2/3; 1/2; 1/3)",
        "Hypergeometric2F1(-1, 2; 3; 1/2)",
        "Hypergeometric2F1(1/2, 3/2; 2; 1/4)",
        "Hypergeometric2F1(2, 1; 4; 1/3)",
        "Hypergeometric1F1(1/2; 3/2; 1)",
        "Hypergeometric1F1(1; 2; -1)",
        "Hypergeometric0F1(1; 1/4)"
    };
    const int j = i - 51;
    json params = {{"kind", kind}, {"expression", exprs[j]}};
    if (j < 6) {
        static const double ps[6][4] = {
            {0.5, 0.5, 1.0, 0.5}, {1.0, 1.0, 2.0, 0.25},
            {1.0 / 3.0, 2.0 / 3.0, 0.5, 1.0 / 3.0},
            {-1.0, 2.0, 3.0, 0.5}, {0.5, 1.5, 2.0, 0.25},
            {2.0, 1.0, 4.0, 1.0 / 3.0}
        };
        params["family"] = "hypergeometric_2f1";
        params["parameters"] = json::array(
            {ps[j][0], ps[j][1], ps[j][2], ps[j][3]});
    } else if (j < 8) {
        static const double ps[2][3] = {
            {0.5, 1.5, 1.0}, {1.0, 2.0, -1.0}
        };
        const int k = j - 6;
        params["family"] = "hypergeometric_1f1";
        params["parameters"] = json::array({ps[k][0], ps[k][1], ps[k][2]});
    } else {
        params["family"] = "hypergeometric_0f1";
        params["parameters"] = json::array({1.0, 0.25});
    }
    return make_case(kCapCoverageGap, "adv.special_function_gap", params, exprs[j],
                     "independent hypergeometric power-series oracle", 1e-9, 1e-8);
}


// 12) non_elementary_integrals (50)
CaseData build_non_elementary(int i) {
    static const char* integrands[50] = {
        "erf(x)", "erf(2*x)", "erf(3*x)", "erf(x/2)",
        "erfc(x)", "erfc(2*x)", "erfc(3*x)", "erfc(x/3)",
        "sin(x)/x", "sin(2*x)/x", "sin(3*x)/x", "sin(x/2)/x",
        "cos(x)/x", "cos(2*x)/x", "cos(3*x)/x",
        "exp(x^2)", "exp(2*x^2)", "exp(-x^2)", "exp(-2*x^2)", "exp(-3*x^2)",
        "exp(-x^2/2)", "exp(x)/x", "exp(2*x)/x", "exp(-x)/x",
        "1/ln(x)", "1/ln(2*x)", "1/ln(x^2)", "ln(ln(x))", "ln(sin(x))",
        "ln(cos(x))", "ln(x)/x", "sin(x^2)", "cos(x^2)", "sin(x^3)",
        "cos(x^3)", "sqrt(1 + x^4)", "sqrt(1 + x^3)", "sqrt(1 - x^4)",
        "1/sqrt(1 + x^4)", "1/sqrt(1 - x^4)", "x^2*exp(x^2)",
        "x^3*exp(-x^2)", "exp(x)*ln(x)", "ln(x)^2", "sqrt(x)*ln(x)",
        "1/(x^5 + 1)", "1/(x^4 + 1)", "1/(x^6 + 1)",
        "sin(x)*exp(x^2)", "tan(x)/x"
    };
    const std::string integrand = integrands[static_cast<size_t>(i)];
    const std::string expr = "integrate(" + integrand + ",x)";
    json params = {{"kind", "non_elementary_integral"}, {"integrand", integrand},
                   {"expression", expr}};
    return make_case(kCapNonElementary, "adv.symbolic_stress", params, expr,
                     "independent elementary-antiderivative classification oracle",
                     0.0, 0.0);
}


// 13) wester_cas_torture (30)
CaseData build_wester(int i) {
    static const char* inputs[30] = {
        "integrate(1/(x^4 + 4*x^2 + 4),x)",
        "integrate(1/(x^6 + 1),x)",
        "integrate((x^4 + 1)/(x^6 + 1),x)",
        "integrate(1/(2 + cos(x)),x)",
        "integrate(1/(1 + sin(x)^2),x)",
        "integrate(sin(x)^4*cos(x)^3,x)",
        "integrate(exp(x)/(1 + exp(x)^2),x)",
        "integrate(exp(x)*sin(exp(x)),x)",
        "integrate(1/(exp(x) + exp(-x)),x)",
        "integrate(ln(x)/sqrt(x),x)",
        "integrate(ln(x + sqrt(1 + x^2)),x)",
        "integrate(x/sqrt(x^2 + 2*x + 5),x)",
        "integrate(1/(x^2*sqrt(x^2 + 1)),x)",
        "integrate(sqrt(1 + sqrt(x)),x)",
        "limit((x - sin(x))/x^3,x,0)",
        "limit((exp(x) - 1 - x - x^2/2)/x^3,x,0)",
        "limit((tan(x) - sin(x))/x^3,x,0)",
        "series(exp(sin(x)),x,0,6)",
        "series(ln(cos(x)),x,0,8)",
        "series(1/(1 + x + x^2),x,0,8)",
        "simplify(sin(3*x) - 3*sin(x) + 4*sin(x)^3)",
        "simplify((x^3 - 1)/(x - 1) - x^2 - x - 1)",
        "simplify(sqrt((x + 1)^2))",
        "solve(abs(abs(x - 2) - 3) = 1,x)",
        "solve((x^2 - 1)^2 - 4 = 0,x)",
        "simplify(log(-1))",
        "simplify(tan(pi/2))",
        "simplify(0^0)",
        "simplify(sqrt(-1)^2)",
        "determinant [[1,2,3],[0,0,1],[4,5,6]]"
    };
    const std::string expr = inputs[i];
    if (i < 14) {
        const size_t st = expr.find("integrate(") + 10;
        const size_t en = expr.rfind(",x)");
        const std::string integrand = expr.substr(st, en - st);
        json params = {{"kind", "wester_integral"}, {"integrand", integrand},
                       {"expression", expr}};
        return make_case(kCapWester, "adv.symbolic_stress", params, expr,
                         "independent elementary-antiderivative classification oracle",
                         0.0, 0.0);
    }
    if (i == 14) {
        json params = {{"kind", "numeric_limit"}, {"limit_kind", "x_minus_sin"},
                       {"b", 1}, {"expression", expr}};
        return make_case(kCapWester, "adv.cancellation", params, expr,
                         "independent Taylor-series limit oracle", 1e-9, 1e-6);
    }
    if (i == 15) {
        json params = {{"kind", "numeric_limit"}, {"limit_kind", "exp_taylor_3"},
                       {"expression", expr}};
        return make_case(kCapWester, "adv.numeric_limit", params, expr,
                         "independent Taylor-series limit oracle", 1e-9, 1e-6);
    }
    if (i == 16) {
        json params = {{"kind", "numeric_limit"}, {"limit_kind", "tan_minus_sin"},
                       {"a", 1}, {"b", 1}, {"expression", expr}};
        return make_case(kCapWester, "adv.cancellation", params, expr,
                         "independent Taylor-series limit oracle", 1e-9, 1e-6);
    }
    if (i < 20) {
        std::string f = "exp(sin(x))";
        int order = 6;
        if (i == 18) { f = "ln(cos(x))"; order = 8; }
        else if (i == 19) { f = "1/(1 + x + x^2)"; order = 8; }
        json params = {{"kind", "wester_taylor"}, {"function", f},
                       {"order", order}, {"expression", expr}};
        return make_case(kCapWester, "adv.symbolic_stress", params, expr,
                         "independent truncated power-series arithmetic oracle",
                         1e-9, 1e-8);
    }
    if (i == 20 || i == 21) {
        const std::string kind = (i == 20) ? "wester_simplify_trig"
                                           : "wester_simplify_rational";
        json params = {{"kind", kind}, {"expression", expr}};
        return make_case(kCapWester, "adv.symbolic_identity", params, expr,
                         "independent multi-point trig/rational identity residual oracle",
                         1e-7, 1e-7);
    }
    if (i == 22) {
        json params = {{"kind", "wester_abs_square"}, {"expression", expr}};
        return make_case(kCapWester, "adv.symbolic_identity", params, expr,
                         "independent multi-point absolute-square branch oracle",
                         1e-7, 1e-7);
    }
    if (i == 23) {
        json params = {{"kind", "wester_nested_abs_roots"}, {"center", 2},
                       {"offset", 3}, {"rhs", 1}, {"expression", expr}};
        return make_case(kCapWester, "adv.domain_trap", params, expr,
                         "independent nested absolute-value branch enumeration oracle",
                         1e-9, 1e-9);
    }
    if (i == 24) {
        json params = {{"kind", "wester_nested_quartic_roots"}, {"p", -1},
                       {"q", 4}, {"expression", expr}};
        return make_case(kCapWester, "adv.domain_trap", params, expr,
                         "independent quadratic-substitution root oracle",
                         1e-9, 1e-9);
    }
    if (i == 25) {
        json params = {{"kind", "wester_branch_log"}, {"expression", expr}};
        return make_case(kCapWester, "adv.domain_trap", params, expr,
                         "independent principal complex-log branch oracle",
                         0.0, 0.0);
    }
    if (i == 26) {
        json params = {{"kind", "tan_pole_reject"}, {"expression", expr}};
        return make_case(kCapWester, "adv.domain_trap", params, expr,
                         "independent trigonometric pole-detection oracle",
                         0.0, 0.0);
    }
    if (i == 27) {
        json params = {{"kind", "zero_pow_zero"}, {"expression", expr}};
        return make_case(kCapWester, "adv.domain_trap", params, expr,
                         "independent indeterminate-zero-power convention oracle",
                         0.0, 0.0);
    }
    if (i == 28) {
        json params = {{"kind", "wester_sqrt_neg_square"}, {"expression", expr}};
        return make_case(kCapWester, "adv.domain_trap", params, expr,
                         "independent principal-branch square-root oracle",
                         0.0, 0.0);
    }
    json params = {{"kind", "wester_det"},
                   {"matrix", json::array({json::array({1, 2, 3}),
                                           json::array({0, 0, 1}),
                                           json::array({4, 5, 6})})},
                   {"expression", expr}};
    return make_case(kCapWester, "adv.symbolic_stress", params, expr,
                     "independent elimination determinant oracle", 1e-9, 1e-9);
}


// 14) domain_singularity_traps (50)
CaseData build_domain_trap(int i) {
    struct TrapItem { const char* input; const char* kind; int n; };
    static const TrapItem traps[50] = {
        {"simplify(0^0)", "zero_pow_zero", 0},
        {"simplify((1-1)^0)", "one_pow_zero", 0},
        {"simplify(0^0 + 1)", "zero_pow_zero_plus_one", 0},
        {"simplify(log(-1))", "log_neg_one", 0},
        {"simplify(ln(-1))", "log_neg_one", 0},
        {"simplify(log(-2))", "log_neg_n", 2},
        {"simplify(log(-5))", "log_neg_n", 5},
        {"simplify(log(0))", "log_zero", 0},
        {"simplify(ln(0))", "log_zero", 0},
        {"simplify(0^5)", "zero_pow_n", 0},
        {"simplify((-1)^0)", "neg_one_pow_zero", 0},
        {"simplify(0^0 * 5)", "zero_pow_zero_times_five", 0},
        {"simplify(0/0)", "domain_division", 0},
        {"simplify(1/0)", "domain_division", 0},
        {"simplify(-1/0)", "domain_division", 0},
        {"simplify(1/(1-1))", "domain_division", 0},
        {"1/0", "domain_division", 0},
        {"0/0", "domain_division", 0},
        {"1/(2 - 2)", "domain_division", 0},
        {"2^100", "overflow_guard", 0},
        {"2^1000", "overflow_guard", 0},
        {"10^50", "overflow_guard", 0},
        {"10^100", "overflow_guard", 0},
        {"10^1000", "overflow_guard", 0},
        {"(10^9)^9", "overflow_guard", 0},
        {"1e999", "overflow_guard", 0},
        {"1e100", "overflow_guard", 0},
        {"9^999", "overflow_guard", 0},
        {"7^200", "overflow_guard", 0},
        {"1000^100", "overflow_guard", 0},
        {"3^500", "overflow_guard", 0},
        {"(-3)^500", "overflow_guard", 0},
        {"99^99", "overflow_guard", 0},
        {"(2^100) + 1", "overflow_guard", 0},
        {"tan(pi/2)", "tan_pole_reject", 0},
        {"tan(3*pi/2)", "tan_pole_reject", 0},
        {"tan(-pi/2)", "tan_pole_reject", 0},
        {"simplify(tan(pi/2))", "tan_pole_reject", 0},
        {"tan(pi/2) + 1", "tan_pole_reject", 0},
        {"1/tan(pi/2)", "tan_pole_reject", 0},
        {"NaN", "nan_value", 0},
        {"NaN + 1", "nan_value", 0},
        {"Inf", "inf_value", 0},
        {"-Inf", "neg_inf_value", 0},
        {"In" "finity", "inf_named_value", 0},
        {"Inf - Inf", "indeterminate_nan", 0},
        {"Inf*0", "indeterminate_nan", 0},
        {"0*Inf", "indeterminate_nan", 0},
        {"NaN*0", "indeterminate_nan", 0},
        {"simplify(0^0 - 1)", "zero_pow_zero_minus_one", 0}
    };
    const TrapItem& t = traps[i];
    const std::string kind = t.kind;
    json params = {{"kind", kind}, {"expression", t.input}};
    if (kind == "log_neg_n") params["n"] = t.n;
    const bool numeric_special =
        kind == "nan_value" || kind == "indeterminate_nan" ||
        kind == "inf_value" || kind == "inf_named_value" ||
        kind == "neg_inf_value";
    const std::string operation = (kind == "overflow_guard" || numeric_special)
                                      ? "adv.overflow_underflow"
                                      : "adv.domain_trap";
    return make_case(kCapDomainSingularity, operation, params, t.input,
                     "independent domain, branch, and special-value convention oracle",
                     1e-9, 1e-9);
}


// 15) near_singular_matrix_traps (20)
CaseData build_matrix_trap(int i) {
    if (i < 12) {
        const int k = i;
        long long n = 0, a = 0, b = 0, c = 0, d = 0;
        if (k % 3 == 0) {
            n = 50LL * (k / 3 + 1);
            a = n; b = n + 1; c = n + 1; d = n + 2;
        } else if (k % 3 == 1) {
            n = 40LL + 30LL * k;
            a = n; b = n + 1; c = n - 1; d = n;
        } else {
            n = 25LL * (k + 1);
            a = 2 * n; b = 2 * n + 1; c = 2 * n - 1; d = 2 * n;
        }
        const std::string ms = std::to_string(a) + "," + std::to_string(b) + "; " +
                               std::to_string(c) + "," + std::to_string(d);
        json A = json::array({json::array({a, b}), json::array({c, d})});
        json rhs = json::array({1.0, 1.5});
        json params = {{"kind", "near_singular_inverse"}, {"matrix", A},
                       {"rhs", rhs}, {"singular", false}};
        const std::string input = "inverse of near-singular matrix [" + ms + "]";
        return make_case(kCapNearSingular, "adv.ill_conditioned", params, input,
                         "independent direct inverse, condition-number, and residual oracle",
                         1e-12, 1e-12);
    }
    struct SingMat { const char* ms; const char* arr; };
    static const SingMat sing[8] = {
        {"1,2; 2,4", "[[1,2],[2,4]]"},
        {"3,6; 2,4", "[[3,6],[2,4]]"},
        {"1,2,3; 2,4,6; 1,0,1", "[[1,2,3],[2,4,6],[1,0,1]]"},
        {"0,0; 0,0", "[[0,0],[0,0]]"},
        {"2,4,6; 1,2,3; 0,0,1", "[[2,4,6],[1,2,3],[0,0,1]]"},
        {"1,1,1; 2,2,2; 3,3,3", "[[1,1,1],[2,2,2],[3,3,3]]"},
        {"5,10; -2,-4", "[[5,10],[-2,-4]]"},
        {"1,0,0; 0,1,0; 0,0,0", "[[1,0,0],[0,1,0],[0,0,0]]"}
    };
    const SingMat& s = sing[i - 12];
    json A = json::parse(s.arr);
    json params = {{"kind", "singular_inverse"}, {"matrix", A}, {"singular", true}};
    const std::string input = "inverse of singular matrix [" + std::string(s.ms) + "]";
    return make_case(kCapNearSingular, "adv.degenerate_geom", params, input,
                     "independent determinant-singularity oracle", 0.0, 0.0);
}

} // namespace adversarial_gen
