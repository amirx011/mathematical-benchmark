// SPDX-License-Identifier: GPL-3.0-or-later
// Unit tests: extended domain contracts, numerical/adversarial/corpus checks.
#include "unit_test_common.hpp"

void test_unit_extended() {
    using namespace answer_compare;
    const auto& manifest = neutral_manifest();

    // Domain-structured comparators (Phase 0).
    {
        std::string dist_ans = R"({"fields":{"statistic":1.960001,"p_value":0.0500001,"decision":"reject"}})";
        expect_eq("distribution_summary pass",
                  compare(R"({"statistic":1.96,"p_value":0.05,"decision":"reject"})",
                          dist_ans, "distribution_summary", 1e-4, 1e-4).match, true);
        expect_eq("distribution_summary wrong p-value",
                  compare(R"({"statistic":1.96,"p_value":0.01,"decision":"reject"})",
                          dist_ans, "distribution_summary", 1e-4, 1e-4).match, false);
        expect_eq("distribution_summary wrong decision",
                  compare(R"({"statistic":1.96,"p_value":0.05,"decision":"fail_to_reject"})",
                          dist_ans, "distribution_summary", 1e-4, 1e-4).match, false);
        expect_eq("distribution_summary malformed answer",
                  compare(R"({"statistic":1.96,"p_value":0.05})",
                          "{not valid json", "distribution_summary", 1e-4, 1e-4).match, false);

        std::string vec_ans = R"({"fields":{"gradient":[1.000001,-2.000001],"divergence":3.0,"curl":[0,0,0]}})";
        expect_eq("vector_calculus pass",
                  compare(R"({"gradient":[1,-2],"divergence":3,"curl":[0,0,0]})",
                          vec_ans, "vector_calculus", 1e-5, 1e-5).match, true);
        expect_eq("vector_calculus wrong curl",
                  compare(R"({"gradient":[1,-2],"curl":[1,0,0]})",
                          vec_ans, "vector_calculus", 1e-5, 1e-5).match, false);
        expect_eq("vector_calculus malformed shape",
                  compare(R"({"gradient":[1,-2]})",
                          R"({"fields":{"gradient":[1]}})",
                          "vector_calculus", 1e-5, 1e-5).match, false);

        std::string eig_ans = R"({"fields":{"eigenvalues":["3","2+i","2-i"]}})";
        expect_eq("eigen_spectrum pass unordered complex",
                  compare(R"({"eigenvalues":[[2,1],[2,-1],[3,0]]})",
                          eig_ans, "eigen_spectrum", 1e-8, 1e-8).match, true);
        expect_eq("eigen_spectrum wrong multiplicity",
                  compare(R"({"eigenvalues":[[2,1],[2,-1],[3,0],[3,0]]})",
                          eig_ans, "eigen_spectrum", 1e-8, 1e-8).match, false);
        expect_eq("eigen_spectrum wrong imaginary sign",
                  compare(R"({"eigenvalues":[[2,-1],[2,1],[4,0]]})",
                          eig_ans, "eigen_spectrum", 1e-8, 1e-8).match, false);

        expect_eq("special_function scalar pass",
                  compare("0.7651976866", answer("0.7651976866"),
                          "special_function", 1e-9, 1e-9).match, true);
        expect_eq("special_function scalar wrong",
                  compare("0.7651976866", answer("0.7651976867"),
                          "special_function", 1e-12, 1e-12).match, false);
        expect_eq("special_function structured pass",
                  compare(R"({"value":0.7651976866,"series":[1,0,-0.25]})",
                          R"({"fields":{"value":0.7651976866,"series":[1,0,-0.25]}})",
                          "special_function", 1e-8, 1e-8).match, true);
        expect_eq("special_function malformed missing value",
                  compare(R"({"value":0.7651976866})",
                          R"({"fields":{"other":0.7651976866}})",
                          "special_function", 1e-8, 1e-8).match, false);

        expect_eq("contour_series structured pass",
                  compare(R"({"residue":0.5,"poles":{"__set__":[-2,-1]},"coefficients":[1,-2]})",
                          R"({"fields":{"residue":0.5,"poles":[-1,-2],"coefficients":[1,-2]}})",
                          "contour_series", 1e-8, 1e-8).match, true);
        expect_eq("contour_series wrong residue",
                  compare(R"({"residue":1.5})",
                          R"({"fields":{"residue":0.5}})",
                          "contour_series", 1e-8, 1e-8).match, false);
        expect_eq("contour_series wrong coefficient order",
                  compare(R"({"coefficients":[1,-2]})",
                          R"({"fields":{"coefficients":[-2,1]}})",
                          "contour_series", 1e-8, 1e-8).match, false);

        std::string tensor_ans = answer("[[[1,2],[3,4]],[[5,6],[7,8]]]");
        expect_eq("tensor_tol rank-3 pass",
                  compare("[[[1,2],[3,4]],[[5,6],[7,8]]]", tensor_ans,
                          "tensor_tol", 1e-9, 1e-9).match, true);
        expect_eq("tensor_tol element wrong",
                  compare("[[[1,2],[3,4]],[[5,6],[7,9]]]", tensor_ans,
                          "tensor_tol", 1e-9, 1e-9).match, false);
        expect_eq("tensor_tol shape mismatch",
                  compare("[[[1,2],[3,4]],[[5,6]]]", tensor_ans,
                          "tensor_tol", 1e-9, 1e-9).match, false);
        expect_eq("tensor_tol rollout 1D tensor",
                  compare("[1,2,3]", answer("[1,2,3.0000001]"),
                          "tensor_tol", 1e-6, 1e-6).match, true);
        expect_eq("tensor_tol malformed JSON answer",
                  compare("[1,2,3]", answer("not a tensor"),
                          "tensor_tol", 1e-6, 1e-6).match, false);
    }

    // PDE structured contracts and local oracle validation (Phase 1.5).
    expect_eq("manifest PDE classification supported",
              manifest.resolve("PDE.Classify", 0).supported(), true);
    expect_eq("manifest PDE Fourier series supported",
              manifest.resolve("PDE.FourierSeries", 0).supported(), true);
    expect_eq("PDE classification fields pass",
              compare(R"({"classification":"hyperbolic","discriminant":16})",
                      R"({"fields":{"classification":"hyperbolic","discriminant":16.0000001,"extra":1}})",
                      "fields", 1e-6, 1e-6).match, true);
    expect_eq("PDE classification wrong label rejected",
              compare(R"({"classification":"hyperbolic","discriminant":16})",
                      R"({"fields":{"classification":"elliptic","discriminant":16}})",
                      "fields", 1e-6, 1e-6).match, false);
    expect_eq("PDE Fourier-series vectors pass",
              compare(R"({"constant_term":0,"cos_coefficients":[0,0],"sin_coefficients":[0.6366197724,-0.3183098862],"value":0.6366197724})",
                      R"({"fields":{"constant_term":0.0000001,"cos_coefficients":[0,0],"sin_coefficients":[0.6366198,-0.3183099],"value":0.6366198}})",
                      "fields", 1e-5, 1e-5).match, true);
    expect_eq("PDE Fourier-series coefficient order rejected",
              compare(R"({"sin_coefficients":[0.6366197724,-0.3183098862]})",
                      R"({"fields":{"sin_coefficients":[-0.3183098862,0.6366197724]}})",
                      "fields", 1e-5, 1e-5).match, false);
    {
        using pde::validate_pde_oracle;
        auto pass_ok = [&](const std::string& op, const nlohmann::json& params,
                           const std::string& expected) {
            try {
                return !validate_pde_oracle(op, params, expected).empty();
            } catch (...) {
                return false;
            }
        };
        auto rejects = [&](const std::string& op, const nlohmann::json& params,
                           const std::string& expected) {
            try {
                (void)validate_pde_oracle(op, params, expected);
                return false;
            } catch (const harness::ValidationError&) {
                return true;
            } catch (...) {
                return false;
            }
        };
        expect_eq("PDE oracle classification pass",
                  pass_ok("pde.classify",
                          {{"case", "constant"}, {"A", 1}, {"B", 0}, {"C", -4}},
                          R"({"classification":"hyperbolic","discriminant":16})"), true);
        expect_eq("PDE oracle classification wrong rejected",
                  rejects("pde.classify",
                          {{"case", "constant"}, {"A", 1}, {"B", 0}, {"C", -4}},
                          R"({"classification":"elliptic","discriminant":16})"), true);
        expect_eq("PDE oracle Laplace transform pass",
                  pass_ok("pde.laplace_transform",
                          {{"case", "transform"}, {"mode", 0}, {"a", 2}, {"s", 3},
                           {"f", "exp(-2*t)"}},
                          R"({"value":0.2})"), true);
        expect_eq("PDE oracle Laplace transform wrong rejected",
                  rejects("pde.laplace_transform",
                          {{"case", "transform"}, {"mode", 0}, {"a", 2}, {"s", 3},
                           {"f", "exp(-2*t)"}},
                          R"({"value":0.3})"), true);
        expect_eq("PDE oracle Fourier series pass",
                  pass_ok("pde.fourier_series",
                          {{"f", "x"}, {"L", 1}, {"n", 2}, {"x", 0.5}},
                          R"({"constant_term":0,"cos_coefficients":[0,0],"sin_coefficients":[0.6366197724,-0.3183098862],"value":0.6366197724})"), true);
        expect_eq("PDE oracle Fourier series wrong rejected",
                  rejects("pde.fourier_series",
                          {{"f", "x"}, {"L", 1}, {"n", 2}, {"x", 0.5}},
                          R"({"constant_term":0,"cos_coefficients":[0,0],"sin_coefficients":[0.6366197724,0.3183098862],"value":0.6366197724})"), true);
        expect_eq("PDE oracle malformed expected rejected",
                  rejects("pde.classify",
                          {{"case", "constant"}, {"A", 1}, {"B", 0}, {"C", -4}},
                          "{not json"), true);
    }

    // Numerical structured contracts and local oracle validation (Phase 1.6).
    {
        const char* numerical_caps[] = {
            "NUM.RootFinding.Bisection", "NUM.RootFinding.Newton",
            "NUM.RootFinding.Secant", "NUM.RootFinding.Brent",
            "NUM.RootFinding.MultiRoot", "NUM.Interpolation.Lagrange",
            "NUM.Interpolation.DividedDifferences", "NUM.Interpolation.Chebyshev",
            "NUM.Interpolation.Runge", "NUM.Interpolation.Spline",
            "NUM.Differentiation.Forward", "NUM.Differentiation.Central",
            "NUM.Differentiation.Richardson", "NUM.Quadrature.GaussLegendre",
            "NUM.Quadrature.GaussKronrod", "NUM.Quadrature.Romberg",
            "NUM.Quadrature.AdaptiveSimpson", "NUM.Optimization.LinearProgramming",
            "NUM.Optimization.KktQp", "NUM.Optimization.Convex2D",
            "NUM.Optimization.GradientNewton", "NUM.Conditioning.FloatingPoint",
            "NUM.Conditioning.Cancellation", "NUM.Conditioning.BackwardError",
            "NUM.LinearAlgebra.Solve", "NUM.LinearAlgebra.Inverse",
            "NUM.LinearAlgebra.LU", "NUM.LinearAlgebra.QR",
            "NUM.LinearAlgebra.Cholesky", "NUM.LinearAlgebra.Eigen",
            "NUM.LinearAlgebra.SVD", "NUM.LinearAlgebra.LeastSquares"};
        bool all_numerical_supported = true;
        for (const char* cap : numerical_caps) {
            if (!neutral_manifest().resolve(cap, 0).supported())
                all_numerical_supported = false;
        }
        expect_eq("manifest numerical capabilities supported",
                  all_numerical_supported, true);
        expect_eq("manifest unknown numerical capability unsupported",
                  neutral_manifest().resolve("NUM.Unsupported.Probe", 0).supported(),
                  false);

        expect_eq("numerical root residual fields pass",
                  compare(R"({"root":1.4142135624,"residual":0})",
                          R"({"fields":{"root":1.4142136,"residual":0.0000001,"extra":1}})",
                          "fields", 1e-6, 1e-6).match, true);
        expect_eq("numerical root wrong value rejected",
                  compare(R"({"root":1.4142135624})",
                          R"({"fields":{"root":1.5}})",
                          "fields", 1e-6, 1e-6).match, false);
        expect_eq("numerical coefficient order rejected",
                  compare(R"({"coefficients":[0,1,1]})",
                          R"({"fields":{"coefficients":[1,0,1]}})",
                          "fields", 1e-6, 1e-6).match, false);
        expect_eq("numerical root set unordered pass",
                  compare(R"({"root_set":{"__set__":[1,2,3]}})",
                          R"({"fields":{"root_set":{"__set__":[3,1,2]}}})",
                          "fields", 1e-6, 1e-6).match, true);
        expect_eq("numerical matrix factor shape mismatch rejected",
                  compare(R"({"L":[[1,0],[0.5,1]]})",
                          R"({"fields":{"L":[[1,0,0],[0.5,1,0]]}})",
                          "fields", 1e-6, 1e-6).match, false);

        using numerical::validate_numerical_oracle;
        auto pass_ok = [&](const std::string& op, const nlohmann::json& params,
                           const std::string& expected) {
            try {
                return !validate_numerical_oracle(op, params, expected).empty();
            } catch (...) {
                return false;
            }
        };
        auto rejects = [&](const std::string& op, const nlohmann::json& params,
                           const std::string& expected) {
            try {
                (void)validate_numerical_oracle(op, params, expected);
                return false;
            } catch (const harness::ValidationError&) {
                return true;
            } catch (...) {
                return false;
            }
        };
        expect_eq("numerical oracle bisection pass",
                  pass_ok("num.root_finding",
                          {{"method", "bisection"}, {"f", "x^2 - 2"}, {"a", 1},
                           {"b", 2}, {"tol", 1e-10}, {"max_iter", 200}},
                          R"({"root":1.4142135624,"residual":0})"), true);
        expect_eq("numerical oracle bisection wrong rejected",
                  rejects("num.root_finding",
                          {{"method", "bisection"}, {"f", "x^2 - 2"}, {"a", 1},
                           {"b", 2}, {"tol", 1e-10}, {"max_iter", 200}},
                          R"({"root":1.5,"residual":0})"), true);
        expect_eq("numerical oracle multiroot set pass",
                  pass_ok("num.root_finding",
                          {{"method", "multiroot"}, {"f", "(x-1)*(x-2)*(x-3)"},
                           {"a", 0}, {"b", 4}, {"tol", 1e-10}},
                          R"({"root_set":{"__set__":[3,1,2]}})"), true);
        expect_eq("numerical oracle divided differences pass",
                  pass_ok("num.interpolation",
                          {{"method", "divided_differences"}, {"nodes", {0, 1, 2}},
                           {"values", {0, 1, 4}}, {"x", 3}},
                          R"({"coefficients":[0,1,1],"value":9})"), true);
        expect_eq("numerical oracle spline pass",
                  pass_ok("num.interpolation",
                          {{"method", "spline"}, {"nodes", {0, 1, 2, 3}},
                           {"values", {0, 1, 2, 3}}, {"x", 0.5}},
                          R"({"value":0.5,"derivative":1})"), true);
        expect_eq("numerical oracle central derivative pass",
                  pass_ok("num.differentiation",
                          {{"method", "central"}, {"f", "x^2"}, {"df", "2*x"},
                           {"x", 1.5}, {"h", 1e-5}},
                          R"({"derivative":3,"error":0})"), true);
        expect_eq("numerical oracle Gauss-Legendre pass",
                  pass_ok("num.quadrature",
                          {{"method", "gauss_legendre"}, {"f", "x^2"},
                           {"points", 3}, {"degree", 2}, {"a", 0}, {"b", 1}},
                          R"({"integral":0.3333333333,"error":0})"), true);
        expect_eq("numerical oracle convex quadratic pass",
                  pass_ok("num.optimization",
                          {{"method", "convex_quadratic"},
                           {"f", "x^2 + y^2 - 2*x - 4*y"}, {"A", 1}, {"B", 0},
                           {"C", 1}, {"D", -2}, {"E", -4}, {"F", 0}},
                          R"({"primal":[1,2],"objective":-5})"), true);
        expect_eq("numerical oracle condition number pass",
                  pass_ok("num.conditioning",
                          {{"method", "condition_number"}, {"f", "log(x + 1)"},
                           {"coef", 1}, {"x", 1}},
                          R"({"condition_number":0.7213475204})"), true);
        expect_eq("numerical oracle cancellation pass",
                  pass_ok("num.conditioning",
                          {{"method", "cancellation"}, {"f", "sqrt(4 + x) - 2"},
                           {"coef", 2}, {"x", 1e-4},
                           {"perturbation_exponent", 4}},
                          R"({"value":0.00002499984375})"), true);
        expect_eq("numerical oracle backward error pass",
                  pass_ok("num.conditioning",
                          {{"method", "backward_error"},
                           {"f", "tridiagonal matrix"},
                           {"matrix_family", "tridiagonal"}, {"n", 2},
                           {"diagonal", 5}, {"off_diagonal", -1},
                           {"rhs", {1, 1}}},
                          R"({"residual":0,"backward_error":0})"), true);
        expect_eq("numerical oracle LU pass",
                  pass_ok("num.linear_algebra",
                          {{"method", "lu"}, {"matrix", {{4, 1}, {2, 3}}},
                           {"n", 2}},
                          R"({"P":[[1,0],[0,1]],"L":[[1,0],[0.5,1]],"U":[[4,1],[0,2.5]]})"),
                  true);
        expect_eq("numerical oracle LU wrong factor rejected",
                  rejects("num.linear_algebra",
                          {{"method", "lu"}, {"matrix", {{4, 1}, {2, 3}}},
                           {"n", 2}},
                          R"({"P":[[1,0],[0,1]],"L":[[1,0],[0.4,1]],"U":[[4,1],[0,2.5]]})"),
                  true);
        expect_eq("numerical oracle malformed expected rejected",
                  rejects("num.root_finding",
                          {{"method", "bisection"}, {"f", "x^2 - 2"}, {"a", 1},
                           {"b", 2}, {"tol", 1e-10}, {"max_iter", 200}},
                          "{not json"), true);
    }

    // Adversarial structured contracts and local oracle validation (Phase 1.7).
    {
        const char* adversarial_caps[] = {
            "ADV.SpecialFunctions.Legendre", "ADV.SpecialFunctions.Bessel",
            "ADV.SpecialFunctions.BesselSeries", "ADV.SpecialFunctions.OrthogonalSeries",
            "ADV.SpecialFunctions.ErfNumeric", "ADV.SpecialFunctions.GaussianIntegral",
            "ADV.SpecialFunctions.CoverageGap", "ADV.DomainTraps.QuadraticRoots",
            "ADV.DomainTraps.ComplexRoots", "ADV.SyntaxRejection.Malformed",
            "ADV.SymbolicIdentity.Algebraic", "ADV.NumericLimits.Delicate",
            "ADV.SymbolicStress.NonElementary", "ADV.SymbolicStress.Wester",
            "ADV.DomainTraps.Singularity", "ADV.LinearAlgebra.NearSingular"};
        bool all_adversarial_supported = true;
        for (const char* cap : adversarial_caps) {
            if (!neutral_manifest().resolve(cap, 0).supported())
                all_adversarial_supported = false;
        }
        expect_eq("manifest adversarial capabilities supported",
                  all_adversarial_supported, true);
        expect_eq("manifest unknown adversarial capability unsupported",
                  neutral_manifest().resolve("ADV.Unsupported.Probe", 0).supported(),
                  false);

        expect_eq("adversarial root set unordered pass",
                  compare(R"({"root_set":{"__set__":[2,-2]}})",
                          R"({"fields":{"root_set":{"__set__":[-2,2]}}})",
                          "fields", 1e-9, 1e-9).match, true);
        expect_eq("adversarial root set wrong rejected",
                  compare(R"({"root_set":{"__set__":[2,-2]}})",
                          R"({"fields":{"root_set":{"__set__":[2,0]}}})",
                          "fields", 1e-9, 1e-9).match, false);
        expect_eq("adversarial complex root set unordered pass",
                  compare(R"({"root_set":{"__set__":[[0,2],[0,-2]]}})",
                          R"({"fields":{"root_set":{"__set__":[[0,-2],[0,2]]}}})",
                          "fields", 1e-9, 1e-9).match, true);
        expect_eq("adversarial coefficient order rejected",
                  compare(R"({"coefficients":[-2,0,4]})",
                          R"({"fields":{"coefficients":[4,0,-2]}})",
                          "fields", 1e-9, 1e-9).match, false);
        expect_eq("adversarial rejection fields pass",
                  compare(R"({"rejected":true,"classification":"malformed_syntax"})",
                          R"({"fields":{"rejected":true,"classification":"malformed_syntax","extra":1}})",
                          "fields", 0.0, 0.0).match, true);
        expect_eq("adversarial rejection wrong classification rejected",
                  compare(R"({"rejected":true,"classification":"malformed_syntax"})",
                          R"({"fields":{"rejected":true,"classification":"overflow_guard"}})",
                          "fields", 0.0, 0.0).match, false);
        expect_eq("adversarial matrix fields shape mismatch rejected",
                  compare(R"({"inverse_matrix":[[1,0],[0,1]],"condition_number":1})",
                          R"({"fields":{"inverse_matrix":[[1,0,0],[0,1,0]],"condition_number":1}})",
                          "fields", 1e-9, 1e-9).match, false);

        using adversarial::expected_fields;
        using adversarial::validate_adversarial_oracle;
        auto pass_ok = [&](const std::string& op, const nlohmann::json& params) {
            try {
                const std::string expected = expected_fields(op, params).dump();
                return !validate_adversarial_oracle(op, params, expected).empty();
            } catch (...) {
                return false;
            }
        };
        auto rejects = [&](const std::string& op, const nlohmann::json& params,
                           const std::string& expected) {
            try {
                (void)validate_adversarial_oracle(op, params, expected);
                return false;
            } catch (const harness::ValidationError&) {
                return true;
            } catch (...) {
                return false;
            }
        };
        const nlohmann::json legendre = {{"kind", "legendre"}, {"n", 1}, {"x", 0.5}};
        expect_eq("adversarial oracle Legendre pass",
                  pass_ok("adv.special_function_gap", legendre), true);
        expect_eq("adversarial oracle Legendre wrong rejected",
                  rejects("adv.special_function_gap", legendre, R"({"value":0.6})"), true);
        const nlohmann::json bessel = {{"kind", "bessel"}, {"nu", 0}, {"x", 1.0}};
        expect_eq("adversarial oracle Bessel pass",
                  pass_ok("adv.special_function_gap", bessel), true);
        const nlohmann::json bessel_series = {{"kind", "bessel_series"}, {"f", "1"},
                                              {"nu", 0}, {"L", 1.0}, {"x0", 0.25},
                                              {"N", 3}};
        expect_eq("adversarial oracle Bessel series pass",
                  pass_ok("adv.special_function_gap", bessel_series), true);
        const nlohmann::json orthogonal = {
            {"kind", "orthogonal_series"}, {"f", "x"}, {"family", "legendre"},
            {"a", -1.0}, {"b", 1.0}, {"x0", 0.5}, {"N", 3}};
        expect_eq("adversarial oracle orthogonal series pass",
                  pass_ok("adv.symbolic_stress", orthogonal), true);
        const nlohmann::json erf = {{"kind", "erf_numeric"}, {"function", "erf"},
                                    {"x", 1.0}, {"expression", "erf(1)"}};
        expect_eq("adversarial oracle erf pass",
                  pass_ok("adv.special_function_gap", erf), true);
        expect_eq("adversarial oracle erf known value",
                  std::fabs(expected_fields("adv.special_function_gap", erf)["value"]
                                .get<double>() -
                            0.8427007929497149) < 1e-12, true);
        const nlohmann::json erfc = {{"kind", "erf_numeric"}, {"function", "erfc"},
                                     {"x", 1.0}, {"expression", "erfc(1)"}};
        expect_eq("adversarial oracle erfc pass",
                  pass_ok("adv.special_function_gap", erfc), true);
        const nlohmann::json gaussian = {
            {"kind", "gaussian_integral"}, {"a", 1}, {"b", 1.0},
            {"expression", "integrate(exp(-1*x^2),x,0,1)"}};
        expect_eq("adversarial oracle Gaussian integral pass",
                  pass_ok("adv.special_function_gap", gaussian), true);
        const nlohmann::json gamma = {
            {"kind", "special_gap"}, {"family", "gamma"},
            {"parameters", nlohmann::json::array({5.0})}, {"expression", "Gamma(5)"}};
        expect_eq("adversarial oracle gamma coverage pass",
                  pass_ok("adv.special_function_gap", gamma), true);
        const nlohmann::json hermite = {
            {"kind", "special_gap"}, {"family", "hermite"}, {"n", 2},
            {"x", "x"}, {"expression", "HermiteH(2, x)"}};
        expect_eq("adversarial oracle Hermite coverage pass",
                  pass_ok("adv.special_function_gap", hermite), true);
        const nlohmann::json quadratic = {
            {"kind", "quadratic_roots"}, {"m", 2}, {"expression", "solve(x^2 - 4=0,x)"}};
        expect_eq("adversarial oracle quadratic roots pass",
                  pass_ok("adv.domain_trap", quadratic), true);
        const nlohmann::json complex_roots = {
            {"kind", "complex_roots"}, {"m", 2}, {"expression", "solve(x^2 + 4=0,x)"}};
        expect_eq("adversarial oracle complex roots pass",
                  pass_ok("adv.domain_trap", complex_roots), true);
        const nlohmann::json malformed = {
            {"kind", "syntax_probe"}, {"expression", "sin(1*x"},
            {"expected_rejection", true}};
        expect_eq("adversarial oracle syntax rejection pass",
                  pass_ok("adv.syntax_rejection", malformed), true);
        const nlohmann::json identity = {
            {"kind", "symbolic_identity"}, {"family", 0}, {"parameter", 1},
            {"expression", "simplify(sin(1*x)^2 + cos(1*x)^2)"}};
        expect_eq("adversarial oracle symbolic identity pass",
                  pass_ok("adv.symbolic_identity", identity), true);
        const nlohmann::json limit = {
            {"kind", "numeric_limit"}, {"limit_kind", "sin_ratio"}, {"a", 1},
            {"b", 2}, {"expression", "limit(sin(1*x)/(2*x),x,0)"}};
        expect_eq("adversarial oracle limit pass",
                  pass_ok("adv.numeric_limit", limit), true);
        const nlohmann::json nonelem_erf = {
            {"kind", "non_elementary_integral"}, {"integrand", "erf(x)"},
            {"expression", "integrate(erf(x),x)"}};
        expect_eq("adversarial oracle erf antiderivative elementary",
                  pass_ok("adv.symbolic_stress", nonelem_erf), true);
        const nlohmann::json nonelem_sinc = {
            {"kind", "non_elementary_integral"}, {"integrand", "sin(x)/x"},
            {"expression", "integrate(sin(x)/x,x)"}};
        expect_eq("adversarial oracle sinc antiderivative non-elementary",
                  pass_ok("adv.symbolic_stress", nonelem_sinc), true);
        const nlohmann::json wester_taylor = {
            {"kind", "wester_taylor"}, {"function", "exp(sin(x))"}, {"order", 6},
            {"expression", "series(exp(sin(x)),x,0,6)"}};
        expect_eq("adversarial oracle Wester Taylor pass",
                  pass_ok("adv.symbolic_stress", wester_taylor), true);
        const nlohmann::json wester_det = {
            {"kind", "wester_det"},
            {"matrix", {{1, 2, 3}, {0, 0, 1}, {4, 5, 6}}},
            {"expression", "determinant [[1,2,3],[0,0,1],[4,5,6]]"}};
        expect_eq("adversarial oracle Wester determinant pass",
                  pass_ok("adv.symbolic_stress", wester_det), true);
        const nlohmann::json domain_zero = {
            {"kind", "zero_pow_zero"}, {"expression", "simplify(0^0)"}};
        expect_eq("adversarial oracle zero-power domain trap pass",
                  pass_ok("adv.domain_trap", domain_zero), true);
        const nlohmann::json overflow = {
            {"kind", "overflow_guard"}, {"expression", "2^100"}};
        expect_eq("adversarial oracle overflow guard pass",
                  pass_ok("adv.overflow_underflow", overflow), true);
        const nlohmann::json near_singular = {
            {"kind", "near_singular_inverse"}, {"matrix", {{50, 51}, {51, 52}}},
            {"rhs", {1.0, 1.5}}, {"singular", false}};
        expect_eq("adversarial oracle near-singular inverse pass",
                  pass_ok("adv.ill_conditioned", near_singular), true);
        const nlohmann::json singular = {
            {"kind", "singular_inverse"}, {"matrix", {{1, 2}, {2, 4}}},
            {"singular", true}};
        expect_eq("adversarial oracle singular matrix pass",
                  pass_ok("adv.degenerate_geom", singular), true);
        expect_eq("adversarial oracle malformed expected rejected",
                  rejects("adv.special_function_gap", legendre, "{not json"), true);
        expect_eq("adversarial oracle non-adv operation rejected",
                  rejects("num.root_finding", legendre, R"({"value":0.5})"), true);
    }

    // Corpus loader and schema validation (Phase 2).
    {
        const corpus::Catalog catalog = corpus::load_catalog();
        expect_eq("corpus catalog loads operations",
                  catalog.operations.count("calc.evaluate") == 1, true);
        expect_eq("corpus catalog loads comparators",
                  catalog.comparators.count("fields") == 1, true);

        const corpus::LoadResult loaded =
            corpus::load_directory(corpus::find_repo_path("datasets/corpus"), catalog);
        expect_eq("corpus directory validates without issues", loaded.ok(), true);
        if (!loaded.ok()) {
            for (const auto& issue : loaded.issues)
                std::cerr << "corpus issue: " << issue.text() << "\n";
        }
        expect_eq("corpus record count is 184", loaded.records.size() == 184, true);
        std::set<std::string> ids;
        std::set<std::string> source_ids;
        bool supported_flags_valid = true;
        bool problem_shapes_valid = true;
        for (const auto& r : loaded.records) {
            ids.insert(r.id);
            source_ids.insert(r.source_id);
            if (!r.oracle_spec.contains("supported") ||
                !r.oracle_spec["supported"].is_boolean())
                supported_flags_valid = false;
            if (!r.problem_spec.contains("test_id") ||
                !r.problem_spec.contains("capability_id") ||
                !r.problem_spec.contains("operation") ||
                !r.problem_spec.contains("params") ||
                !r.problem_spec["params"].is_object())
                problem_shapes_valid = false;
        }
        expect_eq("corpus ids are unique", ids.size() == loaded.records.size(), true);
        expect_eq("corpus source ids are unique", source_ids.size() == loaded.records.size(), true);
        expect_eq("corpus supported flags are boolean", supported_flags_valid, true);
        expect_eq("corpus problem_spec shapes are canonical", problem_shapes_valid, true);

        const nlohmann::json base = loaded.records.front().raw;
        expect_eq("corpus sample record validates",
                  corpus::validate_record_json(base, catalog).empty(), true);

        auto count_issues = [&](const nlohmann::json& j) {
            return corpus::validate_record_json(j, catalog).size();
        };
        {
            nlohmann::json j = base;
            j.erase("source_url");
            expect_eq("corpus rejects missing provenance", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["domain"] = "UNKNOWN";
            expect_eq("corpus rejects unknown domain", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["difficulty"] = "hard";
            expect_eq("corpus rejects bad difficulty", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["schema_license"] = "Apache-2.0";
            expect_eq("corpus rejects non-GPL schema license", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["problem_spec"]["operation"] = "calc.not_a_real_operation";
            expect_eq("corpus rejects unknown operation", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["problem_spec"]["comparator"] = "fields";
            expect_eq("corpus rejects wrong problem_spec shape", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["oracle_spec"]["comparator"] = "not_a_comparator";
            expect_eq("corpus rejects unknown comparator", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["oracle_spec"]["supported"] = "yes";
            expect_eq("corpus rejects non-boolean supported flag", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["oracle_spec"]["supported"] = false;
            j["oracle_spec"].erase("unsupported_reason");
            expect_eq("corpus rejects unsupported without reason", count_issues(j) > 0, true);
            j["oracle_spec"]["unsupported_reason"] = "explicit unsupported";
            expect_eq("corpus accepts explicit unsupported record", count_issues(j) == 0, true);
        }
        {
            nlohmann::json j = base;
            j["oracle_spec"]["abs_tol"] = -1.0;
            expect_eq("corpus rejects negative tolerance", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["oracle_spec"]["expected_json"] = nullptr;
            expect_eq("corpus rejects null expected_json", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["problem_spec"]["test_id"] = "WRONG-TEST-ID";
            expect_eq("corpus rejects non-canonical test_id", count_issues(j) > 0, true);
        }
        {
            nlohmann::json j = base;
            j["oracle_spec"]["unexpected_field"] = 1;
            expect_eq("corpus rejects non-canonical oracle shape", count_issues(j) > 0, true);
        }
    }
}
