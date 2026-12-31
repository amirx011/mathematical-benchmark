// SPDX-License-Identifier: GPL-3.0-or-later
#include "test_metadata.hpp"

#include "metadata/generated_metadata.hpp"

#include <set>
#include <string>
#include <vector>

namespace harness {
namespace {

template <std::size_t N>
const TestMetadataEntry* lookup_in(const metadata::ChunkTable (&chunks)[N], int number) {
    if (number < 1) return nullptr;
    std::size_t idx = static_cast<std::size_t>(number - 1);
    for (const auto& chunk : chunks) {
        if (idx < chunk.count) return &chunk.entries[idx];
        idx -= chunk.count;
    }
    return nullptr;
}

} // namespace

const TestMetadataEntry* lookup_generated_metadata(const std::string& domain, int number) {
    if (domain == "algebra")
        return lookup_in(metadata::algebra_chunks, number);
    if (domain == "ode")
        return lookup_in(metadata::ode_chunks, number);
    if (domain == "geometry")
        return lookup_in(metadata::geometry_chunks, number);
    if (domain == "linear_algebra")
        return lookup_in(metadata::linear_algebra_chunks, number);
    if (domain == "calculus")
        return lookup_in(metadata::calculus_chunks, number);
    if (domain == "statistics")
        return lookup_in(metadata::statistics_chunks, number);
    if (domain == "multivariable_calculus")
        return lookup_in(metadata::multivariable_calculus_chunks, number);
    if (domain == "discrete")
        return lookup_in(metadata::discrete_chunks, number);
    if (domain == "complex_analysis")
        return lookup_in(metadata::complex_analysis_chunks, number);
    if (domain == "pde")
        return lookup_in(metadata::pde_chunks, number);
    if (domain == "numerical")
        return lookup_in(metadata::numerical_chunks, number);
    if (domain == "adversarial")
        return lookup_in(metadata::adversarial_chunks, number);
    return nullptr;
}

std::string classify_cost_class(const std::string& domain, const std::string& category,
                                const std::string& difficulty) {
    if (category.rfind("ALG.", 0) == 0 || category.rfind("ODE.", 0) == 0 ||
        category.rfind("GEO.", 0) == 0 || category.rfind("LA.", 0) == 0 ||
        category.rfind("CAL.", 0) == 0) {
        if (category.find("sparse") != std::string::npos)
            return "stress";
        if (category.find("higham") != std::string::npos ||
            category.find("nonlinear_stability") != std::string::npos ||
            category.find("bvp") != std::string::npos ||
            difficulty == "advanced" || difficulty == "edge")
            return "heavy";
        return difficulty == "easy" ? "micro" : "standard";
    }
    if (domain == "statistics") {
        if (category == "Statistics.Regression" || difficulty == "advanced")
            return "heavy";
        return "standard";
    }
    if (domain == "multivariable_calculus") {
        if (category == "MultivariableCalculus.MultipleIntegrals" ||
            category == "MultivariableCalculus.LagrangeMultipliers" ||
            category == "MultivariableCalculus.VectorCalculus" ||
            difficulty == "advanced")
            return "heavy";
        return "standard";
    }
    if (domain == "pde") {
        if (category == "PDE.HeatNumeric" || category == "PDE.WaveNumeric" ||
            category == "PDE.MethodOfLines" || category == "PDE.PoissonNumeric" ||
            category == "PDE.FourierSeries" || category == "PDE.Parseval" ||
            category == "PDE.Dalembert" || category == "PDE.Helmholtz" ||
            difficulty == "advanced" || difficulty == "edge")
            return "heavy";
        return "standard";
    }
    if (domain == "adversarial") {
        if (category == "ADV.SyntaxRejection.Malformed") return "micro";
        if (category == "ADV.SpecialFunctions.BesselSeries" ||
            category == "ADV.SpecialFunctions.OrthogonalSeries" ||
            category == "ADV.SpecialFunctions.CoverageGap" ||
            category == "ADV.SymbolicStress.NonElementary" ||
            category == "ADV.SymbolicStress.Wester" ||
            category == "ADV.LinearAlgebra.NearSingular")
            return "heavy";
        return "standard";
    }
    if (domain == "numerical") {
        if (category == "NUM.Optimization.LinearProgramming" ||
            category == "NUM.Optimization.KktQp" ||
            category == "NUM.Optimization.Convex2D" ||
            category == "NUM.Optimization.GradientNewton" ||
            category == "NUM.Conditioning.FloatingPoint" ||
            category == "NUM.Conditioning.Cancellation" ||
            category == "NUM.Conditioning.BackwardError" ||
            category == "NUM.LinearAlgebra.Solve" ||
            category == "NUM.LinearAlgebra.Inverse" ||
            category == "NUM.LinearAlgebra.LU" ||
            category == "NUM.LinearAlgebra.QR" ||
            category == "NUM.LinearAlgebra.Cholesky" ||
            category == "NUM.LinearAlgebra.Eigen" ||
            category == "NUM.LinearAlgebra.SVD" ||
            category == "NUM.LinearAlgebra.LeastSquares" ||
            difficulty == "advanced" || difficulty == "edge")
            return "heavy";
        return "standard";
    }
    if (domain == "complex_analysis") {
        if (category == "ComplexAnalysis.PolynomialRoots" ||
            category == "ComplexAnalysis.ResidueTheorem" ||
            category == "ComplexAnalysis.CauchyIntegralFormula" ||
            category == "ComplexAnalysis.AnalyticAndTopological" ||
            category == "ComplexAnalysis.ConformalMappings" ||
            difficulty == "advanced" || difficulty == "edge")
            return "heavy";
        return "standard";
    }
    if (domain == "discrete") {
        if (category == "Discrete.GraphColoring" ||
            category == "Discrete.GraphLaplacianSpanningTrees" ||
            category == "Discrete.PolynomialFactorizationModP" ||
            category == "Discrete.GraphFloyd" ||
            category == "Discrete.QuadraticResidues" ||
            category == "Discrete.FermatWilsonEuler" ||
            category == "Discrete.PellEquations" ||
            category == "Discrete.GraphShortestPath" ||
            difficulty == "advanced")
            return "heavy";
        return "standard";
    }
    (void)domain;
    static const std::set<std::string> stress = {
        "D6.5_mpfr_high_precision_det",
        "D6.6_mpfr_inverse_and_conditioning",
        "D5.3_conjugate_gradient_sparse",
        "NumericalLinearAlgebra.SparseIterative",
        "TensorAlgebra.HadamardKronecker",
        "MatrixEquations.SylvesterLyapunov",
        "ODEExt.PDESeparation",
        "ODEExt.HighDimensional",
        "ODEExt.OscillatorChain",
        "ODEExt.SturmLiouville"
    };
    if (stress.count(category)) return "stress";
    static const char* heavy_prefixes[] = {
        "D3.", "D4.", "D5.", "D6.", "D7.", "D8.",
        "ComplexLinearAlgebra.", "MatrixAnalysis.", "MatrixEquations.",
        "NumericalLinearAlgebra.", "TensorAlgebra.", "ODEExt.",
        "ComplexAnalysis.", "MultivariateSystems.", "MultivariateAlgebra.",
        "Optimization.", "BoostGeometry.", "DifferentialGeometry.", "Geometry3D."
    };
    for (const char* p : heavy_prefixes) {
        if (category.rfind(p, 0) == 0) return "heavy";
    }
    static const char* micro_prefixes[] = {
        "A1.1_", "A1.6_", "A3.1_", "A3.3_", "C1.1_", "C1.5_",
        "D1.5_", "B7.5_"
    };
    for (const char* p : micro_prefixes) {
        if (category.rfind(p, 0) == 0) return "micro";
    }
    if (difficulty == "easy") return "micro";
    return "standard";
}

std::vector<std::string> classify_tags(const std::string& domain, const std::string& category,
                                       const std::string& difficulty,
                                       const std::string& cost_class) {
    std::vector<std::string> tags;
    tags.push_back("domain:" + domain);
    tags.push_back("category:" + category);
    tags.push_back("difficulty:" + difficulty);
    tags.push_back("cost:" + cost_class);
    if (domain == "calculus") tags.push_back("calculus");
    else if (domain == "linear_algebra") tags.push_back("matrix");
    else if (domain == "ode") tags.push_back("ode");
    else if (domain == "geometry") tags.push_back("geometry");
    else if (domain == "statistics") tags.push_back("statistics");
    else if (domain == "multivariable_calculus") tags.push_back("multivariable_calculus");
    else if (domain == "discrete") tags.push_back("discrete");
    else if (domain == "complex_analysis") tags.push_back("complex_analysis");
    else if (domain == "pde") tags.push_back("pde");
    else if (domain == "numerical") tags.push_back("numerical");
    else if (domain == "adversarial") tags.push_back("adversarial");
    else tags.push_back("symbolic");
    if (cost_class == "heavy" || cost_class == "stress") tags.push_back("heavy-compute");
    if (category.find("sparse") != std::string::npos ||
        category.find("Sparse") != std::string::npos) tags.push_back("sparse");
    if (category.find("complex") != std::string::npos ||
        category.find("Complex") != std::string::npos ||
        category.find("Hermitian") != std::string::npos ||
        category.find("unitary") != std::string::npos) tags.push_back("complex");
    return tags;
}

} // namespace harness
