// SPDX-License-Identifier: GPL-3.0-or-later
// Shared generator helpers and builder declarations for the complex_analysis_suite suite.
#pragma once

// Complex analysis suite (CMP-0001..2000): canonical ProblemSpec/OracleSpec
// contracts for complex arithmetic/division, powers and De Moivre, modulus and
// argument, roots of unity and polynomial roots, branch cuts and analytic
// continuation, complex transcendental values, Möbius transformations,
// conformal maps, Cauchy-Riemann/harmonic conjugates, Cauchy integrals,
// residues, Laurent series, argument principle, and winding numbers.
// Independent reference values come from local C++ complex arithmetic, a
// small complex/real expression parser with automatic differentiation,
// closed-form coefficient/residue tables, polynomial root iteration, and
// contour quadrature; no external math engine is used as an oracle.
#include "complex_analysis_deps.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace complex_gen {


using cpx::cd;

using cpx::json;

using harness::ValidationError;


inline constexpr double kPi = cpx::kPi;


inline constexpr const char* kCapArithmetic = "ComplexAnalysis.Arithmetic";

inline constexpr const char* kCapDivision = "ComplexAnalysis.Division";

inline constexpr const char* kCapPowers = "ComplexAnalysis.Powers";

inline constexpr const char* kCapModulusArgument = "ComplexAnalysis.ModulusArgument";

inline constexpr const char* kCapDeMoivre = "ComplexAnalysis.DeMoivre";

inline constexpr const char* kCapRootsOfUnity = "ComplexAnalysis.RootsOfUnity";

inline constexpr const char* kCapBranchCuts = "ComplexAnalysis.BranchCuts";

inline constexpr const char* kCapTranscendental = "ComplexAnalysis.TranscendentalFunctions";

inline constexpr const char* kCapMobius = "ComplexAnalysis.MobiusTransformations";

inline constexpr const char* kCapConformal = "ComplexAnalysis.ConformalMappings";

inline constexpr const char* kCapCauchyRiemann = "ComplexAnalysis.CauchyRiemann";

inline constexpr const char* kCapHarmonic = "ComplexAnalysis.HarmonicConjugates";

inline constexpr const char* kCapTranscendentalTopics = "ComplexAnalysis.TranscendentalTopics";

inline constexpr const char* kCapCauchyIntegral = "ComplexAnalysis.CauchyIntegralFormula";

inline constexpr const char* kCapResidue = "ComplexAnalysis.ResidueTheorem";

inline constexpr const char* kCapPolynomialRoots = "ComplexAnalysis.PolynomialRoots";

inline constexpr const char* kCapAnalyticTopological = "ComplexAnalysis.AnalyticAndTopological";


struct CaseData {
    std::string capability;
    std::string operation;
    json params;
    json expected;
    std::string input;
    std::string validation_method;
};


inline void emit(const CaseData& c) {
    cpx::emit_complex_case(c.capability, c.operation, c.params, c.expected,
                           c.input, c.validation_method, 1e-6, 1e-6);
}


inline std::string fmt_num(double v, int prec = 6) {
    return cpx::num_text(v, prec);
}

CaseData build_arithmetic(int local);

CaseData build_division(int local);

CaseData build_powers(int local);

CaseData build_modulus_arg(int local);

CaseData build_de_moivre(int local);

CaseData build_roots_of_unity(int local);

CaseData build_branch_cuts(int local);

CaseData build_transcendental(int local);

CaseData build_mobius(int local);

CaseData build_conformal(int local);

CaseData build_cauchy_riemann(int local);

CaseData build_harmonic(int local);

CaseData build_transcendental_topic(int local);

CaseData build_cauchy_integral(int local);

CaseData build_residue(int local);

CaseData build_complex_roots(int local);

CaseData build_analytic_continuation(int local);

CaseData build_laurent(int local);

CaseData build_argument_principle(int local);

CaseData build_winding_number(int local);

CaseData build_api_gaps(int local);

} // namespace complex_gen
