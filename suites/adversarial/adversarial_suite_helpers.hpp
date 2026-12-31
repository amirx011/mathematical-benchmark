// SPDX-License-Identifier: GPL-3.0-or-later
// Shared generator helpers and builder declarations for the adversarial_suite suite.
#pragma once

// Adversarial suite (ADV-0001..1500): canonical ProblemSpec/OracleSpec
// contracts for special-function recurrences, series expansions, malformed
// syntax rejection, delicate limits, symbolic identities, domain/singularity
// traps, ill-conditioned and singular matrices, and Wester CAS stress cases.
// Independent reference values come from local C++ recurrences, closed forms,
// quadrature, power-series arithmetic, and deterministic small-matrix algebra;
// no external math engine is used as an oracle.
#include "adversarial_deps.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace adversarial_gen {


using adversarial::json;


inline constexpr const char* kCapLegendre = "ADV.SpecialFunctions.Legendre";

inline constexpr const char* kCapBessel = "ADV.SpecialFunctions.Bessel";

inline constexpr const char* kCapBesselSeries = "ADV.SpecialFunctions.BesselSeries";

inline constexpr const char* kCapOrthogonalSeries = "ADV.SpecialFunctions.OrthogonalSeries";

inline constexpr const char* kCapErfNumeric = "ADV.SpecialFunctions.ErfNumeric";

inline constexpr const char* kCapGaussianIntegral = "ADV.SpecialFunctions.GaussianIntegral";

inline constexpr const char* kCapCoverageGap = "ADV.SpecialFunctions.CoverageGap";

inline constexpr const char* kCapQuadraticRoots = "ADV.DomainTraps.QuadraticRoots";

inline constexpr const char* kCapComplexRoots = "ADV.DomainTraps.ComplexRoots";

inline constexpr const char* kCapSyntaxRejection = "ADV.SyntaxRejection.Malformed";

inline constexpr const char* kCapSymbolicIdentity = "ADV.SymbolicIdentity.Algebraic";

inline constexpr const char* kCapNumericLimits = "ADV.NumericLimits.Delicate";

inline constexpr const char* kCapNonElementary = "ADV.SymbolicStress.NonElementary";

inline constexpr const char* kCapWester = "ADV.SymbolicStress.Wester";

inline constexpr const char* kCapDomainSingularity = "ADV.DomainTraps.Singularity";

inline constexpr const char* kCapNearSingular = "ADV.LinearAlgebra.NearSingular";


struct CaseData {
    std::string capability;
    std::string operation;
    json params;
    json expected;
    std::string input;
    std::string validation_method;
    double abs_tol = 1e-6;
    double rel_tol = 1e-6;
};


inline void emit(const CaseData& c) {
    adversarial::emit_adversarial_case(c.capability, c.operation, c.params, c.expected,
                                       c.input, c.validation_method, c.abs_tol, c.rel_tol);
}


inline CaseData make_case(const std::string& capability, const std::string& operation,
                   const json& params, const std::string& input,
                   const std::string& validation_method,
                   double abs_tol = 1e-6, double rel_tol = 1e-6) {
    json expected = adversarial::expected_fields(operation, params);
    return CaseData{capability, operation, params, expected, input, validation_method,
                    abs_tol, rel_tol};
}


inline double frac_val(int p, int q) { return static_cast<double>(p) / static_cast<double>(q); }

CaseData build_legendre(int i);

CaseData build_bessel(int i);

CaseData build_bessel_series(int i);

CaseData build_orthogonal_series(int i);

CaseData build_erf_numeric(int i);

CaseData build_gaussian(int i);

CaseData build_roots(int i);

CaseData build_malformed(int i);

CaseData build_symbolic_identity(int i);

CaseData build_limits(int i);

CaseData build_special_gap(int i);

CaseData build_non_elementary(int i);

CaseData build_wester(int i);

CaseData build_domain_trap(int i);

CaseData build_matrix_trap(int i);

} // namespace adversarial_gen
