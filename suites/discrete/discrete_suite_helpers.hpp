// SPDX-License-Identifier: GPL-3.0-or-later
// Shared discrete suite constants, case helpers and section context.
#pragma once

// Discrete mathematics suite (DSC-0001..2500): canonical ProblemSpec/OracleSpec
// contracts for exact number theory, combinatorics, finite fields, graphs,
// relations, groups, and set algebra. Independent reference values are
// computed with GMP integer arithmetic, exact recurrence/closed-form formulas,
// finite-field polynomial arithmetic, and graph/group algorithms; no external
// math engine is used as an oracle.
#include "discrete_deps.hpp"

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace discrete_gen {


using dsc::json;

using harness::ValidationError;


inline constexpr const char* kCapBoolean = "Discrete.BooleanAlgebra";

inline constexpr const char* kCapCatalan = "Discrete.Catalan";

inline constexpr const char* kCapCombinations = "Discrete.Combinations";

inline constexpr const char* kCapCrt = "Discrete.Crt";

inline constexpr const char* kCapDerangements = "Discrete.Derangements";

inline constexpr const char* kCapBell = "Discrete.Bell";

inline constexpr const char* kCapPartitions = "Discrete.Partitions";

inline constexpr const char* kCapPermutations = "Discrete.Permutations";

inline constexpr const char* kCapStirling = "Discrete.Stirling";

inline constexpr const char* kCapRecurrence = "Discrete.Recurrence";

inline constexpr const char* kCapModinv = "Discrete.ModularInverse";

inline constexpr const char* kCapShortest = "Discrete.GraphShortestPath";

inline constexpr const char* kCapMst = "Discrete.GraphMst";

inline constexpr const char* kCapFloyd = "Discrete.GraphFloyd";

inline constexpr const char* kCapGraphStructure = "Discrete.GraphStructure";

inline constexpr const char* kCapPrimality = "Discrete.Primality";

inline constexpr const char* kCapFactorization = "Discrete.Factorization";

inline constexpr const char* kCapEulerPhi = "Discrete.EulerPhi";

inline constexpr const char* kCapRelation = "Discrete.RelationProperties";

inline constexpr const char* kCapGcd = "Discrete.Gcd";

inline constexpr const char* kCapGenfunc = "Discrete.GeneratingFunctions";

inline constexpr const char* kCapConvolution = "Discrete.GenfuncConvolution";

inline constexpr const char* kCapGroupStructure = "Discrete.GroupStructure";

inline constexpr const char* kCapGroupSubgroup = "Discrete.GroupSubgroup";

inline constexpr const char* kCapGroupPermutation = "Discrete.GroupPermutation";

inline constexpr const char* kCapMobius = "Discrete.MobiusMu";

inline constexpr const char* kCapFermatWilsonEuler = "Discrete.FermatWilsonEuler";

inline constexpr const char* kCapQuadraticResidues = "Discrete.QuadraticResidues";

inline constexpr const char* kCapPrimitiveRoot = "Discrete.PrimitiveRootModP";

inline constexpr const char* kCapPell = "Discrete.PellEquations";

inline constexpr const char* kCapPolyFactor = "Discrete.PolynomialFactorizationModP";

inline constexpr const char* kCapLinearDiophantine = "Discrete.LinearDiophantine";

inline constexpr const char* kCapGraphColoring = "Discrete.GraphColoring";

inline constexpr const char* kCapSpanningTrees = "Discrete.GraphLaplacianSpanningTrees";

inline constexpr const char* kCapSetOperations = "Discrete.SetOperations";


struct CaseData {
    std::string capability;
    std::string operation;
    json params;
    json expected;
    std::string input;
    std::string validation_method;
};


using dsc::GEdge;


inline std::string set_text(const std::vector<int>& vals) {
    std::string s = "{";
    for (size_t k = 0; k < vals.size(); ++k) {
        if (k) s += ",";
        s += std::to_string(vals[k]);
    }
    s += "}";
    return s;
}


inline std::vector<long long> to_ll_vec(const std::vector<int>& v) {
    return std::vector<long long>(v.begin(), v.end());
}


inline std::vector<GEdge> pairs_to_edges(const std::vector<std::pair<int, int>>& pairs) {
    std::vector<GEdge> out;
    for (const auto& p : pairs) out.push_back(GEdge{p.first, p.second, 1});
    return out;
}

struct BuildContext {
    dsc::SplitMix64 rng;
    std::vector<CaseData> cases;

    BuildContext() : rng(harness::config().seed ^ 0xD5CULL) {
        cases.reserve(2500);
    }

    void add(const std::string& capability, const std::string& operation,
             const json& params, const json& expected, const std::string& input,
             const std::string& validation_method) {
        CaseData c;
        c.capability = capability;
        c.operation = operation;
        c.params = params;
        c.expected = expected;
        c.input = input;
        c.validation_method = validation_method;
        cases.push_back(std::move(c));
    }

    void build_section_01();
    void build_section_02();
    void build_section_03();
    void build_section_04();
    void build_section_05();
    void build_section_06();
    void build_section_07();
    void build_section_08();
    void build_section_09();
    void build_section_10();
    void build_section_11();
    void build_section_12();
    void build_section_13();
    void build_section_14();
    void build_section_15();
    void build_section_16();
    void build_section_17();
    void build_section_18();
    void build_section_19();
    void build_section_20();
    void build_section_21();
    void build_section_22();
    void build_section_23();
    void build_section_24();
    void build_section_25();
    void build_section_26();
    void build_section_27();
    void build_section_28();
    void build_section_29();
    void build_section_30();
    void build_section_31();
    void build_section_32();
    void build_section_33();
    void build_section_34();
    void build_section_35();
};

std::vector<CaseData> build_all_cases();

} // namespace discrete_gen
