// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helpers for unit test translation units.
#pragma once

#include "adversarial_deps.hpp"
#include "answer_compare.hpp"
#include "capability_manifest.hpp"
#include "complex_analysis_deps.hpp"
#include "corpus.hpp"
#include "numerical_deps.hpp"
#include "pde_deps.hpp"

#include <cmath>
#include <iostream>
#include <set>
#include <string>
#include <nlohmann/json.hpp>

inline int failures = 0;
inline int checks = 0;

inline void expect_eq(const std::string& name, bool got, bool want) {
    ++checks;
    if (got != want) {
        ++failures;
        std::cerr << "FAIL: " << name << " (got " << (got ? "true" : "false")
                  << ", want " << (want ? "true" : "false") << ")\n";
    }
}

inline std::string answer(const std::string& solution, const std::string& functions = "[]") {
    return std::string("{\"solution\":") + nlohmann::json(solution).dump() +
           ",\"functions\":" + functions + ",\"finite_solutions\":[]}";
}

inline const capability_manifest::Manifest& neutral_manifest() {
    static const capability_manifest::Manifest manifest = capability_manifest::Manifest::from_file(
        capability_manifest::find_repo_path("tests/fixtures/sample_manifest.json"));
    return manifest;
}
