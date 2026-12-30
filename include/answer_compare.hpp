// SPDX-License-Identifier: GPL-3.0-or-later
// Deterministic comparators for expected-vs-engine answers.
#pragma once

#include <nlohmann/json.hpp>

#include <string>

namespace answer_compare {

struct CompareResult {
    bool match = false;
    std::string comparator;
    std::string detail;
    std::string expected_normalized;
    std::string answer_normalized;
};

// `expected_json` is the oracle value serialized as JSON.
// `answer_json` is the normalized answer object produced by the engine adapter.
CompareResult compare(const std::string& expected_json,
                      const std::string& answer_json,
                      const std::string& comparator,
                      double abs_tol,
                      double rel_tol);

// Overload for callers that have already parsed the oracle JSON (avoids a
// second parse of potentially large expected payloads).
CompareResult compare_parsed(const nlohmann::json& expected,
                             const std::string& answer_json,
                             const std::string& comparator,
                             double abs_tol,
                             double rel_tol);

} // namespace answer_compare
