// SPDX-License-Identifier: GPL-3.0-or-later
// Independent dependency header and oracle validation helpers for the
// numerical domain. Reference values are recomputed locally in C++ from
// independent numerical algorithms and closed-form identities; no external
// math engine is used as an oracle.
#pragma once

#include "numerical_expected.hpp"

#include <cmath>
#include <string>
#include <utility>

namespace numerical {

using harness::Outcome;

inline bool json_close_recursive(const json& want, const json& got, const std::string& path);

inline bool json_close_number(double want, double got) {
    return std::isfinite(want) && std::isfinite(got) &&
           std::fabs(want - got) <= 1e-7 * (1.0 + std::max(std::fabs(want), std::fabs(got)));
}

inline bool json_close_set(const json& want, const json& got, const std::string& path) {
    if (!want.contains("__set__") || !got.contains("__set__"))
        throw ValidationError(path + ": expected __set__ marker object");
    const json& wa = want["__set__"];
    const json& ga = got["__set__"];
    if (!wa.is_array() || !ga.is_array())
        throw ValidationError(path + ": __set__ payload must be an array");
    if (wa.size() != ga.size())
        throw ValidationError(path + ": set cardinality mismatch");
    std::vector<bool> used(ga.size(), false);
    for (const auto& w : wa) {
        bool found = false;
        for (size_t i = 0; i < ga.size(); ++i) {
            if (used[i]) continue;
            try {
                if (json_close_recursive(w, ga[i], path)) {
                    used[i] = true;
                    found = true;
                    break;
                }
            } catch (const ValidationError&) {
            }
        }
        if (!found) throw ValidationError(path + ": set element mismatch");
    }
    return true;
}

inline bool json_close_recursive(const json& want, const json& got, const std::string& path) {
    if (want.is_number() && got.is_number())
        return json_close_number(want.get<double>(), got.get<double>());
    if (want.is_string() && got.is_string())
        return want.get<std::string>() == got.get<std::string>();
    if (want.is_boolean() && got.is_boolean())
        return want.get<bool>() == got.get<bool>();
    if (want.is_array() && got.is_array()) {
        if (want.size() != got.size())
            throw ValidationError(path + ": array length mismatch");
        for (size_t i = 0; i < want.size(); ++i)
            if (!json_close_recursive(want[i], got[i], path + "[" + std::to_string(i) + "]"))
                throw ValidationError(path + "[" + std::to_string(i) + "]: numeric mismatch");
        return true;
    }
    if (want.is_object() && got.is_object()) {
        if (want.contains("__set__") || got.contains("__set__"))
            return json_close_set(want, got, path);
        if (want.size() != got.size())
            throw ValidationError(path + ": field key count mismatch");
        for (auto it = want.begin(); it != want.end(); ++it) {
            if (!got.contains(it.key()))
                throw ValidationError(path + ": missing field '" + it.key() + "'");
            if (!json_close_recursive(it.value(), got[it.key()],
                                      path + "." + it.key()))
                throw ValidationError(path + "." + it.key() + ": numeric mismatch");
        }
        return true;
    }
    throw ValidationError(path + ": type mismatch");
}

inline std::string validate_numerical_oracle(const std::string& operation,
                                              const json& params,
                                              const std::string& expected_json) {
    json got;
    try {
        got = json::parse(expected_json);
    } catch (const std::exception& e) {
        throw ValidationError(std::string("malformed expected JSON: ") + e.what());
    }
    if (!got.is_object())
        throw ValidationError("expected numerical contract must be a JSON object");
    const json want = expected_fields(operation, params);
    if (!json_close_recursive(want, got, "fields"))
        throw ValidationError("numerical oracle field mismatch for " + operation);
    return "independent C++ numerical oracle recomputation matched";
}

inline void emit_numerical_case(const std::string& capability,
                                const std::string& operation,
                                const json& params,
                                const json& expected,
                                const std::string& input_text,
                                const std::string& validation_method,
                                double abs_tol = 1e-6,
                                double rel_tol = 1e-6) {
    const std::string expected_json = expected.dump();
    auto fn = [operation, params, expected_json, validation_method]() -> Outcome {
        const std::string check =
            validate_numerical_oracle(operation, params, expected_json);
        return {expected_json, validation_method + "; " + check};
    };
    auto contract_fn = [capability, operation, params, expected_json, abs_tol,
                        rel_tol]() -> harness::ProblemContract {
        auto req = harness::topic_problem(operation, params);
        return harness::make_problem_contract(capability, req, expected_json,
                                              "fields", abs_tol, rel_tol);
    };
    harness::TestCase tc;
    tc.domain = "numerical";
    tc.input = input_text;
    tc.expected = expected_json;
    tc.validation_method = validation_method;
    tc.fn = std::move(fn);
    tc.contract_fn = std::move(contract_fn);
    harness::emit_materialized(std::move(tc));
}

} // namespace numerical
