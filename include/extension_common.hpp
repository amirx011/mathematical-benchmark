// SPDX-License-Identifier: GPL-3.0-or-later
// Shared deterministic helpers for the existing-domain extensions.
// These helpers only construct canonical contracts and compare local oracle
// values; they do not contain engine-specific code or formats.
#pragma once

#include "framework.hpp"
#include "contract_util.hpp"

#include <Eigen/Dense>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ext {

using json = nlohmann::json;
using harness::Outcome;
using harness::ValidationError;

constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kE = 2.718281828459045235360287471352662498;

inline void need(bool cond, const std::string& msg) {
    if (!cond) throw ValidationError(msg);
}

inline double num(const json& j, const std::string& key, double fallback = 0.0) {
    if (!j.contains(key)) return fallback;
    if (j[key].is_number()) return j[key].get<double>();
    if (j[key].is_string()) return std::stod(j[key].get<std::string>());
    throw ValidationError("parameter '" + key + "' must be numeric");
}

inline int inum(const json& j, const std::string& key, int fallback = 0) {
    return static_cast<int>(std::llround(num(j, key, static_cast<double>(fallback))));
}

inline std::string str(const json& j, const std::string& key,
                       const std::string& fallback = "") {
    if (!j.contains(key)) return fallback;
    if (j[key].is_string()) return j[key].get<std::string>();
    return j[key].dump();
}

inline bool bval(const json& j, const std::string& key, bool fallback = false) {
    if (!j.contains(key)) return fallback;
    if (j[key].is_boolean()) return j[key].get<bool>();
    return fallback;
}

inline std::vector<double> vec(const json& j, const std::string& key) {
    need(j.contains(key) && j[key].is_array(), "missing numeric array parameter '" + key + "'");
    std::vector<double> out;
    for (const auto& v : j[key]) {
        if (!v.is_number()) throw ValidationError("parameter '" + key + "' must contain numbers");
        out.push_back(v.get<double>());
    }
    return out;
}

inline Eigen::MatrixXd mat(const json& j, const std::string& key) {
    need(j.contains(key) && j[key].is_array() && !j[key].empty(),
         "missing matrix parameter '" + key + "'");
    const auto& rows = j[key];
    const size_t cols = rows[0].size();
    Eigen::MatrixXd out(static_cast<int>(rows.size()), static_cast<int>(cols));
    for (size_t r = 0; r < rows.size(); ++r) {
        need(rows[r].is_array() && rows[r].size() == cols,
             "matrix parameter '" + key + "' is ragged");
        for (size_t c = 0; c < cols; ++c) {
            if (!rows[r][c].is_number())
                throw ValidationError("matrix parameter '" + key + "' must be numeric");
            out(static_cast<int>(r), static_cast<int>(c)) = rows[r][c].get<double>();
        }
    }
    return out;
}

inline bool close(double a, double b, double tol = 1e-8) {
    if (!std::isfinite(a) || !std::isfinite(b)) return false;
    return std::fabs(a - b) <= tol * (1.0 + std::max(std::fabs(a), std::fabs(b)));
}

inline bool close_complex(const std::complex<double>& a, const std::complex<double>& b,
                          double tol = 1e-8) {
    return close(a.real(), b.real(), tol) && close(a.imag(), b.imag(), tol);
}

inline json jnum(double v) {
    if (!std::isfinite(v)) throw ValidationError("non-finite oracle value");
    if (v == 0.0) v = 0.0;
    return json(v);
}

inline json jvec(const std::vector<double>& v) {
    json a = json::array();
    for (double x : v) a.push_back(jnum(x));
    return a;
}

inline json jcplx(const std::complex<double>& z) {
    return json::array({jnum(z.real()), jnum(z.imag())});
}

inline json jmat(const Eigen::MatrixXd& m) {
    json rows = json::array();
    for (Eigen::Index r = 0; r < m.rows(); ++r) {
        json row = json::array();
        for (Eigen::Index c = 0; c < m.cols(); ++c) row.push_back(jnum(m(r, c)));
        rows.push_back(std::move(row));
    }
    return rows;
}

inline json jvec_e(const Eigen::VectorXd& v) {
    json a = json::array();
    for (Eigen::Index i = 0; i < v.size(); ++i) a.push_back(jnum(v(i)));
    return a;
}

inline std::string fmt(double v, int prec = 12) {
    if (std::fabs(v) < 1e-13) v = 0.0;
    std::ostringstream os;
    os << std::setprecision(prec) << v;
    return os.str();
}

inline std::string pretty_json(const json& j) {
    return j.dump();
}

inline void compare_json(const json& expected, const json& got, double tol = 1e-7,
                         const std::string& path = "fields") {
    if (expected.is_number() && got.is_number()) {
        if (!close(expected.get<double>(), got.get<double>(), tol))
            throw ValidationError("local oracle mismatch at " + path + ": expected " +
                                  expected.dump() + ", got " + got.dump());
        return;
    }
    if (expected.is_string() && got.is_string()) {
        if (expected.get<std::string>() != got.get<std::string>())
            throw ValidationError("local oracle string mismatch at " + path + ": expected " +
                                  expected.dump() + ", got " + got.dump());
        return;
    }
    if (expected.is_boolean() && got.is_boolean()) {
        if (expected.get<bool>() != got.get<bool>())
            throw ValidationError("local oracle boolean mismatch at " + path);
        return;
    }
    if (expected.is_null() && got.is_null()) return;
    if (expected.is_array() && got.is_array()) {
        if (expected.size() != got.size())
            throw ValidationError("local oracle array length mismatch at " + path);
        for (size_t i = 0; i < expected.size(); ++i)
            compare_json(expected[i], got[i], tol, path + "[" + std::to_string(i) + "]");
        return;
    }
    if (expected.is_object() && got.is_object()) {
        if (expected.size() != got.size())
            throw ValidationError("local oracle object key count mismatch at " + path);
        for (auto it = expected.begin(); it != expected.end(); ++it) {
            if (!got.contains(it.key()))
                throw ValidationError("local oracle missing key " + path + "." + it.key());
            compare_json(it.value(), got[it.key()], tol, path + "." + it.key());
        }
        return;
    }
    throw ValidationError("local oracle type mismatch at " + path + ": expected " +
                          expected.dump() + ", got " + got.dump());
}

struct CaseSpec {
    std::string operation;
    json params = json::object();
    json expected = json::object();
    std::string input;
    std::string validation;
    std::string comparator = "fields";
    double abs_tol = 1e-8;
    double rel_tol = 1e-8;
    bool supported = true;
    std::string unsupported_reason;
    std::function<void()> verify;
};

inline void emit_case(const std::string& domain, const std::string& capability,
                      CaseSpec cs) {
    need(!capability.empty(), "empty capability");
    need(!cs.operation.empty(), "empty operation");
    need(static_cast<bool>(cs.verify), "missing local verifier for " + capability);
    const std::string expected_json = cs.expected.dump();
    const json expected_copy = cs.expected;
    auto verify = cs.verify;
    auto fn = [expected_json, expected_copy, verify, validation = cs.validation]() -> Outcome {
        verify();
        return {expected_json, validation + "; local independent oracle verified"};
    };
    auto contract_fn = [capability, operation = cs.operation, params = cs.params,
                        expected_json, comparator = cs.comparator,
                        abs_tol = cs.abs_tol, rel_tol = cs.rel_tol,
                        supported = cs.supported,
                        unsupported_reason = cs.unsupported_reason]() -> harness::ProblemContract {
        auto req = harness::topic_problem(operation, params);
        auto contract = harness::make_problem_contract(capability, req, expected_json,
                                                       comparator, abs_tol, rel_tol);
        if (!supported)
            contract = harness::unsupported_contract(std::move(contract), unsupported_reason);
        return contract;
    };
    harness::TestCase tc;
    tc.domain = domain;
    tc.input = cs.input;
    tc.expected = expected_json;
    tc.validation_method = cs.validation;
    tc.fn = std::move(fn);
    tc.contract_fn = std::move(contract_fn);
    harness::emit_materialized(std::move(tc));
}

// Deterministic small integer helper based on test index.
inline int pos_mod(int i, int lo, int hi) {
    const int span = hi - lo + 1;
    int k = i % span;
    if (k < 0) k += span;
    return lo + k;
}

} // namespace ext
