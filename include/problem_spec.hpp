// SPDX-License-Identifier: GPL-3.0-or-later
// Engine-agnostic mathematical problem and oracle specification.
//
// Test suites emit ProblemSpec (what math to solve) and OracleSpec (the
// independent expected answer + comparator configuration). Suites must not
// construct engine-specific wire requests; adapters translate canonical
// operations into their own protocol.
#pragma once

#include <string>
#include <utility>

#include <nlohmann/json.hpp>

namespace harness {

struct ProblemSpec {
    std::string test_id;        // e.g. "D6.2_exact_determinant#case_04"
    std::string capability_id;  // e.g. "linalg.det.exact" (manifest key)
    std::string operation;      // canonical op name (e.g. "linalg.det", "ode.solve")
    nlohmann::json params = nlohmann::json::object(); // canonical math inputs
};

struct OracleSpec {
    std::string expected_json;  // canonical machine-readable oracle value
    std::string comparator;     // comparator identifier in answer_compare
    double abs_tol = 0.0;
    double rel_tol = 0.0;
    bool require_closed_form = true;
    bool allow_numeric_only = false;
    bool require_explicit_solution = false;
    bool supported = true;      // contract-level override (evidence-only path)
    std::string unsupported_reason;
};

struct ProblemContract {
    ProblemSpec problem;
    OracleSpec oracle;
};

// ---------------------------------------------------------------------------
// Canonical operation taxonomy
// ---------------------------------------------------------------------------
// Operations use a domain prefix separated by a dot:
//   calc.<action>          symbolic calculus/algebra actions (calc.evaluate for auto)
//   linalg.<op>            linear algebra (linalg.solve for linear_solve)
//   geom.<op>              geometry
//   ode.<op>               ODE/PDE topics and "ode.solve" for direct ODE inputs
//   discrete.<op>          exact number theory / combinatorics
//   opt.<op>               optimization topics
//   analysis.complex       complex analysis topics
//
// `topic_problem` stores canonical math inputs in params; the engine adapter
// owns the mapping from canonical operations to its own routes and topics.

inline ProblemSpec topic_problem(std::string operation,
                                 nlohmann::json params = nlohmann::json::object()) {
    ProblemSpec p;
    p.operation = std::move(operation);
    p.params = std::move(params);
    if (!p.params.is_object()) p.params = nlohmann::json::object();
    return p;
}

inline ProblemSpec calc_problem(std::string expression, std::string action = "auto",
                                bool explicit_numeric = false) {
    ProblemSpec p;
    p.operation = action == "auto" ? "calc.evaluate" : ("calc." + action);
    p.params = nlohmann::json::object();
    p.params["expression"] = std::move(expression);
    if (action != "auto") p.params["action"] = action;
    if (explicit_numeric) p.params["explicit_numeric"] = true;
    return p;
}

inline ProblemSpec ode_problem(std::string input) {
    ProblemSpec p;
    p.operation = "ode.solve";
    p.params = nlohmann::json{{"input", std::move(input)}};
    return p;
}

inline ProblemContract make_problem_contract(std::string capability_id, ProblemSpec problem,
                                             std::string expected_json, std::string comparator,
                                             double abs_tol = 0.0, double rel_tol = 0.0,
                                             bool require_closed_form = true,
                                             bool allow_numeric_only = false,
                                             bool require_explicit_solution = false) {
    ProblemContract c;
    problem.capability_id = capability_id;
    c.problem = std::move(problem);
    c.oracle.expected_json = std::move(expected_json);
    c.oracle.comparator = std::move(comparator);
    c.oracle.abs_tol = abs_tol;
    c.oracle.rel_tol = rel_tol;
    c.oracle.require_closed_form = require_closed_form;
    c.oracle.allow_numeric_only = allow_numeric_only;
    c.oracle.require_explicit_solution = require_explicit_solution;
    return c;
}

inline ProblemContract unsupported_contract(ProblemContract c, std::string reason) {
    c.oracle.supported = false;
    c.oracle.unsupported_reason = std::move(reason);
    return c;
}


} // namespace harness
