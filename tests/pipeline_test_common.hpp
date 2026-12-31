// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helpers for pipeline test translation units.
#pragma once

#include "engine_adapter.hpp"
#include "engine_plugin.hpp"
#include "la_common.hpp"
#include "runner.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

inline int failures = 0;
inline int checks = 0;

inline void expect(const std::string& name, bool cond) {
    ++checks;
    if (!cond) {
        ++failures;
        std::cerr << "FAIL: " << name << "\n";
    }
}

namespace {

namespace recorded {

using json = nlohmann::json;

std::string truncate_text(const std::string& s, size_t max_len = 600) {
    if (s.size() <= max_len) return s;
    return s.substr(0, max_len) + "...[truncated]";
}

std::string compact_topic(const json& d) {
    json c = json::object();
    c["ok"] = d.value("ok", false);
    if (d.contains("status")) c["status"] = d["status"];
    c["closed_form"] = d.value("closed_form", false);
    c["verified"] = d.value("verified", false);
    for (const char* key : {"error_code", "error", "type_id"}) {
        if (d.contains(key)) c[key] = d[key];
    }
    if (d.contains("solution") && !d["solution"].is_null()) {
        if (d["solution"].is_object() && d["solution"].contains("plain")) {
            c["solution"] = truncate_text(d["solution"]["plain"].is_string()
                                              ? d["solution"]["plain"].get<std::string>()
                                              : d["solution"]["plain"].dump(), 420);
        } else if (d["solution"].is_string()) {
            c["solution"] = truncate_text(d["solution"].get<std::string>(), 420);
        }
    }
    if (d.contains("functions") && d["functions"].is_array()) {
        json fs = json::array();
        size_t n = 0;
        for (const auto& f : d["functions"]) {
            if (n++ >= 8) break;
            fs.push_back(truncate_text(f.is_string() ? f.get<std::string>() : f.dump(), 260));
        }
        if (!fs.empty()) c["functions"] = fs;
    }
    if (d.contains("checks") && d["checks"].is_array()) {
        json cs = json::array();
        size_t n = 0;
        for (const auto& chk : d["checks"]) {
            if (n++ >= 8) break;
            json t = json::object();
            if (chk.is_object()) {
                t["ok"] = chk.value("ok", false);
                if (chk.contains("name_key")) t["name_key"] = chk["name_key"];
                if (chk.contains("name")) t["name"] = chk["name"];
            } else {
                t = chk;
            }
            cs.push_back(t);
        }
        if (!cs.empty()) c["checks"] = cs;
    }
    for (const char* key : {"canonical_result", "result_expr", "solution_set", "simplified_result"}) {
        if (d.contains(key) && !d[key].is_null()) {
            c[key] = truncate_text(d[key].is_string() ? d[key].get<std::string>() : d[key].dump(), 420);
        }
    }
    return truncate_text(c.dump(), 2600);
}

std::string compact_calc(const json& d) {
    json c = json::object();
    c["ok"] = d.value("ok", false);
    for (const char* key : {"status", "error_code", "error", "category", "type_id"}) {
        if (d.contains(key)) c[key] = d[key];
    }
    if (d.contains("raw_result") && d["raw_result"].is_object()) {
        const json& r = d["raw_result"];
        json rr = json::object();
        for (const char* key : {"ok", "closed_form", "numeric_only", "diagnostic_code"}) {
            if (r.contains(key)) rr[key] = r[key];
        }
        for (const char* key : {"result_expr", "solution_set"}) {
            if (r.contains(key)) {
                if (r[key].is_string()) rr[key] = truncate_text(r[key].get<std::string>(), 420);
                else rr[key] = r[key];
            }
        }
        if (r.contains("finite_solutions") && r["finite_solutions"].is_array()) {
            rr["finite_solutions"] = r["finite_solutions"];
        }
        c["raw_result"] = rr;
    }
    for (const char* key : {"canonical_result", "simplified_result", "verified"}) {
        if (d.contains(key)) {
            if (d[key].is_string() && std::string(key) != "verified")
                c[key] = truncate_text(d[key].get<std::string>(), 420);
            else
                c[key] = d[key];
        }
    }
    return truncate_text(c.dump(), 2200);
}

std::string operation_backend(const harness::ProblemSpec& prob) {
    const std::string& op = prob.operation;
    if (op.rfind("calc.", 0) == 0) return "calc";
    if (op.rfind("ode.", 0) == 0 || op.rfind("pde.", 0) == 0) return "ode";
    if (op.rfind("geom.", 0) == 0) return "geometry";
    if (op.rfind("linalg.", 0) == 0 || op.rfind("opt.", 0) == 0 ||
        op == "ineq.verify") return "linear_algebra";
    if (op.rfind("discrete.", 0) == 0) return "discrete";
    if (op.rfind("complex.", 0) == 0) return "complex_analysis";
    if (op == "analysis.complex") return "complex_analysis";
    return "adapter";
}

std::string calc_action_for(const harness::ProblemSpec& prob,
                            const std::string& backend) {
    if (backend != "calc") return "";
    std::string action = prob.operation.rfind("calc.", 0) == 0
                             ? prob.operation.substr(5) : "auto";
    if (action == "evaluate") action = "auto";
    if (action == "auto" && prob.params.is_object() && prob.params.contains("action") &&
        prob.params["action"].is_string()) {
        action = prob.params["action"].get<std::string>();
    }
    return action;
}

std::string operation_route(const harness::ProblemSpec& prob, const std::string& backend) {
    if (backend == "calc") return "calc:" + calc_action_for(prob, backend);
    return prob.operation;
}

std::string build_request(const harness::ProblemSpec& prob,
                          const std::string& backend) {
    const json& p = prob.params;
    if (backend == "calc") {
        std::string action = calc_action_for(prob, backend);
        json j = json::object();
        j["version"] = 1;
        j["backend"] = "calc";
        j["action"] = action;
        j["expression"] = p.value("expression", std::string());
        if (p.value("explicit_numeric", false)) j["mode"] = "explicit_numeric";
        return j.dump();
    }
    json j = json::object();
    j["operation"] = prob.operation;
    j["params"] = p.is_object() ? p : json::object();
    return j.dump();
}

std::string trimmed_copy(const std::string& s) {
    size_t b = 0, e = s.size();
    while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

std::string topic_solution_text(const json& d) {
    if (d.contains("solution") && !d["solution"].is_null()) {
        const json& s = d["solution"];
        if (s.is_string()) return s.get<std::string>();
        if (s.is_object()) {
            for (const char* key : {"plain", "text"}) {
                if (s.contains(key) && s[key].is_string()) return s[key].get<std::string>();
            }
        }
    }
    if (d.contains("canonical_result") && d["canonical_result"].is_string())
        return d["canonical_result"].get<std::string>();
    return "";
}

bool topic_solution_is_explicit(const json& d) {
    std::string text = trimmed_copy(topic_solution_text(d));
    if (text.empty()) return false;
    const size_t eq = text.find('=');
    if (eq != std::string::npos) {
        std::string lhs = trimmed_copy(text.substr(0, eq));
        lhs.erase(std::remove_if(lhs.begin(), lhs.end(),
                                 [](unsigned char ch) { return std::isspace(ch) != 0; }),
                  lhs.end());
        if (lhs == "y" || lhs == "y(x)") text = trimmed_copy(text.substr(eq + 1));
    }
    if (text.find('\'') != std::string::npos ||
        text.find("\xE2\x80\xB2") != std::string::npos ||
        text.find("Derivative(") != std::string::npos ||
        text.find("derivative(") != std::string::npos ||
        text.find("diff(") != std::string::npos)
        return false;
    for (size_t i = 0; i < text.size();) {
        const unsigned char ch = static_cast<unsigned char>(text[i]);
        if (std::isalpha(ch) || ch == '_') {
            size_t j = i + 1;
            while (j < text.size() &&
                   (std::isalnum(static_cast<unsigned char>(text[j])) || text[j] == '_'))
                ++j;
            if (text.compare(i, j - i, "y") == 0) return false;
            i = j;
        } else {
            ++i;
        }
    }
    return true;
}

json extract_answer(const json& d) {
    json a = json::object();
    json candidates = json::array();
    auto add_candidate = [&](const std::string& s) {
        std::string t = s;
        if (t.empty()) return;
        if (std::find(candidates.begin(), candidates.end(), json(t)) == candidates.end())
            candidates.push_back(t);
    };

    if (d.contains("solution") && !d["solution"].is_null()) {
        if (d["solution"].is_string()) {
            a["solution"] = d["solution"];
            add_candidate(d["solution"].get<std::string>());
        } else if (d["solution"].is_object()) {
            if (d["solution"].contains("plain")) {
                std::string s = d["solution"]["plain"].is_string()
                                    ? d["solution"]["plain"].get<std::string>()
                                    : d["solution"]["plain"].dump();
                a["solution"] = s;
                add_candidate(s);
            } else {
                a["solution"] = d["solution"];
                add_candidate(d["solution"].dump());
            }
        } else {
            a["solution"] = d["solution"];
        }
    }
    for (const char* key : {"canonical_result", "result_expr", "solution_set",
                            "simplified_result", "value", "result"}) {
        if (d.contains(key) && !d[key].is_null()) {
            if (d[key].is_string()) {
                a[key] = d[key];
                add_candidate(d[key].get<std::string>());
            } else if (d[key].is_number() || d[key].is_boolean()) {
                a[key] = d[key];
                add_candidate(d[key].is_number()
                                  ? std::to_string(d[key].get<double>()) : d[key].dump());
            } else {
                a[key] = d[key];
            }
        }
    }
    if (d.contains("raw_result") && d["raw_result"].is_object()) {
        const json& r = d["raw_result"];
        for (const char* key : {"result_expr", "solution_set", "canonical_result"}) {
            if (r.contains(key) && r[key].is_string()) {
                a[key] = r[key];
                add_candidate(r[key].get<std::string>());
            }
        }
        if (r.contains("finite_solutions") && r["finite_solutions"].is_array()) {
            a["finite_solutions"] = r["finite_solutions"];
            for (const auto& v : r["finite_solutions"])
                add_candidate(v.is_string() ? v.get<std::string>() : v.dump());
        }
    }
    if (d.contains("finite_solutions") && d["finite_solutions"].is_array()) {
        a["finite_solutions"] = d["finite_solutions"];
        for (const auto& v : d["finite_solutions"])
            add_candidate(v.is_string() ? v.get<std::string>() : v.dump());
    }
    if (d.contains("functions") && d["functions"].is_array()) {
        json fs = json::array();
        for (const auto& f : d["functions"]) {
            if (f.is_string()) {
                fs.push_back(f.get<std::string>());
                add_candidate(f.get<std::string>());
            } else {
                fs.push_back(f);
            }
        }
        a["functions"] = fs;
    }
    if (d.contains("expression") && d["expression"].is_string()) {
        a["expression"] = d["expression"];
        add_candidate(d["expression"].get<std::string>());
    }
    json fields = json::object();
    auto is_metadata_field = [](const std::string& key) {
        return key == "checks" || key == "raw_result" || key == "solution" ||
               key == "functions" || key == "input" || key == "parsed_expression" ||
               key == "backend" || key == "version" || key == "ok" || key == "status" ||
               key == "error" || key == "error_code" || key == "method" ||
               key == "category" || key == "type_id" || key == "ast_truncated" ||
               key == "verified" || key == "diagnostic_code" || key == "fields";
    };
    for (auto it = d.begin(); it != d.end(); ++it) {
        // Top-level "error" is normally a transport error message, but a
        // numerical result may legitimately carry a structured numeric error.
        const bool numeric_error_field =
            it.key() == "error" && !it.value().is_string();
        if (is_metadata_field(it.key()) && !numeric_error_field) continue;
        fields[it.key()] = it.value();
    }
    if (d.contains("fields") && d["fields"].is_object()) {
        for (auto it = d["fields"].begin(); it != d["fields"].end(); ++it)
            fields[it.key()] = it.value();
    }
    a["fields"] = fields;
    a["candidates"] = candidates;
    if (!a.contains("text")) {
        if (a.contains("solution") && a["solution"].is_string()) a["text"] = a["solution"];
        else if (a.contains("canonical_result")) a["text"] = a["canonical_result"];
        else if (a.contains("result_expr")) a["text"] = a["result_expr"];
        else if (!candidates.empty()) a["text"] = candidates[0];
        else a["text"] = "";
    }
    return a;
}

std::string safe_string_field(const json& d, const char* key) {
    if (!d.contains(key) || d[key].is_null()) return "";
    if (d[key].is_string()) return d[key].get<std::string>();
    return "<<invalid>>";
}

void fill_native_metadata(engine::EngineResponse& r, const json& d, bool calc) {
    r.raw_metadata = json::object();
    if (!d.is_object()) {
        r.raw_response = d.dump();
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = "engine response JSON is not an object";
        return;
    }
    r.normalized_answer = extract_answer(d);
    r.raw_response = calc ? compact_calc(d) : compact_topic(d);
    r.engine_status = d.contains("status") && d["status"].is_string()
                        ? d["status"].get<std::string>() : "";
    r.set_meta("error_code", safe_string_field(d, "error_code"));
    const json* raw = d.contains("raw_result") && d["raw_result"].is_object()
                          ? &d["raw_result"] : &d;
    for (const char* key : {"closed_form", "numeric_only"}) {
        if (raw->contains(key) && (*raw)[key].is_boolean())
            r.set_meta(key, (*raw)[key].get<bool>());
        else if (d.contains(key) && d[key].is_boolean())
            r.set_meta(key, d[key].get<bool>());
    }
    if (raw->contains("diagnostic_code") && (*raw)["diagnostic_code"].is_string())
        r.set_meta("diagnostic_code", (*raw)["diagnostic_code"].get<std::string>());
    if (d.contains("diagnostic_code") && d["diagnostic_code"].is_string())
        r.set_meta("diagnostic_code", d["diagnostic_code"].get<std::string>());
    r.set_meta("explicit_solution", !calc && topic_solution_is_explicit(d));
    r.status = engine::EngineResponse::Status::Ok;
}

engine::EngineResponse response_from_recorded(const harness::ProblemSpec& prob,
                                              const std::string& response_json,
                                              const std::string& call_error = "") {
    engine::EngineResponse r;
    std::string backend = operation_backend(prob);
    bool calc = backend == "calc";
    r.backend = backend;
    r.route = operation_route(prob, backend);
    try {
        r.raw_request = build_request(prob, backend);
    } catch (...) {
        r.raw_request = "{}";
    }
    if (!call_error.empty()) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = call_error;
        r.raw_response = json{{"ok", false}, {"error", call_error}}.dump();
        r.set_meta("null_pointer", call_error.find("null pointer") != std::string::npos);
        return r;
    }
    try {
        json data = json::parse(response_json);
        fill_native_metadata(r, data, calc);
        r.raw_response = response_json;
    } catch (const std::exception& e) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = std::string("engine response parse failure: ") + e.what();
        r.raw_response = json{{"ok", false}, {"error", "engine response parse failure"}}.dump();
    } catch (...) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = "engine response parse failure: unknown error";
        r.raw_response = json{{"ok", false}, {"error", "engine response parse failure"}}.dump();
    }
    return r;
}

} // namespace recorded

static harness::TestCase make_case(const std::string& category = "A1.1_linear_equations",
                                   int idx = 0) {
    harness::TestCase tc;
    tc.id = "ALG-0001";
    tc.domain = "algebra";
    tc.category = category;
    tc.category_index = idx;
    return tc;
}

static harness::ProblemContract linear_contract(const std::string& expected = "2",
                                                const std::string& comparator = "exact_rational") {
    return harness::make_problem_contract(
        "A1.1_linear_equations",
        harness::calc_problem("2*x+3=7"),
        expected, comparator, 0.0, 0.0);
}

static std::string calc_response(const std::string& expr, bool closed_form = true,
                                 bool ok = true, const std::string& error_code = "") {
    nlohmann::json j = {
        {"ok", ok},
        {"status", ok ? "OK" : "ERROR"},
        {"error_code", error_code},
        {"canonical_result", expr},
        {"simplified_result", expr},
        {"raw_result", {
            {"ok", ok},
            {"closed_form", closed_form},
            {"numeric_only", false},
            {"diagnostic_code", ""},
            {"result_expr", expr},
            {"solution_set", ""},
            {"finite_solutions", nlohmann::json::array()}
        }}
    };
    return j.dump();
}

static std::string structured_response(const std::string& fields_json,
                                       const std::string& solution = "ok") {
    nlohmann::json j = {
        {"ok", true},
        {"status", "OK"},
        {"verified", true},
        {"error_code", ""},
        {"solution", {{"plain", solution}}},
        {"functions", nlohmann::json::array()},
        {"checks", nlohmann::json::array()}
    };
    nlohmann::json f = nlohmann::json::parse(fields_json);
    for (auto it = f.begin(); it != f.end(); ++it) j[it.key()] = it.value();
    return j.dump();
}

static harness::TestResult grade_recorded(const capability_manifest::Manifest& manifest,
                                           const harness::TestCase& tc,
                                           const harness::ProblemContract& contract,
                                           const std::string& response_json,
                                           const std::string& call_error = "") {
    auto resp = recorded::response_from_recorded(contract.problem, response_json, call_error);
    return runner::grade_contract(tc, contract, resp, manifest, 0);
}

namespace {

class FakeEngine : public engine::IMathEngine {
public:
    FakeEngine() : manifest_(capability_manifest::Manifest::from_file(
                      capability_manifest::find_repo_path("tests/fixtures/sample_manifest.json"))) {}
    std::string id() const override { return "fake"; }
    std::string version() const override { return "0"; }
    const capability_manifest::Manifest& manifest() const override { return manifest_; }
    engine::EngineResponse solve(const harness::ProblemSpec& prob, int) override {
        engine::EngineResponse r;
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = "offline fake engine";
        r.backend = "adapter";
        r.route = prob.operation;
        r.raw_request = "{}";
        r.raw_response = "{\"ok\":false}";
        return r;
    }
private:
    capability_manifest::Manifest manifest_;
};

} // namespace

} // namespace
