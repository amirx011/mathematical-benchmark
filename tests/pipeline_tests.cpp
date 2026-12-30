// SPDX-License-Identifier: GPL-3.0-or-later
#include "engine_adapter.hpp"
#include "engine_plugin.hpp"
#include "la_common.hpp"
#include "runner.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

static int failures = 0;
static int checks = 0;

static void expect(const std::string& name, bool cond) {
    ++checks;
    if (!cond) {
        ++failures;
        std::cerr << "FAIL: " << name << "\n";
    }
}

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
               key == "verified" || key == "diagnostic_code";
    };
    for (auto it = d.begin(); it != d.end(); ++it) {
        if (is_metadata_field(it.key())) continue;
        if (it.value().is_string() || it.value().is_number() || it.value().is_boolean()) {
            fields[it.key()] = it.value();
        }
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

int main(int argc, char** argv) {
    const capability_manifest::Manifest manifest = capability_manifest::Manifest::from_file(
        capability_manifest::find_repo_path("tests/fixtures/sample_manifest.json"));

    // --- Decision pipeline with recorded responses ---
    {
        // Correct supported answer -> pass.
        auto tc = make_case();
        auto c = linear_contract();
        auto r = grade_recorded(manifest, tc, c, calc_response("2"));
        expect("recorded correct -> PASS", r.status == harness::Status::PASS);
        expect("recorded correct failure kind empty", r.engine_failure_kind.empty());

        // Wrong answer on supported capability -> wrong engine answer.
        r = grade_recorded(manifest, tc, c, calc_response("3"));
        expect("recorded wrong -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("recorded wrong failure kind", r.engine_failure_kind == "answer_mismatch");
        expect("wrong has expected/answer metadata",
               r.engine_expected == "2" && !r.engine_answer.empty());

        // Numeric comparator wrong answer -> wrong_numeric_value.
        auto cn = linear_contract("2", "real_tol");
        cn.oracle.abs_tol = 1e-9;
        cn.oracle.rel_tol = 1e-8;
        r = grade_recorded(manifest, tc, cn, calc_response("4"));
        expect("recorded numeric wrong kind", r.engine_failure_kind == "wrong_numeric_value");

        // Reviewed-absent manifest capability is re-probed against the live
        // core on every run; only a real absent/rejected/invalid response
        // remains not supported.
        auto tc_unsup = make_case("ComplexGeometry.RootsOfUnity");
        auto cu = harness::make_problem_contract(
            "ComplexGeometry.RootsOfUnity",
            harness::calc_problem("(1+2*i)*(3-4*i)"),
            "6", "exact");
        r = grade_recorded(manifest, tc_unsup, cu,
                           calc_response("6", true, false, "capability_not_exposed"));
        expect("unsupported live rejection -> NOT_SUPPORTED",
               r.status == harness::Status::NOT_SUPPORTED);
        expect("unsupported live rejection no failure kind", r.engine_failure_kind.empty());

        // Engine fixed/changed: structurally valid correct answer promotes the
        // capability for this run and is compared against the oracle.
        r = grade_recorded(manifest, tc_unsup, cu, calc_response("6"));
        expect("live fixed capability promoted to PASS", r.status == harness::Status::PASS);
        expect("promoted pass capability state SUPPORTED_LIVE",
               r.engine_capability_state.rfind("SUPPORTED_LIVE", 0) == 0);

        // Structurally valid but wrong live answer also shows the capability
        // is now exposed; it must be wrong engine answer, not not supported.
        r = grade_recorded(manifest, tc_unsup, cu, calc_response("7"));
        expect("live promoted wrong answer -> WRONG",
               r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("promoted wrong answer kind", r.engine_failure_kind == "answer_mismatch");
        expect("promoted wrong answer state SUPPORTED_LIVE",
               r.engine_capability_state.rfind("SUPPORTED_LIVE", 0) == 0);

        // Topic-backend manifest-unsupported capability follows the same
        // live-promotion rule.
        auto tc_topic_unsup = make_case("ComplexGeometry.RootsOfUnity");
        auto ctu = harness::make_problem_contract(
            "ComplexGeometry.RootsOfUnity",
            harness::topic_problem("ode.dde",
                                   {{"rhs", "-0.3*y(t - tau)"}, {"history", "1"},
                                    {"tau", 0.3}, {"t0", 0}, {"tend", 0.4},
                                    {"steps_per_tau", 60}}),
            "1", "exact");
        std::string topic_valid =
            "{\"ok\":true,\"verified\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"1\"},\"functions\":[\"1\"],\"checks\":[]}";
        r = grade_recorded(manifest, tc_topic_unsup, ctu, topic_valid);
        expect("topic live fixed capability promoted to PASS", r.status == harness::Status::PASS);
        expect("topic promoted state SUPPORTED_LIVE",
               r.engine_capability_state.rfind("SUPPORTED_LIVE", 0) == 0);

        // B5.3: an implicit energy first integral (even when verified=true)
        // must not promote a reviewed-NotExposed capability; an explicit y(x)
        // closed form still promotes normally.
        auto tc_b53 = make_case("B5.3_nonlinear_second_order");
        auto cb53 = harness::make_problem_contract(
            "B5.3_nonlinear_second_order", harness::ode_problem("y'' = y^3"),
            "1", "exact", 1e-5, 1e-5, false, false, true);
        std::string implicit_energy =
            "{\"ok\":true,\"verified\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"-10/3*y^3 - C + 1/2*y'^2\"},"
            "\"functions\":[\"y = -10/3*y^3 - C + 1/2*y'^2\"],\"checks\":[]}";
        r = grade_recorded(manifest, tc_b53, cb53, implicit_energy);
        expect("B5.3 implicit energy stays NOT_SUPPORTED",
               r.status == harness::Status::NOT_SUPPORTED);
        std::string explicit_closed =
            "{\"ok\":true,\"verified\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"1\"},\"functions\":[\"y = 1\"],\"checks\":[]}";
        r = grade_recorded(manifest, tc_b53, cb53, explicit_closed);
        expect("B5.3 explicit y(x) promotes",
               r.engine_capability_state.rfind("SUPPORTED_LIVE", 0) == 0);
        expect("B5.3 explicit y(x) not NOT_SUPPORTED",
               r.status != harness::Status::NOT_SUPPORTED);

        // Contract-level unsupported override.
        auto cov = harness::unsupported_contract(linear_contract(), "not exposed in test");
        r = grade_recorded(manifest, tc, cov, calc_response("2"));
        expect("contract unsupported override -> NOT_SUPPORTED",
               r.status == harness::Status::NOT_SUPPORTED);

        // Malformed supported response -> wrong engine answer malformed_response.
        r = grade_recorded(manifest, tc, c, "{not json");
        expect("malformed JSON -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("malformed JSON kind", r.engine_failure_kind == "malformed_response");
        r = grade_recorded(manifest, tc, c, "null");
        expect("null JSON -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);

        // Null pointer / transport runtime error -> engine_runtime_error.
        r = grade_recorded(manifest, tc, c, "", "engine returned null pointer");
        expect("runtime error -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("runtime error kind", r.engine_failure_kind == "engine_runtime_error");

        // Supported response failing structural check.
        r = grade_recorded(manifest, tc, c, calc_response("2", false));
        expect("closed_form missing -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("closed_form missing kind", r.engine_failure_kind == "incomplete_answer");
        r = grade_recorded(manifest, tc, c,
                           calc_response("2", true, false, "calc.bad_expression"));
        expect("rejected request -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("rejected request kind",
               r.engine_failure_kind == "request_rejected_on_supported_capability");

        // Topic route named_values comparison.
        auto tct = make_case("D2.1_square_linear_system");
        auto ct = harness::make_problem_contract(
            "D2.1_square_linear_system",
            harness::topic_problem("linalg.solve"),
            "{\"x\":[1.0,2.0]}", "named_values", 1e-8, 1e-8,
            true, false, true);
        std::string topic_ok =
            "{\"ok\":true,\"verified\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"x = (1, 2)\"},"
            "\"functions\":[\"x_1 = 1\",\"x_2 = 2\"],\"checks\":[]}";
        r = grade_recorded(manifest, tct, ct, topic_ok);
        expect("topic correct -> PASS", r.status == harness::Status::PASS);
        std::string topic_bad =
            "{\"ok\":true,\"verified\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"x = (1, 3)\"},"
            "\"functions\":[\"x_1 = 1\",\"x_2 = 3\"],\"checks\":[]}";
        r = grade_recorded(manifest, tct, ct, topic_bad);
        expect("topic wrong -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        std::string topic_unverified =
            "{\"ok\":true,\"error_code\":\"\","
            "\"solution\":{\"plain\":\"y'(x) = 0\"},\"functions\":[],\"checks\":[]}";
        r = grade_recorded(manifest, tct, ct, topic_unverified);
        expect("topic unverified -> WRONG", r.status == harness::Status::WRONG_ENGINE_ANSWER);
        expect("topic unverified kind", r.engine_failure_kind == "incomplete_answer");
    }

    // --- Runner evaluate_case status paths (offline fake engine) ---
    {
        FakeEngine fake;
        harness::TestCase tc = make_case();
        tc.fn = []() -> harness::Outcome { throw harness::ValidationError("local mismatch"); };
        auto r = runner::evaluate_case(tc, fake, 0);
        expect("local failure -> FAIL", r.status == harness::Status::FAIL);
        expect("local failure serialization", harness::status_name(r.status) == "FAIL");
        expect("local failure engine skipped", r.engine_capability_state == "skipped");

        harness::TestCase tci = make_case();
        tci.fn = []() -> harness::Outcome { return {"ok", "validated"}; };
        r = runner::evaluate_case(tci, fake, 0);
        expect("missing contract -> INVALID_TEST", r.status == harness::Status::INVALID_TEST);

        harness::TestCase tcb = make_case();
        tcb.fn = []() -> harness::Outcome { return {"ok", "validated"}; };
        tcb.contract_fn = []() -> harness::ProblemContract {
            auto c = linear_contract();
            c.oracle.expected_json = "{bad";
            return c;
        };
        r = runner::evaluate_case(tcb, fake, 0);
        expect("malformed contract -> INVALID_TEST", r.status == harness::Status::INVALID_TEST);

        harness::TestCase tcs = make_case("ODEExt.DelayDifferential");
        tcs.fn = []() -> harness::Outcome { return {"ok", "validated"}; };
        tcs.contract_fn = []() -> harness::ProblemContract {
            return harness::make_problem_contract(
                "ComplexGeometry.RootsOfUnity",
                harness::calc_problem(""), "1", "exact");
        };
        r = runner::evaluate_case(tcs, fake, 0);
        expect("unsupported execute -> not supported",
               r.status == harness::Status::NOT_SUPPORTED);
        expect("unsupported status serialization",
               harness::status_name(r.status) == "not supported");
    }

    // --- Deterministic orthogonal generator ---
    {
        harness::Rng a = harness::rng_for("orthogonality-test");
        harness::Rng b = harness::rng_for("orthogonality-test");
        Eigen::MatrixXd q1 = la::rand_orthogonal(a, 4);
        Eigen::MatrixXd q2 = la::rand_orthogonal(b, 4);
        expect("rand_orthogonal deterministic across same seed",
               (q1 - q2).norm() == 0.0);
        expect("rand_orthogonal orthogonality error < 1e-12",
               (q1.transpose() * q1 - Eigen::MatrixXd::Identity(4, 4)).norm() < 1e-12);
    }

    // --- Native plugin loader ---
    if (argc > 1) {
        std::string error;
        std::shared_ptr<void> holder;
        auto plugin = engine::load_engine_library(argv[1], error, holder);
        expect("plugin loads", plugin != nullptr);
        if (plugin) {
            expect("plugin id", plugin->id() == "plugin-mock");
            expect("plugin version", plugin->version() == "plugin-1.0");
            expect("plugin bridge version", plugin->bridge_version() == "plugin-bridge-1.0");
            std::string hs;
            expect("plugin handshake", plugin->handshake(hs));
            expect("plugin manifest supported",
                   plugin->manifest().resolve("A1.1_linear_equations").supported());
            auto resp = plugin->solve(harness::calc_problem("1+1"), 100);
            expect("plugin solve not supported",
                   resp.status == engine::EngineResponse::Status::NotSupported);
            expect("plugin route preserved", resp.route == "calc.evaluate");
        }
        std::string missing_error;
        std::shared_ptr<void> missing_holder;
        auto missing = engine::load_engine_library("/no/such/plugin.so", missing_error, missing_holder);
        expect("missing plugin rejected", missing == nullptr && !missing_error.empty());
    }

    // --- Dual-channel IPC: binary dense/vector/CSR frames + JSONL fallback ---
    {
        const std::string probe = capability_manifest::find_repo_path(
            "tests/fixtures/binary_probe_engine.py");
        const std::string manifest_path = capability_manifest::find_repo_path(
            "tests/fixtures/sample_manifest.json");
        const std::string cmd = "python3 " + probe;
        engine::SubprocessAdapter ad("probe", cmd, manifest_path);
        std::string hs_err;
        expect("binary probe handshake ok", ad.handshake(hs_err));
        expect("binary probe bridge version",
               ad.bridge_version() == "binary-probe-bridge-1.0");
        expect("binary probe engine version",
               ad.version() == "binary-probe-1.0");

        nlohmann::json rows = nlohmann::json::array();
        double expected_sum = 0.0;
        for (int i = 0; i < 32; ++i) {
            nlohmann::json row = nlohmann::json::array();
            for (int j = 0; j < 32; ++j) {
                const double v = (i * 32 + j) * 0.5;
                row.push_back(v);
                expected_sum += v;
            }
            rows.push_back(row);
        }
        std::string csv;
        for (int i = 0; i < 32; ++i) {
            if (i) csv += "; ";
            for (int j = 0; j < 32; ++j) {
                if (j) csv += ", ";
                const double v = (i * 32 + j) * 0.5;
                csv += std::to_string(v);
            }
        }
        harness::ProblemSpec dense_prob;
        dense_prob.test_id = "probe-dense-1";
        dense_prob.capability_id = "D1.1_matrix_multiplication";
        dense_prob.operation = "probe.echo_matrix";
        dense_prob.params = {{"matrix", csv}};
        auto resp = ad.solve(dense_prob, 5000);
        expect("binary dense request ok",
               resp.status == engine::EngineResponse::Status::Ok);
        expect("binary dense request transport",
               resp.normalized_answer.value("transport", "") == "binary");
        expect("binary dense response matrix decoded",
               resp.normalized_answer.contains("matrix") &&
               resp.normalized_answer["matrix"].is_array() &&
               resp.normalized_answer["matrix"].size() == 32 &&
               resp.normalized_answer["matrix"][0].size() == 32 &&
               std::fabs(resp.normalized_answer["matrix"][17][9].get<double>() -
                         (17 * 32 + 9) * 0.5) < 1e-9);
        expect("binary dense response sum",
               std::fabs(resp.normalized_answer.value("sum", -1.0) -
                         expected_sum) < 1e-6);

        // JSON-array dense input must also take the binary frame path.
        dense_prob.test_id = "probe-dense-2";
        dense_prob.operation = "probe.dense_sum";
        dense_prob.params = {{"matrix", rows}};
        resp = ad.solve(dense_prob, 5000);
        expect("binary JSON-array matrix ok",
               resp.status == engine::EngineResponse::Status::Ok &&
               resp.normalized_answer.value("transport", "") == "binary" &&
               std::fabs(resp.normalized_answer.value("sum", -1.0) -
                         expected_sum) < 1e-6);

        // Large 1-D vector (>= 256 cells) -> dense_vector frame, echoed back.
        nlohmann::json vec = nlohmann::json::array();
        double vec_sum = 0.0;
        for (int i = 0; i < 300; ++i) {
            vec.push_back(i * 0.25);
            vec_sum += i * 0.25;
        }
        harness::ProblemSpec vec_prob;
        vec_prob.test_id = "probe-vec";
        vec_prob.capability_id = "D1.1_matrix_multiplication";
        vec_prob.operation = "probe.dense_vector";
        vec_prob.params = {{"vector", vec}};
        resp = ad.solve(vec_prob, 5000);
        expect("binary vector request/response round-trip",
               resp.status == engine::EngineResponse::Status::Ok &&
               resp.normalized_answer.value("transport", "") == "binary" &&
               resp.normalized_answer.contains("vector") &&
               resp.normalized_answer["vector"].size() == 300 &&
               std::fabs(resp.normalized_answer["vector"][299].get<double>() -
                         299 * 0.25) < 1e-9 &&
               std::fabs(resp.normalized_answer.value("sum", -1.0) - vec_sum) < 1e-6);

        // Sparse COO input >512 chars -> CSR binary frame for linalg.sparse_solve.
        std::string coo;
        auto add_coo = [&](int r, int c, double v) {
            if (!coo.empty()) coo += "\n";
            coo += std::to_string(r) + " " + std::to_string(c) + " " +
                   std::to_string(v);
        };
        for (int r = 1; r <= 30; ++r) {
            add_coo(r, r, 4.0);
            if (r < 30) {
                add_coo(r, r + 1, -1.0);
                add_coo(r + 1, r, -1.0);
            }
        }
        harness::ProblemSpec csr_prob;
        csr_prob.test_id = "probe-csr";
        csr_prob.capability_id = "D5.3_conjugate_gradient_sparse";
        csr_prob.operation = "linalg.sparse_solve";
        csr_prob.params = {{"matrix", coo}, {"rhs", "1, 1"}};
        resp = ad.solve(csr_prob, 5000);
        expect("binary CSR request transport",
               resp.status == engine::EngineResponse::Status::Ok &&
               resp.normalized_answer.contains("fields") &&
               resp.normalized_answer["fields"].value("transport", "") == "binary");
        expect("binary CSR dimensions and nnz",
               resp.normalized_answer["fields"]["shape"].size() == 2 &&
               resp.normalized_answer["fields"]["shape"][0].get<int>() == 30 &&
               resp.normalized_answer["fields"]["shape"][1].get<int>() == 30 &&
               resp.normalized_answer["fields"].value("nnz", 0) == 88 &&
               std::fabs(resp.normalized_answer["fields"].value("sum", -1.0) -
                         62.0) < 1e-9);

        // Repeated calls exercise cursor-based read buffer compaction.
        dense_prob.test_id = "probe-dense-loop";
        dense_prob.operation = "probe.dense_sum";
        dense_prob.params = {{"matrix", rows}};
        bool loop_ok = true;
        for (int k = 0; k < 24; ++k) {
            auto r = ad.solve(dense_prob, 5000);
            if (r.status != engine::EngineResponse::Status::Ok ||
                std::fabs(r.normalized_answer.value("sum", -1.0) - expected_sum) > 1e-6) {
                loop_ok = false;
                break;
            }
        }
        expect("cursor buffer compaction across repeated binary requests", loop_ok);

        // Fallback: engine does not advertise binary_frame_v1 -> pure JSONL.
        engine::SubprocessAdapter fallback(
            "probe-jsonl", "BINARY_PROBE_NO_BINARY=1 python3 " + probe, manifest_path);
        std::string fb_err;
        expect("JSONL fallback handshake ok", fallback.handshake(fb_err));
        harness::ProblemSpec fb_prob = dense_prob;
        fb_prob.test_id = "probe-fallback";
        fb_prob.operation = "probe.echo_matrix";
        fb_prob.params = {{"matrix", csv}};
        resp = fallback.solve(fb_prob, 5000);
        expect("JSONL fallback transport",
               resp.status == engine::EngineResponse::Status::Ok &&
               resp.normalized_answer.value("transport", "") == "jsonl" &&
               resp.raw_request.find("binary_frames") == std::string::npos);
        expect("JSONL fallback large matrix decoded",
               resp.normalized_answer.contains("matrix") &&
               resp.normalized_answer["matrix"].size() == 32 &&
               std::fabs(resp.normalized_answer["matrix"][17][9].get<double>() -
                         (17 * 32 + 9) * 0.5) < 1e-9);
    }

    // --- Status serialization ---
    expect("pass label", harness::status_name(harness::Status::PASS) == "pass");
    expect("Crash label", harness::status_name(harness::Status::CRASH) == "Crash");
    expect("OOM label", harness::status_name(harness::Status::OOM) == "OOM");
    expect("Crash hard failure", harness::status_is_hard_failure(harness::Status::CRASH));
    expect("OOM hard failure", harness::status_is_hard_failure(harness::Status::OOM));
    expect("not supported label",
           harness::status_name(harness::Status::NOT_SUPPORTED) == "not supported");
    expect("wrong engine answer label",
           harness::status_name(harness::Status::WRONG_ENGINE_ANSWER) == "wrong engine answer");
    expect("ERROR label", harness::status_name(harness::Status::ERROR) == "ERROR");
    expect("TIMEOUT label", harness::status_name(harness::Status::TIMEOUT) == "TIMEOUT");
    expect("FAIL label", harness::status_name(harness::Status::FAIL) == "FAIL");
    expect("INVALID_TEST label",
           harness::status_name(harness::Status::INVALID_TEST) == "INVALID_TEST");

    // --- Exit-code policy ---
    expect("exit 2 when selector matches nothing",
           harness::exit_code_for(0, 0) == 2);
    expect("exit 0 for pass/not supported only",
           harness::exit_code_for(10, 0) == 0);
    expect("exit 1 on local FAIL", harness::exit_code_for(10, 1) == 1);
    expect("exit 1 on wrong engine answer", harness::exit_code_for(10, 1) == 1);
    expect("FAIL is hard failure",
           harness::status_is_hard_failure(harness::Status::FAIL));
    expect("ERROR is hard failure",
           harness::status_is_hard_failure(harness::Status::ERROR));
    expect("TIMEOUT is hard failure",
           harness::status_is_hard_failure(harness::Status::TIMEOUT));
    expect("INVALID_TEST is hard failure",
           harness::status_is_hard_failure(harness::Status::INVALID_TEST));
    expect("wrong engine answer is hard failure",
           harness::status_is_hard_failure(harness::Status::WRONG_ENGINE_ANSWER));
    expect("pass is not hard failure",
           !harness::status_is_hard_failure(harness::Status::PASS));
    expect("not supported is not hard failure",
           !harness::status_is_hard_failure(harness::Status::NOT_SUPPORTED));

    std::cout << "Pipeline checks: " << checks - failures << "/" << checks << " passed\n";
    return failures ? 1 : 0;
}
