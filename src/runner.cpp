// SPDX-License-Identifier: GPL-3.0-or-later
// Verification runner, universal grading, benchmark statistics and reports.
#include "runner.hpp"

#include "answer_compare.hpp"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <mutex>
#include <unordered_map>
#include <utility>
#include <vector>

#if defined(__linux__) || defined(__APPLE__)
#include <sys/resource.h>
#endif
#if defined(__unix__) || defined(__APPLE__)
#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>
#endif

namespace runner {
namespace {

using json = nlohmann::json;

std::string truncate_text(const std::string& s, size_t max_len = 600) {
    if (s.size() <= max_len) return s;
    size_t cut = max_len;
    while (cut > 0 &&
           (static_cast<unsigned char>(s[cut]) & 0xC0) == 0x80)
        --cut;
    return s.substr(0, cut) + "...[truncated]";
}

std::string trim_copy(const std::string& s) {
    size_t b = 0, e = s.size();
    while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

std::string wrong_failure_kind(const harness::OracleSpec& o, const std::string& detail) {
    std::string comp = o.comparator;
    std::transform(comp.begin(), comp.end(), comp.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    if (detail.find("cardinality") != std::string::npos ||
        detail.find("missing expected") != std::string::npos ||
        detail.find("does not expose field") != std::string::npos ||
        detail.find("no numeric answer") != std::string::npos ||
        detail.find("no matrix answer") != std::string::npos ||
        detail.find("no complex matrix answer") != std::string::npos ||
        detail.find("no complex vector answer") != std::string::npos ||
        detail.find("no symbolic expression answer") != std::string::npos)
        return "incomplete_answer";
    if (comp.rfind("symbolic", 0) == 0 || comp == "expression" || comp == "derivative" ||
        comp == "antiderivative" || comp == "ode_solution" || comp == "symbolic_residual")
        return "wrong_symbolic_expression";
    if (comp == "exact" || comp.rfind("exact", 0) == 0 || comp == "discrete_exact" ||
        comp == "bool_exact")
        return "answer_mismatch";
    if (comp == "matrix_tol" || comp == "matrix" || comp == "matrix_invariant" ||
        comp == "decomposition_invariant" || comp.find("_invariant") != std::string::npos ||
        comp.find("complex_matrix") != std::string::npos)
        return "answer_mismatch";
    if ((comp == "named_values" || comp == "named" || comp == "topic_fields" ||
         comp == "fields") &&
        (detail.find("expected string") != std::string::npos ||
         detail.find("expected boolean") != std::string::npos ||
         detail.find("expected value") != std::string::npos))
        return "answer_mismatch";
    return "wrong_numeric_value";
}

bool validate_contract(const harness::TestCase& tc, harness::ProblemContract& contract,
                       std::string& error, json* parsed_expected_out = nullptr) {
    if (!tc.contract_fn) {
        error = "locally passing test has no ProblemContract";
        return false;
    }
    try {
        contract = tc.contract_fn();
    } catch (const std::exception& e) {
        error = std::string("ProblemContract construction failed: ") + e.what();
        return false;
    } catch (...) {
        error = "ProblemContract construction failed: unknown exception";
        return false;
    }
    if (contract.problem.capability_id.empty()) {
        error = "ProblemContract capability_id is empty";
        return false;
    }
    if (contract.problem.operation.empty()) {
        error = "ProblemContract operation is empty";
        return false;
    }
    if (!contract.problem.params.is_object()) {
        error = "ProblemContract params is not a JSON object";
        return false;
    }
    if (contract.oracle.expected_json.empty()) {
        error = "ProblemContract expected_json is empty";
        return false;
    }
    if (contract.oracle.comparator.empty()) {
        error = "ProblemContract comparator is empty";
        return false;
    }
    try {
        json parsed = json::parse(contract.oracle.expected_json);
        if (parsed_expected_out) *parsed_expected_out = std::move(parsed);
    } catch (const std::exception& e) {
        error = std::string("malformed ProblemContract expected_json: ") + e.what();
        return false;
    }
    if (contract.problem.test_id.empty()) contract.problem.test_id = tc.id;
    return true;
}

// ---------------------------------------------------------------------------
// Optional oracle cache (Phase 3). Cache entries store the local validation
// outcome and the fully built canonical ProblemContract, so replay mode skips
// expensive local Boost/MPFR/Eigen/GMP oracle recomputation and only calls
// the engine and comparator path.
// ---------------------------------------------------------------------------

struct OracleCacheEntry {
    bool local_ok = false;
    harness::Status local_status = harness::Status::ERROR;
    std::string output;
    std::string error;
    bool has_contract = false;
    harness::ProblemContract contract;
    json parsed_expected;
    bool has_parsed_expected = false;
};

json contract_to_json(const harness::ProblemContract& c) {
    json p = json::object();
    p["test_id"] = c.problem.test_id;
    p["capability_id"] = c.problem.capability_id;
    p["operation"] = c.problem.operation;
    p["params"] = c.problem.params;
    json o = json::object();
    o["expected_json"] = c.oracle.expected_json;
    o["comparator"] = c.oracle.comparator;
    o["abs_tol"] = c.oracle.abs_tol;
    o["rel_tol"] = c.oracle.rel_tol;
    o["require_closed_form"] = c.oracle.require_closed_form;
    o["allow_numeric_only"] = c.oracle.allow_numeric_only;
    o["require_explicit_solution"] = c.oracle.require_explicit_solution;
    o["supported"] = c.oracle.supported;
    o["unsupported_reason"] = c.oracle.unsupported_reason;
    json j = json::object();
    j["problem"] = std::move(p);
    j["oracle"] = std::move(o);
    return j;
}

bool contract_from_json(const json& j, harness::ProblemContract& c,
                        json* parsed_expected_out = nullptr) {
    try {
        if (!j.is_object() || !j.contains("problem") || !j.contains("oracle"))
            return false;
        const auto& p = j.at("problem");
        const auto& o = j.at("oracle");
        if (!p.is_object() || !o.is_object()) return false;
        c.problem.test_id = p.value("test_id", std::string());
        c.problem.capability_id = p.value("capability_id", std::string());
        c.problem.operation = p.value("operation", std::string());
        c.problem.params = p.contains("params") ? p.at("params") : json::object();
        if (!c.problem.params.is_object()) return false;
        c.oracle.expected_json = o.value("expected_json", std::string());
        c.oracle.comparator = o.value("comparator", std::string());
        c.oracle.abs_tol = o.value("abs_tol", 0.0);
        c.oracle.rel_tol = o.value("rel_tol", 0.0);
        c.oracle.require_closed_form = o.value("require_closed_form", true);
        c.oracle.allow_numeric_only = o.value("allow_numeric_only", false);
        c.oracle.require_explicit_solution = o.value("require_explicit_solution", false);
        c.oracle.supported = o.value("supported", true);
        c.oracle.unsupported_reason = o.value("unsupported_reason", std::string());
        if (c.problem.operation.empty() || c.oracle.expected_json.empty() ||
            c.oracle.comparator.empty())
            return false;
        json parsed_expected = json::parse(c.oracle.expected_json);
        if (parsed_expected_out) *parsed_expected_out = std::move(parsed_expected);
        return true;
    } catch (...) {
        return false;
    }
}

json oracle_entry_to_json(const std::string& test_id, uint64_t seed, int spec_version,
                          const OracleCacheEntry& e) {
    json j = json::object();
    j["schema_version"] = 1;
    j["test_id"] = test_id;
    j["seed"] = seed;
    j["spec_version"] = spec_version;
    j["local_status"] = harness::status_name(e.local_status);
    j["output"] = e.output;
    j["error"] = e.error;
    j["has_contract"] = e.has_contract;
    if (e.has_contract) j["contract"] = contract_to_json(e.contract);
    return j;
}

bool oracle_entry_from_json(const json& j, const std::string& test_id, uint64_t seed,
                            int spec_version, OracleCacheEntry& e) {
    try {
        if (!j.is_object()) return false;
        if (j.value("test_id", std::string()) != test_id) return false;
        if (j.value("seed", uint64_t(0)) != seed) return false;
        if (j.value("spec_version", 1) != spec_version) return false;
        harness::Status st = harness::Status::ERROR;
        if (!harness::status_from_name(j.value("local_status", std::string()), st))
            return false;
        e.local_status = st;
        e.local_ok = (st == harness::Status::PASS);
        e.output = j.value("output", std::string());
        e.error = j.value("error", std::string());
        e.has_contract = j.value("has_contract", false);
        if (e.has_contract) {
            e.has_parsed_expected = false;
            if (!j.contains("contract") ||
                !contract_from_json(j.at("contract"), e.contract, &e.parsed_expected))
                return false;
            e.has_parsed_expected = true;
        }
        return true;
    } catch (...) {
        return false;
    }
}

std::string oracle_cache_key(const std::string& id, uint64_t seed, int spec_version) {
    return id + "|" + std::to_string(seed) + "|" + std::to_string(spec_version);
}

struct ReplayOracleCache {
    std::string path;
    bool loaded = false;
    std::unordered_map<std::string, OracleCacheEntry> entries;
};

ReplayOracleCache& replay_cache_state() {
    static ReplayOracleCache state;
    return state;
}

const OracleCacheEntry* replay_lookup(const std::string& path, const std::string& key) {
    auto& state = replay_cache_state();
    if (path != state.path) {
        state.path = path;
        state.loaded = false;
        state.entries.clear();
    }
    if (!state.loaded) {
        state.loaded = true;
        if (!path.empty()) {
            std::ifstream in(path);
            std::string line;
            while (std::getline(in, line)) {
                if (line.empty()) continue;
                try {
                    json j = json::parse(line);
                    const std::string tid = j.value("test_id", std::string());
                    const uint64_t seed = j.value("seed", uint64_t(0));
                    const int sv = j.value("spec_version", 1);
                    OracleCacheEntry e;
                    if (!tid.empty() && oracle_entry_from_json(j, tid, seed, sv, e))
                        state.entries[oracle_cache_key(tid, seed, sv)] = std::move(e);
                } catch (...) {
                    continue;
                }
            }
        }
    }
    auto it = state.entries.find(key);
    return it == state.entries.end() ? nullptr : &it->second;
}

bool oracle_record_append(const std::string& path, const json& j) {
    if (path.empty()) return false;
    std::error_code ec;
    auto parent = std::filesystem::path(path).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent, ec);
    std::string line;
    try {
        line = j.dump();
    } catch (...) {
        return false;
    }
    line.push_back('\n');
#if defined(__unix__) || defined(__APPLE__)
    int fd = ::open(path.c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
    if (fd < 0) return false;
    int lr = ::flock(fd, LOCK_EX);
    size_t off = 0;
    bool ok = true;
    while (off < line.size()) {
        ssize_t n = ::write(fd, line.data() + off, line.size() - off);
        if (n < 0) {
            if (errno == EINTR) continue;
            ok = false;
            break;
        }
        off += static_cast<size_t>(n);
    }
    if (lr == 0) ::flock(fd, LOCK_UN);
    ::close(fd);
    return ok;
#else
    std::ofstream out(path, std::ios::binary | std::ios::app);
    if (!out) return false;
    out << line;
    return static_cast<bool>(out);
#endif
}

void mark_local_failure(harness::TestResult& r, harness::Status st,
                        const std::string& error) {
    r.status = st;
    r.error = error;
    r.engine_backend = "none";
    r.engine_route = "none";
    r.engine_status = harness::status_name(st);
    r.engine_capability_state = "skipped";
    r.engine_evidence = error;
}

bool is_calc_operation(const std::string& operation) {
    return operation.rfind("calc.", 0) == 0;
}

bool has_meta(const engine::EngineResponse& response, const char* key) {
    return response.raw_metadata.is_object() && response.raw_metadata.contains(key);
}

bool structurally_valid(const harness::ProblemContract& contract,
                        const engine::EngineResponse& response) {
    if (response.status != engine::EngineResponse::Status::Ok) return false;
    if (!response.normalized_answer.is_object()) return false;
    if (!response.meta_string("error_code").empty() ||
        !response.meta_string("diagnostic_code").empty())
        return false;
    const auto& o = contract.oracle;
    const bool calc = is_calc_operation(contract.problem.operation);
    if (calc) {
        if (o.allow_numeric_only && has_meta(response, "numeric_only"))
            return response.meta_bool("numeric_only", false);
        if (o.require_closed_form && has_meta(response, "closed_form"))
            return response.meta_bool("closed_form", true);
        return true;
    }
    if (o.require_explicit_solution && has_meta(response, "explicit_solution"))
        return response.meta_bool("explicit_solution", true);
    return true;
}

void fill_not_supported(harness::TestResult& r, const harness::ProblemContract& contract,
                        const std::string& state, const std::string& evidence) {
    r.status = harness::Status::NOT_SUPPORTED;
    r.engine_status = "NOT_SUPPORTED";
    r.engine_capability_state = state;
    r.engine_expected = contract.oracle.expected_json;
    r.engine_answer = "";
    r.engine_compare_kind = contract.oracle.comparator;
    r.engine_compare_detail = "capability not supported";
    r.engine_failure_kind = "";
    r.engine_evidence = evidence;
    r.error = evidence;
}

std::string compact_answer_dump(const json& answer) {
    try {
        return answer.dump();
    } catch (...) {
        return "{}";
    }
}

} // namespace

double process_peak_rss_kb() {
#if defined(__linux__) || defined(__APPLE__)
    auto to_kb = [](long rss) {
#if defined(__APPLE__)
        return static_cast<double>(rss) / 1024.0;
#else
        return static_cast<double>(rss);
#endif
    };
    double peak = 0.0;
    struct rusage self_ru {};
    if (getrusage(RUSAGE_SELF, &self_ru) == 0)
        peak = std::max(peak, to_kb(self_ru.ru_maxrss));
    // Worker processes and their engine subprocesses are reaped before report
    // finalization; include them so peak RSS reflects the full verification
    // cost rather than only the lightweight parent orchestrator.
    struct rusage children_ru {};
    if (getrusage(RUSAGE_CHILDREN, &children_ru) == 0)
        peak = std::max(peak, to_kb(children_ru.ru_maxrss));
    return peak;
#endif
    return 0.0;
}

harness::TestResult grade_contract(const harness::TestCase& tc,
                                   const harness::ProblemContract& contract,
                                   const engine::EngineResponse& response,
                                   const capability_manifest::Manifest& manifest,
                                   long long timeout_ms,
                                   const json* parsed_expected) {
    (void)timeout_ms;
    harness::TestResult r;
    r.test = &tc;
    r.operation = contract.problem.operation;
    r.engine_backend = response.backend.empty() ? "adapter" : response.backend;
    r.engine_route = response.route.empty() ? "adapter" : response.route;
    r.engine_request = response.raw_request.empty() ? "{}" : response.raw_request;
    r.engine_result = response.raw_response.empty() ? "{}" : response.raw_response;
    r.engine_expected = contract.oracle.expected_json;
    r.engine_compare_kind = contract.oracle.comparator;

    std::string cap_id = contract.problem.capability_id.empty()
                             ? tc.category : contract.problem.capability_id;
    auto decision = manifest.resolve(cap_id, tc.category_index);
    if (!contract.oracle.supported) {
        decision.state = capability_manifest::State::NotExposed;
        if (!contract.oracle.unsupported_reason.empty())
            decision.reason = contract.oracle.unsupported_reason;
    }
    std::string state = capability_manifest::capability_state_text(decision);

    if (!contract.oracle.supported) {
        fill_not_supported(r, contract, state,
                           "capability not supported: " + decision.reason);
        return r;
    }

    bool manifest_unsupported = !decision.supported();
    using ES = engine::EngineResponse::Status;
    if (response.status == ES::Timeout) {
        if (manifest_unsupported) {
            fill_not_supported(r, contract, state,
                               "capability not supported: " + decision.reason +
                                   "; capability evidence request timed out");
            return r;
        }
        r.status = harness::Status::TIMEOUT;
        r.engine_status = "TIMEOUT";
        r.engine_capability_state = "skipped";
        r.engine_failure_kind = "timeout";
        r.engine_compare_detail = "engine call exceeded timeout";
        r.engine_evidence = response.diagnostic;
        r.error = response.diagnostic.empty() ? "engine call timed out" : response.diagnostic;
        return r;
    }

    if (response.status == ES::Crash || response.status == ES::OOM) {
        const bool oom = response.status == ES::OOM;
        if (manifest_unsupported) {
            std::string evidence = "capability not supported: " + decision.reason +
                                   "; capability evidence request crashed";
            fill_not_supported(r, contract, state, evidence);
            return r;
        }
        r.status = oom ? harness::Status::OOM : harness::Status::CRASH;
        r.engine_status = oom ? "OOM" : "CRASH";
        r.engine_capability_state = "skipped";
        r.engine_failure_kind = oom ? "oom" : "engine_crash";
        r.engine_compare_detail = oom
            ? "engine subprocess exceeded memory limit"
            : "engine subprocess crashed";
        r.engine_evidence = response.diagnostic.empty()
            ? r.engine_compare_detail
            : response.diagnostic;
        r.error = r.engine_evidence;
        return r;
    }

    if (response.status != ES::Ok) {
        if (manifest_unsupported || response.status == ES::NotSupported) {
            if (!manifest_unsupported) {
                r.status = harness::Status::WRONG_ENGINE_ANSWER;
                r.engine_status = "WRONG_ANSWER";
                r.engine_capability_state = state;
                r.engine_compare_detail =
                    "engine reported NotSupported for a manifest-supported capability";
                r.engine_failure_kind = "request_rejected_on_supported_capability";
                r.engine_evidence = r.engine_compare_detail;
                r.error = r.engine_compare_detail;
                return r;
            }
            std::string evidence = "capability not supported: " + decision.reason;
            if (response.status == ES::NotSupported) {
                evidence += "; engine reported NotSupported";
            } else {
                evidence += "; capability evidence request failed: " + response.diagnostic;
            }
            fill_not_supported(r, contract, state, evidence);
            return r;
        }
        r.status = harness::Status::WRONG_ENGINE_ANSWER;
        r.engine_status = "WRONG_ANSWER";
        r.engine_capability_state = state;
        std::string detail = "live engine call failed: " + response.diagnostic;
        r.engine_compare_detail = detail;
        if (response.meta_bool("null_pointer", false) ||
            response.diagnostic.find("null pointer") != std::string::npos)
            r.engine_failure_kind = "engine_runtime_error";
        else if (response.status == ES::Rejected)
            r.engine_failure_kind = "request_rejected_on_supported_capability";
        else
            r.engine_failure_kind = "malformed_response";
        r.engine_evidence = "supported capability live call failed: " + response.diagnostic;
        r.error = r.engine_evidence;
        return r;
    }

    bool valid = structurally_valid(contract, response);
    if (!valid) {
        if (manifest_unsupported) {
            fill_not_supported(r, contract, state,
                               "capability not supported: " + decision.reason +
                                   "; capability evidence request sent, live response recorded "
                                   "(no structurally valid answer on this run)");
            return r;
        }
        bool calc = is_calc_operation(contract.problem.operation);
        const std::string error_code = response.meta_string("error_code");
        const std::string diagnostic_code = response.meta_string("diagnostic_code");
        bool closed_form_issue = false;
        if (calc) {
            if (has_meta(response, "closed_form") &&
                contract.oracle.require_closed_form &&
                !response.meta_bool("closed_form", true))
                closed_form_issue = true;
            if (has_meta(response, "numeric_only") &&
                contract.oracle.allow_numeric_only &&
                !response.meta_bool("numeric_only", false))
                closed_form_issue = true;
        } else if (has_meta(response, "explicit_solution") &&
                   contract.oracle.require_explicit_solution &&
                   !response.meta_bool("explicit_solution", true)) {
            closed_form_issue = true;
        }
        std::string kind = closed_form_issue ? "incomplete_answer"
                           : (!error_code.empty() || !diagnostic_code.empty())
                               ? "request_rejected_on_supported_capability"
                               : "malformed_response";
        std::string why = "supported capability response failed structural validation";
        if (!error_code.empty()) why += "; error_code=" + error_code;
        if (!diagnostic_code.empty())
            why += "; diagnostic_code=" + diagnostic_code;
        if (closed_form_issue)
            why += "; required closed_form/numeric_only/explicit_solution not satisfied";
        r.status = harness::Status::WRONG_ENGINE_ANSWER;
        r.engine_status = "WRONG_ANSWER";
        r.engine_capability_state = state;
        r.engine_compare_detail = why;
        r.engine_failure_kind = kind;
        r.engine_evidence = why + "; " + r.engine_result;
        r.error = why;
        return r;
    }

    std::string effective_state = state;
    if (manifest_unsupported) {
        effective_state = "SUPPORTED_LIVE: reviewed manifest was " + state +
                          "; live engine returned a structurally valid answer on this run";
    }
    json answer = response.normalized_answer.is_object()
                      ? response.normalized_answer : json::object();
    std::string answer_str = compact_answer_dump(answer);
    answer_compare::CompareResult cr;
    try {
        double abs_tol = contract.oracle.abs_tol;
        double rel_tol = contract.oracle.rel_tol;
        const auto& cfg = harness::config();
        if (cfg.abs_tol_override) abs_tol = static_cast<double>(cfg.abs_tol);
        if (cfg.rel_tol_override) rel_tol = static_cast<double>(cfg.rel_tol);
        if (parsed_expected) {
            cr = answer_compare::compare_parsed(*parsed_expected, answer_str,
                                         contract.oracle.comparator,
                                         abs_tol, rel_tol);
        } else {
            cr = answer_compare::compare(contract.oracle.expected_json, answer_str,
                                         contract.oracle.comparator,
                                         abs_tol, rel_tol);
        }
    } catch (const std::exception& e) {
        r.status = harness::Status::WRONG_ENGINE_ANSWER;
        r.engine_status = "WRONG_ANSWER";
        r.engine_capability_state = effective_state;
        r.engine_answer = truncate_text(answer_str, 600);
        r.engine_compare_detail = std::string("comparator exception: ") + e.what();
        r.engine_failure_kind = "malformed_response";
        r.engine_evidence = "supported capability answer could not be compared: " +
                          std::string(e.what());
        r.error = r.engine_evidence;
        return r;
    }
    r.engine_capability_state = effective_state;
    if (cr.match) {
        r.status = harness::Status::PASS;
        r.engine_status = "SUPPORTED";
        r.engine_answer = truncate_text(answer_str, 600);
        r.engine_compare_detail = cr.detail;
        r.engine_failure_kind = "";
        r.engine_evidence = "live engine answer matched oracle: " + cr.detail;
        r.error.clear();
        return r;
    }
    r.status = harness::Status::WRONG_ENGINE_ANSWER;
    r.engine_status = "WRONG_ANSWER";
    r.engine_answer = truncate_text(answer_str, 600);
    r.engine_compare_detail = cr.detail;
    r.engine_failure_kind = wrong_failure_kind(contract.oracle, cr.detail);
    r.engine_evidence = "supported capability returned a non-matching answer: " + cr.detail;
    r.error = cr.detail.empty() ? r.engine_evidence : cr.detail;
    return r;
}

harness::TestResult evaluate_case(const harness::TestCase& tc,
                                  engine::IMathEngine& engine,
                                  long long timeout_ms) {
    harness::TestResult r;
    r.test = &tc;
    const auto& cfg = harness::config();
    const bool replay = cfg.oracle_mode == "replay";
    const bool record = cfg.oracle_mode == "record";
    const std::string cache_key =
        oracle_cache_key(tc.id, static_cast<uint64_t>(cfg.seed), tc.spec_version);
    const OracleCacheEntry* cached =
        replay ? replay_lookup(cfg.oracle_cache_path, cache_key) : nullptr;
    const bool from_cache = cached != nullptr;
    if (from_cache) r.oracle_source = "cache";

    auto local_start = std::chrono::steady_clock::now();
    bool local_ok = false;
    if (from_cache) {
        r.output = cached->output;
        r.error = cached->error;
        r.status = cached->local_status;
        local_ok = cached->local_ok;
    } else {
        try {
            harness::Outcome out = tc.fn();
            r.output = out.output;
            r.error.clear();
            r.status = harness::Status::PASS;
            local_ok = true;
        } catch (const harness::ValidationError& e) {
            r.status = harness::Status::FAIL;
            r.error = e.what();
        } catch (const std::exception& e) {
            r.status = harness::Status::ERROR;
            r.error = e.what();
        } catch (...) {
            r.status = harness::Status::ERROR;
            r.error = "unknown exception";
        }
    }
    auto local_end = std::chrono::steady_clock::now();
    const double oracle_ms =
        std::chrono::duration<double, std::milli>(local_end - local_start).count();
    if (!local_ok) {
        mark_local_failure(r, r.status, r.error);
        r.oracle_ms = oracle_ms;
        r.elapsed_ms = oracle_ms;
        if (record && !from_cache) {
            OracleCacheEntry entry;
            entry.local_ok = false;
            entry.local_status = r.status;
            entry.output = r.output;
            entry.error = r.error;
            (void)oracle_record_append(
                cfg.oracle_cache_path,
                oracle_entry_to_json(tc.id, static_cast<uint64_t>(cfg.seed),
                                     tc.spec_version, entry));
        }
        return r;
    }

    harness::ProblemContract contract;
    std::string contract_error;
    bool contract_ok = false;
    json parsed_expected;
    bool have_parsed_expected = false;
    if (from_cache) {
        contract = cached->contract;
        contract_ok = cached->has_contract;
        if (cached->has_parsed_expected) {
            parsed_expected = cached->parsed_expected;
            have_parsed_expected = true;
        }
        if (!contract_ok) contract_error = "oracle cache entry has no ProblemContract";
    } else {
        contract_ok =
            validate_contract(tc, contract, contract_error, &parsed_expected);
        if (contract_ok) have_parsed_expected = true;
        if (contract_ok && record) {
            OracleCacheEntry entry;
            entry.local_ok = true;
            entry.local_status = harness::Status::PASS;
            entry.output = r.output;
            entry.error = r.error;
            entry.has_contract = true;
            entry.contract = contract;
            (void)oracle_record_append(
                cfg.oracle_cache_path,
                oracle_entry_to_json(tc.id, static_cast<uint64_t>(cfg.seed),
                                     tc.spec_version, entry));
        }
    }
    if (!contract_ok) {
        r.status = harness::Status::INVALID_TEST;
        r.error = contract_error;
        r.engine_backend = "none";
        r.engine_route = "none";
        r.engine_status = "INVALID_TEST";
        r.engine_evidence = contract_error;
        r.engine_capability_state = "skipped";
        r.oracle_ms = oracle_ms;
        r.elapsed_ms = oracle_ms;
        return r;
    }

    engine::EngineResponse response;
    auto engine_start = std::chrono::steady_clock::now();
    try {
        response = engine.solve(contract.problem, static_cast<int>(timeout_ms));
    } catch (const std::exception& e) {
        response.status = engine::EngineResponse::Status::RuntimeError;
        response.diagnostic = std::string("adapter exception: ") + e.what();
        response.raw_response = json{{"ok", false}, {"error", e.what()}}.dump();
        response.backend = "adapter";
        response.route = "adapter";
    } catch (...) {
        response.status = engine::EngineResponse::Status::RuntimeError;
        response.diagnostic = "adapter unknown exception";
        response.raw_response = json{{"ok", false}, {"error", "unknown exception"}}.dump();
        response.backend = "adapter";
        response.route = "adapter";
    }
    auto engine_end = std::chrono::steady_clock::now();
    const double engine_ms =
        std::chrono::duration<double, std::milli>(engine_end - engine_start).count();

    harness::TestResult graded =
        grade_contract(tc, contract, response, engine.manifest(), timeout_ms,
                       have_parsed_expected ? &parsed_expected : nullptr);
    graded.output = r.output;
    graded.oracle_source = r.oracle_source;
    graded.oracle_ms = oracle_ms;
    graded.engine_ms = engine_ms;
    graded.ipc_ms = response.ipc_ms > 0.0 ? response.ipc_ms : 0.0;
    graded.elapsed_ms = oracle_ms + engine_ms;
    return graded;
}

// ---------------------------------------------------------------------------
// Benchmark mode
// ---------------------------------------------------------------------------

namespace {

struct StatsAccumulator {
    harness::RunningStats samples;      // engine solve wall time per valid iteration
    harness::RunningStats oracle_times; // local oracle setup/validation time per case
    harness::RunningStats ipc_times;    // transport portion reported per sample
    int cases = 0;
};

json sample_stats_json(const harness::RunningStats& v) {
    json j = json::object();
    double mean = v.mean();
    double p50 = v.median();
    j["samples"] = v.count();
    j["mean_ms"] = mean;
    j["median_ms"] = p50;
    j["p50_ms"] = p50;
    j["p95_ms"] = v.percentile(0.95);
    j["p99_ms"] = v.percentile(0.99);
    j["mad_ms"] = v.mad();
    j["iqr_ms"] = v.iqr();
    j["min_ms"] = v.min_value();
    j["max_ms"] = v.max_value();
    j["ops_per_sec"] = mean > 0.0 ? 1000.0 / mean : 0.0;
    return j;
}

json stats_json(const StatsAccumulator& acc) {
    json j = sample_stats_json(acc.samples);
    j["cases"] = acc.cases;
    j["iterations"] = acc.samples.count();
    j["throughput_ops_s"] = j["ops_per_sec"];
    json timing = json::object();
    timing["engine_ms"] = j;
    timing["oracle_ms"] = sample_stats_json(acc.oracle_times);
    timing["ipc_ms"] = sample_stats_json(acc.ipc_times);
    j["timing"] = std::move(timing);
    j["peak_rss_kb"] = process_peak_rss_kb();
    return j;
}

} // namespace

json run_benchmark(engine::IMathEngine& engine,
                   const std::vector<harness::CaseRef>& cases,
                   const harness::Config& cfg) {
    std::map<std::string, StatsAccumulator> by_category;
    std::map<std::string, StatsAccumulator> by_domain;
    std::map<std::string, std::string> domain_of_category;
    StatsAccumulator overall;
    int skipped = 0;
    std::vector<json> skipped_details;
    std::vector<json> case_reports;
    const int warmup = static_cast<int>(std::max(0LL, cfg.warmup));
    const int max_iters = static_cast<int>(std::max(1LL, cfg.iters));
    const long long min_time_ms = std::max(0LL, cfg.min_time_ms);

    auto skip_case = [&](const harness::TestCase& tc, const std::string& reason) {
        ++skipped;
        skipped_details.push_back(json{{"id", tc.id}, {"reason", reason}});
    };

    for (const auto& ref : cases) {
        harness::TestCase tc = ref.materialize();
        harness::ProblemContract contract;
        std::string error;
        if (!validate_contract(tc, contract, error)) {
            skip_case(tc, error);
            continue;
        }
        if (!contract.oracle.supported) {
            skip_case(tc, "contract capability unsupported by design");
            continue;
        }
        // Resolve capability support before making any benchmark engine call.
        const std::string cap_id = contract.problem.capability_id.empty()
                                       ? tc.category
                                       : contract.problem.capability_id;
        auto decision = engine.manifest().resolve(cap_id, tc.category_index);
        if (!decision.supported()) {
            skip_case(tc, "capability not supported: " + decision.reason);
            continue;
        }
        // Measure the local oracle validation once per case (outside timed
        // engine iterations) for the oracle_ms timing breakdown.
        double oracle_ms = 0.0;
        try {
            auto o0 = std::chrono::steady_clock::now();
            (void)tc.fn();
            auto o1 = std::chrono::steady_clock::now();
            oracle_ms = std::chrono::duration<double, std::milli>(o1 - o0).count();
        } catch (const std::exception& e) {
            skip_case(tc, std::string("local oracle validation failed: ") + e.what());
            continue;
        } catch (...) {
            skip_case(tc, "local oracle validation failed: unknown exception");
            continue;
        }

        bool usable = true;
        for (int w = 0; w < warmup; ++w) {
            auto warm = engine.solve(contract.problem, static_cast<int>(cfg.timeout_ms));
            if (warm.status != engine::EngineResponse::Status::Ok) {
                skip_case(tc, "warmup response status was not Ok");
                usable = false;
                break;
            }
            if (!structurally_valid(contract, warm)) {
                skip_case(tc, "warmup response was not structurally valid");
                usable = false;
                break;
            }
        }
        if (!usable) continue;

        harness::RunningStats case_samples;
        harness::RunningStats case_ipc;
        bool invalid_sample = false;
        const auto timed_start = std::chrono::steady_clock::now();
        for (int i = 0; i < max_iters; ++i) {
            auto t0 = std::chrono::steady_clock::now();
            auto resp = engine.solve(contract.problem, static_cast<int>(cfg.timeout_ms));
            auto t1 = std::chrono::steady_clock::now();
            // Only structurally successful iterations are valid latency samples.
            if (resp.status != engine::EngineResponse::Status::Ok) continue;
            if (!structurally_valid(contract, resp)) {
                invalid_sample = true;
                break;
            }
            double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
            case_samples.add(ms);
            case_ipc.add(resp.ipc_ms > 0.0 ? resp.ipc_ms : 0.0);
            if (cfg.adaptive_benchmark) {
                auto now = std::chrono::steady_clock::now();
                double elapsed = std::chrono::duration<double, std::milli>(
                    now - timed_start).count();
                if (elapsed >= static_cast<double>(min_time_ms)) break;
            }
        }
        if (invalid_sample) {
            skip_case(tc, "benchmark response was Status::Ok but not structurally valid");
            continue;
        }
        if (case_samples.empty()) {
            skip_case(tc, "no Status::Ok benchmark samples");
            continue;
        }
        StatsAccumulator& cat_acc = by_category[tc.category];
        StatsAccumulator& dom_acc = by_domain[tc.domain];
        overall.cases++;
        cat_acc.cases++;
        dom_acc.cases++;
        domain_of_category[tc.category] = tc.domain;
        overall.samples.merge(case_samples);
        cat_acc.samples.merge(case_samples);
        dom_acc.samples.merge(case_samples);
        overall.ipc_times.merge(case_ipc);
        cat_acc.ipc_times.merge(case_ipc);
        dom_acc.ipc_times.merge(case_ipc);
        overall.oracle_times.add(oracle_ms);
        cat_acc.oracle_times.add(oracle_ms);
        dom_acc.oracle_times.add(oracle_ms);

        json cj = sample_stats_json(case_samples);
        cj["id"] = tc.id;
        cj["domain"] = tc.domain;
        cj["category"] = tc.category;
        cj["difficulty"] = tc.difficulty;
        cj["iterations"] = case_samples.count();
        cj["oracle_ms"] = oracle_ms;
        json ipc_stats = sample_stats_json(case_ipc);
        cj["ipc_ms"] = ipc_stats;
        json breakdown = json::object();
        breakdown["engine_ms"] = sample_stats_json(case_samples);
        breakdown["oracle_ms"] = oracle_ms;
        breakdown["ipc_ms"] = ipc_stats;
        cj["timing"] = std::move(breakdown);
        case_reports.push_back(std::move(cj));
    }

    json report = json::object();
    report["schema_version"] = "1";
    report["mode"] = "bench";
    report["engine"] = engine.id();
    report["engine_version"] = engine.version();
    report["generated_at"] = cfg.generated_at.empty()
                                 ? harness::iso8601_utc_now() : cfg.generated_at;
    report["run_id"] = cfg.run_id.empty() ? harness::make_run_id() : cfg.run_id;
    report["seed"] = cfg.seed;
    report["warmup"] = warmup;
    report["iters"] = max_iters;
    report["max_iters"] = max_iters;
    report["adaptive_benchmark"] = cfg.adaptive_benchmark;
    report["min_time_ms"] = min_time_ms;
    report["filter"] = cfg.filter;
    report["selected_cases"] = cases.size();
    report["benchmarked_cases"] = overall.cases;
    report["skipped_cases"] = skipped;
    report["overall"] = stats_json(overall);
    report["peak_rss_kb"] = process_peak_rss_kb();
    json categories = json::array();
    for (const auto& kv : by_category) {
        json c = stats_json(kv.second);
        c["category"] = kv.first;
        c["domain"] = domain_of_category[kv.first];
        categories.push_back(std::move(c));
    }
    report["categories"] = std::move(categories);
    json domains = json::array();
    for (const auto& kv : by_domain) {
        json d = stats_json(kv.second);
        d["domain"] = kv.first;
        domains.push_back(std::move(d));
    }
    report["domains"] = std::move(domains);
    report["cases"] = std::move(case_reports);
    if (!skipped_details.empty()) report["skipped"] = skipped_details;

    std::string out_path = cfg.output_path;
    if (out_path.empty() && cfg.write_report) {
        std::error_code ec;
        std::filesystem::create_directories(cfg.report_dir + "/reports", ec);
        out_path = cfg.report_dir + "/reports/bench." + engine.id() + ".json";
    }
    if (!out_path.empty()) {
        std::error_code ec;
        auto parent = std::filesystem::path(out_path).parent_path();
        if (!parent.empty()) std::filesystem::create_directories(parent, ec);
        harness::write_text_atomic(out_path, report.dump(2) + "\n");
    }
    return report;
}


} // namespace runner
