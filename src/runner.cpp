// SPDX-License-Identifier: GPL-3.0-or-later
// Verification grading and case evaluation.
#include "runner.hpp"
#include "answer_compare.hpp"
#include "runner_internal.hpp"

namespace runner {
using namespace detail;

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

} // namespace runner
