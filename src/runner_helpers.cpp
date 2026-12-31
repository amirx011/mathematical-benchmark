// SPDX-License-Identifier: GPL-3.0-or-later
// Runner validation, contract construction, and oracle-cache helpers.
#include "runner.hpp"
#include "answer_compare.hpp"
#include "runner_internal.hpp"

namespace runner {
namespace detail {

std::string truncate_text(const std::string& s, size_t max_len) {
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
                       std::string& error, json* parsed_expected_out) {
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
                        json* parsed_expected_out) {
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

} // namespace detail
} // namespace runner
