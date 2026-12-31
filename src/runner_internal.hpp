// SPDX-License-Identifier: GPL-3.0-or-later
// Shared internal declarations for verification runner modules.
#pragma once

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
namespace detail {

using json = nlohmann::json;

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

std::string truncate_text(const std::string& s, size_t max_len = 600);
std::string trim_copy(const std::string& s);
std::string wrong_failure_kind(const harness::OracleSpec& o, const std::string& detail);
bool validate_contract(const harness::TestCase& tc, harness::ProblemContract& contract, std::string& error, json* parsed_expected_out = nullptr);
json contract_to_json(const harness::ProblemContract& c);
bool contract_from_json(const json& j, harness::ProblemContract& c, json* parsed_expected_out = nullptr);
json oracle_entry_to_json(const std::string& test_id, uint64_t seed, int spec_version, const OracleCacheEntry& e);
bool oracle_entry_from_json(const json& j, const std::string& test_id, uint64_t seed, int spec_version, OracleCacheEntry& e);
std::string oracle_cache_key(const std::string& id, uint64_t seed, int spec_version);
const OracleCacheEntry* replay_lookup(const std::string& path, const std::string& key);
bool oracle_record_append(const std::string& path, const json& j);
void mark_local_failure(harness::TestResult& r, harness::Status st, const std::string& error);
bool is_calc_operation(const std::string& operation);
bool has_meta(const engine::EngineResponse& response, const char* key);
bool structurally_valid(const harness::ProblemContract& contract, const engine::EngineResponse& response);
void fill_not_supported(harness::TestResult& r, const harness::ProblemContract& contract, const std::string& state, const std::string& evidence);
std::string compact_answer_dump(const json& answer);

} // namespace detail
} // namespace runner
