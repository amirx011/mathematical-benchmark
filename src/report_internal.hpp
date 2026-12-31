// SPDX-License-Identifier: GPL-3.0-or-later
// Shared internal declarations for streaming report modules.
#pragma once

// Streaming (JSONL/CSV) verification report writer and finalizer.
#include "runner.hpp"

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fcntl.h>
#include <unistd.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

namespace runner {
namespace detail {

using json = nlohmann::json;
namespace fs = std::filesystem;

struct Bucket {
    int total = 0;
    std::map<std::string, int> statuses;
    harness::RunningStats times;
    int supported = 0;
    int unsupported = 0;
    int skipped = 0;
    int supported_passes = 0;
};

struct Aggregates {
    VerifyCounts counts;
    std::map<std::string, Bucket> domains;
    std::map<std::string, Bucket> categories; // key: domain "\x1f" category
    std::map<std::string, std::string> category_domain;
    harness::RunningStats all_times;
    std::map<std::string, int> backends;
    int promoted = 0;
    std::map<std::string, std::map<std::string, int>> promoted_by_cat;
    std::map<std::string, std::map<std::string, int>> wrong_failure_kinds;
    std::vector<std::string> wrong_cat_order;
    std::map<std::string, json> not_supported_first;
    std::map<std::string, int> not_supported_counts;
    std::vector<std::string> not_supported_order;
    double total_elapsed_ms = 0.0;
};

const std::vector<std::string>& all_statuses();
std::string csv_escape(const std::string& s);
std::string md_escape(const std::string& s);
std::string rec_string(const json& r, const char* key);
double rec_double(const json& r, const char* key);
bool rec_bool(const json& r, const char* key);
void sync_file(const fs::path& path);
void replace_file(const fs::path& tmp, const fs::path& dst);
void copy_file_atomic(const fs::path& src, const fs::path& dst);
void repair_partial_trailing_line(const fs::path& path);
int bucket_status(const Bucket& b, const std::string& status);
json bucket_summary(const Bucket& b);
void add_to_bucket(Bucket& b, const json& rec, const std::string& status, const std::string& cap_state);
Aggregates build_aggregates(const fs::path& jsonl_path);
json build_base_metadata(const EngineInfo& info, const VerifyStreamOptions& opts, const Aggregates& a);
void write_results_json_streaming(const fs::path& dst, const json& base, const fs::path& jsonl_path);
std::string fmt_fixed(double v, int prec);
void write_markdown_streaming(const fs::path& dst, const EngineInfo& info, const VerifyStreamOptions& opts, const Aggregates& a, const json& base);

template <typename Fn>
void stream_jsonl(const fs::path& path, Fn&& fn) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read JSONL report " + path.string());
    std::string line;
    size_t line_no = 0;
    while (std::getline(in, line)) {
        ++line_no;
        if (line.empty()) continue;
        try {
            json rec = json::parse(line);
            if (!rec.is_object()) continue;
            fn(rec, line);
        } catch (const std::exception& e) {
            throw std::runtime_error("malformed JSONL record " + path.string() + ":" +
                                     std::to_string(line_no) + ": " + e.what());
        }
    }
}

} // namespace detail
} // namespace runner
