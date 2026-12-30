// SPDX-License-Identifier: GPL-3.0-or-later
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
namespace {

using json = nlohmann::json;
namespace fs = std::filesystem;

const std::vector<std::string>& all_statuses() {
    static const std::vector<std::string> statuses = {
        "pass", "FAIL", "not supported", "wrong engine answer",
        "ERROR", "TIMEOUT", "INVALID_TEST", "Crash", "OOM"
    };
    return statuses;
}

std::string csv_escape(const std::string& s) {
    std::string out = "\"";
    for (char c : s) {
        if (c == '"') out += "\"\"";
        else if (c == '\n' || c == '\r') out += ' ';
        else out += c;
    }
    out += "\"";
    return out;
}

std::string md_escape(const std::string& s) {
    std::string out;
    for (char c : s) {
        if (c == '|') out += "\\|";
        else if (c == '\n') out += " ";
        else out += c;
    }
    return out;
}

std::string rec_string(const json& r, const char* key) {
    if (!r.is_object()) return "";
    auto it = r.find(key);
    if (it == r.end() || it->is_null()) return "";
    if (it->is_string()) return it->get<std::string>();
    return it->dump();
}

double rec_double(const json& r, const char* key) {
    if (!r.is_object()) return 0.0;
    auto it = r.find(key);
    if (it == r.end() || !it->is_number()) return 0.0;
    return it->get<double>();
}

bool rec_bool(const json& r, const char* key) {
    if (!r.is_object()) return false;
    auto it = r.find(key);
    if (it == r.end() || !it->is_boolean()) return false;
    return it->get<bool>();
}

void sync_file(const fs::path& path) {
    const int fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
    if (fd < 0)
        throw std::runtime_error("cannot open report file for sync " + path.string() + ": " +
                                 std::strerror(errno));
    if (::fsync(fd) != 0) {
        const std::string msg = std::strerror(errno);
        ::close(fd);
        throw std::runtime_error("cannot sync report file " + path.string() + ": " + msg);
    }
    if (::close(fd) != 0)
        throw std::runtime_error("cannot close report file " + path.string() + ": " +
                                 std::strerror(errno));
}

void replace_file(const fs::path& tmp, const fs::path& dst) {
    std::error_code ec;
    fs::create_directories(dst.parent_path(), ec);
    sync_file(tmp);
    fs::rename(tmp, dst, ec);
    if (!ec) return;
    // Cross-device or platform replacement failure: move the existing target
    // aside first and restore it if installing the new file still fails, so a
    // failed finalize never destroys the previous report.
    static std::atomic<uint64_t> backup_counter{0};
    const fs::path backup = dst.string() + ".bak." + std::to_string(::getpid()) + "." +
                            std::to_string(backup_counter.fetch_add(1, std::memory_order_relaxed));
    std::error_code backup_ec;
    const bool had_dst = fs::exists(dst, backup_ec);
    if (had_dst) {
        fs::rename(dst, backup, backup_ec);
        if (backup_ec)
            throw std::runtime_error("cannot replace report file " + dst.string() + ": " +
                                     ec.message() + " (existing file could not be moved aside: " +
                                     backup_ec.message() + ")");
    }
    std::error_code repl_ec;
    fs::rename(tmp, dst, repl_ec);
    if (repl_ec) {
        if (had_dst) {
            std::error_code restore_ec;
            fs::rename(backup, dst, restore_ec);
        }
        throw std::runtime_error("cannot replace report file " + dst.string() + ": " +
                                 repl_ec.message());
    }
    if (had_dst) {
        std::error_code ignored;
        fs::remove(backup, ignored);
    }
}

void copy_file_atomic(const fs::path& src, const fs::path& dst) {
    std::error_code ec;
    fs::create_directories(dst.parent_path(), ec);
    if (ec) throw std::runtime_error("cannot prepare alias directory " + dst.string() + ": " + ec.message());
    static std::atomic<uint64_t> counter{0};
    const fs::path tmp = dst.string() + ".tmp." + std::to_string(::getpid()) + "." +
                         std::to_string(counter.fetch_add(1, std::memory_order_relaxed));
    const int in_fd = ::open(src.c_str(), O_RDONLY | O_CLOEXEC);
    if (in_fd < 0)
        throw std::runtime_error("cannot read alias source " + src.string() + ": " +
                                 std::strerror(errno));
    int out_fd = ::open(tmp.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
    if (out_fd < 0) {
        const std::string msg = std::strerror(errno);
        ::close(in_fd);
        throw std::runtime_error("cannot open alias temp file " + tmp.string() + ": " + msg);
    }
    bool in_open = true;
    bool out_open = true;
    try {
        char buf[65536];
        for (;;) {
            ssize_t n = ::read(in_fd, buf, sizeof(buf));
            if (n < 0) {
                if (errno == EINTR) continue;
                throw std::runtime_error("cannot read alias source " + src.string() + ": " +
                                         std::strerror(errno));
            }
            if (n == 0) break;
            ssize_t written = 0;
            while (written < n) {
                ssize_t w = ::write(out_fd, buf + written, static_cast<size_t>(n - written));
                if (w < 0) {
                    if (errno == EINTR) continue;
                    throw std::runtime_error("cannot write alias temp file " + tmp.string() +
                                             ": " + std::strerror(errno));
                }
                written += w;
            }
        }
        if (::fsync(out_fd) != 0)
            throw std::runtime_error("cannot sync alias temp file " + tmp.string() + ": " +
                                     std::strerror(errno));
        const int close_rc = ::close(out_fd);
        out_open = false;
        if (close_rc != 0)
            throw std::runtime_error("cannot close alias temp file " + tmp.string());
        ::close(in_fd);
        in_open = false;
        replace_file(tmp, dst);
    } catch (...) {
        if (in_open) ::close(in_fd);
        if (out_open) ::close(out_fd);
        fs::remove(tmp, ec);
        throw;
    }
}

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

void repair_partial_trailing_line(const fs::path& path) {
    std::error_code ec;
    auto sz = fs::file_size(path, ec);
    if (ec || sz == 0) return;
    std::ifstream in(path, std::ios::binary);
    if (!in) return;
    in.seekg(static_cast<std::streamoff>(sz - 1));
    char last = '\n';
    in.get(last);
    if (last == '\n') return;
    in.close();
    // Locate the final newline by reading the file backwards in chunks.
    std::ifstream back(path, std::ios::binary);
    const size_t chunk = 65536;
    std::streamoff pos = static_cast<std::streamoff>(sz);
    std::streamoff cut = 0;
    while (pos > 0) {
        size_t take = static_cast<size_t>(std::min<std::streamoff>(chunk, pos));
        pos -= static_cast<std::streamoff>(take);
        std::string buf(take, '\0');
        back.seekg(pos);
        back.read(buf.data(), static_cast<std::streamsize>(take));
        auto nl = buf.rfind('\n');
        if (nl != std::string::npos) {
            cut = pos + static_cast<std::streamoff>(nl + 1);
            break;
        }
    }
    back.close();
    fs::resize_file(path, static_cast<uintmax_t>(cut), ec);
}

struct Bucket {
    int total = 0;
    std::map<std::string, int> statuses;
    harness::RunningStats times;
    int supported = 0;
    int unsupported = 0;
    int skipped = 0;
    int supported_passes = 0;
};

int bucket_status(const Bucket& b, const std::string& status) {
    auto it = b.statuses.find(status);
    return it == b.statuses.end() ? 0 : it->second;
}

json bucket_summary(const Bucket& b) {
    json j = json::object();
    j["total"] = b.total;
    int covered = b.supported + b.unsupported + b.skipped;
    j["supported"] = b.supported;
    j["unsupported"] = b.unsupported;
    j["skipped"] = b.skipped;
    j["coverage_percent"] = covered > 0 ? 100.0 * b.supported / covered : 0.0;
    j["accuracy_on_supported_percent"] =
        b.supported > 0 ? 100.0 * b.supported_passes / b.supported : 0.0;
    double p50 = b.times.percentile(0.50);
    j["median_ms"] = p50;
    j["p50_ms"] = p50;
    j["p95_ms"] = b.times.percentile(0.95);
    j["p99_ms"] = b.times.percentile(0.99);
    j["mean_ms"] = b.times.mean();
    j["status"] = b.statuses;
    return j;
}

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

void add_to_bucket(Bucket& b, const json& rec, const std::string& status,
                   const std::string& cap_state) {
    ++b.total;
    b.statuses[status]++;
    double t = rec_double(rec, "elapsed_ms");
    b.times.add(t);
    if (cap_state.empty() || cap_state == "skipped") {
        ++b.skipped;
    } else if (cap_state.rfind("NOT_", 0) == 0) {
        ++b.unsupported;
    } else {
        ++b.supported;
        if (status == "pass") ++b.supported_passes;
    }
}

Aggregates build_aggregates(const fs::path& jsonl_path) {
    Aggregates a;
    for (const auto& s : all_statuses()) a.counts.status_counts[s] = 0;
    int supported_passes = 0;
    stream_jsonl(jsonl_path, [&](const json& rec, const std::string&) {
        const std::string status = rec_string(rec, "status");
        const std::string cap = rec_string(rec, "engine_capability_state");
        const std::string domain = rec_string(rec, "domain");
        const std::string category = rec_string(rec, "category");
        const std::string backend = rec_string(rec, "engine_backend");
        ++a.counts.total;
        a.counts.status_counts[status]++;
        a.counts.backend_counts[backend]++;
        a.backends[backend]++;
        harness::Status parsed_status;
        if (harness::status_from_name(status, parsed_status) &&
            harness::status_is_hard_failure(parsed_status))
            ++a.counts.hard_failures;
        if (cap.empty() || cap == "skipped") ++a.counts.skipped;
        else if (cap.rfind("NOT_", 0) == 0) ++a.counts.unsupported;
        else {
            ++a.counts.supported;
            if (status == "pass") ++supported_passes;
        }
        double t = rec_double(rec, "elapsed_ms");
        a.total_elapsed_ms += t;
        a.all_times.add(t);
        add_to_bucket(a.domains[domain], rec, status, cap);
        std::string cat_key = domain + std::string(1, '\x1f') + category;
        a.category_domain[cat_key] = domain;
        add_to_bucket(a.categories[cat_key], rec, status, cap);
        if (cap.rfind("SUPPORTED_LIVE", 0) == 0) {
            a.promoted++;
            a.promoted_by_cat[category][status]++;
        }
        if (status == "wrong engine answer") {
            const std::string fk = rec_string(rec, "engine_failure_kind");
            if (!a.wrong_failure_kinds.count(category)) a.wrong_cat_order.push_back(category);
            a.wrong_failure_kinds[category][fk.empty() ? "answer_mismatch" : fk]++;
        }
        if (status == "not supported") {
            if (!a.not_supported_counts.count(category)) {
                a.not_supported_order.push_back(category);
                a.not_supported_first[category] = rec;
            }
            a.not_supported_counts[category]++;
        }
    });
    a.counts.coverage_percent = a.counts.total > 0
        ? 100.0 * a.counts.supported / a.counts.total : 0.0;
    a.counts.accuracy_on_supported_percent = a.counts.supported > 0
        ? 100.0 * supported_passes / a.counts.supported : 0.0;
    return a;
}

json build_base_metadata(const EngineInfo& info, const VerifyStreamOptions& opts,
                         const Aggregates& a) {
    harness::ensure_run_metadata();
    json base = json::object();
    base["schema_version"] = "2";
    base["engine"] = info.id;
    base["engine_version"] = info.version;
    base["bridge_version"] = info.bridge_version;
    base["generated_at"] = harness::config().generated_at;
    base["run_id"] = harness::config().run_id;
    base["seed"] = harness::config().seed;
    base["profile"] = harness::config().profile.empty() ? "full" : harness::config().profile;
    base["cost_class"] = harness::config().cost_class;
    base["oracle_mode"] = harness::config().oracle_mode;
    if (!harness::config().oracle_cache_path.empty())
        base["oracle_cache"] = harness::config().oracle_cache_path;
    base["total"] = a.counts.total;
    base["supported"] = a.counts.supported;
    base["unsupported"] = a.counts.unsupported;
    base["skipped"] = a.counts.skipped;
    base["coverage_percent"] = a.counts.coverage_percent;
    base["accuracy_on_supported_percent"] = a.counts.accuracy_on_supported_percent;
    base["coverage"] = a.counts.coverage_percent;
    base["accuracy_on_supported"] = a.counts.accuracy_on_supported_percent;
    base["hard_failures"] = a.counts.hard_failures;
    base["peak_rss_kb"] = process_peak_rss_kb();
    json summary = json::object();
    for (const auto& s : all_statuses()) summary[s] = 0;
    for (const auto& kv : a.counts.status_counts) {
        if (summary.contains(kv.first)) summary[kv.first] = kv.second;
    }
    base["summary"] = summary;
    base["backends"] = a.backends;

    json timing = json::object();
    timing["total_elapsed_ms"] = a.total_elapsed_ms;
    timing["mean_ms"] = a.all_times.mean();
    timing["median_ms"] = a.all_times.median();
    timing["p50_ms"] = a.all_times.percentile(0.50);
    timing["p95_ms"] = a.all_times.percentile(0.95);
    timing["p99_ms"] = a.all_times.percentile(0.99);
    timing["mad_ms"] = a.all_times.mad();
    timing["iqr_ms"] = a.all_times.iqr();
    base["timing"] = timing;

    json env = json::object();
    std::error_code ec;
    env["cwd"] = fs::current_path(ec).string();
    env["peak_rss_kb"] = process_peak_rss_kb();
    env["keep_pass_payloads"] = opts.keep_pass_payloads;
    base["environment"] = env;

    json domains = json::array();
    for (const auto& kv : a.domains) {
        json d = bucket_summary(kv.second);
        d["domain"] = kv.first;
        domains.push_back(std::move(d));
    }
    base["domains"] = std::move(domains);
    json categories = json::array();
    for (const auto& kv : a.categories) {
        json c = bucket_summary(kv.second);
        const std::string& key = kv.first;
        auto pos = key.find('\x1f');
        c["domain"] = a.category_domain.at(key);
        c["category"] = pos == std::string::npos ? key : key.substr(pos + 1);
        categories.push_back(std::move(c));
    }
    base["categories"] = std::move(categories);
    return base;
}

void write_results_json_streaming(const fs::path& dst, const json& base,
                                  const fs::path& jsonl_path) {
    std::ofstream out(dst, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("cannot open " + dst.string());
    out << "{\n";
    for (auto it = base.begin(); it != base.end(); ++it) {
        out << "  " << json(it.key()).dump() << ": " << it.value().dump() << ",\n";
    }
    out << "  \"results\": [\n";
    bool first = true;
    stream_jsonl(jsonl_path, [&](const json&, const std::string& line) {
        if (!first) out << ",\n";
        first = false;
        out << "    " << line;
    });
    out << "\n  ]\n}\n";
    out.flush();
    if (!out) throw std::runtime_error("failed writing " + dst.string());
}

std::string fmt_fixed(double v, int prec = 2) {
    std::ostringstream os;
    os << std::fixed << std::setprecision(prec) << v;
    return os.str();
}

void write_markdown_streaming(const fs::path& dst, const EngineInfo& info,
                              const VerifyStreamOptions& opts, const Aggregates& a,
                              const json& base) {
    std::ofstream os(dst, std::ios::binary | std::ios::trunc);
    if (!os) throw std::runtime_error("cannot open " + dst.string());
    harness::ensure_run_metadata();
    os << "# " << info.id << " Mathematical Benchmark Verification Report\n\n";
    os << "Report schema version: `" << capability_manifest::schema_version()
       << "`. Generated by the standalone `Mathematical Benchmark` C++17 harness with "
          "engine-agnostic grading and oracle comparison.\n\n";
    os << "- Engine: `" << harness::json_escape(info.id) << "`\n";
    os << "- Generated at: `" << harness::json_escape(harness::config().generated_at) << "`\n";
    os << "- Run ID: `" << harness::json_escape(harness::config().run_id) << "`\n";
    os << "- Seed: `" << harness::config().seed << "`\n";
    os << "- Engine version: `" << harness::json_escape(info.version)
       << "`, bridge version: `" << harness::json_escape(info.bridge_version) << "`\n\n";
    os << "Engine outcome labels: `pass`, `not supported`, `wrong engine answer`. "
          "Local outcomes: `FAIL`, `ERROR`, `TIMEOUT`, `INVALID_TEST`, `Crash`, `OOM`.\n\n";

    auto stcount = [&](const std::string& s) {
        auto it = a.counts.status_counts.find(s);
        return it == a.counts.status_counts.end() ? 0 : it->second;
    };
    os << "## A. Execution Summary\n\n";
    os << "| Metric | Value |\n|---|---:|\n";
    os << "| Total tests | " << a.counts.total << " |\n";
    os << "| supported | " << a.counts.supported << " |\n";
    os << "| not supported | " << a.counts.unsupported << " |\n";
    os << "| skipped | " << a.counts.skipped << " |\n";
    os << "| coverage (%) | " << fmt_fixed(a.counts.coverage_percent) << " |\n";
    os << "| accuracy on supported (%) | "
       << fmt_fixed(a.counts.accuracy_on_supported_percent) << " |\n";
    os << "| pass | " << stcount("pass") << " |\n";
    os << "| FAIL (local validation) | " << stcount("FAIL") << " |\n";
    os << "| not supported | " << stcount("not supported") << " |\n";
    os << "| wrong engine answer | " << stcount("wrong engine answer") << " |\n";
    os << "| ERROR | " << stcount("ERROR") << " |\n";
    os << "| TIMEOUT | " << stcount("TIMEOUT") << " |\n";
    os << "| INVALID_TEST | " << stcount("INVALID_TEST") << " |\n";
    os << "| Crash | " << stcount("Crash") << " |\n";
    os << "| OOM | " << stcount("OOM") << " |\n";
    os << "| Total execution time (ms) | " << fmt_fixed(a.total_elapsed_ms) << " |\n\n";

    os << "### Engine Backend Distribution\n\n";
    os << "| Backend | Tests |\n|---|---:|\n";
    for (const auto& kv : a.backends) os << "| " << kv.first << " | " << kv.second << " |\n";
    os << "\n";

    os << "### Live Capability Promotions\n\n";
    if (a.promoted == 0) {
        os << "No reviewed `NOT_*` capabilities returned a structurally valid live engine answer on this run.\n\n";
    } else {
        os << a.promoted
           << " tests had a reviewed manifest capability promoted by the live engine on this run "
              "(`engine_capability_state` starts with `SUPPORTED_LIVE`). Their status is decided "
              "by actual oracle comparison, not by a cached static label.\n\n";
        os << "| Category | Promoted | Statuses |\n|---|---:|---|\n";
        for (const auto& kv : a.promoted_by_cat) {
            int total = 0;
            std::string statuses;
            for (const auto& st : kv.second) {
                total += st.second;
                if (!statuses.empty()) statuses += ", ";
                statuses += st.first + " (" + std::to_string(st.second) + ")";
            }
            os << "| " << kv.first << " | " << total << " | " << statuses << " |\n";
        }
        os << "\n";
        stream_jsonl(fs::path(opts.report_dir) / "reports" /
                         ("results." + (info.id.empty() ? std::string("engine") : info.id) + ".jsonl"),
                     [&](const json& rec, const std::string&) {
            const std::string cap = rec_string(rec, "engine_capability_state");
            if (cap.rfind("SUPPORTED_LIVE", 0) != 0) return;
            os << "- **" << rec_string(rec, "id") << "** (" << rec_string(rec, "category")
               << ") -> `" << rec_string(rec, "status")
               << "`; capability state: `" << md_escape(cap) << "`\n";
        });
        os << "\n";
    }

    auto write_bucket_rows = [&](const std::map<std::string, Bucket>& buckets,
                                 bool include_domain) {
        if (include_domain) {
            os << "| Domain | Total | pass | FAIL | not supported | wrong engine answer | ERROR | TIMEOUT | INVALID_TEST | Crash | OOM | pass rate |\n";
            os << "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n";
        } else {
            os << "| Category | Total | pass | FAIL | not supported | wrong engine answer | ERROR | pass rate |\n";
            os << "|---|---:|---:|---:|---:|---:|---:|---:|\n";
        }
        for (const auto& kv : buckets) {
            const Bucket& b = kv.second;
            int p = bucket_status(b, "pass");
            double rate = b.total ? 100.0 * p / b.total : 0.0;
            if (include_domain) {
                os << "| " << kv.first << " | " << b.total << " | " << p << " | "
                   << bucket_status(b, "FAIL") << " | " << bucket_status(b, "not supported")
                   << " | " << bucket_status(b, "wrong engine answer") << " | "
                   << bucket_status(b, "ERROR") << " | " << bucket_status(b, "TIMEOUT")
                   << " | " << bucket_status(b, "INVALID_TEST") << " | "
                   << bucket_status(b, "Crash") << " | " << bucket_status(b, "OOM")
                   << " | " << fmt_fixed(rate) << "% |\n";
            } else {
                std::string label = kv.first;
                auto pos = label.find('\x1f');
                if (pos != std::string::npos) label = label.substr(pos + 1);
                os << "| " << label << " | " << b.total << " | " << p << " | "
                   << bucket_status(b, "FAIL") << " | " << bucket_status(b, "not supported")
                   << " | " << bucket_status(b, "wrong engine answer") << " | "
                   << bucket_status(b, "ERROR")
                   << " | " << fmt_fixed(rate) << "% |\n";
            }
        }
        os << "\n";
    };
    os << "## B. Domain Summary\n\n";
    write_bucket_rows(a.domains, true);
    os << "## C. Category Summary\n\n";
    write_bucket_rows(a.categories, false);

    const fs::path jsonl = fs::path(opts.report_dir) / "reports" /
        ("results." + (info.id.empty() ? std::string("engine") : info.id) + ".jsonl");

    os << "## D. Local Failure Details\n\n";
    int local_failures = 0;
    stream_jsonl(jsonl, [&](const json& rec, const std::string&) {
        const std::string st = rec_string(rec, "status");
        if (st != "FAIL" && st != "ERROR" && st != "TIMEOUT" &&
            st != "INVALID_TEST" && st != "Crash" && st != "OOM")
            return;
        ++local_failures;
        os << "### " << rec_string(rec, "id") << " (" << st << ")\n\n";
        os << "- Domain: " << rec_string(rec, "domain") << "\n";
        os << "- Category: " << rec_string(rec, "category") << "\n";
        os << "- Difficulty: " << rec_string(rec, "difficulty") << "\n";
        os << "- Input: `" << md_escape(rec_string(rec, "input")) << "`\n";
        os << "- Produced output: `" << md_escape(rec_string(rec, "output")) << "`\n";
        os << "- Expected: `" << md_escape(rec_string(rec, "expected")) << "`\n";
        os << "- Validation: " << rec_string(rec, "validation_method") << "\n";
        os << "- Error: " << md_escape(rec_string(rec, "error")) << "\n\n";
    });
    if (local_failures == 0) os << "No local failures were observed in the selected test subset.\n\n";

    os << "## E. Wrong Engine Answer Details\n\n";
    int wrong = stcount("wrong engine answer");
    if (wrong == 0) {
        os << "No wrong engine answers were observed in the selected subset.\n\n";
    } else {
        os << wrong << " tests were classified as `wrong engine answer`. Each supported capability was exercised with the test's actual input and its core answer was compared against the oracle.\n\n";
        os << "| Category | Count | Failure kinds |\n|---|---:|---|\n";
        for (const auto& cat : a.wrong_cat_order) {
            int count = 0;
            std::string kinds;
            auto fk_it = a.wrong_failure_kinds.find(cat);
            if (fk_it == a.wrong_failure_kinds.end()) continue;
            for (const auto& kv : fk_it->second) {
                count += kv.second;
                if (!kinds.empty()) kinds += ", ";
                kinds += kv.first + " (" + std::to_string(kv.second) + ")";
            }
            os << "| " << cat << " | " << count << " | " << kinds << " |\n";
        }
        os << "\n";
        stream_jsonl(jsonl, [&](const json& rec, const std::string&) {
            if (rec_string(rec, "status") != "wrong engine answer") return;
            os << "### " << rec_string(rec, "id") << " (" << rec_string(rec, "category") << ")\n\n";
            os << "- Input: `" << md_escape(rec_string(rec, "input")) << "`\n";
            os << "- Expected: `" << md_escape(rec_string(rec, "expected")) << "`\n";
            os << "- Oracle value: `" << md_escape(rec_string(rec, "engine_expected")) << "`\n";
            os << "- Engine answer: `" << md_escape(rec_string(rec, "engine_answer")) << "`\n";
            os << "- Engine backend/route: `" << md_escape(rec_string(rec, "engine_backend"))
               << "` / `" << md_escape(rec_string(rec, "engine_route")) << "`\n";
            os << "- Request: `" << md_escape(rec_string(rec, "engine_request")) << "`\n";
            os << "- Comparator: `" << md_escape(rec_string(rec, "engine_compare_kind")) << "`\n";
            os << "- Comparison detail: " << md_escape(rec_string(rec, "engine_compare_detail")) << "\n";
            os << "- Capability state: `" << md_escape(rec_string(rec, "engine_capability_state")) << "`\n";
            os << "- Failure kind: `" << md_escape(rec_string(rec, "engine_failure_kind")) << "`\n";
            os << "- Evidence: " << md_escape(rec_string(rec, "engine_evidence")) << "\n\n";
        });
    }

    os << "## F. NOT_SUPPORTED Capabilities\n\n";
    int unsupported = stcount("not supported");
    if (unsupported == 0) {
        os << "None in the executed subset. Every selected test matched a live engine capability.\n\n";
    } else {
        os << unsupported << " tests were classified as `not supported`. The engine capability manifest decision, route, request status and semantic evidence are recorded below.\n\n";
        os << "| Category | Count | Backend | Route | Engine status | Capability | Evidence |\n";
        os << "|---|---:|---|---|---|---|---|\n";
        for (const auto& cat : a.not_supported_order) {
            const json& rec = a.not_supported_first.at(cat);
            os << "| " << cat << " | " << a.not_supported_counts.at(cat) << " | "
               << rec_string(rec, "engine_backend") << " | " << rec_string(rec, "engine_route")
               << " | " << rec_string(rec, "engine_status") << " | "
               << md_escape(rec_string(rec, "engine_capability_state")) << " | "
               << md_escape(rec_string(rec, "engine_evidence")) << " |\n";
        }
        os << "\n### NOT_SUPPORTED Per-Test Evidence\n\n";
        stream_jsonl(jsonl, [&](const json& rec, const std::string&) {
            if (rec_string(rec, "status") != "not supported") return;
            os << "- **" << rec_string(rec, "id") << "** (" << rec_string(rec, "category")
               << ") [" << md_escape(rec_string(rec, "engine_capability_state")) << "]: "
               << md_escape(rec_string(rec, "engine_evidence")) << "\n";
        });
        os << "\n";
    }

    os << "## G. Performance\n\n";
    os << "| Scope | Count | Avg ms | Median ms | Min ms | Max ms | P95 ms | P99 ms |\n";
    os << "|---|---:|---:|---:|---:|---:|---:|---:|\n";
    auto perf_row = [&](const std::string& name, const harness::RunningStats& v) {
        if (v.empty()) return;
        os << "| " << name << " | " << v.count() << " | " << std::setprecision(4)
           << v.mean() << " | " << v.median() << " | " << v.min_value() << " | "
           << v.max_value() << " | " << v.percentile(0.95) << " | "
           << v.percentile(0.99) << " |\n";
    };
    perf_row("All tests", a.all_times);
    for (const auto& kv : a.domains) perf_row(kv.first, kv.second.times);
    os << "\n## H. Recommendations\n\n";
    os << "The suite executes each local mathematical validation first, builds a canonical engine-neutral ProblemSpec once, sends it through the selected engine adapter, and grades the normalized response via the universal answer_compare layer. ";
    os << "Capability support comes from the engine's own manifest independently of answer correctness; a live structurally valid answer on a manifest-unsupported capability is promoted as `SUPPORTED_LIVE`, which the report verifier treats as a stale-manifest error. ";
    os << "Supported capabilities end as `pass` only when the normalized answer matches the oracle under the declared comparator; non-matching or incomplete answers are reported as `wrong engine answer`.\n";
    os.flush();
    if (!os) throw std::runtime_error("failed writing " + dst.string());
}

} // namespace

struct VerifyStream::Impl {
    EngineInfo info;
    VerifyStreamOptions opts;
    std::string engine;
    fs::path reports_dir;
    fs::path jsonl_path;
    fs::path csv_path;
    fs::path json_path;
    fs::path summary_path;
    fs::path md_path;
    std::ofstream jsonl;
    bool opened = false;
    bool finalized = false;
    std::unordered_set<std::string> completed_ids;
    VerifyCounts counts;
    int supported_passes = 0;
    std::vector<json> retained;

    Impl(EngineInfo i, VerifyStreamOptions o)
        : info(std::move(i)), opts(std::move(o)) {
        engine = info.id.empty() ? "engine" : info.id;
        reports_dir = fs::path(opts.report_dir) / "reports";
        jsonl_path = reports_dir / ("results." + engine + ".jsonl");
        csv_path = reports_dir / ("results." + engine + ".csv");
        json_path = reports_dir / ("results." + engine + ".json");
        summary_path = reports_dir / ("summary." + engine + ".json");
        md_path = reports_dir / ("VERIFICATION_REPORT." + engine + ".md");
    }

    void reset_counts() {
        counts = VerifyCounts();
        for (const auto& s : all_statuses()) counts.status_counts[s] = 0;
        supported_passes = 0;
    }

    void update_counts(const json& rec, bool accumulate_only = true) {
        (void)accumulate_only;
        const std::string status = rec_string(rec, "status");
        const std::string cap = rec_string(rec, "engine_capability_state");
        const std::string backend = rec_string(rec, "engine_backend");
        ++counts.total;
        counts.status_counts[status]++;
        counts.backend_counts[backend]++;
        harness::Status parsed_status;
        if (harness::status_from_name(status, parsed_status) &&
            harness::status_is_hard_failure(parsed_status))
            ++counts.hard_failures;
        if (cap.empty() || cap == "skipped") {
            ++counts.skipped;
        } else if (cap.rfind("NOT_", 0) == 0) {
            ++counts.unsupported;
        } else {
            ++counts.supported;
            if (status == "pass") ++supported_passes;
        }
        counts.coverage_percent = counts.total > 0
            ? 100.0 * counts.supported / counts.total : 0.0;
        counts.accuracy_on_supported_percent = counts.supported > 0
            ? 100.0 * supported_passes / counts.supported : 0.0;
    }
};

VerifyStream::VerifyStream(EngineInfo info, VerifyStreamOptions options)
    : impl_(std::make_unique<Impl>(std::move(info), std::move(options))) {}

VerifyStream::~VerifyStream() = default;

nlohmann::json result_record_json(const harness::TestResult& r) {
    json item = json::object();
    item["id"] = r.test ? r.test->id : "";
    item["domain"] = r.test ? r.test->domain : "";
    item["category"] = r.test ? r.test->category : "";
    item["difficulty"] = r.test ? r.test->difficulty : "";
    item["status"] = harness::status_name(r.status);
    item["elapsed_ms"] = r.elapsed_ms;
    item["oracle_ms"] = r.oracle_ms;
    item["engine_ms"] = r.engine_ms;
    item["ipc_ms"] = r.ipc_ms;
    item["output"] = r.output;
    item["error"] = r.error;
    item["operation"] = r.operation;
    item["engine_backend"] = r.engine_backend;
    item["engine_route"] = r.engine_route;
    item["engine_status"] = r.engine_status;
    item["engine_request"] = r.engine_request;
    item["engine_result"] = r.engine_result;
    item["engine_evidence"] = r.engine_evidence;
    item["engine_capability_state"] = r.engine_capability_state;
    item["engine_expected"] = r.engine_expected;
    item["engine_answer"] = r.engine_answer;
    item["engine_compare_kind"] = r.engine_compare_kind;
    item["engine_compare_detail"] = r.engine_compare_detail;
    item["engine_failure_kind"] = r.engine_failure_kind;
    item["oracle_source"] = r.oracle_source;
    if (r.test) {
        item["input"] = r.test->input;
        item["expected"] = r.test->expected;
        item["validation_method"] = r.test->validation_method;
    }
    return item;
}

void VerifyStream::open() {
    if (impl_->opened) return;
    impl_->reset_counts();
    impl_->completed_ids.clear();
    impl_->retained.clear();
    if (!impl_->opts.write_report) {
        impl_->opened = true;
        return;
    }
    std::error_code ec;
    fs::create_directories(impl_->reports_dir, ec);
    if (impl_->opts.resume && fs::exists(impl_->jsonl_path)) {
        repair_partial_trailing_line(impl_->jsonl_path);
        stream_jsonl(impl_->jsonl_path, [&](const json& rec, const std::string&) {
            const std::string id = rec_string(rec, "id");
            if (!id.empty()) impl_->completed_ids.insert(id);
            impl_->update_counts(rec);
        });
        impl_->jsonl.open(impl_->jsonl_path, std::ios::app);
    } else {
        impl_->jsonl.open(impl_->jsonl_path, std::ios::out | std::ios::trunc);
    }
    if (!impl_->jsonl) throw std::runtime_error("cannot open JSONL report " + impl_->jsonl_path.string());
    impl_->opened = true;
}

bool VerifyStream::completed(const std::string& id) const {
    return impl_->completed_ids.count(id) > 0;
}

void VerifyStream::add_result(const harness::TestResult& r) {
    add_result_json(result_record_json(r));
}

void VerifyStream::add_result_json(const nlohmann::json& record) {
    if (!impl_->opened) open();
    const std::string id = rec_string(record, "id");
    if (impl_->opts.resume && !id.empty() && impl_->completed_ids.count(id) > 0) {
        // Resume replay: already completed in an earlier run.
        return;
    }
    if (impl_->opts.write_report) {
        impl_->jsonl << record.dump() << "\n";
        impl_->jsonl.flush();
        if (!impl_->jsonl) throw std::runtime_error("failed while writing JSONL report");
    }
    if (!id.empty()) impl_->completed_ids.insert(id);
    impl_->update_counts(record);
    if (impl_->opts.keep_pass_payloads && rec_string(record, "status") == "pass")
        impl_->retained.push_back(record);
}

void VerifyStream::finalize() {
    if (!impl_->opened) open();
    if (!impl_->opts.write_report || impl_->finalized) return;
    impl_->jsonl.close();
    const Aggregates a = build_aggregates(impl_->jsonl_path);
    impl_->counts = a.counts;
    const json base = build_base_metadata(impl_->info, impl_->opts, a);

    // Final results JSON (streamed from the JSONL records).
    const fs::path json_tmp = impl_->json_path.string() + ".tmp";
    write_results_json_streaming(json_tmp, base, impl_->jsonl_path);
    replace_file(json_tmp, impl_->json_path);

    // Compact summary JSON.
    const fs::path summary_tmp = impl_->summary_path.string() + ".tmp";
    harness::write_text_atomic(summary_tmp.string(), base.dump(2) + "\n");
    replace_file(summary_tmp, impl_->summary_path);

    // Stream CSV directly from JSONL records.
    const fs::path csv_tmp = impl_->csv_path.string() + ".tmp";
    {
        std::ofstream os(csv_tmp, std::ios::binary | std::ios::trunc);
        if (!os) throw std::runtime_error("cannot open " + csv_tmp.string());
        os << "id,domain,category,difficulty,status,elapsed_ms,error,output,engine_backend,engine_route,engine_status,engine_request,engine_result,engine_evidence,engine_capability_state,engine_expected,engine_answer,engine_compare_kind,engine_compare_detail,engine_failure_kind\n";
        stream_jsonl(impl_->jsonl_path, [&](const json& rec, const std::string&) {
            std::ostringstream ms;
            ms << std::fixed << std::setprecision(4) << rec_double(rec, "elapsed_ms");
            os << csv_escape(rec_string(rec, "id")) << ","
               << csv_escape(rec_string(rec, "domain")) << ","
               << csv_escape(rec_string(rec, "category")) << ","
               << csv_escape(rec_string(rec, "difficulty")) << ","
               << csv_escape(rec_string(rec, "status")) << ","
               << ms.str() << ","
               << csv_escape(rec_string(rec, "error")) << ","
               << csv_escape(rec_string(rec, "output")) << ","
               << csv_escape(rec_string(rec, "engine_backend")) << ","
               << csv_escape(rec_string(rec, "engine_route")) << ","
               << csv_escape(rec_string(rec, "engine_status")) << ","
               << csv_escape(rec_string(rec, "engine_request")) << ","
               << csv_escape(rec_string(rec, "engine_result")) << ","
               << csv_escape(rec_string(rec, "engine_evidence")) << ","
               << csv_escape(rec_string(rec, "engine_capability_state")) << ","
               << csv_escape(rec_string(rec, "engine_expected")) << ","
               << csv_escape(rec_string(rec, "engine_answer")) << ","
               << csv_escape(rec_string(rec, "engine_compare_kind")) << ","
               << csv_escape(rec_string(rec, "engine_compare_detail")) << ","
               << csv_escape(rec_string(rec, "engine_failure_kind")) << "\n";
        });
        os.flush();
        if (!os) throw std::runtime_error("failed writing " + csv_tmp.string());
    }
    replace_file(csv_tmp, impl_->csv_path);

    // Markdown report streamed from JSONL (no full result array in RAM).
    const fs::path md_tmp = impl_->md_path.string() + ".tmp";
    write_markdown_streaming(md_tmp, impl_->info, impl_->opts, a, base);
    replace_file(md_tmp, impl_->md_path);

    if (impl_->opts.write_alias) {
        copy_file_atomic(impl_->json_path, impl_->reports_dir / "results.json");
        copy_file_atomic(impl_->csv_path, impl_->reports_dir / "results.csv");
        copy_file_atomic(impl_->md_path, impl_->reports_dir / "VERIFICATION_REPORT.md");
    }
    impl_->finalized = true;
}

const VerifyCounts& VerifyStream::counts() const {
    return impl_->counts;
}

std::string VerifyStream::jsonl_path() const {
    return impl_->jsonl_path.string();
}

std::string VerifyStream::report_json_path() const { return impl_->json_path.string(); }
std::string VerifyStream::report_csv_path() const { return impl_->csv_path.string(); }
std::string VerifyStream::report_md_path() const { return impl_->md_path.string(); }
std::string VerifyStream::summary_path() const { return impl_->summary_path.string(); }
const std::vector<nlohmann::json>& VerifyStream::retained_records() const {
    return impl_->retained;
}

void write_verify_reports(const EngineInfo& info,
                          const std::vector<harness::TestResult>& results,
                          const std::string& report_dir,
                          bool write_alias) {
    VerifyStreamOptions opts;
    opts.write_report = true;
    opts.write_alias = write_alias;
    opts.report_dir = report_dir;
    VerifyStream stream(info, opts);
    stream.open();
    for (const auto& r : results) stream.add_result(r);
    stream.finalize();
}

void write_verify_csv(const std::vector<harness::TestResult>& results,
                      const std::string& path) {
    std::ostringstream os;
    os << "id,domain,category,difficulty,status,elapsed_ms,error,output,engine_backend,engine_route,engine_status,engine_request,engine_result,engine_evidence,engine_capability_state,engine_expected,engine_answer,engine_compare_kind,engine_compare_detail,engine_failure_kind\n";
    for (const auto& r : results) {
        os << csv_escape(r.test ? r.test->id : "") << ","
           << csv_escape(r.test ? r.test->domain : "") << ","
           << csv_escape(r.test ? r.test->category : "") << ","
           << csv_escape(r.test ? r.test->difficulty : "") << ","
           << csv_escape(harness::status_name(r.status)) << ","
           << std::fixed << std::setprecision(4) << r.elapsed_ms << ","
           << csv_escape(r.error) << "," << csv_escape(r.output) << ","
           << csv_escape(r.engine_backend) << "," << csv_escape(r.engine_route) << ","
           << csv_escape(r.engine_status) << "," << csv_escape(r.engine_request) << ","
           << csv_escape(r.engine_result) << "," << csv_escape(r.engine_evidence) << ","
           << csv_escape(r.engine_capability_state) << "," << csv_escape(r.engine_expected) << ","
           << csv_escape(r.engine_answer) << "," << csv_escape(r.engine_compare_kind) << ","
           << csv_escape(r.engine_compare_detail) << "," << csv_escape(r.engine_failure_kind) << "\n";
    }
    harness::write_text_atomic(path, os.str());
}

} // namespace runner
