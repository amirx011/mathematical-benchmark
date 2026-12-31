// SPDX-License-Identifier: GPL-3.0-or-later
// Report aggregation and summary/markdown writers.
#include "report_internal.hpp"

namespace runner {
namespace detail {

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


} // namespace detail
} // namespace runner
