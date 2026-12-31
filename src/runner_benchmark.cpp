// SPDX-License-Identifier: GPL-3.0-or-later
// Benchmark mode execution and statistics.
#include "runner.hpp"
#include "answer_compare.hpp"
#include "runner_internal.hpp"

namespace runner {
using namespace detail;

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
