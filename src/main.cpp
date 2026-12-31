// SPDX-License-Identifier: GPL-3.0-or-later
#include "execution.hpp"
#include "runner.hpp"

#include <gsl/gsl_errno.h>

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

void register_algebra_a1a4();
void register_algebra_a5a6();
void register_algebra_a7a8();
void register_algebra_ext();
void register_algebra_extensions();
void register_ode_b1();
void register_ode_b2();
void register_ode_b3();
void register_ode_b4();
void register_ode_b5();
void register_ode_b6();
void register_ode_b7();
void register_ode_ext();
void register_ode_extensions();
void register_geometry_c1c2();
void register_geometry_c3c4();
void register_geometry_c5c7();
void register_geometry_ext();
void register_geometry_extensions();
void register_la_d1d2();
void register_la_d3d4();
void register_la_d5d6();
void register_la_d7d8();
void register_la_ext();
void register_la_extensions();
void register_calculus_suite();
void register_statistics_suite();
void register_multivariable_calculus_suite();
void register_discrete_suite();
void register_complex_analysis_suite();
void register_pde_suite();
void register_numerical_suite();
void register_adversarial_suite();

namespace {

void print_help() {
    std::cout << "Mathematical Benchmark multi-engine mathematical verification & benchmark suite\n\n"
              << "Usage: ./build/mathematical_benchmark [options]\n\n"
              << "Modes:\n"
              << "  --mode <verify|bench>  Execution mode (default: verify)\n"
              << "  --engine <id>          Engine id (default: sympy)\n"
              << "  --cmd <command>        External engine adapter command (subprocess JSONL)\n"
              << "  --engine-cmd <cmd>     Alias for --cmd\n"
              << "  --engine-lib <path>    Load a native engine plugin shared library (mb_create_engine)\n"
              << "  --manifest <path>      Capability manifest path (default: adapters/<engine>/manifest.json)\n"
              << "  --warmup <N>           Benchmark warm-up iterations (default: 3)\n"
              << "  --iters <N>            Maximum benchmark iterations (default: adaptive up to 1000)\n"
              << "  --min-time-ms <ms>     Adaptive benchmark minimum timed duration per case (default: 200)\n"
              << "  --no-adaptive-benchmark  Run exactly --iters timed iterations per benchmark case\n"
              << "  --filter <regex>       Filter tests by ID/domain/category/description\n"
              << "  --output <path>        Benchmark JSON output path (or custom report path)\n\n"
              << "Selection:\n"
              << "  --domain <name>        Filter: algebra|ode|geometry|linear_algebra\n"
              << "  --category <prefix>    Filter by category prefix (e.g. A1, B2, C4, D7)\n"
              << "  --test <id>            Run a single test ID (e.g. ALG-0001)\n"
              << "  --shard <k/M>          Run deterministic shard k of M (1-based)\n"
              << "  --list                 List registered tests and exit\n"
              << "  --profile <name>       Filter by cost profile: full|fast|ci|heavy|stress|micro\n"
              << "  --cost-class <list>    Filter by comma-separated cost classes: micro,standard,heavy,stress\n"
              << "  --oracle-mode <mode>   Oracle cache mode: live (default)|record|replay\n"
              << "  --oracle-cache <path>  Oracle cache path (default: <report-dir>/reports/oracle_cache.jsonl)\n"
              << "  --seed <uint64>        Override deterministic RNG seed\n\n"
              << "Execution (verify):\n"
              << "  --jobs <N>             Independent worker processes (default: 1)\n"
              << "  --resume               Reuse completed test IDs from existing JSONL report\n"
              << "  --mem-limit-mb <MB>    RLIMIT_AS / engine memory cap (0 = unlimited)\n"
              << "  --timeout-ms <ms>      Per-test engine timeout (default: 5000)\n"
              << "  --keep-pass-payloads   Retain completed result records in memory\n\n"
              << "Reporting:\n"
              << "  --emit-datasets        Write JSON datasets to --dataset-dir\n"
              << "  --no-emit-datasets     Do not refresh JSON datasets on this run\n"
              << "  --dataset-dir <dir>    Dataset output directory (default: datasets)\n"
              << "  --report-dir <dir>     Report root directory (default: current directory)\n"
              << "  --no-report            Skip report file generation\n"
              << "  --write-alias          Also write unsuffixed results.json/results.csv/VERIFICATION_REPORT.md\n"
              << "  --quiet                Only print final summary\n"
              << "  --verbose              Print one line per test\n"
              << "  --abs-tol <value>      Override oracle absolute tolerance\n"
              << "  --rel-tol <value>      Override oracle relative tolerance\n"
              << "  --help                 Show this help\n";
}

bool parse_u64(const std::string& s, uint64_t& out) {
    try {
        size_t pos = 0;
        unsigned long long v = std::stoull(s, &pos, 10);
        if (pos != s.size()) return false;
        out = static_cast<uint64_t>(v);
        return true;
    } catch (...) {
        return false;
    }
}

bool parse_ll(const std::string& s, long long& out) {
    try {
        size_t pos = 0;
        long long v = std::stoll(s, &pos, 10);
        if (pos != s.size()) return false;
        out = v;
        return true;
    } catch (...) {
        return false;
    }
}

bool parse_shard(const std::string& s, int& index, int& total) {
    const size_t slash = s.find('/');
    if (slash == std::string::npos || s.find('/', slash + 1) != std::string::npos)
        return false;
    long long k = 0, m = 0;
    if (!parse_ll(s.substr(0, slash), k) || !parse_ll(s.substr(slash + 1), m))
        return false;
    if (m < 1 || k < 1 || k > m || m > 1000000) return false;
    index = static_cast<int>(k - 1);
    total = static_cast<int>(m);
    return true;
}

bool parse_tolerance(const std::string& s, harness::Real& out) {
    try {
        size_t pos = 0;
        long double v = std::stold(s, &pos);
        if (pos != s.size() || !std::isfinite(v) || v < 0.0L) return false;
        out = static_cast<harness::Real>(v);
        return true;
    } catch (...) {
        return false;
    }
}

bool load_resume_metadata(const std::string& report_dir, const std::string& engine_id) {
    namespace fs = std::filesystem;
    std::error_code ec;
    const fs::path reports = fs::path(report_dir) / "reports";
    const fs::path summary = reports / ("summary." + engine_id + ".json");
    if (!fs::exists(summary, ec)) return false;
    const fs::path jsonl = reports / ("results." + engine_id + ".jsonl");
    if (fs::exists(jsonl, ec)) {
        auto sum_time = fs::last_write_time(summary, ec);
        auto jsonl_time = fs::last_write_time(jsonl, ec);
        if (!ec && sum_time < jsonl_time) return false;
    }
    try {
        std::ifstream in(summary);
        if (!in) return false;
        nlohmann::json j;
        in >> j;
        if (!j.is_object()) return false;
        bool loaded = false;
        if (j.contains("generated_at") && j["generated_at"].is_string() &&
            !j["generated_at"].get<std::string>().empty()) {
            harness::config().generated_at = j["generated_at"].get<std::string>();
            loaded = true;
        }
        if (j.contains("run_id") && j["run_id"].is_string() &&
            !j["run_id"].get<std::string>().empty()) {
            harness::config().run_id = j["run_id"].get<std::string>();
            loaded = true;
        }
        return loaded;
    } catch (...) {
        return false;
    }
}

} // namespace

int main(int argc, char** argv) {
    gsl_set_error_handler_off();
    auto& cfg = harness::config();
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto need_value = [&](const std::string& opt) -> std::string {
            if (i + 1 >= argc) {
                std::cerr << "Missing value for " << opt << "\n";
                std::exit(2);
            }
            return argv[++i];
        };
        if (arg == "--help" || arg == "-h") {
            print_help();
            return 0;
        } else if (arg == "--mode") {
            cfg.mode = need_value(arg);
            if (cfg.mode != "verify" && cfg.mode != "bench") {
                std::cerr << "Invalid --mode value (expected verify or bench): " << cfg.mode << "\n";
                return 2;
            }
        } else if (arg == "--engine") {
            cfg.engine = need_value(arg);
            cfg.engine_explicit = true;
        } else if (arg == "--cmd" || arg == "--engine-cmd") {
            cfg.cmd = need_value(arg);
        } else if (arg == "--engine-lib") {
            cfg.engine_lib = need_value(arg);
        } else if (arg == "--write-alias") {
            cfg.write_alias = true;
        } else if (arg == "--manifest") {
            cfg.manifest_path = need_value(arg);
        } else if (arg == "--warmup") {
            if (!parse_ll(need_value(arg), cfg.warmup) || cfg.warmup < 0) {
                std::cerr << "Invalid --warmup value\n";
                return 2;
            }
        } else if (arg == "--iters") {
            if (!parse_ll(need_value(arg), cfg.iters) || cfg.iters < 1) {
                std::cerr << "Invalid --iters value\n";
                return 2;
            }
        } else if (arg == "--min-time-ms") {
            if (!parse_ll(need_value(arg), cfg.min_time_ms) || cfg.min_time_ms < 0) {
                std::cerr << "Invalid --min-time-ms value\n";
                return 2;
            }
        } else if (arg == "--adaptive-benchmark") {
            cfg.adaptive_benchmark = true;
        } else if (arg == "--no-adaptive-benchmark") {
            cfg.adaptive_benchmark = false;
        } else if (arg == "--filter") {
            cfg.filter = need_value(arg);
        } else if (arg == "--output") {
            cfg.output_path = need_value(arg);
        } else if (arg == "--domain") {
            cfg.selector_domain = need_value(arg);
        } else if (arg == "--category") {
            cfg.selector_category = need_value(arg);
        } else if (arg == "--test") {
            cfg.selector_test = need_value(arg);
        } else if (arg == "--shard") {
            int idx = 0, total = 1;
            if (!parse_shard(need_value(arg), idx, total)) {
                std::cerr << "Invalid --shard value (expected k/M with 1 <= k <= M)\n";
                return 2;
            }
            cfg.shard_index = idx;
            cfg.shard_total = total;
        } else if (arg == "--seed") {
            uint64_t s = 0;
            if (!parse_u64(need_value(arg), s)) {
                std::cerr << "Invalid --seed value\n";
                return 2;
            }
            cfg.seed = s;
        } else if (arg == "--list") {
            cfg.list_only = true;
        } else if (arg == "--profile") {
            cfg.profile = need_value(arg);
            if (harness::profile_cost_classes(cfg.profile).empty()) {
                std::cerr << "Invalid --profile value: " << cfg.profile << "\n";
                return 2;
            }
        } else if (arg == "--cost-class") {
            cfg.cost_class = need_value(arg);
            auto classes = harness::split_csv_list(cfg.cost_class);
            if (classes.empty()) {
                std::cerr << "Invalid --cost-class value (expected comma-separated classes)\n";
                return 2;
            }
            for (const auto& c : classes) {
                if (!harness::valid_cost_class(c)) {
                    std::cerr << "Invalid cost class: " << c << "\n";
                    return 2;
                }
            }
        } else if (arg == "--oracle-mode") {
            cfg.oracle_mode = need_value(arg);
            if (cfg.oracle_mode != "live" && cfg.oracle_mode != "record" &&
                cfg.oracle_mode != "replay") {
                std::cerr << "Invalid --oracle-mode value (expected live, record or replay)\n";
                return 2;
            }
        } else if (arg == "--oracle-cache" || arg == "--oracle-cache-path") {
            cfg.oracle_cache_path = need_value(arg);
        } else if (arg == "--emit-datasets") {
            cfg.emit_datasets = true;
            cfg.no_emit_datasets = false;
        } else if (arg == "--no-emit-datasets") {
            cfg.no_emit_datasets = true;
            cfg.emit_datasets = false;
        } else if (arg == "--dataset-dir") {
            cfg.dataset_dir = need_value(arg);
        } else if (arg == "--report-dir") {
            cfg.report_dir = need_value(arg);
        } else if (arg == "--no-report") {
            cfg.write_report = false;
        } else if (arg == "--quiet") {
            cfg.verbose = false;
        } else if (arg == "--verbose") {
            cfg.verbose = true;
        } else if (arg == "--jobs") {
            long long v = 0;
            if (!parse_ll(need_value(arg), v) || v < 1 || v > 4096) {
                std::cerr << "Invalid --jobs value\n";
                return 2;
            }
            cfg.jobs = static_cast<int>(v);
        } else if (arg == "--resume") {
            cfg.resume = true;
        } else if (arg == "--keep-pass-payloads") {
            cfg.keep_pass_payloads = true;
        } else if (arg == "--mem-limit-mb") {
            if (!parse_ll(need_value(arg), cfg.mem_limit_mb) || cfg.mem_limit_mb < 0) {
                std::cerr << "Invalid --mem-limit-mb value\n";
                return 2;
            }
        } else if (arg == "--internal-worker") {
            cfg.internal_worker = true;
        } else if (arg == "--worker-tests") {
            cfg.worker_tests_path = need_value(arg);
        } else if (arg == "--worker-out") {
            cfg.worker_out_path = need_value(arg);
        } else if (arg == "--worker-progress") {
            cfg.worker_progress_path = need_value(arg);
        } else if (arg == "--abs-tol") {
            harness::Real v = 0;
            if (!parse_tolerance(need_value(arg), v)) {
                std::cerr << "Invalid --abs-tol value (expected a finite non-negative number)\n";
                return 2;
            }
            cfg.abs_tol = v;
            cfg.abs_tol_override = true;
        } else if (arg == "--rel-tol") {
            harness::Real v = 0;
            if (!parse_tolerance(need_value(arg), v)) {
                std::cerr << "Invalid --rel-tol value (expected a finite non-negative number)\n";
                return 2;
            }
            cfg.rel_tol = v;
            cfg.rel_tol_override = true;
        } else if (arg == "--timeout-ms") {
            if (!parse_ll(need_value(arg), cfg.timeout_ms) || cfg.timeout_ms < 0) {
                std::cerr << "Invalid --timeout-ms value\n";
                return 2;
            }
        } else {
            std::cerr << "Unknown option: " << arg << "\n";
            print_help();
            return 2;
        }
    }

    if (cfg.oracle_mode != "live" && cfg.oracle_cache_path.empty())
        cfg.oracle_cache_path = cfg.report_dir + "/reports/oracle_cache.jsonl";
    if (!cfg.internal_worker) {
        cfg.generated_at = harness::iso8601_utc_now();
        cfg.run_id = harness::make_run_id();
    }
    const bool emit_datasets =
        !cfg.internal_worker && !cfg.list_only && cfg.mode == "verify" &&
        (cfg.emit_datasets || (cfg.write_report && !cfg.no_emit_datasets)) &&
        cfg.shard_total == 1;

    try {
        register_algebra_a1a4();
        register_algebra_a5a6();
        register_algebra_a7a8();
        register_algebra_ext();
        register_algebra_extensions();
        register_ode_b1();
        register_ode_b2();
        register_ode_b3();
        register_ode_b4();
        register_ode_b5();
        register_ode_b6();
        register_ode_b7();
        register_ode_ext();
        register_ode_extensions();
        register_geometry_c1c2();
        register_geometry_c3c4();
        register_geometry_c5c7();
        register_geometry_ext();
        register_geometry_extensions();
        register_la_d1d2();
        register_la_d3d4();
        register_la_d5d6();
        register_la_d7d8();
        register_la_ext();
        register_la_extensions();
        register_calculus_suite();
        register_statistics_suite();
        register_multivariable_calculus_suite();
        register_discrete_suite();
        register_complex_analysis_suite();
        register_pde_suite();
        register_numerical_suite();
        register_adversarial_suite();
        harness::validate_registry();
    } catch (const std::exception& e) {
        std::cerr << "Registry validation failed: " << e.what() << "\n";
        return 1;
    }

    if (cfg.internal_worker) {
        return execution::run_internal_worker(cfg);
    }

    const auto& registry = harness::Registry::instance();
    const int all_count = registry.test_count();

    if (cfg.list_only) {
        std::map<std::string, int> domain_counts;
        for (const auto& fam : registry.families()) {
            for (int i = 0; i < fam.count; ++i) {
                harness::CaseRef ref{&fam, i, fam.id_for(i)};
                if (!harness::matches_ref(ref, cfg)) continue;
                const harness::TestHeader h = ref.header();
                domain_counts[h.domain]++;
                if (cfg.verbose) {
                    std::cout << h.id << " | " << h.domain << " | " << h.category
                              << " | " << h.difficulty << " | " << h.description << "\n";
                }
            }
        }
        if (!cfg.verbose) {
            for (const auto& kv : domain_counts) {
                std::cout << kv.first << ": " << kv.second << "\n";
            }
        }
        std::cout << "total: " << all_count << " registered tests\n";
        return 0;
    }

    std::vector<harness::CaseRef> matched_cases;
    for (const auto& fam : registry.families()) {
        for (int i = 0; i < fam.count; ++i) {
            harness::CaseRef ref{&fam, i, fam.id_for(i)};
            if (harness::matches_ref(ref, cfg)) matched_cases.push_back(std::move(ref));
        }
    }
    std::vector<harness::CaseRef> selected_cases;
    if (cfg.shard_total <= 1) {
        selected_cases = matched_cases;
    } else {
        for (size_t i = 0; i < matched_cases.size(); ++i) {
            if (static_cast<int>(i % static_cast<size_t>(cfg.shard_total)) ==
                cfg.shard_index)
                selected_cases.push_back(matched_cases[i]);
        }
    }
    const int selected = static_cast<int>(selected_cases.size());
    if (selected == 0) {
        std::cerr << "No tests matched the selector.\n";
        return 2;
    }

    execution::EngineHandle handle;
    std::string engine_error;
    if (!execution::create_engine(cfg, handle, engine_error)) {
        std::cerr << engine_error << "\n";
        return 2;
    }
    const runner::EngineInfo info = handle.info;
    if (cfg.resume) load_resume_metadata(cfg.report_dir, info.id);

    try {
        if (emit_datasets) {
            std::filesystem::create_directories(cfg.dataset_dir);
            harness::write_datasets(cfg.dataset_dir);
        }
    } catch (const std::exception& e) {
        std::cerr << "Dataset generation failed: " << e.what() << "\n";
        return 2;
    }

    if (cfg.mode == "bench") {
        if (!handle.engine) {
            std::cerr << "Engine handle is not available for benchmark mode\n";
            return 2;
        }
        nlohmann::json bench = runner::run_benchmark(*handle.engine, selected_cases, cfg);
        const auto& ov = bench["overall"];
        std::cout << "Benchmark: " << selected << " selected, "
                  << bench.value("benchmarked_cases", 0) << " benchmarked, "
                  << bench.value("skipped_cases", 0) << " skipped | engine="
                  << info.id << " | warmup=" << cfg.warmup << " iters=" << cfg.iters
                  << " | p50_ms=" << ov.value("p50_ms", 0.0)
                  << " | p95_ms=" << ov.value("p95_ms", 0.0)
                  << " | ops_per_sec=" << ov.value("ops_per_sec", 0.0)
                  << " | peak_rss_kb=" << bench.value("peak_rss_kb", 0.0) << "\n";
        return 0;
    }

    if (cfg.verbose) {
        std::cout << "Running " << selected << " selected tests out of " << all_count
                  << " (engine=" << info.id << ", jobs=" << cfg.jobs << ")\n";
    }

    // Verification runs execute in isolated worker processes; the parent only
    // orchestrates streaming ingestion and report finalization.
    handle.engine.reset();
    handle.holder.reset();

    runner::VerifyStreamOptions opts;
    opts.write_report = cfg.write_report;
    opts.write_alias = cfg.write_alias;
    opts.keep_pass_payloads = cfg.keep_pass_payloads;
    opts.resume = cfg.resume;
    opts.report_dir = cfg.report_dir;

    execution::VerifyRunResult vr;
    try {
        runner::VerifyStream stream(info, opts);
        vr = execution::run_verify(info, selected_cases, cfg, argc, argv, stream);
        if (!vr.fatal && !vr.interrupted && cfg.write_report && !cfg.output_path.empty()) {
            const std::string src = stream.report_json_path();
            const auto parent = std::filesystem::path(cfg.output_path).parent_path();
            std::error_code ec;
            if (!parent.empty()) std::filesystem::create_directories(parent, ec);
            if (ec)
                throw std::runtime_error("cannot create --output directory: " + ec.message());
            const std::string tmp =
                cfg.output_path + ".tmp." + harness::make_run_id();
            std::filesystem::copy_file(
                src, tmp, std::filesystem::copy_options::overwrite_existing, ec);
            if (ec)
                throw std::runtime_error("cannot copy report to --output: " + ec.message());
            std::filesystem::rename(tmp, cfg.output_path, ec);
            if (ec) {
                std::error_code ignored;
                std::filesystem::remove(tmp, ignored);
                throw std::runtime_error("cannot install --output report: " + ec.message());
            }
        }
    } catch (const std::exception& e) {
        std::cerr << "Verification/report generation failed: " << e.what() << "\n";
        return 2;
    }

    if (vr.fatal) {
        std::cerr << "Verification failed: " << vr.error << "\n";
        return vr.exit_code ? vr.exit_code : 2;
    }
    if (vr.interrupted) {
        std::cerr << "Interrupted after " << vr.counts.total
                  << " recorded result(s); rerun with --resume to continue.\n";
        return 130;
    }

    const auto& counts = vr.counts;
    auto count_of = [&](const std::string& s) {
        auto it = counts.status_counts.find(s);
        return it == counts.status_counts.end() ? 0 : it->second;
    };
    std::cout << "Selected: " << selected
              << " | pass: " << count_of("pass")
              << " | FAIL: " << count_of("FAIL")
              << " | not supported: " << count_of("not supported")
              << " | wrong engine answer: " << count_of("wrong engine answer")
              << " | ERROR: " << count_of("ERROR")
              << " | TIMEOUT: " << count_of("TIMEOUT")
              << " | INVALID_TEST: " << count_of("INVALID_TEST")
              << " | Crash: " << count_of("Crash")
              << " | OOM: " << count_of("OOM") << "\n";
    if (vr.resumed_skipped > 0 || !cfg.resume) {
        std::cout << "Executed: " << vr.executed
                  << " | resumed skipped: " << vr.resumed_skipped << "\n";
    }
    std::cout << "Engine: " << info.id << " " << info.version;
    if (!info.bridge_version.empty()) std::cout << " | bridge: " << info.bridge_version;
    std::cout << "\n";
    std::cout << "Backends:";
    for (const auto& kv : counts.backend_counts) {
        std::cout << " " << (kv.first.empty() ? "unknown" : kv.first) << "=" << kv.second;
    }
    std::cout << "\n";
    if (cfg.write_report || emit_datasets) {
        std::cout << "Run ID: " << cfg.run_id << " | generated_at: " << cfg.generated_at << "\n";
        if (cfg.write_report) {
            std::cout << "Reports updated: " << cfg.report_dir << "/reports/results."
                      << info.id << ".jsonl, results." << info.id << ".json, results."
                      << info.id << ".csv, summary." << info.id << ".json, VERIFICATION_REPORT."
                      << info.id << ".md";
            if (cfg.write_alias)
                std::cout << " (plus results.json / results.csv / VERIFICATION_REPORT.md)";
            std::cout << "\n";
        }
        if (emit_datasets) {
            std::cout << "Datasets updated: " << cfg.dataset_dir << "/*.json\n";
        }
    }
    return harness::exit_code_for(selected, counts.hard_failures);
}
