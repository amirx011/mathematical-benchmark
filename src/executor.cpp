// SPDX-License-Identifier: GPL-3.0-or-later
// Engine factory and internal worker entrypoint.
#include "execution.hpp"
#include "engine_plugin.hpp"
#include "executor_internal.hpp"

namespace execution {
using namespace detail;

bool create_engine(const harness::Config& cfg, EngineHandle& out, std::string& error) {
    out = EngineHandle();
    std::string manifest_path = cfg.manifest_path;
    if (!cfg.engine_lib.empty()) {
        std::shared_ptr<void> holder;
        auto eng = engine::load_engine_library(cfg.engine_lib, error, holder);
        if (!eng) return false;
        std::string hs_error;
        if (!eng->handshake(hs_error)) {
            error = "engine plugin handshake failed: " + hs_error;
            return false;
        }
        out.engine = eng;
        out.holder = holder;
        out.info.id = cfg.engine_explicit ? cfg.engine : eng->id();
        out.info.version = eng->version();
        out.info.bridge_version = eng->bridge_version();
        return true;
    }
    std::string cmd = cfg.cmd;
    if (cmd.empty() && cfg.engine == "sympy")
        cmd = "python3 adapters/sympy/adapter.py";
    if (cmd.empty()) {
        error = "External engine '" + cfg.engine + "' requires --cmd/--engine-cmd <command>";
        return false;
    }
    if (manifest_path.empty()) manifest_path = "adapters/" + cfg.engine + "/manifest.json";
    try {
        auto eng = std::make_shared<engine::SubprocessAdapter>(
            cfg.engine, cmd, manifest_path, std::string(), cfg.mem_limit_mb);
        if (!eng->handshake(error)) {
            error = "Engine handshake failed: " + error;
            return false;
        }
        out.info.id = cfg.engine;
        out.info.version = eng->version();
        out.info.bridge_version = eng->bridge_version();
        out.engine = eng;
        return true;
    } catch (const std::exception& e) {
        error = std::string("Engine adapter initialization failed: ") + e.what();
        return false;
    }
}

int run_internal_worker(const harness::Config& cfg) {
    if (cfg.worker_tests_path.empty() || cfg.worker_out_path.empty() ||
        cfg.worker_progress_path.empty()) {
        std::cerr << "Worker protocol paths are missing\n";
        return 3;
    }
    if (!apply_mem_limit(cfg.mem_limit_mb)) {
        std::cerr << "Worker failed to apply --mem-limit-mb\n";
        return 3;
    }
    std::vector<std::string> ids;
    {
        std::ifstream in(cfg.worker_tests_path);
        if (!in) {
            std::cerr << "Cannot read worker test list: " << cfg.worker_tests_path << "\n";
            return 3;
        }
        std::string line;
        while (std::getline(in, line)) {
            line = trim_copy(line);
            if (!line.empty()) ids.push_back(line);
        }
    }
    EngineHandle handle;
    std::string error;
    if (!create_engine(cfg, handle, error)) {
        std::cerr << "Worker engine initialization failed: " << error << "\n";
        return 3;
    }
    std::ofstream out(cfg.worker_out_path, std::ios::binary | std::ios::trunc);
    std::ofstream progress(cfg.worker_progress_path, std::ios::binary | std::ios::trunc);
    if (!out || !progress) {
        std::cerr << "Worker cannot open output files\n";
        return 3;
    }
    for (const auto& id : ids) {
        harness::CaseRef ref = harness::Registry::instance().find_ref_by_id(id);
        if (!ref.valid()) {
            std::cerr << "Worker received unknown test id: " << id << "\n";
            return 3;
        }
        progress << json{{"id", id}, {"started_ms", unix_ms_now()}}.dump() << "\n";
        progress.flush();
        if (!progress) return 4;
        harness::TestCase tc = ref.materialize();
        harness::TestResult r = runner::evaluate_case(tc, *handle.engine, cfg.timeout_ms);
        out << runner::result_record_json(r).dump() << "\n";
        out.flush();
        if (!out) return 4;
    }
    return 0;
}

} // namespace execution
