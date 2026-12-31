// SPDX-License-Identifier: GPL-3.0-or-later
// Isolated worker-process verification orchestrator.
#include "execution.hpp"
#include "executor_internal.hpp"

namespace execution {
using namespace detail;

VerifyRunResult run_verify(const runner::EngineInfo& info,
                           const std::vector<harness::CaseRef>& selected_cases,
                           const harness::Config& cfg,
                           int argc, char** argv,
                           runner::VerifyStream& stream) {
    VerifyRunResult result;
    stream.open();

    std::vector<harness::CaseRef> remaining;
    remaining.reserve(selected_cases.size());
    for (const auto& ref : selected_cases) {
        if (stream.completed(ref.id)) {
            ++result.resumed_skipped;
            continue;
        }
        remaining.push_back(ref);
    }
    if (remaining.empty()) {
        try {
            stream.finalize();
        } catch (const std::exception& e) {
            result.fatal = true;
            result.exit_code = 2;
            result.error = std::string("Report finalization failed: ") + e.what();
            return result;
        }
        result.counts = stream.counts();
        result.exit_code = 0;
        return result;
    }

    std::unordered_map<std::string, harness::CaseRef> by_id;
    for (const auto& ref : selected_cases) by_id[ref.id] = ref;

    const int jobs = std::max(1, cfg.jobs);
    const int active_slots = std::min<int>(jobs, static_cast<int>(remaining.size()));
    std::vector<WorkerSlot> slots(static_cast<size_t>(active_slots));
    for (int i = 0; i < active_slots; ++i) slots[static_cast<size_t>(i)].index = i;
    for (size_t i = 0; i < remaining.size(); ++i) {
        slots[i % static_cast<size_t>(active_slots)].all_ids.push_back(remaining[i].id);
    }

    fs::path temp_root = fs::temp_directory_path();
    std::string run_tag = cfg.run_id.empty() ? harness::make_run_id() : cfg.run_id;
    WorkerDir worker_dir;
    worker_dir.path = temp_root / ("mb-workers-" + run_tag);
    std::error_code ec;
    fs::create_directories(worker_dir.path, ec);
    if (ec) {
        result.fatal = true;
        result.exit_code = 2;
        result.error = "cannot create worker temp directory: " + ec.message();
        return result;
    }

    std::string self_exe = "/proc/self/exe";
    if (!fs::exists(self_exe)) self_exe = argv[0];
    std::vector<std::string> base_args;
    for (int i = 1; i < argc; ++i) base_args.emplace_back(argv[i]);

    auto spawn_slot = [&](WorkerSlot& slot, const std::vector<std::string>& pending) -> bool {
        if (pending.empty()) {
            slot.active = false;
            return true;
        }
        ++slot.generation;
        const std::string stem =
            "w" + std::to_string(slot.index) + "_g" + std::to_string(slot.generation);
        slot.tests_path = (worker_dir.path / (stem + ".tests")).string();
        slot.out_path = (worker_dir.path / (stem + ".jsonl")).string();
        slot.progress_path = (worker_dir.path / (stem + ".progress")).string();
        {
            std::ofstream tf(slot.tests_path, std::ios::binary | std::ios::trunc);
            if (!tf) return false;
            for (const auto& id : pending) tf << id << "\n";
            if (!tf) return false;
        }
        close_tail_fd(slot.out_fd);
        close_tail_fd(slot.progress_fd);
        slot.out_offset = 0;
        slot.progress_offset = 0;
        slot.out_pending.clear();
        slot.progress_pending.clear();
        slot.current_id.clear();
        slot.current_started_ms = 0;
        slot.spawned_ms = unix_ms_now();
        slot.records_added = 0;
        slot.malformed_lines = 0;

        std::vector<std::string> args = base_args;
        args.push_back("--internal-worker");
        args.push_back("--worker-tests");
        args.push_back(slot.tests_path);
        args.push_back("--worker-out");
        args.push_back(slot.out_path);
        args.push_back("--worker-progress");
        args.push_back(slot.progress_path);
        std::vector<char*> cargv;
        cargv.reserve(args.size() + 2);
        cargv.push_back(const_cast<char*>(self_exe.c_str()));
        for (auto& arg : args) cargv.push_back(const_cast<char*>(arg.c_str()));
        cargv.push_back(nullptr);

        pid_t child = fork();
        if (child < 0) return false;
        if (child == 0) {
            setpgid(0, 0);
            apply_mem_limit(cfg.mem_limit_mb);
            int devnull = open("/dev/null", O_RDONLY);
            if (devnull >= 0) {
                dup2(devnull, STDIN_FILENO);
                if (devnull > STDERR_FILENO) close(devnull);
            }
            execv(self_exe.c_str(), cargv.data());
            _exit(127);
        }
        setpgid(child, child);
        slot.active = true;
        slot.pid = child;
        slot.pgid = child;
        slot.exit_status = 0;
        return true;
    };

    auto start_restart_or_finish = [&](WorkerSlot& slot) -> bool {
        std::vector<std::string> pending;
        for (const auto& id : slot.all_ids)
            if (!stream.completed(id)) pending.push_back(id);
        if (pending.empty()) {
            slot.active = false;
            slot.pid = -1;
            slot.pgid = -1;
            return true;
        }
        return spawn_slot(slot, pending);
    };

    auto add_worker_record = [&](const std::string& line, WorkerSlot& slot) -> bool {
        json rec;
        try {
            rec = json::parse(line);
        } catch (const std::exception&) {
            ++slot.malformed_lines;
            return true; // ignore malformed line; worker exit path reports it
        }
        if (!rec.is_object()) {
            ++slot.malformed_lines;
            return true;
        }
        const std::string id = rec.value("id", std::string());
        if (id.empty()) {
            ++slot.malformed_lines;
            return true;
        }
        if (stream.completed(id)) return true;
        try {
            stream.add_result_json(rec);
        } catch (const std::exception& e) {
            result.fatal = true;
            result.exit_code = 2;
            result.error = std::string("Failed to record result: ") + e.what();
            return false;
        }
        ++slot.records_added;
        slot.silent_restart_attempts = 0;
        ++result.executed;
        if (cfg.verbose) {
            const auto& c = stream.counts();
            int total_display = std::max<int>(
                static_cast<int>(selected_cases.size()), c.total);
            std::cout << "[" << c.total << "/" << total_display << "] " << id << " "
                      << rec.value("status", std::string("ERROR")) << " ("
                      << std::fixed << std::setprecision(2)
                      << rec.value("elapsed_ms", 0.0) << " ms)";
            const std::string st = rec.value("status", std::string());
            if (st != "pass") {
                std::cout << " [" << rec.value("engine_backend", std::string())
                          << "/" << rec.value("engine_route", std::string()) << "]";
                const std::string err = rec.value("error", std::string());
                if (!err.empty()) std::cout << " : " << err;
            }
            std::cout << "\n";
        }
        return true;
    };

    auto drain_slot_results = [&](WorkerSlot& slot) -> bool {
        bool ok = true;
        drain_file_lines(slot.out_fd, slot.out_path, slot.out_offset,
                         slot.out_pending, [&](const std::string& line) {
                             if (ok) ok = add_worker_record(line, slot);
                         });
        return ok;
    };

    auto drain_slot_progress = [&](WorkerSlot& slot) {
        drain_file_lines(slot.progress_fd, slot.progress_path, slot.progress_offset,
                         slot.progress_pending, [&](const std::string& line) {
                             try {
                                 json p = json::parse(line);
                                 if (!p.is_object()) return;
                                 std::string id = p.value("id", std::string());
                                 long long started = p.value("started_ms", 0LL);
                                 if (!id.empty()) {
                                     slot.current_id = id;
                                     slot.current_started_ms = started;
                                 }
                             } catch (const std::exception&) {
                                 return;
                             }
                         });
    };

    auto mark_failure = [&](const std::string& id, harness::Status status,
                            const std::string& error, double elapsed_ms) -> bool {
        if (id.empty() || stream.completed(id)) return true;
        json rec = failure_record_json(id, status, error, elapsed_ms);
        try {
            stream.add_result_json(rec);
        } catch (const std::exception& e) {
            result.fatal = true;
            result.exit_code = 2;
            result.error = std::string("Failed to record failure: ") + e.what();
            return false;
        }
        ++result.executed;
        if (cfg.verbose) {
            const auto& c = stream.counts();
            int total_display = std::max<int>(
                static_cast<int>(selected_cases.size()), c.total);
            std::cout << "[" << c.total << "/" << total_display << "] " << id << " "
                      << harness::status_name(status) << " (" << std::fixed
                      << std::setprecision(2) << elapsed_ms << " ms) [none/none] : "
                      << error << "\n";
        }
        return true;
    };

    // Install graceful interrupt handlers so the canonical JSONL is closed
    // cleanly and resume can continue from the last completed line.
    struct sigaction old_int {};
    struct sigaction old_term {};
    struct sigaction sa {};
    sa.sa_handler = handle_stop_signal;
    sigemptyset(&sa.sa_mask);
    sa.sa_flags = 0;
    sigaction(SIGINT, &sa, &old_int);
    sigaction(SIGTERM, &sa, &old_term);
    g_stop_requested = 0;

    bool fatal = false;
    for (WorkerSlot& slot : slots) {
        std::vector<std::string> pending;
        for (const auto& id : slot.all_ids)
            if (!stream.completed(id)) pending.push_back(id);
        if (!spawn_slot(slot, pending)) {
            result.fatal = true;
            result.exit_code = 2;
            result.error = "failed to spawn worker process";
            fatal = true;
            break;
        }
    }

    const long long timeout_ms = std::max(0LL, cfg.timeout_ms);
    const long long timeout_grace_ms = 500;
    const long long startup_limit_ms =
        std::max<long long>(30000, timeout_ms > 0 ? timeout_ms + 10000 : 30000);

    while (!fatal) {
        if (g_stop_requested) {
            for (WorkerSlot& slot : slots) {
                if (!slot.active) continue;
                kill_process_tree(slot.pid, slot.pgid);
                int st = 0;
                bool reaped = false;
                reap_pid(slot.pid, st, reaped);
                drain_slot_results(slot);
                close_tail_fd(slot.out_fd);
                close_tail_fd(slot.progress_fd);
                slot.active = false;
                slot.pid = -1;
                slot.pgid = -1;
            }
            result.interrupted = true;
            result.exit_code = 130;
            result.counts = stream.counts();
            break;
        }
        bool any_active = false;
        for (WorkerSlot& slot : slots) {
            if (!slot.active) continue;
            any_active = true;
            if (!drain_slot_results(slot)) {
                fatal = true;
                break;
            }
            drain_slot_progress(slot);

            int status = 0;
            pid_t w = waitpid(slot.pid, &status, WNOHANG);
            if (w == slot.pid) {
                // Final drain after exit to capture any result written just
                // before the process terminated.
                if (!drain_slot_results(slot)) {
                    fatal = true;
                    break;
                }
                drain_slot_progress(slot);
                close_tail_fd(slot.out_fd);
                close_tail_fd(slot.progress_fd);
                slot.active = false;
                slot.pid = -1;
                slot.pgid = -1;
                slot.exit_status = status;

                std::vector<std::string> pending;
                for (const auto& id : slot.all_ids)
                    if (!stream.completed(id)) pending.push_back(id);
                if (pending.empty()) continue;

                // A worker that exits cleanly without producing any valid
                // record (for example because it keeps emitting malformed
                // JSON) must not respawn forever.
                if (WIFEXITED(slot.exit_status) && WEXITSTATUS(slot.exit_status) == 0 &&
                    slot.records_added == 0) {
                    constexpr int kMaxSilentRestartAttempts = 4;
                    ++slot.silent_restart_attempts;
                    if (slot.silent_restart_attempts >= kMaxSilentRestartAttempts) {
                        const std::string msg =
                            slot.malformed_lines > 0
                                ? "worker repeatedly emitted malformed JSON and exited without producing results"
                                : "worker repeatedly exited without producing results";
                        bool allMarked = true;
                        for (const auto& id : pending) {
                            if (stream.completed(id)) continue;
                            if (!mark_failure(id, harness::Status::CRASH, msg, 0.0)) {
                                allMarked = false;
                                break;
                            }
                        }
                        if (!allMarked) {
                            fatal = true;
                            break;
                        }
                        slot.active = false;
                        slot.pid = -1;
                        slot.pgid = -1;
                        continue;
                    }
                }

                // Identify the in-flight test (or the first pending test if
                // the worker died before writing progress).
                std::string failed_id = slot.current_id;
                if (failed_id.empty() || stream.completed(failed_id))
                    failed_id = pending.front();
                harness::Status st = harness::Status::CRASH;
                std::string detail;
                double elapsed_ms = 0.0;
                if (slot.current_started_ms > 0)
                    elapsed_ms = static_cast<double>(
                        std::max<long long>(0, unix_ms_now() - slot.current_started_ms));
                if (WIFSIGNALED(slot.exit_status)) {
                    int sig = WTERMSIG(slot.exit_status);
                    if (sig == SIGKILL && cfg.mem_limit_mb > 0) {
                        st = harness::Status::OOM;
                        detail = "worker exceeded memory limit (" +
                                 std::to_string(cfg.mem_limit_mb) +
                                 " MB) and was killed";
                    } else {
                        st = harness::Status::CRASH;
                        detail = "worker crashed with signal " + std::to_string(sig);
                    }
                } else if (WIFEXITED(slot.exit_status)) {
                    int code = WEXITSTATUS(slot.exit_status);
                    st = harness::Status::CRASH;
                    detail = code == 0
                        ? "worker exited before completing assigned test"
                        : "worker exited with code " + std::to_string(code);
                } else {
                    st = harness::Status::CRASH;
                    detail = "worker terminated abnormally";
                }
                if (!mark_failure(failed_id, st, detail, elapsed_ms)) {
                    fatal = true;
                    break;
                }
                if (!start_restart_or_finish(slot)) {
                    result.fatal = true;
                    result.exit_code = 2;
                    result.error = "failed to restart worker process";
                    fatal = true;
                    break;
                }
                continue;
            }

            // Timeout / startup watchdog checks.
            const long long now = unix_ms_now();
            if (!slot.current_id.empty() && timeout_ms > 0 &&
                !stream.completed(slot.current_id)) {
                const long long started = slot.current_started_ms > 0
                                              ? slot.current_started_ms
                                              : slot.spawned_ms;
                if (now - started > timeout_ms + timeout_grace_ms) {
                    const std::string timed_out_id = slot.current_id;
                    const double elapsed =
                        static_cast<double>(std::max<long long>(0, now - started));
                    kill_process_tree(slot.pid, slot.pgid);
                    int st = 0;
                    bool reaped = false;
                    reap_pid(slot.pid, st, reaped);
                    slot.active = false;
                    slot.pid = -1;
                    slot.pgid = -1;
                    if (!drain_slot_results(slot)) {
                        fatal = true;
                        break;
                    }
                    drain_slot_progress(slot);
                    close_tail_fd(slot.out_fd);
                    close_tail_fd(slot.progress_fd);
                    if (!stream.completed(timed_out_id)) {
                        const std::string msg =
                            "test exceeded per-test timeout of " +
                            std::to_string(timeout_ms) + " ms; worker killed";
                        if (!mark_failure(timed_out_id, harness::Status::TIMEOUT,
                                          msg, elapsed)) {
                            fatal = true;
                            break;
                        }
                    }
                    if (!start_restart_or_finish(slot)) {
                        result.fatal = true;
                        result.exit_code = 2;
                        result.error = "failed to restart timed-out worker";
                        fatal = true;
                        break;
                    }
                    continue;
                }
            } else if (slot.current_id.empty()) {
                if (now - slot.spawned_ms > startup_limit_ms) {
                    kill_process_tree(slot.pid, slot.pgid);
                    int st = 0;
                    bool reaped = false;
                    reap_pid(slot.pid, st, reaped);
                    slot.active = false;
                    slot.pid = -1;
                    slot.pgid = -1;
                    result.fatal = true;
                    result.exit_code = 2;
                    result.error = "worker did not start within startup timeout";
                    fatal = true;
                    break;
                }
            }
        }
        if (fatal || result.interrupted) break;
        bool any_unfinished = false;
        for (const WorkerSlot& slot : slots) {
            if (slot.active) {
                any_unfinished = true;
                break;
            }
            for (const auto& id : slot.all_ids) {
                if (!stream.completed(id)) {
                    any_unfinished = true;
                    break;
                }
            }
            if (any_unfinished) break;
        }
        if (!any_unfinished && !any_active) break;
        if (!any_active) {
            // Restart any slot with unfinished work that was not restarted in
            // the exit path above.
            for (WorkerSlot& slot : slots) {
                if (!start_restart_or_finish(slot)) {
                    result.fatal = true;
                    result.exit_code = 2;
                    result.error = "failed to restart worker process";
                    fatal = true;
                    break;
                }
            }
            if (fatal) break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }

    for (WorkerSlot& slot : slots) {
        close_tail_fd(slot.out_fd);
        close_tail_fd(slot.progress_fd);
    }

    sigaction(SIGINT, &old_int, nullptr);
    sigaction(SIGTERM, &old_term, nullptr);

    if (result.interrupted) {
        result.counts = stream.counts();
        return result;
    }
    if (fatal) {
        result.fatal = true;
        result.counts = stream.counts();
        return result;
    }
    try {
        stream.finalize();
    } catch (const std::exception& e) {
        result.fatal = true;
        result.exit_code = 2;
        result.error = std::string("Report finalization failed: ") + e.what();
        return result;
    }
    result.counts = stream.counts();
    result.exit_code = 0;
    return result;
}

} // namespace execution
