// SPDX-License-Identifier: GPL-3.0-or-later
// Shared internal helpers for isolated worker-process execution.
#pragma once

// Engine factory + isolated worker-process verify orchestrator.
#include "execution.hpp"

#include "engine_plugin.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <sys/resource.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include <nlohmann/json.hpp>


namespace execution {
namespace detail {


using json = nlohmann::json;
namespace fs = std::filesystem;

inline volatile sig_atomic_t g_stop_requested = 0;

inline void handle_stop_signal(int) { g_stop_requested = 1; }

inline std::string trim_copy(const std::string& s) {
    size_t b = 0, e = s.size();
    while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

inline long long unix_ms_now() {
    return std::chrono::duration_cast<std::chrono::milliseconds>(
               std::chrono::system_clock::now().time_since_epoch())
        .count();
}

inline bool apply_mem_limit(long long mem_limit_mb) {
    if (mem_limit_mb <= 0) return true;
    struct rlimit rl {};
    rl.rlim_cur = static_cast<rlim_t>(mem_limit_mb) * 1024ULL * 1024ULL;
    rl.rlim_max = rl.rlim_cur;
    return setrlimit(RLIMIT_AS, &rl) == 0;
}

inline json failure_record_json(const std::string& id, harness::Status status,
                         const std::string& error, double elapsed_ms) {
    harness::TestHeader h = harness::Registry::instance().header_for_id(id);
    harness::TestCase meta;
    meta.id = id;
    meta.domain = h.domain;
    meta.category = h.category;
    meta.difficulty = h.difficulty;
    meta.description = h.description;
    meta.cost_class = h.cost_class;
    meta.tags = h.tags;
    meta.spec_version = h.spec_version;
    harness::TestResult r;
    r.test = &meta;
    r.status = status;
    r.error = error;
    r.elapsed_ms = elapsed_ms;
    r.engine_ms = elapsed_ms;
    r.engine_backend = "none";
    r.engine_route = "none";
    r.engine_status = harness::status_name(status);
    r.engine_capability_state = "skipped";
    r.engine_evidence = error;
    r.engine_compare_detail = error;
    if (status == harness::Status::OOM) r.engine_failure_kind = "oom";
    else if (status == harness::Status::TIMEOUT) r.engine_failure_kind = "timeout";
    else r.engine_failure_kind = "engine_crash";
    return runner::result_record_json(r);
}

// Read newly appended bytes from a persistent tail descriptor and return
// complete lines, retaining any partial trailing line in pending.
template <typename Fn>
inline void drain_file_lines(int& fd, const std::string& path, size_t& offset,
                      std::string& pending, Fn&& on_line) {
    if (fd < 0) {
        fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC);
        if (fd < 0) return;
    }
    char buf[65536];
    for (;;) {
        ssize_t n = ::read(fd, buf, sizeof(buf));
        if (n < 0) {
            if (errno == EINTR) continue;
            break;
        }
        if (n == 0) break;
        offset += static_cast<size_t>(n);
        pending.append(buf, static_cast<size_t>(n));
    }
    size_t start = 0;
    size_t nl = std::string::npos;
    while ((nl = pending.find('\n', start)) != std::string::npos) {
        std::string line = pending.substr(start, nl - start);
        start = nl + 1;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty()) on_line(line);
    }
    if (start > 0) pending.erase(0, start);
}

inline void close_tail_fd(int& fd) {
    if (fd >= 0) {
        ::close(fd);
        fd = -1;
    }
}

// Best-effort process-tree cleanup. Descendants may have their own process
// groups (notably engine subprocesses), so scan /proc before killing the root.
inline std::vector<pid_t> collect_descendants(pid_t root) {
    std::vector<pid_t> descendants;
#if defined(__linux__)
    std::map<pid_t, std::vector<pid_t>> children;
    std::error_code ec;
    for (const auto& entry : fs::directory_iterator("/proc", ec)) {
        if (ec) break;
        const std::string name = entry.path().filename().string();
        if (name.empty() ||
            !std::all_of(name.begin(), name.end(),
                         [](unsigned char c) { return std::isdigit(c) != 0; }))
            continue;
        pid_t pid = static_cast<pid_t>(std::strtol(name.c_str(), nullptr, 10));
        std::ifstream stat(entry.path() / "stat");
        std::string line;
        if (!std::getline(stat, line)) continue;
        size_t rparen = line.rfind(')');
        if (rparen == std::string::npos) continue;
        std::istringstream rest(line.substr(rparen + 1));
        char state = 0;
        long ppid = 0;
        rest >> state >> ppid;
        if (ppid > 0) children[static_cast<pid_t>(ppid)].push_back(pid);
    }
    std::vector<pid_t> queue{root};
    std::unordered_set<pid_t> seen;
    for (size_t i = 0; i < queue.size(); ++i) {
        auto it = children.find(queue[i]);
        if (it == children.end()) continue;
        for (pid_t child : it->second) {
            if (!seen.insert(child).second) continue;
            descendants.push_back(child);
            queue.push_back(child);
        }
    }
#endif
    return descendants;
}

inline void kill_process_tree(pid_t pid, pid_t pgid) {
    if (pid <= 0) return;
    auto descendants = collect_descendants(pid);
    for (auto it = descendants.rbegin(); it != descendants.rend(); ++it) {
        pid_t d = *it;
        pid_t dpg = getpgid(d);
        if (dpg > 0 && dpg == d) kill(-d, SIGKILL);
        kill(d, SIGKILL);
    }
    if (pgid > 0) kill(-pgid, SIGKILL);
    kill(pid, SIGKILL);
}

inline void reap_pid(pid_t pid, int& status, bool& reaped) {
    reaped = false;
    if (pid <= 0) return;
    int st = 0;
    pid_t w = -1;
    while ((w = waitpid(pid, &st, 0)) < 0 && errno == EINTR) {}
    if (w == pid) {
        status = st;
        reaped = true;
    }
}

struct WorkerSlot {
    int index = 0;
    bool active = false;
    pid_t pid = -1;
    pid_t pgid = -1;
    int generation = 0;
    int exit_status = 0;
    std::vector<std::string> all_ids;
    std::string tests_path;
    std::string out_path;
    std::string progress_path;
    size_t out_offset = 0;
    size_t progress_offset = 0;
    int out_fd = -1;
    int progress_fd = -1;
    std::string out_pending;
    std::string progress_pending;
    std::string current_id;
    long long current_started_ms = 0;
    long long spawned_ms = 0;
    int records_added = 0;
    int malformed_lines = 0;
    int silent_restart_attempts = 0;
};

struct WorkerDir {
    fs::path path;
    ~WorkerDir() {
        if (!path.empty()) {
            std::error_code ec;
            fs::remove_all(path, ec);
        }
    }
};


} // namespace detail
} // namespace execution
