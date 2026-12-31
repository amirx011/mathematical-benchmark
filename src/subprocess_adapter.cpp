// SPDX-License-Identifier: GPL-3.0-or-later
// Generic persistent subprocess JSONL adapter.
#include "engine_adapter.hpp"
#include "subprocess_internal.hpp"

namespace engine {
using namespace detail;

struct SubprocessAdapter::Impl {
    pid_t pid = -1;
    pid_t pgid = -1;
    int in_fd = -1;
    int out_fd = -1;
    int mem_limit_mb = 0;
    std::string read_buf;
    size_t read_pos = 0;
    std::string discovered_version;
    std::string discovered_bridge_version;
    bool binary_frames_enabled = false;
    bool have_wait_status = false;
    int last_wait_status = 0;

    bool running() const { return pid > 0 && in_fd >= 0 && out_fd >= 0; }

    static bool set_nonblocking(int fd) {
        int flags = fcntl(fd, F_GETFL, 0);
        if (flags < 0) return false;
        return fcntl(fd, F_SETFL, flags | O_NONBLOCK) == 0;
    }

    bool spawn(const std::string& command, std::string& error) {
        cleanup();
        int in_pipe[2] = {-1, -1};
        int out_pipe[2] = {-1, -1};
        if (pipe(in_pipe) != 0) {
            error = std::string("pipe failed: ") + std::strerror(errno);
            return false;
        }
        if (pipe(out_pipe) != 0) {
            error = std::string("pipe failed: ") + std::strerror(errno);
            close(in_pipe[0]); close(in_pipe[1]);
            return false;
        }
        pid_t child = fork();
        if (child < 0) {
            error = std::string("fork failed: ") + std::strerror(errno);
            close(in_pipe[0]); close(in_pipe[1]);
            close(out_pipe[0]); close(out_pipe[1]);
            return false;
        }
        if (child == 0) {
            // Ask the kernel to terminate the engine child if its owning
            // worker process dies unexpectedly, avoiding orphaned engines.
#if defined(__linux__)
            pid_t parent_pid = getppid();
            prctl(PR_SET_PDEATHSIG, SIGKILL);
            if (getppid() != parent_pid) _exit(127);
#endif
            // Isolate the worker (and anything it spawns) in its own process
            // group so timeouts and cleanup can kill the entire tree.
            setpgid(0, 0);
            if (mem_limit_mb > 0) {
                struct rlimit rl {};
                rl.rlim_cur = static_cast<rlim_t>(mem_limit_mb) * 1024ULL * 1024ULL;
                rl.rlim_max = rl.rlim_cur;
                setrlimit(RLIMIT_AS, &rl);
            }
            // Redirect stderr away from stdout protocol traffic.
            // Child: stdin <- in_pipe, stdout -> out_pipe.
            if (dup2(in_pipe[0], STDIN_FILENO) < 0) _exit(127);
            if (dup2(out_pipe[1], STDOUT_FILENO) < 0) _exit(127);
            close(in_pipe[0]); close(in_pipe[1]);
            close(out_pipe[0]); close(out_pipe[1]);
            execl("/bin/sh", "sh", "-c", command.c_str(), static_cast<char*>(nullptr));
            _exit(127);
        }
        setpgid(child, child);
        close(in_pipe[0]);
        close(out_pipe[1]);
        pid = child;
        pgid = child;
        in_fd = in_pipe[1];
        out_fd = out_pipe[0];
        set_nonblocking(in_fd);
        set_nonblocking(out_fd);
        read_buf.clear();
        read_pos = 0;
        binary_frames_enabled = false;
        have_wait_status = false;
        last_wait_status = 0;

        // Avoid SIGPIPE terminating the whole test process if the worker dies.
        std::signal(SIGPIPE, SIG_IGN);
        return true;
    }

    void reap_exited() {
        if (pid <= 0 || have_wait_status) return;
        int status = 0;
        pid_t w = -1;
        while ((w = waitpid(pid, &status, 0)) < 0 && errno == EINTR) {}
        if (w == pid) {
            have_wait_status = true;
            last_wait_status = status;
            pid = -1;
        }
    }

    void cleanup() {
        if (in_fd >= 0) { close(in_fd); in_fd = -1; }
        if (out_fd >= 0) { close(out_fd); out_fd = -1; }
        if (pgid > 0) {
            // Kill the worker's entire process group to avoid orphaned
            // grandchildren surviving a timeout/crash.
            kill(-pgid, SIGKILL);
            if (pid > 0) kill(pid, SIGKILL);
            if (pid > 0) {
                int status = 0;
                pid_t w = -1;
                while ((w = waitpid(pid, &status, 0)) < 0 && errno == EINTR) {}
                if (w == pid) {
                    have_wait_status = true;
                    last_wait_status = status;
                }
                pid = -1;
            }
            pgid = -1;
        }
        read_buf.clear();
        read_pos = 0;
    }

    bool write_all(const std::string& data, int timeout_ms, std::string& error) {
        auto deadline = std::chrono::steady_clock::now() +
                        std::chrono::milliseconds(timeout_ms > 0 ? timeout_ms : 5000);
        size_t off = 0;
        while (off < data.size()) {
            int remaining = static_cast<int>(
                std::chrono::duration_cast<std::chrono::milliseconds>(
                    deadline - std::chrono::steady_clock::now()).count());
            if (remaining <= 0) {
                error = "subprocess write timeout";
                return false;
            }
            struct pollfd pfd {};
            pfd.fd = in_fd;
            pfd.events = POLLOUT;
            int pr = poll(&pfd, 1, remaining);
            if (pr < 0) {
                if (errno == EINTR) continue;
                error = std::string("write poll failed: ") + std::strerror(errno);
                return false;
            }
            if (pr == 0) {
                error = "subprocess write timeout";
                return false;
            }
            if (pfd.revents & (POLLERR | POLLHUP | POLLNVAL)) {
                error = "subprocess pipe closed during write";
                return false;
            }
            if (!(pfd.revents & POLLOUT)) continue;
            ssize_t n = write(in_fd, data.data() + off, data.size() - off);
            if (n < 0) {
                if (errno == EINTR) continue;
                if (errno == EAGAIN || errno == EWOULDBLOCK) continue;
                error = std::string("write failed: ") + std::strerror(errno);
                return false;
            }
            if (n == 0) {
                error = "write returned 0";
                return false;
            }
            off += static_cast<size_t>(n);
        }
        return true;
    }

    void compact_read_buffer(bool force = false) {
        if (read_pos >= read_buf.size()) {
            read_buf.clear();
            read_pos = 0;
        } else if (read_pos > 65536 && (force || read_pos * 2 >= read_buf.size())) {
            read_buf.erase(0, read_pos);
            read_pos = 0;
        }
    }

    // Reads more bytes from out_fd into read_buf before deadline. Returns
    // ReadStatus::Done when bytes were appended, otherwise Eof/Timeout/Error.
    ReadStatus fill_read_buffer(std::chrono::steady_clock::time_point deadline,
                                std::string& error) {
        for (;;) {
            auto now = std::chrono::steady_clock::now();
            if (now >= deadline) {
                error = "subprocess response timeout";
                return ReadStatus::Timeout;
            }
            int remaining = static_cast<int>(
                std::chrono::duration_cast<std::chrono::milliseconds>(
                    deadline - now).count());
            if (remaining <= 0) {
                error = "subprocess response timeout";
                return ReadStatus::Timeout;
            }
            struct pollfd pfd {};
            pfd.fd = out_fd;
            pfd.events = POLLIN;
            int pr = poll(&pfd, 1, remaining);
            if (pr < 0) {
                if (errno == EINTR) continue;
                error = std::string("poll failed: ") + std::strerror(errno);
                return ReadStatus::Error;
            }
            if (pr == 0) {
                error = "subprocess response timeout";
                return ReadStatus::Timeout;
            }
            if (pfd.revents & (POLLIN | POLLHUP | POLLERR)) {
                compact_read_buffer(false);
                char buf[8192];
                ssize_t n = read(out_fd, buf, sizeof(buf));
                if (n > 0) {
                    read_buf.append(buf, static_cast<size_t>(n));
                    return ReadStatus::Done;
                }
                if (n == 0) {
                    error = "subprocess exited before responding";
                    return ReadStatus::Eof;
                }
                if (errno == EINTR || errno == EAGAIN || errno == EWOULDBLOCK)
                    continue;
                error = std::string("read failed: ") + std::strerror(errno);
                return ReadStatus::Error;
            }
        }
    }

    ReadStatus read_line_until(std::chrono::steady_clock::time_point deadline,
                               std::string& line, std::string& error) {
        for (;;) {
            size_t nl = read_buf.find('\n', read_pos);
            if (nl != std::string::npos) {
                line = read_buf.substr(read_pos, nl - read_pos);
                read_pos = nl + 1;
                compact_read_buffer(false);
                if (!line.empty() && line.back() == '\r') line.pop_back();
                return ReadStatus::Line;
            }
            ReadStatus got = fill_read_buffer(deadline, error);
            if (got != ReadStatus::Done) return got;
        }
    }

    ReadStatus read_line(int timeout_ms, std::string& line, std::string& error) {
        auto deadline = std::chrono::steady_clock::now() +
                        std::chrono::milliseconds(timeout_ms > 0 ? timeout_ms : 5000);
        return read_line_until(deadline, line, error);
    }

    ReadStatus read_exact_until(std::chrono::steady_clock::time_point deadline,
                                size_t n, std::string& out, std::string& error) {
        out.clear();
        out.reserve(n);
        while (out.size() < n) {
            if (read_pos < read_buf.size()) {
                const size_t take = std::min(n - out.size(), read_buf.size() - read_pos);
                out.append(read_buf.data() + read_pos, take);
                read_pos += take;
                compact_read_buffer(false);
                continue;
            }
            ReadStatus got = fill_read_buffer(deadline, error);
            if (got != ReadStatus::Done) return got;
        }
        return ReadStatus::Done;
    }

    ReadStatus read_frame(int timeout_ms, BinaryFrame& frame, std::string& error) {
        auto deadline = std::chrono::steady_clock::now() +
                        std::chrono::milliseconds(timeout_ms > 0 ? timeout_ms : 5000);
        std::string magic;
        ReadStatus rs = read_exact_until(deadline, 4, magic, error);
        if (rs != ReadStatus::Done) return rs;
        if (magic != "MBB1") {
            error = "invalid binary frame magic";
            return ReadStatus::Error;
        }
        std::string len4;
        rs = read_exact_until(deadline, 4, len4, error);
        if (rs != ReadStatus::Done) return rs;
        const uint32_t hlen = load_le32(len4.data());
        if (hlen > 64u * 1024u * 1024u) {
            error = "binary frame header too large";
            return ReadStatus::Error;
        }
        std::string header_bytes;
        rs = read_exact_until(deadline, hlen, header_bytes, error);
        if (rs != ReadStatus::Done) return rs;
        try {
            frame.header = json::parse(header_bytes);
        } catch (const std::exception& e) {
            error = std::string("binary frame header parse failure: ") + e.what();
            return ReadStatus::Error;
        }
        std::string len8;
        rs = read_exact_until(deadline, 8, len8, error);
        if (rs != ReadStatus::Done) return rs;
        const uint64_t plen = load_le64(len8.data());
        if (plen > 1024ULL * 1024ULL * 1024ULL) {
            error = "binary frame payload too large";
            return ReadStatus::Error;
        }
        rs = read_exact_until(deadline, static_cast<size_t>(plen), frame.payload, error);
        if (rs != ReadStatus::Done) return rs;
        return ReadStatus::Done;
    }
};

SubprocessAdapter::SubprocessAdapter(std::string id, std::string command,
                                     std::string manifest_path,
                                     std::string version_hint,
                                     long long mem_limit_mb)
    : id_(std::move(id)),
      command_(std::move(command)),
      version_hint_(std::move(version_hint)),
      impl_(std::make_unique<Impl>()) {
    if (manifest_path.empty()) manifest_path = "adapters/" + id_ + "/manifest.json";
    manifest_ = capability_manifest::Manifest::from_file(
        capability_manifest::find_repo_path(manifest_path));
    if (mem_limit_mb > 0) {
        impl_->mem_limit_mb = static_cast<int>(
            mem_limit_mb > 1000000 ? 1000000 : mem_limit_mb);
    }
}

SubprocessAdapter::~SubprocessAdapter() {
    if (impl_) impl_->cleanup();
}

std::string SubprocessAdapter::version() const {
    if (impl_ && !impl_->discovered_version.empty()) return impl_->discovered_version;
    if (!version_hint_.empty()) return version_hint_;
    return id_ + "-subprocess";
}

std::string SubprocessAdapter::bridge_version() const {
    return impl_ ? impl_->discovered_bridge_version : std::string();
}

bool SubprocessAdapter::handshake(std::string& error) {
    if (!impl_->running()) {
        if (!impl_->spawn(command_, error)) return false;
    }
    json request = json::object();
    request["test_id"] = "__handshake__";
    request["capability_id"] = "__handshake__";
    request["operation"] = "engine.info";
    request["params"] = json::object();
    request["timeout_ms"] = 5000;
    request["capabilities"] = json::array({"jsonl", "binary_frame_v1", "csr_v1"});
    const std::string line = request.dump();
    if (!impl_->write_all(line + "\n", 5000, error)) {
        impl_->cleanup();
        return false;
    }
    std::string response_line;
    ReadStatus rs = impl_->read_line(5000, response_line, error);
    if (rs != ReadStatus::Line) {
        if (error.empty()) error = "subprocess handshake failed";
        impl_->cleanup();
        return false;
    }
    try {
        json parsed = json::parse(response_line);
        if (!parsed.is_object()) {
            error = "subprocess handshake response is not a JSON object";
            impl_->cleanup();
            return false;
        }
        if (parsed.contains("engine_version") && parsed["engine_version"].is_string())
            impl_->discovered_version = parsed["engine_version"].get<std::string>();
        if (parsed.contains("bridge_version") && parsed["bridge_version"].is_string())
            impl_->discovered_bridge_version =
                parsed["bridge_version"].get<std::string>();
        if (parsed.contains("capabilities") && parsed["capabilities"].is_array()) {
            for (const auto& cap : parsed["capabilities"]) {
                if (cap.is_string() && cap.get<std::string>() == "binary_frame_v1") {
                    impl_->binary_frames_enabled = true;
                    break;
                }
            }
        }
    } catch (const std::exception& e) {
        error = std::string("subprocess handshake parse failure: ") + e.what();
        impl_->cleanup();
        return false;
    }
    return true;
}

EngineResponse SubprocessAdapter::solve(const harness::ProblemSpec& prob, int timeout_ms) {
    EngineResponse r;
    r.backend = prob.operation.substr(0, prob.operation.find('.'));
    r.route = prob.operation;
    if (!impl_->running()) {
        std::string err;
        if (!impl_->spawn(command_, err)) {
            r.status = EngineResponse::Status::RuntimeError;
            r.diagnostic = "cannot start subprocess adapter: " + err;
            r.raw_response = json{{"ok", false}, {"error", r.diagnostic}}.dump();
            return r;
        }
    }
    json request = json::object();
    request["test_id"] = prob.test_id;
    request["capability_id"] = prob.capability_id;
    request["operation"] = prob.operation;
    request["params"] = prob.params;
    request["timeout_ms"] = timeout_ms;
    BinaryParamEncoder binary_encoder;
    binary_encoder.operation = prob.operation;
    if (impl_->binary_frames_enabled) {
        binary_encoder.encode_params(request["params"]);
        if (!binary_encoder.frames.empty())
            request["binary_frames"] = binary_encoder.frames.size();
    }
    const std::string line = request.dump();
    std::string wire = line + "\n";
    for (const auto& frame : binary_encoder.frames)
        wire += encode_binary_frame(frame.header, frame.payload);
    r.raw_request = line;

    auto t0 = std::chrono::steady_clock::now();
    std::string err;
    if (!impl_->write_all(wire, timeout_ms > 0 ? timeout_ms : 5000, err)) {
        impl_->cleanup();
        r.status = EngineResponse::Status::RuntimeError;
        r.diagnostic = "subprocess write failed: " + err;
        r.raw_response = json{{"ok", false}, {"error", r.diagnostic}}.dump();
        return r;
    }
    std::string response_line;
    ReadStatus rs = impl_->read_line(timeout_ms > 0 ? timeout_ms : 5000, response_line, err);
    auto t1 = std::chrono::steady_clock::now();
    r.wall_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    if (rs == ReadStatus::Timeout) {
        impl_->cleanup();
        r.status = EngineResponse::Status::Timeout;
        r.diagnostic = err;
        r.raw_response = json{{"ok", false}, {"error", err}}.dump();
        return r;
    }
    if (rs != ReadStatus::Line) {
        if (rs == ReadStatus::Eof) impl_->reap_exited();
        bool crashed = false;
        bool oom = false;
        if (rs == ReadStatus::Eof && impl_->have_wait_status) {
            int st = impl_->last_wait_status;
            if (WIFSIGNALED(st)) {
                int sig = WTERMSIG(st);
                if (sig == SIGKILL && impl_->mem_limit_mb > 0) {
                    oom = true;
                    r.diagnostic = "subprocess exceeded memory limit (" +
                                   std::to_string(impl_->mem_limit_mb) +
                                   " MB) and was killed";
                } else {
                    crashed = true;
                    r.diagnostic = "subprocess crashed with signal " +
                                   std::to_string(sig);
                }
            } else if (WIFEXITED(st)) {
                int code = WEXITSTATUS(st);
                r.diagnostic = code == 0
                    ? "subprocess exited before responding"
                    : "subprocess exited with code " + std::to_string(code);
            }
        }
        if (r.diagnostic.empty())
            r.diagnostic = err.empty() ? "subprocess read failed" : err;
        impl_->cleanup();
        if (oom) r.status = EngineResponse::Status::OOM;
        else if (crashed) r.status = EngineResponse::Status::Crash;
        else r.status = EngineResponse::Status::RuntimeError;
        r.raw_response = json{{"ok", false}, {"error", r.diagnostic}}.dump();
        return r;
    }
    r.raw_response = response_line;
    json parsed;
    try {
        parsed = json::parse(response_line);
    } catch (const std::exception& e) {
        r.status = EngineResponse::Status::RuntimeError;
        r.diagnostic = std::string("subprocess response parse failure: ") + e.what();
        return r;
    }
    if (!parsed.is_object()) {
        r.status = EngineResponse::Status::RuntimeError;
        r.diagnostic = "subprocess response is not a JSON object";
        return r;
    }
    size_t binary_count = 0;
    if (parsed.contains("binary_frames") && parsed["binary_frames"].is_number_integer()) {
        const auto n = parsed["binary_frames"].get<long long>();
        if (n > 0) binary_count = static_cast<size_t>(n);
    }
    if (binary_count > 0) {
        if (binary_count > 4096) {
            r.status = EngineResponse::Status::RuntimeError;
            r.diagnostic = "too many binary response frames";
            return r;
        }
        std::map<int, json> decoded;
        for (size_t i = 0; i < binary_count; ++i) {
            BinaryFrame frame;
            ReadStatus frs = impl_->read_frame(timeout_ms > 0 ? timeout_ms : 5000, frame, err);
            if (frs != ReadStatus::Done) {
                impl_->cleanup();
                r.status = frs == ReadStatus::Timeout ? EngineResponse::Status::Timeout
                                                       : EngineResponse::Status::RuntimeError;
                r.diagnostic = err.empty() ? "binary response frame read failed" : err;
                r.raw_response = json{{"ok", false}, {"error", r.diagnostic}}.dump();
                return r;
            }
            json reconstructed;
            std::string decode_error;
            if (!decode_dense_frame(frame, reconstructed, decode_error)) {
                r.status = EngineResponse::Status::RuntimeError;
                r.diagnostic = decode_error;
                return r;
            }
            const int idx = frame.header.value("index", static_cast<int>(i));
            decoded[idx] = std::move(reconstructed);
        }
        auto t_frames = std::chrono::steady_clock::now();
        r.wall_ms = std::chrono::duration<double, std::milli>(t_frames - t0).count();
        if (parsed.contains("normalized_answer"))
            replace_binary_placeholders(parsed["normalized_answer"], decoded);
    }
    if (parsed.contains("engine_version") && parsed["engine_version"].is_string())
        impl_->discovered_version = parsed["engine_version"].get<std::string>();
    if (parsed.contains("bridge_version") && parsed["bridge_version"].is_string())
        impl_->discovered_bridge_version =
            parsed["bridge_version"].get<std::string>();
    if (parsed.contains("engine_ms") && parsed["engine_ms"].is_number()) {
        r.engine_ms = parsed["engine_ms"].get<double>();
        if (r.wall_ms >= r.engine_ms) r.ipc_ms = r.wall_ms - r.engine_ms;
    }
    std::string st = parsed.value("status", std::string("RuntimeError"));
    if (st == "Ok" || st == "ok") r.status = EngineResponse::Status::Ok;
    else if (st == "NotSupported") r.status = EngineResponse::Status::NotSupported;
    else if (st == "Rejected") r.status = EngineResponse::Status::Rejected;
    else if (st == "Timeout") r.status = EngineResponse::Status::Timeout;
    else if (st == "Crash") r.status = EngineResponse::Status::Crash;
    else if (st == "OOM") r.status = EngineResponse::Status::OOM;
    else r.status = EngineResponse::Status::RuntimeError;
    if (parsed.contains("normalized_answer"))
        r.normalized_answer = parsed["normalized_answer"];
    else
        r.normalized_answer = json::object();
    if (parsed.contains("raw_request") && parsed["raw_request"].is_string())
        r.raw_request = parsed["raw_request"].get<std::string>();
    if (parsed.contains("raw_response") && parsed["raw_response"].is_string())
        r.raw_response = parsed["raw_response"].get<std::string>();
    r.diagnostic = parsed.value("diagnostic", std::string());
    if (parsed.contains("backend") && parsed["backend"].is_string())
        r.backend = parsed["backend"].get<std::string>();
    if (parsed.contains("route") && parsed["route"].is_string())
        r.route = parsed["route"].get<std::string>();
    r.engine_status = parsed.value("engine_status", st);
    r.raw_metadata = json::object();
    for (const char* key : {"closed_form", "numeric_only", "explicit_solution"}) {
        if (parsed.contains(key) && parsed[key].is_boolean())
            r.set_meta(key, parsed[key].get<bool>());
    }
    for (const char* key : {"error_code", "diagnostic_code"}) {
        if (parsed.contains(key) && parsed[key].is_string())
            r.set_meta(key, parsed[key].get<std::string>());
    }
    if (r.status == EngineResponse::Status::Timeout) {
        impl_->cleanup();
    }
    return r;
}

} // namespace engine
