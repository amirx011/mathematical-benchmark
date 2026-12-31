// SPDX-License-Identifier: GPL-3.0-or-later
// Report file I/O and streaming helpers.
#include "report_internal.hpp"

namespace runner {
namespace detail {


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


} // namespace detail
} // namespace runner
