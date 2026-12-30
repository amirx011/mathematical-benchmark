// SPDX-License-Identifier: GPL-3.0-or-later
// Generic persistent subprocess JSONL adapter (POSIX pipes + poll timeouts).
#include "engine_adapter.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <complex>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <poll.h>
#include <sys/resource.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#if defined(__linux__)
#include <sys/prctl.h>
#endif

#include <nlohmann/json.hpp>

namespace engine {
namespace {

using json = nlohmann::json;

enum class ReadStatus { Line, Done, Timeout, Eof, Error };

struct BinaryFrame {
    json header;
    std::string payload;
};

constexpr size_t kBinaryStringThreshold = 512;
constexpr size_t kBinaryCellThreshold = 256;

std::string trim_copy(const std::string& s) {
    size_t a = 0;
    while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    size_t b = s.size();
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

void append_le32(std::string& out, uint32_t v) {
    out.push_back(static_cast<char>(v & 0xff));
    out.push_back(static_cast<char>((v >> 8) & 0xff));
    out.push_back(static_cast<char>((v >> 16) & 0xff));
    out.push_back(static_cast<char>((v >> 24) & 0xff));
}

void append_le64(std::string& out, uint64_t v) {
    for (int i = 0; i < 8; ++i)
        out.push_back(static_cast<char>((v >> (8 * i)) & 0xff));
}

uint32_t load_le32(const char* p) {
    return static_cast<uint32_t>(static_cast<unsigned char>(p[0])) |
           (static_cast<uint32_t>(static_cast<unsigned char>(p[1])) << 8) |
           (static_cast<uint32_t>(static_cast<unsigned char>(p[2])) << 16) |
           (static_cast<uint32_t>(static_cast<unsigned char>(p[3])) << 24);
}

uint64_t load_le64(const char* p) {
    uint64_t v = 0;
    for (int i = 0; i < 8; ++i)
        v |= static_cast<uint64_t>(static_cast<unsigned char>(p[i])) << (8 * i);
    return v;
}

std::string encode_binary_frame(const json& header, const std::string& payload) {
    const std::string h = header.dump();
    std::string out;
    out.reserve(4 + 4 + h.size() + 8 + payload.size());
    out.append("MBB1", 4);
    append_le32(out, static_cast<uint32_t>(h.size()));
    out.append(h);
    append_le64(out, static_cast<uint64_t>(payload.size()));
    out.append(payload);
    return out;
}

bool parse_double_token(const std::string& raw, double& out) {
    std::string s = trim_copy(raw);
    if (s.empty()) return false;
    char* end = nullptr;
    errno = 0;
    double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || errno == ERANGE || !std::isfinite(v))
        return false;
    out = v;
    return true;
}

bool parse_complex_token(const std::string& raw, std::complex<double>& out) {
    std::string s = trim_copy(raw);
    if (s.empty()) return false;
    if (s.size() >= 2 && s.front() == '(' && s.back() == ')') {
        const std::string inner = s.substr(1, s.size() - 2);
        const size_t comma = inner.find(',');
        if (comma != std::string::npos) {
            double re = 0.0, im = 0.0;
            if (parse_double_token(inner.substr(0, comma), re) &&
                parse_double_token(inner.substr(comma + 1), im)) {
                out = std::complex<double>(re, im);
                return true;
            }
            return false;
        }
    }
    std::string t;
    t.reserve(s.size());
    for (char c : s)
        if (!std::isspace(static_cast<unsigned char>(c))) t.push_back(c);
    if (t.empty()) return false;
    if (t.back() == 'i' || t.back() == 'I') {
        std::string body = t.substr(0, t.size() - 1);
        if (!body.empty() && body.back() == '*') body.pop_back();
        if (body.empty() || body == "+") {
            out = std::complex<double>(0.0, 1.0);
            return true;
        }
        if (body == "-") {
            out = std::complex<double>(0.0, -1.0);
            return true;
        }
        size_t split = std::string::npos;
        for (size_t k = body.size(); k-- > 1;) {
            if ((body[k] == '+' || body[k] == '-') &&
                body[k - 1] != 'e' && body[k - 1] != 'E') {
                split = k;
                break;
            }
        }
        if (split == std::string::npos) {
            double im = 0.0;
            if (!parse_double_token(body, im)) return false;
            out = std::complex<double>(0.0, im);
            return true;
        }
        double re = 0.0, im = 0.0;
        if (!parse_double_token(body.substr(0, split), re)) return false;
        const std::string im_part = body.substr(split);
        if (im_part == "+") im = 1.0;
        else if (im_part == "-") im = -1.0;
        else if (!parse_double_token(im_part, im)) return false;
        out = std::complex<double>(re, im);
        return true;
    }
    double re = 0.0;
    if (!parse_double_token(t, re)) return false;
    out = std::complex<double>(re, 0.0);
    return true;
}

std::vector<std::string> split_numeric_cells(const std::string& row, char delim) {
    std::vector<std::string> out;
    size_t start = 0;
    for (;;) {
        const size_t pos = row.find(delim, start);
        if (pos == std::string::npos) {
            out.push_back(row.substr(start));
            break;
        }
        out.push_back(row.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

std::vector<std::string> split_ws_cells(const std::string& row) {
    std::vector<std::string> out;
    size_t i = 0;
    while (i < row.size()) {
        while (i < row.size() && std::isspace(static_cast<unsigned char>(row[i]))) ++i;
        if (i >= row.size()) break;
        size_t j = i;
        while (j < row.size() && !std::isspace(static_cast<unsigned char>(row[j]))) ++j;
        out.push_back(row.substr(i, j - i));
        i = j;
    }
    return out;
}

bool parse_numeric_matrix_string(const std::string& raw,
                                 std::vector<std::vector<std::complex<double>>>& rows,
                                 bool& is_complex) {
    const std::string s = trim_copy(raw);
    if (s.empty() || s.front() == '[' || s.front() == '{') return false;
    std::vector<std::string> row_strs;
    if (s.find(';') != std::string::npos) {
        row_strs = split_numeric_cells(s, ';');
    } else if (s.find('\n') != std::string::npos) {
        size_t start = 0;
        for (;;) {
            const size_t pos = s.find('\n', start);
            row_strs.push_back(s.substr(start, pos == std::string::npos ? std::string::npos : pos - start));
            if (pos == std::string::npos) break;
            start = pos + 1;
        }
    } else {
        return false; // Single-row CSV vectors stay on the JSONL path.
    }
    rows.clear();
    is_complex = false;
    size_t cols = 0;
    for (const auto& rs_raw : row_strs) {
        const std::string rs = trim_copy(rs_raw);
        if (rs.empty()) continue;
        auto cells = rs.find(',') != std::string::npos
                         ? split_numeric_cells(rs, ',')
                         : split_ws_cells(rs);
        std::vector<std::complex<double>> row;
        row.reserve(cells.size());
        for (const auto& cell : cells) {
            const std::string c = trim_copy(cell);
            if (c.empty()) return false;
            std::complex<double> z;
            if (!parse_complex_token(c, z)) return false;
            if (std::fabs(z.imag()) > 0.0 || c.find('i') != std::string::npos ||
                c.find('I') != std::string::npos)
                is_complex = true;
            row.push_back(z);
        }
        if (row.empty()) return false;
        if (cols == 0) cols = row.size();
        else if (row.size() != cols) return false;
        rows.push_back(std::move(row));
    }
    return !rows.empty() && rows.size() * cols >= kBinaryCellThreshold;
}

bool build_dense_frame(const std::vector<std::vector<std::complex<double>>>& rows,
                       bool is_complex, int index, BinaryFrame& frame) {
    if (rows.empty() || rows[0].empty()) return false;
    const size_t r = rows.size(), c = rows[0].size();
    const char* dtype = is_complex ? "complex128" : "float64";
    frame.header = json{{"index", index},
                        {"kind", "dense"},
                        {"dtype", dtype},
                        {"shape", json::array({r, c})}};
    frame.payload.clear();
    frame.payload.reserve(r * c * (is_complex ? 16 : 8));
    for (const auto& row : rows) {
        for (const auto& z : row) {
            const double vals[2] = {z.real(), z.imag()};
            const int n = is_complex ? 2 : 1;
            for (int k = 0; k < n; ++k) {
                char buf[8];
                std::memcpy(buf, &vals[k], 8);
                frame.payload.append(buf, 8);
            }
        }
    }
    return true;
}

struct CsrMatrix {
    int rows = 0;
    int cols = 0;
    std::vector<int32_t> indptr;
    std::vector<int32_t> indices;
    std::vector<std::complex<double>> values;
};

bool build_csr_frame(const CsrMatrix& csr, bool is_complex, int index, BinaryFrame& frame) {
    if (csr.rows <= 0 || csr.cols <= 0) return false;
    const int r = csr.rows;
    const int c = csr.cols;
    const size_t nnz = csr.values.size();
    frame.header = json{{"index", index},
                        {"kind", "csr"},
                        {"dtype", is_complex ? "complex128" : "float64"},
                        {"index_dtype", "int32"},
                        {"shape", json::array({r, c})},
                        {"nnz", nnz},
                        {"indptr_len", r + 1},
                        {"indices_len", nnz},
                        {"values_len", nnz}};
    frame.payload.clear();
    frame.payload.reserve((static_cast<size_t>(r) + 1 + nnz) * 4 + nnz * (is_complex ? 16 : 8));
    for (int32_t v : csr.indptr) append_le32(frame.payload, static_cast<uint32_t>(v));
    for (int32_t v : csr.indices) append_le32(frame.payload, static_cast<uint32_t>(v));
    for (const auto& z : csr.values) {
        const double vals[2] = {z.real(), z.imag()};
        const int n = is_complex ? 2 : 1;
        for (int k = 0; k < n; ++k) {
            char buf[8];
            std::memcpy(buf, &vals[k], 8);
            frame.payload.append(buf, 8);
        }
    }
    return true;
}

bool build_csr_frame(const std::vector<std::vector<std::complex<double>>>& rows,
                     bool is_complex, int index, BinaryFrame& frame) {
    if (rows.empty() || rows[0].empty()) return false;
    const int r = static_cast<int>(rows.size());
    const int c = static_cast<int>(rows[0].size());
    CsrMatrix csr;
    csr.rows = r;
    csr.cols = c;
    csr.indptr.assign(static_cast<size_t>(r) + 1, 0);
    for (int i = 0; i < r; ++i) {
        for (int j = 0; j < c; ++j) {
            const auto z = rows[static_cast<size_t>(i)][static_cast<size_t>(j)];
            if (z.real() != 0.0 || z.imag() != 0.0) {
                csr.indices.push_back(j);
                csr.values.push_back(z);
            }
        }
        csr.indptr[static_cast<size_t>(i) + 1] = static_cast<int32_t>(csr.indices.size());
    }
    return build_csr_frame(csr, is_complex, index, frame);
}

bool try_parse_coo_matrix_string(const std::string& raw, CsrMatrix& csr,
                                 bool& is_complex) {
    struct Entry {
        int row = 0;
        int col = 0;
        std::complex<double> value{0.0, 0.0};
    };
    std::vector<Entry> entries;
    int max_r = 0, max_c = 0;
    is_complex = false;
    size_t start = 0;
    while (start < raw.size()) {
        const size_t pos = raw.find('\n', start);
        const std::string line = trim_copy(raw.substr(
            start, pos == std::string::npos ? std::string::npos : pos - start));
        if (!line.empty()) {
            size_t p1 = 0;
            while (p1 < line.size() && !std::isspace(static_cast<unsigned char>(line[p1]))) ++p1;
            if (p1 == 0 || p1 >= line.size()) return false;
            const std::string rs = line.substr(0, p1);
            size_t p2 = p1;
            while (p2 < line.size() && std::isspace(static_cast<unsigned char>(line[p2]))) ++p2;
            size_t p3 = p2;
            while (p3 < line.size() && !std::isspace(static_cast<unsigned char>(line[p3]))) ++p3;
            if (p3 == p2) return false;
            const std::string cs = line.substr(p2, p3 - p2);
            const std::string vs = trim_copy(line.substr(p3));
            double rv = 0, cv = 0;
            if (!parse_double_token(rs, rv) || !parse_double_token(cs, cv)) return false;
            const int ri = static_cast<int>(rv), ci = static_cast<int>(cv);
            if (ri <= 0 || ci <= 0 || rv != ri || cv != ci) return false;
            std::complex<double> z;
            if (!parse_complex_token(vs, z)) return false;
            if (std::fabs(z.imag()) > 0.0 || vs.find('i') != std::string::npos ||
                vs.find('I') != std::string::npos)
                is_complex = true;
            entries.push_back(Entry{ri - 1, ci - 1, z});
            max_r = std::max(max_r, ri);
            max_c = std::max(max_c, ci);
        }
        if (pos == std::string::npos) break;
        start = pos + 1;
    }
    if (entries.empty() || max_r <= 0 || max_c <= 0) return false;
    std::sort(entries.begin(), entries.end(),
              [](const Entry& a, const Entry& b) {
                  if (a.row != b.row) return a.row < b.row;
                  return a.col < b.col;
              });
    csr = CsrMatrix{};
    csr.rows = max_r;
    csr.cols = max_c;
    csr.indptr.assign(static_cast<size_t>(max_r) + 1, 0);
    size_t idx = 0;
    for (int r = 0; r < max_r; ++r) {
        while (idx < entries.size() && entries[idx].row == r) {
            const int c = entries[idx].col;
            std::complex<double> sum = entries[idx].value;
            ++idx;
            while (idx < entries.size() && entries[idx].row == r &&
                   entries[idx].col == c) {
                sum += entries[idx].value;
                ++idx;
            }
            if (sum.real() != 0.0 || sum.imag() != 0.0) {
                csr.indices.push_back(c);
                csr.values.push_back(sum);
            }
        }
        csr.indptr[static_cast<size_t>(r) + 1] =
            static_cast<int32_t>(csr.indices.size());
    }
    return true;
}

json make_binary_placeholder(const BinaryFrame& frame) {
    json p = json::object();
    p["__mb_binary__"] = true;
    p["index"] = frame.header.value("index", 0);
    p["kind"] = frame.header.value("kind", std::string("dense"));
    p["dtype"] = frame.header.value("dtype", std::string("float64"));
    if (frame.header.contains("shape")) p["shape"] = frame.header["shape"];
    return p;
}

struct BinaryParamEncoder {
    std::string operation;
    std::vector<BinaryFrame> frames;

    void add_frame(BinaryFrame frame, json& out) {
        frame.header["index"] = static_cast<int>(frames.size());
        out = make_binary_placeholder(frame);
        frames.push_back(std::move(frame));
    }

    void encode_string(const std::string& raw, json& out) {
        if (raw.size() < kBinaryStringThreshold) return;
        if (operation == "linalg.sparse_solve" && raw.find('\n') != std::string::npos) {
            CsrMatrix csr;
            bool is_complex = false;
            if (try_parse_coo_matrix_string(raw, csr, is_complex)) {
                BinaryFrame frame;
                if (build_csr_frame(csr, is_complex, 0, frame)) {
                    add_frame(std::move(frame), out);
                    return;
                }
            }
        }
        std::vector<std::vector<std::complex<double>>> rows;
        bool is_complex = false;
        if (!parse_numeric_matrix_string(raw, rows, is_complex)) return;
        const size_t cells = rows.size() * rows.front().size();
        size_t nnz = 0;
        for (const auto& row : rows)
            for (const auto& z : row)
                if (z.real() != 0.0 || z.imag() != 0.0) ++nnz;
        BinaryFrame frame;
        if (cells >= 512 && nnz * 3 < cells) {
            if (build_csr_frame(rows, is_complex, 0, frame)) {
                add_frame(std::move(frame), out);
                return;
            }
        }
        if (build_dense_frame(rows, is_complex, 0, frame)) add_frame(std::move(frame), out);
    }

    void encode_array(const json& arr, json& out) {
        if (!arr.is_array() || arr.empty()) return;
        if (arr.size() >= kBinaryCellThreshold) {
            bool all_num = true;
            for (const auto& cell : arr) if (!cell.is_number() || cell.is_boolean()) { all_num = false; break; }
            if (all_num) {
                std::vector<std::complex<double>> vals;
                vals.reserve(arr.size());
                for (const auto& cell : arr) vals.emplace_back(cell.get<double>(), 0.0);
                BinaryFrame frame;
                frame.header = json{{"index", 0}, {"kind", "dense_vector"}, {"dtype", "float64"},
                                    {"shape", json::array({arr.size()})}};
                frame.payload.clear();
                frame.payload.reserve(vals.size() * 8);
                for (const auto& z : vals) {
                    char buf[8];
                    const double v = z.real();
                    std::memcpy(buf, &v, 8);
                    frame.payload.append(buf, 8);
                }
                add_frame(std::move(frame), out);
                return;
            }
        }
        if (!arr[0].is_array()) return;
        const size_t cols = arr[0].size();
        if (cols == 0) return;
        for (const auto& row : arr)
            if (!row.is_array() || row.size() != cols) return;
        if (arr.size() * cols < kBinaryCellThreshold) return;
        bool real_matrix = true, complex_matrix = true;
        for (const auto& row : arr) {
            for (const auto& cell : row) {
                if (!cell.is_number() || cell.is_boolean()) real_matrix = false;
                if (!(cell.is_array() && cell.size() == 2 &&
                      cell[0].is_number() && cell[1].is_number()))
                    complex_matrix = false;
            }
        }
        if (!real_matrix && !complex_matrix) return;
        std::vector<std::vector<std::complex<double>>> rows(
            arr.size(), std::vector<std::complex<double>>(cols));
        bool is_complex = complex_matrix;
        for (size_t i = 0; i < arr.size(); ++i) {
            for (size_t j = 0; j < cols; ++j) {
                const auto& cell = arr[i][j];
                if (real_matrix) rows[i][j] = std::complex<double>(cell.get<double>(), 0.0);
                else rows[i][j] = std::complex<double>(cell[0].get<double>(), cell[1].get<double>());
            }
        }
        BinaryFrame frame;
        if (build_dense_frame(rows, is_complex, 0, frame)) add_frame(std::move(frame), out);
    }

    void encode_value(const json& val, json& out) {
        if (val.is_string()) {
            encode_string(val.get<std::string>(), out);
            return;
        }
        if (val.is_array()) {
            encode_array(val, out);
            return;
        }
        if (val.is_object()) {
            if (val.contains("__mb_binary__")) return;
            json obj = json::object();
            for (auto it = val.begin(); it != val.end(); ++it) {
                json child = it.value();
                encode_value(it.value(), child);
                obj[it.key()] = std::move(child);
            }
            out = std::move(obj);
        }
    }

    void encode_params(json& params) {
        if (!params.is_object()) return;
        json out = json::object();
        for (auto it = params.begin(); it != params.end(); ++it) {
            json child = it.value();
            encode_value(it.value(), child);
            out[it.key()] = std::move(child);
        }
        params = std::move(out);
    }
};

bool decode_csr_frame(const BinaryFrame& frame, json& out, std::string& error) {
    (void)frame;
    (void)out;
    error = "CSR frames are request-only";
    return false;
}

bool decode_dense_frame(const BinaryFrame& frame, json& out, std::string& error) {
    const std::string dtype = frame.header.value("dtype", std::string());
    const std::string kind = frame.header.value("kind", std::string());
    if (kind == "csr") return decode_csr_frame(frame, out, error);
    if (!frame.header.contains("shape") || !frame.header["shape"].is_array() ||
        frame.header["shape"].empty()) {
        error = "binary frame missing shape";
        return false;
    }
    const json& shape = frame.header["shape"];
    if (dtype != "float64" && dtype != "complex128") {
        error = "binary frame has unsupported dtype " + dtype;
        return false;
    }
    const size_t elem_size = dtype == "complex128" ? 16 : 8;
    if (shape.size() == 1) {
        const size_t n = shape[0].get<size_t>();
        if (frame.payload.size() != n * elem_size) {
            error = "binary frame payload length mismatch";
            return false;
        }
        json arr = json::array();
        for (size_t i = 0; i < n; ++i) {
            const char* p = frame.payload.data() + i * elem_size;
            double re = 0.0, im = 0.0;
            std::memcpy(&re, p, 8);
            if (dtype == "complex128") std::memcpy(&im, p + 8, 8);
            if (dtype == "complex128") arr.push_back(json::array({re, im}));
            else arr.push_back(re);
        }
        out = std::move(arr);
        return true;
    }
    if (shape.size() == 2) {
        const size_t r = shape[0].get<size_t>();
        const size_t c = shape[1].get<size_t>();
        if (frame.payload.size() != r * c * elem_size) {
            error = "binary frame payload length mismatch";
            return false;
        }
        json rows = json::array();
        size_t idx = 0;
        for (size_t i = 0; i < r; ++i) {
            json row = json::array();
            for (size_t j = 0; j < c; ++j) {
                const char* p = frame.payload.data() + idx * elem_size;
                ++idx;
                double re = 0.0, im = 0.0;
                std::memcpy(&re, p, 8);
                if (dtype == "complex128") std::memcpy(&im, p + 8, 8);
                if (dtype == "complex128") row.push_back(json::array({re, im}));
                else row.push_back(re);
            }
            rows.push_back(std::move(row));
        }
        out = std::move(rows);
        return true;
    }
    error = "binary frame shape unsupported";
    return false;
}

void replace_binary_placeholders(json& j, const std::map<int, json>& decoded) {
    if (j.is_object()) {
        if (j.contains("__mb_binary__") && j["__mb_binary__"].is_boolean() &&
            j["__mb_binary__"].get<bool>() && j.contains("index") &&
            j["index"].is_number_integer()) {
            const int idx = j["index"].get<int>();
            auto it = decoded.find(idx);
            if (it != decoded.end()) {
                j = it->second;
                return;
            }
        }
        for (auto it = j.begin(); it != j.end(); ++it)
            replace_binary_placeholders(it.value(), decoded);
    } else if (j.is_array()) {
        for (auto& item : j) replace_binary_placeholders(item, decoded);
    }
}

} // namespace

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
