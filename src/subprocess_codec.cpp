// SPDX-License-Identifier: GPL-3.0-or-later
// Subprocess adapter binary-frame codecs and parameter encoders.
#include "engine_adapter.hpp"
#include "subprocess_internal.hpp"

namespace engine {
namespace detail {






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


} // namespace detail
} // namespace engine
