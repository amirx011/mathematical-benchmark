// SPDX-License-Identifier: GPL-3.0-or-later
// Shared internal declarations for subprocess adapter protocol codecs.
#pragma once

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
namespace detail {

using json = nlohmann::json;
enum class ReadStatus { Line, Done, Timeout, Eof, Error };

struct BinaryFrame {
    json header;
    std::string payload;
};

constexpr size_t kBinaryStringThreshold = 512;
constexpr size_t kBinaryCellThreshold = 256;

struct CsrMatrix {
    int rows = 0;
    int cols = 0;
    std::vector<int32_t> indptr;
    std::vector<int32_t> indices;
    std::vector<std::complex<double>> values;
};

std::string trim_copy(const std::string& s);
void append_le32(std::string& out, uint32_t v);
void append_le64(std::string& out, uint64_t v);
uint32_t load_le32(const char* p);
uint64_t load_le64(const char* p);
std::string encode_binary_frame(const json& header, const std::string& payload);
bool parse_double_token(const std::string& raw, double& out);
bool parse_complex_token(const std::string& raw, std::complex<double>& out);
std::vector<std::string> split_numeric_cells(const std::string& row, char delim);
std::vector<std::string> split_ws_cells(const std::string& row);
bool parse_numeric_matrix_string(const std::string& raw, std::vector<std::vector<std::complex<double>>>& rows, bool& is_complex);
bool build_dense_frame(const std::vector<std::vector<std::complex<double>>>& rows, bool is_complex, int index, BinaryFrame& frame);
bool build_csr_frame(const CsrMatrix& csr, bool is_complex, int index, BinaryFrame& frame);
bool build_csr_frame(const std::vector<std::vector<std::complex<double>>>& rows, bool is_complex, int index, BinaryFrame& frame);
bool try_parse_coo_matrix_string(const std::string& raw, CsrMatrix& csr, bool& is_complex);
json make_binary_placeholder(const BinaryFrame& frame);
bool decode_csr_frame(const BinaryFrame& frame, json& out, std::string& error);
bool decode_dense_frame(const BinaryFrame& frame, json& out, std::string& error);
void replace_binary_placeholders(json& j, const std::map<int, json>& decoded);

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

} // namespace detail
} // namespace engine
