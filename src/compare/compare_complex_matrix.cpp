// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_complex_matrix.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

// ---------------------------------------------------------------------------
// Complex matrices/vectors helpers
// ---------------------------------------------------------------------------


bool is_num_pair(const json& x) {
    return x.is_array() && x.size() == 2 && x[0].is_number() && x[1].is_number();
}

bool cell_is_complex_marker(const json& x) {
    if (is_num_pair(x)) return true;
    if (x.is_string()) {
        std::string s = x.get<std::string>();
        return has_imaginary_token(s) || s.find(',') != std::string::npos;
    }
    return false;
}

// Detect expected JSON representing a complex matrix (rows -> cols -> pair/string)
// or a complex vector (entries -> pair/string).  `as_matrix` distinguishes:
// 3-deep is matrix, 2-deep with pair/string entries is vector.
bool expected_is_complex_matrix(const json& exp) {
    if (!exp.is_array() || exp.empty()) return false;
    for (const auto& row : exp) {
        if (!row.is_array() || row.empty()) return false;
        for (const auto& cell : row) {
            if (cell.is_array()) {
                if (!is_num_pair(cell)) return false;
            } else if (!cell_is_complex_marker(cell)) {
                return false;
            }
        }
    }
    bool has_pair = false;
    for (const auto& row : exp)
        for (const auto& cell : row)
            if (cell.is_array() || (cell.is_string() && cell_is_complex_marker(cell))) has_pair = true;
    return has_pair;
}

bool expected_is_complex_scalar(const json& exp) {
    if (is_num_pair(exp)) return false; // shape-ambiguous with a 2-vector; handled contextually
    if (exp.is_string()) return has_imaginary_token(exp.get<std::string>());
    return false;
}

bool expected_is_complex_vector(const json& exp) {
    if (!exp.is_array() || exp.empty()) return false;
    for (const auto& cell : exp) {
        if (cell.is_array()) {
            if (!is_num_pair(cell)) return false;
        } else if (!(cell.is_number() || cell.is_string())) {
            return false;
        }
    }
    // If entries are all arrays of 2 numbers this could also be a real 2-column matrix.
    bool any_pair = false;
    for (const auto& cell : exp) if (is_num_pair(cell)) any_pair = true;
    return any_pair;
}

std::optional<cd> expected_cell_complex(const json& cell) {
    if (cell.is_number()) return cd(cell.get<double>(), 0);
    if (is_num_pair(cell)) return cd(cell[0].get<double>(), cell[1].get<double>());
    if (cell.is_string()) {
        cd z;
        if (eval_complex_expr(cell.get<std::string>(), z)) return z;
        return parse_complex_token(cell.get<std::string>());
    }
    return std::nullopt;
}

CMatrix expected_cmatrix(const json& exp) {
    CMatrix out;
    if (!exp.is_array()) return out;
    for (const auto& row : exp) {
        if (!row.is_array()) return {};
        std::vector<cd> r;
        for (const auto& cell : row) {
            auto z = expected_cell_complex(cell);
            if (!z) return {};
            r.push_back(*z);
        }
        out.push_back(r);
    }
    return out;
}

std::vector<cd> expected_cvector(const json& exp) {
    std::vector<cd> out;
    if (!exp.is_array()) return out;
    for (const auto& cell : exp) {
        auto z = expected_cell_complex(cell);
        if (!z) return {};
        out.push_back(*z);
    }
    return out;
}

bool eval_complex_cell(const std::string& raw, cd& out) {
    if (eval_complex_expr(raw, out)) return true;
    // Strip enclosing braces/parens again for simple pair notation.
    std::string t = trim(raw);
    if (t.size() >= 2 && t.front() == '(' && t.back() == ')') {
        std::string inner = trim(t.substr(1, t.size() - 2));
        auto cells = split_top(inner, ",");
        if (cells.size() == 2) {
            cd a, b;
            if (eval_complex_expr(cells[0], a) && eval_complex_expr(cells[1], b)) {
                out = cd(a.real(), b.real());
                return true;
            }
        }
    }
    return false;
}

bool parse_complex_matrix_text(const std::string& raw, CMatrix& m) {
    std::string s = trim(raw);
    if (s.empty()) return false;
    // LaTeX matrix env.
    for (const char* env : {"pmatrix", "bmatrix", "matrix", "smallmatrix"}) {
        std::string beg = std::string("\\begin{") + env + "}";
        size_t bp = s.find(beg);
        if (bp == std::string::npos) continue;
        std::string endtok = std::string("\\end{") + env + "}";
        size_t ep = s.find(endtok, bp + beg.size());
        if (ep == std::string::npos) return false;
        std::string body = s.substr(bp + beg.size(), ep - (bp + beg.size()));
        std::string norm;
        for (size_t i = 0; i < body.size(); ++i) {
            if (body[i] == '\\' && i + 1 < body.size() && body[i + 1] == '\\') {
                norm.push_back(';'); ++i;
            } else norm.push_back(body[i]);
        }
        auto row_strs = split_top(norm, ";");
        CMatrix rows;
        for (auto& rs : row_strs) {
            if (trim(rs).empty()) continue;
            auto cells = split_top(rs, "&");
            std::vector<cd> row;
            for (auto& cell : cells) {
                cd z;
                if (!eval_complex_cell(cell, z)) { row.clear(); break; }
                row.push_back(z);
            }
            if (!row.empty()) rows.push_back(row);
        }
        if (!rows.empty()) { m = rows; return true; }
    }
    if (s.find("[[") != std::string::npos) {
        size_t open = s.find("[[");
        size_t i = open;
        int depth = 0;
        size_t close = std::string::npos;
        for (; i < s.size(); ++i) {
            if (s[i] == '[') ++depth;
            else if (s[i] == ']') {
                --depth;
                if (depth == 0) { close = i; break; }
            }
        }
        if (close == std::string::npos) return false;
        std::string body = trim(s.substr(open + 1, close - open - 1));
        CMatrix rows;
        if (!body.empty() && body.front() == '[') {
            size_t pos = 0;
            while (pos < body.size()) {
                while (pos < body.size() && (std::isspace(static_cast<unsigned char>(body[pos])) ||
                                             body[pos] == ',' || body[pos] == ';')) ++pos;
                if (pos >= body.size()) break;
                if (body[pos] != '[') break;
                size_t rstart = pos;
                int d = 0;
                size_t rend = std::string::npos;
                for (size_t k = pos; k < body.size(); ++k) {
                    if (body[k] == '[') ++d;
                    else if (body[k] == ']') {
                        --d;
                        if (d == 0) { rend = k; break; }
                    }
                }
                if (rend == std::string::npos) return false;
                std::string inner = body.substr(rstart + 1, rend - rstart - 1);
                auto cells = split_top(inner, ",");
                std::vector<cd> row;
                for (auto& cell : cells) {
                    cd z;
                    if (!eval_complex_cell(cell, z)) { row.clear(); break; }
                    row.push_back(z);
                }
                if (row.empty()) return false;
                rows.push_back(row);
                pos = rend + 1;
            }
        } else {
            auto row_strs = split_top(body, ";");
            for (auto& rs : row_strs) {
                std::string r = trim(rs);
                if (r.size() >= 2 && r.front() == '[' && r.back() == ']') r = r.substr(1, r.size() - 2);
                auto cells = split_top(r, ",");
                std::vector<cd> row;
                for (auto& cell : cells) {
                    cd z;
                    if (!eval_complex_cell(cell, z)) { row.clear(); break; }
                    row.push_back(z);
                }
                if (!row.empty()) rows.push_back(row);
            }
        }
        if (!rows.empty()) { m = rows; return true; }
    }
    if (s.front() == '[' && s.back() == ']' && s.find(';') != std::string::npos) {
        std::string body = s.substr(1, s.size() - 2);
        auto row_strs = split_top(body, ";");
        CMatrix rows;
        for (auto& rs : row_strs) {
            auto cells = split_top(rs, ",");
            std::vector<cd> row;
            for (auto& cell : cells) {
                cd z;
                if (!eval_complex_cell(cell, z)) { row.clear(); break; }
                row.push_back(z);
            }
            if (!row.empty()) rows.push_back(row);
        }
        if (!rows.empty()) { m = rows; return true; }
    }
    return false;
}

CMatrix extract_got_cmatrix(const json& ans) {
    // Named values first.
    NamedMap nm = collect_named(ans);
    for (const auto& kv : nm) {
        for (const auto& v : kv.second) {
            if (v.is_string()) {
                std::string t = v.get<std::string>();
                if (t.find("[[") != std::string::npos ||
                    t.find("\\begin{") != std::string::npos) {
                    CMatrix m;
                    if (parse_complex_matrix_text(t.substr(t.find("[[") == std::string::npos
                                                               ? t.find("\\begin{")
                                                               : t.find("[[")), m))
                        return m;
                }
            } else if (v.is_array() && !v.empty() && v[0].is_array()) {
                // Could already be a JSON numeric matrix or pair matrix.
                CMatrix m;
                bool ok = true;
                for (const auto& row : v) {
                    if (!row.is_array()) { ok = false; break; }
                    std::vector<cd> r;
                    for (const auto& cell : row) {
                        if (cell.is_number()) r.push_back(cd(cell.get<double>(), 0));
                        else if (is_num_pair(cell)) r.push_back(cd(cell[0].get<double>(), cell[1].get<double>()));
                        else if (cell.is_string()) {
                            cd z;
                            if (eval_complex_expr(cell.get<std::string>(), z)) r.push_back(z);
                            else { ok = false; break; }
                        } else { ok = false; break; }
                    }
                    if (!ok) break;
                    if (!r.empty()) m.push_back(r);
                }
                if (ok && !m.empty()) return m;
            }
        }
    }
    for (const auto& s : candidate_strings(ans)) {
        size_t pos = 0;
        size_t begin = s.find("[[");
        if (begin == std::string::npos) {
            begin = s.find("\\begin{");
            if (begin == std::string::npos) continue;
        }
        pos = begin;
        CMatrix m;
        if (parse_complex_matrix_text(s.substr(pos), m)) return m;
    }
    return {};
}

bool extract_got_cvector(const json& ans, std::vector<cd>& out) {
    // Named array values or strings in solution text.
    NamedMap nm = collect_named(ans);
    auto try_string = [&](const std::string& raw) -> bool {
        std::vector<cd> vec;
        std::string t = trim(raw);
        // Strip assignment prefix if present.
        size_t eq = find_top_eq(t);
        if (eq != std::string::npos) t = trim(t.substr(eq + 1));
        if (t.size() < 2) return false;
        if (!((t.front() == '(' && t.back() == ')') || (t.front() == '[' && t.back() == ']')))
            return false;
        if (t.rfind("[[", 0) == 0 || t.find("[[") != std::string::npos) return false;
        std::string inner = t.substr(1, t.size() - 2);
        auto cells = split_top(inner, ",");
        if (cells.size() < 2) return false;
        for (auto& cell : cells) {
            cd z;
            if (!eval_complex_cell(cell, z)) return false;
            vec.push_back(z);
        }
        out = vec;
        return true;
    };
    if (ans.is_object() && ans.contains("solution") && ans["solution"].is_string()) {
        if (try_string(ans["solution"].get<std::string>())) return true;
    }
    for (const auto& kv : nm) {
        for (const auto& v : kv.second) {
            if (v.is_string()) {
                if (try_string(v.get<std::string>())) return true;
            } else if (v.is_array() && !v.empty()) {
                std::vector<cd> vec;
                bool ok = true;
                for (const auto& cell : v) {
                    if (cell.is_number()) vec.push_back(cd(cell.get<double>(), 0));
                    else if (is_num_pair(cell)) vec.push_back(cd(cell[0].get<double>(), cell[1].get<double>()));
                    else if (cell.is_string()) {
                        cd z;
                        if (eval_complex_cell(cell.get<std::string>(), z)) vec.push_back(z);
                        else { ok = false; break; }
                    } else { ok = false; break; }
                }
                if (ok && !vec.empty()) { out = vec; return true; }
            }
        }
    }
    for (const auto& s : candidate_strings(ans)) if (try_string(s)) return true;
    // Last-resort scalar wrapped as one element.
    auto cl = answer_complex_list(ans);
    if (!cl.empty()) { out = cl; return true; }
    return false;
}

bool cmatrix_equal(const CMatrix& a, const CMatrix& b, double abs_tol, double rel_tol) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].size() != b[i].size()) return false;
        for (size_t j = 0; j < a[i].size(); ++j)
            if (!close_complex(a[i][j], b[i][j], abs_tol, rel_tol)) return false;
    }
    return true;
}

bool cvector_equal(const std::vector<cd>& a, const std::vector<cd>& b,
                   double abs_tol, double rel_tol) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        if (!close_complex(a[i], b[i], abs_tol, rel_tol)) return false;
    return true;
}

} // namespace detail
} // namespace answer_compare
