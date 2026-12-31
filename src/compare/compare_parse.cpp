// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_parse.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

// ---------------------------------------------------------------------------
// Basic parsing helpers
// ---------------------------------------------------------------------------

bool starts_number(const std::string& s, size_t i, size_t& begin, size_t& end) {
    begin = i;
    size_t j = i;
    if (j < s.size() && (s[j] == '+' || s[j] == '-')) {
        if (j + 1 >= s.size()) return false;
        if (!(std::isdigit(static_cast<unsigned char>(s[j + 1])) || s[j + 1] == '.')) return false;
        ++j;
    }
    if (j >= s.size()) return false;
    bool digits = false;
    while (j < s.size() && std::isdigit(static_cast<unsigned char>(s[j]))) { digits = true; ++j; }
    if (j < s.size() && s[j] == '.') {
        ++j;
        while (j < s.size() && std::isdigit(static_cast<unsigned char>(s[j]))) { digits = true; ++j; }
    }
    if (!digits) return false;
    if (j < s.size() && (s[j] == 'e' || s[j] == 'E')) {
        size_t k = j + 1;
        if (k < s.size() && (s[k] == '+' || s[k] == '-')) ++k;
        size_t d0 = k;
        while (k < s.size() && std::isdigit(static_cast<unsigned char>(s[k]))) ++k;
        if (k > d0) j = k;
    }
    end = j;
    return true;
}

// Split top-level text by delimiter chars, respecting () [] {}.
std::vector<std::string> split_top(const std::string& s, const std::string& dels) {
    std::vector<std::string> out;
    int d1 = 0, d2 = 0, d3 = 0;
    size_t start = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        if (c == '(') ++d1;
        else if (c == ')') d1 = std::max(0, d1 - 1);
        else if (c == '[') ++d2;
        else if (c == ']') d2 = std::max(0, d2 - 1);
        else if (c == '{') ++d3;
        else if (c == '}') d3 = std::max(0, d3 - 1);
        if (d1 == 0 && d2 == 0 && d3 == 0 && dels.find(c) != std::string::npos) {
            out.push_back(trim(s.substr(start, i - start)));
            start = i + 1;
        }
    }
    out.push_back(trim(s.substr(start)));
    return out;
}

// Find the first top-level '=' in s; returns npos if none.
size_t find_top_eq(const std::string& s) {
    int d1 = 0, d2 = 0, d3 = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        if (c == '(') ++d1;
        else if (c == ')') d1 = std::max(0, d1 - 1);
        else if (c == '[') ++d2;
        else if (c == ']') d2 = std::max(0, d2 - 1);
        else if (c == '{') ++d3;
        else if (c == '}') d3 = std::max(0, d3 - 1);
        else if (c == '=' && d1 == 0 && d2 == 0 && d3 == 0) return i;
    }
    return std::string::npos;
}

// Geometry/ODE numeric fields sometimes use '~' for an approximate value;
// accept it as an assignment separator when no exact '=' is present.
size_t find_top_approx_sep(const std::string& s) {
    int d1 = 0, d2 = 0, d3 = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        if (c == '(') ++d1;
        else if (c == ')') d1 = std::max(0, d1 - 1);
        else if (c == '[') ++d2;
        else if (c == ']') d2 = std::max(0, d2 - 1);
        else if (c == '{') ++d3;
        else if (c == '}') d3 = std::max(0, d3 - 1);
        else if ((c == '~' || c == '\xE2') && d1 == 0 && d2 == 0 && d3 == 0) {
            if (c == '~') return i;
            if (i + 2 < s.size() && (unsigned char)s[i + 1] == 0x88 &&
                (unsigned char)s[i + 2] == 0xBC)
                return i;
        }
    }
    return std::string::npos;
}

bool eval_real_cell(const std::string& cell, double& out) {
    std::string c = trim(cell);
    if (c.empty()) return false;
    if (eval_expr_strict(c, nullptr, out)) return true;
    return false;
}

bool parse_matrix_text(const std::string& raw, std::vector<std::vector<double>>& m) {
    std::string s = trim(raw);
    if (s.empty()) return false;

    // LaTeX matrix environments: \begin{pmatrix} ... \end{pmatrix}
    for (const char* env : {"pmatrix", "bmatrix", "matrix", "smallmatrix"}) {
        std::string beg = std::string("\\begin{") + env + "}";
        size_t bp = s.find(beg);
        if (bp == std::string::npos) continue;
        std::string endtok = std::string("\\end{") + env + "}";
        size_t ep = s.find(endtok, bp + beg.size());
        if (ep == std::string::npos) return false;
        std::string body = s.substr(bp + beg.size(), ep - (bp + beg.size()));
        // Split rows on \\ (double backslash), cells on &.
        std::string norm;
        for (size_t i = 0; i < body.size(); ++i) {
            if (body[i] == '\\' && i + 1 < body.size() && body[i + 1] == '\\') {
                norm.push_back(';');
                ++i;
            } else norm.push_back(body[i]);
        }
        auto row_strs = split_top(norm, ";");
        std::vector<std::vector<double>> rows;
        for (auto& rs : row_strs) {
            if (trim(rs).empty()) continue;
            auto cells = split_top(rs, "&");
            std::vector<double> row;
            for (auto& cell : cells) {
                double v = 0;
                if (!eval_real_cell(cell, v)) { row.clear(); break; }
                row.push_back(v);
            }
            if (!row.empty()) rows.push_back(row);
        }
        if (!rows.empty()) { m = rows; return true; }
    }

    // Core JSON-ish nested matrix [[...],[...]] or [[...]; [...]]
    if (s.find("[[") != std::string::npos) {
        size_t open = s.find("[[");
        // Find matching closing double bracket or the matching bracket for the outer '['.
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
        std::string body = s.substr(open + 1, close - open - 1); // [ ... ] outer
        body = trim(body);
        std::vector<std::vector<double>> rows;
        if (!body.empty() && body.front() == '[') {
            // Collect each top-level [...] row.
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
                std::vector<double> row;
                for (auto& cell : cells) {
                    double v = 0;
                    if (!eval_real_cell(cell, v)) { row.clear(); break; }
                    row.push_back(v);
                }
                if (row.empty()) return false;
                rows.push_back(row);
                pos = rend + 1;
            }
        } else {
            // Semicolon-separated rows without inner brackets: "a, b; c, d"
            auto row_strs = split_top(body, ";");
            for (auto& rs : row_strs) {
                std::string r = trim(rs);
                if (r.size() >= 2 && r.front() == '[' && r.back() == ']') r = r.substr(1, r.size() - 2);
                auto cells = split_top(r, ",");
                std::vector<double> row;
                for (auto& cell : cells) {
                    double v = 0;
                    if (!eval_real_cell(cell, v)) { row.clear(); break; }
                    row.push_back(v);
                }
                if (!row.empty()) rows.push_back(row);
            }
        }
        if (!rows.empty()) { m = rows; return true; }
    }

    // Single-bracket semicolon matrix: [a, b; c, d]
    if (s.front() == '[' && s.back() == ']' && s.find("[[") == std::string::npos &&
        s.find(';') != std::string::npos) {
        std::string body = s.substr(1, s.size() - 2);
        auto row_strs = split_top(body, ";");
        std::vector<std::vector<double>> rows;
        for (auto& rs : row_strs) {
            auto cells = split_top(rs, ",");
            std::vector<double> row;
            for (auto& cell : cells) {
                double v = 0;
                if (!eval_real_cell(cell, v)) { row.clear(); break; }
                row.push_back(v);
            }
            if (!row.empty()) rows.push_back(row);
        }
        if (!rows.empty()) { m = rows; return true; }
    }
    return false;
}

bool parse_vector_text(const std::string& raw, std::vector<double>& out) {
    std::string s = trim(raw);
    if (s.size() < 2) return false;
    if (!((s.front() == '(' && s.back() == ')') || (s.front() == '[' && s.back() == ']')))
        return false;
    if (s.rfind("[[", 0) == 0) return false;
    std::string inner = s.substr(1, s.size() - 2);
    auto cells = split_top(inner, ",");
    if (cells.empty()) return false;
    std::vector<double> v;
    for (auto& cell : cells) {
        double x = 0;
        if (!eval_expr_strict(cell, nullptr, x)) return false;
        v.push_back(x);
    }
    out = v;
    return true;
}

json parse_value(const std::string& raw) {
    std::string s = trim(raw);
    if (s.empty()) return nullptr;
    // Complex-valued strings must stay textual: the real parser drops any
    // complex cell and could return a bogus partial real matrix. Detect the
    // imaginary unit as a token (not the 'i' inside sin/pi/increasing).
    bool complex_text = false;
    for (size_t p = 0; p < s.size() && !complex_text; ++p) {
        if (s[p] != 'i' && s[p] != 'I') continue;
        bool left_ok = p == 0 || (!std::isalnum(static_cast<unsigned char>(s[p - 1])) &&
                                  s[p - 1] != '_');
        bool right_ok = p + 1 == s.size() ||
                        (!std::isalnum(static_cast<unsigned char>(s[p + 1])) &&
                         s[p + 1] != '_');
        if (left_ok && right_ok) complex_text = true;
    }
    if (!complex_text) {
        // matrix
        if (s.find("[[") != std::string::npos || s.find("\\begin{") != std::string::npos ||
            (s.size() >= 2 && s.front() == '[' && s.back() == ']' && s.find(';') != std::string::npos)) {
            std::vector<std::vector<double>> m;
            if (parse_matrix_text(s, m)) {
                json j = json::array();
                for (auto& r : m) j.push_back(r);
                return j;
            }
        }
        // vector / parenthesized tuple
        std::vector<double> vec;
        if (parse_vector_text(s, vec)) return json(vec);
    }
    // numeric expression
    double v = 0;
    if (eval_expr_strict(s, nullptr, v)) return v;
    // Dimensionless numeric fields may carry a trailing angle unit.
    {
        std::string lower_s = lower(s);
        const std::string suffix = " deg";
        if (lower_s.size() > suffix.size() &&
            lower_s.compare(lower_s.size() - suffix.size(), suffix.size(), suffix) == 0) {
            std::string numeric = trim(s.substr(0, s.size() - suffix.size()));
            if (eval_expr_strict(numeric, nullptr, v)) return v;
        }
    }
    // strip trailing punctuation
    std::string t = s;
    while (!t.empty() && (t.back() == '.' || t.back() == ',' || t.back() == ';')) t.pop_back();
    if (eval_expr_strict(t, nullptr, v)) return v;
    // boolean-ish
    std::string lt = lower(s);
    if (lt == "yes" || lt == "true") return true;
    if (lt == "no" || lt == "false") return false;
    return s;
}

json answer_object(const std::string& answer_json) {
    try { return json::parse(answer_json); }
    catch (...) { return json{{"text", answer_json}, {"candidates", json::array({answer_json})}}; }
}

std::vector<std::string> candidate_strings(const json& ans) {
    std::vector<std::string> out;
    auto push = [&](const std::string& s) {
        std::string t = trim(s);
        if (!t.empty() && std::find(out.begin(), out.end(), t) == out.end()) out.push_back(t);
    };
    if (ans.is_string()) { push(ans.get<std::string>()); return out; }
    if (ans.contains("text") && ans["text"].is_string()) push(ans["text"].get<std::string>());
    if (ans.contains("candidates") && ans["candidates"].is_array())
        for (const auto& c : ans["candidates"]) if (c.is_string()) push(c.get<std::string>());
    for (const char* key : {"solution", "result_expr", "canonical_result", "solution_set", "simplified_result"}) {
        if (ans.contains(key) && ans[key].is_string()) push(ans[key].get<std::string>());
    }
    if (ans.contains("finite_solutions") && ans["finite_solutions"].is_array())
        for (const auto& c : ans["finite_solutions"])
            push(c.is_string() ? c.get<std::string>() : c.dump());
    if (ans.contains("functions") && ans["functions"].is_array())
        for (const auto& c : ans["functions"])
            push(c.is_string() ? c.get<std::string>() : c.dump());
    return out;
}

// ---------------------------------------------------------------------------
// Named assignment extraction (topic/ODE/geometry/LA responses)
// ---------------------------------------------------------------------------


void add_named(NamedMap& nm, const std::string& key, const json& val) {
    std::string k = trim(key);
    if (k.empty()) return;
    auto& vec = nm[k];
    if (std::find(vec.begin(), vec.end(), val) == vec.end()) vec.push_back(val);
}

void parse_assignments(const std::string& text, NamedMap& nm, int depth = 0);

void parse_rhs_inner_assignments(const std::string& rhs, NamedMap& nm, int depth) {
    if (depth > 6) return;
    std::string r = trim(rhs);
    if (r.size() >= 2 && r.front() == '(' && r.back() == ')')
        r = r.substr(1, r.size() - 2);
    parse_assignments(r, nm, depth + 1);
}

void parse_assignments(const std::string& text, NamedMap& nm, int depth) {
    if (depth > 6) return;
    std::string t = trim(text);
    if (t.empty()) return;
    // Split top-level by commas and newlines.
    std::string norm = t;
    for (char& c : norm) if (c == '\n') c = ',';
    auto parts = split_top(norm, ",");
    for (auto& part_raw : parts) {
        std::string part = trim(part_raw);
        if (part.empty()) continue;
        // Special pattern: "sigma = (sigma_1 = 3.1, sigma_2 = 1.3)".
        size_t eq = find_top_eq(part);
        size_t sep_len = 1;
        if (eq == std::string::npos) {
            size_t tilde = find_top_approx_sep(part);
            if (tilde != std::string::npos) {
                eq = tilde;
                sep_len = ((unsigned char)part[tilde] == 0xE2) ? 3 : 1;
            }
        }
        if (eq != std::string::npos) {
            std::string lhs = trim(part.substr(0, eq));
            std::string rhs = trim(part.substr(eq + sep_len));
            if (lhs.empty() || rhs.empty()) continue;
            json val = parse_value(rhs);
            add_named(nm, lhs, val);
            // If rhs is parenthesized and contains nested '=', parse nested assignments too.
            if (rhs.size() >= 2 && rhs.front() == '(' && rhs.back() == ')' && rhs.find('=') != std::string::npos)
                parse_rhs_inner_assignments(rhs, nm, depth);
            // Sometimes lhs itself is a compound list like "a = 1, b = 2" already split.
        } else {
            // If a parenthesized part contains assignments, parse inside.
            if (part.size() >= 2 && part.front() == '(' && part.back() == ')' && part.find('=') != std::string::npos)
                parse_rhs_inner_assignments(part, nm, depth);
        }
    }
}

NamedMap collect_named(const json& ans) {
    NamedMap nm;
    if (ans.is_object()) {
        if (ans.contains("fields") && ans["fields"].is_object()) {
            for (auto it = ans["fields"].begin(); it != ans["fields"].end(); ++it)
                add_named(nm, it.key(), it.value());
        }
        auto add_raw = [&](const char* key) {
            if (!ans.contains(key) || ans[key].is_null()) return;
            if (ans[key].is_string()) {
                std::string s = ans[key].get<std::string>();
                add_named(nm, key, parse_value(s));
                parse_assignments(s, nm);
            } else if (ans[key].is_object() && ans[key].contains("plain") &&
                       ans[key]["plain"].is_string()) {
                std::string s = ans[key]["plain"].get<std::string>();
                add_named(nm, key, parse_value(s));
                parse_assignments(s, nm);
            } else {
                add_named(nm, key, ans[key]);
            }
        };
        for (const char* key : {"solution", "canonical_result", "result_expr", "solution_set",
                                "simplified_result", "expression", "value", "result"})
            add_raw(key);
        if (ans.contains("functions") && ans["functions"].is_array()) {
            for (const auto& f : ans["functions"]) {
                if (f.is_string()) parse_assignments(f.get<std::string>(), nm);
            }
        }
        if (ans.contains("candidates") && ans["candidates"].is_array()) {
            for (const auto& c : ans["candidates"]) {
                if (c.is_string()) parse_assignments(c.get<std::string>(), nm);
            }
        }
    } else if (ans.is_string()) {
        parse_assignments(ans.get<std::string>(), nm);
    }
    return nm;
}

const json* find_named(const NamedMap& nm, const std::string& key) {
    auto it = nm.find(key);
    if (it != nm.end() && !it->second.empty()) return &it->second.front();
    // Case-insensitive / whitespace-insensitive fallback.
    std::string lk = lower(squeeze_ws(key));
    for (const auto& kv : nm) {
        if (lower(squeeze_ws(kv.first)) == lk && !kv.second.empty()) return &kv.second.front();
    }
    return nullptr;
}

const std::vector<json>* find_named_all(const NamedMap& nm, const std::string& key) {
    auto it = nm.find(key);
    if (it != nm.end() && !it->second.empty()) return &it->second;
    std::string lk = lower(squeeze_ws(key));
    for (const auto& kv : nm) {
        if (lower(squeeze_ws(kv.first)) == lk && !kv.second.empty()) return &kv.second;
    }
    return nullptr;
}

// ---------------------------------------------------------------------------
// Numeric extraction from answer object
// ---------------------------------------------------------------------------

void flatten_numbers_into(const json& j, std::vector<double>& out) {
    if (j.is_number()) { out.push_back(j.get<double>()); return; }
    if (j.is_string()) {
        double v = 0;
        if (eval_expr_strict(j.get<std::string>(), nullptr, v)) out.push_back(v);
        return;
    }
    if (j.is_array()) {
        for (const auto& x : j) flatten_numbers_into(x, out);
        return;
    }
    if (j.is_object()) {
        if (j.contains("value")) { flatten_numbers_into(j["value"], out); return; }
        if (j.contains("re") || j.contains("im")) {
            out.push_back(j.value("re", 0.0));
            out.push_back(j.value("im", 0.0));
            return;
        }
        // Never flatten arbitrary structured fields here.
    }
}

std::vector<double> answer_numbers(const json& ans) {
    std::vector<double> out;
    if (ans.is_object() && ans.contains("finite_solutions") && ans["finite_solutions"].is_array()) {
        for (const auto& v : ans["finite_solutions"]) {
            json pv = v.is_string() ? parse_value(v.get<std::string>()) : v;
            flatten_numbers_into(pv, out);
        }
        if (!out.empty()) return out;
    }
    // Prefer solution text if present and non-empty.
    if (ans.is_object() && ans.contains("solution")) {
        json pv = ans["solution"].is_string() ? parse_value(ans["solution"].get<std::string>()) : ans["solution"];
        if (pv.is_number() || pv.is_array()) {
            std::vector<double> cand;
            flatten_numbers_into(pv, cand);
            if (!cand.empty()) return cand;
        }
    }
    // Parse numbers from candidate strings with expression-aware scan.
    for (const auto& s : candidate_strings(ans)) {
        // First: if the whole candidate evaluates numerically, use it.
        double whole = 0;
        if (eval_expr_strict(s, nullptr, whole)) {
            out.push_back(whole);
            return out;
        }
        // Try named assignment values if this string contains '='.
        NamedMap nm;
        parse_assignments(s, nm);
        for (const auto& kv : nm) {
            for (const auto& val : kv.second) {
                if (val.is_number()) out.push_back(val.get<double>());
                else if (val.is_array()) {
                    bool all_num = true;
                    std::vector<double> tmp;
                    std::function<void(const json&)> rec = [&](const json& x) {
                        if (x.is_number()) tmp.push_back(x.get<double>());
                        else if (x.is_array()) { for (auto& y : x) rec(y); }
                        else all_num = false;
                    };
                    rec(val);
                    if (all_num) out.insert(out.end(), tmp.begin(), tmp.end());
                }
            }
        }
        if (!out.empty()) return out;
    }
    // Fallback plain number scanner.
    for (const auto& s : candidate_strings(ans)) {
        size_t i = 0;
        while (i < s.size()) {
            size_t b = 0, e = 0;
            char prev = i ? s[i - 1] : '\0';
            bool ok = false;
            if (!(std::isalpha(static_cast<unsigned char>(prev)) || prev == '_' || prev == '^'))
                ok = starts_number(s, i, b, e);
            if (!ok) { ++i; continue; }
            try {
                std::string tok = s.substr(b, e - b);
                double v = std::stod(tok);
                // Absorb a simple rational suffix.
                if (e < s.size() && s[e] == '/') {
                    size_t nb = 0, ne = 0;
                    if (starts_number(s, e + 1, nb, ne) && s[e + 1] != '-' && s[e + 1] != '+') {
                        double den = std::stod(s.substr(nb, ne - nb));
                        if (den != 0) { v /= den; e = ne; }
                    }
                }
                out.push_back(v);
                i = e;
            } catch (...) { ++i; }
        }
    }
    return out;
}

std::vector<std::string> expression_candidates(const json& ans) {
    std::vector<std::string> out;
    auto add = [&](const std::string& s) {
        std::string t = trim(s);
        if (t.empty()) return;
        if (std::find(out.begin(), out.end(), t) == out.end()) out.push_back(t);
    };
    if (ans.is_string()) { add(ans.get<std::string>()); return out; }
    for (const char* key : {"result_expr", "canonical_result", "simplified_result", "solution", "text"}) {
        if (ans.contains(key) && ans[key].is_string()) add(ans[key].get<std::string>());
    }
    if (ans.contains("candidates") && ans["candidates"].is_array())
        for (const auto& c : ans["candidates"]) if (c.is_string()) add(c.get<std::string>());
    if (ans.contains("functions") && ans["functions"].is_array())
        for (const auto& c : ans["functions"]) if (c.is_string()) {
            const std::string s = c.get<std::string>();
            add(s);
            size_t sep = find_top_eq(s);
            size_t sep_len = 1;
            if (sep == std::string::npos) {
                sep = find_top_approx_sep(s);
                if (sep != std::string::npos)
                    sep_len = ((unsigned char)s[sep] == 0xE2) ? 3 : 1;
            }
            if (sep != std::string::npos) add(s.substr(sep + sep_len));
        }
    return out;
}

} // namespace detail
} // namespace answer_compare
