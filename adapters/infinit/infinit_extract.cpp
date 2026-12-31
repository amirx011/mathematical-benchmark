// SPDX-License-Identifier: GPL-3.0-or-later
// Shared text, IR, polynomial and system-solution extraction helpers.
#include "infinit_internal.hpp"

namespace infinit_adapter {
namespace detail {

std::string trimmed_copy(const std::string& s) {
    size_t b = 0, e = s.size();
    while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

std::string topic_solution_text(const json& d) {
    auto inspect = [](const json& src) -> std::string {
        if (!src.is_object()) return "";
        if (src.contains("solution") && !src["solution"].is_null()) {
            const json& s = src["solution"];
            if (s.is_string()) return s.get<std::string>();
            if (s.is_object()) {
                for (const char* key : {"plain", "text"}) {
                    if (s.contains(key) && s[key].is_string())
                        return s[key].get<std::string>();
                }
            }
        }
        if (src.contains("canonical_result") && src["canonical_result"].is_string())
            return src["canonical_result"].get<std::string>();
        return "";
    };
    if (d.is_object() && d.contains("raw_result") && d["raw_result"].is_object()) {
        std::string raw = inspect(d["raw_result"]);
        if (!raw.empty()) return raw;
    }
    return inspect(d);
}

bool topic_solution_is_explicit(const json& d) {
    std::string text = trimmed_copy(topic_solution_text(d));
    if (text.empty()) return false;
    const size_t eq = text.find('=');
    if (eq != std::string::npos) {
        std::string lhs = trimmed_copy(text.substr(0, eq));
        lhs.erase(std::remove_if(lhs.begin(), lhs.end(),
                                 [](unsigned char ch) { return std::isspace(ch) != 0; }),
                  lhs.end());
        if (lhs == "y" || lhs == "y(x)") text = trimmed_copy(text.substr(eq + 1));
    }
    if (text.find('\'') != std::string::npos ||
        text.find("\xE2\x80\xB2") != std::string::npos ||
        text.find("Derivative(") != std::string::npos ||
        text.find("derivative(") != std::string::npos ||
        text.find("diff(") != std::string::npos)
        return false;
    for (size_t i = 0; i < text.size();) {
        const unsigned char ch = static_cast<unsigned char>(text[i]);
        if (std::isalpha(ch) || ch == '_') {
            size_t j = i + 1;
            while (j < text.size() &&
                   (std::isalnum(static_cast<unsigned char>(text[j])) || text[j] == '_'))
                ++j;
            if (text.compare(i, j - i, "y") == 0) return false;
            i = j;
        } else {
            ++i;
        }
    }
    return true;
}


// ---------------------------------------------------------------------------
// Structured field extraction (Section 1 schema mapping)
// ---------------------------------------------------------------------------

std::string lower_copy(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    return s;
}

bool parse_simple_double(const std::string& raw, double& out) {
    std::string s = trimmed_copy(raw);
    if (s.empty()) return false;
    if (s.front() == '+') s.erase(s.begin());
    const size_t slash = s.find('/');
    if (slash != std::string::npos && slash > 0 &&
        s.find('/', slash + 1) == std::string::npos) {
        double a = 0.0, b = 0.0;
        if (!parse_simple_double(s.substr(0, slash), a) ||
            !parse_simple_double(s.substr(slash + 1), b) || b == 0.0)
            return false;
        out = a / b;
        return true;
    }
    char* end = nullptr;
    const char* start = s.c_str();
    double v = std::strtod(start, &end);
    if (end == start) return false;
    while (*end && std::isspace(static_cast<unsigned char>(*end))) ++end;
    if (*end != '\0') return false;
    out = v;
    return true;
}

json number_or_int_json(const std::string& raw) {
    std::string s = trimmed_copy(raw);
    if (s.empty()) return nullptr;
    char* end = nullptr;
    long long iv = std::strtoll(s.c_str(), &end, 10);
    if (end != s.c_str()) {
        while (*end && std::isspace(static_cast<unsigned char>(*end))) ++end;
        if (*end == '\0' && errno != ERANGE) return json(iv);
    }
    double dv = 0.0;
    if (parse_simple_double(s, dv)) return json(dv);
    return json(s);
}

std::vector<std::string> split_top_level(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::string cur;
    int depth = 0;
    for (char c : s) {
        if (c == '(' || c == '[' || c == '{') ++depth;
        else if (c == ')' || c == ']' || c == '}') {
            if (depth > 0) --depth;
        }
        if (c == sep && depth == 0) {
            out.push_back(trimmed_copy(cur));
            cur.clear();
        } else {
            cur.push_back(c);
        }
    }
    out.push_back(trimmed_copy(cur));
    return out;
}

bool ir_has_symbol(const json& ir, const std::string& var) {
    if (!ir.is_object()) return false;
    const std::string kind = ir.value("kind", std::string());
    if (kind == "symbol") return ir.value("name", std::string()) == var;
    if (ir.contains("args") && ir["args"].is_array()) {
        for (const auto& a : ir["args"])
            if (ir_has_symbol(a, var)) return true;
    }
    return false;
}

bool ir_has_call(const json& ir) {
    if (!ir.is_object()) return false;
    if (ir.value("kind", std::string()) == "call") return true;
    if (ir.contains("args") && ir["args"].is_array()) {
        for (const auto& a : ir["args"])
            if (ir_has_call(a)) return true;
    }
    return false;
}

bool ir_to_number(const json& ir, const std::string& var, double x, double& out) {
    if (!ir.is_object()) return false;
    const std::string kind = ir.value("kind", std::string());
    if (kind == "number") {
        return parse_simple_double(ir.value("value", std::string()), out);
    }
    if (kind == "symbol") {
        const std::string name = ir.value("name", std::string());
        if (!var.empty() && name == var) { out = x; return true; }
        if (name == "pi") { out = 3.14159265358979323846; return true; }
        if (name == "e") { out = 2.71828182845904523536; return true; }
        return false;
    }
    if (kind == "list") return false;
    if (kind == "neg" && ir.contains("args") && ir["args"].is_array() &&
        ir["args"].size() == 1) {
        double v = 0.0;
        if (!ir_to_number(ir["args"][0], var, x, v)) return false;
        out = -v;
        return true;
    }
    if ((kind == "add" || kind == "mul") && ir.contains("args") &&
        ir["args"].is_array()) {
        double acc = (kind == "add") ? 0.0 : 1.0;
        for (const auto& a : ir["args"]) {
            double v = 0.0;
            if (!ir_to_number(a, var, x, v)) return false;
            if (kind == "add") acc += v; else acc *= v;
        }
        out = acc;
        return true;
    }
    if (kind == "pow" && ir.contains("args") && ir["args"].is_array() &&
        ir["args"].size() == 2) {
        double b = 0.0, e = 0.0;
        if (!ir_to_number(ir["args"][0], var, x, b) ||
            !ir_to_number(ir["args"][1], var, x, e))
            return false;
        out = std::pow(b, e);
        return true;
    }
    if (kind == "call" && ir.contains("args") && ir["args"].is_array() &&
        !ir["args"].empty()) {
        std::string name = lower_copy(ir.value("name", std::string()));
        double a = 0.0;
        if (!ir_to_number(ir["args"][0], var, x, a)) return false;
        if (name == "sin") out = std::sin(a);
        else if (name == "cos") out = std::cos(a);
        else if (name == "tan") out = std::tan(a);
        else if (name == "asin" || name == "arcsin") out = std::asin(a);
        else if (name == "acos" || name == "arccos") out = std::acos(a);
        else if (name == "atan" || name == "arctan") out = std::atan(a);
        else if (name == "sinh") out = std::sinh(a);
        else if (name == "cosh") out = std::cosh(a);
        else if (name == "tanh") out = std::tanh(a);
        else if (name == "exp") out = std::exp(a);
        else if (name == "ln" || name == "log") out = std::log(a);
        else if (name == "sqrt") out = std::sqrt(a);
        else if (name == "abs") out = std::fabs(a);
        else return false;
        return true;
    }
    return false;
}


void poly_trim(Poly& p) {
    while (p.size() > 1 && std::fabs(p.back()) < 1e-12) p.pop_back();
}

Poly poly_add(const Poly& a, const Poly& b) {
    Poly r(std::max(a.size(), b.size()), 0.0);
    for (size_t i = 0; i < a.size(); ++i) r[i] += a[i];
    for (size_t i = 0; i < b.size(); ++i) r[i] += b[i];
    poly_trim(r);
    return r;
}

Poly poly_mul(const Poly& a, const Poly& b) {
    Poly r(a.size() + b.size() - 1, 0.0);
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j)
            r[i + j] += a[i] * b[j];
    poly_trim(r);
    return r;
}

bool ir_to_poly(const json& ir, const std::string& var, Poly& out) {
    if (!ir.is_object()) return false;
    const std::string kind = ir.value("kind", std::string());
    if (kind == "number") {
        double v = 0.0;
        if (!parse_simple_double(ir.value("value", std::string()), v)) return false;
        out = {v};
        return true;
    }
    if (kind == "symbol") {
        if (ir.value("name", std::string()) == var) {
            out = {0.0, 1.0};
            return true;
        }
        double v = 0.0;
        if (!ir_to_number(ir, var, 0.0, v)) return false;
        out = {v};
        return true;
    }
    if (kind == "add" && ir.contains("args") && ir["args"].is_array()) {
        Poly sum{0.0};
        for (const auto& a : ir["args"]) {
            Poly p;
            if (!ir_to_poly(a, var, p)) return false;
            sum = poly_add(sum, p);
        }
        out = sum;
        return true;
    }
    if (kind == "mul" && ir.contains("args") && ir["args"].is_array()) {
        Poly prod{1.0};
        for (const auto& a : ir["args"]) {
            Poly p;
            if (!ir_to_poly(a, var, p)) return false;
            prod = poly_mul(prod, p);
        }
        out = prod;
        return true;
    }
    if (kind == "neg" && ir.contains("args") && ir["args"].is_array() &&
        ir["args"].size() == 1) {
        Poly p;
        if (!ir_to_poly(ir["args"][0], var, p)) return false;
        for (double& v : p) v = -v;
        out = p;
        return true;
    }
    if (kind == "pow" && ir.contains("args") && ir["args"].is_array() &&
        ir["args"].size() == 2) {
        if (ir_has_symbol(ir["args"][1], var)) return false;
        double e = 0.0;
        if (!ir_to_number(ir["args"][1], var, 0.0, e)) return false;
        const double rounded = std::round(e);
        if (rounded < 0.0 || rounded > 64.0 || std::fabs(e - rounded) > 1e-9)
            return false;
        Poly base;
        if (!ir_to_poly(ir["args"][0], var, base)) return false;
        Poly res{1.0};
        for (int i = 0; i < static_cast<int>(rounded); ++i) res = poly_mul(res, base);
        out = res;
        return true;
    }
    if (kind == "call") {
        if (ir_has_symbol(ir, var)) return false;
        double v = 0.0;
        if (!ir_to_number(ir, var, 0.0, v)) return false;
        out = {v};
        return true;
    }
    return false;
}

json poly_json(const Poly& p) {
    json arr = json::array();
    for (double v : p) arr.push_back(v);
    return arr;
}

bool contains_any_call(const std::string& expr) {
    for (const char* fn : {"sin(", "cos(", "tan(", "ln(", "log(", "exp(", "sqrt("}) {
        if (expr.find(fn) != std::string::npos) return true;
    }
    return false;
}

void collect_factor_nodes(const json& ir, std::vector<const json*>& out) {
    if (!ir.is_object()) return;
    if (ir.value("kind", std::string()) == "mul" && ir.contains("args") &&
        ir["args"].is_array()) {
        for (const auto& a : ir["args"]) collect_factor_nodes(a, out);
        return;
    }
    out.push_back(&ir);
}

json parse_system_solutions(const std::string& raw) {
    json sols = json::array();
    for (const auto& tuple : split_top_level(raw, ';')) {
        if (tuple.empty()) continue;
        json sol = json::object();
        bool ok = true;
        for (const auto& assign : split_top_level(tuple, ',')) {
            const size_t eq = assign.find('=');
            if (eq == std::string::npos) { ok = false; break; }
            std::string key = trimmed_copy(assign.substr(0, eq));
            std::string val = trimmed_copy(assign.substr(eq + 1));
            if (key.empty() || val.empty()) { ok = false; break; }
            json v = number_or_int_json(val);
            if (v.is_null()) v = val;
            sol[key] = v;
        }
        if (!ok || sol.empty()) return nullptr;
        sols.push_back(sol);
    }
    if (sols.empty()) return nullptr;
    return sols;
}

std::string core_canonical_text(const json& d, const json& raw) {
    for (const json* src : {&d, &raw}) {
        if (!src->is_object()) continue;
        if (src->contains("canonical_result") && !(*src)["canonical_result"].is_null()) {
            const json& v = (*src)["canonical_result"];
            if (v.is_string()) return trimmed_copy(v.get<std::string>());
            return v.dump();
        }
        if (src->contains("result_expr") && (*src)["result_expr"].is_string()) {
            std::string s = (*src)["result_expr"].get<std::string>();
            if (!s.empty()) return trimmed_copy(s);
        }
        if (src->contains("solution_set") && (*src)["solution_set"].is_string()) {
            std::string s = (*src)["solution_set"].get<std::string>();
            if (!s.empty()) return trimmed_copy(s);
        }
    }
    return "";
}


} // namespace detail
} // namespace infinit_adapter
