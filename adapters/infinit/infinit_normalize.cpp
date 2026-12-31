// SPDX-License-Identifier: GPL-3.0-or-later
// Structured field augmentation, answer extraction and native response normalization.
#include "infinit_internal.hpp"

namespace infinit_adapter {
namespace detail {

void augment_structured_fields(json& answer, const json& d,
                               const harness::ProblemSpec& prob) {
    if (!answer.is_object()) return;
    if (!answer.contains("fields") || !answer["fields"].is_object())
        answer["fields"] = json::object();
    json& fields = answer["fields"];
    const json& raw = (d.is_object() && d.contains("raw_result") &&
                       d["raw_result"].is_object())
                          ? d["raw_result"] : d;
    const json* ir = (raw.is_object() && raw.contains("result_ir") &&
                      !raw["result_ir"].is_null())
                         ? &raw["result_ir"] : nullptr;
    const std::string canonical = core_canonical_text(d, raw);
    const std::string& op = prob.operation;
    const bool is_calc = op.rfind("calc.", 0) == 0;
    const std::string action = is_calc ? calc_action_for(prob, "calc") : std::string();
    std::string var = "x";
    if (raw.is_object() && raw.contains("variable") && raw["variable"].is_string()) {
        std::string rv = raw["variable"].get<std::string>();
        if (!rv.empty()) var = rv;
    }

    if (is_calc) {
        if (action == "expand" && ir) {
            Poly p;
            if (ir_to_poly(*ir, var, p))
                fields["expanded"] = { {"coefficients", poly_json(p)} };
            return;
        }
        if (action == "factor" && ir) {
            std::vector<const json*> nodes;
            collect_factor_nodes(*ir, nodes);
            json facs = json::array();
            for (const json* node : nodes) {
                Poly p;
                if (!ir_to_poly(*node, var, p)) { facs = json::array(); break; }
                facs.push_back({ {"coefficients", poly_json(p)} });
            }
            if (!facs.empty())
                fields["factored"] = { {"factors", facs} };
            return;
        }
        if (action == "simplify" && ir) {
            std::string expr = prob.params.is_object()
                                   ? prob.params.value("expression", std::string())
                                   : std::string();
            const bool special = contains_any_call(lower_copy(expr));
            if (special) {
                // Unsimplified transcendental expressions are reported as-is
                // rather than numerically collapsed into a constant.
                if (ir_has_symbol(*ir, var) || ir_has_call(*ir)) {
                    fields["simplified"] = { {"expression", canonical} };
                } else {
                    double v = 0.0;
                    if (ir_to_number(*ir, var, 0.0, v))
                        fields["simplified"] = { {"is_constant", true}, {"value", v} };
                }
            } else {
                Poly p;
                if (ir_to_poly(*ir, var, p)) {
                    fields["simplified"] = { {"polynomial",
                                              { {"var", var},
                                                {"coefficients", poly_json(p)} }} };
                } else {
                    double v = 0.0;
                    if (ir_to_number(*ir, var, 0.0, v))
                        fields["simplified"] = { {"is_constant", true}, {"value", v} };
                }
            }
            return;
        }
        if (action == "limit") {
            if (!canonical.empty()) fields["limit"] = canonical;
            return;
        }
        if (action == "sum") {
            if (!canonical.empty()) fields["sum"] = canonical;
            return;
        }
        if (action == "series_test") {
            const std::string verdict = lower_copy(canonical);
            if (verdict == "convergent") fields["convergent"] = true;
            else if (verdict == "divergent") fields["convergent"] = false;
            return;
        }
        if (action == "taylor" && ir) {
            std::string expr = prob.params.is_object()
                                   ? prob.params.value("expression", std::string())
                                   : std::string();
            const size_t lp = expr.find('(');
            const size_t rp = expr.rfind(')');
            if (lp == std::string::npos || rp == std::string::npos || rp <= lp)
                return;
            auto args = split_top_level(expr.substr(lp + 1, rp - lp - 1), ',');
            if (args.size() < 4) return;
            const std::string tvar = trimmed_copy(args[1]);
            double point = 0.0;
            if (!parse_simple_double(args[2], point)) return;
            int order = 5;
            double order_d = 0.0;
            if (parse_simple_double(args[3], order_d) &&
                order_d >= 0.0 && order_d <= 64.0)
                order = static_cast<int>(std::llround(order_d));
            Poly p;
            if (!ir_to_poly(*ir, tvar, p)) return;
            json coeffs = json::array();
            for (int k = 0; k <= order; ++k) {
                double ck = 0.0;
                // Compute sum_{m>=k} p[m] * C(m,k) * point^(m-k).
                double choose = 1.0;
                for (int m = k; m < static_cast<int>(p.size()); ++m) {
                    if (m == k) choose = 1.0;
                    else choose = choose * m / (m - k);
                    ck += p[m] * choose * std::pow(point, m - k);
                }
                coeffs.push_back(ck);
            }
            fields["taylor"] = { {"coefficients", coeffs} };
            return;
        }
        if (action == "solve_system") {
            json sols = parse_system_solutions(canonical);
            if (!sols.is_null()) fields["solutions"] = sols;
            return;
        }
        if (action == "qconj") {
            std::string s = canonical;
            if (s.size() >= 2 && (s.front() == '[' || s.front() == '(')) {
                char close = s.front() == '[' ? ']' : ')';
                if (s.back() == close) s = s.substr(1, s.size() - 2);
            }
            auto parts = split_top_level(s, ',');
            json arr = json::array();
            bool ok = !parts.empty();
            for (const auto& part : parts) {
                double v = 0.0;
                if (!parse_simple_double(part, v)) { ok = false; break; }
                arr.push_back(v);
            }
            if (ok) fields["conjugate"] = arr;
            return;
        }
        return;
    }

    if (op == "ode.nonlinear_pendulum") {
        if (answer.contains("functions") && answer["functions"].is_array()) {
            std::regex re(R"(DOPRI5\s+([a-zA-Z_][A-Za-z0-9_]*)\([^)]*\)\s*=\s*(.+))");
            for (const auto& f : answer["functions"]) {
                if (!f.is_string()) continue;
                std::smatch m;
                const std::string text = f.get<std::string>();
                if (std::regex_search(text, m, re)) {
                    double v = 0.0;
                    if (parse_simple_double(m[2].str(), v)) fields[m[1].str()] = v;
                }
            }
        }
        return;
    }
    if (op == "ode.predator_prey") {
        const size_t eq = canonical.find('=');
        if (eq == std::string::npos) return;
        std::string lhs = trimmed_copy(canonical.substr(0, eq));
        std::string rhs = trimmed_copy(canonical.substr(eq + 1));
        const size_t lp = lhs.find('(');
        const size_t lc = lhs.find(')', lp == std::string::npos ? 0 : lp);
        if (lp == std::string::npos || lc == std::string::npos) return;
        auto names = split_top_level(lhs.substr(lp + 1, lc - lp - 1), ',');
        if (rhs.size() >= 2 && (rhs.front() == '(' || rhs.front() == '[')) {
            char close = rhs.front() == '(' ? ')' : ']';
            if (rhs.back() == close) rhs = rhs.substr(1, rhs.size() - 2);
        }
        auto vals = split_top_level(rhs, ',');
        if (names.size() != vals.size()) return;
        for (size_t i = 0; i < names.size(); ++i) {
            double v = 0.0;
            if (!parse_simple_double(vals[i], v)) return;
            fields[names[i]] = v;
        }
        return;
    }

    auto int_field = [&](const char* key, const std::string& raw_text) {
        if (raw_text.empty()) return;
        char* end = nullptr;
        long long iv = std::strtoll(raw_text.c_str(), &end, 10);
        if (end != raw_text.c_str()) {
            while (*end && std::isspace(static_cast<unsigned char>(*end))) ++end;
            if (*end == '\0' && errno != ERANGE) { fields[key] = iv; return; }
        }
        double dv = 0.0;
        if (parse_simple_double(raw_text, dv)) fields[key] = dv;
    };

    if (op == "discrete.gcd") { int_field("gcd", canonical); return; }
    if (op == "discrete.modinv") { int_field("inverse", canonical); return; }
    if (op == "discrete.combinations") { int_field("binomial", canonical); return; }
    if (op == "discrete.catalan") { int_field("catalan", canonical); return; }
    if (op == "discrete.stirling") { int_field("stirling", canonical); return; }
    if (op == "discrete.isprime") {
        if (canonical.find("not prime") != std::string::npos) fields["is_prime"] = false;
        else if (canonical.find("is prime") != std::string::npos) fields["is_prime"] = true;
        return;
    }
    if (op == "discrete.recurrence") {
        const std::string task = prob.params.is_object()
                                     ? prob.params.value("task", std::string())
                                     : std::string();
        if (task == "fibonacci_identities") {
            std::regex re(R"(gcd\(F_[0-9]+,\s*F_[0-9]+\)\s*=\s*F_[0-9]+\s*=\s*(-?[0-9]+)\s*;\s*[^=]+=\s*(-?[0-9]+))");
            std::smatch m;
            if (std::regex_search(canonical, m, re)) {
                long long g = std::strtoll(m[1].str().c_str(), nullptr, 10);
                long long c = std::strtoll(m[2].str().c_str(), nullptr, 10);
                fields["gcd_fib"] = g;
                fields["cassini"] = c;
            }
        } else {
            int_field("value", canonical);
        }
        return;
    }
    if (op == "discrete.crt") {
        std::regex re(R"(x[^0-9-]*(-?[0-9]+)[^0-9]*\(mod\s*([0-9]+)\))");
        std::smatch m;
        if (std::regex_search(canonical, m, re)) {
            fields["x"] = std::strtoll(m[1].str().c_str(), nullptr, 10);
            fields["mod"] = std::strtoll(m[2].str().c_str(), nullptr, 10);
        }
        return;
    }
    if (op == "discrete.finite_field") {
        const std::string task = prob.params.is_object()
                                     ? prob.params.value("task", std::string())
                                     : std::string();
        if (task == "fermat_wilson") {
            std::smatch m;
            static const std::regex p_re(R"(p\s*=\s*([0-9]+):\s*([0-9]+)\^\()");
            static const std::regex fermat_re(R"(\^\(p-1\)\s*=\s*(-?[0-9]+)\s*\(mod p\))");
            static const std::regex wilson_re(R"(!\s*=\s*[0-9]+\s*=\s*(-?[0-9]+)\s*\(mod p\))");
            if (std::regex_search(canonical, m, p_re)) {
                fields["p"] = std::strtoll(m[1].str().c_str(), nullptr, 10);
                fields["a"] = std::strtoll(m[2].str().c_str(), nullptr, 10);
            }
            if (std::regex_search(canonical, m, fermat_re))
                fields["fermat"] = std::strtoll(m[1].str().c_str(), nullptr, 10);
            if (std::regex_search(canonical, m, wilson_re)) {
                long long w = std::strtoll(m[1].str().c_str(), nullptr, 10);
                fields["wilson_minus_one"] = (w == -1);
            }
        } else if (task == "primitive_root") {
            std::smatch m;
            static const std::regex re(R"(primitive root modulo\s+([0-9]+):\s*g\s*=\s*(-?[0-9]+))");
            if (std::regex_search(canonical, m, re)) {
                fields["p"] = std::strtoll(m[1].str().c_str(), nullptr, 10);
                fields["primitive_root"] = std::strtoll(m[2].str().c_str(), nullptr, 10);
            }
        } else if (task == "quadratic_residue") {
            std::smatch m;
            static const std::regex re(R"(Legendre\((-?[0-9]+)\s*/\s*([0-9]+)\)\s*=\s*(-?[0-9]+))");
            if (std::regex_search(canonical, m, re)) {
                fields["a"] = std::strtoll(m[1].str().c_str(), nullptr, 10);
                fields["p"] = std::strtoll(m[2].str().c_str(), nullptr, 10);
                fields["legendre"] = std::strtoll(m[3].str().c_str(), nullptr, 10);
            }
        } else if (task == "poly_factor_fp") {
            const size_t eq = canonical.find(" = ");
            const size_t modpos = canonical.rfind(" (mod ");
            if (eq != std::string::npos && modpos != std::string::npos &&
                modpos > eq + 3) {
                fields["poly"] = trimmed_copy(canonical.substr(0, eq));
                fields["factorization"] = trimmed_copy(canonical.substr(eq + 3, modpos - eq - 3));
                std::string modtxt = canonical.substr(modpos + 6);
                if (!modtxt.empty() && modtxt.back() == ')') modtxt.pop_back();
                int_field("mod", trimmed_copy(modtxt));
            }
        }
        return;
    }
}

json extract_answer(const json& d) {
    json a = json::object();
    json candidates = json::array();
    json fields = json::object();
    auto add_candidate = [&](const std::string& raw) {
        std::string t = trimmed_copy(raw);
        if (t.empty()) return;
        if (std::find(candidates.begin(), candidates.end(), json(t)) == candidates.end())
            candidates.push_back(t);
    };

    auto is_metadata_field = [](const std::string& key) {
        static const std::initializer_list<const char*> meta = {
            "checks", "raw_result", "solution", "functions", "input",
            "parsed_expression", "backend", "version", "ok", "status",
            "error", "error_code", "method", "category", "type_id",
            "ast_truncated", "verified", "diagnostic_code", "canonical_result",
            "result_expr", "solution_set", "simplified_result", "value",
            "result", "expression", "candidates", "text", "steps", "ast",
            "equivalent_forms", "numerical", "domain", "assumptions",
            "warnings", "diagnostics", "error_detail", "engine", "kind",
            "variable", "action", "functions_latex", "finite_solutions_latex",
            "result_latex", "result_ir", "also_forms", "next_actions",
            "error_point", "messages", "family_branches", "envelope", "latex",
            "plain", "pretty", "summary", "details", "note", "notes"
        };
        for (const char* k : meta)
            if (key == k) return true;
        return false;
    };

    auto process_source = [&](const json& src) {
        if (!src.is_object()) return;
        if (src.contains("solution") && !src["solution"].is_null()) {
            const json& sol = src["solution"];
            if (sol.is_string()) {
                std::string s = sol.get<std::string>();
                if (!s.empty()) {
                    a["solution"] = s;
                    add_candidate(s);
                }
            } else if (sol.is_object() && sol.contains("plain") && !sol["plain"].is_null()) {
                std::string s = sol["plain"].is_string()
                                    ? sol["plain"].get<std::string>()
                                    : sol["plain"].dump();
                a["solution"] = s;
                add_candidate(s);
            } else {
                a["solution"] = sol;
                if (sol.is_array() || sol.is_number() || sol.is_boolean())
                    add_candidate(sol.dump());
                else
                    add_candidate(sol.dump());
            }
        }
        for (const char* key : {"canonical_result", "result_expr", "solution_set",
                                "simplified_result", "value", "result",
                                "expression"}) {
            if (!src.contains(key) || src[key].is_null()) continue;
            const json& v = src[key];
            if (v.is_string()) {
                std::string s = v.get<std::string>();
                if (s.empty() && std::string(key) != "canonical_result") continue;
                a[key] = s;
                add_candidate(s);
            } else if (v.is_number() || v.is_boolean()) {
                a[key] = v;
                add_candidate(v.is_number() ? json(v).dump() : v.dump());
            } else {
                a[key] = v;
                add_candidate(v.dump());
            }
        }
        if (src.contains("finite_solutions") && src["finite_solutions"].is_array()) {
            const auto& fs = src["finite_solutions"];
            if (!a.contains("finite_solutions") || a["finite_solutions"].empty())
                a["finite_solutions"] = fs;
            for (const auto& v : fs)
                add_candidate(v.is_string() ? v.get<std::string>() : v.dump());
        }
        if (src.contains("functions") && src["functions"].is_array()) {
            json fs = json::array();
            for (const auto& f : src["functions"]) {
                if (f.is_string()) {
                    fs.push_back(f.get<std::string>());
                    add_candidate(f.get<std::string>());
                } else {
                    fs.push_back(f);
                    add_candidate(f.dump());
                }
            }
            if (!a.contains("functions") || !a["functions"].is_array() ||
                a["functions"].empty())
                a["functions"] = fs;
        }
        for (auto it = src.begin(); it != src.end(); ++it) {
            if (is_metadata_field(it.key())) continue;
            if (it.value().is_null()) continue;
            fields[it.key()] = it.value();
        }
    };

    json raw = json::object();
    if (d.is_object() && d.contains("raw_result") && d["raw_result"].is_object())
        raw = d["raw_result"];
    process_source(raw);
    process_source(d);

    a["fields"] = fields;
    a["candidates"] = candidates;
    if (!a.contains("text")) {
        if (a.contains("solution") && a["solution"].is_string()) a["text"] = a["solution"];
        else if (a.contains("canonical_result")) a["text"] = a["canonical_result"];
        else if (a.contains("result_expr")) a["text"] = a["result_expr"];
        else if (!candidates.empty()) a["text"] = candidates[0];
        else a["text"] = "";
    }
    return a;
}
std::string safe_string_field(const json& d, const char* key) {
    if (!d.contains(key) || d[key].is_null()) return "";
    if (d[key].is_string()) return d[key].get<std::string>();
    return "<<invalid>>";
}

void fill_native_metadata(engine::EngineResponse& r, const json& d, bool calc,
                          const harness::ProblemSpec& prob) {
    r.raw_metadata = json::object();
    if (!d.is_object()) {
        r.raw_response = d.dump();
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = "native response is not a JSON object";
        return;
    }
    const bool has_envelope = d.contains("raw_result") && d["raw_result"].is_object();
    const json& raw = has_envelope ? d["raw_result"] : d;
    r.normalized_answer = extract_answer(d);
    augment_structured_fields(r.normalized_answer, d, prob);
    r.raw_response = calc ? compact_calc(d) : compact_topic(d);
    r.engine_status = d.contains("status") && d["status"].is_string()
                        ? d["status"].get<std::string>()
                        : (d.value("ok", false) ? std::string("OK") : std::string());
    std::string error_code = safe_string_field(d, "error_code");
    if (error_code.empty() && has_envelope) error_code = safe_string_field(raw, "error_code");
    r.set_meta("error_code", error_code);
    for (const char* key : {"closed_form", "numeric_only"}) {
        if (raw.contains(key) && raw[key].is_boolean())
            r.set_meta(key, raw[key].get<bool>());
        else if (d.contains(key) && d[key].is_boolean())
            r.set_meta(key, d[key].get<bool>());
    }
    std::string diagnostic_code = safe_string_field(raw, "diagnostic_code");
    if (diagnostic_code.empty())
        diagnostic_code = safe_string_field(d, "diagnostic_code");
    if (diagnostic_code == "<<invalid>>") diagnostic_code.clear();
    r.set_meta("diagnostic_code", diagnostic_code);
    r.set_meta("explicit_solution", !calc && topic_solution_is_explicit(d));

    auto bool_field = [](const json& src, const char* key, bool fallback) {
        if (!src.is_object() || !src.contains(key) || !src[key].is_boolean())
            return fallback;
        return src[key].get<bool>();
    };
    const bool top_ok = bool_field(d, "ok", false);
    const bool raw_ok = raw.contains("ok")
                            ? bool_field(raw, "ok", false)
                            : top_ok;
    const bool verified = d.contains("verified")
                              ? bool_field(d, "verified", false)
                              : bool_field(raw, "verified", false);
    auto checks_all_ok = [](const json& src) {
        if (!src.is_object() || !src.contains("checks") ||
            !src["checks"].is_array())
            return true;
        for (const auto& chk : src["checks"]) {
            if (chk.is_object() && chk.contains("ok") &&
                chk["ok"].is_boolean() && !chk["ok"].get<bool>())
                return false;
        }
        return true;
    };
    const bool checks_ok = checks_all_ok(d) && checks_all_ok(raw);

    std::string failure;
    auto fail = [&failure](const char* reason) {
        if (!failure.empty()) failure += ", ";
        failure += reason;
    };
    if (calc) {
        if (!top_ok) fail("top-level ok is false");
        if (r.engine_status != "OK") fail("engine status is not OK");
        if (!raw_ok) fail("raw_result ok is false");
        if (!error_code.empty()) fail("error_code is non-empty");
        if (!diagnostic_code.empty()) fail("diagnostic_code is non-empty");
    } else {
        if (!top_ok) fail("top-level ok is false");
        if (!error_code.empty()) fail("error_code is non-empty");
        if (!verified) fail("verified is false");
        if (!checks_ok) fail("a checks entry has ok=false");
    }
    if (!failure.empty()) {
        r.status = engine::EngineResponse::Status::Rejected;
        r.diagnostic = "native response rejected: " + failure;
    } else {
        r.status = engine::EngineResponse::Status::Ok;
    }
}

} // namespace detail
} // namespace infinit_adapter
