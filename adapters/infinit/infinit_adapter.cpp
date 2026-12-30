// SPDX-License-Identifier: GPL-3.0-or-later
// In-process Infinit adapter: translates canonical ProblemSpec operations to
// the Infinit JSON ABI and normalizes core responses for the engine-agnostic
// grading layer.
#include "infinit_adapter.hpp"

#include "answer_compare.hpp"
#include "framework.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>
#include <infinit_assistant_core.h>
#include <odecore.h>

namespace infinit_adapter {
namespace {

using json = nlohmann::json;

struct OdeDeleter {
    void operator()(char* p) const { if (p) ode_free(p); }
};
struct CoreDeleter {
    void operator()(char* p) const { if (p) infinit_free_result(p); }
};
using CorePtr = std::unique_ptr<char, CoreDeleter>;

std::string truncate_text(const std::string& s, size_t max_len = 600) {
    if (s.size() <= max_len) return s;
    size_t cut = max_len;
    // Do not split a UTF-8 multi-byte sequence across the truncation point.
    while (cut > 0 &&
           (static_cast<unsigned char>(s[cut]) & 0xC0) == 0x80)
        --cut;
    return s.substr(0, cut) + "...[truncated]";
}

std::string json_scalar_text(const json& value) {
    if (value.is_string()) return value.get<std::string>();
    if (value.is_number_integer()) return std::to_string(value.get<long long>());
    if (value.is_number_unsigned())
        return std::to_string(value.get<unsigned long long>());
    if (value.is_number_float()) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.15g", value.get<double>());
        return std::string(buf);
    }
    if (value.is_boolean()) return value.get<bool>() ? "true" : "false";
    return value.dump();
}

double parse_numeric_text(const std::string& raw) {
    size_t b = 0, e = raw.size();
    while (b < e && std::isspace(static_cast<unsigned char>(raw[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(raw[e - 1]))) --e;
    std::string s = raw.substr(b, e - b);
    if (!s.empty() && s.front() == '+') s.erase(s.begin());
    const size_t slash = s.find('/');
    if (slash != std::string::npos && slash > 0 &&
        s.find('/', slash + 1) == std::string::npos) {
        const double a = std::strtod(s.substr(0, slash).c_str(), nullptr);
        const double bden = std::strtod(s.substr(slash + 1).c_str(), nullptr);
        if (bden != 0.0) return a / bden;
    }
    return std::strtod(s.c_str(), nullptr);
}

std::string format_coefficient(double value) {
    if (std::fabs(value) < 1e-12) return "0";
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.12g", value);
    return std::string(buf);
}

std::string ivp_topic_from_params(const json& p) {
    const json params = p.contains("parameters") && p["parameters"].is_object()
                            ? p["parameters"] : json::object();
    if (params.contains("room")) return "cooling";
    if (params.contains("K")) return "logistic";
    if (params.contains("L") && params.contains("C")) return "circuit";
    if (params.contains("V0")) return "mixing";
    if (params.contains("m")) return "spring_mass";
    return "cooling";
}

std::string pde_topic_from_params(const json& p) {
    if (p.contains("initial_velocity")) return "wave_derivation";
    if (p.contains("boundary_condition")) return "laplace_pde";
    return "heat_derivation";
}

// Infinit-specific legacy topic translation stays in the Infinit adapter.
std::string legacy_topic_from_operation(const std::string& operation,
                                        const json& params = json::object()) {
    if (operation == "linalg.solve") return "linear_solve";
    if (operation == "analysis.complex") return "complex_analysis";
    if (operation == "ineq.verify") return "calc_inequality_verify";
    if (operation == "geom.point_distance" ||
        operation == "geom.betweenness" ||
        operation == "geom.point_line_projection" ||
        operation == "geom.parallel_line_distance" ||
        operation == "geom.line_intersection" ||
        operation == "geom.line_pair_relation" ||
        operation == "geom.point_segment_distance" ||
        operation == "geom.segment_intersection")
        return "geom_line_2d";
    if (operation == "geom.section_point") return "geom_similarity_ratios";
    if (operation == "geom.circle_intersection" ||
        operation == "geom.circle_line_intersection")
        return "geom_circle_theorems";
    if (operation == "geom.circumcenter" || operation == "geom.incenter" ||
        operation == "geom.orthocenter" || operation == "geom.euler_line")
        return "geom_triangle_centers";
    if (operation == "geom.triangle_solve") return "geom_triangle_solver";
    if (operation == "geom.polygon_metrics" ||
        operation == "geom.bounding_box" ||
        operation == "geom.polyline_turning" ||
        operation == "geom.point_polygon_distance")
        return "geom_polygon_metrics";
    if (operation == "geom.polygon_intersection" ||
        operation == "geom.polygon_union")
        return "geom_polygon_clip";
    if (operation == "geom.tetrahedron_metrics") return "geom_solids_3d";
    if (operation == "ode.ivp") return ivp_topic_from_params(params);
    if (operation == "ode.series_solution") return "series_power";
    if (operation == "ode.numerical_convergence") return "error_convergence";
    if (operation == "pde.solve") return pde_topic_from_params(params);
    for (const auto& [canon, legacy] :
         std::initializer_list<std::pair<const char*, const char*>>{
             {"linalg.", "linalg_"}, {"geom.", "geom_"}, {"discrete.", "discrete_"},
             {"calc.", "calc_"}, {"opt.", "opt_"}}) {
        if (operation.rfind(canon, 0) == 0)
            return std::string(legacy) + operation.substr(std::string(canon).size());
    }
    if (operation.rfind("ode.", 0) == 0) {
        std::string rest = operation.substr(4);
        if (rest == "solve") return "linear_solve";
        if (rest == "dde" || rest == "complex" || rest == "numeric" ||
            rest == "numeric_system" || rest == "stiff" || rest == "numeric_ivp")
            return "ode_" + rest;
        return rest;
    }
    if (operation.rfind("topic.", 0) == 0) return operation.substr(6);
    return operation;
}

std::string compact_topic(const json& d) {
    json c = json::object();
    c["ok"] = d.value("ok", false);
    if (d.contains("status")) c["status"] = d["status"];
    c["closed_form"] = d.value("closed_form", false);
    c["verified"] = d.value("verified", false);
    for (const char* key : {"error_code", "error", "type_id"}) {
        if (d.contains(key)) c[key] = d[key];
    }
    if (d.contains("solution") && !d["solution"].is_null()) {
        if (d["solution"].is_object() && d["solution"].contains("plain")) {
            c["solution"] = truncate_text(d["solution"]["plain"].is_string()
                                              ? d["solution"]["plain"].get<std::string>()
                                              : d["solution"]["plain"].dump(), 420);
        } else if (d["solution"].is_string()) {
            c["solution"] = truncate_text(d["solution"].get<std::string>(), 420);
        }
    }
    if (d.contains("functions") && d["functions"].is_array()) {
        json fs = json::array();
        size_t n = 0;
        for (const auto& f : d["functions"]) {
            if (n++ >= 8) break;
            fs.push_back(truncate_text(f.is_string() ? f.get<std::string>() : f.dump(), 260));
        }
        if (!fs.empty()) c["functions"] = fs;
    }
    if (d.contains("checks") && d["checks"].is_array()) {
        json cs = json::array();
        size_t n = 0;
        for (const auto& chk : d["checks"]) {
            if (n++ >= 8) break;
            json t = json::object();
            if (chk.is_object()) {
                t["ok"] = chk.value("ok", false);
                if (chk.contains("name_key")) t["name_key"] = chk["name_key"];
                if (chk.contains("name")) t["name"] = chk["name"];
            } else {
                t = chk;
            }
            cs.push_back(t);
        }
        if (!cs.empty()) c["checks"] = cs;
    }
    for (const char* key : {"canonical_result", "result_expr", "solution_set", "simplified_result"}) {
        if (d.contains(key) && !d[key].is_null()) {
            c[key] = truncate_text(d[key].is_string() ? d[key].get<std::string>() : d[key].dump(), 420);
        }
    }
    return truncate_text(c.dump(), 2600);
}

std::string compact_calc(const json& d) {
    json c = json::object();
    c["ok"] = d.value("ok", false);
    for (const char* key : {"status", "error_code", "error", "category", "type_id"}) {
        if (d.contains(key)) c[key] = d[key];
    }
    if (d.contains("raw_result") && d["raw_result"].is_object()) {
        const json& r = d["raw_result"];
        json rr = json::object();
        for (const char* key : {"ok", "closed_form", "numeric_only", "diagnostic_code"}) {
            if (r.contains(key)) rr[key] = r[key];
        }
        for (const char* key : {"result_expr", "solution_set"}) {
            if (r.contains(key)) {
                if (r[key].is_string()) rr[key] = truncate_text(r[key].get<std::string>(), 420);
                else rr[key] = r[key];
            }
        }
        if (r.contains("finite_solutions") && r["finite_solutions"].is_array()) {
            rr["finite_solutions"] = r["finite_solutions"];
        }
        c["raw_result"] = rr;
    }
    for (const char* key : {"canonical_result", "simplified_result", "verified"}) {
        if (d.contains(key)) {
            if (d[key].is_string() && std::string(key) != "verified")
                c[key] = truncate_text(d[key].get<std::string>(), 420);
            else
                c[key] = d[key];
        }
    }
    return truncate_text(c.dump(), 2200);
}

std::string operation_backend(const harness::ProblemSpec& prob) {
    const std::string& op = prob.operation;
    if (op.rfind("calc.", 0) == 0) return "calc";
    if (op.rfind("ode.", 0) == 0 || op.rfind("pde.", 0) == 0) return "ode";
    if (op.rfind("geom.", 0) == 0) return "geometry";
    if (op.rfind("linalg.", 0) == 0 || op.rfind("opt.", 0) == 0 ||
        op == "ineq.verify") return "linear_algebra";
    if (op.rfind("discrete.", 0) == 0) return "discrete";
    if (op == "analysis.complex") return "complex_analysis";
    return "adapter";
}

std::string calc_action_for(const harness::ProblemSpec& prob,
                            const std::string& backend) {
    if (backend != "calc") return "";
    std::string action = prob.operation.rfind("calc.", 0) == 0
                             ? prob.operation.substr(5) : "auto";
    if (action == "evaluate") action = "auto";
    if (action == "auto" && prob.params.is_object() && prob.params.contains("action") &&
        prob.params["action"].is_string()) {
        action = prob.params["action"].get<std::string>();
    }
    return action;
}

std::string operation_route(const harness::ProblemSpec& prob, const std::string& backend) {
    if (backend == "calc") return "calc:" + calc_action_for(prob, backend);
    if (prob.operation == "ode.solve") return "ode:direct";
    std::string legacy = legacy_topic_from_operation(prob.operation, prob.params);
    if (backend == "ode") return "topic:" + legacy;
    return legacy;
}

void add_polygon_fields(json& j, const json& polygon) {
    j["n"] = std::to_string(polygon.size());
    for (size_t i = 0; i < polygon.size(); ++i) {
        const auto& point = polygon.at(i);
        const std::string idx = std::to_string(i + 1);
        j["x" + idx] = json_scalar_text(point.at(0));
        j["y" + idx] = json_scalar_text(point.at(1));
    }
}

std::string polygon_text(const json& polygon) {
    std::string out;
    for (size_t i = 0; i < polygon.size(); ++i) {
        if (i) out += "; ";
        const auto& point = polygon.at(i);
        out += json_scalar_text(point.at(0)) + "," + json_scalar_text(point.at(1));
    }
    return out;
}

void set_point_fields(json& j, const json& point, const char* xkey, const char* ykey) {
    j[xkey] = json_scalar_text(point.at(0));
    j[ykey] = json_scalar_text(point.at(1));
}

std::string build_infinit_request(const harness::ProblemSpec& prob,
                                  const std::string& backend) {
    const json& p = prob.params;
    if (backend == "calc") {
        std::string action = calc_action_for(prob, backend);
        json j = json::object();
        j["version"] = 1;
        j["backend"] = "calc";
        j["action"] = action;
        j["expression"] = p.value("expression", std::string());
        if (p.value("explicit_numeric", false)) j["mode"] = "explicit_numeric";
        return j.dump();
    }
    if (prob.operation == "ode.solve") {
        json j = json::object();
        j["mode"] = "ode";
        j["input"] = p.value("input", std::string());
        return j.dump();
    }

    const std::string& op = prob.operation;
    json j = json::object();
    bool translated = false;
    if (op == "geom.point_distance") {
        translated = true;
        j["case"] = "distance_midpoint";
        set_point_fields(j, p.at("a"), "x1", "y1");
        set_point_fields(j, p.at("b"), "x2", "y2");
    } else if (op == "geom.section_point") {
        translated = true;
        set_point_fields(j, p.at("a"), "x1", "y1");
        set_point_fields(j, p.at("b"), "x2", "y2");
        j["m"] = json_scalar_text(p.at("m"));
        j["n"] = json_scalar_text(p.at("n"));
    } else if (op == "geom.betweenness") {
        translated = true;
        j["case"] = "betweenness";
        set_point_fields(j, p.at("a"), "x1", "y1");
        set_point_fields(j, p.at("b"), "x2", "y2");
        set_point_fields(j, p.at("p"), "x3", "y3");
    } else if (op == "geom.point_line_projection") {
        translated = true;
        const auto& line_a = p.at("line_a");
        const auto& line_b = p.at("line_b");
        const double ax = parse_numeric_text(json_scalar_text(line_a.at(0)));
        const double ay = parse_numeric_text(json_scalar_text(line_a.at(1)));
        const double bx = parse_numeric_text(json_scalar_text(line_b.at(0)));
        const double by = parse_numeric_text(json_scalar_text(line_b.at(1)));
        j["a1"] = format_coefficient(ay - by);
        j["b1"] = format_coefficient(bx - ax);
        j["c1"] = format_coefficient(ax * by - bx * ay);
        set_point_fields(j, p.at("point"), "x0", "y0");
    } else if (op == "geom.point_segment_distance") {
        translated = true;
        j["case"] = "point_segment_distance";
        set_point_fields(j, p.at("point"), "x0", "y0");
        set_point_fields(j, p.at("a"), "x1", "y1");
        set_point_fields(j, p.at("b"), "x2", "y2");
    } else if (op == "geom.segment_intersection") {
        translated = true;
        j["case"] = "segment_intersection";
        set_point_fields(j, p.at("a"), "x1", "y1");
        set_point_fields(j, p.at("b"), "x2", "y2");
        set_point_fields(j, p.at("c"), "x3", "y3");
        set_point_fields(j, p.at("d"), "x4", "y4");
    } else if (op == "geom.circle_intersection") {
        translated = true;
        set_point_fields(j, p.at("c1"), "h1", "k1");
        set_point_fields(j, p.at("c2"), "h2", "k2");
        j["r1"] = json_scalar_text(p.at("r1"));
        j["r2"] = json_scalar_text(p.at("r2"));
    } else if (op == "geom.circle_line_intersection") {
        translated = true;
        j["case"] = "line_circle";
        set_point_fields(j, p.at("center"), "h1", "k1");
        j["r1"] = json_scalar_text(p.at("radius"));
        j["a1"] = json_scalar_text(p.at("a"));
        j["b1"] = json_scalar_text(p.at("b"));
        j["c1"] = json_scalar_text(p.at("c"));
    } else if (op == "geom.circumcenter" || op == "geom.incenter" ||
               op == "geom.orthocenter" || op == "geom.euler_line") {
        translated = true;
        const auto& vertices = p.at("vertices");
        for (size_t i = 0; i < vertices.size() && i < 3; ++i) {
            const auto& point = vertices.at(i);
            const std::string idx = std::to_string(i + 1);
            j["x" + idx] = json_scalar_text(point.at(0));
            j["y" + idx] = json_scalar_text(point.at(1));
        }
    } else if (op == "geom.triangle_solve") {
        translated = true;
        j["givens"] = "sss";
        j["a"] = json_scalar_text(p.at("a"));
        j["b"] = json_scalar_text(p.at("b"));
        j["c"] = json_scalar_text(p.at("c"));
    } else if (op == "geom.polygon_metrics") {
        translated = true;
        add_polygon_fields(j, p.at("polygon"));
        if (p.contains("point"))
            set_point_fields(j, p.at("point"), "px", "py");
    } else if (op == "geom.bounding_box") {
        translated = true;
        j["case"] = "bounding_box";
        add_polygon_fields(j, p.at("points"));
    } else if (op == "geom.polyline_turning") {
        translated = true;
        j["case"] = "polyline_turning";
        add_polygon_fields(j, p.at("points"));
    } else if (op == "geom.point_polygon_distance") {
        translated = true;
        j["case"] = "point_distance";
        if (prob.capability_id == "C6.2_point_polygon_distance") {
            const auto& polygon = p.at("polygon");
            for (size_t i = 0; i < polygon.size(); ++i) {
                const auto& point = polygon.at(i);
                const std::string idx = std::to_string(i + 1);
                j["x" + idx] = json_scalar_text(point.at(0));
                j["y" + idx] = json_scalar_text(point.at(1));
            }
        } else {
            add_polygon_fields(j, p.at("polygon"));
        }
        set_point_fields(j, p.at("point"), "px", "py");
    } else if (op == "geom.line_pair_relation") {
        translated = true;
        j = p.is_object() ? p : json::object();
        j["case"] = "parallel_perpendicular";
    } else if (op == "geom.parallel_line_distance") {
        translated = true;
        j = p.is_object() ? p : json::object();
        j["case"] = "parallel_line_distance";
    } else if (op == "geom.convex_hull") {
        translated = true;
        j["points"] = polygon_text(p.at("points"));
    } else if (op == "geom.polygon_intersection" || op == "geom.polygon_union") {
        translated = true;
        j["operation"] = op == "geom.polygon_intersection" ? "intersection" : "union";
        j["subject"] = polygon_text(p.at("polygon_a"));
        j["window"] = polygon_text(p.at("polygon_b"));
    } else if (op == "geom.tetrahedron_metrics") {
        translated = true;
        j["solid"] = "tetrahedron_vertices";
        const auto& vertices = p.at("vertices");
        for (size_t i = 0; i < vertices.size() && i < 4; ++i) {
            const auto& point = vertices.at(i);
            j["p" + std::to_string(i + 1)] =
                json_scalar_text(point.at(0)) + "," +
                json_scalar_text(point.at(1)) + "," +
                json_scalar_text(point.at(2));
        }
    } else if (op == "ode.ivp") {
        translated = true;
        const json params = p.contains("parameters") && p["parameters"].is_object()
                                ? p["parameters"] : json::object();
        const json ic = p.contains("initial_conditions") &&
                                p["initial_conditions"].is_object()
                            ? p["initial_conditions"] : json::object();
        const std::string topic = ivp_topic_from_params(p);
        const json y0 = ic.value("y0", 0.0);
        if (topic == "cooling") {
            j["k"] = params.value("k", 0.0);
            j["room"] = params.value("room", 0.0);
            j["t"] = p.value("at", 0.0);
            j["t0"] = y0;
        } else if (topic == "logistic") {
            j["K"] = params.value("K", 0.0);
            j["p0"] = y0;
            j["r"] = params.value("r", 0.0);
            j["t"] = p.value("at", 0.0);
        } else if (topic == "spring_mass") {
            j["c"] = params.value("c", 0.0);
            j["f0"] = params.value("f0", 0.0);
            j["k"] = params.value("k", 0.0);
            j["m"] = params.value("m", 0.0);
            j["t"] = p.value("at", 0.0);
            j["v0"] = ic.value("dy0", 0.0);
            j["y0"] = y0;
        } else if (topic == "circuit") {
            const double C = params.value("C", 1.0);
            const double L = params.value("L", 1.0);
            const double R = params.value("R", 0.0);
            const double dy0 = ic.value("dy0", 0.0);
            j["C"] = C;
            j["L"] = L;
            j["R"] = R;
            j["c"] = R;
            j["i0"] = dy0;
            j["k"] = C != 0.0 ? 1.0 / C : 0.0;
            j["m"] = L;
            j["q0"] = y0;
            j["t"] = p.value("at", 0.0);
            j["v0"] = dy0;
            j["y0"] = y0;
        } else {
            j["V0"] = params.value("V0", 0.0);
            j["cin"] = params.value("cin", 0.0);
            j["q0"] = y0;
            j["rin"] = params.value("rin", 0.0);
            j["rout"] = params.value("rout", 0.0);
            j["t"] = p.value("at", 0.0);
        }
    } else if (op == "ode.numerical_convergence") {
        translated = true;
        const std::string method = p.value("method", std::string());
        int legacy_method = 0;
        if (method == "euler") legacy_method = 1;
        else if (method == "modified_midpoint") legacy_method = 2;
        else if (method == "runge_kutta4") legacy_method = 3;
        j["exact"] = p.value("exact", std::string());
        j["f"] = p.value("f", std::string());
        j["h"] = p.value("h", 0.0);
        j["method"] = legacy_method;
        j["n"] = p.value("n", 0);
        j["x0"] = p.value("x0", 0.0);
        j["y0"] = p.value("y0", 0.0);
    } else if (op == "pde.solve") {
        translated = true;
        const json params = p.contains("parameters") && p["parameters"].is_object()
                                ? p["parameters"] : json::object();
        const std::string topic = pde_topic_from_params(p);
        if (topic == "wave_derivation") {
            const json domain = p.value("spatial_domain", json::array({0.0, 1.0}));
            j["L"] = domain.size() > 1 ? domain.at(1) : json(1.0);
            j["N"] = p.value("terms", 0);
            j["c"] = params.value("c", 1.0);
            j["f"] = p.value("initial_condition", std::string());
            j["g"] = p.value("initial_velocity", std::string());
            j["t"] = p.value("time", 0.0);
            j["x0"] = p.value("evaluation_point", 0.0);
        } else if (topic == "laplace_pde") {
            const json dx = p.value("spatial_domain_x", json::array({0.0, 1.0}));
            const json dy = p.value("spatial_domain_y", json::array({0.0, 1.0}));
            j["a"] = dx.size() > 1 ? dx.at(1) : json(1.0);
            j["b"] = dy.size() > 1 ? dy.at(1) : json(1.0);
            j["f"] = p.value("boundary_condition", std::string());
            j["n"] = p.value("terms", 0);
        } else {
            const json domain = p.value("spatial_domain", json::array({0.0, 1.0}));
            j["L"] = domain.size() > 1 ? domain.at(1) : json(1.0);
            j["N"] = p.value("terms", 0);
            j["alpha"] = params.value("alpha", 0.0);
            j["f"] = p.value("initial_condition", std::string());
            j["t"] = p.value("time", 0.0);
            j["x0"] = p.value("evaluation_point", 0.0);
        }
    }

    if (!translated) j = p.is_object() ? p : json::object();
    if (!j.contains("mode") || !j["mode"].is_string()) j["mode"] = "topic";
    j["topic"] = legacy_topic_from_operation(op, p);
    return j.dump();
}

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

using Poly = std::vector<double>;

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

struct CallOutcome {
    bool parsed = false;
    json data;
    std::string error;
    bool null_pointer = false;
    bool timed_out = false;
    std::string raw_response;
};

struct CancelTokenGuard {
    infinit_cancel_token_t* token = nullptr;
    ~CancelTokenGuard() {
        if (token) infinit_cancel_token_free(token);
    }
};

// One shared timer thread manages every in-flight core request deadline and
// cancel token instead of spawning a thread per call.
class WatchdogService {
public:
    struct Request {
        uint64_t id = 0;
        std::chrono::steady_clock::time_point deadline;
        std::atomic<bool>* timed_out = nullptr;
        infinit_cancel_token_t* token = nullptr;
    };

    static WatchdogService& instance() {
        static WatchdogService service;
        return service;
    }

    uint64_t register_request(int timeout_ms, std::atomic<bool>& timed_out,
                              infinit_cancel_token_t* token) {
        if (timeout_ms <= 0) return 0;
        std::lock_guard<std::mutex> lk(mu_);
        const uint64_t id = next_id_++;
        Request r;
        r.id = id;
        r.deadline = std::chrono::steady_clock::now() +
                     std::chrono::milliseconds(timeout_ms);
        r.timed_out = &timed_out;
        r.token = token;
        requests_.push_back(r);
        cv_.notify_all();
        return id;
    }

    void unregister_request(uint64_t id) {
        if (id == 0) return;
        std::lock_guard<std::mutex> lk(mu_);
        requests_.erase(
            std::remove_if(requests_.begin(), requests_.end(),
                           [id](const Request& r) { return r.id == id; }),
            requests_.end());
        cv_.notify_all();
    }

private:
    WatchdogService() : thread_([this]() { run(); }) {}
    ~WatchdogService() {
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
            requests_.clear();
        }
        cv_.notify_all();
        if (thread_.joinable()) thread_.join();
    }

    void run() {
        std::unique_lock<std::mutex> lk(mu_);
        while (!stop_) {
            if (requests_.empty()) {
                cv_.wait(lk, [this]() { return stop_ || !requests_.empty(); });
                continue;
            }
            auto now = std::chrono::steady_clock::now();
            auto next_deadline = requests_.front().deadline;
            for (const auto& r : requests_)
                if (r.deadline < next_deadline) next_deadline = r.deadline;
            if (next_deadline > now) {
                cv_.wait_until(lk, next_deadline);
                continue;
            }
            std::vector<Request> expired;
            std::vector<Request> remaining;
            for (const auto& r : requests_) {
                if (r.deadline <= now) expired.push_back(r);
                else remaining.push_back(r);
            }
            requests_.swap(remaining);
            for (const auto& r : expired) {
                if (r.timed_out) r.timed_out->store(true, std::memory_order_relaxed);
                // Cancelled under the lock so call_live cannot free the token
                // until cancellation has completed.
                if (r.token) infinit_cancel_token_cancel(r.token);
            }
        }
    }

    std::mutex mu_;
    std::condition_variable cv_;
    std::vector<Request> requests_;
    uint64_t next_id_ = 1;
    bool stop_ = false;
    std::thread thread_;
};

struct WatchdogRegistration {
    uint64_t id = 0;
    ~WatchdogRegistration() { cancel(); }
    void cancel() {
        if (id != 0) {
            WatchdogService::instance().unregister_request(id);
            id = 0;
        }
    }
};

CallOutcome call_live(bool calc, const std::string& request, int timeout_ms) {
    CallOutcome out;
    try {
        std::string call_request = request;
        if (!calc) {
            json req = json::parse(request);
            if (!req.is_object())
                throw std::runtime_error("request is not a JSON object");
            req["backend"] = "ode";
            call_request = req.dump();
        }
        CancelTokenGuard token_guard{infinit_cancel_token_create()};
        if (!token_guard.token) {
            out.error = "failed to create cancel token";
            return out;
        }
        std::atomic<bool> timed_out{false};
        WatchdogRegistration watchdog;
        watchdog.id = WatchdogService::instance().register_request(
            timeout_ms, timed_out, token_guard.token);
        CorePtr p(infinit_core_read_json(call_request.c_str(), token_guard.token));
        watchdog.cancel();
        out.timed_out = timed_out.load(std::memory_order_relaxed);
        if (out.timed_out) {
            out.error = "core call exceeded timeout of " + std::to_string(timeout_ms) + " ms";
            return out;
        }
        if (!p) {
            out.error = "core returned null pointer";
            out.null_pointer = true;
            return out;
        }
        std::string raw(p.get());
        out.raw_response = raw;
        json parsed = json::parse(raw);
        out.data = std::move(parsed);
        out.parsed = true;
    } catch (const std::exception& e) {
        out.error = std::string("core response parse failure: ") + e.what();
    } catch (...) {
        out.error = "core response parse failure: unknown error";
    }
    return out;
}

} // namespace

InfinitAdapter::InfinitAdapter(std::string manifest_path) {
    std::string path = manifest_path;
    if (path == "adapters/infinit/manifest.json")
        path = capability_manifest::find_repo_path(path);
    manifest_ = capability_manifest::Manifest::from_file(path);
}

std::string InfinitAdapter::version() const {
    const char* v = ::ode_core_version();
    return v ? std::string(v) : std::string();
}

std::string InfinitAdapter::bridge_version() const {
    const char* v = ::infinit_core_bridge_version();
    return v ? std::string(v) : std::string();
}

engine::EngineResponse InfinitAdapter::solve(const harness::ProblemSpec& prob, int timeout_ms) {
    engine::EngineResponse r;
    std::string backend = operation_backend(prob);
    bool calc = backend == "calc";
    r.backend = backend;
    r.route = operation_route(prob, backend);
    try {
        r.raw_request = build_infinit_request(prob, backend);
    } catch (const std::exception& e) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = std::string("request construction failed: ") + e.what();
        return r;
    }
    auto start = std::chrono::steady_clock::now();
    CallOutcome live = call_live(calc, r.raw_request, timeout_ms);
    auto end = std::chrono::steady_clock::now();
    r.wall_ms = std::chrono::duration<double, std::milli>(end - start).count();
    if (live.timed_out) {
        r.status = engine::EngineResponse::Status::Timeout;
        r.diagnostic = live.error;
        r.raw_response = json{{"ok", false}, {"error", live.error}}.dump();
        return r;
    }
    if (!live.parsed) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = live.error;
        r.raw_response = json{{"ok", false}, {"error", live.error}}.dump();
        r.raw_metadata = json::object();
        r.set_meta("null_pointer", live.null_pointer);
    } else {
        fill_native_metadata(r, live.data, calc, prob);
    }
    return r;
}

engine::EngineResponse InfinitAdapter::response_from_recorded(
    const harness::ProblemSpec& prob, const std::string& response_json,
    const std::string& call_error) const {
    engine::EngineResponse r;
    std::string backend = operation_backend(prob);
    bool calc = backend == "calc";
    r.backend = backend;
    r.route = operation_route(prob, backend);
    try {
        r.raw_request = build_infinit_request(prob, backend);
    } catch (...) {
        r.raw_request = "{}";
    }
    if (!call_error.empty()) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = call_error;
        r.raw_response = json{{"ok", false}, {"error", call_error}}.dump();
        r.set_meta("null_pointer", call_error.find("null pointer") != std::string::npos);
        return r;
    }
    try {
        json data = json::parse(response_json);
        fill_native_metadata(r, data, calc, prob);
    } catch (const std::exception& e) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = std::string("core response parse failure: ") + e.what();
        r.raw_response = json{{"ok", false}, {"error", "core response parse failure"}}.dump();
    } catch (...) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = "core response parse failure: unknown error";
        r.raw_response = json{{"ok", false}, {"error", "core response parse failure"}}.dump();
    }
    return r;
}

} // namespace infinit_adapter
