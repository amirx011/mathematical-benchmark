// SPDX-License-Identifier: GPL-3.0-or-later
// Request translation from canonical ProblemSpec to the Infinit JSON ABI.
#include "infinit_internal.hpp"

namespace infinit_adapter {
namespace detail {

std::string truncate_text(const std::string& s, size_t max_len) {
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
                                        const json& params) {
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

} // namespace detail
} // namespace infinit_adapter
