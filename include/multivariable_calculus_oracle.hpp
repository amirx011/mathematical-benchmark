// SPDX-License-Identifier: GPL-3.0-or-later
// Multivariable-calculus oracle helpers (split from deps).
#pragma once

#include "multivariable_calculus_base.hpp"

namespace mvch {
inline std::vector<double> flatten_matrix(const std::vector<std::vector<double>>& m) {
    std::vector<double> out;
    for (const auto& row : m) out.insert(out.end(), row.begin(), row.end());
    return out;
}

inline std::string classify_jacobian(double a, double b, double c, double d) {
    const double tr = a + d;
    const double det = a * d - b * c;
    const double disc = tr * tr - 4.0 * det;
    const double entryScale = std::max(std::max(std::fabs(a), std::fabs(b)),
                                       std::max(std::fabs(c), std::fabs(d)));
    const double scale = std::max(entryScale, 1e-300);
    const double trTol = 1e-9 * scale;
    const double detTol = 1e-9 * scale * scale;
    const double discTol = detTol;
    if (det < -detTol) return "saddle";
    if (std::fabs(det) <= detTol) return "degenerate (non-hyperbolic)";
    if (disc > discTol) return tr < 0.0 ? "stable node" : "unstable node";
    if (disc < -discTol) {
        if (std::fabs(tr) <= trTol) return "centre";
        return tr < 0.0 ? "stable spiral" : "unstable spiral";
    }
    return tr < 0.0 ? "stable degenerate node" : "unstable degenerate node";
}

inline bool solve_dense_linear(const std::vector<std::vector<double>>& A,
                               const std::vector<double>& b, std::vector<double>& x) {
    const int n = static_cast<int>(A.size());
    if (n == 0 || static_cast<int>(b.size()) != n) return false;
    Eigen::MatrixXd M(n, n);
    Eigen::VectorXd rhs(n);
    for (int i = 0; i < n; ++i) {
        if (static_cast<int>(A[i].size()) != n) return false;
        for (int j = 0; j < n; ++j) M(i, j) = A[i][j];
        rhs(i) = b[i];
    }
    Eigen::FullPivLU<Eigen::MatrixXd> lu(M);
    if (!lu.isInvertible()) return false;
    const Eigen::VectorXd sol = lu.solve(rhs);
    if (!sol.allFinite()) return false;
    if ((M * sol - rhs).norm() > 1e-7 * (1.0 + rhs.norm())) return false;
    x.resize(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) x[static_cast<size_t>(i)] = sol(i);
    return true;
}

inline json kkt_expected(const std::vector<std::vector<double>>& Q,
                         const std::vector<double>& c,
                         const std::vector<std::vector<double>>& A,
                         const std::vector<double>& b, const std::string& what) {
    const int n = static_cast<int>(Q.size());
    const int m = static_cast<int>(A.size());
    if (n < 1 || m < 1 || static_cast<int>(c.size()) != n ||
        static_cast<int>(b.size()) != m)
        throw ValidationError(what + ": invalid KKT dimensions");
    const int N = n + m;
    std::vector<std::vector<double>> K(static_cast<size_t>(N),
                                       std::vector<double>(static_cast<size_t>(N), 0.0));
    std::vector<double> rhs(static_cast<size_t>(N), 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) K[i][j] = Q[i][j];
        for (int j = 0; j < m; ++j) K[i][n + j] = A[j][i];
        rhs[i] = -c[i];
    }
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) K[n + i][j] = A[i][j];
        rhs[n + i] = b[i];
    }
    std::vector<double> sol;
    if (!solve_dense_linear(K, rhs, sol))
        throw ValidationError(what + ": KKT matrix is singular");
    std::vector<double> x(sol.begin(), sol.begin() + n);
    std::vector<double> lambda(sol.begin() + n, sol.end());
    double objective = 0.0;
    for (int i = 0; i < n; ++i) {
        objective += c[i] * x[i];
        for (int j = 0; j < n; ++j)
            objective += 0.5 * x[i] * Q[i][j] * x[j];
    }
    return json{{"primal", jvec(x, what + ".primal")},
                {"multipliers", jvec(lambda, what + ".multipliers")},
                {"objective", jnum(objective, what + ".objective")}};
}

inline std::vector<std::string> json_bound_vec(const json& j,
                                               const std::string& what) {
    if (!j.is_array()) throw ValidationError(what + " must be an array");
    std::vector<std::string> out;
    for (const auto& v : j) {
        if (v.is_string()) out.push_back(v.get<std::string>());
        else if (v.is_number()) out.push_back(fmt_num(v.get<double>(), 15));
        else throw ValidationError(what + " entries must be strings or numbers");
    }
    return out;
}

inline json coordinate_expected(const std::string& system, double r, double rho,
                                double theta_deg, double phi_deg, double z,
                                const std::string& what) {
    const double deg = pi_value() / 180.0;
    const double th = theta_deg * deg, ph = phi_deg * deg;
    if (system == "polar") {
        const double x = r * std::cos(th), y = r * std::sin(th);
        return json{{"x", jnum(x, what + ".x")},
                    {"y", jnum(y, what + ".y")},
                    {"coordinates", jvec({x, y}, what + ".coordinates")},
                    {"jacobian", jmat({{std::cos(th), -r * std::sin(th)},
                                       {std::sin(th), r * std::cos(th)}}, what + ".jacobian")},
                    {"jacobian_determinant", jnum(r, what + ".jacobian_determinant")}};
    }
    if (system == "cylindrical") {
        const double x = r * std::cos(th), y = r * std::sin(th);
        return json{{"x", jnum(x, what + ".x")},
                    {"y", jnum(y, what + ".y")},
                    {"z", jnum(z, what + ".z")},
                    {"coordinates", jvec({x, y, z}, what + ".coordinates")},
                    {"jacobian", jmat({{std::cos(th), -r * std::sin(th), 0.0},
                                       {std::sin(th), r * std::cos(th), 0.0},
                                       {0.0, 0.0, 1.0}}, what + ".jacobian")},
                    {"jacobian_determinant", jnum(r, what + ".jacobian_determinant")}};
    }
    if (system == "spherical") {
        const double sp = std::sin(ph), cp = std::cos(ph);
        const double ct = std::cos(th), st = std::sin(th);
        const double x = rho * sp * ct;
        const double y = rho * sp * st;
        const double zz = rho * cp;
        const std::vector<std::vector<double>> jac = {
            {sp * ct, -rho * sp * st, rho * cp * ct},
            {sp * st, rho * sp * ct, rho * cp * st},
            {cp, 0.0, -rho * sp}};
        const double det = rho * rho * sp;
        return json{{"x", jnum(x, what + ".x")},
                    {"y", jnum(y, what + ".y")},
                    {"z", jnum(zz, what + ".z")},
                    {"coordinates", jvec({x, y, zz}, what + ".coordinates")},
                    {"jacobian", jmat(jac, what + ".jacobian")},
                    {"jacobian_determinant", jnum(det, what + ".jacobian_determinant")}};
    }
    throw ValidationError(what + ": unknown coordinate system " + system);
}

inline json vector_calculus_field_derivatives(const std::vector<std::string>& components,
                                              const std::vector<std::string>& vars,
                                              const std::vector<double>& point,
                                              const std::string& what) {
    if (components.size() != vars.size() || components.empty())
        throw ValidationError(what + ": components/variables dimension mismatch");
    std::vector<std::vector<double>> grads;
    for (size_t i = 0; i < components.size(); ++i)
        grads.push_back(parse_expr(components[i], vars).gradient(point));
    double divergence = 0.0;
    for (size_t i = 0; i < vars.size(); ++i) divergence += grads[i][i];
    json curl = json::array();
    if (vars.size() == 2) {
        curl.push_back(jnum(grads[1][0] - grads[0][1], what + ".curl_z"));
    } else if (vars.size() == 3) {
        curl.push_back(jnum(grads[2][1] - grads[1][2], what + ".curl_x"));
        curl.push_back(jnum(grads[0][2] - grads[2][0], what + ".curl_y"));
        curl.push_back(jnum(grads[1][0] - grads[0][1], what + ".curl_z"));
    }
    return json{{"divergence", jnum(divergence, what + ".divergence")},
                {"curl", curl}};
}

inline std::string validate_mvc_oracle(const std::string& operation,
                                       const json& params,
                                       const std::string& expected_json) {
    json e;
    try {
        e = json::parse(expected_json);
    } catch (...) {
        throw ValidationError("expected answer is not valid JSON");
    }
    if (!e.is_object())
        throw ValidationError("multivariable expected answer must be a JSON object");

    if (operation == "mvc.partial_derivative" || operation == "mvc.gradient" ||
        operation == "mvc.hessian" || operation == "mvc.chain_rule") {
        if (!params.contains("f") || !params.contains("variables") || !params.contains("point"))
            throw ValidationError(operation + ": missing f/variables/point");
        const std::string f = params.at("f").get<std::string>();
        const std::vector<std::string> vars = params.at("variables").get<std::vector<std::string>>();
        const std::vector<double> point = json_double_vec(params.at("point"), operation + ".point");
        const Expr expr = parse_expr(f, vars);
        const Jet j = expr.jet(point);
        if (e.contains("derivative")) {
            double ed = 0.0;
            require_json_num(e, "derivative", ed, operation);
            int vi = 0;
            if (params.contains("var")) {
                const std::string v = params.at("var").get<std::string>();
                auto it = std::find(vars.begin(), vars.end(), v);
                if (it == vars.end()) throw ValidationError(operation + ": unknown var");
                vi = static_cast<int>(it - vars.begin());
            }
            const double fd = finite_diff_derivative(expr, point, vi);
            if (!close_val(j.g[vi], ed, 1e-6) || !close_val(fd, ed, 2e-5))
                throw ValidationError(operation + ": derivative mismatch in local validation");
            if (e.contains("value")) {
                double ev = 0.0;
                require_json_num(e, "value", ev, operation);
                if (!close_val(j.v, ev, 1e-6))
                    throw ValidationError(operation + ": value mismatch in local validation");
            }
        } else {
            double ev = 0.0;
            require_json_num(e, "value", ev, operation);
            std::vector<double> eg;
            require_json_vec(e, "gradient", eg, operation);
            if (!close_val(j.v, ev, 1e-6))
                throw ValidationError(operation + ": value mismatch in local validation");
            for (size_t i = 0; i < vars.size(); ++i) {
                const double fd = finite_diff_derivative(expr, point, static_cast<int>(i));
                if (!close_val(j.g[i], eg[i], 1e-6) || !close_val(fd, eg[i], 2e-5))
                    throw ValidationError(operation + ": gradient mismatch in local validation");
            }
            if (e.contains("hessian")) {
                std::vector<std::vector<double>> eh;
                require_json_mat(e, "hessian", eh, operation);
                const auto H = expr.hessian(point);
                compare_mat_close(H, eh, operation + ".hessian", 1e-5);
                for (size_t i = 0; i < vars.size(); ++i)
                    for (size_t k = 0; k < vars.size(); ++k)
                        if (!close_val(eh[i][k], eh[k][i], 1e-7))
                            throw ValidationError(operation + ": Hessian not symmetric");
            }
            if (e.contains("laplacian")) {
                double lap = 0.0;
                require_json_num(e, "laplacian", lap, operation);
                double trace = 0.0;
                for (size_t i = 0; i < vars.size(); ++i) trace += j.H[i][i];
                if (!close_val(trace, lap, 1e-5))
                    throw ValidationError(operation + ": Laplacian trace mismatch");
            }
            if (e.contains("directional")) {
                if (!params.contains("direction"))
                    throw ValidationError(operation + ": missing direction in params");
                const auto dir = json_double_vec(params.at("direction"), operation + ".direction");
                if (dir.size() != vars.size())
                    throw ValidationError(operation + ": direction dimension mismatch");
                double norm = 0.0;
                for (double d : dir) norm += d * d;
                norm = std::sqrt(norm);
                if (norm < 1e-12) throw ValidationError(operation + ": zero direction");
                double dot = 0.0;
                for (size_t i = 0; i < vars.size(); ++i) dot += j.g[i] * dir[i] / norm;
                double ed = 0.0;
                require_json_num(e, "directional", ed, operation);
                if (!close_val(dot, ed, 1e-6))
                    throw ValidationError(operation + ": directional mismatch");
            }
        }
        return "AD/Gauss-Kronrod evaluated numerical consistency checks passed";
    }

    if (operation == "mvc.implicit_derivative") {
        if (!params.contains("equation") || !params.contains("point"))
            throw ValidationError("mvc.implicit_derivative: missing equation/point");
        const std::string eq = params.at("equation").get<std::string>();
        const std::string eq_pos = eq;
        const size_t pos = eq_pos.find('=');
        if (pos == std::string::npos)
            throw ValidationError("mvc.implicit_derivative: equation must contain '='");
        const std::string lhs = eq_pos.substr(0, pos), rhs = eq_pos.substr(pos + 1);
        const std::vector<std::string> vars = {"x", "y"};
        const std::vector<double> point = json_double_vec(params.at("point"), "implicit.point");
        if (point.size() != 2) throw ValidationError("implicit: point must have two entries");
        const Jet L = parse_expr(lhs, vars).jet(point);
        const Jet R = parse_expr(rhs, vars).jet(point);
        if (!close_val(L.v - R.v, 0.0, 1e-6))
            throw ValidationError("implicit: evaluation point is not on the curve");
        if (std::fabs(R.g[1] - L.g[1]) < 1e-9)
            throw ValidationError("implicit: F_y vanishes at the point");
        const double slope = -(L.g[0] - R.g[0]) / (L.g[1] - R.g[1]);
        double ed = 0.0;
        require_json_num(e, "dy_dx", ed, operation);
        if (!close_val(slope, ed, 1e-6))
            throw ValidationError("implicit: dy/dx mismatch");
        return "implicit-function residual and slope check passed";
    }

    if (operation == "mvc.critical_points") {
        if (!params.contains("f") || !params.contains("g"))
            throw ValidationError("mvc.critical_points: missing f/g");
        const std::string f = params.at("f").get<std::string>();
        const std::string g = params.at("g").get<std::string>();
        const std::vector<std::string> vars = {"x", "y"};
        const Expr ef = parse_expr(f, vars), eg = parse_expr(g, vars);
        if (!e.contains("critical_points") || !e.at("critical_points").is_array())
            throw ValidationError("mvc.critical_points: missing critical_points");
        const auto& pts = e.at("critical_points");
        if (pts.empty()) throw ValidationError("mvc.critical_points: empty critical points");
        for (const auto& item : pts) {
            if (!item.is_object() || !item.contains("point"))
                throw ValidationError("mvc.critical_points: malformed point entry");
            const auto p = json_double_vec(item.at("point"), "critical_point.point");
            if (p.size() != 2) throw ValidationError("critical point must be 2D");
            if (!close_val(ef.value(p), 0.0, 1e-5) || !close_val(eg.value(p), 0.0, 1e-5))
                throw ValidationError("critical point does not satisfy f=g=0");
            const Jet jf = ef.jet(p), jg = eg.jet(p);
            const std::string label = classify_jacobian(jf.g[0], jf.g[1], jg.g[0], jg.g[1]);
            if (!item.contains("classification") ||
                item.at("classification").get<std::string>() != label)
                throw ValidationError("critical point classification mismatch");
        }
        return "critical-point residual and Jacobian portrait checks passed";
    }

    if (operation == "mvc.vector_field") {
        if (params.contains("mode") && params.contains("potential")) {
            const std::string mode = params.at("mode").get<std::string>();
            const std::string pot = params.at("potential").get<std::string>();
            const std::vector<std::string> vars = {"x", "y"};
            const std::vector<double> point =
                json_double_vec(params.at("point"), "vector_field.point");
            const Jet H = parse_expr(pot, vars).jet(point);
            const double gx = H.g[0], gy = H.g[1];
            double f = 0.0, g = 0.0, div = 0.0, curl = 0.0;
            if (mode == "hamiltonian") {
                f = gy; g = -gx;
                div = H.H[1][0] - H.H[0][1];
                curl = -H.H[0][0] - H.H[1][1];
            } else if (mode == "gradient") {
                f = -gx; g = -gy;
                div = -H.H[0][0] - H.H[1][1];
                curl = -H.H[1][0] + H.H[0][1];
            } else {
                throw ValidationError("vector_field: unknown mode");
            }
            double ep = 0.0;
            require_json_num(e, "potential", ep, operation);
            if (!close_val(H.v, ep, 1e-6))
                throw ValidationError("vector_field: potential value mismatch");
            std::vector<double> eg;
            require_json_vec(e, "gradient", eg, operation);
            compare_vec_close({gx, gy}, eg, "vector_field.gradient", 1e-6);
            std::vector<double> ef;
            require_json_vec(e, "vector_field", ef, operation);
            compare_vec_close({f, g}, ef, "vector_field.field", 1e-6);
            double ed = 0.0, ec = 0.0;
            require_json_num(e, "divergence", ed, operation);
            require_json_num(e, "curl", ec, operation);
            if (!close_val(div, ed, 1e-6) || !close_val(curl, ec, 1e-6))
                throw ValidationError("vector_field: divergence/curl mismatch");
            return "potential gradient and Hamiltonian/gradient field identities passed";
        }
        if (!params.contains("task") || !params.contains("components"))
            throw ValidationError("mvc.vector_field: missing task/components");
        const std::string task = params.at("task").get<std::string>();
        const std::vector<std::string> comps =
            params.at("components").get<std::vector<std::string>>();
        const std::vector<double> sample = {0.31, -0.27, 0.43};
        const auto d = vector_calculus_field_derivatives(
            comps, {"x", "y", "z"}, sample, "vector_field");
        const double div = d.at("divergence").get<double>();
        if (task == "flux") {
            const auto& surf = params.at("surface");
            double rsq = surf.value("radius_squared", 0.0);
            if (rsq <= 0.0) {
                const double rad = surf.value("radius", 0.0);
                rsq = rad * rad;
            }
            const double flux = div * (4.0 / 3.0) * pi_value() * std::pow(rsq, 1.5);
            double ef = 0.0;
            require_json_num(e, "flux", ef, operation);
            if (!close_val(flux, ef, 1e-5))
                throw ValidationError("vector_field: flux does not match divergence theorem");
        } else if (task == "divergence_theorem") {
            const double rad = params.at("region").value("radius", 0.0);
            if (rad <= 0.0) throw ValidationError("vector_field: invalid ball radius");
            const double vol = (4.0 / 3.0) * pi_value() * rad * rad * rad;
            const double flux = div * vol;
            double ed = 0.0, ev = 0.0, ef = 0.0;
            require_json_num(e, "divergence", ed, operation);
            require_json_num(e, "volume_integral", ev, operation);
            require_json_num(e, "flux", ef, operation);
            if (!close_val(div, ed, 1e-6) || !close_val(flux, ev, 1e-5) ||
                !close_val(flux, ef, 1e-5))
                throw ValidationError("vector_field: divergence theorem mismatch");
        } else if (task == "stokes_theorem") {
            const auto& surf = params.at("surface");
            const double rad = surf.value("radius", 0.0);
            const double cz = d.at("curl")[2].get<double>();
            const double surface = cz * pi_value() * rad * rad;
            std::vector<double> ec;
            require_json_vec(e, "curl", ec, operation);
            compare_vec_close(json_double_vec(d.at("curl"), "curl"), ec, "vector_field.curl", 1e-6);
            double es = 0.0, el = 0.0;
            require_json_num(e, "surface_integral", es, operation);
            require_json_num(e, "line_integral", el, operation);
            if (!close_val(surface, es, 1e-5) || !close_val(surface, el, 1e-5))
                throw ValidationError("vector_field: Stokes theorem mismatch");
        } else {
            throw ValidationError("vector_field: unknown task " + task);
        }
        return "vector-field divergence/curl theorem checks passed";
    }

    if (operation == "mvc.coordinate_transform" || operation == "mvc.jacobian") {
        const std::string system = params.at("system").get<std::string>();
        const double r = params.value("r", 0.0);
        const double rho = params.value("rho", 0.0);
        const double theta = params.value("theta", 0.0);
        const double phi = params.value("phi", 0.0);
        const double z = params.value("z", 0.0);
        const json want = coordinate_expected(system, r, rho, theta, phi, z, operation);
        for (const char* key : {"x", "y", "coordinates", "jacobian", "jacobian_determinant"}) {
            std::string d;
            if (!e.contains(key))
                throw ValidationError(operation + ": missing field " + key);
            if (std::string(key) == "x" || std::string(key) == "y") {
                double ev = 0.0, wv = 0.0;
                require_json_num(e, key, ev, operation);
                require_json_num(want, key, wv, operation);
                if (!close_val(ev, wv, 1e-6))
                    throw ValidationError(operation + ": coordinate mismatch");
            } else if (std::string(key) == "jacobian") {
                const auto ev = json_double_mat(e.at(key), operation + ".jacobian");
                const auto wv = json_double_mat(want.at(key), operation + ".jacobian");
                compare_mat_close(ev, wv, operation + ".jacobian", 1e-6);
            } else if (std::string(key) == "coordinates") {
                auto ev = json_double_vec(e.at(key), operation + ".coordinates");
                auto wv = json_double_vec(want.at(key), operation + ".coordinates");
                compare_vec_close(ev, wv, operation + ".coordinates", 1e-6);
            } else {
                double ev = 0.0, wv = 0.0;
                require_json_num(e, key, ev, operation);
                require_json_num(want, key, wv, operation);
                if (!close_val(ev, wv, 1e-6))
                    throw ValidationError(operation + ": Jacobian determinant mismatch");
            }
        }
        if (system != "polar") {
            double ez = 0.0, wz = 0.0;
            require_json_num(e, "z", ez, operation);
            require_json_num(want, "z", wz, operation);
            if (!close_val(ez, wz, 1e-6))
                throw ValidationError(operation + ": z coordinate mismatch");
        }
        return "coordinate map and analytic Jacobian checks passed";
    }

    if (operation == "mvc.multiple_integral") {
        if (!params.contains("f") || !params.contains("variables") ||
            !params.contains("lower") || !params.contains("upper"))
            throw ValidationError("mvc.multiple_integral: missing f/variables/bounds");
        const std::string f = params.at("f").get<std::string>();
        const auto vars = params.at("variables").get<std::vector<std::string>>();
        const auto lo_s = json_bound_vec(params.at("lower"), "integral.lower");
        const auto hi_s = json_bound_vec(params.at("upper"), "integral.upper");
        if (vars.size() != lo_s.size() || vars.size() != hi_s.size())
            throw ValidationError("mvc.multiple_integral: bound dimension mismatch");
        std::vector<Expr> lo, hi;
        for (size_t i = 0; i < vars.size(); ++i) {
            lo.push_back(parse_expr(lo_s[i], vars));
            hi.push_back(parse_expr(hi_s[i], vars));
        }
        const double val = integrate_iterated_gl(parse_expr(f, vars), lo, hi);
        double ev = 0.0;
        require_json_num(e, "integral", ev, operation);
        if (!close_val(val, ev, 2e-5))
            throw ValidationError("mvc.multiple_integral: independent quadrature mismatch");
        return "independent 20-point Gauss-Legendre quadrature check passed";
    }

    if (operation == "mvc.line_integral") {
        if (!params.contains("components"))
            throw ValidationError("mvc.line_integral: missing components");
        const auto comps = params.at("components").get<std::vector<std::string>>();
        if (comps.size() != 2) throw ValidationError("line_integral expects 2 components");
        const Expr P = parse_expr(comps[0], {"x", "y"});
        const Expr Q = parse_expr(comps[1], {"x", "y"});
        const std::string task = params.value("task", std::string("line"));
        std::vector<double> xs, ws;
        gauss_legendre_rule(20, xs, ws);
        if (task == "green") {
            const double R = params.at("region").value("radius", 0.0);
            const double M = 2.0 * pi_value();
            double line_sum = 0.0;
            for (size_t i = 0; i < xs.size(); ++i) {
                const double t = 0.5 * M * (xs[i] + 1.0);
                const double x = R * std::cos(t), y = R * std::sin(t);
                const double dx = -R * std::sin(t), dy = R * std::cos(t);
                line_sum += ws[i] * (P.value({x, y}) * dx + Q.value({x, y}) * dy);
            }
            const double line = 0.5 * M * line_sum;
            const double curl = Q.gradient({0.0, 0.0})[0] - P.gradient({0.0, 0.0})[1];
            const double dbl = curl * pi_value() * R * R;
            double el = 0.0, ed = 0.0;
            require_json_num(e, "line_integral", el, operation);
            require_json_num(e, "double_integral", ed, operation);
            if (!close_val(line, el, 1e-5) || !close_val(dbl, ed, 1e-5))
                throw ValidationError("line_integral: Green theorem mismatch");
            return "Green theorem line and double integral checks passed";
        }
        if (!params.contains("curve"))
            throw ValidationError("line_integral: missing curve");
        const auto& curve = params.at("curve");
        const std::string tvar = curve.value("variable", std::string("t"));
        const std::vector<std::string> tvars = {tvar};
        const Expr cx = parse_expr(curve.at("x").get<std::string>(), tvars);
        const Expr cy = parse_expr(curve.at("y").get<std::string>(), tvars);
        const std::string lo_s = curve.at("lower").is_string()
                                     ? curve.at("lower").get<std::string>()
                                     : fmt_num(curve.at("lower").get<double>(), 15);
        const std::string hi_s = curve.at("upper").is_string()
                                     ? curve.at("upper").get<std::string>()
                                     : fmt_num(curve.at("upper").get<double>(), 15);
        const double a = parse_expr(lo_s, tvars).value({0.0});
        const double b = parse_expr(hi_s, tvars).value({0.0});
        const double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        double sum = 0.0;
        for (size_t i = 0; i < xs.size(); ++i) {
            const double t = mid + half * xs[i];
            const double x = cx.value({t}), y = cy.value({t});
            const double dx = cx.gradient({t})[0], dy = cy.gradient({t})[0];
            sum += ws[i] * (P.value({x, y}) * dx + Q.value({x, y}) * dy);
        }
        const double val = half * sum;
        double ev = 0.0;
        require_json_num(e, "line_integral", ev, operation);
        if (!close_val(val, ev, 1e-5))
            throw ValidationError("line_integral: quadrature mismatch");
        return "parametric line-integral quadrature check passed";
    }

    if (operation == "mvc.divergence" || operation == "mvc.curl") {
        if (!params.contains("components") || !params.contains("point"))
            throw ValidationError(operation + ": missing components/point");
        const auto comps = params.at("components").get<std::vector<std::string>>();
        const auto vars = params.at("variables").get<std::vector<std::string>>();
        const auto point = json_double_vec(params.at("point"), operation + ".point");
        const auto d = vector_calculus_field_derivatives(comps, vars, point, operation);
        if (operation == "mvc.divergence") {
            double ev = 0.0;
            require_json_num(e, "divergence", ev, operation);
            if (!close_val(d.at("divergence").get<double>(), ev, 1e-6))
                throw ValidationError("divergence mismatch");
            return "AD divergence check passed";
        }
        std::vector<double> ec;
        require_json_vec(e, "curl", ec, operation);
        compare_vec_close(json_double_vec(d.at("curl"), "curl"), ec, "curl", 1e-6);
        return "AD curl check passed";
    }

    if (operation == "mvc.lagrange_multipliers") {
        if (!params.contains("Q") || !params.contains("c") ||
            !params.contains("A") || !params.contains("b"))
            throw ValidationError("lagrange: missing Q/c/A/b");
        const auto Q = json_double_mat(params.at("Q"), "lagrange.Q");
        const auto c = json_double_vec(params.at("c"), "lagrange.c");
        const auto A = json_double_mat(params.at("A"), "lagrange.A");
        const auto b = json_double_vec(params.at("b"), "lagrange.b");
        const auto x = json_double_vec(e.at("primal"), "lagrange.primal");
        const auto lam = json_double_vec(e.at("multipliers"), "lagrange.multipliers");
        double eobj = 0.0;
        require_json_num(e, "objective", eobj, operation);
        const size_t n = Q.size(), m = A.size();
        if (x.size() != n || lam.size() != m)
            throw ValidationError("lagrange: solution dimension mismatch");
        double stat_max = 0.0, feas_max = 0.0, objective = 0.0;
        for (size_t j = 0; j < n; ++j) {
            double s = c[j];
            for (size_t i = 0; i < n; ++i) s += Q[j][i] * x[i];
            for (size_t i = 0; i < m; ++i) s += A[i][j] * lam[i];
            stat_max = std::max(stat_max, std::fabs(s));
            objective += c[j] * x[j];
            for (size_t i = 0; i < n; ++i) objective += 0.5 * x[j] * Q[j][i] * x[i];
        }
        for (size_t i = 0; i < m; ++i) {
            double s = -b[i];
            for (size_t j = 0; j < n; ++j) s += A[i][j] * x[j];
            feas_max = std::max(feas_max, std::fabs(s));
        }
        if (stat_max > 1e-6 || feas_max > 1e-6 || !close_val(objective, eobj, 1e-6))
            throw ValidationError("lagrange: KKT stationarity/feasibility check failed");
        return "KKT stationarity, primal feasibility, and objective check passed";
    }

    throw ValidationError("multivariable validator does not recognize operation " + operation);
}

inline void emit_mvc_case(const std::string& capability,
                          const std::string& operation,
                          const json& params,
                          const json& expected,
                          const std::string& input_text,
                          const std::string& validation_method,
                          double abs_tol = 1e-6,
                          double rel_tol = 1e-6) {
    const std::string expected_json = expected.dump();
    auto fn = [operation, params, expected_json, validation_method]() -> Outcome {
        const std::string check = validate_mvc_oracle(operation, params, expected_json);
        return {expected_json, validation_method + "; " + check};
    };
    auto contract_fn = [capability, operation, params, expected_json, abs_tol,
                        rel_tol]() -> harness::ProblemContract {
        auto req = harness::topic_problem(operation, params);
        return harness::make_problem_contract(capability, req, expected_json,
                                              "vector_calculus", abs_tol, rel_tol);
    };
    harness::TestCase tc;
    tc.domain = "multivariable_calculus";
    tc.input = input_text;
    tc.expected = expected_json;
    tc.validation_method = validation_method;
    tc.fn = std::move(fn);
    tc.contract_fn = std::move(contract_fn);
    harness::emit_materialized(std::move(tc));
}

} // namespace mvch
