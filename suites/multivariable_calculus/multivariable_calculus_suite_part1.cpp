// SPDX-License-Identifier: GPL-3.0-or-later
// multivariable_calculus_suite suite case builders, part 1.
#include "multivariable_calculus_suite_helpers.hpp"

namespace mvc_gen {


void build_partial_case(int local) {
    mvch::SplitMix64 rng(mvch::mvc_block_seed(0x110, local));
    const bool three = (local % 10 < 3);
    MvcExprCase c = make_mvc_expr(rng, local, three);
    json params = {{"f", c.expr}, {"variables", c.vars}, {"point", c.point}};
    std::vector<double> dir;
    bool has_dir = false;
    if (local % 2 == 0) {
        for (size_t i = 0; i < c.vars.size(); ++i)
            dir.push_back(double(rng.rangeInt(-3, 3)));
        bool all_zero = true;
        for (double v : dir) if (v != 0.0) all_zero = false;
        if (all_zero) dir[0] = 1.0;
        params["direction"] = dir;
        has_dir = true;
    }
    std::string input = "partials of " + c.expr + " at " + mvch::point_text(c.point);
    if (has_dir) input += " along " + mvch::point_text(dir);
    const json expected = partial_expected(c.expr, c.vars, c.point,
                                           has_dir ? &dir : nullptr);
    const std::string op = has_dir ? "mvc.gradient" : "mvc.partial_derivative";
    add_case(kCapPartial, op, params, expected, input,
             "exact forward-mode AD value/gradient/Hessian/Laplacian"
             + std::string(has_dir ? "/directional" : "") + " evaluation");
}


void build_hessian_case(int local) {
    mvch::SplitMix64 rng(mvch::mvc_block_seed(0x111, local));
    const bool three = (local % 4 == 0);
    MvcExprCase c = make_mvc_expr(rng, local + 3, three);
    json params = {{"f", c.expr}, {"variables", c.vars}, {"point", c.point}};
    const json expected = partial_expected(c.expr, c.vars, c.point, nullptr);
    std::string input = "Hessian/Schwarz check of " + c.expr + " at " +
                        mvch::point_text(c.point);
    add_case(kCapHessian, "mvc.hessian", params, expected, input,
             "exact forward-mode AD Hessian with symmetry/Laplacian consistency");
}


void build_chain_explicit_case(int local) {
    mvch::SplitMix64 rng(mvch::mvc_block_seed(0x112, local));
    const long long a = rng.rangeInt(1, 3), b = rng.rangeInt(-3, 3);
    const long long c = rng.rangeInt(1, 3), d = rng.rangeInt(-3, 3);
    std::string xt = "(" + std::to_string(a) + "*t^2 + (" + std::to_string(b) + "))";
    std::string yt = "(" + std::to_string(c) + "*t^3 + (" + std::to_string(d) + ")*t + 1)";
    std::string expr;
    switch (local % 5) {
        case 0: expr = xt + "^2*" + yt + " + sin(" + xt + "*" + yt + ")"; break;
        case 1: expr = "exp(" + xt + "*" + yt + ") + cos(" + xt + " + " + yt + ")"; break;
        case 2: expr = "sqrt(1 + " + xt + "^2 + " + yt + "^2)"; break;
        case 3: expr = "ln(1 + " + xt + "^2*" + yt + "^2) + " + xt + "*" + yt; break;
        default: expr = "(" + xt + " + 2*" + yt + ")^3*cos(" + xt + ")"; break;
    }
    const double t0 = double((local % 3) - 1) * 0.5;
    std::vector<std::string> vars = {"t"};
    std::vector<double> point = {t0};
    const mvch::Expr e = mvch::parse_expr(expr, vars);
    const mvch::Jet j = e.jet(point);
    json expected = {{"value", mvch::jnum(j.v, "chain.value")},
                     {"derivative", mvch::jnum(j.g[0], "chain.derivative")}};
    json params = {{"f", expr}, {"var", "t"}, {"variables", vars}, {"point", point}};
    std::string input = "d/dt of f(x(t),y(t)) = " + expr + " at t=" + mvch::fmt_num(t0);
    add_case(kCapChain, "mvc.chain_rule", params, expected, input,
             "exact forward-mode AD univariate chain-rule evaluation");
}


void build_chain_partial_case(int local) {
    mvch::SplitMix64 rng(mvch::mvc_block_seed(0x113, local));
    const long long a = rng.rangeInt(1, 3), b = rng.rangeInt(-2, 2);
    const bool three = (local % 5 == 0);
    std::vector<std::string> vars = three ? std::vector<std::string>{"x", "y", "z"}
                                          : std::vector<std::string>{"x", "y"};
    std::vector<double> point;
    for (size_t i = 0; i < vars.size(); ++i)
        point.push_back(double(rng.rangeInt(-2, 2)));
    std::string expr;
    if (!three) {
        switch (local % 4) {
            case 0: expr = "sin((" + std::to_string(a) + "*x + (" + std::to_string(b) +
                           ")*y)^2) + exp(x*y)"; break;
            case 1: expr = "ln(2 + (x*y)^2) + " + std::to_string(a) + "*cos(x - y)"; break;
            case 2: expr = "sqrt(3 + x^2*y^2) + " + std::to_string(b) + "*x*y"; break;
            default: expr = "cos(x^2 - y^2)*exp(" + std::to_string(a) + "*x*y)"; break;
        }
    } else {
        switch (local % 3) {
            case 0: expr = "sin(x*y*z) + ln(1 + x^2 + y^2 + z^2)"; break;
            case 1: expr = "exp(" + std::to_string(a) + "*x*y + z^2) + cos(y*z)"; break;
            default: expr = "sqrt(2 + x^2*y^2*z^2) + " + std::to_string(a) + "*x*y*z"; break;
        }
    }
    json params = {{"f", expr}, {"variables", vars}, {"point", point}};
    const json expected = partial_expected(expr, vars, point, nullptr);
    std::string input = "chain rule partials of " + expr + " at " + mvch::point_text(point);
    add_case(kCapChain, "mvc.chain_rule", params, expected, input,
             "exact forward-mode AD multivariable chain-rule partials");
}


void build_implicit_case(int local) {
    mvch::SplitMix64 rng(mvch::mvc_block_seed(0x114, local));
    const long long a = rng.rangeInt(2, 6), b = rng.rangeInt(1, 5);
    const long long c = rng.rangeInt(1, 4), d = rng.rangeInt(1, 8);
    std::string eq;
    switch (local % 7) {
        case 0: eq = std::to_string(a) + "*x^2 + " + std::to_string(b) + "*y^2 = " + std::to_string(d); break;
        case 1: eq = "x^2 + " + std::to_string(a) + "*x*y + " + std::to_string(b) + "*y^2 = " + std::to_string(d); break;
        case 2: eq = "x^3 + y^3 = " + std::to_string(c) + "*x*y"; break;
        case 3: eq = "y^3 + " + std::to_string(a) + "*y = " + std::to_string(b) + "*x^2 + " + std::to_string(c) + "*x"; break;
        case 4: eq = "sin(x*y) = " + std::to_string(c) + "*x + y"; break;
        case 5: eq = "exp(x*y) = " + std::to_string(c) + "*x + " + std::to_string(b) + "*y"; break;
        default: eq = "ln(1 + x^2 + y^2) = " + std::to_string(c) + "*x + " + std::to_string(b) + "*y"; break;
    }
    const size_t eq_pos = eq.find('=');
    const std::string lhs = eq.substr(0, eq_pos), rhs = eq.substr(eq_pos + 1);
    const double x_seed = -1.5 + 0.25 * (local % 13);
    std::vector<double> point;
    if (!find_implicit_point(lhs, rhs, x_seed, point))
        throw ValidationError("failed to find non-degenerate implicit point for: " + eq);
    const mvch::Expr L = mvch::parse_expr(lhs, {"x", "y"});
    const mvch::Expr R = mvch::parse_expr(rhs, {"x", "y"});
    const mvch::Jet jl = L.jet(point), jr = R.jet(point);
    const double slope = -(jl.g[0] - jr.g[0]) / (jl.g[1] - jr.g[1]);
    json params = {{"equation", eq},
                   {"variables", {"x", "y"}},
                   {"var", "x"},
                   {"dependent", "y"},
                   {"point", point}};
    json expected = {{"dy_dx", mvch::jnum(slope, "implicit.dy_dx")}};
    std::string input = "implicit derivative y' from " + eq + " at " + mvch::point_text(point);
    add_case(kCapImplicit, "mvc.implicit_derivative", params, expected, input,
             "implicit-function residual and AD slope -F_x/F_y evaluation");
}


void build_critical_case(int local) {
    if (local < 140) {
        struct Base { int a, b, c, d; };
        static const Base bases[] = {
            {0, 1, 1, 0}, {1, 2, 3, 4}, {-1, 2, 3, 4},
            {-1, 0, 0, -2}, {-2, 1, 0, -3}, {-1, 1, 0, -3},
            {1, 0, 0, 2}, {2, 1, 0, 3}, {1, 1, 0, 3},
            {-1, 1, -1, -1}, {-2, 1, -2, -2}, {1, 1, -1, 1},
            {2, 1, -2, 2}, {0, 1, -1, 0}, {0, 2, -2, 0}, {0, 1, -3, 0}};
        const Base base = bases[static_cast<size_t>(local % 16)];
        const int group = local / 16; // 0..8
        const int k = (group % 5) - 2;
        const int px = ((group / 5) % 5) - 2;
        const int py = ((group / 25) % 5) - 2;
        const int a = base.a + k * base.c;
        const int b = base.b + k * (base.d - base.a) - k * k * base.c;
        const int c = base.c;
        const int d = base.d - k * base.c;
        std::string f = "(" + std::to_string(a) + ")*(x - (" + std::to_string(px) +
                        ")) + (" + std::to_string(b) + ")*(y - (" + std::to_string(py) + "))";
        std::string g = "(" + std::to_string(c) + ")*(x - (" + std::to_string(px) +
                        ")) + (" + std::to_string(d) + ")*(y - (" + std::to_string(py) + "))";
        json params = {{"f", f}, {"g", g},
                       {"xmin", px - 2.0}, {"xmax", px + 2.0},
                       {"ymin", py - 2.0}, {"ymax", py + 2.0}};
        const std::string label = mvch::classify_jacobian(a, b, c, d);
        json item = {{"point", {px, py}}, {"classification", label}};
        json expected = {{"critical_points", json::array({item})}};
        std::string input = "critical points of x'=" + f + ", y'=" + g + " on [" +
                            std::to_string(px - 2) + "," + std::to_string(px + 2) + "]x[" +
                            std::to_string(py - 2) + "," + std::to_string(py + 2) + "]";
        add_case(kCapCritical, "mvc.critical_points", params, expected, input,
                 "affine equilibrium with independent Jacobian eigen-portrait classification");
    } else {
        const int combo = local - 140;
        const int m = 1 + (combo % 4);
        const int n = 1 + ((combo / 4) % 4);
        const int s = ((combo / 16) % 2 == 0) ? 1 : -1;
        const int t = (combo / 32 == 0) ? 1 : -1;
        std::string f = std::to_string(s) + "*(x^2 - " + std::to_string(m * m) + ")";
        std::string g = std::to_string(t) + "*(y^2 - " + std::to_string(n * n) + ")";
        json params = {{"f", f}, {"g", g},
                       {"xmin", -m - 1.0}, {"xmax", m + 1.0},
                       {"ymin", -n - 1.0}, {"ymax", n + 1.0}};
        json pts = json::array();
        for (int sx : {-1, 1}) {
            for (int sy : {-1, 1}) {
                const int x = sx * m, y = sy * n;
                const std::string label = mvch::classify_jacobian(
                    2.0 * s * x, 0.0, 0.0, 2.0 * t * y);
                pts.push_back({{"point", {x, y}}, {"classification", label}});
            }
        }
        json expected = {{"critical_points", pts}};
        std::string input = "critical points of x'=" + f + ", y'=" + g + " on [" +
                            std::to_string(-m - 1) + "," + std::to_string(m + 1) + "]x[" +
                            std::to_string(-n - 1) + "," + std::to_string(n + 1) + "]";
        add_case(kCapCritical, "mvc.critical_points", params, expected, input,
                 "quadratic equilibria with independent Jacobian eigen-portrait classification");
    }
}


void build_potential_case(int local) {
    const bool hamiltonian = local < 80;
    const int kind = hamiltonian ? local : (local - 80 + 2);
    const double x0 = hamiltonian ? 0.7 : 0.6;
    const double y0 = hamiltonian ? 0.4 : 0.3;
    mvch::SplitMix64 rng(mvch::mvc_block_seed(0x115, local));
    const std::string pot = potential_string(rng, kind, true);
    const std::vector<std::string> vars = {"x", "y"};
    const std::vector<double> point = {x0, y0};
    const mvch::Expr e = mvch::parse_expr(pot, vars);
    const mvch::Jet j = e.jet(point);
    const double gx = j.g[0], gy = j.g[1];
    double f = 0.0, g = 0.0, div = 0.0, curl = 0.0;
    std::string mode;
    if (hamiltonian) {
        mode = "hamiltonian";
        f = gy;
        g = -gx;
        div = j.H[1][0] - j.H[0][1];
        curl = -(j.H[0][0] + j.H[1][1]);
    } else {
        mode = "gradient";
        f = -gx;
        g = -gy;
        div = -(j.H[0][0] + j.H[1][1]);
        curl = -j.H[1][0] + j.H[0][1];
    }
    json expected = {{"potential", mvch::jnum(j.v, "potential.value")},
                     {"gradient", mvch::jvec({gx, gy}, "potential.gradient")},
                     {"vector_field", mvch::jvec({f, g}, "potential.field")},
                     {"divergence", mvch::jnum(div, "potential.divergence")},
                     {"curl", mvch::jnum(curl, "potential.curl")}};
    json params = {{"mode", mode}, {"potential", pot}, {"variables", vars},
                   {"point", point}};
    std::string input = hamiltonian
        ? "Hamiltonian system with H(x,y)=" + pot
        : "gradient system with V(x,y)=" + pot;
    add_case(kCapPotential, "mvc.vector_field", params, expected, input,
             "potential gradient and Hamiltonian/gradient divergence/curl consistency");
}

} // namespace mvc_gen
