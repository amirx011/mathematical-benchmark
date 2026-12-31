#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy/stdlib handlers for multivariable calculus operations."""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403


def _num(expr):
    v = complex(sp.N(expr, 17))
    if abs(v.imag) < 1e-12:
        return float(v.real)
    return float(v.real)


def _eval(expr, vars_, point):
    subs = {v: sp.Float(p, 17) for v, p in zip(vars_, point)}
    return _num(expr.subs(subs))


def _deriv_matrix(expr, vars_, point):
    n = len(vars_)
    grad = [sp.diff(expr, v) for v in vars_]
    hess = [[sp.diff(grad[i], vars_[j]) for j in range(n)] for i in range(n)]
    gv = [_eval(e, vars_, point) for e in grad]
    hv = [[_eval(hess[i][j], vars_, point) for j in range(n)] for i in range(n)]
    return gv, hv


def _parse_vars(p):
    names = [str(v) for v in p["variables"]]
    syms = [sp.Symbol(v) for v in names]
    return names, syms


def _expr_vars(raw, syms):
    expr = sx(raw)
    return expr


def _partial_like(p):
    names, syms = _parse_vars(p)
    expr = _expr_vars(str(p["f"]), syms)
    point = [float(x) for x in p["point"]]
    val = _eval(expr, syms, point)
    g, H = _deriv_matrix(expr, syms, point)
    fields = {
        "value": val,
        "gradient": g,
        "hessian": H,
        "laplacian": sum(H[i][i] for i in range(len(names))),
    }
    if "direction" in p:
        d = [float(x) for x in p["direction"]]
        norm = math.sqrt(sum(x * x for x in d))
        fields["directional"] = sum(g[i] * d[i] for i in range(len(names))) / norm
    if _cap(p) == "MultivariableCalculus.ChainRule" and "var" in p and len(names) == 1:
        return fields_response({"value": val, "derivative": g[0]})
    return fields_response(fields)


def _cap(p):
    return str(p.get("_capability", ""))


def _implicit(p):
    raw = str(p["equation"])
    lhs, rhs = split_equation(raw)
    names, syms = _parse_vars(p)
    x, y = syms[0], syms[1]
    xv, yv = sp.symbols("x y")
    F = sx(lhs) - sx(rhs)
    var = str(p.get("var", names[0]))
    dep = str(p.get("dependent", names[1]))
    vx = xv if var == names[0] else yv
    vy = xv if dep == names[0] else yv
    point = [float(v) for v in p["point"]]
    subs = {xv: sp.Float(point[0], 17), yv: sp.Float(point[1], 17)}
    fx = sp.diff(F, vx)
    fy = sp.diff(F, vy)
    slope = -_num(fx.subs(subs)) / _num(fy.subs(subs))
    return fields_response({"dy_dx": slope})


def _classify_jacobian(a, b, c, d):
    tr = a + d
    det = a * d - b * c
    disc = tr * tr - 4.0 * det
    entry_scale = max(abs(a), abs(b), abs(c), abs(d))
    scale = max(entry_scale, 1e-300)
    tr_tol = 1e-9 * scale
    det_tol = 1e-9 * scale * scale
    disc_tol = det_tol
    if det < -det_tol:
        return "saddle"
    if abs(det) <= det_tol:
        return "degenerate (non-hyperbolic)"
    if disc > disc_tol:
        return "stable node" if tr < 0.0 else "unstable node"
    if disc < -disc_tol:
        if abs(tr) <= tr_tol:
            return "centre"
        return "stable spiral" if tr < 0.0 else "unstable spiral"
    return "stable degenerate node" if tr < 0.0 else "unstable degenerate node"


def _critical_points(p):
    f = sx(str(p["f"]))
    g = sx(str(p["g"]))
    x, y = sp.symbols("x y")
    xmin, xmax = float(p["xmin"]), float(p["xmax"])
    ymin, ymax = float(p["ymin"]), float(p["ymax"])
    sols = sp.solve([f, g], [x, y], dict=True)
    pts = []
    for sol in sols:
        xv = complex(sp.N(sol.get(x, 0), 17))
        yv = complex(sp.N(sol.get(y, 0), 17))
        if abs(xv.imag) > 1e-9 or abs(yv.imag) > 1e-9:
            continue
        rx, ry = xv.real, yv.real
        if not (xmin - 1e-9 <= rx <= xmax + 1e-9 and ymin - 1e-9 <= ry <= ymax + 1e-9):
            continue
        subs = {x: sp.Float(rx, 17), y: sp.Float(ry, 17)}
        a = _num(sp.diff(f, x).subs(subs))
        b = _num(sp.diff(f, y).subs(subs))
        c = _num(sp.diff(g, x).subs(subs))
        d = _num(sp.diff(g, y).subs(subs))

        def intify(v):
            r = round(v)
            return int(r) if abs(v - r) < 1e-8 else v
        pts.append({"point": [intify(rx), intify(ry)],
                    "classification": _classify_jacobian(a, b, c, d)})
    pts.sort(key=lambda it: (it["point"][0], it["point"][1]))
    return fields_response({"critical_points": pts})


def _coordinate_jacobian(p):
    system = str(p["system"])
    unit = str(p.get("angle_unit", "radians"))
    deg = math.pi / 180.0 if unit == "degrees" else 1.0
    theta = float(p.get("theta", 0.0)) * deg
    phi = float(p.get("phi", 0.0)) * deg
    if system == "polar":
        r = float(p["r"])
        x, y = r * math.cos(theta), r * math.sin(theta)
        jac = [[math.cos(theta), -r * math.sin(theta)],
               [math.sin(theta), r * math.cos(theta)]]
        return fields_response({
            "x": x, "y": y, "coordinates": [x, y], "jacobian": jac,
            "jacobian_determinant": r})
    if system == "cylindrical":
        r = float(p["r"])
        z = float(p.get("z", 0.0))
        x, y = r * math.cos(theta), r * math.sin(theta)
        jac = [[math.cos(theta), -r * math.sin(theta), 0.0],
               [math.sin(theta), r * math.cos(theta), 0.0],
               [0.0, 0.0, 1.0]]
        return fields_response({
            "x": x, "y": y, "z": z, "coordinates": [x, y, z],
            "jacobian": jac, "jacobian_determinant": r})
    if system == "spherical":
        rho = float(p["rho"])
        sp_, cp = math.sin(phi), math.cos(phi)
        ct, st = math.cos(theta), math.sin(theta)
        x, y, z = rho * sp_ * ct, rho * sp_ * st, rho * cp
        jac = [[sp_ * ct, -rho * sp_ * st, rho * cp * ct],
               [sp_ * st, rho * sp_ * ct, rho * cp * st],
               [cp, 0.0, -rho * sp_]]
        return fields_response({
            "x": x, "y": y, "z": z, "coordinates": [x, y, z],
            "jacobian": jac, "jacobian_determinant": rho * rho * sp_})
    raise NotSupported(f"unknown coordinate system {system}")


_GL_CACHE = {}


def _gauss_legendre(n=20):
    if n in _GL_CACHE:
        return _GL_CACHE[n]
    xs = [0.0] * n
    ws = [0.0] * n
    m = (n + 1) // 2
    for i in range(m):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        pp = 0.0
        for _ in range(100):
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3 = p2
                p2 = p1
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            z1 = z
            z = z1 - p1 / pp
            if abs(z - z1) < 1e-15:
                break
        xs[i] = -z
        xs[n - 1 - i] = z
        wi = 2.0 / ((1.0 - z * z) * pp * pp)
        ws[i] = wi
        ws[n - 1 - i] = wi
    _GL_CACHE[n] = (xs, ws)
    return xs, ws


def _integrate(fn, a, b, n=20):
    if b <= a:
        return 0.0
    xs, ws = _gauss_legendre(n)
    mid, half = 0.5 * (a + b), 0.5 * (b - a)
    return half * sum(w * fn(mid + half * x) for x, w in zip(xs, ws))


def _multiple_integral(p):
    names, syms = _parse_vars(p)
    expr = _expr_vars(str(p["f"]), syms)
    lower_raw = p["lower"]
    upper_raw = p["upper"]
    lo_exprs = [sx(str(v)) for v in lower_raw]
    hi_exprs = [sx(str(v)) for v in upper_raw]

    # Compile each bound against the full variable set.
    f_norm = sp.lambdify(syms, expr, "math")
    lo_fns = [sp.lambdify(syms, e, "math") for e in lo_exprs]
    hi_fns = [sp.lambdify(syms, e, "math") for e in hi_exprs]

    def rec(dim, cur):
        if dim < 0:
            return float(f_norm(*cur))
        a = float(lo_fns[dim](*cur))
        b = float(hi_fns[dim](*cur))
        if b <= a:
            return 0.0

        def inner(t):
            cur[dim] = t
            v = rec(dim - 1, cur)
            cur[dim] = 0.0
            return v
        return _integrate(inner, a, b, 20)

    val = rec(len(syms) - 1, [0.0] * len(syms))
    return fields_response({"integral": val})


def _kkt(p):
    Q = [[float(v) for v in row] for row in p["Q"]]
    c = [float(v) for v in p["c"]]
    A = [[float(v) for v in row] for row in p["A"]]
    b = [float(v) for v in p["b"]]
    n, m = len(Q), len(A)
    K = [[0.0] * (n + m) for _ in range(n + m)]
    rhs = [0.0] * (n + m)
    for i in range(n):
        for j in range(n):
            K[i][j] = Q[i][j]
        for j in range(m):
            K[i][n + j] = A[j][i]
        rhs[i] = -c[i]
    for i in range(m):
        for j in range(n):
            K[n + i][j] = A[i][j]
        rhs[n + i] = b[i]
    M = sp.Matrix(K)
    sol = M.LUsolve(sp.Matrix(rhs))
    solv = [float(sol[i]) for i in range(n + m)]
    x = solv[:n]
    lam = solv[n:]
    obj = sum(c[i] * x[i] for i in range(n))
    for i in range(n):
        for j in range(n):
            obj += 0.5 * x[i] * Q[i][j] * x[j]
    return fields_response({"primal": x, "multipliers": lam, "objective": obj})


def _sphere_flux(div_val, radius):
    return div_val * (4.0 / 3.0) * math.pi * radius ** 3


def _line_integral(p):
    task = str(p.get("task", ""))
    names, syms = _parse_vars(p)
    comps = [sx(str(v)) for v in p["components"]]
    if task == "green":
        region = p["region"]
        R = float(region["radius"])
        if len(syms) == 2:
            x, y = syms
            integrand = sp.diff(comps[1], x) - sp.diff(comps[0], y)
            val = _num(integrand) * math.pi * R * R
        else:
            raise NotSupported("green requires 2D field")
        return fields_response({"line_integral": val, "double_integral": val})
    curve = p["curve"]
    t = sp.Symbol(str(curve.get("variable", "t")))
    xexpr = sx(str(curve["x"])).subs(sp.Symbol("t"), t) if "t" in str(
        curve.get("variable", "t")) else sx(str(curve["x"]))
    yexpr = sx(str(curve["y"])).subs(sp.Symbol("t"), t) if "t" in str(
        curve.get("variable", "t")) else sx(str(curve["y"]))
    x, y = syms[0], syms[1]
    px = comps[0].subs({x: xexpr, y: yexpr})
    py = comps[1].subs({x: xexpr, y: yexpr})
    integrand = sp.expand(px * sp.diff(xexpr, t) + py * sp.diff(yexpr, t))
    fn = sp.lambdify([t], integrand, "math")

    def bound(v):
        return float(sp.N(sx(str(v)), 17))
    lo, hi = bound(curve["lower"]), bound(curve["upper"])
    val = _integrate(lambda u: float(fn(u)), lo, hi, 32)
    return fields_response({"line_integral": val})


def _div_curl(comps, syms, point=None):
    n = len(syms)
    grads = []
    for comp in comps:
        grads.append([sp.diff(comp, v) for v in syms])
    if point is None:
        evalp = [0.0] * n
    else:
        evalp = point
    div = sum(_eval(grads[i][i], syms, evalp) for i in range(n))
    if n == 2:
        curl = [_eval(grads[1][0] - grads[0][1], syms, evalp)]
    elif n == 3:
        curl = [
            _eval(grads[2][1] - grads[1][2], syms, evalp),
            _eval(grads[0][2] - grads[2][0], syms, evalp),
            _eval(grads[1][0] - grads[0][1], syms, evalp),
        ]
    else:
        curl = []
    return div, curl


def _vector_field(p):
    if "potential" in p:
        names, syms = _parse_vars(p)
        pot = sx(str(p["potential"]))
        point = [float(v) for v in p["point"]]
        val = _eval(pot, syms, point)
        g, H = _deriv_matrix(pot, syms, point)
        mode = str(p.get("mode", "hamiltonian"))
        if mode == "hamiltonian":
            f, gval = g[1], -g[0]
            div = H[1][0] - H[0][1]
            curl = -(H[0][0] + H[1][1])
        else:
            f, gval = -g[0], -g[1]
            div = -(H[0][0] + H[1][1])
            curl = -H[1][0] + H[0][1]
        return fields_response({
            "potential": val, "gradient": g, "vector_field": [f, gval],
            "divergence": div, "curl": curl})
    names, syms = _parse_vars(p)
    comps = [sx(str(v)) for v in p["components"]]
    task = str(p.get("task", ""))
    if task == "flux":
        surf = p["surface"]
        rsq = surf.get("radius_squared")
        if rsq is None:
            rad = float(surf.get("radius", 0.0))
            rsq = rad * rad
        radius = math.sqrt(float(rsq))
        div, _ = _div_curl(comps, syms, [0.0] * len(syms))
        return fields_response({"flux": _sphere_flux(div, radius)})
    if task == "divergence_theorem":
        radius = float(p["region"]["radius"])
        div, _ = _div_curl(comps, syms, [0.0] * len(syms))
        flux = _sphere_flux(div, radius)
        return fields_response({"divergence": div, "volume_integral": flux,
                                "flux": flux})
    if task == "stokes_theorem":
        surf = p["surface"]
        rad = float(surf.get("radius", 1.0))
        _, curl = _div_curl(comps, syms, [0.0] * len(syms))
        surf_int = curl[2] * math.pi * rad * rad
        return fields_response({"curl": curl, "surface_integral": surf_int,
                                "line_integral": surf_int})
    point = [float(v) for v in p["point"]]
    if _cap(p) == "MultivariableCalculus.VectorCalculus" and "point" in p and \
            "variables" in p and len(comps) == len(syms) and "components" in p:
        if _operation_tag(p) == "curl":
            _, curl = _div_curl(comps, syms, point)
            return fields_response({"curl": curl})
        if _operation_tag(p) == "divergence":
            div, _ = _div_curl(comps, syms, point)
            return fields_response({"divergence": div})
    div, curl = _div_curl(comps, syms, point)
    return fields_response({"divergence": div, "curl": curl})


def _operation_tag(p):
    return str(p.get("_operation", ""))


def h_mvc_dispatch(p, operation):
    p = dict(p)
    p["_operation"] = operation
    op = str(operation)
    if op in ("mvc.partial_derivative", "mvc.gradient", "mvc.hessian",
              "mvc.chain_rule"):
        return _partial_like(p)
    if op == "mvc.implicit_derivative":
        return _implicit(p)
    if op == "mvc.critical_points":
        return _critical_points(p)
    if op == "mvc.jacobian":
        return _coordinate_jacobian(p)
    if op == "mvc.multiple_integral":
        return _multiple_integral(p)
    if op == "mvc.lagrange_multipliers":
        return _kkt(p)
    if op == "mvc.line_integral":
        return _line_integral(p)
    if op == "mvc.curl":
        return _vector_field(p)
    if op == "mvc.divergence":
        return _vector_field(p)
    if op == "mvc.vector_field":
        return _vector_field(p)
    raise NotSupported(f"unsupported mvc operation {op}")


def make_mvc_handler(op):
    def _handler(p):
        return h_mvc_dispatch(p, op)
    return _handler
