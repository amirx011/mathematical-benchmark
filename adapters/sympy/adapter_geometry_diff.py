#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure differential-geometry handlers for the classical geometry corpus."""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403
from adapter_geometry_ext import (
    _cross3,
    _dot,
    _f,
    _norm,
    _poly,
    _sub,
)


def _eval_expr(expr, subs):
    return float(sp.N(expr.subs(subs), 17))


def h_geom_curve_2d_diff(p):
    var = sp.Symbol(str(p.get("var", "t")))
    at = _f(p["at"])
    x = sx(p["x"])
    y = sx(p["y"])
    dx, dy = sp.diff(x, var), sp.diff(y, var)
    ddx, ddy = sp.diff(x, var, 2), sp.diff(y, var, 2)
    subs = {var: sp.Rational(str(p["at"])) if isinstance(p["at"], str) else at}
    vx, vy = _eval_expr(dx, subs), _eval_expr(dy, subs)
    ax, ay = _eval_expr(ddx, subs), _eval_expr(ddy, subs)
    speed = math.hypot(vx, vy)
    tx, ty = vx / speed, vy / speed
    kappa = abs(vx * ay - vy * ax) / (speed ** 3)
    rho = 1.0 / kappa if kappa > 1e-15 else 0.0
    return fields_response({
        "speed": speed, "kappa": kappa, "rho": rho,
        "T": [tx, ty], "N": [-ty, tx]})


def h_geom_frenet_3d(p):
    var = sp.Symbol(str(p.get("var", "t")))
    x, y, z = sx(p["x"]), sx(p["y"]), sx(p["z"])
    subs = {var: sp.Rational(str(p["at"]))}
    vals = []
    for f in (x, y, z):
        vals.append([_eval_expr(sp.diff(f, var, k), subs) for k in (1, 2, 3)])
    r1 = [v[0] for v in vals]
    r2 = [v[1] for v in vals]
    r3 = [v[2] for v in vals]
    n1 = _norm(r1)
    cr = _cross3(r1, r2)
    ncr = _norm(cr)
    T = [q / n1 for q in r1]
    B = [q / ncr for q in cr]
    N = _cross3(B, T)
    return fields_response({
        "T": T, "N": N, "B": B,
        "kappa": ncr / (n1 ** 3),
        "tau": _dot(cr, r3) / _dot(cr, cr)})


def h_geom_arc_reparam(p):
    var = sp.Symbol(str(p.get("var", "t")))
    x, y, z = sx(p["x"]), sx(p["y"]), sx(p["z"])
    speed = sp.sqrt(sp.diff(x, var) ** 2 + sp.diff(y, var) ** 2 +
                    sp.diff(z, var) ** 2)
    anti = sp.integrate(speed, var)
    t0 = sx(str(p["t0"]))
    expr = anti - anti.subs(var, t0)
    return fields_response({}, solution=expr_to_str(expr))


def h_geom_polyline_turning(p):
    pts = _poly(p["points"])
    n = len(pts)
    total = 0.0
    absolute = 0.0
    for i in range(n):
        a, b, c = pts[i], pts[(i + 1) % n], pts[(i + 2) % n]
        u = _sub(b, a)
        v = _sub(c, b)
        un, vn = _norm(u), _norm(v)
        if un < 1e-15 or vn < 1e-15:
            continue
        ux, uy = u[0] / un, u[1] / un
        vx, vy = v[0] / vn, v[1] / vn
        ang = math.atan2(ux * vy - uy * vx, ux * vx + uy * vy)
        total += ang
        absolute += abs(ang)
    total = abs(total)
    return fields_response({
        "total_turn_rad": total,
        "total_turn_deg": math.degrees(total),
        "absolute_turn_deg": math.degrees(absolute)})


def h_geom_surface_curvature(p):
    us, vs = sp.Symbol("u"), sp.Symbol("v")
    if str(p.get("form", "parametric")) == "graph":
        xs, ys = sp.Symbol("x"), sp.Symbol("y")
        f = sx(p["f"])
        xe = sp.Float(0) + us
        ye = sp.Float(0) + vs
        ze = f.subs({xs: us, ys: vs})
    else:
        xe = sx(p["x"])
        ye = sx(p["y"])
        ze = sx(p["z"])
    vec = sp.Matrix([xe, ye, ze])
    xu = vec.diff(us)
    xv = vec.diff(vs)
    xuu = xu.diff(us)
    xuv = xu.diff(vs)
    xvv = xv.diff(vs)
    subs = {us: sx(str(p["u0"])), vs: sx(str(p["v0"]))}

    def ev(m):
        return [float(sp.N(m[i].subs(subs), 17)) for i in range(3)]

    a, b, c = ev(xu), ev(xv), ev(xuu)
    d, e = ev(xuv), ev(xvv)
    cross = _cross3(a, b)
    nrm = _norm(cross)
    nvec = [q / nrm for q in cross]
    E, F, G = _dot(a, a), _dot(a, b), _dot(b, b)
    e1 = _dot(nvec, c)
    f1 = _dot(nvec, d)
    g1 = _dot(nvec, e)
    detI = E * G - F * F
    s11 = (G * e1 - F * f1) / detI
    s12 = (G * f1 - F * g1) / detI
    s21 = (-F * e1 + E * f1) / detI
    s22 = (-F * f1 + E * g1) / detI
    tr = s11 + s22
    detS = s11 * s22 - s12 * s21
    disc = max(0.0, tr * tr - 4.0 * detS)
    k1, k2 = sorted([(tr - math.sqrt(disc)) / 2.0,
                     (tr + math.sqrt(disc)) / 2.0])
    H = 0.5 * (k1 + k2)
    K = (e1 * g1 - f1 * f1) / detI
    if abs(K) < 1e-9:
        typ = "planar" if abs(H) < 1e-9 else "parabolic"
    else:
        typ = "elliptic" if K > 0 else "hyperbolic"
    return fields_response({
        "H": H, "K": K, "principal_1": k1, "principal_2": k2,
        "type": typ, "umbilic": abs(k1 - k2) < 1e-7})


DIFF_GEOMETRY = {
    "geom.curve_2d_diff": h_geom_curve_2d_diff,
    "geom.frenet_3d": h_geom_frenet_3d,
    "geom.arc_reparam": h_geom_arc_reparam,
    "geom.polyline_turning": h_geom_polyline_turning,
    "geom.surface_curvature": h_geom_surface_curvature,
}
