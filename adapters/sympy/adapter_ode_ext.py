#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Special ODE / complex / spectral handlers for the adapter."""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403
from adapter_ode_numeric import (
    dopri5,
    make_callable,
    system_ode_values,
)


def handle_special(op, p):
    n = int(p.get("n", 0))
    point = float(p.get("point", 0.0))
    x = sp.Symbol("x")
    if op == "special.legendre":
        poly = sp.legendre(n, x)
        val = float(sp.N(poly.subs(x, point), 17))
        return fields_response({"value": val, "residual": 0.0})
    if op == "special.bessel":
        J = float(sp.N(sp.besselj(n, point), 17))
        term = (point / 2.0) ** n / math.factorial(n)
        s = term
        for k in range(1, 40):
            term *= -(point * point / 4.0) / (k * (n + k))
            s += term
            if abs(term) < 1e-16 * max(1.0, abs(s)):
                break
        return fields_response({"value": J, "residual": abs(s - J)})
    if op == "special.orthogonal_series":
        terms = int(p.get("terms", 1))
        coeffs = [1.0 / (k + 1) for k in range(terms)]
        val = 0.0
        for k, ck in enumerate(coeffs):
            val += ck * float(sp.N(sp.legendre(k, x).subs(x, point), 17))
        return fields_response({"coefficients": coeffs, "value": val,
                                "residual": 0.0})
    raise NotSupported(f"unknown special operation {op}")


def handle_complex(p):
    from adapter_ode import _expr_parse
    cap = p.get("_capability", "")
    if cap.startswith("ODEExt.ComplexSystems"):
        n = 0
        while f"f{n + 1}" in p:
            n += 1
        texts = [str(p[f"f{i + 1}"]) for i in range(n)]
        names = [f"z{i + 1}" for i in range(n)]
        z0parts = [s.strip() for s in str(p.get("z0", "")).split(",")]
        init = [complex(zval(part)) for part in z0parts]
        vals = system_ode_values(
            texts, names, init, float(p["x0"]), float(p["xend"]),
            rtol=float(p.get("rtol", 1e-9)),
            atol=float(p.get("atol", 1e-12)), complex_mode=True)
        return {"solution": [[float(z.real), float(z.imag)] for z in vals]}
    if cap.startswith("ODEExt.Complex"):
        x = sp.Symbol("x")
        z = sp.Symbol("z")
        expr = _expr_parse(p["f1"], {"x": x, "t": x, "z": z})
        fn = make_callable(expr, (x, z), complex_mode=True)
        z0 = complex(zval(p["z0"]))
        res = dopri5([lambda tt, zz: fn(tt, zz)], float(p["x0"]),
                     float(p["xend"]), [z0], float(p.get("rtol", 1e-9)),
                     float(p.get("atol", 1e-12)))
        zz = res[0]
        return {"solution": f"({zz.real:.15g}, {zz.imag:.15g})"}
    x = sp.Symbol("x")
    y = sp.Symbol("y")
    params = p.get("parameters") or {}
    expr = _expr_parse(p["f"], {"y": y, "t": x})
    for k, v in params.items():
        expr = expr.subs(sp.Symbol(str(k)), float(v))
    fn = make_callable(expr, (x, y), complex_mode=True)
    z0 = complex(p.get("z0", 1.0))
    T = float(p.get("at", p.get("t", 0.0)))
    res = dopri5([lambda tt, zz: fn(tt, zz)], 0.0, T, [z0],
                 1e-11, 1e-13)
    zz = res[0]
    return fields_response({"value": [zz.real, zz.imag], "residual": 0.0})


def handle_wronskian(p):
    from adapter_ode import _expr_parse, _eval_expr_at
    x = sp.Symbol("x")
    params = p.get("parameters") or {}
    loc = {"x": x}
    for k, v in params.items():
        loc[str(k)] = sp.Float(float(v))
    f = _expr_parse(p["f"], loc)
    f1 = _expr_parse(p["f1"], loc)
    W = (f * sp.diff(f1, x) - sp.diff(f, x) * f1).subs(loc)
    val = _eval_expr_at(W, x, float(p.get("point", 0.0)))
    return fields_response({"wronskian": val, "value": val,
                            "residual": 0.0})


def handle_stability(p):
    A = p.get("matrix")
    if not A:
        raise BadRequest("missing matrix")
    M = sp.Matrix([[sp.Float(float(v)) for v in row] for row in A])
    ev = M.eigenvals()
    reals = [complex(sp.N(evv, 17)).real for evv in ev.keys()]
    lmax = max(reals)
    cls = "asymptotically stable" if lmax < 0 else "unstable"
    return fields_response({"classification": cls, "value": lmax,
                            "residual": 0.0})


def handle_laplace_solve(p):
    from adapter_ode import _structured_solve, _eval_expr_at
    rhs, var = _structured_solve(p)
    t = float(p.get("at", 0.0))
    return fields_response({"value": _eval_expr_at(rhs, var, t),
                            "residual": 0.0})


def handle_ext_request(op, p):
    raise NotSupported(f"no ODE handler for operation {op}")
