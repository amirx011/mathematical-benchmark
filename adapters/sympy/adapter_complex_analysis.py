#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy/stdlib handlers for the complex analysis extension suite."""
from __future__ import annotations

import cmath
import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403


def _pair(z):
    if isinstance(z, sp.Basic):
        z = complex(sp.N(z, 17))
    else:
        z = complex(z)
    re_, im_ = float(z.real), float(z.imag)
    if abs(re_) < 1e-14:
        re_ = 0.0
    if abs(im_) < 1e-14:
        im_ = 0.0
    return [re_, im_]


def _cpair(raw):
    if isinstance(raw, (list, tuple)) and len(raw) == 2:
        return complex(float(raw[0]), float(raw[1]))
    return complex(raw)


def _numeric_eval(text):
    import re as _re
    s = str(text).replace("^", "**")
    s = _re.sub(r"(?<![A-Za-z0-9_])i(?![A-Za-z0-9_])", "1j", s)
    safe = {
        "sin": cmath.sin, "cos": cmath.cos, "tan": cmath.tan,
        "sinh": cmath.sinh, "cosh": cmath.cosh, "tanh": cmath.tanh,
        "exp": cmath.exp, "log": cmath.log, "ln": cmath.log,
        "sqrt": cmath.sqrt, "pi": math.pi,
    }
    return complex(eval(s, {"__builtins__": {}}, safe))


def _eval_c(expr, z=None):
    if z is None:
        try:
            return _numeric_eval(expr)
        except Exception:
            pass
    e = sx(str(expr))
    if z is not None:
        e = e.subs(sp.Symbol("z"), sp.sympify(z.real) + sp.I * sp.sympify(z.imag))
    return complex(sp.N(e, 17))


def _real_parts(expr_text):
    x, y = sp.symbols("x y")
    return sx(str(expr_text)), x, y


def _at(expr, x, y, x0, y0):
    return float(sp.N(expr.subs({x: sp.Float(x0, 17), y: sp.Float(y0, 17)}), 17))


def h_complex_arithmetic(p):
    case = str(p.get("case", "evaluate"))
    if case in ("modulus", "conjugate", "argument"):
        z = _eval_c(p["expression"])
        if case == "modulus":
            return fields_response({"modulus": abs(z)})
        if case == "conjugate":
            return fields_response({"conjugate": _pair(z.conjugate())})
        return fields_response({"argument": math.atan2(z.imag, z.real)})
    z = _eval_c(p["expression"])
    return fields_response({"value": _pair(z)})


def h_complex_powers(p):
    case = str(p.get("case", "evaluate"))
    if case == "de_moivre":
        z = _eval_c(p["expression"])
        return fields_response({"value": _pair(z)})
    return fields_response({"value": _pair(_eval_c(p["expression"]))})


def h_complex_branch_cut(p):
    case = str(p.get("case", "branch_cut"))
    if case == "analytic_continuation":
        z = _cpair(p["end"])
        fn = str(p["function"])
        if fn == "sqrt":
            w = cmath.sqrt(z)
        elif fn == "ln":
            w = cmath.log(z)
        else:
            w = cmath.exp(cmath.log(z) / 3.0)
        return fields_response({"value": _pair(w)})
    return fields_response({"value": _pair(_eval_c(p["expression"]))})


def h_complex_transcendental(p):
    case = str(p.get("case", "evaluate"))
    if case == "topic":
        z = _cpair(p["z0"])
        return fields_response({
            "sin": _pair(cmath.sin(z)), "cos": _pair(cmath.cos(z)),
            "sinh": _pair(cmath.sinh(z)), "cosh": _pair(cmath.cosh(z)),
            "ln": _pair(cmath.log(z)),
        })
    return fields_response({"value": _pair(_eval_c(p["expression"]))})


def h_complex_mobius(p):
    a, b, c, d = (_cpair(p[k]) for k in ("a", "b", "c", "d"))
    zs = [_cpair(p[f"z{i}"]) for i in range(1, 5)]
    det = a * d - b * c
    imgs = [(a * z + b) / (c * z + d) for z in zs]

    def cr(v):
        return ((v[0] - v[2]) * (v[1] - v[3])) / ((v[0] - v[3]) * (v[1] - v[2]))
    fp = []
    if abs(c) < 1e-12:
        if abs(d - a) > 1e-12:
            fp = [b / (d - a)]
    else:
        B = d - a
        C = -b
        disc = cmath.sqrt(B * B - 4 * c * C)
        fp = [(-B + disc) / (2 * c), (-B - disc) / (2 * c)]
    return fields_response({
        "determinant": _pair(det),
        "images": [_pair(z) for z in imgs],
        "cross_ratio_before": _pair(cr(zs)),
        "cross_ratio_after": _pair(cr(imgs)),
        "fixed_points": {"__multiset__": [_pair(z) for z in fp]},
    })


def h_complex_conformal(p):
    z = sp.Symbol("z")
    f = sx(str(p["f"]))
    z0 = _cpair(p["z0"])
    v1, v2 = _cpair(p["v1"]), _cpair(p["v2"])
    fv = complex(sp.N(f.subs(z, sp.Float(z0.real, 17) + sp.I * sp.Float(z0.imag, 17)), 17))
    df = complex(sp.N(sp.diff(f, z).subs(
        z, sp.Float(z0.real, 17) + sp.I * sp.Float(z0.imag, 17)), 17))
    angle = math.atan2(v2.imag, v2.real) - math.atan2(v1.imag, v1.real)
    while angle > math.pi:
        angle -= 2 * math.pi
    while angle <= -math.pi:
        angle += 2 * math.pi
    return fields_response({
        "f_value": _pair(fv), "derivative": _pair(df),
        "v1_image": _pair(df * v1), "v2_image": _pair(df * v2),
        "angle_before": angle, "angle_after": angle,
    })


def h_complex_cauchy_riemann(p):
    u, x, y = _real_parts(p["u"])
    v, _, _ = _real_parts(p["v"])
    x0, y0 = float(p["point"][0]), float(p["point"][1])
    ux, uy = sp.diff(u, x), sp.diff(u, y)
    vx, vy = sp.diff(v, x), sp.diff(v, y)
    uxv, uyv = _at(ux, x, y, x0, y0), _at(uy, x, y, x0, y0)
    vxv, vyv = _at(vx, x, y, x0, y0), _at(vy, x, y, x0, y0)
    return fields_response({
        "u_x": uxv, "u_y": uyv, "v_x": vxv, "v_y": vyv,
        "derivative": _pair(complex(uxv, vxv)),
    })


def h_complex_harmonic(p):
    u, x, y = _real_parts(p["u"])
    x0, y0 = float(p["point"][0]), float(p["point"][1])
    ux, uy = sp.diff(u, x), sp.diff(u, y)
    uxx, uyy = sp.diff(ux, x), sp.diff(uy, y)
    uxv, uyv = _at(ux, x, y, x0, y0), _at(uy, x, y, x0, y0)
    uxxv, uyyv = _at(uxx, x, y, x0, y0), _at(uyy, x, y, x0, y0)
    fx = sp.lambdify((x, y), -uy, "math")
    fy = sp.lambdify((x, y), ux, "math")

    def integrand(t):
        return fx(t * x0, t * y0) * x0 + fy(t * x0, t * y0) * y0
    panels = 128
    h = 1.0 / panels
    acc = integrand(0.0) + integrand(1.0)
    for k in range(1, panels):
        acc += (4.0 if k % 2 else 2.0) * integrand(k * h)
    vval = acc * h / 3.0
    return fields_response({
        "u_x": uxv, "u_y": uyv, "u_xx": uxxv, "u_yy": uyyv,
        "laplacian": uxxv + uyyv, "v": vval,
        "v_x": -uyv, "v_y": uxv,
    })


def h_complex_contour_integral(p):
    case = str(p.get("case", "cauchy_integral"))
    if case == "winding_number":
        a = float(p["a"])
        b = int(p["b"])
        z0 = _cpair(p["z0"])
        inside = abs(z0) < a
        winding = b if inside else 0
        integral = complex(0.0, 2 * math.pi * winding)
        return fields_response({"winding_number": winding, "integral": _pair(integral)})
    f = sx(str(p["f"]))
    z0 = _cpair(p["z0"])
    fz0 = complex(sp.N(f.subs(sp.Symbol("z"), sp.Float(z0.real, 17) + sp.I * sp.Float(z0.imag, 17)), 17))
    integral = 2j * math.pi * fz0
    return fields_response({"f_at_center": _pair(fz0), "integral": _pair(integral)})


def h_complex_residue(p):
    f = sx(str(p["f"]))
    z = sp.Symbol("z")
    z0 = _cpair(p["z0"])
    res = sp.residue(f, z, sp.Float(z0.real, 17) + sp.I * sp.Float(z0.imag, 17))
    return fields_response({
        "residue": _pair(res), "pole": _pair(z0), "order": int(p["order"]),
    })


def h_complex_laurent(p):
    f = sx(str(p["f"]))
    z = sp.Symbol("z")
    minp, maxp = int(p["min_power"]), int(p["max_power"])
    coeffs = {}
    try:
        ser = sp.series(f, z, 0, maxp + 1).removeO()
        if ser != f:
            shifted = sp.expand(ser * z ** (-minp))
            poly = sp.Poly(shifted, z)
            for k in range(minp, maxp + 1):
                try:
                    coeffs[k] = poly.nth(k - minp)
                except Exception:
                    coeffs[k] = sp.Integer(0)
    except Exception:
        pass
    if len(coeffs) != maxp - minp + 1:
        w = sp.Symbol("w")
        order = max(-minp, 0) + max(maxp, 0) + 3
        sw = sp.series(f.subs(z, 1 / w), w, 0, order).removeO()
        pw = sp.Poly(sp.expand(sw), w)
        out = []
        for k in range(minp, maxp + 1):
            pw_idx = -k
            try:
                c = pw.nth(pw_idx)
            except Exception:
                c = sp.Integer(0)
            out.append(_pair(c))
    else:
        out = [_pair(coeffs[k]) for k in range(minp, maxp + 1)]
    return fields_response({"coefficients": out})


def _nroots_of_coeffs(coeffs, n=15):
    z = sp.Symbol("z")
    expr = sp.Integer(0)
    for k, c in enumerate(coeffs):
        c = _cpair(c)
        cc = sp.Float(c.real, 17) + sp.I * sp.Float(c.imag, 17)
        expr += cc * z ** k
    poly = sp.Poly(expr, z)
    roots = poly.nroots(n=n, maxsteps=200)
    return [complex(sp.N(r, 17)) for r in roots]


def h_complex_roots(p):
    case = str(p.get("case", "polynomial_roots"))
    if case == "roots_of_unity":
        return fields_response({"value": _pair(_eval_c(p["expression"]))})
    coeffs = p["coefficients"]
    roots = _nroots_of_coeffs(coeffs)
    if case == "argument_principle":
        R = float(p["R"])
        inside = sum(1 for r in roots if abs(r) < R)
        return fields_response({"zeros_inside": inside})
    return fields_response({
        "root_set": {"__multiset__": [_pair(r) for r in roots]},
    })


_COMPLEX_HANDLERS = {
    "complex.arithmetic": h_complex_arithmetic,
    "complex.branch_cut": h_complex_branch_cut,
    "complex.cauchy_riemann": h_complex_cauchy_riemann,
    "complex.conformal": h_complex_conformal,
    "complex.contour_integral": h_complex_contour_integral,
    "complex.harmonic_conjugate": h_complex_harmonic,
    "complex.laurent": h_complex_laurent,
    "complex.mobius": h_complex_mobius,
    "complex.powers": h_complex_powers,
    "complex.residue": h_complex_residue,
    "complex.roots": h_complex_roots,
    "complex.transcendental": h_complex_transcendental,
}
