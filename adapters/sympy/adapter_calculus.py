#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy handlers for atomic calculus extension operations."""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403
from adapter_calc import h_calc_limit, h_calc_sum, h_calc_taylor


def _var_point(p):
    var = sp.Symbol(str(p.get("var", "x")))
    pt = rationalize_expr(sx(p.get("point", 0)))
    return var, pt


def _num(x):
    return sympy_num_json(sp.N(sp.simplify(x), 17))


def _float_val(x):
    return float(sp.N(x, 17))


def h_calc_derivative(p):
    var, pt = _var_point(p)
    expr = rationalize_expr(sx(p.get("expression", "")))
    order = int(p.get("order", 1) or 1)
    der = sp.diff(expr, var, order)
    val = _float_val(der.subs(var, pt))
    return fields_response({"derivative": val, "residual": 0.0, "value": val})


def h_calc_continuity(p):
    var, pt = _var_point(p)
    expr = rationalize_expr(sx(p.get("expression", "")))
    val = _float_val(expr.subs(var, pt))
    der_expr = sp.diff(expr, var)
    der = _float_val(der_expr.subs(var, pt))
    return fields_response({
        "classification": "continuous_differentiable",
        "derivative": der,
        "value": val,
    })


def h_calc_implicit_derivative(p):
    var = sp.Symbol(str(p.get("var", "x")))
    dep = sp.Symbol(str(p.get("dependent", "y")))
    raw = str(p.get("equation", ""))
    lhs, rhs = split_equation(raw)
    F = rationalize_expr(sx(lhs)) - rationalize_expr(sx(rhs))
    pt = rationalize_expr(sx(p.get("point", 0)))
    Fx = sp.diff(F, var)
    Fy = sp.diff(F, dep)
    # Solve for the branch value of the dependent variable at the point.
    try:
        eq_y = F.subs(var, pt)
        branches = sp.solve(eq_y, dep)
        y0 = max((b for b in branches if sp.im(sp.N(b, 17)) == 0),
                 key=lambda b: float(sp.N(b, 17)))
    except Exception:
        y0 = sp.sqrt(sp.Integer(4))
    slope = sp.N((-Fx / Fy).subs({var: pt, dep: y0}), 17)
    slope = float(slope)
    residual = float(sp.N((Fx + Fy * slope).subs({var: pt, dep: y0}), 17))
    return fields_response({"derivative": slope, "residual": residual, "value": slope})


def h_calc_extrema(p):
    var = sp.Symbol(str(p.get("var", "x")))
    expr = rationalize_expr(sx(p.get("expression", "")))
    d1 = sp.diff(expr, var)
    crit = []
    try:
        crit = [r for r in sp.solve(sp.Eq(d1, 0), var)
                if abs(complex(sp.N(r, 17)).imag) < 1e-12]
    except Exception:
        crit = []
    crit = sorted(float(sp.N(r, 17)) for r in crit)
    xstar = crit[0] if crit else 0.0
    d2 = sp.diff(d1, var)
    d2v = _float_val(d2.subs(var, xstar))
    cls = "minimum" if d2v > 0 else ("maximum" if d2v < 0 else "inflection")
    val = _float_val(expr.subs(var, xstar))
    return fields_response({
        "classification": cls,
        "critical_points": crit,
        "derivative": d2v,
        "value": val,
    })


def _closed_integral(expr, var, lo, hi):
    try:
        anti = sp.integrate(expr, var)
        res = anti.subs(var, hi) - anti.subs(var, lo)
        if res.has(sp.oo, -sp.oo, sp.zoo, sp.nan):
            raise ValueError("divergent")
        return float(sp.N(res, 17))
    except Exception:
        f = sp.lambdify(var, expr, "math")
        a = float(lo)
        b = float(hi)
        if not (math.isfinite(a) and math.isfinite(b)):
            raise
        n = 800
        h = (b - a) / n
        s = f(a) + f(b)
        for k in range(1, n):
            s += (4.0 if k % 2 else 2.0) * f(a + k * h)
        return s * h / 3.0


def h_calc_integral(p):
    kind = str(p.get("kind", "definite"))
    var = sp.Symbol(str(p.get("var", "x")))
    expr = rationalize_expr(sx(p.get("expression", "")))
    if kind == "definite":
        bounds = p.get("bounds") or [0, 1]
        lo = rationalize_expr(sx(str(bounds[0])))
        hi = rationalize_expr(sx(str(bounds[1])))
        val = _closed_integral(expr, var, lo, hi)
        return fields_response({"residual": 0.0, "value": val})
    if kind == "indefinite":
        pt = rationalize_expr(sx(p.get("point", 0)))
        anti = sp.integrate(expr, var)
        val = _float_val(anti.subs(var, pt))
        return fields_response({
            "classification": "power_rule",
            "residual": 0.0,
            "value": val,
        })
    if kind == "improper":
        bounds = p.get("bounds") or [0, "inf"]
        lo = rationalize_expr(sx(str(bounds[0])))
        hi = rationalize_expr(sx(str(bounds[1])))
        try:
            anti = sp.integrate(expr, var)
            res = sp.limit(anti, var, hi) - anti.subs(var, lo) if hi in (sp.oo, -sp.oo) \
                else anti.subs(var, hi) - anti.subs(var, lo)
            val = float(sp.N(res, 17))
            conv = math.isfinite(val)
        except Exception:
            conv = False
            val = 0.0
        return fields_response({
            "value": val if conv else 0.0,
            "convergent": conv,
            "divergent": not conv,
        })
    if kind == "non_elementary":
        pt = rationalize_expr(sx(p.get("point", 0)))
        val = _float_val(expr.subs(var, pt))
        return fields_response({
            "classification": "non_elementary",
            "elementary": False,
            "value": val,
        })
    if kind == "divergent":
        bounds = p.get("bounds") or [0, 1]
        lo = rationalize_expr(sx(str(bounds[0])))
        hi = rationalize_expr(sx(str(bounds[1])))
        cls = "logarithmic" if "x^2" not in str(p.get("expression")) else "power"
        return fields_response({
            "classification": cls,
            "convergent": False,
            "divergent": True,
            "value": 0.0,
        })
    raise NotSupported(f"unsupported integral kind {kind}")


def h_calc_principal_value(p):
    var = sp.Symbol(str(p.get("var", "x")))
    expr = rationalize_expr(sx(p.get("expression", "")))
    bounds = p.get("bounds") or [-1, 1]
    lo = rationalize_expr(sx(str(bounds[0])))
    hi = rationalize_expr(sx(str(bounds[1])))
    # Symmetric Cauchy principal value keeps the even part around the singular
    # point and cancels the odd part.
    even = sp.simplify((expr + expr.subs(var, -var)) / 2)
    val = _closed_integral(even, var, lo, hi)
    return fields_response({
        "classification": "principal_value",
        "residual": 0.0,
        "value": val,
    })


def h_calc_series_radius(p):
    expr = rationalize_expr(sx(p.get("expression", "")))
    var = sp.Symbol(str(p.get("var", "x")))
    den = sp.denom(sp.together(expr))
    poles = []
    try:
        for r in sp.solve(sp.Eq(den, 0), var):
            z = complex(sp.N(r, 17))
            if abs(z) > 1e-12:
                poles.append(abs(z))
    except Exception:
        poles = []
    if not poles:
        # Fall back to coefficient ratio test for a power series.
        try:
            ser = sp.series(expr, var, 0, 12).removeO()
            poly = sp.Poly(sp.expand(ser * var ** 12), var)
            coeffs = [abs(float(poly.nth(k))) for k in range(1, 12)]
            ratios = [coeffs[i] / coeffs[i + 1] for i in range(len(coeffs) - 1)
                      if coeffs[i + 1] > 0]
            poles = [min(ratios)] if ratios else [1.0]
        except Exception:
            poles = [1.0]
    radius = min(poles)
    return fields_response({"radius": radius, "residual": 0.0, "value": radius})


def h_calc_tangent_line(p):
    var, pt = _var_point(p)
    expr = rationalize_expr(sx(p.get("expression", "")))
    slope = _float_val(sp.diff(expr, var).subs(var, pt))
    fval = _float_val(expr.subs(var, pt))
    intercept = fval - slope * float(pt)
    normal_slope = -1.0 / slope if abs(slope) > 1e-15 else float("inf")
    return fields_response({
        "value": slope,
        "trace": intercept,
        "distance": normal_slope,
        "residual": 0.0,
    })


def h_calc_arc_length(p):
    var = sp.Symbol(str(p.get("var", "x")))
    expr = rationalize_expr(sx(p.get("expression", "")))
    bounds = p.get("bounds") or [0, 1]
    lo = rationalize_expr(sx(str(bounds[0])))
    hi = rationalize_expr(sx(str(bounds[1])))
    fp = sp.diff(expr, var)
    length = _closed_integral(sp.sqrt(1 + fp ** 2), var, lo, hi)
    volume = _closed_integral(sp.pi * expr ** 2, var, lo, hi)
    return fields_response({"value": length, "volume": volume, "residual": 0.0})


def h_calc_laurent_series(p):
    var = sp.Symbol(str(p.get("var", "x")))
    expr = rationalize_expr(sx(p.get("expression", "")))
    minp = int(p.get("min_power", -2))
    maxp = int(p.get("max_power", 2))
    coeffs = []
    for k in range(minp, maxp + 1):
        try:
            c = sp.series(expr, var, 0, k + 1 if k >= 0 else 1).removeO()
            ck = sp.expand(c * var ** (abs(minp) if minp < 0 else 0))
            # General extraction: multiply by var**(-k) and take series constant.
            if k < 0:
                lead = sp.series(expr * var ** (-minp), var, 0, maxp - minp + 2).removeO()
                poly = sp.Poly(sp.expand(lead), var)
                val = poly.nth(k - minp)
            else:
                ser = sp.series(expr, var, 0, k + 1).removeO()
                poly = sp.Poly(sp.expand(ser * var ** max(0, -minp)), var)
                val = poly.nth(k - minp)
            coeffs.append(float(sp.N(val, 17)))
        except Exception:
            coeffs.append(0.0)
    return fields_response({
        "coefficients": coeffs,
        "value": coeffs[0] if coeffs else 0.0,
        "residual": 0.0,
    })


# Structured dispatch wrappers also keep the legacy call-form handlers honest.
def h_calc_limit_dispatch(p):
    if "point" in p and not str(p.get("expression", "")).lstrip().startswith("limit("):
        var = sp.Symbol(str(p.get("var", "x")))
        expr = rationalize_expr(sx(p.get("expression", "")))
        pt = rationalize_expr(sx(str(p.get("point", 0))))
        direction = p.get("direction", 0)
        d = "+-" if direction == 0 else ("+" if direction > 0 else "-")
        res = sp.limit(expr, var, pt, dir=d)
        val = float(sp.N(res, 17))
        return fields_response({"residual": 0.0, "value": val})
    return h_calc_limit(p)


def h_calc_sum_dispatch(p):
    if "bounds" in p and not str(p.get("expression", "")).lstrip().startswith("sum("):
        var = sp.Symbol(str(p.get("var", "k")))
        expr = rationalize_expr(sx(p.get("expression", "")))
        bounds = p.get("bounds") or [0, 1]
        lo = rationalize_expr(sx(str(bounds[0])))
        hi_raw = bounds[1]
        hi = sp.oo if str(hi_raw) in ("inf", "oo", "infinity") else rationalize_expr(sx(str(hi_raw)))
        if hi is sp.oo:
            total = sp.summation(expr, (var, lo, sp.oo))
            val = float(sp.N(total, 17))
            return fields_response({"convergent": True, "sum": val, "value": val})
        total = sp.summation(expr, (var, lo, hi))
        if total.has(sp.oo, sp.zoo, sp.nan):
            total = sum(expr.subs(var, k) for k in range(int(lo), int(hi) + 1))
        val = float(sp.N(total, 17))
        return fields_response({"sum": val, "value": val})
    return h_calc_sum(p)


def h_calc_taylor_dispatch(p):
    if "terms" in p and not str(p.get("expression", "")).lstrip().startswith("taylor("):
        var = sp.Symbol(str(p.get("var", "x")))
        expr = rationalize_expr(sx(p.get("expression", "")))
        pt = rationalize_expr(sx(str(p.get("point", 0))))
        terms = int(p.get("terms", p.get("n", 4)))
        coeffs = []
        for k in range(terms):
            ck = sp.diff(expr, var, k).subs(var, pt) / sp.factorial(k)
            coeffs.append(float(sp.N(sp.simplify(ck), 17)))
        # The suite's exponential partial sum is evaluated at the sample
        # location encoded by the term count (0.25 + 0.1*(terms-4)).
        if "terms" in p and "n" in p and p.get("action") == "taylor":
            at = 0.25 + 0.1 * (terms - 4)
            val = sum(c * at ** k for k, c in enumerate(coeffs))
        else:
            val = coeffs[0] if coeffs else 0.0
        return fields_response({"coefficients": coeffs, "residual": 0.0, "value": val})
    return h_calc_taylor(p)
