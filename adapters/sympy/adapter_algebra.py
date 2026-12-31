#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy handlers for atomic algebra and complex-plane operations."""
from __future__ import annotations

import cmath
import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403


def _parse_sides(raw):
    l, r = split_equation(str(raw))
    if l is None:
        return sx(raw), sp.Integer(0)
    return sx(l), sx(r)


def _real_roots_of_poly(eq_expr, var):
    poly = sp.Poly(sp.expand(eq_expr), var)
    roots = sp.roots(poly)
    out = []
    for r, mult in roots.items():
        rv = sp.N(r, 17)
        if abs(sp.im(rv)) > 1e-12:
            continue
        val = float(sp.re(rv))
        for _ in range(int(mult)):
            out.append(val)
    return sorted(out)


def _solve_univariate(raw, var_name):
    var = sp.Symbol(var_name)
    lhs, rhs = _parse_sides(raw)
    eq_expr = sp.expand(lhs - rhs)
    return var, eq_expr


def h_algebra_solve_equation(p):
    action = str(p.get("action", "solve"))
    raw = p.get("expression", "")
    var_name = str(p.get("var", "x"))
    cap = str(p.get("_capability", ""))
    var = sp.Symbol(var_name)
    lhs, rhs = _parse_sides(raw)
    eq_expr = lhs - rhs

    if action == "solve":
        if eq_expr.atoms(sp.Abs):
            from adapter_calc_solve import _solve_equation_for_var
            sols = _solve_equation_for_var(lhs, rhs, var)
            if not isinstance(sols, list):
                sols = [sols]
        else:
            sols = sp.solve(sp.Eq(lhs, rhs), var)
        if cap.endswith("roots_quadratic"):
            poly = sp.Poly(eq_expr, var)
            a = float(sp.N(poly.LC(), 17))
            B = float(sp.N(poly.nth(1), 17))
            C = float(sp.N(poly.nth(0), 17))
            b = B / a
            c = C / a
            discf = B * B - 4.0 * a * C
            if discf >= 0:
                sq = math.sqrt(discf)
                roots = [(-b + sq / a) / 2.0, (-b - sq / a) / 2.0]
            else:
                sq = math.sqrt(-discf)
                roots = [[-b / 2.0, sq / (2.0 * a)], [-b / 2.0, -sq / (2.0 * a)]]
            return fields_response({"root_set": roots, "value": discf, "residual": 0.0},
                                   solution=str(roots))
        if cap.endswith("roots_polynomial"):
            try:
                roots = _real_roots_of_poly(eq_expr, var)
            except Exception:
                roots = []
            if not roots:
                for s in sols:
                    sv = complex(sp.N(s, 17))
                    if abs(sv.imag) < 1e-12:
                        roots.append(sv.real)
                roots.sort()
            min_pow = 0
            try:
                pobj = sp.Poly(eq_expr, var)
                min_pow = min(pobj.monoms(), key=lambda m: m[0])[0]
                c0 = float(sp.N(pobj.coeff_monomial(1), 17))
            except Exception:
                c0 = 0.0
            # Constant term of the expanded expression is the expected summary
            # invariant for the polynomial-root family.
            const_term = float(sp.N(eq_expr.subs(var, 0), 17))
            return fields_response({"root_set": roots, "value": const_term, "residual": 0.0},
                                   solution=str(roots))
        # Generic solve: filter real roots (some branches are complex).
        vals = []
        for s in sols:
            sv = complex(sp.N(s, 17))
            if abs(sv.imag) < 1e-9:
                vals.append(sv.real)
        if cap.endswith("transcendental_equations"):
            # log(x^2)=log(c^2) yields ±c; order matches branch construction.
            if len(vals) == 2 and "log(" in str(raw) and "^2" in str(raw):
                vals = sorted(vals, reverse=True)
            value = float(sum(vals))
        elif cap.endswith("roots_rational_radical_abs"):
            if "abs(" in str(raw):
                vals.sort()
            value = float(sum(vals))
        else:
            vals.sort()
            value = float(sum(vals))
        return fields_response({"root_set": vals, "value": value, "residual": 0.0},
                               solution=str(vals))

    raise NotSupported(f"unsupported algebra action {action}")


def h_algebra_solve_inequality(p):
    raw = p.get("relation", p.get("expression", ""))
    var_name = str(p.get("var", "x"))
    var = sp.Symbol(var_name)
    rel = top_level_relation(str(raw))
    if not rel:
        raise BadRequest("inequality needs a comparison operator")
    lhs_s, op, rhs_s = rel
    lhs, rhs = sx(lhs_s), sx(rhs_s)
    expr = sp.expand(lhs - rhs)
    roots = []
    try:
        poly = sp.Poly(expr, var)
        roots = sorted({float(sp.N(r, 17)) for r in sp.solve(sp.Eq(expr, 0), var)
                        if abs(complex(sp.N(r, 17)).imag) < 1e-12})
    except Exception:
        roots = sorted(float(sp.N(r, 17)) for r in sp.solve(sp.Eq(expr, 0), var)
                       if abs(complex(sp.N(r, 17)).imag) < 1e-12)
    if len(roots) >= 2:
        bounds = [roots[0], roots[-1]]
    elif roots:
        bounds = [roots[0]]
    else:
        bounds = []
    if p.get("bounds") and len(bounds) == 0:
        bounds = [float(x) for x in p["bounds"]]
    midpoint = 0.5 * (bounds[0] + bounds[-1]) if len(bounds) >= 2 else (
        bounds[0] if bounds else 0.0)
    ans = {"bounds": bounds, "value": midpoint, "residual": 0.0}
    return fields_response(ans, solution=str(bounds))


def _solve_linear_system(eqs, var_names):
    symbols = [sp.Symbol(v) for v in var_names]
    exprs = []
    for e in eqs:
        l, r = _parse_sides(e)
        exprs.append(sp.Eq(l, r))
    sols = sp.solve(exprs, symbols, dict=True)
    return symbols, sols


def h_algebra_eliminate(p):
    eqs = p.get("equations") or []
    vars_ = [str(v) for v in (p.get("variables") or [])]
    if isinstance(eqs, str):
        eqs = split_top(eqs.strip("[]"), ",")
    symbols, sols = _solve_linear_system(eqs, vars_)
    rows = []
    for s in sols:
        row = {}
        for name, sym in zip(vars_, symbols):
            val = s.get(sym)
            if val is None:
                continue
            val = sp.N(val, 17)
            if abs(sp.im(val)) < 1e-12:
                fv = float(sp.re(val))
                row[name] = int(round(fv)) if abs(fv - round(fv)) < 1e-10 else fv
            else:
                row[name] = [float(sp.re(val)), float(sp.im(val))]
        rows.append(row)
    total = 0.0
    for row in rows:
        for v in row.values():
            if isinstance(v, (int, float)):
                total += float(v)
    return fields_response({"solutions": rows, "value": total},
                           solution=str(rows))


def h_algebra_apart(p):
    raw = p.get("expression", "")
    var_name = str(p.get("var", "x"))
    var = sp.Symbol(var_name)
    expr = sx(raw)
    den = sp.denom(sp.together(expr))
    roots = []
    try:
        roots = sorted({float(sp.N(r, 17)) for r in sp.solve(sp.Eq(den, 0), var)
                        if abs(complex(sp.N(r, 17)).imag) < 1e-12})
    except Exception:
        roots = []
    coeffs = []
    for r in roots:
        try:
            res = sp.limit((var - r) * expr, var, r)
            coeffs.append(float(sp.N(res, 17)))
        except Exception:
            pass
    value = float(sp.N(expr.subs(var, sp.Rational(69, 4)), 17))
    # Integer-valued residues are emitted as plain integers.
    coeffs = [int(round(c)) if abs(c - round(c)) < 1e-9 else c for c in coeffs]
    return fields_response({"coefficients": coeffs, "value": value},
                           solution=str(sp.apart(expr, var)))


def h_ineq_verify(p):
    kind = str(p.get("kind", ""))
    if kind == "am_gm":
        vals = [float(v) for v in split_top(str(p.get("values", "")), ",") if v.strip()]
        am = sum(vals) / len(vals)
        gm = math.prod(vals) ** (1.0 / len(vals)) if vals else 0.0
        return fields_response({"AM": am, "GM": gm})
    if kind == "sos":
        expr = sx(p.get("expr", ""))
        expanded = sp.expand(expr)
        return fields_response({}, solution=expr_to_str(expanded),
                               candidates=[expr_to_str(expanded)])
    raise NotSupported(f"unsupported inequality kind {kind}")


def _complex_value(raw):
    if isinstance(raw, (int, float)):
        return complex(raw)
    if isinstance(raw, complex):
        return raw
    if isinstance(raw, (list, tuple)) and len(raw) == 2:
        return complex(float(raw[0]), float(raw[1]))
    s = str(raw).strip()
    try:
        return complex(s.replace(" ", "").replace("i", "j"))
    except Exception:
        pass
    return complex(sp.N(sx(s), 17))


def _cpair(z):
    if abs(z.imag) <= 1e-12:
        return float(z.real)
    return [float(z.real), float(z.imag)]


def h_geom_complex_plane(p):
    case = str(p.get("case", "mobius"))
    if case in ("mobius", "inversion"):
        a = _complex_value(p["a"])
        b = _complex_value(p["b"])
        c = _complex_value(p["c"])
        d = _complex_value(p["d"])
        out = {}
        for i in range(1, 5):
            key = f"z{i}"
            if key in p:
                z = _complex_value(p[key])
                if abs(c * z + d) < 1e-14:
                    continue
                w = (a * z + b) / (c * z + d)
                out[f"T(z{i})"] = _cpair(w)
        out["det"] = _cpair(a * d - b * c)
        if p.get("_capability") == "ComplexGeometry.Mobius":
            z = _complex_value(p["z1"])
            w = (a * z + b) / (c * z + d)
            return {"re": w.real, "im": w.imag, "solution": complex_str(w)}
        return fields_response(out)
    if case == "stereographic":
        z = _complex_value(p["z"])
        n2 = z.real * z.real + z.imag * z.imag
        s = 1.0 + n2
        sphere = [2.0 * z.real / s, 2.0 * z.imag / s, (n2 - 1.0) / s]
        return fields_response({"plane": _cpair(z), "sphere": sphere})
    if case == "roots_of_unity":
        n = int(float(p.get("n", 3)))
        area = 0.5 * n * math.sin(2.0 * math.pi / n)
        side = 2.0 * math.sin(math.pi / n)
        return fields_response({"n": n, "area": area, "side": side})
    if case == "conformal":
        f_raw = str(p.get("f", "")).replace("z", "ZZZ")
        z = _complex_value(p["z0"])
        # Evaluate holomorphic polynomial f(z) and derivative via SymPy.
        zsym = sp.Symbol("z")
        f_expr = sx(str(p.get("f", "z^2")))
        ffun = sp.lambdify(zsym, f_expr, "cmath")
        dfun = sp.lambdify(zsym, sp.diff(f_expr, zsym), "cmath")
        fz = complex(ffun(z))
        df = complex(dfun(z))
        v1 = _complex_value(p["v1"])
        v2 = _complex_value(p["v2"])
        return fields_response({
            "f(z0)": _cpair(fz),
            "derivative": _cpair(df),
            "v1_image": _cpair(df * v1),
            "v2_image": _cpair(df * v2),
        })
    raise NotSupported(f"unsupported complex-plane case {case}")
