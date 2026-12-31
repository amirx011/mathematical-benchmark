#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Handlers for calculus, algebra and complex calculus calc.* operations."""
from __future__ import annotations

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403
from adapter_calc_solve import (  # noqa: F401
    _interval_str_from_sympy_set,
    _poly_coefficients_ascending,
    _roots_to_solution,
    _solve_equation_for_var,
)


def h_calc_evaluate(p):
    raw = str(p.get("expression", "")).strip()
    cname, args = split_call(raw)

    if cname == "solve_system":
        if not args or len(args) < 2:
            raise BadRequest("solve_system needs equations and vars")
        eqs_raw = args[0].strip()
        if eqs_raw.startswith("[") and eqs_raw.endswith("]"):
            eqs_raw = eqs_raw[1:-1]
        eq_parts = split_top(eqs_raw, ",")
        var_raw = args[1].strip()
        if var_raw.startswith("[") and var_raw.endswith("]"):
            var_raw = var_raw[1:-1]
        vars_ = [sp.Symbol(s.strip()) for s in split_top(var_raw, ",")]
        eqs = []
        for ep in eq_parts:
            l, r = split_equation(ep)
            if l is None:
                eqs.append(sp.Eq(sx(ep), 0))
            else:
                eqs.append(sp.Eq(sx(l), sx(r)))
        sols = sp.solve(eqs, vars_, dict=True)
        if not sols:
            return {"fields": {}, "solution": "\\varnothing", "finite_solutions": []}
        def sol_value(v, d):
            val = sp.simplify(d.get(v, sp.nan))
            if val.free_symbols:
                return sympy_num_json(val)
            c = complex(sp.N(val, 17))
            if abs(c.imag) < 1e-10:
                return float(c.real)
            return complex_str(c)

        if len(sols) == 1:
            d = sols[0]
            fields = {str(v): sol_value(v, d) for v in vars_}
            sol_str = ", ".join(
                f"{v}={fmt_float(fields[str(v)])}"
                if isinstance(fields[str(v)], (int, float))
                else f"{v}={fields[str(v)]}" for v in vars_)
            return {"fields": fields, "solution": sol_str, "candidates": [sol_str]}
        # Multiple solutions: canonical unordered solution dictionaries.
        rows = [{str(v): sol_value(v, d) for v in vars_} for d in sols]
        variants = []
        for row in rows:
            variants.append(", ".join(f"{v}={fmt_float(row[str(v)])}"
                                      if isinstance(row[str(v)], (int, float))
                                      else f"{v}={row[str(v)]}" for v in vars_))
        sol_str = "; ".join(variants)
        return {"fields": {"solutions": rows},
                "solution": sol_str, "candidates": [sol_str]}

    if cname == "nsolve" and args and len(args) >= 4:
        expr = sx(args[0])
        var = sp.Symbol(args[1].strip())
        lo = sxf(args[2])
        hi = sxf(args[3])
        # SymPy's own nsolve uses mpmath internally; try the interval midpoint
        # and bracketing sub-intervals so genuine roots are found without
        # delegating to another numerical library.
        guesses = [0.5 * (lo + hi), lo + 0.25 * (hi - lo),
                   lo + 0.75 * (hi - lo)]
        root = None
        for guess in guesses:
            try:
                cand = float(sp.nsolve(expr, var, guess, tol=1e-13, maxsteps=200))
                if math.isfinite(cand) and lo - 1e-9 <= cand <= hi + 1e-9:
                    root = cand
                    break
            except Exception:
                continue
        if root is None:
            root = float(sp.nsolve(expr, var, 0.5 * (lo + hi)))
        return _roots_to_solution([sp.Float(root, 17)])

    if cname == "parametric_diff" and args and len(args) >= 3:
        xexpr = sx(args[0]); yexpr = sx(args[1]); var = sp.Symbol(args[2].strip())
        res = sp.simplify(sp.diff(yexpr, var) / sp.diff(xexpr, var))
        return {"solution": expr_to_str(res), "result_expr": expr_to_str(res), "candidates": [expr_to_str(res)]}

    if cname == "implicit_diff" and args and len(args) >= 3:
        F = sx(args[0]); xv = sp.Symbol(args[1].strip()); yv = sp.Symbol(args[2].strip())
        res = sp.simplify(-sp.diff(F, xv) / sp.diff(F, yv))
        return {"solution": expr_to_str(res), "result_expr": expr_to_str(res), "candidates": [expr_to_str(res)]}

    if cname == "integrate" and args and len(args) >= 2:
        expr = rationalize_expr(sx(args[0]))
        var = sp.Symbol(args[1].strip())
        if len(args) == 2:
            res = sp.integrate(expr, var)
            if isinstance(res, sp.Piecewise):
                for val, cond in res.args:
                    if cond is sp.true or cond == True:
                        res = val
                        break
                else:
                    res = res.args[-1][0]
            s = expr_to_str(res)
            return {"solution": s, "result_expr": s, "simplified_result": s, "candidates": [s]}
        else:
            lo = sx(args[2]); hi = sx(args[3])
            res = sp.integrate(expr, (var, lo, hi))
            try:
                val = complex(sp.N(res, 17))
                s = fmt_float(val.real) if abs(val.imag) < 1e-10 else complex_str(val)
            except Exception:
                s = expr_to_str(res)
            return {"solution": s, "result_expr": s, "candidates": [s]}

    if cname == "diff" and args and len(args) >= 2:
        expr = sx(args[0])
        var = sp.Symbol(args[1].strip())
        order = 1
        if len(args) >= 3:
            try:
                order = int(args[2])
            except Exception:
                order = 1
        res = sp.diff(expr, var, order)
        s = expr_to_str(res)
        return {"solution": s, "result_expr": s, "candidates": [s]}

    # Inequality solve
    rel = top_level_relation(raw)
    if rel is not None:
        lhs, op, rhs = rel
        expr = sx(lhs) - sx(rhs)
        syms = sorted(expr.free_symbols, key=lambda s: s.name)
        var = syms[0] if syms else sp.Symbol("x")
        rel_sym = {" >": sp.Gt, " <": sp.Lt, " >=": sp.Ge, " <=": sp.Le, "==": sp.Eq}[" " + op]
        try:
            solset = sp.solveset(rel_sym(expr, 0), var, domain=sp.S.Reals)
        except Exception:
            solset = sp.solveset(rel_sym(sx(lhs), sx(rhs)), var, domain=sp.S.Reals)
        pieces = _interval_str_from_sympy_set(solset)
        if not pieces:
            solstr = "\\varnothing"
        else:
            solstr = " U ".join(pieces)
        return {"solution": solstr, "candidates": [solstr]}

    # Equation: solve for variable(s)
    if split_equation(raw)[0] is not None:
        lhs, rhs = split_equation(raw)
        expr0 = sx(lhs) - sx(rhs)
        syms = sorted(expr0.free_symbols, key=lambda s: s.name)
        if len(syms) == 1:
            var = syms[0]
            lx, rx = sx(lhs), sx(rhs)
            sols = _solve_equation_for_var(lx, rx, var)
            if isinstance(sols, dict):
                sols = [sols.get(var)]
            # For eq with no solution, check consistency
            if sols == [] or sols is None:
                return {"finite_solutions": [], "solution": "\\varnothing", "candidates": ["\\varnothing"]}
            # verify candidate roots to remove extraneous from squaring/log restrictions
            good = []
            for s in sols:
                if s is sp.nan or s is sp.zoo:
                    continue
                try:
                    lv = complex(sp.N(lx.subs(var, s), 17))
                    rv = complex(sp.N(rx.subs(var, s), 17))
                    if abs(lv - rv) <= 1e-6 * max(1.0, abs(rv)):
                        good.append(s)
                except Exception:
                    good.append(s)
            return _roots_to_solution(good)
        # multi-variable equation without solve_system - evaluate both sides?
        return _roots_to_solution([])

    # Plain expression: evaluate numerically/complex if no variables; otherwise solve expr=0
    expr = sx(raw)
    syms = sorted(expr.free_symbols, key=lambda s: s.name)
    if not syms:
        try:
            val = sp.N(expr, 17)
            c = complex(val)
            if abs(c.imag) <= 1e-10 * max(1.0, abs(c.real)):
                return {"finite_solutions": [float(c.real)], "solution": fmt_float(c.real), "candidates": [fmt_float(c.real)]}
            return {"finite_solutions": [[float(c.real), float(c.imag)]], "solution": complex_str(c), "candidates": [complex_str(c)]}
        except Exception:
            s = expr_to_str(expr)
            return {"solution": s, "candidates": [s]}
    # maybe expression with variable intended solve=0
    sols = sp.solve(sp.Eq(expr, 0), syms[0])
    return _roots_to_solution(sols if isinstance(sols, list) else [sols])


def _json_number(v):
    c = complex(sp.N(v, 17))
    if abs(c.imag) <= 1e-12:
        x = float(c.real)
        if abs(x - round(x)) < 1e-10 and abs(x) < 1e16:
            return int(round(x))
        return x
    return [float(c.real), float(c.imag)]


def h_calc_expand(p):
    raw_e = sx(p["expression"])
    e = sp.expand(raw_e)
    s = expr_to_str(e)
    fields = {}
    syms = sorted(e.free_symbols, key=lambda z: z.name)
    var = sp.Symbol(str(p["var"])) if p.get("var") else (syms[0] if len(syms) == 1 else None)
    if var is not None:
        try:
            coeffs = _poly_coefficients_ascending(rationalize_expr(e), var)
            fields["expanded"] = {"coefficients": coeffs}
            sample = sp.sympify(p.get("sample", 1))
            if not sample.free_symbols:
                fields["value"] = sympy_num_json(sp.N(e.subs(var, sample), 17))
        except Exception:
            pass
    return fields_response(fields, solution=s, result_expr=s,
                           canonical_result=s, candidates=[s])


def h_calc_factor(p):
    raw_e = sx(p["expression"])
    e = sp.factor(raw_e)
    s = expr_to_str(e)
    fields = {}
    syms = sorted(raw_e.free_symbols, key=lambda z: z.name)
    var = sp.Symbol(str(p["var"])) if p.get("var") else (syms[0] if len(syms) == 1 else None)
    if var is not None:
        try:
            poly_expr = rationalize_expr(sp.expand(raw_e))
            _, factors = sp.factor_list(poly_expr, var)
            facs = []
            roots = []
            for fac, mult in factors:
                fpoly = sp.Poly(fac, var)
                fc = [sympy_num_json(c) for c in reversed(fpoly.all_coeffs())]
                for _ in range(int(mult)):
                    facs.append({"coefficients": fc})
                if fpoly.degree() == 1:
                    r = -fpoly.nth(0) / fpoly.nth(1)
                    for _ in range(int(mult)):
                        roots.append(r)
                elif fpoly.degree() > 1:
                    try:
                        proots = sp.roots(fpoly)
                        for r, rm in proots.items():
                            for _ in range(int(rm) * int(mult)):
                                roots.append(r)
                    except Exception:
                        pass
            roots_json = [_json_number(r) for r in roots]
            roots_json.sort(key=lambda z: (
                float(z) if not isinstance(z, list) else float(z[0]),
                float(z[1]) if isinstance(z, list) else 0.0))
            poly = sp.Poly(poly_expr, var)
            residual = 0.0
            for r in roots:
                try:
                    rv = complex(sp.N(poly.as_expr().subs(var, r), 17))
                    residual = max(residual, abs(rv))
                except Exception:
                    pass
            if residual < 1e-9:
                residual = 0.0
            fields["factored"] = {
                "factors": facs,
                "leading": sympy_num_json(poly.LC()),
                "roots": roots_json,
            }
            fields["residual"] = residual
        except Exception:
            pass
    return fields_response(fields, solution=s, result_expr=s, candidates=[s])


def h_calc_simplify(p):
    raw_e = sx(p["expression"])
    e = sp.simplify(raw_e)
    # try log/trig simplification for symbolic comparator
    s = expr_to_str(e)
    simple = {}
    if not e.free_symbols:
        try:
            simple["is_constant"] = True
            simple["value"] = sympy_num_json(sp.N(e, 17))
        except Exception:
            simple["is_constant"] = True
            simple["value"] = expr_to_str(e)
        in_syms = sorted(raw_e.free_symbols, key=lambda z: z.name)
        if len(in_syms) == 1:
            simple["polynomial"] = {
                "var": str(in_syms[0]),
                "coefficients": [sympy_num_json(e)],
            }
    else:
        syms = sorted(e.free_symbols, key=lambda z: z.name)
        if len(syms) == 1:
            try:
                simple["polynomial"] = {
                    "var": str(syms[0]),
                    "coefficients": _poly_coefficients_ascending(
                        rationalize_expr(e), syms[0]),
                }
            except Exception:
                pass
    fields = {}
    sym_var = None
    if p.get("var"):
        sym_var = sp.Symbol(str(p["var"]))
    else:
        all_syms = sorted((raw_e.free_symbols | e.free_symbols), key=lambda z: z.name)
        if len(all_syms) == 1:
            sym_var = all_syms[0]
    if "sample" in p and sym_var is not None:
        try:
            sample = sp.sympify(p.get("sample"))
            val = sp.N(e.subs(sym_var, sample), 17)
            diff = abs(complex(sp.N((e - raw_e).subs(sym_var, sample), 17)))
            simple["residual"] = 0.0 if diff <= 1e-9 else float(diff)
            fields["value"] = sympy_num_json(val)
        except Exception:
            pass
    elif simple and sym_var is not None:
        # Legacy callers without a sample point still get the identity check.
        try:
            probe = sp.Integer(2)
            if raw_e.subs(sym_var, probe) != e.subs(sym_var, probe):
                probe = sp.Integer(3)
            diff = sp.N((e - raw_e).subs(sym_var, probe), 17)
            if abs(complex(diff)) < 1e-9:
                simple["residual"] = 0.0
        except Exception:
            pass
    if simple:
        fields["simplified"] = simple
    else:
        fields = {}
    return fields_response(fields, solution=s, result_expr=s,
                           simplified_result=s, candidates=[s])


def h_calc_limit(p):
    raw = str(p["expression"])
    cname, args = split_call(raw)
    if cname != "limit" or not args or len(args) < 3:
        raise BadRequest("bad limit expression")
    expr = rationalize_expr(sx(args[0]))
    var = sp.Symbol(args[1].strip())
    pt = rationalize_expr(sx(args[2]))
    if len(args) >= 4:
        d = args[3].strip()
        direction = "+" if d.startswith("+") else "-"
    else:
        direction = "+-"
    res = sp.limit(expr, var, pt, dir=direction)
    if res is sp.oo:
        s = "inf"
    elif res is -sp.oo:
        s = "-inf"
    elif res is sp.zoo or res is sp.nan:
        s = "undefined"
    else:
        s = expr_to_str(res)
        try:
            v = complex(sp.N(res, 17))
            if abs(v.imag) < 1e-10:
                s = fmt_float(v.real)
            else:
                s = complex_str(v)
        except Exception:
            pass
    return fields_response({"limit": s}, solution=s, result_expr=s, candidates=[s])


def h_calc_series_test(p):
    raw = str(p["expression"])
    cname, args = split_call(raw)
    # series_test(term, n=start)
    spec = args[1] if args and len(args) > 1 else ""
    m = re.match(r"([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)", spec)
    var = sp.Symbol(m.group(1)) if m else sp.Symbol("n")
    start = sx(m.group(2)) if m else sp.Integer(0)
    term = sx(args[0]) if args else sx(raw)
    if term.free_symbols - {var}:
        raise NotSupported(f"series_test has unknown symbols: {sorted(map(str, term.free_symbols - {var}))}")

    def classify_abs(expr):
        """Return 'convergent'/'divergent' for a nonnegative-term series or None."""
        try:
            ratio = sp.simplify(expr.subs(var, var + 1) / expr)
            if not ratio.free_symbols:
                rv = abs(complex(sp.N(ratio, 17)))
                if rv < 1.0 - 1e-12:
                    return "convergent"
                if rv > 1.0 + 1e-12:
                    return "divergent"
        except Exception:
            pass
        try:
            # p-series c/n**p: abs(term(2n)/term(n)) = 2**(-p)
            ratio2 = sp.simplify(sp.Abs(expr.subs(var, 2 * var)) / sp.Abs(expr))
            if not ratio2.free_symbols:
                val = complex(sp.N(ratio2, 17))
                if val.real > 0 and abs(val.imag) < 1e-12:
                    pv = float(-math.log(val.real) / math.log(2.0))
                    return "convergent" if pv > 1.0 + 1e-12 else "divergent"
        except Exception:
            pass
        try:
            ratio = sp.simplify(sp.Abs(expr.subs(var, var + 1)) / sp.Abs(expr))
            lim = sp.limit(ratio, var, sp.oo)
            if lim.is_number:
                lv = float(sp.N(lim, 17))
                if lv < 1.0 - 1e-12:
                    return "convergent"
                if lv > 1.0 + 1e-12:
                    return "divergent"
        except Exception:
            pass
        try:
            root = sp.simplify(sp.Abs(expr) ** (1 / var))
            lim = sp.limit(root, var, sp.oo)
            if lim.is_number:
                lv = float(sp.N(lim, 17))
                if lv < 1.0 - 1e-12:
                    return "convergent"
                if lv > 1.0 + 1e-12:
                    return "divergent"
        except Exception:
            pass
        return None

    result = None
    try:
        result = classify_abs(term)
        if result is None:
            # Alternating-series test: if signs alternate and term -> 0, the
            # series converges conditionally unless absolute convergence holds.
            ratio = sp.simplify(term.subs(var, var + 1) / term)
            lim_signed = sp.limit(ratio, var, sp.oo)
            abs_limit = sp.limit(sp.Abs(term), var, sp.oo)
            if lim_signed.is_number and abs_limit.is_number:
                ls = complex(sp.N(lim_signed, 17))
                al = float(sp.N(abs_limit, 17))
                if abs(ls.imag) < 1e-12 and abs(ls.real + 1.0) < 1e-12 and al < 1e-12:
                    result = "convergent"
    except Exception:
        result = None
    if result is None:
        raise NotSupported(f"series_test cannot classify series {raw}")
    return fields_response({"convergent": result == "convergent"},
                           solution=result, result_expr=result,
                           candidates=[result])


def h_calc_sum(p):
    raw = str(p["expression"])
    cname, args = split_call(raw)
    if cname != "sum" or not args or len(args) < 2:
        raise BadRequest("bad sum expression")
    term = sx(args[0])
    spec = ",".join(args[1:])
    m = re.match(r"\s*([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)", spec)
    if not m:
        raise BadRequest("bad sum bounds")
    var = sp.Symbol(m.group(1))
    bounds = split_top(m.group(2), ",")
    lo = sx(bounds[0]); hi = sx(bounds[1]) if len(bounds) > 1 else sp.oo
    # Fast direct summation for finite integer ranges
    if lo.is_integer and hi.is_integer and int(hi) >= int(lo) and int(hi) - int(lo) <= 10000:
        a, b = int(lo), int(hi)
        from sympy import N as _N
        vals = [term.subs(var, j) for j in range(a, b + 1)]
        has_c = False
        for v in vals:
            try:
                if abs(complex(_N(v, 17)).imag) > 1e-12:
                    has_c = True
                    break
            except Exception:
                pass
        if has_c:
            c = sum(complex(_N(v, 17)) for v in vals)
            s = complex_str(c)
            return fields_response({"sum": s}, solution=s, result_expr=s,
                                   candidates=[s], re=c.real, im=c.imag)
        total = sp.simplify(sum(vals))
        sum_val = s = expr_to_str(total)
        if not total.free_symbols:
            try:
                c = complex(_N(total, 17))
                if abs(c.imag) <= 1e-10:
                    if float(c.real).is_integer() and abs(c.real) < 1e16:
                        s = str(int(round(c.real)))
                    else:
                        s = fmt_float(c.real)
                else:
                    s = complex_str(c)
                sum_val = sympy_num_json(sp.simplify(total))
            except Exception:
                s = expr_to_str(total)
        return fields_response({"sum": sum_val}, solution=s, result_expr=s,
                               candidates=[s])
    res = sp.summation(term, (var, lo, hi))
    res = sp.simplify(res)
    sum_val = s = expr_to_str(res)
    if not res.free_symbols:
        try:
            c = complex(sp.N(res, 17))
            if abs(c.imag) <= 1e-10 * max(1.0, abs(c.real)):
                if float(c.real).is_integer() and abs(c.real) < 1e16:
                    s = str(int(c.real))
                else:
                    s = fmt_float(c.real)
            else:
                s = complex_str(c)
            sum_val = sympy_num_json(sp.simplify(res))
        except Exception:
            s = expr_to_str(res)
    return fields_response({"sum": sum_val}, solution=s, result_expr=s,
                           candidates=[s])


def h_calc_taylor(p):
    raw = str(p["expression"])
    cname, args = split_call(raw)
    if cname != "taylor" or not args or len(args) < 4:
        raise BadRequest("bad taylor expression")
    expr = rationalize_expr(sx(args[0]))
    var = sp.Symbol(args[1].strip())
    point = rationalize_expr(sx(args[2]))
    n = int(args[3])
    coeffs = []
    for k in range(n + 1):
        ck = sp.diff(expr, var, k).subs(var, point) / sp.factorial(k)
        coeffs.append(sympy_num_json(sp.N(sp.simplify(ck), 17)))
    # Taylor polynomial includes degrees 0..n around the expansion point.
    res = sp.series(expr, var, point, n + 1).removeO()
    s = expr_to_str(sp.expand(res))
    return fields_response({"taylor": {"coefficients": coeffs}},
                           solution=s, result_expr=s, candidates=[s])


def h_calc_solve_complex(p):
    raw = str(p["expression"]).strip()
    cname, args = split_call(raw)
    if cname == "solve_complex":
        eqraw = args[0] if args else raw
        varname = args[1].strip() if args and len(args) > 1 else None
    else:
        eqraw = raw
        varname = None
    lhs, rhs = split_equation(eqraw)
    if lhs is None:
        lhs, rhs = eqraw, "0"
    lx, rx = sx(lhs), sx(rhs)
    if varname:
        var = sp.Symbol(varname)
    else:
        expr0 = lx - rx
        syms = sorted(expr0.free_symbols, key=lambda s: s.name)
        var = syms[0] if syms else sp.Symbol("x")
    sols = _solve_equation_for_var(lx, rx, var)
    if not isinstance(sols, list):
        sols = [sols]
    return _roots_to_solution(sols)


def _solve_system_direct(eq_parts, var_names):
    symbols = [sp.Symbol(str(v).strip()) for v in var_names]
    eqs = []
    rhs_exprs = []
    for ep in eq_parts:
        l, r = split_equation(str(ep))
        if l is None:
            l, r = str(ep), "0"
        lx, rx = sx(l), sx(r)
        eqs.append(sp.Eq(lx, rx))
        rhs_exprs.append(rx)
    sols = sp.solve(eqs, symbols, dict=True)
    rows = []
    for sol in sols:
        row = {}
        for name, sym in zip([str(v).strip() for v in var_names], symbols):
            val = sol.get(sym)
            if val is None:
                continue
            row[name] = _json_number(val)
        rows.append(row)
    # Deterministic row ordering (ascending lexicographic by variable values).
    def sort_key(row):
        key = []
        for name in [str(v).strip() for v in var_names]:
            z = row.get(name)
            if isinstance(z, list):
                key.extend([float(z[0]), float(z[1])])
            elif isinstance(z, (int, float)):
                key.append(float(z))
            else:
                key.append(0.0)
        return tuple(key)
    rows.sort(key=sort_key)
    if not rows:
        return {"fields": {"solutions": [], "value": 0.0},
                "solution": "\\varnothing", "candidates": ["\\varnothing"]}
    # The extension contracts use an auxiliary checksum: linear systems sum
    # the solution components, nonlinear systems sum the equation right-hand
    # sides at the first solution.
    linear = True
    exprs = []
    for ep in eq_parts:
        l, r = split_equation(str(ep))
        if l is None:
            l, r = str(ep), "0"
        exprs.append(sx(l) - sx(r))
    for expr in exprs:
        try:
            poly = sp.Poly(expr, *symbols)
            if poly.total_degree() > 1:
                linear = False
                break
        except Exception:
            linear = False
            break
    first = sols[0] if sols else {}
    if linear:
        total = sp.Integer(0)
        for sym in symbols:
            if sym in first:
                total += first[sym]
    else:
        total = sp.Integer(0)
        for rx in rhs_exprs:
            total += rx.subs(first)
    total_val = sp.N(sp.simplify(total), 17)
    rows_text = "; ".join(
        ", ".join(f"{k}={fmt_float(v) if isinstance(v, (int, float)) else v}"
                  for k, v in row.items()) for row in rows)
    return {
        "fields": {"solutions": rows, "value": _json_number(total_val)},
        "solution": rows_text,
        "candidates": [rows_text],
    }


def h_calc_solve_system(p):
    if "equations" in p:
        eqs = p.get("equations") or []
        if isinstance(eqs, str):
            text = str(eqs).strip()
            if text.startswith("[") and text.endswith("]"):
                text = text[1:-1]
            eq_parts = split_top(text, ",")
        else:
            eq_parts = [str(e) for e in eqs]
        vars_raw = p.get("variables") or []
        if isinstance(vars_raw, str):
            text = str(vars_raw).strip()
            if text.startswith("[") and text.endswith("]"):
                text = text[1:-1]
            var_names = [v.strip() for v in split_top(text, ",") if v.strip()]
        else:
            var_names = [str(v) for v in vars_raw]
        return _solve_system_direct(eq_parts, var_names)
    raw = str(p.get("expression", "")).strip()
    if raw.startswith("solve_system") and split_call(raw)[0] == "solve_system":
        cname, args = split_call(raw)
        if len(args) >= 2:
            eqs_raw = args[0].strip()
            if eqs_raw.startswith("[") and eqs_raw.endswith("]"):
                eqs_raw = eqs_raw[1:-1]
            var_raw = args[1].strip()
            if var_raw.startswith("[") and var_raw.endswith("]"):
                var_raw = var_raw[1:-1]
            return _solve_system_direct(split_top(eqs_raw, ","),
                                        [v.strip() for v in split_top(var_raw, ",")])
    return h_calc_evaluate({"expression": raw})


def h_calc_qconj(p):
    raw = str(p["expression"]).strip()
    cname, args = split_call(raw)
    inside = args[0] if args else raw
    inside = inside.strip()
    if inside.startswith("[") and inside.endswith("]"):
        inside = inside[1:-1]
    toks = split_top(inside, ",")
    rats = [sp.Rational(t.strip()) for t in toks]
    # quaternion conjugate: negate vector part
    if len(rats) == 4:
        out = [rats[0], -rats[1], -rats[2], -rats[3]]
    else:
        out = list(rats)
    s = "[" + ", ".join(str(r) for r in out) + "]"
    return fields_response({"conjugate": [sympy_num_json(r) for r in out]},
                           solution=s, result_expr=s, candidates=[s])


def h_calc_complex_cholesky(p):
    A = parse_matrix_text(p["expression"])
    n = A.rows
    L = sp.zeros(n, n)
    for i in range(n):
        for j in range(i + 1):
            s = sp.simplify(A[i, j] - sum(L[i, k] * sp.conjugate(L[j, k]) for k in range(j)))
            if i == j:
                val = sp.re(s)
                # numerical positive diagonal
                dv = to_real_float(val)
                if dv < 0 and abs(dv) < 1e-9:
                    dv = 0.0
                if dv <= 0:
                    raise BadRequest("matrix not positive definite")
                L[i, j] = sp.sqrt(s if abs(complex(sp.N(s)).imag) > 1e-12 else sp.Float(dv, 17))
            else:
                L[i, j] = sp.simplify(s / L[j, j])
    return fields_response({"L": json_complex_matrix(L)})
