#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Symbolic equation solving helpers shared by calculus handlers."""
from __future__ import annotations

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403


def _symbol_from_var(v):
    return sp.Symbol(str(v).strip())


def _poly_coefficients_ascending(expr, var):
    poly = sp.Poly(sp.expand(expr), var)
    return [sympy_num_json(c) for c in reversed(poly.all_coeffs())]


def _cluster_numeric_roots(roots, rel_tol=1e-5, abs_tol=1e-6):
    """Merge numerically-near-equal polynomial roots while preserving multiplicity."""
    entries = []
    for z in roots:
        z = complex(z)
        if abs(z.imag) <= 1e-6 * max(1.0, abs(z.real)):
            z = complex(z.real, 0.0)
        elif abs(z.real) <= 1e-8 * max(1.0, abs(z.imag)):
            z = complex(0.0, z.imag)
        placed = False
        for grp in entries:
            c = grp[0]
            if abs(z - c) <= max(abs_tol, rel_tol * max(1.0, abs(c))):
                grp.append(z)
                placed = True
                break
        if not placed:
            entries.append([z])
    out = []
    for grp in entries:
        avg = sum(grp) / len(grp)
        if abs(avg.imag) <= 1e-6 * max(1.0, abs(avg.real)):
            avg = complex(avg.real, 0.0)
        for _ in grp:
            out.append(avg)
    return out


def _solve_polynomial_numeric(expr0, var):
    """Return numeric roots (with multiplicities) for a polynomial in var, else None."""
    try:
        er = rationalize_expr(sp.expand(expr0))
        if er.free_symbols - {var}:
            return None
        p = sp.Poly(er, var)
        if p.degree() < 2:
            return None
        # Compute polynomial roots with SymPy's own root finder. Exact rational
        # coefficients are preferred so multiplicities remain well-conditioned.
        roots = p.nroots(n=17, maxsteps=200)
        roots = _cluster_numeric_roots([complex(sp.N(r, 17)) for r in roots])
        out = []
        for z in roots:
            if abs(z.imag) <= 1e-6 * max(1.0, abs(z.real)):
                out.append(sp.Float(float(z.real), 17))
            else:
                out.append(sp.Float(float(z.real), 17) + sp.Float(float(z.imag), 17) * sp.I)
        return out
    except Exception:
        return None


def _solve_simple_transcendental(expr0, var):
    """Fast analytic solve for linear-argument exp/sinh/cosh/tanh equations."""
    funcs = [a for a in expr0.atoms(sp.Function) if a.func in (sp.exp, sp.sinh, sp.cosh, sp.tanh)]
    if len(funcs) != 1:
        return None
    atom = funcs[0]
    arg = atom.args[0]
    if var not in arg.free_symbols:
        return None
    if arg.free_symbols - {var}:
        return None
    try:
        t = sp.Dummy('t')
        outer = expr0.subs(atom, t)
        if var in outer.free_symbols:
            return None
        if sp.degree(sp.Poly(outer, t)) != 1:
            return None
        tvals = sp.solve(outer, t)
    except Exception:
        return None
    if not tvals:
        return None
    sols = []
    for tv in tvals:
        try:
            tzc = complex(sp.N(tv, 17))
        except Exception:
            continue
        if abs(tzc.imag) > 1e-8 * max(1.0, abs(tzc.real)):
            continue
        y = tzc.real
        uvals = []
        if atom.func == sp.exp:
            if y <= 0:
                continue
            uvals = [math.log(y)]
        elif atom.func == sp.sinh:
            uvals = [math.asinh(y)]
        elif atom.func == sp.cosh:
            if y < 1.0:
                continue
            a = math.acosh(y)
            uvals = [a, -a]
        elif atom.func == sp.tanh:
            if abs(y) >= 1.0:
                continue
            uvals = [math.atanh(y)]
        for uv in uvals:
            lin_sols = sp.solve(sp.Eq(arg, sp.Float(uv, 17)), var)
            for ls in lin_sols:
                if ls.is_real is not False:
                    sols.append(ls)
    return sols if sols else None


def _solve_equation_for_var(lhs_expr, rhs_expr, var):
    """Solve lhs=rhs for var, avoiding known SymPy hangs and preserving multiplicities."""
    # Absolute-value equations: |linear| = constant
    expr_abs = lhs_expr - rhs_expr
    abs_atoms = list(expr_abs.atoms(sp.Abs))
    if abs_atoms:
        a = abs_atoms[0]
        try:
            t = sp.Dummy("a")
            outer = sp.expand(expr_abs.subs(a, t))
            if var not in outer.free_symbols:
                tvals = sp.solve(sp.Eq(outer, 0), t)
                out = []
                for tv in tvals:
                    kc = complex(sp.N(tv, 17))
                    if abs(kc.imag) > 1e-10:
                        continue
                    k = kc.real
                    if k < 0:
                        continue
                    if k == 0:
                        out.extend(sp.solve(sp.Eq(a.args[0], 0), var))
                    else:
                        for target in (k, -k):
                            out.extend(sp.solve(sp.Eq(a.args[0], target), var))
                return out
        except Exception:
            pass
        return sp.solve(sp.Eq(lhs_expr, rhs_expr), var)

    expr0 = sp.expand(lhs_expr - rhs_expr)
    poly_sols = _solve_polynomial_numeric(expr0, var)
    if poly_sols is not None:
        return poly_sols
    trans_sols = _solve_simple_transcendental(expr0, var)
    if trans_sols is not None:
        return trans_sols
    return sp.solve(sp.Eq(lhs_expr, rhs_expr), var)


def _solve_real_or_complex_expr(eq_or_expr):
    """Solve expression/equation for one variable and return list of sympy roots."""
    lhs, rhs = split_equation(eq_or_expr)
    if lhs is None:
        lhs, rhs = eq_or_expr, "0"
    l, r = sx(lhs), sx(rhs)
    expr0 = sp.expand(l - r)
    syms = sorted(expr0.free_symbols, key=lambda s: s.name)
    if not syms:
        return None
    var = syms[0]
    sols = _solve_equation_for_var(l, r, var)
    if isinstance(sols, dict):
        sols = [sols.get(var)]
    out = []
    for s in sols or []:
        if s is sp.nan:
            continue
        out.append(s)
    return out


def _roots_to_solution(sols):
    """Build normalized answer with finite_solutions and solution text."""
    if sols is None:
        return {}
    vals = []
    strs = []
    for s in sols:
        if s is sp.nan:
            continue
        sv = sp.simplify(s) if getattr(s, "free_symbols", set()) else s
        if getattr(sv, "free_symbols", set()):
            strs.append(expr_to_str(sv))
            continue
        try:
            c = complex(sp.N(sv, 17))
        except Exception:
            continue
        if abs(c.imag) <= 1e-7 * max(1.0, abs(c.real)):
            vals.append(float(c.real))
            strs.append(fmt_float(c.real))
        else:
            vals.append([float(c.real), float(c.imag)])
            strs.append(complex_str(c))
    if not vals:
        return {"finite_solutions": [], "solution": "\\varnothing", "candidates": ["\\varnothing"]}
    return {
        "finite_solutions": vals,
        "solution": "{" + ", ".join(strs) + "}",
        "candidates": ["{" + ", ".join(strs) + "}"],
    }


def _interval_str_from_sympy_set(setobj):
    x = sp.Symbol("x")
    # Try solveset / reduce inequalities output
    try:
        from sympy.sets.sets import Interval, Union, FiniteSet
    except Exception:
        Interval = Union = FiniteSet = ()
    pieces = []
    def collect(s):
        if s is sp.S.Reals:
            pieces.append("(-inf, inf)")
        elif s is sp.EmptySet:
            pass
        elif isinstance(s, sp.Interval):
            lo = "-inf" if s.start == -sp.oo else fmt_float(to_real_float(s.start))
            hi = "inf" if s.end == sp.oo else fmt_float(to_real_float(s.end))
            lp = "(" if s.left_open else "["
            rp = ")" if s.right_open else "]"
            pieces.append(f"{lp}{lo}, {hi}{rp}")
        elif isinstance(s, sp.Union):
            for a in s.args:
                collect(a)
        elif isinstance(s, sp.FiniteSet):
            for a in s.args:
                va = to_real_float(a)
                pieces.append(f"[{fmt_float(va)}, {fmt_float(va)}]")
        elif isinstance(s, sp.Complement):
            collect(s.args[0])
        elif hasattr(s, "args") and s.args:
            # try rewrite as union of intervals via as_relational? fallback
            for a in s.args:
                collect(a)
    collect(setobj)
    return pieces


