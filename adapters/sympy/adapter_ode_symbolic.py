#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Deterministic pure-SymPy analytic paths for common ODE classes."""
from __future__ import annotations

import math

import sympy as sp


def _num(v):
    try:
        z = complex(sp.N(v, 17))
    except Exception:
        return None
    if abs(z.imag) > 1e-12:
        return None
    return float(z.real)


def _autonomous_solution(expr, y, x, x0, y0):
    expanded = sp.expand(sp.powsimp(expr, force=True))
    if expanded.has(sp.Function) or x in expanded.free_symbols:
        return None
    coeffs = {}
    for term in sp.Add.make_args(expanded):
        if not term.has(y):
            n, c = sp.Integer(0), term
        else:
            c, n = term.as_coeff_exponent(y)
            if c.has(y) or not n.is_Rational:
                return None
        if c.has(y) or c.has(sp.Function) or c.free_symbols:
            return None
        coeffs[n] = sp.simplify(coeffs.get(n, 0) + c)
    coeffs = {n: c for n, c in coeffs.items() if c != 0}
    if not coeffs:
        return None
    keys = set(coeffs)
    dx = x - x0
    if keys == {0}:
        return y0 + coeffs[0] * dx
    if len(keys) == 1:
        n = next(iter(keys))
        B = coeffs[n]
        if n == 1:
            return y0 * sp.exp(B * dx)
        m = 1 - n
        if y0 == 0 and m < 0:
            return None
        u = y0 ** m + B * m * dx
        return u ** (1 / m)
    if keys <= {0, 1} and 1 in keys:
        A = coeffs[1]
        B = coeffs.get(0, 0)
        if A == 0:
            return None
        return (y0 + B / A) * sp.exp(A * dx) - B / A
    if 0 not in keys and 1 in keys and len(keys) == 2:
        n = next(k for k in keys if k != 1)
        A, B = coeffs[1], coeffs[n]
        m = 1 - n
        if A == 0 or y0 == 0:
            return None
        u = (y0 ** m + B / A) * sp.exp(m * A * dx) - B / A
        return u ** (1 / m)
    if keys <= {0, 2} and 2 in keys and 0 in keys:
        A = _num(coeffs[0])
        B = _num(coeffs[2])
        y0f = _num(y0)
        if A is None or B is None or y0f is None:
            return None
        if A > 0 and B > 0:
            q = math.sqrt(A / B)
            k = math.sqrt(A * B)
            c = math.atan(y0f / q)
            return sp.Float(q) * sp.tan(sp.Float(c) + sp.Float(k) * dx)
        if A > 0 and B < 0:
            q = math.sqrt(A / (-B))
            z = y0f / q
            if abs(z) >= 1.0:
                return None
            k = math.sqrt(A * (-B))
            c = math.atanh(z)
            return sp.Float(q) * sp.tanh(sp.Float(c) + sp.Float(k) * dx)
    return None


def _linear_homogeneous_solution(expr, x, y, x0, y0):
    try:
        a = sp.simplify(expr / y)
    except Exception:
        return None
    if a.has(y) or sp.simplify(expr - a * y) != 0:
        return None
    try:
        F = sp.integrate(a, x)
        if F.has(sp.Integral):
            return None
        F = sp.simplify(F - F.subs(x, x0))
    except Exception:
        return None
    return y0 * sp.exp(F)


def first_order_structural(rhs, x, x0, y0, fx):
    """Closed-form first-order solution for recognized separable classes."""
    try:
        y = sp.Symbol("_mb_y")
        expr = sp.sympify(rhs).subs(fx, y)
        if expr.has(sp.Derivative) or not expr.free_symbols <= {x, y}:
            return None
        if x not in expr.free_symbols:
            sol = _autonomous_solution(expr, y, x, x0, y0)
            if sol is not None:
                return sol
        return _linear_homogeneous_solution(expr, x, y, x0, y0)
    except Exception:
        return None


def extract_const_linear(eq, fx, var):
    """Return (a,b,c,force) for a*y''+b*y'+c*y=force, or None."""
    try:
        expr = sp.expand(eq.lhs - eq.rhs)
        d1 = sp.diff(fx, var)
        d2 = sp.diff(fx, var, 2)
        if expr.has(sp.diff(fx, var, 3)):
            return None
        c2 = expr.coeff(d2)
        c1 = expr.coeff(d1)
        rem = sp.expand(expr - c2 * d2 - c1 * d1)
        if rem.has(sp.Derivative):
            return None
        c0 = rem.coeff(fx)
        rest = sp.expand(rem - c0 * fx)
        if rest.has(fx):
            return None
        for c in (c2, c1, c0):
            if not c.is_number:
                return None
        if sp.simplify(c2) == 0:
            return None
        force = -rest
        if force.has(fx) or force.has(sp.Derivative):
            return None
        return c2, c1, c0, force
    except Exception:
        return None


def _trig_particular(af, bf, cf, force, var):
    if force.has(sp.exp):
        return None
    atoms = force.atoms(sp.sin, sp.cos)
    if not atoms:
        return None
    args = {a.args[0] for a in atoms}
    if len(args) != 1:
        return None
    arg = next(iter(args))
    w = sp.diff(arg, var)
    if w.has(var) or sp.simplify(sp.diff(w, var)) != 0:
        return None
    if sp.simplify(arg - w * var) != 0:
        return None
    S, C = sp.symbols("_mb_S _mb_C")
    sub = sp.expand(force.subs({sp.sin(arg): S, sp.cos(arg): C}))
    if sub.has(var) or sub.has(sp.sin) or sub.has(sp.cos):
        return None
    try:
        poly = sp.Poly(sub, S, C)
    except Exception:
        return None
    if poly.total_degree() > 1:
        return None
    Fs, Fc, const = (poly.coeff_monomial(S), poly.coeff_monomial(C),
                     poly.coeff_monomial(1))
    if sp.simplify(const) != 0 or not (Fs.is_number and Fc.is_number):
        return None
    wf = _num(w)
    Fsf, Fcf = _num(Fs), _num(Fc)
    if wf is None or Fsf is None or Fcf is None:
        return None
    D = cf - af * wf * wf
    bw = bf * wf
    det = D * D + bw * bw
    if abs(det) < 1e-18:
        return None
    A = (D * Fsf + bw * Fcf) / det
    B = (-bw * Fsf + D * Fcf) / det
    return sp.Float(A) * sp.sin(arg) + sp.Float(B) * sp.cos(arg)


def _exp_particular(af, bf, cf, force, var):
    if force.has(sp.sin) or force.has(sp.cos):
        return None
    terms = sp.Add.make_args(sp.expand(force))
    if len(terms) != 1:
        return None
    term = terms[0]
    atoms = term.atoms(sp.exp)
    if len(atoms) != 1:
        return None
    atom = next(iter(atoms))
    arg = atom.args[0]
    lam = sp.diff(arg, var)
    if lam.has(var) or sp.simplify(arg - lam * var) != 0:
        return None
    coeff = sp.simplify(term / atom)
    if coeff.has(var) or not coeff.is_number:
        return None
    lf = _num(lam)
    cf0 = _num(coeff)
    if lf is None or cf0 is None:
        return None
    denom = af * lf * lf + bf * lf + cf
    if abs(denom) < 1e-18:
        return None
    return sp.Float(cf0 / denom) * atom


def _particular(af, bf, cf, force, var):
    if sp.simplify(force) == 0:
        return sp.Integer(0)
    if force.is_number:
        if abs(cf) < 1e-18:
            return None
        return force / sp.Float(cf)
    if force.has(sp.sin) or force.has(sp.cos):
        return _trig_particular(af, bf, cf, force, var)
    if force.has(sp.exp):
        return _exp_particular(af, bf, cf, force, var)
    return None


def _homogeneous_second(af, bf, cf, var, x0, y0, y1):
    u = var - sp.Float(x0)
    disc = bf * bf - 4.0 * af * cf
    scale = max(abs(bf * bf), abs(4.0 * af * cf), 1.0)
    if abs(disc) <= 1e-9 * scale:
        r = -bf / (2.0 * af)
        c1, c2 = y0, y1 - r * y0
        return (sp.Float(c1) + sp.Float(c2) * u) * sp.exp(sp.Float(r) * u)
    if disc > 0:
        sd = math.sqrt(disc)
        r1 = (-bf + sd) / (2.0 * af)
        r2 = (-bf - sd) / (2.0 * af)
        den = r1 - r2
        c1 = (y1 - r2 * y0) / den
        c2 = (r1 * y0 - y1) / den
        return (sp.Float(c1) * sp.exp(sp.Float(r1) * u) +
                sp.Float(c2) * sp.exp(sp.Float(r2) * u))
    alpha = -bf / (2.0 * af)
    beta = math.sqrt(-disc) / (2.0 * abs(af))
    c1 = y0
    c2 = (y1 - alpha * y0) / beta
    return sp.exp(sp.Float(alpha) * u) * (
        sp.Float(c1) * sp.cos(sp.Float(beta) * u) +
        sp.Float(c2) * sp.sin(sp.Float(beta) * u))


def solve_second_order_linear(eq, fx, var, x0, y0, y1):
    """Constant-coefficient second-order IVP with analytic forcing."""
    parsed = extract_const_linear(eq, fx, var)
    if parsed is None:
        return None
    a, b, c, force = parsed
    af, bf, cf = _num(a), _num(b), _num(c)
    y0f, y1f, x0f = _num(y0), _num(y1), _num(x0)
    if (af is None or bf is None or cf is None or y0f is None
            or y1f is None or x0f is None or abs(af) < 1e-15):
        return None
    try:
        part = _particular(af, bf, cf, force, var)
        if part is None:
            return None
        p0 = _num(part.subs(var, sp.Float(x0f))) if part != 0 else 0.0
        p1 = _num(sp.diff(part, var).subs(var, sp.Float(x0f))) if part != 0 else 0.0
        if p0 is None or p1 is None:
            return None
        hom = _homogeneous_second(af, bf, cf, var, x0f, y0f - p0, y1f - p1)
        return hom + part
    except Exception:
        return None


def solve_linear_bvp(eq, fx, var, a, b, alpha, beta):
    """Constant-coefficient homogeneous second-order BVP."""
    parsed = extract_const_linear(eq, fx, var)
    if parsed is None:
        return None
    ca, cb, cc, force = parsed
    af, bf, cf = _num(ca), _num(cb), _num(cc)
    a0, b0 = _num(a), _num(b)
    al, be = _num(alpha), _num(beta)
    if (af is None or bf is None or cf is None or a0 is None or b0 is None
            or al is None or be is None or abs(af) < 1e-15):
        return None
    if sp.simplify(force) != 0:
        return None
    try:
        disc = bf * bf - 4.0 * af * cf
        scale = max(abs(bf * bf), abs(4.0 * af * cf), 1.0)
        if abs(disc) <= 1e-9 * scale:
            r = sp.Float(-bf / (2.0 * af))
            f1, f2 = sp.exp(r * var), var * sp.exp(r * var)
        elif disc > 0:
            sd = math.sqrt(disc)
            r1 = sp.Float((-bf + sd) / (2.0 * af))
            r2 = sp.Float((-bf - sd) / (2.0 * af))
            f1, f2 = sp.exp(r1 * var), sp.exp(r2 * var)
        else:
            al0 = sp.Float(-bf / (2.0 * af))
            be0 = sp.Float(math.sqrt(-disc) / (2.0 * abs(af)))
            f1 = sp.exp(al0 * var) * sp.cos(be0 * var)
            f2 = sp.exp(al0 * var) * sp.sin(be0 * var)
        v1a, v2a = _num(f1.subs(var, sp.Float(a0))), _num(f2.subs(var, sp.Float(a0)))
        v1b, v2b = _num(f1.subs(var, sp.Float(b0))), _num(f2.subs(var, sp.Float(b0)))
        if v1a is None or v2a is None or v1b is None or v2b is None:
            return None
        det = v1a * v2b - v2a * v1b
        if abs(det) < 1e-12:
            return None
        c1 = (al * v2b - v2a * be) / det
        c2 = (v1a * be - al * v1b) / det
        return sp.Float(c1) * f1 + sp.Float(c2) * f2
    except Exception:
        return None


def derivative_rhs(eq, fx, var, order):
    try:
        sol = sp.solve(eq.lhs - eq.rhs, sp.diff(fx, var, order))
    except Exception:
        return None
    if len(sol) == 1 and not sol[0].has(sp.Derivative):
        return sol[0]
    return None
