#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure-stdlib numerical helpers for the ODE adapter suite."""
from __future__ import annotations

import cmath
import math
import re

from adapter_math import SYMPY_LOCALS, TRANSFORMS, split_top
from adapter_protocol import parse_expr, sp


def parse_ode_expr(text, names=()):
    """Parse an ODE expression with explicit multi-character symbols."""
    if isinstance(text, sp.Basic):
        return text
    loc = dict(SYMPY_LOCALS)
    for name in names:
        if name:
            loc[str(name)] = sp.Symbol(str(name))
    src = str(text).strip().replace("^", "**")
    return parse_expr(src, local_dict=loc, transformations=TRANSFORMS,
                      evaluate=True)


_CMATH_MOD = {
    "sin": cmath.sin, "cos": cmath.cos, "tan": cmath.tan,
    "asin": cmath.asin, "acos": cmath.acos, "atan": cmath.atan,
    "sinh": cmath.sinh, "cosh": cmath.cosh, "tanh": cmath.tanh,
    "asinh": cmath.asinh, "acosh": cmath.acosh, "atanh": cmath.atanh,
    "exp": cmath.exp, "log": cmath.log, "sqrt": cmath.sqrt,
    "Abs": abs, "atan2": math.atan2, "pi": math.pi, "e": math.e,
}


def make_callable(expr, args, complex_mode=False):
    if complex_mode:
        return sp.lambdify(args, expr, modules=[_CMATH_MOD, "math"])
    return sp.lambdify(args, expr, modules="math")


def _dp_step(fs, x, y, h):
    n = len(y)
    k1 = [fs[i](x, *y) for i in range(n)]
    y2 = [y[i] + h * (1.0 / 5.0) * k1[i] for i in range(n)]
    k2 = [fs[i](x + h / 5.0, *y2) for i in range(n)]
    y3 = [y[i] + h * (3.0 / 40.0 * k1[i] + 9.0 / 40.0 * k2[i])
          for i in range(n)]
    k3 = [fs[i](x + 3.0 * h / 10.0, *y3) for i in range(n)]
    y4 = [y[i] + h * (44.0 / 45.0 * k1[i] - 56.0 / 15.0 * k2[i] +
                      32.0 / 9.0 * k3[i]) for i in range(n)]
    k4 = [fs[i](x + 4.0 * h / 5.0, *y4) for i in range(n)]
    y5 = [y[i] + h * (19372.0 / 6561.0 * k1[i] -
                      25360.0 / 2187.0 * k2[i] +
                      64448.0 / 6561.0 * k3[i] -
                      212.0 / 729.0 * k4[i]) for i in range(n)]
    k5 = [fs[i](x + 8.0 * h / 9.0, *y5) for i in range(n)]
    y6 = [y[i] + h * (9017.0 / 3168.0 * k1[i] -
                      355.0 / 33.0 * k2[i] +
                      46732.0 / 5247.0 * k3[i] +
                      49.0 / 176.0 * k4[i] -
                      5103.0 / 18656.0 * k5[i]) for i in range(n)]
    k6 = [fs[i](x + h, *y6) for i in range(n)]
    yn = [y[i] + h * (35.0 / 384.0 * k1[i] +
                      500.0 / 1113.0 * k3[i] +
                      125.0 / 192.0 * k4[i] -
                      2187.0 / 6784.0 * k5[i] +
                      11.0 / 84.0 * k6[i]) for i in range(n)]
    k7 = [fs[i](x + h, *yn) for i in range(n)]
    # Error estimate is the difference between the 5th and 4th order
    # solutions expressed through the FSAL stage.
    err = [h * (71.0 / 57600.0 * k1[i] -
                71.0 / 16695.0 * k3[i] +
                71.0 / 1920.0 * k4[i] -
                17253.0 / 339200.0 * k5[i] +
                22.0 / 525.0 * k6[i] -
                1.0 / 40.0 * k7[i]) for i in range(n)]
    return yn, err


def dopri5(fs, x0, xend, y0, rtol=1e-9, atol=1e-12):
    """Adaptive Dormand-Prince integration for real or complex systems."""
    y = list(y0)
    if not y:
        return []
    x = float(x0)
    target = float(xend)
    h = (target - x) / 50.0 if target != x else 0.0
    if h == 0.0:
        return y
    steps = 0
    while abs(target - x) > 1e-15 and steps < 200000:
        steps += 1
        if abs(h) > abs(target - x):
            h = target - x
        yn, err = _dp_step(fs, x, y, h)
        scale = max(abs(v) for v in err) if err else 0.0
        ref = max([atol + rtol * max(abs(y[i]), abs(yn[i]))
                   for i in range(len(y))] + [1e-300])
        ratio = abs(h) * 1e18 if scale == 0 else (scale / ref) ** 0.2
        if scale <= ref or abs(h) <= 1e-12:
            x += h
            y = yn
            if scale == 0:
                fac = 5.0
            else:
                fac = min(5.0, max(0.2, 0.9 / ratio))
        else:
            fac = max(0.1, 0.9 / ratio)
        h *= fac
    return y


def scalar_ode_value(f_text, x0, xend, y0, rtol=1e-9, atol=1e-12):
    x, y = sp.symbols("x y")
    expr = parse_ode_expr(f_text, ("x", "y"))
    f = make_callable(expr, (x, y))
    vals = dopri5([lambda t, yy: f(t, yy)], x0, xend, [float(y0)],
                  rtol, atol)
    return float(vals[0].real if isinstance(vals[0], complex) else vals[0])


def system_ode_values(f_texts, names, init, x0, xend, rtol=1e-9,
                      atol=1e-12, complex_mode=False):
    x = sp.Symbol("x")
    syms = [sp.Symbol(n) for n in names]
    fs = []
    for text in f_texts:
        expr = parse_ode_expr(text, ["x"] + list(names))
        fn = make_callable(expr, [x] + syms, complex_mode=complex_mode)
        fs.append((lambda fn_=fn: (lambda t, *yv: fn_(t, *yv)))())
    vals = dopri5(fs, x0, xend, init, rtol, atol)
    if not complex_mode:
        vals = [complex(v).real if isinstance(v, complex) else float(v)
                for v in vals]
    return vals


def implicit_euler_value(f_text, h, x0, xend, y0):
    x, y = sp.symbols("x y")
    expr = parse_ode_expr(f_text, ("x", "y"))
    f = make_callable(expr, (x, y))
    steps = int(max(1, round((float(xend) - float(x0)) / float(h))))
    hh = (float(xend) - float(x0)) / steps
    yv = float(y0)
    xn = float(x0)
    eps = 1e-7
    for _ in range(steps):
        xn += hh
        z = yv
        for _ in range(40):
            fz = f(xn, z)
            res = z - yv - hh * fz
            if abs(res) < 1e-14:
                break
            fp = (f(xn, z + eps) - f(xn, z - eps)) / (2.0 * eps)
            den = 1.0 - hh * fp
            if abs(den) < 1e-15:
                break
            z -= res / den
            if abs(res) < 1e-15:
                break
        yv = z
    return float(yv)


def method_ode_value(f_text, x0, y0, h, n, method):
    x, y = sp.symbols("x y")
    expr = parse_ode_expr(f_text, ("x", "y"))
    f = make_callable(expr, (x, y))
    xk = float(x0)
    yv = float(y0)
    hh = float(h)
    for _ in range(int(n)):
        if method == "euler":
            yv += hh * f(xk, yv)
        elif method == "modified_midpoint":
            k1 = f(xk, yv)
            yv += hh * 0.5 * (k1 + f(xk + hh, yv + hh * k1))
        else:
            k1 = f(xk, yv)
            k2 = f(xk + hh / 2.0, yv + hh * k1 / 2.0)
            k3 = f(xk + hh / 2.0, yv + hh * k2 / 2.0)
            k4 = f(xk + hh, yv + hh * k3)
            yv += hh * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
        xk += hh
    return float(yv)


def _mm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)]
            for i in range(n)]


def matrix_exp(A, scale=None):
    """Matrix exponential by scaling and squaring with a Taylor series."""
    n = len(A)
    if n == 0:
        return []
    A = [[complex(A[i][j]) for j in range(n)] for i in range(n)]
    norm = max([sum(abs(A[i][j]) for i in range(n)) for j in range(n)] +
               [0.0])
    s = 0
    if scale is not None:
        s = int(scale)
    else:
        while norm > 0.25:
            norm *= 0.5
            s += 1
    fac = 2.0 ** s
    M = [[A[i][j] / fac for j in range(n)] for i in range(n)]
    R = [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]
    term = [row[:] for row in R]
    for k in range(1, 40):
        term = _mm(term, M)
        term = [[term[i][j] / k for j in range(n)] for i in range(n)]
        maxterm = max(abs(term[i][j]) for i in range(n) for j in range(n))
        R = [[R[i][j] + term[i][j] for j in range(n)] for i in range(n)]
        if maxterm < 1e-20:
            break
    for _ in range(s):
        R = _mm(R, R)
    return R


def matvec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def solve_linear(A, b):
    n = len(A)
    M = [[complex(A[i][j]) for j in range(n)] + [complex(b[i])]
         for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) < 1e-30:
            raise ValueError("singular linear system")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r == col:
                continue
            f = M[r][col]
            if f:
                for j in range(col, n + 1):
                    M[r][j] -= f * M[col][j]
    return [M[i][n] for i in range(n)]


def tridiag_solve(lower, diag, upper, rhs):
    n = len(diag)
    c = [0.0] * n
    d = [0.0] * n
    c[0] = upper[0] / diag[0] if n > 1 else 0.0
    d[0] = rhs[0] / diag[0]
    for i in range(1, n):
        den = diag[i] - lower[i] * c[i - 1]
        c[i] = upper[i] / den if i < n - 1 else 0.0
        d[i] = (rhs[i] - lower[i] * d[i - 1]) / den
    x = [0.0] * n
    x[-1] = d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d[i] - c[i] * x[i + 1]
    return x


def bvp_constant_fd(p_text, q_text, f_text, a, b, alpha, beta, n):
    """Finite-difference solution of -p y'' + q y = f on [a,b]."""
    p = float(p_text)
    q = float(q_text)
    a, b = float(a), float(b)
    n = max(2, int(n))
    h = (b - a) / n
    x = sp.Symbol("x")
    f_expr = parse_ode_expr(f_text, ("x",))
    ff = make_callable(f_expr, (x,))
    m = n - 1
    lower = [-p / (h * h)] * m
    diag = [2.0 * p / (h * h) + q] * m
    upper = [-p / (h * h)] * m
    rhs = [float(ff(a + (i + 1) * h)) for i in range(m)]
    rhs[0] += (p / (h * h)) * float(alpha)
    rhs[-1] += (p / (h * h)) * float(beta)
    return tridiag_solve(lower, diag, upper, rhs)


def ode_taylor_rhs(rhs_text, x0, y0, y1, degree, x_eval):
    """Taylor series solution for y'' = P(y) (used when dsolve recurses)."""
    ys = sp.Symbol("y")
    rhs = parse_ode_expr(rhs_text, ("y",))
    poly = sp.Poly(sp.expand(rhs), ys)
    monoms = poly.monoms()
    deg = max((m[0] for m in monoms), default=0)
    if deg <= 0 or any(len(m) != 1 for m in monoms):
        raise ValueError("unsupported nonlinear Taylor RHS")
    c = [0.0] * (degree + 1)
    c[0] = float(y0)
    c[1] = float(y1)
    if min(monoms)[0] < 0:
        raise ValueError("negative powers unsupported")
    for n in range(degree - 1):
        # coefficient of (x-x0)^n in sum_m a_m (sum c_k u^k)^m
        total = 0.0
        for mon, coef in poly.terms():
            m = mon[0]
            series = [1.0] + [0.0] * n
            base = c[:n + 1]
            for _ in range(m):
                nxt = [0.0] * (n + 1)
                for i in range(n + 1):
                    ai = series[i]
                    if ai == 0.0:
                        continue
                    for j in range(n + 1 - i):
                        nxt[i + j] += ai * base[j]
                series = nxt
            total += float(coef) * series[n]
        c[n + 2] = total / ((n + 2) * (n + 1))
    # evaluate using Horner around x0
    u = float(x_eval) - float(x0)
    val = 0.0
    for k in range(degree, -1, -1):
        val = val * u + c[k]
    return val


def ode_taylor_expr(rhs_text, x0, y0, y1, degree):
    """Return a Taylor polynomial expression string in x for y''=P(y)."""
    # Convert one coefficient at a time by evaluating the recurrence through
    # a dummy copy; reuse a local recurrence for speed.
    ys = sp.Symbol("y")
    rhs = parse_ode_expr(rhs_text, ("y",))
    poly = sp.Poly(sp.expand(rhs), ys)
    monoms = poly.monoms()
    degpow = max((m[0] for m in monoms), default=0)
    c = [0.0] * (degree + 1)
    c[0] = float(y0)
    c[1] = float(y1)
    for n in range(degree - 1):
        total = 0.0
        for mon, coef in poly.terms():
            m = mon[0]
            series = [1.0] + [0.0] * n
            for _ in range(m):
                nxt = [0.0] * (n + 1)
                for i in range(n + 1):
                    if series[i] == 0.0:
                        continue
                    for j in range(n + 1 - i):
                        nxt[i + j] += series[i] * c[j]
                series = nxt
            total += float(coef) * series[n]
        c[n + 2] = total / ((n + 2) * (n + 1))
    x = sp.Symbol("x")
    x0f = float(x0)
    terms = []
    for k in range(degree, -1, -1):
        coef = c[k]
        if abs(coef) < 1e-18:
            continue
        cs = format(float(coef), ".17g")
        if k == 0:
            terms.append(cs)
        elif abs(x0f) < 1e-15:
            terms.append(f"{cs}*x^{k}" if k > 1 else f"{cs}*x")
        else:
            terms.append(f"{cs}*(x - {format(x0f, '.17g')})^{k}"
                         if k > 1 else
                         f"{cs}*(x - {format(x0f, '.17g')})")
    return " + ".join(terms) if terms else "0"


def dde_numeric(rhs_text, history_text, t0, tau, tend, steps_per_tau,
                params=None):
    """Method-of-steps RK4 solution for a scalar delayed ODE."""
    params = params or {}
    names = ["t", "tau"] + list(params.keys())
    # Replace y(t - tau) / y(t-tau) with an explicit lag symbol.
    lag = "ylag"
    txt = re.sub(r"\by\s*\(\s*t\s*-\s*tau\s*\)", lag, rhs_text)
    txt = re.sub(r"\by\s*\(\s*t\s*\)", "y", txt)
    t, tau_s, ylag = sp.symbols("t tau ylag")
    expr = parse_ode_expr(txt, names + ["ylag", "y"])
    expr = expr.subs(sp.Symbol("tau"), float(tau))
    for k, v in params.items():
        if k in names:
            expr = expr.subs(sp.Symbol(k), float(v))
    ff = make_callable(expr, (t, ylag))
    hist = parse_ode_expr(history_text, ["t"] + list(params.keys()))
    for k, v in params.items():
        hist = hist.subs(sp.Symbol(k), float(v))
    hf = make_callable(hist, (t,))
    tau = float(tau)
    t0 = float(t0)
    tend = float(tend)
    nt = max(1, int(steps_per_tau))
    h = tau / nt
    nsteps = max(1, int(round((tend - t0) / h)))
    grid_t = [t0 - tau + i * h for i in range(nt + 1)]
    grid_y = [complex(hf(tv)) for tv in grid_t]

    def lag_value(tv):
        # y(t - tau) via linear interpolation of saved grid; extend history
        tq = tv - tau
        idx = (tq - grid_t[0]) / h
        i0 = int(math.floor(idx))
        i1 = i0 + 1
        if i0 < 0:
            return complex(hf(tq))
        if i1 >= len(grid_y):
            return grid_y[-1]
        w = idx - i0
        return grid_y[i0] * (1.0 - w) + grid_y[i1] * w

    tv = t0
    yv = complex(hf(t0))
    for _ in range(nsteps):
        k1 = ff(tv, lag_value(tv))
        k2 = ff(tv + h / 2, lag_value(tv + h / 2))
        k3 = ff(tv + h / 2, lag_value(tv + h / 2))
        k4 = ff(tv + h, lag_value(tv + h))
        yv = yv + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
        tv += h
        grid_t.append(tv)
        grid_y.append(yv)
    return float(yv.real if isinstance(yv, complex) else yv)
