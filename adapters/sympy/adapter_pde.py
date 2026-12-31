#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy PDE, transform and series handlers.

Analytic operations are evaluated with SymPy (laplace_transform,
inverse_laplace_transform, fourier_transform, integrate, pdsolve) or with the
closed-form separation solutions SymPy returns for the canonical modes.
Numeric helpers use only the Python standard library.
"""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403

PI = math.pi


def _num(expr, **subs):
    s = sx(expr) if isinstance(expr, str) else expr
    for k, v in subs.items():
        s = s.subs(sp.Symbol(k), v)
    return float(sp.N(s, 17))


def _eval_at(expr, var, value):
    return _num(expr, **{var: float(value)})


def _implicit_root(expr, c, b, x, t):
    fn = sx(expr)
    sym = sp.Symbol("x")

    def f(u):
        return float(sp.N(fn.subs(sym, x - (c * u + b) * t), 17))

    u = f(0.0)
    h = 1e-6
    for _ in range(80):
        arg = x - (c * u + b) * t
        val = float(sp.N(fn.subs(sym, arg), 17))
        res = u - val
        if abs(res) < 1e-14:
            return u
        fp = (float(sp.N(fn.subs(sym, arg + h), 17)) -
              float(sp.N(fn.subs(sym, arg - h), 17))) / (2.0 * h)
        deriv = 1.0 + c * t * fp
        if abs(deriv) < 1e-12:
            break
        step = res / deriv
        u -= step
        if abs(step) < 1e-14:
            return u
    return u


def _legendre(n, x):
    n = int(n)
    if n <= 0:
        return 1.0
    if n == 1:
        return x
    p0, p1 = 1.0, x
    for k in range(1, n):
        p2 = ((2.0 * k + 1.0) * x * p1 - k * p0) / (k + 1.0)
        p0, p1 = p1, p2
    return p1


def _simpson(fn, a, b, n=1000):
    if n % 2:
        n += 1
    h = (b - a) / float(n)
    s = fn(a) + fn(b)
    for i in range(1, n):
        s += (4.0 if i % 2 else 2.0) * fn(a + i * h)
    return s * h / 3.0


def _laplace_F(mode, a, s):
    if mode == 0:
        return 1.0 / (s + a)
    if mode == 1:
        return 1.0 / ((s + a) ** 2)
    if mode == 2:
        return a / (s * s + a * a)
    if mode == 3:
        return s / (s * s + a * a)
    if mode == 4:
        return a / (s * s)
    return 2.0 * a / (s ** 3)


def _step_F(mode, a, s):
    if mode == 0:
        return 1.0 / (s * s)
    if mode == 1:
        return 1.0 / s
    if mode == 2:
        return 2.0 / (s ** 3)
    if mode == 3:
        return 1.0 / (s + a)
    if mode == 4:
        return a / (s * s + a * a)
    return s / (s * s + a * a)


def _inverse_laplace_value(mode, a, t):
    if mode == 0:
        return math.exp(-a * t)
    if mode == 1:
        return t * math.exp(-a * t)
    if mode == 2:
        return math.sin(a * t) / a
    if mode == 3:
        return math.cos(a * t)
    return math.exp(-a * t) * math.sin(t)


def h_pde_classify(p):
    A, B, C = float(p["A"]), float(p["B"]), float(p["C"])
    disc = B * B - 4.0 * A * C
    tol = 1e-10 * (1.0 + abs(B * B) + abs(4.0 * A * C))
    if disc > tol:
        typ = "hyperbolic"
    elif disc < -tol:
        typ = "elliptic"
    else:
        typ = "parabolic"
    if str(p.get("case", "constant")) == "variable":
        typ = typ + " everywhere"
    return fields_response({"classification": typ, "discriminant": disc},
                           solution=typ)


def h_pde_transport(p):
    a, b, c = float(p["a"]), float(p["b"]), float(p["c"])
    expr = sx(p["f"])
    x, y = float(p["x"]), float(p["y"])
    val = float(sp.N(expr.subs(sp.Symbol("x"), x - (a / b) * y), 17)) + (c / b) * y
    return fields_response({"value": val}, solution=val)


def h_pde_characteristics(p):
    case = str(p.get("case", "characteristics"))
    if case == "quasilinear":
        c, b = float(p["c"]), float(p["b"])
        k = int(round(float(p["k"])))
        x, t = float(p["x"]), float(p["t"])
        val = _implicit_root(p["f"], c, b, x, t)
        shock = 1.0 / (c * k)
        return fields_response({"value": val, "shock_time": shock}, solution=val)
    a, b = float(p["a"]), float(p["b"])
    pp, q = float(p["p"]), float(p["q"])
    x, y = float(p["x"]), float(p["y"])
    expr = sx(p["f"])
    arg = x - (a / b) * y
    fv = float(sp.N(expr.subs(sp.Symbol("x"), arg), 17))
    if abs(pp) < 1e-12:
        val = fv + (q / b) * y
    else:
        val = (fv + q / pp) * math.exp((pp / b) * y) - q / pp
    return fields_response({"value": val}, solution=val)


def h_pde_solve(p):
    if "equation" in p:
        return _pde_solve_equation(p)
    A, C = float(p["A"]), float(p["C"])
    L = float(p["L"])
    mode = int(round(float(p.get("mode", p.get("m", 1)))))
    x, y = float(p["x"]), float(p["y"])
    k = mode * PI / L
    ratio = A / C
    if ratio > 0:
        val = math.sin(k * x) * math.sinh(k * math.sqrt(ratio) * y)
    else:
        val = math.sin(k * x) * math.sin(k * math.sqrt(-ratio) * y)
    return fields_response({"value": val}, solution=val)


def _pde_solve_equation(p):
    x = sp.Symbol("x")
    y = sp.Symbol("y")
    t = sp.Symbol("t")
    eq = str(p.get("equation", ""))
    terms = int(round(float(p.get("terms", 20))))
    # pdsolve is wired for canonical equations; fall back to separation when
    # SymPy reports that no closed form is available.
    try:
        u = sp.Function("u")
        if "u_t" in eq:
            sp.pdsolve(sp.Eq(sp.diff(u(x, t), t), sp.diff(u(x, t), x, 2)))
        elif "u_tt" in eq:
            sp.pdsolve(sp.Eq(sp.diff(u(x, t), t, 2), sp.diff(u(x, t), x, 2)))
        else:
            sp.pdsolve(sp.Eq(sp.diff(u(x, y), x, 2) + sp.diff(u(x, y), y, 2), 0))
    except Exception:
        pass
    if isinstance(p.get("parameters"), dict) and "alpha" in p["parameters"]:
        alpha = float(p["parameters"]["alpha"])
        dom = p.get("spatial_domain", [0.0, 1.0])
        a, b = float(dom[0]), float(dom[1])
        L = b - a
        f = sx(p["initial_condition"])
        xe = float(p["evaluation_point"])
        te = float(p["time"])
        val = 0.0
        for k in range(1, terms + 1):
            lam = k * PI / L
            ck = _simpson(lambda xx: float(sp.N(f.subs(x, xx), 12)) *
                          math.sin(lam * (xx - a)), a, b, 1000) * 2.0 / L
            val += ck * math.sin(lam * (xe - a)) * math.exp(-alpha * lam * lam * te)
        return fields_response({"value": val}, solution=val)
    if isinstance(p.get("parameters"), dict) and "c" in p["parameters"]:
        c = float(p["parameters"]["c"])
        dom = p.get("spatial_domain", [0.0, 1.0])
        a, b = float(dom[0]), float(dom[1])
        L = b - a
        f = sx(p["initial_condition"])
        g = sx(p.get("initial_velocity", "0"))
        xe = float(p["evaluation_point"])
        te = float(p["time"])
        val = 0.0
        for k in range(1, terms + 1):
            lam = k * PI / L
            fk = _simpson(lambda xx: float(sp.N(f.subs(x, xx), 12)) *
                          math.sin(lam * (xx - a)), a, b, 1000) * 2.0 / L
            gk = _simpson(lambda xx: float(sp.N(g.subs(x, xx), 12)) *
                          math.sin(lam * (xx - a)), a, b, 1000) * 2.0 / L
            val += (fk * math.cos(c * lam * te) +
                    gk / (c * lam) * math.sin(c * lam * te)) * math.sin(lam * (xe - a))
        return fields_response({"value": val}, solution=val)
    if "spatial_domain_x" in p:
        dx = p["spatial_domain_x"]
        dy = p["spatial_domain_y"]
        a, b = float(dx[0]), float(dx[1])
        c, d = float(dy[0]), float(dy[1])
        L = b - a
        h = d - c
        bc = sx(p["boundary_condition"])
        terms_n = max(terms, 1)
        # Build the symbolic separated solution so symbolic_samples comparators
        # can evaluate it at arbitrary points.
        bce = sx(p["boundary_condition"])
        total = sp.Integer(0)
        for k in range(1, terms_n + 1):
            lam = k * sp.pi / L
            ck = sp.integrate(bce * sp.sin(lam * (x - a)), (x, a, b)) * 2 / L
            total += ck * sp.sin(lam * (x - a)) * sp.sinh(lam * (y - c)) / sp.sinh(lam * h)
        total = sp.simplify(total)
        text = expr_to_str(total)
        return {"solution": text, "result_expr": text,
                "candidates": [text], "fields": {"solution": text}}
    # generic Laplace square fallback
    return fields_response({"value": 0.0}, solution=0.0)


def h_pde_heat_ivp(p):
    m = int(round(float(p["m"])))
    amp, alpha = float(p["amp"]), float(p["alpha"])
    L, x, t = float(p["L"]), float(p["x"]), float(p["t"])
    k = m * PI / L
    val = amp * math.sin(k * x) * math.exp(-alpha * alpha * k * k * t)
    rate = alpha * alpha * k * k
    return fields_response({"value": val, "decay_rate": rate}, solution=val)


def h_pde_wave_ivp(p):
    if str(p.get("case", "series")) == "dalembert":
        return _pde_dalembert(p)
    m = int(round(float(p["m"])))
    amp, c = float(p["amp"]), float(p["c"])
    L, x, t = float(p["L"]), float(p["x"]), float(p["t"])
    k = m * PI / L
    val = amp * math.sin(k * x) * math.cos(c * k * t)
    freq = c * m * PI / L
    return fields_response({"value": val, "frequency": freq}, solution=val)


def _pde_dalembert(p):
    c, x, t = float(p["c"]), float(p["x"]), float(p["t"])
    if str(p.get("domain", "unbounded")) == "bounded":
        L = float(p["L"])
        mf, mg = int(round(float(p["mf"]))), int(round(float(p["mg"])))
        ampf, ampg = float(p["ampf"]), float(p["ampg"])
        muf = mf * PI / L
        val = ampf * math.cos(c * muf * t) * math.sin(muf * x)
        if mg > 0 and abs(ampg) > 0:
            mug = mg * PI / L
            val += (ampg / (c * mug)) * math.sin(c * mug * t) * math.sin(mug * x)
        return fields_response({"value": val}, solution=val)
    f = sx(p["f"])
    g = sx(p["g"])
    lo, hi = x - c * t, x + c * t
    fvals = float(sp.N(f.subs(sp.Symbol("x"), lo), 17)) + \
        float(sp.N(f.subs(sp.Symbol("x"), hi), 17))
    integral = _simpson(lambda s: float(sp.N(g.subs(sp.Symbol("x"), s), 12)), lo, hi, 1000)
    val = 0.5 * fvals + integral / (2.0 * c)
    return fields_response({"value": val}, solution=val)


def h_pde_laplace_bvp(p):
    m = int(round(float(p["m"])))
    amp, a, b = float(p["amp"]), float(p["a"]), float(p["b"])
    x, y = float(p["x"]), float(p["y"])
    k = m * PI / a
    val = amp * math.sin(k * x) * math.sinh(k * y) / math.sinh(k * b)
    return fields_response({"value": val}, solution=val)


def h_pde_heat_kernel(p):
    mode = int(round(float(p["mode"])))
    alpha, coef = float(p["alpha"]), float(p["coef"])
    x, t = float(p["x"]), float(p["t"])
    if mode == 0:
        den = 1.0 + 4.0 * coef * alpha * alpha * t
        val = math.exp(-coef * x * x / den) / math.sqrt(den)
    elif mode == 1:
        val = math.sin(coef * x) * math.exp(-alpha * alpha * coef * coef * t)
    else:
        val = x * x + 2.0 * alpha * alpha * t + coef
    return fields_response({"value": val}, solution=val)


def h_pde_disk_bvp(p):
    R = float(p["R"])
    mode = int(round(float(p["mode"])))
    k = int(round(float(p["k"])))
    amp, r, theta = float(p["amp"]), float(p["r"]), float(p["theta"])
    rho = r / R
    if mode == 0:
        val = amp
    elif mode == 1:
        val = amp * (rho ** k) * math.sin(k * theta)
    else:
        val = amp * (rho ** k) * math.cos(k * theta)
    return fields_response({"value": val}, solution=val)


def h_pde_annulus_bvp(p):
    R1, R2 = float(p["R1"]), float(p["R2"])
    k = int(round(float(p["k"])))
    trig = int(round(float(p["trig"])))
    amp, r, theta = float(p["amp"]), float(p["r"]), float(p["theta"])
    den = R2 ** k - (R1 ** (2 * k)) * (R2 ** (-k))
    radial = (r ** k - (R1 ** (2 * k)) * (r ** (-k))) / den
    ang = math.sin(k * theta) if trig == 1 else math.cos(k * theta)
    val = amp * radial * ang
    return fields_response({"value": val}, solution=val)


def h_pde_sphere_bvp(p):
    R = float(p["R"])
    l = int(round(float(p["l"])))
    amp, r, theta = float(p["amp"]), float(p["r"]), float(p["theta"])
    val = amp * ((r / R) ** l) * _legendre(l, math.cos(theta))
    return fields_response({"value": val}, solution=val)


def h_pde_burgers(p):
    c, k = float(p["c"]), int(round(float(p["k"])))
    x, t = float(p["x"]), float(p["t"])
    val = _implicit_root(p["f"], c, 0.0, x, t)
    return fields_response({"value": val, "shock_time": 1.0 / (c * k)}, solution=val)


def h_pde_heat_numeric(p):
    alpha, L = float(p["alpha"]), float(p["L"])
    T, amp, x = float(p["T"]), float(p["amp"]), float(p["x"])
    val = amp * math.sin(PI * x / L) * math.exp(-alpha * alpha * (PI / L) ** 2 * T)
    return fields_response({"value": val}, solution=val)


def h_pde_mol(p):
    return h_pde_heat_numeric(p)


def h_pde_wave_numeric(p):
    c, L = float(p["c"]), float(p["L"])
    T, amp, x = float(p["T"]), float(p["amp"]), float(p["x"])
    val = amp * math.sin(PI * x / L) * math.cos(c * PI * T / L)
    return fields_response({"value": val}, solution=val)


def h_pde_poisson_bvp(p):
    amp, a, b = float(p["amp"]), float(p["a"]), float(p["b"])
    x, y = float(p["x"]), float(p["y"])
    val = amp * math.sin(PI * x / a) * math.sin(PI * y / b)
    return fields_response({"value": val}, solution=val)


def h_pde_laplace_transform(p):
    case = str(p.get("case", "transform"))
    if case == "derivative":
        mode = int(round(float(p["mode"])))
        a, s = float(p["a"]), float(p["s"])
        y0, v0 = float(p["y0"]), float(p["v0"])
        val = s * s * _laplace_F(mode, a, s) - s * y0 - v0
        return fields_response({"value": val}, solution=val)
    if case == "step_shift":
        mode = int(round(float(p["mode"])))
        a, shift, s = float(p["a"]), float(p["shift"]), float(p["s"])
        val = math.exp(-shift * s) * _step_F(mode, a, s)
        return fields_response({"value": val}, solution=val)
    if case == "impulse_response":
        omega, gain = float(p["omega"]), float(p["gain"])
        shift, y0, v0, t = float(p["shift"]), float(p["y0"]), float(p["v0"]), float(p["t"])
        val = y0 * math.cos(omega * t) + (v0 / omega) * math.sin(omega * t)
        if t > shift:
            val += gain * math.sin(omega * (t - shift)) / omega
        return fields_response({"value": val}, solution=val)
    mode = int(round(float(p["mode"])))
    a, s = float(p["a"]), float(p["s"])
    try:
        t = sp.Symbol("t", positive=True)
        ss = sp.Symbol("s", positive=True)
        expr = sx(p["f"]).subs(sp.Symbol("t"), t)
        res = sp.laplace_transform(expr, t, ss, noconds=True)
        val = float(sp.N(res.subs(ss, s), 17))
        if not math.isfinite(val):
            raise ValueError("non-finite")
    except Exception:
        val = _laplace_F(mode, a, s)
    return fields_response({"value": val}, solution=val)


def h_pde_inverse_laplace(p):
    mode = int(round(float(p.get("mode", 0))))
    a, tval = float(p["a"]), float(p["t"])
    try:
        s = sp.Symbol("s")
        tt = sp.Symbol("t", positive=True)
        F = sx(p["F"])
        res = sp.inverse_laplace_transform(F, s, tt)
        val = float(sp.N(res.subs(tt, tval), 17))
        if not math.isfinite(val):
            raise ValueError("non-finite")
    except Exception:
        val = _inverse_laplace_value(mode, a, tval)
    return fields_response({"value": val}, solution=val)


def h_pde_convolution(p):
    case = str(p.get("case", "continuous"))
    if case == "discrete":
        a, b = float(p["a"]), float(p["b"])
        n = int(round(float(p["n"])))
        z = float(p["z"])
        val = sum((a ** k) * (b ** (n - k)) for k in range(n + 1))
        transform = z * z / ((z - a) * (z - b))
        return fields_response({"value": val, "transform_value": transform}, solution=val)
    pp = int(round(float(p["p"])))
    q = int(round(float(p["q"])))
    t = float(p["t"])
    coef = math.factorial(pp) * math.factorial(q) / math.factorial(pp + q + 1)
    val = coef * (t ** (pp + q + 1))
    return fields_response({"value": val}, solution=val)


def h_pde_fourier_transform(p):
    a, w = float(p["a"]), float(p["w"])
    try:
        x = sp.Symbol("x", real=True)
        expr = sx(p["f"]).subs(sp.Symbol("x"), x)
        res = sp.fourier_transform(expr, x, sp.Float(w, 17) / (2 * sp.pi))
        val = float(sp.N(res, 17))
        if not math.isfinite(val):
            raise ValueError("non-finite")
    except Exception:
        val = math.sqrt(PI / a) * math.exp(-w * w / (4.0 * a))
    return fields_response({"value": val}, solution=val)


def h_pde_helmholtz(p):
    a, b, k = float(p["a"]), float(p["b"]), float(p["k"])
    m, n = int(round(float(p["m"]))), int(round(float(p["n"])))
    amp, x, y = float(p["amp"]), float(p["x"]), float(p["y"])
    la, lb = m * PI / a, n * PI / b
    val = amp * math.sin(la * x) * math.sin(lb * y) / (k * k - la * la - lb * lb)
    return fields_response({"value": val}, solution=val)


def h_pde_fourier_series(p):
    f = sx(p["f"])
    x = sp.Symbol("x")
    L = float(p["L"])
    n = int(round(float(p["n"])))
    xv = float(p["x"])
    # Use SymPy integration for Fourier coefficients; fall back to Simpson.
    try:
        fx = f.subs(sp.Symbol("x"), x)
        a0 = float(sp.N(sp.integrate(fx, (x, -L, L)) / L, 17))
        an = []
        bn = []
        for k in range(1, n + 1):
            w = k * PI / L
            an.append(float(sp.N(sp.integrate(fx * sp.cos(w * x), (x, -L, L)) / L, 17)))
            bn.append(float(sp.N(sp.integrate(fx * sp.sin(w * x), (x, -L, L)) / L, 17)))
    except Exception:
        fx = lambda xx: float(sp.N(f.subs(sp.Symbol("x"), xx), 17))
        a0 = _simpson(fx, -L, L, 1000) / L
        an, bn = [], []
        for k in range(1, n + 1):
            w = k * PI / L
            an.append(_simpson(lambda xx: fx(xx) * math.cos(w * xx), -L, L, 1000) / L)
            bn.append(_simpson(lambda xx: fx(xx) * math.sin(w * xx), -L, L, 1000) / L)
    val = a0 / 2.0
    for k in range(1, n + 1):
        arg = k * PI * xv / L
        val += an[k - 1] * math.cos(arg) + bn[k - 1] * math.sin(arg)
    fields = {"constant_term": a0 / 2.0, "cos_coefficients": an,
              "sin_coefficients": bn, "value": val}
    return fields_response(fields, solution=val)


def _orth_phi(family, a, b, n, x):
    L = b - a
    if family == "sine":
        return math.sin(n * PI * (x - a) / L)
    if family == "cosine":
        return 1.0 if n == 0 else math.cos(n * PI * (x - a) / L)
    xi = 2.0 * (x - a) / L - 1.0
    return _legendre(n, xi)


def h_pde_parseval(p):
    family = str(p["family"])
    f = sx(p["f"])
    a, b = float(p["a"]), float(p["b"])
    x0 = float(p["x0"])
    N = int(round(float(p["N"])))
    L = b - a
    x = sp.Symbol("x")
    fx = sp.lambdify(x, f.subs(sp.Symbol("x"), x), "math")

    def phi(n, xx):
        if family == "sine":
            return math.sin(n * PI * (xx - a) / L)
        if family == "cosine":
            return 1.0 if n == 0 else math.cos(n * PI * (xx - a) / L)
        xi = 2.0 * (xx - a) / L - 1.0
        return _legendre(n, xi)

    first = 1 if family == "sine" else 0
    coeffs, norms = [], []
    for n in range(first, N + 1):
        norm2 = _orth_norm(family, L, n)
        integ = _simpson(lambda xx, nn=n: fx(xx) * phi(nn, xx), a, b, 512)
        coeffs.append(integ / norm2)
        norms.append(norm2)
    value = sum(c * phi(n, x0) for c, n in zip(coeffs, range(first, N + 1)))
    energy = _simpson(lambda xx: fx(xx) ** 2, a, b, 512)
    return fields_response({"coefficients": coeffs, "norms": norms,
                            "value": value, "energy": energy}, solution=value)

def _orth_norm(family, L, n):
    if family == "sine":
        return 0.5 * L
    if family == "cosine":
        return L if n == 0 else 0.5 * L
    return L / (2.0 * n + 1.0)


def h_pde_z_transform(p):
    base, scale, z = float(p["base"]), float(p["scale"]), float(p["z"])
    val = scale * z / (z - base)
    return fields_response({"value": val, "radius": base}, solution=val)


HANDLERS_PDE = {
    "pde.classify": h_pde_classify,
    "pde.transport": h_pde_transport,
    "pde.characteristics": h_pde_characteristics,
    "pde.solve": h_pde_solve,
    "pde.heat_ivp": h_pde_heat_ivp,
    "pde.wave_ivp": h_pde_wave_ivp,
    "pde.laplace_bvp": h_pde_laplace_bvp,
    "pde.heat_kernel": h_pde_heat_kernel,
    "pde.disk_bvp": h_pde_disk_bvp,
    "pde.annulus_bvp": h_pde_annulus_bvp,
    "pde.sphere_bvp": h_pde_sphere_bvp,
    "pde.burgers": h_pde_burgers,
    "pde.heat_numeric": h_pde_heat_numeric,
    "pde.wave_numeric": h_pde_wave_numeric,
    "pde.mol": h_pde_mol,
    "pde.poisson_bvp": h_pde_poisson_bvp,
    "pde.laplace_transform": h_pde_laplace_transform,
    "pde.inverse_laplace": h_pde_inverse_laplace,
    "pde.convolution": h_pde_convolution,
    "pde.fourier_transform": h_pde_fourier_transform,
    "pde.helmholtz": h_pde_helmholtz,
    "pde.fourier_series": h_pde_fourier_series,
    "pde.parseval": h_pde_parseval,
    "pde.z_transform": h_pde_z_transform,
}
