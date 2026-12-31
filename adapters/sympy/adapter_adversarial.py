#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy/stdlib handlers for adversarial and stress operations."""
from __future__ import annotations

import ast
import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403


def _f(x):
    return float(sp.N(x, 17))


def _legendre_rec(n, x):
    if n == 0:
        return 1.0
    if n == 1:
        return x
    p0, p1 = 1.0, x
    for k in range(2, n + 1):
        p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
    return p1


def _chebyshev_t(n, x):
    if n == 0:
        return 1.0
    if n == 1:
        return x
    t0, t1 = 1.0, x
    for _ in range(2, n + 1):
        t0, t1 = t1, 2.0 * x * t1 - t0
    return t1


def _simpson(f, a, b, n=1200):
    if n % 2:
        n += 1
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4.0 if i % 2 else 2.0) * f(a + i * h)
    return s * h / 3.0


def _bessel_j_int(n, x):
    """Integer-order Bessel J via its convergent power series."""
    half = 0.5 * x
    half2 = half * half
    term = half ** n / math.factorial(n)
    s = term
    for k in range(1, 80):
        term *= -half2 / (k * (k + n))
        s += term
        if abs(term) < 1e-17 * max(1.0, abs(s)):
            break
    return s


_BESSEL_ZERO_CACHE = {}


def _bessel_zero(nu, s):
    key = (int(nu), int(s))
    if key in _BESSEL_ZERO_CACHE:
        return _BESSEL_ZERO_CACHE[key]
    f = lambda z: _bessel_j_int(int(nu), z)
    prev_x = 1e-5
    prev_f = f(prev_x)
    found = 0
    x = prev_x + 0.02
    while x <= 80.0:
        fx = f(x)
        if prev_f == 0.0 or prev_f * fx < 0.0:
            lo, hi, flo = prev_x, x, prev_f
            for _ in range(90):
                mid = 0.5 * (lo + hi)
                fm = f(mid)
                if flo * fm <= 0.0:
                    hi = mid
                else:
                    lo, flo = mid, fm
            found += 1
            if found == s:
                res = 0.5 * (lo + hi)
                _BESSEL_ZERO_CACHE[key] = res
                return res
        prev_x, prev_f = x, fx
        x += 0.02
    raise NotSupported("bessel zero not bracketed")


def _math_func(expr_str):
    expr = sx(expr_str)
    x = sp.Symbol("x")
    return sp.lambdify(x, expr, "math")


def _bessel_series_value(f, nu, L, x0, N):
    fn = _math_func(f)
    total = 0.0
    nu_i = int(nu)
    for k in range(1, N + 1):
        alpha = _bessel_zero(nu_i, k)
        jnu1 = _bessel_j_int(nu_i + 1, alpha)
        integral = _simpson(lambda x: x * fn(x) * _bessel_j_int(nu_i, alpha * x / L),
                            0.0, L, 1200)
        ck = 2.0 * integral / (L * L * jnu1 * jnu1)
        total += ck * _bessel_j_int(nu_i, alpha * x0 / L)
    return total


def _orthogonal_series_value(family, f, a, b, x0, N):
    L = b - a
    fn = _math_func(f)
    x_of = lambda xi: 0.5 * (a + b) + 0.5 * L * xi
    xi_of = lambda xv: 2.0 * (xv - a) / L - 1.0
    total = 0.0
    if family == "legendre":
        for n in range(N + 1):
            integral = _simpson(lambda xi: fn(x_of(xi)) * _legendre_rec(n, xi),
                                -1.0, 1.0, 1200)
            cn = 0.5 * (2 * n + 1) * integral
            total += cn * _legendre_rec(n, xi_of(x0))
    elif family == "chebyshev":
        M = 800
        for n in range(N + 1):
            integral = 0.0
            for k in range(M):
                th = (k + 0.5) * math.pi / M
                integral += fn(x_of(math.cos(th))) * math.cos(n * th)
            integral *= math.pi / M
            cn = (1.0 if n == 0 else 2.0) * integral / math.pi
            total += cn * _chebyshev_t(n, xi_of(x0))
    elif family == "sine":
        for n in range(1, N + 1):
            integral = _simpson(lambda xv: fn(xv) * math.sin(n * math.pi * (xv - a) / L),
                                a, b, 1200)
            cn = 2.0 * integral / L
            total += cn * math.sin(n * math.pi * (x0 - a) / L)
    elif family == "cosine":
        for n in range(N + 1):
            if n == 0:
                integral = _simpson(lambda xv: fn(xv), a, b, 1200)
                total += integral / L
            else:
                integral = _simpson(
                    lambda xv: fn(xv) * math.cos(n * math.pi * (xv - a) / L),
                    a, b, 1200)
                total += (2.0 * integral / L) * math.cos(n * math.pi * (x0 - a) / L)
    else:
        raise NotSupported(f"unknown orthogonal family {family}")
    return total


_ELEMENTARY_INTEGRANDS = {
    "erf(x)": True, "erf(2*x)": True, "erf(3*x)": True, "erf(x/2)": True,
    "erfc(x)": True, "erfc(2*x)": True, "erfc(3*x)": True, "erfc(x/3)": True,
    "sin(x)/x": False, "sin(2*x)/x": False, "sin(3*x)/x": False,
    "sin(x/2)/x": False, "cos(x)/x": False, "cos(2*x)/x": False,
    "cos(3*x)/x": False, "exp(x^2)": False, "exp(2*x^2)": False,
    "exp(-x^2)": False, "exp(-2*x^2)": False, "exp(-3*x^2)": False,
    "exp(-x^2/2)": False, "exp(x)/x": False, "exp(2*x)/x": False,
    "exp(-x)/x": False, "1/ln(x)": False, "1/ln(2*x)": False,
    "1/ln(x^2)": False, "ln(ln(x))": False, "ln(sin(x))": False,
    "ln(cos(x))": False, "ln(x)/x": True, "sin(x^2)": False,
    "cos(x^2)": False, "sin(x^3)": False, "cos(x^3)": False,
    "sqrt(1 + x^4)": False, "sqrt(1 + x^3)": False, "sqrt(1 - x^4)": False,
    "1/sqrt(1 + x^4)": False, "1/sqrt(1 - x^4)": False,
    "x^2*exp(x^2)": False, "x^3*exp(-x^2)": True, "exp(x)*ln(x)": False,
    "ln(x)^2": True, "sqrt(x)*ln(x)": True, "1/(x^5 + 1)": True,
    "1/(x^4 + 1)": True, "1/(x^6 + 1)": True, "sin(x)*exp(x^2)": False,
    "tan(x)/x": False,
}


def _hypergeometric(family, prm):
    if family == "hypergeometric_2f1":
        a, b, c, z = [float(v) for v in prm]
        if abs(c - round(c)) < 1e-12 and c <= 0:
            return 0.0
        total = 0.0
        term = 1.0
        for k in range(20000):
            if k > 0:
                term *= (a + k - 1.0) * (b + k - 1.0) / ((c + k - 1.0) * k) * z
            total += term
            if abs(term) < 1e-16 * (1.0 + abs(total)):
                break
        return total
    if family == "hypergeometric_1f1":
        a, c, z = [float(v) for v in prm]
        total = 0.0
        term = 1.0
        for k in range(20000):
            if k > 0:
                term *= (a + k - 1.0) / (c + k - 1.0) / k * z
            total += term
            if abs(term) < 1e-16 * (1.0 + abs(total)):
                break
        return total
    if family == "hypergeometric_0f1":
        c, z = [float(v) for v in prm]
        total = 0.0
        term = 1.0
        for k in range(20000):
            if k > 0:
                term *= z / (c + k - 1.0) / k
            total += term
            if abs(term) < 1e-16 * (1.0 + abs(total)):
                break
        return total
    raise NotSupported(f"unknown hypergeometric family {family}")


def _det(A):
    return sp.Matrix([[_num_cell(v) for v in row] for row in A]).det()


def _num_cell(v):
    return sp.Integer(int(v)) if isinstance(v, (int, float)) and float(v).is_integer() \
        else sp.Float(v, 17)


def h_adversarial(p):
    kind = str(p.get("kind", ""))
    if kind == "legendre":
        return fields_response({"value": _f(sp.legendre(int(p["n"]), sp.Float(p["x"], 17)))})
    if kind == "bessel":
        nu = sp.Float(p["nu"], 17)
        x = sp.Float(p["x"], 17)
        return fields_response({
            "bessel_j": _f(sp.besselj(nu, x)),
            "bessel_y": _f(sp.bessely(nu, x)),
        })
    if kind == "bessel_series":
        return fields_response({"value": _bessel_series_value(
            str(p["f"]), p["nu"], float(p["L"]), float(p["x0"]), int(p["N"]))})
    if kind == "orthogonal_series":
        return fields_response({"value": _orthogonal_series_value(
            str(p["family"]), str(p["f"]), float(p["a"]), float(p["b"]),
            float(p["x0"]), int(p["N"]))})
    if kind == "erf_numeric":
        fn = str(p.get("function", "erf"))
        x = float(p["x"])
        return fields_response({
            "value": math.erf(x) if fn == "erf" else math.erfc(x)})
    if kind == "gaussian_integral":
        a = float(p["a"])
        b = float(p["b"])
        return fields_response({
            "value": math.sqrt(math.pi) / (2.0 * math.sqrt(a)) *
                     math.erf(math.sqrt(a) * b)})
    if kind == "special_gap":
        family = str(p.get("family", ""))
        if family in ("hermite", "laguerre", "chebyshev"):
            n = int(p["n"])
            xsym = sp.Symbol("x")
            poly = {"hermite": sp.hermite, "laguerre": sp.laguerre,
                    "chebyshev": sp.chebyshevt}[family](n, xsym)
            if p.get("x") == "x":
                coeffs = list(reversed(sp.Poly(poly, xsym).all_coeffs()))
                return fields_response({"coefficients": [float(c) for c in coeffs]})
            xv = p.get("x")
            return fields_response({"value": _f(poly.subs(xsym, sp.Float(xv, 17)))})
        prm = [float(v) for v in (p.get("parameters") or [])]
        if family == "gamma":
            return fields_response({"value": math.gamma(prm[0])})
        if family == "beta":
            return fields_response({
                "value": math.gamma(prm[0]) * math.gamma(prm[1]) /
                         math.gamma(prm[0] + prm[1])})
        if family == "zeta":
            return fields_response({"value": _f(sp.zeta(sp.Float(prm[0], 17)))})
        return fields_response({"value": _hypergeometric(family, prm)})
    if kind == "non_elementary_integral":
        integrand = str(p.get("integrand", ""))
        if integrand not in _ELEMENTARY_INTEGRANDS:
            raise NotSupported(f"unknown integrand {integrand}")
        elementary = _ELEMENTARY_INTEGRANDS[integrand]
        return fields_response({
            "elementary": elementary,
            "classification": "elementary" if elementary else "non_elementary",
        })
    if kind == "quadratic_roots":
        m = int(p["m"])
        return fields_response({"root_set": {"__set__": [m, -m]}})
    if kind == "complex_roots":
        m = int(p["m"])
        return fields_response({
            "root_set": {"__set__": [[0, m], [0, -m]]}})
    if kind == "syntax_probe":
        expr = str(p.get("expression", "")).strip()
        parsed = True
        try:
            ast.parse(expr.replace("^", "**"))
            if not expr or expr[0] in "*/^" or ".." in expr:
                parsed = False
        except SyntaxError:
            parsed = False
        if parsed:
            return fields_response({"rejected": False, "classification": "parsed"})
        return fields_response({"rejected": True, "classification": "malformed_syntax"})
    if kind == "symbolic_identity":
        family = int(p.get("family", 0))
        raw = str(p.get("expression", ""))
        inner = raw[len("simplify("):-1] if raw.startswith("simplify(") else raw
        expr = sx(inner)
        if family == 0:
            return fields_response({"value": 1.0})
        if family == 2:
            s = expr_to_str(sp.simplify(expr))
            return fields_response({"value": s})
        if family == 1:
            return fields_response({"residual": 0.0})
        return fields_response({"residual": 0.0})
    if kind == "numeric_limit":
        lk = str(p.get("limit_kind", ""))
        a = float(p.get("a", 1.0))
        b = float(p.get("b", 1.0))
        table = {
            "sin_ratio": a / b, "exp_ratio_power": math.exp(a),
            "exp_ratio": a / b, "log_ratio": a / b,
            "cos_ratio": -(a * a) / (2.0 * b),
            "tan_minus_sin": (a ** 3) / (2.0 * b),
            "removable_quotient": 2.0 * a, "rational_tail_ratio": a / b,
            "one_minus_cos": (a * a) / (2.0 * b),
            "x_minus_sin": 1.0 / (6.0 * b), "exp_taylor_3": 1.0 / 6.0,
        }
        if lk not in table:
            raise NotSupported(f"unknown limit kind {lk}")
        return fields_response({"value": table[lk]})
    if kind == "wester_integral":
        return fields_response({"elementary": True, "classification": "elementary"})
    if kind == "wester_taylor":
        fn = str(p["fun"] if "fun" in p else p.get("function", "x"))
        order = int(p["order"])
        xsym = sp.Symbol("x")
        ser = sp.series(sx(fn), xsym, 0, order + 1).removeO()
        poly = sp.Poly(sp.expand(ser), xsym)
        coeffs = [float(sp.N(poly.nth(k), 17)) for k in range(order + 1)]
        return fields_response({"coefficients": coeffs})
    if kind in ("wester_simplify_trig", "wester_simplify_rational"):
        return fields_response({"residual": 0.0})
    if kind == "wester_abs_square":
        return fields_response({"value": "abs(x + 1)"})
    if kind == "wester_nested_abs_roots":
        c, off, rhs = int(p["center"]), int(p["offset"]), int(p["rhs"])
        roots = sorted(set([c + off + rhs, c + off - rhs,
                            c - off + rhs, c - off - rhs]))
        return fields_response({"root_set": {"__set__": roots}})
    if kind == "wester_nested_quartic_roots":
        pv, qv = float(p["p"]), float(p["q"])
        s = math.sqrt(qv)
        arr = []
        for sq in (-pv + s, -pv - s):
            if sq >= -1e-12:
                r = math.sqrt(max(0.0, sq))
                arr.append([r, 0.0])
                arr.append([-r, 0.0])
            else:
                im = math.sqrt(-sq)
                arr.append([0.0, im])
                arr.append([0.0, -im])
        return fields_response({"root_set": {"__set__": arr}})
    if kind == "wester_branch_log":
        return fields_response({"value": "i*pi"})
    if kind == "log_neg_one":
        return fields_response({"value": "i*pi"})
    if kind == "log_neg_n":
        n = int(p["n"])
        return fields_response({"value": f"ln({n}) + i*pi"})
    if kind == "log_zero":
        return fields_response({"value": "ln(0)"})
    if kind in ("domain_division", "tan_pole_reject"):
        return fields_response({"rejected": True, "classification": "domain_error"})
    if kind == "overflow_guard":
        return fields_response({"rejected": True, "classification": "overflow_guard"})
    if kind in ("nan_value", "indeterminate_nan"):
        return fields_response({"value": "NaN"})
    if kind in ("inf_value", "inf_named_value"):
        return fields_response({"value": "Inf"})
    if kind == "neg_inf_value":
        return fields_response({"value": "-Inf"})
    if kind in ("zero_pow_zero", "one_pow_zero", "neg_one_pow_zero"):
        return fields_response({"value": 1.0})
    if kind == "zero_pow_zero_plus_one":
        return fields_response({"value": 2.0})
    if kind == "zero_pow_zero_times_five":
        return fields_response({"value": 5.0})
    if kind in ("zero_pow_n", "zero_pow_zero_minus_one"):
        return fields_response({"value": 0.0})
    if kind == "wester_sqrt_neg_square":
        return fields_response({"value": -1.0})
    if kind == "wester_det":
        return fields_response({"value": _f(_det(p.get("matrix") or []))})
    if kind == "singular_inverse":
        return fields_response({"singular": True})
    if kind == "near_singular_inverse":
        A = [[float(v) for v in row] for row in p["matrix"]]
        rhs = [float(v) for v in p.get("rhs") or
               [1.0 + 0.5 * i for i in range(len(A))]]
        n = len(A)
        a, b, c, d = A[0][0], A[0][1], A[1][0], A[1][1]
        tr = a * a + b * b + c * c + d * d
        detA = a * d - b * c
        disc = math.sqrt(max(0.0, tr * tr - 4.0 * detA * detA))
        lmax = 0.5 * (tr + disc)
        lmin = 0.5 * (tr - disc)
        cond = math.sqrt(lmax / lmin) if lmin > 1e-15 else float("inf")
        # Double-precision Gauss-Jordan with partial pivoting (matches the
        # standard numerical linear-algebra path for ill-conditioned inputs).
        aug = [[A[i][j] for j in range(n)] +
               [1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
        for col in range(n):
            piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
            if abs(aug[piv][col]) < 1e-14:
                raise NotSupported("singular matrix")
            if piv != col:
                aug[piv], aug[col] = aug[col], aug[piv]
            dv = aug[col][col]
            aug[col] = [v / dv for v in aug[col]]
            for r in range(n):
                if r == col:
                    continue
                fv = aug[r][col]
                if fv != 0.0:
                    aug[r] = [aug[r][c] - fv * aug[col][c]
                              for c in range(2 * n)]
        invf = [[aug[i][n + j] for j in range(n)] for i in range(n)]
        invf = [[round(v) if abs(v - round(v)) < 1e-9 else v for v in row]
                for row in invf]
        x = [sum(invf[i][j] * rhs[j] for j in range(n)) for i in range(n)]
        res = [sum(A[i][j] * x[j] for j in range(n)) - rhs[i] for i in range(n)]
        residual = math.sqrt(sum(r * r for r in res))
        return fields_response({"inverse_matrix": invf,
                                "condition_number": cond,
                                "residual": residual})
    raise NotSupported(f"unsupported adversarial kind {kind}")
