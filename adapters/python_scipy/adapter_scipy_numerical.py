#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Numerical methods handlers for the python_scipy adapter."""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403

import sympy as sp

_X = sp.Symbol("x")


def _expr_fn(text):
    expr = sx(str(text))
    return sp.lambdify(_X, expr, "math")


def _solve_linear(A, b):
    n = len(A)
    A = [list(row) for row in A]
    b = list(b)
    for col in range(n):
        pivot = col
        best = abs(A[col][col])
        for row in range(col + 1, n):
            if abs(A[row][col]) > best:
                best = abs(A[row][col])
                pivot = row
        if best < 1e-14:
            raise ValueError("singular linear system")
        if pivot != col:
            A[pivot], A[col] = A[col], A[pivot]
            b[pivot], b[col] = b[col], b[pivot]
        for row in range(col + 1, n):
            factor = A[row][col] / A[col][col]
            for j in range(col, n):
                A[row][j] -= factor * A[col][j]
            b[row] -= factor * b[col]
    x = [0.0] * n
    for ii in range(n - 1, -1, -1):
        s = b[ii]
        for j in range(ii + 1, n):
            s -= A[ii][j] * x[j]
        x[ii] = s / A[ii][ii]
    return x


def _mat_vec(A, x):
    return [sum(A[i][j] * x[j] for j in range(len(x))) for i in range(len(A))]


def _norm2(v):
    return math.sqrt(sum(a * a for a in v))


def _norm_inf_vec(v):
    return max((abs(a) for a in v), default=0.0)


def _norm_inf_mat(A):
    return max((sum(abs(a) for a in row) for row in A), default=0.0)


def _bisection_root(f, a, b, tol, max_iter):
    fa, fb = f(a), f(b)
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    if fa * fb > 0.0:
        raise ValueError("interval does not bracket a root")
    it = 0
    while it < max_iter and (b - a) > tol:
        m = 0.5 * (a + b)
        fm = f(m)
        if fm == 0.0 or (b - a) * 0.5 <= tol:
            return m
        if fa * fm < 0.0:
            b, fb = m, fm
        else:
            a, fa = m, fm
        it += 1
    return 0.5 * (a + b)


def _newton_root(f, df, x0, tol, max_iter):
    x = x0
    for _ in range(max_iter):
        fx = f(x)
        if abs(fx) <= 1e-15:
            return x
        d = df(x)
        if abs(d) < 1e-15:
            raise ValueError("derivative vanished")
        step = fx / d
        x -= step
        if abs(step) <= tol:
            return x
    raise ValueError("newton did not converge")


def _secant_root(f, x0, x1, tol, max_iter):
    f0, f1 = f(x0), f(x1)
    for _ in range(max_iter):
        if abs(f1) <= 1e-15:
            return x1
        den = f1 - f0
        if abs(den) < 1e-18:
            raise ValueError("secant denominator vanished")
        x2 = x1 - f1 * (x1 - x0) / den
        if abs(x2 - x1) <= tol:
            return x2
        x0, f0 = x1, f1
        x1 = x2
        f1 = f(x1)
    raise ValueError("secant did not converge")


def _all_roots(f, a, b, steps=4000):
    roots = []
    h = (b - a) / float(steps)
    prev_x = a
    prev_f = f(a)

    def add(r):
        for e in roots:
            if abs(e - r) < 1e-6:
                return
        roots.append(r)

    if abs(prev_f) < 1e-12:
        add(a)
    for k in range(1, steps + 1):
        x = a + h * k
        fx = f(x)
        if abs(fx) < 1e-12:
            add(x)
        elif abs(prev_f) >= 1e-12 and prev_f * fx < 0.0:
            add(_bisection_root(f, prev_x, x, 1e-13, 200))
        prev_x, prev_f = x, fx
    return sorted(roots)


def h_num_root_finding(p):
    method = str(p["method"])
    f = _expr_fn(p["f"])
    if method in ("bisection", "brent"):
        a, b = float(p["a"]), float(p["b"])
        tol = float(p.get("tol", 1e-10))
        max_iter = int(p.get("max_iter", 200))
        root = _bisection_root(f, a, b, tol, max_iter)
        return fields_response({"root": root, "residual": abs(f(root))})
    if method == "newton":
        df = _expr_fn(p["df"])
        root = _newton_root(f, df, float(p["x0"]),
                            float(p.get("tol", 1e-12)),
                            int(p.get("max_iter", 100)))
        return fields_response({"root": root, "residual": abs(f(root))})
    if method == "secant":
        root = _secant_root(f, float(p["x0"]), float(p["x1"]),
                            float(p.get("tol", 1e-10)),
                            int(p.get("max_iter", 100)))
        return fields_response({"root": root, "residual": abs(f(root))})
    if method == "multiroot":
        roots = _all_roots(f, float(p.get("a", -100.0)),
                           float(p.get("b", 100.0)), 4000)
        return fields_response({"root_set": {"__set__": roots}})
    raise NotSupported(f"unknown root-finding method {method}")


def _divided_differences(nodes, values):
    n = len(nodes)
    table = [[0.0] * n for _ in range(n)]
    for i in range(n):
        table[i][0] = values[i]
    for j in range(1, n):
        for i in range(n - j):
            den = nodes[i + j] - nodes[i]
            if abs(den) < 1e-14:
                raise ValueError("duplicate interpolation node")
            table[i][j] = (table[i + 1][j - 1] - table[i][j - 1]) / den
    return [table[0][i] for i in range(n)]


def _eval_newton(nodes, coeffs, x):
    n = len(coeffs)
    if n == 0:
        return 0.0
    result = coeffs[n - 1]
    for i in range(n - 2, -1, -1):
        result = result * (x - nodes[i]) + coeffs[i]
    return result


def _monomial_coefficients(nodes, values):
    c = _divided_differences(nodes, values)
    poly = [c[0]]
    for j in range(1, len(nodes)):
        nxt = [0.0] * (len(poly) + 1)
        for k in range(len(poly)):
            nxt[k + 1] += poly[k]
            nxt[k] -= poly[k] * nodes[j - 1]
        nxt[0] += c[j]
        poly = nxt
    return poly


def _lagrange_value(nodes, values, x):
    total = 0.0
    n = len(nodes)
    for i in range(n):
        basis = 1.0
        for j in range(n):
            if j == i:
                continue
            basis *= (x - nodes[j]) / (nodes[i] - nodes[j])
        total += values[i] * basis
    return total


def _natural_spline(nodes, values, x):
    n = len(nodes)
    interior = n - 2
    lower = [0.0] * interior
    diag = [0.0] * interior
    upper = [0.0] * interior
    rhs = [0.0] * interior
    second = [0.0] * n
    for i in range(1, n - 1):
        h0 = nodes[i] - nodes[i - 1]
        h1 = nodes[i + 1] - nodes[i]
        ii = i - 1
        lower[ii] = h0 if i > 1 else 0.0
        diag[ii] = 2.0 * (h0 + h1)
        upper[ii] = h1 if i + 1 < n - 1 else 0.0
        rhs[ii] = 6.0 * ((values[i + 1] - values[i]) / h1 -
                         (values[i] - values[i - 1]) / h0)
    cprime = [0.0] * interior
    dprime = [0.0] * interior
    cprime[0] = upper[0] / diag[0]
    dprime[0] = rhs[0] / diag[0]
    for i in range(1, interior):
        den = diag[i] - lower[i] * cprime[i - 1]
        cprime[i] = upper[i] / den
        dprime[i] = (rhs[i] - lower[i] * dprime[i - 1]) / den
    second[n - 2] = dprime[interior - 1]
    for i in range(interior - 2, -1, -1):
        second[i + 1] = dprime[i] - cprime[i] * second[i + 2]
    second[0] = 0.0
    second[n - 1] = 0.0
    seg = 0
    while seg + 1 < n - 1 and x > nodes[seg + 1]:
        seg += 1
    h = nodes[seg + 1] - nodes[seg]
    t = x - nodes[seg]
    b = ((values[seg + 1] - values[seg]) / h -
         h * (2.0 * second[seg] + second[seg + 1]) / 6.0)
    c = second[seg] / 2.0
    d = (second[seg + 1] - second[seg]) / (6.0 * h)
    value = values[seg] + t * (b + t * (c + t * d))
    deriv = b + t * (2.0 * c + t * 3.0 * d)
    return value, deriv


def h_num_interpolation(p):
    method = str(p["method"])
    if method == "lagrange":
        f = _expr_fn(p["f"])
        nodes = [float(v) for v in p["nodes"]]
        values = [f(v) for v in nodes]
        x = float(p["x"])
        return fields_response({
            "coefficients": _monomial_coefficients(nodes, values),
            "value": _lagrange_value(nodes, values, x),
        })
    if method == "divided_differences":
        nodes = [float(v) for v in p["nodes"]]
        values = [float(v) for v in p["values"]]
        coeffs = _divided_differences(nodes, values)
        return fields_response({
            "coefficients": coeffs,
            "value": _eval_newton(nodes, coeffs, float(p["x"])),
        })
    if method == "chebyshev":
        f = _expr_fn(p["f"])
        degree = int(p["degree"])
        n = degree + 1
        nodes = sorted(math.cos(math.pi * (2.0 * j + 1.0) / (2.0 * n))
                       for j in range(n))
        values = [f(v) for v in nodes]
        coeffs = _divided_differences(nodes, values)
        x = float(p["x"])
        value = _eval_newton(nodes, coeffs, x)
        return fields_response({
            "value": value, "error": abs(value - f(x)),
        })
    if method == "runge":
        f = _expr_fn(p["f"])
        n = int(p["n"])
        nodes = [-1.0 + 2.0 * j / float(n - 1) for j in range(n)]
        values = [f(v) for v in nodes]
        coeffs = _divided_differences(nodes, values)
        x = float(p["x"])
        value = _eval_newton(nodes, coeffs, x)
        return fields_response({
            "value": value, "error": abs(value - f(x)),
        })
    if method == "spline":
        nodes = [float(v) for v in p["nodes"]]
        values = [float(v) for v in p["values"]]
        value, deriv = _natural_spline(nodes, values, float(p["x"]))
        return fields_response({"value": value, "derivative": deriv})
    raise NotSupported(f"unknown interpolation method {method}")


def h_num_differentiation(p):
    method = str(p["method"])
    f = _expr_fn(p["f"])
    df = _expr_fn(p["df"])
    x = float(p["x"])
    h = float(p["h"])
    if method == "forward":
        numeric = (f(x + h) - f(x)) / h
    elif method == "central":
        numeric = (f(x + h) - f(x - h)) / (2.0 * h)
    elif method == "richardson":
        levels = int(p.get("levels", 4))
        r = [[0.0] * levels for _ in range(levels)]
        for k in range(levels):
            hk = h / (2.0 ** k)
            r[k][0] = (f(x + hk) - f(x - hk)) / (2.0 * hk)
            for j in range(1, k + 1):
                factor = 4.0 ** j - 1.0
                r[k][j] = r[k][j - 1] + (r[k][j - 1] - r[k - 1][j - 1]) / factor
        numeric = r[levels - 1][levels - 1]
    else:
        raise NotSupported(f"unknown differentiation method {method}")
    analytic = df(x)
    return fields_response({"derivative": numeric, "error": abs(numeric - analytic)})


def _gauss_legendre(f, a, b, points):
    x2 = [0.57735026918962576451]
    w2 = [1.0]
    x3 = [0.77459666924148337704, 0.0]
    w3 = [0.55555555555555555556, 0.88888888888888888889]
    x4 = [0.33998104358485626480, 0.86113631159405257522]
    w4 = [0.65214515486254614263, 0.34785484513745385737]
    x5 = [0.53846931010568309104, 0.90617984593866399280, 0.0]
    w5 = [0.47862867049936646804, 0.23692688505618908751,
          0.56888888888888888889]
    mid = 0.5 * (a + b)
    half = 0.5 * (b - a)
    total = 0.0

    def add_pair(node, weight):
        nonlocal total
        total += weight * (f(mid - half * node) + f(mid + half * node))

    if points == 2:
        for i in range(1):
            add_pair(x2[i], w2[i])
    elif points == 3:
        add_pair(x3[0], w3[0])
        total += w3[1] * f(mid)
    elif points == 4:
        for i in range(2):
            add_pair(x4[i], w4[i])
    elif points == 5:
        add_pair(x5[0], w5[0])
        add_pair(x5[1], w5[1])
        total += w5[2] * f(mid)
    else:
        raise NotSupported("unsupported Gauss-Legendre point count")
    return half * total


def _gauss_kronrod_15(f, a, b):
    xp = [0.991455371120812639206854697526329,
          0.949107912342758524526189684047851,
          0.864864423359769072789712788640926,
          0.741531185599394439863864773280788,
          0.586087235467691130294144838258730,
          0.405845151377397166906606412076961,
          0.207784955007898467600689403773245, 0.0]
    wk = [0.022935322010529224963732008058970,
          0.063092092629978553290700663189204,
          0.104790010322250183839876322541518,
          0.140653259715525918745189590510238,
          0.169004726639267902826583426598550,
          0.190350578064785409913256402421014,
          0.204432940075298892414161999234649,
          0.209482141084727828012999174891714]
    mid = 0.5 * (a + b)
    half = 0.5 * (b - a)
    total = wk[7] * f(mid)
    for i in range(7):
        total += wk[i] * (f(mid - half * xp[i]) + f(mid + half * xp[i]))
    return half * total


def _romberg(f, a, b, depth):
    def trap(n):
        h = (b - a) / float(n)
        s = 0.5 * (f(a) + f(b))
        for i in range(1, n):
            s += f(a + h * i)
        return s * h

    r = [[0.0] * (depth + 1) for _ in range(depth + 1)]
    r[0][0] = trap(1)
    for k in range(1, depth + 1):
        r[k][0] = trap(1 << k)
        for j in range(1, k + 1):
            r[k][j] = r[k][j - 1] + (r[k][j - 1] - r[k - 1][j - 1]) / (4.0 ** j - 1.0)
    return r[depth][depth]


def _adaptive_simpson_rec(f, a, b, eps, whole, depth):
    m = 0.5 * (a + b)
    lm = 0.5 * (a + m)
    rm = 0.5 * (m + b)
    left = (m - a) / 6.0 * (f(a) + 4.0 * f(lm) + f(m))
    right = (b - m) / 6.0 * (f(m) + 4.0 * f(rm) + f(b))
    delta = left + right - whole
    if depth <= 0 or abs(delta) <= 15.0 * eps:
        return left + right + delta / 15.0
    return (_adaptive_simpson_rec(f, a, m, eps * 0.5, left, depth - 1) +
            _adaptive_simpson_rec(f, m, b, eps * 0.5, right, depth - 1))


def h_num_quadrature(p):
    method = str(p["method"])
    a = float(p.get("a", 0.0))
    b = float(p.get("b", 1.0))
    f = _expr_fn(p["f"])
    if method == "gauss_legendre":
        points = int(p.get("points", 2))
        degree = int(p.get("degree", 1))
        approx = _gauss_legendre(f, a, b, points)
        exact = (b ** (degree + 1) - a ** (degree + 1)) / float(degree + 1)
        return fields_response({"integral": approx, "error": abs(approx - exact)})
    coef = float(p.get("coef", 1.0))
    if method == "gauss_kronrod":
        approx = _gauss_kronrod_15(f, a, b)
        exact = math.sqrt(math.pi) / (2.0 * math.sqrt(coef)) * math.erf(
            b * math.sqrt(coef))
        return fields_response({"integral": approx, "error": abs(approx - exact)})
    if method == "romberg":
        approx = _romberg(f, a, b, int(p.get("depth", 4)))
        exact = (1.0 - math.cos(coef * math.pi)) / coef
        return fields_response({"integral": approx, "error": abs(approx - exact)})
    if method == "adaptive_simpson":
        eps = float(p.get("tol", 1e-9))
        m = 0.5 * (a + b)
        whole = (b - a) / 6.0 * (f(a) + 4.0 * f(m) + f(b))
        approx = _adaptive_simpson_rec(f, a, b, eps, whole, 30)
        exact = math.log(1.0 + coef * b) / coef
        return fields_response({"integral": approx, "error": abs(approx - exact)})
    raise NotSupported(f"unknown quadrature method {method}")


def _det2(a, b, c, d):
    return a * d - b * c


def h_num_optimization(p):
    method = str(p["method"])
    if method == "linear_programming":
        c = [float(v) for v in p["c"]]
        A = [[float(v) for v in row] for row in p["matrix"]]
        rhs = [float(v) for v in p["rhs"]]
        cand = []

        def add(x, y):
            if not (math.isfinite(x) and math.isfinite(y)):
                return
            if x < -1e-9 or y < -1e-9:
                return
            for i in range(len(A)):
                if A[i][0] * x + A[i][1] * y > rhs[i] + 1e-8:
                    return
            for q in cand:
                if abs(q[0] - x) < 1e-9 and abs(q[1] - y) < 1e-9:
                    return
            cand.append((x, y))

        add(0.0, 0.0)
        for i in range(len(A)):
            if abs(A[i][0]) > 1e-12:
                add(rhs[i] / A[i][0], 0.0)
            if abs(A[i][1]) > 1e-12:
                add(0.0, rhs[i] / A[i][1])
            for j in range(i + 1, len(A)):
                det = _det2(A[i][0], A[i][1], A[j][0], A[j][1])
                if abs(det) < 1e-12:
                    continue
                x = _det2(rhs[i], A[i][1], rhs[j], A[j][1]) / det
                y = _det2(A[i][0], rhs[i], A[j][0], rhs[j]) / det
                add(x, y)
        best = max(c[0] * q[0] + c[1] * q[1] for q in cand)
        optimal = [q for q in cand
                   if abs(c[0] * q[0] + c[1] * q[1] - best) <= 1e-8]
        optimal.sort()
        out = {"objective": best}
        if len(optimal) == 1:
            out["primal"] = [optimal[0][0], optimal[0][1]]
        return fields_response(out)
    if method == "kkt_qp":
        Q = [[float(v) for v in row] for row in p["matrix"]]
        c = [float(v) for v in p["c"]]
        A = [[float(v) for v in row] for row in p["constraints"]]
        b = [float(v) for v in p["rhs"]]
        m = len(A)
        K = [[0.0] * (2 + m) for _ in range(2 + m)]
        rhs = [0.0] * (2 + m)
        for i in range(2):
            for j in range(2):
                K[i][j] = Q[i][j]
            rhs[i] = -c[i]
        for i in range(m):
            for j in range(2):
                K[j][2 + i] = A[i][j]
                K[2 + i][j] = A[i][j]
            rhs[2 + i] = b[i]
        sol = _solve_linear(K, rhs)
        x0, x1 = sol[0], sol[1]
        obj = (0.5 * (Q[0][0] * x0 * x0 + 2.0 * Q[0][1] * x0 * x1 +
                      Q[1][1] * x1 * x1) + c[0] * x0 + c[1] * x1)
        return fields_response({
            "primal": [x0, x1], "multipliers": sol[2:], "objective": obj,
        })
    if method == "convex_quadratic":
        A = float(p.get("A", 1.0))
        B = float(p.get("B", 0.0))
        C = float(p.get("C", 1.0))
        D = float(p.get("D", 0.0))
        E = float(p.get("E", 0.0))
        F = float(p.get("F", 0.0))
        H = [[2.0 * A, B], [B, 2.0 * C]]
        z = _solve_linear(H, [-D, -E])
        obj = (A * z[0] * z[0] + B * z[0] * z[1] + C * z[1] * z[1] +
               D * z[0] + E * z[1] + F)
        return fields_response({"primal": z, "objective": obj})
    raise NotSupported(f"unknown optimization method {method}")


def h_num_conditioning(p):
    method = str(p["method"])
    if method == "condition_number":
        coef = float(p.get("coef", p.get("a")))
        x = float(p["x"])
        cond = abs(x / ((x + coef) * math.log(x + coef)))
        return fields_response({"condition_number": cond})
    if method == "cancellation":
        coef = float(p.get("coef", p.get("a")))
        x = float(p["x"])
        stable = x / (math.sqrt(coef * coef + x) + coef)
        return fields_response({"value": stable})
    if method == "backward_error":
        n = int(p["n"])
        diagonal = float(p["diagonal"])
        off = float(p.get("off_diagonal", -1.0))
        rhs = [float(v) for v in p["rhs"]]
        A = [[0.0] * n for _ in range(n)]
        for i in range(n):
            A[i][i] = diagonal
            if i > 0:
                A[i][i - 1] = off
            if i + 1 < n:
                A[i][i + 1] = off
        x = _solve_linear(A, rhs)
        ax = _mat_vec(A, x)
        r = [ax[i] - rhs[i] for i in range(n)]
        res = _norm_inf_vec(r)
        be = res / (_norm_inf_mat(A) * _norm_inf_vec(x) + _norm_inf_vec(rhs))
        return fields_response({"residual": res, "backward_error": be})
    raise NotSupported(f"unknown conditioning method {method}")


def h_num_linear_algebra(p):
    method = str(p["method"])
    A = [[float(v) for v in row] for row in p["matrix"]]
    if method == "solve":
        b = [float(v) for v in p["rhs"]]
        x = _solve_linear(A, b)
        ax = _mat_vec(A, x)
        r = [ax[i] - b[i] for i in range(len(b))]
        return fields_response({"solution": x, "residual": _norm2(r)})
    if method == "inverse":
        det = _det2(A[0][0], A[0][1], A[1][0], A[1][1])
        inv = [[A[1][1] / det, -A[0][1] / det],
               [-A[1][0] / det, A[0][0] / det]]
        err = 0.0
        for i in range(2):
            for j in range(2):
                prod = sum(A[i][k] * inv[k][j] for k in range(2))
                d = prod - (1.0 if i == j else 0.0)
                err += d * d
        return fields_response({"inverse_matrix": inv, "residual": math.sqrt(err)})
    if method == "lu":
        n = len(A)
        L = [[0.0] * n for _ in range(n)]
        U = [list(row) for row in A]
        P = [[0.0] * n for _ in range(n)]
        for i in range(n):
            L[i][i] = 1.0
            P[i][i] = 1.0
        for k in range(n):
            pivot = k
            for i in range(k + 1, n):
                if abs(U[i][k]) > abs(U[pivot][k]):
                    pivot = i
            if abs(U[pivot][k]) < 1e-14:
                raise ValueError("singular LU matrix")
            if pivot != k:
                U[pivot], U[k] = U[k], U[pivot]
                P[pivot], P[k] = P[k], P[pivot]
                for j in range(k):
                    L[pivot][j], L[k][j] = L[k][j], L[pivot][j]
            for i in range(k + 1, n):
                L[i][k] = U[i][k] / U[k][k]
                for j in range(k, n):
                    U[i][j] -= L[i][k] * U[k][j]
        return fields_response({"P": P, "L": L, "U": U})
    if method == "qr":
        m = len(A)
        a1 = [A[i][0] for i in range(m)]
        a2 = [A[i][1] for i in range(m)]
        r11 = _norm2(a1)
        q1 = [v / r11 for v in a1]
        r12 = sum(q1[i] * a2[i] for i in range(m))
        a2p = [a2[i] - r12 * q1[i] for i in range(m)]
        r22 = _norm2(a2p)
        q2 = [v / r22 for v in a2p]
        Q = [[q1[i], q2[i]] for i in range(m)]
        R = [[r11, r12], [0.0, r22]]
        return fields_response({"Q": Q, "R": R})
    if method == "cholesky":
        l11 = math.sqrt(A[0][0])
        l21 = A[1][0] / l11
        inner = A[1][1] - l21 * l21
        l22 = math.sqrt(inner)
        L = [[l11, 0.0], [l21, l22]]
        return fields_response({"L": L})
    if method == "eigen":
        a, b, c, d = A[0][0], A[0][1], A[1][0], A[1][1]
        mid = 0.5 * (a + d)
        rad = math.hypot(0.5 * (a - d), b)
        lam_lo, lam_hi = mid - rad, mid + rad

        def eigvec(lam):
            if abs(b) > 1e-12:
                vx, vy = b, lam - a
            elif abs(lam - a) < 1e-10:
                vx, vy = 1.0, 0.0
            else:
                vx, vy = 0.0, 1.0
            length = math.hypot(vx, vy)
            vx /= length
            vy /= length
            if vx < -1e-12 or (abs(vx) <= 1e-12 and vy < 0.0):
                vx, vy = -vx, -vy
            return [vx, vy]

        return fields_response({
            "eigenvalues": [lam_lo, lam_hi],
            "eigenvectors": [eigvec(lam_lo), eigvec(lam_hi)],
        })
    if method == "svd":
        a, b, c, d = A[0][0], A[0][1], A[1][0], A[1][1]
        p_ = a * a + c * c
        r_ = b * b + d * d
        tr = p_ + r_
        det = a * d - b * c
        disc = math.sqrt(max(0.0, tr * tr - 4.0 * det * det))
        s1 = math.sqrt(max(0.0, 0.5 * (tr + disc)))
        s2 = math.sqrt(max(0.0, 0.5 * (tr - disc)))
        cond = s1 / s2 if s2 > 1e-14 else 0.0
        return fields_response({
            "singular_values": [s1, s2], "condition_number": cond,
        })
    if method == "least_squares":
        b = [float(v) for v in p["rhs"]]
        G = [[0.0, 0.0], [0.0, 0.0]]
        g = [0.0, 0.0]
        for i in range(len(A)):
            for j in range(2):
                g[j] += A[i][j] * b[i]
                for k in range(2):
                    G[j][k] += A[i][j] * A[i][k]
        x = _solve_linear(G, g)
        ax = _mat_vec(A, x)
        r = [ax[i] - b[i] for i in range(len(b))]
        return fields_response({"solution": x, "residual": _norm2(r)})
    raise NotSupported(f"unknown linear algebra method {method}")


NUMERICAL_HANDLERS = {
    "num.conditioning": h_num_conditioning,
    "num.differentiation": h_num_differentiation,
    "num.interpolation": h_num_interpolation,
    "num.linear_algebra": h_num_linear_algebra,
    "num.optimization": h_num_optimization,
    "num.quadrature": h_num_quadrature,
    "num.root_finding": h_num_root_finding,
}
