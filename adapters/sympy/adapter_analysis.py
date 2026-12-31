#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Handlers for discrete, optimization, complex analysis and geometry operations."""
from __future__ import annotations

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403




# ---------------------------------------------------------------------------
# Discrete / number theory
# ---------------------------------------------------------------------------

def h_discrete_catalan(p):
    n = int(p["n"])
    val = int(sp.catalan(n))
    return fields_response({"catalan": val}, solution=str(val), candidates=[str(val)])


def h_discrete_combinations(p):
    val = int(sp.binomial(int(p["n"]), int(p["k"])))
    return fields_response({"binomial": val}, solution=str(val), candidates=[str(val)])


def h_discrete_stirling(p):
    val = int(sp.functions.combinatorial.numbers.stirling(int(p["n"]), int(p["k"])))
    return fields_response({"stirling": val}, solution=str(val), candidates=[str(val)])


def h_discrete_gcd(p):
    val = int(sp.gcd(int(str(p["a"])), int(str(p["b"]))))
    return fields_response({"gcd": val}, solution=str(val), candidates=[str(val)])


def h_discrete_isprime(p):
    n = int(p["n"])
    isp = bool(sp.isprime(n))
    text = f"{n} is prime" if isp else f"{n} is not prime"
    return fields_response({"is_prime": isp}, solution=text, candidates=[text])


def h_discrete_modinv(p):
    a = int(p["a"])
    m = int(p["m"])
    val = int(sp.mod_inverse(a, m))
    return fields_response({"inverse": val}, solution=str(val), candidates=[str(val)])


def h_discrete_crt(p):
    mods = [int(x) for x in split_top(str(p["moduli"]), ",")]
    rems = [int(x) for x in split_top(str(p["residues"]), ",")]
    # sympy.ntheory.modular.crt returns (x, M) where x solves
    from sympy.ntheory.modular import crt
    x, M = crt(mods, rems)
    x = int(x) % int(M)
    M = int(M)
    text = f"x \u2261 {x} (mod {M})"
    return fields_response({"x": x, "mod": M}, solution=text, candidates=[text])


def h_discrete_finite_field(p):
    task = p.get("task")
    if task == "fermat_wilson":
        a, mod = int(p["a"]), int(p["p"])
        reduced = ((a % mod) + mod) % mod
        fermat = pow(reduced, mod - 1, mod)
        fact = math.factorial(mod - 1) % mod
        wilson_minus_one = fact == mod - 1
        text = (f"p = {mod}: {a}^(p-1) = {fermat} (mod p), "
                f"(p-1)! = {mod-1} = -1 (mod p)")
        return fields_response(
            {"fermat": fermat, "wilson_minus_one": wilson_minus_one,
             "p": mod, "a": reduced},
            solution=text, candidates=[text])
    if task == "primitive_root":
        mod = int(p["p"])
        g = int(sp.primitive_root(mod))
        text = f"primitive root modulo {mod}: g = {g}"
        return fields_response({"primitive_root": g, "p": mod},
                               solution=text, candidates=[text])
    if task == "quadratic_residue":
        a, mod = int(p["a"]), int(p["p"])
        reduced = ((a % mod) + mod) % mod
        if reduced == 0:
            ls = 0
        else:
            ls = pow(reduced, (mod - 1) // 2, mod)
            ls = -1 if ls == mod - 1 else ls
        tag = "quadratic residue" if ls == 1 else ("non-residue" if ls == -1 else "zero")
        text = f"Legendre({a}/{mod}) = {ls} ({tag})"
        return fields_response({"legendre": ls, "a": reduced, "p": mod},
                               solution=text, candidates=[text])
    if task == "poly_factor_fp":
        mod = int(p["p"])
        var = sp.Symbol(str(p.get("var", "x")))
        poly_raw = str(p["poly"])
        expr = sx(poly_raw)
        # ensure symbol is generically named x
        expr = expr.subs(sp.Symbol('x'), var)
        poly = sp.Poly(expr, var, modulus=mod)
        _, factors = poly.factor_list()
        mult = {}
        for fac, power in factors:
            f = sp.Poly(fac, var, modulus=mod)
            if f.degree() != 1:
                continue
            cc = f.all_coeffs()
            a0, b0 = int(cc[0]) % mod, int(cc[1]) % mod
            root = (-b0 * pow(a0, -1, mod)) % mod
            mult[root] = mult.get(root, 0) + int(power)
        pieces = []
        for root in sorted(mult):
            if root == 0:
                piece = f"({var})"
            else:
                piece = f"({var} - {root})"
            if mult[root] > 1:
                piece += "^" + str(mult[root])
            pieces.append(piece)
        rhs = "".join(pieces)
        text = f"{poly_raw} = {rhs} (mod {mod})"
        return fields_response(
            {"poly": poly_raw, "factorization": rhs, "mod": mod},
            solution=text, candidates=[text])
    raise NotSupported("unknown finite_field task")


def h_discrete_recurrence(p):
    task = p.get("task")
    if task == "fibonacci_identities":
        m, n = int(p["m"]), int(p["n"])
        d = math.gcd(m, n)
        F = [0, 1]
        for i in range(2, max(m, n) + 2):
            F.append(F[-1] + F[-2])
        gval = F[d]
        cass = F[n - 1] * F[n + 1] - F[n] ** 2
        text = f"gcd(F_{m}, F_{n}) = F_{d} = {gval}; F_{n-1}*F_{n+1} - F_{n}^2 = {cass}"
        return fields_response({"gcd_fib": gval, "cassini": cass},
                               solution=text, candidates=[text])
    coeffs = [int(x) for x in split_top(str(p["coeffs"]), ",")]
    initials = [int(x) for x in split_top(str(p["initials"]), ",")]
    idx = int(p["index"])
    seq = list(initials)
    order = len(coeffs)
    while len(seq) <= idx:
        k = len(seq)
        v = sum(coeffs[j] * seq[k - 1 - j] for j in range(order))
        seq.append(v)
    val = seq[idx]
    return fields_response({"value": val}, solution=str(val), candidates=[str(val)])


# ---------------------------------------------------------------------------
# Optimization topics
# ---------------------------------------------------------------------------

def h_opt_convex_2d(p):
    Q = sp.Matrix(parse_matrix_text(p["matrix_q"]))
    c = sp.Matrix(parse_vector_text(p["c"]))
    x = -(Q.inv() * c)
    f = sp.simplify((sp.Rational(1, 2) * (x.T * Q * x) + c.T * x)[0])
    return fields_response({
        "f*": to_real_float(f),
        "x*": [[to_real_float(x[i, 0])] for i in range(x.rows)],
    })


def h_opt_kkt_qp(p):
    Q = sp.Matrix(parse_matrix_text(p["matrix_q"]))
    c = sp.Matrix(parse_vector_text(p["c"]))
    A = sp.Matrix(parse_matrix_text(p["matrix_a"]))
    rhs = sp.Matrix(parse_vector_text(p["rhs"]))
    n = Q.rows
    m = A.rows
    K = sp.zeros(n + m, n + m)
    K[:n, :n] = Q
    K[:n, n:] = A.T
    K[n:, :n] = A
    rhs_full = sp.Matrix.vstack(-c, rhs)
    sol = K.inv() * rhs_full
    x = sol[:n, :]
    lam = sol[n:, :]
    f = sp.simplify((sp.Rational(1, 2) * (x.T * Q * x) + c.T * x)[0])
    return fields_response({
        "f*": to_real_float(f),
        "x*": [[to_real_float(x[i, 0])] for i in range(n)],
        "lambda*": [[to_real_float(lam[i, 0])] for i in range(m)],
    })


def h_opt_rayleigh(p):
    A = parse_matrix_text(p["matrix"])
    v = sp.Matrix(parse_vector_text(p["v"]))
    denom = sp.simplify((v.H * v)[0])
    R = sp.simplify((v.H * A * v)[0] / denom)
    evs = []
    for ev, mult in A.eigenvals().items():
        val = complex(sp.N(ev, 17))
        evs.extend([val.real if abs(val.imag) < 1e-10 else val] * int(mult))
    return fields_response({
        "R(A, v)": to_real_float(R),
        "lambda_max": float(max(x.real if isinstance(x, complex) else x for x in evs)),
        "lambda_min": float(min(x.real if isinstance(x, complex) else x for x in evs)),
    })


# ---------------------------------------------------------------------------
# Complex analysis topics
# ---------------------------------------------------------------------------

def _complex_func_in_z(fstr):
    z = sp.Symbol("z")
    f = sx(fstr)
    # normal symbol in parsed expression is z
    return z, f


def h_analysis_complex(p):
    case = p.get("case")
    z = sp.Symbol("z")
    if case == "cauchy_integral":
        f = sx(p["f"])
        z0 = sx(p["z0"])
        val = sp.simplify(2 * sp.pi * sp.I * f.subs(z, z0))
        return fields_response({"2*pi*i*f(z0)": complex_str(complex(sp.N(val, 17)))})
    if case == "cauchy_riemann":
        f = sx(p["f"])
        x, y = sp.symbols("x y", real=True)
        fp = sp.expand(sp.diff(f, z).subs(z, x + sp.I * y))
        u = sp.expand(sp.re(fp))
        return {"solution": expr_to_str(u)}
    if case == "harmonic":
        f = sx(p["f"])
        x, y = sp.symbols("x y", real=True)
        fp = sp.expand(f.subs(z, x + sp.I * y))
        u = sp.expand(sp.re(fp))
        val = sp.diff(u, x, 2)
        return {"solution": expr_to_str(sp.expand(val))}
    if case == "residue":
        f = sx(p["f"])
        z0 = sx(p["z0"])
        r = sp.residue(f, z, z0)
        rs = sympy_num_json(sp.simplify(r))
        return fields_response({"Res(f, z0)": rs, "contour residue": rs})
    if case == "transcendental":
        z0 = sx(p["z0"])
        vals = {
            "cos(z0)": complex_str(complex(sp.N(sp.cos(z0), 17))),
            "cosh(z0)": complex_str(complex(sp.N(sp.cosh(z0), 17))),
            "ln(z0)": complex_str(complex(sp.N(sp.log(z0), 17))),
            "sin(z0)": complex_str(complex(sp.N(sp.sin(z0), 17))),
            "sinh(z0)": complex_str(complex(sp.N(sp.sinh(z0), 17))),
        }
        return fields_response(vals)
    raise NotSupported(f"unknown complex analysis case {case}")


# ---------------------------------------------------------------------------
# Calculus / algebra calc.* actions
# ---------------------------------------------------------------------------



def h_geom_resultant_elim(p):
    case = p.get("case", "resultant")
    if case == "resultant":
        var = sp.Symbol(str(p.get("var", "x")).strip())
        pe = rationalize_expr(sx(p["p"]))
        qe = rationalize_expr(sx(p["q"]))
        dp = sp.Poly(pe, var).degree()
        dq = sp.Poly(qe, var).degree()
        res = sp.resultant(pe, qe, var)
        rv = sympy_num_json(sp.simplify(res))
        return fields_response({"degree_p": int(dp), "degree_q": int(dq), "resultant": rv})
    raise NotSupported(f"unknown resultant_elim case {case}")

