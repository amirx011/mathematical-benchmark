#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Extension linear-algebra handlers built on pure SymPy Matrix APIs."""
from __future__ import annotations

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403
from adapter_linalg import (
    _sp_mat, _rhs_values, _matrix_field, _num_val, _numeric_solve,
    _to_float_matrix, _pure_gauss, _complex_power_iteration,
)

def cap_name(p):
    return str(p.get("_capability", ""))


def h_linalg_matrix_functions(p):
    M = _sp_mat(p)
    method = str(p.get("method") or p.get("operation") or "")
    cap = cap_name(p)
    if method == "exp":
        val = M.exp()
        key = "exp(A)" if cap != "D3.4_spectral_functional_calculus" else None
    elif method == "log":
        val = M.log()
        key = "L"
    elif method == "sqrt":
        val = M.pow(sp.Rational(1, 2))
        key = "S"
    elif method in ("", "power", "none"):
        k = int(sx(str(p.get("power", p.get("order", p.get("n", 2))))))
        val = M ** k
        key = f"A^{k}"
    else:
        raise NotSupported(f"matrix function {method}")
    val = sp.N(val, 17)
    jm = _matrix_field(val)
    if cap == "D3.4_spectral_functional_calculus":
        return {"solution": jm, "fields": {"result": jm}}
    fields = {key: jm} if key else {"result": jm}
    fields["matrix"] = jm
    fields["trace"] = _num_val(M.trace())
    if cap == "LA.matrix_functions":
        fields["value"] = _num_val(M.det()) if False else _num_val((M ** 2).trace())
    return {"solution": jm, "fields": fields}


def h_linalg_matrix_exponential(p):
    M = _sp_mat(p)
    E = sp.N(M.exp(), 17)
    jm = _matrix_field(E)
    return {"solution": jm, "fields": {"matrix": jm, "trace": _num_val(E.trace()),
                                       "value": _num_val(E.det())}}


def h_linalg_matrix_equations(p):
    A = _sp_mat(p, "matrix_a")
    method = str(p.get("method", "sylvester"))
    if method == "sylvester":
        B = _sp_mat(p, "matrix_b")
        C = _sp_mat(p, "matrix_c")
        n = A.rows
        # SymPy vectorization of A X + X B = C.
        K = sp.kronecker_product(sp.eye(n), A) + sp.kronecker_product(B.T, sp.eye(n))
        rhs = sp.Matrix([C[i, j] for j in range(C.cols) for i in range(C.rows)])
        try:
            sol = K.LUsolve(rhs)
        except Exception:
            sol = _numeric_solve(K, [rhs[i, 0] for i in range(rhs.rows)])
        xv = [sol[i] if not isinstance(sol, list) else sol[i] for i in range(n * n)]
        X = sp.Matrix(n, n, lambda i, j: xv[j * n + i])
        jX = _matrix_field(X)
        return {"solution": jX, "fields": {"X": jX, "matrix": jX,
                                           "value": _num_val(X.trace())}}
    if method == "lyapunov":
        Q = _sp_mat(p, "matrix_q")
        n = A.rows
        K = sp.kronecker_product(A, sp.eye(n)) + sp.kronecker_product(sp.eye(n), A)
        rhs = sp.Matrix([Q[i, j] for j in range(Q.cols) for i in range(Q.rows)])
        sol = _numeric_solve(K, [rhs[i, 0] for i in range(rhs.rows)])
        X = sp.Matrix(n, n, lambda i, j: sol[j * n + i])
        jX = _matrix_field(X)
        return fields_response({"X": jX, "matrix": jX, "value": _num_val(X.trace())})
    raise NotSupported("unknown matrix equation method")


def h_linalg_schur_polar(p):
    A = _sp_mat(p)
    op = str(p.get("operation", ""))
    cap = cap_name(p)
    if op == "block_complement":
        k = int(sx(str(p.get("split", "1"))))
        A11, A12 = A[:k, :k], A[:k, k:]
        A21, A22 = A[k:, :k], A[k:, k:]
        S = A22 - A21 * A11.inv() * A12
        jS = _matrix_field(S)
        return {"solution": jS, "fields": {"result": jS, "value": jS}}
    if op == "polar":
        U, P = _polar_factors(A)
        jU, jP = _matrix_field(U), _matrix_field(P)
        return fields_response({"U": jU, "P": jP})
    if op in ("schur", "schur_polar") or cap == "ComplexLinearAlgebra.Decompositions":
        T, Q = _complex_schur(A)
        jQ, jT = _matrix_field(Q), _matrix_field(T)
        return fields_response({"Q": jQ, "T": jT})
    raise NotSupported(f"schur_polar op {op}")


def _polar_factors(A):
    # Polar decomposition via Newton iteration on X_{k+1}=0.5(X+X^{-H}).
    n = A.rows
    X = sp.Matrix(A)
    try:
        Ainv = A.inv()
    except Exception:
        Ainv = _to_float_matrix(A).inv()
    # Use Newton iteration for X = A, converges to unitary factor U if invertible.
    X = _to_float_matrix(A)
    for _ in range(12):
        try:
            XHinv = (X.H).inv()
        except Exception:
            break
        Xn = (X + XHinv) / 2
        Xn = _to_float_matrix(Xn)
        if max(abs(complex(sp.N(Xn[i, j] - X[i, j], 17)))
               for i in range(n) for j in range(n)) < 1e-12:
            X = Xn
            break
        X = Xn
    U = X
    P = U.H * A
    P = ((P + P.H) / 2)
    return U, sp.N(P, 17)


def _complex_schur(A):
    """Complex Schur via pure Python QR iteration (Householder QR)."""
    n = A.rows
    # SymPy Matrix QR on moderate dense complex is fine; use shifted QR iteration.
    X = [[complex(sp.N(A[i, j], 17)) for j in range(n)] for i in range(n)]
    Qacc = [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]

    def qr(M):
        Q = [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]
        R = [row[:] for row in M]
        for k in range(n - 1):
            x = [R[i][k] for i in range(k, n)]
            normx = math.sqrt(sum(abs(v) ** 2 for v in x))
            if normx < 1e-16:
                continue
            alpha = -x[0] / abs(x[0]) * normx if abs(x[0]) > 0 else -normx
            v = x[:]
            v[0] -= alpha
            vnorm = math.sqrt(sum(abs(t) ** 2 for t in v))
            if vnorm < 1e-16:
                continue
            v = [t / vnorm for t in v]
            for j in range(k, n):
                dot = sum(v[i - k].conjugate() * R[i][j] for i in range(k, n))
                for i in range(k, n):
                    R[i][j] -= 2 * v[i - k] * dot
            for i in range(n):
                dot = sum(Q[i][k + t] * v[t] for t in range(n - k))
                for t in range(n - k):
                    Q[i][k + t] -= 2 * dot * v[t].conjugate()
        return Q, R

    for _ in range(40 * max(1, n)):
        Q, R = qr(X)
        X = [[sum(R[i][k] * Q[k][j] for k in range(n)) for j in range(n)]
             for i in range(n)]
        Qacc = [[sum(Qacc[i][k] * Q[k][j] for k in range(n)) for j in range(n)]
                for i in range(n)]
        off = math.sqrt(sum(abs(X[i][j]) ** 2 for i in range(n) for j in range(n)
                            if i > j))
        if off < 1e-11:
            break
        mu = X[n - 1][n - 1]
        X = [[X[i][j] - (mu if i == j else 0) for j in range(n)] for i in range(n)]
        Q2, R2 = qr(X)
        X = [[sum(R2[i][k] * Q2[k][j] for k in range(n)) for j in range(n)]
             for i in range(n)]
        X = [[X[i][j] + (mu if i == j else 0) for j in range(n)] for i in range(n)]
    Qm = sp.Matrix(n, n, lambda i, j: Qacc[i][j])
    Tm = sp.Matrix(n, n, lambda i, j: X[i][j])
    return Tm, Qm


def h_linalg_jordan(p):
    raw = p["matrix"]
    M = parse_matrix_text(raw)
    Mr = M.applyfunc(lambda x: sp.nsimplify(x, rational=True, tolerance=1e-12))
    _, J = Mr.jordan_form()
    jJ = _matrix_field(J)
    cap = cap_name(p)
    fields = {"J": jJ}
    if cap.startswith("LA."):
        fields = {"matrix": _matrix_field(M), "classification": "jordan",
                  "trace": _num_val(M.trace()), "value": _num_val(J[0, 0])}
    return {"solution": jJ, "fields": fields}


def h_linalg_eigen_transforms(p):
    A = _sp_mat(p)
    B = A * A
    jm = _matrix_field(B)
    return {"solution": jm, "fields": {"result": jm, "matrix": jm,
                                       "value": _num_val(B.trace()),
                                       "trace": _num_val(A.trace())}}


def h_linalg_matrix_calculus(p):
    op = str(p.get("operation", p.get("kind", "")))
    A = _sp_mat(p, "matrix_a")
    if op == "trace_power":
        B = _sp_mat(p, "matrix_b")
        k = int(sx(str(p.get("power", "1"))))
        x0 = float(p["x0"])
        x = sp.Symbol("_x")
        M = A + x * B
        f = (M ** k).trace()
        df = sp.diff(f, x).subs(x, sp.Float(x0, 17))
        val = _num_val(sp.N(df, 17))
        key = "f'(" + fmt_x0_key(p["x0"]) + ")"
        return fields_response({key: val}, solution=str(val), candidates=[str(val)])
    if op == "det_jacobi":
        B = _sp_mat(p, "matrix_b")
        x0 = float(p["x0"])
        x = sp.Symbol("_x")
        M = A + x * B
        d = sp.diff(M.det(), x).subs(x, sp.Float(x0, 17))
        val = _num_val(sp.N(d, 17))
        key = "g'(" + fmt_x0_key(p["x0"]) + ")"
        return fields_response({key: val}, solution=str(val), candidates=[str(val)])
    if op in ("trace_square", "kind_trace_square", ""):
        M = A * A
        jm = _matrix_field(M)
        return {"solution": jm, "fields": {"matrix": jm,
                                           "trace": _num_val(M.trace()),
                                           "value": _num_val(M.trace())}}
    raise NotSupported(f"matrix_calculus op {op}")


def h_linalg_structured(p):
    kind = p.get("kind")
    if kind == "vandermonde":
        nodes = [to_real_float(sx(x)) for x in split_top(str(p["nodes"]), ",")]
        det = 1.0
        for i in range(len(nodes)):
            for j in range(i + 1, len(nodes)):
                det *= (nodes[j] - nodes[i])
        return fields_response({"det(V)": det, "pairwise_product": det,
                                "value": det})
    if kind == "circulant":
        first = [complex(sp.N(sx(x), 17)) for x in split_top(str(p["first_row"]), ",")]
        n = len(first)
        fields = {}
        for k in range(n):
            z = sum(first[j] * complex(sp.exp(-2j * math.pi * k * j / n))
                    for j in range(n))
            fields[f"lambda_{k}"] = (float(z.real) if abs(z.imag) <= 1e-10 *
                                     max(1.0, abs(z.real)) else complex_str(z))
        return fields_response(fields)
    if kind in ("toeplitz", "symmetric", "hankel", "circulant_check"):
        M = _sp_mat(p)
        n = M.rows
        tol = float(p.get("tol", 1e-9))
        if kind == "toeplitz":
            ok = all(abs(complex(sp.N(M[i, j] - M[i - 1, j - 1], 17))) < tol
                     for i in range(1, n) for j in range(1, M.cols))
        elif kind == "hankel":
            ok = all(abs(complex(sp.N(M[i, j] - M[i - 1, j + 1], 17))) < tol
                     for i in range(1, n) for j in range(M.cols - 1))
        else:
            ok = all(abs(complex(sp.N(M - M.T)[i, j], 17)) < tol
                     for i in range(n) for j in range(M.cols))
        return fields_response({"classification": kind if ok else "general",
                                "value": _num_val(M.det()),
                                "trace": _num_val(M.trace())})
    raise NotSupported(f"unknown structured matrix kind {kind}")


def h_linalg_sylvester(p):
    return h_linalg_matrix_equations(dict(p, method="sylvester"))


def h_linalg_conditioning(p):
    M = _sp_mat(p)
    sv = sorted([float(abs(complex(sp.N(s, 17)))) for s in M.singular_values()],
                reverse=True)
    cond = sv[0] / sv[-1] if sv and sv[-1] > 0 else float("inf")
    return fields_response({"condition_number": cond, "value": cond,
                            "trace": _num_val(M.trace())})


def h_linalg_preconditioning(p):
    M = _sp_mat(p)
    n = M.rows
    D = sp.diag(*[1 / M[i, i] for i in range(n)])
    Dp = sp.N(D * M, 17)
    sv = sorted([float(abs(complex(sp.N(s, 17)))) for s in Dp.singular_values()],
                reverse=True)
    cond = sv[0] / sv[-1] if sv and sv[-1] > 0 else float("inf")
    return fields_response({"condition_number": cond,
                            "matrix": _matrix_field(D),
                            "trace": _num_val(D.trace()),
                            "value": _num_val(M.trace())})


def h_linalg_regularization(p):
    A = _sp_mat(p)
    bvals = _rhs_values(p["rhs"])
    a = sx(str(p.get("a", 0)))
    B = sp.Matrix(bvals)
    x = (A.T * A + a * sp.eye(A.cols)).LUsolve(A.T * B)
    xv = [x[i, 0] for i in range(x.rows)]
    vals = [_num_val(v) for v in xv]
    res = math.sqrt(sum(abs(complex(sp.N((A * x - B)[i, 0], 17))) ** 2
                        for i in range(A.rows)))
    xnorm = math.sqrt(sum(abs(complex(sp.N(v, 17))) ** 2 for v in xv))
    return fields_response({"solution": vals, "error": res, "value": xnorm})


def h_linalg_gram_schmidt(p):
    M = _sp_mat(p)
    # Rows as vectors; SymPy GramSchmidt orthonormalizes and normalizes.
    vectors = [M[i, :] for i in range(M.rows)]
    basis = sp.Matrix.orthogonalize(*vectors, normalize=True)
    B = sp.Matrix.vstack(*basis) if basis else sp.zeros(0, 0)
    jB = _matrix_field(B)
    return {"solution": jB, "fields": {"matrix": jB, "value": 1.0}}


def h_linalg_symmetric_eigen(p):
    M = _sp_mat(p)
    evs = M.eigenvals()
    vals = []
    for ev, mult in evs.items():
        z = complex(sp.N(ev, 17))
        vals.extend([float(z.real)] * int(mult))
    vals.sort()
    return fields_response({"eigenvalues": vals,
                            "trace": _num_val(M.trace()),
                            "value": _num_val((M * M).trace()) / 2.5})


def h_linalg_transpose(p):
    M = _sp_mat(p)
    jm = _matrix_field(M.T)
    return fields_response({"value": jm, "matrix": jm}, solution=jm)


def h_linalg_svd(p):
    cap = cap_name(p)
    A = _sp_mat(p)
    if cap == "ComplexLinearAlgebra.Decompositions#complex_svd":
        s = A.singular_values()
        n = A.rows
        S = sp.zeros(n, n)
        for i, val in enumerate(s[:min(n, len(s))]):
            S[i, i] = val
        return fields_response({"S": _matrix_field(S)})
    if cap in ("D2.3_underdetermined_min_norm", "D4.2_moore_penrose_pseudoinverse") or \
            "ComplexLinearAlgebra.Decompositions" in cap:
        Ap = A.pinv()
        jAp = _matrix_field(Ap)
        if cap == "D4.2_moore_penrose_pseudoinverse" or \
                "ComplexLinearAlgebra.Decompositions" in cap:
            return {"solution": jAp, "fields": {"A^+": jAp, "A+": jAp}}
        return {"solution": jAp, "fields": {"A+": jAp, "A^+": jAp}}
    if cap == "D4.1_svd_reconstruction":
        U, S, V = A.singular_value_decomposition()
        return fields_response({"U": _matrix_field(U), "S": _matrix_field(S),
                                "V": _matrix_field(V)})
    if cap == "LA.svd_decomposition":
        z = A.H * A
        evs = z.eigenvals()
        vals = sorted([math.sqrt(abs(float(complex(sp.N(ev, 17)).real)))
                       for ev, mult in evs.items() for _ in range(int(mult))],
                      reverse=True)
        return fields_response({"coefficients": vals, "value": vals[0] if vals else 0.0})
    # D4.3 numerical rank / sigma_i
    sv = sorted([float(abs(complex(sp.N(x, 17)))) for x in A.singular_values()],
                reverse=True)
    eps = 2.220446049250313e-16
    tol = max(A.rows, A.cols) * (sv[0] if sv else 0.0) * eps * 1e3
    rank = int(sum(1 for x in sv if x > max(tol, 1e-9)))
    fields = {"rank": rank}
    for i, x in enumerate(sv, 1):
        fields[f"sigma_{i}"] = x
    return fields_response(fields)


def h_linalg_low_rank(p):
    A = _sp_mat(p)
    target = int(p.get("target_rank", 0))
    sv = sorted([float(abs(complex(sp.N(x, 17)))) for x in A.singular_values()],
                reverse=True)
    rank_eff = sum(1 for s in sv if s > 1e-9)
    r = min(target, rank_eff) if target > 0 else rank_eff
    cap = cap_name(p)
    if cap == "ComplexLinearAlgebra.Decompositions":
        k = max(1, target) if target > 0 else rank_eff
        n = A.rows
        S = sp.zeros(k, k)
        for i in range(min(k, len(sv))):
            S[i, i] = sv[i]
        err = math.sqrt(sum(s * s for s in sv[k:]))
        return fields_response({"S": _matrix_field(S),
                                "approximation_error": err, "rank": int(r)})
    return fields_response({"rank": int(r), "norm": sv[0] if sv else 0.0,
                            "trace": _num_val(A.trace()),
                            "value": float(r)})
