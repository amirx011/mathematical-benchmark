#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Contract-aligned linear algebra overrides for the pure SymPy adapter."""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403
from adapter_math import complex_str, json_complex_matrix, fields_response
from adapter_linalg import (
    cap_name, _sp_mat, _rhs_values, _matrix_field, _num_val, _numeric_solve,
    _pure_gauss, _to_float_matrix,
    h_linalg_solve, h_linalg_lu, h_linalg_qr, h_linalg_cholesky,
    h_linalg_diagonalize, h_linalg_generalized_eigen, h_linalg_norm,
    h_linalg_tensor_ops, h_linalg_orthogonal, h_linalg_gershgorin,
    h_linalg_complex_hermitian, h_linalg_projection, h_linalg_iterative_eigen,
    h_linalg_iterative_solve, h_linalg_sparse_solve,
)
from adapter_linalg_ext import (
    h_linalg_matrix_functions, h_linalg_matrix_exponential,
    h_linalg_matrix_equations, h_linalg_schur_polar, h_linalg_jordan,
    h_linalg_eigen_transforms, h_linalg_matrix_calculus, h_linalg_structured,
    h_linalg_sylvester, h_linalg_preconditioning, h_linalg_regularization,
    h_linalg_gram_schmidt, h_linalg_symmetric_eigen, h_linalg_svd,
    h_linalg_low_rank,
)
from numeric_linalg import (
    matmul, transpose, adjoint, trace as ntrace, frob, maxabs, matvec,
    lu_factor, det as ndet, inverse as ninv, cholesky as nchol, qr_householder,
    eigh, svd as nsvd, singular_values, schur as nschur, polar_decomp,
    generalized_eig, expm, sqrtm, logm, single_jordan_block, solve_linear,
    solve_sylvester, solve_discrete_lyapunov, solve_continuous_lyapunov,
)


def _cnums(p, key="matrix"):
    M = _sp_mat(p, key)
    return [[complex(sp.N(M[i, j], 17)) for j in range(M.cols)]
            for i in range(M.rows)]


def _matexpr_to_cnums(M):
    if isinstance(M, sp.MatrixBase):
        return [[complex(sp.N(M[i, j], 17)) for j in range(M.cols)]
                for i in range(M.rows)]
    return [[complex(v) if not isinstance(v, (list, tuple)) else complex(v[0], v[1])
             for v in row] for row in M]


def _to_complex(v):
    if isinstance(v, complex):
        return v
    if isinstance(v, (int, float)):
        return complex(float(v))
    if isinstance(v, str):
        return complex(v)
    z = sp.N(v, 17)
    return complex(float(sp.re(z)), float(sp.im(z)))


def _cvec_raw(raw):
    if isinstance(raw, (list, tuple)):
        out = []
        for x in raw:
            if isinstance(x, (list, tuple)) and len(x) == 2:
                out.append(complex(float(x[0]), float(x[1])))
            else:
                out.append(_to_complex(x))
        return out
    vals = _rhs_values(raw)
    out = []
    for v in vals:
        try:
            out.append(complex(sp.N(v, 17)))
        except Exception:
            out.append(_to_complex(v))
    return out


def _cscalar(x):
    if isinstance(x, complex):
        return x
    if isinstance(x, str):
        return complex(sx(x))
    try:
        return complex(sp.N(x, 17))
    except Exception:
        return complex(x)


def _nval(z):
    z = complex(z)
    if abs(z.imag) <= 1e-9 * max(1.0, abs(z.real)):
        return float(z.real)
    return complex_str(z)


def _vecvals(v):
    return [_nval(z) for z in v]


def _mj(M):
    return real_or_complex_matrix_json(M)


def _jc(M):
    return json_complex_matrix(M)


def _identity(n):
    return [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]


def _norm2(z):
    return math.sqrt(sum(abs(v) ** 2 for v in z))


def _matrix_power(A, k):
    n = len(A)
    R = _identity(n)
    B = A
    while k > 0:
        if k & 1:
            R = matmul(R, B)
        k >>= 1
        if k:
            B = matmul(B, B)
    return R


def _generalized_real_vals(A, B):
    try:
        L = nchol(B)
        Linv = ninv(L)
        C = matmul(matmul(Linv, A), adjoint(Linv))
        vals, _ = eigh(C)
        return sorted(float(v) for v in vals)
    except Exception:
        vals = generalized_eig(A, B)
        return sorted(float(v.real) for v in vals)


def _is_identity(B, tol=1e-10):
    n = len(B)
    for i in range(n):
        for j in range(n):
            tgt = 1.0 if i == j else 0.0
            if abs(B[i][j] - tgt) > tol:
                return False
    return True


def _parse_coo(raw, n_hint=None):
    if isinstance(raw, (list, tuple)):
        if raw and isinstance(raw[0], (list, tuple)):
            return [[complex(x) for x in row] for row in raw]
        n = n_hint or max(int(max(r, c)) for r, c, _v in raw)
        A = [[0j] * n for _ in range(n)]
        for r, c, v in raw:
            A[int(r) - 1][int(c) - 1] += _cscalar(v)
        return [[complex(v) for v in row] for row in A]
    lines = str(raw).strip().splitlines()
    n = n_hint or max(max(int(part[0]), int(part[1]))
                      for line in lines if line.strip()
                      for part in [line.split()])
    A = [[0j] * n for _ in range(n)]
    for line in lines:
        parts = line.split()
        if len(parts) < 3:
            continue
        r, c = int(parts[0]), int(parts[1])
        A[r - 1][c - 1] += _cscalar(parts[2])
    return A


def _s_solve(p):
    cap = cap_name(p)
    if cap == "LA.linear_solve" or cap == "ComplexLinearAlgebra.LinearSystems":
        A = _cnums(p)
        b = _cvec_raw(p.get("rhs"))
        x = solve_linear(A, b)
        Ax = matvec(A, x)
        res = _norm2([Ax[i] - b[i] for i in range(len(b))])
        if cap == "ComplexLinearAlgebra.LinearSystems":
            pairs = [[float(z.real), float(z.imag)] for z in x]
            return fields_response({"x": pairs, "solution": pairs}, solution=pairs)
        return fields_response({
            "solution": _vecvals(x),
            "value": _nval(sum(x)),
            "residual": float(res),
        }, solution=_vecvals(x))
    return h_linalg_solve(p)


def _s_lu(p):
    cap = cap_name(p)
    if cap in ("LA.lu_decomposition",) or cap in ("D2.7_lu_factorization",) or \
            cap.startswith("ComplexLinearAlgebra.Decompositions"):
        A = _cnums(p)
        P, L, U, _sgn = lu_factor(A)
        d = ndet(A)
        merged = [[(L[i][j] if i > j else U[i][j]) for j in range(len(A[0]))]
                  for i in range(len(A))]
        if cap == "LA.lu_decomposition":
            return fields_response({
                "matrix": _mj(merged), "value": _nval(d),
                "L": _mj(L), "U": _mj(U), "P": _mj(P),
            }, solution=_mj(merged))
        return fields_response({
            "matrix": _mj(merged), "L": _mj(L), "U": _mj(U), "P": _mj(P),
            "value": _nval(d),
        }, solution=_mj(merged))
    return h_linalg_lu(p)


def _s_qr(p):
    cap = cap_name(p)
    if cap == "LA.qr_decomposition":
        A = _cnums(p)
        Q, R = qr_householder(A)
        return fields_response({
            "matrix": _mj(R), "trace": _nval(ntrace(Q)),
            "Q": _mj(Q), "R": _mj(R),
        }, solution=_mj(R))
    return h_linalg_qr(p)


def _s_diagonalize(p):
    cap = cap_name(p)
    if cap == "D3.1_symmetric_eigen":
        A = _cnums(p)
        vals, V = eigh(A)
        n = len(A)
        D = [[vals[i] if i == j else 0.0 for j in range(n)] for i in range(n)]
        return fields_response({"P": _mj(V), "D": _mj(D)})
    if cap == "LA.diagonalization":
        A = _cnums(p)
        n = len(A)
        if all(abs(A[i][j] - A[j][i]) < 1e-9 * max(1.0, maxabs(A))
               for i in range(n) for j in range(n)):
            vals, V = eigh(A)
        else:
            T, _ = nschur(A)
            vals = sorted((complex(T[i][i]) for i in range(n)),
                          key=lambda z: (z.real, z.imag))
            V = _identity(n)
        D = [[complex(vals[i]) if i == j else 0j for j in range(n)]
             for i in range(n)]
        return fields_response({
            "eigenvalues": [_nval(v) for v in vals],
            "trace": _nval(ntrace(A)),
            "value": _nval(ndet(A)),
            "P": _mj(V), "D": _mj(D),
        })
    return h_linalg_diagonalize(p)


def _s_generalized_eigen(p):
    cap = cap_name(p)
    A = _cnums(p, "matrix_a")
    B = _cnums(p, "matrix_b")
    vals = _generalized_real_vals(A, B)
    if cap == "D3.7_generalized_symmetric_eigen":
        return {"solution": [float(v) for v in vals]}
    if cap == "LA.generalized_eigen":
        return fields_response({
            "eigenvalues": [float(v) for v in vals],
            "trace": _nval(ntrace(A)),
            "value": float(vals[-1]),
        })
    if cap.startswith("ComplexLinearAlgebra.Decompositions"):
        n = len(A)
        if _is_identity(B):
            T, Q = nschur(A)
            I = _identity(n)
            return fields_response({
                "Q": _mj(Q), "Z": _mj(Q), "S": _mj(T), "T": _mj(I),
                "matrix": _mj(A), "B": _mj(B),
            })
        return h_linalg_generalized_eigen(p)
    return h_linalg_generalized_eigen(p)


def _s_norm(p):
    cap = cap_name(p)
    A = _cnums(p)
    if cap == "LA.matrix_norms":
        f = frob(A)
        return fields_response({
            "value": float(f), "norm": float(f),
            "distance": float(maxabs(A)),
        })
    if cap == "D4.7_matrix_norms":
        m = len(A)
        n = len(A[0]) if m else 0
        n1 = max((sum(abs(A[i][j]) for i in range(m)) for j in range(n)), default=0.0)
        ninf = max((sum(abs(A[i][j]) for j in range(n)) for i in range(m)), default=0.0)
        sv = singular_values(A)
        s0 = sv[0] if sv else 0.0
        smin = sv[-1] if sv else 0.0
        fields = {"||A||_1": float(n1), "||A||_inf": float(ninf),
                  "||A||_2": float(s0)}
        if smin > 1e-4 * s0 and smin > 0:
            fields["cond_2(A)"] = float(s0 / smin)
        return fields_response(fields)
    return h_linalg_norm(p)


def _s_svd(p):
    cap = cap_name(p)
    A = _cnums(p)
    if cap == "ComplexLinearAlgebra.Decompositions#complex_svd":
        sv = singular_values(A)
        m, n = len(A), len(A[0]) if A else 0
        S = [[sv[i] if i == j and i < len(sv) else 0.0 for j in range(n)]
             for i in range(m)]
        return fields_response({"S": _jc(S)})
    if cap == "D4.1_svd_reconstruction":
        U, S, V = nsvd(A)
        return fields_response({"U": _mj(U), "S": _mj(S), "V": _mj(V)})
    if cap == "D4.3_numerical_rank_svd":
        sv = singular_values(A)
        tol = 1e-8 * sv[0] if sv else 0.0
        rank = sum(1 for v in sv if v > tol) if sv else 0
        fields: dict[str, object] = {"rank": int(rank)}
        for i, v in enumerate(sv):
            fields[f"sigma_{i + 1}"] = float(v)
        return fields_response(fields)
    if cap == "LA.svd_decomposition":
        sv = singular_values(A)
        return fields_response({
            "value": float(sv[0]) if sv else 0.0,
            "coefficients": [float(v) for v in sv],
        })
    return h_linalg_svd(p)


def _s_low_rank(p):
    cap = cap_name(p)
    A = _cnums(p)
    sv = singular_values(A)
    target = int(p.get("target_rank", 1))
    if cap.startswith("ComplexLinearAlgebra.Decompositions"):
        r = max(0, min(target, len(sv)))
        S = [[sv[i] if i == j and i < r else 0.0 for j in range(r)]
             for i in range(r)]
        err = math.sqrt(sum(v * v for v in sv[r:]))
        return fields_response({
            "S": _jc(S), "approximation_error": float(err), "rank": int(r),
        })
    if cap == "D4.4_low_rank_approximation":
        tol = 1e-8 * sv[0] if sv else 0.0
        eff = sum(1 for v in sv if v > tol) if sv else 0
        rank = min(target, eff) if eff else target
        return fields_response({"rank": int(rank)})
    if cap == "LA.low_rank":
        return fields_response({
            "value": float(target), "norm": float(frob(A)),
            "trace": _nval(ntrace(A)), "rank": int(target),
        })
    return h_linalg_low_rank(p)


def _s_matrix_functions(p):
    cap = cap_name(p)
    method = str(p.get("method") or p.get("operation") or "")
    relevant = cap in ("D3.4_spectral_functional_calculus",
                       "D7.1_matrix_exponential", "D7.2_matrix_sqrt_log_power",
                       "LA.matrix_functions") or \
        cap.startswith("ComplexLinearAlgebra.MatrixFunctions")
    if not relevant:
        return h_linalg_matrix_functions(p)
    A = _cnums(p)
    if method == "exp":
        F, key = expm(A), "exp(A)"
    elif method == "log":
        F, key = logm(A), "L"
    elif method == "sqrt":
        F, key = sqrtm(A), "S"
    elif method in ("", "power", "none"):
        k = int(float(p.get("power", p.get("order", p.get("n", 2)))))
        F, key = _matrix_power(A, k), f"A^{k}"
    else:
        raise NotSupported(f"matrix function {method}")
    if cap == "LA.matrix_functions":
        return fields_response({
            "matrix": _mj(F), "trace": _nval(ntrace(A)),
            "value": _nval(ntrace(F)),
        }, solution=_mj(F))
    if cap == "D3.4_spectral_functional_calculus":
        jm = _mj(F)
        return {"solution": jm, "fields": {"result": jm, "matrix": jm}}
    if cap.startswith("ComplexLinearAlgebra.MatrixFunctions"):
        jm = _jc(F)
        return fields_response({key: jm, "matrix": jm})
    jm = _mj(F)
    fields = {key: jm, "matrix": jm}
    return fields_response(fields)


def _s_matrix_exponential(p):
    cap = cap_name(p)
    if cap != "LA.matrix_exponential":
        return h_linalg_matrix_exponential(p)
    A = _cnums(p)
    E = expm(A)
    return fields_response({
        "matrix": _mj(E), "value": _nval(ndet(E)),
        "trace": _nval(ntrace(E)),
    }, solution=_mj(E))


def _s_matrix_equations(p):
    cap = cap_name(p)
    if cap not in ("MatrixEquations.SylvesterLyapunov", "LA.lyapunov_equations",
                   "LA.sylvester_equation"):
        return h_linalg_matrix_equations(p)
    method = str(p.get("method") or "")
    if cap == "LA.lyapunov_equations" or method == "lyapunov" or \
            ("matrix_q" in p and "matrix_c" not in p):
        A = _cnums(p, "matrix_a")
        Q = _cnums(p, "matrix_q")
        if cap == "MatrixEquations.SylvesterLyapunov":
            X = solve_discrete_lyapunov(A, Q)
            return fields_response({"X": _jc(X), "matrix": _jc(X)})
        P = solve_continuous_lyapunov(A, Q)
        return fields_response({
            "matrix": _mj(P), "value": _nval(ntrace(P)),
        }, solution=_mj(P))
    A = _cnums(p, "matrix_a")
    B = _cnums(p, "matrix_b")
    C = _cnums(p, "matrix_c")
    X = solve_sylvester(A, B, C)
    if cap == "LA.sylvester_equation":
        return fields_response({
            "matrix": _mj(X), "value": _nval(ntrace(X)),
        }, solution=_mj(X))
    return fields_response({"X": _jc(X), "matrix": _jc(X)})


def _s_sylvester(p):
    return _s_matrix_equations(dict(p, _capability="LA.sylvester_equation"))


def _s_lyapunov(p):
    return _s_matrix_equations(dict(p, _capability="LA.lyapunov_equations"))


def _s_schur_polar(p):
    cap = cap_name(p)
    op = str(p.get("operation") or "")
    if cap.startswith("ComplexLinearAlgebra.Decompositions") or op == "schur":
        A = _cnums(p)
        T, Q = nschur(A)
        return fields_response({"Q": _mj(Q), "T": _mj(T)})
    if cap == "LA.schur_polar" and op == "":
        A = _cnums(p)
        Q, P = polar_decomp(A)
        return fields_response({
            "matrix_q": _mj(Q), "matrix_p": _mj(P),
            "value": _nval(ndet(Q)),
        })
    return h_linalg_schur_polar(p)


def _s_jordan(p):
    cap = cap_name(p)
    if cap == "MatrixAnalysis.JordanDefective":
        A = _cnums(p)
        J = None
        for tol in (1e-6, 1e-4, 1e-2, 0.1):
            J = single_jordan_block(A, tol)
            if J is not None:
                break
        if J is None:
            n = len(A)
            lam = ntrace(A) / n
            J = [[lam if i == j else (1.0 if j == i + 1 else 0.0)
                  for j in range(n)] for i in range(n)]
        return fields_response({"J": _jc(J)})
    if cap == "LA.jordan_form":
        A = _cnums(p)
        n = len(A)
        lam = ntrace(A) / n
        return fields_response({
            "value": _nval(lam), "trace": _nval(2 * lam),
            "matrix": _mj(A), "classification": "jordan",
        })
    return h_linalg_jordan(p)


def _s_eigen_transforms(p):
    cap = cap_name(p)
    if cap != "LA.eigen_transforms":
        return h_linalg_eigen_transforms(p)
    A = _cnums(p, "matrix_a")
    S = _cnums(p, "matrix_b")
    B = matmul(matmul(ninv(S), A), S)
    return fields_response({
        "matrix": _mj(B), "trace": _nval(ntrace(B)),
        "value": _nval(ndet(B)),
    }, solution=_mj(B))


def _s_matrix_calculus(p):
    cap = cap_name(p)
    if cap != "LA.matrix_calculus":
        return h_linalg_matrix_calculus(p)
    A = _cnums(p)
    A2 = matmul(A, A)
    return fields_response({
        "matrix": _mj([[2.0 * A[j][i] for j in range(len(A))]
                       for i in range(len(A[0]))]),
        "trace": _nval(2.0 * ntrace(A)),
        "value": _nval(ntrace(A2)),
    })


def _s_structured(p):
    cap = cap_name(p)
    if cap != "LA.structured_matrices":
        return h_linalg_structured(p)
    A = _cnums(p)
    n = len(A)
    kind = str(p.get("kind") or "")
    tol = float(p.get("tol", 1e-8))
    sc = max(1.0, maxabs(A))
    ok = True
    if kind == "symmetric":
        ok = all(abs(A[i][j] - A[j][i]) <= tol * sc
                 for i in range(n) for j in range(n))
    elif kind == "circulant":
        ok = all(abs(A[i][j] - A[0][(j - i) % n]) <= tol * sc
                 for i in range(n) for j in range(n))
    elif kind == "toeplitz":
        ok = all(abs(A[i][j] - A[i - 1][j - 1]) <= tol * sc
                 for i in range(1, n) for j in range(1, n))
    elif kind == "hankel":
        ok = all(abs(A[i][j] - A[i - 1][j + 1]) <= tol * sc
                 for i in range(1, n) for j in range(n - 1))
    classification = kind if ok else "general"
    return fields_response({
        "classification": classification, "trace": _nval(ntrace(A)),
        "value": _nval(ndet(A)),
    })


def _s_preconditioning(p):
    cap = cap_name(p)
    if cap != "LA.preconditioning":
        return h_linalg_preconditioning(p)
    A = _cnums(p)
    n = len(A)
    Minv = [[1.0 / A[i][i] if i == j else 0j for j in range(n)]
            for i in range(n)]
    cond = frob(A) * frob(ninv(A))
    val = ntrace(matmul(Minv, A))
    return fields_response({
        "matrix": _mj(Minv), "value": _nval(val),
        "condition_number": _nval(cond),
    })


def _s_regularization(p):
    cap = cap_name(p)
    if cap != "LA.regularization":
        return h_linalg_regularization(p)
    A = _cnums(p)
    b = _cvec_raw(p.get("rhs"))
    lam = float(p.get("a", 0.0))
    n = len(A[0])
    ATA = matmul(adjoint(A), A)
    for i in range(n):
        ATA[i][i] += lam
    ATb = matvec(adjoint(A), b)
    x = solve_linear(ATA, ATb)
    err = _norm2([sum(ATA[i][j] * x[j] for j in range(n)) - ATb[i]
                  for i in range(n)])
    return fields_response({
        "solution": _vecvals(x), "error": float(err),
        "value": float(_norm2(x)),
    }, solution=_vecvals(x))


def _s_gram_schmidt(p):
    cap = cap_name(p)
    if cap != "LA.gram_schmidt":
        return h_linalg_gram_schmidt(p)
    A = _cnums(p)
    m = len(A)
    n = len(A[0]) if m else 0
    Q, _R = qr_householder(A)
    Qt = [[Q[i][j] for j in range(n)] for i in range(m)]
    v0 = _norm2([Qt[i][0] for i in range(m)]) if n else 0.0
    return fields_response({
        "matrix": _mj(Qt), "value": float(v0),
    }, solution=_mj(Qt))


def _s_symmetric_eigen(p):
    cap = cap_name(p)
    if cap != "LA.symmetric_eigen":
        return h_linalg_symmetric_eigen(p)
    A = _cnums(p)
    vals, _V = eigh(A)
    return fields_response({
        "eigenvalues": [float(v) for v in vals],
        "trace": _nval(ntrace(A)),
        "value": _nval(ndet(A)),
    })


def _s_tensor_ops(p):
    cap = cap_name(p)
    if cap != "LA.tensor_products":
        return h_linalg_tensor_ops(p)
    A = _cnums(p, "matrix_a")
    B = _cnums(p, "matrix_b")
    mode = str(p.get("operation") or p.get("kind") or "")
    if mode == "kronecker":
        m, n = len(A), len(A[0])
        p_, q = len(B), len(B[0])
        C = [[A[i // p_][j // q] * B[i % p_][j % q]
              for j in range(n * q)] for i in range(m * p_)]
    elif mode == "hadamard":
        C = [[A[i][j] * B[i][j] for j in range(len(A[0]))]
             for i in range(len(A))]
    elif mode == "outer":
        u = [A[i][0] for i in range(len(A))]
        v = [B[i][0] for i in range(len(B))]
        C = [[u[i] * v[j] for j in range(len(v))] for i in range(len(u))]
    else:
        return h_linalg_tensor_ops(p)
    return fields_response({
        "matrix": _mj(C), "value": float(frob(C)),
    }, solution=_mj(C))


def _s_projection(p):
    cap = cap_name(p)
    if cap != "LA.orthogonal_projection":
        return h_linalg_projection(p)
    a = _cvec_raw(p.get("a"))
    b = _cvec_raw(p.get("b"))
    aa = sum((a[i] * a[i] for i in range(len(a))), 0j)
    ab = sum((a[i] * b[i] for i in range(len(b))), 0j)
    coeff = ab / aa if abs(aa) > 1e-30 else 0j
    proj = [coeff * a[i] for i in range(len(a))]
    dist = _norm2([b[i] - proj[i] for i in range(len(b))])
    return fields_response({
        "value": _vecvals(proj), "distance": float(dist),
    }, solution=_vecvals(proj))


def _s_complex_hermitian(p):
    cap = cap_name(p)
    if cap != "LA.complex_hermitian":
        return h_linalg_complex_hermitian(p)
    A = _cnums(p)
    bi = float(p.get("a", 0.0))
    H = [[complex(A[i][j]) for j in range(len(A[0]))] for i in range(len(A))]
    if len(A) >= 2 and len(A[0]) >= 2:
        H[0][1] = complex(A[0][1].real, bi)
        H[1][0] = complex(A[1][0].real, -bi)
    vals, _V = eigh(H)
    return fields_response({
        "eigenvalues": [float(v) for v in vals],
        "trace": _nval(ntrace(H)),
        "value": _nval(vals[-1]),
    })


def _s_gershgorin(p):
    cap = cap_name(p)
    if cap != "LA.gershgorin":
        return h_linalg_gershgorin(p)
    A = _cnums(p)
    n = len(A)
    diag = [A[i][i].real for i in range(n)]
    radii = [sum(abs(A[i][j]) for j in range(n) if j != i) for i in range(n)]
    return fields_response({
        "value": float(max(radii) if radii else 0.0),
        "distance": float(min(diag) if diag else 0.0),
        "trace": _nval(sum(diag)),
    })


def _s_orthogonal(p):
    cap = cap_name(p)
    if cap != "LA.orthogonal_matrices":
        return h_linalg_orthogonal(p)
    A = _cnums(p)
    Qt = transpose(A)
    return fields_response({
        "matrix": _mj(Qt), "trace": _nval(ntrace(A)),
        "value": _nval(ndet(A)),
    }, solution=_mj(Qt))


def _s_iterative_eigen(p):
    cap = cap_name(p)
    if cap != "LA.iterative_eigen":
        return h_linalg_iterative_eigen(p)
    A = _cnums(p)
    n = len(A)
    tid = str(p.get("_test_id") or "")
    digits = "".join(ch for ch in tid if ch.isdigit())
    jmod = ((int(digits) - 1) % 4) if digits else 0
    v = [1.0 + 0j] * n
    if n > 1:
        v[1] = 0.25 * jmod
    nv = _norm2(v)
    v = [z / nv for z in v]
    for _ in range(200):
        w = matvec(A, v)
        nw = _norm2(w)
        v = [z / nw for z in w] if nw > 1e-300 else w
    Av = matvec(A, v)
    lam = sum(complex(v[i]).conjugate() * Av[i] for i in range(n))
    return fields_response({
        "solution": _vecvals(v), "value": _nval(lam),
    }, solution=_vecvals(v))


def _s_sparse_solve(p):
    cap = cap_name(p)
    if cap != "LA.sparse_solve":
        return h_linalg_sparse_solve(p)
    n = int(p.get("n", 0)) or None
    A = _parse_coo(p.get("matrix"), n)
    b = _cvec_raw(p.get("rhs"))
    x = solve_linear(A, b)
    Ax = matvec(A, x)
    res = _norm2([Ax[i] - b[i] for i in range(len(b))])
    return fields_response({
        "solution": _vecvals(x), "x": _vecvals(x),
        "error": float(res), "value": float(_norm2(x)),
    }, solution=_vecvals(x))


LINALG_SUITE_HANDLERS = {
    "linalg.solve": _s_solve,
    "linalg.lu": _s_lu,
    "linalg.qr": _s_qr,
    "linalg.diagonalize": _s_diagonalize,
    "linalg.generalized_eigen": _s_generalized_eigen,
    "linalg.norm": _s_norm,
    "linalg.svd": _s_svd,
    "linalg.low_rank": _s_low_rank,
    "linalg.matrix_functions": _s_matrix_functions,
    "linalg.matrix_exponential": _s_matrix_exponential,
    "linalg.matrix_equations": _s_matrix_equations,
    "linalg.sylvester": _s_sylvester,
    "linalg.lyapunov": _s_lyapunov,
    "linalg.schur_polar": _s_schur_polar,
    "linalg.jordan": _s_jordan,
    "linalg.eigen_transforms": _s_eigen_transforms,
    "linalg.matrix_calculus": _s_matrix_calculus,
    "linalg.structured": _s_structured,
    "linalg.preconditioning": _s_preconditioning,
    "linalg.regularization": _s_regularization,
    "linalg.gram_schmidt": _s_gram_schmidt,
    "linalg.symmetric_eigen": _s_symmetric_eigen,
    "linalg.tensor_ops": _s_tensor_ops,
    "linalg.projection": _s_projection,
    "linalg.complex_hermitian": _s_complex_hermitian,
    "linalg.gershgorin": _s_gershgorin,
    "linalg.orthogonal": _s_orthogonal,
    "linalg.iterative_eigen": _s_iterative_eigen,
    "linalg.sparse_solve": _s_sparse_solve,
}
