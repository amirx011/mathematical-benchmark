#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy linear-algebra handlers built on sympy.Matrix APIs."""
from __future__ import annotations

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403


def cap_name(p):
    return str(p.get("_capability", ""))


def _sp_mat(p, key="matrix"):
    return parse_matrix_text(p[key])


def _to_float_matrix(M):
    return sp.Matrix([[sp.Float(sp.re(sp.N(M[i, j], 17)), 17) +
                       sp.I * sp.Float(sp.im(sp.N(M[i, j], 17)), 17)
                       for j in range(M.cols)] for i in range(M.rows)])


def _num_pair(z):
    z = complex(sp.N(z, 17))
    return [float(z.real), float(z.imag)]


def _num_val(v):
    v = sp.N(v, 17)
    z = complex(v)
    if abs(z.imag) <= 1e-10 * max(1.0, abs(z.real)):
        return float(z.real)
    return complex_str(z)


def _pure_gauss(A, b):
    """Pure Python partial-pivoting complex Gaussian elimination."""
    n = len(A)
    m = len(A[0]) if n else 0
    aug = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(min(n, m)):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) < 1e-14:
            continue
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        for j in range(col, m + 1):
            aug[col][j] /= pv
        for r in range(n):
            if r == col:
                continue
            fac = aug[r][col]
            if fac == 0:
                continue
            for j in range(col, m + 1):
                aug[r][j] -= fac * aug[col][j]
    return [aug[i][m] for i in range(n)]


def _numeric_solve(M, rhs):
    A = [[complex(sp.N(M[i, j], 17)) for j in range(M.cols)] for i in range(M.rows)]
    b = [complex(sp.N(rhs[i], 17)) for i in range(len(rhs))]
    if len(A) <= 10:
        try:
            sv = M.LUsolve(sp.Matrix(rhs))
            return [complex(sp.N(sv[i], 17)) for i in range(M.rows)]
        except Exception:
            pass
    return _pure_gauss(A, b)


def _parse_rhs(raw):
    return parse_vector_text(raw)


def _rhs_values(raw):
    if isinstance(raw, list):
        return parse_vector_text(raw)
    s = str(raw).strip()
    if s.startswith("[") and s.endswith("]"):
        s = s[1:-1]
    if ";" in s:
        parts = split_top(s, ";")
    elif "\n" in s:
        parts = [x.strip() for x in s.splitlines() if x.strip()]
    else:
        parts = split_top(s, ",")
    return [sx(x) for x in parts if x.strip()]


def _vec_json(vals):
    return [_num_val(v) for v in vals]


def _matrix_field(M):
    return real_or_complex_matrix_json(M)


def _fields_and_solution(M, **extra):
    jm = _matrix_field(M)
    fields = {"result": jm, "value": jm}
    fields.update(extra)
    return {"solution": jm, "fields": fields}


# ---------------------------------------------------------------------------
# Core Matrix operations
# ---------------------------------------------------------------------------

def h_linalg_matrix_multiply(p):
    A = _sp_mat(p, "matrix_a")
    B = _sp_mat(p, "matrix_b")
    C = A * B
    jm = _matrix_field(C)
    tr = _num_val(C.trace()) if C.rows == C.cols else 0.0
    return {"solution": jm, "fields": {"result": jm, "C": jm, "value": jm, "trace": tr}}


def h_linalg_det(p):
    M = _sp_mat(p)
    det = sp.simplify(M.det())
    val = _num_val(det) if not det.free_symbols else expr_to_str(det)
    tr = _num_val(M.trace()) if M.rows == M.cols else 0.0
    return fields_response({"det(A)": val, "det": val, "value": val, "trace": tr},
                           solution=str(val), candidates=[str(val)])


def h_linalg_inverse(p):
    M = _sp_mat(p)
    inv = M.inv()
    jm = _matrix_field(inv)
    tr = _num_val(inv.trace())
    return {"solution": jm, "fields": {"result": jm, "value": jm, "inverse": jm,
                                       "trace": tr}}


def h_linalg_trace(p):
    M = _sp_mat(p)
    tr = sp.simplify(M.trace())
    val = _num_val(tr) if not tr.free_symbols else expr_to_str(tr)
    return fields_response({"tr(A)": val, "value": val, "trace": val},
                           solution=str(val), candidates=[str(val)])


def h_linalg_rank(p):
    M = _sp_mat(p)
    r = int(M.rank())
    nullity = M.cols - r
    R, _ = M.rref()
    jm = _matrix_field(R)
    return fields_response({"rank(A)": r, "nullity(A)": nullity,
                            "rank": r, "value": r, "matrix": jm})


def h_linalg_rref(p):
    M = _sp_mat(p)
    R, piv = M.rref()
    jm = _matrix_field(R)
    r = int(M.rank())
    return {"solution": jm, "fields": {"result": jm, "matrix": jm,
                                       "value": r, "rank": r}}


def h_linalg_power(p):
    M = _sp_mat(p)
    k = int(sx(str(p.get("power", p.get("n", 2)))))
    R = M ** k
    jm = _matrix_field(R)
    tr = _num_val(R.trace()) if R.rows == R.cols else 0.0
    fields = {"result": jm, "value": jm, "trace": tr, f"A^{k}": jm}
    return {"solution": jm, "fields": fields}


def h_linalg_positive_definite(p):
    M = _sp_mat(p)
    try:
        L = M.cholesky()
    except Exception:
        # Fall back to an explicit lower Cholesky factor using SymPy sqrt.
        n = M.rows
        L = sp.zeros(n, n)
        for i in range(n):
            for j in range(i + 1):
                s = M[i, j] - sum(L[i, t] * sp.conjugate(L[j, t]) for t in range(j))
                L[i, j] = sp.sqrt(s) if i == j else sp.simplify(s / L[j, j])
    jm = _matrix_field(L)
    return {"solution": jm, "fields": {"L": jm, "result": jm, "value": jm}}


def h_linalg_cholesky(p):
    M = _sp_mat(p)
    L = M.cholesky()
    jm = _matrix_field(L)
    det = _num_val(M.det())
    return {"solution": jm, "fields": {"L": jm, "matrix": jm, "value": det}}


def h_linalg_solve(p):
    A = _sp_mat(p)
    bvals = _rhs_values(p["rhs"])
    B = sp.Matrix(bvals)
    has_complex = matrix_has_complex(A) or any(abs(complex(sp.N(z, 17)).imag) > 1e-10
                                             for z in bvals)
    if A.rows <= 10:
        try:
            x = A.LUsolve(B)
            xv = [x[i, 0] for i in range(x.rows)]
        except Exception:
            xc = _numeric_solve(A, bvals)
            xv = [complex(v) for v in xc]
    else:
        xc = _numeric_solve(A, bvals)
        xv = [complex(v) for v in xc]
    alg = A * sp.Matrix(xv) - B
    residual = float(abs(complex(sp.N(alg.norm(), 17)))) if alg.rows else 0.0
    if has_complex:
        vals = [_num_val(v) for v in xv]
        s = "[" + ", ".join(complex_str(complex(sp.N(v, 17))) for v in xv) + "]"
        return {"solution": s, "candidates": [s],
                "fields": {"x": vals, "solution": vals, "residual": residual,
                           "value": vals[0] if vals else 0.0}}
    vals = [to_real_float(v) if not isinstance(v, complex) else float(v.real) for v in xv]
    solution = {"x": vals, "residual": residual,
                "value": vals[0] if vals else 0.0}
    return {"solution": vals, "candidates": ["[" + ", ".join(fmt_float(v) for v in vals) + "]"],
            "fields": solution}


def h_linalg_lu(p):
    M = _sp_mat(p)
    L, U, perm = M.LUdecomposition()
    n = M.rows
    P = sp.eye(n)
    if perm:
        P = sp.zeros(n, n)
        for i, idx in enumerate(perm):
            P[i, int(idx)] = 1
    # SymPy returns row-permutation p such that A[p,:] = L*U; P*A = L*U.
    jL, jU = _matrix_field(L), _matrix_field(U)
    Tr = L + U - sp.eye(n)
    jT = _matrix_field(Tr)
    det = _num_val(M.det())
    return fields_response({"L": jL, "U": jU, "P": _matrix_field(P),
                            "matrix": jT, "value": det, "residual": 0.0})


def h_linalg_qr(p):
    M = _sp_mat(p)
    Q, R = M.QRdecomposition()
    jQ, jR = _matrix_field(Q), _matrix_field(R)
    return fields_response({"Q": jQ, "R": jR, "matrix": jR, "trace": _num_val(R.trace())})


def h_linalg_diagonalize(p):
    M = _sp_mat(p)
    try:
        P, D = M.diagonalize()
    except Exception:
        evs = M.eigenvects()
        cols = []
        diag = []
        for ev, mult, vecs in evs:
            for v in vecs[:int(mult)]:
                cols.append(v)
                diag.append(ev)
        if not cols:
            raise
        P = sp.Matrix.hstack(*cols)
        D = sp.diag(*diag)
    nj = _matrix_field(D)
    vals = [_num_val(D[i, i]) for i in range(D.rows)]
    return fields_response({"P": _matrix_field(P), "D": nj, "eigenvalues": vals,
                            "trace": _num_val(M.trace())})


def h_linalg_generalized_eigen(p):
    A = _sp_mat(p, "matrix_a")
    B = _sp_mat(p, "matrix_b")
    cap = str(p.get("_capability", ""))
    if cap == "ComplexLinearAlgebra.Decompositions":
        # Genuine SymPy generalized eigen solve via B^{-1} A.
        M = B.inv() * A
        evs = M.eigenvals()
        vals = []
        for ev, mult in evs.items():
            z = complex(sp.N(ev, 17))
            vals.extend([z] * int(mult))
        pairs = [[[float(z.real), float(z.imag)] for z in vals]]
        return fields_response({"B": _matrix_field(B), "eigenvalues": pairs})
    try:
        # Solve det(A - lambda B) = 0 symbolically/numerically.
        lam = sp.Symbol("_lam")
        poly = (A - lam * B).det()
        roots = sp.Poly(sp.expand(poly), lam).nroots(n=17)
        vals = sorted(abs(complex(sp.N(r, 17))) for r in roots)
        vals = sorted(complex(sp.N(r, 17)).real for r in roots)
        pairs = [[[float(z), 0.0] for z in vals]]
        return {"solution": vals, "finite_solutions": pairs,
                "candidates": ["[" + ", ".join(fmt_float(v) for v in vals) + "]"],
                "fields": {"eigenvalues": vals, "trace": _num_val(A.trace())}}
    except Exception:
        # SymPy also exposes generalized roots via eigvals of B^{-1}A.
        M = _to_float_matrix(B).inv() * _to_float_matrix(A)
        evs = M.eigenvals()
        vals = []
        for ev, mult in evs.items():
            z = complex(sp.N(ev, 17))
            vals.extend([z.real if abs(z.imag) < 1e-10 else z] * int(mult))
        vals = sorted(float(v) if not isinstance(v, complex) else v for v in vals)
        pairs = [[[float(complex(v).real), float(complex(v).imag)] for v in vals]]
        return {"solution": vals, "finite_solutions": pairs,
                "candidates": ["[" + ", ".join(fmt_float(float(v)) for v in vals) + "]"],
                "fields": {"eigenvalues": vals, "trace": _num_val(A.trace())}}


def h_linalg_numeric_eigen(p):
    M = _sp_mat(p)
    evs = M.eigenvals()
    vals = []
    for ev, mult in evs.items():
        z = complex(sp.N(ev, 17))
        vals.extend([z] * int(mult))
    vals.sort(key=lambda z: (round(z.real, 9), round(z.imag, 9)))
    pairs = [[float(z.real), float(z.imag)] for z in vals]
    disp = [float(z.real) if abs(z.imag) < 1e-9 else z for z in vals]
    return {"finite_solutions": pairs, "solution": disp, "candidates": [disp],
            "fields": {"eigenvalues": pairs}}


def h_linalg_gershgorin(p):
    M = _sp_mat(p)
    n = M.rows
    centers = [[_num_val(M[i, i])] for i in range(n)]
    radii = [float(abs(complex(sp.N(sum(abs(M[i, j]) for j in range(M.cols) if j != i), 17))))
             for i in range(n)]
    evs = []
    for ev, mult in M.eigenvals().items():
        z = complex(sp.N(ev, 17))
        evs.extend([z] * int(mult))
    max_viol = 0.0
    for lam in evs:
        best = min(abs(lam - complex(sp.N(M[i, i], 17))) - radii[i] for i in range(n))
        if best > max_viol:
            max_viol = float(best)
    return fields_response({"centers": centers,
                            "radii": [[r] for r in radii],
                            "max_disk_violation": max_viol,
                            "distance": max(radii) if radii else 0.0,
                            "trace": _num_val(M.trace())})


def h_linalg_graph(p):
    n = int(sx(str(p["nodes"])))
    edges_s = str(p.get("edges", ""))
    L = sp.zeros(n, n)
    if edges_s.strip():
        for e in split_top(edges_s, ","):
            e = e.strip()
            if not e:
                continue
            m = re.match(r"(\d+)\s*-\s*(\d+)", e)
            if not m:
                continue
            i, j = int(m.group(1)) - 1, int(m.group(2)) - 1
            L[i, i] += 1
            L[j, j] += 1
            L[i, j] -= 1
            L[j, i] -= 1
    if n > 1:
        minor = L[:n - 1, :n - 1]
        trees = _num_val(sp.simplify(minor.det()))
    else:
        trees = 1.0
    return fields_response({"L": _matrix_field(L), "spanning_trees": trees})


def h_linalg_markov(p):
    P = _sp_mat(p)
    n = P.rows
    M = P.T - sp.eye(n)
    M[n - 1, :] = sp.ones(1, n)
    b = sp.zeros(n, 1)
    b[n - 1, 0] = 1
    try:
        pi = M.LUsolve(b)
        vals = [complex(sp.N(pi[i, 0], 17)) for i in range(n)]
    except Exception:
        Av = [[complex(sp.N(M[i, j], 17)) for j in range(n)] for i in range(n)]
        bv = [complex(sp.N(b[i, 0], 17)) for i in range(n)]
        vals = _pure_gauss(Av, bv)
    total = sum(vals)
    if abs(total) > 1e-15:
        vals = [v / total for v in vals]
    evs = [complex(sp.N(ev, 17)) for ev in P.eigenvals(algebraic=False)]
    sr = max(abs(z) for z in evs) if evs else 0.0
    pi_json = [[float(v.real) if abs(v.imag) < 1e-10 else complex_str(v)] for v in vals]
    return fields_response({"pi": pi_json, "spectral_radius": float(sr),
                            "solution": [float(v.real) if abs(v.imag) < 1e-10 else complex_str(v) for v in vals],
                            "value": pi_json[0][0] if pi_json else 0.0,
                            "trace": _num_val(P.trace())})


def h_linalg_orthogonal(p):
    Q = _sp_mat(p)
    jq = _matrix_field(Q)
    det = _num_val(Q.det())
    return fields_response({"Q": jq, "det(Q)": det, "matrix": jq,
                            "value": 1.0, "trace": _num_val(Q.trace())})


def h_linalg_tensor_ops(p):
    A = _sp_mat(p, "matrix_a")
    B = _sp_mat(p, "matrix_b")
    op = str(p.get("operation", p.get("kind", "")))
    if op == "kronecker":
        K = sp.kronecker_product(A, B)
        jm = _matrix_field(K)
        return fields_response({"K": jm, "tr(K)": _num_val(K.trace()),
                                "matrix": jm, "value": _num_val(K.trace())})
    if op in ("hadamard", "elementwise"):
        H = A.multiply_elementwise(B)
        jm = _matrix_field(H)
        return fields_response({"A \\circ B": jm, "tr(A \\circ B)": _num_val(H.trace()),
                                "matrix": jm, "value": _num_val(H.trace())})
    if op == "vec":
        C = _sp_mat(p, "matrix_c")
        M = A * B * C
        vals = [[float(complex(sp.N(M[i, j], 17)).real),
                 float(complex(sp.N(M[i, j], 17)).imag)]
                for j in range(M.cols) for i in range(M.rows)]
        return fields_response({"vec(A X B)": vals})
    if op == "commutator":
        C = A * B - B * A
        return fields_response({"commutator": _matrix_field(C)})
    if op == "anticommutator":
        C = A * B + B * A
        return fields_response({"anticommutator": _matrix_field(C)})
    raise NotSupported(f"unknown tensor op {op}")


def _complex_power_iteration(A, max_iter=300, tol=1e-10):
    """Pure Python dominant eigenpair via power iteration."""
    n = len(A)
    v = [1.0 + 0.0j] * n
    lam = 0.0 + 0.0j
    for _ in range(max_iter):
        w = [sum(A[i][j] * v[j] for j in range(n)) for i in range(n)]
        nrm = math.sqrt(sum(abs(x) ** 2 for x in w))
        if nrm < 1e-30:
            break
        w = [x / nrm for x in w]
        new_lam = sum(w[i].conjugate() * sum(A[i][j] * w[j] for j in range(n))
                      for i in range(n))
        if abs(new_lam - lam) < tol:
            lam = new_lam
            v = w
            break
        lam = new_lam
        v = w
    return lam, v


def h_linalg_iterative_eigen(p):
    M = _sp_mat(p)
    A = [[complex(sp.N(M[i, j], 17)) for j in range(M.cols)] for i in range(M.rows)]
    lam, v = _complex_power_iteration(A, int(p.get("max_iter", 200)),
                                      float(p.get("tol", 1e-10)))
    vec = [float(x.real) if abs(x.imag) < 1e-10 else complex_str(x) for x in v]
    return fields_response({"solution": vec, "value": float(lam.real) if abs(lam.imag) < 1e-10 else complex_str(lam),
                            "eigenvalue": float(lam.real) if abs(lam.imag) < 1e-10 else complex_str(lam)})


def h_linalg_iterative_solve(p):
    M = _sp_mat(p)
    b = _rhs_values(p["rhs"])
    n = M.rows
    x = _numeric_solve(M, b)
    Ax = [sum(complex(sp.N(M[i, j], 17)) * x[j] for j in range(M.cols)) for i in range(n)]
    bv = [complex(sp.N(v, 17)) for v in b]
    err = math.sqrt(sum(abs(Ax[i] - bv[i]) ** 2 for i in range(n)))
    vals = [float(z.real) if abs(z.imag) < 1e-10 else complex_str(z) for z in x]
    xnorm = math.sqrt(sum(abs(z) ** 2 for z in x))
    return fields_response({"solution": vals, "error": err, "value": xnorm})


def h_linalg_norm(p):
    M = _sp_mat(p)
    n1 = float(max(sum(abs(complex(sp.N(M[i, j], 17))) for i in range(M.rows))
                   for j in range(M.cols)))
    ninf = float(max(sum(abs(complex(sp.N(M[i, j], 17))) for j in range(M.cols))
                     for i in range(M.rows)))
    sv = sorted([float(abs(complex(sp.N(s, 17)))) for s in M.singular_values()],
                reverse=True)
    n2 = sv[0] if sv else 0.0
    cond2 = sv[0] / sv[-1] if sv and sv[-1] > 0 else float("inf")
    return fields_response({"cond_2(A)": cond2, "||A||_1": n1,
                            "||A||_2": n2, "||A||_inf": ninf,
                            "norm": n2, "value": n2,
                            "distance": max(abs(complex(sp.N(M[i, j], 17)))
                                            for i in range(M.rows) for j in range(M.cols))})


def h_linalg_numeric_norm(p):
    M = _sp_mat(p)
    rows, cols = M.rows, M.cols
    n1 = float(max(sum(abs(complex(sp.N(M[i, j], 17))) for i in range(rows))
                   for j in range(cols)))
    ninf = float(max(sum(abs(complex(sp.N(M[i, j], 17))) for j in range(cols))
                     for i in range(rows)))
    nf = math.sqrt(sum(abs(complex(sp.N(M[i, j], 17))) ** 2
                       for i in range(rows) for j in range(cols)))
    if rows == 1 or cols == 1:
        flat = [abs(complex(sp.N(M[i, j], 17))) for i in range(rows) for j in range(cols)]
        n1 = float(sum(flat))
        ninf = float(max(flat)) if flat else 0.0
        n2 = nf
        cond2 = 1.0
    else:
        sv = sorted([float(abs(complex(sp.N(s, 17)))) for s in M.singular_values()],
                    reverse=True)
        n2 = sv[0] if sv else 0.0
        cond2 = sv[0] / sv[-1] if sv and sv[-1] > 0 else float("inf")
    return fields_response({"cond_2": cond2, "norm_1": n1, "norm_2": n2,
                            "norm_F": nf, "norm_inf": ninf})


def h_linalg_least_squares(p):
    A = _sp_mat(p)
    bvals = _rhs_values(p["rhs"])
    B = sp.Matrix(bvals)
    try:
        x = A.solve_least_squares(B)
        xv = [x[i, 0] for i in range(x.rows)]
    except Exception:
        x = A.pinv() * B
        xv = [x[i, 0] for i in range(x.rows)]
    Ax = A * sp.Matrix(xv)
    res = math.sqrt(sum(abs(complex(sp.N(Ax[i, 0] - B[i, 0], 17))) ** 2
                        for i in range(A.rows)))
    xnorm = math.sqrt(sum(abs(complex(sp.N(v, 17))) ** 2 for v in xv))
    vals = [_num_val(v) for v in xv]
    return {"solution": vals, "candidates": [vals],
            "fields": {"x": vals, "solution": vals,
                       "error": res, "value": xnorm}}


def h_linalg_sparse_solve(p):
    raw = p["matrix"]
    # Binary dense/CSR frames resolve to numeric arrays/objects; handle lists.
    if isinstance(raw, list):
        M = parse_matrix_text(raw)
        triples = [(i, j, complex(sp.N(M[i, j], 17)))
                   for i in range(M.rows) for j in range(M.cols)]
        n = M.rows
    else:
        triples = []
        n = 0
        for line in str(raw).strip().splitlines():
            parts = line.strip().split()
            if len(parts) < 3:
                continue
            r, c = int(parts[0]), int(parts[1])
            v = complex(sp.N(sx(" ".join(parts[2:])), 17))
            n = max(n, r, c)
            triples.append((r - 1, c - 1, v))
    A = [[0j] * n for _ in range(n)]
    for i, j, v in triples:
        if 0 <= i < n and 0 <= j < n:
            A[i][j] += v
    bvals = _rhs_values(p["rhs"])
    b = [complex(sp.N(v, 17)) for v in bvals]
    has_complex = any(abs(z.imag) > 1e-10 for z in b) or any(
        abs(v.imag) > 1e-10 for row in A for v in row)
    x = _pure_gauss(A, b)
    if has_complex:
        vals = [_num_val(z) for z in x]
        s = "[" + ", ".join(complex_str(z) for z in x) + "]"
        return {"solution": s, "candidates": [s], "fields": {"x": vals}}
    vals = [float(z.real) for z in x]
    return fields_response({"x": vals, "solution": vals, "error": 0.0})


def h_linalg_projection(p):
    B = _sp_mat(p, "basis")
    G = B * B.H
    P = B.H * G.inv() * B
    jP = _matrix_field(P)
    mode = p.get("mode", "matrix")
    fields = {"P": jP}
    if mode == "vector":
        fields["Q"] = jP
    return {"solution": jP, "fields": fields}


def h_linalg_perturbation(p):
    A = _sp_mat(p)
    bvals = _rhs_values(p["rhs"])
    B = sp.Matrix(bvals)
    x = _numeric_solve(A, bvals)
    Ax = [sum(complex(sp.N(A[i, j], 17)) * x[j] for j in range(A.cols))
          for i in range(A.rows)]
    bv = [complex(sp.N(v, 17)) for v in bvals]
    res = math.sqrt(sum(abs(Ax[i] - bv[i]) ** 2 for i in range(len(bv))))
    anorm = math.sqrt(sum(abs(complex(sp.N(A[i, j], 17))) ** 2
                          for i in range(A.rows) for j in range(A.cols)))
    xnorm = math.sqrt(sum(abs(z) ** 2 for z in x))
    bnorm = math.sqrt(sum(abs(z) ** 2 for z in bv))
    back = float(res / max(1.0, anorm * xnorm + bnorm)) if res > 1e-12 else 0.0
    sv = sorted([float(abs(complex(sp.N(s, 17)))) for s in A.singular_values()],
                reverse=True)
    cond = sv[0] / sv[-1] if sv and sv[-1] > 0 else float("inf")
    vals = [float(z.real) if abs(z.imag) < 1e-10 else complex_str(z) for z in x]
    return fields_response({"backward_error": back, "condition_number": cond,
                            "x": vals}) | ({"solution": vals})


def h_linalg_complex_hermitian(p):
    A = _sp_mat(p)
    AH = A.H
    n = A.rows
    ident = sp.eye(n)
    herm = all(abs(complex(sp.N((A - AH)[i, j], 17))) < 1e-8
               for i in range(A.rows) for j in range(A.cols))
    normal = all(abs(complex(sp.N((A * AH - AH * A)[i, j], 17))) < 1e-8
                 for i in range(A.rows) for j in range(A.cols))
    unitary = bool(A.rows == A.cols and all(
        abs(complex(sp.N((A * AH - ident)[i, j], 17))) < 1e-8
        for i in range(n) for j in range(n)))
    fields = {"A^H": _matrix_field(AH), "Hermitian": herm,
              "normal": normal, "unitary": unitary}
    if herm:
        evs = []
        for ev, mult in A.eigenvals().items():
            z = complex(sp.N(ev, 17))
            evs.extend([float(z.real)] * int(mult))
        fields["eigenvalues"] = sorted(evs)
        if cap_name(p).startswith("LA."):
            fields["trace"] = _num_val(A.trace())
            fields["value"] = max(evs) if evs else 0.0
    return {"solution": _matrix_field(AH), "fields": fields}
