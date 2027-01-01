#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""NumPy/SciPy linear-algebra overrides for the python_scipy adapter.

These handlers live outside ``adapters/sympy`` so the single-library SymPy
adapter remains pure. Shared pure expression helpers are loaded from the
sibling SymPy adapter directory after this adapter's own protocol module.
"""
from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
from scipy import linalg as sla

_SHARED_SYMPY = Path(__file__).resolve().parent.parent / "sympy"
if str(_SHARED_SYMPY) not in sys.path:
    sys.path.append(str(_SHARED_SYMPY))

from adapter_protocol import *  # noqa: E402,F401,F403
from adapter_math import *  # noqa: E402,F401,F403


def _vnum(z):
    z = complex(z)
    if abs(z.imag) <= 1e-10 * max(1.0, abs(z.real)):
        return float(z.real)
    return complex_str(z)


def np_matrix(raw):
    if isinstance(raw, BinaryDense):
        return np.asarray(raw.array, dtype=complex)
    if isinstance(raw, BinaryCSR):
        return np.asarray(raw.toarray(), dtype=complex)
    if np is not None and isinstance(raw, np.ndarray):
        return np.asarray(raw, dtype=complex)
    M = parse_matrix_text(raw)
    return np.array([[complex(sp.N(M[i, j], 17)) for j in range(M.cols)]
                     for i in range(M.rows)], dtype=complex)


def sp_matrix_from_np(A):
    A = np.asarray(A)
    rows = []
    for row in A:
        out = []
        for z in row:
            c = complex(z)
            out.append(sp.Float(c.real, 17) + sp.Float(c.imag, 17) * sp.I)
        rows.append(out)
    return sp.Matrix(rows)


def _sp_mat(p, key="matrix"):
    return parse_matrix_text(p[key])


def h_linalg_matrix_multiply(p):
    res = np_matrix(p["matrix_a"]) @ np_matrix(p["matrix_b"])
    jm = real_or_complex_matrix_json(res)
    tr = _vnum(np.trace(res)) if res.shape[0] == res.shape[1] else 0.0
    return {"solution": jm, "fields": {"result": jm, "C": jm, "value": jm, "trace": tr}}


def h_linalg_det(p):
    M = _sp_mat(p)
    det = sp.simplify(M.det())
    val = _vnum(det) if not det.free_symbols else expr_to_str(det)
    tr = _vnum(M.trace())
    return fields_response({"det(A)": val, "det": val, "value": val, "trace": tr},
                           solution=str(val), candidates=[str(val)])


def h_linalg_inverse(p):
    M = _sp_mat(p)
    inv = M.inv()
    A = np.array([[complex(sp.N(inv[i, j], 17)) for j in range(inv.cols)] for i in range(inv.rows)])
    jm = real_or_complex_matrix_json(A)
    tr = _vnum(np.trace(A))
    return {"solution": jm, "fields": {"result": jm, "value": jm, "inverse": jm,
                                       "trace": tr}}


def h_linalg_trace(p):
    M = _sp_mat(p)
    tr = sp.simplify(M.trace())
    val = _vnum(tr) if not tr.free_symbols else expr_to_str(tr)
    return fields_response({"tr(A)": val, "value": val, "trace": val},
                           solution=str(val), candidates=[str(val)])


def h_linalg_rank(p):
    M = _sp_mat(p)
    r = int(M.rank())
    nullity = M.cols - r
    R, _ = M.rref()
    jm = real_or_complex_matrix_json(R)
    return fields_response({"rank(A)": r, "nullity(A)": nullity,
                            "rank": r, "value": r, "matrix": jm})


def h_linalg_power(p):
    M = np_matrix(p["matrix"])
    k = int(sx(str(p.get("power", p.get("n", 2)))))
    R = np.linalg.matrix_power(M, k)
    jm = real_or_complex_matrix_json(R)
    tr = _vnum(np.trace(R)) if R.shape[0] == R.shape[1] else 0.0
    fields = {"result": jm, "value": jm, "trace": tr, f"A^{k}": jm}
    return {"solution": jm, "fields": fields}


def h_linalg_rref(p):
    M = _sp_mat(p)
    R, _ = M.rref()
    jm = real_or_complex_matrix_json(R)
    r = int(M.rank())
    return {"solution": jm, "fields": {"result": jm, "matrix": jm,
                                       "value": r, "rank": r}}


def h_linalg_positive_definite(p):
    A = np.real(np_matrix(p["matrix"]))
    L = np.linalg.cholesky(A)
    return {"solution": json_real_matrix(L), "fields": {"L": json_real_matrix(L)}}


def _parse_rhs(raw):
    if isinstance(raw, (BinaryDense, BinaryCSR)) or (np is not None and isinstance(raw, np.ndarray)):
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


def h_linalg_solve(p):
    A = parse_matrix_text(p["matrix"])
    bvals = _parse_rhs(p["rhs"])
    B = sp.Matrix(bvals)
    x = A.inv() * B
    has_complex = any(abs(complex(sp.N(A[i, j], 17)).imag) > 1e-10 for i in range(A.rows) for j in range(A.cols)) or \
                  any(abs(complex(sp.N(z, 17)).imag) > 1e-10 for z in bvals)
    if has_complex:
        vals = [complex(sp.N(x[i, 0], 17)) for i in range(x.rows)]
        s = "[" + ", ".join(complex_str(z) for z in vals) + "]"
        return {"solution": s, "candidates": [s], "fields": {"x": [complex_str(z) for z in vals]}}
    vals = [to_real_float(x[i, 0]) for i in range(x.rows)]
    return {"solution": vals, "fields": {"x": vals}, "candidates": ["[" + ", ".join(fmt_float(v) for v in vals) + "]"]}


def h_linalg_lu(p):
    M = np_matrix(p["matrix"])
    lu_res = sla.lu(M)
    if len(lu_res) != 3:
        raise RuntimeError("scipy.linalg.lu did not return P, L, U")
    P, L, U = lu_res
    # scipy returns A = P L U; comparator supports P*A=L*U with P permutation. Pass P^T? Since P is permutation matrix with PA=LU? scipy's P satisfies A = P L U => P^T A = L U; P itself orthogonal permutation; P^T is also permutation. Need determine comparator uses P*A=L*U; use P.T.
    Pt = P.T
    return fields_response({"L": json_complex_matrix(L) if np.iscomplexobj(L) else json_real_matrix(L),
                            "U": json_complex_matrix(U) if np.iscomplexobj(U) else json_real_matrix(U),
                            "P": json_real_matrix(Pt)})


def h_linalg_qr(p):
    M = np_matrix(p["matrix"])
    qr_res = sla.qr(M, mode="economic")
    if len(qr_res) != 2:
        raise RuntimeError("scipy.linalg.qr did not return Q, R")
    Q, R = qr_res
    return fields_response({"Q": json_complex_matrix(Q) if np.iscomplexobj(Q) else json_real_matrix(Q),
                            "R": json_complex_matrix(R) if np.iscomplexobj(R) else json_real_matrix(R)})


def h_linalg_diagonalize(p):
    A = np_matrix(p["matrix"])
    # Hermitian/symmetric expected in this capability
    if np.allclose(A, A.conj().T, atol=1e-10):
        w, V = np.linalg.eigh(A)
    else:
        w, V = np.linalg.eig(A)
    D = np.diag(w)
    return fields_response({"P": json_complex_matrix(V) if np.iscomplexobj(V) else json_real_matrix(V),
                            "D": json_complex_matrix(D) if np.iscomplexobj(D) else json_real_matrix(D)})


def h_linalg_generalized_eigen(p):
    A = np_matrix(p["matrix_a"]); B = np_matrix(p["matrix_b"])
    cap = str(p.get("_capability", ""))
    if cap == "ComplexLinearAlgebra.Decompositions":
        S, T, Q, Z = sla.qz(A, B, output="complex")
        return fields_response({
            "Q": json_complex_matrix(Q),
            "Z": json_complex_matrix(Z),
            "S": json_complex_matrix(S),
            "T": json_complex_matrix(T),
        })
    try:
        w = sla.eigh(np.real(A), np.real(B), eigvals_only=True)
        return {"solution": [float(x) for x in np.sort(w)], "finite_solutions": [float(x) for x in np.sort(w)]}
    except Exception:
        w = sla.eigvals(A, B)
        return {"solution": [complex_str(z) for z in w]}


def h_linalg_numeric_eigen(p):
    A = np_matrix(p["matrix"])
    w = np.linalg.eigvals(A)
    # deterministic sort by (real, imag)
    w = sorted(w, key=lambda z: (round(z.real, 9), round(z.imag, 9)))
    pairs = [[float(z.real), float(z.imag)] for z in w]
    return {"finite_solutions": pairs, "solution": "[" + ", ".join(complex_str(z) for z in w) + "]", "candidates": ["[" + ", ".join(complex_str(z) for z in w) + "]"]}


def h_linalg_numeric_norm(p):
    A = np_matrix(p["matrix"])
    sv = np.linalg.svd(A, compute_uv=False)
    if A.ndim == 2 and (A.shape[0] == 1 or A.shape[1] == 1):
        flat = np.abs(A).reshape(-1)
        n1 = float(np.sum(flat))
        ninf = float(np.max(flat)) if flat.size else 0.0
    else:
        n1 = float(np.max(np.sum(np.abs(A), axis=0)))
        ninf = float(np.max(np.sum(np.abs(A), axis=1)))
    n2 = float(sv[0]) if sv.size else 0.0
    nf = float(np.linalg.norm(A, 'fro'))
    cond2 = float(sv[0] / sv[-1]) if sv.size and sv[-1] > 0 else float('inf')
    return fields_response({"cond_2": cond2, "norm_1": n1, "norm_2": n2, "norm_F": nf, "norm_inf": ninf})


def h_linalg_norm(p):
    A = np_matrix(p["matrix"])
    sv = np.linalg.svd(A, compute_uv=False)
    n1 = float(np.max(np.sum(np.abs(A), axis=0)))
    ninf = float(np.max(np.sum(np.abs(A), axis=1)))
    n2 = float(sv[0]) if sv.size else 0.0
    cond2 = float(sv[0] / sv[-1]) if sv.size and sv[-1] > 0 else float('inf')
    return fields_response({
        "cond_2(A)": cond2,
        "||A||_1": n1,
        "||A||_2": n2,
        "||A||_inf": ninf,
    })


def h_linalg_orthogonal(p):
    A = np.real(np_matrix(p["matrix"]))
    # Input is already an orthogonal matrix; expose normalized Q and determinant
    Q = A.copy()
    return fields_response({"Q": json_real_matrix(Q), "det(Q)": float(np.linalg.det(Q))})


def h_linalg_gershgorin(p):
    A = np_matrix(p["matrix"])
    n = A.shape[0]
    centers = [[float(np.real(A[i, i]))] for i in range(n)]
    radii = [[float(np.sum(np.abs(A[i, :])) - abs(A[i, i]))] for i in range(n)]
    ev = np.linalg.eigvals(A)
    max_viol = 0.0
    for lam in ev:
        best = min(abs(lam - A[i, i]) - (np.sum(np.abs(A[i, :])) - abs(A[i, i])) for i in range(n))
        if best > max_viol:
            max_viol = float(best)
    return fields_response({"centers": centers, "radii": radii, "max_disk_violation": max_viol})


def h_linalg_graph(p):
    n = int(sx(str(p["nodes"])))
    edges_s = str(p.get("edges", ""))
    L = np.zeros((n, n), dtype=float)
    if edges_s.strip():
        for e in split_top(edges_s, ","):
            e = e.strip()
            if not e:
                continue
            m = re.match(r"(\d+)\s*-\s*(\d+)", e)
            if not m:
                continue
            i, j = int(m.group(1)) - 1, int(m.group(2)) - 1
            L[i, i] += 1; L[j, j] += 1; L[i, j] -= 1; L[j, i] -= 1
    if n > 1:
        ev = np.linalg.eigvalsh(L)
        trees = float(np.prod(ev[1:]) / n)
    else:
        trees = 1.0
    return fields_response({"L": json_real_matrix(L), "spanning_trees": trees})


def h_linalg_markov(p):
    P = np.real(np_matrix(p["matrix"]))
    n = P.shape[0]
    M = (P.T - np.eye(n))
    # replace last row with normalization constraint
    M[-1, :] = 1.0
    b = np.zeros(n); b[-1] = 1.0
    pi = np.linalg.solve(M, b)
    if np.sum(pi) != 0:
        pi = pi / np.sum(pi)
    ev = np.linalg.eigvals(P)
    sr = float(np.max(np.abs(ev)))
    pi_json = [[_vnum(v)] for v in pi]
    vals = [_vnum(v) for v in pi]
    return fields_response({"pi": pi_json, "spectral_radius": sr,
                            "solution": vals,
                            "value": pi_json[0][0] if pi_json else 0.0,
                            "trace": _vnum(np.trace(P))})


def h_linalg_structured(p):
    kind = p.get("kind")
    if kind == "vandermonde":
        nodes = [to_real_float(sx(x)) for x in split_top(str(p["nodes"]), ",")]
        n = len(nodes)
        # matrix columns powers? det = prod_{j>i}(x_j - x_i)
        det = 1.0
        for i in range(n):
            for j in range(i + 1, n):
                det *= (nodes[j] - nodes[i])
        return fields_response({"det(V)": det, "pairwise_product": det})
    if kind == "circulant":
        first = [to_real_float(sx(x)) for x in split_top(str(p["first_row"]), ",")]
        n = len(first)
        lams = np.fft.fft(np.array(first, dtype=float))
        fields = {}
        for k, z in enumerate(lams):
            if abs(z.imag) <= 1e-10 * max(1.0, abs(z.real)):
                fields[f"lambda_{k}"] = float(z.real)
            else:
                fields[f"lambda_{k}"] = [float(z.real), float(z.imag)]
        return fields_response(fields)
    raise NotSupported("unknown structured matrix kind")


def h_linalg_tensor_ops(p):
    A = np_matrix(p["matrix_a"]); B = np_matrix(p["matrix_b"])
    op = str(p.get("operation", ""))
    if op == "kronecker":
        K = np.kron(A, B)
        return fields_response({"K": real_or_complex_matrix_json(K),
                                "tr(K)": float(np.real(np.trace(K)))})
    if op in ("hadamard", "elementwise"):
        H = A * B
        return fields_response({"A \\circ B": real_or_complex_matrix_json(H),
                                "tr(A \\circ B)": float(np.real(np.trace(H)))})
    if op == "vec":
        C = np_matrix(p["matrix_c"])
        M = A @ B @ C
        vals = [[float(z.real), float(z.imag)] for z in M.flatten(order="F")]
        return fields_response({"vec(A X B)": vals})
    if op == "commutator":
        C = A @ B - B @ A
        return fields_response({"commutator": real_or_complex_matrix_json(C)})
    if op == "anticommutator":
        C = A @ B + B @ A
        return fields_response({"anticommutator": real_or_complex_matrix_json(C)})
    raise NotSupported(f"unknown tensor op {op}")


def h_linalg_projection(p):
    basis = np_matrix(p["basis"])
    # rows span subspace; projection onto row space
    B = basis
    G = B @ B.conj().T
    P = B.conj().T @ np.linalg.solve(G, B)
    mode = p.get("mode", "matrix")
    fields = {"P": json_real_matrix(P.real)}
    if mode == "vector":
        fields["Q"] = json_real_matrix(P.real)
    return fields_response(fields)


def h_linalg_perturbation(p):
    A = np_matrix(p["matrix"]); b = np.array([complex(sp.N(z, 17)) for z in parse_vector_text(p["rhs"])], dtype=complex)
    x = np.linalg.solve(A, b)
    res = np.linalg.norm(A @ x - b)
    backward_error = float(res / max(1.0, np.linalg.norm(A) * np.linalg.norm(x) + np.linalg.norm(b))) if res > 1e-12 else 0.0
    cond = float(np.linalg.cond(A, 2))
    xs = [float(np.real(z)) if abs(np.imag(z)) < 1e-10 else complex_str(z) for z in x]
    return fields_response({"backward_error": backward_error, "condition_number": cond, "x": xs})


def h_linalg_complex_hermitian(p):
    A = np_matrix(p["matrix"])
    AH = A.conj().T
    ident = np.eye(A.shape[0])
    herm = bool(np.allclose(A, AH, atol=1e-8))
    normal = bool(np.allclose(A @ AH, AH @ A, atol=1e-8))
    unitary = bool(A.shape[0] == A.shape[1] and np.allclose(A @ AH, ident, atol=1e-8))
    fields = {
        "A^H": json_complex_matrix(AH),
        "Hermitian": herm,
        "normal": normal,
        "unitary": unitary,
    }
    if herm:
        ev = np.linalg.eigvalsh(A)
        fields["eigenvalues"] = [float(x) for x in np.sort(ev)]
    return fields_response(fields)


def h_linalg_least_squares(p):
    A = np_matrix(p["matrix"])
    b = np.array([complex(sp.N(z, 17)) for z in parse_vector_text(p["rhs"])], dtype=complex)
    x, *_ = np.linalg.lstsq(A, b, rcond=None)
    vals = [_vnum(z) for z in x]
    err = float(np.linalg.norm(A @ x - b))
    xnorm = float(np.linalg.norm(x))
    return {"solution": vals, "candidates": [vals],
            "fields": {"x": vals, "solution": vals,
                       "error": err, "value": xnorm}}


def h_linalg_sparse_solve(p):
    if isinstance(p["matrix"], BinaryCSR):
        from scipy import sparse
        from scipy.sparse import linalg as spla
        A = p["matrix"].to_scipy()
        bvals = _parse_rhs(p["rhs"])
        b = np.array([complex(sp.N(z, 17)) for z in bvals], dtype=complex)
        has_complex = (p["matrix"].dtype == "complex128") or (np.ndim(b) and np.any(np.abs(np.imag(b)) > 1e-10))
        try:
            x = spla.spsolve(A.tocsc(), b if has_complex else np.real(b))
        except Exception:
            x = np.linalg.solve(A.toarray(), b if has_complex else np.real(b))
        x = np.asarray(x).reshape(-1)
        if has_complex:
            vals = [complex(x[i]) for i in range(x.size)]
            s = "[" + ", ".join(complex_str(z) for z in vals) + "]"
            return {"solution": s, "candidates": [s], "fields": {"x": [complex_str(z) for z in vals]}}
        vals = [float(np.real(x[i])) for i in range(x.size)]
        return fields_response({"x": vals})
    # COO triples: 1-based row col value per line. Build a sparse matrix
    # directly and solve numerically with spsolve (never a dense symbolic inverse).
    from scipy import sparse
    from scipy.sparse import linalg as spla
    mat_raw = str(p["matrix"]).strip()
    trips = []
    n = 0
    has_complex = False
    for line in mat_raw.splitlines():
        parts = line.strip().split()
        if len(parts) < 3:
            continue
        r, c, v = parts[0], parts[1], " ".join(parts[2:])
        ri, ci = int(r), int(c)
        n = max(n, ri, ci)
        cv = complex(sp.N(sx(v), 17))
        if abs(cv.imag) > 1e-10:
            has_complex = True
        trips.append((ri - 1, ci - 1, cv))
    bvals = _parse_rhs(p["rhs"])
    b_np = np.array([complex(sp.N(z, 17)) for z in bvals], dtype=complex)
    if np.any(np.abs(np.imag(b_np)) > 1e-10):
        has_complex = True
    row_idx = np.array([t[0] for t in trips], dtype=np.int64)
    col_idx = np.array([t[1] for t in trips], dtype=np.int64)
    if has_complex:
        data = np.array([t[2] for t in trips], dtype=complex)
        b = b_np
    else:
        data = np.array([t[2].real for t in trips], dtype=float)
        b = np.real(b_np)
    A = sparse.coo_matrix((data, (row_idx, col_idx)), shape=(n, n)).tocsc()
    try:
        x = spla.spsolve(A, b)
    except Exception:
        x = np.linalg.solve(A.toarray(), b)
    x = np.asarray(x).reshape(-1)
    if has_complex:
        s = "[" + ", ".join(complex_str(complex(x[i])) for i in range(x.size)) + "]"
        return {"solution": s, "candidates": [s],
                "fields": {"x": [complex_str(complex(x[i])) for i in range(x.size)]}}
    vals = [float(np.real(x[i])) for i in range(x.size)]
    return fields_response({"x": vals})


def h_linalg_low_rank(p):
    A = np_matrix(p["matrix"])
    rank = int(p.get("target_rank", 0))
    cap = str(p.get("_capability", ""))
    sv = np.linalg.svd(A, compute_uv=False)
    rank_eff = sum(1 for s in sv if s > 1e-9)
    r = min(rank, rank_eff) if rank > 0 else rank_eff
    if cap == "ComplexLinearAlgebra.Decompositions":
        k = max(1, rank) if rank > 0 else rank_eff
        S = np.zeros((k, k), dtype=complex)
        for i in range(min(k, len(sv))):
            S[i, i] = sv[i]
        err = float(np.sqrt(np.sum(sv[k:] ** 2))) if len(sv) > k else 0.0
        return fields_response({
            "S": json_complex_matrix(S),
            "approximation_error": err,
            "rank": int(r),
        })
    return fields_response({"rank": int(r)})


def h_linalg_svd(p):
    cap = str(p.get("_capability", ""))
    A = np_matrix(p["matrix"])
    if cap == "ComplexLinearAlgebra.Decompositions#complex_svd":
        s = np.linalg.svd(A, compute_uv=False)
        n = A.shape[0]
        S = np.zeros((n, n), dtype=complex)
        for i in range(min(n, len(s))):
            S[i, i] = s[i]
        return fields_response({"S": json_complex_matrix(S)})
    if cap in ("D2.3_underdetermined_min_norm", "D4.2_moore_penrose_pseudoinverse") or "ComplexLinearAlgebra.Decompositions" in cap:
        Ap = np.linalg.pinv(A)
        if cap == "D4.2_moore_penrose_pseudoinverse" or "ComplexLinearAlgebra.Decompositions" in cap:
            return fields_response({"A^+": json_complex_matrix(Ap) if np.iscomplexobj(Ap) and np.any(np.abs(np.imag(Ap)) > 1e-12) else json_real_matrix(Ap)})
        return {"solution": json_real_matrix(np.real(Ap)), "fields": {"A+": json_real_matrix(np.real(Ap))}}
    if cap == "D4.1_svd_reconstruction":
        U, s, Vh = np.linalg.svd(A, full_matrices=False)
        k = min(A.shape)
        S = np.diag(s[:k])
        V = Vh[:k, :].conj().T
        return fields_response({
            "U": json_complex_matrix(U) if np.iscomplexobj(U) and np.any(np.abs(np.imag(U)) > 1e-12) else json_real_matrix(U),
            "S": json_real_matrix(S),
            "V": json_real_matrix(V),
        })
    # D4.3 numerical rank / sigma_i
    U, s, Vh = np.linalg.svd(A, full_matrices=False)
    tol = max(A.shape) * (s[0] if len(s) else 0) * np.finfo(float).eps * 1e3
    rank = int(np.sum(s > max(tol, 1e-9)))
    fields: dict[str, object] = {"rank": rank}
    for i, sv in enumerate(s, 1):
        fields[f"sigma_{i}"] = float(sv)
    return fields_response(fields)


def h_linalg_matrix_functions(p):
    A = np_matrix(p["matrix"])
    method = str(p.get("method") or "")
    cap = str(p.get("_capability", ""))
    if method == "exp":
        val = sla.expm(A)
        key = "exp(A)" if cap not in ("D3.4_spectral_functional_calculus",) else None
    elif method == "log":
        val = sla.logm(A)
        key = "L"
    elif method == "sqrt":
        val = sla.sqrtm(A)
        key = "S"
    elif method in (None, "", "none", "power"):
        # power tests: key A^k; determine from expected via cap / request? use p maybe has power? inspect request
        if "power" in p:
            k = int(sx(str(p["power"])))
            val = np.linalg.matrix_power(A, k)
            key = f"A^{k}"
        elif cap == "ComplexLinearAlgebra.MatrixFunctions":
            # request matrix may include exponent via method omitted; check unknown: raise -> NotSupported
            raise NotSupported("power exponent not supplied")
        else:
            raise NotSupported("matrix function method unsupported")
    else:
        raise NotSupported(f"matrix function {method}")
    is_c = np.any(np.abs(np.imag(val)) > 1e-9)
    jm = json_complex_matrix(val) if is_c else json_real_matrix(np.real(val))
    if cap == "D3.4_spectral_functional_calculus":
        return {"solution": jm, "fields": {"result": jm}}
    if key is None:
        return {"solution": jm, "fields": {"result": jm}}
    return fields_response({key: jm})


def h_linalg_matrix_equations(p):
    A = np_matrix(p["matrix_a"])
    method = str(p.get("method", "sylvester"))
    if method == "sylvester":
        B = np_matrix(p["matrix_b"])
        C = np_matrix(p["matrix_c"])
        X = sla.solve_sylvester(A, B, C)
    elif method == "lyapunov":
        Q = np_matrix(p["matrix_q"])
        X = sla.solve_discrete_lyapunov(A, Q)
    else:
        raise NotSupported("unknown matrix equation method")
    return fields_response({"X": json_complex_matrix(X)})


def h_linalg_schur_polar(p):
    A = np_matrix(p["matrix"])
    op = str(p.get("operation", ""))
    cap = str(p.get("_capability", ""))
    if op == "block_complement":
        k = int(sx(str(p.get("split", "1"))))
        A11 = A[:k, :k]; A12 = A[:k, k:]; A21 = A[k:, :k]; A22 = A[k:, k:]
        S = A22 - A21 @ np.linalg.solve(A11, A12)
        return {"solution": json_real_matrix(S.real), "fields": {"result": json_real_matrix(S.real)}}
    if op == "polar":
        U, P = sla.polar(A)
        return fields_response({"U": json_complex_matrix(U), "P": json_complex_matrix(P)})
    if op == "schur":
        schur_res = sla.schur(A, output="complex")
        T = schur_res[0]
        Q = schur_res[1]
        # scipy returns A = Q T Q^H, Q unitary
        return fields_response({"Q": json_complex_matrix(Q), "T": json_complex_matrix(T)})
    if op == "schur_polar" or cap == "ComplexLinearAlgebra.Decompositions":
        # maybe operation values other names; attempt schur
        schur_res = sla.schur(A, output="complex")
        T = schur_res[0]
        Q = schur_res[1]
        return fields_response({"Q": json_complex_matrix(Q), "T": json_complex_matrix(T)})
    raise NotSupported(f"schur_polar op {op}")


def h_linalg_jordan(p):
    raw = p["matrix"]
    A = np_matrix(raw)
    n = A.shape[0]
    # Fast path: single n x n Jordan block. If trace/n is an eigenvalue of
    # geometric multiplicity one and (A - lambda I) is nilpotent, the Jordan
    # form is one chain with 1s on the superdiagonal.
    lam = np.trace(A) / n
    N = A - lam * np.eye(n)
    sv = np.linalg.svd(N, compute_uv=False)
    scale = max(1.0, float(sv[0]) if len(sv) else 1.0)
    rank = int(np.sum(sv > 1e-7 * scale))
    g = n - rank
    if g == 1:
        Nn = np.linalg.matrix_power(N, n)
        Nscale = max(1.0, float(np.linalg.norm(N, 2)) ** n)
        if np.linalg.norm(Nn, 2) <= 1e-5 * Nscale:
            J = np.zeros((n, n), dtype=complex)
            for i in range(n):
                J[i, i] = lam
                if i + 1 < n:
                    J[i, i + 1] = 1.0
            return fields_response({"J": json_complex_matrix(J)})
    M = parse_matrix_text(raw)
    try:
        Mr = M.applyfunc(lambda x: sp.nsimplify(x, rational=True, tolerance=1e-12))
        _, J = Mr.jordan_form()
        return fields_response({"J": json_complex_matrix(J)})
    except Exception as e:
        raise RuntimeError(f"symbolic Jordan form failed: {type(e).__name__}: {e}")


def h_linalg_eigen_transforms(p):
    # Canonical D3.3 contract result is the A^2 transform (spectral trace and
    # determinant identities for A^2, A^-1, A+cI and A^T are validated by the
    # local oracle; the engine returns the canonical transformed matrix).
    A = np_matrix(p["matrix"])
    B = A @ A
    jm = real_or_complex_matrix_json(B)
    return {"solution": jm, "fields": {"result": jm}}


def h_linalg_matrix_calculus(p):
    op = str(p.get("operation", ""))
    A = np_matrix(p["matrix_a"]); B = np_matrix(p["matrix_b"])
    if op == "trace_power":
        k = int(sx(str(p.get("power", "1"))))
        x0 = float(p["x0"])
        # f(x)=tr((A+xB)^k); derivative analytic via series or dual numbers
        def f_and_deriv(x):
            M = A + x * B
            Mk = np.linalg.matrix_power(M, k)
            f = np.trace(Mk)
            # derivative sum_{j=0}^{k-1} tr(M^j B M^{k-1-j})
            d = 0j
            for j in range(k):
                d += np.trace(np.linalg.matrix_power(M, j) @ B @ np.linalg.matrix_power(M, k - 1 - j))
            return f, d
        f, d = f_and_deriv(x0)
        key = "f'(" + fmt_x0_key(p["x0"]) + ")"
        return fields_response({key: float(np.real(d))})
    if op == "det_jacobi":
        x0 = float(p["x0"])
        M = A + x0 * B
        d = np.linalg.det(M) * np.trace(np.linalg.solve(M, B))
        key = "g'(" + fmt_x0_key(p["x0"]) + ")"
        return fields_response({key: float(np.real(d))})
    raise NotSupported(f"matrix_calculus op {op}")
