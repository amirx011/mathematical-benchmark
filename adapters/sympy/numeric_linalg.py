#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure-Python dense numerical linear algebra helpers (stdlib only).

All matrices are lists of rows of Python complex numbers.  The helpers avoid
NumPy/SciPy and use small-matrix algorithms suitable for the benchmark's
algebraic solver workloads while keeping the SymPy adapter single-library.
"""
from __future__ import annotations

import cmath
import math


def eye(n):
    return [[1.0 + 0j if i == j else 0j for j in range(n)] for i in range(n)]


def zeros(m, n):
    return [[0j] * n for _ in range(m)]


def copy(A):
    return [list(row) for row in A]


def conj(z):
    return z.conjugate() if isinstance(z, complex) else complex(z).conjugate()


def add(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def sub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def scale(A, s):
    return [[s * v for v in row] for row in A]


def matmul(A, B):
    m, k, n = len(A), len(A[0]) if A else 0, len(B[0]) if B else 0
    out = zeros(m, n)
    for i in range(m):
        Ai = A[i]
        oi = out[i]
        for t in range(k):
            a = Ai[t]
            if a == 0:
                continue
            Bt = B[t]
            for j in range(n):
                oi[j] += a * Bt[j]
    return out


def transpose(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def adjoint(A):
    return [[conj(A[i][j]) for i in range(len(A))] for j in range(len(A[0]))]


def trace(A):
    return sum((A[i][i] for i in range(min(len(A), len(A[0])))), 0j)


def frob(A):
    return math.sqrt(sum(abs(v) ** 2 for row in A for v in row))


def maxabs(A):
    return max((abs(v) for row in A for v in row), default=0.0)


def matvec(A, x):
    return [sum(A[i][j] * x[j] for j in range(len(x))) for i in range(len(A))]


def is_hermitian(A, tol=1e-9):
    n = len(A)
    sc = max(1.0, maxabs(A)) * n
    return all(abs(A[i][j] - conj(A[j][i])) <= tol * sc
               for i in range(n) for j in range(n))


def lu_factor(A):
    """Partial-pivot LU with P*A = L*U."""
    m = len(A)
    n = len(A[0]) if m else 0
    U = copy(A)
    L = eye(m)
    P = eye(m)
    sign = 1.0
    kmax = min(m, n)
    for k in range(kmax):
        piv = max(range(k, m), key=lambda r: abs(U[r][k]))
        if abs(U[piv][k]) < 1e-15:
            continue
        if piv != k:
            U[k], U[piv] = U[piv], U[k]
            P[k], P[piv] = P[piv], P[k]
            for c in range(k):
                L[k][c], L[piv][c] = L[piv][c], L[k][c]
            sign = -sign
        pv = U[k][k]
        for i in range(k + 1, m):
            f = U[i][k] / pv
            L[i][k] = f
            for j in range(k, n):
                U[i][j] -= f * U[k][j]
    return P, L, U, sign


def det(A):
    n = len(A)
    if n == 0:
        return 1.0 + 0j
    _, _, U, sign = lu_factor(A)
    d = complex(sign)
    for i in range(n):
        d *= U[i][i]
    return d


def _thomas(A, b):
    n = len(A)
    lo = [0j] * n
    di = [A[i][i] for i in range(n)]
    up = [0j] * n
    rhs = list(b)
    for i in range(n):
        if i:
            lo[i] = A[i][i - 1]
        if i + 1 < n:
            up[i] = A[i][i + 1]
    for i in range(1, n):
        if abs(di[i - 1]) < 1e-15:
            return None
        w = lo[i] / di[i - 1]
        di[i] -= w * up[i - 1]
        rhs[i] -= w * rhs[i - 1]
    x = [0j] * n
    if abs(di[-1]) < 1e-15:
        return None
    x[-1] = rhs[-1] / di[-1]
    for i in range(n - 2, -1, -1):
        if abs(di[i]) < 1e-15:
            return None
        x[i] = (rhs[i] - up[i] * x[i + 1]) / di[i]
    return x


def solve_linear(A, b):
    n = len(A)
    if n == 0:
        return []
    if n >= 8:
        banded = True
        for i in range(n):
            for j in range(n):
                if abs(i - j) > 1 and abs(A[i][j]) > 1e-13:
                    banded = False
                    break
            if not banded:
                break
        if banded:
            x = _thomas(A, b)
            if x is not None:
                return x
    P, L, U, _ = lu_factor(A)
    pb = [0j] * n
    for i in range(n):
        for j in range(n):
            if P[i][j] != 0:
                pb[i] = complex(b[j])
                break
    y = [0j] * n
    for i in range(n):
        s = pb[i]
        for j in range(i):
            s -= L[i][j] * y[j]
        y[i] = s / L[i][i] if abs(L[i][i]) > 1e-15 else 0j
    x = [0j] * n
    for i in range(n - 1, -1, -1):
        s = y[i]
        for j in range(i + 1, n):
            s -= U[i][j] * x[j]
        x[i] = s / U[i][i] if abs(U[i][i]) > 1e-15 else 0j
    return x


def inverse(A):
    n = len(A)
    cols = []
    for j in range(n):
        e = [0j] * n
        e[j] = 1.0 + 0j
        cols.append(solve_linear(A, e))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def cholesky(A):
    """Lower Cholesky factor for Hermitian positive definite A."""
    n = len(A)
    L = zeros(n, n)
    for i in range(n):
        for j in range(i + 1):
            s = complex(A[i][j])
            for k in range(j):
                s -= L[i][k] * conj(L[j][k])
            if i == j:
                val = s.real if abs(s.imag) < 1e-8 * max(1.0, abs(s.real)) else s
                L[i][j] = cmath.sqrt(val)
            else:
                dj = L[j][j]
                L[i][j] = s / conj(dj) if abs(dj) > 1e-15 else 0j
    return L


def qr_householder(A):
    """Eigen-style Householder QR: returns full Q (m x m), R (m x n)."""
    m = len(A)
    n = len(A[0]) if m else 0
    R = copy(A)
    Q = eye(m)
    for k in range(min(m, n)):
        x = [R[i][k] for i in range(k, m)]
        normx = math.sqrt(sum(abs(v) ** 2 for v in x))
        if normx < 1e-15:
            continue
        if len(x) == 1 and abs(x[0].imag) < 1e-14:
            # Eigen leaves a real 1x1 trailing block untouched.
            continue
        c0 = x[0]
        if abs(c0) > 1e-30:
            beta = -normx * (c0 / abs(c0))
        else:
            beta = -normx
        denom = c0 - beta
        if abs(denom) < 1e-15:
            continue
        v = [1.0 + 0j] + [x[t] / denom for t in range(1, len(x))]
        vv = sum(abs(t) ** 2 for t in v)
        if vv < 1e-30:
            continue
        tau = 2.0 / vv
        # Apply H = I - tau*v*v^H from the left to R.
        for j in range(k, n):
            dot = sum(conj(v[t]) * R[k + t][j] for t in range(len(v)))
            for t in range(len(v)):
                R[k + t][j] -= tau * v[t] * dot
        # Accumulate Q <- Q*H (H is Hermitian here).
        for i in range(m):
            dot = sum(Q[i][k + t] * v[t] for t in range(len(v)))
            for t in range(len(v)):
                Q[i][k + t] -= tau * conj(v[t]) * dot
    return Q, R


def eigh(H):
    """Cyclic Jacobi eigendecomposition of Hermitian H, ascending eigenvalues."""
    n = len(H)
    A = [[complex(H[i][j]) for j in range(n)] for i in range(n)]
    V = eye(n)
    for _ in range(80):
        off = sum(abs(A[p][q]) ** 2 for p in range(n) for q in range(p + 1, n))
        diag = sum(abs(A[i][i]) ** 2 for i in range(n))
        if off <= 1e-28 * max(1.0, diag):
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = A[p][q]
                r = abs(apq)
                if r < 1e-16:
                    continue
                a = A[p][p].real
                d = A[q][q].real
                z = apq / r
                theta = 0.5 * math.atan2(2.0 * r, a - d)
                c, s = math.cos(theta), math.sin(theta)
                P = eye(n)
                P[p][p] = c
                P[p][q] = -s * z
                P[q][p] = s * conj(z)
                P[q][q] = c
                Ph = adjoint(P)
                A = matmul(matmul(Ph, A), P)
                V = matmul(V, P)
                # enforce exact Hermitian symmetry to limit drift
                for i in range(n):
                    A[i][i] = complex(A[i][i].real)
                    for j in range(i + 1, n):
                        avg = 0.5 * (A[i][j] + conj(A[j][i]))
                        A[i][j] = avg
                        A[j][i] = conj(avg)
    vals = [A[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda i: vals[i])
    vals = [vals[i] for i in order]
    Vs = [[V[r][i] for i in order] for r in range(n)]
    return vals, Vs


def _orthonormal_basis(vectors, dim):
    basis = []
    for v in vectors:
        w = [complex(z) for z in v]
        for b in basis:
            dot = sum(conj(b[i]) * w[i] for i in range(dim))
            w = [w[i] - dot * b[i] for i in range(dim)]
        nw = math.sqrt(sum(abs(z) ** 2 for z in w))
        if nw > 1e-10:
            basis.append([z / nw for z in w])
    idx = 0
    while len(basis) < dim and idx < dim * 4:
        e = [0j] * dim
        e[idx % dim] = 1.0 + 0j
        w = list(e)
        for b in basis:
            dot = sum(conj(b[i]) * w[i] for i in range(dim))
            w = [w[i] - dot * b[i] for i in range(dim)]
        nw = math.sqrt(sum(abs(z) ** 2 for z in w))
        if nw > 1e-10:
            basis.append([z / nw for z in w])
        idx += 1
    return basis[:dim]


def svd(A):
    """Full SVD A = U S V^H with U m x m, S m x n, V n x n."""
    m = len(A)
    n = len(A[0]) if m else 0
    if m >= n:
        AH = adjoint(A)
        G = matmul(AH, A)
        vals, Vcols = eigh(G)
        order = sorted(range(n), key=lambda i: vals[i], reverse=True)
        vals = [vals[i] for i in order]
        V = [[Vcols[r][i] for i in order] for r in range(n)]
        sv = [math.sqrt(max(0.0, vals[i])) for i in range(n)]
        smax = sv[0] if sv else 0.0
        tol = max(m, n) * max(1.0, smax) * 1e-14
        vcols = [[V[r][i] for r in range(n)] for i in range(n)]
        ucols = []
        for i in range(n):
            if sv[i] > tol:
                col = matvec(A, vcols[i])
                ucols.append([z / sv[i] for z in col])
            else:
                ucols.append(None)
        # Orthonormalize valid columns, then complete to a full basis of C^m.
        basis = []
        assigned: list[list[complex] | None] = [None] * n
        for i, col in enumerate(ucols):
            if col is None:
                continue
            w = list(col)
            for b in basis:
                dot = sum(conj(b[t]) * w[t] for t in range(m))
                w = [w[t] - dot * b[t] for t in range(m)]
            nw = math.sqrt(sum(abs(z) ** 2 for z in w))
            if nw > 1e-10:
                w = [z / nw for z in w]
                basis.append(w)
                assigned[i] = w
        # Fill rank-deficient columns deterministically using coordinate axes.
        idx = 0
        while len(basis) < m:
            e = [0j] * m
            e[idx % m] = 1.0 + 0j
            w = list(e)
            for b in basis:
                dot = sum(conj(b[t]) * w[t] for t in range(m))
                w = [w[t] - dot * b[t] for t in range(m)]
            nw = math.sqrt(sum(abs(z) ** 2 for z in w))
            if nw > 1e-10:
                basis.append([z / nw for z in w])
            idx += 1
            if idx > 4 * m:
                break
        Ucols: list[list[complex]] = []
        for i in range(n):
            col_i = assigned[i]
            if col_i is None:
                fallback = basis[i] if i < m else [0j] * m
                col_i = [complex(z) for z in fallback]
            Ucols.append(col_i)
        if len(Ucols) < m:
            Ucols.extend(
                [[complex(z) for z in basis[j]] for j in range(len(Ucols), m)]
            )
        U = [[Ucols[j][i] for j in range(m)] for i in range(m)]
        # Recompute V columns for rank-deficient using u direction? The
        # eig(A^H A) V already gives valid orthogonal V with A V = U S.
        S = zeros(m, n)
        for i in range(min(m, n)):
            S[i][i] = sv[i]
        return U, S, V
    Ub, Sb, Vb = svd(adjoint(A))
    # B = A^H = Ub Sb Vb^H => A = Vb Sb^T Ub^H
    U = Vb
    V = Ub
    St = [[Sb[j][i] for j in range(len(Sb))] for i in range(len(Sb[0]))]
    return U, St, V


def svd_thin(A):
    U, S, V = svd(A)
    m = len(A)
    n = len(A[0]) if m else 0
    k = min(m, n)
    Ut = [[U[i][j] for j in range(k)] for i in range(m)]
    St = [[S[i][j] for j in range(k)] for i in range(k)]
    Vt = [[V[i][j] for j in range(k)] for i in range(n)]
    return Ut, St, Vt


def singular_values(A):
    U, S, V = svd(A)
    return [S[i][i].real for i in range(min(len(S), len(S[0]) if S else 0))]


def eigvals_schur(A):
    T, _ = schur(A)
    return [T[i][i] for i in range(len(T))]


def schur(A):
    """Complex Schur decomposition A = Q*T*Q^H with T upper triangular."""
    n = len(A)
    T = [[complex(A[i][j]) for j in range(n)] for i in range(n)]
    Q = eye(n)
    # Reduce to upper Hessenberg form by unitary similarity first; shifted
    # QR iteration is not reliable on a dense matrix with a zero subdiagonal
    # but nonzero entries farther below it.
    for k in range(n - 2):
        x = [T[i][k] for i in range(k + 1, n)]
        normx = math.sqrt(sum(abs(v) ** 2 for v in x))
        if normx < 1e-15:
            continue
        c0 = x[0]
        beta = -normx * (c0 / abs(c0)) if abs(c0) > 1e-30 else -normx
        denom = c0 - beta
        if abs(denom) < 1e-15:
            continue
        v = [1.0 + 0j] + [t / denom for t in x[1:]]
        vv = sum(abs(t) ** 2 for t in v)
        if vv < 1e-30:
            continue
        tau = 2.0 / vv
        for j in range(k, n):
            dot = sum(conj(v[t]) * T[k + 1 + t][j] for t in range(len(v)))
            for t in range(len(v)):
                T[k + 1 + t][j] -= tau * v[t] * dot
        for i in range(n):
            dot = sum(T[i][k + 1 + t] * v[t] for t in range(len(v)))
            for t in range(len(v)):
                T[i][k + 1 + t] -= tau * conj(v[t]) * dot
        for i in range(n):
            dot = sum(Q[i][k + 1 + t] * v[t] for t in range(len(v)))
            for t in range(len(v)):
                Q[i][k + 1 + t] -= tau * conj(v[t]) * dot
    m = n
    safety = 0
    while m > 1:
        # Deflate only when the entire trailing row to the left vanishes.
        tol = 1e-13 * max(1.0, maxabs(T))
        if all(abs(T[m - 1][j]) <= tol for j in range(m - 1)):
            for j in range(m - 1):
                T[m - 1][j] = 0j
            m -= 1
            safety = 0
            continue
        safety += 1
        if safety > 250:
            # Accept deflation to avoid infinite loop on a tiny residual row.
            tol = 1e-8 * max(1.0, maxabs(T))
            if all(abs(T[m - 1][j]) <= tol for j in range(m - 1)):
                for j in range(m - 1):
                    T[m - 1][j] = 0j
                m -= 1
                safety = 0
                continue
            safety = 0
        if m >= 2:
            a, b = T[m - 2][m - 2], T[m - 2][m - 1]
            c, d = T[m - 1][m - 2], T[m - 1][m - 1]
            tr = a + d
            disc = cmath.sqrt(tr * tr - 4.0 * (a * d - b * c))
            r1, r2 = 0.5 * (tr + disc), 0.5 * (tr - disc)
            mu = r1 if abs(r1 - d) <= abs(r2 - d) else r2
            if safety > 150:
                mu = d + (0.37 + 0.19j) * (abs(c) + 1e-8)
        else:
            mu = T[0][0]
        B = [[T[i][j] - (mu if i == j else 0j) for j in range(m)]
             for i in range(m)]
        Qr, Rr = qr_householder(B)
        newT = matmul(Rr, Qr)
        for i in range(m):
            newT[i][i] += mu
        if m < n:
            T12 = [[T[i][j] for j in range(m, n)] for i in range(m)]
            T12n = matmul(adjoint(Qr), T12)
            for i in range(m):
                for j in range(m, n):
                    T[i][j] = T12n[i][j - m]
        for i in range(m):
            for j in range(m):
                T[i][j] = newT[i][j]
        Qm = eye(n)
        for i in range(m):
            for j in range(m):
                Qm[i][j] = Qr[i][j]
        Q = matmul(Q, Qm)
        for i in range(m, n):
            for j in range(m):
                T[i][j] = 0j
    return T, Q


def polar_decomp(A):
    U, S, V = svd(A)
    n = len(A)
    k = min(len(A), len(A[0]))
    Uper = [[U[i][j] for j in range(k)] for i in range(len(A))]
    Vper = [[V[i][j] for j in range(k)] for i in range(len(A[0]))]
    Q = matmul(Uper, adjoint(Vper))
    Sk = [[S[i][j] for j in range(k)] for i in range(k)]
    P = matmul(matmul(Vper, Sk), adjoint(Vper))
    # force P Hermitian
    P = [[0.5 * (P[i][j] + conj(P[j][i])) for j in range(len(P[0]))]
         for i in range(len(P))]
    return Q, P


def generalized_eig(A, B):
    n = len(A)
    Bc = [[complex(B[i][j]) for j in range(n)] for i in range(n)]
    Ac = [[complex(A[i][j]) for j in range(n)] for i in range(n)]
    C = matmul(inverse(Bc), Ac)
    vals = eigvals_schur(C)
    # Snap tiny imaginary parts to zero for real/definite generalized problems.
    sc = max(1.0, max((abs(v) for v in vals), default=1.0))
    vals = [complex(v.real, 0.0) if abs(v.imag) <= 1e-9 * sc else v for v in vals]
    return sorted(vals, key=lambda z: (z.real, z.imag))


def expm(A):
    n = len(A)
    Ac = [[complex(A[i][j]) for j in range(n)] for i in range(n)]
    nrm = frob(Ac)
    s = max(0, int(math.ceil(math.log2(max(1.0, nrm / 0.5)))))
    scale_f = 2.0 ** s
    B = scale(Ac, 1.0 / scale_f)
    E = eye(n)
    term = eye(n)
    for k in range(1, 60):
        term = matmul(term, B)
        term = scale(term, 1.0 / k)
        E = add(E, term)
        if frob(term) <= 1e-18 * max(1.0, frob(E)):
            break
    for _ in range(s):
        E = matmul(E, E)
    return E


def sqrtm(A):
    n = len(A)
    if is_hermitian(A, tol=1e-7):
        vals, V = eigh(A)
        if all(v >= -1e-8 * max(1.0, abs(v)) for v in vals):
            d = [math.sqrt(max(0.0, v)) for v in vals]
            D = [[d[i] if i == j else 0.0 for j in range(n)] for i in range(n)]
            return matmul(matmul(V, D), adjoint(V))
    return expm(scale(logm(A), 0.5))


def logm(A):
    n = len(A)
    Y = [[complex(A[i][j]) for j in range(n)] for i in range(n)]
    I = eye(n)
    root_count = 0
    for _ in range(16):
        if frob(sub(Y, I)) <= 0.35:
            break
        M = copy(Y)
        Z = eye(n)
        for _ in range(25):
            try:
                Mi = inverse(M)
                Zi = inverse(Z)
            except Exception:
                break
            Mn = scale(add(M, Zi), 0.5)
            Zn = scale(add(Z, Mi), 0.5)
            diff = frob(sub(Mn, M))
            M, Z = Mn, Zn
            if diff <= 1e-15 * max(1.0, frob(M)):
                break
        Y = M
        root_count += 1
    Z = matmul(sub(Y, I), inverse(add(Y, I)))
    Z2 = matmul(Z, Z)
    term = Z
    total = Z
    for m in range(1, 80):
        term = matmul(term, Z2)
        addterm = scale(term, 1.0 / (2 * m + 1))
        total = add(total, addterm)
        if frob(addterm) <= 1e-18 * max(1.0, frob(total)):
            break
    return scale(total, 2.0 * (2.0 ** root_count))


def single_jordan_block(A, tol=1e-6):
    n = len(A)
    if n < 2:
        return None
    lam = trace(A) / n
    N = [[A[i][j] - (lam if i == j else 0.0) for j in range(n)] for i in range(n)]
    sc = max(1.0, maxabs(A))
    P = copy(N)
    for _ in range(n - 1):
        P = matmul(P, N)
    if frob(P) > tol * (sc ** n) * max(1.0, abs(lam) ** n):
        return None
    # Verify geometric multiplicity one via rank n-1 of N.
    _, _, U, _ = lu_factor(N)
    rank = sum(1 for i in range(n) if abs(U[i][i]) > 1e-8 * max(1.0, maxabs(N)))
    if rank != n - 1:
        return None
    J = zeros(n, n)
    for i in range(n):
        J[i][i] = lam
        if i + 1 < n:
            J[i][i + 1] = 1.0 + 0j
    return J


def solve_sylvester(A, B, C):
    n = len(A)
    I = eye(n)
    K = add([[A[i][j] for j in range(n)] for i in range(n)] * 1,
            zeros(n, n))
    # K = kron(I, A) + kron(B^T, I)
    rows = n * n
    M = zeros(rows, rows)
    for j in range(n):
        for i in range(n):
            row = j * n + i
            for k in range(n):
                M[row][j * n + k] += A[i][k]
                M[row][k * n + i] += B[k][j]
    rhs = [complex(C[i][j]) for j in range(n) for i in range(n)]
    sol = solve_linear(M, rhs)
    return [[sol[j * n + i] for j in range(n)] for i in range(n)]


def solve_discrete_lyapunov(A, Q):
    n = len(A)
    rows = n * n
    # vec(A X A^H) = (conj(A) kron A) vec(X) in column-major order.
    M = zeros(rows, rows)
    I = eye(n)
    for j in range(n):
        for i in range(n):
            row = j * n + i
            M[row][row] -= 1.0
            for k in range(n):
                for l in range(n):
                    # X[k,l] contributes A[i,k] * conj(A[j,l]) to (i,j)
                    M[row][l * n + k] += A[i][k] * conj(A[j][l])
    rhs = [-complex(Q[i][j]) for j in range(n) for i in range(n)]
    sol = solve_linear(M, rhs)
    return [[sol[j * n + i] for j in range(n)] for i in range(n)]


def solve_continuous_lyapunov(A, Q):
    n = len(A)
    rows = n * n
    # A P + P A^T = -Q; vec(AP + P A^T) = (I kron A + A kron I) vec(P)
    M = zeros(rows, rows)
    for j in range(n):
        for i in range(n):
            row = j * n + i
            for k in range(n):
                M[row][j * n + k] += A[i][k]
                M[row][k * n + i] += A[j][k]
    rhs = [-complex(Q[i][j]) for j in range(n) for i in range(n)]
    sol = solve_linear(M, rhs)
    return [[sol[j * n + i] for j in range(n)] for i in range(n)]
