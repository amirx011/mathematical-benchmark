// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_invariant.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

// ---------------------------------------------------------------------------
// Decomposition invariants
// ---------------------------------------------------------------------------

bool compare_invariant(const json& exp, const json& ans, double abs_tol, double rel_tol,
                       std::string& detail) {
    if (!exp.is_object() || !exp.contains("op") || !exp["op"].is_string()) {
        detail = "decomposition_invariant expects {\"op\":..., \"matrix\":...}";
        return false;
    }
    std::string op = lower(exp["op"].get<std::string>());
    std::optional<CMatrix> A;
    if (exp.contains("matrix")) A = parse_cmatrix_json(exp["matrix"]);
    else if (exp.contains("A")) A = parse_cmatrix_json(exp["A"]);
    if (!A || !cmat_rectangular(*A)) {
        detail = "decomposition_invariant expected matrix is missing or invalid";
        return false;
    }
    NamedMap nm = collect_named(ans);
    const double tol = std::max({abs_tol, rel_tol, 1e-5});
    auto fail = [&](const std::string& msg) {
        detail = msg;
        return false;
    };
    auto is_square = [](const CMatrix& m) {
        return cmat_rectangular(m) && m.size() == m[0].size();
    };

    if (op == "lu") {
        auto L = get_named_cmatrix(nm, {"L"});
        auto U = get_named_cmatrix(nm, {"U"});
        if (!L || !U) return fail("LU answer did not contain L and U matrices");
        if (!is_square(*A)) return fail("LU expected matrix must be square");
        const size_t n = A->size();
        if (!is_square(*L) || !is_square(*U) || L->size() != n || U->size() != n)
            return fail("LU factor dimensions do not match A");
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!is_lower_triangular_c(*L, tol * scale))
            return fail("L is not lower triangular");
        if (!is_upper_triangular_c(*U, tol * scale))
            return fail("U is not upper triangular");
        auto P = get_named_cmatrix(nm, {"P"});
        if (P) {
            if (!is_square(*P) || P->size() != n)
                return fail("LU permutation matrix dimension mismatch");
            if (!cproduct_close({&*P, &*A}, {&*L, &*U}, tol, scale))
                return fail("P*A != L*U");
            detail = "LU invariant L lower triangular, U upper triangular, P*A=L*U satisfied";
        } else {
            if (!cproduct_close({&*A}, {&*L, &*U}, tol, scale))
                return fail("L*U != A");
            detail = "LU invariant L lower triangular, U upper triangular, L*U=A satisfied";
        }
        return true;
    }

    if (op == "qr") {
        auto Q = get_named_cmatrix(nm, {"Q"});
        auto R = get_named_cmatrix(nm, {"R"});
        if (!Q || !R) return fail("QR answer did not contain Q and R matrices");
        const size_t m = A->size();
        const size_t n = A->front().size();
        if (!cmat_rectangular(*Q) || !cmat_rectangular(*R))
            return fail("QR factors are not rectangular matrices");
        if (Q->size() != m || R->front().size() != n ||
            Q->front().size() != R->size() || Q->front().size() == 0)
            return fail("QR factor dimensions do not match A");
        if (!is_orthonormal_columns_c(*Q, tol))
            return fail("Q does not have orthonormal columns");
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!is_upper_triangular_c(*R, tol * scale))
            return fail("R is not upper triangular");
        if (!cproduct_close({&*Q, &*R}, {&*A}, tol, scale))
            return fail("Q*R != A");
        detail = "QR invariant Q^H Q=I, R upper triangular, Q*R=A satisfied";
        return true;
    }

    if (op == "svd") {
        auto U = get_named_cmatrix(nm, {"U"});
        auto S = get_named_cmatrix(nm, {"S"});
        auto V = get_named_cmatrix(nm, {"V"});
        if (!U || !S || !V)
            return fail("SVD answer did not contain U, S, V matrices");
        const size_t m = A->size();
        const size_t n = A->front().size();
        if (!cmat_rectangular(*U) || !cmat_rectangular(*S) || !cmat_rectangular(*V))
            return fail("SVD factors are not rectangular matrices");
        const size_t k = std::min(m, n);
        const size_t ur = U->size(), uc = U->front().size();
        const size_t sr = S->size(), sc = S->front().size();
        const size_t vr = V->size(), vc = V->front().size();
        const bool fullShape =
            (ur == m && uc == m && sr == m && sc == n && vr == n && vc == n);
        const bool thinShape =
            (ur == m && uc == k && sr == k && sc == k && vr == n && vc == k);
        if (!fullShape && !thinShape)
            return fail("SVD factor dimensions do not match A");
        if (!is_orthonormal_columns_c(*U, tol))
            return fail("U does not have orthonormal columns");
        if (!is_orthonormal_columns_c(*V, tol))
            return fail("V does not have orthonormal columns");
        const double s_scale = std::max(1.0, cmat_norm(*S));
        if (!is_diagonal_c(*S, tol * s_scale))
            return fail("S is not diagonal");
        for (size_t i = 0; i < k; ++i) {
            const cd diag = (*S)[i][i];
            if (std::fabs(diag.imag()) > tol * s_scale ||
                diag.real() < -tol * s_scale)
                return fail("S has a negative or complex singular value");
        }
        CMatrix vh = cmat_adjoint(*V);
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!cproduct_close({&*U, &*S, &vh}, {&*A}, tol, scale))
            return fail("U*S*V^H != A");
        detail = "SVD invariant U^H U=I, V^H V=I, S diagonal, U*S*V^H=A satisfied";
        return true;
    }

    if (op == "eigen" || op == "diagonalize") {
        auto P = get_named_cmatrix(nm, {"P"});
        auto D = get_named_cmatrix(nm, {"D"});
        if (!P || !D)
            return fail("diagonalization answer did not contain P and D matrices");
        if (!is_square(*A)) return fail("eigen/diagonalize expected matrix must be square");
        const size_t n = A->size();
        if (!is_square(*P) || !is_square(*D) || P->size() != n || D->size() != n)
            return fail("eigen/diagonalize factor dimensions do not match A");
        const double d_scale = std::max(1.0, cmat_norm(*D));
        if (!is_diagonal_c(*D, tol * d_scale))
            return fail("D is not diagonal");
        if (!is_invertible_c(*P, std::max(tol, 1e-12)))
            return fail("P is not invertible");
        const double scale = std::max(1.0, cmat_norm(*A)) *
                             std::max(1.0, cmat_norm(*P));
        if (!cproduct_close({&*A, &*P}, {&*P, &*D}, tol, scale))
            return fail("A*P != P*D");
        detail = "eigen/diagonalization invariant D diagonal, P invertible, A*P=P*D satisfied";
        return true;
    }

    if (op == "schur") {
        auto Q = get_named_cmatrix(nm, {"Q"});
        auto T = get_named_cmatrix(nm, {"T"});
        if (!Q || !T) return fail("Schur answer did not contain Q and T matrices");
        if (!is_square(*A)) return fail("Schur expected matrix must be square");
        const size_t n = A->size();
        if (!is_square(*Q) || !is_square(*T) || Q->size() != n || T->size() != n)
            return fail("Schur factor dimensions do not match A");
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!is_unitary_c(*Q, tol))
            return fail("Schur Q is not unitary");
        if (!is_upper_triangular_c(*T, tol * scale))
            return fail("Schur T is not upper triangular");
        CMatrix qh = cmat_adjoint(*Q);
        if (!cproduct_close({&*Q, &*T, &qh}, {&*A}, tol, scale))
            return fail("Q*T*Q^H != A");
        detail = "Schur invariant Q unitary, T upper triangular, Q*T*Q^H=A satisfied";
        return true;
    }

    if (op == "polar") {
        auto U = get_named_cmatrix(nm, {"U"});
        auto P = get_named_cmatrix(nm, {"P"});
        if (!U || !P) return fail("polar answer did not contain U and P matrices");
        if (!is_square(*A)) return fail("polar expected matrix must be square");
        const size_t n = A->size();
        if (!is_square(*U) || !is_square(*P) || U->size() != n || P->size() != n)
            return fail("polar factor dimensions do not match A");
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!is_unitary_c(*U, tol)) return fail("polar U is not unitary");
        if (!is_hermitian_psd_c(*P, tol))
            return fail("polar P is not Hermitian positive semidefinite");
        if (!cproduct_close({&*U, &*P}, {&*A}, tol, scale))
            return fail("U*P != A");
        detail = "polar invariant U^H U=I, P Hermitian PSD, U*P=A satisfied";
        return true;
    }

    if (op == "pseudoinverse") {
        auto Ap = get_named_cmatrix(nm, {"A^+", "A+", "Aplus", "pinv", "A⁺"});
        if (!Ap) return fail("pseudoinverse answer did not contain A^+ matrix");
        const size_t m = A->size();
        const size_t n = A->front().size();
        if (!cmat_rectangular(*Ap) || Ap->size() != n || Ap->front().size() != m)
            return fail("pseudoinverse A^+ has wrong dimensions");
        const double sa = std::max(1.0, cmat_norm(*A));
        const double sap = std::max(1.0, cmat_norm(*Ap));
        const double sprod = sa * sap;
        if (!cproduct_close({&*A, &*Ap, &*A}, {&*A}, tol, sprod))
            return fail("Penrose identity A*A^+*A=A failed");
        if (!cproduct_close({&*Ap, &*A, &*Ap}, {&*Ap}, tol, sprod))
            return fail("Penrose identity A^+*A*A^+=A^+ failed");
        CMatrix ah = cmat_adjoint(*A);
        CMatrix aph = cmat_adjoint(*Ap);
        // (A A^+)^H = A^{+H} A^H and (A^+ A)^H = A^H A^{+H}.
        if (!cproduct_close({&*A, &*Ap}, {&aph, &ah}, tol, sprod))
            return fail("Penrose identity (A*A^+)^H=A*A^+ failed");
        if (!cproduct_close({&*Ap, &*A}, {&ah, &aph}, tol, sprod))
            return fail("Penrose identity (A^+*A)^H=A^+*A failed");
        detail = "pseudoinverse satisfies the four Penrose identities";
        return true;
    }

    if (op == "cholesky") {
        auto L = get_named_cmatrix(nm, {"L"});
        if (!L) {
            for (const char* key : {"result_expr", "canonical_result", "solution"}) {
                L = named_complex_matrix(nm, key);
                if (L) break;
            }
        }
        if (!L) {
            CMatrix gm = extract_got_cmatrix(ans);
            if (!gm.empty()) L = gm;
        }
        if (!L) return fail("Cholesky answer did not contain L matrix");
        if (!is_square(*A)) return fail("Cholesky expected matrix must be square");
        const size_t n = A->size();
        if (!is_square(*L) || L->size() != n)
            return fail("Cholesky factor dimensions do not match A");
        const double scale = std::max(1.0, cmat_norm(*A));
        if (!is_lower_triangular_c(*L, tol * scale))
            return fail("Cholesky L is not lower triangular");
        for (size_t i = 0; i < n; ++i) {
            const cd d = (*L)[i][i];
            if (std::fabs(d.imag()) > tol * scale || d.real() <= 0.0)
                return fail("Cholesky diagonal is not positive real");
        }
        CMatrix lh = cmat_adjoint(*L);
        if (!cproduct_close({&*L, &lh}, {&*A}, tol, scale))
            return fail("L*L^H != A");
        detail = "Cholesky invariant L lower triangular, positive real diagonal, L*L^H=A satisfied";
        return true;
    }

    if (op == "generalized_eigen" || op == "qz") {
        auto Q = get_named_cmatrix(nm, {"Q"});
        auto Z = get_named_cmatrix(nm, {"Z"});
        auto S = get_named_cmatrix(nm, {"S"});
        auto T = get_named_cmatrix(nm, {"T"});
        if (!Q || !Z || !S || !T)
            return fail("generalized eigen answer did not contain Q, Z, S, T matrices");
        if (!is_square(*A)) return fail("generalized eigen expected A must be square");
        const size_t n = A->size();
        CMatrix B;
        if (exp.contains("B")) {
            auto Bopt = parse_cmatrix_json(exp["B"]);
            if (!Bopt || !is_square(*Bopt) || Bopt->size() != n)
                return fail("generalized eigen expected B is missing or has wrong dimensions");
            B = *Bopt;
        } else if (exp.contains("matrix_b")) {
            auto Bopt = parse_cmatrix_json(exp["matrix_b"]);
            if (!Bopt || !is_square(*Bopt) || Bopt->size() != n)
                return fail("generalized eigen expected B is missing or has wrong dimensions");
            B = *Bopt;
        } else {
            B = cmat_identity(n);
        }
        if (!is_square(*Q) || !is_square(*Z) || !is_square(*S) || !is_square(*T) ||
            Q->size() != n || Z->size() != n || S->size() != n || T->size() != n)
            return fail("generalized eigen factor dimensions do not match A and B");
        const double scaleA = std::max(1.0, cmat_norm(*A));
        const double scaleB = std::max(1.0, cmat_norm(B));
        if (!is_unitary_c(*Q, tol))
            return fail("generalized eigen Q is not unitary");
        if (!is_unitary_c(*Z, tol))
            return fail("generalized eigen Z is not unitary");
        if (!is_upper_triangular_c(*S, tol * scaleA))
            return fail("generalized eigen S is not upper triangular");
        if (!is_upper_triangular_c(*T, tol * scaleB))
            return fail("generalized eigen T is not upper triangular");
        CMatrix zh = cmat_adjoint(*Z);
        if (!cproduct_close({&*Q, &*S, &zh}, {&*A}, tol, scaleA))
            return fail("Q*S*Z^H != A");
        if (!cproduct_close({&*Q, &*T, &zh}, {&B}, tol, scaleB))
            return fail("Q*T*Z^H != B");
        if (exp.contains("eigenvalues")) {
            std::vector<cd> expected_eigs = expected_complex_list(exp["eigenvalues"]);
            std::vector<cd> got_eigs;
            got_eigs.reserve(n);
            for (size_t i = 0; i < n; ++i) {
                cd tii = (*T)[i][i];
                if (std::abs(tii) <= 1e-14 * scaleB)
                    return fail("generalized eigen T diagonal is singular");
                got_eigs.push_back((*S)[i][i] / tii);
            }
            std::string md;
            if (!match_multiset_c(expected_eigs, got_eigs, tol, tol, md))
                return fail("generalized eigenvalues mismatch: " + md);
        }
        detail = "generalized eigen invariant Q,Z unitary; S,T upper triangular; "
                 "Q*S*Z^H=A; Q*T*Z^H=B satisfied";
        return true;
    }

    if (op == "product" || op == "matrix_product" || op == "matmul") {
        std::optional<CMatrix> B;
        if (exp.contains("matrix_b")) B = parse_cmatrix_json(exp["matrix_b"]);
        else if (exp.contains("B")) B = parse_cmatrix_json(exp["B"]);
        if (!B || !cmat_rectangular(*B))
            return fail("matrix product expected B is missing or invalid");
        auto C = get_named_cmatrix(nm, {"C", "result", "product", "A*B", "AB"});
        if (!C) {
            CMatrix gm = extract_got_cmatrix(ans);
            if (!gm.empty()) C = gm;
        }
        if (!C || !cmat_rectangular(*C))
            return fail("matrix product answer did not contain C matrix");
        if (A->front().size() != B->size())
            return fail("matrix product A and B dimensions are incompatible");
        if (C->size() != A->size() || C->front().size() != B->front().size())
            return fail("matrix product C dimensions do not match A*B");
        const double scale = std::max(1.0, cmat_norm(*A) * cmat_norm(*B));
        if (!cproduct_close({&*A, &*B}, {&*C}, tol, scale))
            return fail("A*B != C");
        detail = "matrix product invariant A*B=C satisfied";
        return true;
    }

    if (op == "linear_solve" || op == "solve" || op == "linear_system") {
        std::optional<std::vector<cd>> bvec;
        if (exp.contains("rhs")) bvec = expected_cvector(exp["rhs"]);
        else if (exp.contains("b")) bvec = expected_cvector(exp["b"]);
        if (!bvec || bvec->empty())
            return fail("linear solve expected rhs vector is missing or invalid");
        std::vector<cd> x;
        if (!extract_got_cvector(ans, x) || x.empty())
            return fail("linear solve answer did not contain solution vector x");
        const size_t m = A->size();
        const size_t n = A->front().size();
        if (bvec->size() != m)
            return fail("linear solve rhs size does not match matrix rows");
        if (x.size() != n)
            return fail("linear solve solution size does not match matrix columns");
        Eigen::MatrixXcd ea;
        Eigen::VectorXcd ex(static_cast<Eigen::Index>(n));
        Eigen::VectorXcd eb(static_cast<Eigen::Index>(m));
        if (!cmat_to_eigen(*A, ea))
            return fail("linear solve expected matrix is invalid");
        for (size_t i = 0; i < n; ++i) ex(static_cast<Eigen::Index>(i)) = x[i];
        for (size_t i = 0; i < m; ++i) eb(static_cast<Eigen::Index>(i)) = (*bvec)[i];
        Eigen::VectorXcd r = ea * ex - eb;
        const double denom = cmat_norm(*A) * ex.norm() + eb.norm();
        const double bound = tol * std::max(1.0, denom);
        if (r.norm() > bound)
            return fail("linear solve residual ||Ax-b|| exceeds tolerance");
        detail = "linear solve residual ||Ax-b||/(||A||||x||+||b||) within tolerance";
        return true;
    }

    return fail("unknown decomposition invariant op '" + op + "'");
}

} // namespace detail
} // namespace answer_compare
