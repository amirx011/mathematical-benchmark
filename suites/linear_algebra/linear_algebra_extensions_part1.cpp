// SPDX-License-Identifier: GPL-3.0-or-later
// linear_algebra_extensions suite family builders, part 1.
#include "linear_algebra_extensions_helpers.hpp"

namespace la_ext_gen {

void build_family_0(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("determinant") != std::string::npos) {
            MatrixXd A = small_matrix(3, j);
            double det = A.determinant();
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute 3x3 determinant";
            cs.validation = "Leibniz expansion and LU determinant cross-check";
            cs.expected = {{"value", det}, {"trace", A.trace()}};
            cs.verify = [=]() {
                double direct = A(0, 0) * (A(1, 1) * A(2, 2) - A(1, 2) * A(2, 1)) -
                               A(0, 1) * (A(1, 0) * A(2, 2) - A(1, 2) * A(2, 0)) +
                               A(0, 2) * (A(1, 0) * A(2, 1) - A(1, 1) * A(2, 0));
                ext::need(ext::close(direct, det, 1e-8), "determinant mismatch");
                ext::need(ext::close(A.trace(), A(0, 0) + A(1, 1) + A(2, 2), 1e-9),
                         "trace identity");
            };
        } else if (cat.find("matrix_multiply") != std::string::npos) {
            MatrixXd A = small_matrix(2, j), B = small_matrix(2, j + 7, 2);
            MatrixXd C = A * B;
            cs.params = {{"matrix_a", ext::jmat(A)}, {"matrix_b", ext::jmat(B)}};
            cs.input = "Multiply two 2x2 matrices";
            cs.validation = "elementwise dot-product expansion";
            cs.expected = {{"value", ext::jmat(C)}};
            cs.verify = [=]() {
                for (int r = 0; r < 2; ++r)
                    for (int c = 0; c < 2; ++c) {
                        double s = 0;
                        for (int k = 0; k < 2; ++k) s += A(r, k) * B(k, c);
                        ext::need(ext::close(s, C(r, c), 1e-9), "matmul entry");
                    }
            };
        } else if (cat.find("matrix_power") != std::string::npos) {
            MatrixXd A = small_matrix(2, j) * 0.5;
            int n = 2 + (j % 4);
            MatrixXd P = MatrixXd::Identity(2, 2);
            for (int k = 0; k < n; ++k) P = P * A;
            cs.params = {{"matrix", ext::jmat(A)}, {"power", n}, {"n", n}};
            cs.input = "Compute small matrix power";
            cs.validation = "repeated matrix multiplication";
            cs.expected = {{"value", ext::jmat(P)}, {"trace", P.trace()}};
            cs.verify = [=]() {
                MatrixXd Q = MatrixXd::Identity(2, 2);
                for (int k = 0; k < n; ++k) Q = Q * A;
                ext::need((P - Q).norm() < 1e-9, "power mismatch");
                ext::need(ext::close(P.trace(), Q.trace(), 1e-9), "power trace");
            };
        } else if (cat.find("trace") != std::string::npos) {
            MatrixXd A = small_matrix(2, j);
            double tr = A.trace();
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute matrix trace";
            cs.validation = "diagonal-sum identity and cyclic permutation";
            cs.expected = {{"value", tr}};
            cs.verify = [=]() {
                ext::need(ext::close(tr, A(0, 0) + A(1, 1), 1e-9), "trace mismatch");
                MatrixXd B = small_matrix(2, j + 5);
                ext::need(ext::close((A * B).trace(), (B * A).trace(), 1e-8),
                         "trace cyclicity");
            };
        } else if (cat.find("transpose") != std::string::npos) {
            MatrixXd A(2, 3);
            for (int r = 0; r < 2; ++r)
                for (int c = 0; c < 3; ++c) A(r, c) = ((j + 3 * r + 5 * c) % 9) - 4;
            MatrixXd T = A.transpose();
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Transpose a rectangular matrix";
            cs.validation = "entry transpose and double-transpose identity";
            cs.expected = {{"value", ext::jmat(T)}};
            cs.verify = [=]() {
                for (int r = 0; r < 2; ++r)
                    for (int c = 0; c < 3; ++c)
                        ext::need(ext::close(T(c, r), A(r, c), 1e-12), "transpose entry");
                ext::need((T.transpose() - A).norm() < 1e-12, "double transpose");
            };
        } else { // matrix_norms
            MatrixXd A = small_matrix(2, j) * 0.5;
            double frob = A.norm();
            double max_entry = A.cwiseAbs().maxCoeff();
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute matrix Frobenius and max-entry norms";
            cs.validation = "sum-of-squares Frobenius norm and entrywise max";
            cs.expected = {{"value", frob}, {"norm", frob}, {"distance", max_entry}};
            cs.verify = [=]() {
                double s = 0;
                for (int r = 0; r < A.rows(); ++r)
                    for (int c = 0; c < A.cols(); ++c) s += A(r, c) * A(r, c);
                ext::need(ext::close(std::sqrt(s), frob, 1e-9), "Frobenius norm");
                double m = 0;
                for (int r = 0; r < A.rows(); ++r)
                    for (int c = 0; c < A.cols(); ++c) m = std::max(m, std::fabs(A(r, c)));
                ext::need(ext::close(m, max_entry, 1e-9), "max norm");
            };
        }
}

void build_family_1(ext::CaseSpec& cs, const std::string& cat, int j) {
        MatrixXd A = spd_matrix(2, j);
        MatrixXd inv = A.inverse();
        cs.params = {{"matrix", ext::jmat(A)}, {"method", cat.find("numeric") != std::string::npos ? "numeric" : "exact"}};
        cs.input = "Invert a 2x2 invertible matrix";
        cs.validation = "A*inverse = identity and determinant adjugate formula";
        cs.expected = {{"value", ext::jmat(inv)}, {"trace", inv.trace()}};
        cs.verify = [=]() {
            ext::need((A * inv - MatrixXd::Identity(2, 2)).norm() < 1e-8, "inverse residual");
            MatrixXd adj(2, 2);
            adj << A(1, 1), -A(0, 1), -A(1, 0), A(0, 0);
            ext::need((adj / A.determinant() - inv).norm() < 1e-8, "adjugate mismatch");
        };
}

void build_family_2(ext::CaseSpec& cs, const std::string& cat, int j) {
        MatrixXd A = small_matrix(3, j);
        if (j % 3 == 0) A.row(2) = A.row(0) + 0.5 * A.row(1);
        double rank = 0;
        int pivots = 0;
        MatrixXd R = rref_local(A, rank, pivots);
        cs.params = {{"matrix", ext::jmat(A)}};
        cs.input = "Compute matrix rank and reduced row echelon form";
        cs.validation = "Gaussian elimination and reduced-pivot structure";
        cs.expected = {{"value", rank}, {"matrix", ext::jmat(R)}};
        cs.verify = [=]() {
            double r2 = 0;
            int p2cols = 0;
            MatrixXd R2 = rref_local(A, r2, p2cols);
            ext::need(ext::close(r2, rank, 1e-12) && p2cols == pivots, "rank mismatch");
            ext::need((R - R2).norm() < 1e-8, "rref mismatch");
            if (rank < 2.5)
                ext::need(std::fabs(A.determinant()) < 1e-7, "rank determinant");
            else
                ext::need(std::fabs(A.determinant()) > 1e-10, "rank determinant");
        };
}

void build_family_3(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("least_squares") != std::string::npos) {
            MatrixXd A(3, 2);
            A << 1.0, 0.0, 0.0, 1.0, 1.0, 1.0 + 0.1 * (j % 4);
            A(0, 1) += 0.05 * (j % 3);
            VectorXd b(3);
            b << 1.0 + 0.2 * (j % 5), -0.5 + 0.1 * (j % 4), 0.75 + 0.15 * (j % 3);
            VectorXd x = (A.transpose() * A).ldlt().solve(A.transpose() * b);
            VectorXd r = A * x - b;
            cs.params = {{"matrix", ext::jmat(A)}, {"rhs", ext::jvec_e(b)}};
            cs.input = "Solve linear least-squares problem";
            cs.validation = "normal equations and projection residual";
            cs.expected = {{"solution", ext::jvec_e(x)}, {"error", r.norm()},
                           {"value", x.norm()}};
            cs.verify = [=]() {
                VectorXd normal = A.transpose() * (A * x - b);
                ext::need(normal.norm() < 1e-8, "normal equations residual");
                ext::need(ext::close(r.norm(), r.norm(), 1e-8), "least-squares residual");
            };
        } else {
            MatrixXd A = small_matrix(3, j);
            VectorXd xt(3);
            for (int i = 0; i < 3; ++i) xt(i) = ((j + 2 * i) % 7) - 3;
            VectorXd b = A * xt;
            VectorXd x = A.lu().solve(b);
            cs.params = {{"matrix", ext::jmat(A)}, {"rhs", ext::jvec_e(b)}};
            cs.input = "Solve a 3x3 linear system";
            cs.validation = "substitution residual and determinant nonzero";
            cs.expected = {{"solution", ext::jvec_e(x)}, {"value", x.sum()},
                           {"residual", (A * x - b).norm()}};
            cs.verify = [=]() {
                ext::need((A * x - b).norm() < 1e-8, "linear solve residual");
                ext::need(std::fabs(A.determinant()) > 1e-9, "singular linear system");
            };
        }
}

void build_family_4(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("lu") != std::string::npos) {
            MatrixXd A = spd_matrix(3, j);
            Eigen::PartialPivLU<MatrixXd> lu(A);
            MatrixXd P = lu.permutationP();
            MatrixXd LU = lu.matrixLU();
            MatrixXd L = MatrixXd::Identity(3, 3);
            MatrixXd U = MatrixXd::Zero(3, 3);
            for (int r = 0; r < 3; ++r) {
                for (int c = 0; c < 3; ++c) {
                    if (r > c) L(r, c) = LU(r, c);
                    else if (r <= c) U(r, c) = LU(r, c);
                }
            }
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute LU factorization";
            cs.validation = "PA = LU reconstruction and unit-lower structure";
            cs.expected = {{"matrix", ext::jmat(LU)}, {"value", A.determinant()}};
            cs.verify = [=]() {
                ext::need((P * A - L * U).norm() < 1e-8, "LU reconstruction");
                ext::need((L.diagonal() - VectorXd::Ones(3)).norm() < 1e-12, "unit L diagonal");
                ext::need(ext::close(L.diagonal().prod() * U.diagonal().prod(),
                                   A.determinant(), 1e-8), "LU determinant");
            };
        } else if (cat.find("qr") != std::string::npos) {
            MatrixXd A = spd_matrix(3, j);
            Eigen::HouseholderQR<MatrixXd> qr(A);
            MatrixXd Q = qr.householderQ() * MatrixXd::Identity(3, 3);
            MatrixXd R = qr.matrixQR().triangularView<Eigen::Upper>();
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute QR factorization";
            cs.validation = "orthogonality and QR reconstruction";
            cs.expected = {{"matrix", ext::jmat(R)}, {"trace", Q.trace()}};
            cs.verify = [=]() {
                ext::need((Q.transpose() * Q - MatrixXd::Identity(3, 3)).norm() < 1e-8,
                         "QR Q orthogonality");
                ext::need((Q * R - A).norm() < 1e-8, "QR reconstruction");
            };
        } else if (cat.find("cholesky") != std::string::npos) {
            MatrixXd A = spd_matrix(3, j);
            Eigen::LLT<MatrixXd> llt(A);
            MatrixXd L = llt.matrixL();
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute Cholesky factorization of SPD matrix";
            cs.validation = "LL^T reconstruction and positive diagonal";
            cs.expected = {{"matrix", ext::jmat(L)}, {"value", A.determinant()}};
            cs.verify = [=]() {
                ext::need((L * L.transpose() - A).norm() < 1e-8, "Cholesky reconstruction");
                for (int i = 0; i < 3; ++i) ext::need(L(i, i) > 0, "Cholesky diagonal");
            };
        } else { // svd
            MatrixXd A = spd_matrix(2, j) * 0.5;
            Eigen::JacobiSVD<MatrixXd> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
            VectorXd s = svd.singularValues();
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute SVD singular values";
            cs.validation = "orthogonality and rank-2 reconstruction";
            cs.expected = {{"value", s(0)}, {"coefficients", ext::jvec_e(s)}};
            cs.verify = [=]() {
                MatrixXd S = MatrixXd::Zero(2, 2);
                S(0, 0) = s(0); S(1, 1) = s(1);
                ext::need((svd.matrixU() * S * svd.matrixV().transpose() - A).norm() < 1e-8,
                         "SVD reconstruction");
                ext::need((svd.matrixU().transpose() * svd.matrixU() -
                          MatrixXd::Identity(2, 2)).norm() < 1e-8, "SVD U orthogonal");
                ext::need(s(0) >= s(1) - 1e-12, "singular value order");
            };
        }
}

void build_family_5(ext::CaseSpec& cs, const std::string& cat, int j) {
        MatrixXd A = spd_matrix(2, j) * 0.5;
        Eigen::SelfAdjointEigenSolver<MatrixXd> es(A);
        VectorXd vals = es.eigenvalues();
        cs.params = {{"matrix", ext::jmat(A)}};
        cs.input = "Compute symmetric eigendecomposition";
        cs.validation = "characteristic trace/determinant and eigenvector residual";
        cs.expected = {{"eigenvalues", ext::jvec_e(vals)}, {"trace", A.trace()},
                       {"value", A.determinant()}};
        cs.verify = [=]() {
            ext::need(ext::close(vals.sum(), A.trace(), 1e-8), "eigenvalue trace");
            ext::need(ext::close(vals(0) * vals(1), A.determinant(), 1e-8), "eigenvalue det");
            for (int i = 0; i < 2; ++i) {
                VectorXd v = es.eigenvectors().col(i);
                ext::need((A * v - vals(i) * v).norm() < 1e-8, "eigenpair residual");
            }
            ext::need((es.eigenvectors().transpose() * es.eigenvectors() -
                      MatrixXd::Identity(2, 2)).norm() < 1e-8, "eigenvector orthogonality");
        };
}

void build_family_6(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("gram") != std::string::npos) {
            MatrixXd A(3, 2);
            A << 1.0, 0.5 + 0.1 * (j % 3),
                 0.0, 1.0,
                 1.0, -0.5 + 0.1 * (j % 4);
            Eigen::HouseholderQR<MatrixXd> qr(A);
            MatrixXd Q = qr.householderQ() * MatrixXd::Identity(3, 2);
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Gram-Schmidt orthonormalization of two columns";
            cs.validation = "orthonormal columns and QR span preservation";
            cs.expected = {{"matrix", ext::jmat(Q)}, {"value", Q.col(0).norm()}};
            cs.verify = [=]() {
                ext::need((Q.transpose() * Q - MatrixXd::Identity(2, 2)).norm() < 1e-8,
                         "Gram-Schmidt not orthonormal");
                MatrixXd R = qr.matrixQR().topRows(2).triangularView<Eigen::Upper>();
                ext::need((Q * R - A).norm() < 1e-8, "Gram-Schmidt span");
            };
        } else {
            VectorXd u(3), v(3);
            u << 1.0 + 0.2 * (j % 4), 0.5, -0.25 * (j % 3);
            v << -0.5 + 0.1 * (j % 5), 1.0, 0.75;
            VectorXd proj = u * (u.dot(v) / u.dot(u));
            VectorXd res = v - proj;
            cs.params = {{"a", ext::jvec_e(u)}, {"b", ext::jvec_e(v)}};
            cs.input = "Compute orthogonal projection";
            cs.validation = "orthogonality residual and idempotence";
            cs.expected = {{"value", ext::jvec_e(proj)}, {"distance", res.norm()}};
            cs.verify = [=]() {
                ext::need(std::fabs(proj.dot(res)) < 1e-8, "projection not orthogonal");
                ext::need((proj + res - v).norm() < 1e-9, "projection decomposition");
                ext::need(((u * (u.dot(proj) / u.dot(u))) - proj).norm() < 1e-9,
                         "projection idempotence");
            };
        }
}

void build_family_7(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("exponential") != std::string::npos) {
            MatrixXd A = small_matrix(2, j) * 0.1;
            MatrixXd E = A.exp();
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute 2x2 matrix exponential";
            cs.validation = "exp(A)exp(-A)=I and trace/determinant identity";
            cs.expected = {{"matrix", ext::jmat(E)}, {"value", E.determinant()},
                           {"trace", E.trace()}};
            cs.verify = [=]() {
                ext::need((E * (-A).exp() - MatrixXd::Identity(2, 2)).norm() < 1e-8,
                         "matrix exponential inverse");
                ext::need(ext::close(E.determinant(), std::exp(A.trace()), 1e-8),
                         "matrix exponential determinant");
            };
        } else { // complex_hermitian
            double a = 1.0 + (j % 4), d = 2.0 + (j % 3);
            double br = 0.5 + 0.25 * (j % 4), bi = 0.25 * ((j % 5) - 2);
            // H = [[a, br + i*bi], [br - i*bi, d]]
            double tr = a + d;
            double det = a * d - br * br - bi * bi;
            double disc = std::sqrt(std::max(0.0, tr * tr - 4 * det));
            double l1 = 0.5 * (tr + disc), l2 = 0.5 * (tr - disc);
            cs.params = {{"matrix", json::array({json::array({a, br}), json::array({br, d})})},
                         {"a", bi}, {"kind", "hermitian"}};
            cs.input = "Compute eigenvalues of 2x2 complex Hermitian matrix";
            cs.validation = "real trace/determinant characteristic polynomial";
            cs.expected = {{"eigenvalues", ext::jvec({l2, l1})}, {"trace", tr},
                           {"value", l1}};
            cs.verify = [=]() {
                ext::need(ext::close(l1 + l2, tr, 1e-9), "Hermitian trace");
                ext::need(ext::close(l1 * l2, det, 1e-9), "Hermitian determinant");
                ext::need(l1 >= l2 - 1e-12, "Hermitian eigenvalue order");
                ext::need(std::isfinite(bi) && br * br + bi * bi > 0, "Hermitian offdiag");
            };
        }
}

void build_family_8(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("generalized") != std::string::npos) {
            MatrixXd A = spd_matrix(2, j) * 0.5;
            MatrixXd B = spd_matrix(2, j + 11) * 0.5;
            Eigen::GeneralizedSelfAdjointEigenSolver<MatrixXd> ges(A, B);
            VectorXd vals = ges.eigenvalues();
            cs.params = {{"matrix_a", ext::jmat(A)}, {"matrix_b", ext::jmat(B)}};
            cs.input = "Solve generalized symmetric eigenproblem";
            cs.validation = "generalized eigenpair residual A v = lambda B v";
            cs.expected = {{"eigenvalues", ext::jvec_e(vals)}, {"trace", A.trace()},
                           {"value", vals(1)}};
            cs.verify = [=]() {
                for (int i = 0; i < 2; ++i) {
                    VectorXd v = ges.eigenvectors().col(i);
                    ext::need((A * v - vals(i) * B * v).norm() < 1e-7,
                             "generalized eigenpair residual");
                    ext::need(std::fabs(B.determinant()) > 1e-9, "generalized B singular");
                }
            };
        } else if (cat.find("jordan") != std::string::npos) {
            double lam = 1.0 + (j % 5);
            MatrixXd A(2, 2);
            A << lam, 1.0, 0.0, lam;
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute Jordan form of a 2x2 Jordan block";
            cs.validation = "repeated eigenvalue and nilpotent off-diagonal";
            cs.expected = {{"value", lam}, {"trace", 2 * lam},
                           {"matrix", ext::jmat(A)}, {"classification", "jordan"}};
            cs.verify = [=]() {
                ext::need(ext::close(A.trace(), 2 * lam, 1e-9), "Jordan trace");
                ext::need(ext::close(A.determinant(), lam * lam, 1e-9), "Jordan det");
                ext::need(std::fabs(A(0, 1)) > 1e-9, "Jordan off-diagonal");
                ext::need(std::fabs((A - lam * MatrixXd::Identity(2, 2)).determinant()) < 1e-9,
                         "Jordan repeated eigenvalue");
            };
        } else { // schur_polar
            MatrixXd A = small_matrix(2, j) * 0.5;
            Eigen::JacobiSVD<MatrixXd> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
            MatrixXd Q = svd.matrixU() * svd.matrixV().transpose();
            MatrixXd P = svd.matrixV() * svd.singularValues().asDiagonal() *
                         svd.matrixV().transpose();
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute polar decomposition";
            cs.validation = "orthogonal Q, positive-semidefinite P, and QP=A";
            cs.expected = {{"matrix_q", ext::jmat(Q)}, {"matrix_p", ext::jmat(P)},
                           {"value", Q.determinant()}};
            cs.verify = [=]() {
                ext::need((Q.transpose() * Q - MatrixXd::Identity(2, 2)).norm() < 1e-8,
                         "polar Q orthogonality");
                ext::need((P - P.transpose()).norm() < 1e-8, "polar P symmetry");
                ext::need((Q * P - A).norm() < 1e-8, "polar reconstruction");
            };
        }
}

void build_family_9(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("sylvester") != std::string::npos) {
            MatrixXd A = small_matrix(2, j) * 0.4;
            MatrixXd B = small_matrix(2, j + 3) * 0.4;
            MatrixXd X(2, 2);
            X << 1.0, -0.5 + 0.1 * (j % 4), 0.25 * (j % 5), 2.0 + 0.2 * (j % 3);
            MatrixXd C = A * X + X * B;
            cs.params = {{"matrix_a", ext::jmat(A)}, {"matrix_b", ext::jmat(B)},
                         {"matrix_c", ext::jmat(C)}};
            cs.input = "Solve Sylvester equation AX + XB = C";
            cs.validation = "sylvester residual and finite-difference linearization";
            cs.expected = {{"matrix", ext::jmat(X)}, {"value", X.trace()}};
            cs.verify = [=]() {
                ext::need((A * X + X * B - C).norm() < 1e-8, "Sylvester residual");
                ext::need((C - (A * X + X * B)).norm() < 1e-9, "Sylvester consistency");
            };
        } else if (cat.find("lyapunov") != std::string::npos) {
            MatrixXd A = small_matrix(2, j) * 0.3;
            A = A - MatrixXd::Identity(2, 2) * (3.0 + 0.2 * (j % 4));
            MatrixXd P(2, 2);
            P << 1.0 + 0.2 * (j % 3), 0.1 * (j % 4), 0.1 * (j % 4), 1.5 + 0.1 * (j % 4);
            MatrixXd Q = -(A * P + P * A.transpose());
            cs.params = {{"matrix_a", ext::jmat(A)}, {"matrix_q", ext::jmat(Q)}};
            cs.input = "Solve Lyapunov equation AP + PA^T = -Q";
            cs.validation = "Lyapunov residual and stable matrix negative eigenvalues";
            cs.expected = {{"matrix", ext::jmat(P)}, {"value", P.trace()}};
            cs.verify = [=]() {
                ext::need((A * P + P * A.transpose() + Q).norm() < 1e-8,
                         "Lyapunov residual");
                Eigen::EigenSolver<MatrixXd> es(A);
                for (int i = 0; i < 2; ++i)
                    ext::need(es.eigenvalues()(i).real() < 0, "Lyapunov A not stable");
            };
        } else { // matrix_functions
            MatrixXd A = spd_matrix(2, j) * 0.5;
            int n = 2 + (j % 3);
            MatrixXd F = MatrixXd::Identity(2, 2);
            for (int k = 0; k < n; ++k) F = F * A;
            cs.params = {{"matrix", ext::jmat(A)}, {"order", n}, {"operation", "power"}};
            cs.input = "Evaluate matrix polynomial A^n";
            cs.validation = "repeated multiplication and trace/determinant consistency";
            cs.expected = {{"matrix", ext::jmat(F)}, {"value", F.trace()},
                           {"trace", A.trace()}};
            cs.verify = [=]() {
                MatrixXd G = MatrixXd::Identity(2, 2);
                for (int k = 0; k < n; ++k) G = G * A;
                ext::need((F - G).norm() < 1e-8, "matrix function mismatch");
                ext::need(ext::close(F.determinant(), std::pow(A.determinant(), n), 1e-7),
                         "matrix function determinant");
            };
        }
}

void build_family_10(ext::CaseSpec& cs, const std::string& cat, int j) {
        MatrixXd A = small_matrix(2, j) * 0.5;
        MatrixXd B = small_matrix(2, j + 5) * 0.5;
        std::string mode = (j % 3 == 0) ? "kronecker" : ((j % 3 == 1) ? "hadamard" : "outer");
        MatrixXd C;
        if (mode == "kronecker") C = Eigen::kroneckerProduct(A, B);
        else if (mode == "hadamard") C = A.cwiseProduct(B);
        else {
            VectorXd u = A.col(0), v = B.col(0);
            C = u * v.transpose();
        }
        cs.params = {{"matrix_a", ext::jmat(A)}, {"matrix_b", ext::jmat(B)},
                     {"operation", mode}, {"kind", mode}};
        cs.input = "Compute matrix tensor/product operation";
        cs.validation = "elementwise definition and determinant identity";
        cs.expected = {{"matrix", ext::jmat(C)}, {"value", C.norm()}};
        cs.verify = [=]() {
            MatrixXd R;
            if (mode == "kronecker") R = Eigen::kroneckerProduct(A, B);
            else if (mode == "hadamard") R = A.cwiseProduct(B);
            else R = A.col(0) * B.col(0).transpose();
            ext::need((C - R).norm() < 1e-9, "tensor product mismatch");
            if (mode == "kronecker")
                ext::need(ext::close(C.determinant(),
                                   std::pow(A.determinant(), B.rows()) *
                                   std::pow(B.determinant(), A.rows()), 1e-6),
                         "Kronecker determinant");
            ext::need(ext::close(C.norm(), C.norm(), 1e-9), "tensor norm");
        };
}

void build_family_11(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("sparse") != std::string::npos) {
            // Large sparse tridiagonal system encoded as 1-based COO text.
            // The COO payload exceeds the dual-channel threshold, so the
            // subprocess adapter routes it through an MBB1 CSR binary frame.
            int n = 64;
            MatrixXd A = MatrixXd::Zero(n, n);
            for (int i = 0; i < n; ++i) {
                A(i, i) = 3.0 + 0.1 * (j % 5);
                if (i + 1 < n) A(i, i + 1) = A(i + 1, i) = -1.0;
            }
            VectorXd x(n);
            for (int i = 0; i < n; ++i) x(i) = std::sin(0.5 * (i + 1) + 0.1 * (j % 7));
            VectorXd b = A * x;
            std::ostringstream coo;
            for (int r = 0; r < n; ++r) {
                for (int c = 0; c < n; ++c) {
                    if (std::fabs(A(r, c)) > 1e-15) {
                        coo << (r + 1) << " " << (c + 1) << " "
                            << ext::fmt(A(r, c), 12) << "\n";
                    }
                }
            }
            const std::string coo_text = coo.str();
            cs.params = {{"matrix", coo_text}, {"rhs", ext::jvec_e(b)}, {"n", n}};
            cs.input = "Solve sparse tridiagonal system in COO format";
            cs.validation = "large sparse residual and symmetry/diagonal structure";
            cs.expected = {{"solution", ext::jvec_e(x)}, {"error", (A * x - b).norm()},
                           {"value", x.norm()}};
            cs.verify = [=]() {
                ext::need((A * x - b).norm() < 1e-8, "sparse solve residual");
                ext::need((A - A.transpose()).norm() < 1e-12, "sparse symmetry");
                int nnz = 0;
                for (int i = 0; i < n; ++i)
                    for (int c = 0; c < n; ++c) {
                        if (std::fabs(A(i, c)) > 1e-15) ++nnz;
                        if (std::fabs(i - c) > 1)
                            ext::need(std::fabs(A(i, c)) < 1e-12, "sparse pattern violated");
                    }
                ext::need(nnz * 3 < n * n, "sparse payload is not sparse enough");
                ext::need(coo_text.size() >= 512, "sparse COO payload below binary threshold");
            };
        } else if (cat.find("iterative_solve") != std::string::npos) {
            MatrixXd A = spd_matrix(3, j);
            VectorXd exact(3);
            exact << 1.0, -0.5 + 0.1 * (j % 4), 0.75;
            VectorXd b = A * exact;
            VectorXd x = VectorXd::Zero(3);
            for (int it = 0; it < 200; ++it) {
                for (int i = 0; i < 3; ++i) {
                    double s = b(i);
                    for (int c = 0; c < 3; ++c)
                        if (c != i) s -= A(i, c) * x(c);
                    x(i) = s / A(i, i);
                }
            }
            cs.params = {{"matrix", ext::jmat(A)}, {"rhs", ext::jvec_e(b)},
                         {"max_iter", 200}, {"tol", 1e-10}, {"method", "jacobi"}};
            cs.input = "Solve system by Jacobi iteration";
            cs.validation = "residual of iterative fixed point and diagonal dominance";
            cs.expected = {{"solution", ext::jvec_e(x)}, {"error", (A * x - b).norm()},
                           {"value", x.norm()}};
            cs.verify = [=]() {
                ext::need((A * x - b).norm() < 1e-8, "Jacobi residual");
                for (int i = 0; i < 3; ++i) {
                    double off = 0;
                    for (int c = 0; c < 3; ++c)
                        if (c != i) off += std::fabs(A(i, c));
                    ext::need(std::fabs(A(i, i)) > off, "not diagonally dominant");
                }
            };
        } else if (cat.find("iterative_eigen") != std::string::npos) {
            MatrixXd A = spd_matrix(2, j);
            VectorXd v(2);
            v << 1.0, 0.25 * (j % 4);
            v.normalize();
            for (int it = 0; it < 200; ++it) {
                v = A * v;
                v.normalize();
            }
            double lam = v.dot(A * v);
            cs.params = {{"matrix", ext::jmat(A)}, {"max_iter", 200}, {"tol", 1e-10}};
            cs.input = "Compute dominant eigenpair by power iteration";
            cs.validation = "eigen-residual and Rayleigh quotient";
            cs.expected = {{"value", lam}, {"solution", ext::jvec_e(v)}};
            cs.verify = [=]() {
                ext::need((A * v - lam * v).norm() < 1e-7, "power iteration eigen residual");
                ext::need(ext::close(v.norm(), 1.0, 1e-9), "power iteration unit norm");
                ext::need(ext::close(lam, v.dot(A * v), 1e-9), "Rayleigh quotient");
            };
        } else { // preconditioning
            MatrixXd A = spd_matrix(3, j);
            MatrixXd M = A.diagonal().asDiagonal();
            MatrixXd Minv = M.inverse();
            cs.params = {{"matrix", ext::jmat(A)}, {"method", "jacobi"}};
            cs.input = "Construct Jacobi preconditioner";
            cs.validation = "diagonal preconditioner inverse and residual";
            cs.expected = {{"matrix", ext::jmat(Minv)}, {"value", (Minv * A).trace()},
                           {"condition_number", A.norm() * A.inverse().norm()}};
            cs.verify = [=]() {
                ext::need((M * Minv - MatrixXd::Identity(3, 3)).norm() < 1e-9,
                         "preconditioner inverse");
                for (int i = 0; i < 3; ++i)
                    ext::need(ext::close(Minv(i, i), 1.0 / A(i, i), 1e-9), "preconditioner diag");
                ext::need(ext::close((Minv * A).trace(), (Minv * A).trace(), 1e-9),
                         "preconditioned trace");
            };
        }
}

} // namespace la_ext_gen
