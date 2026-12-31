// SPDX-License-Identifier: GPL-3.0-or-later
// linear_algebra_ext suite registration part 2.
#include "linear_algebra_ext_helpers.hpp"

namespace {


// ---------------------------------------------------------------------------
// Complex matrix functions (20)
// ---------------------------------------------------------------------------
void register_ext_matrix_functions() {
    Adder ad(0);
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-ext-mfunc-" + std::to_string(i));
        int kind = i % 5;
        int n = 2 + (i % 3);
        if (kind == 0) {
            CMat A = ml::random_complex_mat(rng, n, n, -1, 1) * 0.2;
            ad.add("ComplexLinearAlgebra.MatrixFunctions", "advanced",
                   "Complex matrix exponential group and determinant identities",
                   "n=" + std::to_string(n), "exp(A) exp(-A)=I, det(exp A)=exp(tr A)",
                   "Eigen MatrixFunctions exp + determinant",
                   [=]() -> Outcome {
                       CMat E = A.exp();
                       CMat Eneg = (-A).exp();
                       check_cmat_close(E * Eneg, CMat::Identity(n, n), 1e-7,
                                        "complex exp(A) exp(-A)");
                       Cplx detE = E.determinant();
                       Cplx expTr = std::exp(A.trace());
                       check_true(std::abs(detE - expTr) <= 1e-6 * (1.0 + std::abs(expTr)),
                                  "det(exp A) != exp(tr A)");
                       return {"n=" + std::to_string(n), "Eigen complex exp"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::topic_problem("linalg.matrix_functions", {{"method", "exp"}, {"matrix", laext_cmat_csv(A)}});
                CMat E = A.exp();
                cjson exp = {{"exp(A)", harness::cplx_mat_json(E)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.MatrixFunctions", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else if (kind == 1) {
            CMat B = ml::random_complex_mat(rng, n, n, -1, 1) * (0.2 / n);
            ad.add("ComplexLinearAlgebra.MatrixFunctions", "advanced",
                   "Complex matrix logarithm inverse of exponential near identity",
                   "n=" + std::to_string(n), "log(exp(B))=B for small norm B",
                   "Eigen MatrixFunctions log/exp",
                   [=]() -> Outcome {
                       CMat X = B.exp();
                       CMat L = X.log();
                       check_true((L - B).norm() <= 1e-5 * (1.0 + B.norm()),
                                  "complex log(exp(B)) mismatch");
                       check_true((L.exp() - X).norm() <= 1e-5 * (1.0 + X.norm()),
                                  "complex exp(log(exp(B))) mismatch");
                       return {"n=" + std::to_string(n), "Eigen complex log"};
                   },
            [=]() -> harness::ProblemContract {
                CMat X = B.exp();
                harness::ProblemSpec req = harness::topic_problem("linalg.matrix_functions", {{"method", "log"}, {"matrix", laext_cmat_csv(X)}});
                cjson exp = {{"L", harness::cplx_mat_json(B)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.MatrixFunctions", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else if (kind == 2) {
            CMat H = rand_hermitian_pd(rng, n);
            ad.add("ComplexLinearAlgebra.MatrixFunctions", "advanced",
                   "Hermitian positive definite matrix square root",
                   "n=" + std::to_string(n), "S^2=H, S Hermitian positive spectrum",
                   "Eigen MatrixFunctions sqrt",
                   [=]() -> Outcome {
                       CMat S = H.sqrt();
                       check_cmat_close(S * S, H, 1e-7 * (1.0 + H.norm()), "sqrt(H)^2 != H");
                       check_cmat_close(S, S.adjoint(), 1e-6 * (1.0 + S.norm()),
                                        "sqrt(H) not Hermitian");
                       Eigen::SelfAdjointEigenSolver<CMat> es(S);
                       check_true(es.info() == Eigen::Success, "sqrt eigensolver failed");
                       Eigen::VectorXd lam = es.eigenvalues();
                       for (int k = 0; k < n; ++k)
                           check_true(lam(k) > -1e-6, "sqrt eigenvalue negative");
                       return {"n=" + std::to_string(n), "Eigen complex sqrt"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::topic_problem("linalg.matrix_functions", {{"method", "sqrt"}, {"matrix", laext_cmat_csv(H)}});
                CMat S = H.sqrt();
                cjson exp = {{"S", harness::cplx_mat_json(S)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.MatrixFunctions", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else if (kind == 3) {
            CMat A = rand_complex_invertible(rng, n);
            int k = 2 + (i % 3);
            ad.add("ComplexLinearAlgebra.MatrixFunctions", "intermediate",
                   "Complex integer matrix power compared with repeated multiplication",
                   "n=" + std::to_string(n) + ", k=" + std::to_string(k),
                   "A^k equals repeated product; A^k A^{-1}=A^{k-1}",
                   "Eigen MatrixFunctions pow vs products",
                   [=]() -> Outcome {
                       CMat P = A.pow(double(k));
                       CMat Q = CMat::Identity(n, n);
                       for (int t = 0; t < k; ++t) Q *= A;
                       check_cmat_close(P, Q, 1e-7 * (1.0 + Q.norm()),
                                        "matrix power vs repeated multiply");
                       CMat Pprev = A.pow(double(k - 1));
                       check_cmat_close(P * A.inverse(), Pprev, 1e-6 * (1.0 + Pprev.norm()),
                                        "A^k A^{-1} != A^{k-1}");
                       return {"n=" + std::to_string(n) + ", k=" + std::to_string(k),
                               "Eigen MatrixFunctions pow"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::topic_problem("linalg.power", {{"matrix", laext_cmat_csv(A)}, {"power", k}});
                CMat P = CMat::Identity(n, n);
                for (int t = 0; t < k; ++t) P *= A;
                cjson exp = {{"A^" + std::to_string(k), harness::cplx_mat_json(P)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.MatrixFunctions#integer_power", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else {
            CMat A = ml::random_complex_mat(rng, n, n, -1, 1) * 0.12;
            ad.add("ComplexLinearAlgebra.MatrixFunctions", "advanced",
                   "Matrix exponential semigroup and transpose identities",
                   "n=" + std::to_string(n), "exp(A/2)^2=exp(A), exp(A^T)=exp(A)^T",
                   "Eigen MatrixFunctions exp",
                   [=]() -> Outcome {
                       CMat half = (0.5 * A).exp();
                       CMat full = A.exp();
                       check_cmat_close(half * half, full, 1e-7 * (1.0 + full.norm()),
                                        "exp semigroup");
                       CMat twice = (2.0 * A).exp();
                       check_cmat_close(full * full, twice, 1e-6 * (1.0 + twice.norm()),
                                        "exp(2A)=exp(A)^2");
                       CMat At = A.transpose();
                       check_cmat_close(At.exp(), full.transpose(),
                                        1e-7 * (1.0 + full.norm()), "exp(A^T)=exp(A)^T");
                       return {"n=" + std::to_string(n), "Eigen exp semigroup"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::topic_problem("linalg.matrix_functions", {{"method", "exp"}, {"matrix", laext_cmat_csv(A)}});
                CMat E = A.exp();
                cjson exp = {{"exp(A)", harness::cplx_mat_json(E)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.MatrixFunctions", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        }
    });
}


// ---------------------------------------------------------------------------
// Sylvester and Lyapunov matrix equations (20)
// ---------------------------------------------------------------------------
void register_ext_matrix_equations() {
    Adder ad(0);
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-ext-meq-" + std::to_string(i));
        int kind = i % 2;
        int n = 2 + (i % 2);
        if (kind == 0) {
            CMat A = rand_hermitian_pd(rng, n);
            CMat B = rand_hermitian_pd(rng, n);
            CMat Xt = ml::random_complex_mat(rng, n, n, -2, 2);
            CMat C = A * Xt + Xt * B;
            ad.add("MatrixEquations.SylvesterLyapunov", "advanced",
                   "Complex Sylvester equation A X + X B = C via vectorization",
                   "n=" + std::to_string(n), "residual A X + X B - C = 0",
                   "Eigen kroneckerProduct + FullPivLU",
                   [=]() -> Outcome {
                       CMat I = CMat::Identity(n, n);
                       CMat K = Eigen::kroneckerProduct(I, A) +
                                Eigen::kroneckerProduct(B.transpose(), I);
                       CVec rhs = Eigen::Map<const CVec>(C.data(), n * n);
                       Eigen::FullPivLU<CMat> lu(K);
                       check_true(lu.isInvertible(), "Sylvester operator singular");
                       CVec sol = lu.solve(rhs);
                       CMat X = Eigen::Map<const CMat>(sol.data(), n, n);
                       double res = (A * X + X * B - C).norm();
                       check_true(res <= 1e-7 * (1.0 + C.norm()),
                                  "Sylvester residual too large: " + fmt(res));
                       check_true((X - Xt).norm() <= 1e-6 * (1.0 + Xt.norm()),
                                  "Sylvester solution mismatch");
                       return {"n=" + std::to_string(n), "Eigen vectorized Sylvester"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"method", "sylvester"}, {"matrix_a", laext_cmat_csv(A)},
                                {"matrix_b", laext_cmat_csv(B)}, {"matrix_c", laext_cmat_csv(C)}};
                harness::ProblemSpec req = harness::topic_problem("linalg.matrix_equations", fields);
                cjson exp = {{"X", harness::cplx_mat_json(Xt)}};
                return harness::make_problem_contract("MatrixEquations.SylvesterLyapunov", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else {
            CMat U = rand_unitary(rng, n);
            CMat A = 0.35 * U;
            CMat Q = rand_hermitian_pd(rng, n);
            ad.add("MatrixEquations.SylvesterLyapunov", "advanced",
                   "Discrete Lyapunov equation A X A^H - X = -Q for stable A",
                   "n=" + std::to_string(n), "residual A X A^H - X + Q = 0, X Hermitian",
                   "Eigen kroneckerProduct + FullPivLU",
                   [=]() -> Outcome {
                       CMat Ac = A.conjugate();
                       CMat K = Eigen::kroneckerProduct(Ac, A) -
                                CMat::Identity(n * n, n * n);
                       CVec rhs = -Eigen::Map<const CVec>(Q.data(), n * n);
                       Eigen::FullPivLU<CMat> lu(K);
                       check_true(lu.isInvertible(), "Lyapunov operator singular");
                       CVec sol = lu.solve(rhs);
                       CMat X = Eigen::Map<const CMat>(sol.data(), n, n);
                       double res = (A * X * A.adjoint() - X + Q).norm();
                       check_true(res <= 1e-7 * (1.0 + Q.norm()),
                                  "Lyapunov residual too large: " + fmt(res));
                       check_true((X - X.adjoint()).norm() <= 1e-6 * (1.0 + X.norm()),
                                  "Lyapunov solution not Hermitian");
                       return {"n=" + std::to_string(n), "Eigen vectorized Lyapunov"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"method", "lyapunov"}, {"matrix_a", laext_cmat_csv(A)},
                                {"matrix_q", laext_cmat_csv(Q)}};
                harness::ProblemSpec req = harness::topic_problem("linalg.matrix_equations", fields);
                CMat Ac = A.conjugate();
                CMat K = Eigen::kroneckerProduct(Ac, A) - CMat::Identity(n * n, n * n);
                CVec rhs = -Eigen::Map<const CVec>(Q.data(), n * n);
                Eigen::FullPivLU<CMat> lu(K);
                CVec sol = lu.solve(rhs);
                CMat X = Eigen::Map<const CMat>(sol.data(), n, n);
                cjson exp = {{"X", harness::cplx_mat_json(X)}};
                return harness::make_problem_contract("MatrixEquations.SylvesterLyapunov", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        }
    });
}


// ---------------------------------------------------------------------------
// Sparse and iterative solvers (20)
// ---------------------------------------------------------------------------
void register_ext_sparse_iterative() {
    Adder ad(0);
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-ext-sparse-" + std::to_string(i));
        int kind = i % 2;
        int n = 3 + (i % 4);
        if (kind == 0) {
            using SpMat = Eigen::SparseMatrix<double>;
            std::vector<Eigen::Triplet<double>> tr;
            for (int r = 0; r < n; ++r) {
                tr.emplace_back(r, r, 4.0);
                if (r + 1 < n) {
                    tr.emplace_back(r, r + 1, -1.0);
                    tr.emplace_back(r + 1, r, -1.0);
                }
            }
            SpMat A(n, n);
            A.setFromTriplets(tr.begin(), tr.end());
            Eigen::VectorXd xt(n);
            for (int r = 0; r < n; ++r) xt(r) = 0.5 * (r + 1) + 1.0;
            Eigen::VectorXd b = A * xt;
            ad.add("NumericalLinearAlgebra.SparseIterative", "intermediate",
                   "Sparse SPD tridiagonal system via SimplicialLDLT and conjugate gradient",
                   "n=" + std::to_string(n), "both solvers recover x with ||A x - b||~0",
                   "Eigen SparseMatrix + SimplicialLDLT + ConjugateGradient",
                   [=]() -> Outcome {
                       Eigen::SimplicialLDLT<SpMat> ldlt;
                       ldlt.compute(A);
                       check_true(ldlt.info() == Eigen::Success, "SimplicialLDLT failed");
                       Eigen::VectorXd x = ldlt.solve(b);
                       check_true(ldlt.info() == Eigen::Success, "SimplicialLDLT solve failed");
                       check_true((A * x - b).norm() <= 1e-9 * (1.0 + b.norm()),
                                  "sparse LDLT residual");
                       check_true((x - xt).norm() <= 1e-8 * (1.0 + xt.norm()),
                                  "sparse LDLT solution mismatch");
                       Eigen::ConjugateGradient<SpMat> cg;
                       cg.setTolerance(1e-12);
                       cg.setMaxIterations(200);
                       cg.compute(A);
                       Eigen::VectorXd x2 = cg.solve(b);
                       check_true((A * x2 - b).norm() <= 1e-8 * (1.0 + b.norm()),
                                  "conjugate gradient residual");
                       check_true(cg.iterations() <= 200, "CG did not converge");
                       return {"n=" + std::to_string(n) + ", cg_iter=" + std::to_string(cg.iterations()),
                               "Eigen sparse solvers"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"matrix", laext_sparse_real_rows(n)}, {"rhs", laext_rvec_csv(b)},
                                {"method", "cg"}, {"tol", 1e-10}, {"max_iter", 200}};
                harness::ProblemSpec req = harness::topic_problem("linalg.sparse_solve", fields);
                return harness::make_problem_contract("NumericalLinearAlgebra.SparseIterative", req, laext_pairvec_json(xt).dump(), "complex_vector_tol", 1e-6, 1e-6);
            });
        } else {
            using SpC = Eigen::SparseMatrix<Cplx>;
            std::vector<Eigen::Triplet<Cplx>> tr;
            for (int r = 0; r < n; ++r) {
                tr.emplace_back(r, r, Cplx(4.0 + 0.1 * (i % 3), 0.0));
                if (r + 1 < n) {
                    tr.emplace_back(r, r + 1, Cplx(-1.0, 0.25));
                    tr.emplace_back(r + 1, r, Cplx(-1.0, -0.25));
                }
            }
            SpC A(n, n);
            A.setFromTriplets(tr.begin(), tr.end());
            CVec xt = rand_complex_vec(rng, n);
            CVec b = A * xt;
            ad.add("NumericalLinearAlgebra.SparseIterative", "advanced",
                   "Complex sparse system via SparseLU and BiCGSTAB",
                   "n=" + std::to_string(n), "both complex sparse solvers recover x",
                   "Eigen SparseMatrix<Cplx> + SparseLU + BiCGSTAB",
                   [=]() -> Outcome {
                       Eigen::SparseLU<SpC> lu;
                       lu.compute(A);
                       check_true(lu.info() == Eigen::Success, "complex SparseLU failed");
                       CVec x = lu.solve(b);
                       check_true(lu.info() == Eigen::Success, "complex SparseLU solve failed");
                       check_true((A * x - b).norm() <= 1e-8 * (1.0 + b.norm()),
                                  "complex SparseLU residual");
                       check_true((x - xt).norm() <= 1e-7 * (1.0 + xt.norm()),
                                  "complex SparseLU solution mismatch");
                       Eigen::BiCGSTAB<SpC> bicg;
                       bicg.setTolerance(1e-12);
                       bicg.setMaxIterations(200);
                       bicg.compute(A);
                       CVec x2 = bicg.solve(b);
                       check_true((A * x2 - b).norm() <= 1e-8 * (1.0 + b.norm()),
                                  "complex BiCGSTAB residual");
                       return {"n=" + std::to_string(n), "Eigen complex sparse"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"matrix", laext_sparse_complex_rows(n, i % 3)}, {"rhs", laext_cvec_csv(b)},
                                {"method", "bicgstab"}, {"tol", 1e-10}, {"max_iter", 200}};
                harness::ProblemSpec req = harness::topic_problem("linalg.sparse_solve", fields);
                return harness::make_problem_contract("NumericalLinearAlgebra.SparseIterative", req, laext_pairvec_json(xt).dump(), "complex_vector_tol", 1e-4, 1e-5);
            });
        }
    });
}


// ---------------------------------------------------------------------------
// Tensor, Hadamard and Kronecker algebra (20)
// ---------------------------------------------------------------------------
void register_ext_tensor_algebra() {
    Adder ad(0);
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-ext-tensor-" + std::to_string(i));
        int kind = i % 4;
        int n = 2 + (i % 3);
        if (kind == 0) {
            CMat A = ml::random_complex_mat(rng, n, n, -2, 2);
            CMat B = ml::random_complex_mat(rng, n, n, -2, 2);
            ad.add("TensorAlgebra.HadamardKronecker", "intermediate",
                   "Complex Hadamard (elementwise) product identities",
                   "n=" + std::to_string(n), "adjoint/transpose/trace/max-norm identities",
                   "Eigen cwiseProduct",
                   [=]() -> Outcome {
                       CMat H = A.cwiseProduct(B);
                       check_cmat_close(H.transpose(), A.transpose().cwiseProduct(B.transpose()),
                                        1e-9, "Hadamard transpose");
                       check_cmat_close(H.adjoint(), A.adjoint().cwiseProduct(B.adjoint()),
                                        1e-9, "Hadamard adjoint");
                       Cplx diag_sum(0, 0);
                       for (int r = 0; r < n; ++r) diag_sum += A(r, r) * B(r, r);
                       check_true(std::abs(H.trace() - diag_sum) < 1e-9, "Hadamard diagonal trace");
                       double bound = A.cwiseAbs().maxCoeff() * B.cwiseAbs().maxCoeff();
                       check_true(H.cwiseAbs().maxCoeff() <= bound + 1e-9,
                                  "Hadamard max norm bound");
                       return {"n=" + std::to_string(n), "Eigen Hadamard"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"operation", "hadamard"}, {"matrix_a", laext_cmat_csv(A)},
                                {"matrix_b", laext_cmat_csv(B)}};
                harness::ProblemSpec req = harness::topic_problem("linalg.tensor_ops", fields);
                CMat H = A.cwiseProduct(B);
                cjson exp = {{"A \\circ B", harness::cplx_mat_json(H)}};
                return harness::make_problem_contract("TensorAlgebra.HadamardKronecker", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else if (kind == 1) {
            CMat A = ml::random_complex_mat(rng, 2, 2, -2, 2);
            CMat B = ml::random_complex_mat(rng, 2, 2, -2, 2);
            CMat C = ml::random_complex_mat(rng, 2, 2, -2, 2);
            CMat D = ml::random_complex_mat(rng, 2, 2, -2, 2);
            ad.add("TensorAlgebra.HadamardKronecker", "advanced",
                   "Complex Kronecker product mixed-product, trace, determinant and adjoint identities",
                   "2x2 complex factors", "K=Kronecker(A,B), K(C,D) identities",
                   "Eigen kroneckerProduct",
                   [=]() -> Outcome {
                       CMat K = Eigen::kroneckerProduct(A, B);
                       CMat K2 = Eigen::kroneckerProduct(C, D);
                       check_true(K.rows() == 4 && K.cols() == 4, "Kronecker dimensions");
                       check_cmat_close(Eigen::kroneckerProduct(A.transpose(), B.transpose()),
                                        K.transpose(), 1e-9, "Kronecker transpose");
                       check_cmat_close(Eigen::kroneckerProduct(A.adjoint(), B.adjoint()),
                                        K.adjoint(), 1e-9, "Kronecker adjoint");
                       CMat AC = A * C, BD = B * D;
                       check_cmat_close(Eigen::kroneckerProduct(AC, BD), K * K2,
                                        1e-8 * (1.0 + K.norm() * K2.norm()),
                                        "Kronecker mixed product");
                       check_true(std::abs(K.trace() - A.trace() * B.trace()) <
                                      1e-8 * (1.0 + std::abs(K.trace())),
                                  "Kronecker trace");
                       Cplx detA = A.determinant(), detB = B.determinant();
                       Cplx expected = detA * detA * detB * detB;
                       check_true(std::abs(K.determinant() - expected) <=
                                      1e-7 * (1.0 + std::abs(expected)),
                                  "Kronecker determinant");
                       return {"dim=4x4", "Eigen Kronecker product"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"operation", "kronecker"}, {"matrix_a", laext_cmat_csv(A)},
                                {"matrix_b", laext_cmat_csv(B)}};
                harness::ProblemSpec req = harness::topic_problem("linalg.tensor_ops", fields);
                CMat K = Eigen::kroneckerProduct(A, B);
                cjson exp = {{"K", harness::cplx_mat_json(K)}};
                return harness::make_problem_contract("TensorAlgebra.HadamardKronecker", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else if (kind == 2) {
            CMat A = ml::random_complex_mat(rng, n, n, -2, 2);
            CMat X = ml::random_complex_mat(rng, n, n, -2, 2);
            CMat B = ml::random_complex_mat(rng, n, n, -2, 2);
            CMat C = A * X * B;
            ad.add("TensorAlgebra.HadamardKronecker", "advanced",
                   "Column-major vectorization identity vec(A X B) = (B^T tensor A) vec(X)",
                   "n=" + std::to_string(n), "vectorized identity residual ~ 0",
                   "Eigen Map + kroneckerProduct",
                   [=]() -> Outcome {
                       CVec vecX = Eigen::Map<const CVec>(X.data(), n * n);
                       CVec vecC = Eigen::Map<const CVec>(C.data(), n * n);
                       CMat K = Eigen::kroneckerProduct(B.transpose(), A);
                       CVec lhs = K * vecX;
                       check_true((lhs - vecC).norm() <= 1e-9 * (1.0 + vecC.norm()),
                                  "vec(AXB) identity");
                       CMat I = CMat::Identity(n, n);
                       CMat K2 = Eigen::kroneckerProduct(B.transpose(), I);
                       CMat XB = X * B;
                       CVec vecXB = Eigen::Map<const CVec>(XB.data(), n * n);
                       check_true((K2 * vecX - vecXB).norm() <= 1e-9 * (1.0 + vecXB.norm()),
                                  "vec(XB) identity");
                       return {"n=" + std::to_string(n), "Eigen vectorization+vec identity"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"operation", "vec"}, {"matrix_a", laext_cmat_csv(A)},
                                {"matrix_b", laext_cmat_csv(X)}, {"matrix_c", laext_cmat_csv(B)}};
                harness::ProblemSpec req = harness::topic_problem("linalg.tensor_ops", fields);
                CMat Cv = A * X * B;
                CVec vc = Eigen::Map<const CVec>(Cv.data(), n * n);
                cjson exp = {{"vec(A X B)", laext_pairvec_json(vc)}};
                return harness::make_problem_contract("TensorAlgebra.HadamardKronecker", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else {
            CMat A = ml::random_complex_mat(rng, 2, 2, -2, 2);
            CMat B = ml::random_complex_mat(rng, 2, 2, -2, 2);
            ad.add("TensorAlgebra.HadamardKronecker", "advanced",
                   "Kronecker eigenvalues are pairwise products of factor eigenvalues",
                   "2x2 complex factors", "spectrum(A tensor B) = {lambda_i mu_j}",
                   "Eigen ComplexEigenSolver + kroneckerProduct",
                   [=]() -> Outcome {
                       Eigen::ComplexEigenSolver<CMat> ea(A), eb(B);
                       check_true(ea.info() == Eigen::Success && eb.info() == Eigen::Success,
                                  "factor eigen solver failed");
                       CMat K = Eigen::kroneckerProduct(A, B);
                       Eigen::ComplexEigenSolver<CMat> ek(K);
                       check_true(ek.info() == Eigen::Success, "Kronecker eigen solver failed");
                       CVec va = ea.eigenvalues(), vb = eb.eigenvalues(), vk = ek.eigenvalues();
                       std::vector<Cplx> expected;
                       for (int a = 0; a < 2; ++a)
                           for (int b = 0; b < 2; ++b) expected.push_back(va(a) * vb(b));
                       std::vector<bool> used(4, false);
                       for (int k = 0; k < 4; ++k) {
                           int best = -1;
                           double bestd = 1e100;
                           for (int j = 0; j < 4; ++j) {
                               if (used[j]) continue;
                               double dd = std::abs(vk(k) - expected[j]);
                               if (dd < bestd) { bestd = dd; best = j; }
                           }
                           check_true(best >= 0 && bestd < 1e-5 * (1.0 + std::abs(vk(k))),
                                      "Kronecker eigenvalue mismatch");
                           used[best] = true;
                       }
                       return {"spectrum=4 products", "Eigen Kronecker eigen check"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"operation", "kronecker"}, {"matrix_a", laext_cmat_csv(A)},
                                {"matrix_b", laext_cmat_csv(B)}};
                harness::ProblemSpec req = harness::topic_problem("linalg.tensor_ops", fields);
                CMat K = Eigen::kroneckerProduct(A, B);
                cjson exp = {{"K", harness::cplx_mat_json(K)}};
                return harness::make_problem_contract("TensorAlgebra.HadamardKronecker", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        }
    });
}


// ---------------------------------------------------------------------------
// Jordan blocks and defective matrices (15)
// ---------------------------------------------------------------------------
void register_ext_jordan_defective() {
    Adder ad(0);
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-ext-jordan-" + std::to_string(i));
        int kind = i % 3;
        int n = 3 + (i % 2);
        Cplx lam(std::round(rng.uniform_real(-1.0, 1.0) * 4) / 4.0,
                 std::round(rng.uniform_real(-1.0, 1.0) * 4) / 4.0);
        if (std::abs(lam) < 0.2) lam = Cplx(-0.5, 0.4);
        if (kind == 0) {
            CMat I = CMat::Identity(n, n);
            CMat J = lam * I;
            for (int r = 0; r + 1 < n; ++r) J(r, r + 1) = Cplx(1, 0);
            CMat N = J - lam * I;
            ad.add("MatrixAnalysis.JordanDefective", "advanced",
                   "Jordan block nilpotency and exponential formula",
                   "n=" + std::to_string(n) + ", lambda=(" + fmt(lam.real()) + "," + fmt(lam.imag()) + ")",
                   "(J-lambda I)^n=0, exp(J)=exp(lambda) sum N^k/k!",
                   "Eigen MatrixFunctions exp + nilpotent powers",
                   [=]() -> Outcome {
                       CMat Nk = I;
                       for (int k = 1; k < n; ++k) Nk *= N;
                       check_true(Nk.norm() > 1e-6, "N^(n-1) must be nonzero");
                       Nk *= N;
                       check_true(Nk.norm() < 1e-9, "N^n must vanish");
                       Eigen::FullPivLU<CMat> lu(N);
                       check_true(lu.rank() == n - 1, "Jordan nilpotent rank mismatch");
                       CMat Eformula = I;
                       CMat powN = I;
                       double fact = 1.0;
                       for (int k = 1; k < n; ++k) {
                           powN = powN * N;
                           fact *= k;
                           Eformula += powN / fact;
                       }
                       Eformula *= std::exp(lam);
                       check_cmat_close(J.exp(), Eformula, 1e-7 * (1.0 + Eformula.norm()),
                                        "Jordan exponential formula");
                       return {"n=" + std::to_string(n), "Eigen Jordan exp"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::topic_problem("linalg.jordan", {{"matrix", laext_cmat_csv(J)}});
                CMat expected = lam * CMat::Identity(n, n);
                for (int rr = 0; rr + 1 < n; ++rr) expected(rr, rr + 1) = Cplx(1.0, 0.0);
                cjson exp = {{"J", harness::cplx_mat_json(expected)}};
                return harness::make_problem_contract("MatrixAnalysis.JordanDefective", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else if (kind == 1) {
            CMat I = CMat::Identity(n, n);
            CMat J = lam * I;
            for (int r = 0; r + 1 < n; ++r) J(r, r + 1) = Cplx(1, 0);
            CMat P = rand_complex_invertible(rng, n);
            CMat A = P * J * P.inverse();
            ad.add("MatrixAnalysis.JordanDefective", "advanced",
                   "Defective matrix similar to a Jordan block with minimal polynomial degree n",
                   "n=" + std::to_string(n), "rank(A-lambda I)=n-1, (A-lambda I)^n=0",
                   "Eigen similarity, rank and matrix exponential",
                   [=]() -> Outcome {
                       CMat B = A - lam * CMat::Identity(n, n);
                       Eigen::FullPivLU<CMat> lu(B);
                       check_true(lu.rank() == n - 1, "defective rank mismatch");
                       CMat Bk = B;
                       for (int k = 1; k < n - 1; ++k) Bk *= B;
                       check_true(Bk.norm() > 1e-6, "(A-lambda I)^(n-1) nonzero");
                       Bk *= B;
                       check_true(Bk.norm() < 1e-6 * (1.0 + A.norm() * A.norm()),
                                  "(A-lambda I)^n not zero");
                       CMat expA = A.exp();
                       CMat expJ = J.exp();
                       CMat expected = P * expJ * P.inverse();
                       check_cmat_close(expA, expected, 1e-6 * (1.0 + expected.norm()),
                                        "defective exp similarity");
                       return {"n=" + std::to_string(n), "Eigen defective spectrum"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::topic_problem("linalg.jordan", {{"matrix", laext_cmat_csv(A)}});
                CMat expected = lam * CMat::Identity(n, n);
                for (int rr = 0; rr + 1 < n; ++rr) expected(rr, rr + 1) = Cplx(1.0, 0.0);
                cjson exp = {{"J", harness::cplx_mat_json(expected)}};
                return harness::make_problem_contract("MatrixAnalysis.JordanDefective", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else {
            std::vector<Cplx> p = {Cplx(1, 0)};
            for (int k = 0; k < n; ++k)
                p = ml::poly_mul_complex(p, {-lam, Cplx(1, 0)});
            CMat C = CMat::Zero(n, n);
            for (int r = 1; r < n; ++r) C(r, r - 1) = Cplx(1, 0);
            for (int r = 0; r < n; ++r) C(r, n - 1) = -p[r];
            ad.add("MatrixAnalysis.JordanDefective", "advanced",
                   "Companion matrix of (x-lambda)^n satisfies p(C)=0 with repeated eigenvalue",
                   "n=" + std::to_string(n) + ", repeated lambda", "p(C)=0, spectrum all lambda",
                   "Companion construction + Eigen exp/determinant",
                   [=]() -> Outcome {
                       CMat I = CMat::Identity(n, n);
                       CMat val = p[n] * I;
                       for (int k = n - 1; k >= 0; --k)
                           val = val * C + p[k] * I;
                       check_true(val.norm() <= 1e-6 * (1.0 + C.norm() * C.norm()),
                                  "Cayley-Hamilton polynomial residual");
                       CMat Cl = C - lam * I;
                       CMat Bk = I;
                       for (int k = 1; k < n; ++k) Bk *= Cl;
                       check_true(Bk.norm() > 1e-6, "(C-lambda I)^(n-1) nonzero");
                       Bk *= Cl;
                       check_true(Bk.norm() < 1e-6 * (1.0 + C.norm() * C.norm()),
                                  "(C-lambda I)^n not zero");
                       Cplx trace = C.trace();
                       check_true(std::abs(trace - Cplx(double(n), 0) * lam) <
                                      1e-7 * (1.0 + std::abs(trace)),
                                  "companion trace mismatch");
                       return {"n=" + std::to_string(n), "companion repeated root"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::topic_problem("linalg.jordan", {{"matrix", laext_cmat_csv(C)}});
                CMat expected = lam * CMat::Identity(n, n);
                for (int rr = 0; rr + 1 < n; ++rr) expected(rr, rr + 1) = Cplx(1.0, 0.0);
                cjson exp = {{"J", harness::cplx_mat_json(expected)}};
                return harness::make_problem_contract("MatrixAnalysis.JordanDefective", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        }
    });
}

} // namespace

void mb_linear_algebra_ext_part2() {
    register_ext_matrix_functions();
    register_ext_matrix_equations();
    register_ext_sparse_iterative();
    register_ext_tensor_algebra();
    register_ext_jordan_defective();
}

