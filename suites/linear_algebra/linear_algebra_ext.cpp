// SPDX-License-Identifier: GPL-3.0-or-later
// linear_algebra_ext suite registration part 1.
#include "linear_algebra_ext_helpers.hpp"

namespace {


// ---------------------------------------------------------------------------
// Complex linear systems (25)
// ---------------------------------------------------------------------------
void register_ext_complex_systems() {
    Adder ad(0);
    harness::lazy_loop("linear_algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("la-ext-csys-" + std::to_string(i));
        int n = 2 + (i % 4);
        CMat A = rand_complex_invertible(rng, n);
        CVec xt = rand_complex_vec(rng, n);
        CVec b = A * xt;
        ad.add("ComplexLinearAlgebra.LinearSystems", i % 3 == 0 ? "intermediate" : "advanced",
               "Solve complex linear system A x = b with Eigen LU and cross-check inverse/determinant",
               "n=" + std::to_string(n) + " complex matrix A and b", "x with ||A x - b|| ~ 0",
               "Eigen PartialPivLU + FullPivLU + inverse/determinant identities",
               [=]() -> Outcome {
                   Eigen::PartialPivLU<CMat> lu(A);
                   CVec x = lu.solve(b);
                   double res = (A * x - b).norm();
                   check_true(res <= 1e-8 * (1.0 + A.norm() * x.norm()),
                              "complex linear residual too large: " + fmt(res));
                   Eigen::FullPivLU<CMat> flu(A);
                   CVec x2 = flu.solve(b);
                   check_true((x - x2).norm() <= 1e-6 * (1.0 + x.norm()),
                              "complex solvers disagree");
                   check_true((x - xt).norm() <= 1e-6 * (1.0 + xt.norm()),
                              "complex solution differs from constructed x");
                   CMat Ai = lu.inverse();
                   check_cmat_close(A * Ai, CMat::Identity(n, n), 1e-8 * (1.0 + A.norm()),
                                    "A A^{-1}=I");
                   check_true(std::abs(lu.determinant() - A.determinant()) <=
                                  1e-8 * (1.0 + std::abs(A.determinant())),
                              "LU determinant mismatch");
                   check_true(std::abs(lu.determinant() * Ai.determinant() - Cplx(1, 0)) <
                                  1e-6 * (1.0 + std::abs(lu.determinant())),
                              "det(A) det(A^{-1})=1");
                   return {"n=" + std::to_string(n) + ", residual=" + fmt(res),
                           "Eigen complex LU"};
               },
        [=]() -> harness::ProblemContract {
            cjson fields = {{"matrix", laext_cmat_csv(A)}, {"rhs", laext_cvec_csv(b)}, {"method", "gauss"}};
            harness::ProblemSpec req = harness::topic_problem("linalg.solve", fields);
            return harness::make_problem_contract("ComplexLinearAlgebra.LinearSystems", req, laext_pairvec_json(xt).dump(), "complex_vector_tol", 1e-6, 1e-6);
        });
    });
}


// ---------------------------------------------------------------------------
// Complex matrix decompositions (35)
// ---------------------------------------------------------------------------
void register_ext_complex_decompositions() {
    Adder ad(0);
    harness::lazy_loop("linear_algebra", 35, [=](int i) mutable {
        Rng rng = rng_for("la-ext-cdecomp-" + std::to_string(i));
        int kind = i % 7;
        int n = 2 + (i % 3);
        if (kind == 0) {
            CMat A = rand_complex_invertible(rng, n);
            ad.add("ComplexLinearAlgebra.Decompositions", "advanced",
                   "Full-pivot LU factorization of a complex matrix",
                   "n=" + std::to_string(n), "P^{-1} L U Q^{-1} = A with unit lower L",
                   "Eigen FullPivLU<CMat>",
                   [=]() -> Outcome {
                       Eigen::FullPivLU<CMat> lu(A);
                       check_true(lu.isInvertible(), "complex LU matrix not invertible");
                       CMat LU = lu.matrixLU();
                       CMat L = CMat::Zero(n, n), U = CMat::Zero(n, n);
                       for (int r = 0; r < n; ++r)
                           for (int c = 0; c < n; ++c) {
                               if (r > c) L(r, c) = LU(r, c);
                               else if (r == c) L(r, c) = Cplx(1, 0);
                               if (r <= c) U(r, c) = LU(r, c);
                           }
                       CMat recon = lu.permutationP().inverse() * L * U * lu.permutationQ().inverse();
                       check_cmat_close(recon, A, 1e-8 * (1.0 + A.norm()), "complex LU reconstruction");
                       check_true(std::abs(lu.determinant() - A.determinant()) <=
                                      1e-7 * (1.0 + std::abs(A.determinant())),
                                  "complex LU determinant");
                       return {"n=" + std::to_string(n), "Eigen FullPivLU<CMat>"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::topic_problem("linalg.lu", {{"matrix", laext_cmat_csv(A)}});
                cjson exp = {{"op", "lu"}, {"matrix", harness::cplx_mat_json(A)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.Decompositions", req, exp.dump(), "decomposition_invariant", 1e-5, 1e-5);
            });
        } else if (kind == 1) {
            CMat A = rand_complex_invertible(rng, n);
            ad.add("ComplexLinearAlgebra.Decompositions", "intermediate",
                   "Householder QR factorization of a complex matrix with unitary Q",
                   "n=" + std::to_string(n), "A=Q R, Q^H Q=I, R upper triangular",
                   "Eigen HouseholderQR<CMat>",
                   [=]() -> Outcome {
                       Eigen::HouseholderQR<CMat> qr(A);
                       CMat Q = qr.householderQ();
                       CMat R = qr.matrixQR().triangularView<Eigen::Upper>();
                       check_cmat_close(Q.adjoint() * Q, CMat::Identity(n, n), 1e-8,
                                        "complex QR Q unitary");
                       check_cmat_close(Q * R, A, 1e-8 * (1.0 + A.norm()), "complex QR reconstruction");
                       for (int r = 1; r < n; ++r)
                           for (int c = 0; c < r; ++c)
                               check_true(std::abs(R(r, c)) < 1e-10, "R not upper triangular");
                       return {"n=" + std::to_string(n), "Eigen HouseholderQR<CMat>"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::topic_problem("linalg.qr", {{"matrix", laext_cmat_csv(A)}});
                cjson exp = {{"op", "qr"}, {"matrix", harness::cplx_mat_json(A)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.Decompositions", req, exp.dump(), "decomposition_invariant", 1e-5, 1e-5);
            });
        } else if (kind == 2) {
            CMat A = rand_complex_invertible(rng, n);
            ad.add("ComplexLinearAlgebra.Decompositions", "advanced",
                   "Complex singular value decomposition with full unitary factors",
                   "n=" + std::to_string(n), "A = U Sigma V^H, U^H U = V^H V = I",
                   "Eigen JacobiSVD<CMat>",
                   [=]() -> Outcome {
                       Eigen::JacobiSVD<CMat> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
                       CMat U = svd.matrixU(), V = svd.matrixV();
                       Eigen::VectorXd s = svd.singularValues();
                       check_cmat_close(U.adjoint() * U, CMat::Identity(n, n), 1e-8,
                                        "complex SVD U unitary");
                       check_cmat_close(V.adjoint() * V, CMat::Identity(n, n), 1e-8,
                                        "complex SVD V unitary");
                       CMat recon = U * s.asDiagonal() * V.adjoint();
                       check_cmat_close(recon, A, 1e-8 * (1.0 + A.norm()), "complex SVD reconstruction");
                       for (int k = 0; k < n; ++k) {
                           check_true(s(k) >= -1e-12, "negative singular value");
                           if (k) check_true(s(k) <= s(k - 1) + 1e-12, "singular values not sorted");
                       }
                       return {"sigma_max=" + fmt(s(0)), "Eigen JacobiSVD<CMat>"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::topic_problem("linalg.svd", {{"matrix", laext_cmat_csv(A)}});
                Eigen::JacobiSVD<CMat> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
                CMat S = CMat::Zero(n, n);
                for (int k = 0; k < n; ++k) S(k, k) = Cplx(svd.singularValues()(k), 0.0);
                cjson exp = {{"S", harness::cplx_mat_json(S)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.Decompositions#complex_svd", req, exp.dump(), "named_values", 1e-7, 1e-7);
            });
        } else if (kind == 3) {
            CMat A = rand_complex_invertible(rng, n);
            ad.add("ComplexLinearAlgebra.Decompositions", "advanced",
                   "Complex eigen-decomposition residual, trace and determinant identities",
                   "n=" + std::to_string(n), "A V = V diag(lambda)",
                   "Eigen ComplexEigenSolver<CMat>",
                   [=]() -> Outcome {
                       Eigen::ComplexEigenSolver<CMat> es(A);
                       check_true(es.info() == Eigen::Success, "ComplexEigenSolver failed");
                       CMat V = es.eigenvectors();
                       CVec ev = es.eigenvalues();
                       check_true((A * V - V * ev.asDiagonal()).norm() <=
                                      1e-6 * (1.0 + A.norm()) * (1.0 + V.norm()),
                                  "complex eigen residual");
                       check_true(std::abs(A.trace() - ev.sum()) <=
                                      1e-7 * (1.0 + std::abs(A.trace())),
                                  "trace != sum eigenvalues");
                       Cplx prod(1, 0);
                       for (int k = 0; k < n; ++k) prod *= ev(k);
                       check_true(std::abs(A.determinant() - prod) <=
                                      1e-6 * (1.0 + std::abs(A.determinant())),
                                  "det != product eigenvalues");
                       return {"n=" + std::to_string(n), "Eigen ComplexEigenSolver<CMat>"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"matrix_a", laext_cmat_csv(A)}, {"matrix_b", laext_rmat_csv(Mat::Identity(n, n))}};
                harness::ProblemSpec req = harness::topic_problem("linalg.generalized_eigen", fields);
                Eigen::ComplexEigenSolver<CMat> es(A);
                cjson exp = {{"op", "generalized_eigen"},
                             {"matrix", harness::cplx_mat_json(A)},
                             {"B", harness::mat_json(Mat::Identity(n, n))}};
                if (es.info() == Eigen::Success)
                    exp["eigenvalues"] = laext_pairvec_json(es.eigenvalues());
                return harness::make_problem_contract("ComplexLinearAlgebra.Decompositions", req, exp.dump(), "decomposition_invariant", 1e-5, 1e-5);
            });
        } else if (kind == 4) {
            CMat A = rand_complex_invertible(rng, n);
            ad.add("ComplexLinearAlgebra.Decompositions", "advanced",
                   "Complex Schur decomposition A = U T U^H with upper triangular T",
                   "n=" + std::to_string(n), "U unitary, T upper triangular",
                   "Eigen ComplexSchur<CMat>",
                   [=]() -> Outcome {
                       Eigen::ComplexSchur<CMat> schur(A);
                       CMat U = schur.matrixU(), T = schur.matrixT();
                       check_cmat_close(U.adjoint() * U, CMat::Identity(n, n), 1e-8,
                                        "complex Schur U unitary");
                       for (int r = 1; r < n; ++r)
                           for (int c = 0; c < r; ++c)
                               check_true(std::abs(T(r, c)) < 1e-9,
                                          "complex Schur T not upper triangular");
                       check_cmat_close(A, U * T * U.adjoint(), 1e-7 * (1.0 + A.norm()),
                                        "complex Schur reconstruction");
                       check_true(std::abs(T.trace() - A.trace()) <= 1e-7 * (1.0 + std::abs(A.trace())),
                                  "Schur trace mismatch");
                       return {"n=" + std::to_string(n), "Eigen ComplexSchur<CMat>"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"operation", "schur"}, {"matrix", laext_cmat_csv(A)}};
                harness::ProblemSpec req = harness::topic_problem("linalg.schur_polar", fields);
                cjson exp = {{"op", "schur"}, {"matrix", harness::cplx_mat_json(A)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.Decompositions", req, exp.dump(), "decomposition_invariant", 1e-5, 1e-5);
            });
        } else if (kind == 5) {
            CMat H = rand_hermitian_pd(rng, n);
            ad.add("ComplexLinearAlgebra.Decompositions", "intermediate",
                   "Complex Hermitian positive definite Cholesky factorization",
                   "n=" + std::to_string(n), "H = L L^H with positive real diagonal",
                   "Eigen LLT<CMat>",
                   [=]() -> Outcome {
                       Eigen::LLT<CMat> llt(H);
                       check_true(llt.info() == Eigen::Success, "complex LLT failed");
                       CMat L = llt.matrixL();
                       check_cmat_close(H, L * L.adjoint(), 1e-8 * (1.0 + H.norm()),
                                        "complex Cholesky reconstruction");
                       for (int r = 0; r < n; ++r) {
                           check_true(std::abs(L(r, r).imag()) < 1e-10, "L diagonal not real");
                           check_true(L(r, r).real() > 0, "L diagonal not positive");
                           for (int c = r + 1; c < n; ++c)
                               check_true(std::abs(L(r, c)) < 1e-12, "L not lower triangular");
                       }
                       return {"n=" + std::to_string(n), "Eigen LLT<CMat>"};
                   },
            [=]() -> harness::ProblemContract {
                harness::ProblemSpec req = harness::calc_problem(laext_cmat_csv(H), "complex_cholesky", true);
                cjson exp = {{"op", "cholesky"}, {"matrix", harness::cplx_mat_json(H)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.Decompositions", req, exp.dump(), "decomposition_invariant", 1e-5, 1e-5, /*require_closed_form=*/false, /*allow_numeric_only=*/true);
            });
        } else {
            int r = 1 + (i / 7) % (n - 1);
            CMat U = rand_unitary(rng, n);
            CMat V = rand_unitary(rng, n);
            CMat B = U.leftCols(r);
            CMat C = V.topRows(r);
            CMat A = B * C;
            ad.add("ComplexLinearAlgebra.Decompositions", "advanced",
                   "Rank-revealing factorization of a rank-deficient complex matrix",
                   "n=" + std::to_string(n) + ", rank=" + std::to_string(r),
                   "rank(A)=r and kernel(A) dimension n-r",
                   "Eigen FullPivLU<CMat> rank and kernel",
                   [=]() -> Outcome {
                       Eigen::FullPivLU<CMat> lu;
                       lu.setThreshold(1e-8);
                       lu.compute(A);
                       check_true(lu.rank() == r, "unexpected complex rank");
                       check_true(lu.dimensionOfKernel() == n - r, "nullity mismatch");
                       CMat K = lu.kernel();
                       check_true(K.cols() == n - r, "kernel basis size mismatch");
                       for (int k = 0; k < K.cols(); ++k)
                           check_true((A * K.col(k)).norm() <=
                                          1e-7 * (1.0 + A.norm()) * (1.0 + K.col(k).norm()),
                                      "kernel residual");
                       return {"n=" + std::to_string(n) + ", rank=" + std::to_string(lu.rank()),
                               "Eigen FullPivLU rank"};
                   },
            [=]() -> harness::ProblemContract {
                cjson fields = {{"matrix", laext_cmat_csv(A)}, {"target_rank", r},
                                {"oversample", 2}, {"power_iterations", 1}};
                harness::ProblemSpec req = harness::topic_problem("linalg.low_rank", fields);
                CMat Sm = CMat::Identity(r, r);
                cjson exp = {{"rank", r}, {"approximation_error", 0.0}, {"S", harness::cplx_mat_json(Sm)}};
                return harness::make_problem_contract("ComplexLinearAlgebra.Decompositions", req, exp.dump(), "named_values", 1e-5, 1e-5);
            });
        }
    });
}


// ---------------------------------------------------------------------------
// Hermitian, unitary and normal matrices (25)
// ---------------------------------------------------------------------------
void register_ext_hermitian_unitary() {
    Adder ad(0);
    harness::lazy_loop("linear_algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("la-ext-herm-" + std::to_string(i));
        int kind = i % 5;
        int n = 2 + (i % 3);
        if (kind == 0) {
            CMat H = rand_hermitian(rng, n);
            ad.add("ComplexLinearAlgebra.HermitianUnitaryNormal", "intermediate",
                   "Spectral theorem for a complex Hermitian matrix",
                   "n=" + std::to_string(n), "real eigenvalues, unitary eigenvectors, H=Q Lambda Q^H",
                   "Eigen SelfAdjointEigenSolver<CMat>",
                   [=]() -> Outcome {
                       Eigen::SelfAdjointEigenSolver<CMat> es(H);
                       check_true(es.info() == Eigen::Success, "Hermitian eigensolver failed");
                       CMat Q = es.eigenvectors();
                       Eigen::VectorXd lam = es.eigenvalues();
                       check_cmat_close(Q.adjoint() * Q, CMat::Identity(n, n), 1e-8,
                                        "Hermitian eigenvectors not unitary");
                       check_cmat_close(Q * lam.asDiagonal() * Q.adjoint(), H,
                                        1e-7 * (1.0 + H.norm()), "Hermitian reconstruction");
                       check_true(std::abs(H.trace() - lam.sum()) <=
                                      1e-7 * (1.0 + std::abs(H.trace())),
                                  "Hermitian trace mismatch");
                       return {"n=" + std::to_string(n), "Eigen SelfAdjointEigenSolver"};
                   },
            [=]() -> harness::ProblemContract {
                CMat M = H;
                harness::ProblemSpec req = harness::topic_problem("linalg.complex_hermitian", {{"matrix", laext_cmat_csv(M)}});
                CMat adj = M.adjoint();
                double nrm = M.norm();
                bool is_herm = (M - M.adjoint()).norm() <= 1e-8 * (1.0 + nrm);
                bool is_unit = (M.adjoint() * M - CMat::Identity(n, n)).norm() <= 1e-8 * (1.0 + nrm * nrm);
                bool is_normal = (M * M.adjoint() - M.adjoint() * M).norm() <= 1e-8 * (1.0 + nrm * nrm);
                cjson exp = {{"A^H", harness::cplx_mat_json(adj)}, {"Hermitian", is_herm},
                             {"unitary", is_unit}, {"normal", is_normal}};
                return harness::make_problem_contract("ComplexLinearAlgebra.HermitianUnitaryNormal", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else if (kind == 1) {
            CMat H = rand_hermitian_pd(rng, n);
            ad.add("ComplexLinearAlgebra.HermitianUnitaryNormal", "intermediate",
                   "Hermitian positive definite spectrum, determinant and log-determinant",
                   "n=" + std::to_string(n), "all eigenvalues positive, det=prod, logdet=sum log",
                   "Eigen SelfAdjointEigenSolver + MatrixFunctions log",
                   [=]() -> Outcome {
                       Eigen::SelfAdjointEigenSolver<CMat> es(H);
                       check_true(es.info() == Eigen::Success, "HPD eigensolver failed");
                       Eigen::VectorXd lam = es.eigenvalues();
                       double prod = 1.0, sumlog = 0.0;
                       for (int k = 0; k < n; ++k) {
                           check_true(lam(k) > 0, "HPD eigenvalue not positive");
                           prod *= lam(k);
                           sumlog += std::log(lam(k));
                       }
                       check_true(std::abs(H.determinant().real() - prod) <=
                                      1e-6 * (1.0 + prod),
                                  "HPD determinant mismatch");
                       Cplx logdet = H.log().trace();
                       check_true(std::abs(logdet.real() - sumlog) <= 1e-5 * (1.0 + std::fabs(sumlog)) &&
                                      std::abs(logdet.imag()) < 1e-6,
                                  "HPD log-determinant mismatch");
                       return {"n=" + std::to_string(n), "Eigen HPD identities"};
                   },
            [=]() -> harness::ProblemContract {
                CMat M = H;
                harness::ProblemSpec req = harness::topic_problem("linalg.complex_hermitian", {{"matrix", laext_cmat_csv(M)}});
                CMat adj = M.adjoint();
                double nrm = M.norm();
                bool is_herm = (M - M.adjoint()).norm() <= 1e-8 * (1.0 + nrm);
                bool is_unit = (M.adjoint() * M - CMat::Identity(n, n)).norm() <= 1e-8 * (1.0 + nrm * nrm);
                bool is_normal = (M * M.adjoint() - M.adjoint() * M).norm() <= 1e-8 * (1.0 + nrm * nrm);
                cjson exp = {{"A^H", harness::cplx_mat_json(adj)}, {"Hermitian", is_herm},
                             {"unitary", is_unit}, {"normal", is_normal}};
                return harness::make_problem_contract("ComplexLinearAlgebra.HermitianUnitaryNormal", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else if (kind == 2) {
            CMat U = rand_unitary(rng, n);
            ad.add("ComplexLinearAlgebra.HermitianUnitaryNormal", "easy",
                   "Unitary matrix group identities and unit-modulus spectrum",
                   "n=" + std::to_string(n), "U^H U=U U^H=I, U^{-1}=U^H, |det U|=1",
                   "Eigen matrix products + ComplexEigenSolver",
                   [=]() -> Outcome {
                       check_cmat_close(U.adjoint() * U, CMat::Identity(n, n), 1e-8, "U^H U=I");
                       check_cmat_close(U * U.adjoint(), CMat::Identity(n, n), 1e-8, "U U^H=I");
                       check_cmat_close(U.inverse(), U.adjoint(), 1e-7, "U^{-1}=U^H");
                       check_true(std::abs(std::abs(U.determinant()) - 1.0) < 1e-7,
                                  "unitary determinant modulus");
                       Eigen::ComplexEigenSolver<CMat> es(U);
                       check_true(es.info() == Eigen::Success, "unitary eigen failed");
                       CVec ev = es.eigenvalues();
                       for (int k = 0; k < n; ++k)
                           check_true(std::abs(std::abs(ev(k)) - 1.0) < 1e-6,
                                      "unitary eigenvalue not unit modulus");
                       return {"n=" + std::to_string(n), "Eigen unitary identities"};
                   },
            [=]() -> harness::ProblemContract {
                CMat M = U;
                harness::ProblemSpec req = harness::topic_problem("linalg.complex_hermitian", {{"matrix", laext_cmat_csv(M)}});
                CMat adj = M.adjoint();
                double nrm = M.norm();
                bool is_herm = (M - M.adjoint()).norm() <= 1e-8 * (1.0 + nrm);
                bool is_unit = (M.adjoint() * M - CMat::Identity(n, n)).norm() <= 1e-8 * (1.0 + nrm * nrm);
                bool is_normal = (M * M.adjoint() - M.adjoint() * M).norm() <= 1e-8 * (1.0 + nrm * nrm);
                cjson exp = {{"A^H", harness::cplx_mat_json(adj)}, {"Hermitian", is_herm},
                             {"unitary", is_unit}, {"normal", is_normal}};
                return harness::make_problem_contract("ComplexLinearAlgebra.HermitianUnitaryNormal", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else if (kind == 3) {
            CMat U = rand_unitary(rng, n);
            CVec d(n);
            for (int k = 0; k < n; ++k)
                d(k) = Cplx(0.5 + 0.4 * k, -1.0 + 0.6 * k);
            CMat N = U * d.asDiagonal() * U.adjoint();
            ad.add("ComplexLinearAlgebra.HermitianUnitaryNormal", "advanced",
                   "Normal matrix N = U D U^H commutes with its adjoint",
                   "n=" + std::to_string(n), "N N^H=N^H N and normal spectral decomposition",
                   "Eigen products + ComplexEigenSolver",
                   [=]() -> Outcome {
                       check_cmat_close(N * N.adjoint(), N.adjoint() * N,
                                        1e-8 * (1.0 + N.norm() * N.norm()),
                                        "normal commutator");
                       Eigen::ComplexEigenSolver<CMat> es(N);
                       check_true(es.info() == Eigen::Success, "normal eigen solver failed");
                       CMat V = es.eigenvectors();
                       CVec ev = es.eigenvalues();
                       check_true((N * V - V * ev.asDiagonal()).norm() <=
                                      1e-6 * (1.0 + N.norm()) * (1.0 + V.norm()),
                                  "normal eigen residual");
                       check_true((N - V * ev.asDiagonal() * V.inverse()).norm() <=
                                      1e-6 * (1.0 + N.norm()) * (1.0 + V.inverse().norm()),
                                  "normal eigen reconstruction");
                       for (int k = 0; k < n; ++k) {
                           double best = 1e9;
                           for (int j = 0; j < n; ++j) best = std::min(best, std::abs(ev(k) - d(j)));
                           check_true(best < 1e-6, "normal eigenvalue mismatch");
                       }
                       return {"n=" + std::to_string(n), "Eigen normal matrix"};
                   },
            [=]() -> harness::ProblemContract {
                CMat M = N;
                harness::ProblemSpec req = harness::topic_problem("linalg.complex_hermitian", {{"matrix", laext_cmat_csv(M)}});
                CMat adj = M.adjoint();
                double nrm = M.norm();
                bool is_herm = (M - M.adjoint()).norm() <= 1e-8 * (1.0 + nrm);
                bool is_unit = (M.adjoint() * M - CMat::Identity(n, n)).norm() <= 1e-8 * (1.0 + nrm * nrm);
                bool is_normal = (M * M.adjoint() - M.adjoint() * M).norm() <= 1e-8 * (1.0 + nrm * nrm);
                cjson exp = {{"A^H", harness::cplx_mat_json(adj)}, {"Hermitian", is_herm},
                             {"unitary", is_unit}, {"normal", is_normal}};
                return harness::make_problem_contract("ComplexLinearAlgebra.HermitianUnitaryNormal", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        } else {
            CMat M = ml::random_complex_mat(rng, n, n, -2, 2);
            CMat K = M - M.adjoint();
            ad.add("ComplexLinearAlgebra.HermitianUnitaryNormal", "advanced",
                   "Skew-Hermitian generator and unitary exponential exp(K)",
                   "n=" + std::to_string(n), "K+K^H=0, iK Hermitian, exp(K) unitary",
                   "Eigen SelfAdjointEigenSolver + MatrixFunctions exp",
                   [=]() -> Outcome {
                       check_cmat_close(K + K.adjoint(), CMat::Zero(n, n), 1e-10,
                                        "K skew-Hermitian");
                       CMat H = Cplx(0, 1) * K;
                       check_cmat_close(H.adjoint(), H, 1e-10, "iK Hermitian");
                       Eigen::SelfAdjointEigenSolver<CMat> es(H);
                       check_true(es.info() == Eigen::Success, "iK eigensolver failed");
                       Eigen::VectorXd lam = es.eigenvalues();
                       (void)lam;
                       CMat U = K.exp();
                       check_cmat_close(U.adjoint() * U, CMat::Identity(n, n), 1e-7,
                                        "exp(K) not unitary");
                       check_true(std::abs(std::abs(U.determinant()) - 1.0) < 1e-6,
                                  "unitary exponential determinant");
                       return {"n=" + std::to_string(n), "Eigen exp(K)"};
                   },
            [=]() -> harness::ProblemContract {
                CMat M = K;
                harness::ProblemSpec req = harness::topic_problem("linalg.complex_hermitian", {{"matrix", laext_cmat_csv(M)}});
                CMat adj = M.adjoint();
                double nrm = M.norm();
                bool is_herm = (M - M.adjoint()).norm() <= 1e-8 * (1.0 + nrm);
                bool is_unit = (M.adjoint() * M - CMat::Identity(n, n)).norm() <= 1e-8 * (1.0 + nrm * nrm);
                bool is_normal = (M * M.adjoint() - M.adjoint() * M).norm() <= 1e-8 * (1.0 + nrm * nrm);
                cjson exp = {{"A^H", harness::cplx_mat_json(adj)}, {"Hermitian", is_herm},
                             {"unitary", is_unit}, {"normal", is_normal}};
                return harness::make_problem_contract("ComplexLinearAlgebra.HermitianUnitaryNormal", req, exp.dump(), "named_values", 1e-4, 1e-5);
            });
        }
    });
}

} // namespace

void mb_linear_algebra_ext_part2();

void register_la_ext() {
    register_ext_complex_systems();
    register_ext_complex_decompositions();
    register_ext_hermitian_unitary();
    mb_linear_algebra_ext_part2();
}
