// SPDX-License-Identifier: GPL-3.0-or-later
#include "la_common.hpp"

using namespace la;

namespace {

std::string cplx_mat_csv(const CMat& M) {
    std::ostringstream os;
    for (int i = 0; i < M.rows(); ++i) {
        if (i) os << "; ";
        for (int j = 0; j < M.cols(); ++j) {
            if (j) os << ", ";
            os << harness::cplx_csv(M(i, j));
        }
    }
    return os.str();
}

Mat rref_double(Mat A) {
    const int m = A.rows(), n = A.cols();
    int row = 0;
    for (int col = 0; col < n && row < m; ++col) {
        int piv = -1;
        for (int r = row; r < m; ++r)
            if (std::fabs(A(r, col)) > 1e-12) { piv = r; break; }
        if (piv < 0) continue;
        if (piv != row) {
            Mat tmp = A.row(row);
            A.row(row) = A.row(piv);
            A.row(piv) = tmp;
        }
        double p = A(row, col);
        A.row(row) /= p;
        for (int r = 0; r < m; ++r) {
            if (r == row) continue;
            double f = A(r, col);
            if (std::fabs(f) > 1e-12) A.row(r) -= f * A.row(row);
        }
        ++row;
    }
    for (int r = 0; r < m; ++r)
        for (int c = 0; c < n; ++c)
            if (std::fabs(A(r, c)) < 1e-12) A(r, c) = 0.0;
    return A;
}

Mat lu_expected_pa(const Mat& A) {
    const int n = A.rows();
    Mat U = A, P = Mat::Identity(n, n);
    for (int k = 0; k < n; ++k) {
        int best = -1;
        for (int r = k; r < n; ++r)
            if (std::fabs(U(r, k)) > 1e-12) { best = r; break; }
        if (best < 0) continue;
        if (best != k) {
            Mat tmpU = U.row(k);
            U.row(k) = U.row(best);
            U.row(best) = tmpU;
            Mat tmpP = P.row(k);
            P.row(k) = P.row(best);
            P.row(best) = tmpP;
        }
        double piv = U(k, k);
        for (int r = k + 1; r < n; ++r) {
            double f = U(r, k) / piv;
            if (std::fabs(f) > 1e-15) U.row(r) -= f * U.row(k);
        }
    }
    return P * A;
}

// D1: Vector spaces and matrix algebra (150 tests)
void register_D1() {
    Adder ad(0);

    // D1.1 Matrix multiplication identities: 20
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d1-1-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat A = ml::random_int_mat(rng, n, n);
        Mat B = ml::random_int_mat(rng, n, n);
        Mat C = ml::random_int_mat(rng, n, n);
        ad.add("D1.1_matrix_multiplication", "easy",
               "Verify associativity, distributivity and transpose of matrix products",
               "n=" + std::to_string(n) + " random integer matrices",
               "identities hold to 1e-10",
               "Eigen matrix products and transpose",
               [=]() -> Outcome {
                   check_mat_close((A * B) * C, A * (B * C), 1e-8, "associativity");
                   check_mat_close(A * (B + C), A * B + A * C, 1e-8, "left distributive");
                   check_mat_close((A + B) * C, A * C + B * C, 1e-8, "right distributive");
                   check_mat_close((A * B).transpose(), B.transpose() * A.transpose(), 1e-8, "transpose product");
                   check_mat_close(A * Mat::Identity(n, n), A, 1e-10, "identity");
                   return {"n=" + std::to_string(n), "Eigen product identities"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = {{"matrix_a", harness::mat_csv(A)},
                                            {"matrix_b", harness::mat_csv(B)}};
                   return harness::make_problem_contract("D1.1_matrix_multiplication", harness::topic_problem("linalg.matrix_multiply", fields), harness::mat_json(A * B).dump(), "matrix_tol", 1e-8, 1e-8);
               });
    });

    // D1.2 Determinant properties: 20
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d1-2-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat A = rand_invertible(rng, n);
        Mat B = rand_invertible(rng, n);
        double k = 1.0 + 0.5 * (i % 4);
        Mat U = Mat::Zero(n, n), L = Mat::Zero(n, n);
        for (int r = 0; r < n; ++r)
            for (int cc = 0; cc < n; ++cc) {
                if (r <= cc) U(r, cc) = rng.uniform_int(1, 4);
                else L(r, cc) = rng.uniform_int(1, 3);
            }
        ad.add("D1.2_determinant_properties", "easy",
               "Verify multiplicative, transpose and scaling properties of determinants",
               "n=" + std::to_string(n) + ", k=" + fmt(k),
               "det(AB)=det(A)det(B), det(kA)=k^n det(A)",
               "Eigen determinant + product identities",
               [=]() -> Outcome {
                   check_rel(A.determinant() * B.determinant(), (A * B).determinant(), 1e-9, 1e-9,
                             "det multiplicative");
                   check_rel(A.determinant(), A.transpose().determinant(), 1e-9, 1e-9, "det transpose");
                   check_rel(std::pow(k, n) * A.determinant(), (k * A).determinant(), 1e-9, 1e-9,
                             "det scaling");
                   check_rel(1.0 / A.determinant(), A.inverse().determinant(), 1e-7, 1e-9,
                             "det inverse");
                   check_rel((L + Mat::Identity(n, n)).determinant() * U.determinant(),
                             ((L + Mat::Identity(n, n)) * U).determinant(), 1e-9, 1e-9,
                             "det triangular product");
                   return {"det=" + fmt(A.determinant()), "Eigen determinant"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson expected = {{"det(A)", A.determinant()}};
                   return harness::make_problem_contract("D1.2_determinant_properties", harness::topic_problem("linalg.det", {{"matrix", harness::mat_csv(A)}}), expected.dump(), "named_values", 1e-9, 1e-9);
               });
    });

    // D1.3 Inverse identities: 20
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d1-3-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat A = rand_invertible(rng, n);
        Mat B = rand_invertible(rng, n);
        ad.add("D1.3_inverse_identities", "easy",
               "Verify inverse of product, transpose and double inverse",
               "n=" + std::to_string(n), "A A^{-1}=I and related identities",
               "Eigen inverse + max-error checks",
               [=]() -> Outcome {
                   check_mat_close(A * A.inverse(), Mat::Identity(n, n), 1e-8, "A A^{-1}");
                   check_mat_close(A.inverse() * A, Mat::Identity(n, n), 1e-8, "A^{-1} A");
                   check_mat_close((A * B).inverse(), B.inverse() * A.inverse(), 1e-7, "(AB)^{-1}");
                   check_mat_close(A.inverse().transpose(), A.transpose().inverse(), 1e-7, "transpose inverse");
                   check_mat_close(A.inverse().inverse(), A, 1e-7, "double inverse");
                   return {"n=" + std::to_string(n), "Eigen inverse identities"};
               },
               [=]() -> harness::ProblemContract {
                   return harness::make_problem_contract("D1.3_inverse_identities", harness::topic_problem("linalg.inverse", {{"matrix", harness::mat_csv(A)}}), harness::mat_json(A.inverse()).dump(), "matrix_tol", 1e-7, 1e-7);
               });
    });

    // D1.4 Rank and nullity: 20
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d1-4-" + std::to_string(i));
        int m = 2 + (i % 3), n = 2 + ((i + 1) % 4);
        Mat A = ml::random_int_mat(rng, m, n);
        int r = A.fullPivLu().rank();
        ad.add("D1.4_rank_nullity", "intermediate",
               "Check rank/nullity theorem and transpose rank invariance",
               "A is " + std::to_string(m) + "x" + std::to_string(n),
               "rank(A)+nullity(A)=n and rank(A)=rank(A^T)",
               "Eigen FullPivLU rank + FullPivLU kernel dimension",
               [=]() -> Outcome {
                   check_true(r == A.transpose().fullPivLu().rank(), "rank transpose");
                   Eigen::FullPivLU<Mat> lu(A);
                   int nullity = lu.dimensionOfKernel();
                   check_true(r + nullity == n, "rank-nullity theorem");
                   check_true(r <= std::min(m, n), "rank bound");
                   // Rank of scaled and transposed copies unchanged.
                   check_true((2.0 * A).fullPivLu().rank() == r, "rank scaling invariant");
                   Mat K = lu.kernel();
                   for (int k = 0; k < nullity; ++k) {
                       check_mat_close(A * K.col(k), Mat::Zero(m, 1), 1e-8, "kernel vector");
                   }
                   return {"rank=" + std::to_string(r) + ", nullity=" + std::to_string(nullity),
                           "Eigen FullPivLU"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson expected = {{"rank(A)", r}, {"nullity(A)", n - r}};
                   return harness::make_problem_contract("D1.4_rank_nullity", harness::topic_problem("linalg.rank", {{"matrix", harness::mat_csv(A)}}), expected.dump(), "named_values", 1e-9, 1e-9);
               });
    });

    // D1.5 Trace identities: 15
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d1-5-" + std::to_string(i));
        int n = 2 + (i % 4);
        Mat A = ml::random_int_mat(rng, n, n);
        Mat B = ml::random_int_mat(rng, n, n);
        double k = 1.0 + 0.5 * (i % 3);
        Mat S = rand_invertible(rng, n, -2, 2);
        ad.add("D1.5_trace_identities", "easy",
               "Verify linearity and cyclic property of matrix trace",
               "n=" + std::to_string(n), "tr(A+B)=trA+trB, tr(AB)=tr(BA), tr(kA)=k trA",
               "Eigen trace + product trace comparison",
               [=]() -> Outcome {
                   check_rel(A.trace() + B.trace(), (A + B).trace(), 1e-10, 1e-10, "trace additive");
                   check_rel(k * A.trace(), (k * A).trace(), 1e-10, 1e-10, "trace scaling");
                   check_rel((A * B).trace(), (B * A).trace(), 1e-9, 1e-9, "trace cyclic");
                   check_rel(A.transpose().trace(), A.trace(), 1e-10, 1e-10, "trace transpose");
                   // Similarity invariance with an invertible S.
                   Mat Sinv = S.inverse();
                   check_rel((S * A * Sinv).trace(), A.trace(), 1e-7, 1e-7, "trace similarity");
                   return {"tr=" + fmt(A.trace()), "Eigen trace"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson expected = {{"tr(A)", A.trace()}};
                   return harness::make_problem_contract("D1.5_trace_identities", harness::topic_problem("linalg.trace", {{"matrix", harness::mat_csv(A)}}), expected.dump(), "named_values", 1e-10, 1e-10);
               });
    });

    // D1.6 Matrix powers and Cayley-Hamilton: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d1-6-" + std::to_string(i));
        int n = (i % 2 == 0) ? 2 : 3;
        Mat A = rand_invertible(rng, n);
        int m = 2 + (i % 4), q = 1 + (i % 3);
        ad.add("D1.6_matrix_powers_cayley_hamilton", "intermediate",
               "Verify power laws and Cayley-Hamilton theorem",
               "n=" + std::to_string(n) + ", A integer matrix",
               "A^m A^q=A^{m+q}; characteristic polynomial vanishes at A",
               "Eigen pow + matrix polynomial evaluation",
               [=]() -> Outcome {
                   Mat Ap = Mat::Identity(n, n);
                   for (int k = 0; k < m; ++k) Ap = Ap * A;
                   Mat Aq = Mat::Identity(n, n);
                   for (int k = 0; k < q; ++k) Aq = Aq * A;
                   Mat Amq = Mat::Identity(n, n);
                   for (int k = 0; k < m + q; ++k) Amq = Amq * A;
                   check_mat_close(Ap * Aq, Amq, 1e-8, "power law");
                   if (n == 2) {
                       double tr = A.trace(), det = A.determinant();
                       Mat P = A * A - tr * A + det * Mat::Identity(2, 2);
                       check_mat_close(P, Mat::Zero(2, 2), 1e-7, "Cayley-Hamilton 2x2");
                   } else {
                       double tr = A.trace();
                       double tr2 = (A * A).trace();
                       double det = A.determinant();
                       double c1 = -tr;
                       double c2 = 0.5 * (tr * tr - tr2);
                       double c3 = -det;
                       Mat A2 = A * A;
                       Mat A3 = A2 * A;
                       Mat P = A3 + c1 * A2 + c2 * A + c3 * Mat::Identity(3, 3);
                       check_mat_close(P, Mat::Zero(3, 3), 1e-6, "Cayley-Hamilton 3x3");
                   }
                   Mat Ai = A.inverse();
                   Mat Aim = Mat::Identity(n, n);
                   for (int k = 0; k < m; ++k) Aim = Aim * Ai;
                   check_mat_close(Aim * Ap, Mat::Identity(n, n), 1e-7, "inverse power");
                   return {"n=" + std::to_string(n), "Eigen powers + CH"};
               },
               [=]() -> harness::ProblemContract {
                   Mat Ap = Mat::Identity(n, n);
                   for (int k = 0; k < m; ++k) Ap = Ap * A;
                   harness::cjson fields = {{"matrix", harness::mat_csv(A)},
                                            {"power", std::to_string(m)}};
                   return harness::make_problem_contract("D1.6_matrix_powers_cayley_hamilton", harness::topic_problem("linalg.power", fields), harness::mat_json(Ap).dump(), "matrix_tol", 1e-8, 1e-8);
               });
    });

    // D1.7 Block matrices and Schur complement: 15
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d1-7-" + std::to_string(i));
        int n = 2;
        Mat A11 = rand_invertible(rng, n);
        Mat A12 = ml::random_int_mat(rng, n, n);
        Mat A21 = ml::random_int_mat(rng, n, n);
        Mat A22 = ml::random_int_mat(rng, n, n);
        ad.add("D1.7_block_schur_complement", "advanced",
               "Verify determinant identity for 2x2 block matrix via Schur complement",
               "block sizes 2+2, A11 invertible",
               "det(M)=det(A11) det(A22 - A21 A11^{-1} A12)",
               "Eigen det + inverse Schur complement",
               [=]() -> Outcome {
                   Mat M(4, 4);
                   M << A11, A12, A21, A22;
                   Mat S = A22 - A21 * A11.inverse() * A12;
                   check_rel(M.determinant(), A11.determinant() * S.determinant(), 1e-7, 1e-7,
                             "Schur determinant");
                   // Block LU factorization residual.
                   Mat L = Mat::Zero(4, 4), U = Mat::Zero(4, 4);
                   L.topLeftCorner(2, 2) = Mat::Identity(2, 2);
                   L.bottomRightCorner(2, 2) = Mat::Identity(2, 2);
                   L.bottomLeftCorner(2, 2) = A21 * A11.inverse();
                   U.topLeftCorner(2, 2) = A11;
                   U.topRightCorner(2, 2) = A12;
                   U.bottomRightCorner(2, 2) = S;
                   check_mat_close(L * U, M, 1e-7, "block factorization");
                   return {"det=" + fmt(M.determinant()), "Eigen block identities"};
               },
               [=]() -> harness::ProblemContract {
                   Mat M(4, 4);
                   M << A11, A12, A21, A22;
                   Mat S = A22 - A21 * A11.inverse() * A12;
                   harness::cjson fields = {{"matrix", harness::mat_csv(M)},
                                            {"operation", "block_complement"},
                                            {"split", "2"}};
                   return harness::make_problem_contract("D1.7_block_schur_complement", harness::topic_problem("linalg.schur_polar", fields), harness::mat_json(S).dump(), "matrix_tol", 1e-6, 1e-6);
               });
    });

    // D1.8 Complex matrices and adjoints: 20
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d1-8-" + std::to_string(i));
        int n = 2 + (i % 2);
        CMat A = ml::random_complex_mat(rng, n, n, -2, 2);
        CMat B = ml::random_complex_mat(rng, n, n, -2, 2);
        ad.add("D1.8_complex_adjoint_identities", "easy",
               "Verify adjoint identities and real dimension on complex matrices",
               "n=" + std::to_string(n), "(AB)^*=B^* A^*, (A^*)^*=A",
               "Eigen adjoint + algebra residual",
               [=]() -> Outcome {
                   check_true(((A * B).adjoint() - B.adjoint() * A.adjoint()).norm() < 1e-9,
                              "adjoint reverses product");
                   check_true((A.adjoint().adjoint() - A).norm() < 1e-12, "double adjoint");
                   check_true(((A + B).adjoint() - A.adjoint() - B.adjoint()).norm() < 1e-9,
                              "adjoint additive");
                   // For Hermitian H = A + A^*, eigenvalues are real.
                   CMat H = A + A.adjoint();
                   Eigen::SelfAdjointEigenSolver<CMat> es(H);
                   check_true(es.info() == Eigen::Success, "Hermitian eigensolver success");
                   CMat H2 = A + A.adjoint();
                   CMat recon = es.eigenvectors() * es.eigenvalues().asDiagonal() *
                                es.eigenvectors().adjoint();
                   check_true((recon - H2).norm() < 1e-6 * (1 + H2.norm()), "Hermitian reconstruction");
                   check_true((es.eigenvectors().adjoint() * es.eigenvectors() - CMat::Identity(n, n)).norm() < 1e-9,
                              "Hermitian orthonormal eigenvectors");
                   return {"n=" + std::to_string(n), "Eigen complex adjoint"};
               },
               [=]() -> harness::ProblemContract {
                   return harness::make_problem_contract("D1.8_complex_adjoint_identities", harness::topic_problem("linalg.complex_hermitian", {{"matrix", cplx_mat_csv(A)}}), harness::cplx_mat_json(A.adjoint()).dump(), "complex_matrix_tol", 1e-5, 1e-5);
               });
    });
}

// D2: Linear systems (150 tests)
void register_D2() {
    Adder ad(150);

    // D2.1 Square linear systems: 30
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d2-1-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat A = rand_invertible(rng, n);
        Vec b = ml::random_vec(rng, n);
        ad.add("D2.1_square_linear_system", "easy",
               "Solve nonsingular square system A x = b and verify residual",
               "n=" + std::to_string(n) + " invertible integer A",
               "unique solution; ||A x - b|| small",
               "Eigen FullPivLU solve + residual + inverse cross-check",
               [=]() -> Outcome {
                   Vec x = A.fullPivLu().solve(b);
                   check_true((A * x - b).norm() < 1e-8 * (1 + b.norm()), "LU residual");
                   Vec x2 = A.partialPivLu().solve(b);
                   check_true((x - x2).norm() < 1e-8 * (1 + x.norm()), "pivot LU cross-check");
                   Vec x3 = A.inverse() * b;
                   check_true((x - x3).norm() < 1e-7 * (1 + x.norm()), "inverse cross-check");
                   return {"||r||=" + fmt((A * x - b).norm()), "Eigen LU solve"};
               },
               [=]() -> harness::ProblemContract {
                   Vec x = A.fullPivLu().solve(b);
                   harness::cjson fields = {{"matrix", harness::mat_csv(A)},
                                            {"rhs", harness::vec_semicolon(b)}};
                   return harness::make_problem_contract("D2.1_square_linear_system", harness::topic_problem("linalg.solve", fields), harness::vec_json(x).dump(), "vector_tol", 1e-7, 1e-7);
               });
    });

    // D2.2 Overdetermined least squares: 25
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d2-2-" + std::to_string(i));
        int n = 2 + (i % 3);
        int m = n + 2 + (i % 3);
        Mat A = rand_full_rank(rng, m, n);
        Vec b = ml::random_vec(rng, m);
        ad.add("D2.2_least_squares", "intermediate",
               "Solve overdetermined least squares by QR and normal equations",
               "A " + std::to_string(m) + "x" + std::to_string(n) + ", full column rank",
               "normal equations A^T r=0 and QR matches normal equations",
               "Eigen ColPivHouseholderQR minimum norm + normal residual orthogonality",
               [=]() -> Outcome {
                   Vec x = A.colPivHouseholderQr().solve(b);
                   Vec r = A * x - b;
                   check_true((A.transpose() * r).norm() < 1e-7 * (1 + A.norm() * b.norm()),
                              "normal equations residual");
                   Vec x_ne = (A.transpose() * A).ldlt().solve(A.transpose() * b);
                   check_true((x - x_ne).norm() < 1e-7 * (1 + x.norm()), "QR vs normal equations");
                   double res_qr = r.norm();
                   Vec x_full = A.completeOrthogonalDecomposition().solve(b);
                   check_true((x - x_full).norm() < 1e-6 * (1 + x.norm()), "COD cross-check");
                   return {"||r||=" + fmt(res_qr), "Eigen QR + normal equations"};
               },
               [=]() -> harness::ProblemContract {
                   Vec x = A.colPivHouseholderQr().solve(b);
                   harness::cjson fields = {{"matrix", harness::mat_csv(A)},
                                            {"rhs", harness::vec_semicolon(b)}};
                   return harness::make_problem_contract("D2.2_least_squares", harness::topic_problem("linalg.least_squares", fields), harness::vec_json(x).dump(), "vector_tol", 1e-6, 1e-6);
               });
    });

    // D2.3 Underdetermined minimum norm: 20
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d2-3-" + std::to_string(i));
        int m = 2 + (i % 2);
        int n = m + 2 + (i % 2);
        Mat A = rand_full_rank(rng, m, n);
        Vec b = ml::random_vec(rng, m);
        ad.add("D2.3_underdetermined_min_norm", "intermediate",
               "Solve underdetermined consistent system and verify minimum norm property",
               "A " + std::to_string(m) + "x" + std::to_string(n),
               "A x=b and x lies in row space (orthogonal to kernel)",
               "Eigen JacobiSVD solve + kernel orthogonality",
               [=]() -> Outcome {
                   Eigen::JacobiSVD<Mat> svd(A, Eigen::ComputeThinU | Eigen::ComputeThinV);
                   Vec x = svd.solve(b);
                   check_true((A * x - b).norm() < 1e-8 * (1 + b.norm()), "system residual");
                   // Any kernel perturbation must increase norm.
                   Vec z = Vec::Zero(n);
                   z(0) = 1.0;
                   // Project z onto kernel via SVD null space basis.
                   Eigen::FullPivLU<Mat> lu(A);
                   Mat K = lu.kernel();
                   if (K.cols() > 0) {
                       Vec kv = K.col(0).normalized();
                       check_true(kv.dot(x) < 1e-7 * (1 + x.norm()), "x orthogonal to kernel");
                       check_true((x + 0.5 * kv).norm() > x.norm() + 1e-9, "minimum norm");
                   } else {
                       // m >= n not expected; fallback check.
                       check_true((A * x - b).norm() < 1e-8 * (1 + b.norm()), "fallback residual");
                   }
                   return {"||x||=" + fmt(x.norm()), "Eigen JacobiSVD"};
               },
               [=]() -> harness::ProblemContract {
                   Mat At = A.transpose();
                   Mat Ap = At * (A * At).inverse();
                   return harness::make_problem_contract("D2.3_underdetermined_min_norm", harness::topic_problem("linalg.svd", {{"matrix", harness::mat_csv(A)}}), harness::mat_json(Ap).dump(), "matrix_tol", 1e-6, 1e-5);
               });
    });

    // D2.4 Singular and consistent/inconsistent systems: 20
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d2-4-" + std::to_string(i));
        int n = 3 + (i % 2);
        Mat A = ml::random_int_mat(rng, n, n, -3, 3);
        // Force singularity by making last row a combination of first two.
        A.row(n - 1) = A.row(0) + 2.0 * A.row(1);
        bool consistent = (i % 2 == 0);
        Vec b = ml::random_vec(rng, n);
        if (consistent) b(n - 1) = b(0) + 2.0 * b(1);
        else b(n - 1) = b(0) + 2.0 * b(1) + 1.0;
        ad.add("D2.4_singular_system_consistency", "advanced",
               "Detect consistency of singular linear systems via rank test",
               "rank-deficient " + std::to_string(n) + "x" + std::to_string(n) +
                   (consistent ? ", consistent RHS" : ", inconsistent RHS"),
               "consistent iff rank(A)==rank([A|b])",
               "Eigen FullPivLU rank + augmented rank + residual",
               [=]() -> Outcome {
                   Mat aug(n, n + 1);
                   aug << A, b;
                   int rankA = A.fullPivLu().rank();
                   int rankAug = aug.fullPivLu().rank();
                   bool predicted = (rankA == rankAug);
                   check_true(predicted == consistent, "rank consistency prediction");
                   if (consistent) {
                       Vec x = A.colPivHouseholderQr().solve(b);
                       check_true((A * x - b).norm() < 1e-6 * (1 + b.norm()), "consistent residual");
                   }
                   check_true(rankA < n, "matrix is singular as constructed");
                   return {"rankA=" + std::to_string(rankA) + ", rankAug=" + std::to_string(rankAug),
                           "Eigen FullPivLU rank"};
               },
               [=]() -> harness::ProblemContract {
                   Mat aug(n, n + 1);
                   aug << A, b;
                   Mat R = rref_double(aug);
                   return harness::make_problem_contract("D2.4_singular_system_consistency", harness::topic_problem("linalg.rref", {{"matrix", harness::mat_csv(aug)}}), harness::mat_json(R).dump(), "matrix_tol", 1e-7, 1e-7);
               });
    });

    // D2.5 Tridiagonal diagonally dominant systems: 15
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d2-5-" + std::to_string(i));
        int n = 4 + (i % 5);
        Mat A = Mat::Zero(n, n);
        for (int r = 0; r < n; ++r) {
            double off = 0.2 + 0.1 * ((r + i) % 3);
            if (r > 0) A(r, r - 1) = -off;
            if (r + 1 < n) A(r, r + 1) = -off * 0.8;
            A(r, r) = 2.0 + 2.0 * off;
        }
        Vec b = ml::random_vec(rng, n);
        ad.add("D2.5_tridiagonal_systems", "easy",
               "Solve diagonally dominant tridiagonal system and cross-check solvers",
               "n=" + std::to_string(n), "solution residual near zero and matches dense solve",
               "Eigen PartialPivLU + HouseholderQR cross-check",
               [=]() -> Outcome {
                   Vec x = A.partialPivLu().solve(b);
                   Vec x2 = A.householderQr().solve(b);
                   check_true((A * x - b).norm() < 1e-9 * (1 + b.norm()), "tridiagonal residual");
                   check_true((x - x2).norm() < 1e-10 * (1 + x.norm()), "solver agreement");
                   // Strict diagonal dominance check.
                   for (int r = 0; r < n; ++r) {
                       double off = std::fabs(A(r, r)) - (r > 0 ? std::fabs(A(r, r - 1)) : 0) -
                                    (r + 1 < n ? std::fabs(A(r, r + 1)) : 0);
                       check_true(off > 0, "diagonal dominance");
                   }
                   return {"n=" + std::to_string(n), "Eigen tridiagonal solve"};
               },
               [=]() -> harness::ProblemContract {
                   Vec x = A.partialPivLu().solve(b);
                   harness::cjson fields = {{"matrix", harness::mat_csv(A)},
                                            {"rhs", harness::vec_semicolon(b)}};
                   return harness::make_problem_contract("D2.5_tridiagonal_systems", harness::topic_problem("linalg.solve", fields), harness::vec_json(x).dump(), "vector_tol", 1e-6, 1e-6);
               });
    });

    // D2.6 SPD systems and Cholesky: 20
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d2-6-" + std::to_string(i));
        int n = 2 + (i % 4);
        Mat A = rand_spd(rng, n);
        Vec b = ml::random_vec(rng, n);
        ad.add("D2.6_cholesky_spd_systems", "intermediate",
               "Solve SPD system via Cholesky and verify factorization",
               "n=" + std::to_string(n) + " SPD matrix", "L L^T=A and solution residual small",
               "Eigen LLT + LDLT + PartialPivLU cross-checks",
               [=]() -> Outcome {
                   Eigen::LLT<Mat> llt(A);
                   check_true(llt.info() == Eigen::Success, "LLT success");
                   Mat L = llt.matrixL();
                   check_mat_close(L * L.transpose(), A, 1e-8, "L L^T = A");
                   Vec x = llt.solve(b);
                   check_true((A * x - b).norm() < 1e-8 * (1 + b.norm()), "Cholesky residual");
                   Vec x2 = A.ldlt().solve(b);
                   check_true((x - x2).norm() < 1e-8 * (1 + x.norm()), "LDLT cross-check");
                   Vec x3 = A.fullPivLu().solve(b);
                   check_true((x - x3).norm() < 1e-8 * (1 + x.norm()), "LU cross-check");
                   double quad = x.dot(A * x);
                   check_true(quad > 0, "positive quadratic form");
                   return {"quad=" + fmt(quad), "Eigen LLT"};
               },
               [=]() -> harness::ProblemContract {
                   Eigen::LLT<Mat> llt(A);
                   Mat L = llt.matrixL();
                   return harness::make_problem_contract("D2.6_cholesky_spd_systems", harness::topic_problem("linalg.positive_definite", {{"matrix", harness::mat_csv(A)}}), harness::mat_json(L).dump(), "matrix_tol", 1e-6, 1e-6);
               });
    });

    // D2.7 LU factorization and permutations: 20
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d2-7-" + std::to_string(i));
        int n = 2 + (i % 4);
        Mat A = rand_invertible(rng, n);
        ad.add("D2.7_lu_factorization", "intermediate",
               "Check C++ Eigen FullPivLU decomposition residual and determinant",
               "n=" + std::to_string(n) + " integer matrix",
               "permuted factorization reproduces A; det matches product",
               "Eigen FullPivLU permutationP/Q + determinant",
               [=]() -> Outcome {
                   Eigen::FullPivLU<Mat> lu(A);
                   Mat P = lu.permutationP().inverse();
                   Mat Q = lu.permutationQ().inverse();
                   Mat recon = P * lu.matrixLU().triangularView<Eigen::UnitLower>() *
                               lu.matrixLU().triangularView<Eigen::Upper>() * Q;
                   check_mat_close(recon, A, 1e-8, "FullPivLU reconstruction");
                   check_rel(lu.determinant(), A.determinant(), 1e-8, 1e-8, "LU determinant");
                   check_true(lu.isInvertible(), "invertible detected");
                   Mat Qm = Q.transpose();
                   check_mat_close(P * P.transpose(), Mat::Identity(n, n), 1e-12, "P orthogonal");
                   check_mat_close(Qm * Q, Mat::Identity(n, n), 1e-12, "Q orthogonal");
                   return {"det=" + fmt(lu.determinant()), "Eigen FullPivLU"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson expected = {{"op", "lu"},
                                              {"matrix", harness::mat_json(A)}};
                   return harness::make_problem_contract("D2.7_lu_factorization", harness::topic_problem("linalg.lu", {{"matrix", harness::mat_csv(A)}}), expected.dump(), "decomposition_invariant", 1e-7, 1e-7);
               });
    });
}

} // namespace

void register_la_d1d2() {
    register_D1();
    register_D2();
}
