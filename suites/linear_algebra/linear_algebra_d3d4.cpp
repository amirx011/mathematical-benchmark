// SPDX-License-Identifier: GPL-3.0-or-later
#include "la_common.hpp"

using namespace la;

namespace {

Mat symmetric_from(Rng& rng, int n) {
    Mat M = ml::random_int_mat(rng, n, n, -3, 3);
    return M + M.transpose();
}

Mat random_rect(Rng& rng, int m, int n, int lo = -3, int hi = 3) {
    return ml::random_int_mat(rng, m, n, lo, hi);
}

std::string cplx_mat_csv(const CMat& M) {
    std::ostringstream os;
    os << std::setprecision(15);
    for (int i = 0; i < M.rows(); ++i) {
        if (i) os << "; ";
        for (int j = 0; j < M.cols(); ++j) {
            if (j) os << ", ";
            double re = static_cast<double>(M(i, j).real());
            double im = static_cast<double>(M(i, j).imag());
            if (std::fabs(im) < 1e-15) {
                os << re;
            } else if (im > 0) {
                os << re << "+" << im << "*i";
            } else {
                os << re << im << "*i";
            }
        }
    }
    return os.str();
}

// D3: Eigenvalues and eigenvectors (150 tests)
void register_D3() {
    Adder ad(300);

    // D3.1 Symmetric eigenvalues and orthonormal eigenvectors: 25
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d3-1-" + std::to_string(i));
        int n = 2 + (i % 4);
        Mat A = symmetric_from(rng, n);
        ad.add("D3.1_symmetric_eigen", "easy",
               "Diagonalize symmetric matrix with SelfAdjointEigenSolver",
               "n=" + std::to_string(n) + " random symmetric integer matrix",
               "orthonormal V, sorted eigenvalues, A V = V D, trace/det match",
               "Eigen SelfAdjointEigenSolver reconstruction + invariants",
               [=]() -> Outcome {
                   Eigen::SelfAdjointEigenSolver<Mat> es(A);
                   check_true(es.info() == Eigen::Success, "eigensolver success");
                   const Mat& V = es.eigenvectors();
                   const Vec& ev = es.eigenvalues();
                   check_mat_close(V.transpose() * V, Mat::Identity(n, n), 1e-9, "V orthonormal");
                   check_mat_close(A * V, V * ev.asDiagonal(), 1e-7 * (1 + A.norm()), "A V = V D");
                   for (int k = 1; k < n; ++k) check_true(ev(k) >= ev(k - 1) - 1e-9, "ascending eigenvalues");
                   check_rel(ev.sum(), A.trace(), 1e-8, 1e-8, "trace equals sum eigenvalues");
                   check_rel(ev.prod(), A.determinant(), 1e-6, 1e-6, "det equals product eigenvalues");
                   return {"lambda_min=" + fmt(ev(0)), "Eigen SelfAdjointEigenSolver"};
               },
               [=]() -> harness::ProblemContract {
                   return harness::make_problem_contract("D3.1_symmetric_eigen", harness::topic_problem("linalg.diagonalize", {{"matrix", harness::mat_csv(A)}}), harness::mat_json(A).dump(), "eigen_invariant", 1e-5, 1e-5);
               });
    });

    // D3.2 General real matrices: 25
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d3-2-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat A = ml::random_int_mat(rng, n, n, -2, 2);
        ad.add("D3.2_general_eigen", "intermediate",
               "Compute eigenvalues/eigenvectors of general real matrix",
               "n=" + std::to_string(n) + " random integer matrix",
               "A V = V D complex residual zero; trace/det consistent",
               "Eigen EigenSolver complex residual + invariants",
               [=]() -> Outcome {
                   Eigen::EigenSolver<Mat> es(A);
                   check_true(es.info() == Eigen::Success, "general eigensolver success");
                   CMat V = es.eigenvectors();
                   CVec ev = es.eigenvalues();
                   CMat res = A.cast<Cplx>() * V - V * ev.asDiagonal();
                   check_true(res.norm() < 1e-6 * (1 + A.norm() * V.norm()), "eigen equation residual");
                   Cplx sum(0, 0), prod(1, 0);
                   for (int k = 0; k < n; ++k) { sum += ev(k); prod *= ev(k); }
                   check_true(std::abs(sum - Cplx(A.trace(), 0)) < 1e-7 * (1 + A.norm()), "trace sum");
                   check_true(std::abs(prod - Cplx(A.determinant(), 0)) < 1e-6 * (1 + std::fabs(A.determinant())),
                              "det product");
                   return {"n=" + std::to_string(n), "Eigen EigenSolver"};
               },
               [=]() -> harness::ProblemContract {
                   Eigen::EigenSolver<Mat> es(A);
                   harness::cjson ev = harness::cjson::array();
                   if (es.info() == Eigen::Success) {
                       CVec vals = es.eigenvalues();
                       for (int k = 0; k < vals.size(); ++k) {
                           harness::cjson pair = harness::cjson::array();
                           pair.push_back(vals(k).real());
                           pair.push_back(vals(k).imag());
                           ev.push_back(pair);
                       }
                   }
                   return harness::make_problem_contract("D3.2_general_eigen", harness::topic_problem("linalg.numeric_eigen", {{"matrix", harness::mat_csv(A)}}), ev.dump(), "complex_set", 1e-5, 1e-5);
               });
    });

    // D3.3 Eigenvalue transforms: 25
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d3-3-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat A = rand_invertible(rng, n);
        double c = 0.5 + 0.5 * (i % 4) - (i % 2 ? 0.0 : 1.0);
        ad.add("D3.3_eigenvalue_transforms", "intermediate",
               "Verify eigenvalues of A^2, A^{-1}, A+cI and A^T via trace/det",
               "n=" + std::to_string(n) + ", c=" + fmt(c),
               "spectral trace and determinant transform as predicted",
               "Eigen EigenSolver + trace/det comparisons",
               [=]() -> Outcome {
                   Eigen::EigenSolver<Mat> es(A);
                   CVec ev = es.eigenvalues();
                   Cplx s1(0, 0), s2(0, 0), s3(0, 0);
                   Cplx p1(1, 0), p2(1, 0), p3(1, 0);
                   for (int k = 0; k < n; ++k) {
                       Cplx l = ev(k);
                       s1 += l * l; p1 *= l * l;
                       s2 += Cplx(1, 0) / l; p2 *= Cplx(1, 0) / l;
                       s3 += l + c; p3 *= l + c;
                   }
                   Mat A2 = A * A;
                   Mat Ai = A.inverse();
                   check_true(std::abs(s1 - Cplx(A2.trace(), 0)) < 1e-6 * (1 + A2.norm()), "trace A^2");
                   check_true(std::abs(p1 - Cplx(A2.determinant(), 0)) < 1e-5 * (1 + std::fabs(A2.determinant())),
                              "det A^2");
                   check_true(std::abs(s2 - Cplx(Ai.trace(), 0)) < 1e-6 * (1 + A.norm()), "trace A^{-1}");
                   check_true(std::abs(p2 - Cplx(Ai.determinant(), 0)) < 1e-5 * (1 + std::fabs(Ai.determinant())),
                              "det A^{-1}");
                   Mat Ac = A + c * Mat::Identity(n, n);
                   check_true(std::abs(s3 - Cplx(Ac.trace(), 0)) < 1e-6 * (1 + Ac.norm()), "trace A+cI");
                   check_true(std::abs(p3 - Cplx(Ac.determinant(), 0)) < 1e-5 * (1 + std::fabs(Ac.determinant())),
                              "det A+cI");
                   Eigen::EigenSolver<Mat> est(A.transpose());
                   CVec et = est.eigenvalues();
                   std::vector<bool> used(n, false);
                   for (int k = 0; k < n; ++k) {
                       int best = -1;
                       double bestd = 1e100;
                       for (int j = 0; j < n; ++j) {
                           if (used[j]) continue;
                           double dj = std::abs(et(k) - ev(j));
                           if (dj < bestd) { bestd = dj; best = j; }
                       }
                       check_true(best >= 0 && bestd < 1e-5 * (1 + std::abs(ev(best))),
                                  "same spectrum transpose");
                       used[best] = true;
                   }
                   return {"c=" + fmt(c), "Eigen spectral transforms"};
               },
               [=]() -> harness::ProblemContract {
                   Mat A2 = A * A;
                   return harness::make_problem_contract("D3.3_eigenvalue_transforms", harness::topic_problem("linalg.eigen_transforms", {{"matrix", harness::mat_csv(A)}, {"c", c}}), harness::mat_json(A2).dump(), "complex_matrix_tol", 1e-5, 1e-5);
               });
    });

    // D3.4 Spectral functional calculus: 20
    harness::lazy_loop("linear_algebra", 10, [=](int i) mutable {
        Rng rng = rng_for("la-d3-4-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat M = ml::random_int_mat(rng, n, n, -2, 2);
        Mat A = (M + M.transpose()) * 0.25;
        ad.add("D3.4_spectral_functional_calculus", "advanced",
               "Apply matrix powers and exponential through spectral decomposition of symmetric A",
               "n=" + std::to_string(n) + " symmetric matrix", "V f(D) V^T matches direct matrix function",
               "Eigen SelfAdjointEigenSolver + unsupported MatrixFunctions exp + direct A^3",
               [=]() -> Outcome {
                   Eigen::SelfAdjointEigenSolver<Mat> es(A);
                   const Mat& V = es.eigenvectors();
                   const Vec& ev = es.eigenvalues();
                   Mat cube = V * ev.array().cube().matrix().asDiagonal() * V.transpose();
                   Mat direct_cube = A * A * A;
                   check_mat_close(cube, direct_cube, 1e-7 * (1 + direct_cube.norm()), "spectral cube");
                   Vec expev = ev.array().exp();
                   Mat expA = V * expev.asDiagonal() * V.transpose();
                   Mat direct_exp = A.exp();
                   check_true((expA - direct_exp).norm() < 1e-7 * (1 + direct_exp.norm()), "matrix exponential");
                   double tr_exp = direct_exp.trace();
                   check_rel(tr_exp, expev.sum(), 1e-7, 1e-7, "trace exp = sum exp lambda");
                   Mat expA_inv = (-A).exp();
                   check_true((direct_exp * expA_inv - Mat::Identity(n, n)).norm() < 1e-7,
                              "exp(A) exp(-A) = I");
                   return {"tr exp=" + fmt(tr_exp), "Eigen spectral calculus"};
               },
               [=]() -> harness::ProblemContract {
                   Mat expA = A.exp();
                   return harness::make_problem_contract("D3.4_spectral_functional_calculus", harness::topic_problem("linalg.matrix_functions", {{"method", "exp"},
                                           {"matrix", harness::mat_csv(A)}}), harness::mat_json(expA).dump(), "matrix_tol", 1e-5, 1e-5);
               });
    });

    // D3.5 Gershgorin disk theorem: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d3-5-" + std::to_string(i));
        int n = 3 + (i % 3);
        Mat A = ml::random_int_mat(rng, n, n, -4, 4);
        ad.add("D3.5_gershgorin_disks", "intermediate",
               "Verify every eigenvalue lies in union of Gershgorin disks",
               "n=" + std::to_string(n) + " integer matrix",
               "for each eigenvalue exists row i with |lambda-A_ii|<=sum off-diag",
               "Eigen EigenSolver eigenvalues + disk radius calculation",
               [=]() -> Outcome {
                   Eigen::EigenSolver<Mat> es(A);
                   CVec ev = es.eigenvalues();
                   std::vector<double> centers(n), radii(n);
                   for (int r = 0; r < n; ++r) {
                       centers[r] = A(r, r);
                       double sum = 0;
                       for (int c = 0; c < n; ++c) if (c != r) sum += std::fabs(A(r, c));
                       radii[r] = sum;
                   }
                   for (int k = 0; k < n; ++k) {
                       bool found = false;
                       for (int r = 0; r < n; ++r) {
                           if (std::abs(ev(k) - Cplx(centers[r], 0)) <= radii[r] + 1e-8) {
                               found = true;
                               break;
                           }
                       }
                       check_true(found, "eigenvalue outside Gershgorin union");
                   }
                   return {"n=" + std::to_string(n), "Gershgorin + Eigen eigenvalues"};
               },
               [=]() -> harness::ProblemContract {
                   Eigen::EigenSolver<Mat> es(A);
                   CVec vals = es.eigenvalues();
                   std::vector<double> centers2(n), radii2(n);
                   for (int r2 = 0; r2 < n; ++r2) {
                       centers2[r2] = A(r2, r2);
                       double sum = 0;
                       for (int c2 = 0; c2 < n; ++c2)
                           if (c2 != r2) sum += std::fabs(A(r2, c2));
                       radii2[r2] = sum;
                   }
                   double worst = 0.0;
                   for (int k = 0; k < n; ++k) {
                       double best = 1e300;
                       for (int r2 = 0; r2 < n; ++r2) {
                           double d = std::abs(vals(k) - Cplx(centers2[r2], 0.0));
                           best = std::min(best, std::max(0.0, d - radii2[r2]));
                       }
                       if (std::isfinite(best)) worst = std::max(worst, best);
                   }
                   harness::cjson exp = harness::cjson::object();
                   harness::cjson cc = harness::cjson::array();
                   harness::cjson rr = harness::cjson::array();
                   for (int r2 = 0; r2 < n; ++r2) {
                       harness::cjson ccol = harness::cjson::array();
                       ccol.push_back(centers2[r2]);
                       cc.push_back(ccol);
                       harness::cjson rcol = harness::cjson::array();
                       rcol.push_back(radii2[r2]);
                       rr.push_back(rcol);
                   }
                   exp["centers"] = cc;
                   exp["radii"] = rr;
                   exp["max_disk_violation"] = worst;
                   return harness::make_problem_contract("D3.5_gershgorin_disks", harness::topic_problem("linalg.gershgorin", {{"matrix", harness::mat_csv(A)}}), exp.dump(), "named_values", 1e-5, 1e-5);
               });
    });

    // D3.6 Complex Hermitian matrices: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d3-6-" + std::to_string(i));
        int n = 2 + (i % 3);
        CMat H = rand_hermitian(rng, n);
        ad.add("D3.6_complex_hermitian", "intermediate",
               "Diagonalize complex Hermitian matrix with real spectrum",
               "n=" + std::to_string(n) + " Hermitian complex matrix",
               "H V = V D, V unitary, real eigenvalues",
               "Eigen SelfAdjointEigenSolver<complex> reconstruction",
               [=]() -> Outcome {
                   Eigen::SelfAdjointEigenSolver<CMat> es(H);
                   check_true(es.info() == Eigen::Success, "Hermitian solver success");
                   CMat V = es.eigenvectors();
                   Vec ev = es.eigenvalues();
                   check_true((V.adjoint() * V - CMat::Identity(n, n)).norm() < 1e-9, "V unitary");
                   CMat res = H * V - V * ev.cast<Cplx>().asDiagonal();
                   check_true(res.norm() < 1e-7 * (1 + H.norm()), "Hermitian eigen residual");
                   double tr = std::real(H.trace());
                   check_rel(tr, ev.sum(), 1e-8, 1e-8, "trace = sum eigenvalues");
                   return {"n=" + std::to_string(n), "Eigen complex Hermitian"};
               },
               [=]() -> harness::ProblemContract {
                   Eigen::SelfAdjointEigenSolver<CMat> es(H);
                   harness::cjson evj = harness::cjson::array();
                   if (es.info() == Eigen::Success) {
                       Vec vals = es.eigenvalues();
                       for (int k = 0; k < vals.size(); ++k) evj.push_back(vals(k));
                   }
                   bool unitary =
                       (H.adjoint() * H - CMat::Identity(n, n)).norm() < 1e-6;
                   harness::cjson exp = harness::cjson::object();
                   exp["eigenvalues"] = evj;
                   exp["Hermitian"] = true;
                   exp["unitary"] = unitary;
                   exp["normal"] = true;
                   return harness::make_problem_contract("D3.6_complex_hermitian", harness::topic_problem("linalg.complex_hermitian", {{"matrix", cplx_mat_csv(H)}}), exp.dump(), "named_values", 1e-3, 1e-4);
               });
    });

    // D3.7 Generalized symmetric eigenproblem: 15
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d3-7-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat A = symmetric_from(rng, n);
        Mat B = rand_spd(rng, n);
        ad.add("D3.7_generalized_symmetric_eigen", "advanced",
               "Solve generalized eigenproblem A x = lambda B x with SPD B",
               "n=" + std::to_string(n) + ", A symmetric, B SPD",
               "A V = B V D and V^T B V = I",
               "Eigen GeneralizedSelfAdjointEigenSolver + residual checks",
               [=]() -> Outcome {
                   Eigen::GeneralizedSelfAdjointEigenSolver<Mat> ges(A, B);
                   check_true(ges.info() == Eigen::Success, "generalized solver success");
                   Mat V = ges.eigenvectors();
                   Vec ev = ges.eigenvalues();
                   check_true((A * V - B * V * ev.asDiagonal()).norm() < 1e-6 * (1 + (A * V).norm()),
                              "generalized eigen residual");
                   check_true((V.transpose() * B * V - Mat::Identity(n, n)).norm() < 1e-7,
                              "B-orthonormal eigenvectors");
                   double ratio = (V.col(0).dot(A * V.col(0))) / (V.col(0).dot(B * V.col(0)));
                   check_close(ratio, ev(0), 1e-6 * (1 + std::fabs(ev(0))), "Rayleigh quotient");
                   return {"lambda_min=" + fmt(ev(0)), "Eigen generalized eigensolver"};
               },
               [=]() -> harness::ProblemContract {
                   Eigen::GeneralizedSelfAdjointEigenSolver<Mat> ges(A, B);
                   harness::cjson evj = harness::cjson::array();
                   if (ges.info() == Eigen::Success) {
                       Vec vals = ges.eigenvalues();
                       for (int k = 0; k < vals.size(); ++k) evj.push_back(vals(k));
                   }
                   return harness::make_problem_contract("D3.7_generalized_symmetric_eigen", harness::topic_problem("linalg.generalized_eigen", {{"matrix_a", harness::mat_csv(A)},
                                           {"matrix_b", harness::mat_csv(B)}}), evj.dump(), "real_multiset", 1e-5, 1e-5);
               });
    });
}

// D4: SVD, pseudoinverse, rank and matrix norms (150 tests)
void register_D4() {
    Adder ad(450);

    // D4.1 SVD reconstruction: 30
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d4-1-" + std::to_string(i));
        int m = 2 + (i % 4), n = 2 + ((i / 4) % 4);
        Mat A = random_rect(rng, m, n);
        ad.add("D4.1_svd_reconstruction", "easy",
               "Compute full SVD and verify U S V^T = A with orthonormal factors",
               "A is " + std::to_string(m) + "x" + std::to_string(n),
               "singular values sorted nonnegative; U,V orthogonal; exact reconstruction",
               "Eigen JacobiSVD full U/V + reconstruction and sorting checks",
               [=]() -> Outcome {
                   Eigen::JacobiSVD<Mat> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
                   Mat U = svd.matrixU(), V = svd.matrixV();
                   Vec s = svd.singularValues();
                   check_true((U.transpose() * U - Mat::Identity(m, m)).norm() < 1e-9, "U orthogonal");
                   check_true((V.transpose() * V - Mat::Identity(n, n)).norm() < 1e-9, "V orthogonal");
                   for (int k = 0; k < s.size(); ++k) {
                       check_true(s(k) >= -1e-12, "nonnegative singular value");
                       if (k > 0) check_true(s(k) <= s(k - 1) + 1e-12, "singular values sorted");
                   }
                   Mat Sigma = Mat::Zero(m, n);
                   Sigma.topLeftCorner(s.size(), s.size()) = s.asDiagonal();
                   Mat recon = U * Sigma * V.transpose();
                   check_true((recon - A).norm() < 1e-8 * (1 + A.norm()), "SVD reconstruction");
                   return {"s_max=" + fmt(s(0)), "Eigen JacobiSVD"};
               },
               [=]() -> harness::ProblemContract {
                   return harness::make_problem_contract("D4.1_svd_reconstruction", harness::topic_problem("linalg.svd", {{"matrix", harness::mat_csv(A)}}), harness::mat_json(A).dump(), "svd_invariant", 1e-5, 1e-5);
               });
    });

    // D4.2 Moore-Penrose pseudoinverse: 25
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d4-2-" + std::to_string(i));
        int m = 2 + (i % 3), n = 2 + ((i / 3) % 3);
        Mat A = random_rect(rng, m, n);
        ad.add("D4.2_moore_penrose_pseudoinverse", "intermediate",
               "Compute pseudoinverse via COD and verify Penrose conditions",
               "A is " + std::to_string(m) + "x" + std::to_string(n),
               "four Moore-Penrose equations hold",
               "Eigen CompleteOrthogonalDecomposition::pseudoInverse + norm checks",
               [=]() -> Outcome {
                   Mat Ap = A.completeOrthogonalDecomposition().pseudoInverse();
                   check_true((A * Ap * A - A).norm() < 1e-7 * (1 + A.norm()), "A A+ A = A");
                   check_true((Ap * A * Ap - Ap).norm() < 1e-7 * (1 + Ap.norm()), "A+ A A+ = A+");
                   check_true(((A * Ap).transpose() - A * Ap).norm() < 1e-7 * (1 + (A * Ap).norm()),
                              "A A+ symmetric");
                   check_true(((Ap * A).transpose() - Ap * A).norm() < 1e-7 * (1 + (Ap * A).norm()),
                              "A+ A symmetric");
                   return {"||A+||=" + fmt(Ap.norm()), "Eigen COD pseudoInverse"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson exp = harness::cjson::object();
                   exp["op"] = "pseudoinverse";
                   exp["matrix"] = harness::mat_json(A);
                   return harness::make_problem_contract("D4.2_moore_penrose_pseudoinverse", harness::topic_problem("linalg.svd", {{"matrix", harness::mat_csv(A)}}), exp.dump(), "decomposition_invariant", 1e-5, 1e-5);
               });
    });

    // D4.3 Numerical rank via singular values: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d4-3-" + std::to_string(i));
        int m = 3 + (i % 3), n = 3 + ((i / 3) % 2);
        int r = std::min({m, n, 1 + (i % 3)});
        Mat U = rand_orthogonal(rng, m).leftCols(r);
        Mat V = rand_orthogonal(rng, n).leftCols(r);
        Vec s(r);
        for (int k = 0; k < r; ++k) s(k) = 1.0 + 0.7 * k + 0.1 * i;
        Mat A = U * s.asDiagonal() * V.transpose();
        ad.add("D4.3_numerical_rank_svd", "intermediate",
               "Determine rank of constructed rank-r matrix from singular values",
               "constructed rank " + std::to_string(r) + " in " + std::to_string(m) + "x" +
                   std::to_string(n),
               "exactly r nonzero singular values matching construction",
               "Eigen JacobiSVD singular values + thresholded rank",
               [=]() -> Outcome {
                   Eigen::JacobiSVD<Mat> svd(A, Eigen::ComputeThinU | Eigen::ComputeThinV);
                   Vec sv = svd.singularValues();
                   int count = 0;
                   for (int k = 0; k < sv.size(); ++k) if (sv(k) > 1e-8 * sv(0)) ++count;
                   check_true(count == r, "SVD numerical rank mismatch");
                   std::vector<double> expected;
                   for (int k = 0; k < r; ++k) expected.push_back(s(k));
                   std::sort(expected.begin(), expected.end(), std::greater<double>());
                   for (int k = 0; k < r; ++k) {
                       check_rel(sv(k), expected[k], 1e-9, 1e-9, "singular value match");
                   }
                   return {"rank=" + std::to_string(count), "Eigen SVD rank"};
               },
               [=]() -> harness::ProblemContract {
                   std::vector<double> se;
                   for (int k = 0; k < r; ++k) se.push_back(s(k));
                   std::sort(se.begin(), se.end(),
                             [](double a, double b) { return a > b; });
                   harness::cjson exp = harness::cjson::object();
                   exp["rank"] = r;
                   for (int k = 0; k < r; ++k)
                       exp["sigma_" + std::to_string(k + 1)] = se[k];
                   return harness::make_problem_contract("D4.3_numerical_rank_svd", harness::topic_problem("linalg.svd", {{"matrix", harness::mat_csv(A)}}), exp.dump(), "named_values", 1e-5, 1e-5);
               });
    });

    // D4.4 Low-rank approximation Eckart-Young: 15
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d4-4-" + std::to_string(i));
        int m = 4 + (i % 2), n = 4 + ((i / 2) % 2);
        int r = 1 + (i % 2);
        Mat A = random_rect(rng, m, n, -3, 3);
        ad.add("D4.4_low_rank_approximation", "advanced",
               "Truncate SVD to rank r and verify Eckart-Young residual energy",
               "A is " + std::to_string(m) + "x" + std::to_string(n) + ", truncate r=" + std::to_string(r),
               "Frobenius error^2 equals sum of discarded singular values squared",
               "Eigen JacobiSVD truncation + energy identity + rank check",
               [=]() -> Outcome {
                   Eigen::JacobiSVD<Mat> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
                   Vec s = svd.singularValues();
                   Mat Ur = svd.matrixU().leftCols(r);
                   Mat Vr = svd.matrixV().leftCols(r);
                   Mat Ar = Ur * s.head(r).asDiagonal() * Vr.transpose();
                   double err2 = (A - Ar).squaredNorm();
                   double tail2 = 0;
                   for (int k = r; k < s.size(); ++k) tail2 += s(k) * s(k);
                   check_close(err2, tail2, 1e-6 * (1 + A.squaredNorm()), "Eckart-Young energy");
                   Eigen::JacobiSVD<Mat> svd_r(Ar);
                   Vec sr = svd_r.singularValues();
                   int cnt = 0;
                   for (int k = 0; k < sr.size(); ++k) if (sr(k) > 1e-8 * std::max(1.0, sr(0))) ++cnt;
                   check_true(cnt <= r, "truncated rank bound");
                   return {"err=" + fmt(std::sqrt(err2)), "Eigen SVD truncation"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson exp = harness::cjson::object();
                   exp["rank"] = r;
                   return harness::make_problem_contract("D4.4_low_rank_approximation", harness::topic_problem("linalg.low_rank", {{"matrix", harness::mat_csv(A)},
                                           {"target_rank", r}}), exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // D4.5 QR factorization: 20
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d4-5-" + std::to_string(i));
        int n = 2 + (i % 3), m = n + 1 + (i % 3);
        Mat A = rand_full_rank(rng, m, n);
        Vec b = ml::random_vec(rng, m);
        ad.add("D4.5_qr_decomposition", "easy",
               "Compute Householder QR and verify orthonormal Q, upper triangular R",
               "A is " + std::to_string(m) + "x" + std::to_string(n),
               "A=QR, Q^T Q=I, R upper triangular",
               "Eigen HouseholderQR + orthogonality and triangular checks",
               [=]() -> Outcome {
                   Eigen::HouseholderQR<Mat> qr(A);
                   Mat Q = qr.householderQ() * Mat::Identity(m, n);
                   Mat R = qr.matrixQR().topLeftCorner(n, n).triangularView<Eigen::Upper>();
                   check_true((Q.transpose() * Q - Mat::Identity(n, n)).norm() < 1e-9, "Q orthonormal");
                   check_true((Q * R - A).norm() < 1e-8 * (1 + A.norm()), "A=QR");
                   for (int row = 1; row < n; ++row)
                       for (int col = 0; col < row; ++col)
                           check_close(R(row, col), 0.0, 1e-12, "R lower part zero");
                   Vec x = qr.solve(b);
                   Vec r = A * x - b;
                   check_true((A.transpose() * r).norm() < 1e-7 * (1 + A.norm() * b.norm()), "least squares");
                   return {"n=" + std::to_string(n), "Eigen HouseholderQR"};
               },
               [=]() -> harness::ProblemContract {
                   return harness::make_problem_contract("D4.5_qr_decomposition", harness::topic_problem("linalg.qr", {{"matrix", harness::mat_csv(A)}}), harness::mat_json(A).dump(), "qr_invariant", 1e-5, 1e-5);
               });
    });

    // D4.6 Polar decomposition: 15
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d4-6-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat A = rand_invertible(rng, n);
        ad.add("D4.6_polar_decomposition", "advanced",
               "Compute polar decomposition A = Q H through SVD and check factors",
               "n=" + std::to_string(n) + " invertible matrix",
               "Q orthogonal, H symmetric positive definite, Q H = A",
               "Eigen SVD-based polar factors + SPD/symmetry checks",
               [=]() -> Outcome {
                   Eigen::JacobiSVD<Mat> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
                   Mat U = svd.matrixU(), V = svd.matrixV();
                   Vec s = svd.singularValues();
                   Mat Q = U * V.transpose();
                   Mat H = V * s.asDiagonal() * V.transpose();
                   check_true((Q.transpose() * Q - Mat::Identity(n, n)).norm() < 1e-9, "Q orthogonal");
                   check_true((H - H.transpose()).norm() < 1e-9, "H symmetric");
                   check_true((Q * H - A).norm() < 1e-8 * (1 + A.norm()), "A=QH");
                   Eigen::SelfAdjointEigenSolver<Mat> es(H);
                   check_true(es.eigenvalues().minCoeff() > 0, "H positive definite");
                   check_rel(std::fabs(Q.determinant()), 1.0, 1e-8, 1e-8, "|det Q|=1");
                   return {"detQ=" + fmt(Q.determinant()), "Eigen SVD polar decomposition"};
               },
               [=]() -> harness::ProblemContract {
                   return harness::make_problem_contract("D4.6_polar_decomposition", harness::topic_problem("linalg.schur_polar", {{"operation", "polar"},
                                           {"matrix", harness::mat_csv(A)}}), harness::mat_json(A).dump(), "polar_invariant", 1e-5, 1e-5);
               });
    });

    // D4.7 Matrix norms and singular values: 25
    harness::lazy_loop("linear_algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("la-d4-7-" + std::to_string(i));
        int m = 3 + (i % 3), n = 3 + ((i / 3) % 3);
        Mat A = random_rect(rng, m, n, -3, 3);
        if (A.norm() < 0.5) A(0, 0) += 2.0;
        ad.add("D4.7_matrix_norms", "easy",
               "Relate matrix norms to singular values and check inequalities",
               "A is " + std::to_string(m) + "x" + std::to_string(n),
               "||A||_F^2=sum s_i^2; ||A||_2=s_max; nuclear=sum s_i; norm bounds",
               "Eigen JacobiSVD singular values + Frobenius/nuclear identities",
               [=]() -> Outcome {
                   Eigen::JacobiSVD<Mat> svd(A);
                   Vec s = svd.singularValues();
                   double fro2 = A.squaredNorm();
                   double sum2 = s.squaredNorm();
                   check_rel(fro2, sum2, 1e-8, 1e-9, "Frobenius squared = sum s^2");
                   double spectral = s(0);
                   double nuclear = s.sum();
                   check_true(spectral <= std::sqrt(fro2) + 1e-9, "spectral <= Frobenius");
                   double rank = std::min(m, n);
                   check_true(std::sqrt(fro2) <= std::sqrt(rank) * spectral + 1e-9, "Frobenius <= sqrt(r) spectral");
                   check_true(spectral <= nuclear + 1e-9, "spectral <= nuclear");
                   check_true(A.cwiseAbs().maxCoeff() <= spectral + 1e-9, "max entry <= spectral norm");
                   return {"s_max=" + fmt(spectral) + ", ||A||_F=" + fmt(std::sqrt(fro2)),
                           "Eigen SVD norms"};
               },
               [=]() -> harness::ProblemContract {
                   Eigen::JacobiSVD<Mat> svd_c(A);
                   Vec sv = svd_c.singularValues();
                   double smax = sv.size() ? sv(0) : 0.0;
                   double smin = sv.size() ? sv(sv.size() - 1) : 0.0;
                   double one = 0.0, infn = 0.0;
                   for (int j2 = 0; j2 < A.cols(); ++j2) {
                       double sum = 0;
                       for (int i2 = 0; i2 < A.rows(); ++i2)
                           sum += std::fabs(A(i2, j2));
                       one = std::max(one, sum);
                   }
                   for (int i2 = 0; i2 < A.rows(); ++i2) {
                       double sum = 0;
                       for (int j2 = 0; j2 < A.cols(); ++j2)
                           sum += std::fabs(A(i2, j2));
                       infn = std::max(infn, sum);
                   }
                   harness::cjson exp = harness::cjson::object();
                   exp["||A||_1"] = one;
                   exp["||A||_inf"] = infn;
                   exp["||A||_2"] = smax;
                   if (smax > 0 && smin > 1e-4 * smax)
                       exp["cond_2(A)"] = smax / smin;
                   return harness::make_problem_contract("D4.7_matrix_norms", harness::topic_problem("linalg.norm", {{"matrix", harness::mat_csv(A)}}), exp.dump(), "named_values", 1e-3, 1e-3);
               });
    });
}

} // namespace

void register_la_d3d4() {
    register_D3();
    register_D4();
}
