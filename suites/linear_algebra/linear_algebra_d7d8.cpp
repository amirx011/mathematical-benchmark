// SPDX-License-Identifier: GPL-3.0-or-later
#include "la_common.hpp"

using namespace la;

namespace {

// D7: Matrix functions, Kronecker products and structured matrices (120 tests)
void register_D7() {
    Adder ad(820);

    // D7.1 Matrix exponential properties: 25
    harness::lazy_loop("linear_algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("la-d7-1-" + std::to_string(i));
        int n = 2 + (i % 2);
        Mat A = ml::random_int_mat(rng, n, n, -2, 2) * 0.15;
        ad.add("D7.1_matrix_exponential", "advanced",
               "Verify matrix exponential identities with Eigen MatrixFunctions",
               "n=" + std::to_string(n) + " scaled integer matrix",
               "exp(A) exp(-A)=I, det exp(A)=exp(tr A), commutes with A",
               "Eigen MatrixBase::exp + determinant/trace identities",
               [=]() -> Outcome {
                   Mat E = A.exp();
                   Mat Einv = (-A).exp();
                   check_true((E * Einv - Mat::Identity(n, n)).norm() < 1e-7, "exp(A)exp(-A)=I");
                   check_true(E.norm() > 0.0, "nonzero exp");
                   double detE = E.determinant();
                   check_rel(detE, std::exp(A.trace()), 1e-6, 1e-6, "det exp = exp trace");
                   check_true((A * E - E * A).norm() < 1e-7 * (1 + A.norm() * E.norm()), "A commutes with exp(A)");
                   Mat Z = Mat::Identity(n, n);
                   Mat E0 = (Mat::Zero(n, n)).exp();
                   check_mat_close(E0, Z, 1e-12, "exp(0)=I");
                   return {"det exp=" + fmt(detE), "Eigen matrix exponential"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   fields["method"] = "exp";
                   fields["matrix"] = harness::mat_csv(A);
                   Mat E = A.exp();
                   harness::cjson exp = harness::cjson::object();
                   exp["exp(A)"] = harness::mat_json(E);
                   return harness::make_problem_contract("D7.1_matrix_exponential", harness::topic_problem("linalg.matrix_functions", fields), exp.dump(), "named_values", 1e-5, 1e-5);
               });
    });

    // D7.2 Matrix square root, log and fractional powers: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d7-2-" + std::to_string(i));
        int n = 2 + (i % 2);
        Mat A = rand_spd(rng, n) * 0.3;
        ad.add("D7.2_matrix_sqrt_log_power", "advanced",
               "Compute matrix sqrt, log and powers of SPD matrix and check inverses",
               "n=" + std::to_string(n) + " SPD matrix",
               "sqrt(A)^2=A, exp(log A)=A, A^{1/2}=sqrt(A)",
               "Eigen MatrixBase::sqrt, log, pow cross-checks",
               [=]() -> Outcome {
                   Mat S = A.sqrt();
                   check_true((S * S - A).norm() < 1e-7 * (1 + A.norm()), "sqrt squared");
                   check_true((S - S.transpose()).norm() < 1e-7, "sqrt symmetric");
                   Mat L = A.log();
                   Mat expL = L.exp();
                   check_true((expL - A).norm() < 1e-6 * (1 + A.norm()), "exp(log A)=A");
                   Mat P = A.pow(0.5);
                   check_true((P - S).norm() < 1e-6 * (1 + S.norm()), "pow 1/2 = sqrt");
                   Mat P2 = A.pow(2.0);
                   check_true((P2 - A * A).norm() < 1e-6 * (1 + (A * A).norm()), "pow 2 = square");
                   Mat Pinv = A.pow(-1.0);
                   check_true((Pinv - A.inverse()).norm() < 1e-6 * (1 + A.inverse().norm()), "pow -1 = inverse");
                   return {"n=" + std::to_string(n), "Eigen matrix sqrt/log/pow"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   fields["method"] = "sqrt";
                   fields["matrix"] = harness::mat_csv(A);
                   Mat S = A.sqrt();
                   harness::cjson exp = harness::cjson::object();
                   exp["S"] = harness::mat_json(S);
                   return harness::make_problem_contract("D7.2_matrix_sqrt_log_power", harness::topic_problem("linalg.matrix_functions", fields), exp.dump(), "named_values", 1e-5, 1e-5);
               });
    });

    // D7.3 Functions of diagonal matrices: 15
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d7-3-" + std::to_string(i));
        int n = 3 + (i % 2);
        Vec d(n);
        for (int k = 0; k < n; ++k) d(k) = 0.4 + 0.3 * rng.uniform_real(0.0, 4.0);
        ad.add("D7.3_diagonal_matrix_functions", "easy",
               "Apply scalar functions to diagonal matrix and compare entrywise",
               "n=" + std::to_string(n) + " positive diagonal",
               "f(D) is diagonal with f(d_i) entries",
               "Eigen MatrixBase::exp/sin/cos/log/sqrt + std scalar functions",
               [=]() -> Outcome {
                   Mat D = d.asDiagonal();
                   Mat E = D.exp(), S = D.sin(), C = D.cos(), L = D.log(), R = D.sqrt();
                   for (int k = 0; k < n; ++k) {
                       check_close(E(k, k), std::exp(d(k)), 1e-9, "exp diagonal");
                       check_close(S(k, k), std::sin(d(k)), 1e-9, "sin diagonal");
                       check_close(C(k, k), std::cos(d(k)), 1e-9, "cos diagonal");
                       check_close(L(k, k), std::log(d(k)), 1e-9, "log diagonal");
                       check_close(R(k, k), std::sqrt(d(k)), 1e-9, "sqrt diagonal");
                       for (int j = 0; j < n; ++j)
                           if (j != k) check_close(E(k, j), 0.0, 1e-12, "off diagonal zero");
                   }
                   check_true((E * (-D).exp() - Mat::Identity(n, n)).norm() < 1e-8, "exp product");
                   return {"n=" + std::to_string(n), "Eigen diagonal functions"};
               },
               [=]() -> harness::ProblemContract {
                   Mat D = d.asDiagonal();
                   harness::cjson fields = harness::cjson::object();
                   fields["method"] = "exp";
                   fields["matrix"] = harness::mat_csv(D);
                   Mat E = D.exp();
                   harness::cjson exp = harness::cjson::object();
                   exp["exp(A)"] = harness::mat_json(E);
                   return harness::make_problem_contract("D7.3_diagonal_matrix_functions", harness::topic_problem("linalg.matrix_functions", fields), exp.dump(), "named_values", 1e-5, 1e-5);
               });
    });

    // D7.4 Kronecker product identities: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d7-4-" + std::to_string(i));
        Mat A = ml::random_int_mat(rng, 2, 2, -2, 2);
        Mat B = ml::random_int_mat(rng, 2, 2, -2, 2);
        Mat C = ml::random_int_mat(rng, 2, 2, -2, 2);
        Mat Dm = ml::random_int_mat(rng, 2, 2, -2, 2);
        ad.add("D7.4_kronecker_product", "intermediate",
               "Verify mixed-product, trace and determinant identities for Kronecker products",
               "2x2 integer matrices A,B,C,D",
               "(A⊗B)(C⊗D)=AC⊗BD; tr(A⊗B)=trA trB; det(A⊗B)=detA^2 detB^2",
               "Eigen kroneckerProduct + identity checks",
               [=]() -> Outcome {
                   Mat K1 = Eigen::kroneckerProduct(A, B);
                   check_true(K1.rows() == 4 && K1.cols() == 4, "dimension 4x4");
                   Mat Kt = Eigen::kroneckerProduct(A.transpose(), B.transpose());
                   check_mat_close(K1.transpose(), Kt, 1e-12, "transpose of Kronecker product");
                   Mat K2 = Eigen::kroneckerProduct(C, Dm);
                   Mat lhs = K1 * K2;
                   Mat AC = A * C;
                   Mat BD = B * Dm;
                   Mat rhs = Eigen::kroneckerProduct(AC, BD);
                   check_mat_close(lhs, rhs, 1e-8, "mixed product rule");
                   double tr = K1.trace();
                   check_close(tr, A.trace() * B.trace(), 1e-9, "trace identity");
                   double det = K1.determinant();
                   check_rel(det, A.determinant() * A.determinant() * B.determinant() * B.determinant(),
                             1e-8, 1e-8, "determinant identity");
                   Mat I2 = Mat::Identity(2, 2);
                   Mat I = Eigen::kroneckerProduct(I2, I2);
                   check_mat_close(I, Mat::Identity(4, 4), 1e-12, "identity kron identity");
                   return {"det kron=" + fmt(det), "Eigen KroneckerProduct"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   fields["operation"] = "kronecker";
                   fields["matrix_a"] = harness::mat_csv(A);
                   fields["matrix_b"] = harness::mat_csv(B);
                   Mat K = Eigen::kroneckerProduct(A, B);
                   harness::cjson exp = harness::cjson::object();
                   exp["K"] = harness::mat_json(K);
                   exp["tr(K)"] = harness::jsafe_num(K.trace());
                   return harness::make_problem_contract("D7.4_kronecker_product", harness::topic_problem("linalg.tensor_ops", fields), exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // D7.5 Matrix calculus via autodiff: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d7-5-" + std::to_string(i));
        if (i < 10) {
            int n = 2 + (i % 2);
            Mat A = ml::random_int_mat(rng, n, n, -2, 2) * 0.2;
            Mat B = ml::random_int_mat(rng, n, n, -2, 2) * 0.2;
            ad.add("D7.5_matrix_calculus_autodiff", "advanced",
                   "Differentiate tr((A+xB)^2) with respect to x using Boost.Autodiff",
                   "n=" + std::to_string(n) + " small matrices",
                   "d/dx tr((A+xB)^2) = 2 tr((A+xB)B)",
                   "Boost.Math autodiff + Eigen trace identity",
                   [=]() -> Outcome {
                       double x0 = 0.37 + 0.11 * i;
                       auto f = [=](auto x) {
                           auto s = x * 0.0;
                           for (int rr = 0; rr < n; ++rr)
                               for (int cc = 0; cc < n; ++cc)
                                   s += (A(rr, cc) + x * B(rr, cc)) * (A(cc, rr) + x * B(cc, rr));
                           return s;
                       };
                       auto der = ml::autodiff_derivs<1>(f, x0);
                       double expected = 2.0 * ((A + x0 * B) * B).trace();
                       check_close(der[1], expected, 1e-8, "trace quadratic derivative");
                       double val = ((A + x0 * B) * (A + x0 * B)).trace();
                       check_close(der[0], val, 1e-10, "value match");
                       return {"d/dx=" + fmt(der[1]), "Boost.Autodiff + Eigen"};
                   },
                   [=]() -> harness::ProblemContract {
                       double x0 = 0.37 + 0.11 * i;
                       harness::cjson fields = harness::cjson::object();
                       fields["operation"] = "trace_power";
                       fields["matrix_a"] = harness::mat_csv(A);
                       fields["matrix_b"] = harness::mat_csv(B);
                       fields["x0"] = harness::jsafe_num(x0);
                       fields["power"] = "2";
                       double expected = 2.0 * ((A + x0 * B) * B).trace();
                       harness::cjson exp = harness::cjson::object();
                       exp["f'(" + harness::num_str(x0, 6) + ")"] =
                           harness::jsafe_num(expected);
                       return harness::make_problem_contract("D7.5_matrix_calculus_autodiff", harness::topic_problem("linalg.matrix_calculus", fields), exp.dump(), "named_values", 1e-5, 1e-5);
                   });
        } else {
            Mat A = ml::random_int_mat(rng, 2, 2, -3, 3);
            Mat B = ml::random_int_mat(rng, 2, 2, -3, 3);
            if (std::fabs(A.determinant()) < 0.5) A(0, 0) += 2.0;
            if (std::fabs(A.determinant()) < 0.5) A(1, 1) += 1.0;
            if (std::fabs(A.determinant()) < 0.5) A(0, 0) += 1.0;
            ad.add("D7.5_matrix_calculus_autodiff", "advanced",
                   "Differentiate det(A+xB) with respect to x via Boost.Autodiff and Jacobi formula",
                   "2x2 matrices A,B", "d/dx det(A+xB) = det(A) tr(A^{-1}B)",
                   "Boost.Math autodiff scalar determinant + Eigen Jacobi formula",
                   [=]() -> Outcome {
                       double x0 = 0.21 + 0.13 * i;
                       auto f = [=](auto x) {
                           auto m00 = A(0, 0) + x * B(0, 0);
                           auto m01 = A(0, 1) + x * B(0, 1);
                           auto m10 = A(1, 0) + x * B(1, 0);
                           auto m11 = A(1, 1) + x * B(1, 1);
                           return m00 * m11 - m01 * m10;
                       };
                       auto der = ml::autodiff_derivs<1>(f, x0);
                       Mat M = A + x0 * B;
                       double expected = M.determinant() * (M.inverse() * B).trace();
                       check_close(der[1], expected, 1e-7 * (1 + std::fabs(expected)), "determinant derivative");
                       check_close(der[0], M.determinant(), 1e-9, "determinant value");
                       return {"d det=" + fmt(der[1]), "Boost.Autodiff + Jacobi formula"};
                   },
                   [=]() -> harness::ProblemContract {
                       double x0 = 0.21 + 0.13 * i;
                       harness::cjson fields = harness::cjson::object();
                       fields["operation"] = "det_jacobi";
                       fields["matrix_a"] = harness::mat_csv(A);
                       fields["matrix_b"] = harness::mat_csv(B);
                       fields["x0"] = harness::jsafe_num(x0);
                       Mat M = A + x0 * B;
                       double expected = M.determinant() * (M.inverse() * B).trace();
                       harness::cjson exp = harness::cjson::object();
                       exp["g'(" + harness::num_str(x0, 6) + ")"] =
                           harness::jsafe_num(expected);
                       return harness::make_problem_contract("D7.5_matrix_calculus_autodiff", harness::topic_problem("linalg.matrix_calculus", fields), exp.dump(), "named_values", 1e-5, 1e-5);
                   });
        }
    });

    // D7.6 Vandermonde and circulant structure: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d7-6-" + std::to_string(i));
        if (i < 10) {
            int n = 3;
            Vec x(n);
            x(0) = rng.uniform_int(-4, 0);
            x(1) = x(0) + 1 + rng.uniform_int(0, 2);
            x(2) = x(1) + 1 + rng.uniform_int(0, 2);
            ad.add("D7.6_vandermonde_circulant", "intermediate",
                   "Compute Vandermonde determinant and compare with product of node differences",
                   "3 nodes " + fmt(x(0)) + "," + fmt(x(1)) + "," + fmt(x(2)),
                   "det V = product_{i<j} (x_j - x_i)",
                   "Eigen Vandermonde determinant + product formula",
                   [=]() -> Outcome {
                       Mat V(3, 3);
                       for (int r = 0; r < 3; ++r)
                           for (int c = 0; c < 3; ++c)
                               V(r, c) = std::pow(x(r), c);
                       double expected = (x(1) - x(0)) * (x(2) - x(0)) * (x(2) - x(1));
                       check_rel(V.determinant(), expected, 1e-8, 1e-8, "Vandermonde determinant");
                       // Solve interpolation: V * coeffs = values must reproduce.
                       Vec values(3), coeffs(3);
                       for (int k = 0; k < 3; ++k) values(k) = 1.0 + k * 2.0;
                       coeffs = V.fullPivLu().solve(values);
                       for (int k = 0; k < 3; ++k) {
                           double eval = coeffs(0) + coeffs(1) * x(k) + coeffs(2) * x(k) * x(k);
                           check_close(eval, values(k), 1e-7, "Vandermonde interpolation");
                       }
                       return {"det=" + fmt(V.determinant()), "Eigen Vandermonde"};
                   },
                   [=]() -> harness::ProblemContract {
                       harness::cjson fields = harness::cjson::object();
                       fields["kind"] = "vandermonde";
                       fields["nodes"] = harness::vec_csv(x);
                       double expected = (x(1) - x(0)) * (x(2) - x(0)) * (x(2) - x(1));
                       harness::cjson exp = harness::cjson::object();
                       exp["det(V)"] = harness::jsafe_num(expected);
                       exp["pairwise_product"] = harness::jsafe_num(expected);
                       return harness::make_problem_contract("D7.6_vandermonde_circulant", harness::topic_problem("linalg.structured", fields), exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else {
            int n = 3 + (i % 2);
            Vec c(n);
            for (int k = 0; k < n; ++k) c(k) = rng.uniform_int(-3, 3);
            Mat A = Mat::Zero(n, n);
            for (int r = 0; r < n; ++r)
                for (int cc = 0; cc < n; ++cc)
                    A(r, cc) = c((cc - r + n) % n);
            ad.add("D7.6_vandermonde_circulant", "intermediate",
                   "Build circulant matrix and verify eigenvalue property for all-ones vector",
                   "n=" + std::to_string(n) + " circulant from first row c",
                   "A * 1 = (sum c) * 1 and A commutes with cyclic shift",
                   "Eigen matrix-vector product + circulant symmetry checks",
                   [=]() -> Outcome {
                       Vec ones = Vec::Ones(n);
                       double s = c.sum();
                       check_true((A * ones - s * ones).norm() < 1e-9, "ones is eigenvector");
                       // Circulant matrix is normal: A^T A = A A^T.
                       check_true((A.transpose() * A - A * A.transpose()).norm() < 1e-9, "circulant normal");
                       // Eigenvalues computed should include s as one eigenvalue.
                       Eigen::EigenSolver<Mat> es(A);
                       double closest = 1e9;
                       for (int k = 0; k < n; ++k)
                           closest = std::min(closest, std::abs(es.eigenvalues()(k) - Cplx(s, 0)));
                       check_true(closest < 1e-7, "sum is an eigenvalue");
                       return {"row_sum=" + fmt(s), "Eigen circulant checks"};
                    },
                    [=]() -> harness::ProblemContract {
                        harness::cjson fields = harness::cjson::object();
                        fields["kind"] = "circulant";
                        fields["first_row"] = harness::vec_csv(c);
                        harness::cjson exp = harness::cjson::object();
                        const double two_pi = 2.0 * std::acos(-1.0);
                        for (int k = 0; k < n; ++k) {
                            double re = 0.0, im = 0.0;
                            for (int j = 0; j < n; ++j) {
                                double ang = -two_pi * j * k / n;
                                re += c(j) * std::cos(ang);
                                im += c(j) * std::sin(ang);
                            }
                            std::string key = "lambda_" + std::to_string(k);
                            if (std::fabs(im) < 1e-7)
                                exp[key] = harness::jsafe_num(re);
                            else
                                exp[key] = harness::cjson::array(
                                    {harness::jsafe_num(re), harness::jsafe_num(im)});
                        }
                        return harness::make_problem_contract("D7.6_vandermonde_circulant", harness::topic_problem("linalg.structured", fields), exp.dump(), "named_values", 1e-5, 1e-5);
                    
                   });
        }
    });
}

// D8: Structured matrices and applications (60 tests)
void register_D8() {
    Adder ad(940);

    // D8.1 Stochastic Markov matrices: 15
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d8-1-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat P(n, n);
        for (int r = 0; r < n; ++r) {
            double sum = 0;
            for (int cc = 0; cc < n; ++cc) {
                P(r, cc) = 0.1 + rng.uniform_real(0.0, 1.0);
                sum += P(r, cc);
            }
            P.row(r) /= sum;
        }
        ad.add("D8.1_stochastic_markov", "intermediate",
               "Build positive row-stochastic matrix and verify Markov properties",
               "n=" + std::to_string(n) + " positive stochastic matrix",
               "row sums 1, powers stochastic, spectral radius 1 with eigenvalue 1",
               "Eigen row sums + matrix powers + EigenSolver spectral radius",
               [=]() -> Outcome {
                   check_mat_close(P * Vec::Ones(n), Vec::Ones(n), 1e-9, "row sums one");
                   Mat Pk = Mat::Identity(n, n);
                   for (int k = 0; k < 5; ++k) {
                       Pk = Pk * P;
                       check_mat_close(Pk * Vec::Ones(n), Vec::Ones(n), 1e-8, "power stochastic");
                       check_true(Pk.minCoeff() >= -1e-12, "nonnegative power");
                   }
                   Eigen::EigenSolver<Mat> es(P);
                   CVec ev = es.eigenvalues();
                   double rad = 0, near_one = 1e9;
                   for (int k = 0; k < n; ++k) {
                       rad = std::max(rad, std::abs(ev(k)));
                       near_one = std::min(near_one, std::abs(ev(k) - Cplx(1, 0)));
                   }
                   check_true(rad <= 1.0 + 1e-7, "spectral radius <= 1");
                   check_true(near_one < 1e-6, "eigenvalue 1 present");
                   return {"rho=" + fmt(rad), "Eigen Markov checks"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   fields["matrix"] = harness::mat_csv(P);
                   Mat eq = P.transpose() - Mat::Identity(n, n);
                   eq.row(n - 1).setOnes();
                   Vec rhs = Vec::Zero(n);
                   rhs(n - 1) = 1.0;
                   Vec pi = eq.fullPivLu().solve(rhs);
                   harness::cjson pi_rows = harness::cjson::array();
                   for (int k = 0; k < n; ++k)
                       pi_rows.push_back(harness::cjson::array({harness::jsafe_num(pi(k))}));
                   harness::cjson exp = harness::cjson::object();
                   exp["pi"] = pi_rows;
                   exp["spectral_radius"] = 1.0;
                   return harness::make_problem_contract("D8.1_stochastic_markov", harness::topic_problem("linalg.markov", fields), exp.dump(), "named_values", 1e-5, 1e-5);
               
               });
    });

    // D8.2 Orthogonal and rotation matrices: 15
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d8-2-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat Q = rand_orthogonal(rng, n);
        double theta = 0.2 + 0.31 * i;
        Vec x = ml::random_vec(rng, n, -3, 3);
        ad.add("D8.2_orthogonal_rotation", "easy",
               "Verify orthogonality, determinant and norm preservation of orthogonal/rotation matrices",
               "n=" + std::to_string(n) + ", theta=" + fmt(theta),
               "Q^T Q=I, |det Q|=1, ||Qx||=||x||; 2D rotation matches cos/sin",
               "Eigen HouseholderQ + rotation matrix checks",
               [=]() -> Outcome {
                   check_true((Q.transpose() * Q - Mat::Identity(n, n)).norm() < 1e-9, "orthogonal");
                   check_rel(std::fabs(Q.determinant()), 1.0, 1e-8, 1e-8, "|det|=1");
                   check_close((Q * x).norm(), x.norm(), 1e-9, "norm preservation");
                   Eigen::Rotation2Dd R(theta);
                   Mat Rm = R.toRotationMatrix();
                   check_close(Rm(0, 0), std::cos(theta), 1e-12, "cos entry");
                   check_close(Rm(0, 1), -std::sin(theta), 1e-12, "minus sin entry");
                   check_close(Rm(1, 0), std::sin(theta), 1e-12, "sin entry");
                   check_close(R.toRotationMatrix().determinant(), 1.0, 1e-12, "rotation det");
                   return {"det=" + fmt(Q.determinant()), "Eigen orthogonal checks"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   fields["matrix"] = harness::mat_csv(Q);
                   harness::cjson exp = harness::cjson::object();
                   exp["Q"] = harness::mat_json(Q);
                   exp["det(Q)"] = harness::jsafe_num(Q.determinant());
                   return harness::make_problem_contract("D8.2_orthogonal_rotation", harness::topic_problem("linalg.orthogonal", fields), exp.dump(), "named_values", 1e-5, 1e-5);
               
               });
    });

    // D8.3 Projection matrices: 15
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d8-3-" + std::to_string(i));
        int m = 4 + (i % 2), r = 2 + (i % 2);
        Mat M = ml::random_int_mat(rng, m, r, -3, 3);
        Mat Q = M.householderQr().householderQ() * Mat::Identity(m, r);
        Mat P = Q * Q.transpose();
        Vec x = ml::random_vec(rng, m, -3, 3);
        ad.add("D8.3_projection_matrices", "intermediate",
               "Construct orthogonal projector and verify idempotence and complement",
               "rank " + std::to_string(r) + " projector in R^" + std::to_string(m),
               "P^2=P, P^T=P, trace(P)=r, ||Px||<=||x||, (I-P)P=0",
               "Eigen QR-based projector + algebraic identity checks",
               [=]() -> Outcome {
                   check_mat_close(P * P, P, 1e-9, "idempotent");
                   check_mat_close(P.transpose(), P, 1e-9, "symmetric");
                   check_close(P.trace(), static_cast<double>(r), 1e-9, "trace = rank");
                   check_true((P * x).norm() <= x.norm() + 1e-9, "contraction");
                   Mat C = Mat::Identity(m, m) - P;
                   check_mat_close(C * P, Mat::Zero(m, m), 1e-9, "complementary");
                   check_mat_close(C * C, C, 1e-9, "complement idempotent");
                   return {"trace=" + fmt(P.trace()), "Eigen projector checks"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   fields["mode"] = "matrix";
                   fields["basis"] = harness::mat_csv(M.transpose());
                   harness::cjson exp = harness::cjson::object();
                   exp["P"] = harness::mat_json(P);
                   return harness::make_problem_contract("D8.3_projection_matrices", harness::topic_problem("linalg.projection", fields), exp.dump(), "named_values", 1e-6, 1e-6);
               
               });
    });

    // D8.4 Graph Laplacian and matrix-tree theorem: 15
    harness::lazy_loop("linear_algebra", 15, [=](int i) mutable {
        Rng rng = rng_for("la-d8-4-" + std::to_string(i));
        int n = 4 + (i % 3);
        Mat A = Mat::Zero(n, n);
        for (int v = 0; v + 1 < n; ++v) { A(v, v + 1) = A(v + 1, v) = 1.0; }
        for (int e = 0; e < n; ++e) {
            int u = rng.uniform_int(0, n - 2);
            A(u, u + 1) = A(u + 1, u) = 1.0;
        }
        for (int u = 0; u < n; ++u)
            for (int v = u + 2; v < n; ++v)
                if (i % 2 == 0 && (u + v + i) % 3 == 0) A(u, v) = A(v, u) = 1.0;
        Vec deg = A.rowwise().sum();
        Mat L = -A;
        L.diagonal() += deg;
        ad.add("D8.4_graph_laplacian_matrix_tree", "advanced",
               "Build graph Laplacian and verify matrix-tree theorem via cofactor",
               "n=" + std::to_string(n) + " connected graph",
               "L symmetric PSD, row sums 0, one zero eigenvalue; cofactor = trees = prod(nonzero ev)/n",
               "Eigen SelfAdjointEigenSolver + cofactor determinant",
               [=]() -> Outcome {
                   check_mat_close(L, L.transpose(), 1e-12, "symmetric");
                   check_mat_close(L * Vec::Ones(n), Vec::Zero(n), 1e-10, "row sums zero");
                   Eigen::SelfAdjointEigenSolver<Mat> es(L);
                   Vec ev = es.eigenvalues();
                   check_true(ev.minCoeff() > -1e-8, "positive semidefinite");
                   check_close(ev(0), 0.0, 1e-8, "first eigenvalue zero");
                   check_true(ev(1) > 1e-8, "connected graph single zero eigenvalue");
                   Mat minor = L.bottomRightCorner(n - 1, n - 1);
                   double tau_cofactor = std::fabs(minor.determinant());
                   double prod = 1.0;
                   for (int k = 1; k < n; ++k) prod *= ev(k);
                   double tau_eig = prod / n;
                   check_rel(tau_cofactor, tau_eig, 1e-6, 1e-6, "Kirchhoff matrix-tree equality");
                   check_true(tau_cofactor > 0.5, "positive spanning tree count");
                   return {"trees=" + fmt(tau_cofactor), "Eigen Laplacian + cofactor"};
               },
               [=]() -> harness::ProblemContract {
                   harness::cjson fields = harness::cjson::object();
                   fields["nodes"] = std::to_string(n);
                   std::string edges;
                   for (int u = 0; u < n; ++u)
                       for (int v = u + 1; v < n; ++v)
                           if (A(u, v) != 0.0) {
                               if (!edges.empty()) edges += ", ";
                               edges += std::to_string(u + 1) + "-" + std::to_string(v + 1);
                           }
                   fields["edges"] = edges;
                   fields["laplacian"] = "1";
                   double tau = std::fabs(L.bottomRightCorner(n - 1, n - 1).determinant());
                   harness::cjson exp = harness::cjson::object();
                   exp["spanning_trees"] = harness::jsafe_num(tau);
                   exp["L"] = harness::mat_json(L);
                   return harness::make_problem_contract("D8.4_graph_laplacian_matrix_tree", harness::topic_problem("linalg.graph", fields), exp.dump(), "named_values", 1e-6, 1e-6);
               
               });
    });
}

} // namespace

void register_la_d7d8() {
    register_D7();
    register_D8();
}
