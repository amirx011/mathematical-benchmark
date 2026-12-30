// SPDX-License-Identifier: GPL-3.0-or-later
// Mathematics-driven linear algebra tests that go beyond the built-in kernel:
// complex systems, complex decompositions, matrix functions, Sylvester/Lyapunov
// equations, sparse/iterative solvers, tensor identities and defective matrices.
#include "la_common.hpp"

#include <Eigen/Sparse>
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <type_traits>

using namespace la;

namespace {

using harness::cjson;

// ---------------------------------------------------------------------------
// Clean formatting and local oracle helpers for live-core contracts
// ---------------------------------------------------------------------------
std::string laext_num(double x) {
    if (std::abs(x) < 1e-13) x = 0.0;
    std::ostringstream os;
    os << std::setprecision(15) << x;
    std::string s = os.str();
    if (s == "-0") s = "0";
    return s;
}

std::string laext_fmtz(const Cplx& z) {
    double a = z.real(), b = z.imag();
    if (std::abs(a) < 1e-13) a = 0.0;
    if (std::abs(b) < 1e-13) b = 0.0;
    if (b == 0.0) return laext_num(a);
    if (a == 0.0) {
        if (b == 1.0) return "i";
        if (b == -1.0) return "-i";
        return laext_num(b) + "*i";
    }
    if (b > 0.0) return laext_num(a) + "+" + laext_num(b) + "*i";
    return laext_num(a) + laext_num(b) + "*i";
}

std::string laext_cmat_csv(const CMat& A) {
    std::ostringstream os;
    for (int r = 0; r < A.rows(); ++r) {
        if (r) os << "; ";
        for (int c = 0; c < A.cols(); ++c) {
            if (c) os << ", ";
            os << laext_fmtz(A(r, c));
        }
    }
    return os.str();
}

std::string laext_cvec_csv(const CVec& v) {
    std::ostringstream os;
    for (int r = 0; r < v.size(); ++r) {
        if (r) os << ", ";
        os << laext_fmtz(v(r));
    }
    return os.str();
}

std::string laext_rmat_csv(const Mat& A) {
    std::ostringstream os;
    for (int r = 0; r < A.rows(); ++r) {
        if (r) os << "; ";
        for (int c = 0; c < A.cols(); ++c) {
            if (c) os << ", ";
            os << laext_num(A(r, c));
        }
    }
    return os.str();
}

std::string laext_rvec_csv(const Vec& v) {
    std::ostringstream os;
    for (int r = 0; r < v.size(); ++r) {
        if (r) os << ", ";
        os << laext_num(v(r));
    }
    return os.str();
}

std::string laext_sparse_real_rows(int n) {
    std::ostringstream os;
    bool first = true;
    auto row = [&](int r, int c, double v) {
        if (!first) os << "\n";
        first = false;
        os << r << " " << c << " " << laext_num(v);
    };
    for (int r = 0; r < n; ++r) {
        row(r + 1, r + 1, 4.0);
        if (r + 1 < n) {
            row(r + 1, r + 2, -1.0);
            row(r + 2, r + 1, -1.0);
        }
    }
    return os.str();
}

std::string laext_sparse_complex_rows(int n, int mod3) {
    std::ostringstream os;
    bool first = true;
    auto row = [&](int r, int c, const Cplx& v) {
        if (!first) os << "\n";
        first = false;
        os << r << " " << c << " " << laext_fmtz(v);
    };
    const double diag = 4.0 + 0.1 * (mod3 % 3);
    for (int r = 0; r < n; ++r) {
        row(r + 1, r + 1, Cplx(diag, 0.0));
        if (r + 1 < n) {
            row(r + 1, r + 2, Cplx(-1.0, 0.25));
            row(r + 2, r + 1, Cplx(-1.0, -0.25));
        }
    }
    return os.str();
}

template <typename Derived>
cjson laext_pairvec_json(const Eigen::MatrixBase<Derived>& v) {
    cjson a = cjson::array();
    for (int i = 0; i < v.size(); ++i) {
        cjson cell = cjson::array();
        if constexpr (std::is_same<typename Derived::Scalar, Cplx>::value) {
            Cplx z = v(i);
            cell.push_back(harness::jsafe_num(z.real()));
            cell.push_back(harness::jsafe_num(z.imag()));
        } else {
            cell.push_back(harness::jsafe_num(static_cast<double>(v(i))));
            cell.push_back(0.0);
        }
        a.push_back(cell);
    }
    return a;
}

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

void register_la_ext() {
    register_ext_complex_systems();
    register_ext_complex_decompositions();
    register_ext_hermitian_unitary();
    register_ext_matrix_functions();
    register_ext_matrix_equations();
    register_ext_sparse_iterative();
    register_ext_tensor_algebra();
    register_ext_jordan_defective();
}
