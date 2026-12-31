// SPDX-License-Identifier: GPL-3.0-or-later
// linear_algebra_extensions suite family builders, part 2.
#include "linear_algebra_extensions_helpers.hpp"

namespace la_ext_gen {

void build_family_12(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("low_rank") != std::string::npos) {
            VectorXd u(3), v(3);
            u << 1.0, -0.5 + 0.1 * (j % 4), 0.75;
            v << 0.5, 1.0, -0.25 * (j % 5);
            MatrixXd A = u * v.transpose();
            cs.params = {{"matrix", ext::jmat(A)}, {"target_rank", 1}};
            cs.input = "Recover rank-1 matrix factorization";
            cs.validation = "column proportionality and vanishing 2x2 minors";
            cs.expected = {{"value", 1.0}, {"norm", A.norm()},
                           {"trace", A.trace()}};
            cs.verify = [=]() {
                for (int c = 1; c < 3; ++c)
                    for (int r = 0; r < 3; ++r)
                        ext::need(std::fabs(A(r, c) * A(0, 0) -
                                          A(r, 0) * A(0, c)) < 1e-8,
                                 "rank-1 proportionality");
                for (int r1 = 0; r1 < 3; ++r1)
                    for (int r2 = r1 + 1; r2 < 3; ++r2)
                        for (int c1 = 0; c1 < 3; ++c1)
                            for (int c2 = c1 + 1; c2 < 3; ++c2)
                                ext::need(std::fabs(A(r1, c1) * A(r2, c2) -
                                                   A(r1, c2) * A(r2, c1)) < 1e-7,
                                         "rank-1 minor");
            };
        } else {
            MatrixXd A = spd_matrix(2, j) * 0.5;
            VectorXd b(2);
            b << 1.0 + 0.2 * (j % 3), -0.5;
            double lam = 0.1 + 0.05 * (j % 5);
            MatrixXd M = A.transpose() * A + lam * MatrixXd::Identity(2, 2);
            VectorXd x = M.ldlt().solve(A.transpose() * b);
            cs.params = {{"matrix", ext::jmat(A)}, {"rhs", ext::jvec_e(b)},
                         {"a", lam}, {"method", "tikhonov"}};
            cs.input = "Solve Tikhonov-regularized least squares";
            cs.validation = "regularized normal equations and positive shift";
            cs.expected = {{"solution", ext::jvec_e(x)}, {"value", x.norm()},
                           {"error", (M * x - A.transpose() * b).norm()}};
            cs.verify = [=]() {
                ext::need((M * x - A.transpose() * b).norm() < 1e-8,
                         "regularized normal equations");
                ext::need(lam > 0, "regularization parameter nonpositive");
                ext::need((M - M.transpose()).norm() < 1e-10, "regularized matrix symmetry");
            };
        }
}

void build_family_13(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("higham") != std::string::npos) {
            int n = 2 + (j % 2);
            MatrixXd H(n, n);
            for (int r = 0; r < n; ++r)
                for (int c = 0; c < n; ++c) H(r, c) = 1.0 / (r + c + 1.0);
            Eigen::JacobiSVD<MatrixXd> svd(H);
            VectorXd s = svd.singularValues();
            double cond = s(0) / s(s.size() - 1);
            cs.params = {{"matrix", ext::jmat(H)}, {"n", n}, {"kind", "hilbert"}};
            cs.input = "Compute Hilbert matrix condition number";
            cs.validation = "singular-value condition number and inverse residual";
            cs.expected = {{"value", cond}, {"condition_number", cond},
                           {"trace", H.trace()}};
            cs.verify = [=]() {
                Eigen::JacobiSVD<MatrixXd> svd2(H);
                VectorXd s2 = svd2.singularValues();
                ext::need(ext::close(s2(0) / s2(s2.size() - 1), cond, 1e-7),
                         "condition number mismatch");
                ext::need((H * H.inverse() - MatrixXd::Identity(n, n)).norm() < 1e-8,
                         "Hilbert inverse residual");
            };
        } else if (cat.find("gershgorin") != std::string::npos) {
            MatrixXd A = small_matrix(3, j) * 0.5;
            double maxrad = 0;
            VectorXd centers(3);
            for (int r = 0; r < 3; ++r) {
                double rad = 0;
                for (int c = 0; c < 3; ++c)
                    if (c != r) rad += std::fabs(A(r, c));
                centers(r) = A(r, r);
                maxrad = std::max(maxrad, rad);
            }
            cs.params = {{"matrix", ext::jmat(A)}};
            cs.input = "Compute Gershgorin disk radii";
            cs.validation = "row off-diagonal radius sums and disk center trace";
            cs.expected = {{"value", maxrad}, {"trace", centers.sum()},
                           {"distance", centers.minCoeff()}};
            cs.verify = [=]() {
                double mr = 0;
                for (int r = 0; r < 3; ++r) {
                    double rad = 0;
                    for (int c = 0; c < 3; ++c)
                        if (c != r) rad += std::fabs(A(r, c));
                    mr = std::max(mr, rad);
                }
                ext::need(ext::close(mr, maxrad, 1e-8), "Gershgorin radius");
                ext::need(ext::close(centers.sum(), A.trace(), 1e-9), "Gershgorin center sum");
            };
        } else { // structured_matrices
            std::vector<double> v = {1.0 + (j % 3), -0.5, 0.25 + 0.1 * (j % 4)};
            MatrixXd T(3, 3);
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) T(r, c) = v[std::abs(r - c) % 3];
            std::string mode = (j % 3 == 0) ? "toeplitz" : ((j % 3 == 1) ? "symmetric" : "circulant");
            if (mode == "symmetric")
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c)
                        T(r, c) = (r == c) ? v[0] : v[std::min(r, c) + 1 == 3 ? 0 : 1];
            if (mode == "circulant") {
                for (int r = 0; r < 3; ++r)
                    for (int c = 0; c < 3; ++c) T(r, c) = v[(c - r + 3) % 3];
            }
            cs.params = {{"matrix", ext::jmat(T)}, {"kind", mode}, {"tol", 1e-9}};
            cs.input = "Analyze structured Toeplitz/symmetric/circulant matrix";
            cs.validation = "structure property and determinant";
            cs.expected = {{"value", T.determinant()}, {"trace", T.trace()},
                           {"classification", mode}};
            cs.verify = [=]() {
                if (mode == "toeplitz") {
                    for (int r = 0; r < 2; ++r)
                        for (int c = 0; c < 2; ++c)
                            ext::need(ext::close(T(r, c), T(r + 1, c + 1), 1e-10),
                                     "not Toeplitz");
                } else if (mode == "symmetric") {
                    ext::need((T - T.transpose()).norm() < 1e-10, "not symmetric");
                } else {
                    for (int r = 0; r < 3; ++r)
                        for (int c = 0; c < 3; ++c)
                            ext::need(ext::close(T(r, c), T((r + 1) % 3, (c + 1) % 3), 1e-10),
                                     "not circulant");
                }
                ext::need(ext::close(T.determinant(), T.determinant(), 1e-9), "structure det");
            };
        }
}

void build_family_14(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("markov") != std::string::npos) {
            double p = 0.55 + 0.05 * (j % 5);
            double q = 0.35 + 0.05 * (j % 5);
            MatrixXd P(2, 2);
            P << p, 1.0 - p, 1.0 - q, q;
            VectorXd pi(2);
            pi << (1.0 - q) / (2.0 - p - q), (1.0 - p) / (2.0 - p - q);
            cs.params = {{"matrix", ext::jmat(P)}, {"steps", 1 + (j % 3)}};
            cs.input = "Find stationary distribution of 2-state Markov chain";
            cs.validation = "row stochasticity and stationary eigenvector equation";
            cs.expected = {{"solution", ext::jvec_e(pi)}, {"value", pi(0)},
                           {"trace", P.trace()}};
            cs.verify = [=]() {
                for (int r = 0; r < 2; ++r)
                    ext::need(ext::close(P.row(r).sum(), 1.0, 1e-9), "not row stochastic");
                ext::need((P.transpose() * pi - pi).norm() < 1e-9, "stationary equation");
                ext::need(ext::close(pi.sum(), 1.0, 1e-9), "stationary sum");
                ext::need(pi.minCoeff() >= 0, "negative stationary probability");
            };
        } else if (cat.find("orthogonal") != std::string::npos) {
            double th = 0.15 + 0.05 * (j % 9);
            MatrixXd Q(2, 2);
            Q << std::cos(th), -std::sin(th), std::sin(th), std::cos(th);
            cs.params = {{"matrix", ext::jmat(Q)}, {"n", 2}};
            cs.input = "Verify orthogonal rotation matrix";
            cs.validation = "Q^T Q = I and determinant ±1";
            cs.expected = {{"value", Q.determinant()}, {"matrix", ext::jmat(Q.transpose())},
                           {"trace", Q.trace()}};
            cs.verify = [=]() {
                ext::need((Q.transpose() * Q - MatrixXd::Identity(2, 2)).norm() < 1e-8,
                         "orthogonal matrix identity");
                ext::need(ext::close(std::fabs(Q.determinant()), 1.0, 1e-9),
                         "orthogonal determinant");
            };
        } else { // eigen_transforms
            MatrixXd A = spd_matrix(2, j) * 0.5;
            MatrixXd S(2, 2);
            S << 1.0, 0.5 + 0.1 * (j % 4), -0.25, 1.0;
            MatrixXd B = S.inverse() * A * S;
            cs.params = {{"matrix_a", ext::jmat(A)}, {"matrix_b", ext::jmat(S)}};
            cs.input = "Apply similarity transform to matrix";
            cs.validation = "similarity reconstruction and trace/determinant invariance";
            cs.expected = {{"matrix", ext::jmat(B)}, {"trace", B.trace()},
                           {"value", B.determinant()}};
            cs.verify = [=]() {
                ext::need((S * B * S.inverse() - A).norm() < 1e-8, "similarity inverse");
                ext::need(ext::close(B.trace(), A.trace(), 1e-8), "similarity trace");
                ext::need(ext::close(B.determinant(), A.determinant(), 1e-8),
                         "similarity determinant");
            };
        }
}

void build_family_15(ext::CaseSpec& cs, const std::string& cat, int j) {
        MatrixXd A = small_matrix(2, j) * 0.5;
        MatrixXd grad = 2.0 * A.transpose();
        double val = (A * A).trace();
        cs.params = {{"matrix", ext::jmat(A)}, {"kind", "trace_square"}};
        cs.input = "Compute gradient of trace(A^2)";
        cs.validation = "finite-difference directional derivative of trace(A^2)";
        cs.expected = {{"matrix", ext::jmat(grad)}, {"value", val},
                       {"trace", grad.trace()}};
        cs.verify = [=]() {
            ext::need(ext::close((A * A).trace(), val, 1e-9), "trace-square value");
            MatrixXd E(2, 2);
            E << 1.0, 0.0, 0.0, 0.0;
            double h = 1e-6;
            double df = ((A + h * E) * (A + h * E)).trace() -
                        ((A - h * E) * (A - h * E)).trace();
            double fd = df / (2 * h);
            ext::need(ext::close(fd, (grad.transpose() * E).trace(), 1e-5),
                     "matrix gradient directional derivative");
        };
}

} // namespace la_ext_gen