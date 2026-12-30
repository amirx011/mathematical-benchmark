// SPDX-License-Identifier: GPL-3.0-or-later
#include "la_common.hpp"

using namespace la;

namespace {

mpq_class mpq_from(long long n, long long d = 1) {
    mpq_class q(static_cast<long>(n));
    q /= static_cast<long>(d);
    return q;
}

double mpq_to_double(const mpq_class& q) {
    return q.get_num().get_d() / q.get_den().get_d();
}

mpfr100 mpfr_from_q(const mpq_class& q) {
    return mpfr100(q.get_num().get_str().c_str()) / mpfr100(q.get_den().get_str().c_str());
}

void mpfr_expect_close(const mpfr100& a, const mpfr100& b, const std::string& msg) {
    mpfr100 diff = boost::multiprecision::abs(a - b);
    mpfr100 scale = mpfr100(1) + boost::multiprecision::abs(a) + boost::multiprecision::abs(b);
    if (diff > mpfr100("1e-75") * scale) {
        throw ValidationError(msg + ": MPFR high precision residual too large");
    }
}

std::string rat_frac(long long p, long long q) {
    if (q < 0) { p = -p; q = -q; }
    if (p == 0) return "0";
    long long g = std::gcd(std::llabs(p), q);
    p /= g;
    q /= g;
    if (q == 1) return std::to_string(p);
    return std::to_string(p) + "/" + std::to_string(q);
}

std::string sparse_text_from_dense(const Mat& A) {
    std::ostringstream os;
    for (int r = 0; r < A.rows(); ++r) {
        for (int c = 0; c < A.cols(); ++c) {
            double v = static_cast<double>(A(r, c));
            if (std::fabs(v) > 1e-15) {
                os << (r + 1) << " " << (c + 1) << " "
                   << harness::num_str(v, 17) << "\n";
            }
        }
    }
    return os.str();
}

// D5: Norms, conditioning and iterative solvers (90 tests)
void register_D5() {
    Adder ad(600);

    // D5.1 Vector norm equivalence: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d5-1-" + std::to_string(i));
        int n = 3 + (i % 5);
        Vec x(n);
        for (int k = 0; k < n; ++k) x(k) = rng.uniform_int(-4, 4) + 0.25 * (k % 2);
        if (x.norm() < 1e-9) x(0) = 1.0;
        ad.add("D5.1_vector_norm_equivalence", "easy",
               "Compute 1, 2 and max-abs norms and verify equivalence inequalities",
               "n=" + std::to_string(n) + " random vector",
               "||x||_max <= ||x||_2 <= sqrt(n)||x||_max and ||x||_1 <= n||x||_max",
               "Eigen lpNorm<1>, norm(), cwiseAbs().maxCoeff()",
               [=]() -> Outcome {
                   double l1 = x.lpNorm<1>();
                   double l2 = x.norm();
                   double linf = x.cwiseAbs().maxCoeff();
                   check_true(linf <= l2 + 1e-12, "inf <= 2");
                   check_true(l2 <= std::sqrt(static_cast<double>(n)) * linf + 1e-12, "2 <= sqrt(n) inf");
                   check_true(l2 <= l1 + 1e-12, "2 <= 1");
                   check_true(l1 <= n * l2 + 1e-12, "1 <= n 2");
                   check_true(l1 <= n * linf + 1e-12, "1 <= n inf");
                   check_rel(l2 * l2, x.squaredNorm(), 1e-12, 1e-12, "squaredNorm = norm^2");
                   return {"l1=" + fmt(l1) + ", l2=" + fmt(l2) + ", linf=" + fmt(linf), "Eigen norms"};
               },
               [=]() -> harness::ProblemContract {
                   double l1 = x.lpNorm<1>();
                   double l2 = x.norm();
                   double linf = x.cwiseAbs().maxCoeff();
                   auto req = harness::topic_problem("linalg.numeric_norm", {{"matrix", harness::mat_csv(x.transpose(), 17)}});
                   harness::cjson exp = {
                       {"norm_1", l1}, {"norm_inf", linf},
                       {"norm_F", l2}, {"norm_2", l2}};
                   return harness::make_problem_contract("D5.1_vector_norm_equivalence", req, exp.dump(), "named_values", 1e-5, 1e-5);
               });
    });

    // D5.2 Condition numbers: 25
    harness::lazy_loop("linear_algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("la-d5-2-" + std::to_string(i));
        int n = 2 + (i % 4);
        Mat A = rand_invertible(rng, n);
        double c = 1.0 + 0.5 * (i % 4);
        ad.add("D5.2_condition_numbers", "intermediate",
               "Compute 2-norm condition number via SVD and verify invariance properties",
               "n=" + std::to_string(n) + ", scale=" + fmt(c),
               "cond(A)=cond(A^{-1})=cond(A^T)=cond(cA); cond(I)=1",
               "Eigen JacobiSVD singular value ratio + matrix norm product",
               [=]() -> Outcome {
                   Eigen::JacobiSVD<Mat> svd(A);
                   Vec s = svd.singularValues();
                   double cond = s(0) / s(n - 1);
                   Eigen::JacobiSVD<Mat> svd_inv(A.inverse());
                   Vec si = svd_inv.singularValues();
                   check_rel(s(0) * si(0), cond, 1e-6, 1e-6, "norm product = cond2");
                   check_rel(si(0) / si(n - 1), cond, 1e-6, 1e-6, "cond(A^{-1}) = cond(A)");
                   Eigen::JacobiSVD<Mat> svd_t(A.transpose());
                   Vec st = svd_t.singularValues();
                   check_rel(st(0) / st(n - 1), cond, 1e-8, 1e-8, "cond(A^T) = cond(A)");
                   Eigen::JacobiSVD<Mat> svd_c(c * A);
                   Vec sc = svd_c.singularValues();
                   check_rel(sc(0) / sc(n - 1), cond, 1e-8, 1e-8, "cond invariant under scaling");
                   return {"cond2=" + fmt(cond), "Eigen SVD conditioning"};
               },
               [=]() -> harness::ProblemContract {
                   Eigen::JacobiSVD<Mat> svd(A);
                   Vec s = svd.singularValues();
                   double cond = s(0) / s(n - 1);
                   double n1 = 0.0, ninf = 0.0;
                   for (int j = 0; j < n; ++j) {
                       double sum = 0.0;
                       for (int i = 0; i < n; ++i) sum += std::fabs(A(i, j));
                       n1 = std::max(n1, sum);
                   }
                   for (int i = 0; i < n; ++i) {
                       double sum = 0.0;
                       for (int j = 0; j < n; ++j) sum += std::fabs(A(i, j));
                       ninf = std::max(ninf, sum);
                   }
                   auto req = harness::topic_problem("linalg.numeric_norm", {{"matrix", harness::mat_csv(A, 17)}});
                   harness::cjson exp = {
                       {"norm_1", n1}, {"norm_inf", ninf},
                       {"norm_F", A.norm()}, {"norm_2", s(0)},
                       {"cond_2", cond}};
                   return harness::make_problem_contract("D5.2_condition_numbers", req, exp.dump(), "named_values", 1e-5, 1e-5);
               });
    });

    // D5.3 Conjugate gradient on SPD sparse systems: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d5-3-" + std::to_string(i));
        int n = 8 + 2 * (i % 6);
        Mat dense = Mat::Zero(n, n);
        for (int r = 0; r < n; ++r) {
            dense(r, r) = 4.0 + 0.2 * (r % 3);
            if (r > 0) dense(r, r - 1) = -1.0;
            if (r + 1 < n) dense(r, r + 1) = -1.0;
        }
        Eigen::SparseMatrix<double> A(n, n);
        std::vector<Eigen::Triplet<double>> trip;
        for (int r = 0; r < n; ++r)
            for (int cc = 0; cc < n; ++cc)
                if (dense(r, cc) != 0.0) trip.emplace_back(r, cc, dense(r, cc));
        A.setFromTriplets(trip.begin(), trip.end());
        Vec b = ml::random_vec(rng, n, -2, 2);
        ad.add("D5.3_conjugate_gradient_sparse", "intermediate",
               "Solve SPD sparse tridiagonal system with Eigen ConjugateGradient",
               "n=" + std::to_string(n) + " SPD tridiagonal",
               "iterative solution matches dense solve within tolerance",
               "Eigen ConjugateGradient<SparseMatrix> vs dense PartialPivLU",
               [=]() -> Outcome {
                   Eigen::ConjugateGradient<Eigen::SparseMatrix<double>> cg;
                   cg.setTolerance(1e-12);
                   cg.setMaxIterations(2000);
                   cg.compute(A);
                   Vec x = cg.solve(b);
                   check_true(cg.info() == Eigen::Success, "CG convergence");
                   Vec xd = dense.partialPivLu().solve(b);
                   check_true((x - xd).norm() < 1e-8 * (1 + xd.norm()), "CG vs dense");
                   check_true((dense * x - b).norm() < 1e-8 * (1 + b.norm()), "CG residual");
                   check_true(cg.iterations() > 0 && cg.iterations() < 2000, "iteration count sane");
                   return {"iters=" + std::to_string(cg.iterations()), "Eigen ConjugateGradient"};
               },
               [=]() -> harness::ProblemContract {
                   Vec xd = dense.partialPivLu().solve(b);
                   auto req = harness::topic_problem("linalg.sparse_solve", {{"matrix", sparse_text_from_dense(dense)},
                        {"rhs", harness::vec_csv(b, 17)},
                        {"method", "cg"}, {"tol", 1e-12}, {"max_iter", 2000}});
                   harness::cjson exp = {{"x", harness::vec_json(xd)}};
                   return harness::make_problem_contract("D5.3_conjugate_gradient_sparse", req, exp.dump(), "named_values", 1e-4, 1e-4);
               });
    });

    // D5.4 Backward error and perturbation bounds: 25
    harness::lazy_loop("linear_algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("la-d5-4-" + std::to_string(i));
        int n = 2 + (i % 3);
        Mat A = rand_invertible(rng, n);
        Vec b = ml::random_vec(rng, n);
        Vec delta = ml::random_vec(rng, n, -1, 1);
        double eps = 1e-6;
        ad.add("D5.4_backward_error_perturbation", "advanced",
               "Check residual bound and sensitivity of solution to RHS perturbation",
               "n=" + std::to_string(n) + ", ||delta b|| perturbation 1e-6",
               "||dx|| <= ||A^{-1}|| ||db|| and small relative residual",
               "Eigen inverse norms + residual perturbation checks",
               [=]() -> Outcome {
                   Vec x = A.fullPivLu().solve(b);
                   Vec r = A * x - b;
                   double bnorm = b.norm() + 1e-12;
                   double backward = r.norm() / (A.norm() * x.norm() + bnorm);
                   check_true(backward < 1e-12, "backward error too large");
                   Vec dx = A.inverse() * (eps * delta);
                   double bound = A.inverse().norm() * (eps * delta).norm();
                   check_true(dx.norm() <= bound * (1 + 1e-9) + 1e-12, "perturbation bound");
                   Vec xp = A.fullPivLu().solve(b + eps * delta);
                   check_true((xp - (x + dx)).norm() < 1e-8 * (1 + x.norm()), "linearity of solve");
                   Vec res2 = A * x - b;
                   check_true(res2.norm() <= 1e-9 * (A.norm() * x.norm() + b.norm()), "residual bound");
                   return {"backward=" + fmt(backward), "Eigen residual + perturbation bounds"};
               },
               [=]() -> harness::ProblemContract {
                   Vec x = A.fullPivLu().solve(b);
                   Eigen::JacobiSVD<Mat> svd(A);
                   Vec s = svd.singularValues();
                   double cond = s(0) / s(n - 1);
                   auto req = harness::topic_problem("linalg.perturbation", {{"matrix", harness::mat_csv(A, 17)},
                        {"rhs", harness::vec_csv(b, 17)}});
                   harness::cjson exp = {
                       {"x", harness::vec_json(x)},
                       {"condition_number", cond},
                       {"backward_error", 0.0}};
                   return harness::make_problem_contract("D5.4_backward_error_perturbation", req, exp.dump(), "named_values", 1e-4, 1e-4);
               });
    });
}

// D6: Exact rational arithmetic and high-precision linear algebra (130 tests)
void register_D6() {
    Adder ad(690);

    // D6.1 GMP rational arithmetic: 25
    harness::lazy_loop("linear_algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("la-d6-1-" + std::to_string(i));
        long long a = rng.uniform_int(-9, 9), b = rng.uniform_int(1, 9);
        long long c = rng.uniform_int(-9, 9), d = rng.uniform_int(1, 9);
        if (a == 0) a = 1;
        if (c == 0) c = 1;
        ad.add("D6.1_gmp_rational_arithmetic", "exact",
               "Verify GMP rational addition, multiplication, reduction and comparison",
               "a=" + std::to_string(a) + "/" + std::to_string(b) + ", c=" +
                   std::to_string(c) + "/" + std::to_string(d),
               "canonical fractions satisfy field axioms",
               "GMP mpq_class + mpz_gcd reduction check",
               [=]() -> Outcome {
                   mpq_class q1 = mpq_from(a, b);
                   mpq_class q2 = mpq_from(c, d);
                   check_true(q1.get_den() > 0, "positive denominator");
                   mpz_class g;
                   mpz_gcd(g.get_mpz_t(), q1.get_num().get_mpz_t(), q1.get_den().get_mpz_t());
                   check_true(g == 1, "fraction reduced");
                   mpq_class sum = q1 + q2;
                   mpq_class expected_sum = mpq_from(a * d + c * b, b * d);
                   check_true(sum == expected_sum, "addition exact");
                   mpq_class prod = q1 * q2;
                   check_true(prod == mpq_from(a * c, b * d), "multiplication exact");
                   if (c != 0) {
                       mpq_class ratio = q1 / q2;
                       check_true(ratio * q2 == q1, "division inverse");
                   }
                   mpq_class diff = q1 - q1;
                   check_true(diff == 0, "additive inverse");
                   mpq_class one = q1 * (mpq_from(b, a));
                   check_true(one == 1, "multiplicative inverse");
                   check_true((q1 < q2) == (a * d < c * b), "comparison order");
                   return {"sum=" + ml::fraction_str(sum), "GMP mpq_class"};
               },
               [=]() -> harness::ProblemContract {
                   std::string mat = rat_frac(a, b) + ", 0; 0, " + rat_frac(c, d);
                   auto req = harness::topic_problem("linalg.det", {{"matrix", mat}});
                   mpq_class prod = mpq_from(a, b) * mpq_from(c, d);
                   harness::cjson exp = {{"det(A)", ml::fraction_str(prod)}};
                   return harness::make_problem_contract("D6.1_gmp_rational_arithmetic", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // D6.2 Exact determinant formulas: 25
    harness::lazy_loop("linear_algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("la-d6-2-" + std::to_string(i));
        if (i < 15) {
            long long a = rng.uniform_int(-5, 5), b = rng.uniform_int(-5, 5);
            long long c = rng.uniform_int(-5, 5), d = rng.uniform_int(-5, 5);
            long long den = 1 + (i % 3);
            ad.add("D6.2_exact_determinant", "exact",
                   "Compute 2x2 determinant exactly with GMP rationals and cross-check Eigen",
                   "2x2 rational matrix denominator " + std::to_string(den),
                   "det = ad-bc matches double determinant",
                   "GMP mpq_class + Eigen determinant comparison",
                   [=]() -> Outcome {
                       Mat A(2, 2);
                       A << a, b, c, d;
                       A /= static_cast<double>(den);
                       mpq_class det = mpq_from(a, den) * mpq_from(d, den) - mpq_from(b, den) * mpq_from(c, den);
                       double det_double = mpq_to_double(det);
                       check_rel(A.determinant(), det_double, 1e-10, 1e-12, "2x2 determinant match");
                       // Swap rows negates determinant.
                       Mat B = A;
                       B.row(0).swap(B.row(1));
                       check_close(B.determinant(), -A.determinant(), 1e-10, "row swap sign");
                       return {"det=" + ml::fraction_str(det), "GMP + Eigen determinant"};
                   },
                   [=]() -> harness::ProblemContract {
                       std::string mat = rat_frac(a, den) + ", " + rat_frac(b, den) +
                                         "; " + rat_frac(c, den) + ", " +
                                         rat_frac(d, den);
                       auto req = harness::topic_problem("linalg.det", {{"matrix", mat}});
                       mpq_class det = mpq_from(a, den) * mpq_from(d, den) -
                                       mpq_from(b, den) * mpq_from(c, den);
                       harness::cjson exp = {{"det(A)", ml::fraction_str(det)}};
                       return harness::make_problem_contract("D6.2_exact_determinant", req, exp.dump(), "named_values", 1e-9, 1e-9);
                   });
        } else {
            long long m[3][3];
            for (int r = 0; r < 3; ++r)
                for (int cc = 0; cc < 3; ++cc) m[r][cc] = rng.uniform_int(-3, 3);
            Mat A(3, 3);
            for (int r = 0; r < 3; ++r)
                for (int cc = 0; cc < 3; ++cc) A(r, cc) = static_cast<double>(m[r][cc]);
            long long det_int = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                              - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                              + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
            ad.add("D6.2_exact_determinant", "exact",
                   "Compute 3x3 determinant exactly via Sarrus with GMP and cross-check Eigen",
                   "3x3 integer matrix", "cofactor expansion matches Eigen determinant",
                   "GMP mpq_class cofactor expansion + Eigen determinant",
                   [=]() -> Outcome {
                       mpq_class d = 0;
                       for (int r = 0; r < 3; ++r)
                           for (int cc = 0; cc < 3; ++cc)
                               d += mpq_from(m[r][cc]);
                       (void)d;
                       mpq_class det = mpq_from(m[0][0]) * (mpq_from(m[1][1]) * mpq_from(m[2][2]) -
                                                           mpq_from(m[1][2]) * mpq_from(m[2][1]))
                                     - mpq_from(m[0][1]) * (mpq_from(m[1][0]) * mpq_from(m[2][2]) -
                                                           mpq_from(m[1][2]) * mpq_from(m[2][0]))
                                     + mpq_from(m[0][2]) * (mpq_from(m[1][0]) * mpq_from(m[2][1]) -
                                                           mpq_from(m[1][1]) * mpq_from(m[2][0]));
                       check_true(det == mpq_from(det_int), "exact cofactor value");
                       check_rel(A.determinant(), mpq_to_double(det), 1e-9, 1e-9, "Eigen determinant match");
                       check_rel(A.transpose().determinant(), mpq_to_double(det), 1e-9, 1e-9, "transpose det");
                       return {"det=" + ml::fraction_str(det), "GMP exact 3x3 + Eigen"};
                   },
                   [=]() -> harness::ProblemContract {
                       std::ostringstream os;
                       for (int r = 0; r < 3; ++r) {
                           if (r) os << "; ";
                           for (int cc = 0; cc < 3; ++cc) {
                               if (cc) os << ", ";
                               os << m[r][cc];
                           }
                       }
                       auto req = harness::topic_problem("linalg.det", {{"matrix", os.str()}});
                       harness::cjson exp = {{"det(A)", det_int}};
                       return harness::make_problem_contract("D6.2_exact_determinant", req, exp.dump(), "named_values", 1e-9, 1e-9);
                   });
        }
    });

    // D6.3 Exact linear systems by Cramer: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d6-3-" + std::to_string(i));
        if (i < 10) {
            long long a, b, c, d, det;
            do {
                a = rng.uniform_int(-4, 4);
                b = rng.uniform_int(-4, 4);
                c = rng.uniform_int(-4, 4);
                d = rng.uniform_int(-4, 4);
                det = a * d - b * c;
            } while (det == 0);
            long long rhs1 = rng.uniform_int(-5, 5), rhs2 = rng.uniform_int(-5, 5);
            ad.add("D6.3_exact_linear_system", "exact",
                   "Solve 2x2 integer system exactly by Cramer's rule with GMP",
                   "det=" + std::to_string(det), "A x = b holds exactly as rationals",
                   "GMP mpq_class Cramer formula + exact residual",
                   [=]() -> Outcome {
                       mpq_class D = mpq_from(det);
                       mpq_class x1 = (mpq_from(rhs1) * mpq_from(d) - mpq_from(b) * mpq_from(rhs2)) / D;
                       mpq_class x2 = (mpq_from(a) * mpq_from(rhs2) - mpq_from(rhs1) * mpq_from(c)) / D;
                       check_true(mpq_from(a) * x1 + mpq_from(b) * x2 == mpq_from(rhs1), "equation 1 exact");
                       check_true(mpq_from(c) * x1 + mpq_from(d) * x2 == mpq_from(rhs2), "equation 2 exact");
                       return {"x=(" + ml::fraction_str(x1) + "," + ml::fraction_str(x2) + ")",
                               "GMP Cramer exact"};
                   },
                   [=]() -> harness::ProblemContract {
                       Mat A(2, 2);
                       A << a, b, c, d;
                       Vec bv(2);
                       bv << rhs1, rhs2;
                       Vec x = A.fullPivLu().solve(bv);
                       auto req = harness::topic_problem("linalg.solve", {{"matrix", harness::mat_csv(A, 17)},
                            {"rhs", harness::vec_semicolon(bv, 17)}});
                       harness::cjson exp = {{"x", harness::vec_json(x)}};
                       return harness::make_problem_contract("D6.3_exact_linear_system", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else {
            long long m[3][3], rhs[3];
            long long diag = 0;
            do {
                for (int r = 0; r < 3; ++r) {
                    for (int cc = 0; cc < 3; ++cc) m[r][cc] = rng.uniform_int(-3, 3);
                    rhs[r] = rng.uniform_int(-4, 4);
                }
                diag = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                     - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                     + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
            } while (diag == 0);
            ad.add("D6.3_exact_linear_system", "exact",
                   "Solve 3x3 integer system exactly by Cramer's rule with GMP",
                   "3x3 integer matrix", "A x = b holds exactly",
                   "GMP mpq_class determinants + exact verification",
                   [=]() -> Outcome {
                       auto det3 = [](long long A[3][3]) {
                           mpq_class a00 = mpq_from(A[0][0]), a01 = mpq_from(A[0][1]), a02 = mpq_from(A[0][2]);
                           mpq_class a10 = mpq_from(A[1][0]), a11 = mpq_from(A[1][1]), a12 = mpq_from(A[1][2]);
                           mpq_class a20 = mpq_from(A[2][0]), a21 = mpq_from(A[2][1]), a22 = mpq_from(A[2][2]);
                           mpq_class m0 = a11 * a22;
                           m0 -= a12 * a21;
                           mpq_class m1 = a10 * a22;
                           m1 -= a12 * a20;
                           mpq_class m2 = a10 * a21;
                           m2 -= a11 * a20;
                           mpq_class t0 = a00 * m0;
                           mpq_class t1 = a01 * m1;
                           mpq_class t2 = a02 * m2;
                           mpq_class det = t0;
                           det -= t1;
                           det += t2;
                           return det;
                       };
                       long long Acopy[3][3];
                       for (int r = 0; r < 3; ++r) for (int cc = 0; cc < 3; ++cc) Acopy[r][cc] = m[r][cc];
                       mpq_class D = det3(Acopy);
                       mpq_class x[3];
                       for (int col = 0; col < 3; ++col) {
                           long long Mc[3][3];
                           for (int r = 0; r < 3; ++r)
                               for (int cc = 0; cc < 3; ++cc)
                                   Mc[r][cc] = (cc == col) ? rhs[r] : m[r][cc];
                           x[col] = det3(Mc) / D;
                       }
                       for (int r = 0; r < 3; ++r) {
                           mpq_class lhs = 0;
                           for (int cc = 0; cc < 3; ++cc) lhs += mpq_from(m[r][cc]) * x[cc];
                           check_true(lhs == mpq_from(rhs[r]), "3x3 exact residual");
                       }
                       return {"x0=" + ml::fraction_str(x[0]), "GMP Cramer 3x3 exact"};
                   },
                   [=]() -> harness::ProblemContract {
                       Mat A(3, 3);
                       Vec bv(3);
                       for (int r = 0; r < 3; ++r) {
                           bv(r) = static_cast<double>(rhs[r]);
                           for (int cc = 0; cc < 3; ++cc)
                               A(r, cc) = static_cast<double>(m[r][cc]);
                       }
                       Vec x = A.fullPivLu().solve(bv);
                       auto req = harness::topic_problem("linalg.solve", {{"matrix", harness::mat_csv(A, 17)},
                            {"rhs", harness::vec_semicolon(bv, 17)}});
                       harness::cjson exp = {{"x", harness::vec_json(x)}};
                       return harness::make_problem_contract("D6.3_exact_linear_system", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        }
    });

    // D6.4 GMP number theory: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        unsigned long a = 12 + 7 * i, b = 18 + 5 * i;
        unsigned long nfact = 5 + (i % 8);
        unsigned long nb = 8 + (i % 8), kb = 2 + (i % 4);
        ad.add("D6.4_gmp_number_theory", "exact",
               "Verify GMP gcd/lcm, primality, factorial and binomial identities",
               "a=" + std::to_string(a) + ", b=" + std::to_string(b),
               "gcd*lcm=a*b; n! = n (n-1)!; C(n,k) integral",
               "GMP mpz_gcd, mpz_lcm, mpz_fac_ui, mpz_bin_uiui, mpz_probab_prime_p",
               [=]() -> Outcome {
                   mpz_class A(a), B(b), g, l;
                   mpz_gcd(g.get_mpz_t(), A.get_mpz_t(), B.get_mpz_t());
                   mpz_lcm(l.get_mpz_t(), A.get_mpz_t(), B.get_mpz_t());
                   check_true(g * l == A * B, "gcd*lcm=a*b");
                   check_true(A % g == 0 && B % g == 0, "gcd divides");
                   mpz_class fact, fact_m1;
                   mpz_fac_ui(fact.get_mpz_t(), nfact);
                   mpz_fac_ui(fact_m1.get_mpz_t(), nfact - 1);
                   check_true(fact == mpz_class(nfact) * fact_m1, "factorial recurrence");
                   mpz_class binom;
                   mpz_bin_uiui(binom.get_mpz_t(), nb, kb);
                   check_true(binom >= 1, "binomial positive");
                   if (nb > 0) {
                       mpz_class binom_prev;
                       mpz_bin_uiui(binom_prev.get_mpz_t(), nb, 0);
                       check_true(binom_prev == 1, "C(n,0)=1");
                   }
                   mpz_class prime(97);
                   check_true(mpz_probab_prime_p(prime.get_mpz_t(), 25) > 0, "97 is prime");
                   mpz_class composite(91);
                   check_true(mpz_probab_prime_p(composite.get_mpz_t(), 25) == 0, "91=7*13 composite");
                   mpz_class p;
                   mpz_pow_ui(p.get_mpz_t(), A.get_mpz_t(), 3);
                   check_true(p == A * A * A, "power identity");
                   return {"gcd(" + std::to_string(a) + "," + std::to_string(b) + ")=" +
                               g.get_str(), "GMP mpz_class"};
               },
               [=]() -> harness::ProblemContract {
                   unsigned long g = std::gcd(a, b);
                   auto req = harness::topic_problem("discrete.gcd", {{"a", a}, {"b", b}});
                   harness::cjson exp = g;
                   return harness::make_problem_contract("D6.4_gmp_number_theory", req, exp.dump(), "exact", 1e-9, 1e-9);
               });
    });

    // D6.5 MPFR high-precision determinant: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d6-5-" + std::to_string(i));
        if (i < 10) {
            long long a = rng.uniform_int(-5, 5), b = rng.uniform_int(-5, 5);
            long long c = rng.uniform_int(-5, 5), d = rng.uniform_int(-5, 5);
            long long den1 = 2 + (i % 4), den2 = 3 + (i % 3);
            ad.add("D6.5_mpfr_high_precision_det", "advanced",
                   "Compute 2x2 rational determinant at 100-digit precision and compare exact",
                   "denominators " + std::to_string(den1) + "," + std::to_string(den2),
                   "MPFR determinant equals exact rational to 1e-75 relative",
                   "Boost.Multiprecision mpfr_float<100> + exact mpq_class reference",
                   [=]() -> Outcome {
                       mpq_class qa = mpq_from(a, den1), qb = mpq_from(b, den2);
                       mpq_class qc = mpq_from(c, den2), qd = mpq_from(d, den1);
                       mpq_class exact = qa * qd - qb * qc;
                       mpfr100 det = mpfr_from_q(qa) * mpfr_from_q(qd) - mpfr_from_q(qb) * mpfr_from_q(qc);
                       mpfr_expect_close(det, mpfr_from_q(exact), "2x2 MPFR det");
                       return {"det=" + ml::fraction_str(exact), "MPFR 100-digit + exact reference"};
                   },
                   [=]() -> harness::ProblemContract {
                       std::string mat = rat_frac(a, den1) + ", " + rat_frac(b, den2) +
                                         "; " + rat_frac(c, den2) + ", " +
                                         rat_frac(d, den1);
                       auto req = harness::topic_problem("linalg.det", {{"matrix", mat}});
                       mpq_class exact = mpq_from(a, den1) * mpq_from(d, den1) -
                                         mpq_from(b, den2) * mpq_from(c, den2);
                       harness::cjson exp = {{"det(A)", ml::fraction_str(exact)}};
                       return harness::make_problem_contract("D6.5_mpfr_high_precision_det", req, exp.dump(), "named_values", 1e-9, 1e-9);
                   });
        } else {
            long long m[3][3];
            long long den = 2 + (i % 4);
            for (int r = 0; r < 3; ++r)
                for (int cc = 0; cc < 3; ++cc) m[r][cc] = rng.uniform_int(-4, 4);
            ad.add("D6.5_mpfr_high_precision_det", "advanced",
                   "Compute 3x3 rational determinant at 100-digit precision and compare exact",
                   "3x3 matrix with denominator " + std::to_string(den),
                   "MPFR determinant equals exact rational to 1e-75 relative",
                   "Boost.Multiprecision mpfr_float<100> + exact mpq_class",
                   [=]() -> Outcome {
                       auto q = [&](int r, int cc) { return mpq_from(m[r][cc], den); };
                       mpq_class exact = q(0, 0) * (q(1, 1) * q(2, 2) - q(1, 2) * q(2, 1))
                                       - q(0, 1) * (q(1, 0) * q(2, 2) - q(1, 2) * q(2, 0))
                                       + q(0, 2) * (q(1, 0) * q(2, 1) - q(1, 1) * q(2, 0));
                       auto mf = [&](int r, int cc) { return mpfr_from_q(q(r, cc)); };
                       mpfr100 mm0 = mf(1, 1) * mf(2, 2);
                       mm0 -= mf(1, 2) * mf(2, 1);
                       mpfr100 mm1 = mf(1, 0) * mf(2, 2);
                       mm1 -= mf(1, 2) * mf(2, 0);
                       mpfr100 mm2 = mf(1, 0) * mf(2, 1);
                       mm2 -= mf(1, 1) * mf(2, 0);
                       mpfr100 det = mf(0, 0) * mm0;
                       det -= mf(0, 1) * mm1;
                       det += mf(0, 2) * mm2;
                       mpfr_expect_close(det, mpfr_from_q(exact), "3x3 MPFR det");
                       return {"det=" + ml::fraction_str(exact), "MPFR 100-digit + exact reference"};
                   },
                   [=]() -> harness::ProblemContract {
                       std::ostringstream os;
                       for (int r = 0; r < 3; ++r) {
                           if (r) os << "; ";
                           for (int cc = 0; cc < 3; ++cc) {
                               if (cc) os << ", ";
                               os << rat_frac(m[r][cc], den);
                           }
                       }
                       auto req = harness::topic_problem("linalg.det", {{"matrix", os.str()}});
                       auto q = [&](int r, int cc) { return mpq_from(m[r][cc], den); };
                       mpq_class exact = q(0, 0) * (q(1, 1) * q(2, 2) - q(1, 2) * q(2, 1))
                                       - q(0, 1) * (q(1, 0) * q(2, 2) - q(1, 2) * q(2, 0))
                                       + q(0, 2) * (q(1, 0) * q(2, 1) - q(1, 1) * q(2, 0));
                       harness::cjson exp = {{"det(A)", ml::fraction_str(exact)}};
                       return harness::make_problem_contract("D6.5_mpfr_high_precision_det", req, exp.dump(), "named_values", 1e-9, 1e-9);
                   });
        }
    });

    // D6.6 MPFR matrix inverse and double conditioning: 20
    harness::lazy_loop("linear_algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("la-d6-6-" + std::to_string(i));
        if (i < 10) {
            long long a = rng.uniform_int(-4, 4), b = rng.uniform_int(-4, 4);
            long long c = rng.uniform_int(-4, 4), d = rng.uniform_int(-4, 4);
            long long det = a * d - b * c;
            if (det == 0) { d += 3; det = a * d - b * c; }
            if (det == 0) { a += 2; det = a * d - b * c; }
            long long den = 1 + (i % 3);
            ad.add("D6.6_mpfr_inverse_and_conditioning", "advanced",
                   "Verify 2x2 rational inverse at 100-digit precision satisfies A A^{-1}=I",
                   "det_num=" + std::to_string(det), "MPFR inverse residual below 1e-75",
                   "Boost.Multiprecision mpfr_float<100> + exact solve comparison",
                   [=]() -> Outcome {
                       mpq_class qa = mpq_from(a, den), qb = mpq_from(b, den);
                       mpq_class qc = mpq_from(c, den), qd = mpq_from(d, den);
                       mpq_class D = qa * qd - qb * qc;
                       mpq_class qx1 = qd / D, qx2 = -qb / D, qx3 = -qc / D, qx4 = qa / D;
                       mpfr100 r00 = mpfr_from_q(qa) * mpfr_from_q(qx1) + mpfr_from_q(qb) * mpfr_from_q(qx3);
                       mpfr100 r01 = mpfr_from_q(qa) * mpfr_from_q(qx2) + mpfr_from_q(qb) * mpfr_from_q(qx4);
                       mpfr100 r10 = mpfr_from_q(qc) * mpfr_from_q(qx1) + mpfr_from_q(qd) * mpfr_from_q(qx3);
                       mpfr100 r11 = mpfr_from_q(qc) * mpfr_from_q(qx2) + mpfr_from_q(qd) * mpfr_from_q(qx4);
                       mpfr_expect_close(r00, mpfr100(1), "AAinv 00");
                       mpfr_expect_close(r01, mpfr100(0), "AAinv 01");
                       mpfr_expect_close(r10, mpfr100(0), "AAinv 10");
                       mpfr_expect_close(r11, mpfr100(1), "AAinv 11");
                       return {"inverse[0][0]=" + ml::fraction_str(qx1), "MPFR 100-digit inverse"};
                   },
                   [=]() -> harness::ProblemContract {
                       std::string mat = rat_frac(a, den) + ", " + rat_frac(b, den) +
                                         "; " + rat_frac(c, den) + ", " +
                                         rat_frac(d, den);
                       auto req = harness::topic_problem("linalg.inverse", {{"matrix", mat}});
                       Mat A(2, 2);
                       A << static_cast<double>(a) / den, static_cast<double>(b) / den,
                            static_cast<double>(c) / den, static_cast<double>(d) / den;
                       harness::cjson exp = harness::mat_json(A.inverse());
                       return harness::make_problem_contract("D6.6_mpfr_inverse_and_conditioning", req, exp.dump(), "matrix_tol", 1e-9, 1e-9);
                   });
        } else {
            int n = 3;
            double inv[3] = {1.0, 2.0, 3.0};
            double vals[3] = {1.0, 0.5, 0.25};
            ad.add("D6.6_mpfr_inverse_and_conditioning", "advanced",
                   "Compare double solution error of scaled Hilbert 3x3 against high precision",
                   "Hilbert 3x3 scaled, solution known x=(1,2,3)",
                   "error bounded by condition number times machine epsilon",
                   "Eigen ColPivHouseholderQR + MPFR residual validation",
                   [=]() -> Outcome {
                       (void)rng;
                       Mat H(3, 3);
                       for (int r = 0; r < 3; ++r)
                           for (int cc = 0; cc < 3; ++cc)
                               H(r, cc) = 1.0 / static_cast<double>(r + cc + 1);
                       Vec x_true(3);
                       x_true << inv[0], inv[1], inv[2];
                       Vec b = H * x_true;
                       Vec x = H.colPivHouseholderQr().solve(b);
                       double err = (x - x_true).norm();
                       Eigen::JacobiSVD<Mat> svd(H);
                       double cond = svd.singularValues()(0) / svd.singularValues()(2);
                       check_true(err <= cond * 1e-13 * (1 + x_true.norm()), "error vs condition bound");
                       // Verify with MPFR residual of the double solution.
                       mpfr100 res = 0;
                       for (int r = 0; r < 3; ++r) {
                           mpfr100 sum = 0;
                           for (int cc = 0; cc < 3; ++cc) {
                               sum += mpfr100(H(r, cc)) * mpfr100(x(cc));
                           }
                           mpfr100 diff = sum - mpfr100(b(r));
                           res += diff * diff;
                       }
                       check_true(boost::multiprecision::sqrt(res) < mpfr100("1e-14"), "MPFR residual bound");
                       (void)vals;
                       return {"cond=" + fmt(cond) + ", err=" + fmt(err), "Eigen double + MPFR residual"};
                   },
                   [=]() -> harness::ProblemContract {
                       Mat H(3, 3);
                       std::ostringstream os;
                       for (int r = 0; r < 3; ++r) {
                           if (r) os << "; ";
                           for (int cc = 0; cc < 3; ++cc) {
                               if (cc) os << ", ";
                               H(r, cc) = 1.0 / static_cast<double>(r + cc + 1);
                               os << rat_frac(1, r + cc + 1);
                           }
                       }
                       auto req = harness::topic_problem("linalg.inverse", {{"matrix", os.str()}});
                       harness::cjson exp = harness::mat_json(H.inverse());
                       return harness::make_problem_contract("D6.6_mpfr_inverse_and_conditioning", req, exp.dump(), "matrix_tol", 1e-9, 1e-9);
                   });
        }
    });
}

} // namespace

void register_la_d5d6() {
    register_D5();
    register_D6();
}
