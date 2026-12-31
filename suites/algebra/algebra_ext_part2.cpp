// SPDX-License-Identifier: GPL-3.0-or-later
// algebra_ext suite registration part 2.
#include "algebra_ext_helpers.hpp"

namespace {


// ---------------------------------------------------------------------------
// Inequalities and constrained optimization (25)
// ---------------------------------------------------------------------------
void register_alg_inequalities_optimization() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-ineq-" + std::to_string(i));
        int kind = i % 5;
        if (kind == 0) {
            double x = 0.2 + std::abs(rng.uniform_real(-3, 3));
            double y = 0.2 + std::abs(rng.uniform_real(-3, 3));
            double z = 0.2 + std::abs(rng.uniform_real(-3, 3));
            Eigen::Vector3d u(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
            Eigen::Vector3d v(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
            add_alg_ext("Inequalities.Classical", "intermediate",
                        "3-variable AM-GM and 3D Cauchy-Schwarz inequalities",
                        "positive x,y,z and 3-vectors u,v", "(x+y+z)/3 >= (xyz)^(1/3), |u.v|<=||u||||v||",
                        "direct arithmetic bounds with long double",
                        [=]() -> Outcome {
                            double am = (x + y + z) / 3.0;
                            double gm = std::cbrt(x * y * z);
                            check_true(am + 1e-12 >= gm, "AM-GM failed");
                            check_true(x + y + z >= 3.0 * std::cbrt(x * y * z) - 1e-10, "AM-GM sum form failed");
                            double dot = u.dot(v);
                            check_true(std::abs(dot) <= u.norm() * v.norm() + 1e-10, "Cauchy-Schwarz failed");
                            check_true((u + v).norm() <= u.norm() + v.norm() + 1e-10, "triangle inequality failed");
                            check_true(u.squaredNorm() >= 0, "norm squared negative");
                            return {"AM=" + fmt(am) + ", GM=" + fmt(gm), "classical inequalities"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string vals = harness::num_str(x, 17) + "," +
                                harness::num_str(y, 17) + "," + harness::num_str(z, 17);
                            auto req = harness::topic_problem("ineq.verify", {{"kind", "am_gm"}, {"values", vals}});
                            harness::cjson exp = {
                                {"AM", (x + y + z) / 3.0},
                                {"GM", std::cbrt(x * y * z)}};
                            return harness::make_problem_contract("Inequalities.Classical", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        } else if (kind == 1) {
            Mat A = random_int_mat(rng, 3, 3, -2, 2);
            Mat S = A + A.transpose();
            Eigen::SelfAdjointEigenSolver<Mat> es(S);
            Eigen::Vector3d v = Eigen::Vector3d::Random();
            v.normalize();
            add_alg_ext("Optimization.Rayleigh", "advanced",
                        "Optimize quadratic form x^T S x on the 3D unit sphere",
                        "3x3 symmetric S", "min eigenvalue <= Rayleigh <= max eigenvalue",
                        "Eigen SelfAdjointEigenSolver<Mat>",
                        [=]() -> Outcome {
                            check_true(es.info() == Eigen::Success, "eigensolver failed");
                            double q = v.dot(S * v);
                            double lmin = es.eigenvalues().minCoeff();
                            double lmax = es.eigenvalues().maxCoeff();
                            check_true(q >= lmin - 1e-9 && q <= lmax + 1e-9,
                                       "Rayleigh quotient outside spectral interval");
                            Eigen::Vector3d vmin = es.eigenvectors().col(0).normalized();
                            Eigen::Vector3d vmax = es.eigenvectors().col(2).normalized();
                            double qmin = vmin.dot(S * vmin);
                            double qmax = vmax.dot(S * vmax);
                            check_close(qmin, lmin, 1e-7 * (1.0 + std::abs(lmin)), "minimum eigenvector value");
                            check_close(qmax, lmax, 1e-7 * (1.0 + std::abs(lmax)), "maximum eigenvector value");
                            check_true(es.eigenvalues()(0) <= es.eigenvalues()(1) + 1e-9 &&
                                       es.eigenvalues()(1) <= es.eigenvalues()(2) + 1e-9,
                                       "eigenvalues not sorted");
                            return {"lmin=" + fmt(lmin) + ", lmax=" + fmt(lmax), "Eigen sphere optimization"};
                        },
                        [=]() -> harness::ProblemContract {
                            auto req = harness::topic_problem("opt.rayleigh", {{"matrix", harness::mat_csv(S, 15)},
                                 {"v", harness::vec_csv(v, 15)}});
                            double rq = v.dot(S * v);
                            harness::cjson exp = {
                                {"lambda_min", es.eigenvalues()(0)},
                                {"lambda_max", es.eigenvalues()(2)},
                                {"R(A, v)", rq}};
                            return harness::make_problem_contract("Optimization.Rayleigh", req, exp.dump(), "named_values", 1e-5, 1e-5, false, true);
                        });
        } else if (kind == 2) {
            Mat M = random_int_mat(rng, 3, 3, -2, 2);
            Mat A = M.transpose() * M + Mat::Identity(3, 3) * 2.0;
            Eigen::Vector3d b(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            Eigen::Vector3d c(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            if (c.norm() < 0.5) c = Eigen::Vector3d(1, 1, 0);
            double d = rng.uniform_int(-2, 2);
            std::vector<Eigen::Vector3d> deltas;
            for (int t = 0; t < 3; ++t) {
                Eigen::Vector3d delta(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2),
                                      rng.uniform_int(-2, 2));
                delta -= (c.dot(delta) / c.squaredNorm()) * c;
                deltas.push_back(delta);
            }
            add_alg_ext("Optimization.KKT", "advanced",
                        "Minimize a strictly convex quadratic in 3 variables subject to c^T x = d",
                        "SPD A, vectors b,c, scalar d", "KKT residual A x - b + lambda c = 0, c^T x = d",
                        "Eigen KKT linear solve + feasible perturbation comparison",
                        [=]() -> Outcome {
                            Mat K = Mat::Zero(4, 4);
                            K.topLeftCorner(3, 3) = A;
                            K.topRightCorner(3, 1) = c;
                            K.bottomLeftCorner(1, 3) = c.transpose();
                            Eigen::Vector4d rhs;
                            rhs << b, d;
                            Eigen::Vector4d sol = K.fullPivLu().solve(rhs);
                            Eigen::Vector3d x = sol.head<3>();
                            double lam = sol(3);
                            check_true((A * x - b + lam * c).norm() <= 1e-7 * (1.0 + b.norm()),
                                       "KKT stationarity residual");
                            check_true(std::abs(c.dot(x) - d) <= 1e-7 * (1.0 + std::abs(d)),
                                       "constraint residual");
                            auto obj = [&](const Eigen::Vector3d& y) {
                                return 0.5 * y.dot(A * y) - b.dot(y);
                            };
                            double f0 = obj(x);
                            for (int trial = 0; trial < 3; ++trial) {
                                Eigen::Vector3d delta = deltas[trial];
                                check_true(std::abs(c.dot(delta)) <= 1e-9, "perturbation not tangent");
                                double f1 = obj(x + 0.1 * delta);
                                check_true(f1 >= f0 - 1e-8 * (1.0 + std::abs(f0)),
                                           "feasible perturbation decreased objective");
                            }
                            return {"lambda=" + fmt(lam), "Eigen KKT optimization"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string row = harness::num_str(c(0), 15) + ", " +
                                harness::num_str(c(1), 15) + ", " +
                                harness::num_str(c(2), 15);
                            auto req = harness::topic_problem("opt.kkt_qp", {{"matrix_q", harness::mat_csv(A, 15)},
                                 {"c", harness::vec_csv(-b, 15)},
                                 {"matrix_a", row},
                                 {"rhs", harness::num_str(d, 15)}});
                            Mat K = Mat::Zero(4, 4);
                            K.topLeftCorner(3, 3) = A;
                            K.topRightCorner(3, 1) = c;
                            K.bottomLeftCorner(1, 3) = c.transpose();
                            Eigen::Vector4d rhs;
                            rhs << b, d;
                            Eigen::Vector4d sol = K.fullPivLu().solve(rhs);
                            Eigen::Vector3d x = sol.head<3>();
                            double lam2 = sol(3);
                            double fval = 0.5 * x.dot(A * x) - b.dot(x);
                            harness::cjson exp = {
                                {"x*", harness::mat_json(x)},
                                {"lambda*", harness::cjson::array(
                                    {harness::cjson::array({lam2})})},
                                {"f*", fval}};
                            return harness::make_problem_contract("Optimization.KKT", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        } else if (kind == 3) {
            double a = 0.5 + std::abs(rng.uniform_real(-2, 2));
            double b = 0.5 + std::abs(rng.uniform_real(-2, 2));
            double c = 0.5 + std::abs(rng.uniform_real(-2, 2));
            add_alg_ext("Inequalities.Classical", "easy",
                        "Quadratic and p-norm inequalities in 3 variables",
                        "positive a,b,c", "a^2+b^2+c^2 >= ab+bc+ca and (sum a)^2 <= 3 sum a^2",
                        "direct algebraic verification",
                        [=]() -> Outcome {
                            check_true(a * a + b * b + c * c >= a * b + b * c + c * a - 1e-10,
                                       "quadratic inequality failed");
                            check_true((a + b + c) * (a + b + c) <= 3.0 * (a * a + b * b + c * c) + 1e-10,
                                       "Cauchy 3-square inequality failed");
                            check_true((a + b) * (a + b) >= 4.0 * a * b - 1e-10, "AM-GM two-variable failed");
                            check_true(1.0 / a + 1.0 / b + 1.0 / c >= 9.0 / (a + b + c) - 1e-10,
                                       "harmonic-arithmetic inequality failed");
                            return {"sum=" + fmt(a + b + c), "3-variable inequalities"};
                        },
                        [=]() -> harness::ProblemContract {
                            double ar = std::round(a * 1e8) / 1e8;
                            double br = std::round(b * 1e8) / 1e8;
                            double cr = std::round(c * 1e8) / 1e8;
                            std::string as = harness::num_str(ar, 12);
                            std::string bs = harness::num_str(br, 12);
                            std::string cs = harness::num_str(cr, 12);
                            std::string expr = "(" + as + "*x - " + bs + "*y)^2 + (" +
                                bs + "*y - " + cs + "*z)^2 + (" + cs +
                                "*z - " + as + "*x)^2";
                            auto req = harness::topic_problem("ineq.verify", {{"kind", "sos"}, {"expr", expr}});
                            std::string poly =
                                harness::num_str(2.0 * ar * ar, 15) + "*x^2 + " +
                                harness::num_str(2.0 * br * br, 15) + "*y^2 + " +
                                harness::num_str(2.0 * cr * cr, 15) + "*z^2 - " +
                                harness::num_str(2.0 * ar * br, 15) + "*x*y - " +
                                harness::num_str(2.0 * br * cr, 15) + "*y*z - " +
                                harness::num_str(2.0 * ar * cr, 15) + "*z*x";
                            return harness::make_problem_contract("Inequalities.Classical", req, harness::cjson(poly).dump(), "symbolic", 1e-6, 1e-6);
                        });
        } else {
            Mat M = random_int_mat(rng, 2, 2, -2, 2);
            Mat A = M.transpose() * M + Mat::Identity(2, 2) * 1.5;
            Eigen::Vector2d b(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            std::vector<Eigen::Vector2d> pert;
            for (int t = 0; t < 4; ++t) {
                Eigen::Vector2d d(rng.uniform_real(-1, 1), rng.uniform_real(-1, 1));
                if (d.norm() < 0.1) d = Eigen::Vector2d(0.5, -0.25);
                pert.push_back(d);
            }
            add_alg_ext("Optimization.Convex2D", "intermediate",
                        "Minimize a 2D strictly convex quadratic and verify positive-definite Hessian",
                        "2x2 SPD A, linear term b", "gradient A x - b = 0, Hessian eigenvalues > 0, sampled points higher",
                        "Eigen LDLT/FullPivLU + SelfAdjointEigenSolver",
                        [=]() -> Outcome {
                            Eigen::Vector2d x = A.fullPivLu().solve(b);
                            check_true((A * x - b).norm() <= 1e-9 * (1.0 + b.norm()),
                                       "convex quadratic gradient residual");
                            Eigen::SelfAdjointEigenSolver<Mat> es(A);
                            check_true(es.info() == Eigen::Success, "Hessian eig failed");
                            check_true(es.eigenvalues().minCoeff() > 0, "Hessian not positive definite");
                            auto obj = [&](const Eigen::Vector2d& y) {
                                return 0.5 * y.dot(A * y) - b.dot(y);
                            };
                            double f0 = obj(x);
                            for (int trial = 0; trial < 4; ++trial) {
                                Eigen::Vector2d d = pert[trial];
                                check_true(obj(x + 0.2 * d) >= f0 - 1e-9,
                                           "sampled point lower than convex minimizer");
                            }
                            return {"f_min=" + fmt(f0), "Eigen 2D convex optimization"};
                        },
                        [=]() -> harness::ProblemContract {
                            auto req = harness::topic_problem("opt.convex_2d", {{"matrix_q", harness::mat_csv(A, 15)},
                                 {"c", harness::vec_csv(-b, 15)}});
                            Eigen::Vector2d x = A.fullPivLu().solve(b);
                            double fval = 0.5 * x.dot(A * x) - b.dot(x);
                            harness::cjson exp = {
                                {"x*", harness::mat_json(x)},
                                {"f*", fval}};
                            return harness::make_problem_contract("Optimization.Convex2D", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        }
    });
}


// ---------------------------------------------------------------------------
// Sequences, series and combinatorics (25)
// ---------------------------------------------------------------------------
void register_alg_sequences_combinatorics() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-seq-" + std::to_string(i));
        int kind = i % 5;
        if (kind == 0) {
            unsigned long n = 10UL + static_cast<unsigned long>(rng.uniform_int(0, 35));
            add_alg_ext("Sequences.FibonacciPell", "easy",
                        "Fibonacci recurrence and Pell norm identity with exact integers",
                        "index n=" + std::to_string(n), "F_{n+2}=F_{n+1}+F_n; (1+sqrt2)^n norm (-1)^n",
                        "GMP mpz_fib_ui + exact recurrence",
                        [=]() -> Outcome {
                            mpz_class f0, f1, f2;
                            mpz_fib_ui(f0.get_mpz_t(), n);
                            mpz_fib_ui(f1.get_mpz_t(), n + 1);
                            mpz_fib_ui(f2.get_mpz_t(), n + 2);
                            check_true(f0 + f1 == f2, "Fibonacci recurrence failed");
                            mpz_class a = 1, b = 0;
                            for (unsigned long k = 0; k < n; ++k) {
                                mpz_class na = a + 2 * b;
                                mpz_class nb = a + b;
                                a = na;
                                b = nb;
                            }
                            check_true(a * a - 2 * b * b == ((n % 2 == 0) ? mpz_class(1) : mpz_class(-1)),
                                       "Pell norm identity failed");
                            return {"F_n digits=" + std::to_string(f0.get_str().size()), "GMP sequences"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class Fn;
                            mpz_fib_ui(Fn.get_mpz_t(), n);
                            auto req = harness::topic_problem("discrete.recurrence", {{"coeffs", "1,1"}, {"initials", "0,1"},
                                 {"index", n}});
                            harness::cjson exp = {{"value", Fn.get_si()}};
                            return harness::make_problem_contract("Sequences.FibonacciPell", req, exp.dump(), "fields");
                        });
        } else if (kind == 1) {
            unsigned long m = 5UL + static_cast<unsigned long>(rng.uniform_int(0, 8));
            unsigned long n = 5UL + static_cast<unsigned long>(rng.uniform_int(0, 8));
            unsigned long k = static_cast<unsigned long>(rng.uniform_int(0, 5));
            add_alg_ext("Combinatorics.Binomial", "intermediate",
                        "Vandermonde convolution and Pascal identities",
                        "m=" + std::to_string(m) + ", n=" + std::to_string(n) + ", k=" + std::to_string(k),
                        "sum_j C(m,j)C(n,k-j)=C(m+n,k)",
                        "GMP mpz_bin_uiui exact sums",
                        [=]() -> Outcome {
                            mpz_class sum = 0, rhs;
                            for (long j = 0; j <= (long)k; ++j) {
                                if ((unsigned long)j > m || k - (unsigned long)j > n) continue;
                                mpz_class a, b;
                                mpz_bin_uiui(a.get_mpz_t(), m, (unsigned long)j);
                                mpz_bin_uiui(b.get_mpz_t(), n, k - (unsigned long)j);
                                sum += a * b;
                            }
                            mpz_bin_uiui(rhs.get_mpz_t(), m + n, k);
                            check_true(sum == rhs, "Vandermonde convolution failed");
                            return {"C(m+n,k) digits=" + std::to_string(rhs.get_str().size()), "GMP Vandermonde"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class comb;
                            mpz_bin_uiui(comb.get_mpz_t(), m + n, k);
                            auto req = harness::topic_problem("discrete.combinations", {{"n", m + n}, {"k", k}});
                            harness::cjson exp = {{"binomial", comb.get_si()}};
                            return harness::make_problem_contract("Combinatorics.Binomial", req, exp.dump(), "fields");
                        });
        } else if (kind == 2) {
            unsigned long n = 3UL + static_cast<unsigned long>(rng.uniform_int(0, 9));
            add_alg_ext("Sequences.Catalan", "intermediate",
                        "Catalan numbers satisfy the exact binomial formula and recurrence",
                        "n=" + std::to_string(n), "C_n=binom(2n,n)/(n+1), C_{n+1}=C_n*2(2n+1)/(n+2)",
                        "GMP mpz_bin_uiui exact division",
                        [=]() -> Outcome {
                            mpz_class bin, cn, bin2, cn2;
                            mpz_bin_uiui(bin.get_mpz_t(), 2 * n, n);
                            mpz_class den(n + 1);
                            check_true(bin % den == 0, "Catalan binomial not divisible");
                            cn = bin / den;
                            mpz_bin_uiui(bin2.get_mpz_t(), 2 * (n + 1), n + 1);
                            mpz_class den2(n + 2);
                            check_true(bin2 % den2 == 0, "Catalan second binomial not divisible");
                            cn2 = bin2 / den2;
                            mpz_class rec = cn * 2 * mpz_class(2 * n + 1) / mpz_class(n + 2);
                            check_true(cn2 == rec, "Catalan recurrence mismatch");
                            mpz_class sum = 0;
                            for (unsigned long j = 0; j <= n; ++j) {
                                mpz_class b1, b2;
                                mpz_bin_uiui(b1.get_mpz_t(), n, j);
                                mpz_bin_uiui(b2.get_mpz_t(), n, j);
                                sum += b1 * b2;
                            }
                            check_true(sum == bin && sum / mpz_class(n + 1) == cn,
                                       "Catalan ballot sum mismatch");
                            return {"C_" + std::to_string(n) + "=" + cn.get_str().substr(0, 12), "GMP Catalan"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class bin, cn;
                            mpz_bin_uiui(bin.get_mpz_t(), 2 * n, n);
                            cn = bin / mpz_class(n + 1);
                            auto req = harness::topic_problem("discrete.catalan", {{"n", n}});
                            harness::cjson exp = {{"catalan", cn.get_si()}};
                            return harness::make_problem_contract("Sequences.Catalan", req, exp.dump(), "fields");
                        });
        } else if (kind == 3) {
            int n = 4 + rng.uniform_int(0, 5);
            int x = 2 + rng.uniform_int(0, 3);
            add_alg_ext("Combinatorics.Stirling", "advanced",
                        "Stirling numbers of the second kind and falling/rising factorial identity",
                        "n=" + std::to_string(n) + ", x=" + std::to_string(x),
                        "sum_k S(n,k) x(x+1)...(x+k-1) = x^n",
                        "exact recurrence with GMP integers",
                        [=]() -> Outcome {
                            std::vector<mpz_class> S(n + 1);
                            S[0] = 1;
                            for (int row = 1; row <= n; ++row) {
                                std::vector<mpz_class> T(n + 1);
                                for (int k = 1; k <= row; ++k)
                                    T[k] = mpz_class(k) * S[k] + S[k - 1];
                                S = T;
                            }
                            check_true(S[0] == 0 && S[n] == 1, "Stirling endpoint values failed");
                            mpz_class sum = 0, falling = 1;
                            for (int k = 0; k <= n; ++k) {
                                if (k > 0) falling *= mpz_class(x - (k - 1));
                                sum += S[k] * falling;
                            }
                            mpz_class xn = 1;
                            for (int k = 0; k < n; ++k) xn *= x;
                            check_true(sum == xn, "Stirling rising factorial identity failed");
                            mpz_class bell = 0;
                            for (int k = 0; k <= n; ++k) bell += S[k];
                            check_true(bell > 0, "Bell number not positive");
                            return {"Bell(" + std::to_string(n) + ")=" + bell.get_str(), "Stirling identities"};
                        },
                        [=]() -> harness::ProblemContract {
                            long long sn = ext_stirling2(n, x);
                            auto req = harness::topic_problem("discrete.stirling", {{"n", n}, {"k", x}});
                            harness::cjson exp = {{"stirling", sn}};
                            return harness::make_problem_contract("Combinatorics.Stirling", req, exp.dump(), "fields");
                        });
        } else {
            int n = 5 + rng.uniform_int(0, 25);
            add_alg_ext("Sequences.Sums", "easy",
                        "Closed-form power sums and alternating harmonic rational sums",
                        "n=" + std::to_string(n), "sum k^2 and sum k^3 formulas; alternating harmonic sum exact",
                        "exact integer and mpq_class arithmetic",
                        [=]() -> Outcome {
                            long s2 = 0, s3 = 0, s1 = 0;
                            for (int k = 1; k <= n; ++k) {
                                s1 += k;
                                s2 += 1LL * k * k;
                                s3 += 1LL * k * k * k;
                            }
                            long f2 = 1LL * n * (n + 1) * (2 * n + 1) / 6;
                            long f3 = (1LL * n * (n + 1) / 2) * (1LL * n * (n + 1) / 2);
                            check_true(s1 == 1LL * n * (n + 1) / 2, "sum k formula failed");
                            check_true(s2 == f2, "sum k^2 formula failed");
                            check_true(s3 == f3, "sum k^3 formula failed");
                            mpq_class alt = 0;
                            for (int k = 1; k <= n; ++k) alt += mpq_class((k % 2) ? 1 : -1, k);
                            check_true(alt.get_den() > 0 && alt != 0, "alternating harmonic sum invalid");
                            mpq_class geo = 0, power = 1;
                            mpz_class p3 = 1;
                            for (int k = 0; k < n; ++k) {
                                geo += power;
                                power *= 3;
                                p3 *= 3;
                            }
                            mpq_class geo_closed(p3 - 1);
                            geo_closed /= 2;
                            check_true(geo == geo_closed, "geometric series closed form failed");
                            return {"n=" + std::to_string(n) + ", alt=" + ml::fraction_str(alt),
                                    "exact sequence sums"};
                        },
                        [=]() -> harness::ProblemContract {
                            long long sum2 = 1LL * n * (n + 1) * (2 * n + 1) / 6;
                            std::string expr = "sum(k^2,k=1," + std::to_string(n) + ")";
                            harness::ProblemSpec req = harness::calc_problem(expr, "sum");
                            harness::cjson exp = {{"sum", sum2}};
                            return harness::make_problem_contract("Sequences.Sums", req, exp.dump(), "fields");
                        });
        }
    });
}


void register_alg_finite_fields() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-finite-" + std::to_string(i));
        int kind = i % 5;
        if (kind == 0) {
            const long primes[5] = {101, 103, 107, 109, 113};
            long p = primes[i % 5];
            long a = 2 + rng.uniform_int(0, 70);
            add_alg_ext("FiniteFields.FermatWilson", "intermediate",
                        "Fermat and Wilson theorems in F_p verified with GMP modular arithmetic",
                        "prime p=" + std::to_string(p) + ", a=" + std::to_string(a),
                        "a^(p-1)=1 mod p and (p-1)!=-1 mod p",
                        "GMP mpz_powm + exact factorial loop",
                        [=]() -> Outcome {
                            mpz_class A(a), P(p), r;
                            mpz_powm_ui(r.get_mpz_t(), A.get_mpz_t(), p - 1, P.get_mpz_t());
                            check_true(r == 1, "Fermat theorem failed");
                            mpz_class fact = 1;
                            for (long k = 2; k < p; ++k) fact = (fact * k) % p;
                            check_true(fact == p - 1, "Wilson theorem failed");
                            mpz_class base(p - 1);
                            mpz_powm_ui(r.get_mpz_t(), base.get_mpz_t(), p - 1, P.get_mpz_t());
                            check_true(r == 1, "(-1)^(p-1) != 1");
                            return {"p=" + std::to_string(p), "GMP finite-field theorems"};
                        },
                        [=]() -> harness::ProblemContract {
                            long reduced = ((a % p) + p) % p;
                            auto req = harness::topic_problem("discrete.finite_field", {{"task", "fermat_wilson"}, {"p", p}, {"a", a}});
                            harness::cjson exp = {{"fermat", 1},
                                                  {"wilson_minus_one", true},
                                                  {"p", p},
                                                  {"a", reduced}};
                            return harness::make_problem_contract("FiniteFields.FermatWilson", req, exp.dump(), "fields");
                        });
        } else if (kind == 1) {
            const long ps[5] = {23, 29, 31, 37, 41};
            long p = ps[i % 5];
            std::vector<long> roots;
            int nr = 2 + (i % 3);
            for (int k = 0; k < nr; ++k) {
                long r = rng.uniform_int(1, p - 1);
                while (std::find(roots.begin(), roots.end(), r) != roots.end())
                    r = rng.uniform_int(1, p - 1);
                roots.push_back(r);
            }
            std::vector<long> poly = {1};
            for (long r : roots) {
                std::vector<long> next(poly.size() + 1, 0);
                for (size_t d = 0; d < poly.size(); ++d) {
                    next[d] = (next[d] - poly[d] * r) % p;
                    next[d + 1] = (next[d + 1] + poly[d]) % p;
                }
                poly = next;
            }
            add_alg_ext("FiniteFields.Polynomials", "advanced",
                        "Factor a polynomial over F_p by exhaustive root search",
                        "p=" + std::to_string(p) + ", known roots=" + std::to_string(nr),
                        "polynomial vanishes exactly at the constructed roots in F_p",
                        "finite-field Horner evaluation + brute-force root enumeration",
                        [=]() -> Outcome {
                            std::vector<long> found;
                            for (long x = 0; x < p; ++x) {
                                long v = 0;
                                for (size_t k = poly.size(); k-- > 0;)
                                    v = ((__int128)v * x + poly[k]) % p;
                                if (v == 0) found.push_back(x);
                            }
                            check_true(found.size() == roots.size(),
                                       "number of F_p roots differs from degree/constructed count");
                            for (long r : roots) {
                                bool seen = false;
                                for (long f : found) if (f == r) seen = true;
                                check_true(seen, "constructed finite-field root missing");
                            }
                            return {"p=" + std::to_string(p) + ", roots=" + std::to_string(found.size()),
                                    "finite-field polynomial roots"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::vector<long long> llpoly(poly.begin(), poly.end());
                            std::string lhs = ext_fp_poly_text(llpoly, p);
                            auto req = harness::topic_problem("discrete.finite_field", {{"task", "poly_factor_fp"}, {"poly", lhs},
                                 {"var", "x"}, {"p", p}});
                            harness::cjson exp = {{"poly", lhs},
                                                  {"factorization", ext_fp_factor_text(roots, p)},
                                                  {"mod", p}};
                            return harness::make_problem_contract("FiniteFields.Polynomials", req, exp.dump(), "fields");
                        });
        } else if (kind == 2) {
            const long ms[3] = {7, 11, 13};
            long m1 = ms[0], m2 = ms[1], m3 = ms[2];
            long x_true = rng.uniform_int(0, 1000);
            long r1 = x_true % m1, r2 = x_true % m2, r3 = x_true % m3;
            add_alg_ext("FiniteFields.CRT", "intermediate",
                        "Chinese remainder theorem reconstruction for three pairwise coprime moduli",
                        "moduli 7,11,13 residues from x=" + std::to_string(x_true),
                        "unique x mod 1001 satisfying all congruences",
                        "GMP mpz_invert + CRT expansion",
                        [=]() -> Outcome {
                            long M = m1 * m2 * m3;
                            long x = 0;
                            mpz_class inv;
                            long terms[3] = {r1, r2, r3};
                            long mods[3] = {m1, m2, m3};
                            for (int k = 0; k < 3; ++k) {
                                long M_i = M / mods[k];
                                mpz_class mm(M_i), mod(mods[k]);
                                mpz_invert(inv.get_mpz_t(), mm.get_mpz_t(), mod.get_mpz_t());
                                long invv = inv.get_si();
                                x = (x + (__int128)terms[k] * M_i % M * invv) % M;
                            }
                            check_true(x == x_true % M, "CRT reconstruction mismatch");
                            check_true(x % m1 == r1 && x % m2 == r2 && x % m3 == r3,
                                       "CRT congruences failed");
                            return {"x mod 1001=" + std::to_string(x), "CRT with GMP inverse"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string residues = std::to_string(r1) + "," +
                                std::to_string(r2) + "," + std::to_string(r3);
                            auto req = harness::topic_problem("discrete.crt", {{"moduli", "7,11,13"}, {"residues", residues}});
                            long long xr = ((x_true % 1001) + 1001) % 1001;
                            harness::cjson exp = {{"x", xr}, {"mod", 1001}};
                            return harness::make_problem_contract("FiniteFields.CRT", req, exp.dump(), "fields");
                        });
        } else if (kind == 3) {
            const long ps[5] = {47, 53, 59, 61, 67};
            long p = ps[i % 5];
            long a = 2 + rng.uniform_int(0, p - 3);
            add_alg_ext("FiniteFields.QuadraticResidues", "advanced",
                        "Euler criterion and Legendre symbol by brute-force squares in F_p",
                        "p=" + std::to_string(p) + ", a=" + std::to_string(a),
                        "a^((p-1)/2) mod p = +1 iff a is a quadratic residue",
                        "GMP mpz_powm + exhaustive square enumeration",
                        [=]() -> Outcome {
                            bool is_square = false;
                            for (long x = 1; x < p; ++x)
                                if ((__int128)x * x % p == a % p) is_square = true;
                            mpz_class A(a), P(p), e((p - 1) / 2), r;
                            mpz_powm(r.get_mpz_t(), A.get_mpz_t(), e.get_mpz_t(), P.get_mpz_t());
                            long rv = r.get_si();
                            if (is_square) check_true(rv == 1, "Euler criterion missed a square");
                            else check_true(rv == p - 1, "Euler criterion missed a non-square");
                            long root = -1;
                            for (long x = 1; x < p; ++x)
                                if ((__int128)x * x % p == a % p) { root = x; break; }
                            if (is_square) {
                                check_true(root >= 0 && (__int128)root * root % p == a % p,
                                           "square root not verified");
                            }
                            return {"a=" + std::to_string(a) + ", square=" + (is_square ? "1" : "0"),
                                    "finite-field Euler criterion"};
                        },
                        [=]() -> harness::ProblemContract {
                            long reduced = ((a % p) + p) % p;
                            long leg = mod_pow_ll(reduced, (p - 1) / 2, p);
                            int symbol = reduced == 0 ? 0 : (leg == 1 ? 1 : -1);
                            auto req = harness::topic_problem("discrete.finite_field", {{"task", "quadratic_residue"}, {"a", a},
                                 {"p", p}});
                            harness::cjson exp = {{"legendre", symbol},
                                                  {"a", reduced},
                                                  {"p", p}};
                            return harness::make_problem_contract("FiniteFields.QuadraticResidues", req, exp.dump(), "fields");
                        });
        } else {
            const long ps[4] = {101, 103, 107, 109};
            long p = ps[i % 4];
            long g = 2;
            while (g < p) {
                // Verify candidate is primitive root: order = p-1 (p-1 is 100,102,106,108).
                long order = 1;
                long v = g % p;
                while (v != 1 && order <= p) {
                    v = (__int128)v * g % p;
                    ++order;
                }
                if (order == p - 1) {
                    add_alg_ext("FiniteFields.Multiplicative", "advanced",
                                "Order of a generator of the multiplicative group F_p^*",
                                "p=" + std::to_string(p) + ", g=" + std::to_string(g),
                                "g^(p-1)=1 and no smaller positive exponent gives 1",
                                "GMP mpz_powm + repeated modular multiplication",
                                [=]() -> Outcome {
                                    mpz_class G(g), P(p), r;
                                    mpz_powm_ui(r.get_mpz_t(), G.get_mpz_t(), p - 1, P.get_mpz_t());
                                    check_true(r == 1, "generator^(p-1) != 1");
                                    long cur = 1 % p, first = -1;
                                    for (long k = 1; k <= p - 1; ++k) {
                                        cur = (__int128)cur * g % p;
                                        if (cur == 1 && first < 0) first = k;
                                    }
                                    check_true(first == p - 1, "generator order is not p-1");
                                    long sum = 0;
                                    cur = 1;
                                    for (long k = 0; k < p - 1; ++k) {
                                        sum = (sum + cur) % p;
                                        cur = (__int128)cur * g % p;
                                    }
                                    check_true(sum == 0, "sum over multiplicative group != 0 mod p");
                                    return {"p=" + std::to_string(p) + ", g=" + std::to_string(g),
                                            "finite-field multiplicative group"};
                                },
                                [=]() -> harness::ProblemContract {
                                    auto req = harness::topic_problem("discrete.finite_field", {{"task", "primitive_root"}, {"p", p}});
                                    long long root = ext_primitive_root_ll(p);
                                    harness::cjson exp = {{"primitive_root", root}, {"p", p}};
                                    return harness::make_problem_contract("FiniteFields.Multiplicative", req, exp.dump(), "fields");
                                });
                    break;
                }
                ++g;
            }
            if (g >= p) {
                add_alg_ext("FiniteFields.Multiplicative", "advanced",
                            "Primitive root search in small prime field", "p=" + std::to_string(p),
                            "must find a generator", "repeated modular multiplication",
                            [=]() -> Outcome { throw ValidationError("no primitive root found"); },
                            [=]() -> harness::ProblemContract {
                                auto req = harness::topic_problem("discrete.finite_field", {{"task", "primitive_root"}, {"p", p}});
                                long long root = ext_primitive_root_ll(p);
                                harness::cjson exp = {{"primitive_root", root}, {"p", p}};
                                return harness::make_problem_contract("FiniteFields.Multiplicative", req, exp.dump(), "fields");
                            });
            }
        }
    });
}

} // namespace

void mb_algebra_ext_part2() {
    register_alg_inequalities_optimization();
    register_alg_sequences_combinatorics();
    register_alg_finite_fields();
}

