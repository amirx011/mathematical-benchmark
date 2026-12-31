// SPDX-License-Identifier: GPL-3.0-or-later
// algebra_ext suite registration part 3.
#include "algebra_ext_helpers.hpp"

namespace {


// ---------------------------------------------------------------------------
// Quaternions, De Moivre and Mobius transformations (20)
// ---------------------------------------------------------------------------
void register_alg_quaternion_mobius() {
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-qmob-" + std::to_string(i));
        int kind = i % 4;
        if (kind == 0) {
            Eigen::Quaterniond q(1.0 + 0.1 * rng.uniform_real(0, 2),
                                 0.3 * rng.uniform_int(-2, 2),
                                 0.3 * rng.uniform_int(-2, 2),
                                 0.3 * rng.uniform_int(-2, 2));
            q.normalize();
            Eigen::Quaterniond p(0.8 + 0.2 * i,
                                 0.2 * rng.uniform_int(-2, 2),
                                 0.4 * rng.uniform_int(-2, 2),
                                -0.3 * rng.uniform_int(-2, 2));
            p.normalize();
            add_alg_ext("Quaternions.Algebra", "intermediate",
                        "Quaternion norm multiplicativity, inverse and noncommutativity",
                        "unit quaternions q,p", "|qp|=|q||p|=1, q q^{-1}=1, qp != pq generally",
                        "Eigen::Quaterniond products",
                        [=]() -> Outcome {
                            Eigen::Quaterniond qp = q * p;
                            check_true(std::abs(qp.norm() - q.norm() * p.norm()) < 1e-10,
                                       "quaternion norm multiplicativity failed");
                            Eigen::Quaterniond id = q * q.inverse();
                            check_true(std::abs(id.w() - 1.0) < 1e-10 &&
                                       std::abs(id.x()) + std::abs(id.y()) + std::abs(id.z()) < 1e-10,
                                       "quaternion inverse failed");
                            Eigen::Quaterniond pq = p * q;
                            check_true(std::abs(qp.w() - pq.w()) + std::abs(qp.x() - pq.x()) +
                                       std::abs(qp.y() - pq.y()) + std::abs(qp.z() - pq.z()) > 1e-5,
                                       "quaternion commutator unexpectedly zero");
                            Eigen::Quaterniond qi = q.conjugate();
                            check_true(std::abs(qi.norm() - q.norm()) < 1e-10, "conjugate norm");
                            return {"norm(qp)=" + fmt(qp.norm()), "Eigen quaternion algebra"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string expr = "qconj([" +
                                harness::num_str(q.w(), 17) + "," +
                                harness::num_str(q.x(), 17) + "," +
                                harness::num_str(q.y(), 17) + "," +
                                harness::num_str(q.z(), 17) + "])";
                            harness::ProblemSpec req = harness::calc_problem(expr, "qconj");
                            harness::cjson exp = {{"conjugate",
                                                   {q.w(), -q.x(), -q.y(), -q.z()}}};
                            return harness::make_problem_contract("Quaternions.Algebra", req, exp.dump(), "fields", 1e-6, 1e-6);
                        });
        } else if (kind == 1) {
            Eigen::Quaterniond q(0.7 + 0.05 * i, 0.2 * rng.uniform_int(-2, 2),
                                 0.3 * rng.uniform_int(-2, 2), 0.1 * rng.uniform_int(-2, 2));
            q.normalize();
            Eigen::Vector3d v(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            add_alg_ext("Quaternions.Rotation", "advanced",
                        "Unit quaternion induces a proper orthogonal SO(3) rotation preserving norms",
                        "unit quaternion q and 3-vector v", "||qv||=||v||, R in SO(3), det R=1",
                        "Eigen::Quaterniond + Matrix3d + SelfAdjointEigenSolver",
                        [=]() -> Outcome {
                            Eigen::Quaterniond rv = q * Eigen::Quaterniond(0, v.x(), v.y(), v.z()) * q.conjugate();
                            Eigen::Vector3d w(rv.x(), rv.y(), rv.z());
                            check_true(std::abs(w.norm() - v.norm()) < 1e-9 * (1.0 + v.norm()),
                                       "quaternion rotation changed norm");
                            Mat R = q.toRotationMatrix();
                            check_true((R * R.transpose() - Mat::Identity(3, 3)).norm() < 1e-10,
                                       "rotation matrix not orthogonal");
                            check_true(std::abs(R.determinant() - 1.0) < 1e-10, "rotation det != 1");
                            check_true((R * v - w).norm() < 1e-9 * (1.0 + v.norm()),
                                       "matrix rotation differs from quaternion sandwich");
                            Eigen::Vector3d e1(1, 0, 0), e2(0, 1, 0);
                            check_true(std::abs((R * v).dot(R * e1) - v.dot(e1)) < 1e-8,
                                       "rotation does not preserve inner product");
                            return {"||w||=" + fmt(w.norm()), "Eigen SO(3) quaternion rotation"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string qs = harness::num_str(q.w(), 17) + "," +
                                harness::num_str(q.x(), 17) + "," +
                                harness::num_str(q.y(), 17) + "," +
                                harness::num_str(q.z(), 17);
                            auto req = harness::topic_problem("geom.transform_3d", {{"kind", "so3"}, {"q", qs},
                                 {"v", harness::vec_csv(v, 17)}});
                            Mat R = q.toRotationMatrix();
                            Eigen::Vector3d rv = R * v;
                            harness::cjson exp = {
                                {"matrix", harness::mat_json(R)},
                                {"R_v", harness::vec_json(rv)},
                                {"norm_error", 0.0}};
                            return harness::make_problem_contract("Quaternions.Rotation", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        } else if (kind == 2) {
            int n = 3 + (i % 4);
            double theta = 0.27 * i - 0.8;
            add_alg_ext("ComplexAlgebra.DeMoivre", "easy",
                        "De Moivre identity, roots of unity and geometric series in C",
                        "n=" + std::to_string(n) + ", theta=" + fmt(theta),
                        "(cos+i sin)^n=cos(n theta)+i sin(n theta), sum roots of unity = 0",
                        "std::complex pow/polar + direct trig",
                        [=]() -> Outcome {
                            Cplx z(std::cos(theta), std::sin(theta));
                            Cplx zn = std::pow(z, n);
                            Cplx trig(std::cos(n * theta), std::sin(n * theta));
                            check_true(std::abs(zn - trig) < 1e-9, "De Moivre failed");
                            Cplx sum(0, 0);
                            for (int k = 0; k < n; ++k) {
                                Cplx w = std::polar(1.0, 2.0 * M_PI * k / n);
                                check_true(std::abs(std::pow(w, n) - Cplx(1, 0)) < 1e-9,
                                           "nth root of unity not a root");
                                sum += w;
                            }
                            check_true(std::abs(sum) < 1e-9, "sum of roots of unity nonzero");
                            Cplx geo(0, 0), term(1, 0);
                            for (int k = 0; k < n; ++k) { geo += term; term *= z; }
                            Cplx closed = (Cplx(1, 0) - std::pow(z, n)) / (Cplx(1, 0) - z);
                            check_true(std::abs(geo - closed) < 1e-8 * (1.0 + std::abs(geo)),
                                       "complex geometric sum identity");
                            return {"n=" + std::to_string(n), "std::complex De Moivre"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string ts = harness::num_str(theta, 17);
                            std::string expr = "(cos(" + ts + ")+i*sin(" + ts +
                                "))^" + std::to_string(n);
                            harness::ProblemSpec req = harness::calc_problem(expr, "expand");
                            harness::cjson exp = {
                                {"re", std::cos(n * theta)},
                                {"im", std::sin(n * theta)}};
                            return harness::make_problem_contract("ComplexAlgebra.DeMoivre", req, exp.dump(), "complex_scalar", 1e-6, 1e-6);
                        });
        } else {
            Cplx a(0.6 + 0.1 * (i % 3), 0.2), b(-0.3, 0.4 + 0.05 * (i % 2));
            Cplx c(0.2, -0.5), d(0.9, 0.1 + 0.03 * (i % 3));
            if (std::abs(a * d - b * c) < 0.2) d += Cplx(0.7, 0.2);
            Cplx z1(0.4, 0.3), z2(-0.2, 0.7), z3(1.1, -0.3), z4(0.5, -0.8);
            add_alg_ext("ComplexGeometry.Mobius", "advanced",
                        "Mobius transformation maps the complex plane bijectively and preserves cross ratio",
                        "T(z)=(az+b)/(cz+d), four sample points",
                        "T(T^{-1}(z))=z and cross ratio invariant",
                        "std::complex arithmetic + cross-ratio identity",
                        [=]() -> Outcome {
                            auto T = [=](Cplx z) { return (a * z + b) / (c * z + d); };
                            Cplx det = a * d - b * c;
                            check_true(std::abs(det) > 1e-6, "singular Mobius map");
                            Cplx w = T(z1);
                            Cplx back = (d * w - b) / (-c * w + a);
                            check_true(std::abs(back - z1) < 1e-9 * (1.0 + std::abs(z1)),
                                       "Mobius inverse failed");
                            auto cr = [](Cplx u, Cplx v, Cplx ww, Cplx q) {
                                return ((u - ww) * (v - q)) / ((u - q) * (v - ww));
                            };
                            Cplx cr0 = cr(z1, z2, z3, z4);
                            Cplx cr1 = cr(T(z1), T(z2), T(z3), T(z4));
                            check_true(std::abs(cr0 - cr1) < 1e-8 * (1.0 + std::abs(cr0)),
                                       "cross ratio not invariant under Mobius map");
                            check_true(std::abs(T(z1) - T(z2)) > 1e-9 ||
                                       std::abs(z1 - z2) < 1e-12, "Mobius map not injective");
                            return {"|det|=" + fmt(std::abs(det)), "complex Mobius/cross-ratio"};
                        },
                        [=]() -> harness::ProblemContract {
                            auto req = harness::topic_problem("geom.complex_plane", {{"case", "mobius"},
                                 {"a", ext_cstr(a, 17)},
                                 {"b", ext_cstr(b, 17)},
                                 {"c", ext_cstr(c, 17)},
                                 {"d", ext_cstr(d, 17)},
                                 {"z1", ext_cstr(z1, 17)},
                                 {"z2", ext_cstr(z2, 17)},
                                 {"z3", ext_cstr(z3, 17)},
                                 {"z4", ext_cstr(z4, 17)}});
                            Cplx w = (a * z1 + b) / (c * z1 + d);
                            harness::cjson exp = {
                                {"re", w.real()}, {"im", w.imag()}};
                            return harness::make_problem_contract("ComplexGeometry.Mobius", req, exp.dump(), "complex_scalar", 1e-6, 1e-6);
                        });
        }
    });
}



// ---------------------------------------------------------------------------
// Multivariate identities and complex series (20)
// ---------------------------------------------------------------------------
void register_alg_multivar_identities() {
    harness::lazy_loop("algebra", 20, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-mvid-" + std::to_string(i));
        int kind = i % 3;
        if (kind == 0) {
            long x = rng.uniform_int(-4, 4), y = rng.uniform_int(-4, 4), z = rng.uniform_int(-4, 4);
            if (x == 0 && y == 0 && z == 0) x = 1;
            add_alg_ext("MultivariateAlgebra.Identities", "intermediate",
                        "Three-variable sum-of-cubes factorization x^3+y^3+z^3-3xyz",
                        "x=" + std::to_string(x) + ", y=" + std::to_string(y) + ", z=" + std::to_string(z),
                        "(x+y+z)(x^2+y^2+z^2-xy-yz-zx) equals left side exactly",
                        "exact 64-bit integer arithmetic",
                        [=]() -> Outcome {
                            long lhs = x * x * x + y * y * y + z * z * z - 3 * x * y * z;
                            long rhs = (x + y + z) * (x * x + y * y + z * z - x * y - y * z - z * x);
                            check_true(lhs == rhs, "sum-of-cubes factorization failed");
                            long sum = x + y + z;
                            long cube_lhs = sum * sum * sum - (x * x * x + y * y * y + z * z * z);
                            long cube_rhs = 3 * (x + y) * (y + z) * (z + x);
                            check_true(cube_lhs == cube_rhs, "symmetric cube identity failed");
                            return {"lhs=" + std::to_string(lhs), "multivariate cubic identity"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string expr =
                                "(x+y+z)*(x^2+y^2+z^2-x*y-y*z-z*x)";
                            harness::ProblemSpec req = harness::calc_problem(expr, "expand");
                            harness::cjson samples = harness::cjson::array();
                            auto add_sample = [&](double xv, double yv, double zv) {
                                double val = xv * xv * xv + yv * yv * yv +
                                    zv * zv * zv - 3.0 * xv * yv * zv;
                                harness::cjson vars = {
                                    {"x", xv}, {"y", yv}, {"z", zv}};
                                samples.push_back(
                                    {{"vars", vars}, {"value", val}});
                            };
                            add_sample(static_cast<double>(x), static_cast<double>(y),
                                       static_cast<double>(z));
                            add_sample(1.0, 2.0, 3.0);
                            add_sample(-2.0, 0.5, 1.5);
                            return harness::make_problem_contract("MultivariateAlgebra.Identities", req, samples.dump(), "symbolic_samples", 1e-6, 1e-6);
                        });
        } else if (kind == 1) {
            Mat M = random_int_mat(rng, 3, 3, -2, 2);
            Mat A = (M + M.transpose()) * 0.5;
            Eigen::Vector3d x(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            Eigen::Vector3d v(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            if (v.norm() < 0.5) v = Eigen::Vector3d(1, 0, -1);
            add_alg_ext("MultivariateAlgebra.QuadraticForms", "advanced",
                        "Gradient and Hessian of a 3-variable quadratic form x^T A x",
                        "symmetric 3x3 A and integer vector x",
                        "directional derivative matches 2(Ax).v, Hessian equals 2A",
                        "Eigen matrix-vector algebra + central difference",
                        [=]() -> Outcome {
                            double h = 1e-5;
                            auto q = [&](const Eigen::Vector3d& p) { return p.dot(A * p); };
                            double fd = (q(x + h * v) - q(x - h * v)) / (2.0 * h);
                            double exact = 2.0 * (A * x).dot(v);
                            check_true(std::abs(fd - exact) <= 1e-5 * (1.0 + std::abs(exact)),
                                       "quadratic form directional derivative mismatch");
                            check_true((A - A.transpose()).norm() <= 1e-10, "quadratic form not symmetric");
                            double value = q(x);
                            double explicit_sum = 0;
                            for (int r = 0; r < 3; ++r)
                                for (int c = 0; c < 3; ++c)
                                    explicit_sum += x(r) * A(r, c) * x(c);
                            check_true(std::abs(value - explicit_sum) <= 1e-9 * (1.0 + std::abs(value)),
                                       "quadratic form expansion mismatch");
                            return {"q=" + fmt(value), "Eigen 3-variable quadratic form"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string expr = ext_quadratic_form_expr(A);
                            harness::ProblemSpec req = harness::calc_problem(expr, "expand");
                            harness::cjson samples = harness::cjson::array();
                            auto add_q = [&](double xv, double yv, double zv) {
                                Eigen::Vector3d p(xv, yv, zv);
                                double val = p.dot(A * p);
                                harness::cjson vars = {
                                    {"x", xv}, {"y", yv}, {"z", zv}};
                                samples.push_back(
                                    {{"vars", vars}, {"value", val}});
                            };
                            add_q(x(0), x(1), x(2));
                            add_q(1.0, -1.0, 0.5);
                            add_q(-2.0, 1.5, 0.25);
                            return harness::make_problem_contract("MultivariateAlgebra.QuadraticForms", req, samples.dump(), "symbolic_samples", 1e-6, 1e-6);
                        });
        } else {
            double mod = 0.35 + 0.08 * (i % 4);
            Cplx z = std::polar(mod, 0.4 + 0.3 * i);
            int N = 12 + 3 * (i % 5);
            add_alg_ext("ComplexAlgebra.Series", "intermediate",
                        "Complex geometric series converges to 1/(1-z) with sharp remainder bound",
                        "|z|=" + fmt(mod) + ", N=" + std::to_string(N),
                        "|partial_sum - 1/(1-z)| <= |z|^(N+1)/|1-z|",
                        "std::complex arithmetic + repeated product",
                        [=]() -> Outcome {
                            Cplx partial(0, 0), term(1, 0);
                            for (int k = 0; k <= N; ++k) {
                                partial += term;
                                term *= z;
                            }
                            Cplx closed = Cplx(1, 0) / (Cplx(1, 0) - z);
                            double err = std::abs(partial - closed);
                            double bound = std::pow(mod, N + 1) / std::abs(Cplx(1, 0) - z);
                            check_true(err <= bound + 1e-12, "geometric remainder bound violated");
                            check_true(err <= 1e-3 * (1.0 + std::abs(closed)),
                                       "series error not small enough");
                            // Partial fraction identity for two simple complex poles.
                            Cplx a = 0.2 + 0.1 * i, b = -0.4 + 0.2 * i;
                            if (std::abs(a - b) < 1e-6) b += Cplx(1, 0);
                            Cplx r1 = 1.0 / (a - b), r2 = 1.0 / (b - a);
                            Cplx s = 0.3 - 0.2 * i;
                            Cplx f = Cplx(1, 0) / ((s - a) * (s - b));
                            Cplx pf = r1 / (s - a) + r2 / (s - b);
                            check_true(std::abs(f - pf) <= 1e-9 * (1.0 + std::abs(f)),
                                       "complex partial fraction identity failed");
                            return {"err=" + fmt(err) + ", bound=" + fmt(bound),
                                    "complex series and partial fractions"};
                        },
                        [=]() -> harness::ProblemContract {
                            Cplx partial(0, 0), term(1, 0);
                            for (int k = 0; k <= N; ++k) {
                                partial += term;
                                term *= z;
                            }
                            std::string expr = "sum((" + ext_cstr(z, 15) +
                                ")^k,k=0," + std::to_string(N) + ")";
                            harness::ProblemSpec req = harness::calc_problem(expr, "sum");
                            harness::cjson exp = {
                                {"re", partial.real()}, {"im", partial.imag()}};
                            return harness::make_problem_contract("ComplexAlgebra.Series", req, exp.dump(), "complex_scalar", 1e-6, 1e-6);
                        });
        }
    });
}

} // namespace

void mb_algebra_ext_part3() {
    register_alg_quaternion_mobius();
    register_alg_multivar_identities();
}

