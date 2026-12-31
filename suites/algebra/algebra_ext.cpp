// SPDX-License-Identifier: GPL-3.0-or-later
// algebra_ext suite registration part 1.
#include "algebra_ext_helpers.hpp"

namespace {


// ---------------------------------------------------------------------------
// Complex-coefficient polynomial roots (25)
// ---------------------------------------------------------------------------
void register_alg_complex_poly() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-cpoly-" + std::to_string(i));
        int deg = 2 + (i % 4);
        std::vector<Cplx> roots;
        for (int k = 0; k < deg; ++k) {
            double re = 0.5 * rng.uniform_int(-4, 4);
            double im = 0.5 * rng.uniform_int(-4, 4);
            if (std::abs(Cplx(re, im)) < 0.25) re += 1.25 + 0.3 * k;
            roots.emplace_back(re, im);
        }
        Cplx lead(1.0 + 0.25 * (i % 3), -0.35 + 0.15 * (i % 4));
        if (std::abs(lead) < 0.2) lead = Cplx(1.0, 0.5);
        auto coeffs = cpoly_from_roots(roots, lead);
        add_alg_ext("ComplexAlgebra.Polynomials",
                    deg >= 4 ? "advanced" : "intermediate",
                    "Find all complex roots of a polynomial with complex coefficients",
                    "degree=" + std::to_string(deg) + ", complex coefficients",
                    "residual |p(r)| ~ 0, Vieta sums match, all constructed roots recovered",
                    "Eigen companion ComplexEigenSolver + polynomial evaluation",
                    [=]() -> Outcome {
                        auto found = roots_eigen_complex(coeffs);
                        check_poly_roots_complex(coeffs, found, 1e-6,
                                                 "complex polynomial root residual");
                        size_t n = coeffs.size() - 1;
                        check_true(found.size() == n, "root count mismatch");
                        Cplx sum(0, 0), prod(1, 0), target_sum(0, 0), target_prod(1, 0);
                        for (const auto& r : found) { sum += r; prod *= r; }
                        for (const auto& r : roots) { target_sum += r; target_prod *= r; }
                        double scale_sum = 1.0 + std::abs(target_sum);
                        double scale_prod = 1.0 + std::abs(target_prod);
                        check_true(std::abs(sum - (-coeffs[n - 1] / coeffs[n])) <
                                       1e-5 * scale_sum,
                                   "Vieta root sum mismatch");
                        Cplx vieta_prod = ((n % 2 == 0) ? Cplx(1, 0) : Cplx(-1, 0)) *
                                          coeffs[0] / coeffs[n];
                        check_true(std::abs(prod - vieta_prod) < 1e-5 * scale_prod,
                                   "Vieta root product mismatch");
                        check_true(std::abs(sum - target_sum) < 1e-5 * scale_sum,
                                   "recovered root sum mismatch");
                        check_true(std::abs(prod - target_prod) < 1e-5 * scale_prod,
                                   "recovered root product mismatch");
                        return {"deg=" + std::to_string(deg), "Eigen complex polynomial" };
                    },
                    [=]() -> harness::ProblemContract {
                        std::string poly = ext_poly_expr_z(coeffs, 12);
                        harness::ProblemSpec req = harness::calc_problem(
                            "solve_complex(" + poly + ", z)", "solve_complex");
                        harness::cjson exp = harness::cjson::array();
                        for (const auto& r : roots)
                            exp.push_back(harness::cjson::array({r.real(), r.imag()}));
                        return harness::make_problem_contract("ComplexAlgebra.Polynomials", req, exp.dump(), "root_set", 1e-6, 1e-6, false, false);
                    });
    });
}


void register_alg_complex_analysis() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-canalysis-" + std::to_string(i));
        int kind = i % 5;
        const int group = i / 5;
        if (kind == 0) {
            Cplx a(0.5 * rng.uniform_int(-2, 2), 0.25 * rng.uniform_int(-2, 2));
            Cplx b(0.2 * rng.uniform_int(-3, 3), 0.3 * rng.uniform_int(-2, 2));
            Cplx z0(0.4 + 0.1 * group, -0.3 + 0.2 * group);
            auto f = [=](Cplx z) { return z * z * z + a * z * z + b * z + Cplx(1, -1); };
            add_alg_ext("ComplexAnalysis.Derivatives", "advanced",
                        "Analytic derivative of a complex polynomial via GSL real-part differentiation",
                        "f(z)=z^3+a z^2+b z+(1-i) at z0", "f'(z0)=3z0^2+2a z0+b",
                        "GSL central difference on real/imag parts",
                        [=]() -> Outcome {
                            Cplx d = complex_deriv(f, z0, 1e-5);
                            Cplx exact = 3.0 * z0 * z0 + 2.0 * a * z0 + b;
                            check_true(std::abs(d - exact) <= 1e-4 * (1.0 + std::abs(exact)),
                                       "complex derivative mismatch: diff=" + fmt(std::abs(d - exact)));
                            Cplx xstep = (f(z0 + Cplx(1e-6, 0)) - f(z0)) / Cplx(1e-6, 0);
                            Cplx ystep = (f(z0 + Cplx(0, 1e-6)) - f(z0)) / Cplx(0, 1e-6);
                            check_true(std::abs(xstep - ystep) < 1e-4 * (1.0 + std::abs(exact)),
                                       "Cauchy-Riemann along x and y disagree");
                            return {"|f'(z0)|=" + fmt(std::abs(exact)), "GSL complex derivative"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string fstr = "z^3 + " + ext_clit(a, 17) + "*z^2 + " +
                                               ext_clit(b, 17) + "*z + (1-i)";
                            auto req = harness::topic_problem("analysis.complex", {{"case", "cauchy_riemann"}, {"f", fstr},
                                 {"z0", ext_cstr(z0, 17)}});
                            double ar = a.real(), ai = a.imag(), br = b.real();
                            std::string ux = "3*x^2 - 3*y^2 + (" +
                                             harness::num_str(2.0 * ar, 17) + ")*x + (" +
                                             harness::num_str(-2.0 * ai, 17) + ")*y + (" +
                                             harness::num_str(br, 17) + ")";
                            return harness::make_problem_contract("ComplexAnalysis.Derivatives", req, harness::cjson(ux).dump(), "symbolic", 1e-7, 1e-7);
                        });
        } else if (kind == 1) {
            int k = 2 + (i % 3);
            Cplx c(0.2 * rng.uniform_int(-2, 2), 0.1 * rng.uniform_int(-2, 2));
            double x0 = 0.3 + 0.1 * group, y0 = -0.2 + 0.05 * group;
            auto f = [=](Cplx z) { return std::pow(z, k) + c * z * z; };
            add_alg_ext("ComplexAnalysis.Harmonic", "advanced",
                        "Real and imaginary parts of a holomorphic function satisfy Laplace's equation",
                        "f(z)=z^" + std::to_string(k) + "+c z^2", "u_xx+u_yy=0, v_xx+v_yy=0",
                        "GSL second derivatives of real/imag parts",
                        [=]() -> Outcome {
                            auto u = [&](double x, double y) { return f(Cplx(x, y)).real(); };
                            auto v = [&](double x, double y) { return f(Cplx(x, y)).imag(); };
                            std::function<double(double)> ux = [&](double x) { return u(x, y0); };
                            std::function<double(double)> uy = [&](double y) { return u(x0, y); };
                            std::function<double(double)> vx = [&](double x) { return v(x, y0); };
                            std::function<double(double)> vy = [&](double y) { return v(x0, y); };
                            double lap_u = deriv_higher(ux, x0, 2) + deriv_higher(uy, y0, 2);
                            double lap_v = deriv_higher(vx, x0, 2) + deriv_higher(vy, y0, 2);
                            double scale = 1.0 + std::pow(std::abs(x0) + std::abs(y0), k);
                            check_true(std::abs(lap_u) < 2e-2 * scale, "u not harmonic: " + fmt(lap_u));
                            check_true(std::abs(lap_v) < 2e-2 * scale, "v not harmonic: " + fmt(lap_v));
                            Cplx d = complex_deriv(f, Cplx(x0, y0));
                            Cplx exact = double(k) * std::pow(Cplx(x0, y0), k - 1) + 2.0 * c * Cplx(x0, y0);
                            check_true(std::abs(d - exact) < 1e-3 * (1.0 + std::abs(exact)),
                                       "holomorphic derivative mismatch");
                            return {"Laplace residual=" + fmt(lap_u), "GSL harmonic check"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string fstr = "z^" + std::to_string(k) + " + " +
                                               ext_clit(c, 17) + "*z^2";
                            auto req = harness::topic_problem("analysis.complex", {{"case", "harmonic"}, {"f", fstr},
                                 {"x0", x0}, {"y0", y0}});
                            double cr = c.real();
                            std::string uxx;
                            if (k == 2) {
                                uxx = harness::num_str(2.0 + 2.0 * cr, 17);
                            } else if (k == 3) {
                                uxx = "6*x + (" + harness::num_str(2.0 * cr, 17) + ")";
                            } else {
                                uxx = "12*x^2 - 12*y^2 + (" +
                                      harness::num_str(2.0 * cr, 17) + ")";
                            }
                            return harness::make_problem_contract("ComplexAnalysis.Harmonic", req, harness::cjson(uxx).dump(), "symbolic", 1e-7, 1e-7);
                        });
        } else if (kind == 2) {
            double mag = 0.5 + 0.35 * (group + 1);
            double arg = -2.5 + 0.4 * i;
            Cplx w = std::polar(mag, arg);
            int branch = (i % 3) - 1;
            add_alg_ext("ComplexAnalysis.Transcendental", "intermediate",
                        "Solve exp(z)=w on a specified logarithmic branch and verify inverse identities",
                        "|w|=" + fmt(mag) + ", arg(w)=" + fmt(arg) + ", branch k=" + std::to_string(branch),
                        "exp(z)=w, exp(log w)=w, sin^2+cos^2=1",
                        "std::complex log/exp/sin/cos",
                        [=]() -> Outcome {
                            Cplx z = std::log(w) + Cplx(0, 2.0 * M_PI * branch);
                            Cplx ew = std::exp(z);
                            check_true(std::abs(ew - w) < 1e-9 * (1.0 + std::abs(w)),
                                       "exp(log w + 2 pi i k) != w");
                            Cplx lz = std::log(std::exp(z));
                            check_true(std::abs(std::exp(lz) - w) < 1e-9 * (1.0 + std::abs(w)),
                                       "log branch inverse residual");
                            Cplx th = 0.3 * i - 0.7;
                            Cplx sinth = std::sin(th), costh = std::cos(th);
                            check_true(std::abs(sinth * sinth + costh * costh - Cplx(1, 0)) < 1e-10,
                                       "complex Pythagorean identity failed");
                            check_true(std::abs(std::sin(std::asin(w)) - w) < 1e-7 * (1.0 + std::abs(w)),
                                       "complex asin inverse residual");
                            return {"arg(z)=" + fmt(z.imag()), "complex transcendental branches"};
                        },
                        [=]() -> harness::ProblemContract {
                            Cplx z = std::log(w) + Cplx(0, 2.0 * M_PI * branch);
                            auto req = harness::topic_problem("analysis.complex", {{"case", "transcendental"}, {"z0", ext_cstr(z, 15)}});
                            harness::cjson exp = harness::cjson::object();
                            exp["sin(z0)"] = ext_cstr(std::sin(z), 15);
                            exp["cos(z0)"] = ext_cstr(std::cos(z), 15);
                            exp["sinh(z0)"] = ext_cstr(std::sinh(z), 15);
                            exp["cosh(z0)"] = ext_cstr(std::cosh(z), 15);
                            exp["ln(z0)"] = ext_cstr(std::log(z), 15);
                            return harness::make_problem_contract("ComplexAnalysis.Transcendental", req, exp.dump(), "named_values", 1e-5, 1e-5, false, true);
                        });
        } else if (kind == 3) {
            double R = 2.0;
            Cplx a(0.3 * (group % 3 - 1) + 0.2, 0.25 * (group % 2) + 0.1);
            Cplx c(1.0, -0.5);
            auto f = [=](Cplx z) { return z * z * z + c * z + Cplx(0.5, 0.25); };
            add_alg_ext("ComplexAnalysis.CauchyIntegral", "advanced",
                        "Cauchy integral formula via GSL quadrature on a circle",
                        "f(z)=z^3+c z+0.5+0.25i, a inside |z|=2",
                        "(1/2pi i) contour f(z)/(z-a) dz = f(a)",
                        "GSL qags + complex parametrization",
                        [=]() -> Outcome {
                            Cplx integral(contour_real(f, R, a.real(), a.imag()),
                                          contour_imag(f, R, a.real(), a.imag()));
                            Cplx expected = 2.0 * Cplx(0, 1) * M_PI * f(a);
                            check_true(std::abs(integral - expected) <= 1e-4 * (1.0 + std::abs(expected)),
                                       "Cauchy integral mismatch: " + fmt(std::abs(integral - expected)));
                            return {"error=" + fmt(std::abs(integral - expected)), "GSL Cauchy integral"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string fstr = "z^3 + " + ext_clit(c, 15) + "*z + " +
                                               ext_clit(Cplx(0.5, 0.25), 15);
                            auto req = harness::topic_problem("analysis.complex", {{"case", "cauchy_integral"}, {"f", fstr},
                                 {"z0", ext_cstr(a, 15)}, {"R", R}});
                            Cplx val = 2.0 * Cplx(0, 1) * M_PI * f(a);
                            harness::cjson exp = harness::cjson::object();
                            exp["2*pi*i*f(z0)"] = ext_cstr(val, 15);
                            return harness::make_problem_contract("ComplexAnalysis.CauchyIntegral", req, exp.dump(), "named_values", 2e-5, 2e-5, false, true);
                        });
        } else {
            double R = 2.0;
            Cplx a(0.25 + 0.2 * group, 0.35);
            add_alg_ext("ComplexAnalysis.Residue", "advanced",
                        "Residue theorem for z/(z^2-a^2) inside |z|=2 with two simple poles",
                        "a=(" + fmt(a.real()) + "," + fmt(a.imag()) + "), R=2",
                        "contour integral = 2 pi i * (res(a)+res(-a)) = 2 pi i",
                        "GSL qags contour quadrature + residue sum",
                        [=]() -> Outcome {
                            auto g = [=](Cplx z) { return z / (z * z - a * a); };
                            Cplx direct;
                            direct.real(integrate_gsl([&](double t) {
                                Cplx z(R * std::cos(t), R * std::sin(t));
                                Cplx dz(-R * std::sin(t), R * std::cos(t));
                                return (g(z) * dz).real();
                            }, 0.0, 2.0 * M_PI, 1e-9));
                            direct.imag(integrate_gsl([&](double t) {
                                Cplx z(R * std::cos(t), R * std::sin(t));
                                Cplx dz(-R * std::sin(t), R * std::cos(t));
                                return (g(z) * dz).imag();
                            }, 0.0, 2.0 * M_PI, 1e-9));
                            Cplx expected(0.0, 2.0 * M_PI);
                            check_true(std::abs(direct - expected) <= 1e-5 * (1.0 + 2.0 * M_PI),
                                       "residue integral mismatch: " + fmt(std::abs(direct - expected)));
                            return {"residue_sum=1", "GSL residue theorem contour"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string fstr = "z/((z - " + ext_clit(a, 15) +
                                               ")*(z + " + ext_clit(a, 15) + "))";
                            auto req = harness::topic_problem("analysis.complex", {{"case", "residue"}, {"f", fstr},
                                 {"z0", ext_cstr(a, 15)}, {"order", 1}, {"r", 0.1}});
                            harness::cjson exp = harness::cjson::object();
                            exp["Res(f, z0)"] = 0.5;
                            exp["contour residue"] = 0.5;
                            return harness::make_problem_contract("ComplexAnalysis.Residue", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        }
    });
}


// ---------------------------------------------------------------------------
// Multivariate (x,y,z) polynomial systems and elimination (30)
// ---------------------------------------------------------------------------
void register_alg_multivariate_systems() {
    harness::lazy_loop("algebra", 30, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-multivar-" + std::to_string(i));
        int kind = i % 3;
        if (kind == 0) {
            int x0 = rng.uniform_int(-4, 4), y0 = rng.uniform_int(-4, 4), z0 = rng.uniform_int(-4, 4);
            if (x0 == y0) y0 += 1;
            if (z0 == x0 || z0 == y0) z0 += 2;
            double s1 = x0 + y0 + z0;
            double s2 = x0 * y0 + x0 * z0 + y0 * z0;
            double s3 = x0 * y0 * z0;
            std::vector<double> cubic = {-s3, s2, -s1, 1.0};
            add_alg_ext("MultivariateSystems.Elimination", "advanced",
                        "Solve symmetric 3-variable system via cubic elimination",
                        "x+y+z=" + fmt(s1) + ", xy+xz+yz=" + fmt(s2) + ", xyz=" + fmt(s3),
                        "roots of t^3-s1 t^2+s2 t-s3 recover {x,y,z}",
                        "GSL cubic roots + Vieta verification",
                        [=]() -> Outcome {
                            auto roots = roots_gsl(cubic);
                            check_true(roots.size() == 3, "cubic root count");
                            std::vector<double> expected = {double(x0), double(y0), double(z0)};
                            std::vector<bool> used(3, false);
                            double sum = 0;
                            for (const auto& r : roots) {
                                check_true(std::abs(r.imag()) <= 1e-6 * (1.0 + std::abs(r)),
                                           "symmetric system root not real");
                                double rr = r.real();
                                sum += rr;
                                int best = -1;
                                double bd = 1e100;
                                for (int k = 0; k < 3; ++k) {
                                    if (used[k]) continue;
                                    double dd = std::abs(rr - expected[k]);
                                    if (dd < bd) { bd = dd; best = k; }
                                }
                                check_true(best >= 0 && bd <= 1e-5 * (1.0 + std::abs(rr)),
                                           "eliminated roots differ from constructed x,y,z");
                                used[best] = true;
                            }
                            check_true(std::abs(sum - s1) <= 1e-6 * (1.0 + std::abs(s1)),
                                       "sum of roots != s1");
                            double pair = 0.0, prod = 1.0;
                            for (size_t u = 0; u < roots.size(); ++u) {
                                prod *= roots[u].real();
                                for (size_t v = u + 1; v < roots.size(); ++v)
                                    pair += roots[u].real() * roots[v].real();
                            }
                            check_true(std::abs(pair - s2) <= 1e-5 * (1.0 + std::abs(s2)),
                                       "pair sum of roots != s2");
                            check_true(std::abs(prod - s3) <= 1e-5 * (1.0 + std::abs(s3)),
                                       "product of roots != s3");
                            return {"s1=" + fmt(s1) + ", roots=3", "GSL cubic elimination"};
                        },
                        [=]() -> harness::ProblemContract {
                            long long S1 = std::llround(s1), S2 = std::llround(s2),
                                      S3 = std::llround(s3);
                            std::string expr = "solve_system([x+y+z=" +
                                std::to_string(S1) + ", x*y+x*z+y*z=" +
                                std::to_string(S2) + ", x*y*z=" + std::to_string(S3) +
                                "], [x,y,z])";
                            harness::ProblemSpec req = harness::calc_problem(expr, "solve_system");
                            harness::cjson rows = harness::cjson::array();
                            int perm[3] = {0, 1, 2};
                            int vals[3] = {x0, y0, z0};
                            std::set<std::string> seen;
                            do {
                                std::string key = std::to_string(vals[perm[0]]) + "|" +
                                                  std::to_string(vals[perm[1]]) + "|" +
                                                  std::to_string(vals[perm[2]]);
                                if (!seen.insert(key).second) continue;
                                rows.push_back({{"x", vals[perm[0]]},
                                                {"y", vals[perm[1]]},
                                                {"z", vals[perm[2]]}});
                            } while (std::next_permutation(perm, perm + 3));
                            harness::cjson exp = {{"solutions", {{"__set__", rows}}}};
                            return harness::make_problem_contract("MultivariateSystems.Elimination", req, exp.dump(), "fields", 1e-6, 1e-6);
                        });
        } else if (kind == 1) {
            int x0 = rng.uniform_int(-3, 3);
            int y0 = 2 * x0 + 1;
            int z0 = x0 * x0 - 1;
            double a = x0 + y0 + z0;
            // Substitute y=2x+1, z=x^2-1 -> x + 2x+1 + x^2-1 = a -> x^2+3x-a=0.
            std::vector<double> quad = {-a, 3.0, 1.0};
            add_alg_ext("MultivariateSystems.Triangular", "advanced",
                        "Solve 3-variable triangular polynomial system by substitution",
                        "x+y+z=" + fmt(a) + ", y-2x=1, z-x^2=-1",
                        "eliminated quadratic x^2+3x-a=0, recovered triples satisfy all three equations",
                        "GSL quadratic + substitution residuals",
                        [=]() -> Outcome {
                            auto roots = roots_gsl(quad);
                            check_true(roots.size() == 2, "quadratic root count");
                            bool matched = false;
                            for (const auto& r : roots) {
                                check_true(std::abs(r.imag()) <= 1e-7, "eliminated root not real");
                                double x = r.real(), y = 2.0 * x + 1.0, z = x * x - 1.0;
                                check_true(std::abs(x + y + z - a) <= 1e-6 * (1.0 + std::abs(a)),
                                           "full system residual");
                                check_true(std::abs(y - 2.0 * x - 1.0) <= 1e-8, "linear equation residual");
                                check_true(std::abs(z - (x * x - 1.0)) <= 1e-8, "quadratic constraint residual");
                                if (std::abs(x - x0) < 1e-6 && std::abs(y - y0) < 1e-6 &&
                                    std::abs(z - z0) < 1e-6) matched = true;
                            }
                            check_true(matched, "constructed solution not among eliminated triples");
                            return {"solutions=2, a=" + fmt(a), "GSL substitution elimination"};
                        },
                        [=]() -> harness::ProblemContract {
                            long long A = std::llround(a);
                            std::string expr = "solve_system([x+y+z=" +
                                std::to_string(A) + ", y-2*x=1, z-x^2=-1], [x,y,z])";
                            harness::ProblemSpec req = harness::calc_problem(expr, "solve_system");
                            long long other = -3 - x0;
                            harness::cjson rows = harness::cjson::array();
                            for (long long xv : {static_cast<long long>(x0), other}) {
                                rows.push_back({{"x", xv},
                                                {"y", 2 * xv + 1},
                                                {"z", xv * xv - 1}});
                            }
                            harness::cjson exp = {{"solutions", {{"__set__", rows}}}};
                            return harness::make_problem_contract("MultivariateSystems.Triangular", req, exp.dump(), "fields", 1e-6, 1e-6);
                        });
        } else {
            Cplx r1(0.4 * rng.uniform_int(-2, 2), 0.3 * rng.uniform_int(-2, 2));
            Cplx r2(0.5 * rng.uniform_int(-2, 2), 0.2 * rng.uniform_int(-2, 2));
            Cplx r3(0.3 * rng.uniform_int(-2, 2), -0.4 * rng.uniform_int(-2, 2));
            if (std::abs(r1 - r3) < 0.1) r3 += Cplx(1.2, 0.4);
            std::vector<Cplx> fr = {r1, r2}, gr = {r1, r3};
            Cplx lead_f(1.0, 0.5), lead_g(2.0, -0.25);
            auto f = cpoly_from_roots(fr, lead_f);
            auto g = cpoly_from_roots(gr, lead_g);
            add_alg_ext("MultivariateSystems.Resultant", "advanced",
                        "Compute resultant via Sylvester determinant and relate to common root",
                        "quadratic complex f=(x-r1)(x-r2), g=(x-r1)(x-r3)",
                        "Res(f,g)=0, Sylvester determinant matches product formula",
                        "Eigen determinant of Sylvester matrix + companion roots",
                        [=]() -> Outcome {
                            // Sylvester matrix (ascending coefficients), size 4.
                            int m = 2, n = 2;
                            CMat S = CMat::Zero(m + n, m + n);
                            // Use descending coefficients for rows.
                            std::vector<Cplx> fd(f.rbegin(), f.rend());
                            std::vector<Cplx> gd(g.rbegin(), g.rend());
                            for (int row = 0; row < n; ++row)
                                for (int k = 0; k <= m; ++k) S(row, row + k) = fd[k];
                            for (int row = 0; row < m; ++row)
                                for (int k = 0; k <= n; ++k) S(n + row, row + k) = gd[k];
                            Cplx res_syl = S.determinant();
                            Cplx product = std::pow(lead_f, n) * std::pow(lead_g, m);
                            for (int k = 0; k < m; ++k)
                                product *= poly_eval_complex(g, fr[k]);
                            check_true(std::abs(res_syl - product) <= 1e-7 * (1.0 + std::abs(product)),
                                       "Sylvester resultant != product formula");
                            check_true(std::abs(res_syl) < 1e-8, "shared root should give zero resultant");
                            auto roots = roots_eigen_complex(f);
                            check_poly_roots_complex(f, roots, 1e-7, "f root residual");
                            bool found_r1 = false;
                            for (const auto& r : roots)
                                if (std::abs(r - r1) < 1e-6) found_r1 = true;
                            check_true(found_r1, "common root missing from f");
                            return {"|Res|=" + fmt(std::abs(res_syl)), "Eigen Sylvester resultant"};
                        },
                        [=]() -> harness::ProblemContract {
                            std::string pstr = ext_factor_poly_expr(fr, lead_f, 15);
                            std::string qstr = ext_factor_poly_expr(gr, lead_g, 15);
                            auto req = harness::topic_problem("geom.resultant_elim", {{"case", "resultant"}, {"p", pstr}, {"q", qstr},
                                 {"var", "x"}});
                            harness::cjson exp = {
                                {"resultant", 0}, {"degree_p", 2}, {"degree_q", 2}};
                            return harness::make_problem_contract("MultivariateSystems.Resultant", req, exp.dump(), "named_values", 1e-6, 1e-6);
                        });
        }
    });
}


// ---------------------------------------------------------------------------
// GMP exact number theory (25)
// ---------------------------------------------------------------------------
void register_alg_gmp_number_theory() {
    harness::lazy_loop("algebra", 25, [=](int i) mutable {
        Rng rng = rng_for("alg-ext-gmp-" + std::to_string(i));
        int kind = i % 5;
        if (kind == 0) {
            long a1 = rng.uniform_int(1000, 9000), b1 = rng.uniform_int(1000, 9000);
            mpz_class a = (mpz_class(a1) * a1 + 7) * (mpz_class(b1) + 11);
            mpz_class b = (mpz_class(b1) * b1 + 3) * (mpz_class(a1) + 5);
            add_alg_ext("NumberTheory.GMP", "intermediate",
                        "Big-integer gcd/lcm identity gcd(a,b)*lcm(a,b)=a*b",
                        "a,b products of ~10^8 factors", "gcd*lcm==a*b and divisibility",
                        "GMP mpz_gcd/mpz_lcm",
                        [=]() -> Outcome {
                            mpz_class g, l;
                            mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
                            mpz_lcm(l.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
                            check_true(g * l == a * b, "gcd*lcm != a*b");
                            check_true(a % g == 0 && b % g == 0, "gcd does not divide");
                            check_true(g > 0, "gcd not positive");
                            check_true(l % a == 0 && l % b == 0, "lcm not common multiple");
                            return {"gcd_digits=" + std::to_string(g.get_str().size()), "GMP gcd/lcm"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class g;
                            mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
                            auto req = harness::topic_problem("discrete.gcd", {{"a", a.get_str()}, {"b", b.get_str()}});
                            harness::cjson exp = {{"gcd", g.get_si()}};
                            return harness::make_problem_contract("NumberTheory.GMP", req, exp.dump(), "fields");
                        });
        } else if (kind == 1) {
            unsigned long m = 8UL + static_cast<unsigned long>(rng.uniform_int(0, 35));
            unsigned long n = 8UL + static_cast<unsigned long>(rng.uniform_int(0, 35));
            add_alg_ext("NumberTheory.GMP", "advanced",
                        "Fibonacci gcd identity gcd(F_m,F_n)=F_gcd(m,n) and Cassini identity",
                        "m=" + std::to_string(m) + ", n=" + std::to_string(n),
                        "GCD of Fibonacci numbers equals Fibonacci of GCD; F_{n+1}F_{n-1}-F_n^2=(-1)^n",
                        "GMP mpz_fib_ui + mpz_gcd",
                        [=]() -> Outcome {
                            mpz_class Fm, Fn, Fg, Fn1, Fn_1, lhs;
                            mpz_fib_ui(Fm.get_mpz_t(), m);
                            mpz_fib_ui(Fn.get_mpz_t(), n);
                            unsigned long g = std::gcd(m, n);
                            mpz_fib_ui(Fg.get_mpz_t(), g);
                            mpz_class got;
                            mpz_gcd(got.get_mpz_t(), Fm.get_mpz_t(), Fn.get_mpz_t());
                            check_true(got == Fg, "Fibonacci gcd identity failed");
                            mpz_fib_ui(Fn1.get_mpz_t(), n + 1);
                            mpz_fib_ui(Fn_1.get_mpz_t(), n - 1);
                            mpz_class Fn2;
                            mpz_fib_ui(Fn2.get_mpz_t(), n);
                            lhs = Fn1 * Fn_1 - Fn2 * Fn2;
                            mpz_class sign = (n % 2 == 0) ? mpz_class(1) : mpz_class(-1);
                            check_true(lhs == sign, "Cassini identity failed");
                            return {"F_gcd digits=" + std::to_string(Fg.get_str().size()), "GMP Fibonacci identities"};
                        },
                        [=]() -> harness::ProblemContract {
                            unsigned long gg = std::gcd(m, n);
                            mpz_class Fg;
                            mpz_fib_ui(Fg.get_mpz_t(), gg);
                            long csign = (n % 2 == 0) ? 1 : -1;
                            auto req = harness::topic_problem("discrete.recurrence", {{"task", "fibonacci_identities"}, {"m", m}, {"n", n}});
                            harness::cjson exp = {{"gcd_fib", Fg.get_si()}, {"cassini", csign}};
                            return harness::make_problem_contract("NumberTheory.GMP", req, exp.dump(), "fields");
                        });
        } else if (kind == 2) {
            const unsigned long primes[5] = {1009, 1013, 1019, 1021, 1031};
            unsigned long p = primes[i % 5];
            unsigned long a = 10UL + static_cast<unsigned long>(rng.uniform_int(0, 500));
            add_alg_ext("NumberTheory.Modular", "intermediate",
                        "Fermat little theorem and modular inverse in a prime field",
                        "p=" + std::to_string(p) + ", a=" + std::to_string(a),
                        "a^(p-1) mod p = 1, a*inv(a) mod p = 1, a^p mod p = a",
                        "GMP mpz_powm + mpz_invert",
                        [=]() -> Outcome {
                            mpz_class A(a), P(p), r, inv;
                            mpz_powm_ui(r.get_mpz_t(), A.get_mpz_t(), p - 1, P.get_mpz_t());
                            check_true(r == 1, "Fermat little theorem failed");
                            int ok = mpz_invert(inv.get_mpz_t(), A.get_mpz_t(), P.get_mpz_t());
                            check_true(ok != 0, "modular inverse does not exist");
                            mpz_class prod = (A * inv) % P;
                            check_true(prod == 1, "a * inv(a) != 1 mod p");
                            mpz_class ap;
                            mpz_powm_ui(ap.get_mpz_t(), A.get_mpz_t(), p, P.get_mpz_t());
                            check_true(ap == A % P, "a^p != a mod p");
                            return {"p=" + std::to_string(p), "GMP prime field"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class A(a), P(p), inv;
                            mpz_invert(inv.get_mpz_t(), A.get_mpz_t(), P.get_mpz_t());
                            auto req = harness::topic_problem("discrete.modinv", {{"a", a}, {"m", p}});
                            harness::cjson exp = {{"inverse", inv.get_si()}};
                            return harness::make_problem_contract("NumberTheory.Modular", req, exp.dump(), "fields");
                        });
        } else if (kind == 3) {
            unsigned long n = 10UL + static_cast<unsigned long>(rng.uniform_int(0, 30));
            unsigned long k = 2UL + static_cast<unsigned long>(rng.uniform_int(0, 8));
            add_alg_ext("NumberTheory.Combinatorics", "easy",
                        "Binomial coefficient Pascal identity with GMP exact integers",
                        "n=" + std::to_string(n) + ", k=" + std::to_string(k),
                        "C(n,k)+C(n,k+1)=C(n+1,k+1), C(n,k)=C(n,n-k)",
                        "GMP mpz_bin_uiui",
                        [=]() -> Outcome {
                            mpz_class a, b, c, sym;
                            mpz_bin_uiui(a.get_mpz_t(), n, k);
                            mpz_bin_uiui(b.get_mpz_t(), n, k + 1);
                            mpz_bin_uiui(c.get_mpz_t(), n + 1, k + 1);
                            check_true(a + b == c, "Pascal identity failed");
                            mpz_bin_uiui(sym.get_mpz_t(), n, n - k);
                            check_true(a == sym, "binomial symmetry failed");
                            mpz_class fac, fact_nk, fact_k;
                            mpz_fac_ui(fac.get_mpz_t(), n);
                            mpz_fac_ui(fact_nk.get_mpz_t(), n - k);
                            mpz_fac_ui(fact_k.get_mpz_t(), k);
                            check_true(fact_nk * fact_k * a == fac, "factorial formula failed");
                            return {"C(" + std::to_string(n) + "," + std::to_string(k) + ") digits=" +
                                    std::to_string(a.get_str().size()), "GMP binomial"};
                        },
                        [=]() -> harness::ProblemContract {
                            mpz_class comb;
                            mpz_bin_uiui(comb.get_mpz_t(), n, k);
                            auto req = harness::topic_problem("discrete.combinations", {{"n", n}, {"k", k}});
                            harness::cjson exp = {{"binomial", comb.get_si()}};
                            return harness::make_problem_contract("NumberTheory.Combinatorics", req, exp.dump(), "fields");
                        });
        } else {
            mpz_class n = mpz_class(1000000) + 37 * i + 1;
            add_alg_ext("NumberTheory.GMP", "easy",
                        "Integer square root remainder identity and primality testing",
                        "n~10^6, composite n^2 and prime candidates",
                        "n=q^2+r, 0<=r<=2q; mpz_probab_prime_p detects primes/composites",
                        "GMP mpz_sqrtrem + mpz_probab_prime_p + mpz_nextprime",
                        [=]() -> Outcome {
                            mpz_class sq = n * n + 12345, q, r;
                            mpz_sqrtrem(q.get_mpz_t(), r.get_mpz_t(), sq.get_mpz_t());
                            check_true(q * q + r == sq, "sqrtrem reconstruction failed");
                            check_true(r >= 0 && r <= 2 * q, "sqrtrem remainder bounds failed");
                            mpz_class prime = (sq * 0) + 1000003 + 2 * i;
                            mpz_class np;
                            mpz_nextprime(np.get_mpz_t(), prime.get_mpz_t());
                            int isp = mpz_probab_prime_p(np.get_mpz_t(), 25);
                            check_true(isp > 0, "nextprime is not prime");
                            mpz_class comp = np * np;
                            int isc = mpz_probab_prime_p(comp.get_mpz_t(), 25);
                            check_true(isc == 0, "composite classified as prime");
                            mpz_class diff = np - prime;
                            check_true(diff >= 0, "nextprime is below input");
                            return {"prime=" + np.get_str(), "GMP primality/sqrtrem"};
                        },
                        [=]() -> harness::ProblemContract {
                            long long nv = n.get_si();
                            bool isp = ext_is_prime_ll(nv);
                            auto req = harness::topic_problem("discrete.isprime", {{"n", nv}});
                            harness::cjson exp = {{"is_prime", isp}};
                            return harness::make_problem_contract("NumberTheory.GMP", req, exp.dump(), "fields");
                        });
        }
    });
}

} // namespace

void mb_algebra_ext_part2();
void mb_algebra_ext_part3();

void register_algebra_ext() {
    register_alg_complex_poly();
    register_alg_complex_analysis();
    register_alg_multivariate_systems();
    register_alg_gmp_number_theory();
    mb_algebra_ext_part2();
    mb_algebra_ext_part3();
}
