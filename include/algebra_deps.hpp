// SPDX-License-Identifier: GPL-3.0-or-later
// Third-party dependency header for algebra suites.
#pragma once

#include "math_common.hpp"
#include "math_autodiff_helpers.hpp"
#include "math_quadrature_helpers.hpp"
#include "math_gmp_helpers.hpp"
#include "math_gsl_poly_helpers.hpp"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/SVD>
#include <Eigen/QR>
#include <Eigen/LU>
#include <Eigen/Cholesky>
#include <Eigen/Geometry>

#include <gmpxx.h>
#include <boost/multiprecision/mpfr.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/tools/roots.hpp>
#include <boost/math/tools/toms748_solve.hpp>
#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <boost/math/quadrature/tanh_sinh.hpp>
#include <boost/math/special_functions/zeta.hpp>
#include <boost/math/differentiation/autodiff.hpp>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_poly.h>
#include <gsl/gsl_deriv.h>
#include <gsl/gsl_integration.h>

#include <array>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace ml {

inline double gsl_func_wrapper(double x, void* p) {
    return (*static_cast<const std::function<double(double)>*>(p))(x);
}

inline double deriv(const std::function<double(double)>& f, double x, double h = 1e-5) {
    gsl_function F;
    F.function = &gsl_func_wrapper;
    F.params = const_cast<std::function<double(double)>*>(&f);
    double res = 0, err = 0;
    int rc = gsl_deriv_central(&F, x, h, &res, &err);
    if (rc != GSL_SUCCESS) throw std::runtime_error("gsl_deriv_central failed");
    return res;
}

inline double deriv_higher(const std::function<double(double)>& f, double x, int order) {
    if (order == 0) return f(x);
    if (order == 1) return deriv(f, x, 1e-5);
    double h = (order == 2) ? 1e-4 : (order == 3 ? 2e-3 : 4e-3);
    std::function<double(double)> df = [&](double t) { return deriv_higher(f, t, order - 1); };
    return deriv(df, x, h);
}

inline Cplx complex_deriv(const std::function<Cplx(Cplx)>& f, Cplx z, double h = 1e-5) {
    const double y = z.imag();
    std::function<double(double)> fr = [&](double x) { return f(Cplx(x, y)).real(); };
    std::function<double(double)> fi = [&](double x) { return f(Cplx(x, y)).imag(); };
    return Cplx(deriv(fr, z.real(), h), deriv(fi, z.real(), h));
}

inline Cplx complex_deriv2(const std::function<Cplx(Cplx)>& f, Cplx z, double h = 1e-4) {
    const double y = z.imag();
    std::function<double(double)> fr = [&](double x) { return f(Cplx(x, y)).real(); };
    std::function<double(double)> fi = [&](double x) { return f(Cplx(x, y)).imag(); };
    return Cplx(deriv_higher(fr, z.real(), 2), deriv_higher(fi, z.real(), 2));
}

inline double quad_boost(const std::function<double(double)>& f, double a, double b) {
    double error = 0;
    double res = boost::math::quadrature::gauss_kronrod<double, 61>::integrate(f, a, b, 15, 1e-11, &error);
    return res;
}

inline double integrate_gsl(const std::function<double(double)>& f, double a, double b, double eps = 1e-10) {
    gsl_integration_workspace* ws = gsl_integration_workspace_alloc(2000);
    gsl_function F;
    F.function = &gsl_func_wrapper;
    F.params = const_cast<std::function<double(double)>*>(&f);
    double result = 0, err = 0;
    int rc = gsl_integration_qags(&F, a, b, eps, eps, 2000, ws, &result, &err);
    gsl_integration_workspace_free(ws);
    if (rc != GSL_SUCCESS) throw std::runtime_error("gsl_integration_qags failed");
    return result;
}

template <typename Fn>
inline double boost_bisect(Fn f, double a, double b, int bits = 60) {
    auto r = boost::math::tools::bisect(f, a, b, boost::math::tools::eps_tolerance<double>(bits));
    return (r.first + r.second) / 2;
}

template <typename Fn>
inline double limit_mpfr(Fn f, double x0, int side = 0) {
    using boost::multiprecision::mpfr_float_100;
    mpfr_float_100 xm = x0;
    mpfr_float_100 h("1e-25");
    mpfr_float_100 v;
    if (side > 0) v = mpfr_float_100(f(xm + h));
    else if (side < 0) v = mpfr_float_100(f(xm - h));
    else v = (mpfr_float_100(f(xm + h)) + mpfr_float_100(f(xm - h))) / 2;
    return v.convert_to<double>();
}

template <typename Fn>
inline double limit_inf_mpfr(Fn f, int sign_of_inf = 1) {
    using boost::multiprecision::mpfr_float_100;
    mpfr_float_100 xm = (sign_of_inf >= 0) ? mpfr_float_100("1e30") : mpfr_float_100("-1e30");
    mpfr_float_100 v = f(xm);
    return v.convert_to<double>();
}

// Eigen polynomial root finder (companion-matrix fallback, also supports complex coefficients).
inline std::vector<Cplx> roots_eigen_complex(const std::vector<Cplx>& coeff_asc) {
    size_t n = coeff_asc.size();
    while (n > 1 && std::abs(coeff_asc[n - 1]) < 1e-15) --n;
    if (n <= 1) return {};
    if (n == 2) return {-coeff_asc[0] / coeff_asc[1]};
    size_t deg = n - 1;
    CMat comp = CMat::Zero(deg, deg);
    for (size_t i = 1; i < deg; ++i) comp(i, i - 1) = 1.0;
    for (size_t i = 0; i < deg; ++i) comp(i, deg - 1) = -coeff_asc[i] / coeff_asc[deg];
    Eigen::ComplexEigenSolver<CMat> es(comp, false);
    std::vector<Cplx> roots;
    for (int i = 0; i < es.eigenvalues().size(); ++i) roots.push_back(es.eigenvalues()(i));
    return roots;
}

inline double root_residual_scale_real(const std::vector<double>& c, double x) {
    double s = 0, p = 1;
    for (double v : c) {
        s += std::abs(v) * p;
        p *= std::abs(x) + 1.0;
    }
    return std::max(1.0, s);
}

inline void check_poly_roots_real(const std::vector<double>& coeff_asc, const std::vector<Cplx>& roots,
                                  double tol = 1e-6, const std::string& msg = "polynomial root residual") {
    size_t expected = coeff_asc.size() - 1;
    while (expected > 0 && std::abs(coeff_asc[expected]) < 1e-15) --expected;
    if (roots.size() != expected) {
        throw harness::ValidationError(msg + ": root count mismatch: got " +
                                       std::to_string(roots.size()) + ", expected " + std::to_string(expected));
    }
    for (const auto& r : roots) {
        Cplx val = poly_eval_complex(std::vector<Cplx>(coeff_asc.begin(), coeff_asc.end()), r);
        if (std::abs(val) > tol * std::max(1.0, root_residual_scale_real(coeff_asc, std::abs(r)))) {
            std::ostringstream os;
            os << msg << ": |p(" << r << ")|=" << std::abs(val);
            throw harness::ValidationError(os.str());
        }
    }
}

inline void check_poly_roots_complex(const std::vector<Cplx>& coeff_asc, const std::vector<Cplx>& roots,
                                     double tol = 1e-6, const std::string& msg = "complex polynomial root residual") {
    size_t expected = coeff_asc.size() - 1;
    while (expected > 0 && std::abs(coeff_asc[expected]) < 1e-14) --expected;
    if (roots.size() != expected) throw harness::ValidationError(msg + ": root count mismatch");
    double scale = 0;
    for (const auto& c : coeff_asc) scale = std::max(scale, std::abs(c));
    for (const auto& r : roots) {
        Cplx val = poly_eval_complex(coeff_asc, r);
        if (std::abs(val) > tol * std::max(1.0, scale * std::pow(std::abs(r) + 1.0, static_cast<double>(expected)))) {
            throw harness::ValidationError(msg + ": residual too large");
        }
    }
}

} // namespace ml
