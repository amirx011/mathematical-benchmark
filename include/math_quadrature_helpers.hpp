// SPDX-License-Identifier: GPL-3.0-or-later
// Boost.Math tanh-sinh quadrature helpers shared by suite domains.
#pragma once

#include "math_common.hpp"

#include <boost/math/quadrature/tanh_sinh.hpp>

#include <functional>
#include <limits>

namespace ml {

inline boost::math::quadrature::tanh_sinh<double>& integrator() {
    static boost::math::quadrature::tanh_sinh<double> inst;
    return inst;
}

inline double integrate_q(const std::function<double(double)>& f, double a, double b, double tol = 1e-10) {
    double err = 0;
    double val = integrator().integrate(f, a, b, tol, &err);
    return val;
}

inline double integrate_inf_q(const std::function<double(double)>& f, double a, double tol = 1e-9) {
    double err = 0;
    double val = integrator().integrate(f, a, HUGE_VAL, tol, &err);
    return val;
}

} // namespace ml
