// SPDX-License-Identifier: GPL-3.0-or-later
// Boost.Math autodiff helpers shared by suite domains.
#pragma once

#include "math_common.hpp"

#include <boost/math/constants/constants.hpp>
#include <boost/math/differentiation/autodiff.hpp>

#include <array>

namespace ml {

using boost::math::constants::pi;

template <size_t Order, typename Fn>
inline std::array<double, Order + 1> autodiff_derivs(const Fn& f, double x) {
    auto xf = boost::math::differentiation::make_fvar<double, Order>(x);
    auto y = f(xf);
    std::array<double, Order + 1> out{};
    for (size_t k = 0; k <= Order; ++k) out[k] = y.derivative(k);
    return out;
}

} // namespace ml
