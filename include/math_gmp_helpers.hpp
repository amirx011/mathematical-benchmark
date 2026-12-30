// SPDX-License-Identifier: GPL-3.0-or-later
// GMP/MPFR exact and high-precision helpers shared by algebra and linear algebra.
#pragma once

#include "math_common.hpp"

#include <gmpxx.h>
#include <boost/multiprecision/mpfr.hpp>

#include <string>

namespace ml {

using mpfr100 = boost::multiprecision::number<boost::multiprecision::mpfr_float_backend<100>>;

inline std::string fraction_str(const mpq_class& q) {
    mpz_class n = q.get_num(), d = q.get_den();
    if (d == 1) return n.get_str();
    return n.get_str() + "/" + d.get_str();
}

} // namespace ml
