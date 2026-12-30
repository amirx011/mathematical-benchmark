// SPDX-License-Identifier: GPL-3.0-or-later
// GSL polynomial root helper shared by algebra and geometry.
#pragma once

#include "math_common.hpp"

#include <gsl/gsl_errno.h>
#include <gsl/gsl_poly.h>

#include <stdexcept>
#include <vector>

namespace ml {

// GSL polynomial root finder for real coefficient polynomials (ascending order).
inline std::vector<Cplx> roots_gsl(const std::vector<double>& coeff_asc) {
    size_t n = coeff_asc.size();
    while (n > 1 && coeff_asc[n - 1] == 0) --n;
    if (n <= 1) return {};
    if (n == 2) return {Cplx(-coeff_asc[0] / coeff_asc[1], 0)};
    std::vector<double> asc(coeff_asc.begin(), coeff_asc.begin() + n);
    std::vector<double> z(2 * (n - 1), 0);
    gsl_poly_complex_workspace* ws = gsl_poly_complex_workspace_alloc(n);
    int rc = gsl_poly_complex_solve(asc.data(), n, ws, z.data());
    gsl_poly_complex_workspace_free(ws);
    if (rc != GSL_SUCCESS) throw std::runtime_error("GSL polynomial solver failed");
    std::vector<Cplx> roots;
    roots.reserve(n - 1);
    for (size_t i = 0; i < n - 1; ++i) roots.emplace_back(z[2 * i], z[2 * i + 1]);
    return roots;
}

} // namespace ml
