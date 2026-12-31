// SPDX-License-Identifier: GPL-3.0-or-later
// Numerical methods suite (NUM-0001..1500): canonical ProblemSpec/OracleSpec
// contracts for root finding, interpolation, numerical differentiation,
// quadrature, optimization, floating-point conditioning/cancellation/backward
// error, and numerical linear algebra. Independent reference values come from
// local C++ numerical algorithms and closed-form identities; no external math
// engine is used as an oracle.
#include "numerical_builders_math.hpp"

#include <string>
#include <utility>

namespace {

using numerical_suite::CaseData;

void emit(const CaseData& c) {
    numerical::emit_numerical_case(c.capability, c.operation, c.params, c.expected,
                                   c.input, c.validation_method, c.abs_tol,
                                   c.rel_tol);
}

void materialize_numerical_case(int index) {
    struct Block {
        int count;
        CaseData (*build)(int);
    };
    const Block blocks[] = {
        {100, numerical_suite::build_bisection},
        {100, numerical_suite::build_newton},
        {100, numerical_suite::build_secant},
        {50, numerical_suite::build_brent},
        {50, numerical_suite::build_multiroot},
        {80, numerical_suite::build_lagrange},
        {80, numerical_suite::build_divided_differences},
        {80, numerical_suite::build_chebyshev},
        {80, numerical_suite::build_runge},
        {80, numerical_suite::build_spline},
        {50, numerical_suite::build_forward_diff},
        {40, numerical_suite::build_central_diff},
        {40, numerical_suite::build_richardson},
        {50, numerical_suite::build_gauss_legendre},
        {40, numerical_suite::build_gauss_kronrod},
        {30, numerical_suite::build_romberg},
        {30, numerical_suite::build_adaptive_simpson},
        {30, numerical_suite::build_linear_programming},
        {35, numerical_suite::build_kkt_qp},
        {35, numerical_suite::build_convex_2d},
        {40, numerical_suite::build_gradient_newton},
        {50, numerical_suite::build_conditioning},
        {50, numerical_suite::build_cancellation},
        {50, numerical_suite::build_backward_error},
        {20, numerical_suite::build_linear_solve},
        {20, numerical_suite::build_linear_inverse},
        {20, numerical_suite::build_linear_lu},
        {15, numerical_suite::build_linear_qr},
        {15, numerical_suite::build_linear_cholesky},
        {15, numerical_suite::build_linear_eigen},
        {10, numerical_suite::build_linear_svd},
        {15, numerical_suite::build_linear_least_squares},
    };
    if (index < 0) throw harness::ValidationError("negative numerical test index");
    int remaining = index;
    for (const Block& block : blocks) {
        if (remaining < block.count) {
            emit(block.build(remaining));
            return;
        }
        remaining -= block.count;
    }
    throw harness::ValidationError("numerical test index out of range");
}

} // namespace

void register_numerical_suite() {
    harness::lazy_loop("numerical", 1500, [](int index) {
        materialize_numerical_case(index);
    });
}
