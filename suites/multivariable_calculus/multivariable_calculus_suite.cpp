// SPDX-License-Identifier: GPL-3.0-or-later
// multivariable_calculus_suite suite materializer and registration.
#include "multivariable_calculus_suite_helpers.hpp"

namespace {

using namespace mvc_gen;


void materialize_mvc_case(int index) {
    if (index < 280) {
        build_partial_case(index);
    } else if (index < 560) {
        build_hessian_case(index - 280);
    } else if (index < 720) {
        const int j = index - 560;
        if (j < 100) build_chain_explicit_case(j);
        else build_chain_partial_case(j - 100);
    } else if (index < 880) {
        build_implicit_case(index - 720);
    } else if (index < 1080) {
        build_critical_case(index - 880);
    } else if (index < 1240) {
        build_potential_case(index - 1080);
    } else if (index < 1400) {
        build_coordinates_case(index - 1240);
    } else if (index < 1660) {
        build_integral_case(index - 1400);
    } else if (index < 1860) {
        build_kkt_case(index - 1660);
    } else {
        build_vector_case(index - 1860);
    }
}

} // namespace

void register_multivariable_calculus_suite() {
    harness::lazy_loop("multivariable_calculus", 2000, [](int index) {
        materialize_mvc_case(index);
    });
}
