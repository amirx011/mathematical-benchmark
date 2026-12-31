// SPDX-License-Identifier: GPL-3.0-or-later
// complex_analysis_suite suite materializer and registration.
#include "complex_analysis_suite_helpers.hpp"

namespace {

using namespace complex_gen;


void materialize_complex_case(int index) {
    if (index < 180) {
        emit(build_arithmetic(index));
    } else if (index < 330) {
        emit(build_division(index - 180));
    } else if (index < 450) {
        emit(build_powers(index - 330));
    } else if (index < 570) {
        emit(build_modulus_arg(index - 450));
    } else if (index < 690) {
        emit(build_de_moivre(index - 570));
    } else if (index < 810) {
        emit(build_roots_of_unity(index - 690));
    } else if (index < 910) {
        emit(build_branch_cuts(index - 810));
    } else if (index < 1060) {
        emit(build_transcendental(index - 910));
    } else if (index < 1180) {
        emit(build_mobius(index - 1060));
    } else if (index < 1240) {
        emit(build_conformal(index - 1180));
    } else if (index < 1310) {
        emit(build_cauchy_riemann(index - 1240));
    } else if (index < 1380) {
        emit(build_harmonic(index - 1310));
    } else if (index < 1450) {
        emit(build_transcendental_topic(index - 1380));
    } else if (index < 1500) {
        emit(build_cauchy_integral(index - 1450));
    } else if (index < 1570) {
        emit(build_residue(index - 1500));
    } else if (index < 1840) {
        emit(build_complex_roots(index - 1570));
    } else {
        emit(build_api_gaps(index - 1840));
    }
}

} // namespace

void register_complex_analysis_suite() {
    harness::lazy_loop("complex_analysis", 2000, [](int index) {
        materialize_complex_case(index);
    });
}
