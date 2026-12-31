// SPDX-License-Identifier: GPL-3.0-or-later
// statistics_suite suite materializer and registration.
#include "statistics_suite_helpers.hpp"

namespace {

using namespace stats_gen;


void materialize_statistics_case(int index) {
    const int local = index; // STA-0001..2000 -> zero-based 0..1999
    if (local < 360) {
        build_discrete_case(local);
    } else if (local < 780) {
        build_continuous_case(local - 360);
    } else if (local < 920) {
        build_conditioning_case(local - 780);
    } else if (local < 1120) {
        build_descriptive_case(local - 920);
    } else if (local < 1480) {
        build_hypothesis_base_case(local - 1120);
    } else if (local < 1650) {
        build_markov_moments_case(local - 1480);
    } else if (local < 1680) {
        build_more_distributions_case(local - 1650);
    } else if (local < 1820) {
        build_estimation_case(local - 1680);
    } else if (local < 1960) {
        build_extra_hypothesis_case(local - 1820);
    } else {
        build_regression_case(local - 1960);
    }
}

} // namespace

void register_statistics_suite() {
    harness::lazy_loop("statistics", 2000, [](int index) {
        materialize_statistics_case(index);
    });
}
