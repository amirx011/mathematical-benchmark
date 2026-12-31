// SPDX-License-Identifier: GPL-3.0-or-later
// adversarial_suite suite materializer and registration.
#include "adversarial_suite_helpers.hpp"

namespace {

using namespace adversarial_gen;


void materialize_adversarial_case(int index) {
    struct Block {
        int count;
        CaseData (*build)(int);
    };
    const Block blocks[] = {
        {240, build_legendre},
        {200, build_bessel},
        {70, build_bessel_series},
        {100, build_orthogonal_series},
        {190, build_erf_numeric},
        {150, build_gaussian},
        {120, build_roots},
        {80, build_malformed},
        {80, build_symbolic_identity},
        {60, build_limits},
        {60, build_special_gap},
        {50, build_non_elementary},
        {30, build_wester},
        {50, build_domain_trap},
        {20, build_matrix_trap}
    };
    if (index < 0) throw harness::ValidationError("negative adversarial test index");
    int remaining = index;
    for (const Block& block : blocks) {
        if (remaining < block.count) {
            emit(block.build(remaining));
            return;
        }
        remaining -= block.count;
    }
    throw harness::ValidationError("adversarial test index out of range");
}

} // namespace

void register_adversarial_suite() {
    harness::lazy_loop("adversarial", 1500, [](int index) {
        materialize_adversarial_case(index);
    });
}
