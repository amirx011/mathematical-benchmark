// SPDX-License-Identifier: GPL-3.0-or-later
// pde_suite suite materializer and registration.
#include "pde_suite_helpers.hpp"

namespace {

using namespace pde_gen;


void materialize_pde_case(int index) {
    struct Block {
        int count;
        CaseData (*build)(int);
    };
    const Block blocks[] = {
        {40, build_classify},
        {40, build_classify_var},
        {70, build_first_order},
        {70, build_characteristics},
        {50, build_separation},
        {80, build_heat_series},
        {80, build_wave_series},
        {50, build_laplace_series},
        {50, build_heat_kernel},
        {40, build_disk},
        {40, build_annulus},
        {40, build_sphere},
        {30, build_burgers},
        {30, build_quasilinear},
        {20, build_heat_numeric},
        {20, build_wave_numeric},
        {20, build_mol},
        {20, build_poisson_numeric},
        {50, build_laplace_transform},
        {50, build_inverse_laplace},
        {50, build_transform_derivatives},
        {50, build_convolution},
        {50, build_fourier_transform},
        {80, build_helmholtz},
        {80, build_dalembert},
        {100, build_fourier_series},
        {80, build_parseval},
        {60, build_step_and_impulse},
        {40, build_z_transform},
        {20, build_discrete_convolution},
    };
    if (index < 0) throw harness::ValidationError("negative PDE test index");
    int remaining = index;
    for (const Block& block : blocks) {
        if (remaining < block.count) {
            emit(block.build(remaining));
            return;
        }
        remaining -= block.count;
    }
    throw harness::ValidationError("PDE test index out of range");
}

} // namespace

void register_pde_suite() {
    harness::lazy_loop("pde", 1500, [](int index) {
        materialize_pde_case(index);
    });
}
