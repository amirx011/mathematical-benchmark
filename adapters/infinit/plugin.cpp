// SPDX-License-Identifier: GPL-3.0-or-later
// Native plugin entry points for the optional standalone Infinit adapter.
#include "infinit_adapter.hpp"

extern "C" engine::IMathEngine* mb_create_engine() {
    return new infinit_adapter::InfinitAdapter();
}

extern "C" void mb_destroy_engine(engine::IMathEngine* engine) {
    delete engine;
}
