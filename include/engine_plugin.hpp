// SPDX-License-Identifier: GPL-3.0-or-later
// Native engine plugin ABI.
//
// A plugin is a shared library exporting:
//   extern "C" engine::IMathEngine* mb_create_engine();
// and optionally:
//   extern "C" void mb_destroy_engine(engine::IMathEngine*);
//
// The engine returned by mb_create_engine() owns its manifest and version
// reporting. The host keeps the shared library loaded for the lifetime of the
// process.
#pragma once

#include "engine_adapter.hpp"

extern "C" {
engine::IMathEngine* mb_create_engine();
void mb_destroy_engine(engine::IMathEngine* engine);
}

namespace engine {

// Load a native engine plugin shared library. On success returns a ready
// engine and stores the dlopen handle in handle_owner. On failure returns
// nullptr and sets error.
std::shared_ptr<IMathEngine> load_engine_library(const std::string& path,
                                                 std::string& error,
                                                 std::shared_ptr<void>& handle_owner);

} // namespace engine
