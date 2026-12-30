// SPDX-License-Identifier: GPL-3.0-or-later
// Native engine plugin loader (dlopen/dlsym).
#include "engine_plugin.hpp"

#include <dlfcn.h>

#include <memory>
#include <string>
#include <utility>

namespace engine {
namespace {

struct DlHandle {
    void* handle = nullptr;
    ~DlHandle() {
        if (handle) dlclose(handle);
    }
};

using CreateFn = IMathEngine* (*)();
using DestroyFn = void (*)(IMathEngine*);

} // namespace

std::shared_ptr<IMathEngine> load_engine_library(const std::string& path,
                                                 std::string& error,
                                                 std::shared_ptr<void>& handle_owner) {
    dlerror();
    void* h = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!h) {
        const char* e = dlerror();
        error = e ? e : "dlopen failed";
        return nullptr;
    }
    auto holder = std::make_shared<DlHandle>();
    holder->handle = h;
    dlerror();
    void* create_sym = dlsym(h, "mb_create_engine");
    const char* sym_err = dlerror();
    if (sym_err || !create_sym) {
        error = std::string("missing mb_create_engine symbol: ") + (sym_err ? sym_err : "null");
        return nullptr;
    }
    CreateFn create_fn = reinterpret_cast<CreateFn>(create_sym);
    void* destroy_sym = dlsym(h, "mb_destroy_engine");
    DestroyFn destroy_fn = nullptr;
    if (destroy_sym) destroy_fn = reinterpret_cast<DestroyFn>(destroy_sym);
    IMathEngine* raw = nullptr;
    try {
        raw = create_fn();
    } catch (const std::exception& e) {
        error = std::string("mb_create_engine threw: ") + e.what();
        return nullptr;
    } catch (...) {
        error = "mb_create_engine threw an unknown exception";
        return nullptr;
    }
    if (!raw) {
        error = "mb_create_engine returned null";
        return nullptr;
    }
    std::shared_ptr<IMathEngine> engine(raw, [destroy_fn, holder](IMathEngine* p) {
        if (!p) return;
        if (destroy_fn) destroy_fn(p);
        else delete p;
    });
    // Keep the dlopen handle alive for the engine deleter and process lifetime.
    handle_owner = holder;
    return engine;
}

} // namespace engine
