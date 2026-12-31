// SPDX-License-Identifier: GPL-3.0-or-later
// In-process Infinit adapter: public adapter entry points.
#include "infinit_internal.hpp"

namespace infinit_adapter {

using namespace detail;

InfinitAdapter::InfinitAdapter(std::string manifest_path) {
    std::string path = manifest_path;
    if (path == "adapters/infinit/manifest.json")
        path = capability_manifest::find_repo_path(path);
    manifest_ = capability_manifest::Manifest::from_file(path);
}

std::string InfinitAdapter::version() const {
    const char* v = ::ode_core_version();
    return v ? std::string(v) : std::string();
}

std::string InfinitAdapter::bridge_version() const {
    const char* v = ::infinit_core_bridge_version();
    return v ? std::string(v) : std::string();
}

engine::EngineResponse InfinitAdapter::solve(const harness::ProblemSpec& prob, int timeout_ms) {
    engine::EngineResponse r;
    std::string backend = operation_backend(prob);
    bool calc = backend == "calc";
    r.backend = backend;
    r.route = operation_route(prob, backend);
    try {
        r.raw_request = build_infinit_request(prob, backend);
    } catch (const std::exception& e) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = std::string("request construction failed: ") + e.what();
        return r;
    }
    auto start = std::chrono::steady_clock::now();
    CallOutcome live = call_live(calc, r.raw_request, timeout_ms);
    auto end = std::chrono::steady_clock::now();
    r.wall_ms = std::chrono::duration<double, std::milli>(end - start).count();
    if (live.timed_out) {
        r.status = engine::EngineResponse::Status::Timeout;
        r.diagnostic = live.error;
        r.raw_response = json{{"ok", false}, {"error", live.error}}.dump();
        return r;
    }
    if (!live.parsed) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = live.error;
        r.raw_response = json{{"ok", false}, {"error", live.error}}.dump();
        r.raw_metadata = json::object();
        r.set_meta("null_pointer", live.null_pointer);
    } else {
        fill_native_metadata(r, live.data, calc, prob);
    }
    return r;
}

engine::EngineResponse InfinitAdapter::response_from_recorded(
    const harness::ProblemSpec& prob, const std::string& response_json,
    const std::string& call_error) const {
    engine::EngineResponse r;
    std::string backend = operation_backend(prob);
    bool calc = backend == "calc";
    r.backend = backend;
    r.route = operation_route(prob, backend);
    try {
        r.raw_request = build_infinit_request(prob, backend);
    } catch (...) {
        r.raw_request = "{}";
    }
    if (!call_error.empty()) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = call_error;
        r.raw_response = json{{"ok", false}, {"error", call_error}}.dump();
        r.set_meta("null_pointer", call_error.find("null pointer") != std::string::npos);
        return r;
    }
    try {
        json data = json::parse(response_json);
        fill_native_metadata(r, data, calc, prob);
    } catch (const std::exception& e) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = std::string("core response parse failure: ") + e.what();
        r.raw_response = json{{"ok", false}, {"error", "core response parse failure"}}.dump();
    } catch (...) {
        r.status = engine::EngineResponse::Status::RuntimeError;
        r.diagnostic = "core response parse failure: unknown error";
        r.raw_response = json{{"ok", false}, {"error", "core response parse failure"}}.dump();
    }
    return r;
}

} // namespace infinit_adapter
