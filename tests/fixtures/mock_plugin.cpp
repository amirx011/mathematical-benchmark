// SPDX-License-Identifier: GPL-3.0-or-later
// Minimal native engine plugin fixture used to test --engine-lib loading.
#include "engine_adapter.hpp"

#include <csignal>
#include <cstdlib>
#include <string>
#include <unistd.h>

namespace {

bool env_matches_test(const char* name, const std::string& test_id) {
    const char* value = std::getenv(name);
    return value && *value && test_id == value;
}

class MockPluginEngine final : public engine::IMathEngine {
public:
    MockPluginEngine()
        : manifest_(capability_manifest::Manifest::from_file(
              capability_manifest::find_repo_path(
                  "tests/fixtures/sample_manifest.json"))) {}

    std::string id() const override { return "plugin-mock"; }
    std::string version() const override { return "plugin-1.0"; }
    std::string bridge_version() const override { return "plugin-bridge-1.0"; }
    const capability_manifest::Manifest& manifest() const override { return manifest_; }

    engine::EngineResponse solve(const harness::ProblemSpec& prob, int) override {
        // Deterministic fault injection for worker-isolation integration tests.
        if (env_matches_test("MB_PLUGIN_CRASH_TEST", prob.test_id))
            std::raise(SIGSEGV);
        if (env_matches_test("MB_PLUGIN_HANG_TEST", prob.test_id)) {
            for (;;) pause();
        }
        if (env_matches_test("MB_PLUGIN_OOM_TEST", prob.test_id))
            std::raise(SIGKILL);
        engine::EngineResponse r;
        r.status = engine::EngineResponse::Status::NotSupported;
        r.backend = "plugin";
        r.route = prob.operation;
        r.diagnostic = "mock plugin engine does not implement requests";
        r.raw_request = "{}";
        r.raw_response = "{\"status\":\"NotSupported\"}";
        return r;
    }

private:
    capability_manifest::Manifest manifest_;
};

} // namespace

extern "C" engine::IMathEngine* mb_create_engine() {
    return new MockPluginEngine();
}

extern "C" void mb_destroy_engine(engine::IMathEngine* engine) {
    delete engine;
}
