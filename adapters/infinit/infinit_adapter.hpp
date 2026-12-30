// SPDX-License-Identifier: GPL-3.0-or-later
// In-process adapter for the Infinit core (libodecore C ABI).
#pragma once

#include "engine_adapter.hpp"

#include <string>

#include <infinit_assistant_core.h>

namespace infinit_adapter {

class InfinitAdapter : public engine::IMathEngine {
public:
    explicit InfinitAdapter(std::string manifest_path = "adapters/infinit/manifest.json");

    std::string id() const override { return "infinit"; }
    std::string version() const override;
    const capability_manifest::Manifest& manifest() const override { return manifest_; }

    engine::EngineResponse solve(const harness::ProblemSpec& prob, int timeout_ms) override;

    // Test hook: build an EngineResponse from a recorded raw core payload
    // without touching the live core. Applies the same parsing/extraction.
    engine::EngineResponse response_from_recorded(const harness::ProblemSpec& prob,
                                                  const std::string& response_json,
                                                  const std::string& call_error = "") const;

    std::string bridge_version() const override;

private:
    capability_manifest::Manifest manifest_;
};

} // namespace infinit_adapter
