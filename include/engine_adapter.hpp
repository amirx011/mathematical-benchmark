// SPDX-License-Identifier: GPL-3.0-or-later
// Engine adapter interface shared by every math core.
#pragma once

#include "capability_manifest.hpp"
#include "problem_spec.hpp"

#include <memory>
#include <string>

#include <nlohmann/json.hpp>

namespace engine {

struct EngineResponse {
    enum class Status {
        Ok,
        NotSupported,
        Rejected,
        RuntimeError,
        Timeout,
        Crash,
        OOM
    };

    Status status = Status::RuntimeError;
    nlohmann::json normalized_answer = nlohmann::json::object();
    std::string raw_request;
    std::string raw_response;
    std::string diagnostic;
    double wall_ms = 0.0;
    double engine_ms = 0.0; // Adapter-reported engine compute time, if available.
    double ipc_ms = 0.0;    // Transport/overhead portion of wall_ms, if available.

    // Report metadata. Generic adapters can leave the defaults; the runner
    // treats status == Ok as a structurally valid normalized answer.
    std::string backend;
    std::string route;
    std::string engine_status;

    // Optional engine-neutral validation metadata. Adapter-specific fields
    // live in this JSON object instead of adding adapter-specific members to
    // the core response type.
    nlohmann::json raw_metadata = nlohmann::json::object();

    bool meta_bool(const char* key, bool fallback = false) const {
        if (!raw_metadata.is_object()) return fallback;
        auto it = raw_metadata.find(key);
        if (it == raw_metadata.end() || it->is_null()) return fallback;
        if (it->is_boolean()) return it->get<bool>();
        return fallback;
    }
    std::string meta_string(const char* key, const std::string& fallback = "") const {
        if (!raw_metadata.is_object()) return fallback;
        auto it = raw_metadata.find(key);
        if (it == raw_metadata.end() || !it->is_string()) return fallback;
        return it->get<std::string>();
    }
    void set_meta(const char* key, bool value) {
        if (!raw_metadata.is_object()) raw_metadata = nlohmann::json::object();
        raw_metadata[key] = value;
    }
    void set_meta(const char* key, const std::string& value) {
        if (!raw_metadata.is_object()) raw_metadata = nlohmann::json::object();
        raw_metadata[key] = value;
    }
};

// Engines implement `solve` with a per-case timeout in milliseconds.
// Capability support is declared independently by the engine's manifest.
class IMathEngine {
public:
    virtual ~IMathEngine() = default;
    virtual std::string id() const = 0;
    virtual std::string version() const = 0;
    virtual std::string bridge_version() const { return ""; }
    virtual bool declares_supported(const std::string& capability_id) const {
        return manifest().resolve(capability_id).supported();
    }
    virtual const capability_manifest::Manifest& manifest() const = 0;
    // Optional startup handshake used to establish transport and discover the
    // engine version before reports are written. Implementations that are
    // always ready can keep the default.
    virtual bool handshake(std::string& error) {
        (void)error;
        return true;
    }
    virtual EngineResponse solve(const harness::ProblemSpec& prob, int timeout_ms) = 0;
};

// Generic stdin/stdout JSONL adapter for external engines. Keeps one worker
// process alive across calls so per-case process startup is not measured.
class SubprocessAdapter : public IMathEngine {
public:
    SubprocessAdapter(std::string id, std::string command,
                      std::string manifest_path = std::string(),
                      std::string version_hint = std::string(),
                      long long mem_limit_mb = 0);
    ~SubprocessAdapter() override;

    SubprocessAdapter(const SubprocessAdapter&) = delete;
    SubprocessAdapter& operator=(const SubprocessAdapter&) = delete;

    std::string id() const override { return id_; }
    std::string version() const override;
    std::string bridge_version() const override;
    const capability_manifest::Manifest& manifest() const override { return manifest_; }
    bool handshake(std::string& error) override;
    EngineResponse solve(const harness::ProblemSpec& prob, int timeout_ms) override;

private:
    struct Impl;
    std::string id_;
    std::string command_;
    std::string version_hint_;
    capability_manifest::Manifest manifest_;
    std::unique_ptr<Impl> impl_;
};

} // namespace engine
