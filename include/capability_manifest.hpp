// SPDX-License-Identifier: GPL-3.0-or-later
// Per-engine capability manifest loader and resolver.
//
// Each engine owns a manifest.json under adapters/<engine>/ with ordered
// category/subcase rules. Support is decided independently of answer
// correctness; a capability missing from the manifest resolves to
// NOT_IMPLEMENTED (stale manifest) and fails verification.
#pragma once

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

namespace capability_manifest {

enum class State { Supported, NotImplemented, NotExposed };

struct Decision {
    State state = State::NotImplemented;
    std::string reason;
    bool supported() const { return state == State::Supported; }
};

inline std::string state_name(State s) {
    switch (s) {
    case State::Supported: return "SUPPORTED";
    case State::NotImplemented: return "NOT_IMPLEMENTED";
    case State::NotExposed: return "NOT_EXPOSED";
    }
    return "UNKNOWN";
}

inline State parse_state(const std::string& s) {
    if (s == "SUPPORTED" || s == "Supported" || s == "supported") return State::Supported;
    if (s == "NOT_EXPOSED" || s == "NotExposed" || s == "not_exposed") return State::NotExposed;
    if (s == "NOT_IMPLEMENTED" || s == "NotImplemented") return State::NotImplemented;
    throw std::runtime_error("capability manifest: unknown state '" + s + "'");
}

inline const char* schema_version() { return "2"; }

class Manifest {
public:
    struct Rule {
        std::string capability;
        int subcase_mod = 0;
        int subcase_rem = 0;
        State state = State::Supported;
        std::string reason;
    };

    Manifest() = default;

    static Manifest from_file(const std::string& path) {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("cannot open capability manifest: " + path);
        std::ostringstream ss;
        ss << in.rdbuf();
        Manifest m;
        try {
            m.load_json(nlohmann::json::parse(ss.str()));
        } catch (const std::exception& e) {
            throw std::runtime_error("invalid capability manifest " + path + ": " + e.what());
        }
        m.source_path_ = path;
        return m;
    }

    static Manifest from_json(const nlohmann::json& j) {
        Manifest m;
        m.load_json(j);
        return m;
    }

    void load_json(const nlohmann::json& j) {
        if (!j.is_object()) throw std::runtime_error("manifest root must be an object");
        schema_version_ = j.value("schema_version", std::string("2"));
        engine_ = j.value("engine", std::string(""));
        if (!j.contains("rules") || !j["rules"].is_array())
            throw std::runtime_error("manifest missing rules array");
        rules_.clear();
        exact_rules_.clear();
        fallback_rules_.clear();
        for (const auto& r : j["rules"]) {
            if (!r.is_object() || !r.contains("capability") || !r.contains("state"))
                throw std::runtime_error("manifest rule missing capability/state");
            Rule rule;
            rule.capability = r["capability"].get<std::string>();
            rule.state = parse_state(r["state"].get<std::string>());
            rule.reason = r.value("reason", std::string(""));
            rule.subcase_mod = r.value("subcase_mod", 0);
            rule.subcase_rem = r.value("subcase_rem", 0);
            const std::string key = rule.capability;
            // First rule wins for exact matches, matching the historical
            // linear-scan behavior.
            exact_rules_.emplace(key, rule);
            fallback_rules_[key].push_back(rule);
            rules_.push_back(std::move(rule));
        }
    }

    Decision resolve(const std::string& capability_id, int category_index = 0) const {
        // Stable matching: explicit capability keys (including a '#' subcase
        // tag) are matched first, independent of test registration order.
        auto exact = exact_rules_.find(capability_id);
        if (exact != exact_rules_.end()) {
            return Decision{exact->second.state, exact->second.reason};
        }
        std::string cat = capability_id;
        const auto hash = cat.find('#');
        if (hash != std::string::npos) cat = cat.substr(0, hash);
        auto fallback = fallback_rules_.find(cat);
        if (fallback != fallback_rules_.end()) {
            for (const auto& rule : fallback->second) {
                if (rule.subcase_mod > 0) {
                    int idx = category_index % rule.subcase_mod;
                    if (idx != rule.subcase_rem) continue;
                }
                return Decision{rule.state, rule.reason};
            }
        }
        return Decision{State::NotImplemented, "capability missing from manifest"};
    }

    const std::vector<Rule>& rules() const { return rules_; }
    const std::string& engine() const { return engine_; }
    const std::string& schema_version_value() const { return schema_version_; }
    const std::string& source_path() const { return source_path_; }

private:
    std::string schema_version_ = "2";
    std::string engine_;
    std::string source_path_;
    std::vector<Rule> rules_;
    std::unordered_map<std::string, Rule> exact_rules_;
    std::unordered_map<std::string, std::vector<Rule>> fallback_rules_;
};

inline std::string capability_state_text(const Decision& d) {
    std::string state = state_name(d.state);
    if (!d.reason.empty()) state += ": " + d.reason;
    return state;
}

// Locate a repository-relative path from the current working directory first
// (normal invocations from the repository root), then relative to this header
// (unit tests and tools launched from build directories).
inline std::string find_repo_path(const std::string& relative) {
    namespace fs = std::filesystem;
    std::error_code ec;
    fs::path p(relative);
    if (fs::exists(p, ec)) return p.string();
    fs::path here = fs::path(__FILE__).parent_path();
    for (int up = 0; up < 4; ++up) {
        fs::path candidate = here / relative;
        if (fs::exists(candidate, ec)) return candidate.string();
        here = here.parent_path();
    }
    return relative;
}

inline Manifest load_manifest(const std::string& path) {
    return Manifest::from_file(path);
}

// Backwards-compatible convenience resolver backed by the engine-neutral
// fixture manifest. Callers that need engine-specific decisions should load
// the engine's manifest explicitly through IMathEngine::manifest().
inline Decision resolve(const std::string& capability_id, int category_index = 0) {
    static const Manifest m = Manifest::from_file(find_repo_path("tests/fixtures/sample_manifest.json"));
    return m.resolve(capability_id, category_index);
}

} // namespace capability_manifest
