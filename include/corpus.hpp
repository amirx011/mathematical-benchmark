// SPDX-License-Identifier: GPL-3.0-or-later
// Neutral JSONL corpus loader and schema validator.
//
// Corpus records retain their original provenance and license metadata while
// wrapping each problem in the same canonical ProblemSpec/OracleSpec shape
// emitted by the benchmark suites. This header performs structural and
// catalog validation only; it does not translate records into engine requests.
#pragma once

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

namespace corpus {

using json = nlohmann::json;

struct Record {
    json raw;
    std::string id;
    std::string source_id;
    std::string domain;
    std::string category;
    std::string difficulty;
    json problem_spec;
    json oracle_spec;
};

struct Catalog {
    std::set<std::string> operations;
    std::set<std::string> comparators;
};

struct Issue {
    std::string source;
    std::string id;
    std::string message;

    std::string text() const {
        std::string out = source;
        if (!source.empty()) out += ": ";
        if (!id.empty()) out += id + ": ";
        out += message;
        return out;
    }
};

struct LoadResult {
    std::vector<Record> records;
    std::vector<Issue> issues;

    bool ok() const { return issues.empty(); }
};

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

inline Catalog load_catalog() {
    Catalog catalog;
    const std::string ops_path = find_repo_path("spec/operations.json");
    const std::string comps_path = find_repo_path("spec/comparators.json");

    std::ifstream ops_in(ops_path);
    if (!ops_in) throw std::runtime_error("cannot open " + ops_path);
    json ops = json::parse(ops_in);
    for (auto it = ops.at("operations").begin(); it != ops.at("operations").end(); ++it)
        catalog.operations.insert(it.key());

    std::ifstream comps_in(comps_path);
    if (!comps_in) throw std::runtime_error("cannot open " + comps_path);
    json comps = json::parse(comps_in);
    for (auto it = comps.at("comparators").begin(); it != comps.at("comparators").end(); ++it)
        catalog.comparators.insert(it.key());
    return catalog;
}

namespace detail {

inline bool valid_id(const std::string& s) {
    if (s.empty()) return false;
    size_t i = 0;
    if (!(s[i] >= 'A' && s[i] <= 'Z')) return false;
    while (i < s.size() && ((s[i] >= 'A' && s[i] <= 'Z') ||
                            (s[i] >= '0' && s[i] <= '9') || s[i] == '_'))
        ++i;
    if (i == 0 || i >= s.size() || s[i] != '-') return false;
    ++i;
    if (i >= s.size()) return false;
    for (; i < s.size(); ++i)
        if (!(s[i] >= '0' && s[i] <= '9')) return false;
    return true;
}

inline bool nonempty_string(const json& j, const char* key) {
    return j.contains(key) && j[key].is_string() && !j[key].get<std::string>().empty();
}

inline bool allowed_domain(const std::string& d) {
    static const std::set<std::string> domains = {
        "ALG", "ODE", "GEO", "LA", "CAL", "STA", "MVC",
        "DSC", "CMP", "PDE", "NUM", "ADV"};
    return domains.count(d) != 0;
}

inline bool allowed_difficulty(const std::string& d) {
    return d == "easy" || d == "intermediate" || d == "advanced" || d == "edge";
}

inline void add_issue(std::vector<Issue>& issues, const std::string& source,
                      const std::string& id, const std::string& message) {
    issues.push_back(Issue{source, id, message});
}

} // namespace detail

inline std::vector<Issue> validate_record_json(const json& j, const Catalog& catalog,
                                               const std::string& source = "",
                                               int line = 0) {
    std::vector<Issue> issues;
    std::string label = source;
    if (line > 0) label += ":" + std::to_string(line);
    std::string id = (j.is_object() && j.contains("id") && j["id"].is_string())
                         ? j["id"].get<std::string>() : "";
    auto bad = [&](const std::string& msg) {
        detail::add_issue(issues, label, id, msg);
    };

    if (!j.is_object()) {
        bad("record must be a JSON object");
        return issues;
    }

    static const char* required_strings[] = {
        "id", "source_id", "domain", "category", "difficulty", "input",
        "source", "source_url", "source_ref", "license", "redistribution_note",
        "conversion_notes", "oracle_kind", "validation", "schema_license"};
    for (const char* key : required_strings)
        if (!detail::nonempty_string(j, key))
            bad(std::string("missing or empty string field '") + key + "'");

    if (detail::nonempty_string(j, "id") && !detail::valid_id(j["id"].get<std::string>()))
        bad("id does not match canonical ID pattern");
    if (detail::nonempty_string(j, "source_id") &&
        !detail::valid_id(j["source_id"].get<std::string>()))
        bad("source_id does not match canonical ID pattern");
    if (j.contains("schema_license") && j["schema_license"].is_string() &&
        j["schema_license"].get<std::string>() != "GPL-3.0-or-later")
        bad("schema_license must be GPL-3.0-or-later");
    if (detail::nonempty_string(j, "domain") &&
        !detail::allowed_domain(j["domain"].get<std::string>()))
        bad("domain is not an allowed corpus domain");
    if (detail::nonempty_string(j, "difficulty") &&
        !detail::allowed_difficulty(j["difficulty"].get<std::string>()))
        bad("difficulty is not easy/intermediate/advanced/edge");

    if (!j.contains("problem_spec") || !j["problem_spec"].is_object()) {
        bad("problem_spec must be an object");
    } else {
        const json& ps = j["problem_spec"];
        static const std::set<std::string> keys = {
            "test_id", "capability_id", "operation", "params"};
        for (auto it = ps.begin(); it != ps.end(); ++it)
            if (!keys.count(it.key())) bad("problem_spec has unexpected key '" + it.key() + "'");
        for (const char* key : {"test_id", "capability_id", "operation"})
            if (!detail::nonempty_string(ps, key))
                bad(std::string("problem_spec missing string field '") + key + "'");
        if (!ps.contains("params") || !ps["params"].is_object())
            bad("problem_spec.params must be an object");
        if (detail::nonempty_string(ps, "test_id") &&
            detail::nonempty_string(j, "source_id") &&
            ps["test_id"].get<std::string>() !=
                "CORPUS-" + j["source_id"].get<std::string>())
            bad("problem_spec.test_id must be CORPUS-<source_id>");
        if (detail::nonempty_string(ps, "operation") &&
            catalog.operations.count(ps["operation"].get<std::string>()) == 0)
            bad("problem_spec.operation is not present in spec/operations.json");
        if (detail::nonempty_string(ps, "capability_id") &&
            detail::nonempty_string(j, "domain") &&
            detail::nonempty_string(j, "category")) {
            const std::string expected = "CORPUS." + j["domain"].get<std::string>() +
                                         "." + j["category"].get<std::string>();
            if (ps["capability_id"].get<std::string>() != expected)
                bad("problem_spec.capability_id must be " + expected);
        }
    }

    if (!j.contains("oracle_spec") || !j["oracle_spec"].is_object()) {
        bad("oracle_spec must be an object");
    } else {
        const json& os = j["oracle_spec"];
        static const std::set<std::string> keys = {
            "expected_json", "comparator", "abs_tol", "rel_tol",
            "require_closed_form", "allow_numeric_only",
            "require_explicit_solution", "supported", "unsupported_reason"};
        for (auto it = os.begin(); it != os.end(); ++it)
            if (!keys.count(it.key()))
                bad("oracle_spec has unexpected key '" + it.key() + "'");
        static const char* required[] = {
            "expected_json", "comparator", "abs_tol", "rel_tol",
            "require_closed_form", "allow_numeric_only",
            "require_explicit_solution", "supported"};
        for (const char* key : required)
            if (!os.contains(key)) bad(std::string("oracle_spec missing field '") + key + "'");
        if (os.contains("expected_json") &&
            !os["expected_json"].is_object() && !os["expected_json"].is_array())
            bad("oracle_spec.expected_json must be object or array");
        if (detail::nonempty_string(os, "comparator") &&
            catalog.comparators.count(os["comparator"].get<std::string>()) == 0)
            bad("oracle_spec.comparator is not present in spec/comparators.json");
        for (const char* key : {"abs_tol", "rel_tol"}) {
            if (!os.contains(key)) continue;
            if (!os[key].is_number() || !std::isfinite(os[key].get<double>()) ||
                os[key].get<double>() < 0.0)
                bad(std::string("oracle_spec.") + key + " must be a finite non-negative number");
        }
        for (const char* key : {"require_closed_form", "allow_numeric_only",
                                "require_explicit_solution", "supported"})
            if (os.contains(key) && !os[key].is_boolean())
                bad(std::string("oracle_spec.") + key + " must be boolean");
        if (os.contains("supported") && os["supported"].is_boolean() &&
            !os["supported"].get<bool>()) {
            if (!detail::nonempty_string(os, "unsupported_reason"))
                bad("unsupported oracle_spec requires non-empty unsupported_reason");
        }
        if (os.contains("unsupported_reason") &&
            (!os["unsupported_reason"].is_string() ||
             os["unsupported_reason"].get<std::string>().empty()))
            bad("oracle_spec.unsupported_reason must be a non-empty string");
    }
    return issues;
}

inline Record record_from_json(const json& j) {
    Record r;
    r.raw = j;
    r.id = j.value("id", std::string());
    r.source_id = j.value("source_id", std::string());
    r.domain = j.value("domain", std::string());
    r.category = j.value("category", std::string());
    r.difficulty = j.value("difficulty", std::string());
    if (j.contains("problem_spec")) r.problem_spec = j["problem_spec"];
    if (j.contains("oracle_spec")) r.oracle_spec = j["oracle_spec"];
    return r;
}

inline LoadResult load_jsonl_file(const std::string& path, const Catalog& catalog) {
    LoadResult result;
    std::ifstream in(path);
    if (!in) {
        detail::add_issue(result.issues, path, "", "cannot open corpus file");
        return result;
    }
    std::unordered_set<std::string> seen_ids;
    std::string line;
    int line_no = 0;
    while (std::getline(in, line)) {
        ++line_no;
        bool blank = true;
        for (char ch : line)
            if (ch != ' ' && ch != '\t' && ch != '\r') {
                blank = false;
                break;
            }
        if (blank) continue;
        json j;
        try {
            j = json::parse(line);
        } catch (const std::exception& e) {
            detail::add_issue(result.issues, path, "",
                              "line " + std::to_string(line_no) + ": invalid JSON: " + e.what());
            continue;
        }
        auto issues = validate_record_json(j, catalog, path, line_no);
        for (auto& issue : issues) result.issues.push_back(std::move(issue));
        if (!issues.empty()) continue;
        const std::string id = j["id"].get<std::string>();
        if (!seen_ids.insert(id).second) {
            detail::add_issue(result.issues, path, id, "duplicate id in file");
            continue;
        }
        result.records.push_back(record_from_json(j));
    }
    return result;
}

inline LoadResult load_directory(const std::string& dir, const Catalog& catalog) {
    namespace fs = std::filesystem;
    LoadResult result;
    std::error_code ec;
    if (!fs::exists(dir, ec) || !fs::is_directory(dir, ec)) {
        detail::add_issue(result.issues, dir, "", "corpus directory does not exist");
        return result;
    }
    std::vector<fs::path> files;
    for (const auto& entry : fs::directory_iterator(dir, ec)) {
        if (ec) break;
        if (entry.is_regular_file() && entry.path().extension() == ".jsonl")
            files.push_back(entry.path());
    }
    std::sort(files.begin(), files.end());
    if (files.empty())
        detail::add_issue(result.issues, dir, "", "corpus directory has no .jsonl files");

    std::unordered_set<std::string> seen_ids;
    std::unordered_set<std::string> seen_source_ids;
    for (const auto& path : files) {
        LoadResult file_result = load_jsonl_file(path.string(), catalog);
        for (auto& issue : file_result.issues)
            result.issues.push_back(std::move(issue));
        for (auto& r : file_result.records) {
            bool duplicate = false;
            if (!seen_ids.insert(r.id).second) {
                detail::add_issue(result.issues, path.string(), r.id,
                                  "duplicate corpus id across files");
                duplicate = true;
            }
            if (!seen_source_ids.insert(r.source_id).second) {
                detail::add_issue(result.issues, path.string(), r.id,
                                  "duplicate source_id across files");
                duplicate = true;
            }
            if (!duplicate) result.records.push_back(std::move(r));
        }
    }
    return result;
}

inline LoadResult load_directory(const std::string& dir) {
    return load_directory(dir, load_catalog());
}

} // namespace corpus
