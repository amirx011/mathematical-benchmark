// SPDX-License-Identifier: GPL-3.0-or-later
// Minimal self-contained C++17 test framework, reporting helpers and
// deterministic RNG. Engine execution lives in runner.cpp behind IMathEngine.
#pragma once

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstring>
#include <condition_variable>
#include <cstdint>
#include <ctime>
#include <deque>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <numeric>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#if defined(__unix__) || defined(__APPLE__)
#include <fcntl.h>
#include <unistd.h>
#endif

#include "capability_manifest.hpp"
#include "problem_spec.hpp"
#include "test_metadata.hpp"

#include <nlohmann/json.hpp>

namespace harness {

using Real = long double;

struct Config {
    Real abs_tol = 1e-9L;
    Real rel_tol = 1e-8L;
    uint64_t seed = 20261224ULL;
    long long timeout_ms = 5000;
    long long warmup = 3;
    long long iters = 1000; // Maximum timed iterations for adaptive benchmark.
    long long mem_limit_mb = 0;
    long long min_time_ms = 200;
    std::string selector_domain;
    std::string selector_category;
    std::string selector_test;
    std::string filter;
    std::string dataset_dir = "datasets";
    std::string report_dir = ".";
    std::string run_id;
    std::string generated_at;
    std::string mode = "verify";
    std::string engine = "sympy";
    std::string cmd;
    std::string manifest_path;
    std::string output_path;
    std::string engine_lib;
    // Phase 3 selection and oracle caching controls.
    std::string profile;
    std::string cost_class; // comma-separated cost classes; empty = all.
    std::string oracle_mode = "live"; // live | record | replay
    std::string oracle_cache_path;
    // Internal worker protocol (hidden CLI flags, not for direct use).
    std::string worker_tests_path;
    std::string worker_out_path;
    std::string worker_progress_path;
    // Execution controls.
    int jobs = 1;
    int shard_index = 0;   // 0-based internally; CLI --shard k/M is 1-based.
    int shard_total = 1;
    bool verbose = false;
    bool list_only = false;
    bool emit_datasets = false;
    bool no_emit_datasets = false;
    bool write_report = true;
    bool write_alias = false;
    bool engine_explicit = false;
    bool abs_tol_override = false;
    bool rel_tol_override = false;
    bool resume = false;
    bool keep_pass_payloads = false;
    bool adaptive_benchmark = true;
    bool internal_worker = false;
};

inline Config& config() {
    static Config c;
    return c;
}

inline Real tol() { return config().abs_tol; }
inline Real rtol() { return config().rel_tol; }

struct ValidationError : std::runtime_error {
    explicit ValidationError(const std::string& m) : std::runtime_error(m) {}
};

struct Outcome {
    std::string output;
    std::string validation;
};

struct TestCase {
    std::string id;
    std::string domain;
    std::string category;
    std::string difficulty;
    std::string description;
    std::string input;
    std::string expected;
    std::string validation_method;
    std::function<Outcome()> fn;
    int category_index = 0;
    std::function<ProblemContract()> contract_fn;
    // Phase 3 cost/profile metadata. Defaults are filled during materialization.
    std::string cost_class = "standard";
    std::vector<std::string> tags;
    int spec_version = 1;
};

enum class Status {
    PASS, FAIL, NOT_SUPPORTED, WRONG_ENGINE_ANSWER, ERROR, TIMEOUT,
    INVALID_TEST, CRASH, OOM
};

inline std::string status_name(Status s) {
    switch (s) {
    case Status::PASS: return "pass";
    case Status::FAIL: return "FAIL";
    case Status::NOT_SUPPORTED: return "not supported";
    case Status::WRONG_ENGINE_ANSWER: return "wrong engine answer";
    case Status::ERROR: return "ERROR";
    case Status::TIMEOUT: return "TIMEOUT";
    case Status::INVALID_TEST: return "INVALID_TEST";
    case Status::CRASH: return "Crash";
    case Status::OOM: return "OOM";
    }
    return "ERROR";
}

inline bool status_from_name(const std::string& s, Status& out) {
    if (s == "pass") { out = Status::PASS; return true; }
    if (s == "FAIL") { out = Status::FAIL; return true; }
    if (s == "not supported") { out = Status::NOT_SUPPORTED; return true; }
    if (s == "wrong engine answer") { out = Status::WRONG_ENGINE_ANSWER; return true; }
    if (s == "ERROR") { out = Status::ERROR; return true; }
    if (s == "TIMEOUT") { out = Status::TIMEOUT; return true; }
    if (s == "INVALID_TEST") { out = Status::INVALID_TEST; return true; }
    if (s == "Crash") { out = Status::CRASH; return true; }
    if (s == "OOM") { out = Status::OOM; return true; }
    return false;
}

// Exit-code policy: only pass/not supported are acceptable outcomes.
inline bool status_is_hard_failure(Status s) {
    return s == Status::FAIL || s == Status::ERROR || s == Status::TIMEOUT ||
           s == Status::INVALID_TEST || s == Status::WRONG_ENGINE_ANSWER ||
           s == Status::CRASH || s == Status::OOM;
}

inline int exit_code_for(int selected, int hard_failures) {
    if (selected == 0) return 2;
    return hard_failures > 0 ? 1 : 0;
}

struct TestResult {
    const TestCase* test = nullptr;
    Status status = Status::ERROR;
    std::string output;
    std::string error;
    double elapsed_ms = 0;
    double oracle_ms = 0;
    double engine_ms = 0;
    double ipc_ms = 0;
    std::string operation;
    std::string engine_backend;
    std::string engine_route;
    std::string engine_status;
    std::string engine_request;
    std::string engine_result;
    std::string engine_evidence;
    std::string engine_capability_state;
    std::string engine_expected;
    std::string engine_answer;
    std::string engine_compare_kind;
    std::string engine_compare_detail;
    std::string engine_failure_kind;
    std::string oracle_source = "live";
};

struct TestHeader {
    std::string id;
    std::string domain;
    std::string category;
    std::string difficulty;
    std::string description;
    std::string cost_class;
    std::vector<std::string> tags;
    int spec_version = 1;
};

struct TestFamily {
    std::string domain;
    std::string id_prefix;
    int first_number = 1; // 1-based numeric suffix of the first test.
    int count = 0;
    std::function<TestCase(int)> factory;
    mutable std::mutex header_mutex;
    mutable std::unordered_map<int, TestHeader> headers;

    std::string id_for(int index) const;
};

struct CaseRef {
    const TestFamily* family = nullptr;
    int index = 0;
    std::string id;

    bool valid() const { return family != nullptr; }
    std::string domain() const { return family ? family->domain : std::string(); }
    TestCase materialize() const;
    TestHeader header() const;
};

// Materialization collector: suite add helpers emit into this scope while a
// lazy family case is being built, then the payload is handed to the caller
// and destroyed right after grading.
class MaterializeScope {
public:
    MaterializeScope();
    ~MaterializeScope();
    MaterializeScope(const MaterializeScope&) = delete;
    MaterializeScope& operator=(const MaterializeScope&) = delete;
    void push(TestCase tc);
    TestCase take_single();
private:
    MaterializeScope* previous_ = nullptr;
    std::vector<TestCase> emitted_;
};

MaterializeScope* active_materialize_scope();
bool in_lazy_materialize();

inline void emit_materialized(TestCase tc) {
    MaterializeScope* scope = active_materialize_scope();
    if (!scope) throw std::runtime_error("emit_materialized called without active lazy scope");
    scope->push(std::move(tc));
}

inline std::string domain_id_prefix(const std::string& domain) {
    if (domain == "algebra") return "ALG";
    if (domain == "ode") return "ODE";
    if (domain == "geometry") return "GEO";
    if (domain == "linear_algebra") return "LA";
    if (domain == "calculus") return "CAL";
    if (domain == "statistics") return "STA";
    if (domain == "multivariable_calculus") return "MVC";
    if (domain == "discrete") return "DSC";
    if (domain == "complex_analysis") return "CMP";
    if (domain == "pde") return "PDE";
    if (domain == "numerical") return "NUM";
    if (domain == "adversarial") return "ADV";
    // Unknown domains derive a deterministic, collision-resistant prefix from
    // the domain name instead of silently sharing a generic "TEST" prefix.
    std::string base;
    for (unsigned char ch : domain) {
        if (std::isalnum(ch)) {
            base.push_back(static_cast<char>(std::toupper(ch)));
        } else if (!base.empty() && base.back() != '_') {
            base.push_back('_');
        }
    }
    while (!base.empty() && base.back() == '_') base.pop_back();
    if (base.empty()) base = "DOM";
    if (!std::isalpha(static_cast<unsigned char>(base[0]))) base.insert(base.begin(), 'D');
    uint64_t hash = 1469598103934665603ULL;
    for (unsigned char ch : domain) {
        hash ^= ch;
        hash *= 1099511628211ULL;
    }
    std::ostringstream suffix;
    suffix << std::hex << std::setw(8) << std::setfill('0')
           << static_cast<uint32_t>(hash ^ (hash >> 32));
    return base + "_" + suffix.str();
}

inline std::string format_test_id(const std::string& prefix, int number) {
    std::ostringstream os;
    os << prefix << "-" << std::setw(4) << std::setfill('0') << number;
    return os.str();
}

class Registry {
public:
    static Registry& instance() {
        static Registry r;
        return r;
    }
    void add(TestCase tc) {
        int& count = category_counts_[tc.category];
        tc.category_index = count++;
        cases_.push_back(std::move(tc));
        if (families_.empty()) legacy_cases_ = true;
    }
    // Eager compatibility accessor used only by legacy/test fixtures.
    const std::vector<TestCase>& cases() const {
        if (!legacy_cases_ && cases_.empty() && !families_.empty()) {
            const_cast<Registry*>(this)->materialize_all_legacy();
        }
        return cases_;
    }
    std::vector<TestCase>& mutable_cases() { return cases_; }

    CaseRef add_lazy_family(const std::string& domain, int count,
                            std::function<TestCase(int)> factory);
    const std::deque<TestFamily>& families() const { return families_; }
    int test_count() const;
    int category_index_for(const std::string& category);

    CaseRef find_ref_by_id(const std::string& id) const;
    bool has_id(const std::string& id) const {
        return find_ref_by_id(id).valid();
    }
    TestHeader header_for_id(const std::string& id) const;

private:
    friend class MaterializeScope;
    void materialize_all_legacy();
    void notify_new_category_count(const std::string& category);

    std::vector<TestCase> cases_;
    std::deque<TestFamily> families_;
    std::unordered_map<std::string, int> category_counts_;
    std::map<std::string, int> lazy_reserved_;
    bool legacy_cases_ = false;
};

namespace detail {
inline MaterializeScope*& active_scope_slot() {
    static thread_local MaterializeScope* scope = nullptr;
    return scope;
}
} // namespace detail

inline MaterializeScope::MaterializeScope() {
    previous_ = detail::active_scope_slot();
    detail::active_scope_slot() = this;
}

inline MaterializeScope::~MaterializeScope() {
    if (detail::active_scope_slot() == this) detail::active_scope_slot() = previous_;
}

inline void MaterializeScope::push(TestCase tc) { emitted_.push_back(std::move(tc)); }

inline TestCase MaterializeScope::take_single() {
    if (emitted_.size() != 1) {
        throw std::runtime_error("lazy family iteration emitted " +
                                 std::to_string(emitted_.size()) +
                                 " test cases (expected exactly 1)");
    }
    TestCase out = std::move(emitted_.front());
    emitted_.clear();
    return out;
}

inline MaterializeScope* active_materialize_scope() {
    return detail::active_scope_slot();
}

inline bool in_lazy_materialize() { return active_materialize_scope() != nullptr; }

inline int reserve_lazy_ids(const std::string& domain, int count) {
    static std::map<std::string, int> counters;
    int& next = counters[domain_id_prefix(domain)];
    int first = next + 1;
    next += count;
    return first;
}

inline CaseRef Registry::add_lazy_family(const std::string& domain, int count,
                                         std::function<TestCase(int)> factory) {
    const int first = reserve_lazy_ids(domain, count);
    families_.emplace_back();
    TestFamily& fam = families_.back();
    fam.domain = domain;
    fam.id_prefix = domain_id_prefix(domain);
    fam.first_number = first;
    fam.count = count;
    fam.factory = std::move(factory);
    CaseRef ref{&fam, 0, fam.id_for(0)};
    return ref;
}

inline int Registry::test_count() const {
    if (!families_.empty()) {
        int total = 0;
        for (const auto& f : families_) total += f.count;
        return total;
    }
    return static_cast<int>(cases_.size());
}

inline int Registry::category_index_for(const std::string& category) {
    auto it = category_counts_.find(category);
    if (it != category_counts_.end()) return it->second++;
    category_counts_[category] = 1;
    return 0;
}

inline CaseRef Registry::find_ref_by_id(const std::string& id) const {
    const size_t dash = id.rfind('-');
    if (dash == std::string::npos) return CaseRef{};
    const std::string prefix = id.substr(0, dash);
    int number = 0;
    try {
        size_t pos = 0;
        number = std::stoi(id.substr(dash + 1), &pos);
        if (pos != id.size() - dash - 1 || number <= 0) return CaseRef{};
    } catch (...) {
        return CaseRef{};
    }
    for (const auto& fam : families_) {
        if (fam.id_prefix != prefix) continue;
        if (number < fam.first_number || number >= fam.first_number + fam.count) continue;
        CaseRef ref{&fam, number - fam.first_number, id};
        return ref;
    }
    return CaseRef{};
}

inline TestHeader Registry::header_for_id(const std::string& id) const {
    CaseRef ref = find_ref_by_id(id);
    if (ref.valid()) return ref.header();
    for (const auto& tc : cases_) {
        if (tc.id == id) {
            TestHeader h;
            h.id = tc.id; h.domain = tc.domain; h.category = tc.category;
            h.difficulty = tc.difficulty; h.description = tc.description;
            h.cost_class = tc.cost_class; h.tags = tc.tags;
            h.spec_version = tc.spec_version;
            return h;
        }
    }
    return TestHeader{};
}

inline void Registry::materialize_all_legacy() {
    if (legacy_cases_) return;
    for (const auto& fam : families_) {
        for (int i = 0; i < fam.count; ++i) {
            TestCase tc = CaseRef{&fam, i, fam.id_for(i)}.materialize();
            add(std::move(tc));
        }
    }
    legacy_cases_ = true;
}

inline void Registry::notify_new_category_count(const std::string& category) {
    category_counts_[category]++;
}

inline TestCase CaseRef::materialize() const {
    if (!family) throw std::runtime_error("materialize on empty CaseRef");
    TestCase tc = family->factory(index);
    tc.id = id;
    if (tc.domain.empty()) tc.domain = family->domain;
    const TestMetadataEntry* md = lookup_generated_metadata(family->domain, family->first_number + index);
    if (md) {
        tc.category_index = md->category_index;
        if (tc.category.empty()) tc.category = md->category;
        if (tc.difficulty.empty()) tc.difficulty = md->difficulty;
        if (tc.description.empty()) tc.description = md->description;
    } else {
        tc.category_index = Registry::instance().category_index_for(tc.category);
    }
    tc.cost_class = classify_cost_class(tc.domain, tc.category, tc.difficulty);
    tc.tags = classify_tags(tc.domain, tc.category, tc.difficulty, tc.cost_class);
    if (tc.spec_version <= 0) tc.spec_version = 1;
    return tc;
}

inline std::string TestFamily::id_for(int index) const {
    return format_test_id(id_prefix, first_number + index);
}

inline TestHeader CaseRef::header() const {
    if (!family) return TestHeader{};
    {
        std::lock_guard<std::mutex> lock(family->header_mutex);
        auto it = family->headers.find(index);
        if (it != family->headers.end()) return it->second;
    }
    TestHeader h;
    h.id = id;
    h.domain = family->domain;
    h.spec_version = 1;
    const int number = family->first_number + index;
    const TestMetadataEntry* md = lookup_generated_metadata(family->domain, number);
    if (md) {
        h.category = md->category;
        h.difficulty = md->difficulty;
        h.description = md->description;
        h.cost_class = classify_cost_class(h.domain, h.category, h.difficulty);
        h.tags = classify_tags(h.domain, h.category, h.difficulty, h.cost_class);
    } else {
        TestCase tc = materialize();
        h.category = tc.category;
        h.difficulty = tc.difficulty;
        h.description = tc.description;
        h.cost_class = tc.cost_class;
        h.tags = tc.tags;
        h.spec_version = tc.spec_version;
    }
    {
        std::lock_guard<std::mutex> lock(family->header_mutex);
        family->headers.emplace(index, h);
    }
    return h;
}

template <typename Factory>
CaseRef lazy_loop(const std::string& domain, int count, Factory&& factory) {
    using Fn = typename std::decay<Factory>::type;
    std::function<TestCase(int)> fn = [f = Fn(std::forward<Factory>(factory))](int index) mutable -> TestCase {
        MaterializeScope scope;
        f(index);
        return scope.take_single();
    };
    return Registry::instance().add_lazy_family(domain, count, std::move(fn));
}

struct Registrar {
    Registrar(TestCase tc) { Registry::instance().add(std::move(tc)); }
};

struct Rng {
    uint64_t state;
    explicit Rng(uint64_t seed = 0x9e3779b97f4a7c15ULL) : state(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    uint64_t next_u64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    int uniform_int(int lo, int hi) {
        if (hi < lo) std::swap(lo, hi);
        uint64_t span = static_cast<uint64_t>(hi - lo) + 1ULL;
        return lo + static_cast<int>(next_u64() % span);
    }
    Real uniform_real(Real lo, Real hi) {
        Real u = static_cast<Real>(next_u64() >> 11) /
                 static_cast<Real>((1ULL << 53) - 1);
        return lo + (hi - lo) * u;
    }
    bool coin() { return (next_u64() & 1ULL) != 0; }
};

inline uint64_t hash_string(const std::string& s) {
    uint64_t h = 1469598103934665603ULL;
    for (unsigned char c : s) {
        h ^= c;
        h *= 1099511628211ULL;
    }
    return h;
}

inline Rng rng_for(const std::string& id) {
    return Rng(hash_string(id) ^ config().seed);
}

inline std::string fmt(Real v, int prec = 12) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    std::ostringstream os;
    os << std::setprecision(prec) << static_cast<long double>(v);
    std::string s = os.str();
    return s;
}

inline std::string fmt(double v, int prec = 12) {
    return fmt(static_cast<Real>(v), prec);
}

inline void check_true(bool cond, const std::string& msg) {
    if (!cond) throw ValidationError(msg);
}

inline void check_close(Real a, Real b, Real tol_abs, const std::string& msg) {
    if (std::isnan(a) || std::isnan(b) || std::fabs(a - b) > tol_abs) {
        std::ostringstream os;
        os << msg << " (got " << fmt(a) << ", expected " << fmt(b)
           << ", |diff|=" << fmt(std::fabs(a - b)) << ", tol=" << fmt(tol_abs) << ")";
        throw ValidationError(os.str());
    }
}

inline void check_rel(Real a, Real b, Real rel, Real abs_floor, const std::string& msg) {
    Real scale = std::max<Real>({1.0L, std::fabs(a), std::fabs(b)});
    check_close(a, b, std::max(abs_floor, rel * scale), msg);
}

inline Real median_of(std::vector<double> v) {
    if (v.empty()) return 0;
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

inline double percentile_of(std::vector<double> v, double p) {
    if (v.empty()) return 0;
    std::sort(v.begin(), v.end());
    double idx = p * (v.size() - 1);
    size_t lo = static_cast<size_t>(std::floor(idx));
    size_t hi = static_cast<size_t>(std::ceil(idx));
    if (lo == hi) return v[lo];
    return v[lo] + (v[hi] - v[lo]) * (idx - lo);
}

} // namespace harness

