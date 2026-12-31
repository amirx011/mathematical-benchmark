// SPDX-License-Identifier: GPL-3.0-or-later
// Internal declarations for the modularized Infinit adapter translation units.
#pragma once

#include "infinit_adapter.hpp"

#include "answer_compare.hpp"
#include "framework.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>
#include <infinit_assistant_core.h>
#include <odecore.h>

namespace infinit_adapter {
namespace detail {

using json = nlohmann::json;

struct OdeDeleter {
    void operator()(char* p) const { if (p) ode_free(p); }
};
struct CoreDeleter {
    void operator()(char* p) const { if (p) infinit_free_result(p); }
};
using CorePtr = std::unique_ptr<char, CoreDeleter>;

using Poly = std::vector<double>;

struct CallOutcome {
    bool parsed = false;
    json data;
    std::string error;
    bool null_pointer = false;
    bool timed_out = false;
    std::string raw_response;
};

struct CancelTokenGuard {
    infinit_cancel_token_t* token = nullptr;
    ~CancelTokenGuard() {
        if (token) infinit_cancel_token_free(token);
    }
};

// One shared timer thread manages every in-flight core request deadline and
// cancel token instead of spawning a thread per call.
class WatchdogService {
public:
    struct Request {
        uint64_t id = 0;
        std::chrono::steady_clock::time_point deadline;
        std::atomic<bool>* timed_out = nullptr;
        infinit_cancel_token_t* token = nullptr;
    };

    static WatchdogService& instance() {
        static WatchdogService service;
        return service;
    }

    uint64_t register_request(int timeout_ms, std::atomic<bool>& timed_out,
                              infinit_cancel_token_t* token) {
        if (timeout_ms <= 0) return 0;
        std::lock_guard<std::mutex> lk(mu_);
        const uint64_t id = next_id_++;
        Request r;
        r.id = id;
        r.deadline = std::chrono::steady_clock::now() +
                     std::chrono::milliseconds(timeout_ms);
        r.timed_out = &timed_out;
        r.token = token;
        requests_.push_back(r);
        cv_.notify_all();
        return id;
    }

    void unregister_request(uint64_t id) {
        if (id == 0) return;
        std::lock_guard<std::mutex> lk(mu_);
        requests_.erase(
            std::remove_if(requests_.begin(), requests_.end(),
                           [id](const Request& r) { return r.id == id; }),
            requests_.end());
        cv_.notify_all();
    }

private:
    WatchdogService() : thread_([this]() { run(); }) {}
    ~WatchdogService() {
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
            requests_.clear();
        }
        cv_.notify_all();
        if (thread_.joinable()) thread_.join();
    }

    void run() {
        std::unique_lock<std::mutex> lk(mu_);
        while (!stop_) {
            if (requests_.empty()) {
                cv_.wait(lk, [this]() { return stop_ || !requests_.empty(); });
                continue;
            }
            auto now = std::chrono::steady_clock::now();
            auto next_deadline = requests_.front().deadline;
            for (const auto& r : requests_)
                if (r.deadline < next_deadline) next_deadline = r.deadline;
            if (next_deadline > now) {
                cv_.wait_until(lk, next_deadline);
                continue;
            }
            std::vector<Request> expired;
            std::vector<Request> remaining;
            for (const auto& r : requests_) {
                if (r.deadline <= now) expired.push_back(r);
                else remaining.push_back(r);
            }
            requests_.swap(remaining);
            for (const auto& r : expired) {
                if (r.timed_out) r.timed_out->store(true, std::memory_order_relaxed);
                // Cancelled under the lock so call_live cannot free the token
                // until cancellation has completed.
                if (r.token) infinit_cancel_token_cancel(r.token);
            }
        }
    }

    std::mutex mu_;
    std::condition_variable cv_;
    std::vector<Request> requests_;
    uint64_t next_id_ = 1;
    bool stop_ = false;
    std::thread thread_;
};

struct WatchdogRegistration {
    uint64_t id = 0;
    ~WatchdogRegistration() { cancel(); }
    void cancel() {
        if (id != 0) {
            WatchdogService::instance().unregister_request(id);
            id = 0;
        }
    }
};

std::string truncate_text(const std::string& s, size_t max_len);
std::string json_scalar_text(const json& value);
double parse_numeric_text(const std::string& raw);
std::string format_coefficient(double value);
std::string ivp_topic_from_params(const json& p);
std::string pde_topic_from_params(const json& p);
std::string legacy_topic_from_operation(const std::string& operation,
                                        const json& params);
std::string compact_topic(const json& d);
std::string compact_calc(const json& d);
std::string operation_backend(const harness::ProblemSpec& prob);
std::string calc_action_for(const harness::ProblemSpec& prob,
                            const std::string& backend);
std::string operation_route(const harness::ProblemSpec& prob, const std::string& backend);
void add_polygon_fields(json& j, const json& polygon);
std::string polygon_text(const json& polygon);
void set_point_fields(json& j, const json& point, const char* xkey, const char* ykey);
std::string build_infinit_request(const harness::ProblemSpec& prob,
                                  const std::string& backend);

std::string trimmed_copy(const std::string& s);
std::string topic_solution_text(const json& d);
bool topic_solution_is_explicit(const json& d);
std::string lower_copy(std::string s);
bool parse_simple_double(const std::string& raw, double& out);
json number_or_int_json(const std::string& raw);
std::vector<std::string> split_top_level(const std::string& s, char sep);
bool ir_has_symbol(const json& ir, const std::string& var);
bool ir_has_call(const json& ir);
bool ir_to_number(const json& ir, const std::string& var, double x, double& out);
void poly_trim(Poly& p);
Poly poly_add(const Poly& a, const Poly& b);
Poly poly_mul(const Poly& a, const Poly& b);
bool ir_to_poly(const json& ir, const std::string& var, Poly& out);
json poly_json(const Poly& p);
bool contains_any_call(const std::string& expr);
void collect_factor_nodes(const json& ir, std::vector<const json*>& out);
json parse_system_solutions(const std::string& raw);
std::string core_canonical_text(const json& d, const json& raw);

void augment_structured_fields(json& answer, const json& d,
                               const harness::ProblemSpec& prob);
json extract_answer(const json& d);
std::string safe_string_field(const json& d, const char* key);
void fill_native_metadata(engine::EngineResponse& r, const json& d, bool calc,
                          const harness::ProblemSpec& prob);

CallOutcome call_live(bool calc, const std::string& request, int timeout_ms);

} // namespace detail
} // namespace infinit_adapter
