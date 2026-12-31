// SPDX-License-Identifier: GPL-3.0-or-later
// Live Infinit core call execution with shared-deadline watchdog.
#include "infinit_internal.hpp"

namespace infinit_adapter {
namespace detail {

CallOutcome call_live(bool calc, const std::string& request, int timeout_ms) {
    CallOutcome out;
    try {
        std::string call_request = request;
        if (!calc) {
            json req = json::parse(request);
            if (!req.is_object())
                throw std::runtime_error("request is not a JSON object");
            req["backend"] = "ode";
            call_request = req.dump();
        }
        CancelTokenGuard token_guard{infinit_cancel_token_create()};
        if (!token_guard.token) {
            out.error = "failed to create cancel token";
            return out;
        }
        std::atomic<bool> timed_out{false};
        WatchdogRegistration watchdog;
        watchdog.id = WatchdogService::instance().register_request(
            timeout_ms, timed_out, token_guard.token);
        CorePtr p(infinit_core_read_json(call_request.c_str(), token_guard.token));
        watchdog.cancel();
        out.timed_out = timed_out.load(std::memory_order_relaxed);
        if (out.timed_out) {
            out.error = "core call exceeded timeout of " + std::to_string(timeout_ms) + " ms";
            return out;
        }
        if (!p) {
            out.error = "core returned null pointer";
            out.null_pointer = true;
            return out;
        }
        std::string raw(p.get());
        out.raw_response = raw;
        json parsed = json::parse(raw);
        out.data = std::move(parsed);
        out.parsed = true;
    } catch (const std::exception& e) {
        out.error = std::string("core response parse failure: ") + e.what();
    } catch (...) {
        out.error = "core response parse failure: unknown error";
    }
    return out;
}

} // namespace detail
} // namespace infinit_adapter
