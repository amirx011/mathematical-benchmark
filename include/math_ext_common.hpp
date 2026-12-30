// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "math_common.hpp"

#include <cstdio>
#include <map>

namespace extmath {

using namespace ml;
using harness::Outcome;
using harness::Rng;
using harness::ValidationError;
using harness::check_close;
using harness::check_rel;
using harness::check_true;
using harness::fmt;
using harness::rng_for;

inline std::map<std::string, int>& counters() {
    static std::map<std::string, int> c;
    return c;
}

struct Adder {
    std::string domain;
    std::string prefix;
    Adder(const std::string& d, const std::string& p) : domain(d), prefix(p) {}
    void add(const std::string& cat, const std::string& diff,
             const std::string& desc, const std::string& input,
             const std::string& expected, const std::string& val,
             std::function<Outcome()> fn) {
        if (harness::in_lazy_materialize()) {
            harness::emit_materialized(harness::TestCase{
                std::string(), domain, cat, diff, desc, input, expected, val, std::move(fn)});
            return;
        }
        int n = ++counters()[prefix];
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%s-%04d", prefix.c_str(), n);
        harness::Registry::instance().add(
            {std::string(buf), domain, cat, diff, desc, input, expected, val, std::move(fn)});
    }
};

} // namespace extmath
