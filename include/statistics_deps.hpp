// SPDX-License-Identifier: GPL-3.0-or-later
// Third-party dependency header and independent oracle helpers for the
// statistics suite. Boost.Math distributions and GSL CDF/quantile routines
// provide the reference values; no external math engine is used as an oracle.
#pragma once

#include "contract_util.hpp"
#include "framework.hpp"

#include <Eigen/Dense>
#include <Eigen/LU>
#include <Eigen/QR>

#include <boost/math/distributions.hpp>
#include <gsl/gsl_cdf.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace stath {

using json = nlohmann::json;
using harness::Outcome;
using harness::ValidationError;

// SplitMix64 deterministic generator matching the source statistics corpus
// generator (fixed seed plus parametric families).
class SplitMix64 {
public:
    explicit SplitMix64(uint64_t seed = 0x1F1F17E57ULL) : state_(seed) {}
    uint64_t next() {
        uint64_t z = (state_ += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    uint64_t range(uint64_t n) {
        if (n == 0) return 0;
        const uint64_t limit = UINT64_MAX - (UINT64_MAX % n);
        for (;;) {
            uint64_t v = next();
            if (v < limit) return v % n;
        }
    }
    int rangeInt(int lo, int hi) { // inclusive
        if (hi <= lo) return lo;
        return lo + static_cast<int>(range(static_cast<uint64_t>(hi - lo + 1)));
    }
    double unit() { return static_cast<double>(next() >> 11) * (1.0 / 9007199254740992.0); }

private:
    uint64_t state_;
};

inline uint64_t stat_block_seed(uint64_t tag, int index) {
    return harness::config().seed ^ 0x57AULL ^ tag ^
           (0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(index + 1));
}

inline int rng_range_int(SplitMix64& r, int lo, int hi_exclusive) {
    if (hi_exclusive <= lo) return lo;
    return lo + static_cast<int>(r.range(static_cast<uint64_t>(hi_exclusive - lo)));
}

inline std::string frac_str(long long n, long long d) {
    if (d < 0) { n = -n; d = -d; }
    if (n == 0) return "0";
    long long g = std::gcd(std::llabs(n), std::llabs(d));
    n /= g;
    d /= g;
    if (d == 1) return std::to_string(n);
    return std::to_string(n) + "/" + std::to_string(d);
}

inline double frac_val(long long n, long long d) {
    return static_cast<double>(n) / static_cast<double>(d);
}

inline std::string lower_copy(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}

inline void require_finite(double v, const std::string& what) {
    if (!std::isfinite(v)) throw ValidationError("non-finite oracle value: " + what);
}

inline json jnum(double v, const std::string& what) {
    require_finite(v, what);
    return json(v);
}

inline json jvec(const std::vector<double>& v, const std::string& what) {
    json a = json::array();
    for (size_t i = 0; i < v.size(); ++i)
        a.push_back(jnum(v[i], what + "[" + std::to_string(i) + "]"));
    return a;
}

inline json jmat(const std::vector<std::vector<double>>& m, const std::string& what) {
    json a = json::array();
    for (size_t i = 0; i < m.size(); ++i) {
        json row = json::array();
        for (size_t j = 0; j < m[i].size(); ++j)
            row.push_back(jnum(m[i][j], what + "[" + std::to_string(i) + "][" +
                                              std::to_string(j) + "]"));
        a.push_back(std::move(row));
    }
    return a;
}

inline std::string join_nums(const std::vector<double>& v) {
    std::ostringstream os;
    os << std::setprecision(12);
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) os << ",";
        os << v[i];
    }
    return os.str();
}

inline double v_mean(const std::vector<double>& v) {
    if (v.empty()) throw ValidationError("empty sample mean");
    double s = std::accumulate(v.begin(), v.end(), 0.0);
    return s / static_cast<double>(v.size());
}

inline double v_var_sample(const std::vector<double>& v) {
    if (v.size() < 2) throw ValidationError("sample variance requires at least two values");
    const double m = v_mean(v);
    double s = 0.0;
    for (double x : v) s += (x - m) * (x - m);
    return s / static_cast<double>(v.size() - 1);
}

inline std::vector<double> sorted_copy(const std::vector<double>& v) {
    auto s = v;
    std::sort(s.begin(), s.end());
    return s;
}

inline double quantile_linear(const std::vector<double>& sorted, double p) {
    if (sorted.empty()) throw ValidationError("empty quantile sample");
    const size_t n = sorted.size();
    if (n == 1) return sorted[0];
    const double pos = static_cast<double>(n - 1) * p;
    const size_t lo = static_cast<size_t>(std::floor(pos));
    const size_t hi = std::min(n - 1, lo + 1);
    const double f = pos - static_cast<double>(lo);
    return sorted[lo] * (1.0 - f) + sorted[hi] * f;
}

inline double pearson_corr(const std::vector<double>& x, const std::vector<double>& y) {
    if (x.size() != y.size() || x.empty())
        throw ValidationError("correlation inputs must have equal non-zero length");
    const double mx = v_mean(x), my = v_mean(y);
    double sxy = 0.0, sxx = 0.0, syy = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        sxy += (x[i] - mx) * (y[i] - my);
        sxx += (x[i] - mx) * (x[i] - mx);
        syy += (y[i] - my) * (y[i] - my);
    }
    if (sxx <= 0.0 || syy <= 0.0) return std::nan("");
    return sxy / std::sqrt(sxx * syy);
}

inline std::vector<double> ranks_of(const std::vector<double>& v) {
    const size_t n = v.size();
    std::vector<size_t> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
        if (v[a] != v[b]) return v[a] < v[b];
        return a < b;
    });
    std::vector<double> r(n);
    size_t i = 0;
    while (i < n) {
        size_t j = i;
        while (j + 1 < n && v[idx[j + 1]] == v[idx[i]]) ++j;
        const double avg = 0.5 * (static_cast<double>(i + 1) + static_cast<double>(j + 1));
        for (size_t k = i; k <= j; ++k) r[idx[k]] = avg;
        i = j + 1;
    }
    return r;
}

inline double spearman_corr(const std::vector<double>& x, const std::vector<double>& y) {
    return pearson_corr(ranks_of(x), ranks_of(y));
}

inline std::string decision_from_p(double p, double alpha) {
    return p < alpha ? "reject" : "fail_to_reject";
}

inline double p_value_direction(double stat, const std::string& alt, bool normal, double df) {
    const std::string a = lower_copy(alt);
    double cdf = normal ? gsl_cdf_gaussian_P(stat, 1.0) : gsl_cdf_tdist_P(stat, df);
    double sf = normal ? gsl_cdf_gaussian_Q(stat, 1.0) : gsl_cdf_tdist_Q(stat, df);
    if (a == "less" || a == "left" || a == "lower")
        return std::max(0.0, std::min(1.0, cdf));
    if (a == "greater" || a == "right" || a == "upper")
        return std::max(0.0, std::min(1.0, sf));
    const double tail = std::min(cdf, sf);
    return std::max(0.0, std::min(1.0, 2.0 * tail));
}

inline double critical_value_direction(double alpha, const std::string& alt,
                                       bool normal, double df) {
    const std::string a = lower_copy(alt);
    double q = 1.0 - alpha / 2.0;
    if (a == "less" || a == "left" || a == "lower") q = alpha;
    else if (a == "greater" || a == "right" || a == "upper") q = 1.0 - alpha;
    return normal ? gsl_cdf_gaussian_Pinv(q, 1.0) : gsl_cdf_tdist_Pinv(q, df);
}

inline json hypothesis_expected(double stat, double p_value, double crit, double alpha,
                                const std::string& what) {
    require_finite(stat, what + ".statistic");
    require_finite(p_value, what + ".p_value");
    require_finite(crit, what + ".critical_value");
    if (p_value < -1e-12 || p_value > 1.0 + 1e-12)
        throw ValidationError(what + ": p-value outside [0,1]");
    return json{{"statistic", stat},
                {"p_value", p_value},
                {"critical_value", crit},
                {"decision", decision_from_p(p_value, alpha)}};
}

inline bool json_number(const json& j, double& out) {
    if (!j.is_number()) return false;
    out = j.get<double>();
    return std::isfinite(out);
}

inline void check_range(const json& obj, const char* key, double lo, double hi,
                        const std::string& what, bool required = false) {
    if (!obj.contains(key)) {
        if (required) throw ValidationError(what + ": missing field " + key);
        return;
    }
    double v = 0.0;
    if (!json_number(obj.at(key), v))
        throw ValidationError(what + ": field " + key + " is not a finite number");
    if (v < lo - 1e-12 || v > hi + 1e-12)
        throw ValidationError(what + ": field " + key + " outside [" +
                              std::to_string(lo) + "," + std::to_string(hi) + "]");
}

inline double check_decision(const json& obj, double alpha, const std::string& what) {
    double p = 0.0;
    if (!obj.contains("p_value") || !json_number(obj.at("p_value"), p))
        throw ValidationError(what + ": missing finite p_value");
    if (p < -1e-12 || p > 1.0 + 1e-12)
        throw ValidationError(what + ": p_value outside [0,1]");
    if (!obj.contains("decision") || !obj.at("decision").is_string())
        throw ValidationError(what + ": missing decision string");
    const std::string expected = decision_from_p(p, alpha);
    if (obj.at("decision").get<std::string>() != expected)
        throw ValidationError(what + ": decision inconsistent with p_value and alpha");
    check_range(obj, "statistic", -1e300, 1e300, what, true);
    check_range(obj, "critical_value", -1e300, 1e300, what, true);
    return p;
}

// Performs operation-specific numeric and structural consistency checks on a
// materialized oracle answer. The oracle itself is computed independently via
// Boost.Math/GSL/closed-form formulas; this validation catches malformed
// expected fields and numerical identities before a case reaches an engine.
inline std::string validate_stat_oracle(const std::string& operation,
                                        const json& params,
                                        const std::string& expected_json) {
    const json e = json::parse(expected_json);
    if (!e.is_object()) throw ValidationError("statistics expected answer is not an object");
    for (auto it = e.begin(); it != e.end(); ++it) {
        if (it->is_number() && !std::isfinite(it->get<double>()))
            throw ValidationError("statistics expected field " + it.key() + " is non-finite");
    }
    if (operation == "stat.pdf") {
        if (e.contains("pdf")) check_range(e, "pdf", 0.0, 1e300, operation);
        if (e.contains("pmf")) check_range(e, "pmf", 0.0, 1.0, operation);
    } else if (operation == "stat.cdf") {
        if (e.contains("cdf")) check_range(e, "cdf", 0.0, 1.0, operation, true);
        if (e.contains("sf")) check_range(e, "sf", 0.0, 1.0, operation);
        if (e.contains("probability")) check_range(e, "probability", 0.0, 1.0, operation);
    } else if (operation == "stat.quantile") {
        check_range(e, "quantile", -1e300, 1e300, operation, true);
    } else if (operation == "stat.moments") {
        if (e.contains("variance")) check_range(e, "variance", 0.0, 1e300, operation);
        if (e.contains("second_moment") && e.contains("mean")) {
            double m2 = 0.0, mu = 0.0;
            if (json_number(e.at("second_moment"), m2) && json_number(e.at("mean"), mu)) {
                if (e.contains("variance")) {
                    double var = 0.0;
                    if (json_number(e.at("variance"), var) &&
                        std::fabs(m2 - mu * mu - var) > 1e-5 + 1e-5 * std::fabs(var))
                        throw ValidationError("stat.moments: E[X^2] != Var(X) + E[X]^2");
                }
            }
        }
        if (e.contains("mgf_values")) {
            const auto& arr = e.at("mgf_values");
            if (!arr.is_array() || arr.empty())
                throw ValidationError("stat.moments: mgf_values must be a non-empty array");
            for (const auto& v : arr) {
                double x = 0.0;
                if (!v.is_number() || !json_number(v, x) || x < 0.0)
                    throw ValidationError("stat.moments: invalid MGF value");
            }
        }
    } else if (operation == "stat.hypothesis_test" || operation == "stat.proportion_test") {
        const double alpha = params.value("alpha", 0.05);
        check_decision(e, alpha, operation);
    } else if (operation == "stat.confidence_interval") {
        if (!e.contains("confidence_interval") || !e.at("confidence_interval").is_array() ||
            e.at("confidence_interval").size() != 2)
            throw ValidationError("stat.confidence_interval: expected two-element interval");
        double lo = 0.0, hi = 0.0;
        if (!json_number(e.at("confidence_interval")[0], lo) ||
            !json_number(e.at("confidence_interval")[1], hi) || lo > hi)
            throw ValidationError("stat.confidence_interval: invalid lower/upper ordering");
    } else if (operation == "stat.descriptive") {
        check_range(e, "stddev", 0.0, 1e300, operation, true);
        if (e.contains("q1") && e.contains("median") && e.contains("q3")) {
            double q1 = e.at("q1").get<double>(), med = e.at("median").get<double>(),
                   q3 = e.at("q3").get<double>();
            if (q1 > med + 1e-9 || med > q3 + 1e-9)
                throw ValidationError("stat.descriptive: quartiles are not ordered");
        }
        if (params.contains("data") && params.at("data").is_array()) {
            std::vector<double> data;
            for (const auto& v : params.at("data")) data.push_back(v.get<double>());
            const double mean = v_mean(data);
            const double sd = std::sqrt(v_var_sample(data));
            if (std::fabs(mean - e.at("mean").get<double>()) > 1e-9)
                throw ValidationError("stat.descriptive: mean mismatch in local validation");
            if (std::fabs(sd - e.at("stddev").get<double>()) > 1e-9)
                throw ValidationError("stat.descriptive: stddev mismatch in local validation");
            const auto sorted = sorted_copy(data);
            const double med = quantile_linear(sorted, 0.5);
            if (std::fabs(med - e.at("median").get<double>()) > 1e-9)
                throw ValidationError("stat.descriptive: median mismatch in local validation");
        }
    } else if (operation == "stat.correlation") {
        check_range(e, "correlation", -1.0, 1.0, operation, true);
        if (params.contains("x") && params.contains("y") &&
            params.at("x").is_array() && params.at("y").is_array()) {
            std::vector<double> x, y;
            for (const auto& v : params.at("x")) x.push_back(v.get<double>());
            for (const auto& v : params.at("y")) y.push_back(v.get<double>());
            const std::string method = params.value("method", std::string("pearson"));
            const double expected = method == "spearman" ? spearman_corr(x, y)
                                                         : pearson_corr(x, y);
            if (std::fabs(expected - e.at("correlation").get<double>()) > 1e-9)
                throw ValidationError("stat.correlation: local correlation mismatch");
        }
    } else if (operation == "stat.regression") {
        if (!e.contains("coefficients") || !e.at("coefficients").is_array() ||
            e.at("coefficients").empty())
            throw ValidationError("stat.regression: missing coefficients");
        for (const auto& c : e.at("coefficients"))
            if (!c.is_number() || !std::isfinite(c.get<double>()))
                throw ValidationError("stat.regression: non-finite coefficient");
        if (e.contains("r_squared")) check_range(e, "r_squared", 0.0, 1.0, operation);
        if (e.contains("deviance")) check_range(e, "deviance", 0.0, 1e300, operation);
    } else if (operation == "stat.joint_distribution") {
        if (e.contains("variance_x")) check_range(e, "variance_x", 0.0, 1e300, operation);
        if (e.contains("variance_y")) check_range(e, "variance_y", 0.0, 1e300, operation);
        if (e.contains("correlation")) check_range(e, "correlation", -1.0, 1.0, operation);
        if (e.contains("independent") && !e.at("independent").is_boolean())
            throw ValidationError("stat.joint_distribution: independent must be boolean");
        if (e.contains("covariance") && e.contains("correlation") &&
            e.contains("variance_x") && e.contains("variance_y")) {
            const double cov = e.at("covariance").get<double>();
            const double corr = e.at("correlation").get<double>();
            const double vx = e.at("variance_x").get<double>();
            const double vy = e.at("variance_y").get<double>();
            const double calc = cov / std::sqrt(vx * vy);
            if (std::fabs(calc - corr) > 1e-7)
                throw ValidationError("stat.joint_distribution: correlation/covariance mismatch");
        }
    } else if (operation == "stat.conditional_probability") {
        if (e.contains("posterior")) {
            const auto& arr = e.at("posterior");
            if (!arr.is_array() || arr.empty())
                throw ValidationError("stat.conditional_probability: invalid posterior");
            double sum = 0.0;
            for (const auto& v : arr) {
                if (!v.is_number() || v.get<double>() < -1e-12 ||
                    v.get<double>() > 1.0 + 1e-12)
                    throw ValidationError("stat.conditional_probability: posterior outside [0,1]");
                sum += v.get<double>();
            }
            if (std::fabs(sum - 1.0) > 1e-9)
                throw ValidationError("stat.conditional_probability: posterior does not sum to 1");
        }
        if (e.contains("probability"))
            check_range(e, "probability", 0.0, 1.0, operation, true);
    } else if (operation == "stat.markov_chain") {
        const char* key = e.contains("stationary_distribution")
                              ? "stationary_distribution"
                              : "distribution_after_steps";
        if (!e.contains(key) || !e.at(key).is_array() || e.at(key).empty())
            throw ValidationError("stat.markov_chain: missing distribution");
        double sum = 0.0;
        for (const auto& v : e.at(key)) {
            if (!v.is_number() || v.get<double>() < -1e-12 || v.get<double>() > 1.0 + 1e-12)
                throw ValidationError("stat.markov_chain: probability outside [0,1]");
            sum += v.get<double>();
        }
        if (std::fabs(sum - 1.0) > 1e-9)
            throw ValidationError("stat.markov_chain: distribution does not sum to 1");
    } else if (operation == "stat.estimation") {
        check_range(e, "value", -1e300, 1e300, operation, true);
    } else {
        throw ValidationError("statistics validator does not recognize operation " + operation);
    }
    return "independent numeric consistency checks passed";
}

inline void emit_stat_case(const std::string& capability,
                           const std::string& operation,
                           const json& params,
                           const json& expected,
                           const std::string& input_text,
                           const std::string& expected_text,
                           const std::string& validation_method,
                           double abs_tol = 1e-7,
                           double rel_tol = 1e-7) {
    const std::string expected_json = expected.dump();
    auto fn = [operation, params, expected_json, validation_method]() -> Outcome {
        const std::string check = validate_stat_oracle(operation, params, expected_json);
        return {expected_json, validation_method + "; " + check};
    };
    auto contract_fn = [capability, operation, params, expected_json, abs_tol,
                        rel_tol]() -> harness::ProblemContract {
        auto req = harness::topic_problem(operation, params);
        return harness::make_problem_contract(capability, req, expected_json,
                                              "distribution_summary", abs_tol, rel_tol);
    };
    harness::TestCase tc;
    tc.domain = "statistics";
    tc.input = input_text;
    tc.expected = expected_text;
    tc.validation_method = validation_method;
    tc.fn = std::move(fn);
    tc.contract_fn = std::move(contract_fn);
    harness::emit_materialized(std::move(tc));
}

// Independent closed-form/gamma/logistic helpers shared across suite units.
inline double normal_cdf(double x) { return gsl_cdf_gaussian_P(x, 1.0); }

inline double chi_square_cdf(double x, double df) {
    return gsl_cdf_chisq_P(x, df);
}

inline double chi_square_sf(double x, double df) {
    return gsl_cdf_chisq_Q(x, df);
}

inline double chi_square_quantile(double p, double df) {
    return gsl_cdf_chisq_Pinv(p, df);
}

inline double fisher_f_cdf(double x, double df1, double df2) {
    return gsl_cdf_fdist_P(x, df1, df2);
}

inline double fisher_f_sf(double x, double df1, double df2) {
    return gsl_cdf_fdist_Q(x, df1, df2);
}

inline double fisher_f_quantile(double p, double df1, double df2) {
    return gsl_cdf_fdist_Pinv(p, df1, df2);
}

inline double student_t_cdf(double x, double df) {
    return gsl_cdf_tdist_P(x, df);
}

inline double student_t_quantile(double p, double df) {
    return gsl_cdf_tdist_Pinv(p, df);
}

inline std::vector<std::vector<double>> mat_mul(
    const std::vector<std::vector<double>>& A,
    const std::vector<std::vector<double>>& B) {
    const size_t n = A.size();
    std::vector<std::vector<double>> C(n, std::vector<double>(n, 0.0));
    for (size_t i = 0; i < n; ++i)
        for (size_t k = 0; k < n; ++k)
            for (size_t j = 0; j < n; ++j) C[i][j] += A[i][k] * B[k][j];
    return C;
}

inline std::vector<double> vec_mul(const std::vector<double>& v,
                                   const std::vector<std::vector<double>>& P) {
    const size_t n = v.size();
    std::vector<double> r(n, 0.0);
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) r[j] += v[i] * P[i][j];
    return r;
}

} // namespace stath
