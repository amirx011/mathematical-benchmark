// SPDX-License-Identifier: GPL-3.0-or-later
// Shared generator helpers and builder declarations for the statistics_suite suite.
#pragma once

// Statistics suite (STA-0001..2000): canonical ProblemSpec/OracleSpec
// contracts for discrete/continuous distributions, conditioning, descriptive
// statistics, hypothesis tests, Markov chains/moments, more distributions,
// estimation/proportion tests, and regression. Independent reference values
// come from Boost.Math, GSL and closed-form algebra; no engine under test is
// used as an oracle.
#include "statistics_deps.hpp"

#include <Eigen/Dense>
#include <Eigen/LU>
#include <Eigen/QR>

#include <boost/math/distributions.hpp>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace stats_gen {


using stath::json;

using harness::ValidationError;


inline constexpr double kStatTol = 1e-7;


struct PChoice {
    const char* label;
    double value;
};

inline const PChoice kProbChoices[] = {
    {"1/4", 0.25},
    {"1/3", 1.0 / 3.0},
    {"1/2", 0.5},
    {"2/3", 2.0 / 3.0},
    {"3/5", 0.6},
};


inline json jvec_int(const std::vector<long long>& v) {
    json a = json::array();
    for (long long x : v) a.push_back(x);
    return a;
}


inline void add_case(const std::string& capability,
              const std::string& operation,
              const json& params,
              const json& expected,
              const std::string& input_text,
              const std::string& validation_method) {
    const std::string expected_text = expected.dump();
    stath::emit_stat_case(capability, operation, params, expected, input_text,
                          expected_text, validation_method, kStatTol, kStatTol);
}


// Builds the first 30 unique 2x2 positive rational probability tables in the
// same deterministic enumeration order used by the source corpus generator.
inline std::vector<std::vector<double>> joint_table_for(int index) {
    std::set<std::string> seen;
    int found = 0;
    for (int w0 = 1; w0 <= 5; ++w0) {
        for (int w1 = 1; w1 <= 5; ++w1) {
            for (int w2 = 1; w2 <= 5; ++w2) {
                for (int w3 = 1; w3 <= 5; ++w3) {
                    const long long tot = w0 + w1 + w2 + w3;
                    const std::string s00 = stath::frac_str(w0, tot);
                    const std::string s01 = stath::frac_str(w1, tot);
                    const std::string s10 = stath::frac_str(w2, tot);
                    const std::string s11 = stath::frac_str(w3, tot);
                    const std::string key = s00 + "," + s01 + ";" + s10 + "," + s11;
                    if (!seen.insert(key).second) continue;
                    if (found == index) {
                        return {{static_cast<double>(w0) / tot, static_cast<double>(w1) / tot},
                                {static_cast<double>(w2) / tot, static_cast<double>(w3) / tot}};
                    }
                    ++found;
                }
            }
        }
    }
    throw ValidationError("joint table index out of range");
}


inline json joint_summary_expected(const std::vector<std::vector<double>>& prob) {
    const size_t R = prob.size(), C = prob[0].size();
    std::vector<double> px(R, 0.0), py(C, 0.0);
    for (size_t i = 0; i < R; ++i)
        for (size_t j = 0; j < C; ++j) {
            px[i] += prob[i][j];
            py[j] += prob[i][j];
        }
    double ex = 0.0, ey = 0.0, ex2 = 0.0, ey2 = 0.0, exy = 0.0;
    for (size_t i = 0; i < R; ++i)
        for (size_t j = 0; j < C; ++j) {
            ex += static_cast<double>(i) * prob[i][j];
            ey += static_cast<double>(j) * prob[i][j];
            ex2 += static_cast<double>(i * i) * prob[i][j];
            ey2 += static_cast<double>(j * j) * prob[i][j];
            exy += static_cast<double>(i * j) * prob[i][j];
        }
    const double vx = ex2 - ex * ex;
    const double vy = ey2 - ey * ey;
    const double cov = exy - ex * ey;
    const double corr = cov / std::sqrt(vx * vy);
    bool independent = true;
    for (size_t i = 0; i < R; ++i)
        for (size_t j = 0; j < C; ++j)
            if (std::fabs(prob[i][j] - px[i] * py[j]) > 1e-9) independent = false;
    return json{{"mean_x", stath::jnum(ex, "joint.mean_x")},
                {"mean_y", stath::jnum(ey, "joint.mean_y")},
                {"variance_x", stath::jnum(vx, "joint.variance_x")},
                {"variance_y", stath::jnum(vy, "joint.variance_y")},
                {"covariance", stath::jnum(cov, "joint.covariance")},
                {"correlation", stath::jnum(corr, "joint.correlation")},
                {"independent", independent}};
}


inline void emit_joint_case(int table_index, const std::string& capability) {
    auto table = joint_table_for(table_index);
    json params = {{"x", stath::jmat(table, "joint.table")}, {"task", "summary"}};
    add_case(capability, "stat.joint_distribution", params,
             joint_summary_expected(table),
             "joint PMF summary table index=" + std::to_string(table_index),
             "marginal/covariance/correlation moments + exact independence decision");
}


inline void emit_ttest2(const std::string& capability, int seed_tag, const std::vector<double>& a,
                 const std::vector<double>& b, double alpha, const std::string& method,
                 const std::string& alt) {
    const double ma = stath::v_mean(a), mb = stath::v_mean(b);
    const double va = stath::v_var_sample(a), vb = stath::v_var_sample(b);
    const double n1 = static_cast<double>(a.size()), n2 = static_cast<double>(b.size());
    double stat = 0.0, df = 0.0;
    if (method == "pooled") {
        const double sp2 = ((n1 - 1.0) * va + (n2 - 1.0) * vb) / (n1 + n2 - 2.0);
        stat = (ma - mb) / std::sqrt(sp2 * (1.0 / n1 + 1.0 / n2));
        df = n1 + n2 - 2.0;
    } else {
        const double sa = va / n1, sb = vb / n2;
        stat = (ma - mb) / std::sqrt(sa + sb);
        df = (sa + sb) * (sa + sb) /
             (sa * sa / (n1 - 1.0) + sb * sb / (n2 - 1.0));
    }
    const double p = stath::p_value_direction(stat, alt, false, df);
    const double crit = stath::critical_value_direction(alpha, alt, false, df);
    json params = {{"statistic", "two_sample_t"},
                   {"samples", {{"a", stath::jvec(a, "tt2.a")}, {"b", stath::jvec(b, "tt2.b")}}},
                   {"alpha", alpha},
                   {"method", method},
                   {"alternative", alt}};
    json expected_obj = stath::hypothesis_expected(stat, p, crit, alpha, "two_sample_t");
    add_case(capability, "stat.hypothesis_test", params, expected_obj,
             "two-sample t method=" + method + " alt=" + alt + " alpha=" +
                 harness::fmt(alpha, 12) + " data1=" + stath::join_nums(a) +
                 " data2=" + stath::join_nums(b),
             "Welch/pooled t statistic with GSL t-distribution p-value and critical value");
    (void)seed_tag;
}


inline void emit_anova_case(const std::string& capability, const std::vector<std::vector<double>>& groups,
                     double alpha) {
    double total_sum = 0.0;
    size_t total_n = 0;
    std::string gs;
    for (size_t gi = 0; gi < groups.size(); ++gi) {
        if (gi) gs += ";";
        for (size_t j = 0; j < groups[gi].size(); ++j) {
            if (j) gs += ",";
            gs += harness::fmt(groups[gi][j], 6);
            total_sum += groups[gi][j];
            ++total_n;
        }
    }
    const double grand = total_sum / static_cast<double>(total_n);
    double ssb = 0.0, ssw = 0.0;
    for (const auto& g : groups) {
        const double m = stath::v_mean(g);
        ssb += static_cast<double>(g.size()) * (m - grand) * (m - grand);
        for (double v : g) ssw += (v - m) * (v - m);
    }
    const double df1 = static_cast<double>(groups.size() - 1);
    const double df2 = static_cast<double>(total_n - groups.size());
    const double stat = (ssb / df1) / (ssw / df2);
    const double p = stath::fisher_f_sf(stat, df1, df2);
    const double crit = stath::fisher_f_quantile(1.0 - alpha, df1, df2);
    json garr = json::array();
    for (const auto& g : groups) garr.push_back(stath::jvec(g, "anova.group"));
    json params = {{"statistic", "anova"},
                   {"groups", garr},
                   {"alpha", alpha},
                   {"alternative", "greater"}};
    json expected_obj = stath::hypothesis_expected(stat, p, crit, alpha, "anova");
    add_case(capability, "stat.hypothesis_test", params, expected_obj,
             "one-way ANOVA groups=" + gs,
             "between/within mean-square F statistic with GSL F p-value");
}


inline void emit_ci_case(const std::string& capability, const std::vector<double>& data, double level) {
    const double n = static_cast<double>(data.size());
    const double mean = stath::v_mean(data);
    const double s = std::sqrt(stath::v_var_sample(data));
    const double df = n - 1.0;
    const double crit = stath::student_t_quantile(0.5 + level / 2.0, df);
    const double half = crit * s / std::sqrt(n);
    const double lo = mean - half, hi = mean + half;
    json params = {{"parameter", "mean"},
                   {"data", stath::jvec(data, "ci.data")},
                   {"level", level},
                   {"task", "interval"}};
    json expected_obj = {
        {"confidence_interval", json::array({stath::jnum(lo, "ci.lower"),
                                             stath::jnum(hi, "ci.upper")})}};
    add_case(capability, "stat.confidence_interval", params, expected_obj,
             "CI mean level=" + harness::fmt(level, 12) + " data=" +
                 stath::join_nums(data),
             "Student-t confidence interval from sample mean and standard deviation");
}

void build_discrete_case(int local);

void build_continuous_case(int local);

void build_conditioning_case(int local);

void build_descriptive_case(int local);

void build_hypothesis_base_case(int local);

void build_markov_moments_case(int local);

void build_more_distributions_case(int local);

void build_estimation_case(int local);

void build_extra_hypothesis_case(int local);

void build_regression_case(int local);

} // namespace stats_gen
