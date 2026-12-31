// SPDX-License-Identifier: GPL-3.0-or-later
// statistics_suite suite case builders, part 2.
#include "statistics_suite_helpers.hpp"

namespace stats_gen {


void build_descriptive_case(int local) {
    if (local < 80) {
        const int n = 6 + (local % 7);
        stath::SplitMix64 rng(stath::stat_block_seed(0x440, local));
        std::vector<double> data;
        for (int j = 0; j < n; ++j)
            data.push_back(static_cast<double>(rng.range(20)));
        bool all_same = true;
        for (int j = 1; j < n; ++j)
            if (data[j] != data[0]) all_same = false;
        if (all_same) data[n - 1] += 1.0;
        const auto sorted = stath::sorted_copy(data);
        const double mean = stath::v_mean(data);
        const double s = std::sqrt(stath::v_var_sample(data));
        const double median = stath::quantile_linear(sorted, 0.5);
        const double q1 = stath::quantile_linear(sorted, 0.25);
        const double q3 = stath::quantile_linear(sorted, 0.75);
        double m2 = 0.0, m3 = 0.0, m4 = 0.0;
        for (double v : data) {
            const double dd = v - mean;
            m2 += dd * dd;
            m3 += dd * dd * dd;
            m4 += dd * dd * dd * dd;
        }
        const double nD = static_cast<double>(data.size());
        m2 /= nD;
        m3 /= nD;
        m4 /= nD;
        const double skew = (m2 > 0.0) ? m3 / std::pow(m2, 1.5) : 0.0;
        const double kurt = (m2 > 0.0) ? m4 / (m2 * m2) - 3.0 : 0.0;
        json params = {{"data", stath::jvec(data, "descriptive.data")},
                       {"task", "summary"}};
        json expected_obj = {{"mean", stath::jnum(mean, "descriptive.mean")},
                             {"stddev", stath::jnum(s, "descriptive.stddev")},
                             {"median", stath::jnum(median, "descriptive.median")},
                             {"q1", stath::jnum(q1, "descriptive.q1")},
                             {"q3", stath::jnum(q3, "descriptive.q3")},
                             {"skewness", stath::jnum(skew, "descriptive.skewness")},
                             {"excess_kurtosis", stath::jnum(kurt, "descriptive.excess_kurtosis")}};
        add_case("Statistics.Descriptive", "stat.descriptive", params, expected_obj,
                 "describe[" + stath::join_nums(data) + "]",
                 "sample moments, linear-interpolated quartiles and shape summaries");
        return;
    }
    if (local < 130) {
        const int lc = local - 80;
        const int n = 5 + (lc % 6);
        stath::SplitMix64 rng(stath::stat_block_seed(0x450, lc));
        std::vector<double> x, y;
        std::vector<int> perm(n);
        for (int j = 0; j < n; ++j) x.push_back(static_cast<double>(j + 1));
        std::iota(perm.begin(), perm.end(), 1);
        for (int j = n - 1; j > 0; --j)
            std::swap(perm[j], perm[static_cast<size_t>(rng.range(static_cast<uint64_t>(j + 1)))]);
        for (int j = 0; j < n; ++j) {
            if (lc % 2 == 0)
                y.push_back(static_cast<double>(perm[j]) +
                            static_cast<double>(rng.range(3)));
            else
                y.push_back(0.5 * x[j] + static_cast<double>(rng.range(5)));
        }
        const std::string method = (lc % 2 == 0) ? "spearman" : "pearson";
        const double corr = (method == "spearman")
                                ? stath::spearman_corr(x, y)
                                : stath::pearson_corr(x, y);
        json params = {{"x", stath::jvec(x, "corr.x")},
                       {"y", stath::jvec(y, "corr.y")},
                       {"method", method}};
        json expected_obj = {{"correlation", stath::jnum(corr, "corr.value")}};
        add_case("Statistics.Descriptive", "stat.correlation", params, expected_obj,
                 method + "(x=" + stath::join_nums(x) + ", y=" + stath::join_nums(y) + ")",
                 method + " rank/product-moment correlation oracle");
        return;
    }
    if (local < 170) {
        const int lr = local - 130;
        const int n = 5 + (lr % 5);
        stath::SplitMix64 rng(stath::stat_block_seed(0x460, lr));
        std::vector<double> x, y;
        for (int j = 0; j < n; ++j) {
            const double xv = static_cast<double>(j + 1);
            x.push_back(xv);
            y.push_back(0.7 * xv + static_cast<double>(rng.range(6)) - 2.0 +
                        0.2 * xv * xv * 0.1);
        }
        const double mx = stath::v_mean(x), my = stath::v_mean(y);
        double sxx = 0.0, sxy = 0.0, syy = 0.0;
        for (int j = 0; j < n; ++j) {
            sxx += (x[j] - mx) * (x[j] - mx);
            sxy += (x[j] - mx) * (y[j] - my);
            syy += (y[j] - my) * (y[j] - my);
        }
        const double slope = sxy / sxx;
        const double intercept = my - slope * mx;
        const double r2 = (syy > 0.0) ? (sxy * sxy) / (sxx * syy) : 0.0;
        json params = {{"x", stath::jvec(x, "reg.x")},
                       {"y", stath::jvec(y, "reg.y")},
                       {"task", "fit"}};
        json expected_obj = {
            {"coefficients", json::array({stath::jnum(intercept, "reg.intercept"),
                                          stath::jnum(slope, "reg.slope")})},
            {"r_squared", stath::jnum(r2, "reg.r2")}};
        add_case("Statistics.Descriptive", "stat.regression", params, expected_obj,
                 "OLS y on x: x=" + stath::join_nums(x) + " y=" + stath::join_nums(y),
                 "closed-form OLS normal equations");
        return;
    }
    emit_joint_case(local - 170, "Statistics.Descriptive");
}


void build_hypothesis_base_case(int local) {
    if (local < 70) {
        const int n = 5 + (local % 6);
        stath::SplitMix64 rng(stath::stat_block_seed(0x510, local));
        std::vector<double> data;
        for (int j = 0; j < n; ++j)
            data.push_back(3.0 + static_cast<double>(rng.range(11)) * 0.8);
        const double mu0 = 6.0 + static_cast<double>(rng.range(5)) * 0.5;
        const double sigma = 1.0 + 0.5 * static_cast<double>(rng.range(4));
        const double alpha = (local % 3 == 0) ? 0.05 : (local % 3 == 1 ? 0.01 : 0.1);
        const std::string alt = (local % 3 == 0) ? "two_sided"
                               : (local % 3 == 1 ? "less" : "greater");
        const double stat = (stath::v_mean(data) - mu0) /
                            (sigma / std::sqrt(static_cast<double>(data.size())));
        const double p = stath::p_value_direction(stat, alt, true, 0.0);
        const double crit = stath::critical_value_direction(alpha, alt, true, 0.0);
        json params = {{"statistic", "z_test"},
                       {"data", stath::jvec(data, "z.data")},
                       {"mu0", mu0},
                       {"sigma", sigma},
                       {"alpha", alpha},
                       {"alternative", alt}};
        json expected_obj = stath::hypothesis_expected(stat, p, crit, alpha, "z_test");
        add_case("Statistics.HypothesisTests", "stat.hypothesis_test", params, expected_obj,
                 "z-test alt=" + alt + " alpha=" + harness::fmt(alpha, 12) +
                     " mu0=" + harness::fmt(mu0, 12) + " sigma=" + harness::fmt(sigma, 12) +
                     " data=" + stath::join_nums(data),
                 "one-sample z statistic with GSL normal p-value and critical value");
        return;
    }
    if (local < 140) {
        const int lt = local - 70;
        const int n = 5 + (lt % 6);
        stath::SplitMix64 rng(stath::stat_block_seed(0x520, lt));
        std::vector<double> data;
        for (int j = 0; j < n; ++j)
            data.push_back(2.0 + static_cast<double>(rng.range(13)) * 0.7);
        const double mu0 = 5.0 + static_cast<double>(rng.range(5)) * 0.5;
        const double alpha = (lt % 2 == 0) ? 0.05 : 0.1;
        const std::string alt = (lt % 3 == 0) ? "two_sided"
                               : (lt % 3 == 1 ? "less" : "greater");
        const double m = stath::v_mean(data);
        const double s = std::sqrt(stath::v_var_sample(data));
        const double df = static_cast<double>(data.size() - 1);
        const double stat = (m - mu0) / (s / std::sqrt(static_cast<double>(data.size())));
        const double p = stath::p_value_direction(stat, alt, false, df);
        const double crit = stath::critical_value_direction(alpha, alt, false, df);
        json params = {{"statistic", "t_test"},
                       {"data", stath::jvec(data, "t.data")},
                       {"mu0", mu0},
                       {"alpha", alpha},
                       {"alternative", alt}};
        json expected_obj = stath::hypothesis_expected(stat, p, crit, alpha, "t_test");
        add_case("Statistics.HypothesisTests", "stat.hypothesis_test", params, expected_obj,
                 "one-sample t alt=" + alt + " alpha=" + harness::fmt(alpha, 12) +
                     " mu0=" + harness::fmt(mu0, 12) + " data=" + stath::join_nums(data),
                 "one-sample t statistic with GSL t-distribution p-value and critical value");
        return;
    }
    if (local < 210) {
        const int lt = local - 140;
        const int n1 = 5 + (lt % 5), n2 = 5 + ((lt / 5) % 5);
        stath::SplitMix64 rng(stath::stat_block_seed(0x530, lt));
        std::vector<double> a, b;
        for (int j = 0; j < n1; ++j)
            a.push_back(3.0 + static_cast<double>(rng.range(10)) * 0.6);
        for (int j = 0; j < n2; ++j)
            b.push_back(4.0 + static_cast<double>(rng.range(10)) * 0.6);
        const double alpha = (lt % 2 == 0) ? 0.05 : 0.1;
        const std::string alt = (lt % 3 == 0) ? "two_sided"
                               : (lt % 3 == 1 ? "less" : "greater");
        const std::string method = (lt % 3 == 0) ? "welch" : "pooled";
        emit_ttest2("Statistics.HypothesisTests", 0x530, a, b, alpha, method, alt);
        return;
    }
    if (local < 260) {
        const int lc = local - 210;
        const int k = 3 + (lc % 3);
        stath::SplitMix64 rng(stath::stat_block_seed(0x540, lc));
        std::vector<double> obs, exp;
        double total = 0.0;
        for (int j = 0; j < k; ++j) {
            const double v = 5.0 + static_cast<double>(rng.range(20));
            obs.push_back(v);
            total += v;
        }
        for (int j = 0; j < k; ++j) exp.push_back(total / k);
        double chi = 0.0;
        for (int j = 0; j < k; ++j)
            chi += (obs[j] - exp[j]) * (obs[j] - exp[j]) / exp[j];
        const double df = static_cast<double>(k - 1);
        const double alpha = 0.05;
        const double p = stath::chi_square_sf(chi, df);
        const double crit = stath::chi_square_quantile(1.0 - alpha, df);
        json params = {{"statistic", "chi_square_gof"},
                       {"observed", stath::jvec(obs, "chigof.observed")},
                       {"expected", stath::jvec(exp, "chigof.expected")},
                       {"alpha", alpha},
                       {"alternative", "greater"}};
        json expected_obj = stath::hypothesis_expected(chi, p, crit, alpha, "chi_square_gof");
        add_case("Statistics.HypothesisTests", "stat.hypothesis_test", params, expected_obj,
                 "chi-square GOF observed=" + stath::join_nums(obs) +
                     " expected=" + stath::join_nums(exp),
                 "Pearson chi-square statistic with GSL chi-square upper-tail p-value");
        return;
    }
    if (local < 310) {
        const int la = local - 260;
        const int g = 2 + (la % 3);
        stath::SplitMix64 rng(stath::stat_block_seed(0x550, la));
        std::vector<std::vector<double>> groups;
        double shift = 0.0;
        for (int a = 0; a < g; ++a) {
            std::vector<double> grp;
            for (int j = 0; j < 4; ++j)
                grp.push_back(shift + static_cast<double>(rng.range(6)));
            groups.push_back(grp);
            shift += 1.5;
        }
        emit_anova_case("Statistics.HypothesisTests", groups, 0.05);
        return;
    }
    const int lc = local - 310;
    const int n = 5 + (lc % 5);
    stath::SplitMix64 rng(stath::stat_block_seed(0x560, lc));
    std::vector<double> data;
    for (int j = 0; j < n; ++j)
        data.push_back(1.0 + static_cast<double>(rng.range(13)) * 0.7);
    const double level = (lc % 3 == 0) ? 0.95 : (lc % 3 == 1 ? 0.9 : 0.99);
    emit_ci_case("Statistics.HypothesisTests", data, level);
}


void build_markov_moments_case(int local) {
    if (local < 60) {
        const bool stationary = (local % 3 == 0);
        int a = 1, b = 1, steps = 0;
        std::vector<double> init;
        if (stationary) {
            const int idx = local / 3;
            a = 1 + idx / 4;
            b = 1 + idx % 4;
        } else {
            const int t = local - (local / 3) - 1;
            a = 1 + ((t / 2) % 5);
            b = 1 + ((t / 2) % 4);
            steps = 1 + (t % 8);
            if (t % 4 == 0) init = {1.0 / 3.0, 2.0 / 3.0};
            else init = {1.0, 0.0};
        }
        const double q1 = static_cast<double>(a) / 12.0;
        const double q1c = static_cast<double>(12 - a) / 12.0;
        const double q2 = static_cast<double>(b) / 12.0;
        const double q2c = static_cast<double>(12 - b) / 12.0;
        std::vector<std::vector<double>> P = {{q1, q1c}, {q2, q2c}};
        json params = {{"matrix", stath::jmat(P, "markov.matrix")}};
        json expected_obj = json::object();
        std::string input;
        if (stationary) {
            params["stationary"] = true;
            const double pi0 = (q1c + q2 > 0.0) ? q2 / (q1c + q2) : 0.5;
            expected_obj["stationary_distribution"] =
                stath::jvec({pi0, 1.0 - pi0}, "markov.stationary");
            input = "Markov stationary P=[" + stath::frac_str(a, 12) + "," +
                    stath::frac_str(12 - a, 12) + ";" + stath::frac_str(b, 12) + "," +
                    stath::frac_str(12 - b, 12) + "]";
        } else {
            params["stationary"] = false;
            params["steps"] = steps;
            params["initial"] = stath::jvec(init, "markov.initial");
            std::vector<std::vector<double>> acc = {{1.0, 0.0}, {0.0, 1.0}};
            for (int s = 0; s < steps; ++s) acc = stath::mat_mul(acc, P);
            const auto dist = stath::vec_mul(init, acc);
            expected_obj["distribution_after_steps"] =
                stath::jvec(dist, "markov.distribution");
            std::string init_text;
            for (size_t j = 0; j < init.size(); ++j) {
                if (j) init_text += ",";
                init_text += stath::frac_str(static_cast<long long>(std::llround(init[j] * 3.0)), 3);
            }
            if (steps <= 0) init_text = "";
            input = "Markov transition P=[" + stath::frac_str(a, 12) + "," +
                    stath::frac_str(12 - a, 12) + ";" + stath::frac_str(b, 12) + "," +
                    stath::frac_str(12 - b, 12) + "] steps=" + std::to_string(steps);
        }
        add_case("Statistics.MarkovMoments", "stat.markov_chain", params, expected_obj,
                 input, "2-state Markov stationary solve / matrix-power distribution");
        return;
    }
    if (local < 100) {
        const int lm = local - 60;
        const int n = 2 + lm / 5;
        const PChoice& p = kProbChoices[lm % 5];
        const std::vector<double> points = {-0.2, 0.0, 0.15, 0.35};
        std::vector<double> values;
        for (double t : points)
            values.push_back(std::pow((1.0 - p.value) + p.value * std::exp(t),
                                      static_cast<double>(n)));
        json params = {{"distribution", "binomial"},
                       {"parameters", {{"n", n}, {"p", p.value}}},
                       {"kind", "mgf"},
                       {"points", stath::jvec(points, "mgf.points")}};
        json expected_obj = {
            {"mgf_values", stath::jvec(values, "mgf.values")}};
        add_case("Statistics.MarkovMoments", "stat.moments", params, expected_obj,
                 "MGF Binomial(n=" + std::to_string(n) + ",p=" + p.label + ")",
                 "closed-form binomial MGF (1-p+p*e^t)^n evaluated at fixed points");
        return;
    }
    if (local < 130) {
        emit_joint_case(local - 100, "Statistics.MarkovMoments");
        return;
    }
    const int le = local - 130;
    const int n = 3 + (le % 3);
    stath::SplitMix64 rng(stath::stat_block_seed(0x640, le));
    std::vector<long long> vals;
    std::vector<long long> w;
    std::vector<double> probs;
    long long tot = 0;
    const long long base = static_cast<long long>(rng.range(5));
    const long long step = 1 + static_cast<long long>(rng.range(2));
    for (int j = 0; j < n; ++j) {
        vals.push_back(base + j * step);
        const long long ww = 1 + static_cast<long long>(rng.range(4));
        w.push_back(ww);
        tot += ww;
    }
    for (int j = 0; j < n; ++j)
        probs.push_back(static_cast<double>(w[j]) / static_cast<double>(tot));
    json values_json = jvec_int(vals);
    json probs_json = stath::jvec(probs, "expectation.probs");
    std::string vs, ps_text;
    for (int j = 0; j < n; ++j) {
        if (j) { vs += ","; ps_text += ","; }
        vs += std::to_string(vals[j]);
        ps_text += stath::frac_str(w[j], tot);
    }
    if (le % 2 == 0) {
        double e1 = 0.0, e2 = 0.0, e3 = 0.0;
        for (int j = 0; j < n; ++j) {
            const double v = static_cast<double>(vals[j]);
            e1 += v * probs[j];
            e2 += v * v * probs[j];
            e3 += v * v * v * probs[j];
        }
        const double var = e2 - e1 * e1;
        json params = {{"distribution", "discrete_pmf"},
                       {"parameters", {{"values", values_json}, {"probabilities", probs_json}}},
                       {"kind", "moments"}};
        json expected_obj = {{"mean", stath::jnum(e1, "expectation.mean")},
                             {"second_moment", stath::jnum(e2, "expectation.e2")},
                             {"third_moment", stath::jnum(e3, "expectation.e3")},
                             {"variance", stath::jnum(var, "expectation.var")}};
        add_case("Statistics.MarkovMoments", "stat.moments", params, expected_obj,
                 "Discrete moments values=" + vs + " probs=" + ps_text,
                 "finite-support raw moments and variance from exact rational weights");
    } else {
        const std::string g = (le % 4 == 1) ? "x^2" : (le % 4 == 3 ? "2*x+1" : "x^3");
        double expected = 0.0;
        for (int j = 0; j < n; ++j) {
            const double v = static_cast<double>(vals[j]);
            double gv = 0.0;
            if (g == "x^2") gv = v * v;
            else if (g == "2*x+1") gv = 2.0 * v + 1.0;
            else gv = v * v * v;
            expected += probs[j] * gv;
        }
        json params = {{"distribution", "discrete_pmf"},
                       {"parameters", {{"values", values_json},
                                       {"probabilities", probs_json},
                                       {"g", g}}},
                       {"kind", "lotus"}};
        json expected_obj = {{"expectation", stath::jnum(expected, "lotus.expectation")}};
        add_case("Statistics.MarkovMoments", "stat.moments", params, expected_obj,
                 "LOTUS g=" + g + " values=" + vs + " probs=" + ps_text,
                 "law of the unconscious statistician over rational discrete PMF");
    }
}


void build_more_distributions_case(int local) {
    const int fam = local % 5;
    const char* more_tasks[] = {"density", "cdf", "quantile", "moments", "density", "cdf"};
    const std::string task = more_tasks[local % 6];
    stath::SplitMix64 rng(stath::stat_block_seed(0x710, local));
    std::string family;
    json dist_params = json::object();
    double x = 0.0, expected = 0.0, expected_mean = 0.0, expected_var = 0.0;
    std::string label;
    if (fam == 0) {
        const double a = -1.0 + static_cast<double>(rng.range(3));
        const double b = a + 1.0 + static_cast<double>(rng.range(4));
        x = (task == "quantile") ? (0.1 + 0.8 * rng.unit())
          : (task == "moments") ? 0.0
                                : a + (b - a) * (0.1 + 0.8 * rng.unit());
        family = "uniform";
        dist_params = {{"a", a}, {"b", b}};
        boost::math::uniform_distribution<double> dist(a, b);
        if (task == "density") expected = boost::math::pdf(dist, x);
        else if (task == "cdf") expected = boost::math::cdf(dist, x);
        else if (task == "quantile") expected = boost::math::quantile(dist, x);
        expected_mean = boost::math::mean(dist);
        expected_var = boost::math::variance(dist);
        label = "Uniform(a=" + harness::fmt(a, 12) + ",b=" + harness::fmt(b, 12) +
                ",x=" + harness::fmt(x, 12) + ") " + task;
    } else if (fam == 1) {
        const double rate = 0.5 + static_cast<double>(rng.range(5)) * 0.5;
        x = (task == "quantile") ? (0.1 + 0.8 * rng.unit())
          : (task == "moments") ? 0.0
                                : 0.2 + 1.8 * rng.unit();
        family = "exponential";
        dist_params = {{"rate", rate}};
        boost::math::exponential_distribution<double> dist(rate);
        if (task == "density") expected = boost::math::pdf(dist, x);
        else if (task == "cdf") expected = boost::math::cdf(dist, x);
        else if (task == "quantile") expected = boost::math::quantile(dist, x);
        expected_mean = boost::math::mean(dist);
        expected_var = boost::math::variance(dist);
        label = "Exponential(rate=" + harness::fmt(rate, 12) + ",x=" +
                harness::fmt(x, 12) + ") " + task;
    } else if (fam == 2) {
        const double shape = 1.0 + static_cast<double>(rng.range(4));
        const double scale = 0.5 + static_cast<double>(rng.range(3));
        x = (task == "quantile") ? (0.1 + 0.8 * rng.unit())
          : (task == "moments") ? 0.0
                                : 0.2 + 1.8 * rng.unit();
        family = "weibull";
        dist_params = {{"shape", shape}, {"scale", scale}};
        boost::math::weibull_distribution<double> dist(shape, scale);
        if (task == "density") expected = boost::math::pdf(dist, x);
        else if (task == "cdf") expected = boost::math::cdf(dist, x);
        else if (task == "quantile") expected = boost::math::quantile(dist, x);
        expected_mean = boost::math::mean(dist);
        expected_var = boost::math::variance(dist);
        label = "Weibull(shape=" + harness::fmt(shape, 12) + ",scale=" +
                harness::fmt(scale, 12) + ",x=" + harness::fmt(x, 12) + ") " + task;
    } else if (fam == 3) {
        const double mu = 0.2 * static_cast<double>(rng.range(5));
        const double sigma = 0.3 + 0.3 * static_cast<double>(rng.range(3));
        x = (task == "quantile") ? (0.1 + 0.8 * rng.unit())
          : (task == "moments") ? 0.0
                                : 0.5 + 2.0 * rng.unit();
        family = "lognormal";
        dist_params = {{"mu", mu}, {"sigma", sigma}};
        boost::math::lognormal_distribution<double> dist(mu, sigma);
        if (task == "density") expected = boost::math::pdf(dist, x);
        else if (task == "cdf") expected = boost::math::cdf(dist, x);
        else if (task == "quantile") expected = boost::math::quantile(dist, x);
        expected_mean = boost::math::mean(dist);
        expected_var = boost::math::variance(dist);
        label = "Lognormal(mu=" + harness::fmt(mu, 12) + ",sigma=" +
                harness::fmt(sigma, 12) + ",x=" + harness::fmt(x, 12) + ") " + task;
    } else {
        const double mu = static_cast<double>(rng.range(4)) * 0.5;
        const double scale = 0.5 + static_cast<double>(rng.range(3));
        x = (task == "quantile") ? (0.1 + 0.8 * rng.unit())
          : (task == "moments") ? 0.0
                                : 0.2 + 1.8 * rng.unit();
        family = "laplace";
        dist_params = {{"mu", mu}, {"scale", scale}};
        boost::math::laplace_distribution<double> dist(mu, scale);
        if (task == "density") expected = boost::math::pdf(dist, x);
        else if (task == "cdf") expected = boost::math::cdf(dist, x);
        else if (task == "quantile") expected = boost::math::quantile(dist, x);
        expected_mean = boost::math::mean(dist);
        expected_var = boost::math::variance(dist);
        label = "Laplace(mu=" + harness::fmt(mu, 12) + ",scale=" +
                harness::fmt(scale, 12) + ",x=" + harness::fmt(x, 12) + ") " + task;
    }

    json params = {{"distribution", family}, {"parameters", dist_params}};
    json expected_obj = json::object();
    std::string operation;
    if (task == "density") {
        operation = "stat.pdf";
        params["kind"] = "pdf";
        params["x"] = x;
        expected_obj["pdf"] = stath::jnum(expected, "more.pdf:" + label);
    } else if (task == "cdf") {
        operation = "stat.cdf";
        params["kind"] = "cdf";
        params["x"] = x;
        expected_obj["cdf"] = stath::jnum(expected, "more.cdf:" + label);
    } else if (task == "quantile") {
        operation = "stat.quantile";
        params["kind"] = "quantile";
        params["p"] = x;
        expected_obj["quantile"] = stath::jnum(expected, "more.quantile:" + label);
    } else {
        operation = "stat.moments";
        params["kind"] = "moments";
        expected_obj["mean"] = stath::jnum(expected_mean, "more.mean:" + label);
        expected_obj["variance"] = stath::jnum(expected_var, "more.variance:" + label);
        expected_obj["second_moment"] =
            stath::jnum(expected_var + expected_mean * expected_mean, "more.second:" + label);
    }
    add_case("Statistics.MoreDistributions", operation, params, expected_obj, label,
             "Boost.Math uniform/exponential/Weibull/lognormal/Laplace oracle");
}

} // namespace stats_gen
