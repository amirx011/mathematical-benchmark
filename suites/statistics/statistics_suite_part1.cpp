// SPDX-License-Identifier: GPL-3.0-or-later
// statistics_suite suite case builders, part 1.
#include "statistics_suite_helpers.hpp"

namespace stats_gen {


void build_discrete_case(int local) {
    const char* disc_kinds[] = {"pmf", "cdf", "survival", "mean", "variance"};
    const int d = local / 72;
    const std::string kind = disc_kinds[local % 5];
    stath::SplitMix64 rng(stath::stat_block_seed(0x110, local));
    std::string dist_name;
    json dist_params = json::object();
    double x_value = 0.0;
    bool has_x = false;
    std::string input;
    double expected = 0.0;
    std::string dist_desc;

    if (d == 0) {
        const int n = 2 + static_cast<int>(rng.range(20));
        const int k = static_cast<int>(rng.range(static_cast<uint64_t>(n + 1)));
        const PChoice& p = kProbChoices[rng.range(5)];
        dist_name = "binomial";
        dist_params = {{"n", n}, {"p", p.value}};
        x_value = k;
        has_x = true;
        boost::math::binomial_distribution<double> dist(static_cast<double>(n), p.value);
        if (kind == "pmf") expected = boost::math::pdf(dist, k);
        else if (kind == "cdf") expected = boost::math::cdf(dist, k);
        else if (kind == "survival") expected = 1.0 - boost::math::cdf(dist, k);
        else if (kind == "mean") expected = n * p.value;
        else expected = n * p.value * (1.0 - p.value);
        dist_desc = "Binomial(n=" + std::to_string(n) + ",k=" + std::to_string(k) +
                    ",p=" + p.label + ") " + kind;
    } else if (d == 1) {
        const int k = 1 + static_cast<int>(rng.range(18));
        const PChoice& p = kProbChoices[rng.range(5)];
        dist_name = "geometric";
        dist_params = {{"p", p.value}};
        x_value = k;
        has_x = true;
        boost::math::geometric_distribution<double> dist(p.value);
        if (kind == "pmf") expected = boost::math::pdf(dist, k - 1);
        else if (kind == "cdf") expected = boost::math::cdf(dist, k - 1);
        else if (kind == "survival") expected = 1.0 - boost::math::cdf(dist, k - 1);
        else if (kind == "mean") expected = 1.0 / p.value;
        else expected = (1.0 - p.value) / (p.value * p.value);
        dist_desc = "Geometric(p=" + std::string(p.label) + ",k=" + std::to_string(k) +
                    ") " + kind;
    } else if (d == 2) {
        const int failures = static_cast<int>(rng.range(9));
        const int successes = 1 + static_cast<int>(rng.range(5));
        const PChoice& p = kProbChoices[rng.range(5)];
        dist_name = "negbinom";
        dist_params = {{"successes", successes}, {"p", p.value}};
        x_value = failures;
        has_x = true;
        boost::math::negative_binomial_distribution<double> dist(static_cast<double>(successes),
                                                                 p.value);
        if (kind == "pmf") expected = boost::math::pdf(dist, failures);
        else if (kind == "cdf") expected = boost::math::cdf(dist, failures);
        else if (kind == "survival") expected = 1.0 - boost::math::cdf(dist, failures);
        else if (kind == "mean") expected = successes * (1.0 - p.value) / p.value;
        else expected = successes * (1.0 - p.value) / (p.value * p.value);
        dist_desc = "NegBinom(r=" + std::to_string(successes) + ",failures=" +
                    std::to_string(failures) + ",p=" + p.label + ") " + kind;
    } else if (d == 3) {
        const int N = 15 + static_cast<int>(rng.range(35));
        const int K = 1 + static_cast<int>(rng.range(static_cast<uint64_t>(N)));
        const int draws = 1 + static_cast<int>(rng.range(
            static_cast<uint64_t>(std::min(12, N) + 1)));
        const int max_k = std::min(draws, K);
        const int k = static_cast<int>(rng.range(static_cast<uint64_t>(max_k + 1)));
        dist_name = "hypergeom";
        dist_params = {{"population", N}, {"successes", K}, {"draws", draws}};
        x_value = k;
        has_x = true;
        const int lo = std::max(0, K - (N - draws));
        const int hi = std::min(K, draws);
        auto pmf_at = [&](int j) -> double {
            if (j < lo || j > hi) return 0.0;
            const long double lp =
                lgammal(static_cast<long double>(K) + 1.0L) -
                lgammal(static_cast<long double>(j) + 1.0L) -
                lgammal(static_cast<long double>(K - j) + 1.0L) +
                lgammal(static_cast<long double>(N - K) + 1.0L) -
                lgammal(static_cast<long double>(draws - j) + 1.0L) -
                lgammal(static_cast<long double>(N - K - draws + j) + 1.0L) -
                (lgammal(static_cast<long double>(N) + 1.0L) -
                 lgammal(static_cast<long double>(draws) + 1.0L) -
                 lgammal(static_cast<long double>(N - draws) + 1.0L));
            return static_cast<double>(std::exp(lp));
        };
        auto cdf_at = [&](int j) -> double {
            double sum = 0.0;
            for (int q = lo; q <= j && q <= hi; ++q) sum += pmf_at(q);
            return std::min(1.0, std::max(0.0, sum));
        };
        if (kind == "pmf") expected = pmf_at(k);
        else if (kind == "cdf") expected = cdf_at(k);
        else if (kind == "survival") expected = 1.0 - cdf_at(k);
        else if (kind == "mean") expected = static_cast<double>(draws) * K / N;
        else {
            const double frac = K / static_cast<double>(N);
            expected = static_cast<double>(draws) * frac * (1.0 - frac) *
                       ((N > 1) ? static_cast<double>(N - draws) / (N - 1) : 1.0);
        }
        dist_desc = "Hypergeom(N=" + std::to_string(N) + ",K=" + std::to_string(K) +
                    ",n=" + std::to_string(draws) + ",k=" + std::to_string(k) + ") " + kind;
    } else {
        const int k = static_cast<int>(rng.range(13));
        const double lambda = 0.5 + 0.5 * static_cast<double>(rng.range(14));
        dist_name = "poisson";
        dist_params = {{"lambda", lambda}};
        x_value = k;
        has_x = true;
        boost::math::poisson_distribution<double> dist(lambda);
        if (kind == "pmf") expected = boost::math::pdf(dist, k);
        else if (kind == "cdf") expected = boost::math::cdf(dist, k);
        else if (kind == "survival") expected = 1.0 - boost::math::cdf(dist, k);
        else if (kind == "mean") expected = lambda;
        else expected = lambda;
        dist_desc = "Poisson(lambda=" + harness::fmt(lambda, 12) + ",k=" +
                    std::to_string(k) + ") " + kind;
    }

    json params = {{"distribution", dist_name},
                   {"kind", kind == "survival" ? "sf" : kind},
                   {"parameters", dist_params}};
    json expected_obj = json::object();
    std::string operation;
    std::string field;
    if (kind == "pmf") {
        operation = "stat.pdf";
        params["x"] = x_value;
        field = "pmf";
    } else if (kind == "cdf" || kind == "survival") {
        operation = "stat.cdf";
        params["x"] = x_value;
        field = (kind == "cdf") ? "cdf" : "sf";
    } else {
        operation = "stat.moments";
        field = kind; // mean or variance
    }
    (void)has_x;
    expected_obj[field] = stath::jnum(expected, "discrete." + field + ":" + dist_desc);
    add_case("Statistics.DiscreteDistributions", operation, params, expected_obj,
             dist_desc, "Boost.Math discrete distribution oracle");
}


void build_continuous_case(int local) {
    const char* ckinds[] = {"pdf", "cdf", "survival", "mean", "variance", "quantile", "interval"};
    const int d = local % 6;
    const std::string kind = ckinds[local % 7];
    const bool is_quant = (kind == "quantile");
    const bool is_interval = (kind == "interval");
    stath::SplitMix64 rng(stath::stat_block_seed(0x220, local));
    std::string dist_name;
    json dist_params = json::object();
    json params = json::object();
    double x = 0.0, expected = 0.0;
    double lower = 0.0, upper = 0.0;
    std::string dist_desc;

    auto finish_normal = [&](double mu, double sigma) {
        boost::math::normal_distribution<double> dist(mu, sigma);
        if (kind == "pdf") expected = boost::math::pdf(dist, x);
        else if (kind == "cdf") expected = boost::math::cdf(dist, x);
        else if (kind == "survival") expected = 1.0 - boost::math::cdf(dist, x);
        else if (kind == "mean") expected = mu;
        else if (kind == "variance") expected = sigma * sigma;
        else if (kind == "quantile") expected = boost::math::quantile(dist, x);
        else expected = boost::math::cdf(dist, upper) - boost::math::cdf(dist, lower);
        dist_desc = "Normal(mu=" + harness::fmt(mu, 12) + ",sigma=" +
                    harness::fmt(sigma, 12) + ",x=" + harness::fmt(x, 12) + ") " + kind;
        if (is_interval) {
            dist_desc += " lower=" + harness::fmt(lower, 12) +
                         " upper=" + harness::fmt(upper, 12);
        }
    };
    auto finish_gamma = [&](double shape, double rate) {
        boost::math::gamma_distribution<double> dist(shape, 1.0 / rate);
        if (kind == "pdf") expected = boost::math::pdf(dist, x);
        else if (kind == "cdf") expected = boost::math::cdf(dist, x);
        else if (kind == "survival") expected = 1.0 - boost::math::cdf(dist, x);
        else if (kind == "mean") expected = shape / rate;
        else if (kind == "variance") expected = shape / (rate * rate);
        else if (kind == "quantile") expected = boost::math::quantile(dist, x);
        else expected = boost::math::cdf(dist, upper) - boost::math::cdf(dist, lower);
        dist_desc = "Gamma(shape=" + harness::fmt(shape, 12) + ",rate=" +
                    harness::fmt(rate, 12) + ",x=" + harness::fmt(x, 12) + ") " + kind;
        if (is_interval) {
            dist_desc += " lower=" + harness::fmt(lower, 12) +
                         " upper=" + harness::fmt(upper, 12);
        }
    };
    auto finish_beta = [&](double a, double b) {
        boost::math::beta_distribution<double> dist(a, b);
        if (kind == "pdf") expected = boost::math::pdf(dist, x);
        else if (kind == "cdf") expected = boost::math::cdf(dist, x);
        else if (kind == "survival") expected = 1.0 - boost::math::cdf(dist, x);
        else if (kind == "mean") expected = a / (a + b);
        else if (kind == "variance")
            expected = a * b / ((a + b) * (a + b) * (a + b + 1.0));
        else if (kind == "quantile") expected = boost::math::quantile(dist, x);
        else expected = boost::math::cdf(dist, upper) - boost::math::cdf(dist, lower);
        dist_desc = "Beta(a=" + harness::fmt(a, 12) + ",b=" +
                    harness::fmt(b, 12) + ",x=" + harness::fmt(x, 12) + ") " + kind;
        if (is_interval) {
            dist_desc += " lower=" + harness::fmt(lower, 12) +
                         " upper=" + harness::fmt(upper, 12);
        }
    };
    auto finish_chi2 = [&](double df) {
        boost::math::chi_squared_distribution<double> dist(df);
        if (kind == "pdf") expected = boost::math::pdf(dist, x);
        else if (kind == "cdf") expected = boost::math::cdf(dist, x);
        else if (kind == "survival") expected = 1.0 - boost::math::cdf(dist, x);
        else if (kind == "mean") expected = df;
        else if (kind == "variance") expected = 2.0 * df;
        else if (kind == "quantile") expected = boost::math::quantile(dist, x);
        else expected = boost::math::cdf(dist, upper) - boost::math::cdf(dist, lower);
        dist_desc = "ChiSquare(df=" + harness::fmt(df, 12) + ",x=" +
                    harness::fmt(x, 12) + ") " + kind;
        if (is_interval) {
            dist_desc += " lower=" + harness::fmt(lower, 12) +
                         " upper=" + harness::fmt(upper, 12);
        }
    };
    auto finish_t = [&](double df) {
        boost::math::students_t_distribution<double> dist(df);
        if (kind == "pdf") expected = boost::math::pdf(dist, x);
        else if (kind == "cdf") expected = boost::math::cdf(dist, x);
        else if (kind == "survival") expected = 1.0 - boost::math::cdf(dist, x);
        else if (kind == "mean") expected = 0.0;
        else if (kind == "variance") expected = df / (df - 2.0);
        else if (kind == "quantile") expected = boost::math::quantile(dist, x);
        else expected = boost::math::cdf(dist, upper) - boost::math::cdf(dist, lower);
        dist_desc = "StudentT(df=" + harness::fmt(df, 12) + ",x=" +
                    harness::fmt(x, 12) + ") " + kind;
        if (is_interval) {
            dist_desc += " lower=" + harness::fmt(lower, 12) +
                         " upper=" + harness::fmt(upper, 12);
        }
    };
    auto finish_f = [&](double df1, double df2) {
        boost::math::fisher_f_distribution<double> dist(df1, df2);
        if (kind == "pdf") expected = boost::math::pdf(dist, x);
        else if (kind == "cdf") expected = boost::math::cdf(dist, x);
        else if (kind == "survival") expected = 1.0 - boost::math::cdf(dist, x);
        else if (kind == "mean") expected = df2 / (df2 - 2.0);
        else if (kind == "variance")
            expected = 2.0 * df2 * df2 * (df1 + df2 - 2.0) /
                       (df1 * (df2 - 2.0) * (df2 - 2.0) * (df2 - 4.0));
        else if (kind == "quantile") expected = boost::math::quantile(dist, x);
        else expected = boost::math::cdf(dist, upper) - boost::math::cdf(dist, lower);
        dist_desc = "F(df1=" + harness::fmt(df1, 12) + ",df2=" +
                    harness::fmt(df2, 12) + ",x=" + harness::fmt(x, 12) + ") " + kind;
        if (is_interval) {
            dist_desc += " lower=" + harness::fmt(lower, 12) +
                         " upper=" + harness::fmt(upper, 12);
        }
    };

    if (d == 0) {
        const double mu = -2.0 + static_cast<double>(rng.range(11)) * 0.5;
        const double sigma = 0.5 + static_cast<double>(rng.range(5)) * 0.5;
        x = is_quant ? (0.05 + 0.9 * rng.unit())
                     : (mu + (rng.unit() * 4.0 - 2.0) * sigma);
        if (is_interval) {
            lower = mu - sigma;
            upper = mu + sigma;
        }
        dist_name = "normal";
        dist_params = {{"mu", mu}, {"sigma", sigma}};
        finish_normal(mu, sigma);
    } else if (d == 1) {
        const double shape = 1.0 + static_cast<double>(rng.range(5));
        const double rate = 1.0 + static_cast<double>(rng.range(3));
        x = is_quant ? (0.1 + 0.8 * rng.unit()) : (0.2 + 4.0 * rng.unit());
        if (is_interval) {
            lower = 0.5;
            upper = 2.0 + rng.unit() * 2.0;
        }
        dist_name = "gamma";
        dist_params = {{"shape", shape}, {"rate", rate}};
        finish_gamma(shape, rate);
    } else if (d == 2) {
        const double a = 1.0 + static_cast<double>(rng.range(4));
        const double b = 1.0 + static_cast<double>(rng.range(4));
        x = is_quant ? (0.1 + 0.8 * rng.unit()) : (0.05 + 0.9 * rng.unit());
        if (is_interval) {
            lower = 0.15;
            upper = 0.85;
        }
        dist_name = "beta";
        dist_params = {{"a", a}, {"b", b}};
        finish_beta(a, b);
    } else if (d == 3) {
        const double df = 1.0 + static_cast<double>(rng.range(8));
        x = is_quant ? (0.1 + 0.8 * rng.unit()) : (0.5 + 8.0 * rng.unit());
        if (is_interval) {
            lower = 0.5;
            upper = 4.0;
        }
        dist_name = "chi2";
        dist_params = {{"df", df}};
        finish_chi2(df);
    } else if (d == 4) {
        const double df = 4.0 + static_cast<double>(rng.range(10));
        x = is_quant ? (0.1 + 0.8 * rng.unit()) : (-2.0 + 4.0 * rng.unit());
        if (is_interval) {
            lower = -1.0;
            upper = 1.5;
        }
        dist_name = "t";
        dist_params = {{"df", df}};
        finish_t(df);
    } else {
        const double df1 = 2.0 + static_cast<double>(rng.range(7));
        const double df2 = 6.0 + static_cast<double>(rng.range(8));
        x = is_quant ? (0.1 + 0.8 * rng.unit()) : (0.2 + 3.0 * rng.unit());
        if (is_interval) {
            lower = 0.3;
            upper = 2.0;
        }
        dist_name = "f";
        dist_params = {{"df1", df1}, {"df2", df2}};
        finish_f(df1, df2);
    }

    json expected_obj = json::object();
    std::string operation;
    std::string field;
    params = {{"distribution", dist_name}, {"parameters", dist_params}};
    if (kind == "pdf") {
        operation = "stat.pdf";
        params["kind"] = "pdf";
        params["x"] = x;
        field = "pdf";
    } else if (kind == "cdf" || kind == "survival") {
        operation = "stat.cdf";
        params["kind"] = (kind == "cdf") ? "cdf" : "sf";
        params["x"] = x;
        field = (kind == "cdf") ? "cdf" : "sf";
    } else if (kind == "quantile") {
        operation = "stat.quantile";
        params["kind"] = "quantile";
        params["p"] = x;
        field = "quantile";
    } else if (kind == "interval") {
        operation = "stat.cdf";
        params["kind"] = "interval";
        params["lower"] = lower;
        params["upper"] = upper;
        field = "probability";
    } else {
        operation = "stat.moments";
        params["kind"] = kind;
        field = kind;
    }
    expected_obj[field] = stath::jnum(expected, "continuous." + field + ":" + dist_desc);
    add_case("Statistics.ContinuousDistributions", operation, params, expected_obj,
             dist_desc, "Boost.Math continuous distribution oracle");
}


void build_conditioning_case(int local) {
    const bool bayes = local < 70;
    const int h = 2 + (local % 3);
    stath::SplitMix64 rng(stath::stat_block_seed(0x330, local));
    std::vector<long long> weights;
    long long sumw = 0;
    for (int j = 0; j < h; ++j) {
        const long long w = 1 + static_cast<long long>(rng.range(4));
        weights.push_back(w);
        sumw += w;
    }
    std::vector<double> priors, likelihoods;
    std::string priors_text, lik_text;
    for (int j = 0; j < h; ++j) {
        priors.push_back(static_cast<double>(weights[j]) / static_cast<double>(sumw));
        if (j) priors_text += ",";
        priors_text += stath::frac_str(weights[j], sumw);
    }
    for (int j = 0; j < h; ++j) {
        long long num = 1 + static_cast<long long>(rng.range(9));
        long long den = 2 + static_cast<long long>(rng.range(7));
        if (num > den) std::swap(num, den);
        likelihoods.push_back(static_cast<double>(num) / static_cast<double>(den));
        if (j) lik_text += ",";
        lik_text += stath::frac_str(num, den);
    }
    double denom = 0.0;
    for (int j = 0; j < h; ++j) denom += priors[j] * likelihoods[j];
    json params = {{"priors", stath::jvec(priors, "conditioning.priors")},
                   {"likelihoods", stath::jvec(likelihoods, "conditioning.likelihoods")}};
    json expected_obj = json::object();
    std::string input;
    if (bayes) {
        params["task"] = "posterior";
        std::vector<double> posterior;
        for (int j = 0; j < h; ++j) posterior.push_back(priors[j] * likelihoods[j] / denom);
        expected_obj["posterior"] = stath::jvec(posterior, "conditioning.posterior");
        input = "Bayes priors=" + priors_text + " L=" + lik_text;
    } else {
        params["task"] = "total";
        expected_obj["probability"] = stath::jnum(denom, "conditioning.total");
        input = "TotalProb priors=" + priors_text + " L=" + lik_text;
    }
    add_case("Statistics.Conditioning", "stat.conditional_probability", params,
             expected_obj, input, "exact total-probability / Bayes posterior oracle");
}

} // namespace stats_gen
