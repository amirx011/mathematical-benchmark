// SPDX-License-Identifier: GPL-3.0-or-later
// statistics_suite suite case builders, part 3.
#include "statistics_suite_helpers.hpp"

namespace stats_gen {


void build_estimation_case(int local) {
    if (local < 60) {
        const int fam = local % 5;
        const int n = 6 + (local % 4);
        stath::SplitMix64 rng(stath::stat_block_seed(0x810, local));
        std::vector<double> data;
        for (int j = 0; j < n; ++j) {
            double v = 0.0;
            if (fam == 2) v = static_cast<double>(rng.range(2));
            else if (fam == 3) v = static_cast<double>(rng.range(6));
            else if (fam == 4) v = 0.5 + static_cast<double>(rng.range(20)) * 0.25;
            else v = static_cast<double>(stath::rng_range_int(rng, 1, 15));
            data.push_back(v);
        }
        std::string family, parameter;
        if (fam == 0) { family = "normal"; parameter = "mean"; }
        else if (fam == 1) { family = "normal"; parameter = "variance"; }
        else if (fam == 2) { family = "bernoulli"; parameter = "prob"; }
        else if (fam == 3) { family = "poisson"; parameter = "rate"; }
        else { family = "exponential"; parameter = "rate"; }
        double expected = 0.0;
        const double nd = static_cast<double>(data.size());
        if (family == "normal" && parameter == "mean") {
            expected = stath::v_mean(data);
        } else if (family == "normal" && parameter == "variance") {
            const double m = stath::v_mean(data);
            double ss = 0.0;
            for (double v : data) ss += (v - m) * (v - m);
            expected = ss / nd;
        } else if (family == "bernoulli") {
            double s = 0.0;
            for (double v : data) s += v;
            expected = s / nd;
        } else if (family == "poisson") {
            expected = stath::v_mean(data);
        } else {
            double s = 0.0;
            for (double v : data) s += v;
            expected = s > 0.0 ? nd / s : 0.0;
        }
        json params = {{"family", family},
                       {"parameter", parameter},
                       {"data", stath::jvec(data, "est.data")},
                       {"task", "mle"}};
        json expected_obj = {{"value", stath::jnum(expected, "est.value")}};
        add_case("Statistics.Estimation", "stat.estimation", params, expected_obj,
                 "MLE family=" + family + " parameter=" + parameter + " data=" +
                     stath::join_nums(data),
                 "closed-form maximum-likelihood estimator oracle");
        return;
    }
    const int lp = local - 60;
    stath::SplitMix64 rng(stath::stat_block_seed(0x820, lp));
    const int n = 20 + static_cast<int>(rng.range(100));
    const int successes = static_cast<int>(rng.range(static_cast<uint64_t>(n + 1)));
    const int p_idx = stath::rng_range_int(rng, 1, 5);
    const PChoice& p0 = kProbChoices[p_idx];
    const double alpha = (lp % 2 == 0) ? 0.05 : 0.1;
    const std::string alt = (lp % 3 == 0) ? "two_sided"
                            : (lp % 3 == 1 ? "less" : "greater");
    const double phat = static_cast<double>(successes) / static_cast<double>(n);
    const double z = (phat - p0.value) /
                     std::sqrt(p0.value * (1.0 - p0.value) / static_cast<double>(n));
    const double p = stath::p_value_direction(z, alt, true, 0.0);
    const double crit = stath::critical_value_direction(alpha, alt, true, 0.0);
    json params = {{"statistic", "one_proportion"},
                   {"k", successes},
                   {"n", n},
                   {"p", p0.value},
                   {"alpha", alpha},
                   {"alternative", alt}};
    json expected_obj = stath::hypothesis_expected(z, p, crit, alpha, "one_proportion");
    add_case("Statistics.Estimation", "stat.proportion_test", params, expected_obj,
             "Prop test successes=" + std::to_string(successes) + " n=" +
                 std::to_string(n) + " p0=" + p0.label + " alpha=" +
                 harness::fmt(alpha, 12) + " alt=" + alt,
             "one-proportion z statistic with GSL normal p-value and critical value");
}


void build_extra_hypothesis_case(int local) {
    if (local < 60) {
        const int lt = local;
        const int n1 = 5 + (lt % 5), n2 = 5 + ((lt / 5) % 5);
        stath::SplitMix64 rng(stath::stat_block_seed(0x910, lt));
        std::vector<double> a, b;
        for (int j = 0; j < n1; ++j)
            a.push_back(2.5 + static_cast<double>(rng.range(10)) * 0.5);
        for (int j = 0; j < n2; ++j)
            b.push_back(3.5 + static_cast<double>(rng.range(10)) * 0.5);
        const double alpha = (lt % 2 == 0) ? 0.05 : 0.1;
        const std::string alt = (lt % 3 == 0) ? "two_sided"
                               : (lt % 3 == 1 ? "less" : "greater");
        const std::string method = (lt % 3 == 0) ? "welch" : "pooled";
        emit_ttest2("Statistics.HypothesisTests", 0x910, a, b, alpha, method, alt);
        return;
    }
    if (local < 100) {
        const int la = local - 60;
        const int g = 2 + (la % 3);
        stath::SplitMix64 rng(stath::stat_block_seed(0x920, la));
        std::vector<std::vector<double>> groups;
        double shift = 0.0;
        for (int a = 0; a < g; ++a) {
            std::vector<double> grp;
            for (int j = 0; j < 4; ++j)
                grp.push_back(shift + static_cast<double>(rng.range(6)));
            groups.push_back(grp);
            shift += 1.2;
        }
        emit_anova_case("Statistics.HypothesisTests", groups, 0.05);
        return;
    }
    const int lc = local - 100;
    const int n = 5 + (lc % 5);
    stath::SplitMix64 rng(stath::stat_block_seed(0x930, lc));
    std::vector<double> data;
    for (int j = 0; j < n; ++j)
        data.push_back(0.5 + static_cast<double>(rng.range(13)) * 0.6);
    const double level = (lc % 3 == 0) ? 0.95 : (lc % 3 == 1 ? 0.9 : 0.99);
    emit_ci_case("Statistics.HypothesisTests", data, level);
}


void build_regression_case(int local) {
    if (local < 16) {
        const int n = 8 + (local % 5);
        stath::SplitMix64 rng(stath::stat_block_seed(0xA10, local));
        std::vector<std::vector<double>> X;
        std::vector<double> y;
        for (int j = 0; j < n; ++j) {
            const double x0 = static_cast<double>(j + 1);
            const double x1 = 1.0 + static_cast<double>((j * 3 + local) % 6);
            X.push_back({x0, x1});
            y.push_back(1.0 + 0.5 * x0 - 0.3 * x1 +
                        0.4 * static_cast<double>(rng.range(5)));
        }
        const size_t n_rows = y.size(), k = X.front().size(), cols = k + 1;
        Eigen::MatrixXd D(static_cast<Eigen::Index>(n_rows),
                          static_cast<Eigen::Index>(cols));
        Eigen::VectorXd Y(static_cast<Eigen::Index>(n_rows));
        for (size_t i = 0; i < n_rows; ++i) {
            D(static_cast<Eigen::Index>(i), 0) = 1.0;
            for (size_t j = 0; j < k; ++j)
                D(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j + 1)) = X[i][j];
            Y(static_cast<Eigen::Index>(i)) = y[i];
        }
        const Eigen::VectorXd beta = D.colPivHouseholderQr().solve(Y);
        const Eigen::VectorXd fitted = D * beta;
        double sse = 0.0, sst = 0.0;
        const double my = stath::v_mean(y);
        for (size_t i = 0; i < n_rows; ++i) {
            const double e = y[i] - fitted(static_cast<Eigen::Index>(i));
            sse += e * e;
            sst += (y[i] - my) * (y[i] - my);
        }
        const double r2 = sst > 0.0 ? 1.0 - sse / sst : 0.0;
        json Xj = json::array();
        for (const auto& row : X) Xj.push_back(stath::jvec(row, "mreg.x"));
        std::vector<double> coef;
        for (size_t j = 0; j < cols; ++j)
            coef.push_back(beta(static_cast<Eigen::Index>(j)));
        json params = {{"task", "fit"}, {"x", Xj}, {"y", stath::jvec(y, "mreg.y")}};
        json expected_obj = {{"coefficients", stath::jvec(coef, "mreg.coef")},
                             {"r_squared", stath::jnum(r2, "mreg.r2")}};
        add_case("Statistics.Regression", "stat.regression", params, expected_obj,
                 "Multiple OLS task=fit n=" + std::to_string(n) +
                     " x=" + harness::fmt(0.0, 1) + " (matrix) y=" +
                     stath::join_nums(y),
                 "Eigen QR multiple OLS with intercept and R^2");
        return;
    }
    if (local < 28) {
        const int lp = local - 16;
        const int n = 6 + (lp % 4);
        const int degree = (lp % 2 == 0) ? 2 : 3;
        const double base = 0.5 * static_cast<double>(lp / 4);
        stath::SplitMix64 rng(stath::stat_block_seed(0xA20, lp));
        std::vector<std::vector<double>> X;
        std::vector<double> y;
        for (int j = 0; j < n; ++j) {
            const double xv = 1.0 + static_cast<double>(j) + base;
            X.push_back({xv});
            double yv = 2.0 + 0.5 * xv - 0.25 * xv * xv;
            if (degree == 3) yv += 0.05 * xv * xv * xv;
            yv += 0.3 * static_cast<double>(rng.range(5));
            y.push_back(yv);
        }
        const size_t n_rows = y.size();
        const size_t cols = static_cast<size_t>(degree + 1);
        Eigen::MatrixXd D(static_cast<Eigen::Index>(n_rows),
                          static_cast<Eigen::Index>(cols));
        Eigen::VectorXd Y(static_cast<Eigen::Index>(n_rows));
        for (size_t i = 0; i < n_rows; ++i) {
            const double xv = X[i][0];
            double power = 1.0;
            for (size_t q = 0; q < cols; ++q) {
                if (q > 0) power *= xv;
                D(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(q)) = power;
            }
            Y(static_cast<Eigen::Index>(i)) = y[i];
        }
        const Eigen::VectorXd beta = D.colPivHouseholderQr().solve(Y);
        const Eigen::VectorXd fitted = D * beta;
        double sse = 0.0, sst = 0.0;
        const double my = stath::v_mean(y);
        for (size_t i = 0; i < n_rows; ++i) {
            const double e = y[i] - fitted(static_cast<Eigen::Index>(i));
            sse += e * e;
            sst += (y[i] - my) * (y[i] - my);
        }
        const double r2 = sst > 0.0 ? 1.0 - sse / sst : 0.0;
        json Xj = json::array();
        for (const auto& row : X) Xj.push_back(stath::jvec(row, "preg.x"));
        std::vector<double> coef;
        for (size_t j = 0; j < cols; ++j)
            coef.push_back(beta(static_cast<Eigen::Index>(j)));
        json params = {{"task", "poly"},
                       {"degree", degree},
                       {"x", Xj},
                       {"y", stath::jvec(y, "preg.y")}};
        json expected_obj = {{"coefficients", stath::jvec(coef, "preg.coef")},
                             {"r_squared", stath::jnum(r2, "preg.r2")}};
        add_case("Statistics.Regression", "stat.regression", params, expected_obj,
                 "Polynomial regression task=poly degree=" + std::to_string(degree) +
                     " n=" + std::to_string(n) + " y=" + stath::join_nums(y),
                 "Eigen Vandermonde polynomial OLS with R^2");
        return;
    }
    const int ll = local - 28;
    const int n = 10 + (ll % 5);
    const int pattern = ll % 3;
    std::vector<std::vector<double>> X;
    std::vector<double> y;
    for (int j = 0; j < n; ++j) {
        X.push_back({static_cast<double>(j + 1)});
        bool one = false;
        if (pattern == 0) one = (j % 2 == 1);
        else if (pattern == 1) one = ((j % 4) == 2 || (j % 4) == 3);
        else one = ((j % 4) == 1 || (j % 4) == 2);
        y.push_back(one ? 1.0 : 0.0);
    }
    const size_t n_rows = y.size();
    const size_t k = X.front().size();
    const size_t cols = k + 1;
    Eigen::MatrixXd D(static_cast<Eigen::Index>(n_rows),
                      static_cast<Eigen::Index>(cols));
    Eigen::VectorXd Y(static_cast<Eigen::Index>(n_rows));
    for (size_t i = 0; i < n_rows; ++i) {
        D(static_cast<Eigen::Index>(i), 0) = 1.0;
        for (size_t j = 0; j < k; ++j)
            D(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j + 1)) = X[i][j];
        Y(static_cast<Eigen::Index>(i)) = y[i];
    }
    Eigen::VectorXd beta = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(cols));
    auto log_lik = [&](const Eigen::VectorXd& b) {
        const Eigen::VectorXd eta = D * b;
        double llv = 0.0;
        for (size_t i = 0; i < n_rows; ++i) {
            const double m = 1.0 / (1.0 + std::exp(-eta(static_cast<Eigen::Index>(i))));
            const double mc = std::max(1e-300, std::min(1.0 - 1e-15, m));
            llv += y[i] * std::log(mc) + (1.0 - y[i]) * std::log(1.0 - mc);
        }
        return llv;
    };
    double ll_cur = log_lik(beta);
    bool converged = false;
    for (int iter = 0; iter < 200; ++iter) {
        const Eigen::VectorXd eta = D * beta;
        Eigen::VectorXd mu(static_cast<Eigen::Index>(n_rows));
        Eigen::VectorXd w(static_cast<Eigen::Index>(n_rows));
        for (size_t i = 0; i < n_rows; ++i) {
            const double m = 1.0 / (1.0 + std::exp(-eta(static_cast<Eigen::Index>(i))));
            mu(static_cast<Eigen::Index>(i)) = m;
            w(static_cast<Eigen::Index>(i)) = std::max(m * (1.0 - m), 1e-12);
        }
        const Eigen::VectorXd grad = D.transpose() * (Y - mu);
        if (grad.cwiseAbs().maxCoeff() < 1e-10) { converged = true; break; }
        const Eigen::MatrixXd H = D.transpose() * w.asDiagonal() * D;
        const Eigen::VectorXd delta = H.ldlt().solve(grad);
        if (!delta.allFinite()) break;
        double step = 1.0;
        Eigen::VectorXd next = beta;
        bool accepted = false;
        for (int halve = 0; halve < 30; ++halve) {
            next = beta + step * delta;
            const double ll_next = log_lik(next);
            if (std::isfinite(ll_next) && ll_next >= ll_cur - 1e-12) {
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if (!accepted) break;
        beta = next;
        ll_cur = log_lik(beta);
        if (step * delta.cwiseAbs().maxCoeff() < 1e-11) { converged = true; break; }
    }
    if (!converged) throw ValidationError("logistic regression oracle did not converge");
    const Eigen::VectorXd eta = D * beta;
    double deviance = 0.0;
    for (size_t i = 0; i < n_rows; ++i) {
        const double m = 1.0 / (1.0 + std::exp(-eta(static_cast<Eigen::Index>(i))));
        const double mc = std::max(1e-300, std::min(1.0 - 1e-15, m));
        deviance -= 2.0 * (y[i] * std::log(mc) + (1.0 - y[i]) * std::log(1.0 - mc));
    }
    json Xj = json::array();
    for (const auto& row : X) Xj.push_back(stath::jvec(row, "logreg.x"));
    std::vector<double> coef;
    for (size_t j = 0; j < cols; ++j)
        coef.push_back(beta(static_cast<Eigen::Index>(j)));
    json params = {{"task", "logistic"},
                   {"x", Xj},
                   {"y", stath::jvec(y, "logreg.y")}};
    json expected_obj = {{"coefficients", stath::jvec(coef, "logreg.coef")},
                         {"deviance", stath::jnum(deviance, "logreg.deviance")}};
    add_case("Statistics.Regression", "stat.regression", params, expected_obj,
             "Logistic regression task=logistic n=" + std::to_string(n) +
                 " y=" + stath::join_nums(y),
             "Eigen Newton-Raphson binomial logistic MLE and deviance");
}

} // namespace stats_gen
