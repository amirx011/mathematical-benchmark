#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""NumPy/SciPy statistical handlers for the python_scipy adapter."""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403

import numpy as np
from scipy import stats as sst


_DISCRETE = {"binomial", "geometric", "negbinom", "hypergeom", "poisson"}


def _make_dist(name, par):
    name = str(name)
    par = par or {}
    if name == "binomial":
        return sst.binom(int(par["n"]), float(par["p"]))
    if name == "geometric":
        return sst.geom(float(par["p"]))
    if name == "negbinom":
        return sst.nbinom(int(par["successes"]), float(par["p"]))
    if name == "hypergeom":
        return sst.hypergeom(int(par["population"]), int(par["successes"]),
                             int(par["draws"]))
    if name == "poisson":
        return sst.poisson(float(par["lambda"]))
    if name == "normal":
        return sst.norm(loc=float(par["mu"]), scale=float(par["sigma"]))
    if name == "gamma":
        return sst.gamma(a=float(par["shape"]), scale=1.0 / float(par["rate"]))
    if name == "beta":
        return sst.beta(float(par["a"]), float(par["b"]))
    if name == "chi2":
        return sst.chi2(float(par["df"]))
    if name == "t":
        return sst.t(float(par["df"]))
    if name == "f":
        return sst.f(float(par["df1"]), float(par["df2"]))
    if name == "exponential":
        return sst.expon(scale=1.0 / float(par["rate"]))
    if name == "uniform":
        a, b = float(par["a"]), float(par["b"])
        return sst.uniform(loc=a, scale=b - a)
    if name == "weibull":
        return sst.weibull_min(c=float(par["shape"]), scale=float(par["scale"]))
    if name == "lognormal":
        return sst.lognorm(s=float(par["sigma"]), scale=math.exp(float(par["mu"])))
    if name == "laplace":
        return sst.laplace(loc=float(par["mu"]), scale=float(par["scale"]))
    raise NotSupported(f"unknown distribution {name}")


def _mean_var_exact(name, par):
    name = str(name)
    if name == "binomial":
        n, p = float(par["n"]), float(par["p"])
        return n * p, n * p * (1.0 - p), n * p * (1.0 - p)
    if name == "geometric":
        p = float(par["p"])
        return 1.0 / p, (1.0 - p) / (p * p), (1.0 - p) / (p * p)
    if name == "negbinom":
        r, p = float(par["successes"]), float(par["p"])
        return r * (1.0 - p) / p, r * (1.0 - p) / (p * p), r * (1.0 - p) / (p * p)
    if name == "hypergeom":
        N, K, n = float(par["population"]), float(par["successes"]), float(par["draws"])
        frac = K / N
        mean = n * frac
        var = n * frac * (1.0 - frac) * ((N - n) / (N - 1.0) if N > 1 else 1.0)
        return mean, var, mean
    if name == "poisson":
        lam = float(par["lambda"])
        return lam, lam, lam
    if name == "normal":
        return float(par["mu"]), float(par["sigma"]) ** 2, float(par["mu"])
    if name == "gamma":
        shape, rate = float(par["shape"]), float(par["rate"])
        return shape / rate, shape / (rate * rate), shape
    if name == "beta":
        a, b = float(par["a"]), float(par["b"])
        mean = a / (a + b)
        var = a * b / ((a + b) * (a + b) * (a + b + 1.0))
        return mean, var, mean
    if name == "chi2":
        df = float(par["df"])
        return df, 2.0 * df, df
    if name == "t":
        df = float(par["df"])
        return 0.0, df / (df - 2.0), 0.0
    if name == "f":
        df1, df2 = float(par["df1"]), float(par["df2"])
        mean = df2 / (df2 - 2.0)
        var = (2.0 * df2 * df2 * (df1 + df2 - 2.0) /
               (df1 * (df2 - 2.0) * (df2 - 2.0) * (df2 - 4.0)))
        return mean, var, mean
    return None, None, None


def h_stat_pdf(p):
    dist = _make_dist(p["distribution"], p.get("parameters"))
    x = float(p["x"])
    kind = str(p.get("kind", "pdf"))
    if p["distribution"] in _DISCRETE or kind == "pmf":
        val = float(dist.pmf(x))
        return fields_response({"pmf": val})
    return fields_response({"pdf": float(dist.pdf(x))})


def h_stat_cdf(p):
    dist = _make_dist(p["distribution"], p.get("parameters"))
    kind = str(p.get("kind", "cdf"))
    if kind == "interval":
        lo, hi = float(p["lower"]), float(p["upper"])
        val = float(dist.cdf(hi) - dist.cdf(lo))
        return fields_response({"probability": val})
    x = float(p["x"])
    if kind == "sf":
        if p["distribution"] in _DISCRETE:
            val = 1.0 - float(dist.cdf(x))
        else:
            val = float(dist.sf(x))
        return fields_response({"sf": val})
    return fields_response({"cdf": float(dist.cdf(x))})


def h_stat_moments(p):
    name = str(p["distribution"])
    par = p.get("parameters") or {}
    kind = str(p.get("kind", "mean"))
    if name == "discrete_pmf":
        vals = [float(v) for v in par["values"]]
        probs = [float(v) for v in par["probabilities"]]
        if kind == "moments":
            e1 = sum(v * q for v, q in zip(vals, probs))
            e2 = sum(v * v * q for v, q in zip(vals, probs))
            e3 = sum(v * v * v * q for v, q in zip(vals, probs))
            var = e2 - e1 * e1
            return fields_response({
                "mean": e1, "second_moment": e2, "third_moment": e3,
                "variance": var,
            })
        if kind == "lotus":
            g = str(par["g"]).replace("^", "**")
            out = 0.0
            for v, q in zip(vals, probs):
                out += q * eval(g, {"__builtins__": {}}, {"x": v})
            return fields_response({"expectation": out})
    if kind == "mgf":
        points = [float(t) for t in p["points"]]
        if name == "binomial":
            n, q = int(par["n"]), float(par["p"])
            vals = [(1.0 - q + q * math.exp(t)) ** n for t in points]
            return fields_response({"mgf_values": vals})
        dist = _make_dist(name, par)
        return fields_response({"mgf_values": [float(dist.mgf(t)) for t in points]})
    if kind == "moments":
        dist = _make_dist(name, par)
        mean = float(dist.mean())
        var = float(dist.var())
        return fields_response({
            "mean": mean, "variance": var, "second_moment": var + mean * mean,
        })
    mean_x, var_x, _ = _mean_var_exact(name, par)
    if mean_x is None:
        dist = _make_dist(name, par)
        mean_x = float(dist.mean())
        var_x = float(dist.var())
    if kind == "mean":
        return fields_response({"mean": mean_x})
    if kind == "variance":
        return fields_response({"variance": var_x})
    raise NotSupported(f"unknown moments kind {kind}")


def h_stat_quantile(p):
    dist = _make_dist(p["distribution"], p.get("parameters"))
    return fields_response({"quantile": float(dist.ppf(float(p["p"])))})


def h_stat_conditional(p):
    priors = [float(v) for v in p["priors"]]
    liks = [float(v) for v in p["likelihoods"]]
    denom = sum(a * b for a, b in zip(priors, liks))
    if str(p.get("task", "posterior")) == "total":
        return fields_response({"probability": denom})
    post = [a * b / denom for a, b in zip(priors, liks)]
    return fields_response({"posterior": post})


def _quantile_linear(sorted_vals, q):
    n = len(sorted_vals)
    if n == 1:
        return float(sorted_vals[0])
    pos = (n - 1) * q
    lo = int(math.floor(pos))
    hi = min(n - 1, lo + 1)
    frac = pos - lo
    return float(sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac)


def h_stat_descriptive(p):
    data = [float(v) for v in p["data"]]
    n = len(data)
    mean = sum(data) / n
    var_s = sum((v - mean) ** 2 for v in data) / (n - 1)
    sd = math.sqrt(var_s)
    sv = sorted(data)
    m2 = sum((v - mean) ** 2 for v in data) / n
    m3 = sum((v - mean) ** 3 for v in data) / n
    m4 = sum((v - mean) ** 4 for v in data) / n
    skew = m3 / (m2 ** 1.5) if m2 > 0 else 0.0
    kurt = m4 / (m2 * m2) - 3.0 if m2 > 0 else 0.0
    return fields_response({
        "mean": mean, "stddev": sd,
        "median": _quantile_linear(sv, 0.5),
        "q1": _quantile_linear(sv, 0.25),
        "q3": _quantile_linear(sv, 0.75),
        "skewness": skew, "excess_kurtosis": kurt,
    })


def _ranks(vals):
    n = len(vals)
    idx = sorted(range(n), key=lambda i: (vals[i], i))
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and vals[idx[j + 1]] == vals[idx[i]]:
            j += 1
        avg = 0.5 * ((i + 1) + (j + 1))
        for k in range(i, j + 1):
            ranks[idx[k]] = avg
        i = j + 1
    return ranks


def _pearson(x, y):
    mx = sum(x) / len(x)
    my = sum(y) / len(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy)


def h_stat_correlation(p):
    x = [float(v) for v in p["x"]]
    y = [float(v) for v in p["y"]]
    if str(p.get("method", "pearson")) == "spearman":
        val = _pearson(_ranks(x), _ranks(y))
    else:
        val = _pearson(x, y)
    return fields_response({"correlation": val})


def _linear_fit(D, y):
    beta, _, _, _ = np.linalg.lstsq(D, y, rcond=None)
    fitted = D @ beta
    sse = float(np.sum((y - fitted) ** 2))
    my = float(np.mean(y))
    sst = float(np.sum((y - my) ** 2))
    r2 = 1.0 - sse / sst if sst > 0.0 else 0.0
    return [float(v) for v in beta], r2


def _logistic_fit(X, y):
    n_rows = len(y)
    k = len(X[0])
    cols = k + 1
    D = np.empty((n_rows, cols))
    Y = np.array(y, dtype=float)
    for i in range(n_rows):
        D[i, 0] = 1.0
        for j in range(k):
            D[i, j + 1] = X[i][j]

    def loglik(b):
        eta = D @ b
        total = 0.0
        for i in range(n_rows):
            m = 1.0 / (1.0 + math.exp(-float(eta[i])))
            mc = max(1e-300, min(1.0 - 1e-15, m))
            total += Y[i] * math.log(mc) + (1.0 - Y[i]) * math.log(1.0 - mc)
        return total

    beta = np.zeros(cols)
    ll_cur = loglik(beta)
    for _ in range(200):
        eta = D @ beta
        mu = 1.0 / (1.0 + np.exp(-eta))
        w = np.maximum(mu * (1.0 - mu), 1e-12)
        grad = D.T @ (Y - mu)
        if np.max(np.abs(grad)) < 1e-10:
            break
        H = D.T @ (w[:, None] * D)
        delta = np.linalg.solve(H, grad)
        if not np.all(np.isfinite(delta)):
            break
        step = 1.0
        accepted = False
        nxt = beta
        for _ in range(30):
            nxt = beta + step * delta
            ll_next = loglik(nxt)
            if math.isfinite(ll_next) and ll_next >= ll_cur - 1e-12:
                accepted = True
                break
            step *= 0.5
        if not accepted:
            break
        beta = nxt
        ll_cur = loglik(beta)
        if step * float(np.max(np.abs(delta))) < 1e-11:
            break
    eta = D @ beta
    deviance = 0.0
    for i in range(n_rows):
        m = 1.0 / (1.0 + math.exp(-float(eta[i])))
        mc = max(1e-300, min(1.0 - 1e-15, m))
        deviance -= 2.0 * (Y[i] * math.log(mc) + (1.0 - Y[i]) * math.log(1.0 - mc))
    return [float(v) for v in beta], float(deviance)


def h_stat_regression(p):
    task = str(p.get("task", "fit"))
    xraw = p["x"]
    y = [float(v) for v in p["y"]]
    if task == "fit":
        if xraw and isinstance(xraw[0], (list, tuple)):
            D = np.empty((len(y), len(xraw[0]) + 1))
            for i, row in enumerate(xraw):
                D[i, 0] = 1.0
                for j, v in enumerate(row):
                    D[i, j + 1] = float(v)
        else:
            D = np.empty((len(y), 2))
            for i, v in enumerate(xraw):
                D[i, 0] = 1.0
                D[i, 1] = float(v)
        coef, r2 = _linear_fit(D, np.array(y))
        return fields_response({"coefficients": coef, "r_squared": r2})
    if task == "poly":
        degree = int(p["degree"])
        D = np.empty((len(y), degree + 1))
        for i, row in enumerate(xraw):
            xv = float(row[0]) if isinstance(row, (list, tuple)) else float(row)
            power = 1.0
            for q in range(degree + 1):
                if q > 0:
                    power *= xv
                D[i, q] = power
        coef, r2 = _linear_fit(D, np.array(y))
        return fields_response({"coefficients": coef, "r_squared": r2})
    if task == "logistic":
        X = [[float(v) for v in row] for row in xraw]
        coef, dev = _logistic_fit(X, y)
        return fields_response({"coefficients": coef, "deviance": dev})
    raise NotSupported(f"unknown regression task {task}")


def h_stat_joint(p):
    prob = [[float(v) for v in row] for row in p["x"]]
    R, C = len(prob), len(prob[0])
    px = [sum(prob[i]) for i in range(R)]
    py = [sum(prob[i][j] for i in range(R)) for j in range(C)]
    ex = ey = ex2 = ey2 = exy = 0.0
    for i in range(R):
        for j in range(C):
            q = prob[i][j]
            ex += i * q
            ey += j * q
            ex2 += i * i * q
            ey2 += j * j * q
            exy += i * j * q
    vx = ex2 - ex * ex
    vy = ey2 - ey * ey
    cov = exy - ex * ey
    corr = cov / math.sqrt(vx * vy)
    independent = True
    for i in range(R):
        for j in range(C):
            if abs(prob[i][j] - px[i] * py[j]) > 1e-9:
                independent = False
    return fields_response({
        "mean_x": ex, "mean_y": ey, "variance_x": vx, "variance_y": vy,
        "covariance": cov, "correlation": corr, "independent": independent,
    })


def h_stat_markov(p):
    P = [[float(v) for v in row] for row in p["matrix"]]
    n = len(P)
    if p.get("stationary"):
        A = np.zeros((n, n))
        for i in range(n - 1):
            for j in range(n):
                A[i, j] = P[j][i] - (1.0 if i == j else 0.0)
        A[n - 1, :] = 1.0
        b = np.zeros(n)
        b[n - 1] = 1.0
        pi = np.linalg.solve(A, b)
        return fields_response({"stationary_distribution": [float(v) for v in pi]})
    init = [float(v) for v in p["initial"]]
    steps = int(p["steps"])
    acc = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(steps):
        acc = [[sum(acc[i][k] * P[k][j] for k in range(n)) for j in range(n)]
               for i in range(n)]
    dist = [sum(init[i] * acc[i][j] for i in range(n)) for j in range(n)]
    return fields_response({"distribution_after_steps": dist})


def h_stat_estimation(p):
    data = [float(v) for v in p["data"]]
    n = len(data)
    fam = str(p["family"])
    par = str(p["parameter"])
    if fam == "normal" and par == "mean":
        val = sum(data) / n
    elif fam == "normal" and par == "variance":
        m = sum(data) / n
        val = sum((v - m) ** 2 for v in data) / n
    elif fam == "bernoulli":
        val = sum(data) / n
    elif fam == "poisson":
        val = sum(data) / n
    else:
        s = sum(data)
        val = n / s if s > 0 else 0.0
    return fields_response({"value": val})


def _p_value_direction(stat, alt, normal, df):
    alt = str(alt).lower()
    if normal:
        cdf = float(sst.norm.cdf(stat))
        sf = float(sst.norm.sf(stat))
    else:
        cdf = float(sst.t.cdf(stat, df))
        sf = float(sst.t.sf(stat, df))
    if alt in ("less", "left", "lower"):
        return max(0.0, min(1.0, cdf))
    if alt in ("greater", "right", "upper"):
        return max(0.0, min(1.0, sf))
    return max(0.0, min(1.0, 2.0 * min(cdf, sf)))


def _critical_value_direction(alpha, alt, normal, df):
    alt = str(alt).lower()
    q = 1.0 - alpha / 2.0
    if alt in ("less", "left", "lower"):
        q = alpha
    elif alt in ("greater", "right", "upper"):
        q = 1.0 - alpha
    dist = sst.norm if normal else sst.t(df)
    return float(dist.ppf(q))


def _hyp_fields(stat, pval, crit, alpha):
    return fields_response({
        "statistic": stat, "p_value": pval, "critical_value": crit,
        "decision": "reject" if pval < alpha else "fail_to_reject",
    })


def h_stat_hypothesis(p):
    stat_kind = str(p["statistic"])
    alpha = float(p["alpha"])
    alt = str(p.get("alternative", "two_sided"))
    if stat_kind == "z_test":
        data = [float(v) for v in p["data"]]
        n = len(data)
        z = (sum(data) / n - float(p["mu0"])) / (float(p["sigma"]) / math.sqrt(n))
        pv = _p_value_direction(z, alt, True, 0.0)
        crit = _critical_value_direction(alpha, alt, True, 0.0)
        return _hyp_fields(z, pv, crit, alpha)
    if stat_kind == "t_test":
        data = [float(v) for v in p["data"]]
        n = len(data)
        m = sum(data) / n
        s = math.sqrt(sum((v - m) ** 2 for v in data) / (n - 1))
        df = n - 1.0
        t = (m - float(p["mu0"])) / (s / math.sqrt(n))
        pv = _p_value_direction(t, alt, False, df)
        crit = _critical_value_direction(alpha, alt, False, df)
        return _hyp_fields(t, pv, crit, alpha)
    if stat_kind == "two_sample_t":
        a = [float(v) for v in p["samples"]["a"]]
        b = [float(v) for v in p["samples"]["b"]]
        n1, n2 = float(len(a)), float(len(b))
        ma, mb = sum(a) / n1, sum(b) / n2
        va = sum((v - ma) ** 2 for v in a) / (n1 - 1.0)
        vb = sum((v - mb) ** 2 for v in b) / (n2 - 1.0)
        if str(p.get("method", "welch")) == "pooled":
            sp2 = ((n1 - 1.0) * va + (n2 - 1.0) * vb) / (n1 + n2 - 2.0)
            stat = (ma - mb) / math.sqrt(sp2 * (1.0 / n1 + 1.0 / n2))
            df = n1 + n2 - 2.0
        else:
            sa, sb = va / n1, vb / n2
            stat = (ma - mb) / math.sqrt(sa + sb)
            df = (sa + sb) ** 2 / (sa * sa / (n1 - 1.0) + sb * sb / (n2 - 1.0))
        pv = _p_value_direction(stat, alt, False, df)
        crit = _critical_value_direction(alpha, alt, False, df)
        return _hyp_fields(stat, pv, crit, alpha)
    if stat_kind == "anova":
        groups = [[float(v) for v in g] for g in p["groups"]]
        total_n = sum(len(g) for g in groups)
        grand = sum(sum(g) for g in groups) / total_n
        ssb = ssw = 0.0
        for g in groups:
            m = sum(g) / len(g)
            ssb += len(g) * (m - grand) ** 2
            ssw += sum((v - m) ** 2 for v in g)
        df1 = float(len(groups) - 1)
        df2 = float(total_n - len(groups))
        stat = (ssb / df1) / (ssw / df2)
        pv = float(sst.f.sf(stat, df1, df2))
        crit = float(sst.f.ppf(1.0 - alpha, df1, df2))
        return _hyp_fields(stat, pv, crit, alpha)
    if stat_kind == "chi_square_gof":
        obs = [float(v) for v in p["observed"]]
        exp = [float(v) for v in p["expected"]]
        chi = sum((o - e) ** 2 / e for o, e in zip(obs, exp))
        df = len(obs) - 1.0
        pv = float(sst.chi2.sf(chi, df))
        crit = float(sst.chi2.ppf(1.0 - alpha, df))
        return _hyp_fields(chi, pv, crit, alpha)
    raise NotSupported(f"unknown hypothesis test {stat_kind}")


def h_stat_ci(p):
    data = [float(v) for v in p["data"]]
    n = len(data)
    mean = sum(data) / n
    s = math.sqrt(sum((v - mean) ** 2 for v in data) / (n - 1))
    level = float(p["level"])
    crit = float(sst.t.ppf(0.5 + level / 2.0, n - 1.0))
    half = crit * s / math.sqrt(n)
    return fields_response({"confidence_interval": [mean - half, mean + half]})


def h_stat_proportion(p):
    k = float(p["k"])
    n = float(p["n"])
    p0 = float(p["p"])
    alpha = float(p["alpha"])
    alt = str(p.get("alternative", "two_sided"))
    z = (k / n - p0) / math.sqrt(p0 * (1.0 - p0) / n)
    pv = _p_value_direction(z, alt, True, 0.0)
    crit = _critical_value_direction(alpha, alt, True, 0.0)
    return _hyp_fields(z, pv, crit, alpha)


STATS_HANDLERS = {
    "stat.cdf": h_stat_cdf,
    "stat.conditional_probability": h_stat_conditional,
    "stat.confidence_interval": h_stat_ci,
    "stat.correlation": h_stat_correlation,
    "stat.descriptive": h_stat_descriptive,
    "stat.estimation": h_stat_estimation,
    "stat.hypothesis_test": h_stat_hypothesis,
    "stat.joint_distribution": h_stat_joint,
    "stat.markov_chain": h_stat_markov,
    "stat.moments": h_stat_moments,
    "stat.pdf": h_stat_pdf,
    "stat.proportion_test": h_stat_proportion,
    "stat.quantile": h_stat_quantile,
    "stat.regression": h_stat_regression,
}
