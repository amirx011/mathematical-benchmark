// SPDX-License-Identifier: GPL-3.0-or-later
// PDE local oracle validation and emission helpers (split from deps).
#pragma once

#include "pde_base.hpp"

namespace pde {
// ---------------------------------------------------------------------------
inline double pd(const json& p, const char* key) {
    if (!p.contains(key) || !p[key].is_number())
        throw ValidationError(std::string("PDE params missing numeric field ") + key);
    return p[key].get<double>();
}

inline int pi(const json& p, const char* key) {
    if (!p.contains(key) || !p[key].is_number())
        throw ValidationError(std::string("PDE params missing integer field ") + key);
    return static_cast<int>(std::llround(p[key].get<double>()));
}

inline std::string ps(const json& p, const char* key) {
    if (!p.contains(key) || !p[key].is_string())
        throw ValidationError(std::string("PDE params missing string field ") + key);
    return p[key].get<std::string>();
}

inline double expect_num(const json& got, const char* key, const std::string& what) {
    if (!got.contains(key))
        throw ValidationError(what + ": missing expected field " + key);
    if (!got[key].is_number())
        throw ValidationError(what + ": expected field " + key + " must be numeric");
    const double v = got[key].get<double>();
    if (!std::isfinite(v))
        throw ValidationError(what + ": field " + key + " is not finite");
    return v;
}

inline std::string expect_str(const json& got, const char* key, const std::string& what) {
    if (!got.contains(key) || !got[key].is_string())
        throw ValidationError(what + ": missing string field " + key);
    return got[key].get<std::string>();
}

inline std::vector<double> expect_vec(const json& got, const char* key,
                                      const std::string& what) {
    if (!got.contains(key) || !got[key].is_array())
        throw ValidationError(what + ": missing array field " + key);
    std::vector<double> out;
    for (const auto& v : got[key]) {
        if (!v.is_number() || !std::isfinite(v.get<double>()))
            throw ValidationError(what + ": field " + key + " must contain finite numbers");
        out.push_back(v.get<double>());
    }
    return out;
}

inline void check_num_field(const json& got, const char* key, double want,
                            const std::string& what, double tol = 1e-5) {
    const double g = expect_num(got, key, what);
    if (!close_num(g, want, tol))
        throw ValidationError(what + ": field " + key + " mismatch (got " +
                              num_text(g) + ", want " + num_text(want) + ")");
}

inline void check_str_field(const json& got, const char* key, const std::string& want,
                            const std::string& what) {
    const std::string g = expect_str(got, key, what);
    if (g != want)
        throw ValidationError(what + ": field " + key + " mismatch (got " + g +
                              ", want " + want + ")");
}

inline void check_vec_field(const json& got, const char* key,
                            const std::vector<double>& want,
                            const std::string& what, double tol = 2e-5) {
    const std::vector<double> g = expect_vec(got, key, what);
    if (g.size() != want.size())
        throw ValidationError(what + ": field " + key + " length mismatch");
    for (size_t i = 0; i < want.size(); ++i) {
        if (!close_num(g[i], want[i], tol))
            throw ValidationError(what + ": field " + key + " mismatch at index " +
                                  std::to_string(i));
    }
}

inline std::string validate_pde_oracle(const std::string& operation,
                                       const json& params,
                                       const std::string& expected_json) {
    json got;
    try {
        got = json::parse(expected_json);
    } catch (...) {
        throw ValidationError("PDE expected JSON is not valid JSON");
    }
    if (!got.is_object())
        throw ValidationError("PDE expected JSON must be an object");
    const std::string what = operation;

    if (operation == "pde.classify") {
        const double A = pd(params, "A");
        const double B = pd(params, "B");
        const double C = pd(params, "C");
        auto [type, disc] = classify_pde(A, B, C);
        const std::string mode = params.value("case", std::string("constant"));
        const std::string want = mode == "variable" ? type + " everywhere" : type;
        check_str_field(got, "classification", want, what);
        check_num_field(got, "discriminant", disc, what, 1e-8);
        return "independent discriminant/classification check passed";
    }

    if (operation == "pde.transport") {
        const double a = pd(params, "a"), b = pd(params, "b"), c = pd(params, "c");
        if (std::fabs(b) < 1e-12)
            throw ValidationError(what + ": transport b must be nonzero");
        const NodePtr f = compile_expr(ps(params, "f"));
        const double x = pd(params, "x"), y = pd(params, "y");
        const double want = first_order_solution(a, b, c, f, x, y);
        check_num_field(got, "value", want, what);
        return "independent transport characteristic evaluation passed";
    }

    if (operation == "pde.characteristics") {
        const std::string mode = params.value("case", std::string("characteristics"));
        if (mode == "quasilinear") {
            const double c = pd(params, "c"), b = pd(params, "b");
            const double k = pd(params, "k");
            const NodePtr f = compile_expr(ps(params, "f"));
            const double x = pd(params, "x"), t = pd(params, "t");
            const double want = implicit_transport_root(f, c, b, x, t);
            const double shock = 1.0 / (c * k);
            check_num_field(got, "value", want, what, 2e-5);
            check_num_field(got, "shock_time", shock, what, 1e-8);
            const double residual = want - eval_at_x(f, x - (c * want + b) * t);
            if (std::fabs(residual) > 1e-7)
                throw ValidationError(what + ": implicit characteristic residual too large");
            return "independent implicit characteristic root and shock-time check passed";
        }
        const double a = pd(params, "a"), b = pd(params, "b");
        const double p = pd(params, "p"), q = pd(params, "q");
        const NodePtr f = compile_expr(ps(params, "f"));
        const double x = pd(params, "x"), y = pd(params, "y");
        const double want = characteristics_solution(a, b, p, q, f, x, y);
        check_num_field(got, "value", want, what);
        return "independent characteristics solution evaluation passed";
    }

    if (operation == "pde.solve") {
        const double A = pd(params, "A"), C = pd(params, "C");
        const double L = pd(params, "L");
        const int mode = pi(params, "mode");
        const double x = pd(params, "x"), y = pd(params, "y");
        auto u = [&](double xx, double yy) {
            return separation_solution(A, C, L, mode, xx, yy);
        };
        const double want = u(x, y);
        check_num_field(got, "value", want, what);
        const double h = 1e-4;
        const double uxx = (u(x + h, y) - 2.0 * u(x, y) + u(x - h, y)) / (h * h);
        const double uyy = (u(x, y + h) - 2.0 * u(x, y) + u(x, y - h)) / (h * h);
        const double residual = A * uxx + C * uyy;
        if (std::fabs(residual) > 1e-3 * (1.0 + std::fabs(A * uxx) + std::fabs(C * uyy)))
            throw ValidationError(what + ": separated solution residual too large");
        if (std::fabs(u(0.0, y)) > 1e-9 || std::fabs(u(L, y)) > 1e-9)
            throw ValidationError(what + ": separated solution boundary failure");
        return "independent separation-mode PDE residual and boundary check passed";
    }

    if (operation == "pde.heat_ivp") {
        const int m = pi(params, "m");
        const double amp = pd(params, "amp"), alpha = pd(params, "alpha");
        const double L = pd(params, "L");
        const double x = pd(params, "x"), t = pd(params, "t");
        const double want = heat_series_solution(amp, alpha, L, m, x, t);
        const double rate = heat_series_decay(alpha, L, m);
        check_num_field(got, "value", want, what);
        check_num_field(got, "decay_rate", rate, what, 1e-8);
        if (std::fabs(heat_series_solution(amp, alpha, L, m, 0.0, t)) > 1e-9 ||
            std::fabs(heat_series_solution(amp, alpha, L, m, L, t)) > 1e-9)
            throw ValidationError(what + ": heat-series boundary failure");
        return "independent heat-series value, decay-rate, and boundary check passed";
    }

    if (operation == "pde.wave_ivp") {
        const std::string mode = params.value("case", std::string("series"));
        if (mode == "dalembert") {
            const std::string domain = ps(params, "domain");
            const double c = pd(params, "c"), x = pd(params, "x"), t = pd(params, "t");
            if (domain == "unbounded") {
                const NodePtr f = compile_expr(ps(params, "f"));
                const NodePtr g = compile_expr(ps(params, "g"));
                const double want = dalembert_unbounded_value(f, g, c, x, t, 1000);
                check_num_field(got, "value", want, what, 2e-5);
                return "independent d'Alembert quadrature check passed";
            }
            const double L = pd(params, "L");
            const int mf = pi(params, "mf"), mg = pi(params, "mg");
            const double ampf = pd(params, "ampf"), ampg = pd(params, "ampg");
            const double want = dalembert_finite_value(L, c, x, t, mf, mg, ampf, ampg);
            check_num_field(got, "value", want, what);
            if (std::fabs(dalembert_finite_value(L, c, x, 0.0, mf, mg, ampf, ampg) -
                          ampf * std::sin(mf * kPi * x / L)) > 1e-7)
                throw ValidationError(what + ": finite d'Alembert initial condition failed");
            return "independent finite d'Alembert mode check passed";
        }
        const int m = pi(params, "m");
        const double amp = pd(params, "amp"), c = pd(params, "c");
        const double L = pd(params, "L");
        const double x = pd(params, "x"), t = pd(params, "t");
        const double want = wave_series_solution(amp, c, L, m, x, t);
        const double freq = wave_series_frequency(c, L, m);
        check_num_field(got, "value", want, what);
        check_num_field(got, "frequency", freq, what, 1e-8);
        if (std::fabs(wave_series_solution(amp, c, L, m, 0.0, t)) > 1e-9 ||
            std::fabs(wave_series_solution(amp, c, L, m, L, t)) > 1e-9)
            throw ValidationError(what + ": wave-series boundary failure");
        return "independent wave-series value, frequency, and boundary check passed";
    }

    if (operation == "pde.laplace_bvp") {
        const int m = pi(params, "m");
        const double amp = pd(params, "amp"), a = pd(params, "a"), b = pd(params, "b");
        const double x = pd(params, "x"), y = pd(params, "y");
        const double want = laplace_series_solution(amp, a, b, m, x, y);
        check_num_field(got, "value", want, what);
        if (std::fabs(laplace_series_solution(amp, a, b, m, x, 0.0)) > 1e-9)
            throw ValidationError(what + ": Laplace mode fails zero boundary at y=0");
        const double top = laplace_series_solution(amp, a, b, m, x, b);
        const double expected_top = amp * std::sin(m * kPi * x / a);
        if (!close_num(top, expected_top, 1e-7))
            throw ValidationError(what + ": Laplace mode upper boundary mismatch");
        return "independent Laplace-series value and boundary checks passed";
    }

    if (operation == "pde.heat_kernel") {
        const int mode = pi(params, "mode");
        const double alpha = pd(params, "alpha"), coef = pd(params, "coef");
        const double x = pd(params, "x"), t = pd(params, "t");
        const double want = heat_kernel_solution(mode, alpha, coef, x, t);
        check_num_field(got, "value", want, what);
        return "independent heat-kernel closed-form evolution check passed";
    }

    if (operation == "pde.disk_bvp") {
        const double R = pd(params, "R");
        const int mode = pi(params, "mode"), k = pi(params, "k");
        const double amp = pd(params, "amp");
        const double r = pd(params, "r"), theta = pd(params, "theta");
        const double want = disk_solution(R, mode, k, amp, r, theta);
        check_num_field(got, "value", want, what);
        const double boundary = disk_solution(R, mode, k, amp, R, theta);
        double boundary_want = amp;
        if (mode == 1) boundary_want = amp * std::sin(k * theta);
        if (mode == 2) boundary_want = amp * std::cos(k * theta);
        if (!close_num(boundary, boundary_want, 1e-7))
            throw ValidationError(what + ": disk boundary value mismatch");
        return "independent disk harmonic mode and boundary check passed";
    }

    if (operation == "pde.annulus_bvp") {
        const double R1 = pd(params, "R1"), R2 = pd(params, "R2");
        const int k = pi(params, "k"), trig = pi(params, "trig");
        const double amp = pd(params, "amp");
        const double r = pd(params, "r"), theta = pd(params, "theta");
        const double want = annulus_solution(R1, R2, k, trig, amp, r, theta);
        check_num_field(got, "value", want, what);
        if (std::fabs(annulus_solution(R1, R2, k, trig, amp, R1, theta)) > 1e-8)
            throw ValidationError(what + ": annulus inner boundary not zero");
        const double outer = annulus_solution(R1, R2, k, trig, amp, R2, theta);
        const double outer_want = amp * (trig == 1 ? std::sin(k * theta)
                                                   : std::cos(k * theta));
        if (!close_num(outer, outer_want, 1e-7))
            throw ValidationError(what + ": annulus outer boundary mismatch");
        return "independent annulus harmonic mode and boundary check passed";
    }

    if (operation == "pde.sphere_bvp") {
        const double R = pd(params, "R");
        const int l = pi(params, "l");
        const double amp = pd(params, "amp");
        const double r = pd(params, "r"), theta = pd(params, "theta");
        const double want = sphere_solution(R, l, amp, r, theta);
        check_num_field(got, "value", want, what);
        const double boundary = sphere_solution(R, l, amp, R, theta);
        const double bwant = amp * legendre_P(l, std::cos(theta));
        if (!close_num(boundary, bwant, 1e-7))
            throw ValidationError(what + ": sphere boundary mismatch");
        return "independent spherical harmonic mode and boundary check passed";
    }

    if (operation == "pde.burgers") {
        const double c = pd(params, "c"), k = pd(params, "k");
        const NodePtr f = compile_expr(ps(params, "f"));
        const double x = pd(params, "x"), t = pd(params, "t");
        const double want = implicit_transport_root(f, c, 0.0, x, t);
        const double shock = 1.0 / (c * k);
        check_num_field(got, "value", want, what, 2e-5);
        check_num_field(got, "shock_time", shock, what, 1e-8);
        const double residual = want - eval_at_x(f, x - c * want * t);
        if (std::fabs(residual) > 1e-7)
            throw ValidationError(what + ": Burgers implicit residual too large");
        return "independent Burgers implicit root and shock-time check passed";
    }

    if (operation == "pde.heat_numeric" || operation == "pde.mol") {
        const double alpha = pd(params, "alpha"), L = pd(params, "L");
        const double T = pd(params, "T"), amp = pd(params, "amp");
        const double x = pd(params, "x");
        const double want = amp * std::sin(kPi * x / L) *
                            std::exp(-alpha * alpha * (kPi / L) * (kPi / L) * T);
        check_num_field(got, "value", want, what, 1e-6);
        return "independent heat-series midpoint value check passed";
    }

    if (operation == "pde.wave_numeric") {
        const double c = pd(params, "c"), L = pd(params, "L");
        const double T = pd(params, "T"), amp = pd(params, "amp");
        const double x = pd(params, "x");
        const double want = amp * std::sin(kPi * x / L) *
                            std::cos(c * kPi * T / L);
        check_num_field(got, "value", want, what, 1e-6);
        return "independent wave-series midpoint value check passed";
    }

    if (operation == "pde.poisson_bvp") {
        const double amp = pd(params, "amp");
        const double a = pd(params, "a"), b = pd(params, "b");
        const double x = pd(params, "x"), y = pd(params, "y");
        const double want = amp * std::sin(kPi * x / a) * std::sin(kPi * y / b);
        check_num_field(got, "value", want, what, 1e-6);
        return "independent Poisson modal value check passed";
    }

    if (operation == "pde.laplace_transform") {
        const std::string mode = params.value("case", std::string("transform"));
        if (mode == "derivative") {
            const int m = pi(params, "mode");
            const double a = pd(params, "a");
            const double y0 = pd(params, "y0"), v0 = pd(params, "v0");
            const double s = pd(params, "s");
            const double want = transform_derivative_value(m, a, y0, v0, s);
            check_num_field(got, "value", want, what);
            return "independent Laplace derivative identity check passed";
        }
        if (mode == "step_shift") {
            const int m = pi(params, "mode");
            const double a = pd(params, "a"), shift = pd(params, "shift");
            const double s = pd(params, "s");
            const double want = std::exp(-shift * s) * step_F(m, a, s);
            check_num_field(got, "value", want, what);
            return "independent Laplace time-shift check passed";
        }
        if (mode == "impulse_response") {
            const double omega = pd(params, "omega");
            const double gain = pd(params, "gain"), shift = pd(params, "shift");
            const double y0 = pd(params, "y0"), v0 = pd(params, "v0");
            const double t = pd(params, "t");
            double want = y0 * std::cos(omega * t) + (v0 / omega) * std::sin(omega * t);
            if (t > shift)
                want += gain * std::sin(omega * (t - shift)) / omega;
            check_num_field(got, "value", want, what);
            return "independent Dirac impulse piecewise response check passed";
        }
        const int m = pi(params, "mode");
        const double a = pd(params, "a"), s = pd(params, "s");
        const double want = laplace_F(m, a, s);
        check_num_field(got, "value", want, what);
        return "independent Laplace transform table check passed";
    }

    if (operation == "pde.inverse_laplace") {
        const int m = pi(params, "mode");
        const double a = pd(params, "a"), t = pd(params, "t");
        const double want = inverse_laplace_value(m, a, t);
        check_num_field(got, "value", want, what);
        return "independent inverse-Laplace table check passed";
    }

    if (operation == "pde.convolution") {
        const std::string mode = params.value("case", std::string("continuous"));
        if (mode == "discrete") {
            const double a = pd(params, "a"), b = pd(params, "b");
            const int n = pi(params, "n");
            const double z = pd(params, "z");
            const double h = discrete_convolution_value(a, b, n);
            const double transform = (z * z) / ((z - a) * (z - b));
            check_num_field(got, "value", h, what, 1e-8);
            check_num_field(got, "transform_value", transform, what, 1e-8);
            const double za = z / (z - a), zb = z / (z - b);
            if (!close_num(transform, za * zb, 1e-9))
                throw ValidationError(what + ": discrete convolution transform product mismatch");
            return "independent discrete convolution sum and Z-product check passed";
        }
        const int p = pi(params, "p"), q = pi(params, "q");
        const double t = pd(params, "t");
        const double want = continuous_convolution_value(p, q, t);
        check_num_field(got, "value", want, what);
        const double quad = simpson([&](double tau) {
            return std::pow(tau, p) * std::pow(t - tau, q);
        }, 0.0, t, 1000);
        if (!close_num(quad, want, 2e-5))
            throw ValidationError(what + ": convolution beta integral quadrature mismatch");
        return "independent beta-integral and convolution quadrature check passed";
    }

    if (operation == "pde.fourier_transform") {
        const double a = pd(params, "a"), w = pd(params, "w");
        const double want = fourier_gaussian_value(a, w);
        check_num_field(got, "value", want, what);
        const double cutoff = 9.0 / std::sqrt(a);
        const double quad = simpson([&](double x) {
            return std::exp(-a * x * x) * std::cos(w * x);
        }, -cutoff, cutoff, 2048);
        if (!close_num(quad, want, 2e-4))
            throw ValidationError(what + ": Fourier transform quadrature mismatch");
        return "independent Gaussian Fourier-transform quadrature check passed";
    }

    if (operation == "pde.helmholtz") {
        const double a = pd(params, "a"), b = pd(params, "b"), k = pd(params, "k");
        const int m = pi(params, "m"), n = pi(params, "n");
        const double amp = pd(params, "amp");
        const double x = pd(params, "x"), y = pd(params, "y");
        const double want = helmholtz_solution(a, b, k, m, n, amp, x, y);
        check_num_field(got, "value", want, what);
        auto u = [&](double xx, double yy) {
            return helmholtz_solution(a, b, k, m, n, amp, xx, yy);
        };
        const double h = 1e-4;
        const double uxx = (u(x + h, y) - 2.0 * u(x, y) + u(x - h, y)) / (h * h);
        const double uyy = (u(x, y + h) - 2.0 * u(x, y) + u(x, y - h)) / (h * h);
        const double la = m * kPi / a, lb = n * kPi / b;
        const double forcing = amp * std::sin(la * x) * std::sin(lb * y);
        const double residual = uxx + uyy + k * k * u(x, y);
        if (!close_num(residual, forcing, 2e-3))
            throw ValidationError(what + ": Helmholtz PDE residual mismatch");
        if (std::fabs(u(0.0, y)) > 1e-9 || std::fabs(u(a, y)) > 1e-9 ||
            std::fabs(u(x, 0.0)) > 1e-9 || std::fabs(u(x, b)) > 1e-9)
            throw ValidationError(what + ": Helmholtz boundary failure");
        return "independent Helmholtz forcing/residual and boundary check passed";
    }

    if (operation == "pde.fourier_series") {
        const NodePtr f = compile_expr(ps(params, "f"));
        const double L = pd(params, "L");
        const int n = pi(params, "n");
        const double x = pd(params, "x");
        const FourierSeriesData coeff = compute_fourier_series(f, L, n, 1000);
        const double constant = coeff.a0 / 2.0;
        const double value = fourier_series_value(coeff, L, n, x);
        check_num_field(got, "constant_term", constant, what, 2e-5);
        check_vec_field(got, "cos_coefficients", coeff.an, what, 2e-5);
        check_vec_field(got, "sin_coefficients", coeff.bn, what, 2e-5);
        check_num_field(got, "value", value, what, 2e-5);
        return "independent Fourier coefficient quadrature and partial-series check passed";
    }

    if (operation == "pde.parseval") {
        const std::string family = ps(params, "family");
        const NodePtr f = compile_expr(ps(params, "f"));
        const double a = pd(params, "a"), b = pd(params, "b");
        const double x0 = pd(params, "x0");
        const int N = pi(params, "N");
        const OrthSeriesData data = compute_orth_series(family, f, a, b, x0, N, 1000);
        check_vec_field(got, "coefficients", data.coefficients, what, 5e-5);
        check_vec_field(got, "norms", data.norms, what, 1e-7);
        check_num_field(got, "value", data.value, what, 5e-5);
        check_num_field(got, "energy", data.energy, what, 5e-5);
        const int first = family == "sine" ? 1 : 0;
        const std::vector<double> got_c = expect_vec(got, "coefficients", what);
        auto series_at = [&](double x) {
            double s = 0.0;
            for (int n = first; n <= N; ++n) {
                const size_t idx = static_cast<size_t>(n - first);
                s += got_c[idx] * orth_phi(family, a, b, n, x);
            }
            return s;
        };
        double parseval_sum = 0.0;
        for (size_t i = 0; i < got_c.size(); ++i)
            parseval_sum += got_c[i] * got_c[i] * data.norms[i];
        const double tail = simpson([&](double x) {
            const double diff = eval_at_x(f, x) - series_at(x);
            return diff * diff;
        }, a, b, 1000);
        const double defect = std::fabs(parseval_sum - (data.energy - tail)) /
                              (1.0 + std::fabs(data.energy));
        if (defect > 2e-3)
            throw ValidationError(what + ": Parseval identity defect too large");
        return "independent orthogonal-series quadrature and Parseval identity check passed";
    }

    if (operation == "pde.z_transform") {
        const double base = pd(params, "base"), scale = pd(params, "scale");
        const double z = pd(params, "z");
        if (std::fabs(z - base) < 1e-9)
            throw ValidationError(what + ": Z-transform query point on pole");
        const double want = scale * z / (z - base);
        check_num_field(got, "value", want, what);
        check_num_field(got, "radius", base, what, 1e-8);
        double partial = 0.0;
        for (int n = 0; n < 250; ++n)
            partial += scale * std::pow(base / z, n);
        if (!close_num(partial, want, 1e-5))
            throw ValidationError(what + ": geometric Z-transform partial-sum mismatch");
        return "independent geometric Z-transform and convergence-radius check passed";
    }

    throw ValidationError("PDE validator does not recognize operation " + operation);
}

inline void emit_pde_case(const std::string& capability,
                          const std::string& operation,
                          const json& params,
                          const json& expected,
                          const std::string& input_text,
                          const std::string& validation_method,
                          double abs_tol = 1e-5,
                          double rel_tol = 1e-5) {
    const std::string expected_json = expected.dump();
    auto fn = [operation, params, expected_json, validation_method]() -> Outcome {
        const std::string check = validate_pde_oracle(operation, params, expected_json);
        return {expected_json, validation_method + "; " + check};
    };
    auto contract_fn = [capability, operation, params, expected_json, abs_tol,
                        rel_tol]() -> harness::ProblemContract {
        auto req = harness::topic_problem(operation, params);
        return harness::make_problem_contract(capability, req, expected_json,
                                              "fields", abs_tol, rel_tol);
    };
    harness::TestCase tc;
    tc.domain = "pde";
    tc.input = input_text;
    tc.expected = expected_json;
    tc.validation_method = validation_method;
    tc.fn = std::move(fn);
    tc.contract_fn = std::move(contract_fn);
    harness::emit_materialized(std::move(tc));
}

} // namespace pde
