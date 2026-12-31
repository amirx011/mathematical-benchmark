// SPDX-License-Identifier: GPL-3.0-or-later
// pde_suite suite case builders, part 2.
#include "pde_suite_helpers.hpp"

namespace pde_gen {


// 16) pde_wave_numeric (20)
CaseData build_wave_numeric(int i) {
    const int c_idx = i % 4;
    const int l_idx = (i / 4) % 3;
    const int t_idx = (i / 12) % 4;
    const double c = 0.5 + 0.2 * c_idx;
    const double L = 1.0 + 0.25 * l_idx;
    const double T = 0.08 + 0.03 * ((t_idx + c_idx) % 4);
    const double amp = 0.5 + 0.2 * (i % 5);
    const int nx = 16 + 4 * (i % 4);
    const std::string f = sin_pi_mode(amp, 1, L);
    const double x = L / 2.0;
    const double val = amp * std::cos(c * kPi * T / L);
    json params = {{"c", c}, {"L", L}, {"T", T}, {"amp", amp}, {"nx", nx},
                   {"x", x}, {"t", T}, {"f", f}, {"g", "0"}};
    json expected = {{"value", pde::jnum(val, "wave_numeric.value")}};
    return CaseData{kCapWaveNumeric, "pde.wave_numeric", params, expected,
                    "leapfrog wave c=" + num(c) + " L=" + num(L) + " T=" + num(T) +
                        " amp=" + num(amp) + " nx=" + std::to_string(nx),
                    "independent wave-series midpoint value oracle", 4e-2, 4e-2};
}


// 17) pde_mol (20)
CaseData build_mol(int i) {
    const int a_idx = i % 4;
    const int l_idx = (i / 4) % 3;
    const int t_idx = (i / 12) % 4;
    const double alpha = 0.7 + 0.15 * a_idx;
    const double L = 1.1 + 0.2 * l_idx;
    const double T = 0.05 + 0.015 * ((t_idx + a_idx) % 4);
    const double amp = 0.5 + 0.1 * (i % 5);
    const int nx = 14 + 4 * (i % 4);
    const std::string f = sin_pi_mode(amp, 1, L);
    const double x = L / 2.0;
    const double k = kPi / L;
    const double val = amp * std::exp(-alpha * alpha * k * k * T);
    json params = {{"alpha", alpha}, {"L", L}, {"T", T}, {"amp", amp},
                   {"nx", nx}, {"x", x}, {"t", T}, {"f", f}};
    json expected = {{"value", pde::jnum(val, "mol.value")}};
    return CaseData{kCapMethodOfLines, "pde.mol", params, expected,
                    "method of lines heat alpha=" + num(alpha) + " L=" + num(L) +
                        " T=" + num(T) + " amp=" + num(amp) + " nx=" +
                        std::to_string(nx),
                    "independent method-of-lines midpoint oracle", 4e-2, 4e-2};
}


// 18) pde_poisson_numeric (20)
CaseData build_poisson_numeric(int i) {
    const double amp = 0.5 + 0.2 * (i % 5);
    const int nx = 8 + 2 * (i % 4);
    const int ny = 8 + 2 * ((i / 4) % 3);
    const double a = kPi, b = kPi;
    const std::string f = num(-2.0 * amp) + "*sin(x)*sin(y)";
    const double x = kPi / 2.0, y = kPi / 2.0;
    json params = {{"a", a}, {"b", b}, {"amp", amp}, {"nx", nx}, {"ny", ny},
                   {"x", x}, {"y", y}, {"f", f}};
    json expected = {{"value", pde::jnum(amp, "poisson_numeric.value")}};
    const std::string solver = (i % 2 == 0) ? "cg" : "sor";
    return CaseData{kCapPoissonNumeric, "pde.poisson_bvp", params, expected,
                    "Poisson FD amp=" + num(amp) + " nx=" + std::to_string(nx) +
                        " ny=" + std::to_string(ny) + " solver=" + solver,
                    "independent Poisson modal midpoint oracle", 4e-2, 4e-2};
}


// 19) laplace_transform (50)
CaseData build_laplace_transform(int i) {
    const int mode = i % 6;
    const double a = 0.4 + 0.13 * (i / 6);
    std::string f;
    switch (mode) {
        case 0: f = "exp(-" + num(a) + "*t)"; break;
        case 1: f = "t*exp(-" + num(a) + "*t)"; break;
        case 2: f = "sin(" + num(a) + "*t)"; break;
        case 3: f = "cos(" + num(a) + "*t)"; break;
        case 4: f = num(a) + "*t"; break;
        default: f = num(a) + "*t^2"; break;
    }
    const double s = 0.7 + 0.43 * (i % 5) + 0.1 * a;
    const double val = pde::laplace_F(mode, a, s);
    json params = {{"case", "transform"}, {"mode", mode}, {"a", a},
                   {"s", s}, {"f", f}};
    json expected = {{"value", pde::jnum(val, "laplace_transform.value")}};
    return CaseData{kCapLaplaceTransform, "pde.laplace_transform", params, expected,
                    "Laplace of " + f + " at s=" + num(s),
                    "independent closed-form Laplace transform oracle"};
}


// 20) inverse_laplace (50)
CaseData build_inverse_laplace(int i) {
    const int mode = i % 5;
    const double a = 0.5 + 0.25 * (i / 5);
    std::string F;
    switch (mode) {
        case 0: F = "1/(s + " + num(a) + ")"; break;
        case 1: F = "1/(s + " + num(a) + ")^2"; break;
        case 2: F = "1/(s^2 + " + num(a * a) + ")"; break;
        case 3: F = "s/(s^2 + " + num(a * a) + ")"; break;
        default: F = "1/((s + " + num(a) + ")^2 + 1)"; break;
    }
    const double t = 0.23 + 0.17 * (i % 5);
    const double val = pde::inverse_laplace_value(mode, a, t);
    json params = {{"mode", mode}, {"a", a}, {"t", t}, {"F", F}};
    json expected = {{"value", pde::jnum(val, "inverse_laplace.value")}};
    return CaseData{kCapInverseLaplace, "pde.inverse_laplace", params, expected,
                    "inverse Laplace of " + F + " at t=" + num(t),
                    "independent inverse Laplace closed-form oracle"};
}


// 21) transform_derivatives (50)
CaseData build_transform_derivatives(int i) {
    const int mode = i % 4;
    const int q = i / 4;
    const int y_idx = q % 5;
    const int c_idx = q / 5;
    const double a = 0.5 + 0.3 * c_idx;
    const double y0 = 0.5 + 0.25 * y_idx;
    const double v0 = -0.6 + 0.3 * ((mode + 2 * c_idx + y_idx) % 5);
    std::string f;
    switch (mode) {
        case 0: f = "exp(-" + num(a) + "*t)"; break;
        case 1: f = "t*exp(-" + num(a) + "*t)"; break;
        case 2: f = "sin(" + num(a) + "*t)"; break;
        default: f = "cos(" + num(a) + "*t)"; break;
    }
    const double s = 0.8 + 0.39 * (i % 5);
    const double val = pde::transform_derivative_value(mode, a, y0, v0, s);
    json params = {{"case", "derivative"}, {"mode", mode}, {"a", a},
                   {"y0", y0}, {"v0", v0}, {"s", s}, {"f", f}};
    json expected = {{"value", pde::jnum(val, "transform_derivatives.value")}};
    return CaseData{kCapTransformDerivatives, "pde.laplace_transform", params,
                    expected,
                    "L{y''} for f=" + f + " y0=" + num(y0) + " v0=" + num(v0) +
                        " at s=" + num(s),
                    "independent Laplace derivative-theorem oracle"};
}


// 22) convolution (50)
CaseData build_convolution(int i) {
    const int p = i % 4;
    const int q = (i / 4) % 4;
    const double t = 0.4 + 0.3 * ((i / 16) % 4);
    const std::string f = p == 0 ? "1" : ("t^" + std::to_string(p));
    const std::string g = q == 0 ? "1" : ("t^" + std::to_string(q));
    const double val = pde::continuous_convolution_value(p, q, t);
    json params = {{"case", "continuous"}, {"p", p}, {"q", q}, {"t", t}};
    json expected = {{"value", pde::jnum(val, "convolution.value")}};
    return CaseData{kCapConvolution, "pde.convolution", params, expected,
                    "convolution " + f + " * " + g + " at t=" + num(t),
                    "independent convolution beta-integral oracle"};
}


// 23) fourier_transform (50)
CaseData build_fourier_transform(int i) {
    const double a = 0.4 + 0.13 * (i % 10);
    const double w = -1.5 + 0.6 * (i / 10);
    const std::string f = "exp(-" + num(a) + "*x^2)";
    const double val = pde::fourier_gaussian_value(a, w);
    json params = {{"a", a}, {"w", w}, {"f", f}};
    json expected = {{"value", pde::jnum(val, "fourier_transform.value")}};
    return CaseData{kCapFourierTransform, "pde.fourier_transform", params, expected,
                    "Fourier transform of " + f + " at w=" + num(w),
                    "independent Gaussian Fourier-transform oracle"};
}


// 24) pde_helmholtz (80)
CaseData build_helmholtz(int i) {
    const int m = 1 + (i % 3);
    const int n = 1 + ((i / 3) % 3);
    const double a = 1.5 + 0.5 * ((i / 9) % 4);
    const double b = 1.2 + 0.4 * ((i / 36) % 4);
    const double k = 0.2 + 0.03 * (i % 5);
    const double amp = 0.5 + 0.25 * (i % 4);
    const std::string f = num(amp) + "*sin(" + std::to_string(m) + "*pi*x/" +
                          num(a) + ")*sin(" + std::to_string(n) + "*pi*y/" +
                          num(b) + ")";
    const double x = 0.42 * a, y = 0.38 * b;
    const double val = pde::helmholtz_solution(a, b, k, m, n, amp, x, y);
    json params = {{"a", a}, {"b", b}, {"k", k}, {"m", m}, {"n", n},
                   {"amp", amp}, {"x", x}, {"y", y}, {"f", f}};
    json expected = {{"value", pde::jnum(val, "helmholtz.value")}};
    return CaseData{kCapHelmholtz, "pde.helmholtz", params, expected,
                    "Helmholtz a=" + num(a) + " b=" + num(b) + " k=" + num(k) +
                        " f=" + f,
                    "independent Helmholtz rectangle-mode oracle"};
}


// 25) pde_dalembert (80: 40 unbounded + 40 bounded)
CaseData build_dalembert(int local) {
    if (local < 40) {
        const int j = local;
        const int f_mode = j % 2;
        const int g_mode = (j / 2) % 3;
        const int rem = j / 6;
        const double L = 1.0 + 0.5 * (rem % 4);
        const double c = 1.0 + 0.5 * ((rem + 1) % 3);
        const double kf = 0.5 + 0.5 * (rem % 3);
        const double kg = 0.75 + 0.25 * (rem % 3);
        const double ampf = 0.5 + 0.1 * (rem % 4);
        const double ampg = 0.25 + 0.15 * (rem % 4);
        const double x0 = L * (0.31 + 0.05 * (rem % 3));
        const double t = L / (2.0 * c);
        const std::string f = num(ampf) + (f_mode == 0 ? "*sin(" : "*cos(") +
                              num(kf) + "*x)";
        const std::string g = g_mode == 0 ? "0"
            : num(ampg) + (g_mode == 1 ? "*sin(" : "*cos(") + num(kg) + "*x)";
        const pde::NodePtr fn = pde::compile_expr(f);
        const pde::NodePtr gn = pde::compile_expr(g);
        const double val = pde::dalembert_unbounded_value(fn, gn, c, x0, t, 512);
        json params = {{"case", "dalembert"}, {"domain", "unbounded"},
                       {"L", L}, {"c", c}, {"x", x0}, {"t", t},
                       {"f", f}, {"g", g}, {"f_mode", f_mode},
                       {"g_mode", g_mode}, {"kf", kf}, {"kg", kg},
                       {"ampf", ampf}, {"ampg", ampg}};
        json expected = {{"value", pde::jnum(val, "dalembert.value")}};
        return CaseData{kCapDalembert, "pde.wave_ivp", params, expected,
                        "d'Alembert unbounded L=" + num(L) + " c=" + num(c) +
                            " x0=" + num(x0) + " f=" + f + " g=" + g,
                        "independent unbounded-line d'Alembert oracle"};
    }
    const int j = local - 40;
    const int mf = 1 + (j % 3);
    const int mg = (j / 3) % 3;
    const int rem = j / 9;
    const double L = 1.0 + 0.5 * (rem % 3);
    const double c = 1.0 + 0.5 * static_cast<double>(rem / 2);
    const double ampf = 0.5 + 0.1 * (rem % 4);
    const double ampg = 0.3 + 0.1 * (rem % 3);
    const double x0 = L * (0.27 + 0.07 * (rem % 4));
    const double t = L / (2.0 * c);
    const std::string f = num(ampf) + "*sin(" + std::to_string(mf) +
                          "*pi*x/" + num(L) + ")";
    const std::string g = mg == 0 ? "0"
        : num(ampg) + "*sin(" + std::to_string(mg) + "*pi*x/" + num(L) + ")";
    const double val = pde::dalembert_finite_value(L, c, x0, t, mf, mg, ampf, ampg);
    json params = {{"case", "dalembert"}, {"domain", "bounded"},
                   {"L", L}, {"c", c}, {"x", x0}, {"t", t},
                   {"f", f}, {"g", g}, {"mf", mf}, {"mg", mg},
                   {"ampf", ampf}, {"ampg", ampg}};
    json expected = {{"value", pde::jnum(val, "dalembert.value")}};
    return CaseData{kCapDalembert, "pde.wave_ivp", params, expected,
                    "d'Alembert finite L=" + num(L) + " c=" + num(c) +
                        " x0=" + num(x0) + " f=" + f + " g=" + g,
                    "independent finite-interval d'Alembert oracle"};
}


// 26) fourier_series (100)
CaseData build_fourier_series(int i) {
    const char* fsProfiles[] = {"x", "x^2", "x^3", "sin(x)", "exp(x)"};
    const double fsL[] = {1.0, 1.5, 2.0, 2.5, 3.0};
    const int f_idx = i % 5;
    const int l_idx = (i / 5) % 5;
    const int n_idx = i / 25;
    const std::string f = fsProfiles[f_idx];
    const double L = fsL[l_idx];
    const int n = 3 + n_idx;
    const double x = L * (-0.37 + 0.29 * (i % 5));
    const pde::NodePtr fn = pde::compile_expr(f);
    const pde::FourierSeriesData coeff = pde::compute_fourier_series(fn, L, n, 512);
    const double value = pde::fourier_series_value(coeff, L, n, x);
    json params = {{"f", f}, {"L", L}, {"n", n}, {"x", x}};
    json expected = {
        {"constant_term", pde::jnum(coeff.a0 / 2.0, "fourier_series.constant_term")},
        {"cos_coefficients", pde::jvec(coeff.an, "fourier_series.cos_coefficients")},
        {"sin_coefficients", pde::jvec(coeff.bn, "fourier_series.sin_coefficients")},
        {"value", pde::jnum(value, "fourier_series.value")}
    };
    return CaseData{kCapFourierSeries, "pde.fourier_series", params, expected,
                    "Fourier series f=" + f + " on [-" + num(L) + "," + num(L) +
                        "] n=" + std::to_string(n) + " at x=" + num(x),
                    "independent Fourier quadrature and partial-series oracle"};
}


// 27) pde_parseval (80)
CaseData build_parseval(int i) {
    const char* orthoFams[] = {"sine", "cosine", "legendre"};
    const char* orthoFs[] = {"x^2", "x", "x^3", "sin(x)", "cos(x)"};
    const int fam_idx = i % 3;
    int rest = i / 3;
    const int f_idx = rest % 5;
    rest /= 5;
    const int N = 4 + (rest % 5);
    const std::string family = orthoFams[fam_idx];
    const std::string f = orthoFs[f_idx];
    double a = 0.0, b = 1.5;
    if (family == "legendre") {
        a = -1.0;
        b = 1.0 + 0.25 * (i % 4);
    } else {
        a = 0.1 * (i % 3);
        b = a + 1.0 + 0.3 * (i % 4);
    }
    const double x0 = a + (b - a) * (0.23 + 0.11 * (i % 5));
    const pde::NodePtr fn = pde::compile_expr(f);
    const pde::OrthSeriesData data =
        pde::compute_orth_series(family, fn, a, b, x0, N, 512);
    json params = {{"family", family}, {"f", f}, {"a", a}, {"b", b},
                   {"x0", x0}, {"N", N}};
    json expected = {
        {"coefficients", pde::jvec(data.coefficients, "parseval.coefficients")},
        {"norms", pde::jvec(data.norms, "parseval.norms")},
        {"value", pde::jnum(data.value, "parseval.value")},
        {"energy", pde::jnum(data.energy, "parseval.energy")}
    };
    return CaseData{kCapParseval, "pde.parseval", params, expected,
                    "Parseval " + family + " f=" + f + " a=" + num(a) +
                        " b=" + num(b) + " x0=" + num(x0) + " N=" +
                        std::to_string(N),
                    "independent orthogonal-series quadrature and Parseval oracle"};
}


// 28) laplace_step_dirac (60: 30 step shifts + 30 impulse responses)
CaseData build_step_and_impulse(int local) {
    if (local < 30) {
        const int j = local;
        const int mode = j % 6;
        const int q = j / 6;
        double a = 0.4 + 0.3 * q;
        const double shift = 0.5 + 0.35 * q;
        std::string f;
        switch (mode) {
            case 0: f = "t"; a = 0.0; break;
            case 1: f = "1"; a = 0.0; break;
            case 2: f = "t^2"; a = 0.0; break;
            case 3: f = "exp(-" + num(a) + "*t)"; break;
            case 4: f = "sin(" + num(a) + "*t)"; break;
            default: f = "cos(" + num(a) + "*t)"; break;
        }
        const double s = 0.7 + 0.43 * (j % 4);
        const double val = std::exp(-shift * s) * pde::step_F(mode, a, s);
        json params = {{"case", "step_shift"}, {"mode", mode}, {"a", a},
                       {"shift", shift}, {"s", s}, {"f", f}};
        json expected = {{"value", pde::jnum(val, "step_functions.value")}};
        return CaseData{kCapStepAndImpulse, "pde.laplace_transform", params, expected,
                        "step_functions f=" + f + " shift=" + num(shift) +
                            " at s=" + num(s),
                        "independent Laplace time-shift oracle"};
    }
    const int j = local - 30;
    const int omega = 1 + (j % 5);
    const int rest = j / 5;
    const double gain = 0.5 + 0.5 * (rest % 3);
    const double shift = 0.75 + 1.0 * (rest / 3);
    const double y0 = 0.2 * (j % 3);
    const double v0 = -0.3 + 0.2 * (j % 4);
    const double t = (j % 2 == 0) ? 0.43 * shift : shift + 0.31;
    double val = y0 * std::cos(omega * t) + (v0 / omega) * std::sin(omega * t);
    if (t > shift) val += gain * std::sin(omega * (t - shift)) / omega;
    json params = {{"case", "impulse_response"}, {"omega", static_cast<double>(omega)},
                   {"gain", gain}, {"shift", shift}, {"y0", y0},
                   {"v0", v0}, {"t", t}};
    json expected = {{"value", pde::jnum(val, "impulse.value")}};
    return CaseData{kCapStepAndImpulse, "pde.laplace_transform", params, expected,
                    "impulse omega=" + std::to_string(omega) + " gain=" + num(gain) +
                        " shift=" + num(shift) + " y0=" + num(y0) + " v0=" +
                        num(v0) + " t=" + num(t),
                    "independent Dirac impulse response oracle"};
}


// 29) z_transform (40)
CaseData build_z_transform(int i) {
    const double zBases[] = {2.0, 3.0, 4.0, 5.0};
    const double zCoefs[] = {1.0, 2.0, 3.0, 0.5, 1.5, 2.5, 4.0, 5.0, 0.25, 3.5};
    const double base = zBases[i / 10];
    const double scale = zCoefs[i % 10];
    const double z = base + 1.5 + 0.1 * (i % 3);
    const std::string seq = scale == 1.0
        ? num(base) + "^n"
        : num(scale) + "*" + num(base) + "^n";
    const double val = scale * z / (z - base);
    json params = {{"base", base}, {"scale", scale}, {"z", z}, {"sequence", seq}};
    json expected = {{"value", pde::jnum(val, "z_transform.value")},
                     {"radius", pde::jnum(base, "z_transform.radius")}};
    return CaseData{kCapZTransform, "pde.z_transform", params, expected,
                    "Z-transform of sequence " + seq + " at z=" + num(z),
                    "independent geometric Z-transform oracle"};
}


// 30) discrete_convolution (20)
CaseData build_discrete_convolution(int local) {
    const double convBases[] = {2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
    double a = 0.0, b = 0.0;
    int idx = 0;
    for (int ia = 0; ia < 7 && a == 0.0; ++ia) {
        for (int ib = ia + 1; ib < 7; ++ib, ++idx) {
            if (idx == local) {
                a = convBases[ia];
                b = convBases[ib];
                break;
            }
        }
    }
    if (a == 0.0) throw harness::ValidationError("discrete convolution pair exhausted");
    const int n = 2 + (local % 5);
    const double z = std::max(a, b) + 2.0 + 0.1 * (local % 3);
    const double h = pde::discrete_convolution_value(a, b, n);
    const double transform = z * z / ((z - a) * (z - b));
    const std::string f = num(a) + "^n";
    const std::string g = num(b) + "^n";
    json params = {{"case", "discrete"}, {"a", a}, {"b", b}, {"n", n},
                   {"z", z}, {"f", f}, {"g", g}};
    json expected = {{"value", pde::jnum(h, "discrete_convolution.value")},
                     {"transform_value",
                      pde::jnum(transform, "discrete_convolution.transform_value")}};
    return CaseData{kCapDiscreteConvolution, "pde.convolution", params, expected,
                    "discrete convolution " + f + " * " + g + " at n=" +
                        std::to_string(n) + " z=" + num(z),
                    "independent discrete convolution sum and Z-product oracle"};
}

} // namespace pde_gen
