// SPDX-License-Identifier: GPL-3.0-or-later
// pde_suite suite case builders, part 1.
#include "pde_suite_helpers.hpp"

namespace pde_gen {


// 1) pde_classify constants (40)
CaseData build_classify(int i) {
    const int av = (i % 5) - 2;
    const int bv = ((i / 5) % 4) - 1;
    const int cv = ((i / 20) % 2);
    double A = av, B = bv, C = cv;
    if (std::fabs(A) < 1e-12 && std::fabs(B) < 1e-12 && std::fabs(C) < 1e-12) A = 1.0;
    auto [type, disc] = pde::classify_pde(A, B, C);
    json params = {{"case", "constant"}, {"A", A}, {"B", B}, {"C", C}};
    json expected = {{"classification", type},
                     {"discriminant", pde::jnum(disc, "classify.discriminant")}};
    return CaseData{kCapClassify, "pde.classify", params, expected,
                    "classify A=" + num(A) + ", B=" + num(B) + ", C=" + num(C),
                    "independent discriminant classification oracle"};
}


// 2) pde_classify_var constants (40)
CaseData build_classify_var(int i) {
    const int av = (i % 5) - 2;
    const int bv = ((i / 5) % 4) - 1;
    const int cv = ((i / 20) % 2);
    double A = av, B = bv, C = cv;
    if (std::fabs(A) < 1e-12 && std::fabs(B) < 1e-12 && std::fabs(C) < 1e-12) A = 1.0;
    auto [type, disc] = pde::classify_pde(A, B, C);
    const std::string label = type + " everywhere";
    json params = {{"case", "variable"}, {"A", A}, {"B", B}, {"C", C}};
    json expected = {{"classification", label},
                     {"discriminant", pde::jnum(disc, "classify_var.discriminant")}};
    return CaseData{kCapClassifyVariable, "pde.classify", params, expected,
                    "variable-coefficient classification A=" + num(A) + ", B=" +
                        num(B) + ", C=" + num(C),
                    "independent variable-classification discriminant oracle"};
}


// 3) pde_first_order (70)
CaseData build_first_order(int i) {
    const double a = 1.0 + (i % 5);
    const double b = 1.0 + ((i / 5) % 4);
    const double c = 1.0 * ((i / 20) % 4) - 1.0;
    const std::string f = kProfiles[((i % 5) + ((i / 20) % 4)) % 5];
    const double x = 0.31 + 0.07 * (i % 5);
    const double y = 0.22 + 0.05 * ((i / 5) % 4);
    const pde::NodePtr fn = pde::compile_expr(f);
    const double val = pde::first_order_solution(a, b, c, fn, x, y);
    json params = {{"a", a}, {"b", b}, {"c", c}, {"f", f}, {"x", x}, {"y", y}};
    json expected = {{"value", pde::jnum(val, "first_order.value")}};
    return CaseData{kCapFirstOrder, "pde.transport", params, expected,
                    "first-order a=" + num(a) + ", b=" + num(b) + ", c=" + num(c) +
                        ", f=" + f,
                    "independent first-order characteristic solution oracle"};
}


// 4) pde_characteristics (70)
CaseData build_characteristics(int i) {
    const double a = 1.0 + (i % 5);
    const double b = 1.0 + ((i / 5) % 4);
    const double pp = static_cast<double>((i / 20) % 4);
    const double q = pp - 1.0;
    const std::string f = kProfiles[((i % 5) + ((i / 20) % 4)) % 5];
    const double x = 0.23 + 0.09 * (i % 5);
    const double y = 0.17 + 0.07 * ((i / 5) % 4);
    const pde::NodePtr fn = pde::compile_expr(f);
    const double val = pde::characteristics_solution(a, b, pp, q, fn, x, y);
    json params = {{"case", "characteristics"}, {"a", a}, {"b", b}, {"p", pp},
                   {"q", q}, {"f", f}, {"x", x}, {"y", y}};
    json expected = {{"value", pde::jnum(val, "characteristics.value")}};
    return CaseData{kCapCharacteristics, "pde.characteristics", params, expected,
                    "characteristics a=" + num(a) + ", b=" + num(b) + ", p=" +
                        num(pp) + ", q=" + num(q) + ", f=" + f,
                    "independent characteristics solution oracle"};
}


// 5) pde_separation (50)
CaseData build_separation(int i) {
    const double sepA[] = {-2.0, -1.0, 1.0, 2.0};
    const double A = sepA[i % 4];
    const double C = 1.0 + ((i / 4) % 2);
    const double L = 1.0 + 0.5 * ((i / 8) % 4);
    const int n = 1 + ((i / 32) % 3);
    const double x = L * (0.23 + 0.11 * (i % 3));
    const double y = 0.2 + 0.1 * ((i / 4) % 3);
    const double val = pde::separation_solution(A, C, L, n, x, y);
    json params = {{"case", "separation"}, {"A", A}, {"C", C}, {"L", L},
                   {"mode", n}, {"x", x}, {"y", y}};
    json expected = {{"value", pde::jnum(val, "separation.value")}};
    return CaseData{kCapSeparation, "pde.solve", params, expected,
                    "separate A=" + num(A) + " u_xx + C=" + num(C) + " u_yy = 0 on L=" +
                        num(L) + " mode=" + std::to_string(n),
                    "independent separation-mode PDE residual oracle"};
}


// 6) heat_series (80)
CaseData build_heat_series(int i) {
    const int m = 1 + (i % 4);
    const double amp = 0.5 + 0.5 * ((i / 4) % 4);
    const double alpha = 0.5 + 0.25 * ((i / 16) % 4);
    const double L = 1.0 + 0.5 * ((i / 64) % 4);
    const std::string f = sin_pi_mode(amp, m, L);
    const double x = L * (0.21 + 0.17 * (i % 4));
    const double t = 0.07 + 0.03 * ((i / 4) % 5);
    const double val = pde::heat_series_solution(amp, alpha, L, m, x, t);
    const double rate = pde::heat_series_decay(alpha, L, m);
    json params = {{"m", m}, {"amp", amp}, {"alpha", alpha}, {"L", L},
                   {"f", f}, {"x", x}, {"t", t}};
    json expected = {{"value", pde::jnum(val, "heat_series.value")},
                     {"decay_rate", pde::jnum(rate, "heat_series.decay_rate")}};
    return CaseData{kCapHeatSeries, "pde.heat_ivp", params, expected,
                    "heat mode " + std::to_string(m) + " f=" + f + " alpha=" +
                        num(alpha) + " L=" + num(L),
                    "independent heat-series mode and decay-rate oracle"};
}


// 7) wave_series (80)
CaseData build_wave_series(int i) {
    const int m = 1 + (i % 4);
    const double amp = 0.4 + 0.3 * ((i / 4) % 4);
    const double c = 0.5 + 0.5 * ((i / 16) % 4);
    const double L = 1.0 + 0.5 * ((i / 64) % 4);
    const std::string f = sin_pi_mode(amp, m, L);
    const double x = L * (0.19 + 0.16 * (i % 4));
    const double t = 0.08 + 0.04 * ((i / 4) % 5);
    const double val = pde::wave_series_solution(amp, c, L, m, x, t);
    const double freq = pde::wave_series_frequency(c, L, m);
    json params = {{"case", "series"}, {"m", m}, {"amp", amp}, {"c", c},
                   {"L", L}, {"f", f}, {"g", "0"}, {"x", x}, {"t", t}};
    json expected = {{"value", pde::jnum(val, "wave_series.value")},
                     {"frequency", pde::jnum(freq, "wave_series.frequency")}};
    return CaseData{kCapWaveSeries, "pde.wave_ivp", params, expected,
                    "wave mode " + std::to_string(m) + " f=" + f + " c=" +
                        num(c) + " L=" + num(L),
                    "independent wave-series mode and frequency oracle"};
}


// 8) laplace_pde_series (50)
CaseData build_laplace_series(int i) {
    const int m = 1 + (i % 3);
    const double amp = 0.5 + 0.5 * ((i / 3) % 4);
    const double a = 1.0 + 0.5 * ((i / 12) % 4);
    const double b = 1.0 + 0.5 * ((i / 48) % 3);
    const std::string f = sin_pi_mode(amp, m, a);
    const double x = a * (0.21 + 0.16 * (i % 3));
    const double y = b * (0.15 + 0.2 * ((i / 3) % 4));
    const double val = pde::laplace_series_solution(amp, a, b, m, x, y);
    json params = {{"case", "series"}, {"m", m}, {"amp", amp}, {"a", a},
                   {"b", b}, {"L", a}, {"f", f}, {"x", x}, {"y", y}};
    json expected = {{"value", pde::jnum(val, "laplace_series.value")}};
    return CaseData{kCapLaplaceSeries, "pde.laplace_bvp", params, expected,
                    "Laplace series mode " + std::to_string(m) + " f=" + f +
                        " a=" + num(a) + " b=" + num(b),
                    "independent Laplace-series sinh-mode oracle"};
}


// 9) pde_heat_kernel (50)
CaseData build_heat_kernel(int i) {
    const int mode = i % 3;
    const double alpha = 0.5 + 0.3 * ((i / 3) % 5);
    const double t = 0.2 + 0.15 * ((i / 15) % 4);
    const double x = -0.7 + 0.23 * (i % 7);
    const double coef = 0.5 + 0.4 * ((i / 3) % 5);
    std::string f;
    if (mode == 0) f = "exp(-" + num(coef) + "*x^2)";
    else if (mode == 1) f = "sin(" + num(coef) + "*x)";
    else f = "x^2 + " + num(coef);
    const double val = pde::heat_kernel_solution(mode, alpha, coef, x, t);
    json params = {{"mode", mode}, {"alpha", alpha}, {"coef", coef},
                   {"x", x}, {"t", t}, {"f", f}};
    json expected = {{"value", pde::jnum(val, "heat_kernel.value")}};
    return CaseData{kCapHeatKernel, "pde.heat_kernel", params, expected,
                    "heat kernel mode=" + std::to_string(mode) + " f=" + f +
                        " alpha=" + num(alpha) + " t=" + num(t) + " x=" + num(x),
                    "independent heat-kernel evolution oracle"};
}


// 10) pde_disk (40)
CaseData build_disk(int i) {
    const double R = 1.0 + 0.25 * (i % 4);
    const int mode = (i / 4) % 3;
    const int k = 1 + (((i / 4) / 3) % 4);
    const double amp = 0.5 + 0.5 * ((i % 4) + 1) / 4.0;
    std::string f;
    if (mode == 0) f = num(amp);
    else if (mode == 1) f = num(amp) + "*sin(" + std::to_string(k) + "*theta)";
    else f = num(amp) + "*cos(" + std::to_string(k) + "*theta)";
    const double r = R * (0.19 + 0.17 * (i % 4));
    const double theta = 0.23 + 0.31 * ((i / 4) % 4);
    const double val = pde::disk_solution(R, mode, k, amp, r, theta);
    json params = {{"R", R}, {"mode", mode}, {"k", k}, {"amp", amp},
                   {"r", r}, {"theta", theta}, {"f", f}};
    json expected = {{"value", pde::jnum(val, "disk.value")}};
    return CaseData{kCapDisk, "pde.disk_bvp", params, expected,
                    "disk harmonic R=" + num(R) + " f=" + f + " k=" +
                        std::to_string(k),
                    "independent disk harmonic mode oracle"};
}


// 11) pde_annulus (40)
CaseData build_annulus(int i) {
    const double R1 = 0.5 + 0.25 * (i % 3);
    const double R2 = R1 + 1.0 + 0.4 * ((i / 3) % 3);
    const int k = 1 + ((i / 9) % 4);
    const int trig = 1 + ((i / 36) % 2);
    const double amp = 0.6 + 0.2 * (i % 4);
    const std::string f2 = num(amp) + (trig == 1 ? "*sin(" : "*cos(") +
                           std::to_string(k) + "*theta)";
    const double r = R1 + (R2 - R1) * (0.21 + 0.19 * (i % 4));
    const double theta = 0.19 + 0.27 * ((i / 4) % 4);
    const double val = pde::annulus_solution(R1, R2, k, trig, amp, r, theta);
    json params = {{"R1", R1}, {"R2", R2}, {"k", k}, {"trig", trig},
                   {"amp", amp}, {"r", r}, {"theta", theta},
                   {"f1", "0"}, {"f2", f2}};
    json expected = {{"value", pde::jnum(val, "annulus.value")}};
    return CaseData{kCapAnnulus, "pde.annulus_bvp", params, expected,
                    "annulus harmonic R1=" + num(R1) + " R2=" + num(R2) +
                        " f2=" + f2,
                    "independent annulus harmonic mode oracle"};
}


// 12) pde_sphere (40)
CaseData build_sphere(int i) {
    const char* legProfiles[] = {
        "1", "cos(theta)", "(3*cos(theta)^2 - 1)/2",
        "(5*cos(theta)^3 - 3*cos(theta))/2"
    };
    const double R = 1.0 + 0.3 * (i % 4);
    const int l = (i / 4) % 4;
    const double amp = 0.5 + 0.25 * (1 + ((i / 16) % 4));
    const std::string f = num(amp) + "*(" + legProfiles[l] + ")";
    const double r = R * (0.19 + 0.17 * (i % 4));
    const double theta = 0.27 + 0.33 * ((i / 4) % 4);
    const double val = pde::sphere_solution(R, l, amp, r, theta);
    json params = {{"R", R}, {"l", l}, {"amp", amp}, {"r", r},
                   {"theta", theta}, {"f", f}};
    json expected = {{"value", pde::jnum(val, "sphere.value")}};
    return CaseData{kCapSphere, "pde.sphere_bvp", params, expected,
                    "sphere harmonic R=" + num(R) + " l=" + std::to_string(l) +
                        " f=" + f,
                    "independent spherical-harmonic mode oracle"};
}


// 13) pde_burgers (30)
CaseData build_burgers(int i) {
    const double c = 0.5 + 0.25 * (i % 5);
    const int k = 1 + (i / 5);
    const std::string f = sin_sequence(k);
    const double shock = 1.0 / (c * k);
    const double x = 0.25 + 0.05 * (i % 5);
    const double t = 0.25 * shock;
    const pde::NodePtr fn = pde::compile_expr(f);
    const double val = pde::implicit_transport_root(fn, c, 0.0, x, t);
    json params = {{"c", c}, {"f", f}, {"k", k}, {"x", x}, {"t", t}};
    json expected = {{"value", pde::jnum(val, "burgers.value")},
                     {"shock_time", pde::jnum(shock, "burgers.shock_time")}};
    return CaseData{kCapBurgers, "pde.burgers", params, expected,
                    "Burgers c=" + num(c) + " f=" + f + " t=" + num(t),
                    "independent Burgers implicit root and shock-time oracle"};
}


// 14) pde_quasilinear (30)
CaseData build_quasilinear(int i) {
    const double a = 0.5 + 0.25 * (i % 4);
    const double b = 0.25 * ((i / 4) % 3);
    const int k = 1 + ((i / 12) % 3);
    const std::string f = sin_sequence(k);
    const double shock = 1.0 / (a * k);
    const double x = 0.2 + 0.07 * (i % 4);
    const double t = 0.25 * shock;
    const pde::NodePtr fn = pde::compile_expr(f);
    const double val = pde::implicit_transport_root(fn, a, b, x, t);
    json params = {{"case", "quasilinear"}, {"c", a}, {"b", b}, {"f", f},
                   {"k", k}, {"x", x}, {"t", t}};
    json expected = {{"value", pde::jnum(val, "quasilinear.value")},
                     {"shock_time", pde::jnum(shock, "quasilinear.shock_time")}};
    const std::string speed = num(a) + "*u" + (b > 0 ? " + " + num(b) : "");
    return CaseData{kCapQuasilinear, "pde.characteristics", params, expected,
                    "quasilinear speed=" + speed + " f=" + f + " t=" + num(t),
                    "independent quasilinear implicit root and shock-time oracle"};
}


// 15) pde_heat_numeric (20)
CaseData build_heat_numeric(int i) {
    const int a_idx = i % 4;
    const int l_idx = (i / 4) % 3;
    const int t_idx = (i / 12) % 5;
    const double alpha = 0.6 + 0.2 * a_idx;
    const double L = 1.0 + 0.3 * l_idx;
    const double T = 0.08 + 0.02 * ((t_idx + a_idx) % 5);
    const double amp = 0.6 + 0.2 * (i % 4);
    const int nx = 12 + 4 * (i % 4);
    const std::string f = sin_pi_mode(amp, 1, L);
    const double x = L / 2.0;
    const double k = kPi / L;
    const double val = amp * std::exp(-alpha * alpha * k * k * T);
    json params = {{"alpha", alpha}, {"L", L}, {"T", T}, {"amp", amp},
                   {"nx", nx}, {"x", x}, {"t", T}, {"f", f}};
    json expected = {{"value", pde::jnum(val, "heat_numeric.value")}};
    CaseData out{kCapHeatNumeric, "pde.heat_numeric", params, expected,
                 "CN heat alpha=" + num(alpha) + " L=" + num(L) + " T=" + num(T) +
                     " amp=" + num(amp) + " nx=" + std::to_string(nx),
                 "independent heat-series midpoint value oracle", 2e-2, 2e-2};
    return out;
}

} // namespace pde_gen
