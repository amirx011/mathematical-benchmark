// SPDX-License-Identifier: GPL-3.0-or-later
// Shared generator helpers and builder declarations for the pde_suite suite.
#pragma once

// Partial differential equations and transforms suite (PDE-0001..1500):
// canonical ProblemSpec/OracleSpec contracts for PDE classification, first-
// order/characteristic/quasilinear transport, separation of variables,
// heat/wave/Laplace series, heat kernel, disk/annulus/sphere boundary-value
// problems, Burgers, numerical grid solvers, Laplace/Fourier/Z transforms,
// convolutions, Parseval identities, Helmholtz, d'Alembert, and Fourier series.
// Independent reference values come from local C++ closed-form analytic
// formulas, implicit-characteristic root iteration, a real expression parser,
// and Simpson quadrature; no external math engine is used as an oracle.
#include "pde_deps.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace pde_gen {


using pde::json;


inline constexpr double kPi = pde::kPi;


inline constexpr const char* kCapClassify = "PDE.Classify";

inline constexpr const char* kCapClassifyVariable = "PDE.ClassifyVariable";

inline constexpr const char* kCapFirstOrder = "PDE.FirstOrder";

inline constexpr const char* kCapCharacteristics = "PDE.Characteristics";

inline constexpr const char* kCapSeparation = "PDE.Separation";

inline constexpr const char* kCapHeatSeries = "PDE.HeatSeries";

inline constexpr const char* kCapWaveSeries = "PDE.WaveSeries";

inline constexpr const char* kCapLaplaceSeries = "PDE.LaplaceSeries";

inline constexpr const char* kCapHeatKernel = "PDE.HeatKernel";

inline constexpr const char* kCapDisk = "PDE.Disk";

inline constexpr const char* kCapAnnulus = "PDE.Annulus";

inline constexpr const char* kCapSphere = "PDE.Sphere";

inline constexpr const char* kCapBurgers = "PDE.Burgers";

inline constexpr const char* kCapQuasilinear = "PDE.Quasilinear";

inline constexpr const char* kCapHeatNumeric = "PDE.HeatNumeric";

inline constexpr const char* kCapWaveNumeric = "PDE.WaveNumeric";

inline constexpr const char* kCapMethodOfLines = "PDE.MethodOfLines";

inline constexpr const char* kCapPoissonNumeric = "PDE.PoissonNumeric";

inline constexpr const char* kCapLaplaceTransform = "PDE.LaplaceTransform";

inline constexpr const char* kCapInverseLaplace = "PDE.InverseLaplace";

inline constexpr const char* kCapTransformDerivatives = "PDE.TransformDerivatives";

inline constexpr const char* kCapConvolution = "PDE.Convolution";

inline constexpr const char* kCapFourierTransform = "PDE.FourierTransform";

inline constexpr const char* kCapHelmholtz = "PDE.Helmholtz";

inline constexpr const char* kCapDalembert = "PDE.Dalembert";

inline constexpr const char* kCapFourierSeries = "PDE.FourierSeries";

inline constexpr const char* kCapParseval = "PDE.Parseval";

inline constexpr const char* kCapStepAndImpulse = "PDE.StepAndImpulse";

inline constexpr const char* kCapZTransform = "PDE.ZTransform";

inline constexpr const char* kCapDiscreteConvolution = "PDE.DiscreteConvolution";


struct CaseData {
    std::string capability;
    std::string operation;
    json params;
    json expected;
    std::string input;
    std::string validation_method;
    double abs_tol = 1e-5;
    double rel_tol = 1e-5;
};


inline void emit(const CaseData& c) {
    pde::emit_pde_case(c.capability, c.operation, c.params, c.expected,
                       c.input, c.validation_method, c.abs_tol, c.rel_tol);
}


inline std::string num(double v) { return pde::num_text(v, 12); }


inline std::string sin_sequence(int k) {
    if (k == 1) return "sin(x)";
    return "sin(" + std::to_string(k) + "*x)";
}


inline std::string sin_pi_mode(double amp, int m, double L, char var = 'x') {
    std::string v(1, var);
    return num(amp) + "*sin(" + std::to_string(m) + "*pi*" + v + "/" + num(L) + ")";
}


inline const char* kProfiles[] = {"sin(x)", "cos(x)", "x^2", "exp(-x)", "sin(2*x) + x"};

CaseData build_classify(int i);

CaseData build_classify_var(int i);

CaseData build_first_order(int i);

CaseData build_characteristics(int i);

CaseData build_separation(int i);

CaseData build_heat_series(int i);

CaseData build_wave_series(int i);

CaseData build_laplace_series(int i);

CaseData build_heat_kernel(int i);

CaseData build_disk(int i);

CaseData build_annulus(int i);

CaseData build_sphere(int i);

CaseData build_burgers(int i);

CaseData build_quasilinear(int i);

CaseData build_heat_numeric(int i);

CaseData build_wave_numeric(int i);

CaseData build_mol(int i);

CaseData build_poisson_numeric(int i);

CaseData build_laplace_transform(int i);

CaseData build_inverse_laplace(int i);

CaseData build_transform_derivatives(int i);

CaseData build_convolution(int i);

CaseData build_fourier_transform(int i);

CaseData build_helmholtz(int i);

CaseData build_dalembert(int local);

CaseData build_fourier_series(int i);

CaseData build_parseval(int i);

CaseData build_step_and_impulse(int local);

CaseData build_z_transform(int i);

CaseData build_discrete_convolution(int local);

} // namespace pde_gen
