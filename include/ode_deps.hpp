// SPDX-License-Identifier: GPL-3.0-or-later
// Third-party dependency header for ODE suites.
#pragma once

#include "math_common.hpp"
#include "math_autodiff_helpers.hpp"
#include "math_quadrature_helpers.hpp"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <unsupported/Eigen/MatrixFunctions>

#include <boost/math/constants/constants.hpp>
#include <boost/math/differentiation/autodiff.hpp>
#include <boost/numeric/odeint.hpp>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_odeiv2.h>

#include <array>
#include <tuple>
