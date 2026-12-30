// SPDX-License-Identifier: GPL-3.0-or-later
// Third-party dependency header for linear algebra suites.
#pragma once

#include "math_common.hpp"
#include "math_autodiff_helpers.hpp"
#include "math_gmp_helpers.hpp"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/SVD>
#include <Eigen/QR>
#include <Eigen/Cholesky>
#include <Eigen/LU>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include <Eigen/SparseCholesky>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Geometry>
#include <unsupported/Eigen/MatrixFunctions>
#include <unsupported/Eigen/KroneckerProduct>

#include <gmpxx.h>
#include <boost/multiprecision/mpfr.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/differentiation/autodiff.hpp>

#include <array>
