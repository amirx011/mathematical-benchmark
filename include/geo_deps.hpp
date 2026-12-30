// SPDX-License-Identifier: GPL-3.0-or-later
// Third-party dependency header for geometry suites.
#pragma once

#include "math_common.hpp"
#include "math_autodiff_helpers.hpp"
#include "math_quadrature_helpers.hpp"
#include "math_gsl_poly_helpers.hpp"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/Geometry>

#include <boost/geometry.hpp>
#include <boost/geometry/geometries/point_xy.hpp>
#include <boost/geometry/geometries/polygon.hpp>
#include <boost/geometry/geometries/segment.hpp>
#include <boost/geometry/algorithms/intersection.hpp>
#include <boost/geometry/algorithms/area.hpp>
#include <boost/geometry/algorithms/convex_hull.hpp>
#include <boost/geometry/algorithms/within.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/differentiation/autodiff.hpp>

#include <gsl/gsl_poly.h>

#include <array>
