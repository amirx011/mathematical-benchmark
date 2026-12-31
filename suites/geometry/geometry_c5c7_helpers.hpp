// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helper definitions for the geometry_c5c7 suite.
#pragma once

#include "geo_common.hpp"

#include <boost/geometry/geometries/box.hpp>
#include <boost/geometry/geometries/multi_polygon.hpp>

using namespace geo;

namespace {


double seg_dist(const Point2& p, const Point2& a, const Point2& b) {
    double ax = a.x(), ay = a.y(), bx = b.x(), by = b.y();
    double px = p.x(), py = p.y();
    double dx = bx - ax, dy = by - ay;
    double dd = dx * dx + dy * dy;
    if (dd < 1e-30) return std::hypot(px - ax, py - ay);
    double t = std::clamp(((px - ax) * dx + (py - ay) * dy) / dd, 0.0, 1.0);
    return std::hypot(px - (ax + t * dx), py - (ay + t * dy));
}

} // namespace

