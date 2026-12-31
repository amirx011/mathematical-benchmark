// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helper definitions for the geometry_ext suite.
#pragma once

// Mathematics-driven geometry tests beyond the built-in topic catalog:
// 3D solid geometry, 3D lines/planes/spheres, quaternions and SO(3),
// complex-plane geometry, differential geometry/Frenet frames and advanced
// Boost.Geometry computations.
#include "geo_common.hpp"

#include <Eigen/Geometry>
#include <boost/geometry/algorithms/perimeter.hpp>
#include <boost/geometry/geometries/multi_point.hpp>

#include <iomanip>
#include <numeric>

using namespace geo;
using ml::Cplx;

namespace {


std::string dtxt(double v) {
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os << std::setprecision(12) << v;
    std::string s = os.str();
    while (!s.empty() && s.back() == '0') s.pop_back();
    if (!s.empty() && s.back() == '.') s.pop_back();
    if (s == "-0" || s.empty()) s = "0";
    return s;
}


std::string frac_text(long long p, long long q) {
    if (q < 0) { p = -p; q = -q; }
    if (p == 0) return "0";
    long long g = std::gcd(std::llabs(p), q);
    if (g > 1) { p /= g; q /= g; }
    if (q == 1) return std::to_string(p);
    return std::to_string(p) + "/" + std::to_string(q);
}


std::string zrat_text(double x, double y, long long den) {
    long long xi = std::llround(x * static_cast<double>(den));
    long long yi = std::llround(y * static_cast<double>(den));
    std::string rx = frac_text(xi, den);
    if (yi == 0) return rx;
    if (yi > 0) return rx + " + " + frac_text(yi, den) + "*i";
    return rx + " - " + frac_text(-yi, den) + "*i";
}


std::string zdec_text(double x, double y) {
    std::string rx = dtxt(x), ry = dtxt(y);
    if (ry == "0") return rx;
    if (!ry.empty() && ry.front() == '-') return rx + " - " + ry.substr(1) + "*i";
    return rx + " + " + ry + "*i";
}


std::string zrat_nospace(double x, double y, long long den) {
    std::string s = zrat_text(x, y, den), out;
    for (char ch : s)
        if (ch != ' ') out += ch;
    return out;
}


harness::cjson cval(double re, double im) {
    if (std::fabs(im) <= 1e-12) return harness::jsafe_num(re);
    return harness::cjson::array({harness::jsafe_num(re), harness::jsafe_num(im)});
}


std::string pt3_rat(const V3& v, long long den = 20) {
    return grat(v.x(), den) + "," + grat(v.y(), den) + "," + grat(v.z(), den);
}


std::string csv3_val(const V3& v) {
    return harness::num_str(v.x(), 15) + "," + harness::num_str(v.y(), 15) + "," +
           harness::num_str(v.z(), 15);
}


std::string q_csv(const Eigen::Quaterniond& q) {
    return harness::num_str(q.w(), 15) + "," + harness::num_str(q.x(), 15) + "," +
           harness::num_str(q.y(), 15) + "," + harness::num_str(q.z(), 15);
}


harness::cjson v4_json(const Eigen::Quaterniond& q) {
    return harness::cjson::array({harness::jsafe_num(q.w()), harness::jsafe_num(q.x()),
                                  harness::jsafe_num(q.y()), harness::jsafe_num(q.z())});
}


harness::cjson v3_json(const V3& v) {
    return harness::cjson::array(
        {harness::jsafe_num(v.x()), harness::jsafe_num(v.y()), harness::jsafe_num(v.z())});
}


// ---------------------------------------------------------------------------
// Advanced Boost.Geometry operations (20)
// ---------------------------------------------------------------------------
Poly2 make_axis_square(double x0, double y0, double side) {
    return make_poly({{x0, y0}, {x0 + side, y0}, {x0 + side, y0 + side}, {x0, y0 + side}});
}

} // namespace

