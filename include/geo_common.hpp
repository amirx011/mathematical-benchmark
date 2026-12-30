// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "geo_deps.hpp"

#include <boost/geometry.hpp>
#include <boost/geometry/geometries/point_xy.hpp>
#include <boost/geometry/geometries/polygon.hpp>
#include <boost/geometry/geometries/segment.hpp>
#include <boost/math/differentiation/autodiff.hpp>

namespace geo {

using namespace ml;
using harness::Outcome;
using harness::Rng;
using harness::ValidationError;
using harness::check_close;
using harness::check_rel;
using harness::check_true;
using harness::fmt;
using harness::rng_for;

namespace bg = boost::geometry;
using Point2 = bg::model::d2::point_xy<double>;
using Poly2 = bg::model::polygon<Point2>;
using Seg2 = bg::model::segment<Point2>;
using Point3 = bg::model::point<double, 3, bg::cs::cartesian>;
using V2 = Eigen::Vector2d;
using V3 = Eigen::Vector3d;

inline int& geo_id_counter() {
    static int c = 0;
    return c;
}

struct Adder {
    int offset;
    int counter = 0;
    explicit Adder(int off) : offset(off) { (void)offset; }
    void add(const std::string& cat, const std::string& diff,
             const std::string& desc, const std::string& input,
             const std::string& expected, const std::string& val,
             std::function<Outcome()> fn,
             std::function<harness::ProblemContract()> contract_fn = {}) {
        if (harness::in_lazy_materialize()) {
            harness::emit_materialized(harness::TestCase{
                std::string(), "geometry", cat, diff, desc, input, expected, val, std::move(fn), 0,
                std::move(contract_fn)});
            return;
        }
        ++counter;
        int n = ++geo_id_counter();
        std::ostringstream os;
        os << "GEO-" << std::setw(4) << std::setfill('0') << n;
        harness::Registrar reg(harness::TestCase{
            os.str(), "geometry", cat, diff, desc, input, expected, val, std::move(fn), 0,
            std::move(contract_fn)});
    }
};

inline V2 to_v(const Point2& p) { return V2(p.x(), p.y()); }
inline Point2 to_p(const V2& v) { return Point2(v.x(), v.y()); }
inline double bg_dist(const Point2& a, const Point2& b) {
    double d = bg::distance(a, b);
    return d;
}

inline Poly2 make_poly(const std::vector<V2>& verts) {
    Poly2 poly;
    for (const auto& v : verts) bg::append(poly.outer(), Point2(v.x(), v.y()));
    bg::correct(poly);
    return poly;
}

inline V2 rotate2(const V2& v, double theta) {
    Eigen::Rotation2Dd R(theta);
    return R.toRotationMatrix() * v;
}

inline std::string gnum(double v) {
    if (!std::isfinite(v)) return "0";
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os << std::setprecision(6) << v;
    std::string s = os.str();
    while (!s.empty() && s.back() == '0') s.pop_back();
    if (!s.empty() && s.back() == '.') s.pop_back();
    if (s == "-0" || s.empty()) s = "0";
    return s;
}

// Snap a coordinate to a small-denominator rational so exact rational
// geometry engines do not overflow on six-decimal transcendental inputs.
inline double gsnap(double v, long long den = 1000) {
    return std::round(v * static_cast<double>(den)) / static_cast<double>(den);
}

inline std::string grat(double v, long long den = 1000) {
    long long p = std::llround(v * static_cast<double>(den));
    long long q = den;
    long long g = std::gcd(std::llabs(p), q);
    if (g > 0) {
        p /= g;
        q /= g;
    }
    if (q == 1) return std::to_string(p);
    return std::to_string(p) + "/" + std::to_string(q);
}

inline std::vector<V2> gsnap_poly(const std::vector<V2>& pts, long long den = 1000) {
    std::vector<V2> out;
    out.reserve(pts.size());
    for (const auto& p : pts) out.emplace_back(gsnap(p.x(), den), gsnap(p.y(), den));
    return out;
}

inline std::string gpoly_text(const std::vector<V2>& pts, long long den = 1000) {
    std::string out;
    for (const auto& p : pts) {
        if (!out.empty()) out += "; ";
        out += grat(p.x(), den) + "," + grat(p.y(), den);
    }
    return out;
}

inline void gpoly_fields(harness::cjson& fields, const std::vector<V2>& pts,
                         long long den = 1000) {
    fields["n"] = std::to_string(pts.size());
    for (size_t k = 0; k < pts.size(); ++k) {
        fields["x" + std::to_string(k + 1)] = grat(pts[k].x(), den);
        fields["y" + std::to_string(k + 1)] = grat(pts[k].y(), den);
    }
}

inline void gpoly_metrics(const std::vector<V2>& pts, double& area, double& per,
                          V2& centroid) {
    const size_t n = pts.size();
    double signedTwice = 0.0, cx = 0.0, cy = 0.0;
    per = 0.0;
    for (size_t k = 0; k < n; ++k) {
        const V2& p = pts[k];
        const V2& q = pts[(k + 1) % n];
        const double cr = p.x() * q.y() - p.y() * q.x();
        signedTwice += cr;
        cx += (p.x() + q.x()) * cr;
        cy += (p.y() + q.y()) * cr;
        per += (q - p).norm();
    }
    area = 0.5 * std::fabs(signedTwice);
    if (std::fabs(signedTwice) > 1e-15)
        centroid = V2(cx / (3.0 * signedTwice), cy / (3.0 * signedTwice));
    else
        centroid = V2(0, 0);
}

inline std::string gsqrt_rat(double sq) {
    if (std::fabs(sq) < 1e-12) return "0";
    for (long long q = 1; q <= 200000; ++q) {
        const double p = std::round(sq * q);
        if (std::fabs(sq - p / static_cast<double>(q)) <=
            1e-9 * std::max(1.0, std::fabs(sq))) {
            long long pi = static_cast<long long>(p);
            long long qi = q;
            long long g = std::gcd(std::llabs(pi), qi);
            if (g == 0) g = 1;
            return "sqrt(" + std::to_string(pi / g) + "/" +
                   std::to_string(qi / g) + ")";
        }
    }
    return "sqrt(" + gnum(sq) + ")";
}

inline harness::cjson gpt(double x, double y) {
    return harness::cjson::array({gnum(x), gnum(y)});
}

inline harness::cjson gpt_rat(double x, double y, long long den = 1000) {
    return harness::cjson::array({grat(x, den), grat(y, den)});
}

inline harness::cjson gpoly_points(const std::vector<V2>& pts, long long den = 1000) {
    harness::cjson out = harness::cjson::array();
    for (const auto& p : pts) out.push_back(gpt_rat(p.x(), p.y(), den));
    return out;
}

inline harness::cjson js_pt(double x, double y) {
    return harness::cjson::array({harness::jsafe_num(x), harness::jsafe_num(y)});
}

inline harness::cjson js_pt3(double x, double y, double z) {
    return harness::cjson::array(
        {harness::jsafe_num(x), harness::jsafe_num(y), harness::jsafe_num(z)});
}

} // namespace geo
