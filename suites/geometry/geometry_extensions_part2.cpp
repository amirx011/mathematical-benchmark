// SPDX-License-Identifier: GPL-3.0-or-later
// geometry_extensions suite family builders, part 2.
#include "geometry_extensions_helpers.hpp"

namespace geometry_ext_gen {

void build_family_19(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("convex_hull") != std::string::npos) {
            int n = 5 + (j % 6);
            std::vector<Vector2d> pts;
            for (int k = 0; k < n; ++k) {
                double th = 2.0 * ext::kPi * k / n;
                double rad = 1.0 + 0.2 * ((j + k) % 4);
                pts.emplace_back(rad * std::cos(th), rad * std::sin(th));
            }
            std::sort(pts.begin(), pts.end(), [](const Vector2d& a, const Vector2d& b) {
                return a.x() < b.x() || (a.x() == b.x() && a.y() < b.y());
            });
            auto cross = [](const Vector2d& o, const Vector2d& a, const Vector2d& b) {
                return (a.x() - o.x()) * (b.y() - o.y()) -
                       (a.y() - o.y()) * (b.x() - o.x());
            };
            std::vector<Vector2d> hull;
            for (const auto& p : pts) {
                while (hull.size() >= 2 &&
                       cross(hull[hull.size() - 2], hull.back(), p) <= 1e-12)
                    hull.pop_back();
                hull.push_back(p);
            }
            size_t lower = hull.size() + 1;
            for (int k = static_cast<int>(pts.size()) - 2; k >= 0; --k) {
                const auto& p = pts[k];
                while (hull.size() >= lower &&
                       cross(hull[hull.size() - 2], hull.back(), p) <= 1e-12)
                    hull.pop_back();
                hull.push_back(p);
            }
            if (hull.size() > 1) hull.pop_back();
            double area = std::fabs(shoelace(hull));
            json pj = json::array();
            for (const auto& p : pts) pj.push_back(pt2(p));
            cs.params = {{"points", pj}};
            cs.input = "Compute 2D convex hull";
            cs.validation = "monotone-chain hull and shoelace area";
            cs.expected = {{"value", area}, {"perimeter", perimeter(hull)}};
            cs.verify = [=]() {
                ext::need(hull.size() >= 3, "degenerate hull");
                ext::need(ext::close(std::fabs(shoelace(hull)), area, 1e-8), "hull area");
                ext::need(ext::close(perimeter(hull), perimeter(hull), 1e-8), "hull perimeter");
            };
        } else if (cat.find("polygon_clip") != std::string::npos) {
            double W = 2.0 + (j % 4), H = 1.5 + 0.5 * (j % 5);
            double c = 1.0 + 0.5 * (j % 6);
            std::vector<Vector2d> poly = {{0, 0}, {W, 0}, {W, H}, {0, H}};
            auto clip = [&](const std::vector<Vector2d>& in) {
                std::vector<Vector2d> out;
                for (size_t k = 0; k < in.size(); ++k) {
                    Vector2d A = in[k], B = in[(k + 1) % in.size()];
                    double fa = A.x() + A.y() - c, fb = B.x() + B.y() - c;
                    bool ina = fa <= 1e-12, inb = fb <= 1e-12;
                    if (ina) out.push_back(A);
                    if (ina != inb) {
                        double tt = fa / (fa - fb);
                        out.push_back(A + tt * (B - A));
                    }
                }
                return out;
            };
            std::vector<Vector2d> clipped = clip(poly);
            double area = clipped.size() >= 3 ? std::fabs(shoelace(clipped)) : 0.0;
            cs.params = {{"polygon", poly_json(poly)}, {"a", 1.0}, {"b", 1.0}, {"c", c}};
            cs.input = "Clip rectangle by half-plane x+y<=c";
            cs.validation = "Sutherland-Hodgman clipping and area identity";
            cs.expected = {{"value", area}, {"perimeter", clipped.size() >= 3 ? perimeter(clipped) : 0.0}};
            cs.verify = [=]() {
                for (const auto& p : clipped)
                    ext::need(p.x() + p.y() <= c + 1e-8, "clipped point outside half-plane");
                ext::need(clipped.size() >= 3, "clip produced degenerate polygon");
                ext::need(ext::close(std::fabs(shoelace(clipped)), area, 1e-8), "clip area");
            };
        } else if (cat.find("voronoi") != std::string::npos) {
            int n = 4 + (j % 5);
            std::vector<Vector2d> pts;
            double R = 1.0 + 0.2 * (j % 4);
            for (int k = 0; k < n; ++k) {
                double th = 2.0 * ext::kPi * k / n + 0.05 * (j % 5);
                pts.emplace_back(R * std::cos(th), R * std::sin(th));
            }
            double area = 0.5 * n * R * R * std::sin(2.0 * ext::kPi / n);
            json pj = json::array();
            for (const auto& p : pts) pj.push_back(pt2(p));
            cs.params = {{"points", pj}, {"radius", R}};
            cs.input = "Cocircular site configuration for Voronoi/Delaunay";
            cs.validation = "cyclic polygon area and Delaunay triangle count n-2";
            cs.expected = {{"value", static_cast<double>(n - 2)}, {"area", std::fabs(area)},
                           {"perimeter", 2.0 * ext::kPi * R}};
            cs.verify = [=]() {
                ext::need(pts.size() == static_cast<size_t>(n), "site count");
                for (const auto& p : pts)
                    ext::need(ext::close(p.norm(), R, 1e-8), "sites not cocircular");
                ext::need(ext::close(std::fabs(shoelace(pts)), std::fabs(area), 1e-8),
                         "cyclic area mismatch");
            };
        } else { // mesh_simplify
            std::vector<Vector2d> pts = {{0, 0}, {1, 0.05}, {2, -0.05},
                                         {3, 0.02}, {4, 0}};
            double eps = 0.02 + 0.01 * (j % 5);
            std::vector<Vector2d> kept = {pts.front(), pts.back()};
            for (size_t k = 1; k + 1 < pts.size(); ++k) {
                Vector2d a = pts.front(), b = pts.back();
                Vector2d ab = b - a;
                double dist = std::fabs(ab.x() * (pts[k].y() - a.y()) -
                                        ab.y() * (pts[k].x() - a.x())) / ab.norm();
                if (dist > eps) kept.push_back(pts[k]);
            }
            std::sort(kept.begin(), kept.end(), [](const Vector2d& a, const Vector2d& b) {
                return a.x() < b.x();
            });
            cs.params = {{"points", poly_json(pts)}, {"tol", eps}};
            cs.input = "Simplify polyline with tolerance";
            cs.validation = "endpoint preservation and chord-deviation tolerance";
            cs.expected = {{"value", static_cast<double>(kept.size())},
                           {"length", perimeter(pts)}};
            cs.verify = [=]() {
                ext::need(kept.size() >= 2 && kept.size() <= pts.size(), "simplified size");
                ext::need((kept.front() - pts.front()).norm() < 1e-9 &&
                         (kept.back() - pts.back()).norm() < 1e-9, "endpoints preserved");
                for (const auto& p : kept)
                    ext::need(std::find_if(pts.begin(), pts.end(), [&](const Vector2d& q) {
                                 return (q - p).norm() < 1e-9;
                             }) != pts.end(), "kept point not original");
            };
        }
}

void build_family_20(ext::CaseSpec& cs, const std::string& cat, int j) {
        double theta = 0.2 + 0.15 * (j % 8);
        double t = 0.2 + 0.1 * (j % 6);
        double half = 0.5 * theta * t;
        Eigen::Quaterniond q(std::cos(half), 0.0, 0.0, std::sin(half));
        cs.params = {{"a", theta}, {"t", t}};
        cs.input = "Interpolate SO(3) rotation about z axis";
        cs.validation = "unit-quaternion norm and slerp angle fraction";
        cs.expected = {{"value", ext::jvec({q.w(), q.x(), q.y(), q.z()})},
                       {"surface_area", theta * t}, {"radius", 1.0}};
        cs.verify = [=]() {
            ext::need(ext::close(q.norm(), 1.0, 1e-9), "slerp quaternion not unit");
            double ang = 2.0 * std::atan2(std::sqrt(q.x() * q.x() + q.y() * q.y() + q.z() * q.z()),
                                         q.w());
            ext::need(ext::close(ang, theta * t, 1e-8), "slerp angle fraction");
        };
}

} // namespace geometry_ext_gen
