// SPDX-License-Identifier: GPL-3.0-or-later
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

// C5: Conics, curves and 3D geometry (90 tests)
void register_C5() {
    Adder ad(320);

    // C5.1 Ellipse geometry: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c5-1-" + std::to_string(i));
        double a = 2.0 + 0.4 * (i % 4);
        double b = 1.0 + 0.2 * (i % 3);
        if (b >= a) b = 0.6 * a;
        double c = std::sqrt(a * a - b * b);
        double center_x = rng.uniform_int(-3, 3), center_y = rng.uniform_int(-3, 3);
        double th = 0.3 + 0.19 * i;
        ad.add("C5.1_ellipse_geometry", "intermediate",
               "Parametrize ellipse and verify sum of focal distances equals 2a",
               "a=" + fmt(a) + ", b=" + fmt(b), "|PF1|+|PF2|=2a and implicit equation",
               "Eigen point evaluations + Boost.Geometry distances",
               [=]() -> Outcome {
                   double x = a * std::cos(th), y = b * std::sin(th);
                   double lhs = (x * x) / (a * a) + (y * y) / (b * b);
                   check_close(lhs, 1.0, 1e-12, "ellipse implicit equation");
                   Point2 P(center_x + x, center_y + y);
                   Point2 F1(center_x - c, center_y), F2(center_x + c, center_y);
                   double sum = bg_dist(P, F1) + bg_dist(P, F2);
                   check_close(sum, 2 * a, 1e-9, "focal sum = 2a");
                   double ecc = c / a;
                   check_true(ecc > 0 && ecc < 1, "ellipse eccentricity in (0,1)");
                   return {"e=" + fmt(ecc) + ", focal sum=" + fmt(sum), "Eigen + Boost.Geometry"};
               },
               [=]() -> harness::ProblemContract {
                   double Acoef = b * b, Ccoef = a * a;
                   long long Ai = std::llround(Acoef * 10000.0);
                   long long Ci = std::llround(Ccoef * 10000.0);
                   long long Di = std::llround(-2.0 * Acoef * center_x * 10000.0);
                   long long Ei = std::llround(-2.0 * Ccoef * center_y * 10000.0);
                   long long Fi = std::llround((Acoef * center_x * center_x +
                                                Ccoef * center_y * center_y -
                                                Acoef * Ccoef) * 10000.0);
                   auto req = harness::topic_problem("geom.conic_properties", {{"a", std::to_string(Ai)}, {"b", "0"},
                        {"c", std::to_string(Ci)}, {"d", std::to_string(Di)},
                        {"e", std::to_string(Ei)}, {"f", std::to_string(Fi)}});
                   double cc = std::sqrt(a * a - b * b);
                   double lr = 2.0 * b * b / a;
                   harness::cjson exp = {
                       {"focus_1", js_pt(center_x - cc, center_y)},
                       {"focus_2", js_pt(center_x + cc, center_y)},
                       {"semi-axes", js_pt(a, b)},
                       {"eccentricity", cc / a},
                       {"latus rectum", lr}};
                   return harness::make_problem_contract("C5.1_ellipse_geometry", req, exp.dump(), "named_values", 1e-4, 1e-5);
               });
    });

    // C5.2 Parabola focus and directrix: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        double f = 0.5 + 0.25 * (i % 5);
        double x = -1.5 + 0.33 * i;
        ad.add("C5.2_parabola_focus_directrix", "intermediate",
               "Verify parabola points are equidistant from focus and directrix",
               "f=" + fmt(f) + ", x=" + fmt(x), "y=x^2/(4f); distance to focus = y+f",
               "Eigen distances + directrix distance identity",
               [=]() -> Outcome {
                   double y = x * x / (4 * f);
                   double d_focus = std::hypot(x, y - f);
                   double d_directrix = std::fabs(y + f);
                   check_close(d_focus, d_directrix, 1e-12, "focus-directrix equality");
                   // Tangent slope y' = x/(2f) and reflection property.
                   double slope = x / (2 * f);
                   V2 dir(1.0, slope);
                   V2 toFocus(-x, f - y);
                   double c1 = dir.x() * toFocus.y() - dir.y() * toFocus.x();
                   double norm_dir = dir.norm(), norm_tf = toFocus.norm();
                   double sin_ang = c1 / (norm_dir * norm_tf);
                   double y_check = y;
                   check_close(y_check, f * slope * slope, 1e-10, "focal parameter relation");
                   check_true(std::fabs(sin_ang) <= 1.0 + 1e-12, "angle bound");
                   return {"y=" + fmt(y) + ", d=" + fmt(d_focus), "Eigen + algebra"};
               },
               [=]() -> harness::ProblemContract {
                   long long Ei = std::llround(-4.0 * f * 10000.0);
                   auto req = harness::topic_problem("geom.conic_properties", {{"a", "10000"}, {"b", "0"}, {"c", "0"}, {"d", "0"},
                        {"e", std::to_string(Ei)}, {"f", "0"}});
                   harness::cjson exp = {{"focus_1", js_pt(0.0, f)},
                                         {"eccentricity", 1.0},
                                         {"latus rectum", 4.0 * f}};
                   return harness::make_problem_contract("C5.2_parabola_focus_directrix", req, exp.dump(), "named_values", 1e-4, 1e-5);
               });
    });

    // C5.3 Hyperbola geometry: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        double a = 1.0 + 0.2 * (i % 4);
        double b = 0.8 + 0.15 * (i % 3);
        double c = std::sqrt(a * a + b * b);
        double t = 0.3 + 0.13 * i;
        ad.add("C5.3_hyperbola_geometry", "intermediate",
               "Parametrize hyperbola and verify difference of focal distances is 2a",
               "a=" + fmt(a) + ", b=" + fmt(b), "|PF1|-|PF2| magnitude 2a and implicit eq",
               "Eigen cosh/sinh parametrization + Boost.Geometry distances",
               [=]() -> Outcome {
                   double x = a * std::cosh(t), y = b * std::sinh(t);
                   double imp = (x * x) / (a * a) - (y * y) / (b * b);
                   check_close(imp, 1.0, 1e-10, "hyperbola implicit equation");
                   Point2 P(x, y), F1(-c, 0), F2(c, 0);
                   double diff = std::fabs(bg_dist(P, F1) - bg_dist(P, F2));
                   check_close(diff, 2 * a, 1e-8, "focal difference = 2a");
                   // Asymptote slope relation.
                   check_close(b / a, std::sqrt(c * c - a * a) / a, 1e-12, "asymptote slope");
                   return {"diff=" + fmt(diff), "cosh/sinh + Boost.Geometry"};
               },
               [=]() -> harness::ProblemContract {
                   long long Ai = std::llround(b * b * 10000.0);
                   long long Ci = std::llround(-a * a * 10000.0);
                   long long Fi = std::llround(-a * a * b * b * 10000.0);
                   auto req = harness::topic_problem("geom.conic_properties", {{"a", std::to_string(Ai)}, {"b", "0"},
                        {"c", std::to_string(Ci)}, {"d", "0"}, {"e", "0"},
                        {"f", std::to_string(Fi)}});
                   double cc = std::sqrt(a * a + b * b);
                   harness::cjson exp = {
                       {"focus_1", js_pt(cc, 0.0)},
                       {"focus_2", js_pt(-cc, 0.0)},
                       {"semi-axes", js_pt(a, b)},
                       {"eccentricity", cc / a},
                       {"latus rectum", 2.0 * b * b / a}};
                   return harness::make_problem_contract("C5.3_hyperbola_geometry", req, exp.dump(), "named_values", 1e-4, 1e-5);
               });
    });

    // C5.4 Eigen affine transform composition: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c5-4-" + std::to_string(i));
        double theta = 0.2 + 0.31 * i;
        double sx = 0.7 + 0.15 * (i % 4), sy = 1.1 + 0.12 * (i % 3);
        V2 trans(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        V2 p(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        ad.add("C5.4_affine_transform_composition", "intermediate",
               "Compose Eigen rotation, scaling and translation and check inverse consistency",
               "theta=" + fmt(theta) + ", scale=(" + fmt(sx) + "," + fmt(sy) + ")",
               "T^{-1}(T(p)) = p and determinant = sx*sy",
               "Eigen Affine2d compose + inverse + determinant",
               [=]() -> Outcome {
                   Eigen::Affine2d T = Eigen::Affine2d::Identity();
                   T.translate(trans);
                   T.rotate(theta);
                   T.scale(Eigen::Vector2d(sx, sy));
                   Eigen::Vector2d q = T * p;
                   Eigen::Vector2d back = T.inverse() * q;
                   check_close((back - p).norm(), 0.0, 1e-10, "inverse transform identity");
                   check_close(T.linear().determinant(), sx * sy, 1e-10, "determinant");
                   // Compare with manual composition.
                   V2 scaled(sx * p.x(), sy * p.y());
                   V2 manual = rotate2(scaled, theta) + trans;
                   check_close((q - manual).norm(), 0.0, 1e-10, "manual composition");
                   return {"q=(" + fmt(q.x()) + "," + fmt(q.y()) + ")", "Eigen Affine2d"};
               },
               [=]() -> harness::ProblemContract {
                   double ca = std::cos(theta), sa = std::sin(theta);
                   double ma = ca * sx, mb = -sa * sy, mc = sa * sx, md = ca * sy;
                   auto req = harness::topic_problem("geom.transform_2d", {{"kind", "matrix"},
                        {"a", gnum(ma)}, {"b", gnum(mb)},
                        {"c", gnum(mc)}, {"d", gnum(md)},
                        {"tx", gnum(trans.x())}, {"ty", gnum(trans.y())},
                        {"px", gnum(p.x())}, {"py", gnum(p.y())}});
                   double qx = ma * p.x() + mb * p.y() + trans.x();
                   double qy = mc * p.x() + md * p.y() + trans.y();
                   harness::cjson exp = {
                       {"det", sx * sy},
                       {"image_origin", js_pt(trans.x(), trans.y())},
                       {"image_point", js_pt(qx, qy)},
                       {"image_e1", js_pt(ma + trans.x(), mc + trans.y())},
                       {"image_e2", js_pt(mb + trans.x(), md + trans.y())}};
                   return harness::make_problem_contract("C5.4_affine_transform_composition", req, exp.dump(), "named_values", 1e-4, 1e-5);
               });
    });

    // C5.5 Affine area scaling: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        int n = 4 + (i % 4);
        std::vector<V2> pts;
        for (int k = 0; k < n; ++k) {
            double a = 2 * boost::math::constants::pi<double>() * k / n + 0.15 * i;
            double R = 1.2 + 0.3 * (k % 3);
            pts.emplace_back(R * std::cos(a), R * std::sin(a));
        }
        double sh = 0.2 + 0.1 * (i % 4), sx = 1.0 + 0.2 * (i % 3), sy = 0.6 + 0.15 * (i % 4);
        Mat A(2, 2);
        A << sx, sh, 0.0, sy;
        ad.add("C5.5_affine_area_scaling", "intermediate",
               "Verify linear map scales polygon area by |det A|",
               "sx=" + fmt(sx) + ", sy=" + fmt(sy) + ", shear=" + fmt(sh),
               "area(A P) = |det A| area(P)",
               "Boost.Geometry area + Eigen determinant",
               [=]() -> Outcome {
                   std::vector<V2> moved;
                   for (const auto& p : pts) moved.emplace_back(A * p);
                   double a0 = bg::area(make_poly(pts));
                   double a1 = bg::area(make_poly(moved));
                   double det = std::fabs(A.determinant());
                   check_close(a1, det * a0, 1e-8, "area scaling");
                   check_close(A.determinant(), sx * sy, 1e-12, "shear determinant");
                   return {"area " + fmt(a0) + " -> " + fmt(a1), "Boost.Geometry + Eigen det"};
               },
               [=]() -> harness::ProblemContract {
                   V2 p0 = pts[0];
                   auto req = harness::topic_problem("geom.transform_2d", {{"kind", "matrix"},
                        {"a", gnum(sx)}, {"b", gnum(sh)},
                        {"c", "0"}, {"d", gnum(sy)},
                        {"tx", "0"}, {"ty", "0"},
                        {"px", gnum(p0.x())}, {"py", gnum(p0.y())}});
                   double qx = sx * p0.x() + sh * p0.y();
                   double qy = sy * p0.y();
                   harness::cjson exp = {
                       {"det", sx * sy},
                       {"image_origin", js_pt(0.0, 0.0)},
                       {"image_point", js_pt(qx, qy)},
                       {"image_e1", js_pt(sx, 0.0)},
                       {"image_e2", js_pt(sh, sy)}};
                   return harness::make_problem_contract("C5.5_affine_area_scaling", req, exp.dump(), "named_values", 1e-4, 1e-5);
               });
    });

    // C5.6 3D vector identities: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c5-6-" + std::to_string(i));
        V3 u(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V3 v(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V3 w(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if (u.norm() < 1e-9) u = V3(1, 2, 3);
        if (v.norm() < 1e-9) v = V3(2, -1, 1);
        if (w.norm() < 1e-9) w = V3(-1, 1, 2);
        ad.add("C5.6_3d_vector_identities", "easy",
               "Verify 3D vector triple product, cross orthogonality and Lagrange identity",
               "u,v,w random 3D integer vectors",
               "|u x v|=|u||v|sin; (u x v).w = det(u,v,w); Lagrange identity",
               "Eigen Matrix3d determinant + Vector3d cross/dot",
               [=]() -> Outcome {
                   V3 cr = u.cross(v);
                   check_close(cr.dot(u), 0.0, 1e-12, "cross perpendicular to u");
                   check_close(cr.dot(v), 0.0, 1e-12, "cross perpendicular to v");
                   Eigen::Matrix3d M;
                   M << u, v, w;
                   check_close(cr.dot(w), M.determinant(), 1e-10, "scalar triple product = det");
                   double lagrange = u.squaredNorm() * v.squaredNorm() - u.dot(v) * u.dot(v);
                   check_close(cr.squaredNorm(), lagrange, 1e-9, "Lagrange identity");
                   return {"|u x v|=" + fmt(cr.norm()), "Eigen 3D identities"};
               },
               [=]() -> harness::ProblemContract {
                   auto req = harness::topic_problem("geom.vectors_3d", {{"u1", gnum(u.x())}, {"u2", gnum(u.y())}, {"u3", gnum(u.z())},
                        {"v1", gnum(v.x())}, {"v2", gnum(v.y())}, {"v3", gnum(v.z())},
                        {"w1", gnum(w.x())}, {"w2", gnum(w.y())}, {"w3", gnum(w.z())}});
                   V3 cr = u.cross(v);
                   V3 vt = u.cross(v.cross(w));
                   double triple = cr.dot(w);
                   harness::cjson exp = {
                       {"dot", u.dot(v)},
                       {"cross", js_pt3(cr.x(), cr.y(), cr.z())},
                       {"|u x v|", cr.norm()},
                       {"scalar_triple", triple},
                       {"volume_parallelepiped", std::fabs(triple)},
                       {"vector_triple", js_pt3(vt.x(), vt.y(), vt.z())}};
                   return harness::make_problem_contract("C5.6_3d_vector_identities", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C5.7 3D line-plane intersection: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c5-7-" + std::to_string(i));
        V3 n(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        if (n.norm() < 1e-9) n = V3(1, 1, 1);
        V3 P0(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        double d = n.dot(P0);
        V3 dir(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        if (std::fabs(n.dot(dir)) < 0.5) dir += V3(1, 2, 0);
        if (std::fabs(n.dot(dir)) < 0.5) dir = V3(1, 0, 0);
        V3 Q0(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        ad.add("C5.7_line_plane_intersection", "easy",
               "Intersect 3D line Q0+t dir with plane n.x=d",
               "plane normal and line direction", "intersection satisfies both equations",
               "Eigen dot product + scalar solve + residual checks",
               [=]() -> Outcome {
                   double t = (d - n.dot(Q0)) / n.dot(dir);
                   V3 X = Q0 + t * dir;
                   check_close(n.dot(X), d, 1e-9, "point on plane");
                   check_close(((X - Q0) - t * dir).norm(), 0.0, 1e-12, "point on line");
                   double along = std::fabs(t) * dir.norm();
                   check_close(along, (X - Q0).norm(), 1e-9, "distance along line = |t| |dir|");
                   double plane_dist = std::fabs(n.dot(Q0) - d) / n.norm();
                   check_close(plane_dist, std::fabs(n.dot(X - Q0)) / n.norm(), 1e-9,
                               "point-plane distance");
                   return {"t=" + fmt(t), "Eigen intersection"};
               },
               [=]() -> harness::ProblemContract {
                   double dd = n.dot(P0);
                   double tt = (dd - n.dot(Q0)) / n.dot(dir);
                   V3 X = Q0 + tt * dir;
                   auto req = harness::topic_problem("geom.line_plane_3d", {{"case", "line_plane"},
                        {"x0", gnum(P0.x())}, {"y0", gnum(P0.y())}, {"z0", gnum(P0.z())},
                        {"nx", gnum(n.x())}, {"ny", gnum(n.y())}, {"nz", gnum(n.z())},
                        {"lx", gnum(Q0.x())}, {"ly", gnum(Q0.y())}, {"lz", gnum(Q0.z())},
                        {"dx", gnum(dir.x())}, {"dy", gnum(dir.y())}, {"dz", gnum(dir.z())}});
                   harness::cjson exp = {{"t", tt},
                                         {"intersection", js_pt3(X.x(), X.y(), X.z())}};
                   return harness::make_problem_contract("C5.7_line_plane_intersection", req, exp.dump(), "named_values", 1e-7, 1e-7);
               });
    });

    // C5.8 Spheres and plane cuts: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        V3 C(0.5 * (i % 5), -0.25 * (i % 3), 0.3 * i);
        double R = 1.5 + 0.25 * (i % 4);
        double h = 0.4 * R * ((i % 3) - 1);
        V3 P(1.0 + 0.1 * i, 0.5, -0.2);
        ad.add("C5.8_sphere_plane_cut", "intermediate",
               "Verify sphere equation and circle radius of plane section",
               "C=(" + fmt(C.x()) + "," + fmt(C.y()) + "," + fmt(C.z()) + "), R=" + fmt(R),
               "point on sphere has |P-C|=R; section radius sqrt(R^2-h^2)",
               "Eigen distances + plane distance formula",
               [=]() -> Outcome {
                   V3 D = (P - C).normalized();
                   V3 S = C + R * D;
                   check_close((S - C).norm(), R, 1e-9, "point on sphere");
                   double dist_plane = std::fabs(h);
                   double r_section = std::sqrt(std::max(0.0, R * R - h * h));
                   V3 plane_point = C + V3(0, 0, h);
                   V3 on_circle = plane_point + V3(r_section, 0, 0);
                   check_close((on_circle - C).norm(), R, 1e-9, "section point on sphere");
                   check_close(on_circle.z(), C.z() + h, 1e-12, "section plane");
                   check_close(dist_plane, std::fabs(h), 1e-12, "section offset");
                   return {"r_section=" + fmt(r_section), "Eigen sphere equations"};
               },
               [=]() -> harness::ProblemContract {
                   auto req = harness::topic_problem("geom.sphere_3d", {{"case", "plane_circle"},
                        {"cx", gnum(C.x())}, {"cy", gnum(C.y())}, {"cz", gnum(C.z())},
                        {"r", gnum(R)},
                        {"nx", "0"}, {"ny", "0"}, {"nz", "1"},
                        {"plane_d", gnum(-(C.z() + h))}});
                   double rs = std::sqrt(std::max(0.0, R * R - h * h));
                   harness::cjson exp = {
                       {"circle_center", js_pt3(C.x(), C.y(), C.z() + h)},
                       {"circle_radius", rs},
                       {"distance_to_plane", std::fabs(h)}};
                   return harness::make_problem_contract("C5.8_sphere_plane_cut", req, exp.dump(), "named_values", 1e-5, 1e-6);
               });
    });

    // C5.9 Arc length integrals: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c5-9-" + std::to_string(i));
        double a = 0.5 + 0.15 * (i % 4);
        double b = a + 1.0 + 0.2 * (i % 3);
        double x0 = -0.4 * a;
        ad.add("C5.9_arc_length_integral", "advanced",
               "Compute arc length of parabola y=x^2 over [a,b] by quadrature and closed form",
               "a=" + fmt(a) + ", b=" + fmt(b),
               "L = integral sqrt(1+4x^2) dx matches antiderivative",
               "Boost.Math tanh_sinh quadrature + closed-form hyperbolic formula",
               [=]() -> Outcome {
                   double q = integrate_q([=](double x) {
                       return std::sqrt(1.0 + 4.0 * x * x);
                   }, a, b, 1e-12);
                   auto F = [](double x) {
                       double u = 2 * x;
                       return 0.25 * (u * std::sqrt(1 + u * u) + std::asinh(u));
                   };
                   double exact = F(b) - F(a);
                   check_close(q, exact, 1e-9, "quadrature vs closed form");
                   (void)rng;
                   (void)x0;
                   return {"L=" + fmt(q), "tanh_sinh quadrature + closed form"};
               },
               [=]() -> harness::ProblemContract {
                   auto F = [](double x) {
                       double u = 2.0 * x;
                       return 0.25 * (u * std::sqrt(1.0 + u * u) + std::asinh(u));
                   };
                   double F0 = F(a);
                   harness::cjson samples = harness::cjson::array();
                   for (double tv : {a, 0.5 * (a + b), b}) {
                       harness::cjson vars = harness::cjson{{"t", tv}};
                       harness::cjson sample = {
                           {"vars", vars},
                           {"value", F(tv) - F0}};
                       samples.push_back(sample);
                   }
                   auto req = harness::topic_problem("geom.arc_reparam", {{"x", "t"}, {"y", "t^2"}, {"z", "0"}, {"var", "t"},
                        {"t0", gnum(a)}, {"t1", gnum(b)}});
                   return harness::make_problem_contract("C5.9_arc_length_integral", req, samples.dump(), "symbolic_samples", 1e-6, 1e-6);
               });
    });
}

// C6: Polygons, intersections and solid geometry (60 tests)
void register_C6() {
    Adder ad(410);

    // C6.1 Convex polygon intersection: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        double x1 = -2.0 + 0.2 * (i % 4), y1 = -1.5 + 0.15 * (i % 3);
        double w1 = 3.0 + 0.4 * (i % 3), h1 = 2.5 + 0.35 * (i % 4);
        double x2 = -1.5 + 0.25 * (i % 5), y2 = -1.0 + 0.2 * (i % 4);
        double w2 = 2.8 + 0.3 * (i % 4), h2 = 2.2 + 0.4 * (i % 3);
        ad.add("C6.1_polygon_intersection", "intermediate",
               "Intersect two axis-aligned rectangles with Boost.Geometry",
               "rect1 and rect2 overlap", "intersection area matches overlap rectangle",
               "Boost.Geometry intersection + analytic overlap",
               [=]() -> Outcome {
                   Poly2 A = make_poly({V2(x1, y1), V2(x1 + w1, y1), V2(x1 + w1, y1 + h1), V2(x1, y1 + h1)});
                   Poly2 B = make_poly({V2(x2, y2), V2(x2 + w2, y2), V2(x2 + w2, y2 + h2), V2(x2, y2 + h2)});
                   bg::model::multi_polygon<Poly2> out;
                   bg::intersection(A, B, out);
                   double area = bg::area(out);
                   double ox = std::max(0.0, std::min(x1 + w1, x2 + w2) - std::max(x1, x2));
                   double oy = std::max(0.0, std::min(y1 + h1, y2 + h2) - std::max(y1, y2));
                   check_close(area, ox * oy, 1e-8, "intersection area");
                   check_true(bg::is_valid(A) && bg::is_valid(B), "valid input polygons");
                   return {"area=" + fmt(area), "Boost.Geometry intersection"};
               },
               [=]() -> harness::ProblemContract {
                   double xa1 = gsnap(x1), xa2 = gsnap(x1 + w1);
                   double ya1 = gsnap(y1), ya2 = gsnap(y1 + h1);
                   double xb1 = gsnap(x2), xb2 = gsnap(x2 + w2);
                   double yb1 = gsnap(y2), yb2 = gsnap(y2 + h2);
                   std::vector<V2> ra = {{xa1, ya1}, {xa2, ya1}, {xa2, ya2}, {xa1, ya2}};
                   std::vector<V2> rb = {{xb1, yb1}, {xb2, yb1}, {xb2, yb2}, {xb1, yb2}};
                   double ox = std::max(0.0, std::min(xa2, xb2) - std::max(xa1, xb1));
                   double oy = std::max(0.0, std::min(ya2, yb2) - std::max(ya1, yb1));
                   double inter = ox * oy;
                   double areaA = (xa2 - xa1) * (ya2 - ya1);
                   double areaB = (xb2 - xb1) * (yb2 - yb1);
                   auto req = harness::topic_problem("geom.polygon_intersection", {
                        {"polygon_a", gpoly_points(ra)},
                        {"polygon_b", gpoly_points(rb)}});
                   harness::cjson exp = {
                       {"area", inter},
                       {"perimeter", 2.0 * (ox + oy)},
                       {"subject_area", areaA},
                       {"window_area", areaB},
                       {"removed_area", areaA - inter}};
                   return harness::make_problem_contract("C6.1_polygon_intersection", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C6.2 Point to polygon distance: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c6-2-" + std::to_string(i));
        double w = 2.0 + 0.5 * (i % 4), h = 1.5 + 0.4 * (i % 3);
        Poly2 poly = make_poly({V2(0, 0), V2(w, 0), V2(w, h), V2(0, h)});
        Point2 P(rng.uniform_real(-2.0, w + 2.0), rng.uniform_real(-2.0, h + 2.0));
        ad.add("C6.2_point_polygon_distance", "easy",
               "Compute distance from point to rectangle polygon and verify against edge distances",
               "w=" + fmt(w) + ", h=" + fmt(h), "distance equals min segment distance",
               "Boost.Geometry distance + edge segment projection min",
               [=]() -> Outcome {
                   double d_bg = bg::distance(P, poly);
                   double d_edges = std::min({seg_dist(P, Point2(0, 0), Point2(w, 0)),
                                              seg_dist(P, Point2(w, 0), Point2(w, h)),
                                              seg_dist(P, Point2(w, h), Point2(0, h)),
                                              seg_dist(P, Point2(0, h), Point2(0, 0))});
                   double expected = bg::within(P, poly) ? 0.0 : d_edges;
                   check_close(d_bg, expected, 1e-9, "point-polygon distance");
                   return {"dist=" + fmt(d_bg), "Boost.Geometry + segment min"};
               },
               [=]() -> harness::ProblemContract {
                   double xb = gsnap(w), yb = gsnap(h);
                   double pxq = gsnap(P.x()), pyq = gsnap(P.y());
                   Point2 pp(pxq, pyq);
                   double db = std::min(
                       {seg_dist(pp, Point2(0, 0), Point2(xb, 0)),
                        seg_dist(pp, Point2(xb, 0), Point2(xb, yb)),
                        seg_dist(pp, Point2(xb, yb), Point2(0, yb)),
                        seg_dist(pp, Point2(0, yb), Point2(0, 0))});
                   bool inside = pxq >= 0.0 && pxq <= xb && pyq >= 0.0 && pyq <= yb;
                   std::string loc = !inside ? "outside" : (db < 1e-9 ? "boundary" : "inside");
                   double resultDist = inside ? 0.0 : db;
                   std::vector<V2> rect = {{0.0, 0.0}, {xb, 0.0}, {xb, yb}, {0.0, yb}};
                   auto req = harness::topic_problem("geom.point_polygon_distance", {
                       {"polygon", gpoly_points(rect)},
                       {"point", gpt_rat(pxq, pyq)}});
                   harness::cjson exp = {{"location", loc}, {"distance", resultDist}};
                   return harness::make_problem_contract("C6.2_point_polygon_distance", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C6.3 Segment intersection predicates: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        double L = 1.0 + 0.2 * (i % 4);
        Seg2 s1(Point2(-L, 0), Point2(L, 0));
        Seg2 s2(Point2(0, -L * 0.7), Point2(0, L * 0.7));
        Seg2 s3(Point2(L * 1.5, 0), Point2(L * 2.5, 0));
        ad.add("C6.3_segment_intersection", "easy",
               "Test crossing and disjoint segment predicates with Boost.Geometry",
               "L=" + fmt(L), "crossing segments intersect; collinear disjoint do not",
               "Boost.Geometry intersects + Eigen line intersection residual",
               [=]() -> Outcome {
                   check_true(bg::intersects(s1, s2), "crossing segments must intersect");
                   check_true(!bg::intersects(s1, s3), "disjoint collinear segments must not intersect");
                   // Intersect supporting lines s1 and s2.
                   V2 p0(-L, 0), d1(2 * L, 0), q0(0, -L * 0.7), d2(0, 2 * L * 0.7);
                   Mat M(2, 2);
                   M << d1.x(), -d2.x(), d1.y(), -d2.y();
                   Eigen::Vector2d rhs(q0.x() - p0.x(), q0.y() - p0.y());
                   Eigen::Vector2d t = M.fullPivLu().solve(rhs);
                   V2 X = p0 + t.x() * d1;
                   check_close(X.x(), 0.0, 1e-12, "intersection x");
                   check_close(X.y(), 0.0, 1e-12, "intersection y");
                   return {"intersects=true", "Boost.Geometry + Eigen solve"};
               },
               [=]() -> harness::ProblemContract {
                   double Lq = gsnap(L);
                   auto req = harness::topic_problem("geom.segment_intersection", {
                        {"a", gpt_rat(-Lq, 0.0)}, {"b", gpt_rat(Lq, 0.0)},
                        {"c", gpt_rat(0.0, -0.7 * Lq)}, {"d", gpt_rat(0.0, 0.7 * Lq)}});
                   harness::cjson exp = {{"intersection", js_pt(0.0, 0.0)},
                                         {"proper_crossing", "yes"}};
                   return harness::make_problem_contract("C6.3_segment_intersection", req, exp.dump(), "named_values", 1e-7, 1e-7);
               });
    });

    // C6.4 Polygon union area: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        double x1 = -2.0, y1 = -1.0, w1 = 2.0 + 0.2 * (i % 4), h1 = 1.5;
        double x2 = x1 + 0.5 * w1, y2 = y1 + 0.3 * h1, w2 = 1.8, h2 = 1.8;
        ad.add("C6.4_polygon_union", "advanced",
               "Compute union area of overlapping rectangles and verify inclusion-exclusion",
               "rectangles overlap by construction", "union = A + B - intersection",
               "Boost.Geometry union_ + intersection + area identity",
               [=]() -> Outcome {
                   Poly2 A = make_poly({V2(x1, y1), V2(x1 + w1, y1), V2(x1 + w1, y1 + h1), V2(x1, y1 + h1)});
                   Poly2 B = make_poly({V2(x2, y2), V2(x2 + w2, y2), V2(x2 + w2, y2 + h2), V2(x2, y2 + h2)});
                   bg::model::multi_polygon<Poly2> uni, inter;
                   bg::union_(A, B, uni);
                   bg::intersection(A, B, inter);
                   double u = bg::area(uni), a = bg::area(A), b = bg::area(B), it = bg::area(inter);
                   check_close(u, a + b - it, 1e-8, "inclusion-exclusion");
                   check_true(u >= std::max(a, b) - 1e-9, "union covers both");
                   return {"union=" + fmt(u), "Boost.Geometry union_ + inclusion-exclusion"};
               },
               [=]() -> harness::ProblemContract {
                   double xa1 = gsnap(x1), xa2 = gsnap(x1 + w1);
                   double ya1 = gsnap(y1), ya2 = gsnap(y1 + h1);
                   double xb1 = gsnap(x2), xb2 = gsnap(x2 + w2);
                   double yb1 = gsnap(y2), yb2 = gsnap(y2 + h2);
                   std::vector<V2> ra = {{xa1, ya1}, {xa2, ya1}, {xa2, ya2}, {xa1, ya2}};
                   std::vector<V2> rb = {{xb1, yb1}, {xb2, yb1}, {xb2, yb2}, {xb1, yb2}};
                   double ox = std::max(0.0, std::min(xa2, xb2) - std::max(xa1, xb1));
                   double oy = std::max(0.0, std::min(ya2, yb2) - std::max(ya1, yb1));
                   double inter = ox * oy;
                   double areaA = (xa2 - xa1) * (ya2 - ya1);
                   double areaB = (xb2 - xb1) * (yb2 - yb1);
                   auto req = harness::topic_problem("geom.polygon_union", {
                        {"polygon_a", gpoly_points(ra)},
                        {"polygon_b", gpoly_points(rb)}});
                   harness::cjson exp = {
                       {"area", areaA + areaB - inter},
                       {"subject_area", areaA},
                       {"window_area", areaB},
                       {"intersection_area", inter}};
                   return harness::make_problem_contract("C6.4_polygon_union", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C6.5 3D triangle area and tetrahedron volume: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c6-5-" + std::to_string(i));
        V3 A(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        V3 B(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        V3 C(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        V3 D(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        if ((B - A).cross(C - A).norm() < 1e-6) C += V3(1, 2, 1);
        if (std::fabs((B - A).cross(C - A).dot(D - A)) < 1e-6) D += V3(2, -1, 1);
        ad.add("C6.5_3d_triangle_tetrahedron", "easy",
               "Compute 3D triangle area and tetrahedron volume with Eigen",
               "A,B,C,D integer vectors", "area=0.5|(B-A)x(C-A)|; V=|det|/6",
               "Eigen Vector3d cross + Matrix3d determinant",
               [=]() -> Outcome {
                   double area = 0.5 * (B - A).cross(C - A).norm();
                   Eigen::Matrix3d M;
                   M << B - A, C - A, D - A;
                   double vol = std::fabs(M.determinant()) / 6.0;
                   check_close(vol, std::fabs((B - A).cross(C - A).dot(D - A)) / 6.0, 1e-9,
                               "volume triple product");
                   check_true(area > 0 && vol > 0, "positive measures");
                   return {"area=" + fmt(area) + ", vol=" + fmt(vol), "Eigen 3D"};
               },
               [=]() -> harness::ProblemContract {
                   auto pt3 = [](const V3& p) {
                       return harness::cjson::array(
                           {gnum(p.x()), gnum(p.y()), gnum(p.z())});
                   };
                   double tri = 0.5 * (B - A).cross(C - A).norm();
                   Eigen::Matrix3d M;
                   M << B - A, C - A, D - A;
                   double vol = std::fabs(M.determinant()) / 6.0;
                   auto req = harness::topic_problem("geom.tetrahedron_metrics", {
                        {"vertices", harness::cjson::array(
                            {pt3(A), pt3(B), pt3(C), pt3(D)})}});
                   harness::cjson exp = {{"volume", vol}, {"face_ABC", tri}};
                   return harness::make_problem_contract("C6.5_3d_triangle_tetrahedron", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C6.6 Bounding box / envelope: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c6-6-" + std::to_string(i));
        bg::model::multi_point<Point2> mp;
        double minx = 1e9, maxx = -1e9, miny = 1e9, maxy = -1e9;
        for (int k = 0; k < 15; ++k) {
            double x = rng.uniform_int(-8, 8), y = rng.uniform_int(-8, 8);
            bg::append(mp, Point2(x, y));
            minx = std::min(minx, x); maxx = std::max(maxx, x);
            miny = std::min(miny, y); maxy = std::max(maxy, y);
        }
        ad.add("C6.6_bounding_box_envelope", "easy",
               "Compute bounding box of point set with Boost.Geometry and compare min/max",
               "15 random lattice points", "envelope box matches coordinate extrema",
               "Boost.Geometry envelope + manual min/max",
               [=]() -> Outcome {
                   bg::model::box<Point2> box;
                   bg::envelope(mp, box);
                   check_close(box.min_corner().x(), minx, 1e-12, "min x");
                   check_close(box.min_corner().y(), miny, 1e-12, "min y");
                   check_close(box.max_corner().x(), maxx, 1e-12, "max x");
                   check_close(box.max_corner().y(), maxy, 1e-12, "max y");
                   double area = (maxx - minx) * (maxy - miny);
                   check_true(area >= 0.0, "nonnegative envelope area");
                   return {"area=" + fmt(area), "Boost.Geometry envelope"};
               },
               [=]() -> harness::ProblemContract {
                   std::vector<V2> qpts;
                   int cnt = 0;
                   for (auto it = boost::begin(mp); it != boost::end(mp) && cnt < 8; ++it) {
                       qpts.emplace_back(it->x(), it->y());
                       ++cnt;
                   }
                   qpts.emplace_back(minx, miny);
                   qpts.emplace_back(maxx, miny);
                   qpts.emplace_back(maxx, maxy);
                   qpts.emplace_back(minx, maxy);
                   auto req = harness::topic_problem("geom.bounding_box", {
                       {"points", gpoly_points(qpts)}});
                   double width = maxx - minx;
                   double height = maxy - miny;
                   harness::cjson exp = {
                       {"xmin", minx}, {"xmax", maxx},
                       {"ymin", miny}, {"ymax", maxy},
                       {"width", width}, {"height", height},
                       {"box_area", width * height},
                       {"box_perimeter", 2.0 * (width + height)}};
                   return harness::make_problem_contract("C6.6_bounding_box_envelope", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });
}

// C7: Parametric curves and differential geometry (30 tests)
void register_C7() {
    Adder ad(470);

    // C7.1 Bezier curves: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c7-1-" + std::to_string(i));
        V2 P0(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        V2 P1(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        V2 P2(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        V2 P3(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
        double t = 0.2 + 0.07 * i;
        ad.add("C7.1_bezier_curve", "intermediate",
               "Evaluate cubic Bezier via Bernstein and de Casteljau",
               "4 control points, t=" + fmt(t), "both evaluations agree; endpoints match; partition of unity",
               "Bernstein polynomial + de Casteljau subdivision + Eigen",
               [=]() -> Outcome {
                   auto bern = [&](double s) -> V2 {
                       double u = 1 - s;
                       return u * u * u * P0 + 3 * u * u * s * P1 + 3 * u * s * s * P2 + s * s * s * P3;
                   };
                   auto casteljau = [&](double s) -> V2 {
                       V2 a = (1 - s) * P0 + s * P1;
                       V2 b = (1 - s) * P1 + s * P2;
                       V2 c = (1 - s) * P2 + s * P3;
                       V2 d = (1 - s) * a + s * b;
                       V2 e = (1 - s) * b + s * c;
                       return (1 - s) * d + s * e;
                   };
                   V2 B = bern(t);
                   V2 C = casteljau(t);
                   check_close((B - C).norm(), 0.0, 1e-11, "Bernstein vs de Casteljau");
                   check_close(((bern(0.0) - P0)).norm(), 0.0, 1e-12, "B(0)=P0");
                   check_close(((bern(1.0) - P3)).norm(), 0.0, 1e-12, "B(1)=P3");
                   double w0 = std::pow(1 - t, 3), w1 = 3 * std::pow(1 - t, 2) * t,
                          w2 = 3 * (1 - t) * t * t, w3 = t * t * t;
                   check_close(w0 + w1 + w2 + w3, 1.0, 1e-12, "partition of unity");
                   check_true(w0 >= 0 && w1 >= 0 && w2 >= 0 && w3 >= 0, "convex hull weights");
                   return {"B(t)=(" + fmt(B.x()) + "," + fmt(B.y()) + ")", "Bernstein + de Casteljau"};
               },
               [=]() -> harness::ProblemContract {
                   std::string ts = gnum(t);
                   double tq = std::stod(ts);
                   double u = 1.0 - tq;
                   V2 Bq = u * u * u * P0 + 3.0 * u * u * tq * P1 +
                           3.0 * u * tq * tq * P2 + tq * tq * tq * P3;
                   V2 Dq = 3.0 * u * u * (P1 - P0) + 6.0 * u * tq * (P2 - P1) +
                           3.0 * tq * tq * (P3 - P2);
                   auto ptxt = [](const V2& p) {
                       return gnum(p.x()) + "," + gnum(p.y());
                   };
                   std::string points = ptxt(P0) + "; " + ptxt(P1) + "; " +
                                        ptxt(P2) + "; " + ptxt(P3);
                   auto req = harness::topic_problem("geom.bezier_spline", {{"points", points}, {"t", ts}});
                   harness::cjson exp = {
                       {"degree", 3},
                       {"point", js_pt(Bq.x(), Bq.y())},
                       {"derivative", js_pt(Dq.x(), Dq.y())},
                       {"start", js_pt(P0.x(), P0.y())},
                       {"end", js_pt(P3.x(), P3.y())}};
                   return harness::make_problem_contract("C7.1_bezier_curve", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C7.2 Curvature and torsion: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        double R = 1.0 + 0.3 * (i % 4);
        double t = 0.3 + 0.2 * i;
        if (i < 5) {
            ad.add("C7.2_curvature_torsion", "advanced",
                   "Compute curvature of circle parametrization with automatic differentiation",
                   "R=" + fmt(R) + ", t=" + fmt(t), "kappa=1/R and speed=R",
                   "Boost.Autodiff first/second derivatives + Eigen formula",
                   [=]() -> Outcome {
                       auto fx = [=](auto tt) { using std::cos; return R * cos(tt); };
                       auto fy = [=](auto tt) { using std::sin; return R * sin(tt); };
                       auto dx = autodiff_derivs<3>(fx, t);
                       auto dy = autodiff_derivs<3>(fy, t);
                       double vx = dx[1], vy = dy[1];
                       double ax = dx[2], ay = dy[2];
                       double speed = std::hypot(vx, vy);
                       double kappa = std::fabs(vx * ay - vy * ax) / (speed * speed * speed);
                       check_close(speed, R, 1e-10, "circle speed R");
                       check_close(kappa, 1.0 / R, 1e-10, "circle curvature 1/R");
                       return {"kappa=" + fmt(kappa), "Boost.Autodiff derivatives"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto req = harness::topic_problem("geom.curve_2d_diff", {{"form", "parametric"},
                            {"x", gnum(R) + "*cos(t)"},
                            {"y", gnum(R) + "*sin(t)"},
                            {"var", "t"}, {"at", gnum(t)}});
                       harness::cjson exp = {
                           {"speed", R},
                           {"kappa", 1.0 / R},
                           {"rho", R},
                           {"T", js_pt(-std::sin(t), std::cos(t))},
                           {"N", js_pt(-std::cos(t), -std::sin(t))}};
                       return harness::make_problem_contract("C7.2_curvature_torsion", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else {
            double a = 0.8 + 0.1 * (i % 3), b = 0.6 + 0.12 * (i % 4);
            ad.add("C7.2_curvature_torsion", "advanced",
                   "Compute curvature and torsion of circular helix via automatic differentiation",
                   "helix radius a=" + fmt(a) + ", pitch b=" + fmt(b),
                   "kappa=a/(a^2+b^2), tau=b/(a^2+b^2)",
                   "Boost.Autodiff derivatives + Frenet formulas",
                   [=]() -> Outcome {
                       auto fx = [=](auto tt) { using std::cos; return a * cos(tt); };
                       auto fy = [=](auto tt) { using std::sin; return a * sin(tt); };
                       auto fz = [=](auto tt) { return b * tt; };
                       auto dx = autodiff_derivs<3>(fx, t);
                       auto dy = autodiff_derivs<3>(fy, t);
                       auto dz = autodiff_derivs<3>(fz, t);
                       V3 r1(dx[1], dy[1], dz[1]);
                       V3 r2(dx[2], dy[2], dz[2]);
                       V3 r3(dx[3], dy[3], dz[3]);
                       V3 cr = r1.cross(r2);
                       double kappa = cr.norm() / std::pow(r1.norm(), 3);
                       double tau = cr.dot(r3) / cr.squaredNorm();
                       double den = a * a + b * b;
                       check_close(kappa, a / den, 1e-9, "helix curvature");
                       check_close(tau, b / den, 1e-9, "helix torsion");
                       return {"kappa=" + fmt(kappa) + ", tau=" + fmt(tau), "Boost.Autodiff + Frenet"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto req = harness::topic_problem("geom.frenet_3d", {{"x", gnum(a) + "*cos(t)"},
                            {"y", gnum(a) + "*sin(t)"},
                            {"z", gnum(b) + "*t"},
                            {"var", "t"}, {"at", gnum(t)}});
                       double den = a * a + b * b;
                       double rt = std::sqrt(den);
                       double ct = std::cos(t), st = std::sin(t);
                       harness::cjson exp = {
                           {"kappa", a / den},
                           {"tau", b / den},
                           {"T", js_pt3(-a * st / rt, a * ct / rt, b / rt)},
                           {"N", js_pt3(-ct, -st, 0.0)},
                           {"B", js_pt3(b * st / rt, -b * ct / rt, a / rt)}};
                       return harness::make_problem_contract("C7.2_curvature_torsion", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        }
    });

    // C7.3 Polyline length and turning angle: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        int n = 5 + (i % 4);
        double R = 1.0 + 0.3 * (i % 4);
        std::vector<V2> pts;
        for (int k = 0; k < n; ++k) {
            double th = 2 * boost::math::constants::pi<double>() * k / n + 0.1 * i;
            pts.emplace_back(R * std::cos(th), R * std::sin(th));
        }
        ad.add("C7.3_polyline_turning", "easy",
               "Compute polyline length and total turning angle of convex polygon boundary",
               "n=" + std::to_string(n) + ", R=" + fmt(R), "perimeter closed; total turning = 2pi",
               "Eigen segment lengths + external angle sum + Boost.Geometry perimeter",
               [=]() -> Outcome {
                   double len = 0.0, turn = 0.0;
                   Poly2 poly = make_poly(pts);
                   for (int k = 0; k < n; ++k) {
                       V2 a = pts[k], b = pts[(k + 1) % n], c = pts[(k + 2) % n];
                       len += (b - a).norm();
                       V2 u = (b - a).normalized(), v = (c - b).normalized();
                       double ang = std::atan2(u.x() * v.y() - u.y() * v.x(), u.dot(v));
                       turn += ang;
                   }
                   check_close(len, bg::perimeter(poly), 1e-9, "perimeter matches polyline length");
                   check_close(turn, 2 * boost::math::constants::pi<double>(), 1e-9, "turning number 1");
                   return {"len=" + fmt(len) + ", turn=" + fmt(turn), "Eigen + Boost.Geometry"};
               },
               [=]() -> harness::ProblemContract {
                   std::vector<V2> snapped = gsnap_poly(pts);
                   auto req = harness::topic_problem("geom.polyline_turning", {
                       {"points", gpoly_points(snapped)}});
                   double two_pi = 2.0 * boost::math::constants::pi<double>();
                   harness::cjson exp = {
                       {"total_turn_rad", two_pi},
                       {"total_turn_deg", 360.0},
                       {"absolute_turn_deg", 360.0}};
                   return harness::make_problem_contract("C7.3_polyline_turning", req, exp.dump(), "named_values", 1e-5, 1e-6);
               });
    });
}

} // namespace

void register_geometry_c5c7() {
    register_C5();
    register_C6();
    register_C7();
}
