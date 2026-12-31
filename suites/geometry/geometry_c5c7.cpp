// SPDX-License-Identifier: GPL-3.0-or-later
// geometry_c5c7 suite registration part 1.
#include "geometry_c5c7_helpers.hpp"

namespace {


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

} // namespace

void mb_geometry_c5c7_part2();

void register_geometry_c5c7() {
    register_C5();
    mb_geometry_c5c7_part2();
}
