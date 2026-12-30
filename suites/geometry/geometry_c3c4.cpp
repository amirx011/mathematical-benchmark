// SPDX-License-Identifier: GPL-3.0-or-later
#include "geo_common.hpp"

using namespace geo;

namespace {

V2 circumcenter(const V2& A, const V2& B, const V2& C) {
    Mat M(2, 2);
    Eigen::Vector2d rhs;
    M << 2 * (B - A).x(), 2 * (B - A).y(),
         2 * (C - A).x(), 2 * (C - A).y();
    rhs << B.squaredNorm() - A.squaredNorm(), C.squaredNorm() - A.squaredNorm();
    return M.fullPivLu().solve(rhs);
}

// C3: Triangles (70 tests)
void register_C3() {
    Adder ad(190);

    // C3.1 Circumcenter and law of sines: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c3-1-" + std::to_string(i));
        V2 A(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 B(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 C(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if (std::fabs((B - A).x() * (C - A).y() - (B - A).y() * (C - A).x()) < 0.5) C += V2(3, 2);
        ad.add("C3.1_circumcenter_law_of_sines", "intermediate",
               "Compute circumcenter/radius and verify extended law of sines",
               "A=(" + fmt(A.x()) + "," + fmt(A.y()) + "), B, C",
               "a/sin A = 2R", "Eigen 2x2 solve + Boost.Geometry side lengths + trig",
               [=]() -> Outcome {
                   V2 O = circumcenter(A, B, C);
                   double R = (O - A).norm();
                   check_close((O - B).norm(), R, 1e-9, "OB=R");
                   check_close((O - C).norm(), R, 1e-9, "OC=R");
                   double a = bg_dist(to_p(B), to_p(C));
                   double b = bg_dist(to_p(C), to_p(A));
                   double c = bg_dist(to_p(A), to_p(B));
                   double Aang = std::acos(std::clamp((b * b + c * c - a * a) / (2 * b * c), -1.0, 1.0));
                   double Bang = std::acos(std::clamp((a * a + c * c - b * b) / (2 * a * c), -1.0, 1.0));
                   double Cang = std::acos(std::clamp((a * a + b * b - c * c) / (2 * a * b), -1.0, 1.0));
                   check_close(a / std::sin(Aang), 2 * R, 1e-8, "a/sin A = 2R");
                   check_close(b / std::sin(Bang), 2 * R, 1e-8, "b/sin B = 2R");
                   check_close(c / std::sin(Cang), 2 * R, 1e-8, "c/sin C = 2R");
                   return {"R=" + fmt(R), "Eigen solve + law of sines"};
               },
               [=]() -> harness::ProblemContract {
                   V2 O = circumcenter(A, B, C);
                   double R = (O - A).norm();
                   auto req = harness::topic_problem("geom.circumcenter", {
                        {"vertices", harness::cjson::array(
                            {gpt(A.x(), A.y()), gpt(B.x(), B.y()), gpt(C.x(), C.y())})}});
                   harness::cjson exp = {{"O", js_pt(O.x(), O.y())}, {"R", R}};
                   return harness::make_problem_contract("C3.1_circumcenter_law_of_sines", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C3.2 Incenter and inradius: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c3-2-" + std::to_string(i));
        V2 A(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 B(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 C(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if (std::fabs((B - A).x() * (C - A).y() - (B - A).y() * (C - A).x()) < 0.5) C += V2(2, 3);
        ad.add("C3.2_incenter_inradius", "intermediate",
               "Compute incenter and inradius of triangle and verify tangent distance",
               "A=(" + fmt(A.x()) + "," + fmt(A.y()) + "), B, C",
               "incenter weighted by side lengths; incircle tangent to all sides",
               "Eigen barycentric formula + point-line distance checks",
               [=]() -> Outcome {
                   double a = (C - B).norm(), b = (C - A).norm(), c = (B - A).norm();
                   double per = a + b + c;
                   V2 I = (a * A + b * B + c * C) / per;
                   double s = per / 2.0;
                   double area = 0.5 * std::fabs((B - A).x() * (C - A).y() -
                                                 (B - A).y() * (C - A).x());
                   double r = area / s;
                   auto dist_line = [](const V2& P, const V2& U, const V2& V) {
                       V2 d = V - U;
                       return std::fabs(d.x() * (P - U).y() - d.y() * (P - U).x()) / d.norm();
                   };
                   check_close(dist_line(I, A, B), r, 1e-9, "distance to AB");
                   check_close(dist_line(I, B, C), r, 1e-9, "distance to BC");
                   check_close(dist_line(I, C, A), r, 1e-9, "distance to CA");
                   return {"I=(" + fmt(I.x()) + "," + fmt(I.y()) + "), r=" + fmt(r),
                           "barycentric incenter + side distances"};
               },
               [=]() -> harness::ProblemContract {
                   double a = (C - B).norm(), b = (C - A).norm(), c = (B - A).norm();
                   V2 I = (a * A + b * B + c * C) / (a + b + c);
                   double s = (a + b + c) / 2.0;
                   double area = 0.5 * std::fabs((B - A).x() * (C - A).y() -
                                                 (B - A).y() * (C - A).x());
                   double r = area / s;
                   auto req = harness::topic_problem("geom.incenter", {
                        {"vertices", harness::cjson::array(
                            {gpt(A.x(), A.y()), gpt(B.x(), B.y()), gpt(C.x(), C.y())})}});
                   harness::cjson exp = {{"I", js_pt(I.x(), I.y())}, {"r", r}};
                   return harness::make_problem_contract("C3.2_incenter_inradius", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C3.3 Orthocenter: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c3-3-" + std::to_string(i));
        V2 A(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 B(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 C(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if (std::fabs((B - A).x() * (C - A).y() - (B - A).y() * (C - A).x()) < 0.5) C += V2(1, 4);
        ad.add("C3.3_orthocenter", "intermediate",
               "Find triangle orthocenter by intersecting altitudes",
               "A,B,C", "altitudes concurrent at H",
               "Eigen altitude line system + perpendicularity checks",
               [=]() -> Outcome {
                   // Altitude from B perpendicular to AC, altitude from C perpendicular to AB.
                   V2 dAC = C - A, dAB = B - A;
                   Mat M(2, 2);
                   M << dAC.x(), dAC.y(), dAB.x(), dAB.y();
                   Eigen::Vector2d rhs(dAC.dot(B), dAB.dot(C));
                   V2 H = M.fullPivLu().solve(rhs);
                   check_close((H - B).dot(C - A), 0.0, 1e-9, "BH perpendicular AC");
                   check_close((H - C).dot(B - A), 0.0, 1e-9, "CH perpendicular AB");
                   check_close((H - A).dot(C - B), 0.0, 1e-9, "AH perpendicular BC");
                   V2 O = circumcenter(A, B, C);
                   V2 H2 = A + B + C - 2 * O;
                   check_close((H - H2).norm(), 0.0, 1e-8, "H=A+B+C-2O");
                   return {"H=(" + fmt(H.x()) + "," + fmt(H.y()) + ")", "Eigen altitude system"};
               },
               [=]() -> harness::ProblemContract {
                   V2 dAC = C - A, dAB = B - A;
                   Mat M(2, 2);
                   M << dAC.x(), dAC.y(), dAB.x(), dAB.y();
                   Eigen::Vector2d rhs(dAC.dot(B), dAB.dot(C));
                   V2 H = M.fullPivLu().solve(rhs);
                   auto req = harness::topic_problem("geom.orthocenter", {
                        {"vertices", harness::cjson::array(
                            {gpt(A.x(), A.y()), gpt(B.x(), B.y()), gpt(C.x(), C.y())})}});
                   harness::cjson exp = {{"H", js_pt(H.x(), H.y())}};
                   return harness::make_problem_contract("C3.3_orthocenter", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C3.4 Centroid and Euler line: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c3-4-" + std::to_string(i));
        V2 A(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 B(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 C(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if (std::fabs((B - A).x() * (C - A).y() - (B - A).y() * (C - A).x()) < 0.5) C += V2(4, 1);
        ad.add("C3.4_centroid_euler_line", "intermediate",
               "Verify centroid divides Euler line in 2:1 ratio",
               "A,B,C", "HG = 2 GO and O,G,H collinear",
               "Eigen centroid/circumcenter/orthocenter + vector ratio checks",
               [=]() -> Outcome {
                   V2 G = (A + B + C) / 3.0;
                   V2 O = circumcenter(A, B, C);
                   V2 H = A + B + C - 2 * O;
                   check_close((H - G).norm(), 2 * (G - O).norm(), 1e-8, "HG = 2 GO");
                   double cross = (H - O).x() * (G - O).y() - (H - O).y() * (G - O).x();
                   check_close(cross, 0.0, 1e-8, "Euler line collinearity");
                   check_close((G - (A + B + C) / 3.0).norm(), 0.0, 1e-12, "centroid formula");
                   return {"G=(" + fmt(G.x()) + "," + fmt(G.y()) + ")", "Euler line ratio + collinearity"};
               },
               [=]() -> harness::ProblemContract {
                   V2 G = (A + B + C) / 3.0;
                   V2 O = circumcenter(A, B, C);
                   V2 H = A + B + C - 2 * O;
                   auto req = harness::topic_problem("geom.euler_line", {
                        {"vertices", harness::cjson::array(
                            {gpt(A.x(), A.y()), gpt(B.x(), B.y()), gpt(C.x(), C.y())})}});
                   harness::cjson exp = {{"G", js_pt(G.x(), G.y())},
                                         {"O", js_pt(O.x(), O.y())},
                                         {"H", js_pt(H.x(), H.y())}};
                   return harness::make_problem_contract("C3.4_centroid_euler_line", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C3.5 Law of cosines and angle consistency: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c3-5-" + std::to_string(i));
        V2 A(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 B(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 C(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if (std::fabs((B - A).x() * (C - A).y() - (B - A).y() * (C - A).x()) < 0.5) C += V2(2, 2);
        ad.add("C3.5_law_of_cosines", "easy",
               "Verify law of cosines against measured side lengths",
               "A,B,C", "c^2=a^2+b^2-2ab cos C",
               "Eigen dot product angle + Boost.Geometry distances",
               [=]() -> Outcome {
                   double a = (B - C).norm(), b = (A - C).norm(), c = (A - B).norm();
                   V2 u = A - C, v = B - C;
                   double cosC = u.dot(v) / (u.norm() * v.norm());
                   check_close(c * c, a * a + b * b - 2 * a * b * cosC, 1e-9, "law of cosines");
                   double angC = std::acos(std::clamp(cosC, -1.0, 1.0));
                   check_true(angC > 0 && angC < boost::math::constants::pi<double>(), "angle range");
                   return {"C angle=" + fmt(angC), "dot angle + cosine law"};
               },
               [=]() -> harness::ProblemContract {
                   double sa = (B - C).norm(), sb = (C - A).norm(), sc = (A - B).norm();
                   double area = 0.5 * std::fabs((B - A).x() * (C - A).y() -
                                                 (B - A).y() * (C - A).x());
                   double Cdeg = std::acos(std::clamp(
                                      (sa * sa + sb * sb - sc * sc) / (2 * sa * sb),
                                      -1.0, 1.0)) * 180.0 /
                                 boost::math::constants::pi<double>();
                   auto req = harness::topic_problem("geom.triangle_solve", {
                        {"a", "sqrt(" + std::to_string(std::llround((B - C).squaredNorm())) + ")"},
                        {"b", "sqrt(" + std::to_string(std::llround((C - A).squaredNorm())) + ")"},
                        {"c", "sqrt(" + std::to_string(std::llround((A - B).squaredNorm())) + ")"}});
                   harness::cjson exp = {{"C", Cdeg}, {"area", area}};
                   return harness::make_problem_contract("C3.5_law_of_cosines", req, exp.dump(), "named_values", 0.06, 1e-5);
               });
    });

    // C3.6 Triangle classification: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c3-6-" + std::to_string(i));
        V2 A(0, 0);
        if (i % 3 == 0) {
            A = V2(0, 0);
            int b = rng.uniform_int(1, 4);
            // right triangle legs b and 3
            V2 B(b, 0), C(0, 3);
            ad.add("C3.6_triangle_classification", "easy",
                   "Classify right triangle using side squares and dot products",
                   "legs " + std::to_string(b) + ",3", "right triangle",
                   "Eigen squared lengths + dot product zero check",
                   [=]() -> Outcome {
                       V2 u = C - A, v = B - A;
                       check_close(u.dot(v), 0.0, 1e-12, "right angle dot product");
                       double a2 = (B - C).squaredNorm(), b2 = (A - C).squaredNorm(), c2 = (A - B).squaredNorm();
                       check_close(a2, b2 + c2, 1e-12, "Pythagorean theorem");
                       return {"right at A", "dot product + Pythagoras"};
                   },
                   [=]() -> harness::ProblemContract {
                       double sa2 = (B - C).norm(), sb2 = (C - A).norm(), sc2 = (A - B).norm();
                       auto ang = [&](double opp, double x, double y) {
                           return std::acos(std::clamp((x * x + y * y - opp * opp) /
                                                           (2 * x * y), -1.0, 1.0)) *
                                  180.0 / boost::math::constants::pi<double>();
                       };
                       double area = 0.5 * std::fabs(b * 3.0);
                       auto req = harness::topic_problem("geom.triangle_solve", {
                            {"a", gsqrt_rat((B - C).squaredNorm())},
                            {"b", gsqrt_rat((C - A).squaredNorm())},
                            {"c", gsqrt_rat((A - B).squaredNorm())}});
                       harness::cjson exp = {{"A", ang(sa2, sb2, sc2)},
                                             {"B", ang(sb2, sa2, sc2)},
                                             {"C", ang(sc2, sa2, sb2)},
                                             {"area", area}};
                       return harness::make_problem_contract("C3.6_triangle_classification", req, exp.dump(), "named_values", 0.06, 1e-5);
                   });
        } else if (i % 3 == 1) {
            double s = 2.0 + 0.5 * (i % 4);
            V2 B(s * 0.9, 0), C(s * 0.3, s * 0.8);
            ad.add("C3.6_triangle_classification", "easy",
                   "Classify acute triangle via largest side squared inequality",
                   "acute constructed triangle", "all angles acute",
                   "Eigen squared side lengths + dot products",
                   [=]() -> Outcome {
                       double a2 = (B - C).squaredNorm(), b2 = (A - C).squaredNorm(), c2 = (A - B).squaredNorm();
                       double mx = std::max({a2, b2, c2}), sum = a2 + b2 + c2;
                       check_true(2 * mx < sum, "acute condition");
                       check_true((B - A).dot(C - A) > 0, "angle A acute");
                       return {"acute", "squared side inequality"};
                   },
                   [=]() -> harness::ProblemContract {
                       double sa2 = (B - C).norm(), sb2 = (C - A).norm(), sc2 = (A - B).norm();
                       auto ang = [&](double opp, double x, double y) {
                           return std::acos(std::clamp((x * x + y * y - opp * opp) /
                                                           (2 * x * y), -1.0, 1.0)) *
                                  180.0 / boost::math::constants::pi<double>();
                       };
                       double area = 0.5 * std::fabs(B.x() * C.y() - B.y() * C.x());
                       auto req = harness::topic_problem("geom.triangle_solve", {
                            {"a", gsqrt_rat((B - C).squaredNorm())},
                            {"b", gsqrt_rat((C - A).squaredNorm())},
                            {"c", gsqrt_rat((A - B).squaredNorm())}});
                       harness::cjson exp = {{"A", ang(sa2, sb2, sc2)},
                                             {"B", ang(sb2, sa2, sc2)},
                                             {"C", ang(sc2, sa2, sb2)},
                                             {"area", area}};
                       return harness::make_problem_contract("C3.6_triangle_classification", req, exp.dump(), "named_values", 0.06, 1e-5);
                   });
        } else {
            double s = 2.0 + 0.4 * (i % 4);
            V2 B(s, 0), C(-0.5 * s, 0.6 * s);
            ad.add("C3.6_triangle_classification", "easy",
                   "Classify obtuse triangle via largest side squared inequality",
                   "obtuse constructed triangle", "one angle obtuse",
                   "Eigen squared side lengths + dot products",
                   [=]() -> Outcome {
                       double a2 = (B - C).squaredNorm(), b2 = (A - C).squaredNorm(), c2 = (A - B).squaredNorm();
                       double mx = std::max({a2, b2, c2}), sum = a2 + b2 + c2;
                       check_true(2 * mx > sum, "obtuse condition");
                       return {"obtuse", "squared side inequality"};
                   },
                   [=]() -> harness::ProblemContract {
                       double sa2 = (B - C).norm(), sb2 = (C - A).norm(), sc2 = (A - B).norm();
                       auto ang = [&](double opp, double x, double y) {
                           return std::acos(std::clamp((x * x + y * y - opp * opp) /
                                                           (2 * x * y), -1.0, 1.0)) *
                                  180.0 / boost::math::constants::pi<double>();
                       };
                       double area = 0.5 * std::fabs(B.x() * C.y() - B.y() * C.x());
                       auto req = harness::topic_problem("geom.triangle_solve", {
                            {"a", gsqrt_rat((B - C).squaredNorm())},
                            {"b", gsqrt_rat((C - A).squaredNorm())},
                            {"c", gsqrt_rat((A - B).squaredNorm())}});
                       harness::cjson exp = {{"A", ang(sa2, sb2, sc2)},
                                             {"B", ang(sb2, sa2, sc2)},
                                             {"C", ang(sc2, sa2, sb2)},
                                             {"area", area}};
                       return harness::make_problem_contract("C3.6_triangle_classification", req, exp.dump(), "named_values", 0.06, 1e-5);
                   });
        }
    });

    // C3.7 Area by base/height and triangle inequality: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c3-7-" + std::to_string(i));
        V2 A(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 B(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 C(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if ((B - A).norm() < 0.5) B += V2(2, 1);
        if (std::fabs((B - A).x() * (C - A).y() - (B - A).y() * (C - A).x()) < 0.5)
            C = A + V2(-(B - A).y(), (B - A).x());
        ad.add("C3.7_area_height_triangle_inequality", "easy",
               "Verify area = 0.5 base*height and triangle inequalities",
               "A,B,C", "height from C to AB; strict triangle inequality",
               "Eigen point-line distance + Boost.Geometry areas/distances",
               [=]() -> Outcome {
                   double base = (B - A).norm();
                   V2 d = B - A;
                   double height = std::fabs(d.x() * (C - A).y() - d.y() * (C - A).x()) / base;
                   double area = bg::area(make_poly({A, B, C}));
                   check_close(area, 0.5 * base * height, 1e-9, "base*height/2");
                   double a = bg_dist(to_p(B), to_p(C));
                   double b = bg_dist(to_p(C), to_p(A));
                   double c = bg_dist(to_p(A), to_p(B));
                   check_true(a + b > c && a + c > b && b + c > a, "strict triangle inequality");
                   return {"area=" + fmt(area) + ", height=" + fmt(height),
                           "Boost.Geometry area + Eigen height + inequalities"};
               },
               [=]() -> harness::ProblemContract {
                   double area = 0.5 * std::fabs((B - A).x() * (C - A).y() -
                                                 (B - A).y() * (C - A).x());
                   double sa = (B - C).norm(), sb = (C - A).norm(), sc = (A - B).norm();
                   auto req = harness::topic_problem("geom.triangle_solve", {
                        {"a", "sqrt(" + std::to_string(std::llround((B - C).squaredNorm())) + ")"},
                        {"b", "sqrt(" + std::to_string(std::llround((C - A).squaredNorm())) + ")"},
                        {"c", "sqrt(" + std::to_string(std::llround((A - B).squaredNorm())) + ")"}});
                   harness::cjson exp = {{"area", area}, {"perimeter", sa + sb + sc}};
                   return harness::make_problem_contract("C3.7_area_height_triangle_inequality", req, exp.dump(), "named_values", 1e-5, 1e-5);
               });
    });
}

// C4: Polygons (60 tests)
void register_C4() {
    Adder ad(260);

    // C4.1 Convex polygon area and perimeter: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        int n = 5 + (i % 4);
        double rx = 1.5 + 0.3 * (i % 3), ry = 1.0 + 0.25 * (i % 4);
        std::vector<V2> pts;
        for (int k = 0; k < n; ++k) {
            double th = 2 * boost::math::constants::pi<double>() * k / n + 0.1 * i;
            pts.emplace_back(rx * std::cos(th), ry * std::sin(th));
        }
        ad.add("C4.1_polygon_area_perimeter", "easy",
               "Compute convex polygon area and perimeter with Boost.Geometry",
               "n=" + std::to_string(n) + ", rx=" + fmt(rx) + ", ry=" + fmt(ry),
               "Boost.Geometry area/perimeter match triangle fan and edge sums",
               "Boost.Geometry area/perimeter + Eigen triangle fan cross-check",
               [=]() -> Outcome {
                   Poly2 poly = make_poly(pts);
                   double area_bg = bg::area(poly);
                   double per_bg = bg::perimeter(poly);
                   double area_fan = 0, per = 0;
                   for (int k = 0; k < n; ++k) {
                       const V2& p = pts[k];
                       const V2& q = pts[(k + 1) % n];
                       area_fan += 0.5 * std::fabs(p.x() * q.y() - p.y() * q.x());
                       per += (q - p).norm();
                   }
                   check_close(area_bg, area_fan, 1e-8, "area fan");
                   check_close(per_bg, per, 1e-9, "perimeter edge sum");
                   return {"area=" + fmt(area_bg) + ", perim=" + fmt(per_bg),
                           "Boost.Geometry + fan/edge cross-check"};
               },
               [=]() -> harness::ProblemContract {
                   std::vector<V2> snapped = gsnap_poly(pts);
                   auto req = harness::topic_problem("geom.polygon_metrics", {
                        {"polygon", gpoly_points(snapped)}});
                   double area = 0.0, per = 0.0;
                   V2 cent;
                   gpoly_metrics(snapped, area, per, cent);
                   harness::cjson exp = {{"area", area}, {"perimeter", per},
                                         {"convex", "yes"}};
                   return harness::make_problem_contract("C4.1_polygon_area_perimeter", req, exp.dump(), "named_values", 1e-4, 1e-4);
               });
    });

    // C4.2 Convex hull: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c4-2-" + std::to_string(i));
        bg::model::multi_point<Point2> mp;
        for (int k = 0; k < 18; ++k) {
            double x = rng.uniform_int(-5, 5), y = rng.uniform_int(-5, 5);
            bg::append(mp, Point2(x, y));
        }
        // Add guaranteed extreme points.
        bg::append(mp, Point2(-6, -6));
        bg::append(mp, Point2(6, -6));
        bg::append(mp, Point2(6, 6));
        bg::append(mp, Point2(-6, 6));
        ad.add("C4.2_convex_hull", "intermediate",
               "Compute convex hull with Boost.Geometry and validate containment",
               "18 random lattice points + bounding square corners",
               "valid convex hull containing all points",
               "Boost.Geometry convex_hull + is_valid + covered_by checks",
               [=]() -> Outcome {
                   Poly2 hull;
                   bg::convex_hull(mp, hull);
                   check_true(bg::is_valid(hull), "hull valid");
                   double area = bg::area(hull);
                   check_true(area > 100.0 && area <= 144.0 + 1e-9, "hull area range");
                   double per = bg::perimeter(hull);
                   check_true(per > 0.0, "positive perimeter");
                   for (const auto& p : mp) {
                       check_true(bg::covered_by(p, hull), "input point not covered by hull");
                   }
                   return {"vertices=" + std::to_string(hull.outer().size() - 1) +
                           ", area=" + fmt(area), "Boost.Geometry convex_hull"};
               },
               [=]() -> harness::ProblemContract {
                   std::vector<V2> hull_pts;
                   for (const auto& p : mp) hull_pts.emplace_back(p.x(), p.y());
                   Poly2 expected_hull;
                   bg::convex_hull(mp, expected_hull);
                   double area = bg::area(expected_hull);
                   double per = bg::perimeter(expected_hull);
                   auto req = harness::topic_problem("geom.convex_hull", {
                        {"points", gpoly_points(hull_pts)}});
                   harness::cjson exp = {{"hull_area", area}, {"hull_perimeter", per}};
                   return harness::make_problem_contract("C4.2_convex_hull", req, exp.dump(), "named_values", 1e-4, 1e-4);
               });
    });

    // C4.3 Point in convex polygon: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        int n = 4 + (i % 4);
        double R = 2.0 + 0.5 * (i % 3);
        double ang0 = 0.2 * i;
        std::vector<V2> pts;
        for (int k = 0; k < n; ++k) {
            double th = ang0 + 2 * boost::math::constants::pi<double>() * k / n;
            pts.emplace_back(R * std::cos(th) + 1.0, R * std::sin(th) - 0.5);
        }
        Poly2 poly = make_poly(pts);
        V2 center(1.0, -0.5);
        V2 inside = center + 0.2 * (pts[0] - center);
        V2 outside = center + 2.5 * R * V2(std::cos(ang0 + 0.4), std::sin(ang0 + 0.4));
        ad.add("C4.3_point_in_polygon", "easy",
               "Test point-in-polygon membership with Boost.Geometry within",
               "convex " + std::to_string(n) + "-gon, R=" + fmt(R),
               "inside point true, outside point false",
               "Boost.Geometry within + centroid/vertex distance sanity checks",
               [=]() -> Outcome {
                   bool in = bg::within(to_p(inside), poly);
                   bool out = bg::within(to_p(outside), poly);
                   check_true(in, "inside point not within polygon");
                   check_true(!out, "outside point reported within polygon");
                   check_true(bg::within(to_p(center), poly), "center within convex polygon");
                   return {"inside=true, outside=false", "Boost.Geometry within"};
               },
               [=]() -> harness::ProblemContract {
                   std::vector<V2> snapped = gsnap_poly(pts, 100);
                   V2 outq(gsnap(outside.x(), 100), gsnap(outside.y(), 100));
                   auto req = harness::topic_problem("geom.point_polygon_distance", {
                        {"polygon", gpoly_points(snapped, 100)},
                        {"point", gpt_rat(outq.x(), outq.y(), 100)}});
                   double best = std::numeric_limits<double>::max();
                   for (int k = 0; k < n; ++k) {
                       V2 a = snapped[k], b = snapped[(k + 1) % n], d = b - a;
                       double u = std::clamp((outq - a).dot(d) / d.squaredNorm(), 0.0, 1.0);
                       best = std::min(best, (outq - (a + u * d)).norm());
                   }
                   harness::cjson exp = {{"location", "outside"}, {"distance", best}};
                   return harness::make_problem_contract("C4.3_point_in_polygon", req, exp.dump(), "named_values", 1e-4, 1e-4);
               });
    });

    // C4.4 Regular polygon metrics: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        int n = 5 + (i % 5);
        double R = 1.0 + 0.4 * (i % 4);
        std::vector<V2> pts;
        for (int k = 0; k < n; ++k) {
            double th = 2 * boost::math::constants::pi<double>() * k / n;
            pts.emplace_back(R * std::cos(th), R * std::sin(th));
        }
        ad.add("C4.4_regular_polygon_metrics", "easy",
               "Compute regular polygon area, perimeter and apothem",
               "n=" + std::to_string(n) + ", R=" + fmt(R),
               "area/perimeter match closed-form regular polygon formulas",
               "Boost.Geometry area/perimeter + trig formula + apothem check",
               [=]() -> Outcome {
                   Poly2 poly = make_poly(pts);
                   double area = bg::area(poly);
                   double per = bg::perimeter(poly);
                   double side = 2 * R * std::sin(boost::math::constants::pi<double>() / n);
                   double expected_area = 0.5 * n * R * R * std::sin(2 * boost::math::constants::pi<double>() / n);
                   check_close(area, expected_area, 1e-8, "regular area formula");
                   check_close(per, n * side, 1e-9, "regular perimeter formula");
                   double apothem = (pts[0] + pts[1]).norm() / 2.0;
                   check_close(apothem, R * std::cos(boost::math::constants::pi<double>() / n), 1e-9,
                               "apothem");
                   return {"area=" + fmt(area) + ", perim=" + fmt(per), "Boost.Geometry + trig"};
               },
               [=]() -> harness::ProblemContract {
                   std::vector<V2> snapped = gsnap_poly(pts);
                   auto req = harness::topic_problem("geom.polygon_metrics", {
                        {"polygon", gpoly_points(snapped)}});
                   double area = 0.0, per = 0.0;
                   V2 cent;
                   gpoly_metrics(snapped, area, per, cent);
                   harness::cjson exp = {{"area", area}, {"perimeter", per},
                                         {"centroid", js_pt(cent.x(), cent.y())},
                                         {"convex", "yes"}};
                   return harness::make_problem_contract("C4.4_regular_polygon_metrics", req, exp.dump(), "named_values", 1e-4, 1e-4);
               });
    });

    // C4.5 Polygon centroid: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        int n = 4 + (i % 5);
        double R = 1.5 + 0.3 * (i % 4);
        V2 shift(1.0 * (i % 3), -0.5 * (i % 4));
        std::vector<V2> pts;
        for (int k = 0; k < n; ++k) {
            double th = 0.1 * i + 2 * boost::math::constants::pi<double>() * k / n;
            pts.push_back(V2(R * std::cos(th), R * std::sin(th)) + shift);
        }
        ad.add("C4.5_polygon_centroid", "intermediate",
               "Compute polygon centroid via Boost.Geometry and compare with symmetry center",
               "regular " + std::to_string(n) + "-gon translated", "centroid equals shift center",
               "Boost.Geometry centroid + vertex average cross-check",
               [=]() -> Outcome {
                   Poly2 poly = make_poly(pts);
                   Point2 c;
                   bg::centroid(poly, c);
                   check_close(c.x(), shift.x(), 1e-9, "centroid x");
                   check_close(c.y(), shift.y(), 1e-9, "centroid y");
                   V2 avg(0, 0);
                   for (const auto& p : pts) avg += p;
                   avg /= static_cast<double>(n);
                   check_close(avg.x(), shift.x(), 1e-9, "vertex average x");
                   return {"centroid=(" + fmt(c.x()) + "," + fmt(c.y()) + ")", "Boost.Geometry centroid"};
               },
               [=]() -> harness::ProblemContract {
                   std::vector<V2> snapped = gsnap_poly(pts);
                   auto req = harness::topic_problem("geom.polygon_metrics", {
                        {"polygon", gpoly_points(snapped)}});
                   double area = 0.0, per = 0.0;
                   V2 cent;
                   gpoly_metrics(snapped, area, per, cent);
                   harness::cjson exp = {{"area", area},
                                         {"centroid", js_pt(cent.x(), cent.y())}};
                   return harness::make_problem_contract("C4.5_polygon_centroid", req, exp.dump(), "named_values", 1e-4, 1e-4);
               });
    });

    // C4.6 Polygon rotation/translation invariants: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        int n = 5 + (i % 4);
        double R = 1.2 + 0.35 * (i % 4);
        double th = 0.25 + 0.17 * i;
        V2 trans(1.2 * (i % 3) - 1.0, 0.7 * (i % 4) - 1.0);
        std::vector<V2> pts, moved;
        for (int k = 0; k < n; ++k) {
            double a = 2 * boost::math::constants::pi<double>() * k / n;
            V2 p(R * std::cos(a), R * std::sin(a));
            pts.push_back(p);
            moved.push_back(rotate2(p, th) + trans);
        }
        ad.add("C4.6_polygon_transform_invariants", "intermediate",
               "Verify polygon area/perimeter invariant under Eigen rotation and translation",
               "n=" + std::to_string(n) + ", angle=" + fmt(th),
               "area and perimeter preserved; centroid translates",
               "Eigen Rotation2D + Boost.Geometry area/perimeter/centroid",
               [=]() -> Outcome {
                   Poly2 p0 = make_poly(pts), p1 = make_poly(moved);
                   check_close(bg::area(p1), bg::area(p0), 1e-8, "area invariant");
                   check_close(bg::perimeter(p1), bg::perimeter(p0), 1e-8, "perimeter invariant");
                   Point2 c0, c1;
                   bg::centroid(p0, c0);
                   bg::centroid(p1, c1);
                   V2 exp_c = rotate2(V2(c0.x(), c0.y()), th) + trans;
                   check_close(c1.x(), exp_c.x(), 1e-8, "centroid x transform");
                   check_close(c1.y(), exp_c.y(), 1e-8, "centroid y transform");
                   return {"area=" + fmt(bg::area(p1)), "Eigen rotation + Boost.Geometry invariants"};
               },
               [=]() -> harness::ProblemContract {
                   std::vector<V2> snapped = gsnap_poly(moved);
                   auto req = harness::topic_problem("geom.polygon_metrics", {
                        {"polygon", gpoly_points(snapped)}});
                   double area = 0.0, per = 0.0;
                   V2 cent;
                   gpoly_metrics(snapped, area, per, cent);
                   harness::cjson exp = {{"area", area}, {"perimeter", per},
                                         {"centroid", js_pt(cent.x(), cent.y())}};
                   return harness::make_problem_contract("C4.6_polygon_transform_invariants", req, exp.dump(), "named_values", 1e-4, 1e-4);
               });
    });
}

} // namespace

void register_geometry_c3c4() {
    register_C3();
    register_C4();
}
