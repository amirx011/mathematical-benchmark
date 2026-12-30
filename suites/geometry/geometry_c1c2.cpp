// SPDX-License-Identifier: GPL-3.0-or-later
#include "geo_common.hpp"

using namespace geo;

namespace {

// C1: Basic Euclidean geometry (80 tests)
void register_C1() {
    Adder ad(0);

    // C1.1 Distance, midpoint and collinearity: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c1-1-" + std::to_string(i));
        V2 P(rng.uniform_int(-6, 6), rng.uniform_int(-6, 6));
        V2 Q(rng.uniform_int(-6, 6), rng.uniform_int(-6, 6));
        if ((Q - P).norm() < 1e-9) Q += V2(1, 2);
        ad.add("C1.1_distance_midpoint", "easy",
               "Compute Euclidean distance and midpoint with Eigen and Boost.Geometry",
               "P=(" + fmt(P.x()) + "," + fmt(P.y()) + "), Q=(" + fmt(Q.x()) + "," + fmt(Q.y()) + ")",
               "distance and midpoint",
               "Eigen norm/difference + Boost.Geometry distance cross-check",
               [=]() -> Outcome {
                   double d_e = (Q - P).norm();
                   double d_b = bg_dist(to_p(P), to_p(Q));
                   check_close(d_e, d_b, 1e-12, "distance mismatch");
                   V2 M = 0.5 * (P + Q);
                   check_close((M - P).norm(), 0.5 * d_e, 1e-12, "midpoint equidistance");
                   check_close(bg_dist(to_p(M), to_p(Q)), 0.5 * d_e, 1e-12, "midpoint to Q");
                   return {"d=" + fmt(d_e) + ", M=(" + fmt(M.x()) + "," + fmt(M.y()) + ")",
                           "Eigen + Boost.Geometry"};
               },
               [=]() -> harness::ProblemContract {
                   double d = (Q - P).norm();
                   V2 M = 0.5 * (P + Q);
                   auto req = harness::topic_problem("geom.point_distance", {
                        {"a", gpt(P.x(), P.y())}, {"b", gpt(Q.x(), Q.y())}});
                   harness::cjson exp = {{"distance", d}, {"midpoint", js_pt(M.x(), M.y())}};
                   return harness::make_problem_contract("C1.1_distance_midpoint", req, exp.dump(), "named_values", 1e-7, 1e-7);
               });
    });

    // C1.2 Section formula and collinearity: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c1-2-" + std::to_string(i));
        V2 P(rng.uniform_int(-6, 6), rng.uniform_int(-6, 6));
        V2 Q(rng.uniform_int(-6, 6), rng.uniform_int(-6, 6));
        if ((Q - P).norm() < 1e-9) Q += V2(2, -1);
        double t = 1.0 / (2 + (i % 4));
        ad.add("C1.2_section_formula", "easy",
               "Compute point dividing segment in given ratio and verify collinearity",
               "P=(" + fmt(P.x()) + "," + fmt(P.y()) + "), t=" + fmt(t),
               "R=P+t(Q-P), collinear",
               "Eigen 2D cross-product + Boost.Geometry distances",
               [=]() -> Outcome {
                   V2 R = P + t * (Q - P);
                   double cross = (Q - P).x() * (R - P).y() - (Q - P).y() * (R - P).x();
                   check_close(cross, 0.0, 1e-12, "collinearity cross product");
                   double dPQ = bg_dist(to_p(P), to_p(Q));
                   double dPR = bg_dist(to_p(P), to_p(R));
                   double dRQ = bg_dist(to_p(R), to_p(Q));
                   check_close(dPR, t * dPQ, 1e-12, "PR = t PQ");
                   check_close(dRQ, (1 - t) * dPQ, 1e-12, "RQ = (1-t) PQ");
                   check_close(dPR + dRQ, dPQ, 1e-12, "segment additivity");
                   return {"R=(" + fmt(R.x()) + "," + fmt(R.y()) + ")", "cross product + distances"};
               },
               [=]() -> harness::ProblemContract {
                   V2 R = P + t * (Q - P);
                   V2 M = 0.5 * (P + Q);
                   int den = 2 + (i % 4);
                   std::string ms = "1/" + std::to_string(den);
                   std::string ns = std::to_string(den - 1) + "/" + std::to_string(den);
                   auto req = harness::topic_problem("geom.section_point", {
                        {"a", gpt(P.x(), P.y())}, {"b", gpt(Q.x(), Q.y())},
                        {"m", ms}, {"n", ns}});
                   harness::cjson exp = {{"P", js_pt(R.x(), R.y())},
                                         {"M", js_pt(M.x(), M.y())}};
                   return harness::make_problem_contract("C1.2_section_formula", req, exp.dump(), "named_values", 1e-7, 1e-7);
               });
    });

    // C1.3 Triangle area: cross product vs Heron vs Boost.Geometry: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c1-3-" + std::to_string(i));
        V2 A(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        V2 B(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        V2 C(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        if (std::fabs((B - A).x() * (C - A).y() - (B - A).y() * (C - A).x()) < 1e-6) C += V2(1, 1);
        ad.add("C1.3_triangle_area", "easy",
               "Compute triangle area by cross product, Heron and Boost.Geometry",
               "A=(" + fmt(A.x()) + "," + fmt(A.y()) + "), B=(" + fmt(B.x()) + "," + fmt(B.y()) +
                   "), C=(" + fmt(C.x()) + "," + fmt(C.y()) + ")",
               "area = 0.5|cross| = Heron", "Eigen determinant + Heron formula + Boost.Geometry area",
               [=]() -> Outcome {
                   double area_cross = 0.5 * std::fabs((B - A).x() * (C - A).y() -
                                                       (B - A).y() * (C - A).x());
                   double a = bg_dist(to_p(B), to_p(C));
                   double b = bg_dist(to_p(C), to_p(A));
                   double c = bg_dist(to_p(A), to_p(B));
                   double s = 0.5 * (a + b + c);
                   double heron = std::sqrt(std::max(0.0, s * (s - a) * (s - b) * (s - c)));
                   auto poly = make_poly({A, B, C});
                   double area_bg = bg::area(poly);
                   check_close(area_cross, heron, 1e-9, "cross vs Heron");
                   check_close(area_bg, area_cross, 1e-9, "Boost.Geometry area");
                   return {"area=" + fmt(area_cross), "cross + Heron + Boost.Geometry"};
               },
               [=]() -> harness::ProblemContract {
                   double area = 0.5 * std::fabs((B - A).x() * (C - A).y() -
                                                 (B - A).y() * (C - A).x());
                   double per = (B - C).norm() + (C - A).norm() + (A - B).norm();
                   V2 cen = (A + B + C) / 3.0;
                   auto req = harness::topic_problem("geom.polygon_metrics",
                        {{"polygon", gpoly_points({A, B, C})}});
                   harness::cjson exp = {{"area", area}, {"perimeter", per},
                                         {"centroid", js_pt(cen.x(), cen.y())},
                                         {"convex", "yes"}};
                   return harness::make_problem_contract("C1.3_triangle_area", req, exp.dump(), "named_values", 1e-7, 1e-7);
               });
    });

    // C1.4 Triangle sides and angles: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c1-4-" + std::to_string(i));
        V2 A(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 B(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 C(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if (std::fabs((B - A).x() * (C - A).y() - (B - A).y() * (C - A).x()) < 0.5) C += V2(2, 1);
        ad.add("C1.4_triangle_angles", "easy",
               "Compute triangle angles via law of cosines and verify sum equals pi",
               "A=(" + fmt(A.x()) + "," + fmt(A.y()) + ")",
               "angles sum to pi", "Eigen dot products + acos + Boost.Geometry side lengths",
               [=]() -> Outcome {
                   double a = bg_dist(to_p(B), to_p(C));
                   double b = bg_dist(to_p(C), to_p(A));
                   double c = bg_dist(to_p(A), to_p(B));
                   double Aang = std::acos(std::clamp((b * b + c * c - a * a) / (2 * b * c), -1.0, 1.0));
                   double Bang = std::acos(std::clamp((a * a + c * c - b * b) / (2 * a * c), -1.0, 1.0));
                   double Cang = std::acos(std::clamp((a * a + b * b - c * c) / (2 * a * b), -1.0, 1.0));
                   check_close(Aang + Bang + Cang, boost::math::constants::pi<double>(), 1e-9,
                               "angle sum");
                   // Dot product cross-check at A.
                   V2 u = (B - A) / (B - A).norm(), v = (C - A) / (C - A).norm();
                   double A2 = std::acos(std::clamp(u.dot(v), -1.0, 1.0));
                   check_close(A2, Aang, 1e-9, "dot product angle");
                   double per = a + b + c;
                   return {"perimeter=" + fmt(per), "law of cosines + dot product"};
               },
               [=]() -> harness::ProblemContract {
                   double sa = (B - C).norm(), sb = (C - A).norm(), sc = (A - B).norm();
                   double Aang = std::acos(std::clamp((sb * sb + sc * sc - sa * sa) /
                                                          (2 * sb * sc), -1.0, 1.0)) *
                                 180.0 / boost::math::constants::pi<double>();
                   double Bang = std::acos(std::clamp((sa * sa + sc * sc - sb * sb) /
                                                          (2 * sa * sc), -1.0, 1.0)) *
                                 180.0 / boost::math::constants::pi<double>();
                   double Cang = std::acos(std::clamp((sa * sa + sb * sb - sc * sc) /
                                                          (2 * sa * sb), -1.0, 1.0)) *
                                 180.0 / boost::math::constants::pi<double>();
                   double area = 0.5 * std::fabs((B - A).x() * (C - A).y() -
                                                 (B - A).y() * (C - A).x());
                   auto req = harness::topic_problem("geom.triangle_solve", {
                        {"a", "sqrt(" + std::to_string(std::llround((B - C).squaredNorm())) + ")"},
                        {"b", "sqrt(" + std::to_string(std::llround((C - A).squaredNorm())) + ")"},
                        {"c", "sqrt(" + std::to_string(std::llround((A - B).squaredNorm())) + ")"}});
                   harness::cjson exp = {{"A", Aang}, {"B", Bang}, {"C", Cang},
                                         {"area", area}};
                   return harness::make_problem_contract("C1.4_triangle_angles", req, exp.dump(), "named_values", 0.06, 1e-6);
               });
    });

    // C1.5 Betweenness and collinearity: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c1-5-" + std::to_string(i));
        V2 P(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        V2 Q(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        if ((Q - P).norm() < 1e-9) Q += V2(3, 0);
        double t = rng.uniform_real(0.2, 0.8);
        V2 M = P + t * (Q - P);
        ad.add("C1.5_betweenness", "easy",
               "Verify betweenness of collinear point via distance additivity",
               "P=(" + fmt(P.x()) + "," + fmt(P.y()) + "), t=" + fmt(t),
               "d(P,M)+d(M,Q)=d(P,Q)",
               "Boost.Geometry distance + Eigen orientation",
               [=]() -> Outcome {
                   double dPQ = bg_dist(to_p(P), to_p(Q));
                   double dPM = bg_dist(to_p(P), to_p(M));
                   double dMQ = bg_dist(to_p(M), to_p(Q));
                   check_close(dPM + dMQ, dPQ, 1e-12, "betweenness additivity");
                   double orient = (Q - P).x() * (M - P).y() - (Q - P).y() * (M - P).x();
                   check_close(orient, 0.0, 1e-12, "collinearity");
                   return {"dPQ=" + fmt(dPQ), "distance additivity + orientation"};
               },
               [=]() -> harness::ProblemContract {
                   V2 Mq = 0.5 * (P + Q);
                   double dPQ = (Q - P).norm();
                   double dPM = (Mq - P).norm();
                   double dMQ = (Q - Mq).norm();
                   auto req = harness::topic_problem("geom.betweenness", {
                        {"a", gpt(P.x(), P.y())}, {"b", gpt(Q.x(), Q.y())},
                        {"p", gpt(Mq.x(), Mq.y())}});
                   harness::cjson exp = {{"t", 0.5}, {"PR", dPM}, {"RQ", dMQ}, {"PQ", dPQ}};
                   return harness::make_problem_contract("C1.5_betweenness", req, exp.dump(), "named_values", 1e-7, 1e-7);
               });
    });

    // C1.6 Projection and reflection of vectors: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c1-6-" + std::to_string(i));
        V2 u(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        V2 v(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        if (v.norm() < 1e-9) v = V2(2, 1);
        if (u.norm() < 1e-9) u = V2(1, -2);
        ad.add("C1.6_projection_reflection", "intermediate",
               "Project and reflect vectors using Eigen linear algebra",
               "u=(" + fmt(u.x()) + "," + fmt(u.y()) + "), v=(" + fmt(v.x()) + "," + fmt(v.y()) + ")",
               "projection formula and orthogonality",
               "Eigen dot/norm + orthogonal component identity",
               [=]() -> Outcome {
                   V2 proj = (u.dot(v) / v.squaredNorm()) * v;
                   V2 perp = u - proj;
                   check_close(perp.dot(v), 0.0, 1e-12, "perpendicular residual");
                   check_close(proj.norm() + 0.0, std::fabs(u.dot(v)) / v.norm(), 1e-12, "proj norm");
                   V2 refl = 2 * proj - u;
                   check_close(refl.norm(), u.norm(), 1e-12, "reflection preserves norm");
                   return {"proj=(" + fmt(proj.x()) + "," + fmt(proj.y()) + ")", "Eigen projection"};
               },
               [=]() -> harness::ProblemContract {
                   V2 proj = (u.dot(v) / v.squaredNorm()) * v;
                   V2 refl = 2.0 * proj - u;
                   double dist = (u - proj).norm();
                   auto req = harness::topic_problem("geom.point_line_projection", {
                        {"point", gpt(u.x(), u.y())},
                        {"line_a", gpt(0.0, 0.0)}, {"line_b", gpt(v.x(), v.y())}});
                   harness::cjson exp = {{"F", js_pt(proj.x(), proj.y())},
                                         {"R", js_pt(refl.x(), refl.y())},
                                         {"d", dist}};
                   return harness::make_problem_contract("C1.6_projection_reflection", req, exp.dump(), "named_values", 1e-7, 1e-7);
               });
    });

    // C1.7 Vector angle: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c1-7-" + std::to_string(i));
        V2 u(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        V2 v(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        if (u.norm() < 1e-9) u = V2(1, 0);
        if (v.norm() < 1e-9) v = V2(0, 1);
        ad.add("C1.7_vector_angle", "easy",
               "Compute angle between vectors via atan2 and acos",
               "u=(" + fmt(u.x()) + "," + fmt(u.y()) + "), v=(" + fmt(v.x()) + "," + fmt(v.y()) + ")",
               "angle in [0,pi]", "Eigen dot/cross + acos cross-check",
               [=]() -> Outcome {
                   double cross = u.x() * v.y() - u.y() * v.x();
                   double theta = std::atan2(std::fabs(cross), u.dot(v));
                   double theta2 = std::acos(std::clamp(u.dot(v) / (u.norm() * v.norm()), -1.0, 1.0));
                   check_close(theta, theta2, 1e-7, "atan2 vs acos");
                   check_true(theta >= 0.0 && theta <= boost::math::constants::pi<double>() + 1e-12,
                              "angle range");
                   return {"angle=" + fmt(theta), "atan2 + acos"};
               },
               [=]() -> harness::ProblemContract {
                   double cross = u.x() * v.y() - u.y() * v.x();
                   double dot = u.dot(v);
                   double theta = std::atan2(std::fabs(cross), dot) * 180.0 /
                                  boost::math::constants::pi<double>();
                   V2 proj = (dot / v.squaredNorm()) * v;
                   auto req = harness::topic_problem("geom.vectors_3d", {{"u1", gnum(u.x())}, {"u2", gnum(u.y())}, {"u3", "0"},
                        {"v1", gnum(v.x())}, {"v2", gnum(v.y())}, {"v3", "0"}});
                   harness::cjson exp = {{"dot", dot},
                                         {"cross", js_pt3(0.0, 0.0, cross)},
                                         {"angle", theta},
                                         {"projection", js_pt3(proj.x(), proj.y(), 0.0)}};
                   return harness::make_problem_contract("C1.7_vector_angle", req, exp.dump(), "named_values", 0.06, 1e-6);
               });
    });

    // C1.8 Regular polygon on circle / rotation: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        int n = 5 + (i % 5);
        double R = 1.0 + 0.3 * (i % 4);
        double theta0 = 0.15 * i;
        ad.add("C1.8_regular_polygon_circle", "intermediate",
               "Generate regular polygon vertices by Eigen rotation and check radii/chords",
               "n=" + std::to_string(n) + ", R=" + fmt(R), "equal radii and chord lengths",
               "Eigen Rotation2D + Boost.Geometry distances",
               [=]() -> Outcome {
                   std::vector<V2> pts;
                   V2 start(R * std::cos(theta0), R * std::sin(theta0));
                   double dth = 2 * boost::math::constants::pi<double>() / n;
                   for (int k = 0; k < n; ++k) pts.push_back(rotate2(start, k * dth));
                   for (const auto& p : pts) check_close(p.norm(), R, 1e-12, "radius");
                   double chord = bg_dist(to_p(pts[0]), to_p(pts[1]));
                   double expected = 2 * R * std::sin(boost::math::constants::pi<double>() / n);
                   check_close(chord, expected, 1e-12, "chord length");
                   for (int k = 0; k < n; ++k) {
                       double d = bg_dist(to_p(pts[k]), to_p(pts[(k + 1) % n]));
                       check_close(d, chord, 1e-12, "equal chords");
                   }
                   return {"chord=" + fmt(chord), "Eigen rotation + Boost.Geometry distance"};
               },
               [=]() -> harness::ProblemContract {
                   double dth = 2.0 * boost::math::constants::pi<double>() / n;
                   V2 start(R * std::cos(theta0), R * std::sin(theta0));
                   std::vector<V2> snapped;
                   for (int k = 0; k < n; ++k)
                       snapped.push_back(rotate2(start, k * dth));
                   snapped = gsnap_poly(snapped);
                   harness::cjson fields = {{"polygon", gpoly_points(snapped)},
                                            {"point", gpt(0.0, 0.0)}};
                   double area = 0.0, per = 0.0;
                   V2 cent;
                   gpoly_metrics(snapped, area, per, cent);
                   harness::cjson exp = {{"area", area}, {"perimeter", per},
                                         {"centroid", js_pt(cent.x(), cent.y())},
                                         {"convex", "yes"}, {"location", "inside"}};
                   return harness::make_problem_contract("C1.8_regular_polygon_circle", harness::topic_problem("geom.polygon_metrics", fields), exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });
}

// C2: Lines and circles (110 tests)
void register_C2() {
    Adder ad(80);

    // C2.1 Line through two points: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-1-" + std::to_string(i));
        V2 A(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        V2 B(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        if ((B - A).norm() < 1e-9) B += V2(2, 1);
        V2 Q(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        ad.add("C2.1_line_through_points", "easy",
               "Construct line through two points and compute distance from query point",
               "A=(" + fmt(A.x()) + "," + fmt(A.y()) + "), B=(" + fmt(B.x()) + "," + fmt(B.y()) + ")",
               "line equation n.x=c", "Eigen direction/normal + cross-product distance",
               [=]() -> Outcome {
                   V2 d = B - A;
                   V2 n(-d.y(), d.x());
                   double c = n.dot(A);
                   check_close(n.dot(A) - c, 0.0, 1e-12, "A on line");
                   check_close(n.dot(B) - c, 0.0, 1e-12, "B on line");
                   double dist = std::fabs(n.dot(Q) - c) / n.norm();
                   double cross = std::fabs(d.x() * (Q - A).y() - d.y() * (Q - A).x());
                   check_close(dist, cross / d.norm(), 1e-12, "point-line distance");
                   return {"dist=" + fmt(dist), "line equation + cross distance"};
               },
               [=]() -> harness::ProblemContract {
                   V2 dv = B - A;
                   V2 n(-dv.y(), dv.x());
                   double c = -(n.x() * A.x() + n.y() * A.y());
                   double dist = std::fabs(n.dot(Q) + c) / n.norm();
                   V2 foot = Q - ((n.dot(Q) + c) / n.squaredNorm()) * n;
                   auto req = harness::topic_problem("geom.point_line_projection", {
                        {"point", gpt(Q.x(), Q.y())},
                        {"line_a", gpt(A.x(), A.y())},
                        {"line_b", gpt(B.x(), B.y())}});
                   harness::cjson exp = {{"d", dist}, {"F", js_pt(foot.x(), foot.y())}};
                   return harness::make_problem_contract("C2.1_line_through_points", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C2.2 Line-line intersection: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-2-" + std::to_string(i));
        double a1 = rng.uniform_int(-4, 4), b1 = rng.uniform_int(-4, 4);
        if (a1 == 0 && b1 == 0) a1 = 1;
        double c1 = rng.uniform_int(-4, 4) * 2 + 1;
        double a2, b2;
        do {
            a2 = rng.uniform_int(-4, 4);
            b2 = rng.uniform_int(-4, 4);
        } while (std::fabs(a1 * b2 - a2 * b1) < 0.5);
        double c2 = rng.uniform_int(-4, 4) * 2 + 1;
        ad.add("C2.2_line_intersection", "easy",
               "Find intersection of two nonparallel lines via Eigen solve",
               "a1=" + fmt(a1) + ", b1=" + fmt(b1) + ", a2=" + fmt(a2) + ", b2=" + fmt(b2),
               "unique intersection", "Eigen FullPivLU solve + residual check",
               [=]() -> Outcome {
                   Mat A(2, 2);
                   A << a1, b1, a2, b2;
                   Eigen::Vector2d rhs(c1, c2);
                   V2 x = A.fullPivLu().solve(rhs);
                   check_close(a1 * x.x() + b1 * x.y(), c1, 1e-9, "line1 residual");
                   check_close(a2 * x.x() + b2 * x.y(), c2, 1e-9, "line2 residual");
                   return {"x=(" + fmt(x.x()) + "," + fmt(x.y()) + ")", "Eigen solve + substitution"};
               },
               [=]() -> harness::ProblemContract {
                   Mat A(2, 2);
                   A << a1, b1, a2, b2;
                   V2 x = A.fullPivLu().solve(Eigen::Vector2d(c1, c2));
                   auto req = harness::topic_problem("geom.line_intersection", {
                        {"a1", gnum(a1)}, {"b1", gnum(b1)}, {"c1", gnum(-c1)},
                        {"a2", gnum(a2)}, {"b2", gnum(b2)}, {"c2", gnum(-c2)}});
                   harness::cjson exp = {{"P", js_pt(x.x(), x.y())}};
                   return harness::make_problem_contract("C2.2_line_intersection", req, exp.dump(), "named_values", 1e-7, 1e-7);
               });
    });

    // C2.3 Parallel and perpendicular lines: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-3-" + std::to_string(i));
        V2 d(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if (d.norm() < 1e-9) d = V2(1, 2);
        double k = 1.0 + 0.5 * (i % 4);
        V2 dp = k * d;
        V2 dq(-d.y(), d.x());
        ad.add("C2.3_parallel_perpendicular", "easy",
               "Test parallel and perpendicular line direction predicates",
               "d=(" + fmt(d.x()) + "," + fmt(d.y()) + ")",
               "cross=0 for parallel, dot=0 for perpendicular",
               "Eigen 2D dot/cross + angle formula",
               [=]() -> Outcome {
                   double cr = d.x() * dp.y() - d.y() * dp.x();
                   double dt = d.dot(dq);
                   check_close(cr, 0.0, 1e-12, "parallel cross product");
                   check_close(dt, 0.0, 1e-12, "perpendicular dot product");
                   double ang = std::atan2(std::fabs(cr), d.dot(dp));
                   check_close(ang, 0.0, 1e-12, "parallel angle");
                   return {"parallel k=" + fmt(k), "Eigen cross/dot predicates"};
               },
               [=]() -> harness::ProblemContract {
                   double a1 = d.x(), b1 = d.y();
                   double a2 = k * d.x(), b2 = k * d.y();
                   double dot = k * d.squaredNorm();
                   auto req = harness::topic_problem("geom.line_pair_relation", {
                        {"a1", gnum(a1)}, {"b1", gnum(b1)}, {"c1", "0"},
                        {"a2", gnum(a2)}, {"b2", gnum(b2)}, {"c2", "1"}});
                   harness::cjson exp = {{"det", 0.0}, {"normal_dot", dot},
                                         {"relation", "parallel"}, {"cos_angle", 1.0}};
                   return harness::make_problem_contract("C2.3_parallel_perpendicular", req, exp.dump(), "named_values", 1e-7, 1e-7);
               });
    });

    // C2.4 Distance point to line: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-4-" + std::to_string(i));
        V2 A(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        V2 B(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        if ((B - A).norm() < 1e-9) B += V2(1, 3);
        V2 P(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        ad.add("C2.4_point_line_distance", "easy",
               "Compute distance from point to line and verify perpendicular projection",
               "P on line AB", "distance matches projection residual",
               "Eigen projection + Pythagorean identity",
               [=]() -> Outcome {
                   V2 d = B - A;
                   double t = (P - A).dot(d) / d.squaredNorm();
                   V2 foot = A + t * d;
                   double dist = (P - foot).norm();
                   double formula = std::fabs(d.x() * (P - A).y() - d.y() * (P - A).x()) / d.norm();
                   check_close(dist, formula, 1e-12, "distance formula");
                   check_close((P - foot).dot(d), 0.0, 1e-10, "foot is perpendicular projection");
                   check_close((foot - A).norm() * (foot - A).norm() + dist * dist,
                               (P - A).norm() * (P - A).norm(), 1e-9, "Pythagorean identity");
                   return {"dist=" + fmt(dist), "Eigen projection + formula"};
               },
               [=]() -> harness::ProblemContract {
                   V2 dv = B - A;
                   V2 n(-dv.y(), dv.x());
                   double c = -(n.x() * A.x() + n.y() * A.y());
                   V2 foot = A + (((P - A).dot(dv)) / dv.squaredNorm()) * dv;
                   double dist = (P - foot).norm();
                   auto req = harness::topic_problem("geom.point_line_projection", {
                        {"point", gpt(P.x(), P.y())},
                        {"line_a", gpt(A.x(), A.y())},
                        {"line_b", gpt(B.x(), B.y())}});
                   harness::cjson exp = {{"d", dist}, {"F", js_pt(foot.x(), foot.y())}};
                   return harness::make_problem_contract("C2.4_point_line_distance", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C2.5 Circle through three points: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-5-" + std::to_string(i));
        V2 A(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        V2 B(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        V2 C(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        double orient = (B - A).x() * (C - A).y() - (B - A).y() * (C - A).x();
        if (std::fabs(orient) < 0.5) C += V2(3, 2);
        ad.add("C2.5_circle_through_three_points", "intermediate",
               "Find circumcircle of three points via linear system",
               "A=(" + fmt(A.x()) + "," + fmt(A.y()) + "), B, C",
               "center equidistant from all vertices",
               "Eigen 2x2 solve + Boost.Geometry distance equality",
               [=]() -> Outcome {
                   Mat M(2, 2);
                   Eigen::Vector2d rhs;
                   M << 2 * (B - A).x(), 2 * (B - A).y(),
                        2 * (C - A).x(), 2 * (C - A).y();
                   rhs << B.squaredNorm() - A.squaredNorm(), C.squaredNorm() - A.squaredNorm();
                   V2 O = M.fullPivLu().solve(rhs);
                   double r = (O - A).norm();
                   check_close(bg_dist(to_p(O), to_p(A)), r, 1e-10, "radius to A");
                   check_close(bg_dist(to_p(O), to_p(B)), r, 1e-10, "radius to B");
                   check_close(bg_dist(to_p(O), to_p(C)), r, 1e-10, "radius to C");
                   return {"O=(" + fmt(O.x()) + "," + fmt(O.y()) + "), r=" + fmt(r),
                           "Eigen solve + distance checks"};
               },
               [=]() -> harness::ProblemContract {
                   Mat M(2, 2);
                   Eigen::Vector2d rhs;
                   M << 2 * (B - A).x(), 2 * (B - A).y(),
                        2 * (C - A).x(), 2 * (C - A).y();
                   rhs << B.squaredNorm() - A.squaredNorm(),
                          C.squaredNorm() - A.squaredNorm();
                   V2 O = M.fullPivLu().solve(rhs);
                   double r = (O - A).norm();
                   auto req = harness::topic_problem("geom.circumcenter", {
                        {"vertices", harness::cjson::array(
                            {gpt(A.x(), A.y()), gpt(B.x(), B.y()), gpt(C.x(), C.y())})}});
                   harness::cjson exp = {{"O", js_pt(O.x(), O.y())}, {"R", r}};
                   return harness::make_problem_contract("C2.5_circle_through_three_points", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C2.6 Line-circle intersection via GSL polynomial roots: 10
    harness::lazy_loop("geometry", 10, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-6-" + std::to_string(i));
        V2 C(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
        double r = 2.0 + 0.5 * (i % 3);
        double ang = 0.3 + 0.2 * i;
        V2 d(std::cos(ang), std::sin(ang));
        V2 P = C + 0.3 * r * V2(std::cos(ang + 1.1), std::sin(ang + 1.1));
        // Ensure two intersections by choosing P close to center; check discriminant and use GSL.
        V2 pc = P - C;
        double qa = d.squaredNorm();
        double qb = 2 * d.dot(pc);
        double qc = pc.squaredNorm() - r * r;
        ad.add("C2.6_line_circle_intersection", "intermediate",
               "Intersect line with circle by quadratic root finding with GSL",
               "r=" + fmt(r) + ", angle=" + fmt(ang),
               "intersection points on both line and circle",
               "GSL polynomial complex roots + Eigen residual checks",
               [=]() -> Outcome {
                   auto roots = ml::roots_gsl({qc, qb, qa});
                   int realcnt = 0;
                   for (auto z : roots) {
                       if (std::fabs(z.imag()) < 1e-6) {
                           ++realcnt;
                           V2 X = P + z.real() * d;
                           check_close((X - C).norm(), r, 1e-7, "point on circle");
                           double cross = d.x() * (X - P).y() - d.y() * (X - P).x();
                           check_close(cross, 0.0, 1e-7, "point on line");
                       }
                   }
                   double disc = qb * qb - 4 * qa * qc;
                   check_true((realcnt >= 1) == (disc >= -1e-9), "root reality vs discriminant");
                   return {"real intersections=" + std::to_string(realcnt), "GSL roots + residuals"};
               },
               [=]() -> harness::ProblemContract {
                   V2 n(-d.y(), d.x());
                   double c = -n.dot(P);
                   double dist = std::fabs(n.dot(C - P)) / n.norm();
                   V2 foot = C - ((n.dot(C - P)) / n.squaredNorm()) * n;
                   double halfChord = std::sqrt(std::max(0.0, r * r - dist * dist));
                   double step = halfChord / n.norm();
                   V2 I1 = foot + V2(-step * n.y(), step * n.x());
                   V2 I2 = foot - V2(-step * n.y(), step * n.x());
                   auto req = harness::topic_problem("geom.circle_line_intersection", {
                        {"center", gpt(C.x(), C.y())}, {"radius", gnum(r)},
                        {"a", gnum(n.x())}, {"b", gnum(n.y())}, {"c", gnum(c)}});
                   harness::cjson exp = {{"distance_to_line", dist},
                                         {"I1", js_pt(I1.x(), I1.y())},
                                         {"I2", js_pt(I2.x(), I2.y())},
                                         {"chord_length", 2.0 * halfChord}};
                   return harness::make_problem_contract("C2.6_line_circle_intersection", req, exp.dump(), "named_values", 1e-4, 1e-4);
               });
    });

    // C2.7 Intersection of two circles: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-7-" + std::to_string(i));
        V2 C1(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
        V2 off(rng.uniform_int(1, 2), rng.uniform_int(-1, 1));
        if (off.norm() < 1.0) off = V2(2, 0);
        V2 C2 = C1 + off;
        double d = (C2 - C1).norm();
        double r1 = 0.5 * d + 1.0, r2 = 0.5 * d + 1.0 + 0.2 * (i % 3);
        ad.add("C2.7_two_circle_intersection", "advanced",
               "Find intersection of two circles via radical line and quadratic roots",
               "d=" + fmt(d) + ", r1=" + fmt(r1) + ", r2=" + fmt(r2),
               "two intersection points satisfy both circles",
               "Eigen radical line + GSL quadratic roots + distance checks",
               [=]() -> Outcome {
                   V2 n = C2 - C1;
                   double crad = (r1 * r1 - r2 * r2 + C2.squaredNorm() - C1.squaredNorm()) / 2.0;
                   // line n . X = crad ; direction perpendicular to n
                   V2 dir(-n.y(), n.x());
                   V2 P = (crad / n.squaredNorm()) * n;
                   V2 pcc = P - C1;
                   double qa = dir.squaredNorm();
                   double qb = 2 * dir.dot(pcc);
                   double qc = pcc.squaredNorm() - r1 * r1;
                   auto roots = ml::roots_gsl({qc, qb, qa});
                   int cnt = 0;
                   for (auto z : roots) {
                       if (std::fabs(z.imag()) < 1e-6) {
                           ++cnt;
                           V2 X = P + z.real() * dir;
                           check_close((X - C1).norm(), r1, 1e-6, "on circle 1");
                           check_close((X - C2).norm(), r2, 1e-6, "on circle 2");
                           check_close(n.dot(X), crad, 1e-6, "on radical line");
                       }
                   }
                   check_true(cnt == 2, "expected two circle intersections");
                   return {"intersections=2", "radical line + GSL roots"};
               },
               [=]() -> harness::ProblemContract {
                   V2 off = C2 - C1;
                   auto req = harness::topic_problem("geom.circle_intersection", {
                        {"c1", gpt(C1.x(), C1.y())}, {"r1", gnum(r1)},
                        {"c2", gpt(C2.x(), C2.y())}, {"r2", gnum(r2)}});
                   double d = off.norm();
                   double a = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d);
                   double h = std::sqrt(std::max(0.0, r1 * r1 - a * a));
                   V2 mid = C1 + (a / d) * off;
                   V2 u(-off.y() / d, off.x() / d);
                   V2 I1 = mid + h * u;
                   V2 I2 = mid - h * u;
                   harness::cjson exp = {{"I1", js_pt(I1.x(), I1.y())},
                                         {"I2", js_pt(I2.x(), I2.y())}};
                   return harness::make_problem_contract("C2.7_two_circle_intersection", req, exp.dump(), "named_values", 1e-3, 1e-3);
               });
    });

    // C2.8 Chord length: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-8-" + std::to_string(i));
        V2 C(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
        double r = 2.0 + 0.4 * (i % 4);
        double ang = 0.2 + 0.25 * i;
        V2 d(std::cos(ang), std::sin(ang));
        V2 nrm(-d.y(), d.x());
        double offset = 0.4 * r * ((i % 3) - 1);
        V2 P = C + offset * nrm;
        ad.add("C2.8_chord_length", "intermediate",
               "Compute chord length of line-circle cut and compare with perpendicular distance",
               "r=" + fmt(r) + ", offset=" + fmt(offset), "chord=2 sqrt(r^2-d^2)",
               "GSL quadratic roots + Eigen distance formula",
               [=]() -> Outcome {
                   V2 pc = P - C;
                   double qa = 1.0, qb = 2 * d.dot(pc), qc = pc.squaredNorm() - r * r;
                   auto roots = ml::roots_gsl({qc, qb, qa});
                   std::vector<V2> X;
                   for (auto z : roots) if (std::fabs(z.imag()) < 1e-6) X.push_back(P + z.real() * d);
                   check_true(X.size() == 2, "secant line expected");
                   double chord = (X[0] - X[1]).norm();
                   double dist_center = std::fabs(nrm.dot(C - P));
                   double expected = 2 * std::sqrt(std::max(0.0, r * r - dist_center * dist_center));
                   check_close(chord, expected, 1e-6, "chord formula");
                   return {"chord=" + fmt(chord), "GSL roots + perpendicular distance formula"};
               },
               [=]() -> harness::ProblemContract {
                   double c = -nrm.dot(P);
                   double dist = std::fabs(nrm.dot(C - P)) / nrm.norm();
                   double chord = 2.0 * std::sqrt(std::max(0.0, r * r - dist * dist));
                   auto req = harness::topic_problem("geom.circle_line_intersection", {
                        {"center", gpt(C.x(), C.y())}, {"radius", gnum(r)},
                        {"a", gnum(nrm.x())}, {"b", gnum(nrm.y())}, {"c", gnum(c)}});
                   harness::cjson exp = {{"distance_to_line", dist},
                                         {"chord_length", chord}};
                   return harness::make_problem_contract("C2.8_chord_length", req, exp.dump(), "named_values", 1e-4, 1e-4);
               });
    });

    // C2.9 Reflection of point across line: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-9-" + std::to_string(i));
        V2 A(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 B(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if ((B - A).norm() < 1e-9) B += V2(2, 1);
        V2 P(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        ad.add("C2.9_reflection_across_line", "intermediate",
               "Reflect point across line and verify midpoint and perpendicularity",
               "A,B define mirror line", "reflection point P'",
               "Eigen projection formula + midpoint/perpendicular checks",
               [=]() -> Outcome {
                   V2 d = B - A;
                   double t = (P - A).dot(d) / d.squaredNorm();
                   V2 foot = A + t * d;
                   V2 Pref = 2 * foot - P;
                   check_close((Pref - foot).norm(), (P - foot).norm(), 1e-12, "equal offset");
                   V2 mid = 0.5 * (P + Pref);
                   double cross_mid = d.x() * (mid - A).y() - d.y() * (mid - A).x();
                   check_close(cross_mid, 0.0, 1e-10, "midpoint on mirror line");
                   check_close((Pref - P).dot(d), 0.0, 1e-10, "PP' perpendicular to line");
                   return {"P'=(" + fmt(Pref.x()) + "," + fmt(Pref.y()) + ")", "mirror identities"};
               },
               [=]() -> harness::ProblemContract {
                   V2 dv = B - A;
                   V2 n(-dv.y(), dv.x());
                   double c = -(n.x() * A.x() + n.y() * A.y());
                   V2 foot = A + (((P - A).dot(dv)) / dv.squaredNorm()) * dv;
                   V2 Pref = 2.0 * foot - P;
                   auto req = harness::topic_problem("geom.point_line_projection", {
                        {"point", gpt(P.x(), P.y())},
                        {"line_a", gpt(A.x(), A.y())},
                        {"line_b", gpt(B.x(), B.y())}});
                   harness::cjson exp = {{"R", js_pt(Pref.x(), Pref.y())}};
                   return harness::make_problem_contract("C2.9_reflection_across_line", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });

    // C2.10 Distance point to segment: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-10-" + std::to_string(i));
        V2 A(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        V2 B(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if ((B - A).norm() < 1e-9) B += V2(3, 1);
        V2 P(rng.uniform_int(-5, 5), rng.uniform_int(-5, 5));
        ad.add("C2.10_point_segment_distance", "easy",
               "Compute distance from point to segment and cross-check Boost.Geometry",
               "segment A-B and point P", "closest distance",
               "Eigen projection with clamping + Boost.Geometry distance(Point, Segment)",
               [=]() -> Outcome {
                   V2 d = B - A;
                   double t = std::clamp((P - A).dot(d) / d.squaredNorm(), 0.0, 1.0);
                   V2 closest = A + t * d;
                   double dist = (P - closest).norm();
                   Seg2 seg(to_p(A), to_p(B));
                   double dist_bg = bg::distance(to_p(P), seg);
                   check_close(dist, dist_bg, 1e-10, "Boost.Geometry segment distance");
                   return {"dist=" + fmt(dist), "Eigen + Boost.Geometry"};
               },
               [=]() -> harness::ProblemContract {
                   V2 dv = B - A;
                   double len2 = dv.squaredNorm();
                   double dot = (P - A).dot(dv);
                   V2 Q;
                   bool atEnd;
                   if (dot <= 0.0) { Q = A; atEnd = true; }
                   else if (dot >= len2) { Q = B; atEnd = true; }
                   else { Q = A + (dot / len2) * dv; atEnd = false; }
                   double dist = (P - Q).norm();
                   auto req = harness::topic_problem("geom.point_segment_distance", {
                        {"point", gpt(P.x(), P.y())},
                        {"a", gpt(A.x(), A.y())}, {"b", gpt(B.x(), B.y())}});
                   harness::cjson exp = {{"closest", js_pt(Q.x(), Q.y())},
                                         {"distance", dist},
                                         {"at_endpoint", atEnd ? "yes" : "no"}};
                   return harness::make_problem_contract("C2.10_point_segment_distance", req, exp.dump(), "named_values", 1e-7, 1e-7);
               });
    });

    // C2.11 Parallel lines and angle bisectors: 10
    harness::lazy_loop("geometry", 5, [=](int i) mutable {
        Rng rng = rng_for("geo-c2-11-" + std::to_string(i));
        V2 n(rng.uniform_int(-4, 4), rng.uniform_int(-4, 4));
        if (n.norm() < 1e-9) n = V2(1, 1);
        double c1 = rng.uniform_int(-5, 5);
        double gap = 1.0 + 0.5 * (i % 4);
        double c2 = c1 + gap * n.norm();
        ad.add("C2.11_parallel_line_distance", "easy",
               "Compute distance between parallel lines and verify angle bisector locus",
               "n=(" + fmt(n.x()) + "," + fmt(n.y()) + "), gap=" + fmt(gap),
               "parallel line distance", "Eigen normal distance + equidistant bisector checks",
               [=]() -> Outcome {
                   double dist = std::fabs(c2 - c1) / n.norm();
                   check_close(dist, gap, 1e-12, "parallel distance");
                   V2 P = (c1 / n.squaredNorm()) * n;
                   double d2 = std::fabs(n.dot(P) - c2) / n.norm();
                   check_close(d2, gap, 1e-12, "point on line1 to line2");
                   V2 mid = ((c1 + c2) / 2.0 / n.squaredNorm()) * n;
                   double e1 = std::fabs(n.dot(mid) - c1) / n.norm();
                   double e2 = std::fabs(n.dot(mid) - c2) / n.norm();
                   check_close(e1, e2, 1e-12, "midline equidistant");
                   return {"dist=" + fmt(dist), "normal distance + bisector"};
               },
               [=]() -> harness::ProblemContract {
                   auto req = harness::topic_problem("geom.parallel_line_distance", {
                        {"a1", gnum(n.x())}, {"b1", gnum(n.y())}, {"c1", gnum(-c1)},
                        {"a2", gnum(n.x())}, {"b2", gnum(n.y())}, {"c2", gnum(-c2)}});
                   harness::cjson exp = {{"scale", 1.0}, {"distance", gap}};
                   return harness::make_problem_contract("C2.11_parallel_line_distance", req, exp.dump(), "named_values", 1e-6, 1e-6);
               });
    });
}

} // namespace

void register_geometry_c1c2() {
    register_C1();
    register_C2();
}
