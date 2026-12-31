// SPDX-License-Identifier: GPL-3.0-or-later
// geometry_ext suite registration part 1.
#include "geometry_ext_helpers.hpp"

namespace {


// ---------------------------------------------------------------------------
// 3D solid geometry (20)
// ---------------------------------------------------------------------------
void register_geo_solid3d() {
    Adder ad(0);
    harness::lazy_loop("geometry", 20, [=](int i) mutable {
        Rng rng = rng_for("geo-ext-solid-" + std::to_string(i));
        int kind = i % 4;
        if (kind == 0) {
            V3 n(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            if (n.norm() < 0.5) n = V3(1, 2, -1);
            double d = rng.uniform_int(-4, 4);
            V3 p(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            ad.add("Geometry3D.Planes", "intermediate",
                   "Distance from a 3D point to a plane and orthogonal projection",
                   "plane n=" + std::to_string(int(n(0))) + "," + std::to_string(int(n(1))) +
                       "," + std::to_string(int(n(2))) + ", d=" + fmt(d),
                   "q=p-((n.p-d)/|n|^2)n on plane, distance |n.p-d|/|n|",
                   "Eigen::Vector3d dot/cross arithmetic",
                   [=]() -> Outcome {
                       double dist = std::abs(n.dot(p) - d) / n.norm();
                       V3 q = p - ((n.dot(p) - d) / n.squaredNorm()) * n;
                       check_true(std::abs(n.dot(q) - d) <= 1e-9 * (1.0 + std::abs(d)),
                                  "projection not on plane");
                       check_true((p - q).cross(n).norm() <= 1e-9 * (1.0 + p.norm()),
                                  "projection direction not normal");
                       check_true(std::abs((p - q).norm() - dist) <= 1e-9 * (1.0 + dist),
                                  "point-plane distance mismatch");
                       return {"dist=" + fmt(dist), "Eigen point-plane distance"};
                   },
                   [=]() -> harness::ProblemContract {
                       double n2 = n.squaredNorm();
                       V3 p0 = (d / n2) * n;
                       double t = (d - n.dot(p)) / n2;
                       V3 q = p + t * n;
                       long long n2ll = std::llround(n2);
                       long long dll = std::llround(d);
                       auto p0frac = [&](double comp) {
                           return frac_text(dll * std::llround(comp), n2ll);
                       };
                       auto req = harness::topic_problem("geom.line_plane_3d", {{"case", "line_plane"},
                            {"x0", p0frac(n.x())}, {"y0", p0frac(n.y())},
                            {"z0", p0frac(n.z())},
                            {"nx", grat(n.x(), 100)}, {"ny", grat(n.y(), 100)},
                            {"nz", grat(n.z(), 100)},
                            {"lx", grat(p.x(), 100)}, {"ly", grat(p.y(), 100)},
                            {"lz", grat(p.z(), 100)},
                            {"dx", grat(n.x(), 100)}, {"dy", grat(n.y(), 100)},
                            {"dz", grat(n.z(), 100)}});
                       harness::cjson exp = {{"t", t}, {"intersection", v3_json(q)}};
                       return harness::make_problem_contract("Geometry3D.Planes", req, exp.dump(), "named_values", 1e-7, 1e-7);
                   });
        } else if (kind == 1) {
            V3 p0(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            V3 dvec(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            if (dvec.norm() < 0.5) dvec = V3(1, -1, 2);
            V3 q(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            ad.add("Geometry3D.Lines", "intermediate",
                   "Distance from a point to a 3D line and closest-point projection",
                   "line p0+t d, point q", "projection t=(q-p0).d/|d|^2, residual orthogonal to d",
                   "Eigen::Vector3d arithmetic",
                   [=]() -> Outcome {
                       double t = (q - p0).dot(dvec) / dvec.squaredNorm();
                       V3 proj = p0 + t * dvec;
                       double dist = (q - proj).norm();
                       check_true(std::abs((q - proj).dot(dvec)) <= 1e-9 * (1.0 + q.norm() * dvec.norm()),
                                  "point-line residual not perpendicular");
                       double formula = (q - p0).cross(dvec).norm() / dvec.norm();
                       check_true(std::abs(dist - formula) <= 1e-9 * (1.0 + formula),
                                  "point-line distance formula mismatch");
                       check_true(t >= -1e9 && std::isfinite(t), "line parameter invalid");
                       return {"dist=" + fmt(dist), "Eigen point-line distance"};
                   },
                   [=]() -> harness::ProblemContract {
                       double d2 = dvec.squaredNorm();
                       double t = (q - p0).dot(dvec) / d2;
                       V3 proj = p0 + t * dvec;
                       double dist = (q - proj).norm();
                       auto req = harness::topic_problem("geom.line_plane_3d", {{"case", "point_line_3d"},
                            {"x0", grat(q.x(), 100)}, {"y0", grat(q.y(), 100)},
                            {"z0", grat(q.z(), 100)},
                            {"lx", grat(p0.x(), 100)}, {"ly", grat(p0.y(), 100)},
                            {"lz", grat(p0.z(), 100)},
                            {"dx", grat(dvec.x(), 100)}, {"dy", grat(dvec.y(), 100)},
                            {"dz", grat(dvec.z(), 100)}});
                       harness::cjson exp = {{"t", t},
                                             {"projection", v3_json(proj)},
                                             {"distance", dist}};
                       return harness::make_problem_contract("Geometry3D.Lines", req, exp.dump(), "named_values", 1e-7, 1e-7);
                   });
        } else if (kind == 2) {
            V3 p1(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            V3 p2(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            V3 d1(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            V3 d2(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            if (d1.norm() < 0.5) d1 = V3(1, 0, 1);
            if (d2.norm() < 0.5 || (d1.cross(d2)).norm() < 0.5) d2 = V3(0, 1, -1);
            ad.add("Geometry3D.SkewLines", "advanced",
                   "Shortest distance between two non-parallel 3D lines",
                   "lines p1+s d1 and p2+t d2", "distance |(p2-p1).(d1 x d2)|/|d1 x d2|",
                   "Eigen::Vector3d cross/dot",
                   [=]() -> Outcome {
                       V3 cr = d1.cross(d2);
                       check_true(cr.norm() > 0.2, "lines unexpectedly parallel");
                       double dist = std::abs((p2 - p1).dot(cr)) / cr.norm();
                       V3 nrm = cr.normalized();
                       check_true(std::abs((p2 - p1).dot(nrm)) <= dist + 1e-9,
                                  "distance projection bound");
                       check_true(std::abs(nrm.dot(d1)) <= 1e-9 && std::abs(nrm.dot(d2)) <= 1e-9,
                                  "common perpendicular not orthogonal");
                       // Solve closest points s,t from (p1+s d1 - p2 - t d2) orthogonal to d1,d2.
                       double a = d1.dot(d1), b = d1.dot(d2), c = d2.dot(d2);
                       double rhs1 = (p2 - p1).dot(d1), rhs2 = (p2 - p1).dot(d2);
                       double det = a * c - b * b;
                       double s = (rhs1 * c - b * rhs2) / det;
                       double t = (b * rhs1 - a * rhs2) / det;
                       V3 q1 = p1 + s * d1, q2 = p2 + t * d2;
                       check_true(std::abs((q1 - q2).norm() - dist) <= 1e-8 * (1.0 + dist),
                                  "closest-point distance mismatch");
                       return {"dist=" + fmt(dist), "Eigen skew-line distance"};
                   },
                   [=]() -> harness::ProblemContract {
                       V3 cr = d1.cross(d2);
                       double dist = std::abs((p2 - p1).dot(cr)) / cr.norm();
                       double a = d1.dot(d1), b = d1.dot(d2), c = d2.dot(d2);
                       double rhs1 = (p2 - p1).dot(d1), rhs2 = (p2 - p1).dot(d2);
                       double det = a * c - b * b;
                       double s = (rhs1 * c - b * rhs2) / det;
                       double t = (b * rhs1 - a * rhs2) / det;
                       V3 q1 = p1 + s * d1, q2 = p2 + t * d2;
                       auto req = harness::topic_problem("geom.line_plane_3d", {{"case", "skew"},
                            {"lx", grat(p1.x(), 100)}, {"ly", grat(p1.y(), 100)},
                            {"lz", grat(p1.z(), 100)},
                            {"dx", grat(d1.x(), 100)}, {"dy", grat(d1.y(), 100)},
                            {"dz", grat(d1.z(), 100)},
                            {"mx", grat(p2.x(), 100)}, {"my", grat(p2.y(), 100)},
                            {"mz", grat(p2.z(), 100)},
                            {"ex", grat(d2.x(), 100)}, {"ey", grat(d2.y(), 100)},
                            {"ez", grat(d2.z(), 100)}});
                       harness::cjson exp = {{"distance", dist},
                                             {"foot1", v3_json(q1)},
                                             {"foot2", v3_json(q2)}};
                       return harness::make_problem_contract("Geometry3D.SkewLines", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else {
            V3 A(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            V3 B = A + V3(1 + (i % 2), 0.5, 0);
            V3 C = A + V3(0, 2 + (i % 3), 0.25);
            V3 D = A + V3(0.2, 0.3, 1.5 + (i % 2));
            ad.add("Geometry3D.Tetrahedron", "intermediate",
                   "Tetrahedron volume via scalar triple product and base-angle formula",
                   "4 vertices in R^3", "V=|det(B-A,C-A,D-A)|/6 = base area * height / 3",
                   "Eigen determinant/cross-product geometry",
                   [=]() -> Outcome {
                       V3 b = B - A, c = C - A, d = D - A;
                       double det = b.dot(c.cross(d));
                       double vol = std::abs(det) / 6.0;
                       check_true(vol > 1e-3, "degenerate tetrahedron");
                       V3 normal = b.cross(c);
                       double base = 0.5 * normal.norm();
                       double height = std::abs(d.dot(normal)) / normal.norm();
                       check_true(std::abs(base * height / 3.0 - vol) <= 1e-10 * (1.0 + vol),
                                  "trapezoid volume formula mismatch");
                       double area_sum = 0.5 * ((B - A).cross(C - A).norm() +
                                                (B - A).cross(D - A).norm() +
                                                (C - A).cross(D - A).norm() +
                                                (C - B).cross(D - B).norm());
                       check_true(area_sum > 0.0, "surface area must be positive");
                       V3 centroid = (A + B + C + D) / 4.0;
                       check_true(std::isfinite(centroid.norm()), "centroid invalid");
                       return {"volume=" + fmt(vol), "Eigen tetrahedron geometry"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto snapv = [](const V3& p) {
                           return V3(gsnap(p.x(), 100), gsnap(p.y(), 100), gsnap(p.z(), 100));
                       };
                       V3 As = snapv(A), Bs = snapv(B), Cs = snapv(C), Ds = snapv(D);
                       V3 b = Bs - As, c = Cs - As, d = Ds - As;
                       double vol = std::abs(b.dot(c.cross(d))) / 6.0;
                       double area = 0.5 * ((Bs - As).cross(Cs - As).norm() +
                                            (Bs - As).cross(Ds - As).norm() +
                                            (Cs - As).cross(Ds - As).norm() +
                                            (Cs - Bs).cross(Ds - Bs).norm());
                       auto pt3 = [](const V3& q) {
                           return harness::cjson::array(
                               {grat(q.x(), 100), grat(q.y(), 100), grat(q.z(), 100)});
                       };
                       auto req = harness::topic_problem("geom.tetrahedron_metrics", {
                            {"vertices", harness::cjson::array(
                                {pt3(As), pt3(Bs), pt3(Cs), pt3(Ds)})}});
                       harness::cjson exp = {{"volume", vol}, {"surface_area", area}};
                       return harness::make_problem_contract("Geometry3D.Tetrahedron", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        }
    });
}


// ---------------------------------------------------------------------------
// 3D lines, planes and spheres (20)
// ---------------------------------------------------------------------------
void register_geo_planes_spheres() {
    Adder ad(0);
    harness::lazy_loop("geometry", 20, [=](int i) mutable {
        Rng rng = rng_for("geo-ext-ps-" + std::to_string(i));
        int kind = i % 4;
        if (kind == 0) {
            V3 n1(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            V3 n2(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            if (n1.norm() < 0.5) n1 = V3(1, 0, 0);
            if (n2.norm() < 0.5 || n1.cross(n2).norm() < 0.5) n2 = V3(0, 1, 0);
            double d1 = rng.uniform_int(-3, 3), d2 = rng.uniform_int(-3, 3);
            ad.add("Geometry3D.PlaneIntersection", "intermediate",
                   "Intersection line of two non-parallel planes",
                   "n1.x=d1, n2.x=d2", "line direction n1 x n2 through a point satisfying both planes",
                   "Eigen vector triple product + dot residuals",
                   [=]() -> Outcome {
                       V3 u = n1.cross(n2);
                       check_true(u.norm() > 0.2, "planes nearly parallel");
                       V3 x0 = (d1 * n2 - d2 * n1).cross(u) / u.squaredNorm();
                       check_true(std::abs(n1.dot(x0) - d1) <= 1e-9 * (1.0 + std::abs(d1)),
                                  "intersection point not on plane 1");
                       check_true(std::abs(n2.dot(x0) - d2) <= 1e-9 * (1.0 + std::abs(d2)),
                                  "intersection point not on plane 2");
                       V3 q = x0 + 0.7 * u;
                       check_true(std::abs(n1.dot(q) - d1) <= 1e-9 && std::abs(n2.dot(q) - d2) <= 1e-9,
                                  "line point does not stay in both planes");
                       check_true(std::abs(u.dot(n1)) <= 1e-9 && std::abs(u.dot(n2)) <= 1e-9,
                                  "line direction not parallel to both planes");
                       return {"|dir|=" + fmt(u.norm()), "Eigen plane-plane intersection"};
                   },
                   [=]() -> harness::ProblemContract {
                       V3 u = n1.cross(n2);
                       V3 x0 = (d1 * n2 - d2 * n1).cross(u) / u.squaredNorm();
                       V3 p1 = (d1 / n1.squaredNorm()) * n1;
                       V3 p2 = (d2 / n2.squaredNorm()) * n2;
                       long long s1 = std::llround(n1.squaredNorm());
                       long long s2 = std::llround(n2.squaredNorm());
                       long long d1ll = std::llround(d1), d2ll = std::llround(d2);
                       auto frac1 = [&](double comp) {
                           return frac_text(d1ll * std::llround(comp), s1);
                       };
                       auto frac2 = [&](double comp) {
                           return frac_text(d2ll * std::llround(comp), s2);
                       };
                       auto req = harness::topic_problem("geom.line_plane_3d", {{"case", "plane_plane"},
                            {"nx", grat(n1.x(), 100)}, {"ny", grat(n1.y(), 100)},
                            {"nz", grat(n1.z(), 100)},
                            {"x1", frac1(n1.x())}, {"y1", frac1(n1.y())},
                            {"z1", frac1(n1.z())},
                            {"ex", grat(n2.x(), 100)}, {"ey", grat(n2.y(), 100)},
                            {"ez", grat(n2.z(), 100)},
                            {"x2", frac2(n2.x())}, {"y2", frac2(n2.y())},
                            {"z2", frac2(n2.z())}});
                       harness::cjson exp = {{"point", v3_json(x0)},
                                             {"direction", v3_json(u)}};
                       return harness::make_problem_contract("Geometry3D.PlaneIntersection", req, exp.dump(), "named_values", 1e-7, 1e-7);
                   });
        } else if (kind == 1) {
            V3 c(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            double R = 1.0 + 0.4 * (i % 4);
            V3 dir(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            if (dir.norm() < 0.5) dir = V3(1, 1, 0);
            dir.normalize();
            V3 p = c + V3(0.2, -0.3, 0.1);
            ad.add("Geometry3D.LineSphere", "advanced",
                   "Intersect a 3D line with a sphere via the quadratic equation",
                   "sphere center c, radius R=" + fmt(R) + ", line p+t d",
                   "two roots satisfy ||p+t d-c||=R and lie on the line",
                   "Eigen quadratic discriminant + residual checks",
                   [=]() -> Outcome {
                       V3 oc = p - c;
                       double A = dir.squaredNorm();
                       double B = 2.0 * dir.dot(oc);
                       double C = oc.squaredNorm() - R * R;
                       double disc = B * B - 4.0 * A * C;
                       check_true(disc >= 0.0, "constructed line should hit sphere");
                       double t1 = (-B - std::sqrt(disc)) / (2.0 * A);
                       double t2 = (-B + std::sqrt(disc)) / (2.0 * A);
                       V3 q1 = p + t1 * dir, q2 = p + t2 * dir;
                       check_true(std::abs((q1 - c).norm() - R) <= 1e-8 * (1.0 + R),
                                  "first intersection not on sphere");
                       check_true(std::abs((q2 - c).norm() - R) <= 1e-8 * (1.0 + R),
                                  "second intersection not on sphere");
                       check_true((q1 - p).cross(dir).norm() <= 1e-8 * (1.0 + (q1 - p).norm()),
                                  "first intersection not on line");
                       check_true(std::abs(t1 - t2) >= 0.0, "root ordering failed");
                       return {"disc=" + fmt(disc), "Eigen line-sphere intersection"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto snapv = [](const V3& p) {
                           return V3(gsnap(p.x(), 100), gsnap(p.y(), 100), gsnap(p.z(), 100));
                       };
                       V3 cs = snapv(c), ps = snapv(p);
                       double Rs = gsnap(R, 100);
                       V3 ds(gsnap(dir.x(), 100), gsnap(dir.y(), 100), gsnap(dir.z(), 100));
                       V3 oc = ps - cs;
                       double Aa = ds.squaredNorm();
                       double Bb = 2.0 * ds.dot(oc);
                       double Cc = oc.squaredNorm() - Rs * Rs;
                       double disc = Bb * Bb - 4.0 * Aa * Cc;
                       double sq = std::sqrt(std::max(0.0, disc));
                       double t1 = (-Bb - sq) / (2.0 * Aa);
                       double t2 = (-Bb + sq) / (2.0 * Aa);
                       V3 I1 = ps + t1 * ds, I2 = ps + t2 * ds;
                       auto req = harness::topic_problem("geom.sphere_3d", {{"case", "line_sphere"},
                            {"cx", grat(cs.x(), 100)}, {"cy", grat(cs.y(), 100)},
                            {"cz", grat(cs.z(), 100)}, {"r", grat(Rs, 100)},
                            {"x0", grat(ps.x(), 100)}, {"y0", grat(ps.y(), 100)},
                            {"z0", grat(ps.z(), 100)},
                            {"dx", grat(ds.x(), 100)}, {"dy", grat(ds.y(), 100)},
                            {"dz", grat(ds.z(), 100)}});
                       harness::cjson exp = {{"t1", t1}, {"t2", t2},
                                             {"I1", v3_json(I1)}, {"I2", v3_json(I2)}};
                       return harness::make_problem_contract("Geometry3D.LineSphere", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else if (kind == 2) {
            V3 A(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            V3 B = A + V3(1, 0, 0), C = A + V3(0, 1, 1);
            V3 P(rng.uniform_int(-3, 3), rng.uniform_int(-3, 3), rng.uniform_int(-3, 3));
            ad.add("Geometry3D.PlaneFromPoints", "easy",
                   "Plane through three points and point-to-plane distance",
                   "A,B,C noncollinear; point P", "normal (B-A)x(C-A), equation n.(x-A)=0",
                   "Eigen cross/dot geometry",
                   [=]() -> Outcome {
                       V3 n = (B - A).cross(C - A);
                       check_true(n.norm() > 0.5, "collinear defining points");
                       double d = n.dot(A);
                       check_true(std::abs(n.dot(B) - d) <= 1e-9 && std::abs(n.dot(C) - d) <= 1e-9,
                                  "defining points not on plane");
                       double dist = std::abs(n.dot(P) - d) / n.norm();
                       double expected = std::abs((P - A).dot(n.normalized()));
                       check_true(std::abs(dist - expected) <= 1e-9, "plane distance mismatch");
                       return {"dist=" + fmt(dist), "Eigen plane through three points"};
                   },
                   [=]() -> harness::ProblemContract {
                       V3 n = (B - A).cross(C - A);
                       auto req = harness::topic_problem("geom.line_plane_3d", {{"case", "plane3points"},
                            {"x1", grat(A.x(), 100)}, {"y1", grat(A.y(), 100)},
                            {"z1", grat(A.z(), 100)},
                            {"x2", grat(B.x(), 100)}, {"y2", grat(B.y(), 100)},
                            {"z2", grat(B.z(), 100)},
                            {"x3", grat(C.x(), 100)}, {"y3", grat(C.y(), 100)},
                            {"z3", grat(C.z(), 100)}});
                       harness::cjson exp = {{"normal", v3_json(n)}};
                       return harness::make_problem_contract("Geometry3D.PlaneFromPoints", req, exp.dump(), "named_values", 1e-7, 1e-7);
                   });
        } else {
            V3 A(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            V3 B = A + V3(2, 0, 0), C = A + V3(0, 3, 0), D = A + V3(0, 0, 4);
            ad.add("Geometry3D.SphereFromPoints", "advanced",
                   "Sphere through four non-coplanar 3D points via linear system",
                   "A and axis-offset points B,C,D", "equal distance from solved center; equation satisfied",
                   "Eigen FullPivLU linear solve + distance residuals",
                   [=]() -> Outcome {
                       Mat M(3, 3);
                       Vec rhs(3);
                       M.row(0) = 2.0 * (B - A).transpose();
                       M.row(1) = 2.0 * (C - A).transpose();
                       M.row(2) = 2.0 * (D - A).transpose();
                       rhs(0) = B.squaredNorm() - A.squaredNorm();
                       rhs(1) = C.squaredNorm() - A.squaredNorm();
                       rhs(2) = D.squaredNorm() - A.squaredNorm();
                       Vec center_v = M.fullPivLu().solve(rhs);
                       V3 center = center_v;
                       double R = (center - A).norm();
                       check_true(R > 0.5, "degenerate sphere");
                       check_true(std::abs((center - B).norm() - R) <= 1e-8 * (1.0 + R) &&
                                  std::abs((center - C).norm() - R) <= 1e-8 * (1.0 + R) &&
                                  std::abs((center - D).norm() - R) <= 1e-8 * (1.0 + R),
                                  "sphere points not equidistant from center");
                       return {"R=" + fmt(R), "Eigen sphere through four points"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto snapv = [](const V3& p) {
                           return V3(gsnap(p.x(), 100), gsnap(p.y(), 100), gsnap(p.z(), 100));
                       };
                       V3 As = snapv(A), Bs = snapv(B), Cs = snapv(C), Ds = snapv(D);
                       Mat M(3, 3);
                       Vec rhs(3);
                       M.row(0) = 2.0 * (Bs - As).transpose();
                       M.row(1) = 2.0 * (Cs - As).transpose();
                       M.row(2) = 2.0 * (Ds - As).transpose();
                       rhs(0) = Bs.squaredNorm() - As.squaredNorm();
                       rhs(1) = Cs.squaredNorm() - As.squaredNorm();
                       rhs(2) = Ds.squaredNorm() - As.squaredNorm();
                       V3 center = M.fullPivLu().solve(rhs);
                       double rad = (center - As).norm();
                       auto req = harness::topic_problem("geom.sphere_3d", {{"case", "through4"},
                            {"px1", grat(As.x(), 100)}, {"py1", grat(As.y(), 100)},
                            {"pz1", grat(As.z(), 100)},
                            {"px2", grat(Bs.x(), 100)}, {"py2", grat(Bs.y(), 100)},
                            {"pz2", grat(Bs.z(), 100)},
                            {"px3", grat(Cs.x(), 100)}, {"py3", grat(Cs.y(), 100)},
                            {"pz3", grat(Cs.z(), 100)},
                            {"px4", grat(Ds.x(), 100)}, {"py4", grat(Ds.y(), 100)},
                            {"pz4", grat(Ds.z(), 100)}});
                       harness::cjson exp = {{"center", v3_json(center)}, {"radius", rad}};
                       return harness::make_problem_contract("Geometry3D.SphereFromPoints", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        }
    });
}


// ---------------------------------------------------------------------------
// Quaternions and SO(3) (20)
// ---------------------------------------------------------------------------
void register_geo_quaternions() {
    Adder ad(0);
    harness::lazy_loop("geometry", 20, [=](int i) mutable {
        Rng rng = rng_for("geo-ext-quat-" + std::to_string(i));
        int kind = i % 4;
        Eigen::Quaterniond q1(1.0 + 0.3 * rng.uniform_real(-1, 1),
                              0.4 * rng.uniform_int(-2, 2), 0.4 * rng.uniform_int(-2, 2),
                              0.4 * rng.uniform_int(-2, 2));
        Eigen::Quaterniond q2(1.0 + 0.2 * rng.uniform_real(-1, 1),
                              0.3 * rng.uniform_int(-2, 2), 0.3 * rng.uniform_int(-2, 2),
                              0.5 * rng.uniform_int(-2, 2));
        q1.normalize();
        q2.normalize();
        if (kind == 0) {
            ad.add("Geometry3D.QuaternionSO3", "advanced",
                   "Quaternion multiplication corresponds to SO(3) rotation composition",
                   "random unit quaternions q1,q2", "R(q1 q2)=R(q1) R(q2), R in SO(3)",
                   "Eigen::Quaterniond + Matrix3d products",
                   [=]() -> Outcome {
                       Mat R1 = q1.toRotationMatrix(), R2 = q2.toRotationMatrix();
                       Mat R12 = (q1 * q2).toRotationMatrix();
                       check_true((R12 - R1 * R2).norm() <= 1e-9, "quaternion composition mismatch");
                       check_true((R12 * R12.transpose() - Mat::Identity(3, 3)).norm() <= 1e-9,
                                  "composed rotation not orthogonal");
                       check_true(std::abs(R12.determinant() - 1.0) <= 1e-9, "rotation det != 1");
                       check_true((q1.inverse() * q1).angularDistance(Eigen::Quaterniond::Identity()) < 1e-9,
                                  "quaternion inverse failed");
                       return {"det=" + fmt(R12.determinant()), "Eigen quaternion rotation composition"};
                   },
                   [=]() -> harness::ProblemContract {
                       Mat R1 = q1.toRotationMatrix(), R2 = q2.toRotationMatrix();
                       Mat R12 = R1 * R2;
                       V3 v = R1.col(0);
                       Eigen::Quaterniond q12 = (q1 * q2).normalized();
                       auto req = harness::topic_problem("geom.transform_3d", {{"kind", "so3"}, {"q", q_csv(q12)}, {"v", csv3_val(v)}});
                       harness::cjson exp = {{"matrix", harness::mat_json(R12)},
                                             {"R_v", v3_json(R12 * v)}};
                       return harness::make_problem_contract("Geometry3D.QuaternionSO3", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else if (kind == 1) {
            V3 axis(rng.uniform_int(-2, 2), rng.uniform_int(-2, 2), rng.uniform_int(-2, 2));
            if (axis.norm() < 0.5) axis = V3(1, 0, 0);
            axis.normalize();
            double theta = 0.4 + 0.25 * (i % 5);
            ad.add("Geometry3D.Rodrigues", "advanced",
                   "Axis-angle quaternion rotation matrix equals Rodrigues formula",
                   "axis unit vector, angle=" + fmt(theta),
                   "R=I cos(theta)+sin(theta)[axis]_x+(1-cos(theta))aa^T, axis fixed",
                   "Eigen Quaterniond(AngleAxis) + Rodrigues formula",
                   [=]() -> Outcome {
                       Eigen::Quaterniond q(Eigen::AngleAxisd(theta, axis));
                       Mat R = q.toRotationMatrix();
                       Mat K = Mat::Zero(3, 3);
                       K(0, 1) = -axis(2); K(0, 2) = axis(1);
                       K(1, 0) = axis(2); K(1, 2) = -axis(0);
                       K(2, 0) = -axis(1); K(2, 1) = axis(0);
                       Mat Rrod = Mat::Identity(3, 3) * std::cos(theta) +
                                  std::sin(theta) * K +
                                  (1.0 - std::cos(theta)) * (axis * axis.transpose());
                       check_true((R - Rrod).norm() <= 1e-9, "Rodrigues formula mismatch");
                       check_true((R * axis - axis).norm() <= 1e-9, "rotation axis not fixed");
                       check_true(std::abs(R.trace() - (1.0 + 2.0 * std::cos(theta))) <= 1e-9,
                                  "rotation trace formula mismatch");
                       return {"trace=" + fmt(R.trace()), "Eigen Rodrigues rotation"};
                   },
                   [=]() -> harness::ProblemContract {
                       Eigen::Quaterniond q(Eigen::AngleAxisd(theta, axis));
                       Eigen::Quaterniond qn = q.normalized();
                       Mat R = q.toRotationMatrix();
                       auto req = harness::topic_problem("geom.transform_3d", {{"kind", "so3"}, {"q", q_csv(qn)}, {"v", csv3_val(axis)}});
                       harness::cjson exp = {{"matrix", harness::mat_json(R)},
                                             {"R_v", v3_json(axis)}};
                       return harness::make_problem_contract("Geometry3D.Rodrigues", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else if (kind == 2) {
            double t = 0.25 + 0.15 * (i % 5);
            ad.add("Geometry3D.QuaternionSlerp", "advanced",
                   "Spherical linear interpolation between unit quaternions",
                   "unit q1,q2, t=" + fmt(t), "slerp(0)=q1, slerp(1)=q2, unit norm, constant angular speed",
                   "Eigen Quaterniond::slerp + angularDistance",
                   [=]() -> Outcome {
                       Eigen::Quaterniond qm = q1.slerp(t, q2);
                       check_true(std::abs(qm.norm() - 1.0) <= 1e-9, "slerp result not unit");
                       Eigen::Quaterniond q0 = q1.slerp(0.0, q2);
                       Eigen::Quaterniond qone = q1.slerp(1.0, q2);
                       check_true(q0.angularDistance(q1) <= 1e-9 && qone.angularDistance(q2) <= 1e-9,
                                  "slerp endpoints mismatch");
                       double a1 = q1.angularDistance(qm);
                       double a2 = qm.angularDistance(q2);
                       double ratio = a1 / (a1 + a2);
                       check_true(std::abs(ratio - t) <= 1e-5, "slerp angular speed not constant");
                       check_true(std::abs(qm.dot(q1)) <= 1.0 + 1e-12, "slerp dot out of range");
                       return {"angle=" + fmt(a1), "Eigen quaternion slerp"};
                   },
                   [=]() -> harness::ProblemContract {
                       double tq = gsnap(t, 100);
                       Eigen::Quaterniond qm = q1.slerp(tq, q2);
                       double dot = q1.w() * q2.w() + q1.x() * q2.x() +
                                    q1.y() * q2.y() + q1.z() * q2.z();
                       double omega = std::acos(std::max(-1.0, std::min(1.0, std::fabs(dot))));
                       bool flipped = dot < 0.0;
                       auto req = harness::topic_problem("geom.transform_3d", {{"kind", "slerp"}, {"q1", q_csv(q1)}, {"q2", q_csv(q2)},
                            {"t", grat(tq, 100)}});
                       harness::cjson exp = {{"q_t", v4_json(qm)},
                                             {"omega", omega},
                                             {"flipped", flipped}};
                       return harness::make_problem_contract("Geometry3D.QuaternionSlerp", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else {
            V3 u(rng.uniform_int(-2, 2) + 0.3, rng.uniform_int(-2, 2) + 0.2,
                 rng.uniform_int(-2, 2) - 0.1);
            V3 v(rng.uniform_int(-2, 2) - 0.2, rng.uniform_int(-2, 2) + 0.4,
                 rng.uniform_int(-2, 2) + 0.2);
            if (u.norm() < 0.3) u = V3(1, 0.2, 0.3);
            if (v.norm() < 0.3) v = V3(0.2, 1, -0.3);
            ad.add("Geometry3D.RotationBetweenVectors", "intermediate",
                   "Quaternion from two vectors rotates one unit direction to the other",
                   "u and v 3-vectors", "q=FromTwoVectors(u,v): q u/|u| = v/|v|, q unit",
                   "Eigen::Quaterniond::FromTwoVectors + toRotationMatrix",
                   [=]() -> Outcome {
                       Eigen::Quaterniond q = Eigen::Quaterniond::FromTwoVectors(u, v);
                       V3 un = u.normalized(), vn = v.normalized();
                       V3 mapped = q * un;
                       check_true((mapped - vn).norm() <= 1e-8, "FromTwoVectors rotation mismatch");
                       check_true(std::abs(q.norm() - 1.0) <= 1e-9, "FromTwoVectors quaternion not unit");
                       Mat R = q.toRotationMatrix();
                       check_true((R * u.normalized() - vn).norm() <= 1e-8,
                                  "rotation matrix does not map direction");
                       return {"angle=" + fmt(q.angularDistance(Eigen::Quaterniond::Identity())),
                               "Eigen FromTwoVectors"};
                   },
                   [=]() -> harness::ProblemContract {
                       V3 uq(gsnap(u.x(), 100), gsnap(u.y(), 100), gsnap(u.z(), 100));
                       V3 vq(gsnap(v.x(), 100), gsnap(v.y(), 100), gsnap(v.z(), 100));
                       Eigen::Quaterniond q = Eigen::Quaterniond::FromTwoVectors(uq, vq);
                       Mat R = q.toRotationMatrix();
                       auto req = harness::topic_problem("geom.transform_3d", {{"kind", "rotation_between"},
                            {"u", csv3_val(uq)}, {"v", csv3_val(vq)}});
                       harness::cjson exp = {{"matrix", harness::mat_json(R)},
                                             {"R_u", v3_json(vq.normalized())}};
                       return harness::make_problem_contract("Geometry3D.RotationBetweenVectors", req, exp.dump(), "named_values", 1e-5, 1e-5);
                   });
        }
    });
}

} // namespace

void mb_geometry_ext_part2();

void register_geometry_ext() {
    register_geo_solid3d();
    register_geo_planes_spheres();
    register_geo_quaternions();
    mb_geometry_ext_part2();
}
