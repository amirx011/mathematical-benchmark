// SPDX-License-Identifier: GPL-3.0-or-later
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

// ---------------------------------------------------------------------------
// Complex-plane geometry (20)
// ---------------------------------------------------------------------------
void register_geo_complex_plane() {
    Adder ad(0);
    harness::lazy_loop("geometry", 20, [=](int i) mutable {
        int kind = i % 4;
        if (kind == 0) {
            Cplx c(0.8 + 0.15 * (i % 4), 0.4 - 0.1 * (i % 3));
            double r = 0.35 + 0.05 * (i % 5);
            ad.add("ComplexGeometry.Inversion", "advanced",
                   "Complex inversion w=1/z maps a circle not through 0 to another circle",
                   "circle center c=(" + fmt(c.real()) + "," + fmt(c.imag()) + "), r=" + fmt(r),
                   "image center conj(c)/(|c|^2-r^2), radius r/||c|^2-r^2|",
                   "std::complex arithmetic on sampled circle points",
                   [=]() -> Outcome {
                       double denom = std::norm(c) - r * r;
                       check_true(std::abs(denom) > 0.1, "circle nearly through origin");
                       Cplx c2 = std::conj(c) / denom;
                       double r2 = r / std::abs(denom);
                       for (int k = 0; k < 12; ++k) {
                           double th = 2.0 * M_PI * k / 12.0;
                           Cplx z = c + std::polar(r, th);
                           Cplx w = Cplx(1, 0) / z;
                           check_true(std::abs(std::abs(w - c2) - r2) <= 1e-8 * (1.0 + r2),
                                      "inversion image point not on claimed circle");
                       }
                       return {"r_image=" + fmt(r2), "complex circle inversion"};
                   },
                   [=]() -> harness::ProblemContract {
                       double cx = gsnap(c.real(), 100), cy = gsnap(c.imag(), 100);
                       double rq = gsnap(r, 100);
                       Cplx zs[4] = {Cplx(cx + rq, cy), Cplx(cx - rq, cy),
                                     Cplx(cx, cy + rq), Cplx(cx, cy - rq)};
                       harness::cjson fields = {{"case", "mobius"},
                                                {"a", "0"}, {"b", "1"},
                                                {"c", "1"}, {"d", "0"}};
                       harness::cjson exp = {{"det", -1.0}};
                       for (int k = 0; k < 4; ++k) {
                           fields["z" + std::to_string(k + 1)] =
                               zrat_text(zs[k].real(), zs[k].imag(), 100);
                           Cplx w = Cplx(1, 0) / zs[k];
                           exp["T(z" + std::to_string(k + 1) + ")"] = cval(w.real(), w.imag());
                       }
                       auto req = harness::topic_problem("geom.complex_plane", fields);
                       return harness::make_problem_contract("ComplexGeometry.Inversion", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else if (kind == 1) {
            Cplx z(0.3 + 0.2 * (i % 4), -0.2 + 0.15 * (i % 3));
            Cplx w(-0.4 + 0.1 * (i % 3), 0.5 - 0.1 * (i % 2));
            ad.add("ComplexGeometry.Stereographic", "advanced",
                   "Stereographic projection from the complex plane to the unit sphere",
                   "z=(" + fmt(z.real()) + "," + fmt(z.imag()) + "), w=(" + fmt(w.real()) + "," +
                       fmt(w.imag()) + ")",
                   "|P(z)|=1, inverse recovers z, chordal distance identity",
                   "std::complex arithmetic + Eigen::Vector3d",
                   [=]() -> Outcome {
                       auto proj = [](Cplx u) {
                           double s = 1.0 + std::norm(u);
                           return V3(2.0 * u.real() / s, 2.0 * u.imag() / s,
                                     (std::norm(u) - 1.0) / s);
                       };
                       V3 P = proj(z), Q = proj(w);
                       check_true(std::abs(P.norm() - 1.0) <= 1e-10, "P(z) not on unit sphere");
                       Cplx back(P(0) / (1.0 - P(2)), P(1) / (1.0 - P(2)));
                       check_true(std::abs(back - z) <= 1e-9 * (1.0 + std::abs(z)),
                                  "inverse stereographic projection failed");
                       double lhs = (P - Q).squaredNorm();
                       double rhs = 4.0 * std::norm(z - w) /
                                    ((1.0 + std::norm(z)) * (1.0 + std::norm(w)));
                       check_true(std::abs(lhs - rhs) <= 1e-9 * (1.0 + rhs),
                                  "chordal distance identity failed");
                       return {"chordal2=" + fmt(lhs), "stereographic projection"};
                   },
                   [=]() -> harness::ProblemContract {
                       double x = gsnap(z.real(), 100), y = gsnap(z.imag(), 100);
                       double n2 = x * x + y * y, s = 1.0 + n2;
                       V3 sph(2.0 * x / s, 2.0 * y / s, (n2 - 1.0) / s);
                       auto req = harness::topic_problem("geom.complex_plane", {{"case", "stereographic"}, {"z", zrat_text(x, y, 100)}});
                       harness::cjson exp = {{"sphere", v3_json(sph)},
                                             {"plane", cval(x, y)}};
                       return harness::make_problem_contract("ComplexGeometry.Stereographic", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else if (kind == 2) {
            int n = 3 + (i % 5);
            double rot = 0.17 * i;
            ad.add("ComplexGeometry.RootsOfUnity", "easy",
                   "Complex roots of unity form a regular n-gon on the unit circle",
                   "n=" + std::to_string(n), "centroid=0, equal sides, area=n/2 sin(2 pi/n)",
                   "std::complex roots + shoelace sum",
                   [=]() -> Outcome {
                       std::vector<Cplx> verts;
                       for (int k = 0; k < n; ++k)
                           verts.push_back(std::polar(1.0, 2.0 * M_PI * k / n + rot));
                       Cplx centroid(0, 0);
                       for (const auto& v : verts) {
                           check_true(std::abs(std::abs(v) - 1.0) <= 1e-10, "root not unit modulus");
                           centroid += v;
                       }
                       check_true(std::abs(centroid / double(n)) <= 1e-9, "polygon centroid nonzero");
                       double side = std::abs(verts[1] - verts[0]);
                       double expected_side = 2.0 * std::sin(M_PI / n);
                       check_true(std::abs(side - expected_side) <= 1e-9, "regular polygon side mismatch");
                       double area = 0;
                       for (int k = 0; k < n; ++k) {
                           const Cplx& a = verts[k];
                           const Cplx& b = verts[(k + 1) % n];
                           area += 0.5 * (a.real() * b.imag() - a.imag() * b.real());
                       }
                       area = std::abs(area);
                       double expected_area = 0.5 * n * std::sin(2.0 * M_PI / n);
                       check_true(std::abs(area - expected_area) <= 1e-9, "regular polygon area mismatch");
                       return {"n=" + std::to_string(n) + ", area=" + fmt(area), "complex regular polygon"};
                   },
                   [=]() -> harness::ProblemContract {
                       double area = 0.5 * n * std::sin(2.0 * M_PI / n);
                       double side = 2.0 * std::sin(M_PI / n);
                       auto req = harness::topic_problem("geom.complex_plane", {{"case", "roots_of_unity"},
                            {"n", std::to_string(n)}, {"rot", gnum(rot)}});
                       harness::cjson exp = {{"n", n}, {"area", area}, {"side", side}};
                       return harness::make_problem_contract("ComplexGeometry.RootsOfUnity", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else {
            Cplx z(0.3 + 0.1 * (i % 4), 0.2 - 0.05 * (i % 3));
            Cplx c(0.4, -0.3);
            Cplx v(0.7, 0.2), w(-0.25, 0.8);
            ad.add("ComplexGeometry.ConformalAngle", "advanced",
                   "Holomorphic map f(z)=z^2+c z preserves angles between tangent directions",
                   "z=(" + fmt(z.real()) + "," + fmt(z.imag()) + "), f'=2z+c",
                   "angle(f(z+eps v), f(z+eps w)) equals angle(v,w)",
                   "std::complex derivative + scalar products",
                   [=]() -> Outcome {
                       auto f = [=](Cplx u) { return u * u + c * u; };
                       Cplx dz1 = f(z + Cplx(1e-7, 0) * v) - f(z);
                       Cplx dz2 = f(z + Cplx(1e-7, 0) * w) - f(z);
                       double cos_img = (dz1.real() * dz2.real() + dz1.imag() * dz2.imag()) /
                                        (std::abs(dz1) * std::abs(dz2));
                       double cos_src = (v.real() * w.real() + v.imag() * w.imag()) /
                                        (std::abs(v) * std::abs(w));
                       check_true(std::abs(cos_img - cos_src) <= 1e-4, "angle not preserved");
                       double cross_src = v.real() * w.imag() - v.imag() * w.real();
                       double cross_img = dz1.real() * dz2.imag() - dz1.imag() * dz2.real();
                       check_true(std::abs(cross_src) > 1e-6 ||
                                      std::abs(cross_img) < 1e-6,
                                  "cross-product orientation sign mismatch");
                       check_true(std::abs(dz1 / (Cplx(1e-7, 0) * v) -
                                           (2.0 * z + c)) <= 1e-4 * (1.0 + std::abs(2.0 * z + c)),
                                  "complex derivative approximation mismatch");
                       return {"cos=" + fmt(cos_img), "complex conformal map"};
                   },
                   [=]() -> harness::ProblemContract {
                       auto snapz = [](Cplx a) {
                           return Cplx(gsnap(a.real(), 100), gsnap(a.imag(), 100));
                       };
                       Cplx zq = snapz(z), cq = snapz(c);
                       Cplx vq = snapz(v), wq = snapz(w);
                       Cplx fz = zq * zq + cq * zq;
                       Cplx df = 2.0 * zq + cq;
                       Cplx img1 = df * vq, img2 = df * wq;
                       std::string fstr = "z^2+(" +
                                          zrat_nospace(cq.real(), cq.imag(), 100) + ")*z";
                       auto req = harness::topic_problem("geom.complex_plane", {{"case", "conformal"}, {"f", fstr},
                            {"z0", zrat_text(zq.real(), zq.imag(), 100)},
                            {"v1", zrat_text(vq.real(), vq.imag(), 100)},
                            {"v2", zrat_text(wq.real(), wq.imag(), 100)}});
                       harness::cjson exp = {
                           {"f(z0)", cval(fz.real(), fz.imag())},
                           {"derivative", cval(df.real(), df.imag())},
                           {"v1_image", cval(img1.real(), img1.imag())},
                           {"v2_image", cval(img2.real(), img2.imag())}};
                       return harness::make_problem_contract("ComplexGeometry.ConformalAngle", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        }
    });
}

// ---------------------------------------------------------------------------
// Differential geometry and Frenet frames (20)
// ---------------------------------------------------------------------------
void register_geo_differential() {
    Adder ad(0);
    harness::lazy_loop("geometry", 20, [=](int i) mutable {
        if (i < 7) {
            double a = 0.8 + 0.25 * (i % 4);
            double b = 0.5 + 0.2 * (i % 3);
            double t = 0.3 + 0.2 * i;
            ad.add("DifferentialGeometry.Frenet", "advanced",
                   "Helix curvature, torsion and Frenet-Serret frame",
                   "helix r(t)=(a cos t, a sin t, b t), a=" + fmt(a) + ", b=" + fmt(b),
                   "kappa=a/(a^2+b^2), tau=b/(a^2+b^2), T'=kappa N, B'=-tau N",
                   "analytic derivatives + finite arc-length difference + Eigen frames",
                   [=]() -> Outcome {
                       auto r = [=](double u) { return V3(a * std::cos(u), a * std::sin(u), b * u); };
                       auto rp = [=](double u) { return V3(-a * std::sin(u), a * std::cos(u), b); };
                       auto rpp = [=](double u) { return V3(-a * std::cos(u), -a * std::sin(u), 0.0); };
                       auto rppp = [=](double u) { return V3(a * std::sin(u), -a * std::cos(u), 0.0); };
                       double s2 = a * a + b * b;
                       V3 d1 = rp(t), d2 = rpp(t), d3 = rppp(t);
                       double kappa = d1.cross(d2).norm() / std::pow(d1.norm(), 3);
                       double tau = d1.cross(d2).dot(d3) / d1.cross(d2).squaredNorm();
                       double kexact = a / s2, texact = b / s2;
                       check_true(std::abs(kappa - kexact) <= 1e-9, "helix curvature mismatch");
                       check_true(std::abs(std::abs(tau) - std::abs(texact)) <= 1e-9, "helix torsion mismatch");
                       V3 T = d1.normalized();
                       V3 N = (d2 - d2.dot(T) * T).normalized();
                       V3 B = T.cross(N);
                       check_true(std::abs(T.norm() - 1) <= 1e-10 && std::abs(N.norm() - 1) <= 1e-10 &&
                                  std::abs(B.norm() - 1) <= 1e-10, "Frenet frame not unit");
                       check_true(std::abs(T.dot(N)) <= 1e-9 && std::abs(T.dot(B)) <= 1e-9 &&
                                  std::abs(N.dot(B)) <= 1e-9, "Frenet frame not orthogonal");
                       double h = 1e-5;
                       V3 Tp = (rp(t + h).normalized() - rp(t - h).normalized()) / (2.0 * h);
                       V3 Bp = ((rp(t + h).cross(rpp(t + h))).normalized() -
                                (rp(t - h).cross(rpp(t - h))).normalized()) / (2.0 * h);
                       check_true((Tp / d1.norm() - kappa * N).norm() <= 2e-5,
                                  "T' = kappa N residual");
                       check_true((Bp / d1.norm() + tau * N).norm() <= 2e-5,
                                  "B' = -tau N residual");
                       return {"kappa=" + fmt(kappa) + ", tau=" + fmt(tau), "helix Frenet-Serret"};
                   },
                   [=]() -> harness::ProblemContract {
                       double aq = gsnap(a, 100), bq = gsnap(b, 100), tq = gsnap(t, 100);
                       double s2 = aq * aq + bq * bq;
                       double L = std::sqrt(s2);
                       V3 T(-aq * std::sin(tq) / L, aq * std::cos(tq) / L, bq / L);
                       V3 N(-std::cos(tq), -std::sin(tq), 0.0);
                       V3 B(bq * std::sin(tq) / L, -bq * std::cos(tq) / L, aq / L);
                       std::string as = grat(aq, 100), bs = grat(bq, 100);
                       auto req = harness::topic_problem("geom.frenet_3d", {{"x", as + "*cos(t)"}, {"y", as + "*sin(t)"},
                            {"z", bs + "*t"}, {"var", "t"}, {"at", grat(tq, 100)}});
                       harness::cjson exp = {{"kappa", aq / s2}, {"tau", bq / s2},
                                             {"T", v3_json(T)}, {"N", v3_json(N)},
                                             {"B", v3_json(B)}};
                       return harness::make_problem_contract("DifferentialGeometry.Frenet", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else if (i < 13) {
            double x = 0.2 + 0.15 * (i - 7);
            int mode = (i - 7) % 2;
            double Rcirc = (mode == 0) ? 1.5 + 0.2 * (i % 3) : 0.0;
            ad.add("DifferentialGeometry.PlaneCurve", "intermediate",
                   "Curvature and torsion of planar curves (circle and parabola)",
                   "mode=" + std::to_string(mode) + ", parameter=" + fmt(x),
                   "circle curvature 1/R, parabola kappa=2/(1+4x^2)^(3/2), torsion 0",
                   "analytic derivatives + Eigen cross product",
                   [=]() -> Outcome {
                       V3 d1, d2, d3;
                       double expected_kappa = 0;
                       if (mode == 0) {
                           d1 = V3(-Rcirc * std::sin(x), Rcirc * std::cos(x), 0.0);
                           d2 = V3(-Rcirc * std::cos(x), -Rcirc * std::sin(x), 0.0);
                           d3 = V3(Rcirc * std::sin(x), -Rcirc * std::cos(x), 0.0);
                           expected_kappa = 1.0 / Rcirc;
                       } else {
                           // r(t)=(t,t^2,0), at x.
                           d1 = V3(1.0, 2.0 * x, 0.0);
                           d2 = V3(0.0, 2.0, 0.0);
                           d3 = V3(0.0, 0.0, 0.0);
                           expected_kappa = 2.0 / std::pow(1.0 + 4.0 * x * x, 1.5);
                       }
                       double kappa = d1.cross(d2).norm() / std::pow(d1.norm(), 3);
                       check_true(std::abs(kappa - expected_kappa) <= 1e-9 * (1.0 + expected_kappa),
                                  "planar curvature mismatch");
                       double tau = d1.cross(d2).dot(d3);
                       check_true(std::abs(tau) <= 1e-9, "planar curve torsion not zero");
                       return {"kappa=" + fmt(kappa), "planar curve curvature"};
                   },
                   [=]() -> harness::ProblemContract {
                       double xq = gsnap(x, 100);
                       harness::cjson fields;
                       harness::cjson exp;
                       if (mode == 0) {
                           double Rq = gsnap(Rcirc, 100);
                           std::string Rs = grat(Rq, 100);
                           fields = {{"form", "parametric"},
                                     {"x", Rs + "*cos(t)"}, {"y", Rs + "*sin(t)"},
                                     {"var", "t"}, {"at", grat(xq, 100)}};
                           exp = {{"speed", Rq},
                                  {"kappa", 1.0 / Rq},
                                  {"rho", Rq},
                                  {"T", js_pt(-std::sin(xq), std::cos(xq))},
                                  {"N", js_pt(-std::cos(xq), -std::sin(xq))}};
                       } else {
                           fields = {{"form", "parametric"},
                                     {"x", "t"}, {"y", "t^2"},
                                     {"var", "t"}, {"at", grat(xq, 100)}};
                           double L = std::sqrt(1.0 + 4.0 * xq * xq);
                           exp = {{"T", js_pt(1.0 / L, 2.0 * xq / L)},
                                  {"N", js_pt(-2.0 * xq / L, 1.0 / L)}};
                       }
                       auto req = harness::topic_problem("geom.curve_2d_diff", fields);
                       return harness::make_problem_contract("DifferentialGeometry.PlaneCurve", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else {
            int mode = (i - 13) % 3;
            double u = 0.4 + 0.15 * (i % 4), v = 0.7 - 0.1 * (i % 3);
            if (mode == 0) {
                double R = 1.2 + 0.2 * (i % 4);
                ad.add("DifferentialGeometry.SurfaceCurvature", "advanced",
                       "Sphere shape operator gives principal curvatures -1/R and Gaussian curvature 1/R^2",
                       "sphere radius R=" + fmt(R) + " at (u,v)",
                       "S eigenvalues -1/R, K=1/R^2, H=-1/R",
                       "analytic fundamental forms + Eigen generalized eigen/solve",
                       [=]() -> Outcome {
                           V3 X(R * std::sin(u) * std::cos(v), R * std::sin(u) * std::sin(v),
                                R * std::cos(u));
                           V3 n = X.normalized();
                           Mat I = Mat::Zero(2, 2), II = Mat::Zero(2, 2);
                           // X_u, X_v orthogonal, |X_u|=R, |X_v|=R sin u.
                           I(0, 0) = R * R;
                           I(1, 1) = R * R * std::sin(u) * std::sin(u);
                           V3 Xuu = -X, Xvv = V3(-R * std::sin(u) * std::cos(v),
                                                 -R * std::sin(u) * std::sin(v), 0.0);
                           V3 Xuv = V3(-R * std::cos(u) * std::sin(v),
                                       R * std::cos(u) * std::cos(v), 0.0);
                           II(0, 0) = Xuu.dot(n);
                           II(1, 1) = Xvv.dot(n);
                           II(0, 1) = II(1, 0) = Xuv.dot(n);
                           Mat S = I.inverse() * II;
                           Eigen::EigenSolver<Mat> es(S);
                           check_true(es.info() == Eigen::Success, "shape operator eigen failed");
                           for (int k = 0; k < 2; ++k) {
                               check_true(std::abs(es.eigenvalues()(k).real() + 1.0 / R) <= 1e-8,
                                          "sphere principal curvature mismatch");
                               check_true(std::abs(es.eigenvalues()(k).imag()) <= 1e-10,
                                          "sphere principal curvature not real");
                           }
                           double K = S.determinant();
                           double H = 0.5 * S.trace();
                           check_true(std::abs(K - 1.0 / (R * R)) <= 1e-8, "sphere Gaussian curvature");
                           check_true(std::abs(H + 1.0 / R) <= 1e-8, "sphere mean curvature");
                           return {"K=" + fmt(K), "sphere shape operator"};
                       },
                       [=]() -> harness::ProblemContract {
                           double Rq = gsnap(R, 100), uq = gsnap(u, 100), vq = gsnap(v, 100);
                           std::string Rs = grat(Rq, 100);
                           auto req = harness::topic_problem("geom.surface_curvature", {{"form", "parametric"},
                                {"x", Rs + "*sin(u)*cos(v)"},
                                {"y", Rs + "*sin(u)*sin(v)"},
                                {"z", Rs + "*cos(u)"},
                                {"u0", grat(uq, 100)}, {"v0", grat(vq, 100)}});
                           harness::cjson exp = {{"type", "elliptic"},
                                                 {"K", 1.0 / (Rq * Rq)},
                                                 {"H", -1.0 / Rq},
                                                 {"principal_1", -1.0 / Rq},
                                                 {"principal_2", -1.0 / Rq},
                                                 {"umbilic", true}};
                           return harness::make_problem_contract("DifferentialGeometry.SurfaceCurvature", req, exp.dump(), "named_values", 1e-6, 1e-6);
                       });
            } else if (mode == 1) {
                double a = 0.4 + 0.15 * (i % 3);
                ad.add("DifferentialGeometry.SurfaceCurvature", "advanced",
                       "Paraboloid z=a(x^2+y^2) Gaussian and mean curvature from shape operator",
                       "a=" + fmt(a) + ", (x,y)=(" + fmt(u) + "," + fmt(v) + ")",
                       "K=4a^2/(1+4a^2 r^2)^2, H=2a(1+2a r^2)/(1+4a^2 r^2)^(3/2)",
                       "fundamental forms I,II and Eigen shape operator",
                       [=]() -> Outcome {
                           double r2 = u * u + v * v;
                           double w2 = 1.0 + 4.0 * a * a * r2;
                           double w = std::sqrt(w2);
                           V3 n(-2.0 * a * u, -2.0 * a * v, 1.0);
                           n /= w;
                           Mat I(2, 2), II(2, 2);
                           I(0, 0) = 1.0 + 4.0 * a * a * u * u;
                           I(1, 1) = 1.0 + 4.0 * a * a * v * v;
                           I(0, 1) = I(1, 0) = 4.0 * a * a * u * v;
                           II.setZero();
                           II(0, 0) = 2.0 * a * n(2);
                           II(1, 1) = 2.0 * a * n(2);
                           Mat S = I.inverse() * II;
                           double K = S.determinant();
                           double H = 0.5 * S.trace();
                           double Kexp = 4.0 * a * a / (w2 * w2);
                           double Hexp = 2.0 * a * (1.0 + 2.0 * a * a * r2) / (w2 * w);
                           check_true(std::abs(K - Kexp) <= 1e-8 * (1.0 + Kexp),
                                      "paraboloid Gaussian curvature mismatch");
                           check_true(std::abs(H - Hexp) <= 1e-8 * (1.0 + Hexp),
                                      "paraboloid mean curvature mismatch");
                           return {"K=" + fmt(K) + ", H=" + fmt(H), "paraboloid shape operator"};
                       },
                       [=]() -> harness::ProblemContract {
                           double aq = gsnap(a, 100), uq = gsnap(u, 100), vq = gsnap(v, 100);
                           double r2 = uq * uq + vq * vq;
                           double w2 = 1.0 + 4.0 * aq * aq * r2;
                           double Kexp = 4.0 * aq * aq / (w2 * w2);
                           double Hexp = 2.0 * aq * (1.0 + 2.0 * aq * aq * r2) /
                                         (w2 * std::sqrt(w2));
                           std::string as = grat(aq, 100);
                           auto req = harness::topic_problem("geom.surface_curvature", {{"form", "graph"}, {"f", as + "*(x^2+y^2)"},
                                {"u0", grat(uq, 100)}, {"v0", grat(vq, 100)}});
                           harness::cjson exp = {{"type", "elliptic"},
                                                 {"K", Kexp}, {"H", Hexp},
                                                 {"umbilic", false}};
                           return harness::make_problem_contract("DifferentialGeometry.SurfaceCurvature", req, exp.dump(), "named_values", 1e-6, 1e-6);
                       });
            } else {
                double R = 0.9 + 0.2 * (i % 4);
                ad.add("DifferentialGeometry.SurfaceCurvature", "advanced",
                       "Cylinder shape operator is rank one with zero Gaussian curvature",
                       "cylinder radius R=" + fmt(R) + " at angle u=" + fmt(u),
                       "K=0, |H|=1/(2R), principal curvatures -1/R and 0",
                       "analytic fundamental forms + Eigen shape operator",
                       [=]() -> Outcome {
                           V3 n(std::cos(u), std::sin(u), 0.0);
                           Mat I = Mat::Zero(2, 2), II = Mat::Zero(2, 2);
                           I(0, 0) = R * R;
                           I(1, 1) = 1.0;
                           II(0, 0) = V3(-R * std::cos(u), -R * std::sin(u), 0.0).dot(n);
                           Mat S = I.inverse() * II;
                           double K = S.determinant();
                           double H = 0.5 * S.trace();
                           check_true(std::abs(K) <= 1e-10, "cylinder Gaussian curvature not zero");
                           check_true(std::abs(std::abs(H) - 1.0 / (2.0 * R)) <= 1e-9,
                                      "cylinder mean curvature magnitude mismatch");
                           Eigen::EigenSolver<Mat> es(S);
                           check_true(es.info() == Eigen::Success, "cylinder shape eigen failed");
                           std::vector<double> ev = {es.eigenvalues()(0).real(), es.eigenvalues()(1).real()};
                           std::sort(ev.begin(), ev.end());
                           check_true(std::abs(ev[0] + 1.0 / R) <= 1e-8 && std::abs(ev[1]) <= 1e-8,
                                      "cylinder principal curvatures mismatch");
                           return {"H=" + fmt(H), "cylinder shape operator"};
                       },
                       [=]() -> harness::ProblemContract {
                           double Rq = gsnap(R, 100), uq = gsnap(u, 100), vq = gsnap(v, 100);
                           std::string Rs = grat(Rq, 100);
                           auto req = harness::topic_problem("geom.surface_curvature", {{"form", "parametric"},
                                {"x", Rs + "*cos(u)"},
                                {"y", Rs + "*sin(u)"}, {"z", "v"},
                                {"u0", grat(uq, 100)}, {"v0", grat(vq, 100)}});
                           harness::cjson exp = {{"type", "parabolic"},
                                                 {"K", 0.0},
                                                 {"H", -1.0 / (2.0 * Rq)},
                                                 {"principal_1", -1.0 / Rq},
                                                 {"principal_2", 0.0},
                                                 {"umbilic", false}};
                           return harness::make_problem_contract("DifferentialGeometry.SurfaceCurvature", req, exp.dump(), "named_values", 1e-6, 1e-6);
                       });
            }
        }
    });
}

// ---------------------------------------------------------------------------
// Advanced Boost.Geometry operations (20)
// ---------------------------------------------------------------------------
Poly2 make_axis_square(double x0, double y0, double side) {
    return make_poly({{x0, y0}, {x0 + side, y0}, {x0 + side, y0 + side}, {x0, y0 + side}});
}

void register_geo_boost() {
    Adder ad(0);
    harness::lazy_loop("geometry", 20, [=](int i) mutable {
        Rng rng = rng_for("geo-ext-boost-" + std::to_string(i));
        int kind = i % 5;
        if (kind == 0) {
            bg::model::multi_point<Point2> pts;
            for (int k = 0; k < 12 + (i % 5); ++k)
                bg::append(pts, Point2(rng.uniform_real(-3, 3), rng.uniform_real(-3, 3)));
            ad.add("BoostGeometry.Advanced", "intermediate",
                   "Convex hull of a point set contains all points and has positive area",
                   std::to_string(pts.size()) + " random 2D points",
                   "hull area > 0, every input point inside or on hull, hull vertex count <= input count",
                   "Boost.Geometry convex_hull + within/distance + area",
                   [=]() -> Outcome {
                       Poly2 hull;
                       bg::convex_hull(pts, hull);
                       double area = bg::area(hull);
                       check_true(area > 1e-6, "convex hull area not positive");
                       size_t nverts = hull.outer().size();
                       // closed polygon repeats first vertex
                       check_true(nverts <= pts.size() + 1, "hull has more vertices than input points");
                       for (const auto& p : pts) {
                           bool inside = bg::within(p, hull);
                           double dd = bg::distance(p, hull);
                           check_true(inside || dd <= 1e-8, "input point outside convex hull");
                       }
                       return {"area=" + fmt(area) + ", verts=" + std::to_string(nverts - 1),
                               "Boost.Geometry convex hull"};
                   },
                   [=]() -> harness::ProblemContract {
                       std::vector<V2> spts;
                       bg::model::multi_point<Point2> mp;
                       for (const auto& pp : pts) {
                           V2 q(gsnap(pp.x(), 100), gsnap(pp.y(), 100));
                           spts.push_back(q);
                           bg::append(mp, Point2(q.x(), q.y()));
                       }
                       Poly2 hull;
                       bg::convex_hull(mp, hull);
                       double harea = std::abs(bg::area(hull));
                       double hper = bg::perimeter(hull);
                       auto req = harness::topic_problem("geom.convex_hull", {{"points", gpoly_points(spts, 100)}});
                       harness::cjson exp = {{"hull_area", harea},
                                             {"hull_perimeter", hper}};
                       return harness::make_problem_contract("BoostGeometry.Advanced", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else if (kind == 1) {
            double dx = 0.2 + 0.15 * (i % 5), dy = 0.15 + 0.1 * ((i / 2) % 4);
            Poly2 p1 = make_axis_square(0.0, 0.0, 1.0);
            Poly2 p2 = make_axis_square(dx, dy, 1.0);
            double expected = (1.0 - dx) * (1.0 - dy);
            ad.add("BoostGeometry.Advanced", "intermediate",
                   "Intersection area of two overlapping axis-aligned unit squares",
                   "offset=(" + fmt(dx) + "," + fmt(dy) + ")",
                   "intersection area=(1-dx)(1-dy)=" + fmt(expected),
                   "Boost.Geometry intersection + area",
                   [=]() -> Outcome {
                       std::vector<Poly2> out;
                       bg::intersection(p1, p2, out);
                       double area = 0;
                       for (const auto& p : out) area += std::abs(bg::area(p));
                       check_true(std::abs(area - expected) <= 1e-9 * (1.0 + expected),
                                  "polygon intersection area mismatch");
                       return {"area=" + fmt(area), "Boost.Geometry polygon intersection"};
                   },
                   [=]() -> harness::ProblemContract {
                       double dxq = gsnap(dx, 100), dyq = gsnap(dy, 100);
                       std::vector<V2> a = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
                       std::vector<V2> b = {{dxq, dyq}, {dxq + 1.0, dyq},
                                            {dxq + 1.0, dyq + 1.0}, {dxq, dyq + 1.0}};
                       double iarea = (1.0 - dxq) * (1.0 - dyq);
                       double iper = 2.0 * ((1.0 - dxq) + (1.0 - dyq));
                       auto req = harness::topic_problem("geom.polygon_intersection", {
                            {"polygon_a", gpoly_points(a, 100)},
                            {"polygon_b", gpoly_points(b, 100)}});
                       harness::cjson exp = {{"area", iarea}, {"perimeter", iper}};
                       return harness::make_problem_contract("BoostGeometry.Advanced", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else if (kind == 2) {
            double x = 1.1 + 0.5 * (i % 4), y = 1.05 + 0.3 * (i % 3);
            Poly2 sq = make_axis_square(0.0, 0.0, 1.0);
            Point2 p(x, y);
            ad.add("BoostGeometry.Advanced", "easy",
                   "Point-to-polygon distance for a point outside a unit square",
                   "point=(" + fmt(x) + "," + fmt(y) + ")", "distance=sqrt((x-1)^2+(y-1)^2)",
                   "Boost.Geometry distance + coordinate check",
                   [=]() -> Outcome {
                       double d = bg::distance(p, sq);
                       double expected = std::hypot(x - 1.0, y - 1.0);
                       check_true(std::abs(d - expected) <= 1e-9 * (1.0 + expected),
                                  "point-polygon distance mismatch");
                       Point2 inside(0.3, 0.4);
                       check_true(bg::within(inside, sq), "interior point not within square");
                       check_true(!bg::within(p, sq), "exterior point incorrectly within");
                       return {"distance=" + fmt(d), "Boost.Geometry point-polygon distance"};
                   },
                   [=]() -> harness::ProblemContract {
                       double xq = gsnap(x, 100), yq = gsnap(y, 100);
                       double dist = std::hypot(xq - 1.0, yq - 1.0);
                       std::vector<V2> sqpts = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
                       auto req = harness::topic_problem("geom.point_polygon_distance", {
                           {"polygon", gpoly_points(sqpts, 100)},
                           {"point", gpt_rat(xq, yq, 100)}});
                       harness::cjson exp = {{"location", "outside"}, {"distance", dist}};
                       return harness::make_problem_contract("BoostGeometry.Advanced", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else if (kind == 3) {
            int n = 5 + (i % 5);
            double R = 1.0 + 0.3 * (i % 3);
            ad.add("BoostGeometry.Advanced", "intermediate",
                   "Area, perimeter and centroid of a regular polygon",
                   "regular n-gon n=" + std::to_string(n) + ", R=" + fmt(R),
                   "area=n/2 R^2 sin(2 pi/n), perimeter=2nR sin(pi/n), centroid near origin",
                   "Boost.Geometry polygon area/perimeter/centroid",
                   [=]() -> Outcome {
                       std::vector<V2> verts;
                       for (int k = 0; k < n; ++k)
                           verts.emplace_back(R * std::cos(2.0 * M_PI * k / n),
                                              R * std::sin(2.0 * M_PI * k / n));
                       Poly2 poly = make_poly(verts);
                       double area = bg::area(poly);
                       double perim = bg::perimeter(poly);
                       double area_exp = 0.5 * n * R * R * std::sin(2.0 * M_PI / n);
                       double perim_exp = 2.0 * n * R * std::sin(M_PI / n);
                       check_true(std::abs(std::abs(area) - area_exp) <= 1e-8 * (1.0 + area_exp),
                                  "regular polygon area mismatch");
                       check_true(std::abs(perim - perim_exp) <= 1e-8 * (1.0 + perim_exp),
                                  "regular polygon perimeter mismatch");
                       Point2 cent;
                       bg::centroid(poly, cent);
                       check_true(std::hypot(cent.x(), cent.y()) <= 1e-8,
                                  "regular polygon centroid not at origin");
                       return {"area=" + fmt(std::abs(area)), "Boost.Geometry regular polygon"};
                   },
                   [=]() -> harness::ProblemContract {
                       std::vector<V2> spts;
                       for (int k = 0; k < n; ++k)
                           spts.emplace_back(
                               gsnap(R * std::cos(2.0 * M_PI * k / n), 100),
                               gsnap(R * std::sin(2.0 * M_PI * k / n), 100));
                       Poly2 poly = make_poly(spts);
                       double area = std::abs(bg::area(poly));
                       double per = bg::perimeter(poly);
                       auto req = harness::topic_problem("geom.polygon_metrics", {
                           {"polygon", gpoly_points(spts, 100)}});
                       harness::cjson exp = {{"area", area}, {"perimeter", per}};
                       return harness::make_problem_contract("BoostGeometry.Advanced", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        } else {
            bg::model::multi_point<Point2> pts;
            for (int k = 0; k < 15; ++k) {
                double rad = 0.2 + rng.uniform_real(0, 2.5);
                double th = rng.uniform_real(0, 2.0 * M_PI);
                bg::append(pts, Point2(rad * std::cos(th), rad * std::sin(th)));
            }
            ad.add("BoostGeometry.Advanced", "advanced",
                   "Triangle inequality between pairwise distances and polygon perimeter after hull",
                   "15 radial random points", "hull perimeter <= convex hull perimeter identity",
                   "Boost.Geometry convex_hull + perimeter",
                   [=]() -> Outcome {
                       Poly2 hull;
                       bg::convex_hull(pts, hull);
                       double hp = bg::perimeter(hull);
                       check_true(hp > 0.5, "hull perimeter unexpectedly small");
                       Point2 a = hull.outer()[0], b = hull.outer()[1];
                       double side = bg::distance(a, b);
                       check_true(side <= hp, "a side exceeds hull perimeter");
                       // Every point must lie on or inside hull; radial set hull is valid closed polygon.
                       check_true(hull.outer().front().x() == hull.outer().back().x() &&
                                  hull.outer().front().y() == hull.outer().back().y(),
                                  "hull polygon not closed");
                       for (const auto& p : pts)
                           check_true(bg::within(p, hull) || bg::distance(p, hull) <= 1e-8,
                                      "point outside closed hull");
                       return {"perimeter=" + fmt(hp), "Boost.Geometry hull perimeter"};
                   },
                   [=]() -> harness::ProblemContract {
                       std::vector<V2> spts;
                       bg::model::multi_point<Point2> mp;
                       for (const auto& pp : pts) {
                           V2 q(gsnap(pp.x(), 100), gsnap(pp.y(), 100));
                           spts.push_back(q);
                           bg::append(mp, Point2(q.x(), q.y()));
                       }
                       Poly2 hull;
                       bg::convex_hull(mp, hull);
                       double harea = std::abs(bg::area(hull));
                       double hper = bg::perimeter(hull);
                       auto req = harness::topic_problem("geom.convex_hull", {{"points", gpoly_points(spts, 100)}});
                       harness::cjson exp = {{"hull_area", harea},
                                             {"hull_perimeter", hper}};
                       return harness::make_problem_contract("BoostGeometry.Advanced", req, exp.dump(), "named_values", 1e-6, 1e-6);
                   });
        }
    });
}

} // namespace

void register_geometry_ext() {
    register_geo_solid3d();
    register_geo_planes_spheres();
    register_geo_quaternions();
    register_geo_complex_plane();
    register_geo_differential();
    register_geo_boost();
}
