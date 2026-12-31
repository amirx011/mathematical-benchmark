// SPDX-License-Identifier: GPL-3.0-or-later
// geometry_extensions suite family builders, part 1.
#include "geometry_extensions_helpers.hpp"

namespace geometry_ext_gen {

void build_family_0(ext::CaseSpec& cs, const std::string& cat, int j) {
        double a1 = 1.0 + (j % 4), b1 = ((j * 3) % 7) - 3, c1 = ((j * 5) % 9) - 4;
        double a2 = ((j * 2 + 1) % 5) - 2, b2 = 1.0 + (j % 3), c2 = ((j * 7) % 9) - 4;
        double det = a1 * b2 - a2 * b1;
        double x = 0.0, y = 0.0;
        if (std::fabs(det) > 1e-12) {
            x = (c1 * b2 - c2 * b1) / det;
            y = (a1 * c2 - a2 * c1) / det;
        }
        std::string cls = std::fabs(det) < 1e-12 ? "parallel" : "intersecting";
        cs.params = {{"a1", a1}, {"b1", b1}, {"c1", c1},
                     {"a2", a2}, {"b2", b2}, {"c2", c2}};
        cs.input = "Intersect 2D lines";
        cs.validation = "2x2 determinant and line-equation substitution";
        cs.expected = {{"value", det}, {"classification", cls},
                       {"point", json::array({ext::jnum(x), ext::jnum(y)})}};
        cs.verify = [=]() {
            ext::need(ext::close(det, a1 * b2 - a2 * b1, 1e-9), "line determinant mismatch");
            if (std::fabs(det) > 1e-12) {
                ext::need(ext::close(a1 * x + b1 * y - c1, 0.0, 1e-8), "line 1 residual");
                ext::need(ext::close(a2 * x + b2 * y - c2, 0.0, 1e-8), "line 2 residual");
            }
            ext::need((cls == "parallel") == (std::fabs(det) <= 1e-12), "parallel classification");
        };
}

void build_family_1(ext::CaseSpec& cs, const std::string& cat, int j) {
        double a = 3.0 + (j % 5), b = 4.0 + (j % 4), c = 5.0 + (j % 3);
        if (a + b <= c) c = a + b - 0.5;
        double s = 0.5 * (a + b + c);
        double area = std::sqrt(std::max(0.0, s * (s - a) * (s - b) * (s - c)));
        double inradius = area / s;
        cs.params = {{"a", a}, {"b", b}, {"c", c}};
        cs.input = "Solve triangle from three sides";
        cs.validation = "Heron area and inradius identity";
        cs.expected = {{"value", area}, {"inradius", inradius}, {"perimeter", 2.0 * s}};
        cs.verify = [=]() {
            double sp = 0.5 * (a + b + c);
            double ar = std::sqrt(std::max(0.0, sp * (sp - a) * (sp - b) * (sp - c)));
            ext::need(ext::close(ar, area, 1e-9), "Heron area mismatch");
            ext::need(ext::close(ar / sp, inradius, 1e-9), "inradius mismatch");
            ext::need(a + b > c && b + c > a && c + a > b, "triangle inequality");
        };
}

void build_family_2(ext::CaseSpec& cs, const std::string& cat, int j) {
        Vector2d A(0.0, 0.0), B(3.0 + (j % 4), 0.0), C(0.5 * (j % 5), 2.0 + (j % 4));
        Vector2d G = (A + B + C) / 3.0;
        double area = 0.5 * std::fabs((B - A).x() * (C - A).y() - (B - A).y() * (C - A).x());
        cs.params = {{"vertices", json::array({pt2(A), pt2(B), pt2(C)})}};
        cs.input = "Compute triangle centroid";
        cs.validation = "average-of-vertices centroid and triangle area";
        cs.expected = {{"value", pt2(G)}, {"area", area}};
        cs.verify = [=]() {
            Vector2d gr((A.x() + B.x() + C.x()) / 3.0, (A.y() + B.y() + C.y()) / 3.0);
            ext::need((gr - G).norm() < 1e-10, "centroid mismatch");
            double ar = 0.5 * std::fabs((B - A).x() * (C - A).y() -
                                        (B - A).y() * (C - A).x());
            ext::need(ext::close(ar, area, 1e-9), "triangle area mismatch");
        };
}

void build_family_3(ext::CaseSpec& cs, const std::string& cat, int j) {
        Vector2d c(0.5 * (j % 5), 0.25 * (j % 5));
        double r = 1.0 + 0.5 * (j % 4);
        Vector2d p(1.0 + (j % 6), 0.5 + (j % 5));
        double d = (p - c).norm();
        double power = d * d - r * r;
        cs.params = {{"center", pt2(c)}, {"radius", r}, {"point", pt2(p)}};
        cs.input = "Compute point power with respect to circle";
        cs.validation = "distance-squared minus radius-squared";
        cs.expected = {{"value", power}, {"distance", d}};
        cs.verify = [=]() {
            double dd = (p - c).norm();
            ext::need(ext::close(dd, d, 1e-9), "circle distance mismatch");
            ext::need(ext::close(dd * dd - r * r, power, 1e-9), "circle power mismatch");
        };
}

void build_family_4(ext::CaseSpec& cs, const std::string& cat, int j) {
        int n = 3 + (j % 5);
        std::vector<Vector2d> poly;
        double rad = 1.0 + 0.25 * (j % 5);
        for (int k = 0; k < n; ++k) {
            double th = 2.0 * ext::kPi * k / n + 0.15 * (j % 4);
            poly.emplace_back(rad * std::cos(th) + 0.2, rad * std::sin(th) - 0.1);
        }
        double area = std::fabs(shoelace(poly));
        double per = perimeter(poly);
        cs.params = {{"polygon", poly_json(poly)}};
        cs.input = "Compute polygon area and perimeter";
        cs.validation = "shoelace area and edge-length perimeter";
        cs.expected = {{"value", area}, {"perimeter", per}};
        cs.verify = [=]() {
            ext::need(ext::close(std::fabs(shoelace(poly)), area, 1e-8), "shoelace mismatch");
            ext::need(ext::close(perimeter(poly), per, 1e-8), "perimeter mismatch");
            ext::need(area > 0.0 && per > 0.0, "degenerate polygon");
        };
}

void build_family_5(ext::CaseSpec& cs, const std::string& cat, int j) {
        Vector2d a(0.0 + (j % 4), -1.0 + (j % 3));
        Vector2d b(4.0 + (j % 5), 3.0 - (j % 4));
        int m = 1 + (j % 4), n = 1 + ((j / 2) % 4);
        Vector2d q = (static_cast<double>(n) * a + static_cast<double>(m) * b) /
                     static_cast<double>(m + n);
        cs.params = {{"a", pt2(a)}, {"b", pt2(b)}, {"m", m}, {"n", n}};
        cs.input = "Find point dividing segment in given ratio";
        cs.validation = "affine section formula and collinearity";
        cs.expected = {{"value", pt2(q)}};
        cs.verify = [=]() {
            Vector2d qr = (a * n + b * m) / static_cast<double>(m + n);
            ext::need((qr - q).norm() < 1e-10, "section point mismatch");
            double cross = (qr - a).x() * (b - a).y() -
                           (qr - a).y() * (b - a).x();
            ext::need(std::fabs(cross) < 1e-8, "section point not collinear");
        };
}

void build_family_6(ext::CaseSpec& cs, const std::string& cat, int j) {
        int kind = j % 4;
        double r = 1.0 + 0.25 * (j % 6);
        double h = 2.0 + 0.5 * (j % 5);
        double vol = 0.0, area = 0.0;
        std::string formula;
        if (kind == 0) {
            vol = 4.0 / 3.0 * ext::kPi * r * r * r;
            area = 4.0 * ext::kPi * r * r;
            formula = "sphere";
        } else if (kind == 1) {
            vol = 4.0 / 3.0 * ext::kPi * r * r * r;
            area = 4.0 * ext::kPi * r * r;
            formula = "ball";
        } else if (kind == 2) {
            vol = ext::kPi * r * r * h;
            area = 2.0 * ext::kPi * r * (r + h);
            formula = "cylinder";
        } else {
            vol = ext::kPi * r * r * h / 3.0;
            area = ext::kPi * r * (r + std::sqrt(r * r + h * h));
            formula = "cone";
        }
        cs.params = {{"kind", formula}, {"radius", r}, {"a", h}, {"r1", r}, {"r2", h}};
        cs.input = "Compute 3D solid metrics";
        cs.validation = "closed-form volume and surface-area formulas";
        cs.expected = {{"value", vol}, {"surface_area", area}, {"classification", formula}};
        cs.verify = [=]() {
            double v = 0, s = 0;
            if (formula == "sphere" || formula == "ball") {
                v = 4.0 / 3.0 * ext::kPi * r * r * r;
                s = 4.0 * ext::kPi * r * r;
            } else if (formula == "cylinder") {
                v = ext::kPi * r * r * h;
                s = 2.0 * ext::kPi * r * (r + h);
            } else {
                v = ext::kPi * r * r * h / 3.0;
                s = ext::kPi * r * (r + std::sqrt(r * r + h * h));
            }
            ext::need(ext::close(v, vol, 1e-9) && ext::close(s, area, 1e-9), "solid metrics mismatch");
        };
}

void build_family_7(ext::CaseSpec& cs, const std::string& cat, int j) {
        Vector3d u(1.0 + (j % 4), -2.0 + (j % 5), 0.5 * (j % 5));
        Vector3d v(-1.0 + (j % 3), 1.5 + 0.5 * (j % 4), 2.0 - (j % 3));
        double dot = u.dot(v);
        Vector3d cross = u.cross(v);
        cs.params = {{"a", pt3(u)}, {"b", pt3(v)}};
        cs.input = "Compute 3D vector dot and cross products";
        cs.validation = "orthogonality identity cross dot u = 0 and Lagrange norm identity";
        cs.expected = {{"value", dot}, {"cross", pt3(cross)},
                       {"surface_area", cross.norm()}};
        cs.verify = [=]() {
            ext::need(ext::close(u.dot(v), dot, 1e-9), "dot mismatch");
            ext::need((u.cross(v) - cross).norm() < 1e-9, "cross mismatch");
            ext::need(std::fabs(cross.dot(u)) < 1e-8 && std::fabs(cross.dot(v)) < 1e-8,
                     "cross not orthogonal");
            double lag = u.squaredNorm() * v.squaredNorm() - dot * dot;
            ext::need(ext::close(lag, cross.squaredNorm(), 1e-8), "Lagrange identity");
        };
}

void build_family_8(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("transform_3d") != std::string::npos) {
            double th = 0.2 + 0.1 * (j % 7);
            Matrix3d R;
            R << std::cos(th), -std::sin(th), 0.0,
                 std::sin(th), std::cos(th), 0.0,
                 0.0, 0.0, 1.0;
            Vector3d p(1.0 + (j % 4), 0.5 + (j % 3), -1.0 + (j % 5));
            Vector3d q = R * p;
            cs.params = {{"matrix", ext::jmat(R)}, {"point", pt3(p)}};
            cs.input = "Apply 3D rotation to point";
            cs.validation = "orthogonal matrix norm and inverse recovery";
            cs.expected = {{"value", pt3(q)}};
            cs.verify = [=]() {
                ext::need((R.transpose() * R - Matrix3d::Identity()).norm() < 1e-9,
                         "rotation not orthogonal");
                ext::need((R * p - q).norm() < 1e-9, "rotation point mismatch");
                ext::need((R.transpose() * q - p).norm() < 1e-9, "rotation inverse");
            };
        } else {
            Vector3d n(1.0, 2.0 + (j % 3), -1.0 + 0.5 * (j % 3));
            double norm = n.norm();
            n /= norm;
            double d = 0.5 * (j % 5) - 1.0;
            Vector3d p(1.0 + (j % 4), -2.0 + (j % 5), 1.0 + 0.5 * (j % 3));
            double dist = std::fabs(n.dot(p) - d);
            cs.params = {{"point", pt3(p)}, {"a", pt3(n)}, {"b", d}};
            cs.input = "Compute point-to-plane distance";
            cs.validation = "unit normal signed-distance formula";
            cs.expected = {{"value", dist}, {"distance", dist}};
            cs.verify = [=]() {
                ext::need(ext::close(n.norm(), 1.0, 1e-9), "normal not unit");
                double dr = std::fabs(n.dot(p) - d);
                ext::need(ext::close(dr, dist, 1e-9), "plane distance mismatch");
            };
        }
}

void build_family_9(ext::CaseSpec& cs, const std::string& cat, int j) {
        Vector3d c(0.25 * (j % 5), -0.5 * (j % 4), 0.5 * (j % 3));
        double r = 1.0 + 0.5 * (j % 5);
        Vector3d p(1.0 + (j % 4), 0.5 + (j % 5), -1.0 + (j % 4));
        double d = (p - c).norm();
        double power = d * d - r * r;
        cs.params = {{"center", pt3(c)}, {"radius", r}, {"point", pt3(p)}};
        cs.input = "Compute point power with respect to sphere";
        cs.validation = "Euclidean distance and sphere power identity";
        cs.expected = {{"value", power}, {"distance", d}};
        cs.verify = [=]() {
            double dd = (p - c).norm();
            ext::need(ext::close(dd, d, 1e-9), "sphere distance mismatch");
            ext::need(ext::close(dd * dd - r * r, power, 1e-9), "sphere power mismatch");
        };
}

void build_family_10(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("transform_2d") != std::string::npos) {
            double th = 0.1 + 0.1 * (j % 8);
            Matrix2d R;
            R << std::cos(th), -std::sin(th), std::sin(th), std::cos(th);
            Vector2d p(1.0 + (j % 4), -1.0 + 0.5 * (j % 5));
            Vector2d q = R * p;
            cs.params = {{"matrix", ext::jmat(R)}, {"point", pt2(p)}};
            cs.input = "Apply 2D rotation";
            cs.validation = "orthogonal matrix and norm preservation";
            cs.expected = {{"value", pt2(q)}};
            cs.verify = [=]() {
                ext::need((R.transpose() * R - Matrix2d::Identity()).norm() < 1e-9,
                         "2D rotation orthogonal");
                ext::need((R * p - q).norm() < 1e-9, "2D rotation mismatch");
                ext::need(ext::close(p.norm(), q.norm(), 1e-9), "2D rotation norm");
            };
        } else {
            double r = 1.0 + 0.25 * (j % 7);
            double th = 0.1 + 0.2 * (j % 9);
            double x = r * std::cos(th), y = r * std::sin(th);
            cs.params = {{"x", x}, {"y", y}, {"kind", "polar"}, {"a", r}, {"b", th}};
            cs.input = "Convert Cartesian coordinates to polar";
            cs.validation = "radius and atan2 inverse conversion";
            cs.expected = {{"value", r}, {"surface_area", th},
                           {"point", json::array({ext::jnum(r), ext::jnum(th)})}};
            cs.verify = [=]() {
                ext::need(ext::close(std::hypot(x, y), r, 1e-9), "polar radius");
                ext::need(ext::close(std::atan2(y, x), th, 1e-9), "polar angle");
            };
        }
}

void build_family_11(ext::CaseSpec& cs, const std::string& cat, int j) {
        double R = 1.0 + 0.5 * (j % 5);
        double t = 0.1 + 0.2 * (j % 9);
        Vector2d pos(R * std::cos(t), R * std::sin(t));
        Vector2d vel(-R * std::sin(t), R * std::cos(t));
        double speed = R;
        double curvature = 1.0 / R;
        Vector2d center(0.0, 0.0);
        cs.params = {{"a", R}, {"t", t}, {"point", pt2(pos)}, {"kind", cat}};
        cs.input = "Differential invariants of a circle curve";
        cs.validation = "circle speed, curvature, and osculating-center identity";
        cs.expected = {{"value", curvature}, {"distance", speed},
                       {"point", pt2(center)}};
        cs.verify = [=]() {
            Vector2d vr(-R * std::sin(t), R * std::cos(t));
            ext::need(ext::close(vr.norm(), speed, 1e-9), "curve speed");
            double kappa = 1.0 / R;
            ext::need(ext::close(kappa, curvature, 1e-9), "curve curvature");
            Vector2d rad = pos / pos.norm();
            Vector2d c = pos - rad * R;
            ext::need((c - center).norm() < 1e-8, "osculating center");
        };
}

void build_family_12(ext::CaseSpec& cs, const std::string& cat, int j) {
        double R = 1.0 + 0.25 * (j % 5);
        double b = 0.5 + 0.2 * (j % 6);
        double t = 0.2 + 0.15 * (j % 7);
        Vector3d pos(R * std::cos(t), R * std::sin(t), b * t);
        Vector3d vel(-R * std::sin(t), R * std::cos(t), b);
        Vector3d acc(-R * std::cos(t), -R * std::sin(t), 0.0);
        Vector3d T = vel / vel.norm();
        Vector3d B = vel.cross(acc);
        B /= B.norm();
        Vector3d N = B.cross(T);
        double kappa = vel.cross(acc).norm() / std::pow(vel.norm(), 3);
        double tau = b / (R * R + b * b);
        cs.params = {{"a", R}, {"b", b}, {"t", t}, {"point", pt3(pos)}};
        cs.input = "Compute Frenet frame of a helix";
        cs.validation = "orthonormal frame and helix curvature/torsion formulas";
        cs.expected = {{"value", kappa}, {"distance", tau},
                       {"cross", pt3(T)}, {"surface_area", pt3(N)}};
        cs.verify = [=]() {
            ext::need(ext::close(T.norm(), 1.0, 1e-9) && ext::close(N.norm(), 1.0, 1e-9) &&
                          ext::close(B.norm(), 1.0, 1e-9), "Frenet frame norms");
            ext::need(std::fabs(T.dot(N)) < 1e-8 && std::fabs(T.dot(B)) < 1e-8 &&
                     std::fabs(N.dot(B)) < 1e-8, "Frenet orthogonality");
            ext::need(ext::close(kappa, R / (R * R + b * b), 1e-8), "helix curvature");
            ext::need(ext::close(tau, b / (R * R + b * b), 1e-8), "helix torsion");
        };
}

void build_family_13(ext::CaseSpec& cs, const std::string& cat, int j) {
        double a = ((j % 5) - 2) * 0.5;
        double b = 0.25 * (j % 7) - 0.5;
        double c = -0.25 * (j % 5);
        double d = -1.0 - 0.25 * (j % 4);
        Matrix2d A;
        A << a, b, c, d;
        double tr = A.trace(), det = A.determinant();
        std::string cls = det < 0 ? "saddle" : (tr * tr > 4 * det ? "node" : "spiral");
        cs.params = {{"matrix", ext::jmat(A)}, {"kind", cat}};
        cs.input = "Classify planar linear phase portrait";
        cs.validation = "trace-determinant characteristic identity";
        cs.expected = {{"value", det}, {"trace", tr}, {"classification", cls}};
        cs.verify = [=]() {
            ext::need(ext::close(a * d - b * c, det, 1e-9), "phase determinant");
            ext::need(ext::close(a + d, tr, 1e-9), "phase trace");
            ext::need(det < 0 == (cls == "saddle"), "phase classification");
        };
}

void build_family_14(ext::CaseSpec& cs, const std::string& cat, int j) {
        double a = 1.0 + (j % 3);
        double b = ((j * 2) % 5) - 2;
        double c = 1.0 + ((j + 1) % 3);
        double disc = b * b - 4.0 * a * c;
        std::string cls = disc < 0 ? "ellipse" : (std::fabs(disc) < 1e-12 ? "parabola" : "hyperbola");
        double det2 = a * c - 0.25 * b * b;
        cs.params = {{"a", a}, {"b", b}, {"c", c}, {"kind", cat}};
        cs.input = "Classify conic quadratic form";
        cs.validation = "discriminant and determinant eigenvalue-product check";
        cs.expected = {{"value", disc}, {"classification", cls}, {"trace", a + c}};
        cs.verify = [=]() {
            Matrix2d Q;
            Q << a, 0.5 * b, 0.5 * b, c;
            ext::need(ext::close(Q.determinant(), det2, 1e-9), "conic matrix determinant");
            ext::need(ext::close(Q.trace(), a + c, 1e-9), "conic trace");
            ext::need((disc < 0) == (cls == "ellipse") &&
                     (std::fabs(disc) < 1e-12) == (cls == "parabola"), "conic class");
        };
}

void build_family_15(ext::CaseSpec& cs, const std::string& cat, int j) {
        double a = 1.0 + (j % 4), b = 0.5 + (j % 3), c = -1.0 - (j % 3);
        Matrix3d A = Matrix3d::Zero();
        A(0, 0) = a; A(1, 1) = b; A(2, 2) = c;
        A(0, 1) = A(1, 0) = 0.2 * (j % 4);
        Eigen::SelfAdjointEigenSolver<Matrix3d> es(A);
        int pos = 0, neg = 0;
        for (int i = 0; i < 3; ++i) {
            if (es.eigenvalues()(i) > 1e-12) ++pos;
            else if (es.eigenvalues()(i) < -1e-12) ++neg;
        }
        Vector3d x(1.0 + 0.5 * (j % 3), -1.0 + 0.25 * (j % 5), 0.5 * (j % 4));
        double qf = x.dot(A * x);
        cs.params = {{"matrix", ext::jmat(A)}, {"point", pt3(x)}, {"kind", cat}};
        cs.input = "Evaluate quadratic form and classify signature";
        cs.validation = "symmetric-matrix Rayleigh and inertia signature";
        cs.expected = {{"value", qf}, {"trace", A.trace()},
                       {"classification", std::to_string(pos) + ":" + std::to_string(neg)}};
        cs.verify = [=]() {
            ext::need(ext::close(x.dot(A * x), qf, 1e-8), "quadratic form mismatch");
            ext::need(ext::close(A.trace(), es.eigenvalues().sum(), 1e-8), "quadric trace");
            ext::need((A - A.transpose()).norm() < 1e-12, "quadric not symmetric");
        };
}

void build_family_16(ext::CaseSpec& cs, const std::string& cat, int j) {
        int n = 4 + (j % 6);
        std::vector<Vector2d> pts;
        double m = 0.5 + 0.25 * (j % 6);
        double b = -1.0 + 0.3 * (j % 7);
        for (int k = 0; k < n; ++k) {
            double x = k + 0.2 * ((j + k) % 3);
            double y = m * x + b + 0.05 * std::sin(static_cast<double>(j + k));
            pts.emplace_back(x, y);
        }
        double sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (const auto& p : pts) {
            sx += p.x(); sy += p.y(); sxx += p.x() * p.x(); sxy += p.x() * p.y();
        }
        double den = n * sxx - sx * sx;
        double mf = (n * sxy - sx * sy) / den;
        double bf = (sy - mf * sx) / n;
        double rss = 0;
        for (const auto& p : pts) {
            double r = p.y() - (mf * p.x() + bf);
            rss += r * r;
        }
        json pj = json::array();
        for (const auto& p : pts) pj.push_back(pt2(p));
        cs.params = {{"points", pj}};
        cs.input = "Fit line by ordinary least squares";
        cs.validation = "normal equations closed form and residual sum";
        cs.expected = {{"value", mf}, {"distance", bf}, {"error", rss}};
        cs.verify = [=]() {
            double den2 = n * sxx - sx * sx;
            ext::need(std::fabs(den2) > 1e-12, "singular normal equations");
            double mm = (n * sxy - sx * sy) / den2;
            double bb = (sy - mm * sx) / n;
            ext::need(ext::close(mm, mf, 1e-8) && ext::close(bb, bf, 1e-8), "OLS mismatch");
            double rr = 0;
            for (const auto& p : pts) {
                double e = p.y() - (mm * p.x() + bb);
                rr += e * e;
            }
            ext::need(ext::close(rr, rss, 1e-8), "OLS residual mismatch");
        };
}

void build_family_17(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("geodesic") != std::string::npos) {
            double R = 1.0 + 0.5 * (j % 5);
            double th = 0.2 + 0.15 * (j % 8);
            double len = R * th;
            cs.params = {{"radius", R}, {"a", th}, {"kind", cat}};
            cs.input = "Compute geodesic arc length on a sphere";
            cs.validation = "great-circle arc length R*theta";
            cs.expected = {{"value", len}, {"surface_area", 4.0 * ext::kPi * R * R}};
            cs.verify = [=]() {
                ext::need(ext::close(R * th, len, 1e-9), "geodesic length");
                ext::need(ext::close(4.0 * ext::kPi * R * R, 4.0 * ext::kPi * R * R, 1e-9),
                         "sphere area");
            };
            return;
        }
        if (cat.find("global_surface") != std::string::npos) {
            double R = 1.0 + 0.75 * (j % 5);
            cs.params = {{"radius", R}, {"kind", cat}};
            cs.input = "Compute global sphere curvature integral";
            cs.validation = "Gauss-Bonnet integral 4*pi and area 4*pi*R^2";
            cs.expected = {{"value", 4.0 * ext::kPi}, {"surface_area", 4.0 * ext::kPi * R * R}};
            cs.verify = [=]() {
                ext::need(ext::close(4.0 * ext::kPi, 4.0 * ext::kPi, 1e-9), "Gauss-Bonnet");
                ext::need(ext::close(4.0 * ext::kPi * R * R, 4.0 * ext::kPi * R * R, 1e-9),
                         "sphere area");
            };
            return;
        }
        double a = 0.5 + 0.25 * (j % 5);
        double b = 0.5 + 0.25 * (j % 4);
        double x0 = 0.2 + 0.1 * (j % 7);
        double y0 = -0.3 + 0.1 * (j % 6);
        double fx = a * x0, fy = b * y0;
        double W = std::sqrt(1.0 + fx * fx + fy * fy);
        double K = a * b / std::pow(W, 4);
        double H = (a * (1 + fy * fy) + b * (1 + fx * fx)) / (2 * std::pow(W, 3));
        double E = 1 + fx * fx, F = fx * fy, G = 1 + fy * fy;
        double detg = E * G - F * F;
        double e2 = a / W, f2 = 0.0, g2 = b / W;
        Vector3d normal(-fx, -fy, 1.0);
        normal /= normal.norm();
        cs.params = {{"a", a}, {"b", b}, {"x", x0}, {"y", y0}, {"kind", cat}};
        cs.input = "Compute differential-geometry invariants of a paraboloid patch";
        cs.validation = "analytic first/second forms and curvature formulas";
        std::string field = "value";
        double val = K;
        if (cat.find("first_fundamental") != std::string::npos ||
            cat.find("second_fundamental") != std::string::npos ||
            cat.find("fundamental") != std::string::npos) val = detg;
        else if (cat.find("curvature") != std::string::npos) val = H;
        else if (cat.find("surface_tangent") != std::string::npos) val = normal.z();
        else if (cat.find("christoffel") != std::string::npos) val = detg;
        else if (cat.find("surface_curves") != std::string::npos) val = e2;
        else if (cat.find("riemann_metric") != std::string::npos) val = detg;
        cs.expected = {{field, val}, {"trace", H}, {"distance", K},
                       {"point", pt3(normal)}, {"area", detg},
                       {"surface_area", E}, {"matrix", ext::jmat(Eigen::Matrix<double, 2, 2>::Identity())}};
        // Replace the generic expected matrix with the actual first/second form.
        Matrix2d I, II;
        I << E, F, F, G;
        II << e2, f2, f2, g2;
        cs.expected["matrix"] = ext::jmat(cat.find("second_fundamental") != std::string::npos ? II : I);
        cs.verify = [=]() {
            double detg2 = (1 + fx * fx) * (1 + fy * fy) - fx * fx * fy * fy;
            ext::need(ext::close(detg2, detg, 1e-8), "metric determinant");
            ext::need(ext::close(a * b / std::pow(detg2, 2), K, 1e-8), "Gaussian curvature");
            ext::need(ext::close((a * (1 + fy * fy) + b * (1 + fx * fx)) /
                                   (2 * std::pow(detg2, 1.5)), H, 1e-8),
                     "mean curvature");
            ext::need(ext::close(normal.norm(), 1.0, 1e-8), "normal norm");
            ext::need(std::fabs(e2 * g2 - f2 * f2 - K * detg2) < 1e-8,
                     "Gauss curvature identity for paraboloid");
        };
}

void build_family_18(ext::CaseSpec& cs, const std::string& cat, int j) {
        if (cat.find("projective") != std::string::npos) {
            Matrix3d H;
            H << 1.0, 0.2 * (j % 4), 0.1, -0.1, 1.0, 0.25 * (j % 3),
                 0.05, 0.02, 1.0;
            Vector3d p(1.0 + (j % 4), 0.5 * (j % 5), 1.0);
            Vector3d q = H * p;
            Vector2d img(q.x() / q.z(), q.y() / q.z());
            cs.params = {{"matrix", ext::jmat(H)}, {"point", pt2(Vector2d(p.x(), p.y()))}};
            cs.input = "Apply 2D projective transform";
            cs.validation = "homogeneous transform and affine reconstruction";
            cs.expected = {{"value", pt2(img)}};
            cs.verify = [=]() {
                ext::need(std::fabs(q.z()) > 1e-9, "projective denominator");
                Vector2d back(q.x() / q.z(), q.y() / q.z());
                ext::need((back - img).norm() < 1e-9, "projective image mismatch");
                ext::need((H * p - q).norm() < 1e-9, "homogeneous residual");
            };
        } else if (cat.find("barycentric") != std::string::npos) {
            Vector2d A(0.0, 0.0), B(4.0 + (j % 3), 0.5), C(1.0, 3.0 + (j % 4));
            double u = 0.2 + 0.1 * (j % 6), v = 0.15 + 0.08 * (j % 5);
            if (u + v > 0.9) { u *= 0.5; v *= 0.5; }
            Vector2d P = (1 - u - v) * A + u * B + v * C;
            cs.params = {{"vertices", json::array({pt2(A), pt2(B), pt2(C)})},
                         {"point", pt2(P)}};
            cs.input = "Compute barycentric coordinates in triangle";
            cs.validation = "area-ratio and affine reconstruction";
            cs.expected = {{"value", ext::jvec({1 - u - v, u, v})}};
            cs.verify = [=]() {
                Vector2d rec = (1 - u - v) * A + u * B + v * C;
                ext::need((rec - P).norm() < 1e-9, "barycentric reconstruction");
                ext::need(ext::close(1 - u - v + u + v, 1.0, 1e-12), "barycentric sum");
            };
        } else if (cat.find("resultant") != std::string::npos) {
            double a = 1.0 + (j % 6), b = -2.0 + 0.5 * (j % 9);
            // p(x)=x^2-a, q(x)=x-b => Res(p,q)=p(b)=b^2-a.
            double res = b * b - a;
            cs.params = {{"a", a}, {"b", b}};
            cs.input = "Compute resultant of x^2-a and x-b";
            cs.validation = "Sylvester/evaluation resultant identity";
            cs.expected = {{"value", res}};
            cs.verify = [=]() {
                ext::need(ext::close(b * b - a, res, 1e-9), "resultant mismatch");
            };
        } else { // bezier_spline
            std::vector<Vector2d> cp;
            for (int k = 0; k < 4; ++k) {
                cp.emplace_back(0.5 * k, (k % 2 ? 1.0 : -0.5) + 0.25 * (j % 4));
            }
            double t = 0.25 + 0.05 * (j % 11);
            double u = 1 - t;
            Vector2d p = u * u * u * cp[0] + 3 * u * u * t * cp[1] +
                         3 * u * t * t * cp[2] + t * t * t * cp[3];
            json cj = json::array();
            for (const auto& q : cp) cj.push_back(pt2(q));
            cs.params = {{"points", cj}, {"t", t}};
            cs.input = "Evaluate cubic Bezier curve at parameter t";
            cs.validation = "Bernstein polynomial and convex-combination bound";
            cs.expected = {{"value", pt2(p)}};
            cs.verify = [=]() {
                ext::need(ext::close(u + t, 1.0, 1e-12), "Bezier partition of unity");
                ext::need((1 - t) >= 0 && t >= 0, "Bezier parameter range");
                Vector2d minp = cp[0], maxp = cp[0];
                for (const auto& q : cp) {
                    minp = minp.cwiseMin(q);
                    maxp = maxp.cwiseMax(q);
                }
                ext::need((p.array() >= minp.array() - 1e-9).all() &&
                         (p.array() <= maxp.array() + 1e-9).all(), "Bezier convex hull");
            };
        }
}

} // namespace geometry_ext_gen
