// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helpers and family builders for the geometry_extensions suite.
#pragma once

// Deterministic geometry extension suite (GEO-0501..3000). Every case emits
// canonical ProblemSpec/OracleSpec contracts and validates its answer with an
// independent local numerical or analytic oracle.
#include "geo_deps.hpp"
#include "extension_common.hpp"
#include "extension_category_tables.hpp"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <vector>

namespace geometry_ext_gen {


using ext::json;

using Eigen::Matrix2d;

using Eigen::Matrix3d;

using Eigen::Vector2d;

using Eigen::Vector3d;


inline json pt2(const Vector2d& p) { return json::array({ext::jnum(p.x()), ext::jnum(p.y())}); }

inline json pt3(const Vector3d& p) {
    return json::array({ext::jnum(p.x()), ext::jnum(p.y()), ext::jnum(p.z())});
}

inline Vector2d v2(const json& j) {
    ext::need(j.is_array() && j.size() >= 2, "expected 2D point");
    return {j[0].get<double>(), j[1].get<double>()};
}

inline Vector3d v3(const json& j) {
    ext::need(j.is_array() && j.size() >= 3, "expected 3D point");
    return {j[0].get<double>(), j[1].get<double>(), j[2].get<double>()};
}

inline std::vector<Vector2d> poly2(const json& a) {
    ext::need(a.is_array() && a.size() >= 3, "expected polygon with >= 3 vertices");
    std::vector<Vector2d> out;
    for (const auto& p : a) out.push_back(v2(p));
    return out;
}

inline json poly_json(const std::vector<Vector2d>& poly) {
    json a = json::array();
    for (const auto& p : poly) a.push_back(pt2(p));
    return a;
}

inline double shoelace(const std::vector<Vector2d>& poly) {
    double s = 0.0;
    for (size_t i = 0; i < poly.size(); ++i) {
        const auto& a = poly[i];
        const auto& b = poly[(i + 1) % poly.size()];
        s += a.x() * b.y() - b.x() * a.y();
    }
    return 0.5 * s;
}

inline double perimeter(const std::vector<Vector2d>& poly) {
    double s = 0.0;
    for (size_t i = 0; i < poly.size(); ++i)
        s += (poly[(i + 1) % poly.size()] - poly[i]).norm();
    return s;
}

void build_family_0(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_1(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_2(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_3(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_4(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_5(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_6(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_7(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_8(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_9(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_10(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_11(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_12(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_13(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_14(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_15(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_16(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_17(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_18(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_19(ext::CaseSpec& cs, const std::string& cat, int j);
void build_family_20(ext::CaseSpec& cs, const std::string& cat, int j);

} // namespace geometry_ext_gen
