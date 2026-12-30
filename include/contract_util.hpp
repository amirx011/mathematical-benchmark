// SPDX-License-Identifier: GPL-3.0-or-later
// Helpers for building ProblemContract request/expected JSON from actual test inputs.
#pragma once

#include "framework.hpp"

#include <Eigen/Core>
#include <nlohmann/json.hpp>

#include <cmath>
#include <complex>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace harness {

using cjson = nlohmann::json;

inline cjson jsafe_num(double v) {
    if (std::isnan(v) || std::isinf(v)) return nullptr;
    return v;
}

inline std::string num_str(double v, int prec = 15) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    std::ostringstream os;
    os << std::setprecision(prec) << v;
    return os.str();
}

inline std::string cplx_str(const std::complex<double>& z, int prec = 15) {
    return "(" + num_str(z.real(), prec) + ", " + num_str(z.imag(), prec) + ")";
}

template <typename Derived>
inline cjson mat_json(const Eigen::MatrixBase<Derived>& m) {
    cjson rows = cjson::array();
    for (int i = 0; i < m.rows(); ++i) {
        cjson row = cjson::array();
        for (int j = 0; j < m.cols(); ++j) row.push_back(jsafe_num(static_cast<double>(m(i, j))));
        rows.push_back(row);
    }
    return rows;
}

template <typename Derived>
inline cjson cplx_mat_json(const Eigen::MatrixBase<Derived>& m) {
    cjson rows = cjson::array();
    for (int i = 0; i < m.rows(); ++i) {
        cjson row = cjson::array();
        for (int j = 0; j < m.cols(); ++j) {
            auto z = m(i, j);
            row.push_back(cjson::array({jsafe_num(static_cast<double>(z.real())),
                                        jsafe_num(static_cast<double>(z.imag()))}));
        }
        rows.push_back(row);
    }
    return rows;
}

template <typename Derived>
inline cjson vec_json(const Eigen::MatrixBase<Derived>& v) {
    cjson a = cjson::array();
    for (int i = 0; i < v.size(); ++i) a.push_back(jsafe_num(static_cast<double>(v(i))));
    return a;
}

inline cjson cplx_vec_json(const std::vector<std::complex<double>>& v) {
    cjson a = cjson::array();
    for (const auto& z : v)
        a.push_back(cjson::array({jsafe_num(z.real()), jsafe_num(z.imag())}));
    return a;
}

template <typename Derived>
inline std::string mat_csv(const Eigen::MatrixBase<Derived>& m, int prec = 15) {
    std::ostringstream os;
    os << std::setprecision(prec);
    for (int i = 0; i < m.rows(); ++i) {
        if (i) os << "; ";
        for (int j = 0; j < m.cols(); ++j) {
            if (j) os << ", ";
            os << static_cast<double>(m(i, j));
        }
    }
    return os.str();
}

template <typename Derived>
inline std::string vec_csv(const Eigen::MatrixBase<Derived>& v, int prec = 15) {
    std::ostringstream os;
    os << std::setprecision(prec);
    for (int i = 0; i < v.size(); ++i) {
        if (i) os << ", ";
        os << static_cast<double>(v(i));
    }
    return os.str();
}

template <typename Derived>
inline std::string vec_semicolon(const Eigen::MatrixBase<Derived>& v, int prec = 15) {
    std::ostringstream os;
    os << std::setprecision(prec);
    for (int i = 0; i < v.size(); ++i) {
        if (i) os << "; ";
        os << static_cast<double>(v(i));
    }
    return os.str();
}

inline std::string cplx_csv(const std::complex<double>& z, int prec = 15) {
    std::ostringstream os;
    os << std::setprecision(prec) << z.real();
    if (z.imag() >= 0) os << "+" << z.imag() << "*i";
    else os << z.imag() << "*i";
    return os.str();
}

} // namespace harness
