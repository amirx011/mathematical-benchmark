// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helpers and family builders for the linear_algebra_extensions suite.
#pragma once

// Deterministic linear-algebra extension suite (LA-1001..4500). Each case
// emits a canonical contract and validates its result with an independent
// local Eigen/closed-form oracle.
#include "la_deps.hpp"
#include "extension_common.hpp"
#include "extension_category_tables.hpp"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <Eigen/QR>
#include <Eigen/Cholesky>
#include <Eigen/SVD>
#include <unsupported/Eigen/MatrixFunctions>
#include <unsupported/Eigen/KroneckerProduct>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace la_ext_gen {


using ext::json;

using Eigen::MatrixXd;

using Eigen::VectorXd;


inline MatrixXd small_matrix(int n, int j, int offset = 0) {
    MatrixXd A(n, n);
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c) {
            if (r == c) A(r, c) = 2.0 + ((j + r * 3 + offset) % 5);
            else A(r, c) = (((j * 3 + r * 5 + c * 7 + offset) % 5) - 2) * 0.5;
        }
    return A;
}


inline MatrixXd spd_matrix(int n, int j) {
    MatrixXd B = small_matrix(n, j) * 0.5;
    MatrixXd A = B.transpose() * B + MatrixXd::Identity(n, n) * (1.0 + (j % 3));
    return A;
}


inline MatrixXd rref_local(const MatrixXd& in, double& rank_out, int& pivot_cols) {
    MatrixXd A = in;
    const int m = static_cast<int>(A.rows()), n = static_cast<int>(A.cols());
    int row = 0;
    pivot_cols = 0;
    for (int col = 0; col < n && row < m; ++col) {
        int piv = row;
        for (int r = row + 1; r < m; ++r)
            if (std::fabs(A(r, col)) > std::fabs(A(piv, col))) piv = r;
        if (std::fabs(A(piv, col)) < 1e-10) continue;
        A.row(row).swap(A.row(piv));
        double p = A(row, col);
        A.row(row) /= p;
        for (int r = 0; r < m; ++r) {
            if (r == row) continue;
            double f = A(r, col);
            if (std::fabs(f) > 1e-12) A.row(r) -= f * A.row(row);
        }
        ++row;
        ++pivot_cols;
    }
    rank_out = static_cast<double>(row);
    return A;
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

} // namespace la_ext_gen
