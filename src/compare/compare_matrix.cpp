// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_matrix.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

// ---------------------------------------------------------------------------
// Matrices and invariants
// ---------------------------------------------------------------------------


bool parse_matrix_text(const std::string& raw, Matrix& m);

// ---------------------------------------------------------------------------
// Complex-aware matrix helpers for strict decomposition invariants
// ---------------------------------------------------------------------------

bool cmat_rectangular(const CMatrix& m) {
    if (m.empty() || m[0].empty()) return false;
    const size_t cols = m[0].size();
    for (const auto& r : m) if (r.size() != cols) return false;
    return true;
}

bool cmat_all_finite(const CMatrix& m) {
    for (const auto& r : m)
        for (const auto& z : r)
            if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) return false;
    return true;
}

std::optional<CMatrix> parse_cmatrix_json(const json& j) {
    if (j.is_string()) {
        std::string s = j.get<std::string>();
        CMatrix m;
        if (parse_complex_matrix_text(s, m) && cmat_rectangular(m) && cmat_all_finite(m))
            return m;
        Matrix rm;
        if (parse_matrix_text(s, rm) && !rm.empty() && !rm[0].empty()) {
            bool rect = true;
            for (const auto& r : rm) if (r.size() != rm[0].size()) { rect = false; break; }
            if (!rect) return std::nullopt;
            CMatrix cm;
            for (const auto& r : rm) {
                std::vector<cd> cr;
                cr.reserve(r.size());
                for (double v : r) cr.emplace_back(v, 0.0);
                cm.push_back(std::move(cr));
            }
            return cm;
        }
        return std::nullopt;
    }
    if (!j.is_array() || j.empty()) return std::nullopt;
    CMatrix out;
    for (const auto& row : j) {
        if (!row.is_array() || row.empty()) return std::nullopt;
        std::vector<cd> r;
        r.reserve(row.size());
        for (const auto& cell : row) {
            if (cell.is_number()) {
                r.emplace_back(cell.get<double>(), 0.0);
            } else if (is_num_pair(cell)) {
                r.emplace_back(cell[0].get<double>(), cell[1].get<double>());
            } else if (cell.is_string()) {
                cd z;
                if (eval_complex_expr(cell.get<std::string>(), z)) {
                    r.push_back(z);
                } else {
                    double v = 0.0;
                    if (!eval_expr_strict(cell.get<std::string>(), nullptr, v))
                        return std::nullopt;
                    r.emplace_back(v, 0.0);
                }
            } else if (cell.is_object() && cell.contains("re") && cell.contains("im") &&
                       cell["re"].is_number() && cell["im"].is_number()) {
                r.emplace_back(cell["re"].get<double>(), cell["im"].get<double>());
            } else {
                return std::nullopt;
            }
        }
        out.push_back(std::move(r));
    }
    if (!cmat_rectangular(out) || !cmat_all_finite(out)) return std::nullopt;
    return out;
}

std::optional<CMatrix> named_complex_matrix(const NamedMap& nm, const std::string& key) {
    const auto* vals = find_named_all(nm, key);
    if (!vals) return std::nullopt;
    for (const auto& v : *vals) {
        auto m = parse_cmatrix_json(v);
        if (m) return m;
    }
    return std::nullopt;
}

std::optional<CMatrix> get_named_cmatrix(const NamedMap& nm,
                                         std::initializer_list<const char*> keys) {
    for (const char* key : keys) {
        auto m = named_complex_matrix(nm, key);
        if (m) return m;
    }
    return std::nullopt;
}

CMatrix cmat_identity(size_t n) {
    CMatrix I(n, std::vector<cd>(n, cd(0.0, 0.0)));
    for (size_t i = 0; i < n; ++i) I[i][i] = cd(1.0, 0.0);
    return I;
}

bool cmat_to_eigen(const CMatrix& a, Eigen::MatrixXcd& out) {
    if (a.empty() || a[0].empty()) return false;
    const size_t cols = a[0].size();
    for (const auto& row : a)
        if (row.size() != cols) return false;
    out.resize(static_cast<Eigen::Index>(a.size()),
               static_cast<Eigen::Index>(cols));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < cols; ++j)
            out(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = a[i][j];
    return true;
}

CMatrix eigen_to_cmat(const Eigen::MatrixXcd& m) {
    CMatrix out(static_cast<size_t>(m.rows()),
                std::vector<cd>(static_cast<size_t>(m.cols()), cd(0.0, 0.0)));
    for (Eigen::Index i = 0; i < m.rows(); ++i)
        for (Eigen::Index j = 0; j < m.cols(); ++j)
            out[static_cast<size_t>(i)][static_cast<size_t>(j)] = m(i, j);
    return out;
}

bool matrix_to_eigen(const std::vector<std::vector<double>>& a,
                     Eigen::MatrixXd& out) {
    if (a.empty() || a[0].empty()) return false;
    const size_t cols = a[0].size();
    for (const auto& row : a)
        if (row.size() != cols) return false;
    out.resize(static_cast<Eigen::Index>(a.size()),
               static_cast<Eigen::Index>(cols));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < cols; ++j)
            out(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = a[i][j];
    return true;
}

CMatrix cmat_mul(const CMatrix& a, const CMatrix& b) {
    if (a.empty() || b.empty() || a[0].size() != b.size()) return {};
    Eigen::MatrixXcd ea, eb;
    if (!cmat_to_eigen(a, ea) || !cmat_to_eigen(b, eb)) return {};
    if (ea.cols() != eb.rows()) return {};
    return eigen_to_cmat(ea * eb);
}

CMatrix cmat_sub(const CMatrix& a, const CMatrix& b);
double cmat_norm(const CMatrix& m);

constexpr size_t kFullMatrixCheckThreshold = 64;

// Deterministic splitmix64 stream used by the randomized residual checks.
struct ResidualRng {
    uint64_t state;
    explicit ResidualRng(uint64_t seed) : state(seed) {}
    uint64_t next_u64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double next_unit() {
        // Map 53 bits into [-1, 1).
        const uint64_t bits = next_u64() >> 11;
        const double u = static_cast<double>(bits) / 9007199254740992.0;
        return 2.0 * u - 1.0;
    }
};

bool cproduct_multiply(const std::vector<const CMatrix*>& factors, CMatrix& out) {
    if (factors.empty() || !factors[0]) return false;
    CMatrix acc = *factors[0];
    for (size_t i = 1; i < factors.size(); ++i) {
        if (!factors[i]) return false;
        acc = cmat_mul(acc, *factors[i]);
        if (acc.empty()) return false;
    }
    out = std::move(acc);
    return true;
}

struct EigenFactors {
    std::vector<Eigen::MatrixXcd> mats;
    size_t rows = 0;
    size_t cols = 0;

    bool build(const std::vector<const CMatrix*>& factors) {
        mats.clear();
        if (factors.empty()) return false;
        for (const CMatrix* f : factors) {
            Eigen::MatrixXcd m;
            if (!f || !cmat_to_eigen(*f, m)) return false;
            mats.push_back(std::move(m));
        }
        for (size_t i = 1; i < mats.size(); ++i)
            if (mats[i - 1].cols() != mats[i].rows()) return false;
        rows = static_cast<size_t>(mats.front().rows());
        cols = static_cast<size_t>(mats.back().cols());
        return true;
    }

    Eigen::VectorXcd apply(const Eigen::VectorXcd& x) const {
        Eigen::VectorXcd y = x;
        for (size_t i = mats.size(); i-- > 0;) y = mats[i] * y;
        return y;
    }
};

// Compare two products of matrices. Small products (<= 64 in every dimension)
// are multiplied in full via Eigen; large products use deterministic
// Freivalds-style vector residuals so verification stays O(k n^2) per trial
// instead of multiplying full dense matrices.
bool cproduct_close(const std::vector<const CMatrix*>& lhs,
                    const std::vector<const CMatrix*>& rhs,
                    double tol, double scale) {
    if (lhs.empty() || rhs.empty()) return false;
    size_t max_dim = 0;
    for (const CMatrix* f : lhs) {
        if (!f) return false;
        max_dim = std::max(max_dim, f->size());
        if (!f->empty()) max_dim = std::max(max_dim, (*f)[0].size());
    }
    for (const CMatrix* f : rhs) {
        if (!f) return false;
        max_dim = std::max(max_dim, f->size());
        if (!f->empty()) max_dim = std::max(max_dim, (*f)[0].size());
    }
    if (max_dim <= kFullMatrixCheckThreshold) {
        CMatrix a, b;
        if (!cproduct_multiply(lhs, a) || !cproduct_multiply(rhs, b)) return false;
        if (a.size() != b.size() || a[0].size() != b[0].size()) return false;
        CMatrix d = cmat_sub(a, b);
        if (d.empty()) return false;
        return cmat_norm(d) <= tol * scale;
    }
    EigenFactors lf, rf;
    if (!lf.build(lhs) || !rf.build(rhs)) return false;
    if (lf.rows != rf.rows || lf.cols != rf.cols) return false;
    ResidualRng rng(0x4f1bbcdcULL ^ (lf.rows * 1315423911ULL) ^
                    (lf.cols * 2654435761ULL));
    for (int trial = 0; trial < 8; ++trial) {
        Eigen::VectorXcd x(static_cast<Eigen::Index>(lf.cols));
        for (Eigen::Index i = 0; i < x.size(); ++i)
            x(i) = cd(rng.next_unit(), rng.next_unit());
        const double xnorm = x.norm();
        if (xnorm <= 1e-300) continue;
        Eigen::VectorXcd lx = lf.apply(x);
        Eigen::VectorXcd rx = rf.apply(x);
        if ((lx - rx).norm() > tol * scale * xnorm) return false;
    }
    return true;
}



CMatrix cmat_adjoint(const CMatrix& a) {
    if (a.empty()) return {};
    CMatrix t(a[0].size(), std::vector<cd>(a.size(), cd(0.0, 0.0)));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < a[0].size(); ++j)
            t[j][i] = std::conj(a[i][j]);
    return t;
}

CMatrix cmat_sub(const CMatrix& a, const CMatrix& b) {
    if (a.size() != b.size()) return {};
    CMatrix c = a;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].size() != b[i].size()) return {};
        for (size_t j = 0; j < a[i].size(); ++j) c[i][j] -= b[i][j];
    }
    return c;
}

double cmat_norm(const CMatrix& m) {
    double s = 0.0;
    for (const auto& r : m)
        for (const auto& z : r) s += std::norm(z);
    return std::sqrt(s);
}

bool is_lower_triangular_c(const CMatrix& m, double tol) {
    if (!cmat_rectangular(m)) return false;
    for (size_t i = 0; i < m.size(); ++i)
        for (size_t j = i + 1; j < m[i].size(); ++j)
            if (std::abs(m[i][j]) > tol) return false;
    return true;
}

bool is_upper_triangular_c(const CMatrix& m, double tol) {
    if (!cmat_rectangular(m)) return false;
    for (size_t i = 0; i < m.size(); ++i) {
        const size_t cols = m[i].size();
        for (size_t j = 0; j < std::min(i, cols); ++j)
            if (std::abs(m[i][j]) > tol) return false;
    }
    return true;
}

bool is_orthonormal_columns_c(const CMatrix& q, double tol) {
    if (!cmat_rectangular(q) || q.size() < q[0].size()) return false;
    if (!cmat_all_finite(q)) return false;
    Eigen::MatrixXcd eq;
    if (!cmat_to_eigen(q, eq)) return false;
    const size_t rows = q.size();
    const size_t cols = q[0].size();
    const double scale = std::max(1.0, std::sqrt(static_cast<double>(cols)));
    if (rows <= kFullMatrixCheckThreshold) {
        Eigen::MatrixXcd gram = eq.adjoint() * eq;
        gram -= Eigen::MatrixXcd::Identity(static_cast<Eigen::Index>(cols),
                                           static_cast<Eigen::Index>(cols));
        return gram.norm() <= tol * scale;
    }
    // Large matrices: exact column norms (O(m n)) plus randomized
    // Freivalds-style tests for the off-diagonal Gram entries.
    for (size_t j = 0; j < cols; ++j) {
        const double norm2 = eq.col(static_cast<Eigen::Index>(j)).squaredNorm();
        if (std::fabs(norm2 - 1.0) > tol * scale) return false;
    }
    ResidualRng rng(0x51a7f00dULL);
    for (int trial = 0; trial < 8; ++trial) {
        Eigen::VectorXcd x(static_cast<Eigen::Index>(cols));
        for (size_t j = 0; j < cols; ++j)
            x(static_cast<Eigen::Index>(j)) =
                cd(rng.next_unit(), rng.next_unit());
        Eigen::VectorXcd y = eq.adjoint() * (eq * x) - x;
        if (y.norm() > tol * scale * x.norm()) return false;
    }
    return true;
}

bool is_unitary_c(const CMatrix& q, double tol) {
    if (!cmat_rectangular(q) || q.size() != q[0].size()) return false;
    return is_orthonormal_columns_c(q, tol);
}

std::vector<double> real_symmetric_eigenvalues(std::vector<std::vector<double>> a) {
    const size_t n = a.size();
    if (n == 0) return {};
    Eigen::MatrixXd em;
    if (!matrix_to_eigen(a, em)) return {};
    em = 0.5 * (em + em.transpose());
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(em);
    if (solver.info() != Eigen::Success) return {};
    std::vector<double> vals(static_cast<size_t>(solver.eigenvalues().size()));
    for (Eigen::Index i = 0; i < solver.eigenvalues().size(); ++i)
        vals[static_cast<size_t>(i)] = solver.eigenvalues()(i);
    return vals;
}

std::vector<double> hermitian_eigenvalues(const CMatrix& h) {
    const size_t n = h.size();
    if (n == 0 || !cmat_rectangular(h) || h[0].size() != n) return {};
    Eigen::MatrixXcd eh;
    if (!cmat_to_eigen(h, eh)) return {};
    eh = 0.5 * (eh + eh.adjoint());
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(eh);
    if (solver.info() != Eigen::Success) return {};
    std::vector<double> vals(static_cast<size_t>(solver.eigenvalues().size()));
    for (Eigen::Index i = 0; i < solver.eigenvalues().size(); ++i)
        vals[static_cast<size_t>(i)] = solver.eigenvalues()(i);
    return vals;
}

bool is_hermitian_psd_c(const CMatrix& p, double tol) {
    if (!cmat_rectangular(p) || p.size() != p[0].size()) return false;
    if (!cmat_all_finite(p)) return false;
    double scale = std::max(1.0, cmat_norm(p));
    CMatrix diff = cmat_sub(p, cmat_adjoint(p));
    if (diff.empty() || cmat_norm(diff) > tol * scale) return false;
    auto ev = hermitian_eigenvalues(p);
    if (ev.empty()) return false;
    double min_eig = *std::min_element(ev.begin(), ev.end());
    return min_eig >= -tol * scale;
}

bool is_invertible_c(const CMatrix& p, double tol) {
    if (!cmat_rectangular(p) || p.size() != p[0].size()) return false;
    if (!cmat_all_finite(p)) return false;
    if (cmat_norm(p) <= tol) return false;
    Eigen::MatrixXcd ep;
    if (!cmat_to_eigen(p, ep)) return false;
    Eigen::JacobiSVD<Eigen::MatrixXcd> svd(ep);
    const auto& s = svd.singularValues();
    if (s.size() == 0 || s(0) <= tol) return false;
    const double smax = s(0);
    const double smin = s(s.size() - 1);
    return (smin / smax) > tol;
}

bool is_diagonal_c(const CMatrix& m, double tol) {
    if (!cmat_rectangular(m)) return false;
    for (size_t i = 0; i < m.size(); ++i)
        for (size_t j = 0; j < m[i].size(); ++j)
            if (i != j && std::abs(m[i][j]) > tol) return false;
    return true;
}

std::vector<Matrix> all_matrices_in(const json& ans) {
    std::vector<Matrix> out;
    // Named matrices first (map order deterministic).
    NamedMap nm = collect_named(ans);
    for (const auto& kv : nm) {
        for (const auto& v : kv.second) {
            if (v.is_array() && !v.empty() && v[0].is_array()) {
                Matrix m;
                bool ok = true;
                for (const auto& row : v) {
                    if (!row.is_array()) { ok = false; break; }
                    std::vector<double> r;
                    for (const auto& x : row) {
                        if (x.is_number()) r.push_back(x.get<double>());
                        else { ok = false; break; }
                    }
                    if (!ok) break;
                    m.push_back(r);
                }
                if (ok && !m.empty()) out.push_back(m);
            }
        }
    }
    if (!out.empty()) return out;
    for (const auto& s : candidate_strings(ans)) {
        size_t pos = 0;
        while ((pos = s.find("[[", pos)) != std::string::npos) {
            Matrix m;
            if (parse_matrix_text(s.substr(pos), m)) out.push_back(m);
            pos += 2;
        }
    }
    return out;
}

std::optional<Matrix> named_matrix(const NamedMap& nm, const std::string& key) {
    auto cm = named_complex_matrix(nm, key);
    if (!cm) return std::nullopt;
    Matrix out;
    for (const auto& row : *cm) {
        std::vector<double> r;
        r.reserve(row.size());
        for (const auto& z : row) {
            if (std::fabs(z.imag()) > 1e-9) return std::nullopt;
            r.push_back(z.real());
        }
        out.push_back(std::move(r));
    }
    return out;
}

bool matrix_equal(const Matrix& a, const Matrix& b, double abs_tol, double rel_tol) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].size() != b[i].size()) return false;
        for (size_t j = 0; j < a[i].size(); ++j)
            if (!close_num(a[i][j], b[i][j], abs_tol, rel_tol)) return false;
    }
    return true;
}

Matrix mat_mul(const Matrix& a, const Matrix& b) {
    if (a.empty() || b.empty() || a[0].size() != b.size()) return {};
    Eigen::MatrixXd ea, eb;
    if (!matrix_to_eigen(a, ea) || !matrix_to_eigen(b, eb)) return {};
    if (ea.cols() != eb.rows()) return {};
    Eigen::MatrixXd ec = ea * eb;
    Matrix c(static_cast<size_t>(ec.rows()),
             std::vector<double>(static_cast<size_t>(ec.cols()), 0.0));
    for (Eigen::Index i = 0; i < ec.rows(); ++i)
        for (Eigen::Index j = 0; j < ec.cols(); ++j)
            c[static_cast<size_t>(i)][static_cast<size_t>(j)] = ec(i, j);
    return c;
}

Matrix mat_transpose(const Matrix& a) {
    if (a.empty()) return {};
    Matrix t(a[0].size(), std::vector<double>(a.size(), 0.0));
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < a[0].size(); ++j) t[j][i] = a[i][j];
    return t;
}

Matrix mat_identity(size_t n) {
    Matrix I(n, std::vector<double>(n, 0.0));
    for (size_t i = 0; i < n; ++i) I[i][i] = 1.0;
    return I;
}

bool mat_close_identity(const Matrix& a, double tol) {
    if (a.empty() || a.size() != a[0].size()) return false;
    size_t n = a.size();
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            if (!close_num(i == j ? 1.0 : 0.0, a[i][j], tol, 0.0)) return false;
    return true;
}

bool mat_diagonal(const Matrix& a, double tol) {
    if (a.empty()) return false;
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < a[i].size(); ++j)
            if (i != j && !close_num(0.0, a[i][j], tol, 0.0)) return false;
    return true;
}

Matrix parse_expected_matrix(const json& j) {
    Matrix m;
    if (!j.is_array()) return m;
    for (const auto& row : j) {
        if (row.is_array()) {
            std::vector<double> r;
            for (const auto& x : row) {
                if (x.is_number()) r.push_back(x.get<double>());
                else if (x.is_string()) {
                    double v = 0;
                    if (eval_expr_strict(x.get<std::string>(), nullptr, v)) r.push_back(v);
                }
            }
            m.push_back(r);
        } else if (row.is_number()) {
            m.push_back({row.get<double>()});
        }
    }
    return m;
}

} // namespace detail
} // namespace answer_compare
