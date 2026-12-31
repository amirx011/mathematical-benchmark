// SPDX-License-Identifier: GPL-3.0-or-later
// Internal shared declarations for comparator implementation modules.
#pragma once

#include "answer_compare.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <Eigen/Dense>
#include <nlohmann/json.hpp>

namespace answer_compare {
namespace detail {

using json = nlohmann::json;
using cd = std::complex<double>;
using CMatrix = std::vector<std::vector<cd>>;
using Matrix = std::vector<std::vector<double>>;
using NamedMap = std::map<std::string, std::vector<json>>;

struct Interval { double lo, hi; bool lo_open, hi_open; };

std::string trim(std::string s);
std::string lower(std::string s);
std::string squeeze_ws(const std::string& s);
bool has_imaginary_token(const std::string& s);
std::string fmt_num(double v);
bool close_num(double e, double a, double abs_tol, double rel_tol);
bool close_complex(cd e, cd a, double abs_tol, double rel_tol);
std::string preprocess_expr(std::string s);
bool eval_expr_strict(const std::string& raw, const std::map<char, double>* vars, double& out);
bool eval_symbolic(const std::string& raw, const std::map<char, double>& vars, double& out);
bool starts_number(const std::string& s, size_t i, size_t& begin, size_t& end);
std::vector<std::string> split_top(const std::string& s, const std::string& dels);
size_t find_top_eq(const std::string& s);
size_t find_top_approx_sep(const std::string& s);
bool eval_real_cell(const std::string& cell, double& out);
bool parse_matrix_text(const std::string& raw, std::vector<std::vector<double>>& m);
bool parse_vector_text(const std::string& raw, std::vector<double>& out);
json parse_value(const std::string& raw);
json answer_object(const std::string& answer_json);
std::vector<std::string> candidate_strings(const json& ans);
void add_named(NamedMap& nm, const std::string& key, const json& val);
void parse_assignments(const std::string& text, NamedMap& nm, int depth);
void parse_rhs_inner_assignments(const std::string& rhs, NamedMap& nm, int depth);
NamedMap collect_named(const json& ans);
const json* find_named(const NamedMap& nm, const std::string& key);
const std::vector<json>* find_named_all(const NamedMap& nm, const std::string& key);
void flatten_numbers_into(const json& j, std::vector<double>& out);
std::vector<double> answer_numbers(const json& ans);
std::vector<std::string> expression_candidates(const json& ans);
bool eval_complex_expr(const std::string& raw, cd& out);
std::optional<cd> parse_complex_token(const std::string& raw);
std::vector<cd> split_complex_string(const std::string& raw);
std::vector<cd> expected_complex_list(const json& exp);
std::vector<cd> expected_root_list(const json& exp);
std::vector<cd> complex_values_from_json(const json& j);
std::vector<cd> answer_complex_list(const json& ans);
bool is_num_pair(const json& x);
bool cell_is_complex_marker(const json& x);
bool expected_is_complex_matrix(const json& exp);
bool expected_is_complex_scalar(const json& exp);
bool expected_is_complex_vector(const json& exp);
std::optional<cd> expected_cell_complex(const json& cell);
CMatrix expected_cmatrix(const json& exp);
std::vector<cd> expected_cvector(const json& exp);
bool eval_complex_cell(const std::string& raw, cd& out);
bool parse_complex_matrix_text(const std::string& raw, CMatrix& m);
CMatrix extract_got_cmatrix(const json& ans);
bool extract_got_cvector(const json& ans, std::vector<cd>& out);
bool cmatrix_equal(const CMatrix& a, const CMatrix& b, double abs_tol, double rel_tol);
bool cvector_equal(const std::vector<cd>& a, const std::vector<cd>& b, double abs_tol, double rel_tol);
bool parse_matrix_text(const std::string& raw, Matrix& m);
bool cmat_rectangular(const CMatrix& m);
bool cmat_all_finite(const CMatrix& m);
std::optional<CMatrix> parse_cmatrix_json(const json& j);
std::optional<CMatrix> named_complex_matrix(const NamedMap& nm, const std::string& key);
std::optional<CMatrix> get_named_cmatrix(const NamedMap& nm, std::initializer_list<const char*> keys);
CMatrix cmat_identity(size_t n);
bool cmat_to_eigen(const CMatrix& a, Eigen::MatrixXcd& out);
CMatrix eigen_to_cmat(const Eigen::MatrixXcd& m);
bool matrix_to_eigen(const std::vector<std::vector<double>>& a, Eigen::MatrixXd& out);
CMatrix cmat_mul(const CMatrix& a, const CMatrix& b);
CMatrix cmat_sub(const CMatrix& a, const CMatrix& b);
double cmat_norm(const CMatrix& m);
bool cproduct_multiply(const std::vector<const CMatrix*>& factors, CMatrix& out);
bool cproduct_close(const std::vector<const CMatrix*>& lhs, const std::vector<const CMatrix*>& rhs, double tol, double scale);
CMatrix cmat_adjoint(const CMatrix& a);
bool is_lower_triangular_c(const CMatrix& m, double tol);
bool is_upper_triangular_c(const CMatrix& m, double tol);
bool is_orthonormal_columns_c(const CMatrix& q, double tol);
bool is_unitary_c(const CMatrix& q, double tol);
std::vector<double> real_symmetric_eigenvalues(std::vector<std::vector<double>> a);
std::vector<double> hermitian_eigenvalues(const CMatrix& h);
bool is_hermitian_psd_c(const CMatrix& p, double tol);
bool is_invertible_c(const CMatrix& p, double tol);
bool is_diagonal_c(const CMatrix& m, double tol);
std::vector<Matrix> all_matrices_in(const json& ans);
std::optional<Matrix> named_matrix(const NamedMap& nm, const std::string& key);
bool matrix_equal(const Matrix& a, const Matrix& b, double abs_tol, double rel_tol);
Matrix mat_mul(const Matrix& a, const Matrix& b);
Matrix mat_transpose(const Matrix& a);
Matrix mat_identity(size_t n);
bool mat_close_identity(const Matrix& a, double tol);
bool mat_diagonal(const Matrix& a, double tol);
Matrix parse_expected_matrix(const json& j);
bool cell_coords(double value, double cell, long long& out);
bool match_multiset(const std::vector<double>& e, const std::vector<double>& a, double abs_tol, double rel_tol, std::string& detail);
bool match_multiset_c(const std::vector<cd>& e, const std::vector<cd>& a, double abs_tol, double rel_tol, std::string& detail);
bool compare_exact_scalar(const json& exp, const json& got, double abs_tol, double rel_tol, std::string& detail);
bool compare_value_types(const json& exp, const json& got, double abs_tol, double rel_tol, std::string& detail);
bool is_unordered_marker(const json& exp, std::string& kind);
bool compare_unordered_marker(const json& exp, const json& got, double abs_tol, double rel_tol, std::string& detail);
bool lookup_expected_named(const NamedMap& nm, const std::string& key, const json& exp_val, double abs_tol, double rel_tol, std::string& detail);
bool compare_exact(const json& exp, const json& ans, double abs_tol, double rel_tol, std::string& detail);
std::vector<std::string> expected_expression_list(const json& exp);
std::vector<char> free_variables(const std::string& expr);
bool symbolic_match_one(const std::string& expected, const std::string& got, bool up_to_constant, double abs_tol, double rel_tol);
void sort_dedupe_intervals(std::vector<Interval>& v, double abs_tol, double rel_tol);
std::vector<Interval> parse_intervals(const std::string& raw);
std::vector<Interval> expected_intervals(const json& exp);
bool compare_invariant(const json& exp, const json& ans, double abs_tol, double rel_tol, std::string& detail);
bool compare_named_fields(const json& exp, const json& ans, double abs_tol, double rel_tol, std::string& detail);
bool compare_hypothesis_or_distribution(const json& exp, const json& ans, double abs_tol, double rel_tol, std::string& detail);
bool compare_vector_calculus(const json& exp, const json& ans, double abs_tol, double rel_tol, std::string& detail);
bool compare_eigen_spectrum(const json& exp, const json& ans, double abs_tol, double rel_tol, std::string& detail);
bool compare_special_function(const json& exp, const json& ans, double abs_tol, double rel_tol, std::string& detail);
bool compare_contour_series(const json& exp, const json& ans, double abs_tol, double rel_tol, std::string& detail);
bool compare_nested_numeric(const json& exp, const json& got, double abs_tol, double rel_tol, std::string& detail);
bool parse_tensor_candidate(const json& raw, json& out);
bool compare_tensor_tol(const json& exp, const json& ans, double abs_tol, double rel_tol, std::string& detail);

} // namespace detail
} // namespace answer_compare
