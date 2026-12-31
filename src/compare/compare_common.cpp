// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_common.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

std::string trim(std::string s) {
    size_t a = 0;
    while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    size_t b = s.size();
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

std::string lower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    return s;
}

std::string squeeze_ws(const std::string& s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) if (!std::isspace(static_cast<unsigned char>(c))) out.push_back(c);
    return out;
}

// True only when the imaginary unit appears as its own identifier token.
// This prevents words such as "matrix", "residual", "inverse" or "identity"
// from being misclassified as complex expressions.
bool has_imaginary_token(const std::string& s) {
    for (size_t i = 0; i < s.size();) {
        const unsigned char c = static_cast<unsigned char>(s[i]);
        if (std::isalpha(c) || c == '_') {
            size_t j = i + 1;
            while (j < s.size() &&
                   (std::isalnum(static_cast<unsigned char>(s[j])) || s[j] == '_'))
                ++j;
            const std::string tok = s.substr(i, j - i);
            if (tok == "i" || tok == "I") return true;
            i = j;
        } else {
            ++i;
        }
    }
    return false;
}

std::string fmt_num(double v) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v > 0 ? "inf" : "-inf";
    std::ostringstream os;
    os.precision(12);
    os << v;
    return os.str();
}

bool close_num(double e, double a, double abs_tol, double rel_tol) {
    if (std::isnan(e) || std::isnan(a)) return std::isnan(e) && std::isnan(a);
    if (std::isinf(e) || std::isinf(a))
        return std::isinf(e) && std::isinf(a) && ((e > 0) == (a > 0));
    double diff = std::fabs(e - a);
    double scale = std::max({1.0, std::fabs(e), std::fabs(a)});
    double tol = std::max(abs_tol, rel_tol * scale);
    return diff <= tol;
}

bool close_complex(cd e, cd a, double abs_tol, double rel_tol) {
    return close_num(e.real(), a.real(), abs_tol, rel_tol) &&
           close_num(e.imag(), a.imag(), abs_tol, rel_tol);
}

} // namespace detail
} // namespace answer_compare
