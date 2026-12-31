// SPDX-License-Identifier: GPL-3.0-or-later
// Comparator module: compare_multiset.cpp
#include "compare_internal.hpp"

namespace answer_compare {
namespace detail {

// ---------------------------------------------------------------------------
// Comparison primitives
// ---------------------------------------------------------------------------

struct CellKey {
    long long x;
    long long y;
    bool operator==(const CellKey& other) const { return x == other.x && y == other.y; }
};

struct CellKeyHash {
    size_t operator()(const CellKey& k) const {
        uint64_t a = static_cast<uint64_t>(k.x);
        uint64_t b = static_cast<uint64_t>(k.y);
        a ^= a >> 33; a *= 0xff51afd7ed558ccdULL; a ^= a >> 33;
        b ^= b >> 33; b *= 0xc4ceb9fe1a85ec53ULL; b ^= b >> 33;
        return static_cast<size_t>(a ^ (b + 0x9e3779b97f4a7c15ULL + (a << 6) + (a >> 2)));
    }
};

bool cell_coords(double value, double cell, long long& out) {
    if (!(cell > 0.0) || !std::isfinite(cell)) return false;
    const double q = std::floor(value / cell);
    if (!std::isfinite(q) || q < -4e15 || q > 4e15) return false;
    out = static_cast<long long>(q);
    return true;
}

// O(n log n) sorted fast path for 1-D multisets; falls back to a spatial
// bucket index (O(n) average) and finally an exact linear scan.
bool match_multiset(const std::vector<double>& e, const std::vector<double>& a,
                    double abs_tol, double rel_tol, std::string& detail) {
    if (e.size() != a.size()) {
        detail = "cardinality mismatch: expected " + std::to_string(e.size()) +
                 " values, got " + std::to_string(a.size());
        return false;
    }
    const size_t n = e.size();
    if (n == 0) return true;
    {
        std::vector<double> es = e;
        std::vector<double> as = a;
        std::sort(es.begin(), es.end());
        std::sort(as.begin(), as.end());
        bool ok = true;
        for (size_t i = 0; i < n; ++i) {
            if (!close_num(es[i], as[i], abs_tol, rel_tol)) { ok = false; break; }
        }
        if (ok) return true;
    }
    double max_abs = 1.0;
    for (double v : e) max_abs = std::max(max_abs, std::fabs(v));
    for (double v : a) max_abs = std::max(max_abs, std::fabs(v));
    const double cell = std::max(abs_tol, rel_tol * max_abs);
    bool use_buckets = cell > 0.0 && std::isfinite(cell);
    std::unordered_map<CellKey, std::vector<size_t>, CellKeyHash> buckets;
    if (use_buckets) {
        buckets.reserve(n * 2);
        for (size_t j = 0; j < n; ++j) {
            long long cx = 0;
            if (!cell_coords(a[j], cell, cx)) { use_buckets = false; break; }
            buckets[CellKey{cx, 0}].push_back(j);
        }
    }
    std::vector<char> used(n, 0);
    for (size_t i = 0; i < n; ++i) {
        bool found = false;
        if (use_buckets) {
            long long cx = 0;
            if (cell_coords(e[i], cell, cx)) {
                for (long long dx = -1; dx <= 1 && !found; ++dx) {
                    auto it = buckets.find(CellKey{cx + dx, 0});
                    if (it == buckets.end()) continue;
                    for (size_t j : it->second) {
                        if (!used[j] && close_num(e[i], a[j], abs_tol, rel_tol)) {
                            used[j] = 1;
                            found = true;
                            break;
                        }
                    }
                }
            }
        }
        if (!found) {
            for (size_t j = 0; j < n; ++j) {
                if (!used[j] && close_num(e[i], a[j], abs_tol, rel_tol)) {
                    used[j] = 1;
                    found = true;
                    break;
                }
            }
        }
        if (!found) {
            detail = "missing expected value " + fmt_num(e[i]) + " in core answer";
            return false;
        }
    }
    return true;
}

bool match_multiset_c(const std::vector<cd>& e, const std::vector<cd>& a,
                      double abs_tol, double rel_tol, std::string& detail) {
    if (e.size() != a.size()) {
        detail = "cardinality mismatch: expected " + std::to_string(e.size()) +
                 " values, got " + std::to_string(a.size());
        return false;
    }
    const size_t n = e.size();
    if (n == 0) return true;
    {
        std::vector<cd> es = e;
        std::vector<cd> as = a;
        auto cmp = [](const cd& x, const cd& y) {
            if (x.real() != y.real()) return x.real() < y.real();
            return x.imag() < y.imag();
        };
        std::sort(es.begin(), es.end(), cmp);
        std::sort(as.begin(), as.end(), cmp);
        bool ok = true;
        for (size_t i = 0; i < n; ++i) {
            if (!close_complex(es[i], as[i], abs_tol, rel_tol)) { ok = false; break; }
        }
        if (ok) return true;
    }
    double max_abs = 1.0;
    for (const auto& z : e) max_abs = std::max(max_abs, std::abs(z));
    for (const auto& z : a) max_abs = std::max(max_abs, std::abs(z));
    const double cell = std::max(abs_tol, rel_tol * max_abs);
    bool use_buckets = cell > 0.0 && std::isfinite(cell);
    std::unordered_map<CellKey, std::vector<size_t>, CellKeyHash> buckets;
    if (use_buckets) {
        buckets.reserve(n * 2);
        for (size_t j = 0; j < n; ++j) {
            long long cx = 0, cy = 0;
            if (!cell_coords(a[j].real(), cell, cx) ||
                !cell_coords(a[j].imag(), cell, cy)) {
                use_buckets = false;
                break;
            }
            buckets[CellKey{cx, cy}].push_back(j);
        }
    }
    std::vector<char> used(n, 0);
    for (size_t i = 0; i < n; ++i) {
        bool found = false;
        if (use_buckets) {
            long long cx = 0, cy = 0;
            if (cell_coords(e[i].real(), cell, cx) &&
                cell_coords(e[i].imag(), cell, cy)) {
                for (long long dx = -1; dx <= 1 && !found; ++dx) {
                    for (long long dy = -1; dy <= 1 && !found; ++dy) {
                        auto it = buckets.find(CellKey{cx + dx, cy + dy});
                        if (it == buckets.end()) continue;
                        for (size_t j : it->second) {
                            if (!used[j] && close_complex(e[i], a[j], abs_tol, rel_tol)) {
                                used[j] = 1;
                                found = true;
                                break;
                            }
                        }
                    }
                }
            }
        }
        if (!found) {
            for (size_t j = 0; j < n; ++j) {
                if (!used[j] && close_complex(e[i], a[j], abs_tol, rel_tol)) {
                    used[j] = 1;
                    found = true;
                    break;
                }
            }
        }
        if (!found) {
            detail = "missing expected complex value (" + fmt_num(e[i].real()) + "," +
                     fmt_num(e[i].imag()) + ") in core answer";
            return false;
        }
    }
    return true;
}

} // namespace detail
} // namespace answer_compare
