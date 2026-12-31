// SPDX-License-Identifier: GPL-3.0-or-later
// Modular polynomials, Pell equations, and shortest-path helpers (split from deps).
#pragma once

#include "discrete_graph.hpp"

namespace dsc {
// ---------------------------------------------------------------------------
// Polynomial arithmetic over F_p
// ---------------------------------------------------------------------------
using ModPoly = std::vector<long long>;

inline void poly_trim(ModPoly& a, long long p) {
    for (auto& x : a) {
        x %= p;
        if (x < 0) x += p;
    }
    while (a.size() > 1 && a.back() == 0) a.pop_back();
    if (a.empty()) a.push_back(0);
}

inline int poly_deg(const ModPoly& a) {
    for (int i = static_cast<int>(a.size()) - 1; i >= 0; --i)
        if (a[static_cast<size_t>(i)] != 0) return i;
    return -1;
}

inline bool poly_is_zero(const ModPoly& a) {
    return poly_deg(a) < 0;
}

inline ModPoly poly_sub(ModPoly a, const ModPoly& b, long long p) {
    if (a.size() < b.size()) a.resize(b.size(), 0);
    for (size_t i = 0; i < b.size(); ++i) {
        a[i] = (a[i] - b[i]) % p;
        if (a[i] < 0) a[i] += p;
    }
    poly_trim(a, p);
    return a;
}

inline ModPoly poly_mul(const ModPoly& a, const ModPoly& b, long long p) {
    ModPoly out(a.size() + b.size() + 1, 0);
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j)
            out[i + j] = (out[i + j] +
                          static_cast<long long>((static_cast<__int128>(a[i]) * b[j]) % p)) % p;
    poly_trim(out, p);
    return out;
}

inline bool poly_divmod(const ModPoly& a, const ModPoly& b, long long p,
                        ModPoly& q, ModPoly& r) {
    ModPoly bb = b;
    poly_trim(bb, p);
    const int db = poly_deg(bb);
    if (db < 0) return false;
    r = a;
    poly_trim(r, p);
    q.assign(1, 0);
    int dr = poly_deg(r);
    if (dr < db) return true;
    q.assign(static_cast<size_t>(dr - db + 1), 0);
    const long long invLead = mod_inverse_ll(bb[static_cast<size_t>(db)], p);
    while (dr >= db) {
        const int shift = dr - db;
        const long long coeff =
            static_cast<long long>((static_cast<__int128>(r[static_cast<size_t>(dr)]) * invLead) % p);
        q[static_cast<size_t>(shift)] = coeff;
        for (int i = 0; i <= db; ++i) {
            const long long idx = static_cast<long long>(i) + shift;
            const long long sub =
                static_cast<long long>((static_cast<__int128>(coeff) * bb[static_cast<size_t>(i)]) % p);
            long long& cell = r[static_cast<size_t>(idx)];
            cell = (cell - sub) % p;
            if (cell < 0) cell += p;
        }
        poly_trim(r, p);
        dr = poly_deg(r);
    }
    poly_trim(q, p);
    return true;
}

inline ModPoly poly_mod(const ModPoly& a, const ModPoly& b, long long p) {
    ModPoly q, r;
    if (!poly_divmod(a, b, p, q, r)) return a;
    return r;
}

inline ModPoly poly_gcd(ModPoly a, ModPoly b, long long p) {
    poly_trim(a, p);
    poly_trim(b, p);
    while (poly_deg(b) >= 0) {
        const ModPoly r = poly_mod(a, b, p);
        a = b;
        b = r;
    }
    return a;
}

inline ModPoly poly_powmod(ModPoly base, long long exp, const ModPoly& modPoly, long long p) {
    ModPoly result{1 % p};
    poly_trim(base, p);
    base = poly_mod(base, modPoly, p);
    while (exp > 0) {
        if (exp & 1) result = poly_mod(poly_mul(result, base, p), modPoly, p);
        exp >>= 1;
        if (exp) base = poly_mod(poly_mul(base, base, p), modPoly, p);
    }
    return result;
}

inline bool poly_irreducible(const ModPoly& fIn, long long p) {
    ModPoly f = fIn;
    poly_trim(f, p);
    const int n = poly_deg(f);
    if (n <= 0) return false;
    if (n == 1) return true;
    const ModPoly x{0, 1 % p};
    ModPoly xp = x;
    for (int d = 1; d <= n / 2; ++d) {
        xp = poly_powmod(xp, p, f, p);
        const ModPoly diff = poly_sub(xp, x, p);
        const ModPoly g = poly_gcd(f, diff, p);
        if (poly_deg(g) >= 1) return false;
    }
    return true;
}

inline long long poly_eval(const ModPoly& f, long long x, long long p) {
    long long result = 0;
    for (int i = static_cast<int>(f.size()) - 1; i >= 0; --i) {
        result = static_cast<long long>(
            (static_cast<__int128>(result) * x + f[static_cast<size_t>(i)]) % p);
    }
    return result;
}

struct ModPolyParser {
    const std::string& s;
    long long p;
    size_t pos = 0;
    bool ok = true;
    ModPolyParser(const std::string& text, long long mod) : s(text), p(mod) {}
    void skip() {
        while (pos < s.size() &&
               std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
    }
    ModPoly parseExpr() {
        ModPoly left = parseTerm();
        for (;;) {
            skip();
            if (pos < s.size() && (s[pos] == '+' || s[pos] == '-')) {
                const char op = s[pos++];
                ModPoly right = parseTerm();
                if (op == '-') {
                    for (auto& x : right) {
                        x %= p;
                        if (x < 0) x += p;
                        x = (p - x) % p;
                    }
                }
                if (left.size() < right.size()) left.resize(right.size(), 0);
                for (size_t i = 0; i < right.size(); ++i) {
                    left[i] = (left[i] + right[i]) % p;
                    if (left[i] < 0) left[i] += p;
                }
                poly_trim(left, p);
            } else {
                break;
            }
        }
        return left;
    }
    ModPoly parseTerm() {
        ModPoly value = parseFactor();
        for (;;) {
            skip();
            if (pos >= s.size()) break;
            if (s[pos] == '*') {
                ++pos;
                const ModPoly rhs = parseFactor();
                value = poly_mul(value, rhs, p);
            } else if (s[pos] == '(' || s[pos] == 'x' ||
                       std::isdigit(static_cast<unsigned char>(s[pos]))) {
                const ModPoly rhs = parseFactor();
                value = poly_mul(value, rhs, p);
            } else {
                break;
            }
        }
        return value;
    }
    ModPoly parseFactor() {
        skip();
        if (pos >= s.size()) { ok = false; return ModPoly{0}; }
        if (s[pos] == '+') { ++pos; return parseFactor(); }
        if (s[pos] == '-') {
            ++pos;
            ModPoly v = parseFactor();
            for (auto& x : v) {
                x %= p;
                if (x < 0) x += p;
                x = (p - x) % p;
            }
            return v;
        }
        ModPoly v;
        if (s[pos] == '(') {
            ++pos;
            v = parseExpr();
            skip();
            if (pos >= s.size() || s[pos] != ')') { ok = false; return ModPoly{0}; }
            ++pos;
        } else if (s[pos] == 'x') {
            ++pos;
            v = ModPoly{0, 1 % p};
        } else if (std::isdigit(static_cast<unsigned char>(s[pos]))) {
            long long coeff = 0;
            while (pos < s.size() &&
                   std::isdigit(static_cast<unsigned char>(s[pos]))) {
                coeff = (coeff * 10 + (s[pos++] - '0')) % p;
            }
            v = ModPoly{coeff};
        } else {
            ok = false;
            return ModPoly{0};
        }
        skip();
        while (pos < s.size() && s[pos] == '^') {
            ++pos;
            skip();
            long long e = 0;
            bool any = false;
            while (pos < s.size() &&
                   std::isdigit(static_cast<unsigned char>(s[pos]))) {
                e = e * 10 + (s[pos++] - '0');
                any = true;
            }
            if (!any || e < 0 || e > 64) { ok = false; return ModPoly{0}; }
            ModPoly r{1 % p};
            for (long long k = 0; k < e; ++k) r = poly_mul(r, v, p);
            v = r;
            skip();
        }
        return v;
    }
};

inline bool parse_mod_poly(const std::string& text, long long p, ModPoly& out) {
    ModPolyParser parser(text, p);
    out = parser.parseExpr();
    parser.skip();
    if (!parser.ok || parser.pos != text.size()) return false;
    poly_trim(out, p);
    return true;
}

inline std::string format_mod_poly(const ModPoly& fIn, long long p) {
    ModPoly f = fIn;
    poly_trim(f, p);
    const int d = poly_deg(f);
    if (d < 0) return "0";
    if (d == 0) return std::to_string(f[0]);
    std::ostringstream os;
    bool first = true;
    for (int i = d; i >= 0; --i) {
        const long long c = f[static_cast<size_t>(i)];
        if (c == 0) continue;
        if (!first) os << "+";
        first = false;
        if (i == 0) {
            os << c;
        } else {
            if (c != 1) os << c << "*";
            os << "x";
            if (i != 1) os << "^" << i;
        }
    }
    return first ? "0" : os.str();
}

struct PolyFactorInfo {
    ModPoly original;
    std::string factorization;
    std::vector<std::pair<ModPoly, int>> factors;
};

inline PolyFactorInfo factor_poly_mod(const std::string& polyText, long long p) {
    ModPoly orig;
    if (!parse_mod_poly(polyText, p, orig))
        throw ValidationError("cannot parse polynomial for F_p factorization: " + polyText);
    const int deg = poly_deg(orig);
    if (deg < 1) throw ValidationError("factorization requires positive-degree polynomial");
    if (orig[static_cast<size_t>(deg)] != 1)
        throw ValidationError("canonical polynomial factorization expects a monic polynomial");

    ModPoly work = orig;
    std::vector<ModPoly> raw;
    // Remove all linear factors by checking every field element.
    for (long long r = 0; r < p && poly_deg(work) >= 1; ++r) {
        ModPoly lin{(p - (r % p)) % p, 1};
        while (poly_deg(work) >= 1 && poly_eval(work, r, p) == 0) {
            ModPoly q, rem;
            if (!poly_divmod(work, lin, p, q, rem) || !poly_is_zero(rem))
                throw ValidationError("internal linear division failed");
            raw.push_back(lin);
            work = q;
        }
    }
    // Any remaining factor of degree <= 5 without linear factors must have a
    // quadratic factor; try every monic quadratic over F_p.
    if (poly_deg(work) >= 2) {
        for (long long a = 0; a < p; ++a) {
            for (long long b = 0; b < p; ++b) {
                ModPoly quad{b, a, 1};
                while (poly_deg(work) >= 2) {
                    ModPoly q, rem;
                    if (!poly_divmod(work, quad, p, q, rem))
                        throw ValidationError("internal quadratic division failed");
                    if (!poly_is_zero(rem)) break;
                    raw.push_back(quad);
                    work = q;
                }
            }
        }
    }
    if (poly_deg(work) >= 1) {
        if (!poly_irreducible(work, p))
            throw ValidationError("remaining factor is reducible");
        raw.push_back(work);
        work.assign(1, 1 % p);
    }
    if (poly_deg(work) != 0 || work[0] != 1 % p)
        throw ValidationError("factorization did not reduce polynomial to a unit");
    if (raw.empty()) throw ValidationError("no factors found");

    auto factor_less = [](const ModPoly& a, const ModPoly& b) {
        const int da = poly_deg(a), db = poly_deg(b);
        if (da != db) return da < db;
        return a < b;
    };
    std::sort(raw.begin(), raw.end(), factor_less);

    PolyFactorInfo info;
    info.original = orig;
    for (const auto& f : raw) {
        if (!info.factors.empty() && info.factors.back().first == f)
            ++info.factors.back().second;
        else
            info.factors.push_back({f, 1});
    }
    std::ostringstream os;
    for (const auto& fe : info.factors) {
        os << "(" << format_mod_poly(fe.first, p) << ")";
        if (fe.second > 1) os << "^" << fe.second;
    }
    info.factorization = os.str();
    return info;
}

// ---------------------------------------------------------------------------
// Pell equations and finite sets
// ---------------------------------------------------------------------------
inline bool pell_solutions_ll(long long D, int count,
                              std::vector<std::pair<long long, long long>>& out) {
    out.clear();
    if (D < 2 || count < 1 || count > 8) return false;
    long long a0 = 0;
    while ((a0 + 1) * (a0 + 1) <= D) ++a0;
    if (a0 * a0 == D) return false;
    __int128 m = 0, d = 1, a = a0;
    __int128 pprev = 0, pcur = 1, qprev = 1, qcur = 0;
    long long x1 = 0, y1 = 0;
    bool found = false;
    for (int it = 0; it < 10000; ++it) {
        const __int128 pn = a * pcur + pprev;
        const __int128 qn = a * qcur + qprev;
        if (pn > std::numeric_limits<long long>::max() ||
            qn > std::numeric_limits<long long>::max()) return false;
        if (pn * pn - static_cast<__int128>(D) * qn * qn == 1) {
            x1 = static_cast<long long>(pn);
            y1 = static_cast<long long>(qn);
            found = true;
            break;
        }
        m = d * a - m;
        d = (D - m * m) / d;
        a = (a0 + m) / d;
        pprev = pcur;
        pcur = pn;
        qprev = qcur;
        qcur = qn;
    }
    if (!found || y1 <= 0) return false;
    long long xk = x1, yk = y1;
    out.push_back({xk, yk});
    for (int k = 2; k <= count; ++k) {
        const __int128 nx = static_cast<__int128>(xk) * x1 +
                            static_cast<__int128>(D) * yk * y1;
        const __int128 ny = static_cast<__int128>(xk) * y1 +
                            static_cast<__int128>(yk) * x1;
        if (nx > std::numeric_limits<long long>::max() ||
            ny > std::numeric_limits<long long>::max()) return false;
        xk = static_cast<long long>(nx);
        yk = static_cast<long long>(ny);
        out.push_back({xk, yk});
    }
    return true;
}

inline std::vector<long long> sorted_unique_ll(const std::vector<long long>& v) {
    std::vector<long long> out = v;
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

inline json set_operations_expected(const std::string& op,
                                    const std::vector<long long>& A,
                                    const std::vector<long long>& B) {
    const std::vector<long long> a = sorted_unique_ll(A);
    const std::vector<long long> b = sorted_unique_ll(B);
    if (op == "power_set") {
        if (a.size() >= 62) throw ValidationError("power set size overflow");
        return json{{"power_set_size", static_cast<long long>(1ULL << a.size())}};
    }
    std::vector<long long> r;
    if (op == "union") {
        std::set_union(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
    } else if (op == "intersection") {
        std::set_intersection(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
    } else if (op == "difference") {
        std::set_difference(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
    } else if (op == "symmetric_difference") {
        std::set_symmetric_difference(a.begin(), a.end(), b.begin(), b.end(),
                                      std::back_inserter(r));
    } else {
        throw ValidationError("unknown set operation: " + op);
    }
    return json{{"result", vec_json(r)}};
}

// ---------------------------------------------------------------------------
// Canonical graph result helpers
// ---------------------------------------------------------------------------
inline json weighted_edges_json(const std::vector<GEdge>& edges) {
    json out = json::array();
    for (const auto& e : edges) out.push_back(json::array({e.u, e.v, e.w}));
    return out;
}

inline json unweighted_edges_json(const std::vector<std::pair<int, int>>& edges) {
    json out = json::array();
    for (const auto& e : edges) out.push_back(json::array({e.first, e.second}));
    return out;
}

struct ShortestPathResult {
    bool reachable = false;
    long long distance = 0;
    std::vector<int> path;
};

inline ShortestPathResult shortest_path_directed(int n, const std::vector<GEdge>& edges,
                                                 int source, int sink) {
    if (n < 0 || source < 0 || source >= n || sink < 0 || sink >= n)
        throw ValidationError("shortest path endpoint out of range");
    const auto dist = floyd_matrix(n, edges, true);
    ShortestPathResult out;
    if (dist[static_cast<size_t>(source)][static_cast<size_t>(sink)] >= kGraphInf / 2) {
        out.reachable = false;
        return out;
    }
    out.reachable = true;
    out.distance = dist[static_cast<size_t>(source)][static_cast<size_t>(sink)];
    out.path.push_back(source);
    int cur = source;
    size_t guard = 0;
    while (cur != sink && guard++ <= static_cast<size_t>(n) + 1) {
        long long need = dist[static_cast<size_t>(cur)][static_cast<size_t>(sink)];
        int next = -1;
        long long next_w = 0;
        for (int v = 0; v < n; ++v) {
            if (v == cur) continue;
            long long direct = kGraphInf;
            for (const auto& e : edges) {
                if (e.u == cur && e.v == v) direct = std::min(direct, e.w);
            }
            if (direct >= kGraphInf / 2) continue;
            const long long rest = dist[static_cast<size_t>(v)][static_cast<size_t>(sink)];
            if (rest >= kGraphInf / 2) continue;
            if (direct + rest == need) {
                next = v;
                next_w = direct;
                break;
            }
        }
        if (next < 0) throw ValidationError("shortest path reconstruction failed");
        (void)next_w;
        out.path.push_back(next);
        cur = next;
    }
    return out;
}

inline json distance_matrix_json(const std::vector<std::vector<long long>>& d) {
    json rows = json::array();
    for (const auto& row : d) {
        json jr = json::array();
        for (long long v : row) {
            if (v >= kGraphInf / 2) jr.push_back("INF");
            else jr.push_back(v);
        }
        rows.push_back(jr);
    }
    return rows;
}

inline std::vector<long long> parse_csv_ll(const json& v, const std::string& what) {
    if (v.is_array()) return json_ll_vec(v);
    if (!v.is_string()) throw ValidationError(what + " must be an array or comma-separated string");
    std::vector<long long> out;
    const std::string s = v.get<std::string>();
    size_t start = 0;
    while (start <= s.size()) {
        const size_t comma = s.find(',', start);
        const std::string piece =
            comma == std::string::npos ? s.substr(start) : s.substr(start, comma - start);
        if (!piece.empty()) {
            try {
                size_t pos = 0;
                const long long val = std::stoll(piece, &pos, 10);
                if (pos != piece.size()) throw std::invalid_argument("trailing");
                out.push_back(val);
            } catch (...) {
                throw ValidationError(what + " contains malformed integer: " + piece);
            }
        }
        if (comma == std::string::npos) break;
        start = comma + 1;
    }
    return out;
}

inline long long mpz_to_ll_checked(const mpz_class& z, const std::string& what) {
    return mpz_to_ll(z, what);
}

} // namespace dsc
