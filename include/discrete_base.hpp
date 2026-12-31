// SPDX-License-Identifier: GPL-3.0-or-later
// Independent dependency header and exact discrete-mathematics oracle helpers.
// Reference values are computed locally with GMP integer arithmetic, exact
// finite-field polynomial arithmetic, graph algorithms, and closed-form
// recurrences; no external math engine is used as an oracle.
#pragma once

#include "contract_util.hpp"
#include "framework.hpp"

#include <gmpxx.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace dsc {

using json = nlohmann::json;
using harness::Outcome;
using harness::ValidationError;

class SplitMix64 {
public:
    explicit SplitMix64(uint64_t seed = 0xD15C0DEULL) : state_(seed) {}
    uint64_t next() {
        uint64_t z = (state_ += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    uint64_t range(uint64_t n) {
        if (n == 0) return 0;
        const uint64_t limit = UINT64_MAX - (UINT64_MAX % n);
        for (;;) {
            const uint64_t v = next();
            if (v < limit) return v % n;
        }
    }
    int rangeInt(int lo, int hi) { // inclusive
        if (hi <= lo) return lo;
        return lo + static_cast<int>(range(static_cast<uint64_t>(hi - lo + 1)));
    }

private:
    uint64_t state_;
};

inline uint64_t discrete_block_seed(uint64_t tag, int index) {
    return harness::config().seed ^ 0xD15C0DEULL ^ tag ^
           (0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(index + 1));
}

inline long long mpz_to_ll(const mpz_class& z, const std::string& what = "integer") {
    const std::string s = z.get_str();
    try {
        size_t pos = 0;
        const long long v = std::stoll(s, &pos, 10);
        if (pos != s.size()) throw std::invalid_argument("trailing");
        return v;
    } catch (...) {
        throw ValidationError("oracle integer exceeds int64 range for " + what + ": " + s);
    }
}

inline json jbig(const mpz_class& z, const std::string& what = "integer") {
    return json(mpz_to_ll(z, what));
}

inline std::vector<long long> json_ll_vec(const json& a) {
    std::vector<long long> out;
    if (!a.is_array()) return out;
    for (const auto& v : a) out.push_back(v.get<long long>());
    return out;
}

inline json vec_json(const std::vector<long long>& v) {
    json a = json::array();
    for (long long x : v) a.push_back(x);
    return a;
}

inline mpz_class binom_mpz(unsigned long n, unsigned long k) {
    if (k > n) return mpz_class(0);
    k = std::min(k, n - k);
    mpz_class r = 1;
    for (unsigned long i = 1; i <= k; ++i) {
        r *= (n - k + i);
        r /= i;
    }
    return r;
}

inline mpz_class permutations_mpz(unsigned long n, unsigned long r) {
    if (r > n) return mpz_class(0);
    mpz_class v = 1;
    for (unsigned long i = 0; i < r; ++i) v *= (n - i);
    return v;
}

inline mpz_class derangements_mpz(unsigned long n) {
    if (n == 0) return mpz_class(1);
    if (n == 1) return mpz_class(0);
    mpz_class a = 1, b = 0;
    for (unsigned long i = 2; i <= n; ++i) {
        mpz_class c = mpz_class(i - 1) * (a + b);
        a = b;
        b = c;
    }
    return b;
}

inline mpz_class stirling2_mpz(unsigned long n, unsigned long k) {
    if (n == 0) return k == 0 ? mpz_class(1) : mpz_class(0);
    if (k == 0 || k > n) return mpz_class(0);
    std::vector<std::vector<mpz_class>> dp(n + 1, std::vector<mpz_class>(k + 1));
    dp[0][0] = 1;
    for (unsigned long i = 1; i <= n; ++i) {
        for (unsigned long j = 1; j <= std::min(i, k); ++j) {
            dp[i][j] = dp[i - 1][j - 1] + mpz_class(j) * dp[i - 1][j];
        }
    }
    return dp[n][k];
}

inline mpz_class stirling1_signed_mpz(unsigned long n, unsigned long k) {
    if (n == 0) return k == 0 ? mpz_class(1) : mpz_class(0);
    if (k == 0 || k > n) return mpz_class(0);
    std::vector<std::vector<mpz_class>> dp(n + 1, std::vector<mpz_class>(k + 1));
    dp[0][0] = 1;
    for (unsigned long i = 1; i <= n; ++i) {
        for (unsigned long j = 1; j <= std::min(i, k); ++j) {
            dp[i][j] = dp[i - 1][j - 1] - mpz_class(i - 1) * dp[i - 1][j];
        }
    }
    return dp[n][k];
}

inline mpz_class stirling1_unsigned_mpz(unsigned long n, unsigned long k) {
    if (n == 0) return k == 0 ? mpz_class(1) : mpz_class(0);
    if (k == 0 || k > n) return mpz_class(0);
    std::vector<std::vector<mpz_class>> dp(n + 1, std::vector<mpz_class>(k + 1));
    dp[0][0] = 1;
    for (unsigned long i = 1; i <= n; ++i) {
        for (unsigned long j = 1; j <= std::min(i, k); ++j) {
            dp[i][j] = dp[i - 1][j - 1] + mpz_class(i - 1) * dp[i - 1][j];
        }
    }
    return dp[n][k];
}

inline mpz_class bell_mpz(unsigned long n) {
    std::vector<std::vector<mpz_class>> tri(n + 1, std::vector<mpz_class>(n + 1));
    tri[0][0] = 1;
    for (unsigned long i = 1; i <= n; ++i) {
        tri[i][0] = tri[i - 1][i - 1];
        for (unsigned long j = 1; j <= i; ++j) {
            tri[i][j] = tri[i][j - 1] + tri[i - 1][j - 1];
        }
    }
    return tri[n][0];
}

inline mpz_class catalan_mpz(unsigned long n) {
    return binom_mpz(2 * n, n) / mpz_class(n + 1);
}

inline mpz_class partition_mpz(unsigned long n) {
    std::vector<mpz_class> p(n + 1);
    p[0] = 1;
    for (unsigned long part = 1; part <= n; ++part) {
        for (unsigned long total = part; total <= n; ++total) {
            p[total] += p[total - part];
        }
    }
    return p[n];
}

inline mpz_class mpz_from_ll(long long v) {
    return mpz_class(static_cast<long>(v));
}

inline mpz_class recurrence_mpz(const std::vector<long long>& coeffs,
                                const std::vector<long long>& initials,
                                long long index) {
    if (index < 0) throw ValidationError("recurrence index must be non-negative");
    if (coeffs.empty() || initials.empty())
        throw ValidationError("recurrence requires coeffs and initials");
    if (index < static_cast<long long>(initials.size()))
        return mpz_from_ll(initials[static_cast<size_t>(index)]);
    std::vector<mpz_class> seq;
    for (long long v : initials) seq.push_back(mpz_from_ll(v));
    for (long long n = static_cast<long long>(initials.size()); n <= index; ++n) {
        mpz_class v = 0;
        for (size_t j = 0; j < coeffs.size(); ++j)
            v += mpz_from_ll(coeffs[j]) *
                 seq[static_cast<size_t>(n - 1 - static_cast<long long>(j))];
        seq.push_back(v);
    }
    return seq.back();
}

inline long long gcd_abs(long long a, long long b) {
    return std::gcd(std::llabs(a), std::llabs(b));
}

inline long long extended_gcd(long long a, long long b, long long& x, long long& y) {
    if (b == 0) {
        x = a >= 0 ? 1 : -1;
        y = 0;
        return std::llabs(a);
    }
    long long x1 = 0, y1 = 0;
    const long long g = extended_gcd(b, a % b, x1, y1);
    x = y1;
    y = x1 - (a / b) * y1;
    return g;
}

inline long long mod_pow_ll(long long a, long long e, long long m) {
    if (m <= 1) return 0;
    if (e < 0) throw ValidationError("negative exponent in modular power");
    a %= m;
    if (a < 0) a += m;
    long long r = 1 % m;
    while (e > 0) {
        if (e & 1) r = static_cast<long long>((static_cast<__int128>(r) * a) % m);
        a = static_cast<long long>((static_cast<__int128>(a) * a) % m);
        e >>= 1;
    }
    return r;
}

inline long long mod_inverse_ll(long long a, long long m) {
    long long x = 0, y = 0;
    const long long g = extended_gcd(a, m, x, y);
    if (g != 1) throw ValidationError("modular inverse requires coprime arguments");
    x %= m;
    if (x < 0) x += m;
    return x;
}

inline void crt_solve_ll(const std::vector<long long>& mods,
                         const std::vector<long long>& rems,
                         long long& x, long long& M) {
    if (mods.empty() || mods.size() != rems.size())
        throw ValidationError("crt requires matched non-empty mods/rems");
    M = 1;
    for (long long m : mods) {
        if (m <= 1) throw ValidationError("crt moduli must be > 1");
        if (std::gcd(M, m) != 1) throw ValidationError("crt moduli must be pairwise coprime");
        M *= m;
        if (M > std::numeric_limits<long long>::max() / 2)
            throw ValidationError("crt modulus overflow");
    }
    __int128 sum = 0;
    for (size_t i = 0; i < mods.size(); ++i) {
        const long long Mi = M / mods[i];
        const long long inv = mod_inverse_ll(Mi % mods[i], mods[i]);
        long long r = rems[i] % mods[i];
        if (r < 0) r += mods[i];
        sum += static_cast<__int128>(r) * Mi * inv;
    }
    x = static_cast<long long>(sum % M);
    if (x < 0) x += M;
}

inline bool is_prime_ll(long long n) {
    if (n < 2) return false;
    if (n % 2 == 0) return n == 2;
    for (long long p = 3; p * p <= n; p += 2)
        if (n % p == 0) return false;
    return true;
}

inline std::vector<std::pair<long long, int>> factorize_ll(long long n) {
    if (n < 1) throw ValidationError("factorization requires positive n");
    std::vector<std::pair<long long, int>> out;
    long long m = n;
    for (long long p = 2; p * p <= m; ++p) {
        if (m % p != 0) continue;
        int e = 0;
        while (m % p == 0) { m /= p; ++e; }
        out.push_back({p, e});
    }
    if (m > 1) out.push_back({m, 1});
    return out;
}

inline std::string format_int_factorization(const std::vector<std::pair<long long, int>>& fac) {
    if (fac.empty()) return "1";
    std::ostringstream os;
    for (size_t i = 0; i < fac.size(); ++i) {
        if (i) os << " * ";
        os << fac[i].first;
        if (fac[i].second > 1) os << "^" << fac[i].second;
    }
    return os.str();
}

inline long long euler_phi_ll(long long n) {
    if (n < 1) throw ValidationError("totient requires n >= 1");
    long long m = n, phi = n;
    for (long long p = 2; p * p <= m; ++p) {
        if (m % p != 0) continue;
        while (m % p == 0) m /= p;
        phi = phi / p * (p - 1);
    }
    if (m > 1) phi = phi / m * (m - 1);
    return phi;
}

inline long long mobius_ll(long long n) {
    if (n <= 0) return 0;
    int primes = 0;
    long long m = n;
    for (long long p = 2; p * p <= m; ++p) {
        if (m % p != 0) continue;
        m /= p;
        if (m % p == 0) return 0;
        ++primes;
    }
    if (m > 1) ++primes;
    return (primes % 2 == 0) ? 1 : -1;
}

inline long long legendre_ll(long long a, long long p) {
    if (p <= 2) throw ValidationError("legendre requires odd prime p");
    long long r = a % p;
    if (r < 0) r += p;
    if (r == 0) return 0;
    return mod_pow_ll(r, (p - 1) / 2, p) == 1 ? 1 : -1;
}

inline long long jacobi_ll(long long a, long long n) {
    if (n <= 0 || n % 2 == 0) return 0;
    a %= n;
    if (a < 0) a += n;
    long long t = 1;
    while (a != 0) {
        while (a % 2 == 0) {
            a /= 2;
            const long long r = n % 8;
            if (r == 3 || r == 5) t = -t;
        }
        std::swap(a, n);
        if (a % 4 == 3 && n % 4 == 3) t = -t;
        a %= n;
    }
    return n == 1 ? t : 0;
}

inline long long primitive_root_ll(long long p) {
    if (!is_prime_ll(p) || p <= 2) throw ValidationError("primitive root requires odd prime p");
    const auto fac = factorize_ll(p - 1);
    for (long long g = 2; g < p; ++g) {
        if (mod_pow_ll(g, p - 1, p) != 1) continue;
        bool ok = true;
        for (const auto& pe : fac) {
            if (mod_pow_ll(g, (p - 1) / pe.first, p) == 1) { ok = false; break; }
        }
        if (ok) return g;
    }
    throw ValidationError("no primitive root found");
}

} // namespace dsc
