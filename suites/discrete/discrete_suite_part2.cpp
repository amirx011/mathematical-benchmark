// SPDX-License-Identifier: GPL-3.0-or-later
// Discrete suite case generators, part 2.
#include "discrete_suite_helpers.hpp"

namespace discrete_gen {

void BuildContext::build_section_27() {
    // 27) Fermat/Wilson (75) + Euler totient congruence (25)
    {
        const std::vector<long long> fwPrimes = {11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
                                                 53, 59, 61, 67, 71, 73, 79, 83, 89, 97};
        for (int i = 0; i < 75; ++i) {
            const long long p = fwPrimes[static_cast<size_t>(i % fwPrimes.size())];
            const long long a = 2 + i / static_cast<int>(fwPrimes.size());
            const long long reduced = ((a % p) + p) % p;
            const long long fermat = dsc::mod_pow_ll(reduced, p - 1, p);
            long long fact = 1 % p;
            for (long long k = 2; k < p; ++k)
                fact = static_cast<long long>((static_cast<__int128>(fact) * k) % p);
            json params = {{"task", "fermat_wilson"}, {"a", a}, {"p", p}};
            json expected = {{"fermat", fermat},
                             {"wilson_minus_one", fact == p - 1},
                             {"p", p},
                             {"a", reduced}};
            add(kCapFermatWilsonEuler, "discrete.modular_power", params, expected,
                "Fermat/Wilson check: " + std::to_string(a) + "^(" + std::to_string(p) +
                    "-1) mod " + std::to_string(p) + " and (" + std::to_string(p) +
                    "-1)! mod " + std::to_string(p),
                "independent modular-power and Wilson factorial oracle");
        }
        const std::vector<long long> compositeMods = {
            9, 15, 21, 25, 27, 33, 35, 39, 45, 49, 51, 55, 57, 63, 65, 69,
            75, 77, 81, 85, 87, 91, 93, 95, 99};
        for (int i = 0; i < 25; ++i) {
            const long long m = compositeMods[static_cast<size_t>(i)];
            long long a = 2 + (i * 3) % (m - 1);
            while (std::gcd(a, m) != 1) ++a;
            const long long phi = dsc::euler_phi_ll(m);
            const long long residue = dsc::mod_pow_ll(a, phi, m);
            json params = {{"task", "euler_congruence"}, {"a", a}, {"m", m}};
            json expected = {{"a", a},
                             {"mod", m},
                             {"totient", phi},
                             {"congruence_residue", residue}};
            add(kCapFermatWilsonEuler, "discrete.modular_power", params, expected,
                "Euler theorem: " + std::to_string(a) + "^phi(" + std::to_string(m) +
                    ") = 1 (mod " + std::to_string(m) + ")",
                "independent Euler-totient congruence oracle");
        }
    }

}

void BuildContext::build_section_28() {
    // 28) quadratic residues / Legendre (80) + Jacobi (20)
    {
        const std::vector<long long> qrPrimes = {5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43,
                                                 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97};
        int liveQr = 0;
        for (int i = 0; i < 100; ++i) {
            if (i % 5 == 4) {
                const int k = i / 5;
                const std::vector<long long> comp = {
                    9, 15, 21, 25, 27, 33, 35, 39, 45, 49,
                    51, 55, 57, 63, 65, 69, 75, 77, 81, 85};
                const long long n = comp[static_cast<size_t>(k)];
                const long long a = 2 + k * 3;
                const long long j = dsc::jacobi_ll(a, n);
                json params = {{"task", "jacobi"}, {"a", a}, {"n", n}};
                json expected = {{"jacobi", j}, {"a", a}, {"n", n}};
                add(kCapQuadraticResidues, "discrete.quadratic_residues", params, expected,
                    "Jacobi(" + std::to_string(a) + "/" + std::to_string(n) + ")",
                    "independent quadratic-reciprocity Jacobi symbol oracle");
            } else {
                const long long p = qrPrimes[static_cast<size_t>(liveQr % qrPrimes.size())];
                const long long a = 1 + liveQr / static_cast<int>(qrPrimes.size());
                ++liveQr;
                const long long reduced = ((a % p) + p) % p;
                const long long sym = dsc::legendre_ll(a, p);
                json params = {{"task", "quadratic_residue"}, {"a", a}, {"p", p}};
                json expected = {{"legendre", sym}, {"a", reduced}, {"p", p}};
                add(kCapQuadraticResidues, "discrete.quadratic_residues", params, expected,
                    "Legendre(" + std::to_string(a) + "/" + std::to_string(p) + ")",
                    "independent Euler-criterion Legendre symbol oracle");
            }
        }
    }

}

void BuildContext::build_section_29() {
    // 29) primitive roots modulo primes (100)
    {
        std::vector<long long> primPrimes;
        for (long long n = 5; static_cast<int>(primPrimes.size()) < 100; ++n)
            if (dsc::is_prime_ll(n)) primPrimes.push_back(n);
        for (int i = 0; i < 100; ++i) {
            const long long p = primPrimes[static_cast<size_t>(i)];
            const long long g = dsc::primitive_root_ll(p);
            json params = {{"task", "primitive_root"}, {"p", p}};
            json expected = {{"primitive_root", g}, {"p", p}};
            add(kCapPrimitiveRoot, "discrete.primitive_root", params, expected,
                "primitive root modulo " + std::to_string(p),
                "independent prime-factor generator search oracle");
        }
    }

}

void BuildContext::build_section_30() {
    // 30) Pell equations (100)
    {
        const std::vector<long long> pellD = {2, 3, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15, 17,
                                              18, 19, 20, 21, 22, 23, 24, 26, 27, 28, 29, 30};
        for (int i = 0; i < 100; ++i) {
            const long long D = pellD[static_cast<size_t>(i % pellD.size())];
            const int count = 1 + i / static_cast<int>(pellD.size());
            std::vector<std::pair<long long, long long>> pairs;
            if (!dsc::pell_solutions_ll(D, count, pairs))
                throw ValidationError("Pell oracle overflow in suite generation");
            json sols = json::array();
            for (const auto& xy : pairs)
                sols.push_back(json{{"x", xy.first}, {"y", xy.second}});
            json params = {{"task", "pell"}, {"D", D}, {"count", count}};
            json expected = {{"D", D}, {"count", count}, {"solutions", sols}};
            add(kCapPell, "discrete.diophantine", params, expected,
                "fundamental solutions of x^2 - " + std::to_string(D) + " y^2 = 1 (first " +
                    std::to_string(count) + ")",
                "independent continued-fraction Pell solution oracle");
        }
    }

}

void BuildContext::build_section_31() {
    // 31) polynomial factorization over F_p (100)
    {
        const std::vector<long long> polyPrimes = {5, 7, 11, 13, 17, 19, 23, 29};
        for (int i = 0; i < 100; ++i) {
            const long long p = polyPrimes[static_cast<size_t>(i % polyPrimes.size())];
            const int deg = 3 + ((i / static_cast<int>(polyPrimes.size())) % 3);
            const long long c2 = i % p;
            const long long c1 = (i / p) % p;
            const long long c0 = (i / (p * p)) % p;
            const std::string poly = "x^" + std::to_string(deg) + " + " +
                                     std::to_string(c2) + "*x^2 + " +
                                     std::to_string(c1) + "*x + " + std::to_string(c0);
            const dsc::PolyFactorInfo info = dsc::factor_poly_mod(poly, p);
            json params = {{"task", "poly_factor_fp"},
                           {"poly", poly},
                           {"var", "x"},
                           {"p", p}};
            json expected = {{"poly", dsc::format_mod_poly(info.original, p)},
                             {"factorization", info.factorization},
                             {"mod", p}};
            add(kCapPolyFactor, "discrete.polynomial_factorization", params, expected,
                "factor " + poly + " over F_" + std::to_string(p),
                "independent finite-field root/quadratic irreducibility factorization oracle");
        }
    }

}

void BuildContext::build_section_32() {
    // 32) linear Diophantine equations (100)
    for (int i = 0; i < 100; ++i) {
        const long long a = 2 + i;
        const long long b = 3 + 2 * i;
        const long long c = (i % 7) - 3;
        const long long g = dsc::gcd_abs(a, b);
        json params = {{"task", "linear"}, {"a", a}, {"b", b}, {"c", c}};
        json expected = {{"gcd", g}, {"solvable", c % g == 0}};
        add(kCapLinearDiophantine, "discrete.diophantine", params, expected,
            std::to_string(a) + "x + " + std::to_string(b) + "y = " + std::to_string(c),
            "independent gcd solvability criterion oracle");
    }

}

void BuildContext::build_section_33() {
    // 33) graph coloring (100)
    {
        std::set<std::string> seen;
        for (int i = 0; i < 100; ++i) {
            const int n = 5 + (i % 5);
            std::vector<std::pair<int, int>> sortedEdges;
            std::string es;
            for (int attempt = 0; attempt < 2000; ++attempt) {
                std::set<std::pair<int, int>> edgeSet;
                std::vector<std::pair<int, int>> edges;
                for (int v = 0; v < n - 1; ++v) edges.push_back({v, v + 1});
                for (int extra = 0; extra < 2 + (i % 4); ++extra) {
                    int a = rng.rangeInt(0, n - 1);
                    int b = rng.rangeInt(0, n - 1);
                    if (a == b) { a = 0; b = 1; }
                    if (a > b) std::swap(a, b);
                    edges.push_back({a, b});
                }
                for (auto e : edges) edgeSet.insert(e);
                es.clear();
                sortedEdges.clear();
                for (auto e : edgeSet) {
                    if (!es.empty()) es += ",";
                    es += std::to_string(e.first) + "-" + std::to_string(e.second);
                    sortedEdges.push_back(e);
                }
                const std::string input = "chromatic number of G(" + std::to_string(n) +
                                          "; edges=" + es + ")";
                if (seen.insert(input).second) break;
            }
            const auto edges = pairs_to_edges(sortedEdges);
            const int k = dsc::chromatic_number_brute(n, edges);
            json params = {{"task", "chromatic"},
                           {"n", n},
                           {"edges", dsc::unweighted_edges_json(sortedEdges)}};
            json expected = {{"chromatic_number", k}};
            add(kCapGraphColoring, "discrete.graph_coloring", params, expected,
                "chromatic number of G(" + std::to_string(n) + "; edges=" + es + ")",
                "independent backtracking chromatic-number oracle");
        }
    }

}

void BuildContext::build_section_34() {
    // 34) Laplacian matrix-tree / spanning trees (100)
    {
        std::set<std::string> seen;
        for (int i = 0; i < 100; ++i) {
            const int n = 5 + (i % 5);
            std::vector<std::pair<int, int>> sortedEdges;
            std::string es, input;
            for (int attempt = 0; attempt < 2000; ++attempt) {
                std::set<std::pair<int, int>> edgeSet;
                std::vector<std::pair<int, int>> edges;
                for (int v = 0; v < n - 1; ++v) edges.push_back({v, v + 1});
                for (int extra = 0; extra < 3 + (i % 2); ++extra) {
                    int a = rng.rangeInt(0, n - 1);
                    int b = rng.rangeInt(0, n - 1);
                    if (a == b) { a = 0; b = n - 1; }
                    if (a > b) std::swap(a, b);
                    edges.push_back({a, b});
                }
                for (auto e : edges) edgeSet.insert(e);
                es.clear();
                sortedEdges.clear();
                for (auto e : edgeSet) {
                    if (!es.empty()) es += ",";
                    es += std::to_string(e.first) + "-" + std::to_string(e.second);
                    sortedEdges.push_back(e);
                }
                input = "spanning trees via Laplacian of G(" + std::to_string(n) +
                        "; edges=" + es + ")";
                if (seen.insert(input).second) break;
            }
            const auto edges = pairs_to_edges(sortedEdges);
            const long long count = dsc::spanning_trees_count(n, edges);
            json params = {{"task", "trees"},
                           {"n", n},
                           {"edges", dsc::unweighted_edges_json(sortedEdges)}};
            json expected = {{"spanning_trees", count}};
            add(kCapSpanningTrees, "discrete.spanning_tree", params, expected, input,
                "independent Laplacian cofactor Bareiss determinant oracle");
        }
    }

}

void BuildContext::build_section_35() {
    // 35) set operations (100)
    {
        const std::vector<std::string> setOps = {
            "union", "intersection", "difference", "symmetric_difference", "power_set"};
        for (int i = 0; i < 100; ++i) {
            const std::string op = setOps[static_cast<size_t>(i % 5)];
            std::vector<int> A, B;
            for (int bit = 0; bit < 7; ++bit) {
                if ((i >> bit) & 1) A.push_back(bit + 1);
                if (((i * 37 + 13) >> bit) & 1) B.push_back(bit + 1);
            }
            const std::vector<long long> all = to_ll_vec(A), bll = to_ll_vec(B);
            json params = {{"operation", op},
                           {"sets", json::array({dsc::vec_json(all), dsc::vec_json(bll)})}};
            json expected = dsc::set_operations_expected(op, all, bll);
            add(kCapSetOperations, "discrete.set_operations", params, expected,
                op + "(" + set_text(A) + ", " + set_text(B) + ")",
                "independent finite-set algebra oracle");
        }
    }

}

} // namespace discrete_gen
