// SPDX-License-Identifier: GPL-3.0-or-later
// Discrete suite case generators, part 1.
#include "discrete_suite_helpers.hpp"

namespace discrete_gen {

void BuildContext::build_section_01() {
    // 1) combinations (122)
    {
        std::vector<std::pair<long long, long long>> combPairs;
        for (long long n = 0; n <= 30 && combPairs.size() < 200; ++n)
            for (long long k = 0; k <= n && combPairs.size() < 200; ++k)
                combPairs.push_back({n, k});
        for (int i = 0; i < 122; ++i) {
            const long long n = combPairs[static_cast<size_t>(i)].first;
            const long long k = combPairs[static_cast<size_t>(i)].second;
            json params = {{"n", n}, {"k", k}};
            json expected = {{"binomial", dsc::jbig(dsc::binom_mpz(static_cast<unsigned long>(n),
                                                                    static_cast<unsigned long>(k)),
                                                     "binomial")}};
            add(kCapCombinations, "discrete.combinations", params, expected,
                "C(" + std::to_string(n) + "," + std::to_string(k) + ")",
                "independent GMP binomial coefficient oracle");
        }
    }

}

void BuildContext::build_section_02() {
    // 2) permutations (113)
    {
        std::vector<std::pair<long long, long long>> permPairs;
        for (long long n = 0; n <= 20 && permPairs.size() < 200; ++n)
            for (long long r = 0; r <= n && permPairs.size() < 200; ++r)
                permPairs.push_back({n, r});
        for (int i = 0; i < 113; ++i) {
            const long long n = permPairs[static_cast<size_t>(i)].first;
            const long long r = permPairs[static_cast<size_t>(i)].second;
            json params = {{"n", n}, {"r", r}};
            json expected = {
                {"permutations",
                 dsc::jbig(dsc::permutations_mpz(static_cast<unsigned long>(n),
                                                 static_cast<unsigned long>(r)),
                           "permutations")}};
            add(kCapPermutations, "discrete.permutations", params, expected,
                "P(" + std::to_string(n) + "," + std::to_string(r) + ")",
                "independent exact falling-factorial oracle");
        }
    }

}

void BuildContext::build_section_03() {
    // 3) derangements (21)
    for (int i = 0; i < 21; ++i) {
        const long long n = i;
        json params = {{"n", n}, {"task", "derangements"}};
        json expected = {{"derangements",
                          dsc::jbig(dsc::derangements_mpz(static_cast<unsigned long>(n)),
                                    "derangements")}};
        add(kCapDerangements, "discrete.partitions", params, expected,
            "!" + std::to_string(n), "independent subfactorial recurrence oracle");
    }

}

void BuildContext::build_section_04() {
    // 4) Stirling numbers (114)
    {
        struct StirlingCase {
            std::string sk;
            long long n;
            long long k;
        };
        std::vector<StirlingCase> stirlingCases;
        for (long long n = 0; n <= 20 && stirlingCases.size() < 200; ++n)
            for (long long k = 0; k <= n && stirlingCases.size() < 200; ++k)
                for (const char* sk : {"second", "first", "first_unsigned"}) {
                    if (stirlingCases.size() >= 200) break;
                    stirlingCases.push_back({sk, n, k});
                }
        for (int i = 0; i < 114; ++i) {
            const auto& sc = stirlingCases[static_cast<size_t>(i)];
            const long long n = sc.n, k = sc.k;
            const std::string sk = sc.sk;
            mpz_class v;
            if (sk == "first") v = dsc::stirling1_signed_mpz(static_cast<unsigned long>(n),
                                                             static_cast<unsigned long>(k));
            else if (sk == "first_unsigned")
                v = dsc::stirling1_unsigned_mpz(static_cast<unsigned long>(n),
                                                static_cast<unsigned long>(k));
            else v = dsc::stirling2_mpz(static_cast<unsigned long>(n),
                                        static_cast<unsigned long>(k));
            json params = {{"n", n}, {"k", k}, {"kind", sk}};
            json expected = {{"stirling", dsc::jbig(v, "stirling")}};
            add(kCapStirling, "discrete.stirling", params, expected,
                sk + " Stirling S(" + std::to_string(n) + "," + std::to_string(k) + ")",
                "independent recurrence-table Stirling oracle");
        }
    }

}

void BuildContext::build_section_05() {
    // 5) Bell numbers (25)
    for (int i = 0; i < 25; ++i) {
        const long long n = i;
        json params = {{"n", n}, {"task", "bell"}};
        json expected = {{"bell", dsc::jbig(dsc::bell_mpz(static_cast<unsigned long>(n)),
                                            "bell")}};
        add(kCapBell, "discrete.partitions", params, expected, "B_" + std::to_string(n),
            "independent Bell-triangle oracle");
    }

}

void BuildContext::build_section_06() {
    // 6) Catalan numbers (34)
    for (int i = 0; i < 34; ++i) {
        const long long n = i;
        json params = {{"n", n}};
        json expected = {{"catalan", dsc::jbig(dsc::catalan_mpz(static_cast<unsigned long>(n)),
                                               "catalan")}};
        add(kCapCatalan, "discrete.catalan", params, expected, "C_" + std::to_string(n),
            "independent exact Catalan binomial formula");
    }

}

void BuildContext::build_section_07() {
    // 7) integer partitions (60)
    for (int i = 0; i < 60; ++i) {
        const long long n = i;
        json params = {{"n", n}, {"task", "partitions"}};
        json expected = {
            {"partitions", dsc::jbig(dsc::partition_mpz(static_cast<unsigned long>(n)),
                                     "partitions")}};
        add(kCapPartitions, "discrete.partitions", params, expected,
            "p(" + std::to_string(n) + ")", "independent partition dynamic-programming oracle");
    }

}

void BuildContext::build_section_08() {
    // 8) linear recurrences (80)
    for (int i = 0; i < 80; ++i) {
        const int order = 1 + (i % 3);
        std::vector<long long> coeffs, init;
        std::string ct, it;
        for (int j = 0; j < order; ++j) {
            const long long c = rng.rangeInt(-3, 4);
            const long long a = rng.rangeInt(-5, 5);
            coeffs.push_back(c);
            init.push_back(a);
            if (j) { ct += ","; it += ","; }
            ct += std::to_string(c);
            it += std::to_string(a);
        }
        const long long index = rng.rangeInt(0, 18);
        json params = {{"coeffs", ct}, {"initials", it}, {"index", index}};
        const mpz_class val = dsc::recurrence_mpz(coeffs, init, index);
        json expected = {{"value", dsc::jbig(val, "recurrence value")}};
        add(kCapRecurrence, "discrete.recurrence", params, expected,
            "a_n = [" + ct + "] at n=" + std::to_string(index),
            "independent linear recurrence evaluation");
    }

}

void BuildContext::build_section_09() {
    // 9) Chinese remainder theorem (60)
    {
        const std::vector<std::vector<long long>> modSets = {
            {3, 5, 7}, {4, 9, 25}, {2, 3, 5, 7}, {5, 8, 9},
            {7, 11, 13}, {6, 35}, {8, 9, 11}};
        for (int i = 0; i < 60; ++i) {
            const auto mods = modSets[static_cast<size_t>(i % modSets.size())];
            std::vector<long long> rems;
            std::string mt, rt;
            for (size_t j = 0; j < mods.size(); ++j) {
                const long long r = rng.rangeInt(0, static_cast<int>(mods[j] - 1));
                rems.push_back(r);
                if (j) { mt += ","; rt += ","; }
                mt += std::to_string(mods[j]);
                rt += std::to_string(r);
            }
            long long x = 0, M = 0;
            dsc::crt_solve_ll(mods, rems, x, M);
            json params = {{"moduli", mt}, {"residues", rt}};
            json expected = {{"x", x}, {"mod", M}};
            add(kCapCrt, "discrete.crt", params, expected,
                "x = " + rt + " mod " + mt,
                "independent pairwise-coprime CRT reconstruction");
        }
    }

}

void BuildContext::build_section_10() {
    // 10) modular inverses (60)
    for (int i = 0; i < 60; ++i) {
        long long m = rng.rangeInt(2, 120);
        long long a = rng.rangeInt(1, static_cast<int>(m - 1));
        while (std::gcd(a, m) != 1) {
            a = (a % (m - 1)) + 1;
            if (std::gcd(a, m) == 1) break;
        }
        if (std::gcd(a, m) != 1) { m = 11; a = 3; }
        const long long inv = dsc::mod_inverse_ll(a, m);
        json params = {{"a", a}, {"m", m}};
        json expected = {{"inverse", inv}};
        add(kCapModinv, "discrete.modinv", params, expected,
            std::to_string(a) + "^{-1} mod " + std::to_string(m),
            "independent extended-Euclid modular inverse oracle");
    }

}

void BuildContext::build_section_11() {
    // 11) Boolean algebra (60)
    {
        const char* boolOps[3] = {"&", "|", "^"};
        for (int i = 0; i < 60; ++i) {
            const int a = i % 3, b = (i / 3) % 3, d = (i / 9) % 3;
            const bool negA = ((i / 27) % 2) == 1;
            const bool negB = ((i / 54) % 2) == 1;
            const std::string formula = std::string(negA ? "!" : "") + "(p " +
                                        boolOps[a] + " q) " + boolOps[b] + " " +
                                        (negB ? "!" : "") + "(r " + boolOps[d] + " s)";
            const std::vector<std::string> vars = {"p", "q", "r", "s"};
            const dsc::BoolTruth truth = dsc::bool_truth(formula, vars);
            json outputs = json::array();
            for (int v : truth.outputs) outputs.push_back(v);
            json params = {{"formula", formula}, {"vars", vars}};
            json expected = {{"outputs", outputs},
                             {"classification", truth.classification},
                             {"satisfiable", truth.satisfiable}};
            add(kCapBoolean, "discrete.boolean_expression", params, expected,
                "truth table of " + formula,
                "independent recursive-descent truth-table evaluation");
        }
    }

}

void BuildContext::build_section_12() {
    // 12) graph shortest paths (60)
    {
        std::set<std::string> seen;
        for (int i = 0; i < 60; ++i) {
            const int n = 4 + (i % 3);
            std::vector<GEdge> edges;
            std::string es, input;
            int src = 0, dst = 0;
            for (int attempt = 0; attempt < 2000; ++attempt) {
                edges.clear();
                es.clear();
                for (int v = 0; v < n - 1; ++v) {
                    const long long w = rng.rangeInt(1, 9);
                    edges.push_back(GEdge{v, v + 1, w});
                    if (!es.empty()) es += ",";
                    es += std::to_string(v) + "-" + std::to_string(v + 1) + ":" +
                          std::to_string(w);
                }
                for (int extra = 0; extra < 2 + (i % 2); ++extra) {
                    const int a = rng.rangeInt(0, n - 1);
                    const int b = rng.rangeInt(0, n - 1);
                    if (a == b) continue;
                    const long long w = rng.rangeInt(1, 12);
                    edges.push_back(GEdge{a, b, w});
                    es += "," + std::to_string(a) + "-" + std::to_string(b) + ":" +
                          std::to_string(w);
                }
                src = rng.rangeInt(0, n - 1);
                dst = rng.rangeInt(0, n - 1);
                input = "shortest " + std::to_string(src) + "->" + std::to_string(dst) +
                        " on " + std::to_string(n) + " nodes; edges=" + es;
                if (seen.insert(input).second) break;
            }
            const dsc::ShortestPathResult sp = dsc::shortest_path_directed(n, edges, src, dst);
            json params = {{"task", "shortest"},
                           {"n", n},
                           {"edges", dsc::weighted_edges_json(edges)},
                           {"source", src},
                           {"sink", dst}};
            json expected = {{"reachable", sp.reachable},
                             {"path", dsc::vec_json(to_ll_vec(sp.path))}};
            if (sp.reachable) expected["distance"] = sp.distance;
            else expected["distance"] = nullptr;
            add(kCapShortest, "discrete.graph_paths", params, expected, input,
                "independent directed Floyd-Warshall distance/path oracle");
        }
    }

}

void BuildContext::build_section_13() {
    // 13) minimum spanning trees (60)
    {
        std::set<std::string> seen;
        for (int i = 0; i < 60; ++i) {
            const int n = 4 + (i % 3);
            std::vector<GEdge> edges;
            std::string es;
            const std::string method = (i % 2 == 0) ? "kruskal" : "prim";
            std::string input;
            for (int attempt = 0; attempt < 2000; ++attempt) {
                edges.clear();
                es.clear();
                for (int v = 0; v < n - 1; ++v) {
                    const long long w = rng.rangeInt(1, 12);
                    edges.push_back(GEdge{v, v + 1, w});
                    if (!es.empty()) es += ",";
                    es += std::to_string(v) + "-" + std::to_string(v + 1) + ":" +
                          std::to_string(w);
                }
                for (int extra = 0; extra < 3; ++extra) {
                    const int a = rng.rangeInt(0, n - 2);
                    const int b = rng.rangeInt(a + 1, n - 1);
                    const long long w = rng.rangeInt(1, 15);
                    edges.push_back(GEdge{a, b, w});
                    es += "," + std::to_string(a) + "-" + std::to_string(b) + ":" +
                          std::to_string(w);
                }
                input = "MST of " + std::to_string(n) + "-vertex graph via " + method +
                        "; edges=" + es;
                if (seen.insert(input).second) break;
            }
            const dsc::MstResult mst = dsc::kruskal_mst(n, edges);
            json params = {{"task", "mst"},
                           {"n", n},
                           {"edges", dsc::weighted_edges_json(edges)},
                           {"method", method}};
            json expected = {{"weight", mst.weight},
                             {"edges", dsc::weighted_edges_json(mst.edges)}};
            add(kCapMst, "discrete.graph_paths", params, expected, input,
                "independent Kruskal minimum-spanning-tree oracle");
        }
    }

}

void BuildContext::build_section_14() {
    // 14) Floyd-Warshall all pairs (60)
    {
        std::set<std::string> seen;
        for (int i = 0; i < 60; ++i) {
            const int n = 4 + (i % 2);
            std::vector<GEdge> edges;
            std::string es, input;
            for (int attempt = 0; attempt < 2000; ++attempt) {
                edges.clear();
                es.clear();
                for (int v = 0; v < n - 1; ++v) {
                    const long long w = rng.rangeInt(1, 9);
                    edges.push_back(GEdge{v, v + 1, w});
                    if (!es.empty()) es += ",";
                    es += std::to_string(v) + "-" + std::to_string(v + 1) + ":" +
                          std::to_string(w);
                }
                for (int extra = 0; extra < 3; ++extra) {
                    const int a = rng.rangeInt(0, n - 1);
                    const int b = rng.rangeInt(0, n - 1);
                    if (a == b) continue;
                    const long long w = rng.rangeInt(1, 10);
                    edges.push_back(GEdge{a, b, w});
                    es += "," + std::to_string(a) + "-" + std::to_string(b) + ":" +
                          std::to_string(w);
                }
                input = "all-pairs distances on " + std::to_string(n) + " nodes; edges=" + es;
                if (seen.insert(input).second) break;
            }
            const auto d = dsc::floyd_matrix(n, edges, true);
            json params = {{"task", "floyd"},
                           {"n", n},
                           {"edges", dsc::weighted_edges_json(edges)}};
            json expected = {{"matrix", dsc::distance_matrix_json(d)}};
            add(kCapFloyd, "discrete.graph_paths", params, expected, input,
                "independent Floyd-Warshall distance-matrix oracle");
        }
    }

}

void BuildContext::build_section_15() {
    // 15) graph structure (60)
    {
        const std::vector<std::string> structTasks = {
            "connectivity", "bipartite", "eulerian", "chromatic", "trees"};
        std::set<std::string> seen;
        for (int i = 0; i < 40; ++i) {
            const int n = 4 + ((i / 5) % 5);
            const std::string task = structTasks[static_cast<size_t>(i % structTasks.size())];
            std::string es, input;
            std::vector<std::pair<int, int>> pairs;
            std::vector<GEdge> edges;
            for (int attempt = 0; attempt < 2000; ++attempt) {
                std::set<std::pair<int, int>> edgeSet;
                for (int v = 0; v < n - 1; ++v) edgeSet.insert({v, v + 1});
                for (int extra = 0; extra < 2 + ((i / 25) % 2); ++extra) {
                    int a = rng.rangeInt(0, n - 1);
                    int b = rng.rangeInt(0, n - 1);
                    if (a == b) continue;
                    if (a > b) std::swap(a, b);
                    edgeSet.insert({a, b});
                }
                es.clear();
                pairs.clear();
                edges.clear();
                for (auto e : edgeSet) {
                    if (!es.empty()) es += ",";
                    es += std::to_string(e.first) + "-" + std::to_string(e.second);
                    pairs.push_back({e.first, e.second});
                    edges.push_back(GEdge{e.first, e.second, 1});
                }
                input = task + " on " + std::to_string(n) + " nodes; edges=" + es;
                if (seen.insert(input).second) break;
            }
            json params = {{"n", n},
                           {"edges", dsc::unweighted_edges_json(pairs)},
                           {"task", task}};
            json expected;
            if (task == "connectivity") {
                expected = json{{"connected", dsc::connected_undirected(n, edges)}};
            } else if (task == "bipartite") {
                expected = json{{"bipartite", dsc::bipartite_graph(n, edges)}};
            } else if (task == "eulerian") {
                expected = json{{"eulerian", dsc::eulerian_circuit_graph(n, edges)}};
            } else if (task == "chromatic") {
                expected = json{{"chromatic_number", dsc::chromatic_number_brute(n, edges)}};
            } else {
                expected = json{{"spanning_trees", dsc::spanning_trees_count(n, edges)}};
            }
            add(kCapGraphStructure, "discrete.graph_structure", params, expected, input,
                "independent graph connectivity/bipartite/Euler/chromatic/tree oracle");
        }
    }

}

void BuildContext::build_section_16() {
    // 16) primality (60)
    for (int i = 0; i < 60; ++i) {
        unsigned long n;
        if (i < 10) n = static_cast<unsigned long>(i);
        else if (i < 60) n = static_cast<unsigned long>(rng.rangeInt(2, 500));
        else n = static_cast<unsigned long>(rng.rangeInt(1000, 200000));
        const bool isp = dsc::is_prime_ll(static_cast<long long>(n));
        json params = {{"n", static_cast<long long>(n)}};
        json expected = {{"is_prime", isp}};
        add(kCapPrimality, "discrete.isprime", params, expected,
            "is " + std::to_string(n) + " prime?",
            "independent trial-division primality oracle");
    }

}

void BuildContext::build_section_17() {
    // 17) integer factorization (60)
    for (int i = 0; i < 60; ++i) {
        unsigned long n = static_cast<unsigned long>(2 + rng.rangeInt(0, 50000));
        if (i % 4 == 0)
            n = static_cast<unsigned long>(rng.rangeInt(2, 40)) *
                static_cast<unsigned long>(rng.rangeInt(2, 40));
        const auto fac = dsc::factorize_ll(static_cast<long long>(n));
        json factors = json::array();
        for (const auto& pe : fac) factors.push_back(json::array({pe.first, pe.second}));
        json params = {{"n", static_cast<long long>(n)}};
        json expected = {{"factors", factors},
                         {"factorization", dsc::format_int_factorization(fac)}};
        add(kCapFactorization, "discrete.factorization", params, expected,
            "factorize " + std::to_string(n),
            "independent trial-division factorization oracle");
    }

}

void BuildContext::build_section_18() {
    // 18) Euler totient (60)
    for (int i = 0; i < 60; ++i) {
        const unsigned long n = (i < 5)
                                    ? static_cast<unsigned long>(1 + i)
                                    : static_cast<unsigned long>(rng.rangeInt(2, 3000));
        const long long phi = dsc::euler_phi_ll(static_cast<long long>(n));
        json params = {{"n", static_cast<long long>(n)}};
        json expected = {{"totient", phi}};
        add(kCapEulerPhi, "discrete.euler_phi", params, expected,
            "phi(" + std::to_string(n) + ")",
            "independent prime-factor totient oracle");
    }

}

void BuildContext::build_section_19() {
    // 19) relation properties (60)
    for (int i = 0; i < 60; ++i) {
        const int n = 3 + (i % 2);
        std::vector<std::vector<int>> mat(static_cast<size_t>(n),
                                          std::vector<int>(static_cast<size_t>(n), 0));
        std::string ms;
        for (int r = 0; r < n; ++r) {
            if (r) ms += ";";
            for (int c = 0; c < n; ++c) {
                if (c) ms += ",";
                int v;
                if (i % 5 == 0 && r == c) v = 1;
                else if (i % 5 == 1 && r == c) v = 0;
                else v = rng.rangeInt(0, 1);
                mat[static_cast<size_t>(r)][static_cast<size_t>(c)] = v;
                ms += std::to_string(v);
            }
        }
        const dsc::RelationInfo info = dsc::relation_info(mat);
        json mj = json::array();
        for (const auto& row : mat) {
            json jr = json::array();
            for (int v : row) jr.push_back(v);
            mj.push_back(jr);
        }
        json closure = json::array();
        for (const auto& row : info.closure) {
            json jr = json::array();
            for (int v : row) jr.push_back(v);
            closure.push_back(jr);
        }
        json params = {{"matrix", mj}};
        json expected = {{"reflexive", info.reflexive},
                         {"symmetric", info.symmetric},
                         {"transitive", info.transitive},
                         {"antisymmetric", info.antisymmetric},
                         {"equivalence", info.equivalence},
                         {"partial_order", info.partial_order},
                         {"total_order", info.total_order},
                         {"classification", info.classification},
                         {"closure", closure}};
        add(kCapRelation, "discrete.relation", params, expected,
            "relation matrix " + ms,
            "independent relation-property and transitive-closure oracle");
    }

}

void BuildContext::build_section_20() {
    // 20) gcd / Bezout (60)
    for (int i = 0; i < 60; ++i) {
        long long a = rng.rangeInt(-500, 500);
        long long b = rng.rangeInt(-500, 500);
        if (a == 0 && b == 0) a = 48;
        const long long g = dsc::gcd_abs(a, b);
        json params = {{"a", a}, {"b", b}};
        json expected = {{"gcd", g}};
        add(kCapGcd, "discrete.gcd", params, expected,
            "gcd(" + std::to_string(a) + "," + std::to_string(b) + ")",
            "independent Euclidean gcd oracle");
    }

}

void BuildContext::build_section_21() {
    // 21) generating functions via recurrence (60)
    for (int i = 0; i < 60; ++i) {
        const int order = 1 + (i % 3);
        std::vector<long long> coeffs, init;
        std::string ct, it;
        for (int j = 0; j < order; ++j) {
            const long long c = rng.rangeInt(-2, 3);
            const long long a = rng.rangeInt(-3, 4);
            coeffs.push_back(c);
            init.push_back(a);
            if (j) { ct += ","; it += ","; }
            ct += std::to_string(c);
            it += std::to_string(a);
        }
        const long long index = rng.rangeInt(0, 16);
        const mpz_class val = dsc::recurrence_mpz(coeffs, init, index);
        json params = {{"task", "recurrence"},
                       {"coeffs", ct},
                       {"initials", it},
                       {"index", index}};
        json expected = {{"value", dsc::jbig(val, "generating-function coefficient")}};
        add(kCapGenfunc, "discrete.generating_function", params, expected,
            "GF a_n [" + ct + "] coefficient n=" + std::to_string(index),
            "independent generating-function recurrence coefficient oracle");
    }

}

void BuildContext::build_section_22() {
    // 22) generating function convolution (60)
    for (int i = 0; i < 60; ++i) {
        const int la = 2 + (i % 4), lb = 2 + ((i / 4) % 3);
        std::vector<long long> seq, seq2;
        std::string s1, s2;
        for (int j = 0; j < la; ++j) {
            const long long v = rng.rangeInt(-3, 4);
            seq.push_back(v);
            if (j) s1 += ",";
            s1 += std::to_string(v);
        }
        for (int j = 0; j < lb; ++j) {
            const long long v = rng.rangeInt(-3, 4);
            seq2.push_back(v);
            if (j) s2 += ",";
            s2 += std::to_string(v);
        }
        const std::string skind = (i % 2 == 0) ? "ogf" : "egf";
        std::vector<mpz_class> out(seq.size() + seq2.size() - 1, 0);
        for (size_t a = 0; a < seq.size(); ++a) {
            for (size_t b = 0; b < seq2.size(); ++b) {
                mpz_class weight = 1;
                if (skind == "egf")
                    weight = dsc::binom_mpz(static_cast<unsigned long>(a + b),
                                            static_cast<unsigned long>(a));
                out[a + b] += weight * dsc::mpz_from_ll(seq[a]) * dsc::mpz_from_ll(seq2[b]);
            }
        }
        json coeffs = json::array();
        for (const auto& v : out) coeffs.push_back(dsc::jbig(v, "convolution coefficient"));
        json params = {{"task", "convolution"},
                       {"seq", dsc::vec_json(seq)},
                       {"seq2", dsc::vec_json(seq2)},
                       {"kind", skind}};
        json expected = {{"coefficients", coeffs}};
        add(kCapConvolution, "discrete.generating_function", params, expected,
            skind + " convolution [" + s1 + "] * [" + s2 + "]",
            "independent OGF/EGF convolution oracle");
    }

}

void BuildContext::build_section_23() {
    // 23) group structure (11)
    for (int i = 0; i < 11; ++i) {
        const int n = 2 + (i % 11);
        json orders = json::array();
        for (int k = 0; k < n; ++k)
            orders.push_back(dsc::element_order_additive_zn(n, k));
        json params = {{"family", "zn"}, {"n", n}, {"task", "cayley"}};
        json expected = {{"order", n},
                         {"element_orders", orders},
                         {"abelian", true},
                         {"cyclic", true}};
        add(kCapGroupStructure, "discrete.group_order", params, expected,
            "Z_" + std::to_string(n) + " structure",
            "independent additive cyclic-group element-order oracle");
    }

}

void BuildContext::build_section_24() {
    // 24) subgroup generation (40)
    {
        std::vector<std::pair<int, int>> subgroupPairs;
        for (int n = 4; n <= 12; ++n)
            for (int g = 1; g < n; ++g)
                subgroupPairs.push_back({n, g});
        for (int i = 0; i < 40; ++i) {
            const int n = subgroupPairs[static_cast<size_t>(i)].first;
            const int g = subgroupPairs[static_cast<size_t>(i)].second;
            const std::vector<int> elems = dsc::subgroup_of_zn(n, g);
            json params = {{"family", "zn"},
                           {"n", n},
                           {"task", "subgroup"},
                           {"gens", json::array({g})}};
            json expected = {{"subgroup", dsc::vec_json(to_ll_vec(elems))},
                             {"order", static_cast<long long>(elems.size())},
                             {"index", static_cast<long long>(n / elems.size())}};
            add(kCapGroupSubgroup, "discrete.subgroup", params, expected,
                "<" + std::to_string(g) + "> in Z_" + std::to_string(n),
                "independent cyclic-subgroup enumeration oracle");
        }
    }

}

void BuildContext::build_section_25() {
    // 25) permutation algebra (60)
    for (int i = 0; i < 60; ++i) {
        const int n = 4 + (i % 3);
        std::vector<int> perm(static_cast<size_t>(n));
        std::iota(perm.begin(), perm.end(), 0);
        for (int j = n - 1; j > 0; --j)
            std::swap(perm[static_cast<size_t>(j)],
                      perm[static_cast<size_t>(rng.rangeInt(0, j))]);
        const dsc::PermInfo info = dsc::permutation_info(perm);
        json params = {{"n", n}, {"perm", dsc::vec_json(to_ll_vec(perm))}};
        json expected = {{"order", info.order},
                         {"cycles", info.cycles},
                         {"parity", info.parity},
                         {"cycle_text", info.cycle_text}};
        add(kCapGroupPermutation, "discrete.permutation_group", params, expected,
            info.cycle_text + " in S_" + std::to_string(n),
            "independent permutation order/cycle/parity oracle");
    }

}

void BuildContext::build_section_26() {
    // 26) Mobius function (100)
    for (int i = 0; i < 100; ++i) {
        const long long n = i + 1;
        const long long mu = dsc::mobius_ll(n);
        json params = {{"n", n}};
        json expected = {{"mobius", mu}};
        add(kCapMobius, "discrete.mobius", params, expected,
            "mu(" + std::to_string(n) + ")",
            "independent square-free prime-factor Mobius oracle");
    }

}

} // namespace discrete_gen
