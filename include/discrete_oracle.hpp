// SPDX-License-Identifier: GPL-3.0-or-later
// Discrete-domain local oracle validation and emission helpers (split from deps).
#pragma once

#include "discrete_polynomials.hpp"

namespace dsc {
inline void require_exact_object(const json& got, const json& want, const std::string& operation) {
    if (got != want) {
        throw ValidationError(operation + ": expected object is internally inconsistent");
    }
}

// ---------------------------------------------------------------------------
// Independent operation-specific validator
// ---------------------------------------------------------------------------
inline void validate_discrete_oracle(const std::string& operation,
                                     const json& params, const std::string& expected_json) {
    json got;
    try {
        got = json::parse(expected_json);
    } catch (...) {
        throw ValidationError(operation + ": expected_json is not valid JSON");
    }
    if (!got.is_object()) throw ValidationError(operation + ": expected answer must be an object");

    if (operation == "discrete.combinations") {
        const unsigned long n = params.at("n").get<unsigned long>();
        const unsigned long k = params.at("k").get<unsigned long>();
        json want = {{"binomial", jbig(binom_mpz(n, k), "binomial")}};
        require_exact_object(got, want, operation);
        return;
    }
    if (operation == "discrete.permutations") {
        const unsigned long n = params.at("n").get<unsigned long>();
        const unsigned long r = params.at("r").get<unsigned long>();
        json want = {{"permutations", jbig(permutations_mpz(n, r), "permutations")}};
        require_exact_object(got, want, operation);
        return;
    }
    if (operation == "discrete.stirling") {
        const unsigned long n = params.at("n").get<unsigned long>();
        const unsigned long k = params.at("k").get<unsigned long>();
        const std::string kind = params.at("kind").get<std::string>();
        mpz_class v;
        if (kind == "first") v = stirling1_signed_mpz(n, k);
        else if (kind == "first_unsigned") v = stirling1_unsigned_mpz(n, k);
        else if (kind == "second") v = stirling2_mpz(n, k);
        else throw ValidationError(operation + ": unknown Stirling kind " + kind);
        require_exact_object(got, json{{"stirling", jbig(v, "stirling")}}, operation);
        return;
    }
    if (operation == "discrete.catalan") {
        const unsigned long n = params.at("n").get<unsigned long>();
        require_exact_object(got, json{{"catalan", jbig(catalan_mpz(n), "catalan")}}, operation);
        return;
    }
    if (operation == "discrete.partitions") {
        const unsigned long n = params.at("n").get<unsigned long>();
        const std::string task = params.value("task", "partitions");
        if (task == "derangements") {
            require_exact_object(got,
                                 json{{"derangements", jbig(derangements_mpz(n), "derangements")}},
                                 operation);
        } else if (task == "bell") {
            require_exact_object(got, json{{"bell", jbig(bell_mpz(n), "bell")}}, operation);
        } else if (task == "partitions") {
            require_exact_object(got, json{{"partitions", jbig(partition_mpz(n), "partitions")}},
                                 operation);
        } else {
            throw ValidationError(operation + ": unknown partitions task " + task);
        }
        return;
    }
    if (operation == "discrete.recurrence" ||
        operation == "discrete.generating_function") {
        const std::string task = params.value("task", "recurrence");
        if (operation == "discrete.generating_function" && task == "convolution") {
            const auto a = parse_csv_ll(params.at("seq"), "seq");
            const auto b = parse_csv_ll(params.at("seq2"), "seq2");
            const std::string skind = params.at("kind").get<std::string>();
            if (a.empty() || b.empty()) throw ValidationError(operation + ": empty sequence");
            std::vector<mpz_class> out(a.size() + b.size() - 1, 0);
            for (size_t i = 0; i < a.size(); ++i) {
                for (size_t j = 0; j < b.size(); ++j) {
                    mpz_class weight = 1;
                    if (skind == "egf") weight = binom_mpz(static_cast<unsigned long>(i + j),
                                                          static_cast<unsigned long>(i));
                    out[i + j] += weight * mpz_from_ll(a[i]) * mpz_from_ll(b[j]);
                }
            }
            json coeffs = json::array();
            for (const auto& v : out) coeffs.push_back(jbig(v, "convolution coefficient"));
            require_exact_object(got, json{{"coefficients", coeffs}}, operation);
        } else {
            const auto coeffs = parse_csv_ll(params.at("coeffs"), "coeffs");
            const auto initials = parse_csv_ll(params.at("initials"), "initials");
            const long long index = params.at("index").get<long long>();
            const mpz_class val = recurrence_mpz(coeffs, initials, index);
            require_exact_object(got, json{{"value", jbig(val, "recurrence value")}}, operation);
        }
        return;
    }
    if (operation == "discrete.crt") {
        const auto mods = parse_csv_ll(params.at("moduli"), "moduli");
        const auto rems = parse_csv_ll(params.at("residues"), "residues");
        long long x = 0, M = 0;
        crt_solve_ll(mods, rems, x, M);
        require_exact_object(got, json{{"x", x}, {"mod", M}}, operation);
        return;
    }
    if (operation == "discrete.modinv") {
        const long long a = params.at("a").get<long long>();
        const long long m = params.at("m").get<long long>();
        require_exact_object(got, json{{"inverse", mod_inverse_ll(a, m)}}, operation);
        return;
    }
    if (operation == "discrete.boolean_expression") {
        const std::string formula = params.at("formula").get<std::string>();
        std::vector<std::string> vars;
        for (const auto& v : params.at("vars")) vars.push_back(v.get<std::string>());
        const BoolTruth t = bool_truth(formula, vars);
        json outputs = json::array();
        for (int x : t.outputs) outputs.push_back(x);
        require_exact_object(got,
                             json{{"outputs", outputs},
                                  {"classification", t.classification},
                                  {"satisfiable", t.satisfiable}},
                             operation);
        return;
    }
    if (operation == "discrete.graph_paths") {
        const std::string task = params.at("task").get<std::string>();
        const int n = params.at("n").get<int>();
        const auto edges = parse_graph_edges(params.at("edges"));
        if (task == "shortest") {
            const int source = params.at("source").get<int>();
            const int sink = params.at("sink").get<int>();
            const ShortestPathResult sp = shortest_path_directed(n, edges, source, sink);
            json want = {{"reachable", sp.reachable},
                         {"path", vec_json(std::vector<long long>(sp.path.begin(), sp.path.end()))}};
            if (sp.reachable) want["distance"] = sp.distance;
            else want["distance"] = nullptr;
            require_exact_object(got, want, operation);
            if (sp.reachable) {
                if (sp.path.empty() || sp.path.front() != source || sp.path.back() != sink)
                    throw ValidationError(operation + ": path endpoints mismatch");
                long long sum = 0;
                for (size_t i = 0; i + 1 < sp.path.size(); ++i) {
                    long long best = kGraphInf;
                    for (const auto& e : edges)
                        if (e.u == sp.path[i] && e.v == sp.path[i + 1])
                            best = std::min(best, e.w);
                    if (best >= kGraphInf / 2)
                        throw ValidationError(operation + ": path edge missing");
                    sum += best;
                }
                if (sum != sp.distance)
                    throw ValidationError(operation + ": path weight does not match distance");
            }
            return;
        }
        if (task == "mst") {
            const MstResult mst = kruskal_mst(n, edges);
            require_exact_object(got,
                                 json{{"weight", mst.weight},
                                      {"edges", weighted_edges_json(mst.edges)}},
                                 operation);
            return;
        }
        if (task == "floyd") {
            const auto d = floyd_matrix(n, edges, true);
            require_exact_object(got, json{{"matrix", distance_matrix_json(d)}}, operation);
            return;
        }
        throw ValidationError(operation + ": unknown graph_paths task " + task);
    }
    if (operation == "discrete.graph_structure" ||
        operation == "discrete.graph_coloring" ||
        operation == "discrete.spanning_tree") {
        const int n = params.at("n").get<int>();
        const auto edges = parse_graph_edges(params.at("edges"));
        std::string task = params.value("task", "");
        if (operation == "discrete.graph_coloring") task = "chromatic";
        if (operation == "discrete.spanning_tree") task = "trees";
        json want;
        if (task == "connectivity" || task == "connected") {
            want = json{{"connected", connected_undirected(n, edges)}};
        } else if (task == "bipartite") {
            want = json{{"bipartite", bipartite_graph(n, edges)}};
        } else if (task == "eulerian") {
            want = json{{"eulerian", eulerian_circuit_graph(n, edges)}};
        } else if (task == "chromatic") {
            want = json{{"chromatic_number", chromatic_number_brute(n, edges)}};
        } else if (task == "trees") {
            want = json{{"spanning_trees", spanning_trees_count(n, edges)}};
        } else {
            throw ValidationError(operation + ": unknown graph task " + task);
        }
        require_exact_object(got, want, operation);
        return;
    }
    if (operation == "discrete.isprime") {
        const long long n = params.at("n").get<long long>();
        require_exact_object(got, json{{"is_prime", is_prime_ll(n)}}, operation);
        return;
    }
    if (operation == "discrete.factorization") {
        const long long n = params.at("n").get<long long>();
        const auto fac = factorize_ll(n);
        json factors = json::array();
        for (const auto& pe : fac) factors.push_back(json::array({pe.first, pe.second}));
        require_exact_object(got,
                             json{{"factors", factors},
                                  {"factorization", format_int_factorization(fac)}},
                             operation);
        return;
    }
    if (operation == "discrete.euler_phi") {
        const long long n = params.at("n").get<long long>();
        require_exact_object(got, json{{"totient", euler_phi_ll(n)}}, operation);
        return;
    }
    if (operation == "discrete.relation") {
        std::vector<std::vector<int>> mat;
        for (const auto& r : params.at("matrix")) {
            std::vector<int> row;
            for (const auto& v : r) row.push_back(v.get<int>());
            mat.push_back(row);
        }
        const RelationInfo info = relation_info(mat);
        json closure = json::array();
        for (const auto& r : info.closure) {
            json jr = json::array();
            for (int v : r) jr.push_back(v);
            closure.push_back(jr);
        }
        json want = {{"reflexive", info.reflexive},
                     {"symmetric", info.symmetric},
                     {"transitive", info.transitive},
                     {"antisymmetric", info.antisymmetric},
                     {"equivalence", info.equivalence},
                     {"partial_order", info.partial_order},
                     {"total_order", info.total_order},
                     {"classification", info.classification},
                     {"closure", closure}};
        require_exact_object(got, want, operation);
        return;
    }
    if (operation == "discrete.gcd") {
        const long long a = params.at("a").get<long long>();
        const long long b = params.at("b").get<long long>();
        require_exact_object(got, json{{"gcd", gcd_abs(a, b)}}, operation);
        return;
    }
    if (operation == "discrete.group_order") {
        const int n = params.at("n").get<int>();
        json orders = json::array();
        for (int k = 0; k < n; ++k) orders.push_back(element_order_additive_zn(n, k));
        require_exact_object(got,
                             json{{"order", n},
                                  {"element_orders", orders},
                                  {"abelian", true},
                                  {"cyclic", true}},
                             operation);
        return;
    }
    if (operation == "discrete.subgroup") {
        const int n = params.at("n").get<int>();
        int g = 1;
        if (params.contains("gens")) {
            if (params.at("gens").is_array() && !params.at("gens").empty())
                g = params.at("gens")[0].get<int>();
            else if (params.at("gens").is_number())
                g = params.at("gens").get<int>();
            else if (params.at("gens").is_string())
                g = std::stoi(params.at("gens").get<std::string>());
        } else if (params.contains("g")) {
            g = params.at("g").get<int>();
        }
        const std::vector<int> elems = subgroup_of_zn(n, g);
        std::vector<long long> ev(elems.begin(), elems.end());
        require_exact_object(got,
                             json{{"subgroup", vec_json(ev)},
                                  {"order", static_cast<long long>(elems.size())},
                                  {"index", static_cast<long long>(n / elems.size())}},
                             operation);
        return;
    }
    if (operation == "discrete.permutation_group") {
        const auto perm = json_ll_vec(params.at("perm"));
        std::vector<int> pv(perm.begin(), perm.end());
        const PermInfo info = permutation_info(pv);
        require_exact_object(got,
                             json{{"order", info.order},
                                  {"cycles", info.cycles},
                                  {"parity", info.parity},
                                  {"cycle_text", info.cycle_text}},
                             operation);
        return;
    }
    if (operation == "discrete.mobius") {
        const long long n = params.at("n").get<long long>();
        require_exact_object(got, json{{"mobius", mobius_ll(n)}}, operation);
        return;
    }
    if (operation == "discrete.modular_power") {
        const std::string task = params.at("task").get<std::string>();
        if (task == "fermat_wilson") {
            const long long a = params.at("a").get<long long>();
            const long long p = params.at("p").get<long long>();
            const long long reduced = ((a % p) + p) % p;
            const long long fermat = mod_pow_ll(reduced, p - 1, p);
            long long fact = 1 % p;
            for (long long k = 2; k < p; ++k)
                fact = static_cast<long long>((static_cast<__int128>(fact) * k) % p);
            require_exact_object(got,
                                 json{{"fermat", fermat},
                                      {"wilson_minus_one", fact == p - 1},
                                      {"p", p},
                                      {"a", reduced}},
                                 operation);
        } else if (task == "euler_congruence") {
            const long long a = params.at("a").get<long long>();
            const long long m = params.at("m").get<long long>();
            const long long phi = euler_phi_ll(m);
            require_exact_object(got,
                                 json{{"a", a},
                                      {"mod", m},
                                      {"totient", phi},
                                      {"congruence_residue", mod_pow_ll(a, phi, m)}},
                                 operation);
        } else {
            throw ValidationError(operation + ": unknown modular_power task " + task);
        }
        return;
    }
    if (operation == "discrete.quadratic_residues") {
        const std::string task = params.at("task").get<std::string>();
        if (task == "quadratic_residue") {
            const long long a = params.at("a").get<long long>();
            const long long p = params.at("p").get<long long>();
            const long long reduced = ((a % p) + p) % p;
            require_exact_object(got,
                                 json{{"legendre", legendre_ll(a, p)},
                                      {"a", reduced},
                                      {"p", p}},
                                 operation);
        } else if (task == "jacobi") {
            const long long a = params.at("a").get<long long>();
            const long long n = params.at("n").get<long long>();
            require_exact_object(got,
                                 json{{"jacobi", jacobi_ll(a, n)}, {"a", a}, {"n", n}},
                                 operation);
        } else {
            throw ValidationError(operation + ": unknown quadratic task " + task);
        }
        return;
    }
    if (operation == "discrete.primitive_root") {
        const long long p = params.at("p").get<long long>();
        require_exact_object(got,
                             json{{"primitive_root", primitive_root_ll(p)}, {"p", p}},
                             operation);
        return;
    }
    if (operation == "discrete.diophantine") {
        const std::string task = params.at("task").get<std::string>();
        if (task == "linear") {
            const long long a = params.at("a").get<long long>();
            const long long b = params.at("b").get<long long>();
            const long long c = params.at("c").get<long long>();
            const long long g = gcd_abs(a, b);
            require_exact_object(got,
                                 json{{"gcd", g}, {"solvable", c % g == 0}},
                                 operation);
        } else if (task == "pell") {
            const long long D = params.at("D").get<long long>();
            const int count = params.at("count").get<int>();
            std::vector<std::pair<long long, long long>> pairs;
            if (!pell_solutions_ll(D, count, pairs))
                throw ValidationError(operation + ": Pell reference overflow");
            json sols = json::array();
            for (const auto& xy : pairs)
                sols.push_back(json{{"x", xy.first}, {"y", xy.second}});
            require_exact_object(got,
                                 json{{"D", D}, {"count", count}, {"solutions", sols}},
                                 operation);
        } else {
            throw ValidationError(operation + ": unknown diophantine task " + task);
        }
        return;
    }
    if (operation == "discrete.polynomial_factorization") {
        const long long p = params.at("p").get<long long>();
        const std::string poly = params.at("poly").get<std::string>();
        const PolyFactorInfo info = factor_poly_mod(poly, p);
        require_exact_object(got,
                             json{{"poly", format_mod_poly(info.original, p)},
                                  {"factorization", info.factorization},
                                  {"mod", p}},
                             operation);
        return;
    }
    if (operation == "discrete.set_operations") {
        const std::string op = params.at("operation").get<std::string>();
        std::vector<long long> A, B;
        if (params.contains("sets") && params.at("sets").is_array() &&
            params.at("sets").size() >= 2) {
            A = json_ll_vec(params.at("sets")[0]);
            B = json_ll_vec(params.at("sets")[1]);
        } else {
            A = json_ll_vec(params.at("A"));
            B = json_ll_vec(params.at("B"));
        }
        require_exact_object(got, set_operations_expected(op, A, B), operation);
        return;
    }

    throw ValidationError("discrete validator does not recognize operation " + operation);
}

inline void emit_discrete_case(const std::string& capability,
                               const std::string& operation,
                               const json& params,
                               const json& expected,
                               const std::string& input_text,
                               const std::string& validation_method) {
    const std::string expected_json = expected.dump();
    auto fn = [operation, params, expected_json, validation_method]() -> Outcome {
        validate_discrete_oracle(operation, params, expected_json);
        return {expected_json, validation_method + "; independent discrete consistency checks passed"};
    };
    auto contract_fn = [capability, operation, params, expected_json]() -> harness::ProblemContract {
        auto req = harness::topic_problem(operation, params);
        return harness::make_problem_contract(capability, req, expected_json, "fields", 0.0, 0.0);
    };
    harness::TestCase tc;
    tc.domain = "discrete";
    tc.input = input_text;
    tc.expected = expected_json;
    tc.validation_method = validation_method;
    tc.fn = std::move(fn);
    tc.contract_fn = std::move(contract_fn);
    harness::emit_materialized(std::move(tc));
}

} // namespace dsc
