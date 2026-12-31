// SPDX-License-Identifier: GPL-3.0-or-later
// Boolean, graph, relation, group, and permutation helpers (split from deps).
#pragma once

#include "discrete_base.hpp"

namespace dsc {
// ---------------------------------------------------------------------------
// Propositional/boolean formulas
// ---------------------------------------------------------------------------
struct BoolParser {
    const std::string& s;
    const std::map<char, int>& env;
    size_t pos = 0;
    BoolParser(const std::string& text, const std::map<char, int>& e) : s(text), env(e) {}
    void skip() {
        while (pos < s.size() &&
               std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
    }
    int parseExpr() {
        int v = parseTerm();
        for (;;) {
            skip();
            if (pos < s.size() && (s[pos] == '|' || s[pos] == '^')) {
                const char op = s[pos++];
                const int r = parseTerm();
                v = op == '|' ? (v | r) : (v ^ r);
            } else {
                break;
            }
        }
        return v & 1;
    }
    int parseTerm() {
        int v = parseUnary();
        for (;;) {
            skip();
            if (pos < s.size() && s[pos] == '&') {
                ++pos;
                v = v & parseUnary();
            } else {
                break;
            }
        }
        return v & 1;
    }
    int parseUnary() {
        skip();
        if (pos < s.size() && s[pos] == '!') {
            ++pos;
            return parseUnary() ? 0 : 1;
        }
        if (pos < s.size() && s[pos] == '(') {
            ++pos;
            const int v = parseExpr();
            skip();
            if (pos < s.size() && s[pos] == ')') ++pos;
            else throw ValidationError("boolean formula missing ')'");
            return v;
        }
        skip();
        if (pos < s.size() && std::isalpha(static_cast<unsigned char>(s[pos]))) {
            const char name = s[pos++];
            auto it = env.find(name);
            return it == env.end() ? 0 : (it->second ? 1 : 0);
        }
        throw ValidationError("boolean formula parse error near position " + std::to_string(pos));
    }
};

inline int eval_bool_formula(const std::string& formula, const std::map<char, int>& env) {
    BoolParser parser(formula, env);
    const int value = parser.parseExpr();
    parser.skip();
    if (parser.pos != formula.size())
        throw ValidationError("boolean formula has trailing tokens: " + formula);
    return value;
}

struct BoolTruth {
    std::vector<int> outputs;
    std::string classification;
    bool satisfiable = false;
};

inline BoolTruth bool_truth(const std::string& formula, const std::vector<std::string>& vars) {
    if (vars.empty()) throw ValidationError("boolean truth table requires variables");
    const int nv = static_cast<int>(vars.size());
    if (nv > 12) throw ValidationError("boolean truth table variable count exceeds limit");
    std::vector<char> names;
    for (const auto& v : vars) {
        if (v.empty()) throw ValidationError("empty boolean variable name");
        names.push_back(v[0]);
    }
    BoolTruth out;
    for (int mask = 0; mask < (1 << nv); ++mask) {
        std::map<char, int> env;
        for (int i = 0; i < nv; ++i) {
            const int val = (mask >> (nv - 1 - i)) & 1;
            env[names[static_cast<size_t>(i)]] = val;
        }
        out.outputs.push_back(eval_bool_formula(formula, env));
    }
    bool any_true = false, any_false = false;
    for (int v : out.outputs) {
        if (v) any_true = true;
        else any_false = true;
    }
    out.classification = !any_true ? "contradiction"
                         : !any_false ? "tautology"
                                      : "satisfiable";
    out.satisfiable = any_true;
    return out;
}

// ---------------------------------------------------------------------------
// Graph algorithms
// ---------------------------------------------------------------------------
struct GEdge {
    int u = 0;
    int v = 0;
    long long w = 1;
};

inline constexpr long long kGraphInf = (1LL << 60);

inline std::vector<GEdge> parse_graph_edges(const json& j) {
    if (!j.is_array()) throw ValidationError("graph edges must be an array");
    std::vector<GEdge> edges;
    for (const auto& e : j) {
        if (e.is_array() && e.size() >= 2) {
            GEdge g;
            g.u = e[0].get<int>();
            g.v = e[1].get<int>();
            g.w = e.size() >= 3 ? e[2].get<long long>() : 1;
            edges.push_back(g);
        } else if (e.is_object()) {
            GEdge g;
            g.u = e.at("u").get<int>();
            g.v = e.at("v").get<int>();
            g.w = e.contains("w") ? e.at("w").get<long long>() : 1;
            edges.push_back(g);
        } else {
            throw ValidationError("malformed graph edge");
        }
    }
    return edges;
}

inline std::vector<std::vector<long long>> floyd_matrix(
    int n, const std::vector<GEdge>& edges, bool directed) {
    if (n < 0 || n > 128) throw ValidationError("invalid graph n");
    std::vector<std::vector<long long>> d(n, std::vector<long long>(n, kGraphInf));
    for (int i = 0; i < n; ++i) d[i][i] = 0;
    for (const auto& e : edges) {
        if (e.u < 0 || e.u >= n || e.v < 0 || e.v >= n)
            throw ValidationError("graph edge endpoint out of range");
        d[e.u][e.v] = std::min(d[e.u][e.v], e.w);
        if (!directed) d[e.v][e.u] = std::min(d[e.v][e.u], e.w);
    }
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (d[i][k] < kGraphInf / 2 && d[k][j] < kGraphInf / 2 &&
                    d[i][j] > d[i][k] + d[k][j])
                    d[i][j] = d[i][k] + d[k][j];
    return d;
}

struct DSU {
    std::vector<int> p;
    explicit DSU(int n) : p(static_cast<size_t>(n)) {
        std::iota(p.begin(), p.end(), 0);
    }
    int find(int x) { return p[static_cast<size_t>(x)] == x ? x : p[static_cast<size_t>(x)] = find(p[static_cast<size_t>(x)]); }
    bool unite(int a, int b) {
        a = find(a);
        b = find(b);
        if (a == b) return false;
        p[static_cast<size_t>(a)] = b;
        return true;
    }
};

struct MstResult {
    long long weight = 0;
    std::vector<GEdge> edges;
};

inline MstResult kruskal_mst(int n, std::vector<GEdge> edges) {
    if (n < 0) throw ValidationError("invalid graph n");
    for (const auto& e : edges)
        if (e.u < 0 || e.u >= n || e.v < 0 || e.v >= n)
            throw ValidationError("MST edge endpoint out of range");
    std::sort(edges.begin(), edges.end(), [](const GEdge& a, const GEdge& b) {
        if (a.w != b.w) return a.w < b.w;
        if (a.u != b.u) return a.u < b.u;
        return a.v < b.v;
    });
    DSU dsu(n);
    MstResult out;
    for (const auto& e : edges) {
        if (dsu.unite(e.u, e.v)) {
            out.weight += e.w;
            out.edges.push_back(e);
        }
    }
    return out;
}

inline bool connected_undirected(int n, const std::vector<GEdge>& edges) {
    if (n <= 1) return true;
    std::vector<std::vector<int>> adj(static_cast<size_t>(n));
    for (const auto& e : edges) {
        if (e.u < 0 || e.u >= n || e.v < 0 || e.v >= n)
            throw ValidationError("graph edge endpoint out of range");
        adj[static_cast<size_t>(e.u)].push_back(e.v);
        adj[static_cast<size_t>(e.v)].push_back(e.u);
    }
    std::vector<int> seen(static_cast<size_t>(n), 0), stack{0};
    seen[0] = 1;
    int count = 1;
    while (!stack.empty()) {
        const int u = stack.back();
        stack.pop_back();
        for (int v : adj[static_cast<size_t>(u)]) {
            if (!seen[static_cast<size_t>(v)]) {
                seen[static_cast<size_t>(v)] = 1;
                ++count;
                stack.push_back(v);
            }
        }
    }
    return count == n;
}

inline bool bipartite_graph(int n, const std::vector<GEdge>& edges) {
    std::vector<std::vector<int>> adj(static_cast<size_t>(std::max(n, 0)));
    for (const auto& e : edges) {
        if (e.u < 0 || e.u >= n || e.v < 0 || e.v >= n)
            throw ValidationError("graph edge endpoint out of range");
        adj[static_cast<size_t>(e.u)].push_back(e.v);
        adj[static_cast<size_t>(e.v)].push_back(e.u);
    }
    std::vector<int> color(static_cast<size_t>(std::max(n, 0)), -1);
    for (int s = 0; s < n; ++s) {
        if (color[static_cast<size_t>(s)] != -1) continue;
        color[static_cast<size_t>(s)] = 0;
        std::vector<int> q{ s };
        for (size_t h = 0; h < q.size(); ++h) {
            const int u = q[h];
            for (int v : adj[static_cast<size_t>(u)]) {
                if (color[static_cast<size_t>(v)] == -1) {
                    color[static_cast<size_t>(v)] = 1 - color[static_cast<size_t>(u)];
                    q.push_back(v);
                } else if (color[static_cast<size_t>(v)] == color[static_cast<size_t>(u)]) {
                    return false;
                }
            }
        }
    }
    return true;
}

inline bool eulerian_circuit_graph(int n, const std::vector<GEdge>& edges) {
    if (edges.empty()) return true;
    std::vector<int> deg(static_cast<size_t>(n), 0);
    std::vector<char> has(static_cast<size_t>(n), 0);
    for (const auto& e : edges) {
        if (e.u < 0 || e.u >= n || e.v < 0 || e.v >= n)
            throw ValidationError("graph edge endpoint out of range");
        ++deg[static_cast<size_t>(e.u)];
        ++deg[static_cast<size_t>(e.v)];
        has[static_cast<size_t>(e.u)] = has[static_cast<size_t>(e.v)] = 1;
    }
    int start = -1;
    for (int i = 0; i < n; ++i) {
        if (has[static_cast<size_t>(i)]) { start = i; break; }
    }
    if (start < 0) return false;
    std::vector<int> seen(static_cast<size_t>(n), 0), q{ start };
    seen[static_cast<size_t>(start)] = 1;
    for (size_t h = 0; h < q.size(); ++h) {
        const int u = q[h];
        for (const auto& e : edges) {
            int v = -1;
            if (e.u == u) v = e.v;
            else if (e.v == u) v = e.u;
            if (v >= 0 && !seen[static_cast<size_t>(v)]) {
                seen[static_cast<size_t>(v)] = 1;
                q.push_back(v);
            }
        }
    }
    for (int i = 0; i < n; ++i) {
        if (has[static_cast<size_t>(i)] && !seen[static_cast<size_t>(i)]) return false;
        if (deg[static_cast<size_t>(i)] % 2 != 0) return false;
    }
    return true;
}

inline int chromatic_number_brute(int n, const std::vector<GEdge>& edges) {
    if (n <= 0) return 0;
    if (n > 12) throw ValidationError("chromatic brute force n too large");
    std::vector<std::vector<char>> adj(static_cast<size_t>(n),
                                       std::vector<char>(static_cast<size_t>(n), 0));
    for (const auto& e : edges) {
        if (e.u < 0 || e.u >= n || e.v < 0 || e.v >= n)
            throw ValidationError("graph edge endpoint out of range");
        if (e.u != e.v) {
            adj[static_cast<size_t>(e.u)][static_cast<size_t>(e.v)] = 1;
            adj[static_cast<size_t>(e.v)][static_cast<size_t>(e.u)] = 1;
        }
    }
    for (int k = 1; k <= n; ++k) {
        std::vector<int> color(static_cast<size_t>(n), -1);
        std::function<bool(int)> rec = [&](int v) -> bool {
            if (v == n) return true;
            for (int c = 0; c < k; ++c) {
                bool ok = true;
                for (int u = 0; u < n; ++u) {
                    if (adj[static_cast<size_t>(v)][static_cast<size_t>(u)] &&
                        color[static_cast<size_t>(u)] == c) {
                        ok = false;
                        break;
                    }
                }
                if (!ok) continue;
                color[static_cast<size_t>(v)] = c;
                if (rec(v + 1)) return true;
                color[static_cast<size_t>(v)] = -1;
            }
            return false;
        };
        if (rec(0)) return k;
    }
    return n;
}

inline mpz_class bareiss_det_mpz(std::vector<std::vector<long long>> a) {
    const int n = static_cast<int>(a.size());
    if (n == 0) return 1;
    std::vector<std::vector<mpz_class>> m(static_cast<size_t>(n),
                                          std::vector<mpz_class>(static_cast<size_t>(n)));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            m[static_cast<size_t>(i)][static_cast<size_t>(j)] =
                mpz_from_ll(a[static_cast<size_t>(i)][static_cast<size_t>(j)]);
    mpz_class prev = 1;
    int sign = 1;
    for (int k = 0; k < n - 1; ++k) {
        int piv = k;
        while (piv < n && m[static_cast<size_t>(piv)][static_cast<size_t>(k)] == 0) ++piv;
        if (piv == n) return 0;
        if (piv != k) {
            std::swap(m[static_cast<size_t>(piv)], m[static_cast<size_t>(k)]);
            sign = -sign;
        }
        for (int i = k + 1; i < n; ++i) {
            for (int j = k + 1; j < n; ++j) {
                m[static_cast<size_t>(i)][static_cast<size_t>(j)] =
                    (m[static_cast<size_t>(i)][static_cast<size_t>(j)] * m[static_cast<size_t>(k)][static_cast<size_t>(k)] -
                     m[static_cast<size_t>(i)][static_cast<size_t>(k)] * m[static_cast<size_t>(k)][static_cast<size_t>(j)]) / prev;
            }
            m[static_cast<size_t>(i)][static_cast<size_t>(k)] = 0;
        }
        prev = m[static_cast<size_t>(k)][static_cast<size_t>(k)];
    }
    mpz_class det = m[static_cast<size_t>(n - 1)][static_cast<size_t>(n - 1)];
    if (sign < 0) det = -det;
    return det;
}

inline long long spanning_trees_count(int n, const std::vector<GEdge>& edges) {
    if (n <= 1) return 1;
    if (n > 64) throw ValidationError("spanning tree n too large");
    std::vector<std::vector<long long>> lap(static_cast<size_t>(n),
                                            std::vector<long long>(static_cast<size_t>(n), 0));
    for (const auto& e : edges) {
        if (e.u < 0 || e.u >= n || e.v < 0 || e.v >= n)
            throw ValidationError("graph edge endpoint out of range");
        if (e.u == e.v) continue;
        ++lap[static_cast<size_t>(e.u)][static_cast<size_t>(e.u)];
        ++lap[static_cast<size_t>(e.v)][static_cast<size_t>(e.v)];
        --lap[static_cast<size_t>(e.u)][static_cast<size_t>(e.v)];
        --lap[static_cast<size_t>(e.v)][static_cast<size_t>(e.u)];
    }
    std::vector<std::vector<long long>> minor(static_cast<size_t>(n - 1),
                                              std::vector<long long>(static_cast<size_t>(n - 1)));
    for (int i = 0; i < n - 1; ++i)
        for (int j = 0; j < n - 1; ++j)
            minor[static_cast<size_t>(i)][static_cast<size_t>(j)] = lap[static_cast<size_t>(i)][static_cast<size_t>(j)];
    return mpz_to_ll(bareiss_det_mpz(minor), "spanning trees");
}

// ---------------------------------------------------------------------------
// Binary relations
// ---------------------------------------------------------------------------
struct RelationInfo {
    bool reflexive = true;
    bool symmetric = true;
    bool transitive = true;
    bool antisymmetric = true;
    bool equivalence = false;
    bool partial_order = false;
    bool total_order = false;
    std::string classification;
    std::vector<std::vector<int>> closure;
};

inline RelationInfo relation_info(const std::vector<std::vector<int>>& mat) {
    const int n = static_cast<int>(mat.size());
    for (const auto& row : mat)
        if (static_cast<int>(row.size()) != n)
            throw ValidationError("relation matrix must be square");
    RelationInfo out;
    for (int i = 0; i < n; ++i) {
        if (!mat[static_cast<size_t>(i)][static_cast<size_t>(i)]) out.reflexive = false;
        for (int j = 0; j < n; ++j) {
            if (mat[static_cast<size_t>(i)][static_cast<size_t>(j)] !=
                mat[static_cast<size_t>(j)][static_cast<size_t>(i)]) out.symmetric = false;
            if (i != j && mat[static_cast<size_t>(i)][static_cast<size_t>(j)] &&
                mat[static_cast<size_t>(j)][static_cast<size_t>(i)]) out.antisymmetric = false;
            for (int k = 0; k < n; ++k) {
                if (mat[static_cast<size_t>(i)][static_cast<size_t>(j)] &&
                    mat[static_cast<size_t>(j)][static_cast<size_t>(k)] &&
                    !mat[static_cast<size_t>(i)][static_cast<size_t>(k)])
                    out.transitive = false;
            }
        }
    }
    out.closure = mat;
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (out.closure[static_cast<size_t>(i)][static_cast<size_t>(k)] &&
                    out.closure[static_cast<size_t>(k)][static_cast<size_t>(j)])
                    out.closure[static_cast<size_t>(i)][static_cast<size_t>(j)] = 1;
    out.equivalence = out.reflexive && out.symmetric && out.transitive;
    out.partial_order = out.reflexive && out.antisymmetric && out.transitive;
    out.total_order = out.partial_order;
    if (out.total_order) {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (!mat[static_cast<size_t>(i)][static_cast<size_t>(j)] &&
                    !mat[static_cast<size_t>(j)][static_cast<size_t>(i)])
                    out.total_order = false;
    }
    out.classification = out.equivalence ? "equivalence relation"
                         : out.partial_order ? (out.total_order ? "total order" : "partial order")
                                             : "not an equivalence relation or a partial order";
    return out;
}

// ---------------------------------------------------------------------------
// Groups and permutations
// ---------------------------------------------------------------------------
inline long long element_order_additive_zn(int n, int k) {
    if (n <= 0) throw ValidationError("group order must be positive");
    const int g = std::gcd(k, n);
    return n / (g == 0 ? n : g);
}

inline std::vector<int> subgroup_of_zn(int n, int g) {
    if (n <= 0) throw ValidationError("group order must be positive");
    const int d = std::gcd(g, n);
    std::vector<int> out;
    for (int x = 0; x < n; ++x)
        if (x % d == 0) out.push_back(x);
    return out;
}

inline std::string permutation_cycle_text(const std::vector<int>& perm) {
    const int n = static_cast<int>(perm.size());
    std::vector<char> vis(static_cast<size_t>(n), 0);
    std::string text;
    for (int s = 0; s < n; ++s) {
        if (vis[static_cast<size_t>(s)]) continue;
        if (perm[static_cast<size_t>(s)] == s) {
            vis[static_cast<size_t>(s)] = 1;
            continue;
        }
        if (!text.empty()) text += " ";
        text += "(";
        bool first = true;
        int x = s;
        while (!vis[static_cast<size_t>(x)]) {
            vis[static_cast<size_t>(x)] = 1;
            if (!first) text += " ";
            text += std::to_string(x + 1);
            first = false;
            x = perm[static_cast<size_t>(x)];
        }
        text += ")";
    }
    return text.empty() ? "()" : text;
}

struct PermInfo {
    int order = 1;
    int cycles = 0;
    std::string parity;
    std::string cycle_text;
};

inline PermInfo permutation_info(const std::vector<int>& perm) {
    const int n = static_cast<int>(perm.size());
    std::vector<char> seen(static_cast<size_t>(n), 0);
    int cycles = 0;
    long long ord = 1;
    for (int i = 0; i < n; ++i) {
        if (perm[static_cast<size_t>(i)] < 0 || perm[static_cast<size_t>(i)] >= n)
            throw ValidationError("permutation entry out of range");
        if (seen[static_cast<size_t>(i)]) continue;
        ++cycles;
        int len = 0;
        int x = i;
        while (!seen[static_cast<size_t>(x)]) {
            seen[static_cast<size_t>(x)] = 1;
            x = perm[static_cast<size_t>(x)];
            ++len;
        }
        ord = std::lcm(ord, static_cast<long long>(len));
    }
    std::vector<char> seen2(static_cast<size_t>(n), 0);
    for (int i = 0; i < n; ++i) {
        if (seen2[static_cast<size_t>(i)]) continue;
        int x = i;
        while (!seen2[static_cast<size_t>(x)]) {
            seen2[static_cast<size_t>(x)] = 1;
            x = perm[static_cast<size_t>(x)];
        }
    }
    PermInfo out;
    out.order = static_cast<int>(ord);
    out.cycles = cycles;
    out.parity = ((n - cycles) % 2 == 0) ? "even" : "odd";
    out.cycle_text = permutation_cycle_text(perm);
    return out;
}

} // namespace dsc
