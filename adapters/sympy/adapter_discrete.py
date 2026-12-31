#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy/stdlib handlers for the discrete mathematics domain."""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403


def _csv_ints(v):
    if isinstance(v, list):
        return [int(x) for x in v]
    return [int(x.strip()) for x in str(v).split(",") if x.strip()]


def _partitions_task(p):
    task = str(p.get("task", "partitions"))
    n = int(p["n"])
    if task == "derangements":
        if n == 0:
            val = 1
        elif n == 1:
            val = 0
        else:
            a, b = 1, 0
            for i in range(2, n + 1):
                a, b = b, (i - 1) * (a + b)
            val = b
        return fields_response({"derangements": val})
    if task == "bell":
        # Bell triangle
        row = [1]
        for _ in range(n):
            new = [row[-1]]
            for x in row:
                new.append(new[-1] + x)
            row = new
        return fields_response({"bell": row[0]})
    if task == "partitions":
        dp = [0] * (n + 1)
        dp[0] = 1
        for k in range(1, n + 1):
            for s in range(k, n + 1):
                dp[s] += dp[s - k]
        return fields_response({"partitions": dp[n]})
    raise NotSupported(f"unknown partitions task {task}")


def _stirling(p):
    n, k = int(p["n"]), int(p["k"])
    kind = str(p.get("kind", "second"))
    if k < 0 or k > n:
        return 0
    if kind == "second":
        row = [0] * (k + 1)
        row[0] = 1
        for i in range(1, n + 1):
            nxt = [0] * (k + 1)
            for j in range(1, min(i, k) + 1):
                nxt[j] = row[j - 1] + j * row[j]
            row = nxt
        return row[k]
    if kind == "first_unsigned":
        row = [0] * (k + 1)
        row[0] = 1
        for i in range(1, n + 1):
            nxt = [0] * (k + 1)
            for j in range(1, min(i, k) + 1):
                nxt[j] = row[j - 1] + (i - 1) * row[j]
            row = nxt
        return row[k]
    if kind == "first":
        row = [0] * (k + 1)
        row[0] = 1
        for i in range(1, n + 1):
            nxt = [0] * (k + 1)
            for j in range(1, min(i, k) + 1):
                nxt[j] = row[j - 1] - (i - 1) * row[j]
            row = nxt
        return row[k]
    raise NotSupported(f"unknown Stirling kind {kind}")


def _bool_parser(formula, env):
    pos = [0]

    def skip():
        while pos[0] < len(formula) and formula[pos[0]].isspace():
            pos[0] += 1

    def parse_expr():
        v = parse_term()
        while True:
            skip()
            if pos[0] < len(formula) and formula[pos[0]] in "|^":
                op = formula[pos[0]]
                pos[0] += 1
                r = parse_term()
                v = (v | r) if op == "|" else (v ^ r)
            else:
                break
        return v & 1

    def parse_term():
        v = parse_unary()
        while True:
            skip()
            if pos[0] < len(formula) and formula[pos[0]] == "&":
                pos[0] += 1
                v = v & parse_unary()
            else:
                break
        return v & 1

    def parse_unary():
        skip()
        if pos[0] < len(formula) and formula[pos[0]] == "!":
            pos[0] += 1
            return 0 if parse_unary() else 1
        if pos[0] < len(formula) and formula[pos[0]] == "(":
            pos[0] += 1
            v = parse_expr()
            skip()
            if pos[0] < len(formula) and formula[pos[0]] == ")":
                pos[0] += 1
            else:
                raise NotSupported("boolean formula missing ')'")
            return v
        skip()
        if pos[0] < len(formula) and formula[pos[0]].isalpha():
            name = formula[pos[0]]
            pos[0] += 1
            return 1 if env.get(name, 0) else 0
        raise NotSupported("boolean formula parse error")

    val = parse_expr()
    skip()
    if pos[0] != len(formula):
        raise NotSupported("boolean formula trailing tokens")
    return val


def h_discrete_boolean(p):
    formula = str(p["formula"])
    names = [str(v)[0] for v in p["vars"]]
    outputs = []
    for mask in range(1 << len(names)):
        env = {names[i]: (mask >> (len(names) - 1 - i)) & 1 for i in range(len(names))}
        outputs.append(_bool_parser(formula, env))
    any_true = any(outputs)
    any_false = any(not v for v in outputs)
    classification = ("contradiction" if not any_true
                      else "tautology" if not any_false else "satisfiable")
    return fields_response({"outputs": outputs, "classification": classification,
                            "satisfiable": any_true})


# ---------------------------------------------------------------------------
# Graphs
# ---------------------------------------------------------------------------

def _parse_edges(edges):
    out = []
    for e in edges or []:
        if isinstance(e, (list, tuple)):
            u, v = int(e[0]), int(e[1])
            w = int(e[2]) if len(e) >= 3 else 1
        else:
            u, v = int(e["u"]), int(e["v"])
            w = int(e.get("w", 1))
        out.append((u, v, w))
    return out


def _floyd(n, edges, directed=True):
    INF = 1 << 60
    d = [[INF] * n for _ in range(n)]
    for i in range(n):
        d[i][i] = 0
    for u, v, w in edges:
        if w < d[u][v]:
            d[u][v] = w
        if not directed and w < d[v][u]:
            d[v][u] = w
    for k in range(n):
        for i in range(n):
            if d[i][k] >= INF // 2:
                continue
            dik = d[i][k]
            for j in range(n):
                if d[k][j] < INF // 2 and d[i][j] > dik + d[k][j]:
                    d[i][j] = dik + d[k][j]
    return d


def _shortest_path(n, edges, source, sink):
    INF = 1 << 60
    d = _floyd(n, edges, True)
    if d[source][sink] >= INF // 2:
        return {"reachable": False, "path": [], "distance": None}
    path = [source]
    cur = source
    guard = 0
    while cur != sink and guard <= n + 1:
        guard += 1
        need = d[cur][sink]
        nxt = -1
        for v in range(n):
            if v == cur:
                continue
            direct = INF
            for u, wv, w in edges:
                if u == cur and wv == v and w < direct:
                    direct = w
            if direct >= INF // 2 or d[v][sink] >= INF // 2:
                continue
            if direct + d[v][sink] == need:
                nxt = v
                break
        if nxt < 0:
            raise NotSupported("shortest path reconstruction failed")
        path.append(nxt)
        cur = nxt
    return {"reachable": True, "path": path, "distance": d[source][sink]}


def _mst(n, edges):
    edges = sorted(edges, key=lambda e: (e[2], e[0], e[1]))
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    total, chosen = 0, []
    for u, v, w in edges:
        ru, rv = find(u), find(v)
        if ru != rv:
            parent[ru] = rv
            total += w
            chosen.append([u, v, w])
    return {"weight": total, "edges": chosen}


def _connected(n, edges):
    if n <= 1:
        return True
    adj = [[] for _ in range(n)]
    for u, v, _ in edges:
        adj[u].append(v)
        adj[v].append(u)
    seen = [False] * n
    seen[0] = True
    stack = [0]
    count = 1
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if not seen[v]:
                seen[v] = True
                count += 1
                stack.append(v)
    return count == n


def _bipartite(n, edges):
    adj = [[] for _ in range(n)]
    for u, v, _ in edges:
        adj[u].append(v)
        adj[v].append(u)
    color = [-1] * n
    for s in range(n):
        if color[s] != -1:
            continue
        color[s] = 0
        q = [s]
        head = 0
        while head < len(q):
            u = q[head]
            head += 1
            for v in adj[u]:
                if color[v] == -1:
                    color[v] = 1 - color[u]
                    q.append(v)
                elif color[v] == color[u]:
                    return False
    return True


def _eulerian(n, edges):
    if not edges:
        return True
    deg = [0] * n
    has = [False] * n
    for u, v, _ in edges:
        deg[u] += 1
        deg[v] += 1
        has[u] = has[v] = True
    start = next((i for i in range(n) if has[i]), -1)
    if start < 0:
        return False
    seen = [False] * n
    q = [start]
    seen[start] = True
    head = 0
    while head < len(q):
        u = q[head]
        head += 1
        for a, b, _ in edges:
            v = b if a == u else (a if b == u else -1)
            if v >= 0 and not seen[v]:
                seen[v] = True
                q.append(v)
    for i in range(n):
        if has[i] and not seen[i]:
            return False
        if deg[i] % 2:
            return False
    return True


def _chromatic(n, edges):
    if n <= 0:
        return 0
    adj = [[False] * n for _ in range(n)]
    for u, v, _ in edges:
        if u != v:
            adj[u][v] = adj[v][u] = True
    for k in range(1, n + 1):
        color = [-1] * n

        def rec(v):
            if v == n:
                return True
            for c in range(k):
                if any(adj[v][u] and color[u] == c for u in range(n)):
                    continue
                color[v] = c
                if rec(v + 1):
                    return True
                color[v] = -1
            return False

        if rec(0):
            return k
    return n


def _spanning_trees(n, edges):
    if n <= 1:
        return 1
    lap = [[0] * n for _ in range(n)]
    for u, v, _ in edges:
        if u == v:
            continue
        lap[u][u] += 1
        lap[v][v] += 1
        lap[u][v] -= 1
        lap[v][u] -= 1
    minor = [row[:n - 1] for row in lap[:n - 1]]
    return sp.Matrix(minor).det()


def _graph_paths(p):
    task = str(p["task"])
    n = int(p["n"])
    edges = _parse_edges(p["edges"])
    if task == "shortest":
        return fields_response(_shortest_path(n, edges, int(p["source"]), int(p["sink"])))
    if task == "mst":
        return fields_response(_mst(n, edges))
    if task == "floyd":
        d = _floyd(n, edges, True)
        return fields_response({"matrix": [["INF" if x >= (1 << 59) else x for x in row] for row in d]})
    raise NotSupported(f"unknown graph_paths task {task}")


def _graph_structure(p):
    task = str(p["task"])
    n = int(p["n"])
    edges = _parse_edges(p["edges"])
    if task == "connectivity":
        return fields_response({"connected": _connected(n, edges)})
    if task == "bipartite":
        return fields_response({"bipartite": _bipartite(n, edges)})
    if task == "eulerian":
        return fields_response({"eulerian": _eulerian(n, edges)})
    if task == "chromatic":
        return fields_response({"chromatic_number": _chromatic(n, edges)})
    if task == "trees":
        return fields_response({"spanning_trees": int(_spanning_trees(n, edges))})
    raise NotSupported(f"unknown graph_structure task {task}")


# ---------------------------------------------------------------------------
# Number theory, relations, groups, sets
# ---------------------------------------------------------------------------

def _factorize(n):
    m = n
    out = []
    d = 2
    while d * d <= m:
        if m % d == 0:
            e = 0
            while m % d == 0:
                m //= d
                e += 1
            out.append([d, e])
        d += 1 if d == 2 else 2
    if m > 1:
        out.append([m, 1])
    return out


def _euler_phi(n):
    result, m = n, n
    p = 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            result = result // p * (p - 1)
        p += 1
    if m > 1:
        result = result // m * (m - 1)
    return result


def _mobius(n):
    if n <= 0:
        return 0
    m, primes = n, 0
    p = 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            primes += 1
        p += 1
    if m > 1:
        primes += 1
    return 1 if primes % 2 == 0 else -1


def _factor_int(p):
    n = int(p["n"])
    fac = _factorize(n)
    text = " * ".join(str(a) + (f"^{e}" if e > 1 else "") for a, e in fac) or "1"
    return fields_response({"factors": fac, "factorization": text})


def _modular_power(p):
    task = str(p.get("task", ""))
    if task == "fermat_wilson":
        a, mod = int(p["a"]), int(p["p"])
        reduced = a % mod
        fermat = pow(reduced, mod - 1, mod)
        fact = 1
        for k in range(2, mod):
            fact = (fact * k) % mod
        return fields_response({"fermat": fermat, "wilson_minus_one": fact == mod - 1,
                                "p": mod, "a": reduced})
    if task == "euler_congruence":
        a, mod = int(p["a"]), int(p["m"])
        phi = _euler_phi(mod)
        return fields_response({"a": a, "mod": mod, "totient": phi,
                                "congruence_residue": pow(a, phi, mod)})
    raise NotSupported(f"unknown modular_power task {task}")


def _legendre(a, p):
    r = a % p
    if r == 0:
        return 0
    v = pow(r, (p - 1) // 2, p)
    return 1 if v == 1 else -1


def _jacobi(a, n):
    if n <= 0 or n % 2 == 0:
        return 0
    a %= n
    t = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def _quadratic_residue(p):
    task = str(p.get("task", ""))
    if task == "jacobi":
        a, n = int(p["a"]), int(p["n"])
        return fields_response({"jacobi": _jacobi(a, n), "a": a, "n": n})
    if task == "quadratic_residue":
        a, mod = int(p["a"]), int(p["p"])
        return fields_response({"legendre": _legendre(a, mod), "a": a % mod, "p": mod})
    raise NotSupported(f"unknown quadratic_residues task {task}")


def _primitive_root(p):
    task = str(p.get("task", "primitive_root"))
    mod = int(p["p"])
    fac = [q for q, _ in _factorize(mod - 1)]
    for g in range(2, mod):
        if pow(g, mod - 1, mod) != 1:
            continue
        if all(pow(g, (mod - 1) // q, mod) != 1 for q in fac):
            return fields_response({"primitive_root": g, "p": mod})
    raise NotSupported("no primitive root")


def _pell(D, count):
    a0 = math.isqrt(D)
    if a0 * a0 == D:
        raise NotSupported("D is a square")
    m, d, a = 0, 1, a0
    pprev, pcur, qprev, qcur = 0, 1, 1, 0
    x1 = y1 = None
    for _ in range(10000):
        pn = a * pcur + pprev
        qn = a * qcur + qprev
        if pn * pn - D * qn * qn == 1:
            x1, y1 = pn, qn
            break
        m = d * a - m
        d = (D - m * m) // d
        a = (a0 + m) // d
        pprev, pcur = pcur, pn
        qprev, qcur = qcur, qn
    if x1 is None or y1 <= 0:
        raise NotSupported("Pell solution not found")
    sols = [{"x": x1, "y": y1}]
    xk, yk = x1, y1
    for _ in range(2, count + 1):
        xk, yk = xk * x1 + D * yk * y1, xk * y1 + yk * x1
        sols.append({"x": xk, "y": yk})
    return sols


def _parse_poly_mod(text, mod):
    expr = sx(text)
    x = sp.Symbol("x")
    poly = sp.Poly(expr, x, modulus=mod)
    coeffs = [int(c) % mod for c in reversed(poly.all_coeffs())]
    while len(coeffs) > 1 and coeffs[-1] == 0:
        coeffs.pop()
    return coeffs


def _format_poly_mod(coeffs, mod, var="x"):
    coeffs = [c % mod for c in coeffs]
    while len(coeffs) > 1 and coeffs[-1] == 0:
        coeffs.pop()
    deg = len(coeffs) - 1
    if deg < 0 or (deg == 0 and coeffs[0] == 0):
        return "0"
    if deg == 0:
        return str(coeffs[0])
    parts = []
    for i in range(deg, -1, -1):
        c = coeffs[i]
        if c == 0:
            continue
        if i == 0:
            parts.append(str(c))
        else:
            parts.append(("" if c == 1 else str(c) + "*") + var +
                         (f"^{i}" if i != 1 else ""))
    return "+".join(parts)


def _poly_factor_fp(p):
    mod = int(p["p"])
    var = str(p.get("var", "x"))
    poly_text = str(p["poly"])
    expr = sx(poly_text)
    x = sp.Symbol("x")
    poly = sp.Poly(expr, x, modulus=mod)
    _, factors = poly.factor_list()
    raw = []
    for fac, power in factors:
        coeffs = [int(c) % mod for c in reversed(sp.Poly(fac, x, modulus=mod).all_coeffs())]
        while len(coeffs) > 1 and coeffs[-1] == 0:
            coeffs.pop()
        for _ in range(int(power)):
            raw.append(coeffs)
    raw.sort(key=lambda c: (len(c) - 1, c))
    grouped = []
    for c in raw:
        if grouped and grouped[-1][0] == c:
            grouped[-1][1] += 1
        else:
            grouped.append([c, 1])
    text = "".join("(" + _format_poly_mod(c, mod, var) + ")" +
                   (f"^{e}" if e > 1 else "") for c, e in grouped)
    orig_coeffs = [int(c) % mod for c in reversed(poly.all_coeffs())]
    orig_text = _format_poly_mod(orig_coeffs, mod, var)
    return fields_response({"poly": orig_text, "factorization": text, "mod": mod})


def _diophantine(p):
    task = str(p.get("task", ""))
    if task == "pell":
        D, count = int(p["D"]), int(p["count"])
        return fields_response({"D": D, "count": count, "solutions": _pell(D, count)})
    if task == "linear":
        a, b, c = int(p["a"]), int(p["b"]), int(p["c"])
        g = math.gcd(abs(a), abs(b))
        return fields_response({"gcd": g, "solvable": c % g == 0})
    raise NotSupported(f"unknown diophantine task {task}")


def _relation(p):
    mat = [[int(v) for v in row] for row in p["matrix"]]
    n = len(mat)
    reflexive = all(mat[i][i] for i in range(n))
    symmetric = all(mat[i][j] == mat[j][i] for i in range(n) for j in range(n))
    transitive = all(not (mat[i][j] and mat[j][k] and not mat[i][k])
                     for i in range(n) for j in range(n) for k in range(n))
    antisymmetric = all(not (i != j and mat[i][j] and mat[j][i])
                        for i in range(n) for j in range(n))
    closure = [row[:] for row in mat]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                if closure[i][k] and closure[k][j]:
                    closure[i][j] = 1
    equivalence = reflexive and symmetric and transitive
    partial = reflexive and antisymmetric and transitive
    total = partial and all(mat[i][j] or mat[j][i]
                            for i in range(n) for j in range(n))
    if equivalence:
        cls = "equivalence relation"
    elif partial:
        cls = "total order" if total else "partial order"
    else:
        cls = "not an equivalence relation or a partial order"
    return fields_response({
        "reflexive": reflexive, "symmetric": symmetric, "transitive": transitive,
        "antisymmetric": antisymmetric, "equivalence": equivalence,
        "partial_order": partial, "total_order": total,
        "classification": cls, "closure": closure,
    })


def _group_order(p):
    task = str(p.get("task", "cayley"))
    if task != "cayley":
        raise NotSupported(f"unknown group_order task {task}")
    n = int(p["n"])
    orders = []
    for k in range(n):
        g = math.gcd(k, n)
        orders.append(n // (g if g else n))
    return fields_response({"order": n, "element_orders": orders,
                            "abelian": True, "cyclic": True})


def _subgroup(p):
    n = int(p["n"])
    gens = [int(x) for x in p.get("gens", [1])]
    d = n
    for g in gens:
        d = math.gcd(d, g)
    elems = [x for x in range(n) if x % d == 0]
    return fields_response({"subgroup": elems, "order": len(elems),
                            "index": n // len(elems)})


def _permutation_group(p):
    perm = [int(x) for x in p["perm"]]
    n = len(perm)
    seen = [False] * n
    cycles = 0
    order = 1
    text_parts = []
    vis_text = [False] * n
    for s in range(n):
        if not vis_text[s] and perm[s] != s:
            part = []
            x = s
            while not vis_text[x]:
                vis_text[x] = True
                part.append(str(x + 1))
                x = perm[x]
            text_parts.append("(" + " ".join(part) + ")")
        vis_text[s] = True
    for i in range(n):
        if seen[i]:
            continue
        cycles += 1
        length = 0
        x = i
        while not seen[x]:
            seen[x] = True
            x = perm[x]
            length += 1
        order = math.lcm(order, length)
    cycle_text = " ".join(text_parts) if text_parts else "()"
    return fields_response({
        "order": order, "cycles": cycles,
        "parity": "even" if (n - cycles) % 2 == 0 else "odd",
        "cycle_text": cycle_text,
    })


def _set_operations(p):
    op = str(p["operation"])
    sets = p["sets"]
    a = sorted(set(int(x) for x in sets[0]))
    b = sorted(set(int(x) for x in sets[1]))
    if op == "power_set":
        return fields_response({"power_set_size": 1 << len(a)})
    sa, sb = set(a), set(b)
    if op == "union":
        r = sorted(sa | sb)
    elif op == "intersection":
        r = sorted(sa & sb)
    elif op == "difference":
        r = sorted(sa - sb)
    elif op == "symmetric_difference":
        r = sorted(sa ^ sb)
    else:
        raise NotSupported(f"unknown set operation {op}")
    return fields_response({"result": r})


def _recurrence(p):
    coeffs = _csv_ints(p["coeffs"])
    initials = _csv_ints(p["initials"])
    idx = int(p["index"])
    seq = list(initials)
    order = len(coeffs)
    while len(seq) <= idx:
        k = len(seq)
        seq.append(sum(coeffs[j] * seq[k - 1 - j] for j in range(order)))
    return fields_response({"value": seq[idx]})


def _generating(p):
    task = str(p.get("task", "recurrence"))
    if task == "recurrence":
        return _recurrence(p)
    if task == "convolution":
        seq = [int(x) for x in p["seq"]]
        seq2 = [int(x) for x in p["seq2"]]
        out = [0] * (len(seq) + len(seq2) - 1)
        egf = str(p.get("kind", "ogf")) == "egf"
        for a, va in enumerate(seq):
            for b, vb in enumerate(seq2):
                weight = math.comb(a + b, a) if egf else 1
                out[a + b] += weight * va * vb
        return fields_response({"coefficients": out})
    raise NotSupported(f"unknown generating_function task {task}")


def _crt(p):
    mods = _csv_ints(p["moduli"])
    rems = _csv_ints(p["residues"])
    M = 1
    for m in mods:
        M *= m
    x = 0
    for r, m in zip(rems, mods):
        Mi = M // m
        x += r * Mi * pow(Mi % m, -1, m)
    x %= M
    return fields_response({"x": x, "mod": M})


