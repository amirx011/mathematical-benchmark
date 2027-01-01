#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Capability dispatcher for the discrete mathematics domain."""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403
from adapter_discrete import (
    _chromatic,
    _crt,
    _diophantine,
    _euler_phi,
    _factor_int,
    _generating,
    _graph_paths,
    _graph_structure,
    _group_order,
    _modular_power,
    _mobius,
    _parse_edges,
    _partitions_task,
    _permutation_group,
    _poly_factor_fp,
    _primitive_root,
    _quadratic_residue,
    _recurrence,
    _relation,
    _set_operations,
    _spanning_trees,
    _stirling,
    _subgroup,
    h_discrete_boolean,
)


def h_discrete_extra(p):
    cap = str(p.get("_capability", ""))
    if cap in ("NumberTheory.GMP", "D6.4_gmp_number_theory"):
        if "task" in p and str(p.get("task")) == "fibonacci_identities":
            m, n = int(p["m"]), int(p["n"])
            g = math.gcd(m, n)
            return fields_response({
                "gcd_fib": int(sp.fibonacci(g)),
                "cassini": 1 if n % 2 == 0 else -1,
            })
        if "a" in p and "b" in p:
            g = math.gcd(abs(int(str(p["a"]))), abs(int(str(p["b"]))))
            return fields_response({"gcd": g}, solution=str(g), candidates=[str(g)])
        return fields_response({"is_prime": bool(sp.isprime(int(p["n"])))})
    if cap == "NumberTheory.Modular":
        a, m = int(p["a"]), int(p["m"])
        return fields_response({"inverse": pow(a, -1, m)})
    if cap == "NumberTheory.Combinatorics":
        return fields_response({"binomial": math.comb(int(p["n"]), int(p["k"]))})
    if cap == "Sequences.FibonacciPell":
        return _recurrence(p)
    if cap == "Sequences.Catalan":
        return fields_response({"catalan": int(sp.catalan(int(p["n"])))})
    if cap == "Combinatorics.Binomial":
        return fields_response({"binomial": math.comb(int(p["n"]), int(p["k"]))})
    if cap == "Combinatorics.Stirling":
        return fields_response({"stirling": _stirling(p)})
    if cap == "FiniteFields.CRT":
        return _crt(p)
    if cap == "FiniteFields.FermatWilson":
        return _modular_power(p)
    if cap == "FiniteFields.Polynomials":
        return _poly_factor_fp(p)
    if cap == "FiniteFields.QuadraticResidues":
        return _quadratic_residue(p)
    if cap == "FiniteFields.Multiplicative":
        return _primitive_root(p)
    if cap == "Discrete.BooleanAlgebra":
        return h_discrete_boolean(p)
    if cap in ("Discrete.Partitions", "Discrete.Derangements", "Discrete.Bell"):
        return _partitions_task(p)
    if cap == "Discrete.Catalan":
        return fields_response({"catalan": int(sp.catalan(int(p["n"])))})
    if cap == "Discrete.Combinations":
        return fields_response({"binomial": math.comb(int(p["n"]), int(p["k"]))})
    if cap == "Discrete.Permutations":
        n, r = int(p["n"]), int(p["r"])
        val = math.prod(range(n - r + 1, n + 1)) if r <= n else 0
        return fields_response({"permutations": val})
    if cap == "Discrete.Stirling":
        return fields_response({"stirling": _stirling(p)})
    if cap == "Discrete.Recurrence":
        return _recurrence(p)
    if cap in ("Discrete.GeneratingFunctions", "Discrete.GenfuncConvolution"):
        return _generating(p)
    if cap == "Discrete.Crt":
        return _crt(p)
    if cap == "Discrete.ModularInverse":
        a, m = int(p["a"]), int(p["m"])
        return fields_response({"inverse": pow(a, -1, m)})
    if cap in ("Discrete.GraphShortestPath", "Discrete.GraphMst",
               "Discrete.GraphFloyd"):
        return _graph_paths(p)
    if cap == "Discrete.GraphStructure":
        return _graph_structure(p)
    if cap == "Discrete.GraphColoring":
        return fields_response({
            "chromatic_number": _chromatic(int(p["n"]), _parse_edges(p["edges"]))})
    if cap == "Discrete.GraphLaplacianSpanningTrees":
        return fields_response({
            "spanning_trees": int(_spanning_trees(int(p["n"]),
                                                   _parse_edges(p["edges"])))})
    if cap == "Discrete.Primality":
        return fields_response({"is_prime": bool(sp.isprime(int(p["n"])))})
    if cap == "Discrete.Factorization":
        return _factor_int(p)
    if cap == "Discrete.EulerPhi":
        return fields_response({"totient": _euler_phi(int(p["n"]))})
    if cap == "Discrete.RelationProperties":
        return _relation(p)
    if cap == "Discrete.Gcd":
        return fields_response({"gcd": math.gcd(abs(int(p["a"])), abs(int(p["b"])))})
    if cap == "Discrete.GroupStructure":
        return _group_order(p)
    if cap == "Discrete.GroupSubgroup":
        return _subgroup(p)
    if cap == "Discrete.GroupPermutation":
        return _permutation_group(p)
    if cap == "Discrete.MobiusMu":
        return fields_response({"mobius": _mobius(int(p["n"]))})
    if cap == "Discrete.FermatWilsonEuler":
        return _modular_power(p)
    if cap == "Discrete.QuadraticResidues":
        return _quadratic_residue(p)
    if cap == "Discrete.PrimitiveRootModP":
        return _primitive_root(p)
    if cap in ("Discrete.PellEquations", "Discrete.LinearDiophantine"):
        return _diophantine(p)
    if cap == "Discrete.PolynomialFactorizationModP":
        return _poly_factor_fp(p)
    if cap == "Discrete.SetOperations":
        return _set_operations(p)
    raise NotSupported(f"unsupported discrete capability {cap}")
