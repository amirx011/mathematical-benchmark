#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy subprocess adapter for Mathematical Benchmark.

Protocol: persistent JSONL over stdin/stdout. Each request is one JSON object;
each response is exactly one JSON object on a single stdout line. Diagnostics
never go to stdout. Only SymPy and the standard library are imported here.
"""
from __future__ import annotations

from adapter_protocol import *  # noqa: F401,F403
from adapter_protocol import _json_default  # noqa: F401
from adapter_analysis import *  # noqa: F401,F403
from adapter_calc import *  # noqa: F401,F403
from adapter_calc_solve import *  # noqa: F401,F403
from adapter_linalg import *  # noqa: F401,F403
from adapter_linalg_ext import *  # noqa: F401,F403
from adapter_linalg_suite import LINALG_SUITE_HANDLERS
from adapter_ode import ODE_HANDLERS
from adapter_math import *  # noqa: F401,F403
from adapter_pde import HANDLERS_PDE
from adapter_algebra import (
    h_algebra_apart,
    h_algebra_eliminate,
    h_algebra_solve_equation,
    h_algebra_solve_inequality,
    h_geom_complex_plane,
    h_ineq_verify,
)
from adapter_quaternion import h_geom_transform_3d
from adapter_geometry_custom import GEOMETRY_HANDLERS
from adapter_adversarial import h_adversarial
from adapter_discrete_dispatch import h_discrete_extra
from adapter_mvc import make_mvc_handler
from adapter_complex_analysis import _COMPLEX_HANDLERS
from adapter_calculus import (
    h_calc_arc_length,
    h_calc_continuity,
    h_calc_derivative,
    h_calc_extrema,
    h_calc_implicit_derivative,
    h_calc_integral,
    h_calc_laurent_series,
    h_calc_limit_dispatch,
    h_calc_principal_value,
    h_calc_series_radius,
    h_calc_sum_dispatch,
    h_calc_tangent_line,
    h_calc_taylor_dispatch,
)


# ---------------------------------------------------------------------------
# Dispatch
# ---------------------------------------------------------------------------

HANDLERS = {
    "discrete.catalan": h_discrete_extra,
    "discrete.combinations": h_discrete_extra,
    "discrete.stirling": h_discrete_extra,
    "discrete.gcd": h_discrete_extra,
    "discrete.isprime": h_discrete_extra,
    "discrete.modinv": h_discrete_extra,
    "discrete.crt": h_discrete_extra,
    "discrete.recurrence": h_discrete_extra,
    "discrete.permutations": h_discrete_extra,
    "discrete.partitions": h_discrete_extra,
    "discrete.boolean_expression": h_discrete_extra,
    "discrete.graph_paths": h_discrete_extra,
    "discrete.graph_structure": h_discrete_extra,
    "discrete.graph_coloring": h_discrete_extra,
    "discrete.spanning_tree": h_discrete_extra,
    "discrete.factorization": h_discrete_extra,
    "discrete.euler_phi": h_discrete_extra,
    "discrete.relation": h_discrete_extra,
    "discrete.generating_function": h_discrete_extra,
    "discrete.group_order": h_discrete_extra,
    "discrete.subgroup": h_discrete_extra,
    "discrete.permutation_group": h_discrete_extra,
    "discrete.mobius": h_discrete_extra,
    "discrete.modular_power": h_discrete_extra,
    "discrete.quadratic_residues": h_discrete_extra,
    "discrete.primitive_root": h_discrete_extra,
    "discrete.polynomial_factorization": h_discrete_extra,
    "discrete.diophantine": h_discrete_extra,
    "discrete.set_operations": h_discrete_extra,

    "discrete.finite_field": h_discrete_finite_field,
    "opt.convex_2d": h_opt_convex_2d,
    "opt.kkt_qp": h_opt_kkt_qp,
    "opt.rayleigh": h_opt_rayleigh,
    "analysis.complex": h_analysis_complex,
    "calc.evaluate": h_calc_evaluate,
    "calc.expand": h_calc_expand,
    "calc.factor": h_calc_factor,
    "calc.simplify": h_calc_simplify,
    "calc.limit": h_calc_limit,
    "calc.series_test": h_calc_series_test,
    "calc.sum": h_calc_sum,
    "calc.taylor": h_calc_taylor,
    "calc.solve_complex": h_calc_solve_complex,
    "calc.solve_system": h_calc_solve_system,
    "calc.qconj": h_calc_qconj,
    "calc.complex_cholesky": h_calc_complex_cholesky,
    "geom.resultant_elim": h_geom_resultant_elim,
    "linalg.matrix_multiply": h_linalg_matrix_multiply,
    "linalg.det": h_linalg_det,
    "linalg.inverse": h_linalg_inverse,
    "linalg.trace": h_linalg_trace,
    "linalg.rank": h_linalg_rank,
    "linalg.power": h_linalg_power,
    "linalg.rref": h_linalg_rref,
    "linalg.positive_definite": h_linalg_positive_definite,
    "linalg.solve": h_linalg_solve,
    "linalg.lu": h_linalg_lu,
    "linalg.qr": h_linalg_qr,
    "linalg.diagonalize": h_linalg_diagonalize,
    "linalg.generalized_eigen": h_linalg_generalized_eigen,
    "linalg.numeric_eigen": h_linalg_numeric_eigen,
    "linalg.numeric_norm": h_linalg_numeric_norm,
    "linalg.norm": h_linalg_norm,
    "linalg.orthogonal": h_linalg_orthogonal,
    "linalg.gershgorin": h_linalg_gershgorin,
    "linalg.graph": h_linalg_graph,
    "linalg.markov": h_linalg_markov,
    "linalg.structured": h_linalg_structured,
    "linalg.tensor_ops": h_linalg_tensor_ops,
    "linalg.projection": h_linalg_projection,
    "linalg.perturbation": h_linalg_perturbation,
    "linalg.complex_hermitian": h_linalg_complex_hermitian,
    "linalg.least_squares": h_linalg_least_squares,
    "linalg.sparse_solve": h_linalg_sparse_solve,
    "linalg.low_rank": h_linalg_low_rank,
    "linalg.svd": h_linalg_svd,
    "linalg.matrix_functions": h_linalg_matrix_functions,
    "linalg.matrix_equations": h_linalg_matrix_equations,
    "linalg.schur_polar": h_linalg_schur_polar,
    "linalg.jordan": h_linalg_jordan,
    "linalg.eigen_transforms": h_linalg_eigen_transforms,
    "linalg.matrix_calculus": h_linalg_matrix_calculus,
    "linalg.cholesky": h_linalg_cholesky,
    "linalg.iterative_eigen": h_linalg_iterative_eigen,
    "linalg.iterative_solve": h_linalg_iterative_solve,
    "linalg.matrix_exponential": h_linalg_matrix_exponential,
    "linalg.sylvester": h_linalg_sylvester,
    "linalg.conditioning": h_linalg_conditioning,
    "linalg.preconditioning": h_linalg_preconditioning,
    "linalg.regularization": h_linalg_regularization,
    "linalg.gram_schmidt": h_linalg_gram_schmidt,
    "linalg.symmetric_eigen": h_linalg_symmetric_eigen,
    "linalg.transpose": h_linalg_transpose,
}
HANDLERS.update(HANDLERS_PDE)
HANDLERS.update({
    "algebra.apart": h_algebra_apart,
    "algebra.eliminate": h_algebra_eliminate,
    "algebra.solve_equation": h_algebra_solve_equation,
    "algebra.solve_inequality": h_algebra_solve_inequality,
    "ineq.verify": h_ineq_verify,
    "geom.complex_plane": h_geom_complex_plane,
    "geom.transform_3d": h_geom_transform_3d,
    "calc.arc_length": h_calc_arc_length,
    "calc.continuity": h_calc_continuity,
    "calc.derivative": h_calc_derivative,
    "calc.extrema": h_calc_extrema,
    "calc.implicit_derivative": h_calc_implicit_derivative,
    "calc.integral": h_calc_integral,
    "calc.laurent_series": h_calc_laurent_series,
    "calc.principal_value": h_calc_principal_value,
    "calc.series_radius": h_calc_series_radius,
    "calc.tangent_line": h_calc_tangent_line,
    "adv.cancellation": h_adversarial,
    "adv.degenerate_geom": h_adversarial,
    "adv.domain_trap": h_adversarial,
    "adv.ill_conditioned": h_adversarial,
    "adv.numeric_limit": h_adversarial,
    "adv.overflow_underflow": h_adversarial,
    "adv.special_function_gap": h_adversarial,
    "adv.symbolic_identity": h_adversarial,
    "adv.symbolic_stress": h_adversarial,
    "adv.syntax_rejection": h_adversarial,
})
HANDLERS["calc.limit"] = h_calc_limit_dispatch
HANDLERS["calc.sum"] = h_calc_sum_dispatch
HANDLERS["calc.taylor"] = h_calc_taylor_dispatch


HANDLERS.update({op: make_mvc_handler(op) for op in [
    'mvc.chain_rule','mvc.critical_points','mvc.curl','mvc.divergence','mvc.gradient','mvc.hessian','mvc.implicit_derivative','mvc.jacobian','mvc.lagrange_multipliers','mvc.line_integral','mvc.multiple_integral','mvc.partial_derivative','mvc.vector_field'
]})
HANDLERS.update(_COMPLEX_HANDLERS)
HANDLERS.update(GEOMETRY_HANDLERS)
HANDLERS.update(LINALG_SUITE_HANDLERS)
HANDLERS.update(ODE_HANDLERS)


def handle_request(req):
    cap = req.get("capability_id", "")
    op = req.get("operation", "")
    params = req.get("params") or {}
    if not isinstance(params, dict):
        params = {}
    if op == "engine.info":
        return {
            "status": "Ok",
            "normalized_answer": {},
            "engine_version": ENGINE_VERSION,
            "bridge_version": "sympy-adapter-jsonl-3",
            "capabilities": ["jsonl"],
            "diagnostic": "",
        }
    state = MANIFEST_STATES.get(cap)
    if state != "SUPPORTED":
        return {"status": "NotSupported", "normalized_answer": {},
                "engine_version": ENGINE_VERSION,
                "diagnostic": f"manifest state for {cap}: {state or 'NOT_IMPLEMENTED'}"}
    handler = HANDLERS.get(op)
    if handler is None:
        return {"status": "NotSupported", "normalized_answer": {},
                "engine_version": ENGINE_VERSION,
                "diagnostic": f"no SymPy handler for operation {op}"}
    p = dict(params)
    p["_capability"] = cap
    p["_test_id"] = req.get("test_id", "")
    try:
        ans = handler(p)
        if ans is None:
            return {"status": "NotSupported", "normalized_answer": {},
                    "engine_version": ENGINE_VERSION,
                    "diagnostic": "handler declined request"}
        if not isinstance(ans, dict):
            ans = {"solution": ans}
        numeric_only = bool(params.get("explicit_numeric"))
        if op == "calc.integral" and params.get("kind") == "improper":
            # The improper integral is evaluated symbolically via an exact
            # antiderivative and limit, so the answer is a closed form.
            numeric_only = False
        raw_req = json.dumps({"operation": op, "params": params}, ensure_ascii=False,
                             separators=(",", ":"), default=_json_default)
        raw_resp = json.dumps(ans, ensure_ascii=False, separators=(",", ":"),
                              default=_json_default)
        return {
            "status": "Ok",
            "normalized_answer": ans,
            "engine_version": ENGINE_VERSION,
            "backend": "sympy",
            "route": op,
            "closed_form": not numeric_only,
            "numeric_only": numeric_only,
            "explicit_solution": True,
            "raw_request": raw_req,
            "raw_response": raw_resp,
            "engine_status": "OK",
        }
    except NotSupported as e:
        return {"status": "NotSupported", "normalized_answer": {},
                "engine_version": ENGINE_VERSION, "diagnostic": str(e)}
    except Exception as e:
        return {"status": "RuntimeError", "normalized_answer": {},
                "engine_version": ENGINE_VERSION,
                "diagnostic": f"{type(e).__name__}: {e}",
                "raw_request": json.dumps({"operation": op, "params": params},
                                          ensure_ascii=False, separators=(",", ":"),
                                          default=_json_default)}


def main():
    stdin = sys.stdin.buffer
    stdout = sys.stdout.buffer
    while True:
        line = stdin.readline()
        if not line:
            break
        line = line.strip()
        if not line:
            continue
        try:
            req = json.loads(line.decode("utf-8"))
            resp = handle_request(req)
        except Exception as e:
            resp = {"status": "RuntimeError", "normalized_answer": {},
                    "engine_version": ENGINE_VERSION,
                    "diagnostic": f"request parse error: {type(e).__name__}: {e}"}
        out = json.dumps(resp, ensure_ascii=False, separators=(",", ":"),
                         default=_json_default).encode("utf-8") + b"\n"
        stdout.write(out)
        stdout.flush()


if __name__ == "__main__":
    main()
