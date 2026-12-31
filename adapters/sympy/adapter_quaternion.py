#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy/standard-library quaternion and 3D transform handlers."""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403


def _floats(raw):
    if isinstance(raw, (list, tuple)):
        return [float(x) for x in raw]
    s = str(raw).strip().strip("[]")
    return [float(sp.N(sx(t), 17)) for t in split_top(s, ",") if t.strip()]


def _quat(raw):
    vals = _floats(raw)
    if len(vals) != 4:
        raise BadRequest("quaternion needs four components")
    n = math.sqrt(sum(v * v for v in vals))
    if n == 0:
        raise BadRequest("zero quaternion")
    return [v / n for v in vals]


def _quat_matrix(q):
    w, x, y, z = q
    return [
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ]


def _mat_vec(m, v):
    return [sum(m[i][j] * v[j] for j in range(len(v))) for i in range(len(m))]


def _quat_mul(a, b):
    aw, ax, ay, az = a
    bw, bx, by, bz = b
    return [
        aw * bw - ax * bx - ay * by - az * bz,
        aw * bx + ax * bw + ay * bz - az * by,
        aw * by - ax * bz + ay * bw + az * bx,
        aw * bz + ax * by - ay * bx + az * bw,
    ]


def quat_slerp(q1, q2, t):
    dot = sum(a * b for a, b in zip(q1, q2))
    flipped = False
    if dot < 0.0:
        dot = -dot
        q2 = [-x for x in q2]
        flipped = True
    dot = max(-1.0, min(1.0, dot))
    omega = math.acos(dot)
    if abs(math.sin(omega)) < 1e-12:
        qt = [q1[i] * (1 - t) + q2[i] * t for i in range(4)]
        n = math.sqrt(sum(x * x for x in qt))
        qt = [x / n for x in qt]
    else:
        s1 = math.sin((1 - t) * omega) / math.sin(omega)
        s2 = math.sin(t * omega) / math.sin(omega)
        qt = [s1 * q1[i] + s2 * q2[i] for i in range(4)]
    return qt, omega, flipped


def _rotation_between(u, v):
    un = math.sqrt(sum(x * x for x in u))
    vn = math.sqrt(sum(x * x for x in v))
    uh = [x / un for x in u]
    vh = [x / vn for x in v]
    dot = sum(a * b for a, b in zip(uh, vh))
    cross = [uh[1] * vh[2] - uh[2] * vh[1],
             uh[2] * vh[0] - uh[0] * vh[2],
             uh[0] * vh[1] - uh[1] * vh[0]]
    if dot < -1.0 + 1e-12:
        axis = [1.0, 0.0, 0.0] if abs(uh[0]) < 0.9 else [0.0, 1.0, 0.0]
        c = [uh[1] * axis[2] - uh[2] * axis[1],
             uh[2] * axis[0] - uh[0] * axis[2],
             uh[0] * axis[1] - uh[1] * axis[0]]
        n = math.sqrt(sum(x * x for x in c)) or 1.0
        q = [0.0, c[0] / n, c[1] / n, c[2] / n]
    else:
        q = [1.0 + dot, cross[0], cross[1], cross[2]]
        n = math.sqrt(sum(x * x for x in q)) or 1.0
        q = [x / n for x in q]
    return q, uh, vh


def h_geom_transform_3d(p):
    kind = p.get("kind")
    if not kind:
        m = parse_matrix_text(p.get("matrix"))
        v = _floats(p.get("point"))
        return fields_response({"value": _mat_vec(
            [[float(sp.N(m[i, j], 17)) for j in range(m.cols)] for i in range(m.rows)], v)})
    if kind == "so3":
        q = _quat(p.get("q"))
        v = _floats(p.get("v"))
        m = _quat_matrix(q)
        return fields_response({"matrix": m, "R_v": _mat_vec(m, v), "norm_error": 0.0})
    if kind == "slerp":
        q1 = _quat(p.get("q1"))
        q2 = _quat(p.get("q2"))
        t = float(sp.N(sx(p.get("t", 0)), 17))
        qt, omega, flipped = quat_slerp(q1, q2, t)
        return fields_response({"flipped": flipped, "omega": omega, "q_t": qt})
    if kind == "rotation_between":
        u = _floats(p.get("u"))
        v = _floats(p.get("v"))
        q, uh, _ = _rotation_between(u, v)
        m = _quat_matrix(q)
        return fields_response({"matrix": m, "R_u": _mat_vec(m, uh)})
    raise NotSupported(f"unsupported transform_3d kind {kind}")
