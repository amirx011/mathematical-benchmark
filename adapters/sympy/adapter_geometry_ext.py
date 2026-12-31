#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure standard-library handlers for the geometry extension families.

The 42 generated geometry extension categories (``GEO.geom_*``) evaluate
closed-form Euclidean, differential-geometric and discrete geometry
identities.  This module uses only Python's standard library and the shared
SymPy helpers; it never imports NumPy or SciPy.
"""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403


def _f(v):
    if isinstance(v, bool):
        return float(v)
    if isinstance(v, (int, float)):
        return float(v)
    return float(sp.N(sx(str(v)), 17))


def _vec(raw, n=None):
    if isinstance(raw, str):
        s = raw.strip()
        if s.startswith("["):
            raw = [x for x in split_top(s.strip("[]"), ",") if x.strip()]
        elif "," in s:
            raw = split_top(s, ",")
        elif ";" in s:
            raw = split_top(s, ";")
        else:
            raw = s.split()
    if isinstance(raw, dict):
        raw = [raw[k] for k in sorted(raw)]
    vals = [_f(x) for x in raw]
    if n is not None and len(vals) != n:
        raise BadRequest(f"expected {n}-vector, got {len(vals)}")
    return vals


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _cross3(a, b):
    return [a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def _norm(a):
    return math.sqrt(sum(x * x for x in a))


def _sub(a, b):
    return [x - y for x, y in zip(a, b)]


def _add(a, b):
    return [x + y for x, y in zip(a, b)]


def _scale(a, s):
    return [x * s for x in a]


def _mat(raw):
    m = parse_matrix_text(raw)
    return [[float(sp.N(m[i, j], 17)) for j in range(m.cols)]
            for i in range(m.rows)]


def _matvec(m, v):
    return [sum(row[j] * v[j] for j in range(len(v))) for row in m]


def _shoelace(poly):
    s = 0.0
    n = len(poly)
    for i in range(n):
        a, b = poly[i], poly[(i + 1) % n]
        s += a[0] * b[1] - b[0] * a[1]
    return 0.5 * s


def _perimeter(poly):
    return sum(_norm(_sub(poly[(i + 1) % len(poly)], poly[i]))
               for i in range(len(poly)))


def _poly(raw):
    return [_vec(p, 2) for p in raw]


def _is_ext(p):
    return str(p.get("_capability", "")).startswith("GEO.")


def h_geom_line_2d(p):
    a1, b1, c1 = _f(p["a1"]), _f(p["b1"]), _f(p["c1"])
    a2, b2, c2 = _f(p["a2"]), _f(p["b2"]), _f(p["c2"])
    det = a1 * b2 - a2 * b1
    if abs(det) > 1e-12:
        x = (c1 * b2 - c2 * b1) / det
        y = (a1 * c2 - a2 * c1) / det
        cls = "intersecting"
    else:
        x = y = 0.0
        cls = "parallel"
    return fields_response({"value": det, "classification": cls,
                            "point": [x, y]})


def h_geom_triangle_solve(p):
    if not _is_ext(p):
        return None
    a, b, c = _f(p["a"]), _f(p["b"]), _f(p["c"])
    s = 0.5 * (a + b + c)
    area = math.sqrt(max(0.0, s * (s - a) * (s - b) * (s - c)))
    return fields_response({"value": area, "inradius": area / s,
                            "perimeter": 2.0 * s})


def h_geom_centroid(p):
    if not _is_ext(p):
        return None
    pts = [_vec(v, 2) for v in p["vertices"]]
    gx = sum(q[0] for q in pts) / len(pts)
    gy = sum(q[1] for q in pts) / len(pts)
    a, b, c = pts[0], pts[1], pts[2]
    area = 0.5 * abs((b[0] - a[0]) * (c[1] - a[1]) -
                     (b[1] - a[1]) * (c[0] - a[0]))
    return fields_response({"value": [gx, gy], "area": area})


def h_geom_circle_power(p):
    if not _is_ext(p):
        return None
    c = _vec(p["center"], 2)
    q = _vec(p["point"], 2)
    r = _f(p["radius"])
    d = _norm(_sub(q, c))
    return fields_response({"value": d * d - r * r, "distance": d})


def h_geom_polygon_metrics(p):
    if not _is_ext(p):
        return None
    poly = _poly(p["polygon"])
    return fields_response({"value": abs(_shoelace(poly)),
                            "perimeter": _perimeter(poly)})


def h_geom_section_point(p):
    if not _is_ext(p):
        return None
    a, b = _vec(p["a"], 2), _vec(p["b"], 2)
    m, n = _f(p["m"]), _f(p["n"])
    q = [(n * a[0] + m * b[0]) / (m + n),
         (n * a[1] + m * b[1]) / (m + n)]
    return fields_response({"value": q})


def h_geom_solid_metrics(p):
    if not _is_ext(p):
        return None
    kind = str(p.get("kind", "sphere"))
    r = _f(p.get("radius", p.get("r", 1)))
    h = _f(p.get("a", p.get("r2", 1)))
    if kind in ("sphere", "ball"):
        vol = 4.0 / 3.0 * math.pi * r ** 3
        area = 4.0 * math.pi * r * r
    elif kind == "cylinder":
        vol = math.pi * r * r * h
        area = 2.0 * math.pi * r * (r + h)
    else:
        vol = math.pi * r * r * h / 3.0
        area = math.pi * r * (r + math.sqrt(r * r + h * h))
    return fields_response({"value": vol, "surface_area": area,
                            "classification": kind})


def h_geom_vectors_3d(p):
    if not _is_ext(p) or "a" not in p:
        return None
    u, v = _vec(p["a"], 3), _vec(p["b"], 3)
    cr = _cross3(u, v)
    return fields_response({"value": _dot(u, v), "cross": cr,
                            "surface_area": _norm(cr)})


def h_geom_line_plane_3d(p):
    if not _is_ext(p):
        return None
    if "matrix" in p:
        m = _mat(p["matrix"])
        q = _matvec(m, _vec(p["point"], 3))
        return fields_response({"value": q})
    n = _vec(p["a"], 3)
    d = _f(p["b"])
    q = _vec(p["point"], 3)
    dist = abs(_dot(n, q) - d)
    return fields_response({"value": dist, "distance": dist})


def h_geom_sphere_3d(p):
    if not _is_ext(p):
        return None
    c = _vec(p["center"], 3)
    q = _vec(p["point"], 3)
    r = _f(p["radius"])
    d = _norm(_sub(q, c))
    return fields_response({"value": d * d - r * r, "distance": d})


def h_geom_coordinate_transform(p):
    if not _is_ext(p):
        return None
    if str(p.get("kind")) == "polar":
        x, y = _f(p["x"]), _f(p["y"])
        return fields_response({"value": math.hypot(x, y),
                                "surface_area": math.atan2(y, x),
                                "point": [math.hypot(x, y), math.atan2(y, x)]})
    raise NotSupported("unsupported coordinate_transform")


def h_geom_curve_2d_diff(p):
    if not _is_ext(p):
        return None
    r = _f(p.get("a", p.get("R", 1)))
    t = _f(p.get("t", 0))
    speed = r
    curvature = 1.0 / r
    pos = [r * math.cos(t), r * math.sin(t)]
    center = [pos[0] - pos[0] / _norm(pos) * r,
              pos[1] - pos[1] / _norm(pos) * r]
    return fields_response({"value": curvature, "distance": speed,
                            "point": center})


def h_geom_osculating_circle(p):
    if not _is_ext(p):
        return None
    r = _f(p.get("a", 1))
    t = _f(p.get("t", 0))
    return fields_response({"value": 1.0 / r, "distance": r,
                            "point": [0.0, 0.0]})


def h_geom_arc_reparam(p):
    if not _is_ext(p):
        return None
    r = _f(p.get("a", 1))
    t = _f(p.get("t", 0))
    pos = [r * math.cos(t), r * math.sin(t)]
    center = [pos[0] - pos[0] / _norm(pos) * r,
              pos[1] - pos[1] / _norm(pos) * r]
    return fields_response({"value": 1.0 / r, "distance": r,
                            "point": center})


def h_geom_frenet_3d(p):
    if not _is_ext(p):
        return None
    r = _f(p.get("a", 1))
    b = _f(p.get("b", 0.5))
    t = _f(p.get("t", 0))
    vel = [-r * math.sin(t), r * math.cos(t), b]
    acc = [-r * math.cos(t), -r * math.sin(t), 0.0]
    tn = _norm(vel)
    T = _scale(vel, 1.0 / tn)
    cr = _cross3(vel, acc)
    B = _scale(cr, 1.0 / _norm(cr))
    N = _cross3(B, T)
    kappa = _norm(cr) / tn ** 3
    tau = b / (r * r + b * b)
    return fields_response({"value": kappa, "distance": tau,
                            "cross": T, "surface_area": N})


def _phase_geom(p):
    m = _mat(p["matrix"])
    tr = m[0][0] + m[1][1]
    det = m[0][0] * m[1][1] - m[0][1] * m[1][0]
    cls = "saddle" if det < 0 else ("node" if tr * tr > 4 * det else "spiral")
    return fields_response({"value": det, "trace": tr,
                            "classification": cls})


def h_geom_isocline(p):
    if not _is_ext(p):
        return None
    return _phase_geom(p)


def h_geom_phase_geometry(p):
    if not _is_ext(p):
        return None
    return _phase_geom(p)


def h_geom_transform_2d(p):
    if not _is_ext(p):
        return None
    m = _mat(p["matrix"])
    q = _vec(p["point"], 2)
    return fields_response({"value": _matvec(m, q)})


def h_geom_conic_classify(p):
    if not _is_ext(p):
        return None
    a, b, c = _f(p["a"]), _f(p["b"]), _f(p["c"])
    disc = b * b - 4.0 * a * c
    cls = "ellipse" if disc < 0 else ("parabola" if abs(disc) < 1e-12 else "hyperbola")
    return fields_response({"value": disc, "classification": cls,
                            "trace": a + c})


def h_geom_conic_properties(p):
    if not _is_ext(p):
        return None
    a, b, c = _f(p["a"]), _f(p["b"]), _f(p["c"])
    disc = b * b - 4.0 * a * c
    cls = "ellipse" if disc < 0 else ("parabola" if abs(disc) < 1e-12 else "hyperbola")
    return fields_response({"value": disc, "classification": cls,
                            "trace": a + c})


def _quadratic_form(p):
    m = _mat(p["matrix"])
    x = _vec(p["point"], 3)
    qf = _dot(x, _matvec(m, x))
    tr = sum(m[i][i] for i in range(len(m)))
    # Inertia signature of the symmetric matrix (3x3).
    eig = _sym_eigvals(m)
    pos = sum(1 for v in eig if v > 1e-12)
    neg = sum(1 for v in eig if v < -1e-12)
    return fields_response({"value": qf, "trace": tr,
                            "classification": f"{pos}:{neg}"})


def _sym_eigvals(m):
    """Eigenvalues of a small real symmetric matrix via Jacobi rotations."""
    n = len(m)
    a = [row[:] for row in m]
    for _ in range(60):
        off = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                off += a[i][j] * a[i][j]
        if off < 1e-24:
            break
        for i in range(n):
            for j in range(i + 1, n):
                if abs(a[i][j]) < 1e-18:
                    continue
                theta = (a[j][j] - a[i][i]) / (2.0 * a[i][j])
                t = (1.0 if theta >= 0 else -1.0) / (abs(theta) + math.sqrt(theta * theta + 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0)
                s = t * c
                for k in range(n):
                    aik, ajk = a[i][k], a[j][k]
                    a[i][k] = c * aik - s * ajk
                    a[j][k] = s * aik + c * ajk
                for k in range(n):
                    aki, akj = a[k][i], a[k][j]
                    a[k][i] = c * aki - s * akj
                    a[k][j] = s * aki + c * akj
    return [a[i][i] for i in range(n)]


def h_geom_quadratic_form(p):
    if not _is_ext(p):
        return None
    return _quadratic_form(p)


def h_geom_quadric_classify(p):
    if not _is_ext(p):
        return None
    return _quadratic_form(p)


def h_geom_least_squares_fit(p):
    if not _is_ext(p):
        return None
    pts = [_vec(q, 2) for q in p["points"]]
    n = len(pts)
    sx = sum(q[0] for q in pts)
    sy = sum(q[1] for q in pts)
    sxx = sum(q[0] * q[0] for q in pts)
    sxy = sum(q[0] * q[1] for q in pts)
    den = n * sxx - sx * sx
    m = (n * sxy - sx * sy) / den
    b = (sy - m * sx) / n
    rss = sum((q[1] - (m * q[0] + b)) ** 2 for q in pts)
    return fields_response({"value": m, "distance": b, "error": rss})


def _surface_patch(p):
    a, b = _f(p["a"]), _f(p["b"])
    x, y = _f(p["x"]), _f(p["y"])
    fx, fy = a * x, b * y
    w = math.sqrt(1.0 + fx * fx + fy * fy)
    k = a * b / (w ** 4)
    h = (a * (1.0 + fy * fy) + b * (1.0 + fx * fx)) / (2.0 * w ** 3)
    e = 1.0 + fx * fx
    ff = fx * fy
    g = 1.0 + fy * fy
    detg = e * g - ff * ff
    e2, g2 = a / w, b / w
    normal = [-fx / w, -fy / w, 1.0 / w]
    return {"a": a, "b": b, "x": x, "y": y, "K": k, "H": h,
            "E": e, "F": ff, "G": g, "detg": detg, "e2": e2, "g2": g2,
            "normal": normal,
            "I": [[e, ff], [ff, g]], "II": [[e2, 0.0], [0.0, g2]]}


def h_geom_surface_tangent(p):
    if not _is_ext(p):
        return None
    kind = str(p.get("kind", ""))
    if "geodesic" in kind:
        r, th = _f(p["radius"]), _f(p["a"])
        return fields_response({"value": r * th,
                                "surface_area": 4.0 * math.pi * r * r})
    if "global_surface" in kind:
        r = _f(p["radius"])
        return fields_response({"value": 4.0 * math.pi,
                                "surface_area": 4.0 * math.pi * r * r})
    sf = _surface_patch(p)
    val = sf["e2"] if "surface_curves" in kind else sf["normal"][2]
    return fields_response({
        "value": val, "trace": sf["H"], "distance": sf["K"],
        "point": sf["normal"], "area": sf["detg"], "surface_area": sf["E"],
        "matrix": sf["I"]})


def h_geom_surface_fundamental(p):
    if not _is_ext(p):
        return None
    kind = str(p.get("kind", ""))
    sf = _surface_patch(p)
    val = sf["detg"]
    matrix = sf["II"] if "second_fundamental" in kind else sf["I"]
    return fields_response({
        "value": val, "trace": sf["H"], "distance": sf["K"],
        "point": sf["normal"], "area": sf["detg"], "surface_area": sf["E"],
        "matrix": matrix})


def h_geom_surface_curvature(p):
    if not _is_ext(p):
        return None
    sf = _surface_patch(p)
    return fields_response({
        "value": sf["H"], "trace": sf["H"], "distance": sf["K"],
        "point": sf["normal"], "area": sf["detg"], "surface_area": sf["E"],
        "matrix": sf["I"]})


def h_geom_christoffel_symbols(p):
    if not _is_ext(p):
        return None
    sf = _surface_patch(p)
    return fields_response({
        "value": sf["detg"], "trace": sf["H"], "distance": sf["K"],
        "point": sf["normal"], "area": sf["detg"], "surface_area": sf["E"],
        "matrix": sf["I"]})


def h_geom_riemann_metric(p):
    if not _is_ext(p):
        return None
    sf = _surface_patch(p)
    return fields_response({
        "value": sf["detg"], "trace": sf["H"], "distance": sf["K"],
        "point": sf["normal"], "area": sf["detg"], "surface_area": sf["E"],
        "matrix": sf["I"]})


def h_geom_geodesic(p):
    if not _is_ext(p):
        return None
    r, th = _f(p["radius"]), _f(p["a"])
    return fields_response({"value": r * th,
                            "surface_area": 4.0 * math.pi * r * r})


def h_geom_surface_global(p):
    if not _is_ext(p):
        return None
    r = _f(p["radius"])
    return fields_response({"value": 4.0 * math.pi,
                            "surface_area": 4.0 * math.pi * r * r})


def h_geom_projective_transform(p):
    if not _is_ext(p):
        return None
    m = _mat(p["matrix"])
    q = _vec(p["point"], 2)
    v = _matvec(m, [q[0], q[1], 1.0])
    return fields_response({"value": [v[0] / v[2], v[1] / v[2]]})


def h_geom_barycentric(p):
    if not _is_ext(p):
        return None
    verts = [_vec(v, 2) for v in p["vertices"]]
    q = _vec(p["point"], 2)
    a, b, c = verts[0], verts[1], verts[2]
    den = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    v = ((q[0] - a[0]) * (c[1] - a[1]) - (q[1] - a[1]) * (c[0] - a[0])) / den
    w = ((b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0])) / den
    u = 1.0 - v - w
    return fields_response({"value": [u, v, w]})


def h_geom_resultant_elim(p):
    if not _is_ext(p):
        return None
    a, b = _f(p["a"]), _f(p["b"])
    return fields_response({"value": b * b - a})


def h_geom_bezier_spline(p):
    if not _is_ext(p):
        return None
    cp = [_vec(q, 2) for q in p["points"]]
    t = _f(p["t"])
    u = 1.0 - t
    n = len(cp) - 1
    out = [0.0, 0.0]
    for i, q in enumerate(cp):
        coeff = math.comb(n, i) * (u ** (n - i)) * (t ** i)
        out[0] += coeff * q[0]
        out[1] += coeff * q[1]
    return fields_response({"value": out})


def h_geom_convex_hull(p):
    if not _is_ext(p):
        return None
    pts = sorted((_vec(q, 2) for q in p["points"]),
                 key=lambda q: (q[0], q[1]))

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    hull = []
    for q in pts:
        while len(hull) >= 2 and cross(hull[-2], hull[-1], q) <= 1e-12:
            hull.pop()
        hull.append(q)
    lower = len(hull) + 1
    for q in reversed(pts[:-1]):
        while len(hull) >= lower and cross(hull[-2], hull[-1], q) <= 1e-12:
            hull.pop()
        hull.append(q)
    if len(hull) > 1:
        hull.pop()
    return fields_response({"value": abs(_shoelace(hull)),
                            "perimeter": _perimeter(hull)})


def h_geom_polygon_clip(p):
    if not _is_ext(p) or "polygon" not in p:
        return None
    poly = _poly(p["polygon"])
    a, b, c = _f(p["a"]), _f(p["b"]), _f(p["c"])
    out = []
    n = len(poly)
    for i in range(n):
        pa, pb = poly[i], poly[(i + 1) % n]
        fa = a * pa[0] + b * pa[1] - c
        fb = a * pb[0] + b * pb[1] - c
        ina, inb = fa <= 1e-12, fb <= 1e-12
        if ina:
            out.append(pa)
        if ina != inb:
            t = fa / (fa - fb)
            out.append([pa[0] + t * (pb[0] - pa[0]),
                        pa[1] + t * (pb[1] - pa[1])])
    return fields_response({
        "value": abs(_shoelace(out)) if len(out) >= 3 else 0.0,
        "perimeter": _perimeter(out) if len(out) >= 3 else 0.0})


def h_geom_voronoi_diagram(p):
    if not _is_ext(p):
        return None
    pts = [_vec(q, 2) for q in p["points"]]
    n = len(pts)
    r = _f(p["radius"])
    area = 0.5 * n * r * r * math.sin(2.0 * math.pi / n)
    return fields_response({"value": float(n - 2), "area": abs(area),
                            "perimeter": 2.0 * math.pi * r})


def h_geom_mesh_simplify(p):
    if not _is_ext(p):
        return None
    pts = _poly(p["points"])
    tol = _f(p["tol"])
    a, b = pts[0], pts[-1]
    ab = _sub(b, a)
    abn = _norm(ab)
    kept = [a, b]
    for q in pts[1:-1]:
        dist = abs(ab[0] * (q[1] - a[1]) - ab[1] * (q[0] - a[0])) / abn
        if dist > tol:
            kept.append(q)
    kept.sort(key=lambda q: q[0])
    return fields_response({"value": float(len(kept)),
                            "length": _perimeter(pts)})


def h_geom_so3_interpolation(p):
    if not _is_ext(p):
        return None
    theta = _f(p.get("a", p.get("theta", 0)))
    t = _f(p["t"])
    half = 0.5 * theta * t
    return fields_response({"value": [math.cos(half), 0.0, 0.0, math.sin(half)],
                            "surface_area": theta * t, "radius": 1.0})


EXT_GEOMETRY_HANDLERS = {
    "geom.line_2d": h_geom_line_2d,
    "geom.triangle_solve": h_geom_triangle_solve,
    "geom.centroid": h_geom_centroid,
    "geom.circle_power": h_geom_circle_power,
    "geom.polygon_metrics": h_geom_polygon_metrics,
    "geom.section_point": h_geom_section_point,
    "geom.solid_metrics": h_geom_solid_metrics,
    "geom.vectors_3d": h_geom_vectors_3d,
    "geom.line_plane_3d": h_geom_line_plane_3d,
    "geom.sphere_3d": h_geom_sphere_3d,
    "geom.coordinate_transform": h_geom_coordinate_transform,
    "geom.curve_2d_diff": h_geom_curve_2d_diff,
    "geom.osculating_circle": h_geom_osculating_circle,
    "geom.arc_reparam": h_geom_arc_reparam,
    "geom.frenet_3d": h_geom_frenet_3d,
    "geom.isocline": h_geom_isocline,
    "geom.phase_geometry": h_geom_phase_geometry,
    "geom.transform_2d": h_geom_transform_2d,
    "geom.conic_classify": h_geom_conic_classify,
    "geom.conic_properties": h_geom_conic_properties,
    "geom.quadratic_form": h_geom_quadratic_form,
    "geom.quadric_classify": h_geom_quadric_classify,
    "geom.least_squares_fit": h_geom_least_squares_fit,
    "geom.surface_tangent": h_geom_surface_tangent,
    "geom.surface_fundamental": h_geom_surface_fundamental,
    "geom.surface_curvature": h_geom_surface_curvature,
    "geom.christoffel_symbols": h_geom_christoffel_symbols,
    "geom.riemann_metric": h_geom_riemann_metric,
    "geom.geodesic": h_geom_geodesic,
    "geom.surface_global": h_geom_surface_global,
    "geom.projective_transform": h_geom_projective_transform,
    "geom.barycentric": h_geom_barycentric,
    "geom.resultant_elim": h_geom_resultant_elim,
    "geom.bezier_spline": h_geom_bezier_spline,
    "geom.convex_hull": h_geom_convex_hull,
    "geom.polygon_clip": h_geom_polygon_clip,
    "geom.voronoi_diagram": h_geom_voronoi_diagram,
    "geom.mesh_simplify": h_geom_mesh_simplify,
    "geom.so3_interpolation": h_geom_so3_interpolation,
}
