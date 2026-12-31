#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure geometry handlers for the non-extension geometry corpus.

These handlers cover the classical Euclidean, conic, affine, solid and
differential-geometry operations used outside the generated ``GEO.*``
families.  They use only the Python standard library and SymPy.
"""
from __future__ import annotations

import math

from adapter_protocol import *  # noqa: F401,F403
from adapter_math import *  # noqa: F401,F403
from adapter_geometry_ext import (
    EXT_GEOMETRY_HANDLERS,
    _cross3,
    _dot,
    _f,
    _norm,
    _perimeter,
    _poly,
    _scale,
    _shoelace,
    _sub,
    _vec,
)
from adapter_geometry_diff import DIFF_GEOMETRY
from adapter_analysis import h_geom_resultant_elim as _analysis_resultant_elim


def _solve3(a, b):
    m = [list(a[i]) + [b[i]] for i in range(3)]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(m[r][col]))
        m[col], m[piv] = m[piv], m[col]
        p = m[col][col]
        if abs(p) < 1e-15:
            raise BadRequest("singular 3x3 system")
        for j in range(col, 4):
            m[col][j] /= p
        for r in range(3):
            if r == col:
                continue
            f = m[r][col]
            for j in range(col, 4):
                m[r][j] -= f * m[col][j]
    return [m[i][3] for i in range(3)]


def _seg_dist(p, a, b):
    d = _sub(b, a)
    dd = _dot(d, d)
    t = 0.0 if dd < 1e-30 else max(0.0, min(1.0, _dot(_sub(p, a), d) / dd))
    closest = [a[0] + t * d[0], a[1] + t * d[1]]
    return closest, _norm(_sub(p, closest)), t


def _boundary_dist(p, poly):
    best = float("inf")
    n = len(poly)
    for i in range(n):
        _, d, _ = _seg_dist(p, poly[i], poly[(i + 1) % n])
        best = min(best, d)
    return best


def _inside_poly(p, poly):
    x, y = p
    inside = False
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if (y1 > y) != (y2 > y):
            xin = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
            if x < xin:
                inside = not inside
    return inside


def _location(p, poly):
    db = _boundary_dist(p, poly)
    if db < 1e-9:
        return "boundary", db
    return ("inside" if _inside_poly(p, poly) else "outside"), db


def _centroid(poly):
    signed = 0.0
    cx = cy = 0.0
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        cr = p[0] * q[1] - p[1] * q[0]
        signed += cr
        cx += (p[0] + q[0]) * cr
        cy += (p[1] + q[1]) * cr
    if abs(signed) < 1e-15:
        return [0.0, 0.0]
    return [cx / (3.0 * signed), cy / (3.0 * signed)]


def _is_convex(poly):
    signs = []
    n = len(poly)
    for i in range(n):
        a, b, c = poly[i], poly[(i + 1) % n], poly[(i + 2) % n]
        cr = (b[0] - a[0]) * (c[1] - b[1]) - (b[1] - a[1]) * (c[0] - b[0])
        if abs(cr) > 1e-12:
            signs.append(cr > 0)
    return all(signs) or not any(signs)


def _hull(pts):
    pts = sorted(set((round(q[0], 15), round(q[1], 15)) for q in pts))
    if len(pts) <= 2:
        return [list(q) for q in pts]

    def cr(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower = []
    for q in pts:
        while len(lower) >= 2 and cr(lower[-2], lower[-1], q) <= 1e-12:
            lower.pop()
        lower.append(q)
    upper = []
    for q in reversed(pts):
        while len(upper) >= 2 and cr(upper[-2], upper[-1], q) <= 1e-12:
            upper.pop()
        upper.append(q)
    return [list(q) for q in lower[:-1] + upper[:-1]]


def _clip_convex(subject, clip):
    def area2(poly):
        s = 0.0
        for i in range(len(poly)):
            a, b = poly[i], poly[(i + 1) % len(poly)]
            s += a[0] * b[1] - b[0] * a[1]
        return s

    if area2(clip) < 0:
        clip = list(reversed(clip))
    out = list(subject)
    m = len(clip)
    for i in range(m):
        c1, c2 = clip[i], clip[(i + 1) % m]
        inp = out
        out = []
        if not inp:
            break

        def side(q):
            return (c2[0] - c1[0]) * (q[1] - c1[1]) - (c2[1] - c1[1]) * (q[0] - c1[0])

        for j in range(len(inp)):
            p, q = inp[j], inp[(j + 1) % len(inp)]
            sp, sq = side(p), side(q)
            pin, qin = sp >= -1e-12, sq >= -1e-12
            if pin:
                out.append(p)
            if pin != qin:
                den = sp - sq
                t = sp / den if abs(den) > 1e-30 else 0.0
                out.append([p[0] + t * (q[0] - p[0]),
                            p[1] + t * (q[1] - p[1])])
    return out


def _area_perim(poly):
    if len(poly) < 3:
        return 0.0, 0.0
    return abs(_shoelace(poly)), _perimeter(poly)


def _circum(verts):
    a, b, c = verts[0], verts[1], verts[2]
    det = 2.0 * ((b[0] - a[0]) * (c[1] - a[1]) -
                 (b[1] - a[1]) * (c[0] - a[0]))
    b2 = b[0] * b[0] + b[1] * b[1]
    a2 = a[0] * a[0] + a[1] * a[1]
    c2 = c[0] * c[0] + c[1] * c[1]
    ux = ((b2 - a2) * (c[1] - a[1]) - (c2 - a2) * (b[1] - a[1])) / det
    uy = ((b[0] - a[0]) * (c2 - a2) - (c[0] - a[0]) * (b2 - a2)) / det
    return [ux, uy]


# ---------------------------------------------------------------------------
# Euclidean / polygonal geometry
# ---------------------------------------------------------------------------

def h_geom_point_distance(p):
    a, b = _vec(p["a"], 2), _vec(p["b"], 2)
    return fields_response({
        "distance": _norm(_sub(b, a)),
        "midpoint": [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0]})


def h_geom_section_point(p):
    a, b = _vec(p["a"], 2), _vec(p["b"], 2)
    m, n = _f(p["m"]), _f(p["n"])
    den = m + n
    pt = [(n * a[0] + m * b[0]) / den, (n * a[1] + m * b[1]) / den]
    mid = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0]
    return fields_response({"P": pt, "M": mid})


def h_geom_polygon_metrics(p):
    poly = _poly(p["polygon"])
    area = abs(_shoelace(poly))
    out = {"area": area, "perimeter": _perimeter(poly),
           "centroid": _centroid(poly),
           "convex": "yes" if _is_convex(poly) else "no"}
    if "point" in p:
        out["location"] = _location(_vec(p["point"], 2), poly)[0]
    return fields_response(out)


def h_geom_triangle_solve(p):
    a, b, c = _f(p["a"]), _f(p["b"]), _f(p["c"])
    s = 0.5 * (a + b + c)
    area = math.sqrt(max(0.0, s * (s - a) * (s - b) * (s - c)))
    cl = lambda v: max(-1.0, min(1.0, v))
    A = math.degrees(math.acos(cl((b * b + c * c - a * a) / (2 * b * c))))
    B = math.degrees(math.acos(cl((a * a + c * c - b * b) / (2 * a * c))))
    C = math.degrees(math.acos(cl((a * a + b * b - c * c) / (2 * a * b))))
    return fields_response({"A": A, "B": B, "C": C, "area": area,
                            "perimeter": a + b + c})


def h_geom_betweenness(p):
    a, b, q = _vec(p["a"], 2), _vec(p["b"], 2), _vec(p["p"], 2)
    pq = _norm(_sub(b, a))
    pr = _norm(_sub(q, a))
    rq = _norm(_sub(b, q))
    return fields_response({"PQ": pq, "PR": pr, "RQ": rq,
                            "t": pr / pq if pq > 1e-30 else 0.0})


def h_geom_point_line_projection(p):
    a, b = _vec(p["line_a"], 2), _vec(p["line_b"], 2)
    q = _vec(p["point"], 2)
    d = _sub(b, a)
    t = _dot(_sub(q, a), d) / _dot(d, d)
    f = [a[0] + t * d[0], a[1] + t * d[1]]
    r = [2.0 * f[0] - q[0], 2.0 * f[1] - q[1]]
    return fields_response({"F": f, "R": r, "d": _norm(_sub(q, f))})


def h_geom_point_segment_distance(p):
    a, b, q = _vec(p["a"], 2), _vec(p["b"], 2), _vec(p["point"], 2)
    closest, dist, t = _seg_dist(q, a, b)
    return fields_response({"closest": closest, "distance": dist,
                            "at_endpoint": "yes" if t <= 0.0 or t >= 1.0 else "no"})


def h_geom_point_polygon_distance(p):
    poly = _poly(p["polygon"])
    q = _vec(p["point"], 2)
    loc, db = _location(q, poly)
    inside = loc in ("inside", "boundary")
    return fields_response({"location": loc,
                            "distance": 0.0 if inside else db})


def h_geom_bounding_box(p):
    pts = _poly(p["points"])
    xs = [q[0] for q in pts]
    ys = [q[1] for q in pts]
    xmin, xmax, ymin, ymax = min(xs), max(xs), min(ys), max(ys)
    return fields_response({
        "xmin": xmin, "xmax": xmax, "ymin": ymin, "ymax": ymax,
        "width": xmax - xmin, "height": ymax - ymin,
        "box_area": (xmax - xmin) * (ymax - ymin),
        "box_perimeter": 2.0 * ((xmax - xmin) + (ymax - ymin))})


def h_geom_convex_hull(p):
    hull = _hull(_poly(p["points"]))
    area, per = _area_perim(hull)
    return fields_response({"hull_area": area, "hull_perimeter": per,
                            "value": area, "perimeter": per})


def h_geom_polygon_intersection(p):
    a, b = _poly(p["polygon_a"]), _poly(p["polygon_b"])
    inter = _clip_convex(a, b)
    ia, ip = _area_perim(inter)
    sa = abs(_shoelace(a))
    wa = abs(_shoelace(b))
    return fields_response({"area": ia, "perimeter": ip,
                            "subject_area": sa, "window_area": wa,
                            "removed_area": sa - ia})


def h_geom_polygon_union(p):
    a, b = _poly(p["polygon_a"]), _poly(p["polygon_b"])
    inter = _clip_convex(a, b)
    ia = abs(_shoelace(inter)) if len(inter) >= 3 else 0.0
    sa = abs(_shoelace(a))
    wa = abs(_shoelace(b))
    return fields_response({"area": sa + wa - ia, "subject_area": sa,
                            "window_area": wa, "intersection_area": ia})


def h_geom_segment_intersection(p):
    a, b = _vec(p["a"], 2), _vec(p["b"], 2)
    c, d = _vec(p["c"], 2), _vec(p["d"], 2)
    r, s = _sub(b, a), _sub(d, c)
    den = r[0] * s[1] - r[1] * s[0]
    qp = _sub(c, a)
    if abs(den) < 1e-15:
        return fields_response({"intersection": [0.0, 0.0],
                                "proper_crossing": "no"})
    t = (qp[0] * s[1] - qp[1] * s[0]) / den
    u = (qp[0] * r[1] - qp[1] * r[0]) / den
    pt = [a[0] + t * r[0], a[1] + t * r[1]]
    proper = 1e-12 < t < 1.0 - 1e-12 and 1e-12 < u < 1.0 - 1e-12
    return fields_response({"intersection": pt,
                            "proper_crossing": "yes" if proper else "no"})


# ---------------------------------------------------------------------------
# Lines, circles and triangles
# ---------------------------------------------------------------------------

def h_geom_line_intersection(p):
    a1, b1, c1 = _f(p["a1"]), _f(p["b1"]), _f(p["c1"])
    a2, b2, c2 = _f(p["a2"]), _f(p["b2"]), _f(p["c2"])
    det = a1 * b2 - a2 * b1
    x = (b1 * c2 - b2 * c1) / det
    y = (c1 * a2 - a1 * c2) / det
    return fields_response({"P": [x, y]})


def h_geom_line_pair_relation(p):
    a1, b1 = _f(p["a1"]), _f(p["b1"])
    a2, b2 = _f(p["a2"]), _f(p["b2"])
    det = a1 * b2 - a2 * b1
    nd = a1 * a2 + b1 * b2
    n1, n2 = math.hypot(a1, b1), math.hypot(a2, b2)
    cos_ang = abs(nd) / (n1 * n2) if n1 * n2 > 1e-30 else 1.0
    if abs(det) <= 1e-9 * n1 * n2:
        rel = "parallel"
    elif abs(nd) <= 1e-9 * n1 * n2:
        rel = "perpendicular"
    else:
        rel = "intersecting"
    return fields_response({"det": det, "normal_dot": nd,
                            "relation": rel, "cos_angle": cos_ang})


def h_geom_parallel_line_distance(p):
    a1, b1, c1 = _f(p["a1"]), _f(p["b1"]), _f(p["c1"])
    a2, b2, c2 = _f(p["a2"]), _f(p["b2"]), _f(p["c2"])
    n1 = math.hypot(a1, b1)
    return fields_response({
        "distance": abs(c1 - c2) / n1,
        "scale": math.hypot(a2, b2) / n1})


def h_geom_circle_line_intersection(p):
    a, b, c = _f(p["a"]), _f(p["b"]), _f(p["c"])
    cx, cy = _vec(p["center"], 2)
    r = _f(p["radius"])
    norm = math.hypot(a, b)
    ux, uy = a / norm, b / norm
    signed = (a * cx + b * cy + c) / norm
    foot = [cx - signed * ux, cy - signed * uy]
    half = math.sqrt(max(0.0, r * r - signed * signed))
    px, py = -uy, ux
    return fields_response({
        "I1": [foot[0] + half * px, foot[1] + half * py],
        "I2": [foot[0] - half * px, foot[1] - half * py],
        "chord_length": 2.0 * half,
        "distance_to_line": abs(signed)})


def h_geom_circle_intersection(p):
    c1, c2 = _vec(p["c1"], 2), _vec(p["c2"], 2)
    r1, r2 = _f(p["r1"]), _f(p["r2"])
    d = _norm(_sub(c2, c1))
    ex, ey = (c2[0] - c1[0]) / d, (c2[1] - c1[1]) / d
    aa = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d)
    h = math.sqrt(max(0.0, r1 * r1 - aa * aa))
    base = [c1[0] + aa * ex, c1[1] + aa * ey]
    px, py = -ey, ex
    return fields_response({
        "I1": [base[0] + h * px, base[1] + h * py],
        "I2": [base[0] - h * px, base[1] - h * py]})


def h_geom_circumcenter(p):
    verts = [_vec(q, 2) for q in p["vertices"]]
    o = _circum(verts)
    return fields_response({"O": o, "R": _norm(_sub(o, verts[0]))})


def h_geom_incenter(p):
    a, b, c = [_vec(q, 2) for q in p["vertices"]]
    la, lb, lc = _norm(_sub(c, b)), _norm(_sub(c, a)), _norm(_sub(b, a))
    per = la + lb + lc
    inc = [(la * a[0] + lb * b[0] + lc * c[0]) / per,
           (la * a[1] + lb * b[1] + lc * c[1]) / per]
    area = 0.5 * abs((b[0] - a[0]) * (c[1] - a[1]) -
                     (b[1] - a[1]) * (c[0] - a[0]))
    return fields_response({"I": inc, "r": area / (0.5 * per)})


def h_geom_orthocenter(p):
    verts = [_vec(q, 2) for q in p["vertices"]]
    o = _circum(verts)
    h = [verts[0][0] + verts[1][0] + verts[2][0] - 2.0 * o[0],
         verts[0][1] + verts[1][1] + verts[2][1] - 2.0 * o[1]]
    return fields_response({"H": h})


def h_geom_euler_line(p):
    verts = [_vec(q, 2) for q in p["vertices"]]
    o = _circum(verts)
    g = [sum(q[0] for q in verts) / 3.0,
         sum(q[1] for q in verts) / 3.0]
    h = [verts[0][0] + verts[1][0] + verts[2][0] - 2.0 * o[0],
         verts[0][1] + verts[1][1] + verts[2][1] - 2.0 * o[1]]
    return fields_response({"G": g, "O": o, "H": h})


# ---------------------------------------------------------------------------
# Conics, affine maps, vectors, 3D solids
# ---------------------------------------------------------------------------

def h_geom_conic_properties(p):
    A, B, C = _f(p["a"]), _f(p["b"]), _f(p["c"])
    D, E, F = _f(p["d"]), _f(p["e"]), _f(p["f"])
    if abs(A * C) < 1e-18:
        if abs(A) >= abs(C):
            x0 = -D / (2.0 * A)
            yv = (A * x0 * x0 - F) / E if abs(E) > 1e-15 else 0.0
            p4 = -E / A
            return fields_response({
                "eccentricity": 1.0,
                "focus_1": [x0, yv + p4 / 4.0],
                "latus rectum": abs(p4)})
        y0 = -E / (2.0 * C)
        xv = (C * y0 * y0 - F) / D if abs(D) > 1e-15 else 0.0
        p4 = -D / C
        return fields_response({
            "eccentricity": 1.0,
            "focus_1": [xv + p4 / 4.0, y0],
            "latus rectum": abs(p4)})
    if A * C > 0:
        if A < 0:
            A, C, D, E, F = -A, -C, -D, -E, -F
        x0 = -D / (2.0 * A)
        y0 = -E / (2.0 * C)
        K = A * x0 * x0 + C * y0 * y0 - F
        ax = math.sqrt(max(0.0, K / A))
        ay = math.sqrt(max(0.0, K / C))
        major, minor = max(ax, ay), min(ax, ay)
        cc = math.sqrt(max(0.0, major * major - minor * minor))
        if ax >= ay:
            f1, f2 = [x0 - cc, y0], [x0 + cc, y0]
        else:
            f1, f2 = [x0, y0 - cc], [x0, y0 + cc]
        return fields_response({
            "focus_1": f1, "focus_2": f2,
            "semi-axes": [major, minor],
            "eccentricity": cc / major,
            "latus rectum": 2.0 * minor * minor / major})
    if A < 0:
        A, C, D, E, F = -A, -C, -D, -E, -F
    x0 = -D / (2.0 * A)
    y0 = -E / (2.0 * C)
    K = A * x0 * x0 + C * y0 * y0 - F
    if K > 0:
        ax = math.sqrt(K / A)
        ay = math.sqrt(-K / C)
        cc = math.sqrt(ax * ax + ay * ay)
        f1, f2 = [x0 + cc, y0], [x0 - cc, y0]
        semi = [ax, ay]
        ecc = cc / ax
        lr = 2.0 * ay * ay / ax
    else:
        ay = math.sqrt(-K / C)
        ax = math.sqrt(-K / A)
        cc = math.sqrt(ax * ax + ay * ay)
        f1, f2 = [x0, y0 + cc], [x0, y0 - cc]
        semi = [ay, ax]
        ecc = cc / ay
        lr = 2.0 * ax * ax / ay
    return fields_response({"focus_1": f1, "focus_2": f2,
                            "semi-axes": semi, "eccentricity": ecc,
                            "latus rectum": lr})


def h_geom_transform_2d(p):
    a, b, c, d = _f(p["a"]), _f(p["b"]), _f(p["c"]), _f(p["d"])
    tx, ty = _f(p.get("tx", 0)), _f(p.get("ty", 0))
    px, py = _f(p.get("px", 0)), _f(p.get("py", 0))
    return fields_response({
        "det": a * d - b * c,
        "image_origin": [tx, ty],
        "image_point": [a * px + b * py + tx, c * px + d * py + ty],
        "image_e1": [a + tx, c + ty],
        "image_e2": [b + tx, d + ty]})


def h_geom_vectors_3d(p):
    u = [_f(p["u1"]), _f(p["u2"]), _f(p["u3"])]
    v = [_f(p["v1"]), _f(p["v2"]), _f(p["v3"])]
    dt = _dot(u, v)
    cr = _cross3(u, v)
    vn2 = _dot(v, v)
    proj = [dt / vn2 * x for x in v] if vn2 > 1e-30 else [0.0, 0.0, 0.0]
    out = {"dot": dt, "cross": cr,
           "angle": math.degrees(math.atan2(_norm(cr), dt)),
           "projection": proj}
    if "w1" in p:
        w = [_f(p["w1"]), _f(p["w2"]), _f(p["w3"])]
        vw = _cross3(v, w)
        t3 = _dot(u, vw)
        out.update({"scalar_triple": t3,
                    "vector_triple": _cross3(u, vw),
                    "volume_parallelepiped": abs(t3),
                    "|u x v|": _norm(cr)})
    return fields_response(out)


def h_geom_bezier_spline(p):
    cp = []
    for part in str(p["points"]).split(";"):
        part = part.strip()
        if part:
            cp.append(_vec([x for x in part.split(",")], 2))
    t = _f(p["t"])
    u = 1.0 - t
    n = len(cp) - 1
    point = [0.0, 0.0]
    deriv = [0.0, 0.0]
    for i, q in enumerate(cp):
        coeff = math.comb(n, i) * (u ** (n - i)) * (t ** i)
        point[0] += coeff * q[0]
        point[1] += coeff * q[1]
    for i in range(n):
        coeff = n * math.comb(n - 1, i) * (u ** (n - 1 - i)) * (t ** i)
        deriv[0] += coeff * (cp[i + 1][0] - cp[i][0])
        deriv[1] += coeff * (cp[i + 1][1] - cp[i][1])
    return fields_response({"degree": n, "point": point, "derivative": deriv,
                            "start": cp[0], "end": cp[-1]})


def h_geom_tetrahedron_metrics(p):
    v = [_vec(q, 3) for q in p["vertices"]]
    a, b, c, d = v

    def tri_area(x, y, z):
        return 0.5 * _norm(_cross3(_sub(y, x), _sub(z, x)))

    face = tri_area(a, b, c)
    vol = abs(_dot(_cross3(_sub(b, a), _sub(c, a)), _sub(d, a))) / 6.0
    surf = face + tri_area(a, b, d) + tri_area(a, c, d) + tri_area(b, c, d)
    return fields_response({"face_ABC": face, "volume": vol,
                            "surface_area": surf})


def h_geom_line_plane_3d(p):
    case = str(p.get("case", "line_plane"))
    if case == "line_plane":
        n = [_f(p["nx"]), _f(p["ny"]), _f(p["nz"])]
        L = [_f(p["lx"]), _f(p["ly"]), _f(p["lz"])]
        d = [_f(p["dx"]), _f(p["dy"]), _f(p["dz"])]
        p0 = [_f(p["x0"]), _f(p["y0"]), _f(p["z0"])]
        t = _dot(n, _sub(p0, L)) / _dot(n, d)
        return fields_response({"t": t, "intersection": [L[i] + t * d[i] for i in range(3)]})
    if case == "point_line_3d":
        L = [_f(p["lx"]), _f(p["ly"]), _f(p["lz"])]
        d = [_f(p["dx"]), _f(p["dy"]), _f(p["dz"])]
        q = [_f(p["x0"]), _f(p["y0"]), _f(p["z0"])]
        t = _dot(_sub(q, L), d) / _dot(d, d)
        proj = [L[i] + t * d[i] for i in range(3)]
        return fields_response({"distance": _norm(_sub(q, proj)),
                                "projection": proj, "t": t})
    if case == "plane3points":
        p1 = [_f(p["x1"]), _f(p["y1"]), _f(p["z1"])]
        p2 = [_f(p["x2"]), _f(p["y2"]), _f(p["z2"])]
        p3 = [_f(p["x3"]), _f(p["y3"]), _f(p["z3"])]
        return fields_response({"normal": _cross3(_sub(p2, p1), _sub(p3, p1))})
    if case == "plane_plane":
        n = [_f(p["nx"]), _f(p["ny"]), _f(p["nz"])]
        e = [_f(p["ex"]), _f(p["ey"]), _f(p["ez"])]
        p1 = [_f(p["x1"]), _f(p["y1"]), _f(p["z1"])]
        p2 = [_f(p["x2"]), _f(p["y2"]), _f(p["z2"])]
        d1, d2 = _dot(n, p1), _dot(e, p2)
        n2, e2, ne = _dot(n, n), _dot(e, e), _dot(n, e)
        den = n2 * e2 - ne * ne
        c1 = (d1 * e2 - d2 * ne) / den
        c2 = (d2 * n2 - d1 * ne) / den
        pt = [c1 * n[i] + c2 * e[i] for i in range(3)]
        return fields_response({"direction": _cross3(n, e), "point": pt})
    if case == "skew":
        L = [_f(p["lx"]), _f(p["ly"]), _f(p["lz"])]
        M = [_f(p["mx"]), _f(p["my"]), _f(p["mz"])]
        d = [_f(p["dx"]), _f(p["dy"]), _f(p["dz"])]
        e = [_f(p["ex"]), _f(p["ey"]), _f(p["ez"])]
        r = _sub(L, M)
        a, b, c = _dot(d, d), _dot(d, e), _dot(e, e)
        det = a * c - b * b
        t = (-_dot(d, r) * c + _dot(e, r) * b) / det
        s = (a * _dot(e, r) - b * _dot(d, r)) / det
        f1 = [L[i] + t * d[i] for i in range(3)]
        f2 = [M[i] + s * e[i] for i in range(3)]
        return fields_response({"foot1": f1, "foot2": f2,
                                "distance": _norm(_sub(f1, f2))})
    raise NotSupported(f"unsupported line_plane_3d case {case}")


def h_geom_sphere_3d(p):
    case = str(p.get("case", "plane_circle"))
    if case == "plane_circle":
        c = [_f(p["cx"]), _f(p["cy"]), _f(p["cz"])]
        n = [_f(p["nx"]), _f(p["ny"]), _f(p["nz"])]
        pd, r = _f(p["plane_d"]), _f(p["r"])
        n2 = _dot(n, n)
        signed = (_dot(n, c) + pd) / math.sqrt(n2)
        cc = [c[i] - ((_dot(n, c) + pd) / n2) * n[i] for i in range(3)]
        return fields_response({
            "circle_center": cc,
            "circle_radius": math.sqrt(max(0.0, r * r - signed * signed)),
            "distance_to_plane": abs(signed)})
    if case == "line_sphere":
        c = [_f(p["cx"]), _f(p["cy"]), _f(p["cz"])]
        p0 = [_f(p["x0"]), _f(p["y0"]), _f(p["z0"])]
        d = [_f(p["dx"]), _f(p["dy"]), _f(p["dz"])]
        r = _f(p["r"])
        m = _sub(p0, c)
        aa, bb, cc = _dot(d, d), 2.0 * _dot(d, m), _dot(m, m) - r * r
        disc = math.sqrt(max(0.0, bb * bb - 4.0 * aa * cc))
        t1, t2 = (-bb - disc) / (2.0 * aa), (-bb + disc) / (2.0 * aa)
        return fields_response({
            "t1": t1, "t2": t2,
            "I1": [p0[i] + t1 * d[i] for i in range(3)],
            "I2": [p0[i] + t2 * d[i] for i in range(3)]})
    if case == "through4":
        pts = [[_f(p[f"px{i}"]), _f(p[f"py{i}"]), _f(p[f"pz{i}"])] for i in range(1, 5)]
        p1 = pts[0]
        A = [[2.0 * (pts[i][j] - p1[j]) for j in range(3)] for i in range(1, 4)]
        b = [_dot(pts[i], pts[i]) - _dot(p1, p1) for i in range(1, 4)]
        c = _solve3(A, b)
        return fields_response({"center": c, "radius": _norm(_sub(c, p1))})
    raise NotSupported(f"unsupported sphere_3d case {case}")


CUSTOM_GEOMETRY = {
    "geom.point_distance": h_geom_point_distance,
    "geom.section_point": h_geom_section_point,
    "geom.polygon_metrics": h_geom_polygon_metrics,
    "geom.triangle_solve": h_geom_triangle_solve,
    "geom.betweenness": h_geom_betweenness,
    "geom.point_line_projection": h_geom_point_line_projection,
    "geom.point_segment_distance": h_geom_point_segment_distance,
    "geom.point_polygon_distance": h_geom_point_polygon_distance,
    "geom.bounding_box": h_geom_bounding_box,
    "geom.convex_hull": h_geom_convex_hull,
    "geom.polygon_intersection": h_geom_polygon_intersection,
    "geom.polygon_union": h_geom_polygon_union,
    "geom.segment_intersection": h_geom_segment_intersection,
    "geom.line_intersection": h_geom_line_intersection,
    "geom.line_pair_relation": h_geom_line_pair_relation,
    "geom.parallel_line_distance": h_geom_parallel_line_distance,
    "geom.circle_line_intersection": h_geom_circle_line_intersection,
    "geom.circle_intersection": h_geom_circle_intersection,
    "geom.circumcenter": h_geom_circumcenter,
    "geom.incenter": h_geom_incenter,
    "geom.orthocenter": h_geom_orthocenter,
    "geom.euler_line": h_geom_euler_line,
    "geom.conic_properties": h_geom_conic_properties,
    "geom.transform_2d": h_geom_transform_2d,
    "geom.vectors_3d": h_geom_vectors_3d,
    "geom.bezier_spline": h_geom_bezier_spline,
    "geom.tetrahedron_metrics": h_geom_tetrahedron_metrics,
    "geom.line_plane_3d": h_geom_line_plane_3d,
    "geom.resultant_elim": _analysis_resultant_elim,
    "geom.sphere_3d": h_geom_sphere_3d,
}
CUSTOM_GEOMETRY.update(DIFF_GEOMETRY)


def _make_router(op, custom):
    ext = EXT_GEOMETRY_HANDLERS.get(op)

    def routed(p):
        if str(p.get("_capability", "")).startswith("GEO."):
            return ext(p) if ext is not None else None
        return custom(p)

    return routed


GEOMETRY_HANDLERS = dict(EXT_GEOMETRY_HANDLERS)
for _op, _fn in CUSTOM_GEOMETRY.items():
    GEOMETRY_HANDLERS[_op] = _make_router(_op, _fn)
