#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Shared pure-SymPy expression, number and matrix conversion helpers."""
from __future__ import annotations

from adapter_protocol import *  # noqa: F401,F403


def split_top(s: str, seps: str = ","):
    parts = []
    d = 0
    b = 0
    c = 0
    start = 0
    for i, ch in enumerate(s):
        if ch == "(":
            d += 1
        elif ch == ")":
            d = max(0, d - 1)
        elif ch == "[":
            b += 1
        elif ch == "]":
            b = max(0, b - 1)
        elif ch == "{":
            c += 1
        elif ch == "}":
            c = max(0, c - 1)
        if d == 0 and b == 0 and c == 0 and ch in seps:
            parts.append(s[start:i].strip())
            start = i + 1
    parts.append(s[start:].strip())
    return parts


def split_call(s: str):
    """Parse 'name(args...)' into (name, [arg strings]) or (None, None)."""
    s = s.strip()
    m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*\((.*)\)\s*$", s, re.S)
    if not m:
        return None, None
    name = m.group(1)
    body = m.group(2)
    d = 0
    for i, ch in enumerate(s):
        if ch == "(":
            d += 1
        elif ch == ")":
            d -= 1
            if d == 0 and i != len(s) - 1:
                return None, None
    return name, split_top(body, ",")


def split_equation(s: str):
    """Split a top-level '=' (not ==, <=, >=, !=)."""
    d = b = c = 0
    for i, ch in enumerate(s):
        if ch == "(":
            d += 1
        elif ch == ")":
            d = max(0, d - 1)
        elif ch == "[":
            b += 1
        elif ch == "]":
            b = max(0, b - 1)
        elif ch == "{":
            c += 1
        elif ch == "}":
            c = max(0, c - 1)
        if d or b or c:
            continue
        if ch == "=":
            prev = s[i - 1] if i else ""
            nxt = s[i + 1] if i + 1 < len(s) else ""
            if prev in "<>!=" or nxt == "=":
                continue
            return s[:i].strip(), s[i + 1:].strip()
    return None, None


def top_level_relation(s: str):
    """Find top-level comparison operator, returning (lhs, op, rhs)."""
    d = b = c = 0
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "(":
            d += 1
        elif ch == ")":
            d = max(0, d - 1)
        elif ch == "[":
            b += 1
        elif ch == "]":
            b = max(0, b - 1)
        elif ch == "{":
            c += 1
        elif ch == "}":
            c = max(0, c - 1)
        if d == 0 and b == 0 and c == 0:
            for op in (">=", "<=", "==", ">", "<"):
                if s.startswith(op, i):
                    return s[:i].strip(), op, s[i + len(op):].strip()
        i += 1
    return None


def parse_call_name(s: str):
    m = re.match(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\s*\(", s)
    return m.group(1) if m else None


SYMPY_LOCALS = {
    "i": sp.I,
    "I": sp.I,
    "j": sp.I,
    "J": sp.I,
    "e": sp.E,
    "E": sp.E,
    "ln": sp.log,
    "log": sp.log,
    "inf": sp.oo,
    "oo": sp.oo,
    "infinity": sp.oo,
    "pi": sp.pi,
    "PI": sp.pi,
    "sqrt": sp.sqrt,
    "abs": sp.Abs,
    "Abs": sp.Abs,
    "sin": sp.sin,
    "cos": sp.cos,
    "tan": sp.tan,
    "cot": sp.cot,
    "sec": sp.sec,
    "csc": sp.csc,
    "asin": sp.asin,
    "acos": sp.acos,
    "atan": sp.atan,
    "arcsin": sp.asin,
    "arccos": sp.acos,
    "arctan": sp.atan,
    "sinh": sp.sinh,
    "cosh": sp.cosh,
    "tanh": sp.tanh,
    "asinh": sp.asinh,
    "acosh": sp.acosh,
    "atanh": sp.atanh,
    "exp": sp.exp,
}

TRANSFORMS = standard_transformations + (implicit_multiplication_application, convert_xor)


@lru_cache(maxsize=8192)
def sx(raw: str):
    if raw is None:
        raise BadRequest("missing expression")
    if isinstance(raw, sp.Basic):
        return raw
    s = str(raw).strip()
    if not s:
        raise BadRequest("empty expression")
    s = s.replace("\u2212", "-").replace("\u00b7", "*").replace("\u03c0", "pi")
    return parse_expr(s, local_dict=SYMPY_LOCALS, transformations=TRANSFORMS,
                      evaluate=True)


def sxf(raw: str) -> float:
    v = sx(raw)
    return float(sp.N(v, 17))


def rationalize_expr(e):
    """Replace decimal Floats by exact decimal Rationals for reliable CAS paths."""
    if isinstance(e, sp.MatrixBase):
        return e.applyfunc(rationalize_expr)
    if isinstance(e, sp.Basic):
        repl = {}
        for a in e.atoms(sp.Float):
            try:
                repl[a] = sp.Rational(str(a))
            except Exception:
                repl[a] = sp.nsimplify(a, rational=True, tolerance=1e-12)
        return e.xreplace(repl)
    return e


def fmt_x0_key(x0raw):
    """Format scalar parameter like the oracle's 15-significant-digit value."""
    try:
        x = float(x0raw)
        return format(x, ".15g")
    except Exception:
        return str(x0raw)


def is_num(x) -> bool:
    return bool(getattr(x, "is_number", False))


def to_real_float(x):
    x = sp.N(x, 17)
    if x.free_symbols:
        raise BadRequest(f"not numeric: {x}")
    c = complex(x)
    if abs(c.imag) > 1e-10 * max(1.0, abs(c.real)):
        raise BadRequest(f"not real: {x}")
    return float(c.real)


def complex_str(z):
    if isinstance(z, complex):
        re_, im_ = z.real, z.imag
    elif isinstance(z, (int, float)):
        re_, im_ = float(z), 0.0
    else:
        zz = complex(sp.N(z, 17))
        re_, im_ = zz.real, zz.imag
    if not (math.isfinite(re_) and math.isfinite(im_)):
        if math.isinf(re_) or math.isinf(im_):
            if im_ == 0 or abs(im_) < 1e-12:
                return "inf" if re_ > 0 else "-inf"
    if abs(im_) <= 1e-14 * max(1.0, abs(re_)):
        return fmt_float(re_)
    if abs(re_) <= 1e-14:
        if abs(im_ - 1.0) < 1e-14:
            return "i"
        if abs(im_ + 1.0) < 1e-14:
            return "-i"
        return f"{im_:.17g}*i"
    sign = "+" if im_ >= 0 else "-"
    return f"{re_:.17g}{sign}{abs(im_):.17g}*i"


def fmt_float(v):
    if isinstance(v, int):
        return str(int(v))
    v = float(v)
    if math.isinf(v):
        return "inf" if v > 0 else "-inf"
    if math.isnan(v):
        return "nan"
    if v == int(v) and abs(v) < 1e16:
        return str(int(v))
    return f"{v:.17g}"


def zval(raw):
    if isinstance(raw, (int, float)):
        return complex(raw)
    if isinstance(raw, complex):
        return raw
    if isinstance(raw, str):
        s = raw.strip()
        if not s:
            return 0j
        try:
            v = complex(s.replace(" ", "").replace("i", "j"))
            return v
        except Exception:
            pass
        v = sx(s)
        return complex(sp.N(v, 17))
    v = sx(raw)
    return complex(sp.N(v, 17))


def expr_to_str(e, for_cpp=True, do_simplify=False):
    if do_simplify:
        e = sp.simplify(e)
    s = sp.sstr(e)
    if for_cpp:
        s = s.replace("**", "^")
        s = re.sub(r"\bE\b", "e", s)
        s = re.sub(r"\bAbs\b", "abs", s)
        s = re.sub(r"\bI\b", "i", s)
        s = re.sub(r"\blog\b", "ln", s)
    return s


def sympy_num_json(v):
    """Return native JSON for scalar numeric/symbolic value."""
    if v is sp.true or v == sp.true:
        return True
    if v is sp.false or v == sp.false:
        return False
    v = sp.sympify(v)
    if v.free_symbols:
        return expr_to_str(v)
    if v.is_integer:
        try:
            return int(v)
        except Exception:
            pass
    if v.is_rational:
        if v.q == 1:
            return int(v)
        return float(v)
    if v.is_real is not False:
        try:
            c = complex(sp.N(v, 17))
            if abs(c.imag) < 1e-12:
                return float(c.real)
        except Exception:
            pass
    try:
        return complex_str(complex(sp.N(v, 17)))
    except Exception:
        return expr_to_str(v)


def complex_pair(v):
    if isinstance(v, sp.MatrixBase):
        v = sp.N(v, 17)
    if isinstance(v, sp.Basic):
        try:
            v = complex(sp.N(v, 17))
        except Exception:
            return [0.0, 0.0]
    z = complex(v)
    return [float(z.real), float(z.imag)]


def json_complex_matrix(M):
    if isinstance(M, sp.MatrixBase):
        return [[complex_pair(M[i, j]) for j in range(M.cols)]
                for i in range(M.rows)]
    out = []
    for row in M:
        out.append([complex_pair(z) for z in row])
    return out


def json_real_matrix(M):
    if isinstance(M, sp.MatrixBase):
        rows = []
        for i in range(M.rows):
            row = []
            for j in range(M.cols):
                z = complex(sp.N(M[i, j], 17))
                row.append(float(z.real) if abs(z.imag) < 1e-10 else complex_str(z))
            rows.append(row)
        return rows
    rows = []
    for row in M:
        out = []
        for z in row:
            z = complex(z)
            out.append(float(z.real) if abs(z.imag) < 1e-10 else complex_str(z))
        rows.append(out)
    return rows


def matrix_has_complex(M):
    if isinstance(M, sp.MatrixBase):
        for i in range(M.rows):
            for j in range(M.cols):
                try:
                    if abs(complex(sp.N(M[i, j], 17)).imag) > 1e-10:
                        return True
                except Exception:
                    if M[i, j].has(sp.I):
                        return True
        return False
    for row in M:
        for z in row:
            try:
                if abs(complex(z).imag) > 1e-10:
                    return True
            except Exception:
                pass
    return False


def real_or_complex_matrix_json(M):
    if matrix_has_complex(M):
        return json_complex_matrix(M)
    return json_real_matrix(M)


def json_vec(vals):
    return [to_real_float(v) if not isinstance(v, complex) else complex_str(v)
            for v in vals]


def _numeric_cell_to_sympy(v):
    if isinstance(v, complex):
        return _numeric_cell_to_sympy(v.real) + _numeric_cell_to_sympy(v.imag) * sp.I
    if isinstance(v, bool):
        return sp.Integer(1 if v else 0)
    if isinstance(v, int):
        return sp.Integer(v)
    if isinstance(v, sp.Basic):
        return v
    if isinstance(v, str):
        return sx(v)
    fv = float(v)
    if math.isfinite(fv) and fv.is_integer() and abs(fv) <= 2 ** 53:
        return sp.Integer(int(fv))
    return sp.Float(fv, 17)


def _unwrap_array_like(raw):
    """Unwrap optional binary-frame/numeric-array values without importing them."""
    if hasattr(raw, "array"):
        raw = raw.array
    elif hasattr(raw, "toarray"):
        raw = raw.toarray()
    if hasattr(raw, "tolist"):
        raw = raw.tolist()
    return raw


def parse_matrix_text(raw):
    if isinstance(raw, sp.MatrixBase):
        return raw
    raw = _unwrap_array_like(raw)
    if isinstance(raw, (list, tuple)):
        if raw and not isinstance(raw[0], (list, tuple)):
            return sp.Matrix([[_numeric_cell_to_sympy(v) for v in raw]])
        return sp.Matrix([[_numeric_cell_to_sympy(v) for v in row] for row in raw])
    if raw is None:
        raise BadRequest("missing matrix")
    s = str(raw).strip()
    if s.startswith("[["):
        try:
            import ast
            arr = ast.literal_eval(s)
            return parse_matrix_text(arr)
        except Exception:
            pass
    if s.startswith("[") and s.endswith("]"):
        s = s[1:-1].strip()
    if ";" in s:
        row_strs = split_top(s, ";")
    elif "\n" in s:
        row_strs = [r.strip() for r in s.splitlines() if r.strip()]
    else:
        row_strs = [s]
    rows = []
    for rs in row_strs:
        rs = rs.strip()
        if not rs:
            continue
        if rs.startswith("[") and rs.endswith("]"):
            rs = rs[1:-1]
        if "," in rs:
            cells = split_top(rs, ",")
        elif "&" in rs:
            cells = [c.strip() for c in rs.split("&")]
        else:
            cells = [c for c in rs.split() if c]
        row = [sx(c.strip()) for c in cells if c.strip()]
        if row:
            rows.append(row)
    if not rows:
        raise BadRequest("empty matrix")
    return sp.Matrix(rows)


def parse_vector_text(raw):
    if isinstance(raw, sp.MatrixBase):
        return list(raw)
    raw = _unwrap_array_like(raw)
    if isinstance(raw, (list, tuple)):
        return [sx(x) if isinstance(x, str) else _numeric_cell_to_sympy(x)
                for x in raw]
    s = str(raw).strip()
    if s.startswith("[") and s.endswith("]"):
        s = s[1:-1]
    if "," in s:
        cells = split_top(s, ",")
    elif ";" in s:
        cells = split_top(s, ";")
    else:
        cells = split_top(s, ";")
    return [sx(c) for c in cells if c.strip()]


def fields_response(fields, **extra):
    ans = {"fields": fields}
    ans.update(extra)
    return ans
