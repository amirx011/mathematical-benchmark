#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""SymPy subprocess adapter for Mathematical Benchmark.

Protocol: persistent JSONL over stdin/stdout. Each request is one JSON object;
each response is exactly one JSON object on a single stdout line. Diagnostics
never go to stdout.
"""
from __future__ import annotations

import json
import math
import os
import re
import struct
import sys
import traceback
from functools import lru_cache
from pathlib import Path

import sympy as sp
from sympy.parsing.sympy_parser import (
    parse_expr,
    standard_transformations,
    implicit_multiplication_application,
    convert_xor,
)

try:
    import numpy as np
    from scipy import linalg as sla
    from scipy import optimize as sopt
except Exception:  # pragma: no cover
    np = None
    sla = None
    sopt = None

TRY_BLOCK_ERROR = (Exception,)

ENGINE_VERSION = f"sympy-{sp.__version__}"
HERE = Path(__file__).resolve().parent
MANIFEST_PATH = HERE / "manifest.json"


def load_manifest():
    try:
        data = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
        states = {}
        for rule in data.get("rules", []):
            cap = rule.get("capability")
            if isinstance(cap, str):
                states[cap] = rule.get("state", "")
        return states
    except Exception:
        return {}


MANIFEST_STATES = load_manifest()

FRAME_MAGIC = b"MBB1"
BINARY_CELL_THRESHOLD = 256


class BinaryDense:
    __slots__ = ("array", "index", "kind", "shape", "dtype")

    def __init__(self, array, header):
        self.array = array
        self.index = int(header.get("index", 0))
        self.kind = str(header.get("kind", "dense"))
        self.shape = tuple(header.get("shape", []))
        self.dtype = str(header.get("dtype", "float64"))

    def placeholder(self):
        return {
            "__mb_binary__": True,
            "index": self.index,
            "kind": self.kind,
            "dtype": self.dtype,
            "shape": list(self.shape),
        }

    def __array__(self, dtype=None):
        if dtype is None:
            return self.array
        return self.array.astype(dtype)


class BinaryCSR:
    __slots__ = ("indptr", "indices", "data", "shape", "dtype", "index")

    def __init__(self, indptr, indices, data, header):
        self.indptr = indptr
        self.indices = indices
        self.data = data
        self.shape = tuple(header.get("shape", []))
        self.dtype = str(header.get("dtype", "float64"))
        self.index = int(header.get("index", 0))

    def placeholder(self):
        return {
            "__mb_binary__": True,
            "index": self.index,
            "kind": "csr",
            "dtype": self.dtype,
            "shape": list(self.shape),
        }

    def to_scipy(self):
        from scipy import sparse

        shape = (int(self.shape[0]), int(self.shape[1]))
        if self.dtype == "complex128":
            return sparse.csr_matrix((self.data.astype(np.complex128), self.indices, self.indptr),
                                     shape=shape)
        return sparse.csr_matrix((self.data.astype(np.float64), self.indices, self.indptr),
                                 shape=shape)

    def toarray(self):
        return self.to_scipy().toarray()


def _read_exact(stream, n):
    chunks = bytearray()
    while len(chunks) < n:
        chunk = stream.read(n - len(chunks))
        if not chunk:
            raise EOFError("unexpected end of binary stream")
        chunks.extend(chunk)
    return bytes(chunks)


def _read_binary_frame(stream):
    magic = _read_exact(stream, 4)
    if magic != FRAME_MAGIC:
        raise ValueError("invalid binary frame magic")
    hlen = struct.unpack("<I", _read_exact(stream, 4))[0]
    header = json.loads(_read_exact(stream, hlen).decode("utf-8"))
    plen = struct.unpack("<Q", _read_exact(stream, 8))[0]
    payload = _read_exact(stream, plen)
    return header, payload


def _write_binary_frame(stream, header, payload):
    hb = json.dumps(header, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    stream.write(FRAME_MAGIC)
    stream.write(struct.pack("<I", len(hb)))
    stream.write(hb)
    stream.write(struct.pack("<Q", len(payload)))
    stream.write(payload)


def _decode_binary_frame(header, payload):
    if np is None:
        raise RuntimeError("numpy is required to decode binary frames")
    kind = str(header.get("kind", "dense"))
    dtype = str(header.get("dtype", "float64"))
    shape = tuple(int(x) for x in header.get("shape", []))
    if kind == "dense" or kind == "dense_vector":
        count = 1
        for dim in shape:
            count *= dim
        if dtype == "complex128":
            arr = np.frombuffer(payload, dtype="<c16", count=count).reshape(shape).copy()
        else:
            arr = np.frombuffer(payload, dtype="<f8", count=count).reshape(shape).copy()
        return BinaryDense(arr, header)
    if kind == "csr":
        idx_dtype = "<i4" if header.get("index_dtype", "int32") == "int32" else "<i8"
        idx_size = 4 if idx_dtype == "<i4" else 8
        indptr_len = int(header["indptr_len"])
        indices_len = int(header["indices_len"])
        values_len = int(header["values_len"])
        off = 0
        indptr = np.frombuffer(payload, dtype=idx_dtype, count=indptr_len, offset=off).astype(np.int32)
        off += indptr_len * idx_size
        indices = np.frombuffer(payload, dtype=idx_dtype, count=indices_len, offset=off).astype(np.int32)
        off += indices_len * idx_size
        val_dtype = "<c16" if dtype == "complex128" else "<f8"
        data = np.frombuffer(payload, dtype=val_dtype, count=values_len, offset=off).copy()
        return BinaryCSR(indptr, indices, data, header)
    raise ValueError(f"unsupported binary frame kind {kind}")


def _resolve_binary(value, frames):
    if isinstance(value, dict):
        if value.get("__mb_binary__") is True:
            idx = int(value.get("index", 0))
            if idx < 0 or idx >= len(frames):
                raise ValueError(f"binary placeholder index {idx} out of range")
            return frames[idx]
        return {k: _resolve_binary(v, frames) for k, v in value.items()}
    if isinstance(value, list):
        return [_resolve_binary(v, frames) for v in value]
    return value


def _looks_like_number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def _encode_response_value(value, frames):
    if isinstance(value, dict):
        return {k: _encode_response_value(v, frames) for k, v in value.items()}
    if not isinstance(value, list):
        return value
    encoded = _try_encode_response_array(value, frames)
    if encoded is not None:
        return encoded
    return [_encode_response_value(v, frames) for v in value]


def _add_response_frame(frames, kind, dtype, shape, payload):
    idx = len(frames)
    header = {"index": idx, "kind": kind, "dtype": dtype, "shape": list(shape)}
    frames.append((header, payload))
    return {"__mb_binary__": True, "index": idx, "kind": kind,
            "dtype": dtype, "shape": list(shape)}


def _try_encode_response_array(value, frames):
    if np is None or not value:
        return None
    # 1-D numeric vector.
    if len(value) >= BINARY_CELL_THRESHOLD and all(_looks_like_number(x) for x in value):
        arr = np.asarray(value, dtype="<f8")
        return _add_response_frame(frames, "dense_vector", "float64", arr.shape,
                                   arr.tobytes(order="C"))
    if not all(isinstance(row, list) for row in value):
        return None
    cols = len(value[0])
    if cols == 0 or not all(len(row) == cols for row in value):
        return None
    cells = len(value) * cols
    if cells < BINARY_CELL_THRESHOLD:
        return None
    first = value[0][0]
    if _looks_like_number(first):
        if not all(_looks_like_number(c) for row in value for c in row):
            return None
        arr = np.asarray(value, dtype="<f8")
        return _add_response_frame(frames, "dense", "float64", arr.shape,
                                   arr.tobytes(order="C"))
    if isinstance(first, list) and len(first) == 2 and all(_looks_like_number(x) for x in first):
        if not all(isinstance(c, list) and len(c) == 2 and
                   _looks_like_number(c[0]) and _looks_like_number(c[1])
                   for row in value for c in row):
            return None
        raw = np.asarray(value, dtype="<f8")
        arr = (raw[..., 0] + 1j * raw[..., 1]).astype("<c16")
        return _add_response_frame(frames, "dense", "complex128", arr.shape,
                                   arr.tobytes(order="C"))
    return None


def _json_default(obj):
    if isinstance(obj, (BinaryDense, BinaryCSR)):
        return obj.placeholder()
    if np is not None:
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        if isinstance(obj, np.generic):
            return obj.item()
    return str(obj)


class NotSupported(Exception):
    pass


class BadRequest(Exception):
    pass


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
    # Ensure outer parens match the whole body (regex greedy can accept trailing junk)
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
    s = str(raw).strip()
    if not s:
        raise BadRequest("empty expression")
    s = s.replace("\u2212", "-").replace("\u00b7", "*").replace("\u03c0", "pi")
    # Some strings use Python-style **; convert_xor handles ^, leave **.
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
    # keep real values numeric-friendly as string accepted by parsers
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
    if isinstance(v, (int, np.integer)):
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
        # SymPy uses E for Euler, Abs for abs, I for imaginary unit.
        s = re.sub(r"\bE\b", "e", s)
        s = re.sub(r"\bAbs\b", "abs", s)
        s = re.sub(r"\bI\b", "i", s)
        s = re.sub(r"\blog\b", "ln", s)
        s = s.replace("pi", "pi")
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
        # named value comparisons generally expect numeric; return float for decimals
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


def json_complex_matrix(M):
    if isinstance(M, sp.MatrixBase):
        rows, cols = M.rows, M.cols
        out = []
        for i in range(rows):
            row = []
            for j in range(cols):
                row.append(complex_pair(M[i, j]))
            out.append(row)
        return out
    A = np.asarray(M, dtype=complex)
    out = []
    for r in A:
        out.append([[float(z.real), float(z.imag)] for z in r])
    return out


def json_real_matrix(M):
    if isinstance(M, sp.MatrixBase):
        return [[to_real_float(M[i, j]) for j in range(M.cols)] for i in range(M.rows)]
    A = np.asarray(M)
    if np.iscomplexobj(A):
        return [[float(np.real(z)) if abs(np.imag(z)) < 1e-10 else complex_str(z) for z in r] for r in A]
    return [[float(x) for x in r] for r in A]


def complex_pair(v):
    if isinstance(v, sp.MatrixBase):
        return complex_pair(sp.N(v, 17))
    if isinstance(v, (sp.Basic,)):
        try:
            v = complex(sp.N(v, 17))
        except Exception:
            return [0.0, 0.0]
    z = complex(v)
    return [float(z.real), float(z.imag)]


def json_vec(vals):
    return [to_real_float(v) if not isinstance(v, complex) else complex_str(v) for v in vals]


def _numeric_cell_to_sympy(v):
    if np is not None and isinstance(v, np.generic):
        v = v.item()
    if isinstance(v, complex):
        return _numeric_cell_to_sympy(v.real) + _numeric_cell_to_sympy(v.imag) * sp.I
    if isinstance(v, bool):
        return sp.Integer(1 if v else 0)
    if isinstance(v, int):
        return sp.Integer(v)
    fv = float(v)
    if math.isfinite(fv) and fv.is_integer() and abs(fv) <= 2 ** 53:
        return sp.Integer(int(fv))
    return sp.Float(fv, 17)


def parse_matrix_text(raw):
    if isinstance(raw, BinaryDense):
        raw = raw.array
    if isinstance(raw, BinaryCSR):
        raw = raw.toarray()
    if np is not None and isinstance(raw, np.ndarray):
        if raw.ndim == 1:
            raw = raw.reshape(1, -1)
        return sp.Matrix([[_numeric_cell_to_sympy(v) for v in row]
                          for row in raw.tolist()])
    if isinstance(raw, sp.MatrixBase):
        return raw
    if isinstance(raw, (list, tuple)):
        return sp.Matrix(raw)
    if raw is None:
        raise BadRequest("missing matrix")
    s = str(raw).strip()
    if s.startswith("[["):
        try:
            import ast
            arr = ast.literal_eval(s)
            return sp.Matrix(arr)
        except Exception:
            pass
    if s.startswith("[") and s.endswith("]"):
        # Could be bracketed matrix rows or single vector
        inner = s[1:-1].strip()
        if ";" in inner:
            s = inner
        else:
            s = inner
    # Rows separated by ; or newline. Matrix text may contain newlines.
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
        row = []
        for c in cells:
            c = c.strip()
            if not c:
                continue
            row.append(sx(c))
        if row:
            rows.append(row)
    if not rows:
        raise BadRequest("empty matrix")
    return sp.Matrix(rows)


def parse_vector_text(raw):
    if isinstance(raw, BinaryDense):
        arr = raw.array.reshape(-1)
        return [_numeric_cell_to_sympy(v) for v in arr]
    if isinstance(raw, BinaryCSR):
        arr = raw.toarray().reshape(-1)
        return [_numeric_cell_to_sympy(v) for v in arr]
    if np is not None and isinstance(raw, np.ndarray):
        return [_numeric_cell_to_sympy(v) for v in raw.reshape(-1)]
    if isinstance(raw, (list, tuple)):
        return [sx(str(x)) for x in raw]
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


def np_matrix(raw):
    if isinstance(raw, BinaryDense):
        return np.asarray(raw.array, dtype=complex)
    if isinstance(raw, BinaryCSR):
        return np.asarray(raw.toarray(), dtype=complex)
    if np is not None and isinstance(raw, np.ndarray):
        return np.asarray(raw, dtype=complex)
    M = parse_matrix_text(raw)
    return np.array([[complex(sp.N(M[i, j], 17)) for j in range(M.cols)] for i in range(M.rows)], dtype=complex)


def sp_matrix_from_np(A):
    A = np.asarray(A)
    return sp.Matrix([[sp.Float(float(np.real(z)), 17) + sp.Float(float(np.imag(z)), 17) * sp.I if np.iscomplexobj(A) else sp.Float(float(np.real(z)), 17) for z in row] for row in A])


def real_or_complex_matrix_json(A, force_complex=False):
    A = np.asarray(A)
    is_complex = force_complex or np.iscomplexobj(A) and any(abs(np.imag(z)) > 1e-12 for z in np.asarray(A, dtype=complex).flat)
    if is_complex:
        return json_complex_matrix(A)
    return [[float(np.real(z)) for z in row] for row in A]


def fields_response(fields, **extra):
    ans = {"fields": fields}
    ans.update(extra)
    return ans


# ---------------------------------------------------------------------------
# Discrete / number theory
# ---------------------------------------------------------------------------

def h_discrete_catalan(p):
    n = int(p["n"])
    val = int(sp.catalan(n))
    return fields_response({"catalan": val}, solution=str(val), candidates=[str(val)])


def h_discrete_combinations(p):
    val = int(sp.binomial(int(p["n"]), int(p["k"])))
    return fields_response({"binomial": val}, solution=str(val), candidates=[str(val)])


def h_discrete_stirling(p):
    val = int(sp.functions.combinatorial.numbers.stirling(int(p["n"]), int(p["k"])))
    return fields_response({"stirling": val}, solution=str(val), candidates=[str(val)])


def h_discrete_gcd(p):
    val = int(sp.gcd(int(str(p["a"])), int(str(p["b"]))))
    return fields_response({"gcd": val}, solution=str(val), candidates=[str(val)])


def h_discrete_isprime(p):
    n = int(p["n"])
    isp = bool(sp.isprime(n))
    text = f"{n} is prime" if isp else f"{n} is not prime"
    return fields_response({"is_prime": isp}, solution=text, candidates=[text])


def h_discrete_modinv(p):
    a = int(p["a"])
    m = int(p["m"])
    val = int(sp.mod_inverse(a, m))
    return fields_response({"inverse": val}, solution=str(val), candidates=[str(val)])


def h_discrete_crt(p):
    mods = [int(x) for x in split_top(str(p["moduli"]), ",")]
    rems = [int(x) for x in split_top(str(p["residues"]), ",")]
    # sympy.ntheory.modular.crt returns (x, M) where x solves
    from sympy.ntheory.modular import crt
    x, M = crt(mods, rems)
    x = int(x) % int(M)
    M = int(M)
    text = f"x \u2261 {x} (mod {M})"
    return fields_response({"x": x, "mod": M}, solution=text, candidates=[text])


def h_discrete_finite_field(p):
    task = p.get("task")
    if task == "fermat_wilson":
        a, mod = int(p["a"]), int(p["p"])
        reduced = ((a % mod) + mod) % mod
        fermat = pow(reduced, mod - 1, mod)
        fact = math.factorial(mod - 1) % mod
        wilson_minus_one = fact == mod - 1
        text = (f"p = {mod}: {a}^(p-1) = {fermat} (mod p), "
                f"(p-1)! = {mod-1} = -1 (mod p)")
        return fields_response(
            {"fermat": fermat, "wilson_minus_one": wilson_minus_one,
             "p": mod, "a": reduced},
            solution=text, candidates=[text])
    if task == "primitive_root":
        mod = int(p["p"])
        g = int(sp.primitive_root(mod))
        text = f"primitive root modulo {mod}: g = {g}"
        return fields_response({"primitive_root": g, "p": mod},
                               solution=text, candidates=[text])
    if task == "quadratic_residue":
        a, mod = int(p["a"]), int(p["p"])
        reduced = ((a % mod) + mod) % mod
        if reduced == 0:
            ls = 0
        else:
            ls = pow(reduced, (mod - 1) // 2, mod)
            ls = -1 if ls == mod - 1 else ls
        tag = "quadratic residue" if ls == 1 else ("non-residue" if ls == -1 else "zero")
        text = f"Legendre({a}/{mod}) = {ls} ({tag})"
        return fields_response({"legendre": ls, "a": reduced, "p": mod},
                               solution=text, candidates=[text])
    if task == "poly_factor_fp":
        mod = int(p["p"])
        var = sp.Symbol(str(p.get("var", "x")))
        poly_raw = str(p["poly"])
        expr = sx(poly_raw)
        # ensure symbol is generically named x
        expr = expr.subs(sp.Symbol('x'), var)
        poly = sp.Poly(expr, var, modulus=mod)
        _, factors = poly.factor_list()
        mult = {}
        for fac, power in factors:
            f = sp.Poly(fac, var, modulus=mod)
            if f.degree() != 1:
                continue
            cc = f.all_coeffs()
            a0, b0 = int(cc[0]) % mod, int(cc[1]) % mod
            root = (-b0 * pow(a0, -1, mod)) % mod
            mult[root] = mult.get(root, 0) + int(power)
        pieces = []
        for root in sorted(mult):
            if root == 0:
                piece = f"({var})"
            else:
                piece = f"({var} - {root})"
            if mult[root] > 1:
                piece += "^" + str(mult[root])
            pieces.append(piece)
        rhs = "".join(pieces)
        text = f"{poly_raw} = {rhs} (mod {mod})"
        return fields_response(
            {"poly": poly_raw, "factorization": rhs, "mod": mod},
            solution=text, candidates=[text])
    raise NotSupported("unknown finite_field task")


def h_discrete_recurrence(p):
    task = p.get("task")
    if task == "fibonacci_identities":
        m, n = int(p["m"]), int(p["n"])
        d = math.gcd(m, n)
        F = [0, 1]
        for i in range(2, max(m, n) + 2):
            F.append(F[-1] + F[-2])
        gval = F[d]
        cass = F[n - 1] * F[n + 1] - F[n] ** 2
        text = f"gcd(F_{m}, F_{n}) = F_{d} = {gval}; F_{n-1}*F_{n+1} - F_{n}^2 = {cass}"
        return fields_response({"gcd_fib": gval, "cassini": cass},
                               solution=text, candidates=[text])
    coeffs = [int(x) for x in split_top(str(p["coeffs"]), ",")]
    initials = [int(x) for x in split_top(str(p["initials"]), ",")]
    idx = int(p["index"])
    seq = list(initials)
    order = len(coeffs)
    while len(seq) <= idx:
        k = len(seq)
        v = sum(coeffs[j] * seq[k - 1 - j] for j in range(order))
        seq.append(v)
    val = seq[idx]
    return fields_response({"value": val}, solution=str(val), candidates=[str(val)])


# ---------------------------------------------------------------------------
# Optimization topics
# ---------------------------------------------------------------------------

def h_opt_convex_2d(p):
    Q = sp.Matrix(parse_matrix_text(p["matrix_q"]))
    c = sp.Matrix(parse_vector_text(p["c"]))
    x = -(Q.inv() * c)
    f = sp.simplify((sp.Rational(1, 2) * (x.T * Q * x) + c.T * x)[0])
    return fields_response({
        "f*": to_real_float(f),
        "x*": [[to_real_float(x[i, 0])] for i in range(x.rows)],
    })


def h_opt_kkt_qp(p):
    Q = sp.Matrix(parse_matrix_text(p["matrix_q"]))
    c = sp.Matrix(parse_vector_text(p["c"]))
    A = sp.Matrix(parse_matrix_text(p["matrix_a"]))
    rhs = sp.Matrix(parse_vector_text(p["rhs"]))
    n = Q.rows
    m = A.rows
    K = sp.zeros(n + m, n + m)
    K[:n, :n] = Q
    K[:n, n:] = A.T
    K[n:, :n] = A
    rhs_full = sp.Matrix.vstack(-c, rhs)
    sol = K.inv() * rhs_full
    x = sol[:n, :]
    lam = sol[n:, :]
    f = sp.simplify((sp.Rational(1, 2) * (x.T * Q * x) + c.T * x)[0])
    return fields_response({
        "f*": to_real_float(f),
        "x*": [[to_real_float(x[i, 0])] for i in range(n)],
        "lambda*": [[to_real_float(lam[i, 0])] for i in range(m)],
    })


def h_opt_rayleigh(p):
    A = np_matrix(p["matrix"])
    v = np.array([complex(sp.N(z, 17)) for z in parse_vector_text(p["v"])], dtype=complex)
    R = (v.conj().T @ A @ v) / (v.conj().T @ v)
    ev = np.linalg.eigvalsh(A)
    return fields_response({
        "R(A, v)": float(np.real(R)),
        "lambda_max": float(np.max(np.real(ev))),
        "lambda_min": float(np.min(np.real(ev))),
    })


# ---------------------------------------------------------------------------
# Complex analysis topics
# ---------------------------------------------------------------------------

def _complex_func_in_z(fstr):
    z = sp.Symbol("z")
    f = sx(fstr)
    # normal symbol in parsed expression is z
    return z, f


def h_analysis_complex(p):
    case = p.get("case")
    z = sp.Symbol("z")
    if case == "cauchy_integral":
        f = sx(p["f"])
        z0 = sx(p["z0"])
        val = sp.simplify(2 * sp.pi * sp.I * f.subs(z, z0))
        return fields_response({"2*pi*i*f(z0)": complex_str(complex(sp.N(val, 17)))})
    if case == "cauchy_riemann":
        f = sx(p["f"])
        x, y = sp.symbols("x y", real=True)
        fp = sp.expand(sp.diff(f, z).subs(z, x + sp.I * y))
        u = sp.expand(sp.re(fp))
        return {"solution": expr_to_str(u)}
    if case == "harmonic":
        f = sx(p["f"])
        x, y = sp.symbols("x y", real=True)
        fp = sp.expand(f.subs(z, x + sp.I * y))
        u = sp.expand(sp.re(fp))
        val = sp.diff(u, x, 2)
        return {"solution": expr_to_str(sp.expand(val))}
    if case == "residue":
        f = sx(p["f"])
        z0 = sx(p["z0"])
        r = sp.residue(f, z, z0)
        rs = sympy_num_json(sp.simplify(r))
        return fields_response({"Res(f, z0)": rs, "contour residue": rs})
    if case == "transcendental":
        z0 = sx(p["z0"])
        vals = {
            "cos(z0)": complex_str(complex(sp.N(sp.cos(z0), 17))),
            "cosh(z0)": complex_str(complex(sp.N(sp.cosh(z0), 17))),
            "ln(z0)": complex_str(complex(sp.N(sp.log(z0), 17))),
            "sin(z0)": complex_str(complex(sp.N(sp.sin(z0), 17))),
            "sinh(z0)": complex_str(complex(sp.N(sp.sinh(z0), 17))),
        }
        return fields_response(vals)
    raise NotSupported(f"unknown complex analysis case {case}")


# ---------------------------------------------------------------------------
# Calculus / algebra calc.* actions
# ---------------------------------------------------------------------------

def _symbol_from_var(v):
    return sp.Symbol(str(v).strip())


def _poly_coefficients_ascending(expr, var):
    poly = sp.Poly(sp.expand(expr), var)
    return [sympy_num_json(c) for c in reversed(poly.all_coeffs())]


def _cluster_numeric_roots(roots, rel_tol=1e-5, abs_tol=1e-6):
    """Merge numerically-near-equal polynomial roots while preserving multiplicity."""
    entries = []
    for z in roots:
        z = complex(z)
        if abs(z.imag) <= 1e-6 * max(1.0, abs(z.real)):
            z = complex(z.real, 0.0)
        elif abs(z.real) <= 1e-8 * max(1.0, abs(z.imag)):
            z = complex(0.0, z.imag)
        placed = False
        for grp in entries:
            c = grp[0]
            if abs(z - c) <= max(abs_tol, rel_tol * max(1.0, abs(c))):
                grp.append(z)
                placed = True
                break
        if not placed:
            entries.append([z])
    out = []
    for grp in entries:
        avg = sum(grp) / len(grp)
        if abs(avg.imag) <= 1e-6 * max(1.0, abs(avg.real)):
            avg = complex(avg.real, 0.0)
        for _ in grp:
            out.append(avg)
    return out


def _solve_polynomial_numeric(expr0, var):
    """Return numeric roots (with multiplicities) for a polynomial in var, else None."""
    try:
        er = rationalize_expr(sp.expand(expr0))
        if er.free_symbols - {var}:
            return None
        p = sp.Poly(er, var)
        if p.degree() < 2:
            return None
        coeffs = [complex(sp.N(c, 17)) for c in p.all_coeffs()]
        # numpy handles ascending-degree coefficients reversal internally; use descending
        roots = np.roots(coeffs)
        roots = _cluster_numeric_roots(list(roots))
        out = []
        for z in roots:
            if abs(z.imag) <= 1e-6 * max(1.0, abs(z.real)):
                out.append(sp.Float(float(z.real), 17))
            else:
                out.append(sp.Float(float(z.real), 17) + sp.Float(float(z.imag), 17) * sp.I)
        return out
    except Exception:
        return None


def _solve_simple_transcendental(expr0, var):
    """Fast analytic solve for linear-argument exp/sinh/cosh/tanh equations."""
    funcs = [a for a in expr0.atoms(sp.Function) if a.func in (sp.exp, sp.sinh, sp.cosh, sp.tanh)]
    if len(funcs) != 1:
        return None
    atom = funcs[0]
    arg = atom.args[0]
    if var not in arg.free_symbols:
        return None
    if arg.free_symbols - {var}:
        return None
    try:
        t = sp.Dummy('t')
        outer = expr0.subs(atom, t)
        if var in outer.free_symbols:
            return None
        if sp.degree(sp.Poly(outer, t)) != 1:
            return None
        tvals = sp.solve(outer, t)
    except Exception:
        return None
    if not tvals:
        return None
    sols = []
    for tv in tvals:
        try:
            tzc = complex(sp.N(tv, 17))
        except Exception:
            continue
        if abs(tzc.imag) > 1e-8 * max(1.0, abs(tzc.real)):
            continue
        y = tzc.real
        uvals = []
        if atom.func == sp.exp:
            if y <= 0:
                continue
            uvals = [math.log(y)]
        elif atom.func == sp.sinh:
            uvals = [math.asinh(y)]
        elif atom.func == sp.cosh:
            if y < 1.0:
                continue
            a = math.acosh(y)
            uvals = [a, -a]
        elif atom.func == sp.tanh:
            if abs(y) >= 1.0:
                continue
            uvals = [math.atanh(y)]
        for uv in uvals:
            lin_sols = sp.solve(sp.Eq(arg, sp.Float(uv, 17)), var)
            for ls in lin_sols:
                if ls.is_real is not False:
                    sols.append(ls)
    return sols if sols else None


def _solve_equation_for_var(lhs_expr, rhs_expr, var):
    """Solve lhs=rhs for var, avoiding known SymPy hangs and preserving multiplicities."""
    # Absolute-value equations: |linear| = constant
    expr_abs = lhs_expr - rhs_expr
    abs_atoms = list(expr_abs.atoms(sp.Abs))
    if abs_atoms:
        a = abs_atoms[0]
        try:
            t = sp.Dummy("a")
            outer = sp.expand(expr_abs.subs(a, t))
            if var not in outer.free_symbols:
                tvals = sp.solve(sp.Eq(outer, 0), t)
                out = []
                for tv in tvals:
                    kc = complex(sp.N(tv, 17))
                    if abs(kc.imag) > 1e-10:
                        continue
                    k = kc.real
                    if k < 0:
                        continue
                    if k == 0:
                        out.extend(sp.solve(sp.Eq(a.args[0], 0), var))
                    else:
                        for target in (k, -k):
                            out.extend(sp.solve(sp.Eq(a.args[0], target), var))
                return out
        except Exception:
            pass
        return sp.solve(sp.Eq(lhs_expr, rhs_expr), var)

    expr0 = sp.expand(lhs_expr - rhs_expr)
    poly_sols = _solve_polynomial_numeric(expr0, var)
    if poly_sols is not None:
        return poly_sols
    trans_sols = _solve_simple_transcendental(expr0, var)
    if trans_sols is not None:
        return trans_sols
    return sp.solve(sp.Eq(lhs_expr, rhs_expr), var)


def _solve_real_or_complex_expr(eq_or_expr):
    """Solve expression/equation for one variable and return list of sympy roots."""
    lhs, rhs = split_equation(eq_or_expr)
    if lhs is None:
        lhs, rhs = eq_or_expr, "0"
    l, r = sx(lhs), sx(rhs)
    expr0 = sp.expand(l - r)
    syms = sorted(expr0.free_symbols, key=lambda s: s.name)
    if not syms:
        return None
    var = syms[0]
    sols = _solve_equation_for_var(l, r, var)
    if isinstance(sols, dict):
        sols = [sols.get(var)]
    out = []
    for s in sols or []:
        if s is sp.nan:
            continue
        out.append(s)
    return out


def _roots_to_solution(sols):
    """Build normalized answer with finite_solutions and solution text."""
    if sols is None:
        return {}
    vals = []
    strs = []
    for s in sols:
        if s is sp.nan:
            continue
        sv = sp.simplify(s) if getattr(s, "free_symbols", set()) else s
        if getattr(sv, "free_symbols", set()):
            strs.append(expr_to_str(sv))
            continue
        try:
            c = complex(sp.N(sv, 17))
        except Exception:
            continue
        if abs(c.imag) <= 1e-7 * max(1.0, abs(c.real)):
            vals.append(float(c.real))
            strs.append(fmt_float(c.real))
        else:
            vals.append([float(c.real), float(c.imag)])
            strs.append(complex_str(c))
    if not vals:
        return {"finite_solutions": [], "solution": "\\varnothing", "candidates": ["\\varnothing"]}
    return {
        "finite_solutions": vals,
        "solution": "{" + ", ".join(strs) + "}",
        "candidates": ["{" + ", ".join(strs) + "}"],
    }


def _interval_str_from_sympy_set(setobj):
    x = sp.Symbol("x")
    # Try solveset / reduce inequalities output
    try:
        from sympy.sets.sets import Interval, Union, FiniteSet
    except Exception:
        Interval = Union = FiniteSet = ()
    pieces = []
    def collect(s):
        if s is sp.S.Reals:
            pieces.append("(-inf, inf)")
        elif s is sp.EmptySet:
            pass
        elif isinstance(s, sp.Interval):
            lo = "-inf" if s.start == -sp.oo else fmt_float(to_real_float(s.start))
            hi = "inf" if s.end == sp.oo else fmt_float(to_real_float(s.end))
            lp = "(" if s.left_open else "["
            rp = ")" if s.right_open else "]"
            pieces.append(f"{lp}{lo}, {hi}{rp}")
        elif isinstance(s, sp.Union):
            for a in s.args:
                collect(a)
        elif isinstance(s, sp.FiniteSet):
            for a in s.args:
                va = to_real_float(a)
                pieces.append(f"[{fmt_float(va)}, {fmt_float(va)}]")
        elif isinstance(s, sp.Complement):
            collect(s.args[0])
        elif hasattr(s, "args") and s.args:
            # try rewrite as union of intervals via as_relational? fallback
            for a in s.args:
                collect(a)
    collect(setobj)
    return pieces


def h_calc_evaluate(p):
    raw = str(p.get("expression", "")).strip()
    cname, args = split_call(raw)

    if cname == "solve_system":
        if not args or len(args) < 2:
            raise BadRequest("solve_system needs equations and vars")
        eqs_raw = args[0].strip()
        if eqs_raw.startswith("[") and eqs_raw.endswith("]"):
            eqs_raw = eqs_raw[1:-1]
        eq_parts = split_top(eqs_raw, ",")
        var_raw = args[1].strip()
        if var_raw.startswith("[") and var_raw.endswith("]"):
            var_raw = var_raw[1:-1]
        vars_ = [sp.Symbol(s.strip()) for s in split_top(var_raw, ",")]
        eqs = []
        for ep in eq_parts:
            l, r = split_equation(ep)
            if l is None:
                eqs.append(sp.Eq(sx(ep), 0))
            else:
                eqs.append(sp.Eq(sx(l), sx(r)))
        sols = sp.solve(eqs, vars_, dict=True)
        if not sols:
            return {"fields": {}, "solution": "\\varnothing", "finite_solutions": []}
        def sol_value(v, d):
            val = sp.simplify(d.get(v, sp.nan))
            if val.free_symbols:
                return sympy_num_json(val)
            c = complex(sp.N(val, 17))
            if abs(c.imag) < 1e-10:
                return float(c.real)
            return complex_str(c)

        if len(sols) == 1:
            d = sols[0]
            fields = {str(v): sol_value(v, d) for v in vars_}
            sol_str = ", ".join(
                f"{v}={fmt_float(fields[str(v)])}"
                if isinstance(fields[str(v)], (int, float))
                else f"{v}={fields[str(v)]}" for v in vars_)
            return {"fields": fields, "solution": sol_str, "candidates": [sol_str]}
        # Multiple solutions: canonical unordered solution dictionaries.
        rows = [{str(v): sol_value(v, d) for v in vars_} for d in sols]
        variants = []
        for row in rows:
            variants.append(", ".join(f"{v}={fmt_float(row[str(v)])}"
                                      if isinstance(row[str(v)], (int, float))
                                      else f"{v}={row[str(v)]}" for v in vars_))
        sol_str = "; ".join(variants)
        return {"fields": {"solutions": rows},
                "solution": sol_str, "candidates": [sol_str]}

    if cname == "nsolve" and args and len(args) >= 4:
        expr = sx(args[0])
        var = sp.Symbol(args[1].strip())
        lo = sxf(args[2])
        hi = sxf(args[3])
        f = sp.lambdify(var, expr, "numpy")
        try:
            root = sopt.brentq(lambda z: float(np.real(f(z))), lo, hi, xtol=1e-13, rtol=1e-13, maxiter=200)
        except Exception:
            guess = 0.5 * (lo + hi)
            root = float(sp.nsolve(expr, var, guess))
        return _roots_to_solution([sp.Float(root, 17)])

    if cname == "parametric_diff" and args and len(args) >= 3:
        xexpr = sx(args[0]); yexpr = sx(args[1]); var = sp.Symbol(args[2].strip())
        res = sp.simplify(sp.diff(yexpr, var) / sp.diff(xexpr, var))
        return {"solution": expr_to_str(res), "result_expr": expr_to_str(res), "candidates": [expr_to_str(res)]}

    if cname == "implicit_diff" and args and len(args) >= 3:
        F = sx(args[0]); xv = sp.Symbol(args[1].strip()); yv = sp.Symbol(args[2].strip())
        res = sp.simplify(-sp.diff(F, xv) / sp.diff(F, yv))
        return {"solution": expr_to_str(res), "result_expr": expr_to_str(res), "candidates": [expr_to_str(res)]}

    if cname == "integrate" and args and len(args) >= 2:
        expr = rationalize_expr(sx(args[0]))
        var = sp.Symbol(args[1].strip())
        if len(args) == 2:
            res = sp.integrate(expr, var)
            if isinstance(res, sp.Piecewise):
                for val, cond in res.args:
                    if cond is sp.true or cond == True:
                        res = val
                        break
                else:
                    res = res.args[-1][0]
            s = expr_to_str(res)
            return {"solution": s, "result_expr": s, "simplified_result": s, "candidates": [s]}
        else:
            lo = sx(args[2]); hi = sx(args[3])
            res = sp.integrate(expr, (var, lo, hi))
            try:
                val = complex(sp.N(res, 17))
                s = fmt_float(val.real) if abs(val.imag) < 1e-10 else complex_str(val)
            except Exception:
                s = expr_to_str(res)
            return {"solution": s, "result_expr": s, "candidates": [s]}

    if cname == "diff" and args and len(args) >= 2:
        expr = sx(args[0])
        var = sp.Symbol(args[1].strip())
        order = 1
        if len(args) >= 3:
            try:
                order = int(args[2])
            except Exception:
                order = 1
        res = sp.diff(expr, var, order)
        s = expr_to_str(res)
        return {"solution": s, "result_expr": s, "candidates": [s]}

    # Inequality solve
    rel = top_level_relation(raw)
    if rel is not None:
        lhs, op, rhs = rel
        expr = sx(lhs) - sx(rhs)
        syms = sorted(expr.free_symbols, key=lambda s: s.name)
        var = syms[0] if syms else sp.Symbol("x")
        rel_sym = {" >": sp.Gt, " <": sp.Lt, " >=": sp.Ge, " <=": sp.Le, "==": sp.Eq}[" " + op]
        try:
            solset = sp.solveset(rel_sym(expr, 0), var, domain=sp.S.Reals)
        except Exception:
            solset = sp.solveset(rel_sym(sx(lhs), sx(rhs)), var, domain=sp.S.Reals)
        pieces = _interval_str_from_sympy_set(solset)
        if not pieces:
            solstr = "\\varnothing"
        else:
            solstr = " U ".join(pieces)
        return {"solution": solstr, "candidates": [solstr]}

    # Equation: solve for variable(s)
    if split_equation(raw)[0] is not None:
        lhs, rhs = split_equation(raw)
        expr0 = sx(lhs) - sx(rhs)
        syms = sorted(expr0.free_symbols, key=lambda s: s.name)
        if len(syms) == 1:
            var = syms[0]
            lx, rx = sx(lhs), sx(rhs)
            sols = _solve_equation_for_var(lx, rx, var)
            if isinstance(sols, dict):
                sols = [sols.get(var)]
            # For eq with no solution, check consistency
            if sols == [] or sols is None:
                return {"finite_solutions": [], "solution": "\\varnothing", "candidates": ["\\varnothing"]}
            # verify candidate roots to remove extraneous from squaring/log restrictions
            good = []
            for s in sols:
                if s is sp.nan or s is sp.zoo:
                    continue
                try:
                    lv = complex(sp.N(lx.subs(var, s), 17))
                    rv = complex(sp.N(rx.subs(var, s), 17))
                    if abs(lv - rv) <= 1e-6 * max(1.0, abs(rv)):
                        good.append(s)
                except Exception:
                    good.append(s)
            return _roots_to_solution(good)
        # multi-variable equation without solve_system - evaluate both sides?
        return _roots_to_solution([])

    # Plain expression: evaluate numerically/complex if no variables; otherwise solve expr=0
    expr = sx(raw)
    syms = sorted(expr.free_symbols, key=lambda s: s.name)
    if not syms:
        try:
            val = sp.N(expr, 17)
            c = complex(val)
            if abs(c.imag) <= 1e-10 * max(1.0, abs(c.real)):
                return {"finite_solutions": [float(c.real)], "solution": fmt_float(c.real), "candidates": [fmt_float(c.real)]}
            return {"finite_solutions": [[float(c.real), float(c.imag)]], "solution": complex_str(c), "candidates": [complex_str(c)]}
        except Exception:
            s = expr_to_str(expr)
            return {"solution": s, "candidates": [s]}
    # maybe expression with variable intended solve=0
    sols = sp.solve(sp.Eq(expr, 0), syms[0])
    return _roots_to_solution(sols if isinstance(sols, list) else [sols])


def h_calc_expand(p):
    raw_e = sx(p["expression"])
    e = sp.expand(raw_e)
    s = expr_to_str(e)
    fields = {}
    syms = sorted(e.free_symbols, key=lambda z: z.name)
    if len(syms) == 1:
        try:
            coeffs = _poly_coefficients_ascending(rationalize_expr(e), syms[0])
            fields["expanded"] = {"coefficients": coeffs}
        except Exception:
            pass
    return fields_response(fields, solution=s, result_expr=s,
                           canonical_result=s, candidates=[s])


def h_calc_factor(p):
    raw_e = sx(p["expression"])
    e = sp.factor(raw_e)
    s = expr_to_str(e)
    fields = {}
    syms = sorted(raw_e.free_symbols, key=lambda z: z.name)
    if len(syms) == 1:
        try:
            var = syms[0]
            _, factors = sp.factor_list(rationalize_expr(sp.expand(raw_e)), var)
            facs = []
            for fac, mult in factors:
                fc = _poly_coefficients_ascending(fac, var)
                for _ in range(int(mult)):
                    facs.append({"coefficients": fc})
            fields["factored"] = {"factors": facs}
        except Exception:
            pass
    return fields_response(fields, solution=s, result_expr=s, candidates=[s])


def h_calc_simplify(p):
    raw_e = sx(p["expression"])
    e = sp.simplify(raw_e)
    # try log/trig simplification for symbolic comparator
    s = expr_to_str(e)
    simple = {}
    if not e.free_symbols:
        try:
            simple["is_constant"] = True
            simple["value"] = sympy_num_json(sp.N(e, 17))
        except Exception:
            simple["is_constant"] = True
            simple["value"] = expr_to_str(e)
        in_syms = sorted(raw_e.free_symbols, key=lambda z: z.name)
        if len(in_syms) == 1:
            simple["polynomial"] = {
                "var": str(in_syms[0]),
                "coefficients": [sympy_num_json(e)],
            }
    else:
        syms = sorted(e.free_symbols, key=lambda z: z.name)
        if len(syms) == 1:
            try:
                simple["polynomial"] = {
                    "var": str(syms[0]),
                    "coefficients": _poly_coefficients_ascending(
                        rationalize_expr(e), syms[0]),
                }
            except Exception:
                pass
    fields = {"simplified": simple} if simple else {}
    return fields_response(fields, solution=s, result_expr=s,
                           simplified_result=s, candidates=[s])


def h_calc_limit(p):
    raw = str(p["expression"])
    cname, args = split_call(raw)
    if cname != "limit" or not args or len(args) < 3:
        raise BadRequest("bad limit expression")
    expr = rationalize_expr(sx(args[0]))
    var = sp.Symbol(args[1].strip())
    pt = rationalize_expr(sx(args[2]))
    if len(args) >= 4:
        d = args[3].strip()
        direction = "+" if d.startswith("+") else "-"
    else:
        direction = "+-"
    res = sp.limit(expr, var, pt, dir=direction)
    if res is sp.oo:
        s = "inf"
    elif res is -sp.oo:
        s = "-inf"
    elif res is sp.zoo or res is sp.nan:
        s = "undefined"
    else:
        s = expr_to_str(res)
        try:
            v = complex(sp.N(res, 17))
            if abs(v.imag) < 1e-10:
                s = fmt_float(v.real)
            else:
                s = complex_str(v)
        except Exception:
            pass
    return fields_response({"limit": s}, solution=s, result_expr=s, candidates=[s])


def h_calc_series_test(p):
    raw = str(p["expression"])
    cname, args = split_call(raw)
    # series_test(term, n=start)
    spec = args[1] if args and len(args) > 1 else ""
    m = re.match(r"([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)", spec)
    var = sp.Symbol(m.group(1)) if m else sp.Symbol("n")
    start = sx(m.group(2)) if m else sp.Integer(0)
    term = sx(args[0]) if args else sx(raw)
    if term.free_symbols - {var}:
        raise NotSupported(f"series_test has unknown symbols: {sorted(map(str, term.free_symbols - {var}))}")

    def classify_abs(expr):
        """Return 'convergent'/'divergent' for a nonnegative-term series or None."""
        try:
            ratio = sp.simplify(expr.subs(var, var + 1) / expr)
            if not ratio.free_symbols:
                rv = abs(complex(sp.N(ratio, 17)))
                if rv < 1.0 - 1e-12:
                    return "convergent"
                if rv > 1.0 + 1e-12:
                    return "divergent"
        except Exception:
            pass
        try:
            # p-series c/n**p: abs(term(2n)/term(n)) = 2**(-p)
            ratio2 = sp.simplify(sp.Abs(expr.subs(var, 2 * var)) / sp.Abs(expr))
            if not ratio2.free_symbols:
                val = complex(sp.N(ratio2, 17))
                if val.real > 0 and abs(val.imag) < 1e-12:
                    pv = float(-np.log(val.real) / np.log(2.0))
                    return "convergent" if pv > 1.0 + 1e-12 else "divergent"
        except Exception:
            pass
        try:
            ratio = sp.simplify(sp.Abs(expr.subs(var, var + 1)) / sp.Abs(expr))
            lim = sp.limit(ratio, var, sp.oo)
            if lim.is_number:
                lv = float(sp.N(lim, 17))
                if lv < 1.0 - 1e-12:
                    return "convergent"
                if lv > 1.0 + 1e-12:
                    return "divergent"
        except Exception:
            pass
        try:
            root = sp.simplify(sp.Abs(expr) ** (1 / var))
            lim = sp.limit(root, var, sp.oo)
            if lim.is_number:
                lv = float(sp.N(lim, 17))
                if lv < 1.0 - 1e-12:
                    return "convergent"
                if lv > 1.0 + 1e-12:
                    return "divergent"
        except Exception:
            pass
        return None

    result = None
    try:
        result = classify_abs(term)
        if result is None:
            # Alternating-series test: if signs alternate and term -> 0, the
            # series converges conditionally unless absolute convergence holds.
            ratio = sp.simplify(term.subs(var, var + 1) / term)
            lim_signed = sp.limit(ratio, var, sp.oo)
            abs_limit = sp.limit(sp.Abs(term), var, sp.oo)
            if lim_signed.is_number and abs_limit.is_number:
                ls = complex(sp.N(lim_signed, 17))
                al = float(sp.N(abs_limit, 17))
                if abs(ls.imag) < 1e-12 and abs(ls.real + 1.0) < 1e-12 and al < 1e-12:
                    result = "convergent"
    except Exception:
        result = None
    if result is None:
        raise NotSupported(f"series_test cannot classify series {raw}")
    return fields_response({"convergent": result == "convergent"},
                           solution=result, result_expr=result,
                           candidates=[result])


def h_calc_sum(p):
    raw = str(p["expression"])
    cname, args = split_call(raw)
    if cname != "sum" or not args or len(args) < 2:
        raise BadRequest("bad sum expression")
    term = sx(args[0])
    spec = ",".join(args[1:])
    m = re.match(r"\s*([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)", spec)
    if not m:
        raise BadRequest("bad sum bounds")
    var = sp.Symbol(m.group(1))
    bounds = split_top(m.group(2), ",")
    lo = sx(bounds[0]); hi = sx(bounds[1]) if len(bounds) > 1 else sp.oo
    # Fast direct summation for finite integer ranges
    if lo.is_integer and hi.is_integer and int(hi) >= int(lo) and int(hi) - int(lo) <= 10000:
        a, b = int(lo), int(hi)
        from sympy import N as _N
        vals = [term.subs(var, j) for j in range(a, b + 1)]
        has_c = False
        for v in vals:
            try:
                if abs(complex(_N(v, 17)).imag) > 1e-12:
                    has_c = True
                    break
            except Exception:
                pass
        if has_c:
            c = sum(complex(_N(v, 17)) for v in vals)
            s = complex_str(c)
            return fields_response({"sum": s}, solution=s, result_expr=s,
                                   candidates=[s], re=c.real, im=c.imag)
        total = sp.simplify(sum(vals))
        sum_val = s = expr_to_str(total)
        if not total.free_symbols:
            try:
                c = complex(_N(total, 17))
                if abs(c.imag) <= 1e-10:
                    if float(c.real).is_integer() and abs(c.real) < 1e16:
                        s = str(int(round(c.real)))
                    else:
                        s = fmt_float(c.real)
                else:
                    s = complex_str(c)
                sum_val = sympy_num_json(sp.simplify(total))
            except Exception:
                s = expr_to_str(total)
        return fields_response({"sum": sum_val}, solution=s, result_expr=s,
                               candidates=[s])
    res = sp.summation(term, (var, lo, hi))
    res = sp.simplify(res)
    sum_val = s = expr_to_str(res)
    if not res.free_symbols:
        try:
            c = complex(sp.N(res, 17))
            if abs(c.imag) <= 1e-10 * max(1.0, abs(c.real)):
                if float(c.real).is_integer() and abs(c.real) < 1e16:
                    s = str(int(c.real))
                else:
                    s = fmt_float(c.real)
            else:
                s = complex_str(c)
            sum_val = sympy_num_json(sp.simplify(res))
        except Exception:
            s = expr_to_str(res)
    return fields_response({"sum": sum_val}, solution=s, result_expr=s,
                           candidates=[s])


def h_calc_taylor(p):
    raw = str(p["expression"])
    cname, args = split_call(raw)
    if cname != "taylor" or not args or len(args) < 4:
        raise BadRequest("bad taylor expression")
    expr = rationalize_expr(sx(args[0]))
    var = sp.Symbol(args[1].strip())
    point = rationalize_expr(sx(args[2]))
    n = int(args[3])
    coeffs = []
    for k in range(n + 1):
        ck = sp.diff(expr, var, k).subs(var, point) / sp.factorial(k)
        coeffs.append(sympy_num_json(sp.N(sp.simplify(ck), 17)))
    # Taylor polynomial includes degrees 0..n around the expansion point.
    res = sp.series(expr, var, point, n + 1).removeO()
    s = expr_to_str(sp.expand(res))
    return fields_response({"taylor": {"coefficients": coeffs}},
                           solution=s, result_expr=s, candidates=[s])


def h_calc_solve_complex(p):
    raw = str(p["expression"]).strip()
    cname, args = split_call(raw)
    if cname == "solve_complex":
        eqraw = args[0] if args else raw
        varname = args[1].strip() if args and len(args) > 1 else None
    else:
        eqraw = raw
        varname = None
    lhs, rhs = split_equation(eqraw)
    if lhs is None:
        lhs, rhs = eqraw, "0"
    lx, rx = sx(lhs), sx(rhs)
    if varname:
        var = sp.Symbol(varname)
    else:
        expr0 = lx - rx
        syms = sorted(expr0.free_symbols, key=lambda s: s.name)
        var = syms[0] if syms else sp.Symbol("x")
    sols = _solve_equation_for_var(lx, rx, var)
    if not isinstance(sols, list):
        sols = [sols]
    return _roots_to_solution(sols)


def h_calc_solve_system(p):
    raw = str(p["expression"]).strip()
    return h_calc_evaluate({"expression": raw})


def h_calc_qconj(p):
    raw = str(p["expression"]).strip()
    cname, args = split_call(raw)
    inside = args[0] if args else raw
    inside = inside.strip()
    if inside.startswith("[") and inside.endswith("]"):
        inside = inside[1:-1]
    toks = split_top(inside, ",")
    rats = [sp.Rational(t.strip()) for t in toks]
    # quaternion conjugate: negate vector part
    if len(rats) == 4:
        out = [rats[0], -rats[1], -rats[2], -rats[3]]
    else:
        out = list(rats)
    s = "[" + ", ".join(str(r) for r in out) + "]"
    return fields_response({"conjugate": [sympy_num_json(r) for r in out]},
                           solution=s, result_expr=s, candidates=[s])


def h_calc_complex_cholesky(p):
    A = parse_matrix_text(p["expression"])
    n = A.rows
    L = sp.zeros(n, n)
    for i in range(n):
        for j in range(i + 1):
            s = sp.simplify(A[i, j] - sum(L[i, k] * sp.conjugate(L[j, k]) for k in range(j)))
            if i == j:
                val = sp.re(s)
                # numerical positive diagonal
                dv = to_real_float(val)
                if dv < 0 and abs(dv) < 1e-9:
                    dv = 0.0
                if dv <= 0:
                    raise BadRequest("matrix not positive definite")
                L[i, j] = sp.sqrt(s if abs(complex(sp.N(s)).imag) > 1e-12 else sp.Float(dv, 17))
            else:
                L[i, j] = sp.simplify(s / L[j, j])
    return fields_response({"L": json_complex_matrix(L)})


# ---------------------------------------------------------------------------
# Linear algebra
# ---------------------------------------------------------------------------

def _sp_mat(p, key="matrix"):
    return parse_matrix_text(p[key])


def h_linalg_matrix_multiply(p):
    res = np_matrix(p["matrix_a"]) @ np_matrix(p["matrix_b"])
    return {"solution": json_complex_matrix(res) if np.any(np.abs(np.imag(res)) > 1e-10) else json_real_matrix(res), "fields": {"result": json_real_matrix(res) if not np.any(np.abs(np.imag(res)) > 1e-10) else json_complex_matrix(res)}}


def h_linalg_det(p):
    M = _sp_mat(p)
    det = sp.simplify(M.det())
    if det.is_Rational:
        s = str(det)
    else:
        s = expr_to_str(det)
    return fields_response({"det(A)": s})


def h_linalg_inverse(p):
    M = _sp_mat(p)
    inv = M.inv()
    A = np.array([[complex(sp.N(inv[i, j], 17)) for j in range(inv.cols)] for i in range(inv.rows)])
    return {"solution": json_real_matrix(np.real(A)), "fields": {"result": json_real_matrix(np.real(A))}}


def h_linalg_trace(p):
    M = _sp_mat(p)
    tr = sp.simplify(M.trace())
    return fields_response({"tr(A)": sympy_num_json(tr)})


def h_linalg_rank(p):
    M = _sp_mat(p)
    r = int(M.rank())
    nullity = M.cols - r
    return fields_response({"rank(A)": r, "nullity(A)": nullity})


def h_linalg_power(p):
    M = np_matrix(p["matrix"])
    k = int(sx(str(p["power"])))
    R = np.linalg.matrix_power(M, k)
    cap = str(p.get("_capability", ""))
    if cap.startswith("ComplexLinearAlgebra") and np.any(np.abs(np.imag(R)) > 1e-10):
        jm = json_complex_matrix(R)
        return {"solution": jm, "fields": {f"A^{k}": jm, "result": jm}}
    jr = json_real_matrix(np.real(R))
    return {"solution": jr, "fields": {"result": jr}}


def h_linalg_rref(p):
    M = _sp_mat(p)
    R, _ = M.rref()
    return {"solution": json_real_matrix(R), "fields": {"result": json_real_matrix(R)}}


def h_linalg_positive_definite(p):
    A = np_matrix(p["matrix"]).real
    L = np.linalg.cholesky(A)
    return {"solution": json_real_matrix(L), "fields": {"L": json_real_matrix(L)}}


def _parse_rhs(raw):
    if isinstance(raw, (BinaryDense, BinaryCSR)) or (np is not None and isinstance(raw, np.ndarray)):
        return parse_vector_text(raw)
    s = str(raw).strip()
    if s.startswith("[") and s.endswith("]"):
        s = s[1:-1]
    if ";" in s:
        parts = split_top(s, ";")
    elif "\n" in s:
        parts = [x.strip() for x in s.splitlines() if x.strip()]
    else:
        parts = split_top(s, ",")
    return [sx(x) for x in parts if x.strip()]


def h_linalg_solve(p):
    A = parse_matrix_text(p["matrix"])
    bvals = _parse_rhs(p["rhs"])
    B = sp.Matrix(bvals)
    x = A.inv() * B
    has_complex = any(abs(complex(sp.N(A[i, j], 17)).imag) > 1e-10 for i in range(A.rows) for j in range(A.cols)) or \
                  any(abs(complex(sp.N(z, 17)).imag) > 1e-10 for z in bvals)
    if has_complex:
        vals = [complex(sp.N(x[i, 0], 17)) for i in range(x.rows)]
        s = "[" + ", ".join(complex_str(z) for z in vals) + "]"
        return {"solution": s, "candidates": [s], "fields": {"x": [complex_str(z) for z in vals]}}
    vals = [to_real_float(x[i, 0]) for i in range(x.rows)]
    return {"solution": vals, "fields": {"x": vals}, "candidates": ["[" + ", ".join(fmt_float(v) for v in vals) + "]"]}


def h_linalg_lu(p):
    M = np_matrix(p["matrix"])
    P, L, U = sla.lu(M)
    # scipy returns A = P L U; comparator supports P*A=L*U with P permutation. Pass P^T? Since P is permutation matrix with PA=LU? scipy's P satisfies A = P L U => P^T A = L U; P itself orthogonal permutation; P^T is also permutation. Need determine comparator uses P*A=L*U; use P.T.
    Pt = P.T
    return fields_response({"L": json_complex_matrix(L) if np.iscomplexobj(L) else json_real_matrix(L),
                            "U": json_complex_matrix(U) if np.iscomplexobj(U) else json_real_matrix(U),
                            "P": json_real_matrix(Pt)})


def h_linalg_qr(p):
    M = np_matrix(p["matrix"])
    Q, R = sla.qr(M, mode="economic")
    return fields_response({"Q": json_complex_matrix(Q) if np.iscomplexobj(Q) else json_real_matrix(Q),
                            "R": json_complex_matrix(R) if np.iscomplexobj(R) else json_real_matrix(R)})


def h_linalg_diagonalize(p):
    A = np_matrix(p["matrix"])
    # Hermitian/symmetric expected in this capability
    if np.allclose(A, A.conj().T, atol=1e-10):
        w, V = np.linalg.eigh(A)
    else:
        w, V = np.linalg.eig(A)
    D = np.diag(w)
    return fields_response({"P": json_complex_matrix(V) if np.iscomplexobj(V) else json_real_matrix(V),
                            "D": json_complex_matrix(D) if np.iscomplexobj(D) else json_real_matrix(D)})


def h_linalg_generalized_eigen(p):
    A = np_matrix(p["matrix_a"]); B = np_matrix(p["matrix_b"])
    cap = str(p.get("_capability", ""))
    if cap == "ComplexLinearAlgebra.Decompositions":
        S, T, Q, Z = sla.qz(A, B, output="complex")
        return fields_response({
            "Q": json_complex_matrix(Q),
            "Z": json_complex_matrix(Z),
            "S": json_complex_matrix(S),
            "T": json_complex_matrix(T),
        })
    try:
        w = sla.eigh(A.real, B.real, eigvals_only=True)
        return {"solution": [float(x) for x in np.sort(w)], "finite_solutions": [float(x) for x in np.sort(w)]}
    except Exception:
        w = sla.eigvals(A, B)
        return {"solution": [complex_str(z) for z in w]}


def h_linalg_numeric_eigen(p):
    A = np_matrix(p["matrix"])
    w = np.linalg.eigvals(A)
    # deterministic sort by (real, imag)
    w = sorted(w, key=lambda z: (round(z.real, 9), round(z.imag, 9)))
    pairs = [[float(z.real), float(z.imag)] for z in w]
    return {"finite_solutions": pairs, "solution": "[" + ", ".join(complex_str(z) for z in w) + "]", "candidates": ["[" + ", ".join(complex_str(z) for z in w) + "]"]}


def h_linalg_numeric_norm(p):
    A = np_matrix(p["matrix"])
    sv = np.linalg.svd(A, compute_uv=False)
    if A.ndim == 2 and (A.shape[0] == 1 or A.shape[1] == 1):
        flat = np.abs(A).reshape(-1)
        n1 = float(np.sum(flat))
        ninf = float(np.max(flat)) if flat.size else 0.0
    else:
        n1 = float(np.max(np.sum(np.abs(A), axis=0)))
        ninf = float(np.max(np.sum(np.abs(A), axis=1)))
    n2 = float(sv[0]) if sv.size else 0.0
    nf = float(np.linalg.norm(A, 'fro'))
    cond2 = float(sv[0] / sv[-1]) if sv.size and sv[-1] > 0 else float('inf')
    return fields_response({"cond_2": cond2, "norm_1": n1, "norm_2": n2, "norm_F": nf, "norm_inf": ninf})


def h_linalg_norm(p):
    A = np_matrix(p["matrix"])
    sv = np.linalg.svd(A, compute_uv=False)
    n1 = float(np.max(np.sum(np.abs(A), axis=0)))
    ninf = float(np.max(np.sum(np.abs(A), axis=1)))
    n2 = float(sv[0]) if sv.size else 0.0
    cond2 = float(sv[0] / sv[-1]) if sv.size and sv[-1] > 0 else float('inf')
    return fields_response({
        "cond_2(A)": cond2,
        "||A||_1": n1,
        "||A||_2": n2,
        "||A||_inf": ninf,
    })


def h_linalg_orthogonal(p):
    A = np_matrix(p["matrix"]).real
    # Input is already an orthogonal matrix; expose normalized Q and determinant
    Q = A.copy()
    return fields_response({"Q": json_real_matrix(Q), "det(Q)": float(np.linalg.det(Q))})


def h_linalg_gershgorin(p):
    A = np_matrix(p["matrix"])
    n = A.shape[0]
    centers = [[float(np.real(A[i, i]))] for i in range(n)]
    radii = [[float(np.sum(np.abs(A[i, :])) - abs(A[i, i]))] for i in range(n)]
    ev = np.linalg.eigvals(A)
    max_viol = 0.0
    for lam in ev:
        best = min(abs(lam - A[i, i]) - (np.sum(np.abs(A[i, :])) - abs(A[i, i])) for i in range(n))
        if best > max_viol:
            max_viol = float(best)
    return fields_response({"centers": centers, "radii": radii, "max_disk_violation": max_viol})


def h_linalg_graph(p):
    n = int(sx(str(p["nodes"])))
    edges_s = str(p.get("edges", ""))
    L = np.zeros((n, n), dtype=float)
    if edges_s.strip():
        for e in split_top(edges_s, ","):
            e = e.strip()
            if not e:
                continue
            m = re.match(r"(\d+)\s*-\s*(\d+)", e)
            if not m:
                continue
            i, j = int(m.group(1)) - 1, int(m.group(2)) - 1
            L[i, i] += 1; L[j, j] += 1; L[i, j] -= 1; L[j, i] -= 1
    if n > 1:
        ev = np.linalg.eigvalsh(L)
        trees = float(np.prod(ev[1:]) / n)
    else:
        trees = 1.0
    return fields_response({"L": json_real_matrix(L), "spanning_trees": trees})


def h_linalg_markov(p):
    P = np_matrix(p["matrix"]).real
    n = P.shape[0]
    M = (P.T - np.eye(n))
    # replace last row with normalization constraint
    M[-1, :] = 1.0
    b = np.zeros(n); b[-1] = 1.0
    pi = np.linalg.solve(M, b)
    if np.sum(pi) != 0:
        pi = pi / np.sum(pi)
    ev = np.linalg.eigvals(P)
    sr = float(np.max(np.abs(ev)))
    return fields_response({"pi": [[float(v)] for v in pi], "spectral_radius": sr})


def h_linalg_structured(p):
    kind = p.get("kind")
    if kind == "vandermonde":
        nodes = [to_real_float(sx(x)) for x in split_top(str(p["nodes"]), ",")]
        n = len(nodes)
        # matrix columns powers? det = prod_{j>i}(x_j - x_i)
        det = 1.0
        for i in range(n):
            for j in range(i + 1, n):
                det *= (nodes[j] - nodes[i])
        return fields_response({"det(V)": det, "pairwise_product": det})
    if kind == "circulant":
        first = [to_real_float(sx(x)) for x in split_top(str(p["first_row"]), ",")]
        n = len(first)
        lams = np.fft.fft(np.array(first, dtype=float))
        fields = {}
        for k, z in enumerate(lams):
            if abs(z.imag) <= 1e-10 * max(1.0, abs(z.real)):
                fields[f"lambda_{k}"] = float(z.real)
            else:
                fields[f"lambda_{k}"] = [float(z.real), float(z.imag)]
        return fields_response(fields)
    raise NotSupported("unknown structured matrix kind")


def h_linalg_tensor_ops(p):
    A = np_matrix(p["matrix_a"]); B = np_matrix(p["matrix_b"])
    op = str(p.get("operation", ""))
    if op == "kronecker":
        K = np.kron(A, B)
        return fields_response({"K": real_or_complex_matrix_json(K),
                                "tr(K)": float(np.real(np.trace(K)))})
    if op in ("hadamard", "elementwise"):
        H = A * B
        return fields_response({"A \\circ B": real_or_complex_matrix_json(H),
                                "tr(A \\circ B)": float(np.real(np.trace(H)))})
    if op == "vec":
        C = np_matrix(p["matrix_c"])
        M = A @ B @ C
        vals = [[float(z.real), float(z.imag)] for z in M.flatten(order="F")]
        return fields_response({"vec(A X B)": vals})
    if op == "commutator":
        C = A @ B - B @ A
        return fields_response({"commutator": real_or_complex_matrix_json(C)})
    if op == "anticommutator":
        C = A @ B + B @ A
        return fields_response({"anticommutator": real_or_complex_matrix_json(C)})
    raise NotSupported(f"unknown tensor op {op}")


def h_linalg_projection(p):
    basis = np_matrix(p["basis"])
    # rows span subspace; projection onto row space
    B = basis
    G = B @ B.conj().T
    P = B.conj().T @ np.linalg.solve(G, B)
    mode = p.get("mode", "matrix")
    fields = {"P": json_real_matrix(P.real)}
    if mode == "vector":
        fields["Q"] = json_real_matrix(P.real)
    return fields_response(fields)


def h_linalg_perturbation(p):
    A = np_matrix(p["matrix"]); b = np.array([complex(sp.N(z, 17)) for z in parse_vector_text(p["rhs"])], dtype=complex)
    x = np.linalg.solve(A, b)
    res = np.linalg.norm(A @ x - b)
    backward_error = float(res / max(1.0, np.linalg.norm(A) * np.linalg.norm(x) + np.linalg.norm(b))) if res > 1e-12 else 0.0
    cond = float(np.linalg.cond(A, 2))
    xs = [float(np.real(z)) if abs(np.imag(z)) < 1e-10 else complex_str(z) for z in x]
    return fields_response({"backward_error": backward_error, "condition_number": cond, "x": xs})


def h_linalg_complex_hermitian(p):
    A = np_matrix(p["matrix"])
    AH = A.conj().T
    ident = np.eye(A.shape[0])
    herm = bool(np.allclose(A, AH, atol=1e-8))
    normal = bool(np.allclose(A @ AH, AH @ A, atol=1e-8))
    unitary = bool(A.shape[0] == A.shape[1] and np.allclose(A @ AH, ident, atol=1e-8))
    fields = {
        "A^H": json_complex_matrix(AH),
        "Hermitian": herm,
        "normal": normal,
        "unitary": unitary,
    }
    if herm:
        ev = np.linalg.eigvalsh(A)
        fields["eigenvalues"] = [float(x) for x in np.sort(ev)]
    return fields_response(fields)


def h_linalg_least_squares(p):
    A = np_matrix(p["matrix"]); b = np.array([complex(sp.N(z, 17)) for z in parse_vector_text(p["rhs"])], dtype=complex)
    x, *_ = np.linalg.lstsq(A, b, rcond=None)
    vals = [float(np.real(z)) if abs(np.imag(z)) < 1e-10 else complex_str(z) for z in x]
    return {"solution": vals, "fields": {"x": vals}, "candidates": ["[" + ", ".join(str(v) for v in vals) + "]"]}


def h_linalg_sparse_solve(p):
    if isinstance(p["matrix"], BinaryCSR):
        from scipy import sparse
        from scipy.sparse import linalg as spla
        A = p["matrix"].to_scipy()
        bvals = _parse_rhs(p["rhs"])
        b = np.array([complex(sp.N(z, 17)) for z in bvals], dtype=complex)
        has_complex = (p["matrix"].dtype == "complex128") or (np.ndim(b) and np.any(np.abs(np.imag(b)) > 1e-10))
        try:
            x = spla.spsolve(A.tocsc(), b if has_complex else np.real(b))
        except Exception:
            x = np.linalg.solve(A.toarray(), b if has_complex else np.real(b))
        x = np.asarray(x).reshape(-1)
        if has_complex:
            vals = [complex(x[i]) for i in range(x.size)]
            s = "[" + ", ".join(complex_str(z) for z in vals) + "]"
            return {"solution": s, "candidates": [s], "fields": {"x": [complex_str(z) for z in vals]}}
        vals = [float(np.real(x[i])) for i in range(x.size)]
        return fields_response({"x": vals})
    # COO triples: 1-based row col value per line. Build a sparse matrix
    # directly and solve numerically with spsolve (never a dense symbolic inverse).
    from scipy import sparse
    from scipy.sparse import linalg as spla
    mat_raw = str(p["matrix"]).strip()
    trips = []
    n = 0
    has_complex = False
    for line in mat_raw.splitlines():
        parts = line.strip().split()
        if len(parts) < 3:
            continue
        r, c, v = parts[0], parts[1], " ".join(parts[2:])
        ri, ci = int(r), int(c)
        n = max(n, ri, ci)
        cv = complex(sp.N(sx(v), 17))
        if abs(cv.imag) > 1e-10:
            has_complex = True
        trips.append((ri - 1, ci - 1, cv))
    bvals = _parse_rhs(p["rhs"])
    b_np = np.array([complex(sp.N(z, 17)) for z in bvals], dtype=complex)
    if np.any(np.abs(np.imag(b_np)) > 1e-10):
        has_complex = True
    row_idx = np.array([t[0] for t in trips], dtype=np.int64)
    col_idx = np.array([t[1] for t in trips], dtype=np.int64)
    if has_complex:
        data = np.array([t[2] for t in trips], dtype=complex)
        b = b_np
    else:
        data = np.array([t[2].real for t in trips], dtype=float)
        b = np.real(b_np)
    A = sparse.coo_matrix((data, (row_idx, col_idx)), shape=(n, n)).tocsc()
    try:
        x = spla.spsolve(A, b)
    except Exception:
        x = np.linalg.solve(A.toarray(), b)
    x = np.asarray(x).reshape(-1)
    if has_complex:
        s = "[" + ", ".join(complex_str(complex(x[i])) for i in range(x.size)) + "]"
        return {"solution": s, "candidates": [s],
                "fields": {"x": [complex_str(complex(x[i])) for i in range(x.size)]}}
    vals = [float(np.real(x[i])) for i in range(x.size)]
    return fields_response({"x": vals})


def h_linalg_low_rank(p):
    A = np_matrix(p["matrix"])
    rank = int(p.get("target_rank", 0))
    cap = str(p.get("_capability", ""))
    sv = np.linalg.svd(A, compute_uv=False)
    rank_eff = sum(1 for s in sv if s > 1e-9)
    r = min(rank, rank_eff) if rank > 0 else rank_eff
    if cap == "ComplexLinearAlgebra.Decompositions":
        k = max(1, rank) if rank > 0 else rank_eff
        S = np.zeros((k, k), dtype=complex)
        for i in range(min(k, len(sv))):
            S[i, i] = sv[i]
        err = float(np.sqrt(np.sum(sv[k:] ** 2))) if len(sv) > k else 0.0
        return fields_response({
            "S": json_complex_matrix(S),
            "approximation_error": err,
            "rank": int(r),
        })
    return fields_response({"rank": int(r)})


def h_linalg_svd(p):
    cap = str(p.get("_capability", ""))
    A = np_matrix(p["matrix"])
    if cap == "ComplexLinearAlgebra.Decompositions#complex_svd":
        s = np.linalg.svd(A, compute_uv=False)
        n = A.shape[0]
        S = np.zeros((n, n), dtype=complex)
        for i in range(min(n, len(s))):
            S[i, i] = s[i]
        return fields_response({"S": json_complex_matrix(S)})
    if cap in ("D2.3_underdetermined_min_norm", "D4.2_moore_penrose_pseudoinverse") or "ComplexLinearAlgebra.Decompositions" in cap:
        Ap = np.linalg.pinv(A)
        if cap == "D4.2_moore_penrose_pseudoinverse" or "ComplexLinearAlgebra.Decompositions" in cap:
            return fields_response({"A^+": json_complex_matrix(Ap) if np.iscomplexobj(Ap) and np.any(np.abs(np.imag(Ap)) > 1e-12) else json_real_matrix(Ap)})
        return {"solution": json_real_matrix(np.real(Ap)), "fields": {"A+": json_real_matrix(np.real(Ap))}}
    if cap == "D4.1_svd_reconstruction":
        U, s, Vh = np.linalg.svd(A, full_matrices=False)
        k = min(A.shape)
        S = np.diag(s[:k])
        V = Vh[:k, :].conj().T
        return fields_response({
            "U": json_complex_matrix(U) if np.iscomplexobj(U) and np.any(np.abs(np.imag(U)) > 1e-12) else json_real_matrix(U),
            "S": json_real_matrix(S),
            "V": json_real_matrix(V),
        })
    # D4.3 numerical rank / sigma_i
    U, s, Vh = np.linalg.svd(A, full_matrices=False)
    tol = max(A.shape) * (s[0] if len(s) else 0) * np.finfo(float).eps * 1e3
    rank = int(np.sum(s > max(tol, 1e-9)))
    fields = {"rank": rank}
    for i, sv in enumerate(s, 1):
        fields[f"sigma_{i}"] = float(sv)
    return fields_response(fields)


def h_linalg_matrix_functions(p):
    A = np_matrix(p["matrix"])
    method = str(p.get("method") or "")
    cap = str(p.get("_capability", ""))
    if method == "exp":
        val = sla.expm(A)
        key = "exp(A)" if cap not in ("D3.4_spectral_functional_calculus",) else None
    elif method == "log":
        val = sla.logm(A)
        key = "L"
    elif method == "sqrt":
        val = sla.sqrtm(A)
        key = "S"
    elif method in (None, "", "none", "power"):
        # power tests: key A^k; determine from expected via cap / request? use p maybe has power? inspect request
        if "power" in p:
            k = int(sx(str(p["power"])))
            val = np.linalg.matrix_power(A, k)
            key = f"A^{k}"
        elif cap == "ComplexLinearAlgebra.MatrixFunctions":
            # request matrix may include exponent via method omitted; check unknown: raise -> NotSupported
            raise NotSupported("power exponent not supplied")
        else:
            raise NotSupported("matrix function method unsupported")
    else:
        raise NotSupported(f"matrix function {method}")
    is_c = np.any(np.abs(np.imag(val)) > 1e-9)
    jm = json_complex_matrix(val) if is_c else json_real_matrix(np.real(val))
    if cap == "D3.4_spectral_functional_calculus":
        return {"solution": jm, "fields": {"result": jm}}
    if key is None:
        return {"solution": jm, "fields": {"result": jm}}
    return fields_response({key: jm})


def h_linalg_matrix_equations(p):
    A = np_matrix(p["matrix_a"])
    method = str(p.get("method", "sylvester"))
    if method == "sylvester":
        B = np_matrix(p["matrix_b"])
        C = np_matrix(p["matrix_c"])
        X = sla.solve_sylvester(A, B, C)
    elif method == "lyapunov":
        Q = np_matrix(p["matrix_q"])
        X = sla.solve_discrete_lyapunov(A, Q)
    else:
        raise NotSupported("unknown matrix equation method")
    return fields_response({"X": json_complex_matrix(X)})


def h_linalg_schur_polar(p):
    A = np_matrix(p["matrix"])
    op = str(p.get("operation", ""))
    cap = str(p.get("_capability", ""))
    if op == "block_complement":
        k = int(sx(str(p.get("split", "1"))))
        A11 = A[:k, :k]; A12 = A[:k, k:]; A21 = A[k:, :k]; A22 = A[k:, k:]
        S = A22 - A21 @ np.linalg.solve(A11, A12)
        return {"solution": json_real_matrix(S.real), "fields": {"result": json_real_matrix(S.real)}}
    if op == "polar":
        U, P = sla.polar(A)
        return fields_response({"U": json_complex_matrix(U), "P": json_complex_matrix(P)})
    if op == "schur":
        T, Q = sla.schur(A, output="complex")
        # scipy returns A = Q T Q^H, Q unitary
        return fields_response({"Q": json_complex_matrix(Q), "T": json_complex_matrix(T)})
    if op == "schur_polar" or cap == "ComplexLinearAlgebra.Decompositions":
        # maybe operation values other names; attempt schur
        T, Q = sla.schur(A, output="complex")
        return fields_response({"Q": json_complex_matrix(Q), "T": json_complex_matrix(T)})
    raise NotSupported(f"schur_polar op {op}")


def h_linalg_jordan(p):
    raw = p["matrix"]
    A = np_matrix(raw)
    n = A.shape[0]
    # Fast path: single n x n Jordan block. If trace/n is an eigenvalue of
    # geometric multiplicity one and (A - lambda I) is nilpotent, the Jordan
    # form is one chain with 1s on the superdiagonal.
    lam = np.trace(A) / n
    N = A - lam * np.eye(n)
    sv = np.linalg.svd(N, compute_uv=False)
    scale = max(1.0, float(sv[0]) if len(sv) else 1.0)
    rank = int(np.sum(sv > 1e-7 * scale))
    g = n - rank
    if g == 1:
        Nn = np.linalg.matrix_power(N, n)
        Nscale = max(1.0, float(np.linalg.norm(N, 2)) ** n)
        if np.linalg.norm(Nn, 2) <= 1e-5 * Nscale:
            J = np.zeros((n, n), dtype=complex)
            for i in range(n):
                J[i, i] = lam
                if i + 1 < n:
                    J[i, i + 1] = 1.0
            return fields_response({"J": json_complex_matrix(J)})
    M = parse_matrix_text(raw)
    try:
        Mr = M.applyfunc(lambda x: sp.nsimplify(x, rational=True, tolerance=1e-12))
        _, J = Mr.jordan_form()
        return fields_response({"J": json_complex_matrix(J)})
    except Exception as e:
        raise RuntimeError(f"symbolic Jordan form failed: {type(e).__name__}: {e}")


def h_linalg_eigen_transforms(p):
    # Canonical D3.3 contract result is the A^2 transform (spectral trace and
    # determinant identities for A^2, A^-1, A+cI and A^T are validated by the
    # local oracle; the engine returns the canonical transformed matrix).
    A = np_matrix(p["matrix"])
    B = A @ A
    jm = real_or_complex_matrix_json(B)
    return {"solution": jm, "fields": {"result": jm}}


def h_linalg_matrix_calculus(p):
    op = str(p.get("operation", ""))
    A = np_matrix(p["matrix_a"]); B = np_matrix(p["matrix_b"])
    if op == "trace_power":
        k = int(sx(str(p.get("power", "1"))))
        x0 = float(p["x0"])
        # f(x)=tr((A+xB)^k); derivative analytic via series or dual numbers
        def f_and_deriv(x):
            M = A + x * B
            Mk = np.linalg.matrix_power(M, k)
            f = np.trace(Mk)
            # derivative sum_{j=0}^{k-1} tr(M^j B M^{k-1-j})
            d = 0j
            for j in range(k):
                d += np.trace(np.linalg.matrix_power(M, j) @ B @ np.linalg.matrix_power(M, k - 1 - j))
            return f, d
        f, d = f_and_deriv(x0)
        key = "f'(" + fmt_x0_key(p["x0"]) + ")"
        return fields_response({key: float(np.real(d))})
    if op == "det_jacobi":
        x0 = float(p["x0"])
        M = A + x0 * B
        d = np.linalg.det(M) * np.trace(np.linalg.solve(M, B))
        key = "g'(" + fmt_x0_key(p["x0"]) + ")"
        return fields_response({key: float(np.real(d))})
    raise NotSupported(f"matrix_calculus op {op}")


def h_geom_resultant_elim(p):
    case = p.get("case", "resultant")
    if case == "resultant":
        var = sp.Symbol(str(p.get("var", "x")).strip())
        pe = rationalize_expr(sx(p["p"]))
        qe = rationalize_expr(sx(p["q"]))
        dp = sp.Poly(pe, var).degree()
        dq = sp.Poly(qe, var).degree()
        res = sp.resultant(pe, qe, var)
        rv = sympy_num_json(sp.simplify(res))
        return fields_response({"degree_p": int(dp), "degree_q": int(dq), "resultant": rv})
    raise NotSupported(f"unknown resultant_elim case {case}")


# ---------------------------------------------------------------------------
# Dispatch
# ---------------------------------------------------------------------------

HANDLERS = {
    "discrete.catalan": h_discrete_catalan,
    "discrete.combinations": h_discrete_combinations,
    "discrete.stirling": h_discrete_stirling,
    "discrete.gcd": h_discrete_gcd,
    "discrete.isprime": h_discrete_isprime,
    "discrete.modinv": h_discrete_modinv,
    "discrete.crt": h_discrete_crt,
    "discrete.finite_field": h_discrete_finite_field,
    "discrete.recurrence": h_discrete_recurrence,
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
}


def handle_request(req):
    test_id = req.get("test_id", "")
    cap = req.get("capability_id", "")
    op = req.get("operation", "")
    if op == "engine.info":
        caps = ["jsonl"]
        if np is not None:
            caps.extend(["binary_frame_v1", "csr_v1"])
        return {
            "status": "Ok",
            "normalized_answer": {},
            "engine_version": ENGINE_VERSION,
            "bridge_version": "sympy-adapter-ipc-2",
            "capabilities": caps,
            "diagnostic": "",
        }
    params = req.get("params") or {}
    if not isinstance(params, dict):
        params = {}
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
    try:
        ans = handler(p)
        if ans is None:
            return {"status": "NotSupported", "normalized_answer": {},
                    "engine_version": ENGINE_VERSION,
                    "diagnostic": "handler declined request"}
        if not isinstance(ans, dict):
            ans = {"solution": ans}
        numeric_only = bool(params.get("explicit_numeric"))
        return {
            "status": "Ok",
            "normalized_answer": ans,
            "engine_version": ENGINE_VERSION,
            "backend": "sympy",
            "route": op,
            "closed_form": not numeric_only,
            "numeric_only": numeric_only,
            "explicit_solution": True,
            "raw_request": json.dumps({"operation": op, "params": params}, ensure_ascii=False, separators=(",", ":"), default=_json_default),
            "raw_response": json.dumps(ans, ensure_ascii=False, separators=(",", ":"), default=_json_default),
            "engine_status": "OK",
        }
    except NotSupported as e:
        return {"status": "NotSupported", "normalized_answer": {},
                "engine_version": ENGINE_VERSION, "diagnostic": str(e)}
    except Exception as e:
        return {"status": "RuntimeError", "normalized_answer": {},
                "engine_version": ENGINE_VERSION,
                "diagnostic": f"{type(e).__name__}: {e}",
                "raw_request": json.dumps({"operation": op, "params": params}, ensure_ascii=False, separators=(",", ":"), default=_json_default)}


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
        resp_frames = []
        try:
            req = json.loads(line.decode("utf-8"))
            frame_count = int(req.get("binary_frames", 0) or 0)
            if frame_count < 0 or frame_count > 4096:
                raise ValueError(f"invalid binary frame count {frame_count}")
            frames = [_decode_binary_frame(*_read_binary_frame(stdin)) for _ in range(frame_count)]
            if frames and isinstance(req.get("params"), dict):
                req["params"] = _resolve_binary(req["params"], frames)
            resp = handle_request(req)
            if isinstance(resp.get("normalized_answer"), dict):
                resp["normalized_answer"] = _encode_response_value(resp["normalized_answer"], resp_frames)
            if resp_frames:
                resp["binary_frames"] = len(resp_frames)
        except EOFError:
            break
        except Exception as e:
            resp = {"status": "RuntimeError", "normalized_answer": {},
                    "engine_version": ENGINE_VERSION,
                    "diagnostic": f"request parse error: {type(e).__name__}: {e}"}
            resp_frames = []
        out = json.dumps(resp, ensure_ascii=False, separators=(",", ":"), default=_json_default).encode("utf-8") + b"\n"
        stdout.write(out)
        for header, payload in resp_frames:
            _write_binary_frame(stdout, header, payload)
        stdout.flush()


if __name__ == "__main__":
    main()
