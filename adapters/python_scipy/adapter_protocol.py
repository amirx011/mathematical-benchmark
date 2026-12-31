#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Protocol helpers for the python_scipy adapter.

This adapter owns the NumPy/SciPy dependency and the optional MBB1 binary frame
transport. The pure SymPy modules under ``adapters/sympy`` share the math and
handler helpers, but all protocol state (including the manifest) comes from this
module when running ``adapter.py`` from this directory.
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

ENGINE_VERSION = f"python_scipy-sympy-{sp.__version__}"
HERE = Path(__file__).resolve().parent
MANIFEST_PATH = HERE / "manifest.json"

FRAME_MAGIC = b"MBB1"
BINARY_CELL_THRESHOLD = 256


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
            return sparse.csr_matrix(
                (self.data.astype(np.complex128), self.indices, self.indptr),
                shape=shape,
            )
        return sparse.csr_matrix(
            (self.data.astype(np.float64), self.indices, self.indptr),
            shape=shape,
        )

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
