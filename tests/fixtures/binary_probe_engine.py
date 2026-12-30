#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Stdlib-only dual-channel IPC probe engine used by pipeline_tests.

The fixture advertises binary_frame_v1 unless BINARY_PROBE_NO_BINARY=1, so
tests can verify both the length-prefixed binary/CSR transport and the JSONL
fallback path without depending on SymPy or any external math library.
"""
import json
import math
import os
import struct
import sys

MAGIC = b"MBB1"
BINARY_CELL_THRESHOLD = 256
ADVERTISE_BINARY = os.environ.get("BINARY_PROBE_NO_BINARY", "") != "1"


class DenseFrame:
    def __init__(self, shape, dtype, values):
        self.shape = tuple(shape)
        self.dtype = dtype
        self.values = values


class CsrFrame:
    def __init__(self, shape, dtype, indptr, indices, data):
        self.shape = tuple(shape)
        self.dtype = dtype
        self.indptr = indptr
        self.indices = indices
        self.data = data


def _read_exact(stream, n):
    buf = bytearray()
    while len(buf) < n:
        chunk = stream.read(n - len(buf))
        if not chunk:
            raise EOFError("unexpected EOF in binary frame")
        buf.extend(chunk)
    return bytes(buf)


def _read_frame(stream):
    magic = _read_exact(stream, 4)
    if magic != MAGIC:
        raise ValueError("bad frame magic")
    hlen = struct.unpack("<I", _read_exact(stream, 4))[0]
    header = json.loads(_read_exact(stream, hlen).decode("utf-8"))
    plen = struct.unpack("<Q", _read_exact(stream, 8))[0]
    payload = _read_exact(stream, plen)
    return header, payload


def _write_frame(stream, header, payload):
    hb = json.dumps(header, separators=(",", ":")).encode("utf-8")
    stream.write(MAGIC)
    stream.write(struct.pack("<I", len(hb)))
    stream.write(hb)
    stream.write(struct.pack("<Q", len(payload)))
    stream.write(payload)


def _decode_frame(header, payload):
    kind = str(header.get("kind", "dense"))
    dtype = str(header.get("dtype", "float64"))
    shape = [int(x) for x in header.get("shape", [])]
    if kind in ("dense", "dense_vector"):
        count = 1
        for dim in shape:
            count *= dim
        if dtype == "complex128":
            raw = struct.unpack("<" + "d" * (2 * count), payload)
            vals = [complex(raw[2 * i], raw[2 * i + 1]) for i in range(count)]
        else:
            vals = list(struct.unpack("<" + "d" * count, payload))
        return DenseFrame(shape, dtype, vals)
    if kind == "csr":
        indptr_len = int(header["indptr_len"])
        indices_len = int(header["indices_len"])
        values_len = int(header["values_len"])
        off = 0
        indptr = list(struct.unpack_from("<" + "i" * indptr_len, payload, off))
        off += 4 * indptr_len
        indices = list(struct.unpack_from("<" + "i" * indices_len, payload, off))
        off += 4 * indices_len
        if dtype == "complex128":
            raw = struct.unpack_from("<" + "d" * (2 * values_len), payload, off)
            data = [complex(raw[2 * i], raw[2 * i + 1]) for i in range(values_len)]
        else:
            data = list(struct.unpack_from("<" + "d" * values_len, payload, off))
        return CsrFrame(shape, dtype, indptr, indices, data)
    raise ValueError("unknown frame kind: " + kind)


def _resolve(value, frames):
    if isinstance(value, dict):
        if value.get("__mb_binary__") is True:
            idx = int(value.get("index", 0))
            if idx < 0 or idx >= len(frames):
                raise ValueError("binary frame index out of range")
            return frames[idx]
        return {k: _resolve(v, frames) for k, v in value.items()}
    if isinstance(value, list):
        return [_resolve(v, frames) for v in value]
    return value


def _parse_dense_text(raw):
    s = str(raw).strip().strip("[]")
    if not s:
        return []
    row_strings = [r.strip() for r in s.split(";") if r.strip()]
    if len(row_strings) == 1 and "\n" in s:
        row_strings = [r.strip() for r in s.splitlines() if r.strip()]
    rows = []
    for rs in row_strings:
        if "," in rs:
            cells = [c.strip() for c in rs.split(",") if c.strip()]
        else:
            cells = [c.strip() for c in rs.split() if c.strip()]
        rows.append([float(c) for c in cells])
    return rows


def _as_rows(value):
    if isinstance(value, DenseFrame):
        r, c = value.shape[0], value.shape[1]
        vals = value.values
        return [[vals[i * c + j] for j in range(c)] for i in range(r)]
    if isinstance(value, list):
        if value and isinstance(value[0], list):
            return value
        return [value]
    return _parse_dense_text(value)


def _as_complex_rows(value):
    if isinstance(value, DenseFrame):
        r, c = value.shape[0], value.shape[1]
        vals = value.values
        return [[complex(vals[i * c + j]) for j in range(c)] for i in range(r)]
    return [[complex(x) for x in row] for row in _as_rows(value)]


def _encode_response_value(value, frames):
    if isinstance(value, dict):
        return {k: _encode_response_value(v, frames) for k, v in value.items()}
    if not isinstance(value, list) or not value:
        return value
    if not ADVERTISE_BINARY:
        return [_encode_response_value(v, frames) for v in value]
    if len(value) >= BINARY_CELL_THRESHOLD and all(
        isinstance(x, (int, float)) and not isinstance(x, bool) for x in value
    ):
        payload = struct.pack("<" + "d" * len(value), *[float(x) for x in value])
        return _add_frame(frames, "dense_vector", "float64", [len(value)], payload)
    if all(isinstance(row, list) for row in value):
        cols = len(value[0])
        if cols > 0 and all(len(row) == cols for row in value):
            if len(value) * cols >= BINARY_CELL_THRESHOLD and all(
                isinstance(c, (int, float)) and not isinstance(c, bool)
                for row in value
                for c in row
            ):
                flat = [float(c) for row in value for c in row]
                payload = struct.pack("<" + "d" * len(flat), *flat)
                return _add_frame(frames, "dense", "float64",
                                  [len(value), cols], payload)
    return [_encode_response_value(v, frames) for v in value]


def _add_frame(frames, kind, dtype, shape, payload):
    idx = len(frames)
    header = {"index": idx, "kind": kind, "dtype": dtype, "shape": list(shape)}
    frames.append((header, payload))
    return {"__mb_binary__": True, "index": idx, "kind": kind,
            "dtype": dtype, "shape": list(shape)}


def handle(request):
    op = request.get("operation", "")
    params = request.get("params") or {}
    if not isinstance(params, dict):
        params = {}
    if op == "engine.info":
        caps = ["jsonl"]
        if ADVERTISE_BINARY:
            caps.extend(["binary_frame_v1", "csr_v1"])
        return {
            "status": "Ok",
            "engine_version": "binary-probe-1.0",
            "bridge_version": "binary-probe-bridge-1.0",
            "capabilities": caps,
            "normalized_answer": {},
        }
    if op in ("probe.dense_sum", "probe.echo_matrix"):
        mat = params.get("matrix")
        transport = "binary" if isinstance(mat, DenseFrame) else "jsonl"
        rows = _as_rows(mat)
        answer = {
            "transport": transport,
            "rows": len(rows),
            "cols": len(rows[0]) if rows else 0,
            "sum": float(sum(x for row in rows for x in row)),
        }
        if op == "probe.echo_matrix":
            answer["matrix"] = rows
        return {"status": "Ok", "normalized_answer": answer,
                "engine_version": "binary-probe-1.0"}
    if op in ("probe.csr_stats", "linalg.sparse_solve"):
        mat = params.get("matrix")
        transport = "binary" if isinstance(mat, CsrFrame) else "jsonl"
        if isinstance(mat, CsrFrame):
            rows, cols = mat.shape[0], mat.shape[1]
            nnz = len(mat.data)
            total = sum(mat.data)
            answer = {
                "transport": transport,
                "shape": [rows, cols],
                "nnz": nnz,
                "sum": float(total.real if isinstance(total, complex) else total),
            }
            if op == "linalg.sparse_solve":
                answer = {"solution": [0.0] * cols,
                          "fields": {"x": [0.0] * cols,
                                     "transport": transport,
                                     "shape": [rows, cols],
                                     "nnz": nnz,
                                     "sum": float(total.real if isinstance(total, complex) else total)}}
            return {"status": "Ok", "normalized_answer": answer,
                    "engine_version": "binary-probe-1.0"}
        raw = str(mat).strip()
        nnz = 0
        max_r = max_c = 0
        total = 0.0
        if raw:
            for line in raw.splitlines():
                parts = line.split()
                if len(parts) < 3:
                    continue
                ri, ci = int(parts[0]), int(parts[1])
                max_r = max(max_r, ri)
                max_c = max(max_c, ci)
                nnz += 1
                total += float(parts[2])
        return {"status": "Ok",
                "normalized_answer": {"transport": transport,
                                      "shape": [max_r, max_c],
                                      "nnz": nnz, "sum": total},
                "engine_version": "binary-probe-1.0"}
    if op == "probe.dense_vector":
        vec = params.get("vector")
        transport = "binary" if isinstance(vec, DenseFrame) else "jsonl"
        if isinstance(vec, DenseFrame):
            vals = vec.values
        elif isinstance(vec, list):
            vals = [float(x) for x in vec]
        else:
            vals = [float(x) for x in str(vec).strip().strip("[]").split(",") if x.strip()]
        return {"status": "Ok",
                "normalized_answer": {"transport": transport,
                                      "length": len(vals),
                                      "sum": float(sum(vals)),
                                      "vector": vals},
                "engine_version": "binary-probe-1.0"}
    return {"status": "NotSupported", "normalized_answer": {},
            "engine_version": "binary-probe-1.0",
            "diagnostic": "unsupported probe operation " + op}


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
        frames = []
        try:
            request = json.loads(line.decode("utf-8"))
            count = int(request.get("binary_frames", 0) or 0)
            if count < 0 or count > 4096:
                raise ValueError("invalid binary frame count")
            decoded = [_decode_frame(*_read_frame(stdin)) for _ in range(count)]
            if decoded and isinstance(request.get("params"), dict):
                request["params"] = _resolve(request["params"], decoded)
            response = handle(request)
            response_frames = []
            response["normalized_answer"] = _encode_response_value(
                response.get("normalized_answer", {}), response_frames)
            if response_frames:
                response["binary_frames"] = len(response_frames)
        except EOFError:
            break
        except Exception as exc:
            response = {"status": "RuntimeError", "normalized_answer": {},
                        "engine_version": "binary-probe-1.0",
                        "diagnostic": f"{type(exc).__name__}: {exc}"}
            response_frames = []
        stdout.write(json.dumps(response, separators=(",", ":")).encode("utf-8") + b"\n")
        for header, payload in response_frames:
            _write_frame(stdout, header, payload)
        stdout.flush()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
