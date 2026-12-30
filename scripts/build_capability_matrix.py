#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Build a per-category capability/comparator matrix from an engine results report.

Input resolution:
  --input PATH   explicit .json or .jsonl report (takes precedence over --engine)
  otherwise      reports/results.<engine>.jsonl (preferred, streamed), or
                 reports/results.<engine>.json when no JSONL file exists.
"""
import argparse
import collections
import json
from pathlib import Path


def iter_jsonl(path):
    with path.open(encoding="utf-8") as fh:
        for line_no, line in enumerate(fh, 1):
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError as exc:
                raise SystemExit(
                    f"malformed JSONL record {path}:{line_no}: {exc}"
                ) from exc
            if not isinstance(rec, dict):
                raise SystemExit(f"JSONL record {path}:{line_no} is not an object")
            yield rec


def resolve_input(args, root):
    if args.input:
        path = Path(args.input)
        if not path.is_absolute():
            path = root / path
        if path.suffix not in (".json", ".jsonl"):
            raise SystemExit(f"--input must be a .json or .jsonl file: {path}")
        if not path.is_file():
            raise SystemExit(f"input report not found: {path}")
        return path
    jsonl = root / "reports" / f"results.{args.engine}.jsonl"
    json_path = root / "reports" / f"results.{args.engine}.json"
    if jsonl.is_file():
        return jsonl
    if json_path.is_file():
        return json_path
    raise SystemExit(
        f"no results report for engine {args.engine!r}: "
        f"looked for {jsonl} and {json_path}"
    )


def load_results(path):
    if path.suffix == ".jsonl":
        return iter_jsonl(path), None
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or not isinstance(data.get("results"), list):
        raise SystemExit(f"{path} is not a results JSON report")
    return iter(data["results"]), data.get("total")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--engine", default="sympy")
    ap.add_argument("--input", default="")
    ap.add_argument("--output", default="reports/capability_matrix.json")
    args = ap.parse_args()
    root = Path(args.root)
    input_path = resolve_input(args, root)
    records, declared_total = load_results(input_path)
    cats = collections.OrderedDict()
    total_seen = 0
    for r in records:
        if not isinstance(r, dict):
            continue
        total_seen += 1
        c = cats.get(r["category"])
        if c is None:
            c = cats[r["category"]] = {
                "domain": r["domain"],
                "category": r["category"],
                "total": 0,
                "status_counts": {},
                "capability_states": {},
                "backends": [],
                "routes": [],
                "comparators": [],
                "failure_kinds": {},
                "subcases": {},
                "sample": {},
            }
        c["total"] += 1
        for field, target in [
            ("status", "status_counts"),
            ("engine_failure_kind", "failure_kinds"),
        ]:
            v = r.get(field, "") or "(none)"
            c[target][v] = c[target].get(v, 0) + 1
        state = str(r.get("engine_capability_state", "")).split(":")[0]
        c["capability_states"][state] = c["capability_states"].get(state, 0) + 1
        for field, target in [
            ("engine_backend", "backends"),
            ("engine_route", "routes"),
            ("engine_compare_kind", "comparators"),
        ]:
            v = r.get(field, "")
            if v and v not in c[target]:
                c[target].append(v)
        # Per-category subcase index is not serialized directly; group by
        # observed status/failure-kind to give an auditable per-subcase view.
        key = f"status={r['status']};kind={r.get('engine_failure_kind','') or 'none'};route={r.get('engine_route','')}"
        sc = c["subcases"].get(key)
        if sc is None:
            sc = c["subcases"][key] = {"count": 0, "sample_id": r["id"]}
        sc["count"] += 1
        if not c["sample"]:
            c["sample"] = {
                "id": r["id"],
                "request": r.get("engine_request", ""),
                "expected": r.get("engine_expected", ""),
                "comparator": r.get("engine_compare_kind", ""),
            }
    out = {
        "schema_version": "1",
        "total_categories": len(cats),
        "total_tests": declared_total if declared_total is not None else total_seen,
        "categories": list(cats.values()),
    }
    path = root / args.output
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2) + "\n")
    print(
        f"Wrote capability matrix for {len(cats)} categories to {path} "
        f"(input: {input_path})"
    )


if __name__ == "__main__":
    main()
