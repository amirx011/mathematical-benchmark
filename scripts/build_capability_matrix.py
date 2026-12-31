#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Build or verify a per-category capability/comparator matrix from results.

Input resolution:
  --input PATH   explicit .json or .jsonl report (takes precedence over --engine)
  otherwise      reports/results.<engine>.jsonl (preferred, streamed), or
                 reports/results.<engine>.json when no JSONL file exists.

The generator is deterministic: categories and list-valued fields are sorted,
and --check compares a freshly generated matrix byte-for-byte with an existing
output without rewriting it.  --expected-registry enforces full-corpus ID,
per-test domain/category/difficulty, domain-count, and total parity against
tests/golden/registry.tsv.
"""
import argparse
import difflib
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


def resolve_input(args, root: Path) -> Path:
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


def load_results(path: Path):
    if path.suffix == ".jsonl":
        return iter_jsonl(path), None
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or not isinstance(data.get("results"), list):
        raise SystemExit(f"{path} is not a results JSON report")
    return iter(data["results"]), data.get("total")


def load_expected_registry(path: Path):
    if not path.is_file():
        raise SystemExit(f"expected registry file not found: {path}")
    total = 0
    domain_counts = {}
    records = {}
    for line_no, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("|")
        if len(parts) != 4 or not parts[0] or not parts[1] or not parts[2]:
            raise SystemExit(f"malformed registry row {path}:{line_no}: {raw!r}")
        test_id, domain, category, difficulty = parts
        if test_id in records:
            raise SystemExit(f"duplicate test ID in expected registry {path}:{line_no}: {test_id!r}")
        records[test_id] = (domain, category, difficulty)
        total += 1
        domain_counts[domain] = domain_counts.get(domain, 0) + 1
    if total == 0:
        raise SystemExit(f"expected registry file is empty: {path}")
    return total, domain_counts, records


def sorted_counts(counts: dict) -> dict:
    return {key: counts[key] for key in sorted(counts)}


def build_matrix(input_path: Path, args, expected_registry) -> dict:
    records, declared_total = load_results(input_path)
    cats = {}
    total_seen = 0
    ids_seen = set()
    domain_counts = {}
    reg_records = expected_registry[2] if expected_registry is not None else None
    for r in records:
        if not isinstance(r, dict):
            raise SystemExit(f"{input_path}: result record is not an object")
        total_seen += 1
        rid = str(r.get("id", ""))
        if not rid:
            raise SystemExit(f"{input_path}: result record missing id")
        if rid in ids_seen:
            raise SystemExit(f"{input_path}: duplicate result ID {rid!r}")
        ids_seen.add(rid)
        domain = str(r.get("domain", ""))
        category = str(r.get("category", ""))
        if not domain or not category:
            raise SystemExit(f"{input_path}: result {rid!r} missing domain/category")
        if reg_records is not None and rid in reg_records:
            exp_domain, exp_category, exp_difficulty = reg_records[rid]
            if domain != exp_domain:
                raise SystemExit(
                    f"{input_path}: result {rid!r} domain {domain!r} != registry {exp_domain!r}"
                )
            if category != exp_category:
                raise SystemExit(
                    f"{input_path}: result {rid!r} category {category!r} != registry {exp_category!r}"
                )
            difficulty = str(r.get("difficulty", ""))
            if difficulty != exp_difficulty:
                raise SystemExit(
                    f"{input_path}: result {rid!r} difficulty {difficulty!r} != registry {exp_difficulty!r}"
                )
        domain_counts[domain] = domain_counts.get(domain, 0) + 1
        c = cats.get(category)
        if c is None:
            c = cats[category] = {
                "domain": domain,
                "category": category,
                "total": 0,
                "status_counts": {},
                "capability_states": {},
                "backends": set(),
                "routes": set(),
                "comparators": set(),
                "failure_kinds": {},
                "subcases": {},
                "sample": {},
            }
        elif c["domain"] != domain:
            raise SystemExit(
                f"{input_path}: category {category!r} appears in multiple domains "
                f"({c['domain']!r}, {domain!r})"
            )
        c["total"] += 1
        for field, target in [
            ("status", "status_counts"),
            ("engine_failure_kind", "failure_kinds"),
        ]:
            value = r.get(field, "") or "(none)"
            c[target][value] = c[target].get(value, 0) + 1
        state = str(r.get("engine_capability_state", "")).split(":")[0]
        c["capability_states"][state] = c["capability_states"].get(state, 0) + 1
        for field, target in [
            ("engine_backend", "backends"),
            ("engine_route", "routes"),
            ("engine_compare_kind", "comparators"),
        ]:
            value = r.get(field, "")
            if value:
                c[target].add(str(value))
        # Per-category subcase index is not serialized directly; group by
        # observed status/failure-kind to give an auditable per-subcase view.
        key = (
            f"status={r.get('status', '')};"
            f"kind={r.get('engine_failure_kind', '') or 'none'};"
            f"route={r.get('engine_route', '')}"
        )
        sc = c["subcases"].get(key)
        if sc is None:
            sc = c["subcases"][key] = {"count": 0, "sample_id": rid}
        elif rid < sc["sample_id"]:
            sc["sample_id"] = rid
        sc["count"] += 1
        if not c["sample"] or rid < c["sample"]["id"]:
            c["sample"] = {
                "id": rid,
                "request": r.get("engine_request", ""),
                "expected": r.get("engine_expected", ""),
                "comparator": r.get("engine_compare_kind", ""),
            }

    if total_seen == 0:
        raise SystemExit(f"{input_path}: report contains no results")
    if declared_total is not None and declared_total != total_seen:
        raise SystemExit(
            f"{input_path}: declared total {declared_total} != {total_seen} result records"
        )
    if args.expected_total is not None and total_seen != args.expected_total:
        raise SystemExit(
            f"{input_path}: saw {total_seen} results, expected {args.expected_total}"
        )
    if expected_registry is not None:
        reg_total, reg_domains, reg_records = expected_registry
        if total_seen != reg_total:
            raise SystemExit(
                f"{input_path}: saw {total_seen} results, expected registry total {reg_total}"
            )
        reg_ids = set(reg_records)
        if ids_seen != reg_ids:
            missing = sorted(reg_ids - ids_seen)
            extra = sorted(ids_seen - reg_ids)
            raise SystemExit(
                f"{input_path}: result IDs do not match registry "
                f"(missing {len(missing)}, unexpected {len(extra)})"
            )
        if domain_counts != reg_domains:
            raise SystemExit(
                f"{input_path}: domain counts do not match registry "
                f"({sorted(domain_counts.items())} != {sorted(reg_domains.items())})"
            )

    rendered_categories = []
    for key in sorted(cats, key=lambda k: (cats[k]["domain"], k)):
        c = cats[key]
        rendered_categories.append(
            {
                "domain": c["domain"],
                "category": c["category"],
                "total": c["total"],
                "status_counts": sorted_counts(c["status_counts"]),
                "capability_states": sorted_counts(c["capability_states"]),
                "backends": sorted(c["backends"]),
                "routes": sorted(c["routes"]),
                "comparators": sorted(c["comparators"]),
                "failure_kinds": sorted_counts(c["failure_kinds"]),
                "subcases": {k: c["subcases"][k] for k in sorted(c["subcases"])},
                "sample": c["sample"],
            }
        )
    return {
        "schema_version": "1",
        "total_categories": len(rendered_categories),
        "total_tests": total_seen,
        "categories": rendered_categories,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", default=".")
    ap.add_argument("--engine", default="sympy")
    ap.add_argument("--input", default="")
    ap.add_argument("--output", default="reports/capability_matrix.json")
    ap.add_argument("--check", action="store_true",
                    help="verify the existing output matches generated content")
    ap.add_argument("--expected-total", type=int, default=None,
                    help="require this exact number of result records")
    ap.add_argument("--expected-registry", default="",
                    help="require full-corpus ID/domain parity with a registry golden TSV")
    args = ap.parse_args()
    if args.expected_total is not None and args.expected_total <= 0:
        raise SystemExit("--expected-total must be positive")

    root = Path(args.root)
    input_path = resolve_input(args, root)
    expected_registry = None
    if args.expected_registry:
        expected_registry = load_expected_registry(Path(args.expected_registry))
        reg_total = expected_registry[0]
        if args.expected_total is not None and args.expected_total != reg_total:
            raise SystemExit(
                f"--expected-total {args.expected_total} conflicts with "
                f"expected registry total {reg_total}"
            )

    out = build_matrix(input_path, args, expected_registry)
    rendered = json.dumps(out, indent=2) + "\n"
    path = root / args.output
    if args.check:
        if not path.is_file():
            raise SystemExit(f"capability matrix output not found: {path}")
        existing = path.read_text(encoding="utf-8")
        if existing != rendered:
            diff = list(
                difflib.unified_diff(
                    existing.splitlines(),
                    rendered.splitlines(),
                    fromfile=str(path),
                    tofile=f"{path} (generated)",
                    lineterm="",
                )
            )
            preview = "\n".join(diff[:80])
            raise SystemExit(
                f"capability matrix drift detected for {path}:\n{preview}"
            )
        print(
            f"capability matrix check OK: {out['total_categories']} categories, "
            f"{out['total_tests']} tests in {path}"
        )
        return 0

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(rendered, encoding="utf-8")
    print(
        f"Wrote capability matrix for {out['total_categories']} categories and "
        f"{out['total_tests']} tests to {path} (input: {input_path})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
