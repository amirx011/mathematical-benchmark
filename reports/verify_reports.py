#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Validate generated Mathematical Benchmark reports for internal consistency and schema.

The canonical artifacts are `results.<engine>.jsonl` (one test result per
line), the compact `summary.<engine>.json`, the streamed CSV/Markdown reports and
the compatibility `results.<engine>.json`.  When the JSONL stream exists it is
validated line-by-line so verification memory does not grow with report size.
Legacy JSON-only reports are still supported as a fallback.
"""
import argparse
import csv
import itertools
import json
import re
import sys
from pathlib import Path

try:
    import jsonschema
except Exception as e:  # pragma: no cover
    print(f"jsonschema unavailable: {e}", file=sys.stderr)
    sys.exit(2)


STATUSES = [
    "pass", "FAIL", "not supported", "wrong engine answer",
    "ERROR", "TIMEOUT", "INVALID_TEST", "Crash", "OOM",
]
ALLOWED_FAILURE_KINDS = {
    "", "answer_mismatch", "incomplete_answer", "wrong_numeric_value",
    "wrong_symbolic_expression", "malformed_response", "engine_runtime_error",
    "request_rejected_on_supported_capability", "timeout", "engine_crash", "oom",
}
VALID_PROFILES = {
    "full", "all", "default", "fast", "ci", "light", "standard",
    "heavy", "stress", "micro",
}
VALID_COST_CLASSES = {"micro", "standard", "heavy", "stress"}
VALID_ORACLE_MODES = {"live", "record", "replay"}
CSV_HEADER = [
    "id", "domain", "category", "difficulty", "status", "elapsed_ms", "error",
    "output", "engine_backend", "engine_route", "engine_status", "engine_request",
    "engine_result", "engine_evidence", "engine_capability_state", "engine_expected",
    "engine_answer", "engine_compare_kind", "engine_compare_detail", "engine_failure_kind",
]
CSV_JSON_FIELDS = {
    0: "id", 1: "domain", 2: "category", 4: "status", 6: "error",
    7: "output", 8: "engine_backend", 9: "engine_route", 10: "engine_status",
    11: "engine_request", 12: "engine_result", 13: "engine_evidence",
    14: "engine_capability_state", 15: "engine_expected", 16: "engine_answer",
    17: "engine_compare_kind", 18: "engine_compare_detail", 19: "engine_failure_kind",
}


def csv_field_value(rec, field):
    return str(rec.get(field, ""))


def make_validator(schema):
    cls = jsonschema.validators.validator_for(schema)
    cls.check_schema(schema)
    return cls(schema)


def classify_capability(value):
    state = str(value or "")
    if state in ("", "skipped"):
        return "skipped"
    if state.startswith("NOT_"):
        return "unsupported"
    return "supported"


def check_record(r, index, ids_seen, counts, coverage, errors,
                 domain_counts=None, expected_records=None):
    oracle_source = r.get("oracle_source", "")
    if oracle_source not in ("", "live", "cache"):
        errors.append(f"{r.get('id')!r}: invalid oracle_source {oracle_source!r}")
    st = r.get("status")
    if st not in counts:
        errors.append(f"result {index} has invalid status {st!r}")
    else:
        counts[st] += 1
    rid = r.get("id")
    if domain_counts is not None:
        dom = str(r.get("domain", ""))
        domain_counts[dom] = domain_counts.get(dom, 0) + 1
    if expected_records is not None and rid in expected_records:
        exp_domain, exp_category, exp_difficulty = expected_records[rid]
        if str(r.get("domain", "")) != exp_domain:
            errors.append(
                f"{rid}: domain {r.get('domain')!r} != expected registry {exp_domain!r}"
            )
        if str(r.get("category", "")) != exp_category:
            errors.append(
                f"{rid}: category {r.get('category')!r} != expected registry {exp_category!r}"
            )
        if str(r.get("difficulty", "")) != exp_difficulty:
            errors.append(
                f"{rid}: difficulty {r.get('difficulty')!r} != expected registry {exp_difficulty!r}"
            )
    if rid in ids_seen:
        errors.append(f"duplicate test ID in results: {rid!r}")
    else:
        ids_seen.add(rid)
    cap_state = str(r.get("engine_capability_state", ""))
    if cap_state.startswith("SUPPORTED_LIVE"):
        errors.append(f"{rid}: SUPPORTED_LIVE means the capability manifest is stale for {r.get('category')!r}")
    if cap_state.startswith("NOT_IMPLEMENTED"):
        errors.append(f"{rid}: NOT_IMPLEMENTED means {r.get('category')!r} is missing from the capability manifest")
    fk = r.get("engine_failure_kind", "")
    if fk not in ALLOWED_FAILURE_KINDS:
        errors.append(f"{rid}: invalid failure kind {fk!r}")
    if st == "wrong engine answer":
        if not fk:
            errors.append(f"{rid}: wrong engine answer missing failure kind")
        if not r.get("engine_expected"):
            errors.append(f"{rid}: wrong engine answer missing engine_expected")
        if not r.get("engine_compare_detail"):
            errors.append(f"{rid}: wrong engine answer missing compare detail")
        if not r.get("engine_route") or r.get("engine_route") == "none":
            errors.append(f"{rid}: wrong engine answer missing route")
    if st in ("pass", "not supported", "wrong engine answer"):
        if not r.get("engine_route") or r.get("engine_route") in ("none", "adapter"):
            errors.append(f"{rid}: engine-evaluated result missing route")
        if not r.get("engine_capability_state"):
            errors.append(f"{rid}: missing capability state")
    if st == "not supported":
        if fk:
            errors.append(f"{rid}: not supported must not carry failure kind")
        if not str(r.get("engine_capability_state", "")).startswith("NOT_"):
            errors.append(f"{rid}: not supported capability state not NOT_*: {r.get('engine_capability_state')}")
    if st in ("FAIL", "ERROR", "TIMEOUT", "INVALID_TEST", "Crash", "OOM"):
        if r.get("engine_capability_state") != "skipped":
            errors.append(f"{rid}: local failure capability state should be skipped")
    cov = classify_capability(cap_state)
    coverage[cov] += 1


def iter_generated_results_json(path):
    """Stream records from the compact JSON emitted by report_stream.cpp."""
    decoder = json.JSONDecoder()
    found_results = False
    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not found_results:
                if line == '"results": [' or line.startswith('"results": ['):
                    found_results = True
                continue
            if line in ("]", "]", "  ]"):
                return
            if not line:
                continue
            if line.endswith(","):
                line = line[:-1].rstrip()
            obj, end = decoder.raw_decode(line)
            if line[end:].strip():
                raise ValueError(f"trailing data in results.json line: {raw[:120]!r}")
            yield obj
    if not found_results:
        raise ValueError("results array not found")


def iter_jsonl(path):
    with path.open("r", encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line:
                continue
            try:
                obj = json.loads(line)
            except Exception as exc:
                raise ValueError(f"malformed JSONL record {path.name}:{line_no}: {exc}") from exc
            if not isinstance(obj, dict):
                raise ValueError(f"JSONL record {path.name}:{line_no} is not an object")
            yield obj


def verify_streaming(root, engine, schema, jsonl_path, summary_path, json_path,
                     csv_path, md_path, args, errors, expected_records=None):
    if not summary_path.exists():
        errors.append(f"missing {summary_path}")
        return None, []
    try:
        summary = json.loads(summary_path.read_text())
    except Exception as exc:
        errors.append(f"{summary_path.name} is not valid JSON: {exc}")
        return None, []

    if schema is not None:
        summary_schema = json.loads(json.dumps(schema))
        props = summary_schema.get("properties", {})
        props.pop("results", None)
        summary_schema["required"] = [x for x in summary_schema.get("required", [])
                                      if x != "results"]
        try:
            jsonschema.validate(summary, summary_schema)
        except Exception as exc:
            errors.append(f"{summary_path.name} schema validation failed: {exc}")

    generated_at = str(summary.get("generated_at", ""))
    run_id = str(summary.get("run_id", ""))
    if not generated_at:
        errors.append(f"{summary_path.name} missing generated_at metadata")
    if not run_id:
        errors.append(f"{summary_path.name} missing run_id metadata")
    if summary.get("engine") not in (None, engine):
        errors.append(f"{summary_path.name} engine mismatch: {summary.get('engine')!r} != {engine!r}")
    check_summary_metadata(summary, summary_path.name, errors)

    item_validator = None
    if schema is not None:
        item_schema = schema.get("properties", {}).get("results", {}).get("items")
        if item_schema:
            item_validator = make_validator(item_schema)

    counts = {s: 0 for s in STATUSES}
    coverage = {"supported": 0, "unsupported": 0, "skipped": 0}
    domain_counts = {}
    ids_seen = set()
    ids = []
    total = 0
    supported_passes = 0
    schema_errors = 0

    csv_fh = None
    csv_reader = None
    if not csv_path.exists():
        errors.append(f"missing {csv_path}")
    else:
        csv_fh = csv_path.open(newline="", encoding="utf-8")
        csv_reader = csv.reader(csv_fh)
        try:
            header = next(csv_reader)
        except StopIteration:
            header = []
            errors.append("empty CSV")
        if header and header != CSV_HEADER:
            errors.append(f"CSV header mismatch: {header}")
        elif not header:
            csv_reader = None

    try:
        for index, rec in enumerate(iter_jsonl(jsonl_path)):
            total += 1
            if item_validator is not None:
                for schema_error in item_validator.iter_errors(rec):
                    print(f"  schema: {schema_path_name(schema_errors, rec)}: {schema_error.message}", file=sys.stderr)
                    schema_errors += 1
                    break
            check_record(rec, index, ids_seen, counts, coverage, errors,
                         domain_counts, expected_records)
            if classify_capability(rec.get("engine_capability_state")) == "supported" and rec.get("status") == "pass":
                supported_passes += 1
            ids.append(rec.get("id"))
            if csv_reader is not None:
                try:
                    row = next(csv_reader)
                except StopIteration:
                    errors.append(f"CSV is missing row for result {index} ({rec.get('id')})")
                    csv_reader = None
                    row = None
                if row is not None:
                    if len(row) != len(CSV_HEADER):
                        errors.append(f"CSV row {index + 1} has {len(row)} columns, expected {len(CSV_HEADER)}")
                    else:
                        for col, field in CSV_JSON_FIELDS.items():
                            if row[col] != csv_field_value(rec, field):
                                errors.append(f"CSV row {index + 1} column {col} ({field}) mismatch")
    except ValueError as exc:
        errors.append(str(exc))

    if csv_reader is not None:
        extra = sum(1 for _ in csv_reader)
        if extra:
            errors.append(f"CSV has {extra} extra row(s) beyond JSONL records")
    if csv_fh is not None:
        csv_fh.close()

    if summary.get("total") != total:
        errors.append(f"total mismatch: total={summary.get('total')} jsonl={total}")
    if getattr(args, "expected_total", None) is not None and total != args.expected_total:
        errors.append(f"expected {args.expected_total} results, got {total}")
    expected_domains = getattr(args, "expected_domain_counts", None)
    check_domains(domain_counts, expected_domains, "results", errors)

    summary_counts = summary.get("summary", {})
    for s in STATUSES:
        if summary_counts.get(s, 0) != counts[s]:
            errors.append(f"summary[{s}]={summary_counts.get(s)} does not match result count {counts[s]}")
    if set(summary_counts.keys()) - set(STATUSES):
        errors.append(f"unexpected summary keys: {set(summary_counts.keys()) - set(STATUSES)}")

    supported = coverage["supported"]
    unsupported = coverage["unsupported"]
    skipped = coverage["skipped"]
    if summary.get("supported") != supported:
        errors.append(f"supported={summary.get('supported')} does not match supported total {supported}")
    if summary.get("unsupported") != unsupported:
        errors.append(f"unsupported={summary.get('unsupported')} does not match unsupported total {unsupported}")
    if summary.get("skipped") != skipped:
        errors.append(f"skipped={summary.get('skipped')} does not match skipped total {skipped}")
    expected_cov = 100.0 * supported / total if total else 0.0
    if abs(float(summary.get("coverage_percent", -1)) - expected_cov) > 1e-6:
        errors.append(f"coverage_percent={summary.get('coverage_percent')} does not match {expected_cov}")
    expected_acc = 100.0 * supported_passes / supported if supported else 0.0
    if abs(float(summary.get("accuracy_on_supported_percent", -1)) - expected_acc) > 1e-6:
        errors.append(f"accuracy_on_supported_percent={summary.get('accuracy_on_supported_percent')} does not match {expected_acc}")

    # Verify the compatibility JSON file contains the same streamed records.
    if not json_path.exists():
        errors.append(f"missing {json_path}")
    else:
        try:
            json_ids = []
            for index, (a, b) in enumerate(itertools.zip_longest(
                    iter_jsonl(jsonl_path), iter_generated_results_json(json_path))):
                if a is None or b is None:
                    errors.append(f"{json_path.name} result count differs from {jsonl_path.name} at index {index}")
                    continue
                if a != b:
                    errors.append(f"{json_path.name} record {index} ({a.get('id')}) differs from JSONL")
                    break
                json_ids.append(b.get("id"))
        except Exception as exc:
            # Legacy pretty-printed JSON objects spanning multiple lines.
            try:
                legacy = json.loads(json_path.read_text())
                if legacy.get("results") != [r for r in iter_jsonl(jsonl_path)]:
                    errors.append(f"{json_path.name} results differ from {jsonl_path.name}")
            except Exception as inner:
                errors.append(f"{json_path.name} could not be validated from JSONL: {exc}; fallback failed: {inner}")

    # Markdown summary consistency.
    if not md_path.exists():
        errors.append(f"missing {md_path}")
    else:
        md = md_path.read_text()
        if "Wrong Engine Answer Details" not in md:
            errors.append("Markdown missing Wrong Engine Answer Details section")
        if "Live Capability Promotions" not in md:
            errors.append("Markdown missing Live Capability Promotions section")
        if "not supported" not in md:
            errors.append("Markdown missing not supported summary/section")
        if generated_at and f"Generated at: `{generated_at}`" not in md:
            errors.append("Markdown generated_at does not match results.json")
        if run_id and f"Run ID: `{run_id}`" not in md:
            errors.append("Markdown run_id does not match results.json")
        for label, st in [("pass", "pass"), ("not supported", "not supported"),
                          ("wrong engine answer", "wrong engine answer"), ("FAIL", "FAIL"),
                          ("ERROR", "ERROR"), ("TIMEOUT", "TIMEOUT"),
                          ("INVALID_TEST", "INVALID_TEST"), ("Crash", "Crash"),
                          ("OOM", "OOM")]:
            m = re.search(r"^\|\s*" + re.escape(label) + r"[^|]*\|\s*(\d+)\s*\|", md, re.M)
            if not m:
                errors.append(f"Markdown summary missing row for {label}")
            elif int(m.group(1)) != counts[st]:
                errors.append(f"Markdown count for {label}: {m.group(1)} != {counts[st]}")

    check_local_failures(counts, args, errors)
    if schema_errors:
        errors.append(f"{schema_errors} JSONL record(s) failed schema validation")
    return {"generated_at": generated_at, "run_id": run_id,
            "engine": summary.get("engine")}, ids


def schema_path_name(count, rec):
    return rec.get("id", f"record-{count}") if isinstance(rec, dict) else f"record-{count}"


def check_summary_metadata(summary, name, errors):
    if "profile" in summary and summary.get("profile") not in VALID_PROFILES:
        errors.append(f"{name} has invalid profile metadata: {summary.get('profile')!r}")
    if "cost_class" in summary:
        raw = summary.get("cost_class")
        if not isinstance(raw, str):
            errors.append(f"{name} has non-string cost_class metadata: {raw!r}")
        elif raw:
            classes = [item.strip() for item in raw.split(",") if item.strip()]
            if not classes:
                errors.append(f"{name} has empty cost_class metadata list: {raw!r}")
            for cost_class in classes:
                if cost_class not in VALID_COST_CLASSES:
                    errors.append(
                        f"{name} has invalid cost_class metadata entry: {cost_class!r}"
                    )
    if "oracle_mode" in summary and summary.get("oracle_mode") not in VALID_ORACLE_MODES:
        errors.append(
            f"{name} has invalid oracle_mode metadata: {summary.get('oracle_mode')!r}"
        )
    if "oracle_cache" in summary and summary.get("oracle_cache") is not None \
            and not isinstance(summary.get("oracle_cache"), str):
        errors.append(
            f"{name} has invalid oracle_cache metadata: {summary.get('oracle_cache')!r}"
        )


def check_domains(domain_counts, expected_domains, label, errors):
    if not expected_domains:
        return
    for dom, expected_count in expected_domains.items():
        if domain_counts.get(dom, 0) != expected_count:
            errors.append(
                f"{label} domain {dom}: expected {expected_count} results, "
                f"got {domain_counts.get(dom, 0)}"
            )
    unexpected = sorted(set(domain_counts) - set(expected_domains))
    if unexpected:
        errors.append(f"{label} unexpected domains: {unexpected}")


def check_local_failures(counts, args, errors):
    if not getattr(args, "forbid_local_failures", False):
        return
    for status in ("FAIL", "ERROR", "TIMEOUT", "INVALID_TEST", "Crash", "OOM"):
        if counts.get(status, 0):
            errors.append(
                f"--forbid-local-failures: found {counts[status]} result(s) with status {status}"
            )


def load_expected_registry(path: Path):
    if not path.is_file():
        raise ValueError(f"expected registry file not found: {path}")
    total = 0
    domain_counts = {}
    records = {}
    for line_no, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("|")
        if len(parts) != 4 or not parts[0] or not parts[1] or not parts[2]:
            raise ValueError(f"malformed registry row {path}:{line_no}: {raw!r}")
        test_id, domain, category, difficulty = parts
        if test_id in records:
            raise ValueError(f"duplicate test ID in expected registry {path}:{line_no}: {test_id!r}")
        records[test_id] = (domain, category, difficulty)
        total += 1
        domain_counts[domain] = domain_counts.get(domain, 0) + 1
    if total == 0:
        raise ValueError(f"expected registry file is empty: {path}")
    return total, domain_counts, records


def finish(errors):
    if errors:
        print(f"Report verification FAILED ({len(errors)} issue(s)):", file=sys.stderr)
        for e in errors:
            print(f"  - {e}", file=sys.stderr)
        return 1
    print("Report verification passed: schema, JSONL, CSV, Markdown, summary, datasets and status counts are consistent.")
    return 0


def main() -> int:
    global schema_path_name
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--report-dir", default="")
    ap.add_argument("--engine", default="sympy")
    ap.add_argument("--baseline-dir", default="")
    ap.add_argument("--allow-subset", action="store_true",
                    help="Allow filtered runs that did not select the full corpus")
    ap.add_argument("--expected-total", type=int, default=None,
                    help="optional strict expected result count")
    ap.add_argument("--expected-domain-counts", default="",
                    help="optional strict per-domain counts, e.g. algebra=1000,ode=1000")
    ap.add_argument("--expected-registry", default="",
                    help="strictly match result IDs/counts against a registry golden TSV")
    ap.add_argument("--forbid-local-failures", action="store_true",
                    help="fail when any FAIL/ERROR/TIMEOUT/INVALID_TEST/Crash/OOM result exists")
    ap.add_argument("--binary", default="",
                    help="explicit binary path for artifact freshness checks")
    ap.add_argument("--strict-run-id", action="store_true",
                    help="require dataset run_id/generated_at to match the report")
    args = ap.parse_args()
    if args.expected_domain_counts:
        parsed_counts = {}
        for item in args.expected_domain_counts.split(","):
            item = item.strip()
            if not item:
                continue
            if "=" not in item:
                ap.error(f"invalid --expected-domain-counts entry: {item!r}")
            dom, count = item.split("=", 1)
            try:
                parsed_counts[dom.strip()] = int(count)
            except ValueError:
                ap.error(f"invalid --expected-domain-counts entry: {item!r}")
        args.expected_domain_counts = parsed_counts
    else:
        args.expected_domain_counts = {}
    root = Path(args.root)
    engine = args.engine
    errors = []
    expected_records = None
    if args.expected_registry:
        try:
            reg_total, reg_domains, expected_records = load_expected_registry(
                Path(args.expected_registry))
        except (OSError, ValueError) as exc:
            print(f"Report verification FAILED: {exc}", file=sys.stderr)
            return 1
        if args.expected_total is not None and args.expected_total != reg_total:
            print(
                "Report verification FAILED: --expected-total "
                f"{args.expected_total} conflicts with expected registry total {reg_total}",
                file=sys.stderr,
            )
            return 1
        if args.expected_domain_counts and args.expected_domain_counts != reg_domains:
            print(
                "Report verification FAILED: --expected-domain-counts conflicts "
                "with expected registry domain counts",
                file=sys.stderr,
            )
            return 1
        args.expected_total = reg_total
        args.expected_domain_counts = dict(reg_domains)

    schema_file = root / "reports" / "results.schema.json"
    if not schema_file.exists():
        schema_file = Path(__file__).resolve().parent / "results.schema.json"
    if not schema_file.exists():
        errors.append(f"missing schema {schema_file}")
        schema = None
    else:
        schema = json.loads(schema_file.read_text())

    report_root = Path(args.report_dir) if args.report_dir else root
    jsonl_path = report_root / "reports" / f"results.{engine}.jsonl"
    summary_path = report_root / "reports" / f"summary.{engine}.json"
    json_path = report_root / "reports" / f"results.{engine}.json"
    csv_path = report_root / "reports" / f"results.{engine}.csv"
    md_path = report_root / "reports" / f"VERIFICATION_REPORT.{engine}.md"

    meta = None
    ids = []
    if jsonl_path.exists():
        meta, ids = verify_streaming(root, engine, schema, jsonl_path, summary_path,
                                     json_path, csv_path, md_path, args, errors,
                                     expected_records)
    else:
        # Legacy JSON-only validation path.
        if not json_path.exists():
            errors.append(f"missing {json_path}")
            return finish(errors)
        data = json.loads(json_path.read_text())
        if schema is not None:
            try:
                jsonschema.validate(data, schema)
            except Exception as exc:
                errors.append(f"{json_path.name} schema validation failed: {exc}")
        generated_at = str(data.get("generated_at", ""))
        run_id = str(data.get("run_id", ""))
        if not generated_at:
            errors.append(f"{json_path.name} missing generated_at metadata")
        if not run_id:
            errors.append(f"{json_path.name} missing run_id metadata")
        if data.get("engine") not in (None, engine):
            errors.append(f"{json_path.name} engine mismatch: {data.get('engine')!r} != {engine!r}")
        check_summary_metadata(data, json_path.name, errors)
        results = data.get("results", [])
        counts = {s: 0 for s in STATUSES}
        coverage = {"supported": 0, "unsupported": 0, "skipped": 0}
        domain_counts = {}
        ids_seen = set()
        for index, rec in enumerate(results):
            check_record(rec, index, ids_seen, counts, coverage, errors,
                         domain_counts, expected_records)
            ids.append(rec.get("id"))
        total = len(results)
        if data.get("total") != total:
            errors.append(f"total mismatch: total={data.get('total')} results={total}")
        if getattr(args, "expected_total", None) is not None and total != args.expected_total:
            errors.append(f"expected {args.expected_total} results, got {total}")
        expected_domains = getattr(args, "expected_domain_counts", None)
        check_domains(domain_counts, expected_domains, "results", errors)
        summary_counts = data.get("summary", {})
        for s in STATUSES:
            if summary_counts.get(s, 0) != counts[s]:
                errors.append(f"summary[{s}]={summary_counts.get(s)} does not match result count {counts[s]}")
        if set(summary_counts.keys()) - set(STATUSES):
            errors.append(f"unexpected summary keys: {set(summary_counts.keys()) - set(STATUSES)}")
        supported = coverage["supported"]
        unsupported = coverage["unsupported"]
        skipped = coverage["skipped"]
        supported_passes = sum(1 for r in results
                               if classify_capability(r.get("engine_capability_state")) == "supported"
                               and r.get("status") == "pass")
        if "supported" in data and data.get("supported") != supported:
            errors.append(f"supported={data.get('supported')} does not match supported total {supported}")
        if "unsupported" in data and data.get("unsupported") != unsupported:
            errors.append(f"unsupported={data.get('unsupported')} does not match unsupported total {unsupported}")
        if "skipped" in data and data.get("skipped") != skipped:
            errors.append(f"skipped={data.get('skipped')} does not match skipped total {skipped}")
        if "coverage_percent" in data:
            expected_cov = 100.0 * supported / total if total else 0.0
            if abs(float(data["coverage_percent"]) - expected_cov) > 1e-6:
                errors.append(f"coverage_percent={data['coverage_percent']} does not match {expected_cov}")
        if "accuracy_on_supported_percent" in data:
            expected_acc = 100.0 * supported_passes / supported if supported else 0.0
            if abs(float(data["accuracy_on_supported_percent"]) - expected_acc) > 1e-6:
                errors.append(f"accuracy_on_supported_percent={data['accuracy_on_supported_percent']} does not match {expected_acc}")
        if not csv_path.exists():
            errors.append(f"missing {csv_path}")
        else:
            with csv_path.open(newline="", encoding="utf-8") as fh:
                rows = list(csv.reader(fh))
            if not rows:
                errors.append("empty CSV")
            else:
                if rows[0] != CSV_HEADER:
                    errors.append(f"CSV header mismatch: {rows[0]}")
                if len(rows) - 1 != len(results):
                    errors.append(f"CSV row count {len(rows)-1} != JSON results {len(results)}")
                for idx, row in enumerate(rows[1:]):
                    if len(row) != len(CSV_HEADER):
                        errors.append(f"CSV row {idx+1} has {len(row)} columns, expected {len(CSV_HEADER)}")
                        continue
                    rec = results[idx]
                    for col, field in CSV_JSON_FIELDS.items():
                        if row[col] != csv_field_value(rec, field):
                            errors.append(f"CSV row {idx+1} column {col} ({field}) mismatch")
        if not md_path.exists():
            errors.append(f"missing {md_path}")
        else:
            md = md_path.read_text()
            for label, st in [("pass", "pass"), ("not supported", "not supported"),
                              ("wrong engine answer", "wrong engine answer"), ("FAIL", "FAIL"),
                              ("ERROR", "ERROR"), ("TIMEOUT", "TIMEOUT"),
                              ("INVALID_TEST", "INVALID_TEST"), ("Crash", "Crash"),
                              ("OOM", "OOM")]:
                m = re.search(r"^\|\s*" + re.escape(label) + r"[^|]*\|\s*(\d+)\s*\|", md, re.M)
                if not m:
                    errors.append(f"Markdown summary missing row for {label}")
                elif int(m.group(1)) != counts[st]:
                    errors.append(f"Markdown count for {label}: {m.group(1)} != {counts[st]}")
        check_local_failures(counts, args, errors)
        meta = {"generated_at": generated_at, "run_id": run_id,
                "engine": data.get("engine")}

    if expected_records is not None:
        expected_ids = set(expected_records)
        actual_ids = set(ids)
        if actual_ids != expected_ids:
            missing = sorted(expected_ids - actual_ids)
            extra = sorted(actual_ids - expected_ids)
            details = []
            if missing:
                details.append(f"missing {len(missing)} (first: {missing[0]})")
            if extra:
                details.append(f"unexpected {len(extra)} (first: {extra[0]})")
            errors.append(
                "result IDs do not match expected registry: " + ", ".join(details)
            )

    generated_at = (meta or {}).get("generated_at", "")
    run_id = (meta or {}).get("run_id", "")

    # Dataset consistency and optional baseline comparison (any engine).
    if not args.allow_subset:
        dataset_root = root / "datasets"
        project_root = Path(__file__).resolve().parents[1]
        if dataset_root.is_dir() or root.resolve() == project_root:
            dataset_files = sorted(dataset_root.glob("*_tests.json")) if dataset_root.is_dir() else []
            if not dataset_files:
                errors.append(f"no dataset files found under {dataset_root}")
            all_dataset_ids = []
            dataset_domain_counts = {}
            for p in dataset_files:
                try:
                    d = json.loads(p.read_text())
                except Exception as exc:
                    errors.append(f"{p.name}: invalid JSON: {exc}")
                    continue
                if not isinstance(d, dict):
                    errors.append(f"{p.name}: dataset root is not an object")
                    continue
                domain = d.get("domain", "")
                if not isinstance(domain, str) or not domain:
                    errors.append(f"{p.name}: missing/invalid domain")
                tests = d.get("tests")
                if not isinstance(tests, list):
                    errors.append(f"{p.name}: missing/invalid tests array")
                    continue
                if d.get("count") != len(tests):
                    errors.append(f"{p.name}: count mismatch {d.get('count')} / {len(tests)}")
                for meta_key in ("generated_at", "run_id"):
                    if not d.get(meta_key):
                        errors.append(f"{p.name}: missing {meta_key}")
                if args.strict_run_id:
                    if generated_at and d.get("generated_at") != generated_at:
                        errors.append(f"{p.name}: generated_at does not match report")
                    if run_id and d.get("run_id") != run_id:
                        errors.append(f"{p.name}: run_id does not match report")
                for t in tests:
                    if not isinstance(t, dict):
                        errors.append(f"{p.name}: non-object test entry")
                        continue
                    for key in ("id", "domain", "category", "difficulty",
                                "description", "input", "expected", "validation"):
                        if not isinstance(t.get(key), str) or (key != "input" and not t.get(key)):
                            errors.append(f"{p.name}: test {t.get('id')!r} missing/invalid {key}")
                    if domain and t.get("domain") and t.get("domain") != domain:
                        errors.append(f"{p.name}: test {t.get('id')!r} domain mismatch")
                    all_dataset_ids.append(t.get("id"))
                if isinstance(domain, str) and domain:
                    dataset_domain_counts[domain] = dataset_domain_counts.get(domain, 0) + len(tests)
                if args.baseline_dir:
                    bp = Path(args.baseline_dir) / p.name
                    if bp.exists():
                        baseline = json.loads(bp.read_text())
                        volatile = ("generated_at", "run_id")
                        d_cmp = {k: v for k, v in d.items() if k not in volatile}
                        b_cmp = {k: v for k, v in baseline.items() if k not in volatile}
                        if b_cmp != d_cmp:
                            errors.append(f"{p.name}: differs from baseline dataset")
            if len(set(all_dataset_ids)) != len(all_dataset_ids):
                errors.append(f"dataset IDs total/unique mismatch: {len(all_dataset_ids)} / {len(set(all_dataset_ids))}")
            elif sorted(all_dataset_ids) != sorted(ids):
                errors.append("dataset IDs do not match results IDs")
            check_domains(dataset_domain_counts, args.expected_domain_counts,
                          "dataset", errors)
        else:
            print(f"Note: datasets/ absent under custom root {root}; skipping dataset consistency check.")

    # Freshness check: freshly rebuilt binary or artifacts must not be older.
    if args.binary:
        binary = Path(args.binary)
        if not binary.exists():
            errors.append(f"explicit binary not found: {binary}")
    else:
        binary = root / "build" / "mathematical_benchmark"
    if binary.exists():
        bin_mtime = binary.stat().st_mtime_ns
        artifacts = [json_path, csv_path, md_path]
        if jsonl_path.exists():
            artifacts.append(jsonl_path)
        if summary_path.exists():
            artifacts.append(summary_path)
        project_root = Path(__file__).resolve().parents[1]
        if not args.allow_subset and (
                (root / "datasets").is_dir() or root.resolve() == project_root):
            artifacts += sorted((root / "datasets").glob("*_tests.json"))
        for artifact in artifacts:
            if artifact.exists() and artifact.stat().st_mtime_ns < bin_mtime:
                errors.append(f"stale artifact {artifact}: older than {binary}; rerun the test suite")

    return finish(errors)


if __name__ == "__main__":
    sys.exit(main())
