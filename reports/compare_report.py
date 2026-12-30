#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate a side-by-side multi-engine verification/benchmark comparison report.

The script is engine-agnostic: any engine IDs and report inputs are accepted and
the baseline is selected explicitly with ``--baseline`` (default: first input).
Verification reports also include separate Core and Extended profile coverage
based on the operation taxonomy in ``spec/operations.json``.
"""
import argparse
import html
import json
import math
import statistics
import sys
from pathlib import Path

PROFILE_NAMES = ("core", "extended")


def resolve_input(root: Path, value: str) -> Path:
    candidates = [Path(value), root / value, root / "reports" / Path(value).name,
                  root / "reports" / value]
    for c in candidates:
        if c.exists():
            return c
    return Path(value)


def iter_jsonl(path: Path):
    with path.open("r", encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line:
                continue
            try:
                obj = json.loads(line)
            except Exception as exc:
                raise ValueError(f"malformed JSONL {path}:{line_no}: {exc}") from exc
            if isinstance(obj, dict):
                yield obj


def percentile(values, p):
    if not values:
        return 0.0
    vals = sorted(values)
    if len(vals) == 1:
        return float(vals[0])
    idx = p * (len(vals) - 1)
    lo = int(math.floor(idx))
    hi = int(math.ceil(idx))
    if lo == hi:
        return float(vals[lo])
    return float(vals[lo] + (vals[hi] - vals[lo]) * (idx - lo))


def load_operation_profiles(root: Path):
    """Load operation -> profile (core/extended) from spec/operations.json."""
    candidates = [root / "spec" / "operations.json",
                  Path(__file__).resolve().parents[1] / "spec" / "operations.json"]
    for path in candidates:
        if not path.exists():
            continue
        try:
            spec = json.loads(path.read_text())
        except Exception:
            continue
        ops = spec.get("operations", {})
        profiles = {}
        if isinstance(ops, dict):
            for op, entry in ops.items():
                if isinstance(entry, dict):
                    prof = entry.get("profile")
                else:
                    prof = None
                if prof in PROFILE_NAMES:
                    profiles[op] = prof
        return profiles
    return {}


def _coverage_state(result):
    state = str(result.get("engine_capability_state", ""))
    if state in ("", "skipped"):
        return "skipped"
    if state.startswith("NOT_"):
        return "unsupported"
    return "supported"


def _new_bucket():
    return {"total": 0, "supported": 0, "unsupported": 0, "skipped": 0,
            "passed": 0, "times": []}


def _add_bucket(bucket, state, status, elapsed):
    bucket["total"] += 1
    bucket[state] += 1
    if state == "supported" and status == "pass":
        bucket["passed"] += 1
    bucket["times"].append(elapsed)


def _new_profile_bucket():
    return {"total": 0, "supported": 0, "unsupported": 0, "skipped": 0, "passed": 0}


def _add_profile_bucket(bucket, state, status):
    bucket["total"] += 1
    bucket[state] += 1
    if state == "supported" and status == "pass":
        bucket["passed"] += 1


def _profile_metrics(bucket):
    total = bucket["total"]
    supported = bucket["supported"]
    return {
        "total": total,
        "supported": supported,
        "unsupported": bucket["unsupported"],
        "skipped": bucket["skipped"],
        "passed": bucket["passed"],
        "coverage_percent": 100.0 * supported / total if total else 0.0,
        "accuracy_on_supported_percent":
            100.0 * bucket["passed"] / supported if supported else 0.0,
    }


def summarize_verify_records(records, metadata, operation_profiles=None):
    """Stream verification records without materializing the result array."""
    operation_profiles = operation_profiles or {}
    total = 0
    skipped = 0
    unsupported = 0
    supported = 0
    passed = 0
    all_times = []
    domain_buckets = {}
    category_buckets = {}
    profile_buckets = {name: _new_profile_bucket() for name in PROFILE_NAMES}
    unclassified_bucket = _new_profile_bucket()
    for r in records:
        state = _coverage_state(r)
        status = r.get("status")
        t = float(r.get("elapsed_ms", 0.0) or 0.0)
        cat = r.get("category", "unknown")
        dom = r.get("domain", "unknown")
        op = str(r.get("operation", ""))
        profile = operation_profiles.get(op, "unclassified")
        total += 1
        if state == "skipped":
            skipped += 1
        elif state == "unsupported":
            unsupported += 1
        else:
            supported += 1
            if status == "pass":
                passed += 1
        all_times.append(t)
        _add_bucket(domain_buckets.setdefault(dom, _new_bucket()), state, status, t)
        _add_bucket(category_buckets.setdefault((dom, cat), _new_bucket()),
                    state, status, t)
        target = profile_buckets.get(profile, unclassified_bucket)
        _add_profile_bucket(target, state, status)
    coverage = 100.0 * supported / total if total else 0.0
    accuracy = 100.0 * passed / supported if supported else 0.0
    mean = statistics.fmean(all_times) if all_times else 0.0
    metrics = {
        "mode": "verify",
        "engine": metadata.get("engine") or metadata.get("id") or "engine",
        "engine_version": metadata.get("engine_version", ""),
        "total": total,
        "supported": supported,
        "covered": supported,
        "skipped": skipped,
        "unsupported": unsupported,
        "coverage_percent": coverage,
        "accuracy_on_supported_percent": accuracy,
        "core_coverage_percent": _profile_metrics(profile_buckets["core"])["coverage_percent"],
        "extended_coverage_percent": _profile_metrics(profile_buckets["extended"])["coverage_percent"],
        "profiles": {
            name: _profile_metrics(profile_buckets[name]) for name in PROFILE_NAMES
        },
        "p50_ms": percentile(all_times, 0.50),
        "p95_ms": percentile(all_times, 0.95),
        "mean_ms": mean,
        "ops_per_sec": (1000.0 / mean) if mean > 0 else 0.0,
        "peak_rss_kb": metadata.get("peak_rss_kb", 0.0),
    }
    if unclassified_bucket["total"]:
        metrics["profiles"]["unclassified"] = _profile_metrics(unclassified_bucket)
    metrics["domains"] = []
    for dom in sorted(domain_buckets):
        b = domain_buckets[dom]
        metrics["domains"].append({
            "domain": dom,
            "total": b["total"],
            "supported": b["supported"],
            "coverage_percent": 100.0 * b["supported"] / b["total"] if b["total"] else 0.0,
            "accuracy_on_supported_percent":
                100.0 * b["passed"] / b["supported"] if b["supported"] else 0.0,
            "p50_ms": percentile(b["times"], 0.50),
            "p95_ms": percentile(b["times"], 0.95),
        })
    metrics["categories"] = []
    for (dom, cat) in sorted(category_buckets):
        b = category_buckets[(dom, cat)]
        metrics["categories"].append({
            "domain": dom,
            "category": cat,
            "total": b["total"],
            "supported": b["supported"],
            "coverage_percent": 100.0 * b["supported"] / b["total"] if b["total"] else 0.0,
            "accuracy_on_supported_percent":
                100.0 * b["passed"] / b["supported"] if b["supported"] else 0.0,
            "p50_ms": percentile(b["times"], 0.50),
            "p95_ms": percentile(b["times"], 0.95),
        })
    return metrics


def summarize_verify(data, operation_profiles=None):
    return summarize_verify_records(data.get("results", []), data, operation_profiles)


def _sibling_jsonl(path: Path):
    if path.suffix == ".jsonl":
        return path
    candidate = path.with_suffix(".jsonl")
    return candidate if candidate.exists() else None


def _engine_from_filename(path: Path):
    name = path.name
    if name.startswith("results.") and name.endswith(".jsonl"):
        return name[len("results."):-len(".jsonl")]
    if name.startswith("results.") and name.endswith(".json"):
        return name[len("results."):-len(".json")]
    return ""


def _metadata_for_results(path: Path, jsonl_path: Path):
    name = jsonl_path.name
    if name.startswith("results.") and name.endswith(".jsonl"):
        summary = jsonl_path.with_name("summary." + name[len("results."):-len(".jsonl")] + ".json")
    else:
        summary = jsonl_path.with_name("summary.json")
    if summary.exists():
        try:
            meta = json.loads(summary.read_text())
            if isinstance(meta, dict) and meta.get("engine"):
                return meta
        except Exception:
            pass
    engine = _engine_from_filename(jsonl_path)
    return {"engine": engine} if engine else {}


def summarize_bench(data):
    ov = data.get("overall", {})
    metrics = {
        "mode": "bench",
        "engine": data.get("engine", "engine"),
        "engine_version": data.get("engine_version", ""),
        "total": int(data.get("selected_cases", data.get("benchmarked_cases", 0))),
        "covered": int(data.get("benchmarked_cases", 0)),
        "coverage_percent":
            100.0 * data.get("benchmarked_cases", 0) / data["selected_cases"]
            if data.get("selected_cases") else 0.0,
        "core_coverage_percent": None,
        "extended_coverage_percent": None,
        "profiles": {},
        "accuracy_on_supported_percent": None,
        "p50_ms": float(ov.get("p50_ms", ov.get("median_ms", 0.0)) or 0.0),
        "p95_ms": float(ov.get("p95_ms", 0.0) or 0.0),
        "mean_ms": float(ov.get("mean_ms", 0.0) or 0.0),
        "ops_per_sec": float(ov.get("ops_per_sec", ov.get("throughput_ops_s", 0.0)) or 0.0),
        "peak_rss_kb": float(data.get("peak_rss_kb", ov.get("peak_rss_kb", 0.0)) or 0.0),
    }
    metrics["domains"] = [
        {
            "domain": d.get("domain", "unknown"),
            "total": int(d.get("cases", 0)),
            "coverage_percent": None,
            "accuracy_on_supported_percent": None,
            "p50_ms": float(d.get("p50_ms", d.get("median_ms", 0.0)) or 0.0),
            "p95_ms": float(d.get("p95_ms", 0.0) or 0.0),
        }
        for d in data.get("domains", [])
    ]
    metrics["categories"] = [
        {
            "domain": c.get("domain", "unknown"),
            "category": c.get("category", "unknown"),
            "total": int(c.get("cases", 0)),
            "coverage_percent": None,
            "accuracy_on_supported_percent": None,
            "p50_ms": float(c.get("p50_ms", c.get("median_ms", 0.0)) or 0.0),
            "p95_ms": float(c.get("p95_ms", 0.0) or 0.0),
        }
        for c in data.get("categories", [])
    ]
    return metrics


def fmt_pct(v):
    return "n/a" if v is None else f"{v:.2f}%"


def fmt_ms(v):
    return f"{v:.4f}" if v is not None else "n/a"


def build_markdown(rows, root: Path):
    baseline = rows[0]
    base_p50 = baseline["p50_ms"] or 0.0
    lines = []
    lines.append("# Mathematical Benchmark — Multi-Engine Verification & Benchmark Comparison\n")
    lines.append(f"Generated from {len(rows)} report input(s).\n")
    lines.append("## Overall Leaderboard\n")
    lines.append("| Engine | Version | Mode | Total | Covered | Coverage | Core Coverage | Extended Coverage | Accuracy on Supported | p50 Latency (ms) | p95 Latency (ms) | Throughput (ops/s) | Peak RSS (KB) | Speedup vs Baseline | p50 Ratio (engine/base) |")
    lines.append("|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in rows:
        ratio = (r["p50_ms"] / base_p50) if (base_p50 > 0 and r["p50_ms"] is not None) else None
        speedup = (base_p50 / r["p50_ms"]) if (r["p50_ms"] and r["p50_ms"] > 0) else None
        lines.append(
            "| {engine} | {ver} | {mode} | {total} | {covered} | {cov} | {core} | {ext} | {acc} | {p50} | {p95} | {ops:.2f} | {rss:.0f} | {sp} | {ratio} |".format(
                engine=r["engine"], ver=r.get("engine_version") or "n/a", mode=r["mode"],
                total=r["total"], covered=r["covered"],
                cov=fmt_pct(r["coverage_percent"]),
                core=fmt_pct(r.get("core_coverage_percent")),
                ext=fmt_pct(r.get("extended_coverage_percent")),
                acc=fmt_pct(r.get("accuracy_on_supported_percent")),
                p50=fmt_ms(r["p50_ms"]), p95=fmt_ms(r["p95_ms"]),
                ops=r.get("ops_per_sec") or 0.0, rss=r.get("peak_rss_kb") or 0.0,
                sp=(f"{speedup:.3f}x" if speedup is not None else "n/a"),
                ratio=(f"{ratio:.3f}" if ratio is not None else "n/a")))
    lines.append("")
    lines.append(f"Baseline engine for speedup columns: `{baseline['engine']}`. "
                 "`p50 ratio` is `engine_p50 / baseline_p50`; speedup is its reciprocal.\n")

    lines.append("## Suite Profile Coverage\n")
    lines.append("| Engine | Profile | Total | Supported | Coverage | Accuracy on Supported |")
    lines.append("|---|---|---:|---:|---:|---:|")
    for r in rows:
        profiles = r.get("profiles") or {}
        if not profiles:
            lines.append(f"| {r['engine']} | core | n/a | n/a | n/a | n/a |")
            lines.append(f"| {r['engine']} | extended | n/a | n/a | n/a | n/a |")
            continue
        for name in list(PROFILE_NAMES) + sorted(k for k in profiles if k not in PROFILE_NAMES):
            p = profiles.get(name)
            if not p:
                continue
            lines.append(
                f"| {r['engine']} | {name} | {p['total']} | {p['supported']} | "
                f"{fmt_pct(p['coverage_percent'])} | "
                f"{fmt_pct(p['accuracy_on_supported_percent'])} |")
    lines.append("")

    lines.append("## Per-Domain Comparison\n")
    domains = sorted({d["domain"] for r in rows for d in r.get("domains", [])})
    lines.append("| Domain | Engine | Cases | Coverage | Accuracy on Supported | p50 (ms) | p95 (ms) | Speedup vs Baseline | p50 Ratio |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    for dom in domains:
        base_dom = next((d for d in baseline.get("domains", []) if d["domain"] == dom), None)
        base_dom_p50 = base_dom["p50_ms"] if base_dom else 0.0
        for r in rows:
            d = next((x for x in r.get("domains", []) if x["domain"] == dom), None)
            if not d:
                continue
            ratio = (d["p50_ms"] / base_dom_p50) if base_dom_p50 and d["p50_ms"] else None
            speedup = (base_dom_p50 / d["p50_ms"]) if d["p50_ms"] else None
            lines.append(
                f"| {dom} | {r['engine']} | {d['total']} | {fmt_pct(d.get('coverage_percent'))} | "
                f"{fmt_pct(d.get('accuracy_on_supported_percent'))} | {fmt_ms(d['p50_ms'])} | "
                f"{fmt_ms(d.get('p95_ms'))} | "
                f"{(f'{speedup:.3f}x' if speedup is not None else 'n/a')} | "
                f"{(f'{ratio:.3f}' if ratio is not None else 'n/a')} |")
    lines.append("")

    lines.append("## Category Coverage & Latency Detail\n")
    cats = sorted({(c["domain"], c["category"]) for r in rows for c in r.get("categories", [])})
    if cats:
        header = "| Domain | Category | Total | " + " | ".join(
            f"{r['engine']} cov | {r['engine']} acc | {r['engine']} p50 ms" for r in rows) + " |"
        lines.append(header)
        lines.append("|---|---|---:|" + "---:|---:|---:|" * len(rows))
        for dom, cat in cats:
            total = next((c["total"] for r in rows for c in r.get("categories", [])
                          if c["domain"] == dom and c["category"] == cat), 0)
            cells = []
            for r in rows:
                c = next((x for x in r.get("categories", [])
                          if x["domain"] == dom and x["category"] == cat), None)
                if c:
                    cells += [fmt_pct(c.get("coverage_percent")),
                              fmt_pct(c.get("accuracy_on_supported_percent")),
                              fmt_ms(c.get("p50_ms"))]
                else:
                    cells += ["n/a", "n/a", "n/a"]
            lines.append(f"| {dom} | {cat} | {total} | " + " | ".join(cells) + " |")
        lines.append("")
    return "\n".join(lines) + "\n"


def build_html(rows, markdown: str):
    baseline = rows[0]
    base_p50 = baseline["p50_ms"] or 0.0
    body = []
    body.append("<h1>Mathematical Benchmark — Multi-Engine Verification &amp; Benchmark Comparison</h1>")
    body.append("<table><thead><tr><th>Engine</th><th>Mode</th><th>Total</th><th>Covered</th>"
                "<th>Coverage</th><th>Core Coverage</th><th>Extended Coverage</th>"
                "<th>Accuracy</th><th>p50 ms</th><th>p95 ms</th>"
                "<th>ops/s</th><th>Peak RSS KB</th><th>Speedup</th><th>p50 ratio</th></tr></thead><tbody>")
    for r in rows:
        ratio = (r["p50_ms"] / base_p50) if (base_p50 > 0 and r["p50_ms"]) else None
        speedup = (base_p50 / r["p50_ms"]) if r["p50_ms"] else None
        body.append(
            "<tr><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td>"
            "<td>{}</td><td>{}</td><td>{}</td><td>{:.2f}</td><td>{:.0f}</td><td>{}</td><td>{}</td></tr>".format(
                html.escape(str(r["engine"])), html.escape(str(r["mode"])), r["total"],
                r["covered"], html.escape(fmt_pct(r["coverage_percent"])),
                html.escape(fmt_pct(r.get("core_coverage_percent"))),
                html.escape(fmt_pct(r.get("extended_coverage_percent"))),
                html.escape(fmt_pct(r.get("accuracy_on_supported_percent"))),
                fmt_ms(r["p50_ms"]), fmt_ms(r["p95_ms"]), float(r.get("ops_per_sec") or 0.0),
                float(r.get("peak_rss_kb") or 0.0),
                f"{speedup:.3f}x" if speedup is not None else "n/a",
                f"{ratio:.3f}" if ratio is not None else "n/a"))
    body.append("</tbody></table>")
    domains = sorted({d["domain"] for r in rows for d in r.get("domains", [])})
    if domains:
        body.append("<h2>Per-Domain Comparison</h2><table><thead><tr><th>Domain</th><th>Engine</th>"
                    "<th>Cases</th><th>Coverage</th><th>Accuracy</th><th>p50 ms</th><th>p95 ms</th></tr></thead><tbody>")
        for dom in domains:
            for r in rows:
                d = next((x for x in r.get("domains", []) if x["domain"] == dom), None)
                if not d:
                    continue
                body.append("<tr><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td></tr>".format(
                    html.escape(dom), html.escape(str(r["engine"])), d["total"],
                    html.escape(fmt_pct(d.get("coverage_percent"))),
                    html.escape(fmt_pct(d.get("accuracy_on_supported_percent"))),
                    fmt_ms(d.get("p50_ms")), fmt_ms(d.get("p95_ms"))))
        body.append("</tbody></table>")
    return ("<!doctype html><html><head><meta charset='utf-8'>"
            "<title>Mathematical Benchmark — Multi-Engine Comparison</title>"
            "<style>body{font-family:system-ui,sans-serif;margin:2rem;color:#1f2937}"
            "table{border-collapse:collapse;margin:1rem 0}th,td{border:1px solid #d1d5db;"
            "padding:.35rem .6rem;text-align:right}th{background:#f3f4f6}"
            "td:first-child,th:first-child{text-align:left}</style></head><body>"
            + "\n".join(body) + "</body></html>\n")


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Compare explicit benchmark report inputs. "
                    "Pass paths positionally or with --inputs; --baseline selects "
                    "the engine used as the speedup baseline (default: first input).")
    ap.add_argument("--root", default=".")
    ap.add_argument("--inputs", nargs="+", default=None,
                    help="explicit report file paths (JSON or JSONL)")
    ap.add_argument("positional_inputs", nargs="*", metavar="INPUT",
                    help="explicit report file paths (JSON or JSONL)")
    ap.add_argument("--output", default="")
    ap.add_argument("--baseline", default="",
                    help="engine id to use as the speedup baseline (default: first input)")
    args = ap.parse_args()
    inputs = list(args.inputs or []) + list(args.positional_inputs or [])
    if not inputs:
        ap.error("at least one explicit input report is required "
                 "(pass paths positionally or with --inputs)")
    root = Path(args.root)
    operation_profiles = load_operation_profiles(root)
    rows = []
    for value in inputs:
        p = resolve_input(root, value)
        if not p.exists():
            print(f"warning: comparison input not found: {value}", file=sys.stderr)
            continue
        if p.suffix == ".jsonl":
            try:
                meta = _metadata_for_results(p, p)
                metrics = summarize_verify_records(iter_jsonl(p), meta, operation_profiles)
            except Exception as exc:
                print(f"warning: failed to read {p}: {exc}", file=sys.stderr)
                continue
            metrics["source"] = str(p)
            rows.append(metrics)
            continue
        jsonl = _sibling_jsonl(p)
        if jsonl is not None:
            try:
                meta = _metadata_for_results(p, jsonl)
                metrics = summarize_verify_records(iter_jsonl(jsonl), meta, operation_profiles)
            except Exception as exc:
                print(f"warning: failed to stream {jsonl}: {exc}", file=sys.stderr)
                continue
            metrics["source"] = str(p)
            rows.append(metrics)
            continue
        data = json.loads(p.read_text())
        if "results" in data:
            metrics = summarize_verify(data, operation_profiles)
        elif "overall" in data or data.get("mode") == "bench":
            metrics = summarize_bench(data)
        else:
            print(f"warning: unrecognized report format: {p}", file=sys.stderr)
            continue
        metrics["source"] = str(p)
        rows.append(metrics)
    if not rows:
        print("compare_report: no readable inputs", file=sys.stderr)
        return 2
    if args.baseline:
        base = args.baseline
        idx = next((i for i, r in enumerate(rows) if r["engine"] == base), None)
        if idx is None:
            print(f"WARNING: baseline engine '{base}' not found in inputs; using first input",
                  file=sys.stderr)
        else:
            rows.insert(0, rows.pop(idx))
    markdown = build_markdown(rows, root)
    out = Path(args.output) if args.output else root / "reports" / "comparison.md"
    if not out.suffix:
        out = out.with_suffix(".md")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(markdown)
    html_out = out.with_suffix(".html")
    html_out.write_text(build_html(rows, markdown))
    payload = [{k: v for k, v in r.items()} for r in rows]
    json_out = out.with_suffix(".json")
    json_out.write_text(json.dumps({
        "schema_version": "1",
        "engines": payload,
    }, indent=2) + "\n")
    print(f"Comparison report written: {out}, {html_out}, {json_out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
