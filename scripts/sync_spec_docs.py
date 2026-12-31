#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Regenerate and check the catalog sections of the paired spec Markdown docs.

Every operation, input schema and field, output shape, structured field,
comparator, and tolerance recorded in spec/*.json is rendered into the
matching spec/*.md file between the SPEC CATALOG markers. Run with --update
after editing any spec JSON file, or --check to verify the docs stay paired.
"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SPEC = ROOT / "spec"
BEGIN = "<!-- BEGIN SPEC CATALOG -->"
END = "<!-- END SPEC CATALOG -->"


def load(name: str) -> dict:
    return json.loads((SPEC / name).read_text(encoding="utf-8"))


def esc(value: object) -> str:
    text = str(value).replace("|", "\\|").replace("\n", " ")
    return text.strip()


def table(headers: list[str], rows: list[list[object]]) -> str:
    lines = ["| " + " | ".join(headers) + " |",
             "| " + " | ".join("---" for _ in headers) + " |"]
    for row in rows:
        lines.append("| " + " | ".join(esc(cell) for cell in row) + " |")
    return "\n".join(lines)


def render_operations() -> str:
    data = load("operations.json")
    rows = []
    for name, entry in data["operations"].items():
        rows.append([f"`{name}`", entry.get("profile", ""), entry.get("description", "")])
    return "\n".join([
        "## Complete operation catalog",
        "",
        f"All {len(rows)} canonical operations from `operations.json` are listed "
        "below with their profile and semantics.",
        "",
        table(["Operation", "Profile", "Description"], rows),
        "",
    ])


def render_inputs() -> str:
    data = load("inputs.json")
    parts = ["## Complete input schema catalog", ""]
    for schema, entry in data["inputs"].items():
        ops = entry.get("operations") or ([entry["operation"]] if "operation" in entry else [])
        parts.append(f"### `{schema}`")
        parts.append("")
        parts.append("Applies to: " + ", ".join(f"`{op}`" for op in ops))
        parts.append("")
        fields = entry.get("fields", {})
        rows = [[f"`{name}`", desc] for name, desc in fields.items()]
        parts.append(table(["Field", "Type / meaning"], rows))
        parts.append("")
    return "\n".join(parts)


def render_outputs() -> str:
    data = load("outputs.json")["outputs"]
    parts = ["## Complete output catalog", "", "### `answer_object`", ""]
    parts.append(table(["Key", "Meaning"],
                       [[f"`{k}`", v] for k, v in data["answer_object"].items()]))
    parts.append("")
    parts.append("### `canonical_shapes`")
    parts.append("")
    rows = []
    for name, shape in data["canonical_shapes"].items():
        rows.append([f"`{name}`", f"`{json.dumps(shape, ensure_ascii=False)}`"])
    parts.append(table(["Shape key", "Canonical JSON shape"], rows))
    parts.append("")
    return "\n".join(parts)


def render_fields() -> str:
    data = load("fields.json")
    parts = ["## Complete field catalog", ""]
    if "markers" in data:
        rows = []
        for name, entry in data["markers"].items():
            example = json.dumps(entry.get("example"), ensure_ascii=False)
            rows.append([f"`{name}`", entry.get("description", ""), f"`{example}`"])
        parts.append(table(["Marker", "Meaning", "Example"], rows))
        parts.append("")
    rows = []
    for name, entry in data["common_fields"].items():
        if isinstance(entry, dict):
            kind = entry.get("type", "")
            desc = entry.get("description", entry.get("shape", ""))
        else:
            kind = ""
            desc = entry
        rows.append([f"`{name}`", kind, desc])
    parts.append(table(["Field", "Type", "Description"], rows))
    parts.append("")
    return "\n".join(parts)


def render_comparators() -> str:
    data = load("comparators.json")["comparators"]
    rows = []
    for name, entry in data.items():
        aliases = ", ".join(entry.get("aliases", [])) or "-"
        rows.append([f"`{name}`", entry.get("type", ""), aliases,
                     entry.get("description", "")])
    return "\n".join([
        "## Complete comparator catalog",
        "",
        table(["Comparator", "Type", "Aliases", "Description"], rows),
        "",
    ])


def render_tolerances() -> str:
    data = load("tolerances.json")["tolerances"]
    rows = []
    for name, entry in data.items():
        rows.append([f"`{name}`", entry.get("abs", ""), entry.get("rel", ""),
                     entry.get("description", "")])
    return "\n".join([
        "## Complete tolerance catalog",
        "",
        table(["Tolerance", "Abs", "Rel", "Description"], rows),
        "",
    ])


TARGETS = {
    "operations.md": render_operations,
    "inputs.md": render_inputs,
    "outputs.md": render_outputs,
    "fields.md": render_fields,
    "comparators.md": render_comparators,
    "tolerances.md": render_tolerances,
}


def apply_catalog(path: Path, rendered: str) -> str:
    text = path.read_text(encoding="utf-8")
    block = f"{BEGIN}\n{rendered}{END}\n"
    if BEGIN in text and END in text:
        start = text.index(BEGIN)
        stop = text.index(END, start) + len(END)
        if text[stop:stop + 1] == "\n":
            stop += 1
        return text[:start] + block + text[stop:]
    if text and not text.endswith("\n"):
        text += "\n"
    return text + "\n" + block


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--update", action="store_true", help="rewrite catalog sections")
    mode.add_argument("--check", action="store_true", help="verify docs are current")
    args = parser.parse_args()
    if not args.update and not args.check:
        args.check = True

    failures: list[str] = []
    for filename, renderer in TARGETS.items():
        path = SPEC / filename
        rendered = renderer()
        updated = apply_catalog(path, rendered)
        if args.update:
            if updated != path.read_text(encoding="utf-8"):
                path.write_text(updated, encoding="utf-8")
                print(f"updated spec/{filename}")
        else:
            if updated != path.read_text(encoding="utf-8"):
                failures.append(f"spec/{filename}: catalog section is stale")
            if BEGIN not in updated or END not in updated:
                failures.append(f"spec/{filename}: missing catalog markers")

    if args.check:
        if failures:
            for failure in failures:
                print(f"error: {failure}", file=sys.stderr)
            print("run scripts/sync_spec_docs.py --update", file=sys.stderr)
            return 1
        print("spec docs sync check OK: operations, inputs, outputs, fields, "
              "comparators, and tolerances are fully documented")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
