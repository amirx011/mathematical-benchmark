#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Enforce adapter library purity and manifest coverage contracts.

The pure SymPy adapter under adapters/sympy/ may use only SymPy and the Python
standard library: it must not import, reference, or dynamically load NumPy or
SciPy, must not use binary transport hooks, and must advertise only the JSONL
protocol. Every adapters/*/manifest.json must cover all capability keys with
allowed states and concrete reasons.
"""
import argparse
import ast
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FORBIDDEN_MODULES = {"numpy", "scipy"}
FORBIDDEN_NAMES = {"numpy", "scipy", "np"}
FORBIDDEN_PROTOCOL_NAMES = {"binary_frame_v1", "csr_v1", "__mb_binary__"}
ALLOWED_STATES = {"SUPPORTED", "NOT_EXPOSED"}
META_RE = re.compile(
    r'\{\s*"[^"]+"\s*,\s*"([^"]+)"\s*,\s*"[^"]+"\s*,\s*"[^"]*"\s*,\s*\d+\s*\}'
)


def module_root(name: str) -> str:
    return name.split(".", 1)[0].lower()


def check_sympy_source(path: Path, root: Path) -> list[str]:
    rel = path.relative_to(root)
    failures: list[str] = []
    try:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    except (OSError, SyntaxError) as exc:
        return [f"{rel}: cannot parse Python source: {exc}"]

    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if module_root(alias.name) in FORBIDDEN_MODULES:
                    failures.append(
                        f"{rel}:{node.lineno}: forbidden import of {alias.name!r}"
                    )
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if mod and module_root(mod) in FORBIDDEN_MODULES:
                failures.append(
                    f"{rel}:{node.lineno}: forbidden import from {mod!r}"
                )
        elif isinstance(node, ast.Name):
            if node.id.lower() in FORBIDDEN_NAMES:
                failures.append(
                    f"{rel}:{node.lineno}: forbidden NumPy/SciPy identifier "
                    f"{node.id!r}"
                )
        elif isinstance(node, ast.Attribute):
            if node.attr.lower() in FORBIDDEN_NAMES:
                failures.append(
                    f"{rel}:{node.lineno}: forbidden NumPy/SciPy attribute "
                    f"{node.attr!r}"
                )
        elif isinstance(node, ast.Call):
            func = node.func
            dynamic = (
                isinstance(func, ast.Name) and func.id == "__import__"
            ) or (
                isinstance(func, ast.Attribute) and func.attr == "import_module"
            )
            if dynamic:
                failures.append(
                    f"{rel}:{node.lineno}: dynamic import is not allowed in "
                    "adapters/sympy"
                )
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            if node.value.strip().lower() in FORBIDDEN_PROTOCOL_NAMES:
                failures.append(
                    f"{rel}:{node.lineno}: forbidden protocol marker "
                    f"{node.value!r}"
                )
            if node.value.strip().lower().startswith(("numpy", "scipy")):
                failures.append(
                    f"{rel}:{node.lineno}: forbidden NumPy/SciPy module string "
                    f"{node.value!r}"
                )
    return failures


def check_protocol(path: Path, root: Path) -> list[str]:
    rel = path.relative_to(root)
    failures: list[str] = []
    try:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    except (OSError, SyntaxError) as exc:
        return [f"{rel}: cannot parse protocol advertisement: {exc}"]
    advertised: list[str] = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Dict):
            continue
        for key, value in zip(node.keys, node.values):
            if not (isinstance(key, ast.Constant) and key.value == "capabilities"):
                continue
            if not isinstance(value, (ast.List, ast.Tuple)):
                failures.append(
                    f"{rel}:{node.lineno}: capabilities advertisement must be a "
                    "literal list"
                )
                continue
            names = []
            for item in value.elts:
                if not (isinstance(item, ast.Constant) and isinstance(item.value, str)):
                    failures.append(
                        f"{rel}:{node.lineno}: non-string capability entry"
                    )
                    continue
                names.append(item.value)
            advertised.extend(names)
            if names != ["jsonl"]:
                failures.append(
                    f"{rel}:{node.lineno}: pure SymPy adapter must advertise only "
                    f"['jsonl'], got {names!r}"
                )
    if not advertised:
        failures.append(f"{rel}: engine.info capabilities advertisement not found")
    return failures


def check_manifests(root: Path) -> tuple[list[str], int, int]:
    failures: list[str] = []
    meta_dir = root / "src" / "metadata"
    meta_files = sorted(meta_dir.glob("*.cpp")) if meta_dir.is_dir() else []
    metadata_caps: set[str] = set()
    for source in meta_files:
        metadata_caps.update(META_RE.findall(source.read_text(encoding="utf-8")))
    if not metadata_caps:
        failures.append("adapter purity check: no capability metadata found under src/metadata")

    manifest_paths = sorted((root / "adapters").glob("*/manifest.json"))
    if not manifest_paths:
        failures.append("adapter purity check: no adapters/*/manifest.json found")

    loaded: list[tuple[Path, dict, set[str]]] = []
    all_keys = set(metadata_caps)
    for path in manifest_paths:
        rel = path.relative_to(root)
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            failures.append(f"{rel}: cannot read manifest: {exc}")
            continue
        if not isinstance(data, dict) or data.get("schema_version") != "2":
            failures.append(f"{rel}: expected schema_version '2' object")
            continue
        if not isinstance(data.get("engine"), str) or not data["engine"]:
            failures.append(f"{rel}: missing engine identifier")
        rules = data.get("rules")
        if not isinstance(rules, list):
            failures.append(f"{rel}: rules must be an array")
            continue
        keys: set[str] = set()
        for index, rule in enumerate(rules):
            if not isinstance(rule, dict):
                failures.append(f"{rel}: rule #{index} must be an object")
                continue
            cap = rule.get("capability")
            state = rule.get("state")
            reason = rule.get("reason")
            if not isinstance(cap, str) or not cap:
                failures.append(f"{rel}: rule #{index} missing capability key")
                continue
            if cap in keys:
                failures.append(f"{rel}: duplicate capability key {cap!r}")
            keys.add(cap)
            if state not in ALLOWED_STATES:
                failures.append(f"{rel}: invalid state {state!r} for {cap!r}")
            if not isinstance(reason, str) or len(reason.strip()) < 12:
                failures.append(f"{rel}: missing or vague reason for {cap!r}")
            elif "TODO" in reason.upper() or "TBD" in reason.upper():
                failures.append(f"{rel}: placeholder reason for {cap!r}")
        loaded.append((path, data, keys))
        all_keys |= keys

    for path, _data, keys in loaded:
        rel = path.relative_to(root)
        missing = sorted(all_keys - keys)
        if missing:
            sample = ", ".join(missing[:6])
            suffix = " ..." if len(missing) > 6 else ""
            failures.append(
                f"{rel}: missing {len(missing)} capability key(s): {sample}{suffix}"
            )
    return failures, len(loaded), len(all_keys)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=str(ROOT), help="repository working directory")
    args = parser.parse_args()
    root = Path(args.root).resolve()
    adapter_dir = root / "adapters" / "sympy"
    failures: list[str] = []

    if not adapter_dir.is_dir():
        failures.append("adapters/sympy: directory not found")
        py_files: list[Path] = []
    else:
        py_files = sorted(adapter_dir.rglob("*.py"))
        if not py_files:
            failures.append("adapters/sympy: no Python adapter modules found")
        if not (adapter_dir / "adapter.py").is_file():
            failures.append("adapters/sympy/adapter.py: required entrypoint missing")
        if not (adapter_dir / "manifest.json").is_file():
            failures.append("adapters/sympy/manifest.json: required manifest missing")
        for path in py_files:
            failures.extend(check_sympy_source(path, root))
        adapter_entry = adapter_dir / "adapter.py"
        if adapter_entry.is_file():
            failures.extend(check_protocol(adapter_entry, root))

    manifest_failures, manifest_count, key_count = check_manifests(root)
    failures.extend(manifest_failures)

    if failures:
        for failure in failures:
            print(f"error: {failure}", file=sys.stderr)
        print(
            f"adapter purity check FAILED: {len(failures)} issue(s)",
            file=sys.stderr,
        )
        return 1
    print(
        f"adapter purity check OK: {len(py_files)} Python files under "
        f"adapters/sympy use no NumPy/SciPy or binary protocol; "
        f"{manifest_count} manifests cover {key_count} capability keys"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
