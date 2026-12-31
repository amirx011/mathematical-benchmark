#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check or synchronize engine capability manifests.

Every capability key discovered from suite metadata (and from any existing
manifest rule, including '#' subcase keys) must appear in every
adapters/*/manifest.json file. New keys are initialized as NOT_EXPOSED with a
concrete reason by --update; --check verifies the invariant and rejects
NOT_IMPLEMENTED entries, duplicate keys, invalid states, and empty reasons.

Usage:
  python3 scripts/sync_manifests.py --check
  python3 scripts/sync_manifests.py --update
"""
import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
META_RE = re.compile(
    r'\{\s*"[^"]+"\s*,\s*"([^"]+)"\s*,\s*"[^"]+"\s*,\s*"[^"]*"\s*,\s*\d+\s*\}'
)
ALLOWED_STATES = {"SUPPORTED", "NOT_EXPOSED"}


def metadata_capabilities(path: Path) -> set[str]:
    if path.is_dir():
        files = sorted(path.glob("*.cpp"))
        if not files:
            raise SystemExit(f"no metadata source files found in {path}")
    else:
        files = [path]
    caps: set[str] = set()
    for source in files:
        text = source.read_text(encoding="utf-8")
        caps.update(META_RE.findall(text))
    return caps


def manifest_paths() -> list[Path]:
    paths = sorted((ROOT / "adapters").glob("*/manifest.json"))
    if not paths:
        raise SystemExit("no adapter manifests found under adapters/*/manifest.json")
    return paths


def load_manifest(path: Path) -> dict:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise SystemExit(f"cannot read {path.relative_to(ROOT)}: {exc}") from exc
    if not isinstance(data, dict):
        raise SystemExit(f"{path.relative_to(ROOT)}: manifest root must be an object")
    if data.get("schema_version") != "2":
        raise SystemExit(
            f"{path.relative_to(ROOT)}: expected schema_version '2', "
            f"got {data.get('schema_version')!r}"
        )
    if not isinstance(data.get("engine"), str) or not data["engine"]:
        raise SystemExit(f"{path.relative_to(ROOT)}: missing engine identifier")
    if not isinstance(data.get("rules"), list):
        raise SystemExit(f"{path.relative_to(ROOT)}: rules must be an array")
    return data


def validate_rules(path: Path, data: dict) -> set[str]:
    where = path.relative_to(ROOT)
    keys: set[str] = set()
    for index, rule in enumerate(data["rules"]):
        if not isinstance(rule, dict):
            raise SystemExit(f"{where}: rule #{index} must be an object")
        cap = rule.get("capability")
        state = rule.get("state")
        reason = rule.get("reason")
        if not isinstance(cap, str) or not cap:
            raise SystemExit(f"{where}: rule #{index} missing capability key")
        if cap in keys:
            raise SystemExit(f"{where}: duplicate capability key {cap!r}")
        keys.add(cap)
        if state == "NOT_IMPLEMENTED" or (
            isinstance(state, str) and state.startswith("NOT_IMPLEMENTED")
        ):
            raise SystemExit(f"{where}: forbidden NOT_IMPLEMENTED state for {cap!r}")
        if state not in ALLOWED_STATES:
            raise SystemExit(f"{where}: invalid state {state!r} for {cap!r}")
        if not isinstance(reason, str) or not reason.strip():
            raise SystemExit(f"{where}: empty reason for {cap!r}")
        if len(reason.strip()) < 12:
            raise SystemExit(f"{where}: vague reason for {cap!r}: {reason!r}")
        if "TODO" in reason.upper() or "TBD" in reason.upper():
            raise SystemExit(f"{where}: placeholder reason for {cap!r}: {reason!r}")
    return keys


def default_reason(engine: str, capability: str) -> str:
    return (
        f"{engine} adapter does not expose the {capability} capability yet; "
        "the suite contract exists but no adapter translation or evaluator is wired."
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="verify manifests (default)")
    mode.add_argument("--update", action="store_true", help="insert missing keys as NOT_EXPOSED")
    parser.add_argument(
        "--metadata",
        default="src/metadata",
        help="path relative to repository root with generated suite metadata",
    )
    args = parser.parse_args()
    if not args.check and not args.update:
        args.check = True

    meta_path = (ROOT / args.metadata).resolve()
    if not meta_path.is_file() and not meta_path.is_dir():
        raise SystemExit(f"metadata path not found: {args.metadata}")
    required = metadata_capabilities(meta_path)
    if not required:
        raise SystemExit(f"no capability categories found in {args.metadata}")

    paths = manifest_paths()
    manifests = {path: load_manifest(path) for path in paths}
    key_sets = {path: validate_rules(path, data) for path, data in manifests.items()}
    required |= set().union(*key_sets.values())

    if args.update:
        changed = 0
        for path, data in manifests.items():
            keys = key_sets[path]
            engine = data["engine"]
            missing = sorted(required - keys)
            for cap in missing:
                data["rules"].append(
                    {
                        "capability": cap,
                        "state": "NOT_EXPOSED",
                        "reason": default_reason(engine, cap),
                    }
                )
            if missing:
                try:
                    path.write_text(
                        json.dumps(data, indent=2, ensure_ascii=False) + "\n",
                        encoding="utf-8",
                    )
                except OSError as exc:
                    raise SystemExit(f"cannot write {path.relative_to(ROOT)}: {exc}") from exc
                print(
                    f"updated {path.relative_to(ROOT)}: added {len(missing)} "
                    f"NOT_EXPOSED rule(s)"
                )
                changed += len(missing)
        if not changed:
            print("manifests already synchronized")
        # Re-load and verify after writing.
        manifests = {path: load_manifest(path) for path in paths}
        key_sets = {path: validate_rules(path, data) for path, data in manifests.items()}

    failures: list[str] = []
    for path, data in manifests.items():
        where = path.relative_to(ROOT)
        missing = sorted(required - key_sets[path])
        if missing:
            sample = ", ".join(missing[:8])
            suffix = " ..." if len(missing) > 8 else ""
            failures.append(f"{where}: missing {len(missing)} capability key(s): {sample}{suffix}")
        states: dict[str, int] = {}
        for rule in data["rules"]:
            states[rule["state"]] = states.get(rule["state"], 0) + 1
        summary = ", ".join(f"{state}={count}" for state, count in sorted(states.items()))
        print(f"{where}: {len(key_sets[path])} rules ({summary})")

    if failures:
        for failure in failures:
            print(f"error: {failure}", file=sys.stderr)
        print("run scripts/sync_manifests.py --update to add missing keys", file=sys.stderr)
        return 1

    print(
        f"manifest sync check OK: {len(paths)} manifests cover "
        f"{len(required)} capability keys with zero NOT_IMPLEMENTED entries"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
