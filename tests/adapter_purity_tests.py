#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Contract tests for scripts/check_adapter_purity.py."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "check_adapter_purity.py"
ADAPTER_OK = (
    "def handle():\n"
    "    return {'status': 'Ok', 'capabilities': ['jsonl']}\n"
)
manifest = {
    "schema_version": "2",
    "engine": "sympy",
    "rules": [
        {
            "capability": "A1.1_linear_equations",
            "state": "SUPPORTED",
            "reason": "sympy adapter genuinely wires calc.evaluate for this capability.",
        }
    ],
}
metadata = '    {"algebra", "A1.1_linear_equations", "easy", "fixture", 0},\n'
failures = 0
checks = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global failures, checks
    checks += 1
    if not condition:
        failures += 1
        print(f"FAIL: {name}{': ' + detail if detail else ''}", file=sys.stderr)


def run(root: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--root", str(root)],
        capture_output=True,
        text=True,
        check=False,
    )


def make_fixture(tmp: Path, source: str, rules: list[dict]) -> Path:
    root = tmp / "fixture"
    meta = root / "src" / "metadata"
    adapter = root / "adapters" / "sympy"
    meta.mkdir(parents=True, exist_ok=True)
    adapter.mkdir(parents=True, exist_ok=True)
    (meta / "fixture.cpp").write_text(metadata, encoding="utf-8")
    (adapter / "adapter.py").write_text(source, encoding="utf-8")
    data = {"schema_version": "2", "engine": "sympy", "rules": rules}
    (adapter / "manifest.json").write_text(json.dumps(data), encoding="utf-8")
    return root


def main() -> int:
    real = subprocess.run(
        [sys.executable, str(SCRIPT)], cwd=ROOT, capture_output=True, text=True,
        check=False,
    )
    check("repository purity gate passes", real.returncode == 0, real.stderr)

    with tempfile.TemporaryDirectory(prefix="mb-adapter-purity-") as raw:
        tmp = Path(raw)
        valid = make_fixture(tmp, ADAPTER_OK, manifest["rules"])
        passed = run(valid)
        check("valid fixture passes", passed.returncode == 0, passed.stderr)

        bad_import = make_fixture(
            tmp, ADAPTER_OK + "import numpy\n", manifest["rules"]
        )
        rejected = run(bad_import)
        check("numpy import rejected", rejected.returncode == 1, rejected.stderr)

        bad_from = make_fixture(
            tmp, ADAPTER_OK + "from scipy import linalg\n", manifest["rules"]
        )
        rejected = run(bad_from)
        check("scipy import rejected", rejected.returncode == 1, rejected.stderr)

        bad_name = make_fixture(
            tmp, ADAPTER_OK + "value = np.zeros(2)\n", manifest["rules"]
        )
        rejected = run(bad_name)
        check("np reference rejected", rejected.returncode == 1, rejected.stderr)

        bad_protocol = make_fixture(
            tmp,
            "def handle():\n"
            "    return {'capabilities': ['jsonl', 'binary_frame_v1']}\n",
            manifest["rules"],
        )
        rejected = run(bad_protocol)
        check("binary protocol rejected", rejected.returncode == 1, rejected.stderr)

        missing = [dict(manifest["rules"][0], capability="A9.9_missing")]
        bad_manifest = make_fixture(tmp, ADAPTER_OK, missing)
        rejected = run(bad_manifest)
        check("manifest gap rejected", rejected.returncode == 1, rejected.stderr)

        invalid = [dict(manifest["rules"][0], state="NOT_IMPLEMENTED")]
        bad_state = make_fixture(tmp, ADAPTER_OK, invalid)
        rejected = run(bad_state)
        check("invalid manifest state rejected", rejected.returncode == 1,
              rejected.stderr)

    print(f"adapter purity checks: {checks - failures}/{checks} passed")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
