#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Minimal engine-neutral JSONL stand-in used by exit-code tests.

Every request is answered with status NotSupported.  Paired with a manifest
whose selected capability is NOT_EXPOSED, that is an acceptable outcome and
lets the exit-code tests verify the CLI contract without any optional engine.
"""
import json
import sys


def main() -> int:
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            request = json.loads(line)
        except Exception:
            request = {}
        response = {
            "status": "NotSupported",
            "engine_version": "mock-1.0",
            "diagnostic": "mock engine does not implement requests",
            "backend": "mock",
            "route": request.get("operation", "unknown"),
            "normalized_answer": {},
        }
        sys.stdout.write(json.dumps(response) + "\n")
        sys.stdout.flush()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
