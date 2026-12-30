#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Deterministic chaos engine used to test crash/timeout/OOM isolation.

Usage:
  python3 tests/fixtures/chaos_engine.py [--crash ID] [--timeout ID] [--oom ID]

For every request the fixture emits a JSONL response. The handshake returns a
NotSupported response carrying engine_version so the adapter can complete its
version discovery. The first request matching a configured trigger crashes,
hangs, or exits via SIGKILL (classified as OOM when --mem-limit-mb is set);
all other requests answer NotSupported.
"""
import argparse
import json
import os
import signal
import sys
import time


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--crash", default="")
    ap.add_argument("--timeout", default="")
    ap.add_argument("--oom", default="")
    ap.add_argument("--delay-ms", type=float, default=0.0)
    args = ap.parse_args()
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            req = json.loads(line)
        except Exception:
            req = {}
        test_id = str(req.get("test_id", ""))
        if args.delay_ms > 0 and req.get("operation") != "engine.info":
            time.sleep(args.delay_ms / 1000.0)
        if req.get("operation") == "engine.info":
            resp = {
                "status": "NotSupported",
                "engine_version": "chaos-1.0",
                "bridge_version": "chaos-bridge-1.0",
                "diagnostic": "chaos fixture handshake",
            }
            sys.stdout.write(json.dumps(resp) + "\n")
            sys.stdout.flush()
            continue
        if args.crash and test_id == args.crash:
            os.kill(os.getpid(), signal.SIGSEGV)
            time.sleep(1)
        if args.oom and test_id == args.oom:
            os.kill(os.getpid(), signal.SIGKILL)
            time.sleep(1)
        if args.timeout and test_id == args.timeout:
            time.sleep(3600)
            continue
        resp = {
            "status": "NotSupported",
            "engine_version": "chaos-1.0",
            "bridge_version": "chaos-bridge-1.0",
            "diagnostic": "chaos fixture does not implement requests",
            "backend": "chaos",
            "route": req.get("operation", "unknown"),
            "normalized_answer": {},
        }
        sys.stdout.write(json.dumps(resp) + "\n")
        sys.stdout.flush()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
