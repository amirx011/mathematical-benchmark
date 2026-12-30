#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Backward-compatible wrapper delegating to reports/verify_reports.py."""
import os
import runpy
import sys

script = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                      "reports", "verify_reports.py")
runpy.run_path(script, run_name="__main__")
