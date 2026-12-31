#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Pure SymPy adapter protocol and manifest state helpers.

The adapter speaks JSONL only. No third-party numerical stack is imported here
or in any other module inside ``adapters/sympy``.
"""
from __future__ import annotations

import json
import math
import os
import re
import sys
import traceback
from functools import lru_cache
from pathlib import Path

import sympy as sp
from sympy.parsing.sympy_parser import (
    parse_expr,
    standard_transformations,
    implicit_multiplication_application,
    convert_xor,
)

TRY_BLOCK_ERROR = (Exception,)

ENGINE_VERSION = f"sympy-{sp.__version__}"
HERE = Path(__file__).resolve().parent
MANIFEST_PATH = HERE / "manifest.json"


def load_manifest():
    try:
        data = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
        states = {}
        for rule in data.get("rules", []):
            cap = rule.get("capability")
            if isinstance(cap, str):
                states[cap] = rule.get("state", "")
        return states
    except Exception:
        return {}


MANIFEST_STATES = load_manifest()


def _json_default(obj):
    return str(obj)


class NotSupported(Exception):
    pass


class BadRequest(Exception):
    pass
