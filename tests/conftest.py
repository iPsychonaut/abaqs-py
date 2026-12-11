"""Shared test set-up.

Puts the repository and ``tests/parity`` on the import path, and skips on a
system without POSIX tools the tests that start them: the two stand-in
tools under ``tests/fixtures/tools`` are bash scripts, and some error
cases run ``true`` and ``false``. Such a test carries the marker
``posix_tools``, or takes as a parameter the name of a case in
``tests/fixtures/cases.json`` whose arguments name ``{tools}``.
"""
import json
import os
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
for extra in (ROOT, ROOT / "tests" / "parity"):
    if str(extra) not in sys.path:
        sys.path.insert(0, str(extra))

HAVE_POSIX_TOOLS = os.sep == "/" and all(shutil.which(tool) for tool in ("bash", "true", "false"))
_CASES = json.loads((ROOT / "tests" / "fixtures" / "cases.json").read_text())["cases"]
TOOL_CASES = frozenset(name for name, args in _CASES.items() if any("{tools}" in arg for arg in args))


def needs_posix_tools(item) -> bool:
    if item.get_closest_marker("posix_tools") is not None:
        return True
    params = getattr(getattr(item, "callspec", None), "params", {})
    return any(isinstance(value, str) and value in TOOL_CASES for value in params.values())


def pytest_configure(config):
    config.addinivalue_line("markers", "posix_tools: the test starts bash, true or false")


def pytest_collection_modifyitems(config, items):
    if HAVE_POSIX_TOOLS:
        return
    skip = pytest.mark.skip(reason="needs the POSIX tools bash, true and false")
    for item in items:
        if needs_posix_tools(item):
            item.add_marker(skip)
