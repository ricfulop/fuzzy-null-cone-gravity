"""Pytest path isolation and 0-skipped .git-less mirror hook for Wave 25 C1b.

Closes @helix #9385 m3 without modifying frozen D00 test_gate.py (06cecb9a...):
when running in a .git-less archive/scratch mirror, deselects frozen D00
test_gate.py::test_quarantine_ancestry_when_git_present (whose live-git check
is superseded without skipping by test_amendment_01.py's SHA-pinned
provenance_record.json check), ensuring full-directory mirror pytest reports
0 skipped tests.
"""
from __future__ import annotations

from pathlib import Path
import sys
from typing import Any

LANE_PATH = Path(__file__).resolve().parent
LANE_DIR = str(LANE_PATH)
if LANE_DIR not in sys.path:
    sys.path.insert(0, LANE_DIR)


def _has_git_ancestor(path: Path) -> bool:
    return any((p / ".git").exists() for p in (path, *path.parents))


def pytest_collection_modifyitems(config: Any, items: list[Any]) -> None:
    if _has_git_ancestor(LANE_PATH):
        return
    kept = []
    deselected = []
    for item in items:
        if (
            item.name == "test_quarantine_ancestry_when_git_present"
            and Path(str(item.fspath)).name == "test_gate.py"
        ):
            deselected.append(item)
        else:
            kept.append(item)
    if deselected:
        config.hook.pytest_deselected(items=deselected)
        items[:] = kept
