"""Ensure local track imports resolve cleanly in both git worktree and standalone mirror."""

from __future__ import annotations

from pathlib import Path
import sys

HERE = str(Path(__file__).resolve().parent)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
