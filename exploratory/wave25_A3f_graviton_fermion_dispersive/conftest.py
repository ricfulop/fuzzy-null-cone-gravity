"""Pytest path setup for Wave 25 Lane A3f (works identically in git worktree and .git-less mirror)."""
from __future__ import annotations

import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
