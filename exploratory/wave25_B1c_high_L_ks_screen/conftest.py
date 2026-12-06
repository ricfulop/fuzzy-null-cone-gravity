"""Pytest path isolation for Wave 25 Lane B1c."""

from __future__ import annotations

import sys
from pathlib import Path

LANE_DIR = Path(__file__).resolve().parent
for p in (str(LANE_DIR), str(LANE_DIR / "lib")):
    if p not in sys.path:
        sys.path.insert(0, p)
