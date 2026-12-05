"""Pytest path isolation for Wave 25 Lane B1c."""

from __future__ import annotations

import sys
from pathlib import Path

LANE_DIR = str(Path(__file__).resolve().parent)
if LANE_DIR not in sys.path:
    sys.path.insert(0, LANE_DIR)
