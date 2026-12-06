"""Pytest configuration for Lane B8c."""
from __future__ import annotations

import sys
from pathlib import Path

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))
