"""Pytest path isolation for Wave 25 C1b."""
from __future__ import annotations

from pathlib import Path
import sys

LANE_DIR = str(Path(__file__).resolve().parent)
if LANE_DIR not in sys.path:
    sys.path.insert(0, LANE_DIR)
