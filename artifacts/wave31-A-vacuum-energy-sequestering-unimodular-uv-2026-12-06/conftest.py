"""Pytest path configuration for Wave 31 Track W31-A."""

from __future__ import annotations

import sys
from pathlib import Path

TRACK_DIR = str(Path(__file__).resolve().parent)
if TRACK_DIR not in sys.path:
    sys.path.insert(0, TRACK_DIR)
