"""Pytest configuration for Wave 34 Track W34-A."""

from __future__ import annotations

import sys
from pathlib import Path

TRACK_DIR = Path(__file__).resolve().parent
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))
