"""Pytest path configuration for Wave 42 Track W42-INV4."""

from __future__ import annotations

import sys
from pathlib import Path

TRACK_DIR = Path(__file__).resolve().parent.parent
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))
