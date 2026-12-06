"""Pytest path configuration for Wave 28 Track W28-A."""

from __future__ import annotations

import sys
from pathlib import Path

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))
