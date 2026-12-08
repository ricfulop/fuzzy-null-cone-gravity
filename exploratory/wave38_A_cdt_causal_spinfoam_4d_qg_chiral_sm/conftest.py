"""Pytest configuration for Wave 38 Track W38-A."""

from __future__ import annotations

import pathlib
import sys

TRACK_DIR = pathlib.Path(__file__).resolve().parent
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))
