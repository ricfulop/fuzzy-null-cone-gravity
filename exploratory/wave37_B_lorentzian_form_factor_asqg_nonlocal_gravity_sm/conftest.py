"""Pytest configuration for Wave 37 Track W37-B."""

from __future__ import annotations

import pathlib
import sys

TRACK_DIR = pathlib.Path(__file__).resolve().parent
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))
