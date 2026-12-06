"""Ensure the X25-A-U2T3 audit directory is on sys.path for isolated pytest runs."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = str(Path(__file__).resolve().parent)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
