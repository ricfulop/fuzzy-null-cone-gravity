"""Hermetic pytest default for Lane B8e: bind WAVE25_SCRATCH_ROOT to vendored inputs/upstream/ unless overridden."""
from __future__ import annotations

import os
from pathlib import Path

_HERMETIC_UPSTREAM = Path(__file__).resolve().parent / "inputs" / "upstream"
if _HERMETIC_UPSTREAM.is_dir():
    os.environ.setdefault("WAVE25_SCRATCH_ROOT", str(_HERMETIC_UPSTREAM))
