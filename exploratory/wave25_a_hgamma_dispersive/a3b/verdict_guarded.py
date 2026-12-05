"""A3b verdict with amendment-03 grade-scope guard; the frozen reducer a3b/verdict.py is called unchanged."""
from __future__ import annotations

import hashlib
import os

import verdict as _frozen

FROZEN_SHA256 = "d2a59f2b2bb08a2dcb33b5be43bb9c95e1430a29a53072cef977dcbf2883ad1a"
SCOPE = {"G0": {"PASS", "FAIL", "OPEN"}, "G1": {"PASS", "FAIL", "OPEN"},
         "G2": {"PASS", "FAIL", "OPEN", "KERNEL_MISMATCH"}, "G3": {"PASS", "FAIL", "OPEN", "HOLD"}}


def _check_frozen():
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "verdict.py"), "rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != FROZEN_SHA256:
            raise RuntimeError("frozen a3b/verdict.py changed")


def verdict(g0: str, g1: str, g2: str, g3: str) -> str:
    _check_frozen()
    for name, g in zip(("G0", "G1", "G2", "G3"), (g0, g1, g2, g3)):
        if g not in SCOPE[name]:
            raise ValueError(f"grade {g!r} not admissible for {name} (amendment 03)")
    return _frozen.verdict(g0, g1, g2, g3)
