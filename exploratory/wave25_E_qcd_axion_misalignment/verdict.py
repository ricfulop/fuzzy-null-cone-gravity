"""Conservative verdict reducer for a supplied pre-inflationary axion point."""

from __future__ import annotations

import math
from typing import Any


def _number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def classify_point(point: dict[str, Any], gate: dict[str, Any]) -> dict[str, float | str]:
    required = {
        "f_a_GeV",
        "f_I_GeV",
        "H_I_GeV",
        "D",
        "n_II",
        "uncorrelated",
        "full_dm",
        "pq_broken",
        "standard_history",
    }
    if not isinstance(point, dict) or not required.issubset(point):
        return {"verdict": "UNDETERMINED"}

    for name in ("f_a_GeV", "f_I_GeV", "H_I_GeV", "D"):
        if not _number(point[name]):
            return {"verdict": "INVALID"}
    if point["f_a_GeV"] <= 0 or point["f_I_GeV"] <= 0 or point["H_I_GeV"] < 0 or point["D"] <= 0:
        return {"verdict": "INVALID"}
    if isinstance(point["n_II"], bool) or not isinstance(point["n_II"], int):
        return {"verdict": "INVALID"}
    if not all(isinstance(point[k], bool) for k in ("uncorrelated", "full_dm", "pq_broken", "standard_history")):
        return {"verdict": "INVALID"}

    if (
        point["n_II"] != gate["fixed_inputs"]["n_II"]
        or not point["uncorrelated"]
        or not point["full_dm"]
        or not point["standard_history"]
    ):
        return {"verdict": "UNDETERMINED"}

    pq_ceiling = 2.0 * math.pi * point["f_I_GeV"]
    if not point["pq_broken"] or point["H_I_GeV"] >= pq_ceiling:
        return {"verdict": "PQ_RESTORED", "H_I_PQ_ceiling_GeV": pq_ceiling}

    fixed = gate["fixed_inputs"]
    axion_fraction = fixed["axion_fraction"]
    a_i = (axion_fraction * point["H_I_GeV"] * point["D"] / (2.0 * math.pi * point["f_I_GeV"])) ** 2
    beta = a_i / (fixed["A_s"] + a_i)
    verdict = "CONDITIONAL_SURVIVES" if beta <= fixed["beta_iso_max"] else "EXCLUDED_BY_CDI"
    return {
        "verdict": verdict,
        "A_I": a_i,
        "beta_iso": beta,
        "H_I_PQ_ceiling_GeV": pq_ceiling,
    }

