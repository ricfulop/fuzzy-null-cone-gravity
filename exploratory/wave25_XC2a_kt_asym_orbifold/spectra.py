"""Exact Kakushadze-Tye hep-th/9701057v3 Table V (F1, F2) and Table VII (F5, F6) spectra and strict JSON helpers."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import hashlib
import json
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class MatterRow:
    name: str
    sector: str
    multiplicity: int
    hid_rep: str
    su5_rep: str
    charges: tuple[int, int, int, int]

    def su5_dim(self) -> int:
        return {"1": 1, "24": 24, "5": 5, "5bar": 5, "10": 10, "10bar": 10}[self.su5_rep]

    def su5_dynkin_2t(self) -> int:
        """Twice the SU(5) Dynkin index 2*T(R), exact integer."""
        return {"1": 0, "24": 10, "5": 1, "5bar": 1, "10": 3, "10bar": 3}[self.su5_rep]

    def su5_cubic_a(self) -> int:
        """SU(5)^3 cubic anomaly coefficient A(R) with A(5)=A(10)=+1."""
        return {"1": 0, "24": 0, "5": 1, "5bar": -1, "10": 1, "10bar": -1}[self.su5_rep]

    def su5_nality(self) -> int:
        """Z_5(SU(5)) center N-ality."""
        return {"1": 0, "24": 0, "5": 1, "5bar": -1, "10": 2, "10bar": -2}[self.su5_rep]

    def hid_dim(self) -> int:
        return {
            "1": 1,
            "3": 3,
            "3bar": 3,
            "(1,1)": 1,
            "(2,1)": 2,
            "(1,2)": 2,
            "(2,2)": 4,
        }[self.hid_rep]

    def hid_dynkin_2t(self) -> tuple[int, ...]:
        """Twice the hidden Dynkin index 2*T(R_hid) per hidden simple factor."""
        if self.hid_rep in ("1", "3", "3bar"):
            return (0,) if self.hid_rep == "1" else (1,)
        if self.hid_rep == "(1,1)":
            return (0, 0)
        if self.hid_rep == "(2,1)":
            return (1, 0)
        if self.hid_rep == "(1,2)":
            return (0, 1)
        if self.hid_rep == "(2,2)":
            return (2, 2)  # (2,2) has 2 doublets of SU(2)_a and 2 doublets of SU(2)_b
        raise ValueError(f"Unknown hid_rep {self.hid_rep!r}")

    def total_chiral_dim(self) -> int:
        return self.multiplicity * self.hid_dim() * self.su5_dim()


# Model F1: SU(3)_1 x SU(5)_3 x U(1)^4, Table V p. 25 of hep-th/9701057v3
# Radii: (1/(3*sqrt(2)), 1/(2*sqrt(3)), 1/(2*sqrt(3)), 1/(3*sqrt(10)))
F1_RADII_SQ: tuple[Fraction, ...] = (
    Fraction(1, 18),
    Fraction(1, 12),
    Fraction(1, 12),
    Fraction(1, 90),
)

# Hidden SU(3) bar assignments uniquely locked (up to overall 3 <-> 3bar conjugation)
# by SU(4) -> SU(3) x U(1)_3 branching (Q_3 == +1 mod 3 for 3, -1 mod 3 for 3bar)
# and exact gauge-invariant U*U*U, U*T2*T2, and T2*T2 superpotential couplings.
F1_SPECTRUM: tuple[MatterRow, ...] = (
    MatterRow("Adj24", "U", 1, "1", "24", (0, 0, 0, 0)),
    MatterRow("N0", "U", 2, "1", "1", (0, 0, 0, 0)),
    MatterRow("SU_6", "U", 1, "1", "1", (6, 0, 0, 0)),
    MatterRow("SU_mp", "U", 2, "1", "1", (-3, 3, 3, 0)),
    MatterRow("SU_mm", "U", 2, "1", "1", (-3, -3, -3, 0)),
    MatterRow("H3_U", "U", 2, "3", "1", (3, -3, 1, 0)),
    MatterRow("H3b_U", "U", 1, "3bar", "1", (0, 0, -4, 0)),
    MatterRow("T3_10", "T3", 6, "1", "10", (1, -1, -1, -2)),
    MatterRow("T3_5", "T3", 6, "1", "5", (1, -1, -1, 4)),
    MatterRow("ST3_a", "T3", 6, "1", "1", (-2, 1, -1, -5)),
    MatterRow("T3_5ba", "T3", 6, "1", "5bar", (-2, 1, -1, 1)),
    MatterRow("ST3_b", "T3", 3, "1", "1", (1, 0, 2, -5)),
    MatterRow("T3_5bb", "T3", 3, "1", "5bar", (1, 0, 2, 1)),
    MatterRow("ST6", "T6", 3, "1", "1", (2, 1, 1, 5)),
    MatterRow("T6_5", "T6", 3, "1", "5", (2, 1, 1, -1)),
    MatterRow("T6_10b", "T6", 3, "1", "10bar", (-1, -1, 1, 2)),
    MatterRow("T6_5b", "T6", 3, "1", "5bar", (-1, -1, 1, -4)),
    MatterRow("H3b_T2p", "T2", 1, "3bar", "1", (3, -3, -1, 0)),
    MatterRow("H3b_T2m", "T2", 1, "3bar", "1", (-3, -3, -1, 0)),
    MatterRow("H3_T2", "T2", 1, "3", "1", (-3, 3, 1, 0)),
    MatterRow("ST2_pm", "T2", 1, "1", "1", (3, 3, -3, 0)),
    MatterRow("ST2_mp", "T2", 1, "1", "1", (3, -3, 3, 0)),
)

# Model F5 = F1 + Table VII p. 27 T2 additions: 4(3,1)(0,0,-2,0) + 4(3bar,1)(0,0,+2,0)
# (SU(4) 6 = 3bar_{+2} + 3_{-2}; Q_3 == +1 mod 3 => 3 has -2, 3bar has +2).
F5_SPECTRUM: tuple[MatterRow, ...] = F1_SPECTRUM + (
    MatterRow("H3_T2_F5", "T2", 4, "3", "1", (0, 0, -2, 0)),
    MatterRow("H3b_T2_F5", "T2", 4, "3bar", "1", (0, 0, 2, 0)),
)

# Model F2: SU(2)_1 x SU(2)_1 x SU(5)_3 x U(1)^4, Table V p. 25 of hep-th/9701057v3
# Radii: (1/2, 1/(2*sqrt(3)), 1/(3*sqrt(2)), 1/(3*sqrt(10)))
F2_RADII_SQ: tuple[Fraction, ...] = (
    Fraction(1, 4),
    Fraction(1, 12),
    Fraction(1, 18),
    Fraction(1, 90),
)

F2_SPECTRUM: tuple[MatterRow, ...] = (
    MatterRow("Adj24", "U", 1, "(1,1)", "24", (0, 0, 0, 0)),
    MatterRow("N0", "U", 2, "(1,1)", "1", (0, 0, 0, 0)),
    MatterRow("S0", "U", 1, "(1,1)", "1", (0, 0, -6, 0)),
    MatterRow("Hb_Up", "U", 2, "(1,2)", "1", (1, -3, 3, 0)),
    MatterRow("Hb_Um", "U", 2, "(1,2)", "1", (-1, 3, 3, 0)),
    MatterRow("Ha_Up", "U", 1, "(2,1)", "1", (2, 0, 3, 0)),
    MatterRow("Ha_Um", "U", 1, "(2,1)", "1", (-2, 0, 3, 0)),
    MatterRow("T3_10", "T3", 3, "(1,1)", "10", (0, 0, 2, -2)),
    MatterRow("T3_5", "T3", 3, "(1,1)", "5", (0, 0, 2, 4)),
    MatterRow("ST3_p", "T3", 6, "(1,1)", "1", (1, -1, -1, -5)),
    MatterRow("ST3_m", "T3", 6, "(1,1)", "1", (-1, 1, -1, -5)),
    MatterRow("T3_5bp", "T3", 6, "(1,1)", "5bar", (1, -1, -1, 1)),
    MatterRow("T3_5bm", "T3", 6, "(1,1)", "5bar", (-1, 1, -1, 1)),
    MatterRow("ST6_p", "T6", 3, "(1,1)", "1", (1, 1, 1, 5)),
    MatterRow("ST6_m", "T6", 3, "(1,1)", "1", (-1, -1, 1, 5)),
    MatterRow("T6_5p", "T6", 3, "(1,1)", "5", (1, 1, 1, -1)),
    MatterRow("T6_5m", "T6", 3, "(1,1)", "5", (-1, -1, 1, -1)),
    MatterRow("Hab_T2p", "T2", 1, "(2,2)", "1", (1, -3, 0, 0)),
    MatterRow("Hab_T2m", "T2", 1, "(2,2)", "1", (-1, 3, 0, 0)),
    MatterRow("Hb_T2p", "T2", 1, "(1,2)", "1", (1, 3, -3, 0)),
    MatterRow("Hb_T2m", "T2", 1, "(1,2)", "1", (-1, -3, -3, 0)),
)

# Model F6 = F2 + Table VII p. 27 T2 additions: 4(2,1,1)(0,0,+-3,0) + 4(1,1,1)(+-2,0,0,0)
F6_SPECTRUM: tuple[MatterRow, ...] = F2_SPECTRUM + (
    MatterRow("Ha_T2p", "T2", 4, "(2,1)", "1", (0, 0, 3, 0)),
    MatterRow("Ha_T2m", "T2", 4, "(2,1)", "1", (0, 0, -3, 0)),
    MatterRow("SF6_p", "T2", 4, "(1,1)", "1", (2, 0, 0, 0)),
    MatterRow("SF6_m", "T2", 4, "(1,1)", "1", (-2, 0, 0, 0)),
)

# Orthogonal U(1)^4 bases under canonical metric <u, v> = sum_a (u_a * v_a / r_a^2)
# First vector is the exact anomalous U(1)_A generator; next 3 are orthogonal anomaly-free U(1)s.
F1_U1_BASIS: dict[str, tuple[int, int, int, int]] = {
    "Q_A": (2, -9, -3, 0),
    "Q_free_1": (0, 1, -3, 0),
    "Q_free_2": (10, 3, 1, 0),
    "Q_free_3": (0, 0, 0, 1),
}

F2_U1_BASIS: dict[str, tuple[int, int, int, int]] = {
    "Q_A": (0, 0, 1, 0),
    "Q_free_1": (1, 0, 0, 0),
    "Q_free_2": (0, 1, 0, 0),
    "Q_free_3": (0, 0, 0, 1),
}


def _unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"Duplicate JSON key: {key!r}")
        out[key] = value
    return out


def load_strict_json(path: Path) -> dict[str, Any]:
    obj = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_unique_object)
    if not isinstance(obj, dict):
        raise ValueError(f"{path} must decode to a JSON object")
    return obj


def write_strict_json(path: Path, payload: dict[str, Any]) -> str:
    """Write deterministic RFC-8259 strict JSON (allow_nan=False) and return SHA-256."""
    text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=True) + "\n"
    data = text.encode("utf-8")
    path.write_bytes(data)
    return hashlib.sha256(data).hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def frac_str(val: Fraction) -> str:
    return f"{val.numerator}" if val.denominator == 1 else f"{val.numerator}/{val.denominator}"
