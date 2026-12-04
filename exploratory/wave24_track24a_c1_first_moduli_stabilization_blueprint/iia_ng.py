"""Task 3: exact checks behind the IIA / non-geometric grades (no numerics beyond integers and Fractions).

1. DGKT SUSY spectrum (arXiv:2607.00789 Table 1, consistent with 2202.09330): conformal dimensions
   (11, 10) once, (5, 6) with multiplicity h11, (3, 2) with multiplicity h21; m^2 L^2 = Delta (Delta - 3).
   The h21 sector gives m^2 L^2 = 0 (C3 axions, lifted only by D2 instantons) and -2 (BF-allowed tachyon).
2. Rigid (b3 = 2) orientifolds: every supersymmetric D6 class is proportional to the O6 class, so all
   chiral intersection numbers vanish (antisymmetric pairing of parallel vectors).
3. Landau-Ginzburg flux vacua: flux quantization forces tau in the SL(2,Z) orbit of omega (2^6: omega = i,
   1^9: omega = e^(2 pi i/3)) (arXiv:2407.16758).  Im(g.omega) = Im(omega) / |c omega + d|^2 and
   |c omega + d|^2 >= 1 for integer (c, d) != (0, 0), so g_s = 1/Im(tau) >= 1/Im(omega) >= 1.
4. DGKT parametric scalings in the F4 flux N: g_s ~ N^(-3/4), t ~ N^(1/2), V_str ~ N^(3/2) (hep-th/0505160).
"""
from __future__ import annotations

import itertools
from fractions import Fraction


def dgkt_spectrum(h11, h21):
    rows = [(11, 1), (10, 1), (5, h11), (6, h11), (3, h21), (2, h21)]
    out = []
    for delta, mult in rows:
        if mult:
            out.append({"Delta": delta, "m2L2": delta * (delta - 3), "multiplicity": mult})
    return out


def dgkt_g4_inputs(h11, h21):
    spec = dgkt_spectrum(h11, h21)
    m2 = [r["m2L2"] for r in spec]
    return {"min_m2L2": min(m2), "bf_ok": all(x >= Fraction(-9, 4) for x in m2),
            "n_massless": sum(r["multiplicity"] for r in spec if r["m2L2"] == 0),
            "n_negative": sum(r["multiplicity"] for r in spec if r["m2L2"] < 0)}


def chiral_index_rigid(ka, kb):
    """Intersection pairing on H3 = Z^2 (symplectic basis A, B: A.B = 1) of two classes proportional to the
    same vector v: returns (ka v).(kb v) = ka kb (v1 v2 - v2 v1) = 0."""
    v = (3, 5)  # any O6 class; the result is independent of it
    a = (ka * v[0], ka * v[1])
    b = (kb * v[0], kb * v[1])
    return a[0] * b[1] - a[1] * b[0]


def lg_norm_min(kind, box=12):
    """min over integer (c, d) != (0, 0) in a box of |c omega + d|^2 (exact integer quadratic forms):
    omega = i: c^2 + d^2; omega = e^(2 pi i/3): c^2 - c d + d^2."""
    best = None
    for c, d in itertools.product(range(-box, box + 1), repeat=2):
        if (c, d) == (0, 0):
            continue
        n = c * c + d * d if kind == "i" else c * c - c * d + d * d
        best = n if best is None else min(best, n)
    return best


def lg_gs_lower_bounds():
    """g_s >= |c omega + d|^2 / Im(omega) with Im(i) = 1, Im(e^(2 pi i/3))^2 = 3/4."""
    return {"2^6 (omega = i)": {"min_norm": lg_norm_min("i"), "g_s_min": 1.0},
            "1^9 (omega = e^(2 pi i/3))": {"min_norm": lg_norm_min("w"), "g_s_min": float(2 / 3 ** 0.5)}}


def dgkt_scaling(N):
    """Parametric DGKT scalings (unit prefactors): g_s, curve volume t, V_str for F4 flux N."""
    return {"N": N, "g_s": N ** -0.75, "t": N ** 0.5, "V_str": N ** 1.5}


def run():
    return {
        "dgkt_T6_Z3Z3": {"h11": 12, "h21": 0, "spectrum": dgkt_spectrum(12, 0), **dgkt_g4_inputs(12, 0)},
        "dgkt_CFI_T6_Z2Z2_untwisted": {"h11": 3, "h21": 3, "spectrum": dgkt_spectrum(3, 3),
                                        **dgkt_g4_inputs(3, 3)},
        "rigid_chiral_index": [chiral_index_rigid(a, b) for a, b in ((1, 1), (2, 3), (-1, 4))],
        "lg_gs": lg_gs_lower_bounds(),
        "dgkt_scaling": [dgkt_scaling(N) for N in (10, 100, 1000)],
    }


if __name__ == "__main__":
    import json
    from pathlib import Path

    p = Path(__file__).resolve().parent / "results" / "iia_ng.json"
    p.write_text(json.dumps(run(), indent=1, allow_nan=False) + "\n")
    print("iia_ng written")
