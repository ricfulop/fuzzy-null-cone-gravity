"""Independent floating-point samples of every repaired block (adapted from the X26-1 audit).

Adapted from exploratory/wave26_audit_x26_1_coupled_multichannel_eft_sdp/sample_blocks.py (SHA-256
pinned in design_gate.json): same kernels, same Gauss-Legendre quadrature with a doubled-order error
check, same zones and seams.  What changed and why:

  * the h-gamma diagonals use the A3b residue a(p) = (3/4)(1 - p^2):
        d1 = int phi_univ P^(0,2)_{J-1}(1-2y) (1 + 3x/4 - 3y/4),  d3 = int phi_univ P^(0,6)_{J-3}(1-2y) (1 - 3x/4 - y/4);
  * every witness is sampled with its resolved weights (this lane's engine), not the refuted weights;
  * odd spins are sampled (h-gamma block, h-psi sector, odd-spin gamma-gamma scalar), and the
    seams B = 165 and the angular images of B = 20, 130, 165 are added;
  * positivity is read from LDL^T pivots for all 32 off-diagonal sign patterns;
  * a few points are cross-checked against the exact evaluator of m2_seams.py.
Floating-point samples are evidence, not a certificate; the certificate is the Arb engine.

    python sample_blocks.py        write results/sample_blocks.json
"""
from __future__ import annotations

import os
import sys
import time
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import asin, comb, prod, sin, sqrt
from pathlib import Path
from typing import Any

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402
from scipy.special import eval_jacobi, roots_legendre  # noqa: E402

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V  # noqa: E402
import w2r_core as C  # noqa: E402  (functional coefficients only)

RESULTS = LANE / "results"
QUAD_REL_TOL = 1e-8


@lru_cache(maxsize=None)
def nodes(order: int) -> tuple[np.ndarray, np.ndarray]:
    t, w = roots_legendre(order)
    return (t + 1) / 2, w / 2


def gg_coefficients(spec_name: str) -> dict[str, list[float]]:
    spec = C.GG_COUPLED_SPECS[spec_name]
    return {k: [0.0] * start + [float(Q(v)) for v in spec[k]] for k, start in (("cg", 1), ("cf", 1), ("ch", 2), ("c0", 1), ("cb", 3))}


def kernels(j: int, x: float, order: int, coef: dict[str, list[float]]) -> dict[str, float]:
    p, w = nodes(order)
    y = x * p * p
    q = 1 - y
    u = 1 + y
    ell = j * (j + 1)
    z = 1 - 2 * y

    def pj(n: int, a: int, b: int) -> np.ndarray:
        return eval_jacobi(n, a, b, z) if n >= 0 else np.zeros_like(z)

    def sm(v: np.ndarray) -> float:
        return float(np.sum(w * v))

    phi = {k: (1 - p) ** 3 * np.polynomial.polynomial.polyval(p, v) for k, v in coef.items()}
    g, f, h, null, beta = (phi[k] for k in ("cg", "cf", "ch", "c0", "cb"))
    uv = (1 - p) ** 6 * p * (23 + p * (30 + 395 * p))
    psi5 = 5544 * p ** 5 * (1 - p) ** 6
    psi4 = 2310 * p ** 4 * (1 - p) ** 6
    out: dict[str, float] = {}
    if j >= 1:
        out["d1"] = sm(uv * pj(j - 1, 0, 2) * (1 + 0.75 * x - 0.75 * y))
        out["u24_hg"] = sm(psi5 * x * pj(j - 1, 0, 2) / q)
        out["I2"] = sm(uv * pj(j - 1, 0, 2))
    if j >= 3:
        out["d3"] = sm(uv * pj(j - 3, 0, 6) * (1 - 0.75 * x - 0.25 * y))
        out["u13_hg"] = sm(psi5 * pj(j - 3, 0, 6))
        out["H12_flip"] = sqrt((j + 2) * (j + 3) / ((j - 2) * (j - 1))) * sm(psi5 * y * (2 - y) * pj(j - 3, 2, 4)) / 2
    out["P3"] = sm(uv * pj(j, 0, 3))
    out["u45_hpsi"] = sm(psi4 * y * y * pj(j, 3, 0) / q)
    out["H0"] = sm(uv * pj(j, 0, 0))
    if j >= 4:
        out["H4"] = sm(uv * q * pj(j - 4, 0, 8))
    if j >= 2:
        f0 = pj(j, 0, 0)
        f04 = pj(j - 2, 0, 4)
        f22 = pj(j - 2, 2, 2) / comb(j, 2)
        f40 = pj(j - 2, 4, 0) / comb(j + 2, 4)
        g1 = (f0 - y) / q
        g2 = f04 + y / u
        i01 = (ell * y * y * q - y * (1 - f0)) / q ** 2
        i02 = y * (1 + (7 - ell) * y) / u - y * f04
        i_f = (ell * y ** 3 * q + u * ((2 - y) * f0 - y * y * (4 - 3 * y)) / 2) / (u * q * q)
        i_h = sqrt((j - 1) * j * (j + 1) * (j + 2)) * y * ((2 - y) * u * f22 - 2 * y * y) / (8 * q * u)
        i_b1 = ell * y * y / (4 * u)
        i_b2 = y * y * (8 - 7 * y - ell * q) / (4 * q * q)
        i_b3 = prod((j - 1, j, j + 1, j + 2)) * y * y * (2 - y) * f40 / (96 * q * q)
        out["m11"] = sm(g * g1 + f * i_f + null * i01 + beta * i_b1)
        out["V_minus"] = sm(g * g1 - f * i_f + null * i01 + beta * i_b1)
        out["m22"] = sm(g * g2 + null * i02 + beta * (i_b2 - i_b3))
        out["odd_scalar"] = sm(g * g2 + null * i02 + beta * (i_b2 + i_b3))
        out["m12"] = sm(h * i_h)
    out["M13_s"] = sm(psi5 * pj(j, 0, 0)) / 2
    if j >= 4:
        out["M24_s"] = sqrt((j + 3) * (j + 4) / ((j - 3) * (j - 2))) * sm(psi5 * x * y * q * pj(j - 4, 2, 6)) / 2
        out["M34_s"] = sqrt(prod(j + k for k in (1, 2, 3, 4)) / prod(j - k for k in (0, 1, 2, 3))) \
            * sm(psi5 * (2 - y) * y * y * pj(j - 4, 4, 4)) / 4
        out["M45_s"] = sqrt(prod(j + k for k in (2, 3, 4)) / prod(j - k for k in (1, 2, 3))) * sm(psi4 * y * y * pj(j - 4, 3, 5)) / 2
    return out


def ldl(M: np.ndarray) -> list[float]:
    A = M.astype(float).copy()
    n = len(A)
    piv = []
    for k in range(n):
        d = A[k, k]
        piv.append(float(d))
        if d <= 0:
            return piv
        A[k + 1:, k + 1:] -= np.outer(A[k + 1:, k], A[k, k + 1:]) / d
    return piv


def margins(j: int, x: float, e: dict[str, float], wt: dict[str, float], dim: int) -> dict[str, float]:
    g = lambda k: wt.get(k, 0.0)  # noqa: E731
    out: dict[str, float] = {}
    if j >= 1:
        h11 = g("w_hg") * e["d1"] - g("d_24") * abs(e["u24_hg"])
        if j >= 3:
            h22 = g("w_hg") * e["d3"] - g("d_13") * abs(e["u13_hg"])
            h12 = g("d_flip") * abs(e["H12_flip"])
            out["hgamma_min_pivot"] = min(ldl(np.array([[h11, h12], [h12, h22]])))
        else:
            out["hgamma_min_pivot"] = h11
    if dim == 5:
        out["hpsi"] = g("w_hpsi") * e["P3"] - g("d_45") * abs(e["u45_hpsi"])
    if j >= 2:
        if j % 2 == 0:
            out["V_minus"] = e["V_minus"]
            ents = [e["m11"], e["m22"]]
            links = {(0, 1): e["m12"]}
            if dim >= 4:
                ents += [g("w_hh") * e["H0"], g("w_hh") * e["H4"]]
                links.update({(0, 2): g("d_13") * e["M13_s"], (1, 3): g("d_24") * e["M24_s"], (2, 3): g("d_34") * e["M34_s"]})
            if dim == 5:
                ents.append(g("w_psipsi") * e["I2"])
                links[(3, 4)] = g("d_45") * e["M45_s"]
            worst = float("inf")
            for signs in product((1, -1), repeat=len(links)):
                M = np.diag(ents)
                for s, ((a, b), v) in zip(signs, links.items()):
                    M[a, b] = M[b, a] = s * v
                worst = min(worst, min(ldl(M)))
            out["plus_min_pivot_all_signs"] = worst
        else:
            out["odd_scalar"] = e["odd_scalar"]
    return out


def points() -> list[tuple[str, int, float]]:
    grid = [2 ** -22, 0.001, 0.01, 0.0999998, 0.1, 0.1000002, 0.25, 0.5, 0.9, 0.9999998]
    pts: list[tuple[str, int, float]] = []
    for j in (4, 5, 6, 7, 10, 24, 50, 51, 100, 198, 199, 200):
        pts += [("R_low", j, x) for x in grid]
    for j in (201, 202, 203, 210, 400, 401, 1023, 1024):
        n = 2 * j + 1
        b2 = n * n
        for b in (0.1, 1, 5, 10, 19.99, 19.99999, 20):
            pts.append(("T3-compact", j, b * b / b2))
        for b in (20, 20.00001, 30, 55, 74.99999, 75, 99.99999, 100, 110, 129.99999, 130, 130.00001, 150, 164.99999, 165, 165.00001,
                  200, 209.99999, 210, 250, 350, 640):
            if b * b / b2 <= 0.1:
                pts.append(("T3-mid" if b <= 165 else "T3-tail", j, b * b / b2))
        pts.append(("T3-edge", j, 0.1 - 2e-7))
        pts += [("T2", j, x) for x in grid if x >= 0.1]
        for seam in (20, 130, 165):
            for x in ((sin(seam / n) ** 2 + (seam / n) ** 2) / 2, sin(seam / n) ** 2):    # angular-image seams
                if x < 0.1:
                    pts.append(("T3-angular-seam", j, x))
    return pts


def cross_check_exact(engine_weights: dict[str, Any]) -> dict[str, Any]:
    """Compare a few sampled entries with the exact evaluator (m2_seams.point_values)."""
    import m2_seams as M2  # noqa: PLC0415
    rows = []
    worst = 0.0
    for J, x in ((200, Q(1, 100)), (202, Q(400, 405 * 405)), (401, Q(1, 10))):
        vals = M2.point_values(J, x, ("coupled_pure_g2", "coupled_rn_wgc"))
        order = max(256, 2 * J + 40)
        for spec in ("coupled_pure_g2", "coupled_rn_wgc"):
            e = kernels(J, float(x), order, gg_coefficients(spec))
            pairs = [(e[k], float(vals["univ"][k].mid())) for k in ("I2", "H0", "P3")]
            pairs += [(e[k], float(vals["off"][k].mid())) for k in ("u24_hg", "u13_hg", "H12_flip", "u45_hpsi", "M13_s")]
            if J % 2 == 0:
                pairs += [(e[k], float(vals["gg"][spec][k].mid())) for k in ("m11", "m22", "m12", "V_minus")]
            else:
                pairs.append((e["odd_scalar"], float(vals["gg"][spec]["odd_scalar"].mid())))
            scale = max(abs(b) for _, b in pairs)
            err = max(abs(a - b) for a, b in pairs) / scale
            worst = max(worst, err)
            rows.append({"J": J, "x": f"{x.numerator}/{x.denominator}", "spec": spec, "max_rel_diff_over_largest_entry": err})
    return {"rows": rows, "worst": worst, "ok": worst < 1e-9}


def main() -> int:
    t0 = time.time()
    cells = V.load_strict_json(RESULTS / "w2r_cells.json")["witnesses"]
    pts = points()
    out: dict[str, Any] = {}
    max_quad = 0.0
    for wid, wd in cells.items():
        wt = {k: float(Q(v)) for k, v in wd["weights"].items()}
        coef = gg_coefficients(wd["gg_spec"])
        zones: dict[str, Any] = {}
        bad = []
        for zone, j, x in pts:
            order = max(256, 2 * j + 40)
            e1 = kernels(j, x, order, coef)
            e2 = kernels(j, x, 2 * order, coef)
            scale = max(max(abs(v) for v in e2.values()), 1e-300)
            qerr = max(abs(e1[k] - e2[k]) for k in e2) / scale
            max_quad = max(max_quad, qerr)
            mg = margins(j, x, e2, wt, int(wd["dim"]))
            row = zones.setdefault(zone, {"points": 0, "min": {}})
            row["points"] += 1
            for k, v in mg.items():
                if v < row["min"].get(k, {"value": float("inf")})["value"]:
                    row["min"][k] = {"value": v, "J": j, "x": x}
            if any(v <= 0 for v in mg.values()) or qerr > QUAD_REL_TOL:
                bad.append({"zone": zone, "J": j, "x": x, "margins": mg, "quad_rel_err": qerr})
        out[wid] = {"zones": zones, "nonpositive_or_inaccurate_samples": bad[:20], "n_bad": len(bad),
                    "independent_samples_positive": not bad}
    xc = cross_check_exact({})
    seams = []
    for j, seam in ((202, 20), (400, 130), (1024, 165)):
        x = (sin(seam / (2 * j + 1)) ** 2 + (seam / (2 * j + 1)) ** 2) / 2
        seams.append({"nominal_seam": seam, "J": j, "x": x, "B": (2 * j + 1) * sqrt(x), "b_angular": (2 * j + 1) * asin(sqrt(x))})
    ok = all(v["independent_samples_positive"] for v in out.values()) and xc["ok"] and max_quad <= QUAD_REL_TOL
    doc = {"adapted_from": "exploratory/wave26_audit_x26_1_coupled_multichannel_eft_sdp/sample_blocks.py",
           "points_per_witness": len(pts), "witnesses": out, "max_quadrature_rel_error": max_quad,
           "exact_cross_check": xc, "seam_coordinate_examples": seams,
           "checks": {"REG.sample_blocks_adapted": ok,
                      **{f"{wid}.independent_samples_positive": v["independent_samples_positive"] for wid, v in out.items()}},
           "runtime_seconds": round(time.time() - t0, 1)}
    (RESULTS / "sample_blocks.json").write_text(V.dump_strict_json(doc), encoding="utf-8")
    for k, v in doc["checks"].items():
        print(f"{k}: {v}")
    print(f"points/witness {len(pts)}; max quadrature rel err {max_quad:.2e}; exact cross-check worst {xc['worst']:.2e}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
