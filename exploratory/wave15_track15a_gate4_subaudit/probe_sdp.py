"""Probe 2: is the heterotic tree point inside main's Attack 1 cone?  (own code)

Reads the systems cached by sdp_build_cache.py (main's builder, nothing from the audited
Gate 4 folder) and, for each grid and right-hand side, computes
  * phase-1 distance  min ||E x - b||_2 over the cone (Clarabel),
  * uniform margin    max tau with rho >= tau, blocks >= tau I,
  * strict Farkas LP  min b_hat.y with M_sc y >= eta, block duals >= eta I, |y|_inf <= 1,
    verified exactly in Fractions when b.y < 0, plus an eta -> 0 scan for the heterotic points,
  * exact closed-cone primal: rational correction of the phase-1 point, verified in Fractions.

Right-hand sides: Gate 4's vector (pole + g0 v_g0, no dilaton), the same point with main's
massless-dilaton vector v_dil from build_heterotic_uv_mp, the type II tree point, main's
heavy-state sum, and g0 = 50 as a positive control for an exact outside certificate.

Usage: python3 probe_sdp.py --cache DIR [--out sdp_results.json]
"""
import argparse
import json
import time
from pathlib import Path

import mpmath as mp
import numpy as np

import sdp_core as sc
import sdp_exact as se

HERE = Path(__file__).resolve().parent
GRIDS = ["R6_gate4grid", "R8_gate4fine", "R8_default"]
# Gate 4 results.json numbers (read with git show, not imported)
GATE4_CLAIMS = {"R6": {"status": "Solved", "equality_residual": 5.96e-7},
                "R8_two_grids": {"status": "AlmostSolved", "equality_residuals": [5.16e-5, 3.82e-6],
                                 "fine_grid_min_scalar_weight": -1.45e-6, "fine_grid_min_psd_eig": -6.35e-7},
                "gate4_own_hedge": "numerical near-feasibility, not exact primal witnesses or a continuum certificate"}


def variants(s):
    g0h = float(2 * mp.zeta(3) + 1)   # heterotic tree g0 (main's build_heterotic_uv_mp)
    g0t = float(2 * mp.zeta(3))       # type II tree
    return {
        "het_gate4": s["v_pole_s"] + g0h * s["v_g0_s"],
        "het_with_dilaton": s["v_pole_s"] + g0h * s["v_g0_s"] + s["v_dil_s"],
        "typeII": s["v_pole_s"] + g0t * s["v_g0_s"],
        "het_heavy_sum": s["v_sum_s"],
        "g0_50": s["v_pole_s"] + 50.0 * s["v_g0_s"],
    }


def run_grid(tag, cache):
    s = sc.load(cache / f"{tag}.npz")
    out = {"n_scalar": int(s["M_sc_s"].shape[0]), "n_blocks": int(s["M_0p_s"].shape[0]),
           "n_equations": int(s["M_sc_s"].shape[1])}
    E = sc.equality_matrix(s)
    sv = np.linalg.svd(E, compute_uv=False)
    out["E_singular_min_max"] = [float(sv.min()), float(sv.max())]
    vb = variants(s)
    hg = vb["het_gate4"]
    out["v_dil_norm_over_b_norm"] = float(np.linalg.norm(s["v_dil_s"]) / np.linalg.norm(hg))
    out["het_heavy_sum_minus_gate4_over_b"] = float(np.linalg.norm(vb["het_heavy_sum"] - hg) / np.linalg.norm(hg))
    res = {}
    for name, b in vb.items():
        t0 = time.time()
        p1 = sc.phase1_distance(s, b)
        mm = sc.max_margin(s, b)
        fk = se.farkas_lp(s, b, eta=1e-9)
        row = {"b_norm": float(np.linalg.norm(b)),
               "phase1_status": p1["status"], "phase1_distance": p1["distance"],
               "phase1_relative": p1["distance"] / float(np.linalg.norm(b)),
               "margin_status": mm["status"], "margin_tau": mm["tau"],
               "farkas_status": fk["status"], "farkas_bhat_dot_y": fk["bhat_dot_y"]}
        if fk["bhat_dot_y"] < 0:
            row["farkas_exact"] = se.verify_farkas(s, b, fk["y"])
        if name in ("het_gate4", "het_with_dilaton", "typeII"):
            row["closed_cone_exact"] = se.interior_certificate(s, p1["x"], b, lift_rel=0.0)
        if name in ("het_gate4", "het_with_dilaton"):
            # strictness scan: for b in the closed cone the optimum is >= 0 and shrinks ~linearly with eta;
            # for b outside by delta it would turn negative as eta -> 0
            row["farkas_eta_scan"] = {f"{eta:g}": se.farkas_lp(s, b, eta=eta)["bhat_dot_y"] for eta in (1e-7, 1e-8, 1e-10, 0.0)}
        row["seconds"] = round(time.time() - t0, 1)
        res[name] = row
        print(tag, name, json.dumps({k: v for k, v in row.items() if not isinstance(v, dict)}), flush=True)
    out["variants"] = res
    return out


def verdict(grids):
    tree = ["het_gate4", "het_with_dilaton", "typeII"]
    outside = any(g["variants"][v].get("farkas_exact", {}).get("certified_outside") for g in grids.values() for v in tree)
    inside = any(g["variants"][v].get("closed_cone_exact", {}).get("certified_in_closed_cone")
                 for g in grids.values() for v in tree)
    control = all(g["variants"]["g0_50"].get("farkas_exact", {}).get("certified_outside") for g in grids.values())
    max_rel = max(g["variants"][v]["phase1_relative"] for g in grids.values() for v in tree)
    max_tau = max(g["variants"][v]["margin_tau"] for g in grids.values() for v in tree)
    if outside:
        call = "OUTSIDE (exact Farkas certificate)"
    elif inside:
        call = "INSIDE closed cone (exact primal)"
    else:
        call = "UNDECIDED: boundary-degenerate (no exact certificate either way)"
    return {"call": call, "positive_control_certified_outside_all_grids": bool(control),
            "max_phase1_relative_distance_tree": max_rel, "max_margin_tau_tree": max_tau,
            "gate4_reading": "Gate 4's R6 'Solved' (residual 5.96e-7) and R8 'AlmostSolved' (min weight -1.45e-6) "
                             "are solver-floor numbers; near-feasibility is reproduced, inside/outside is not decided"}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=HERE / "sdp_results.json")
    a = ap.parse_args()
    grids = {tag: run_grid(tag, a.cache) for tag in GRIDS}
    infos = {tag: json.loads((a.cache / f"{tag}.json").read_text()) for tag in GRIDS}
    result = {
        "source": "main's exact_sum_rules_4d.py (sha256 71261fff...) via sdp_build_cache.py; no Gate 4 imports",
        "gate4_claims": GATE4_CLAIMS,
        "gate4_rhs_omits_v_dil": True,
        "gate4_rhs_note": "gravity.py uses rhs = v_pole_s + g0*v_g0_s; main's build_heterotic_uv_mp adds the "
                          "massless-dilaton vector v_dil (c1 += int p^2/2, c5 += 1) to the heterotic UV point",
        "build_info": infos,
        "grids": grids,
        "verdict": verdict(grids),
    }
    a.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result["verdict"], indent=2))


if __name__ == "__main__":
    main()
