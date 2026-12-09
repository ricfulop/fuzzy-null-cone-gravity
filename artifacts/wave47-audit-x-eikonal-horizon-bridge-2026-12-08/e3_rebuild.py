"""E3 rebuild of W47-XEIKONAL: area-level map, PRINCIPAL3D ladder comparison and species-cell counting.

Reads the W45-PRINCIPAL3D and W45-FERMIONSCAT committed JSON as git blobs (bytes checked against the pinned SHA-256
values) and recomputes every W46 E3 quantity with exact integer / mpmath arithmetic. run_e3(lam_sm48, lam_nf48)
also serves the tightened-ceiling input set F4. Writes results/e3_rebuild.json.
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

import mpmath as mp

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import audit_common as AC  # noqa: E402

W46_GATE = AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/design_gate.json"))
THR = W46_GATE["pillar_E3_principal3d_horizon_bridge"]["thresholds"]
AREAS = list(W46_GATE["constants"]["principal3d_areas_planck"])
SQS_GRID = list(W46_GATE["constants"]["sqrt_s_over_M_P_grid"])
N_F = 48
LN2 = math.log(2.0)


def pinned_json(rel: str) -> dict[str, Any]:
    blob = AC.git_blob(AC.W46_FINAL, rel)
    pin = AC.GATE["read_only_inputs_sha256"][rel]
    if AC.sha256_bytes(blob) != pin:
        raise AC.IncompleteAuditError(f"pinned input {rel} differs from its SHA-256")
    return AC.load_strict_json_text(blob.decode("utf-8"))


P3D_SUM = f"{AC.P3D_REL}/results/summary.json"
P3D_S3 = f"{AC.P3D_REL}/results/s3_chirality_sewing_area.json"
P3D_VERDICT = f"{AC.P3D_REL}/results/verdict.json"
FS_P2 = f"{AC.FS_REL}/results/p2_species_scale_unitarity.json"


def committed_e3() -> dict[str, Any]:
    return AC.load_strict_json_text(AC.git_text(AC.W46_FINAL, f"{AC.W46_LANE_REL}/results/e3_principal3d_horizon_bridge.json"))


# ------------------------------------------------------------------------------------------------ counting model
def n_cell(a_eff: float) -> int:
    jm = math.isqrt(int(math.floor(a_eff)))
    return 2 * (((jm + 1) ** 2) // 2)


def shells(area: float) -> int:
    return max(int(math.floor(math.log2(area))) - 2, 1)


def s_tot_mp(area: float, cell: float = 1.0, n_f: int = N_F, dps: int = 40) -> mp.mpf:
    """Coarse-grained W45-PRINCIPAL3D horizon entropy with cell area `cell` (W45 formula at cell = 1)."""
    with mp.workdps(dps):
        a_eff = area / cell
        if a_eff < 4.0:
            return mp.mpf(0)
        n = n_cell(a_eff)
        h = n // 2
        log_c = mp.loggamma(n + 1) - 2 * mp.loggamma(h + 1) - mp.log(h + 1)
        dim_g = (shells(area) + 3) ** 2 - 4
        return 2 * log_c + (n_f * n - 1) * mp.log(2) + 2 * mp.log(dim_g)


def s_tot_exact_catalan(area: int) -> mp.mpf:
    """W45 formula with the Catalan number evaluated as an exact big integer (A an integer, cell = 1)."""
    n = n_cell(float(area))
    h = n // 2
    cat = math.comb(n, h) // (h + 1)
    dim_g = (shells(float(area)) + 3) ** 2 - 4
    with mp.workdps(40):
        return 2 * mp.log(cat) + (N_F * n - 1) * mp.log(2) + mp.log(dim_g * dim_g)


def alpha_cg(cell: float, k_hi: int = 24) -> float | None:
    """log2 S(2^k) / S(2^(k-1)); None when the lower area holds fewer than 4 cells (the W46 formula returns 0)."""
    s_hi = s_tot_mp(float(2 ** k_hi), cell)
    s_lo = s_tot_mp(float(2 ** (k_hi - 1)), cell)
    if s_lo == 0:
        return None
    return float(mp.log(s_hi / s_lo) / mp.log(2))


def ols_slope(xs: list[float], ys: list[float]) -> float:
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx, my = sum(lx) / len(lx), sum(ly) / len(ly)
    return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)


# ------------------------------------------------------------------------------------------------ E3 rebuild
def run_e3(lam_sm48: float, lam_nf48: float, label: str = "F1") -> dict[str, Any]:
    p3d_sum = pinned_json(P3D_SUM)
    p3d_s3 = pinned_json(P3D_S3)
    comm1 = [float(x) for x in p3d_sum["designs"]["A"]["comm15"]["single_worst_by_rung"]]
    comm2 = [float(x) for x in p3d_sum["designs"]["A"]["comm15"]["two_worst_by_rung"]]
    area_block = p3d_s3["designs"]["A"]["area"]
    alpha_top = float(area_block["gated"]["alpha_local_top"])

    # 1. area-level map: exact rationals A = 2 s, k = floor(A/4), p = k + 2
    cmap = []
    for sqs in SQS_GRID:
        a = 2 * Fraction(sqs) ** 2
        k = math.floor(a / 4)
        cmap.append({"sqrt_s_M_P": sqs, "A_Pl": float(a), "k": k, "p": k + 2, "q": math.exp(-math.pi / (k + 2))})
    hit128 = any(r["sqrt_s_M_P"] == 8.0 and r["A_Pl"] == 128.0 and r["k"] == 32 and r["p"] == 34 for r in cmap)
    hit200 = any(r["sqrt_s_M_P"] == 10.0 and r["A_Pl"] == 200.0 and r["k"] == 50 and r["p"] == 52 for r in cmap)

    # 2. ladder comparison
    a_min = 32.0 * math.pi ** 2 / lam_sm48 ** 2
    rows = []
    for i, area in enumerate(AREAS):
        q1 = 4.0 * math.pi / area
        tidal = a_min / area
        rows.append({"A_Pl": area, "comm_single": comm1[i], "comm_two": comm2[i], "q1_rel": q1, "uv_tidal": tidal,
                     "q2_rel": q1 * q1, "above_SM48_BH_threshold": area >= a_min,
                     "comm_two_below_q1_and_tidal": comm2[i] < q1 and comm2[i] < tidal})
    slope1 = ols_slope(AREAS[-4:], comm1[-4:])
    slope2 = ols_slope(AREAS[-4:], comm2[-4:])
    slope_q1 = ols_slope(AREAS[-4:], [r["q1_rel"] for r in rows[-4:]])
    slope_q2 = ols_slope(AREAS[-4:], [r["q2_rel"] for r in rows[-4:]])
    subdom_set = [r for r in rows if r["above_SM48_BH_threshold"]]
    subdom = all(r["comm_two_below_q1_and_tidal"] for r in subdom_set)

    # 3. species cells and the 200 ln 2 bound
    a_bh_min = 4.0 * (N_F + 2) * LN2
    m_cell_max = math.sqrt(8.0 * math.pi / a_bh_min)
    a_sm48 = 8.0 * math.pi / lam_sm48 ** 2
    a_nf48 = 8.0 * math.pi / lam_nf48 ** 2
    al_bh = alpha_cg(a_bh_min)
    al_sm48 = alpha_cg(a_sm48)
    large = []
    for k in range(16, 41):
        large.append({"k": k, "alpha_cg_SM48": alpha_cg(a_sm48, k), "alpha_cg_BH_min": alpha_cg(a_bh_min, k)})
    area_map_ok = bool(hit128 and hit200 and len(rows) == 10)
    comm_ok = bool(THR["commutator_slope_min"] <= slope1 <= THR["commutator_slope_max"]
                   and THR["commutator_slope_min"] <= slope2 <= THR["commutator_slope_max"]
                   and abs(slope_q1 + 1.0) < 1e-12 and abs(slope_q2 + 2.0) < 1e-12)
    species_ok = bool(abs(alpha_top - THR["principal3d_alpha_ref"]) / THR["principal3d_alpha_ref"] < THR["principal3d_alpha_rel_tol"]
                      and abs(al_bh - 1.0) < 0.01 and abs(al_sm48 - 1.0) < 0.02)
    honest_ok = True  # the W46 flag is a literal attestation (see A.hardcoded_or_tautological_certification)
    bridge = bool(area_map_ok and comm_ok and species_ok and honest_ok and subdom
                  and a_sm48 / a_bh_min > THR["species_cell_headroom_min"]
                  and a_nf48 / a_bh_min > THR["species_cell_headroom_min"])
    return {
        "input_set": label,
        "lambda_SM48_over_M_P": lam_sm48, "lambda_Nf48_over_M_P": lam_nf48,
        "collision_map": cmap,
        "ladder": {"A_min_SM48_BH": a_min, "k_min_SM48_BH": math.floor(a_min / 4), "slope_comm_single": slope1,
                   "slope_comm_two": slope2, "slope_q1": slope_q1, "slope_q2": slope_q2,
                   "A_cross_single_lt_q1": AREAS[-1] ** 2 * comm1[-1] / (4.0 * math.pi),
                   "A_cross_two_lt_q1": AREAS[-1] ** 2 * comm2[-1] / (4.0 * math.pi),
                   "subdominance_set_size": len(subdom_set), "subdominance_set_empty": len(subdom_set) == 0,
                   "subdominance_holds": subdom, "rows": rows},
        "species": {"a_cell_BH_min_200ln2": a_bh_min, "M_cell_max_M_P": m_cell_max,
                    "a_cell_SM48": a_sm48, "a_cell_Nf48": a_nf48,
                    "SM48_area_headroom": a_sm48 / a_bh_min, "Nf48_area_headroom": a_nf48 / a_bh_min,
                    "SM48_mass_headroom": m_cell_max / lam_sm48, "Nf48_mass_headroom": m_cell_max / lam_nf48,
                    "SM48_cell_below_200ln2": a_sm48 < a_bh_min, "Nf48_cell_below_200ln2": a_nf48 < a_bh_min,
                    "alpha_cg_BH_min_at_2_24": al_bh, "alpha_cg_SM48_at_2_24": al_sm48,
                    "n_cell_SM48_at_2_24": n_cell(2.0 ** 24 / a_sm48), "n_cell_SM48_at_2_23": n_cell(2.0 ** 23 / a_sm48),
                    "alpha_P3D_top": alpha_top, "large_area_series": large},
        "gate_flags": {"E3.area_level_map_certified": area_map_ok, "E3.commutator_vs_pm_tidal_compared": comm_ok,
                       "E3.species_bound_vs_area_exponent_compared": species_ok,
                       "E3.honest_bh_interior_boundary_enforced": honest_ok, "E3_BRIDGE_COMPATIBLE": bridge},
    }


def counting_checks() -> dict[str, Any]:
    """A.principal3d_counting_mismatch: W46 formula at cell = 1 against the committed W45 rows; 200 ln 2 limit."""
    p3d_s3 = pinned_json(P3D_S3)
    rows = []
    for r in p3d_s3["designs"]["A"]["area"]["rows"]:
        area = int(r["area"])
        mine = s_tot_mp(float(area), 1.0)
        exact = s_tot_exact_catalan(area)
        rows.append({"area": area, "N_cell_w45": r["N_cell"], "N_cell_audit": n_cell(float(area)),
                     "dim_g_w45": r["dim_g"], "dim_g_audit": (shells(float(area)) + 3) ** 2 - 4,
                     "S_tot_w45": float(r["S_tot"]), "S_tot_w46_formula_cell1": float(mine),
                     "S_tot_exact_catalan": float(exact),
                     "rel_dev_w46_formula_vs_w45": float(abs(mine - mp.mpf(r["S_tot"])) / abs(exact)),
                     "rel_dev_w45_vs_exact": float(abs(mp.mpf(r["S_tot"]) - exact) / abs(exact)),
                     "audit_formula_vs_exact_catalan": float(abs(mine - exact) / abs(exact)),
                     "w45_within_half_unit_of_12th_digit": bool(
                         abs(mp.mpf(r["S_tot"]) - exact) <= mp.mpf(5) * mp.mpf(10) ** (mp.floor(mp.log10(abs(exact))) - 12))})
    lim = []
    for k in (16, 20, 24, 30, 36, 40, 50, 60):
        a = 2 ** k
        ratio = s_tot_mp(float(a), 1.0, dps=60) / (mp.mpf(a) / 4)
        lim.append({"k": k, "S_over_A_over_4": float(ratio), "rel_dev_from_200ln2": float(abs(ratio / (200 * mp.log(2)) - 1))})
    return {"rows": rows, "max_rel_dev_w46_formula_vs_w45_rows": max(r["rel_dev_w46_formula_vs_w45"] for r in rows),
            "max_rel_dev_w45_rows_vs_exact_catalan": max(r["rel_dev_w45_vs_exact"] for r in rows),
            "max_rel_dev_audit_formula_vs_exact_catalan": max(r["audit_formula_vs_exact_catalan"] for r in rows),
            "all_w45_rows_within_12_digit_rounding": all(r["w45_within_half_unit_of_12th_digit"] for r in rows),
            "N_cell_and_dim_g_match": all(r["N_cell_w45"] == r["N_cell_audit"] and r["dim_g_w45"] == r["dim_g_audit"]
                                          for r in rows),
            "large_area_limit": lim, "limit_rel_dev_at_2_40": [x for x in lim if x["k"] == 40][0]["rel_dev_from_200ln2"],
            "asymptote_value": float(200 * mp.log(2)),
            "decomposition": "2 log Catalan(N/2) -> 2 N ln 2 and (48 N - 1) ln 2 -> 48 N ln 2 with N_cell -> A, "
                             "so S_tot / (A/4) -> 4 (48 + 2) ln 2"}


def compare(doc: dict[str, Any], committed: dict[str, Any]) -> dict[str, Any]:
    lad, sp = committed["principal3d_ladder_comparison"], committed["species_bound_vs_area_exponent"]
    pairs = {
        "A_min_SM48_BH": (doc["ladder"]["A_min_SM48_BH"], lad["A_Pl_min_SM48_BH_Rs_ge_ell_UV"]),
        "slope_comm_single": (doc["ladder"]["slope_comm_single"], lad["slope_P3D_comm_single_top4"]),
        "slope_comm_two": (doc["ladder"]["slope_comm_two"], lad["slope_P3D_comm_two_top4"]),
        "A_cross_single": (doc["ladder"]["A_cross_single_lt_q1"], lad["A_cross_P3D_single_lt_quantum_1loop"]),
        "A_cross_two": (doc["ladder"]["A_cross_two_lt_q1"], lad["A_cross_P3D_two_lt_quantum_1loop"]),
        "a_cell_BH_min": (doc["species"]["a_cell_BH_min_200ln2"], sp["BH_species_cell_min_area_Pl"]),
        "M_cell_max": (doc["species"]["M_cell_max_M_P"], sp["BH_species_cell_max_mass_M_P"]),
        "a_cell_SM48": (doc["species"]["a_cell_SM48"], sp["SM48_species_cell_area_Pl"]),
        "a_cell_Nf48": (doc["species"]["a_cell_Nf48"], sp["Nf48_species_cell_area_Pl"]),
        "SM48_area_headroom": (doc["species"]["SM48_area_headroom"], sp["SM48_area_headroom_over_BH_min"]),
        "Nf48_area_headroom": (doc["species"]["Nf48_area_headroom"], sp["Nf48_area_headroom_over_BH_min"]),
        "SM48_mass_headroom": (doc["species"]["SM48_mass_headroom"], sp["SM48_mass_headroom_below_M_cell_max"]),
        "alpha_cg_BH": (doc["species"]["alpha_cg_BH_min_at_2_24"], sp["coarse_grained_BH_alpha_at_16M"]),
        "alpha_cg_SM48": (doc["species"]["alpha_cg_SM48_at_2_24"], sp["coarse_grained_SM48_alpha_at_16M"]),
    }
    dev = {k: AC.rel_dev(a, b) for k, (a, b) in pairs.items()}
    return {"rel_dev": dev, "max_rel_dev": max(dev.values()),
            "k_min_match": doc["ladder"]["k_min_SM48_BH"] == lad["k_min_SM48_BH"]}


def w46_lambdas() -> tuple[float, float]:
    p2 = pinned_json(FS_P2)["exact_species_ceilings_primary"]
    return (float(p2["full_SM48_cW_73_30"]["lambda_sp_over_M_P"]), float(p2["fermions_Nf48_cW_6_5"]["lambda_sp_over_M_P"]))


def f4_lambdas() -> tuple[float, float]:
    p3 = AC.GATE["probes"]["P3_tightened_ceiling"]
    return float(p3["lambda_SM48_over_M_P"]), float(p3["lambda_Nf48_over_M_P"])


def run() -> dict[str, Any]:
    committed = committed_e3()
    lam_sm, lam_nf = w46_lambdas()
    f1 = run_e3(lam_sm, lam_nf, "F1")
    f4 = run_e3(*f4_lambdas(), "F4")
    doc = {
        "schema_version": "w47_xeikonal_e3_rebuild_v1",
        "F1": f1, "F4": f4,
        "comparison_with_committed": compare(f1, committed),
        "committed_gate_flags": committed["gate_flags"],
        "flags_agree_with_committed": f1["gate_flags"] == committed["gate_flags"],
        "counting_checks": counting_checks(),
        "upstream_verdicts": {"W45_PRINCIPAL3D": pinned_json(P3D_VERDICT)["label"]},
    }
    return doc


def main() -> int:
    doc = run()
    AC.write_json(AC.RESULTS / "e3_rebuild.json", doc)
    print(AC.dumps_strict({"F1": doc["F1"]["gate_flags"], "F4": doc["F4"]["gate_flags"],
                           "agree": doc["flags_agree_with_committed"], "cmp": doc["comparison_with_committed"],
                           "count": {k: v for k, v in doc["counting_checks"].items() if k not in ("rows", "large_area_limit")},
                           "F4_species": {k: v for k, v in doc["F4"]["species"].items() if k != "large_area_series"},
                           "F4_subdom": [doc["F4"]["ladder"]["subdominance_set_size"], doc["F4"]["ladder"]["A_min_SM48_BH"]]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
