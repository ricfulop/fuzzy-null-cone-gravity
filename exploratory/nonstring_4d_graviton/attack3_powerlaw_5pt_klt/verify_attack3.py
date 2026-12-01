#!/usr/bin/env python3
"""Independent verification suite for Attack 3 (non-ultrasoft & D=4-exclusive 4D graviton audit).

Verifies:
1. Schema completeness & recursive finiteness across all 6 artifact JSONs (zero NaN/Inf).
2. Type II VS Gate 0 positive control (stored JSON + fresh dps=120 5-pt double residue & 2x2 Gram).
3. Independent dps=140 cancellation-immunity spot-check on H_gam=3^(2) at n=100 & n=120 in D4_s & D10_s.
4. Live algebraic/KLT/Sylvester/Regge obstruction witnesses for M_lambda, Coon, Sandwich, & Doublet.
5. Existence of all 12 figure files, strict Arial-only font verification via pdffonts, and clean
   paper1/ & paper2/ invariance (`git diff --stat main -- paper1/ paper2/` empty).
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List

import mpmath as mp

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(SCRIPT_DIR))

from families import (
    coon_gate3_defects_mp,
    delta_arc_M_lam,
    doublet_6pt_rank2_defect_mp,
    eval_bcj_klt_defect_M_lam,
    res_H_gam_fast,
    res_vs_mp,
    rho_star_M_lam,
)
from mp_core import (
    ART_DIR,
    compute_vs_2x2_gram_table_mp,
    get_gj_mp,
    gram_2x2_eigs_mp,
    make_5pt_kin_pole_s12,
    project_channel_mp,
    project_residue_5ch_mp,
    res_M5_VS_dp_s12_n_s45_1,
    res_M5_VS_s12,
    vs_2x2_residues_closed,
    vs_res_at,
)


def assert_all_finite(obj: Any, path: str = "root") -> int:
    """Recursively verify all ints/floats are finite and return total numeric leaf count."""
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return 0
    if isinstance(obj, (int, float)):
        if not math.isfinite(obj):
            raise AssertionError(f"Non-finite number at {path}: {obj}")
        return 1
    if isinstance(obj, list):
        return sum(assert_all_finite(v, f"{path}[{i}]") for i, v in enumerate(obj))
    if isinstance(obj, dict):
        return sum(assert_all_finite(v, f"{path}.{k}") for k, v in obj.items())
    raise TypeError(f"Unexpected JSON type at {path}: {type(obj)}")


def compute_cmax_single(
    rvs: List[tuple[int, mp.mpf]], rh: List[tuple[int, mp.mpf]]
) -> mp.mpf:
    cmax = mp.mpf("inf")
    for (_, av), (_, ah) in zip(rvs, rh):
        if ah < -mp.mpf("1e-95") * max(mp.mpf(1), abs(av)):
            cand = -av / ah
            if cand < cmax:
                cmax = cand
    return cmax


def main() -> None:
    print("=== Attack 3 Independent Verifier ===")
    results: Dict[str, Any] = {}

    # ------------------------------------------------------------------
    # 1. Load all 6 JSONs and assert strict finiteness (zero NaN / Inf)
    # ------------------------------------------------------------------
    json_names = [
        "gate0_positive_control_vs.json",
        "gate1_positivity_n120_results.json",
        "gate2_regge_hard_scattering_results.json",
        "gate3_5pt_klt_gram_results.json",
        "gate4_eft_island_results.json",
        "attack3_master_summary.json",
    ]
    loaded: Dict[str, Any] = {}
    leaf_counts: Dict[str, int] = {}
    for jn in json_names:
        p = ART_DIR / jn
        assert p.exists(), f"Missing JSON artifact: {p}"
        data = json.loads(p.read_text())
        cnt = assert_all_finite(data, jn)
        loaded[jn] = data
        leaf_counts[jn] = cnt
    print(f"[PASS] Check 1 (JSON schema & finiteness): {sum(leaf_counts.values())} finite leaves across 6 JSONs.")
    results["json_leaf_counts"] = leaf_counts

    g0 = loaded["gate0_positive_control_vs.json"]
    g1 = loaded["gate1_positivity_n120_results.json"]
    g2 = loaded["gate2_regge_hard_scattering_results.json"]
    g3 = loaded["gate3_5pt_klt_gram_results.json"]
    g4 = loaded["gate4_eft_island_results.json"]
    ms = loaded["attack3_master_summary.json"]

    # ------------------------------------------------------------------
    # 2. Positive Control: Type II VS Gates 1-4 + live dps=120 5-pt spot-check
    # ------------------------------------------------------------------
    assert g0["gate1_all_positive_all_channels"] is True
    assert g0["gate2_regge_t_minus037"]["j_fit"] < 2.0
    assert g0["gate2_delta_arc"] == 0.0
    assert g0["gate3_n_2x2_blocks"] == 190
    assert g0["gate3_n_leading_rank1_blocks"] == 19
    assert g0["gate3_n_subleading_psd_blocks"] == 171
    assert g0["gate3_max_abs_leading_det_rel"] < 1e-95
    assert g0["gate3_min_subleading_det_rel"] > 0.7
    assert g0["gate3_max_5pt_double_res_rel_err"] < 1e-95
    assert g0["gate3_all_j0_positive"] is True
    assert g0["gate4_eft"]["g0_exact_2zeta3_err"] < 1e-95
    assert abs(g0["gate4_eft"]["a3_sq"]) < 1e-95
    assert g0["gate4_eft"]["island_check"]["passes_gate4_nonsusy"] is True

    # Live dps=120 verification on 5-pt double residue and n<=6 coupled 2x2 Gram
    with mp.workdps(120):
        max_5pt_err_120 = mp.mpf(0)
        for n in (2, 4, 6):
            z = mp.mpf("0.31")
            ps = make_5pt_kin_pole_s12(mp.mpf(n), z, mp.mpf("-0.37"), mp.mpf("1.0"))
            num = abs(res_M5_VS_dp_s12_n_s45_1(ps, n))
            _, r12, _ = vs_2x2_residues_closed(n, z)
            err = abs(num - abs(r12)) / abs(r12)
            if err > max_5pt_err_120:
                max_5pt_err_120 = err
        assert max_5pt_err_120 < mp.mpf("1e-110"), f"5pt double residue err at dps=120: {max_5pt_err_120}"

        gram6 = compute_vs_2x2_gram_table_mp(n_max=6, dps=120)
        lead_det_120 = max(abs(r["det_rel"]) for r in gram6 if r["is_leading_regge"])
        sub_det_120 = min(r["det_rel"] for r in gram6 if not r["is_leading_regge"])
        assert lead_det_120 < mp.mpf("1e-100"), f"Lead rank-1 failed at dps=120: {lead_det_120}"
        assert sub_det_120 > mp.mpf("0.8"), f"Subleading Gram unexpected at dps=120: {sub_det_120}"

    print(
        f"[PASS] Check 2 (Type II VS control @ dps=120): 5pt_err={mp.nstr(max_5pt_err_120, 6)}, "
        f"lead_det_rel={mp.nstr(lead_det_120, 6)}, sub_det_rel={float(sub_det_120):.6f}."
    )

    # ------------------------------------------------------------------
    # 3. Independent dps=140 cancellation-immunity spot-check (n=100, 120)
    # ------------------------------------------------------------------
    lvls_h3 = {r["n"]: r["bounds"] for r in g1["d4_vs_d_windows_n120"]["H_gam30_m2"]["levels"]}
    cmax_140_report: Dict[str, Any] = {}
    with mp.workdps(140):
        for n in (100, 120):
            deg = 2 * n - 2
            rvs = project_residue_5ch_mp(lambda t, nn=n: res_vs_mp(nn, t), mp.mpf(n), deg, dps=140, channels=("D4_s", "D10_s"))
            rh3 = project_residue_5ch_mp(lambda t, nn=n: res_H_gam_fast(nn, t, "3.0", m=2), mp.mpf(n), deg, dps=140, channels=("D4_s", "D10_s"))
            for ch in ("D4_s", "D10_s"):
                cmax_140 = compute_cmax_single(rvs[ch], rh3[ch])
                cmax_110_json = mp.mpf(repr(lvls_h3[n][ch]["cmax"]))
                rel_diff = float(abs(cmax_140 - cmax_110_json) / abs(cmax_140))
                assert rel_diff < 1e-12, f"dps=140 mismatch at n={n}, {ch}: 140={cmax_140}, json={cmax_110_json}, rel={rel_diff}"
                cmax_140_report[f"n{n}_{ch}"] = {"cmax_dps140": float(cmax_140), "json_dps110": float(cmax_110_json), "rel_diff": rel_diff}

        gap_n120 = lvls_h3[120]["D4_s"]["cmax"] / lvls_h3[120]["D10_s"]["cmax"]
        gap_global = g1["d4_vs_d_windows_n120"]["H_gam30_m2"]["global_bounds"]["D4_s"]["cmax"] / g1["d4_vs_d_windows_n120"]["H_gam30_m2"]["global_bounds"]["D10_s"]["cmax"]
        assert gap_n120 > 6e5 and gap_global > 1.1e5

    print(
        f"[PASS] Check 3 (Independent dps=140 vs dps=110 JSON): "
        f"n120_D4_rel={cmax_140_report['n120_D4_s']['rel_diff']:.2e}, "
        f"n120_D10_rel={cmax_140_report['n120_D10_s']['rel_diff']:.2e}, "
        f"global_D4/D10={gap_global:.3e}x."
    )

    # ------------------------------------------------------------------
    # 4. Live obstruction witness checks across M_lambda, Coon, Sandwich, Doublet
    # ------------------------------------------------------------------
    with mp.workdps(110):
        darc_2 = float(delta_arc_M_lam("2.0", rho_star_M_lam("2.0"), "0.07"))
    arc_2_json = [r for r in g2["M_lambda_B2_arc_and_j1"] if abs(r["lam"] - 2.0) < 1e-9][0]
    assert darc_2 > 10.0 and abs(darc_2 - arc_2_json["delta_arc_rhostar"][0]) < 1e-12, f"B2 arc mismatch: {darc_2}"
    bcj_05 = eval_bcj_klt_defect_M_lam("0.5", dps=110)["bcj_rel_defect"]
    bcj_10 = eval_bcj_klt_defect_M_lam("1.0", dps=110)["bcj_rel_defect"]
    assert bcj_05 > 0.1 and bcj_10 < 1e-40

    coon_085 = coon_gate3_defects_mp("0.85", dps=80)
    coon_100 = coon_gate3_defects_mp("1.0", dps=80)
    assert coon_085["klt_4pt_tu_zero_asymmetry"] > 0.4
    assert coon_085["alpha_q_5pt_mandelstam_defect"] > 0.2
    assert coon_085["eq_a13_5pt_planar_cyclic_rel_err"] < 1e-25
    assert coon_100["klt_4pt_tu_zero_asymmetry"] == 0.0
    assert coon_100["alpha_q_5pt_mandelstam_defect"] < 1e-30

    # Sandwich (1, 2, 3) Rank-1 Sylvester at (m^2=2, J=0)
    with mp.workdps(110):
        xs_j0, ws_j0 = get_gj_mp(36, 0, 0, dps=110)
        b_1, b_2 = mp.mpc(0), mp.mpc(0)
        s34_a, s45_a = mp.mpf("0.07"), mp.mpf("0.11")
        for i in range(36):
            pk = make_5pt_kin_pole_s12(mp.mpf(2), xs_j0[i], s34_a, s45_a)
            b_1 += mp.mpf("0.5") * ws_j0[i] * (-res_M5_VS_s12(pk, 2, mp.mpf(1)))
            b_2 += mp.mpf("0.5") * ws_j0[i] * (-res_M5_VS_s12(pk, 1, mp.mpf("0.5")))
        a_1 = project_channel_mp(lambda t: vs_res_at(2, 1, t), mp.mpf(2), 2, "D4_s", dps=110, j_eval_max=0)[0][1]
        a_2 = mp.mpf(1) / 8
        w1, w2 = mp.mpf("1.4208"), mp.mpf("-0.4508")
        g11_s = w1 * a_1 + w2 * a_2
        g12_s = w1 * b_1 + w2 * b_2
        g22_s = w1 * (abs(b_1) ** 2 / a_1) + w2 * (abs(b_2) ** 2 / a_2)
        det_sand = float(g11_s * g22_s - abs(g12_s) ** 2)
        assert det_sand < -200.0
        assert abs(det_sand - g3["Sandwich_3scale_Sylvester_and_2x2_Gram"][0]["sylvester_m2_J0"]["det"]) < 1e-10

    d6pt = float(doublet_6pt_rank2_defect_mp("0.05", dps=110))
    assert d6pt > 2e-4
    assert ms["no_nonstring_single_graviton_pass_found"] is True

    print(
        f"[PASS] Check 4 (Obstruction witnesses): M2_arc={darc_2:.4f}, BCJ_05={bcj_05:.4f}, "
        f"Coon_asym={coon_085['klt_4pt_tu_zero_asymmetry']:.4f}, "
        f"Sylvester_det={det_sand:.4f}, Doublet_6pt={d6pt:.6e}."
    )

    # ------------------------------------------------------------------
    # 5. Figures (12 files + Arial-only pdffonts) & paper1/paper2 invariance
    # ------------------------------------------------------------------
    fig_stems = [
        "fig1_d4_exclusive_windows_and_spinning_obstruction",
        "fig2_regge_hard_scattering_and_arc_obstruction",
        "fig3_5pt_klt_gram_n20_and_eft_island",
        "fig4_attack3_four_gate_obstruction_scorecard",
    ]
    for stem in fig_stems:
        for ext in ("png", "pdf", "svg"):
            p = ART_DIR / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 1024, f"Missing or tiny figure file: {p}"
        pdf_p = ART_DIR / f"{stem}.pdf"
        res = subprocess.run(["pdffonts", str(pdf_p)], capture_output=True, text=True, check=True)
        fonts = [ln.split()[0] for ln in res.stdout.splitlines()[2:] if ln.strip()]
        assert len(fonts) > 0 and all("Arial" in f for f in fonts), f"Non-Arial font in {pdf_p.name}: {fonts}"

    git_res = subprocess.run(
        ["git", "diff", "--stat", "main", "--", "paper1/", "paper2/"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    assert git_res.stdout.strip() == "", f"Forbidden edits to paper1/ or paper2/:\n{git_res.stdout}"

    print("[PASS] Check 5 (12 figures present, Arial-only pdffonts, paper1/ & paper2/ clean).")
    print("ALL ATTACK 3 INDEPENDENT VERIFICATION CHECKS PASSED!")


if __name__ == "__main__":
    main()
