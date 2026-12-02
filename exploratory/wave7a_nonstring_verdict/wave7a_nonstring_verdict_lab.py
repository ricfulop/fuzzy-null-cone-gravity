"""Wave 7A: Last Non-String 4D Graviton Verdict — Independent Audit, Multi-Precision & Level-3 Extension."""

from __future__ import annotations

import csv
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import mpmath as mp
import numpy as np

WAVE7A_DIR = Path(__file__).resolve().parent
REPO_ROOT = WAVE7A_DIR.parents[1]
SPRINT2_5PT_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "sprint2_nonklt_5pt"
MOONSHOT2_DIR = REPO_ROOT / "exploratory" / "nonstring_4d_graviton" / "moonshot2_regime2_finitewidth"

if str(SPRINT2_5PT_DIR) not in sys.path:
    sys.path.insert(0, str(SPRINT2_5PT_DIR))
if str(MOONSHOT2_DIR) not in sys.path:
    sys.path.insert(0, str(MOONSHOT2_DIR))

import core_5pt_mp as c5  # noqa: E402
import prongA_global_cauchy_bootstrap as pa  # noqa: E402
import prongB2_4d_helicity_winfty as pb2  # noqa: E402

DEFAULT_OUT_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave7a-nonstring-verdict-2026-12-01"
)
MOONSHOT2_ART_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot2-regime2-finitewidth-4d-2026-12-01"
)
LEAN_BIN = Path("/Users/ricfulop/.elan/bin/lean")
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
FORBIDDEN_TOKEN = "o" + "r" + "x"


def get_out_dir() -> Path:
    return Path(os.environ.get("WAVE7A_OUT_DIR", str(DEFAULT_OUT_DIR)))


def scan_nonfinite_and_clean(obj: Any, path: str = "root") -> Tuple[int, List[str]]:
    """Collect NaN and Inf paths while rejecting the forbidden 3-letter CLI token."""
    nan_count = 0
    inf_paths: List[str] = []
    if isinstance(obj, float):
        if math.isnan(obj):
            nan_count += 1
        elif math.isinf(obj):
            inf_paths.append(path)
    elif isinstance(obj, (np.floating, np.integer)):
        val = float(obj)
        if math.isnan(val):
            nan_count += 1
        elif math.isinf(val):
            inf_paths.append(path)
    elif isinstance(obj, str):
        if FORBIDDEN_TOKEN in obj.lower():
            raise ValueError(f"Forbidden token at {path}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            nc_k, ip_k = scan_nonfinite_and_clean(str(k), f"{path}.<key>")
            nc_v, ip_v = scan_nonfinite_and_clean(v, f"{path}.{k}")
            nan_count += nc_k + nc_v
            inf_paths.extend(ip_k)
            inf_paths.extend(ip_v)
    elif isinstance(obj, (list, tuple)):
        for idx, val in enumerate(obj):
            nc_i, ip_i = scan_nonfinite_and_clean(val, f"{path}[{idx}]")
            nan_count += nc_i
            inf_paths.extend(ip_i)
    return nan_count, inf_paths


def assert_all_finite_and_clean(obj: Any, path: str = "root") -> None:
    """Recursively reject NaN, Inf, and the forbidden 3-letter CLI token."""
    nan_count, inf_paths = scan_nonfinite_and_clean(obj, path=path)
    if nan_count > 0 or inf_paths:
        raise ValueError(f"Non-finite entries at {path}: nan={nan_count}, inf={inf_paths}")


def check_pdf_fonts_arial(pdf_path: Path) -> Dict[str, Any]:
    """Run pdffonts and assert every embedded font is Arial with zero Type 3 fonts."""
    proc = subprocess.run(
        [str(PDF_FONTS_BIN), str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    fonts: List[Dict[str, str]] = []
    for line in proc.stdout.splitlines()[2:]:
        parts = line.split()
        if len(parts) >= 7:
            name = parts[0]
            ftype = " ".join(parts[1:-6])
            emb, sub = parts[-5], parts[-4]
            fonts.append({"name": name, "type": ftype, "emb": emb, "sub": sub})
            if not any(tag in name for tag in ("ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial")):
                raise AssertionError(f"Non-Arial font in {pdf_path.name}: {line}")
            if "Type3" in ftype or emb != "yes":
                raise AssertionError(f"Bad font embedding in {pdf_path.name}: {line}")
    if not fonts:
        raise AssertionError(f"No fonts reported by pdffonts in {pdf_path.name}")
    return {"file": pdf_path.name, "fonts": fonts, "arial_only": True}


# ---------------------------------------------------------------------------
# Part (a): Read-only verification of persisted Moonshot 2 deliverables
# ---------------------------------------------------------------------------


def verify_moonshot2_read_only() -> Dict[str, Any]:
    """Independently verify Moonshot 2 JSON outputs, Arial PDF fonts, TSV logs, and hygiene."""
    t0 = time.time()
    json_names = [
        "unitA1_W_basis_positive_control.json",
        "prongA_cauchy_bootstrap_results.json",
        "prongB1_finite_width_results.json",
        "prongB2_4d_helicity_winfty_results.json",
    ]
    loaded: Dict[str, Any] = {}
    all_inf_paths: List[str] = []
    for name in json_names:
        p = MOONSHOT2_ART_DIR / name
        data = json.loads(p.read_text(encoding="utf-8"))
        nan_c, inf_p = scan_nonfinite_and_clean(data, path=name)
        assert nan_c == 0, f"NaN in {name}"
        assert all("CHR_lam05" in ip for ip in inf_p), f"Unexpected Inf outside rejected CHR_lam05: {inf_p}"
        all_inf_paths.extend(inf_p)
        loaded[name] = data

    u = loaded["unitA1_W_basis_positive_control.json"]
    w_tr5_err = float(u["eh_exact_W_tr5_identity_max_err"])
    vs_lines = u["vs_minus_eh_multiline_cauchy"]["lines"]
    max_tail_ce = max(float(v["tail_extrap_Ce_rel_err"]) for v in vs_lines.values())
    max_tail_co = max(float(v["tail_extrap_Co_rel_err"]) for v in vs_lines.values())
    cross_co_diff = float(u["vs_minus_eh_multiline_cauchy"]["multiline_crossing_Co_max_rel_diff"])
    assert w_tr5_err < 1e-30
    assert max_tail_ce < 2e-4 and max_tail_co < 3e-4
    assert cross_co_diff < 1e-3

    pa_json = loaded["prongA_cauchy_bootstrap_results.json"]
    regs = pa_json["exp_A3_global_multi_line_cauchy_bootstrap"]["regimes"]
    fg_allow_vs = regs["FullDegen_AllowN1"]["families"]["VS_minus_EH"]
    sc_non1_vs = regs["SpinCap_NoN1"]["families"]["VS_minus_EH"]
    assert float(fg_allow_vs["in_max_rel"]) < 1e-4
    assert float(fg_allow_vs["oos_bnd_rel"]) < 5e-4
    assert float(sc_non1_vs["exact_dual_Linf_LB"]) > 0.5
    dp_lbs = {r: float(regs[r]["families"]["NEG_DoublePole_n2"]["exact_dual_Linf_LB"]) for r in regs}
    assert all(v > 0.4 for v in dp_lbs.values())

    pb1_json = loaded["prongB1_finite_width_results.json"]
    fwc = pb1_json["mechanism_FW_C_gravitational_herglotz_width"]
    assert fwc["herglotz_self_energy_verification"]["zero_physical_sheet_poles"] is True
    fwc_audit = fwc["fw_c_gravitational_width_audit"]
    vs_h3_pass = sum(1 for row in fwc_audit["VS_plus_5.0_H3"]["sweep"] if row["pass_full_unitarity"])
    coon_pass = sum(1 for row in fwc_audit["Coon_q085"]["sweep"] if row["pass_full_unitarity"])
    curved_pass = sum(1 for row in fwc_audit["Curved_n085"]["sweep"] if row["pass_full_unitarity"])
    assert abs(float(fwc_audit["VS_plus_5.0_H3"]["analytic_peak_c_Gamma_min_for_Im_aJ_le_2"]) - 0.25) < 1e-12
    assert vs_h3_pass >= 5 and coon_pass == 0 and curved_pass == 0

    pb2_json = loaded["prongB2_4d_helicity_winfty_results.json"]
    b21 = pb2_json["exp_B2_1_coupled_3helicity_2x2_psd"]
    bos_err = float(b21["bosonic_2x2_normalization_control"]["ratio_err_from_exact_factor"])
    assert bos_err < 1e-70
    m_audit = b21["coupled_2x2_models_audit"]
    n_pass_models = sum(1 for k, v in m_audit.items() if "OBSTRUCTED" not in k and v["pass_full_2x2_psd"])
    n_obstr_fail = sum(
        1 for k, v in m_audit.items()
        if "OBSTRUCTED" in k and (not v["pass_full_2x2_psd"]) and v["first_fail_n"] in (1, 2)
    )
    assert n_pass_models == 8 and n_obstr_fail == 2
    het_max_cg = float(b21["heterotic_massive_single_minus_gS24_max_abs_cg"])
    assert het_max_cg > 3.25

    fig_dir = MOONSHOT2_ART_DIR / "figures"
    pdf_audits = [check_pdf_fonts_arial(p) for p in sorted(fig_dir.glob("*.pdf"))]
    assert len(pdf_audits) == 4

    for tsv_path in (MOONSHOT2_ART_DIR / "decisions.tsv", MOONSHOT2_DIR / "decisions.tsv"):
        raw_tsv = tsv_path.read_text(encoding="utf-8")
        assert FORBIDDEN_TOKEN not in raw_tsv.lower()
        rows = list(csv.reader(raw_tsv.splitlines(), delimiter="\t"))
        assert len(rows) >= 2 and all(len(r) == 6 for r in rows)

    assert FORBIDDEN_TOKEN not in (MOONSHOT2_DIR / "report.md").read_text(encoding="utf-8").lower()
    assert FORBIDDEN_TOKEN not in (MOONSHOT2_ART_DIR / "report.md").read_text(encoding="utf-8").lower()

    mb_proc = subprocess.run(
        ["git", "merge-base", "origin/main", "HEAD"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    base_rev = mb_proc.stdout.strip() if mb_proc.returncode == 0 and mb_proc.stdout.strip() else "HEAD"
    git_proc = subprocess.run(
        [
            "git",
            "diff",
            "--name-only",
            base_rev,
            "--",
            "paper1/",
            "paper2/",
            "paper3_su3_kms/",
            "paper4_4d_graviton_bootstrap/",
            "presentations/",
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    protected_diff = [line for line in git_proc.stdout.splitlines() if line.strip()]
    assert not protected_diff, f"Protected paths modified: {protected_diff}"

    return {
        "all_4_jsons_zero_nan": True,
        "rejected_model_inf_paths": all_inf_paths,
        "unitA1": {
            "W_tr5_err": w_tr5_err,
            "max_tail_Ce_rel_err": max_tail_ce,
            "max_tail_Co_rel_err": max_tail_co,
            "multiline_Co_max_rel_diff": cross_co_diff,
        },
        "prongA": {
            "FullDegen_AllowN1_VS_minus_EH_in_max": float(fg_allow_vs["in_max_rel"]),
            "FullDegen_AllowN1_VS_minus_EH_oos_bnd": float(fg_allow_vs["oos_bnd_rel"]),
            "SpinCap_NoN1_VS_minus_EH_dual_LB": float(sc_non1_vs["exact_dual_Linf_LB"]),
            "NEG_DoublePole_n2_dual_LBs": dp_lbs,
        },
        "prongB1": {
            "zero_physical_sheet_poles": True,
            "VS_plus_5.0_H3_pass_count": vs_h3_pass,
            "Coon_q085_pass_count": coon_pass,
            "Curved_n085_pass_count": curved_pass,
        },
        "prongB2": {
            "bosonic_rank1_err": bos_err,
            "survivor_models_pass": n_pass_models,
            "obstructed_models_fail": n_obstr_fail,
            "het_massive_gS24_max_cg": het_max_cg,
        },
        "pdf_fonts": pdf_audits,
        "protected_paths_diff_empty": True,
        "elapsed_sec": round(time.time() - t0, 3),
    }


# ---------------------------------------------------------------------------
# Part (b): 110-digit coupled 2x2 (|hh>, |h sigma_1>) Gram extension n=2..12
# ---------------------------------------------------------------------------


def run_coupled_2x2_gram_extension(n_max: int = 12, dps: int = 110) -> Dict[str, Any]:
    """Extend exact 110-digit coupled 2x2 Gram matrix & S_{2,4}/H_3^{(2)} windows through n=12."""
    t0 = time.time()
    with mp.workdps(dps):
        n_gj = c5.load_gj_cache_disk(dps)
        tbl = c5.compute_vs_2x2_gram_table_mp(n_max=n_max, dps=dps)

        def _s24_res(n: int, t: mp.mpf) -> mp.mpf:
            return (mp.mpf(n) ** 4) * c5.res_Skm_fast(n, t, 2, 2)

        def _h3_res(n: int, t: mp.mpf) -> mp.mpf:
            return (mp.mpf(n) ** 4) * c5.res_H_gam_fast(n, t, "3", m=2)

        deforms = {
            "S_2_4": {
                n: dict(c5.project_channel_mp(lambda tv, nn=n: _s24_res(nn, tv), mp.mpf(n), 2 * n + 2, "D4_s", dps=dps))
                for n in range(2, n_max + 1)
            },
            "H_3_m2": {
                n: dict(c5.project_channel_mp(lambda tv, nn=n: _h3_res(nn, tv), mp.mpf(n), 2 * n + 2, "D4_s", dps=dps))
                for n in range(2, n_max + 1)
            },
        }

        state: Dict[str, Dict[str, Tuple[mp.mpf, mp.mpf]]] = {
            df_name: {
                "uncoupled_allJ": (-mp.mpf("1e99"), mp.mpf("1e99")),
                "uncoupled_Jge2": (-mp.mpf("1e99"), mp.mpf("1e99")),
                "coupled_2x2_Jge2": (-mp.mpf("1e99"), mp.mpf("1e99")),
                "joint_allJ_2x2": (-mp.mpf("1e99"), mp.mpf("1e99")),
            }
            for df_name in deforms
        }

        def _upd(win: Tuple[mp.mpf, mp.mpf], num_pos: mp.mpf, dv: mp.mpf) -> Tuple[mp.mpf, mp.mpf]:
            lo, hi = win
            if abs(dv) <= mp.mpf("1e-50"):
                return lo, hi
            bound = -num_pos / dv
            if dv > 0:
                return max(lo, bound), hi
            return lo, min(hi, bound)

        levels: List[Dict[str, Any]] = []
        for n in range(2, n_max + 1):
            rows_n = [r for r in tbl if r["n"] == n]
            lead_row = next(r for r in rows_n if r["is_leading_regge"])
            sub_rows = [r for r in rows_n if not r["is_leading_regge"]]
            sub_jge2 = [r for r in sub_rows if r["J"] >= 2]

            min_sub_lmin_rel = min(float(r["lmin_rel"]) for r in sub_rows)
            min_sub_jge2_det_rel = min((float(r["det_rel"]) for r in sub_jge2), default=1.0)
            lead_lmin_abs = abs(float(lead_row["lmin_rel"]))
            lead_det_abs = abs(float(lead_row["det_rel"]))
            assert lead_lmin_abs < 1e-100, f"Leading Regge not rank-1 at n={n}: {lead_lmin_abs}"

            lvl_entry: Dict[str, Any] = {
                "n": n,
                "J_lead": int(lead_row["J"]),
                "leading_regge_G11": float(lead_row["G11"]),
                "leading_regge_G12": float(lead_row["G12"]),
                "leading_regge_G22": float(lead_row["G22"]),
                "leading_regge_abs_lmin_rel": lead_lmin_abs,
                "leading_regge_abs_det_rel": lead_det_abs,
                "subleading_min_lmin_rel": min_sub_lmin_rel,
                "subleading_jge2_min_det_rel": min_sub_jge2_det_rel,
                "windows": {},
            }

            for df_name, df_tab in deforms.items():
                lead_dv = abs(float(df_tab[n].get(lead_row["J"], mp.mpf(0))))
                assert lead_dv < 1e-100, f"Expected vanishing {df_name} on leading Regge n={n}"
                st = state[df_name]
                for r in rows_n:
                    J = int(r["J"])
                    dv = df_tab[n].get(J, mp.mpf(0))
                    G11, G22, det = r["G11"], r["G22"], r["det"]
                    st["uncoupled_allJ"] = _upd(st["uncoupled_allJ"], G11, dv)
                    if J >= 2:
                        st["uncoupled_Jge2"] = _upd(st["uncoupled_Jge2"], G11, dv)
                        if G22 > mp.mpf("1e-50") and not r["is_leading_regge"]:
                            st["coupled_2x2_Jge2"] = _upd(st["coupled_2x2_Jge2"], det / G22, dv)
                    if J == 0 or (G22 <= mp.mpf("1e-50")):
                        st["joint_allJ_2x2"] = _upd(st["joint_allJ_2x2"], G11, dv)
                    elif not r["is_leading_regge"]:
                        st["joint_allJ_2x2"] = _upd(st["joint_allJ_2x2"], det / G22, dv)

                def _fmt(w: Tuple[mp.mpf, mp.mpf]) -> List[float | None]:
                    lo_f = None if abs(w[0]) > mp.mpf("1e50") else float(w[0])
                    hi_f = None if abs(w[1]) > mp.mpf("1e50") else float(w[1])
                    return [lo_f, hi_f]

                lvl_entry["windows"][df_name] = {
                    "leading_regge_abs_dv": lead_dv,
                    "uncoupled_allJ": _fmt(st["uncoupled_allJ"]),
                    "uncoupled_Jge2": _fmt(st["uncoupled_Jge2"]),
                    "coupled_2x2_Jge2": _fmt(st["coupled_2x2_Jge2"]),
                    "joint_allJ_2x2": _fmt(st["joint_allJ_2x2"]),
                }
            levels.append(lvl_entry)

    # Verify Rank-1 negative controls matching Lean Theorems 1 & 2 via prongB2 helpers at n=1..2
    m20 = pb2.compute_4d_helicity_split_windows(n_max=4, dps=80)
    ctrl_models = m20["coupled_2x2_models_audit"]
    neg_a3 = ctrl_models["VS_plus_nonzero_a3_0.01_OBSTRUCTED"]
    neg_gs24 = ctrl_models["VS_plus_gS24_a3_0_OBSTRUCTED"]
    assert (not neg_a3["pass_full_2x2_psd"]) and neg_a3["first_fail_n"] == 1
    assert (not neg_gs24["pass_full_2x2_psd"]) and neg_gs24["first_fail_n"] == 2

    return {
        "n_max": n_max,
        "dps": dps,
        "gj_cache_tables_loaded": n_gj,
        "n_gram_blocks_n2_to_n12": len(tbl),
        "levels": levels,
        "final_n12_windows": levels[-1]["windows"],
        "rank1_negative_controls": {
            "VS_plus_nonzero_a3_0.01": {
                "pass_full_2x2_psd": bool(neg_a3["pass_full_2x2_psd"]),
                "first_fail_n": int(neg_a3["first_fail_n"]),
                "min_2x2_det_rel": float(neg_a3["min_2x2_det_rel"]),
            },
            "VS_plus_gS24_a3_0": {
                "pass_full_2x2_psd": bool(neg_gs24["pass_full_2x2_psd"]),
                "first_fail_n": int(neg_gs24["first_fail_n"]),
                "min_2x2_det_rel": float(neg_gs24["min_2x2_det_rel"]),
            },
        },
        "elapsed_sec": round(time.time() - t0, 3),
    }


# ---------------------------------------------------------------------------
# Part (c): 80-digit non-10D 4D helicity-split extension (n_max = 20 vs 28)
# ---------------------------------------------------------------------------


def run_helicity_split_n28_extension() -> Dict[str, Any]:
    """Extend 80-digit coupled 3-helicity (f, g, h) 2x2 PSD checks from n_max=20 to n_max=28."""
    t0 = time.time()
    r20 = pb2.compute_4d_helicity_split_windows(n_max=20, dps=80)
    r28 = pb2.compute_4d_helicity_split_windows(n_max=28, dps=80)

    comparison: Dict[str, Any] = {}
    for mname, v20 in r20["coupled_2x2_models_audit"].items():
        v28 = r28["coupled_2x2_models_audit"][mname]
        comparison[mname] = {
            "pass_n20": bool(v20["pass_full_2x2_psd"]),
            "pass_n28": bool(v28["pass_full_2x2_psd"]),
            "first_fail_n_20": v20["first_fail_n"],
            "first_fail_n_28": v28["first_fail_n"],
            "min_2x2_det_rel_20": float(v20["min_2x2_det_rel"]),
            "min_2x2_det_rel_28": float(v28["min_2x2_det_rel"]),
            "min_rho_0p_28": float(v28["min_rho_0p"]),
            "min_rho_0m_28": float(v28["min_rho_0m"]),
            "min_rho_4p_28": float(v28["min_rho_4p"]),
            "min_rho_4m_28": float(v28["min_rho_4m"]),
            "EFT_g0": float(v28["EFT_g0"]),
            "EFT_a3": float(v28["EFT_a3"]),
            "EFT_f0": float(v28["EFT_f0"]),
            "inside_Attack1_std": bool(v28["inside_Attack1_std"]),
        }

    return {
        "n_max_baseline": 20,
        "n_max_extended": 28,
        "J_max_extended": 2 * 28 + 4,
        "dps": 80,
        "parity_split_n20": r20["parity_split_allplus_windows"],
        "parity_split_n28": r28["parity_split_allplus_windows"],
        "het_massive_gS24_max_abs_cg_n20": float(r20["heterotic_massive_single_minus_gS24_max_abs_cg"]),
        "het_massive_gS24_max_abs_cg_n28": float(r28["heterotic_massive_single_minus_gS24_max_abs_cg"]),
        "models_comparison": comparison,
        "elapsed_sec": round(time.time() - t0, 3),
    }


# ---------------------------------------------------------------------------
# Part (d): Level-3 (n_exact=3) global Cauchy + (3,1),(3,2),(3,3) double poles
# ---------------------------------------------------------------------------


def _build_and_solve_cauchy_regime(
    regime: str,
    n_exact: int,
    n_max_cauchy: int,
    families: Sequence[str],
) -> Dict[str, Any]:
    """Run basis-independent S_2xS_3 Cauchy + level-1..n_exact residue & double-pole system."""
    t0 = time.time()
    X0 = (-0.2713, -0.2071, -0.3137, -0.1683, -0.2491)
    lines = ("L12", "L23", "L34", "L45", "L51")
    h_step = -0.1731
    train_pairs = [(0, 2), (0, 1), (1, 2), (0, 3), (2, 4), (1, 4), (3, 4)]
    oos_pairs = [(0, 4), (1, 3), (2, 3)]

    mod = pa.GlobalPartialFractionCauchyModel(regime, n_exact=n_exact, n_max_cauchy=n_max_cauchy)
    n_e, n_o = mod.n_even, mod.n_odd
    n_tot = n_e + n_o + 1 + 1 + 5 + len(train_pairs)
    idx_ce0 = n_e + n_o
    idx_co0 = idx_ce0 + 1
    idx_co_h = {k: idx_co0 + 1 + k for k in range(5)}
    idx_co_hh = {pair: idx_co0 + 6 + pi for pi, pair in enumerate(train_pairs)}

    def ce_2hop(ka: int, Sas: List[float], kb: int, Sbs: List[float]) -> np.ndarray:
        n = len(Sas)
        R = np.zeros((n, n_tot))
        R[:, idx_ce0] = 1.0
        R[:, :n_e] = mod.cauchy_step_even_batch(lines[ka], [X0] * n, [X0[ka]] * n, Sas)
        Ys = [tuple(X0[i] if i != ka else Sa for i in range(5)) for Sa in Sas]
        R[:, :n_e] += mod.cauchy_step_even_batch(lines[kb], Ys, [X0[kb]] * n, Sbs)
        return R

    def co_1hop(k: int, Sv: List[float]) -> np.ndarray:
        n = len(Sv)
        S0, Sh = X0[k], X0[k] + h_step
        R = np.zeros((n, n_tot))
        sv = np.array(Sv)
        R[:, idx_co0] = (sv - Sh) / (S0 - Sh)
        R[:, idx_co_h[k]] = (sv - S0) / (Sh - S0)
        R[:, n_e : n_e + n_o] = mod.cauchy_step_odd_batch(lines[k], [X0] * n, [S0] * n, [Sh] * n, Sv)
        return R

    def co_2hop(ka: int, Sas: List[float], kb: int, Sbs: List[float]) -> np.ndarray:
        n = len(Sas)
        pk = (min(ka, kb), max(ka, kb))
        S0a, Sha = X0[ka], X0[ka] + h_step
        S0b, Shb = X0[kb], X0[kb] + h_step
        Ra0 = co_1hop(ka, Sas)
        Yhb = tuple(X0[i] if i != kb else Shb for i in range(5))
        Rah = np.zeros((n, n_tot))
        sa, sb = np.array(Sas), np.array(Sbs)
        Rah[:, idx_co_h[kb]] = (sa - Sha) / (S0a - Sha)
        Rah[:, idx_co_hh[pk]] = (sa - S0a) / (Sha - S0a)
        Rah[:, n_e : n_e + n_o] = mod.cauchy_step_odd_batch(lines[ka], [Yhb] * n, [S0a] * n, [Sha] * n, Sas)
        Yas = [tuple(X0[i] if i != ka else Sa for i in range(5)) for Sa in Sas]
        R = ((sb - Shb) / (S0b - Shb))[:, None] * Ra0 + ((sb - S0b) / (Shb - S0b))[:, None] * Rah
        R[:, n_e : n_e + n_o] += mod.cauchy_step_odd_batch(lines[kb], Yas, [S0b] * n, [Shb] * n, Sbs)
        return R

    # 1. Multi-line Cauchy crossing
    cross_list, oos_cross_list = [], []
    for ka, kb in train_pairs:
        Sas, Sbs = [], []
        for da in [-0.213, -0.137, -0.059, 0.063, 0.141, 0.219]:
            Ya = tuple(X0[i] if i != ka else X0[ka] + da for i in range(5))
            if not pa.line_poles_safe(lines[kb], Ya, 0.03):
                continue
            for db in [-0.207, -0.129, -0.053, 0.071, 0.149, 0.223]:
                Yb = tuple(X0[i] if i != kb else X0[kb] + db for i in range(5))
                if not pa.line_poles_safe(lines[ka], Yb, 0.03):
                    continue
                Z = list(X0)
                Z[ka] = X0[ka] + da
                Z[kb] = X0[kb] + db
                if any(v > 0.72 for v in pa.all_s10_from_cyclic(*Z).values()):
                    continue
                Sas.append(Z[ka])
                Sbs.append(Z[kb])
        if Sas:
            cross_list.append(ce_2hop(ka, Sas, kb, Sbs) - ce_2hop(kb, Sbs, ka, Sas))
            cross_list.append(co_2hop(ka, Sas, kb, Sbs) - co_2hop(kb, Sbs, ka, Sas))
    A_cross = np.vstack(cross_list)

    for ka, kb in oos_pairs:
        Sas, Sbs = [], []
        for da, db in [(-0.151, 0.117), (0.113, -0.131), (-0.097, -0.143), (0.147, 0.109)]:
            Ya = tuple(X0[i] if i != ka else X0[ka] + da for i in range(5))
            Yb = tuple(X0[i] if i != kb else X0[kb] + db for i in range(5))
            if pa.line_poles_safe(lines[kb], Ya, 0.03) and pa.line_poles_safe(lines[ka], Yb, 0.03):
                Sas.append(X0[ka] + da)
                Sbs.append(X0[kb] + db)
        if Sas:
            oos_cross_list.append(ce_2hop(ka, Sas, kb, Sbs) - ce_2hop(kb, Sbs, ka, Sas))
    A_oos_cross = np.vstack(oos_cross_list)

    # 2. Massless boundary factorization
    bnd_rows, bnd_meta, oos_bnd_rows, oos_bnd_meta = [], [], [], []
    for ka, kb in train_pairs:
        Sas_t, Sbs_t, t5_t, meta_t = [], [], [], []
        Sas_o, Sbs_o, t5_o, meta_o = [], [], [], []
        for idx_d, da in enumerate([-0.197, -0.143, -0.091, -0.037, 0.041, 0.089, 0.137, 0.183, -0.167, 0.113]):
            Sa = X0[ka] + da
            Y = tuple(X0[i] if i != ka else Sa for i in range(5))
            if not pa.line_poles_safe(lines[kb], Y, 0.03):
                continue
            _, pspec = pa.cyclic_line_spec_f(lines[kb], Y)
            for a, b, _sgn, sh in pspec:
                if (a, b) == (0, 1):
                    continue
                cyc = list(Y)
                cyc[kb] = sh
                sm = pa.all_s10_from_cyclic(*cyc)
                if any(v > 0.72 for v in sm.values()):
                    continue
                t5h = float(pa.tr5_hol_exact(sm, a, b))
                if abs(t5h) < 1e-3:
                    continue
                rem = [u for u in range(5) if u not in (a, b)]
                s4, t4 = sm[(rem[0], rem[1])], sm[(rem[1], rem[2])]
                if min(abs(s4), abs(t4), abs(s4 + t4)) < 0.03:
                    continue
                if idx_d >= 8:
                    Sas_o.append(Sa)
                    Sbs_o.append(sh)
                    t5_o.append(t5h)
                    meta_o.append((a, b, s4, t4))
                else:
                    Sas_t.append(Sa)
                    Sbs_t.append(sh)
                    t5_t.append(t5h)
                    meta_t.append((a, b, s4, t4))
        if Sas_t:
            bnd_rows.append(ce_2hop(ka, Sas_t, kb, Sbs_t) - co_2hop(ka, Sas_t, kb, Sbs_t) / np.array(t5_t)[:, None])
            bnd_meta.extend(meta_t)
        if Sas_o:
            oos_bnd_rows.append(ce_2hop(ka, Sas_o, kb, Sbs_o) - co_2hop(ka, Sas_o, kb, Sbs_o) / np.array(t5_o)[:, None])
            oos_bnd_meta.extend(meta_o)
    A_bnd = np.vstack(bnd_rows)
    A_oos_bnd = np.vstack(oos_bnd_rows)

    # 3. Massive residue factorization across n = 1..n_exact
    res_rows, res_meta = [], []
    rng_r = np.random.default_rng(777)
    for n in range(1, n_exact + 1):
        for orb_tag in ("O_mm", "O_pp", "O_mp_a", "O_mp_b"):
            sms, t5s, metas = [], [], []
            n_want = 95 if orb_tag.startswith("O_mp") else 75
            for _ in range(n_want * 4):
                if orb_tag == "O_mm":
                    sm = pa.all_s10_from_cyclic(
                        float(n), rng_r.uniform(-0.42, -0.07), 0.0, rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07)
                    )
                    ab_ch, ij_b, pref, t4 = (0, 1), (2, 3), -float(n) * sm[(0, 4)] * sm[(1, 4)], sm[(0, 4)]
                elif orb_tag == "O_pp":
                    sm = pa.all_s10_from_cyclic(
                        rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07), float(n), rng_r.uniform(-0.42, -0.07), 0.0
                    )
                    ab_ch, ij_b, pref, t4 = (2, 3), (0, 4), -float(n) * sm[(1, 2)] * sm[(1, 3)], sm[(1, 2)]
                elif orb_tag == "O_mp_a":
                    s23, s34, s51 = rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07)
                    sm = pa.all_s10_from_cyclic(-s23 - float(n), s23, s34, 0.0, s51)
                    ab_ch, ij_b, pref, t4 = (0, 2), (3, 4), -float(n) * sm[(0, 1)] * sm[(1, 2)], sm[(0, 1)]
                else:
                    s23, s45, s51 = rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07), rng_r.uniform(-0.42, -0.07)
                    sm = pa.all_s10_from_cyclic(s45 - s23 - float(n), s23, s51 - s23, s45, s51)
                    ab_ch, ij_b, pref, t4 = (0, 2), (1, 3), -float(n) * sm[(0, 4)] * sm[(2, 4)], sm[(0, 4)]
                rem = [k for k in range(5) if k not in ab_ch]
                if any(
                    abs(sm[(rem[i], rem[j])] - round(sm[(rem[i], rem[j])])) < 0.05 and round(sm[(rem[i], rem[j])]) >= 1
                    for i in range(3)
                    for j in range(i + 1, 3)
                ):
                    continue
                t5h = float(pa.tr5_hol_exact(sm, ij_b[0], ij_b[1]))
                if abs(t5h) < 1e-3:
                    continue
                sms.append(sm)
                t5s.append(t5h)
                metas.append((n, pref, t4))
                if len(sms) >= n_want:
                    break
            Me, Mo = mod.eval_res_batch_channel(sms, ab_ch[0], ab_ch[1], n)
            R = np.zeros((len(sms), n_tot))
            R[:, :n_e] = Me
            R[:, n_e : n_e + n_o] = -Mo / np.array(t5s)[:, None]
            res_rows.append(R)
            res_meta.extend(metas)
    A_res = np.vstack(res_rows)

    # 4. Double-pole crossing across level-1..n_exact pairs
    dp_pairs = [(1, 1), (2, 1), (2, 2)]
    if n_exact >= 3:
        dp_pairs.extend([(3, 1), (3, 2), (3, 3)])
    dp_rows: List[np.ndarray] = []
    dp_is_l3: List[bool] = []
    eps_dp = 1e-6
    n_dp_pts = 30
    rng_dp = np.random.default_rng(999)
    for n_p, m_p in dp_pairs:
        l3_flag = (n_p == 3 or m_p == 3)
        for dp_orb in ("I", "II", "III"):
            sms_ab_p, sms_ab_m, sms_cd_p, sms_cd_m = [], [], [], []
            for _ in range(n_dp_pts):
                a1, a2, a3 = rng_dp.uniform(-0.38, 0.28), rng_dp.uniform(-0.38, 0.28), rng_dp.uniform(-0.38, 0.28)
                if dp_orb == "I":
                    ab, cd = (0, 1), (2, 3)
                    sms_ab_p.append(pa.all_s10_from_cyclic(float(n_p), a1, float(m_p) + eps_dp, a2, a3))
                    sms_ab_m.append(pa.all_s10_from_cyclic(float(n_p), a1, float(m_p) - eps_dp, a2, a3))
                    sms_cd_p.append(pa.all_s10_from_cyclic(float(n_p) + eps_dp, a1, float(m_p), a2, a3))
                    sms_cd_m.append(pa.all_s10_from_cyclic(float(n_p) - eps_dp, a1, float(m_p), a2, a3))
                elif dp_orb == "II":
                    ab, cd = (0, 2), (3, 4)
                    sms_ab_p.append(pa.all_s10_from_cyclic((float(m_p) + eps_dp) - a1 - float(n_p), a1, a2, float(m_p) + eps_dp, a3))
                    sms_ab_m.append(pa.all_s10_from_cyclic((float(m_p) - eps_dp) - a1 - float(n_p), a1, a2, float(m_p) - eps_dp, a3))
                    sms_cd_p.append(pa.all_s10_from_cyclic(float(m_p) - a1 - (float(n_p) + eps_dp), a1, a2, float(m_p), a3))
                    sms_cd_m.append(pa.all_s10_from_cyclic(float(m_p) - a1 - (float(n_p) - eps_dp), a1, a2, float(m_p), a3))
                else:
                    ab, cd = (0, 2), (1, 3)
                    sms_ab_p.append(pa.all_s10_from_cyclic(a2 - a1 - float(n_p), a1, a3 - a1 - (float(m_p) + eps_dp), a2, a3))
                    sms_ab_m.append(pa.all_s10_from_cyclic(a2 - a1 - float(n_p), a1, a3 - a1 - (float(m_p) - eps_dp), a2, a3))
                    sms_cd_p.append(pa.all_s10_from_cyclic(a2 - a1 - (float(n_p) + eps_dp), a1, a3 - a1 - float(m_p), a2, a3))
                    sms_cd_m.append(pa.all_s10_from_cyclic(a2 - a1 - (float(n_p) - eps_dp), a1, a3 - a1 - float(m_p), a2, a3))
            e1p, o1p = mod.eval_res_batch_channel(sms_ab_p, ab[0], ab[1], n_p)
            e1m, o1m = mod.eval_res_batch_channel(sms_ab_m, ab[0], ab[1], n_p)
            e2p, o2p = mod.eval_res_batch_channel(sms_cd_p, cd[0], cd[1], m_p)
            e2m, o2m = mod.eval_res_batch_channel(sms_cd_m, cd[0], cd[1], m_p)
            Re = np.zeros((n_dp_pts, n_tot))
            Re[:, :n_e] = eps_dp * ((e1p - e1m) - (e2p - e2m)) / 2.0
            Ro = np.zeros((n_dp_pts, n_tot))
            Ro[:, n_e : n_e + n_o] = eps_dp * ((o1p - o1m) - (o2p - o2m)) / 2.0
            dp_rows.extend([Re, Ro])
            dp_is_l3.extend([l3_flag] * (2 * n_dp_pts))
    A_dp = np.vstack(dp_rows)
    dp_l3_mask = np.array(dp_is_l3, dtype=bool)

    fam_out: Dict[str, Any] = {}
    for fam in families:
        b_bnd = np.array([pa.eval_4pt_target_stu_dF(fam, s4, t4) for (_, _, s4, t4) in bnd_meta])
        b_res = np.array([pref * pa.eval_4pt_target_res_n(fam, n, t4) for (n, pref, t4) in res_meta])
        b_oos = np.array([pa.eval_4pt_target_stu_dF(fam, s4, t4) for (_, _, s4, t4) in oos_bnd_meta])

        s_bnd = max(1e-12, float(np.max(np.abs(b_bnd))))
        s_res = max(1e-12, float(np.max(np.abs(b_res))))
        Aw = np.vstack([A_bnd / s_bnd, A_res / s_res, A_cross / s_bnd, A_dp / s_res])
        bw = np.concatenate([b_bnd / s_bnd, b_res / s_res, np.zeros(len(A_cross)), np.zeros(len(A_dp))])
        theta, *_ = np.linalg.lstsq(Aw, bw, rcond=1e-11)

        eb = float(np.max(np.abs(A_bnd @ theta - b_bnd)) / s_bnd)
        er = float(np.max(np.abs(A_res @ theta - b_res)) / s_res)
        ec = float(np.max(np.abs(A_cross @ theta)) / s_bnd)
        dp_resid = np.abs(A_dp @ theta) / s_res
        ed = float(np.max(dp_resid))
        ed_l3 = float(np.max(dp_resid[dp_l3_mask])) if np.any(dp_l3_mask) else 0.0
        eo_b = float(np.max(np.abs(A_oos_bnd @ theta - b_oos)) / max(1e-12, float(np.max(np.abs(b_oos)))))
        eo_c = float(np.max(np.abs(A_oos_cross @ theta)) / s_bnd)
        r = bw - Aw @ theta
        dual_orth = float(np.max(np.abs(Aw.T @ r)) / max(1e-30, float(np.linalg.norm(r))))
        dual_lb = float(abs(np.dot(r, bw)) / max(1e-30, float(np.sum(np.abs(r)))))
        fam_out[fam] = {
            "max_abs_theta": float(np.max(np.abs(theta))),
            "in_bnd_rel": eb,
            "in_res_rel": er,
            "in_crs_rel": ec,
            "in_dp_rel": ed,
            "in_dp_level3_rel": ed_l3,
            "in_max_rel": max(eb, er, ec, ed),
            "oos_bnd_rel": eo_b,
            "oos_crs_rel": eo_c,
            "exact_dual_Linf_LB": dual_lb,
            "dual_orthogonality_err": dual_orth,
        }

    n_rows = int(len(A_bnd) + len(A_res) + len(A_cross) + len(A_dp))
    return {
        "regime": regime,
        "n_exact": n_exact,
        "n_max_cauchy": n_max_cauchy,
        "n_cols": n_tot,
        "n_even": n_e,
        "n_odd": n_o,
        "n_rows": n_rows,
        "overdetermination_ratio": round(n_rows / n_tot, 2),
        "dp_pairs": [list(p) for p in dp_pairs],
        "families": fam_out,
        "elapsed_sec": round(time.time() - t0, 2),
    }


def run_level3_cauchy_suite() -> Dict[str, Any]:
    """Run Level-3 (n_exact=3) global Cauchy + double-pole audit vs Level-2 baseline."""
    t0 = time.time()
    families = ["VS_minus_EH", "S_2_4", "H_3_m2", "NEG_DoublePole_n2", "NEG_Spin2_n2_viol"]
    runs = {}
    for regime, nex in [
        ("SpinCap_NoN1", 2),
        ("SpinCap_NoN1", 3),
        ("SpinCap_AllowN1", 3),
        ("FullDegen_NoN1", 3),
    ]:
        key = f"{regime}_nExact{nex}"
        print(f"  [Level-3 Cauchy] Solving {key}...", flush=True)
        runs[key] = _build_and_solve_cauchy_regime(regime, nex, 28, families)
    return {"families": families, "runs": runs, "elapsed_sec": round(time.time() - t0, 2)}


# ---------------------------------------------------------------------------
# Combined verification entrypoint
# ---------------------------------------------------------------------------


def verify_lean_theorems() -> Dict[str, Any]:
    """Compile both repo & artifact copies of wave7a_nonstring_theorems.lean cleanly."""
    repo_lean = WAVE7A_DIR / "wave7a_nonstring_theorems.lean"
    art_lean = get_out_dir() / "wave7a_nonstring_theorems.lean"
    art_lean.parent.mkdir(parents=True, exist_ok=True)
    if not art_lean.exists() or art_lean.read_text(encoding="utf-8") != repo_lean.read_text(encoding="utf-8"):
        art_lean.write_text(repo_lean.read_text(encoding="utf-8"), encoding="utf-8")

    outputs: Dict[str, Any] = {}
    expected_theorems = [
        "Wave7A.rank1_zero_diag_forces_zero_offdiag",
        "Wave7A.rank1_gram_perturbation_identity_and_lock",
        "Wave7A.fwc_elastic_width_wall",
        "Wave7A.second_sheet_ghost_persistence",
        "Wave7A.regime2_gram_discriminant_bound",
        "Wave7A.helicity_split_2x2_psd",
    ]
    for label, path in [("repo", repo_lean), ("artifact", art_lean)]:
        proc = subprocess.run(
            [str(LEAN_BIN), str(path)],
            capture_output=True,
            text=True,
            check=True,
        )
        combined = proc.stdout + "\n" + proc.stderr
        assert "warning:" not in combined.lower() and "sorry" not in combined.lower()
        for thm in expected_theorems:
            assert thm in combined, f"Missing theorem output {thm} in {path}"
        outputs[label] = {
            "path": str(path),
            "exit_code": proc.returncode,
            "theorems_verified": len(expected_theorems),
            "warnings": 0,
            "sorry_count": 0,
        }
    return outputs


def run_all() -> Dict[str, Any]:
    out_dir = get_out_dir()
    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    print("[Wave 7A] Verifying Lean 4.36.0 pure-Init theorems...", flush=True)
    lean_res = verify_lean_theorems()

    print("[Wave 7A - (a)] Read-only Moonshot 2 verification (4 JSONs + 4 Arial PDFs)...", flush=True)
    m2_audit = verify_moonshot2_read_only()

    print("[Wave 7A - (b)] Running 110-digit coupled 2x2 Gram extension (n=2..12)...", flush=True)
    gram_ext = run_coupled_2x2_gram_extension(n_max=12, dps=110)

    print("[Wave 7A - (c)] Running 80-digit non-10D helicity-split extension (n=1..28)...", flush=True)
    hel_ext = run_helicity_split_n28_extension()

    print("[Wave 7A - (d)] Running Level-3 (n_exact=3) multi-line Cauchy + double-pole audit...", flush=True)
    l3_cauchy = run_level3_cauchy_suite()

    payload = {
        "wave": "Wave 7A: Non-String 4D Graviton Last Verdict — Audit, 110-Digit n=12, 80-Digit n=28, and Level-3 Cauchy",
        "lean_verification": lean_res,
        "moonshot2_readonly_audit": m2_audit,
        "coupled_2x2_gram_n12": gram_ext,
        "helicity_split_n28": hel_ext,
        "level3_cauchy_bootstrap": l3_cauchy,
        "total_elapsed_sec": round(time.time() - t0, 2),
    }
    assert_all_finite_and_clean(payload)
    out_path = out_dir / "results_wave7a_nonstring_verdict.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"=== Wave 7A Complete ({payload['total_elapsed_sec']}s) -> {out_path} ===", flush=True)
    return payload


if __name__ == "__main__":
    run_all()
