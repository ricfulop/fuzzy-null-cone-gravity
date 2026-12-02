#!/usr/bin/env python3
"""Offline CPU verification suite for Wave 9 Wall 2 (Fermionic & Worldline NT CLM)."""

from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import torch

from wave9_wall2_clm_sweep import (
    build_dual_trust_audit,
    build_holomorphic_fermion_matrix,
    eval_worldline_action,
    exact_free_worldline_chain,
    ferm_action_and_drift,
    global_gauge_cool_worldline,
    make_fermion_tensors,
    run_worldline_clm_core,
    suN_noise_matrices,
)

REPO_DIR = Path(__file__).resolve().parent
SCRATCH_DIR = Path(
    "/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave9-wall2-fermionic-worldline-clm-2026-12-01"
)
LEAN_TOOLCHAIN_BIN = Path(
    "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
LEAN_BIN = Path("/Users/ricfulop/.elan/bin/lean")
PDFFONTS_BIN = Path("/opt/homebrew/bin/pdffonts")


def _reject_nonfinite(token: str) -> Any:
    raise ValueError(f"Non-finite JSON constant encountered: {token}")


def _assert_all_finite(obj: Any, path: str = "root") -> None:
    if isinstance(obj, float):
        assert math.isfinite(obj), f"Non-finite float at {path}: {obj}"
    elif isinstance(obj, dict):
        for k, v in obj.items():
            _assert_all_finite(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            _assert_all_finite(v, f"{path}[{idx}]")


def _load_strict_json(path: Path) -> dict[str, Any]:
    raw = path.read_text(encoding="utf-8")
    data = json.loads(raw, parse_constant=_reject_nonfinite)
    _assert_all_finite(data, path.name)
    return data


@pytest.fixture
def float64_guard():
    prev = torch.get_default_dtype()
    torch.set_default_dtype(torch.float64)
    try:
        yield
    finally:
        torch.set_default_dtype(prev)


def test_no_banned_token_anywhere() -> None:
    banned = ("o" + "r" + "x").lower()
    exts = {".py", ".json", ".lean", ".md", ".tsv", ".svg"}
    for base in (REPO_DIR, SCRATCH_DIR):
        if not base.exists():
            continue
        for p in base.rglob("*"):
            if p.is_file() and p.suffix.lower() in exts:
                text = p.read_text(encoding="utf-8", errors="replace").lower()
                assert banned not in text, f"Forbidden 3-letter token found in {p}"


def test_holomorphic_fermion_fd_gauge_and_symmetries(float64_guard) -> None:
    device = torch.device("cpu")
    torch.manual_seed(20261202)
    for D in (4, 6, 10):
        N = 3
        d_su = N * N - 1
        cf = 0.5 if D == 10 else 1.0
        for contour in ("euc", "nt"):
            ft = make_fermion_tensors(D, N, eps=0.60, ferm_contour=contour, device=device)
            X = 0.35 * (suN_noise_matrices(2, D, N, device) + 0.4j * suN_noise_matrices(2, D, N, device))
            S0, F0, M0, _ = ferm_action_and_drift(X, ft, mf=0.35, cf=cf, need_action=True)

            h = 2e-6 * (1.0 + 0.5j)
            max_fd = 0.0
            for mu in (0, 1, D - 1):
                for c_i in (0, d_su - 1):
                    Xp = X.clone()
                    Xp[0, mu] += h * ft["T_t"][c_i]
                    Xm = X.clone()
                    Xm[0, mu] -= h * ft["T_t"][c_i]
                    Mp = build_holomorphic_fermion_matrix(Xp, ft, mf=0.35)
                    Mm = build_holomorphic_fermion_matrix(Xm, ft, mf=0.35)
                    sp_s, lp_s = torch.linalg.slogdet(Mp[0])
                    sm_s, lm_s = torch.linalg.slogdet(Mm[0])
                    dS = -cf * ((lp_s - lm_s) + torch.log(sp_s / sm_s))
                    fd_val = dS / (2.0 * h)
                    an_val = torch.einsum("ij,ji->", F0[0, mu], ft["T_t"][c_i])
                    max_fd = max(max_fd, float(abs((fd_val - an_val).item())))
            assert max_fd < 1e-8, f"FD error D={D} {contour}: {max_fd}"

            A_sl = 0.25 * (suN_noise_matrices(2, 1, N, device)[:, 0] + 0.3j * suN_noise_matrices(2, 1, N, device)[:, 0])
            g = torch.linalg.matrix_exp(A_sl)
            ginv = torch.linalg.matrix_exp(-A_sl)
            X_g = torch.matmul(torch.matmul(g[:, None], X), ginv[:, None])
            Sg, _, _, _ = ferm_action_and_drift(X_g, ft, mf=0.35, cf=cf, need_action=True)
            assert float(torch.max(torch.abs(Sg - S0)).item()) < 1e-10

            if D == 10:
                assert float(torch.max(torch.abs(M0 + M0.transpose(-1, -2))).item()) < 1e-12
            if D == 6:
                M_zero = build_holomorphic_fermion_matrix(X, ft, mf=0.0)[0].numpy()
                evs = np.linalg.eigvals(M_zero)
                pos = np.sort_complex(evs)
                neg = np.sort_complex(-evs)
                assert float(np.max(np.abs(pos - neg))) < 1e-11


def test_worldline_cooling_invariance_and_free_analytic(float64_guard) -> None:
    device = torch.device("cpu")
    torch.manual_seed(77)
    Xw = 0.3 * (suN_noise_matrices(2, 8 * 4, 3, device) + 0.4j * suN_noise_matrices(2, 8 * 4, 3, device)).reshape(2, 8, 4, 3, 3)
    Sw0 = eval_worldline_action(Xw, 3, 0.6, 0.5, 0.5, 1.0, g_ym=1.0)
    Xw_c = global_gauge_cool_worldline(Xw, n_steps=6)
    Swc = eval_worldline_action(Xw_c, 3, 0.6, 0.5, 0.5, 1.0, g_ym=1.0)
    assert float(torch.max(torch.abs(Swc - Sw0)).item()) < 1e-12

    ex = exact_free_worldline_chain(4, 3, 8, 0.60, 0.5, 0.5, 1.0)
    clm = run_worldline_clm_core(
        dict(tag="pytest_wl_free", D=4, N=3, Nt=8, eps=0.60, kappa0=0.5, kappas=0.5, kappa_hop=1.0, g_ym=0.0,
             dtau0=1e-3, n_cool=0, n_therm=900, n_meas=1400, meas_stride=2, B=16, seed=77),
        device_str="cpu",
    )
    assert abs(clm["holomorphic_moments"]["t0"]["re_mean"] - ex["t0_re"]) < 0.05
    assert abs(clm["holomorphic_moments"]["ts"]["re_mean"] - ex["ts_re"]) < 0.05


def test_json_artifacts_strictly_finite_and_mirrored() -> None:
    for fname in (
        "bench_gpu_timing.json",
        "wave9_wall2_calibration_results.json",
        "prong1_fermionic_clm_results.json",
        "prong2_worldline_clm_results.json",
    ):
        rp = REPO_DIR / fname
        sp = SCRATCH_DIR / fname
        assert rp.exists(), f"Missing repo artifact: {rp}"
        assert sp.exists(), f"Missing scratch mirror artifact: {sp}"
        d_repo = _load_strict_json(rp)
        d_scratch = _load_strict_json(sp)
        assert d_repo == d_scratch, f"Repo and scratch diverge for {fname}"


def _assert_trust_audit_consistent(rec: dict[str, Any], ferm_active: bool) -> None:
    assert "CLM_TRUSTED" in rec and "CLM_STATUS" in rec
    if rec.get("diverged", False):
        assert rec["CLM_TRUSTED"] is False
        assert rec["CLM_STATUS"] != "CLM_TRUSTED"
        return
    nns_ok = bool(rec["nns"]["exp_decay"] or rec["nns"]["p_drift"] > 3.0)
    nh_ok = bool(rec["N_herm"]["bounded"])
    sing_ok = True
    if ferm_active:
        fa = rec["fermion_singular_audit"]
        sing_ok = bool(fa["singular_drift_free"])
        assert sing_ok == (
            fa["sigma_min_min"] >= 1e-3
            and fa["sigma_min_p01"] >= 5e-3
            and fa["frac_sigma_min_lt_1e-3"] == 0.0
        )
    expected_trusted = bool(nns_ok and nh_ok and sing_ok)
    assert rec["CLM_TRUSTED"] is expected_trusted, f"Inconsistent trust flag in {rec['tag']}"
    if expected_trusted:
        assert rec["CLM_STATUS"] == "CLM_TRUSTED"
    else:
        assert rec["CLM_STATUS"] in (
            "CLM_UNTRUSTED_NH_RUNAWAY",
            "CLM_UNTRUSTED_SINGULAR_DRIFT",
            "CLM_UNTRUSTED_DRIFT_TAIL",
        )


def test_dual_trust_status_classification_unit() -> None:
    nh_ok = np.array([[0.1, 0.2], [0.1, 0.2]])
    nh_bad = np.array([[0.1, 0.2], [0.1, 3.0]])
    smin_ok = np.array([0.05, 0.1])
    smin_bad = np.array([0.0005, 0.1])
    ff_ok = np.array([0.1, 0.2])

    assert build_dual_trust_audit({"p_drift": 2.0, "exp_decay": False}, nh_ok, True, smin_ok, ff_ok)["CLM_STATUS"] == "CLM_UNTRUSTED_DRIFT_TAIL"
    assert build_dual_trust_audit({"p_drift": 4.5, "exp_decay": False}, nh_ok, True, smin_bad, ff_ok)["CLM_STATUS"] == "CLM_UNTRUSTED_SINGULAR_DRIFT"
    assert build_dual_trust_audit({"p_drift": 4.5, "exp_decay": False}, nh_bad, True, smin_ok, ff_ok)["CLM_STATUS"] == "CLM_UNTRUSTED_NH_RUNAWAY"
    assert build_dual_trust_audit({"p_drift": 4.5, "exp_decay": False}, nh_ok, True, smin_ok, ff_ok)["CLM_TRUSTED"] is True


def test_calibrations_and_singular_drift_negative_controls() -> None:
    cal = _load_strict_json(REPO_DIR / "wave9_wall2_calibration_results.json")
    hmc_by_tag = {r["tag"]: r for r in cal["prong1_fermion_rw_hmc"]}

    trusted_p1 = 0
    neg_ctrl_flagged = 0
    neg_ctrl_sing_false = 0
    neg_ctrl_total = 0
    for rec in cal["prong1_fermion_clm_calibrations"]:
        _assert_trust_audit_consistent(rec, ferm_active=True)
        if rec["tag"].startswith("neg_sing_"):
            neg_ctrl_total += 1
            assert rec["CLM_TRUSTED"] is False
            neg_ctrl_flagged += 1
            if not rec["fermion_singular_audit"]["singular_drift_free"]:
                neg_ctrl_sing_false += 1
        elif rec["CLM_TRUSTED"]:
            trusted_p1 += 1
            hmc = hmc_by_tag["hmc_" + rec["tag"]]
            if hmc["avg_phase"] >= 0.15 and rec["config"]["ferm_contour"] == "euc":
                for mom in ("t0", "ts", "t2"):
                    diff = abs(rec["holomorphic_moments"][mom]["re_mean"] - hmc[mom]["re_mean"])
                    comb = math.hypot(rec["holomorphic_moments"][mom]["re_se"], hmc[mom]["re_se"])
                    assert diff <= max(3.5 * comb, 0.08), f"P1 euc calibration mismatch {rec['tag']} {mom}: diff={diff}, comb={comb}"

    assert neg_ctrl_total == 12
    assert neg_ctrl_flagged == 12
    assert neg_ctrl_sing_false >= 6
    assert trusted_p1 == 15

    wl_hmc_by_tag = {r["tag"]: r for r in cal["prong2_worldline_rw_hmc"]}
    free_refs = cal["prong2_free_analytic_refs"]
    for rec in cal["prong2_worldline_clm_calibrations"]:
        _assert_trust_audit_consistent(rec, ferm_active=False)
        if "_free_" in rec["tag"]:
            ex = free_refs[f"N{rec['config']['N']}"]
            assert abs(rec["holomorphic_moments"]["t0"]["re_mean"] - ex["t0_re"]) < 0.02
            assert abs(rec["holomorphic_moments"]["ts"]["re_mean"] - ex["ts_re"]) < 0.02
        elif rec["CLM_TRUSTED"]:
            hmc = wl_hmc_by_tag["hmc_" + rec["tag"]]
            if hmc["avg_phase"] >= 0.90:
                for mom in ("t0", "ts"):
                    diff = abs(rec["holomorphic_moments"][mom]["re_mean"] - hmc[mom]["re_mean"])
                    comb = math.hypot(rec["holomorphic_moments"][mom]["re_se"], hmc[mom]["re_se"])
                    assert diff <= max(3.5 * comb, 0.04), f"WL euc mismatch {rec['tag']} {mom}: diff={diff}, comb={comb}"


def test_prong1_and_prong2_production_audits() -> None:
    p1 = _load_strict_json(REPO_DIR / "prong1_fermionic_clm_results.json")
    assert len(p1["runs"]) == 275
    n_p1_trusted = 0
    for rec in p1["runs"]:
        ferm_active = rec["config"].get("c_f", 0.0) > 0.0
        _assert_trust_audit_consistent(rec, ferm_active=ferm_active)
        if rec["CLM_TRUSTED"]:
            n_p1_trusted += 1
            assert math.isfinite(rec["spatial_inertia_herm"]["anisotropy_l1_over_lLast"])
            assert math.isfinite(rec["causality_locality"]["w_band_over_N_mean"])
            assert math.isfinite(rec["spin2_vs_spin0"]["m2_over_m0_susceptibility"])
            assert math.isfinite(rec["spin2_vs_spin0_so_Dminus1"]["m2_over_m0_susceptibility"])
    assert n_p1_trusted == 67

    p2 = _load_strict_json(REPO_DIR / "prong2_worldline_clm_results.json")
    assert len(p2["runs"]) == 120
    n_p2_trusted = 0
    for rec in p2["runs"]:
        _assert_trust_audit_consistent(rec, ferm_active=False)
        if rec["CLM_TRUSTED"]:
            n_p2_trusted += 1
            assert math.isfinite(rec["causality_locality"]["w_band_over_N_mean"])
            assert math.isfinite(rec["worldline_correlators"]["m2_over_m0_susceptibility"])
    assert n_p2_trusted == 92


def test_lean4_compiles_zero_warnings_and_standard_axioms() -> None:
    lean_file = REPO_DIR / "wall2_wave9_fermion_worldline_theorems.lean"
    assert lean_file.exists()
    content = lean_file.read_text(encoding="utf-8")
    stripped = re.sub(r"/-.*?-/", "", content, flags=re.S)
    stripped = "\n".join(line.split("--", 1)[0] for line in stripped.splitlines())
    assert not re.search(r"\bsorry\b", stripped)
    lean_exe = (
        LEAN_TOOLCHAIN_BIN
        if LEAN_TOOLCHAIN_BIN.exists()
        else (LEAN_BIN if LEAN_BIN.exists() else shutil.which("lean"))
    )
    if not lean_exe:
        pytest.skip("Lean binary not found")
    res = subprocess.run([str(lean_exe), str(lean_file)], capture_output=True, text=True, check=False)
    assert res.returncode == 0, f"Lean failed:\n{res.stdout}\n{res.stderr}"
    assert "sorryAx" not in res.stdout
    assert "warning:" not in (res.stdout + res.stderr).lower()
    allowed_axioms = {"", "propext", "Classical.choice", "Quot.sound"}
    axiom_lines = [ln for ln in res.stdout.splitlines() if "depends on axioms:" in ln]
    assert len(axiom_lines) >= 6
    for ln in axiom_lines:
        _, rhs = ln.split("depends on axioms:", 1)
        rhs = rhs.strip().strip("[]")
        used = {x.strip() for x in rhs.split(",") if x.strip()}
        assert used.issubset(allowed_axioms), f"Non-standard axioms in: {ln}"


def test_figures_exist_and_arial_only_pdfs() -> None:
    stems = (
        "fig1_fermionic_nt_clm_calibration_and_audit",
        "fig2_worldline_hopping_causality_and_spin2",
    )
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            p_repo = REPO_DIR / "figures" / f"{stem}.{ext}"
            p_scr = SCRATCH_DIR / "figures" / f"{stem}.{ext}"
            assert p_repo.exists() and p_repo.stat().st_size > 1024, f"Missing/empty figure {p_repo}"
            assert p_scr.exists() and p_scr.stat().st_size > 1024, f"Missing/empty scratch figure {p_scr}"
        if PDFFONTS_BIN.exists():
            pdf_path = REPO_DIR / "figures" / f"{stem}.pdf"
            out = subprocess.run([str(PDFFONTS_BIN), str(pdf_path)], capture_output=True, text=True, check=True).stdout
            lines = [ln for ln in out.splitlines() if ln.strip()]
            assert len(lines) >= 3, f"Unexpected pdffonts output for {pdf_path}:\n{out}"
            for font_ln in lines[2:]:
                font_name = font_ln.split()[0]
                assert "Arial" in font_name, f"Non-Arial font in {pdf_path}: {font_ln}"
