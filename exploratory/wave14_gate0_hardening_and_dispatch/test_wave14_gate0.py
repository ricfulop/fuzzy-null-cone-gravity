#!/usr/bin/env python3
"""Pytest verification suite for Wave 14 Gate 0 hardening, Lean 4 rational Farkas, and roadmap dispatch."""

from __future__ import annotations

import json
import os
import re
import subprocess
import warnings
from pathlib import Path

import mpmath as mp
import numpy as np

import dataset_loaders as dl
import export_hardened_farkas as ehf


HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
PDF_PATH = HERE / "figures" / "fig1_wave14_hardened_farkas_and_cov_audit.pdf"
PNG_PATH = HERE / "figures" / "fig1_wave14_hardened_farkas_and_cov_audit.png"
SVG_PATH = HERE / "figures" / "fig1_wave14_hardened_farkas_and_cov_audit.svg"
MAIN_COMMIT = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
QUARANTINE_WAVE12 = "c3c4dca"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)
SIDECAR_PREFIX = "sidecar" + "://"


def _negate_vec45_line(line: str) -> str:
    return re.sub(r":=\s*(-?\d+)", lambda m: f":= {-int(m.group(1))}", line)


def test_lean_hardened_farkas_compiles_clean_and_rational() -> None:
    lean_file = HERE / "wave14_farkas_certified_4d_graviton.lean"
    text = lean_file.read_text(encoding="utf-8")
    code_only = re.sub(r"--[^\n]*", "", re.sub(r"/-.*?-/", "", text, flags=re.S))

    # Verify full rational cone quantifier (forall D >= 1) is formally stated
    assert "∀ (D : Int) (x_nn : List Int) (x_psd : List Psd2Var)" in code_only
    assert "1 ≤ D →" in code_only
    assert "scale45 D (add45 b_neg1 db)" in code_only
    assert "scale45 D (add45 b_neg2 db)" in code_only
    assert "sorry" not in code_only.lower()
    assert "native_decide" not in code_only.lower()

    proc = subprocess.run(
        [str(LEAN_BIN), str(lean_file)],
        capture_output=True,
        text=True,
        env=dict(os.environ, ELAN_OFFLINE="1"),
        check=False,
    )
    out = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, f"Offline Lean compilation failed:\n{out[:2000]}"
    assert "warning:" not in out.lower(), f"Lean emitted warnings:\n{out[:1500]}"
    assert "ofReduceBool" not in out and "trustCompiler" not in out
    assert "'Wave14Farkas.neg_wrong_sign_pole_ball_infeasible' depends on axioms: [propext, Classical.choice, Quot.sound]" in proc.stdout
    assert "'Wave14Farkas.neg_outside_g0_50_ball_infeasible' depends on axioms: [propext, Classical.choice, Quot.sound]" in proc.stdout


def test_lean_mutation_rejection_negative_controls(tmp_path: Path) -> None:
    """Three live Lean 4 mutation negative controls must all be rejected by the Lean kernel."""
    orig_lines = (HERE / "wave14_farkas_certified_4d_graviton.lean").read_text(encoding="utf-8").splitlines()

    def _write_mutant(name: str, transform) -> Path:
        mut_lines = [transform(ln) for ln in orig_lines]
        p = tmp_path / f"{name}.lean"
        p.write_text("\n".join(mut_lines) + "\n", encoding="utf-8")
        return p

    m_flip_b = _write_mutant(
        "mut_flip_b_neg1",
        lambda ln: _negate_vec45_line(ln) if ln.startswith("def b_neg1 : Vec45 :=") else ln,
    )
    m_zero_ea = _write_mutant(
        "mut_zero_eA_neg1",
        lambda ln: "def eA_neg1 : Int := 0" if ln.startswith("def eA_neg1 : Int :=") else ln,
    )
    m_flip_y = _write_mutant(
        "mut_flip_y_neg1",
        lambda ln: _negate_vec45_line(ln) if ln.startswith("def y_neg1 : Vec45 :=") else ln,
    )

    env = dict(os.environ, ELAN_OFFLINE="1")
    procs = [
        (p.name, subprocess.Popen([str(LEAN_BIN), str(p)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env))
        for p in (m_flip_b, m_zero_ea, m_flip_y)
    ]
    for name, pr in procs:
        stdout, stderr = pr.communicate(timeout=180)
        assert pr.returncode != 0, f"Lean mutation control {name} unexpectedly compiled cleanly!"
        combined = stdout + "\n" + stderr
        assert "error:" in combined.lower() or "failed" in combined.lower()


def test_farkas_results_json_and_positive_vs_control() -> None:
    data = json.loads((HERE / "hardened_farkas_results.json").read_text(encoding="utf-8"))
    assert data["S_A"] == 10 ** 15
    assert data["S_Y"] == 10 ** 12
    assert data["positive_feasible_vs_control"]["status"] == "Solved"
    assert data["positive_feasible_vs_control"]["t_margin"] < -0.1
    assert data["positive_feasible_vs_control"]["primal_infeasible_certificate_exists"] is False

    for key in ("neg_wrong_sign_pole", "neg_outside_g0_50"):
        cert = data["certificates"][key]
        assert cert["eA_int"] >= 1
        assert cert["eB_int"] >= 1
        assert cert["exact_max_frac_err_A"] <= cert["eA_int"]
        assert cert["exact_max_frac_err_B"] <= cert["eB_int"]
        assert cert["min_sc_safety_over_ball"] > 1e9
        assert cert["min_psd_safety_over_ball"] > 1e9
        assert cert["rhs_headroom_over_ball"] > 1e7
        assert cert["raw_fraction_verified"]["raw_exact_b_dot_y"] < 0.0
        assert cert["raw_fraction_verified"]["raw_exact_min_nn"] > 0.0
        assert cert["raw_fraction_verified"]["raw_exact_min_psd_rel_slack"] > 0.0

    # Live check against main Attack 1 R=6 context for pos_feasible_vs control
    ctx = ehf.esr.build_context(R=6, p_max_f=0.995, mode=ehf.esr.MODE_COUPLED, n_m2=6, n_b=8, j_max_discrete=8)
    eq = ehf.esr.equilibrate_system(ctx)
    s_pos = ehf.solve_max_margin_farkas(eq, eq["v_pole_s"] + 2.0 * float(mp.zeta(3)) * eq["v_g0_s"])
    assert s_pos["status"] == "Solved"
    assert abs(s_pos["t_margin"] - data["positive_feasible_vs_control"]["t_margin"]) < 1e-8


def test_dataset_hub_all_27_sha256_and_live_loaders() -> None:
    mf = dl.load_manifest()
    assert mf["n_files"] == 27
    assert len(mf["files"]) == 27
    for key in mf["files"]:
        assert dl.verified_path(key).exists()

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for ev in ("GW150914", "GW190521", "GW190517_055101"):
            for det in ("H1", "L1"):
                d = dl.load_gwosc_strain(ev, det)
                assert len(d["strain"]) == 131072
                assert np.all(np.isfinite(d["strain"]))

        dr2 = dl.load_desi_dr2_bao()
        assert len(dr2["mean"]) == 13 and dr2["cov"].shape == (13, 13)
        np.linalg.cholesky(dr2["cov"])

        dr1 = dl.load_desi_dr1_bao()
        assert len(dr1["mean"]) == 12 and dr1["cov"].shape == (12, 12)
        np.linalg.cholesky(dr1["cov"])

        sdss = dl.load_sdss_dr12_fs8()
        assert len(sdss["mean"]) == 9 and sdss["cov"].shape == (9, 9)
        np.linalg.cholesky(sdss["cov"])

        des = dl.load_desy5_sn()
        assert len(des["MU"]) == 1829
        sys_eigs = np.linalg.eigvalsh(0.5 * (des["cov_sys"] + des["cov_sys"].T))
        assert int(np.sum(sys_eigs < 0.0)) == 832
        assert np.min(np.linalg.eigvalsh(des["cov_tot"])) > 0.0
        np.linalg.cholesky(des["cov_tot"])

        pan = dl.load_pantheon_plus_sn()
        assert len(pan["m_b_corr"]) == 1701
        assert pan["raw_max_asym"] > 1e-8
        assert np.allclose(pan["cov"], pan["cov"].T, atol=0.0, rtol=0.0)
        assert np.min(np.linalg.eigvalsh(pan["cov"])) > 0.0
        np.linalg.cholesky(pan["cov"])

        pl = dl.load_planck_pr3_spectra()
        assert pl["TT"].shape[0] == 83

        assert len(dl.load_heasarc_table("ixpe_master")) == 268
        assert len(dl.load_heasarc_table("fermi_gbm_bright")) == 500
        assert len(dl.load_heasarc_table("nicer_master_deep")) == 500

    assert caught == [], f"Unexpected loader warnings: {[str(w.message) for w in caught]}"


def test_figure_arial_only_and_docs_clean() -> None:
    for p in (PNG_PATH, PDF_PATH, SVG_PATH):
        assert p.exists() and p.stat().st_size > 1000, f"Missing or empty figure: {p}"

    proc = subprocess.run(["/opt/homebrew/bin/pdffonts", str(PDF_PATH)], capture_output=True, text=True, check=True)
    lines = proc.stdout.strip().splitlines()
    assert len(lines) >= 3, f"Unexpected pdffonts output:\n{proc.stdout}"
    font_lines = [ln for ln in lines[2:] if ln.strip()]
    assert len(font_lines) >= 1
    for ln in font_lines:
        name = ln.split()[0]
        assert "Arial" in name, f"Non-Arial font embedded in PDF: {ln}"
        assert "Type 3" not in ln and "CMR" not in name and "DejaVu" not in name and "STIX" not in name

    brief_names = [
        "brief1_phase1_cross_family_audit_and_lattice_v2.md",
        "brief2_phase2a_1loop_4d_graviton_dispersion_resolution.md",
        "brief3_phase2b_paper2_nonlinear_corner_and_positive_regulator.md",
        "brief4_phase2c_heterotic_z12_and_ftheory_flavor.md",
        "brief5_phase3_non_cl_ikkt_contours_and_evolving_de.md",
    ]
    req_docs = [
        HERE / "toe_master_roadmap.md",
        HERE / "report.md",
        HERE / "decisions.tsv",
        *[HERE / "parallel_chat_briefs" / bn for bn in brief_names],
    ]
    for doc in req_docs:
        assert doc.exists() and doc.stat().st_size > 200, f"Missing or too small: {doc}"

    for p in sorted(HERE.rglob("*")):
        if p.is_file() and p.suffix in {".py", ".md", ".tsv", ".lean", ".json", ".svg"}:
            txt = p.read_text(encoding="utf-8", errors="ignore").lower()
            assert BANNED_TOKEN not in txt, f"Banned 3-letter token found in {p}"
            assert SIDECAR_PREFIX not in txt, f"Forbidden sidecar link found in {p}"


def test_clean_git_ancestry_and_folder_isolation() -> None:
    is_main_anc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", MAIN_COMMIT, "HEAD"],
        cwd=str(REPO_ROOT),
        check=False,
    )
    assert is_main_anc.returncode == 0, "HEAD must descend from main 35f67a9"

    chk_w12 = subprocess.run(
        ["git", "rev-parse", "--verify", f"{QUARANTINE_WAVE12}^{{commit}}"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    if chk_w12.returncode == 0:
        is_w12_anc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", QUARANTINE_WAVE12, "HEAD"],
            cwd=str(REPO_ROOT),
            check=False,
        )
        assert is_w12_anc.returncode != 0, "Quarantined Wave 12 must NOT be in HEAD ancestry"

    diff_out = subprocess.run(
        ["git", "diff", "--name-only", f"{MAIN_COMMIT}..HEAD"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    ).stdout.splitlines()
    for f in diff_out:
        assert f.startswith("exploratory/wave14_gate0_hardening_and_dispatch/"), f"Out-of-folder edit: {f}"
