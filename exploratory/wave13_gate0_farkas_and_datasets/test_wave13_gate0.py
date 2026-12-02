#!/usr/bin/env python3
"""Offline verification suite for Wave 13 Gate 0 (Lean 4 Farkas certificates, live dataset cache, Arial figures, briefs, and isolation)."""

from __future__ import annotations

import csv
import json
import os
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
FIG_DIR = HERE / "figures"
BRIEFS_DIR = HERE / "parallel_chat_briefs"
PILLAR2_DIR = REPO_ROOT / "exploratory" / "wave12_pillar2_loop_positivity_and_modular_gravity"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
SYNC_COMMIT = "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)

sys.path.insert(0, str(HERE))
sys.path.insert(0, str(PILLAR2_DIR))
import dataset_loaders as dl  # noqa: E402
import export_farkas_certificates as efc  # noqa: E402
import module2c_2loop_goroff_sagnotti_and_1loop_sdp as m2c  # noqa: E402


def _run_lean(path: Path) -> str:
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([str(LEAN_BIN), str(path)], capture_output=True, text=True, env=env, check=False)
    combined = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, f"Lean compile failed on {path.name}:\n{combined[:1500]}"
    assert "warning:" not in combined.lower(), f"Lean warning in {path.name}:\n{combined[:1000]}"
    assert "sorry" not in combined.lower(), f"Found sorry in {path.name}:\n{combined[:1000]}"
    assert "ofreducebool" not in combined.lower(), f"Found ofReduceBool in {path.name}:\n{combined}"
    return combined


def test_lean4_soundness_and_certificates_offline_zero_warnings_axioms() -> None:
    """Compile both Gate 0 Lean 4.36.0 files offline with zero warnings, zero sorry, and clean axioms."""
    out1 = _run_lean(HERE / "wave13_farkas_soundness.lean")
    assert "Wave13Farkas.conic_farkas_infeasibility_sound' depends on axioms: [propext, Classical.choice, Quot.sound]" in out1

    out2 = _run_lean(HERE / "wave13_farkas_4d_graviton_certificates.lean")
    assert "'Wave13FarkasCerts.neg_im_m_full_certificate_verified' does not depend on any axioms" in out2
    assert "'Wave13FarkasCerts.neg_overshoot_full_certificate_verified' does not depend on any axioms" in out2


def test_farkas_json_and_positive_feasible_control() -> None:
    """Verify strict Farkas JSON results and live Clarabel +v_pole positive-feasible control."""
    raw = (HERE / "farkas_certificates_results.json").read_text(encoding="utf-8")
    data = json.loads(raw)
    json.dumps(data, allow_nan=False)

    assert data["system_dims"] == {"rank": 38, "n_sc": 812, "n_cp": 432, "n_x": 2112}
    c1 = data["certificates"]["neg_im_m"]
    c2 = data["certificates"]["neg_overshoot"]
    assert c1["n_scalars_checked"] == 812 and c1["n_sc_upper_caps"] == 0 and c1["n_psd2_lower"] == 432
    assert c2["n_scalars_checked"] == 812 and c2["n_sc_upper_caps"] == 812 and c2["n_psd2_upper_caps"] == 376
    assert c1["min_scalar_ball_safety"] > 1e12 and c1["min_psd_ball_safety"] > 1e10
    assert c2["min_scalar_ball_safety"] > 1e10 and c2["min_psd_ball_safety"] > 1e4
    assert int(c1["full_b_times_bs_str"]) < -int(c1["b_ball_margin_times_bs_str"])
    assert int(c2["full_b_times_bs_str"]) < -int(c2["b_ball_margin_times_bs_str"])

    # Live +v_pole control must remain feasible (no PrimalInfeasible certificate exists)
    sys_d = m2c._build_ir_smeared_system(R=8, p_max=0.995, p_ir=0.01)
    base = efc.build_std_system_matrices(sys_d)
    sol_pos, _, _, _, _, _, _ = efc.solve_clarabel_raw(sys_d, base, sys_d["v_pole"], None)
    assert str(sol_pos.status) in ("Solved", "AlmostSolved")
    assert str(sol_pos.status) != "PrimalInfeasible"


def test_live_observational_datasets_manifest_and_loaders() -> None:
    """Verify SHA-256 checksums across all 27 cached files and sanity-check every loader with zero warnings."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        mf = dl.load_manifest()
        assert mf["n_files"] == 27
        assert len(mf["files"]) == 27

        # Verify every single file SHA-256 in the manifest
        for key in mf["files"]:
            p = dl.verified_path(key)
            assert p.exists() and p.stat().st_size > 0

        # 1. LIGO GWOSC strain across 3 events x 2 detectors
        for ev in ("GW150914", "GW190521", "GW190517_055101"):
            for det in ("H1", "L1"):
                d = dl.load_gwosc_strain(ev, det)
                assert d["strain"].shape == (131072,)
                assert abs(d["dt"] - (1.0 / 4096.0)) < 1e-12
                assert bool(np.all(np.isfinite(d["strain"])))
                assert d["gps_start"] <= d["gps_merger"] <= d["gps_start"] + len(d["strain"]) * d["dt"]

        # 2. DESI DR2 + SDSS DR12 FS BAO/RSD
        d2 = dl.load_desi_dr2_bao()
        assert len(d2["z"]) == 13 and d2["cov"].shape == (13, 13)
        assert float(np.min(np.linalg.eigvalsh(d2["cov"]))) > 0.0
        s12 = dl.load_sdss_dr12_fs8()
        assert len(s12["z"]) == 9 and s12["cov"].shape == (9, 9)
        assert sum(1 for t in s12["tags"] if t == "f_sigma8") == 3
        assert float(np.min(np.linalg.eigvalsh(s12["cov"]))) > 0.0

        # 3. DES-SN5YR & Pantheon+SH0ES
        des = dl.load_desy5_sn()
        assert len(des["zHD"]) == 1829 and des["cov_sys"].shape == (1829, 1829)
        assert bool(np.all(np.isfinite(des["MU"]))) and bool(np.all(np.isfinite(des["cov_sys"])))
        pan = dl.load_pantheon_plus_sn()
        assert len(pan["zHD"]) == 1701 and pan["cov"].shape == (1701, 1701)
        assert bool(np.all(np.isfinite(pan["m_b_corr"]))) and bool(np.all(np.isfinite(pan["cov"])))

        # 4. ESA Planck PR3 TT/TE/EE
        cmb = dl.load_planck_pr3_spectra()
        assert cmb["TT"].shape == (83, 5) and cmb["TE"].shape[1] == 5 and cmb["EE"].shape[1] == 5
        i_pk = int(np.argmax(cmb["TT"][:, 1]))
        assert 180.0 <= cmb["TT"][i_pk, 0] <= 260.0 and 5000.0 <= cmb["TT"][i_pk, 1] <= 6500.0

        # 5. NASA HEASARC VOTables
        ix = dl.load_heasarc_table("ixpe_master")
        fg = dl.load_heasarc_table("fermi_gbm_bright")
        ni = dl.load_heasarc_table("nicer_master_deep")
        assert len(ix) == 268 and len(fg) == 500 and len(ni) == 500
        assert "GRB221009553" in list(fg["name"])

        assert not caught, f"Unexpected warnings during dataset loading: {[str(w.message) for w in caught]}"


def test_figures_arial_pdffonts_and_triplets() -> None:
    """Confirm both figures exist as complete PNG/PDF/SVG triplets with strictly Arial PDF fonts."""
    stems = (
        "fig1_lean4_farkas_4d_graviton_certificates",
        "fig2_live_observational_datasets_overview",
    )
    allowed_suffixes = ("ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT")
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            p = FIG_DIR / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 1000, f"Missing or tiny figure artifact: {p}"
        proc = subprocess.run([str(PDF_FONTS_BIN), str(FIG_DIR / f"{stem}.pdf")], capture_output=True, text=True, check=True)
        lines = [ln.strip() for ln in proc.stdout.splitlines()[2:] if ln.strip()]
        fonts = [ln.split()[0] for ln in lines]
        assert fonts, f"No embedded fonts in {stem}.pdf"
        assert all(any(f.endswith(sfx) for sfx in allowed_suffixes) for f in fonts), f"Non-Arial fonts in {stem}.pdf: {fonts}"


def test_briefs_hygiene_no_banned_tokens_and_repo_isolation() -> None:
    """Verify all 5 briefs, report.md, decisions.tsv, zero banned tokens, and strict repo isolation vs SYNC_COMMIT."""
    expected_briefs = (
        "brief0_cross_family_wave12_audit.md",
        "brief1_track1_paper2_common_regulator.md",
        "brief2_track2_nh1_orientifold_and_exact_1loop.md",
        "brief3_track4_real_data_falsification.md",
        "brief4_track3ab_10d_ikkt_nogo_evasion.md",
    )
    for b in expected_briefs:
        bp = BRIEFS_DIR / b
        assert bp.exists() and len(bp.read_text(encoding="utf-8")) > 1200, f"Missing or incomplete brief: {bp}"

    assert (HERE / "report.md").exists() and len((HERE / "report.md").read_text(encoding="utf-8")) > 1500
    with open(HERE / "decisions.tsv", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["ts", "phase", "decision", "why", "evidence", "result"]
    assert len(rows) >= 6

    # Zero banned 3-letter tokens across every Gate 0 text/code/SVG/JSON deliverable
    text_exts = {".py", ".lean", ".md", ".tsv", ".json", ".svg"}
    for p in HERE.rglob("*"):
        if p.is_file() and p.suffix.lower() in text_exts:
            content = p.read_text(encoding="utf-8")
            assert BANNED_TOKEN not in content.lower(), f"Found banned token in {p.relative_to(HERE)}"

    # Strict isolation vs Wave 12 sync commit + zero raw dataset binaries in Git
    diff_out = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "diff", "--name-only", f"{SYNC_COMMIT}..HEAD"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.splitlines()
    stat_out = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "status", "--porcelain=v1", "-uall"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.splitlines()
    pending_paths = [ln[3:].strip() for ln in stat_out if ln.strip()]
    all_touched = sorted({p for p in (diff_out + pending_paths) if p})
    binary_exts = (".hdf5", ".h5", ".cov", ".vot", ".fits")
    for rel in all_touched:
        assert rel.startswith("exploratory/wave13_gate0_farkas_and_datasets/"), f"Outside-scope path modified: {rel}"
        assert not rel.lower().endswith(binary_exts), f"Binary observational dataset must never enter Git: {rel}"
