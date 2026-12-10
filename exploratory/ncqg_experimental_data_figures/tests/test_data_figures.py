"""Comprehensive verification suite for NCQG-EXP-DATA-FIGURES curated data and 6 landmark figures."""
from __future__ import annotations

import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
import sys

from PIL import Image

HERE = Path(__file__).resolve().parents[1]
REPO = HERE.parents[1]
DESIGN = json.loads((HERE / "design_gate.json").read_bytes())
MANIFEST = json.loads((HERE / "data/provenance_manifest.json").read_bytes())
VALID_CATEGORIES = set(DESIGN["data_categories"])


def _load_json(rel: str) -> dict:
    return json.loads((HERE / rel).read_bytes())


def _load_repo_json(rel: str) -> dict:
    return json.loads((REPO / rel).read_bytes())


def _pdffonts_names(pdf_path: Path) -> list[str]:
    out = subprocess.check_output(["pdffonts", str(pdf_path)], text=True)
    names = []
    for line in out.splitlines()[2:]:
        parts = line.split()
        if parts:
            raw = parts[0]
            names.append(raw.split("+", 1)[1] if "+" in raw else raw)
    return sorted(set(names))


def test_manifest_citations_and_sha256_integrity() -> None:
    datasets = MANIFEST["datasets"]
    assert MANIFEST["dataset_count"] == len(datasets) == 40
    seen_keys = set()
    for ds in datasets:
        key = ds["citation_key"]
        assert key and key not in seen_keys
        seen_keys.add(key)
        assert ds["data_category"] in VALID_CATEGORIES
        assert ds["experiment"].strip()
        assert ds["reference"].strip()
        assert ds["confidence_level"].strip()
        assert ds["observables"].strip()
        assert ds["doi"].strip() or ds["arxiv"].strip()
        assert isinstance(ds["figures"], list) and len(ds["figures"]) >= 1

    # Verify all 16 archived main source files match pinned SHA-256 digests
    for src_key, spec in DESIGN["archived_main_sources"].items():
        src_path = REPO / spec["path"]
        assert src_path.is_file(), f"Missing archived main source {src_key}: {spec['path']}"
        actual = sha256(src_path.read_bytes()).hexdigest()
        assert actual == spec["sha256"], f"SHA mismatch on {spec['path']}"

    # Verify all 16 generated data files match manifest digests
    gen_map = MANIFEST["generated_data_files_sha256"]
    assert len(gen_map) == 16
    for rel, expected_sha in gen_map.items():
        p = HERE / rel
        assert p.is_file(), f"Missing data file {rel}"
        assert sha256(p.read_bytes()).hexdigest() == expected_sha


def test_csv_tables_completeness_uncertainties_and_citations() -> None:
    manifest_keys = {ds["citation_key"] for ds in MANIFEST["datasets"]}
    csv_files = sorted((HERE / "data").glob("*.csv"))
    assert len(csv_files) == 10

    for csv_path in csv_files:
        with csv_path.open("r", encoding="utf-8", newline="") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) >= 4, f"Too few rows in {csv_path.name}"
        for idx, row in enumerate(rows):
            for col, val in row.items():
                assert val is not None, f"Null cell {col} in {csv_path.name} row {idx}"
                low = val.strip().lower()
                assert low not in {"nan", "inf", "-inf", "null", "none"}, f"Bad token {val!r} in {csv_path.name}:{col}"
            if "citation_key" in row:
                assert row["citation_key"] in manifest_keys, f"Unknown citation_key {row['citation_key']} in {csv_path.name}"
            if "data_category" in row:
                assert row["data_category"] in VALID_CATEGORIES, f"Bad category {row['data_category']} in {csv_path.name}"

    # Verify all 32 alpha_s(Q) measurements carry positive finite uncertainties
    d2 = _load_json("data/02_qcd_alphas_and_unification.json")
    pts = d2["published_alphas_measurements"]
    assert len(pts) == 32
    for p in pts:
        assert p["data_category"] == "published_experimental_data"
        assert p["citation_key"] in manifest_keys
        assert p["Q_GeV"] > 1.0 and 0.05 < p["alpha_s"] < 0.40
        assert p["err_plus"] > 0.0 and p["err_minus"] > 0.0
        assert p["alpha3_inv_err_plus"] > 0.0 and p["alpha3_inv_err_minus"] > 0.0
        assert math.isclose(p["alpha3_inv"], 1.0 / p["alpha_s"], rel_tol=1e-9)


def test_astrophysical_cosmo_and_bound_uncertainties() -> None:
    manifest_keys = {ds["citation_key"] for ds in MANIFEST["datasets"]}

    # Panel 1 panorama anchors carry non-empty uncertainty_note and finite scales
    d1 = _load_json("data/01_grand_panorama.json")
    assert len(d1["anchors"]) == 24
    for a in d1["anchors"]:
        assert a["citation_key"] in manifest_keys
        assert a["data_category"] in VALID_CATEGORIES
        assert a["uncertainty_note"].strip()
        assert math.isfinite(a["energy_GeV"]) and a["energy_GeV"] > 0.0
        assert math.isfinite(a["length_m"]) and a["length_m"] > 0.0

    # Panel 4 axion & 0nu2beta bounds carry valid intervals and CL strings
    d4 = _load_json("data/04_axions_neutrinos_substructure.json")
    for b in d4["axion_bounds"]:
        assert b["citation_key"] in manifest_keys and b["cl"].strip()
        assert 0.0 < b["m_min_ueV"] < b["m_max_ueV"]
        assert 0.0 < b["g_min_GeV_inv"] <= b["g_max_GeV_inv"]
    for b in d4["mbb_experimental_and_future_bounds"]:
        assert b["citation_key"] in manifest_keys and b["cl"].strip()
        assert b["T_half_yr"] > 0.0 and 0.0 < b["m_bb_min_meV"] < b["m_bb_max_meV"]

    # Panel 5 DESI DR2 & Planck carry positive finite uncertainties
    d5 = _load_json("data/05_cmb_baryons_de_quarantine.json")
    for row in d5["dark_energy_and_quarantine"]["desi_dr2_w0wa"]:
        assert row["citation_key"] == "DESI_DR2_2025"
        assert row["w0_err"] > 0.0 and row["wa_err_plus"] > 0.0 and row["wa_err_minus"] > 0.0
    pb = d5["dark_radiation_and_baryons"]["planck2018_bbn"]
    assert pb["N_eff_sigma"] > 0.0 and pb["eta_B_sigma"] > 0.0

    # Panel 6 LIGO/EHT black holes carry positive finite mass and horizon-area uncertainties
    d6 = _load_json("data/06_horizons_and_page_invariants.json")
    assert len(d6["astrophysical_black_holes"]) == 4
    for bh in d6["astrophysical_black_holes"]:
        assert bh["citation_key"] in manifest_keys and bh["cl"].strip()
        assert bh["M_Msun"] > 0.0 and bh["M_err_plus_Msun"] > 0.0 and bh["M_err_minus_Msun"] > 0.0
        assert bh["A_ellP2"] > 1e80 and bh["A_err_plus_ellP2"] > 0.0 and bh["A_err_minus_ellP2"] > 0.0


def test_exact_agreement_with_archived_main_wave51() -> None:
    card51 = _load_repo_json("exploratory/wave51_unified_desert_cosmo_r5/results/toe_parameter_card.json")
    ev51 = _load_repo_json("exploratory/wave51_unified_desert_cosmo_r5/results/evidence.json")
    d2 = _load_json("data/02_qcd_alphas_and_unification.json")
    d4 = _load_json("data/04_axions_neutrinos_substructure.json")
    d5 = _load_json("data/05_cmb_baryons_de_quarantine.json")

    uni = d2["archived_unification_summary"]
    assert math.isclose(uni["central_M_U_GeV"], float(ev51["rge"]["M_U"]), rel_tol=1e-12)
    assert math.isclose(uni["central_alpha_U_inv"], 1.0 / float(ev51["rge"]["alpha_U"]), rel_tol=1e-12)
    assert math.isclose(uni["Lambda_sp_W48_GeV"], float(ev51["rge"]["Lambda_sp_W48"]), rel_tol=1e-12)
    assert math.isclose(uni["Lambda_sp_Cinf_GeV"], float(ev51["rge"]["Lambda_sp_Cinf"]), rel_tol=1e-12)
    assert uni["box_3sigma_pass"] == 343 and uni["box_3sigma_total"] == 343
    assert uni["amd01_live_pass"] == 72 and uni["amd01_live_total"] == 72
    assert uni["amd01_controls_rejected"] == 8
    assert math.isclose(uni["amd01_min_coupled_margin"], float(card51["live_amd01_summary"]["min_coupled_margin_1x"]), rel_tol=1e-12)
    assert math.isclose(uni["min_lambda_H_central"], float(card51["unification_and_stability"]["central_min_lambda_H"]), rel_tol=1e-12)

    ax = d4["axion_target_c1a_n1"]
    assert ax["data_category"] == "archived_c1a_n1_model"
    assert ax["N_DW"] == 1
    assert math.isclose(ax["m_a_microeV"], float(card51["dark_matter_axion"]["m_a_microeV"]), rel_tol=1e-12)
    assert math.isclose(ax["f_a_GeV"], float(card51["dark_matter_axion"]["f_a_GeV"]), rel_tol=1e-12)
    assert math.isclose(ax["g_a_gamma_GeV_inv"], float(card51["dark_matter_axion"]["g_a_gamma_GeV_inv"]), rel_tol=1e-12)
    assert math.isclose(ax["Omega_a_h2"], float(card51["dark_matter_axion"]["Omega_a_h2"]), rel_tol=1e-12)

    nu = d4["c1a_n1_neutrino_prediction"]
    assert nu["m_beta_beta_eV"] == 0.0
    assert nu["delta_B_nonzero_overlaps"] == 0

    inf = d5["inflation"]["c1a_n1_covariant_valley"]
    assert math.isclose(inf["n_s"], float(card51["cosmology_and_reheating"]["n_s"]), rel_tol=1e-5)
    assert math.isclose(inf["r"], float(card51["cosmology_and_reheating"]["r"]), rel_tol=1e-8)

    lep = d5["dark_radiation_and_baryons"]["c1a_n1_leptogenesis"]
    assert math.isclose(lep["eta_B"], float(card51["thermal_dirac_leptogenesis_4way"]["eta_B_fragmented_eq_Radau"]), rel_tol=1e-12)
    assert math.isclose(lep["Delta_N_eff_1gen_frag"], float(card51["thermal_dirac_leptogenesis_4way"]["Delta_N_eff_1gen_frag"]), rel_tol=1e-12)
    assert math.isclose(lep["Delta_N_eff_3gen_full_FD"], float(card51["thermal_dirac_leptogenesis_4way"]["Delta_N_eff_3gen_full_FD_Tdec"]), rel_tol=1e-4)
    assert math.isclose(lep["T_frag_GeV"], float(card51["cosmology_and_reheating"]["T_frag_GeV"]), rel_tol=1e-12)


def test_exact_agreement_with_archived_main_wave52_wave53_wave49() -> None:
    fig52 = _load_repo_json("exploratory/wave52_toe_unified_verifier/results/figure_data.json")
    card53 = _load_repo_json("exploratory/wave53_hardening_b4_page_6pt/results/toe_parameter_card_v5.json")
    b4b = _load_repo_json("exploratory/wave53_hardening_b4_page_6pt/results/b4b_page_invariants.json")
    b4c = _load_repo_json("exploratory/wave53_hardening_b4_page_6pt/results/b4c_klt_6pt.json")
    ver49 = _load_repo_json("exploratory/wave49_moonshot_cc_dynamical_p3d/results/verdict.json")

    d3 = _load_json("data/03_qg_landscape_rival_kills.json")
    d5 = _load_json("data/05_cmb_baryons_de_quarantine.json")
    d6 = _load_json("data/06_horizons_and_page_invariants.json")

    # Wave 53 6-point KLT
    k6 = d3["wave53_6pt_klt"]
    assert k6["multi_regge_slopes_total"] == int(b4c["multi_regge_local_slopes_total"]) == 192
    assert k6["multi_regge_all_below_2"] is True
    assert math.isclose(k6["multi_regge_max_slope"], float(b4c["multi_regge_max_slope"]), rel_tol=1e-12)
    assert k6["multi_regge_max_slope"] < 2.0

    # Wave 49 dark-energy quarantine
    q49 = d5["dark_energy_and_quarantine"]["wave49_quarantine"]
    assert q49["supertrace_M0"] == int(card53["uv_spectrum"]["supertrace_UV"]) == -129
    assert math.isclose(q49["w1_leak_log10"], float(ver49["mechanisms"]["w1"]["min_leak_log10"]), rel_tol=1e-12)
    assert q49["w49_labels"] == ver49["labels"]

    # Wave 52 quantum area rungs + Wave 53 A_min(411) + Page invariants
    assert math.isclose(d6["A_min_W411_ellP2"], float(card53["pillars"]["2_Horizon_Page"]["recalibrated_W48_A_min_ellP2"]), rel_tol=1e-12)
    assert math.isclose(d6["c_log_W411"], float(card53["pillars"]["2_Horizon_Page"]["c_log"]), rel_tol=1e-12)
    rungs_src = fig52["02_cavity_and_page"]["compact_rows"]
    rungs_cur = d6["quantum_area_rungs"]
    assert len(rungs_cur) == len(rungs_src) == 15
    for cur, src in zip(rungs_cur, rungs_src):
        assert cur["A_ellP2"] == int(src["A"])
        assert math.isclose(cur["comm_defect"], float(src["comm_defect"]), rel_tol=1e-12)

    pb = d6["page_curve_b4b"]
    assert pb["total_rotated_pairs"] == int(b4b["total_rotated_pairs"]) == 512
    for key, val in b4b["max_spreads"].items():
        assert math.isclose(pb["overall_max_spreads"][key], float(val), rel_tol=1e-12)
        assert float(val) < pb["spread_gate"]


def test_observatory_disclosures_roman_mothra_dragonfly() -> None:
    d4 = _load_json("data/04_axions_neutrinos_substructure.json")
    disc = d4["roman_and_mothra_disclosures"]
    assert disc["roman_launch_date"] == "2026-08-30"
    assert disc["roman_first_light_agu_date"] == "2026-12-07"
    assert "commissioning" in disc["roman_disclosure"].lower()
    assert "catalogs" in disc["roman_disclosure"].lower()
    assert "1,140" in disc["mothra_specs"] or "1140" in disc["mothra_specs"]
    assert "EMO J041608.8-240358" in disc["jwst_mothra_distinction"]

    probes = {p["citation_key"]: p for p in d4["dm_substructure_probes"]}
    assert probes["JWST_Mothra_Diego2023"]["data_category"] == "published_experimental_data"
    assert probes["MOTHRA_Array_2026"]["data_category"] == "published_future_reach"
    assert probes["Roman_2026_and_GBTDS_Forecast"]["data_category"] == "published_future_reach"
    assert probes["Dragonfly44_2016_2019"]["data_category"] == "published_experimental_data"
    assert probes["Dragonfly_DF2_DF4_2018_2019"]["data_category"] == "published_experimental_data"


def test_six_figures_triplets_fonts_dpi_and_no_internal_titles() -> None:
    allowed = tuple(DESIGN["required_sans_fonts"])
    captions = _load_json("figures/figure_captions.json")
    audit = _load_json("figures/figure_audit.json")
    assert audit["all_arial_or_helvetica"] is True
    assert audit["all_300_dpi"] is True
    assert audit["all_zero_banned_tokens"] is True

    make_src = (HERE / "make_figures.py").read_text(encoding="utf-8")
    assert ".set_title(" not in make_src, "Figures must not use internal ax.set_title calls"

    for stem in DESIGN["figure_stems"]:
        pdf_p = HERE / "figures" / f"{stem}.pdf"
        svg_p = HERE / "figures" / f"{stem}.svg"
        png_p = HERE / "figures" / f"{stem}.png"
        for p in (pdf_p, svg_p, png_p):
            assert p.is_file() and p.stat().st_size > 1024, f"Missing/tiny artifact {p.name}"

        fonts = _pdffonts_names(pdf_p)
        assert fonts, f"No fonts found in {pdf_p.name}"
        for f in fonts:
            assert any(f.startswith(pref) for pref in allowed), f"Non-sans font {f!r} in {pdf_p.name}"

        with Image.open(png_p) as im:
            dpi_x, dpi_y = im.info.get("dpi", (0, 0))
        assert round(dpi_x) >= DESIGN["png_min_dpi"] and round(dpi_y) >= DESIGN["png_min_dpi"]

        assert stem in captions and len(captions[stem]) >= 200
        rec = audit["figures"][stem]
        assert rec["pdf_sha256"] == sha256(pdf_p.read_bytes()).hexdigest()
        assert rec["svg_sha256"] == sha256(svg_p.read_bytes()).hexdigest()
        assert rec["png_sha256"] == sha256(png_p.read_bytes()).hexdigest()


def test_zero_banned_tokens_across_lane_pdf_svg_and_text() -> None:
    forbidden = [bytes(seq) for seq in DESIGN["forbidden_byte_sequences"]]
    for p in sorted(HERE.rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(HERE))
        assert "__pycache__" not in rel and not rel.endswith(".pyc")
        if p.suffix.lower() == ".png":
            continue
        if p.suffix.lower() == ".pdf":
            txt = subprocess.check_output(["pdftotext", str(p), "-"]).lower()
            for tok in forbidden:
                assert tok not in txt, f"Forbidden token in pdftotext({rel})"
        else:
            raw = p.read_bytes().lower()
            for tok in forbidden:
                assert tok not in raw, f"Forbidden token in {rel}"
        if p.suffix.lower() == ".md" or rel == "figures/figure_captions.json":
            txt = p.read_text(encoding="utf-8")
            assert "\u2013" not in txt and "\u2014" not in txt, f"Unicode en/em dash found in {rel}"


def test_compute_policy_and_mirror_byte_parity() -> None:
    cp = DESIGN["compute_policy"]
    assert cp["mode"] == "local_cpu_only"
    assert cp["paid_spend_usd"] == 0
    assert cp["spark_runs_launched"] == 0

    lane_root = REPO / DESIGN["lane"]
    mirror_root = REPO / DESIGN["mirror"]
    assert lane_root.is_dir() and mirror_root.is_dir()

    def _digests(root: Path) -> dict[str, str]:
        return {
            str(p.relative_to(root)): sha256(p.read_bytes()).hexdigest()
            for p in sorted(root.rglob("*"))
            if p.is_file()
        }

    assert _digests(lane_root) == _digests(mirror_root)


def test_portable_reproduce_and_forbidden_ancestors() -> None:
    sys.path.insert(0, str(HERE))
    try:
        import reproduce as repro  # type: ignore
    finally:
        sys.path.pop(0)

    head = repro.git(REPO, "rev-parse", "HEAD").decode().strip()
    assert repro.ancestry(REPO, DESIGN["baseline_commit"], head) == 0
    for forbidden in DESIGN["forbidden_ancestors"]:
        assert repro.ancestry(REPO, forbidden, head) == 1

    if os.environ.get("NCQG_IN_REPRODUCE") != "1":
        res = subprocess.run(
            [sys.executable, "-B", "reproduce.py", "--check"],
            cwd=HERE,
            capture_output=True,
            text=True,
        )
        assert res.returncode == 0, f"reproduce.py --check failed:\n{res.stdout}\n{res.stderr}"
        assert "PASSED" in res.stdout
