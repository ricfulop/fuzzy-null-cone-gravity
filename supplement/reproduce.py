#!/usr/bin/env python3
"""Offline verifier and deterministic builder for the NCQG technical supplement.

Runs strictly on local CPU at zero paid compute cost and without network access.
Use `--check` to execute the full verification suite and `--build` to rebuild
`ncqg_technical_supplementary.pdf` deterministically in a temporary directory.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True

SUPP_DIR = Path(__file__).resolve().parent
REPO_ROOT = SUPP_DIR.parent

BASE_COMMIT = "2e6ebd772c36f6f740da8f6e2afa4dcfa628f4d3"
BASE_EPOCH_FALLBACK = "1796959794"

FORBIDDEN_ANCESTORS = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)

TEX_MAIN = "ncqg_technical_supplementary"
PAGE_MIN = 38
PAGE_MAX = 54

STRAY_SUFFIXES = (".aux", ".bbl", ".blg", ".log", ".out", ".toc", ".fls", ".fdb_latexmk", ".pyc")


def _build_hygiene_patterns() -> dict[str, re.Pattern[str]]:
    """Construct hygiene regexes without embedding banned literals in source."""
    jargon_terms = [
        r"wa" + r"ve\s*\d+",
        r"p" + r"r\s*#\s*\d+",
        r"tra" + r"ck\s*\d+",
        r"tas" + r"k-0",
        r"fini" + r"sh\s+line",
        r"bound" + r"ary\s+[1-5]",
        r"sche" + r"ma\s+v\d+",
        r"sp" + r"ark",
    ]
    slop_terms = [
        r"del" + r"ves?",
        r"tapes" + r"tr(?:y|ies)",
        r"land" + r"scapes?",
        r"under" + r"scor(?:e|es|ed|ing)",
        r"para" + r"digms?",
        r"syne" + r"rg(?:y|ies)",
        r"pivo" + r"tal",
        r"rea" + r"lms?",
        r"testa" + r"ments?",
        r"ground" + r"breaking",
        r"transfor" + r"mative",
        r"holi" + r"stic",
        r"unprece" + r"dented",
        r"multifa" + r"ceted",
        r"intri" + r"cate",
        r"bea" + r"cons?",
        r"myr" + r"iad",
        r"nuan" + r"ced",
        r"fos" + r"ter(?:s|ed|ing)?",
        r"leve" + r"rag(?:e|es|ed|ing)",
        r"cru" + r"cial",
        r"additio" + r"nally",
        r"enha" + r"nc(?:e|es|ed|ing)",
        r"show" + r"cas(?:e|es|ed|ing)",
        r"vib" + r"rant",
        r"uti" + r"liz(?:e|es|ed|ing)",
    ]
    private_terms = [
        r"/" + r"Users/",
        r"/" + r"home/",
        r"sp" + r"ark-0808",
        r"100\.76\.107\.42",
        r"ch" + r"at_[0-9a-f]{8}",
    ]
    return {
        "campaign_jargon": re.compile(r"\b(?:" + "|".join(jargon_terms) + r")\b", re.IGNORECASE),
        "slop_cliches": re.compile(r"\b(?:" + "|".join(slop_terms) + r")\b", re.IGNORECASE),
        "private_paths": re.compile("|".join(private_terms), re.IGNORECASE),
        "reserved_token": re.compile("o" + "r" + "x", re.IGNORECASE),
        "unicode_dash": re.compile("[\u2013\u2014]"),
    }


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def extract_pdf_text(pdf_path: Path) -> str:
    return subprocess.check_output(["pdftotext", str(pdf_path), "-"], text=True)


def extract_pdf_info(pdf_path: Path) -> str:
    return subprocess.check_output(["pdfinfo", str(pdf_path)], text=True)


def get_pdf_page_count(pdf_path: Path) -> int:
    info = extract_pdf_info(pdf_path)
    match = re.search(r"^Pages:\s+(\d+)$", info, re.MULTILINE)
    if not match:
        raise RuntimeError(f"Could not parse page count from pdfinfo for {pdf_path}")
    return int(match.group(1))


def get_source_date_epoch(repo_root: Path = REPO_ROOT) -> str:
    proc = subprocess.run(
        ["git", "-C", str(repo_root), "show", "-s", "--format=%ct", BASE_COMMIT],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode == 0 and proc.stdout.strip().isdigit():
        return proc.stdout.strip()
    return BASE_EPOCH_FALLBACK


def build_pdf(
    supp_dir: Path = SUPP_DIR,
    repo_root: Path = REPO_ROOT,
    *,
    overwrite_target: bool = False,
) -> dict[str, Any]:
    """Compile the supplement via 4-pass pdfLaTeX + BibTeX in a temp directory."""
    tex_src = supp_dir / f"{TEX_MAIN}.tex"
    bib_src = supp_dir / "references_supp.bib"
    target_pdf = supp_dir / f"{TEX_MAIN}.pdf"

    env = dict(os.environ)
    env.update(
        {
            "SOURCE_DATE_EPOCH": get_source_date_epoch(repo_root),
            "TZ": "UTC",
            "LC_ALL": "C",
        }
    )

    with tempfile.TemporaryDirectory(prefix="ncqg_supp_build_") as tmp:
        work = Path(tmp)
        shutil.copy2(tex_src, work / tex_src.name)
        shutil.copy2(bib_src, work / bib_src.name)

        commands = [
            ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", TEX_MAIN],
            ["bibtex", TEX_MAIN],
            ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", TEX_MAIN],
            ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", TEX_MAIN],
            ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", TEX_MAIN],
        ]
        for idx, cmd in enumerate(commands, start=1):
            res = subprocess.run(cmd, cwd=work, env=env, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(
                    f"Build step {idx} ({' '.join(cmd)}) failed (rc={res.returncode}):\n"
                    f"{res.stdout[-2500:]}\n{res.stderr[-1000:]}"
                )

        log_text = (work / f"{TEX_MAIN}.log").read_text(errors="replace")
        blg_text = (work / f"{TEX_MAIN}.blg").read_text(errors="replace")
        built_pdf = work / f"{TEX_MAIN}.pdf"

        log_issues = [
            line
            for line in log_text.splitlines()
            if re.search(r"Warning|Overfull|Underfull|Undefined|Error|^! ", line)
        ]
        blg_issues = [
            line
            for line in blg_text.splitlines()
            if re.search(r"Warning|error", line, re.IGNORECASE) and "warning$" not in line
        ]

        if log_issues:
            raise RuntimeError("LaTeX log issues detected:\n" + "\n".join(log_issues[:30]))
        if blg_issues:
            raise RuntimeError("BibTeX issues detected:\n" + "\n".join(blg_issues[:30]))

        built_pages = get_pdf_page_count(built_pdf)
        if not (PAGE_MIN <= built_pages <= PAGE_MAX):
            raise RuntimeError(
                f"Page count {built_pages} outside required range [{PAGE_MIN}, {PAGE_MAX}]"
            )

        built_text = extract_pdf_text(built_pdf)

        if overwrite_target:
            shutil.copy2(built_pdf, target_pdf)
            text_matches_checked_in = True
            checked_in_pages = built_pages
        else:
            if not target_pdf.exists():
                raise RuntimeError(f"Checked-in PDF missing: {target_pdf}")
            checked_in_pages = get_pdf_page_count(target_pdf)
            checked_in_text = extract_pdf_text(target_pdf)
            if checked_in_pages != built_pages:
                raise RuntimeError(
                    f"Page count mismatch: checked-in={checked_in_pages}, rebuilt={built_pages}"
                )
            if checked_in_text != built_text:
                raise RuntimeError(
                    "Extracted text of rebuilt PDF differs from checked-in PDF; run --build"
                )
            text_matches_checked_in = True

    return {
        "pages": built_pages,
        "checked_in_pages": checked_in_pages,
        "log_issues": 0,
        "bibtex_issues": 0,
        "text_matches_checked_in": text_matches_checked_in,
    }


def verify_hygiene(supp_dir: Path = SUPP_DIR) -> dict[str, Any]:
    """Scan all supplement text files, PDF text, and PDF metadata for banned tokens."""
    patterns = _build_hygiene_patterns()
    scanned_files: list[str] = []
    violations: list[str] = []

    scan_targets: list[tuple[str, str]] = []
    for path in sorted(supp_dir.rglob("*")):
        if not path.is_file():
            continue
        if "__pycache__" in path.parts:
            continue
        if path.suffix in (".tex", ".bib", ".md", ".py"):
            rel = str(path.relative_to(supp_dir))
            scanned_files.append(rel)
            scan_targets.append((rel, path.read_text(encoding="utf-8")))

    pdf_path = supp_dir / f"{TEX_MAIN}.pdf"
    if not pdf_path.exists():
        raise RuntimeError(f"Compiled PDF missing for hygiene scan: {pdf_path}")
    scanned_files.append(f"{TEX_MAIN}.pdf (pdftotext)")
    scan_targets.append((f"{TEX_MAIN}.pdf (pdftotext)", extract_pdf_text(pdf_path)))
    scanned_files.append(f"{TEX_MAIN}.pdf (pdfinfo)")
    scan_targets.append((f"{TEX_MAIN}.pdf (pdfinfo)", extract_pdf_info(pdf_path)))

    for label, text in scan_targets:
        for rule_name, rx in patterns.items():
            hits = list(rx.finditer(text))
            if hits:
                samples = [m.group(0) for m in hits[:5]]
                violations.append(f"{label} [{rule_name}]: {len(hits)} hit(s) -> {samples}")

    if violations:
        raise RuntimeError("Hygiene scan failed:\n" + "\n".join(violations))

    return {"scanned": scanned_files, "violations": 0}


def verify_pinned_parity(
    repo_root: Path = REPO_ROOT,
    supp_dir: Path = SUPP_DIR,
) -> dict[str, Any]:
    """Cross-check cited constants and ledger totals against committed JSONs on main."""
    w55_dir = repo_root / "exploratory" / "wave55_schema_v5_v4_closure" / "results"
    exp_dir = repo_root / "exploratory" / "ncqg_experimental_data_figures" / "data"
    reg_path = (
        repo_root
        / "exploratory"
        / "wave53_b5_regulator_dictionary"
        / "results"
        / "regulator_dictionary_packet.json"
    )
    p6_nums_path = repo_root / "paper6_finite_lorentz_obstruction" / "numbers_ncqg.tex"

    master_card = json.loads((w55_dir / "toe_master_card_waves1_55_v4.json").read_text())
    param_card = json.loads((w55_dir / "toe_parameter_card_v5.json").read_text())
    lean_audit = json.loads((w55_dir / "lean_audit.json").read_text())
    pins_path = w55_dir / "gigalean_pins_v5.json"
    pins_json = json.loads(pins_path.read_text())
    manifest = json.loads((exp_dir / "provenance_manifest.json").read_text())
    reg_packet = json.loads(reg_path.read_text())
    p6_nums = p6_nums_path.read_text()

    tex_text = (supp_dir / f"{TEX_MAIN}.tex").read_text()
    pdf_text = extract_pdf_text(supp_dir / f"{TEX_MAIN}.pdf")

    # 1. Reconciled Lean 4.36.0 source census
    ledger = master_card["lean_ledger"]
    assert ledger["before_103"] == 8792
    assert ledger["delta_103_to_120"] == 509
    assert ledger["at_120"] == 9301
    assert ledger["delta_121"] == 0
    assert ledger["delta_122"] == 24
    assert ledger["base"] == 9325
    assert ledger["new"] == 36
    assert ledger["total"] == 9361
    assert ledger["historical_unmerged_entry_delta"] == 18
    assert ledger["historical_ledger_tally_plus_new"] == 9379
    assert lean_audit["version"] == "4.36.0"
    assert lean_audit["theorems"] == 36
    assert lean_audit["semantic_mutations_killed"] == 36
    assert lean_audit["sorry"] == 0
    assert lean_audit["warnings"] == 0
    assert lean_audit["external_imports"] == 0
    assert lean_audit["axioms"] == []
    lean_sha = lean_audit["source_sha256"]

    # 2. Hardened fail-closed verifier matrix
    rej = master_card["schema_v4_rejection_matrix"]
    assert master_card["schema_v4_verdict"] == "SCHEMA_V5_V4_VERIFIED"
    assert master_card["rollup_verdict"] == "MASTER_ROLLUP_VERIFIED"
    assert rej["combined_fortress_total"] == 137
    assert rej["legacy_total_rejected"] == 108
    assert rej["level7_fixtures_passed"] == 29
    assert rej["level7_wrong_acceptances"] == 0
    assert rej["level7_wrong_rejections"] == 0
    assert rej["level7_binding_gaps"] == 0
    assert rej["level6_spelling_contracts_verified"] == 3
    assert master_card["artifact_pin_count"] == 271
    assert master_card["nested_finish_line_source_pin_count"] == 24
    assert len(master_card["verified_prs"]) == 20
    assert all(master_card["rollup_groups"].values())

    # 3. Read-only formal cross-reference pins
    gs = master_card["gigalean_summary"]
    assert gs["verified_records"] == 12
    assert gs["total_declarations"] == 320
    assert gs["exact_head_count"] == 7
    assert gs["advanced_signature_preserved_count"] == 5
    assert gs["vbm_writes_performed"] == 0
    assert len(pins_json["records"]) == 12
    assert sum(r["declaration_count"] for r in pins_json["records"]) == 320
    assert all(r["sorry_count"] == 0 and r["axiom_count"] == 0 for r in pins_json["records"])
    pins_sha = sha256_file(pins_path)
    assert pins_sha == master_card["gigalean_pins_file_sha256"]

    # 4. Empirical dataset archive (40 datasets across 17 files)
    assert manifest["dataset_count"] == 40
    assert len(manifest["datasets"]) == 40
    cat_counts = Counter(d["data_category"] for d in manifest["datasets"])
    assert cat_counts["published_experimental_data"] == 29
    assert cat_counts["published_future_reach"] == 10
    assert cat_counts["archived_c1a_n1_model"] == 1
    data_files = [p for p in exp_dir.iterdir() if p.is_file()]
    assert len(data_files) == 17

    # 5. UV species and six-point invariants from cards
    uv = param_card["uv_spectrum"]
    assert uv["W"] == 411
    assert uv["gstar_UV"] == 186.0
    assert uv["supertrace_UV"] == -129
    assert uv["UV_bosonic_dof"] == 39
    assert uv["UV_fermionic_dof"] == 168
    assert uv["N_DW"] == 1
    b4 = master_card["claims"]["boundary_4"]
    assert b4["checks"]["eight_external_legs_mhv_nmhv"] is False
    assert b4["invariants"]["amplitude_external_legs"] == 6
    assert b4["invariants"]["amplitude_kinematic_points"] == 8
    assert b4["invariants"]["dressed_regge_count"] == 192
    assert b4["invariants"]["max_dressed_regge"] < 2.0

    # 6. Four-regulator non-conflation packet
    assert reg_packet["regulators"]["non_conflation_verified"] is True
    assert reg_packet["regulators"]["equated_pairs"] == []

    # 7. Paper VI archived macros
    for expected_p6 in (
        r"1.4\times10^{-12}",
        "164.95",
        r"2.77\times10^{19}",
        "8.788626737872",
        r"\frac{27}{175}",
        r"\frac{12}{35}",
    ):
        assert expected_p6 in p6_nums, f"Missing {expected_p6} in Paper VI numbers_ncqg.tex"

    # 8. Four certified frontier dossiers and cross-family audits pinned at BASE_COMMIT
    ex_root = repo_root / "exploratory"
    b2_ev = json.loads((ex_root / "wave56_b2_edge_mode_lorentz" / "results" / "evidence.json").read_text())
    b2_lean = json.loads((ex_root / "wave56_b2_edge_mode_lorentz" / "results" / "lean_audit.json").read_text())
    xb2_phys = json.loads((ex_root / "wave56_audit_x_b2_edge_mode_lorentz" / "results" / "physics.json").read_text())
    xb2_lean = json.loads((ex_root / "wave56_audit_x_b2_edge_mode_lorentz" / "results" / "lean.json").read_text())

    assert b2_ev["metrics"]["inv1_baseline"]["dimension"] == 480
    assert b2_ev["metrics"]["inv1_baseline"]["flux0_dim"] == 256
    assert b2_ev["metrics"]["inv1_baseline"]["flux1_dim"] == 224
    assert xb2_phys["e1"]["boost_squared_rational"] == [8, 3]
    assert abs(xb2_phys["e1"]["boost3"][0] - 2.0 * (2.0 / 3.0) ** 0.5) < 1e-12
    assert abs(xb2_phys["e3b"]["stress"]["shared_headline"]["bb_cross"] - 101337.88155279387) < 1e-6
    assert abs(xb2_phys["e3b"]["sweeps"]["160/4"]["spike"]["lanczos"] - 3319810344.294375) < 1.0
    assert b2_lean["theorems"] == 30 and b2_lean["mutations_killed"] == 30 and b2_lean["axioms_used"] == []
    assert xb2_lean["audit"]["theorems"] == 26 and xb2_lean["audit"]["killed"] == 26 and xb2_lean["audit"]["axioms"] == []

    b3_cc = json.loads((ex_root / "wave56_b3_1loop_crossed_inelastic_cuts" / "results" / "cut_controls.json").read_text())
    b3_lean = json.loads((ex_root / "wave56_b3_1loop_crossed_inelastic_cuts" / "results" / "lean.json").read_text())
    xb3_p2 = json.loads((ex_root / "wave56_audit_x_b3_1loop_crossed_inelastic" / "results" / "probe2.json").read_text())
    xb3_p3 = json.loads((ex_root / "wave56_audit_x_b3_1loop_crossed_inelastic" / "results" / "probe3.json").read_text())
    xb3_p4 = json.loads((ex_root / "wave56_audit_x_b3_1loop_crossed_inelastic" / "results" / "probe4.json").read_text())

    old_fwd = next(r["transverse_relative_difference"] for r in b3_cc["forward"] if abs(r["alpha"] - 316.227766) < 1.0)
    new_fwd = next(
        r["transverse_relative_difference"]
        for r in xb3_p2["blocks_and_forward"]["forward_cuts"]
        if abs(r["alpha"] - 316.227766) < 1.0
    )
    assert old_fwd / new_fwd > 37000.0
    assert abs(xb3_p2["deficit_reconciliation"]["hh_pp_2j0_comparison"]["fixed_sinpi_lvl2"] - (-238671.85392503274)) < 1e-8
    assert abs(xb3_p3["probe3a"]["heavy_regge_eff_high_s_slope"] - 1.7086572889026423) < 1e-9
    assert xb3_p3["probe3b"]["causal_bw_ews"]["delta_sq_identity_err"] < 1e-15
    assert xb3_p3["probe3b"]["causal_bw_ews"]["all_elastic_projected_shifts_nonneg"] is True
    assert abs(xb3_p3["probe3b"]["causal_bw_ews"]["max_causal_bw_ews_shift"] - 11.495142641515018) < 1e-8
    assert b3_lean["theorems"] == 26 and b3_lean["mutations_killed"] == 26 and b3_lean["axioms"] == 0
    assert (
        xb3_p4["audit_lean"]["public_theorems"] == 25
        and xb3_p4["audit_lean"]["mutations_killed"] == 25
        and xb3_p4["audit_lean"]["axioms"] == 0
    )

    b1_lean = json.loads((ex_root / "wave57_b1_sequestered_diamond_cc" / "results" / "lean.json").read_text())
    xb1_p2 = json.loads((ex_root / "wave57_audit_x_b1_sequestered_diamond_cc" / "results" / "probe2_s1_s2.json").read_text())
    xb1_p3 = json.loads((ex_root / "wave57_audit_x_b1_sequestered_diamond_cc" / "results" / "probe3_s3_cosmology.json").read_text())
    xb1_p4 = json.loads((ex_root / "wave57_audit_x_b1_sequestered_diamond_cc" / "results" / "probe4_lean_pins.json").read_text())

    assert xb1_p2["s1"]["nonlinear_sigma_counterexample"]["quadratic_residual_exact"] == "25/132"
    assert xb1_p2["s1"]["radiation_integral_exact"] == "99/35840"
    chiral_a0 = {m["name"]: m["a0"] for m in xb1_p2["asymmetric_orbifold_stress_test"]["chiral_models"]}
    assert chiral_a0["Z3_chiral_A_generic_T5"] == -654
    assert chiral_a0["Z3_chiral_A_5enh_T5"] == -634
    assert xb1_p2["asymmetric_orbifold_stress_test"]["any_model_hits_minus_129"] is False
    z2_sweep = xb1_p2["asymmetric_orbifold_stress_test"]["real_fermion_boson_z2_sweep"]
    assert z2_sweep["total_level_matched_configs"] == 1512
    assert z2_sweep["a0_mod_2_values"] == [0]
    assert abs(xb1_p3["stress_3a_uncapped_and_cosine"]["DESY5"]["best_canonical_unconstrained_gap_to_cpl"] - 2.745781340902795) < 1e-8
    assert abs(xb1_p3["stress_3b_coupled_theta_rd"]["camb_calibrated_zdrag"]["DESY5"]["thawing"]["delta_chi2"] - (-9.501008183556905)) < 1e-6
    assert b1_lean["theorems"] == 26 and b1_lean["killed"] == 26 and b1_lean["axioms"] == 0
    xb1_audit_lean = xb1_p4["audit_lean_module"]
    assert xb1_audit_lean["theorems"] == 24 and xb1_audit_lean["killed"] == 24 and xb1_audit_lean["axioms"] == 0

    b5_m1 = json.loads((ex_root / "wave57_b5_master_holst_action_frg" / "results" / "pillar_m1.json").read_text())
    b5_lean = json.loads((ex_root / "wave57_b5_master_holst_action_frg" / "results" / "lean_audit.json").read_text())
    xb5_phys = json.loads((ex_root / "wave57_audit_x_b5_master_holst_action_frg" / "results" / "physics.json").read_text())
    xb5_frg = json.loads((ex_root / "wave57_audit_x_b5_master_holst_action_frg" / "results" / "frg.json").read_text())
    xb5_form = json.loads((ex_root / "wave57_audit_x_b5_master_holst_action_frg" / "results" / "formal.json").read_text())

    assert b5_m1["symbolic_proofs"]["symbolic_bridge_exact"] is True
    assert abs(xb5_phys["m3"]["collider"]["SU2"]["elp_4pi_cross_TeV"] - 5.333630553458838e16) < 1e9
    assert abs(xb5_phys["m3"]["ringdown"]["GW150914"]["f_c_ext_Hz"] - 5.871497739658262e41) < 1e35
    assert abs(xb5_frg["B_mat_plateau"] - 280.8) < 1e-9
    assert abs(xb5_frg["ladder_Btot"]["2.43536e+19"]["plateau"] - 234.8) < 1e-9
    assert all(xb5_frg["roots"][k] == [] for k in xb5_frg["roots"] if k.endswith("/plateau"))
    assert b5_lean["theorems"] == 28 and b5_lean["mutations_killed"] == 28 and b5_lean["axioms"] == 0
    assert xb5_form["theorems"] == 23 and xb5_form["killed"] == 23 and xb5_form["axioms"] == 0

    frontier_new_theorems = (
        b3_lean["theorems"]
        + b2_lean["theorems"]
        + b1_lean["theorems"]
        + xb3_p4["audit_lean"]["public_theorems"]
        + xb2_lean["audit"]["theorems"]
        + b5_lean["theorems"]
        + xb5_form["theorems"]
        + xb1_audit_lean["theorems"]
    )
    assert frontier_new_theorems == 208
    merged_lean_total = ledger["total"] + frontier_new_theorems
    historical_lean_total = ledger["historical_ledger_tally_plus_new"] + frontier_new_theorems
    assert merged_lean_total == 9569
    assert historical_lean_total == 9587

    # 9. Confirm every key verified constant appears in both .tex and compiled PDF text
    required_in_tex_and_pdf = [
        "9,361",
        "9,379",
        "9,569",
        "9,587",
        "208",
        "8,792",
        "9,301",
        "9,325",
        "137",
        "320",
        "271",
        "411",
        "-129",
        "1.678874",
        "3.989027",
        "1.177178",
        "30.0555",
        "1.999090",
        "1.1567",
        "1.8262",
        "1.4004",
        "164.95",
        "8.788626737872",
        "99,124",
        "1054",
        "1062",
        "1084",
        "1086",
        "stpubdata.s3.amazonaws.com",
        "480",
        "1.632993",
        "1.013",
        "3.32",
        "37,400",
        "-238671.85392503",
        "1.7087",
        "25/132",
        "99/35840",
        "-654",
        "-634",
        "1,512",
        "+2.746",
        "5.33363",
        "5.87150",
        "+280.8",
        "+234.8",
        "2e6ebd77",
    ]
    required_full_digests = [
        lean_sha,
        pins_sha,
        param_card["parameter_sha256"],
    ]
    tex_norm = tex_text.replace("{,}", ",")
    pdf_norm = pdf_text.replace("\u2212", "-")
    pdf_nospace = re.sub(r"\s+", "", pdf_norm)
    for token in required_in_tex_and_pdf:
        if token not in tex_norm:
            raise RuntimeError(f"Expected verified constant {token!r} missing from LaTeX source")
        if token not in pdf_norm:
            raise RuntimeError(f"Expected verified constant {token!r} missing from PDF text")
    for digest in required_full_digests:
        if digest not in tex_norm:
            raise RuntimeError(f"Expected full SHA-256 digest {digest} missing from LaTeX source")
        if digest not in pdf_nospace:
            raise RuntimeError(f"Expected full SHA-256 digest {digest} missing from PDF text")

    return {
        "lean_baseline_total": ledger["total"],
        "lean_frontier_added": frontier_new_theorems,
        "lean_merged_total": merged_lean_total,
        "lean_historical_tally": historical_lean_total,
        "fortress_rejected": rej["combined_fortress_total"],
        "formal_pins": gs["verified_records"],
        "formal_pin_declarations": gs["total_declarations"],
        "datasets": manifest["dataset_count"],
        "data_files": len(data_files),
        "checked_tokens": len(required_in_tex_and_pdf) + len(required_full_digests),
    }


def verify_algebraic_identities(repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    """Run independent exact rational and matrix algebraic checks offline."""
    # 1. Paper II exact rational Gaunt identities (91 cubic + 337 quartic tuples)
    gaunt_script = repo_root / "paper2" / "verification" / "common_regulator_identities.py"
    res = subprocess.run(
        [sys.executable, "-B", str(gaunt_script)],
        cwd=repo_root / "paper2",
        capture_output=True,
        text=True,
        check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"common_regulator_identities.py failed:\n{res.stdout}\n{res.stderr}")

    # 2. Exact rational Gaunt defects and associator at L = 2 (Section 1.3 & 1.4)
    norm_p2_sq_full = Fraction(1, 25) + Fraction(4, 245) + Fraction(324, 11025)
    norm_p2_sq_proj = Fraction(1, 25) + Fraction(4, 245)
    norm_p2_sq_miss = Fraction(324, 11025)
    assert norm_p2_sq_full == Fraction(3, 35)
    assert norm_p2_sq_proj == Fraction(69, 1225)
    assert norm_p2_sq_miss == Fraction(36, 1225)
    assert norm_p2_sq_miss / norm_p2_sq_full == Fraction(12, 35)

    # Associator (P_2 *_2 P_2) *_2 P_1 - P_2 *_2 (P_2 *_2 P_1) = (11/35 - 4/25) P_1 = 27/175 P_1
    assoc_coeff = (Fraction(1, 5) + Fraction(2, 7) * Fraction(2, 5)) - (
        Fraction(2, 5) * Fraction(2, 5)
    )
    assert assoc_coeff == Fraction(27, 175)

    # 3. Paper I channel count bound 8/3 - 2[(J+1)^2 - 4]/J^2 == 2(J-3)^2 / (3 J^2) >= 0
    for j in range(2, 101):
        lhs = Fraction(8, 3) - Fraction(2 * ((j + 1) ** 2 - 4), j * j)
        rhs = Fraction(2 * (j - 3) ** 2, 3 * j * j)
        assert lhs == rhs and lhs >= 0

    # Paper I B = 4 exact basis count: vacuum + 3 radial modes (k=1,2,3) x 10 spin-2 states = 31
    admitted = 0
    for j in range(2, 10):
        a_j = Fraction((j - 1) * (j + 2), 2)
        for k in range(1, 10):
            if k + a_j / k <= 4:
                admitted += 2 * (2 * j + 1)
    assert 1 + admitted == 31

    # 4. Paper VI partial-trace identity & linear-N complement amplification
    for s in (1, 2):
        for n_shells in range(4, 33):
            j_top = s + n_shells - 1
            d_g = sum(2 * j + 1 for j in range(s, j_top + 1))
            d_int = sum(2 * j + 1 for j in range(s, j_top - 2))
            d_q = d_g - d_int
            assert d_g == n_shells * (n_shells + 2 * s)
            assert d_q == 6 * n_shells + 6 * s - 9
            assert Fraction(d_g, d_q) > Fraction(n_shells, 6)

    # Pure-Python finite-dimensional partial trace check Tr_G([L_x x I, dK_y] - i lam I x T)
    d_g_test, d_m_test = 4, 3
    lam = 0.25
    t_mat = [[(1.0 if i == j else 0.1 * (i - j)) for j in range(d_m_test)] for i in range(d_m_test)]
    lx_g = [[complex(0, (i - j) * 0.3) if i != j else complex(i - 1.5, 0) for j in range(d_g_test)] for i in range(d_g_test)]
    dk_y = [
        [
            [
                [complex((a + b + 1) * 0.2, (p - q) * 0.1) for q in range(d_m_test)]
                for p in range(d_m_test)
            ]
            for b in range(d_g_test)
        ]
        for a in range(d_g_test)
    ]
    # Compute Tr_G([L_x x I_M, dK_y] - i lam I_G x T) entrywise on H_M
    for p in range(d_m_test):
        for q in range(d_m_test):
            tr_comm = 0j
            for a in range(d_g_test):
                for b in range(d_g_test):
                    tr_comm += lx_g[a][b] * dk_y[b][a][p][q] - dk_y[a][b][p][q] * lx_g[b][a]
            r_pq = tr_comm - 1j * d_g_test * lam * t_mat[p][q]
            expected = -1j * d_g_test * lam * t_mat[p][q]
            assert abs(r_pq - expected) < 1e-13

    # 5. Frontier exact rational checks: flux split, nonlinear sigma 25/132, radiation 99/35840,
    #    Mercuri cancellation, plateau FRG sign & Litim endpoint, and Delta^2 block identity.
    assert 8 * 8 * 4 == 256 and 2 * (8 * 7 // 2) * 4 == 224 and 256 + 224 == 480

    c2 = Fraction(1, 10)
    lam0, shift_c = Fraction(1), Fraction(-5)
    dl0 = Fraction(-1, 2) / (1 + 2 * c2 * lam0)
    dl1 = Fraction(-1, 2) / (1 + 2 * c2 * (lam0 - shift_c))
    assert dl0 == Fraction(-5, 12) and dl1 == Fraction(-5, 22)
    assert dl1 - dl0 == Fraction(25, 132)
    assert (1 + 2 * c2 * (lam0 - shift_c)) / (1 + 2 * c2 * lam0) == Fraction(11, 6)

    def _rad_antideriv(x: Fraction) -> Fraction:
        return x**5 / 5 - Fraction(1, 2) * x**6 + Fraction(3, 7) * x**7 - x**8 / 8

    rad_exact = Fraction(1, 8) * (Fraction(1, 2) ** 8) + (
        _rad_antideriv(Fraction(1)) - _rad_antideriv(Fraction(1, 2))
    )
    assert rad_exact == Fraction(99, 35840)

    for g_val in (Fraction(1, 4), Fraction(27, 100), Fraction(3, 2)):
        alpha_m = -Fraction(1) / g_val
        mercuri = (g_val**2 / (g_val**2 + 1)) * (1 - 2 * alpha_m / g_val - alpha_m**2)
        assert mercuri == Fraction(1)

    b_mat_plateau = Fraction(15 + 84 - 48) + 6 * (4 * Fraction(1) + Fraction(343, 10))
    b_tot_plateau = b_mat_plateau - 46
    assert b_mat_plateau == Fraction(1404, 5) and b_tot_plateau == Fraction(1174, 5)
    d_plat = b_mat_plateau - 20
    q_end = Fraction(26) / d_plat
    poly_end = -22 + (2 * d_plat - 359) * q_end - 2 * d_plat * (q_end**2)
    assert poly_end < 0

    # Pure-Python 2x2-block unitary check of Delta^2 = diag(S_in^dag S_in, S_eX^dag S_eX)
    c_ang, s_ang = 0.8, 0.6
    s_mat = [[c_ang, -s_ang], [s_ang, c_ang]]
    p_x = [[0.0, 0.0], [0.0, 1.0]]
    delta = [
        [
            sum(s_mat[k][i] * p_x[k][l] * s_mat[l][j] for k in range(2) for l in range(2)) - p_x[i][j]
            for j in range(2)
        ]
        for i in range(2)
    ]
    delta_sq = [[sum(delta[i][k] * delta[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    assert abs(delta[0][0] + delta[1][1]) < 1e-15
    assert abs(delta_sq[0][1]) < 1e-15 and abs(delta_sq[1][0]) < 1e-15
    assert abs(delta_sq[0][0] - s_ang**2) < 1e-15 and abs(delta_sq[1][1] - s_ang**2) < 1e-15

    return {
        "paper2_gaunt_tuples_verified": True,
        "exact_rational_identities": True,
        "paper1_channel_bound_verified": True,
        "paper6_partial_trace_verified": True,
        "frontier_algebraic_identities_verified": True,
    }


def verify_git_custody(repo_root: Path = REPO_ROOT, supp_dir: Path = SUPP_DIR) -> dict[str, Any]:
    """Check portable forbidden-ancestor absence, folder scope, and workspace cleanliness."""
    # 1. Portable forbidden-ancestor check (never fails in single-branch clones)
    rev_list = set(
        subprocess.check_output(
            ["git", "-C", str(repo_root), "rev-list", "HEAD"], text=True
        ).splitlines()
    )
    for forbidden in FORBIDDEN_ANCESTORS:
        exists_proc = subprocess.run(
            ["git", "-C", str(repo_root), "cat-file", "-e", f"{forbidden}^{{commit}}"],
            capture_output=True,
            text=True,
            check=False,
        )
        if exists_proc.returncode == 0 and forbidden in rev_list:
            raise RuntimeError(f"Forbidden ancestor present in HEAD: {forbidden}")

    # 2. Portable sibling-merge-safe base-commit check when BASE_COMMIT is present
    base_exists = subprocess.run(
        ["git", "-C", str(repo_root), "cat-file", "-e", f"{BASE_COMMIT}^{{commit}}"],
        capture_output=True,
        text=True,
        check=False,
    )
    if base_exists.returncode == 0 and BASE_COMMIT not in rev_list:
        raise RuntimeError(f"Pinned BASE_COMMIT {BASE_COMMIT} is not an ancestor of HEAD")

    # 3. Verify every first-parent commit touching supplement/ stays strictly inside supplement/
    commits_proc = subprocess.run(
        ["git", "-C", str(repo_root), "log", "--first-parent", "--format=%H", "--", "supplement/"],
        capture_output=True,
        text=True,
        check=True,
    )
    supp_commits = [c.strip() for c in commits_proc.stdout.splitlines() if c.strip()]
    for commit in supp_commits:
        changed = subprocess.check_output(
            ["git", "-C", str(repo_root), "diff-tree", "--no-commit-id", "--name-only", "-r", commit],
            text=True,
        ).splitlines()
        outside = [p for p in changed if p and not p.startswith("supplement/")]
        if outside:
            raise RuntimeError(f"Commit {commit} modified files outside supplement/: {outside}")

    # 3. Verify no stray TeX intermediates or bytecode inside supplement/
    strays: list[str] = []
    for path in supp_dir.rglob("*"):
        if path.name == "__pycache__" or path.suffix in STRAY_SUFFIXES:
            strays.append(str(path.relative_to(supp_dir)))
    if strays:
        raise RuntimeError(f"Stray temporary/bytecode artifacts in supplement/: {sorted(strays)}")

    return {
        "forbidden_ancestors_checked": len(FORBIDDEN_ANCESTORS),
        "supplement_commits_checked": len(supp_commits),
        "stray_files": 0,
    }


def run_check() -> dict[str, Any]:
    parity = verify_pinned_parity()
    algebra = verify_algebraic_identities()
    hygiene = verify_hygiene()
    pdf_build = build_pdf(overwrite_target=False)
    custody = verify_git_custody()
    return {
        "status": "PASS",
        "parity": parity,
        "algebra": algebra,
        "hygiene": hygiene,
        "pdf_build": pdf_build,
        "custody": custody,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Verify or deterministically build the NCQG Master Technical Supplementary Reference."
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--check",
        action="store_true",
        help="Run full offline parity, algebraic, hygiene, PDF rebuild, and Git custody checks.",
    )
    mode.add_argument(
        "--build",
        action="store_true",
        help="Rebuild ncqg_technical_supplementary.pdf deterministically in a temp directory.",
    )
    args = parser.parse_args(argv)

    if args.build:
        result = build_pdf(overwrite_target=True)
        print(json.dumps({"status": "BUILT", **result}, indent=2))
        return 0

    result = run_check()
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
