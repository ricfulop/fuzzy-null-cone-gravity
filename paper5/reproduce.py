"""Rebuild and check the Paper V publication files locally."""

import argparse
from decimal import Decimal
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import roman_s3_commissioning_audit as roman

HERE = Path(__file__).resolve().parent
BASE = "2e6ebd772c36f6f740da8f6e2afa4dcfa628f4d3"
EXCLUDED = {
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
}
PAPER = "paper5_ncqg"
LEDGER = Path("exploratory/wave55_schema_v5_v4_closure/results")
FIGURES = (
    "fig01_grand_panorama", "fig02_gluons_to_unification", "fig03_qg_comparison",
    "fig04_underground_dm_neutrinos", "fig05_cosmic_cmb_baryons_de",
    "fig06_quantum_to_eht_ligo_horizons",
)
COMPANIONS = (
    "paper1/paper1_ncqg.pdf", "paper2/paper2_ncqg.pdf", "paper3_su3_kms/paper3_ncqg.pdf",
    "paper4_4d_graviton_bootstrap/paper4_ncqg.pdf",
    "paper6_finite_lorentz_obstruction/paper6_ncqg.pdf",
    "paper0_ai_discovery_methodology/", "supplement/ncqg_technical_supplementary.pdf",
)
RESERVED = b"o" + b"r" + b"x"
NUMBERED_JARGON = re.compile(
    r"\b(?:[w]ave\s+\d+|[p]r\s*#\s*\d+|[t]rack\s+\d+|[t]ask-\d+|"
    r"C[1]a-N1|[f]inish\s+line|[b]oundary\s+[1-5]|[s]chema\s+v\d+|[s]park)\b",
    re.IGNORECASE,
)
EDITORIAL = re.compile(
    r"\b(?:[d]elv\w*|[t]apestry|[l]andscape|[u]nderscor\w*|[p]aradigm\w*|[s]ynerg\w*|"
    r"[p]ivotal|[r]ealm|[t]estament|[g]roundbreaking|[t]ransformative|[h]olistic|"
    r"[u]nprecedented|[m]ultifaceted|[i]ntricate|[b]eacon|[m]yriad|[n]uanced|"
    r"[f]oster\w*|[l]everag\w*|[c]rucial|[s]howcas\w*|[e]nhanc\w*|[a]dditionally|"
    r"[v]ibrant|[s]eamless\w*|[s]caffold\w*|[r]atchet\w*|[u]tiliz\w*|"
    r"[p]aves the way|[i]n order to|[s]erves as|[b]oasts)\b",
    re.IGNORECASE,
)
PRIVATE = re.compile(r"/(?:User[s]|hom[e])/|[s]park-0808|100[.]76[.]107[.]42|cha[t]_[0-9a-f]{8}")
DASHES = re.compile(r"[\u2013\u2014]")
TEXT = {".tex", ".bib", ".md", ".py", ".json", ".svg"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def run(*command, cwd=HERE, env=None):
    checked = subprocess.run(command, cwd=cwd, env=env, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, check=False)
    if checked.returncode:
        detail = checked.stdout.decode(errors="replace")
        raise ValueError(f"{command[0]} exited with status {checked.returncode}\n{detail}")
    return checked.stdout


def pinned(relative):
    return run("git", "show", f"{BASE}:{relative}")


def pinned_json(relative):
    path = Path(relative)
    blob = pinned(path)
    require((HERE.parent / path).read_bytes() == blob, f"Working file differs from pinned {path}")
    return json.loads(blob, parse_float=Decimal)


def ledger(name):
    return pinned_json(LEDGER / f"{name}.json")


def manuscript():
    return (HERE / f"{PAPER}.tex").read_text(encoding="utf-8")


def check_formal():
    card = ledger("toe_master_card_waves1_55_v4")
    census = card["lean_ledger"]
    require(census["total"] == 9361 and census["historical_ledger_tally_plus_new"] == 9379
            and census["total"] + census["historical_unmerged_entry_delta"] == 9379
            and census["base"] + census["new"] == 9361, "Inconsistent declaration census")
    audit = ledger("lean_audit")
    require(audit["version"] == "4.36.0" and audit["external_imports"] == 0
            and audit["axioms"] == [] and audit["sorry"] == audit["warnings"] == 0
            and audit["theorems"] == census["new"] == audit["semantic_mutations_killed"]
            == len(audit["mutations"]) == 36, "Inconsistent compiler or mutation ledger")
    require(all(row["rejected"] is True for row in audit["mutations"].values()), "A semantic mutation survived")
    matrix = card["schema_v4_rejection_matrix"]
    require(matrix["legacy_total_rejected"] == matrix["legacy_total_vectors"] == 108
            and matrix["level7_fixtures_passed"] == matrix["level7_fixtures_total"] == 29
            and matrix["combined_fortress_total"] == 108 + 29
            and matrix["level6_spelling_contracts_verified"]
            == matrix["level6_spelling_contracts_total"] == 3, "Verifier counts differ")
    controls = ledger("schema_v5_v4_audit")["clean_physics_verification"]
    verdicts = [value for key, value in controls.items() if key.endswith("_verdict")]
    require(verdicts == [card["schema_v4_verdict"]] * 4,
            "Both controls must pass on both verification surfaces")
    pins = ledger("gigalean_pins_v5")
    records = pins["records"]
    summary = card["gigalean_summary"]
    require(sha256(pinned(LEDGER / "gigalean_pins_v5.json")).hexdigest()
            == card["gigalean_pins_file_sha256"], "Pin ledger checksum differs")
    require(pins["mode"] == "read_only_get_only"
            and pins["vbm_writes_performed"] == summary["vbm_writes_performed"] == 0
            and len(records) == summary["verified_records"] == 12
            and sum(row["declaration_count"] for row in records) == summary["total_declarations"] == 320
            and all(row["sorry_count"] == row["axiom_count"] == 0 for row in records),
            "Formal index audit differs")
    p4_cuts = pinned_json("exploratory/wave56_audit_x_b3_1loop_crossed_inelastic/results/probe4.json")
    for block, expected in ((p4_cuts["target_lean"], 26), (p4_cuts["audit_lean"], 25)):
        require("4.36.0" in block["lean_version"]
                and block["public_theorems"] == block["mutations_killed"] == expected
                and block["axioms"] == block["sorry"] == block["imports"] == block["warnings"] == 0,
                "Crossed-cut formal certificate differs")
    p4_edge = pinned_json("exploratory/wave56_audit_x_b2_edge_mode_lorentz/results/lean.json")
    require("4.36.0" in p4_edge["version"], "Edge-mode Lean version differs")
    for block, expected in ((p4_edge["target"], 30), (p4_edge["audit"], 26)):
        require(block["theorems"] == block["killed"] == expected
                and block["axioms"] == []
                and block["sorry"] == block["imports"] == block["warnings"] == 0,
                "Edge-mode formal certificate differs")
    p4_seq = pinned_json("exploratory/wave57_audit_x_b1_sequestered_diamond_cc/results/probe4_lean_pins.json")
    for block, expected in ((p4_seq["target_lean_replay"], 26), (p4_seq["audit_lean_module"], 24)):
        require(block["version"] == "4.36.0"
                and block["theorems"] == block["killed"] == expected
                and block["axioms"] == block["sorries"] == block["imports"] == block["warnings"] == 0,
                "Sequestered dark-energy formal certificate differs")
    seq_pins = p4_seq["live_gigalean_pins"]
    require(seq_pins["verified"] == seq_pins["gets"] == 5 and seq_pins["vbm_writes"] == 0,
            "Sequestered dark-energy index audit differs")
    p4_holst = pinned_json("exploratory/wave57_b5_master_holst_action_frg/results/lean_audit.json")
    require(p4_holst["version"] == "4.36.0"
            and p4_holst["theorems"] == p4_holst["mutations_killed"] == 28
            and p4_holst["axioms"] == p4_holst["sorry"] == p4_holst["external_imports"]
            == p4_holst["warnings"] == 0,
            "Palatini-Holst formal certificate differs")
    p4_holst_audit = pinned_json("exploratory/wave57_audit_x_b5_master_holst_action_frg/results/formal.json")
    require(p4_holst_audit["version"] == "4.36.0"
            and p4_holst_audit["theorems"] == p4_holst_audit["killed"] == 23
            and p4_holst_audit["axioms"] == p4_holst_audit["sorry"] == p4_holst_audit["imports"]
            == p4_holst_audit["warnings"] == 0,
            "Flow-sign audit formal certificate differs")
    holst_pins = pinned_json("exploratory/wave57_b5_master_holst_action_frg/results/gigalean_pins.json")
    require(holst_pins["total_pins"] == 4 and holst_pins["total_declarations"] == 110
            and holst_pins["total_sorry"] == holst_pins["total_axioms"]
            == holst_pins["vbm_writes_performed"] == 0,
            "Palatini-Holst index audit differs")
    frontier_new = (
        p4_cuts["target_lean"]["public_theorems"] + p4_cuts["audit_lean"]["public_theorems"]
        + p4_edge["target"]["theorems"] + p4_edge["audit"]["theorems"]
        + p4_seq["target_lean_replay"]["theorems"] + p4_seq["audit_lean_module"]["theorems"]
        + p4_holst["theorems"] + p4_holst_audit["theorems"]
    )
    require(frontier_new == 208 and census["total"] + frontier_new == 9569,
            "Merged frontier declaration census differs")
    text = manuscript()
    phrases = (
        BASE,
        "9,569 declarations",
        "9,361 merged Pure-Init Lean 4.36.0 declarations",
        "9,379 by including 18",
        "208 new zero-axiom public theorems",
        "208 of 208 live semantic mutations",
        "zero unfinished proofs", "zero extra axioms",
        "36 of 36 live semantic mutations", "137 of 137 fail-closed outcomes",
        "all three permitted numeric spellings", "both clean controls",
        "12 of 12 pins covering 320 declarations with zero index writes",
        "5 and 4 pinned records with zero index writes",
    )
    require(all(phrase in text for phrase in phrases), "Formal prose differs from the ledger")


def tex_decimal(number):
    mantissa, exponent = number.lower().split("e")
    return "$" + rf"{mantissa}\times10^{{{int(exponent)}}}$"


def check_physics():
    card = ledger("toe_master_card_waves1_55_v4")
    text = manuscript()
    finite = card["claims"]["boundary_4"]
    values = finite["invariants"]
    for key, bound_key in (
        ("blas_max_abs", "blas_max_abs_bound"),
        ("reference_max_rel", "reference_max_rel_bound"),
    ):
        exact = values[f"{key}_exact_decimal"]
        require(values[key] == Decimal(exact) <= Decimal(values[bound_key])
                and tex_decimal(exact) in text, f"Manuscript precision differs for {key}")
    require(Decimal("1.1431894559424265e-23") == values["blas_max_abs"]
            and Decimal("3.8044853542151907e-16") == values["reference_max_rel"]
            and "relative maximum-entry discrepancy against the 60-digit reference" in text,
            "Reference metric or value differs")
    require(values["amplitude_external_legs"] == 6 and values["amplitude_kinematic_points"] == 8
            and finite["checks"]["six_external_legs_eight_kinematic_configs"] is True
            and finite["checks"]["eight_external_legs_mhv_nmhv"] is False
            and "six external legs in eight kinematic configurations" in text
            and "Amplitudes with eight external legs and all-loop sewing remain open." in text,
            "Tree multiplicity or scope differs")
    regulators = card["claims"]["boundary_5"]["invariants"]["definitions"]
    require(list(regulators) == ["R1", "R2", "R3", "R4"], "Unexpected regulator dictionary")
    for label, description in regulators.items():
        require(set(description["distinct_from"]) == set(regulators) - {label},
                f"Regulator {label} has an incomplete distinction")
    rows = ("R1 & Paper I coefficient Galerkin", "R2 & Paper II binary Gaunt",
            "R3 & Renormalization scale", "R4 & Cavity representation level")
    require(all(row in text for row in rows), "Regulator definitions differ in the manuscript")
    for path in COMPANIONS:
        require(r"\suite{" + path + "}" in text, f"Missing companion path {path}")


def check_sequestered_and_holst():
    text = manuscript()
    seq_s1 = pinned_json("exploratory/wave57_b1_sequestered_diamond_cc/results/s1.json")
    audit_p2 = pinned_json("exploratory/wave57_audit_x_b1_sequestered_diamond_cc/results/probe2_s1_s2.json")
    audit_p3 = pinned_json("exploratory/wave57_audit_x_b1_sequestered_diamond_cc/results/probe3_s3_cosmology.json")
    shifts = seq_s1["shifts"]
    require(shifts["sweep_decades"] == audit_p2["s1"]["shifts"]["decades"] == 120
            and shifts["global_max_residual"] == shifts["flux_max_residual"] == 0
            and audit_p2["s1"]["shifts"]["global_max_residual"]
            == audit_p2["s1"]["shifts"]["flux_max_residual"] == 0,
            "Causal-diamond shift subtraction differs")
    bench = audit_p2["s1"]["benchmark_a0_to_a1"]
    require(f"{bench['ew_pre_ratio']:.3e}" == "-1.459e+56"
            and f"{bench['qcd_pre_ratio']:.3e}" == "-6.375e+43",
            "Phase-transition backreaction ratios differ")
    orb = audit_p2["asymmetric_orbifold_stress_test"]
    chiral = {row["name"]: row for row in orb["chiral_models"]}
    require(chiral["Z3_chiral_A_generic_T5"]["a0"] == -654
            and chiral["Z3_chiral_A_generic_T5"]["a0_mod_8"] == 2
            and chiral["Z3_chiral_A_generic_T5"]["analytic_twisted_tachyon_free"] is True
            and chiral["Z3_chiral_A_5enh_T5"]["a0"] == -634
            and chiral["Z3_chiral_A_5enh_T5"]["a0_mod_8"] == 6
            and chiral["Z3_chiral_A_5enh_T5"]["analytic_twisted_tachyon_free"] is True
            and orb["any_model_hits_minus_129"] is False,
            "Chiral orbifold spectrum differs")
    sweep = orb["real_fermion_boson_z2_sweep"]
    require(sweep["total_level_matched_configs"] == 1512
            and sweep["a0_mod_2_values"] == [0],
            "Real Z2 twist parity sweep differs")
    desy5 = audit_p3["stress_3a_uncapped_and_cosine"]["DESY5"]
    coupled = audit_p3["stress_3b_coupled_theta_rd"]["camb_calibrated_zdrag"]["DESY5"]
    require(f"{desy5['cpl_chi2'] - desy5['lcdm_chi2']:.3f}" == "-14.138"
            and f"{desy5['cosine_positive_Vbase_opt']['delta_chi2']:.3f}" == "-11.045"
            and f"{desy5['cosine_positive_Vbase_opt']['gap_to_cpl']:.3f}" == "3.093"
            and f"{desy5['cosine_ads_offset_Vbase_opt']['delta_chi2']:.3f}" == "-11.392"
            and f"{desy5['cosine_ads_offset_Vbase_opt']['gap_to_cpl']:.3f}" == "2.746"
            and f"{coupled['thawing']['delta_chi2']:.3f}" == "-9.501"
            and f"{coupled['cpl']['delta_chi2']:.3f}" == "-15.421",
            "Dark-energy likelihood benchmarks differ")
    holst_phys = pinned_json("exploratory/wave57_audit_x_b5_master_holst_action_frg/results/physics.json")
    holst_frg = pinned_json("exploratory/wave57_audit_x_b5_master_holst_action_frg/results/frg.json")
    holst_tamper = pinned_json("exploratory/wave57_audit_x_b5_master_holst_action_frg/results/tamper.json")
    holst_exec = pinned_json("exploratory/wave57_audit_x_b5_master_holst_action_frg/results/execution.json")
    require(all(holst_phys["m1"]["checks"].values()), "Palatini-Holst symbolic checks differ")
    su2 = holst_phys["m3"]["collider"]["SU2"]
    require(f"{su2['elp_4pi_cross_TeV']:.5e}" == "5.33363e+16"
            and f"{su2['elp_2pi_cross_TeV']:.5e}" == "3.77145e+16"
            and su2["elp_4pi_cross_TeV"] / Decimal(40) > Decimal("1e15"),
            "Axial-torsion contact scale differs")
    ring = holst_phys["m3"]["ringdown"]
    require(all(f"{ring[ev]['f_c_ext_Hz']:.5e}" == "5.87150e+41"
                for ev in ("GW150914", "GW190521", "GW250114"))
            and f"{ring['GW190521']['f_c_nonext_Hz']:.3f}" == "16.941"
            and f"{ring['GW250114']['f_c_nonext_Hz']:.3f}" == "37.817"
            and f"{ring['GW150914']['f_c_nonext_Hz']:.3f}" == "38.258",
            "Ringdown corner frequency controls differ")
    require(holst_frg["xi_sum"] == Decimal("38.3")
            and abs(holst_frg["B_mat_plateau"] - Decimal("280.8")) < Decimal("1e-9")
            and abs(holst_frg["ladder_Btot"]["2.43536e+19"]["plateau"] - Decimal("234.8")) < Decimal("1e-9")
            and all(holst_frg["roots"][f"{cutoff}/{closure}/plateau"] == []
                    for cutoff in ("litim", "exponential")
                    for closure in ("one_loop", "matched", "type_I"))
            and holst_tamper["counterfactuals"]["physical_sign"]["verdict"] == "MASTER_HOLST_OBSTRUCTED"
            and holst_exec["verdict"] == "REFUTED",
            "Palatini-Holst flow-sign obstruction differs")
    phrases = (
        "$120$ decades",
        r"$-1.459\times10^{56}$",
        r"$-6.375\times10^{43}$",
        r"$a_0=-654\equiv 2\pmod 8$",
        r"$a_0=-634\equiv 6\pmod 8$",
        r"$1{,}512$ nontrivial level-matched real $\mathbb Z_2$ twists",
        r"$\Delta\chi^2=-14.138$",
        r"$\Delta\chi^2=-11.392$",
        r"$+2.746$",
        r"$\Delta\chi^2=-9.501$",
        r"$\Delta\chi^2=-15.421$",
        "non-minimal curvature-coupled dark energy",
        r"$5.33363\times10^{16}\,\mathrm{TeV}$",
        r"$5.87150\times10^{41}\,\mathrm{Hz}$",
        r"$16.941$ to $38.258\,\mathrm{Hz}$",
        r"$4\xi_H+\xi_S=38.3$",
        r"$B_{\rm mat}=+280.8$",
        r"$B_{\rm tot}=+234.8$",
        "Reggeized scattering and finite $SU(2)_k$ corner dynamics",
    )
    require(all(phrase in text for phrase in phrases),
            "Sequestered dark-energy or Palatini-Holst prose differs from pinned receipts")


def check_roman():
    require("They provide neither cosmological nor microlensing exclusions." in manuscript(),
            "Roman inference scope differs")
    return roman.check()


def check_custody():
    chain = set(run("git", "rev-list", "HEAD").decode().splitlines())
    require(BASE in chain and not chain.intersection(EXCLUDED), "Commit ancestry differs")
    root = HERE.parent
    commits = run("git", "log", "--full-history", "--no-merges", "--format=%H",
                  f"{BASE}..HEAD", "--", "paper5", cwd=root).decode().splitlines()
    require(commits, "No Paper V commits since the pinned base")
    for commit in commits:
        changed = run("git", "diff-tree", "--no-commit-id", "--no-renames", "--name-only",
                      "-r", "-z", commit, cwd=root).rstrip(b"\0").split(b"\0")
        require(all(path.startswith(b"paper5/") for path in changed),
                f"Paper V commit {commit} changes a path outside paper5/")
    require(not run("git", "status", "--porcelain", "-z", "--untracked-files=all",
                    "--", "paper5", cwd=root), "Paper V has uncommitted changes")


def check_figure(stem):
    figure = HERE / "figures" / stem
    pdf = figure.with_suffix(".pdf")
    fonts = run("pdffonts", str(pdf)).decode().splitlines()[2:]
    require(fonts, f"No text fonts in {pdf.name}")
    for row in fonts:
        fields = row.split()
        font = fields[0].split("+")[-1]
        require(font in {"ArialMT", "Arial-BoldMT"} and fields[-5] == "yes",
                f"Unexpected or unembedded font {font} in {pdf.name}")
    require(len(run("pdfimages", "-list", str(pdf)).splitlines()) == 2,
            f"Embedded raster in {pdf.name}")
    svg = figure.with_suffix(".svg")
    require(not re.search(rb"<(?:\w+:)?image\b", svg.read_bytes()), f"Embedded raster in {svg.name}")
    png = figure.with_suffix(".png").read_bytes()
    require(png.startswith(b"\x89PNG\r\n\x1a\n")
            and b"pHYs\x00\x00\x2e\x23\x00\x00\x2e\x23\x01" in png,
            f"PNG is missing 300-dpi metadata for {stem}")


def check_hygiene():
    for path in HERE.rglob("*"):
        require(path.name not in {"__pycache__", ".pytest_cache"}
                and path.suffix not in {".pyc", ".aux", ".bbl", ".blg", ".log", ".out"},
                f"Unexpected build output {path.relative_to(HERE)}")
        if not path.is_file():
            continue
        name = path.relative_to(HERE)
        raw = path.read_bytes()
        require(RESERVED not in raw, f"Reserved token in {name}")
        if path.suffix == ".pdf":
            content = run("pdftotext", str(path), "-").decode()
        elif path.suffix in TEXT:
            content = raw.decode("utf-8")
            require(not DASHES.search(content), f"Non-ASCII dash in {name}")
        else:
            continue
        require(RESERVED not in content.lower().encode(), f"Reserved token in text of {name}")
        for rule in (NUMBERED_JARGON, EDITORIAL, PRIVATE):
            match = rule.search(content)
            require(match is None, f"{name}: {match.group() if match else ''}")


def build_pdf(target):
    for name in (f"{PAPER}.tex", "references_ncqg.bib", "data/roman_s3_counts.tex",
                 *(f"figures/{stem}.pdf" for stem in FIGURES)):
        out = target / name
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(HERE / name, out)
    env = {**os.environ, "SOURCE_DATE_EPOCH": "1796860800", "FORCE_SOURCE_DATE": "1"}
    latex = ("pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"{PAPER}.tex")
    run(*latex, cwd=target, env=env)
    bibliography = run("bibtex", PAPER, cwd=target, env=env).decode()
    run(*latex, cwd=target, env=env)
    run(*latex, cwd=target, env=env)
    log = (target / f"{PAPER}.log").read_text(encoding="utf-8")
    diagnostics = re.findall(r"^.*(?:Warning|Overfull|Underfull|^!).*$", log, re.MULTILINE)
    require(not diagnostics, "\n".join(diagnostics))
    require("Warning" not in bibliography, bibliography)
    return target / f"{PAPER}.pdf"


def check_pdf():
    with tempfile.TemporaryDirectory(prefix="paper5-latex-") as scratch:
        rebuilt = build_pdf(Path(scratch))
        saved = HERE / rebuilt.name
        require(rebuilt.read_bytes() == saved.read_bytes(), "Publication PDF differs from clean rebuild")
    require(len(run("pdfimages", "-list", str(saved)).splitlines()) == 2,
            "Publication PDF contains an embedded raster")
    info = run("pdfinfo", str(saved)).decode()
    return int(re.search(r"^Pages:\s+(\d+)", info, re.MULTILINE)[1])


def check():
    check_custody()
    check_formal()
    check_physics()
    check_sequestered_and_holst()
    check_roman()
    check_hygiene()
    formats = {".pdf", ".svg", ".png"}
    expected = {f"{stem}{suffix}" for stem in FIGURES for suffix in formats}
    actual = {file.name for file in (HERE / "figures").iterdir() if file.suffix in formats}
    require(actual == expected, "Unexpected figure inventory")
    for stem in FIGURES:
        check_figure(stem)
    pages = check_pdf()
    print(f"Verified the reconciled ledger, offline Roman inventory, six vector figures and {pages} pages.")
    print("The publication PDF reproduced byte for byte with a clean final LaTeX and BibTeX build.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--build", action="store_true")
    if parser.parse_args().check:
        check()
    else:
        with tempfile.TemporaryDirectory(prefix="paper5-latex-") as scratch:
            pdf = build_pdf(Path(scratch))
            shutil.copyfile(pdf, HERE / pdf.name)


if __name__ == "__main__":
    try:
        main()
    except ValueError as error:
        print(error, file=sys.stderr)
        raise SystemExit(1)
