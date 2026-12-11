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
BASE = "8ae4e25ce59094b0a9005e48bd44e8be02d71f3c"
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


def ledger(name):
    path = LEDGER / f"{name}.json"
    blob = pinned(path)
    require((HERE.parent / path).read_bytes() == blob, f"Working ledger differs from pinned {name}")
    return json.loads(blob, parse_float=Decimal)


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
    phrases = (
        "9,361 merged Pure-Init Lean 4.36.0 declarations",
        "9,379 by including 18", "zero unfinished proofs", "zero extra axioms",
        "36 of 36 live semantic mutations", "137 of 137 fail-closed outcomes",
        "all three permitted numeric spellings", "both clean controls",
        "12 of 12 pins covering 320 declarations with zero index writes",
    )
    require(all(phrase in manuscript() for phrase in phrases), "Formal prose differs from the ledger")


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
