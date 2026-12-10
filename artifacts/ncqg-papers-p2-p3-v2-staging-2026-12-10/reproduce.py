"""Rebuild the two reading editions and check their evidence and custody."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from fractions import Fraction

from audit_prose import CATEGORIES, scan

BASE = "8ec90309740384d82a0f73a9f27a85a760d7531b"
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
STAGING = "exploratory/ncqg_papers_p2_p3_v2_staging"
MIRROR = "artifacts/ncqg-papers-p2-p3-v2-staging-2026-12-10"
DIRECTORY = Path(__file__).resolve().parent
PAPERS = ("paper2", "paper3")
ARCHIVES = {
    "angular_source": "exploratory/wave53_b5_regulator_dictionary/results/pillar_b5a.json",
    "angular_audit": "exploratory/wave53_audit_x_b5_regulator_dictionary/results/independent.json",
    "scattering": "paper2/verification/bondi_sachs_4pt_results.json",
    "occupation": "paper2/verification/projection_defects_results.json",
    "evolution": "paper2/verification/wave5_20261129/results_dynamical_collapse_page_curated.json",
    "cavity": "paper2/verification/wave5_20261129/results_unified_action_hmc_curated.json",
}
RESPONSE = "paper2/reports/quantum-bridge/collected-third-continuation-result.md"
REPORT = "exploratory/bmn_3mat_kms_bootstrap/report.md"
DICTIONARY_REPORT = "exploratory/wave53_audit_x_b5_regulator_dictionary/report.md"
SNAPSHOTS = {
    "results_3mat_bmn_kms.json": (
        "5828a135db23e9b44f1dae14b3ca691ec13ad4c671a5430acd661f576b144cb6",
        "ad42485d3b6e118c846020a7e77d26f395b635beb735fec6cc3b3b3cea02eec9",
    ),
    "results_su2_3mat_ed.json": (
        "2c89a65b6b4c0626526d9d333f88779b0b460fff0730a4bdb517d509b05ad44c",
        "2c89a65b6b4c0626526d9d333f88779b0b460fff0730a4bdb517d509b05ad44c",
    ),
}
FIGURES = {
    "paper2": (
        "fig1_scattering_and_ablations.pdf",
        "fig3_projection_defects.pdf",
        "fig14_dynamical_collapse_qnm_and_page_curve.pdf",
    ),
    "paper3": (
        "fig3_3mat_coset_and_pure_ym.pdf",
        "fig4_bmn_fuzzy_nucleation_melting.pdf",
        "fig5_su3_interblock_veff.pdf",
    ),
}
TEX_FAILURE = re.compile(
    r"^!|(?:LaTeX(?: Font)?|Package \S+|Class \S+|pdfTeX) Warning|(?:Overfull|Underfull) \\[hv]box", re.I | re.M
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def sha(data):
    return hashlib.sha256(data).hexdigest()


def inventory(directory):
    require(directory.is_dir(), f"missing tree: {directory.name}")
    files = {}
    for path in sorted(directory.rglob("*")):
        name = path.relative_to(directory).as_posix()
        require(not path.is_symlink() and "__pycache__" not in path.parts,
                f"unexpected entry: {name}")
        if path.is_file():
            files[name] = sha(path.read_bytes())
    return files


def is_lane(path):
    return path.startswith((STAGING + "/", MIRROR + "/"))


def custody(repo):
    require(git(repo, "rev-parse", "--is-shallow-repository").strip() == b"false",
            "ancestry check requires a full checkout")
    history = set(git(repo, "rev-list", "HEAD").decode().splitlines())
    require(BASE in history, "pinned base missing from history")
    for commit in FORBIDDEN:
        subprocess.run(["git", "-C", str(repo), "cat-file", "-e", f"{commit}^{{commit}}"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
        require(commit not in history, f"forbidden ancestor {commit}")
    require(inventory(repo / STAGING) == inventory(repo / MIRROR),
            "staging and repository mirror differ")
    commits = git(repo, "rev-list", "--full-history", f"{BASE}..HEAD",
                  "--", STAGING, MIRROR).decode().splitlines()
    for commit in commits:
        names = git(repo, "diff", "--no-renames", "--name-only", "-z",
                    f"{commit}^1", commit).decode().split("\0")
        if any(is_lane(name) for name in names):
            require(all(is_lane(name) for name in names if name),
                    f"out-of-scope paths in lane commit {commit}")


def archived(repo, path):
    return git(repo, "show", f"{BASE}:{path}")


def angular_table(data):
    lines = [r"\begin{tabular}{@{}rrrr@{}}", r"\toprule",
             r"$L$ & Scalar & Spin, $s=0$ & Spin, $|s|=4$ \\", r"\midrule"]
    for scalar, spin in zip(data["scalar_boundary_residuals"],
                            data["spin2_tensor_residuals"], strict=True):
        require(scalar["L"] == spin["L"], "unequal angular bands")
        channels = (scalar["quartic"], spin["quartic_s0_channel"], spin["quartic_s4_channel"])
        entries = [f"{float(Fraction(row['relative_missing_sq'])):.6f}" for row in channels]
        lines.append(" & ".join([str(scalar["L"]), *entries]) + r" \\")
    return "\n".join([*lines, r"\bottomrule", r"\end{tabular}", ""])


def subset(value, source):
    """Check recursive containment, with exact equality for selected scalar values."""
    if type(value) is not type(source):
        return False
    if isinstance(value, dict):
        return value.keys() <= source.keys() and all(subset(v, source[k]) for k, v in value.items())
    if isinstance(value, list):
        return len(value) == len(source) and all(subset(v, s) for v, s in zip(value, source))
    return value == source


def evidence(repo, directory):
    rows = {}
    data = {}
    for name, path in ARCHIVES.items():
        raw = archived(repo, path)
        data[name] = json.loads(raw)
        rows[name] = {"path": path, "sha256": sha(raw)}
    for report, fragments in (
        (RESPONSE, ["4,044 required checks and zero failures", "2,648", "256 intervals",
                    "does not certify total"]),
        (REPORT, ["99,124", "15.7563", "100.94", "4.8645", "-1.4995"]),
        (DICTIONARY_REPORT, ["4,518 cubic projections", "5741/300125", "27/175", "11.95%"]),
    ):
        raw = archived(repo, report)
        require(all(x in raw.decode() for x in fragments), f"report extract absent: {report}")
        rows[report] = {"sha256": sha(raw), "fragments": fragments}
    for name, (original, staged) in SNAPSHOTS.items():
        raw = (directory / "evidence_sources" / name).read_bytes()
        require(sha(raw) == staged, f"snapshot changed: {name}")
        data[name] = json.loads(raw)
        rows[name] = {"path": f"evidence_sources/{name}", "sha256": staged,
                      "original_sha256": original}
    independent = data["angular_audit"]["A"]
    angular = data["angular_source"]
    keys = ("scalar_boundary_residuals", "scalar_fixed_P2_residuals",
            "spin2_tensor_residuals", "spin2_fixed_l2_residuals")
    for key in keys:
        for own, prior in zip(independent[key], angular[key], strict=True):
            for channel, row in own.items():
                if isinstance(row, dict) and channel in prior:
                    for field in ("full", "missing", "projected", "relative_missing_sq"):
                        require(Fraction(row[field]) == Fraction(prior[channel][field]),
                                f"regulator disagreement: {key}, {channel}, {field}")
    require(independent["bandlimits"] == [2, 3, 4, 6, 8, 12, 16]
            and sum(v["cubic_pairs_checked"] for v in independent["bandlimit_window"]) == 4518
            and not any(v["cubic_mismatches"] for v in independent["bandlimit_window"]),
            "wrong angular sample or cubic control")
    rows["angular_audit"]["values"] = {"A": {k: independent[k] for k in (
        *keys, "bandlimits", "bandlimit_window", "associator_L2_P2_P2_P1", "counterexamples")}}
    selections = {
        "scattering": ("nonlinear_bondi_sachs_identity", "monomial_counts_F0_0",
                       "kinematic_set_K", "corrected_action_F0_0", "corrected_action_F0_1", "ablations"),
        "occupation": ("prop2_occupation_budget_resolvent", "prop3_lorentz_compression_defect"),
        "evolution": ("part_4a_bondi_sachs_collapse", "part_4b_rw_zerilli_ringdown_tail",
                      "part_4c_coupled_evaporation_uq_page"),
        "cavity": ("part1b_nonquadratic_2d_pde",),
        "results_3mat_bmn_kms.json": ("feasibility_gates_g0", "g0_ablation_T1", "pure_ym_mu0_g1_kms",
                                     "bmn_mu1_g1_kms", "su3_2x2_plus_1x1_born_oppenheimer"),
        "results_su2_3mat_ed.json": ("orth_err", "g0_exact_check", "pure_ym_mu0_g1", "bmn_mu1_g1_sweep"),
    }
    for name, fields in selections.items():
        rows[name]["values"] = {key: data[name][key] for key in fields}
    for paper, figures in FIGURES.items():
        original = "paper2" if paper == "paper2" else "paper3_su3_kms"
        for figure in figures:
            path = f"{original}/figs/{figure}"
            raw = archived(repo, path)
            require((directory / f"{paper}_v2/figs/{figure}").read_bytes() == raw,
                    f"figure bytes differ: {figure}")
            rows[figure] = {"path": path, "sha256": sha(raw)}
    return rows, data, angular_table(independent)


def check_evidence(repo, directory):
    expected, sources, table = evidence(repo, directory)
    packet = json.loads((directory / "evidence.json").read_bytes())
    require(packet == expected, "evidence extraction differs from the archived selections")
    for name, row in packet.items():
        if "values" in row:
            require(subset(row["values"], sources[name]), f"source containment failed: {name}")
    require((directory / "paper2_v2/gaunt_table.tex").read_text() == table,
            "angular table differs from the independent exact records")


def build(directory, paper, *, refresh=False):
    source = directory / f"{paper}_v2"
    stem = f"{paper}_ncqg_v2"
    with tempfile.TemporaryDirectory(prefix=".build-", dir=directory) as temp:
        target = Path(temp)
        for file in (*source.glob("*.tex"), source / "references.bib"):
            shutil.copyfile(file, target / file.name)
        shutil.copytree(source / "figs", target / "figs")
        env = dict(os.environ, SOURCE_DATE_EPOCH="1796860800", FORCE_SOURCE_DATE="1")

        def run(*command):
            result = subprocess.run(command, cwd=target, env=env, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, check=False)
            require(result.returncode == 0,
                    f"{command[0]} failed:\n{result.stdout.decode(errors='replace')[-7000:]}")
            return result.stdout

        latex = ("pdflatex", "-halt-on-error", "-interaction=nonstopmode", f"{stem}.tex")
        run(*latex)
        run("bibtex", stem)
        biblog = (target / f"{stem}.blg").read_text()
        require(not re.search(r"^Warning--|^There (?:was|were) .*error", biblog, re.M), biblog)
        run(*latex)
        run(*latex)
        final = (target / f"{stem}.log").read_text()
        bad = [line for line in final.splitlines() if TEX_FAILURE.search(line)]
        require(not bad, f"{stem} final build:\n" + "\n".join(bad))
        pdf = target / f"{stem}.pdf"
        pages = int(re.search(rb"^Pages:\s+(\d+)", run("pdfinfo", pdf.name), re.M)[1])
        require(8 <= pages <= 10, f"{stem}: {pages} pages, expected 8 to 10")

        run("pdftoppm", "-r", "144", "-png", pdf.name, paper)
        rendered = sorted(target.glob(f"{paper}-*.png"), key=lambda p: int(p.stem.split("-")[-1]))
        previews = directory / "page_previews"
        pdf_path = source / pdf.name
        if refresh:
            shutil.copyfile(pdf, pdf_path)
            for old in previews.glob(f"{paper}-*.png"):
                old.unlink()
        require(len(rendered) == pages, f"{stem}: incomplete page renders")
        page_digests = {}
        for number, image in enumerate(rendered, start=1):
            published = previews / f"{paper}-{number:02}.png"
            if refresh:
                shutil.copyfile(image, published)
            require(published.read_bytes() == image.read_bytes(), f"page render differs: {published.name}")
            page_digests[published.name] = sha(image.read_bytes())
        require(pdf_path.read_bytes() == pdf.read_bytes(), f"PDF rebuild differs: {pdf_path.name}")
        return {"pages": pages, "sha256": sha(pdf.read_bytes()), "previews": page_digests}


def check(repo, directory):
    custody(repo)
    print(f"Custody PASS base={BASE}, forbidden ancestors=0")
    check_evidence(repo, directory)
    print("Evidence PASS (exact archive round-trip and six vector figure copies)")
    totals, failures = scan(directory)
    require(not failures, "\n".join(failures[:35]))
    print("Editorial scan PASS (" + ", ".join(f"{k}={totals[k]}" for k in CATEGORIES) + ")")
    reviewed = json.loads((directory / "reviewed_pdfs.json").read_bytes())
    previews = set()
    for paper in PAPERS:
        rebuilt = build(directory, paper)
        require(reviewed[paper] == rebuilt, f"review digest differs for {paper}")
        previews.update(rebuilt["previews"])
        print(f"{paper} PASS ({rebuilt['pages']} pages, clean final TeX/BibTeX, PDF and PNGs match)")
    require(set(inventory(directory / "page_previews")) == previews, "unexpected preview file")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.parse_args()
    try:
        check(DIRECTORY.parent.parent, DIRECTORY)
    except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"FAIL: {error}\n")


if __name__ == "__main__":
    main()
