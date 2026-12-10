"""Offline custody, evidence, and manuscript build checks."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True

from audit_prose import CATEGORIES, scan

BASE = "09fb05bf13a8d0df4755512c61eb9338217d6476"
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
STAGING = Path("exploratory/ncqg_papers_v2_staging")
MIRROR = Path("artifacts/ncqg-papers-v2-staging-2026-12-10")
DIRECTORY = Path(__file__).resolve().parent
PAPERS = {"paper1": 8, "paper4": 8}
FIGURES = {
    **{f"paper1_v2/figures/{name}": f"paper1/figs/{name}" for name in (
        "review_01_causal_diamond.pdf", "review_02_state_count.pdf",
        "review_03_two_loop_budget.pdf", "review_04_graviton_spectrum.pdf",
    )},
    "paper4_v2/figures/entropy_ceiling.pdf":
        "paper4_4d_graviton_bootstrap/figs/sprint2_f3_fig3_bh_entropy_ceiling.pdf",
    "paper4_v2/figures/elastic_core.pdf":
        "paper4_4d_graviton_bootstrap/figs/sprint2_f3_fig4_nonproj_zebra_dissolution.pdf",
}
TEX_FAILURE = re.compile(
    r"^!|(?:LaTeX|Package \S+|Class \S+) Warning|Overfull \\[hv]box|Underfull \\[hv]box",
    re.MULTILINE,
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def sha(data):
    return hashlib.sha256(data).hexdigest()


def sha_file(path):
    return sha(path.read_bytes())


def inventory(directory):
    require(directory.is_dir(), f"missing tree {directory}")
    files = {}
    for path in sorted(directory.rglob("*")):
        require(not path.is_symlink(), f"unexpected symlink {path}")
        if path.is_file():
            files[path.relative_to(directory).as_posix()] = sha_file(path)
    return files


def custody(repo):
    history = set(git(repo, "rev-list", "HEAD").decode().splitlines())
    require(BASE in history, "pinned base missing from history")
    require(git(repo, "rev-parse", "--is-shallow-repository").strip() == b"false",
            "ancestry check needs a non-shallow checkout")
    for commit in FORBIDDEN:
        present = subprocess.run(
            ["git", "-C", str(repo), "cat-file", "-e", f"{commit}^{{commit}}"],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False,
        )
        if present.returncode == 0:
            require(commit not in history, f"forbidden ancestor {commit}")
        else:
            require(commit not in history, f"unreadable ancestor {commit}")
    commits = git(repo, "rev-list", "--first-parent", "--reverse", f"{BASE}..HEAD").splitlines()
    if commits:
        first_parent = git(repo, "rev-parse", commits[0].decode() + "^").decode().strip()
        require(first_parent == BASE, "first staged commit does not descend directly from base")
    changes = git(repo, "diff", "--name-only", "-z", BASE)
    committed = git(repo, "log", "--format=", "--name-only", "-z", f"{BASE}..HEAD")
    untracked = git(repo, "ls-files", "--others", "--exclude-standard", "-z")
    for value in (changes + committed + untracked).decode().split("\0"):
        if value:
            parts = Path(value).parts
            require(parts[:len(STAGING.parts)] == STAGING.parts
                    or parts[:len(MIRROR.parts)] == MIRROR.parts, f"out-of-scope path {value}")


def archive_values(data, selectors):
    selected = {}
    for label, keys in selectors.items():
        value = data
        for key in keys:
            value = value[key]
        if label == "tree_scorecard":
            value = [{k: row[k] for k in ("family", "group", "verdict")} for row in value]
        if label == "form_factor_models":
            value = [{k: row[k] for k in
                      ("name", "category", "overall_uv_causal_unitary_pass", "gate_iv")}
                     for row in value]
        selected[label] = value
    return selected


def check_evidence(repo, directory, archive_root=None):
    chain = json.loads((directory / "evidence.json").read_text())
    values = {name: value for row in chain for name, value in row["values"].items()}
    if archive_root:
        for row in chain:
            data = (archive_root / row["archive_path"]).read_bytes()
            require(sha(data) == row["source_sha256"], f"archive digest {row['archive_path']}")
            require(archive_values(json.loads(data), row["selectors"]) == row["values"],
                    f"archive extraction {row['archive_path']}")
    scorecard = values["tree_scorecard"]
    excluded = [r for r in scorecard if r["group"] != "Control"]
    require(len(scorecard) == 14 and len(excluded) == 12 and values["no_nonstring_pass"]
            and sum(r["verdict"] == "KLT_OBSTRUCTED_ONLY" for r in excluded) == 2
            and all(r["verdict"] in {"KLT_OBSTRUCTED_ONLY", "RULED_OUT"} for r in excluded),
            "tree-scorecard scope mismatch")

    catalog = values["form_factor_models"]
    candidates = [r for r in catalog if not r["category"].startswith("control_")]
    string_control = next(r for r in catalog if r["name"] == "VS_typeII")
    require(len(catalog) == 24 and len(candidates) == 17
            and not any(r["overall_uv_causal_unitary_pass"] for r in candidates)
            and f"{string_control['gate_iv']['disp_contour_deficit_rel']:.2e}" == "1.04e-06",
            "form-factor counts or control mismatch")
    require(round(values["initial_penalty"], 4) == 0.9622
            and round(values["vertex_penalty"], 4) == 1.8003
            and round(values["centroid_limit_over_width"], 3) == 5.013
            and values["causal_set_winding"] == 1
            and [round(v, 2) for v in values["causal_set_zero"]] == [25.38, 3.80],
            "propagator or pulse benchmark mismatch")
    bracket = values["refined_entropy_brackets"]["ir_rs_plus_uv"]
    require(round(bracket["m_over_mpl_std_max"], 4) == 0.6016
            and round(bracket["m_over_mpl_red_max"], 4) == 3.0161
            and round(bracket["gn_max_feas"], 5) == 0.36194
            and round(bracket["gn_min_infeas"], 5) == 0.36486
            and bracket["farkas_gap_infeas"] > 0, "entropy bracket mismatch")
    gaunt = json.loads(git(repo, "show", BASE + ":exploratory/"
                          "wave53_b5_regulator_dictionary/results/pillar_b5a.json"))
    rows = [r for r in gaunt["spin2_tensor_residuals"] if r["L"] in {2, 3}]
    require(len(rows) == 2 and all(
        r["quartic_s4_channel"]["relative_missing_sq"] == "1" for r in rows
    ), "spin-four projection witness mismatch")
    for name, old_path in FIGURES.items():
        require((directory / name).read_bytes() == git(repo, "show", f"{BASE}:{old_path}"),
                f"vector figure differs from archive: {name}")


def build(directory, paper, *, replace=False):
    source = directory / f"{paper}_v2"
    stem = f"{paper}_ncqg_v2"
    with tempfile.TemporaryDirectory(prefix=".build-", dir=directory) as temp:
        target = Path(temp)
        for file in (f"{stem}.tex", "references.bib"):
            shutil.copy2(source / file, target)
        shutil.copytree(source / "figures", target / "figures")
        env = dict(os.environ, SOURCE_DATE_EPOCH="1796860800", FORCE_SOURCE_DATE="1")

        def run(*command):
            result = subprocess.run(command, cwd=target, env=env, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, encoding="utf-8", check=False)
            require(result.returncode == 0, f"{command[0]} failed:\n{result.stdout}")
            return result.stdout

        run("pdflatex", "-halt-on-error", "-interaction=nonstopmode", f"{stem}.tex")
        bibliography = run("bibtex", stem)
        require("Warning--" not in bibliography, bibliography)
        for _ in range(2):
            run("pdflatex", "-halt-on-error", "-interaction=nonstopmode", f"{stem}.tex")
        log = (target / f"{stem}.log").read_text(encoding="utf-8")
        bad = [line for line in log.splitlines() if TEX_FAILURE.search(line)]
        require(not bad, f"{stem} final build:\n" + "\n".join(bad))

        pdf = target / f"{stem}.pdf"
        published = source / pdf.name
        info = run("pdfinfo", str(pdf))
        pages = int(re.search(r"^Pages:\s+(\d+)", info, re.MULTILINE).group(1))
        require(pages == PAPERS[paper], f"{stem}: expected {PAPERS[paper]} pages, got {pages}")
        if replace:
            shutil.copy2(pdf, published)
        else:
            live = run("pdftotext", "-layout", str(pdf), "-")
            archived = run("pdftotext", "-layout", str(published), "-")
            require(live.split() == archived.split(), f"{stem}: committed PDF differs from rebuild")
            require(sha_file(published) == json.loads(
                (directory / "reviewed_pdfs.json").read_text()
            )[published.name], f"{stem}: committed PDF differs from visually reviewed PDF")
        return pages


def check(repo, directory, archive_root):
    custody(repo)
    print(f"Custody PASS base={BASE}, forbidden ancestors=0, scope=PASS")
    staged = inventory(repo / STAGING)
    require(staged == inventory(repo / MIRROR), "staging and repository mirror differ")
    require(staged == inventory(directory), "executing copy differs from repository staging")
    print(f"Mirror PASS ({len(staged)} files, byte-identical)")
    check_evidence(repo, directory, archive_root)
    print("Evidence PASS (archived benchmark extracts and source figure bytes)")
    totals, failures = scan(directory)
    require(not failures, "\n".join(failures))
    print("Editorial scan PASS (" + ", ".join(f"{k}={totals[k]}" for k in CATEGORIES) + ")")
    for paper in PAPERS:
        pages = build(directory, paper)
        print(f"{paper}_ncqg_v2.pdf PASS ({pages} pages, clean final TeX/BibTeX, matches reviewed PDF)")
    print("PASS")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.add_argument("--repo", type=Path, default=DIRECTORY.parent.parent,
                        help="checkout holding the staged commit and repository mirror")
    parser.add_argument("--archive-root", type=Path, help="optional original raw artifact directory")
    args = parser.parse_args()
    try:
        check(args.repo.resolve(), DIRECTORY, args.archive_root)
    except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"FAIL: {error}\n")


if __name__ == "__main__":
    main()
