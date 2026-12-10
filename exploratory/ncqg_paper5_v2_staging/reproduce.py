"""Check the staged review edition against pinned, local source evidence."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import audit_prose

HERE = Path(__file__).resolve().parent
LANE = Path("exploratory/ncqg_paper5_v2_staging")
MIRROR = Path("artifacts/ncqg-paper5-v2-staging-2026-12-10")
PAPER = "paper5_ncqg_v2"
BASE = "394f6a2742ebc0e2dd08cf0f27d214cb95a1a30c"
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
STRICT = re.compile(
    r"\bW\d+|\bPR\s*#|Wave\s+\d+|Track\s+\d+|Attack\b|Sprint\b",
    re.IGNORECASE,
)
HOST = re.compile(r"(?:/(?:Users|home|root)/|/private/(?:tmp|var)/)")


def run(args, cwd=None, env=None):
    return subprocess.check_output(args, cwd=cwd, env=env, stderr=subprocess.STDOUT)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def ancestry(repo):
    def git(*args):
        return run(["git", "-C", str(repo), *args]).decode().strip()

    chain = set(git("rev-list", "HEAD").splitlines())
    require(BASE in chain, "Pinned base missing from checkout ancestry")
    objects = {}
    for sha in FORBIDDEN:
        probe = subprocess.run(
            ["git", "-C", str(repo), "cat-file", "-e", f"{sha}^{{commit}}"],
            stderr=subprocess.DEVNULL, check=False,
        )
        objects[sha] = probe.returncode == 0
        require(sha not in chain, f"Excluded ancestor: {sha}")
    for commit in git("rev-list", f"{BASE}..HEAD", "--", str(LANE), str(MIRROR)).splitlines():
        changed = git("diff-tree", "--no-commit-id", "--name-only", "-r", commit).splitlines()
        require(bool(changed) and all(
            Path(name).is_relative_to(LANE) or Path(name).is_relative_to(MIRROR)
            for name in changed
        ), f"Out-of-scope paths in staging commit {commit}")
    return objects


def digest(blob):
    return sha256(blob).hexdigest()


def inventory(directory):
    return {p.relative_to(directory).as_posix(): digest(p.read_bytes())
            for p in sorted(directory.rglob("*")) if p.is_file()}


def source_register(repo):
    register = json.loads((HERE / "source_register.json").read_bytes())
    require(register["base"] == BASE, "Unexpected source revision")
    for path, expected in register["source_sha256"].items():
        blob = run(["git", "-C", str(repo), "show", f"{BASE}:{path}"])
        require(digest(blob) == expected, f"Source digest mismatch: {path}")
    theorem_total = register["theorems"]["historical_tally"]
    for row in register["theorems"]["public_sources"]:
        raw = run(["git", "-C", str(repo), "show", f"{BASE}:{row['path']}"])
        count = len(re.findall(rb"^theorem\s", raw, re.MULTILINE))
        require(count == row["public_count"], f"Declaration tally mismatch: {row['path']}")
        theorem_total += count
    require(theorem_total == register["theorems"]["total"] == 9319,
            "Public theorem total changed")
    return len(register["source_sha256"])


def editorial(directory):
    totals, findings = audit_prose.scan(directory, include_pdfs=True)
    require(not findings, "\n".join(findings))
    strict_hits = []
    for path in sorted(directory.rglob("*")):
        require(path.name != "__pycache__" and path.suffix != ".pyc",
                f"Unexpected Python cache: {path.name}")
        require(not STRICT.search(path.name), f"Unclean filename: {path.name}")
        require(not list(audit_prose.findings(path.stem, path.suffix)),
                f"Unclean filename: {path.name}")
        if path.suffix == ".pdf":
            content = run(["pdftotext", str(path), "-"]).decode()
        elif path.suffix in {".md", ".tex", ".bib", ".svg", ".json", ".py"}:
            content = path.read_text(encoding="utf-8")
        else:
            continue
        require(not HOST.search(content), f"Host path in {path.name}")
        if path.suffix in {".md", ".tex", ".bib", ".pdf"}:
            strict_hits.extend(f"{path.name}: {match.group()}" for match in STRICT.finditer(content))
    require(not strict_hits, "\n".join(strict_hits))
    return dict(totals)


def pdf_checks(pdf, figure):
    fonts = run(["pdffonts", str(pdf)]).decode().splitlines()[2:]
    require(bool(fonts), f"Missing text fonts in {pdf.name}")
    names = set()
    for row in fonts:
        parts = row.split()
        name = parts[0].split("+")[-1]
        names.add(name)
        require(parts[-5] == "yes", f"Unembedded font in {pdf.name}: {name}")
        require(name in {"ArialMT", "Arial-BoldMT"} or (not figure and "Type 1 " in row),
                f"Unexpected font in {pdf.name}: {name}")
    require(len(run(["pdfimages", "-list", str(pdf)]).decode().splitlines()) == 2,
            f"Embedded raster in {pdf.name}")
    return names


def build_paper(source, target):
    target.mkdir(parents=True, exist_ok=True)
    for suffix in (".tex", ".bib"):
        name = f"{PAPER}{suffix}" if suffix == ".tex" else "references.bib"
        shutil.copyfile(source / name, target / name)
    (target / "figures").mkdir(exist_ok=True)
    for figure in (source / "figures").glob("*.pdf"):
        shutil.copyfile(figure, target / "figures" / figure.name)
    env = {**os.environ, "SOURCE_DATE_EPOCH": "1796860800"}
    latex = ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", f"{PAPER}.tex"]
    run(latex, target, env)
    bibtex_log = run(["bibtex", PAPER], target, env).decode()
    run(latex, target, env)
    run(latex, target, env)
    log = (target / f"{PAPER}.log").read_text(encoding="utf-8")
    require(not re.search(r"Warning|Overfull|Underfull|^!", log, re.MULTILINE),
            "Final LaTeX log contains diagnostics")
    require("Warning" not in bibtex_log, "BibTeX log contains diagnostics")
    return target / f"{PAPER}.pdf"


def render(pdf, directory):
    directory.mkdir(parents=True, exist_ok=True)
    run(["pdftoppm", "-r", "300", "-png", str(pdf), str(directory / "page")])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.add_argument("--repo", type=Path, default=HERE)
    args = parser.parse_args()
    repo = Path(run(["git", "-C", str(args.repo), "rev-parse", "--show-toplevel"]).decode().strip())
    present = ancestry(repo)
    require(inventory(repo / LANE) == inventory(repo / MIRROR), "Staged trees differ")
    manifest = json.loads((HERE / "review_sha256.json").read_bytes())
    actual = inventory(HERE)
    actual.pop("review_sha256.json")
    require(actual == manifest, "Review file digest inventory differs")
    sources = source_register(repo)
    editorial_totals = editorial(HERE)
    paper = HERE / "paper5_v2"
    figures = sorted((paper / "figures").glob("*.pdf"))
    require(len(figures) == 6, "Expected six figure PDFs")
    for fig in figures:
        pdf_checks(fig, True)
    pdf = paper / f"{PAPER}.pdf"
    pdf_checks(pdf, False)
    metadata = run(["pdfinfo", str(pdf)]).decode()
    pages = int(re.search(r"^Pages:\s+(\d+)$", metadata, re.MULTILINE)[1])
    require(10 <= pages <= 14, "Paper page count is out of bounds")
    with tempfile.TemporaryDirectory(prefix="paper-five-review-") as scratch:
        temp = Path(scratch)
        run([sys.executable, "-B", "-W", "error", str(paper / "figures/make_paper5_figures.py"),
             "--check", "--repo", str(repo)])
        rebuilt = build_paper(paper, temp / "build")
        require(rebuilt.read_bytes() == pdf.read_bytes(), "Paper PDF does not reproduce byte for byte")
        render(rebuilt, temp / "pages")
        require(inventory(temp / "pages") == inventory(paper / "page_previews"),
                "300-dpi page previews differ from clean build")
    print(f"Verified {len(manifest)} staged files, {sources} pinned inputs, six vector figures "
          f"and {pages} 300-dpi pages. Strict scan: 0 hits.")
    print("Editorial scan:", editorial_totals)
    print(f"Excluded ancestors: 0/{len(FORBIDDEN)}. Objects visible in checkout: {sum(present.values())}.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, subprocess.CalledProcessError) as error:
        if isinstance(error, subprocess.CalledProcessError):
            print(error.output.decode(errors="replace"), file=sys.stderr)
        raise SystemExit(str(error))
