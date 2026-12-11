"""Offline custody, telemetry, figure, editorial, and LaTeX verifier for Paper 0."""

from __future__ import annotations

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

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from audit_prose import CATEGORIES, scan
from make_figures import FIGURE_STEMS, build_all
from telemetry_audit import DEFAULT_BASE, verify_git_custody, verify_invariants

OWNED_DIR = Path("paper0_ai_discovery_methodology")
TEX_STEM = "paper0_ncqg_ai_methodology"
EXPECTED_PAGES = 12
SOURCE_DATE_EPOCH = "1796941320"

TEX_FAILURE = re.compile(
    r"^!|(?:LaTeX|Package \S+|Class \S+) Warning|Overfull \\[hv]box|Underfull \\[hv]box|Undefined",
    re.MULTILINE,
)
DISALLOWED_JUNK = {".aux", ".bbl", ".blg", ".log", ".out", ".pyc", ".pyo"}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def git_bytes(repo: Path, *args: str) -> bytes:
    return subprocess.check_output(["git", "-C", str(repo), *args])


def check_scope_and_cleanliness(repo: Path, base: str, directory: Path) -> None:
    verify_git_custody(repo, base)
    owned_posix = OWNED_DIR.as_posix()
    head_sha = git_bytes(repo, "rev-parse", "HEAD").decode("utf-8").strip()
    paper0_commits = [
        sha
        for sha in git_bytes(
            repo,
            "log",
            "--no-merges",
            "--format=%H",
            f"{base}..HEAD",
            "--",
            owned_posix,
        )
        .decode("utf-8")
        .splitlines()
        if sha
    ]
    if head_sha != base:
        require(
            bool(paper0_commits),
            f"no non-merge commits touching {owned_posix} in {base[:8]}..HEAD",
        )
    else:
        tracked = [
            p
            for p in git_bytes(repo, "ls-files", "-z", "--", owned_posix)
            .decode("utf-8")
            .split("\0")
            if p
        ]
        require(bool(tracked), f"no tracked files under {owned_posix}")

    for commit in paper0_commits:
        touched = git_bytes(
            repo, "diff-tree", "--no-commit-id", "--name-only", "-r", "-z", commit
        ).decode("utf-8").split("\0")
        for raw_path in touched:
            if not raw_path:
                continue
            parts = Path(raw_path).parts
            require(
                parts[: len(OWNED_DIR.parts)] == OWNED_DIR.parts,
                f"out-of-scope path in Paper 0 commit {commit[:8]}: {raw_path}",
            )

    dirty = git_bytes(repo, "status", "--porcelain", "-z", "--", owned_posix)
    require(not dirty, f"uncommitted changes under {owned_posix}")

    for path in directory.rglob("*"):
        require(not path.is_symlink(), f"unexpected symlink: {path}")
        require(
            "__pycache__" not in path.parts,
            f"disallowed __pycache__ artifact: {path}",
        )
        if path.is_file():
            require(
                path.suffix.lower() not in DISALLOWED_JUNK,
                f"disallowed build/bytecode artifact: {path.name}",
            )


def check_figure_fonts_and_rasters(fig_dir: Path) -> None:
    for stem in FIGURE_STEMS:
        pdf_path = fig_dir / f"{stem}.pdf"
        svg_path = fig_dir / f"{stem}.svg"
        png_path = fig_dir / f"{stem}.png"
        for p in (pdf_path, svg_path, png_path):
            require(p.is_file(), f"missing figure asset: {p.name}")

        fonts_out = subprocess.check_output(
            ["pdffonts", str(pdf_path)], encoding="utf-8"
        )
        font_lines = [ln for ln in fonts_out.splitlines()[2:] if ln.strip()]
        require(bool(font_lines), f"no fonts found in {pdf_path.name}")
        for line in font_lines:
            cols = line.split()
            font_name = cols[0]
            base_font = font_name.split("+", 1)[-1]
            require(
                base_font in {"ArialMT", "Arial-BoldMT"},
                f"non-Arial font {font_name!r} in {pdf_path.name}",
            )
            require(" yes " in f" {line} ", f"font not embedded in {pdf_path.name}: {line}")

        images_out = subprocess.check_output(
            ["pdfimages", "-list", str(pdf_path)], encoding="utf-8"
        )
        image_rows = [ln for ln in images_out.splitlines()[2:] if ln.strip()]
        require(
            not image_rows,
            f"unexpected raster image in {pdf_path.name}: {image_rows}",
        )

        svg_txt = svg_path.read_text(encoding="utf-8")
        require("<image" not in svg_txt, f"unexpected <image> element in {svg_path.name}")


def check_figures_reproducible(directory: Path) -> None:
    data_path = directory / "results" / "campaign_telemetry_waves1_55.json"
    fig_dir = directory / "figures"
    with tempfile.TemporaryDirectory(prefix="paper0-figcheck-") as scratch:
        rebuilt = Path(scratch)
        build_all(data_path, rebuilt)
        for stem in FIGURE_STEMS:
            for ext in ("pdf", "svg", "png"):
                name = f"{stem}.{ext}"
                require(
                    (fig_dir / name).read_bytes() == (rebuilt / name).read_bytes(),
                    f"committed figure differs from rebuild: {name}",
                )
    check_figure_fonts_and_rasters(fig_dir)


def check_latex_build(directory: Path) -> int:
    published_pdf = directory / f"{TEX_STEM}.pdf"
    require(published_pdf.is_file(), f"missing compiled PDF: {published_pdf.name}")
    reviewed = json.loads((directory / "reviewed_pdf_sha256.json").read_text(encoding="utf-8"))
    meta = reviewed[published_pdf.name]
    require(
        sha256_file(published_pdf) == meta["sha256"],
        "committed PDF digest differs from reviewed_pdf_sha256.json",
    )

    with tempfile.TemporaryDirectory(prefix="paper0-tex-") as scratch:
        work = Path(scratch)
        shutil.copy2(directory / f"{TEX_STEM}.tex", work)
        shutil.copy2(directory / "references_ncqg.bib", work)
        fig_out = work / "figures"
        fig_out.mkdir()
        for stem in FIGURE_STEMS:
            shutil.copy2(directory / "figures" / f"{stem}.pdf", fig_out)

        env = dict(
            os.environ,
            SOURCE_DATE_EPOCH=SOURCE_DATE_EPOCH,
            FORCE_SOURCE_DATE="1",
        )

        def run(*cmd: str) -> str:
            res = subprocess.run(
                cmd,
                cwd=work,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                encoding="utf-8",
                check=False,
            )
            require(res.returncode == 0, f"{cmd[0]} failed:\n{res.stdout}")
            return res.stdout

        run("pdflatex", "-halt-on-error", "-interaction=nonstopmode", f"{TEX_STEM}.tex")
        bib_out = run("bibtex", TEX_STEM)
        require("Warning--" not in bib_out and "error message" not in bib_out.lower(), bib_out)
        for _ in range(2):
            run("pdflatex", "-halt-on-error", "-interaction=nonstopmode", f"{TEX_STEM}.tex")

        log_text = (work / f"{TEX_STEM}.log").read_text(encoding="utf-8", errors="replace")
        bad_lines = [ln for ln in log_text.splitlines() if TEX_FAILURE.search(ln)]
        require(not bad_lines, "LaTeX build warnings/overfulls:\n" + "\n".join(bad_lines))

        rebuilt_pdf = work / f"{TEX_STEM}.pdf"
        info = run("pdfinfo", str(rebuilt_pdf))
        m_pages = re.search(r"^Pages:\s+(\d+)", info, re.MULTILINE)
        require(m_pages is not None, "could not read page count from pdfinfo")
        pages = int(m_pages.group(1))
        require(
            pages == EXPECTED_PAGES == meta["pages"],
            f"expected {EXPECTED_PAGES} pages, got {pages}",
        )

        rebuilt_txt = run("pdftotext", "-layout", str(rebuilt_pdf), "-")
        committed_txt = run("pdftotext", "-layout", str(published_pdf), "-")
        require(
            rebuilt_txt.split() == committed_txt.split(),
            "rebuilt PDF text differs from committed PDF",
        )
        return pages


def run_check(repo: Path, directory: Path, base: str) -> None:
    check_scope_and_cleanliness(repo, base, directory)
    print(f"Custody & scope PASS (base={base[:8]}, 4 forbidden commits absent, clean tree)")

    telemetry_path = directory / "results" / "campaign_telemetry_waves1_55.json"
    payload = json.loads(telemetry_path.read_text(encoding="utf-8"))
    verify_invariants(payload, repo, base)
    print(
        "Telemetry PASS "
        f"(tokens={payload['sqlite_telemetry']['campaign_project']['tokens']['total_io']:,}, "
        f"lean={payload['git_census']['lean_source_declarations_merged']}, "
        f"map_nodes={payload['git_census']['visual_maps_max_nodes']})"
    )

    check_figures_reproducible(directory)
    print("Figures PASS (3x PDF/SVG/PNG byte-identical, Arial-only embedded, 0 rasters)")

    totals, problems = scan(directory, include_pdfs=True)
    require(not problems, "Editorial/hygiene failures:\n" + "\n".join(problems))
    print(
        "Editorial & hygiene PASS ("
        + ", ".join(f"{k}={totals[k]}" for k in CATEGORIES)
        + ")"
    )

    pages = check_latex_build(directory)
    print(f"Manuscript PASS ({TEX_STEM}.pdf, {pages} pages, 0 warnings/overfulls, reviewed digest match)")
    print("PASS")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True)
    parser.add_argument("--repo", type=Path, default=HERE.parent)
    parser.add_argument("--base-commit", default=DEFAULT_BASE)
    args = parser.parse_args()
    try:
        run_check(args.repo.resolve(), HERE, args.base_commit)
    except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"FAIL: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
