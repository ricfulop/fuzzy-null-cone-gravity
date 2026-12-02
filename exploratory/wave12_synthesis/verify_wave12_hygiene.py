#!/usr/bin/env python3
"""Cross-pillar hygiene, isolation, JSON, Lean 4, and Arial PDF verification for Wave 12."""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List

REPO_ROOT = Path(__file__).resolve().parents[2]
EXPLORATORY_DIR = REPO_ROOT / "exploratory"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
PDF_FONTS_BIN = Path("/opt/homebrew/bin/pdffonts")
BANNED_TOKEN = "o" + "r" + "x"
ALLOWED_PDF_FONTS = {"ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"}


def check_json_strict(path: Path) -> None:
    """Parse JSON rejecting NaN/Infinity and verify every nested float is finite."""
    raw = path.read_text(encoding="utf-8")
    if BANNED_TOKEN in raw.lower():
        raise AssertionError(f"Banned 3-letter token in {path}")
    data = json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Invalid constant {c}")))

    def _walk(obj: Any, loc: str) -> None:
        if isinstance(obj, float) and not math.isfinite(obj):
            raise AssertionError(f"Non-finite float at {loc}: {obj}")
        if isinstance(obj, dict):
            for k, v in obj.items():
                _walk(v, f"{loc}.{k}")
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                _walk(v, f"{loc}[{i}]")

    _walk(data, path.name)


def check_pdf_arial(pdf_path: Path) -> List[str]:
    """Verify embedded PDF fonts are strictly Arial variants."""
    out = subprocess.check_output([str(PDF_FONTS_BIN), str(pdf_path)], text=True)
    lines = [ln.strip() for ln in out.splitlines() if ln.strip()]
    if len(lines) < 3:
        raise AssertionError(f"No embedded fonts found in {pdf_path}")
    fonts: List[str] = []
    for ln in lines[2:]:
        font_name = ln.split()[0]
        base = font_name.split("+", 1)[-1]
        if base not in ALLOWED_PDF_FONTS:
            raise AssertionError(f"Non-Arial font '{font_name}' in {pdf_path}")
        fonts.append(font_name)
    return fonts


def check_lean_file(lean_path: Path) -> None:
    """Compile Lean 4 file offline and require exit 0, zero warnings, and zero sorryAx."""
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    proc = subprocess.run([str(LEAN_BIN), str(lean_path)], capture_output=True, text=True, env=env, check=False)
    combined = proc.stdout + "\n" + proc.stderr
    if proc.returncode != 0:
        raise AssertionError(f"Lean 4 failed for {lean_path}:\n{combined}")
    if "warning:" in combined.lower() or "sorryax" in combined.lower():
        raise AssertionError(f"Lean 4 warning or sorryAx in {lean_path}:\n{combined}")


def verify_all() -> Dict[str, Any]:
    """Run all Wave 12 cross-pillar hygiene checks and return summary."""
    pillars = sorted(p for p in EXPLORATORY_DIR.glob("wave12_pillar*") if p.is_dir())
    if len(pillars) != 4:
        raise AssertionError(f"Expected 4 wave12_pillar* directories, found {len(pillars)}")

    checked_json = 0
    checked_pdfs = 0
    checked_lean = 0
    for pdir in pillars:
        lean_files = sorted(pdir.glob("*.lean"))
        if not lean_files:
            raise AssertionError(f"No .lean file in {pdir}")
        for lf in lean_files:
            check_lean_file(lf)
            checked_lean += 1

        fig_dir = pdir / "figures"
        pdfs = sorted(fig_dir.glob("*.pdf"))
        if len(pdfs) < 3:
            raise AssertionError(f"Expected >= 3 PDFs in {fig_dir}, found {len(pdfs)}")
        for pdf in pdfs:
            check_pdf_arial(pdf)
            checked_pdfs += 1
            for ext in (".png", ".svg"):
                if not pdf.with_suffix(ext).exists():
                    raise AssertionError(f"Missing sibling {ext} for {pdf}")

        for fpath in sorted(pdir.rglob("*")):
            if not fpath.is_file():
                continue
            if fpath.suffix == ".json":
                check_json_strict(fpath)
                checked_json += 1
            elif fpath.suffix in (".py", ".lean", ".svg", ".md", ".tsv"):
                txt = fpath.read_text(encoding="utf-8", errors="ignore")
                if BANNED_TOKEN in txt.lower():
                    raise AssertionError(f"Banned 3-letter token in {fpath}")
                if fpath.name == "report.md":
                    if "file://" in txt or "worktrees/" in txt:
                        raise AssertionError(f"Non-relative link in {fpath}")

    # Check git isolation against origin/main
    diff_out = subprocess.check_output(
        ["git", "diff", "--name-only", "origin/main..HEAD"],
        cwd=str(REPO_ROOT),
        text=True,
    )
    bad = [ln for ln in diff_out.splitlines() if ln.strip() and not ln.startswith("exploratory/wave12_")]
    if bad:
        raise AssertionError(f"Path isolation violated! Modified outside exploratory/wave12_*: {bad}")

    return {
        "pillars": [p.name for p in pillars],
        "checked_lean": checked_lean,
        "checked_pdfs": checked_pdfs,
        "checked_json": checked_json,
        "isolation": "CLEAN_ISOLATION",
    }


if __name__ == "__main__":
    summary = verify_all()
    print(json.dumps(summary, indent=2))
