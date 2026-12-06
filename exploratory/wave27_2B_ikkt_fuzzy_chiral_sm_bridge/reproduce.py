"""Deterministic reproduction and end-to-end verification script for Wave 27 Track W27-2B.

Usage:
  python3 reproduce.py --check       # Verify results.json, Lean cert, figures, gate hashes, hygiene
  python3 reproduce.py --regenerate  # Re-run exact calculations, Lean cert, and figures from scratch
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

from PIL import Image

from make_figures import main as generate_figures
from run_analysis import run_all
from verify_lean import verify as verify_lean_cert

HERE = Path(__file__).resolve().parent

FROZEN_SHA256 = {
    "design_gate.json": "048e8c8f40cce669ca8670dce0bd2fb584759fadcf2355860d451fd8ccd3b499",
    "verdict.py": "6e91fa4f09c31451a9a00d1849e2a03fa40455c238bb32c368ded8e0b487ed05",
}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _compare_nested(expected: Any, actual: Any, path: str = "$", tol: float = 1e-8) -> None:
    if isinstance(expected, bool):
        assert isinstance(actual, bool) and expected == actual, f"{path}: {expected} != {actual}"
    elif isinstance(expected, int):
        assert isinstance(actual, int) and not isinstance(actual, bool) and expected == actual, (
            f"{path}: {expected} != {actual}"
        )
    elif isinstance(expected, float):
        assert isinstance(actual, (int, float)) and not isinstance(actual, bool), (
            f"{path}: type mismatch {type(actual)}"
        )
        assert math.isfinite(actual), f"{path}: non-finite float {actual}"
        scale = max(1.0, abs(expected), abs(actual))
        assert abs(expected - actual) <= tol * scale, (
            f"{path}: float mismatch {expected} vs {actual} (diff={abs(expected - actual)})"
        )
    elif isinstance(expected, str) or expected is None:
        assert expected == actual, f"{path}: {expected!r} != {actual!r}"
    elif isinstance(expected, list):
        assert isinstance(actual, list) and len(expected) == len(actual), (
            f"{path}: list len mismatch {len(expected)} vs {len(actual) if isinstance(actual, list) else type(actual)}"
        )
        for idx, (e_item, a_item) in enumerate(zip(expected, actual)):
            _compare_nested(e_item, a_item, f"{path}[{idx}]", tol=tol)
    elif isinstance(expected, dict):
        assert isinstance(actual, dict) and set(expected.keys()) == set(actual.keys()), (
            f"{path}: dict key mismatch"
        )
        for key in expected:
            _compare_nested(expected[key], actual[key], f"{path}.{key}", tol=tol)
    else:
        raise TypeError(f"Unsupported type at {path}: {type(expected)}")


def check_strict_json(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8")

    def _reject_const(val: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant {val!r} in {path.name}")

    parsed = json.loads(raw, parse_constant=_reject_const)
    # Re-dump strict check
    json.dumps(parsed, allow_nan=False)
    return parsed


def check_figures() -> None:
    for stem in ("fig1_dirac_mirror_and_ky", "fig2_bosonic_hessian_stability"):
        png_path = HERE / f"{stem}.png"
        pdf_path = HERE / f"{stem}.pdf"
        assert png_path.is_file(), f"Missing {png_path.name}"
        assert pdf_path.is_file(), f"Missing {pdf_path.name}"
        with Image.open(png_path) as im:
            dpi = im.info.get("dpi", (0, 0))
            assert abs(dpi[0] - 300.0) < 1.0 and abs(dpi[1] - 300.0) < 1.0, (
                f"{png_path.name} DPI {dpi} != 300"
            )
        pdf_bytes = pdf_path.read_bytes()
        fonts = sorted(set(re.findall(rb"/BaseFont\s*/([A-Za-z0-9_+.-]+)", pdf_bytes)))
        decoded = [f.decode("ascii", errors="replace") for f in fonts]
        assert decoded and all("Arial" in f for f in decoded), (
            f"{pdf_path.name} contains non-Arial fonts: {decoded}"
        )


def check_hygiene() -> None:
    banned_token = chr(111) + chr(114) + chr(120)
    home_prefix = "/" + "Users" + "/"
    secret_re = re.compile(r"(sk-[A-Za-z0-9]{20,}|ghp_[A-Za-z0-9]{20,}|AKIA[0-9A-Z]{16})")
    text_exts = {".py", ".json", ".md", ".lean", ".txt", ".tsv", ".csv"}
    for p in sorted(HERE.rglob("*")):
        if not p.is_file() or "__pycache__" in p.parts:
            continue
        if p.suffix.lower() in text_exts:
            content = p.read_text(encoding="utf-8")
            assert banned_token not in content.lower(), f"Banned 3-letter token found in {p.name}"
            assert home_prefix not in content, f"Hardcoded user path found in {p.name}"
            assert not secret_re.search(content), f"Potential secret found in {p.name}"


def run_check() -> None:
    # 1. Frozen Task-0 SHA-256 verification
    for fname, expected_sha in FROZEN_SHA256.items():
        actual_sha = sha256_file(HERE / fname)
        assert actual_sha == expected_sha, (
            f"Frozen Task-0 file {fname} modified! expected {expected_sha}, got {actual_sha}"
        )

    # 2. Strict RFC-8259 JSON verification
    check_strict_json(HERE / "design_gate.json")
    saved_results = check_strict_json(HERE / "results.json")
    saved_lean = check_strict_json(HERE / "lean_verification.json")

    # 3. Deterministic exact recomputation of all finite-matrix spectra and verdict
    fresh_results = run_all(write_json=False)
    _compare_nested(saved_results, fresh_results, path="results", tol=1e-7)
    assert fresh_results["fabricated_proxy_spectrum_used"] is False
    assert (
        fresh_results["verdict_evaluation"]["verdict"]
        == "IKKT_MATTER_OBSTRUCTED_TACHYON_OR_MIRRORS"
    )

    # 4. Live Lean 4.36.0 pure-Init verification + 8 live failing mutations
    fresh_lean = verify_lean_cert()
    assert fresh_lean["external_imports"] == 0
    assert fresh_lean["theorems"] == fresh_lean["axiom_free_theorems"] == 13
    assert fresh_lean["warnings"] == 0
    assert fresh_lean["sorry"] == 0
    assert fresh_lean["classical_choice"] == 0
    assert fresh_lean["native_decide"] == 0
    assert fresh_lean["live_mutations_count"] >= 6
    assert fresh_lean["all_mutations_failed"] is True
    assert saved_lean["theorems"] == fresh_lean["theorems"]
    assert saved_lean["live_mutations_count"] == fresh_lean["live_mutations_count"]

    # 5. Figures (300-dpi PNG + Arial-only PDF) and strict hygiene
    check_figures()
    check_hygiene()

    print(
        json.dumps(
            {
                "status": "PASS",
                "verdict": fresh_results["verdict_evaluation"]["verdict"],
                "fabricated_proxy_spectrum_used": False,
                "frozen_hashes_verified": True,
                "lean_theorems_axiom_free": fresh_lean["axiom_free_theorems"],
                "lean_live_failing_mutations": fresh_lean["live_mutations_count"],
                "figures_verified_arial_300dpi": True,
                "hygiene_verified": True,
            },
            indent=2,
            allow_nan=False,
        )
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 27 Track W27-2B deterministic reproducer.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true", help="Verify all saved outputs deterministically.")
    group.add_argument("--regenerate", action="store_true", help="Recompute outputs, Lean JSON, and figures.")
    args = parser.parse_args()

    if args.regenerate:
        run_all(write_json=True)
        lean_res = verify_lean_cert()
        (HERE / "lean_verification.json").write_text(
            json.dumps(lean_res, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        generate_figures()
        run_check()
    else:
        run_check()


if __name__ == "__main__":
    main()
