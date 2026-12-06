"""Probe G5: Offline Lean 4.36.0 Pure-Init compiler, axiom verifier, & 12 live kernel mutation kills."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

FORBIDDEN_TOKENS: tuple[str, ...] = (
    "sorry",
    "admit",
    "axiom ",
    "native_decide",
    "unsafe",
    "implemented_by",
    "extern",
)
ALLOWED_AXIOMS: frozenset[str] = frozenset({"propext", "Quot.sound"})

# 12 live mathematical mutations targeting distinct theorem groups (must ALL fail Lean typechecking!)
MUTATIONS: tuple[tuple[str, str, str], ...] = (
    ("M01_chi_div_6_false", "% 6 = 0", "% 6 = 1"),
    ("M02_b0_chi_3294_wrong", "= 3294", "= 3295"),
    ("M03_hrr_24_wrong", "4 * 9 - 2 * 2 - 8 = 24", "4 * 9 - 2 * 2 - 8 = 25"),
    ("M04_p3_cone_sign_flip", "≤ -1", "≥ 0"),
    ("M05_hypercharge_csq_wrong", "dp4Dot c c = -2", "dp4Dot c c = -4"),
    ("M06_b7_chi24_wrong", "2184 = 24 * 91", "2184 = 24 * 92"),
    ("M07_cartan_inv_wrong", "4 * 2 + 3 * (-1) = 5", "4 * 2 + 3 * (-1) = 6"),
    ("M08_optionA_ghh_wrong", "-10 * kss + 6 * sss", "-10 * kss + 8 * sss"),
    ("M09_basis_free_det3_wrong", "det3_num = 20214", "det3_num = 20215"),
    ("M10_coset_1123_wrong", "1170 % p = 47", "1170 % p = 46"),
    ("M11_b0_allk_residue_wrong", "% 1123 = 183", "% 1123 = 184"),
    ("M12_y3_b0_alone_wrong", "= C1bVerdict.IncompleteOrOpen", "= C1bVerdict.ObstructedConstrOrRank"),
    ("M13_krypton9514_parity_wrong", "(8 * m + 2 + 240 * chiOY) % 8 = 2", "(8 * m + 2 + 240 * chiOY) % 8 = 0"),
    ("M14_w1_rank2_escape_wrong", "= C1bVerdict.ConditionalBaseLocus", "= C1bVerdict.GateError"),
    ("M15_krypton9534_b0_coset_wrong", "(611847 = 136 * 4492 + 935)", "(611847 = 136 * 4492 + 936)"),
    ("M16_cipher9802_hrr_1578_wrong", "(3294 / 3 + 240 * 2 = 1578)", "(3294 / 3 + 240 * 2 = 1579)"),
)


def _find_lean() -> str:
    cand = shutil.which("lean")
    if cand:
        return cand
    elan = Path.home() / ".elan" / "bin" / "lean"
    if elan.is_file():
        return str(elan)
    raise FileNotFoundError("Lean 4.36.0 binary not found on PATH or ~/.elan/bin/lean")


def _parse_axioms(stdout: str) -> list[dict[str, Any]]:
    theorems: list[dict[str, Any]] = []
    pat = re.compile(
        r"'([^']+)' (?:(does not depend on any axioms)|depends on axioms: \[([^\]]*)\])",
        re.DOTALL,
    )
    for m in pat.finditer(stdout):
        name = m.group(1)
        if m.group(2):
            theorems.append({"name": name, "axioms": []})
        else:
            axs = [a.strip() for a in m.group(3).split(",") if a.strip()]
            theorems.append({"name": name, "axioms": axs})
    return theorems


def run_g5(lane_dir: Path | None = None, *, write_output: bool = True) -> dict[str, Any]:
    ldir = lane_dir if lane_dir is not None else LANE_DIR
    lean_bin = _find_lean()
    ver_out = subprocess.check_output([lean_bin, "--version"]).decode("utf-8").strip()
    m_ver = re.search(r"version (\d+\.\d+\.\d+)", ver_out)
    lean_version = m_ver.group(1) if m_ver else ver_out
    if lean_version != "4.36.0":
        raise RuntimeError(f"Expected Lean 4.36.0, got {ver_out!r}")

    lean_path = ldir / "lean" / "Wave25C1bCert.lean"
    src = lean_path.read_text(encoding="utf-8")
    lean_sha = hashlib.sha256(lean_path.read_bytes()).hexdigest()

    # Check zero imports & zero forbidden tokens (strip comments for token scan, also check raw source)
    has_import = any(
        line.lstrip().startswith("import ") for line in src.splitlines()
    )
    found_forbidden = [tok for tok in FORBIDDEN_TOKENS if tok in src]
    if has_import:
        raise AssertionError("Lean file must have zero imports (pure Init)")
    if found_forbidden:
        raise AssertionError(f"Forbidden tokens found in Lean source: {found_forbidden}")

    # Compile main Lean certificate
    proc = subprocess.run(
        [lean_bin, str(lean_path)],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"Lean compile failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
    if proc.stderr.strip():
        raise RuntimeError(f"Lean emitted stderr/warnings:\n{proc.stderr}")
    if "warning:" in proc.stdout.lower():
        raise RuntimeError(f"Lean emitted warning in stdout:\n{proc.stdout}")

    theorems = _parse_axioms(proc.stdout)
    if len(theorems) < 24:
        raise AssertionError(f"Expected >=24 theorems, parsed {len(theorems)}")
    for thm in theorems:
        bad = sorted(set(thm["axioms"]) - ALLOWED_AXIOMS)
        if bad:
            raise AssertionError(f"Disallowed axioms on {thm['name']}: {bad}")

    # Run all 12 live kernel mutations in temporary files
    mut_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="c1b_lean_mut_") as tmpdir:
        for mname, old, new in MUTATIONS:
            if old not in src:
                raise AssertionError(f"Mutation target {old!r} not found in Lean source for {mname}")
            mut_src = src.replace(old, new, 1)
            mfile = Path(tmpdir) / f"{mname}.lean"
            mfile.write_text(mut_src, encoding="utf-8")
            mproc = subprocess.run(
                [lean_bin, str(mfile)],
                capture_output=True,
                text=True,
                check=False,
            )
            rejected = (mproc.returncode != 0)
            mut_results.append(
                {
                    "name": mname,
                    "returncode": mproc.returncode,
                    "rejected": rejected,
                }
            )
            if not rejected:
                raise AssertionError(f"Live Lean mutation {mname} unexpectedly PASSED!")

    doc: dict[str, Any] = {
        "schema_version": 1,
        "probe_id": "G5_pure_init_lean_certificates",
        "control_classification": "physical",
        "lean_version": lean_version,
        "lean_version_banner": ver_out,
        "lean_file": "lean/Wave25C1bCert.lean",
        "lean_file_sha256": lean_sha,
        "zero_imports": not has_import,
        "zero_forbidden_tokens": (len(found_forbidden) == 0),
        "zero_warnings": True,
        "theorem_count": len(theorems),
        "axiom_free_theorem_count": sum(1 for t in theorems if len(t["axioms"]) == 0),
        "live_mutations_killed": sum(1 for m in mut_results if m["rejected"]),
        "theorems": theorems,
        "mutations": mut_results,
    }

    if write_output:
        res_dir = ldir / "results"
        res_dir.mkdir(parents=True, exist_ok=True)
        out_path = res_dir / "g5_lean_status.json"
        out_path.write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    return doc


if __name__ == "__main__":
    out = run_g5()
    print(
        f"G5 LEAN PASS: version={out['lean_version']}, "
        f"theorems={out['theorem_count']} (axiom-free={out['axiom_free_theorem_count']}), "
        f"mutations_killed={out['live_mutations_killed']}/{len(out['mutations'])}"
    )
