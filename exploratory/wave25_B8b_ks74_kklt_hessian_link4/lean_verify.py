"""Task H5b: Pure-Init Lean 4.36.0 Certificate Verifier + 10 Live Failing Mutations.

Verifies lean/B8bCert.lean with ~/.elan/bin/lean:
  - 0 imports, 0 sorry/admit/axiom/native_decide, 0 warnings/errors,
  - >= 28 theorems, 0 Classical.choice across ALL #print axioms lines,
  - 10/10 live mutations MUST fail Lean compilation with non-zero exit code!
"""
from __future__ import annotations

import hashlib
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from verdict import dumps_strict_json

LEAN_BIN = Path.home() / ".elan" / "bin" / "lean"
LEAN_FILE = LANE_DIR / "lean" / "B8bCert.lean"

# 10 live semantic mutations that MUST fail Lean typechecking!
MUTATIONS: list[tuple[str, str, str]] = [
    ("M01_bf_margin_wrong", "((4 : Int) * (-2) - (-9) = 1)", "((4 : Int) * (-2) - (-9) = 2)"),
    ("M02_ker_q_r11_wrong", "(73 - 70 = 3)", "(73 - 70 = 2)"),
    ("M03_farkas_r11_ray16_wrong", "10 + 7 + 4 + 4 + 2 + 2 + 1 + 1 = 31", "10 + 7 + 4 + 4 + 2 + 2 + 1 + 1 = 32"),
    ("M04_farkas_r69_sum_wrong", "(87 + 81 + 18 + 9 = 195)", "(87 + 81 + 18 + 9 = 194)"),
    ("M05_spread_ordering_flipped", "(101 * 6 > 23 * 3)", "(101 * 6 < 23 * 3)"),
    ("M06_bbhl_noscale_sign_flipped", "(3 * xi_hat < 0)", "(3 * xi_hat > 0)"),
    ("M07_quartic_3483_wrong_const", "* 81) - 200 = 1096 := by", "* 81) - 200 = 1097 := by"),
    ("M08_chebyshev_4363_wrong_coeff", "= 180 - 72 * (u * (u * u))", "= 180 - 71 * (u * (u * u))"),
    ("M09_binomial_4330_wrong_bound", "(4 * 9 + (102 * 102 - 9) = 10431)", "(4 * 9 + (102 * 102 - 9) = 10430)"),
    ("M10_signed_radial_4668_wrong", "(199 - 64 = 135)", "(199 - 64 = 136)"),
]

ALLOWED_AXIOMS = {"propext", "Quot.sound", "Lean.ofReduceBool"}


def verify_lean_cert(write_output: bool = True) -> dict[str, Any]:
    if not LEAN_BIN.exists():
        raise FileNotFoundError(f"Lean binary not found at {LEAN_BIN}")
    src = LEAN_FILE.read_text(encoding="utf-8")
    src_sha = hashlib.sha256(src.encode("utf-8")).hexdigest()

    # Static source checks: 0 imports, 0 forbidden tokens
    non_comment_lines = []
    in_block = False
    for line in src.splitlines():
        s = line.strip()
        if s.startswith("/-"):
            in_block = True
        if in_block:
            if "-/" in s:
                in_block = False
            continue
        if s.startswith("--"):
            continue
        non_comment_lines.append(s)
    code_body = "\n".join(non_comment_lines)

    assert not re.search(r"^\s*import\b", code_body, re.MULTILINE), "Lean cert must have ZERO imports (Pure-Init)!"
    for forbidden in ("sorry", "admit", "axiom ", "native_decide", "Classical.choice"):
        assert forbidden not in code_body, f"Forbidden Lean token found: {forbidden!r}"

    ver_proc = subprocess.run([str(LEAN_BIN), "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0]

    # Compile original Lean certificate
    proc = subprocess.run([str(LEAN_BIN), str(LEAN_FILE)], capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Lean verification failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
    if proc.stderr.strip():
        raise RuntimeError(f"Lean emitted unexpected stderr/warnings:\n{proc.stderr}")

    # Parse #print axioms output for every single theorem
    theorems_declared = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)\b", code_body, re.MULTILINE)
    assert len(theorems_declared) >= 28, f"Expected >= 28 theorems, got {len(theorems_declared)}"

    axioms_map: dict[str, list[str]] = {}
    for line in proc.stdout.splitlines():
        m_none = re.match(r"^'B8bCert\.([A-Za-z0-9_]+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms_map[m_none.group(1)] = []
            continue
        m_dep = re.match(r"^'B8bCert\.([A-Za-z0-9_]+)' depends on axioms: \[(.*)\]$", line.strip())
        if m_dep:
            ax_list = [x.strip() for x in m_dep.group(2).split(",") if x.strip()]
            axioms_map[m_dep.group(1)] = ax_list
            continue

    assert set(axioms_map.keys()) == set(theorems_declared), (
        f"Axiom audit mismatch: declared={len(theorems_declared)} vs printed={len(axioms_map)}"
    )
    classical_choice_hits = [t for t, axs in axioms_map.items() if "Classical.choice" in axs]
    disallowed_hits = {t: [a for a in axs if a not in ALLOWED_AXIOMS] for t, axs in axioms_map.items()}
    disallowed_hits = {t: v for t, v in disallowed_hits.items() if v}
    assert not classical_choice_hits, f"Classical.choice found in {classical_choice_hits}"
    assert not disallowed_hits, f"Disallowed axioms found: {disallowed_hits}"

    # Run 10/10 live failing mutations in temp dir
    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="b8b_lean_mut_") as td:
        for m_name, old_tok, new_tok in MUTATIONS:
            assert src.count(old_tok) == 1, f"Mutation {m_name} target not unique: count={src.count(old_tok)}"
            mut_src = src.replace(old_tok, new_tok, 1)
            mut_path = Path(td) / f"{m_name}.lean"
            mut_path.write_text(mut_src, encoding="utf-8")
            mp_res = subprocess.run([str(LEAN_BIN), str(mut_path)], capture_output=True, text=True)
            failed_ok = mp_res.returncode != 0
            assert failed_ok, f"Mutation {m_name} unexpectedly PASSED Lean!"
            first_err = next(
                (ln.strip() for ln in (mp_res.stdout + "\n" + mp_res.stderr).splitlines() if "error" in ln.lower()),
                "nonzero_exit",
            )
            # Sanitize temp path for deterministic JSON output
            first_err_clean = first_err.replace(str(mut_path), f"<TMP>/{m_name}.lean")
            mutation_results.append(
                {
                    "mutation": m_name,
                    "failed_as_expected": True,
                    "returncode": int(mp_res.returncode),
                    "first_error": first_err_clean,
                }
            )

    payload = {
        "schema": "wave25_B8b_task_h5_lean_status_v1",
        "task_id": "H5b",
        "lean_version": lean_version,
        "pure_init_zero_imports": True,
        "source_relpath": "lean/B8bCert.lean",
        "source_sha256": src_sha,
        "theorem_count": len(theorems_declared),
        "axiom_free_theorem_count": sum(1 for axs in axioms_map.values() if not axs),
        "classical_choice_count": 0,
        "theorems": theorems_declared,
        "axioms": axioms_map,
        "mutations_total": len(mutation_results),
        "mutations_rejected": sum(1 for r in mutation_results if r["failed_as_expected"]),
        "mutations": mutation_results,
        "all_lean_checks_passed": True,
    }
    if write_output:
        out_path = LANE_DIR / "results" / "h5_lean_status.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(dumps_strict_json(payload), encoding="utf-8")
    return payload


if __name__ == "__main__":
    out = verify_lean_cert(write_output=True)
    print(
        f"H5b LEAN PASS: {out['theorem_count']} Pure-Init theorems "
        f"({out['axiom_free_theorem_count']} zero-axiom, {out['classical_choice_count']} Classical.choice) "
        f"| {out['mutations_rejected']}/{out['mutations_total']} live mutations rejected!"
    )
