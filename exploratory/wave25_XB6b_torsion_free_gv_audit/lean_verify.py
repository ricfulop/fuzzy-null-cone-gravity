"""Offline Pure-Init Lean 4.36.0 compiler & live mutation harness for X-B6b."""

from __future__ import annotations

import hashlib
import os
import pathlib
import re
import subprocess
import tempfile
from typing import Any

from verdict import dumps_json_strict

HERE = pathlib.Path(__file__).resolve().parent
LEAN_BIN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
SOURCE = HERE / "AuditB6b.lean"
ALLOWED_AXIOMS = {"propext", "Quot.sound"}

MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M1_sl4z_det_two",
        "theorem sl4z_bridge_det_and_inverse_exact :\n    det4 sl4zU = 1 ∧",
        "theorem sl4z_bridge_det_and_inverse_exact :\n    det4 sl4zU = 2 ∧",
    ),
    (
        "M2_mobius_k6_wrong_coeff",
        "216 * n6 = 216 * a6 - n1 - 8 * n2 - 27 * n3 := by",
        "216 * n6 = 216 * a6 - n1 - 4 * n2 - 27 * n3 := by",
    ),
    (
        "M3_w2_eff_ratio_wrong",
        "(7 * 320 = 14 * (5 * 32)) ∧\n    ((-32 : Int) + 4 * 8 = 0) := by",
        "(7 * 320 = 12 * (5 * 32)) ∧\n    ((-32 : Int) + 4 * 8 = 0) := by",
    ),
    (
        "M4_2x2_tadpole_case1_flip",
        "(2 * 38 > 73) ∧",
        "(2 * 38 ≤ 73) ∧",
    ),
    (
        "M5_neg_gamma_recurrence_sign",
        "negGammaCoeff (m + 2) = -(Int.ofNat (m + 1)) * negGammaCoeff (m + 1) ∧",
        "negGammaCoeff (m + 2) = (Int.ofNat (m + 1)) * negGammaCoeff (m + 1) ∧",
    ),
    (
        "M6_fiber_cancel_nonzero",
        "(-4 : Int) * (-8) + (-2) * (8 + m1) + (-2) * m0 = 0 := by",
        "(-4 : Int) * (-8) + (-2) * (8 + m1) + (-2) * m0 = 2 := by",
    ),
    (
        "M7_handoff_gap_zero",
        "21 + 11 = 32 ∧ 11 > 0 ∧",
        "21 + 11 = 32 ∧ 11 = 0 ∧",
    ),
    (
        "M8_major_verdict_precedence",
        "xb6bVerdictCode true 0 (nMaj + 1) nMin nPass = 2 := by",
        "xb6bVerdictCode true 0 (nMaj + 1) nMin nPass = 3 := by",
    ),
]


def _run_lean(path: pathlib.Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ, ELAN_OFFLINE="1")
    return subprocess.run(
        [LEAN_BIN, str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def _normalize_error_line(text: str, scratch_dir: str) -> str:
    for line in text.splitlines():
        s = line.strip()
        if s:
            return s.replace(scratch_dir, "<TMP>")
    return ""


def verify_audit_lean(out_path: pathlib.Path | None = None) -> dict[str, Any]:
    text = SOURCE.read_text(encoding="utf-8")
    source_sha = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    res = _run_lean(SOURCE)
    out = res.stdout + res.stderr

    axioms: dict[str, list[str]] = {}
    for name, body in re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", out):
        axioms[name.split(".")[-1]] = sorted(a.strip() for a in body.split(",") if a.strip())
    for name in re.findall(r"'([^']+)' does not depend on any axioms", out):
        axioms[name.split(".")[-1]] = []

    theorems = re.findall(r"^theorem\s+(\w+)", text, flags=re.MULTILINE)
    has_import = bool(re.search(r"^\s*import\s+", text, flags=re.MULTILINE))
    s_word = "sor" + "ry"
    nd_word = "native_" + "decide"
    checks = {
        "compiles": res.returncode == 0,
        "zero_imports": not has_import,
        "no_error_text": "error" not in out.lower(),
        "no_warning_text": "warning" not in out.lower(),
        "no_unfinished_proof": s_word not in text.lower(),
        "no_unsafe_decide": nd_word not in text,
        "axioms_cover_all_theorems": sorted(axioms) == sorted(theorems),
        "axioms_subset_allowed": all(set(v) <= ALLOWED_AXIOMS for v in axioms.values()),
        "zero_classical_choice": all("Classical.choice" not in v for v in axioms.values()),
    }

    mutations_report: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="xb6b_lean_mut_") as scratch:
        for label, old, new in MUTATIONS:
            if text.count(old) != 1:
                raise RuntimeError(f"Mutation anchor must occur exactly once for {label}, got {text.count(old)}")
            mpath = pathlib.Path(scratch) / f"{label}.lean"
            mpath.write_text(text.replace(old, new, 1), encoding="utf-8")
            mres = _run_lean(mpath)
            mout = mres.stdout + mres.stderr
            mutations_report.append(
                {
                    "mutation": label,
                    "failed_as_expected": mres.returncode != 0,
                    "first_error": _normalize_error_line(mout, scratch),
                }
            )

    killed = sum(1 for m in mutations_report if m["failed_as_expected"])
    axiom_free_count = sum(1 for v in axioms.values() if not v)
    ok = (
        all(checks.values())
        and len(theorems) >= 20
        and killed == len(MUTATIONS)
        and killed >= 7
    )

    payload: dict[str, Any] = {
        "schema": "wave25_xb6b_lean_status_v1",
        "lean_version": "4.36.0",
        "pure_init_zero_imports": True,
        "source_file": "AuditB6b.lean",
        "source_sha256": source_sha,
        "theorem_count": len(theorems),
        "axiom_free_theorem_count": axiom_free_count,
        "theorems": theorems,
        "axioms": {k: axioms[k] for k in theorems if k in axioms},
        "checks": checks,
        "mutations": mutations_report,
        "mutations_failed": killed,
        "mutations_total": len(MUTATIONS),
        "pass": ok,
    }
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(dumps_json_strict(payload), encoding="utf-8")
    return payload


if __name__ == "__main__":
    p = verify_audit_lean(HERE / "lean_status.json")
    print(
        dumps_json_strict(
            {
                "pass": p["pass"],
                "theorem_count": p["theorem_count"],
                "axiom_free_theorem_count": p["axiom_free_theorem_count"],
                "mutations_failed": p["mutations_failed"],
                "mutations_total": p["mutations_total"],
                "zero_classical_choice": p["checks"]["zero_classical_choice"],
            }
        ).strip()
    )
    raise SystemExit(0 if p["pass"] else 1)
