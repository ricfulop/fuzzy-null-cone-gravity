"""Stage E4: Pure-Init Lean 4.36.0 verification harness with exhaustive axiom audit
and 12 live compilation-breaking mutations for Wave 25 Lane A1c.

Usage:
  python3 lean_verify.py              # Read-only verification vs committed results/lean_status.json (no overwrite!)
  python3 lean_verify.py --write      # Run verification and overwrite results/lean_status.json
  python3 lean_verify.py --out PATH   # Run verification and write JSON report to PATH

Consumes:
  - design_gate.json
  - lean/AuditA1cWgcMatrix.lean

Produces (only with --write or --out):
  - results/lean_status.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V

RESULTS = LANE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)
LEAN_FILE = LANE / "lean" / "AuditA1cWgcMatrix.lean"
ALLOWED_AXIOMS = {"Classical.choice", "Quot.sound", "propext"}


def resolve_lean_bin() -> Path:
    """Resolve Lean 4.36.0 binary portably (LEAN_BIN -> ~/.elan 4.36.0 -> PATH) with no hardcoded user paths."""
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin:
        p = Path(env_bin)
        if p.is_file():
            return p
        raise FileNotFoundError(f"LEAN_BIN={env_bin!r} does not exist")
    elan_bin = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if elan_bin.is_file():
        return elan_bin
    which_bin = shutil.which("lean")
    if which_bin:
        return Path(which_bin)
    raise FileNotFoundError("Lean 4.36.0 binary not found via LEAN_BIN, ~/.elan, or PATH")


def probe_lean_version(lean_bin: Path, required_version: str = "4.36.0") -> tuple[str, str]:
    """Probe [lean_bin, '--version'] with ELAN_OFFLINE=1 and fail closed if semver mismatches."""
    ver_proc = subprocess.run(
        [str(lean_bin), "--version"],
        capture_output=True,
        text=True,
        env={**os.environ, "ELAN_OFFLINE": "1"},
        check=True,
    )
    lean_version_full = ver_proc.stdout.strip()
    m_ver = re.search(r"version\s+([^\s,]+)", lean_version_full)
    if not m_ver:
        raise RuntimeError(f"Cannot parse Lean semver from: {lean_version_full!r}")
    lean_semver = m_ver.group(1)
    if lean_semver != required_version:
        raise RuntimeError(f"Lean version mismatch: got {lean_semver!r}, required {required_version!r}")
    return lean_semver, lean_version_full

LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    (
        "mut01_thm01_corrupt_ibeta2_l2_residue",
        "ib2_num 2 1 + ib3_num_l2 1 = 2",
        "ib2_num 2 1 + ib3_num_l2 1 = 0",
    ),
    (
        "mut02_thm04_corrupt_ibeta2_l3_poly",
        "ib2_num 3 y + ib3_num_l3 y = 6 * y * y * (1 - y) * (1 - y)",
        "ib2_num 3 y + ib3_num_l3 y = 7 * y * y * (1 - y) * (1 - y)",
    ),
    (
        "mut03_thm06_corrupt_ibeta2_l4_poly",
        "= (28 * y * y * y - 42 * y * y) * (1 - y) * (1 - y)",
        "= (29 * y * y * y - 42 * y * y) * (1 - y) * (1 - y)",
    ),
    (
        "mut04_thm08_corrupt_chu_vandermonde_sign",
        "(1 + s * paritySign l = 0 ↔ s = -paritySign l)",
        "(1 + s * paritySign l = 0 ↔ s = paritySign l)",
    ),
    (
        "mut05_thm12_corrupt_rn_factor4",
        "(4 * (4 * a1 + b) = g2 + f2 + 4 * b)",
        "(4 * (4 * a1 + b) = g2 + f2 + 2 * b)",
    ),
    (
        "mut06_thm13_drop_sylvester_det",
        "(hdet : a * d - b * b >= 0)",
        "(hdet : a * d - b * b >= -1)",
    ),
    (
        "mut07_thm15_corrupt_band2_matrix_closure",
        "(hcXY : A1 * D2 + A2 * D1 - 2 * Ah * Dh >= 0)",
        "(hcXY : A1 * D2 + A2 * D1 - 2 * Ah * Dh >= -100)",
    ),
    (
        "mut08_thm16_corrupt_pure_g2_bug3",
        "∧ m1g + p2_0 = 0\n    ∧ 4 * p4_0 + p4_b = 0\n    ∧ 4 * m1g - m1b < 0\n    ∧ 12020374080 < 26 * D",
        "∧ m1g + p2_0 = 1\n    ∧ 4 * p4_0 + p4_b = 0\n    ∧ 4 * m1g - m1b < 0\n    ∧ 12020374080 < 26 * D",
    ),
    (
        "mut09_thm17_corrupt_f3_free",
        "∧ m1f = 0\n    ∧ mg - mf = 0",
        "∧ m1f = 1\n    ∧ mg - mf = 0",
    ),
    (
        "mut10_thm20_corrupt_fn16_factor14",
        "∧ 14 * 18909 < 100 * 2671",
        "∧ 15 * 18909 < 100 * 2671",
    ),
    (
        "mut11_thm21_corrupt_rn_wgc_h3_free",
        "∧ mh = -(4 * 27720 * D)\n    ∧ m1f = 0\n    ∧ m1h = 0",
        "∧ mh = -(4 * 27720 * D)\n    ∧ m1f = 0\n    ∧ m1h = 1",
    ),
    (
        "mut12_thm25_corrupt_bernstein_coeff",
        "(hB2 : 12 * q0 + 6 * q1 + 2 * q2 >= 12 * M)",
        "(hB2 : 12 * q0 + 6 * q1 + 3 * q2 >= 12 * M)",
    ),
]


def _run_lean(lean_bin: Path, path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(lean_bin), str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def semantic_status_equal(a: dict[str, Any], b: dict[str, Any]) -> bool:
    """Compare two lean_status.json payloads ignoring only non-deterministic elapsed_seconds,
    with strict native Python scalar type equality (closes @helix #10232 / @cipher #10259 N3)."""
    def _eq(x: Any, y: Any) -> bool:
        if type(x) is not type(y):
            return False
        if isinstance(x, dict):
            return x.keys() == y.keys() and all(_eq(x[k], y[k]) for k in x)
        if isinstance(x, list):
            return len(x) == len(y) and all(_eq(u, v) for u, v in zip(x, y))
        return bool(x == y)

    ka = {k: v for k, v in a.items() if k != "elapsed_seconds"}
    kb = {k: v for k, v in b.items() if k != "elapsed_seconds"}
    return _eq(ka, kb)


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description="Wave 25 Lane A1c pure-Init Lean 4.36.0 verifier.")
    ap.add_argument(
        "--write",
        action="store_true",
        help="Overwrite results/lean_status.json (default is read-only verification that preserves its SHA-256).",
    )
    ap.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Optional custom path to write the generated lean_status JSON without modifying results/lean_status.json.",
    )
    return ap.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    t0 = time.perf_counter()
    gate = V.load_strict_json(LANE / "design_gate.json")
    req_ver = gate["stage_thresholds"]["E4_lean4_verification"]["required_lean_version"]
    lean_bin = resolve_lean_bin()
    lean_semver, lean_version_full = probe_lean_version(lean_bin, required_version=req_ver)

    src = LEAN_FILE.read_text(encoding="utf-8")
    src_sha = hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest()

    # 1. Static source audit (imports, theorem names, forbidden tokens)
    imports = re.findall(r"^\s*import\s+([A-Za-z0-9_.]+)\s*$", src, flags=re.MULTILINE)
    theorems = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)\b", src, flags=re.MULTILINE)
    code_no_comments = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    code_no_comments = re.sub(r"--[^\n]*", "", code_no_comments)
    sorry_count = len(re.findall(r"\b(sorry|admit)\b", code_no_comments))
    native_decide_count = len(re.findall(r"\bnative_decide\b", code_no_comments))
    axiom_decl_count = len(re.findall(r"^\s*axiom\s+", code_no_comments, flags=re.MULTILINE))

    # 2. Clean compilation of AuditA1cWgcMatrix.lean
    clean_proc = _run_lean(lean_bin, LEAN_FILE)
    combined_out = (clean_proc.stdout + "\n" + clean_proc.stderr).strip()
    warnings = len(re.findall(r"\bwarning:", combined_out)) if combined_out else 0
    if clean_proc.returncode != 0 or warnings != 0 or combined_out:
        raise RuntimeError(f"Clean Lean compile failed or had output (rc={clean_proc.returncode}):\n{combined_out}")

    # 3. Exhaustive #print axioms audit on EVERY theorem
    used_axioms: set[str] = set()
    per_theorem_axioms: dict[str, list[str]] = {}
    axiom_free_theorems: list[str] = []
    with tempfile.TemporaryDirectory() as td:
        audit_file = Path(td) / "AuditAxioms.lean"
        prints = "\n".join(f"#print axioms AuditA1cWgcMatrix.{t}" for t in theorems)
        audit_file.write_text(src + "\n" + prints + "\n", encoding="utf-8")
        aproc = _run_lean(lean_bin, audit_file)
        if aproc.returncode != 0:
            raise RuntimeError(f"Axiom audit failed:\n{aproc.stdout}\n{aproc.stderr}")
        # Normalize line-wrapped #print axioms blocks (indented continuation lines)
        raw_lines = aproc.stdout.splitlines()
        out_lines: list[str] = []
        for raw in raw_lines:
            if not raw.strip():
                continue
            if raw.startswith(" ") and out_lines:
                out_lines[-1] = out_lines[-1] + " " + raw.strip()
            else:
                out_lines.append(raw.strip())
        for ln in out_lines:
            m_none = re.match(r"^'AuditA1cWgcMatrix\.([A-Za-z0-9_]+)' does not depend on any axioms$", ln)
            if m_none:
                tname = m_none.group(1)
                per_theorem_axioms[tname] = []
                axiom_free_theorems.append(tname)
                continue
            m_dep = re.match(r"^'AuditA1cWgcMatrix\.([A-Za-z0-9_]+)' depends on axioms: \[([^\]]*)\]$", ln)
            if m_dep:
                tname = m_dep.group(1)
                axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
                per_theorem_axioms[tname] = axs
                used_axioms.update(axs)
                continue
            raise RuntimeError(f"Unexpected #print axioms line: {ln!r}")

    assert set(per_theorem_axioms.keys()) == set(theorems), "Missing theorem from axiom audit!"
    assert used_axioms <= ALLOWED_AXIOMS, f"Disallowed axioms used: {used_axioms - ALLOWED_AXIOMS}"

    # 4. Run ALL 12 live compilation-breaking mutations!
    mutation_results: list[dict[str, Any]] = []
    rejected = 0
    with tempfile.TemporaryDirectory() as td:
        for mid, target, repl in LIVE_MUTATIONS:
            cnt = src.count(target)
            if cnt != 1:
                raise RuntimeError(f"Mutation {mid} matched {cnt} times (must be 1)")
            mut_src = src.replace(target, repl, 1)
            mfile = Path(td) / f"{mid}.lean"
            mfile.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(lean_bin, mfile)
            was_rejected = bool(mproc.returncode != 0)
            if was_rejected:
                rejected += 1
            first_err = next(
                (ln.strip() for ln in (mproc.stdout + "\n" + mproc.stderr).splitlines() if "error:" in ln),
                (mproc.stderr or mproc.stdout).strip()[:160],
            ).replace(str(td) + "/", "")
            mutation_results.append({
                "id": mid,
                "rejected": was_rejected,
                "returncode": int(mproc.returncode),
                "first_error": first_err,
            })

    out: dict[str, Any] = {
        "stage": "E4_lean4_verification",
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "lean_file": "lean/AuditA1cWgcMatrix.lean",
        "lean_file_sha256": src_sha,
        "lean_version": lean_semver,
        "lean_version_full": lean_version_full,
        "build_succeeded": True,
        "zero_warnings": bool(warnings == 0),
        "warnings_count": int(warnings),
        "zero_sorry_or_admit": bool(sorry_count == 0),
        "sorry_or_admit_count": int(sorry_count),
        "zero_native_decide": bool(native_decide_count == 0),
        "native_decide_count": int(native_decide_count),
        "axiom_decl_count": int(axiom_decl_count),
        "imports": imports,
        "used_axioms": sorted(used_axioms),
        "theorem_count": len(theorems),
        "axiom_free_theorem_count": len(axiom_free_theorems),
        "axiom_free_theorems": axiom_free_theorems,
        "per_theorem_axioms": per_theorem_axioms,
        "mutations_total": len(LIVE_MUTATIONS),
        "mutations_rejected": rejected,
        "mutation_results": mutation_results,
    }

    st4, r4 = V.grade_e4(out, gate)
    assert st4 == "CERTIFIED", f"Stage E4 failed gate: {r4}"

    out_path = RESULTS / "lean_status.json"
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
        mode_note = f"wrote {args.out}"
    elif args.write:
        out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
        mode_note = "wrote results/lean_status.json"
    else:
        if out_path.is_file():
            committed = V.load_strict_json(out_path)
            if not semantic_status_equal(out, committed):
                raise RuntimeError(
                    "Read-only Lean verification disagreed semantically with committed results/lean_status.json!"
                )
            mode_note = "read-only semantic match vs committed results/lean_status.json (file untouched)"
        else:
            mode_note = "read-only PASS (no committed results/lean_status.json on disk)"

    print(
        f"E4 status = {st4}, reasons = {r4}, theorems = {len(theorems)} "
        f"(axiom_free = {len(axiom_free_theorems)}), axioms = {sorted(used_axioms)}, "
        f"mutations = {rejected}/{len(LIVE_MUTATIONS)}, elapsed = {out['elapsed_seconds']}s [{mode_note}]"
    )


if __name__ == "__main__":
    main()
