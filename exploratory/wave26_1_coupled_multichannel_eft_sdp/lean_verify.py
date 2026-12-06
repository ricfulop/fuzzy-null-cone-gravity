"""Stage W4 verifier: Pure-Init Lean 4.36.0 kernel verification, axiom audit (ZERO Classical.choice),
and 10 live failing kernel mutations for Wave 26 Track W26-1.

Default mode (no flags): parity-checks live Lean output against existing results/w4_lean_status.json.
Pass --write to generate/update results/w4_lean_status.json.
"""
from __future__ import annotations

import argparse
import hashlib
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

LEAN_FILE = LANE / "lean" / "Wave26CoupledEftSdp.lean"
STATUS_OUT = LANE / "results" / "w4_lean_status.json"

THEOREM_RE = re.compile(r"^\s*theorem\s+([A-Za-z0-9_']+)", re.MULTILINE)
IMPORT_RE = re.compile(r"^\s*import\s+([A-Za-z0-9_.]+)", re.MULTILINE)

# 10 targeted live kernel mutations that MUST ALL fail Lean 4.36.0 type-checking (rc != 0)
LIVE_MUTATIONS: list[tuple[str, str, str]] = [
    ("mut01_phi84_mu0_corrupted", "= (420 : Int))", "= (421 : Int))"),
    ("mut02_c1_30_sign_flipped", "((-61 : Int) < 0", "((-61 : Int) > 0"),
    ("mut03_a3b_gap_broken", "epsUb - epsLb = 1", "epsUb - epsLb = 2"),
    ("mut04_phi_univ_A0_corrupted", "= 108)", "= 109)"),
    ("mut05_hgamma_a5_dominance_flipped", "18296 > 36 * 504", "18296 < 36 * 504"),
    ("mut06_susy_beta_cancellation_broken", "+ 4 * betaD_720 = 0)", "+ 3 * betaD_720 = 0)"),
    ("mut07_psd_2x2_det_sign_flipped", "0 ≤ a * c - b * b", "a * c - b * b < 0"),
    ("mut08_witness1_improvement_inflated", "> 3394 * c1_a5c", "> 4000 * c1_a5c"),
    ("mut09_cartesian_separation_broken", "((-72 * 20000 + 1369209) * L < 0)", "((-72 * 20000 + 1369209) * L > 0)"),
    ("mut10_honest_scope_claimed_allowed", "gradeScope true true false = TrackVerdict.obstructed", "gradeScope true true false = TrackVerdict.certified"),
]


def resolve_lean_bin() -> str:
    found = shutil.which("lean")
    if found:
        return found
    fallback = Path.home() / ".elan" / "bin" / "lean"
    if fallback.is_file():
        return str(fallback)
    raise FileNotFoundError("Could not resolve lean binary via PATH or ~/.elan/bin/lean")


def _lean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    return env


def run_lean_audit(write_output: bool = False) -> dict[str, Any]:
    t0 = time.time()
    gate = V.load_strict_json(LANE / "design_gate.json")
    lean_bin = resolve_lean_bin()
    env = _lean_env()

    ver_proc = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, env=env, check=True)
    lean_version = ver_proc.stdout.strip()

    src_bytes = LEAN_FILE.read_bytes()
    src_text = src_bytes.decode("utf-8")
    lean_sha = hashlib.sha256(src_bytes).hexdigest()

    imports = IMPORT_RE.findall(src_text)
    theorems = THEOREM_RE.findall(src_text)

    # Strip comments before lexical checks for sorry/admit/native_decide/axiom
    stripped = re.sub(r"/-.*?-/", "", src_text, flags=re.DOTALL)
    stripped = re.sub(r"--[^\n]*", "", stripped)
    zero_sorry = not bool(re.search(r"\b(sorry|admit)\b", stripped))
    zero_native = not bool(re.search(r"\bnative_decide\b", stripped))
    zero_user_axiom = not bool(re.search(r"^\s*axiom\b", stripped, flags=re.MULTILINE))

    # 1. Clean build of the exact file
    build_proc = subprocess.run([lean_bin, str(LEAN_FILE)], capture_output=True, text=True, env=env)
    build_ok = (build_proc.returncode == 0)
    combined_out = (build_proc.stdout + build_proc.stderr).strip()
    zero_warnings = (build_ok and len(combined_out) == 0)
    if not build_ok:
        raise RuntimeError(f"Lean build failed (rc={build_proc.returncode}):\n{combined_out}")

    # 2. Exhaustive #print axioms audit on EVERY single theorem in a temporary wrapper
    with tempfile.TemporaryDirectory(prefix="w26_lean_audit_") as td:
        audit_file = Path(td) / "AuditAxioms.lean"
        print_cmds = "\n".join(f"#print axioms Wave26CoupledEftSdp.{th}" for th in theorems)
        audit_file.write_text(src_text + "\n\n" + print_cmds + "\n", encoding="utf-8")
        ax_proc = subprocess.run([lean_bin, str(audit_file)], capture_output=True, text=True, env=env)
        if ax_proc.returncode != 0:
            raise RuntimeError(f"Lean axiom audit failed:\n{ax_proc.stdout}\n{ax_proc.stderr}")

        per_theorem_axioms: dict[str, list[str]] = {}
        all_axioms: set[str] = set()
        axiom_free_count = 0
        # Join multi-line wrapped '[propext,\n Quot.sound]' blocks before parsing
        ax_text = ax_proc.stdout
        for m_none in re.finditer(r"'Wave26CoupledEftSdp\.([^']+)' does not depend on any axioms", ax_text):
            per_theorem_axioms[m_none.group(1)] = []
            axiom_free_count += 1
        for m_dep in re.finditer(r"'Wave26CoupledEftSdp\.([^']+)' depends on axioms:\s*\[([^\]]*)\]", ax_text, flags=re.DOTALL):
            axs = [a.strip() for a in m_dep.group(2).replace("\n", " ").split(",") if a.strip()]
            per_theorem_axioms[m_dep.group(1)] = sorted(axs)
            all_axioms.update(axs)

        assert len(per_theorem_axioms) == len(theorems), (
            f"Axiom output count mismatch: got {len(per_theorem_axioms)}, expected {len(theorems)}"
        )

        # 3. Live failing kernel mutations (every mutation MUST fail with returncode != 0)
        mut_results: list[dict[str, Any]] = []
        mut_rejected = 0
        for mid, target, repl in LIVE_MUTATIONS:
            assert target in src_text, f"Mutation target missing for {mid}: {target!r}"
            mut_src = src_text.replace(target, repl, 1)
            assert mut_src != src_text
            mfile = Path(td) / f"{mid}.lean"
            mfile.write_text(mut_src, encoding="utf-8")
            mp = subprocess.run([lean_bin, str(mfile)], capture_output=True, text=True, env=env)
            rejected = (mp.returncode != 0)
            if rejected:
                mut_rejected += 1
            mut_results.append({
                "mutation_id": mid,
                "returncode": mp.returncode,
                "rejected_by_kernel": rejected,
            })

    used_axioms_sorted = sorted(all_axioms)
    zero_classical = ("Classical.choice" not in all_axioms)

    out: dict[str, Any] = {
        "schema_version": "wave26-1-w4-lean-status-v1",
        "lean_version": lean_version,
        "lean_file": "lean/Wave26CoupledEftSdp.lean",
        "lean_file_sha256": lean_sha,
        "imports": imports,
        "used_axioms": used_axioms_sorted,
        "build_succeeded": build_ok,
        "zero_warnings": zero_warnings,
        "zero_sorry_or_admit": bool(zero_sorry and zero_user_axiom),
        "zero_native_decide": zero_native,
        "zero_classical_choice": zero_classical,
        "theorem_count": len(theorems),
        "axiom_free_theorem_count": axiom_free_count,
        "mutations_total": len(LIVE_MUTATIONS),
        "mutations_rejected": mut_rejected,
        "mutations": mut_results,
        "per_theorem_axioms": per_theorem_axioms,
        "elapsed_seconds": round(time.time() - t0, 3),
    }

    st4, r4 = V.grade_w4(out, gate)
    out["stage_grade"] = st4
    out["stage_failure_reasons"] = r4

    if write_output:
        STATUS_OUT.parent.mkdir(parents=True, exist_ok=True)
        STATUS_OUT.write_text(V.dumps_strict_json(out), encoding="utf-8")
        print(
            f"=== Stage W4 WRITE COMPLETE in {out['elapsed_seconds']}s: grade={st4}, "
            f"theorems={len(theorems)} ({axiom_free_count} axiom-free), "
            f"axioms={used_axioms_sorted}, mutations={mut_rejected}/{len(LIVE_MUTATIONS)} ==="
        )
    else:
        existing = V.load_strict_json(STATUS_OUT)
        for key in (
            "lean_file_sha256",
            "imports",
            "used_axioms",
            "build_succeeded",
            "zero_warnings",
            "zero_sorry_or_admit",
            "zero_native_decide",
            "zero_classical_choice",
            "theorem_count",
            "axiom_free_theorem_count",
            "mutations_total",
            "mutations_rejected",
            "stage_grade",
        ):
            if existing.get(key) != out.get(key):
                raise RuntimeError(f"Parity mismatch on {key}: stored={existing.get(key)!r}, live={out.get(key)!r}")
        print(
            f"=== Stage W4 PARITY PASS in {out['elapsed_seconds']}s: grade={st4}, "
            f"theorems={len(theorems)} ({axiom_free_count} axiom-free), "
            f"axioms={used_axioms_sorted}, mutations={mut_rejected}/{len(LIVE_MUTATIONS)} ==="
        )

    assert st4 == "CERTIFIED", f"Stage W4 NOT CERTIFIED: {r4}"
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description="Wave 26 W26-1 Lean 4.36.0 kernel verifier")
    ap.add_argument("--write", action="store_true", help="Write results/w4_lean_status.json")
    args = ap.parse_args()
    run_lean_audit(write_output=args.write)


if __name__ == "__main__":
    main()
