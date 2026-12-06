"""Pure-Init Lean 4.36.0 verification, axiom audit, and live mutation suite for Wave 25 Lane A3g (Unit G3).

Deterministic output: NO wall-clock timestamps or timings are serialized into results/g3_lean.json.
Supports:
  - default mode: compiles A3gHpsiAllSpin.lean, audits axioms on all theorems, runs 8 live mutations,
    grades via frozen verdict.grade_g3_lean, and writes results/g3_lean.json.
  - --check mode: strictly read-only; verifies A3gHpsiAllSpin.lean + results/g3_lean.json match without
    writing any files inside the lane directory.
"""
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
from typing import Any

LANE_DIR = Path(__file__).resolve().parent.parent
LEAN_DIR = Path(__file__).resolve().parent
LEAN_SRC = LEAN_DIR / "A3gHpsiAllSpin.lean"
OUT_JSON = LANE_DIR / "results" / "g3_lean.json"

if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import verdict  # noqa: E402

ALLOWED_AXIOMS: set[str] = {"propext", "Quot.sound"}

FORBIDDEN_TOKENS: tuple[str, ...] = (
    "sorry",
    "admit",
    "axiom",
    "native_decide",
    "unsafe",
    "partial",
    "implemented_by",
    "extern",
    "meta",
    "set_option",
    "import",
)

LIVE_MUTATIONS: tuple[tuple[str, str, str], ...] = (
    (
        "M1_beta3_sum_perturbed",
        "def D3 (k : Nat) : Nat := 4 * (2 * k + 3) * (2 * k + 5)",
        "def D3 (k : Nat) : Nat := 4 * (2 * k + 3) * (2 * k + 5) + 1",
    ),
    (
        "M2_beta5_second_moment_perturbed",
        "15 * D5 k = D5 k * (2 * k + 6) ^ 2",
        "16 * D5 k = D5 k * (2 * k + 6) ^ 2",
    ),
    (
        "M3_tangent_coeff_corrupted",
        "5 * u ^ 3 * s ^ 2 ≤ 3 * u ^ 5 + 2 * s ^ 5",
        "6 * u ^ 3 * s ^ 2 ≤ 3 * u ^ 5 + 2 * s ^ 5",
    ),
    (
        "M4_bPureH0_inflated_by_1",
        "def bPureH0 : Nat := 84390605673628285723165964",
        "def bPureH0 : Nat := 84390605673628285723165965",
    ),
    (
        "M5_bPure6_inflated_by_1",
        "def bPure6 : Nat := 16812",
        "def bPure6 : Nat := 16813",
    ),
    (
        "M6_a5_rescale_threshold_broken",
        "(hB : 27 ≤ B)",
        "(hB : 26 ≤ B)",
    ),
    (
        "M7_j0_4_numerator_corrupted",
        "s8Num * 99225 = -39407 * d",
        "s8Num * 99225 = -39408 * d",
    ),
    (
        "M8_erratum60_link1_granted",
        "{ overall := overall, link1FullPassGranted := false }",
        "{ overall := overall, link1FullPassGranted := true }",
    ),
)


def find_lean_bin() -> str:
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin and Path(env_bin).is_file():
        return env_bin
    pinned = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if pinned.is_file():
        return str(pinned)
    found = shutil.which("lean")
    if found:
        return found
    raise FileNotFoundError("Lean 4.36.0 binary not found (checked LEAN_BIN, ~/.elan v4.36.0, PATH)")


def strip_lean_comments(src: str) -> str:
    # Iteratively strip /- ... -/ block comments (including docstrings), then -- line comments.
    text = src
    while True:
        new_text = re.sub(r"/-[\s\S]*?-/", " ", text)
        if new_text == text:
            break
        text = new_text
    text = re.sub(r"--[^\n]*", "", text)
    return text


def run_lean(lean_bin: str, path: Path) -> subprocess.CompletedProcess[str]:
    env = os.environ.copy()
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [lean_bin, str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
        timeout=180,
    )


def get_lean_version(lean_bin: str) -> str:
    env = os.environ.copy()
    env["ELAN_OFFLINE"] = "1"
    res = subprocess.run(
        [lean_bin, "--version"],
        capture_output=True,
        text=True,
        env=env,
        check=True,
        timeout=30,
    )
    return res.stdout.strip().splitlines()[0].strip()


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_lean_all(*, run_mutations: bool = True) -> dict[str, Any]:
    lean_bin = find_lean_bin()
    lean_ver = get_lean_version(lean_bin)
    src = LEAN_SRC.read_text(encoding="utf-8")
    src_sha = sha256_file(LEAN_SRC)

    code_only = strip_lean_comments(src)
    forbidden_hits: dict[str, int] = {}
    for tok in FORBIDDEN_TOKENS:
        hits = re.findall(rf"\b{re.escape(tok)}\b", code_only)
        if hits:
            forbidden_hits[tok] = len(hits)
    zero_sorry_and_forbidden = len(forbidden_hits) == 0

    public_theorems = re.findall(r"(?m)^theorem\s+([A-Za-z0-9_]+)\b", code_only)
    theorem_count = len(public_theorems)
    if len(set(public_theorems)) != theorem_count:
        raise ValueError("Duplicate public theorem names in A3gHpsiAllSpin.lean")

    # 1. Clean compilation check
    comp = run_lean(lean_bin, LEAN_SRC)
    compiles_clean = comp.returncode == 0
    zero_warnings = compiles_clean and (comp.stdout.strip() == "") and (comp.stderr.strip() == "")

    # 2. Axiom audit across ALL public theorems
    axiom_map: dict[str, list[str]] = {}
    axioms_subset_allowed = False
    zero_classical_choice = False
    if compiles_clean and theorem_count > 0:
        audit_lines = [src, "", "-- Automated axiom audit"]
        for thm in public_theorems:
            audit_lines.append(f"#print axioms Wave25A3g.{thm}")
        with tempfile.TemporaryDirectory(prefix="a3g_lean_axioms_") as td:
            audit_file = Path(td) / "AuditAxioms.lean"
            audit_file.write_text("\n".join(audit_lines) + "\n", encoding="utf-8")
            ares = run_lean(lean_bin, audit_file)
            if ares.returncode != 0:
                raise RuntimeError(f"Axiom audit failed (rc={ares.returncode}): {ares.stderr}")
            for line in ares.stdout.splitlines():
                m_none = re.match(r"^'Wave25A3g\.([A-Za-z0-9_]+)' does not depend on any axioms$", line.strip())
                if m_none:
                    axiom_map[m_none.group(1)] = []
                    continue
                m_some = re.match(r"^'Wave25A3g\.([A-Za-z0-9_]+)' depends on axioms: \[(.*)\]$", line.strip())
                if m_some:
                    raw = m_some.group(2).strip()
                    axs = [a.strip() for a in raw.split(",") if a.strip()] if raw else []
                    axiom_map[m_some.group(1)] = sorted(axs)

        all_accounted = set(axiom_map.keys()) == set(public_theorems)
        all_used_axioms: set[str] = set()
        for axs in axiom_map.values():
            all_used_axioms.update(axs)
        axioms_subset_allowed = all_accounted and all_used_axioms.issubset(ALLOWED_AXIOMS)
        zero_classical_choice = all_accounted and ("Classical.choice" not in all_used_axioms)
    else:
        all_used_axioms = set()

    # 3. Live mutation controls
    mutation_results: list[dict[str, Any]] = []
    mutations_killed = 0
    if run_mutations:
        with tempfile.TemporaryDirectory(prefix="a3g_lean_muts_") as td:
            for mut_id, old, new in LIVE_MUTATIONS:
                if src.count(old) != 1:
                    raise ValueError(f"Mutation {mut_id} target pattern count={src.count(old)} != 1")
                mut_src = src.replace(old, new, 1)
                mut_file = Path(td) / f"{mut_id}.lean"
                mut_file.write_text(mut_src, encoding="utf-8")
                mres = run_lean(lean_bin, mut_file)
                killed = mres.returncode != 0
                if killed:
                    mutations_killed += 1
                mutation_results.append(
                    {
                        "mutation_id": mut_id,
                        "killed": killed,
                        "lean_returncode": int(mres.returncode),
                    }
                )

    grade = verdict.grade_g3_lean(
        compiles_clean=compiles_clean,
        zero_warnings=zero_warnings,
        zero_sorry_and_forbidden=zero_sorry_and_forbidden,
        theorem_count=theorem_count,
        axioms_subset_allowed=axioms_subset_allowed,
        zero_classical_choice=zero_classical_choice,
        mutations_killed=mutations_killed,
    )

    zero_axiom_count = sum(1 for thm in public_theorems if axiom_map.get(thm, ["MISSING"]) == [])

    return {
        "schema_version": "wave25-a3g-g3-lean-v1",
        "unit_id": "G3_lean4_formalization",
        "lean_version": lean_ver,
        "lean_source_relpath": "lean/A3gHpsiAllSpin.lean",
        "lean_source_sha256": src_sha,
        "pure_init_zero_imports": ("import" not in forbidden_hits),
        "forbidden_token_hits": forbidden_hits,
        "compiles_clean": compiles_clean,
        "zero_warnings": zero_warnings,
        "zero_sorry_and_forbidden": zero_sorry_and_forbidden,
        "theorem_count": theorem_count,
        "zero_axiom_theorem_count": zero_axiom_count,
        "allowed_axioms": sorted(ALLOWED_AXIOMS),
        "observed_axioms_union": sorted(all_used_axioms),
        "axioms_subset_allowed": axioms_subset_allowed,
        "zero_classical_choice": zero_classical_choice,
        "theorem_axioms": {thm: axiom_map[thm] for thm in public_theorems if thm in axiom_map},
        "mutations_total": len(LIVE_MUTATIONS),
        "mutations_killed": mutations_killed,
        "mutation_results": mutation_results,
        "grade": grade,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify A3g Unit G3 Pure-Init Lean 4.36.0 proofs.")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Read-only check: recompute G3 verification and assert exact equality with results/g3_lean.json.",
    )
    args = parser.parse_args()

    payload = verify_lean_all(run_mutations=True)
    if payload["grade"] != "VERIFIED_PASS":
        print(json.dumps(payload, indent=2), file=sys.stderr)
        return 1

    rendered = json.dumps(payload, indent=2, sort_keys=False) + "\n"
    if args.check:
        if not OUT_JSON.is_file():
            raise FileNotFoundError(f"Missing {OUT_JSON}")
        on_disk = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        if on_disk != payload:
            raise AssertionError("results/g3_lean.json does not match live Lean verification payload")
        print(
            f"G3 CHECK PASS: {payload['theorem_count']} theorems "
            f"({payload['zero_axiom_theorem_count']} zero-axiom), "
            f"axioms={payload['observed_axioms_union']}, "
            f"mutations={payload['mutations_killed']}/{payload['mutations_total']}, "
            f"grade={payload['grade']}"
        )
        return 0

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(rendered, encoding="utf-8")
    print(
        f"Wrote {OUT_JSON} (sha256={sha256_file(OUT_JSON)}): "
        f"{payload['theorem_count']} theorems ({payload['zero_axiom_theorem_count']} zero-axiom), "
        f"axioms={payload['observed_axioms_union']}, "
        f"mutations={payload['mutations_killed']}/{payload['mutations_total']}, "
        f"grade={payload['grade']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
