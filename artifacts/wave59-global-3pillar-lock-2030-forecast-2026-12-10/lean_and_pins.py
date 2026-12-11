"""Lean 4.36.0 Pure-Init verifier (26 theorems + 26 live semantic mutations in isolated temp dirs)
and live read-only GigaLean HTTPS GET pin verifier (5 pins, 0 VBM writes).
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from urllib.parse import urlencode
from urllib.request import Request, urlopen

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import canonical_bytes, digest, parse, require

LEAN_FILE = HERE / "lean/Wave59GlobalThreePillar.lean"
NAMESPACE = "Wave59GlobalThreePillar"
TOOLCHAIN = "leanprover/lean4:v4.36.0"
OUT_LEAN = HERE / "results/lean_audit.json"
OUT_PINS = HERE / "results/gigalean_pins.json"

# 26 targeted semantic mutations (1 per public theorem; each must fail Lean 4.36.0 typechecking)
LEAN_MUTATIONS = {
    "sm48_n_gen_su3_cubed_zero": ("(zAdd ⟨0, 1⟩ ⟨0, 1⟩))) zZero := by", "(zAdd ⟨0, 1⟩ ⟨1, 0⟩))) zZero := by"),
    "sm48_n_gen_su3_sq_u1_zero": ("(zAdd ⟨0, 4⟩ ⟨2, 0⟩))) zZero := by", "(zAdd ⟨0, 4⟩ ⟨3, 0⟩))) zZero := by"),
    "sm48_n_gen_su2_sq_u1_zero": ("(zAdd (zMul (zOfNat 3) ⟨1, 0⟩) ⟨0, 3⟩)) zZero := by", "(zAdd (zMul (zOfNat 3) ⟨1, 0⟩) ⟨0, 2⟩)) zZero := by"),
    "sm48_n_gen_u1_cubed_zero": ("(zAdd (zCube ⟨6, 0⟩) (zCube zZero))))))) zZero := by", "(zAdd (zCube ⟨5, 0⟩) (zCube zZero))))))) zZero := by"),
    "sm48_n_gen_grav_u1_zero": ("(zAdd ⟨6, 0⟩ zZero)))))) zZero := by", "(zAdd ⟨5, 0⟩ zZero)))))) zZero := by"),
    "vectorlike_pair_preserves_all_anomalies": ("zEq (zAdd (zMul c y) (zMul c (zNeg y))) zZero ∧\n    zEq (zAdd (zCube y) (zCube (zNeg y))) zZero := by", "zEq (zAdd (zMul c y) (zMul c (zNeg y))) zZero ∧\n    zEq (zAdd (zCube y) (zCube y)) zZero := by"),
    "witten_su2_even_doublet_parity": ("parity2 (4 * n + 2 * k) = 0 ∧ parity2 (4 * n + 2 * k + 1) = 1", "parity2 (4 * n + 2 * k) = 1 ∧ parity2 (4 * n + 2 * k + 1) = 1"),
    "four_d_odd_real_scalar_parity_theorem": ("parity2 (2 * nV + 2 * nSc + nSr + 2 * nW) = parity2 nSr", "parity2 (2 * nV + 2 * nSc + nSr + 2 * nW) = 0"),
    "interval_intersection_empty_of_gap": ("¬ (zLe a1 x ∧ zLe x b1 ∧ zLe a2 x ∧ zLe x b2)", "zLe a1 x ∧ zLe x b1 ∧ zLe a2 x ∧ zLe x b2"),
    "interval_intersection_subset_monotone": ("surviveCount (fun x => p x && q x) xs ≤ surviveCount p xs", "surviveCount p xs ≤ surviveCount (fun x => p x && q x) xs"),
    "as_plateau_b_tot_strictly_positive": ("zLt zZero (zAdd (zOfNat 5) (zMul (zOfNat 6) (zOfNat xi)))", "zLt (zAdd (zOfNat 5) (zMul (zOfNat 6) (zOfNat xi))) zZero"),
    "hyperbox_volume_product_pos": ("0 < w1 * w2 * w3 * w4 * w5 * w6", "w1 * w2 * w3 * w4 * w5 * w6 = 0"),
    "hyperbox_volume_zero_of_empty_axis": ("w1 * w2 * 0 * w3 * w4 * w5 = 0", "0 < w1 * w2 * 0 * w3 * w4 * w5"),
    "neutrino_window_squeezed_by_lcdm": ("0 < uLcdm - fl ∧ uLcdm - fl ≤ uW0wa - fl", "0 < uLcdm - fl ∧ uW0wa - fl < uLcdm - fl"),
    "kasner_weyl_fixed_v4_exact_1_over_756": ("* 756 * 27 * h4 = 8 * (2 * 3645 * 8505) * h4", "* 755 * 27 * h4 = 8 * (2 * 3645 * 8505) * h4"),
    "concept_b_j_le_2_strictly_below_required_pole_moment": ("(2496054 * 27) * m < (56 * 1761577) * m", "(56 * 1761577) * m < (2496054 * 27) * m"),
    "species_ceiling_monotone_in_weight": ("L2 < L1 := by", "L1 < L2 := by"),
    "minimal_horizon_area_scales_with_W": ("c * W1 < c * W2 :=", "c * W2 < c * W1 :="),
    "four_regulator_r3_r4_opposite_slope": ("zLt (zMul (zOfNat s3) (zNeg (zOfNat s4))) zZero", "zLt zZero (zMul (zOfNat s3) (zNeg (zOfNat s4)))"),
    "c2_width_dominates_unit_threshold": ("d * k < n * k :=", "n * k < d * k :="),
    "sigma_monotone_in_tighter_error": ("S * e2 < S * e1 :=", "S * e1 < S * e2 :="),
    "sigma_threshold_five_sigma_monotone": ("5 * eNew ≤ S :=", "S < 5 * eNew :="),
    "roman_commissioning_zero_sigma_never_triggers": ("¬ (t * e ≤ 0) := by", "t * e ≤ 0 := by"),
    "verdict_fail_closed_soundness": ("classifyVerdict false coreOpen anyTension = Verdict.invalid", "classifyVerdict false coreOpen anyTension = Verdict.consistent"),
    "verdict_tension_blocks_consistent": ("classifyVerdict valid coreOpen true ≠ Verdict.consistent", "classifyVerdict valid coreOpen true = Verdict.consistent"),
    "verdict_physical_tier_characterization": ("classifyVerdict true false anyTension = Verdict.empty ∧", "classifyVerdict true false anyTension = Verdict.consistent ∧"),
}

GIGALEAN_PINS = (
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Ring/Defs.lean", "ordered ring positivity and scaling"),
    ("leanprover-community/mathlib4", "Mathlib/Data/Int/ModEq.lean", "exact integer modular congruence and Witten/4D parity"),
    ("leanprover-community/mathlib4", "Mathlib/Order/Interval/Set/Basic.lean", "interval intersection emptiness and monotonicity"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean", "4D graviton eikonal and PM deflection certificates"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave51_unified_desert_cosmo_r5/lean/UnifiedR5.lean", "C1a-N1 pure-Dirac desert unification and parity certificates"),
)


def lean_command() -> tuple[list[str], str]:
    elan = Path.home() / ".elan/bin/lean"
    tc_bin = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    located = shutil.which("lean")
    if tc_bin.is_file():
        base = [str(tc_bin)]
    elif elan.is_file():
        base = [str(elan), "+" + TOOLCHAIN]
    elif located:
        base = [located]
    else:
        raise ValueError("Lean 4.36.0 binary not found")
    version = subprocess.check_output(base + ["--version"], text=True).strip()
    require("version 4.36.0," in version, f"expected Lean 4.36.0, got: {version}")
    return base + ["-j1", "-DwarningAsError=true"], version


def _run_lean_file(cmd: list[str], source: str, filename: str) -> subprocess.CompletedProcess:
    with tempfile.TemporaryDirectory(prefix="w59_lean_") as tmpdir:
        target = Path(tmpdir) / filename
        target.write_text(source, encoding="utf-8")
        return subprocess.run(cmd + [str(target)], text=True, capture_output=True, cwd=tmpdir, timeout=60, env=os.environ)


def run_lean_audit() -> dict:
    source = LEAN_FILE.read_text(encoding="utf-8")
    imports_found = len(re.findall(r"(?m)^\s*import\b", source))
    axioms_decl = len(re.findall(r"(?m)^\s*axiom\b", source))
    sorry_found = len(re.findall(r"\b(?:sorry|admit|native_decide|decide|unsafe|implemented_by|extern|partial)\b", source))
    require(
        imports_found == 0 and axioms_decl == 0 and sorry_found == 0,
        f"forbidden Lean construct: imports={imports_found}, axioms={axioms_decl}, sorry/decide={sorry_found}",
    )

    decls = list(re.finditer(r"(?m)^(private )?theorem (\w+)\b", source))
    public_names = [m[2] for m in decls if not m[1]]
    private_names = [m[2] for m in decls if m[1]]
    require(
        set(public_names) == set(LEAN_MUTATIONS) and len(public_names) == len(LEAN_MUTATIONS),
        f"mutation map mismatch: {set(public_names) ^ set(LEAN_MUTATIONS)}",
    )

    filler_names = []
    for d, following in zip(decls, decls[1:] + [None]):
        if d[1]:
            continue
        stop = following.start() if following else source.index(f"end {NAMESPACE}")
        stmt = source[d.start():stop].partition(":= by")[0]
        if "(" not in stmt and "∀" not in stmt and "{" not in stmt:
            filler_names.append(d[2])
    require(not filler_names, f"ground filler theorems found: {filler_names}")

    cmd, version = lean_command()
    base_res = _run_lean_file(cmd, source, "Wave59GlobalThreePillar.lean")
    require(base_res.returncode == 0, f"Lean compilation failed:\n{base_res.stdout}\n{base_res.stderr}")
    require(base_res.stdout.strip() == "" and base_res.stderr.strip() == "", f"unexpected Lean warnings: {base_res.stdout}{base_res.stderr}")

    # Check #print axioms on EVERY public theorem AND private helper (in isolated temp dir)
    all_names = public_names + private_names
    ax_lines = "\n".join(f"#print axioms {NAMESPACE}.{nm}" for nm in public_names)
    # Also probe private helpers inside the namespace before `end`
    priv_ax_lines = "\n".join(f"#print axioms {nm}" for nm in private_names)
    ax_source = source.replace(f"end {NAMESPACE}", f"{priv_ax_lines}\nend {NAMESPACE}\n{ax_lines}\n")
    ax_res = _run_lean_file(cmd, ax_source, "AxiomCheck.lean")
    require(ax_res.returncode == 0, f"Axiom check failed:\n{ax_res.stdout}\n{ax_res.stderr}")
    nonempty_axioms = []
    for line in ax_res.stdout.splitlines():
        if "depends on axioms:" in line:
            nonempty_axioms.append(line.strip())
    require(not nonempty_axioms, f"non-empty axioms found: {nonempty_axioms}")
    clean_count = sum(1 for line in ax_res.stdout.splitlines() if "does not depend on any axioms" in line)
    require(clean_count == len(all_names), f"axiom audit count mismatch: {clean_count} vs {len(all_names)}")

    # Execute all 26 live semantic mutations in isolated temp dirs (deleted automatically on exit)
    def run_one_mutation(item: tuple[str, tuple[str, str]]) -> dict:
        name, (old, new) = item
        count = source.count(old)
        require(count == 1, f"mutation anchor for {name} matched {count} times (expected 1)")
        mutated = source.replace(old, new, 1)
        res = _run_lean_file(cmd, mutated, f"mut_{name}.lean")
        killed = res.returncode != 0
        require(killed, f"mutation SURVIVED for {name}!")
        raw_err = next((ln.strip() for ln in (res.stdout + "\n" + res.stderr).splitlines() if "error:" in ln), "error: rejected")
        first_err = raw_err.split("error:", 1)[1].strip()[:120]
        return {"theorem": name, "killed": True, "returncode": int(res.returncode), "diagnostic": first_err}

    with ThreadPoolExecutor(max_workers=4) as pool:
        mutation_rows = list(pool.map(run_one_mutation, [(nm, LEAN_MUTATIONS[nm]) for nm in public_names]))

    return {
        "lean_version": "4.36.0",
        "lean_version_full": version,
        "source_path": "lean/Wave59GlobalThreePillar.lean",
        "source_sha256": digest(LEAN_FILE.read_bytes()),
        "public_theorems": len(public_names),
        "private_helpers": len(private_names),
        "total_declarations_audited": len(all_names),
        "imports": imports_found,
        "axioms": len(nonempty_axioms),
        "sorry": sorry_found,
        "warnings": 0,
        "ground_filler": len(filler_names),
        "all_parametric": True,
        "mutations_tested": len(mutation_rows),
        "mutations_killed": sum(1 for r in mutation_rows if r["killed"]),
        "mutations": mutation_rows,
    }


def fetch_gigalean_pins() -> dict:
    """Execute read-only HTTPS GET declaration requests against https://api.gigalean.org (0 VBM writes)."""
    rows = []
    total_decls = 0
    total_sorry = 0
    total_axioms = 0

    for repo, path, purpose in GIGALEAN_PINS:
        url = "https://api.gigalean.org/api/v1/decls?" + urlencode({"repo": repo, "path": path})
        req = Request(url, headers={"User-Agent": "ncqg-wave59-readonly-pin/1.0"})
        with urlopen(req, timeout=25) as resp:
            status = int(resp.status)
            body = resp.read()
        require(status == 200, f"HTTP {status} for {repo}:{path}")
        data = json.loads(body.decode("utf-8"))
        decls = data.get("declarations", [])
        sorry_cnt = int(data.get("sorry_count", 0))
        axiom_cnt = int(data.get("axiom_count", 0))
        require(len(decls) > 0 and sorry_cnt == 0 and axiom_cnt == 0, f"invalid pin {repo}:{path}")
        sig_payload = [{"name": d.get("name"), "kind": d.get("kind"), "signature": d.get("signature")} for d in decls]
        sig_sha = digest(canonical_bytes(sig_payload))
        total_decls += len(decls)
        total_sorry += sorry_cnt
        total_axioms += axiom_cnt
        rows.append({
            "repo": repo,
            "path": path,
            "purpose": purpose,
            "http_status": status,
            "github_url": data.get("github_url", ""),
            "declaration_count": len(decls),
            "sorry_count": sorry_cnt,
            "axiom_count": axiom_cnt,
            "declarations_sha256": sig_sha,
        })

    return {
        "mode": "read_only_https_get_only",
        "vbm_writes": 0,
        "pins_checked": len(rows),
        "total_declarations": total_decls,
        "total_sorry": total_sorry,
        "total_axioms": total_axioms,
        "aggregate_sha256": digest(canonical_bytes([r["declarations_sha256"] for r in rows])),
        "pins": rows,
    }


def check_cached_pins() -> dict:
    require(OUT_PINS.is_file(), f"missing {OUT_PINS}")
    pins = parse(OUT_PINS.read_bytes())
    require(pins["mode"] == "read_only_https_get_only", "bad pin mode")
    require(pins["vbm_writes"] == 0, "nonzero VBM writes")
    require(pins["pins_checked"] == len(GIGALEAN_PINS), "pin count mismatch")
    require(pins["total_sorry"] == 0 and pins["total_axioms"] == 0, "pin sorry/axiom failure")
    agg = digest(canonical_bytes([r["declarations_sha256"] for r in pins["pins"]]))
    require(agg == pins["aggregate_sha256"], "pin aggregate digest mismatch")
    return pins


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Offline check: replay Lean + verify archived pins")
    parser.add_argument("--live-pins", action="store_true", help="Fetch live read-only GigaLean HTTPS GET pins")
    args = parser.parse_args()

    lean_payload = run_lean_audit()
    lean_raw = canonical_bytes(lean_payload)

    if args.check:
        require(OUT_LEAN.is_file(), f"missing {OUT_LEAN}")
        require(OUT_LEAN.read_bytes() == lean_raw, "lean_audit.json replay mismatch")
        pins = check_cached_pins()
        print(
            f"lean_and_pins PASS: {lean_payload['public_theorems']}/{lean_payload['mutations_killed']} "
            f"Lean 4.36.0 theorems/mutations (0 axioms) | {pins['pins_checked']} pins "
            f"({pins['total_declarations']} decls, {pins['vbm_writes']} VBM writes)"
        )
    else:
        OUT_LEAN.parent.mkdir(parents=True, exist_ok=True)
        OUT_LEAN.write_bytes(lean_raw)
        if args.live_pins or not OUT_PINS.is_file():
            pins_payload = fetch_gigalean_pins()
            OUT_PINS.write_bytes(canonical_bytes(pins_payload))
        else:
            pins_payload = check_cached_pins()
        print(
            f"Wrote lean_audit.json ({lean_payload['public_theorems']}/{lean_payload['mutations_killed']} "
            f"theorems/mutations, 0 axioms) & gigalean_pins.json "
            f"({pins_payload['pins_checked']} pins, {pins_payload['total_declarations']} decls, 0 VBM writes)"
        )


if __name__ == "__main__":
    main()
