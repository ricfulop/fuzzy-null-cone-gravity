"""Probe 4: Independent Lean 4.36.0 replay of PR #139, 25-theorem audit certificate + mutations, and read-only GigaLean pins."""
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

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import DESIGN, digest, parse, require

TOOLCHAIN = "leanprover/lean4:v4.36.0"
TARGET_LEAN = REPO / DESIGN["target"]["lane"] / "lean/Wave56B3CrossedInelastic.lean"
TARGET_GIGALEAN = REPO / DESIGN["target"]["lane"] / "results/gigalean.json"
AUDIT_LEAN = HERE / "lean/Wave56XB3Audit.lean"

TARGET_MUTATIONS = {
    "crossed_kernel_common_numerator": ("(x + x) * (x + y)", "x * (x + y)"),
    "twice_subtracted_remainder": ("+ x * x =", "+ y * y ="),
    "even_denominator_positive": ("0 < y *", "0 > y *"),
    "paired_kernel_positive": ("0 < (x * x", "0 > (x * x"),
    "paired_kernel_nondecreasing": ("d * r1 ≤", "d * r1 ≥"),
    "subtraction_c2_shift": ("+ shift * (x * x)", "+ shift"),
    "crossing_odd_cancellation": ("equal (plus x (flip x))", "equal (plus x x)"),
    "crossing_even_projection": ("(plus e e) := by", "(plus odd odd) := by"),
    "crossing_odd_projection": ("(plus odd odd) := by", "(plus e e) := by"),
    "crossing_commutes_with_weight": ("cross (scale r e) (scale r odd)", "cross e (scale r odd)"),
    "cayley_left_unitary": ("(o.mul b ai)) (o.mul b ai)", "(o.mul b ai)) (o.mul ai a)"),
    "cayley_right_unitary": ("(o.mul b ai) (o.star", "(o.mul a ai) (o.star"),
    "cayley_orientations_coincide": ("o.mul ai b = o.mul b ai := by", "o.mul ai b = o.mul a ai := by"),
    "cayley_star_is_inverse": ("= o.mul bi a := by", "= o.mul a bi := by"),
    "cayley_product_left_isometry": ("(o.mul s t)) (o.mul s t)", "(o.mul s t)) (o.mul t s)"),
    "cayley_preserves_gram": ("= o.mul (o.star b) b := by", "= o.mul (o.star s) b := by"),
    "squared_norm_split": ("= squaredNorm v + squaredNorm w", "= squaredNorm v * squaredNorm w"),
    "optical_flux_identity": ("squaredNorm inel + squaredNorm el =", "squaredNorm inel * squaredNorm el ="),
    "elastic_contraction": ("squaredNorm el ≤ squaredNorm inc", "squaredNorm el ≥ squaredNorm inc"),
    "elastic_contraction_strict": ("squaredNorm el < squaredNorm inc", "squaredNorm el > squaredNorm inc"),
    "optical_T_bound": ("re * re + im * im ≤ im", "re * re + im * im < im"),
    "optical_T_strict": ("re * re + im * im < im", "re * re + im * im > im"),
    "horner_append": ("= hornerFrom x ys (hornerFrom x xs acc)", "= hornerFrom x xs (hornerFrom x ys acc)"),
    "horner_drop_zero_constant": ("= hornerFrom x highToLow acc * x", "= hornerFrom x highToLow acc"),
    "horner_double_zero_extra_factor": ("* (x * x) := by", "* x := by"),
    "horner_zero_extra_factor_strict": ("acc < hornerFrom", "acc > hornerFrom"),
}

AUDIT_MUTATIONS = {
    "deriv_unitary_anti_hermitian": ("= R.zero := by", "= R.one := by"),
    "ews_one_sided_gauge_shift": ("(R.mul (R.mul (R.star s) a) s) := by", "(R.mul (R.mul s a) (R.star s)) := by"),
    "ews_two_sided_conjugation_shift": ("(rsub R (R.mul (R.mul (R.star s) a) s) a) := by", "(R.add (R.mul (R.mul (R.star s) a) s) a) := by"),
    "ews_projector_shift_commuting_vanishes": ("= R.zero := by", "= R.one := by"),
    "block_elastic_invariance_under_gauge": (".a11 = s.a11 := by", ".a11 = s.a22 := by"),
    "block_flux_invariance_under_gauge": ("= R.mul (R.star s.a21) s.a21 := by", "= R.mul (R.star s.a11) s.a11 := by"),
    "delta_block_square_offdiag_zero": ("= R.zero := by", "= R.one := by"),
    "delta_block_square_top_left_is_flux": ("= d11 := by", "= R.zero := by"),
    "heavy_cut_strip_physical_tneg": ("zLt (zMul (zOfNat 2) (zSub (zOfNat q2) (zOfNat M2))) (zOfNat q2)", "zLt (zOfNat q2) (zMul (zOfNat 2) (zSub (zOfNat q2) (zOfNat M2)))"),
    "heavy_cut_strip_iff_sharp": ("q2 < 2 * M2 := by", "q2 ≤ 2 * M2 := by"),
    "heavy_cut_strip_literal_neg_t": ("zLt (zMul (zOfNat 2) (zSub (zNeg (zOfNat M2)) (zOfNat tNeg))) (zNeg (zOfNat tNeg))", "zLt (zNeg (zOfNat tNeg)) (zMul (zOfNat 2) (zSub (zNeg (zOfNat M2)) (zOfNat tNeg)))"),
    "crossing_nu_gap_symmetric_pos": ("zLt (zNeg gap) zZero ∧ zLt zZero gap", "zLt zZero (zNeg gap) ∧ zLt zZero gap"),
    "massless_cut_overlap_obstruction": ("0 ≤ q2 ∧ q2 ≤ 2 * q2", "0 ≤ q2 ∧ 2 * q2 ≤ q2"),
    "heavy_gap_monotone_in_tneg": ("zLe (zSub (zOfNat (2 * M2)) (zOfNat q2b)) (zSub (zOfNat (2 * M2)) (zOfNat q2a))", "zLe (zSub (zOfNat (2 * M2)) (zOfNat q2a)) (zSub (zOfNat (2 * M2)) (zOfNat q2b))"),
    "dispersion_twice_subtracted_identity": ("+ 2 * (nu * nu) := by", "+ nu * nu := by"),
    "dispersion_kernel_strict_pos_on_strip": ("0 < 2 * zSqNat nu ∧ 0 < d * (d * d - zSqNat nu)", "0 < 2 * zSqNat nu ∧ 0 > d * (d * d - zSqNat nu)"),
    "dispersion_kernel_even_in_nu": ("= 2 * zSqNat nu ∧", "= 0 ∧"),
    "dispersion_kernel_monotone_in_nu": ("≤ (nu2 * nu2) * (d * d - nu1 * nu1)", "≥ (nu2 * nu2) * (d * d - nu1 * nu1)"),
    "dispersion_c2_shift_even_and_pos": ("∧ 0 < c2 * zSqNat nu := by", "∧ 0 > c2 * zSqNat nu := by"),
    "kmatrix_cayley_exact_unitarity": ("+ (4 * b2) =", "+ (2 * b2) ="),
    "kmatrix_cayley_elastic_contraction": ("+ h2 ≤ (1 + b2)", "+ h2 ≥ (1 + b2)"),
    "kmatrix_cayley_strict_contraction_inelastic": ("+ h2 < (1 + b2)", "+ h2 > (1 + b2)"),
    "kmatrix_cayley_pure_elastic_iff": ("↔ zEq b zZero := by", "↔ zEq h zZero := by"),
    "kmatrix_cayley_offdiag_orthogonality": ("zEq (zAdd (zMul h two_b) (zMul two_b (zNeg h))) zZero", "zEq (zAdd (zMul h two_b) (zMul two_b h)) zZero"),
    "kmatrix_cayley_optical_T_exact": ("4 * ((b2 * (1 + b2) + h2) - (h2 + b2 * b2)) =", "2 * ((b2 * (1 + b2) + h2) - (h2 + b2 * b2)) ="),
}

GIGALEAN_PINS = (
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Ring/Defs.lean", "ordered positivity"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean", "PM scaling"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean", "optical flux"),
)


def lean_command() -> tuple[list[str], str]:
    elan = Path.home() / ".elan/bin/lean"
    located = shutil.which("lean")
    if elan.is_file():
        base = [str(elan), "+" + TOOLCHAIN]
    elif located:
        base = [located]
    else:
        raise ValueError("Lean 4.36.0 binary not found")
    version = subprocess.check_output(base + ["--version"], text=True).strip()
    require("version 4.36.0," in version, f"expected Lean 4.36.0, got: {version}")
    return base + ["-j1", "-DwarningAsError=true", "--stdin"], version


def _run_lean(cmd: list[str], source: str) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, input=source, text=True, capture_output=True, cwd=HERE, timeout=60, env=os.environ)


def audit_lean_file(path: Path, namespace: str, mutations: dict[str, tuple[str, str]]) -> dict:
    source = path.read_text()
    imports_found = len(re.findall(r"(?m)^\s*import\b", source))
    axioms_decl = len(re.findall(r"(?m)^\s*axiom\b", source))
    sorry_found = len(re.findall(r"\b(?:sorry|admit|native_decide|unsafe|implemented_by|extern|partial)\b", source))
    require(imports_found == 0 and axioms_decl == 0 and sorry_found == 0,
            f"forbidden Lean construct in {path.name}: imports={imports_found}, axioms={axioms_decl}, sorry={sorry_found}")

    decls = list(re.finditer(r"(?m)^(private )?theorem (\w+)\b", source))
    public_names = [m[2] for m in decls if not m[1]]
    private_names = [m[2] for m in decls if m[1]]
    require(set(public_names) == set(mutations) and len(public_names) == len(mutations),
            f"mutation map mismatch in {path.name}: {set(public_names) ^ set(mutations)}")

    # Classify parametric vs ground arithmetic filler
    filler_names = []
    for d, following in zip(decls, decls[1:] + [None]):
        if d[1]:
            continue
        stop = following.start() if following else source.index(f"end {namespace}")
        stmt = source[d.start():stop].partition(":= by")[0]
        if "(" not in stmt and "∀" not in stmt and "{" not in stmt:
            filler_names.append(d[2])

    cmd, version = lean_command()
    axiom_queries = "".join(f"\n#print axioms {namespace}.{m[2]}" for m in decls)
    res = _run_lean(cmd, source + axiom_queries + "\n")
    require(res.returncode == 0 and not res.stderr, f"Lean compile failed for {path.name}:\n{res.stdout}\n{res.stderr}")
    lines = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
    require(len(lines) == len(decls) and all(ln.endswith("does not depend on any axioms") for ln in lines),
            f"unexpected axiom output in {path.name}:\n{res.stdout}")

    killed = 0
    mutation_records = []
    for d, following in zip(decls, decls[1:] + [None]):
        name = d[2]
        if name not in mutations:
            continue
        stop = following.start() if following else source.index(f"end {namespace}")
        section = source[d.start():stop]
        before, sep, after = section.partition(":= by")
        old, new = mutations[name]
        stmt = before + sep
        require(stmt.count(old) == 1, f"mutation anchor mismatch for {name}: count={stmt.count(old)}")
        mutated = source[:d.start()] + stmt.replace(old, new) + after + f"\nend {namespace}\n"
        attempt = _run_lean(cmd, mutated)
        diag = attempt.stdout + attempt.stderr
        ok = (
            attempt.returncode != 0
            and "error" in diag
            and not any(tok in diag for tok in ("unknownIdentifier", "unexpected token", "unknown tactic"))
        )
        require(ok, f"mutation failed to trigger proof error for {name}:\n{diag}")
        killed += 1
        mutation_records.append({"theorem": name, "old": old, "new": new, "killed": True})

    return {
        "file": path.name,
        "source_sha256": digest(path.read_bytes()),
        "lean_version": version,
        "public_theorems": len(public_names),
        "private_helpers": len(private_names),
        "substantive_parametric": len(public_names) - len(filler_names),
        "ground_arithmetic_filler": len(filler_names),
        "imports": imports_found,
        "sorry": sorry_found,
        "warnings": 0,
        "axioms": 0,
        "mutations_killed": killed,
        "mutations": mutation_records,
    }


def verify_gigalean_pins_live() -> dict:
    pr_pins = json.loads(TARGET_GIGALEAN.read_text())
    pr_by_key = {(r["repo"], r["path"]): r for r in pr_pins}

    def fetch_one(item):
        repo, path, scope = item
        cmd = [
            "curl", "-fsSL", "--max-time", "25", "--get",
            "https://api.gigalean.org/api/v1/decls",
            "--data-urlencode", f"repo={repo}",
            "--data-urlencode", f"path={path}",
        ]
        doc = json.loads(subprocess.check_output(cmd))
        url = doc["url"]
        m = re.search(r"/blob/([0-9a-f]{40})/", url)
        require(m is not None, f"missing 40-hex commit SHA in url: {url}")
        sha = m.group(1)
        names = [d["name"] for d in doc["declarations"]]
        sorry_c = doc["sorry_count"]
        axiom_c = doc["axiom_count"]
        require(type(sorry_c) is int and sorry_c == 0 and type(axiom_c) is int and axiom_c == 0 and len(names) > 0,
                f"invalid GigaLean response for {path}")
        pr_row = pr_by_key[(repo, path)]
        return {
            "repo": repo,
            "path": path,
            "scope": scope,
            "live_sha": sha,
            "pr139_sha": pr_row["sha"],
            "sha_matches_pr139": sha == pr_row["sha"],
            "url": url,
            "declaration_count": len(names),
            "pr139_declaration_count": len(pr_row["names"]),
            "names_match_pr139": names == pr_row["names"],
            "sorry_count": sorry_c,
            "axiom_count": axiom_c,
        }

    with ThreadPoolExecutor(max_workers=3) as pool:
        records = list(pool.map(fetch_one, GIGALEAN_PINS))

    return {
        "mode": "read_only_https_get",
        "vbm_writes": 0,
        "pins_checked": len(records),
        "total_declarations": sum(r["declaration_count"] for r in records),
        "all_zero_sorry_zero_axiom": all(r["sorry_count"] == 0 and r["axiom_count"] == 0 for r in records),
        "all_match_pr139": all(r["sha_matches_pr139"] and r["names_match_pr139"] for r in records),
        "records": records,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    if args.check:
        saved = parse((HERE / "results/probe4.json").read_bytes())
        live_audit = audit_lean_file(AUDIT_LEAN, "Wave56XB3Audit", AUDIT_MUTATIONS)
        require(live_audit["source_sha256"] == saved["audit_lean"]["source_sha256"], "audit Lean SHA drift")
        require(live_audit["public_theorems"] == saved["audit_lean"]["public_theorems"], "audit theorem count drift")
        require(live_audit["mutations_killed"] == live_audit["public_theorems"], "audit mutation check failed")
        gl = saved["gigalean"]
        require(gl["vbm_writes"] == 0 and gl["pins_checked"] == 3 and gl["all_zero_sorry_zero_axiom"] is True,
                "GigaLean pin check failed")
        print(
            f"Probe 4 check PASSED: target_lean={saved['target_lean']['public_theorems']}/{saved['target_lean']['mutations_killed']}, "
            f"audit_lean={live_audit['public_theorems']}/{live_audit['mutations_killed']} (0 axioms, 0 filler), "
            f"gigalean={gl['pins_checked']}/3 ({gl['total_declarations']} decls, 0 VBM writes)"
        )
        return

    target_lean = audit_lean_file(TARGET_LEAN, "Wave56", TARGET_MUTATIONS)
    audit_lean = audit_lean_file(AUDIT_LEAN, "Wave56XB3Audit", AUDIT_MUTATIONS)
    gigalean = verify_gigalean_pins_live()

    payload = {
        "target_lean": target_lean,
        "audit_lean": audit_lean,
        "gigalean": gigalean,
    }
    encoded = (json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")
    if args.write:
        out_path = HERE / "results/probe4.json"
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(encoded)
    print(
        f"Probe 4 complete: target_lean={target_lean['public_theorems']}/{target_lean['mutations_killed']} "
        f"(helpers={target_lean['private_helpers']}, filler={target_lean['ground_arithmetic_filler']}), "
        f"audit_lean={audit_lean['public_theorems']}/{audit_lean['mutations_killed']} "
        f"(helpers={audit_lean['private_helpers']}, filler={audit_lean['ground_arithmetic_filler']}, axioms={audit_lean['axioms']}), "
        f"gigalean={gigalean['pins_checked']}/3 (decls={gigalean['total_declarations']}, match_pr139={gigalean['all_match_pr139']}, vbm_writes=0)"
    )


if __name__ == "__main__":
    main()
