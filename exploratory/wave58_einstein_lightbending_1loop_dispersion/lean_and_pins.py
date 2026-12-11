"""Pillar L3a: Pure-Init Lean 4.36.0 verification (26 theorems + 26 live semantic mutations)
and read-only GigaLean HTTPS GET pins (5 pins, 0 VBM writes).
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
from urllib.parse import urlencode
from urllib.request import Request, urlopen

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import canonical_bytes, digest, parse, require

LEAN_FILE = HERE / "lean/Wave58EinsteinLightBending.lean"
NAMESPACE = "Wave58EinsteinLightBending"
TOOLCHAIN = "leanprover/lean4:v4.36.0"
OUT_LEAN = HERE / "results/lean_audit.json"
OUT_PINS = HERE / "results/gigalean_pins.json"

# 26 targeted, typeable semantic mutations (1 per public theorem)
LEAN_MUTATIONS = {
    "einstein_1pm_deflection_equivalence": ("(4 * g * m) * b1 < (4 * g * m) * b2", "(4 * g * m) * b2 < (4 * g * m) * b1"),
    "einstein_2pm_ratio_monotone_in_b": ("(15 * piN * rs) * b1 < (15 * piN * rs) * b2", "(15 * piN * rs) * b2 < (15 * piN * rs) * b1"),
    "einstein_shapiro_positivity_and_monotonicity": ("4 * gm * log1 ≤ 4 * gm * log2", "4 * gm * log2 ≤ 4 * gm * log1"),
    "uv_suppression_quadratic_scaling": ("ell * ell < b1 * b1", "b1 * b1 < ell * ell"),
    "einstein_1pm_plus_2pm_strictly_exceeds_1pm": ("4 * b * (g * m) < 4 * b * (g * m) + c2 * (g * m) * (g * m)", "4 * b * (g * m) + c2 * (g * m) * (g * m) < 4 * b * (g * m)"),
    "sinpi_eg_min_symmetry": ("natMin y z = natMin z y", "natMin y z = y"),
    "sinpi_eg_bounded_by_half_sum": ("2 * natMin y z ≤ y + z", "y + z ≤ 2 * natMin y z"),
    "mandelstam_su_crossing_involution": ("zEq (zAdd (zAdd u t) s) zZero", "zEq (zAdd u t) zZero"),
    "klt_crossed_channel_helicity_conservation": ("(zAdd (zAdd h1 h2) (zAdd h3 h4))", "(zAdd (zAdd h1 h2) (zAdd h3 h3))"),
    "klt_little_group_weight_additivity": ("(zAdd (zMul (zNeg (zOfNat 2)) hL) (zMul (zNeg (zOfNat 2)) hR))", "(zAdd (zMul (zOfNat 2) hL) (zMul (zNeg (zOfNat 2)) hR))"),
    "heavy_cut_strip_open_iff": ("q2 < 2 * M2 := by", "q2 ≤ 2 * M2 := by"),
    "heavy_cut_nu_gap_strictly_pos": ("zLt (zNeg gap) zZero ∧ zLt zZero gap", "zLt zZero (zNeg gap) ∧ zLt zZero gap"),
    "physical_strip_cap_respects_both_bounds": ("q2 < sHalf ∧ q2 < 2 * M2", "sHalf < q2 ∧ q2 < 2 * M2"),
    "twice_subtracted_dispersion_kernel_identity": ("+ 2 * (nu * nu) := by", "+ nu * nu := by"),
    "dispersion_kernel_pos_and_even_on_strip": ("0 < d * (d * d - zSqNat nu)", "0 > d * (d * d - zSqNat nu)"),
    "dispersion_c2_subtraction_bound_monotone": ("b1 * (nu1 * nu1) ≤ b2 * (nu2 * nu2)", "b2 * (nu2 * nu2) ≤ b1 * (nu1 * nu1)"),
    "ews_one_sided_ws_exact_shift": ("(R.mul (R.mul (R.star s) a) s) := by", "(R.mul (R.mul s a) (R.star s)) := by"),
    "ews_two_sided_conjugation_exact_shift": ("(rsub R (R.mul (R.mul (R.star s) a) s) a) := by", "(R.add (R.mul (R.mul (R.star s) a) s) a) := by"),
    "ews_projected_elastic_block_shift_is_flux": ("= R.mul (R.star s.a21) s.a21 := by", "= R.mul (R.star s.a11) s.a11 := by"),
    "ews_two_sided_delta_sq_offdiag_zero": ("= R.zero := by", "= R.one := by"),
    "ews_two_sided_delta_sq_diag_equals_flux": ("= d11 := by", "= R.zero := by"),
    "block_elastic_and_flux_gauge_invariance": (".a11 = s.a11 ∧", ".a11 = s.a22 ∧"),
    "causal_ews_positivity_preserved_under_psd_shift": ("q0 ≤ q0 + phiPrime * flux", "q0 + phiPrime * flux ≤ q0"),
    "cayley_elastic_unitarity_and_contraction": ("+ (4 * b2) =", "+ (2 * b2) ="),
    "cayley_strict_inelastic_contraction": ("+ h2 < (1 + b2)", "+ h2 > (1 + b2)"),
    "four_regulator_r3_r4_opposite_slope_separation": ("zLt (zMul (zOfNat s3) (zNeg (zOfNat s4))) zZero", "zLt zZero (zMul (zOfNat s3) (zNeg (zOfNat s4)))"),
}

GIGALEAN_PINS = (
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Ring/Defs.lean", "ordered ring positivity"),
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Field/Basic.lean", "ordered field dispersion denominators"),
    ("leanprover-community/mathlib4", "Mathlib/LinearAlgebra/Matrix/PosDef.lean", "Hermitian positive-semidefinite EWS and Gram blocks"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean", "PM deflection and C-infinity eikonal scaling"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean", "optical flux and photon light-bending controls"),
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
    return base + ["-j1", "-DwarningAsError=true", "--stdin"], version


def _run_lean(cmd: list[str], source: str) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, input=source, text=True, capture_output=True, cwd=HERE, timeout=60, env=os.environ)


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

    cmd, version = lean_command()
    axiom_queries = "".join(f"\n#print axioms {NAMESPACE}.{m[2]}" for m in decls)
    res = _run_lean(cmd, source + axiom_queries + "\n")
    require(res.returncode == 0 and not res.stderr, f"Lean compile failed:\n{res.stdout}\n{res.stderr}")
    lines = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
    require(
        len(lines) == len(decls) and all(ln.endswith("does not depend on any axioms") for ln in lines),
        f"unexpected axiom output:\n{res.stdout}",
    )

    killed = 0
    records = []
    for d, following in zip(decls, decls[1:] + [None]):
        name = d[2]
        if name not in LEAN_MUTATIONS:
            continue
        stop = following.start() if following else source.index(f"end {NAMESPACE}")
        section = source[d.start():stop]
        before, sep, after = section.partition(":= by")
        old, new = LEAN_MUTATIONS[name]
        stmt = before + sep
        require(stmt.count(old) == 1, f"mutation anchor mismatch for {name}: count={stmt.count(old)}")
        mutated = source[:d.start()] + stmt.replace(old, new) + after + f"\nend {NAMESPACE}\n"
        attempt = _run_lean(cmd, mutated)
        diag = attempt.stdout + attempt.stderr
        ok = (
            attempt.returncode != 0
            and "error" in diag
            and not any(tok in diag for tok in ("unknownIdentifier", "unexpected token", "unknown tactic"))
        )
        require(ok, f"mutation failed to trigger proof error for {name}:\n{diag}")
        killed += 1
        records.append({"theorem": name, "old": old, "new": new, "killed": True})

    return {
        "file": LEAN_FILE.name,
        "source_sha256": digest(LEAN_FILE.read_bytes()),
        "lean_version": "4.36.0",
        "lean_version_full": version,
        "public_theorems": len(public_names),
        "private_helpers": len(private_names),
        "substantive_parametric": len(public_names) - len(filler_names),
        "ground_filler": len(filler_names),
        "all_parametric": len(filler_names) == 0,
        "imports": imports_found,
        "sorry": sorry_found,
        "warnings": 0,
        "axioms": 0,
        "mutations_killed": killed,
        "mutations": records,
    }


def fetch_gigalean_pins() -> dict:
    """Strictly read-only HTTPS GET verification of 5 GigaLean declaration pins (0 VBM writes)."""
    def fetch_one(item):
        repo, path, role = item
        url = "https://api.gigalean.org/api/v1/decls?" + urlencode({"repo": repo, "path": path})
        req = Request(url, headers={"User-Agent": "Wave58EinsteinLightBending/1.0"}, method="GET")
        with urlopen(req, timeout=25) as resp:
            status = resp.status
            raw = resp.read()
        require(status == 200, f"HTTP {status} for {repo}/{path}")
        doc = json.loads(raw.decode("utf-8"))
        blob_url = doc["url"]
        m = re.search(r"/blob/([0-9a-f]{40})/", blob_url)
        require(m is not None, f"missing 40-hex commit SHA in url: {blob_url}")
        sha = m.group(1)
        decls = [
            {
                "kind": d["kind"],
                "name": d["name"],
                "signature_sha256": digest(d["signature"].encode("utf-8")),
            }
            for d in doc["declarations"]
        ]
        sig_digest = digest(json.dumps(decls, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8"))
        sorry_c = doc["sorry_count"]
        axiom_c = doc["axiom_count"]
        require(type(sorry_c) is int and sorry_c == 0 and type(axiom_c) is int and axiom_c == 0 and len(decls) > 0,
                f"invalid GigaLean response for {path}")
        return {
            "repo": repo,
            "path": path,
            "role": role,
            "http_status": status,
            "commit_sha": sha,
            "url": blob_url,
            "declaration_count": len(decls),
            "declarations_sha256": sig_digest,
            "response_sha256": digest(raw),
            "sorry_count": sorry_c,
            "axiom_count": axiom_c,
            "verified": True,
        }

    with ThreadPoolExecutor(max_workers=5) as pool:
        records = list(pool.map(fetch_one, GIGALEAN_PINS))

    return {
        "mode": "read_only_https_get",
        "vbm_writes": 0,
        "pins_checked": len(records),
        "total_declarations": sum(r["declaration_count"] for r in records),
        "total_sorry": sum(r["sorry_count"] for r in records),
        "total_axioms": sum(r["axiom_count"] for r in records),
        "records": records,
    }


def check_offline() -> None:
    saved_lean = parse(OUT_LEAN.read_bytes())
    live_lean = run_lean_audit()
    require(live_lean["source_sha256"] == saved_lean["source_sha256"], "Lean source SHA drift")
    require(live_lean["public_theorems"] == saved_lean["public_theorems"] >= 24, "Lean theorem count drift")
    require(live_lean["mutations_killed"] == live_lean["public_theorems"], "Lean mutation check failed")
    require(live_lean["axioms"] == 0 and live_lean["sorry"] == 0 and live_lean["imports"] == 0 and live_lean["ground_filler"] == 0, "Lean hygiene failed")

    saved_pins = parse(OUT_PINS.read_bytes())
    require(saved_pins["vbm_writes"] == 0, "nonzero VBM writes")
    require(saved_pins["pins_checked"] == len(GIGALEAN_PINS), "pin count mismatch")
    require(saved_pins["total_sorry"] == 0 and saved_pins["total_axioms"] == 0 and saved_pins["total_declarations"] > 0, "pin hygiene failed")
    for rec in saved_pins["records"]:
        require(
            rec["http_status"] == 200
            and rec["verified"] is True
            and rec["sorry_count"] == 0
            and rec["axiom_count"] == 0
            and bool(re.fullmatch(r"[0-9a-f]{40}", rec["commit_sha"]))
            and bool(re.fullmatch(r"[0-9a-f]{64}", rec["declarations_sha256"])),
            f"invalid pin record: {rec}",
        )
    print(
        f"Lean + GigaLean check PASSED: {live_lean['public_theorems']}/{live_lean['mutations_killed']} "
        f"Lean 4.36.0 theorems/mutations (0 axioms, 0 sorry, 0 imports, 0 filler) | "
        f"{saved_pins['pins_checked']} GigaLean pins ({saved_pins['total_declarations']} decls, 0 VBM writes)"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.write:
        OUT_LEAN.parent.mkdir(parents=True, exist_ok=True)
        lean_res = run_lean_audit()
        pins_res = fetch_gigalean_pins()
        OUT_LEAN.write_bytes(canonical_bytes(lean_res))
        OUT_PINS.write_bytes(canonical_bytes(pins_res))
        print(
            f"Lean + GigaLean written: {lean_res['public_theorems']}/{lean_res['mutations_killed']} "
            f"(helpers={lean_res['private_helpers']}, filler={lean_res['ground_filler']}, axioms={lean_res['axioms']}) | "
            f"{pins_res['pins_checked']} pins ({pins_res['total_declarations']} decls, 0 VBM writes)"
        )
    elif args.check:
        check_offline()
    else:
        parser.error("specify --write or --check")


if __name__ == "__main__":
    main()
