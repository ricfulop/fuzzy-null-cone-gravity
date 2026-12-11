"""Formal Lean 4.36.0 verification (26 zero-axiom Pure-Init theorems + 26 live semantic mutations
in isolated temporary directories) and read-only GigaLean HTTPS GET pins (5 pins, 0 VBM writes).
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

LEAN_FILE = HERE / "lean/Wave59ABBridge.lean"
NAMESPACE = "Wave59ABBridge"
TOOLCHAIN = "leanprover/lean4:v4.36.0"
OUT_LEAN = HERE / "results/lean_audit.json"
OUT_PINS = HERE / "results/gigalean_pins.json"

# 26 targeted, typeable semantic mutations (1 per public theorem)
LEAN_MUTATIONS = {
    "codressed_similarity_preserves_product": ("conjU R u (R.mul a b)", "conjU R u (R.mul b a)"),
    "codressed_similarity_preserves_commutator": ("conjU R u (rcomm R a b)", "conjU R u (rcomm R b a)"),
    "codressed_lie_relation_exact_covariance": ("conjU R u (rsub R (rcomm R a b) c)", "conjU R u (R.add (rcomm R a b) c)"),
    "codressed_spacelike_microcausality_preserved": ("rcomm R (conjU R u a) (conjU R u b) = R.zero", "rcomm R (conjU R u a) (conjU R u b) = R.one"),
    "projected_truncation_commutator_obstruction": ("(R.mul (R.mul (R.mul p a) q) (R.mul b p))", "(R.mul (R.mul (R.mul p b) q) (R.mul a p))"),
    "signed_coordinate_shift_bijection_cancel": ("zEq (zSub (zAdd q w) w) q ∧", "zEq (zSub (zAdd q w) w) w ∧"),
    "physical_halfline_spill_obstruction": ("zLt (zSub (zOfNat r) (zOfNat omega)) zZero", "zLt zZero (zSub (zOfNat r) (zOfNat omega))"),
    "curvature_raw_quadratic_area_decay": ("c * (a1 * a1) < c * (a2 * a2)", "c * (a2 * a2) < c * (a1 * a1)"),
    "curvature_norm_linear_area_decay": ("c * a1 < c * a2", "c * a2 < c * a1"),
    "fixed_k_normalized_turnover_inequality": ("epsK * a1 < epsK * a2", "epsK * a2 < epsK * a1"),
    "double_scaling_dominance_condition": ("eK + cG < 2 * cG", "2 * cG < eK + cG"),
    "operator_norm_quadratic_k_growth": ("c * (k1 * k1) < c * (k2 * k2)", "c * (k2 * k2) < c * (k1 * k1)"),
    "spacelike_gravitational_dressing_monotone_decay": ("g * a1 < g * a2 ∧", "g * a2 < g * a1 ∧"),
    "regge_strip_slope_strictly_below_two": ("2 * uMax - 2 * q2 < 2 * uMax", "2 * uMax < 2 * uMax - 2 * q2"),
    "sharp_boxcar_step_jump_positive": ("0 < w * res", "w * res = 0"),
    "smooth_vs_sharp_precursor_ordering": ("pSmooth < pSharp", "pSharp < pSmooth"),
    "ews_static_codressing_invariance": ("conjU R u (R.mul (R.star s) (R.deriv s))", "conjU R u (R.mul (R.deriv s) (R.star s))"),
    "ews_energy_dependent_rotation_extra_term": ("(rsub R (R.mul (R.mul (R.star s) a) s) a)", "(R.add (R.mul (R.mul (R.star s) a) s) a)"),
    "ews_one_sided_causal_shift_exact": ("(R.mul (R.mul (R.star s) a) s)", "(R.mul (R.mul s a) (R.star s))"),
    "ews_causal_delay_preserved_under_nonneg_shift": ("q0 ≤ q0 + shift ∧", "q0 + shift ≤ q0 ∧"),
    "cayley_unitarity_and_elastic_contraction": ("+ (4 * b2) =", "+ (2 * b2) ="),
    "four_regulator_r3_r4_strict_separation": ("zLt (zMul (zOfNat s3) (zNeg (zOfNat s4))) zZero", "zLt zZero (zMul (zOfNat s3) (zNeg (zOfNat s4)))"),
    "verdict_partition_exhaustiveness": ("BridgeVerdict.invalidFailClosed := by", "BridgeVerdict.abBridgeObstructed := by"),
    "verdict_fail_closed_priority": ("= BridgeVerdict.invalidFailClosed := by", "= BridgeVerdict.abBridgePartiallyScoped := by"),
    "verdict_obstruction_beats_scope_closure": ("= BridgeVerdict.abBridgeObstructed := by", "= BridgeVerdict.abBridgeClosedAsymptotically := by"),
    "verdict_closed_requires_unobstructed_and_full_scope": ("(valid = true ∧ obstructed = false ∧ allScopeClosed = true)", "(valid = true ∧ obstructed = true ∧ allScopeClosed = true)"),
}

GIGALEAN_PINS = (
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Ring/Defs.lean", "ordered ring scaling inequalities"),
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Field/Basic.lean", "ordered field asymptotic quotients"),
    ("leanprover-community/mathlib4", "Mathlib/LinearAlgebra/Matrix/PosDef.lean", "Hermitian PSD EWS and microcausality Gram matrices"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean", "C-infinity Friedrichs eikonal and Regge scaling"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean", "optical flux and causal light-bending controls"),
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


def run_lean_audit() -> dict:
    source = LEAN_FILE.read_text(encoding="utf-8")
    stripped = re.sub(r"(?m)--.*$", "", source)
    imports_found = len(re.findall(r"(?m)^\s*import\b", stripped))
    axioms_decl = len(re.findall(r"(?m)^\s*axiom\b", stripped))
    sorry_found = len(re.findall(r"\b(?:sorry|admit|native_decide|decide|unsafe|implemented_by|extern|partial)\b", stripped))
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

    with tempfile.TemporaryDirectory(prefix="wave59-lean-") as tmp_dir:
        tmp = Path(tmp_dir)
        clean_file = tmp / "Wave59Clean.lean"
        clean_file.write_text(source + axiom_queries + "\n", encoding="utf-8")
        res = subprocess.run(cmd + [str(clean_file)], text=True, capture_output=True, timeout=60, env=os.environ)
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
            mfile = tmp / f"mut_{name}.lean"
            mfile.write_text(mutated, encoding="utf-8")
            attempt = subprocess.run(cmd + [str(mfile)], text=True, capture_output=True, timeout=60, env=os.environ)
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
        req = Request(url, headers={"User-Agent": "Wave59ABBridge/1.0"}, method="GET")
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
        require(
            type(sorry_c) is int and sorry_c == 0 and type(axiom_c) is int and axiom_c == 0 and len(decls) > 0,
            f"invalid GigaLean response for {path}",
        )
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
    require(
        live_lean["axioms"] == 0 and live_lean["sorry"] == 0 and live_lean["imports"] == 0 and live_lean["ground_filler"] == 0,
        "Lean hygiene failed",
    )

    saved_pins = parse(OUT_PINS.read_bytes())
    require(saved_pins["vbm_writes"] == 0, "nonzero VBM writes")
    require(saved_pins["pins_checked"] == len(GIGALEAN_PINS) >= 4, "pin count mismatch")
    require(
        saved_pins["total_sorry"] == 0 and saved_pins["total_axioms"] == 0 and saved_pins["total_declarations"] > 0,
        "pin hygiene failed",
    )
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
