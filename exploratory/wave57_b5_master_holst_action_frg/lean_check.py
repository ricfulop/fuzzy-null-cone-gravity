"""Live Pure-Init Lean 4.36.0 compiler, empty-axiom verifier, and 100% live semantic mutation tester."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import shutil
import subprocess

from verdict import HERE, canonical_bytes, digest, require

SOURCE = HERE / "lean/Wave57B5MasterHolst.lean"
RESULTS = HERE / "results"
OUT = RESULTS / "lean_audit.json"
TOOLCHAIN = "leanprover/lean4:v4.36.0"

MUTATIONS: dict[str, tuple[str, str]] = {
    "torsion_denom_pos": ("0 < p * p + q * q", "0 > p * p + q * q"),
    "torsion_prefactor_lt_one": ("p * p < p * p + q * q", "p * p > p * p + q * q"),
    "torsion_prefactor_pos_of_pos_gamma": ("0 < p * p ∧ p * p < p * p + q * q", "0 < p * p ∧ p * p > p * p + q * q"),
    "torsion_prefactor_strict_monotone": (") < (p2 * p2)", ") > (p2 * p2)"),
    "torsion_einstein_cartan_gap_strict_antitone": (") < (q1 * q1)", ") > (q1 * q1)"),
    "torsion_prefactor_complement_exact": ("= s * s :=", "= s :="),
    "mercuri_nieh_yan_gamma_cancellation": ("(p * p + q * q), 0⟩ :=", "(p * p), 0⟩ :="),
    "holst_bivector_det_pos_for_real_gamma": ("0 < (p * p + q * q)", "0 > (p * p + q * q)"),
    "extensive_puncture_area_cancellation": ("* (4 * R2 * aBar) :=", "* (R2 * aBar) :="),
    "omega_c_sq_radius_invariant": ("* (4 * R1sq) :=", "* (4 * R2sq) :="),
    "omega_c_sq_strict_monotone_in_stiffness": ("gJ * g1 < pi", "gJ * g1 > pi"),
    "nonextensive_suppressed_by_puncture_count": ("omegaSqNonext < omegaSqNonext * Np", "omegaSqNonext > omegaSqNonext * Np"),
    "cs_level_brown_york_identity": ("* (G * Emax * Emax) :=", "* (G * Emax) :="),
    "lvk_tighter_kerr_bound_raises_stiffness_floor": ("base * eps1 < kMap", "base * eps1 > kMap"),
    "r3_r4_opposite_slope_product_neg": ("sNegP (sMul s3 s4)", "sPos (sMul s3 s4)"),
    "r3_r4_canonical_slope_gap": ("sEq (sMul s3 s4) (sNegNat 2)", "sEq (sMul s3 s4) (sOfNat 2)"),
    "horizon_area_inverse_square_antimonotone": ("C * (e1 * e1) < C", "C * (e1 * e1) > C"),
    "sub_species_energy_exceeds_area_floor": ("Amin < AH :=", "AH < Amin :="),
    "species_weight_weyl_dirac_equivalence": ("nS + 6 * nD + 12 * nV", "nS + 3 * nD + 12 * nV"),
    "running_G_gamma_preserves_r4_monotone_order": ("A * (G1 * g1) < A", "A * (G1 * g1) > A"),
    "frg_uv_fp_requires_antiscreening": ("sNegP Btot :=", "sPos Btot :="),
    "frg_minimal_matter_destabilizes_beyond_grav": ("sPos (sSub", "sNegP (sSub"),
    "frg_nonminimal_scalar_restores_antiscreening": ("sNegP (sSub", "sPos (sSub"),
    "frg_holst_gamma_zero_fixed_point": (") sZero :=", ") (sOfNat 1) :="),
    "frg_daum_reuter_dual_chart_identity": ("(sSub (sMul ghat fPlus) fMinus)) :=", "(sSub fMinus (sMul ghat fPlus))) :="),
    "frg_bs_lorentzian_beta_gamma_neg_below_fp": ("sNegP (sMul", "sPos (sMul"),
    "frg_bs_lorentzian_beta_gamma_pos_above_fp": ("sPos (sMul", "sNegP (sMul"),
    "frg_holst_gamma_reflection_antisymmetry": ("sNeg (sMul (sMul g gamma)", "(sMul (sMul g gamma)"),
}


def lean_command() -> list[str]:
    located = shutil.which("lean")
    elan = Path.home() / ".elan/bin/lean"
    if elan.is_file():
        base = [str(elan), "+" + TOOLCHAIN]
    elif located:
        base = [located]
    else:
        raise ValueError("Lean 4.36.0 binary not found")
    version = subprocess.check_output(base + ["--version"], text=True)
    require("version 4.36.0," in version, f"Lean version mismatch: {version.strip()}")
    return base + ["-j1", "-DwarningAsError=true", "--stdin"]


def _run_lean(command: list[str], source: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        command,
        input=source,
        text=True,
        capture_output=True,
        cwd=HERE,
        timeout=45,
        env=os.environ,
    )


def check_lean() -> dict:
    raw_bytes = SOURCE.read_bytes()
    source = raw_bytes.decode("utf-8")
    require(
        not re.search(
            r"(?m)^\s*(?:import|axiom)\b|\b(?:sorry|admit|native_decide|decide|unsafe|implemented_by|extern|partial)\b",
            source,
        ),
        "Lean source contains forbidden import/axiom/sorry/decide construct",
    )
    decls = list(re.finditer(r"(?m)^(private )?theorem (\w+)\b", source))
    pub_names = [d.group(2) for d in decls if not d.group(1)]
    require(len(pub_names) >= 24, f"expected >= 24 public theorems, got {len(pub_names)}")
    require(set(pub_names) == set(MUTATIONS) and len(pub_names) == len(MUTATIONS), "mutation map coverage mismatch")

    command = lean_command()
    axiom_cmds = "".join(f"\n#print axioms Wave57B5MasterHolst.{d.group(2)}" for d in decls)
    res = _run_lean(command, source + axiom_cmds + "\n")
    require(res.returncode == 0 and not res.stderr and "warning:" not in (res.stdout + res.stderr),
            res.stdout + res.stderr)
    lines = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
    require(len(lines) == len(decls), f"axiom report line count mismatch: {len(lines)} != {len(decls)}")
    for ln in lines:
        require(ln.endswith("does not depend on any axioms"), f"nonzero axiom detected: {ln}")

    # Live semantic statement mutation testing (isolated per theorem, deterministic order)
    end_marker = source.index("end Wave57B5MasterHolst")
    jobs = []
    for idx, d in enumerate(decls):
        name = d.group(2)
        if name not in MUTATIONS:
            continue
        stop = decls[idx + 1].start() if idx + 1 < len(decls) else end_marker
        section = source[d.start():stop]
        before, sep, after = section.partition(":= by")
        require(sep == ":= by", f"missing proof delimiter in {name}")
        statement = before + sep
        old, new = MUTATIONS[name]
        require(statement.count(old) == 1, f"mutation target count != 1 in {name}: {old!r}")
        mutated_src = source[:d.start()] + statement.replace(old, new, 1) + after + "\nend Wave57B5MasterHolst\n"
        jobs.append((name, old, new, mutated_src))

    def _run_mutation(job: tuple[str, str, str, str]) -> tuple[str, dict]:
        name, old, new, mutated_src = job
        mres = _run_lean(command, mutated_src)
        diag = mres.stdout + mres.stderr
        require(
            mres.returncode != 0
            and "error" in diag
            and not any(bad in diag for bad in ("unknownIdentifier", "unexpected token", "unknown tactic")),
            f"semantic mutation failed to trigger proof error in {name}:\n{diag}",
        )
        return name, {"original": old, "mutated": new, "killed": True}

    with ThreadPoolExecutor(max_workers=4) as pool:
        results_list = list(pool.map(_run_mutation, jobs))

    mutation_records = dict(results_list)
    killed = len(mutation_records)

    require(killed == len(pub_names), f"not all mutations killed: {killed}/{len(pub_names)}")
    return {
        "version": "4.36.0",
        "source_relpath": "lean/Wave57B5MasterHolst.lean",
        "source_sha256": digest(raw_bytes),
        "theorems": len(pub_names),
        "private_helpers": len(decls) - len(pub_names),
        "axioms": 0,
        "sorry": 0,
        "warnings": 0,
        "external_imports": 0,
        "all_parametric": True,
        "mutations_killed": killed,
        "mutations": mutation_records,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    record = check_lean()
    encoded = canonical_bytes(record)
    RESULTS.mkdir(exist_ok=True)
    if args.check:
        require(OUT.read_bytes() == encoded, "lean_audit.json replay drift")
    else:
        OUT.write_bytes(encoded)
    print(
        f"Lean 4.36.0 Pure-Init certificate {'verified' if args.check else 'built'}: "
        f"{record['theorems']} parametric theorems (+{record['private_helpers']} helpers), "
        f"{record['mutations_killed']}/{record['theorems']} live semantic mutations killed, "
        f"axioms={record['axioms']}, warnings={record['warnings']}, sha256={record['source_sha256'][:16]}..."
    )


if __name__ == "__main__":
    main()
