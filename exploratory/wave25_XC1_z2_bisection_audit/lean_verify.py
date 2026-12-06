"""Lean 4.36.0 pure-Init verifier, axiom checker, and live mutation suite for XC1Audit.lean."""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "XC1Audit.lean"

THEOREMS = (
    "XC1Audit.tau41_class_sum",
    "XC1Audit.adjunction_CH",
    "XC1Audit.adjunction_M5bar",
    "XC1Audit.adjunction_gamma0",
    "XC1Audit.koszul_kernel_class",
    "XC1Audit.z2_recombination_and_charges",
    "XC1Audit.z2_forbids_dim4_rpv",
    "XC1Audit.z2_allows_yukawas_mu_and_dim5",
    "XC1Audit.split_higgs_ny_conservation",
    "XC1Audit.split_higgs_dt_splitting",
    "XC1Audit.p1_zero_triplet_single_doublet",
    "XC1Audit.yukawa_point_conservation",
    "XC1Audit.optionA_koszul_is_2c1",
    "XC1Audit.optionA_degree_completeness",
    "XC1Audit.dp2_p4_witness_cert",
    "XC1Audit.dp3_optA_viable_cert",
    "XC1Audit.dp4_optA_viable_cert",
    "XC1Audit.dp5_optA_viable_cert",
    "XC1Audit.dp6_optA_viable_cert",
    "XC1Audit.dp7_optA_viable_cert",
    "XC1Audit.dp8_optA_viable_cert",
    "XC1Audit.dp2_zero_yukawa_counterexample",
    "XC1Audit.dp3_optB_koszul_obstruction",
    "XC1Audit.audit_totals_identity",
)

MUTATIONS = (
    (
        "M1_class_sum_kbar_12_to_11",
        "let rhs : List Int := [12, 0, -5]",
        "let rhs : List Int := [11, 0, -5]",
    ),
    (
        "M2_rpv_dim4_parity_1_to_0",
        "(q10 + q5M + q5M) % 2 = 1",
        "(q10 + q5M + q5M) % 2 = 0",
    ),
    (
        "M3_dp2_p4_genus_41_to_40",
        "69 6 10 1 6 41 = true",
        "69 6 10 1 6 40 = true",
    ),
    (
        "M4_zero_yukawa_dot_0_to_1",
        "picDot C1 T10 = 0",
        "picDot C1 T10 = 1",
    ),
    (
        "M5_koszul_h1_2_to_0",
        "h1D0 = 2",
        "h1D0 = 0",
    ),
)


def _lean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        capture_output=True,
        text=True,
        env=_lean_env(),
        check=False,
    )


def verify_lean() -> dict[str, object]:
    src = LEAN_FILE.read_text(encoding="utf-8")
    assert LEAN_BIN.is_file(), f"Lean 4.36.0 binary not found at {LEAN_BIN}"

    # Static bans: no sorry, no native_decide, no non-Init imports
    has_sorry = bool(re.search(r"\bsorry\b", src))
    has_native_decide = bool(re.search(r"\bnative_decide\b", src))
    imports = re.findall(r"^\s*import\s+(\S+)", src, flags=re.MULTILINE)
    pure_init = len(imports) == 0 or all(imp == "Init" or imp.startswith("Init.") for imp in imports)

    # 1. Compile main file cleanly
    proc = _run_lean(LEAN_FILE)
    compile_ok = proc.returncode == 0
    warnings_count = len(re.findall(r"\bwarning:", proc.stdout + "\n" + proc.stderr))

    # 2. Check #print axioms on every theorem via temporary copy
    axioms_by_theorem: dict[str, list[str]] = {}
    all_axioms: set[str] = set()
    with tempfile.TemporaryDirectory() as tmpdir:
        probe_path = Path(tmpdir) / "AxiomProbe.lean"
        prints = "\n".join(f"#print axioms {thm}" for thm in THEOREMS)
        probe_path.write_text(src + "\n\n" + prints + "\n", encoding="utf-8")
        aproc = _run_lean(probe_path)
        assert aproc.returncode == 0, f"Axiom probe failed:\n{aproc.stdout}\n{aproc.stderr}"
        for line in aproc.stdout.splitlines():
            m_none = re.match(r"^'(\S+)' does not depend on any axioms$", line.strip())
            if m_none:
                axioms_by_theorem[m_none.group(1)] = []
                continue
            m_some = re.match(r"^'(\S+)' depends on axioms: \[(.*)\]$", line.strip())
            if m_some:
                axs = [a.strip() for a in m_some.group(2).split(",") if a.strip()]
                axioms_by_theorem[m_some.group(1)] = axs
                all_axioms.update(axs)

    assert len(axioms_by_theorem) == len(THEOREMS), (
        f"Expected {len(THEOREMS)} axiom reports, got {len(axioms_by_theorem)}"
    )
    disallowed_axioms = sorted(all_axioms - ALLOWED_AXIOMS)

    # 3. Run live failing mutations on temporary copies
    mutation_results = []
    with tempfile.TemporaryDirectory() as tmpdir:
        for mid, target, replacement in MUTATIONS:
            assert src.count(target) == 1, f"Mutation {mid} target not unique in XC1Audit.lean"
            mut_path = Path(tmpdir) / f"{mid}.lean"
            mut_path.write_text(src.replace(target, replacement, 1), encoding="utf-8")
            mproc = _run_lean(mut_path)
            mutation_results.append({
                "id": mid,
                "returncode": int(mproc.returncode),
                "rejected": mproc.returncode != 0,
            })

    ver = subprocess.run(
        [str(LEAN_BIN), "--version"],
        capture_output=True,
        text=True,
        env=_lean_env(),
        check=True,
    ).stdout.strip()

    return {
        "lean_version": ver,
        "file": LEAN_FILE.name,
        "pure_init": pure_init,
        "imports": imports,
        "compile_ok": compile_ok,
        "warnings": warnings_count,
        "has_sorry": has_sorry,
        "has_native_decide": has_native_decide,
        "theorem_count": len(THEOREMS),
        "axioms_used": sorted(all_axioms),
        "disallowed_axioms": disallowed_axioms,
        "axioms_subset_allowed": len(disallowed_axioms) == 0,
        "mutations_tested": len(mutation_results),
        "mutations_rejected": sum(1 for m in mutation_results if m["rejected"]),
        "mutations": mutation_results,
        "pass": (
            compile_ok
            and pure_init
            and warnings_count == 0
            and not has_sorry
            and not has_native_decide
            and len(disallowed_axioms) == 0
            and all(m["rejected"] for m in mutation_results)
            and len(mutation_results) >= 3
        ),
    }


if __name__ == "__main__":
    res = verify_lean()
    (HERE / "lean_status.json").write_text(
        json.dumps(res, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(res, indent=2, allow_nan=False))
    if not res["pass"]:
        raise SystemExit(1)
