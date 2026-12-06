"""Pure-Init Lean 4.36.0 verification and 6-mutation runner for X-D5-Ratio-Info audit."""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "AuditD5RatioInfo.lean"
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})

MUTATIONS: list[tuple[str, str, str]] = [
    (
        "M1_wrong_bellman_selection_direction",
        "if F < 0 then hi * F else lo * F",
        "if F < 0 then lo * F else hi * F",
    ),
    (
        "M2_wrong_sign_rescue_lower_bound",
        "1 * den ≤ 7 * num ∧ 10 * num ≤ 3 * den :=",
        "2 * den ≤ 7 * num ∧ 10 * num ≤ 3 * den :=",
    ),
    (
        "M3_wrong_kantorovich_factor_5",
        "4 * m * M * (W * S2 - S * S) ≤ (M - m) * (M - m) * (S * S) :=",
        "5 * m * M * (W * S2 - S * S) ≤ (M - m) * (M - m) * (S * S) :=",
    ),
    (
        "M4_wrong_endpoint_product_sign",
        "a * b ≤ S * (S - w) :=",
        "a * b ≤ S * (S - w) - 1 :=",
    ),
    (
        "M5_wrong_stress_row_ceil_off_by_one",
        "(81 * 11226835007895673537371 : Int) ≤ 686599805265 * (50 * 26489190025)",
        "(81 * 11226835007895673537371 : Int) ≤ 686599805264 * (50 * 26489190025)",
    ),
    (
        "M6_wrong_hellinger_constant_33",
        "32 * (s * s * s * s) ≤ (s + 1) * (s + 1)",
        "33 * (s * s * s * s) ≤ (s + 1) * (s + 1)",
    ),
    (
        "M7_wrong_bhattacharyya_chord_factor_5",
        "4 * h * H * (W * S) ≤ (h + H) * (h + H) * (R * R) :=",
        "5 * h * H * (W * S) ≤ (h + H) * (h + H) * (R * R) :=",
    ),
    (
        "M8_wrong_d4_d5_fixture_b_sign",
        "((-1) * 2 - 1 : Int) = -3 ∧",
        "((-1) * 2 - 1 : Int) = 3 ∧",
    ),
]


def _run_lean(path: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(path)],
        env=env,
        capture_output=True,
        text=True,
    )


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    lines = stdout.splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i]
        m_none = re.match(r"^'([^']+)' does not depend on any axioms\s*$", ln)
        if m_none:
            out[m_none.group(1)] = []
            i += 1
            continue
        m_dep = re.match(r"^'([^']+)' depends on axioms: \[(.*)$", ln)
        if m_dep:
            name = m_dep.group(1)
            rest = m_dep.group(2)
            while "]" not in rest and i + 1 < len(lines):
                i += 1
                rest += " " + lines[i].strip()
            inner = rest.split("]", 1)[0]
            out[name] = [a.strip() for a in inner.split(",") if a.strip()]
            i += 1
            continue
        i += 1
    return out


def verify_lean(lean_path: Path = LEAN_FILE, run_mutations: bool = True) -> dict[str, Any]:
    src = lean_path.read_text(encoding="utf-8")
    has_import = any(ln.lstrip().startswith("import ") for ln in src.splitlines())
    has_sorry = bool(re.search(r"\bsorry\b", src))
    has_native_decide = "native_decide" in src

    res = _run_lean(lean_path)
    combined = res.stdout + "\n" + res.stderr
    has_warning = "warning:" in combined.lower()
    axioms_map = _parse_axioms(res.stdout)
    disallowed = {
        name: sorted(set(axs) - ALLOWED_AXIOMS)
        for name, axs in axioms_map.items()
        if set(axs) - ALLOWED_AXIOMS
    }
    axiom_free_count = sum(1 for axs in axioms_map.values() if not axs)

    mutation_results: list[dict[str, Any]] = []
    if run_mutations:
        with tempfile.TemporaryDirectory() as td:
            for mut_id, old, new in MUTATIONS:
                if old not in src:
                    raise ValueError(f"Mutation anchor missing for {mut_id}: {old!r}")
                mutated = src.replace(old, new, 1)
                mp = Path(td) / f"{mut_id}.lean"
                mp.write_text(mutated, encoding="utf-8")
                mres = _run_lean(mp)
                mutation_results.append({
                    "id": mut_id,
                    "rejected_by_lean": mres.returncode != 0,
                    "returncode": mres.returncode,
                })

    all_mut_rejected = (not run_mutations) or (
        len(mutation_results) == len(MUTATIONS)
        and all(m["rejected_by_lean"] for m in mutation_results)
    )
    ok = (
        res.returncode == 0
        and not has_import
        and not has_sorry
        and not has_native_decide
        and not has_warning
        and len(axioms_map) == 22
        and not disallowed
        and all_mut_rejected
    )
    return {
        "probe_id": "XD5_P4_lean_formalization_pure_init",
        "grade": "PASS" if ok else "CRITICAL_FAIL",
        "lean_version_bin": str(LEAN_BIN),
        "compile_ok": res.returncode == 0,
        "pure_init_no_imports": not has_import,
        "zero_sorry": not has_sorry,
        "zero_native_decide": not has_native_decide,
        "zero_warnings": not has_warning,
        "theorem_count": len(axioms_map),
        "axiom_free_count": axiom_free_count,
        "all_axioms_allowed": not disallowed,
        "disallowed_axioms": disallowed,
        "axioms_by_theorem": axioms_map,
        "mutations_tested": len(mutation_results),
        "mutations_rejected": sum(1 for m in mutation_results if m["rejected_by_lean"]),
        "mutation_results": mutation_results,
    }


def main() -> None:
    print(json.dumps(verify_lean(), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
