"""Independent AST-verified zero-local-import cross-checker for Wave 39 Track W39-C.

Imports ONLY Python standard library modules (verified programmatically via
ast.parse). Independently re-reads raw baseline Wave 25 files on 1dcaa9a6,
raw mirrored Wave 28-38 bundles, Lean source matrix definitions, and W39-C
pillar outputs to verify all quantitative claims with zero shared code.
"""

from __future__ import annotations

import ast
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from typing import Any

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"
ALLOWED_STDLIB_MODULES = frozenset(
    {
        "__future__",
        "ast",
        "fractions",
        "hashlib",
        "json",
        "math",
        "os",
        "pathlib",
        "re",
        "subprocess",
        "sys",
        "typing",
    }
)


def _resolve_scratch() -> Path:
    env = os.environ.get("W39C_SCRATCH_MIRROR")
    if env:
        return Path(env)
    return Path.home() / ".local" / "share" / "openresearch" / "files" / "scratch-db17dab4"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _verify_self_ast_zero_local_imports() -> dict[str, Any]:
    src = Path(__file__).read_text(encoding="utf-8")
    tree = ast.parse(src)
    imported: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                imported.append(alias.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            if node.level > 0:
                imported.append(f"<relative:{node.level}>")
            elif node.module:
                imported.append(node.module.split(".")[0])
    disallowed = sorted(set(imported) - ALLOWED_STDLIB_MODULES)
    return {
        "imported_top_level_modules": sorted(set(imported)),
        "disallowed_or_local_imports": disallowed,
        "zero_local_imports_verified": len(disallowed) == 0,
    }


def _dyadic_fraction(d: dict[str, Any]) -> Fraction:
    man = int(d["man"])
    exp = int(d["exp"])
    return Fraction(man << exp, 1) if exp >= 0 else Fraction(man, 1 << (-exp))


def run_independent_crosscheck() -> dict[str, Any]:
    ast_audit = _verify_self_ast_zero_local_imports()
    scratch = _resolve_scratch()
    gate = json.loads((TRACK_DIR / "design_gate.json").read_text(encoding="utf-8"))
    p1 = json.loads((RESULTS_DIR / "p1_master_16x6_matrix.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_scale_ladder_and_audit.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "p3_escape_blueprint.json").read_text(encoding="utf-8"))

    checks: list[dict[str, Any]] = []

    def record(cid: str, passed: bool, detail: str) -> None:
        checks.append({"id": cid, "passed": bool(passed), "detail": detail})

    # C01: AST zero local import check
    record(
        "X01_ast_zero_local_imports",
        ast_audit["zero_local_imports_verified"],
        f"modules={ast_audit['imported_top_level_modules']}",
    )

    # C02: Independent SM48 exact rational anomaly/heat-kernel coefficients
    c_weyl = Fraction(4, 120) + Fraction(48, 40) + Fraction(12, 10)
    a_euler = Fraction(4, 360) + Fraction(11 * 48, 720) + Fraction(31 * 12, 180)
    str_a0 = 4 + 2 * 12 - 2 * 48
    record(
        "X02_sm48_heat_kernel_rationals",
        c_weyl == Fraction(73, 30) and a_euler == Fraction(253, 90) and str_a0 == -68,
        f"c_Weyl={c_weyl}, a_Euler={a_euler}, str[a_0]={str_a0}",
    )

    # C03: Independent EW (+54.67), QCD (+43.80), FLRW (+109.85), Lee 2020 (5.112 meV)
    m_pl = 1.22089e19
    m_p = m_pl / math.sqrt(8.0 * math.pi)
    h_lam = 1.4378e-42 * math.sqrt(0.6847)
    rho_lam = 3.0 * (m_p**2) * (h_lam**2)
    ew_dex = math.log10(((125.25**2) * (246.22**2) / 8.0) / rho_lam)
    qcd_dex = math.log10((0.2**4) / rho_lam)
    s_inf = math.pi * (m_pl**2) / (1e13**2)
    s_ds = math.pi * (m_pl**2) / (h_lam**2)
    flrw_dex = math.log10(s_ds / s_inf)
    lee_mev = 197.3269804 / 38.6
    record(
        "X03_physical_scale_constants",
        abs(round(ew_dex, 2) - 54.67) < 1e-9
        and abs(round(qcd_dex, 2) - 43.80) < 1e-9
        and abs(round(flrw_dex, 2) - 109.85) < 1e-9
        and abs(round(lee_mev, 3) - 5.112) < 1e-9,
        f"EW={ew_dex:.4f}, QCD={qcd_dex:.4f}, FLRW={flrw_dex:.4f}, Lee={lee_mev:.4f} meV",
    )

    # C04: Independent check of all 25 ingested bundle primary JSON SHA-256s directly on disk
    sha_mismatches = 0
    for tr, meta in p1["ingested_bundles"].items():
        rel_after = meta["logical_primary_json"].removeprefix("scratch://")
        actual_sha = _sha256(scratch / rel_after)
        if actual_sha != meta["primary_json_sha256"]:
            sha_mismatches += 1
    record(
        "X04_25_bundle_sha256_replay",
        len(p1["ingested_bundles"]) == 25 and sha_mismatches == 0,
        f"bundles={len(p1['ingested_bundles'])}, sha_mismatches={sha_mismatches}",
    )

    # C05: Independent 16x6 matrix completeness & zero-survivor + CC-oracle zero-survivor checks
    rows = p1["paradigms"]
    gates = ("G1", "G2", "G3", "G4", "G5", "G6")
    joint_surv = [r["id"] for r in rows if all(r["gates"][g] == "PASS" for g in gates)]
    cc_oracle_surv = [
        r["id"] for r in rows if all(r["gates"][g] == "PASS" for g in ("G1", "G2", "G3", "G4", "G6"))
    ]
    g5_fails = sum(1 for r in rows if r["gates"]["G5"] == "FAIL")
    min_fails = min(sum(1 for g in gates if r["gates"][g] == "FAIL") for r in rows)
    record(
        "X05_matrix_zero_survivors_and_g5_universal_fail",
        len(rows) == 16
        and len(joint_surv) == 0
        and len(cc_oracle_surv) == 0
        and g5_fails == 16
        and min_fails == 2,
        f"paradigms={len(rows)}, joint_surv={len(joint_surv)}, cc_oracle_surv={len(cc_oracle_surv)}, g5_fails={g5_fails}, min_fails={min_fails}",
    )

    # C06: Exact cell-by-cell parity between p1_master_16x6_matrix.json and Wave39CMasterBlueprint.lean
    lean_src = (TRACK_DIR / "lean" / "Wave39CMasterBlueprint.lean").read_text(encoding="utf-8")
    lean_status_map = {".pass": "PASS", ".partial_": "PARTIAL", ".open_": "OPEN", ".fail": "FAIL"}
    lean_rows: dict[str, dict[str, str]] = {}
    for m in re.finditer(
        r"\|\s*\.(P\d\d)\s*=>\s*⟨(\.[a-z_]+)\s*,\s*(\.[a-z_]+)\s*,\s*(\.[a-z_]+)\s*,\s*(\.[a-z_]+)\s*,\s*(\.[a-z_]+)\s*,\s*(\.[a-z_]+)⟩",
        lean_src,
    ):
        pid = m.group(1)
        lean_rows[pid] = {
            f"G{i}": lean_status_map[m.group(i + 1)] for i in range(1, 7)
        }
    cell_matches = 0
    for r in rows:
        pid = r["id"]
        if pid in lean_rows:
            for g in gates:
                if lean_rows[pid][g] == r["gates"][g]:
                    cell_matches += 1
    record(
        "X06_python_lean_96cell_exact_parity",
        len(lean_rows) == 16 and cell_matches == 96,
        f"lean_rows={len(lean_rows)}, exact_cell_matches={cell_matches}/96",
    )

    # C07: Independent recomputation of Wave 31-38 Lean theorem & mutation sums from Pillar 2 track ledger
    w31_38_tracks = [t for t in p2["cross_wave_lean_audit"]["tracks"] if t["wave_group"] == "w31_38"]
    thm_sum = sum(t["reported_theorem_count"] for t in w31_38_tracks if t["reported_theorem_count"] is not None)
    mut_sum = sum(t["live_mutations_rejected"] for t in w31_38_tracks if t["live_mutations_rejected"] is not None)
    all_clean = all(t["clean_pure_init"] for t in w31_38_tracks)
    record(
        "X07_waves31_38_lean_totals",
        len(w31_38_tracks) == 23 and thm_sum == 314 and mut_sum == 222 and all_clean,
        f"tracks={len(w31_38_tracks)}, reported_theorems={thm_sum}, mutations_rejected={mut_sum}, all_clean={all_clean}",
    )

    # C08: Independent live verification of all 5 pinned Wave 25 files SHA-256 + exact Fraction hierarchy
    pinned = gate["pinned_wave25_files"]
    sha_ok = all(
        _sha256(REPO_ROOT / spec["path"]) == spec["sha256"] for spec in pinned.values()
    )
    a5_c3 = json.loads((REPO_ROOT / pinned["A5_c3"]["path"]).read_text(encoding="utf-8"))
    a5_c4 = json.loads((REPO_ROOT / pinned["A5_c4"]["path"]).read_text(encoding="utf-8"))
    a1c_e3 = json.loads((REPO_ROOT / pinned["A1c_e3"]["path"]).read_text(encoding="utf-8"))
    a2d_s4 = json.loads((REPO_ROOT / pinned["A2d_s4"]["path"]).read_text(encoding="utf-8"))
    a3g_g2 = json.loads((REPO_ROOT / pinned["A3g_g2"]["path"]).read_text(encoding="utf-8"))

    m1 = Fraction(a5_c3["common_M_primary_GeV"])
    c1 = Fraction(a5_c3["common_c1"])
    hier_ok = True
    for sc in ("1e-6", "1e-10", "H0_over_me"):
        a5_b = Fraction(a5_c3["per_mir_scheme"][sc]["common_bmax_physical_GeV_inv"])
        a5_raw = Fraction(a5_c3["per_mir_scheme"][sc]["common_bmax_Mb_linear_dimless"])
        a1c_b = _dyadic_fraction(a1c_e3["ir_impact_parameter_ceilings"][sc]["b_phys_max_GeV_inv_lb"])
        a2d_b = Fraction(a5_c3["per_mir_scheme"][sc]["audited_a2d_hh_physical_GeV_inv"])
        a3g_b = Fraction(a5_c3["per_mir_scheme"][sc]["audited_a3g_hpsi_physical_GeV_inv"])
        if not (a5_b == a5_raw / m1 and a5_b < a1c_b < a2d_b < a3g_b):
            hier_ok = False
    record(
        "X08_wave25_5of5_sha256_and_3of3_exact_hierarchy",
        sha_ok
        and c1 == Fraction(2801, 100)
        and m1 == Fraction(10219979, 20000000000)
        and a5_c4["mutations_passed"] == 30
        and a5_c4["erratum60_status"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
        and a5_c4["erratum60_status"]["link1_full_pass_granted"] is False
        and a2d_s4["continuous_all_m_amgm_ir_cert_verified"] is True
        and a3g_g2["grade"] == "VERIFIED_PASS"
        and hier_ok,
        f"sha_ok={sha_ok}, c1={c1}, hier_ok={hier_ok}, a5_muts={a5_c4['mutations_passed']}/30",
    )

    # C09: Independent algebraic checks for cross-wave obstruction identities
    # W31-AB 551 identity on grid, W34-A Blinov-Draper gap, W38-B Barvinsky factorization
    id551_ok = all(
        8 * (75 * p * p + 7 * p * q + 2 * q * q) == 551 * p * p + (7 * p + 4 * q) ** 2
        for p in range(-10, 11)
        for q in range(-10, 11)
    )
    barv_ok = all(2 * u * u - u - 3 == (2 * u - 3) * (u + 1) for u in range(-20, 21))
    bd_gap = Fraction(4, 3) - Fraction(1025063428, 1000000000)
    record(
        "X09_cross_wave_algebraic_identities",
        id551_ok and barv_ok and bd_gap > Fraction(308, 1000),
        f"id551_ok={id551_ok}, barv_ok={barv_ok}, bd_gap={float(bd_gap):.6f}",
    )

    # C10: Independent Escape Doors D1, D2, D3 verification
    doors = p3["escape_doors"]
    d_ids = [d["id"] for d in doors]
    d_unclosed = all(d["currently_closed_as_survivor"] is False for d in doors)
    record(
        "X10_three_unclosed_escape_doors",
        d_ids == ["D1", "D2", "D3"] and d_unclosed,
        f"door_ids={d_ids}, all_unclosed={d_unclosed}",
    )

    # C11: Independent live quarantine non-ancestry check
    q_rcs = {}
    for sha in gate["quarantined_commits"]:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        q_rcs[sha] = proc.returncode
    record(
        "X11_quarantine_non_ancestors",
        all(rc == 1 for rc in q_rcs.values()),
        f"exit_codes={q_rcs}",
    )

    # C12: Independent Lean 4.36.0 gate output check
    lean_json_path = RESULTS_DIR / "lean_verification.json"
    lean_passed = False
    lean_detail = "missing lean_verification.json"
    if lean_json_path.is_file():
        ld = json.loads(lean_json_path.read_text(encoding="utf-8"))
        lean_passed = (
            bool(ld.get("lean_gate_passed"))
            and int(ld.get("theorem_count", 0)) >= 16
            and int(ld.get("live_mutations_rejected", 0)) >= 10
            and int(ld.get("external_imports_count", 1)) == 0
            and int(ld.get("warnings_count", 1)) == 0
        )
        lean_detail = (
            f"theorems={ld.get('theorem_count')}, muts={ld.get('live_mutations_rejected')}/"
            f"{ld.get('live_mutations_total')}, passed={ld.get('lean_gate_passed')}"
        )
    record("X12_w39c_lean_certificate_gate", lean_passed, lean_detail)

    passed_count = sum(1 for c in checks if c["passed"])
    all_passed = passed_count == len(checks)

    return {
        "schema_version": "w39c-crosscheck-v1",
        "track": "W39-C",
        "ast_import_audit": ast_audit,
        "checks_total": len(checks),
        "checks_passed": passed_count,
        "all_checks_passed": all_passed,
        "checks": checks,
    }


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    res = run_independent_crosscheck()
    out_path = RESULTS_DIR / "crosscheck_independent.json"
    out_path.write_text(
        json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(
        f"Independent crosscheck complete: {res['checks_passed']}/{res['checks_total']} passed, "
        f"zero_local_imports={res['ast_import_audit']['zero_local_imports_verified']}, "
        f"all_passed={res['all_checks_passed']}"
    )
    if not res["all_checks_passed"]:
        for c in res["checks"]:
            if not c["passed"]:
                print(f"  FAILED: {c['id']} -> {c['detail']}")
        sys.exit(1)


if __name__ == "__main__":
    main()
