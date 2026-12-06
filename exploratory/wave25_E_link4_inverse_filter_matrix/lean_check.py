"""Compile pure-Init Lean 4.36.0 theorems and run 28 live Lean mutation checks."""

from __future__ import annotations

import hashlib
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Any

TRACK_DIR = pathlib.Path(__file__).resolve().parent
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))

import classifier as clf  # noqa: E402


def _resolve_lean_bin() -> str:
    env_bin = os.environ.get("LEAN_BIN")
    if env_bin:
        return env_bin
    elan_bin = pathlib.Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if elan_bin.exists():
        return str(elan_bin)
    return shutil.which("lean") or "lean"


LEAN_BIN = _resolve_lean_bin()
LEAN_FILE = TRACK_DIR / "lean" / "InverseFilterMatrix.lean"
OUT_STATUS = TRACK_DIR / "results" / "lean_status.json"
ALLOWED_AXIOMS = {"propext", "Quot.sound", "Classical.choice"}


def _run_lean(path: pathlib.Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [LEAN_BIN, str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
        timeout=60,
    )


def _parse_axioms(stdout: str) -> dict[str, list[str]]:
    axioms: dict[str, list[str]] = {}
    for line in stdout.splitlines():
        m_dep = re.match(r"^'([^']+)' depends on axioms: \[(.*)\]$", line.strip())
        if m_dep:
            name = m_dep.group(1)
            raw = [tok.strip() for tok in m_dep.group(2).split(",") if tok.strip()]
            axioms[name] = raw
            continue
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms[m_none.group(1)] = []
    return axioms


def _apply_mutation(source: str, pattern: str, replacement: str) -> str:
    updated, count = re.subn(pattern, replacement, source, count=1)
    if count != 1 or updated == source:
        raise RuntimeError(f"Mutation did not change Lean source for pattern: {pattern!r}")
    return updated


def check_lean() -> dict[str, Any]:
    source = LEAN_FILE.read_text(encoding="utf-8")
    source_sha = hashlib.sha256(source.encode("utf-8")).hexdigest()

    has_sorry = bool(re.search(r"\bsorry\b", source))
    has_native_decide = bool(re.search(r"\bnative_decide\b", source))
    has_import = bool(re.search(r"(?m)^\s*import\s+", source))

    proc = _run_lean(LEAN_FILE)
    combined_out = (proc.stdout or "") + "\n" + (proc.stderr or "")
    warning_count = sum(1 for line in combined_out.splitlines() if "warning:" in line.lower())
    axioms_map = _parse_axioms(proc.stdout or "")
    unique_axioms = sorted({ax for axs in axioms_map.values() for ax in axs})
    allowed_axioms_only = set(unique_axioms).issubset(ALLOWED_AXIOMS)
    if "sorryAx" in unique_axioms:
        has_sorry = True

    mutations_spec: list[tuple[str, str, str]] = [
        (
            "M1_open_promotes_to_survives",
            r"else AggStatus\.unresolvedOrOpen",
            "else AggStatus.survivesDay0",
        ),
        (
            "M2_excluded_loses_dominance",
            r"if hasExcluded xs then AggStatus\.excludedDay0",
            "if hasExcluded xs then AggStatus.unresolvedOrOpen",
        ),
        (
            "M3_box_386_marked_contained",
            r"else if aLo ≥ 10 ∧ lLo > 386 ∧ lHi ≤ 1000 then SlotStatus\.excluded",
            "else if aLo ≥ 10 ∧ lLo ≥ 386 ∧ lHi ≤ 1000 then SlotStatus.excluded",
        ),
        (
            "M4_thermal_contact_17_compatible",
            r"if hi < 17 then SlotStatus\.compatible else SlotStatus\.unresolved",
            "if hi ≤ 17 then SlotStatus.compatible else SlotStatus.unresolved",
        ),
        (
            "M5_io_window_empty",
            r"\(98922327 : Nat\) < 133000000",
            "(98922327 : Nat) > 133000000",
        ),
        (
            "M6_harmonic_ceiling_too_tight",
            r"2 \* s \* s \* \(2 \* t \* t \+ s \* s\) < 2 \* \(t \* t \+ s \* s\) \* \(t \* t \+ s \* s\)",
            "2 * s * s * (2 * t * t + s * s) < (t * t + s * s) * (t * t + s * s)",
        ),
        (
            "M7_repulsive_alpha_allowed",
            r"else if aLo ≤ 0 then SlotStatus\.templateRequired",
            "else if aLo < -999999 then SlotStatus.templateRequired",
        ),
        (
            "M8_bounded_gravity_forges_compatible",
            r"else SlotStatus\.openBounded",
            "else SlotStatus.compatible",
        ),
        (
            "M9_ecosmo_101_kills_directly",
            r"else if s > survivalEdge then SlotStatus\.unresolved",
            "else if s > survivalEdge then SlotStatus.excluded",
        ),
        (
            "M10_ecosmo_marginal_gets_survival",
            r"else if s < floorCentral then SlotStatus\.unresolved",
            "else if s < floorCentral then SlotStatus.compatible",
        ),
        (
            "M11_full_tower_override_allowed",
            r"if !modelIsSingleYukawa then SlotStatus\.templateRequired",
            "if (!modelIsSingleYukawa) && (!matched) then SlotStatus.templateRequired",
        ),
        (
            "M12_splitting_corner_ignores_qsq",
            r"else decide \(q \* q ≥ 4 \* a \* b\)",
            "else true",
        ),
        (
            "M13_ecosmo_v2_2_contact_survives",
            r"else if s == survivalEdge then SlotStatus\.unresolved",
            "else if s == survivalEdge then SlotStatus.compatible",
        ),
        (
            "M14_missing_evidence_defaults_true",
            r"\| some true, some true, some true => classifyBox2D true aLo aHi lLo lHi",
            "| some true, _, _ => classifyBox2D true aLo aHi lLo lHi",
        ),
        (
            "M15_empty_paired_box_claims_excluded",
            r"if !boxFeasible then SlotStatus\.unresolved",
            "if !boxFeasible then SlotStatus.excluded",
        ),
        (
            "M16_ula_off_grid_allows_exclusion",
            r"if !isExactGrid \|\| !isDegenerateMass then SlotStatus\.openSlot",
            "if !isDegenerateMass then SlotStatus.openSlot",
        ),
        (
            "M17_bhsr_nonfinite_claims_excluded",
            r"else if hasNonFinite then SlotStatus\.openSlot",
            "else if hasNonFinite then SlotStatus.excluded",
        ),
        (
            "M18_bhsr_cross_band_claims_disjoint",
            r"\(loBelowLow && hiBelowLow\) \|\| \(loInGap && hiInGap\) \|\| loAboveHigh",
            "(loBelowLow && hiBelowLow) || (loBelowLow && hiInGap) || loAboveHigh",
        ),
        (
            "M19_qcd_dfsz_gt1_dm_excludes",
            r"fracScaled == 100",
            "fracScaled ≥ 100",
        ),
        (
            "M20_ecosmo_v2_8_straddle_clips_to_compatible",
            r"else if straddlesBoxEdge then SlotStatus\.unresolved",
            "else if straddlesBoxEdge then SlotStatus.compatible",
        ),
        (
            "M21_b2_dedup_skips_second_row_gravity",
            r"if !gravityValid \|\| !keysConsistent then false",
            "if (!gravityValid && geomNew) || !keysConsistent then false",
        ),
        (
            "M22_bhsr_tie_window_masks_below_smbh_floor",
            r"  else if belowSmbhFloor then SlotStatus\.compatible\n  else if tieInWindow then SlotStatus\.openBounded",
            "  else if tieInWindow then SlotStatus.openBounded\n  else if belowSmbhFloor then SlotStatus.compatible",
        ),
        (
            "M23_ecosmo_echo_allows_nonrepresentable_float",
            r"  decimalExact && floatRepresentable",
            "  decimalExact",
        ),
        (
            "M24_b2_layer2_skips_id_or_vertex_hash",
            r"  shaBound && bridgeBound && idMatch && vertexHashMatch && geomMatch",
            "  shaBound && bridgeBound && geomMatch",
        ),
        (
            "M25_d3_25_mixed_na_surviving_claims_compatible",
            r"else if g1 = \.withinScreen ∧ g2 = \.withinScreen ∧ g3 = \.withinScreen then SlotStatus\.compatible\n  else SlotStatus\.unresolved",
            "else if g1 = .withinScreen ∧ g2 = .withinScreen ∧ g3 = .withinScreen then SlotStatus.compatible\n  else SlotStatus.compatible",
        ),
        (
            "M26_q7_mixed_na_excluded_downgrades_to_unresolved",
            r"if g1 = \.excluded95 ∨ g2 = \.excluded95 ∨ g3 = \.excluded95 then SlotStatus\.excluded",
            "if g1 = .excluded95 ∨ g2 = .excluded95 ∨ g3 = .excluded95 then\n    if g1 = .notApplicable ∨ g2 = .notApplicable ∨ g3 = .notApplicable then SlotStatus.unresolved else SlotStatus.excluded",
        ),
        (
            "M27_eschema_skips_typed_screen_or_future_anchor",
            r"assessmentBound && typedScreenLinked && futureReuseAnchored && nonNaRequired",
            "assessmentBound && nonNaRequired",
        ),
        (
            "M28_out_of_scope_maps_to_compatible",
            r"def tier0OutOfScopeSlot : SlotStatus := SlotStatus\.unresolved",
            "def tier0OutOfScopeSlot : SlotStatus := SlotStatus.compatible",
        ),
    ]

    mutation_results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = pathlib.Path(tmpdir)
        for mut_id, pat, repl in mutations_spec:
            mut_src = _apply_mutation(source, pat, repl)
            mut_file = tmp_path / f"{mut_id}.lean"
            mut_file.write_text(mut_src, encoding="utf-8")
            mut_proc = _run_lean(mut_file)
            killed = mut_proc.returncode != 0
            mutation_results.append(
                {
                    "id": mut_id,
                    "exit_code": mut_proc.returncode,
                    "killed": killed,
                }
            )

    mutations_killed = sum(1 for item in mutation_results if item["killed"])
    status: dict[str, Any] = {
        "schema": "wave25-E-matrix-lean-status/1",
        "lean_version": "4.36.0",
        "lean_file": "lean/InverseFilterMatrix.lean",
        "lean_file_sha256": source_sha,
        "exit_code": proc.returncode,
        "warning_count": warning_count,
        "has_sorry": has_sorry,
        "has_native_decide": has_native_decide,
        "pure_init_only": not has_import,
        "allowed_axioms_only": allowed_axioms_only,
        "unique_axioms": unique_axioms,
        "theorem_count": len(axioms_map),
        "theorems": sorted(axioms_map.keys()),
        "axioms_by_theorem": axioms_map,
        "mutations_total": len(mutation_results),
        "mutations_killed": mutations_killed,
        "mutations": mutation_results,
    }
    return status


def main() -> None:
    OUT_STATUS.parent.mkdir(parents=True, exist_ok=True)
    status = check_lean()
    OUT_STATUS.write_text(clf.dumps_strict_json(status), encoding="utf-8")
    print(
        f"Lean 4.36.0: exit={status['exit_code']} warnings={status['warning_count']} "
        f"theorems={status['theorem_count']} axioms={status['unique_axioms']} "
        f"mutations={status['mutations_killed']}/{status['mutations_total']}"
    )
    if (
        status["exit_code"] != 0
        or status["warning_count"] != 0
        or status["has_sorry"]
        or status["has_native_decide"]
        or not status["pure_init_only"]
        or not status["allowed_axioms_only"]
        or status["mutations_killed"] != status["mutations_total"]
    ):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
