"""Independent Lean 4.36.0 pure-Init verification and live mutation checker."""

from __future__ import annotations

import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import verdict

LANE_DIR = Path(__file__).resolve().parent
LEAN_BIN = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
LEAN_FILE = LANE_DIR / "lean" / "AxiverseBounds.lean"
STATUS_OUT = LANE_DIR / "results" / "lean_status.json"

ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
THEOREM_NAMES = [
    "AxiverseBounds.kerr_sr_threshold_sound",
    "AxiverseBounds.kerr_sr_alpha_monotone",
    "AxiverseBounds.spindown_unquenched_interval_sound",
    "AxiverseBounds.quenched_interval_sound",
    "AxiverseBounds.qcd_cooling_exclusion_sound",
    "AxiverseBounds.qcd_cooling_survival_sound",
    "AxiverseBounds.qcd_ksvz_controls_certified",
    "AxiverseBounds.instanton_monotonic_box_sound",
    "AxiverseBounds.day0_excl_dominates",
    "AxiverseBounds.day0_open_fail_closed",
    "AxiverseBounds.day0_survives_iff_all_within",
]


def _run_lean(target: Path) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return subprocess.run(
        [str(LEAN_BIN), str(target)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )


def run_lean_verification(write_json: bool = True) -> dict[str, Any]:
    """Compile AxiverseBounds.lean, check axioms, and verify 4 live failing mutations."""
    src = LEAN_FILE.read_text(encoding="utf-8")
    sorry_count = len(re.findall(r"\bsorry\b", src))
    native_decide_count = len(re.findall(r"\bnative_decide\b", src))
    mathlib_import = "Mathlib" in src

    ver_proc = subprocess.run(
        [str(LEAN_BIN), "--version"],
        capture_output=True,
        text=True,
        env={**os.environ, "ELAN_OFFLINE": "1"},
        check=False,
    )
    lean_version = ver_proc.stdout.strip().splitlines()[0] if ver_proc.stdout else "unknown"

    main_proc = _run_lean(LEAN_FILE)
    main_warnings = len([ln for ln in (main_proc.stdout + "\n" + main_proc.stderr).splitlines() if "warning:" in ln.lower()])

    # Axiom audit in temporary copy
    axiom_map: dict[str, list[str]] = {}
    axioms_clean = False
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_path = Path(tmpdir)
        ax_file = tmp_path / "AxiomCheck.lean"
        ax_lines = [src, ""] + [f"#print axioms {t}" for t in THEOREM_NAMES]
        ax_file.write_text("\n".join(ax_lines) + "\n", encoding="utf-8")
        ax_proc = _run_lean(ax_file)
        if ax_proc.returncode == 0:
            axioms_clean = True
            combined = ax_proc.stdout + "\n" + ax_proc.stderr
            for thm in THEOREM_NAMES:
                pat = re.compile(
                    rf"'{re.escape(thm)}'\s+depends on axioms:\s*\[([^\]]*)\]|'{re.escape(thm)}'\s+does not depend on any axioms"
                )
                m = pat.search(combined)
                if m is None:
                    axioms_clean = False
                    axiom_map[thm] = ["MISSING_FROM_OUTPUT"]
                elif m.group(1) is None:
                    axiom_map[thm] = []
                else:
                    axs = [x.strip() for x in m.group(1).split(",") if x.strip()]
                    axiom_map[thm] = axs
                    if not set(axs).issubset(ALLOWED_AXIOMS):
                        axioms_clean = False

        # Live failing mutations
        mutations = [
            (
                "M1_flip_kerr_monotonicity",
                src.replace("(hr : r2 <= r1)", "(hr : r1 <= r2)"),
            ),
            (
                "M2_weaken_ksvz_concrete_constant",
                src.replace("(56278 : Nat) * 100000000000000", "(100 : Nat) * 100000000000000"),
            ),
            (
                "M3_weaken_quenched_multiplier",
                src.replace("(hquench : 20 * f_hi < f_cd_min)", "(hquench : 1 * f_hi < f_cd_min)"),
            ),
            (
                "M4_break_day0_open_fail_closed",
                src.replace(
                    "reduceOverall b q u = OverallVerdict.open_ := by",
                    "reduceOverall b q u = OverallVerdict.survivesDay0 := by",
                ),
            ),
        ]
        mutation_results: dict[str, bool] = {}
        for mut_name, mut_src in mutations:
            assert mut_src != src, f"Mutation {mut_name} did not alter source"
            mfile = tmp_path / f"{mut_name}.lean"
            mfile.write_text(mut_src, encoding="utf-8")
            mproc = _run_lean(mfile)
            mutation_results[mut_name] = mproc.returncode != 0

    live_mutations_failed = sum(1 for v in mutation_results.values() if v)
    summary = {
        "lean_version": lean_version,
        "lean_file": "lean/AxiverseBounds.lean",
        "pure_init": not mathlib_import,
        "exit_code": main_proc.returncode,
        "warnings": main_warnings,
        "sorry_count": sorry_count,
        "native_decide_count": native_decide_count,
        "theorem_count": len(THEOREM_NAMES),
        "theorems": THEOREM_NAMES,
        "axioms_by_theorem": axiom_map,
        "axioms_clean": axioms_clean,
        "live_mutations": mutation_results,
        "live_mutations_failed": live_mutations_failed,
        "live_mutations_total": len(mutations),
    }

    if write_json:
        STATUS_OUT.parent.mkdir(parents=True, exist_ok=True)
        verdict.dump_strict_json(summary, STATUS_OUT)

    return summary


if __name__ == "__main__":
    res = run_lean_verification(write_json=True)
    print(
        f"Lean check: exit={res['exit_code']} theorems={res['theorem_count']} "
        f"warnings={res['warnings']} sorry={res['sorry_count']} "
        f"axioms_clean={res['axioms_clean']} mutations_failed={res['live_mutations_failed']}/{res['live_mutations_total']}"
    )
    if res["exit_code"] != 0 or not res["axioms_clean"] or res["live_mutations_failed"] != res["live_mutations_total"]:
        raise SystemExit(1)
