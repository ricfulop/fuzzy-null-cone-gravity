"""Compile the W44-SCATTER Pure-Init Lean 4.36.0 certificate, audit axioms & sorry,
and run semantic mutation kill tests via `lean -j1 --stdin`.

Writes results/lean_status.json. Never writes temporary files or uses host paths in JSON.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402

LEAN_FILE = LANE / "lean" / "W44Scatter.lean"
NAMESPACE = "W44Scatter"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def resolve_lean_bin() -> Path:
    pinned = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.36.0" / "bin" / "lean"
    if pinned.exists():
        return pinned
    found = shutil.which("lean")
    if found:
        return Path(found)
    raise FileNotFoundError("Lean 4.36.0 binary not found")


# (name, exact unique source fragment, semantically falsified replacement)
MUTATIONS: list[tuple[str, str, str]] = [
    (
        "laurent_m2_sign",
        "let M2 := P2 + P1 * P1",
        "let M2 := P2 - P1 * P1",
    ),
    (
        "laurent_m3_coeff",
        "let M3 := P3 + 2 * P1 * P2 + P1 * P1 * P1",
        "let M3 := P3 + 3 * P1 * P2 + P1 * P1 * P1",
    ),
    (
        "laurent_m4_coeff",
        "let M4 := P4 + 2 * P1 * P3 + P2 * P2 + 3 * P1 * P1 * P2 + P1 * P1 * P1 * P1",
        "let M4 := P4 + 2 * P1 * P3 + P2 * P2 + 4 * P1 * P1 * P2 + P1 * P1 * P1 * P1",
    ),
    (
        "phiUniv_expansion_coeff",
        "- 7588 * p ^ 6 + 5768 * p ^ 7",
        "- 7588 * p ^ 6 + 5769 * p ^ 7",
    ),
    (
        "laurent_dominance_sign",
        "    P2 < P2 + P1 * P1\n",
        "    P2 + P1 * P1 < P2\n",
    ),
    (
        "lattice_first_level",
        "first ≤ first + sumRat rest",
        "first + 1 ≤ first + sumRat rest",
    ),
    (
        "gap_pole_residue_sign",
        "(hr : r * (z2 * fp) = -1) : r < 0",
        "(hr : r * (z2 * fp) = 1) : r < 0",
    ),
    (
        "ghost_sum_rule_bound",
        "0 < M0 ∧ M0 < 1",
        "1 < M0 ∧ M0 < 2",
    ),
    (
        "sm48_anomaly_cw",
        "(4 + 3 * 48 + 12 * 12 : Int) * 30 = 73 * 120",
        "(4 + 3 * 48 + 12 * 12 : Int) * 30 = 74 * 120",
    ),
    (
        "fixed_cutoff_m2_tight",
        "    ck * (A * A) ≤ M2 * CL := by",
        "    ck * (A * A) + 1 ≤ M2 * CL := by",
    ),
    (
        "fixed_cutoff_m4_tight",
        "    ck * ((A * A) * (A * A) * (A * A)) ≤ M4 * (CL * CL * CL) := by",
        "    ck * ((A * A) * (A * A) * (A * A)) + 1 ≤ M4 * (CL * CL * CL) := by",
    ),
    (
        "task_map_m3_tight",
        "    ck * ((A * A * A) * (A * A * A)) ≤ M3 * (K * K) := by",
        "    ck * ((A * A * A) * (A * A * A)) + 1 ≤ M3 * (K * K) := by",
    ),
    (
        "phiUniv_mu2_value",
        "= 221 / 1980)",
        "= 222 / 1980)",
    ),
    (
        "phiUniv_mu4_value",
        "= 16 / 693)",
        "= 17 / 693)",
    ),
    (
        "mps32_j2_threshold_tight",
        "(hdom : (1547 : Rat) * M2 ≤ 320 * (lam2 * M3))",
        "(hdom : (1000 : Rat) * M2 ≤ 320 * (lam2 * M3))",
    ),
    (
        "dJ_strict_mono_dir",
        "theorem dJ_strict_mono_step2 (n : Nat) : dJ n < dJ (n + 2)",
        "theorem dJ_strict_mono_step2 (n : Nat) : dJ (n + 2) < dJ n",
    ),
    (
        "dJ_4_exact",
        "dJ 0 = 0 ∧ dJ 2 = 6 ∧ dJ 4 = 25 / 3 ∧ dJ 6 = 49 / 5",
        "dJ 0 = 0 ∧ dJ 2 = 6 ∧ dJ 4 = 26 / 3 ∧ dJ 6 = 49 / 5",
    ),
    (
        "dJ_20_exact",
        "∧ dJ 20 = 55835135 / 3879876 := by",
        "∧ dJ 20 = 55835136 / 3879876 := by",
    ),
    (
        "w43_fusion_a_625_36",
        "¬(b0 < 625 / 36 ∧ b4 < 625 / 36)",
        "¬(b0 < 626 / 36 ∧ b4 < 626 / 36)",
    ),
    (
        "multispin_variance_tight",
        "    countRat xs * sumD2 xs - sumD xs * sumD xs ≤ countRat xs * sumB xs := by",
        "    countRat xs * sumD2 xs - sumD xs * sumD xs + 1 ≤ countRat xs * sumB xs := by",
    ),
    (
        "multispin_11_sum_floor",
        "sumFloor = 854293214546389643 / 4657157311756950",
        "sumFloor = 854293214546389644 / 4657157311756950",
    ),
    (
        "multispin_11_minimax",
        "minimaxFloor = 3117562300468225 / 60213751101504",
        "minimaxFloor = 3117562300468226 / 60213751101504",
    ),
    (
        "finite_spin_cutoff_needs_distinct",
        "(hne : d1 ≠ d2)",
        "(hne : d1 = d1)",
    ),
    (
        "spin2_only_dual_242",
        "= -(242 / 225)",
        "= -(243 / 225)",
    ),
    (
        "coupled_2x2_psd_det",
        "(hdet : c * c ≤ a * b)",
        "(hdet : c * c ≤ 2 * a * b)",
    ),
    (
        "euler_heisenberg_g2",
        "(3 : Rat) * (75 / 8) * ((4 / 15) * (4 / 15)) = 2",
        "(3 : Rat) * (75 / 8) * ((4 / 15) * (4 / 15)) = 3",
    ),
]


def lean_env() -> dict[str, str]:
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    return env


def run_lean(lean_bin: Path, source: str) -> tuple[int, str]:
    proc = subprocess.run(
        [str(lean_bin), "-j1", "--stdin"],
        input=source,
        capture_output=True,
        text=True,
        env=lean_env(),
        cwd=str(LANE),
    )
    return proc.returncode, proc.stdout + proc.stderr


def strip_comments(text: str) -> str:
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    return re.sub(r"--[^\n]*", "", text)


def verify_lean(write_output: bool = True) -> dict[str, Any]:
    lean_bin = resolve_lean_bin()
    ver_proc = subprocess.run(
        [str(lean_bin), "--version"],
        capture_output=True,
        text=True,
        env=lean_env(),
        cwd=str(LANE),
    )
    lean_version_line = (ver_proc.stdout + ver_proc.stderr).strip().splitlines()[0]
    version_ok = "4.36.0" in lean_version_line

    source = LEAN_FILE.read_text(encoding="utf-8")
    code, output = run_lean(lean_bin, source)
    body = strip_comments(source)
    theorems = re.findall(r"^theorem\s+(\S+)", body, flags=re.M)

    status: dict[str, Any] = {
        "schema_version": "w44_scatter_lean_status_v1",
        "lean_version_string": lean_version_line,
        "lean_version_4_36_0_ok": version_ok,
        "file": "lean/W44Scatter.lean",
        "file_sha256": C.sha256_file(LEAN_FILE),
        "exit_code": code,
        "errors": output.count("error"),
        "warnings": output.count("warning"),
        "theorem_count": len(theorems),
        "theorems": theorems,
        "sorry_count": len(re.findall(r"\bsorry\b", body)),
        "axiom_declarations": len(re.findall(r"^\s*axiom\s", body, flags=re.M)),
        "native_decide_count": len(re.findall(r"native_decide", body)),
        "imports_count": len(re.findall(r"^\s*import\s", body, flags=re.M)),
    }

    driver = (
        source.rstrip("\n")
        + "\n\n"
        + "\n".join(f"#print axioms {NAMESPACE}.{t}" for t in theorems)
        + "\n"
    )
    dcode, dout = run_lean(lean_bin, driver)
    axioms: dict[str, list[str]] = {}
    for t in theorems:
        m = re.search(rf"'{NAMESPACE}\.{re.escape(t)}' depends on axioms: \[([^\]]*)\]", dout)
        if m:
            axioms[t] = sorted(a.strip() for a in m.group(1).split(",") if a.strip())
        elif re.search(rf"'{NAMESPACE}\.{re.escape(t)}' does not depend on any axioms", dout):
            axioms[t] = []
        else:
            axioms[t] = ["UNPARSED"]

    status["axioms_driver_exit"] = dcode
    status["axioms"] = axioms
    status["axioms_used"] = sorted({a for v in axioms.values() for a in v})
    status["axioms_clean"] = (dcode == 0) and all(set(v) <= ALLOWED_AXIOMS for v in axioms.values())

    kills: list[dict[str, Any]] = []
    for name, old, new in MUTATIONS:
        occ = source.count(old)
        if occ != 1:
            kills.append({"mutation": name, "occurrences": occ, "applied": False, "killed": False})
            continue
        mcode, mout = run_lean(lean_bin, source.replace(old, new, 1))
        kills.append({
            "mutation": name,
            "occurrences": 1,
            "applied": True,
            "killed": bool(mcode != 0 and "error" in mout),
        })

    status["mutations"] = kills
    status["mutations_total"] = len(kills)
    status["mutations_killed"] = sum(1 for k in kills if k["applied"] and k["killed"])
    status["all_mutations_killed"] = all(k["applied"] and k["killed"] for k in kills)

    status["lean_clean"] = bool(
        version_ok
        and code == 0
        and status["errors"] == 0
        and status["warnings"] == 0
        and status["sorry_count"] == 0
        and status["axiom_declarations"] == 0
        and status["native_decide_count"] == 0
        and status["imports_count"] == 0
        and status["axioms_clean"]
    )
    status["pass"] = bool(status["lean_clean"] and status["all_mutations_killed"])

    if write_output:
        C.write_json(C.RESULTS / "lean_status.json", status)
        C.record_decision(
            "L",
            "Pure-Init Lean 4.36.0 certificate compiled, axiom-audited, and mutation-tested",
            "Certifies S1 Laurent identity, fixed-cutoff A^{2(m-1)} and task-map A^{3(m-1)} IR amplification, "
            "phi_univ moments, MPS(3,2) J=2 negativity; S2 d_J = 4 H_J strict monotonicity, universal multi-spin "
            "variance floor, 11-spin exact floors (>183, >51), unconditional finite-spin cutoff no-go for all Jmax, "
            "2x2 coupled PSD criterion, and Euler-Heisenberg g2_hat = 2",
            f"theorems={status['theorem_count']}; axioms={status['axioms_used']}; "
            f"mutations_killed={status['mutations_killed']}/{status['mutations_total']}; pass={status['pass']}",
        )
    return status


if __name__ == "__main__":
    res = verify_lean(write_output=True)
    summary = {k: v for k, v in res.items() if k not in ("axioms", "theorems", "mutations")}
    print(C.dumps_strict(summary))
    failed_m = [m for m in res["mutations"] if not (m["applied"] and m["killed"])]
    if failed_m:
        print("FAILED MUTATIONS:", failed_m)
        raise SystemExit(1)
    if not res["pass"]:
        raise SystemExit(1)
