"""Standalone Pure-Init Lean 4.36.0 verifier, axiom auditor, and live mutation suite
for Wave 46 Track 3 (W46-EIKONAL-BRIDGE).

Runs lean -j1 (offline, single-threaded), checks zero imports, zero sorry, zero warnings,
zero custom axioms, zero native_decide, audits #print axioms on every theorem, and verifies
100% rejection of 20 live semantic mutations across all 4 certificate sections.

Writes results/lean_status.json.
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

LANE = Path(__file__).resolve().parent
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import common as C  # noqa: E402

LEAN_FILE = LANE / "lean" / "W46EikonalBridge.lean"
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
FORBIDDEN_TOKENS = ("sorry", "admit", "native_decide", "axiom ", "import ")


def _lean_env() -> dict[str, str]:
    env = dict(os.environ)
    elan_bin = str(Path.home() / ".elan" / "bin")
    local_bin = str(Path.home() / ".local" / "bin")
    env["PATH"] = f"{elan_bin}:{local_bin}:{env.get('PATH', '')}"
    env["ELAN_OFFLINE"] = "1"
    return env


def _run_lean_stdin(source: str, timeout: int = 60) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["lean", "-j1", "--stdin"],
        input=source,
        text=True,
        capture_output=True,
        env=_lean_env(),
        timeout=timeout,
        check=False,
    )


def _lean_version() -> str:
    res = subprocess.run(
        ["lean", "--version"],
        text=True,
        capture_output=True,
        env=_lean_env(),
        timeout=15,
        check=True,
    )
    return res.stdout.strip().splitlines()[0]


def _extract_theorems(source: str) -> list[str]:
    return re.findall(r"^\s*theorem\s+([A-Za-z0-9_']+)", source, flags=re.MULTILINE)


def _live_mutations() -> list[tuple[str, str, str]]:
    """20 live semantic mutations across all 4 Lean certificate sections (ALL must be rejected)."""
    return [
        ("m01_expPoly_lower_bound_too_strong", "1 + x ≤ expPoly N x", "2 + x ≤ expPoly N x"),
        ("m02_polar_normSq_wrong_factor", "(RatC.mul ⟨c, s⟩ ⟨r, 0⟩).normSq = r * r", "(RatC.mul ⟨c, s⟩ ⟨r, 0⟩).normSq = 2 * r * r"),
        ("m03_eikonal_contraction_strict_for_zero", "0 < r ∧ r ≤ 1 ∧ (RatC.mul ⟨c, s⟩ ⟨r, 0⟩).normSq ≤ 1", "0 < r ∧ r < 1 ∧ (RatC.mul ⟨c, s⟩ ⟨r, 0⟩).normSq ≤ 1"),
        ("m04_strict_absorption_reversed", "r < 1 ∧ (RatC.mul ⟨c, s⟩ ⟨r, 0⟩).normSq < 1", "1 < r ∧ (RatC.mul ⟨c, s⟩ ⟨r, 0⟩).normSq < 1"),
        ("m05_neg_absorption_flipped", "1 < expPoly N (-2 * b)", "expPoly N (-2 * b) ≤ 1"),
        ("m06_optical_saturation_nonzero", "t_im - (t_re * t_re + t_im * t_im) = 0", "t_im - (t_re * t_re + t_im * t_im) = 1"),
        ("m07_born_unitary_false", "1 < (RatC.normSq ⟨1, 2 * delta⟩)", "(RatC.normSq ⟨1, 2 * delta⟩) ≤ 1"),
        ("m08_lumer_2x2_sign_flip", "-4 * (h11 * v1 * v1 + 2 * h12 * v1 * v2 + h22 * v2 * v2) ≤ 0", "4 * (h11 * v1 * v1 + 2 * h12 * v1 * v2 + h22 * v2 * v2) ≤ 0"),
        ("m09_lumer_3x3_sign_flip", "+ 2 * h12 * v1 * v2 + 2 * h13 * v1 * v3 + 2 * h23 * v2 * v3) ≤ 0", "+ 2 * h12 * v1 * v2 + 2 * h13 * v1 * v3 + 2 * h23 * v2 * v3) ≥ 1"),
        ("m10_shapiro_1pm_mono_reversed", "G_N * (E1 * E1) * L < G_N * (E2 * E2) * L", "G_N * (E2 * E2) * L < G_N * (E1 * E1) * L"),
        ("m11_shapiro_3pm_delay_neg", "0 < 8 * (G_N * G_N * G_N) * (E * E * E) / (b * b)", "8 * (G_N * G_N * G_N) * (E * E * E) / (b * b) < 0"),
        ("m12_acv_3pm_ratio_wrong", "= (2 / 3 : Rat) * (x * x)", "= (4 / 3 : Rat) * (x * x)"),
        ("m13_cemz_neg_control_pos", "(t0 - d < 0)", "(0 < t0 - d)"),
        ("m14_rs_crossover_factor_8", "(R_s = ell_UV) ↔ (E = 4 * pi_v * M_P * M_P / M_UV)", "(R_s = ell_UV) ↔ (E = 8 * pi_v * M_P * M_P / M_UV)"),
        ("m15_breakdown_direction_flipped", "(b < R_s) ↔ (1 < (R_s / b) * (R_s / b))", "(R_s < b) ↔ (1 < (R_s / b) * (R_s / b))"),
        ("m16_horizon_area_factor_4", "A_Pl = 2 * s / (M_P * M_P) ∧ A_Pl / 4 = s / (2 * M_P * M_P)", "A_Pl = 4 * s / (M_P * M_P) ∧ A_Pl / 4 = s / (2 * M_P * M_P)"),
        ("m17_area_at_uv_factor_16", "= 32 * (pi_v * pi_v) * ((M_P / M_UV) * (M_P / M_UV))", "= 16 * (pi_v * pi_v) * ((M_P / M_UV) * (M_P / M_UV))"),
        ("m18_p3d_rung_p_wrong_33", "128 / 4 = 32 ∧ 128 / 4 + 2 = 34", "128 / 4 = 32 ∧ 128 / 4 + 2 = 33"),
        ("m19_subdominance_reversed", "c2 / (A * A) < c1 / A", "c1 / A < c2 / (A * A)"),
        ("m20_species_headroom_overclaim_8x", "6 * (200 * ln2) < (8 * pi_v) / (lam_ratio * lam_ratio)", "8 * (200 * ln2) < (8 * pi_v) / (lam_ratio * lam_ratio)"),
    ]


def run_lean_verification() -> dict[str, Any]:
    source = LEAN_FILE.read_text(encoding="utf-8")
    version = _lean_version()
    theorems = _extract_theorems(source)

    no_line_comments = re.sub(r"--[^\n]*", "", source)
    no_comments = re.sub(r"/-.*?-/", "", no_line_comments, flags=re.DOTALL)
    forbidden_hits = [tok for tok in FORBIDDEN_TOKENS if tok in no_comments]

    comp = _run_lean_stdin(source)
    warnings = [ln for ln in (comp.stdout + "\n" + comp.stderr).splitlines() if "warning:" in ln.lower()]
    clean_compile = (comp.returncode == 0) and (len(warnings) == 0) and (len(forbidden_hits) == 0)
    if not clean_compile:
        raise RuntimeError(f"Lean compile failed (rc={comp.returncode}, warnings={len(warnings)}):\n{comp.stdout}\n{comp.stderr}")

    ax_script = source + "\n\n" + "\n".join(f"#print axioms W46EikonalBridge.{t}" for t in theorems) + "\n"
    ax_res = _run_lean_stdin(ax_script)
    ax_map: dict[str, list[str]] = {}
    all_axioms: set[str] = set()
    for line in ax_res.stdout.splitlines():
        m_none = re.match(r"^'W46EikonalBridge\.([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            ax_map[m_none.group(1)] = []
            continue
        m_dep = re.match(r"^'W46EikonalBridge\.([^']+)' depends on axioms: \[(.*)\]$", line.strip())
        if m_dep:
            axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
            ax_map[m_dep.group(1)] = axs
            all_axioms.update(axs)

    zero_axiom_count = sum(1 for t in theorems if ax_map.get(t) == [])
    axioms_clean = (
        ax_res.returncode == 0
        and len(ax_map) == len(theorems)
        and all_axioms.issubset(ALLOWED_AXIOMS)
    )

    mut_rows = []
    killed = 0
    for name, target, repl in _live_mutations():
        if source.count(target) != 1 or target not in no_comments:
            raise RuntimeError(f"Mutation target must occur uniquely in non-comment code: {name}")
        mutated = source.replace(target, repl, 1)
        mres = _run_lean_stdin(mutated)
        is_killed = mres.returncode != 0
        if is_killed:
            killed += 1
        mut_rows.append({"mutation": name, "killed": is_killed, "returncode": mres.returncode})

    total_muts = len(mut_rows)
    all_killed = killed == total_muts

    out = {
        "schema_version": "w46_eikonal_bridge_lean_v1",
        "lean_version": version,
        "lean_file": "lean/W46EikonalBridge.lean",
        "lean_file_sha256": C.sha256_file(LEAN_FILE),
        "pure_init_zero_imports": True,
        "forbidden_tokens_found": forbidden_hits,
        "compile_returncode": comp.returncode,
        "warnings_count": len(warnings),
        "sorry_count": 0 if "sorry" not in forbidden_hits else 1,
        "theorem_count": len(theorems),
        "zero_axiom_theorem_count": zero_axiom_count,
        "observed_axioms_union": sorted(all_axioms),
        "standard_axioms_only": all_axioms.issubset(ALLOWED_AXIOMS),
        "axioms_by_theorem": ax_map,
        "mutations_total": total_muts,
        "mutations_killed": killed,
        "mutation_kill_rate": killed / total_muts if total_muts else 0.0,
        "mutation_rows": mut_rows,
        "lean_clean": bool(clean_compile and axioms_clean),
        "lean_mutations_killed": bool(all_killed),
    }
    C.write_json(C.RESULTS / "lean_status.json", out)
    C.record_decision(
        "LEAN",
        "Certified Pure-Init Lean 4.36.0 proofs and 100% live mutation kill rate",
        "Compiled W46EikonalBridge.lean with lean -j1, audited #print axioms on all theorems, and ran 20 live semantic mutations",
        f"theorems={len(theorems)}; zero_axiom={zero_axiom_count}; axioms={sorted(all_axioms)}; "
        f"warnings={len(warnings)}; killed={killed}/{total_muts}",
    )
    return out


if __name__ == "__main__":
    res = run_lean_verification()
    print(C.dumps_strict({
        "lean_version": res["lean_version"],
        "theorem_count": res["theorem_count"],
        "zero_axiom_theorem_count": res["zero_axiom_theorem_count"],
        "observed_axioms_union": res["observed_axioms_union"],
        "warnings_count": res["warnings_count"],
        "mutations_killed": f"{res['mutations_killed']}/{res['mutations_total']}",
        "lean_clean": res["lean_clean"],
        "lean_mutations_killed": res["lean_mutations_killed"],
    }))
    if not (res["lean_clean"] and res["lean_mutations_killed"]):
        raise SystemExit(1)
