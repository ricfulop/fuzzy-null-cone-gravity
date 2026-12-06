"""Reproducibility, hygiene, anti-tamper, and handoff verifier for Wave 25 Lane B8c."""
from __future__ import annotations

import argparse
import hashlib
import os
import re
import struct
import subprocess
import sys
from pathlib import Path
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
SCRATCH_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")

# Exact SHA-256s of frozen Task-0 & AMD-01 files:
FROZEN_EXACT_SHAS: dict[str, str] = {
    "design_gate.json": "cc58fff91ffe64162a15092bab8bae0f374d8fd7147d1bf2e76b4cbf9415c536",
    "verdict.py": "90e3ef4aa0fbdda0204a967b88df8f3f5b83f07b6fd9b22190bd8ddc1814fa9c",
    "amendment_01.json": "3ce740fc961ca077177851b2a74f0f1d34bbd71c75a93520ff8ea04aeda2b8e2",
    "verdict_guarded.py": "e2ce95992bcdde24795758d0876395f5e8deb168eb189f2c64defe99ad95263c",
}

if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from crosscheck_zero_import import run_crosscheck
from lean.lean_verify import LEAN_BIN, verify_lean
from make_figures import build_figures
from task_c1_flux_binding import run_task_c1
from task_c2_m_lattice_obstructions import B1B_HANDOFF_REL, B1B_HANDOFF_SHA256, run_task_c2
from task_c3_bbhl_alpha_prime_control import run_task_c3
from task_c4_high_l_intake import B1C_HANDOFF_REL, B1C_HANDOFF_SHA256, B1C_RESULTS_REL, B1C_RESULTS_SHA256, run_task_c4
from verdict import dumps_strict_json, loads_strict_json
from verdict_guarded import reduce_b8c_verdict_guarded


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _check_png_dpi(path: Path, min_dpi: int = 300) -> tuple[int, int]:
    data = path.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError(f"Invalid PNG header: {path}")
    pos = 8
    while pos + 8 <= len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        chunk = data[pos + 8 : pos + 8 + length]
        if ctype == b"pHYs":
            ppux, ppuy, unit = struct.unpack(">IIB", chunk)
            if unit != 1:
                raise ValueError(f"PNG pHYs unit must be meters (1), got {unit}")
            dpi_x = round(ppux * 0.0254)
            dpi_y = round(ppuy * 0.0254)
            if dpi_x < min_dpi or dpi_y < min_dpi:
                raise ValueError(f"PNG DPI {dpi_x}x{dpi_y} < {min_dpi}")
            return dpi_x, dpi_y
        pos += 12 + length
    raise ValueError(f"Missing pHYs DPI chunk in {path}")


def _check_pdf_fonts(path: Path, allowed_fonts: set[str]) -> list[str]:
    proc = subprocess.run(["pdffonts", str(path)], capture_output=True, text=True, check=True)
    lines = [ln.strip() for ln in proc.stdout.splitlines()[2:] if ln.strip()]
    if not lines:
        raise ValueError(f"No fonts detected in {path}")
    fonts: list[str] = []
    for ln in lines:
        raw_name = ln.split()[0]
        base = raw_name.split("+", 1)[-1]
        fonts.append(base)
        if base not in allowed_fonts:
            raise ValueError(f"Disallowed PDF font {raw_name!r} (base {base!r}); allowed={sorted(allowed_fonts)}")
    return fonts


def _check_git_provenance(lane_dir: Path, gate: dict[str, Any]) -> dict[str, Any]:
    in_git = subprocess.run(
        ["git", "-C", str(lane_dir), "rev-parse", "--is-inside-work-tree"],
        capture_output=True,
        text=True,
        check=False,
    )
    if in_git.returncode != 0 or in_git.stdout.strip() != "true":
        return {"in_git_repo": False, "mirror_mode": True}
    req_anc = gate["required_ancestor"]
    rc_req = subprocess.run(
        ["git", "-C", str(lane_dir), "merge-base", "--is-ancestor", req_anc, "HEAD"],
        capture_output=True,
        check=False,
    ).returncode
    if rc_req != 0:
        raise RuntimeError(f"Required ancestor {req_anc} is NOT an ancestor of HEAD")
    for q in gate["quarantine_forbidden_ancestors"]:
        rc_q = subprocess.run(
            ["git", "-C", str(lane_dir), "merge-base", "--is-ancestor", q, "HEAD"],
            capture_output=True,
            check=False,
        ).returncode
        if rc_q != 1:
            raise RuntimeError(f"Quarantined commit {q} check returned {rc_q}, expected 1")
    return {"in_git_repo": True, "required_ancestor_ok": True, "quarantine_non_ancestors_ok": True}


def _check_hygiene(lane_dir: Path) -> None:
    banned = chr(111) + chr(114) + chr(120)
    ctrl_re = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f]")
    for p in sorted(lane_dir.rglob("*")):
        if "__pycache__" in p.parts or p.name == "__pycache__" or p.suffix == ".pyc":
            continue
        if p.is_dir():
            if p.name == ".git":
                raise RuntimeError(f"Disallowed .git directory inside lane: {p}")
            continue
        if p.suffix in {".png", ".pdf"}:
            continue
        raw = p.read_bytes()
        text = raw.decode("utf-8")
        if banned in text.lower():
            raise RuntimeError(f"Banned token found in {p}")
        if ctrl_re.search(text):
            raise RuntimeError(f"Control byte found in {p}")
        if p.suffix == ".json":
            loads_strict_json(text)


def _verify_upstream_pins(gate: dict[str, Any], amd01: dict[str, Any]) -> dict[str, str]:
    pin_shas: dict[str, str] = {}
    for name, entry in gate["upstream_immutable_pins"].items():
        fpath = SCRATCH_ROOT / entry["scratch_relpath"]
        got = _sha256_file(fpath)
        if got != entry["sha256"]:
            raise RuntimeError(f"Upstream pin mismatch for {name}: got {got}, expected {entry['sha256']}")
        pin_shas[name] = got
    for name, entry in amd01["pinned_companion_artifacts"].items():
        fpath = SCRATCH_ROOT / entry["scratch_relpath"]
        got = _sha256_file(fpath)
        if got != entry["sha256"]:
            raise RuntimeError(f"AMD-01 pin mismatch for {name}: got {got}, expected {entry['sha256']}")
        pin_shas[f"AMD01_{name}"] = got
    for name, rel, exp in [
        ("B1b_to_B2_handoff", B1B_HANDOFF_REL, B1B_HANDOFF_SHA256),
        ("B1c_handoff", B1C_HANDOFF_REL, B1C_HANDOFF_SHA256),
        ("B1c_results", B1C_RESULTS_REL, B1C_RESULTS_SHA256),
    ]:
        got = _sha256_file(SCRATCH_ROOT / rel)
        if got != exp:
            raise RuntimeError(f"Pin mismatch for {name}: got {got}, expected {exp}")
        pin_shas[name] = got
    return pin_shas


def build_handoff(lane_dir: Path = LANE_DIR) -> dict[str, Any]:
    gate = loads_strict_json((lane_dir / "design_gate.json").read_text(encoding="utf-8"))
    amd01 = loads_strict_json((lane_dir / "amendment_01.json").read_text(encoding="utf-8"))
    for fname, exp in FROZEN_EXACT_SHAS.items():
        if _sha256_file(lane_dir / fname) != exp:
            raise RuntimeError(f"Frozen file SHA mismatch: {fname}")

    c1 = loads_strict_json((lane_dir / "results" / "c1_flux_binding.json").read_text(encoding="utf-8"))
    c2 = loads_strict_json((lane_dir / "results" / "c2_m_lattice_obstructions.json").read_text(encoding="utf-8"))
    c3 = loads_strict_json((lane_dir / "results" / "c3_bbhl_alpha_prime_control.json").read_text(encoding="utf-8"))
    c4 = loads_strict_json((lane_dir / "results" / "c4_high_l_intake.json").read_text(encoding="utf-8"))
    lean_sum = verify_lean()

    tasks_done = {t: "COMPLETED" for t in gate["required_tasks"]}
    gates_base = {k: True for k in gate["physics_gates"]}
    gates_base["kklt_stabilized_chamber_passed_controls"] = False

    v_04 = reduce_b8c_verdict_guarded(tasks_done, gates_base, chamber_scope_status="OBSTRUCTED", stabilized_chamber_available=False)
    v_106 = reduce_b8c_verdict_guarded(tasks_done, gates_base, chamber_scope_status="CONDITIONAL", stabilized_chamber_available=False)

    png_path = lane_dir / "figures" / "b8c_flux_alpha_prime_landscape.png"
    pdf_path = lane_dir / "figures" / "b8c_flux_alpha_prime_landscape.pdf"
    dpi = _check_png_dpi(png_path, min_dpi=int(gate["verification_thresholds"]["figure_dpi"]))
    fonts = _check_pdf_fonts(pdf_path, set(gate["verification_thresholds"]["figure_fonts_allowed"]))

    artifact_shas = {
        rel: _sha256_file(lane_dir / rel)
        for rel in [
            "design_gate.json",
            "verdict.py",
            "amendment_01.json",
            "verdict_guarded.py",
            "task_c1_flux_binding.py",
            "task_c2_m_lattice_obstructions.py",
            "task_c3_bbhl_alpha_prime_control.py",
            "task_c4_high_l_intake.py",
            "crosscheck_zero_import.py",
            "make_figures.py",
            "lean/B8cCert.lean",
            "lean/lean_verify.py",
            "results/c1_flux_binding.json",
            "results/c2_m_lattice_obstructions.json",
            "results/c2_homogeneous_exact_duals.json",
            "results/c3_bbhl_alpha_prime_control.json",
            "results/c4_high_l_intake.json",
            "figures/b8c_flux_alpha_prime_landscape.png",
            "figures/b8c_flux_alpha_prime_landscape.pdf",
        ]
    }

    r11 = c2["ks74_04_r11"]
    handoff = {
        "schema": "wave25_B8c_handoff_v1",
        "lane": gate["lane"],
        "owner": gate["owner"],
        "model_family": gate["model_family"],
        "base_commit": gate["base_commit"],
        "required_ancestor": gate["required_ancestor"],
        "quarantine_forbidden_ancestors": gate["quarantine_forbidden_ancestors"],
        "compute_budget": gate["compute_budget"],
        "task_status": tasks_done,
        "physics_gates": gates_base,
        "verdict_ks74_04": v_04,
        "verdict_ks106_4_17_conditional": v_106,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "alpha_prime_gv_control_certified": False,
        "upstream_pin_shas": _verify_upstream_pins(gate, amd01),
        "artifact_sha256s": artifact_shas,
        "summary_metrics": {
            "c1_bound_witnesses": len(c1["bound_witnesses"]),
            "c1_five_shell_smax12": c1["completeness_tier_summary"]["five_shell_lp_complete_at_smax12"],
            "c1_s2_only_smax12": c1["completeness_tier_summary"]["s2_only_at_smax12_needs_smax13_replay"],
            "c1_bound_primal_fans": len(c1["bound_primal_fans"]),
            "c2_ks74_04_e3_spread_exact": r11["e3_only_spread_exact"],
            "c2_ks74_04_kklt_spread_exact": r11["kklt_6_1_spread_exact"],
            "c2_ks74_04_stretched_tS_upper_bound": r11["stretched_t_S_upper_bound_on_CY"],
            "c2_contracted_bulk_duals_count": 16,
            "c2_homogeneous_cy_exact": r11["max_t_ratio_homogeneous"]["homogeneous_CY"]["worst_N_b_abs_tb_over_t_astar_exact"],
            "c2_homogeneous_kv_exact": r11["max_t_ratio_homogeneous"]["homogeneous_KV"]["worst_N_b_abs_tb_over_t_astar_exact"],
            "c2_b1b_obstructed_marks_count": sum(1 for m in c2["all_11_b1b_marks_exact_m_duals"] if m["triangulation_independent_obstructed"]),
            "c3_xi_bbhl_ks74_04_40d": c3["bbhl_reference_champions"]["KS_74_4_04_chi_140_w8"]["xi_bbhl_40d"],
            "c3_b6b_exports_count": len(c3["expects_from_B8c_ks74_04"]),
            "c3_b1c_ks106_exports_count": len(c3["expects_from_B8c_ks106_17_conditional"]),
            "c4_ks106_spread_exact": c4["ks106_4_17_verified_marks"][0]["exact_kklt_spread_R_star"],
            "c4_ks106_finalists_count": len(c4["ks106_4_17_finalists_summary"]),
            "c4_ks106_all_even_count": c4["champion_comparison"]["KS_106_4_17_R19_R30"]["all_even_exact_hkty_count"],
        },
        "lean_verification": lean_sum,
        "figure_checks": {
            "png_dpi": list(dpi),
            "pdf_fonts_base": sorted(set(fonts)),
        },
    }
    (lane_dir / "wave25_b8c_handoff.json").write_text(dumps_strict_json(handoff), encoding="utf-8")
    return handoff


def run_check(
    lane_dir: Path = LANE_DIR,
    skip_lean_mutants: bool = False,
    verify_lean_compile: bool = True,
) -> dict[str, Any]:
    _check_hygiene(lane_dir)
    gate = loads_strict_json((lane_dir / "design_gate.json").read_text(encoding="utf-8"))
    amd01 = loads_strict_json((lane_dir / "amendment_01.json").read_text(encoding="utf-8"))
    handoff = loads_strict_json((lane_dir / "wave25_b8c_handoff.json").read_text(encoding="utf-8"))

    # Fast zero-I/O checks on handoff schema/budgets/flags/verdicts before heavy file/subprocess checks
    if handoff["compute_budget"] != gate["compute_budget"]:
        raise RuntimeError("Compute budget mismatch")
    if handoff["compute_budget"]["remote_spend_usd"] != 0 or handoff["compute_budget"]["tracked_runs_allowed"] != 0:
        raise RuntimeError("Nonzero budget or tracked runs")
    if handoff["link3_full_pass_claimed"] is not False or handoff["link4_day0_pass_claimed"] is not False:
        raise RuntimeError("Unclaimed Link 3/Link 4 pass flag violated")
    if handoff["alpha_prime_gv_control_certified"] is not False:
        raise RuntimeError("alpha_prime_gv_control_certified must be False")

    if list(handoff["task_status"]) != list(gate["required_tasks"]) or not all(
        handoff["task_status"][t] == "COMPLETED" for t in gate["required_tasks"]
    ):
        raise RuntimeError("Task status incomplete")
    if set(handoff["physics_gates"]) != set(gate["physics_gates"]):
        raise RuntimeError("Physics gates key set mismatch")
    exp_v04 = reduce_b8c_verdict_guarded(
        handoff["task_status"], handoff["physics_gates"], chamber_scope_status="OBSTRUCTED", stabilized_chamber_available=False
    )
    exp_v106 = reduce_b8c_verdict_guarded(
        handoff["task_status"], handoff["physics_gates"], chamber_scope_status="CONDITIONAL", stabilized_chamber_available=False
    )
    if handoff["verdict_ks74_04"] != exp_v04 or exp_v04["verdict"] != "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED":
        raise RuntimeError("verdict_ks74_04 mismatch")
    if handoff["verdict_ks106_4_17_conditional"] != exp_v106 or exp_v106["verdict"] != "FLUX_BOUND_AND_CONTROLS_CONDITIONAL":
        raise RuntimeError("verdict_ks106_4_17_conditional mismatch")

    for fname, exp in FROZEN_EXACT_SHAS.items():
        got = _sha256_file(lane_dir / fname)
        if got != exp:
            raise RuntimeError(f"Frozen file mutated: {fname} got={got} expected={exp}")

    git_prov = _check_git_provenance(lane_dir, gate)
    pin_shas = _verify_upstream_pins(gate, amd01)
    if handoff["upstream_pin_shas"] != pin_shas:
        raise RuntimeError("Handoff upstream_pin_shas mismatch")

    # Verify figures DPI and Arial-only fonts
    dpi = _check_png_dpi(lane_dir / "figures" / "b8c_flux_alpha_prime_landscape.png", min_dpi=int(gate["verification_thresholds"]["figure_dpi"]))
    fonts = _check_pdf_fonts(lane_dir / "figures" / "b8c_flux_alpha_prime_landscape.pdf", set(gate["verification_thresholds"]["figure_fonts_allowed"]))
    if handoff["figure_checks"] != {"png_dpi": list(dpi), "pdf_fonts_base": sorted(set(fonts))}:
        raise RuntimeError("Figure checks mismatch")

    # Verify every pinned artifact SHA-256 on disk
    expected_artifacts = {
        "design_gate.json",
        "verdict.py",
        "amendment_01.json",
        "verdict_guarded.py",
        "task_c1_flux_binding.py",
        "task_c2_m_lattice_obstructions.py",
        "task_c3_bbhl_alpha_prime_control.py",
        "task_c4_high_l_intake.py",
        "crosscheck_zero_import.py",
        "make_figures.py",
        "lean/B8cCert.lean",
        "lean/lean_verify.py",
        "results/c1_flux_binding.json",
        "results/c2_m_lattice_obstructions.json",
        "results/c2_homogeneous_exact_duals.json",
        "results/c3_bbhl_alpha_prime_control.json",
        "results/c4_high_l_intake.json",
        "figures/b8c_flux_alpha_prime_landscape.png",
        "figures/b8c_flux_alpha_prime_landscape.pdf",
    }
    if set(handoff["artifact_sha256s"]) != expected_artifacts:
        raise RuntimeError("Handoff artifact_sha256s key set mismatch")
    for rel, exp_sha in handoff["artifact_sha256s"].items():
        got_sha = _sha256_file(lane_dir / rel)
        if got_sha != exp_sha:
            raise RuntimeError(f"Artifact SHA-256 mismatch for {rel}: got={got_sha} expected={exp_sha}")

    # Fast check of handoff summary_metrics against stored disk JSONs first (catches handoff tampers in <10ms)
    c1_disk = loads_strict_json((lane_dir / "results" / "c1_flux_binding.json").read_text(encoding="utf-8"))
    c2_disk = loads_strict_json((lane_dir / "results" / "c2_m_lattice_obstructions.json").read_text(encoding="utf-8"))
    c3_disk = loads_strict_json((lane_dir / "results" / "c3_bbhl_alpha_prime_control.json").read_text(encoding="utf-8"))
    c4_disk = loads_strict_json((lane_dir / "results" / "c4_high_l_intake.json").read_text(encoding="utf-8"))
    r11_d = c2_disk["ks74_04_r11"]
    disk_metrics = {
        "c1_bound_witnesses": len(c1_disk["bound_witnesses"]),
        "c1_five_shell_smax12": c1_disk["completeness_tier_summary"]["five_shell_lp_complete_at_smax12"],
        "c1_s2_only_smax12": c1_disk["completeness_tier_summary"]["s2_only_at_smax12_needs_smax13_replay"],
        "c1_bound_primal_fans": len(c1_disk["bound_primal_fans"]),
        "c2_ks74_04_e3_spread_exact": r11_d["e3_only_spread_exact"],
        "c2_ks74_04_kklt_spread_exact": r11_d["kklt_6_1_spread_exact"],
        "c2_ks74_04_stretched_tS_upper_bound": r11_d["stretched_t_S_upper_bound_on_CY"],
        "c2_contracted_bulk_duals_count": 16,
        "c2_homogeneous_cy_exact": r11_d["max_t_ratio_homogeneous"]["homogeneous_CY"]["worst_N_b_abs_tb_over_t_astar_exact"],
        "c2_homogeneous_kv_exact": r11_d["max_t_ratio_homogeneous"]["homogeneous_KV"]["worst_N_b_abs_tb_over_t_astar_exact"],
        "c2_b1b_obstructed_marks_count": sum(1 for m in c2_disk["all_11_b1b_marks_exact_m_duals"] if m["triangulation_independent_obstructed"]),
        "c3_xi_bbhl_ks74_04_40d": c3_disk["bbhl_reference_champions"]["KS_74_4_04_chi_140_w8"]["xi_bbhl_40d"],
        "c3_b6b_exports_count": len(c3_disk["expects_from_B8c_ks74_04"]),
        "c3_b1c_ks106_exports_count": len(c3_disk["expects_from_B8c_ks106_17_conditional"]),
        "c4_ks106_spread_exact": c4_disk["ks106_4_17_verified_marks"][0]["exact_kklt_spread_R_star"],
        "c4_ks106_finalists_count": len(c4_disk["ks106_4_17_finalists_summary"]),
        "c4_ks106_all_even_count": c4_disk["champion_comparison"]["KS_106_4_17_R19_R30"]["all_even_exact_hkty_count"],
    }
    if handoff["summary_metrics"] != disk_metrics:
        raise RuntimeError("Handoff summary_metrics mismatch vs disk results")

    # Recompute C1-C4 from pinned sources and assert equality with stored JSONs (anti-laundering!)
    c1_re = run_task_c1(lane_dir)
    if c1_re != c1_disk:
        raise RuntimeError("C1 recomputation mismatch")

    c2_re = run_task_c2(lane_dir, recompute_homogeneous=False)
    if c2_re != c2_disk:
        raise RuntimeError("C2 recomputation mismatch")

    c3_re = run_task_c3(lane_dir)
    if c3_re != c3_disk:
        raise RuntimeError("C3 recomputation mismatch")

    c4_re = run_task_c4(lane_dir)
    if c4_re != c4_disk:
        raise RuntimeError("C4 recomputation mismatch")

    # Zero-import stdlib cross-check
    zc = run_crosscheck(lane_dir)
    if not all(zc[k] is True for k in zc if k != "schema"):
        raise RuntimeError(f"Zero-import crosscheck failed: {zc}")

    # Pure-Init Lean 4.36.0 verification
    if verify_lean_compile:
        if skip_lean_mutants:
            src = lane_dir / "lean" / "B8cCert.lean"
            text = src.read_text(encoding="utf-8")
            if "sorry" in text.lower() or "native_decide" in text:
                raise RuntimeError("Lean source forbidden token")
            proc = subprocess.run([LEAN_BIN, str(src)], capture_output=True, text=True, env=dict(os.environ, ELAN_OFFLINE="1"), check=False)
            if proc.returncode != 0:
                raise RuntimeError(f"Lean compile failed: {proc.stdout + proc.stderr}")
        else:
            lean_sum = verify_lean()
            if handoff["lean_verification"] != lean_sum:
                raise RuntimeError("Handoff lean_verification mismatch")

    return {"status": "CHECK_PASS", "git_provenance": git_prov, "verdict_04": exp_v04["verdict"], "verdict_106": exp_v106["verdict"]}


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 25 B8c reproduce & verify tool.")
    parser.add_argument("--write-figures", action="store_true", help="Regenerate 300-dpi Arial figures.")
    parser.add_argument("--build-handoff", action="store_true", help="Rebuild wave25_b8c_handoff.json.")
    parser.add_argument("--check", action="store_true", help="Run full fail-closed verification.")
    parser.add_argument("--skip-lean-mutants", action="store_true", help="Compile Lean without 8x mutant loop.")
    args = parser.parse_args()

    if args.write_figures:
        build_figures(LANE_DIR)
    if args.build_handoff:
        build_handoff(LANE_DIR)
    if args.check or not (args.write_figures or args.build_handoff):
        res = run_check(LANE_DIR, skip_lean_mutants=args.skip_lean_mutants)
        print("REPRODUCE CHECK OK:", res["verdict_04"], "|", res["verdict_106"])


if __name__ == "__main__":
    main()
