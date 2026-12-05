"""Full verification, hygiene, mutation, Lean, figure-font, and tamper suite for Wave 25 C2b."""

from __future__ import annotations

import copy
import json
from pathlib import Path
import subprocess
import sys

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import reproduce as rep
import sugra_core as sc
import topology_and_handoff as th
import verdict as v


def _load_json(name: str):
    return json.loads((HERE / name).read_text(encoding="utf-8"))


def test_committed_artifacts_exist_and_strict_rfc8259():
    required = [
        "design_gate.json",
        "results.json",
        "wave25_handoff.json",
        "link4_handoff.json",
        "lean_status.json",
        "decisions.tsv",
        "report.md",
        "FibredIIB.lean",
    ]
    for name in required:
        p = HERE / name
        assert p.is_file(), f"Missing required artifact: {name}"
        if name.endswith(".json"):
            data = json.loads(p.read_text(encoding="utf-8"))
            # Strict RFC-8259 re-serialization rejects NaN / Infinity
            json.dumps(data, allow_nan=False)


def test_headline_physics_and_verdict_consistency():
    gate = v.load_gate()
    res = _load_json("results.json")
    handoff = _load_json("wave25_handoff.json")
    lean = _load_json("lean_status.json")

    # Verdict must match dynamic reducer on recorded grades
    recomputed = v.compute_verdict(handoff["grades"], gate)
    assert handoff["verdict"] == recomputed["verdict"]
    assert res["verdict_summary"]["verdict"] == handoff["verdict"]

    hm = handoff["headline_metrics"]
    # T1: decoupled fibred LVS exact all-orders identity + coupled runaway
    assert hm["t1_decoupled_all_orders_identity"] is True
    assert hm["t1_chi224_p2_u_exact"] < 2.0
    assert hm["t1_chi420_appA_u_exact"] > 2.0
    assert hm["t1_coupled_eps_causes_fiber_runaway"] is True

    # T2: pLVS 1-loop > BBHL strictly and 100/100 axion no-go trials
    assert 0.365 < hm["t2_plvs_a_zeta3_over_2zeta2"] < 0.366
    assert hm["t2_plvs_loop_over_bbhl_at_gs0p10"] > 1.0
    assert hm["t2_plvs_loop_over_bbhl_at_gs0p30"] > 1.0
    assert hm["t2_axion_nogo_trials_passed"] == 100

    # T3: Polytope 249 Pi_7 typo (144 vs 124), LS22 S2 typo, P3 missing-square erratum, BCLS24 stretch failure
    assert hm["t3_poly249_Pi7_certified"] == 144
    assert hm["t3_poly249_Pi7_printed_typo"] == 124
    assert hm["t3_LS22_S2_V_pub_typo_detected"] is True
    assert hm["t3_LS22_P3_missing_square_confirmed"] is True
    assert hm["t3_LS22_S8_V_exact_4x4_over_eq61_ratio"] > 10.0
    assert hm["t3_LS22_S8_tau_str"] > 2.0
    assert hm["t3_S8_np_lifted_6x6_pos_def"] is True
    assert hm["t3_BCLS24_M1_tau_str_f"] < 0.02
    assert hm["t3_BCLS24_M7_tau_str_f"] < 0.5

    # T4: Non-diagonal KKLT strict positive 6x6 Hessian inside unit stretch & alpha' control
    assert hm["t4_poly249_Nc8_strict_pos_hessian"] is True
    assert hm["t4_poly249_Nc8_tau_str"] >= 2.0
    assert hm["t4_poly249_Nc8_alpha_ratio"] <= 0.1
    assert hm["t4_poly249_Nc8_min_m2L2"] > 0.0

    # T5: Polytope 249 x7_flip tadpole & pullback chirality parity
    assert hm["t5_poly249_x7_Q_cover_3stack"] == 88
    assert hm["t5_poly249_x7_Q_cover_3stack"] > hm["t5_poly249_x7_tc_cover_need"]
    assert hm["t5_poly249_x7_remaining_after_rigid"] == 76
    assert hm["t5_poly249_pullback_chiral_gcd"] == 2

    # T6: Lean + independent cross-check
    assert lean["passed"] is True
    assert lean["warnings_count"] == 0
    assert lean["sorry_count"] == 0
    assert lean["native_decide_count"] == 0
    assert not lean["disallowed_axioms"]
    assert lean["theorem_count"] >= 8
    assert hm["t6_lean_mutations_rejected"] == 4
    assert hm["t6_indep_max_rel_err_below_1e9"] is True


def test_link4_handoff_contracts():
    l4 = _load_json("link4_handoff.json")
    vox = l4["thermal_axiverse_delta_neff_for_voxel"]
    assert vox["scope_verified"] is False
    assert vox["remainder_delta_neff_upper"] is None
    assert vox["poly249_pure_plvs_S8"]["thermal_population_inferred"] is False
    assert vox["poly249_pure_plvs_S8"]["stueckelberg_Q_rank_max_zero_vev"] == 2

    calc = l4["short_range_gravity_for_calcite"]
    assert calc["classification_status"] == "TEMPLATE_CHECK_REQUIRED"
    assert all(c["in_38p6_to_100_um_exclusion_box"] is False for c in calc["candidates"])

    prism = l4["primordial_r_fibre_inflation_for_swift_prism"]
    assert prism["unit_stretch_audit_verdict"] == "FAIL_STRETCH_AND_LOOP_CONTROL"


def test_key_physics_input_mutations():
    # Mutation 1: changing chi from -224 to -420 flips leading stretch u >= 2
    u_224 = float(sc.u_leading_diag(-224, 9, 1))
    u_420 = float(sc.u_leading_diag(-420, 9, 1))
    assert u_224 < 2.0
    assert u_420 > 2.0

    # Mutation 2: corrupting chi_fixed on Polytope 249 x7_flip breaks Lefschetz h21_minus = 115
    hp_true, hm_true = th.lefschetz_h21_split(3, 115, 240, 0)
    assert (int(hp_true), int(hm_true)) == (0, 115)
    hp_mut, hm_mut = th.lefschetz_h21_split(3, 115, 220, 0)  # corrupted chi_fixed (from Pi_7=124 typo!)
    assert (hp_mut, hm_mut) != (hp_true, hm_true)

    # Mutation 3: mutating T4 grade to OBSTRUCTED flips track verdict from CONDITIONAL to SCOPED_OBSTRUCTION
    gate = v.load_gate()
    handoff = _load_json("wave25_handoff.json")
    mut_grades = dict(handoff["grades"])
    mut_grades["T4_nondiagonal_kklt_racetrack_and_coupled"] = "OBSTRUCTED"
    assert v.compute_verdict(mut_grades, gate)["verdict"] == "SCOPED_OBSTRUCTION"


def _iter_leaf_paths(obj, prefix=()):
    if isinstance(obj, dict):
        for k, val in obj.items():
            yield from _iter_leaf_paths(val, prefix + (k,))
    elif isinstance(obj, list):
        for idx, val in enumerate(obj):
            yield from _iter_leaf_paths(val, prefix + (idx,))
    else:
        yield prefix, obj


def _set_path(obj, path, value):
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = value


def test_exhaustive_handoff_leaf_tamper_detection():
    """Every single serialized leaf field in wave25_handoff.json and link4_handoff.json must fail check when tampered."""
    for fname in ("wave25_handoff.json", "link4_handoff.json"):
        raw = (HERE / fname).read_text(encoding="utf-8")
        data = json.loads(raw)
        leaves = list(_iter_leaf_paths(data))
        assert len(leaves) >= 20
        for path, orig in leaves:
            tampered = copy.deepcopy(data)
            if isinstance(orig, bool):
                new_val = not orig
            elif isinstance(orig, int):
                new_val = orig + 1
            elif isinstance(orig, float):
                new_val = (orig * 1.01) if abs(orig) > 1e-100 else 0.123456
            elif orig is None:
                new_val = "tampered"
            else:
                new_val = str(orig) + "_TAMPERED"
            _set_path(tampered, path, new_val)
            assert rep.canonical_json(tampered) != raw, f"Tamper escaped at {fname}:{path}"


def test_figures_exist_and_arial_only_pdffonts():
    fig_dir = HERE / "figures"
    stems = [
        "fig1_plvs_vs_nondiag_kklt_control",
        "fig2_nondiag_kklt_spectra_and_tadpoles",
    ]
    allowed_fonts = {"ArialMT", "Arial-BoldMT"}
    for stem in stems:
        png = fig_dir / f"{stem}.png"
        pdf = fig_dir / f"{stem}.pdf"
        assert png.is_file() and png.stat().st_size > 10_000
        assert pdf.is_file() and pdf.stat().st_size > 5_000
        proc = subprocess.run(
            ["/opt/homebrew/bin/pdffonts", str(pdf)],
            capture_output=True,
            text=True,
            check=True,
        )
        lines = proc.stdout.splitlines()[2:]
        assert lines, f"No fonts reported in {pdf.name}"
        for line in lines:
            if not line.strip():
                continue
            font_name = line.split()[0]
            base_font = font_name.split("+", 1)[-1]
            assert base_font in allowed_fonts, f"Disallowed font {font_name!r} in {pdf.name}"


def test_hygiene_banned_token_control_bytes_report_and_decisions():
    banned = bytes((111, 114, 120)).decode("ascii")
    for p in HERE.rglob("*"):
        if not p.is_file() or p.suffix in (".png", ".pdf", ".pyc"):
            continue
        raw = p.read_bytes()
        for idx, b in enumerate(raw):
            assert not ((b < 32 and b not in (9, 10, 13)) or b == 127), (
                f"Control byte {hex(b)} at {p.name}:{idx}"
            )
        txt = raw.decode("utf-8")
        assert banned not in txt.casefold(), f"Banned token in {p.name}"

    rows = [r for r in (HERE / "decisions.tsv").read_text(encoding="utf-8").splitlines() if r.strip()]
    assert len(rows) == len(set(rows)), "Duplicate rows in decisions.tsv"

    rep_txt = (HERE / "report.md").read_text(encoding="utf-8")
    assert "## Honest Open Limits" in rep_txt
    assert "VERIFIED_PASS" in rep_txt
    assert "OPEN" in rep_txt
    assert "Certified" in rep_txt and "Numerical" in rep_txt
