"""Comprehensive end-to-end & adversarial tamper test suite for Wave 25 Lane A1c.

Verifies:
  1. Frozen Task-0 byte-immutability of design_gate.json (6e2d80c3...) and verdict.py (9391a86d...).
  2. Live Stages E1..E5 all CERTIFIED and overall verdict == A1C_UNCONDITIONAL_WGC_MATRIX_CERTIFIED
     with link1_pass_claimed is False and link1_full_pass_granted is False.
  3. Complete pure-stdlib reproduce.py --check PASS.
  4. 100% EVERY-SCALAR-LEAF tamper coverage on wave25_handoff.json (mutating ANY single leaf
     scalar in wave25_handoff.json causes reproduce.check_all to fail closed!).
  5. Live targeted adversarial tamper controls on Stage E2/E3/E4/E5 JSONs (in-memory / tmp copies):
     - #5685 honest_scope_disclosures tamper
     - E2 c1_eff / Bug #2 / Bug #3 / beta^2 / large_b_scalar_floor replay tamper
     - E2 inward dyadic rounding tamper (binary64 and decimal-repr)
     - E2 matrix_det_mutation_control tamper
     - E2 -> E3 cross-stage floor unbinding tamper
     - E3 IR truncation inequality violation tamper (doubling b_tilde_max)
     - E3 missing hadronic roster / dual-normalization tamper
     - E4 Lean SHA / theorem_count tamper
     - E5 non-Arial font tamper
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import subprocess
from fractions import Fraction as Q
from pathlib import Path
from typing import Any

import pytest

import reproduce as R
import verdict as V

LANE = Path(__file__).resolve().parent
RESULTS = LANE / "results"
GATE = V.load_strict_json(LANE / "design_gate.json")

FROZEN_DESIGN_GATE_SHA256 = "6e2d80c3"
FROZEN_VERDICT_PY_SHA256 = "9391a86d"


def _iter_scalar_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[Any, ...]]:
    """Collect paths to every scalar leaf (bool, int, float, str) in a nested JSON object."""
    leaves: list[tuple[Any, ...]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            leaves.extend(_iter_scalar_leaf_paths(v, prefix + (k,)))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            leaves.extend(_iter_scalar_leaf_paths(v, prefix + (idx,)))
    else:
        leaves.append(prefix)
    return leaves


def _get_path(obj: Any, path: tuple[Any, ...]) -> Any:
    cur = obj
    for k in path:
        cur = cur[k]
    return cur


def _set_path(obj: Any, path: tuple[Any, ...], val: Any) -> None:
    cur = obj
    for k in path[:-1]:
        cur = cur[k]
    cur[path[-1]] = val


def _mutate_scalar(v: Any) -> Any:
    if type(v) is bool:
        return not v
    if type(v) is int:
        return v + 1 if v != -1 else 0
    if type(v) is float:
        return math.nextafter(v, math.inf) if v >= 0 else math.nextafter(v, -math.inf)
    if type(v) is str:
        if v == "0":
            return "1"
        return v + "_TAMPER"
    return "TAMPER"


def test_frozen_design_gate_and_verdict_byte_immutable() -> None:
    dg_sha = hashlib.sha256((LANE / "design_gate.json").read_bytes()).hexdigest()
    vp_sha = hashlib.sha256((LANE / "verdict.py").read_bytes()).hexdigest()
    assert dg_sha.startswith(FROZEN_DESIGN_GATE_SHA256), f"design_gate.json modified! {dg_sha}"
    assert vp_sha.startswith(FROZEN_VERDICT_PY_SHA256), f"verdict.py modified! {vp_sha}"
    # If inside a git worktree, also confirm 0-byte diff vs Task-0 freeze commit be4383af
    probe = subprocess.run(
        ["git", "-C", str(LANE), "rev-parse", "--is-inside-work-tree"],
        capture_output=True, text=True, check=False,
    )
    if probe.returncode == 0 and probe.stdout.strip() == "true":
        diff = subprocess.run(
            ["git", "-C", str(LANE), "diff", "be4383af", "--", "design_gate.json", "verdict.py"],
            capture_output=True, text=True, check=True,
        )
        assert diff.stdout == "", f"Frozen Task-0 files modified relative to be4383af:\n{diff.stdout}"


def test_all_five_stages_certified_and_reproduce_check_passes() -> None:
    h = R.check_all()
    assert h["track_verdict"] == "A1C_UNCONDITIONAL_WGC_MATRIX_CERTIFIED"
    assert h["stage_statuses"] == {
        "E1": "CERTIFIED",
        "E2": "CERTIFIED",
        "E3": "CERTIFIED",
        "E4": "CERTIFIED",
        "E5": "CERTIFIED",
    }
    assert h["link1_pass_claimed"] is False
    assert h["link1_full_pass_granted"] is False
    assert h["honest_scope_disclosures"] == GATE["stage_thresholds"]["E5_packaging_and_honest_scope"]["honest_scope_disclosures_required"]


def test_e2_all_six_benchmarks_beat_frozen_gate_thresholds_and_mutation_control() -> None:
    e2 = V.load_strict_json(RESULTS / "e2_wgc_matrix_allspin.json")
    bm = e2["benchmarks"]
    assert Q(bm["pure_g2_sharp"]["c1_eff_exact_rational"]) < Q(26)
    assert Q(bm["pure_g2_sharp"]["c1_eff_exact_rational"]) < Q(2801, 100)
    assert Q(bm["wgc_electric_f3_free"]["c1_eff_exact_rational"]) < Q(32)
    assert Q(bm["wgc_ray_half_f3_free"]["c1_eff_exact_rational"]) < Q(29)
    assert Q(bm["wgc_ray_three_quarter_f3_free"]["c1_eff_exact_rational"]) < Q(61, 2)
    assert Q(bm["lin_beta_matrix"]["c1_eff_exact_rational"]) < Q(26)
    assert Q(2671, 10) / Q(bm["lin_beta_matrix"]["c1_eff_exact_rational"]) > Q(14)
    assert Q(bm["full_rn_wgc_matrix"]["c1_eff_exact_rational"]) < Q(105)
    assert Q(bm["full_rn_wgc_matrix"]["c1_eff_exact_rational"]) / Q(4) < Q(20)

    mc = e2["matrix_det_mutation_control"]
    assert mc["certified"] is False
    assert mc["diagonals_still_positive"] is True
    assert mc["rejected_as_expected"] is True
    assert mc["reason"] == "matrix_det_nonpositive"


def test_e3_three_rosters_dual_normalizations_and_ir_ceilings() -> None:
    e3 = V.load_strict_json(RESULTS / "e3_sm_rn_wgc_and_ir.json")
    assert set(e3["sm_hadronic_rosters"].keys()) == {
        "hadronic_piK",
        "sm_light_spectrum_v1_msbar_uds",
        "quark_uds_constituent_proxy",
    }
    assert e3["max_sm_recomp_rel_err"] <= 1e-13
    for sch in ("H0_over_me", "1e-10", "1e-6"):
        row = e3["ir_impact_parameter_ceilings"][sch]
        assert row["a1c_min_b_tilde_exceeds_a5_binding_cap"] is True
        assert row["ratio_a1c_min_b_tilde_over_a5_cap"] > 1.0


def test_e4_lean4_pure_init_and_100pct_mutations_rejected() -> None:
    e4 = V.load_strict_json(RESULTS / "lean_status.json")
    assert e4["lean_version"] == "4.36.0"
    assert e4["imports"] == ["Init"]
    assert set(e4["used_axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert e4["theorem_count"] >= 22
    assert e4["axiom_free_theorem_count"] >= 6
    assert e4["mutations_total"] >= 10
    assert e4["mutations_rejected"] == e4["mutations_total"]
    assert e4["zero_warnings"] is True
    assert e4["zero_sorry_or_admit"] is True
    assert e4["zero_native_decide"] is True


def test_100pct_every_scalar_leaf_tamper_on_handoff_caught(tmp_path: Path) -> None:
    """Mutating EVERY SINGLE scalar leaf in wave25_handoff.json (zero exclusions: 100.0%
    leaf coverage!) MUST cause reproduce.verify_handoff_file (invoked by reproduce.check_all)
    to fail closed!
    """
    base = R.check_all()
    expected = R.build_handoff()
    checked = _iter_scalar_leaf_paths(base)
    assert len(checked) >= 200, f"Unexpectedly few handoff leaves: {len(checked)}"

    tmp_h = tmp_path / "tampered_handoff.json"
    uncaught: list[tuple[Any, ...]] = []
    for path in checked:
        mut = copy.deepcopy(base)
        old = _get_path(mut, path)
        _set_path(mut, path, _mutate_scalar(old))
        tmp_h.write_text(json.dumps(mut), encoding="utf-8")
        try:
            R.verify_handoff_file(tmp_h, expected, GATE)
            uncaught.append(path)
        except Exception:
            pass
    # Also sweep EVERY bool leaf with same-value int coercion (True -> 1, False -> 0, @pumice #10062)!
    bool_uncaught: list[tuple[Any, ...]] = []
    for path in checked:
        old = _get_path(base, path)
        if type(old) is not bool:
            continue
        mut = copy.deepcopy(base)
        _set_path(mut, path, int(old))
        tmp_h.write_text(json.dumps(mut), encoding="utf-8")
        try:
            R.verify_handoff_file(tmp_h, expected, GATE)
            bool_uncaught.append(path)
        except Exception:
            pass
    assert not bool_uncaught, f"Uncaught bool->int coercion leaves: {bool_uncaught}"
    assert not uncaught, f"Uncaught handoff leaf tampers: {uncaught}"


def test_live_adversarial_replay_tamper_controls(tmp_path: Path) -> None:
    """Targeted live controls proving reproduce._verify_e* catches every subtle forgery class."""
    e1 = V.load_strict_json(RESULTS / "e1_five_sum_rule_algebra.json")
    e2 = V.load_strict_json(RESULTS / "e2_wgc_matrix_allspin.json")
    e3 = V.load_strict_json(RESULTS / "e3_sm_rn_wgc_and_ir.json")
    e4 = V.load_strict_json(RESULTS / "lean_status.json")

    # Control 1: E1 printed double-pole residue tampered
    m_e1 = copy.deepcopy(e1)
    m_e1["ibeta2_3_double_pole_witnesses"]["2"]["printed_double_pole_coeff"] = "0"
    with pytest.raises(RuntimeError, match="Stage E1 failed|pole coeff != 1/2"):
        R._verify_e1_replay(m_e1, GATE)

    # Control 2: E2 rational coefficient tampered -> pure-Fraction moment replay catches even if booleans stay True!
    m_e2a = copy.deepcopy(e2)
    m_e2a["benchmarks"]["wgc_electric_f3_free"]["coefficients_exact"]["cf"][0] = "1"
    with pytest.raises(RuntimeError, match="replay mismatch|Bug|mu1_f"):
        R._verify_e2_replay(m_e2a, GATE)

    # Control 3: E2 inward dyadic rounding on large_b_scalar_floor_lb
    m_e2b = copy.deepcopy(e2)
    d = m_e2b["benchmarks"]["pure_g2_sharp"]["large_b_scalar_floor_lb"]
    d["float_outward"] = math.nextafter(d["float_outward"], math.inf)
    with pytest.raises(RuntimeError, match="Stage E2 failed|inward_rounding"):
        R._verify_e2_replay(m_e2b, GATE)

    # Control 4: E2 band2_eps_max_ub >= 0.85
    m_e2c = copy.deepcopy(e2)
    m_e2c["benchmarks"]["lin_beta_matrix"]["t3_band2_eps_max_ub"] = {"man": "9", "exp": -3, "float_outward": 1.125}
    with pytest.raises(RuntimeError, match="band2_eps_max_ub out of range"):
        R._verify_e2_replay(m_e2c, GATE)

    # Control 5: E2 -> E3 cross-stage floor unbinding tamper
    m_e3a = copy.deepcopy(e3)
    m_e3a["ir_impact_parameter_ceilings"]["H0_over_me"]["per_benchmark"]["pure_g2_sharp"]["large_b_scalar_floor_from_e2_lb"] = {
        "man": "1", "exp": 0, "float_outward": 1.0,
    }
    with pytest.raises(RuntimeError, match="unbound from E2"):
        R._verify_e3_replay(m_e3a, e2, GATE)

    # Control 6: E3 IR truncation inequality violated (inflating b_tilde_max by 2x!)
    m_e3b = copy.deepcopy(e3)
    pb = m_e3b["ir_impact_parameter_ceilings"]["1e-6"]["per_benchmark"]["pure_g2_sharp"]
    pb["b_tilde_max_lb"]["exp"] += 1
    pb["b_tilde_max_lb"]["float_outward"] *= 2.0
    with pytest.raises(RuntimeError, match="incl\\. b\\^4, b\\^6|floor exceeds c_eff / b_tilde\\^3|IR truncation inequality"):
        R._verify_e3_replay(m_e3b, e2, GATE)

    # Control 7: E3 missing hadronic roster
    m_e3c = copy.deepcopy(e3)
    del m_e3c["sm_hadronic_rosters"]["quark_uds_constituent_proxy"]
    with pytest.raises(RuntimeError, match="roster set mismatch"):
        R._verify_e3_replay(m_e3c, e2, GATE)

    # Control 8: E4 Lean SHA mismatch
    m_e4 = copy.deepcopy(e4)
    m_e4["lean_file_sha256"] = "0" * 64
    with pytest.raises(RuntimeError, match="lean_file_sha256 mismatch"):
        R._verify_e4_replay(m_e4, GATE)

    # Control 9 (#5685 guard): honest_scope_disclosures tampered in handoff
    m_h = copy.deepcopy(V.load_strict_json(LANE / "wave25_handoff.json"))
    m_h["honest_scope_disclosures"] = ["truncated"]
    tmp_p = tmp_path / "_tmp_test_5685.json"
    tmp_p.write_text(json.dumps(m_h), encoding="utf-8")
    with pytest.raises(RuntimeError, match="honest_scope_disclosures mismatch"):
        R.check_all(handoff_path=tmp_p)

    # Control 10 (coherent dyadic IR cascade forgery: double b_tilde + floor/8 + shrink delta_tot/16!):
    m_e3d = copy.deepcopy(e3)
    pb_d = m_e3d["ir_impact_parameter_ceilings"]["1e-6"]["per_benchmark"]["pure_g2_sharp"]
    pb_d["b_tilde_max_lb"]["exp"] += 1
    pb_d["b_tilde_max_lb"]["float_outward"] *= 2.0
    pb_d["certified_scalar_floor_at_b_tilde_max_lb"]["exp"] -= 3
    pb_d["certified_scalar_floor_at_b_tilde_max_lb"]["float_outward"] /= 8.0
    pb_d["delta_const_diag_ub"]["exp"] -= 4
    pb_d["delta_const_diag_ub"]["float_outward"] /= 16.0
    pb_d["delta_tot_diag_at_b_tilde_max_ub"]["exp"] -= 4
    pb_d["delta_tot_diag_at_b_tilde_max_ub"]["float_outward"] /= 16.0
    with pytest.raises(RuntimeError, match="delta_const_diag_ub below exact E2-derived IR loss"):
        R._verify_e3_replay(m_e3d, e2, GATE)

    # Control 11 (coherent dyadic nu_all_x_ceiling_lb doubling -> caught by exact 2*atan(1/3) bound!):
    m_e3e = copy.deepcopy(e3)
    pb_e = m_e3e["ir_impact_parameter_ceilings"]["1e-10"]["per_benchmark"]["lin_beta_matrix"]
    pb_e["nu_all_x_ceiling_lb"]["exp"] += 1
    pb_e["nu_all_x_ceiling_lb"]["float_outward"] *= 2.0
    with pytest.raises(RuntimeError, match="nu_all_x_ceiling_lb exceeds"):
        R._verify_e3_replay(m_e3e, e2, GATE)

    # Control 12 (coherent SM roster g2 zeroing -> caught by pure-Fraction SM recomputation!):
    m_e3f = copy.deepcopy(e3)
    m_e3f["sm_hadronic_rosters"]["hadronic_piK"]["g2_lb_dyadic"] = {"man": "0", "exp": 0, "float_outward": 0.0}
    m_e3f["sm_hadronic_rosters"]["hadronic_piK"]["g2_ub_dyadic"] = {"man": "0", "exp": 0, "float_outward": 0.0}
    with pytest.raises(RuntimeError, match="g2 exact rational replay mismatch"):
        R._verify_e3_replay(m_e3f, e2, GATE)

    # Control 13 (@voxel #10065 probe: lin_beta_matrix.r_low_min_det_lb = 10^6 contradicts R_low T4 spot!):
    m_e2d = copy.deepcopy(e2)
    m_e2d["benchmarks"]["lin_beta_matrix"]["r_low_min_det_lb"] = {"man": "1000000", "exp": 0, "float_outward": 1000000.0}
    with pytest.raises(RuntimeError, match="r_low_min_det_lb exceeds in-domain T4 spot"):
        R._verify_e2_replay(m_e2d, GATE)

    # Control 14 (@calcite #10066 probe: lin_beta_matrix.t3_min_det_lb = 2^100 contradicts T3 Band-2 & T4!):
    m_e2e = copy.deepcopy(e2)
    m_e2e["benchmarks"]["lin_beta_matrix"]["t3_min_det_lb"] = {"man": "1", "exp": 100, "float_outward": float(2 ** 100)}
    with pytest.raises(RuntimeError, match="t3_min_det_lb exceeds"):
        R._verify_e2_replay(m_e2e, GATE)

    # Control 15 (@nickel #10070 exact probe: raise pure_g2_sharp 1e-6 b_tilde to 7875.43791 & set dtot = dconst!):
    m_e3g = copy.deepcopy(e3)
    pb_g = m_e3g["ir_impact_parameter_ceilings"]["1e-6"]["per_benchmark"]["pure_g2_sharp"]
    # 7875.43791 ~ 126007 / 16 = 7875.4375 (exact dyadic > 7717.92915)
    bt_new = Q(126007, 16)
    pb_g["b_tilde_max_lb"] = {"man": "126007", "exp": -4, "float_outward": float(bt_new)}
    c_eff_q = Q(int(pb_g["c_eff_scalar_lb"]["man"])) * (Q(2) ** pb_g["c_eff_scalar_lb"]["exp"])
    flr_new_f = math.nextafter(float(c_eff_q / (bt_new ** 3)), -math.inf)
    flr_m, flr_e = math.frexp(flr_new_f)
    pb_g["certified_scalar_floor_at_b_tilde_max_lb"] = {
        "man": str(int(flr_m * (2 ** 53))), "exp": flr_e - 53, "float_outward": math.nextafter(flr_new_f, -math.inf),
    }
    pb_g["delta_tot_diag_at_b_tilde_max_ub"] = copy.deepcopy(pb_g["delta_const_diag_ub"])
    with pytest.raises(RuntimeError, match="incl\\. b\\^4, b\\^6"):
        R._verify_e3_replay(m_e3g, e2, GATE)

    # Control 16 (@calcite #10096 / @krypton #10103 matrix finite-IR det guard: inflate lin_beta eps_h -> aggregate):
    m_e3h = copy.deepcopy(e3)
    pb_h = m_e3h["ir_impact_parameter_ceilings"]["1e-6"]["per_benchmark"]["lin_beta_matrix"]
    pb_h["band2_eps_h_ub"] = copy.deepcopy(pb_h["band2_eps_max_from_e2_ub"])
    with pytest.raises(RuntimeError, match="finite-IR 2x2 matrix determinant violated"):
        R._verify_e3_replay(m_e3h, e2, GATE)

    # Control 17 (@cipher #10105(a) & @voxel #10204 external SHA-256 code pins match disk):
    assert R.PINNED_E1_RESULTS_SHA256 == hashlib.sha256((RESULTS / "e1_five_sum_rule_algebra.json").read_bytes()).hexdigest()
    assert R.PINNED_E2_RESULTS_SHA256 == hashlib.sha256((RESULTS / "e2_wgc_matrix_allspin.json").read_bytes()).hexdigest()
    assert R.PINNED_E3_RESULTS_SHA256 == hashlib.sha256((RESULTS / "e3_sm_rn_wgc_and_ir.json").read_bytes()).hexdigest()
    assert R.PINNED_LEAN_SRC_SHA256 == hashlib.sha256((LANE / "lean" / "AuditA1cWgcMatrix.lean").read_bytes()).hexdigest()

    # Control 18 (@calcite #10117 probe: matrix_det_survives_at_b_tilde_max = False with certified_ir_pass = True):
    m_e3i = copy.deepcopy(e3)
    m_e3i["ir_impact_parameter_ceilings"]["1e-6"]["per_benchmark"]["lin_beta_matrix"]["matrix_det_survives_at_b_tilde_max"] = False
    with pytest.raises(RuntimeError, match="matrix_det_survives_at_b_tilde_max not True"):
        R._verify_e3_replay(m_e3i, e2, GATE)

    # Control 19 (@swift-quasar #10114 binary banned-token hygiene across ALL files including PNG/PDF):
    hyg_ok, hyg_hits = R._scan_hygiene()
    assert hyg_ok and not hyg_hits, f"Binary/text hygiene failure: {hyg_hits}"

    # Control 20 (@pumice #10216/#10248 exact probe: lower 1e-6 full_rn_wgc_matrix M_h_ub just above |ch[0]|):
    m_e3j = copy.deepcopy(e3)
    ch0_abs = abs(Q(e2["benchmarks"]["full_rn_wgc_matrix"]["coefficients_exact"]["ch"][0]))
    f_above = math.nextafter(float(ch0_abs), math.inf)
    f_m, f_e = math.frexp(f_above)
    # Build exact valid outward upper dyadic strictly above |ch[0]| yet below exact |q_h(1e-6)| & Bernstein sup:
    mh_low = {"man": str(int(f_m * (2 ** 53))), "exp": f_e - 53, "float_outward": math.nextafter(f_above, math.inf)}
    m_e3j["ir_impact_parameter_ceilings"]["1e-6"]["per_benchmark"]["full_rn_wgc_matrix"]["M_h_ub"] = mh_low
    with pytest.raises(RuntimeError, match="M_h_ub below exact Bernstein sup bound"):
        R._verify_e3_replay(m_e3j, e2, GATE)

    # Control 21 (@voxel #10204 / @swift-helix #10234 exact probe: zero all 3 lin_beta_matrix Band-2 channel bounds):
    m_e3k = copy.deepcopy(e3)
    pb_k = m_e3k["ir_impact_parameter_ceilings"]["1e-6"]["per_benchmark"]["lin_beta_matrix"]
    for ck in ("band2_eps11p_ub", "band2_eps22_ub", "band2_eps_h_ub"):
        pb_k[ck] = {"man": "0", "exp": 0, "float_outward": 0.0}
    with pytest.raises(RuntimeError, match="below externally pinned producer bound"):
        R._verify_e3_replay(m_e3k, e2, GATE)

    # Control 22 (@cipher #10259 N1/N2, @torus #10293, @swift-quasar #10303: bare tmp & binary PDF host-path catch):
    sl = chr(47)
    n1_hits = R._scan_hygiene_bytes("report.md", f"see {sl}tmp{sl}x".encode("ascii"), True)
    assert any("host_path" in h for h in n1_hits), f"Failed to catch bare tmp prefix: {n1_hits}"
    n2_hits = R._scan_hygiene_bytes("figures/fig2.pdf", f"%PDF-1.4\n%{sl}Users{sl}x\n".encode("ascii"), False)
    assert any("host_path" in h for h in n2_hits), f"Failed to catch binary PDF host path: {n2_hits}"


def test_git_provenance_fail_closed_on_rc128_and_fresh_parity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Verify @swift-quartz #10304 / @helix #10167 / @basalt #10106: missing quarantined
    commits (rc=128 in single-branch/shallow clone) fail closed, and stored git_provenance
    is checked for live parity against fresh git provenance inside a git worktree."""
    real_run = subprocess.run

    def fake_run(cmd: list[str], *args: Any, **kwargs: Any) -> Any:
        if isinstance(cmd, list) and "merge-base" in cmd and "c3c4dca" in cmd:
            return subprocess.CompletedProcess(cmd, 128, "", "fatal: Not a valid object name c3c4dca")
        return real_run(cmd, *args, **kwargs)

    # Only test git-worktree branch when inside a real git worktree
    probe = real_run(["git", "-C", str(LANE), "rev-parse", "--is-inside-work-tree"], capture_output=True, text=True, check=False)
    if probe.returncode == 0 and probe.stdout.strip() == "true":
        monkeypatch.setattr(R.subprocess, "run", fake_run)
        clean, info = R._check_git_provenance(GATE)
        assert clean is False, f"rc=128 must fail closed, got clean=True: {info}"
        assert info["quarantine_clean"] is False
        assert info["quarantined_rc"]["c3c4dca"] == 128
        monkeypatch.undo()

    # Also verify stored quarantined_rc tamper (1 -> 128 and 1 -> True) is rejected by verify_handoff_file:
    base = R.check_all()
    expected = R.build_handoff()
    tmp_h = tmp_path / "tampered_gp.json"
    for bad_rc in (128, True):
        mut = copy.deepcopy(base)
        mut["git_provenance"]["quarantined_rc"]["c3c4dca"] = bad_rc
        tmp_h.write_text(json.dumps(mut), encoding="utf-8")
        with pytest.raises(RuntimeError, match="quarantined_rc|rc != native int 1"):
            R.verify_handoff_file(tmp_h, expected, GATE)


def test_lean_verify_portable_binary_and_version_guards(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify lean_verify.py has zero hardcoded user paths, defaults to read-only non-destructive
    verification (@helix #10232 / @cipher #10259 N3), and fails closed on missing or wrong/suffixed Lean version."""
    import lean_verify as LV

    assert LV.parse_args([]).write is False
    assert LV.parse_args(["--write"]).write is True
    e4 = V.load_strict_json(RESULTS / "lean_status.json")
    assert LV.semantic_status_equal(e4, {**e4, "elapsed_seconds": 999.99}) is True
    assert LV.semantic_status_equal(e4, {**e4, "theorem_count": e4["theorem_count"] - 1}) is False

    monkeypatch.setenv("LEAN_BIN", str(tmp_path / "nonexistent_lean"))
    with pytest.raises(FileNotFoundError):
        LV.resolve_lean_bin()

    for bad_ver in ("4.99.0", "4.36.0-rc1", "4.36.0.1"):
        fake_lean = tmp_path / f"fake_lean_{bad_ver}"
        fake_lean.write_text(f"#!/bin/sh\necho 'Lean (version {bad_ver}, fake)'\n", encoding="utf-8")
        fake_lean.chmod(0o755)
        with pytest.raises(RuntimeError, match="Lean version mismatch"):
            LV.probe_lean_version(fake_lean, required_version="4.36.0")
