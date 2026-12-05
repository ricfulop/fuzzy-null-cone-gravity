"""Post-run exactness, XB6B-M1..m4 closure, Lean 4.36.0, Arial font, strict JSON, and real tamper suite for B6b-AMD-01."""

from __future__ import annotations

import copy
import hashlib
import json
import pathlib
import re
import shutil
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "lean") not in sys.path:
    sys.path.insert(0, str(ROOT / "lean"))

from hkty_gv import verify_negative_ell_quad_sign_o3  # noqa: E402
import lean_verify  # noqa: E402
from reproduce import validate_handoff_every_leaf, verify_committed_outputs  # noqa: E402
import run_b6b  # noqa: E402
from verdict_guarded import compute_verdict_guarded, loads_strict_json  # noqa: E402


def _iter_leaf_paths(obj, prefix: tuple = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (idx,))
    else:
        yield prefix, obj


def _mutate_at(obj, path: tuple):
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    last = path[-1]
    val = cur[last]
    if isinstance(val, bool):
        cur[last] = not val
    elif isinstance(val, int):
        cur[last] = val + 1
    elif isinstance(val, float):
        cur[last] = val + 1.0
    elif isinstance(val, str):
        cur[last] = "TAMPERED_" + val
    elif val is None:
        cur[last] = "TAMPERED"
    else:
        raise TypeError(type(val))


def test_reproduce_check_exact_match() -> None:
    out = verify_committed_outputs()
    assert out["check"] == "PASS"
    assert out["overall_verdict"] == "B6B-EXACT-HKTY-RACETRACK-CANDIDATE"
    assert out["records"] == 100
    assert out["exact_passes"] == 18


def test_xb6b_m1_same_sign_w2_and_2x2_closure() -> None:
    res = run_b6b._strict_load(ROOT / "results" / "b6b_results.json")
    assert res["benchmarks"]["all_pass"] is True
    assert res["sl4z_bridge_check"]["exact_7_vertex_match"] is True
    sc = res["summary_counts"]
    assert sc["total_pfvs_evaluated"] == 100
    assert sc["chambers_evaluated"] == 4
    assert sc["bad_integrability_count"] == 0
    assert sc["non_integer_gv_count"] == 0
    assert sc["opposite_sign_weak_gs_small_w0_count"] == 17
    assert sc["same_sign_nonzero_axion_weak_gs_small_w0_count"] == 1
    assert sc["exact_hkty_weak_gs_small_w0_count"] == 18
    assert sc["lp_complete_s2_pass_count"] == 14
    assert sc["multi_shell_stable_lp_s2_pass_count"] == 14
    assert sc["multi_shell_stable_lp_5shell_complete_count"] == 12
    assert sc["case_i_su7xso3_tadpole_compatible_pass_count"] == 14
    assert sc["ks74_28_pass_count"] == 1
    assert sc["ks74_04_native_16cone_pass_count"] == 0
    assert sc["ks74_04_alt_15cone_pass_count"] == 17
    assert sc["ks74_05_pass_count"] == 0

    # Verify newly recovered KS_74_4_28 w[2] (same-sign, Re(tau)=10, Q=19 <= 73/2)
    w2 = next(r for r in res["witness_records"] if r["chamber_id"] == "KS_74_4_28" and r["witness_index"] == 2)
    assert w2["opposite_sign_2shell"] is False and w2["same_sign_2shell"] is True
    assert w2["racetrack_regime"] == "same_sign_nonzero_re_tau"
    assert w2["axion_shift_c0_init"] == "10"
    assert w2["Q_PFV"] == "19" and w2["case_i_su7xso3_tadpole_compatible"] is True
    assert w2["lp_max_ref_multi_exact"] == "22/3"
    assert w2["lp_complete_s2"] is True and w2["lp_complete_multi"] is True
    assert w2["multi_shell_li2"]["stable_pass"] is True
    assert abs(w2["multi_shell_li2"]["tau_re"] - 10.000163) < 1e-4
    assert abs(w2["multi_shell_li2"]["gs"] - 0.119450) < 1e-5
    assert abs(w2["multi_shell_li2"]["w0_dkm"] - 3.214e-4) < 1e-5
    assert abs(w2["all_active_shell_li2"]["gs"] - 0.119462) < 1e-5
    assert abs(w2["multi_shell_li2"]["covariant_DW"]["gs"] - 0.122750) < 1e-5

    # Verify #1297 KS_74_4_28#2x2 diagnostic (same-sign, Re(tau)=5, Q=38 > 73/2)
    d2 = res["diagnostic_leads_1297"]["KS_74_4_28_2x2_alleven"]["result"]
    assert d2["s1"] == "1/4" and d2["S_s1_exact_gv"] == 32
    assert d2["s2"] == "7/20" and d2["S_s2_exact_gv"] == 320
    assert d2["opposite_sign_2shell"] is False and d2["same_sign_2shell"] is True
    assert d2["axion_shift_c0_init"] == "5"
    assert d2["case_i_su7xso3_tadpole_compatible"] is False
    assert d2["multi_shell_li2"]["stable_pass"] is True
    assert abs(d2["multi_shell_li2"]["gs"] - 0.238899) < 1e-5
    assert abs(d2["all_active_shell_li2"]["gs"] - 0.238924) < 1e-5
    assert abs(d2["multi_shell_li2"]["covariant_DW"]["gs"] - 0.245501) < 1e-5

    # Check #1297 w10 refutation, #1346 Mori vs dual cone, w[12]/w[13] D06 split, w[8]/w[17]/w[41]
    dl = res["diagnostic_leads_1297"]
    w10 = dl["KS_74_4_28_w10"]
    assert w10["result"]["passes_2shell_weak_gs_small_w0"] is False
    sg_vs_du = w10["mori_semigroup_vs_dual_cone"]
    assert sg_vs_du["1/10"]["dual_cone_count"] == 2
    assert sg_vs_du["1/5"]["dual_cone_count"] == 5
    assert sg_vs_du["3/10"]["dual_cone_count"] == 9
    exp10 = {x["s"]: x["C_li2"] for x in w10["result"]["exp_coeffs_li2"]}
    assert exp10["1/10"] == "32" and exp10.get("1/5", "0") == "0" and exp10["3/10"] == "3038/9"

    for idx in (12, 13):
        rw = next(r for r in res["witness_records"] if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == idx)
        assert rw["lp_complete_s2"] is True and rw["lp_complete_multi"] is False and rw["multi_shell_li2"]["stable_pass"] is True

    w8 = next(r for r in res["witness_records"] if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == 8)
    w17 = next(r for r in res["witness_records"] if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == 17)
    w41 = next(r for r in res["witness_records"] if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == 41)
    assert w8["Q_PFV"] == "11" and abs(w8["multi_shell_li2"]["gs"] - 0.166978) < 1e-4
    assert w17["Q_PFV"] == "14" and abs(w17["multi_shell_li2"]["gs"] - 0.159350) < 1e-4
    assert w41["Q_PFV"] == "23" and abs(w41["multi_shell_li2"]["gs"] - 0.160959) < 1e-4


def test_xb6b_m1_m2_minor_fixes() -> None:
    # XB6B-m1: exact O(eps^3) sign check for m_r=2..4
    for mr in (2, 3, 4):
        chk = verify_negative_ell_quad_sign_o3(mr)
        assert chk["matches_exact_o3"] is True
    assert verify_negative_ell_quad_sign_o3(2)["fixed_minus_h2_o3_coeff"] == "0"

    # XB6B-m2: w[21, 22, 25, 26] now converge cleanly via 80-digit -mp.log1p(-e) while staying lp_complete_s2=False
    res = run_b6b._strict_load(ROOT / "results" / "b6b_results.json")
    for idx in (21, 22, 25, 26):
        rw = next(r for r in res["witness_records"] if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == idx)
        assert rw["passes_2shell_weak_gs_small_w0"] is True
        assert rw["lp_complete_s2"] is False
        assert rw["multi_shell_li2"]["gs"] is not None
        assert rw["multi_shell_li2"]["residual"] < 1e-60


def test_xb6b_m3_verdict_hierarchy_and_lean_26_theorems() -> None:
    lean_doc = run_b6b._strict_load(ROOT / "results" / "lean_status.json")
    assert lean_doc["pass"] is True
    assert lean_doc["theorem_count"] == 26
    assert lean_doc["mutants_killed"] == 10
    assert lean_doc["checks"]["no_classical_choice"] is True

    # Verify verdict_guarded rejects all count-hierarchy contradictions (XB6B-m3)
    base = {
        "lean_pass": True,
        "pins_ok": True,
        "benchmarks_ok": True,
        "total_pfvs_evaluated": 100,
        "bad_integrability_count": 0,
        "non_integer_gv_count": 0,
        "opposite_sign_weak_gs_small_w0_count": 17,
        "same_sign_nonzero_axion_weak_gs_small_w0_count": 1,
        "exact_hkty_weak_gs_small_w0_count": 18,
        "lp_complete_pass_count": 14,
        "multi_shell_stable_lp_s2_pass_count": 14,
        "multi_shell_stable_pass_count": 12,
        "case_i_su7xso3_tadpole_compatible_pass_count": 14,
        "ks74_28_pass_count": 1,
        "ks74_04_native_16cone_pass_count": 0,
        "ks74_04_alt_15cone_pass_count": 17,
        "ks74_05_pass_count": 0,
    }
    assert compute_verdict_guarded(base)["overall_verdict"] == "B6B-EXACT-HKTY-RACETRACK-CANDIDATE"
    bad_cases = [
        {**base, "total_pfvs_evaluated": 1, "exact_hkty_weak_gs_small_w0_count": 99},
        {**base, "lp_complete_pass_count": 50},
        {**base, "multi_shell_stable_pass_count": 50},
        {**base, "opposite_sign_weak_gs_small_w0_count": 16},
        {**base, "ks74_28_pass_count": 2},
        {**base, "case_i_su7xso3_tadpole_compatible_pass_count": 99},
    ]
    for bad in bad_cases:
        with pytest.raises(ValueError):
            compute_verdict_guarded(bad)


def test_xb6b_m4_strict_json_control_bytes_and_figure(tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch) -> None:
    for bad_txt in (
        '{"x": 1, "x": 2}',
        '{"x": NaN}',
        '{"x": Infinity}',
        '{"x": 1e400}',
        '{"x": 1e-400}',
        '{"x": "\\ud800"}',
        '{"x": "a\x7fb"}',
        '{"x": "a\x85b"}',
    ):
        with pytest.raises(ValueError):
            loads_strict_json(bad_txt)

    # Verify full tree hygiene including 0x7F and C1 controls, plus zero hardcoded user paths outside frozen inputs/
    banned = chr(111) + chr(114) + chr(120)
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        assert banned not in path.name.lower()
        if path.suffix.lower() in (".png", ".pdf", ".gz", ".pyc"):
            continue
        raw = path.read_bytes()
        for idx, b in enumerate(raw):
            if (b < 0x20 and b not in (0x0A, 0x0D, 0x09)) or b == 0x7F:
                raise AssertionError(f"Control byte 0x{b:02X} at {path}:{idx}")
        txt = raw.decode("utf-8")
        assert banned not in txt.lower()
        user_home_prefix = chr(47) + "Users" + chr(47)
        if "inputs" not in path.parts:
            assert user_home_prefix not in txt, f"Hardcoded user path in {path}"

    fig_info = run_b6b.inspect_figure_outputs(
        ROOT / "figures" / "b6b_torsion_free_hkty_gv.png",
        ROOT / "figures" / "b6b_torsion_free_hkty_gv.pdf",
    )
    assert fig_info["png_dpi"] == [300, 300]
    assert all("Arial" in f for f in fig_info["pdf_fonts_base"])

    # Verify two independent figure regenerations produce byte-identical PNG + PDF (zero timestamp drift)
    res_doc = run_b6b._strict_load(ROOT / "results" / "b6b_results.json")
    png_1, pdf_1 = run_b6b.make_figure(res_doc, tmp_path / "figs1")
    png_2, pdf_2 = run_b6b.make_figure(res_doc, tmp_path / "figs2")
    assert png_1.read_bytes() == png_2.read_bytes() == (ROOT / "figures" / "b6b_torsion_free_hkty_gv.png").read_bytes()
    assert pdf_1.read_bytes() == pdf_2.read_bytes() == (ROOT / "figures" / "b6b_torsion_free_hkty_gv.pdf").read_bytes()

    # Verify missing Lean and wrong-version Lean both fail with clear RuntimeErrors
    monkeypatch.setenv("LEAN_BIN", "")
    monkeypatch.setenv("PATH", "")
    monkeypatch.setenv("HOME", str(tmp_path / "no_elan_home"))
    with pytest.raises(RuntimeError, match="Lean 4.36.0 binary unavailable"):
        lean_verify.resolve_lean_bin()

    fake_lean_dir = tmp_path / "fake_lean_bin"
    fake_lean_dir.mkdir()
    fake_lean = fake_lean_dir / "lean"
    fake_lean.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    fake_lean.chmod(0o755)
    monkeypatch.setenv("LEAN_BIN", str(fake_lean))
    with pytest.raises(RuntimeError, match="Could not parse Lean version"):
        lean_verify.resolve_lean_bin()

    for bad_ver in ("4.99.0", "4.36.0-rc1", "4.36.0.1"):
        fake_lean.write_text(f"#!/bin/sh\necho 'Lean (version {bad_ver}, mock, Release)'\n", encoding="utf-8")
        fake_lean.chmod(0o755)
        monkeypatch.setenv("LEAN_BIN", "")
        monkeypatch.setenv("PATH", str(fake_lean_dir))
        with pytest.raises(RuntimeError, match=f"Expected Lean 4.36.0.*{re.escape(bad_ver)}"):
            lean_verify.resolve_lean_bin()

        monkeypatch.setenv("PATH", "")
        monkeypatch.setenv("LEAN_BIN", str(fake_lean))
        with pytest.raises(RuntimeError, match=f"Expected Lean 4.36.0.*{re.escape(bad_ver)}"):
            lean_verify.resolve_lean_bin()


def test_xb6b_m2_real_every_leaf_and_all_4_input_tamper_rejected(tmp_path: pathlib.Path) -> None:
    handoff = run_b6b._strict_load(ROOT / "wave25_b6b_handoff.json")
    validate_handoff_every_leaf(handoff, root=ROOT)

    leaves = list(_iter_leaf_paths(handoff))
    assert len(leaves) >= 45
    for path, _ in leaves:
        tampered = copy.deepcopy(handoff)
        _mutate_at(tampered, path)
        with pytest.raises((AssertionError, ValueError, TypeError)):
            validate_handoff_every_leaf(tampered, root=ROOT)

    # Live regression replicating XB6B-M2 & @swift-prism #4548 on an isolated copy
    copy_root = tmp_path / "b6b_copy"
    shutil.copytree(ROOT, copy_root, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    assert verify_committed_outputs(root=copy_root, custody_only=True)["check"] == "PASS_CUSTODY_ONLY"

    # Mutate each of the 4 pinned inputs individually (including sl4z_bridge_ks74_4_04.json!)
    for rel in (
        "inputs/b1b_to_b2_handoff.json",
        "inputs/sl4z_bridge_ks74_4_04.json",
        "inputs/b1b_handoff_evaluated.json",
        "inputs/b2_design_gate.json",
    ):
        p = copy_root / rel
        orig_txt = p.read_text(encoding="utf-8")
        p.write_text(orig_txt.rstrip() + " \n", encoding="utf-8")
        with pytest.raises(AssertionError, match="Pinned input SHA mismatch"):
            verify_committed_outputs(root=copy_root, custody_only=True)
        p.write_text(orig_txt, encoding="utf-8")

    # Variant A: Simultaneous 11-leaf handoff-only tamper with untouched inputs (reaches leaf equality check!)
    bad_handoff = copy.deepcopy(handoff)
    bad_handoff["schema"] = "TAMPERED_SCHEMA"
    bad_handoff["amendment_id"] = "TAMPERED_AMD"
    bad_handoff["lane"] = "TAMPERED_LANE"
    bad_handoff["overall_verdict"] = "TAMPERED_VERDICT"
    bad_handoff["scope"] = "FULL_TOE_PROVED_TAMPERED"
    bad_handoff["lean"]["theorem_count"] = 999
    bad_handoff["lean"]["no_classical_choice"] = False
    for slot_k in bad_handoff["link4_readiness_slots"]:
        bad_handoff["link4_readiness_slots"][slot_k] = "CLOSED_PROVED_TAMPERED"
    assert len(_iter_leaf_paths_diff(handoff, bad_handoff)) == 11
    (copy_root / "wave25_b6b_handoff.json").write_text(json.dumps(bad_handoff, indent=2) + "\n", encoding="utf-8")
    with pytest.raises(AssertionError, match="wave25_b6b_handoff.json mismatch"):
        verify_committed_outputs(root=copy_root, custody_only=True)

    # Variant B: Simultaneous 11-leaf handoff + all 4 pinned-input tamper attack
    for rel in (
        "inputs/b1b_to_b2_handoff.json",
        "inputs/sl4z_bridge_ks74_4_04.json",
        "inputs/b1b_handoff_evaluated.json",
        "inputs/b2_design_gate.json",
    ):
        p = copy_root / rel
        p.write_text(p.read_text(encoding="utf-8").rstrip() + " \n", encoding="utf-8")
    with pytest.raises(AssertionError, match="Pinned input SHA mismatch"):
        verify_committed_outputs(root=copy_root, custody_only=True)


def _iter_leaf_paths_diff(a, b) -> list[tuple]:
    la = list(_iter_leaf_paths(a))
    lb = list(_iter_leaf_paths(b))
    return [pa for (pa, va), (_, vb) in zip(la, lb) if va != vb]


def test_xb6b_m2_coherent_tamper_rejected_custody_and_full(tmp_path: pathlib.Path) -> None:
    res_orig = run_b6b._strict_load(ROOT / "results" / "b6b_results.json")
    handoff_orig = run_b6b._strict_load(ROOT / "wave25_b6b_handoff.json")

    # 1. Coherent summary/chamber/handoff tamper (exact=25 across results, chamber, and handoff+SHA):
    #    passes compute_verdict_guarded hierarchy alone, MUST fail both custody_only and full modes.
    copy_a = tmp_path / "coherent_summary"
    shutil.copytree(ROOT, copy_a, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    res_a = copy.deepcopy(res_orig)
    res_a["summary_counts"]["exact_hkty_weak_gs_small_w0_count"] = 25
    res_a["summary_counts"]["opposite_sign_weak_gs_small_w0_count"] = 24
    res_a["summary_counts"]["ks74_04_alt_15cone_pass_count"] = 24
    res_a["chambers"]["KS_74_4_04_alt_15cone"]["exact_hkty_weak_gs_small_w0_count"] = 24
    res_a["chambers"]["KS_74_4_04_alt_15cone"]["opposite_sign_weak_gs_small_w0_count"] = 24
    res_a_path = copy_a / "results" / "b6b_results.json"
    res_a_path.write_text(json.dumps(res_a, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    handoff_a = copy.deepcopy(handoff_orig)
    handoff_a["headline"] = res_a["summary_counts"]
    handoff_a["pinned_outputs_sha256"]["b6b_results_json"] = hashlib.sha256(res_a_path.read_bytes()).hexdigest()
    (copy_a / "wave25_b6b_handoff.json").write_text(json.dumps(handoff_a, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    with pytest.raises(AssertionError, match="chamber aggregate mismatch|summary_counts mismatch"):
        verify_committed_outputs(root=copy_a, custody_only=True)
    with pytest.raises(AssertionError, match="chamber aggregate mismatch|summary_counts mismatch"):
        verify_committed_outputs(root=copy_a, custody_only=False)

    # 2. Full coherent record+chamber+summary+handoff forgery:
    #    passes custody_only internal recount, MUST fail full recomputation from pinned inputs.
    copy_b = tmp_path / "coherent_full"
    shutil.copytree(ROOT, copy_b, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    res_b = copy.deepcopy(res_orig)
    forged_rec = next(
        r
        for r in res_b["witness_records"]
        if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == 0
    )
    assert forged_rec["passes_2shell_weak_gs_small_w0"] is False
    forged_rec["passes_2shell_weak_gs_small_w0"] = True
    forged_rec["opposite_sign_2shell"] = True
    forged_rec["same_sign_2shell"] = False
    alt_recs = [r for r in res_b["witness_records"] if r["chamber_id"] == "KS_74_4_04_alt_15cone"]
    res_b["chambers"]["KS_74_4_04_alt_15cone"].update(run_b6b.compute_chamber_pfv_counts(alt_recs))
    res_b["summary_counts"] = run_b6b.compute_summary_counts(res_b["witness_records"], res_b["chambers"], 0, 0)
    res_b_path = copy_b / "results" / "b6b_results.json"
    res_b_path.write_text(json.dumps(res_b, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    lean_b = run_b6b._strict_load(copy_b / "results" / "lean_status.json")
    fig_b = run_b6b.inspect_figure_outputs(
        copy_b / "figures" / "b6b_torsion_free_hkty_gv.png",
        copy_b / "figures" / "b6b_torsion_free_hkty_gv.pdf",
    )
    handoff_b = run_b6b.build_expected_handoff(copy_b, res_b, lean_b, fig_b)
    (copy_b / "wave25_b6b_handoff.json").write_text(json.dumps(handoff_b, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    assert verify_committed_outputs(root=copy_b, custody_only=True)["exact_passes"] == 19
    with pytest.raises(AssertionError, match="Recomputed witness_records mismatch"):
        verify_committed_outputs(root=copy_b, custody_only=False)
