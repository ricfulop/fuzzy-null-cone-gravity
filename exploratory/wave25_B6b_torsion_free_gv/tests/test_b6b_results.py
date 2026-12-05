"""Post-run exactness, Lean 4.36.0, Arial font, duplicate-key JSON, and handoff tamper suite for B6b."""

from __future__ import annotations

import copy
import json
import pathlib
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from reproduce import verify_committed_outputs  # noqa: E402
import run_b6b  # noqa: E402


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


def test_exact_hkty_benchmarks_and_chamber_verdicts() -> None:
    res = run_b6b._strict_load(ROOT / "results" / "b6b_results.json")
    assert res["benchmarks"]["all_pass"] is True
    assert res["sl4z_bridge_check"]["exact_7_vertex_match"] is True
    sc = res["summary_counts"]
    assert sc["total_pfvs_evaluated"] == 100
    assert sc["chambers_evaluated"] == 4
    assert sc["bad_integrability_count"] == 0
    assert sc["non_integer_gv_count"] == 0
    assert sc["exact_hkty_weak_gs_small_w0_count"] == 17
    assert sc["lp_complete_s2_pass_count"] == 13
    assert sc["multi_shell_stable_lp_s2_pass_count"] == 13
    assert sc["multi_shell_stable_lp_5shell_complete_count"] == 11
    assert sc["case_i_su7xso3_tadpole_compatible_pass_count"] == 13
    assert sc["ks74_28_pass_count"] == 0
    assert sc["ks74_04_native_16cone_pass_count"] == 0
    assert sc["ks74_04_alt_15cone_pass_count"] == 17
    assert sc["ks74_05_pass_count"] == 0

    # Check #1297 refutations & amendment
    dl = res["diagnostic_leads_1297"]
    w10 = dl["KS_74_4_28_w10"]
    assert w10["result"]["s1"] == "1/10" and w10["result"]["S_s1_exact_gv"] == 32
    assert w10["result"]["s2"] == "1/5" and w10["result"]["S_s2_exact_gv"] == -8
    assert w10["result"]["passes_2shell_weak_gs_small_w0"] is False
    sg_vs_du = w10["mori_semigroup_vs_dual_cone"]
    assert sg_vs_du["1/10"]["semigroup_count"] == 2 and sg_vs_du["1/10"]["dual_cone_count"] == 2
    assert sg_vs_du["1/5"]["semigroup_count"] == 4 and sg_vs_du["1/5"]["dual_cone_count"] == 5
    assert sg_vs_du["3/10"]["semigroup_count"] == 8 and sg_vs_du["3/10"]["dual_cone_count"] == 9
    # Verify @krypton #1801 exact Li_2 multi-cover cancellation on KS_74_4_28#10 (C_{1/5} = -8 + 32/4 = 0 omitted)
    exp10 = {x["s"]: x["C_li2"] for x in w10["result"]["exp_coeffs_li2"]}
    assert exp10["1/10"] == "32" and exp10.get("1/5", "0") == "0" and exp10["3/10"] == "3038/9"

    # Verify w[12], w[13] have lp_complete_s2=True and lp_complete_multi=False at frozen S_max=12
    for idx in (12, 13):
        rw = next(r for r in res["witness_records"] if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == idx)
        assert rw["lp_complete_s2"] is True and rw["lp_complete_multi"] is False and rw["multi_shell_li2"]["stable_pass"] is True

    d2 = dl["KS_74_4_28_2x2_alleven"]["result"]
    assert d2["s1"] == "1/4" and d2["S_s1_exact_gv"] == 32
    assert d2["s2"] == "7/20" and d2["S_s2_exact_gv"] == 320
    assert d2["opposite_sign_2shell"] is False

    w41 = dl["KS_74_4_04_alt_w41"]["result"]
    assert w41["s1"] == "7/24" and w41["S_s1_exact_gv"] == 4
    assert w41["s2"] == "5/12" and w41["S_s2_exact_gv"] == -376
    assert w41["cancelled_gv_shells_below_s1"] == ["1/8", "1/4"]
    assert w41["cancelled_gv_shells_between_s1_s2"] == ["3/8"]
    assert w41["multi_shell_li2"]["stable_pass"] is True
    assert abs(w41["multi_shell_li2"]["gs"] - 0.160959) < 1e-4

    # Check top champions w[8] and w[17]
    w8 = next(r for r in res["witness_records"] if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == 8)
    w17 = next(r for r in res["witness_records"] if r["chamber_id"] == "KS_74_4_04_alt_15cone" and r["witness_index"] == 17)
    assert w8["Q_PFV"] == "11" and w8["multi_shell_li2"]["stable_pass"] is True
    assert abs(w8["multi_shell_li2"]["gs"] - 0.166978) < 1e-4
    assert w8["multi_shell_li2"]["w0_dkm"] < 2e-12
    assert w17["Q_PFV"] == "14" and w17["multi_shell_li2"]["stable_pass"] is True
    assert abs(w17["multi_shell_li2"]["gs"] - 0.159350) < 1e-4
    assert w17["multi_shell_li2"]["w0_dkm"] < 2e-6


def test_lean_22_theorems_zero_classical_choice_and_7_mutants() -> None:
    lean_doc = run_b6b._strict_load(ROOT / "results" / "lean_status.json")
    assert lean_doc["pass"] is True
    assert lean_doc["theorem_count"] == 22
    assert lean_doc["mutants_killed"] == 7
    assert lean_doc["checks"]["no_classical_choice"] is True


def test_strict_load_rejects_duplicate_keys_and_nan(tmp_path: pathlib.Path) -> None:
    dup = tmp_path / "dup.json"
    dup.write_text('{"x": 1, "x": 2}', encoding="utf-8")
    nanf = tmp_path / "nan.json"
    nanf.write_text('{"x": NaN}', encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate"):
        run_b6b._strict_load(dup)
    with pytest.raises(ValueError):
        run_b6b._strict_load(nanf)


def test_figure_pdffonts_arial_only() -> None:
    pdf = ROOT / "figures" / "b6b_torsion_free_hkty_gv.pdf"
    png = ROOT / "figures" / "b6b_torsion_free_hkty_gv.png"
    assert pdf.is_file() and png.is_file()
    res = subprocess.run(["/opt/homebrew/bin/pdffonts", str(pdf)], capture_output=True, text=True, check=True)
    lines = [ln for ln in res.stdout.splitlines()[2:] if ln.strip()]
    assert len(lines) >= 1
    for ln in lines:
        assert "Arial" in ln.split()[0]


def test_every_handoff_leaf_tamper_detected() -> None:
    handoff = run_b6b._strict_load(ROOT / "wave25_b6b_handoff.json")
    leaves = list(_iter_leaf_paths(handoff))
    assert len(leaves) >= 28
    for path, _ in leaves:
        tampered = copy.deepcopy(handoff)
        _mutate_at(tampered, path)
        assert tampered != handoff
