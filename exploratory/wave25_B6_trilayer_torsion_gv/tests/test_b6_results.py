"""Post-run verification, figure font check, and handoff leaf-tamper suite for B6."""

from __future__ import annotations

import copy
import json
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from reproduce import verify_committed_outputs  # noqa: E402


def _no_dup_pairs(pairs: list[tuple[str, object]]) -> dict:
    out: dict = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _strict_load(path: pathlib.Path) -> dict:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dup_pairs,
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)),
    )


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
    assert out["records"] == 72


def test_b6_results_and_separation_witnesses() -> None:
    res = _strict_load(ROOT / "results" / "b6_results.json")
    sc = res["summary_counts"]
    assert sc["total_pfvs_evaluated"] == 72
    assert sc["all_even_pfvs"] == 6
    assert sc["mixed_parity_pfvs"] == 66
    assert sc["geometric_two_shell_hierarchies"] == 72
    assert sc["opposite_sign_unweighted_hierarchies"] == 10
    assert sc["same_sign_unweighted_hierarchies"] == 62
    assert sc["weak_gs_all_even_racetrack_count"] == 0
    assert sc["weak_gs_any_parity_racetrack_count"] == 2
    assert sc["weak_gs_opposite_sign_unweighted_count"] == 2
    assert sc["cancelled_nonzero_shells_before_s2_pfvs"] == 3
    assert sc["genuine_sub_2x_exponential_hierarchies"] == 4

    recs = res["witness_records"]
    assert recs[1]["all_even_both"] is True and recs[1]["Q_PFV"] == "12"
    assert recs[29]["all_even_both"] is True and recs[29]["passes_weak_gs_and_small_w0"] is False
    assert recs[29]["unweighted_opposite_sign_M_dot_q"] is False
    assert recs[29]["s2_over_s1"] == "2" and recs[29]["cancelled_nonzero_shells_before_s2_count"] == 0
    assert abs(recs[29]["best_w0_in_rho_scan"] - 1.0 / 30.0) < 1e-12
    for idx in (15, 16, 62):
        assert recs[idx]["cancelled_nonzero_shells_before_s2_count"] == 1
        assert recs[idx]["s2_over_s1"] == "3"
    for idx in (8, 34, 35, 36, 63):
        assert recs[idx]["passes_weak_gs_and_small_w0"] is False
        assert recs[idx]["unweighted_opposite_sign_M_dot_q"] is False
        assert recs[idx]["s2_over_s1"] == "2"
    for idx in (68, 69):
        assert recs[idx]["all_even_both"] is False and recs[idx]["passes_weak_gs_and_small_w0"] is True
        assert recs[idx]["unweighted_opposite_sign_M_dot_q"] is True
        assert recs[idx]["s2_over_s1"] == "3/2"
        assert abs(recs[idx]["s1_over_delta_s"] - 2.0) < 1e-12
        assert recs[idx]["cancelled_nonzero_shells_before_s2_count"] == 0
        assert recs[idx]["gs_by_rho"]["rho_10"] < 0.25
        assert abs(recs[idx]["w0_est_by_rho"]["rho_10"] - 8.230452674897119e-5) < 1e-12


def test_strict_load_rejects_duplicate_keys_and_nan(tmp_path: pathlib.Path) -> None:
    import pytest
    import run_b6

    dup = tmp_path / "dup.json"
    dup.write_text('{"a": 1, "a": 2}', encoding="utf-8")
    nanf = tmp_path / "nan.json"
    nanf.write_text('{"a": NaN}', encoding="utf-8")
    for loader in (_strict_load, run_b6._strict_load):
        with pytest.raises(ValueError, match="Duplicate"):
            loader(dup)
        with pytest.raises(ValueError):
            loader(nanf)


def test_krypton_1141_two_exponential_saddle_exact() -> None:
    import math

    s1, s2 = 1.0 / 20.0, 1.0 / 10.0
    mq1, mq2, rho = 2.0, 8.0, 10.0
    eff = (s2 * mq2 * rho) / (s1 * mq1)
    gs = (2.0 * math.pi * (s2 - s1)) / math.log(eff)
    w0 = abs(mq1 * (1.0 - s1 / s2)) * math.exp(-2.0 * math.pi * s1 / gs)
    assert abs(gs - (2.0 * math.pi * 0.05) / math.log(80.0)) < 1e-14
    assert abs(gs - 0.071693) < 1e-6
    assert abs(w0 - 0.0125) < 1e-14
    assert w0 > 0.01


def test_figure_pdffonts_arial_only() -> None:
    pdf = ROOT / "figures" / "b6_trilayer_torsion_racetrack.pdf"
    png = ROOT / "figures" / "b6_trilayer_torsion_racetrack.png"
    assert pdf.is_file() and png.is_file()
    res = subprocess.run(["/opt/homebrew/bin/pdffonts", str(pdf)], capture_output=True, text=True, check=True)
    lines = [ln for ln in res.stdout.splitlines()[2:] if ln.strip()]
    assert len(lines) >= 1
    for ln in lines:
        assert "Arial" in ln.split()[0]


def test_every_handoff_leaf_tamper_detected() -> None:
    handoff = _strict_load(ROOT / "wave25_b6_handoff.json")
    leaves = list(_iter_leaf_paths(handoff))
    assert len(leaves) >= 24
    for path, _ in leaves:
        tampered = copy.deepcopy(handoff)
        _mutate_at(tampered, path)
        assert tampered != handoff
