"""Tests for the post-verdict separation sensitivity (board #114).

Run:  PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_sensitivity.py
Four positive checks reproduce calcite's numbers. Two mutation tests each break
one ingredient and must leave calcite's band.
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sensitivity as s  # noqa: E402
import verify as v  # noqa: E402

mp.mp.dps = 40


def test_tails_match_calcite_quotes_at_four_separations():
    for r_s, quoted in s.SEPARATIONS:
        ok, info = s.check_force_quote(r_s, quoted)
        assert ok, (r_s, quoted, info)


def test_cut_radius_inside_calcite_band_and_matches_c11_at_52_um():
    for r_s in ("48.9", "49.6", "50.3"):
        ok, info = s.check_cut_in_band(r_s)
        assert ok, (r_s, info)
    cut52 = s.cut_radius_um("52")
    assert abs(cut52 - s.CUT_52) < mp.mpf("5e-5"), cut52


def test_cut_scales_linearly_with_separation():
    ratio_49 = s.cut_radius_um("49.6") / mp.mpf("49.6")
    ratio_52 = s.cut_radius_um("52") / mp.mpf("52")
    assert abs(ratio_49 - ratio_52) < mp.mpf("1e-20") * ratio_52


def test_run_writes_strict_json_with_all_checks_passing():
    res = s.run()
    assert res["all_checks_pass"] is True, res["checks"]
    with open(os.path.join(HERE, "sensitivity.json"), encoding="utf-8") as fh:
        def _reject(token):
            raise ValueError("non-RFC-8259 token: " + token)
        json.load(fh, parse_constant=_reject)


def test_mutation_dropping_force_x_term_leaves_calcite_band_at_49_6_um():
    def force_without_x(x):
        q = v.q_of(x)
        return q / (1 - q)
    ok, info = s.check_force_in_band("49.6", force_fn=force_without_x)
    assert not ok, info


def test_mutation_using_52_um_for_the_49_6_row_leaves_calcite_cut_band():
    ok, info = s.check_cut_in_band("49.6", cut_fn=lambda r: s.cut_radius_um(mp.mpf(52)))
    assert not ok, info
