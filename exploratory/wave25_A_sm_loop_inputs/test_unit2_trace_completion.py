"""Wave 25 Lane A, Unit 2, U2-T2b: tests for unit2_trace_completion.py.

The trace terms multiply tr(eps) and vanish for traceless modes, so the TT checks must reproduce the
port exactly, and zero trace coefficients must reproduce the port for every configuration. The Ward
checks use pure-gauge gravitons with xi.k2 != 0, which U2-T2 does not test, in the CM frame and in
two boosted frames. On shell the fermion and contact trace terms cancel as a pair.

Fit structure: e1.P is a Lorentz scalar. It is zero on every graviton configuration, so the graviton
identity alone gives only 2(cF - cC) + cG = 1. The photon configurations (e1 = k1, e1.P = s/2) fix
cF - cC = 0, and then the graviton identity fixes cG = 1. The fit uses both sets of configurations.

Scope: the photon Ward identity does not test cG, because the s-channel vanishes for e1 = k1. It
fixes only cF - cC. The common value cF = cC is free on shell, and the individual normalisation comes
from the Feynman rules in unit2_trace_completion.py.

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q -rs test_unit2_trace_completion.py
"""
import hashlib
import json
import math
import os

import mpmath as mp
import pytest

import unit2_hgamma_port as hp
import unit2_trace_completion as tc
from unit2_photon_control import METRIC, dot

HERE = os.path.dirname(os.path.abspath(__file__))
TOL = mp.mpf("1e-30")  # absolute; completed residuals are ~1e-47 at 50 digits
MUT_MIN = mp.mpf("1e-6")  # a broken coefficient must move a residual at least this far
RESULTS_NAME = "unit2_trace_completion_results.json"
SIDECAR_NAME = "unit2_trace_completion_results.sha256.json"
PINNED = {  # full SHA-256 at HEAD 9d555b3b, checked with shasum -a 256
    "unit2_hgamma_port.py": "5ad2e09c9ef1a11458642d47c6a7d13ffc04ef66fa7d7658b77ce7284175a422",
    "unit2_photon_control.py": "20ccbd6c31dc965623996ee510480f27e3e95e2468431b2dbfb65693a4d5e2a4",
    "unit2_ward_exact.py": "7e4b1bdb215284e8742f5a0771ba3adc06d27cad1bce02805b5e1fd4ac6225b6",
    "unit2_u2t3_gate_amendment_2026-12-04.json": "d93c1950b767198d7f9af206d6ee46b8b7c5811267b1f10432c47faadd100dda",
    "unit2_design_gate.json": "a554642a5cc1336ce7fe5c389618888a048fd7b311dd0ea07272a194663ea9e0",
}
NEW_FILES = ["unit2_trace_completion.py", "test_unit2_trace_completion.py", RESULTS_NAME, SIDECAR_NAME]
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally


def _sha256(name):
    with open(os.path.join(HERE, name), "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def _mp_list(v):
    return [mp.mpf(x) for x in v]


def _eta_low():
    return [[mp.mpf(METRIC[a]) if a == b else mp.mpf(0) for b in range(4)] for a in range(4)]


def _worst(configs, coeffs):
    worst = mp.mpf(0)
    for kin, e1, eps_up, m in configs:
        r = tc.ward_residual(tc.amplitude(kin, e1, eps_up, m, coeffs=coeffs), kin, m)
        worst = max(worst, tc.max_abs(r))
    return worst


def _gauge_configs_by_xi():
    """Graviton Ward configs grouped by gauge-vector index, so no test relies on loop order."""
    groups = {i: [] for i in range(len(tc.XI_NONTRANSVERSE))}
    for kin, m, lam in tc.frames():
        for e1_upper in (hp.EX, hp.EY):
            e1 = tc.boost_vec(lam, _mp_list(e1_upper))
            for i, xi in enumerate(tc.XI_NONTRANSVERSE):
                eps_up = hp.pure_gauge(kin["k2"], tc.boost_vec(lam, _mp_list(xi)))
                groups[i].append((kin, e1, eps_up, m))
    return groups


def _strict_loads(text):
    """Strict RFC 8259 reader for the records: no raw C0 controls except tab, LF and CR, no duplicate
    keys, no NaN or Infinity, no float literal that overflows to infinity, and no lone surrogates."""
    for ch in text:
        if ord(ch) < 0x20 and ch not in "\t\n\r":
            raise ValueError("raw control character %#04x" % ord(ch))

    def _no_dup_keys(pairs):
        keys = [k for k, _ in pairs]
        if len(keys) != len(set(keys)):
            raise ValueError("duplicate key")
        return dict(pairs)

    def _reject_constant(name):
        raise ValueError("non-RFC-8259 constant " + name)

    def _finite_float(token):
        value = float(token)
        if not math.isfinite(value):
            raise ValueError("float literal overflows: " + token)
        return value

    obj = json.loads(text, object_pairs_hook=_no_dup_keys, parse_constant=_reject_constant,
                     parse_float=_finite_float)
    _reject_lone_surrogates(obj)
    return obj


def _reject_lone_surrogates(obj):
    if isinstance(obj, dict):
        for key, value in obj.items():
            _reject_lone_surrogates(key)
            _reject_lone_surrogates(value)
    elif isinstance(obj, list):
        for value in obj:
            _reject_lone_surrogates(value)
    elif isinstance(obj, str) and any(0xD800 <= ord(ch) <= 0xDFFF for ch in obj):
        raise ValueError("lone surrogate in string")


def test_pinned_upstream_files_are_unchanged():
    for name, digest in PINNED.items():
        assert _sha256(name) == digest, name


def test_tt_modes_reproduce_the_port_exactly():
    tt = hp.graviton_tt_basis()
    for kin, m, lam in tc.frames():
        for e1_upper in (hp.EX, hp.EY):
            e1 = tc.boost_vec(lam, _mp_list(e1_upper))
            for mode in ("plus", "cross"):
                eps_up = tc.boost_tensor(lam, tt[mode])
                full = tc.amplitude(kin, e1, eps_up, m)
                port = hp.amplitude(kin, e1, eps_up, m)
                assert tc.max_abs(full - port) <= mp.mpf("1e-40")


def test_zero_trace_coefficients_reproduce_the_port_for_every_configuration():
    for kin, e1, eps_up, m in tc.graviton_ward_configs() + tc.photon_ward_configs():
        truncated = tc.amplitude(kin, e1, eps_up, m, coeffs=(0, 0, 0))
        port = hp.amplitude(kin, e1, eps_up, m)
        assert tc.max_abs(truncated - port) <= mp.mpf("1e-40")


def test_fermion_trace_vertex_formula():
    q = _mp_list([5, 1, 2, 3])
    m = mp.mpf(3)
    got = tc.graviton_vertex(_eta_low(), q, m, kappa=1, c=1)
    want = (-tc.I / 4) * (-3 * tc.slash(q) + 8 * m * tc.I4)
    assert tc.max_abs(got - want) <= mp.mpf("1e-40")


def test_port_hgg_bracket_is_nonzero_on_trace_mode_and_completed_vertex_annihilates_it():
    kin, m, _ = tc.frames()[0]  # CM frame of the first point; F_a.F_b = -s for these inputs
    k1, k2 = kin["k1"], kin["k2"]
    fa = hp.field_strength(k1, _mp_list(hp.EX))
    fb = hp.field_strength(hp.neg(hp.vadd(k1, k2)), _mp_list(hp.EX))
    eta = _eta_low()
    assert abs(tc.fa_dot_fb(fa, fb)) >= mp.mpf("1e-3")
    assert abs(hp.hgg_vertex(eta, fa, fb, 1) - tc.I * tc.fa_dot_fb(fa, fb)) <= mp.mpf("1e-40")
    assert abs(tc.hgg_vertex(eta, fa, fb, 1, c=1)) <= mp.mpf("1e-40")


def test_fermion_and_contact_trace_terms_cancel_on_shell():
    worst_sum, worst_single = tc.fermion_contact_cancellation(
        tc.graviton_ward_configs() + tc.photon_ward_configs()
    )
    assert worst_sum <= TOL
    assert worst_single >= mp.mpf("1e-3")


def test_cancellation_metric_is_moved_by_contact_or_fermion_doubling():
    # The cancellation headline is a control on its own: doubling either trace vertex must move it.
    worst_contact = mp.mpf(0)
    worst_fermion = mp.mpf(0)
    for kin, e1, eps_up, m in tc.graviton_ward_configs() + tc.photon_ward_configs():
        _, rf, rc, _ = tc.trace_columns(kin, e1, eps_up, m)
        worst_contact = max(worst_contact, tc.max_abs(rf + 2 * rc))
        worst_fermion = max(worst_fermion, tc.max_abs(2 * rf + rc))
    assert worst_contact >= MUT_MIN
    assert worst_fermion >= MUT_MIN


def test_graviton_ward_closes_for_nontransverse_gauge_modes():
    cfgs = tc.graviton_ward_configs()
    assert len(cfgs) == 2 * 3 * 2 * len(tc.XI_NONTRANSVERSE)
    for kin, _ in tc.points().values():
        for xi in tc.XI_NONTRANSVERSE:
            assert dot(xi, kin["k2"]) != 0
    assert _worst(cfgs, (1, 1, 1)) <= TOL


def test_truncated_port_fails_for_every_nontransverse_gauge_mode():
    for i, cfgs in _gauge_configs_by_xi().items():
        assert _worst(cfgs, (0, 0, 0)) >= MUT_MIN, tc.XI_NONTRANSVERSE[i]


def test_photon_ward_closes_for_all_graviton_modes():
    assert _worst(tc.photon_ward_configs(), (1, 1, 1)) <= TOL


def test_photon_ward_residual_is_moved_by_a_fermion_minus_contact_mismatch():
    cfgs = tc.photon_ward_configs()
    assert _worst(cfgs, (1, 0, 1)) >= MUT_MIN
    assert _worst(cfgs, (0, 1, 1)) >= MUT_MIN


def test_photon_identity_is_blind_to_cG_because_the_s_channel_vanishes_for_e1_equals_k1():
    for kin, e1, eps_up, m in tc.photon_ward_configs():
        eps_low = hp.lower2(eps_up)
        assert tc.max_abs(tc.s_channel(kin["k1"], kin["k2"], e1, eps_low, 1, 1)) <= TOL
    cfgs = tc.photon_ward_configs()
    assert _worst(cfgs, (1, 1, 0)) <= TOL
    assert _worst(cfgs, (1, 1, 2)) <= TOL


def test_e1_dot_P_is_zero_on_graviton_configs_and_nonzero_on_photon_configs():
    # e1.P is a Lorentz scalar: zero on every graviton configuration in every frame, s/2 on photon ones.
    for kin, e1, eps_up, m in tc.graviton_ward_configs():
        assert abs(dot(e1, hp.vadd(kin["k1"], kin["k2"]))) <= TOL
    for kin, e1, eps_up, m in tc.photon_ward_configs():
        assert abs(dot(e1, hp.vadd(kin["k1"], kin["k2"]))) >= mp.mpf("1")


def test_graviton_identity_alone_leaves_a_one_parameter_family():
    # rf = 2 rg on every graviton configuration, so the graviton identity fixes only 2d + cG = 1.
    # (cF, cC, cG) = (3/2, 1, 0) has d = 1/2 and 2d + cG = 1, so it closes the graviton identity,
    # while the photon identity, which fixes d, rejects it.
    for kin, e1, eps_up, m in tc.graviton_ward_configs():
        _, rf, _, rg = tc.trace_columns(kin, e1, eps_up, m)
        assert tc.max_abs(rf - 2 * rg) <= TOL
    assert _worst(tc.graviton_ward_configs(), (mp.mpf("1.5"), 1, 0)) <= TOL
    assert _worst(tc.photon_ward_configs(), (mp.mpf("1.5"), 1, 0)) >= MUT_MIN


def test_combined_fit_gives_zero_fermion_minus_contact_and_unit_hgg_coefficient():
    (d, cg), resid, cond = tc.solve_coefficients(tc.graviton_ward_configs() + tc.photon_ward_configs())
    assert abs(d) <= TOL
    assert abs(cg - 1) <= TOL
    assert resid <= TOL
    assert cond <= 1000


def test_fit_cG_halves_when_the_hgg_trace_term_is_doubled(monkeypatch):
    # The photon rows fix d = 0, the graviton rows then fix cG, and rg is linear in the hgg trace weight.
    # Doubling that weight must halve the fitted cG. This is the fit's own mutation control.
    orig = tc.hgg_vertex

    def doubled(eps_low, fa, fb, kappa=1, c=1):
        return orig(eps_low, fa, fb, kappa, 2 * c)

    monkeypatch.setattr(tc, "hgg_vertex", doubled)
    (d, cg), _, _ = tc.solve_coefficients(tc.graviton_ward_configs() + tc.photon_ward_configs())
    assert abs(d) <= TOL
    assert abs(cg - mp.mpf("0.5")) <= TOL


def test_fit_condition_is_lambda_max_over_lambda_min_not_trace_squared_over_det():
    # The reported cond(A^T A) is lambda_max / lambda_min = 54.5033967736... (replayed independently by
    # swift-vertex, #2370). The ratio trace^2 / det equals kappa + 2 + 1/kappa = 56.5217..., a different number.
    _, _, cond = tc.solve_coefficients(tc.graviton_ward_configs() + tc.photon_ward_configs())
    kappa = mp.mpf("54.503396773598")
    assert abs(cond - kappa) <= mp.mpf("1e-9")
    assert abs(cond - (kappa + 2 + 1 / kappa)) >= 1


def test_graviton_only_fit_is_refused_rather_than_roundoff_selected():
    # Pumice (#2439): graviton configs alone have rf = 2 rg, so AtA is rank-deficient and cond ~ 8e50 at 50
    # digits. The helper must refuse, not return a roundoff-selected (d, cG).
    with pytest.raises(ValueError):
        tc.solve_coefficients(tc.graviton_ward_configs())


def test_photon_only_fit_is_refused():
    # Photon configs alone have rg ~ 0 on every configuration (the s-channel vanishes for e1 = k1), so cG is
    # undetermined and the helper must refuse.
    with pytest.raises(ValueError):
        tc.solve_coefficients(tc.photon_ward_configs())


@pytest.mark.parametrize("coeffs", [(1, 1, 0), (1, 1, -1), (0, 1, 1), (1, 0, 1), (2, 1, 1)])
def test_each_mutated_trace_coefficient_is_caught(coeffs):
    assert _worst(tc.graviton_ward_configs(), coeffs) >= MUT_MIN


def test_common_fermion_contact_value_is_unconstrained_on_shell():
    # On shell the residual depends on cF and cC only through cF - cC, so a common value is free.
    assert _worst(tc.graviton_ward_configs(), (2, 2, 1)) <= TOL


def _exact_entry_row(kin, m, e1, eps_up):
    # (rF, rG, -r0) at the (0,0) entry, imaginary part. The fit system is rF d + rG cG = -r0.
    r0, rf, _, rg = tc.trace_columns(kin, e1, eps_up, m)
    return [rf[0, 0].imag, rg[0, 0].imag, -r0[0, 0].imag]


def test_exact_entry_rows_at_both_points_give_d_zero_and_cG_one():
    # Exact-row fixture (pumice, #2260) at xi = (1,0,0,0), rows for e = e_x, e = k1 and e = e_x + k1/5.
    # 'sym' (the archived point): (96,48,48), (360,0,0), (168,48,48).
    # 'gen' (the second U2-T2 point): (40,20,20), (400,0,0), (120,20,20).
    expected = {
        "sym": [(96, 48, 48), (360, 0, 0), (168, 48, 48)],
        "gen": [(40, 20, 20), (400, 0, 0), (120, 20, 20)],
    }
    points = tc.points()
    assert set(points) == set(expected)
    for key, (kin, m) in points.items():
        eps_up = hp.pure_gauge(kin["k2"], [mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0)])
        e_x = _mp_list(hp.EX)
        k1 = _mp_list(kin["k1"])
        e_s = [e_x[i] + k1[i] / 5 for i in range(4)]
        rows = [_exact_entry_row(kin, m, e, eps_up) for e in (e_x, k1, e_s)]
        for row, want in zip(rows, expected[key]):
            for got, w in zip(row, want):
                assert abs(got - w) <= TOL, key
        # The e_x row is parallel to (2, 1, 1): rF = 2 rG and -r0 = rG, with rG nonzero.
        ex = rows[0]
        assert abs(ex[0] - 2 * ex[1]) <= TOL, key
        assert abs(ex[2] - ex[1]) <= TOL, key
        assert abs(ex[1]) >= MUT_MIN, key
        # Cramer's rule on the e_x and e_x + k1/5 rows, then the solution must satisfy all three rows.
        a0, b0, c0 = rows[0]
        a1, b1, c1 = rows[2]
        det = a0 * b1 - b0 * a1
        assert abs(det) >= MUT_MIN, key
        d = (c0 * b1 - b0 * c1) / det
        cg = (a0 * c1 - c0 * a1) / det
        assert abs(d) <= TOL, key
        assert abs(cg - 1) <= TOL, key
        for row in rows:
            assert abs(row[0] * d + row[1] * cg - row[2]) <= TOL, key


def test_results_record_is_strict_json_and_matches_recomputation():
    with open(os.path.join(HERE, RESULTS_NAME), encoding="utf-8") as fh:
        text = fh.read()
    rec = _strict_loads(text)
    assert text == tc._canonical_text(rec)
    assert rec == tc.results()


def test_sha256_sidecar_matches_the_results_bytes_and_is_canonical():
    with open(os.path.join(HERE, RESULTS_NAME), "rb") as fh:
        data = fh.read()
    with open(os.path.join(HERE, SIDECAR_NAME), encoding="utf-8") as fh:
        text = fh.read()
    rec = _strict_loads(text)
    assert text == tc._canonical_text(rec)
    assert rec == {
        "bytes": len(data),
        "file": RESULTS_NAME,
        "schema": "wave25-A-sha256/1",
        "sha256": hashlib.sha256(data).hexdigest(),
    }


def test_strict_loads_refuses_overflow_surrogates_controls_and_duplicates():
    for bad in ('{"a": 1e999}', '{"a": -1e999}', '{"\\ud800": 1}', '{"a": "\\udc00"}',
                '{"a": 1}\x00', '{"a":\x0b1}', '{"a": 1, "a": 2}', '{"a": NaN}'):
        with pytest.raises(ValueError):
            _strict_loads(bad)
    assert _strict_loads('{"a": "\\ud83d\\ude00", "b": 1.5}') == {"a": "\U0001f600", "b": 1.5}


def test_empty_fit_is_refused_with_a_value_error():
    with pytest.raises(ValueError, match="no configurations"):
        tc.solve_coefficients([])


def test_fit_refuses_when_the_on_shell_contact_identity_fails(monkeypatch):
    # The fit uses d = cF - cC alone, which needs rc = -rf on shell. Doubling the contact column breaks
    # that identity, so the helper must refuse on its on-shell check rather than fit a wrong model.
    orig = tc.trace_columns

    def doubled_contact(kin, e1, eps_up, m):
        r0, rf, rc, rg = orig(kin, e1, eps_up, m)
        return r0, rf, 2 * rc, rg

    monkeypatch.setattr(tc, "trace_columns", doubled_contact)
    with pytest.raises(ValueError, match="on-shell"):
        tc.solve_coefficients(tc.graviton_ward_configs()[:4] + tc.photon_ward_configs()[:4])


def test_reference_k2_is_the_kinematic_k2_at_both_points():
    for key, (kin, _) in tc.points().items():
        assert [kin["k2"][i] for i in range(4)] == [mp.mpf(v) for v in tc.K2_REF], key


def test_xi_k2_values_are_the_minkowski_products_with_the_kinematic_k2():
    for key, (kin, _) in tc.points().items():
        want = [dot(x, kin["k2"]) for x in tc.XI_NONTRANSVERSE]
        got = [mp.mpf(dot(x, tc.K2_REF)) for x in tc.XI_NONTRANSVERSE]
        assert got == want, key
    assert [str(dot(x, tc.K2_REF)) for x in tc.XI_NONTRANSVERSE] == ["5", "5", "5", "5", "5", "20"]


def test_banned_token_absent_case_insensitively_from_new_files_and_names():
    needle = BANNED.encode("ascii")
    for name in NEW_FILES:
        assert BANNED not in name.lower(), name
        with open(os.path.join(HERE, name), "rb") as fh:
            assert needle not in fh.read().lower(), name
