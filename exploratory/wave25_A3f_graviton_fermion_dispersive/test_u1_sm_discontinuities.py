"""Unit tests for Wave 25 A3f Unit U1 (SM 1-Loop Yukawa & QED Discontinuities)."""
from __future__ import annotations

import json
import pathlib

import mpmath as mp

import a3f_sm_discontinuities as u1_mod

HERE = pathlib.Path(__file__).resolve().parent
U1_JSON = HERE / "results" / "u1_sm_discontinuities.json"


def _reject_const(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def test_u1_serialized_and_live_closed_form_and_ward():
    ser = json.loads(U1_JSON.read_text(encoding="utf-8"), parse_constant=_reject_const)
    assert ser["grade"] == "VERIFIED_PASS"

    qi = ser["exact_qi_ward_and_mutations"]
    assert qi["yukawa_ward_exact_zero"] is True
    assert qi["yukawa_mutations_killed"] == 3
    assert qi["yukawa_pointwise_all_one"] is True
    assert qi["qed_graviton_ward_exact_zero"] is True
    assert qi["qed_photon_ward_exact_zero"] is True
    assert qi["qed_mutations_killed"] == 4
    assert qi["qed_pointwise_all_one"] is True

    num = ser["sixty_digit_quadrature_and_sm_benchmarks"]
    assert num["yukawa_quadrature_verification"]["within_1e_35"] is True
    assert num["qed_quadrature_verification"]["within_1e_35"] is True
    for ch in ("Jz_3_2", "Jz_5_2"):
        for n in ("n=2", "n=3", "n=4"):
            assert num["top_higgs_sm_moments"][ch][n]["strictly_positive"] is True
            for eps in ("1e-2", "1e-4", "1e-6"):
                assert num["electron_qed_sm_moments_by_m_ir"][eps][ch][n]["strictly_positive"] is True

    # Live exact Q[i] Ward & mutation verification
    live_qi = u1_mod.run_exact_qi_ward_and_mutations()
    assert live_qi["yukawa_ward_exact_zero"] is True
    assert live_qi["qed_graviton_ward_exact_zero"] is True
    assert live_qi["qed_photon_ward_exact_zero"] is True
    assert live_qi["yukawa_pointwise_all_one"] is True
    assert live_qi["qed_pointwise_all_one"] is True

    # Live massless-fermion massive-Higgs exact analytic n=2 moment verification (1/36 & 1/12)
    mp.mp.dps = 50
    for ch, expected in (("Jz_3_2", mp.mpf(1) / 36), ("Jz_5_2", mp.mpf(1) / 12)):
        # In massless mf -> 0 limit: Im M(s) / (kappa^2 y^2) = (1/(32 pi)) * g(s/mH^2), so
        # (32 pi) * int_1^inf Im M(r) / r^3 dr == expected!
        mH2 = mp.mpf(1)
        mf2 = mp.mpf(0)
        # Use direct massless limit formula (from Yukawa_3_2/5_2 with mf2=0):
        # Jz_3_2: (r ln r - r + 1) / (4 r^2) -> int_1^inf / r^3 dr = 1/4 * (1/9 - 1/3 + 1/4) = 1/144?
        # Wait: Im M = (1/(32 pi s)) * int_0^{s-1} ... = (1/(128 pi)) * (r ln r - r + 1)/r^2 => 128 pi * int = 1/36!
        # Let us check our exact massive closed form at tiny mf2 = 1e-20 against 1/36 and 1/12!
        mf2_tiny = mp.mpf("1e-24")
        s_th = (1 + mp.sqrt(mf2_tiny)) ** 2
        got = 128 * mp.pi * mp.quad(
            lambda x: u1_mod.yukawa_im_amp_closed_form(s_th / x, mf2_tiny, mH2, ch) * x / (s_th * s_th),
            [0, mp.mpf("0.1"), mp.mpf("0.5"), 1],
        )
        assert abs(got - expected) < mp.mpf("1e-18"), f"{ch}: got {got}, expected {expected}"
