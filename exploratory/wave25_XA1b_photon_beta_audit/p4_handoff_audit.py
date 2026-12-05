"""Probe P4: Exhaustive rational audit of @photon's results/beta_g2_handoff.json against
our from-scratch P2 (Vassilevich a_6 + physical sign anchors) and P3 (exact rational
(-,+,+,+) tree Feynman amplitude map), primary literature (HMRV 2203.08164v2 Eqs. 3.60-3.61
& Table 3, Cheung-Remmen 1407.7865v4 Eq. 3.8, Alberte et al. 2012.05798v1 Eqs. 2.4-2.7,
BDS08 0812.4849 Eq. 1.6), and @lumen A4b (results/m1_results.json).

Proves algebraically that NO simultaneous (M/m, alpha_HMRV/alpha_true) rescaling reconciles
HMRV's printed (g_hat_2, f_hat_2, g'_hat_2) with HMRV's printed beta_hat, AND proves the
mostly-plus (-,+,+,+) MTW signature-sign flip affecting both HMRV Eqs. (3.60)-(3.61)
(true ratio -1/2, not +1/2) and beta_g2_handoff.json.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Fr
import json
import pathlib
import time

import sympy as sp

from verdict import grade_p4_handoff

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = AUDIT_DIR / "results"
OUT_JSON = RESULTS_DIR / "p4_handoff.json"
DEFAULT_SCRATCH_ROOT = pathlib.Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")


def _reject_const(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def load_strict_json(path: pathlib.Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)
    assert isinstance(data, dict)
    return data


def prove_rescaling_impossibility() -> dict[str, object]:
    """Symbolic proof that no (r = M/m > 0, lam = alpha_HMRV/alpha_true > 0) reconciles
    HMRV Eqs. (3.60)-(3.61) (g_hat_2, f_hat_2, g'_hat_2) with HMRV's printed beta_hat.

    Let x = r^2 / lam > 0 (so lam / r^2 = 1/x and lam^2 / r^4 = 1/x^2).
      - g_2 matching:   1/x^2 = g2_true / g2_hat_hmrv   => x^2 = 16 => x = 4  (both QED & sQED)
      - f_2 matching:   1/x^2 = f2_true / f2_hat_hmrv   => x^2 = 16 => x = 4  (both QED & sQED)
      - g'_2 matching:  1/x   = g2p_true / g2p_hat_hmrv => x   = 4           (both QED & sQED)
      - |beta| matching: 1/x  = |beta_true| / |beta_hat_hmrv| => x = 2       (both QED & sQED)
      - signed (-,+,+,+) beta matching: 1/x = beta_true / beta_hat_hmrv => x = -2 (impossible for x > 0!)
    """
    r, lam = sp.symbols("r lam", positive=True)
    x = r ** 2 / lam

    # QED (Dirac) ratios
    eq_g2_qed = sp.Eq(lam ** 2 / r ** 4, sp.Rational(11, 45) / sp.Rational(176, 45))
    eq_f2_qed = sp.Eq(lam ** 2 / r ** 4, sp.Rational(-1, 15) / sp.Rational(-16, 15))
    eq_g2p_qed = sp.Eq(lam / r ** 2, sp.Rational(-11, 90) / sp.Rational(-22, 45))
    eq_beta_abs_qed = sp.Eq(lam / r ** 2, sp.Rational(1, 360) / sp.Rational(1, 180))
    eq_beta_signed_mp_qed = sp.Eq(lam / r ** 2, sp.Rational(1, 360) / sp.Rational(-1, 180))

    # sQED (complex scalar) ratios
    eq_g2_sqed = sp.Eq(lam ** 2 / r ** 4, sp.Rational(2, 45) / sp.Rational(32, 45))
    eq_f2_sqed = sp.Eq(lam ** 2 / r ** 4, sp.Rational(1, 30) / sp.Rational(8, 15))
    eq_g2p_sqed = sp.Eq(lam / r ** 2, sp.Rational(-1, 45) / sp.Rational(-4, 45))
    eq_beta_abs_sqed = sp.Eq(lam / r ** 2, sp.Rational(1, 720) / sp.Rational(1, 360))
    eq_beta_signed_mp_sqed = sp.Eq(lam / r ** 2, sp.Rational(-1, 720) / sp.Rational(1, 360))

    # Solve for x = r^2 / lam > 0
    xs = sp.Symbol("x", positive=True)
    x_from_g2_qed = sp.solve(eq_g2_qed.subs(r ** 2, xs * lam), xs)
    x_from_f2_qed = sp.solve(eq_f2_qed.subs(r ** 2, xs * lam), xs)
    x_from_g2p_qed = sp.solve(eq_g2p_qed.subs(r ** 2, xs * lam), xs)
    x_from_beta_abs_qed = sp.solve(eq_beta_abs_qed.subs(r ** 2, xs * lam), xs)
    x_from_beta_signed_qed = sp.solve(eq_beta_signed_mp_qed.subs(r ** 2, xs * lam), xs)

    x_from_g2_sqed = sp.solve(eq_g2_sqed.subs(r ** 2, xs * lam), xs)
    x_from_f2_sqed = sp.solve(eq_f2_sqed.subs(r ** 2, xs * lam), xs)
    x_from_g2p_sqed = sp.solve(eq_g2p_sqed.subs(r ** 2, xs * lam), xs)
    x_from_beta_abs_sqed = sp.solve(eq_beta_abs_sqed.subs(r ** 2, xs * lam), xs)
    x_from_beta_signed_sqed = sp.solve(eq_beta_signed_mp_sqed.subs(r ** 2, xs * lam), xs)

    # Joint system (g2 AND |beta|) has empty solution set over positive reals
    joint_qed = sp.solve([eq_g2_qed, eq_beta_abs_qed], [r, lam], dict=True)
    joint_sqed = sp.solve([eq_g2_sqed, eq_beta_abs_sqed], [r, lam], dict=True)

    # Also check: even in terms of x^2, (x_beta)^2 = 4 != 16 = x_g2^2 (ratio 1/4, factor 2 in x)
    impossibility_ok = (
        x_from_g2_qed == [4]
        and x_from_f2_qed == [4]
        and x_from_g2p_qed == [4]
        and x_from_beta_abs_qed == [2]
        and x_from_beta_signed_qed == []
        and x_from_g2_sqed == [4]
        and x_from_f2_sqed == [4]
        and x_from_g2p_sqed == [4]
        and x_from_beta_abs_sqed == [2]
        and x_from_beta_signed_sqed == []
        and joint_qed == []
        and joint_sqed == []
    )
    return {
        "x_definition": "x = (M/m)^2 / (alpha_HMRV / alpha_true) > 0",
        "qed_required_x": {
            "g2": [str(v) for v in x_from_g2_qed],
            "f2": [str(v) for v in x_from_f2_qed],
            "g2_prime": [str(v) for v in x_from_g2p_qed],
            "abs_beta": [str(v) for v in x_from_beta_abs_qed],
            "signed_mostly_plus_beta": [str(v) for v in x_from_beta_signed_qed],
        },
        "sqed_required_x": {
            "g2": [str(v) for v in x_from_g2_sqed],
            "f2": [str(v) for v in x_from_f2_sqed],
            "g2_prime": [str(v) for v in x_from_g2p_sqed],
            "abs_beta": [str(v) for v in x_from_beta_abs_sqed],
            "signed_mostly_plus_beta": [str(v) for v in x_from_beta_signed_sqed],
        },
        "joint_positive_real_solutions_qed": len(joint_qed),
        "joint_positive_real_solutions_sqed": len(joint_sqed),
        "impossibility_proved": impossibility_ok,
    }


def run_p4(scratch_root: pathlib.Path = DEFAULT_SCRATCH_ROOT) -> dict[str, object]:
    t0 = time.monotonic()

    photon_handoff_path = scratch_root / "wave25-laneA-hgamma-dispersive-2026-12-04" / "results" / "beta_g2_handoff.json"
    lumen_m1_path = scratch_root / "wave25-A4b-sm-matching-enclosure-2026-12-04" / "results" / "m1_results.json"
    p2_path = RESULTS_DIR / "p2_heat_kernel.json"
    p3_path = RESULTS_DIR / "p3_beta_map.json"

    photon_h = load_strict_json(photon_handoff_path)
    p2 = load_strict_json(p2_path)
    p3 = load_strict_json(p3_path)

    # From-scratch P2 values (units alpha/(pi m^2))
    p2_beta_eucl = {
        "dirac": Fr(p2["a6_vassilevich_derivation"]["dirac_euclidean_mtw"]["Q_MTW"]),
        "complex_scalar": Fr(p2["a6_vassilevich_derivation"]["scalar_minimal_euclidean_mtw"]["Q_MTW"]),
    }
    p2_beta_mp = {
        "dirac": Fr(p2["a6_vassilevich_derivation"]["dirac_lorentzian_mostly_plus_mtw"]["Q_MTW"]),
        "complex_scalar": Fr(p2["a6_vassilevich_derivation"]["scalar_minimal_lorentzian_mostly_plus_mtw"]["Q_MTW"]),
    }

    # Exact Euler-Heisenberg (1-loop QED / sQED) -> HMRV g2 = 8(a1+a2), f2 = 8(a1-a2)
    eh_exact = {
        "dirac": {
            "alpha1": Fr(1, 90),
            "alpha2": Fr(7, 360),
            "g2": 8 * (Fr(1, 90) + Fr(7, 360)),       # 11/45
            "f2": 8 * (Fr(1, 90) - Fr(7, 360)),       # -1/15
            "hmrv_printed_betahat_pi": Fr(-1, 180),
        },
        "complex_scalar": {
            "alpha1": Fr(7, 1440),
            "alpha2": Fr(1, 1440),
            "g2": 8 * (Fr(7, 1440) + Fr(1, 1440)),    # 2/45
            "f2": 8 * (Fr(7, 1440) - Fr(1, 1440)),    # 1/30
            "hmrv_printed_betahat_pi": Fr(1, 360),
        },
    }

    species_audit: dict[str, dict[str, object]] = {}
    all_magnitudes_and_eh_exact = True
    all_mp_signs_match_handoff = True

    for sp_name in ("dirac", "complex_scalar"):
        entry = photon_h["species"][sp_name]
        eh = eh_exact[sp_name]
        beta_eucl = p2_beta_eucl[sp_name]
        beta_mp = p2_beta_mp[sp_name]

        h_g2 = Fr(entry["g2_alpha2_over_m4"])
        h_f2 = Fr(entry["f2_alpha2_over_m4"])
        h_beta = Fr(entry["beta_alpha_over_pi_m2"])
        h_bhat_2m = Fr(entry["betahat_times_pi_at_M_eq_2m"])
        h_bhat_m = Fr(entry["betahat_times_pi_at_M_eq_m"])
        h_hmrv_printed = Fr(entry["hmrv_printed_betahat_times_pi_at_M_eq_2m"])
        h_ratio = Fr(entry["hmrv_over_derived"])

        g2_ok = (h_g2 == eh["g2"])
        f2_ok = (h_f2 == eh["f2"])
        beta_abs_ok = (abs(h_beta) == abs(beta_mp))
        bhat_2m_scaling_ok = (h_bhat_2m == 4 * h_beta)
        bhat_m_scaling_ok = (h_bhat_m == h_beta)
        hmrv_trans_ok = (h_hmrv_printed == eh["hmrv_printed_betahat_pi"])
        matches_euclidean_or_mostly_minus_sign = (h_beta == beta_eucl)
        matches_hmrv_mostly_plus_sign = (h_beta == beta_mp)
        hmrv_over_true_mp_signed = h_hmrv_printed / (4 * beta_mp)
        hmrv_over_handoff_signed = h_hmrv_printed / h_bhat_2m

        if not (g2_ok and f2_ok and beta_abs_ok and bhat_2m_scaling_ok and bhat_m_scaling_ok and hmrv_trans_ok and h_ratio == hmrv_over_handoff_signed):
            all_magnitudes_and_eh_exact = False
        if not matches_hmrv_mostly_plus_sign:
            all_mp_signs_match_handoff = False

        species_audit[sp_name] = {
            "handoff_g2": str(h_g2),
            "derived_g2": str(eh["g2"]),
            "g2_exact": g2_ok,
            "handoff_f2": str(h_f2),
            "derived_f2": str(eh["f2"]),
            "f2_exact": f2_ok,
            "handoff_beta": str(h_beta),
            "derived_beta_euclidean_or_mostly_minus": str(beta_eucl),
            "derived_beta_hmrv_mostly_plus_mtw": str(beta_mp),
            "beta_magnitude_exact": beta_abs_ok,
            "matches_euclidean_or_mostly_minus_sign": matches_euclidean_or_mostly_minus_sign,
            "matches_hmrv_mostly_plus_mtw_sign": matches_hmrv_mostly_plus_sign,
            "handoff_betahat_pi_M_eq_2m": str(h_bhat_2m),
            "derived_mostly_plus_betahat_pi_M_eq_2m": str(4 * beta_mp),
            "hmrv_printed_betahat_pi": str(h_hmrv_printed),
            "hmrv_over_handoff_ratio": str(hmrv_over_handoff_signed),
            "hmrv_over_true_mostly_plus_mtw_ratio": str(hmrv_over_true_mp_signed),
        }

    # Dirac:scalar relative sign check (invariant across conventions!)
    handoff_ds_ratio = Fr(photon_h["species"]["dirac"]["beta_alpha_over_pi_m2"]) / Fr(
        photon_h["species"]["complex_scalar"]["beta_alpha_over_pi_m2"]
    )
    derived_ds_ratio = p2_beta_mp["dirac"] / p2_beta_mp["complex_scalar"]
    dirac_scalar_ratio_exact = (handoff_ds_ratio == derived_ds_ratio == Fr(-2))

    # Cross-check against @lumen A4b m1_results.json (if present in scratch mirror)
    lumen_check: dict[str, object] = {"available": lumen_m1_path.is_file()}
    if lumen_m1_path.is_file():
        lm1 = load_strict_json(lumen_m1_path)
        l_dirac = Fr(lm1["drummond_hathrell_a6"]["species"]["dirac_spinor"]["beta_Lag_over_alpha_pi_m2"])
        l_scalar = Fr(lm1["drummond_hathrell_a6"]["species"]["complex_scalar"]["beta_Lag_over_alpha_pi_m2"])
        l_w = Fr(lm1["drummond_hathrell_a6"]["species"]["w_boson"]["beta_Lag_over_alpha_pi_m2"])
        lumen_check.update({
            "lumen_dirac_beta": str(l_dirac),
            "lumen_scalar_beta": str(l_scalar),
            "lumen_w_beta": str(l_w),
            "lumen_matches_photon_mostly_minus_signs": (
                l_dirac == Fr(photon_h["species"]["dirac"]["beta_alpha_over_pi_m2"])
                and l_scalar == Fr(photon_h["species"]["complex_scalar"]["beta_alpha_over_pi_m2"])
            ),
            "lumen_matches_hmrv_mostly_plus_mtw_signs": (
                l_dirac == p2_beta_mp["dirac"] and l_scalar == p2_beta_mp["complex_scalar"]
            ),
            "note": (
                "@lumen A4b m1_results.json agrees with @photon on all magnitudes, M=2m factor-2 flag, "
                "and Dirac:scalar ratio -2, and also uses the mostly-minus/Euclidean sign convention "
                "(-1/360, +1/720, +1/240) while checking |h| in modulus only. In HMRV (-,+,+,+) MTW "
                "action Eq. (1.1), the corresponding signs are (+1/360, -1/720, -1/240)."
            ),
        })

    # Check post-audit Erratum E1 / beta_g2_handoff_v2.json closure (if present in @photon's mirror)
    v2_path = scratch_root / "wave25-laneA-hgamma-dispersive-2026-12-04" / "results" / "beta_g2_handoff_v2.json"
    erratum_e1_v2_check: dict[str, object] = {"available": v2_path.is_file()}
    if v2_path.is_file():
        import hashlib
        v2 = load_strict_json(v2_path)
        v2_sha = hashlib.sha256(v2_path.read_bytes()).hexdigest()
        v2_d = v2["species"]["dirac"]
        v2_s = v2["species"]["complex_scalar"]
        v2_exact_mp = (
            Fr(v2_d["beta_alpha_over_pi_m2"]) == p2_beta_mp["dirac"]
            and Fr(v2_d["betahat_times_pi_at_M_eq_2m"]) == 4 * p2_beta_mp["dirac"]
            and Fr(v2_d["betahat_times_pi_at_M_eq_m"]) == p2_beta_mp["dirac"]
            and Fr(v2_d["g2_alpha2_over_m4"]) == eh_exact["dirac"]["g2"]
            and Fr(v2_d["f2_alpha2_over_m4"]) == eh_exact["dirac"]["f2"]
            and Fr(v2_s["beta_alpha_over_pi_m2"]) == p2_beta_mp["complex_scalar"]
            and Fr(v2_s["betahat_times_pi_at_M_eq_2m"]) == 4 * p2_beta_mp["complex_scalar"]
            and Fr(v2_s["betahat_times_pi_at_M_eq_m"]) == p2_beta_mp["complex_scalar"]
            and Fr(v2_s["g2_alpha2_over_m4"]) == eh_exact["complex_scalar"]["g2"]
            and Fr(v2_s["f2_alpha2_over_m4"]) == eh_exact["complex_scalar"]["f2"]
            and v2.get("supersedes", {}).get("sha256")
            == "ad2fd3d418e1ca30fafe95c44d0b53a6cb462d9bf4df4f86a9859a6a852caafc"
        )
        erratum_e1_v2_check.update({
            "sha256": v2_sha,
            "schema": v2.get("schema"),
            "dirac_beta": v2_d["beta_alpha_over_pi_m2"],
            "complex_scalar_beta": v2_s["beta_alpha_over_pi_m2"],
            "dirac_betahat_pi_M_eq_2m": v2_d["betahat_times_pi_at_M_eq_2m"],
            "complex_scalar_betahat_pi_M_eq_2m": v2_s["betahat_times_pi_at_M_eq_2m"],
            "major_sign_01_closed_in_v2": v2_exact_mp,
        })

    # Literature table cross-check (all in alpha/(pi m^2))
    lit_table = {
        "CR14_1407_7865_eq38_mostly_minus_MTW": {"dirac": "-1/360", "complex_scalar": "1/720"},
        "Shore_gr_qc_0304059_eq39_mostly_minus_MTW": {"dirac": "-1/360"},
        "BDS08_0812_4849_eq16_mostly_plus_MTW": {"dirac": "1/360"},
        "AdRJT_2012_05798_eq24_25_mostly_plus_MTW": {"dirac": "1/360", "complex_scalar": "-1/720"},
        "P2_Vassilevich_derived_mostly_plus_MTW": {
            "dirac": str(p2_beta_mp["dirac"]),
            "complex_scalar": str(p2_beta_mp["complex_scalar"]),
        },
        "HMRV_2203_08164_eq360_361_printed_at_M_eq_2m_converted_to_m": {
            "dirac": str(Fr(-1, 180) / 4),     # -1/720
            "complex_scalar": str(Fr(1, 360) / 4),  # +1/1440
        },
        "photon_beta_g2_handoff_v1_labeled_HMRV": {
            "dirac": photon_h["species"]["dirac"]["beta_alpha_over_pi_m2"],
            "complex_scalar": photon_h["species"]["complex_scalar"]["beta_alpha_over_pi_m2"],
        },
    }

    impossibility = prove_rescaling_impossibility()

    # Cross-source consistency checks whether beta_g2_handoff.json matches HMRV's own (-,+,+,+) MTW sign
    # (anchored by P2 RN Eq. 1.10, Schwarzschild radial speed, HMRV g'_2, 2012.05798 Eqs. 2.4-2.5, and P3 signed h=+beta(s^2+t^2+u^2)).
    cross_source_consistent = (
        all_mp_signs_match_handoff
        and dirac_scalar_ratio_exact
        and bool(p3["signed_phase_check_ok"])
    )
    findings = [
        {
            "id": "MAJOR-SIGN-01",
            "severity": "MAJOR",
            "summary": (
                "Signature-sign flip on beta in HMRV mostly-plus (-,+,+,+) MTW convention: "
                "beta_g2_handoff.json declares HMRV 2203.08164 conventions (which are (-,+,+,+) MTW, "
                "proved by RN Eq. 1.9-1.10 I_beta/I_a1 = -1/(4 M_P^2), Schwarzschild v_radial = 1 + 12 beta M/r^3, "
                "HMRV's own g'_2 = -22/(45 pi), -4/(45 pi), 2012.05798 Eqs. 2.4-2.7, and P3 signed h = +beta(s^2+t^2+u^2)/M_P^2), "
                "yet exports the Euclidean/mostly-minus signs beta_Dirac = -1/360, beta_scalar = +1/720 "
                "(betahat*pi = -1/90, +1/180) instead of (+1/360, -1/720) (betahat*pi = +1/90, -1/180). "
                "Likewise HMRV Eqs. (3.60)-(3.61) printed betahat has ratio -1/2 (both factor-2 slip AND signature-sign slip), "
                "not +1/2. Impact: beta^2-only sum rules (I_g superset -4 beta^2 u/M_P^2) and Dirac:scalar = -2 are unaffected, "
                "but any linear-in-beta observable (h(s,t,u), black-hole extremality 4 a1 -/+ beta/M_P^2, Schwarzschild birefringence) "
                "has the opposite sign unless corrected."
            ),
        },
        {
            "id": "MINOR-DOC-01",
            "severity": "MINOR",
            "summary": (
                "Internal sign contradiction in @photon report.md (line 77 & line 84 give +alpha/(360 pi m^2) "
                "while line 98 & beta_g2_handoff.json give -alpha/(360 pi m^2)) and modulus-only mostly-minus "
                "signature in src/beta_amplitude_map.py."
            ),
        },
    ]

    grade = grade_p4_handoff(
        all_species_entries_exact=(all_magnitudes_and_eh_exact and dirac_scalar_ratio_exact),
        factor2_impossibility_proved=bool(impossibility["impossibility_proved"]),
        cross_source_consistent=cross_source_consistent,
        minor_corrections=len(findings),
    )

    return {
        "probe": "P4_handoff_and_factor2_impossibility",
        "grade": grade,
        "all_species_entries_exact_in_magnitude_and_relative_sign": (all_magnitudes_and_eh_exact and dirac_scalar_ratio_exact),
        "all_species_entries_match_hmrv_mostly_plus_sign": all_mp_signs_match_handoff,
        "dirac_over_scalar_ratio_exact": dirac_scalar_ratio_exact,
        "factor2_impossibility_proved": bool(impossibility["impossibility_proved"]),
        "cross_source_consistent": cross_source_consistent,
        "species_audit": species_audit,
        "rescaling_impossibility_proof": impossibility,
        "literature_convention_table": lit_table,
        "lumen_a4b_crosscheck": lumen_check,
        "post_audit_erratum_e1_v2_closure": erratum_e1_v2_check,
        "findings": findings,
        "elapsed_seconds": round(time.monotonic() - t0, 3),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Probe P4 (handoff audit + factor-2 impossibility + sign audit).")
    parser.add_argument("--scratch-root", type=pathlib.Path, default=DEFAULT_SCRATCH_ROOT)
    parser.add_argument("--write", action="store_true", help="Write results/p4_handoff.json")
    args = parser.parse_args()

    res = run_p4(scratch_root=args.scratch_root)
    if args.write:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "probe": res["probe"],
        "grade": res["grade"],
        "all_magnitudes_and_rel_sign_exact": res["all_species_entries_exact_in_magnitude_and_relative_sign"],
        "matches_hmrv_mostly_plus_sign": res["all_species_entries_match_hmrv_mostly_plus_sign"],
        "factor2_impossibility_proved": res["factor2_impossibility_proved"],
        "cross_source_consistent": res["cross_source_consistent"],
        "finding_ids": [f["id"] for f in res["findings"]],
        "elapsed_seconds": res["elapsed_seconds"],
    }, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
