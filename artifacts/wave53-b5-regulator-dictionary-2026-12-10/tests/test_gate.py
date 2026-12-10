"""Frozen Task-0 gate & tamper tests for Wave 53 Track 3 (W53-B5-REGULATOR-DICTIONARY)."""
from __future__ import annotations

from copy import deepcopy
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
import math
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[1]
SPEC = spec_from_file_location("w53_b5_frozen_gate", HERE / "verdict.py")
GATE_MOD = module_from_spec(SPEC)
SPEC.loader.exec_module(GATE_MOD)
GATE = GATE_MOD.GATE


def _pyth(full: str, proj: str) -> dict:
    f = Fraction(full)
    p = Fraction(proj)
    m = f - p
    r = m / f
    return {
        "full": str(f),
        "projected": str(p),
        "missing": str(m),
        "relative_missing_sq": str(r),
        "relative_missing_norm": math.sqrt(float(r)),
    }


def synthetic_valid_packet() -> dict:
    """Minimal mathematically consistent packet exercising every gate contract."""
    Ls = GATE["bandlimits"]
    window = []
    for L in Ls:
        row = {"L": L, "cubic_all_exact": True, "cubic_mismatches": 0}
        for key, half_p in (("quartic", 2), ("sextic", 3), ("octic", 4)):
            d_max = L // half_p
            entry = {"max_exact_degree": d_max, "window_exact_all": True}
            if d_max + 1 <= L:
                entry["sharpness_first_failing_degree"] = d_max + 1
                entry["sharpness_missing_sq"] = "1/100"
            row[key] = entry
        window.append(row)

    scalar_rows = []
    for L in Ls:
        q = _pyth("3/35", "69/1225") if L == 2 else _pyth("1/5", "3/25")
        scalar_rows.append(
            {
                "L": L,
                "mode_degree": L,
                "quartic": q,
                "sextic": _pyth("1/7", "2/21"),
                "octic": _pyth("1/9", "4/45"),
            }
        )

    spin2_rows = []
    for L in Ls:
        if L == 2:
            q_s0 = _pyth("10/7", "69/49")
            q_s4 = _pyth("10/7", "0")
        elif L == 3:
            q_s0 = _pyth("210/143", "143/143")
            q_s4 = _pyth("210/143", "0")
        elif L == 4:
            f4 = Fraction("26550/17017")
            q_s0 = _pyth(str(f4), str(f4 * (1 - Fraction("33922/126555"))))
            q_s4 = _pyth(str(f4), str(f4 * (1 - Fraction("29792/42185"))))
        else:
            q_s0 = _pyth("2/1", "3/2")
            q_s4 = _pyth("2/1", "1/2")
        spin2_rows.append(
            {
                "L": L,
                "mode_degree": L,
                "quartic_s0_channel": q_s0,
                "quartic_s4_channel": q_s4,
                "sextic_s2_channel": _pyth("5/3", "4/3"),
                "octic_s0_channel": _pyth("7/3", "5/3"),
            }
        )

    eps_scan = []
    for eps in GATE["einstein_density_eps_grid"]:
        val = 1.8 * eps * eps
        eps_scan.append(
            {
                "eps": eps,
                "R1_exact": val,
                "pade_lower_rational": str(Fraction(val * (1.0 - 1e-8)).limit_denominator(10**12)),
                "pade_upper_rational": str(Fraction(val * (1.0 + 1e-8)).limit_denominator(10**12)),
                "R2_rel_errors_by_L": {
                    "2": 1e-2,
                    "4": 1e-4,
                    "6": 1e-6,
                    "8": 1e-8,
                    "12": 1e-10,
                    "16": 1e-12,
                },
            }
        )

    th_map = GATE["c1a_n1_thresholds_GeV"]
    MP = th_map["M_P"]
    LAM = th_map["Lambda_sp"]
    LAM_CINF = GATE["calibration_cinf_W411_GeV"]
    r3_rows = []
    for name in GATE["threshold_order"]:
        E = th_map[name]
        kC = 4.0 * math.pi * (MP / E) ** 2
        r3_rows.append(
            {
                "name": name,
                "energy_GeV": E,
                "kappa_compton_4pi_MP2_over_E2": kC,
                "cell_area_8pi_MP2_over_E2": 2.0 * kC,
                "horizon_area_32pi2_MP2_over_E2": 8.0 * math.pi * kC,
                "horizon_level_kH": 2.0 * math.pi * kC,
                "area_separation_vs_Lambda_sp": (LAM / E) ** 2,
            }
        )

    a_min_w48 = 32.0 * (math.pi ** 2) * (MP / LAM) ** 2
    a_min_cinf = 32.0 * (math.pi ** 2) * (MP / LAM_CINF) ** 2
    r4_rows = []
    for exp_pow in GATE["horizon_area_exponents"]:
        A = 2 ** exp_pow
        k = A // 4
        r4_rows.append(
            {
                "A_ellP2": A,
                "level_k": k,
                "p": k + 2,
                "E_compton_GeV": 2.0 * math.sqrt(math.pi) * MP / math.sqrt(k),
                "E_horizon_GeV": 2.0 * math.pi * math.sqrt(2.0) * MP / math.sqrt(k),
                "area_ratio_W48": A / a_min_w48,
                "admitted_W48": A >= a_min_w48,
                "comm_defect": 4.41695 / ((k + 2) ** 2),
            }
        )

    muts = {
        f"thm_{i:02d}": {"original": f"pred {i}", "mutation": f"pred {i + 1}", "rejected": True}
        for i in range(1, 25)
    }

    gl_records = []
    for repo, path in GATE["gigalean_targets"]:
        sha = "a" * 40
        decls = [{"name": "demo_thm", "kind": "theorem", "signature_sha256": "b" * 64}]
        gl_records.append(
            {
                "repo": repo,
                "path": path,
                "sha": sha,
                "url": f"https://github.com/{repo}/blob/{sha}/{path}",
                "sorry_count": 0,
                "axiom_count": 0,
                "declaration_count": len(decls),
                "declarations": decls,
                "declarations_sha256": GATE_MOD.digest(GATE_MOD.canonical(decls)),
                "theorem_names": ["demo_thm"],
            }
        )

    return {
        "track": GATE["track"],
        "baseline_commit": GATE["baseline_commit"],
        "schema": GATE["schema"],
        "regulators": {
            "non_conflation_verified": True,
            "equated_pairs": [],
            "definitions": {
                "R1": {
                    "mass_dimension": 0,
                    "flow_sign_dlog_dlogE": 0,
                    "preserves_higher_point_product": True,
                    "distinct_from": ["R2", "R3", "R4"],
                },
                "R2": {
                    "mass_dimension": 0,
                    "flow_sign_dlog_dlogE": 0,
                    "preserves_higher_point_product": False,
                    "distinct_from": ["R1", "R3", "R4"],
                },
                "R3": {
                    "mass_dimension": 1,
                    "flow_sign_dlog_dlogE": 1,
                    "distinct_from": ["R1", "R2", "R4"],
                },
                "R4": {
                    "mass_dimension": 0,
                    "flow_sign_dlog_dlogE": -2,
                    "distinct_from": ["R1", "R2", "R3"],
                },
            },
        },
        "pillar_b5a": {
            "bandlimits": Ls,
            "bandlimit_window": window,
            "counterexamples": {
                "L2_quartic_P2": _pyth("3/35", "69/1225"),
                "L4_sextic_P2": _pyth("53/1001", "289/5929") | {"quartic_agrees": True},
                "L6_octic_P2": _pyth("1/20", "19/400") | {"quartic_agrees": True, "sextic_agrees": True},
            },
            "scalar_boundary_residuals": scalar_rows,
            "spin2_tensor_residuals": spin2_rows,
            "einstein_angular_density": {
                "L2_series_orders": [
                    {"order": 2, "R1": "9/5", "R2": "9/5"},
                    {"order": 3, "R1": "-9/35", "R2": "-9/35"},
                    {"order": 4, "R1": "9/35", "R2": "531/1225"},
                ],
                "eps_scan": eps_scan,
            },
        },
        "pillar_b5b": {
            "r3_thresholds": r3_rows,
            "area_floors": {
                "inherited_A_min_ellP2": 1163623,
                "cinf_exact_A_min_ellP2": a_min_cinf,
                "recalibrated_W48_A_min_ellP2": a_min_w48,
            },
            "r4_horizon_rungs": r4_rows,
            "counterexamples": {
                "C1_dimensional": {"R3_mass_dim": 1, "R4_mass_dim": 0},
                "C2_opposite_flow_sign": {
                    "dlog_kRG_dlogE": 1.0,
                    "dlog_kH_dlogE": -2.0,
                    "sign_product": -2.0,
                },
                "C3_gauge_unification_failure": {
                    "MU_over_k_Amax_GeV_naive": 4.0e9,
                    "naive_gauge_spread_at_k_Amax": 18.0,
                    "planck_unit_min_over_Lambda_sp": 1.5e4,
                },
                "C4_commutator_decay_inversion": {
                    "discrepancy_factor_at_MZ": 1e65,
                    "discrepancy_factor_at_MU": 1e20,
                    "physical_slope_dlog_comm_dlogE": 4.0,
                    "naive_slope_dlog_comm_dlogE": -2.0,
                },
            },
        },
        "lean_audit": {
            "version": "4.36.0",
            "external_imports": 0,
            "sorry": 0,
            "warnings": 0,
            "axioms": [],
            "theorems": 24,
            "semantic_mutations_killed": 24,
            "mutations": muts,
            "source_sha256": "c" * 64,
        },
        "gigalean_crossref": {
            "mode": "read_only_get_only",
            "vbm_writes_performed": 0,
            "records": gl_records,
        },
    }


def test_synthetic_baseline_passes():
    assert GATE_MOD.evaluate(synthetic_valid_packet()) == {"verdict": GATE_MOD.PASS}


@pytest.mark.parametrize("code", GATE["tamper_vectors"])
def test_registered_tamper_vectors_rejected(code, tmp_path):
    if code == "T18":
        for blob in (b"NaN", b"Infinity", b"-Infinity", b"1e400", b'{"a":1,"a":2}'):
            with pytest.raises(ValueError):
                GATE_MOD.parse(blob)
        for idx, codes in enumerate(GATE["forbidden_byte_sequences"]):
            bad = tmp_path / f"bad_{idx}"
            bad.mkdir()
            (bad / "leak.txt").write_bytes(b"pre_" + bytes(codes) + b"_post")
            with pytest.raises(ValueError, match="forbidden content"):
                GATE_MOD.hygiene(bad)
        return

    pkt = deepcopy(synthetic_valid_packet())
    if code == "T01":
        pkt["regulators"]["equated_pairs"] = [["R1", "R2"]]
    elif code == "T02":
        pkt["regulators"]["definitions"]["R4"]["flow_sign_dlog_dlogE"] = 1
    elif code == "T03":
        pkt["pillar_b5a"]["counterexamples"]["L2_quartic_P2"]["relative_missing_sq"] = "11/35"
    elif code == "T04":
        pkt["pillar_b5a"]["counterexamples"]["L4_sextic_P2"]["missing"] = "323/77077"
    elif code == "T05":
        pkt["pillar_b5a"]["scalar_boundary_residuals"][-1]["octic"]["projected"] = "1/9"
    elif code == "T06":
        pkt["pillar_b5a"]["bandlimit_window"][3]["quartic"]["sharpness_missing_sq"] = "0"
    elif code == "T07":
        pkt["pillar_b5a"]["spin2_tensor_residuals"][0]["quartic_s4_channel"]["projected"] = "1/7"
        pkt["pillar_b5a"]["spin2_tensor_residuals"][0]["quartic_s4_channel"]["missing"] = "9/7"
        pkt["pillar_b5a"]["spin2_tensor_residuals"][0]["quartic_s4_channel"]["relative_missing_sq"] = "9/10"
        pkt["pillar_b5a"]["spin2_tensor_residuals"][0]["quartic_s4_channel"]["relative_missing_norm"] = math.sqrt(0.9)
    elif code == "T08":
        pkt["pillar_b5a"]["einstein_angular_density"]["eps_scan"][2]["pade_lower_rational"] = "10/1"
    elif code == "T09":
        pkt["pillar_b5b"]["r3_thresholds"][0]["energy_GeV"] = 100.0
    elif code == "T10":
        pkt["pillar_b5b"]["r3_thresholds"][8]["kappa_compton_4pi_MP2_over_E2"] *= 2.0
    elif code == "T11":
        pkt["pillar_b5b"]["r4_horizon_rungs"][10]["admitted_W48"] = True
    elif code == "T12":
        pkt["pillar_b5b"]["r4_horizon_rungs"][5]["comm_defect"] *= 10.0
    elif code == "T13":
        pkt["pillar_b5b"]["counterexamples"]["C3_gauge_unification_failure"]["MU_over_k_Amax_GeV_naive"] = 1.0
    elif code == "T14":
        pkt["lean_audit"]["axioms"] = ["propext"]
    elif code == "T15":
        pkt["lean_audit"]["semantic_mutations_killed"] = 23
    elif code == "T16":
        pkt["gigalean_crossref"]["records"][0]["sorry_count"] = 1
    elif code == "T17":
        pkt["gigalean_crossref"]["records"][0]["declarations"][0]["signature_sha256"] = "f" * 64
    else:
        raise AssertionError(f"Unhandled tamper vector {code}")

    outcome = GATE_MOD.evaluate(pkt)
    assert outcome["verdict"] == GATE_MOD.REJECT, (code, outcome)
    expected_reasons = {
        "T01": "equated_pairs",
        "T02": "flow sign mismatch",
        "T03": "relative_missing_sq",
        "T04": "Pythagorean deficit",
        "T05": "Pythagorean deficit",
        "T06": "sharpness residual",
        "T07": "spin2 L=2 s4 rel",
        "T08": "Pade bracket",
        "T09": "R3.IR_gluon.energy_GeV",
        "T10": "R3.M_U.kappa_C",
        "T11": "admission flag",
        "T12": "doubling ratio",
        "T13": "unification gap",
        "T14": "strictly empty",
        "T15": "mutation kill rate",
        "T16": "sorry_count",
        "T17": "declarations_sha256",
    }
    assert expected_reasons[code] in outcome["reason"], (code, outcome)


def test_frozen_gate_cardinalities_and_hygiene():
    assert GATE["bandlimits"] == [2, 3, 4, 6, 8, 12, 16]
    assert len(GATE["threshold_order"]) == 11
    assert len(GATE["horizon_area_exponents"]) == 15
    assert len(GATE["gigalean_targets"]) == 8
    assert len(GATE["tamper_vectors"]) == 18
    assert len(GATE["forbidden_ancestors"]) == 4
    assert GATE["lean"]["allowed_axioms"] == []
    assert GATE["lean"]["min_theorems"] >= 24
    GATE_MOD.hygiene(HERE)
