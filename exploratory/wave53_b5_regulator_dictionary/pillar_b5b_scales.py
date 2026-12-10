"""Pillar B5b: R3 <-> R4 scale-separation and horizon-Compton dictionary on C1a-N1."""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import mpmath as mp

from verdict import GATE, HERE, canonical, close, digest, parse, require, verify_pinned_inputs

REPO = HERE.parents[1]
RESULTS = HERE / "results"
OUT = RESULTS / "pillar_b5b.json"


def compute_b5b(repo: Path = REPO) -> dict:
    blobs = verify_pinned_inputs(repo)
    w52_card = parse(blobs["w52_parameter_card"])
    r5_card = parse(blobs["r5_parameter_card"])
    r5_ev = parse(blobs["r5_evidence"])

    # Cross-check pinned C1a-N1 threshold anchors against repo cards
    cal = w52_card["calibration"]
    cp = w52_card["canonical_parameters"]
    ms = r5_card["mass_spectrum_GeV"]
    mz_ext = r5_ev["rge"]["backward_sm_mz_extension"]
    ir_e = w52_card["pillars"]["1_INV1"]["IR_gluon_context"]["energy_GeV"]

    anchors = {
        "IR_gluon": float(ir_e),
        "M_Z": float(mz_ext["scale_min_GeV"]),
        "M_S": float(cp["M_S"]),
        "M_Phi1": float(cp["M_Phi1"]),
        "M_D": float(ms["M_D"]),
        "M_Phi2": float(cp["M_Phi2"]),
        "M_Q": float(ms["M_Q"]),
        "f_a": float(cp["f_a"]),
        "M_U": float(w52_card["pillars"]["5_Desert_Cosmo"]["M_U_GeV"]),
        "Lambda_sp": float(cal["W48_W411_GeV"]),
        "M_P": float(cal["MP_GeV"]),
    }
    for name, expected in GATE["c1a_n1_thresholds_GeV"].items():
        close(anchors[name], expected, f"pinned C1a-N1 anchor {name}", rel=1e-12)

    lam_cinf = float(cal["Cinf_W411_GeV"])
    close(lam_cinf, GATE["calibration_cinf_W411_GeV"], "Cinf_W411_GeV", rel=1e-12)

    # Verify W52 card explicitly declares four distinct regulators with no identification
    w52_regs = w52_card["regulators"]
    require(
        set(w52_regs) == {"Paper I", "Paper II", "RG k", "cavity k(A)", "relation"}
        and "no regulator identification" in w52_regs["relation"].lower(),
        "W52 card regulator separation check failed",
    )

    with mp.workdps(60):
        MP = mp.mpf(repr(anchors["M_P"]))
        LAM = mp.mpf(repr(anchors["Lambda_sp"]))
        LAM_CINF = mp.mpf(repr(lam_cinf))
        PI = mp.pi

        a_min_w48_mp = 32 * (PI ** 2) * (MP / LAM) ** 2
        a_min_cinf_mp = 32 * (PI ** 2) * (MP / LAM_CINF) ** 2
        k_min_w48_mp = a_min_w48_mp / 4
        k_min_cinf_mp = a_min_cinf_mp / 4
        kappa_c_lam_mp = 4 * PI * (MP / LAM) ** 2

        h_pillar = w52_card["pillars"]["2_Horizon_Page"]
        close(float(a_min_w48_mp), h_pillar["recalibrated_W48_A_min_ellP2"], "W48 A_min match card", rel=1e-12)
        require(h_pillar["inherited_A_min_ellP2"] == 1163623, "inherited A_min match card")
        require(abs(float(a_min_cinf_mp) - 1163623.0) < 0.05, "Cinf A_min rounds to 1163623")

        # 1. All 11 R3 thresholds on C1a-N1
        r3_rows = []
        for name in GATE["threshold_order"]:
            E_f = anchors[name]
            E = mp.mpf(repr(E_f))
            kappa_C = 4 * PI * (MP / E) ** 2
            cell_area = 2 * kappa_C
            horizon_area = 8 * PI * kappa_C
            k_H = horizon_area / 4
            area_sep = (LAM / E) ** 2
            r3_rows.append(
                {
                    "name": name,
                    "energy_GeV": E_f,
                    "log10_energy_GeV": float(mp.log10(E)),
                    "E_over_MP": float(E / MP),
                    "E_over_Lambda_sp": float(E / LAM),
                    "kappa_compton_4pi_MP2_over_E2": float(kappa_C),
                    "kappa_compton_digits": mp.nstr(kappa_C, 25),
                    "cell_area_8pi_MP2_over_E2": float(cell_area),
                    "horizon_area_32pi2_MP2_over_E2": float(horizon_area),
                    "horizon_level_kH": float(k_H),
                    "horizon_level_kH_digits": mp.nstr(k_H, 25),
                    "area_separation_vs_Lambda_sp": float(area_sep),
                    "above_species_area_floor": bool(horizon_area >= a_min_w48_mp),
                }
            )

        # Pairwise UV-cutoff anti-monotonicity inequalities
        uv_monotonicity = []
        for lo, hi in zip(r3_rows[:-1], r3_rows[1:], strict=True):
            e_ratio = hi["energy_GeV"] / lo["energy_GeV"]
            k_ratio = hi["kappa_compton_4pi_MP2_over_E2"] / lo["kappa_compton_4pi_MP2_over_E2"]
            require(e_ratio > 1.0 and k_ratio < 1.0, f"UV anti-monotonicity failed: {lo['name']} -> {hi['name']}")
            close(k_ratio, e_ratio ** (-2), f"inverse-square ratio {lo['name']}->{hi['name']}", rel=1e-12)
            uv_monotonicity.append(
                {
                    "from": lo["name"],
                    "to": hi["name"],
                    "energy_ratio": e_ratio,
                    "kappa_ratio": k_ratio,
                    "exact_exponent_check": float(math.log(k_ratio) / math.log(e_ratio)),
                }
            )

        # 2. All 15 R4 horizon area rungs (A = 2^10 .. 2^24)
        rot_by_A = {int(row["A"]): row for row in h_pillar["rotation"]}
        r4_rows = []
        prev_comm_mp = None
        prev_leak_mp = None
        for exp_pow in GATE["horizon_area_exponents"]:
            A_int = 2 ** exp_pow
            k_int = A_int // 4
            p_int = k_int + 2
            card_row = rot_by_A[A_int]
            require(card_row["level_k"] == k_int and card_row["p"] == p_int, f"card rung mismatch A={A_int}")

            A_mp = mp.mpf(A_int)
            k_mp = mp.mpf(k_int)
            eC_mp = 2 * mp.sqrt(PI) * MP / mp.sqrt(k_mp)
            eH_mp = 2 * PI * mp.sqrt(2) * MP / mp.sqrt(k_mp)
            comm_mp = mp.mpf(card_row["comm_digits"])
            adapt_mp = mp.mpf(card_row["adapted_digits"])
            leak_mp = mp.mpf(repr(card_row["leakage"]))

            comm_doubling = float(prev_comm_mp / comm_mp) if prev_comm_mp is not None else None
            leak_doubling = float(prev_leak_mp / leak_mp) if prev_leak_mp is not None else None
            prev_comm_mp = comm_mp
            prev_leak_mp = leak_mp

            row_out = {
                "area_exponent": exp_pow,
                "A_ellP2": A_int,
                "level_k": k_int,
                "p": p_int,
                "E_compton_GeV": float(eC_mp),
                "E_horizon_GeV": float(eH_mp),
                "E_compton_over_Lambda_sp": float(eC_mp / LAM),
                "E_horizon_over_Lambda_sp": float(eH_mp / LAM),
                "E_horizon_over_MP": float(eH_mp / MP),
                "area_ratio_W48": float(A_mp / a_min_w48_mp),
                "area_ratio_Cinf": float(A_mp / a_min_cinf_mp),
                "admitted_W48": bool(A_mp >= a_min_w48_mp),
                "admitted_Cinf": bool(A_mp >= a_min_cinf_mp),
                "comm_defect": float(card_row["comm_defect"]),
                "comm_digits": card_row["comm_digits"],
                "adapted_intertwiner_defect": float(card_row["adapted_intertwiner_defect"]),
                "leakage": float(card_row["leakage"]),
                "scaled_comm_p2": float(card_row["scaled_comm_p2"]),
                "scaled_leakage_p1": float(card_row["scaled_leakage_p1"]),
            }
            if comm_doubling is not None:
                row_out["comm_doubling_ratio_from_prev"] = comm_doubling
                row_out["leakage_doubling_ratio_from_prev"] = leak_doubling
            r4_rows.append(row_out)

        # 3. Four explicit dimensional and dynamical non-conflation counterexamples
        # C1: Dimensional incompatibility
        c1 = {
            "R3_mass_dim": 1,
            "R4_mass_dim": 0,
            "R3_unit": "GeV",
            "R4_unit": "dimensionless_integer_level",
            "statement": (
                "R3 (RG energy scale k) carries mass dimension +1 (GeV), whereas R4 (cavity level k(A)=A/(4 ell_P^2)) "
                "is a dimensionless integer counting horizon Planck cells. Any numerical equality k_RG/mu_0 = k(A) "
                "changes arbitrarily under rescaling the unphysical reference unit mu_0."
            ),
        }

        # C2: Opposite RG vs area flow sign
        E_MZ = mp.mpf(repr(anchors["M_Z"]))
        E_MU = mp.mpf(repr(anchors["M_U"]))
        kH_MZ = 8 * (PI ** 2) * (MP / E_MZ) ** 2
        kH_MU = 8 * (PI ** 2) * (MP / E_MU) ** 2
        c2 = {
            "dlog_kRG_dlogE": 1.0,
            "dlog_kappaC_dlogE": -2.0,
            "dlog_kH_dlogE": -2.0,
            "sign_product": -2.0,
            "witness_pair": ["M_Z", "M_U"],
            "witness_energy_growth_factor": float(E_MU / E_MZ),
            "witness_kH_shrinkage_factor": float(kH_MZ / kH_MU),
            "exact_log_slope": float(mp.log(kH_MU / kH_MZ) / mp.log(E_MU / E_MZ)),
        }

        # C3: Gauge-unification failure under naive R3 <-> R4 identifications
        # 1-loop SM running from pinned M_Z couplings to mu_naive = k(2^24) GeV = 4,194,304 GeV (< M_S = 1e8 GeV)
        g1_mz = mp.mpf(repr(mz_ext["g1_at_MZ"]))
        g2_mz = mp.mpf(repr(mz_ext["g2_at_MZ"]))
        g3_mz = mp.mpf(repr(mz_ext["g3_at_MZ"]))
        a1_inv_mz = 4 * PI / (g1_mz ** 2)
        a2_inv_mz = 4 * PI / (g2_mz ** 2)
        a3_inv_mz = 4 * PI / (g3_mz ** 2)
        # GUT-normalized U(1)_Y: g1_GUT = sqrt(5/3) g_Y (note evidence.json already stores g1 = sqrt(5/3) g' ~ 0.4614)
        # Verify alpha_1^-1(MZ) ~ 59.0
        require(58.0 < float(a1_inv_mz) < 60.0, f"unexpected alpha_1^-1(MZ)={float(a1_inv_mz)}")
        mu_naive_max = mp.mpf(2 ** 22)  # k(2^24) = 4,194,304 GeV
        t_step = mp.log(mu_naive_max / E_MZ) / (2 * PI)
        b1, b2, b3 = mp.mpf(41) / 10, -mp.mpf(19) / 6, mp.mpf(-7)
        a1_inv_naive = a1_inv_mz - b1 * t_step
        a2_inv_naive = a2_inv_mz - b2 * t_step
        a3_inv_naive = a3_inv_mz - b3 * t_step
        naive_vals = [float(a1_inv_naive), float(a2_inv_naive), float(a3_inv_naive)]
        naive_spread = max(naive_vals) - min(naive_vals)

        c3 = {
            "naive_GeV_identification_k_Amin_admitted_GeV": 2 ** 19,
            "naive_GeV_identification_k_Amax_GeV": 2 ** 22,
            "MU_over_k_Afirst_admitted_GeV_naive": float(E_MU / mp.mpf(2 ** 19)),
            "MU_over_k_Amax_GeV_naive": float(E_MU / mu_naive_max),
            "inv_alpha_at_MZ": {
                "alpha1_inv": float(a1_inv_mz),
                "alpha2_inv": float(a2_inv_mz),
                "alpha3_inv": float(a3_inv_mz),
            },
            "inv_alpha_1loop_SM_at_k_Amax_GeV": {
                "scale_GeV": float(mu_naive_max),
                "alpha1_inv": float(a1_inv_naive),
                "alpha2_inv": float(a2_inv_naive),
                "alpha3_inv": float(a3_inv_naive),
            },
            "naive_gauge_spread_at_k_Amax": naive_spread,
            "central_C1aN1_inv_alpha_residual_at_MU": float(r5_card["unification_and_stability"]["central_inv_alpha_residual"]),
            "planck_unit_naive_min_GeV": float(256 * MP),
            "planck_unit_naive_max_GeV": float((2 ** 22) * MP),
            "planck_unit_min_over_Lambda_sp": float(256 * MP / LAM),
            "planck_unit_max_over_Lambda_sp": float((2 ** 22) * MP / LAM),
        }

        # C4: Commutator defect decay inversion by tens of orders of magnitude
        C_comm = mp.mpf(repr(rot_by_A[2 ** 24]["scaled_comm_p2"]))
        phys_comm_MZ = C_comm / ((kH_MZ + 2) ** 2)
        naive_comm_MZ = C_comm / ((E_MZ + 2) ** 2)
        phys_comm_MU = C_comm / ((kH_MU + 2) ** 2)
        naive_comm_MU = C_comm / ((E_MU + 2) ** 2)
        disc_MZ = naive_comm_MZ / phys_comm_MZ
        disc_MU = phys_comm_MU / naive_comm_MU
        phys_slope = float(mp.log(phys_comm_MU / phys_comm_MZ) / mp.log(E_MU / E_MZ))
        naive_slope = float(mp.log(naive_comm_MU / naive_comm_MZ) / mp.log(E_MU / E_MZ))

        c4 = {
            "asymptotic_C_comm_p2": float(C_comm),
            "phys_comm_defect_at_MZ": float(phys_comm_MZ),
            "phys_comm_defect_at_MZ_digits": mp.nstr(phys_comm_MZ, 15),
            "naive_comm_defect_at_MZ": float(naive_comm_MZ),
            "discrepancy_factor_at_MZ": float(disc_MZ),
            "discrepancy_factor_at_MZ_digits": mp.nstr(disc_MZ, 15),
            "phys_comm_defect_at_MU": float(phys_comm_MU),
            "naive_comm_defect_at_MU": float(naive_comm_MU),
            "naive_comm_defect_at_MU_digits": mp.nstr(naive_comm_MU, 15),
            "discrepancy_factor_at_MU": float(disc_MU),
            "discrepancy_factor_at_MU_digits": mp.nstr(disc_MU, 15),
            "total_swing_orders_of_magnitude_MZ_to_MU": float(mp.log10(disc_MZ * disc_MU)),
            "physical_slope_dlog_comm_dlogE": 4.0,
            "naive_slope_dlog_comm_dlogE": -2.0,
            "measured_physical_slope_MZ_to_MU": phys_slope,
            "measured_naive_slope_MZ_to_MU": naive_slope,
        }

    return {
        "model": "C1a-N1",
        "W_species": 411,
        "MP_GeV": anchors["M_P"],
        "Lambda_sp_W48_GeV": anchors["Lambda_sp"],
        "Lambda_sp_Cinf_GeV": lam_cinf,
        "exact_matching_identities": {
            "kappa_C_formula": "4 * pi * M_P^2 / E^2",
            "A_cell_over_kappa_C": "2",
            "A_H_over_kappa_C": "8 * pi",
            "k_H_over_kappa_C": "2 * pi",
            "A_H_over_A_min_formula": "(Lambda_sp / E)^2",
            "E_H_over_E_C": "sqrt(2 * pi)",
        },
        "area_floors": {
            "inherited_A_min_ellP2": 1163623,
            "cinf_exact_A_min_ellP2": float(a_min_cinf_mp),
            "cinf_exact_k_min": float(k_min_cinf_mp),
            "recalibrated_W48_A_min_ellP2": float(a_min_w48_mp),
            "recalibrated_W48_k_min": float(k_min_w48_mp),
            "kappa_C_at_Lambda_sp_W48": float(kappa_c_lam_mp),
            "first_admitted_rung_A_ellP2": 2 ** 21,
            "first_admitted_rung_k": 2 ** 19,
            "sub_species_rungs_count": 11,
            "admitted_rungs_count": 4,
        },
        "r3_thresholds": r3_rows,
        "uv_cutoff_monotonicity": uv_monotonicity,
        "r4_horizon_rungs": r4_rows,
        "counterexamples": {
            "C1_dimensional": c1,
            "C2_opposite_flow_sign": c2,
            "C3_gauge_unification_failure": c3,
            "C4_commutator_decay_inversion": c4,
        },
    }


def main(checking: bool = False, repo: Path = REPO) -> None:
    data = compute_b5b(repo)
    blob = (json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    if checking:
        require(OUT.is_file(), f"missing {OUT}")
        saved = parse(OUT.read_bytes())
        require(digest(canonical(saved)) == digest(canonical(data)), "pillar_b5b.json drift")
    else:
        RESULTS.mkdir(exist_ok=True)
        OUT.write_bytes(blob)
    cx = data["counterexamples"]
    print(
        f"Pillar B5b R3<->R4 scale dictionary verified: 11 R3 thresholds, 15 R4 rungs (4 admitted), "
        f"A_min_W48={data['area_floors']['recalibrated_W48_A_min_ellP2']:.2f}, "
        f"C3 spread={cx['C3_gauge_unification_failure']['naive_gauge_spread_at_k_Amax']:.2f}, "
        f"C4 swing={cx['C4_commutator_decay_inversion']['total_swing_orders_of_magnitude_MZ_to_MU']:.2f} dex"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    p.add_argument("--repo", type=Path, default=REPO)
    args = p.parse_args()
    main(args.check, args.repo.resolve())
