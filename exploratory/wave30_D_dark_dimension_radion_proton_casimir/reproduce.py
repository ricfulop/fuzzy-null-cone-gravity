"""Regenerate or check the Wave 30-D arithmetic, certificate, and figure."""

import argparse
from math import exp
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from physics import (
    C_CASIMIR, HBARC_EV_UM, LAMBDA_OBS_EV4, MP_GEV, MU_PREFACTOR,
    PROTON_COEFFICIENT_LIMIT, PROTON_WIDTH_LIMIT, STELLAR_RADIUS_M,
    casimir_mass_bound, cassini_screen, d_wave_ratio, discrete_audit,
    emission_geometry, freeze_in_coefficient, interval_scales, neutrino_mixing,
    operator_scan, photon_lifetime, stellar_at_radius, torque_tail_bound,
    yukawa_coefficient,
)
from torque import PUBLISHED_PROFILES, nominal_tower
from verdict import GATE, classify

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ARTIFACTS = ROOT / "artifacts/wave30-D-dark-dimension-radion-proton-casimir-2026-12-06"
FREEZE = "981b63fcbef2565e27658d5c554683a6ecb7f7d7"
FROZEN = {
    "design_gate.json": "d71f6278079939d6fcca664e379c6b4bd7e42cce391553be06d200aace7df03b",
    "verdict.py": "f5c1ba95c6f81cec5d821881803257e63fab1c8c10af3431b4ecd2d3c260de5f",
    "test_gate.py": "bc106900e7a110db13208a242a9622389d7cf8cc1bf4c629e19e49b6db195517",
}
LINK1 = {
    "A5_common_cross_channel_cert": "0388e1994cc34af65f7060294073b69a85e2b156",
    "A1c_wgc_matrix_cert": "68698e37451cb24d7fd30e22730ec65e674e1096",
    "A2d_hh_flatspace_b4_corridor": "8e8206003e5d0b7a40a552f292c8302e5637956d",
    "A3g_hpsi_allspin_bmax_corridor": "229c1366ac2c1efabe2710c11912034aed5775cb",
}
MUTATIONS = {
    "radion_curvature_reversed": ("36 * c < 0", "36 * c > 0"),
    "polarization_ceiling_deflated": ("≤ 25 * bound", "≤ 24 * bound"),
    "weak_warp_interval_widened": ("2 < radiusTenths", "20 < radiusTenths"),
    "triality_replaced_with_parity": ("= 9 * multiple", "= 2 * multiple"),
    "b_minus_l_qqql_called_charged": ("- 3 = 0 := by decide", "- 3 = 1 := by decide"),
    "neutrino_mass_ceiling_raised": ("≤ 19733", "≤ 51000"),
    "torque_templates_called_identical": ("≠ (5 + 3)", "= (5 + 3)"),
    "hexality_wrong_weyl_count": ("* (90 : Nat)", "* (91 : Nat)"),
}


def verify_git():
    for name, digest in FROZEN.items():
        path = HERE / name
        pinned = subprocess.check_output(
            ["git", "show", f"{FREEZE}:{path.relative_to(ROOT)}"], cwd=ROOT,
        )
        if hashlib.sha256(pinned).hexdigest() != digest or path.read_bytes() != pinned:
            raise RuntimeError(f"Frozen file changed: {name}")
    for name, digest in LINK1.items():
        relative = f"exploratory/wave25_{name}"
        actual = subprocess.check_output(
            ["git", "rev-parse", f"{GATE['baseline']}:{relative}"], cwd=ROOT, text=True,
        ).strip()
        if actual != digest:
            raise RuntimeError(f"Upstream tree mismatch: {name}")


def verify_lean():
    lean = os.environ.get("LEAN_BIN", "lean")
    version = subprocess.check_output([lean, "--version"], text=True)
    if "version 4.36.0," not in version:
        raise RuntimeError("Lean 4.36.0 required.")
    source = (HERE / "certificates.lean").read_text()
    if re.search(r"\b(import|sorry|admit|native_decide|Classical\.choice)\b", source):
        raise RuntimeError("Lean source contains an inadmissible command.")
    with tempfile.TemporaryDirectory() as scratch:
        path = Path(scratch) / "Certificate.lean"

        def run(body):
            path.write_text(body)
            return subprocess.run([lean, "-j", "1", str(path)], cwd=scratch,
                                  capture_output=True, text=True)

        clean = run(source)
        if clean.returncode or clean.stderr or "warning:" in clean.stdout:
            raise RuntimeError(clean.stdout + clean.stderr)
        axiom_lines = clean.stdout.splitlines()
        if len(axiom_lines) != 9 or any(
            re.search(r"\b(sorryAx|Classical\.choice)\b", line) for line in axiom_lines
        ):
            raise RuntimeError(clean.stdout)
        for label, (old, new) in MUTATIONS.items():
            if source.count(old) != 1:
                raise RuntimeError(f"Ambiguous Lean mutation: {label}")
            rejected = run(source.replace(old, new, 1))
            if not rejected.returncode or "error:" not in (rejected.stdout + rejected.stderr):
                raise RuntimeError(f"Lean accepted mutation: {label}")
    return {"version": "4.36.0", "axioms": axiom_lines,
            "theorems": len(axiom_lines), "mutations_rejected": list(MUTATIONS)}


def compute():
    geometry = emission_geometry()
    result = {"fabricated_proxy_spectrum_used": False}
    checks = dict.fromkeys(GATE["required_checks"], "OPEN")
    result.update({"checks": checks, **classify(checks, fabricated_proxy_spectrum_used=False)})
    result["frozen_sha256"] = FROZEN
    result["frozen_commit"] = FREEZE
    result["audited_link1_trees"] = LINK1
    result["exact_ew_Rmax_um"] = None
    result["Lee_table_11_4_single_yukawa_profiles"] = {
        str(length): {"alpha_positive": values[0], "alpha_negative": values[1],
                      "absolute_alpha": values[2],
                      "spin2_first_pole_fraction_of_positive": (8/3) / values[0]}
        for length, values in PUBLISHED_PROFILES.items()
    }
    result["observed_v_ev4"] = LAMBDA_OBS_EV4
    result["single_massless_polarization_C_interval"] = C_CASIMIR
    result["cassini_point_mass_screen_ev"] = cassini_screen()
    result["proton_reference"] = {
        "width_ceiling_gev": PROTON_WIDTH_LIMIT,
        "coefficient_ceiling_gev_minus2": PROTON_COEFFICIENT_LIMIT,
    }
    result["mu_to_e_gamma_coefficient_bound_gev_minus2"] = (1.5e-13 / MU_PREFACTOR)**0.5
    result["thermal_delta_neff_gs_106p75"] = {
        "three_sterile_weyl_zero_modes": 3 * (10.75 / 106.75)**(4/3),
        "three_sterile_plus_one_radion": (3 + 4/7) * (10.75 / 106.75)**(4/3),
        "benchmark_six_fermionic_and_three_gravity_dof": (3 + 12/7) * (10.75 / 106.75)**(4/3),
    }
    result["cmb_archived_mass_limits_keV"] = {
        "lambda_one": 100 * 0.1 ** (2/3),
        "lambda_sqrt_two": 100 * (0.1 / 2**0.5) ** (2/3),
    }
    result["stellar_geometry_5d"] = geometry
    result["stellar_reference_bounds"] = {
        label: {
            "R_max_m": radius,
            "M5_min_interval_gev": interval_scales(radius * 1e6)[1],
            "M5_min_covering_circle_gev": interval_scales(radius * 1e6)[1] / 2**(1/3),
        }
        for label, radius in STELLAR_RADIUS_M.items()
    }
    result["discrete_symmetry"] = discrete_audit()
    result["operator_scan"] = operator_scan()
    result["scoped_exclusions"] = [
        "positive stationary massless Casimir plus tension",
        "unscreened light radion in the bounded Casimir-plus-tension subclass",
        "laboratory-scale weakly warped standard reheating and spin-2-only near-threshold cascade",
        "zero bulk mass Dirac realization at the N4 radius",
        "B minus L alone as dimension-six proton protection",
    ]

    def row(radius):
        gap, planck = interval_scales(radius)
        gap_ev = gap * 1e9
        freeze_in = freeze_in_coefficient(gap)
        return {
            "radius_um": radius,
            "gap_mev": gap * 1e12,
            "M5_interval_gev": planck,
            "species_gap_convention_gev": (MP_GEV**2 * gap)**(1/3),
            "M5_over_gap": planck / gap,
            "A5_M_over_gap": 0.000511 / gap,
            "grav_casimir_ev4_at_b1": -5 * C_CASIMIR * gap_ev**4,
            "casimir_only_curvature_mass_ceiling_ev": casimir_mass_bound(gap_ev),
            "torque_force_tail_from_n9_bound_at_52um": torque_tail_bound(radius, 52, 8, 8/3),
            "flat_spin2_potential_correction_at_52um": yukawa_coefficient(radius, 52, 8/3),
            "requested_strength2_correction_at_52um": yukawa_coefficient(radius, 52, 2),
            "stellar_benchmark": stellar_at_radius(radius, geometry),
            "legacy_GMOV_Omega_h2_no_decay_Ti1": freeze_in,
            "legacy_GMOV_Omega_h2_no_decay_Ti4": 64 * freeze_in,
            "legacy_GMOV_Ti_for_Omega_h2_0p12_gev": (0.12 / freeze_in)**(1/3),
            "d_wave_to_s_wave_equal_daughters_Q100gaps_1GeV": d_wave_ratio(1, 100 * gap),
            "photon_only_lifetime_at_1GeV_s": photon_lifetime(1),
            "weak_warp_radius_over_published_MeV_ceiling": radius / 0.2,
            "dirac_light_eigenmass_ceiling_ev": gap_ev / 2,
            "zero_bulk_dirac_atmospheric": neutrino_mixing(gap_ev, (2.453e-3)**0.5),
            "proton_dimensionless_coefficient_ceiling_at_M5": PROTON_COEFFICIENT_LIMIT * planck**2,
            "unit_proton_coefficient_lifetime_year_at_M5": (
                2.4e34 * (PROTON_COEFFICIENT_LIMIT * planck**2)**2
            ),
            "C4_negative_phase_coefficient_margin_at_M5": 1.8e-17 * planck**2,
            "mu_e_gamma_unit_coefficient_branching_at_M5": MU_PREFACTOR / planck**4,
        }
    result["radius_benchmarks"] = [row(radius) for radius in GATE["radius_um"]]
    result["figure_data"] = [
        {"radius_um": radius, "m_Cas_ev": casimir_mass_bound(HBARC_EV_UM / radius),
         "tower_potential": yukawa_coefficient(radius, 52, 8/3),
         "first_pole": (8/3) * exp(-52 / radius)}
        for radius in (1 + i * 0.05 for i in range(181))
    ]
    return result


def verify_fonts(pdf):
    lines = subprocess.check_output(["pdffonts", str(pdf)], text=True).splitlines()[2:]
    names = [line.split()[0].split("+")[-1] for line in lines]
    if not names or any(name not in {"ArialMT", "Arial-BoldMT"} for name in names):
        raise RuntimeError(f"Expected Arial-only embedded PDF fonts, found {names}")
    if any(line.split()[-5] != "yes" for line in lines):
        raise RuntimeError("Found an unembedded PDF font.")
    return sorted(set(names))


def main():
    from figures import render

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    verify_git()
    payload = compute()
    payload["lean"] = verify_lean()
    payload["nominal_centered_foil_tower_R5_s52"] = nominal_tower()
    with tempfile.TemporaryDirectory() as scratch:
        output = Path(scratch)
        render(payload, output)
        payload["figure_pdf_fonts"] = verify_fonts(output / "radion_and_kk.pdf")
        (output / "results.json").write_text(json.dumps(payload, sort_keys=True, indent=2,
                                                        allow_nan=False) + "\n")
        if args.check:
            for file in sorted(output.iterdir()):
                if file.read_bytes() != (ARTIFACTS / file.name).read_bytes():
                    raise SystemExit(f"Replay mismatch: {file.name}")
        else:
            ARTIFACTS.mkdir(parents=True, exist_ok=True)
            for file in output.iterdir():
                shutil.copyfile(file, ARTIFACTS / file.name)
    print(f"{payload['verdict']} | Lean mutation rejections: {len(MUTATIONS)} | Arial PDF")


if __name__ == "__main__":
    main()
