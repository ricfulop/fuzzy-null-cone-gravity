"""Build sm_light_spectrum_v1.json (RFC-8259 strict, allow_nan=False) and its sha256 record.

Run with: python3 -I -B build_inputs.py   (from this folder, or with the folder as argument)
Exact quantities are written as strings "p/q"; declared masses as decimal strings.
"""
import hashlib
import json
import os
import sys
from fractions import Fraction

FOLDER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, FOLDER)

import mpmath as mp  # noqa: E402

import spectrum_defs as d  # noqa: E402

OUT_JSON = os.path.join(FOLDER, "sm_light_spectrum_v1.json")
OUT_SHA = os.path.join(FOLDER, "sm_light_spectrum_v1.sha256.json")
SCHEMA = "wave25-A-sm-light-spectrum/1"


def fs(x):
    """Exact Fraction to a 'p/q' or 'p' string."""
    if x.denominator == 1:
        return str(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def mps(x, digits=15):
    return mp.nstr(mp.mpf(x), digits)


def mpfrac(x):
    """Exact Fraction to an mpf at the current precision."""
    return mp.mpf(x.numerator) / x.denominator


def species_entries():
    out = []
    dh_unit = d.spinor_dh_units_alpha_over_pi_per_nc_q2()
    for sp_ in d.DIRAC_SPECIES:
        w = d.nc_q2(sp_)
        w4 = d.nc_q4(sp_)
        out.append({
            "name": sp_["name"],
            "kind": sp_["kind"],
            "N_c": fs(Fraction(sp_["nc"])),
            "Q": fs(sp_["q"]),
            "N_c_Q2": fs(w),
            "N_c_Q4": fs(w4),
            "mass_GeV": sp_["mass_gev"],
            "mass_scheme": sp_["scheme"],
            "S1_class": "integrated_out" if d.is_integrated(sp_) else "dynamical",
            "borderline_flag": bool(d.is_borderline(sp_)),
            "status": "DECLARED_MASS_NOT_CROSS_CHECKED",
            "DH_units_alpha_over_pi_over_m2": {k: fs(v * w) for k, v in dh_unit.items()},
            "EH_units_alpha2_over_m4": {
                "c1": fs(d.EH_C1_PER_NCQ4 * w4),
                "c2": fs(d.EH_C2_PER_NCQ4 * w4),
            },
            "photon_threshold_weight_N_c_Q4": fs(w4),
            "photon_threshold_function": "bw_sigma_hat (Breit-Wheeler, units alpha^2/m^2)",
        })
    return out


def heavy_numeric_totals():
    """Mass-dependent totals over the integrated-out Dirac set (declared masses)."""
    dh_unit = d.spinor_dh_units_alpha_over_pi_per_nc_q2()
    totals = {}
    with mp.workdps(30):
        for key in ["RF2", "RicciFF", "RiemFF", "divF2"]:
            acc = mp.mpf(0)
            for sp_ in d.DIRAC_SPECIES:
                if d.is_integrated(sp_):
                    acc += mpfrac(d.nc_q2(sp_)) * mpfrac(dh_unit[key]) / mp.mpf(sp_["mass_gev"]) ** 2
            totals[key] = mps(acc)
        for key, unit in [("c1", d.EH_C1_PER_NCQ4), ("c2", d.EH_C2_PER_NCQ4)]:
            acc = mp.mpf(0)
            for sp_ in d.DIRAC_SPECIES:
                if d.is_integrated(sp_):
                    acc += mpfrac(d.nc_q4(sp_)) * mpfrac(unit) / mp.mpf(sp_["mass_gev"]) ** 4
            totals[key] = mps(acc)
    return totals


def build():
    s = d.sums()
    obj = {
        "schema": SCHEMA,
        "unit": "Wave 25 Lane A, Unit 1: SM light-spectrum declaration and one-loop inputs",
        "scope": {
            "in": ["21 charged Dirac species (leptons N_c=1, quarks N_c=3)", "DH spinor coefficients, BDS08 eq. (1.6)", "EH c1, c2 per N_c Q^4 from the Schwinger expansion (checked in controls)", "Breit-Wheeler threshold function per species"],
            "out": ["W+- (OPEN, no coefficient)", "photon and graviton self-loops (OPEN)", "light-quark non-perturbative loops (OPEN)", "pole versus MS-bar conversion (OPEN)"],
        },
        "ir_scheme": {
            "id": "S1-threshold-split",
            "mu_IR_GeV": d.MU_IR_GEV,
            "rule": "m_f >= mu_IR: integrated out, DH and EH enter the low-energy Wilson sum; m_f < mu_IR: dynamical, threshold spectral functions only",
            "validity": "DH and EH are heavy-mass expansions, valid for photon energy E << m_f",
            "alternatives": ["S2 mu_IR = 2 GeV", "S3 all species integrated out"],
        },
        "normalization": {
            "M_Pl_GeV_non_reduced": d.M_PL_GEV,
            "G_GeV_minus2": mps(d.g_from_m_pl(), 10),
            "lambda_to_gap": "M_gap = M_Pl * sqrt(lambda), lambda = G M_gap^2",
            "alpha_definition": "alpha = e^2 / (4 pi)",
            "check_1_over_1600_GeV": mps(d.m_gap_from_lambda(mp.mpf(1) / 1600), 8),
            "check_1_over_100_GeV": mps(d.m_gap_from_lambda(mp.mpf(1) / 100), 8),
        },
        "dirac_species": species_entries(),
        "dh_spinor_basis": {
            "action": "L = 1/(180 (4 pi)^2 m^2) [5 R F^2 - 26 R_mn F^mu_a F^nu^a + 2 R_mnab F^mn F^ab + 24 (div F)^2], e absorbed in F",
            "per_unit_N_c_Q2_units_alpha_over_pi_over_m2": {k: fs(v) for k, v in d.spinor_dh_units_alpha_over_pi_per_nc_q2().items()},
            "source": "BDS08 eq. (1.6), arXiv:0812.4849",
            "sign_convention": "BDS08 sign; the magnitudes match the commonly quoted DH80 values with a uniform sign flip (recorded in decisions.tsv)",
        },
        "eh_spinor": {
            "per_unit_N_c_Q4_units_alpha2_over_m4": {"c1": fs(d.EH_C1_PER_NCQ4), "c2": fs(d.EH_C2_PER_NCQ4)},
            "source": "Heisenberg-Euler form, verified in controls.json by Schwinger proper-time expansion",
        },
        "sums_exact": {
            "n_dirac_species": s["n_dirac_species"],
            "sum_N_c": fs(Fraction(s["sum_nc"])),
            "sum_N_c_Q2": fs(s["sum_nc_q2"]),
            "sum_N_c_Q4": fs(s["sum_nc_q4"]),
            "heavy_names_S1": s["heavy_names"],
            "light_names_S1": s["light_names"],
            "heavy_sum_N_c_Q2": fs(s["heavy_sum_nc_q2"]),
            "heavy_sum_N_c_Q4": fs(s["heavy_sum_nc_q4"]),
            "light_sum_N_c_Q2": fs(s["light_sum_nc_q2"]),
            "light_sum_N_c_Q4": fs(s["light_sum_nc_q4"]),
        },
        "heavy_numeric_totals_declared_masses": heavy_numeric_totals(),
        "sector_status": {
            "charged_Dirac_fermions": "PASS_EXACT (units as above)",
            "W_plus_minus": "OPEN (no sourced spin-1 DH or EH coefficient)",
            "neutral_species": "ZERO_DECLARED (nu, Z, H, gluons, photon at tree level)",
            "charged_physical_scalars": "NONE_IN_SM (charged Goldstones eaten)",
            "photon_and_graviton_self_loops": "OPEN",
        },
        "verdict": "HOLD_FULL_SM_SPECTRUM: fermion sector PASS, W sector OPEN",
        "not_claimed": ["L1-d certification", "matched Wilson boxes", "common certificate", "SM positive control", "LINK1-PASS", "any physical reach"],
        "sources": [
            {"id": "BDS08", "ref": "arXiv:0812.4849", "local": "sources/arxiv_0812_4849/fulltext.txt", "sha256": "358daac63ce2a824068e1a2fe3fe2b122e2fd87ad5ee9b1a8a993a6739398322"},
            {"id": "BW34", "ref": "Breit and Wheeler, Phys. Rev. 46 (1934) 1087"},
            {"id": "SCH51", "ref": "Schwinger, Phys. Rev. 82 (1951) 664"},
            {"id": "PDG24", "ref": "Particle Data Group 2024, masses declared not cross-checked"},
            {"id": "W24E", "ref": "Wave 24 track 24E normalization (erratum 60 window)"},
        ],
    }
    return obj


def write_all():
    obj = build()
    text = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False, ensure_ascii=True) + "\n"
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        fh.write(text)
    with open(OUT_JSON, "rb") as fh:
        raw = fh.read()
    rec = {
        "schema": "wave25-A-sha256-record/1",
        "file": "sm_light_spectrum_v1.json",
        "sha256": hashlib.sha256(raw).hexdigest(),
        "bytes": len(raw),
    }
    with open(OUT_SHA, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, indent=2, sort_keys=True, allow_nan=False) + "\n")
    return rec


if __name__ == "__main__":
    print(json.dumps(write_all(), indent=2, sort_keys=True))
