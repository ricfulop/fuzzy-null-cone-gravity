"""Energy conversion and illustrative EFT sizes without island data."""
import json
from math import log10
from pathlib import Path

HBARC_GEV_KM = 1.973269804e-19
GAPS_GEV = {"illustrative_string": 1e16, "unreduced_Planck": 1.22089e19}
LAB_GEV = 1e4
CURVATURE_LENGTH_KM = 10.0
WAVE_1KHZ_GEV = 4.135667696e-21
COEFFICIENTS = (
    ("g0", 6, "R^4", "constant MHV contact"),
    ("g2", 10, "D^4 R^4", "(s^2+t^2+u^2) MHV contact"),
    ("g3", 12, "D^6 R^4", "stu MHV contact"),
    ("g4", 14, "D^8 R^4", "(s^2+t^2+u^2)^2 MHV contact"),
    ("a3", 4, "R^3", "all-equal three-point helicity"),
    ("f0", 6, "R^4", "independent all-plus four-point contact"),
)


def data():
    rscale = HBARC_GEV_KM / CURVATURE_LENGTH_KM
    obs = {}
    for name,p,operator,basis in COEFFICIENTS:
        row = {"power": p, "operator_symbol": operator, "amplitude_basis": basis}
        row["log10_fractional_for_unit_coefficient"] = {
            label: {tag: p*(log10(energy)-log10(mass)) for tag,mass in GAPS_GEV.items()}
            for label,energy in {"lab_kinematic_10TeV": LAB_GEV,
                                 "binary_10km_single_scale": rscale}.items()
        }
        row["high_gap_status"] = "UNMEASURABLE"
        obs[name] = row
    sensitivity = {"cubic_model_1_km":17.1,"cubic_model_2_km":11.1,"quartic_model_km":18.3}
    return {
        "independent_of_membership": True,
        "gaps_GeV": GAPS_GEV,
        "gravity_assumptions": "Local weak-curvature EFT with E well below M, unit Wilson coefficients for sizes and no secular enhancement assumed.",
        "scattering_energy_GeV": LAB_GEV,
        "binary_curvature_length_km": CURVATURE_LENGTH_KM,
        "wave_1kHz_GeV": WAVE_1KHZ_GEV,
        "coefficient_maps": obs,
        "current_curvature_example": {
            "preprint": "https://www.alphaxiv.org/abs/2610.36728",
            "GW_event": "GW230627_015337",
            "90_percent_length_limits_km": sensitivity,
            "associated_inverse_lengths_GeV": {k: HBARC_GEV_KM/l for k,l in sensitivity.items()},
            "reach_label": "MEASURABLE-ONLY-IF-M-BELOW",
            "threshold_rule": "M <= (hbar c / length_limit) * |c_operator|^(1/p), after operator matching and subject to EFT validity.",
        },
        "planned_ET_proxy": {
            "preprint": "https://www.alphaxiv.org/abs/2511.07520",
            "verified_scope": "Phenomenological PN forecast, not a coefficient-specific reach or a forecast for all higher-curvature orders.",
            "illustrative_fractional_precision": 1e-4,
            "illustrative_10km_unit_coefficient_gap_GeV": {
                name: rscale*10**(4/p) for name,p,_,_ in COEFFICIENTS
            },
        },
        "matter_rows": "Absent. No photon or gauge contact coefficient or sensitivity is assigned.",
        "link4": "No derived high-power test of these coefficients for the illustrative string or Planck gap.",
    }


if __name__ == "__main__":
    Path(__file__).with_name("observable_map.json").write_text(json.dumps(data(),indent=2,allow_nan=False)+"\n")
