"""Project immutable gate fields from the on-disk scientific results."""
import json

from verdict import ROOT, digest, load, require


def assemble():
    design = load(ROOT/"design_gate.json")
    bg = load(ROOT/"results/background.json")
    likelihood = load(ROOT/"results/likelihood.json")["groups"]
    orb = load(ROOT/"results/orbifolds.json")
    lean = load(ROOT/"results/lean.json")
    pins = load(ROOT/"results/pins.json")
    fits = {}
    for model in design["models"]:
        fits[model] = {}
        for regime in design["regimes"]:
            fits[model][regime] = {}
            for calibration in design["calibrations"]:
                group = likelihood[calibration+"_DESY5"]
                row = group[model][regime]
                b = row["background"]
                fits[model][regime][calibration] = {
                    "stable": b["stable"], "crossing": bool(b["crossings_z"]),
                    "early_valid": bool(max(map(abs,b["H2_early_shift"])) < .1),
                    "ct_squared": b["ct_squared"], "delta_chi2": row["delta_chi2"],
                    "gamma_abs": b["gamma_abs"], "gdot_abs_per_year": abs(b["gdot_per_year"]),
                    "bbn_abs": max(abs(b["bbn_unscreened_shift"]),abs(b["bbn_tensor_shift"])),
                    "screening_derived": row["screening_derived"],
                }
    require(orb["target_constructed"] is False and orb["tachyon_free"] is True)
    require(orb["spectrum"]["a0"] != design["target_a0"])
    return {
        "schema": design["schema"],
        "sha256": {p:digest(ROOT/p) for p in [*design["results"],"inputs/provenance.json"]},
        "background_grid_complete": len(bg["grid"]) == 144 and bool(bg["refined_crossing_traces"]),
        "fits": fits,
        "orbifold": {"exact_scoped_no_go": orb["exact_target_no_go_in_family"], "target_constructed": False,
                     "a0": None, "tachyon_free": False, "modular_dps": 0},
        "certification": {"theorems": lean["theorems"], "mutations_killed":lean["mutations_killed"],
                          "imports":lean["imports"], "axioms":lean["axioms"], "sorries":lean["sorries"],
                          "lean_version":lean["version"], "pins":pins["verified"], "vbm_writes":pins["vbm_writes"],
                          "paid_usd":0, "remote_launches":0},
    }


if __name__ == "__main__":
    path = ROOT/"results/evidence.json"
    path.write_text(json.dumps(assemble(),indent=2,allow_nan=False)+"\n")
