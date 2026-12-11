"""Build the frozen gate's compact evidence from scoped result files."""
import json
from pathlib import Path

from verdict import digest, load

ROOT = Path(__file__).resolve().parent


def assemble():
    data = {name: load(ROOT/"results"/(name+".json"))
            for name in ("s1","s2","s3","lean","pins")}
    design = load(ROOT/"design_gate.json")
    shifts = data["s1"]["shifts"]
    rows = [r for r in data["s2"]["schwinger"]
            if r["tower"] == "Z3_quotient_4D" and r["dps"] == 120 and r["level"] == 1800]
    controls = data["s2"]["symmetric_square"]["negative_terms"] == 0 and all(
        row["positive_control_log10"] > row["detuned_abs_log10"] >
        row["positive_control_log10"]-15 for row in rows)
    r = data["s2"]
    primary = [r0 for name,r0 in data["s3"]["fits"].items() if name != "rd_om_BAO"]
    modelrows = {}
    for model in design["models"]:
        local = model in ("rigid", "thawing")
        shifts_early = [abs(x) for ds in primary for x in ds[model]["early_H2_fractional_shift"]]
        modelrows[model] = dict(derived=model == "rigid", full_likelihood=False,
                                early_eft=local and max(shifts_early)<=.02, locality=local,
                                couplings_fixed=local, electron_delta_a=0,
                                casimir_fraction=0, microscope_eta=0,
                                p_value=min(ds[model]["p_value"] for ds in primary))
    lean = {k:v for k,v in data["lean"].items() if k not in ("records","axiom_output")}
    return {
        "schema":design["schema"], "sha256":{f:digest(ROOT,f) for f in design["source_files"]},
        "s1":dict(global_identity=shifts["global_max_residual"] == 0,
                  flux_identity=shifts["flux_max_residual"] == 0,
                  decades=shifts["sweep_decades"], shift_residual=max(shifts["global_max_residual"],
                                                                     shifts["flux_max_residual"]),
                  phase_max_ratio=data["s1"]["phase_max_ratio"]),
        "s2":dict(integer_levels=r["all_shells_integral_mod8_through_level_2000"],
                  tachyon_free=all(test["S"]<1e-40 and test["T"]<1e-40
                                   for test in r["modular_spot_checks"].values()),
                  triality_matched=False,
                  supertrace=r["leading_4d_quarter_shells"][0], mismatch_absorbed=False,
                  dps=120, level=1800, dex={row["tau2"]:row["cancellation_dex"] for row in rows},
                  convergence_dex={row["tau2"]:row["relative_difference_to_level_2000_dex"] for row in rows},
                  controls=controls),
        "s3":modelrows,
        "s4":dict(lean,pins=data["pins"]["verified"],vbm_writes=data["pins"]["vbm_writes"]),
    }


if __name__ == "__main__":
    print(json.dumps(assemble(),indent=2))
