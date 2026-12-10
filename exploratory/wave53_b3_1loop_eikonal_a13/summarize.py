"""Reduce the Spark payloads into the frozen gate and concise diagnostics."""
from collections import defaultdict
import json
import math
from pathlib import Path

from verdict import DESIGN, classify

HERE = Path(__file__).resolve().parent
RESULTS = HERE/"results"
REF = {"alpha":1000.0,"mass":math.sqrt(0.4),"b_over_rs":1.0}


def load(name, default=None):
    path = RESULTS/f"{name}.json"
    return json.loads(path.read_text()) if path.exists() else default


def write(name, value):
    (RESULTS/f"{name}.json").write_text(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+"\n")


def summarize_cuts(packets):
    rows = [anchor for packet in packets for anchor in packet["anchors"]]
    if not rows:
        return {}
    tol = DESIGN["loop"]["relative_resolution"]
    qualified = [row for row in rows if row["resolution"] <= tol]
    exact_ref = next(row for row in rows if all(math.isclose(row[k],v) for k,v in REF.items()))
    narrow = [row for row in qualified if row["alpha"] == 1000]
    original_negatives = [row for row in qualified if row["conventions"]["inherited_w50"]["upper"] < 0]
    norm_tol = math.log1p(DESIGN["loop"]["singular_excess_tolerance"])
    conventions = {}
    for name in exact_ref["conventions"]:
        eligible = [row for row in qualified if row["conventions"][name]["upper"] is not None
                    and (name != "planar_s_exponent" or row["all_resolution"] <= tol)]
        def score(row, key):
            return row["conventions"][name][key]
        worst = min(eligible,key=lambda row:score(row,"upper"))
        conventions[name] = {
            "resolved_anchors":len(eligible),
            "negative_delays":sum(score(row,"upper")<0 for row in eligible),
            "remaining_of_w50_witnesses":sum(score(row,"upper")<0 for row in original_negatives
                                            if row in eligible),
            "positive_log_norms":sum(score(row,"log_norm_squared")>norm_tol for row in eligible),
            "positive_log_norms_alpha_1000":sum(score(row,"log_norm_squared")>norm_tol
                                                for row in narrow if row in eligible),
            "worst_upper":score(worst,"upper"),
            "worst_upper_anchor":{k:worst[k] for k in REF},
            "reference":exact_ref["conventions"][name],
        }
    return {
        "anchor_count":len(rows),"resolved_anchors":len(qualified),"nodes":packets[0]["nodes"],
        "conventions":conventions,"reference":exact_ref,
        "toy_im_scaled_min":min(row["toy_im_scaled"] for row in qualified),
        "quantum_mismatch_min":min(row["quantum_mismatch_min"] for row in qualified),
        "quantum_mismatch_max":max(row["quantum_mismatch_max"] for row in qualified),
        "tree_im_reference":exact_ref["tree_im_max"],
        "tree_im_nonzero":sum(row["tree_im_max"]>1e-15 for row in qualified),
        "tree_im_max":max(row["tree_im_max"] for row in qualified),
        "available_projected_transition_max":max(row["projected_inelastic_max"] for row in qualified),
        "min_born_gram_eigenvalue":min(row["born_gram_min_eigenvalue"] for row in qualified),
        "gram_recovery_error_max":max(row["gram_recovery_error"] for row in qualified),
    }


def summarized_cell(rows, key):
    worst = min(rows,key=lambda row:row[key]["minimum_upper"])
    return {
        "mass_cells":len(rows),
        "resolved_negative_cells":sum(row[key]["minimum_upper"]<0 for row in rows),
        "resolved_positive_cells":sum(row[key]["minimum_lower"]>0 for row in rows),
        "resolved_negative_impacts":sum(row[key]["resolved_negative_impacts"] for row in rows),
        "resolved_positive_impacts":sum(row[key]["resolved_positive_impacts"] for row in rows),
        "worst":{k:worst[k] for k in ("alpha","mass","mu_squared")} | worst[key],
    }


def summarize_shapiro(packets):
    groups = defaultdict(list)
    rows = []
    for alpha_row in packets:
        for cell in alpha_row:
            for record in cell.get("rows", []):
                row = {"alpha":cell["alpha"],"mu_squared":cell["mu_squared"]} | record
                rows.append(row)
                groups[cell["mu_squared"]].append(row)
    if not rows:
        return {}
    summary = []
    for mu, sample in sorted(groups.items()):
        band = [row for row in sample if 1.65<=row["alpha"]<=2.45]
        negatives = [row for row in band if row["full"]["minimum_upper"]<0]
        summary.append({"mu_squared":mu, "full":summarized_cell(sample,"full"),
                        "subtracted":summarized_cell(sample,"subtracted"),
                        "ir_bump_window_resolved_negatives":len(negatives),
                        "ir_bump_window_negative_alpha_envelope":
                            [min(r["alpha"] for r in negatives),max(r["alpha"] for r in negatives)]
                            if negatives else []})
    return {"rows":len(rows),
            "stencil_exclusions":[c for packet in packets for c in packet if c.get("excluded_pole")],
            "regulators":summary,"full":summarized_cell(rows,"full"),
            "subtracted":summarized_cell(rows,"subtracted")}


def summarize_disk(rows):
    if not rows:
        return {}
    from disk import secants
    passed = [r for r in rows if r.get("both_contours")]
    drift = [r["worst_mesh_drift"] for r in passed]
    secant_data = secants(passed) if len(passed)>1 else {}
    overshoots = []
    for group, formulas in secant_data.items():
        for name, record in formulas.items():
            for sector, slopes in record["slopes"].items():
                for i, slope in enumerate(slopes):
                    if slope >= 2:
                        overshoots.append({"group":group,"prescription":name,"sector":sector,
                                           "interval":record["s_grid"][i:i+2],"slope":slope})
    return {"energies":[r["energy"] for r in passed],
            "both_contours":len(passed)==len(rows),
            "worst_mesh_drift":max(drift) if drift else None,
            "not_evaluated":[r for r in rows if "error" in r],
            "secants":secant_data,"secant_overshoots":overshoots}



def summarize_angular(packets):
    rows = [dict(alpha=packet["alpha"]) | row for packet in packets for row in packet["partial_waves"]]
    if not rows:
        return {}
    worst = min(rows,key=lambda row:row["toy_minus_cut_min_eigenvalue"]+row["difference_error"])
    return {
        "partial_wave_blocks":len(rows),
        "levels":packets[0]["levels"],
        "max_two_j":packets[0]["max_two_j"],
        "deficits_resolved":sum(row["toy_minus_cut_min_eigenvalue"]+row["difference_error"]<0 for row in rows),
        "gram_min_eigenvalue":min(row["cut_min_eigenvalue"] for row in rows),
        "max_transition_probability":max(row["max_transition_probability"] for row in rows),
        "worst_toy_optical_deficit":worst,
    }


def summarize_contour(rows):
    if not rows:
        return {}
    counts = {f"{kind}_{axis}":sum(r["kind"]==kind and r["axis"]==axis for r in rows)
              for kind in ("full","subtracted") for axis in ("alpha","mu_squared")}
    full = [row for row in rows if row["kind"]=="full" and row["axis"]=="mu_squared" and row["fixed"]>1]
    record = min(full,key=lambda r:r["zero"]) if full else None
    return {"counts":counts,"refined_brackets":len(rows),"lowest_bump_regulator":record,
            "worst_absolute_root_residual":max(abs(r["at_zero"]["minimum_raw"]) for r in rows)}

def build():
    cuts = summarize_cuts(load("cuts", []))
    ir = summarize_shapiro(load("shapiro", []))
    raw_species = load("species", [{}])[0]
    disk = summarize_disk(load("disk", []))
    evidence = {
        "loop":{key:cuts[key] for key in ("anchor_count","nodes","resolved_anchors") if key in cuts}
               | {key:False for key in DESIGN["loop"]["required"]},
        "certified_tree_order_optical_obstruction":False,
        "shapiro_subtracted_causality":bool(ir) and ir["subtracted"]["resolved_negative_cells"]==0,
        "species_threshold_map":raw_species.get("species_threshold_map",False),
        "disk":disk if disk.get("worst_mesh_drift") is not None else {},
    }
    summary = {"cuts":cuts,"shapiro":ir,"disk":disk,
               "angular_cut":summarize_angular(load("angular_cut",[])),
               "shapiro_sign_roots":summarize_contour(load("contour",[]))}
    return summary, {"evidence":evidence,"verdict":classify(evidence)}


if __name__ == "__main__":
    summary, verdict = build()
    write("summary",summary)
    write("verdict",verdict)
    print(verdict["verdict"])
