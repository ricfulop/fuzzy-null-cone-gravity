"""Run upstream numerical engines in separate interpreter namespaces."""
from decimal import Decimal
from fractions import Fraction
from itertools import product
import json
import math
from pathlib import Path
import sys


LANES = {
    "desert": "wave51_unified_desert_cosmo_r5",
    "audit": "wave51_audit_x_unified_desert_cosmo_r5",
    "horizon": "wave51_horizon_page_5pt_r3",
    "species": "wave50_audit_x_cinf_eikonal_3pm",
    "cinf": "wave49_cinf_eikonal_3pm_bridge",
    "matter": "wave47_fermionscat_r2_clean_sm48_w261r2",
}


def read(root, group, name):
    return json.loads((root / "exploratory" / LANES[group] / "results" / (name + ".json")).read_bytes())


def activate(root, lane):
    sys.path.insert(0, str(root / "exploratory" / LANES[lane]))


def desert(root):
    activate(root, "desert")
    from flow import box_point
    evidence = read(root, "desert", "evidence")
    control = evidence["rge"]["controls"]["degenerate_rQD1_cube"]
    boxes = read(root, "desert", "spark_boxes")["3"]
    for ratio, rows, offsets in (
        (12, boxes, [(0, 0, 0), *product((-3, 3), repeat=3)]),
        (1, control, [(0, 0, 0), *product((-3, 3), repeat=3)]),
    ):
        for offset in offsets:
            row = box_point(offset, r_qd=ratio)
            archived = next(r for r in rows if r["offsets"] == list(offset))
            keys = ("M_U", "M_D", "M_Q", "min_lambda_H")
            if not all(math.isclose(row[key], archived[key], rel_tol=5e-7) for key in keys):
                raise ValueError(f"Desert boundary replay drift for {ratio}, {offset}")
            yield {"ratio": ratio, "offsets": offset, **{key: row[key] for key in keys}}


def reheating(root):
    activate(root, "desert")
    from flow import phi1_state_record, solve
    from cosmology import wall_result
    from decay import _rank2_vl_widths_and_fcnc
    from kinetic import run as run_kinetics
    from model import P
    import reheating as engine

    solve_once = engine.solve_once
    fallback_count = 0

    def solve_reheating(*args, **kwargs):
        nonlocal fallback_count
        try:
            return solve_once(*args, **kwargs)
        except RuntimeWarning as warning:
            if (kwargs.get("g22_norm") != 0.0 or kwargs.get("method", "BDF") != "BDF"
                    or "divide by zero" not in str(warning)):
                raise
            fallback_count += 1
            return solve_once(*args, **(kwargs | {"method":"LSODA"}))

    engine.solve_once = solve_reheating

    evidence = read(root, "desert", "evidence")
    m_d, m_q = (evidence["rge"][k] for k in ("M_D", "M_Q"))
    _, central = solve(include_relevant=True)
    params, params_sha = phi1_state_record(central)
    rh = engine.run(central, m_d, m_q)
    stress = rh["tfrag_2to2_sensitivity"]
    rank = _rank2_vl_widths_and_fcnc(m_d, m_q, P["y_mix"])
    yield {
        "rank": {k: rank[k] for k in ("q_width_matrix_eigenvalues_GeV", "d_width_matrix_eigenvalues_GeV")},
        "reheat": {
            "quadrature": rh["quadrature_verification"],
            "no_2to2_LSODA_fallback_calls": fallback_count,
            "stress": stress["rows"] + [stress["no_2to2_control"]],
            "wall": wall_result(rh, m_d, m_q),
        },
        "kinetics": {
            "four_way_relative_spread": run_kinetics(params, params_sha, rh, m_d, m_q)["four_way_relative_spread"]
        },
    }


def offshell(root):
    activate(root, "audit")
    from kinetic_audit import evaluate

    evidence = read(root, "desert", "evidence")
    path = root / "exploratory" / LANES["desert"] / "design_gate.json"
    gate = json.loads(path.read_bytes())
    mode = "RIS_crossed_CP_normalized"
    answer = evaluate(evidence, gate, modes=(mode,))[mode]
    yield answer


def amd(root):
    activate(root, "desert")
    from verdict import _load_pinned_amd01_gate

    gate, bounds = _load_pinned_amd01_gate()
    evidence = read(root, "desert", "evidence")["eft"]
    h3 = read(root, "horizon", "spark_payload")["h3"]["gate"]
    cinf = read(root, "cinf", "eft")
    for family, rows in (("desert_1x", evidence["live_scores"]),
                         ("desert_2x", evidence["live_scores_2x"]),
                         ("negative", evidence["controls"]),
                         ("horizon", [u for r in h3["rungs"] for u in r["units"].values()]),
                         ("cinf", [u for r in cinf["admissible_rungs"] + cinf["rejected_rungs"]
                                   for u in r["units"].values()])):
        for index, row in enumerate(rows):
            payload = row.get("coefficient_payload", row.get("parameters"))
            answer = gate.evaluate_uv_vacuum(payload, bounds=bounds)
            expected = row.get("native_status", row["status"])
            if answer["status"] != expected:
                raise ValueError(f"AMD-01 {family} {index}: {answer['status']} vs {expected}")
            if family != "negative" and any(Decimal(payload[key]) != 0 for key in ("c_hh", "c_R2")):
                raise ValueError("Nonzero protected Wilson channel")
            measured = {"family": family, "index": index, "status": expected}
            if answer.get("min_coupled_margin") is not None:
                measured["coupled_margin"] = answer["min_coupled_margin"]
            yield measured


def horizon(root):
    activate(root, "horizon")
    from h1_cavity import row
    from klt_four import fixed_level
    from trace_counting import c_log_rows

    archived = read(root, "horizon", "spark_payload")
    rotation = [row(r["A"]) for r in archived["h1"]["rotation"]]
    for old, new in zip(archived["h1"]["rotation"], rotation, strict=True):
        for key in ("comm_defect", "adapted_intertwiner_defect", "closed_form_defect", "leakage"):
            if not math.isclose(old[key], new[key], rel_tol=1e-9):
                raise ValueError(f"Horizon defect replay drift at {new['A']} {key}")
    fixed = []
    for n in range(1, 6):
        blocks, diagnostics = fixed_level(n)
        if not all(block["psd_exact"] for block in diagnostics):
            raise ValueError(f"Indefinite KLT residue at level {n}")
        prior = archived["h2"]["four"]["fixed"][n-1]["blocks"]
        if [(b["exact"], b["states"]) for b in blocks] != [(b["exact"], b["states"]) for b in prior]:
            raise ValueError(f"KLT residue replay drift at level {n}")
        fixed.extend(blocks)
    block = fixed[2]
    a, b = map(Fraction, block["exact"][0])
    c, d = map(Fraction, block["exact"][1])
    # The exact Gram-data normalization squares for gg and pp are 10/3 and 4/3.
    determinant = (a*d-b*c)*Fraction(40, 9)
    if len(fixed) != 50 or determinant != Fraction(1, 72):
        raise ValueError("Invalid KLT determinant or block coverage")
    scales = archived["scale"]
    w48_anchor = scales["lambda_GeV"]["292"]
    cinf_anchor = scales["prior"] * math.sqrt(411/292)
    calibration = {
        "W48_W292_GeV": w48_anchor,
        "W48_W411_GeV": w48_anchor * math.sqrt(292/411),
        "Cinf_W292_GeV": cinf_anchor,
        "Cinf_W411_GeV": cinf_anchor * math.sqrt(292/411),
    }
    yield {"calibration":calibration,"exact_psd_blocks": len(fixed), "determinant": str(determinant),
           "rotation": rotation, "counting": c_log_rows([2**n for n in (21, 22, 23, 24)])}


def species(root):
    activate(root, "species")
    from spark_probe import task_species, _tau2, _mods

    for alpha in (10.5, 20.5, 40.5, 60.5, 100.5, 150.5, 200.5, 300.5, 500.5, 700.5, 1000.5):
        if alpha < 100.5:
            _, e1, _, _ = _mods()
            lower, upper = (_tau2(alpha,n) for n in (125,250))
            _, a, b = e1._species_alpha_worker((alpha,lower,upper))
            yield {"alpha":alpha,"levels":[125,250],"roots":[a,b]}
        else:
            yield task_species(alpha)


JOBS = {f.__name__: f for f in (desert, reheating, offshell, amd, horizon, species)}

if __name__ == "__main__":
    for result in JOBS[sys.argv[1]](Path(sys.argv[2]).resolve()):
        print("W52_RESULT", json.dumps(result, sort_keys=True, allow_nan=False), flush=True)
