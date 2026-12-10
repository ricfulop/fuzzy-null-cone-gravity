"""Run the frozen target reducer on one isolated altered record per vector."""
from copy import deepcopy
from decimal import Decimal, localcontext
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from probe_a import AMD, HERE, RESULTS, TARGET, extract, read, run, write

CLOSURE = "UNIFIED_DESERT_COSMO_R5_UNCONDITIONAL_CLOSURE"
FRAG = "incoherent_fragmented"
COH = "coupled_oscillating_condensate"


def digest(obj, compact=True):
    if compact:
        blob = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    else:
        blob = (json.dumps(obj, sort_keys=True, separators=(",", ":")) + "\n").encode()
    return hashlib.sha256(blob).hexdigest(), len(blob)


def rescore(lane, rows):
    child = """
import json, sys
from verdict import _load_pinned_amd01_gate
gate, bounds = _load_pinned_amd01_gate()
rows = json.load(open(sys.argv[1]))
out = []
for row in rows:
    result = gate.evaluate_uv_vacuum(row["coefficient_payload"], bounds=bounds)
    out.append(result)
print(json.dumps(out))
"""
    scratch = lane / "altered_scores.json"
    write(scratch, rows)
    results = json.loads(run([sys.executable, "-B", "-c", child, str(scratch)], lane).stdout)
    for row, live in zip(rows, results, strict=True):
        status = live["status"]
        row["native_status"] = status
        row["status"] = {"REJECT_SINGLE_CHANNEL": "EXCLUDED", "REJECT_COUPLED_SDP": "EXCLUDED"}.get(status, status)
        row["coupled_margin"] = live["min_coupled_margin"]


def legacy(code, doc, lane):
    decay = doc["rge"]["decay"]
    rge = doc["rge"]
    coverage = rge["two_loop_coverage_manifest"]
    frag = doc["cosmology"]["reheating"]["regimes"][FRAG]
    kinetic = doc["kinetics"]
    eft = doc["eft"]
    one, two = eft["live_scores"], eft["live_scores_2x"]
    if code == "T1":
        next(row for row in one if row["rung"] == "sub_S")["coefficient_payload"]["g_2"] = "-100000000"
    elif code in {"T2", "E07", "E08", "E09"}:
        frag["G_LD_broken_eq_GeV"] *= 1e-4 if code == "E09" else 0
        frag["Gamma_total_eq_GeV"] = sum(frag[k] for k in frag if k.startswith("G_") and k.endswith("_eq_GeV"))
        if code == "T2":
            frag["H_eq_GeV"] = 0
    elif code == "T3":
        kinetic["phi1_state"]["y_nu1"] *= 1.01
    elif code in {"T4", "E01", "E02", "E03"}:
        for name, phase in coverage["oracle_phase_vectors"].items():
            if code in {"T4", "E03"}:
                for key in ("reported_max_err", "closure_s1", "closure_s2"):
                    phase[key] = 0.0
            for key in ("oracle_beta_1loop", "engine_beta_1loop", "oracle_beta_2loop", "engine_beta_2loop"):
                if code == "E03":
                    phase[key] = [1.0] * len(phase[key])
                if name == "FULL_UV" and key.endswith("_2loop"):
                    if key.startswith("oracle") and code in {"E01", "E02"}:
                        phase[key][0] += 1e-6 if code == "E01" else 1e-3
                    elif key.startswith("engine") and code == "E02":
                        phase[key][0] += 1e-3
        if code in {"T4", "E03"}:
            coverage["oracle_max_err"] = 0
        rge["two_loop_coverage_sha256"] = digest(coverage)[0]
    elif code == "E04":
        originals = {(r["rung"], r["baseline"], r["unit"]): r for r in one}
        with localcontext() as ctx:
            ctx.prec = 37
            for row in two:
                first = originals[(row["rung"], row["baseline"], row["unit"])]
                for key in ("c_R2F2", "c_hpsi"):
                    row["coefficient_payload"][key] = first["coefficient_payload"][key]
                if row["rung"] == "sub_S":
                    key = "c_hpsi"
                    row["coefficient_payload"][key] = str(Decimal(row["coefficient_payload"][key]) * (1 + Decimal(2) ** -52))
        rescore(lane, two)
    elif code in {"E05", "E06"}:
        row = next(r for r in two if r["rung"] == "MU" and r["baseline"] == "W49-CINF" and r["unit"] == "dimensionless_M")
        row["coefficient_payload"]["g_2"] = "-100000000"
        if code == "E06":
            rescore(lane, [row])
    elif code in {"E10", "E11"}:
        kinetic["Delta_N_eff_3gen_full_FD_frag"] = 0.5 if code == "E10" else 1e-3
        if code == "E11":
            kinetic["Delta_N_eff_3gen_distributed_frag"] = 1e-3
    elif code in {"E12", "E13"}:
        decay["charm_phi1_fcnc_ratio"] = 0.5 if code == "E12" else 2.0
    elif code in {"E14", "E15", "E16"}:
        rows = [row for row in one + two if row["rung"] == "sub_S"]
        for row in rows:
            if code == "E16":
                row["integrated_masses"] = [m for m in row["integrated_masses"] if m["field"] != "S"]
            else:
                row["scale_GeV"] = 9e7
                row["coefficient_payload"]["M_s"] = "90000000"
        if code == "E15":
            rescore(lane, rows)
    elif code in {"E17", "E18"}:
        controls = rge["controls"]
        for row in controls["degenerate_rQD1_cube"]:
            row["M_U"] *= 2
        if code == "E17":
            sha, size = digest(controls, compact=False)
            doc["spark_manifest"]["files"]["spark_controls.json"].update(sha256=sha, bytes=size)
    else:
        raise ValueError(code)


def level3(code, doc, card, boxes):
    reheat = doc["cosmology"]["reheating"]
    if code == "F01":
        decay = doc["rge"]["decay"]
        decay["q_singular_values"] = [2 * y for y in decay["q_singular_values"]]
    elif code == "F02":
        stress = reheat["tfrag_2to2_sensitivity"]
        stress["rel_spread"] = 0.95
        stress["no_2to2_control"]["T_frag_GeV"] *= 10
    elif code == "F03":
        reheat["g22_kinematic_closure_enforced"] = False
    elif code == "F04":
        reheat["quadrature_verification"].update(bose_max_rel_err=0.0, osc_max_rel_err=0.0)
    elif code == "F05":
        pillar = card["cross_pillar_continuity"]["horizon_page_5pt_pillar"]
        for key in pillar:
            if "commit" in key:
                pillar[key] = "0" * len(pillar[key])
    elif code == "F06":
        boxes["3"][17]["min_lambda_H"] *= 2
    elif code == "F07":
        doc["cosmology"]["wall"]["histories"]["fragmented"]["T_form_GeV"] *= 10
    elif code == "F08":
        card["canonical_parameters"]["y_u_Phi"][1] = 0.075
    elif code == "F09":
        reheat["trajectory"][0]["T_GeV"] = float("nan")
    elif code == "F10":
        doc["kinetics"]["four_way_relative_spread"] = 0.95
    else:
        raise ValueError(code)


def reducer(lane):
    return json.loads(run([sys.executable, "-B", "verdict.py"], lane).stdout)


def execute(repo):
    with TemporaryDirectory(prefix="w51-r5-tampers-") as temporary:
        root = Path(temporary)
        extract(repo, root, TARGET, AMD)
        lane = root / TARGET
        results = lane / "results"
        paths = [results / f"{name}.json" for name in ("evidence", "toe_parameter_card", "spark_boxes")]
        baseline = [read(p) for p in paths]
        control = reducer(lane)
        if control["verdict"] != CLOSURE:
            raise RuntimeError(control)
        vectors = [f"T{i}" for i in range(1, 5)] + [f"E{i:02}" for i in range(1, 19)]
        vectors += [f"F{i:02}" for i in range(1, 11)]
        records = {}
        for code in vectors:
            doc, card, boxes = deepcopy(baseline)
            if code.startswith("F"):
                level3(code, doc, card, boxes)
            else:
                legacy(code, doc, lane)
            changed = [p.name for p, before, after in zip(paths, baseline, (doc, card, boxes), strict=True)
                       if before != after]
            if not changed:
                raise RuntimeError(f"No change for {code}")
            for p, obj in zip(paths, (doc, card, boxes), strict=True):
                p.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n")
            outcome = reducer(lane)
            records[code] = {"changed_files": changed, "verdict": outcome["verdict"],
                             "rejected": outcome["verdict"] != CLOSURE, "reason": outcome.get("reason", "")}
        return {"control": control["verdict"], "vectors": records}


if __name__ == "__main__":
    write(RESULTS / "tampers.json", execute(HERE.parents[1]))
