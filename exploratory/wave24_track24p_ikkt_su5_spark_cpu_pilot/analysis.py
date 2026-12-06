# Derived from 6a991340923ad489606612383e025f98d1fc97e7:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/analysis.py
"""Deterministic grade table, phase-decay fits, and checkpoint audit."""
import argparse
from hashlib import sha256
import json
import math

import numpy as np

from blocked import CONF, OBS, block_rule, estimate, jack_error, summary
from kernel.check import grade as kernel_grade
from spark import compare
from storage import DESIGN, OUT, dump, read_checkpoint
from verdict import GATES, verdict

HMC = DESIGN["hmc"]
WARD_SCOPE = DESIGN["model"]["ward_scope"]
ZMAX = CONF["z_max"]


def zscore(delta, se):
    if se > 0:
        return float(delta/se)
    return 0. if delta == 0 else None


def checks_grade(rows):
    if any(v is not None and abs(v) > ZMAX for v in rows.values()):
        return "FAIL"
    return "PASS" if all(v is not None for v in rows.values()) else "OPEN"


def residuals(left, right):
    output = {}
    for name, x in left.items():
        y = right[name]
        output[name] = zscore(x[0] - y[0], math.hypot(x[1], y[1])) if x and y else None
    return output


def paired(left, right):
    if left is None or right is None:
        return dict(grade="OPEN", rows={})
    left_s, right_s = summary(left, .5), summary(right, .5)
    out = {}
    for i, (name, x) in enumerate(left_s["observables"].items(), 1):
        y = right_s["observables"][name]
        if x is None or y is None:
            out[name] = None
            continue
        difference = y[0]-x[0]
        se = float(jack_error(right["leave"][:, i] - left["leave"][:, i]))
        limit = max(CONF["relative_cutoff_tolerance"]*abs(x[0]), ZMAX*se)
        out[name] = dict(shift=difference, SE_paired=se, tolerance=limit,
                         passed=bool(abs(difference) <= limit))
    grade = "PASS"
    if any(row is not None and not row["passed"] for row in out.values()):
        grade = "FAIL"
    elif any(row is None for row in out.values()):
        grade = "OPEN"
    return dict(grade=grade, rows=out)


def doubled(nominal, double):
    if nominal is None or double is None:
        return dict(grade="OPEN")
    baseline = {"phase_complex": nominal["SE_meas"], "phase_real": nominal["SE_real"],
                "phase_imag": nominal["SE_imag"]}
    comparison = {"phase_complex": double["SE_meas"], "phase_real": double["SE_real"],
                  "phase_imag": double["SE_imag"]}
    for key, pair in nominal["observables"].items():
        other = double["observables"][key]
        if pair is not None and other is not None:
            baseline[key], comparison[key] = pair[1], other[1]
    low, high = CONF["doubled_se_ratio"]
    ratios = {key: comparison[key]/err if err else (1. if comparison[key] == 0 else None)
              for key, err in baseline.items()}
    shifts = residuals(nominal["observables"], double["observables"])
    if any(v is None or not low <= v <= high for v in ratios.values()):
        grade = "FAIL"
    else:
        grade = checks_grade(shifts)
    return dict(grade=grade, ratios=ratios, shifts_z=shifts,
                same_prefix=nominal["n"] == double["n"])


def read_chains():
    archives = {}
    entries = [json.loads(line) for line in (OUT/"cpu_ledger.jsonl").read_text().splitlines()]
    for start in DESIGN["starts"]:
        previous = None
        chunks = []
        for chunk in range(1+HMC["measurement_chunks_per_start"]):
            path = OUT / f"{start}_{chunk}.npz"
            if not path.exists():
                break
            data = read_checkpoint(path)
            meta = json.loads(data["metadata"].item())
            raw = path.read_bytes()
            digest = sha256(raw).hexdigest()
            evidence = [row for row in entries if
                        row.get("start") == start and row.get("chunk") == chunk and
                        row.get("sha256") == digest]
            assert len(evidence) == 1
            proof = evidence[0]
            assert proof["load1"] == meta["load1"] <= DESIGN["load"]["max_load1"]
            assert proof["arch"] == "aarch64" and proof["host"] == DESIGN["host"]["hostname"]
            assert proof["mem_avail_gb"] >= proof["mem_floor_gb"] and proof["admitted"]
            assert proof["exp_run_id"] and proof["portability_run_id"]
            assert meta["start"] == start and meta["chunk"] == chunk
            assert meta["sweep_count"] == len(data["phase"]) == len(data["observables"])
            assert data["diagnostics"].shape == (meta["sweep_count"], 9)
            assert np.max(np.abs(np.abs(data["phase"])-1)) < 1e-12
            assert np.all(np.isfinite(data["observables"]))
            assert np.all((data["diagnostics"][:, 0] >= HMC["steps_inclusive"][0]) &
                          (data["diagnostics"][:, 0] <= HMC["steps_inclusive"][1]))
            for shape_field in ("initial_position", "final_position"):
                assert data[shape_field].shape == (10, DESIGN["model"]["d"])
                assert np.all(np.isfinite(data[shape_field]))
            if previous is not None:
                assert np.array_equal(previous["final_position"], data["initial_position"])
                assert chunks[-1]["meta"]["rng"] == meta["initial_rng"]
                assert chunks[-1]["meta"]["cumulative_sweeps"] + len(data["phase"]) == meta["cumulative_sweeps"]
                assert chunks[-1]["meta"]["h"] == meta["h"]
            taus, tau_max, block = block_rule(data["phase"], data["observables"])
            assert taus.keys() == meta["tau_int"].keys()
            assert all(math.isclose(value, meta["tau_int"][key], rel_tol=1e-12, abs_tol=1e-12)
                       for key, value in taus.items())
            assert math.isclose(tau_max, meta["tau_max"], rel_tol=1e-12, abs_tol=1e-12)
            assert block == meta["B"]
            chunks.append(dict(meta=meta, sha256=digest, data=data, archive=path.name))
            previous = data
        archives[start] = chunks
    expected = {c["archive"] for chunks in archives.values() for c in chunks}
    assert expected == {p.name for p in OUT.glob("*.npz")}
    return archives


def measured_chunks(chunks):
    actual = chunks[1:]
    if not actual:
        return None
    return [np.concatenate([c["data"][key] for c in actual])
            for key in ("phase", "observables", "diagnostics")]


def diagnose(chunks, measurements, cuts):
    out = dict(chunks=[dict(archive=c["archive"], sha256=c["sha256"],
                            metadata={k:v for k,v in c["meta"].items()
                                      if k not in ("rng", "initial_rng")}) for c in chunks],
               n_post=0, warmup_grade="OPEN", blocks_grade="OPEN", phase_grade="OPEN",
               ward_grade="OPEN", ward_scope=WARD_SCOPE, dynamics_grade="OPEN",
               doubled_block={"grade":"OPEN"}, radial_cutoff_grade="OPEN")
    if chunks:
        out["warmup_grade"] = "PASS" if chunks[0]["meta"]["status"] == "complete" else "FAIL"
    if measurements is None:
        return out
    phase, values, trace = measurements
    taus, tau_max, block = block_rule(phase, values)
    tau_phase = max(taus["phase_real"], taus["phase_imag"])
    accepted = trace[:, 2] == 1
    bad_nodes = float(np.mean(trace[accepted, 4] > HMC["node_increment_max"])) if accepted.any() else None
    nominal_est = estimate(phase, values, block)
    doubled_est = estimate(phase, values, 2*block)
    base = summary(nominal_est, tau_phase)
    double = summary(doubled_est, tau_phase)
    qualified = len(phase)//block >= CONF["min_blocks"] and len(phase)//(2*block) >= CONF["min_double_blocks"]
    completed_chunks = len(chunks)-1 == HMC["measurement_chunks_per_start"]
    out.update(n_post=len(phase), B=block, K_blocks=len(phase)//block,
               K_doubled_blocks=len(phase)//(2*block), nominal=base, doubled=double,
               tau_phase=tau_phase, tau_max=tau_max, tau_int=taus,
               sample_phase=[float(phase.real.mean()), float(phase.imag.mean())],
               c5_cpu_per_sweep=float(trace[:, -1].mean()),
               c5_chunk_cpu_per_sweep=sum(c["meta"]["elapsed_before_archive_cpu_s"]
                                          for c in chunks[1:])/len(phase),
               mean_leapfrog_steps=float(trace[:, 0].mean()),
               mean_trajectory_length=float((trace[:, 0]*trace[:, 1]).mean()),
               acceptance=float(trace[:, 2].mean()), numeric_failure=float(trace[:, 3].mean()),
               node_flag_rate=bad_nodes, max_node_increment=float(trace[:, 4].max()),
               node_windings=int(np.count_nonzero(trace[:, 5])),
               blocks_grade=("PASS" if qualified else "FAIL") if completed_chunks else "OPEN")
    good_dynamics = (out["acceptance"] >= HMC["acceptance_min"] and
                     out["numeric_failure"] <= HMC["numerical_failure_fraction_max"] and
                     bad_nodes is not None and bad_nodes <= HMC["bad_accepted_node_path_fraction_max"])
    if completed_chunks:
        out["dynamics_grade"] = "PASS" if good_dynamics else "FAIL"
    if not qualified:
        return out
    snrs = [base["SNR_meas"], double["SNR_meas"]]
    if all(s is not None for s in snrs):
        s = min(snrs)
        out["phase_grade"] = ("PASS" if s >= CONF["measured_snr_pass"] else
                              "SEVERE" if s < CONF["measured_snr_no_go_below"] else "FAIL")
    ward = {}
    for prefix in ("pq", "rw"):
        pair = double["observables"][prefix+"_S_B"]
        ward[prefix] = dict(mean_4SB=4*pair[0], SE=4*pair[1],
                            z=zscore(4*pair[0]-DESIGN["model"]["ward_target_4SB"], 4*pair[1]),
                            scope=WARD_SCOPE) if pair else None
    out.update(ward=ward, ward_grade=checks_grade({k:v["z"] if v else None for k,v in ward.items()}))
    matched_est = estimate(phase[:double["n"]], values[:double["n"]], block)
    out["doubled_block"] = doubled(summary(matched_est, tau_phase), double)
    out["doubled_block"]["phase_modulus_trim_shift"] = (
        double["observables"]["phase_modulus"][0] - base["observables"]["phase_modulus"][0]
    )
    rows = []
    for i, cutoff in enumerate(cuts):
        mask = values[:, OBS.index("radius")] <= cutoff
        comparison = estimate(phase, values, 2*block, mask)
        count = 0 if comparison is None else comparison["removed"]
        result = (paired(doubled_est, comparison) if count >= CONF["radial_min_removed"][i]
                  else dict(grade="OPEN", rows={}))
        rows.append(dict(radius_limit=float(cutoff), removed=count, **result))
    out.update(radial_cutoffs=rows, radial_cutoff_grade=combine([r["grade"] for r in rows]))
    return out


def combine(values):
    if "FAIL" in values:
        return "FAIL"
    return "PASS" if values and all(v == "PASS" for v in values) else "OPEN"


def analyze():
    archived = read_chains()
    production = {name: measured_chunks(chunks) for name, chunks in archived.items()}
    raw = [values[:, OBS.index("radius")] for p in production.values() if p is not None
           for _, values, _ in [p]]
    cuts = np.quantile(np.concatenate(raw), CONF["radial_upper_quantiles"]) if len(raw) == 2 else []
    starts = {name: diagnose(archived[name], rows, cuts) for name, rows in production.items()}
    grade = dict.fromkeys(GATES, "OPEN")
    rows = [json.loads(line) for line in (OUT/"cpu_ledger.jsonl").read_text().splitlines()]
    checked = [row for row in rows if row.get("exp_run_id") and row.get("stage") in ("task0", "chain")]
    latest = {(r["stage"], r.get("start"), r.get("chunk")): r for r in checked}
    stalled = any(r["status"] == "submitting-stall" for r in checked)
    if stalled or any(r["status"] == "resource-blocked" for r in latest.values()):
        grade["admission"] = "FAIL"
    elif latest and all(r.get("admitted") for r in latest.values()):
        grade["admission"] = "PASS"
    path = OUT/"kernel.json"
    if path.exists():
        evidence = json.loads(path.read_text())
        archive = json.loads((OUT/"archive_24o_kernel.json").read_text())
        mac = json.loads((OUT/"mac_replay.json").read_text())
        review = compare(evidence, archive, mac)
        recorded = evidence["comparison"]
        assert review["passed"] is recorded["passed"] and review["limits"] == recorded["limits"]
        for replayed, saved in zip(review["cases"], recorded["cases"], strict=True):
            assert replayed.keys() == saved.keys()
            assert replayed["config_exact"] is saved["config_exact"]
            assert replayed["passed"] is saved["passed"]
            assert replayed["archive_residual_deltas"] == saved["archive_residual_deltas"]
            assert all(math.isclose(replayed[key], saved[key], rel_tol=1e-12, abs_tol=1e-18)
                       for key in review["limits"])
        grade["kernel"] = "PASS" if kernel_grade(evidence) == "PASS" and review["passed"] else "FAIL"
    cross = {}
    for name in ("warmup", "blocks", "dynamics", "ward", "radial_cutoff"):
        grade[name] = combine([v[name+"_grade"] for v in starts.values()])
    grade["doubled_block"] = combine([v["doubled_block"]["grade"] for v in starts.values()])
    phases = [v["phase_grade"] for v in starts.values()]
    grade["phase"] = ("SEVERE" if "SEVERE" in phases and "OPEN" not in phases else combine(phases))
    if grade["blocks"] == "PASS":
        a, b = starts.values()
        cross = residuals(a["doubled"]["observables"], b["doubled"]["observables"])
        grade["cross_start"] = checks_grade(cross)
    admissions = [dict(start=row.get("start"), chunk=row.get("chunk"), status=row["status"],
                       load1=row["load1"], mem_avail_gb=row["mem_avail_gb"],
                       exp_run_id=row["exp_run_id"]) for row in checked]
    return dict(grades=grade, verdict=verdict(grade), starts=starts, cross_start=cross,
                load_admission=admissions, load_limit=DESIGN["load"]["max_load1"],
                radial_ward_scope=WARD_SCOPE, scaling=scaling(starts, cross))


def pooled(rows):
    value, se = np.array(rows).T
    weight = 1 / se**2
    return [float(value @ weight / weight.sum()), float(weight.sum()**-.5)]


def scaling(starts, cross):
    prior = json.loads((OUT/"audited_inputs.json").read_text())
    n3, n4 = prior["su3_sign"], prior["su4_phase"]
    anchors = [
        dict(N=3, point=pooled([(n3["24i"], n3["24i_se"]), (n3["audit_pooled"], n3["audit_se"])]),
             kind="real sign"),
        dict(N=4, point=pooled([(n4["24i_abs"], n4["24i_se"]), (n4["audit_abs"], n4["audit_se"])]),
             kind="complex phase modulus"),
    ]
    active = [v for v in starts.values() if v["n_post"]]
    output = dict(prior_source=prior["source"], anchors=anchors, grade="OPEN",
                  empirical_crossover_N=None,
                  crossover_reason="No matched-precision IKKT phase-DOS CPU timing curve exists in the eligible evidence.")
    output["su5_descriptive"] = {name: row["sample_phase"] for name,row in starts.items() if row["n_post"]}
    anchored_costs = {}
    for start, row in starts.items():
        if row["blocks_grade"] != "PASS":
            continue
        size = row["B"]
        nominal, double = row["nominal"], row["doubled"]
        for method, key in (("measured_block_se", "SNR_meas"), ("unit_modulus_proxy", "SNR_bound")):
            qualified = [entry for entry in (nominal, double) if entry[key] and entry[key] > 0]
            if len(qualified) != 2:
                continue
            needed = max(entry["n"] * (CONF["measured_snr_pass"] / entry[key])**2
                         for entry in qualified)
            blocks = max(CONF["min_blocks"], math.ceil(needed/size))
            sweeps = blocks*size
            measured_c5 = row["c5_chunk_cpu_per_sweep"]
            anchored_costs.setdefault(start, {})[method] = dict(sweeps=sweeps,
                production_core_h=sweeps*measured_c5/3600, with_600_warmup_core_h=(sweeps+600)*measured_c5/3600)
    output["su5_data_anchored_snr5"] = anchored_costs
    if not active:
        output["reason"] = "No SU(5) production sweeps; the all-N fit and c5-based tables are unavailable."
        return output
    measures = [(abs(complex(*v["sample_phase"])), v["tau_phase"], v["n_post"]) for v in active]
    with_err = [(m, math.sqrt(max(1e-12, 1-m*m)*2*t/n)) for m,t,n in measures]
    point = pooled(with_err)
    if not 0 < point[0] < 1:
        output["reason"] = "SU(5) phase is outside the fit's valid open interval (0,1)."
        return output
    output["SU5_precision"] = ("blocked" if len(active) == 2 and
                               all(v["blocks_grade"] == "PASS" for v in active)
                               and checks_grade(cross) == "PASS" else "provisional")
    if output["SU5_precision"] == "blocked":
        nominal = [v["doubled"]["observables"]["phase_modulus"] for v in active]
        point = pooled(nominal) if all(v[1] > 0 for v in nominal) else point
    anchors.append(dict(N=5, point=point, kind="complex phase modulus; conditional on the sampled chains"))
    n = np.array([a["N"] for a in anchors])
    m, se = np.array([a["point"] for a in anchors]).T
    weight = (m/se)**2
    y = np.log(m)
    x = n*n - 4
    spread = [("F1", 0., float((x@y)/(x@x))),
              ("F2", 0., float((x@(weight*y))/(x@(weight*x))))]
    slope, intercept = np.linalg.lstsq(np.column_stack((x, np.ones(3)))*np.sqrt(weight)[:,None],
                                       y*np.sqrt(weight), rcond=None)[0]
    spread.append(("F3", float(intercept), float(slope)))
    cpu = sum(v["n_post"]*v["c5_chunk_cpu_per_sweep"] for v in active)/sum(v["n_post"] for v in active)
    tphase, tmax = max(v["tau_phase"] for v in active), max(v["tau_max"] for v in active)
    output.update(c5=cpu, tau_phase=tphase, tau_max=tmax, phase_modulus_cross_start_z=cross.get("phase_modulus"),
                  grade="PASS" if output["SU5_precision"] == "blocked" else "OPEN", models={})

    def project(N, a, b, pessimistic):
        ratio = (N*N-1)/24
        predicted = math.exp(a+b*(N*N-4))
        if not 0 < predicted < 1:
            return None
        times = tmax*(ratio if pessimistic else 1.)
        cpu_s = cpu*ratio**(3.25 if pessimistic else 3)
        se_factor = 2*tphase*(ratio if pessimistic else 1.)
        snr_sweeps = math.ceil(se_factor*(1-predicted**2)*CONF["measured_snr_pass"]**2/predicted**2)
        sweeps = max(snr_sweeps, CONF["min_blocks"]*max(CONF["B_floor"],math.ceil(CONF["B_tau_factor"]*times)))
        return dict(phase=predicted, cN=cpu_s, n_post=sweeps, hours=(sweeps+600)*cpu_s/3600)

    for model, a, b in spread:
        costs = {str(N): {scenario: project(N,a,b,stress) for scenario,stress in
                     (("central",False),("stress",True))} for N in (5,6,8)}
        crossings = {}
        for assumed in (16,30):
            series = [(N,project(N,a,b,False)) for N in range(5,13)]
            crossings[str(assumed)] = next((N for N, v in series if v is not None and v["hours"] > assumed), None)
        residuals = {str(N): dict(fit=float(np.exp(a+b*(N*N-4))),
                                  observed_minus_fit_over_se=float((point-np.exp(a+b*(N*N-4)))/err))
                     for N, point, err in zip(n, m, se, strict=True)}
        output["models"][model] = dict(intercept_at_N2=a, slope_N_squared=b, fit_residuals=residuals,
                                        costs=costs, budget_reference_crossings=crossings)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.parse_args()
    result = analyze()
    dump(OUT/"analysis.json", result)
    print(result["verdict"], result["grades"])
