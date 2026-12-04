"""Replay the committed measurements, grade the frozen rubric, and regenerate the handoff."""
import argparse
from collections import Counter
import json
import math
import time

from analysis import calibration, read_chain, shape_evidence, su4_evidence
from kernel.checks import grades as kernel_grades
from stats import phase_projection
from storage import DESIGN, ROOT, digest, dump, wait_for_load
from verdict import task_verdicts, verdict


DESIGN_SHA = "1915194b37e28138fa8b65293c31a72b4fb8b1d3"
SOURCE_SHA = "0dc29b764808b2cd6db79496c00183ec5750771a"
RUN_ID = "b2316883-8791-455f-8325-1579ee147d00"
ALL_SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


def read(path):
    stored = ROOT / path
    return json.loads(stored.read_text()) if stored.exists() else None


def next_computation(label, grades):
    if label == "REWEIGHT-GO":
        return {"name": "SU(5) local readiness pilot", "core_hours_cap": 2}
    if label in ("REWEIGHT-MARGINAL", "REWEIGHT-NO-GO"):
        return {"name": "Constrained radius/gap density-of-states feasibility pilot",
                "core_hours_cap": 4, "total_followup_scenario_core_hours": [16, 30]}
    if grades["kernel"] != "PASS":
        return {"name": "Repair and independently rerun fixed-matrix kernel controls", "core_hours_cap": 2}
    if grades["calibration_ward"] != "PASS":
        return {"name": "Resolve first unqualified Ward calibration", "core_hours_cap": 1}
    return {"name": "Qualification-limited resume of deficient SU(4) chains",
            "core_hours_cap": 4, "per_start_cap": 2}


def severity_records(grades, actual):
    records = [
        ("design", "Pre-measurement design and reducer"),
        ("shape", "Stored polarized shape archive, method only"),
        ("kernel", "Finite-configuration kernel comparison"),
        ("negative_fermion", "Wrong fermion sector detected"),
        ("negative_truncation", "Truncated-chain control rejected"),
        ("calibration_ward", "Small-N Ward control"),
        ("su2_phase", "SU(2) positive phase control"),
        ("projection", "Heuristic SU(4) stop projection"),
        ("mobility", "SU(4) blocked mobility"),
        ("phase", "SU(4) phase SNR"),
        ("start", "SU(4) start agreement"),
        ("ward", "SU(4) Ward test"),
        ("blocks", "SU(4) block-size stability"),
        ("cutoffs", "SU(4) paired radial-cutoff stability"),
    ]
    severity = {"PASS": "VERIFIED_PASS", "FAIL": "MAJOR", "OPEN": "OPEN",
                "PROCEED": "MINOR", "STOP": "MAJOR", "MARGINAL": "MAJOR"}
    out = [{"criterion": k, "finding": label, "grade": grades[k],
            "severity": severity[grades[k]]} for k, label in records]
    out.append({"criterion": "large_n", "finding": "Large-N order and Lorentzian dynamics",
                "severity": "OPEN", "grade": "OPEN"})
    if actual:
        out.append({"criterion": "path_substeps", "finding": "HMC-node phase continuity is numerical; finite substeps can miss Pfaffian zeros",
                    "severity": "MINOR", "grade": "LIMIT"})
    return out


def main_evidence():
    cal, su4 = calibration(), su4_evidence()
    kern = read("kernel/cross_checks.json")
    archive = read("archive_log.json")
    projection = (phase_projection(cal, kern["4"]["cpu_seconds_per_sweep"]) if kern else
                  {"grade": "OPEN", "reason": "kernel timing unavailable"})
    cal["projection"] = projection
    grades = {"design": "PASS",
              "shape": "PASS" if archive and all(archive[str(n)]["count"] > 0 for n in (3, 4)) else "OPEN",
              "calibration_ward": ("PASS" if all(cal[f"su{n}"]["ward_pass"] for n in (2, 3))
                                   else "FAIL" if all(cal[f"su{n}"]["control_qualified"] for n in (2, 3))
                                   else "OPEN"),
              "su2_phase": ("PASS" if cal["su2"].get("phase_max_from_one", 1.) <= 2e-9
                            else "FAIL" if cal["su2"]["measurements"] else "OPEN"),
              "negative_truncation": ("OPEN" if cal["negative_truncation"] is None
                                      else "PASS" if cal["negative_truncation"] else "FAIL"),
              "projection": projection["grade"]}
    grades.update(kernel_grades(kern) if kern else {"kernel": "OPEN", "negative_fermion": "OPEN"})
    grades.update(su4["grades"])
    label = verdict(grades)
    stages = {"archive": archive["cpu_seconds"] if archive else 0.,
              "kernel": kern["cpu_seconds"] if kern else 0.}
    stages.update({k: cal[k]["cpu_seconds"] for k in ("su2", "su3")})
    stages.update({k: rec["cpu_seconds"] for k, rec in su4["chains"].items()})
    rounded = {k: math.ceil(v) for k, v in stages.items()}
    caps = DESIGN["budget_core_seconds"]
    chunk_max = max((m["cpu"] for name in DESIGN["chains"] for m in read_chain(name, burn=False)[1]), default=0.)
    ledger = dict(stages_cpu_seconds=stages, stage_ceiling_cpu_seconds=rounded,
                  accounted_core_hours=sum(stages.values()) / 3600, max_chain_chunk_cpu_seconds=chunk_max,
                  unused_before_analysis_core_seconds=28800 - sum(stages.values()),
                  caps_pass=bool(all(rounded[k] <= caps[k] for k in rounded) and
                                 sum(rounded.values()) <= 28680 and chunk_max < 1800))
    findings = severity_records(grades, any(r["measurements"] for r in su4["chains"].values()))
    counts = Counter(f["severity"] for f in findings)
    result = dict(verdict=label, grades=grades, tasks=task_verdicts(grades), findings=findings,
                  severity={k: counts[k] for k in ALL_SEVERITIES}, budget=ledger,
                  recommendation="PASS" if label == "REWEIGHT-GO" else "HOLD",
                  link2_status="PARTIAL", next_computation=next_computation(label, grades))
    return cal, su4, result


def checksums():
    return {p.relative_to(ROOT).as_posix(): digest(p) for p in sorted((ROOT / "chains").glob("*.npz"))}


def build_handoff(cal, su4, result, chain_hashes):
    sources = ["design_gate.json", "archive_log.json", "kernel/cross_checks.json", "calibration.json",
               "runtime_projection.json", "su4.json", "shape.json", "results.json", "next_step.md",
               "provenance.json", "literature.tsv"]
    citations = {path: digest(ROOT / path) for path in sources if (ROOT / path).is_file()}
    summaries = {}
    for key, record in ({n: cal[n] for n in ("su2", "su3")} | su4["chains"]).items():
        e = record["double"]
        summaries[key] = {"measurements": record["measurements"], "block_size": record.get("block_size"),
                          "blocks_at_double": e["count"] if e else None,
                          "phase": e["phase"] if e else record.get("unblocked_phase"),
                          "phase_snr": record.get("snr_min"),
                          "ward": e["observables"]["ward"] if e else record.get("unblocked_ward_pq"),
                          "acceptance": record.get("acceptance"), "radius_quantiles": record.get("radial_quantiles")}
    return {
        "track": "24I", "base": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "design_commit": DESIGN_SHA, "kernel_source_commit": SOURCE_SHA,
        "measurement_run": RUN_ID,
        "verdict": result["verdict"], "grades": result["grades"], "tasks": result["tasks"],
        "severity": result["severity"], "link2_status": result["link2_status"],
        "gate4_scope": "Massless finite-N method evidence; no closure of the nonperturbative UV gate",
        "recommendation": result["recommendation"], "next_computation": result["next_computation"],
        "chains": summaries, "projection": cal["projection"], "budget": result["budget"],
        "chain_sha256": chain_hashes, "evidence_sha256": citations,
        "remote_spend_usd": 0, "gpu_used": False, "pushed": False, "pull_request_opened": False,
        "limits": ["Finite-N Euclidean only", "No formal mixing or tail coverage proof",
                   "No large-N order, Lorentzian time, or dynamical (3+1)D expansion"],
    }


def replay(check=False):
    start = time.process_time()
    wait_for_load()
    cal, su4, result = main_evidence()
    chain_hashes = checksums()
    outputs = dict(calibration=cal, su4=su4, shape=shape_evidence(),
                   results=result, chain_sha256=chain_hashes)
    for name, doc in outputs.items():
        if check:
            assert read(name + ".json") == doc, f"{name} changed on replay"
        else:
            dump(ROOT / (name + ".json"), doc)
    handoff = build_handoff(cal, su4, result, chain_hashes)
    if check:
        assert read("wave24_handoff.json") == handoff
    else:
        dump(ROOT / "wave24_handoff.json", handoff)
    print(f"Replay: {result['verdict']}; {len(chain_hashes)} hashes; "
          f"analysis {time.process_time() - start:.3f} CPU s")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    replay(cli.parse_args().check)
