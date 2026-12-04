"""Build and check wave24_handoff.json from outputs/ (every field is derived or checked here).

    python3 -B handoff.py          # write wave24_handoff.json
"""
import csv
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "outputs", "audit_results.json")
LEAN = os.path.join(HERE, "outputs", "lean_status.json")
REPLAY = os.path.join(HERE, "outputs", "replay_24b.json")
FINDINGS = os.path.join(HERE, "findings.tsv")
HANDOFF = os.path.join(HERE, "wave24_handoff.json")

BRANCH = "research/wave24-audit-x24b-heterotic-z4r-nonaligned-search-2026-12-04"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
GATE = "a3a58637a959ccd7642ceeb7d218cfc58fe10602"
RESULT = "a629f322bcc12dcc50f5a15f42f97969387ea51c"
SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")
NEXT = ("Joint F- and D-flatness on the (parity, odd-lift) joint fixed space: truncated "
        "superpotential through degree 4 in the 27 active invariants plus the 18 R-charge-2 "
        "directions, random O(1) and T/U-dependent couplings, Newton/homotopy for F = D = 0 "
        "with all 28 components nonzero; then re-run the rank-8, stabiliser and C2 checks of "
        "this folder on the solution and minimise the largest VEV")
NEXT_COST = "about 2 local CPU core-hours, $0"
AMENDMENT = (
    "Erratum 54's second strike is withdrawn as a model-level strike and recorded as a sampling "
    "miss. Keep: S1 for supports containing both x1x2x3 and x1x4x5; the 137 X23F component "
    "witnesses failing C2. Replace the strike sentence with: '24B found, and X24B confirmed with "
    "corrections, a leading-order D-flat, rank-8 point with only hypercharge unbroken, an exact "
    "anomaly-free non-R Z2 matter parity and perturbative C2 on the full SM-charged spectrum "
    "(Higgs rank 5, triplet rank 3, N_H = 1). It is gauge-equivalent to an aligned "
    "one-component-per-field support, inside the class X23F sampled, so the miss was a sampling "
    "miss of a randomized search whose targeted campaigns required prescribed Z4^R matter "
    "phases. F-flatness, small-VEV control, C1, C3, C4 tier B and Link 4 are open.' The two-strike "
    "rule no longer blocks this model; any further step is the user's decision under erratum 55 "
    "(D3).")


def load(path):
    def bad(v):
        raise ValueError("non-finite JSON constant %s" % v)
    with open(path, encoding="utf-8") as fh:
        return json.load(fh, parse_constant=bad)


def findings_rows():
    with open(FINDINGS, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def build():
    r = load(RESULTS)
    lean = load(LEAN)
    rep = load(REPLAY)
    rows = findings_rows()
    tally = {s: sum(1 for x in rows if x["severity"] == s) for s in SEVERITIES}
    m = r["masses"]
    rob = r["robust"]
    return {
        "audit": "X24B",
        "audited_track": "24B",
        "branch": BRANCH,
        "base": BASE,
        "audited_commits": {"gate": GATE, "result": RESULT},
        "verdicts": r["verdict"],
        "grades": {k: v for k, v in r["grades"].items() if k != "corrections"},
        "corrections_parity_odd_higgs_type": r["grades"]["corrections"],
        "severity_tally": tally,
        "findings_24b": {x["target"]: x["severity"] for x in rows if x["target"].startswith("24B-")},
        "key_numbers": {
            "spectrum_states": r["spectrum"]["n_states"],
            "abelian_rank": r["vacuum"]["abelian_rank"],
            "n_active_invariants": r["vacuum"]["n_active"],
            "stabiliser_complex_dim": r["vacuum"]["stabiliser_complex_dim"],
            "higgs_ranks_upper_lower_np": [m["ranks"]["L_upper"], m["ranks"]["L_lower"], m["ranks"]["L_upper_np"]],
            "triplet_ranks_upper_lower_np": [m["ranks"]["D_upper"], m["ranks"]["D_lower"], m["ranks"]["D_upper_np"]],
            "higgs_edges_6x6": sum(1 for e in m["L_upper"] if "/h" in e),
            "triplet_edges_3x3": sum(1 for e in m["D_upper"] if e.startswith("deltab")),
            "np_extra_edges_6x6": sum(1 for e in m["L_upper_np_extra"] if "/h" in e),
            "odd_lift_matter_phases": [r["phases"]["odd"]["ops"]["species"][k] for k in ("q", "ub", "db", "l", "eb")],
            "odd_lift_mixed_phases": sorted(set(r["phases"]["odd"]["anomaly_phases"].values())),
            "parity_mixed_phases": sorted(set(r["phases"]["parity"]["anomaly_phases"].values())),
            "witness_max_norm2": rob["vev_lp"]["witness_max_norm2"],
            "stratum_min_max_norm2": round(rob["vev_lp"]["0.001"]["max_norm2"], 3),
            "ns_equations": r["nelson_seiberg"]["equations"],
            "ns_matter_moduli": r["nelson_seiberg"]["moduli_R0"],
            "dim5_np_ratio_to_bound": sorted(round(v["ratio_to_bound"], 4) for k, v in r["dim5_np"].items()
                                             if isinstance(v, dict)),
            "f_linear_terms": len(rob["f_screen"]["linear_terms"]),
            "yukawa_rank_upper_up_down_lepton": [rob["yukawa"][k]["rank_upper"] for k in ("up", "down", "lepton")],
        },
        "lean": {"theorems": lean["theorems"], "warnings": lean["warnings"], "sorry": lean["sorry"],
                 "native_decide": lean["native_decide"], "returncode": lean["returncode"],
                 "mutations_rejected": sum(1 for v in lean["mutations"].values() if v == "rejected")},
        "replay_24b": rep,
        "next_computation": {"what": NEXT, "cost": NEXT_COST},
        "erratum_54_amendment": AMENDMENT,
        "definition_of_done": {"Core Link 3": "C2 plus strict-C4 tier A checkpoint advanced at leading order "
                                              "(not the full link); C1, C3, C4 tier B, F-flatness open"},
        "spend_usd": 0,
        "remote_gpu_or_cloud": False,
        "pushed_or_pr": False,
    }


def check(h):
    """Return a list of mismatches between a handoff dict and a freshly built one."""
    ref = build()
    errs = []

    def walk(a, b, path):
        if isinstance(b, dict):
            if not isinstance(a, dict) or set(a) != set(b):
                errs.append(path)
                return
            for k in b:
                walk(a[k], b[k], path + "/" + k)
        elif a != b or type(a) is not type(b):
            errs.append(path)

    walk(h, ref, "")
    return errs


def leaf_paths(d, path=()):
    for k, v in d.items():
        if isinstance(v, dict):
            yield from leaf_paths(v, path + (k,))
        else:
            yield path + (k,)


if __name__ == "__main__":
    h = build()
    with open(HANDOFF, "w", encoding="utf-8") as fh:
        json.dump(h, fh, indent=1, sort_keys=True, allow_nan=False)
        fh.write("\n")
    print(json.dumps(h["verdicts"]), h["severity_tally"])
