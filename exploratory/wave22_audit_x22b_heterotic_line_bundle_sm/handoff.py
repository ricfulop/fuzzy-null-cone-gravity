"""Build and validate the Wave 23 handoff against current audit evidence."""
import csv
import hashlib
import json
from collections import Counter

from reproduce import HERE, read


def seal(packet):
    body = {k:v for k,v in packet.items() if k != "sha256"}
    encoded = json.dumps(body, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    return hashlib.sha256(encoded).hexdigest()


def build():
    geometry = read(HERE/"geometry.json")
    maths = read(HERE/"recomputed.json")
    bcl = maths["bcl_na"]
    _, m8_operator_counts, (m8_index,) = maths["models"]["m8"]["selection"]["surviving_supports"][0]
    with (HERE/"findings.tsv").open() as stream:
        tally = Counter(row["severity"] for row in csv.DictReader(stream, delimiter="\t"))
    c2_policy = {
        "m1": ("FAIL","Split SU(2)' acts on two down/lepton families"),
        "m2": ("CONDITIONAL","Remove the B−L-like vector and check the post-Higgs spectrum"),
        "m4": ("CONDITIONAL","Accept A01 and the sterile sector, or verify the primed-Higgs spectrum"),
        "m5": ("CONDITIONAL","Accept A01, remove the B−L-like vector and check the post-Higgs spectrum"),
        "m7": ("CONDITIONAL","Remove the family-dependent vector and check the post-Higgs spectrum"),
        "m8": ("CONDITIONAL","Sterile at split locus, check light masses in the full vacuum"),
        "bcl_v0": ("CONDITIONAL","Remove the B−L-like vector and check the post-Higgs spectrum"),
    }
    candidates = {}
    for name,row in maths["models"].items():
        verdict,condition = c2_policy.get(name, ("FAIL","No one-Higgs-pair matter pass"))
        candidates[name] = {
            "physical_c2":verdict, "condition":condition,
            "matter_pass_configurations":row["matter_pass"], "configurations":768,
            "frozen_t2":"OPEN" if name in ("m4","m5","m9") else "PASS",
            "real_interior_polystability":row["bundle"]["slope_zero"],
        }
    candidates["bcl_na"] = {
        "physical_c2":"CONDITIONAL",
        "condition":"Direct equivariant monad cohomology and light masses required",
        "frozen_c2":"OPEN",
    }
    packet = {
        "audit":"X22B", "recommendation":"HOLD", "link":"Core Link 3",
        "topology":maths["topology"],
        "geometry":{
            "verdict":"CERTIFIED", "good_prime":geometry["prime"],
            "unit_jacobians":sum(geometry["jacobian_unit"]),
            "nonzero_fixed_values":sum(len(x) for x in geometry["fixed_values"]),
        },
        "cohomology":{
            "exact_rows":maths["n_rows"],"mismatches":len(maths["mismatches"]),
            "maximal_blocks":maths["maximal_blocks"],"active_blocks":maths["active_blocks"],
        },
        "candidates":candidates,
        "physical_link3_c2":"CONDITIONAL",
        "c4":{
            "tier_a":"SCOPED STOP for a realistic screened C3/C4 vacuum",
            "tier_b":"OPEN",
            "bcl_na_remnant":bcl["vev_cases"]["3"]["remnant"],
            "bcl_na_parity_exact":not bcl["vev_cases"]["3"]["parity_witness_allowed"],
            "m8_lattice_remnant":m8_index,
            "m8_sm_operator_remnant":m8_index//5,
            "m8_Yu_rank":m8_operator_counts[0], "m8_Yd_rank":m8_operator_counts[1],
            "m8_lh_u_exact_allowed":bool(m8_operator_counts[4]),
        },
        "c3_c4_proxy":{
            "shared_with_both_dim5":bcl["shared_with_both_dim5"],
            "lambda_dim5_plus":bcl["min_classes"]["1"]["lambda_dim5"],
            "lambda_dim5_minus":bcl["min_classes"]["-1"]["lambda_dim5"],
            "max_yd_under_frozen_proxy":1e-10,
            "prefactor_and_flavor_assumptions_required":True,
        },
        "strike":{"recommended":1,"scope":"screened tetraquadric charge mechanism; no pooled BHOP strike"},
        "next_compute":{"pfaffian_standalone":"DECLINE","gpu_metrics":"DECLINE"},
        "reopen":"Direct monad C2 plus a specified stabilized phase and distinct charged-insertion amplitudes",
        "severity":{k:tally[k] for k in ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN")},
        "archived_verification":read(HERE/"track_replay.json"),
        "remote_spend_usd":0,"pushed":False,"pr_opened":False,
    }
    packet["sha256"] = seal(packet)
    return packet


def validate(packet):
    assert packet["sha256"] == seal(packet)
    assert packet == build()
