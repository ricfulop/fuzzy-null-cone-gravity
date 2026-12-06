"""wave24_handoff.json: build every field from the deliverables, and check every field against them.

build() derives each field from results.json (whose CPU totals come from cpu_ledger.tsv), seed.json,
d6_sector.json, spectrum.json and the frozen files; check(h) re-derives each field independently of h and returns
{field: bool}. The tests mutate one field at a time and require that field's check to fail.
"""
import common
import verdict

TRACK_DIR = "exploratory/wave24_track24n_iia_iwasawa_chiral_c1_construction_pilot"
BRANCH = "research/wave24-track24n-iia-iwasawa-chiral-c1-construction-pilot-2026-12-04"
FREEZE_COMMIT = "b2688c5c9fefbd13911dce3497de0a2504945865"
PREDECESSOR_CHAT = "chat_54ffd9e7-1050-035e-1c1d-0cc5d7a08d8e"
HASHED = ["design_gate.json", "verdict.py", "control.json", "seed.json", "d6_sector.json", "spectrum.json",
          "results.json"]


def _load():
    d = {n: common.load_json(n) for n in ("results.json", "control.json", "seed.json", "d6_sector.json",
                                          "design_gate.json")}
    try:
        d["spectrum.json"] = common.load_json("spectrum.json")
    except FileNotFoundError:
        d["spectrum.json"] = None
    return d


def _fields(d):
    res, seed, d6, gate, spec = (d["results.json"], d["seed.json"], d["d6_sector.json"], d["design_gate.json"],
                                 d["spectrum.json"])
    ev = verdict.evaluate(res["measured"])
    chosen = ev["grades"]["I2"]["chosen_pair"]
    pm = d6["pairs"][chosen]["measured"] if chosen else None
    px = d6["pairs"][chosen]["extra"] if chosen else None
    f = {
        "track": "24N",
        "branch": BRANCH,
        "track_dir": TRACK_DIR,
        "base_commit": gate["base_commit"],
        "freeze_commit": FREEZE_COMMIT,
        "predecessor_chat_stalled": PREDECESSOR_CHAT,
        "verdict": ev["verdict"],
        "reason": ev["reason"],
        "recommendation": ev["recommendation"],
        "next_computation": ev["next_computation"],
        "gate_grades": {g: ev["grades"][g]["gate"] for g in ("I1", "I2", "I3", "I4")},
        "chosen_pair": chosen,
        "candidate_flux": seed["flux"],
        "candidate_k": seed["k"],
        "candidate_moduli": {x: seed["inverse_flux_map_float"][x] for x in ("L_T", "L_2", "L_3", "g_s", "L_H")},
        "I_ab": pm["chiral_index"]["I_ab"] if pm else None,
        "I_ab_prime": pm["chiral_index"]["I_ab_prime"] if pm else None,
        "Q_per_species": pm["tadpole"]["Q"] if pm else None,
        "n_O6_per_species": pm["tadpole"]["n_O6"] if pm else None,
        "f1_from_tadpole": pm["tadpole"]["f1"] if pm else None,
        "eater_rank": px["eater_rank"] if px else None,
        "open_certified_flat_real": px["open_certified_flat_real_total"] if px else None,
        "twisted_fixed_tori_k2": d6["sector_counts"]["twisted_fixed_tori_k2"],
        "closed_massless_after_eating": spec["I3_measured"]["closed_massless_after_eating"] if spec else None,
        "min_physical_m2L2": spec["I3_measured"]["min_physical_m2L2"] if spec else None,
        "vector_m2L2_massive": spec["vector_m2L2_massive"] if spec else None,
        "multiplet_relation_max_dev": spec["multiplet_relation_ms2_eq_mV2_minus_2_max_dev"] if spec else None,
        "strict_positive_hessian_closed": spec["strict_positive_hessian_closed"] if spec else None,
        "spin2_m2LH2": seed["spin2_m2LH2"],
        "g_s": seed["inverse_flux_map_float"]["g_s"],
        "n_dependence_exponents_match": (all(spec["I4_measured"]["exponent_match"].values()) if spec else None),
        "cpu_core_s": res["cpu_core_s"],
        "caps_core_s": res["caps_core_s"],
        "remote_spend_usd": 0,
        "gpu_used": False,
        "push_or_pr": False,
        "files_sha256": {n: common.sha256_file(n) for n in HASHED if n != "spectrum.json" or spec},
    }
    return f


def build():
    return _fields(_load())


def check(h):
    want = _fields(_load())
    out = {k: (k in h and h[k] == v) for k, v in want.items()}
    out["no_extra_fields"] = set(h) == set(want)
    return out
