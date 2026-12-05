"""Reproduce Track 24N.

    python3 -B reproduce.py A          Stage A (I1 controls and I2): control.json, seed.json, d6_sector.json
    python3 -B reproduce.py B          Stage B (I3 and I4 diagnostics), only after a Stage A PASS: spectrum.json
    python3 -B reproduce.py assemble   results.json (verdict from verdict.evaluate) and wave24_handoff.json
    python3 -B reproduce.py all        A, then B if Stage A passed, then assemble

Every compute job runs through common.run_job (in-process load guard at 16, 30 core-minute CPU timer, one
ledger row per job). Budget caps (core-seconds, prior debug rows included) are enforced before each job.
"""
import sys

import common
import verdict

GATE = common.load_json("design_gate.json")
BUDGET = GATE["thresholds"]["budget_core_hours"]
CAP_A = 3600 * BUDGET["stage_A"]
CAP_B = 3600 * BUDGET["stage_B"]
TRACK_DIR = "exploratory/wave24_track24n_iia_iwasawa_chiral_c1_construction_pilot"
BRANCH = "research/wave24-track24n-iia-iwasawa-chiral-c1-construction-pilot-2026-12-04"


def _budget(stage, cap):
    used = common.ledger_cpu(stage)
    if used >= cap:
        raise RuntimeError("stage %s budget exhausted: %.1f >= %.1f core-s" % (stage, used, cap))
    return used


def job(tag, stage, cap, fn, *args):
    _budget(stage, cap)
    return common.run_job(tag, stage, fn, *args)


# ------------------------------------------------------------------ Stage A
def _exact_block():
    import stagea
    out = {"I1": {}, "pairs": {}, "pairs_extra": {}}
    out["I1"]["P1_iwasawa_10d"] = stagea.p1_iwasawa_10d()
    out["I1"]["P3_scaling"] = stagea.p3_scaling()
    out["I1"]["P4_laplacian"] = stagea.p4_laplacian()
    out["I1"]["N1_closure_rejects"] = stagea.n1_closure_rejects()
    out["I1"]["N2a_jacobi_rejects"] = stagea.n2a_jacobi_rejects()
    out["I1"]["N2b_tadpole_rejects"] = stagea.n2b_tadpole_rejects()
    out["seed"] = stagea.candidate_seed()
    out["sector"] = stagea.sector_counts()
    for p in [x["id"] for x in GATE["pairs_in_test_order"]]:
        m, extra = stagea.pair_sector(p)
        out["pairs"][p], out["pairs_extra"][p] = m, extra
        if verdict.gate_of(verdict.grade_pair(m)) == verdict.PASS:
            break                                    # pair rule: later pairs are NOT_RUN
    return out


def stage_a():
    import stagea
    ex = job("A_exact_geometry_and_I2", "A", CAP_A, _exact_block)
    p2 = job("A_P2_iwasawa_eft_dps100", "A", CAP_A, stagea.p2_iwasawa_eft)
    p5 = job("A_P5_dgkt_replay_child", "A", CAP_A, stagea.p5_dgkt)
    n3 = job("A_N3_cfi_replay_child", "A", CAP_A, stagea.n3_cfi)
    i1 = dict(ex["I1"], P2_iwasawa_eft=p2, P5_dgkt=p5, N3_cfi_spin2_below_4=n3)
    i1 = {k: i1[k] for k in verdict.I1_ITEMS}
    g1 = verdict.grade_I1(i1)
    common.dump_json("control.json", {"track": "24N", "kind": "I1 controls (positive P1-P5, negative N1-N3)",
                                      "certified_exact": ["P1", "P3", "P4", "N1", "N2a", "N2b"],
                                      "numerical_dps100": ["P2", "P5", "N3"], "items": i1, "grades": g1})
    seed = dict(ex["seed"])
    seed["eft_candidate_spectrum"] = p2["candidate"]
    common.dump_json("seed.json", seed)
    pairs = {}
    for p in [x["id"] for x in GATE["pairs_in_test_order"]]:
        if p in ex["pairs"]:
            pairs[p] = {"measured": ex["pairs"][p], "extra": ex["pairs_extra"][p],
                        "grades": verdict.grade_pair(ex["pairs"][p])}
        else:
            pairs[p] = {"measured": None, "status": "NOT_RUN (pair rule: an earlier pair passed I2)"}
    common.dump_json("d6_sector.json", {"track": "24N", "kind": "I2 D6 sector (exact)", "pairs": pairs,
                                        "sector_counts": ex["sector"]})
    return i1, {p: v["measured"] for p, v in pairs.items() if v["measured"] is not None}


def stage_a_passed():
    ctl = common.load_json("control.json")
    d6 = common.load_json("d6_sector.json")
    measured = {"I1": ctl["items"], "I2": {p: v["measured"] for p, v in d6["pairs"].items() if v["measured"]}}
    gr = verdict.grade_all(measured)
    return gr["I1"]["gate"] == verdict.PASS and gr["I2"]["gate"] == verdict.PASS, gr["I2"]["chosen_pair"]


# ------------------------------------------------------------------ Stage B
def stage_b():
    ok, pair = stage_a_passed()
    if not ok:
        raise RuntimeError("Stage B runs only on a Stage A PASS")
    import stageb
    sp_ = job("B_spectrum_dterms_dps100", "B", CAP_B, stageb.spectrum, pair)
    common.dump_json("spectrum.json", sp_)
    return sp_


# ------------------------------------------------------------------ assemble
def measured_all():
    ctl = common.load_json("control.json")
    d6 = common.load_json("d6_sector.json")
    m = {"I1": ctl["items"], "I2": {p: v["measured"] for p, v in d6["pairs"].items() if v["measured"]}}
    try:
        spec = common.load_json("spectrum.json")
        m["I3"], m["I4"] = spec["I3_measured"], spec["I4_measured"]
    except FileNotFoundError:
        pass
    return m


def assemble():
    import handoff
    m = measured_all()
    ev = verdict.evaluate(m)
    res = {"track": "24N", "measured": m, "evaluation": ev,
           "verdict_line": "%s [%s] -> %s" % (ev["verdict"], ev["reason"], ev["recommendation"].split(":")[0]),
           "cpu_core_s": {"stage_A_incl_debug": round(common.ledger_cpu("A"), 3),
                          "stage_B": round(common.ledger_cpu("B"), 3)},
           "caps_core_s": {"stage_A": CAP_A, "stage_B": CAP_B, "total": 3600 * BUDGET["total"]}}
    common.dump_json("results.json", res)
    common.dump_json("wave24_handoff.json", handoff.build())
    return res


def main(what):
    if what in ("A", "all"):
        stage_a()
    if what in ("B", "all"):
        if stage_a_passed()[0]:
            stage_b()
        else:
            print("Stage A did not pass: Stage B not run")
    if what in ("assemble", "all"):
        r = assemble()
        print(r["verdict_line"])


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    stage = {"A": "A", "B": "B", "all": "A"}.get(what, "V")
    try:
        main(what)
    finally:
        common.record_process_overhead("%s_process_overhead" % what, stage)
