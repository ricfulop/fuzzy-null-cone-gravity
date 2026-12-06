"""Audit X24B tests: recomputation, every handoff field with a mutation, grade flips, hygiene."""
import copy
import csv
import json
import os
from fractions import Fraction as F

import pytest

import audit_core as A
import handoff
import probe_masses as PM
import probe_phases as PP
import reproduce
import verdict

HERE = os.path.dirname(os.path.abspath(__file__))
BANNED = chr(111) + chr(114) + chr(120)


def load(name):
    def bad(v):
        raise ValueError(v)
    with open(os.path.join(HERE, name), encoding="utf-8") as fh:
        return json.load(fh, parse_constant=bad)


@pytest.fixture(scope="module")
def fresh():
    return reproduce.run_all()


@pytest.fixture(scope="module")
def committed():
    return load("outputs/audit_results.json")


# ------------------------------------------------------------------ recomputation
def test_outputs_reproduce(fresh, committed):
    a, b = dict(fresh), dict(committed)
    a.pop("cpu_seconds")
    b.pop("cpu_seconds")
    assert json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


def test_spectrum_independent(fresh):
    s = fresh["spectrum"]
    assert s["n_states"] == 178 and s["identical_to_x23d"] and s["identical_to_x23f24b"]
    assert s["partner_tori_identical"] and s["n_fields_labelled"] == 92


def test_dflat_exact_and_sign(fresh):
    fi = fresh["fi_sign"]
    assert fi["witness"]["minus_T_residual_zero"] and not fi["witness"]["plus_T_residual_zero"]
    assert fi["trace"]["Tr_q_anom_printed"] == "360" and fi["trace"]["proportional"]
    assert fi["published_support"]["minus_T"]["exact_positive_solution"]
    assert fi["published_support"]["plus_T"]["exact_positive_solution"]
    ss = fresh["robust"]["support_sign"]
    assert ss["minus_T"] is not None and ss["plus_T"] is not None


def test_witness_support_both_signs_exact():
    import probe_robust as R
    _, pts = A.load_witness()
    T = A.model()["T"]
    for lab, s in (("minus_T", -1), ("plus_T", 1)):
        sol = {k: F(v) for k, v in R.support_sign_test()[lab].items()}
        assert all(v > 0 for v in sol.values())
        scaled = {n: (sol[n], pts[n][1]) for n in pts}
        chk = A.dflat_check(scaled, -s)
        assert not any(chk["cartan_residual"])
        assert not any(chk["offdiag_nonzero"].values())
        assert all(chk["traceless_zero"].values())


def test_rank_stabiliser(fresh):
    v = fresh["vacuum"]
    assert v["n_active"] == 27 and v["abelian_rank"] == 8
    assert v["unbroken_u1_is_hypercharge"] and v["stabiliser_complex_dim"] == 15
    assert v["stabiliser_root_rank_per_factor"] == {"SU3c": 6, "SU2L": 2, "SU3h": 0, "SLOT4": 2, "SLOT5": 0}
    assert v["published_support"]["abelian_rank"] == 7 and v["published_support"]["unbroken_u1_dim"] == 2


def test_parity(fresh):
    p = fresh["phases"]["parity"]
    assert p["squares_to_one"] and p["fixes_every_vev_component"] and p["matter_odd"]
    assert set(p["anomaly_phases"].values()) == {"0"}
    assert p["sg_reduction_kernel_R2_3R3"] == [2]
    odd = sorted(n for n in A.HB + A.H + A.DB + A.DL if p["field_phases"][n] != ["0"])
    assert odd == ["delta1", "deltab1", "h4", "hb4"]


def test_odd_lift(fresh):
    o = fresh["phases"]["odd"]
    assert o["theta_phase"] == "1/4" and o["fixes_every_vev_component"]
    assert [o["ops"]["species"][k] for k in ("q", "ub", "db", "l", "eb")] == ["1/6", "1/3", "1/3", "1/2", "0"]
    assert set(o["anomaly_phases"].values()) == {"1/2"}
    ops = o["ops"]["operators"]
    assert not ops["QQQL"]["allowed_vs_W"] and not ops["UUDE"]["allowed_vs_W"]
    assert not ops["mu_Hu_Hd"]["allowed_vs_W"] and ops["Yuk_u"]["allowed_vs_W"]


def test_c2_patterns_match_24b(fresh):
    m = fresh["masses"]
    w, _ = A.load_witness()
    mine = sorted(e for e in m["L_upper"] + m["D_upper"])
    assert mine == sorted(w["edges"])
    six = sorted(e for e in m["L_upper_np_extra"] if "/h" in e)
    assert six == sorted(w["R_relaxation"]["additional_edges"])
    assert m["ranks"] == {"L_upper": 5, "L_lower": 5, "L_upper_np": 6, "D_upper": 3, "D_lower": 3, "D_upper_np": 3}


def test_dressings_exact():
    act, chars, H, Hnp, _ = PM.lattices()
    _, pts = A.load_witness()
    for e in ["hb4/h4", "deltab1/delta1", "hb3/h2", "deltab2/delta3"]:
        n = PM.dressing(e.split("/"), chars)
        tgt = PM.target(e.split("/"))
        tot = [sum(n[k] * chars[k][i] for k in range(len(chars))) for i in range(25)]
        assert tot[:16] == tgt[:16]
        assert all((tot[16 + j] - tgt[16 + j]) % m == 0 for j, m in enumerate(A.ORDERS))
        assert all(A.invariant_value_dirs(act[k], pts) != 0 for k, p in enumerate(n) if p)


def test_tier_a_operators(fresh):
    ops = fresh["masses"]["operators"]
    for k in ("LQD", "LLE", "UDD", "LHu"):
        assert ops[k]["allowed_all_orders_pert"] == [] and ops[k]["allowed_with_instanton"] == 0
    assert fresh["robust"]["T_dot_Y"] == "0" and fresh["robust"]["kY"] == "5/3"


def test_f_screen_and_ns(fresh):
    fs = fresh["robust"]["f_screen"]
    assert fs["vev_only_W_degree"] is None
    tri = {r["generator"] for r in fs["linear_terms"] if r["dressing_degree"] <= 1}
    assert {"x1*xb4", "x1*xb5", "x2*xb1"} <= tri
    ns = fresh["nelson_seiberg"]
    assert ns["equations"] == 16 and ns["moduli_R0"] == 15 and ns["R0_all_vev"]


def test_aligned_and_s1(fresh):
    al = fresh["robust"]["aligned"]
    assert al["cartan_residual_zero"] and al["hidden_offdiag_zero"] and al["same_active_set"]
    assert al["nonzero_baryons"] == ["x1*x4*x5"] and al["x1x2x3"] == "0"


# ------------------------------------------------------------------ verdict and grade flips
def test_verdict_from_grades(fresh):
    assert fresh["verdict"] == verdict.compute(fresh["grades"])
    assert fresh["verdict"]["witness"] == "CONFIRMED-WITH-CORRECTIONS"
    assert fresh["verdict"]["model"] == "REOPEN"


@pytest.mark.parametrize("key,field,expect", [
    ("C2", "witness", "REFUTED"), ("C2", "model", "CLOSED"),
    ("PARITY", "parity", "REFUTED"), ("ODD", "auxiliary_lift", "REFUTED"),
    ("D1", "witness", "REFUTED"), ("SPECTRUM", "witness", "REFUTED"),
    ("TIER_A_OPERATORS", "model", "CLOSED")])
def test_grade_flip(fresh, key, field, expect):
    g = copy.deepcopy(fresh["grades"])
    g[key] = "FAIL"
    assert verdict.compute(g)[field] == expect


def test_grade_open_and_no_corrections(fresh):
    g = copy.deepcopy(fresh["grades"])
    g["C2"] = "OPEN"
    assert verdict.compute(g)["witness"] == "OPEN"
    g = copy.deepcopy(fresh["grades"])
    g["corrections"] = []
    assert verdict.compute(g)["witness"] == "CONFIRMED"


# ------------------------------------------------------------------ handoff: every field, one mutation each
def _mutate(v):
    if isinstance(v, bool):
        return not v
    if isinstance(v, int):
        return v + 1
    if isinstance(v, float):
        return v * 1.5 + 1
    if isinstance(v, str):
        return v + "x"
    if isinstance(v, list):
        return v[:-1] if v else ["x"]
    raise TypeError(v)


def test_handoff_matches():
    h = load("wave24_handoff.json")
    assert handoff.check(h) == []


@pytest.mark.parametrize("path", list(handoff.leaf_paths(handoff.build())))
def test_handoff_field_mutation(path):
    h = load("wave24_handoff.json")
    node = h
    for k in path[:-1]:
        node = node[k]
    node[path[-1]] = _mutate(node[path[-1]])
    assert handoff.check(h), path


# ------------------------------------------------------------------ files and hygiene
def test_findings_and_decisions():
    with open(os.path.join(HERE, "findings.tsv"), encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["severity"] for r in rows} <= set(handoff.SEVERITIES)
    assert len({r["id"] for r in rows}) == len(rows)
    assert {"24B-F0%d" % i for i in range(1, 8)} <= {r["target"] for r in rows}
    with open(os.path.join(HERE, "decisions.tsv"), encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    assert len(lines) == len(set(lines))
    assert len({ln.split("\t")[0] for ln in lines}) == len(lines)


def test_lean_status():
    st = load("outputs/lean_status.json")
    assert st["returncode"] == 0 and st["warnings"] == 0 and st["sorry"] == 0
    assert st["native_decide"] == 0 and st["theorems"] == 6
    assert len(st["mutations"]) >= 3 and set(st["mutations"].values()) == {"rejected"}
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for ln in st["axioms_lines"]:
        if "depends on axioms" in ln:
            got = set(ln.split("[")[1].rstrip("]").split(", "))
            assert got <= allowed, ln


def test_lean_live():
    import lean_export
    st = lean_export.main(write=False)
    assert st["returncode"] == 0 and st["warnings"] == 0
    assert set(st["mutations"].values()) == {"rejected"}
    with open(lean_export.LEAN_FILE, encoding="utf-8") as fh:
        assert fh.read() == lean_export.source(lean_export.data())


def test_replay_record():
    r = load("outputs/replay_24b.json")
    assert r["pytest"]["passed"] == 79 and not r["pytest"]["failed"] and not r["pytest"]["skipped"]
    assert r["lean"]["theorems"] == 6 and r["lean"]["warnings"] == 0 and r["lean"]["sorry"] == 0
    assert r["lean"]["mutations_rejected"] == 5 and r["lean"]["regenerated_identical"]
    assert r["reproduce"]["last_line"].startswith("WITNESS") and r["verify_witness"]["line"].startswith("WITNESS")
    assert r["gate_is_ancestor"] and r["gate_parent_is_base"] and r["quarantine_free"]
    assert r["frozen_files_unchanged"] and r["pdf_files"] == []


def test_hygiene_files():
    for root, dirs, files in os.walk(HERE):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for f in files:
            p = os.path.join(root, f)
            assert BANNED not in p.lower()
            assert not f.lower().endswith(".pdf")
            if f.endswith((".py", ".json", ".tsv", ".md", ".lean", ".txt")):
                with open(p, encoding="utf-8") as fh:
                    assert BANNED not in fh.read().lower(), p
            if f.endswith(".json"):
                load(os.path.relpath(p, HERE))
