"""Tests for audit X24K. They read only committed files; the download cache is not needed.

Run from this folder:
    python3 -B -m pytest -p no:cacheprovider -W error -v
"""

import copy
import csv
import io
import json
import re
import struct
import subprocess
from fractions import Fraction
from pathlib import Path

import pytest

import cone_x
import verdict_x as V

HERE = Path(__file__).resolve().parent
BANNED = bytes([111, 114, 120])
LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"


def read_json(path):
    def bad(token):
        raise ValueError(f"non-RFC-8259 constant {token} in {path}")
    with path.open() as handle:
        return json.load(handle, parse_constant=bad)


EV = V.evidence()
REF = V.build_handoff(EV)
GRADES, ALT = V.items(EV)


# ------------------------------------------------------------------ handoff
def leaves(obj, path=()):
    if isinstance(obj, dict) and obj:
        for k, v in obj.items():
            yield from leaves(v, path + (k,))
    elif isinstance(obj, list) and obj:
        for i, v in enumerate(obj):
            yield from leaves(v, path + (i,))
    else:
        yield path, obj


def mutate(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, int):
        return value + 1
    if isinstance(value, float):
        return value + 0.5
    if isinstance(value, str):
        return value + "#"
    if value is None:
        return "#"
    if isinstance(value, list):
        return ["#"]
    if isinstance(value, dict):
        return {"#": 1}
    raise TypeError(type(value))


def set_path(obj, path, value):
    for key in path[:-1]:
        obj = obj[key]
    obj[path[-1]] = value


def handoff_ok(h):
    """The handoff is valid only if every field equals its recomputation from the outputs and files on disk."""
    return h == V.build_handoff(EV)


LEAVES = list(leaves(REF))


def test_committed_handoff_matches_recomputation():
    assert read_json(HERE / "wave24_handoff.json") == REF
    assert handoff_ok(copy.deepcopy(REF))


def test_handoff_has_every_section():
    for key in ("item_grades", "verdicts", "findings", "severity_tally", "headline", "alternative_loci", "overall",
                "recommendation", "dod_gates", "cpu_core_hours_ledger", "remote_usd", "push_or_pr", "files",
                "provenance"):
        assert key in REF
    assert REF["remote_usd"] == 0 and REF["push_or_pr"] is False
    assert REF["provenance"]["predecessor_chat"] == "chat_ed6a7e55-4d79-e975-cab5-66bb4a032634"
    assert REF["provenance"]["continued_in"] == "chat_e89e05ec-cbd7-2a81-c8cb-f3ae30a1ae04"
    assert len(LEAVES) > 150


@pytest.mark.parametrize("path", [p for p, _ in LEAVES], ids=["/".join(map(str, p)) for p, _ in LEAVES])
def test_handoff_field_mutation_is_caught(path):
    h = copy.deepcopy(REF)
    value = dict(LEAVES)[path]
    set_path(h, path, mutate(value))
    assert not handoff_ok(h)


def test_handoff_file_hashes_track_disk():
    for rel, digest in REF["files"].items():
        assert V.sha(rel) == digest, rel
    assert "Audit.lean" in REF["files"] and "outputs/pfv_bruteforce.json" in REF["files"]


def test_findings_tsv_matches_handoff():
    with (HERE / "findings.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(r["id"], r["grade"], r["subject"]) for r in rows] == [(f["id"], f["grade"], f["subject"]) for f in REF["findings"]]
    assert [r["id"] for r in rows][:10] == [f"F{k:02d}" for k in range(1, 11)]


# ------------------------------------------------------------------ headline numbers (independent literals)
def test_headline_numbers():
    h = REF["headline"]
    assert h["h11"] == 93
    assert h["L"] == {"aule_AdS": "50", "aule_dS": "50", "orome_AdS": "50", "orome_dS": "50"}
    assert h["N_O3"]["orome_AdS"] + h["sum_chi_O7"]["orome_AdS"] == 200 == h["N_O3"]["aule_AdS"] + h["sum_chi_O7"]["aule_AdS"]
    assert h["required_neutral_82_86_87"] == [89, 89, 90]
    assert h["neutral_all_three"] == [88, 88, 88]
    assert h["neutral_per_target"] == [89, 89, 90]
    assert h["neutral_per_target_cf_deleted"] == [88, 88, 89]
    assert h["neutral_all_three_cf_deleted"] == [87, 87, 87]
    assert h["image_pair_cap_82_86_87"] == [3, 3, 2]
    assert h["coupled_bound_per_target"] == [92, 92, 92]
    assert h["allowed_surfaces"] == ["P2", "F0", "dP1"]
    assert h["orome_published"] == {"Q": "51", "det_N": 179200, "p": ["0", "1/40", "1/40", "0", "1/8"],
                                    "K_prime": "29/10", "cone_margin": "1/40"}
    assert h["aule_published"] == {"Q": "51", "det_N": 36864, "p": ["0", "1/48", "1/24", "1/48", "0"],
                                   "K_prime": "17/6", "cone_margin": "1/48"}
    assert h["minimum_Q"] == {"orome": "10", "aule": "11"}
    assert h["all_even_minimum_Q"] == {"orome": "24", "aule": "24"}
    assert h["chambers_2face_equivalent"] == {"orome": 15, "aule": 14}
    assert h["bruteforce_rows"] == {"orome": 237, "aule": 471}
    assert h["bruteforce_passes"] == {"orome": 236, "aule": 460}
    assert h["F10_K_prime_aule"] == "17/6" and h["dkmmr_Q"] == "56" and h["dkmmr_det_N"] == 107648


def test_verdict_strings():
    v = REF["verdicts"]
    assert v["exclusion"] == "ORCHESTRATOR-WORDING-ARTIFACT"
    assert v["dpn_fi_lemma"].startswith("CERTIFIED (scoped")
    assert v["trace_subclaim"] == "REFUTED-AS-OBSTRUCTION"
    assert "trace step REFUTED-AS-OBSTRUCTION and unused" in v["dpn_fi_lemma"]
    assert v["per_target_stencil_82_86_87"] == "QUIVER-OBSTRUCTED (certified, scoped)"
    assert v["stage1"] == "A2-PFV-FOUND CONFIRMED"
    assert v["route_a2"]["orome"].startswith("STOP (scoped") and "LIVE-CONDITIONAL" in v["route_a2"]["orome"]
    assert v["route_a2"]["aule"].startswith("LIVE-CONDITIONAL")
    assert v["other_retirement_condition"] == "none"
    assert v["next_c1"]["choice"].startswith("(ii)") and v["next_c1"]["cost_core_hours"] <= 3
    assert REF["severity_tally"] == {"CRITICAL": 0, "MAJOR": 3, "MINOR": 6, "VERIFIED_PASS": 6, "OPEN": 5}
    assert sum(REF["severity_tally"].values()) == len(REF["findings"]) == 20
    assert REF["overall"] == "CONFIRMED-WITH-CORRECTIONS"


# ------------------------------------------------------------------ erratum 51: verdicts flip with grades
def flipped(**changes):
    g = dict(GRADES)
    g.update(changes)
    return g


def test_parity_flips():
    assert V.verdicts(GRADES, ALT)["parity"].startswith("sigma* = id on H11(X)")
    assert V.verdicts(flipped(P2_parity_h11_minus_zero="MAJOR"), ALT)["parity"].startswith("h11_- > 0")
    ev = copy.deepcopy(EV)
    ev["stencil"]["tadpole"]["aule_dS"]["N_O3"] = 36
    assert V.items(ev)[0]["P2_parity_h11_minus_zero"] == "MAJOR"


def test_exclusion_flips():
    assert V.verdicts(flipped(P1_per_target_saturates="MAJOR"), ALT)["exclusion"] == "PHYSICALLY-REQUIRED"
    assert V.verdicts(flipped(P1_disjoint_marks_exist="MAJOR"), ALT)["exclusion"] == "PHYSICALLY-REQUIRED"


def test_stencil_flips():
    one = V.verdicts(flipped(P1_cf_deletion_short="NOT-OBSTRUCTED"), ALT)["per_target_stencil_82_86_87"]
    assert one == "QUIVER-OBSTRUCTED (certified, scoped)"   # the FI cap alone still obstructs
    cond = V.verdicts(flipped(P1_cf_deletion_short="NOT-OBSTRUCTED", P2_cap_lemma="REFUTED"), ALT)
    assert cond["per_target_stencil_82_86_87"] == "QUIVER-OBSTRUCTED (conditional)"
    assert cond["dpn_fi_lemma"] == "REFUTED"
    none = V.verdicts(flipped(P1_cf_deletion_short="NOT-OBSTRUCTED", P2_fi_cap_short="NOT-OBSTRUCTED"), ALT)
    assert none["per_target_stencil_82_86_87"] == "OPEN"
    assert none["route_a2"]["orome"].startswith("LIVE (rays 82/86/87)")


@pytest.mark.parametrize("key", ["P3_L", "P3_published", "P3_witnesses", "P3_bruteforce_identical", "P3_D12", "P3_D11"])
def test_stage1_flips(key):
    assert V.verdicts(flipped(**{key: "MAJOR"}), ALT)["stage1"] == "A2-PFV-FOUND AMENDED"


def test_route_and_next_flip_without_alternatives():
    v = V.verdicts(GRADES, {})
    assert v["route_a2"]["aule"] == "HOLD (no frozen collapse mark)"
    assert v["route_a2"]["orome"].startswith("STOP (scoped") and "LIVE-CONDITIONAL" not in v["route_a2"]["orome"]
    assert v["next_c1"]["choice"].startswith("(i)")
    assert v["other_retirement_condition"] == "none"   # Stage 1 still confirmed
    gone = V.verdicts(flipped(P3_published="MAJOR"), {})
    assert gone["other_retirement_condition"] == "K3a seeds retire"


@pytest.mark.parametrize("key,value,fid,grade", [
    ("P1_cf_deletion_short", "NOT-OBSTRUCTED", "F04", "OPEN"),
    ("P2_fi_cap_short", "NOT-OBSTRUCTED", "F05", "OPEN"),
    ("P1_cf_deletion_short", "NOT-OBSTRUCTED", "A01", "VERIFIED_PASS"),
    ("P2_trace_subclaim", "PLAUSIBLE", "A02", "VERIFIED_PASS"),
    ("P3_F10", "OPEN", "F10", "OPEN"),
    ("P3_period_shift", "VERIFIED_PASS", "A06", "VERIFIED_PASS"),
    ("P3_L", "CRITICAL", "F01", "CRITICAL"),
    ("P3_bruteforce_identical", "CRITICAL", "F03", "MAJOR"),
    ("P4_alt_loci", "NONE", "A07", "VERIFIED_PASS"),
    ("P5_rerun", "MINOR", "A09", "MINOR"),
    ("P4_x24g_rescreen", "VERIFIED_PASS", "A10", "VERIFIED_PASS"),
])
def test_finding_grade_flips(key, value, fid, grade):
    rows = {r["id"]: r["grade"] for r in V.findings(flipped(**{key: value}))}
    assert rows[fid] == grade
    assert {r["id"]: r["grade"] for r in V.findings(GRADES)}[fid] != grade


# ------------------------------------------------------------------ key-input mutations
def test_key_input_ray87_flips_exclusion():
    ev = copy.deepcopy(EV)
    ev["stencil"]["stencil"]["orome_AdS"]["targets"]["87"]["ranks"]["per_target"]["neutral_rank"] = 89
    h = V.build_handoff(ev)
    assert h["item_grades"]["P1_per_target_saturates"] == "MAJOR"
    assert h["verdicts"]["exclusion"] == "PHYSICALLY-REQUIRED"


def test_key_input_published_charge_flips_stage1():
    ev = copy.deepcopy(EV)
    ev["pfv"]["seeds"]["orome"]["replays"]["published"]["Q"] = "50"
    h = V.build_handoff(ev)
    assert h["verdicts"]["stage1"] == "A2-PFV-FOUND AMENDED" and h["overall"] == "AMENDED"
    assert {f["id"]: f["grade"] for f in h["findings"]}["F02"] == "MAJOR"


def test_key_input_bruteforce_disagreement_is_critical():
    ev = copy.deepcopy(EV)
    ev["bf"]["comparison_with_track"]["seeds"]["aule"]["identical_sets_with_grades"] = False
    h = V.build_handoff(ev)
    assert h["item_grades"]["P3_bruteforce_identical"] == "CRITICAL"
    assert h["verdicts"]["stage1"].endswith("AMENDED")


def test_key_input_cap_and_rank_unobstruct_the_stencil():
    ev = copy.deepcopy(EV)
    for blk in ev["stencil"]["stencil"].values():
        for t in blk["targets"].values():
            t["ranks"]["per_target_cf_deleted"]["neutral_rank"] = t["required_neutral"]
    for t in ev["quiver"]["targets"].values():
        t["fi_cap_obstructed"] = False
    assert V.build_handoff(ev)["verdicts"]["per_target_stencil_82_86_87"] == "OPEN"


def test_key_input_alternative_loci_drive_next_computation():
    ev = copy.deepcopy(EV)
    for blk in ev["chambers"]["seeds"].values():
        for c in blk["candidates"]:
            c["rank_slack"] = -1
    h = V.build_handoff(ev)
    assert h["alternative_loci"] == {"orome": [], "aule": []}
    assert h["verdicts"]["next_c1"]["choice"].startswith("(i)")


def test_key_input_x24g_rescreen_grades():
    ev = copy.deepcopy(EV)
    s = ev["x24g"]["summary"]
    s["survivors"] = s["mmns_marks_rescreened"]
    assert V.items(ev)[0]["P4_x24g_rescreen"] == "VERIFIED_PASS"
    s["d_pub_agreement"] -= 1
    assert V.items(ev)[0]["P4_x24g_rescreen"] == "OPEN"


def test_x24g_rescreen_consistency():
    x = EV["x24g"]
    s, rows = x["summary"], x["rows"]
    assert s["x24g_zero_deficit_marks"] == 368 and s["mmns_marks_rescreened"] == len(rows) == 365
    assert sum(s["skipped_non_mmns"].values()) == 3
    assert s["d_pub_agreement"] == len(rows)            # this folder's toric code reproduces X24G's d_pub
    assert s["row_reduction_checks"] >= 9
    assert s["survivors_meet_cf_or_nonrigid"]           # necessary half of the saturation identity
    assert s["saturation_identity_holds"] and s["saturation_rule_predicts_survival"]
    assert s["two_face_interior_marks"] >= 100
    assert s["meet_classes"]["neither"]["survive"] == 0 and s["meet_classes"]["neither"]["marks"] > 0
    for pat, c in s["two_face_pattern"].items():
        e, rv = (int(x.split("=")[1]) for x in pat.split(","))
        assert c["survive"] == (c["marks"] if rv - e >= 3 else 0), pat
    assert s["survivors"] == sum(r["survives"] for r in rows) < len(rows)
    for r in rows:
        assert r["d_pub"] - r["d_pub_cf_deleted"] in (0, 1)
        assert r["deficit_cf_deleted"] == (r["h11"] - r["r"]) - r["d_pub_cf_deleted"]
    lost = {(r["label"], r["ray"]) for r in rows if r["contraction"] == "CERTIFIED" and not r["survives"]}
    assert lost == {(f"orome/{c}", s_) for c in ("AdS", "dS") for s_ in (82, 86, 87)}
    assert s["survivors_certified_contraction"] == 0


def test_x24g_survivors_contain_the_alternative_loci():
    """Two independent screens: the other-chamber P2/F0/dP1 loci all sit among X24G's surviving rays."""
    alt = V.items(EV)[1]
    surv = EV["x24g"]["summary"]["survivor_rays"]
    for seed in ("orome", "aule"):
        assert alt[seed] and set(alt[seed]) <= set(surv[f"{seed}/AdS"]), seed


# ------------------------------------------------------------------ evidence consistency
def test_saturation_identity_on_every_row():
    for blk in EV["stencil"]["stencil"].values():
        for t in blk["targets"].values():
            assert t["required_neutral"] == 93 - t["picard_rank_r"]
            for v in t["ranks"].values():
                assert v["neutral_rank"] == 93 - len(v["outside"]) + v["rank_v_outside"]
                assert v["rank_v_outside"] == 4


def test_fi_cap_formula_and_allowed_surfaces():
    nodes = {"P2": 3, "F0": 4}
    for s in EV["quiver"]["surfaces"]:
        name = s["surface"]
        n = nodes.get(name, int(name[2:]) + 3 if name.startswith("dP") else None)
        r = {"P2": 1, "F0": 2}.get(name, int(name[2:]) + 1 if name.startswith("dP") else None)
        assert s["nodes"] == n and s["picard_rank_r"] == r
        assert s["image_pair_cap"] == n // 2
        assert s["cap_meets_r"] == (n // 2 >= r)
    assert [s["surface"] for s in EV["quiver"]["surfaces"] if s["cap_meets_r"]] == ["P2", "F0", "dP1"]


def test_trace_controls_refute_the_obstruction():
    q = EV["quiver"]
    lit = {(c["arxiv"], c["ref"].split(", ")[-1]): c for c in q["literature_controls"]}
    pdp = lit[("2007.14749", "Infrared Duality in Unoriented Pseudo del Pezzo")]
    assert (pdp["node_trace"], pdp["trace_prediction"], pdp["consistent_with_trace_claim"]) == (2, -2, False)
    t3, t4 = lit[("0707.0298", "Table 3")], lit[("0707.0298", "Table 4")]
    assert (t3["fixed"], t3["trace_prediction"]) == (2, 0) and (t4["fixed"], t4["trace_prediction"]) == (0, 0)
    dp0 = lit[("0707.0298", "Table 5")]
    assert dp0["consistent_with_trace_claim"] and dp0["trace_prediction"] == 1
    assert q["same_prediction_different_node_trace"] == ["C2/Z2 x C"]
    assert len(q["trace_claim_counterexamples"]) == 2 and q["controls_are_torus_involutions"]
    for c in lit.values():
        assert 2 * c["pairs"] + c["fixed"] == c["nodes"] and c["rank_k0_is_nodes"]
        assert c["fi_rank_cap"] == c["pairs"] <= c["nodes"] // 2
    assert [b["arxiv"] for b in q["scope_boundary_controls"]] == ["1304.0022"]
    assert not q["scope_boundary_controls"][0]["sigma_fixes_S"]


def test_trace_grade_follows_the_controls():
    ev = copy.deepcopy(EV)
    ev["quiver"]["controls_are_torus_involutions"] = False
    assert V.items(ev)[0]["P2_trace_subclaim"] == "NOT-ESTABLISHED"
    ev["quiver"]["trace_claim_counterexamples"] = []
    g = V.items(ev)[0]
    assert g["P2_trace_subclaim"] == "PLAUSIBLE"
    assert {r["id"]: r["grade"] for r in V.findings(g)}["A02"] == "VERIFIED_PASS"


def test_bruteforce_rows_and_grades():
    for seed, blk in EV["bf"]["seeds"].items():
        grades = {r["grade"] for r in blk["rows"]}
        assert grades <= {"PASS", "FAIL"}   # no OPEN row: the covering cap was never reached
        for r in blk["rows"]:
            q = Fraction(r["Q"])
            assert (r["grade"] == "PASS") == (q <= V.L), (seed, r["Q"], r["grade"])
            m, k = r["M"], r["K"]
            assert Fraction(-sum(a * b for a, b in zip(m, k)), 2) == q
    cmp = EV["bf"]["comparison_with_track"]["seeds"]
    assert all(v["identical_sets_with_grades"] and not v["only_audit"] and not v["only_track"] for v in cmp.values())


def test_f10_lattice():
    aule = EV["pfv"]["seeds"]["aule"]
    assert aule["F10"]["exact_K_prime"] == "17/6" and aule["F10"]["printed_K_prime"] == "17/5"
    assert (Fraction(17, 6) * 48).denominator == 1 and (Fraction(17, 5) * 48).denominator != 1
    assert all((Fraction(x) * 48).denominator == 1 for x in aule["replays"]["published"]["p"])


def test_track_rerun_record():
    rr = EV["rerun"]
    assert rr["track_commit"] == V.TRACK["commit"]
    assert rr["pytest"] == {"exit_code": 0, "passed": 9, "failed": 0, "skipped": 0, "warnings": 0}
    assert rr["lean"]["theorems"] == 38 and rr["lean"]["mutations_rejected"] == rr["lean"]["mutations"] == 4
    assert rr["lean"]["warnings"] == 0 and rr["lean"]["sorry"] == 0
    assert rr["reproduce"]["byte_identical"] and rr["reproduce"]["files_compared"] == 22
    assert rr["figures_arial_only"]
    assert rr["d12"]["same_filters"] and rr["d12"]["no_stage1_output_before_change"]
    assert rr["d11"]["control_scope_inherited"]
    assert rr["d15"]["overlap_seconds"] == 6.493
    assert rr["licence"]["dkmmr_derived_block_committed"] and not rr["licence"]["raw_archives_committed"]


# ------------------------------------------------------------------ cone certificate unit test
def test_covering_synthetic_half_plane():
    e0 = (0, 1)
    quad_a = {"normals": [(1, 0), (0, 1)]}
    quad_b = {"normals": [(-1, 0), (0, 1)]}
    far = {"normals": [(1, 0), (0, -1), (1, 1)]}
    p = (0, 0)
    both = cone_x.covering(p, [quad_a, quad_b], e0)
    assert both["certified"] and both["active_hyperplanes"] == [(1, 0)] and both["cells"] == 2
    one = cone_x.covering(p, [quad_a], e0)
    assert not one["certified"] and one["uncovered_cells"] == [[-1]]
    outside = cone_x.covering((1, -1), [quad_a, quad_b], e0)
    assert not outside["certified"] and outside["chambers"] == []
    assert cone_x.covering((1, 1), [quad_a, far], e0)["chambers"] == [0]


# ------------------------------------------------------------------ Lean
def test_lean_status_record():
    s = read_json(HERE / "outputs/lean_status.json")
    assert "4.36.0" in s["toolchain"]
    assert s["exit_code"] == 0 and s["warnings"] == 0 and s["errors"] == 0 and s["sorry"] == 0
    assert s["native_decide"] is False and s["axioms_ok"] and s["every_theorem_printed"]
    assert set(s["axioms_used"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert s["theorem_count"] == len(s["theorems"]) >= 40
    assert len(s["mutations"]) >= 3 and s["mutations_rejected"] == len(s["mutations"])


def test_lean_source_hygiene():
    text = (HERE / "Audit.lean").read_text()
    body = re.sub(r"/-.*?-/", "", text, flags=re.S)
    assert text.startswith("import Init\n")
    assert not re.search(r"\bsorry\b", body) and "native_decide" not in body and "axiom " not in body


def test_lean_live_compile_and_mutation():
    text = (HERE / "Audit.lean").read_text()
    env = {"ELAN_OFFLINE": "1", "PATH": "/usr/bin:/bin"}
    ok = subprocess.run([str(LEAN), "--stdin"], input=text, capture_output=True, text=True, env=env)
    assert ok.returncode == 0 and "warning" not in ok.stdout + ok.stderr
    bad = text.replace("neutralRank 9 4 = 88", "neutralRank 9 4 = 89", 1)
    assert bad != text
    res = subprocess.run([str(LEAN), "--stdin"], input=bad, capture_output=True, text=True, env=env)
    assert res.returncode != 0 and "error" in res.stdout + res.stderr


# ------------------------------------------------------------------ hygiene
def deliverables():
    return sorted(p for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts)


def test_banned_token_absent_from_bytes_and_paths():
    for p in deliverables():
        rel = str(p.relative_to(HERE)).lower().encode()
        assert BANNED not in rel, rel
        assert BANNED not in p.read_bytes().lower(), rel
    assert BANNED not in str(HERE).lower().encode()


def test_every_json_is_strict():
    found = [p for p in deliverables() if p.suffix == ".json"]
    assert len(found) >= 9
    for p in found:
        text = p.read_text()
        assert "NaN" not in text and "Infinity" not in text
        read_json(p)


def test_decisions_tsv_rows_unique():
    with (HERE / "decisions.tsv").open() as handle:
        lines = [ln for ln in handle.read().splitlines() if ln.strip()]
    assert lines[0] == "id\tdecision\treason\tconsequence"
    rows = lines[1:]
    assert len(rows) == len(set(rows)) >= 10
    ids = [r.split("\t")[0] for r in rows]
    assert len(ids) == len(set(ids))
    assert all(len(r.split("\t")) == 4 for r in rows)


def test_report_structure():
    text = (HERE / "report.md").read_text()
    heads = re.findall(r"^## (.+)$", text, flags=re.M)
    assert heads[-1] == "Honest Open Limits"
    for needle in ("ORCHESTRATOR-WORDING-ARTIFACT", "QUIVER-OBSTRUCTED", "A2-PFV-FOUND CONFIRMED", "LIVE-CONDITIONAL",
                   "Certified", "Numerical", "F01", "F10", "A09"):
        assert needle in text, needle
    tally = REF["severity_tally"]
    assert f"{tally['MAJOR']} MAJOR" in text and f"{tally['CRITICAL']} CRITICAL" in text


def png_dpi(path):
    data = path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    pos = 8
    while pos < len(data):
        length, kind = struct.unpack(">I4s", data[pos:pos + 8])
        if kind == b"pHYs":
            x, y, unit = struct.unpack(">IIB", data[pos + 8:pos + 17])
            assert unit == 1
            return round(x * 0.0254), round(y * 0.0254)
        pos += 12 + length
    raise AssertionError("no pHYs chunk")


def test_figure_png_300_dpi_and_pdf_arial_only():
    pngs = sorted((HERE / "figures").glob("*.png"))
    pdfs = sorted((HERE / "figures").glob("*.pdf"))
    assert pngs and len(pngs) == len(pdfs)
    for p in pngs:
        assert png_dpi(p) == (300, 300)
    for p in pdfs:
        lines = subprocess.run([PDFFONTS, str(p)], capture_output=True, text=True, check=True).stdout.splitlines()[2:]
        fonts = {ln.split()[0].split("+")[-1] for ln in lines if ln.strip()}
        assert fonts and fonts <= {"ArialMT", "Arial-BoldMT"}, fonts


def test_figure_text_has_no_mathtext():
    src = (HERE / "figure_x.py").read_text()
    assert "$" not in src and '"text.usetex": False' in src
    names = [s["surface"] for s in EV["quiver"]["surfaces"]]
    assert all("$" not in n for n in names)


def test_compute_ledger_within_caps():
    with (HERE / "outputs/compute_ledger.tsv").open() as handle:
        rows = list(csv.DictReader(io.StringIO(handle.read()), delimiter="\t"))
    assert rows
    for r in rows:
        assert float(r["cpu_seconds"]) < 1800, r      # no job above 30 core-minutes
        assert int(r["threads"]) <= 2
    total = sum(float(r["cpu_seconds"]) for r in rows)
    assert total < 3 * 3600
    assert REF["cpu_core_hours_ledger"] == round(total / 3600, 4)
    assert any(r["job"].startswith("estimate") for r in rows)   # untracked development compute is declared


def test_sources_pinned_and_not_committed():
    with (HERE / "sources.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert {r["key"] for r in rows} == {"mmns", "dkmmr"}
    for r in rows:
        assert re.fullmatch(r"[0-9a-f]{64}", r["sha256"]) and r["committed"] == "no"
    assert not [p for p in deliverables() if p.suffix in (".p", ".pkl", ".gz", ".tar")]
