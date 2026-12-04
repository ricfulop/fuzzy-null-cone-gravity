from collections import Counter
from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path
import re

import pytest

from exact import charge_audit
from reproduce import build, verify_handoff
from verify_lean import verify

ROOT = Path(__file__).resolve().parent


@pytest.fixture(scope="session")
def computed():
    return build()


def test_geometry(computed):
    geometry = computed["geometry"]
    assert len(geometry["fixed_eigenline_pairs_empty"]) == 8
    assert set(geometry["fixed_eigenline_pairs_empty"].values()) == {9}
    assert set(geometry["surface_fixed_points"].values()) == {3}
    assert geometry["common_critical_base_points"] == 0
    assert geometry["critical_base_points_each"] == 6
    assert geometry["evaluation_nonsingular"] == {"1":[True,True],"2":[True,True]}
    assert geometry["quadratic_evaluation_full_rank"] == geometry["evaluation_nonsingular"]
    assert computed["topology"]["hodge_cover"] == [19,19]
    assert computed["topology"]["hodge_quotient"] == [3,3]
    assert computed["topology"]["euler_cover_and_quotient"] == [0,0]


def test_topological_index_and_stability(computed):
    top = computed["topology"]
    assert top["rank_visible"] == 4 and top["determinant_character"] == [0,0]
    assert (top["c3_visible_cover"],top["index_cover"],top["index_families"]) == (-54,-27,3)
    assert top["c2_T_cover_pairings"] == [36,36,0]
    assert top["c2_V_cover_pairings"] == [24,15,36]
    assert top["c2_T_c2_V_and_remainder_quotient_free_pairings"] == [[0,12,0],[1,8,4],[-1,4,-4]]
    assert top["remainder_cover_coefficients"] == [11,8,-4]
    assert top["remainder_cover_pairings"] == [12,21,-36]
    assert top["fivebrane_only_negative_pairing"] == -3
    assert top["direct_V1_wall_check"] == [-33,0,33]
    assert max(top["sufficient_wall_slopes"]) == -27
    assert (top["visible_bogomolov_c2_dot_J"],top["hidden_target_bogomolov_c2_dot_J"]) == (387,153)


def test_hidden_control(computed):
    hidden = computed["topology"]["hidden_followup"]
    assert hidden["fivebrane_pairings"] == [16,10,0]
    assert hidden["chi_L_and_L2"] == [8,58]
    assert hidden["FI_residual"] == "0"
    assert hidden["FI_and_couplings_witness"]
    assert all(Fraction(margin)>0 for margin in hidden["gauge_kinetic_margins"])


def test_derived_characters_and_single_lift(computed):
    data = computed["bundle"]
    assert data["H1_V"] == [3]*9 and data["H1_V_dual"] == [0]*9
    assert data["H1_wedge2_V"] == [0,1,1,0,0,1,0,1,0]
    assert data["H1_EndV"] is None
    assert data["Ext1_V2_V1"] == [2]*9 and data["Ext1_V1_V2"] == [6]*9
    assert data["H1_End_V1"] == [1]*9 and data["H1_End_V2"] == [1,3,3,2,2,3,2,3,2]
    assert data["H1_EndV_extension_direction_lower_bounds"] == [1]+[2]*8
    assert data["H1_EndV_filtered_upper_bounds"] == [9,12,12,11,11,12,11,12,11]
    cases = data["wilson_cases"]
    assert cases["literal"]["observable_projection_gate"] == "FAIL"
    assert cases["spinor_retained"]["vector_characters"]["T"] == [1,2]
    assert cases["spinor_retained"]["projected"]["vector"] == {"Hu":1,"Hd":1,"T":1,"Tbar":1}
    for label in ("vector_retained","canonical_axis_control"):
        case = cases[label]
        assert case["observable_projection_gate"] == "PASS"
        assert case["unbroken_algebra_dimension"] == 13
        assert case["projected"]["vector"] == {"Hu":1,"Hd":1,"T":0,"Tbar":0}


def test_protection_and_yukawa_scope(computed):
    charges = charge_audit()
    assert len(charges["above_scale_X_forbids"]) == 4
    assert set(charges["single_spurion_dressing_powers"].values()) == {1}
    assert charges["operators_y6_and_x3"]["Nudd"] == [0,0]
    assert set(charges["anomalies_one_family_plus_vectorlike_higgs_Dynkin2"].values()) == {0}
    assert charges["tier_A"] == "STOP"
    assert computed["C4_tier_B"] == "OPEN"
    assert computed["yukawa"]["graded_rank_up_down"] == [2,2]
    assert computed["yukawa"]["nonsplit_rank_range_up_down"] == [[2,3],[2,3]]


def test_live_projection_mutation(computed):
    from exact import project_case
    from gate import FAMILY, VECTOR, CHARACTERS, c2
    data = computed["bundle"]
    visible,dual,wedge = (dict(zip(CHARACTERS,data[key],strict=True))
                         for key in ("H1_V","H1_V_dual","H1_wedge2_V"))
    consistent = {field:tuple(c) for field,c in
                  data["wilson_cases"]["vector_retained"]["spinor_characters"].items()}
    def require_pass(case):
        assert c2(case["projected"],case["unique_common_spin_lift"]) == "PASS"
    require_pass(project_case(visible,dual,wedge,consistent,VECTOR))
    with pytest.raises(AssertionError):
        require_pass(project_case(visible,dual,wedge,{**consistent,"Q":FAMILY["Q"]},VECTOR))


def leaf_paths(value, path=()):
    if isinstance(value,dict):
        for key,term in value.items():
            yield from leaf_paths(term,(*path,key))
    elif isinstance(value,list):
        for key,term in enumerate(value):
            yield from leaf_paths(term,(*path,key))
    else:
        yield path


def test_every_serialized_leaf_is_bound(computed):
    def reject_key(value):
        raise ValueError(f"Invalid JSON number {value}")
    raw = json.loads((ROOT/"handoff.json").read_text(),parse_constant=reject_key)
    verify_handoff(raw,computed)
    for path in leaf_paths(raw):
        mut = deepcopy(raw)
        cursor = mut
        for key in path[:-1]:
            cursor = cursor[key]
        cursor[path[-1]] = {"altered":True}
        with pytest.raises(AssertionError):
            verify_handoff(mut,computed)
    with pytest.raises(AssertionError):
        verify_handoff({**raw,"unexpected":0},computed)


def test_report_and_source_hygiene():
    banned = "".join(map(chr,(111,114,120)))
    allowed = {".md",".py",".lean",".tsv",".json",".sh"}
    for path in ROOT.iterdir():
        if not path.is_file():
            continue
        assert path.suffix in allowed
        assert banned not in path.name.casefold()
        payload = path.read_bytes()
        assert banned not in payload.decode().casefold(),path
        assert not set(payload).intersection(set(range(32))-{9,10} | {127}),path
    report = (ROOT/"report.md").read_text()
    findings = re.findall(r"\*\*\[(CRITICAL|MAJOR|MINOR|VERIFIED_PASS|OPEN)\] S\d\d",report)
    assert Counter(findings) == Counter(CRITICAL=2,MAJOR=2,MINOR=1,VERIFIED_PASS=7,OPEN=5)
    assert report.rsplit("\n## ",1)[-1].startswith("Honest Open Limits\n")
    for task in range(7):
        assert f"| {task} |" in report
    decision = (ROOT/"decisions.tsv").read_text().splitlines()
    assert len(set(decision)) == len(decision)
    assert len({line.split("\t")[0] for line in decision}) == len(decision)
    sources = (ROOT/"sources.tsv").read_text().splitlines()[1:]
    assert len(sources) == 10
    assert all(re.fullmatch(r"[0-9a-f]{64}",row.split("\t")[2]) for row in sources)


def test_lean_arithmetic_and_mutations():
    result = verify()
    assert result["theorems"] == 9 and result["warnings"] == result["sorry"] == 0
    assert len(result["mutations"]) == 3
