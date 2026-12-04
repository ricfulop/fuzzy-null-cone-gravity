import copy
import csv
import re
import subprocess

import pytest

from handoff import HERE, strict_load, validate
from preflight import evaluate as exact_controls
from pillar1.proton import evaluate as lifetime_control
from pipeline_gate import REQUIRED, Receipt, classify
from rank_architectures import ranking
from rubric_reachability import synthetic, rank_key
from verify_lean import check as lean_check


def read(filename):
    return strict_load(HERE/filename)


def field_paths(value, path=()):
    if isinstance(value, dict):
        children = value.items()
    elif isinstance(value, list):
        children = enumerate(value)
    else:
        return
    for key, child in children:
        child_path = (*path,key)
        yield child_path
        yield from field_paths(child,child_path)


HANDOFF = read("wave23_handoff.json")


@pytest.mark.parametrize("path", list(field_paths(HANDOFF)), ids=lambda path: "/".join(map(str,path)))
def test_handoff_field_mutation(path):
    mutated = copy.deepcopy(HANDOFF)
    target = mutated
    for address in path[:-1]:
        target = target[address]
    target[path[-1]] = "planted mutation"
    with pytest.raises(AssertionError):
        validate(mutated)


def test_clean_handoff_and_fixed_headlines():
    validate(HANDOFF)
    assert (HANDOFF["candidates"],HANDOFF["conditional"],HANDOFF["viable"]) == (20,13,0)
    assert [x["architecture"] for x in HANDOFF["ranked"]] == ["CICY-GS","asymmetric-Het","IIB-dP5-global"]
    assert [x["score"] for x in HANDOFF["ranked"]] == [17,17,16]
    assert HANDOFF["reviewed_channels"] == 65
    assert HANDOFF["derived_falsifiers_5sigma"] == 0
    assert HANDOFF["proposed_modal_total_usd"] == 511.76
    assert HANDOFF["proposed_modal_peak_job_usd"] == 38.15
    assert HANDOFF["severity_tally"] == {"CRITICAL":1,"MAJOR":5,"MINOR":1,"VERIFIED_PASS":6,"OPEN":5}


def test_overtaking_synthetic_profiles_and_tsv_export():
    rows = ranking()
    sample = sorted([synthetic(False),*rows,synthetic(True)],key=rank_key)
    assert sample[0]["id"] == "synthetic-first"
    assert sample[-1]["id"] == "synthetic-last"
    with (HERE/"architectures.tsv").open() as f:
        exported = list(csv.DictReader(f,delimiter="\t"))
    for i,(row,tsv) in enumerate(zip(rows,exported,strict=True),1):
        assert int(tsv["rank"]) == i
        for field, value in tsv.items():
            assert value == (str(row[field]) if row[field] is not None else "")


def test_exact_charges_and_lifetime_replay():
    controls = read("preflight_results.json")
    assert exact_controls() == controls
    assert controls["tetra_indices"] == [0,-8,0,-4,0]
    assert controls["tetra_c2_bundle"] == [24,8,20,12]
    assert controls["tetra_c2_difference"] == [0,16,4,12]
    assert controls["tetra_slope_at_diagonal"] == [0]*5
    assert controls["otsuka_Q_downstairs_indices"] == [-1,-2]
    assert (controls["dp5_d5_cube"],controls["dp5_d5_c2"]) == (20,68)
    assert sorted(set(controls["dp5_SO8_capacity_after_visible_charge"].values())) == [8,40]
    assert 64450 < controls["BHOP_only_single_exchange_saturation_squark_GeV"] < 64451
    assert lifetime_control() == read("pillar1/proton_results.json")


def test_eft_headline_and_solver_control():
    rge = read("pillar1/rge_results.json")
    assert rge["solver_max_abs_difference"] < 1e-8
    assert max(x["max_abs"] for x in read("pillar1/sm_crosscheck.json").values()) < 1e-9
    assert rge["SM_zero_GeV"][0] == pytest.approx(2.6417393e10)
    assert rge["SM_lambda_min_to_reduced_Planck"] == pytest.approx(-.01159932,rel=1e-6)
    high, split = [rge["models"][name][0] for name in ("high","split")]
    assert high["degenerate_finite_crossings_GeV"][0] == pytest.approx(9.4582696e10)
    assert split["degenerate_finite_crossings_GeV"][0] == pytest.approx(1.2046392e8)
    assert high["gauge_at_finite_crossings"][0]["delta_alpha3_inverse"] == pytest.approx(-3.7911,rel=2e-5)
    assert split["gauge_at_finite_crossings"][0]["delta_alpha3_inverse"] == pytest.approx(-.3309,rel=2e-4)


@pytest.mark.parametrize("pipeline", REQUIRED)
def test_each_future_gate_reaches_go_and_rejects_mutated_predicates(pipeline):
    synthetic = dict.fromkeys(REQUIRED[pipeline],Receipt.CERTIFIED_PASS)
    assert classify(pipeline,synthetic) == "GO"
    for k in synthetic:
        assert classify(pipeline,synthetic | {k:Receipt.CERTIFIED_FAIL}) == "STOP"
        assert classify(pipeline,synthetic | {k:Receipt.UNKNOWN}) == "HOLD"


def test_observable_catalog_complete_for_surviving_architectures():
    document = read("falsifier_map.json")
    conditional = {row["id"] for row in ranking() if row["verdict"] in {"VIABLE","CONDITIONAL"}}
    assert set(document["by_architecture"]) == conditional
    for channels in document["by_architecture"].values():
        assert len(channels) == 5
        assert {c["channel"] for c in channels} == set(document["experiments"])
        for c in channels:
            assert c["prediction_status"] == "tunable"
            assert c["projected_significance"] is None
            for experiment in document["experiments"][c["experiment_catalog_key"]]:
                assert {"name","date","sensitivity","url"} <= experiment.keys()


def test_citations_and_pipeline_resources():
    with (HERE/"literature.tsv").open() as f:
        papers = list(csv.DictReader(f,delimiter="\t"))
    ids = {r["id"] for r in papers}
    assert len(ids) == len(papers)
    assert all(r["verification"].startswith("alphaXiv full text ") and r["locator"] and r["bounded_claim"]
               for r in papers)
    for source in ("report.md","wave23_blueprint.md"):
        matches = set(re.findall(r"https://www.alphaxiv.org/abs/([\w./-]+)",(HERE/source).read_text()))
        assert matches <= ids
    for row in ranking():
        assert set(row["source_ids"].split()) <= ids
    for pipeline in read("modal_pipelines.json")["pipelines"]:
        assert set(pipeline["catalog"]["source_ids"]) <= ids
        assert pipeline["modal"]["peak_job_usd"] <= 250
        assert pipeline["success_probability"]["kind"] == "subjective estimate"


def test_live_lean_mutations_and_axioms():
    assert read("lean_status.json") == lean_check()


def test_deliverable_hygiene_and_git_scope():
    token = bytes((111,114,120))
    for path in HERE.rglob("*"):
        if path.is_file() and path.suffix != ".pyc":
            data = path.read_bytes()
            assert token not in data.lower(), path.name
            assert not any((byte < 32 and byte not in (9,10)) or byte == 127 for byte in data), path.name
            if path.suffix == ".json":
                strict_load(path)
            assert path.suffix not in {".png",".pdf",".svg"}, "No figures were selected for this track"
    with (HERE/"decisions.tsv").open() as f:
        decisions = list(csv.DictReader(f,delimiter="\t"))
    assert len({d["id"] for d in decisions}) == len(decisions)
    assert len({(d["choice"],d["rationale"]) for d in decisions}) == len(decisions)
    report = (HERE/"report.md").read_text()
    assert report.startswith("# Wave 22E first-principles architecture review\n\n| Core Link")
    assert all(f"Task {i} ·" in report for i in range(6))
    assert report.rsplit("\n## ",1)[1].startswith("Honest Open Limits\n")
    base = HANDOFF["base_sha"]
    freeze = HANDOFF["rubric_freeze_sha"]
    logs = subprocess.check_output(["git","log","--format=%B",base+"..HEAD"],cwd=HERE)
    assert token not in logs.lower()
    for commit in ("c3c4dca","a0a5f68","417c8be"):
        code = subprocess.run(["git","merge-base","--is-ancestor",commit,"HEAD"],cwd=HERE).returncode
        assert code == 1
    ancestor = subprocess.check_output(["git","merge-base",base,"HEAD"],cwd=HERE,text=True).strip()
    assert ancestor == base
    changed = subprocess.check_output(["git","diff","--name-only",base,"HEAD"],cwd=HERE,text=True).splitlines()
    assert all(name.startswith("exploratory/"+HERE.name+"/") for name in changed)
    for file in ("rubric.json","rubric_reachability.py","test_rubric_reachability.py"):
        pinned = subprocess.check_output(["git","show",f"{freeze}:exploratory/{HERE.name}/{file}"],cwd=HERE)
        assert pinned == (HERE/file).read_bytes()
