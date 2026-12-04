"""Machine checks for audit evidence, reporting, and serialized provenance."""
import json
import re

import pytest

from audit_handoff import build, read
from audit_io import HERE


@pytest.fixture(scope="session",autouse=True)
def clean_bytecode():
    yield
    for candidate in HERE.rglob("*.pyc"):
        if ".snapshot" not in candidate.parts:
            candidate.unlink()
    folders = [p for p in HERE.rglob("__pycache__") if ".snapshot" not in p.parts]
    for candidate in sorted(folders, key=lambda p: len(p.parts), reverse=True):
        if candidate.is_dir() and not any(candidate.iterdir()):
            candidate.rmdir()


def files():
    return [p for p in HERE.rglob("*") if p.is_file() and ".snapshot" not in p.parts
            and p.suffix!=".pyc" and "__pycache__" not in p.parts]


def unique_keys(pairs):
    result = {}
    for key,value in pairs:
        assert key not in result
        result[key]=value
    return result


def invalid_constant(value):
    raise ValueError(value)


def test_hygiene():
    banned = "".join(map(chr,(111,114,120)))
    for path in files():
        content=path.read_text(encoding="utf-8")
        assert banned not in str(path.relative_to(HERE)).lower()
        assert banned not in content.lower()
        assert all(ord(c)>=32 and not 127<=ord(c)<=159 or c in "\t\n" for c in content),path
        if path.suffix==".json":
            json.loads(content,object_pairs_hook=unique_keys,parse_constant=invalid_constant)
    rows = (HERE/"decisions.tsv").read_text().splitlines()[1:]
    assert len(rows)==len(set(rows))==len({s.split("\t")[0] for s in rows})
    assert all(len(s.split("\t"))==4 for s in rows)
    assert not any(p.suffix in (".pdf",".png") for p in files())


def test_report_tally_and_scope():
    report=(HERE/"report.md").read_text()
    for label, expected in (("CRITICAL",0),("MAJOR",7),("MINOR",9),("VERIFIED_PASS",15),("OPEN",5)):
        assert len(re.findall(r"^- \*\*"+label+r" [A-Za-z]+[0-9]+\.",report,re.M))==expected
    assert report.rstrip().rsplit("\n## ",1)[-1].startswith("Honest Open Limits\n")
    assert "\x00" not in report
    assert "not a detection" in report


def test_source_archive_and_live_mutations():
    source=read("source_audit.json")
    assert source["source_mirror_byte_identical"]
    assert not source["text_control_characters"]
    assert not source["quarantined_ancestors"]
    assert len(source["dossiers"])==3
    assert all(rec["unchanged_at_tip"] for rec in source["dossiers"].values())
    assert set(source["result_first_commits"].values())=={"7623682"}
    assert len(source["cosmology_input_sha256"])>=15
    assert len(source["mutations"])==4
    assert all(m["caught"] for m in source["mutations"])
    assert source["A_L_CPL_and_nonphantom_actual_range"]==pytest.approx([1.03133,1.22977])
    assert all(v["posterior_draws"]==4000 and v["end_over_all_draws_including_50ms_margin_s"]<v["revival_s"]
               for v in source["bank_and_revival_bounds"].values())
    assert all(v["registered_decision"]==v["conservative_decision"]==v["registered_decision_without_C6"]
               for v in source["registered_calibration_recount"].values())


@pytest.mark.parametrize("event,n,p", [("GW150914",3740,.8706228281208233),
                                      ("GW190519_153544",907,.987885462555066)])
def test_echo(event,n,p):
    record=read("echo_audit.json")[event]
    primary=record["analyses"]["primary"]
    assert primary["N"]==n and primary["P"]==pytest.approx(p,abs=1e-12)
    assert primary["P95"][0]<p<primary["P95"][1]
    assert primary["null_p_max_abs_error"]==0
    assert primary["null_ks_one_sided_p"]>.01
    assert record["max_fractional_background_delta"]<3e-12
    assert record["max_fractional_on_source_delta"]<1e-12
    assert record["minimum_gate_on_tested_support"]==1
    assert record["latest_end_s"]<record["first_revival_s"]
    assert len(record["row_ids"])==38
    for det in ("H1","L1"):
        assert len(record["strain"][det]["sha256"])==64
        if event=="GW150914":
            assert record["strain"][det]["overlap"]=={"sample_offset":8323072,"samples":131072,"byte_identical":True}


def test_echo_thresholds_and_transients():
    record=read("echo_audit.json")
    assert record["combined_sidak"]==pytest.approx(.9832615473965459)
    injection=record["GW150914"]["injections"]
    assert [v["alpha_50"] for v in injection.values()]==pytest.approx([1.1566773913053592,1.1861611292898016])
    assert all(0<v["fractions"][v["alphas"].index(1)]<.5 for v in injection.values())
    o3=record["GW190519_153544"]
    primary=o3["analyses"]["primary"]
    secondary=o3["analyses"]["secondary"]
    assert [r["winning_rows"] for r in primary["row_maxima"]]==[8,20,4]
    assert [r["window_max_abs"]>25 for r in primary["row_maxima"]]==[True,True,False]
    assert primary["actual_min_if_exactly_one_row_wins"]==4/908
    assert secondary["registered_one_row_floor"]==3/888
    assert secondary["actual_min_if_exactly_one_row_wins"]==2/888<.0027
    assert len(o3["independent_rate_crosscheck"]["comparisons"])==2
    assert all(v["corr_20_1000_Hz"]>.995 for v in o3["independent_rate_crosscheck"]["comparisons"])


def test_exact_and_residual_cosmology():
    fit=read("c4_fit_audit.json")
    profile=read("c4_profile_audit.json")
    assert fit["Q"]==pytest.approx(12.1516,abs=.01)
    assert all(.6<v["A_L"]<1.8 for v in fit["fits"].values())
    assert fit["fits"]["nonphantom"]["w0_wa"][0]>=-1
    assert sum(fit["fits"]["nonphantom"]["w0_wa"])>=-1-1e-9
    assert abs(profile["observed_at_exact_fit_coordinates_delta_Q"])<.04
    assert abs(profile["tail_draw"]["full_minus_grid_Q"])<.1
    bootstrap=read("cosmo_sim_audit.json")["C4_Union3_corner_bootstrap"]["p_at_independent_Q"]
    assert bootstrap["n"]==20000 and bootstrap["exceedances"]==29
    assert bootstrap["p95"][0]<.00115<bootstrap["p95"][1]


@pytest.mark.parametrize("sample",["Union3","DES-SN5YR","Pantheon+"])
def test_joint_corner_result(sample):
    payload=read("cosmo_sim_audit.json")["families"][sample]
    lo,hi=payload["bounds_at_point_estimates"]
    assert hi==pytest.approx(5*lo)
    result=payload["scenarios"]
    assert set(result)=={"0.0","0.5","0.9"}
    assert all(lo<p["p"]<hi for p in result.values())
    assert all(p["p95"][0]>.00135 for p in result.values())
    assert all(p["familywise_without_C3"]["p95"][0]>.00135 for p in result.values())
    assert all(p["size_of_nominal_any_one_rule"]["p95"][0]>.00135 for p in result.values())


def test_handoff_recomputation_and_every_leaf_mutation():
    current=read("wave18_19_handoff.json")
    fresh=json.loads(json.dumps(build(),allow_nan=False))
    assert current==fresh

    def replacements(value):
        if isinstance(value,dict):
            for key,child in value.items():
                for changed in replacements(child):
                    yield {**value,key:changed}
        elif isinstance(value,list):
            for i,child in enumerate(value):
                for changed in replacements(child):
                    yield value[:i]+[changed]+value[i+1:]
        else:
            yield (value+1 if isinstance(value,(int,float)) else str(value)+"_mutated")

    for corrupted in replacements(current):
        assert corrupted!=fresh
