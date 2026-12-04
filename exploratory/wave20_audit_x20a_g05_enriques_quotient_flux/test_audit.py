"""Independent headline and deliverable checks."""
import csv
import json
import os
import subprocess
import unicodedata
from pathlib import Path

import pytest

from core import bulk_and_window, diagram_and_weights, generic_fibre
from euler import pushforward
from geometry import published_chart
from handoff import headline
from landscape import review_checks

ROOT=Path(__file__).resolve().parent
RESULTS=json.loads((ROOT/"results.json").read_text())


@pytest.fixture(scope="session",autouse=True)
def remove_bytecode():
    yield
    for path in ROOT.rglob("*.pyc"):
        path.unlink()
    for path in sorted(ROOT.rglob("__pycache__"),reverse=True):
        path.rmdir()


def strict_json(text):
    def invalid_constant(value):
        raise ValueError(value)

    def unique(pairs):
        obj=dict(pairs)
        if len(obj)!=len(pairs):
            raise ValueError("duplicate JSON key")
        return obj
    return json.loads(text,parse_constant=invalid_constant,object_pairs_hook=unique)


def test_files_and_git():
    banned="".join(map(chr,(111,114,120)))
    for path in sorted(ROOT.rglob("*")):
        if path.is_file() and path.suffix!=".pyc":
            value=path.read_text(encoding="utf-8")
            assert banned not in value.casefold(),path
            assert all(unicodedata.category(c)!="Cc" or c in "\n\t" for c in value),path
            if path.suffix==".json":
                strict_json(value)
    report=(ROOT/"report.md").read_text()
    assert report.rsplit("\n## ",1)[-1].startswith("Honest Open Limits\n")
    assert all(title in report for title in ("CRITICAL","MAJOR","MINOR","VERIFIED_PASS","OPEN"))
    with (ROOT/"decisions.tsv").open() as file:
        rows=list(csv.DictReader(file,delimiter="\t"))
    assert len({row["id"] for row in rows})==len(rows)==len({row["choice"] for row in rows})
    # The audit uses tables. Figure rules are checked by requiring the absence
    # of generated graphics in this text-only artifact.
    assert not any(path.suffix in {".png",".svg",".pdf"} for path in ROOT.rglob("*"))
    if (ROOT.parent.parent/".git").exists():
        base="35f67a9beda43ede9f3e26620517ffbb4a975e1b"
        revs=[base,"c3c4dca","a0a5f68","417c8be"]
        status=[subprocess.run(["git","merge-base","--is-ancestor",ref,"HEAD"],
                               cwd=ROOT).returncode for ref in revs]
        assert status==[0,1,1,1]
        messages=subprocess.check_output(["git","log","--format=%B",base+"..HEAD"],cwd=ROOT,text=True)
        assert banned not in messages.casefold()


def test_mirror():
    location=os.environ.get("X20A_AUDIT_MIRROR")
    if location is None:
        return
    mirror=Path(location)
    assert mirror.is_dir()
    subprocess.run(["diff","-r","-x","__pycache__",str(ROOT),str(mirror)],check=True)


def test_identity_and_fold():
    assert generic_fibre()==RESULTS["identity"]
    assert RESULTS["identity"]["branch_orders"]==[3,2]
    assert RESULTS["identity"]["phi1_composite_square"]=="identity"
    assert diagram_and_weights()==RESULTS["fold_and_weights"]
    assert RESULTS["fold_and_weights"]["affine_action"]==[3,2,1,0,4]
    assert RESULTS["fold_and_weights"]["paired_index_constraint_determinant"]==2


def test_geometry_and_euler():
    g=RESULTS["geometry"]
    assert len(g["members"])==4
    assert all(point["orders"]==[4,6,12] for row in g["members"].values() for point in row)
    assert g["other_curve_cover_arithmetic_genera"]==[7,7]
    assert g["higgs_normalization_genera"]==[21,11]
    assert g["blowup_discrepancy"]==1
    assert g["published_double_cover_chart_remains_singular"] and published_chart()
    assert pushforward()==RESULTS["euler"]
    e=RESULTS["euler"]
    assert [e[key] for key in ("chern_number_cover","stringy_quotient_candidate",
                               "zero_flux_D3_candidate")]==[432,264,11]


def test_bulk_window_and_literature():
    assert bulk_and_window()==RESULTS["bulk_window"]
    assert json.loads(json.dumps(review_checks()))==RESULTS["literature_arithmetic"]



def require_matching_handoff(value):
    assert value==headline()


def test_every_handoff_field_is_checked():
    value=strict_json((ROOT/"handoff.json").read_text())
    require_matching_handoff(value)
    for field in value:
        changed=value.copy()
        changed[field]="planted mutation"
        with pytest.raises(AssertionError):
            require_matching_handoff(changed)


def test_three_upstream_rejections_and_axioms():
    result=strict_json((ROOT/"upstream_integrity.json").read_text())
    assert result["mirror_files"]==38 and result["mirror_verified"]
    assert result["control_characters"]==0
    assert result["design_rows_unchanged"]==10
    assert all(row["test_exit"]==1 for row in result["changed_handoff_fields_rejected"].values())
    assert set(result["changed_handoff_fields_rejected"])=={
        "k_tau","folded_rank","N_D3_conditional_G4_zero"}
    assert result["lean_theorems"]==23
    assert result["lean_warnings"]==result["lean_sorry"]==0
    assert set(result["lean_axioms"])=={"propext","Classical.choice","Quot.sound"}
    replay=(ROOT/"upstream-pytest.log").read_text()
    assert "28 passed" in replay and replay.count("::test_lean_mutation_breaks")==5


def test_strict_json_rejects_mutations():
    for corrupted in ('{"x":NaN}','{"x":Infinity}','{"x":1,"x":2}'):
        with pytest.raises(ValueError):
            strict_json(corrupted)
