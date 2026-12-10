"""Offline replay of the independent Boundary 5 audit and custody checks."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess

from PIL import Image

from independent import calculate
from lean_audit import audit as audit_lean
from replay import audit as replay, canonical_hash, BASE, HERE, REPO
from verdict import classify

LANE = "exploratory/wave53_audit_x_b5_regulator_dictionary"
MIRROR = "artifacts/wave53-audit-x-b5-regulator-dictionary-2026-12-10"
FREEZE = "2ebc0cf433d6d369594eb3ed95a1396cfb0b9b97"
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945",
    "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
)
FROZEN = ("design_gate.json","verdict.py","tests/test_gate.py")

FROZEN_DIGESTS = {
    'design_gate.json': 'e3213586c3a7278658986e2553fe1a28926994fded12c7860ae630da1b9cd796',
    'verdict.py': '807e0183bd8efc55354090c1652216d94e01f1254078e8992b22994d33e2b707',
    'tests/test_gate.py': '46c8fdef271539e3f32cf7f902a3d75525e8066be67c8c123eb7970776258068',
}


def git(*args):
    return subprocess.check_output(["git",*args],cwd=REPO)


def present(commit):
    return subprocess.run(["git","cat-file","-e",commit+"^{commit}"],cwd=REPO,
                          stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode==0


def files(root):
    found = {}
    forbidden = ["".join(["o","r","x"]).encode(),b"/"+b"users"+b"/",b"/"+b"home"+b"/"]
    for p in sorted(root.rglob("*")):
        assert "__pycache__" not in p.parts and p.suffix != ".pyc", p.name
        if p.is_file():
            raw = p.read_bytes()
            assert not any(token in raw.lower() for token in forbidden), p.name
            found[p.relative_to(root).as_posix()] = sha256(raw).hexdigest()
    return found


def custody():
    assert git("rev-parse","--is-shallow-repository").strip()==b"false"
    history = set(git("rev-list","HEAD").decode().splitlines())
    assert BASE in history
    for ancestor in FORBIDDEN:
        if present(ancestor):
            assert ancestor not in history, ancestor
    if FREEZE in history:
        assert git("rev-parse",FREEZE+"^").decode().strip()==BASE
    else:
        assert git("rev-parse","HEAD^").decode().strip()==BASE
    changed = git("diff","--name-only",BASE,"HEAD").decode().splitlines()
    assert changed and all(p.startswith((LANE+"/",MIRROR+"/")) for p in changed)
    lane,mirror = files(REPO/LANE),files(REPO/MIRROR)
    assert lane and lane == mirror
    for prefix in (LANE,MIRROR):
        tracked = git("ls-tree","-r","--name-only","HEAD","--",prefix).decode().splitlines()
        assert {p.removeprefix(prefix+"/") for p in tracked}==set(lane)
        for name,digest in lane.items():
            assert sha256(git("show",f"HEAD:{prefix}/{name}")).hexdigest()==digest, name
        if FREEZE in history:
            for name in FROZEN:
                assert sha256(git("show",f"{FREEZE}:{prefix}/{name}")).hexdigest()==lane[name], name
    for name in FROZEN:
        assert lane[name] == FROZEN_DIGESTS[name], name
    return len(lane)


def figure_checks():
    forbidden = "".join(["o","r","x"]).encode()
    pdfs = sorted((HERE/"figures").glob("*.pdf"))
    assert len(pdfs)==3
    for pdf in pdfs:
        fonts = subprocess.check_output(["pdffonts",str(pdf)],text=True).splitlines()[2:]
        assert fonts and all(re.match(r"^\S*\+Arial(?:MT|[-A-Za-z]*)\s",f)
                             and re.search(r"\byes\s+yes\b",f) for f in fonts), fonts
        assert forbidden not in subprocess.check_output(["pdftotext",str(pdf),"-"]).lower()
        with Image.open(pdf.with_suffix(".png")) as raster:
            assert all(abs(dpi-300)<0.01 for dpi in raster.info["dpi"])
        # The PDF should contain vector geometry rather than embedded plot images.
        images = subprocess.check_output(["pdfimages","-list",str(pdf)],text=True)
        assert len(images.splitlines())==2, images
    return len(pdfs)


def archived(name):
    return json.loads((HERE/"results"/(name+".json")).read_text())


def compare(actual, expected, path="", *, subset=False):
    if isinstance(actual,dict):
        assert (actual.keys() <= expected.keys() if subset else actual.keys()==expected.keys()), path
        for key,value in actual.items():
            compare(value,expected[key],path+"/"+key,subset=subset)
    elif isinstance(actual,list):
        assert len(actual)==len(expected), path
        for i,(x,y) in enumerate(zip(actual,expected,strict=True)):
            compare(x,y,path+f"/{i}",subset=subset)
    elif type(actual) is float:
        assert math.isclose(actual,expected,rel_tol=1e-12), (path,actual,expected)
    else:
        assert actual==expected, (path,actual,expected)


def independent_checks():
    measured = calculate()
    compare(measured, archived("independent"))
    upstream = json.loads((REPO/"exploratory/wave53_b5_regulator_dictionary/results"
                           /"regulator_dictionary_packet.json").read_text())
    a,b = measured["A"],measured["B"]
    for key in ("bandlimit_window","counterexamples","scalar_boundary_residuals"):
        compare(a[key],upstream["pillar_b5a"][key],key,subset=True)
    for own,historical in zip(a["spin2_tensor_residuals"],
                              upstream["pillar_b5a"]["spin2_tensor_residuals"],strict=True):
        compare(own,historical,"spin",subset=True)
    for own,historical in zip(a["scalar_fixed_P2_residuals"],
                              upstream["pillar_b5a"]["scalar_fixed_P2_residuals"],strict=True):
        compare({k:{f:v for f,v in r.items() if not f.startswith("iterated")}
                 if isinstance(r,dict) else r for k,r in own.items() if k!="N"},
                historical,"fixed scalar",subset=True)
    for own,historical in zip(a["spin2_fixed_l2_residuals"],
                              upstream["pillar_b5a"]["spin2_fixed_l2_residuals"],strict=True):
        compare({k:v for k,v in own.items() if k in historical},historical,"fixed spin",subset=True)
    for key in ("L2_series_orders","eps_scan"):
        compare(a["einstein_angular_density"][key],upstream["pillar_b5a"]["einstein_angular_density"][key],
                key,subset=True)
    compare(b,upstream["pillar_b5b"],"scale",subset=True)
    return sum(r["cubic_pairs_checked"] for r in a["bandlimit_window"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",required=True)
    args = parser.parse_args()
    assert args.check
    count,figures = custody(),figure_checks()
    triples = independent_checks()
    lean = audit_lean()
    compare(lean,archived("lean"))
    replayed = replay()
    prior = archived("replay")
    for key,value in replayed.items():
        if key!="custody":
            compare(value,prior[key],key)
    live_record = archived("live")
    live = live_record["totals"]
    assert live_record["mode"] == "read_only_get_only" and live_record["vbm_writes_performed"] == 0
    assert live==dict(files=8,declarations=321,sorries=0,custom_axioms=0,sha_matches=8,digest_matches=8)
    pins = json.loads((REPO/"exploratory/wave53_b5_regulator_dictionary/results"
                       /"gigalean_crossref.json").read_text())["records"]
    for row, pin in zip(live_record["rows"], pins, strict=True):
        measured = row["record"]
        for key in ("repo","path","sha","declaration_count","declarations_sha256","sorry_count","axiom_count"):
            assert measured[key] == row[key] == pin[key], key
        assert canonical_hash(measured["declarations"]) == pin["declarations_sha256"]
    assert prior["custody"]["base_pytest"].startswith("30 passed")
    assert "verification PASSED" in prior["custody"]["base_reproduce"]
    verdict = classify(archived("classification"))
    assert verdict=="AMENDED"
    fresh = replayed["fresh"]
    survived = sum("reason" not in trial["packet"] for trial in fresh.values())
    print(f"Wave 53 Track 3A audit PASSED: {verdict}; {len(replayed['registered'])}/18 upstream "
          f"tampers rejected; {survived}/{len(fresh)} fresh packet tampers accepted; "
          f"{triples} exact cubic triples; "
          f"Lean {lean['upstream']['theorems']} upstream + {lean['audit']['theorems']} audit "
          f"theorems, axioms=[], {lean['audit']['semantic_mutations_killed']}/20 audit mutants killed; "
          f"live snapshot {live['files']} files/{live['declarations']} declarations, 0 VBM writes; "
          f"{figures} Arial vector figures; custody and {count}-file mirror verified.")


if __name__ == "__main__":
    main()
