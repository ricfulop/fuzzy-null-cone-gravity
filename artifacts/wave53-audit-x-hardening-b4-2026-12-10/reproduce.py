"""Offline replay of evidence, verifier decisions, certificate and custody."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

from PIL import Image

from audit_target import BASE, HERE, TARGET, level5, load
from counterfactuals import run as counterfactuals
from harvest import validate
from lean_and_pins import lean_check
from verdict import classify

REPO = HERE.parents[1]
LANE = "exploratory/wave53_audit_x_hardening_b4"
MIRROR = "artifacts/wave53-audit-x-hardening-b4-2026-12-10"
FREEZE = "ac580d78f3740833b46999583a93efadd8969bbd"
FROZEN = {
    "design_gate.json":"ff334dca1c55cb235a8985642ab92379756f839e3b452d476a31cbb0e4a414a7",
    "verdict.py":"0f5f0bdc0e239639a8dbe66ebd52399116c0635b0b611ad8d73d5bd6fc7b61e3",
    "tests/test_gate.py":"e2574fa41182a60e08f4e00f913e8278bb682ee0aa1ba170f83b752b21a321cf",
}
FORBIDDEN = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9","a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a2850eb7ae417347029945","1f63a926e7cb3d70c21635b74ee96f8847aefbf9"
)
TOKENS = (b"o"+b"rx", b"/"+"users/".encode(), b"/"+"home/".encode())


def git(*args):
    return subprocess.check_output(["git",*args],cwd=REPO)


def hygiene(raw):
    assert not any(needle in raw.lower() for needle in TOKENS)


def custody():
    assert git("rev-parse","--is-shallow-repository").strip()==b"false"
    ancestry = git("rev-list","HEAD").decode().splitlines()
    assert BASE in ancestry
    for commit in FORBIDDEN:
        probe = subprocess.run(["git","cat-file","-e",commit+"^{commit}"],cwd=REPO,
                               stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,check=False)
        assert probe.returncode in (0,1,128)
        assert commit not in ancestry
    changes = git("diff","--name-only",BASE,"HEAD").decode().splitlines()
    assert changes and all(x.startswith((LANE+"/",MIRROR+"/")) for x in changes)
    descendants = git("rev-list","--reverse",BASE+"..HEAD").decode().splitlines()
    if FREEZE in ancestry:
        assert descendants[0]==FREEZE and git("rev-parse",FREEZE+"^").decode().strip()==BASE
        task0 = git("diff","--name-only",BASE,FREEZE).decode().splitlines()
        assert set(task0)=={folder+"/"+name for folder in (LANE,MIRROR) for name in FROZEN}
    else:
        assert len(descendants)==1 and git("rev-parse","HEAD^").decode().strip()==BASE

    def digests(folder):
        directory = REPO/folder
        paths = sorted(directory.rglob("*"))
        assert not any(p.name=="__pycache__" or p.suffix==".pyc" for p in paths)
        files = {}
        for p in paths:
            if p.is_file():
                raw = p.read_bytes()
                hygiene(raw)
                rel = str(p.relative_to(directory))
                assert raw==git("show","HEAD:"+folder+"/"+rel)
                files[rel] = sha256(raw).hexdigest()
        tracked = set(git("ls-tree","-r","--name-only","HEAD","--",folder).decode().splitlines())
        assert tracked=={folder+"/"+rel for rel in files}
        assert all(files.get(name)==digest for name,digest in FROZEN.items())
        return files

    primary,mirror = (digests(folder) for folder in (LANE,MIRROR))
    assert primary==mirror
    return len(primary)


def figures():
    pdfs = sorted((HERE/"figures").glob("*.pdf"))
    assert len(pdfs)==3
    for path in pdfs:
        fonts = subprocess.check_output(["pdffonts",path],text=True).splitlines()[2:]
        assert fonts and all(re.match(r"(?:[A-Z]{6}\+)?Arial\S*\s",font) for font in fonts)
        assert all("yes" in font.split() for font in fonts)
        hygiene(subprocess.check_output(["pdftotext",path,"-"]))
        with Image.open(path.with_suffix(".png")) as png:
            assert all(abs(dpi-300)<.01 for dpi in png.info["dpi"])
    return len(pdfs)


def verify_evidence():
    target = REPO/TARGET
    observed = level5(target)
    assert observed==load(HERE,"level5") and (observed["rejected"],observed["survived"])==(6,12)
    for row in observed["rows"]:
        if row["id"] in {"L01","L04","L07","L10"}:
            assert row["survived"] and row["existing_field"]
    for kind in ("core","supplement"):
        packet = load(HERE,"spark_"+kind)
        assert validate(packet["transport"].encode(),kind)==packet
    live = load(HERE,"live_pins")
    assert (live["verified"],live["declaration_digests_matching"],live["declaration_count"])==(7,12,320)
    assert live["vbm_writes_performed"]==live["sorry_count"]==live["axiom_count"]==0
    assert all(not r["custom_axioms"] for r in live["rows"])
    assert counterfactuals()==load(HERE,"counterfactuals")
    assert lean_check(target/"lean/Wave53HardeningB4.lean")==load(HERE,"target_lean")
    audit = lean_check(HERE/"lean/Wave53XHardeningB4Audit.lean",mutations=True)
    assert audit==load(HERE,"audit_lean")
    assert audit["theorems"]==audit["semantic_mutations_killed"]>=20
    verdict = classify(load(HERE,"evidence"))
    assert verdict=="REFUTED"
    return verdict,audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check",action="store_true",required=True)
    parser.parse_args()
    files = custody()
    charts = figures()
    result,audit = verify_evidence()
    print(f"Wave 53 Track 1A replay PASSED | verdict={result} | Level-5=6 rejected / 12 accepted "
          f"| Lean={audit['theorems']}/{audit['semantic_mutations_killed']} mutations killed, axioms=[] "
          f"| figures={charts} | mirror={files}+{files}")


if __name__=="__main__":
    main()
