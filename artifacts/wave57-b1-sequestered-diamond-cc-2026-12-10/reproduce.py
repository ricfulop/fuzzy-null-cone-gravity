"""Verify the frozen scope, data custody and scientific replay offline."""
import argparse
import gzip
from hashlib import sha256
import math
import os
from pathlib import Path
import re
import subprocess

for variable in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

from assemble import assemble
from verdict import classify, load, ROOT

LANE = "exploratory/wave57_b1_sequestered_diamond_cc"
MIRROR = "artifacts/wave57-b1-sequestered-diamond-cc-2026-12-10"
TASK0 = "860fef969442ec15ee01c506969aaadf2879b7d3"
FROZEN = {
    # Hashes anchored to the six-file freeze.
    "design_gate.json": "cc90bfdd30d91a5799b34537d0a1aadaef8d60a79561a20244f06577cfd275ad",
    "verdict.py": "bbff342483470a6d5ddb3b05fb1efcad368841d4da3011effa1395373d3882b9",
    "tests/test_gate.py": "af9c7837f26cf3f196f774941f1be886a57e3ab5c5b4b3ac88ef6598f305c7e2",
}


def git(repo, *args):
    return subprocess.check_output(["git", *args], cwd=repo)


def tree(repo, rev, folder):
    entries = git(repo, "ls-tree", "-rz", rev, "--", folder).split(b"\0")
    result = {}
    for entry in filter(None,entries):
        m, path = entry.split(b"\t",1)
        mode, obj, hexid = m.split()
        assert mode == b"100644" and obj == b"blob"
        result[path.decode().removeprefix(folder+"/")] = hexid.decode()
    return result


def reachable(repo, rev, ancestors):
    exists = subprocess.run(["git","cat-file","-e",rev+"^{commit}"], cwd=repo,
                            capture_output=True).returncode == 0
    if not exists:
        assert git(repo,"rev-parse","--is-shallow-repository").strip() == b"false"
        assert rev.encode() not in ancestors
    return rev.encode() in ancestors


def scan_tree(folder):
    banned = (bytes((111,114,120)), b"/"+b"Users/", b"/"+b"home/", b"/"+b"private/var/")
    out = {}
    for file in folder.rglob("*"):
        assert not file.is_symlink()
        rel = file.relative_to(folder).as_posix()
        assert "__pycache__" not in rel and not rel.endswith(".pyc")
        if file.is_file():
            raw = file.read_bytes()
            assert not any(word in raw or word in rel.encode() for word in banned), rel
            if file.suffix == ".gz":
                assert not any(word in gzip.decompress(raw) for word in banned), rel
            out[rel] = sha256(raw).hexdigest()
    return out


def custody():
    design = load(ROOT/"design_gate.json")
    repo = Path(git(ROOT,"rev-parse","--show-toplevel").decode().strip())
    assert ROOT.relative_to(repo).as_posix() in (LANE,MIRROR)
    head = git(repo,"rev-parse","HEAD").decode().strip()
    ancestors = set(git(repo,"rev-list",head).splitlines())
    base = design["baseline"]
    assert reachable(repo,base,ancestors)
    for rev in design["forbidden_ancestors"]:
        assert not reachable(repo,rev,ancestors)
    has_freeze = reachable(repo,TASK0,ancestors)
    if has_freeze:
        assert git(repo,"rev-list","--parents","-n","1",TASK0).decode().split() == [TASK0,base]
        changes = set(git(repo,"diff-tree","--no-commit-id","--name-only","-r",TASK0).decode().splitlines())
        assert changes == {d+"/"+p for d in (LANE,MIRROR) for p in FROZEN}
    relevant = git(repo,"rev-list","--full-history",base+".."+head,"--",LANE,MIRROR)
    sha = lambda data: sha256(data).hexdigest()
    assert relevant.strip()
    for rev in relevant.decode().splitlines():
        blobs = tree(repo,rev,LANE)
        assert blobs and blobs == tree(repo,rev,MIRROR)
        for rel, expected in FROZEN.items():
            assert sha(git(repo,"cat-file","blob",blobs[rel])) == expected
    working = scan_tree(repo/LANE)
    assert working == scan_tree(repo/MIRROR)
    for folder in (LANE,MIRROR):
        blobs = tree(repo,head,folder)
        assert set(working) == set(blobs)
        for rel, value in working.items():
            assert sha(git(repo,"cat-file","blob",blobs[rel])) == value, rel
    assert all(working[p] == digest for p,digest in FROZEN.items())
    print(f"custody PASS: {len(working)} files each, four forbidden ancestors absent, freeze reachable={has_freeze}")


def inputs():
    directory = ROOT/"inputs"
    metadata = load(directory/"provenance.json")["inputs"]
    assert set(metadata) == {p.relative_to(directory).as_posix() for p in directory.rglob("*")
                             if p.is_file() and p.name != "provenance.json"}
    for rel, row in metadata.items():
        raw = (directory/rel).read_bytes()
        assert sha256(raw).hexdigest() == row["sha256"]
        if rel.endswith(".gz"):
            assert sha256(gzip.decompress(raw)).hexdigest() == row["source_sha256"]
    release = directory/"cpl"
    for line in (release/"release-index.txt").read_text().splitlines():
        digest, rel = line.split()
        key = rel.split("desi-bao-all_")[1].split("_")[0]
        file = release/(key+"."+rel.rsplit(".",1)[1])
        assert sha256(file.read_bytes()).hexdigest() == digest
    print(f"input provenance PASS: {len(metadata)} pinned input files")


def compare(a,b):
    if isinstance(a,dict):
        assert set(a) == set(b)
        for key in a:
            try:
                compare(a[key],b[key])
            except AssertionError as exc:
                raise AssertionError(key) from exc
    elif isinstance(a,(tuple,list)):
        assert len(a) == len(b)
        for x,y in zip(a,b):
            compare(x,y)
    elif isinstance(a,float):
        assert math.isclose(a,b,abs_tol=3e-6,rel_tol=8e-5), (a,b)
    else:
        assert a == b, (a,b)


def replay():
    import cosmology
    import physics
    import spectrum
    import lean_verify
    for module, name in ((physics,"s1"), (spectrum,"s2"), (cosmology,"s3"), (lean_verify,"lean")):
        compare(module.run(), load(ROOT/"results"/(name+".json")))
        print(f"{name} replay PASS",flush=True)
    pins = load(ROOT/"results/pins.json")
    frozen = load(ROOT/"inputs/pins.json")
    for got, expected in zip(pins["records"],frozen,strict=True):
        assert got["http_status"] == 200 and expected["declarations_sha256"] == got["signature_digest"]
        assert expected["declaration_count"] == got["count"] and expected["theorem_count"] == got["theorem_count"]
        assert got["axioms"] == got["sorries"] == 0 and got["verified"]
        assert re.fullmatch("[a-f0-9]{40}",got["live_head"])
    assert pins["gets"] == pins["verified"] == len(frozen) and pins["vbm_writes"] == 0
    assert assemble() == load(ROOT/"results/evidence.json")
    verdict = classify(assemble())
    assert verdict == "BOUNDARY1_PARTIALLY_RESOLVED"
    print(f"cached HTTPS pins PASS ({pins['verified']}); {verdict}")


def figures():
    from PIL import Image
    pdfs = sorted((ROOT/"figures").glob("*.pdf"))
    assert len(pdfs) == 3
    for file in pdfs:
        fonts = subprocess.check_output(["pdffonts",file],text=True).splitlines()[2:]
        assert fonts and all("Arial" in row and "TrueType" in row for row in fonts)
        assert len(subprocess.check_output(["pdfimages","-list",file],text=True).splitlines()) == 2
        svg = file.with_suffix(".svg").read_text()
        assert "Arial" in svg and "<image" not in svg
        with Image.open(file.with_suffix(".png")) as image:
            assert image.size == (1710,990)
            assert all(abs(x-300)<.01 for x in image.info["dpi"])
    print("figures PASS: 3 Arial-only vector PDFs and SVGs, 0 PDF raster images, 3 previews at 300 dpi")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true",required=True)
    parser.parse_args()
    custody()
    inputs()
    replay()
    figures()


if __name__ == "__main__":
    main()
