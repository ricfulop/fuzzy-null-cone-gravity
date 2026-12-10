"""Verify the Wave 51 evidence, figures, byte-identical mirror and frozen decision."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0,str(HERE))

from PIL import Image

from custody import GATE,LANE,live_replay
from report_numbers import run as audit_numbers
from summarize import evaluate,load

MIRROR="artifacts/wave51-audit-x-horizon-page-5pt-2026-12-09"
BANNED="".join(chr(x) for x in (111,114,120)).encode()


def digest_tree(root):
    return {str(path.relative_to(root)):sha256(path.read_bytes()).hexdigest()
            for path in sorted(root.rglob("*")) if path.is_file() and path.name!="integrity.json"}


def figures():
    for stem in ("regge_transfer","elastic_projections"):
        info=subprocess.check_output(["pdffonts",str(HERE/"figures"/f"{stem}.pdf")],text=True)
        names=[line.split()[0] for line in info.splitlines()[2:] if line.strip()]
        assert names and all(n.split("+")[-1]=="ArialMT" for n in names), info
        images=subprocess.check_output(["pdfimages","-list",str(HERE/"figures"/f"{stem}.pdf")],text=True)
        assert not images.splitlines()[2:], f"Raster in {stem}.pdf"
        with Image.open(HERE/"figures"/f"{stem}.png") as image:
            assert all(abs(x-300)<.01 for x in image.info["dpi"]), stem


def verify(repo,original_log=None):
    files=digest_tree(HERE)
    assert files==json.loads((HERE/"integrity.json").read_text()),"Lane hash manifest mismatch"
    assert all(BANNED not in (HERE/p).read_bytes() for p in files.keys()|{"integrity.json"}),"Banned byte sequence"
    paths=(repo/LANE,repo/MIRROR)
    for path in paths:
        assert path.is_dir(),path
        assert digest_tree(path)==files and (path/"integrity.json").read_bytes()==(HERE/"integrity.json").read_bytes(),path
    assert audit_numbers(repo)==load(HERE,"report_numbers"),"Printed-number comparison drifted"
    if original_log is not None:
        assert live_replay(repo,original_log)==load(HERE,"w50_replay"),"Wave 50 isolated replay drifted"
    figures()
    decision=evaluate(HERE,repo,live_lean=True)
    assert decision==load(HERE,"audit_verdict"),"Frozen evidence decision drifted"
    return decision["verdict"]


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true",required=True)
    parser.add_argument("--repo",type=Path,default=HERE.parents[1])
    parser.add_argument("--original-log",type=Path)
    a=parser.parse_args()
    verdict=verify(a.repo.resolve(),a.original_log)
    print(f"{GATE['track']} {verdict}. Custody, transport, figure fonts and DPI, Lean, mirror and verdict verified.")


if __name__=="__main__":
    main()
