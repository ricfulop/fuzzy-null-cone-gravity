"""Verify the pinned Track 24L snapshot without importing its implementation."""
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import struct
import subprocess

ROOT=Path(__file__).resolve().parent
TRACK="exploratory/wave24_track24l_iia_cfi_metric_flux_ads_c1_pilot"
ARCHIVE=ROOT/".replay"/TRACK
OLD="32fd56f2612167506efc622fb2cdf76da53c1f23"
NEW="3790efd3aa589170fced67be44b3997e3e568d6a"


def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT)


def figures():
    result={}
    for name in ("fig_control","fig_spectrum"):
        pdf,png=[ARCHIVE/(name+suffix) for suffix in (".pdf",".png")]
        fonts=subprocess.check_output(["/opt/homebrew/bin/pdffonts",pdf],text=True)
        data=png.read_bytes()
        # PNG chunk type pHYs is followed by two pixels-per-meter integers and the unit byte.
        off=data.index(b"pHYs")+4
        x,y,unit=struct.unpack(">IIB",data[off:off+9])
        assert unit==1 and x==y
        faces=[re.sub(r"^[A-Z]{6}\+","",line.split()[0]) for line in fonts.splitlines()[2:]]
        result[name]={"fonts":faces,"pixels_per_meter":x,
                      "pdf_sha256":sha256(pdf.read_bytes()).hexdigest(),
                      "png_sha256":sha256(data).hexdigest()}
    return result


def main():
    gate=f"{TRACK}/design_gate.json"
    gate_files=[Path(x).name for x in git("show","--format=","--name-only",OLD).decode().splitlines() if x]
    old=git("show",f"{OLD}:{gate}")
    new=git("show",f"{NEW}:{gate}")
    outputs={"minimum.json","control.json","results.json","spectrum.json","wave24_handoff.json"}
    early=[name for name in gate_files if name in outputs]
    quarantine={commit:subprocess.run(["git","merge-base","--is-ancestor",commit,"HEAD"],
                                     cwd=ROOT).returncode
                for commit in ("c3c4dca","a0a5f68","417c8be")}
    with (ROOT/"sources.tsv").open() as file:
        refs=[r["id"] for r in csv.DictReader(file,delimiter="\t")]
    result={"gate_files":gate_files,"gate_unchanged":old==new,"gate_sha256":sha256(old).hexdigest(),
            "source_results_at_gate":early,"quarantine_checks":quarantine,
            "figures":figures(),"verified_arxiv_ids":refs}
    (ROOT/"archive_checks.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
