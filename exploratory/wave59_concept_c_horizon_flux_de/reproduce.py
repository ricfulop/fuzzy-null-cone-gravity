"""Rebuild the numerical records offline and verify the frozen verdict."""
import argparse
import os
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

# Set thread controls before importing the numerical stack.
for variable in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

from custody import custody
from experiment import ROOT, execute, load
from figures.make import generate
from lean_verify import run as lean
from verdict import classify

RECORDS = ("likelihood.json","perturbations.json","counterfactuals.json","evidence.json",
           "growth.csv","isw.csv")


def pin_count():
    pin = load(ROOT/"results/pins.json")
    expected = load(ROOT/"inputs/pins.json")
    if pin["gets"] != len(expected) or len(pin["records"]) != len(expected) or pin["vbm_writes"] != 0:
        raise ValueError("invalid archived request counts")
    count = 0
    for row, record in zip(expected,pin["records"],strict=True):
        if (row["head_sha"] == record["frozen_head"]
                and row["declarations_sha256"] == record["frozen_digest"] == record["signature_digest"]
                and row["declaration_count"] == record["count"]
                and row["theorem_count"] == record["theorem_count"]
                and record["http_status"] == 200 and record["sorries"] == record["axioms"] == 0
                and record["verified"] is True):
            count += 1
    if count != pin["verified"] or count < 4:
        raise ValueError("archived signature verification failed")
    return pin


def audit_figures():
    for base in ("growth","isw"):
        folder = ROOT/"figures"
        pdf = folder/(base+".pdf")
        font_report = subprocess.check_output(["pdffonts",pdf],text=True)
        fonts = [line.split() for line in font_report.splitlines()[2:]]
        if not fonts or any("Arial" not in row[0] or row[-5] != "yes" for row in fonts):
            raise ValueError(font_report)
        image_report = subprocess.check_output(["pdfimages","-list",pdf],text=True)
        if image_report.splitlines()[2:]:
            raise ValueError(image_report)
        png = (folder/(base+".png")).read_bytes()
        dims = struct.unpack(">II",png[16:24])
        at = png.index(b"pHYs") + 4
        dx,dy,unit = struct.unpack(">IIB",png[at:at+9])
        if dims != (1950,1175) or (dx,dy,unit) != (11811,11811,1):
            raise ValueError("unexpected print resolution or dimensions")
    return 2


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check",action="store_true",required=True)
    cli.parse_args()
    lineage = custody(ROOT)
    print(" ".join(f"{key}={value}" for key,value in lineage.items()),flush=True)
    stored = ROOT/"results"
    formal = lean()
    if formal != load(stored/"lean.json"):
        raise ValueError("formal replay mismatch")
    with TemporaryDirectory(prefix="wave59-replay-") as tmp:
        target = Path(tmp)
        evidence = execute(target,formal,pin_count(),audit_figures())
        for name in RECORDS:
            if (target/name).read_bytes() != (stored/name).read_bytes():
                raise ValueError("numerical replay mismatch for "+name)
        generate(ROOT,target,target,vector_only=True)
        for name in ("growth.svg","isw.svg"):
            if (target/name).read_bytes() != (ROOT/"figures"/name).read_bytes():
                raise ValueError("figure source replay mismatch for "+name)
    result = classify(evidence,load(ROOT/"design_gate.json"))
    if result != (stored/"verdict.txt").read_text().strip():
        raise ValueError("verdict mismatch")
    print(result)
    print(f"{len(RECORDS)} byte-identical records, {formal['theorems']} kernel checks, "
          f"{formal['mutations_killed']} Lean mutations, {evidence['integrity']['live_pins']} archived HTTPS pins")


if __name__ == "__main__":
    main()
