"""Rebuild inputs/planck2018_lensing_chain_extract.tsv from the official Planck 2018 chain archive.

Usage: python -I extract_planck_chain.py <dir containing base_plikHM_TTTEEE_lowl_lowE_lensing_{1..4}.txt and .paramnames> <out.tsv>
Source archive: https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/
COM_CosmoParams_base-plikHM-TTTEEE-lowl-lowE_R3.00.zip (sha256 recorded in input_manifest.json), folder
base/plikHM_TTTEEE_lowl_lowE_lensing/. Columns are weight, -lnL, then the parameters in .paramnames order;
values are written with 7 significant digits (the archive's own precision).
"""
import sys
from pathlib import Path

ROOT = "base_plikHM_TTTEEE_lowl_lowE_lensing"
KEEP = ("omegabh2", "omegach2", "theta", "H0", "omegam", "omeganuh2", "rdrag", "zdrag",
        "DM051", "DM061", "DM233", "Hubble051", "Hubble061", "Hubble233")


def main(src, out):
    src = Path(src)
    names = [ln.split()[0].rstrip("*") for ln in (src / f"{ROOT}.paramnames").read_text().splitlines() if ln.strip()]
    cols = [2 + names.index(k) for k in KEEP]
    lines = ["\t".join(("chain", "weight") + KEEP)]
    for c in (1, 2, 3, 4):
        for ln in (src / f"{ROOT}_{c}.txt").read_text().splitlines():
            tok = ln.split()
            if not tok:
                continue
            vals = [format(float(tok[0]), ".7g")] + [format(float(tok[k]), ".7g") for k in cols]
            lines.append("\t".join([str(c)] + vals))
    Path(out).write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
