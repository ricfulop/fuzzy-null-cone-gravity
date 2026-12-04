# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = [
#   "camb==2.0.5", "scipy==1.18.1", "h5py==3.16.0", "matplotlib==3.11.2",
#   "numpy==2.5.5", "pytest==9.2.0",
# ]
# ///
"""Rebuild the evidence with one local scientific process at a time."""
import argparse
import os
from pathlib import Path
import runpy
import sys
from time import sleep

ENV = {"OMP_NUM_THREADS":"2", "OPENBLAS_NUM_THREADS":"2", "MKL_NUM_THREADS":"2",
       "TORCH_NUM_THREADS":"4", "ELAN_OFFLINE":"1", "PYTHONDONTWRITEBYTECODE":"1"}

# Python -I omits the script directory. Add only this trusted source directory.
sys.path.insert(0,str(Path(__file__).resolve().parent))
sys.dont_write_bytecode = True
for key,value in ENV.items():
    os.environ[key] = value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step",nargs="?",default="all",
                        choices=["all","cosmo","freezing_refine","validation","echoes","verify_lean","deliver"])
    args = parser.parse_args()
    steps = ["cosmo","freezing_refine","validation","echoes","verify_lean","deliver"] if args.step == "all" else [args.step]
    for step in steps:
        sys.argv = [step]
        runpy.run_module(step,run_name="__main__")


if __name__ == "__main__":
    if not sys.flags.isolated:
        os.execv(sys.executable,[sys.executable,"-I",__file__,*sys.argv[1:]])
    if len(sys.argv)==1 or sys.argv[1] in ("all","cosmo"):
        while os.getloadavg()[0] > 24:
            print("Waiting for one-minute CPU load to fall to 24",flush=True)
            sleep(30)
    main()
