"""Reproduce serialized calculations and audit files from this folder."""
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
os.environ.update(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
                  TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
SCRIPTS = ["pillar1/rge.py", "pillar1/sm_crosscheck.py", "pillar1/proton.py", "preflight.py", "rank_architectures.py",
           "verify_lean.py", "handoff.py"]
if os.getloadavg()[0] > 16:
    raise SystemExit("One-minute load exceeds 16. Resume reproduction when shared capacity is available.")
for script in SCRIPTS:
    subprocess.run([sys.executable,script],cwd=HERE,check=True,timeout=600)
