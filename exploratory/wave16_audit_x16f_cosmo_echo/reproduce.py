"""Run every X16F audit stage in order, one heavy process at a time.

    python reproduce.py            # all stages
    python reproduce.py echo cosmo # a subset

Inputs are hash-pinned in data_manifest.json and resolved from the shared observational cache or the
audit download directory (X16F_DOWNLOADS). The IMRPhenomXPHM templates (imr_waveforms.json) are
committed; regenerate them with the `imr` stage, which needs lalsuite.
"""
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENV = {**os.environ, "OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
       "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
BASE = ["uv", "run", "--isolated", "--no-project", "--python", "3.12", "--with", "numpy==2.5.5",
        "--with", "scipy==1.18.1"]
STAGES = {
    "imr": [["uv", "run", "--isolated", "--no-project", "--python", "3.12", "--with", "lalsuite==7.26.1",
             "--with", "numpy", "python", "-s", "imr_waveforms.py"]],
    "echo": [BASE + ["--with", "h5py==3.16.0", "python", "-s", "echo_audit.py", "replicate", "matched", "widths",
                     "ringdown", "trials"]],
    "cosmo": [BASE + ["--with", "camb==2.0.5", "python", "-s", "cosmo_fit.py", "reference", "primary"],
              BASE + ["--with", "camb==2.0.5", "python", "-s", "cosmo_grid.py", "build", "calibrate", "validate"],
              BASE + ["--with", "camb==2.0.5", "python", "-s", "cosmo_fit.py", "variants", "accuracy"],
              BASE + ["--with", "camb==2.0.5", "python", "-s", "cosmo_compressed.py"]],
    "dossier": [BASE + ["python", "-s", "dossier_check.py"]],
    "relay": [BASE + ["python", "-s", "relay_16e_delay.py"]],
    "hygiene": [BASE + ["python", "-s", "hygiene_replay.py"]],
    "lean": [[sys.executable, "-s", "lean/verify_lean.py"]],
    "figures": [BASE + ["--with", "matplotlib==3.11.2", "python", "-s", "make_figures.py"]],
    "tests": [BASE + ["--with", "pytest==9.2.0", "--with", "pillow", "pytest", "-p", "no:cacheprovider", "-W",
                      "error", "-v", "test_x16f.py"]],
}
ORDER = ("echo", "cosmo", "dossier", "relay", "hygiene", "lean", "figures", "tests")


def main(selected):
    for stage in selected:
        for cmd in STAGES[stage]:
            print("::", stage, " ".join(cmd[-4:]), flush=True)
            subprocess.run(cmd, cwd=HERE, env=ENV, check=True)


if __name__ == "__main__":
    main(sys.argv[1:] or ORDER)
