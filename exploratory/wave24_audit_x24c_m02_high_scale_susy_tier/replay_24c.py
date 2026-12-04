"""Hygiene replay of Track 24C (probe 7).  24C's code is run only inside a scratch archive given on
the command line; nothing from it is imported here.  Records counts to inputs/replay_24c.json.

    python3 replay_24c.py <empty scratch dir>
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import dump_json  # noqa: E402

T24C = "a52a69b8a7e3fded14c5124961e6089502ddfe5e"
FOLDER = "exploratory/wave24_track24c_m02_high_scale_susy_tier"
LEAN = "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
PDFFONTS = "/opt/homebrew/bin/pdffonts"


def main(scratch: Path) -> None:
    scratch.mkdir(parents=True, exist_ok=True)
    if not (scratch / FOLDER).exists():
        arc = subprocess.run(["git", "archive", T24C, "--", FOLDER], cwd=HERE, check=True, capture_output=True).stdout
        subprocess.run(["tar", "-x", "-C", str(scratch)], input=arc, check=True)
    d = scratch / FOLDER
    env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2",
               TORCH_NUM_THREADS="4", ELAN_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1")
    files = sorted(str(p.relative_to(d)) for p in d.rglob("*") if p.is_file())
    t0 = time.time()
    pt = subprocess.run([sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"],
                        cwd=d, env=env, capture_output=True, text=True)
    wall = time.time() - t0
    tail = pt.stdout.strip().splitlines()[-1] if pt.stdout.strip() else ""
    counts = {k: int(v) for v, k in re.findall(r"(\d+) (passed|failed|skipped|warnings?|errors?)", tail)}
    ln = subprocess.run([LEAN, "Certificates.lean"], cwd=d, env=env, capture_output=True, text=True)
    lean_src = (d / "Certificates.lean").read_text()
    theorems = len(re.findall(r"^theorem ", lean_src, flags=re.M))
    handoff = json.loads((d / "wave24_handoff.json").read_text())

    def leaves(o):
        if isinstance(o, dict):
            return sum(leaves(v) for v in o.values()) or 1
        if isinstance(o, list):
            return sum(leaves(v) for v in o) or 1
        return 1
    fonts = subprocess.run([PDFFONTS, str(d / "figures" / "m02_diagnostics.pdf")], capture_output=True, text=True)
    font_names = sorted({ln_.split()[0].split("+")[-1] for ln_ in fonts.stdout.splitlines()[2:] if ln_.strip()})
    out = {"commit": T24C, "n_files": len(files), "files": files,
           "pdf_files": [f for f in files if f.lower().endswith(".pdf")],
           "pytest_returncode": pt.returncode, "pytest_summary": tail, "pytest_counts": counts,
           "pytest_wall_s": round(wall, 1),
           "pytest_mutation_lines": [l for l in pt.stdout.splitlines() if "mutation" in l.lower()][:5],
           "lean_returncode": ln.returncode, "lean_output": (ln.stdout + ln.stderr).strip()[:2000],
           "lean_theorems": theorems, "lean_sorry": lean_src.count("sorry"),
           "lean_native_decide": lean_src.count("native_decide"),
           "handoff_leaf_count": leaves(handoff), "figure_fonts": font_names}
    dump_json(out, HERE / "inputs" / "replay_24c.json")
    print(json.dumps({k: v for k, v in out.items() if k != "files"}, indent=1))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
