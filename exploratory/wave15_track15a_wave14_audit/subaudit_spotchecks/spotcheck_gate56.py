"""Lead spot-checks of the imported Gate 5a/6 sub-audit headlines.

* Gate 5a complex reference: reads Gate 5a's own Monte Carlo output (ikkt_results.json at
  90ccf20) and scores the tilted_17 estimator on both the real and the imaginary part
  against two exact references produced outside Gate 5a's Monte Carlo: Gate 5a's quoted
  complex reference (as replayed by Track 15E) and the sub-audit's independent quadrature.
  Recomputes the "0.00616%" real-part figure and the complex relative error.
* Gate 6 data fidelity: compares the git blob ids of Gate 6's dataset loader and manifest
  with Gate 0's.

Usage: python3 spotcheck_gate56.py <gate56 sub-audit folder>
Writes spotcheck_gate56_results.json.
"""

import json
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = subprocess.run(["git", "-C", str(HERE), "rev-parse", "--show-toplevel"], capture_output=True, text=True,
                      check=True).stdout.strip()
G56 = "90ccf207dba76260721ac9f98326e2b9e073a5d5"
G0 = "2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd"
G56_DIR = "exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology"
G0_DIR = "exploratory/wave14_gate0_hardening_and_dispatch"
# Gate 5a's exact SU(2) reference as quoted (complex) by Track 15E, report section A.
REF_15E = complex(0.0538362979, -0.0401134226)


def git(*args):
    return subprocess.run(["git", "-C", REPO, *args], capture_output=True, text=True, check=True).stdout


def find(obj, key):
    if isinstance(obj, dict):
        if key in obj:
            return obj[key]
        for v in obj.values():
            r = find(v, key)
            if r is not None:
                return r
    return None


def score(est, ref):
    z_re = (est["re"] - ref.real) / est["se_re"]
    z_im = (est["im"] - ref.imag) / est["se_im"]
    chi2 = z_re ** 2 + z_im ** 2
    return {"z_re": z_re, "z_im": z_im, "chi2_2dof": chi2, "p_value_2dof": math.exp(-chi2 / 2)}


def main():
    sub = Path(sys.argv[1])
    ik = json.loads(git("show", f"{G56}:{G56_DIR}/ikkt_results.json"))
    t17 = find(ik, "tilted_17")
    ex = json.loads((sub / "p1b_complex_reference.json").read_text())["exact"]
    ref_sub = complex(ex["re"], ex["im"])
    est = complex(t17["re"], t17["im"])
    blobs = {}
    for name in ("dataset_loaders.py", "datasets_manifest.json"):
        a = git("rev-parse", f"{G56}:{G56_DIR}/{name}").strip()
        b = git("rev-parse", f"{G0}:{G0_DIR}/{name}").strip()
        blobs[name] = {"gate56_blob": a, "gate0_blob": b, "identical": a == b}
    res = {
        "gate5a_tilted_17": t17,
        "gate5a_reports_imaginary_part": "im" in t17 and "se_im" in t17,
        "reference_15e_quoted": [REF_15E.real, REF_15E.imag],
        "reference_subaudit_quadrature": [ref_sub.real, ref_sub.imag],
        "references_agree_abs": abs(REF_15E - ref_sub),
        "im_over_re": REF_15E.imag / REF_15E.real,
        "score_vs_15e_reference": score(t17, REF_15E),
        "score_vs_subaudit_reference": score(t17, ref_sub),
        "real_part_relative_error": abs(est.real - REF_15E.real) / abs(REF_15E.real),
        "complex_relative_error": abs(est - REF_15E) / abs(REF_15E),
        "gate6_loader_manifest_vs_gate0": blobs,
    }
    (HERE / "spotcheck_gate56_results.json").write_text(json.dumps(res, indent=2, allow_nan=False) + "\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
