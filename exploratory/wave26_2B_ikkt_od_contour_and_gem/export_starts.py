"""Extract pinned real-contour starts. The archived chains store endpoint fields."""
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess

import numpy as np

AUDIT = "exploratory/wave24_audit_x24i_ikkt_unpolarized_reweighting_preflight/chains"
SU5 = "exploratory/wave26_2_ikkt_spark_gb10_llr_lorentzian/p12_checkpoints"
SOURCES = {
    3: [("309b2bb4", f"{AUDIT}/su3_hmc_{side}_c000.npz", "state") for side in ("plus", "minus")],
    4: [("309b2bb4", f"{AUDIT}/su4_hmc_{side}_c000.npz", "state") for side in ("spread", "commuting")],
    5: [(rev, f"{SU5}/{side}_2.npz", "final_position")
        for rev, side in [("93fac2a6", "spread"), ("93fac2a6", "near-commuting")]],
}


def main():
    starts = {}
    for n, configs in SOURCES.items():
        starts[n] = []
        for commit, path, key in configs:
            source = subprocess.check_output(["git", "show", f"{commit}:{path}"])
            with np.load(BytesIO(source), allow_pickle=False) as archive:
                coords = archive[key].reshape(10, n*n-1)
            starts[n].append(dict(commit=commit, path=path, key=key,
                                  source_sha256=sha256(source).hexdigest(), coords=coords.tolist()))
    Path("starts.json").write_text(json.dumps(starts, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
