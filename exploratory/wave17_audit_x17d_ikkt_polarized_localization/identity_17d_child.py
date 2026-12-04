"""X17D Probe 3 (17D side): finite-difference test of d log Z_SU / d Omega = (3 Omega / 32) <Tr phi^2>
on an UNMODIFIED COPY of Track 17D's code (extracted by mutation_probe.extract, read-only).

Usage: python3 -I identity_17d_child.py <copy_dir> <out_json>
Uses 17D's own `sector` (Gauss-Legendre order 16 and adaptive cubature) at Omega + j*delta,
j in {-2,-1,0,1,2}, delta = 1e-3, four-point central stencil. Only the copy directory is put on sys.path.
"""
import json
import sys
from math import inf, log

copy_dir, out_path = sys.argv[1], sys.argv[2]
sys.path.insert(0, copy_dir)

import localization as L  # noqa: E402  (17D copy)

DELTA = 1e-3
rows = []
for n in (3, 4):
    for omega in L.OMEGAS:
        vals = {}
        for j in (-2, -1, 0, 1, 2):
            om = omega + j * DELTA
            tot = {"gauss": [0.0, 0.0], "adaptive": [0.0, 0.0]}
            for sizes in L.partitions(n):
                row = L.sector(sizes, om, inf)
                for name in tot:
                    tot[name][0] += row["methods"][name]["Z"]
                    tot[name][1] += row["methods"][name]["numerator"]
            vals[j] = tot
        for name in ("gauss", "adaptive"):
            lz = {j: log(vals[j][name][0]) for j in vals}
            fd = (8 * (lz[1] - lz[-1]) - (lz[2] - lz[-2])) / (12 * DELTA)
            tr = vals[0][name][1] / vals[0][name][0]
            rhs = 3 * omega / 32 * tr
            rows.append({"N": n, "omega": omega, "rule": name, "dlogZ_dOmega_fd": fd,
                         "rhs_3Om_over_32_trphi2": rhs, "trphi2_SU": tr,
                         "rel_diff": abs(fd - rhs) / abs(rhs)})
        print(json.dumps(rows[-2:]), flush=True)
with open(out_path, "w") as fh:
    json.dump({"delta": DELTA, "stencil": "4-point central", "rows": rows}, fh, indent=1, allow_nan=False)
