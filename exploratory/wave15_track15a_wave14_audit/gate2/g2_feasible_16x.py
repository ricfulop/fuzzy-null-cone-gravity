"""Exact rational primal point for Gate 2's system on its own next refinement level (16x masses, all J <= 192).

Mass refinement is not monotone for feasibility (each cap scales with its Voronoi
width), so the 1x/4x/8x points do not imply 16x.  This runs the same exact
certification as g2_probes.py on the 16x grid with Gate 2's spin rule and
writes gate2_exact_feasible_16x.json.
"""

import json
import time
from pathlib import Path

import g2_exact_feasible as X

t0 = time.time()
r = X.certify(16, None, prule="gate2", verbose=True)
r["seconds"] = round(time.time() - t0, 1)
Path(__file__).with_name("gate2_exact_feasible_16x.json").write_text(json.dumps(r, indent=2, allow_nan=False, default=str) + "\n")
print({k: r.get(k) for k in ("ok", "reason", "equalities_exact", "scalars_in_caps", "blocks_psd_and_capped", "max_spin",
                             "free_wilson_values", "basic_cap_fraction_min", "seconds")})
