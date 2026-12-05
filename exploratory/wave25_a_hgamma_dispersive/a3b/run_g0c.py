"""A3b G0c entry point: writes results/a3b_g0c.json (exact arithmetic, about 1-2 CPU-min, 1 thread)."""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))

import contact_basis as CB  # noqa: E402

if __name__ == "__main__":
    data = CB.build(n_points=8)
    with open(os.path.join(HERE, "results", "a3b_g0c.json"), "w") as f:
        json.dump(data, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(json.dumps({k: v for k, v in data.items() if k != "sectors"}, indent=2, sort_keys=True))
