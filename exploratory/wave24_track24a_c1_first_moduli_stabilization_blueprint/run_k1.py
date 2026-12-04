"""Run the DKMMR reproductions and write results/k1_<example>.json (strict JSON)."""
import json
import sys
import time
from pathlib import Path

import numpy as np

import kklt_k1

OUT = Path(__file__).resolve().parent / "results"


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "volcheck":
        (OUT / "k1_volume_check.json").write_text(json.dumps(clean(kklt_k1.volume_check()), indent=1,
                                                             allow_nan=False) + "\n")
        print("volume check written")
        sys.exit(0)
    if len(sys.argv) > 1 and sys.argv[1] == "chirality":
        t0 = time.process_time()
        res = {ex: kklt_k1.chirality_tension(ex) for ex in ("7-51-13590", "5-113-4627-main")}
        res["cpu_seconds"] = round(time.process_time() - t0, 1)
        (OUT / "k1_chirality_tension.json").write_text(json.dumps(clean(res), indent=1, allow_nan=False) + "\n")
        print("chirality tension written", res["cpu_seconds"])
        sys.exit(0)
    example = sys.argv[1] if len(sys.argv) > 1 else kklt_k1.EX
    npat = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    t0 = time.process_time()
    r = kklt_k1.run(example, n_sign_patterns=npat)
    r["cpu_seconds"] = round(time.process_time() - t0, 1)
    OUT.mkdir(exist_ok=True)
    (OUT / f"k1_{example}.json").write_text(json.dumps(clean(r), indent=1, allow_nan=False) + "\n")
    print(example, "cpu", r["cpu_seconds"])
