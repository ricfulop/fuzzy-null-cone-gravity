"""Identify floating-point input rounding using read-only target matrix exports."""
import argparse
import io
import json
import os
import subprocess
import sys

from reproduce import THREAD_LIMITS
import custody
import numpy as np
from scipy.sparse import load_npz
from slab import K, audit_width, construct, round_plaquette_once

EXPORT = """
import io, sys
from scipy.sparse import save_npz
from slab1b import build
stream = io.BytesIO()
save_npz(stream, build(int(sys.argv[1]), 2, "stabilized")[0])
sys.stdout.buffer.write(stream.getvalue())
"""


def audit():
    records = []
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", **dict.fromkeys(THREAD_LIMITS,"1"))
    for width in (4,5):
        packed = subprocess.check_output([sys.executable,"-B","-c",EXPORT,str(width)],
                                         cwd=custody.ROOT/custody.TARGET,env=env)
        archived_order = load_npz(io.BytesIO(packed))
        _, rounded, *_ = construct(width)
        difference = (rounded-archived_order).tocoo()
        direct = round_plaquette_once(rounded)
        pattern = set((difference.col ^ difference.row) % (1<<width))
        records.append({"width":width,"differing_entries":difference.nnz,
                        "max_entry_difference":float(np.max(np.abs(difference.data),initial=0)),
                        "delta":np.unique(difference.data).tolist(),
                        "difference_in_ulp":float(np.max(np.abs(difference.data),initial=0)/np.spacing(float(K))),
                        "all_differences_are_plaquette_flips":pattern <= {3<<s for s in range(width-1)},
                        "single_rounding_differing_entries":(direct-archived_order).nnz})
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paired",action="store_true",help="Run both drivers on independently assembled width-5 blocks with single-rounded plaquettes.")
    args = parser.parse_args()
    result = audit_width(5,round_once=True) if args.paired else audit()
    print(json.dumps(result,indent=2,sort_keys=True))
