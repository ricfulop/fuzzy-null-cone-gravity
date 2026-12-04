"""Generate the audit certificate. Optional argument: regenerated Track 21C archive."""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

for key, limit in {
    "OMP_NUM_THREADS":"2", "OPENBLAS_NUM_THREADS":"2", "MKL_NUM_THREADS":"2",
    "TORCH_NUM_THREADS":"4", "ELAN_OFFLINE":"1", "PYTHONDONTWRITEBYTECODE":"1",
}.items():
    os.environ.setdefault(key,limit)

from actions import audit_action
from audit import COS, audit


VERDICTS = {
    "recommendation":"Keep O56. The published and frozen smooth compact phase fails.",
    "P0":{"tier_A":"STOP", "tier_B":"UNDECIDED"},
    "B45":{"tier_A":"STOP", "tier_B":"UNDECIDED"},
    "C45":{"tier_A":"STOP", "tier_B":"UNDECIDED"},
    "compact_checks":{
        "absolute_quantization":"OPEN on a smooth compact lift",
        "point_fibre":"PASS locally in the Appendix B phase",
        "D3_tadpole":"OPEN on a smooth compact lift",
    },
    "observable_map":"NOT-READY",
}


def handoff_payload(results):
    return {
        "verdicts":VERDICTS,
        "formal_euler":results["geometry"]["euler"],
        "nonminimal_points":results["geometry"]["nonminimal_points"],
        "local_point_surface_c2":results["fibre"]["point_surface_c2_local"],
        "base":results["base"],
        "cosets":{k:{field:v[field] for field in (
            "smith","classes","tadpole_vertical","tadpole_remainder","formal_N_D3"
        )} for k,v in results["cosets"].items()},
        "actions":results["actions"],
        "kill_calibration":results["rate_checks"],
        "track_recheck":results.get("track_recheck"),
    }


def encode(value):
    if getattr(value,"is_Integer",False):
        return int(value)
    if getattr(value,"is_Rational",False):
        return str(value)
    raise TypeError(f"Unexpected certificate value {value!r}")


def write_json(path,value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False, default=encode)+"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path)
    args = parser.parse_args()
    results = audit()
    track = json.loads((args.archive/"tier_b.json").read_text()) if args.archive else None
    results["actions"] = {key:audit_action(key,track) for key in COS}
    path = Path(__file__).resolve().parent
    if args.archive:
        raw = subprocess.check_output([sys.executable,"-B",str(path/"track_checks.py"),str(args.archive)])
        results["track_recheck"] = json.loads(raw)
    write_json(path/"certificate.json",results)
    write_json(path/"handoff_x21c.json",handoff_payload(results))


if __name__=="__main__":
    main()
