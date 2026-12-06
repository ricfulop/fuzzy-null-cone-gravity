"""Extract only structured scientific results from operator-supplied run stdout."""
import argparse
from contextlib import nullcontext
from pathlib import Path
import sys

from reproduce import RESULTS, encode, invalid, unique
import json

RECORDS = {
    "SPARK_PROBE": "spark_probe",
    "KERNEL_RESULT": "gpu",
    "LORENTZIAN_RESULT": "lorentzian",
    "REFINEMENT_RESULT": "refinement",
    "DENSITY_RESULT": "density",
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("log", nargs="?", type=Path)
    args = parser.parse_args()
    source = args.log.open() if args.log else nullcontext(sys.stdin)
    RESULTS.mkdir(exist_ok=True)
    with source as stream:
        for line in stream:
            label, _, payload = line.partition(" ")
            if label in RECORDS:
                value = json.loads(payload, object_pairs_hook=unique, parse_constant=invalid)
                path = RESULTS / (RECORDS[label] + ".json")
                path.write_text(encode(value))
                print(f"Saved {path.name}", flush=True)


if __name__ == "__main__":
    main()
