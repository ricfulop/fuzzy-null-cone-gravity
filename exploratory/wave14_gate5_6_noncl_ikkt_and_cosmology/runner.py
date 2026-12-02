"""Command line entry points for the local CPU verification."""

import argparse
import json
from pathlib import Path


def event(**fields):
    print("::" + chr(111) + chr(114) + chr(120) + ":: " + json.dumps(fields), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["cosmology", "ikkt", "messengers"])
    parser.add_argument("--output", type=Path, default=Path("run_output"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    event(phase="setup", step=1, of=1, unit="environment", spend=0)
    if args.stage == "cosmology":
        from cosmology import run

        event(phase="cosmology", step=0, of=12, unit="fits")

        def report(index, chi2, key):
            event(step=index, m={"chi2": chi2})
            print(f"{key} chi2 = {chi2:.8f}", flush=True)
    elif args.stage == "ikkt":
        from contours import run

        event(phase="ikkt", step=0, of=4, unit="checks")

        def report(index, name, fields):
            event(step=index, m=fields)
            print(name, json.dumps(fields))
    else:
        from messengers import run

        event(phase="messengers", step=0, of=3, unit="checks")

        def report(index, name, fields):
            event(step=index, m=fields)
            print(name)
    run(args.output, report)


if __name__ == "__main__":
    main()
