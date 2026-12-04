"""Audit X19B: command-line smoothness certificate for one member.

usage: python run_smooth.py ROW MEMBER_JSON PRIME OUTPUT_JSON
ROW is e.g. 1,3,7,3.  Each chart result is printed as it finishes.
"""
import json
import sys
from pathlib import Path

from model import Y31
from smooth import smoothness

HERE = Path(__file__).resolve().parent


def main():
    row = tuple(int(v) for v in sys.argv[1].split(","))
    member_path = HERE / sys.argv[2]
    prime = int(sys.argv[3])
    out = HERE / sys.argv[4]
    data = json.loads(member_path.read_text())
    if "member" in data:
        data = data["member"]
    model = Y31(row)
    cert = smoothness(data, model, prime, verbose=True)
    cert["member_file"] = sys.argv[2]
    out.write_text(json.dumps(cert, indent=1, allow_nan=False) + "\n")
    print("CHARTS", cert["charts_unit"], "/", cert["charts_checked"], "DONE", flush=True)


if __name__ == "__main__":
    main()
