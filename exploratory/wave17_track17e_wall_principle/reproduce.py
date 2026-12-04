"""Regenerate the Track 17E handoff and numerical evidence on local CPU."""

import json
from pathlib import Path

from bank import HERE, build_handoff, dump
import finite_bath
import principles
import winding


def read(name):
    return json.loads((HERE / "input" / Path(name).name).read_text())


def main():
    bank = read("echo_template.json")
    dump(HERE / "wall_principle_handoff.json", build_handoff())
    dump(HERE / "finite_bath_results.json", finite_bath.evaluate(bank))
    dump(HERE / "principle_results.json", principles.evaluate(bank, read))
    dump(HERE / "winding_results.json", winding.evaluate(bank, read))


if __name__ == "__main__":
    main()
