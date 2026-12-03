"""Regenerate all physics JSON deliverables, with no network access."""

from geometry import build_geometry, write_json
from control import evaluate as control
from phenomenology import evaluate as phenomenology


def main():
    geometry=build_geometry()
    write_json("p39_geometry_16b.json",geometry)
    write_json("moduli_handoff.json",control(geometry))
    write_json("gauge_and_proton.json",phenomenology())


if __name__=="__main__":
    main()
