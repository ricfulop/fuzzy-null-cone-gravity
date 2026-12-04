"""Regenerate the arithmetic and solver evidence under the local thread caps."""
import json
from pathlib import Path

from chern_audit import run as chern
from cone_audit import run as cone
from geometry_audit import kmw, scan, triplet_nef
from low_energy_audit import kinetic_split, lvs, running
from route_audit import run as routes


def main():
    results = {"chern":chern(), "kmw":kmw(), "triplet_nef":triplet_nef(), "scan":scan(),
               "threshold":kinetic_split(), "running":running(), "lvs":lvs(),
               "routes":routes(), "cone":cone()}
    path = Path(__file__).with_name("audit_results.json")
    path.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
