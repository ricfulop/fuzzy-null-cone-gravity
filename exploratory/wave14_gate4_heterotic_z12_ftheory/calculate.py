"""Regenerate the spectrum, hidden-sector, flavor and running JSON."""
import json
from pathlib import Path

from flavor import flavor_control
from hidden_moduli import hidden_summary
from running import run
from spectrum import spectrum


if __name__ == "__main__":
    data = {"spectrum": spectrum(), "hidden": hidden_summary(),
            "flavor": flavor_control(), "running": run()}
    Path(__file__).with_name("results.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n")
