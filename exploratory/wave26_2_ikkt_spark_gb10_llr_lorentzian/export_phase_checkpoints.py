"""Export 24P archived state, RNG metadata and replay prefix with source custody."""
import hashlib
import io
import json
from pathlib import Path

import numpy as np

from export_fixtures import P_DIR, read

ROOT = Path(__file__).resolve().parent / "p12_checkpoints"


def main():
    ROOT.mkdir(exist_ok=True)
    sources = {}
    for family in ("spread", "near-commuting"):
        for chunk in (1, 2):
            name = f"{family}_{chunk}.npz"
            path = f"{P_DIR}/results/{name}"
            raw = read(path)
            with np.load(io.BytesIO(raw), allow_pickle=False) as source:
                fields = {key: source[key] for key in
                          ("initial_position", "final_position", "metadata")}
                fields.update({key: source[key][:192] for key in ("phase", "diagnostics")})
            target = ROOT / name
            np.savez_compressed(target, **fields)
            sources[name] = {
                "source": path, "source_sha256": hashlib.sha256(raw).hexdigest(),
                "export_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
                "replay_prefix_sweeps": 192,
            }
    (ROOT / "sources.json").write_text(
        json.dumps(sources, sort_keys=True, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
