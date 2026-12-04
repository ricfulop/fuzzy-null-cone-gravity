"""Regenerate the audit datasets on the local CPU from the pinned archive."""
import argparse
import json
import os
from pathlib import Path

CAPS = {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
        "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}
HERE = Path(__file__).resolve().parent


def save(file, values, compact=False):
    fmt = {"separators": (",", ":")} if compact else {"indent": 2}
    (HERE/file).write_text(json.dumps(values, allow_nan=False, **fmt)+"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parts", nargs="*", choices=("physics", "mc", "archive", "sdp"),
                        metavar="part")
    opts = parser.parse_args()
    os.environ.update(CAPS)
    if opts.parts:
        parts = opts.parts
    else:
        parts = ["physics", "mc", "archive", "sdp"]
    if "physics" in parts:
        import physics
        save("physics.json", dict(phase=physics.phase_probe(),
             anchors={n: [physics.su2_anchor(n, w) for w in (0.25, 0.5, 1.0, 2.0, 4.0)]
                      for n in (64, 128)},
             localization=physics.localization(), su2_diagonal_pf=physics.diagonal_pf_identity()))
    if "mc" in parts:
        from physics import sample
        su2 = sample(2, chains=48, draws=1000, warmup=300, seed=16602)
        su3 = sample(3, chains=64, draws=5000, warmup=400, seed=16603)
        save("mc.json", dict(su2=su2, su3=su3))
    if "archive" in parts:
        from archive_probe import audit_archive
        summary, data = audit_archive()
        save("archive.json", summary)
        save("replayed_duals.json", data, compact=True)
    if "sdp" in parts:
        from certificates import verify_export
        save("sdp.json", verify_export(json.loads((HERE/"replayed_duals.json").read_text())))


if __name__ == "__main__":
    main()
