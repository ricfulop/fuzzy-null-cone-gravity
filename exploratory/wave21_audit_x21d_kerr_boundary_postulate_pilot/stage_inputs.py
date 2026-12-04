"""Stage audited 21D data files from git objects and check their provenance.

Run once from this folder with git available. It reads blobs with `git show`
and never executes code from the audited commits. Output: inputs/ copies,
inputs/manifest.json and provenance_checks.json.
"""

import hashlib
import json
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOP = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE,
                          capture_output=True, text=True, check=True).stdout.strip())
RESULTS = "66f69d9fe779cd58a206de319a5c539edddf229b"
PREREG = "ef0db239a3c4f70b442590cbb686d7515d62755a"
FOLDER = "exploratory/wave21_track21d_kerr_boundary_postulate_pilot/"
STAGED = [
    "prereg_21d.json", "screen_21d.json", "wave22_handoff.json",
    "inputs/manifest.json", "inputs/kerr_gains_own.json", "inputs/geometry.json",
    "inputs/track19e_response.csv.gz", "inputs/response_rows_own.csv.gz",
    "inputs/port_table.csv.gz", "inputs/prereg_20e.json",
]


def blob(commit, path):
    return subprocess.run(["git", "show", f"{commit}:{path}"], cwd=TOP,
                          capture_output=True, check=True).stdout


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    out = HERE / "inputs"
    out.mkdir(exist_ok=True)
    manifest = {}
    for rel in STAGED:
        data = blob(RESULTS, FOLDER + rel)
        name = rel.replace("inputs/", "21d_inputs_") if rel.startswith("inputs/") else "21d_" + rel
        (out / name).write_bytes(data)
        manifest[name] = {"commit": RESULTS, "path": FOLDER + rel, "sha256": sha(data)}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n")

    # Provenance of the 21D copies against their original source commits.
    inherited = json.loads(blob(RESULTS, FOLDER + "inputs/manifest.json"))
    import gzip
    checks = {}
    for name, entry in inherited.items():
        original = blob(entry["commit"], entry["path"])
        copy = blob(RESULTS, FOLDER + "inputs/" + name)
        unpacked = gzip.decompress(copy) if entry["repacked_gzip"] else copy
        checks[name] = {
            "source_commit": entry["commit"],
            "source_sha256_matches_manifest": sha(original) == entry["original_sha256"],
            "copy_sha256_matches_manifest": sha(copy) == entry["copy_sha256"],
            "copy_content_equals_source": unpacked == original,
        }
    # The frozen pre-registration file must be byte-identical at results time.
    prereg_same = blob(PREREG, FOLDER + "prereg_21d.json") == blob(RESULTS, FOLDER + "prereg_21d.json")
    diff_names = subprocess.run(["git", "diff", "--name-status", PREREG, RESULTS], cwd=TOP,
                                capture_output=True, text=True, check=True).stdout.split("\n")
    record = {
        "inherited_inputs": checks,
        "all_inherited_inputs_match": all(all(v for k, v in c.items() if k != "source_commit")
                                          for c in checks.values()),
        "prereg_byte_identical_ef0db23_to_66f69d9": prereg_same,
        "files_changed_ef0db23_to_66f69d9": sorted(line for line in diff_names if line),
    }
    (HERE / "provenance_checks.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    print(json.dumps(record, indent=1))


if __name__ == "__main__":
    main()
