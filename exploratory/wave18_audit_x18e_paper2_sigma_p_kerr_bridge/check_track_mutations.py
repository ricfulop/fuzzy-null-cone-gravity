"""Run the original track's acceptance test against mutated JSON on disk.

Pass the disposable archive directory. The input handoff is always restored.
"""
from contextlib import redirect_stdout
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from reproduce import wait_for_load


def main(root):
    handoff = root / "wave19_handoff.json"
    original = handoff.read_bytes()
    fields = {
        "geometric Q_c": ("headline", "Q_c_max_geometric_maps"),
        "GW150914 2,2 sup_abs_L": ("headline", "ports", "GW150914|2,2", "sup_abs_L"),
        "B=6 support edge": ("headline", "support_edge_by_B_paper_rule", "6.0"),
        "top-level operational template instruction": ("template_usage",),
    }
    results = {}
    for label, path in fields.items():
        with redirect_stdout(sys.stderr):
            wait_for_load()
        document = json.loads(original)
        obj = document
        for key in path[:-1]:
            obj = obj[key]
        value = obj[path[-1]]
        obj[path[-1]] = value * 1.01 if isinstance(value, float) else "Inject this candidate."
        # Re-seal the headline so rejection must come from recomputation.
        if len(path) > 1:
            encoded = json.dumps(document["headline"], sort_keys=True, separators=(",", ":"),
                                 allow_nan=False).encode()
            document["headline_sha256"] = hashlib.sha256(encoded).hexdigest()
        try:
            handoff.write_text(json.dumps(document, allow_nan=False) + "\n")
            result = subprocess.run(
                [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider",
                 "-W", "error", "-q", "test_track18e.py::test_handoff_headline_matches_data_and_sha"],
                cwd=root, capture_output=True, text=True,
            )
            assert result.returncode in (0, 1), result.stdout + result.stderr
            if result.returncode == 1:
                assert "AssertionError" in result.stdout, result.stdout
            results[label] = {"exit": result.returncode, "rejected": result.returncode == 1}
        finally:
            handoff.write_bytes(original)
    return results


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1]).resolve()), allow_nan=False, indent=2))
