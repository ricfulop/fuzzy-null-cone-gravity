"""Check the certificate and require compiler errors from live source mutations."""
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "Certificate.lean"
VERSION = "4.36.0"
MUTATIONS = {
    "skip_refinement": ("kernel && refinement && density", "kernel && true && density"),
    "accept_missing_correlator": ("density && signedCorrelator", "density || signedCorrelator"),
    "wrong_dirac_dimension": ("16 * adjointDimension n", "8 * adjointDimension n"),
    "wrong_pf_degree": ("fermionDimension n / 2", "fermionDimension n / 4"),
    "wrong_refinement_length": ("(4*steps) * 1", "(3*steps) * 1"),
    "uncentered_quadrupole": ("9*a - trace", "9*a + trace"),
    "euclidean_sign": ("space - time", "space + time"),
}


def verify():
    candidate = Path.home() / ".elan" / "toolchains" / f"leanprover--lean4---v{VERSION}" / "bin" / "lean"
    lean = os.environ.get("LEAN_BIN") or (str(candidate) if candidate.is_file() else shutil.which("lean"))
    assert lean is not None, "Lean compiler unavailable"
    version = subprocess.check_output([lean, "--version"], text=True).strip()
    assert f"version {VERSION}," in version, version
    source = SOURCE.read_text()
    assert re.findall(r"^import .*$", source, re.MULTILINE) == ["import Init"]
    assert not re.search(r"\b(?:sorry|native_decide|Classical\.choice)\b", source)
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        checked = subprocess.run([lean, SOURCE.name], cwd=ROOT, capture_output=True, text=True)
        assert checked.returncode == 0 and not checked.stdout and not checked.stderr, checked
        mutation = Path(temp) / "Mutation.lean"
        for name, (before, after) in MUTATIONS.items():
            assert source.count(before) == 1, name
            mutation.write_text(source.replace(before, after, 1))
            checked = subprocess.run([lean, str(mutation.relative_to(ROOT))], cwd=ROOT,
                                     capture_output=True, text=True)
            assert checked.returncode != 0 and "error:" in checked.stdout, (name, checked)
    return {
        "version": version, "theorems": len(re.findall(r"^theorem ", source, re.MULTILINE)),
        "warnings": 0, "mutations_rejected": list(MUTATIONS),
    }


if __name__ == "__main__":
    import json

    print(json.dumps(verify(), allow_nan=False, indent=2))
