"""Compile the certificate and require kernel rejection of false witnesses."""
import re
import shutil
import subprocess
from pathlib import Path

MUTATIONS = {
    "tcs_rank_bound": (" > 2", " < 2"),
    "smooth_schoen_count": (" = 299", " = 298"),
    "volume_stationary": ("18 * 17", "18 * 16"),
    "volume_positive": (" = 1", " = 2"),
    "volume_strict_hessian": (" = 270", " = 269"),
    "volume_hessian_boundary": (" = 0", " = 1"),
    "cap_flux_exponent": (" = 21", " = 20"),
    "cap_ricci": (" = -42", " = -41"),
    "cap_t8": (" = 9688896", " = 9688895"),
    "bulk_t8": (" = 254016", " = 254015"),
    "c4_negative_control": (" = -95", " = -94"),
    "floor_raw_channel": (" = 16811", " = 16812"),
}


def verify(path):
    lean = shutil.which("lean") or (
        Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    )
    version = subprocess.check_output([lean, "--version"], text=True)
    if not re.search(r"\b4\.36\.0\b", version):
        raise ValueError("Lean 4.36.0 is required")
    source = path.read_text()
    if re.findall(r"^import (.+)$", source, flags=re.M) != ["Init"]:
        raise ValueError("Unexpected imports")
    if re.search(r"\b(?:sorry|admit|axiom|Classical\.choice|native_decide)\b", source):
        raise ValueError("Disallowed proof construct")

    def compile_text(text):
        return subprocess.run([lean, "--threads=1", "--stdin"], input=text, text=True,
                              capture_output=True, check=False)

    baseline = compile_text(source)
    if baseline.returncode or baseline.stdout or baseline.stderr:
        raise ValueError(baseline.stdout + baseline.stderr)
    rejected = []
    for theorem, (good, bad) in MUTATIONS.items():
        line, = re.findall(rf"^theorem {theorem} .*", source, flags=re.M)
        if line.count(good) != 1:
            raise ValueError("Ambiguous mutation")
        outcome = compile_text(source.replace(line, line.replace(good, bad)))
        if outcome.returncode != 1 or "is false" not in outcome.stdout + outcome.stderr:
            raise ValueError(f"Mutation not rejected as false in {theorem}")
        rejected.append(theorem)
    return {"version": "4.36.0", "theorems": len(re.findall(r"^theorem ", source, flags=re.M)),
            "external_imports": 0, "warnings": 0, "mutations_rejected": rejected}
