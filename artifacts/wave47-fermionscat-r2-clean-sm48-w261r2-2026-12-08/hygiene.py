"""Check scoped deliverables and hash the read-only numerical inputs."""
from hashlib import sha256
from pathlib import Path
import json
import re
import zlib

from model import REPOSITORY

HERE = Path(__file__).resolve().parent
TOKENS = (bytes((111,114,120)), bytes((47,85,115,101,114,115,47)), b"/var/" + b"folders/")
AUDIT_DIR = "exploratory/wave46_audit_x_fermionscat_sm48_w261r2/"
SOURCE_FILES = [
    AUDIT_DIR + name for name in (
        "w46_amp.py","w46_mp.py","w46_pw.py","w46_gate.py","p1_exact_levels.py",
        "p1_prefactor_feynman.py","p2_species_audit.py","p3_taylor_gate_audit.py",
        "design_gate.json",
    )
] + [
    "exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/a3g_handoff.json",
    "exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py",
    "exploratory/wave43_w26_1r2_uv_gate_patch/results/gate_bounds.json",
    "artifacts/wave43-w26-1r2-amd01-acceptance-2026-12-08.json",
]
PDF = re.compile(rb"([^\r\n]*?/FlateDecode[^\r\n]*?)>>\s*stream\r?\n(.*?)\r?\nendstream",re.S)


def checked_inputs():
    return {rel:sha256((REPOSITORY/rel).read_bytes()).hexdigest() for rel in SOURCE_FILES}


def nonfinite(value):
    raise ValueError(f"Nonfinite JSON constant {value}")


def clean():
    problems = []
    for p in sorted(HERE.rglob("*")):
        rel = p.relative_to(HERE)
        if any(part in ("__pycache__",".pytest_cache") for part in rel.parts) or p.suffix == ".pyc":
            problems.append(str(rel))
            continue
        if not p.is_file():
            continue
        raw = p.read_bytes()
        content = [raw,str(rel).encode()]
        if p.suffix == ".pdf":
            for _,stream in PDF.findall(raw):
                try:
                    content.append(zlib.decompress(stream))
                except zlib.error:
                    pass
        if any(token.lower() in data.lower() for token in TOKENS for data in content):
            problems.append(str(rel))
        if p.suffix == ".json":
            json.loads(raw,parse_constant=nonfinite)
    return problems


if __name__ == "__main__":
    if clean():
        raise ValueError(clean())
    print(json.dumps(checked_inputs(),indent=2,sort_keys=True))
