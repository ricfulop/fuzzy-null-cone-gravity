"""Read pinned inputs as immutable data. No target module is imported."""
import ast
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
TARGET = "2d7ad976731483480fc7aa340900f0ed10494a7c"
BASE = "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
TARGET_FREEZE = "3807f3d8c7ffe8664ef6215c6ecb236c96a4a6e3"
FREEZE = "eb92bb72429538b4b2a7d53011928784cdcc9c47"
LANE = "exploratory/wave29_w26_1r_coupled_eft_sdp_repair"
MIRROR = "wave29-w26-1r-coupled-eft-sdp-repair-2026-12-06"
QUARANTINED = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)


def git(*args):
    return subprocess.check_output(["git", "-C", ROOT, *args])


def read(name, commit=TARGET, lane=LANE):
    return git("show", f"{commit}:{lane}/{name}")


def document(name):
    return json.loads(read("results/" + name + ".json"))


def coefficient_data():
    """Extract literal blend inputs, without executing the engine AST."""
    assignments = {}
    for node in ast.parse(read("w2r_core.py")).body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            name = node.targets[0].id
            if name in {"_RAW_PG", "_A1C_PG", "_RAW_RN", "_COND_RN"}:
                items = {}
                for key, value in zip(node.value.keys, node.value.values, strict=True):
                    if isinstance(value, ast.BinOp) and isinstance(value.op, ast.Mult):
                        data = ast.literal_eval(value.left) * ast.literal_eval(value.right)
                    else:
                        data = ast.literal_eval(value)
                    items[ast.literal_eval(key)] = data
                assignments[name] = items
    out = {}
    for name, raw, other, w in (("pure", "_RAW_PG", "_A1C_PG", Q(19, 20)),
                                ("rn", "_RAW_RN", "_COND_RN", Q(1, 2))):
        out[name] = {
            k: [w * Q(a) + (1 - w) * Q(b) for a, b in zip(g, assignments[other][k], strict=True)]
            for k, g in assignments[raw].items()
        }
    return out


def save(path, value):
    path.write_text(json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n")
