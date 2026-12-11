"""Run local Lean proof checks and optionally fetch read-only declaration pins."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from urllib.parse import urlencode, urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener

HERE = Path(__file__).resolve().parent
LEAN = HERE / "lean/Wave59.lean"
MUTATIONS = {
    "dualScale": ("w * a ≤ w * b", "w * b ≤ w * a"),
    "dualAdd": ("a + c ≤ b + d", "b + d ≤ a + c"),
    "dualTwoColumns": ("v * a + w * c ≤ v * b + w * d", "v * b + w * d ≤ v * a + w * c"),
    "dualStrictOffset": ("a + k < b + k", "b + k < a + k"),
    "dualPrimalObjective": ("obj ≤ obj + slack", "obj + slack ≤ obj"),
    "dualAggregateSlack": ("0 < a + b", "a + b < 0"),
    "smearPositive": ("0 < p * q", "p * q < 0"),
    "smearEndpointZero": ("(q * k) * 0 = 0", "(q * k) * 0 = 1"),
    "smearCubicPositive": ("0 < p * p * p", "p * p * p < 0"),
    "smearWeightedSum": ("r < r + p * q", "r + p * q < r"),
    "smearPowerOrdering": ("p * p ≤ q * q", "q * q ≤ p * p"),
    "smearPoleCancel": ("= x * y + x", "= x * y + y"),
    "spinCasimirMonotone": ("j * (j + 1) ≤ k * (k + 1)", "k * (k + 1) ≤ j * (j + 1)"),
    "spinResolutionMonotone": ("2*j < 2*k", "2*k < 2*j"),
    "impactThresholdScaled": ("n*(2*j) ≤ n*m", "n*m ≤ n*(2*j)"),
    "spinSameHelicityNull": ("6*j ≤ j*j", "j*j ≤ 6*j"),
    "spinShiftLower": ("j ≤ j + 4", "j + 4 ≤ j"),
    "spinGapMoment": ("g*(m*w) ≤ m*(m*w)", "m*(m*w) ≤ g*(m*w)"),
    "intervalNonempty": (": l ≤ u", ": u ≤ l"),
    "intervalUnique": (": x = l", ": x = l + 1"),
    "intervalTranslate": ("l + k ≤ x + k ∧ x + k ≤ u + k", "x + k ≤ l + k ∧ x + k ≤ u + k"),
    "intervalIntersect": (": a ≤ x ∧ x ≤ b", ": b ≤ x ∧ x ≤ a"),
    "intervalAbsForward": ("p - q ≤ p + q", "p + q ≤ p - q"),
    "verifyMass": (": m = true", ": m = false"),
    "verifySpin": (": s = true", ": s = false"),
    "verifyCrossing": (": c = true", ": c = false"),
    "verifyFailClosed": ("certified m s false = false", "certified m s false = true"),
}
PINS = [
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Ring/Defs.lean"),
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Field/Basic.lean"),
    ("leanprover-community/mathlib4", "Mathlib/LinearAlgebra/Matrix/PosDef.lean"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean"),
]


def write(name, data):
    (HERE / "results" / (name + ".json")).write_text(
        json.dumps(data, sort_keys=True, allow_nan=False, indent=2) + "\n")


def read(name):
    return json.loads((HERE / "results" / (name + ".json")).read_text())


def proof_audit():
    candidate = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    lean = os.environ.get("W59_LEAN") or (str(candidate) if candidate.is_file() else shutil.which("lean"))
    if not lean:
        raise RuntimeError("Lean 4.36.0 required")
    version = subprocess.check_output([lean, "--version"], text=True).strip()
    if "version 4.36.0," not in version:
        raise RuntimeError(version)
    source = LEAN.read_text()
    if re.search(r"\b(import|axiom|sorry|admit|unsafe|native_decide)\b", source):
        raise ValueError("forbidden Lean declaration or tactic")
    starts = list(re.finditer(r"(?m)^theorem (\w+) ", source))
    names = [m[1] for m in starts]
    if names != list(MUTATIONS):
        raise ValueError("mutation map does not cover source")
    command = [lean, "-j1", "-DwarningAsError=true", "--stdin"]

    def compile_in_temp(body):
        with tempfile.TemporaryDirectory(prefix="w59-lean-") as work:
            return subprocess.run(command, cwd=work, input=body, capture_output=True, text=True, timeout=45)

    clean = compile_in_temp(source + "".join(f"\n#print axioms Wave59.{name}" for name in names))
    expected = [f"'Wave59.{name}' does not depend on any axioms" for name in names]
    if clean.returncode or clean.stderr or clean.stdout.splitlines() != expected:
        raise ValueError(clean.stdout + clean.stderr)
    records = []
    for start, stop in zip(starts, [m.start() for m in starts[1:]] + [source.index("end Wave59")]):
        name = start[1]
        old, new = MUTATIONS[name]
        statement, sep, proof = source[start.start():stop].partition(":= by")
        if not sep or statement.count(old) != 1:
            raise ValueError(f"bad mutation anchor: {name}")
        candidate = source[:start.start()] + statement.replace(old, new) + sep + proof + "\nend Wave59\n"
        mutant = compile_in_temp(candidate)
        if (mutant.returncode == 0 or "error:" not in mutant.stdout
                or not re.search(r"[Tt]ype mismatch|unsolved goals|Tactic `(?:assumption|rfl|first)` failed|not definitionally equal", mutant.stdout)):
            raise ValueError(f"mutation needs a proof error: {name}\n{mutant.stdout}\n{mutant.stderr}")
        records.append({"theorem": name, "old": old, "new": new})
    return {"file_sha256": sha256(LEAN.read_bytes()).hexdigest(), "version": "4.36.0",
            "theorems": len(names), "warnings": 0, "axioms": 0, "mutations_killed": len(records),
            "mutations": records}


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        raise RuntimeError("pin endpoint redirected")


def fetch_pin(item):
    repo, path = item
    target = "https://api.gigalean.org/api/v1/decls?" + urlencode({"repo": repo, "path": path})
    request = Request(target, method="GET", headers={"User-Agent": "Wave59-graviton-audit/1.0"})
    with build_opener(NoRedirect()).open(request, timeout=22) as reply:
        raw = reply.read()
        if reply.status != 200 or urlsplit(reply.geturl()).netloc != "api.gigalean.org":
            raise RuntimeError("unexpected pin response")
    doc = json.loads(raw)
    matches = re.fullmatch(r"https://github\.com/" + re.escape(repo) +
                           r"/blob/([a-f0-9]{40})/" + re.escape(path), doc["url"])
    declarations = sorted((r["name"], r["kind"], r["signature"]) for r in doc["declarations"])
    if not matches or not declarations or doc["sorry_count"] != 0 or doc["axiom_count"] != 0:
        raise RuntimeError(f"missing immutable pin or suspect declarations at {path}")
    return {"url": doc["url"], "request": target, "http_status": 200, "method": "GET",
            "declarations": len(declarations), "response_sha256": sha256(raw).hexdigest(),
            "declarations_sha256": sha256(json.dumps(declarations).encode()).hexdigest()}


def pin_audit():
    records, failures = [], []
    with ThreadPoolExecutor(max_workers=5) as pool:
        jobs = [(path, pool.submit(fetch_pin, (repo, path))) for repo, path in PINS]
        for path, job in jobs:
            try:
                records.append(job.result())
            except (OSError, ValueError, RuntimeError, KeyError) as error:
                failures.append({"path": path, "error_type": type(error).__name__})
    return {"verified": len(records), "records": records, "failed": failures, "vbm_writes": 0}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--pins", action="store_true")
    args = parser.parse_args()
    if args.pins:
        data = pin_audit()
        write("gigalean_pins", data)
        print("pins verified", data["verified"])
    else:
        data = proof_audit()
        write("lean_audit", data)
        print("theorems and mutations", data["theorems"], data["mutations_killed"])
