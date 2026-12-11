"""Probe 4: 27/27 target Lean, 28/28 new Pure-Init Lean 4.36.0, and 5/5 live GigaLean GET pins."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from urllib.parse import urlencode, urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_DIR = REPO / "exploratory/wave59_concept_b_4d_graviton_positivity"
TARGET_LEAN = TARGET_DIR / "lean/Wave59.lean"
AUDIT_LEAN = ROOT / "lean/Wave59AuditX.lean"

TARGET_MUTATIONS = {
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

AUDIT_MUTATIONS = {
    "zeroSumForcesNegOrZero": (": 0 < n", ": n < 0"),
    "zeroSumSingleSignedZero": ("p = 0 ∧ q = 0", "p = 1 ∧ q = 0"),
    "hankelZeroTailForcesZeroWeight": (": p = 0", ": p = 1"),
    "irConePosSum": ("0 < w1 * h1 + w2 * h2", "w1 * h1 + w2 * h2 < 0"),
    "irLogUpperMonotone": ("a + c * l1 ≤ a + c * l2", "a + c * l2 ≤ a + c * l1"),
    "dualZeroNullInfeasible": ("¬ (rhs ≤ 0)", "rhs ≤ 0"),
    "jLeTwoCrossMulDeficit": ("s * (2496054 * 27) < s * (56 * 1761577)", "s * (56 * 1761577) < s * (2496054 * 27)"),
    "convexRatioUpperBound": ("(a1 + a2) * d ≤ u * (b1 + b2)", "u * (b1 + b2) ≤ (a1 + a2) * d"),
    "x4H0HighSpinStrictlyPos": ("6 < j * (j + 1)", "j * (j + 1) < 6"),
    "x4H4HighSpinStrictlyPos": ("50 * (j * (j + 1)) < (j * (j + 1)) * (j * (j + 1)) + 596",
                                "(j * (j + 1)) * (j * (j + 1)) + 596 < 50 * (j * (j + 1))"),
    "x4H4SpinFourNegative": ("k * (20 * 20 + 596) < k * (50 * 20)", "k * (50 * 20) < k * (20 * 20 + 596)"),
    "x4H4SpinFiveNegative": ("k * (30 * 30 + 596) < k * (50 * 30)", "k * (50 * 30) < k * (30 * 30 + 596)"),
    "x4H0ZeroAtSpinTwo": ("k * (2 * 3 - 6) = 0", "k * (2 * 3 - 6) = 1"),
    "discPlusEikonalDominatesDisc": (": d < d + e", ": d + e < d"),
    "unitarityAmplitudeBound": (": a * b ≤ b", ": b ≤ a * b"),
    "x4UnitarityCeilingBound": ("x + pos ≤ x + ceil", "x + ceil ≤ x + pos"),
    "x4UnitarityOverflowObstructed": (": neg < pos", ": pos < neg"),
    "eikonalBornSplitLinear": ("m * (b + d) = m * b + m * d", "m * (b + d) = m * b + d"),
    "polyShiftZeroCutJump": ("c * (a * a) = c * (b * b)", "c * (a * a) = c * (b * b) + 1"),
    "higherMomentBlindToQuadratic": ("base + d * c2 = base", "base + d * c2 = base + 1"),
    "cauchyArcIntervalTightening": (": c2 ≤ cut + hw2", ": cut + hw2 ≤ c2"),
    "mlBoundMonotoneInLambda": ("c * r1 ≤ c * r2", "c * r2 ≤ c * r1"),
    "loopCutLogGrowth": ("base + slope * l1 < base + slope * l2", "base + slope * l2 < base + slope * l1"),
    "verdictRefutedWhenCoreFails": ("= AuditVerdict.refuted", "= AuditVerdict.confirmed"),
    "verdictConfirmedWhenZeroQuals": ("= AuditVerdict.confirmed", "= AuditVerdict.amended"),
    "verdictAmendedWhenTamperBypass": ("= AuditVerdict.amended", "= AuditVerdict.confirmed"),
    "tamperPartitionConservation": (": rej < tot", ": tot < rej"),
    "regulatorsPairwiseDistinct": ("r1 < r4 ∧ r2 < r4 ∧ r1 < r3", "r4 < r1 ∧ r2 < r4 ∧ r1 < r3"),
}

TARGET_PINS = [
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Ring/Defs.lean"),
    ("leanprover-community/mathlib4", "Mathlib/Algebra/Order/Field/Basic.lean"),
    ("leanprover-community/mathlib4", "Mathlib/LinearAlgebra/Matrix/PosDef.lean"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean"),
    ("ricfulop/fuzzy-null-cone-gravity", "exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean"),
]


def lean_binary():
    cand = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
    path = os.environ.get("W59_LEAN") or (str(cand) if cand.is_file() else shutil.which("lean"))
    if not path:
        raise RuntimeError("Lean 4.36.0 binary not found")
    version = subprocess.check_output([path, "--version"], text=True).strip()
    if "version 4.36.0," not in version:
        raise RuntimeError("Expected Lean 4.36.0, got: " + version)
    return path


def verify_lean_file(lean_path, namespace, mutations):
    lean = lean_binary()
    source = lean_path.read_text()
    if re.search(r"(?m)^\s*(import|axiom)\b|\b(sorry|admit|unsafe|native_decide)\b", source):
        raise ValueError(f"Forbidden Lean keyword in {lean_path.name}")
    matches = list(re.finditer(r"(?m)^theorem (\w+)\b", source))
    names = [m[1] for m in matches]
    if names != list(mutations):
        raise ValueError(f"Theorem list mismatch in {lean_path.name}: {names} vs {list(mutations)}")

    cmd = [lean, "-j1", "-DwarningAsError=true", "--stdin"]
    temp_dir_cleaned = False
    with tempfile.TemporaryDirectory(prefix=f"w59x-{namespace}-") as work:
        work_path = Path(work)

        def run_lean(body):
            return subprocess.run(cmd, cwd=work, input=body, capture_output=True, text=True, timeout=60)

        axiom_query = "".join(f"\n#print axioms {namespace}.{nm}" for nm in names)
        clean = run_lean(source + axiom_query)
        expected = [f"'{namespace}.{nm}' does not depend on any axioms" for nm in names]
        if clean.returncode != 0 or clean.stderr or clean.stdout.splitlines() != expected:
            raise ValueError(f"Lean clean check failed for {lean_path.name}:\n{clean.stdout}\n{clean.stderr}")

        end_marker = f"end {namespace}"
        end_pos = source.index(end_marker)
        killed = []
        for idx, m in enumerate(matches):
            nm = m[1]
            stop = matches[idx + 1].start() if idx + 1 < len(matches) else end_pos
            stmt, sep, proof = source[m.start():stop].partition(":= by")
            old, new = mutations[nm]
            if not sep or stmt.count(old) != 1:
                raise ValueError(f"Mutation anchor mismatch for {nm} in {lean_path.name}")
            mutated = source[:m.start()] + stmt.replace(old, new, 1) + sep + proof + "\n" + end_marker + "\n"
            res = run_lean(mutated)
            diag = res.stdout + res.stderr
            if (
                res.returncode == 0
                or "error:" not in diag
                or re.search(r"unknown identifier|unexpected token|unknown tactic", diag, re.I)
            ):
                raise ValueError(f"Mutation survived or failed to elaborate for {nm}:\n{diag}")
            killed.append({"theorem": nm, "old": old, "new": new})

    temp_dir_cleaned = not work_path.exists()
    return {
        "file": lean_path.name,
        "file_sha256": hashlib.sha256(lean_path.read_bytes()).hexdigest(),
        "version": "4.36.0",
        "theorems": len(names),
        "mutations_killed": len(killed),
        "axioms": 0,
        "warnings": 0,
        "temp_dir_cleaned": temp_dir_cleaned,
        "mutations": killed,
    }


class _NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        raise RuntimeError("Unexpected HTTP redirect from GigaLean endpoint")


def _fetch_one_pin(repo, path):
    url = "https://api.gigalean.org/api/v1/decls?" + urlencode({"repo": repo, "path": path})
    req = Request(url, method="GET", headers={"User-Agent": "Wave59-Track3A-Audit/1.0"})
    with build_opener(_NoRedirect()).open(req, timeout=25) as resp:
        raw = resp.read()
        if resp.status != 200 or urlsplit(resp.geturl()).netloc != "api.gigalean.org":
            raise RuntimeError(f"Bad GigaLean response for {path}: status={resp.status}")
    doc = json.loads(raw)
    sha_match = re.fullmatch(
        r"https://github\.com/" + re.escape(repo) + r"/blob/([0-9a-f]{40})/" + re.escape(path),
        doc.get("url", ""),
    )
    decls = sorted((r["name"], r["kind"], r["signature"]) for r in doc.get("declarations", []))
    if not sha_match or not decls or doc.get("sorry_count") != 0 or doc.get("axiom_count") != 0:
        raise RuntimeError(f"Suspect GigaLean pin at {path}")
    return {
        "repo": repo,
        "path": path,
        "commit_sha": sha_match.group(1),
        "url": doc["url"],
        "request": url,
        "method": "GET",
        "http_status": 200,
        "declarations": len(decls),
        "sorry_count": int(doc["sorry_count"]),
        "axiom_count": int(doc["axiom_count"]),
        "response_sha256": hashlib.sha256(raw).hexdigest(),
        "declarations_sha256": hashlib.sha256(json.dumps(decls).encode()).hexdigest(),
    }


def fetch_live_pins():
    """Read-only HTTPS GET verification of PR 157's 5 GigaLean pins (0 VBM writes)."""
    target_saved = json.loads((TARGET_DIR / "results/gigalean_pins.json").read_text())
    target_by_req = {r["request"]: r for r in target_saved["records"]}
    records = []
    failures = []
    with ThreadPoolExecutor(max_workers=5) as pool:
        futs = [(repo, path, pool.submit(_fetch_one_pin, repo, path)) for repo, path in TARGET_PINS]
        for repo, path, fut in futs:
            try:
                rec = fut.result()
                saved = target_by_req.get(rec["request"])
                rec["matches_target_url"] = bool(saved and saved["url"] == rec["url"])
                rec["matches_target_decl_count"] = bool(saved and saved["declarations"] == rec["declarations"])
                rec["matches_target_decl_sha256"] = bool(saved and saved["declarations_sha256"] == rec["declarations_sha256"])
                records.append(rec)
            except (OSError, ValueError, RuntimeError, KeyError) as exc:
                failures.append({"repo": repo, "path": path, "error": f"{type(exc).__name__}: {exc}"})
    return {
        "method": "HTTPS GET",
        "vbm_writes": 0,
        "verified": len(records),
        "total_declarations": sum(r["declarations"] for r in records),
        "all_match_target_pins": (
            len(records) == len(TARGET_PINS)
            and all(
                r["matches_target_url"] and r["matches_target_decl_count"] and r["matches_target_decl_sha256"]
                for r in records
            )
        ),
        "records": records,
        "failed": failures,
    }


def validate_saved_pins(pins):
    """Strict offline pin validator (closes all 5 PR 157 offline pin bypasses!)."""
    if pins.get("method") != "HTTPS GET" or pins.get("vbm_writes") != 0:
        raise ValueError("Invalid pin method or nonzero VBM writes")
    if pins.get("failed"):
        raise ValueError("Nonempty failed pin list")
    recs = pins.get("records")
    if type(recs) is not list or len(recs) != len(TARGET_PINS) or pins.get("verified") != len(recs):
        raise ValueError("Pin count mismatch")
    expected_pairs = set(TARGET_PINS)
    seen_pairs = set()
    hex64 = re.compile(r"^[0-9a-f]{64}$")
    for r in recs:
        pair = (r.get("repo"), r.get("path"))
        if pair not in expected_pairs or pair in seen_pairs:
            raise ValueError(f"Duplicate or unexpected pin: {pair}")
        seen_pairs.add(pair)
        if r.get("method") != "GET" or r.get("http_status") != 200:
            raise ValueError("Invalid pin HTTP record")
        if not str(r.get("request", "")).startswith("https://api.gigalean.org/api/v1/decls?"):
            raise ValueError("Invalid GigaLean request URL")
        if not re.fullmatch(
            r"https://github\.com/" + re.escape(pair[0]) + r"/blob/[0-9a-f]{40}/" + re.escape(pair[1]),
            str(r.get("url", "")),
        ):
            raise ValueError("Non-SHA-pinned GitHub URL")
        if type(r.get("declarations")) is not int or r["declarations"] <= 0:
            raise ValueError("Invalid declaration count")
        if r.get("sorry_count") != 0 or r.get("axiom_count") != 0:
            raise ValueError("Nonzero sorry or axiom count in pin")
        if not hex64.match(str(r.get("response_sha256", ""))) or not hex64.match(str(r.get("declarations_sha256", ""))):
            raise ValueError("Missing or malformed pin SHA-256 digests")
    if pins.get("total_declarations") != sum(r["declarations"] for r in recs):
        raise ValueError("Total declaration count mismatch")
    return True


def run_formal_offline():
    target_res = verify_lean_file(TARGET_LEAN, "Wave59", TARGET_MUTATIONS)
    audit_res = verify_lean_file(AUDIT_LEAN, "Wave59AuditX", AUDIT_MUTATIONS)
    return {"target_lean": target_res, "audit_lean": audit_res}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pins", action="store_true", help="Refresh live read-only GigaLean HTTPS GET pins")
    args = parser.parse_args()
    out_dir = ROOT / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.pins:
        pins_doc = fetch_live_pins()
        validate_saved_pins(pins_doc)
        (out_dir / "probe4_pins.json").write_text(
            json.dumps(pins_doc, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        print(
            f"Live GigaLean GET pins verified: {pins_doc['verified']}/5, "
            f"decls={pins_doc['total_declarations']}, match_target={pins_doc['all_match_target_pins']}, "
            f"vbm_writes={pins_doc['vbm_writes']}"
        )
    else:
        formal_doc = run_formal_offline()
        (out_dir / "probe4_formal.json").write_text(
            json.dumps(formal_doc, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        print(
            f"Lean 4.36.0 verified: target={formal_doc['target_lean']['theorems']}/"
            f"{formal_doc['target_lean']['mutations_killed']}, "
            f"audit={formal_doc['audit_lean']['theorems']}/"
            f"{formal_doc['audit_lean']['mutations_killed']}"
        )
