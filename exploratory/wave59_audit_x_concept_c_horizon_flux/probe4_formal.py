"""Probe 4: Target 28/28 Lean mutation audit, 28 NEW Pure-Init Lean 4.36.0 theorems, and 5/5 read-only GigaLean HTTPS pins."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.parse import urlencode

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_DIR = REPO / "exploratory/wave59_concept_c_horizon_flux_de"
LEAN_VERSION = "4.36.0"


def _lean_cmd():
    elan = Path.home() / ".elan/bin/lean"
    if elan.is_file():
        cmd = [str(elan), "+leanprover/lean4:v" + LEAN_VERSION]
    else:
        which = shutil.which("lean")
        if not which:
            raise RuntimeError("Lean executable missing")
        cmd = [which]
    ver = subprocess.check_output([*cmd, "--version"], text=True)
    if not re.search(r"\bversion " + re.escape(LEAN_VERSION) + r"\b", ver):
        raise ValueError("unexpected Lean version: " + ver.strip())
    return cmd


def verify_lean_file(path, namespace, min_theorems=24):
    cmd = _lean_cmd()
    source = path.read_text()
    banned = re.findall(r"\b(import|axiom|sorry|admit|native_decide|unsafe|implemented_by|extern)\b", source)
    if banned:
        raise ValueError(f"prohibited Lean tokens in {path.name}: {banned}")

    # Match both single-line and multi-line theorem headers and reject any indented/uncertified theorems.
    all_decl_theorems = re.findall(r"^\s*(?:private\s+)?theorem\s+(\w+)", source, re.MULTILINE)
    private_theorems = re.findall(r"^\s*private\s+theorem\s+(\w+)", source, re.MULTILINE)
    public_theorems = [n for n in all_decl_theorems if n not in set(private_theorems)]

    pattern = re.compile(
        r"^theorem (\w+) (.*?) :\n((?:    [^\n]+\n)+?)    := by\n(.*?)^-- witness: ([^\n]+)",
        re.MULTILINE | re.DOTALL,
    )
    # Also support `conclusion := by` on the same indented line (PR 158 and our style).
    pattern_inline = re.compile(
        r"^theorem (\w+) (.*?) :\n((?:    [^\n]+\n)*?    [^\n]+) := by\n(.*?)^-- witness: ([^\n]+)",
        re.MULTILINE | re.DOTALL,
    )
    records = list(pattern_inline.finditer(source))
    if len(records) != len(public_theorems) or len(records) < min_theorems:
        raise ValueError(
            f"theorem count mismatch in {path.name}: matched={len(records)}, public={len(public_theorems)}"
        )

    names = [m.group(1) for m in records]
    uses_int = bool(re.search(r":\s*Int\b", source))

    tmp_dir_path = None
    with TemporaryDirectory(prefix="w59-audit-lean-") as tmp:
        tmp_dir_path = Path(tmp)

        def run_lean(code):
            with TemporaryDirectory(dir=tmp) as iso:
                f = Path(iso) / "Check.lean"
                f.write_text(code)
                return subprocess.run(
                    [*cmd, "-j1", "-DwarningAsError=true", f.name],
                    cwd=iso,
                    text=True,
                    capture_output=True,
                    timeout=45,
                )

        # 1. Full kernel compile + counterexample witnesses + empty #print axioms.
        witness_lines = []
        for rec in records:
            name, binders, pred, _, witness = rec.groups()
            binders_clean = " ".join(binders.split())
            pred_clean = " ".join(pred.split())
            witness_lines.append(
                f"example : Not (∀ {binders_clean}, Not ({pred_clean})) := by\n"
                f"  intro mutant\n"
                f"  exact mutant {witness} ({namespace}.{name} {witness})\n"
            )
        axiom_lines = [f"#print axioms {namespace}.{name}" for name in names]
        full_code = (
            source
            + f"\nopen {namespace}\nset_option linter.unusedVariables false\n"
            + "\n".join(witness_lines)
            + "\n"
            + "\n".join(axiom_lines)
            + "\n"
        )
        full = run_lean(full_code)
        if full.returncode != 0:
            raise ValueError(f"Lean compile failed for {path.name}:\n{full.stdout}\n{full.stderr}")
        for name in names:
            expected_msg = f"'{namespace}.{name}' does not depend on any axioms"
            if expected_msg not in full.stdout:
                raise ValueError(f"Axiom dependency detected for {namespace}.{name}:\n{full.stdout}")

        # 2. Live semantic mutation kill for every single theorem.
        killed = 0
        for rec in records:
            name, binders, pred, body, _ = rec.groups()
            pred_clean = " ".join(pred.split())
            mutated = (
                source[: rec.start()]
                + f"theorem {name} {binders} :\n    Not ({pred_clean}) := by\n"
                + body
                + f"\nend {namespace}\n"
            )
            chk = run_lean(mutated)
            if chk.returncode == 0 or "error:" not in chk.stdout:
                raise ValueError(f"Surviving Lean mutation in {path.name}: {name}")
            killed += 1

    return {
        "file": path.name,
        "namespace": namespace,
        "version": LEAN_VERSION,
        "theorems": len(records),
        "mutations_killed": killed,
        "counterexamples": len(records),
        "imports": 0,
        "axioms": 0,
        "sorries": 0,
        "warnings": 0,
        "uses_signed_int": uses_int,
        "temp_removed": not tmp_dir_path.exists(),
        "source_sha256": sha256(path.read_bytes()).hexdigest(),
        "names": names,
    }


def fetch_live_pins():
    """Verify PR 158's 5 GigaLean pins via read-only HTTPS GET (strictly 0 VBM writes)."""
    pins = json.loads((TARGET_DIR / "inputs/pins.json").read_text())

    def fetch_one(pin):
        url = "https://api.gigalean.org/api/v1/decls?" + urlencode(
            {"repo": pin["repo"], "path": pin["path"]}
        )
        proc = subprocess.run(
            [
                "curl", "--proto", "=https", "--request", "GET", "-sS",
                "--max-time", "20", "--retry", "2", "-w", "\n%{http_code}", url,
            ],
            capture_output=True,
        )
        raw, _, status_bytes = proc.stdout.rpartition(b"\n")
        status = int(status_bytes or b"0")
        rec = {
            "repo": pin["repo"],
            "path": pin["path"],
            "url": url,
            "http_status": status,
            "verified": False,
        }
        if proc.returncode == 0 and status == 200:
            data = json.loads(raw)
            decls = [
                {
                    "kind": d["kind"],
                    "name": d["name"],
                    "signature_sha256": sha256(d["signature"].encode()).hexdigest(),
                }
                for d in data["declarations"]
            ]
            canonical = json.dumps(decls, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode()
            sig_dig = sha256(canonical).hexdigest()
            thm_cnt = sum(1 for d in decls if d["kind"] in ("lemma", "theorem"))
            sorries = data.get("sorry_count")
            axioms = data.get("axiom_count")
            rec.update(
                live_head=data["head_sha"],
                frozen_head=pin["head_sha"],
                response_sha256=sha256(raw).hexdigest(),
                signature_digest=sig_dig,
                frozen_digest=pin["declarations_sha256"],
                declaration_count=len(decls),
                theorem_count=thm_cnt,
                sorries=sorries,
                axioms=axioms,
            )
            rec["verified"] = (
                type(sorries) is int
                and type(axioms) is int
                and sorries == 0
                and axioms == 0
                and sig_dig == pin["declarations_sha256"]
                and len(decls) == pin["declaration_count"]
                and thm_cnt == pin["theorem_count"]
            )
        return rec

    with ThreadPoolExecutor(max_workers=5) as pool:
        records = list(pool.map(fetch_one, pins))

    return {
        "method": "HTTPS GET",
        "vbm_writes": 0,
        "checked": len(records),
        "verified": sum(1 for r in records if r["verified"]),
        "records": records,
    }


def verify_archived_pins(pins_path):
    """Strict offline verification of archived results/pins.json with zero type/URL bypasses."""
    expected = json.loads((TARGET_DIR / "inputs/pins.json").read_text())
    archived = json.loads(pins_path.read_text())
    if archived.get("method") != "HTTPS GET":
        raise ValueError("invalid pin HTTP method")
    if type(archived.get("vbm_writes")) is not int or archived["vbm_writes"] != 0:
        raise ValueError("invalid vbm_writes")
    if type(archived.get("checked")) is not int or archived["checked"] != len(expected):
        raise ValueError("invalid checked count")
    if type(archived.get("verified")) is not int:
        raise ValueError("invalid verified count type")
    records = archived.get("records")
    if type(records) is not list or len(records) != len(expected):
        raise ValueError("pin record count mismatch")
    ok = 0
    for pin, rec in zip(expected, records, strict=True):
        expected_url = "https://api.gigalean.org/api/v1/decls?" + urlencode(
            {"repo": pin["repo"], "path": pin["path"]}
        )
        if (
            rec.get("url") == expected_url
            and rec.get("repo") == pin["repo"]
            and rec.get("path") == pin["path"]
            and type(rec.get("http_status")) is int
            and rec["http_status"] == 200
            and type(rec.get("sorries")) is int
            and rec["sorries"] == 0
            and type(rec.get("axioms")) is int
            and rec["axioms"] == 0
            and rec.get("frozen_head") == pin["head_sha"]
            and rec.get("frozen_digest") == pin["declarations_sha256"]
            and rec.get("signature_digest") == pin["declarations_sha256"]
            and type(rec.get("declaration_count")) is int
            and rec["declaration_count"] == pin["declaration_count"]
            and type(rec.get("theorem_count")) is int
            and rec["theorem_count"] == pin["theorem_count"]
            and rec.get("verified") is True
        ):
            ok += 1
    if ok != archived["verified"] or ok != len(expected):
        raise ValueError(f"archived pin verification failed: {ok}/{len(expected)}")
    return archived


def run(live_pins=False):
    target_lean = verify_lean_file(TARGET_DIR / "lean/HorizonFlux.lean", "HorizonFlux", min_theorems=28)
    audit_lean = verify_lean_file(ROOT / "lean/Wave59AuditHorizonFlux.lean", "Wave59AuditHorizonFlux", min_theorems=24)
    pins_path = ROOT / "results/pins.json"
    if live_pins:
        pins = fetch_live_pins()
    else:
        pins = verify_archived_pins(pins_path)
    return {
        "lean_version": LEAN_VERSION,
        "target_lean": target_lean,
        "audit_lean": audit_lean,
        "target_lean_nat_only_gap": not target_lean["uses_signed_int"],
        "pins": pins,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--live-pins", action="store_true")
    args = parser.parse_args()
    out = run(live_pins=args.live_pins)
    results_dir = ROOT / "results"
    results_dir.mkdir(exist_ok=True)
    if args.live_pins:
        (results_dir / "pins.json").write_text(json.dumps(out["pins"], indent=2, sort_keys=True) + "\n")
    (results_dir / "probe4.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "lean_version": out["lean_version"],
        "target_lean_theorems": out["target_lean"]["theorems"],
        "target_lean_mutations_killed": out["target_lean"]["mutations_killed"],
        "target_lean_uses_signed_int": out["target_lean"]["uses_signed_int"],
        "target_lean_nat_only_gap": out["target_lean_nat_only_gap"],
        "audit_lean_theorems": out["audit_lean"]["theorems"],
        "audit_lean_mutations_killed": out["audit_lean"]["mutations_killed"],
        "audit_lean_axioms": out["audit_lean"]["axioms"],
        "audit_lean_uses_signed_int": out["audit_lean"]["uses_signed_int"],
        "gigalean_pins_checked": out["pins"]["checked"],
        "gigalean_pins_verified": out["pins"]["verified"],
        "gigalean_vbm_writes": out["pins"]["vbm_writes"],
    }, indent=2))
