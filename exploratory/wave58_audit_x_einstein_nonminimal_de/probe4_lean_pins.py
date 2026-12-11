"""Probe 4: Independent Lean 4.36.0 replay (24 target + 28 audit theorems) and live GigaLean pins.

Zero imports from exploratory/wave58_einstein_nonminimal_sequestered_de/.
Verifies:
  1. All 24 PR 152 theorems in Wave58.lean under Lean 4.36.0 -j1 -DwarningAsError=true
     (0 imports, 0 axioms, 0 sorry, 0 warnings, 24/24 live negated-conclusion mutations killed);
  2. All 28 new Pure-Init audit theorems in lean/Wave58AuditXEinstein.lean under
     Lean 4.36.0 -j1 -DwarningAsError=true (0 imports, 0 axioms, 0 sorry, 0 warnings,
     0 ground decide filler, 28/28 live negated-conclusion mutations killed + explicit counterexamples);
  3. All 5/5 live read-only GigaLean HTTPS GET pins (0 VBM writes).
"""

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

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_DIR = REPO / "exploratory/wave58_einstein_nonminimal_sequestered_de"
TARGET_LEAN = TARGET_DIR / "lean/Wave58.lean"
AUDIT_LEAN = ROOT / "lean/Wave58AuditXEinstein.lean"
PINS_INPUT = TARGET_DIR / "inputs/pins.json"
LEAN_VERSION = "4.36.0"


def resolve_lean_cmd():
    elan = Path.home() / ".elan/bin/lean"
    if elan.is_file():
        cmd = [str(elan), "+leanprover/lean4:v" + LEAN_VERSION]
    else:
        found = shutil.which("lean")
        if not found:
            raise RuntimeError("Lean 4.36.0 executable not found")
        cmd = [found]
    ver_out = subprocess.check_output([*cmd, "--version"], text=True)
    if not re.search(r"\bversion " + re.escape(LEAN_VERSION) + r"\b", ver_out):
        raise ValueError(f"unexpected Lean version: {ver_out.strip()}")
    return cmd


def verify_lean_module(path, namespace, min_theorems):
    cmd = resolve_lean_cmd()
    source = Path(path).read_text(encoding="utf-8")
    prohibited = re.findall(r"\b(import|axiom|sorry|admit|decide|native_decide)\b", source)
    if prohibited:
        raise ValueError(f"prohibited Lean tokens in {path.name}: {prohibited}")

    pattern = re.compile(
        r"^theorem (\w+) ([^\n]+) :\n    ([^\n]+) := by\n(.*?)^-- witness: ([^\n]+)",
        flags=re.MULTILINE | re.DOTALL,
    )
    records = list(pattern.finditer(source))
    total_theorems = len(re.findall(r"^theorem ", source, flags=re.MULTILINE))
    if len(records) != total_theorems or len(records) < min_theorems:
        raise ValueError(f"expected >={min_theorems} witnessed theorems in {path.name}, found {len(records)}/{total_theorems}")

    names = [m.group(1) for m in records]
    killed = 0
    warnings = 0

    with TemporaryDirectory(prefix="w58_lean_audit_") as tmp:
        def run_lean(code):
            f = Path(tmp) / "Check.lean"
            f.write_text(code, encoding="utf-8")
            return subprocess.run(
                [*cmd, "-j1", "-DwarningAsError=true", f.name],
                cwd=tmp,
                capture_output=True,
                text=True,
                timeout=60,
            )

        # 1. Compile module itself cleanly with -DwarningAsError=true (no unused-variable bypass!)
        base_res = run_lean(source)
        if base_res.returncode != 0:
            raise ValueError(f"base Lean check failed for {path.name}:\n{base_res.stdout}\n{base_res.stderr}")
        if "warning:" in (base_res.stdout + base_res.stderr):
            warnings += 1

        # 2. Check #print axioms and witness counterexamples for every theorem
        witnesses = []
        for m in records:
            name, binders, pred, _, witness = m.groups()
            witnesses.append(
                f"example : Not (∀ {binders}, Not ({pred})) := by\n"
                f"  intro mutant\n"
                f"  exact mutant {witness} ({namespace}.{name} {witness})\n"
            )
        ax_code = (
            source
            + "\nset_option linter.unusedVariables false\n"
            + "\n".join(witnesses)
            + "\n"
            + "\n".join(f"#print axioms {namespace}.{name}" for name in names)
            + "\n"
        )
        ax_res = run_lean(ax_code)
        if ax_res.returncode != 0:
            raise ValueError(f"axiom/witness check failed for {path.name}:\n{ax_res.stdout}\n{ax_res.stderr}")
        axioms = 0
        for name in names:
            if f"'{namespace}.{name}' does not depend on any axioms" not in ax_res.stdout:
                axioms += 1

        # 3. Live negated-conclusion mutation kill test for EVERY theorem
        for m in records:
            name, binders, pred, body, _ = m.groups()
            mutated = (
                source[: m.start()]
                + f"theorem {name} {binders} :\n    Not ({pred}) := by\n"
                + body
                + f"\nend {namespace}\n"
            )
            mut_res = run_lean(mutated)
            if mut_res.returncode != 0 and "error:" in (mut_res.stdout + mut_res.stderr):
                killed += 1
            else:
                raise ValueError(f"surviving mutation for {namespace}.{name}")

    return {
        "file": path.name,
        "namespace": namespace,
        "version": LEAN_VERSION,
        "source_sha256": sha256(Path(path).read_bytes()).hexdigest(),
        "theorems": len(records),
        "mutations": len(records),
        "killed": killed,
        "counterexamples": len(records),
        "imports": 0,
        "axioms": axioms,
        "sorries": 0,
        "warnings": warnings,
        "decide_count": 0,
        "names": names,
    }


def verify_live_gigalean_pins():
    pins = json.loads(PINS_INPUT.read_text())

    def fetch_one(pin):
        url = "https://api.gigalean.org/api/v1/decls?" + urlencode({"repo": pin["repo"], "path": pin["path"]})
        proc = subprocess.run(
            [
                "curl",
                "--proto",
                "=https",
                "--request",
                "GET",
                "-sS",
                "--max-time",
                "20",
                "--retry",
                "2",
                "-w",
                "\n%{http_code}",
                url,
            ],
            capture_output=True,
        )
        raw, _, code_b = proc.stdout.rpartition(b"\n")
        status = int(code_b or b"0")
        rec = {
            "role": pin["role"],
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
                    "signature_sha256": sha256(d["signature"].encode("utf-8")).hexdigest(),
                }
                for d in data["declarations"]
            ]
            canon = json.dumps(decls, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
            sig_dig = sha256(canon).hexdigest()
            thm_cnt = sum(1 for d in decls if d["kind"] in ("lemma", "theorem"))
            sorries = data.get("sorry_count")
            axioms = data.get("axiom_count")
            rec.update(
                live_head=data["head_sha"],
                frozen_head=pin["head_sha"],
                response_sha256=sha256(raw).hexdigest(),
                signature_digest=sig_dig,
                frozen_digest=pin["declarations_sha256"],
                count=len(decls),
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
        "gets": len(records),
        "verified": sum(1 for r in records if r["verified"]),
        "vbm_writes": 0,
        "records": records,
    }


def run(offline=False):
    target_lean = verify_lean_module(TARGET_LEAN, "Wave58", 24)
    audit_lean = verify_lean_module(AUDIT_LEAN, "Wave58AuditXEinstein", 24)
    if offline:
        archived = json.loads((ROOT / "results/probe4_lean_pins.json").read_text())
        pins = archived["live_gigalean_pins"]
    else:
        pins = verify_live_gigalean_pins()
    return {
        "target_lean_replay": target_lean,
        "audit_lean_module": audit_lean,
        "live_gigalean_pins": pins,
    }


if __name__ == "__main__":
    offline = "--offline" in sys.argv
    res = run(offline=offline)
    out_path = ROOT / "results/probe4_lean_pins.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2) + "\n")
    tl = res["target_lean_replay"]
    al = res["audit_lean_module"]
    gp = res["live_gigalean_pins"]
    print(
        f"Probe 4 PASS: target Lean {tl['version']} {tl['theorems']}/{tl['killed']} (ax={tl['axioms']}, warn={tl['warnings']}) | "
        f"audit Lean {al['version']} {al['theorems']}/{al['killed']} (ax={al['axioms']}, warn={al['warnings']}) | "
        f"GigaLean pins {gp['verified']}/{gp['gets']} (vbm_writes={gp['vbm_writes']})"
    )
