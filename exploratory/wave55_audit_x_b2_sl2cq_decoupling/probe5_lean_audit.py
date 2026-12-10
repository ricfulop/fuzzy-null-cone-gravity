"""Probe 5a: Replay PR #112's 27/27 Lean proofs & certify 24/24 Pure-Init audit theorems."""

import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TARGET_LEAN = REPO / "exploratory/wave54_b2_sl2cq_decoupling_dynamical/lean/BoundaryTwo.lean"
AUDIT_LEAN = HERE / "lean/Wave55XB2Audit.lean"
TOOLCHAIN = "leanprover/lean4:v4.36.0"


def find_lean_cmd():
    elan = Path.home() / ".elan" / "bin" / "lean"
    exe = os.environ.get("W55_LEAN") or (str(elan) if elan.exists() else shutil.which("lean"))
    if not exe:
        raise RuntimeError("Lean 4.36.0 executable not found")
    cmd = [exe]
    if Path(exe).resolve().name == "elan" or Path(exe) == elan:
        cmd.append("+" + TOOLCHAIN)
    ver = subprocess.check_output(cmd + ["--version"], text=True)
    if not ver.startswith("Lean (version 4.36.0,"):
        raise RuntimeError(f"Expected Lean 4.36.0, got {ver.strip()}")
    return cmd, ver.strip()


def mutate_theorem_head(head):
    """Produce a type-correct FALSE semantic mutation for any theorem signature."""
    if " ∧ " in head:
        if " = 0 ∧" in head:
            return head.replace(" = 0 ∧", " = 1 ∧", 1)
        if " = -6 ∧" in head:
            return head.replace(" = -6 ∧", " = 0 ∧", 1)
    if " ≤ " in head:
        left, right = head.rsplit(" ≤ ", 1)
        sig, lhs = left.rsplit(":", 1)
        return f"{sig}: ({lhs.strip()}) + 1 ≤ {right}"
    if " < " in head:
        left, right = head.rsplit(" < ", 1)
        sig, lhs = left.rsplit(":", 1)
        return f"{sig}: ({right.strip()}) < ({lhs.strip()}) "
    parts = re.split(r"\s=\s", head)
    if len(parts) < 2:
        raise ValueError(f"Cannot mutate theorem head: {head}")
    left = " = ".join(parts[:-1])
    right = parts[-1]
    return f"{left} = ({right.strip()}) + 1 "


def audit_lean_file(lean_path, namespace, min_theorems):
    cmd, ver_str = find_lean_cmd()
    args = cmd + ["-j1", "-DwarningAsError=true"]
    src = lean_path.read_text()

    imports = len(re.findall(r"^\s*import\b", src, re.M))
    axioms_decl = len(re.findall(r"^\s*axiom\b", src, re.M))
    sorries = len(re.findall(r"\bsorry\b", src))
    if imports or axioms_decl or sorries:
        raise ValueError(
            f"Pure-Init violation in {lean_path.name}: imports={imports} axioms={axioms_decl} sorry={sorries}"
        )

    proc = subprocess.run(
        args + [str(lean_path)],
        cwd=lean_path.parent,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0 or proc.stderr:
        raise ValueError(f"Lean compile failed on {lean_path.name}:\n{proc.stdout}\n{proc.stderr}")

    pattern = r"^theorem (\w+)\b.*?(?=^theorem |^def |^structure |^end |\Z)"
    blocks = list(re.finditer(pattern, src, re.M | re.S))
    names = [b.group(1) for b in blocks]
    if len(names) < min_theorems:
        raise ValueError(f"Expected >= {min_theorems} theorems, found {len(names)}")

    expected_stdout = "".join(f"'{namespace}.{n}' does not depend on any axioms\n" for n in names)
    if proc.stdout != expected_stdout:
        raise ValueError(f"Axiom check mismatch for {lean_path.name}:\n{proc.stdout}")

    # Live semantic mutation audit: every theorem mutated to a false conclusion must fail in its own block
    declarations = src.split("#print axioms", 1)[0]
    mutants = []
    locations = {}
    offset = 0
    for idx, blk in enumerate(blocks):
        head, sep, proof = blk.group(0).partition(":=")
        mutated_head = mutate_theorem_head(head).replace(
            f"theorem {blk.group(1)}", f"theorem {blk.group(1)}_mut", 1
        )
        mutated_decl = mutated_head + sep + proof
        mutant_src = declarations[: blk.start()] + mutated_decl + declarations[blk.start() :]
        mutant_src = mutant_src.replace(namespace, f"{namespace}Mut{idx}")
        start_line = offset + src[: blk.start()].count("\n") + 1
        end_line = start_line + mutated_decl.count("\n") + 1
        locations[blk.group(1)] = range(start_line, end_line)
        mutants.append(mutant_src)
        offset += mutant_src.count("\n") + 1

    with tempfile.TemporaryDirectory(prefix="w55-lean-mut-") as tmp:
        mpath = Path(tmp) / "Mutations.lean"
        mpath.write_text("\n".join(mutants))
        mproc = subprocess.run(args + [str(mpath)], cwd=tmp, capture_output=True, text=True)

    combined = mproc.stdout + mproc.stderr
    if "unexpected token" in combined or "unknown identifier" in combined:
        raise ValueError(f"Syntax/identifier error in mutation harness:\n{combined}")
    err_lines = {int(n) for n in re.findall(r"Mutations\.lean:(\d+):\d+: error", combined)}
    killed = [name for name, r in locations.items() if any(ln in r for ln in err_lines)]
    stray = [ln for ln in err_lines if not any(ln in r for r in locations.values())]
    if mproc.returncode != 1 or killed != names or stray:
        raise ValueError(
            f"Mutation kill mismatch for {lean_path.name}: killed={len(killed)}/{len(names)} stray={stray}\n{combined}"
        )

    return {
        "file": lean_path.name,
        "namespace": namespace,
        "toolchain": "Lean 4.36.0",
        "version_banner": ver_str,
        "imports": imports,
        "sorry": sorries,
        "warnings": 0,
        "axioms_declared": axioms_decl,
        "axioms_used": [],
        "theorems": len(names),
        "axiom_free": len(names),
        "mutations_total": len(mutants),
        "mutations_killed": len(killed),
        "killed": killed,
    }


def run_probe5_lean():
    target_res = audit_lean_file(TARGET_LEAN, "BoundaryTwo", min_theorems=27)
    audit_res = audit_lean_file(AUDIT_LEAN, "Wave55XB2Audit", min_theorems=20)
    return {"target_lean_replay": target_res, "audit_lean_certificate": audit_res}


if __name__ == "__main__":
    res = run_probe5_lean()
    res_dir = HERE / "results"
    res_dir.mkdir(exist_ok=True)
    (res_dir / "probe5_lean.json").write_text(
        json.dumps(res, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )
    t = res["target_lean_replay"]
    a = res["audit_lean_certificate"]
    print(
        f"Probe 5 Lean complete | target={t['theorems']}/{t['mutations_killed']} killed (axioms=[]) | "
        f"audit={a['theorems']}/{a['mutations_killed']} killed (axioms=[])"
    )
