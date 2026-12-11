"""Live Lean 4.36.0 Pure-Init compiler, axiom verifier, and 30/30 semantic mutation killer."""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from verdict import HERE, dump_json, finite_tree, require

RESULTS = HERE / "results"
LEAN_FILE = HERE / "lean" / "Wave56B2EdgeModeLorentz.lean"
NAMESPACE = "Wave56B2EdgeModeLorentz"
TOOLCHAIN = "leanprover/lean4:v4.36.0"

# Explicit type-correct FALSE semantic mutation for every single theorem conclusion (30/30).
SEMANTIC_MUTATIONS: dict[str, tuple[str, str]] = {
    "mat2_tr_mul_comm": ("zEq (mTr (mMul a b)) (mTr (mMul b a))", "zEq (mTr (mMul a b)) (zAdd (mTr (mMul b a)) (zOfNat 1))"),
    "mat2_tr_comm_zero": ("zEq (mTr (mComm a b)) zZero", "zEq (mTr (mComm a b)) (zOfNat 1)"),
    "block_diag_comm_sec0_eq": ("(bComm (bDiag l0 l1) x).b00 = mComm l0 x.b00", "(bComm (bDiag l0 l1) x).b00 = mComm l1 x.b00"),
    "block_diag_comm_sec1_eq": ("(bComm (bDiag l0 l1) x).b11 = mComm l1 x.b11", "(bComm (bDiag l0 l1) x).b11 = mComm l0 x.b11"),
    "superselection_teven_sec0_trace_obstruction": ("(zNeg (zAdd t0 t0))", "(zAdd t0 t0)"),
    "superselection_teven_sec1_trace_obstruction": ("(zNeg (zAdd t1 t1))", "(zAdd t1 t1)"),
    "sector_max_norm_lower_bound": ("(if t0 ≤ t1 then t1 else t0) ≤ r", "(if t0 ≤ t1 then t1 else t0) + 1 ≤ r"),
    "todd_global_trace_zero": ("zEq (bTr (bOffDiag t)) zZero", "zEq (bTr (bOffDiag t)) (zOfNat 1)"),
    "todd_same_sector_offdiag_comm_eq": ("(bComm (bDiag l l) x).b10 = mComm l x.b10", "(bComm (bDiag l l) x).b10 = mComm l x.b01"),
    "todd_same_sector_offdiag_trace_obstruction": ("(zNeg (zAdd t t))", "zZero"),
    "todd_asymmetric_shift_breaks_offdiag_tracelessness": ("(zMul delta (mTr x.b10))", "zZero"),
    "nonfactorized_sector_dim_sum": ("dG * d0 + dG * d1 = dG * (d0 + d1)", "dG * d0 + dG * d1 = dG * (d0 + d1) + 1"),
    "so3_mat3_comm_general": ("m3Eq (m3Comm (so3Lin u) (so3Lin v)) (so3Lin (vCross u v))", "m3Eq (m3Comm (so3Lin u) (so3Lin v)) m3Zero"),
    "covariant_spin1_vector_rotboost_cancellation": ("m3Zero", "(so3Lin (vCross u v))"),
    "covariant_spin1_intertwiner_v0_to_v1": ("v3Zero", "(vCross u v)"),
    "noncoboundary_spin1_boostboost_residual": ("(m3Scale (zAdd lam lam) (so3Lin (vCross u v)))", "m3Zero"),
    "whitehead_coboundary_jacobi_identity": ("(mComm phi (mComm a b))", "mZero"),
    "whitehead_coboundary_vanishes_when_phi_commutes": ("mEq (mAdd (mComm a (mComm phi b)) (mComm (mComm phi a) b)) mZero", "mEq (mAdd (mComm a (mComm phi b)) (mComm (mComm phi a) b)) (mScalar (zOfNat 1))"),
    "so3_fixed_axis_scalar_obstruction_on_any_dim": ("zEq r (zNegOfNat d)", "zEq r (zOfNat d)"),
    "telescoping_sum": ("(zSub (c K) (c 0))", "(zAdd (c K) (c 0))"),
    "finite_rank_clock_commutator_trace_zero": ("zZero", "(zOfNat 1)"),
    "clock_commutator_interior_unit": ("(zOfNat 1)", "zZero"),
    "clock_commutator_boundary_spike": ("(zNegOfNat (K - 1))", "(zOfNat (K - 1))"),
    "clock_residual_ceiling_spike_equals_K": ("(zOfNat K)", "(zOfNat (K + 1))"),
    "clock_interior_residual_vanishes": ("zZero", "(zOfNat 1)"),
    "pow_le_pow_of_le": ("powNat a k ≤ powNat b k", "powNat a k + 1 ≤ powNat b k"),
    "pow_strict_growth_gt_one": ("powNat b n < powNat b (n + 1)", "powNat b (n + 1) < powNat b n"),
    "smooth_gamma_step_weight_decay": ("w1 < w0", "w0 < w1"),
    "iterated_headroom_suppression": ("c m * powNat b m ≤ c 0 * powNat a m", "c m * powNat b m + 1 ≤ c 0 * powNat a m"),
    "headroom_weighted_residual_bound": ("(spike * wCeil) * lamT ≤ bound * lamT", "(spike * wCeil) * lamT + 1 ≤ bound * lamT"),
}


def find_lean_cmd() -> tuple[list[str], str]:
    elan = Path.home() / ".elan" / "bin" / "lean"
    exe = os.environ.get("W56_LEAN") or (str(elan) if elan.exists() else shutil.which("lean"))
    require(bool(exe), "Lean 4.36.0 executable not found")
    cmd = [str(exe)]
    if Path(str(exe)).resolve().name == "elan" or Path(str(exe)) == elan:
        cmd.append("+" + TOOLCHAIN)
    ver = subprocess.check_output(cmd + ["--version"], text=True)
    require(ver.startswith("Lean (version 4.36.0,"), f"Expected Lean 4.36.0, got {ver.strip()}")
    return cmd, ver.strip()


def audit_lean() -> dict[str, object]:
    cmd, ver_str = find_lean_cmd()
    args = cmd + ["-j1", "-DwarningAsError=true"]
    src_bytes = LEAN_FILE.read_bytes()
    src = src_bytes.decode("utf-8")
    source_sha = sha256(src_bytes).hexdigest()

    imports = len(re.findall(r"^\s*import\b", src, re.M))
    axioms_decl = len(re.findall(r"^\s*axiom\b", src, re.M))
    sorries = len(re.findall(r"\b(?:sorry|admit|native_decide|unsafe)\b", src))
    decides = len(re.findall(r"\bby\s+decide\b", src))
    require(imports == 0 and axioms_decl == 0 and sorries == 0, f"Pure-Init violation: imports={imports} ax={axioms_decl} sorry={sorries}")
    require(decides == 0, f"trivial ground decide filler forbidden (found {decides})")

    proc = subprocess.run(args + [str(LEAN_FILE)], cwd=LEAN_FILE.parent, capture_output=True, text=True)
    require(proc.returncode == 0 and proc.stderr == "", f"Lean compile failed:\n{proc.stdout}\n{proc.stderr}")

    pattern = r"^theorem (\w+)\b.*?(?=^theorem |^private theorem |^def |^structure |^/-- |^/-! |^end |\Z)"
    blocks = list(re.finditer(pattern, src, re.M | re.S))
    names = [b.group(1) for b in blocks]
    require(len(names) >= 24, f"Expected >= 24 theorems, found {len(names)}")
    require(set(names) == set(SEMANTIC_MUTATIONS), f"Mutation table mismatch: {set(names) ^ set(SEMANTIC_MUTATIONS)}")

    expected_stdout = "".join(f"'{NAMESPACE}.{n}' does not depend on any axioms\n" for n in names)
    require(proc.stdout == expected_stdout, f"Axiom output mismatch:\n{proc.stdout}")

    # Live semantic mutation audit: insert all 30 mutated theorems right after their originals
    # inside one namespace copy so downstream theorems keep valid original signatures while every
    # mutated theorem fails live in its own isolated line range (fast & exact!).
    declarations = src.split("\n#print axioms ", 1)[0] + "\n"
    pieces: list[str] = []
    locations: dict[str, range] = {}
    cursor = 0
    cur_line = 1
    for blk in blocks:
        name = blk.group(1)
        prefix = declarations[cursor : blk.end()]
        pieces.append(prefix)
        cur_line += prefix.count("\n")

        head, sep, proof = blk.group(0).partition(":=")
        old_frag, new_frag = SEMANTIC_MUTATIONS[name]
        require(old_frag in head, f"Mutation target not found in {name}: {old_frag}")
        pos = head.rfind(old_frag)
        mutated_head = head[:pos] + new_frag + head[pos + len(old_frag) :]
        mutated_head = mutated_head.replace(f"theorem {name}", f"theorem {name}_mut", 1)
        mutated_decl = "\n" + mutated_head + sep + proof.rstrip() + "\n"
        start_line = cur_line + 1
        cur_line += mutated_decl.count("\n")
        locations[name] = range(start_line, cur_line + 1)
        pieces.append(mutated_decl)
        cursor = blk.end()
    pieces.append(declarations[cursor:])
    combined_mut_src = "".join(pieces)

    with tempfile.TemporaryDirectory(prefix="w56-lean-mut-") as tmp:
        mpath = Path(tmp) / "Mutations.lean"
        mpath.write_text(combined_mut_src, encoding="utf-8")
        mproc = subprocess.run(args + [str(mpath)], cwd=tmp, capture_output=True, text=True)

    combined = mproc.stdout + mproc.stderr
    require(
        "unexpected token" not in combined and "unknown identifier" not in combined,
        f"Syntax/identifier error in mutation harness:\n{combined[:2000]}",
    )
    err_lines = {int(n) for n in re.findall(r"Mutations\.lean:(\d+):\d+: error", combined)}
    killed = [name for name, rng in locations.items() if any(ln in rng for ln in err_lines)]
    stray = [ln for ln in err_lines if not any(ln in rng for rng in locations.values())]
    require(
        mproc.returncode == 1 and killed == names and not stray,
        f"Mutation kill mismatch: killed={len(killed)}/{len(names)} stray={stray}\n{combined[:2000]}",
    )

    out = {
        "file": LEAN_FILE.name,
        "namespace": NAMESPACE,
        "toolchain": "Lean 4.36.0",
        "version_banner": ver_str,
        "source_sha256": source_sha,
        "imports": imports,
        "sorry": sorries,
        "warnings": 0,
        "ground_decide_theorems": decides,
        "axioms_declared": axioms_decl,
        "axioms_used": [],
        "theorems": len(names),
        "axiom_free": len(names),
        "mutations_total": len(locations),
        "mutations_killed": len(killed),
        "theorem_names": names,
    }
    finite_tree(out, no_null=True)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify Lean proofs, axioms, and mutations against saved audit")
    args = parser.parse_args()

    res = audit_lean()
    RESULTS.mkdir(exist_ok=True)
    out_path = RESULTS / "lean_audit.json"
    encoded = dump_json(res)
    if args.check:
        saved = json.loads(out_path.read_bytes())
        require(saved["source_sha256"] == res["source_sha256"], "Lean source_sha256 drift")
        require(saved["theorems"] == res["theorems"] == res["mutations_killed"], "Lean theorem/mutation drift")
        require(saved["axioms_used"] == [] and res["axioms_used"] == [], "Lean axioms nonzero")
        print(
            f"Lean 4.36.0 --check PASSED: {res['theorems']}/{res['theorems']} theorems, "
            f"{res['mutations_killed']}/{res['theorems']} live semantic mutations killed, axioms=[]."
        )
        return

    out_path.write_bytes(encoded)
    print(
        f"Lean 4.36.0 audit complete: {res['theorems']}/{res['theorems']} parametric theorems, "
        f"{res['mutations_killed']}/{res['theorems']} live semantic mutations killed, "
        f"axioms=[], sha256={res['source_sha256']}."
    )


if __name__ == "__main__":
    main()
