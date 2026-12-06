"""Reproduce and check the W26-3D deliverable.

  python3 -B reproduce.py --check         custody, live recompute of B0/B1/B5-B7 and the
                                          SU(7)xSU(8) rho=100 racetrack point, verdict,
                                          Lean compile + axioms + mutations, hygiene, manifest
  python3 -B reproduce.py --check --full  also recompute every B2-B4 record
  python3 -B reproduce.py --build         rerun branches, verdict, Lean record, figure, manifest
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import mpmath as mp  # noqa: E402

RESULTS = LANE_DIR / "results"
FROZEN = ("design_gate.json", "verdict.py", "test_gate.py")
BANNED = chr(111) + chr(114) + chr(120)
HOST_PATTERNS = tuple("/" + d + "/" for d in ("Users", "home", "private", "tmp", "var/folders"))
TEXT_SUFFIXES = {".py", ".json", ".md", ".tsv", ".lean", ".txt", ".log"}
SKIP_DIRS = {"__pycache__", ".pytest_cache"}
MANIFEST_EXCLUDE = {"manifest.json"}
KEY_FLOATS = ("V0", "lambda_min", "re_S", "g_s", "min_im_tau")


def sha256_file(p: Path) -> str:
    with open(p, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def read_json(p: Path):
    from verdict import strict_json_loads
    with open(p, "r", encoding="utf-8") as fh:
        return strict_json_loads(fh.read())


def deliverable_files():
    out = []
    for p in sorted(LANE_DIR.rglob("*")):
        rel = p.relative_to(LANE_DIR)
        if any(part in SKIP_DIRS for part in rel.parts) or p.is_dir():
            continue
        out.append(p)
    return out


# ------------------------------------------------------------------ custody
def check_custody():
    cust = read_json(LANE_DIR / "custody.json")
    ok = True
    for name in FROZEN:
        if sha256_file(LANE_DIR / name) != cust["frozen_sha256"][name]:
            print(f"CUSTODY FAIL {name}")
            ok = False
    git_checked = False
    top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=LANE_DIR, capture_output=True, text=True)
    if top.returncode == 0:
        root = Path(top.stdout.strip())
        rel = LANE_DIR.relative_to(root).as_posix()
        for name in FROZEN:
            blob = subprocess.run(["git", "show", f"{cust['gate_commit']}:{rel}/{name}"], cwd=root,
                                  capture_output=True)
            if blob.returncode != 0 or hashlib.sha256(blob.stdout).hexdigest() != cust["frozen_sha256"][name]:
                print(f"CUSTODY FAIL git {name}")
                ok = False
        git_checked = True
    return ok, git_checked


# ------------------------------------------------------------------ recompute
def _close(a, b, rel=1e-9):
    if a is None or b is None:
        return a is b
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-300)


def compare_records(new, old):
    bad = []
    for k in KEY_FLOATS:
        if k in old and not _close(new.get(k), old.get(k)):
            bad.append(k)
    for k in ("vacuum_class", "n_negative_eigenvalues", "n_zero_eigenvalues", "obstruction_codes"):
        if k in old and new.get(k) != old.get(k):
            bad.append(k)
    if "mass_eigenvalues" in old:
        ev_n, ev_o = new["mass_eigenvalues"], old["mass_eigenvalues"]
        scale = max(abs(v) for v in ev_o) or 1.0
        if len(ev_n) != len(ev_o) or any(abs(a - b) > 1e-9 * scale for a, b in zip(ev_n, ev_o)):
            bad.append("mass_eigenvalues")
    return bad


def recompute(full=False):
    import branches as B
    mp.mp.dps = B.DPS
    stored = {r["branch_id"]: r for r in read_json(RESULTS / "branches.json")["branches"]}
    fns = [B.branch_B0, B.branch_B1, B.branch_B5, B.branch_B6, B.branch_B7]
    if full:
        fns += [B.branch_B2, B.branch_B3, B.branch_B4]
    fresh = []
    for fn in fns:
        fresh += fn()[0]
    if not full:
        model, a1, a2 = B.racetrack_model(7, 8, 100)
        s0 = mp.log(100 * a1 / a2) / (a1 - a2)
        pts = B.find_points(model, s0, [(0, mp.mpf("1.18")), (0, mp.mpf("1.3"))])
        for (s, t, a) in pts:
            x = B.reduced_point(model, s, mp.mpf(0), mp.mpf(a), t)
            rec, _ = B.point_record(f"B2_racetrack_sensitivity:SU7xSU8:rho100:t{mp.nstr(t, 6)}",
                                    "DFP_CLASS_0", model, x, [], False, "")
            rec["obstruction_codes"] = B.classify_codes(rec, ["MECHANISM_NOT_IN_MODEL"])
            fresh.append(rec)
    problems = []
    for rec in fresh:
        old = stored.get(rec["branch_id"])
        if old is None:
            problems.append((rec["branch_id"], "missing in stored results"))
            continue
        bad = compare_records(rec, old)
        if bad:
            problems.append((rec["branch_id"], bad))
    if full and len(fresh) != len(stored):
        problems.append(("count", f"{len(fresh)} fresh vs {len(stored)} stored"))
    return len(fresh), problems


# ------------------------------------------------------------------ hygiene
def pdf_fonts(p: Path):
    exe = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
    out = subprocess.run([exe, str(p)], capture_output=True, text=True)
    if out.returncode != 0:
        return None
    names = []
    for line in out.stdout.splitlines()[2:]:
        if line.strip():
            names.append(line.split()[0].split("+")[-1])
    return names


def png_dpi(p: Path):
    with open(p, "rb") as fh:
        data = fh.read()
    i = data.find(b"pHYs")
    if i < 0:
        return None
    x = int.from_bytes(data[i + 4:i + 8], "big")
    unit = data[i + 12]
    return round(x * 0.0254) if unit == 1 else None


def check_hygiene():
    issues = []
    for p in deliverable_files():
        rel = p.relative_to(LANE_DIR).as_posix()
        if BANNED in rel.lower():
            issues.append(f"banned token in path {rel}")
        with open(p, "rb") as fh:
            data = fh.read()
        if BANNED.encode() in data.lower():
            issues.append(f"banned token in {rel}")
        if p.suffix in TEXT_SUFFIXES:
            text = data.decode("utf-8")
            for pat in HOST_PATTERNS:
                if pat in text:
                    issues.append(f"host path {pat} in {rel}")
            if any(ord(ch) < 32 and ch not in "\n\t" for ch in text):
                issues.append(f"control byte in {rel}")
        if p.suffix == ".json":
            try:
                read_json(p)
            except Exception as exc:  # noqa: BLE001
                issues.append(f"strict JSON fail {rel}: {exc}")
        if p.suffix == ".pdf":
            fonts = pdf_fonts(p)
            if fonts is None or not fonts or any(f not in ("ArialMT", "Arial-BoldMT") for f in fonts):
                issues.append(f"PDF fonts not Arial-only in {rel}: {fonts}")
        if p.suffix == ".png" and png_dpi(p) != 300:
            issues.append(f"PNG dpi != 300 in {rel}")
    return issues


# ------------------------------------------------------------------ manifest
def build_manifest():
    files = {}
    for p in deliverable_files():
        rel = p.relative_to(LANE_DIR).as_posix()
        if rel in MANIFEST_EXCLUDE or rel.startswith("logs/"):
            continue
        files[rel] = sha256_file(p)
    return {"lane": "exploratory/wave26_3D_c2c_asym_orbifold_moduli_stab", "files_sha256": files}


def check_manifest():
    man = read_json(LANE_DIR / "manifest.json")
    cur = build_manifest()
    return [k for k in set(man["files_sha256"]) | set(cur["files_sha256"])
            if man["files_sha256"].get(k) != cur["files_sha256"].get(k)]


def write_json(obj, p: Path):
    with open(p, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(obj, indent=1, allow_nan=False, sort_keys=True) + "\n")


# ------------------------------------------------------------------ main
def check(full=False):
    from verdict import evaluate_from_file
    import lean_check
    ok = True
    cust_ok, git_checked = check_custody()
    print(f"custody: {'PASS' if cust_ok else 'FAIL'} (git blob check: {git_checked})")
    ok &= cust_ok
    n, problems = recompute(full=full)
    print(f"recompute: {n} records, {len(problems)} mismatches")
    for pr in problems:
        print("  ", pr)
    ok &= not problems
    v = evaluate_from_file(RESULTS / "branches.json")
    stored_v = read_json(RESULTS / "verdict.json")
    same = v["verdict"] == stored_v["verdict"] and v.get("obstruction_codes") == stored_v.get("obstruction_codes")
    print(f"verdict: {v['verdict']} (matches stored: {same})")
    ok &= same
    lean = lean_check.audit(full_mutations=True)
    stored_lean = read_json(RESULTS / "lean_certificate.json")
    lean_ok = lean["verified_pass"] and lean["lean_sha256"] == stored_lean["lean_sha256"]
    print(f"lean: {lean['theorem_count']} theorems, {lean['warnings']} warnings, sorry {lean['sorry_count']}, "
          f"mutations {lean['mutations_killed']}/{lean['mutations_total']} killed -> {'PASS' if lean_ok else 'FAIL'}")
    ok &= lean_ok
    issues = check_hygiene()
    print(f"hygiene: {len(issues)} issues")
    for i in issues:
        print("  ", i)
    ok &= not issues
    man = check_manifest()
    print(f"manifest: {len(man)} mismatches {sorted(man)[:5]}")
    ok &= not man
    print("CHECK", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def build():
    import branches
    import figures
    import lean_check
    from verdict import evaluate_from_file
    branches.main([])
    write_json(evaluate_from_file(RESULTS / "branches.json"), RESULTS / "verdict.json")
    lean_check.main(["--write"])
    figures.main()
    write_json(build_manifest(), LANE_DIR / "manifest.json")
    return 0


def main(argv):
    if "--build" in argv:
        return build()
    if "--manifest" in argv:
        write_json(build_manifest(), LANE_DIR / "manifest.json")
        return 0
    if "--check" in argv:
        return check(full="--full" in argv)
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
