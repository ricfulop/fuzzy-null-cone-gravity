"""Offline replay. The optional live pin step is audit.py --pins."""
import argparse
from hashlib import sha256
import math
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
from audit import HERE, proof_audit, read, write
from physics import BASE, CUTOFFS, b1, b2, b3
from verdict import classify


LANE = "exploratory/wave59_concept_b_4d_graviton_positivity"
MIRROR = "artifacts/wave59-concept-b-4d-graviton-positivity-2026-12-10"
FREEZE = "c6c118b2c02522ccbe99d9fc8da3cf19cb518066"
FROZEN = {
    "design_gate.json": "e1b5b371ac5ffea16de44ba0c5834ab3fa822383b61918ca4c4b769625372227",
    "verdict.py": "3d76ce0d177db4db1290d0ad43bf569c356a8e90b4d5386bcdcb04c92f9d6607",
    "tests/test_gate.py": "420754eb47dd7298eda344451121ea1179234605433bb07ace15e4d4a0b3214f",
}


def custody():
    """Validate owned history through a two-commit branch or a squash merge."""
    repo = Path(subprocess.check_output(
        ["git", "-C", str(HERE), "rev-parse", "--show-toplevel"], text=True).strip())

    def git(*args):
        return subprocess.check_output(["git", "-C", str(repo), *args])

    def exists(sha):
        return subprocess.run(["git", "-C", str(repo), "cat-file", "-e", sha+"^{commit}"],
                              stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0

    reachable = set(git("rev-list", "HEAD").decode().splitlines())
    if not exists(BASE) or BASE not in reachable:
        raise ValueError("pinned baseline not reachable")
    import json
    gate = json.loads((HERE / "design_gate.json").read_text())
    for sha in gate["forbidden_ancestors"]:
        if exists(sha) and sha in reachable:
            raise ValueError("forbidden ancestor: " + sha)
    frozen_paths = {root+"/"+path: digest for root in (LANE, MIRROR) for path, digest in FROZEN.items()}
    for path, digest in frozen_paths.items():
        if (sha256((repo/path).read_bytes()).hexdigest() != digest
                or sha256(git("show", "HEAD:"+path)).hexdigest() != digest):
            raise ValueError("frozen digest mismatch: " + path)
    commits = git("rev-list", BASE+"..HEAD", "--", LANE, MIRROR).decode().splitlines()
    task0_reachable = FREEZE in reachable
    if len(commits) != (2 if task0_reachable else 1):
        raise ValueError("unexpected number of owned commits")
    for commit in commits:
        touched = set(filter(None, git("diff-tree", "--root", "-r", "-m", "--no-commit-id",
                                      "--name-only", "--no-renames", "-z", commit).decode().split(chr(0))))
        if not touched or any(not path.startswith((LANE+"/", MIRROR+"/")) for path in touched):
            raise ValueError("out-of-scope owned commit: " + commit)
        if commit == FREEZE:
            if touched != set(frozen_paths) or git("rev-parse", FREEZE+"^").decode().strip() != BASE:
                raise ValueError("unexpected Task-0 diff or parent")
            for path, digest in frozen_paths.items():
                if sha256(git("show", FREEZE+":"+path)).hexdigest() != digest:
                    raise ValueError("unexpected Task-0 blob: " + path)
    def hashes(folder):
        return {str(p.relative_to(folder)): sha256(p.read_bytes()).digest()
                for p in folder.rglob("*") if p.is_file()}
    if hashes(repo/LANE) != hashes(repo/MIRROR):
        raise ValueError("lane and mirror differ")
    return task0_reachable, len(commits)


def assemble(tree, disk, cut, proof, pins):
    return {
        "schema": 1, "baseline": BASE, "W": 411,
        "regulators": ["R1", "R2", "R3", "R4"],
        "b1": {"spin_cap": 60, "mp_digits": tree["mp_digits"], "full_helicity": False,
               "continuum_mass": False, "all_spin": False, "two_sided": False,
               "full_crossing": False, "vs_margin": None,
               "negative_g2_margin": -tree["negative_g4_slack"],
               "finite_spin_fail": tree["j_le_2_ratio_deficit"] > 0},
        "b2": {"width_domain": [0.1, 1], "onset_domain": [1, 4],
               "no_narrow_poles": all(r["no_isolated_poles"] for r in disk["rows"]),
               "normalized_model": False, "full_class": False, "covered_witness": False,
               "strict_separation": None, "null_residual": None},
        "b3": {"cut_relative_error": cut["cut_max_relative_error"], "full_nonfactorized": False,
               "matching": False, "c2_unique": False, "reference_interval": [-1, 1],
               "prescription_table": [{"mIR": mu, "bounds": None} for mu in CUTOFFS]},
        "audit": {"lean_axiom_free": proof["theorems"], "lean_mutations": proof["mutations_killed"],
                  "gigalean_get_pins": pins["verified"], "paid_spend": 0,
                  "github_publication": False, "vbm_writes": pins["vbm_writes"]},
    }


def counterfactuals(tree, disk, cut):
    # A real polynomial contributes the same exact boundary increment on each side.
    import sympy as sy
    nu, delta_c = sy.symbols("nu delta_c", real=True)
    shift = delta_c * nu**2
    disconnected = [r["s_plus_u_cut"] - r["u_nonuniversal_cut"] for r in cut["rows"]]
    return {
        "F0_finite_spin_grid_without_tail": tree["finite"],
        "F1_restore_sampled_fixed_b": tree["sampled_tail"],
        "F2_remove_J_ge_4_and_other_high_spins": {
            "exact_pole_ratio_upper": tree["j_le_2_exact_upper"],
            "pass": tree["j_le_2_ratio_deficit"] <= 0},
        "F3_pole_from_disc_alone": {
            "tested": len(disk["rows"]),
            "fraction_max": max(r["first_smeared_pole_fraction_bessel_model"] for r in disk["rows"]),
            "asymptotic_fraction": 0},
        "F4_drop_crossed_nonuniversal": {"cuts": disconnected,
                                       "lost_term": cut["rows"][0]["u_nonuniversal_cut"]},
        "F5_shift_unmatched_subtraction": {"jump": str(sy.im(shift)),
                                         "real_shift_per_unit_at_nu_2": int(nu.subs(nu, 2)**2)},
        "F6_move_IR_scale": {"slope": cut["log_coefficient"],
                             "finite_crossed_change": cut["rows"][-1]["u_nonuniversal_cut"]
                             - cut["rows"][0]["u_nonuniversal_cut"]},
    }


def compare(expected, actual, location):
    if isinstance(actual, float) and isinstance(expected, float):
        if not math.isclose(expected, actual, rel_tol=1e-8, abs_tol=1e-10):
            raise ValueError(f"numerical replay mismatch: {location}: {expected} != {actual}")
    elif isinstance(actual, dict) and isinstance(expected, dict) and expected.keys() == actual.keys():
        for key in actual:
            compare(expected[key], actual[key], location + "." + key)
    elif isinstance(actual, list) and isinstance(expected, list) and len(actual) == len(expected):
        for index, (left, right) in enumerate(zip(expected, actual)):
            compare(left, right, f"{location}[{index}]")
    elif type(actual) is not type(expected) or actual != expected:
        raise ValueError(f"replay mismatch: {location}: {expected} != {actual}")


def inventory():
    return {str(path.relative_to(HERE)): sha256(path.read_bytes()).hexdigest()
            for path in sorted(HERE.rglob("*"))
            if path.is_file() and path.name != "manifest.json"}


def validate_saved_pins(pins):
    if pins["vbm_writes"] != 0 or pins["verified"] != len(pins["records"]) or pins["verified"] < 4:
        raise ValueError("incomplete saved declaration pins")
    for pin in pins["records"]:
        if pin["method"] != "GET" or pin["http_status"] != 200 or not pin["request"].startswith(
                "https://api.gigalean.org/"):
            raise ValueError("invalid pin provenance")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--seal", action="store_true")
    args = parser.parse_args()
    if args.seal:
        write("manifest", inventory())
        return
    if args.check:
        task0, commits = custody()
        print(f"task0_reachable={task0} owned_commits={commits}", flush=True)
        subprocess.run([sys.executable, str(HERE / "figures/build.py"), "--check"], check=True)
    pins = read("gigalean_pins")
    validate_saved_pins(pins)
    proof = proof_audit()
    tree, disk, cut = b1(), b2(), b3()
    evidence = assemble(tree, disk, cut, proof, pins)
    decision = classify(evidence)
    outputs = {"b1": tree, "b2": disk, "b3": cut, "lean_audit": proof,
               "counterfactuals": counterfactuals(tree, disk, cut), "evidence": evidence,
               "verdict": {"verdict": decision}}
    for name, result in outputs.items():
        if args.check:
            compare(read(name), result, name)
        else:
            write(name, result)
    if args.check:
        compare(read("manifest"), inventory(), "manifest")
    print(decision, "Lean", proof["theorems"], "mutations", proof["mutations_killed"],
          "archived HTTPS GET pins", pins["verified"])


if __name__ == "__main__":
    main()
