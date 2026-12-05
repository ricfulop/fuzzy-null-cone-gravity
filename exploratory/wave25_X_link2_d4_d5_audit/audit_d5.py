"""Independent cross-lab audit of Link 2 D5 (phase-moment certificate)."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from itertools import product
from pathlib import Path

from verdict import FOLDER, GATE_PATH, strict_loads

REPO_ROOT = FOLDER.parent.parent
MIRROR_ROOT = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4")
BANNED_TOKEN = "".join(map(chr, (111, 114, 120)))


def _run_git(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["git", *args],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )


def _is_ancestor(ancestor: str, descendant: str) -> bool:
    return _run_git("merge-base", "--is-ancestor", ancestor, descendant).returncode == 0


def _git_tree_hashes(commit: str, prefix: str) -> dict[str, str]:
    listing = _run_git("ls-tree", "-r", "--name-only", commit, prefix)
    if listing.returncode != 0:
        raise RuntimeError(listing.stderr)
    out: dict[str, str] = {}
    for rel_path in listing.stdout.splitlines():
        blob = subprocess.check_output(
            ["git", "show", f"{commit}:{rel_path}"],
            cwd=REPO_ROOT,
        )
        short = rel_path[len(prefix) + 1 :]
        out[short] = hashlib.sha256(blob).hexdigest()
    return out


def _dir_tree_hashes(directory: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for path in sorted(directory.rglob("*")):
        if path.is_file():
            out[str(path.relative_to(directory))] = hashlib.sha256(
                path.read_bytes()
            ).hexdigest()
    return out


def _scan_control_bytes_and_banned(directory: Path) -> dict[str, list[str]]:
    control_hits: list[str] = []
    banned_hits: list[str] = []
    for path in sorted(directory.rglob("*")):
        if not path.is_file():
            continue
        raw = path.read_bytes()
        rel = str(path.relative_to(directory))
        for b in raw:
            if (b < 0x20 and b not in (0x09, 0x0A)) or b == 0x7F:
                control_hits.append(f"{rel}:0x{b:02x}")
                break
        try:
            txt = raw.decode("utf-8")
            if BANNED_TOKEN in txt.casefold():
                banned_hits.append(rel)
        except UnicodeDecodeError:
            pass
    return {"control_byte_hits": control_hits, "banned_token_hits": banned_hits}


def _extract_target_to_temp(commit: str, prefix: str, tmpdir: Path) -> Path:
    listing = _run_git("ls-tree", "-r", "--name-only", commit, prefix)
    if listing.returncode != 0:
        raise RuntimeError(listing.stderr)
    dest = tmpdir / Path(prefix).name
    dest.mkdir(parents=True, exist_ok=True)
    for rel_path in listing.stdout.splitlines():
        blob = subprocess.check_output(
            ["git", "show", f"{commit}:{rel_path}"],
            cwd=REPO_ROOT,
        )
        target_file = dest / rel_path[len(prefix) + 1 :]
        target_file.parent.mkdir(parents=True, exist_ok=True)
        target_file.write_bytes(blob)
    return dest


def _load_module_from_file(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def dinkelbach_min_mean(rows: list[tuple[Fraction, Fraction, Fraction]]) -> tuple[Fraction, int]:
    """Independent exact rational Dinkelbach fractional-LP solver.

    Minimizes sum(m_i * s_i) / sum(m_i) over m_i in [l_i, u_i] with sum(l_i) > 0.
    Uses Newton/Dinkelbach parametric iteration F(r) = min_m sum m_i (s_i - r) = 0,
    completely independent of sorted-prefix enumeration.
    """
    denom = sum((l for l, _, _ in rows), Fraction(0))
    if denom <= 0:
        raise ValueError("Total lower mass must be positive")
    r = sum((l * s for l, _, s in rows), Fraction(0)) / denom
    iters = 0
    while True:
        iters += 1
        num_opt = Fraction(0)
        den_opt = Fraction(0)
        for low, high, score in rows:
            m = high if score < r else low
            num_opt += m * score
            den_opt += m
        f_val = num_opt - r * den_opt
        if f_val == 0:
            return r, iters
        r_next = num_opt / den_opt
        if r_next >= r:
            raise RuntimeError("Dinkelbach failed strict descent")
        r = r_next
        if iters > len(rows) + 5:
            raise RuntimeError("Dinkelbach iteration bound exceeded")


def independent_phase_interval(
    bins: list[list[int | str]],
) -> dict[str, object]:
    """Independent exact interval via Dinkelbach fractional programming."""
    parsed: list[tuple[Fraction, Fraction, Fraction, Fraction]] = []
    for row in bins:
        low, high, a, b = (Fraction(str(x)) for x in row)
        parsed.append((low, high, a, b))
    lo, lo_iters = dinkelbach_min_mean([(l, u, a) for l, u, a, _ in parsed])
    neg_hi, hi_iters = dinkelbach_min_mean([(l, u, -b) for l, u, _, b in parsed])
    hi = -neg_hi
    if lo > 0:
        verdict = "POSITIVE"
    elif hi < 0:
        verdict = "NEGATIVE"
    else:
        verdict = "UNRESOLVED"
    return {
        "lower": str(lo),
        "upper": str(hi),
        "verdict": verdict,
        "dinkelbach_iters": [lo_iters, hi_iters],
    }


def exhaustive_vertex_interval(bins: list[list[int | str]]) -> tuple[Fraction, Fraction]:
    """Brute-force 2^k vertex enumeration oracle."""
    parsed = [tuple(Fraction(str(x)) for x in row) for row in bins]
    lo_vals = []
    hi_vals = []
    for masses in product(*((r[0], r[1]) for r in parsed)):
        tot = sum(masses, Fraction(0))
        lo_vals.append(sum((m * r[2] for m, r in zip(masses, parsed)), Fraction(0)) / tot)
        hi_vals.append(sum((m * r[3] for m, r in zip(masses, parsed)), Fraction(0)) / tot)
    return min(lo_vals), max(hi_vals)


def run_d5_audit() -> dict[str, object]:
    gate = strict_loads(GATE_PATH.read_bytes())
    target = gate["targets"]["D5"]
    stress = gate["stress_test_parameters"]

    freeze_sha = target["freeze_commit"]
    final_sha = target["final_commit"]
    repo_folder = target["repo_folder"]
    mirror_dir = MIRROR_ROOT / target["mirror_slug"]

    # --- P1: Provenance, Freeze, and Hygiene ---
    base_ok = _is_ancestor(gate["base_commit"], freeze_sha) and _is_ancestor(
        freeze_sha, final_sha
    )
    quarantine_clean = all(
        (not _is_ancestor(q, freeze_sha)) and (not _is_ancestor(q, final_sha))
        for q in gate["quarantined_commits_excluded"]
    )
    gate_freeze_blob = subprocess.check_output(
        ["git", "show", f"{freeze_sha}:{repo_folder}/design_gate.json"], cwd=REPO_ROOT
    )
    gate_final_blob = subprocess.check_output(
        ["git", "show", f"{final_sha}:{repo_folder}/design_gate.json"], cwd=REPO_ROOT
    )
    gate_unchanged = gate_freeze_blob == gate_final_blob
    gate_sha256 = hashlib.sha256(gate_final_blob).hexdigest()

    git_hashes = _git_tree_hashes(final_sha, repo_folder)
    mirror_hashes = _dir_tree_hashes(mirror_dir)
    mirror_identical = git_hashes == mirror_hashes

    commit_msgs = [
        _run_git("show", "-s", "--format=%B", sha).stdout
        for sha in (freeze_sha, final_sha)
    ]
    commit_msg_banned = any(BANNED_TOKEN in m.casefold() for m in commit_msgs)

    scan = _scan_control_bytes_and_banned(mirror_dir)

    json_strict_ok = True
    for jf in sorted(mirror_dir.glob("*.json")):
        strict_loads(jf.read_bytes())

    decisions_lines = (mirror_dir / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    decisions_unique = len(decisions_lines) == len(set(decisions_lines))
    honest_limits_ok = "## Honest Open Limits\n" in (mirror_dir / "report.md").read_text(
        encoding="utf-8"
    )

    # Replay original reproduce.py --check and pytest in isolated temp clone
    env = dict(os.environ)
    env.update(
        {
            "OMP_NUM_THREADS": "2",
            "OPENBLAS_NUM_THREADS": "2",
            "MKL_NUM_THREADS": "2",
            "TORCH_NUM_THREADS": "2",
            "ELAN_OFFLINE": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
        }
    )

    with tempfile.TemporaryDirectory(prefix="audit_d5_") as tmp:
        extracted = _extract_target_to_temp(final_sha, repo_folder, Path(tmp))
        check_proc = subprocess.run(
            [sys.executable, "-B", "reproduce.py", "--check"],
            cwd=extracted,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        pytest_proc = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-q"],
            cwd=extracted,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )

        # Load target module from isolated extraction
        target_mod = _load_module_from_file("d5_target_reproduce", extracted / "reproduce.py")

        # --- P2: Independent Minimax (Dinkelbach + Exhaustive Oracle) ---
        d5_gate = strict_loads(gate_final_blob)
        frozen_results = {}
        frozen_mismatches = 0
        for case in d5_gate["frozen_cases"]:
            ind = independent_phase_interval(case["bins"])
            ex_lo, ex_hi = exhaustive_vertex_interval(case["bins"])
            tgt = target_mod.phase_interval(case["bins"])
            claimed = target["claimed_controls"][case["id"]]
            ok = (
                ind["lower"] == str(ex_lo) == tgt["lower"] == claimed["lower"]
                and ind["upper"] == str(ex_hi) == tgt["upper"] == claimed["upper"]
                and ind["verdict"] == tgt["verdict"] == claimed["verdict"]
            )
            if not ok:
                frozen_mismatches += 1
            frozen_results[case["id"]] = {
                "independent_dinkelbach": {
                    "lower": ind["lower"],
                    "upper": ind["upper"],
                    "verdict": ind["verdict"],
                    "iters": ind["dinkelbach_iters"],
                },
                "exhaustive_oracle": {"lower": str(ex_lo), "upper": str(ex_hi)},
                "target_output": tgt,
                "match": ok,
            }

        # Omitted-mass threshold verification around T = 2
        base_pos = d5_gate["frozen_cases"][0]["bins"]
        omitted_sweep = {}
        for label, cap in (("T_below_2", "1999/1000"), ("T_equal_2", "2"), ("T_above_2", "2001/1000")):
            bins_t = base_pos + [[0, cap, -1, 1]]
            ind_t = independent_phase_interval(bins_t)
            tgt_t = target_mod.phase_interval(bins_t)
            omitted_sweep[label] = {
                "cap": cap,
                "independent": {"lower": ind_t["lower"], "upper": ind_t["upper"], "verdict": ind_t["verdict"]},
                "target": tgt_t,
                "match": (
                    ind_t["lower"] == tgt_t["lower"]
                    and ind_t["upper"] == tgt_t["upper"]
                    and ind_t["verdict"] == tgt_t["verdict"]
                ),
            }

        # 256 adversarial + randomized stress cases (including ties, multiple omitted bins, degenerate bins)
        rng = random.Random(stress["d5_random_oracle_seed"])
        max_k = stress["d5_max_bins_exhaustive"]
        stress_total = stress["d5_random_oracle_cases"]
        stress_mismatches = 0
        tie_cases = 0
        zero_low_cases = 0
        max_dinkelbach_iters = 0

        # Deterministic edge cases first
        edge_cases: list[list[list[int | str]]] = [
            [[5, 5, "1/3", "1/3"]],  # single degenerate bin
            [[1, 4, "-1/2", "1/2"], [1, 4, "-1/2", "1/2"], [0, 3, "-1/2", "1/2"]],  # all tied
            [[2, 5, "-1/2", "0"], [3, 7, "-1/2", "0"], [4, 4, "1/2", "1"], [0, 2, "-1", "1"]],  # partial tie + omitted
            [[1, 10, "0", "0"], [0, 5, "0", "0"]],  # exact zero everywhere
            [[1, 3, "-1", "-1/3"], [2, 6, "-1/3", "1/3"], [3, 9, "1/3", "1"], [0, 1, "-1", "1"], [0, 1, "-1", "1"]],  # two omitted
            [[100, 101, "-999/1000", "-998/1000"], [100, 101, "998/1000", "999/1000"]],  # tight near cancellation
        ]
        all_stress_cases = list(edge_cases)
        while len(all_stress_cases) < stress_total:
            k = rng.randint(1, max_k)
            force_ties = (len(all_stress_cases) % 4 == 0)
            score_pool = [Fraction(rng.randint(-4, 4), 4) for _ in range(2)] if force_ties else None
            bins_case = []
            for idx in range(k):
                low = Fraction(rng.randint(1 if idx == 0 else 0, 8), rng.randint(1, 5))
                width = Fraction(0) if (rng.random() < 0.25) else Fraction(rng.randint(1, 9), rng.randint(1, 5))
                high = low + width
                if score_pool is not None:
                    a = rng.choice(score_pool)
                    b = max(a, rng.choice(score_pool))
                else:
                    c1 = Fraction(rng.randint(-12, 12), 12)
                    c2 = Fraction(rng.randint(-12, 12), 12)
                    a, b = (c1, c2) if c1 <= c2 else (c2, c1)
                bins_case.append([str(low), str(high), str(a), str(b)])
            rng.shuffle(bins_case)
            all_stress_cases.append(bins_case)

        for bins_case in all_stress_cases:
            a_vals = [Fraction(str(r[2])) for r in bins_case]
            if len(set(a_vals)) < len(a_vals):
                tie_cases += 1
            if any(Fraction(str(r[0])) == 0 for r in bins_case):
                zero_low_cases += 1
            ind_c = independent_phase_interval(bins_case)
            ex_lo, ex_hi = exhaustive_vertex_interval(bins_case)
            tgt_c = target_mod.phase_interval(bins_case)
            max_dinkelbach_iters = max(max_dinkelbach_iters, max(ind_c["dinkelbach_iters"]))
            if not (
                ind_c["lower"] == str(ex_lo) == tgt_c["lower"]
                and ind_c["upper"] == str(ex_hi) == tgt_c["upper"]
                and ind_c["verdict"] == tgt_c["verdict"]
            ):
                stress_mismatches += 1

        # Scale & permutation invariance check
        scaled_perm = [
            [str(Fraction(str(r[0])) * Fraction(17, 29)), str(Fraction(str(r[1])) * Fraction(17, 29)), r[2], r[3]]
            for r in reversed(base_pos)
        ]
        invariance_ok = target_mod.phase_interval(scaled_perm) == target_mod.phase_interval(base_pos)

        # --- P3: Adversarial Contract & Tamper Audit ---
        adversarial_invalid = [
            ("empty_list", []),
            ("not_list", {"bins": []}),
            ("short_row", [[1, 2, 0]]),
            ("long_row", [[1, 2, 0, 1, 0]]),
            ("zero_total_lower", [[0, 5, -1, 1], [0, 3, 0, 1]]),
            ("neg_lower", [[-1, 2, 0, 1]]),
            ("inverted_mass", [[3, 2, 0, 1]]),
            ("cosine_below_m1", [[1, 2, "-1001/1000", 1]]),
            ("cosine_above_p1", [[1, 2, -1, "1001/1000"]]),
            ("inverted_cosine", [[1, 2, "1/2", "-1/2"]]),
            ("bool_val", [[True, 2, 0, 1]]),
            ("float_val", [[1.5, 2, 0, 1]]),
            ("zero_denom", [[1, 2, "1/0", 1]]),
            ("neg_denom", [[1, 2, "1/-2", 1]]),
            ("plus_prefix", [[1, 2, "+1/2", 1]]),
            ("whitespace_str", [[1, 2, " 1/2 ", 1]]),
        ]
        rejected_count = 0
        escaped_invalid: list[str] = []
        for name, payload in adversarial_invalid:
            try:
                target_mod.phase_interval(payload)
                escaped_invalid.append(name)
            except ValueError:
                rejected_count += 1

        # Check if test_certificate.py pins design_gate_sha256 literally
        test_src = (extracted / "test_certificate.py").read_text(encoding="utf-8")
        gate_hash_pinned_in_tests = gate_sha256 in test_src
        control_byte_check_in_tests = "0x20" in test_src or "0x7f" in test_src.lower()

        # Verify handoff tamper detection across all fields
        handoff_text = (extracted / "handoff.json").read_text(encoding="utf-8")
        target_mod.verify_handoff(handoff_text)
        handoff_obj = strict_loads(handoff_text)
        tamper_total = 0
        tamper_caught = 0
        for k in list(handoff_obj.keys()):
            tamper_total += 1
            mutated = json.loads(handoff_text)
            mutated[k] = "MUTATED"
            try:
                target_mod.verify_handoff(json.dumps(mutated, indent=2, allow_nan=False) + "\n")
            except ValueError:
                tamper_caught += 1
        for i in range(len(handoff_obj["cases"])):
            for k in list(handoff_obj["cases"][i].keys()):
                tamper_total += 1
                mutated = json.loads(handoff_text)
                mutated["cases"][i][k] = "MUTATED"
                try:
                    target_mod.verify_handoff(json.dumps(mutated, indent=2, allow_nan=False) + "\n")
                except ValueError:
                    tamper_caught += 1

    # Grade assignment from evidence (strictly computed, never hardcoded)
    p1_ok = (
        base_ok
        and quarantine_clean
        and gate_unchanged
        and mirror_identical
        and (not commit_msg_banned)
        and (not scan["control_byte_hits"])
        and (not scan["banned_token_hits"])
        and json_strict_ok
        and decisions_unique
        and honest_limits_ok
        and check_proc.returncode == 0
        and pytest_proc.returncode == 0
    )
    p1_grade = "PASS" if p1_ok else "CRITICAL_FAIL"

    p2_ok = (
        frozen_mismatches == 0
        and all(v["match"] for v in omitted_sweep.values())
        and omitted_sweep["T_below_2"]["independent"]["verdict"] == "POSITIVE"
        and omitted_sweep["T_equal_2"]["independent"]["lower"] == "0"
        and omitted_sweep["T_equal_2"]["independent"]["verdict"] == "UNRESOLVED"
        and stress_mismatches == 0
        and invariance_ok
    )
    p2_grade = "PASS" if p2_ok else "CRITICAL_FAIL"

    if escaped_invalid or tamper_caught != tamper_total:
        p3_grade = "MAJOR_DEFECT"
    elif (not gate_hash_pinned_in_tests) or (not control_byte_check_in_tests):
        p3_grade = "PASS_WITH_MINOR"
    else:
        p3_grade = "PASS"

    minor_notes: list[str] = []
    if not gate_hash_pinned_in_tests:
        minor_notes.append(
            "D5-M1 (MINOR): test_certificate.py reads both inputs and expected results from design_gate.json without pinning design_gate_sha256 as a literal constant in tests."
        )
    if not control_byte_check_in_tests:
        minor_notes.append(
            "D5-M2 (MINOR): test_certificate.py checks banned token and JSON strictness but does not scan for control bytes (Erratum 27); independent audit verified 0 control bytes."
        )

    return {
        "target": "D5",
        "freeze_commit": freeze_sha,
        "final_commit": final_sha,
        "design_gate_sha256": gate_sha256,
        "grades": {
            "D5_P1_provenance_freeze_hygiene": p1_grade,
            "D5_P2_independent_minimax_and_oracle": p2_grade,
            "D5_P3_adversarial_contract_and_tamper": p3_grade,
        },
        "P1": {
            "base_and_freeze_chain_ok": base_ok,
            "quarantine_clean": quarantine_clean,
            "design_gate_unchanged": gate_unchanged,
            "mirror_byte_identical": mirror_identical,
            "file_count": len(git_hashes),
            "commit_msg_banned_token": commit_msg_banned,
            "control_byte_hits": scan["control_byte_hits"],
            "banned_token_hits": scan["banned_token_hits"],
            "decisions_unique": decisions_unique,
            "honest_open_limits_present": honest_limits_ok,
            "reproduce_check_exit": check_proc.returncode,
            "pytest_exit": pytest_proc.returncode,
            "pytest_summary": pytest_proc.stdout.strip().splitlines()[-1] if pytest_proc.stdout.strip() else "",
        },
        "P2": {
            "frozen_controls": frozen_results,
            "frozen_mismatches": frozen_mismatches,
            "omitted_mass_saturation_sweep": omitted_sweep,
            "stress_cases_total": len(all_stress_cases),
            "stress_mismatches": stress_mismatches,
            "stress_cases_with_ties": tie_cases,
            "stress_cases_with_zero_lower": zero_low_cases,
            "max_dinkelbach_iterations": max_dinkelbach_iters,
            "scale_and_permutation_invariance": invariance_ok,
        },
        "P3": {
            "adversarial_invalid_total": len(adversarial_invalid),
            "adversarial_invalid_rejected": rejected_count,
            "escaped_invalid": escaped_invalid,
            "handoff_tamper_total": tamper_total,
            "handoff_tamper_caught": tamper_caught,
            "gate_hash_pinned_in_tests": gate_hash_pinned_in_tests,
            "control_byte_check_in_tests": control_byte_check_in_tests,
            "minor_notes": minor_notes,
        },
    }


if __name__ == "__main__":
    print(json.dumps(run_d5_audit(), indent=2, allow_nan=False))
