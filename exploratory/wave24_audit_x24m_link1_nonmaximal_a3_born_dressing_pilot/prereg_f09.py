"""F09: can the history show that 24M's verdict code did not change after the results were seen?

Reads the 24M branch with `git show` only.  Records, per commit, the blob ids of verdict.py,
pilot/checks.json and pilot/cut_inventory.json, the diff of verdict.py between the measurement
commit and the result commit, and evaluates the two N2 predicates (re-implemented here from the
diff, not imported) on the committed measurements, plus the empty-dict probe that separates them.
"""
import json
import subprocess

import common as c

FILES = ("verdict.py", "pilot/checks.json", "pilot/cut_inventory.json", "design_gate.json")
NAMED = ("complete_single_minus_finite_cut", "rational_remainder_certified_or_proven_local",
         "common_finite_transfer_conversion_certified", "dressed_nonmaximal_contact_columns_certified")


def git(*args):
    return subprocess.run(["git", *args], cwd=c.REPO, capture_output=True, text=True, check=False)


def blob(commit, rel):
    r = git("rev-parse", f"{commit}:{c.DIR_24M}/{rel}")
    return r.stdout.strip() if r.returncode == 0 else None


def n2_old(checks):
    return all(checks.values())


def n2_new(checks):
    return all(checks.get(k) is True for k in NAMED)


def main():
    commits = {}
    for label, sha in c.C24M.items():
        meta = git("show", "-s", "--format=%cI%x09%s", sha).stdout.strip().split("\t")
        commits[label] = {"sha": sha, "committed": meta[0], "subject": meta[1],
                          "blobs": {f: blob(sha, f) for f in FILES}}
    diff = git("diff", c.C24M["controls"], c.C24M["results"], "--", f"{c.DIR_24M}/verdict.py").stdout
    added = [ln[1:] for ln in diff.splitlines() if ln.startswith("+") and not ln.startswith("+++")]
    removed = [ln[1:] for ln in diff.splitlines() if ln.startswith("-") and not ln.startswith("---")]
    checks = json.loads(git("show", f"{c.C24M['controls']}:{c.DIR_24M}/pilot/checks.json").stdout)
    rc = checks["N2"]["cut_requirements"]["remainder_checks"]
    d14 = [ln for ln in git("show", f"{c.C24M['results']}:{c.DIR_24M}/decisions.tsv").stdout.splitlines()
           if ln.startswith("D14")]
    b = {k: v["blobs"] for k, v in commits.items()}
    return {
        "commits": commits,
        "verdict_absent_at_gate": b["gate"]["verdict.py"] is None,
        "verdict_first_commit_is_measurement_commit": b["gate"]["verdict.py"] is None
        and b["controls"]["verdict.py"] is not None and b["controls"]["pilot/checks.json"] is not None,
        "verdict_changed_after_measurements": b["controls"]["verdict.py"] != b["results"]["verdict.py"],
        "measurements_unchanged_controls_to_results": b["controls"]["pilot/checks.json"] == b["results"]["pilot/checks.json"],
        "verdict_diff": {"removed": removed, "added": added},
        "remainder_checks_measured": rc,
        "n2_certified_old_predicate": n2_old(rc), "n2_certified_new_predicate": n2_new(rc),
        "verdict_effect_on_measured_data": "none" if n2_old(rc) == n2_new(rc) else "flips",
        "empty_checks_probe": {"old_predicate": n2_old({}), "new_predicate": n2_new({})},
        "edit_direction": "fail-closed (old predicate passes N2 on an empty check set; new one does not)",
        "D14_text": d14,
        "D14_discloses_post_measurement_edit": any("edit" in ln.lower() or "amend" in ln.lower() for ln in d14),
    }


if __name__ == "__main__":
    c.write_json("results/prereg_f09.json", main())
