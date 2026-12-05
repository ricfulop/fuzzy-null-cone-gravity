"""Probe voxel's E-Matrix short-range box with the cases used in the other lanes.

Read-only. Two classifiers are read from git, and each is hashed before it runs:
716d6fe (AMD-01 final) and 7806f3d (AMD-02 freeze, the one now in the scratch
mirror). Neither is read from the mirror, which moves. Each probe's bounds reach
the classifier as Python floats, which is what its strict loader gives for JSON
text (json.loads, no parse_float hook; the file has no Decimal). So each
exact-Decimal probe is passed as the float a consumer would receive.
"""

import hashlib
import json
import subprocess
import sys
import types
from pathlib import Path

sys.dont_write_bytecode = True

LANE = Path(__file__).resolve().parent
ARTIFACTS = Path.home() / ".local/share/openresearch/files/scratch-db17dab4"
FIXTURES = ARTIFACTS / "wave25-E-short-range-gravity-box-fixtures-2026-12-04.json"

# (commit, classifier path in that commit, SHA-256 of that file)
AUDITS = (
    (
        "716d6fe",
        "exploratory/wave25_E_link4_inverse_filter_matrix/classifier.py",
        "f0df5cf6b72a7d9cbc0e7c3574a7b84b4deda0950a0fa56d5f2db24d84ed0cd6",
    ),
    (
        "7806f3d",
        "exploratory/wave25_E_link4_inverse_filter_matrix/classifier.py",
        "e7221398a87fe396d459804125f3abb50b49eb123f6a20d2f895d80441361521",
    ),
)
FIXTURES_SHA256 = "7b17cade729cc999c50d8652cc5d0bb07ee877a44a76a756611eb0dd68f210db"

EXCLUDED = "EXCLUDED"
UNRESOLVED = "UNRESOLVED"
OPEN = "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"
TEMPLATE = "TEMPLATE_CHECK_REQUIRED"
RAISES = "ValueError"

FIXTURE_TO_VOXEL = {
    "contained": EXCLUDED,
    "partial_overlap": UNRESOLVED,
    "disjoint": OPEN,
}

# (id, alpha bounds as text, range bounds as text, outcome the registered rule gives).
# The first four are the probes basalt cited in #718; the rest are calcite's
# test parameters from test_short_range.py, plus the lambda <= 0 case from #816.
PROBES = (
    ("basalt_1_alpha_just_below_one", ("0.999999999999999999999", "0.999999999999999999999"), ("50", "50"), OPEN),
    ("basalt_2_lambda_just_above_100", ("1", "1"), ("100.0000000000000000001", "120"), OPEN),
    ("basalt_3_lambda_epsilon_above_38_6", ("1", "1"), ("38.60000000000000000001", "50"), EXCLUDED),
    ("basalt_4_repulsive_alpha", ("-5", "-5"), ("50", "50"), TEMPLATE),
    ("calcite_1_upper_edge_epsilon", ("1", "1"), ("50", "100.0000000000000000001"), UNRESOLVED),
    ("calcite_2_alpha_just_below_one", ("0.999999999999999999999", "1"), ("50", "50"), UNRESOLVED),
    ("calcite_4_lower_edge_exact", ("1", "1"), ("38.6", "50"), UNRESOLVED),
    ("calcite_5_closed_upper_edge", ("1", "1"), ("50", "100"), EXCLUDED),
    ("calcite_6_upper_edge_straddle", ("1", "1"), ("100", "120"), UNRESOLVED),
    ("calcite_7_both_axes_straddle", ("0.99", "2"), ("38.6", "120"), UNRESOLVED),
    ("calcite_8_below_lower_edge", ("1", "1"), ("20", "38.6"), OPEN),
    ("lambda_nonpositive", ("2.0", "2.0"), ("-50.0", "-50.0"), RAISES),
)


def pinned_fixtures():
    if hashlib.sha256(FIXTURES.read_bytes()).hexdigest() != FIXTURES_SHA256:
        raise ValueError(f"{FIXTURES} differs from the pinned version")
    return FIXTURES


def load_classifier(commit, path, sha256):
    source = subprocess.run(
        ["git", "-C", str(LANE), "show", f"{commit}:{path}"],
        check=True,
        capture_output=True,
    ).stdout
    if hashlib.sha256(source).hexdigest() != sha256:
        raise ValueError(f"{commit}:{path} differs from the pinned version")
    name = f"ematrix_classifier_{commit}"
    module = types.ModuleType(name)
    module.__file__ = f"{commit}:{path}"
    sys.modules[name] = module
    exec(compile(source, module.__file__, "exec"), module.__dict__)
    return module


def classify(module, alpha, lam):
    a_lo, a_hi = (float(x) for x in alpha)
    l_lo, l_hi = (float(x) for x in lam)
    try:
        result = module.classify_short_range_gravity(
            a_lo, a_hi, l_lo, l_hi, True, module.LEE_CONSTRUCTION_ID, True
        )
    except ValueError:
        return RAISES
    return result["status"]


def fixture_results(module):
    cases = json.loads(pinned_fixtures().read_text(encoding="utf-8"))["cases"]
    rows = []
    for case in cases:
        got = classify(module, case["alpha"], case["range_um"])
        want = FIXTURE_TO_VOXEL[case["expected"]]
        rows.append((case["id"], want, got))
    return rows


def guard_results(module):
    texts = (
        ("duplicate_key_first_order", '{"alpha": 1, "alpha": 2}'),
        ("duplicate_key_second_order", '{"alpha": 2, "alpha": 1}'),
        ("nan_token", '{"alpha": NaN}'),
    )
    out = []
    for name, text in texts:
        try:
            module.loads_strict_json(text)
            out.append((name, "accepted"))
        except Exception as error:  # the loader's rejection type is part of the result
            out.append((name, f"rejected ({type(error).__name__})"))
    return out


def main():
    modules = [(commit, load_classifier(commit, path, sha)) for commit, path, sha in AUDITS]
    print(f"{'case':36s} {'registered rule':38s} " + " ".join(f"{commit:38s}" for commit, _ in modules))
    failures = {commit: [] for commit, _ in modules}
    for case_id, alpha, lam, want in PROBES:
        cells = []
        for commit, module in modules:
            got = classify(module, alpha, lam)
            if got != want:
                failures[commit].append(case_id)
            cells.append(f"{got} {'ok' if got == want else 'FAIL'}")
        print(f"{case_id:36s} {want:38s} " + " ".join(f"{cell:38s}" for cell in cells))

    clean = True
    for commit, module in modules:
        rows = fixture_results(module)
        hits = sum(got == want for _, want, got in rows)
        clean = clean and hits == len(rows) and not failures[commit]
        print(f"{commit} fixtures: {hits}/{len(rows)} match the disposition map")
        for case_id, want, got in rows:
            if got != want:
                print(f"  FIXTURE MISMATCH {commit} {case_id}: want {want}, got {got}")
        for name, outcome in guard_results(module):
            print(f"{commit} guard {name}: {outcome}")
        print(f"{commit} probes failing: {len(failures[commit])} of {len(PROBES)}")
    return 0 if clean else 1


if __name__ == "__main__":
    sys.exit(main())
