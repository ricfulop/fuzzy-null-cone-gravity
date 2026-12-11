"""Exercise untouched target validation in a disposable single-branch clone."""
from copy import deepcopy
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

TARGET = "exploratory/wave56_b2_edge_mode_lorentz"
BASE = "42f5bde5fddc7a2c325381e58d131728b76ce496"
INVALID = "INVALID_FAIL_CLOSED"
ENV = os.environ | dict(PYTHONDONTWRITEBYTECODE="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",
                        OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")


def launch(args, cwd):
    return subprocess.run(args, cwd=cwd, capture_output=True, text=True, env=ENV, check=False)


def python(root, *args):
    return launch([sys.executable, "-B", "-W", "error", *args], root)


def module(path):
    spec = importlib.util.spec_from_file_location("untouched_target_gate", path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def fixture_evidence(gate, root):
    out = []
    original = gate.parse((root / "results/evidence.json").read_bytes())
    count = ("counts", "lean_theorems")
    metric = ("metrics", "e3b_clock_3d_covariant", "headroom_all15_max_rel")
    variants = [
        ("true_count", count, True), ("false_count", count, False),
        ("true_norm", metric, True), ("false_norm", metric, False),
        ("nan_norm", metric, float("nan")), ("positive_inf_norm", metric, float("inf")),
        ("negative_inf_norm", metric, -float("inf")),
        ("leading_space_norm", metric, " 0.0001"), ("trailing_space_norm", metric, "0.0001 "),
        ("negative_norm", metric, -1.0), ("negative_count", count, -1),
        ("float_count", count, 30.0), ("string_count", count, "30"),
        ("nested_extra", ("metrics", "e3b_clock_3d_covariant", "forged"), 1),
        ("extra_count", ("counts", "forged"), 1),
        ("uppercase_digest", ("digests", next(iter(gate.DIGEST_FILES))), "A"*64),
        ("bad_digest", ("digests", next(iter(gate.DIGEST_FILES))), "0"*64),
        ("out_of_range_stress", ("metrics", "inv1_baseline", "stress_norm"), 100),
        ("out_of_range_e3a_boundary", ("metrics", "e3a_clock_1d", "commutator_boundary_spike_ratio"), 2),
        ("altered_flux_split", ("metrics", "inv1_baseline", "flux0_dim"), 255),
        ("valid_number_string_changes_metric", metric, "0"),
        ("selected_metric_forged_same_verdict", metric, 0),
        ("forged_full_escape_operator", ("metrics", "e3b_clock_3d_covariant", "full_op_norm_max_rel"), 0),
    ]
    for name, address, value in variants:
        doc = deepcopy(original)
        at = doc
        for key in address[:-1]:
            at = at[key]
        at[address[-1]] = value
        result = gate.classify(doc, base_dir=root)
        out.append(dict(name=name, layer="classifier", accepted=result != INVALID, result=result))
    source = (root / "results/evidence.json").read_text()
    for name, raw in [
        ("duplicate_root", source.replace('"counts": {', '"counts": {}, "counts": {', 1)),
        ("duplicate_nested", source.replace('"lean_theorems": 30', '"lean_theorems": 30, "lean_theorems": 30', 1)),
        ("nonfinite_literal", source.replace('"lean_theorems": 30', '"lean_theorems": NaN', 1)),
        ("overflow_literal", source.replace('"lean_theorems": 30', '"lean_theorems": 1e9999', 1)),
    ]:
        if raw == source:
            raise RuntimeError(f"fixture did not alter source {name}")
        try:
            result = gate.classify(gate.parse(raw), base_dir=root)
        except ValueError:
            result = INVALID
        out.append(dict(name=name, layer="parser+classifier", accepted=result != INVALID, result=result))
    return out


def rewrite(root, path, editor):
    p = root / "results" / path
    doc = json.loads(p.read_text())
    editor(doc)
    p.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n")


def rehash(gate, root, path=None, edit_metrics=False, verdict_extra=False):
    ep = root / "results/evidence.json"
    vp = root / "results/verdict.json"
    doc = gate.parse(ep.read_bytes())
    for key, rel in gate.DIGEST_FILES.items():
        if rel == "results/" + str(path):
            doc["digests"][key] = hashlib.sha256((root / rel).read_bytes()).hexdigest()
    if edit_metrics:
        doc["metrics"]["e3b_clock_3d_covariant"]["headroom_all15_max_rel"] = 0
    ep.write_bytes(gate.dump_json(doc))
    vd = gate.parse(vp.read_bytes())
    vd["evidence_sha256"] = hashlib.sha256(ep.read_bytes()).hexdigest()
    if verdict_extra:
        vd["forged"] = "unchecked field"
    vp.write_bytes(gate.dump_json(vd))


def e1_unpicked(d):
    next(iter(d["shells"].values()))["forged_unpicked"] = -123


def e2_unpicked(d):
    row = next(iter(d["e2_3_entangling_deformations"].values()))
    row["full_shell_entangling_gen_ratio"] = -123


def e3_unpicked(d):
    d["e3b_clock_3d_covariant"]["covariant_3clock_sweep"][0]["obs_boostboost3_max_rel"] = -123


def lean_extra(d):
    d["forged"] = "unchecked field"


def pin_body(d):
    d["records"][0]["role"] = "bogus citation provenance"


def fig_extra(d):
    d["forged"] = "unchecked field"


def false_verdict(d):
    d["verdict"] = "EDGE_MODE_LORENTZ_ESCAPE_VERIFIED"


FILE_CASES = [
    ("e1_unpicked_unhashed", "e1_edge_modes.json", e1_unpicked, "pillar_e1_edge_modes.py", False),
    ("e1_unpicked_rehashed", "e1_edge_modes.json", e1_unpicked, "pillar_e1_edge_modes.py", True),
    ("e2_unpicked_rehashed", "e2_matter_covariant.json", e2_unpicked, "pillar_e2_matter_covariant.py", True),
    ("e3_unpicked_rehashed", "e3_observer_clock.json", e3_unpicked, "pillar_e3_observer_clock.py", True),
    ("lean_extra_rehashed", "lean_audit.json", lean_extra, "lean_cert.py", True),
    ("pin_role_rehashed", "gigalean_pins.json", pin_body, "gigalean_pins.py", True),
    ("figure_extra_rehashed", "figure_audit.json", fig_extra, "make_figures.py", True),
    ("verdict_false_claim", "verdict.json", false_verdict, "assemble_evidence.py", False),
]


def counterfactuals(gate, root):
    base = gate.parse((root / "results/evidence.json").read_bytes())
    edits = {
        "1": {"e1_edge_modes": ["t_odd_covariant_edge_rotboost_rel"]},
        "2": {"e2_matter_covariant": ["vector_rotboost_max_rel"]},
        "3": {"e3a_clock_1d": ["headroom_single_rel_min_rel"],
              "e3b_clock_3d_covariant": ["headroom_all15_max_rel"]},
    }
    out = []
    for label, remove in [("F0", ""), ("F1", "1"), ("F2", "2"), ("F3", "3"), ("F123", "123")]:
        doc = deepcopy(base)
        for k in remove:
            for group, keys in edits[k].items():
                for key in keys:
                    doc["metrics"][group][key] = 1
        out.append(dict(name=label, disabled=remove, verdict=gate.classify(doc, base_dir=root)))
    return out


def run(clone):
    git = lambda *args: subprocess.check_output(["git", *args], cwd=clone, text=True).strip()
    if git("rev-parse", "HEAD") != BASE or git("rev-parse", "--is-shallow-repository") != "false":
        raise RuntimeError("wrong fresh-clone baseline")
    root = clone / TARGET
    mirror = clone / "artifacts/wave56-b2-edge-mode-lorentz-2026-12-10"
    gate = module(root / "verdict.py")
    initial = python(root, "-m", "pytest", "-q", "-p", "no:cacheprovider")
    replay = python(root, "reproduce.py", "--check")
    if initial.returncode or replay.returncode:
        raise RuntimeError(initial.stdout + initial.stderr + replay.stdout + replay.stderr)
    test_count = int(re.search(r"(\d+) passed", initial.stdout).group(1))
    entries = fixture_evidence(gate, root)
    facts = counterfactuals(gate, root)
    for name, path, editor, checker, hash_it in FILE_CASES:
        with tempfile.TemporaryDirectory(prefix="wave56-b2-fixture-") as folder:
            loc = Path(folder) / "copy"
            shutil.copytree(root, loc)
            rewrite(loc, path, editor)
            if hash_it:
                rehash(gate, loc, path)
            classified = gate.classify(gate.parse((loc / "results/evidence.json").read_bytes()), base_dir=loc)
            check = python(loc, checker, "--check")
            assembled = check if checker == "assemble_evidence.py" else python(loc, "assemble_evidence.py", "--check")
            entries.append(dict(name=name, layer="isolated layers of reproduce.py",
                                accepted=classified != INVALID and check.returncode == 0 and assembled.returncode == 0,
                                classifier=classified, checker_rc=check.returncode, assembly_rc=assembled.returncode))
    for case in ("forged_evidence_rehashed", "forged_verdict_extra"):
        with tempfile.TemporaryDirectory(prefix="wave56-b2-fixture-") as folder:
            loc = Path(folder) / "copy"
            shutil.copytree(root, loc)
            rehash(gate, loc, edit_metrics=case == "forged_evidence_rehashed", verdict_extra=case == "forged_verdict_extra")
            result = python(loc, "assemble_evidence.py", "--check")
            entries.append(dict(name=case, layer="isolated assembly", accepted=result.returncode == 0,
                                assembly_rc=result.returncode))
    # A full verification against a locally committed hostile snapshot. Preserve
    # the target's verifier, frozen design and tests in both paths.
    undisturbed = git("rev-parse", "HEAD")
    for path, editor in [("e1_edge_modes.json", e1_unpicked), ("e2_matter_covariant.json", e2_unpicked),
                         ("e3_observer_clock.json", e3_unpicked), ("lean_audit.json", lean_extra)]:
        rewrite(root, path, editor)
        rehash(gate, root, path, edit_metrics=True, verdict_extra=True)
    shutil.copytree(root / "results", mirror / "results", dirs_exist_ok=True)
    git("add", str(root), str(mirror))
    git("-c", "user.name=Replay Fixture", "-c", "user.email=fixture@example.invalid",
        "commit", "-qm", "Exercise edited scientific evidence")
    hostile_full = python(root, "reproduce.py", "--check")
    entries.append(dict(name="composite_rehashed_full_portable_replay", layer="full reproduce.py",
                        accepted=hostile_full.returncode == 0, returncode=hostile_full.returncode))
    if hostile_full.returncode:
        entries[-1]["failed"] = "portable replay returned an error"
    git("reset", "--hard", undisturbed)
    design = root / "design_gate.json"
    original = design.read_bytes()
    modified = json.loads(original)
    modified["thresholds"]["escape_rel_tol"] = "3.0"
    design.write_text(json.dumps(modified))
    (mirror / "design_gate.json").write_bytes(design.read_bytes())
    git("add", str(design), str(mirror / "design_gate.json"))
    git("-c", "user.name=Replay Fixture", "-c", "user.email=fixture@example.invalid",
        "commit", "-qm", "Exercise altered frozen threshold")
    frozen_check = python(root, "reproduce.py", "--check")
    entries.append(dict(name="frozen_threshold_out_of_range", layer="full reproduce.py",
                        accepted=frozen_check.returncode == 0, returncode=frozen_check.returncode))
    git("reset", "--hard", undisturbed)
    target_output = [re.sub(r" \([\d.]+s\)", "", line) for line in replay.stdout.splitlines()
                     if " --check PASSED" in line or "portable verification PASSED" in line]
    return dict(base=BASE, fresh_clone_tests=test_count, fresh_clone_check=not replay.returncode,
                output=target_output, fixtures=entries, counterfactuals=facts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("clone", type=Path)
    output = run(parser.parse_args().clone.resolve())
    result = Path(__file__).parent / "results/hostile.json"
    result.write_text(json.dumps(output, sort_keys=True, indent=2) + "\n")
