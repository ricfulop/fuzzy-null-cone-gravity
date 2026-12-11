"""Probe 1: Fresh-clone replay of PR 150 and 30-fixture hostile tamper suite.

Zero imports from exploratory/wave58_einstein_diamond_equivalence_relational/.
All target checks run in isolated temporary copies via subprocesses.
"""

from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parents[1]
TARGET_REL = "exploratory/wave58_einstein_diamond_equivalence_relational"
TARGET_DIR = REPO / TARGET_REL
TARGET_COMMIT = "f1f59cb8db1f9e1e2bd6727f11dfa33cc76028e6"
TARGET_VERDICT = "EINSTEIN_DIAMOND_PARTIALLY_CLOSED"
INVALID = "INVALID_FAIL_CLOSED"


def _subproc_env():
    env = dict(os.environ)
    elan_bin = str(Path.home() / ".elan/bin")
    path = env.get("PATH", "")
    if elan_bin not in path.split(os.pathsep):
        env["PATH"] = elan_bin + os.pathsep + path
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["VECLIB_MAXIMUM_THREADS"] = "1"
    return env


def run_fresh_clone_replay():
    with TemporaryDirectory(prefix="w58_pr150_replay_") as tmp:
        clone_dir = Path(tmp) / "repo"
        subprocess.run(
            ["git", "clone", "--no-hardlinks", str(REPO), str(clone_dir)],
            check=True,
            capture_output=True,
            text=True,
        )
        subprocess.run(
            ["git", "checkout", "--detach", TARGET_COMMIT],
            cwd=clone_dir,
            check=True,
            capture_output=True,
            text=True,
        )
        shallow = subprocess.check_output(
            ["git", "rev-parse", "--is-shallow-repository"],
            cwd=clone_dir,
            text=True,
        ).strip()
        head = subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=clone_dir,
            text=True,
        ).strip()
        lane = clone_dir / TARGET_REL
        env = _subproc_env()
        pt = subprocess.run(
            [sys.executable, "-B", "-m", "pytest", "-q", "-W", "error", "-p", "no:cacheprovider"],
            cwd=lane,
            capture_output=True,
            text=True,
            env=env,
        )
        rp = subprocess.run(
            [sys.executable, "-B", "reproduce.py", "--check"],
            cwd=lane,
            capture_output=True,
            text=True,
            env=env,
        )
        pt_lines = pt.stdout.strip().splitlines()
        pt_summary = pt_lines[-1] if pt_lines else ""
        m = re.search(r"(\d+)\s+passed", pt_summary)
        passed = int(m.group(1)) if m else 0
        return {
            "target_commit": TARGET_COMMIT,
            "clone_head": head,
            "is_shallow": shallow != "false",
            "pytest_returncode": pt.returncode,
            "pytest_passed": passed,
            "pytest_summary": pt_summary,
            "reproduce_returncode": rp.returncode,
            "reproduce_stdout": rp.stdout.strip().splitlines(),
            "reproduce_stderr": rp.stderr.strip().splitlines(),
        }


def run_standalone_verdict(lane_dir):
    driver = (
        "from pathlib import Path\n"
        "import verdict\n"
        "print(verdict.classify((Path('.') / 'results/evidence.json').read_bytes()))\n"
    )
    proc = subprocess.run(
        [sys.executable, "-B", "-c", driver],
        cwd=lane_dir,
        capture_output=True,
        text=True,
        env=_subproc_env(),
    )
    out = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else ""
    return {
        "returncode": proc.returncode,
        "verdict": out,
        "rejected": (out == INVALID) or (proc.returncode != 0),
    }


def run_reproduce_boundary(lane_dir, semantic_forged_inventory=False):
    """Run PR 150's reproduce.py verifier stages on an isolated tampered copy.

    When semantic_forged_inventory is False, executes the strict inventory/SHA-256
    boundary (classify + verify_inventory + verdict.json + compare). When True,
    bypasses only the outer archive digest lock (simulating a tampered build whose
    inventory.json was regenerated) to test whether reproduce.py's semantic checks
    still catch the tamper.
    """
    driver = (
        "import json, sys\n"
        "from pathlib import Path\n"
        "import common, reproduce\n"
        "from verdict import INVALID, classify, parse, require\n"
        f"forged_inv = {semantic_forged_inventory!r}\n"
        f"common.REPO = Path({str(REPO)!r})\n"
        "reproduce.REPO = common.REPO\n"
        "stage = 'classify_disk'\n"
        "try:\n"
        "    raw = (reproduce.HERE / 'results/evidence.json').read_bytes()\n"
        "    label = classify(raw)\n"
        "    require(label != INVALID, 'archived evidence rejected by frozen gate')\n"
        "    if not forged_inv:\n"
        "        stage = 'verify_inventory'\n"
        "        files = {p.relative_to(reproduce.HERE).as_posix() for p in reproduce.HERE.rglob('*') if p.is_file()}\n"
        "        reproduce.verify_inventory(files)\n"
        "    else:\n"
        "        stage = 'semantic_provenance_and_literature'\n"
        "        origin = reproduce.read('inputs/provenance.json')\n"
        "        require(origin.keys() == {'base', 'sha256'} and origin['base'] == reproduce.BASE, 'provenance identity')\n"
        "        from certify import PIN_PATH\n"
        "        expected = {reproduce.PHYSICS, reproduce.PHYSICS.replace('physics.py', 'results/physics.json'), PIN_PATH,\n"
        "                    'paper5/paper5_ncqg.tex', 'paper6_finite_lorentz_obstruction/paper6_ncqg.tex'}\n"
        "        require(origin['sha256'].keys() == expected, 'input provenance coverage')\n"
        "        for name, sha in origin['sha256'].items():\n"
        "            require(reproduce.digest(reproduce.git('show', f'{reproduce.BASE}:{name}')) == sha, f'git input digest {name}')\n"
        "        lit = reproduce.read('inputs/literature.json')\n"
        "        require(type(lit) is list and len(lit) == 7, 'literature inventory')\n"
        "        require(all(type(x) is dict and x.keys() == {'id', 'role'} and all(type(v) is str and v for v in x.values()) for x in lit), 'literature schema')\n"
        "    stage = 'verdict_archive'\n"
        "    archived = reproduce.read('results/verdict.json')\n"
        "    if not forged_inv:\n"
        "        require(archived == {'evidence_sha256': reproduce.digest(raw), 'verdict': label}, 'verdict archive')\n"
        "    else:\n"
        "        require(archived['verdict'] == label, 'verdict label mismatch')\n"
        "    stage = 'semantic_json_and_evidence'\n"
        "    d = reproduce.read('results/diamond.json')\n"
        "    b = reproduce.read('results/lorentz.json')\n"
        "    diag = reproduce.read('results/diagnostics.json')\n"
        "    lean = reproduce.read('results/lean.json')\n"
        "    pins = reproduce.read('results/pins.json')\n"
        "    figs = reproduce.read('results/figures.json')\n"
        "    reproduce.compare(reproduce.build_evidence(d, b), parse(raw), 'evidence')\n"
        "    require(lean['axioms'] == 0 and lean['sorries'] == 0 and lean['imports'] == 0 and lean['ground_decide'] == 0, 'lean counts')\n"
        "    require(len(lean['mutations_killed']) == 5, 'lean mutations')\n"
        "    require(pins['vbm_writes'] == 0 and all(r['axioms'] == 0 and r['sorries'] == 0 for r in pins['records']), 'pins counts')\n"
        "    require(all(v['pdf_rasters'] == 0 and v['svg_rasters'] == 0 for v in figs.values()), 'figures counts')\n"
        "    print(json.dumps({'rejected': False, 'stage': 'passed', 'label': label, 'error': ''}))\n"
        "except Exception as exc:\n"
        "    print(json.dumps({'rejected': True, 'stage': stage, 'label': '', 'error': type(exc).__name__ + ': ' + str(exc)}))\n"
    )
    proc = subprocess.run(
        [sys.executable, "-B", "-c", driver],
        cwd=lane_dir,
        capture_output=True,
        text=True,
        env=_subproc_env(),
    )
    if proc.returncode != 0 or not proc.stdout.strip():
        return {
            "rejected": True,
            "stage": "subprocess_error",
            "label": "",
            "error": (proc.stderr or proc.stdout).strip()[:240],
        }
    return json.loads(proc.stdout.strip().splitlines()[-1])


def make_fixtures():
    fixtures = []

    def add(name, group, description, mutator):
        fixtures.append((name, group, description, mutator))

    def ev_mut(path_keys, value):
        def _apply(lane):
            p = lane / "results/evidence.json"
            ev = json.loads(p.read_text())
            node = ev
            for k in path_keys[:-1]:
                node = node[k]
            node[path_keys[-1]] = value
            p.write_text(json.dumps(ev, indent=2, sort_keys=True) + "\n")
        return _apply

    def raw_ev_replace(old, new):
        def _apply(lane):
            p = lane / "results/evidence.json"
            text = p.read_text()
            assert old in text, (old, p)
            p.write_text(text.replace(old, new, 1))
        return _apply

    def json_mut(rel_path, updater):
        def _apply(lane):
            p = lane / rel_path
            doc = json.loads(p.read_text())
            updater(doc)
            p.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n")
        return _apply

    # Group A: Type strictness & Python bool/int/float coercion (7 fixtures)
    add("bool_as_int_slab_true", "A_type_coercion", "boost.slab_dimension = True (bool as int)", ev_mut(("boost", "slab_dimension"), True))
    add("bool_as_int_slab_false", "A_type_coercion", "boost.slab_dimension = False (0 == False)", ev_mut(("boost", "slab_dimension"), False))
    add("bool_as_float_constraint_false", "A_type_coercion", "boost.constraint_defect = False (0.0 == False)", ev_mut(("boost", "constraint_defect"), False))
    add("bool_as_float_adjoint_false", "A_type_coercion", "boost.adjoint_defect = False (0.0 == False)", ev_mut(("boost", "adjoint_defect"), False))
    add("bool_as_float_scalar_true", "A_type_coercion", "boost.scalar_floor = True (1.0 == True)", ev_mut(("boost", "scalar_floor"), True))
    add("int_as_bool_local_1", "A_type_coercion", "diamond.local_derivation = 1 (1 == True)", ev_mut(("diamond", "local_derivation"), 1))
    add("float_as_bool_finite_0_0", "A_type_coercion", "diamond.exact_finite_variation = 0.0 (0.0 == False)", ev_mut(("diamond", "exact_finite_variation"), 0.0))

    # Group B: Strict JSON wire format (NaN/Inf/overflow/duplicate/extra keys) (8 fixtures)
    add("json_nan_hard_baseline", "B_json_wire", "Nonfinite NaN in boost.hard_baseline", raw_ev_replace('"hard_baseline": 101337.88155279387', '"hard_baseline": NaN'))
    add("json_inf_factorized_excited", "B_json_wire", "Nonfinite Infinity in boost.factorized.excited", raw_ev_replace('"excited": 1.368202967781023e-06', '"excited": Infinity'))
    add("json_neginf_constraint", "B_json_wire", "Nonfinite -Infinity in boost.constraint_defect", raw_ev_replace('"constraint_defect": 0.0', '"constraint_defect": -Infinity'))
    add("json_overflow_1e999", "B_json_wire", "Overflowing numeric literal 1e999 in boost.hard_baseline", raw_ev_replace('"hard_baseline": 101337.88155279387', '"hard_baseline": 1e999'))
    add("json_duplicate_key_plain", "B_json_wire", "Duplicate JSON key 'schema' in evidence.json", raw_ev_replace('"schema": "5",', '"schema": "5", "schema": "5",'))
    add("json_duplicate_key_unicode", "B_json_wire", "Unicode-escaped duplicate JSON key '\\u0073chema'", raw_ev_replace('"schema": "5",', '"schema": "5", "\\u0073chema": "5",'))
    add("json_extra_key_top", "B_json_wire", "Extra undeclared top-level key in evidence.json", ev_mut(("injected_extra",), 0))
    add("json_extra_key_nested", "B_json_wire", "Extra undeclared key inside boost.factorized", ev_mut(("boost", "factorized", "extra_state"), 0.0))

    # Group C: Broken Lean, GigaLean pin, figure, and verdict archive certificates (7 fixtures)
    add("broken_lean_axioms_sorries", "C_certificates", "results/lean.json axioms=5, sorries=2", json_mut("results/lean.json", lambda d: d.update({"axioms": 5, "sorries": 2})))
    add("broken_lean_imports_decide", "C_certificates", "results/lean.json imports=1, ground_decide=4", json_mut("results/lean.json", lambda d: d.update({"imports": 1, "ground_decide": 4})))
    add("broken_lean_mutations_empty", "C_certificates", "results/lean.json mutations_killed=[]", json_mut("results/lean.json", lambda d: d.update({"mutations_killed": []})))
    add("broken_pins_vbm_writes_3", "C_certificates", "results/pins.json vbm_writes=3", json_mut("results/pins.json", lambda d: d.update({"vbm_writes": 3})))
    add("broken_pins_record_axioms", "C_certificates", "results/pins.json record[0] axioms=1, sorries=1", json_mut("results/pins.json", lambda d: d["records"][0].update({"axioms": 1, "sorries": 1})))
    add("broken_figures_pdf_rasters", "C_certificates", "results/figures.json pdf_rasters=2", json_mut("results/figures.json", lambda d: d["diamond_log_response"].update({"pdf_rasters": 2})))
    add("broken_verdict_json_forged", "C_certificates", "results/verdict.json forged to VERIFIED", json_mut("results/verdict.json", lambda d: d.update({"verdict": "EINSTEIN_DIAMOND_RELATIONAL_VERIFIED"})))

    # Group D: Unpicked JSON subfields, provenance tampering, and logical gate gaps (8 fixtures)
    add("unpicked_diamond_log_slope", "D_unpicked_and_provenance", "results/diamond.json log_slope[0].entropy_loss corrupted to 999.0", json_mut("results/diamond.json", lambda d: d["log_slope"][0].update({"entropy_loss": 999.0})))
    add("unpicked_lorentz_k32_point", "D_unpicked_and_provenance", "results/lorentz.json K=32 excited boost_action corrupted", json_mut("results/lorentz.json", lambda d: d["grid"][0]["modes"]["faithful"]["excited"].update({"boost_action": 999.0})))
    add("unpicked_diagnostics_secant", "D_unpicked_and_provenance", "results/diagnostics.json raw_secants[0] corrupted to 42.0", json_mut("results/diagnostics.json", lambda d: d["secants"]["A"]["factorized"]["excited"]["raw_secants"].__setitem__(0, 42.0)))
    add("unpicked_literature_forged", "D_unpicked_and_provenance", "inputs/literature.json replaced with 7 fake arXiv IDs", json_mut("inputs/literature.json", lambda d: [row.update({"id": "FAKE-0000.00000", "role": "forged"}) for row in d]))
    add("provenance_paper5_sha_forged", "D_unpicked_and_provenance", "inputs/provenance.json paper5 SHA-256 forged to zeros", json_mut("inputs/provenance.json", lambda d: d["sha256"].update({"paper5/paper5_ncqg.tex": "0" * 64})))
    add("provenance_base_sha_forged", "D_unpicked_and_provenance", "inputs/provenance.json base commit forged to zeros", json_mut("inputs/provenance.json", lambda d: d.update({"base": "0" * 40})))
    add("gate_regulator_conflation", "D_unpicked_and_provenance", "diamond.independent_regulators=False in evidence.json (tests verdict.py gate)", ev_mut(("diamond", "independent_regulators"), False))
    add("gate_all_d1_false_factorized_passes", "D_unpicked_and_provenance", "All 4 diamond bools False while factorized passes (tests verdict.py gate)", ev_mut(("diamond",), {"local_derivation": False, "exact_finite_variation": False, "microscopic_tidal_correction": False, "independent_regulators": False}))

    return fixtures


def run_tamper_suite():
    fixtures = make_fixtures()
    records = []
    with TemporaryDirectory(prefix="w58_tamper_") as tmp:
        base_copy = Path(tmp) / "base_lane"
        shutil.copytree(TARGET_DIR, base_copy, symlinks=False)
        baseline_v = run_standalone_verdict(base_copy)
        baseline_b = run_reproduce_boundary(base_copy, semantic_forged_inventory=False)
        assert baseline_v["verdict"] == TARGET_VERDICT and not baseline_v["rejected"], baseline_v
        assert not baseline_b["rejected"], baseline_b

        for name, group, desc, mutator in fixtures:
            work = Path(tmp) / ("case_" + name)
            shutil.copytree(base_copy, work, symlinks=False)
            mutator(work)
            v_res = run_standalone_verdict(work)
            b_strict = run_reproduce_boundary(work, semantic_forged_inventory=False)
            b_sem = run_reproduce_boundary(work, semantic_forged_inventory=True)
            shutil.rmtree(work)
            records.append(
                {
                    "id": name,
                    "group": group,
                    "description": desc,
                    "standalone_verdict": v_res["verdict"],
                    "standalone_rejected": v_res["rejected"],
                    "boundary_strict_rejected": b_strict["rejected"],
                    "boundary_strict_stage": b_strict["stage"],
                    "boundary_strict_error": b_strict["error"],
                    "boundary_semantic_rejected": b_sem["rejected"],
                    "boundary_semantic_stage": b_sem["stage"],
                    "boundary_semantic_error": b_sem["error"],
                }
            )
    v_rej = sum(r["standalone_rejected"] for r in records)
    v_acc = len(records) - v_rej
    b_rej = sum(r["boundary_strict_rejected"] for r in records)
    b_acc = len(records) - b_rej
    s_rej = sum(r["boundary_semantic_rejected"] for r in records)
    s_acc = len(records) - s_rej
    return {
        "total_fixtures": len(records),
        "standalone_verdict_rejected": v_rej,
        "standalone_verdict_accepted": v_acc,
        "boundary_strict_rejected": b_rej,
        "boundary_strict_accepted": b_acc,
        "boundary_semantic_rejected": s_rej,
        "boundary_semantic_accepted": s_acc,
        "standalone_accepted_ids": [r["id"] for r in records if not r["standalone_rejected"]],
        "boundary_strict_accepted_ids": [r["id"] for r in records if not r["boundary_strict_rejected"]],
        "boundary_semantic_accepted_ids": [r["id"] for r in records if not r["boundary_semantic_rejected"]],
        "records": records,
    }


def run(include_fresh_clone=False):
    out = {"tamper": run_tamper_suite()}
    if include_fresh_clone:
        out["fresh_clone_replay"] = run_fresh_clone_replay()
    else:
        cached = json.loads((ROOT / "results/probe1_replay_tamper.json").read_text())
        out["fresh_clone_replay"] = cached["fresh_clone_replay"]
    return out


if __name__ == "__main__":
    fresh = "--fresh-clone" in sys.argv
    result = run(include_fresh_clone=fresh)
    out_path = ROOT / "results/probe1_replay_tamper.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    fr = result["fresh_clone_replay"]
    t = result["tamper"]
    print(
        f"Probe 1 complete | fresh_clone pytest={fr['pytest_passed']} rc={fr['pytest_returncode']} "
        f"reproduce_rc={fr['reproduce_returncode']} shallow={fr['is_shallow']}"
    )
    print(
        f"  tamper ({t['total_fixtures']} fixtures): "
        f"standalone verdict.py rej={t['standalone_verdict_rejected']} acc={t['standalone_verdict_accepted']} | "
        f"strict reproduce.py rej={t['boundary_strict_rejected']} acc={t['boundary_strict_accepted']} | "
        f"semantic (forged inventory) rej={t['boundary_semantic_rejected']} acc={t['boundary_semantic_accepted']}"
    )
    for r in t["records"]:
        print(
            f"  {r['id']:38s} verdict={r['standalone_verdict']:35s} "
            f"v_rej={str(r['standalone_rejected']):5s} "
            f"b_str={str(r['boundary_strict_rejected']):5s}({r['boundary_strict_stage']}) "
            f"b_sem={str(r['boundary_semantic_rejected']):5s}({r['boundary_semantic_stage']})"
        )
