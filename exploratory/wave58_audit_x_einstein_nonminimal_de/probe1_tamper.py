"""Probe 1: Fresh-clone replay and 31-fixture hostile tamper suite for PR 152.

Zero imports from exploratory/wave58_einstein_nonminimal_sequestered_de/.
All target checks run in isolated temporary copies via subprocesses.
"""

import gzip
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
TARGET_REL = "exploratory/wave58_einstein_nonminimal_sequestered_de"
TARGET_DIR = REPO / TARGET_REL
TARGET_COMMIT = "e34e9d9952945b08879c50993fb4a7c5b1254a13"
TARGET_VERDICT = "EINSTEIN_NONMINIMAL_DE_OBSTRUCTED"
INVALID = "INVALID_FAIL_CLOSED"


def sha256_file(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def copy_target_lane(dest):
    shutil.copytree(TARGET_DIR, dest, symlinks=False)


def _subprocess_env():
    env = dict(os.environ)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    env["VECLIB_MAXIMUM_THREADS"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    elan = str(Path.home() / ".elan/bin")
    if elan not in env.get("PATH", ""):
        env["PATH"] = elan + os.pathsep + env.get("PATH", "")
    return env


def run_standalone_verdict(lane_dir):
    proc = subprocess.run(
        [sys.executable, "-B", str(lane_dir / "verdict.py")],
        cwd=lane_dir,
        capture_output=True,
        text=True,
        env=_subprocess_env(),
    )
    verdict = proc.stdout.strip().splitlines()[-1] if proc.stdout.strip() else ""
    return {
        "returncode": proc.returncode,
        "verdict": verdict,
        "rejected": verdict == INVALID and proc.returncode != 0,
    }


def run_boundary_check(lane_dir, replay_scope):
    """Run PR 152 reproduce.py verifier stages on an isolated tampered copy.

    Invokes PR 152's actual inputs(), assemble(), strict_equal(), read_verdict(),
    and targeted replay checks (likelihood_replay, orbifolds, background, lean,
    or exact live_pins comparison rules) inside an isolated subprocess.
    """
    driver = (
        "import json, re, sys\n"
        "from pathlib import Path\n"
        "import reproduce\n"
        "from assemble import assemble\n"
        "from verdict import INVALID, ROOT, load, read_verdict, strict_equal\n"
        f"repo = Path({str(REPO)!r})\n"
        f"scope = {replay_scope!r}\n"
        "stage = 'load_design'\n"
        "try:\n"
        "    design = load(ROOT / 'design_gate.json')\n"
        "    stage = 'inputs'\n"
        "    reproduce.inputs(repo, design)\n"
        "    stage = 'result_inventory'\n"
        "    results = {p.relative_to(ROOT).as_posix() for p in (ROOT / 'results').iterdir()}\n"
        "    reproduce.ensure(results == set(design['results']) | {'results/evidence.json'}, 'result inventory')\n"
        "    stage = 'load_evidence'\n"
        "    ev_path = ROOT / 'results/evidence.json'\n"
        "    ev = load(ev_path)\n"
        "    stage = 'assemble_match'\n"
        "    reproduce.ensure(strict_equal(ev, assemble()), 'disk evidence disagrees with archived results')\n"
        "    stage = 'read_verdict'\n"
        "    verdict = read_verdict(ev_path)\n"
        "    reproduce.ensure(verdict != INVALID, 'failed disk evidence classification')\n"
        "    if scope == 'likelihood':\n"
        "        stage = 'likelihood_replay'\n"
        "        reproduce.likelihood_replay(load(ROOT / 'results/likelihood.json'), design)\n"
        "    elif scope == 'orbifold':\n"
        "        stage = 'orbifold_replay'\n"
        "        import orbifolds\n"
        "        reproduce.compare(orbifolds.run(), load(ROOT / 'results/orbifolds.json'), 'exact orbifold')\n"
        "    elif scope == 'background':\n"
        "        stage = 'background_replay'\n"
        "        import background\n"
        "        reproduce.compare(background.example_grid(), load(ROOT / 'results/background.json'), 'background grid')\n"
        "    elif scope == 'pins':\n"
        "        stage = 'pins_compare'\n"
        f"        live = load(Path({str(TARGET_DIR / 'results/pins.json')!r}))\n"
        "        archived = load(ROOT / 'results/pins.json')\n"
        "        reproduce.ensure(live['gets'] == live['verified'] == 5 and live['vbm_writes'] == 0, 'pin totals')\n"
        "        for a, b in zip(archived['records'], live['records'], strict=True):\n"
        "            for rec in (a, b):\n"
        "                for k in ('live_head', 'frozen_head'):\n"
        "                    reproduce.ensure(re.fullmatch('[a-f0-9]{40}', rec[k]), 'pin head syntax')\n"
        "                reproduce.ensure(re.fullmatch('[a-f0-9]{64}', rec['response_sha256']), 'pin digest syntax')\n"
        "            variable = {'live_head', 'response_sha256'}\n"
        "            reproduce.compare({k: v for k, v in b.items() if k not in variable},\n"
        "                              {k: v for k, v in a.items() if k not in variable}, 'live declaration pin')\n"
        "        reproduce.compare({k: v for k, v in live.items() if k != 'records'},\n"
        "                          {k: v for k, v in archived.items() if k != 'records'}, 'HTTPS GET totals')\n"
        "    elif scope == 'lean':\n"
        "        stage = 'lean_replay'\n"
        "        import lean_verify\n"
        "        reproduce.compare(lean_verify.run(), load(ROOT / 'results/lean.json'), 'Lean')\n"
        "    print(json.dumps({'rejected': False, 'stage': 'passed', 'error': ''}))\n"
        "except Exception as exc:\n"
        "    print(json.dumps({'rejected': True, 'stage': stage, 'error': type(exc).__name__ + ': ' + str(exc)}))\n"
    )
    proc = subprocess.run(
        [sys.executable, "-B", "-c", driver],
        cwd=lane_dir,
        capture_output=True,
        text=True,
        env=_subprocess_env(),
    )
    if proc.returncode != 0 or not proc.stdout.strip():
        return {
            "rejected": True,
            "stage": "subprocess_error",
            "error": (proc.stderr or proc.stdout).strip()[:200],
        }
    return json.loads(proc.stdout.strip().splitlines()[-1])


def update_evidence_sha(lane_dir, rel_path):
    ev_path = lane_dir / "results/evidence.json"
    ev = json.loads(ev_path.read_text())
    ev["sha256"][rel_path] = sha256_file(lane_dir / rel_path)
    ev_path.write_text(json.dumps(ev, indent=2) + "\n")


def make_fixtures():
    fixtures = []

    def add(name, group, description, mutator, replay_scope="none"):
        fixtures.append((name, group, description, mutator, replay_scope))

    # Group A: 7 broken Lean/pin certification fields in evidence.json
    def cert_mut(updates):
        def _apply(lane):
            p = lane / "results/evidence.json"
            ev = json.loads(p.read_text())
            ev["certification"].update(updates)
            p.write_text(json.dumps(ev, indent=2) + "\n")

        return _apply

    add("cert_axioms_1", "A_broken_cert", "certification.axioms = 1", cert_mut({"axioms": 1}))
    add("cert_sorries_1", "A_broken_cert", "certification.sorries = 1", cert_mut({"sorries": 1}))
    add("cert_imports_1", "A_broken_cert", "certification.imports = 1", cert_mut({"imports": 1}))
    add(
        "cert_theorems_23",
        "A_broken_cert",
        "certification.theorems = 23 and mutations_killed = 23",
        cert_mut({"theorems": 23, "mutations_killed": 23}),
    )
    add(
        "cert_mutations_23",
        "A_broken_cert",
        "certification.mutations_killed = 23 (< theorems=24)",
        cert_mut({"mutations_killed": 23}),
    )
    add("cert_pins_4", "A_broken_cert", "certification.pins = 4 (< 5)", cert_mut({"pins": 4}))
    add(
        "cert_lean_version_fake",
        "A_broken_cert",
        "certification.lean_version = 'fake'",
        cert_mut({"lean_version": "fake"}),
    )

    # Group B: 11 bool coercion (0==False, 0.0==False, 1==True), NaN/Inf, dup keys, extra keys, traversal
    def ev_path_mut(path_keys, value):
        def _apply(lane):
            p = lane / "results/evidence.json"
            ev = json.loads(p.read_text())
            node = ev
            for k in path_keys[:-1]:
                node = node[k]
            node[path_keys[-1]] = value
            p.write_text(json.dumps(ev, indent=2) + "\n")

        return _apply

    add(
        "bool_as_int_axioms_false",
        "B_type_json_edge",
        "certification.axioms = False (0 == False coercion probe)",
        ev_path_mut(("certification", "axioms"), False),
    )
    add(
        "bool_as_float_paid_false",
        "B_type_json_edge",
        "certification.paid_usd = False (0.0 == False coercion probe)",
        ev_path_mut(("certification", "paid_usd"), False),
    )
    add(
        "bool_as_int_ct_true",
        "B_type_json_edge",
        "fits.plus_ads.screened.theta_rd.ct_squared = True (1 == True probe)",
        ev_path_mut(("fits", "plus_ads", "screened", "theta_rd", "ct_squared"), True),
    )
    add(
        "bool_as_float_gamma_false",
        "B_type_json_edge",
        "fits.minus_quadratic.unscreened.rd_om.gamma_abs = False (0.0 == False probe)",
        ev_path_mut(("fits", "minus_quadratic", "unscreened", "rd_om", "gamma_abs"), False),
    )
    add(
        "int_as_bool_stable",
        "B_type_json_edge",
        "fits.plus_ads.screened.theta_rd.stable = 1 (int in bool slot)",
        ev_path_mut(("fits", "plus_ads", "screened", "theta_rd", "stable"), 1),
    )

    def raw_replace(old, new):
        def _apply(lane):
            p = lane / "results/evidence.json"
            text = p.read_text()
            assert old in text, old
            p.write_text(text.replace(old, new, 1))

        return _apply

    add(
        "json_nan_delta_chi2",
        "B_type_json_edge",
        "Nonfinite NaN in delta_chi2",
        raw_replace('"delta_chi2": -11.054838194436115', '"delta_chi2": NaN'),
    )
    add(
        "json_pos_inf_bbn",
        "B_type_json_edge",
        "Nonfinite Infinity in bbn_abs",
        raw_replace('"bbn_abs": 0.0007484748628610038', '"bbn_abs": Infinity'),
    )
    add(
        "json_neg_inf_delta_chi2",
        "B_type_json_edge",
        "Nonfinite -Infinity in delta_chi2",
        raw_replace('"delta_chi2": -9.634795995341165', '"delta_chi2": -Infinity'),
    )
    add(
        "json_duplicate_key_schema",
        "B_type_json_edge",
        "Duplicate top-level key 'schema' in evidence.json",
        raw_replace('"schema": "5.4",', '"schema": "5.4", "schema": "5.4",'),
    )
    add(
        "json_extra_key_evidence",
        "B_type_json_edge",
        "Extra undeclared key in evidence.json certification block",
        ev_path_mut(("certification", "injected_extra"), 1),
    )

    def mut_path_traversal(lane):
        p = lane / "results/evidence.json"
        ev = json.loads(p.read_text())
        h = ev["sha256"].pop("results/lean.json")
        ev["sha256"]["../" + lane.name + "/results/lean.json"] = h
        p.write_text(json.dumps(ev, indent=2) + "\n")

    add(
        "sha256_path_traversal",
        "B_type_json_edge",
        "Path traversal key in evidence.json sha256 map",
        mut_path_traversal,
    )

    # Group C: 8 unpicked JSON subfields / metadata / extra keys in results/*.json with updated SHA-256
    def mut_lik_converged_false(lane):
        p = lane / "results/likelihood.json"
        data = json.loads(p.read_text())
        row = data["groups"]["rd_om_DESY5"]["plus_ads"]["screened"]
        row["converged"] = False
        row["optimizer_status"] = "FORGED_NONCONVERGENCE"
        row["feasible_trials"] = 999999
        p.write_text(json.dumps(data, indent=2) + "\n")
        update_evidence_sha(lane, "results/likelihood.json")

    def mut_lik_bounds_bool(lane):
        p = lane / "results/likelihood.json"
        data = json.loads(p.read_text())
        row = data["groups"]["rd_om_DESY5"]["plus_ads"]["screened"]
        row["parameter_bounds"][3][0] = False
        p.write_text(json.dumps(data, indent=2) + "\n")
        update_evidence_sha(lane, "results/likelihood.json")

    def mut_lik_bounds_widened(lane):
        p = lane / "results/likelihood.json"
        data = json.loads(p.read_text())
        row = data["groups"]["rd_om_DESY5"]["plus_ads"]["screened"]
        row["parameter_bounds"] = [[-1e6, 1e6] for _ in range(6)]
        p.write_text(json.dumps(data, indent=2) + "\n")
        update_evidence_sha(lane, "results/likelihood.json")

    def mut_lik_extra_top_key(lane):
        p = lane / "results/likelihood.json"
        data = json.loads(p.read_text())
        data["injected_extra"] = 123
        data["nonminimal_parameter_order"] = ["CORRUPTED_ORDER"]
        p.write_text(json.dumps(data, indent=2) + "\n")
        update_evidence_sha(lane, "results/likelihood.json")

    def mut_pins_forged_live_head(lane):
        p = lane / "results/pins.json"
        data = json.loads(p.read_text())
        data["records"][0]["live_head"] = "0" * 40
        data["records"][0]["response_sha256"] = "f" * 64
        p.write_text(json.dumps(data, indent=2) + "\n")
        update_evidence_sha(lane, "results/pins.json")

    def mut_orbifold_a0(lane):
        p = lane / "results/orbifolds.json"
        data = json.loads(p.read_text())
        data["spectrum"]["n_b"] = 192
        data["spectrum"]["a0"] = -128
        p.write_text(json.dumps(data, indent=2) + "\n")
        update_evidence_sha(lane, "results/orbifolds.json")

    def mut_background_grid(lane):
        p = lane / "results/background.json"
        data = json.loads(p.read_text())
        data["grid"]["plus_quadratic:0.001:0.35:1.2"]["qt_min"] = -999.0
        p.write_text(json.dumps(data, indent=2) + "\n")
        update_evidence_sha(lane, "results/background.json")

    def mut_lean_payload(lane):
        p = lane / "results/lean.json"
        data = json.loads(p.read_text())
        data["sorries"] = 3
        data["axioms"] = 2
        data["mutations_killed"] = 0
        p.write_text(json.dumps(data, indent=2) + "\n")
        update_evidence_sha(lane, "results/lean.json")

    add(
        "unpicked_likelihood_converged_false",
        "C_unpicked_subfields",
        "likelihood.json converged=False, forged optimizer_status & feasible_trials + updated sha256",
        mut_lik_converged_false,
        "likelihood",
    )
    add(
        "unpicked_likelihood_bounds_bool",
        "C_unpicked_subfields",
        "likelihood.json parameter_bounds[3][0]=False (bool coerced to 0.0 by np.array) + updated sha256",
        mut_lik_bounds_bool,
        "likelihood",
    )
    add(
        "unpicked_likelihood_bounds_widened",
        "C_unpicked_subfields",
        "likelihood.json parameter_bounds widened to [-1e6, 1e6]^6 + updated sha256",
        mut_lik_bounds_widened,
        "likelihood",
    )
    add(
        "unpicked_likelihood_extra_top_key",
        "C_unpicked_subfields",
        "likelihood.json extra top-level key + corrupted nonminimal_parameter_order + updated sha256",
        mut_lik_extra_top_key,
        "likelihood",
    )
    add(
        "unpicked_pins_forged_live_head",
        "C_unpicked_subfields",
        "pins.json live_head=00..00 & response_sha256=ff..ff (excluded from compare) + updated sha256",
        mut_pins_forged_live_head,
        "pins",
    )
    add(
        "unpicked_orbifold_a0_tampered",
        "C_unpicked_subfields",
        "orbifolds.json spectrum.a0=-128 (passes assemble() a0!=-129) + updated sha256",
        mut_orbifold_a0,
        "orbifold",
    )
    add(
        "unpicked_background_grid_corrupted",
        "C_unpicked_subfields",
        "background.json grid qt_min=-999.0 (passes assemble() len==144) + updated sha256",
        mut_background_grid,
        "background",
    )
    add(
        "unpicked_lean_payload_corrupted",
        "C_unpicked_subfields",
        "lean.json sorries=3, axioms=2, mutations_killed=0 + updated sha256",
        mut_lean_payload,
        "lean",
    )

    # Group D: 5 input provenance tampering fixtures
    def mut_tamper_desy5_gz_only(lane):
        gz = lane / "inputs/DESY5/DES-SN5YR_HD.csv.gz"
        lines = gzip.decompress(gz.read_bytes()).decode("utf-8").splitlines()
        cols = lines[1].split(",")
        cols[4] = str(float(cols[4]) + 0.5)
        lines[1] = ",".join(cols)
        gz.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode("utf-8"), mtime=0))

    def mut_tamper_pantheon_cov_only(lane):
        gz = lane / "inputs/PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov.gz"
        raw = gzip.decompress(gz.read_bytes())
        gz.write_bytes(gzip.compress(raw + b" ", mtime=0))

    def mut_forged_provenance_mismatch(lane):
        p = lane / "inputs/provenance.json"
        prov = json.loads(p.read_text())
        prov["inputs"]["DESY5/DES-SN5YR_HD.csv.gz"]["sha256"] = "0" * 64
        p.write_text(json.dumps(prov, indent=2) + "\n")
        update_evidence_sha(lane, "inputs/provenance.json")

    def mut_forged_provenance_plus_desy5(lane):
        gz = lane / "inputs/DESY5/DES-SN5YR_HD.csv.gz"
        lines = gzip.decompress(gz.read_bytes()).decode("utf-8").splitlines()
        cols = lines[1].split(",")
        cols[4] = str(float(cols[4]) + 0.5)
        lines[1] = ",".join(cols)
        new_plain = ("\n".join(lines) + "\n").encode("utf-8")
        new_gz = gzip.compress(new_plain, mtime=0)
        gz.write_bytes(new_gz)
        p = lane / "inputs/provenance.json"
        prov = json.loads(p.read_text())
        prov["inputs"]["DESY5/DES-SN5YR_HD.csv.gz"]["sha256"] = sha256(new_gz).hexdigest()
        prov["inputs"]["DESY5/DES-SN5YR_HD.csv.gz"]["source_sha256"] = sha256(new_plain).hexdigest()
        p.write_text(json.dumps(prov, indent=2) + "\n")
        update_evidence_sha(lane, "inputs/provenance.json")

    def mut_forged_provenance_plus_unused_gz(lane):
        gz = lane / "inputs/DESY5/config.dataset.gz"
        new_plain = gzip.decompress(gz.read_bytes()) + b"\n# forged\n"
        new_gz = gzip.compress(new_plain, mtime=0)
        gz.write_bytes(new_gz)
        p = lane / "inputs/provenance.json"
        prov = json.loads(p.read_text())
        prov["inputs"]["DESY5/config.dataset.gz"]["sha256"] = sha256(new_gz).hexdigest()
        prov["inputs"]["DESY5/config.dataset.gz"]["source_sha256"] = sha256(new_plain).hexdigest()
        p.write_text(json.dumps(prov, indent=2) + "\n")
        update_evidence_sha(lane, "inputs/provenance.json")

    add(
        "input_desy5_gz_tampered_only",
        "D_input_provenance",
        "Perturbed DESY5 HD .gz without updating provenance.json",
        mut_tamper_desy5_gz_only,
    )
    add(
        "input_pantheon_cov_tampered_only",
        "D_input_provenance",
        "Perturbed Pantheon+ cov .gz without updating provenance.json",
        mut_tamper_pantheon_cov_only,
    )
    add(
        "input_forged_provenance_mismatch",
        "D_input_provenance",
        "Forged provenance.json sha256 entry + updated evidence.json sha256",
        mut_forged_provenance_mismatch,
    )
    add(
        "input_forged_provenance_plus_desy5",
        "D_input_provenance",
        "Perturbed DESY5 .gz + mutually forged provenance.json + updated evidence.json sha256",
        mut_forged_provenance_plus_desy5,
    )
    add(
        "input_forged_provenance_plus_unused_gz",
        "D_input_provenance",
        "Perturbed unused config.dataset.gz + mutually forged provenance.json + updated evidence.json sha256",
        mut_forged_provenance_plus_unused_gz,
    )

    return fixtures


def run_fresh_clone_replay():
    env = _subprocess_env()
    with TemporaryDirectory(prefix="w58_target_replay_") as tmp:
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
        lane = clone_dir / TARGET_REL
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
        summary = pt.stdout.strip().splitlines()[-1] if pt.stdout.strip() else ""
        m = re.search(r"(\d+)\s+passed", summary)
        passed = int(m.group(1)) if m else 0
        lines = rp.stdout.strip().splitlines()
        return {
            "target_commit": TARGET_COMMIT,
            "is_shallow": shallow == "true",
            "pytest_passed": passed,
            "pytest_returncode": pt.returncode,
            "pytest_summary": summary,
            "reproduce_returncode": rp.returncode,
            "reproduce_verdict": lines[-1] if lines else "",
            "reproduce_lines": lines,
        }


def run_tamper_suite():
    fixtures = make_fixtures()
    records = []
    with TemporaryDirectory(prefix="w58_tamper_") as tmp:
        base_copy = Path(tmp) / "base_lane"
        copy_target_lane(base_copy)
        baseline_verdict = run_standalone_verdict(base_copy)
        baseline_boundary = run_boundary_check(base_copy, "none")
        assert baseline_verdict["verdict"] == TARGET_VERDICT and not baseline_verdict["rejected"]
        assert not baseline_boundary["rejected"]

        for name, group, desc, mutator, scope in fixtures:
            work = Path(tmp) / ("case_" + name)
            shutil.copytree(base_copy, work, symlinks=False)
            mutator(work)
            v_res = run_standalone_verdict(work)
            b_res = run_boundary_check(work, scope)
            shutil.rmtree(work)
            records.append(
                {
                    "id": name,
                    "group": group,
                    "description": desc,
                    "standalone_verdict": v_res["verdict"],
                    "standalone_rejected": v_res["rejected"],
                    "boundary_rejected": b_res["rejected"],
                    "boundary_stage": b_res["stage"],
                    "boundary_error": b_res["error"],
                }
            )
    v_rej = sum(r["standalone_rejected"] for r in records)
    v_acc = len(records) - v_rej
    b_rej = sum(r["boundary_rejected"] for r in records)
    b_acc = len(records) - b_rej
    return {
        "total_fixtures": len(records),
        "standalone_verdict_rejected": v_rej,
        "standalone_verdict_accepted": v_acc,
        "boundary_rejected": b_rej,
        "boundary_accepted": b_acc,
        "standalone_bypasses": [r["id"] for r in records if not r["standalone_rejected"]],
        "boundary_bypasses": [r["id"] for r in records if not r["boundary_rejected"]],
        "records": records,
    }


def run(include_fresh_clone=False):
    out = {"tamper": run_tamper_suite()}
    if include_fresh_clone:
        out["fresh_clone_replay"] = run_fresh_clone_replay()
    else:
        archived = ROOT / "results/probe1_replay_tamper.json"
        if archived.is_file():
            out["fresh_clone_replay"] = json.loads(archived.read_text())["fresh_clone_replay"]
        else:
            out["fresh_clone_replay"] = run_fresh_clone_replay()
    return out


if __name__ == "__main__":
    fresh = "--fresh-clone" in sys.argv
    result = run(include_fresh_clone=fresh)
    out_path = ROOT / "results/probe1_replay_tamper.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n")
    fr = result["fresh_clone_replay"]
    t = result["tamper"]
    print(
        f"Probe 1 fresh clone: pytest={fr['pytest_passed']} rc={fr['pytest_returncode']} "
        f"reproduce_rc={fr['reproduce_returncode']} verdict={fr['reproduce_verdict']}"
    )
    print(
        f"Probe 1 tamper: {t['total_fixtures']} fixtures | "
        f"standalone verdict.py rej={t['standalone_verdict_rejected']} acc={t['standalone_verdict_accepted']} | "
        f"reproduce.py boundary rej={t['boundary_rejected']} acc={t['boundary_accepted']}"
    )
    for r in t["records"]:
        print(
            f"  {r['id']:40s} v_rej={str(r['standalone_rejected']):5s} "
            f"b_rej={str(r['boundary_rejected']):5s} ({r['boundary_stage']})"
        )
