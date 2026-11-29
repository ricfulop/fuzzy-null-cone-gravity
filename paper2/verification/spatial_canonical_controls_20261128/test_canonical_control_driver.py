"""Stdlib-only synthetic tests for repaired canonical_control_driver.py and run_canonical_controls_bounded.py.

SYNTHETIC-ONLY VERIFICATION:
- NEVER imports or calls real spatial_canonical_sources, higher_local_geometry,
  reduced_gaunt_*, spherical_york_reference, or spatial_canonical_controls.
- Uses fake stdlib scientific modules and bounded inert child processes (<=5s,
  no detached survivors).
- Passing tests verify authorization gating, supervisor-only terminal pass
  publication, incremental JSONL progress preservation on wall/RSS kill,
  ledger cap/IO failure enforcement, and supervisor lifecycle ONLY; they
  establish NO scientific result or production cap adequacy.
"""

from datetime import datetime, timedelta, timezone
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch


HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import canonical_control_driver as DRIVER
import run_canonical_controls_bounded as SUPERVISOR


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _authorized_config(base_config, *, wall_seconds=5, memory_bytes=2 * 1024**3, verify_pins=False, max_evidence_bytes=None):
    cfg = json.loads(json.dumps(base_config))
    cfg["launch_authorization"] = {
        "approved": True,
        "authorized_by": "synthetic-test-harness",
        "authorization_ref": "SYNTHETIC_TEST_ONLY",
        "authorized_utc": datetime.now(timezone.utc).isoformat(),
        "expires_utc": (datetime.now(timezone.utc) + timedelta(minutes=10)).isoformat(),
    }
    cfg["envelope"]["wall_seconds"] = wall_seconds
    cfg["envelope"]["memory_bytes"] = memory_bytes
    cfg["envelope"]["sample_interval_seconds"] = 0.05
    cfg["verify_source_pins"] = verify_pins
    if max_evidence_bytes is not None:
        cfg["control_caps"]["max_evidence_bytes"] = max_evidence_bytes
    return cfg


def _write_fake_fixture(path):
    fixture = {
        "schema": "spatial-canonical-held-out-reference-v1",
        "independent_spatial_canonical_result_established": False,
        "new_scientific_evaluation": False,
        "source": {"commit": "0" * 40, "path": "SYNTHETIC", "run_id": "syn", "sha256": "a" * 64},
        "directions": [],
    }
    path.write_text(json.dumps(fixture, indent=2) + "\n", encoding="utf-8")
    return _sha(path)


def _write_passing_child_bundle(script_out_dir_expr="sys.argv[1]"):
    return (
        "import hashlib, json, sys; from pathlib import Path\n"
        f"out = Path({script_out_dir_expr})\n"
        "ledger = out / 'canonical-control-progress.jsonl'\n"
        "ledger.write_text(json.dumps({'seq':1,'kind':'control_group_completed','name':'g1'}) + '\\n', encoding='utf-8')\n"
        "lsha = hashlib.sha256(ledger.read_bytes()).hexdigest()\n"
        "(out / 'canonical-control-results.json').write_text(json.dumps({\n"
        "    'passed': True, 'final_checks_passed': True, 'incomplete': False,\n"
        "    'progress_ledger_sha256': lsha, 'progress_ledger_error': None,\n"
        "    'control_records': {'groups': [{'passed': True}] * 4},\n"
        "}), encoding='utf-8')\n"
    )


def _extract_orx_events(raw_chunks):
    text = b"".join(c.encode("utf-8") if isinstance(c, str) else c for c in raw_chunks).decode("utf-8", errors="replace")
    events = []
    for line in text.splitlines():
        if line.startswith("::orx:: "):
            events.append(json.loads(line[len("::orx:: "):]))
    return events


def _write_fake_scientific_modules(mod_dir, *, mode="pass"):
    """Write stdlib-only fake scientific modules into an isolated temp directory."""
    mod_dir = Path(mod_dir)
    mod_dir.mkdir(parents=True, exist_ok=True)
    if mode == "bad_input_construction":
        five_body = "def five_polarizations(): return []\n"
    else:
        five_body = (
            "from fractions import Fraction as F\n"
            "def five_polarizations():\n"
            "    return [\n"
            "        [[F(1),F(0),F(0)],[F(0),F(-1),F(0)],[F(0),F(0),F(0)]],\n"
            "        [[F(-1,2),F(0),F(0)],[F(0),F(-1,2),F(0)],[F(0),F(0),F(1)]],\n"
            "        [[F(0),F(1),F(0)],[F(1),F(0),F(0)],[F(0),F(0),F(0)]],\n"
            "        [[F(0),F(0),F(1)],[F(0),F(0),F(0)],[F(1),F(0),F(0)]],\n"
            "        [[F(0),F(0),F(0)],[F(0),F(0),F(1)],[F(0),F(1),F(0)]],\n"
            "    ]\n"
        )
    (mod_dir / "reduced_gaunt_exact.py").write_text(five_body, encoding="utf-8")
    (mod_dir / "reduced_gaunt_vertices.py").write_text(
        "def tensor_from_labels(e, b):\n"
        "    return [[{(0,0,0): e[i][j] + b[i][j]} if (e[i][j] or b[i][j]) else {} for j in range(3)] for i in range(3)]\n",
        encoding="utf-8",
    )
    (mod_dir / "higher_local_geometry.py").write_text(
        "def local_geometry(q, s, *, local_R_order=4, density_order=6, york_order=3, progress=None):\n"
        "    assert (local_R_order, density_order, york_order) == (0, 0, 1)\n"
        "    if progress is not None:\n"
        "        progress({'stage': 'york_source', 'order': 1, 'maximum_order': 1})\n"
        "    return {'q': q, 'R': {}, 'L': {}, 'E': [s, s], 'b': [[{},{},{}], [{},{},{}]],\n"
        "            'local_R_order': 0, 'density_order': 0, 'york_order': 1}\n",
        encoding="utf-8",
    )
    (mod_dir / "spherical_york_reference.py").write_text(
        "class WorkBudget:\n"
        "    def __init__(self, **limits):\n"
        "        self.limits = dict(limits)\n"
        "        self.counts = {k.replace('max_', ''): 0 for k in limits}\n"
        "    def remaining(self, key): return self.limits['max_' + key] - self.counts[key]\n"
        "    def charge(self, key, count=1): self.counts[key] += count\n"
        "    def snapshot(self): return {'counts': dict(self.counts), 'limits': dict(self.limits)}\n",
        encoding="utf-8",
    )
    (mod_dir / "spatial_canonical_sources.py").write_text("SYNTHETIC_STUB = True\n", encoding="utf-8")

    if mode in ("pass", "bad_input_construction"):
        ctrl_body = (
            "GROUPS = (\n"
            "    'two_direction_raw_gram_span',\n"
            "    'parity_preserving_nonorthogonal_shear',\n"
            "    'strict_inputs_geometry_and_resource_guards',\n"
            "    'immutability_preservation_and_failure_provenance',\n"
            ")\n"
            "def run_spatial_canonical_controls(local_by_direction, basis, fixture, *, budget, caps, control_caps, progress=None):\n"
            "    groups, rows = [], []\n"
            "    for g in GROUPS:\n"
            "        if progress is not None:\n"
            "            progress({'stage': 'spatial_canonical_control_compiler_event', 'control_group': g,\n"
            "                      'attempt': g + '_attempt', 'expected_rejection': False, 'expected_rejection_name': None,\n"
            "                      'compiler_event': {'stage': 'spatial_canonical_sources_completed', 'work': {'exact_operations_reserved': 10}}})\n"
            "        row = {'name': g + ' synthetic', 'passed': True, 'group': g}\n"
            "        rows.append(row)\n"
            "        if progress is not None:\n"
            "            progress({'stage': 'spatial_canonical_control_level_completed', 'control_group': g, 'level_result': row})\n"
            "        grp = {'name': g, 'passed': True, 'acceptance_required': True, 'rows': [row],\n"
            "               'preparation_attempts': [{'name': g + '_attempt', 'completed': True}],\n"
            "               'work': {'preparations_completed': len(groups) + 1}}\n"
            "        groups.append(grp)\n"
            "        if progress is not None:\n"
            "            progress({'stage': 'spatial_canonical_control_group_completed', 'control_group': g, 'control_result': grp})\n"
            "    return {\n"
            "        'passed': True,\n"
            "        'records': {\n"
            "            'passed': True, 'control_groups': list(GROUPS), 'groups': groups, 'rows': rows,\n"
            "            'work': {'preparations_completed': 4, 'fixture_used_as_preparation_input': False,\n"
            "                     'green_solves': 0, 'field_evaluations': 0, 'numerical_quadratures': 0, 'geometry_rebuilds': 0},\n"
            "        },\n"
            "        'catalogues': {'pure_momentum_axis': {}, 'monopole_mixed': {}},\n"
            "    }\n"
        )
    elif mode == "raise_mid_controls":
        ctrl_body = (
            "class SyntheticLimitError(RuntimeError):\n"
            "    bounded_resource_failure = True\n"
            "def run_spatial_canonical_controls(local_by_direction, basis, fixture, *, budget, caps, control_caps, progress=None):\n"
            "    for g in ('two_direction_raw_gram_span', 'parity_preserving_nonorthogonal_shear'):\n"
            "        row = {'name': g + ' row', 'passed': True, 'group': g}\n"
            "        if progress is not None:\n"
            "            progress({'stage': 'spatial_canonical_control_level_completed', 'control_group': g, 'level_result': row})\n"
            "            progress({'stage': 'spatial_canonical_control_group_completed', 'control_group': g,\n"
            "                      'control_result': {'name': g, 'passed': True, 'rows': [row], 'preparation_attempts': [], 'work': {'x': 1}}})\n"
            "    if progress is not None:\n"
            "        progress({'stage': 'spatial_canonical_control_exception',\n"
            "                  'exception_result': {'passed': False, 'exception': 'SyntheticLimitError',\n"
            "                                       'phase': 'controls', 'group': 'strict_inputs_geometry_and_resource_guards',\n"
            "                                       'bounded_resource_failure': True, 'completed_groups': [], 'completed_rows': [], 'attempts': [], 'work': {'x': 1}}})\n"
            "    raise SyntheticLimitError('synthetic cap exceeded')\n"
        )
    elif mode == "bad_final_result":
        ctrl_body = (
            "def run_spatial_canonical_controls(local_by_direction, basis, fixture, *, budget, caps, control_caps, progress=None):\n"
            "    return {'passed': True, 'records': {'passed': True, 'control_groups': ['only_one'], 'groups': [{'passed': True}],\n"
            "            'rows': [{'passed': True}], 'work': {'preparations_completed': 4, 'fixture_used_as_preparation_input': False,\n"
            "            'green_solves': 1, 'field_evaluations': 0, 'numerical_quadratures': 0, 'geometry_rebuilds': 0}},\n"
            "            'catalogues': {'pure_momentum_axis': {}, 'monopole_mixed': {}}}\n"
        )
    elif mode == "emit_then_stall":
        ctrl_body = (
            "import time\n"
            "def run_spatial_canonical_controls(local_by_direction, basis, fixture, *, budget, caps, control_caps, progress=None):\n"
            "    budget.charge('exact_products', 77)\n"
            "    g1 = 'two_direction_raw_gram_span'\n"
            "    r1 = {'name': 'IDENTIFIABLE_ROW_GRAM_0_0', 'passed': True, 'group': g1, 'actual': '189/4'}\n"
            "    r2 = {'name': 'IDENTIFIABLE_ROW_RAW_U4_8', 'passed': True, 'group': g1, 'actual': '86827683/524288'}\n"
            "    if progress is not None:\n"
            "        progress({'stage': 'spatial_canonical_control_compiler_event', 'control_group': g1,\n"
            "                  'attempt': 'pure_momentum_axis', 'expected_rejection': False, 'expected_rejection_name': None,\n"
            "                  'compiler_event': {'stage': 'spatial_canonical_sources_completed',\n"
            "                                     'work': {'exact_operations_reserved': 123, 'stored_terms_cumulative': 45}}})\n"
            "        progress({'stage': 'spatial_canonical_control_level_completed', 'control_group': g1, 'level_result': r1})\n"
            "        progress({'stage': 'spatial_canonical_control_level_completed', 'control_group': g1, 'level_result': r2})\n"
            "        progress({'stage': 'spatial_canonical_control_group_completed', 'control_group': g1,\n"
            "                  'control_result': {'name': g1, 'passed': True, 'acceptance_required': True,\n"
            "                                     'rows': [r1, r2],\n"
            "                                     'preparation_attempts': [{'name': 'pure_momentum_axis', 'completed': True}],\n"
            "                                     'work': {'preparations_completed': 1, 'compiler_exact_operations_reserved': 123}}})\n"
            "        g2 = 'parity_preserving_nonorthogonal_shear'\n"
            "        r3 = {'name': 'IDENTIFIABLE_ROW_SHEAR_IN_FLIGHT', 'passed': True, 'group': g2}\n"
            "        progress({'stage': 'spatial_canonical_control_level_completed', 'control_group': g2, 'level_result': r3})\n"
            "    time.sleep(30)\n"
            "    return {'passed': False, 'records': {}, 'catalogues': {}}\n"
        )
    elif mode == "swallow_callback_error":
        ctrl_body = (
            "GROUPS = (\n"
            "    'two_direction_raw_gram_span',\n"
            "    'parity_preserving_nonorthogonal_shear',\n"
            "    'strict_inputs_geometry_and_resource_guards',\n"
            "    'immutability_preservation_and_failure_provenance',\n"
            ")\n"
            "def run_spatial_canonical_controls(local_by_direction, basis, fixture, *, budget, caps, control_caps, progress=None):\n"
            "    # Simulate a callback exception swallowed inside spatial_canonical_sources_failure.\n"
            "    try:\n"
            "        if progress is not None:\n"
            "            progress({'stage': 'spatial_canonical_control_compiler_event', 'control_group': GROUPS[0],\n"
            "                      'attempt': 'bad_probe', 'expected_rejection': True, 'expected_rejection_name': 'float',\n"
            "                      'compiler_event': {'stage': 'spatial_canonical_sources_failure'}})\n"
            "    except Exception:\n"
            "        pass\n"
            "    groups = [{'name': g, 'passed': True, 'rows': [{'name': g, 'passed': True}]} for g in GROUPS]\n"
            "    return {'passed': True, 'records': {'passed': True, 'control_groups': list(GROUPS), 'groups': groups,\n"
            "            'rows': [{'name': g, 'passed': True} for g in GROUPS],\n"
            "            'work': {'preparations_completed': 4, 'fixture_used_as_preparation_input': False,\n"
            "            'green_solves': 0, 'field_evaluations': 0, 'numerical_quadratures': 0, 'geometry_rebuilds': 0}},\n"
            "            'catalogues': {'pure_momentum_axis': {}, 'monopole_mixed': {}}}\n"
        )
    else:
        raise ValueError(mode)
    (mod_dir / "spatial_canonical_controls.py").write_text(ctrl_body, encoding="utf-8")
    return mod_dir


class CanonicalControlDriverRepairTests(unittest.TestCase):
    """All green results here are SYNTHETIC-ONLY (fake modules & inert children)."""

    def setUp(self):
        self.default_config = json.loads((HERE / "canonical_control_config.json").read_text(encoding="utf-8"))

    def test_01_driver_refuses_null_invalid_and_expired_auth_before_scientific_import(self):
        self.assertIsNone(self.default_config["launch_authorization"])
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            fixture_path = tmp_path / "fixture.json"
            _write_fake_fixture(fixture_path)
            poison_dir = tmp_path / "poison_mods"
            poison_dir.mkdir()
            for mod in ("reduced_gaunt_exact", "spatial_canonical_sources", "spatial_canonical_controls"):
                (poison_dir / f"{mod}.py").write_text("raise RuntimeError('POISON_IMPORT_TRIGGERED')\n", encoding="utf-8")

            cases = [
                ("null_auth", self.default_config),
                ("unapproved", {**self.default_config, "launch_authorization": {
                    "approved": False, "authorized_by": "x", "authorization_ref": "y",
                    "authorized_utc": datetime.now(timezone.utc).isoformat()}}),
                ("expired", {**self.default_config, "launch_authorization": {
                    "approved": True, "authorized_by": "x", "authorization_ref": "y",
                    "authorized_utc": "2026-01-01T00:00:00+00:00",
                    "expires_utc": "2026-01-01T00:01:00+00:00"}}),
            ]
            for label, cfg in cases:
                with self.subTest(case=label):
                    cfg_path = tmp_path / f"{label}.json"
                    cfg_path.write_text(json.dumps(cfg), encoding="utf-8")
                    out_dir = tmp_path / f"out_{label}"
                    proc = subprocess.run(
                        [sys.executable, "-B", str(HERE / "canonical_control_driver.py"),
                         "--config", str(cfg_path), "--fixture", str(fixture_path),
                         "--module-dir", str(poison_dir), "--output-dir", str(out_dir)],
                        capture_output=True, text=True, timeout=5,
                    )
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertIn("launch_authorization", proc.stderr)
                    self.assertNotIn("POISON_IMPORT_TRIGGERED", proc.stderr)
                    self.assertFalse(out_dir.exists())

    def test_02_supervisor_refuses_null_or_expired_auth_before_spawn(self):
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            fixture_path = tmp_path / "fixture.json"
            _write_fake_fixture(fixture_path)
            mod_dir = tmp_path / "mods"
            mod_dir.mkdir()
            expired_cfg = tmp_path / "expired.json"
            expired = json.loads(json.dumps(self.default_config))
            expired["launch_authorization"] = {
                "approved": True, "authorized_by": "x", "authorization_ref": "y",
                "authorized_utc": "2026-01-01T00:00:00+00:00",
                "expires_utc": "2026-01-01T00:01:00+00:00",
            }
            expired_cfg.write_text(json.dumps(expired), encoding="utf-8")
            for label, cmd, cfg_arg, expected_msg in (
                ("py_null", [sys.executable, "-B", str(HERE / "run_canonical_controls_bounded.py")],
                 str(HERE / "canonical_control_config.json"), "launch_authorization is null"),
                ("sh_null", [str(HERE / "run.sh")],
                 str(HERE / "canonical_control_config.json"), "launch_authorization is null"),
                ("py_expired", [sys.executable, "-B", str(HERE / "run_canonical_controls_bounded.py")],
                 str(expired_cfg), "launch_authorization has expired"),
            ):
                with self.subTest(case=label):
                    out_dir = tmp_path / f"sup_out_{label}"
                    proc = subprocess.run(
                        cmd + ["--config", cfg_arg, "--fixture", str(fixture_path),
                               "--module-dir", str(mod_dir), "--output-dir", str(out_dir)],
                        capture_output=True, text=True, timeout=5,
                    )
                    self.assertNotEqual(proc.returncode, 0)
                    self.assertIn(expected_msg, proc.stderr)
                    self.assertFalse(out_dir.exists())

    def test_03_driver_emits_only_provisional_completion_and_hashes_ledger(self):
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            mod_dir = _write_fake_scientific_modules(tmp_path / "mods", mode="pass")
            fixture_path = tmp_path / "fixture.json"
            fix_sha = _write_fake_fixture(fixture_path)
            cfg = _authorized_config(self.default_config, verify_pins=True)
            cfg["source_pins"]["fixture_sha256"] = fix_sha
            cfg["source_pins"]["repaired_controls_sha256"] = _sha(mod_dir / "spatial_canonical_controls.py")
            cfg["source_pins"]["frozen_modules_sha256"] = {
                f"paper2/verification/quantum_bridge/{name}.py": _sha(mod_dir / f"{name}.py")
                for name in ("spatial_canonical_sources", "reduced_gaunt_exact", "reduced_gaunt_vertices",
                             "higher_local_geometry", "spherical_york_reference")
            }
            cfg_path = tmp_path / "cfg.json"
            cfg_path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")
            out_dir = tmp_path / "out"

            proc = subprocess.run(
                [sys.executable, "-B", str(HERE / "canonical_control_driver.py"),
                 "--config", str(cfg_path), "--fixture", str(fixture_path),
                 "--module-dir", str(mod_dir), "--output-dir", str(out_dir)],
                capture_output=True, text=True, timeout=5,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            orx_events = _extract_orx_events([proc.stdout])
            # Child MUST NEVER publish terminal canonical_controls_passed.
            for ev in orx_events:
                self.assertNotIn("canonical_controls_passed", ev)
                self.assertNotIn("canonical_controls_passed", ev.get("m", {}))
            self.assertEqual(orx_events[-1]["m"]["canonical_control_child_completed"], 1)

            res = json.loads((out_dir / "canonical-control-results.json").read_text(encoding="utf-8"))
            ledger_path = out_dir / "canonical-control-progress.jsonl"
            self.assertTrue(ledger_path.is_file())
            self.assertTrue(res["passed"])
            self.assertFalse(res["incomplete"])
            self.assertEqual(res["progress_ledger_sha256"], _sha(ledger_path))
            self.assertIsNone(res["progress_ledger_error"])
            lines = [json.loads(line) for line in ledger_path.read_text(encoding="utf-8").splitlines()]
            kinds = {row["kind"] for row in lines}
            self.assertTrue({"driver_started", "setup_completed", "direction_prepared",
                             "control_compiler_event", "control_level_completed",
                             "control_group_completed", "controls_completed"}.issubset(kinds))

    def test_04_driver_failure_phase_units_and_partial_evidence(self):
        for mode, expect_phase, expect_of, expect_unit, expect_partial in (
            ("raise_mid_controls", "controls", 4, "groups", 2),
            ("bad_final_result", "export", 1, "bundle", 0),
            ("bad_input_construction", "input_construction", 2, "directions", 0),
        ):
            with self.subTest(mode=mode), TemporaryDirectory() as tmp:
                tmp_path = Path(tmp)
                mod_dir = _write_fake_scientific_modules(tmp_path / "mods", mode=mode)
                fixture_path = tmp_path / "fixture.json"
                _write_fake_fixture(fixture_path)
                cfg = _authorized_config(self.default_config, verify_pins=False)
                cfg_path = tmp_path / "cfg.json"
                cfg_path.write_text(json.dumps(cfg), encoding="utf-8")
                out_dir = tmp_path / "out"

                proc = subprocess.run(
                    [sys.executable, "-B", str(HERE / "canonical_control_driver.py"),
                     "--config", str(cfg_path), "--fixture", str(fixture_path),
                     "--module-dir", str(mod_dir), "--output-dir", str(out_dir)],
                    capture_output=True, text=True, timeout=5,
                )
                self.assertNotEqual(proc.returncode, 0)
                res = json.loads((out_dir / "canonical-control-results.json").read_text(encoding="utf-8"))
                self.assertFalse(res["passed"])
                self.assertTrue(res["incomplete"])
                self.assertEqual(res["failed_phase"], expect_phase)
                self.assertEqual(len(res["partial_groups_completed"]), expect_partial)
                orx_events = _extract_orx_events([proc.stdout])
                for ev in orx_events:
                    self.assertNotIn("canonical_controls_passed", ev.get("m", {}))
                self.assertEqual(orx_events[-1]["phase"], expect_phase)
                self.assertEqual(orx_events[-1]["of"], expect_of)
                self.assertEqual(orx_events[-1]["unit"], expect_unit)
                self.assertEqual(orx_events[-1]["m"]["canonical_control_child_completed"], 0)

    @unittest.skipUnless(os.name == "posix", "POSIX process groups required")
    def test_05_FIX1_source_mutation_plus_child_pass_never_publishes_final_1(self):
        # Child emits a rogue canonical_controls_passed=1, writes passing bundle, AND mutates watched source.
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            watched = tmp_path / "watched.txt"
            watched.write_text("before\n", encoding="utf-8")
            out_dir = tmp_path / "out_mut"
            cfg = _authorized_config(self.default_config, wall_seconds=3)
            child_code = (
                _write_passing_child_bundle("sys.argv[1]")
                + "from pathlib import Path; Path(sys.argv[2]).write_text('tampered\\n')\n"
                + "print('::orx:: ' + json.dumps({'phase':'export','step':1,'of':1,'unit':'bundle','m':{'canonical_controls_passed':1}}), flush=True)\n"
            )
            console_chunks = []
            with patch.object(SUPERVISOR, "write_console", side_effect=lambda data: (console_chunks.append(data), True)[1]):
                rc = SUPERVISOR.supervise(
                    out_dir, [sys.executable, "-B", "-c", child_code, str(out_dir), str(watched)],
                    cfg, [watched],
                )
            self.assertEqual(rc, 1)
            events = _extract_orx_events(console_chunks)
            passed_vals = [e["m"]["canonical_controls_passed"] for e in events if "canonical_controls_passed" in e.get("m", {})]
            self.assertEqual(passed_vals, [0])  # NEVER 1; ends at 0!
            # Raw verification.log preserves verbatim child bytes.
            raw_log = (out_dir / "verification.log").read_text(encoding="utf-8")
            self.assertIn('"canonical_controls_passed": 1', raw_log)
            rec = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertEqual(rec["status"], "failed")
            self.assertEqual(rec["stop_reason"], "source files changed during invocation")
            self.assertEqual(rec["sanitized_child_headline_events"], 1)

    @unittest.skipUnless(os.name == "posix", "POSIX process groups required")
    def test_06_FIX1_cleanup_failure_plus_child_pass_never_publishes_final_1(self):
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            watched = tmp_path / "watched.txt"
            watched.write_text("immutable\n", encoding="utf-8")
            out_dir = tmp_path / "out_cleanup"
            cfg = _authorized_config(self.default_config, wall_seconds=3)
            child_code = (
                _write_passing_child_bundle("sys.argv[1]")
                + "print('::orx:: ' + json.dumps({'phase':'export','step':1,'of':1,'unit':'bundle','m':{'canonical_controls_passed':1}}), flush=True)\n"
            )
            console_chunks = []
            with patch.object(SUPERVISOR, "group_state", side_effect=OSError("injected cleanup failure")), \
                 patch.object(SUPERVISOR, "write_console", side_effect=lambda data: (console_chunks.append(data), True)[1]):
                rc = SUPERVISOR.supervise(
                    out_dir, [sys.executable, "-B", "-c", child_code, str(out_dir)],
                    cfg, [watched],
                )
            self.assertEqual(rc, 1)
            events = _extract_orx_events(console_chunks)
            passed_vals = [e["m"]["canonical_controls_passed"] for e in events if "canonical_controls_passed" in e.get("m", {})]
            self.assertEqual(passed_vals, [0])  # NEVER 1; ends at 0!
            raw_log = (out_dir / "verification.log").read_text(encoding="utf-8")
            self.assertIn('"canonical_controls_passed": 1', raw_log)
            rec = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertEqual(rec["status"], "failed")
            self.assertTrue(len(rec["cleanup_errors"]) >= 1)

    @unittest.skipUnless(os.name == "posix", "POSIX process groups required")
    def test_07_FIX1_terminal_1_emitted_only_after_execution_json_persistence(self):
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            mod_dir = _write_fake_scientific_modules(tmp_path / "mods", mode="pass")
            fixture_path = tmp_path / "fixture.json"
            _write_fake_fixture(fixture_path)
            cfg = _authorized_config(self.default_config, wall_seconds=5, verify_pins=False)
            cfg_path = tmp_path / "cfg.json"
            cfg_path.write_text(json.dumps(cfg), encoding="utf-8")
            out_dir = tmp_path / "out_ok"

            console_chunks = []
            exec_existed_when_pass_1_emitted = []

            def spy_console(data):
                console_chunks.append(data)
                text = data.decode("utf-8", errors="replace") if isinstance(data, bytes) else data
                if '"canonical_controls_passed": 1' in text:
                    ep = out_dir / "execution.json"
                    if ep.is_file():
                        parsed = json.loads(ep.read_text(encoding="utf-8"))
                        exec_existed_when_pass_1_emitted.append(parsed.get("passed") is True)
                    else:
                        exec_existed_when_pass_1_emitted.append(False)
                return True

            cmd = [
                sys.executable, "-B", str(HERE / "canonical_control_driver.py"),
                "--config", str(cfg_path), "--fixture", str(fixture_path),
                "--module-dir", str(mod_dir), "--output-dir", str(out_dir),
            ]
            with patch.object(SUPERVISOR, "write_console", side_effect=spy_console):
                rc = SUPERVISOR.supervise(out_dir, cmd, cfg, [cfg_path, fixture_path])
            self.assertEqual(rc, 0)
            self.assertEqual(exec_existed_when_pass_1_emitted, [True])
            events = _extract_orx_events(console_chunks)
            passed_vals = [e["m"]["canonical_controls_passed"] for e in events if "canonical_controls_passed" in e.get("m", {})]
            self.assertEqual(passed_vals, [1])
            self.assertEqual(events[-1]["m"]["canonical_controls_passed"], 1)
            rec = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertTrue(rec["passed"])
            self.assertIn("progress_ledger", rec["derived_evidence_sha256"])
            self.assertEqual(rec["derived_evidence_sha256"]["progress_ledger"], _sha(out_dir / "canonical-control-progress.jsonl"))

    @unittest.skipUnless(os.name == "posix", "POSIX process groups required")
    def test_08_FIX2_incremental_ledger_survives_wall_and_rss_stops_with_false_acceptance(self):
        for stop_kind in ("wall", "rss"):
            with self.subTest(stop_kind=stop_kind), TemporaryDirectory() as tmp:
                tmp_path = Path(tmp)
                mod_dir = _write_fake_scientific_modules(tmp_path / "mods", mode="emit_then_stall")
                fixture_path = tmp_path / "fixture.json"
                _write_fake_fixture(fixture_path)
                cfg = _authorized_config(
                    self.default_config,
                    wall_seconds=0.8 if stop_kind == "wall" else 4.0,
                    memory_bytes=2 * 1024**3 if stop_kind == "wall" else 1024 * 1024,
                    verify_pins=False,
                )
                cfg_path = tmp_path / "cfg.json"
                cfg_path.write_text(json.dumps(cfg), encoding="utf-8")
                out_dir = tmp_path / f"out_{stop_kind}"
                cmd = [
                    sys.executable, "-B", str(HERE / "canonical_control_driver.py"),
                    "--config", str(cfg_path), "--fixture", str(fixture_path),
                    "--module-dir", str(mod_dir), "--output-dir", str(out_dir),
                ]
                console_chunks = []
                rss_calls = [0]

                def delayed_rss(pgid, timeout=1.0):
                    # Let child finish emitting identifiable events before tripping RSS stop.
                    rss_calls[0] += 1
                    ledger_ready = (out_dir / "canonical-control-progress.jsonl").is_file() and (
                        (out_dir / "canonical-control-progress.jsonl").stat().st_size > 200
                    )
                    if stop_kind == "rss" and ledger_ready and rss_calls[0] >= 4:
                        return [{"pid": pgid, "rss_bytes": 4 * 1024 * 1024}]
                    return [{"pid": pgid, "rss_bytes": 1024}]

                with patch.object(SUPERVISOR, "write_console", side_effect=lambda data: (console_chunks.append(data), True)[1]):
                    if stop_kind == "rss":
                        with patch.object(SUPERVISOR, "group_members", side_effect=delayed_rss):
                            rc = SUPERVISOR.supervise(out_dir, cmd, cfg, [cfg_path, fixture_path], term_grace=0.25, kill_grace=0.5)
                    else:
                        rc = SUPERVISOR.supervise(out_dir, cmd, cfg, [cfg_path, fixture_path], term_grace=0.25, kill_grace=0.5)

                self.assertEqual(rc, 1)
                rec = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
                self.assertFalse(rec["passed"])
                self.assertEqual(rec["status"], "failed")
                self.assertEqual(rec["group_disposition"]["status"], "empty")
                expected_reason = "wall budget reached" if stop_kind == "wall" else "sampled process-group RSS exceeded threshold"
                self.assertEqual(rec["stop_reason"], expected_reason)

                # Initial explicitly incomplete result survived with passed=False.
                res = json.loads((out_dir / "canonical-control-results.json").read_text(encoding="utf-8"))
                self.assertFalse(res["passed"])
                self.assertTrue(res["incomplete"])

                # Flushed incremental ledger survived kill and is hashed in execution.json.
                ledger_path = out_dir / "canonical-control-progress.jsonl"
                self.assertTrue(ledger_path.is_file())
                self.assertEqual(rec["derived_evidence_sha256"]["progress_ledger"], _sha(ledger_path))
                entries = [json.loads(line) for line in ledger_path.read_text(encoding="utf-8").splitlines()]
                level_names = {e["level_result"]["name"] for e in entries if e["kind"] == "control_level_completed"}
                self.assertIn("IDENTIFIABLE_ROW_GRAM_0_0", level_names)
                self.assertIn("IDENTIFIABLE_ROW_RAW_U4_8", level_names)
                self.assertIn("IDENTIFIABLE_ROW_SHEAR_IN_FLIGHT", level_names)
                comp_events = [e for e in entries if e["kind"] == "control_compiler_event"]
                self.assertTrue(any(e["attempt"] == "pure_momentum_axis" and e["shared_budget"]["counts"]["exact_products"] == 77 for e in comp_events))
                grp_events = [e for e in entries if e["kind"] == "control_group_completed"]
                self.assertEqual(len(grp_events), 1)
                self.assertEqual(grp_events[0]["work"]["compiler_exact_operations_reserved"], 123)
                self.assertNotIn("rows", grp_events[0])  # No duplicated whole-history rows!

                # Public stream never published 1 and ended with 0.
                events = _extract_orx_events(console_chunks)
                passed_vals = [e["m"]["canonical_controls_passed"] for e in events if "canonical_controls_passed" in e.get("m", {})]
                self.assertEqual(passed_vals, [0])

    def test_09_FIX2_ledger_cap_and_io_errors_cannot_silently_become_success(self):
        # (a) Exceeding max_evidence_bytes in ledger fails with bounded ProgressLedgerLimitError.
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            mod_dir = _write_fake_scientific_modules(tmp_path / "mods", mode="pass")
            fixture_path = tmp_path / "fixture.json"
            _write_fake_fixture(fixture_path)
            cfg = _authorized_config(self.default_config, verify_pins=False, max_evidence_bytes=350)
            cfg_path = tmp_path / "cfg.json"
            cfg_path.write_text(json.dumps(cfg), encoding="utf-8")
            out_dir = tmp_path / "out_cap"
            proc = subprocess.run(
                [sys.executable, "-B", str(HERE / "canonical_control_driver.py"),
                 "--config", str(cfg_path), "--fixture", str(fixture_path),
                 "--module-dir", str(mod_dir), "--output-dir", str(out_dir)],
                capture_output=True, text=True, timeout=5,
            )
            self.assertNotEqual(proc.returncode, 0)
            res = json.loads((out_dir / "canonical-control-results.json").read_text(encoding="utf-8"))
            self.assertFalse(res["passed"])
            self.assertTrue(res["error"]["bounded_resource_failure"])
            self.assertIn("byte cap exceeded", res["progress_ledger_error"])

        # (b) Transient OSError swallowed inside a failure callback STILL forces driver failure via sticky latch.
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            mod_dir = _write_fake_scientific_modules(tmp_path / "mods", mode="swallow_callback_error")
            fixture_path = tmp_path / "fixture.json"
            _write_fake_fixture(fixture_path)
            cfg = _authorized_config(self.default_config, verify_pins=False)
            cfg_path = tmp_path / "cfg.json"
            cfg_path.write_text(json.dumps(cfg), encoding="utf-8")
            out_dir = tmp_path / "out_io"

            orig_init = DRIVER._ProgressLedger.__init__

            def init_with_flaky_write(self_ledger, *args, **kwargs):
                orig_init(self_ledger, *args, **kwargs)
                real_handle = self_ledger.handle
                tripped = [False]

                class FlakyHandle:
                    @property
                    def closed(self):
                        return real_handle.closed

                    def write(self, data):
                        if b"control_compiler_event" in data and not tripped[0]:
                            tripped[0] = True
                            raise OSError("simulated transient disk write failure")
                        return real_handle.write(data)

                    def flush(self):
                        return real_handle.flush()

                    def close(self):
                        return real_handle.close()

                self_ledger.handle = FlakyHandle()

            with patch.object(DRIVER._ProgressLedger, "__init__", init_with_flaky_write):
                with self.assertRaises(RuntimeError) as ctx:
                    DRIVER.run_driver(cfg_path, fixture_path, out_dir, module_dir=mod_dir)
            self.assertIn("Progress ledger failed", str(ctx.exception))
            res = json.loads((out_dir / "canonical-control-results.json").read_text(encoding="utf-8"))
            self.assertFalse(res["passed"])
            self.assertEqual(res["failed_phase"], "controls")
            self.assertIn("simulated transient disk write failure", res["progress_ledger_error"])

    @unittest.skipUnless(os.name == "posix", "POSIX process groups required")
    def test_10_supervisor_nonzero_child_exit(self):
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            watched = tmp_path / "watched.txt"
            watched.write_text("immutable\n", encoding="utf-8")
            cfg = _authorized_config(self.default_config, wall_seconds=3)
            out_dir = tmp_path / "out"
            rc = SUPERVISOR.supervise(
                out_dir, [sys.executable, "-B", "-c", "print('failing child'); raise SystemExit(7)"],
                cfg, [watched],
            )
            self.assertEqual(rc, 1)
            rec = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertEqual(rec["status"], "failed")
            self.assertEqual(rec["exit_code"], 7)
            self.assertEqual(rec["group_disposition"]["status"], "empty")

    @unittest.skipUnless(os.name == "posix", "POSIX process groups required")
    def test_11_supervisor_wall_stop_reaps_descendant_group(self):
        launcher = (
            "import os, signal, subprocess, sys, time; from pathlib import Path\n"
            "child_code = \"import os,signal,sys,time; from pathlib import Path; "
            "signal.signal(signal.SIGTERM, signal.SIG_IGN); Path(sys.argv[1]).write_text(str(os.getpid())); time.sleep(30)\"\n"
            "c = subprocess.Popen([sys.executable, '-B', '-c', child_code, sys.argv[1]])\n"
            "signal.signal(signal.SIGTERM, signal.SIG_IGN)\n"
            "c.wait()\n"
        )
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            pid_file = tmp_path / "desc.pid"
            watched = tmp_path / "watched.txt"
            watched.write_text("immutable\n", encoding="utf-8")
            cfg = _authorized_config(self.default_config, wall_seconds=0.6)
            out_dir = tmp_path / "out"
            rc = SUPERVISOR.supervise(
                out_dir, [sys.executable, "-B", "-c", launcher, str(pid_file)],
                cfg, [watched], term_grace=0.25, kill_grace=0.5,
            )
            self.assertEqual(rc, 1)
            rec = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertEqual(rec["stop_reason"], "wall budget reached")
            self.assertEqual(rec["group_disposition"]["status"], "empty")
            sigs = [ev.get("signal") for ev in rec["cleanup_events"] if "signal" in ev]
            self.assertIn(int(signal.SIGTERM), sigs)
            self.assertIn(int(signal.SIGKILL), sigs)
            if pid_file.is_file():
                desc_pid = int(pid_file.read_text(encoding="utf-8").strip())
                with self.assertRaises(ProcessLookupError):
                    os.kill(desc_pid, 0)

    @unittest.skipUnless(os.name == "posix", "POSIX process groups required")
    def test_12_supervisor_relay_failure_and_missing_bundle_gating(self):
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            watched = tmp_path / "watched.txt"
            watched.write_text("immutable\n", encoding="utf-8")
            out_dir = tmp_path / "out_relay"
            cfg = _authorized_config(self.default_config, wall_seconds=3)
            with patch.object(SUPERVISOR, "write_console", side_effect=RuntimeError("injected relay boom")):
                rc = SUPERVISOR.supervise(
                    out_dir, [sys.executable, "-B", "-c", "print('trigger relay', flush=True)"],
                    cfg, [watched],
                )
            self.assertEqual(rc, 1)
            rec = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertEqual(rec["stop_reason"], "log relay failed")
            self.assertTrue(len(rec["relay_errors"]) >= 1)

        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            watched = tmp_path / "watched.txt"
            watched.write_text("immutable\n", encoding="utf-8")
            out_dir = tmp_path / "out_missing"
            cfg = _authorized_config(self.default_config, wall_seconds=3)
            rc = SUPERVISOR.supervise(out_dir, [sys.executable, "-B", "-c", "print('ok no bundle')"], cfg, [watched])
            self.assertEqual(rc, 1)
            rec = json.loads((out_dir / "execution.json").read_text(encoding="utf-8"))
            self.assertEqual(rec["stop_reason"], "missing canonical-control-results.json")
            self.assertFalse(rec["final_result_passed"])

    @unittest.skipUnless(os.name == "posix", "POSIX nonblocking pipe required")
    def test_13_supervisor_full_console_pipe_never_blocks(self):
        script = (
            "import os, sys\n"
            "sys.path.insert(0, sys.argv[1])\n"
            "import run_canonical_controls_bounded as runner\n"
            "r_fd, w_fd = os.pipe()\n"
            "try:\n"
            "    os.set_blocking(w_fd, False)\n"
            "    try:\n"
            "        while True: os.write(w_fd, b'x' * 65536)\n"
            "    except BlockingIOError: pass\n"
            "    os.set_blocking(w_fd, True)\n"
            "    orig = sys.stdout\n"
            "    with os.fdopen(w_fd, 'wb', buffering=0, closefd=False) as stream:\n"
            "        sys.stdout = stream\n"
            "        try:\n"
            "            assert runner.write_console(b'must not block\\n') is False\n"
            "            assert os.get_blocking(w_fd) is True\n"
            "        finally:\n"
            "            sys.stdout = orig\n"
            "finally:\n"
            "    os.close(w_fd); os.close(r_fd)\n"
        )
        proc = subprocess.run([sys.executable, "-B", "-c", script, str(HERE)], capture_output=True, timeout=3)
        self.assertEqual(proc.returncode, 0, proc.stderr.decode())


if __name__ == "__main__":
    unittest.main(verbosity=2)
