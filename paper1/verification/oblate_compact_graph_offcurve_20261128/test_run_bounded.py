"""Synthetic stdlib fixtures only. Process, runtime and launch paths are mocked."""

from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import time
import unittest
from unittest.mock import MagicMock, patch

import run_bounded as runner


def zero():
    return {"num": [], "den": [[0, 0, "1/1"]], "terms": []}


def laurent(terms):
    """Manufacture angularly constant Laurent polynomials; J00=1 exactly."""
    terms = {degree: Q(c) for degree, c in terms.items() if c}
    if not terms:
        return zero()
    power = max(0, -min(terms))
    coefficients = [terms.get(i - power, 0) for i in range(max(terms) + power + 1)]
    return {
        "num": [[i, 0, runner.wire(c)] for i, c in enumerate(coefficients) if c],
        "den": [[power, 0, "1/1"]],
        "terms": [[0, 0, [runner.wire(x) for x in coefficients], ["0/1"] * power + ["1/1"]]],
    }


def toy_specs(coupled):
    """Choose W=I, J0=0, AR=swap, P=2 and C[q]=V for an artificial operator.

    In the moving frame [B,D0,e6] the toy metric is diag(I,-2 swap,-16/delta²).
    The rows below express its first five dual coordinates as Laurent monomials.
    No physical Gram, curvature or other project inputs are used.
    """
    dual = [
        {0: (0, 1)},
        {1: (2, 1), 3: (4, -200), 4: (4, 200)},
        {2: (-1, 1), 3: (1, -100)},
        {3: (3, 100)},
        {4: (2, 100)},
    ]
    upper = []
    for i, j in runner.upper_indices():
        values = {}
        for u, v, scale in ((0, 0, 1), (1, 1, 1), (2, 2, 1), (3, 4, -2), (4, 3, -2)):
            if i in dual[u] and j in dual[v]:
                a, p = dual[u][i]
                b, q = dual[v][j]
                key = a + b - 2
                values[key] = values.get(key, 0) + p * q * scale
        if i == j == 5:
            values[2] = -160000
        upper.append(laurent(values))
    stencil = [[[zero() for j in range(6)] for i in range(6)] for l in range(3)]
    stencil[0][0][5] = laurent({0: -400})
    stencil[0][0][0] = laurent({-1: Q(1, 2)})
    if coupled:
        stencil[0][0][1] = laurent({0: Q(1, 2)})
        stencil[0][1][0] = laurent({0: Q(1, 2)})
    return dict(gram=upper, einstein=stencil, scalar=[zero(), zero(), zero(), laurent({-1: -2})])


FAKE_HASHES = {k: "4" * 64 for k in (*runner.DEPENDENCIES, "checker", "config")}


def envelope():
    return dict(
        method_id=runner.METHOD,
        point=runner.POINT,
        jet_grade=16,
        max_operator_order=11,
        input_sha256=FAKE_HASHES,
        dependency_sha256={k: v["sha256"] for k, v in runner.DEPENDENCIES.items()},
        dependency_commits=dict.fromkeys(runner.DEPENDENCIES, runner.BASE_COMMIT),
        runtime={"python_version": "3.12.1", "sympy_version": "1.14.0"},
        controls={"case_count": 8, "cases": [{"name": x, "passed": True} for x in runner.CONTROL_NAMES]},
        scope=runner.SCOPE,
        evidence=dict.fromkeys(runner.BLOCKS),
    )


def synthetic_certificate(specs, oracle=None):
    cert = envelope()
    ev = cert["evidence"]
    ev["specs"] = specs
    with runner.bounded_replay(time.monotonic() + 120):
        try:
            field = runner.field(runner.read_specs(specs))
            ev["field_jets"] = runner.encode(field)
            ops = runner.Operators(field)
            ev["matrices"] = runner.encode(ops.matrix_record())
            witness = ops.witness()
            ev["witness"] = runner.encode(witness)
            graph = runner.graph_coefficients(witness)
            ev["graph"] = runner.encode(graph)
            ev["probes"] = runner.encode([runner.probe_record(ops, graph, j) for j in range(12)])
        except runner.Singular as exc:
            cert.update(
                status="unresolved",
                failure_mode="singular_formal_specialization",
                graph_nonidentity_certified=False,
                decision=exc.decision,
            )
            return cert
    # Independent coefficients: in the coupled toy case T = derivative, and
    # defect X = X+rX'-X''-5 X''''-r X'''''. In the diagonal case the graph is u=0.
    vector = [runner.wire(x) for x in oracle]
    if [p["value"] for p in ev["probes"]] != vector:
        raise AssertionError("Toy graph did not reproduce its hand-derived defect")
    index = next((i for i, x in enumerate(oracle) if x), None)
    ev["defect"] = dict(
        coefficients=vector,
        first_nonzero_index=index,
        first_nonzero_value=vector[index] if index is not None else None,
    )
    passed = index is not None
    cert.update(
        status="passed" if passed else "unresolved",
        graph_nonidentity_certified=passed,
        failure_mode=None if passed else "all_coefficients_zero_at_pair",
        decision=dict(
            stage="defect_probes", operand="dense_vector", index=[], zero_value=None, failed_pivot_col=None
        ),
    )
    return cert


def progress(stage, digest):
    lines = []
    phases = list(runner.PHASES)
    stop = [p for p, u in phases].index(stage)
    for phase, unit in phases[: stop + 1] + phases[-1:]:
        for step, state in enumerate(("begin", "end")):
            event = dict(
                phase=phase, unit=unit, state=state, step=step, of=1, m={}, elapsed_seconds=len(lines) / 10
            )
            if phase == "final_export" and step:
                event["output_sha256"] = digest
            lines.append(b"::orx:: " + json.dumps(event).encode() + b"\n")
    return lines


def validate(cert, mutate=None):
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        path, log = root / "cert", root / "log"
        raw = json.dumps(cert).encode()
        path.write_bytes(raw)
        lines = progress(cert["decision"]["stage"], sha256(raw).hexdigest())
        log.write_bytes(b"".join(mutate(lines) if mutate else lines))
        return runner.read_certificate(path, FAKE_HASHES, log, time.monotonic() + 120)


class ArithmeticTests(unittest.TestCase):
    def setUp(self):
        self.enterContext(runner.bounded_replay(time.monotonic() + 120))

    def test_hex_encoding(self):
        self.assertEqual(runner.rational("-a/3"), Q(-10, 3))
        for bad in ("00/1", "-0/1", "+1/1", "A/1", "2/2", "1/00", "1/0", 1, True, "1" + "0" * 8192 + "/1"):
            with self.subTest(bad=str(bad)[:20]), self.assertRaises(ValueError):
                runner.rational(bad)

    def test_repeated_and_non_exact_json(self):
        for raw in (b'{"x":1,"x":1}', b'{"x":NaN}', b'{"x":1.0}', b"1234567890", b"\0{\0}"):
            with self.subTest(raw=raw), self.assertRaises(ValueError):
                runner.parse_certificate(raw)

    def test_depth_and_quoted_delimiters(self):
        self.assertEqual(runner.parse_certificate(b'["}[:"]'), ["}[:"])
        with self.assertRaisesRegex(ValueError, "depth"):
            runner.parse_certificate(b"[" * 25 + b"0" + b"]" * 25)

    def test_arithmetic_caps(self):
        with self.assertRaisesRegex(ValueError, "product size"):
            runner.product(2**90000, 2**50000)
        with self.assertRaisesRegex(ValueError, "degree cap"):
            runner.poly_product({(2048, 0): 1}, {(1, 0): 1})
        with self.assertRaisesRegex(ValueError, "operation limit"):
            runner.charge(runner.MAX_WORK + 1)

    def test_raw_common_factor_allowed(self):
        raw = laurent({0: 1})
        raw["num"] = raw["den"] = [[0, 0, "1/1"], [0, 2, "1/1"]]
        self.assertEqual(len(runner.kernel_spec(raw)), 1)

    def test_bivariate_reconstruction(self):
        raw = {
            "num": [[2, 0, "1/1"]],
            "den": [[0, 2, "1/64"], [2, 0, "1/1"]],
            "terms": [[0, 1, ["1/1"], ["1/1"]]],
        }
        runner.kernel_spec(raw)
        raw["num"][0][0] = 1
        with self.assertRaisesRegex(ValueError, "reconstruction"):
            runner.kernel_spec(raw)

    def test_univariate_removable_divisor(self):
        raw = laurent({0: 1})
        raw["terms"][0][2:] = [["-3/2", "1/1"], ["-3/2", "1/1"]]
        with self.assertRaisesRegex(ValueError, "Unreduced"):
            runner.kernel_spec(raw)

    def test_reject_redundant_angular_factor(self):
        raw = laurent({0: 1})
        raw["terms"] = [[0, 1, ["1/1"], ["1/1"]], [1, 1, ["1/64"], ["0/1", "0/1", "1/1"]]]
        with self.assertRaisesRegex(ValueError, "Removable angular"):
            runner.kernel_spec(raw)

    def test_tau_derivation_and_moment(self):
        spec = {
            "num": [[2, 0, "1/1"]],
            "den": [[0, 2, "1/64"], [2, 0, "1/1"]],
            "terms": [[0, 1, ["1/1"], ["1/1"]]],
        }
        parsed = runner.kernel_spec(spec)
        f = runner.field([parsed] * 133)
        self.assertEqual(f["moments"][0]["jet"], f["tau"])
        self.assertEqual(f["tau"][1], (Q(1, 2) - Q(225, 226)) / Q(3, 2))

    def test_pivot_row_swap(self):
        z, u = runner.constant(0), runner.constant(1)
        mat = [[z, u], [u, z]]
        self.assertEqual(runner.inverse_series(mat, "toy"), mat)
        with self.assertRaises(runner.Singular) as ctx:
            runner.inverse_series([[u, u], [u, u]], "toy")
        self.assertEqual(ctx.exception.decision["failed_pivot_col"], 1)

    def test_underflow(self):
        with self.assertRaisesRegex(ValueError, "underflow"):
            runner.Jet([0]).cut(2)
        with self.assertRaisesRegex(ValueError, "derivative"):
            runner.Jet([0]).diff()

    def test_wrong_principal_radial_row(self):
        specs = toy_specs(False)
        specs["einstein"][2][2][3] = laurent({0: 1})
        with self.assertRaisesRegex(ValueError, "principal radial"):
            runner.read_specs(specs)


class CertificateTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.full = synthetic_certificate(toy_specs(True), [1, Q(3, 2), -1, 0, -5, Q(-3, 2)] + [0] * 6)
        cls.zero = synthetic_certificate(toy_specs(False), [0] * 12)
        specs = toy_specs(False)
        specs["scalar"][0] = {
            "num": [[0, 0, "1/1"]],
            "den": [[0, 0, "-3/2"], [1, 0, "1/1"]],
            "terms": [[0, 0, ["1/1"], ["-3/2", "1/1"]]],
        }
        cls.pole = synthetic_certificate(specs)

    def test_regular_nonzero_dense(self):
        _, status, flags = validate(self.full)
        self.assertEqual((status, flags["graph_nonidentity_certified"]), ("passed", 1))

    def test_complete_zero_dense(self):
        _, status, flags = validate(self.zero)
        self.assertEqual(
            (status, flags["scientific_unresolved"], flags["graph_nonidentity_certified"]),
            ("unresolved", 1, 0),
        )

    def test_first_term_pole(self):
        self.assertEqual(validate(self.pole)[1], "unresolved")
        self.assertEqual(self.pole["decision"]["index"], [129, 0])

    def test_singular_gram(self):
        spec = toy_specs(False)
        spec["gram"][-1] = zero()
        cert = synthetic_certificate(spec)
        self.assertEqual(cert["decision"]["operand"], "G6")
        self.assertEqual(validate(cert)[1], "unresolved")

    def test_first_singular_physical_matrix(self):
        for row, name in ((2, "W"), (3, "AR")):
            spec = toy_specs(False)
            spec["gram"] = [
                laurent({0: 1}) if (i == j and i not in (row, 5)) or (i, j) == (row, 5) else zero()
                for i, j in runner.upper_indices()
            ]
            cert = synthetic_certificate(spec)
            self.assertEqual(cert["decision"]["operand"], name)
            self.assertEqual(validate(cert)[1], "unresolved")

    def test_scalar_guard_after_matrices(self):
        spec = toy_specs(False)
        spec["scalar"][3] = zero()
        cert = synthetic_certificate(spec)
        self.assertEqual(cert["decision"]["operand"], "betaV")
        self.assertEqual(validate(cert)[1], "unresolved")
        cert["decision"]["operand"] = "P"
        with self.assertRaises(ValueError):
            validate(cert)

    def test_reconstruction_precedes_formal_division(self):
        cert = deepcopy(self.pole)
        cert["evidence"]["specs"]["scalar"][-1]["num"][0][2] = "1/1"
        with self.assertRaisesRegex(ValueError, "reconstruction"):
            validate(cert)

    def test_structural_adjoint_defect(self):
        spec = toy_specs(True)
        spec["einstein"][0][1][0] = zero()
        with self.assertRaisesRegex(ValueError, "adjoint"):
            synthetic_certificate(spec)

    def test_singular_graph(self):
        spec = toy_specs(False)
        spec["einstein"][0][0][5] = zero()
        cert = synthetic_certificate(spec)
        self.assertEqual(cert["decision"]["operand"], "wronskian")
        self.assertEqual(validate(cert)[1], "unresolved")

    def test_false_singularity_and_suffix(self):
        for mutate in (
            lambda c: c["decision"].update(index=[0, 0]),
            lambda c: c["evidence"].update(graph={}),
            lambda c: c.update(graph_nonidentity_certified=True),
        ):
            cert = deepcopy(self.pole)
            mutate(cert)
            with self.assertRaises(ValueError):
                validate(cert)

    def test_boolean_and_scope_types(self):
        for key, change in (
            ("scope", {"physical_point_value_established": 0}),
            ("runtime", {"sympy_version": "1.13"}),
            ("point", {"tau_hat": "0.5"}),
        ):
            cert = deepcopy(self.pole)
            cert[key].update(change)
            with self.assertRaises(ValueError):
                validate(cert)

    def test_bad_phase_sequences(self):
        for mutate in (
            lambda x: x[1:],
            lambda x: [x[0], *x],
            lambda x: [*x[:-2], x[-1], x[-2]],
            lambda x: [*x[:-1], x[-1].replace(b"output_sha256", b"digest")],
            lambda x: [*x[:-1], x[-1].replace(b'"output_sha256": "', b'"output_sha256": "0')],
        ):
            with self.assertRaises(ValueError):
                validate(self.pole, mutate)

    def test_corrupted_angular_jet(self):
        cert = deepcopy(self.full)
        cert["evidence"]["field_jets"]["angular"]["gram"][0][15] = "-abcdef/1"
        with self.assertRaises(ValueError):
            validate(cert)

    def test_corrupted_probe_or_first_index(self):
        for block, key in (("defect", "first_nonzero_index"), ("probes", "value")):
            cert = deepcopy(self.full)
            if block == "probes":
                cert["evidence"][block][11][key] = "1/1"
            else:
                cert["evidence"][block][key] = 1
            with self.assertRaises(ValueError):
                validate(cert)

    def test_unavailable_evidence(self):
        cert = deepcopy(self.pole)
        del cert["evidence"]["witness"]
        with self.assertRaisesRegex(ValueError, "keys"):
            validate(cert)


class LifecycleTests(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def test_config_has_no_authorization(self):
        config = json.loads((runner.HERE / "run-config.json").read_bytes())
        self.assertEqual(config, runner.config_contract())
        for approval in (None, {}, {"expires": "2099-01-01T00:00:00Z"}):
            config["launch_authorization"] = approval
            with self.assertRaises((PermissionError, ValueError)):
                runner.authorized_cutoff(config)

    def test_null_guard_precedes_snapshot_launch_or_runtime(self):
        home = self.root / "verification" / "fake"
        home.mkdir(parents=True)
        raw = (runner.HERE / "run-config.json").read_bytes()
        (home / "run-config.json").write_bytes(raw)
        with (
            patch.object(runner, "ROOT", self.root),
            patch.object(runner, "HERE", home),
            patch.object(runner, "committed_bytes", return_value=raw),
            patch.object(runner, "supervise_child") as child,
            patch.object(runner, "snapshot") as snap,
            patch.object(runner, "report"),
            patch.dict(runner.os.environ, ORX_RUN_ID="fixture", ORX_COMMIT="a" * 40),
        ):
            self.assertEqual(runner.main(), 1)
            child.assert_not_called()
            snap.assert_not_called()
        out = self.root / "run-output" / "fixture"
        record = json.loads((out / "execution.json").read_bytes())
        self.assertEqual(record["scientific_invocations"], 0)
        self.assertIn("launch authorization", record["supervisor_error"])
        self.assertEqual(json.loads((out / "terminal-evidence.json").read_bytes())["status"], "failed")

    def test_modified_checkout_config(self):
        hp = self.root / "local"
        hp.mkdir()
        (hp / "run-config.json").write_text("{}")
        with (
            patch.object(runner, "ROOT", self.root),
            patch.object(runner, "HERE", hp),
            patch.object(runner, "committed_bytes", return_value=b'{"changed":1}'),
            patch.object(runner, "authorized_cutoff") as guard,
        ):
            with self.assertRaisesRegex(ValueError, "config differs"):
                runner.prepare(self.root, {"source_commit": "a" * 40}, time.monotonic())
            guard.assert_not_called()

    def test_snapshot_rejects_mismatch_and_no_overwrite(self):
        p = self.root / "snapshot"
        b = b"synthetic snapshot"
        with self.assertRaises(ValueError):
            runner.snapshot(b, p, "0" * 64)
        runner.snapshot(b, p, sha256(b).hexdigest())
        with self.assertRaises(FileExistsError):
            runner.snapshot(b, p, sha256(b).hexdigest())

    def test_mocked_valid_snapshot(self):
        paper = self.root / "paper1"
        home = paper / "verification" / "toy"
        home.mkdir(parents=True)
        out = self.root / "out"
        deps = {
            "mock": {
                "path": "past/reference",
                "commit": "b" * 40,
                "sha256": sha256(b"historical").hexdigest(),
            }
        }
        (paper / "past").mkdir()
        (paper / "past" / "reference").write_bytes(b"historical")
        for name in runner.SOURCE_NAMES:
            (home / name).write_bytes(b"{}" if name == "run-config.json" else name.encode())
        cutoff = runner.datetime.now(runner.timezone.utc) + runner.timedelta(days=1)
        with (
            patch.object(runner, "ROOT", paper),
            patch.object(runner, "HERE", home),
            patch.object(runner, "DEPENDENCIES", deps),
            patch.object(runner, "authorized_cutoff", return_value=cutoff),
            patch.object(
                runner, "committed_bytes", side_effect=lambda commit, rel, dl: (paper / rel).read_bytes()
            ),
        ):
            record = {"source_commit": "a" * 40}
            runner.prepare(out, record, time.monotonic())
            self.assertEqual(len(record["source_sha256_before"]), 9)
            self.assertEqual(record["command"][-1], str(out / "outputs"))
            (out / "sources" / "past" / "reference").write_bytes(b"changed")
            errors = []
            runner.check_hashes_after(out, record, errors)
            self.assertEqual(len(errors), 1)

    def test_late_dispatch(self):
        now = time.monotonic()
        record = {"relay_errors": []}
        for start, cutoff in (
            (now - 166, runner.datetime.max.replace(tzinfo=runner.timezone.utc)),
            (now, runner.datetime.now(runner.timezone.utc)),
        ):
            with patch.object(runner.subprocess, "Popen") as popen:
                with self.assertRaises(ValueError):
                    runner.supervise_child(self.root, record, {}, cutoff, start, [], [])
                popen.assert_not_called()

    def test_mocked_one_child_and_empty_group(self):
        record = dict(command=["fixture"], cleanup_errors=[], cleanup_events=[], relay_errors=[])
        process = MagicMock(pid=123, stdout=BytesIO(b"diagnostic\n"), returncode=0)
        process.poll.return_value = 0
        with (
            patch.object(runner.subprocess, "Popen", return_value=process) as popen,
            patch.object(runner, "group_state", return_value={"status": "empty"}),
            patch.object(runner, "check_hashes_after") as verify,
        ):
            runner.supervise_child(
                self.root,
                record,
                {},
                runner.datetime.max.replace(tzinfo=runner.timezone.utc),
                time.monotonic(),
                [],
                [],
            )
        popen.assert_called_once()
        verify.assert_called_once()
        self.assertEqual(record["scientific_invocations"], 1)
        self.assertFalse(record["relay_active_after_join"])
        self.assertEqual((self.root / "verification.log").read_bytes(), b"diagnostic\n")

    def test_group_needed_cleanup_is_operational(self):
        p = MagicMock(pid=5)
        with (
            patch.object(runner, "group_state", side_effect=[{"status": "live"}, {"status": "empty"}]),
            patch.object(runner, "stop_group") as stop,
        ):
            with self.assertRaisesRegex(ValueError, "cleanup"):
                runner.clean_group(p, [])
            stop.assert_called_once()

    def test_unknown_initial_probe_still_cleans(self):
        process = MagicMock(pid=7)
        with (
            patch.object(
                runner, "group_state", side_effect=[RuntimeError("probe failure"), {"status": "empty"}]
            ),
            patch.object(runner, "stop_group") as stop,
        ):
            with self.assertRaisesRegex(ValueError, "cleanup"):
                runner.clean_group(process, [])
            stop.assert_called_once()
            process.wait.assert_called_once()

    def test_aggregate_child_and_supervisor_rss(self):
        record = dict(command=["fixture"], cleanup_errors=[], cleanup_events=[], relay_errors=[])
        proc = MagicMock(pid=17, stdout=BytesIO(b""), returncode=0)
        proc.poll.side_effect = [None, 0]
        with (
            patch.object(runner.subprocess, "Popen", return_value=proc),
            patch.object(runner, "supervisor_rss", return_value=101),
            patch.object(runner, "group_members", return_value=[{"rss_bytes": runner.MEMORY_BYTES - 100}]),
            patch.object(runner, "group_state", return_value={"status": "empty"}),
            patch.object(runner, "check_hashes_after"),
        ):
            with self.assertRaisesRegex(ValueError, "Aggregate"):
                runner.supervise_child(
                    self.root,
                    record,
                    {},
                    runner.datetime.max.replace(tzinfo=runner.timezone.utc),
                    time.monotonic(),
                    [],
                    [],
                )

    def test_relay_refuses_spurious_headline(self):
        fake = b'::orx:: {"phase":"complete","unit":"certificate","state":"end","m":{"graph_nonidentity_certified":1}}\n'
        errors = []
        with patch.object(runner, "write_console") as live:
            runner.archive_log(BytesIO(fake), (self.root / "log").open("xb"), errors)
        self.assertTrue(errors)
        live.assert_not_called()
        self.assertEqual((self.root / "log").read_bytes(), fake)

    def test_log_and_certificate_caps(self):
        with patch.object(runner, "LINE_MAX", 8):
            errors = []
            runner.archive_log(BytesIO(b"x" * 20), (self.root / "log").open("xb"), errors)
            self.assertTrue(errors)
        f = self.root / "raw"
        f.write_bytes(b"x" * 17)
        with self.assertRaisesRegex(ValueError, "size"):
            runner.read_limited(f, 16)

    def test_marker_before_acceptance(self):
        record = dict(status="passed", scientific_invocations=1)

        def observe(**event):
            marker = json.loads((self.root / "terminal-evidence.json").read_bytes())
            for name in ("metrics", "execution"):
                self.assertEqual(marker[name + "_sha256"], runner.sha(self.root / (name + ".json")))
            self.assertEqual(event["phase"], "complete")

        with patch.object(runner, "report", side_effect=observe) as report:
            runner.publish(self.root, record, [], time.monotonic(), {"graph_nonidentity_certified": 1})
            report.assert_called_once()

    def test_marker_failure_suppresses_acceptance(self):
        (self.root / "terminal-evidence.json").write_bytes(b"prior")
        with patch.object(runner, "report") as report:
            with self.assertRaises(FileExistsError):
                runner.publish(
                    self.root,
                    dict(status="passed", scientific_invocations=1),
                    [],
                    time.monotonic(),
                    {"graph_nonidentity_certified": 1},
                )
            report.assert_not_called()

    def test_expired_replay_and_publication(self):
        with self.assertRaisesRegex(ValueError, "deadline"):
            with runner.bounded_replay(time.monotonic() - 1):
                self.fail("entered expired replay")
        with self.assertRaisesRegex(ValueError, "Total budget"):
            runner.publish(self.root, dict(status="passed"), [], time.monotonic() - 301, {})

    def test_aggregate_rss_limit(self):
        with patch.object(runner, "supervisor_rss", return_value=runner.MEMORY_BYTES):
            with self.assertRaisesRegex(ValueError, "RSS"):
                with runner.bounded_replay(time.monotonic() + 5):
                    self.fail("entered oversized replay")

    def test_view_phases_and_fixed_shell_entry(self):
        plan = json.loads((runner.HERE / "view-config.json").read_text())["plan"]
        self.assertEqual([(p["phase"], p["unit"]) for p in plan[1:-1]], list(runner.PHASES))
        self.assertIn(
            "verification/oblate_compact_graph_offcurve_20261128/run_bounded.py",
            (runner.HERE / "run.sh").read_text(),
        )


if __name__ == "__main__":
    unittest.main()
