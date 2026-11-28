"""Mocked supervisor regressions. All child, ps, and signal operations are replaced."""

from contextlib import ExitStack
from fractions import Fraction
import copy
from datetime import datetime, timedelta, timezone
from itertools import chain, count
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import io
import json
import unittest
from unittest.mock import Mock, call, patch

import run_bounded as runner


def fixed(number):
    text = str(number)
    return [text, text]


def fixed_terms(value):
    return [] if value == 0 else [{"n": 0, "k": 0, "coefficient": str(value)}]


def manufactured_certificate(hashes, sign=-1):
    """Synthetic point with I, h=(1/2,0,...), g=-1 and a nonzero radial first jet."""
    diag = [[str(int(i==j)) for j in range(5)] for i in range(5)]
    gram = [[Fraction(i==j) for j in range(6)] for i in range(6)]
    jet = [[Fraction(0) for _ in range(6)] for _ in range(6)]
    gram[0][5] = gram[5][0] = Fraction(1,2)
    gram[5][5] = Fraction(-3,4)
    jet[0][5] = jet[5][0] = jet[5][5] = Fraction(675,4)
    specs = []
    for i in range(6):
        for j in range(i,6):
            value, slope = gram[i][j], jet[i][j]
            poly = [str(slope), str(value-slope/225)] if slope else [str(value)]
            terms = [{"n": 0, "k": 0, "numerator": poly, "denominator": ["1"]}] if value or slope else []
            specs.append({"row": i, "column": j, "terms": terms})
    weights = []
    weight_specs = []
    for i,label in enumerate(runner.LABELS):
        values = {"lambda_value": -int(i==0), "lambda_slope": -sign*int(i==0),
                  "V_value": int(i==5), "V_slope": 0}
        weights.append(dict(label=label, **{k:fixed(v) for k,v in values.items()}))
        weight_specs.append(dict(label=label, **{k:fixed_terms(v) for k,v in values.items()}))
    def solve(first):
        vec = [str(first)] + ["0"]*4
        zero = [fixed(0) for _ in range(5)]
        return {"rhs": [fixed(x) for x in vec], "center": vec, "residual": zero,
                "preconditioned_residual": zero, "correction_radius": "0", "solution": [fixed(x) for x in vec]}
    beta = {"lambda": fixed("1/2"), "V": fixed(1)}
    data = {"specs": {"gram": specs, "curvature": weight_specs,
                      "beta": {"lambda": fixed_terms("1/2"), "V": fixed_terms(1)}},
            "moments": [{"n": 0, "k": 0, "interval": fixed(1)}],
            "angular": {"gram": [[fixed(v) for v in row] for row in gram],
                        "gram_delta": [[fixed(v) for v in row] for row in jet], "curvature": weights, "beta": beta},
            "preconditioner": {"Q": diag, "Q_inverse": copy.deepcopy(diag), "row_sum_bounds": ["0"]*5, "eta": "0"},
            "solve_p": solve("1/2"), "solve_p_delta": solve("675/4"),
            "schur": {"g": fixed(-1), "g_delta": fixed(0)},
            "amplitudes": {"value": [fixed(v) for v in (200,0,0,0,0,-400)],
                           "radial_derivative": [fixed(v) for v in (-400,0,0,0,0,0)]},
            "result": {"beta_lambda": beta["lambda"], "beta_V": beta["V"], "w_lambda": fixed(400*sign-200),
                       "w_V": fixed(-400), "delta_lambda": fixed(400*sign)}}
    return {"method_id": runner.METHOD, "point": runner.POINT.copy(), **runner.LIMITS,
            "status": "passed", "failure_mode": None, "delta_lambda_sign": sign,
            "point_residual_nonzero_certified": True, "labels": runner.LABELS.copy(), "scope": runner.SCOPE.copy(),
            "runtime": {"python_version": "3.12.1", "python_version_info": {"major": 3, "minor": 12, "micro": 1},
                        "sys_version": "3.12.1 fixture", "sympy_version": "1.14.0", "python_executable": "/mock/python"},
            "input_sha256": hashes, "dependencies": copy.deepcopy(runner.DEPENDENCIES), "evidence": data,
            "manufactured_controls": {"case_count": 8, "cases": [{"name": n, "passed": True}
                                                                for n in runner.CONTROL_NAMES]}}


def unresolved_fixture(reason):
    cert = manufactured_certificate({}, 0)
    cert.update(status="unresolved", point_residual_nonzero_certified=False, failure_mode=reason, delta_lambda_sign=None)
    data = cert["evidence"]
    pre = data["preconditioner"]
    if reason == "moment_tail_inconclusive":
        data["specs"]["gram"][0]["terms"][0]["k"] = 224  # derivative needs k=225
        last = "specs"
    elif reason == "beta_V_unseparated":
        data["specs"]["beta"]["V"] = []
        data["angular"]["beta"]["V"] = fixed(0)
        last = "angular"
    elif reason == "singular_midpoint":
        data["specs"]["gram"][0]["terms"] = []
        data["angular"]["gram"][0][0] = fixed(0)
        pre["Q"][0][0] = "0"
        pre.update(Q_inverse=None, eta=None, row_sum_bounds=None)
        last = "preconditioner"
    elif reason == "neumann_bound_not_strict":
        tiny = Fraction(1,2**129)
        data["specs"]["gram"][0]["terms"][0]["numerator"] = [str(tiny)]
        data["angular"]["gram"][0][0] = ["0",str(2*tiny)]
        pre["Q"][0][0] = str(tiny)
        pre["Q_inverse"][0][0] = str(1/tiny)
        pre.update(eta="1",row_sum_bounds=["1"]+["0"]*4)
        last = "preconditioner"
    elif reason == "schur_denominator_unseparated":
        # Change c by +1, leaving h, both solves and the first jet unchanged.
        data["specs"]["gram"][-1]["terms"][0]["numerator"][-1] = "-1/2"
        data["angular"]["gram"][5][5] = fixed("1/4")
        data["schur"]["g"] = fixed(0)
        last = "schur"
    elif reason == "delta_lambda_unseparated":
        last = "result"
    else:
        raise AssertionError(reason)
    for key in runner.EVIDENCE_KEYS[runner.EVIDENCE_KEYS.index(last)+1:]:
        data[key] = None
    return cert


class GroupProbeTests(unittest.TestCase):
    def test_permission_denied_requires_a_readable_process_table(self):
        cases = [
            ("1 1 50\n2 2 80\n", "empty"),
            ("1 1 50\n111 77 80\n", "live"),
            ("", "unknown"),
            ("1 1 50\ntruncated\n", "unknown"),
            (runner.subprocess.TimeoutExpired("ps", 1), "unknown"),
        ]
        for table, expected in cases:
            with self.subTest(table=table), \
                 patch.object(runner.os, "killpg", side_effect=PermissionError()), \
                 patch.object(runner.subprocess, "check_output") as ps:
                if isinstance(table, str):
                    ps.return_value = table
                else:
                    ps.side_effect = table
                state = runner.group_state(77)
                self.assertEqual(state["status"], expected)
                self.assertEqual(state["probe"], "EPERM")
                if expected == "live":
                    self.assertEqual(state["members"], [{"pid": 111, "rss_bytes": 81920}])
                self.assertGreater(ps.call_args.kwargs["timeout"], 0)

    def test_stubborn_descendant_escalated_after_launcher_exit(self):
        process = Mock(pid=77)
        process.poll.return_value = 0
        clock = count()
        events = []
        with patch.object(runner.os, "killpg", side_effect=PermissionError()) as signals, \
             patch.object(runner, "group_state", return_value={"status": "live"}), \
             patch.object(runner.time, "monotonic", side_effect=lambda: next(clock)), \
             patch.object(runner.time, "sleep"):
            runner.stop_group(process, events)
        self.assertEqual(signals.call_args_list, [call(77, runner.signal.SIGTERM),
                                                 call(77, runner.signal.SIGKILL)])
        self.assertEqual(events[-1]["status"], "live")


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        self.patches = ExitStack()
        self.addCleanup(self.patches.close)
        self.out = Path(self.patches.enter_context(TemporaryDirectory()))
        self.handlers = {}
        self.received_during_install = False

        def install(sig, handler):
            self.handlers[sig] = handler
            if self.received_during_install and callable(handler):
                handler(sig, None)
            return runner.signal.SIG_DFL

        self.replace(runner.signal, "signal", side_effect=install)
        self.killpg = self.replace(runner.os, "killpg", side_effect=ProcessLookupError())
        self.ps = self.replace(runner.subprocess, "check_output", return_value="55 55 50\n")
        self.child = Mock(pid=77, returncode=0, stdout=io.BytesIO())
        self.child.poll.return_value = 0
        self.launch = self.replace(runner.subprocess, "Popen", return_value=self.child)
        self.stop_implementation = runner.stop_group
        self.stop = self.replace(runner, "stop_group")
        self.console = self.replace(runner.os, "write", side_effect=lambda fd, data: len(data))
        console_stream = self.replace(runner.sys, "stdout", new=Mock())
        console_stream.fileno.return_value = 1
        self.replace(runner.os, "get_blocking", return_value=True)
        self.replace(runner.os, "set_blocking")
        self.record = {"wall_seconds": 10, "memory_bytes": 2048,
                       "scientific_invocations": 0, "command": ["dummy"],
                       "source_sha256_before": {}, "checker_input_sha256": {}}
        self.certificate = self.out / runner.CERTIFICATE
        self.certificate.parent.mkdir()
        self.certificate.write_text(json.dumps(manufactured_certificate({})))

    def replace(self, obj, name, **kwargs):
        return self.patches.enter_context(patch.object(obj, name, **kwargs))

    def supervise(self):
        rc = runner.supervise(self.out, self.record, {},
                              datetime.now(timezone.utc) + timedelta(minutes=10))
        execution = json.loads((self.out / "execution.json").read_bytes())
        samples = json.loads((self.out / "resource-samples.json").read_bytes())
        self.assertEqual(execution["metrics"], json.loads((self.out / "metrics.json").read_bytes()))
        self.assertEqual(execution["rss_sample_count"], len(samples))
        self.assertEqual(rc == 0, execution["status"] in ("passed", "unresolved"))
        self.assertEqual(set(self.handlers.values()), {runner.signal.SIG_DFL})
        if self.launch.called and execution["scientific_invocations"]:
            self.assertGreater(self.child.wait.call_args.kwargs["timeout"], 0)
        return execution, samples

    def test_normal_exit_eperm_empty_and_exact_raw_log(self):
        self.killpg.side_effect = PermissionError()
        self.child.stdout = io.BytesIO(b"stage\nlast")
        self.console.side_effect = lambda fd, data: 1   # partial writes
        evidence, _ = self.supervise()
        self.assertEqual(evidence["status"], "passed")
        self.assertEqual(evidence["group_disposition"]["status"], "empty")
        self.assertEqual((self.out / "verification.log").read_bytes(), b"stage\nlast")
        self.assertEqual(self.launch.call_args.kwargs["cwd"], self.out / "sources")
        self.assertGreaterEqual(self.console.call_count, len(b"stage\nlast"))
        self.stop.assert_not_called()

    def test_timeout_preserves_measured_sample_when_cleanup_raises(self):
        self.record["wall_seconds"] = 1
        clock = chain([0, 0.5], count(2))
        self.replace(runner.time, "monotonic", side_effect=lambda: next(clock))
        self.child.poll.return_value = None
        self.child.returncode = None
        self.ps.return_value = "77 77 12\n"
        self.killpg.side_effect = PermissionError()
        self.stop.side_effect = PermissionError("manufactured termination error")
        self.child.wait.side_effect = runner.subprocess.TimeoutExpired("dummy", 0.5)
        evidence, samples = self.supervise()
        self.assertEqual(evidence["status"], "failed")
        self.assertEqual(evidence["stop_reason"], "wall budget reached")
        self.assertEqual(evidence["group_disposition"]["status"], "live")
        self.assertEqual([e["action"] for e in evidence["cleanup_errors"]],
                         ["terminate_group", "wait_child"])
        self.assertEqual(len(samples), 1)
        self.assertEqual(samples[0]["rss_bytes"], 12 * 1024)

    def test_timeout_with_eperm_after_term_keeps_both_records(self):
        self.record["wall_seconds"] = 1
        clock = chain([0, 0.5], count(2))
        self.replace(runner.time, "monotonic", side_effect=lambda: next(clock))
        self.child.poll.side_effect = [None, -15]
        self.child.returncode = -15
        self.stop.side_effect = self.stop_implementation
        self.killpg.side_effect = [None, None, PermissionError(), PermissionError()]
        self.ps.side_effect = ["77 77 12\n", "1 1 50\n", "1 1 50\n"]
        evidence, samples = self.supervise()
        self.assertEqual(evidence["group_disposition"]["status"], "empty")
        self.assertEqual(evidence["group_disposition"]["probe"], "EPERM")
        self.assertEqual(evidence["cleanup_errors"], [])
        self.assertEqual(evidence["status"], "failed")
        self.assertEqual(evidence["stop_reason"], "wall budget reached")
        self.assertEqual(evidence["sampled_max_rss_bytes"], samples[0]["rss_bytes"])
        self.assertEqual(self.killpg.call_args_list,
                         [call(77, 0), call(77, runner.signal.SIGTERM), call(77, 0), call(77, 0)])

    def test_zero_child_exit_with_unknown_group_is_failure(self):
        self.killpg.side_effect = PermissionError()
        self.ps.side_effect = runner.subprocess.TimeoutExpired("ps", 1)
        evidence, _ = self.supervise()
        self.assertEqual(evidence["exit_code"], 0)
        self.assertEqual(evidence["status"], "failed")
        self.assertEqual(evidence["group_disposition"]["status"], "unknown")
        self.stop.assert_called_once()

    def test_signal_before_spawn(self):
        self.received_during_install = True
        evidence, _ = self.supervise()
        self.launch.assert_not_called()
        self.assertTrue(evidence["received_signals"])
        self.assertEqual(evidence["scientific_invocations"], 0)
        self.assertEqual(evidence["group_disposition"]["status"], "not_spawned")

    def test_signal_during_spawn_still_cleans_child_and_drains_log(self):
        def launch(*args, **kwargs):
            self.handlers[runner.signal.SIGTERM](runner.signal.SIGTERM, None)
            return self.child

        self.launch.side_effect = launch
        self.killpg.side_effect = [None, ProcessLookupError()]
        self.child.stdout = io.BytesIO(b"before stop\n")
        evidence, samples = self.supervise()
        self.assertEqual(evidence["received_signals"], [int(runner.signal.SIGTERM)])
        self.assertEqual(evidence["scientific_invocations"], 1)
        self.assertEqual(evidence["stop_reason"], "supervisor received signal")
        self.assertEqual(evidence["group_disposition"]["status"], "empty")
        self.assertFalse(evidence["relay_active_after_join"])
        self.assertEqual((self.out / "verification.log").read_bytes(), b"before stop\n")
        self.assertEqual(samples, [])
        self.stop.assert_called_once()

    def test_stalled_relay_join_is_bounded_and_fails_closed(self):
        relay = self.replace(runner.threading, "Thread").return_value
        relay.is_alive.return_value = True
        evidence, _ = self.supervise()
        self.assertGreater(relay.join.call_args.kwargs["timeout"], 0)
        self.assertTrue(evidence["relay_active_after_join"])
        self.assertEqual(evidence["status"], "failed")
        # The mock did not start the worker that ordinarily owns these streams.
        relay_target = runner.threading.Thread.call_args.kwargs["target"]
        relay_target()


    def test_zero_exit_without_certificate_fails(self):
        self.certificate.unlink()
        evidence, _ = self.supervise()
        self.assertEqual(evidence["stop_reason"], "terminal certificate validation failed")
        self.assertEqual(evidence["metrics"]["point_residual_nonzero_certified"], 0)
        self.assertNotIn("delta_lambda_sign", evidence["metrics"])

    def test_zero_exit_observed_after_deadline_fails(self):
        with patch.object(runner.time, "monotonic", side_effect=[0, 11, 11]):
            evidence, _ = self.supervise()
        self.assertEqual(evidence["exit_code"], 0)
        self.assertEqual(evidence["stop_reason"], "wall budget reached")
        self.assertEqual(evidence["metrics"]["point_residual_nonzero_certified"], 0)

    def read_mock(self, obj):
        self.certificate.write_text(json.dumps(obj))
        return runner.read_certificate(self.certificate, {})

    def test_both_actual_signs_accepted(self):
        for sign in (-1, 1):
            _, status, metrics = self.read_mock(manufactured_certificate({}, sign))
            self.assertEqual((status, metrics["delta_lambda_sign"]), ("passed", sign))

    def test_rejects_inconsistent_evidence(self):
        cases = [
            (("status",), "unresolved"), (("point_residual_nonzero_certified",), 1),
            (("runtime","python_version"), "3.11.1"), (("runtime","python_version_info","micro"), True),
            (("runtime","sympy_version"), "other"), (("runtime","sys_version"), "3.12.2 fixture"),
            (("entry_rounding_bits",), 127), (("moment_terms",), 25), (("point","r"), "2"),
            (("delta_lambda_sign",), True), (("scope","invariant_domain_established"), True),
            (("input_sha256",), {"checker":"changed"}), (("failure_mode",), "singular_midpoint"),
            (("manufactured_controls","cases",3,"name"), "duplicate"), (("manufactured_controls","cases",7,"passed"), 1),
        ]
        data_cases = [
            (("specs","gram",0,"row"), False), (("specs","gram",0,"terms",0,"k"), True),
            (("specs","gram",0,"terms",0,"numerator"), []),
            (("specs","gram",0,"terms",0,"denominator"), ["225","-1"]),
            (("specs","curvature",1,"label"), "C"), (("specs","beta","V",0,"n"), -1),
            (("moments",0,"interval"), ["0","1"]), (("moments",0,"k"), 1),
            (("angular","gram",5,0),fixed(0)), (("angular","gram_delta",0,5), fixed(0)),
            (("angular","curvature",0,"lambda_slope"),fixed(0)), (("preconditioner","Q",0,1),"1"),
            (("preconditioner","Q_inverse",0,1),"1"), (("preconditioner","row_sum_bounds",0),"1"),
            (("preconditioner","eta",),"1"), (("solve_p","center",0),"1"), (("solve_p","residual",0),fixed(1)),
            (("solve_p","preconditioned_residual",0),fixed(1)), (("solve_p","correction_radius",),"1"),
            (("solve_p","solution",0),fixed(1)), (("solve_p_delta","rhs",0),fixed(1)),
            (("solve_p_delta","center",0),"1"), (("schur","g_delta"),fixed(1)),
            (("amplitudes","value",0),fixed(0)), (("amplitudes","radial_derivative",0),fixed(400)),
            (("result","beta_V"),fixed(2)), (("result","w_lambda"),fixed(0)), (("result","delta_lambda"),fixed(1)),
        ]
        for path, value in cases + [(("evidence",*p),v) for p,v in data_cases]:
            with self.subTest(path=path):
                obj = manufactured_certificate({})
                node = obj
                for key in path[:-1]:
                    node = node[key]
                node[path[-1]] = value
                with self.assertRaises(ValueError):
                    self.read_mock(obj)

    def test_schur_strictly_positive_is_structural(self):
        obj = unresolved_fixture("schur_denominator_unseparated")
        data = obj["evidence"]
        data["specs"]["gram"][-1]["terms"][0]["numerator"][-1] = "1/2"
        data["angular"]["gram"][5][5] = fixed("5/4")
        data["schur"]["g"] = fixed(1)
        with self.assertRaisesRegex(ValueError,"Positive Schur"):
            self.read_mock(obj)

    def test_exact_moment_rejects_in_range_mutation(self):
        # k=1 has binomial coefficients all one, so use a separate geometric recurrence.
        terms = [(-Fraction(1,225))**j / (2*j+1) for j in range(25)]
        lower = sum(terms[:24])
        upper = lower+terms[24]
        item = {"n":0,"k":1,"interval":[str(lower),str(upper)]}
        stored = runner.stored_moments([item], [(0,1)])
        self.assertEqual(stored[0,1].lo, lower)
        item["interval"][1] = str((upper+lower)/2)
        with self.assertRaisesRegex(ValueError, "moment bracket"):
            runner.stored_moments([item], [(0,1)])

    def test_moment_derivative_at_nonconstant_rational_coefficient(self):
        # Artificial c(delta)=(delta+1)/(2delta+1).
        term = {"n":0,"k":1,"numerator":["1","1"],"denominator":["2","1"]}
        obj = manufactured_certificate({})
        specs = obj["evidence"]["specs"]
        specs["gram"][0]["terms"] = [term,copy.deepcopy(term)]
        gram,weights,beta,needed = runner.parse_specs(specs)
        self.assertEqual(needed, [(0,0),(0,1),(1,2)])
        moments = {key: runner.as_interval(Fraction(1,2)) for key in needed}
        angular = runner.replay_angular(gram,weights,beta,moments)
        value = Fraction(226,227)
        slope = -Fraction(225,227)**2
        self.assertEqual(angular["gram"][0][0], runner.as_interval(value).rounded())
        self.assertEqual(angular["gram_delta"][0][0], runner.as_interval(slope-value).rounded())

    def test_nonzero_componentwise_correction(self):
        # First Gram entry [3/4,5/4] gives eta=1/4; b[0]=1.
        gram = [[runner.as_interval(int(i==j)) for j in range(5)] for i in range(5)]
        gram[0][0] = runner.Interval(Fraction(3,4),Fraction(5,4))
        q = [[str(int(i==j)) for j in range(5)] for i in range(5)]
        inv, eta = runner.preconditioner({"Q":q,"Q_inverse":q,"eta":"1/4","row_sum_bounds":["1/4"]+["0"]*4},gram)
        rhs = [runner.as_interval(int(i==0)) for i in range(5)]
        def round_pair(lo,hi):
            scale = 2**128
            return [str(Fraction(lo*scale//1,scale)), str(Fraction(-(-hi*scale//1),scale))]
        record = {"rhs":[fixed(1)]+[fixed(0)]*4,"center":["1"]+["0"]*4,
                  "residual":[["-1/4","1/4"]]+[fixed(0)]*4,"correction_radius":"1/3",
                  "preconditioned_residual":[["-1/4","1/4"]]+[fixed(0)]*4,
                  "solution":[round_pair(Fraction(2,3),Fraction(4,3))]+[round_pair(-Fraction(1,3),Fraction(1,3))]*4}
        runner.validate_solve(record,rhs,gram,inv,eta)
        record["correction_radius"] = "1/4"
        with self.assertRaises(ValueError):
            runner.validate_solve(record,rhs,gram,inv,eta)

    def test_all_unresolved_prefixes_and_causes(self):
        reasons = ("moment_tail_inconclusive","beta_V_unseparated","singular_midpoint","neumann_bound_not_strict",
                   "schur_denominator_unseparated","delta_lambda_unseparated")
        for reason in reasons:
            with self.subTest(reason=reason):
                cert = unresolved_fixture(reason)
                _,status,metrics = self.read_mock(cert)
                self.assertEqual(status,"unresolved")
                self.assertEqual(metrics["scientific_unresolved"],1)
                self.assertNotIn("delta_lambda_sign",metrics)
                for field,value in (("delta_lambda_sign",1),("failure_mode","wrong"),("point_residual_nonzero_certified",True)):
                    with self.assertRaises(ValueError):
                        self.read_mock(dict(cert, **{field:value}))
                missing = next((k for k,v in cert["evidence"].items() if v is None),None)
                if missing:
                    cert["evidence"][missing] = {}
                    with self.assertRaises(ValueError):
                        self.read_mock(cert)

    def test_clean_unresolved_zero_exit_and_marker(self):
        self.certificate.write_text(json.dumps(unresolved_fixture("delta_lambda_unseparated")))
        execution, _ = self.supervise()
        self.assertEqual(execution["status"], "unresolved")
        self.assertEqual(execution["exit_code"], 0)
        self.assertEqual(execution["metrics"], {"point_residual_nonzero_certified": 0, "scientific_unresolved": 1,
                         "manufactured_case_count": 8, "scientific_invocations": 1})
        marker = json.loads((self.out / "terminal-evidence.json").read_bytes())
        self.assertEqual(marker["status"], "unresolved")
        self.assertEqual(marker["metrics_sha256"], runner.sha(self.out / "metrics.json"))
        self.assertEqual(marker["execution_sha256"], runner.sha(self.out / "execution.json"))


    def test_post_run_hash_change_invalidates_unresolved(self):
        self.certificate.write_text(json.dumps(unresolved_fixture("delta_lambda_unseparated")))
        self.record["source_sha256_before"] = {"missing-frozen-file": "a"*64}
        execution, _ = self.supervise()
        self.assertEqual(execution["status"], "failed")
        self.assertEqual(execution["stop_reason"], "supervisor cleanup failed")
        self.assertEqual(execution["metrics"]["point_residual_nonzero_certified"], 0)
        self.assertNotIn("scientific_unresolved", execution["metrics"])
        self.assertEqual(json.loads((self.out / "terminal-evidence.json").read_bytes())["status"], "failed")

    def test_child_structural_failure_ignores_even_a_pass_shaped_file(self):
        self.child.poll.return_value = self.child.returncode = 2
        execution, _ = self.supervise()
        self.assertEqual(execution["status"], "failed")
        self.assertEqual(execution["exit_code"], 2)
        self.assertNotIn("scientific_status", execution)
        self.assertEqual(execution["metrics"]["point_residual_nonzero_certified"], 0)

    def test_large_rational_and_non_exact_json(self):
        self.assertEqual(runner.rational("1" + "0"*4800).numerator, 10**4800)
        for invalid in ("2/4", "0/7", "1/1", "-2/4"):
            with self.assertRaisesRegex(ValueError, "Noncanonical"):
                runner.rational(invalid)
        for text in ('{"status":"passed","status":"unresolved"}', '{"n":0.1}', '{"n":NaN}'):
            self.certificate.write_text(text)
            with self.assertRaises(ValueError):
                runner.read_certificate(self.certificate, {})

    def test_pass_metrics_follow_authenticated_terminal_records(self):
        def inspect(metrics):
            self.assertEqual(metrics["point_residual_nonzero_certified"], 1)
            self.assertEqual(metrics["delta_lambda_sign"], -1)
            self.assertEqual(metrics["manufactured_case_count"], 8)
            marker = json.loads((self.out / "terminal-evidence.json").read_bytes())
            self.assertEqual(marker["status"], "passed")
            self.assertEqual(marker["execution_sha256"], runner.sha(self.out / "execution.json"))
            execution = json.loads((self.out / "execution.json").read_bytes())
            self.assertEqual(execution["certificate_sha256"], runner.sha(self.certificate))
        emit = self.replace(runner, "publish_metrics", side_effect=inspect)
        self.supervise()
        emit.assert_called_once()

    def test_resource_stop_keeps_sample_and_fails(self):
        self.child.poll.side_effect = [None, 0]
        self.ps.return_value = "77 77 9\n"
        evidence, samples = self.supervise()
        self.assertEqual(evidence["stop_reason"], "sampled process-group RSS exceeded threshold")
        self.assertEqual(samples[0]["rss_bytes"], 9 * 1024)
        self.assertEqual(evidence["metrics"]["point_residual_nonzero_certified"], 0)

    def test_existing_terminal_json_is_preserved(self):
        path = self.out / "standalone.json"
        runner.save_json(path, {"value": 1})
        with self.assertRaises(FileExistsError):
            runner.save_json(path, {"value": 2})
        self.assertEqual(json.loads(path.read_text()), {"value": 1})
        self.assertFalse(path.with_suffix(".json.tmp").exists())

    def test_console_backpressure_preserves_archived_log(self):
        self.console.side_effect = BlockingIOError("console reader stalled")
        self.child.stdout = io.BytesIO(b"archived regardless of console\n" * 1024)
        evidence, _ = self.supervise()
        self.assertEqual(evidence["status"], "passed")
        self.assertEqual(evidence["relay_errors"], [])
        self.assertEqual((self.out / "verification.log").read_bytes(),
                         b"archived regardless of console\n" * 1024)

    def test_empty_rss_sample_set_is_unknown(self):
        evidence, samples = self.supervise()
        self.assertEqual(samples, [])
        self.assertIsNone(evidence["sampled_max_rss_bytes"])

    def test_sampling_timeout_is_capped_by_remaining_budget(self):
        self.record["wall_seconds"] = 1
        self.child.poll.side_effect = [None, 0]
        self.replace(runner.time, "sleep")
        with patch.object(runner.time, "monotonic", side_effect=[0, 0.75, 0.8, 0.9, 1]):
            evidence, _ = self.supervise()
        self.assertEqual(evidence["status"], "passed")
        self.assertEqual(self.ps.call_args.kwargs["timeout"], 0.25)

    def test_signal_after_terminal_boundary_is_outside_the_decision(self):
        original_save = runner.save_json
        def inject(path, payload):
            if path.name == "metrics.json":
                self.handlers[runner.signal.SIGTERM](runner.signal.SIGTERM, None)
            return original_save(path, payload)
        self.replace(runner, "save_json", side_effect=inject)
        evidence, _ = self.supervise()
        self.assertEqual(evidence["status"], "passed")
        self.assertEqual(evidence["received_signals"], [])
        self.assertEqual(evidence["cancellation_boundary"], "before terminal evidence publication")

    def test_terminal_marker_authenticates_both_records(self):
        evidence, _ = self.supervise()
        marker = json.loads((self.out / "terminal-evidence.json").read_bytes())
        self.assertEqual(marker["status"], evidence["status"])
        for key, filename in [("execution_sha256", "execution.json"), ("metrics_sha256", "metrics.json")]:
            self.assertEqual(marker[key], hashlib.sha256((self.out / filename).read_bytes()).hexdigest())

    def test_failed_execution_write_cannot_commit_pass_metrics(self):
        original_save = runner.save_json
        def fail_execution(path, payload):
            if path.name == "execution.json":
                raise OSError("synthetic execution-write failure")
            return original_save(path, payload)
        self.replace(runner, "save_json", side_effect=fail_execution)
        with self.assertRaisesRegex(OSError, "synthetic execution-write"):
            self.supervise()
        self.assertFalse((self.out / "terminal-evidence.json").exists())

    def test_signal_during_certificate_validation_still_fails(self):
        original_read = runner.read_certificate
        def cancel(*args, **kwargs):
            self.handlers[runner.signal.SIGTERM](runner.signal.SIGTERM, None)
            return original_read(*args, **kwargs)
        self.replace(runner, "read_certificate", side_effect=cancel)
        evidence, _ = self.supervise()
        self.assertEqual(evidence["status"], "failed")
        self.assertEqual(evidence["received_signals"], [int(runner.signal.SIGTERM)])


class DispatchTests(unittest.TestCase):
    """Only synthetic files enter the supervisor. Git, process and clock are mocked."""

    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.root = Path(self.stack.enter_context(TemporaryDirectory()))
        self.here = self.root / "verification/point"
        self.here.mkdir(parents=True)
        self.commit = "a" * 40
        self.out = self.root / "run-output/mock-run"
        self.config = json.loads((runner.HERE / "run-config.json").read_bytes())
        bindings = self.config["dependencies"]
        for key, binding in bindings.items():
            path = self.root / binding["path"]
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(("mock dependency " + key).encode())
            binding["sha256"] = runner.sha(path)
        self.stack.enter_context(patch.object(runner, "DEPENDENCIES", bindings))
        for name in runner.SOURCE_NAMES:
            (self.here / name).write_text("mock source " + name)
        (self.here / "run-config.json").write_text(json.dumps(self.config))
        self.committed = {path.relative_to(self.root).as_posix(): path.read_bytes()
                          for path in self.root.rglob("*") if path.is_file()}

        def git(args, **kwargs):
            self.assertEqual(args[0], "git")
            if args[3] == "rev-parse":
                return self.commit
            self.assertEqual(args[3], "show")
            full_id, path = args[4].split(":paper1/")
            self.assertIn(full_id, (self.commit, runner.BASE_COMMIT))
            return self.committed[path]

        self.stack.enter_context(patch.object(runner, "ROOT", self.root))
        self.stack.enter_context(patch.object(runner, "HERE", self.here))
        self.stack.enter_context(patch.object(runner.subprocess, "check_output", side_effect=git))
        self.popen = self.stack.enter_context(patch.object(runner.subprocess, "Popen", side_effect=AssertionError("unexpected child")))
        self.dispatch = self.stack.enter_context(patch.object(runner, "supervise", return_value=0))
        self.stack.enter_context(patch.object(runner, "report"))
        self.stack.enter_context(patch.object(runner.platform, "platform", return_value="mock host"))
        self.now = self.stack.enter_context(patch.object(runner, "datetime"))
        self.now.now.return_value = datetime(2026, 11, 28, tzinfo=timezone.utc)
        self.stack.enter_context(patch.dict(runner.os.environ, {"ORX_RUN_ID": "mock-run",
                            "ORX_COMMIT": self.commit, "PYTHONOPTIMIZE": "0"}))

    def test_only_snapshot_bytes_dispatched_and_fresh_directory_required(self):
        self.assertEqual(runner.main(), 0)
        out, record, env, cutoff = self.dispatch.call_args.args
        self.assertEqual((out, cutoff), (self.out, runner.CUTOFF))
        self.assertEqual(record["child_cwd"], str(out / "sources"))
        self.assertEqual((record["wall_seconds"], record["memory_bytes"]), (300, 2 * 1024**3))
        argv = record["command"]
        self.assertEqual(argv[:8], ["uv", "run", "--isolated", "--no-project", "--python", "3.12",
                                    "--with", "sympy==1.14.0"])
        frozen = out / "sources/verification/point"
        self.assertEqual(argv[argv.index("python") + 1:],
                         [str(frozen / "check_compact_residual.py"), "--config",
                          str(frozen / "run-config.json"), "--output", str(out / runner.CERTIFICATE)])
        self.assertEqual(record["checker_input_sha256"],
                         {**{k: item["sha256"] for k,item in self.config["dependencies"].items()},
                          "config": runner.sha(frozen / "run-config.json"), "checker": runner.sha(frozen / "check_compact_residual.py")})
        self.assertEqual(env["PYTHONOPTIMIZE"], "0")
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
                    "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "MKL_NUM_THREADS"):
            self.assertEqual(env[key], "1")
        errors = []
        runner.check_hashes_after(out, record, errors)
        self.assertEqual(errors, [])
        self.assertEqual(record["source_sha256_before"], record["source_sha256_after"])
        self.assertEqual(record["source_sha256_before"], record["source_snapshot_sha256_after"])
        (out / "sources" / self.config["dependencies"]["odd_lapse_pass"]["path"]).write_bytes(b"changed copy")
        (self.here / "check_compact_residual.py").write_bytes(b"changed original")
        runner.check_hashes_after(out, record, errors)
        self.assertEqual(len(errors), 2)
        with self.assertRaises(FileExistsError):
            runner.main()
        self.assertEqual(self.dispatch.call_count, 1)

    def check_preflight_failure(self):
        self.assertEqual(runner.main(), 1)
        self.dispatch.assert_not_called()
        self.popen.assert_not_called()
        evidence = json.loads((self.out / "execution.json").read_bytes())
        self.assertEqual(evidence["scientific_invocations"], 0)
        self.assertEqual(evidence["group_disposition"]["status"], "not_spawned")
        self.assertNotIn("delta_lambda_sign", evidence["metrics"])
        return evidence["supervisor_error"]

    def test_report_mismatch_cannot_dispatch(self):
        (self.root / self.config["dependencies"]["odd_lapse_pass"]["path"]).write_bytes(b"wrong report")
        self.assertIn("pin mismatch", self.check_preflight_failure())

    def test_modified_source_cannot_dispatch(self):
        (self.here / "check_compact_residual.py").write_bytes(b"wrong source")
        self.assertIn("pin mismatch", self.check_preflight_failure())

    def test_modified_historical_input_cannot_dispatch(self):
        path = self.root / self.config["dependencies"]["compact_source"]["path"]
        path.write_bytes(b"wrong reference")
        self.assertIn("pin mismatch", self.check_preflight_failure())

    def test_popen_reads_only_snapshot_relative_inputs(self):
        self.assertEqual(runner.main(), 0)
        out, record, _, _ = self.dispatch.call_args.args
        for key, binding in record["configuration"]["dependencies"].items():
            copy = Path(record["child_cwd"]) / binding["path"]
            self.assertEqual(copy, out / "sources" / binding["path"])
            self.assertEqual(runner.sha(copy), record["checker_input_sha256"][key])

    def test_expired_window_cannot_dispatch(self):
        self.now.now.return_value = runner.CUTOFF
        self.assertIn("cutoff", self.check_preflight_failure())

    def test_missing_identity_cannot_dispatch(self):
        for key in ("ORX_RUN_ID", "ORX_COMMIT"):
            with self.subTest(key=key), patch.dict(runner.os.environ, {key: ""}):
                with self.assertRaises(ValueError):
                    runner.main()
        self.dispatch.assert_not_called()
        self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main()
